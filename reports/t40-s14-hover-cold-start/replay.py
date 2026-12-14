"""T40 离线只读后处理：T31（闭合 A）、T40 冷启动失败（历史）、T40 热启动（闭合 C）三份快照。

保留（可复现）：只读 ``evaluate_residual``（A 侧另开一次 ``ledger=True`` 供改送账），不调 Newton、
预计算或任何耦合求解；单次硬超时 300 s。快照缺失或 SHA-256 与登记值不符时输出
``BLOCKED_MISSING_SNAPSHOT`` 并以状态 2 退出，不触发求解器。导入 ``hamel`` 前把仓库根插入
``sys.path``，任意 cwd 可跑。冷启动快照只作失败记录与只读诊断，不产出七项与碳账。
"""
from __future__ import annotations

import hashlib
import json
import pickle
import signal
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
import sys  # noqa: E402

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

import hamel.solver.residual as residual_mod  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.cases.config import SolverConfig  # noqa: E402
from hamel.cases.judge import Measurement, Premises, distance_to_interval, judge  # noqa: E402
from hamel.cases.targets import acceptance_targets  # noqa: E402
from hamel.properties.data import GAS_SPECIES, atomic_weight, atoms  # noqa: E402
from hamel.solver.driver import _blocks, _fuel_moles, _measurements, _references, _wall_heat, block_ratios  # noqa: E402
from hamel.solver.residual import evaluate_residual, wall_area_m2  # noqa: E402
from hamel.solver.sensitivity import redirect_ledger  # noqa: E402
from hamel.solver.vector import unknown_slots, unpack_state  # noqa: E402
from tools.campaign import config_for  # noqa: E402

CASE_ID = "CASE_VTT_PRESSURIZED_1"
CASE_FILE = ROOT / "data" / "cases" / "vtt_pressurized.json"
T33_LEDGER = ROOT / "reports" / "t33-bed-to-secondary-audit" / "ledger.json"
SNAPSHOTS = {"A": ROOT / ".scratch" / "t31", "COLD": ROOT / ".scratch" / "t40",
             "HOT": ROOT / ".scratch" / "t40-hotstart"}
FILES = ("run.json", "state.npz", "frozen.pkl")
# 求解实际使用的代码提交（分支起点 origin/main），不从当前 HEAD 取：重跑本脚本会改变 HEAD。
EXECUTION_COMMIT = "386c195fb48f188b3a36ee2199c160c6998150e3"
# 两次 T40 运行的快照哈希（运行结束后登记，逐字见 report.md 的 identity 一节）。
EXPECT_COLD = {"run.json": "0a9fc5cc5391765d9698610992182314538ccdf14cb260d8c8bd02bc60ce4044",
               "state.npz": "a0b166e7ac1c524f87f812e782ad27cf68d6935b82cedf78e98171f02a3e9669",
               "frozen.pkl": "46e65af0cf7478877a2b78b085f1164b7507f0d4a10fe9345324d0ac0d8cedd7"}
EXPECT_HOT = {"run.json": "c3366afee028e5cc0261c0017fcd9efbd204f4668fdf7bf139cda08dad51be0b",
              "state.npz": "058b6efa564999cd65cedc8addfc37de01a98e5a4e9ca36575ed3f128b8e733b",
              "frozen.pkl": "ac7baac46a98b39e9ad4ea5f3c1822f825c2d3d4845257877f2d8ce54180dee3"}
AMBIENT_K = 298.15
MOLAR_C = float(atomic_weight("C")) * 1.0e-3
QUANTITIES = ("T_FRB_K", "X_C", "CO", "CO2", "H2", "CH4", "H2O")
CAPTURE = ("migration_free", "migration_hover", "ash_migration_free", "ash_migration_hover",
           "ash_release_free", "ash_release_hover")
_CAP: dict = {}
_ORIGINAL = residual_mod._Context.ashes


def _capture(self):
    _CAP.update({name: np.array(getattr(self, name), copy=True) for name in CAPTURE})
    return _ORIGINAL(self)


residual_mod._Context.ashes = _capture


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def expected_hashes() -> dict:
    t31 = json.loads(T33_LEDGER.read_text(encoding="utf-8"))["identity"]["files"]
    return {"A": {name: t31[name] for name in FILES}, "COLD": dict(EXPECT_COLD), "HOT": dict(EXPECT_HOT)}


def verify() -> dict:
    out, blocked = {}, []
    for label, expected in expected_hashes().items():
        folder, files = SNAPSHOTS[label], {}
        for name, want in expected.items():
            path = folder / name
            got = sha256_file(path) if path.is_file() else None
            files[name] = {"expected": want, "actual": got,
                           "status": "MISSING" if got is None else "OK" if got == want else "HASH_MISMATCH"}
            if got != want:
                blocked.append(f"{folder.name}/{name} {files[name]['status']}")
        out[label] = {"dir": str(folder.relative_to(ROOT)), "files": files}
    if blocked:
        print("BLOCKED_MISSING_SNAPSHOT:", "; ".join(blocked))
        raise SystemExit(2)
    return out


def load(label: str, ledger: bool = False) -> dict:
    folder = SNAPSHOTS[label]
    frozen = pickle.loads((folder / "frozen.pkl").read_bytes())
    vector = np.load(folder / "state.npz")["x"]
    _CAP.clear()
    result = evaluate_residual(vector, frozen, ledger=ledger)
    return {"label": label, "frozen": frozen, "vector": vector, "result": result, "captured": dict(_CAP),
            "state": unpack_state(vector, frozen),
            "run": json.loads((folder / "run.json").read_text(encoding="utf-8"))}


def ratios(snapshot: dict, physical) -> dict:
    frozen = snapshot["frozen"]
    got = block_ratios(evaluate_residual(snapshot["vector"], frozen).values, _blocks(frozen, *_references(physical)))
    return {key: float(got[key]) for key in ("gas", "solid", "energy")}


def measure(snapshot: dict, physical) -> dict:
    frozen, state = snapshot["frozen"], snapshot["state"]
    heights = np.full(state.freeboard_temperature_k.shape, float(frozen.freeboard_height_m))
    return _measurements(state, physical, heights)


def premises(snapshot: dict, replay: dict) -> dict:
    """ADR 0012 数值前提的逐项判定。只用快照自带的记录与本次只读重放，不重解。"""
    run, diagnostics = snapshot["run"], snapshot["run"]["diagnostics"]
    balance = run.get("balance") or {}
    tolerance = float(SolverConfig().residual_tolerance)
    rounds = diagnostics.get("rounds") or []
    final = diagnostics.get("final_check") or {}
    peak = diagnostics.get("bed_temperature_peak") or {}
    return {
        "residuals": replay, "residuals_met": all(value <= tolerance for value in replay.values()),
        "recheck_2b": diagnostics.get("consistent") is not None, "recheck_ratios": run.get("ratios"),
        "outer_aligned": bool(rounds and rounds[-1].get("outer") is not None),
        "outer_last": rounds[-1].get("outer") if rounds else None,
        "balance_ok": bool(balance.get("ok")), "balance_ratios": balance.get("ratios"),
        "heat_w": balance.get("heat_w"), "heat_target_w": balance.get("heat_target_w"),
        "heat_relative": balance.get("heat_relative"), "k_w": balance.get("k_w"),
        "nonnegative": run.get("nonnegative"), "bottom_relative": diagnostics.get("bottom_relative"),
        "bottom_ok": (diagnostics.get("bottom_relative") or 1.0) <= tolerance,
        "inert_negative_cells": final.get("inert_negative_cells"),
        "final_check_ok": bool(final.get("ok")),
        "ash_relative": diagnostics.get("consistent_ash_relative"),
        "bed_peak": {k: v for k, v in peak.items() if k != "per_round"},
        "negative_floor": {k: (diagnostics.get("negative_floor") or {}).get(k) for k in ("applied", "count")},
    }


def carbon(snapshot: dict, physical) -> dict:
    """自由空间出口边界的碳与随行固体账，逐粒级。ADR 0040 第 5 项、ADR 0038。"""
    frozen, state, result, held = (snapshot["frozen"], snapshot["state"], snapshot["result"], snapshot["captured"])
    by_class = {name: getattr(result, f"redirect_{name}_by_class_kg_s") for name in ("char", "ash", "fuel")}
    items = ()
    if frozen.hover_closure != "A" and held:
        items = redirect_ledger(frozen, state, held["migration_free"], held["migration_hover"],
                                held["ash_migration_free"], held["ash_migration_hover"],
                                held["ash_release_free"], held["ash_release_hover"])
    enthalpy = np.zeros(frozen.n_class)
    for item in items:
        enthalpy[int(item["klass"])] += float(item["enthalpy"])
    classes = []
    for klass in range(frozen.n_class):
        lift = float(frozen.a_free_per_s[0, klass] + frozen.a_hover_per_s[0, klass])
        char = lift * float(state.freeboard_char_free_kg[0, klass])
        ash = lift * float(state.freeboard_ash_free_kg[0, klass])
        fuel = float(frozen.fuel_up_free_kg_s[0, klass])
        redirect = {name: float(by_class[name][klass]) for name in ("char", "ash", "fuel")}
        thrown = float(frozen.k_auf_per_s[0]) * float(state.bed_char_kg[0, klass])
        generated = float(np.sum(np.asarray(frozen.char_gen_free_kg_s)[:, klass]))
        classes.append({
            "class": klass + 1, "diameter_m": float(frozen.diameter_m[klass]),
            "entrained_char_kg_s": char, "entrained_ash_kg_s": ash, "entrained_fuel_kg_s": fuel,
            "redirect_char_kg_s": redirect["char"], "redirect_ash_kg_s": redirect["ash"],
            "redirect_fuel_kg_s": redirect["fuel"],
            "total_char_kg_s": char + redirect["char"], "total_ash_kg_s": ash + redirect["ash"],
            "total_fuel_kg_s": fuel + redirect["fuel"], "total_char_mol_c_s": (char + redirect["char"]) / MOLAR_C,
            "redirect_source_enthalpy_w": float(enthalpy[klass]),
            "bed_surface_ejection_char_kg_s": thrown, "freeboard_generated_char_kg_s": generated,
            "freeboard_char_inflow_kg_s": thrown + generated,
            "redirect_share_of_freeboard_inflow": None if thrown + generated == 0.0
            else redirect["char"] / (thrown + generated),
        })
    keys = ("entrained_char_kg_s", "entrained_ash_kg_s", "entrained_fuel_kg_s", "redirect_char_kg_s",
            "redirect_ash_kg_s", "redirect_fuel_kg_s", "total_char_kg_s", "total_ash_kg_s", "total_fuel_kg_s",
            "total_char_mol_c_s", "redirect_source_enthalpy_w", "bed_surface_ejection_char_kg_s",
            "freeboard_generated_char_kg_s", "freeboard_char_inflow_kg_s")
    total = {key: float(sum(row[key] for row in classes)) for key in keys}
    exit_gas = state.freeboard_gas_mol_s[0]
    gas_carbon = {name: float(exit_gas[index]) * atoms(name).get("C", 0) for index, name in enumerate(GAS_SPECIES)}
    dry_carbon = float(physical.carbon_mass_fraction_wf) * (1.0 - float(physical.moisture_mass_fraction))
    fuel_carbon = float(_fuel_moles(physical, float(frozen.fuel_feed_kg_s.sum()))[0])
    drain_char = float(frozen.drain_char_kg_s.sum())
    fuel_normal_kg_s = float(frozen.fuel_exit_bed_kg_s.sum() + frozen.fuel_up_free_kg_s[0].sum())
    fuel_redirect_kg_s = float(result.redirect_fuel_kg_s)
    fuel_leave = fuel_normal_kg_s + fuel_redirect_kg_s
    total.update({
        "gas_carbon_mol_s": sum(gas_carbon.values()),
        "tar_carbon_mol_s": gas_carbon.get("C6H6", 0.0) + gas_carbon.get("C10H8", 0.0),
        "fuel_carbon_in_mol_s": fuel_carbon, "drain_char_kg_s": drain_char,
        "drain_char_mol_c_s": drain_char / MOLAR_C,
        # 未转化燃料：普通带出（床底出口 + 顶格自由态）与 C 的改送分别列，合计只计一次。
        "fuel_leaving_normal_kg_s": fuel_normal_kg_s, "fuel_leaving_redirect_kg_s": fuel_redirect_kg_s,
        "fuel_leaving_kg_s": fuel_leave,
        "fuel_leaving_normal_carbon_mol_s": fuel_normal_kg_s * dry_carbon / MOLAR_C,
        "fuel_leaving_redirect_carbon_mol_s": fuel_redirect_kg_s * dry_carbon / MOLAR_C,
        "fuel_leaving_carbon_mol_s": fuel_leave * dry_carbon / MOLAR_C,
        # 悬停库存是 kg（滞留量），不是流率；与上面的 mol C/s 流率字段不可混读。
        "hover_char_inventory_kg": float(state.freeboard_char_hover_kg.sum()),
        "hover_char_inventory_mol_c": float(state.freeboard_char_hover_kg.sum()) / MOLAR_C,
        "redirect_enthalpy_w": float(result.redirect_enthalpy_w),
        "closure_residual_mol_c_s": fuel_carbon - sum(gas_carbon.values()) - total["total_char_mol_c_s"]
        - drain_char / MOLAR_C - fuel_leave * dry_carbon / MOLAR_C,
    })
    return {"classes": classes, "total": total}


def reactions(snapshot: dict) -> dict:
    """converged 解自带的 reaction_ledger 的只读汇总。R8 取 q["H2O"]：正值为产水。"""
    records = (snapshot["run"].get("diagnostics") or {}).get("reaction_ledger", {}).get("records") or []

    def total(reaction, species, zone=None, phase=None):
        return float(sum(float(item["q"].get(species, 0.0)) for item in records
                         if item["reaction"] == reaction and (zone is None or item["zone"] == zone)
                         and (phase is None or item["phase"] == phase)))

    def row(zone, phase):
        return {"R2_water_mol_s": -total("R2", "H2O", zone, phase),
                "R8_water_signed_mol_s": total("R8", "H2O", zone, phase),
                "R5_o2_mol_s": -total("R5", "O2", zone, phase), "R6_o2_mol_s": -total("R6", "O2", zone, phase),
                "R10_o2_mol_s": -total("R10", "O2", zone, phase),
                "R11_water_mol_s": -total("R11", "H2O", zone, phase)}
    zones = {f"{zone}/{phase}": row(zone, phase) for zone in ("bed", "freeboard")
             for phase in sorted({item["phase"] for item in records if item["zone"] == zone})}
    furnace = row(None, None)
    furnace["R2_water_free_and_bed_mol_s"] = -(total("R2", "H2O", "bed") + total("R2", "H2O", "freeboard", "free"))
    furnace["R2_water_hover_mol_s"] = -total("R2", "H2O", "freeboard", "hover")
    return {"zones": zones, "furnace": furnace, "records": len(records)}


def wall(snapshot: dict) -> dict:
    """均一 k_W 的两区散热，与驱动 _wall_heat 同一面积口径。ADR 0029、ADR 0061。"""
    frozen, state = snapshot["frozen"], snapshot["state"]
    out = {"k_w_w_m2_k": float(frozen.k_w_w_m2_k), "total_w": float(_wall_heat(state, frozen))}
    for zone, temperatures, height in (("bed", state.bed_temperature_k, frozen.bed_height_m),
                                       ("freeboard", state.freeboard_temperature_k, frozen.freeboard_height_m)):
        coefficient = frozen.k_w_w_m2_k * (float(getattr(frozen, "wall_kw_bed_ratio", 1.0)) if zone == "bed" else 1.0)
        out[f"q_w_{zone}_w"] = float(sum(
            coefficient * wall_area_m2(zone, index, len(temperatures), height, frozen.bed_diameter_m,
                                       frozen.freeboard_diameter_m) * (float(value) - AMBIENT_K)
            for index, value in enumerate(temperatures)))
    return out


def seven(models: dict, targets) -> list:
    """七项：A、C、C−A、有符号差、容差、读数误差、strict 内窗、距最近边界。判定由 judge 给出。"""
    rows = []
    for target in targets:
        if not target.present:
            rows.append({"quantity": target.quantity, "present": False})
            continue
        row = {"quantity": target.quantity, "sim": target.sim, "tolerance": target.upper - target.sim,
               "est_error": target.est_error, "nominal_low": target.lower, "nominal_high": target.upper,
               "strict_low": target.lower + target.est_error, "strict_high": target.upper - target.est_error}
        for label in ("A", "C"):
            if label not in models:
                row[label] = None
                continue
            value = float(models[label][target.quantity])
            distance = distance_to_interval(value, target.lower, target.upper)
            row[label] = {"value": value, "signed_gap": value - target.sim,
                          "distance_to_boundary": distance if target.lower <= value <= target.upper else -distance,
                          "strict_ok": target.lower + target.est_error <= value <= target.upper - target.est_error}
        row["delta"] = None if "A" not in models or "C" not in models else row["C"]["value"] - row["A"]["value"]
        rows.append(row)
    return rows


def judge_one(model: dict, targets, premise) -> dict:
    measured = {target.quantity: Measurement(float(model[target.quantity]), target.unit, target.basis)
                for target in targets if target.present}
    verdict = judge(CASE_ID, measured, targets, premise)
    return {"status": verdict.status,
            "quantities": [{"quantity": item.quantity, "status": item.status, "value": item.value,
                            "distance": item.distance_to_boundary} for item in verdict.quantities]}


def gate(gates: list, where: str, left: float, right: float) -> None:
    gates.append({"where": where, "left": float(left), "right": float(right),
                  "relative": 0.0 if left == right else abs(left - right) / max(abs(right), 1e-300)})


def main() -> None:
    started = time.monotonic()
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError("超过 300 s 硬超时")))
    signal.setitimer(signal.ITIMER_REAL, 300.0)
    hashes = verify()
    physical = assemble_case(CASE_FILE, "1").physical
    targets = acceptance_targets(CASE_ID, ROOT / "data" / "digitized")
    snapshots = {label: load(label, ledger=label == "A") for label in ("A", "COLD", "HOT")}
    gates, models, walls, chemistry, carbon_rows, premises_rows, replays = [], {}, {}, {}, {}, {}, {}
    for label, snapshot in snapshots.items():
        run = snapshot["run"]
        replays[label] = ratios(snapshot, physical)
        if run.get("status") != "CONVERGED":
            premises_rows[label] = {"status": run.get("status"), "reason": run.get("reason"),
                                    "rounds": run.get("rounds"), "iterations": run.get("iterations"),
                                    "elapsed_s": run.get("elapsed_s"),
                                    "round1_ratios": replays[label],
                                    "round1_outer": (run["diagnostics"].get("rounds") or [{}])[-1].get("outer")}
            continue
        models[label] = measure(snapshot, physical)
        for key, got in replays[label].items():
            gate(gates, f"{label} 残差重放 {key}", got, float(run["ratios"][key]))
        for name in QUANTITIES:
            gate(gates, f"{label} 验收量重算 {name}", models[label][name], float(run["measurements"][name]))
        premises_rows[label] = premises(snapshot, replays[label])
        walls[label] = wall(snapshot)
        chemistry[label] = reactions(snapshot)
        carbon_rows[label] = carbon(snapshot, physical)
        totals, result = carbon_rows[label]["total"], snapshot["result"]
        for name in ("char", "ash", "fuel"):
            gate(gates, f"{label} 改送{name}逐粒级和", totals[f"redirect_{name}_kg_s"],
                 float(getattr(result, f"redirect_{name}_kg_s")))
        gate(gates, f"{label} 改送源温焓逐项和", totals["redirect_source_enthalpy_w"],
             float(result.redirect_enthalpy_w))
        gate(gates, f"{label} X_C 与碳账一致",
             100.0 * totals["gas_carbon_mol_s"] / totals["fuel_carbon_in_mol_s"], models[label]["X_C"])
        gates.append({"where": f"{label} 碳账闭合（残余 / 入炉碳）", "left": totals["closure_residual_mol_c_s"],
                      "right": totals["fuel_carbon_in_mol_s"],
                      "relative": abs(totals["closure_residual_mol_c_s"]) / totals["fuel_carbon_in_mol_s"]})
    verdicts = {}
    for label in ("A", "HOT"):
        row = premises_rows[label]
        verdicts[label] = judge_one(models[label], targets, Premises(
            residuals_met=bool(row["residuals_met"]), balance_closed=bool(row["balance_ok"]),
            state_finite_nonnegative=bool(row["nonnegative"])))
    ledger = {
        "task": "T40", "case": CASE_ID,
        "status": {label: snapshots[label]["run"].get("status") for label in snapshots},
        "identity": {"execution_commit": EXECUTION_COMMIT, "case_sha256": sha256_file(CASE_FILE),
                     "snapshots": hashes},
        "config": {"s14_diff_vs_default": {"hover_closure": [SolverConfig().hover_closure,
                                                             config_for("S14").hover_closure]},
                   "run_limits": {"outer_round_limit": 26, "wall_timeout_s": 28800.0},
                   "hotstart": {"source": ".scratch/t35/1x", "o2_floor_mol_s": 1e-24,
                                "o2_slots_nudged": len(snapshots["HOT"]["run"]["restart"]["o2_slot_names"]),
                                "o2_slot_names": snapshots["HOT"]["run"]["restart"]["o2_slot_names"],
                                "dropped": snapshots["HOT"]["run"]["restart"]["dropped"]}},
        "run": {label: {key: snapshots[label]["run"].get(key) for key in
                        ("status", "reason", "rounds", "iterations", "elapsed_s", "ratios", "balance", "nonnegative")}
                for label in snapshots},
        "precheck": json.loads((SNAPSHOTS["HOT"] / "precheck.json").read_text(encoding="utf-8")),
        "premises": premises_rows, "measurements": {"recomputed": models, "ratios_replay": replays},
        "seven": seven({"A": models["A"], "C": models["HOT"]}, targets), "judgement": verdicts,
        "carbon": carbon_rows, "reactions": chemistry, "wall": walls, "gates": gates, "notes": {},
        "elapsed_s": time.monotonic() - started,
    }
    signal.setitimer(signal.ITIMER_REAL, 0.0)
    out = Path(__file__).resolve().parent / "ledger.json"
    out.write_text(json.dumps(ledger, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("hashes OK; gates", len(gates), "worst relative",
          f"{max((row['relative'] for row in gates), default=0.0):.3e}")
    print("status", ledger["status"])
    for label in ("A", "HOT"):
        print(label, ledger["judgement"][label]["status"], "X_C", models[label]["X_C"],
              "T_FRB", models[label]["T_FRB_K"])
    print("X_C A − C =", models["A"]["X_C"] - models["HOT"]["X_C"])
    print("ledger written", out, f"{ledger['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
