"""T40 离线只读后处理：T31（闭合 A）与 .scratch/t40（闭合 C）的验收差额、出口焦炭碳账与反应／散热汇总。

保留（可复现）：只读 ``evaluate_residual``（A 侧另开一次 ``ledger=True``），不调 Newton、预计算或任何
耦合求解；单次硬超时 300 s。快照缺失或 SHA-256 与登记值不符时输出 ``BLOCKED_MISSING_SNAPSHOT`` 并以
状态 2 退出，不触发求解器。导入 ``hamel`` 前把仓库根插入 ``sys.path``，任意 cwd 可跑。

C 侧未收敛（``DOMAIN_STOP``）时本脚本**不产出**七项差额与 C 侧碳账：只登记失败记录，并对驱动留下的
末态快照做只读残差重放与灰存量诊断。该末态属于外层第 1 轮、φ = 0,3，不是工况解。
"""
from __future__ import annotations

import hashlib
import json
import pickle
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.cases.config import SolverConfig  # noqa: E402
from hamel.cases.judge import Measurement, Premises, distance_to_interval, judge  # noqa: E402
from hamel.cases.targets import acceptance_targets  # noqa: E402
from hamel.properties.data import GAS_SPECIES, atomic_weight, atoms  # noqa: E402
from hamel.solver.driver import _blocks, _fuel_moles, _measurements, _references, _wall_heat, block_ratios  # noqa: E402
from hamel.solver.residual import evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402
from tools.campaign import config_for  # noqa: E402

CASE_ID = "CASE_VTT_PRESSURIZED_1"
CASE_FILE = ROOT / "data" / "cases" / "vtt_pressurized.json"
T33_LEDGER = ROOT / "reports" / "t33-bed-to-secondary-audit" / "ledger.json"
SNAPSHOTS = {"A": ROOT / ".scratch" / "t31", "C": ROOT / ".scratch" / "t40"}
FILES = ("run.json", "state.npz", "frozen.pkl")
# T40 快照的登记哈希：本卡运行结束后写入，逐字见 report.md 的 identity 一节。
EXPECTED_T40 = {
    "run.json": "0a9fc5cc5391765d9698610992182314538ccdf14cb260d8c8bd02bc60ce4044",
    "state.npz": "a0b166e7ac1c524f87f812e782ad27cf68d6935b82cedf78e98171f02a3e9669",
    "frozen.pkl": "46e65af0cf7478877a2b78b085f1164b7507f0d4a10fe9345324d0ac0d8cedd7",
}
AMBIENT_K = 298.15
MOLAR_C = float(atomic_weight("C")) * 1.0e-3
QUANTITIES = ("T_FRB_K", "X_C", "CO", "CO2", "H2", "CH4", "H2O")
REASON = re.compile(r"T = ([0-9.eE+-]+) kg/s，E₀ = ([0-9.eE+-]+)，E₁ = ([0-9.eE+-]+)，w_f = ([0-9.eE+-]+)")
def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()
def expected_hashes() -> dict:
    t31 = json.loads(T33_LEDGER.read_text(encoding="utf-8"))["identity"]["files"]
    return {"A": {name: t31[name] for name in FILES}, "C": dict(EXPECTED_T40)}
def verify() -> dict:
    """A 的期望值取自 T33 账本，C 的取自本文件登记的 EXPECTED_T40。缺失或失配即 BLOCKED。"""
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
def load(label: str) -> dict:
    folder = SNAPSHOTS[label]
    frozen = pickle.loads((folder / "frozen.pkl").read_bytes())
    vector = np.load(folder / "state.npz")["x"]
    return {"label": label, "frozen": frozen, "vector": vector, "result": evaluate_residual(vector, frozen),
            "state": unpack_state(vector, frozen),
            "run": json.loads((folder / "run.json").read_text(encoding="utf-8"))}
def ratios(snapshot: dict, physical) -> dict:
    """只读重放三块归一残差。"""
    frozen = snapshot["frozen"]
    got = block_ratios(evaluate_residual(snapshot["vector"], frozen).values,
                       _blocks(frozen, *_references(physical)))
    return {key: float(got[key]) for key in ("gas", "solid", "energy")}
def measure(snapshot: dict, physical) -> dict:
    frozen, state = snapshot["frozen"], snapshot["state"]
    return _measurements(state, physical, np.full(state.freeboard_temperature_k.shape,
                                                 float(frozen.freeboard_height_m)))
def ash_state(snapshot: dict) -> dict:
    """末态的灰存量与顶部带出灰。E = Σ a_free[0,k]·m_ash,free[0,k]，闭合 C 另加改送灰（ADR 0026、0055）。"""
    frozen, state, result = snapshot["frozen"], snapshot["state"], snapshot["result"]
    top = float((frozen.a_free_per_s[0] * state.freeboard_ash_free_kg[0]).sum())
    if frozen.hover_closure == "C":
        top += float(result.redirect_ash_kg_s)
    target = float(frozen.ash_target_kg_s)
    return {"top_ash_outflow_kg_s": top, "ash_target_kg_s": target,
            "ash_relative": None if target <= 0.0 else abs(top - target) / target,
            "freeboard_ash_free_kg": float(state.freeboard_ash_free_kg.sum()),
            "freeboard_ash_hover_kg": float(state.freeboard_ash_hover_kg.sum()),
            "freeboard_char_free_kg": float(state.freeboard_char_free_kg.sum()),
            "ash_gen_free_kg_s": float(np.asarray(frozen.ash_gen_free_kg_s).sum()),
            "char_gen_free_kg_s": float(np.asarray(frozen.char_gen_free_kg_s).sum()),
            "bed_char_bottom_kg": float(state.bed_char_kg[0].sum()),
            "k_auf_bottom_per_s": float(frozen.k_auf_per_s[0]),
            "fly_ash_fraction": float(frozen.fly_ash_fraction),
            "redirect_ash_kg_s": float(result.redirect_ash_kg_s),
            "hover_closure": frozen.hover_closure}
def carbon(snapshot: dict, physical) -> dict:
    """自由空间出口边界的碳与随行固体账，逐粒级。ADR 0040 第 5 项、ADR 0038。只对收敛解有意义。"""
    frozen, state, result = snapshot["frozen"], snapshot["state"], snapshot["result"]
    classes = []
    by_class = {name: getattr(result, f"redirect_{name}_by_class_kg_s") for name in ("char", "ash", "fuel")}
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
            "total_fuel_kg_s": fuel + redirect["fuel"],
            "total_char_mol_c_s": (char + redirect["char"]) / MOLAR_C,
            "bed_surface_ejection_char_kg_s": thrown, "freeboard_generated_char_kg_s": generated,
            "freeboard_char_inflow_kg_s": thrown + generated,
            "redirect_share_of_freeboard_inflow": None if thrown + generated == 0.0
            else redirect["char"] / (thrown + generated),
        })
    total = {key: float(sum(row[key] for row in classes)) for key in
             ("entrained_char_kg_s", "entrained_ash_kg_s", "entrained_fuel_kg_s", "redirect_char_kg_s",
              "redirect_ash_kg_s", "redirect_fuel_kg_s", "total_char_kg_s", "total_ash_kg_s", "total_fuel_kg_s",
              "total_char_mol_c_s", "bed_surface_ejection_char_kg_s", "freeboard_generated_char_kg_s",
              "freeboard_char_inflow_kg_s")}
    exit_gas = state.freeboard_gas_mol_s[0]
    gas_carbon = {name: float(exit_gas[index]) * atoms(name).get("C", 0) for index, name in enumerate(GAS_SPECIES)}
    dry_carbon = float(physical.carbon_mass_fraction_wf) * (1.0 - float(physical.moisture_mass_fraction))
    fuel_carbon = float(_fuel_moles(physical, float(frozen.fuel_feed_kg_s.sum()))[0])
    drain_char = float(frozen.drain_char_kg_s.sum())
    fuel_leave = float(frozen.fuel_exit_bed_kg_s.sum() + frozen.fuel_up_free_kg_s[0].sum())
    total.update({
        "gas_carbon_mol_s": sum(gas_carbon.values()),
        "tar_carbon_mol_s": gas_carbon.get("C6H6", 0.0) + gas_carbon.get("C10H8", 0.0),
        "fuel_carbon_in_mol_s": fuel_carbon, "drain_char_kg_s": drain_char,
        "drain_char_mol_c_s": drain_char / MOLAR_C, "fuel_leaving_kg_s": fuel_leave,
        "fuel_leaving_carbon_mol_s": fuel_leave * dry_carbon / MOLAR_C,
        "hover_char_retained_kg_s": float(state.freeboard_char_hover_kg.sum()),
        "redirect_enthalpy_w": float(result.redirect_enthalpy_w),
        "closure_residual_mol_c_s": fuel_carbon - sum(gas_carbon.values()) - total["total_char_mol_c_s"]
        - drain_char / MOLAR_C - fuel_leave * dry_carbon / MOLAR_C,
    })
    return {"classes": classes, "total": total}
def seven(models: dict, targets) -> list:
    """七项：A、C、C−A、有符号差、容差、读数误差、strict 内窗、距最近边界。逐项判定见 judge。"""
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
                row[label] = row["delta"] = None
                continue
            value = float(models[label][target.quantity])
            distance = distance_to_interval(value, target.lower, target.upper)
            row[label] = {"value": value, "signed_gap": value - target.sim,
                          "distance_to_boundary": distance if target.lower <= value <= target.upper else -distance,
                          "strict_ok": target.lower + target.est_error <= value <= target.upper - target.est_error}
        if "A" in models and "C" in models:
            row["delta"] = row["C"]["value"] - row["A"]["value"]
        rows.append(row)
    return rows
def judge_one(model: dict, targets, premises) -> dict:
    measured = {target.quantity: Measurement(float(model[target.quantity]), target.unit, target.basis)
                for target in targets if target.present}
    verdict = judge(CASE_ID, measured, targets, premises)
    return {"status": verdict.status,
            "quantities": [{"quantity": item.quantity, "status": item.status,
                            "value": item.value, "distance": item.distance_to_boundary}
                           for item in verdict.quantities]}
def gate(gates: list, where: str, left: float, right: float) -> None:
    gates.append({"where": where, "left": float(left), "right": float(right),
                  "relative": 0.0 if left == right else abs(left - right) / max(abs(right), 1e-300)})
def settings() -> dict:
    """A.3：S14 相对工况默认配置的逐字段差；另记本次真正传入的运行上限。只有 hover_closure 由 A 变 C。"""
    from dataclasses import replace
    base = SolverConfig()
    s14 = config_for("S14")
    effective = replace(s14, outer_round_limit=26, wall_timeout_s=28800.0)
    fields = {name: getattr(effective, name) for name in effective.__dataclass_fields__}
    diff = {name: [getattr(base, name), getattr(s14, name)] for name in fields
            if getattr(s14, name) != getattr(base, name)}
    return {"fields": {name: repr(value) if isinstance(value, float) else value for name, value in fields.items()},
            "n_fields": len(fields), "diff_config_for_vs_default": diff,
            "run_limits": {"outer_round_limit": 26, "wall_timeout_s": 28800.0, "artifact_dir": ".scratch/t40"},
            "only_hover_closure": list(diff) == ["hover_closure"]}
def failure(run: dict) -> dict:
    """把 DOMAIN_STOP 的原因串拆成 T、E₀、E₁、w_f 与两个比值。不解读物理。"""
    match = REASON.search(str(run.get("reason") or ""))
    parsed = None if match is None else dict(zip(("T", "E0", "E1", "w_f"), map(float, match.groups())))
    if parsed and parsed["T"] > 0.0:
        parsed["E0_over_T"] = parsed["E0"] / parsed["T"]
        parsed["E1_over_T"] = parsed["E1"] / parsed["T"]
        parsed["coarse_excess"] = (parsed["E0"] - parsed["T"]) / parsed["T"]
    return {"status": run.get("status"), "reason": run.get("reason"), "rounds": run.get("rounds"),
            "iterations": run.get("iterations"), "elapsed_s": run.get("elapsed_s"), "parsed": parsed}
def main() -> None:
    started = time.monotonic()
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError("超过 300 s 硬超时")))
    signal.setitimer(signal.ITIMER_REAL, 300.0)
    hashes = verify()
    physical = assemble_case(CASE_FILE, "1").physical
    targets = acceptance_targets(CASE_ID, ROOT / "data" / "digitized")
    snapshots = {label: load(label) for label in ("A", "C")}
    gates, models, walls, notes = [], {}, {}, {}
    for label, snapshot in snapshots.items():
        run, replay = snapshot["run"], ratios(snapshot, physical)
        wall = {"k_w_w_m2_k": float(snapshot["frozen"].k_w_w_m2_k),
                "total_w": float(_wall_heat(snapshot["state"], snapshot["frozen"]))}
        if run.get("status") == "CONVERGED":
            walls[label] = wall
            models[label] = measure(snapshot, physical)
            for key, got in replay.items():
                gate(gates, f"{label} 残差重放 {key}", got, float(run["ratios"][key]))
            for name in QUANTITIES:
                gate(gates, f"{label} 验收量重算 {name}", models[label][name], float(run["measurements"][name]))
        else:
            state = ash_state(snapshot)
            gate(gates, f"{label} 灰相对差重算", state["ash_relative"],
                 float(run["diagnostics"]["rounds"][0]["ash_relative"]))
            notes[label] = {"journal_last_gas": float(run["diagnostics"]["rounds"][0]["newton"][-1]["blocks"]["gas"]),
                            "replay_gas": replay["gas"],
                            "note": "牛顿日志最后一行的 blocks 不是末态残差；以内层 CONVERGED 与本次重放值为准"}
    failed = [label for label in snapshots if snapshots[label]["run"].get("status") != "CONVERGED"]
    ledger = {
        "task": "T40", "case": CASE_ID, "status": {label: snapshots[label]["run"].get("status") for label in snapshots},
        "identity": {"execution_commit": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                                        capture_output=True, text=True).stdout.strip(),
                     "case_sha256": sha256_file(CASE_FILE), "snapshots": hashes},
        "config": settings(),
        "run": {label: {key: snapshots[label]["run"].get(key) for key in
                        ("status", "reason", "rounds", "iterations", "elapsed_s", "ratios", "balance", "nonnegative")}
                for label in snapshots},
        "failure": {label: failure(snapshots[label]["run"]) for label in failed},
        "wall": walls,
        "measurements": {"A_only": models.get("A")},
        "seven": seven(models, targets),
        "judgement": {"A": judge_one(models["A"], targets, Premises(
            residuals_met=True, balance_closed=bool(snapshots["A"]["run"]["balance"]["ok"]),
            state_finite_nonnegative=bool(snapshots["A"]["run"]["nonnegative"]))) if "A" in models else None,
            "C": "未取得：DOMAIN_STOP，无验收量"},
        "carbon": {"A": carbon(snapshots["A"], physical) if "A" in models else None,
                   "C": "未取得：末态为外层第 1 轮 φ = 0,3，不是工况解"},
        "round1_diagnostic": {label: {"ratios_replay": ratios(snapshots[label], physical),
                                      "ash": ash_state(snapshots[label]),
                                      "wall_not_a_result": {"k_w_w_m2_k": float(snapshots[label]["frozen"].k_w_w_m2_k),
                                                            "total_w": float(_wall_heat(snapshots[label]["state"],
                                                                                        snapshots[label]["frozen"]))},
                                      "bed_peak": snapshots[label]["run"]["diagnostics"].get("bed_temperature_peak"),
                                      "initial_loops": snapshots[label]["run"]["diagnostics"].get("initial")}
                              for label in failed},
        "gates": gates, "notes": notes, "elapsed_s": time.monotonic() - started,
    }
    signal.setitimer(signal.ITIMER_REAL, 0.0)
    out = Path(__file__).resolve().parent / "ledger.json"
    out.write_text(json.dumps(ledger, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("hashes OK; gates", len(gates), "worst relative",
          f"{max((row['relative'] for row in gates), default=0.0):.3e}")
    print("status", ledger["status"], "config: only hover_closure =", ledger["config"]["only_hover_closure"],
          [f"{k} {v[0]}→{v[1]}" for k, v in ledger["config"]["diff_config_for_vs_default"].items()])
    for label in failed:
        print(label, "failure", json.dumps(ledger["failure"][label]["parsed"], ensure_ascii=False))
        print(label, "round-1 diagnostic", ledger["round1_diagnostic"][label]["ratios_replay"],
              "ash_relative", ledger["round1_diagnostic"][label]["ash"]["ash_relative"])
    print("seven 未取得 C 列；X_C A =", (models.get("A") or {}).get("X_C"))
    print("ledger written", out, f"{ledger['elapsed_s']:.2f}s")
if __name__ == "__main__":
    main()
