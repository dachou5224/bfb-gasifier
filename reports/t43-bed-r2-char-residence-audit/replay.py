"""T43 只读审计。基准 A 只调用一次 evaluate_residual(..., ledger=True)；零次全炉求解。任意 cwd；硬超时 300 s。"""
from __future__ import annotations

import hashlib
import json
import pickle
import signal
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.kinetics.heterogeneous import r2_steam_gasification_rate  # noqa: E402
from hamel.properties import molar_mass_kg_mol  # noqa: E402
from hamel.properties.data import GAS_SPECIES, atomic_weight, atoms  # noqa: E402
from hamel.solver.driver import _blocks, _fuel_moles, _references, block_ratios  # noqa: E402
from hamel.solver.residual import _phase_point, evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402

OUT = Path(__file__).resolve().parent / "ledger.json"
SNAP = ROOT / ".scratch" / "t35" / "1x"
FILES = ("state.npz", "frozen.pkl", "run.json")
EXPECT = {
    "state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
    "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
    "run.json": "2ec5275754f3e9f7f510e6f3ae927f4b73fe8ce32ba2e7449c6296e4a75a0e11",
}
# ADR 0023 表内算术平均径（m），最细在前。S6 的冻结定义，本脚本只在固定存量与蒸汽下重算速率。
ARITH = (6.45e-5, 1.75e-4, 3.75e-4, 6.05e-4, 8.55e-4, 1.5e-3, 2.575e-3)
# 式 (5.24) 旁印刷值 +131.4 kJ/mol C。参考焓口径，不是当地温度反应焓，不加进能量残差。
DH_KJ = 131.4
GATE = 1.0e-10
TARS = ("C6H6", "C10H8")
W = GAS_SPECIES.index("H2O")


def _die(code: int, token: str) -> None:
    print(token)
    raise SystemExit(code)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "MISSING"


def _dump(payload: dict) -> None:
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _norm(diff, scale) -> float:
    return abs(float(diff)) / float(scale)


def _load_json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def _found(blob, digest: str) -> bool:
    if isinstance(blob, str):
        return blob == digest
    if isinstance(blob, dict):
        return any(_found(v, digest) for v in blob.values())
    if isinstance(blob, list):
        return any(_found(v, digest) for v in blob)
    return False


def verify() -> dict:
    """加载前 exists() 与 SHA-256。任一缺失或失配即停。"""
    got = {name: _sha(SNAP / name) for name in FILES}
    bad = [name for name in FILES if got[name] != EXPECT[name]]
    ledgers = {
        "t35": "reports/t35-bed-exchange-coupled-diagnostic/ledger.json",
        "t37": "reports/t37-r2-factor-freeboard-transport-audit/ledger.json",
        "t40": "reports/t40-s14-hover-cold-start/ledger.json",
        "t42": "reports/t42-r8-wgs-rate-and-ash-catalysis-audit/ledger.json",
    }
    cross = {}
    for key, rel in ledgers.items():
        blob = _load_json(rel)
        cross[key] = {name: _found(blob, EXPECT[name]) for name in FILES}
    return {"dir": ".scratch/t35/1x", "files": got, "expected": EXPECT, "mismatch": bad,
            "ledger_contains_hash": cross, "status": "OK" if not bad else "MISSING"}


def _rates(frozen, state):
    """床区 8×7：外表面口径下的 R2。M=0 时面积与进度为 0，比面积记 None。"""
    rho, molar = float(frozen.rho_p_kg_m3), float(molar_mass_kg_mol("C_gr"))
    rows, extent = [], np.zeros((frozen.n_bed, frozen.n_class))
    for cell in range(frozen.n_bed):
        _y, conc, *_ = _phase_point(state.bed_gas_mol_s[cell, 0], state.bed_temperature_k[cell], frozen.bed_pressure_pa[cell])
        temperature = float(state.bed_temperature_k[cell])
        steam = float(conc[W])
        for klass, diameter in enumerate(frozen.diameter_m):
            mass = float(state.bed_char_kg[cell, klass])
            particle = rho * np.pi * float(diameter) ** 3 / 6.0
            count = 0.0 if mass == 0.0 else mass / particle
            area_one = float(np.pi * diameter ** 2)
            area = 0.0 if mass == 0.0 else 6.0 * mass / (rho * float(diameter))
            xi = 0.0 if mass == 0.0 else float(r2_steam_gasification_rate(
                mass, rho, float(diameter), steam, temperature).extent_mol_s)
            extent[cell, klass] = xi
            xi_s6 = 0.0 if mass == 0.0 else float(r2_steam_gasification_rate(
                mass, rho, ARITH[klass], steam, temperature).extent_mol_s)
            rows.append({
                "cell": cell, "k": klass + 1, "M_C_kg": mass, "d_m": float(diameter),
                "rho_P_kg_m3": rho, "N_C": count, "A_p_m2": area_one, "A_C_m2": area,
                "A_over_M_m2_kg": None if mass == 0.0 else area / mass,
                "C_H2O_mol_m3": steam, "T_K": temperature, "R2_mol_s": xi, "R2_kg_s": xi * molar,
                "S6_direct_R2_mol_s": xi_s6, "S6_direct_delta_mol_s": xi_s6 - xi,
            })
    return rows, extent


def _species(result, n_bed: int) -> dict:
    """床区悬浮相 R1–R4 的带符号 q。R2 的 −q_H2O、q_CO、q_H2 应对齐进度。"""
    book = {}
    for rec in result.ledger or []:
        if rec["zone"] != "bed" or rec["phase"] != "suspension":
            continue
        if rec["reaction"] not in ("R1", "R2", "R3", "R4"):
            continue
        slot = book.setdefault((int(rec["cell"]), rec["reaction"]), {})
        for name, value in rec["q"].items():
            slot[name] = slot.get(name, 0.0) + float(value)
    rows = []
    for cell in range(n_bed):
        item = {"cell": cell}
        for reaction in ("R1", "R2", "R3", "R4"):
            q = book.get((cell, reaction), {})
            item[reaction] = {name: q.get(name, 0.0) for name in ("C", "H2O", "CO", "H2", "CO2", "O2", "CH4")}
        rows.append(item)
    return {"cells": rows}


def _bed_flows(frozen, state, result):
    """式 (2.6) 在床区的各项。下标 0 是床面，末格是床底。"""
    mass = np.asarray(state.bed_char_kg, dtype=float)
    up = frozen.k_auf_per_s[:, None] * mass
    down = frozen.m_dot_ab_kg_s[:, None] * mass / frozen.geometric_mass_kg[:, None]
    back = np.zeros_like(mass)
    back[0] = frozen.b_free_per_s[-1] * state.freeboard_char_free_kg[-1]
    drain = np.zeros_like(mass)
    drain[-1] = frozen.drain_char_kg_s
    gen = np.asarray(frozen.char_gen_bed_kg_s, dtype=float)
    cons = np.asarray(result.char_consumption_bed_kg_s, dtype=float)
    mig_out = np.asarray(result.char_migration_bed_kg_s, dtype=float)
    mig_in = np.zeros_like(mass)
    mig_in[:, :-1] = mig_out[:, 1:]
    from_below = np.zeros_like(up)
    from_below[:-1] = up[1:]
    from_above = np.zeros_like(down)
    from_above[1:] = down[:-1]
    rebuilt = back - drain - up - down + from_below + from_above + gen - cons + mig_in - mig_out
    slots = np.zeros_like(mass)
    for slot in result.slots:
        if slot.zone == "bed" and slot.kind == "char":
            slots[slot.balance_index, slot.size_class] = float(result.values[slot.index])
    return {
        "up": up, "down": down, "back": back, "drain": drain, "gen": gen, "cons": cons,
        "mig_out": mig_out, "mig_in": mig_in, "from_below": from_below, "from_above": from_above,
        "rebuilt": rebuilt, "slots": slots,
    }

def _scale(mass, denom) -> float | None:
    """稳态库存／通量。分母非正记为不适用。不是颗粒年龄。"""
    return None if float(denom) <= 0.0 else float(mass) / float(denom)


def _residence(mass, flows, extent, molar: float) -> dict:
    cross = flows["up"] + flows["down"]
    rows = []
    for cell in range(mass.shape[0]):
        for klass in range(mass.shape[1]):
            stock = float(mass[cell, klass])
            rows.append({
                "cell": cell, "k": klass + 1, "stock_kg": stock,
                "cross_out_kg_s": float(cross[cell, klass]),
                "drain_kg_s": float(flows["drain"][cell, klass]),
                "tau_cross_s": _scale(stock, cross[cell, klass]),
                "tau_R2_s": _scale(stock, molar * extent[cell, klass]),
                "tau_R1_R4_s": _scale(stock, flows["cons"][cell, klass]),
                "tau_migration_s": _scale(stock, flows["mig_out"][cell, klass]),
            })
    gross = float(flows["up"][0].sum())
    net = gross - float(flows["back"][0].sum())
    leave = net + float(flows["drain"].sum())
    return {
        "cells": rows,
        "bed_stock_kg": float(mass.sum()),
        "surface_gross_up_kg_s": gross,
        "tau_bed_over_gross_up_s": _scale(mass.sum(), gross),
        "surface_net_plus_drain_kg_s": leave,
        "tau_bed_over_net_and_drain_s": _scale(mass.sum(), leave),
    }


def _carbon(frozen, state, physical, result) -> dict:
    """按 T40 的边界分列。干气不含两种焦油。"""
    molar = float(atomic_weight("C")) * 1.0e-3
    exit_gas = state.freeboard_gas_mol_s[0]
    gas = {name: float(exit_gas[i]) * atoms(name).get("C", 0) for i, name in enumerate(GAS_SPECIES)}
    tar = sum(gas.get(name, 0.0) for name in TARS)
    dry = sum(gas.values()) - tar
    lift = frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]
    top = lift * state.freeboard_char_free_kg[0]
    drain = np.asarray(frozen.drain_char_kg_s, dtype=float)
    dry_frac = float(physical.carbon_mass_fraction_wf) * (1.0 - float(physical.moisture_mass_fraction))
    fuel_out = float(frozen.fuel_exit_bed_kg_s.sum() + frozen.fuel_up_free_kg_s[0].sum() + result.redirect_fuel_kg_s)
    fuel_in = float(_fuel_moles(physical, float(frozen.fuel_feed_kg_s.sum()))[0])
    top_mol = float(top.sum()) / molar
    drain_mol = float(drain.sum()) / molar
    fuel_mol = fuel_out * dry_frac / molar
    closure = fuel_in - dry - tar - top_mol - drain_mol - fuel_mol
    return {
        "fuel_in_mol_s": fuel_in, "dry_gas_mol_s": dry, "tar_mol_s": tar,
        "top_char_mol_s": top_mol, "top_char_by_class_kg_s": top.tolist(),
        "drain_char_mol_s": drain_mol, "unconverted_fuel_mol_s": fuel_mol,
        "closure_mol_s": closure, "X_C_pct": 100.0 * (dry + tar) / fuel_in,
        "gas_by_species_mol_s": gas,
    }


def _cell_sum(flows, extent, molar: float) -> list:
    rows = []
    for cell in range(extent.shape[0]):
        rows.append({
            "cell": cell, "gen_kg_s": float(flows["gen"][cell].sum()),
            "cons_kg_s": float(flows["cons"][cell].sum()),
            "R2_mol_s": float(extent[cell].sum()), "R2_kg_s": float(extent[cell].sum()) * molar,
            "up_kg_s": float(flows["up"][cell].sum()), "down_kg_s": float(flows["down"][cell].sum()),
            "from_below_kg_s": float(flows["from_below"][cell].sum()),
            "from_above_kg_s": float(flows["from_above"][cell].sum()),
            "back_kg_s": float(flows["back"][cell].sum()), "drain_kg_s": float(flows["drain"][cell].sum()),
            "mig_in_kg_s": float(flows["mig_in"][cell].sum()), "mig_out_kg_s": float(flows["mig_out"][cell].sum()),
            "heat_kW_printed": float(extent[cell].sum()) * DH_KJ,
        })
    return rows


def _gates(extent, species, flows, carbon, run, ratios, anchors, n_ref, m_ref) -> dict:
    gaps = []

    def add(where, diff, scale):
        gaps.append({"where": where, "diff": float(diff), "scale": float(scale), "norm": _norm(diff, scale)})

    for cell, item in enumerate(species["cells"]):
        q = item["R2"]
        xi = float(extent[cell].sum())
        add(f"R2 cell {cell} vs -q_C", xi + q["C"], n_ref)
        add(f"R2 cell {cell} -q_H2O", xi + q["H2O"], n_ref)
        add(f"R2 cell {cell} q_CO", xi - q["CO"], n_ref)
        add(f"R2 cell {cell} q_H2", xi - q["H2"], n_ref)
        add(f"R2 cell {cell} vs T37", xi - anchors["r2_cell"][cell], n_ref)
    add("R2 bed vs T37", float(extent.sum()) - anchors["bed_r2"], n_ref)
    slot_gap = flows["rebuilt"] - flows["slots"]
    for cell in range(slot_gap.shape[0]):
        add(f"solid cell {cell}", float(np.max(np.abs(slot_gap[cell]))), m_ref)
    add("solid bed sum", float(slot_gap.sum()), m_ref)
    recorded = run["ratios"]
    for name in ("gas", "solid", "energy"):
        add(f"block {name}", ratios[name] - recorded[name], 1.0)
    external = run["balance"]["ratios"]["C"] * carbon["fuel_in_mol_s"]
    add("carbon vs external C", carbon["closure_mol_s"] - external, carbon["fuel_in_mol_s"])
    add("X_C vs run.json", carbon["X_C_pct"] - run["measurements"]["X_C"], 100.0)
    add("X_C vs T40", carbon["X_C_pct"] - anchors["X_C"], 100.0)
    add("fuel carbon vs T40", carbon["fuel_in_mol_s"] - anchors["fuel_in"], n_ref)
    add("top char vs T40", carbon["top_char_mol_s"] - anchors["top_char"], n_ref)
    for name, value in anchors["bed_control"].items():
        add(f"T37 {name}", value[0] - value[1], m_ref)
    worst = max(gaps, key=lambda item: item["norm"])
    return {"limit": GATE, "worst": worst, "rows": gaps, "status": "OK" if worst["norm"] <= GATE else "FAIL"}


def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_: _die(1, "TIMEOUT 300 s"))
    signal.alarm(300)
    checked = verify()
    if checked["status"] != "OK":
        _dump({"task": "T43", "verification": checked, "gates": {"status": "BLOCKED_MISSING_SNAPSHOT"}})
        _die(2, "BLOCKED_MISSING_SNAPSHOT")
    physical = assemble_case(ROOT / "data/cases/vtt_pressurized.json", "1").physical
    n_ref, m_ref, q_ref = (float(v) for v in _references(physical))
    vector = np.load(SNAP / "state.npz")["x"]
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes())
    run = json.loads((SNAP / "run.json").read_text(encoding="utf-8"))
    result = evaluate_residual(vector, frozen, ledger=True)
    state = unpack_state(vector, frozen)
    molar = float(molar_mass_kg_mol("C_gr"))
    rows, extent = _rates(frozen, state)
    species = _species(result, frozen.n_bed)
    flows = _bed_flows(frozen, state, result)
    mass = np.asarray(state.bed_char_kg, dtype=float)
    residence = _residence(mass, flows, extent, molar)
    carbon = _carbon(frozen, state, physical, result)
    cells = _cell_sum(flows, extent, molar)
    t37 = _load_json("reports/t37-r2-factor-freeboard-transport-audit/ledger.json")
    t40 = _load_json("reports/t40-s14-hover-cold-start/ledger.json")["carbon"]["A"]["total"]
    control = t37["t31"]["bed_control"]
    anchors = {
        "bed_r2": t37["probe_t31"]["bed_r2_mol_s"],
        "r2_cell": [t37["t31"]["r2_classes"][f"bed{i}_suspension"]["total_extent_mol_s"] for i in range(frozen.n_bed)],
        "X_C": 86.63883804995233, "fuel_in": t40["fuel_carbon_in_mol_s"],
        "top_char": t40["total_char_mol_c_s"],
        "bed_control": {
            "pyro_gen": (float(flows["gen"].sum()), control["pyro_gen_kg_s"]),
            "consumption": (float(flows["cons"].sum()), control["consumption_kg_s"]),
            "surface_up": (float(flows["up"][0].sum()), control["surface_up_kg_s"]),
            "return": (float(flows["back"].sum()), control["cone_return_kg_s"]),
            "drain": (float(flows["drain"].sum()), control["drain_kg_s"]),
        },
    }
    ratios = block_ratios(result.values, _blocks(frozen, n_ref, m_ref, q_ref))
    gates = _gates(extent, species, flows, carbon, run, ratios, anchors, n_ref, m_ref)
    surface, by_class = [], []
    for klass in range(frozen.n_class):
        up_k, back_k = float(flows["up"][0, klass]), float(flows["back"][0, klass])
        free_cons = float(result.char_consumption_free_kg_s[:, klass].sum() + result.char_consumption_hover_kg_s[:, klass].sum())
        surface.append({"k": klass + 1, "up_kg_s": up_k, "back_kg_s": back_k, "net_kg_s": up_k - back_k,
                        "top_kg_s": carbon["top_char_by_class_kg_s"][klass], "free_cons_kg_s": free_cons})
        by_class.append({"k": klass + 1, "M_C_kg": float(mass[:, klass].sum()),
                         "A_C_m2": sum(r["A_C_m2"] for r in rows if r["k"] == klass + 1),
                         "R2_mol_s": float(extent[:, klass].sum()),
                         "S6_direct_delta_mol_s": sum(r["S6_direct_delta_mol_s"] for r in rows if r["k"] == klass + 1)})
    gross = float(flows["up"][0].sum())
    back = float(flows["back"][0].sum())
    headline = {
        "bed_R2_mol_s": float(extent.sum()), "bed7_R2_mol_s": float(extent[7].sum()),
        "bed6_0_R2_mol_s": float(extent[:7].sum()),
        "dominant_cell": int(np.argmax(extent.sum(axis=1))),
        "dominant_class_R2": int(np.argmax(extent.sum(axis=0))) + 1,
        "dominant_class_area": int(np.argmax([item["A_C_m2"] for item in by_class])) + 1,
        "surface_gross_up_kg_s": gross, "surface_return_kg_s": back, "surface_net_kg_s": gross - back,
        "drain_kg_s": float(flows["drain"].sum()), "top_char_mol_s": carbon["top_char_mol_s"],
        "X_C_pct": carbon["X_C_pct"], "S6_direct_delta_mol_s": sum(item["S6_direct_delta_mol_s"] for item in by_class),
        "heat_kW_printed": {f"bed{cell['cell']}": cell["heat_kW_printed"] for cell in cells},
    }
    ledger = {
        "task": "T43", "snapshot": ".scratch/t35/1x", "evaluations": 1,
        "enthalpy": {"printed_kJ_per_mol_C": DH_KJ, "role": "式 (5.24) 印刷参考焓；不是当地温度反应焓；未加入能量残差"},
        "verification": checked,
        "references": {"n_ref_mol_s": n_ref, "m_ref_kg_s": m_ref, "q_ref_w": q_ref},
        "blocks": {"recomputed": ratios, "run_json": run["ratios"], "solver_residual_not_reconstruction": True},
        "element_gap_kg_s": {k: float(v) for k, v in result.element_gap_kg_s.items()},
        "external_C_ratio": run["balance"]["ratios"]["C"],
        "area_rate": rows, "by_class": by_class, "surface_by_class": surface, "by_cell": cells, "species": species,
        "residence": residence, "carbon": carbon, "headline": headline, "gates": gates,
    }
    _dump(ledger)
    print(json.dumps({"headline": headline, "gate": gates["worst"], "status": gates["status"]}, ensure_ascii=False))
    if gates["status"] != "OK":
        _die(1, "GATES_FAILED")


if __name__ == "__main__":
    main()
