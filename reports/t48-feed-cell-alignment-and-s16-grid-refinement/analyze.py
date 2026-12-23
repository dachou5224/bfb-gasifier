"""T48 阶段 C 只读分析：仅在数值门全过后做五组诊断、共同物理控制体聚合与分流判据。
失败态只输出失败诊断，禁止给验收/机制判断。保留（可复现）。"""
from __future__ import annotations
import json, math, pickle, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.assemble import assemble_case
from hamel.properties import char_specific_enthalpy_j_per_kg as ch_h, enthalpy_j_mol as hj, molar_mass_kg_mol as mm
from hamel.properties.data import GAS_SPECIES
from hamel.solver import driver
from hamel.solver.newton import _normalize
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import unpack_state
SNAP = {"A": ROOT / ".scratch/t31", "S16": ROOT / ".scratch/t48/s16"}
OUT = Path(__file__).resolve().parent / "analysis.json"
I = {n: i for i, n in enumerate(GAS_SPECIES)}; T0 = 298.15; M_C = mm("C_gr")
OX = {"R1", "R5", "R6", "R7", "R10"}
SEG_A = {"bottom": ("bed", [7]), "rest_bed": ("bed", list(range(7))), "cone": ("freeboard", [7]), "secondary": ("freeboard", [6]), "above": ("freeboard", list(range(6)))}
SEG_S = {"bottom": ("bed", [15, 14]), "rest_bed": ("bed", list(range(14))), "cone": ("freeboard", [15, 14]), "secondary": ("freeboard", [13, 12]), "above": ("freeboard", list(range(12)))}

def load(key):
    folder = SNAP[key]
    if key == "S16":
        run = json.loads((folder / "run.json").read_text(encoding="utf-8")) if (folder / "run.json").is_file() else {}
        if not (folder / "state.npz").is_file(): return None, None, None, run
        frozen = pickle.loads((folder / "frozen.pkl").read_bytes()); x = np.load(folder / "state.npz")["x"]
    else:
        run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
        frozen = pickle.loads((folder / "frozen.pkl").read_bytes()); x = np.load(folder / "state.npz")["x"]
    return frozen, unpack_state(x, frozen), x, run

def reaction_ledger(res, frozen, segs):
    heat = {k: 0.0 for k in segs}; ox_heat = {k: 0.0 for k in segs}; o2 = {k: 0.0 for k in segs}; by_cell = {}
    for rec in res.ledger:
        q = rec["q"]; q0 = -sum((float(v) * M_C * ch_h(T0) if n == "C" else float(v) * hj(n, T0)) for n, v in q.items())
        key = None
        for name, (zone, cells) in segs.items():
            if rec["zone"] == zone and rec["cell"] in cells: key = name; break
        if key is None: continue
        heat[key] += q0
        if rec["reaction"] in OX:
            ox_heat[key] += q0; o2[key] += -float(q.get("O2", 0.0))
            by_cell.setdefault((rec["zone"], rec["cell"]), 0.0); by_cell[(rec["zone"], rec["cell"])] += q0
    return {"reaction_heat_298_w": heat, "oxidation_heat_298_w": ox_heat, "o2_consumed_mol_s": o2, "bed_cell_heat": {f"{z}_{c}": v for (z, c), v in by_cell.items()}}

def diagnostics(key, frozen, state, res, run, physical):
    segs = SEG_A if frozen.n_bed == 8 else SEG_S
    n_bed, n_free = frozen.n_bed, frozen.n_freeboard
    heights = np.full(n_free, frozen.freeboard_height_m)
    meas = driver._measurements(state, physical, heights)
    flow = reaction_ledger(res, frozen, segs)
    # 床区逐相耗氧与累计 99% 定位（自床底向上）
    cell_o2 = np.zeros(n_bed); cell_heat = np.zeros(n_bed); cell_ox_heat = np.zeros(n_bed)
    for rec in res.ledger:
        if rec["zone"] != "bed": continue
        c = rec["cell"]; q = rec["q"]
        q0 = -sum((float(v) * M_C * ch_h(T0) if n == "C" else float(v) * hj(n, T0)) for n, v in q.items())
        cell_heat[c] += q0
        if rec["reaction"] in OX:
            cell_o2[c] += -float(q.get("O2", 0.0)); cell_ox_heat[c] += q0
    denom = float(frozen.primary_feed_mol_s[I["O2"]])
    def free_flow(c): return state.freeboard_gas_mol_s[c]
    cone_bottom = n_free - 1 if n_bed == 8 else n_free - 2
    gas_bed_top = state.bed_gas_mol_s[0, 0] + state.bed_gas_mol_s[0, 1]
    gas_cone = free_flow(n_free - 1 if n_bed == 8 else n_free - 2)
    water_mol = lambda row: float(row[I["H2O"]])
    rxn_water = {r: sum(float(rec["q"].get("H2O", 0.0)) for rec in res.ledger if rec["reaction"] == r) for r in ("R2", "R8", "11") }
    rxn_water["R11"] = rxn_water.pop("11")
    char_export = float((frozen.k_auf_per_s[0] * state.bed_char_kg[0]).sum()) if n_bed else 0.0
    char_elut = float(((frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]) * (state.freeboard_char_free_kg[0] + state.freeboard_char_hover_kg[0])).sum())
    top_sens = (run.get("diagnostics", {}).get("final", {}) or {}).get("sensitivity", {}) if isinstance(run, dict) else {}
    k34 = {}
    for k in (3, 4):
        k34[f"k{k}"] = {"reference_return_share": (top_sens.get("reference_return_share") or [None]*7)[k-1], "reference_elutriation_share": (top_sens.get("reference_elutriation_share") or [None]*7)[k-1], "freeboard_char_free_kg_cell0": float(state.freeboard_char_free_kg[0, k-1]), "freeboard_char_hover_kg_sum": float(state.freeboard_char_hover_kg[:, k-1].sum())}
    cum = 0.0; cross = None; z_bounds = {}
    from hamel.solver.precalc import _bounds
    case_stub = type("C", (), {"n_bed": n_bed, "n_free": n_free, "bed_cell_m": frozen.bed_height_m, "free_cell_m": frozen.freeboard_height_m})()
    b, t = _bounds(case_stub)
    for c in range(n_bed - 1, -1, -1):
        cum += cell_o2[c]; z_bounds[c] = (float(b[n_free + c]), float(t[n_free + c]))
        if cross is None and denom > 0.0 and cum / denom >= 0.99: cross = {"balance_index": c, "z0_m": z_bounds[c][0], "z1_m": z_bounds[c][1], "cumulative_fraction": cum / denom}
    centers = np.array([0.5 * (b[n_free + c] + t[n_free + c]) for c in range(n_bed)])
    centroid = float(np.dot(centers, cell_ox_heat) / float(cell_ox_heat.sum())) if abs(cell_ox_heat.sum()) > 0.0 else None
    return {
        "metrics": meas, "segments": segs, "reaction": flow,
        "bed_oxidation": {"primary_o2_mol_s": denom, "cell_o2_mol_s": cell_o2.tolist(), "cumulative_99pct_crossing": cross, "heat_centroid_m": centroid, "cell_oxidation_heat_w": cell_ox_heat.tolist()},
        "water_carbon": {"bed_top_h2o_mol_s": water_mol(gas_bed_top), "cone_exit_h2o_mol_s": water_mol(gas_cone), "outlet_h2o_mol_s": water_mol(free_flow(0)), "R2_h2o_mol_s": rxn_water["R2"], "R8_h2o_mol_s": rxn_water["R8"], "R11_h2o_mol_s": rxn_water["R11"], "bed_char_export_kg_s": char_export, "top_char_elutriation_kg_s": char_elut},
        "k34": k34,
    }

def verdict(val, sim, tol_abs, tol_rel, err):
    tol = max(tol_abs, tol_rel * abs(sim)); lo, hi = sim - tol, sim + tol
    dist = min(val - lo, hi - val) if lo <= val <= hi else min(abs(val - lo), abs(val - hi))
    if dist < err: return {"status": "边界待定", "distance": dist, "tolerance": tol, "interval": [lo, hi]}
    return {"status": "通过" if lo <= val <= hi else "不通过", "distance": dist, "tolerance": tol, "interval": [lo, hi]}

def compare_baseline(a, s):
    fig = json.loads((ROOT / "data/digitized/fig_7_10.json").read_text(encoding="utf-8"))
    case1 = next(c for c in fig["cases"] if c["case_label_in_figure"] == "1")
    spec = {"T_FRB_K": (20.0, 0.0), "CO": (0.015, 0.10), "CO2": (0.015, 0.10), "H2": (0.015, 0.10), "CH4": (0.005, 0.20), "H2O": (0.015, 0.10), "X_C": (3.0, 0.0)}
    out = {}
    for name, (ta, tr) in spec.items():
        sim = float(case1[name][1]); err = float(fig["est_error"][name]); va = float(a[name]); vs = float(s[name])
        out[name] = {"sim": sim, "est_error": err, "A": va, "S16": vs, "S16_minus_A": vs - va, "A_verdict": verdict(va, sim, ta, tr, err), "S16_verdict": verdict(vs, sim, ta, tr, err)}
    return out

def decide(rec, sv, A, S16):
    if not rec.get("numeric_passed"):
        return {"recommendation": "未取得合格数值解：先定位首个阻断条件（初始化、超时、求解失败或终态门未过）", "category": "blocked"}
    delta_q = {k: S16["reaction"]["reaction_heat_298_w"][k] - A["reaction"]["reaction_heat_298_w"][k] for k in A["reaction"]["reaction_heat_298_w"]}
    pos = sum(v for v in delta_q.values() if v > 0); neg = -sum(v for v in delta_q.values() if v < 0); H = min(pos, neg)
    d_water = S16["water_carbon"]["bed_top_h2o_mol_s"] - A["water_carbon"]["bed_top_h2o_mol_s"]
    big = H >= 3000.0 or abs(d_water) >= 0.020
    changed = [n for n, row in sv.items() if row["S16_verdict"]["status"] != row["A_verdict"]["status"]]
    return {"category": "see_report", "H_W": H, "delta_q_W": delta_q, "delta_bed_top_water_mol_s": d_water, "changed_verdicts": changed, "big_response": bool(big)}

def _strict_terminal(run):
    ratios, bal = run.get("ratios"), run.get("balance")
    hr = bal.get("heat_relative") if isinstance(bal, dict) else None
    fc = (run.get("diagnostics") or {}).get("final_check")
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
    ok = (run.get("status") == "CONVERGED" and isinstance(ratios, dict) and all(num(ratios.get(k)) and ratios[k] <= 1e-6 for k in ("gas", "solid", "energy"))
          and isinstance(bal, dict) and bal.get("ok") is True and isinstance(bal.get("ratios"), dict) and all(num(bal["ratios"].get(k)) for k in ("C", "H", "O", "energy"))
          and run.get("nonnegative") is True and num(hr) and abs(hr) <= 1e-4 and isinstance(fc, dict) and fc.get("ok") is True)
    return bool(ok), {"ratios": ratios, "balance": bal, "nonnegative": run.get("nonnegative"), "heat_relative": hr}
def main():
    global OUT
    if "--s16-dir" in sys.argv: SNAP["S16"] = Path(sys.argv[sys.argv.index("--s16-dir") + 1])
    if "--out" in sys.argv: OUT = Path(sys.argv[sys.argv.index("--out") + 1])
    state = {}
    run = {}
    if (SNAP["S16"] / "run.json").is_file(): run = json.loads((SNAP["S16"] / "run.json").read_text(encoding="utf-8"))
    conv = bool(run and run.get("status") == "CONVERGED" and (SNAP["S16"] / "state.npz").is_file())
    base = {"converged": conv, "status": run.get("status", "NOT_RUN"), "reason": run.get("reason"), "numeric_passed": False}
    if not conv:
        fail = {"status": run.get("status", "NOT_RUN"), "reason": run.get("reason")}
        if (SNAP["S16"] / "state.npz").is_file() and (SNAP["S16"] / "frozen.pkl").is_file():
            f = pickle.loads((SNAP["S16"] / "frozen.pkl").read_bytes()); x = np.load(SNAP["S16"] / "state.npz")["x"]
            refs = driver._references(assemble_case(str(ROOT / "data/cases/vtt_pressurized.json"), "1").physical); blocks = driver._blocks(f, *refs)
            res = evaluate_residual(x, f); norm = _normalize(res.values, blocks); slots = res.slots; k7 = [q.index for q in slots if q.zone == "freeboard" and q.kind == "ash" and q.phase == "free" and q.size_class == 6]
            kv = norm[k7]; total = float(np.sum(norm ** 2)); en = {q.balance_index: q.index for q in slots if q.zone == "freeboard" and q.kind == "temperature"}
            fail["failure_diagnostics"] = {"k7_free_ash_norm_l2": float(np.linalg.norm(kv)), "k7_max_abs_component": float(np.max(np.abs(kv))), "k7_max_abs_slot": slots[k7[int(np.argmax(np.abs(kv)))]].name, "k7_merit_sq_share": float(np.sum(kv ** 2) / total) if total > 0.0 else 0.0, "cell_energy_norm": {str(c): float(norm[en[c]]) for c in sorted(en)}, "block_norms": {"gas": float(np.linalg.norm(norm[blocks.gas])), "solid": float(np.linalg.norm(norm[blocks.solid])), "energy": float(np.linalg.norm(norm[blocks.energy]))}}
            rd = (run.get("diagnostics") or {}).get("rounds") or []
            fail["newton_history"] = [{"round": r0.get("round"), "iteration": it.get("iteration"), "merit": it.get("merit"), "blocks": it.get("blocks"), "rejected_trials": sum(1 for t in it.get("trials", []) if not t.get("accepted")), "trials": len(it.get("trials", []))} for r0 in rd for it in (r0.get("newton") or [])]
        base["first_block"] = fail
        OUT.write_text(json.dumps(base, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        print(json.dumps(base, ensure_ascii=False)); return 1
    assembly = assemble_case(str(ROOT / "data/cases/vtt_pressurized.json"), "1")
    A_f, A_s, A_x, A_run = load("A"); S_f, S_s, S_x, S_run = load("S16")
    resA = evaluate_residual(A_x, A_f, ledger=True); resS = evaluate_residual(S_x, S_f, ledger=True)
    A = diagnostics("A", A_f, A_s, resA, A_run, assembly.physical)
    S = diagnostics("S16", S_f, S_s, resS, S_run, assembly.physical)
    sv = compare_baseline(A["metrics"], S["metrics"]); ok, term_detail = _strict_terminal(run); term = {"converged": ok, **term_detail}
    base.update({"numeric_passed": ok, "terminal": term, "A": A, "S16": S, "seven": sv}); base["decision"] = decide(base, sv, A, S)
    OUT.write_text(json.dumps(base, ensure_ascii=False, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"numeric_passed": base["numeric_passed"], "T_FRB": [A["metrics"]["T_FRB_K"], S["metrics"]["T_FRB_K"]], "X_C": [A["metrics"]["X_C"], S["metrics"]["X_C"]], "decision": base["decision"]}, ensure_ascii=False))
    return 0 if base["numeric_passed"] else 1
if __name__ == "__main__":
    raise SystemExit(main())
