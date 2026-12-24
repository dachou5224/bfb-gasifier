# -*- coding: utf-8 -*-
"""T49 C2-1：600 步冻结内层受控回放（独立诊断入口；仅 nu_max=600 偏离生产默认）。只读观测包装缓存 _damp 既有试探残差，不额外 evaluate_residual；只写 .scratch/t49/c2/。"""
from __future__ import annotations
import hashlib, json, pickle, sys, time, traceback
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.solver import driver, newton, precalc
from hamel.solver.gates import inner_met
from hamel.solver.newton import IDENTITY, _column_scale, _row_weights, build_rule, build_transform, damped_newton, normalized_merit
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import jacobian_layout, pack_state, unpack_state, unknown_slots
from run_t49 import CASE, SNAP, _jsonable, sha
C2 = ROOT / ".scratch/t49/c2"
NODES = {1, 5, 10, 20, 40, 60, 100, 140, 160, 175, 180, 185, 186, 187, 190, 195, 200} | set(range(225, 601, 25))
MAX_J = 60; LIMIT_S = 45.0 * 60.0
class StopReplay(Exception): pass

def _setup():
    f = np.load(SNAP / "failure.npz", allow_pickle=True); n_ref, m_ref, q_ref = float(f["n_dot_ref"]), float(f["m_dot_ref"]), float(f["q_dot_ref"])
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes()); old = unpack_state(np.load(SNAP / "state.npz")["x"], frozen)
    case = precalc._load(str(CASE), "1"); eq = precalc._equilibrium(case, False); t_init = precalc.initial_temperature_k(eq.temperature)
    flow0 = precalc._flows(case, precalc._blank_state(case, t_init), eq, True, t_init); share = float(frozen.feed_to_suspension)
    base_bed = np.stack([flow0.bed_mol_s * share, flow0.bed_mol_s * (1.0 - share)], axis=1)
    bed, free = precalc.cold_start_gas(base_bed, flow0.free_mol_s, frozen)
    state = unpack_state(pack_state(old, frozen), frozen); state.bed_gas_mol_s = bed; state.freeboard_gas_mol_s = free
    x1 = pack_state(state, frozen)
    old_fields = ("bed_temperature_k", "freeboard_temperature_k", "bed_char_kg", "freeboard_char_free_kg", "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg")
    slots = unknown_slots(frozen); names = [s.name for s in slots]; config = SolverConfig(); blocks = driver._blocks(frozen, n_ref, m_ref, q_ref)
    m_tot = float(frozen.geometric_mass_kg.sum()); layout = jacobian_layout(slots, frozen); transform = build_transform(slots, x1, n_ref)
    rule = build_rule(slots, frozen, transform, tau=config.stock_roundoff_relative * m_tot, tau_n=config.stock_roundoff_relative * n_ref)
    scales = transform.scaled(driver._scales(frozen, n_ref, m_tot)); y1 = transform.from_x(x1); F0 = evaluate_residual(transform.to_x(y1), frozen).values
    return dict(frozen=frozen, config=config, blocks=blocks, layout=layout, transform=transform, rule=rule, scales=scales, x1=x1, y1=y1, F0=F0,
                names=names, n_ref=n_ref, m_ref=m_ref, q_ref=q_ref, x1_equals_v2=bool(np.array_equal(x1, np.load(ROOT / ".scratch/t49/v2_p1_state.npz")["x"])),
                only_gas=all(np.array_equal(getattr(state, n), getattr(old, n)) for n in old_fields))

def _cmp(journal, ref, x_after, F_after):
    if len(journal["iterations"]) < 200 or len(ref["iterations"]) < 200: return "incomplete", {"iterations": len(journal["iterations"])}
    structural, diffs, max_rel = [], [], 0.0
    def num(name, a, b):
        nonlocal max_rel
        if a is None or b is None:
            if a != b: structural.append(f"{name}: {a}!={b}")
            return
        if isinstance(a, dict):
            if set(a) != set(b): structural.append(f"{name}.keys"); return
            for k in a: num(f"{name}.{k}", a[k], b[k])
            return
        if isinstance(a, (str, bool)) or isinstance(b, (str, bool)):
            if a != b: structural.append(f"{name}: {a}!={b}")
            return
        d = abs(float(a) - float(b)); rel = d / max(abs(float(b)), 1e-300)
        if d != 0.0: diffs.append({"field": name, "a": float(a), "b": float(b), "rel": rel})
        max_rel = max(max_rel, rel)
    for i in range(200):
        a, b = journal["iterations"][i], ref["iterations"][i]
        for k in ("iteration", "jacobian_ok", "projected", "overshoot"):
            if a.get(k) != b.get(k): structural.append(f"it{i+1}.{k}")
        for k in ("merit", "blocks", "step"): num(f"it{i+1}.{k}", a.get(k), b.get(k))
        ta, tb = a.get("trials") or [], b.get("trials") or []
        if len(ta) != len(tb): structural.append(f"it{i+1}.trialslen")
        for k, (xa, xb) in enumerate(zip(ta, tb)):
            for key in ("i", "status", "reason", "accepted", "projected", "overshoot"):
                if xa.get(key) != xb.get(key): structural.append(f"it{i+1}.t{k}.{key}")
            for key in ("merit", "step"): num(f"it{i+1}.t{k}.{key}", xa.get(key), xb.get(key))
    for k in ("jacobian_verified", "bottom_norm", "jacobian"):
        if journal.get(k) != ref.get(k): structural.append(k)
    fref = np.load(ROOT / ".scratch/t49/v2_p1_failure.npz"); xref, Fref = fref["x"], fref["F"]
    dx = float(np.max(np.abs(x_after - xref))); dF = float(np.max(np.abs(F_after - Fref)))
    xrel = float(np.max(np.abs(x_after - xref) / np.maximum(np.abs(xref), 1e-30))); frel = float(np.max(np.abs(F_after - Fref) / np.maximum(np.abs(Fref), 1e-300)))
    exact = not structural and not diffs and dx == 0.0 and dF == 0.0
    grade = "bitwise" if exact else ("numeric_equivalent" if not structural and max(max_rel, xrel, frel) <= 1e-12 else "MISMATCH")
    return grade, {"grade": grade, "structural_mismatches": structural[:20], "n_structural": len(structural), "numeric_fields_with_diff": len(diffs),
                   "max_field_rel_diff": max_rel, "x_max_abs_diff_200": dx, "F_max_abs_diff_200": dF, "x_max_rel_diff_200": xrel,
                   "F_max_rel_diff_200": frel, "first_numeric_diffs": diffs[:10]}

def run_replay():
    t0 = time.monotonic(); C2.mkdir(parents=True, exist_ok=True); s = _setup()
    if not s["x1_equals_v2"] or not s["only_gas"]: raise StopReplay("v2 起点身份核对失败")
    frozen, config, blocks, transform = s["frozen"], s["config"], s["blocks"], s["transform"]
    ref = json.loads((ROOT / ".scratch/t49/v2_p1_journal.json").read_text()); run48 = json.loads((SNAP / "run.json").read_text())
    journal = {"iterations": [], "failure_path": str(C2 / "p1_failure.npz"), "blocks": blocks, "jacobian_layout": s["layout"],
               "names": s["names"], "explain": s["rule"].explain, "bottom_norm": run48["diagnostics"]["rounds"][0]["newton"][0]["blocks"]["bottom"]}
    st = {"in_damp": False, "trial_vals": [], "j_count": 0, "prev": None, "gate": None, "gate_done": False, "snaps": [], "light": 0}
    orig_at, orig_step, orig_damp = newton._at, newton._newton_step, newton._damp
    def rec_at(y, evaluate, feasible, transform=IDENTITY, explain=None):
        v, status, reason = orig_at(y, evaluate, feasible, transform, explain)
        if st["in_damp"]: st["trial_vals"].append(None if v is None else np.array(v, dtype=float, copy=True))
        return v, status, reason
    def rec_step(matrix, residual, y, scales, blocks):
        delta = orig_step(matrix, residual, y, scales, blocks)
        st["J"] = np.array(matrix, dtype=float, copy=True); st["res"] = np.array(residual, dtype=float, copy=True)
        return delta
    def save(it, cap, full):
        path = C2 / f"snap_{it:03d}.npz"; ok = [v is not None for v in cap["residuals"]]; mat = np.full((len(ok), len(s["names"])), np.nan)
        for k, v in enumerate(cap["residuals"]):
            if v is not None: mat[k] = v
        meta = {"iteration": it, "full_J": bool(full), "accepted_i": cap["accepted_i"], "merit_before": cap["merit_before"],
                "merit_after": cap["merit_after"], "blocks_after": cap["blocks_after"], "trials": cap["trials"],
                "frozen_sha": sha(SNAP / "frozen.pkl"), "slot_names_sha256": hashlib.sha256("\n".join(s["names"]).encode()).hexdigest(),
                "transform": {"log_n": int(len(transform.log)), "power_n": int(len(transform.power)), "order": transform.order.tolist()}}
        arr = dict(x=cap["x_before"], y=cap["y_before"], F=cap["F_before"], delta=cap["delta"], x_after=cap["x_after"], y_after=cap["y_after"],
                   F_after=cap["F_after"], trial_ok=np.array(ok), trial_residuals=mat, col_scale=cap["col_scale"], row_scale=cap["row_scale"])
        if full and cap.get("J") is not None: arr["J"] = cap["J"]
        np.savez(path, meta=json.dumps(_jsonable(meta), default=str), **arr)
        st["snaps"].append({"iteration": it, "file": str(path.relative_to(ROOT)), "full_J": bool(full and cap.get("J") is not None)})
    def rec_damp(y, delta, merit, evaluate, feasible, merit_of, limit, deadline, trials=None, explain=None, transform=IDENTITY, project=False):
        it = len(journal["iterations"]) + 1; st["in_damp"] = True; st["trial_vals"] = []
        try: out = orig_damp(y, delta, merit, evaluate, feasible, merit_of, limit, deadline, trials, explain, transform, project)
        finally: st["in_damp"] = False; vals = st["trial_vals"]
        if len(vals) != len(trials or []): raise StopReplay("观测包装试探残差数不匹配")
        xb = transform.to_x(y); Fb = st["res"]; acc = next((t for t in (trials or []) if t.get("accepted")), None)
        cap = {"trials": [dict(t) for t in (trials or [])], "residuals": vals, "merit_before": float(merit), "delta": np.array(delta, copy=True),
               "x_before": xb, "y_before": y.copy(), "F_before": Fb.copy(), "J": st.get("J"), "col_scale": _column_scale(y, s["scales"]),
               "row_scale": _row_weights(len(s["names"]), blocks), "accepted_i": None if acc is None else acc.get("i"), "merit_after": None,
               "x_after": xb, "y_after": y.copy(), "F_after": Fb.copy(), "blocks_after": None}
        if out is not None:
            point, values, tmerit = out; xa = transform.to_x(point); w = _row_weights(len(s["names"]), blocks); sc = values * w
            cap.update(merit_after=float(tmerit), y_after=np.array(point, copy=True), x_after=xa, F_after=np.array(values, copy=True),
                       blocks_after={"gas": float(np.linalg.norm(sc[blocks.gas])), "solid": float(np.linalg.norm(sc[blocks.solid])),
                                     "energy": float(np.linalg.norm(sc[blocks.energy])), "merit": float(np.linalg.norm(sc))})
            if it == 200: st["gate_x"], st["gate_F"] = xa, cap["F_after"]
        node = it in NODES; turn = False
        if not node and (st["prev"] is not None) and cap["merit_after"] is not None:
            p = st["prev"]; improve = abs(p["merit"] - cap["merit_after"]) / max(abs(p["merit"]), 1e-300)
            di = abs((cap["accepted_i"] if cap["accepted_i"] is not None else 0) - (p["accepted_i"] if p["accepted_i"] is not None else 0))
            sr = max((cap["accepted_i"] or 0) + 1, (p["accepted_i"] or 0) + 1) / max(min((cap["accepted_i"] or 0) + 1, (p["accepted_i"] or 0) + 1), 1)
            bc = max(abs(cap["blocks_after"][k] - p["blocks_after"][k]) / max(abs(p["blocks_after"][k]), 1e-300) for k in ("gas", "solid", "energy")) if cap["blocks_after"] and p["blocks_after"] else 0.0
            turn = improve > 0.005 or improve > 1.0 or di >= 2 or bc > 0.10 or sr > 2.0
        if node or turn or cap["merit_after"] is None or it == 600:
            full = False
            if (node or turn) and st["j_count"] < MAX_J and cap.get("J") is not None: full = True; st["j_count"] += 1
            if not full and not node: st["light"] += 1
            save(it, cap, full); st["snaps"][-1].update(turn=turn, node=node)
        st["prev"] = {"merit": cap["merit_after"] if cap["merit_after"] is not None else cap["merit_before"], "accepted_i": cap["accepted_i"], "blocks_after": cap["blocks_after"]}
        return out
    def clock():
        if time.monotonic() - t0 > LIMIT_S: raise StopReplay("C2-1 45 min 硬墙钟到点")
        if not st["gate_done"] and len(journal["iterations"]) >= 200:
            grade, det = _cmp(journal, ref, st.get("gate_x"), st.get("gate_F")); st["gate"] = det; st["gate_done"] = True
            (C2 / "gate_200.json").write_text(json.dumps(_jsonable(det), ensure_ascii=False, indent=1) + "\n")
            print("GATE_200", grade, det.get("n_structural"), det.get("max_field_rel_diff"), flush=True)
            if grade not in ("bitwise", "numeric_equivalent"): raise StopReplay(f"第 200 步在线复现门失败：{grade}")
        return False
    newton._at, newton._newton_step, newton._damp = rec_at, rec_step, rec_damp
    cfg = SolverConfig(**{**config.__dict__, "nu_max": 600}); outcome = None; error = None
    initial = {"x1_equals_v2_state": s["x1_equals_v2"], "only_gas_replaced": s["only_gas"], "slot_count": len(s["names"]),
               "n_bed": frozen.n_bed, "n_free": frozen.n_freeboard, "frozen_sha": sha(SNAP / "frozen.pkl"), "release_sha": sha(SNAP / "release.pkl"),
               "state_sha": sha(SNAP / "state.npz"), "failure_sha": sha(SNAP / "failure.npz"),
               "initial_merit": float(normalized_merit(s["F0"], blocks)),
               "initial_blocks": {"gas": float(np.linalg.norm((s["F0"] / s["n_ref"])[blocks.gas])),
                                  "solid": float(np.linalg.norm((s["F0"] / s["m_ref"])[blocks.solid])),
                                  "energy": float(np.linalg.norm((s["F0"] / s["q_ref"])[blocks.energy]))},
               "nu_max_replay": 600, "production_default_nu_max": SolverConfig().nu_max, "damping_index_limit": config.damping_index_limit,
               "project": False, "verify_jacobian": True}
    (C2 / "manifest.json").write_text(json.dumps({"initial": initial, "nodes": sorted(NODES), "names": s["names"],
        "blocks": {"gas": blocks.gas.tolist(), "solid": blocks.solid.tolist(), "energy": blocks.energy.tolist()},
        "refs": [s["n_ref"], s["m_ref"], s["q_ref"]],
        "transform": {"log": transform.log.tolist(), "power": transform.power.tolist(), "order": transform.order.tolist(), "power_scale": transform.power_scale.tolist()},
        "frozen_n_bed": frozen.n_bed, "frozen_n_free": frozen.n_freeboard}, ensure_ascii=False, indent=1) + "\n")
    try:
        outcome = damped_newton(s["x1"], lambda trial: evaluate_residual(trial, frozen).values, s["scales"],
                                lambda r, b=blocks: inner_met(r, b, config.residual_tolerance), s["rule"].trial,
                                lambda r, b=blocks: normalized_merit(r, b), cfg, deadline=clock, journal=journal, blocks=blocks,
                                jacobian_layout=s["layout"], verify_jacobian=True, transform=transform, final_check=s["rule"].final, project=False)
    except StopReplay as exc: error = f"StopReplay: {exc}"
    except Exception as exc: error = f"{type(exc).__name__}: {exc}\n{traceback.format_exc()}"
    finally: newton._at, newton._newton_step, newton._damp = orig_at, orig_step, orig_damp
    elapsed = time.monotonic() - t0
    if outcome is not None and outcome.x is not None and outcome.status != "CONVERGED":
        Fout = evaluate_residual(outcome.x, frozen).values; np.savez(C2 / "p1_failure.npz", x=outcome.x, y=transform.from_x(outcome.x), F=Fout)
        if int(outcome.iterations) not in [n["iteration"] for n in st["snaps"]]:
            cap = {"trials": [], "residuals": [], "merit_before": outcome.merit if outcome.merit is not None else float("nan"),
                   "merit_after": outcome.merit if outcome.merit is not None else float("nan"), "delta": np.zeros_like(s["x1"]),
                   "x_before": outcome.x, "y_before": transform.from_x(outcome.x), "F_before": Fout, "J": st.get("J"),
                   "col_scale": _column_scale(transform.from_x(outcome.x), s["scales"]), "row_scale": _row_weights(len(s["names"]), blocks),
                   "accepted_i": None, "x_after": outcome.x, "y_after": transform.from_x(outcome.x), "F_after": Fout, "blocks_after": None}
            save(int(outcome.iterations), cap, False)
    gate = st["gate"]
    status = ("C2_CONVERGED" if outcome is not None and outcome.status == "CONVERGED" else "C2_STOPPED_GATE" if gate and gate.get("grade") == "MISMATCH"
              else "C2_STOPPED_TIMEOUT_OR_ERROR" if error else "C2_NUMAX_600" if outcome is not None else "C2_STOPPED")
    summary = {"status": status, "error": error, "elapsed_s": elapsed, "wall_limit_s": LIMIT_S, "production_default_nu_max": SolverConfig().nu_max,
               "replay_nu_max": 600, "iterations": 0 if outcome is None else int(outcome.iterations),
               "outcome_status": None if outcome is None else outcome.status, "outcome_reason": error if outcome is None else outcome.reason,
               "merit": None if outcome is None or outcome.merit is None else float(outcome.merit), "gate_200": gate, "gate_done": st["gate_done"],
               "j_snapshots": st["j_count"], "snapshots": st["snaps"], "light_turn_snapshots": st["light"], "journal_iterations": len(journal["iterations"]),
               "solve_case_calls": 0, "precalculate_calls_new": 0, "formal_runs": 0}
    (C2 / "journal.json").write_text(json.dumps(_jsonable({k: v for k, v in journal.items() if k not in ("blocks", "jacobian_layout", "explain")}), ensure_ascii=False, default=str) + "\n")
    (C2 / "summary.json").write_text(json.dumps(_jsonable(summary), ensure_ascii=False, indent=1) + "\n")
    print(json.dumps({k: summary[k] for k in ("status", "elapsed_s", "iterations", "outcome_status", "outcome_reason", "merit", "gate_done", "j_snapshots", "light_turn_snapshots", "journal_iterations")}, ensure_ascii=False, indent=1), flush=True)
    return summary

if __name__ == "__main__": run_replay()
