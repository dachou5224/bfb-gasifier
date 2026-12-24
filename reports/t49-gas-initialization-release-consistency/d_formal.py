# -*- coding: utf-8 -*-
"""T49 阶段 D 正式运行入口（ADR 0066 已批准）：D1 8+8 A/C 快照逐位回归；D2/D3 各至多 1 次标准冷启动。
终态门与物理诊断复用 T48 `analyze.py` 的口径；输出只写 `.scratch/t49/d1|d2|d3/`，不覆盖历史证据。"""
from __future__ import annotations
import hashlib, json, math, pickle, sys, time
from dataclasses import fields, replace
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
for p in (str(ROOT), str(ROOT / "reports/t48-feed-cell-alignment-and-s16-grid-refinement")):
    if p not in sys.path: sys.path.insert(0, p)
import analyze as t48
from hamel.cases.assemble import assemble_case
from hamel.cases.config import SolverConfig
from hamel.solver import driver
from hamel.solver.precalc import precalculate
from hamel.solver.residual import bed_ash_by_class, evaluate_residual
from hamel.solver.sensitivity import redirect_feedback
from hamel.solver.vector import unpack_state
CASE = ROOT / "data/cases/vtt_pressurized.json"; S16 = ROOT / ".scratch/t48/s16_case.json"
BASE = {"A": ROOT / ".scratch/t31", "C": ROOT / ".scratch/t40-hotstart"}
RELEASE = {"A": ROOT / ".scratch/t35/1x/release.pkl", "C": ROOT / ".scratch/t40-hotstart/release.pkl"}
T48REF = ROOT / ".scratch/t48/stage_b_baseline.pkl"
OUT = {"d1": ROOT / ".scratch/t49/d1", "d2": ROOT / ".scratch/t49/d2", "d3": ROOT / ".scratch/t49/d3"}
LIMIT = {"d2": 90 * 60.0, "d3": 120 * 60.0}; PRECALC_MAX = 40
BOUND = ("primary_feed_mol_s", "secondary_feed_mol_s", "primary_temperature_k", "secondary_temperature_k", "fuel_feed_kg_s", "fuel_feed_temperature_k", "k_w_w_m2_k", "wall_kw_bed_ratio")
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(path, payload): Path(path).write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=lambda v: v.tolist() if isinstance(v, np.ndarray) else bool(v) if isinstance(v, np.bool_) else float(v)) + "\n", encoding="utf-8")
def same(a, b):
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray): return bool(np.array_equal(np.asarray(a), np.asarray(b)))
    if isinstance(a, dict) and isinstance(b, dict): return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)): return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    return a == b

def d1():
    """同输入重放：普通/账本残差对 T48 基准逐位；单次只读预计算对 T48 旧字段与已保存边界；测量量对 run.json。"""
    OUT["d1"].mkdir(parents=True, exist_ok=True); physical = assemble_case(str(CASE), "1").physical
    base = pickle.loads(T48REF.read_bytes()); report = {"precalc_calls": 0}
    for key, folder in BASE.items():
        frozen = pickle.loads((folder / "frozen.pkl").read_bytes()); x = np.load(folder / "state.npz")["x"]; run = json.loads((folder / "run.json").read_text())
        state = unpack_state(x, frozen); plain = evaluate_residual(x, frozen, ledger=False); led = evaluate_residual(x, frozen, ledger=True)
        meas = driver._measurements(state, physical, np.full(frozen.n_freeboard, frozen.freeboard_height_m))
        reaction, redirect = driver.solid_feedback(state, frozen); bed_return, _, fuel_out = redirect_feedback(frozen.hover_closure, redirect)
        pre = precalculate(str(CASE), "1", state, reaction_solid_kg_s=reaction, previous_drain_kg_s=float(frozen.drain_ash_kg_s + np.sum(frozen.drain_char_kg_s)),
                           previous_fuel_return_kg_s=float(np.sum(frozen.fuel_down_free_kg_s[-1])), previous_release=pickle.loads(RELEASE[key].read_bytes()),
                           adiabatic=False, iteration=1, consistency=False, solver=replace(SolverConfig(), hover_closure=key),
                           redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out, previous_fine_share=float(frozen.bed_ash_fine_share), fly_ash_fraction=1.0)
        report["precalc_calls"] += 1; ref = base[key]["precalc"]["frozen"]
        old_bad = [f.name for f in fields(ref) if f.name != "fuel_feed_balance_index" and not same(getattr(ref, f.name), getattr(pre.frozen, f.name))]
        saved_delta = max(float(np.max(np.abs(np.asarray(getattr(frozen, f.name), float) - np.asarray(getattr(pre.frozen, f.name), float)))) for f in fields(frozen) if isinstance(getattr(frozen, f.name), np.ndarray) and np.shape(getattr(frozen, f.name)) == np.shape(getattr(pre.frozen, f.name)))
        report[key] = {"status": run.get("status"), "closure": frozen.hover_closure,
                       "residual_plain_bitwise": bool(np.array_equal(plain.values, base[key]["residual_plain"].values)),
                       "residual_ledger_bitwise": bool(np.array_equal(led.values, base[key]["residual_ledger"].values)) and led.ledger is not None,
                       "measurements_bitwise": {k: meas[k] == run["measurements"][k] for k in run["measurements"]},
                       "precalc_old_fields_bitwise": not old_bad, "precalc_old_field_diffs": old_bad,
                       "fuel_feed_balance_index": pre.frozen.fuel_feed_balance_index,
                       "boundary_vs_saved_frozen": {n: same(getattr(frozen, n), getattr(pre.frozen, n)) for n in BOUND},
                       "precalc_vs_saved_frozen_max_abs": saved_delta,
                       "bottom_residual_bitwise": pre.bottom_residual_kg_s == base[key]["precalc"]["bottom_residual_kg_s"],
                       "residual_finite": bool(np.isfinite(plain.values).all() and np.isfinite(led.values).all()),
                       "sha": {n: sha(folder / n) for n in ("frozen.pkl", "state.npz", "run.json")}}
    report["passed"] = all(r["status"] == "CONVERGED" and r["residual_plain_bitwise"] and r["residual_ledger_bitwise"] and all(r["measurements_bitwise"].values()) and r["precalc_old_fields_bitwise"] and r["fuel_feed_balance_index"] == 7 and all(r["boundary_vs_saved_frozen"].values()) and r["bottom_residual_bitwise"] and r["residual_finite"] for r in report.values() if isinstance(r, dict))
    dump(OUT["d1"] / "regression.json", report); print(json.dumps({k: (v if k in ("passed", "precalc_calls") else {"plain": v["residual_plain_bitwise"], "ledger": v["residual_ledger_bitwise"], "precalc": v["precalc_old_fields_bitwise"], "boundary": all(v["boundary_vs_saved_frozen"].values()), "saved_max_abs": v["precalc_vs_saved_frozen_max_abs"]}) for k, v in report.items()}, ensure_ascii=False))
    return 0 if report["passed"] else 1

def _flow(a, b, floor):
    a, b = np.asarray(a, float), np.asarray(b, float); tol = np.maximum(1e-4 * np.abs(a), floor); delta = np.abs(b - a)
    return {"max_abs_delta": float(np.max(delta)), "max_tol_ratio": float(np.max(delta / tol)), "ok": bool(np.all(delta <= tol))}

def compare_t31(folder):
    """ADR 0065 §6 重复性容限：D2 终态对 T31 A 的七项、温度剖面与关键流量。"""
    fT = pickle.loads((BASE["A"] / "frozen.pkl").read_bytes()); sT = unpack_state(np.load(BASE["A"] / "state.npz")["x"], fT)
    fD = pickle.loads((folder / "frozen.pkl").read_bytes()); sD = unpack_state(np.load(folder / "state.npz")["x"], fD)
    mT = driver._measurements(sT, assemble_case(str(CASE), "1").physical, np.full(fT.n_freeboard, fT.freeboard_height_m)); mD = driver._measurements(sD, assemble_case(str(CASE), "1").physical, np.full(fD.n_freeboard, fD.freeboard_height_m))
    seven = {k: {"T31": mT[k], "D2": mD[k], "delta": mD[k] - mT[k], "ok": abs(mD[k] - mT[k]) <= (0.01 if k == "T_FRB_K" else 1e-4 if k == "X_C" else 1e-5)} for k in mT}
    temp = {"freeboard_max_abs": float(np.max(np.abs(sD.freeboard_temperature_k - sT.freeboard_temperature_k))), "bed_max_abs": float(np.max(np.abs(sD.bed_temperature_k - sT.bed_temperature_k))),
            "freeboard_peak_index": [int(np.argmax(sT.freeboard_temperature_k)), int(np.argmax(sD.freeboard_temperature_k))],
            "bed_peak_index": [int(np.argmax(sT.bed_temperature_k)), int(np.argmax(sD.bed_temperature_k))]}
    temp["peak_index_same"] = temp["freeboard_peak_index"][0] == temp["freeboard_peak_index"][1]
    temp["bed_peak_index_same"] = temp["bed_peak_index"][0] == temp["bed_peak_index"][1]
    temp["ok"] = temp["freeboard_max_abs"] <= 0.05 and temp["bed_max_abs"] <= 0.05 and temp["peak_index_same"] and temp["bed_peak_index_same"]
    def solids(state, frozen):
        ash = bed_ash_by_class(frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1), frozen.bed_ash_fine_share, frozen.n_class)
        return {"bed_solid_up_kg_s": frozen.k_auf_per_s * frozen.geometric_mass_kg, "bed_solid_down_kg_s": frozen.m_dot_ab_kg_s,
                "bed_char_up_kg_s": frozen.k_auf_per_s[:, None] * state.bed_char_kg, "bed_char_down_kg_s": frozen.m_dot_ab_kg_s[:, None] * state.bed_char_kg / frozen.geometric_mass_kg[:, None],
                "bed_ash_up_kg_s": frozen.k_auf_per_s[:, None] * ash, "bed_ash_down_kg_s": frozen.m_dot_ab_kg_s[:, None] * ash / frozen.geometric_mass_kg[:, None],
                "char_elutriation_kg_s": (frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]) * state.freeboard_char_free_kg[0],
                "ash_elutriation_kg_s": (frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]) * state.freeboard_ash_free_kg[0]}
    sTm, sDm = solids(sT, fT), solids(sD, fD)
    pairs = {"freeboard_exit_mol_s": (sT.freeboard_gas_mol_s[0], sD.freeboard_gas_mol_s[0], 1e-10), "bed_top_suspension_mol_s": (sT.bed_gas_mol_s[0, 0], sD.bed_gas_mol_s[0, 0], 1e-10),
             "bed_top_bubble_mol_s": (sT.bed_gas_mol_s[0, 1], sD.bed_gas_mol_s[0, 1], 1e-10), "primary_feed_mol_s": (fT.primary_feed_mol_s, fD.primary_feed_mol_s, 1e-10),
             "secondary_feed_mol_s": (fT.secondary_feed_mol_s, fD.secondary_feed_mol_s, 1e-10), "drain_kg_s": (np.concatenate([[fT.drain_ash_kg_s], fT.drain_char_kg_s]), np.concatenate([[fD.drain_ash_kg_s], fD.drain_char_kg_s]), 1e-12)}
    pairs.update({name: (sTm[name], sDm[name], 1e-12) for name in sTm})
    flows = {name: _flow(a, b, floor) for name, (a, b, floor) in pairs.items()}
    ok = all(v["ok"] for v in seven.values()) and temp["ok"] and all(v["ok"] for v in flows.values())
    return {"passed": ok, "seven": seven, "temperature_profile": temp, "key_flows": flows}

def solve(stage):
    folder = OUT[stage]
    if folder.exists() and any(folder.iterdir()): raise SystemExit(f"{folder} 已有记录：{stage} 至多 1 次，拒绝重跑")
    folder.mkdir(parents=True, exist_ok=True)
    case = CASE if stage == "d2" else S16
    if stage == "d3" and not sha(S16).startswith("95c3ce55"): raise SystemExit("S16 工况副本哈希不符")
    t0 = time.monotonic(); deadline = t0 + LIMIT[stage]; calls = {"n": 0}; real = driver.precalculate
    def counted(*a, **k):
        calls["n"] += 1
        if calls["n"] > PRECALC_MAX: raise driver.PrecalcError(f"生产预计算超过 {PRECALC_MAX} 次")
        return real(*a, **k)
    driver.precalculate = counted; cfg = SolverConfig(); result = None; error = None
    dump(folder / "started.json", {"stage": stage, "case": str(case), "case_sha256": sha(case), "limit_s": LIMIT[stage], "nu_max": cfg.nu_max, "cold_start_first_nu_max": cfg.cold_start_first_nu_max})
    try:
        result = driver.solve_case(str(case), "1", adiabatic=False, deadline=lambda: time.monotonic() >= deadline, config=cfg, artifact_dir=str(folder), restart=None, nested_start=None)
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    finally:
        driver.precalculate = real
    elapsed = time.monotonic() - t0
    run = {"stage": stage, "status": None if result is None else result.status, "reason": error if result is None else result.reason, "rounds": None if result is None else result.rounds,
           "iterations": None if result is None else result.iterations, "elapsed_s": elapsed, "limit_s": LIMIT[stage], "timed_out": elapsed >= LIMIT[stage], "production_precalc": calls["n"],
           "ratios": None if result is None else result.ratios, "balance": None if result is None else result.balance, "nonnegative": None if result is None else result.nonnegative,
           "measurements": None if result is None else result.measurements, "diagnostics": None if result is None else result.diagnostics}
    dump(folder / "run.json", run)
    rounds = (run["diagnostics"] or {}).get("rounds") or []
    summary = {k: run[k] for k in ("stage", "status", "reason", "rounds", "iterations", "elapsed_s", "timed_out", "production_precalc")}
    summary["round1_inner"] = None if not rounds else {"inner": rounds[0].get("inner"), "newton_steps": len(rounds[0].get("newton") or []), "first_merit": (rounds[0].get("newton") or [{}])[0].get("merit")}
    ok, detail = t48._strict_terminal(run); summary["terminal_gate"] = ok; summary["terminal_detail"] = detail
    if stage == "d2" and ok and (folder / "state.npz").is_file():
        summary["repeatability_vs_T31"] = compare_t31(folder); summary["passed"] = summary["repeatability_vs_T31"]["passed"]
    else:
        summary["passed"] = bool(ok) if stage == "d3" else False
    dump(folder / "summary.json", summary); print(json.dumps({k: v for k, v in summary.items() if k not in ("terminal_detail", "repeatability_vs_T31")}, ensure_ascii=False, default=str))
    return 0 if summary["passed"] else 1

if __name__ == "__main__":
    stage = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else ""
    if stage not in ("d1", "d2", "d3"): raise SystemExit("须显式指定 --stage d1|d2|d3")
    raise SystemExit(d1() if stage == "d1" else solve(stage))
