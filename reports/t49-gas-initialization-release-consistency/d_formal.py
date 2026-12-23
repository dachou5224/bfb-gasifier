# -*- coding: utf-8 -*-
"""T49 阶段 D 正式运行入口（ADR 0066 已批准）：D1 8+8 A/C 快照逐位回归；D2/D3 各至多 1 次标准冷启动。
终态门与物理诊断复用 T48 `analyze.py` 的口径；输出只写 `.scratch/t49/d1|d2|d3/`，不覆盖历史证据。"""
from __future__ import annotations
import hashlib, json, math, pickle, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
for p in (str(ROOT), str(ROOT / "reports/t48-feed-cell-alignment-and-s16-grid-refinement")):
    if p not in sys.path: sys.path.insert(0, p)
import analyze as t48
from hamel.cases.assemble import assemble_case
from hamel.cases.config import SolverConfig
from hamel.solver import driver
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import unpack_state
CASE = ROOT / "data/cases/vtt_pressurized.json"; S16 = ROOT / ".scratch/t48/s16_case.json"
BASE = {"A": ROOT / ".scratch/t31", "C": ROOT / ".scratch/t40-hotstart"}
OUT = {"d1": ROOT / ".scratch/t49/d1", "d2": ROOT / ".scratch/t49/d2", "d3": ROOT / ".scratch/t49/d3"}
LIMIT = {"d2": 90 * 60.0, "d3": 120 * 60.0}; PRECALC_MAX = 40
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(path, payload): Path(path).write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=lambda v: v.tolist() if isinstance(v, np.ndarray) else bool(v) if isinstance(v, np.bool_) else float(v)) + "\n", encoding="utf-8")

def d1():
    """同输入重放：保存的收敛态 + 冻结量重新评价残差与测量量，须与 run.json 记录逐位一致；冻结量自身再 pickle 往返逐位一致。"""
    OUT["d1"].mkdir(parents=True, exist_ok=True); physical = assemble_case(str(CASE), "1").physical; report = {}
    for key, folder in BASE.items():
        frozen = pickle.loads((folder / "frozen.pkl").read_bytes()); x = np.load(folder / "state.npz")["x"]; run = json.loads((folder / "run.json").read_text())
        res = evaluate_residual(x, frozen); state = unpack_state(x, frozen)
        meas = driver._measurements(state, physical, np.full(frozen.n_freeboard, frozen.freeboard_height_m))
        same_meas = {k: (meas[k] == run["measurements"][k]) for k in run["measurements"]}
        refs = driver._references(physical); blocks = driver._blocks(frozen, *refs)
        ratios = driver.block_ratios(res.values, blocks) if hasattr(driver, "block_ratios") else None
        report[key] = {"status": run.get("status"), "closure": frozen.hover_closure, "measurements_bitwise": same_meas, "residual_finite": bool(np.isfinite(res.values).all()),
                       "frozen_roundtrip_bitwise": pickle.loads(pickle.dumps(frozen)).__dict__.keys() == frozen.__dict__.keys() and all(
                           (np.array_equal(getattr(frozen, k), getattr(pickle.loads(pickle.dumps(frozen)), k)) if isinstance(getattr(frozen, k), np.ndarray) else getattr(frozen, k) == getattr(pickle.loads(pickle.dumps(frozen)), k)) for k in frozen.__dict__),
                       "ratios_replay": ratios, "ratios_saved": run.get("ratios"), "sha": {n: sha(folder / n) for n in ("frozen.pkl", "state.npz", "run.json")}}
    report["passed"] = all(r["status"] == "CONVERGED" and all(r["measurements_bitwise"].values()) and r["residual_finite"] and r["frozen_roundtrip_bitwise"] for r in report.values() if isinstance(r, dict))
    dump(OUT["d1"] / "regression.json", report); print(json.dumps({k: (v if k == "passed" else {"closure": v["closure"], "meas_ok": all(v["measurements_bitwise"].values()), "frozen_ok": v["frozen_roundtrip_bitwise"]}) for k, v in report.items()}, ensure_ascii=False))
    return 0 if report["passed"] else 1

def compare_t31(folder):
    """ADR 0065 §6 重复性容限：D2 终态对 T31 A 的七项、温度剖面与关键流量。"""
    fT = pickle.loads((BASE["A"] / "frozen.pkl").read_bytes()); sT = unpack_state(np.load(BASE["A"] / "state.npz")["x"], fT)
    fD = pickle.loads((folder / "frozen.pkl").read_bytes()); sD = unpack_state(np.load(folder / "state.npz")["x"], fD)
    mT = driver._measurements(sT, assemble_case(str(CASE), "1").physical, np.full(fT.n_freeboard, fT.freeboard_height_m)); mD = driver._measurements(sD, assemble_case(str(CASE), "1").physical, np.full(fD.n_freeboard, fD.freeboard_height_m))
    seven = {k: {"T31": mT[k], "D2": mD[k], "delta": mD[k] - mT[k], "ok": abs(mD[k] - mT[k]) <= (0.01 if k == "T_FRB_K" else 1e-4 if k == "X_C" else 1e-5)} for k in mT}
    temp = {"freeboard_max_abs": float(np.max(np.abs(sD.freeboard_temperature_k - sT.freeboard_temperature_k))), "bed_max_abs": float(np.max(np.abs(sD.bed_temperature_k - sT.bed_temperature_k))),
            "peak_index_same": int(np.argmax(sD.freeboard_temperature_k)) == int(np.argmax(sT.freeboard_temperature_k))}
    temp["ok"] = temp["freeboard_max_abs"] <= 0.05 and temp["bed_max_abs"] <= 0.05 and temp["peak_index_same"]
    flows = {}
    pairs = {"freeboard_exit_mol_s": (sT.freeboard_gas_mol_s[0], sD.freeboard_gas_mol_s[0], 1e-10, 1.0), "bed_top_suspension_mol_s": (sT.bed_gas_mol_s[0, 0], sD.bed_gas_mol_s[0, 0], 1e-10, 1.0),
             "bed_top_bubble_mol_s": (sT.bed_gas_mol_s[0, 1], sD.bed_gas_mol_s[0, 1], 1e-10, 1.0), "primary_feed_mol_s": (fT.primary_feed_mol_s, fD.primary_feed_mol_s, 1e-10, 1.0),
             "secondary_feed_mol_s": (fT.secondary_feed_mol_s, fD.secondary_feed_mol_s, 1e-10, 1.0), "bed_char_up_kg_s": (fT.k_auf_per_s[:, None] * sT.bed_char_kg, fD.k_auf_per_s[:, None] * sD.bed_char_kg, 1e-12, 0.0),
             "bed_char_down_kg_s": (fT.m_dot_ab_kg_s[:, None] * sT.bed_char_kg / fT.geometric_mass_kg[:, None], fD.m_dot_ab_kg_s[:, None] * sD.bed_char_kg / fD.geometric_mass_kg[:, None], 1e-12, 0.0),
             "drain_kg_s": (np.concatenate([[fT.drain_ash_kg_s], fT.drain_char_kg_s]), np.concatenate([[fD.drain_ash_kg_s], fD.drain_char_kg_s]), 1e-12, 0.0)}
    for name, (a, b, floor, _) in pairs.items():
        a, b = np.asarray(a, float), np.asarray(b, float); tol = np.maximum(1e-4 * np.abs(a), floor); flows[name] = {"max_abs_delta": float(np.max(np.abs(b - a))), "ok": bool(np.all(np.abs(b - a) <= tol))}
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
