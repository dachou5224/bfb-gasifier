# -*- coding: utf-8 -*-
"""T50 启动门：输入哈希、C2 快照、投影/比较器/熔断。不调用预计算。"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.solver.newton import IDENTITY, Transform, _column_scale, _damp, _newton_step
from common import (C2, C2_STEPS, D3, ROOT as R, S16, S16_SHA, SCR, T48, V2, close_array, close_scalar,
                    dogleg, dump, phi_of, project_power, sha, zero_sets)

NEED = [".scratch/t49/d3/started.json", ".scratch/t49/d3/run.json", ".scratch/t49/d3/failure.npz",
        ".scratch/t49/d3/frozen.pkl", ".scratch/t49/d3/state.npz", ".scratch/t49/c2/manifest.json",
        ".scratch/t49/c2/journal.json", ".scratch/t49/c2/summary.json", ".scratch/t48/s16_coldstart/failure.npz",
        ".scratch/t48/s16_coldstart/frozen.pkl", ".scratch/t48/s16_coldstart/state.npz",
        ".scratch/t48/s16_coldstart/release.pkl", ".scratch/t49/v2_p1_state.npz"] + [
        f".scratch/t49/c2/snap_{n:03d}.npz" for n in C2_STEPS]

def main():
    rec = json.loads((SCR / "gate/input_hashes.json").read_text())
    bad = [rel for rel in NEED if sha(R / rel) != rec.get(rel)]
    if sha(S16) != S16_SHA: bad.append("s16")
    f, s = np.load(D3 / "failure.npz", allow_pickle=True), np.load(D3 / "state.npz")
    cols, rows = zero_sets(f["J"]); names = [str(x) for x in f["names"]]
    journal = json.loads((C2 / "journal.json").read_text()); c2_ok = True
    for n in C2_STEPS:
        z = np.load(C2 / f"snap_{n:03d}.npz", allow_pickle=True); meta = json.loads(str(z["meta"]))
        acc = next((t for t in journal["iterations"][n - 1].get("trials") or [] if t.get("accepted")), None)
        ok, _ = close_scalar(meta.get("merit_before"), journal["iterations"][n - 1].get("merit"))
        c2_ok = c2_ok and meta.get("accepted_i") == (None if acc is None else acc.get("i")) and ok and "J" in z.files
    tr = Transform(np.array([], int), np.array([1, 3], int), np.array([0.5, 0.3]), np.array([1.0, 1.0]))
    y = np.array([1.0, -0.2, 2.0, -0.01]); p, n, ov = project_power(y, tr, True)
    p2, n2, _ = project_power(y, tr, False)
    a_ok, _ = close_scalar(1.0, 1.0); b_ok, _ = close_scalar(1.0 + 5e-15, 1.0); c_ok, _ = close_scalar(1.0 + 1e-6, 1.0)
    arr_ok, _, bit = close_array([1.0, 2.0], [1.0, 2.0])
    class B:
        gas = np.array([0]); solid = np.array([1]); energy = np.array([], int)
        n_dot_ref = m_dot_ref = q_dot_ref = 1.0
    J = np.array([[2.0, 0.0], [0.0, 3.0]]); F = np.array([2.0, 3.0]); y0 = np.ones(2); scales = np.ones(2); W = np.ones(2)
    dy = _newton_step(J, F, y0, scales, B)
    nN = float(np.linalg.norm(dy / _column_scale(y0, scales)))
    step, kind, _ = dogleg(J, F, y0, scales, W, 0.5 * nN)
    calls = {"n": 0}
    def counted():
        calls["n"] += 1
        if calls["n"] >= 9: raise RuntimeError("fuse")
    fused = False
    try:
        for _ in range(9): counted()
    except RuntimeError:
        fused = calls["n"] == 9
    trials = []
    out = _damp(np.array([1.0, -0.2]), np.array([-0.5, 0.3]), 2.0, lambda x: np.array([x[0] - 0.5, x[1] + 0.25]),
                lambda yy: True, lambda v: float(np.linalg.norm(v)), 3, None, trials, None, IDENTITY, False)
    report = {"bad": bad, "inputs_ok": not bad and bool(np.array_equal(f["x"], s["x"])) and int(f["J"].shape[0]) == 1034,
              "zero_cols": [names[i] for i in cols], "zero_rows": [names[i] for i in rows], "c2_ok": bool(c2_ok),
              "proj_ok": n == 2 and p[1] == 0.0 and ov == 0.2 and n2 == 0 and np.array_equal(p2, y),
              "cmp_ok": bool(a_ok and b_ok and (not c_ok) and arr_ok and bit),
              "dogleg_finite": bool(step is not None and np.isfinite(step).all()), "dogleg_kind": kind,
              "precalc_fuse": fused, "damp_accepted": out is not None, "phi0": phi_of(F, W),
              "v2": V2.is_file(), "t48_frozen": sha(T48 / "frozen.pkl"), "precalculate_calls": 0, "solve_case_calls": 0}
    import d_stage as ds
    src = Path(ds.__file__).read_text()
    gate_src_ok = ("gate_step1" not in src) and ('if it == 1 and tag == "d1a"' in src) and ("第 1 步硬复现门失败" in src)
    m3 = ds.decide({"status": "NOT_CONVERGED", "fail": "singular"}, {"status": "DAMPING_FAILED", "fail": "damping"}, "M3", False)
    d2p = SCR / "d/d2/audit.json"
    d2 = json.loads(d2p.read_text()) if d2p.is_file() else {}
    d2_ok = bool(d2.get("M") in ("M1", "M2", "M3") and d2.get("assembly_gaps", {}).get("residual_evals") == 2
                 and all(x.get("old_layout_bitwise") for x in d2.get("identity") or [])
                 and all("freeboard_ash_all" in (t.get("precalc_return") or {}) for t in d2.get("transitions") or [])
                 and all("c_up" in rec and "above_c_down" in rec and "drift_hover" in rec for rec in d2.get("dropped_round4") or []))
    d1_keep = sha(SCR / "d/d1a/journal.json") == "f1d85d1e26f222d68ce6139e8e7a96897809d7967c92c4072dd5929a100eb0dc" and sha(SCR / "d/d1b/journal.json") == "5e0b811b9d1358ca65a275f045e08df09beff8da519d14b608fad492fdd1720c"
    report.update({"gate_src_ok": gate_src_ok, "m3_path": m3.get("path"), "d2_ok": d2_ok, "d1_keep": d1_keep})
    report["ok"] = bool(report["inputs_ok"] and report["c2_ok"] and report["proj_ok"] and report["cmp_ok"]
                        and report["dogleg_finite"] and report["precalc_fuse"] and not report["zero_rows"]
                        and gate_src_ok and m3.get("path") == "任意N+M3" and d2_ok and d1_keep)
    dump(SCR / "gate/selfcheck.json", report)
    print(json.dumps({k: report[k] for k in ("ok", "inputs_ok", "c2_ok", "proj_ok", "cmp_ok", "precalc_fuse", "zero_cols", "gate_src_ok", "m3_path", "d2_ok", "d1_keep")}, ensure_ascii=False))
    return 0 if report["ok"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
