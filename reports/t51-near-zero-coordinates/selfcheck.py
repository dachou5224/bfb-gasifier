# -*- coding: utf-8 -*-
"""T51 合成自检：链式法则、零列、零点向外、投影、限额与比较失败熔断。不评价生产残差。"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
from hamel.solver.newton import Transform
from common import (Budget, Stop, check_hashes, close_array, close_scalar, diag_D, dump, exclusive,
                    map_Ju, near_zero_ok, project_power, to_u, u_to_x, y_from_u, zero_sets)
def chain_ok():
    x = np.array([2.0, 0.5, 3.0]); I = np.array([0, 1]); Jy = np.array([[4.0, 1.0, 0.2], [0.0, 1.5, -0.3], [0.1, 0.0, 2.0]])
    D = diag_D(x, I); Ju = map_Ju(Jy, D, I); return bool(np.allclose(Ju * D[None, :], Jy, rtol=0.0, atol=1e-15))
def zero_col_ok():
    cols, rows = zero_sets(np.array([[1.0, 0.0, 0.2], [0.0, 0.0, 0.3], [0.4, 0.0, 1.0]]))
    return cols.tolist() == [1] and rows.size == 0
def outward_ok():
    u = np.array([0.0, 1.0, 0.0]); du = np.array([-0.2, -0.1, 0.3]); dist = sorted((-u[i] / du[i], i) for i in range(3) if du[i] < 0.0); step = u + 0.5 * du
    return dist[0][0] == 0.0 and dist[0][1] == 0 and bool(np.any(step < 0.0))
def proj_ok():
    tr = Transform(np.array([], int), np.array([1, 3], int), np.array([0.5, 0.3]), np.array([1.0, 1.0]))
    y = np.array([1.0, -0.2, 2.0, -0.01]); p, n, ov = project_power(y, tr, True); p2, n2, _ = project_power(y, tr, False)
    return n == 2 and p[1] == 0.0 and ov == 0.2 and n2 == 0 and np.array_equal(p2, y)
def budget_ok():
    b = Budget(); b.J = 24; fused_J = fused_R = False
    try: b.add_J()
    except Stop: fused_J = True
    b.residual = 6000
    try: b.add_res()
    except Stop: fused_R = True
    return fused_J and fused_R and b.J == 24 and b.residual == 6000
def cmp_fuse_ok():
    a_ok, _ = close_scalar(1.0, 1.0); b_ok, _ = close_scalar(1.0 + 5e-15, 1.0); c_ok, _ = close_scalar(1.0 + 1e-6, 1.0); arr_ok, _, bit = close_array([1.0, 2.0], [1.0, 2.0])
    z_ok, _ = near_zero_ok([0.0, 1.0], [0.0, 1.0]); z_bad, _ = near_zero_ok([1e-20, 1.0], [0.0, 1.0]); fused = False
    try:
        if not c_ok: raise Stop("比较失败熔断")
    except Stop:
        fused = True
    return bool(a_ok and b_ok and (not c_ok) and arr_ok and bit and z_ok and (not z_bad) and fused)
def coord_ok():
    tr = Transform(np.array([0], int), np.array([1], int), np.array([0.5]), np.array([1.0])); x = np.array([2.0, 0.25, 0.0]); y = np.array([np.log(2.0), 0.5, 0.0]); I = np.array([0]); u = to_u(x, y, I)
    return bool(np.array_equal(u_to_x(u, tr, I), x) and np.allclose(y_from_u(u, I), y) and u[0] == 2.0)
def kkt_ok():
    g = np.array([0.4, -0.3, 0.2, -0.5]); mask = np.array([0.0, 0.0, -1.0, -1.0]); viol = np.zeros_like(g); viol[mask == 0] = np.abs(g[mask == 0]); viol[mask < 0] = np.maximum(0.0, -g[mask < 0])
    return bool(viol[0] == 0.4 and viol[1] == 0.3 and viol[2] == 0.0 and viol[3] == 0.5)
def c2_budget_ok():
    b = Budget(); b.j_max = 26; b.J = 26; fused = False
    try: b.add_J()
    except Stop: fused = True
    cols, _ = zero_sets(np.array([[1.0, 0.0], [0.0, 0.0]])); return fused and b.J == 26 and cols.tolist() == [1]
def main():
    c2 = len(sys.argv) > 1 and sys.argv[1] == "--c2"; bad = check_hashes(); out = exclusive(ROOT / (".scratch/t51/c2gate" if c2 else ".scratch/t51/gate"))
    keys = ("chain", "zero_col", "outward", "proj", "budget", "cmp_fuse", "coord") + (("kkt", "c2_budget") if c2 else ())
    report = {"hashes_ok": not bad, "bad": bad, "chain": bool(chain_ok()), "zero_col": bool(zero_col_ok()),
              "outward": bool(outward_ok()), "proj": bool(proj_ok()), "budget": bool(budget_ok()),
              "cmp_fuse": bool(cmp_fuse_ok()), "coord": bool(coord_ok()), "kkt": bool(kkt_ok()), "c2_budget": bool(c2_budget_ok()),
              "residual_calls": 0, "solve_case_calls": 0, "precalculate_calls": 0}
    report["ok"] = bool(report["hashes_ok"] and all(report[k] for k in keys)); dump(out / "selfcheck.json", report); print(json.dumps({k: report[k] for k in ("ok", "hashes_ok") + keys}, ensure_ascii=False))
    if not report["ok"]: raise SystemExit(1)
if __name__ == "__main__":
    main()
