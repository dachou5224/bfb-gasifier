# -*- coding: utf-8 -*-
"""T51 离线单点对照：A 复现门、B 坐标/差分、C 有限步与边界。预计算与正式求解 0。"""
from __future__ import annotations
import csv, json, pickle, signal, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import lsq_linear
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
from hamel.cases.config import SolverConfig
from hamel.kinetics.common import KineticsInputError
from hamel.properties.data import PropertyError
from hamel.solver.frozen import FreeboardDomainError, TrialNotEvaluable
from hamel.solver.gates import ResidualBlocks
from hamel.solver.newton import Transform, _at, _column_scale, _grouped_jacobian, _newton_step, _row_weights, build_rule
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import jacobian_layout, unknown_slots
from common import (A_DIR, B_DIR, Budget, D1A, D1B, EPS, ROOT as R, SCR, SQRT_EPS, Stop, WALL_S, ZERO3,
                    block_norms, check_hashes, close_array, close_scalar, diag_D, dump, exclusive, jsonable,
                    map_Ju, near_zero_ok, phi_of, project_power, rel_ref, rule2_ok, sha, to_u, u_to_x, weights,
                    y_from_u, zero_sets)
PHYS_EXC = (TrialNotEvaluable, FreeboardDomainError, KineticsInputError, PropertyError); BUD = Budget(); CACHE = {}
def on_alarm(*_a): raise Stop("进程级超时")
def ev_of(frozen):
    def ev(x):
        BUD.add_res(); return evaluate_residual(x, frozen).values
    return ev
def load_all():
    z = np.load(A_DIR / "r4_step.npz", allow_pickle=True); trd = json.loads((A_DIR / "r4_transform.json").read_text()); blk = json.loads((A_DIR / "r4_blocks.json").read_text())
    names = pickle.loads((A_DIR / "r4_names.pkl").read_bytes())["names"]; frozen = pickle.loads((A_DIR / "frozen_08.pkl").read_bytes()); br = np.load(D1A / "step1_branch.npz", allow_pickle=True)
    tr = Transform(np.array(trd["log"], int), np.array(trd["power"], int), np.array(trd["order"], float), np.array(trd["power_scale"], float))
    blocks = ResidualBlocks(np.array(blk["gas"], int), np.array(blk["solid"], int), np.array(blk["energy"], int),
                            blk["n_dot_ref"], blk["m_dot_ref"], blk["q_dot_ref"])
    cfg = SolverConfig(); slots = unknown_slots(frozen)
    rule = build_rule(slots, frozen, tr, tau=cfg.stock_roundoff_relative * float(frozen.geometric_mass_kg.sum()),
                      tau_n=cfg.stock_roundoff_relative * blocks.n_dot_ref)
    I, P = np.array(tr.log, int), np.array(tr.power, int); gas = np.array(blocks.gas, int); U = np.array([i for i in gas if i not in set(I.tolist()) | set(P.tolist())], int)
    return dict(z=z, br=br, frozen=frozen, tr=tr, blocks=blocks, names=names, rule=rule, slots=slots,
                W=weights(len(names), blocks), layout=jacobian_layout(slots, frozen), scales=np.array(z["scales"], float),
                I=I, P=P, U=U, n_ref=float(blocks.n_dot_ref), scan=json.loads((B_DIR / "scan.json").read_text()),
                ja=json.loads((D1A / "journal.json").read_text()), jb=json.loads((D1B / "journal.json").read_text()))
def add_cmp(checks, name, got, ref, arr=False):
    if arr:
        ok, d, bit = close_array(got, ref); checks.append({"name": name, "ok": bool(ok), "diff": d, "bitwise": bit})
    else:
        ok, d = close_scalar(got, ref); checks.append({"name": name, "ok": bool(ok), "got": jsonable(got), "ref": jsonable(ref), "diff": d})
    return checks[-1]["ok"]
def eval_y(y, s, trial=True):
    if trial: BUD.trial += 1
    return _at(y, ev_of(s["frozen"]), s["rule"].trial, s["tr"], s["rule"].explain)
def eval_x(x, s, trial=False):
    if trial: BUD.trial += 1
    try:
        BUD.add_res(); F = np.asarray(evaluate_residual(np.asarray(x, float), s["frozen"]).values, float)
    except PHYS_EXC as exc:
        return None, "reject", f"{type(exc).__name__}: {exc}"
    if F.shape != np.asarray(x).shape or (not np.isfinite(F).all()): return None, "reject", "残差非有限或形状不符"
    return F, "ok", ""
def prod_J(y, F, s):
    key = ("Jy", sha_arr(y), sha_arr(F))
    if key in CACHE: return CACHE[key]
    BUD.add_J(); J, stats = _grouped_jacobian(y, F, ev_of(s["frozen"]), s["scales"], s["rule"].trial, s["layout"], transform=s["tr"]); CACHE[key] = (J, stats); return J, stats
def sha_arr(a):
    return __import__("hashlib").sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def C_prod(y, s): return _column_scale(y, s["scales"])
def C_map(x, y, s): return diag_D(x, s["I"]) * C_prod(y, s)
def C_uni(x, y, s):
    C = C_prod(y, s).copy(); C[s["I"]] = np.maximum(np.abs(x[s["I"]]), s["n_ref"]); return C
def solve_y(J, F, y, s):
    BUD.lin += 1
    try:
        delta = _newton_step(J, F, y, s["scales"], s["blocks"]); R = _row_weights(len(y), s["blocks"]); rel = float(np.linalg.norm(R * (J @ delta + F)) / max(np.linalg.norm(R * F), 1e-300))
        return delta, rel, None
    except np.linalg.LinAlgError as exc:
        return None, None, str(exc)
def solve_u(Ju, F, C, s):
    BUD.lin += 1; W = s["W"]; A = (W[:, None] * np.asarray(Ju, float)) * np.asarray(C, float)[None, :]; b = -W * np.asarray(F, float)
    try:
        z = np.linalg.solve(A, b); du = np.asarray(C, float) * z; rel = float(np.linalg.norm(W * (Ju @ du + F)) / max(np.linalg.norm(W * F), 1e-300))
        return du, z, rel, None
    except np.linalg.LinAlgError as exc:
        return None, None, None, str(exc)
def phys_h(x, s, factor=1.0):
    h = np.zeros_like(x); I = s["I"]; h[I] = factor * SQRT_EPS * np.maximum(np.abs(x[I]), s["n_ref"]); return h
def neigh_rows(layout, col, n):
    nodes, _, _ = layout; rows = {}
    for r in range(n): rows.setdefault(int(nodes[r]), []).append(r)
    node = int(nodes[col]); return [r for item in (node - 1, node, node + 1) for r in rows.get(item, ())]
def col_phys(x, F0, col, step, s, full=False):
    trial = np.array(x, float, copy=True); trial[col] += step; F, status, reason = eval_x(trial, s)
    if status != "ok": raise Stop(f"物理差分点不可评价：{reason}")
    dx = float(trial[col] - x[col]); colv = np.zeros_like(F0); rows = range(x.size) if full else neigh_rows(s["layout"], col, x.size); colv[list(rows)] = (F[list(rows)] - F0[list(rows)]) / dx; return colv, dx
def grouped_I(x, F0, s, factor, count=True):
    if count: BUD.add_J()
    nodes, within, separate = s["layout"]; I = [int(i) for i in s["I"]]; h = phys_h(x, s, factor); J = np.zeros((x.size, x.size)); groups, fallbacks = {}, 0
    for c in I:
        if not separate[c]: groups.setdefault((int(nodes[c]) % 3, int(within[c])), []).append(c)
    for cols in groups.values():
        trial = np.array(x, float, copy=True)
        for c in cols: trial[c] += h[c]
        F, status, _ = eval_x(trial, s)
        if status != "ok":
            fallbacks += 1
            for c in cols: J[:, c] = col_phys(x, F0, c, h[c], s)[0]
            continue
        for c in cols:
            dx = float(trial[c] - x[c]); rows = neigh_rows(s["layout"], c, x.size); J[rows, c] = (F[rows] - F0[rows]) / dx
    for c in I:
        if separate[c]: J[:, c] = col_phys(x, F0, c, h[c], s)[0]
    return J, {"fallbacks": fallbacks, "groups": len(groups)}
def eval_u(u, s, trial=False):
    return eval_x(u_to_x(u, s["tr"], s["I"]), s, trial=trial)
def mixed_Ju(u, F0, s, factor=1.0):
    """F/G 后继：在 u 上重建。I 用物理 h，非 I 扰动原坐标；分子两端共用 u 表示。整阵计 1 次。"""; key = ("Ju", sha_arr(u), float(factor))
    if key in CACHE: return CACHE[key]
    BUD.add_J(); x = u_to_x(u, s["tr"], s["I"]); JuI, _ = grouped_I(x, F0, s, factor, count=False); Ju = np.zeros((u.size, u.size)); Ju[:, s["I"]] = JuI[:, s["I"]]
    Cy = C_prod(y_from_u(u, s["I"]), s); nodes, within, separate = s["layout"]; non = [c for c in range(u.size) if c not in set(s["I"].tolist())]; groups = {}
    for c in non:
        if not separate[c]: groups.setdefault((int(nodes[c]) % 3, int(within[c])), []).append(c)
    for cols in groups.values():
        trial = np.array(u, float, copy=True); steps = {c: SQRT_EPS * float(Cy[c]) for c in cols}
        for c, st in steps.items(): trial[c] += st
        F, status, reason = eval_u(trial, s)
        if status != "ok":
            for c in cols:
                tt = np.array(u, float, copy=True); tt[c] += steps[c]; Ft, stt, rst = eval_u(tt, s)
                if stt != "ok": raise Stop(f"非 I 差分不可评价：{rst}")
                rows = neigh_rows(s["layout"], c, u.size); Ju[rows, c] = (Ft[rows] - F0[rows]) / float(tt[c] - u[c])
            continue
        for c in cols:
            dx = float(trial[c] - u[c]); rows = neigh_rows(s["layout"], c, u.size); Ju[rows, c] = (F[rows] - F0[rows]) / dx
    for c in non:
        if separate[c]:
            tt = np.array(u, float, copy=True); st = SQRT_EPS * float(Cy[c]); tt[c] += st; Ft, stt, rst = eval_u(tt, s)
            if stt != "ok": raise Stop(f"非 I 差分不可评价：{rst}")
            rows = neigh_rows(s["layout"], c, u.size); Ju[rows, c] = (Ft[rows] - F0[rows]) / float(tt[c] - u[c])
    CACHE[key] = Ju; return Ju
def fill_trial(rec, F0, F, W, blocks, predF):
    bn, b0 = block_norms(F, W, blocks), block_norms(F0, W, blocks); phi0, act, pred = phi_of(F0, W), phi_of(F0, W) - phi_of(F, W), phi_of(F0, W) - phi_of(predF, W)
    rec.update(bn); rec.update(phi_act_drop=act, phi_pred_drop=pred,
                               rho=None if pred <= 100.0 * EPS * phi0 else act / pred,
                               descent=bool(bn["merit"] < b0["merit"]),
                               block_growth={k: bn[k] - b0[k] for k in ("gas", "solid", "energy")},
                               worst_row=int(np.argmax(0.5 * ((W * F) ** 2 - (W * F0) ** 2))),
                               phi_rel=(act / phi0) if phi0 else None)
    return rec
def trial_L(y, delta, alpha, F, J, s):
    point, nproj, ov = project_power(y + alpha * delta, s["tr"], True); vals, status, reason = eval_y(point, s)
    rec = {"alpha": float(alpha), "status": status, "reason": reason, "projected": nproj, "overshoot": ov, "feasible": status == "ok"}
    if status == "ok":
        fill_trial(rec, F, vals, s["W"], s["blocks"], F + J @ (point - y)); x = s["tr"].to_x(point); rec["min_I"] = float(np.min(x[s["I"]])); rec["neg_gas"] = bool(np.any(x[s["blocks"].gas] < 0.0))
        rec["underflow3"] = [n for n in ZERO3 if n in s["names"] and x[s["names"].index(n)] == 0.0]; rec["x"], rec["y"], rec["F"] = x, point, vals
    return rec
def explain_u(u, x, s):
    I, U, P = s["I"], s["U"], s["P"]
    if not np.isfinite(u).all() or not np.isfinite(x).all(): return "非有限"
    if np.any(u[I] < 0.0):
        i = int(I[np.argmax(u[I] < 0.0)]); return f"I 严格负（{s['names'][i]} = {u[i]:.3e}）"
    if np.any(u[P] < 0.0): return "幂变量 s < 0"
    tau_n = s["rule"].tau_n
    if tau_n is not None and np.any(u[U] < -tau_n): return "不变换的气体出流 < −τ_n"
    if np.any(x[s["rule"].temperature] <= 0.0): return "T ≤ 0"
    return ""
def trial_phys(u0, du, alpha, F, Ju, s, Ju_pred=True):
    u_before = np.array(u0, float) + alpha * np.asarray(du, float); u, nproj, ov = project_power(u_before, s["tr"], True); x = u_to_x(u, s["tr"], s["I"]); reason = explain_u(u, x, s)
    rec = {"alpha": float(alpha), "projected": nproj, "overshoot": ov, "reason": reason, "feasible": False,
           "proj_before_min": float(np.min(u_before[s["P"]])) if s["P"].size else None,
           "I_neg": int(np.count_nonzero(u[s["I"]] < 0.0)), "U_neg_strict": int(np.count_nonzero(u[s["U"]] < 0.0)),
           "I_zero": int(np.count_nonzero(u[s["I"]] == 0.0))}
    if reason:
        rec["status"] = "reject"; BUD.trial += 1; return rec
    vals, status, reason = eval_x(x, s, trial=True); rec.update(status=status, reason=reason, feasible=status == "ok")
    if status == "ok":
        pred = F + (Ju @ (u - u0) if Ju_pred else 0.0); fill_trial(rec, F, vals, s["W"], s["blocks"], pred)
        rec["min_I"] = float(np.min(x[s["I"]])); rec["neg_gas"] = bool(np.any(x[np.concatenate([s["I"], s["U"]])] < 0.0)); rec["x"], rec["u"], rec["F"] = x, u, vals; y = y_from_u(u, s["I"]); rec["y"] = y
    return rec
def bound_info(u, du, idx, names):
    rows = []
    for i in idx:
        if du[i] < 0.0: rows.append((-float(u[i]) / float(du[i]), names[int(i)], float(u[i]), float(du[i])))
    rows.sort()
    if not rows: return {"alpha_max": float("inf"), "second": float("inf"), "limit": None, "n": 0}
    return {"alpha_max": rows[0][0], "second": rows[1][0] if len(rows) > 1 else float("inf"),
            "limit": rows[0][1], "n": len(rows), "top": rows[:4]}
def scan_path(kind, y, x, F, J, direction, s):
    merit0 = block_norms(F, s["W"], s["blocks"])["merit"]; rows, first_eval, first_des, main = [], None, None, None; u0 = to_u(x, y, s["I"])
    for i in range(31):
        alpha = 2.0 ** (-i); rec = trial_L(y, direction, alpha, F, J, s) if kind == "L" else trial_phys(u0, direction, alpha, F, J, s)
        rec["i"] = i; slim = {k: v for k, v in rec.items() if k not in ("x", "y", "u", "F")}; rows.append(slim)
        if first_eval is None and rec.get("feasible"): first_eval = slim
        if first_des is None and rec.get("feasible") and rec.get("descent"): first_des = slim
        if main is None and rule2_ok(rec, merit0):
            main = rec; break
    return {"rows": rows, "first_eval": first_eval, "first_descent": first_des,
            "main": None if main is None else {k: v for k, v in main.items() if k not in ("x", "y", "u", "F")},
            "main_state": main, "merit0": merit0}
def observe_slots(x, s, J, delta, pf=False):
    I = s["I"]; order = I[np.argsort(x[I])[:6]]; zc, _ = zero_sets(J); extra = list(zc)
    if (not pf) and delta is not None: extra.append(int(I[np.argmax(np.abs(delta[I]))]))
    return list(dict.fromkeys([int(i) for i in list(order) + extra]))
def wcol(J, W, c): return float(np.linalg.norm(W * J[:, c]))
def rel_col(a, b, W):
    na, nb = float(np.linalg.norm(W * a)), float(np.linalg.norm(W * b))
    if na == 0.0 and nb == 0.0: return None, "unidentifiable"
    return float(np.linalg.norm(W * (a - b)) / max(na, nb)), "ok"
def slim_g(g): return {k: v for k, v in g.items() if k not in ("unbounded_z", "du", "z", "active_mask", "lb")}
def stage_a(s):
    out = exclusive(SCR / "a"); checks = []; z, br, names = s["z"], s["br"], s["names"]
    if len(names) != 1034 or s["I"].size != 528 or s["P"].size != 48 or s["U"].size != 48: raise Stop("槽数或掩码不符")
    if not (np.all(z["x0"][s["U"]] == 0.0) and np.all(br["x"][s["U"]] == 0.0)): raise Stop("P0/P¼ 的 U 不是精确零")
    x0, y0, F0 = np.array(z["x0"], float), np.array(z["y0"], float), np.array(z["F0"], float); add_cmp(checks, "P0_x_from_y", s["tr"].to_x(y0), x0, True)
    Fx, st, rs = eval_x(x0, s); Fy, sty, rsy = eval_y(y0, s, trial=False)
    if st != "ok" or sty != "ok": raise Stop("P0 残差不可评价")
    add_cmp(checks, "P0_F_repr", Fx, Fy, True); add_cmp(checks, "P0_F", Fx, F0, True); nz, _ = near_zero_ok(x0[s["I"]], s["tr"].to_x(y0)[s["I"]]); checks.append({"name": "P0_I_near", "ok": bool(nz)})
    J1, stats = prod_J(y0, Fx, s); add_cmp(checks, "P0_J", J1, z["J1"], True); d1, rel, err = solve_y(J1, Fx, y0, s)
    if err: raise Stop("P0 方向失败：" + err)
    add_cmp(checks, "P0_delta", d1, z["delta1"], True); add_cmp(checks, "P0_lin_rel", rel, s["ja"]["journal"][0]["lin_rel"]); trials = []
    for i, alpha in enumerate((1.0, 0.5, 0.25)):
        rec = trial_L(y0, d1, alpha, Fx, J1, s); rec["i"] = i; trials.append({k: v for k, v in rec.items() if k not in ("x", "y", "F")})
        if alpha == 1.0:
            add_cmp(checks, "P0_full_proj", rec.get("projected"), 18); yproj, _, _ = project_power(y0 + d1, s["tr"], True); add_cmp(checks, "P0_full_y", yproj, z["y2"], True)
            if rec.get("feasible"): add_cmp(checks, "P0_full_F", rec["F"], z["F2"], True)
            if rule2_ok(rec, block_norms(Fx, s["W"], s["blocks"])["merit"]): raise Stop("P0 全步不应通过规则 2")
        if alpha == 0.5 and rule2_ok(rec, block_norms(Fx, s["W"], s["blocks"])["merit"]): raise Stop("P0 半步不应通过规则 2")
        if alpha == 0.25:
            row = next(r for r in s["scan"]["rows"] if r.get("alpha") == 0.25)
            for k in ("merit", "gas", "solid", "energy", "projected"): add_cmp(checks, "P0_q_"+k, rec.get(k), row.get(k))
            if not rule2_ok(rec, block_norms(Fx, s["W"], s["blocks"])["merit"]): raise Stop("P0 四分之一步未通过规则 2")
            add_cmp(checks, "Pq_x", rec["x"], br["x"], True); add_cmp(checks, "Pq_y", rec["y"], br["y"], True); add_cmp(checks, "Pq_F", rec["F"], br["F"], True)
    add_cmp(checks, "branch_J_is_P0", True, bool(np.array_equal(br["J"], z["J1"]))); add_cmp(checks, "branch_delta_is_P0", True, bool(np.array_equal(br["delta"], z["delta1"])))
    xq, yq, Fq_ref = np.array(br["x"], float), np.array(br["y"], float), np.array(br["F"], float); add_cmp(checks, "Pq_x_from_y", s["tr"].to_x(yq), xq, True); Fq, st, _ = eval_x(xq, s)
    if st != "ok": raise Stop("P¼ 残差不可评价")
    add_cmp(checks, "Pq_F_re", Fq, Fq_ref, True); Jq, stq = prod_J(yq, Fq, s); dq, relq, errq = solve_y(Jq, Fq, yq, s)
    if errq: raise Stop("P¼ 方向失败：" + errq)
    refd = s["scan"]["next_dir"]["0.25"]; ja, jb = s["ja"]["journal"][1], s["jb"]["journal"][0]
    add_cmp(checks, "Pq_merit", block_norms(Fq, s["W"], s["blocks"])["merit"], ja["merit"]); add_cmp(checks, "Pq_max_dy", float(np.max(np.abs(dq))), refd["max_abs_dy"])
    add_cmp(checks, "Pq_scaled", float(np.linalg.norm(dq / C_prod(yq, s))), refd["scaled_norm"]); add_cmp(checks, "Pq_lin_rel", relq, ja["lin_rel"]); add_cmp(checks, "Pq_lin_rel_b", relq, jb["lin_rel"])
    for t in refd["trace"]:
        j = names.index(t["name"]); add_cmp(checks, t["name"]+".y", float(yq[j]), t["y"]); add_cmp(checks, t["name"]+".dy", float(dq[j]), t["dy"])
        add_cmp(checks, t["name"]+".jy", float(yq[j]), ja["watch"][refd["trace"].index(t)]["y"])
    y2, F2 = np.array(z["y2"], float), np.array(z["F2"], float); x2 = s["tr"].to_x(y2)
    if not np.all(x2[s["U"]] == 0.0): raise Stop("PF 的 U 不是精确零")
    Ff, st, _ = eval_x(x2, s)
    if st != "ok": raise Stop("PF 残差不可评价")
    add_cmp(checks, "PF_F", Ff, F2, True); Jf, stf = prod_J(y2, Ff, s); add_cmp(checks, "PF_J", Jf, z["J2"], True); zc, zr = zero_sets(Jf); znames = [names[i] for i in zc]
    add_cmp(checks, "PF_zero_rows", int(zr.size), 0); checks.append({"name": "PF_zero_cols", "ok": znames == list(ZERO3), "got": znames}); df, relf, errf = solve_y(Jf, Ff, y2, s)
    checks.append({"name": "PF_singular", "ok": errf is not None, "error": errf})
    pos3 = all(x2[names.index(n)] > 0.0 for n in ZERO3); checks.append({"name": "PF_phys_pos", "ok": pos3, "x": [float(x2[names.index(n)]) for n in ZERO3]}); ok = all(c["ok"] for c in checks)
    anchors = {"P0": {"x": x0, "y": y0, "F": Fx, "J": J1, "delta": d1, "rel": rel},
               "Pq": {"x": xq, "y": yq, "F": Fq, "J": Jq, "delta": dq, "rel": relq},
               "PF": {"x": x2, "y": y2, "F": Ff, "J": Jf, "delta": df, "rel": relf, "singular": errf}}
    report = {"ok": ok, "checks": checks, "P0_trials": trials, "J_stats": {"P0": stats, "Pq": stq, "PF": stf}, "budget": BUD.snap()}
    dump(out / "gate.json", report); np.savez(out / "anchors.npz", P0_delta=d1, Pq_delta=dq, **{f"{p}_{k}": anchors[p][k] for p in anchors for k in ("x", "y", "F", "J") if anchors[p][k] is not None})
    if not ok: raise Stop("A 复现门失败")
    return anchors, report
def stage_b(s, anchors):
    out = exclusive(SCR / "b"); table, deep = [], []; summary = {}
    for tag in ("P0", "Pq", "PF"):
        a = anchors[tag]; x, y, F, Jy, delta = a["x"], a["y"], a["F"], a["J"], a["delta"]; Fx, st, _ = eval_x(x, s); Fy, sty, _ = eval_y(y, s, trial=False)
        if st != "ok" or sty != "ok": raise Stop(tag + " B 基准残差不可评价")
        okF, dF, _ = close_array(Fx, F); okY, dY, _ = close_array(Fy, F)
        if not (okF and okY): raise Stop(tag + " 表示下基准 F 不一致")
        D = diag_D(x, s["I"]); Ju0 = map_Ju(Jy, D, s["I"]); Cm, Cu, Cp = C_map(x, y, s), C_uni(x, y, s), C_prod(y, s); scaled_y = Jy * Cp[None, :]; scaled_u = Ju0 * Cm[None, :]
        b0 = {"map_scaled_max": float(np.max(np.abs(scaled_y - scaled_u))), "Ddy": None if delta is None else (D * delta)}; du_map, _, rel_map, err_map = solve_u(Ju0, F, Cm, s)
        du_uni0, _, rel_uni0, err_uni0 = solve_u(Ju0, F, Cu, s)
        if delta is not None and du_map is not None:
            b0.update(dir_vs_Ddy=float(np.max(np.abs(du_map - D * delta))), X_uses_Ddy=True)
        b0.update(rel_map=rel_map, err_map=err_map, rel_uni=rel_uni0, err_uni=err_uni0,
                  scale_drift=None if du_map is None or du_uni0 is None else float(np.max(np.abs(du_map - du_uni0))))
        Ju_h, st_h = grouped_I(x, Fx, s, 1.0); Ju1 = np.array(Jy, float, copy=True); Ju1[:, s["I"]] = Ju_h[:, s["I"]]; Ju_half, _ = grouped_I(x, Fx, s, 0.5); Ju_q, _ = grouped_I(x, Fx, s, 0.25)
        sens = {"h_half": float(np.max(np.abs(Ju_half[:, s["I"]] - Ju_h[:, s["I"]]))),
                "h_quarter": float(np.max(np.abs(Ju_q[:, s["I"]] - Ju_h[:, s["I"]])))}
        du_f, _, rel_f, err_f = solve_u(Ju1, F, Cu, s); zc1, zr1 = zero_sets(Ju1); obs = observe_slots(x, s, Jy, delta, pf=(tag == "PF")); h = phys_h(x, s, 1.0)
        for c in s["I"]:
            dx = float((x[c] + h[c]) - x[c])
            table.append({"point": tag, "slot": s["names"][int(c)], "x": float(x[c]), "dx_h": dx, "h_over_x": float(h[c] / x[c]) if x[c] else None,
                          "nnz_B0": int(np.count_nonzero(Ju0[:, c])), "nnz_B1": int(np.count_nonzero(Ju1[:, c])),
                          "wcol_B0": wcol(Ju0, s["W"], c), "wcol_B1": wcol(Ju1, s["W"], c), "deep": int(c) in obs})
        for c in obs:
            rec = {"point": tag, "slot": s["names"][c], "x": float(x[c])}; step_y = SQRT_EPS * float(Cp[c]); ytrial = np.array(y, float); ytrial[c] += step_y
            vals, status, reason = eval_y(ytrial, s, trial=False); rec["y_status"] = status
            if status == "ok":
                col_y = (vals - F) / step_y; rec["y_vs_group"], rec["y_vs_group_flag"] = rel_col(col_y, Jy[:, c], s["W"]); rec["B0_from_y"] = col_y / D[c] if c in set(s["I"].tolist()) and D[c] else col_y
            col_p, dxp = col_phys(x, Fx, c, h[c], s, full=True) if c in set(s["I"].tolist()) else (None, None)
            if col_p is not None:
                rec["B1_vs_group"], rec["B1_vs_group_flag"] = rel_col(col_p, Ju1[:, c], s["W"])
            probes = []
            if x[c] > 0.0:
                for rel in (2.0 ** -8, 2.0 ** -12, 2.0 ** -16):
                    xt = np.array(x, float); xt[c] = x[c] * (1.0 + rel); dx = float(xt[c] - x[c]); Ft, stt, rst = eval_x(xt, s); item = {"rel": rel, "dx": dx, "status": stt, "reason": rst}
                    if stt == "ok" and dx != 0.0: item["sec"] = (Ft - Fx) / dx
                    probes.append(item)
                secs = [p.get("sec") for p in probes]; stable, ref = False, None
                if all(v is not None for v in secs):
                    d01, f01 = rel_col(secs[0], secs[1], s["W"]); d12, f12 = rel_col(secs[1], secs[2], s["W"]); nz = all(float(np.linalg.norm(s["W"] * v)) > 0.0 for v in secs)
                    if nz and f01 == "ok" and f12 == "ok" and d01 <= 0.05 and d12 <= 0.05:
                        stable, ref = True, secs[2]
                rec["stable"] = stable
                if stable:
                    e0, _ = rel_ref(Ju0[:, c], ref, s["W"]); e1, _ = rel_ref(Ju1[:, c], ref, s["W"]); rec["B0_err"], rec["B1_err"] = e0, e1
                    rec["B0_flag"] = "secant" if e0 is None or e0 > 0.10 else "ok"; rec["B1_flag"] = "secant" if e1 is None or e1 > 0.10 else "ok"
                else:
                    rec["B0_flag"] = rec["B1_flag"] = "unresolved"
                if x[c] - abs(probes[-1]["dx"]) > 0.0:
                    xm = np.array(x, float); xm[c] = x[c] - probes[-1]["dx"]; Fm, stm, _ = eval_x(xm, s); xp = np.array(x, float); xp[c] = x[c] + probes[-1]["dx"]; Fp, stp, _ = eval_x(xp, s)
                    if stm == "ok" and stp == "ok": rec["sym"] = (Fp - Fm) / (2.0 * probes[-1]["dx"])
            rec["probes"] = [{k: v for k, v in p.items() if k != "sec"} | ({"sec_norm": None if p.get("sec") is None else float(np.linalg.norm(s["W"] * p["sec"]))} ) for p in probes]
            rec.update(coord_unchanged=bool(ytrial[c] == y[c]), x_unchanged_y=bool(s["tr"].to_x(ytrial)[c] == x[c]),
                       F_unchanged_y=None if status != "ok" else bool(np.array_equal(vals, F)),
                       x_unchanged_h=None if c not in set(s["I"].tolist()) else bool(((x[c] + h[c]) - x[c]) == 0.0))
            deep.append(rec)
        summary[tag] = {"B0": b0, "B1": {"rel": rel_f, "err": err_f, "zero_cols": [s["names"][i] for i in zc1],
                                         "zero_rows": [s["names"][i] for i in zr1], "stats": st_h, "sens": sens,
                                         "du": None if du_f is None else du_f, "flip": None if (delta is None or du_f is None) else int(np.count_nonzero(np.sign(du_f[s["I"]]) != np.sign((D * delta)[s["I"]])))},
                        "Ju0": Ju0, "Ju1": Ju1, "Cu": Cu, "D": D, "obs": obs}
        dump(out / f"{tag}.json", {"B0": {k: v for k, v in b0.items() if k != "Ddy"}, "B1": {k: v for k, v in summary[tag]["B1"].items() if k != "du"},
                                   "deep": [{k: v for k, v in r.items() if k not in ("sym", "B0_from_y")} | {"sym_norm": None if r.get("sym") is None else float(np.linalg.norm(s["W"] * r["sym"])),
                                            "B0_from_y_norm": None if r.get("B0_from_y") is None else float(np.linalg.norm(s["W"] * np.asarray(r["B0_from_y"])))} for r in deep if r["point"] == tag]})
        np.savez(out / f"{tag}.npz", Ju0=Ju0, Ju1=Ju1, Cu=Cu, D=D, du_f=np.array([] if du_f is None else du_f), Ddy=np.array([] if delta is None else D * delta))
    with (HERE / "col_resolution.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(table)
    dump(out / "summary.json", {"budget": BUD.snap(), "points": {k: {"B1_rel": summary[k]["B1"]["rel"], "B1_err": summary[k]["B1"]["err"], "zero_cols": summary[k]["B1"]["zero_cols"]} for k in summary}})
    return summary
def successor(kind, state, s):
    if state is None: return {"status": "missing"}
    x, F = state["x"], state["F"]; F2, st, rs = eval_x(x, s)
    if st != "ok": return {"status": "reject", "reason": rs}
    ok, d, bit = close_array(F2, F); rec = {"F_ok": bool(ok), "F_diff": d, "F_bit": bit}
    if kind == "L":
        y = state["y"]; vals, sty, rsy = eval_y(y, s, trial=False)
        if sty != "ok": return {"status": "reject", "reason": rsy}
        J, _ = prod_J(y, vals, s); delta, rel, err = solve_y(J, vals, y, s); rec.update(kind="L", solvable=err is None, err=err, rel=rel, zero_cols=[s["names"][i] for i in zero_sets(J)[0]])
        if delta is not None:
            rec["alpha_I"] = bound_info(x, diag_D(x, s["I"]) * delta, s["I"], s["names"]); rec["finite"] = bool(np.isfinite(delta).all()); rec["lin_ok"] = rel is not None and rel <= 1e-8
        return rec
    if kind == "X":
        if np.any(x[s["I"]] <= 0.0): return {"status": "irreversible", "kind": "X"}
        y = state.get("y")
        if y is None: y = y_from_u(state["u"], s["I"])
        vals, sty, rsy = eval_y(y, s, trial=False)
        if sty != "ok": return {"status": "reject", "reason": rsy}
        okY, dY, bitY = close_array(vals, F); rec.update(eval_y_vs_main=bool(okY), eval_y_diff=dY, eval_y_bit=bitY)
        J, _ = prod_J(y, vals, s); D = diag_D(s["tr"].to_x(y), s["I"]); Ju = map_Ju(J, D, s["I"]); delta, rel, err = solve_y(J, vals, y, s)
        rec.update(kind="X", solvable=err is None, err=err, rel=rel, zero_cols=[s["names"][i] for i in zero_sets(J)[0]])
        if delta is not None:
            du = D * delta; rec["alpha"] = bound_info(to_u(s["tr"].to_x(y), y, s["I"]), du, np.concatenate([s["I"], s["U"]]), s["names"])
            rec["finite"] = bool(np.isfinite(du).all()); rec["lin_ok"] = rel is not None and rel <= 1e-8
        return rec
    u = state.get("u")
    if u is None: u = to_u(x, state["y"], s["I"])
    Fu, stu, rsu = eval_u(u, s)
    if stu != "ok": return {"status": "reject", "reason": rsu}
    okU, dU, bitU = close_array(Fu, F); rec.update(u_vs_main=bool(okU), u_diff=dU, u_bit=bitU)
    Ju = mixed_Ju(u, Fu, s, 1.0); y = y_from_u(u, s["I"]); Cu = C_uni(u_to_x(u, s["tr"], s["I"]), y, s); du, z, rel, err = solve_u(Ju, Fu, Cu, s)
    rec.update(kind=kind, solvable=err is None, err=err, rel=rel, zero_cols=[s["names"][i] for i in zero_sets(Ju)[0]],
               du_unconst=None if du is None else du)
    if du is not None:
        rec["alpha_unconst"] = bound_info(u, du, np.concatenate([s["I"], s["U"]]), s["names"])
        rec["finite"] = bool(np.isfinite(du).all()); rec["lin_ok"] = rel is not None and rel <= 1e-8; rec["alpha"] = rec["alpha_unconst"]
    if kind == "G":
        g = solve_G(Ju, Fu, Cu, u, s); rec["G"] = g; rec["alpha"] = bound_info(u, g["du"], np.concatenate([s["I"], s["U"]]), s["names"])
        rec["actual_neg"] = int(np.count_nonzero((u + g["du"])[np.concatenate([s["I"], s["U"]])] < 0.0))
    return rec
def solve_G(Ju, F, C, u, s):
    BUD.lin += 1; W = s["W"]; A = (W[:, None] * Ju) * C[None, :]; b = -W * F; lb = np.full(u.size, -np.inf); ub = np.full(u.size, np.inf)
    iu = np.concatenate([s["I"], s["U"]]); lb[iu] = -u[iu] / C[iu]; res = lsq_linear(A, b, bounds=(lb, ub), method="bvls", tol=1e-10, max_iter=None)
    z = np.asarray(res.x, float); du = C * z; pred = phi_of(F, W) - phi_of(F + Ju @ du, W); unb = res.unbounded_sol; margin = z[iu] - lb[iu]
    overshoot = float(max(0.0, -np.min(u[iu] + du[iu]))); unresolved = bool(int(res.status) == 2 and float(res.optimality) > 1e-10)
    ok = bool(res.success and np.isfinite(du).all() and np.all(margin >= 0.0) and overshoot == 0.0
              and pred > 0.0 and float(res.optimality) <= 1e-10 and not unresolved)
    return {"status": int(res.status), "nit": int(res.nit), "cost": float(res.cost), "optimality": float(res.optimality),
            "success": bool(res.success), "message": str(res.message), "finite": bool(np.isfinite(du).all()),
            "min_margin": float(np.min(margin)), "pred_drop": float(pred), "overshoot": overshoot,
            "active": int(np.count_nonzero(res.active_mask[iu] != 0)),
            "active_idx": [int(i) for i in iu[res.active_mask[iu] != 0][:16]],
            "unbounded_rank": int(unb[2]), "unbounded_z": unb[0], "du": du, "z": z,
            "active_mask": np.asarray(res.active_mask, float), "lb": lb,
            "unresolved": unresolved, "ok": ok}
def stage_c(s, anchors, bsum, out=None):
    out = exclusive(SCR / "c" if out is None else out); paths, table = {}, []
    for tag in ("P0", "Pq", "PF"):
        a = anchors[tag]; x, y, F, Jy, delta = a["x"], a["y"], a["F"], a["J"], a["delta"]; D = bsum[tag]["D"]; Ju1, Cu = bsum[tag]["Ju1"], bsum[tag]["Cu"]; dirs = {}
        if delta is not None:
            dirs["L"] = ("L", Jy, delta); dirs["X"] = ("X", bsum[tag]["Ju0"], D * delta)
        du_f, _, rel_f, err_f = solve_u(Ju1, F, Cu, s)
        if du_f is not None: dirs["F"] = ("F", Ju1, du_f)
        g = solve_G(Ju1, F, Cu, to_u(x, y, s["I"]), s); dirs["G"] = ("G", Ju1, g["du"]); point = {"G_solve": slim_g(g), "F_err": err_f, "F_rel": rel_f, "G_du": g["du"], "F_du": du_f}
        if du_f is not None:
            uz = g["unbounded_z"]; du_u = Cu * uz; point["solver_gap"] = float(np.max(np.abs(du_u - du_f))); point["solver_rank"] = g["unbounded_rank"]
            point["unbounded_pred"] = phi_of(F, s["W"]) - phi_of(F + Ju1 @ du_u, s["W"]); point["F_pred"] = phi_of(F, s["W"]) - phi_of(F + Ju1 @ du_f, s["W"])
            point["unbounded_bound"] = bound_info(to_u(x, y, s["I"]), du_u, np.concatenate([s["I"], s["U"]]), s["names"])
            point["F_bound"] = bound_info(to_u(x, y, s["I"]), du_f, np.concatenate([s["I"], s["U"]]), s["names"]); point["G_bound"] = bound_info(to_u(x, y, s["I"]), g["du"], np.concatenate([s["I"], s["U"]]), s["names"])
        for kind, (_lab, J, direc) in dirs.items():
            scan = scan_path("L" if kind == "L" else "P", y, x, F, J, direc, s); main = scan["main_state"]; succ = successor(kind, main, s); u0 = to_u(x, y, s["I"])
            bI = bound_info(u0, direc if kind != "L" else D * direc, s["I"], s["names"]); bU = bound_info(u0, direc if kind != "L" else direc, s["U"], s["names"])
            bIU = bound_info(u0, direc if kind != "L" else np.where(np.isin(np.arange(y.size), s["I"]), D * direc, direc), np.concatenate([s["I"], s["U"]]), s["names"]); probe = None
            if kind != "L" and np.isfinite(bIU["alpha_max"]) and bIU["alpha_max"] > 0.0:
                ap = min(1.0, 0.99 * bIU["alpha_max"]); probe = trial_phys(u0, direc, ap, F, J, s); probe = {k: v for k, v in probe.items() if k not in ("x", "y", "u", "F")}
            gsucc = succ.get("G")
            if isinstance(gsucc, dict): succ = dict(succ); succ["G"] = slim_g(gsucc)
            rec = {"point": tag, "path": kind, "main": scan["main"], "succ": {k: v for k, v in succ.items() if k not in ("du", "du_unconst")},
                   "bound_I": bI, "bound_U": bU, "bound_IU": bIU, "probe": probe, "n_rows": len(scan["rows"]),
                   "rows": scan["rows"], "first_eval": scan["first_eval"], "first_descent": scan["first_descent"],
                   "direction": np.asarray(direc, float), "G_current_ok": None if kind != "G" else bool(g.get("ok"))}
            if kind == "X" and delta is not None:
                neg = [( -1.0 / delta[i], s["names"][int(i)]) for i in s["I"] if delta[i] < 0.0]; rec["alpha_max_I_from_dy"] = min(neg)[0] if neg else float("inf")
            paths[f"{tag}_{kind}"] = rec; m = scan["main"] or {}
            table.append({"point": tag, "path": kind, "alpha": m.get("alpha"), "merit": m.get("merit"),
                          "phi_rel": m.get("phi_rel"), "rule2": bool(m), "neg_gas": m.get("neg_gas"),
                          "succ": succ.get("status") or succ.get("solvable"), "alpha_max": (bIU if kind != "L" else bI).get("alpha_max")})
            dump(out / f"{tag}_{kind}.json", rec)
        if tag in ("P0", "Pq"):
            L = paths[f"{tag}_L"]["main"]; want = 0.25 if tag == "P0" else 0.5
            if not L or abs(float(L.get("alpha", -1)) - want) > 0: raise Stop(f"{tag} L 未选中 {want}")
            if tag == "Pq":
                half = trial_L(y, delta, 0.5, F, Jy, s)
                if set(half.get("underflow3") or []) != set(ZERO3): raise Stop("P¼ 半步未复现三槽下溢")
        point["budget"] = BUD.snap(); dump(out / f"{tag}.json", point)
    with (HERE / "path_compare.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(table)
    dump(out / "summary.json", {"budget": BUD.snap(), "paths": {k: {"alpha": (v["main"] or {}).get("alpha"), "phi_rel": (v["main"] or {}).get("phi_rel")} for k, v in paths.items()}})
    return paths
def qualify(tag, kind, paths):
    rec = paths.get(f"{tag}_{kind}")
    if not rec or not rec.get("main"): return False, "no_main"
    m, succ = rec["main"], rec["succ"]
    if m.get("neg_gas"): return False, "neg_gas"
    if not (m.get("phi_rel") is not None and m["phi_rel"] >= 0.01): return False, "microstep"
    if kind == "X" and succ.get("status") == "irreversible": return False, "irreversible"
    if kind == "X" and succ.get("eval_y_vs_main") is False: return False, "X_base"
    if not succ.get("solvable") and kind != "G": return False, "succ_unsolvable"
    alpha = None
    if kind == "L": alpha = (succ.get("alpha_I") or {}).get("alpha_max")
    else: alpha = (succ.get("alpha") or {}).get("alpha_max")
    if kind == "G":
        if not rec.get("G_current_ok"): return False, "G_current"
        g = succ.get("G") or {}
        if not g.get("ok"): return False, "G_succ"
        if not succ.get("F_ok", True) or not succ.get("u_vs_main", True): return False, "G_base"
        alpha = (succ.get("alpha") or {}).get("alpha_max")
    if alpha is None or not (alpha >= 2.0 ** -30): return False, "succ_step"
    if kind != "G" and not succ.get("lin_ok"): return False, "succ_lin"
    return True, "ok"
def decide(paths, bsum):
    q = {k: {p: qualify(p, k, paths) for p in ("P0", "Pq")} for k in ("X", "F", "G")}; pick = "X" if all(q["X"][p][0] for p in ("P0", "Pq")) else None; notes = []
    if pick is None and all(q["F"][p][0] for p in ("P0", "Pq")):
        notes.append("F 两点合格且 X 至少一处失败；须再核 B2 误差与边界结论后才能把差分构造列为建议")
    if pick is None and (not q["F"]["Pq"][0] or not q["F"]["P0"][0]) and all(q["G"][p][0] for p in ("P0", "Pq")):
        notes.append("G 候选须排除求解器差异并给出限制槽与活动集对应；当前只登记观察")
    verdict = pick or ("全部否定或证据不足" if not any(q[k][p][0] for k in q for p in q[k]) else "未决")
    return {"qualify": {k: {p: {"ok": q[k][p][0], "why": q[k][p][1]} for p in q[k]} for k in q},
            "recommend": pick, "verdict": verdict, "notes": notes, "unresolved": pick is None}
def revise():
    prior = {"residual": 1911, "trial": 148, "J": 18, "lin": 27, "elapsed_s": 142.682953166}
    BUD.residual, BUD.trial, BUD.J, BUD.lin = prior["residual"], prior["trial"], prior["J"], prior["lin"]; BUD.t0 = time.monotonic() - prior["elapsed_s"]; exclusive(SCR / "rev")
    s = load_all(); anc = np.load(SCR / "a/anchors.npz")
    anchors = {tag: {"x": anc[f"{tag}_x"], "y": anc[f"{tag}_y"], "F": anc[f"{tag}_F"], "J": anc[f"{tag}_J"],
                     "delta": None if tag == "PF" else anc["P0_delta" if tag == "P0" else "Pq_delta"]} for tag in ("P0", "Pq", "PF")}
    rows = []; out = exclusive(SCR / "rev/b2")
    for tag in ("P0", "Pq", "PF"):
        b = np.load(SCR / "b" / f"{tag}.npz"); x, F = anchors[tag]["x"], anchors[tag]["F"]
        for rec0 in json.loads((SCR / "b" / f"{tag}.json").read_text())["deep"]:
            c = s["names"].index(rec0["slot"]); item = {"point": tag, "slot": rec0["slot"], "stable": bool(rec0.get("stable"))}
            if rec0.get("stable"):
                secs = []
                for rel in (2.0 ** -8, 2.0 ** -12, 2.0 ** -16):
                    xt = np.array(x, float); xt[c] = x[c] * (1.0 + rel); dx = float(xt[c] - x[c]); Ft, st, _ = eval_x(xt, s)
                    if st != "ok" or dx == 0.0: secs = []; break
                    secs.append((Ft - F) / dx)
                if len(secs) == 3:
                    e0, _ = rel_ref(b["Ju0"][:, c], secs[2], s["W"]); e1, _ = rel_ref(b["Ju1"][:, c], secs[2], s["W"])
                    f0 = "secant" if e0 is None or e0 > 0.10 else "ok"; f1 = "secant" if e1 is None or e1 > 0.10 else "ok"
                    item.update(B0_err=e0, B1_err=e1, B0_flag=f0, B1_flag=f1, flag_flip=bool(rec0.get("B0_flag") != f0 or rec0.get("B1_flag") != f1))
            rows.append(item)
    dump(out / "errors.json", {"rows": rows, "budget": BUD.snap()}); bsum = {tag: {k: np.load(SCR / "b" / f"{tag}.npz")[k] for k in ("Ju0", "Ju1", "Cu", "D")} for tag in ("P0", "Pq", "PF")}
    paths = stage_c(s, anchors, bsum, out=SCR / "rev/c"); decision = decide(paths, bsum)
    dump(SCR / "rev/final.json", {"b2": rows, "decision": decision, "budget": BUD.snap(), "prior": prior,
                                  "flag_flips": [r for r in rows if r.get("flag_flip")]})
    print(json.dumps(jsonable({"ok": True, "verdict": decision["verdict"], "budget": BUD.snap()}), ensure_ascii=False))
C2_NEED = {
    ".scratch/t51/a/anchors.npz": "2a57943b991669e915cce5c7b4e024ef7bf4b34ad5bf30b16774e3e3f38e6325",
    ".scratch/t51/b/P0.npz": "9f13cd951fe86c8ec04623458b90699dbad4b38e2d368806a2ca1d37d2b19925",
    ".scratch/t51/b/Pq.npz": "9afd1898650ded7027a8c2ab197eae1f9152edd5b111e3096a0ed5043cd6ec01",
    ".scratch/t51/c/Pq.json": "1dd6a7b23fbb958f1102baa572b3571bb42fe62b11039e5d827bfc182cddb351",
    ".scratch/t51/c/Pq_G.json": "ae597eaac686df3a7e5e95a13b4ef3d47feb957e0251e266426da106051f1663",
    ".scratch/t51/rev/c/P0.json": "0c04db22a9da75f8f129e01e1f51f5e5097a075501063c4ea613f61857f41a42",
    ".scratch/t51/rev/c/P0_G.json": "4466eaf01173ff98d53bba7db56c6d44803764543ef4fd662cd48fb91235adf5",
    ".scratch/t51/rev/final.json": "9ced23869ba8678708b08d7a6193a170803493a0e09273ccd069da69a6cb2bf2",
    ".scratch/t51/fuse.json": "9d65c276e2d03957609ffd4684a3fcbce8f34092d06dd4098d4d52a9ff798e4d",
    "reports/t51-near-zero-coordinates/evidence_manifest.json": "7a3c791cec5af57eb58c2d1ce5d6d7576a2e6d8546674ba9993ed141f5ebe882"}
def kkt_card(g, mask):
    viol = np.zeros_like(g); free, lo, hi = mask == 0, mask < 0, mask > 0; viol[free] = np.abs(g[free]); viol[lo] = np.maximum(0.0, -g[lo]); viol[hi] = np.maximum(0.0, g[hi]); return viol
def bound_class(u, du, idx, names):
    z_out, rnd, touch = [], [], []
    for i in idx:
        if du[i] >= 0.0: continue
        nxt = float(u[i] + du[i])
        if u[i] == 0.0: z_out.append(names[int(i)])
        elif nxt < 0.0: rnd.append(names[int(i)])
        elif nxt == 0.0: touch.append(names[int(i)])
    return {"zero_out": z_out[:8], "n_zero_out": len(z_out), "roundoff": rnd[:8], "n_roundoff": len(rnd), "touch": touch[:8], "n_touch": len(touch)}
def pack_dir(u, du, F, Ju, s):
    iu = np.concatenate([s["I"], s["U"]]); b = bound_info(u, du, iu, s["names"])
    return {"bound": b, "pred": float(phi_of(F, s["W"]) - phi_of(F + Ju @ du, s["W"])), "class": bound_class(u, du, iu, s["names"]),
            "neg": int(np.count_nonzero((u + du)[iu] < 0.0)), "overshoot": float(max(0.0, -np.min((u + du)[iu])))}
def scale_rows(A, r, g, z, lb, mask, names):
    nrm = np.linalg.norm(A, axis=0); rn = float(np.linalg.norm(r)); viol = kkt_card(g, mask); rows = []
    for i in range(g.size):
        ni = float(nrm[i]); item = {"i": i, "slot": names[i], "n": ni, "g": float(g[i]), "viol": float(viol[i]), "mask": float(mask[i]),
                                    "margin": float(z[i] - lb[i]) if np.isfinite(lb[i]) else None,
                                    "viol_n": None if ni == 0.0 or rn == 0.0 else float(viol[i] / (ni * rn))}
        if ni == 0.0: item["t"] = item["drop"] = item["drop_frac"] = None
        else:
            t = max(float(lb[i] - z[i]) if np.isfinite(lb[i]) else -np.inf, float(-g[i] / (ni * ni))); drop = float(-g[i] * t - 0.5 * ni * ni * t * t); cost = 0.5 * rn * rn
            item.update(t=t, drop=drop, drop_frac=None if cost == 0.0 else drop / cost)
        rows.append(item)
    return rows, nrm, viol
def diagnose(Ju, F, C, u, s, du_f, gsol):
    W = s["W"]; A = (W[:, None] * Ju) * C[None, :]; z = gsol["z"]; r = A @ z + W * F; g = A.T @ r; mask = gsol["active_mask"]; names = s["names"]; iu = np.concatenate([s["I"], s["U"]]); du_u = C * gsol["unbounded_z"]
    rows, nrm, viol = scale_rows(A, r, g, z, gsol["lb"], mask, names); free = mask == 0; lo = mask < 0
    def top(sel, key):
        idx = np.flatnonzero(sel)
        if idx.size == 0: return None
        j = int(idx[np.argmax(key[idx])])
        return {"slot": names[j], "i": j, "val": float(key[j]), "g": float(g[j]), "margin": None if not np.isfinite(gsol["lb"][j]) else float(z[j] - gsol["lb"][j])}
    scipy_like = g * mask; scipy_like[free] = np.abs(g[free]); unb_lim = pack_dir(u, du_u, F, Ju, s)["bound"].get("limit")
    act = set(int(i) for i in iu[mask[iu] != 0]); lim_i = None if unb_lim is None else names.index(unb_lim); vn = np.array([0.0 if r0["viol_n"] is None else r0["viol_n"] for r0 in rows])
    return {"cost": float(0.5 * np.dot(r, r)), "r_norm": float(np.linalg.norm(r)), "kkt_card": float(np.max(viol)), "kkt_scipy": float(np.max(scipy_like)),
            "opt_match": bool(abs(float(np.max(scipy_like)) - float(gsol["optimality"])) <= 1e-12 + 1e-10 * abs(float(gsol["optimality"]))),
            "free_max": top(free, np.abs(g)), "bound_max": top(lo, np.maximum(0.0, -g)), "n_min": float(np.min(nrm[nrm > 0])) if np.any(nrm > 0) else None,
            "n_max": float(np.max(nrm)), "n_zero": int(np.count_nonzero(nrm == 0.0)), "viol_max": top(np.ones(g.size, bool), viol),
            "viol_n_max": top(np.array([r0["viol_n"] is not None for r0 in rows]), vn), "F": None if du_f is None else pack_dir(u, du_f, F, Ju, s),
            "U": pack_dir(u, du_u, F, Ju, s), "G": pack_dir(u, gsol["du"], F, Ju, s),
            "flip_FG": None if du_f is None else int(np.count_nonzero(np.sign(du_f[s["I"]]) != np.sign(gsol["du"][s["I"]]))),
            "flip_UG": int(np.count_nonzero(np.sign(du_u[s["I"]]) != np.sign(gsol["du"][s["I"]]))),
            "unb_limit_in_active": None if lim_i is None else bool(lim_i in act), "feasible": bool(np.all((z[iu] - gsol["lb"][iu]) >= 0.0)),
            "Gsol": slim_g(gsol), "rows": rows, "r": r, "g": g, "A_n": nrm}
def c2():
    prior = {"residual": 2663, "trial": 227, "J": 24, "lin": 38, "elapsed_s": 222.954651458}
    BUD.residual, BUD.trial, BUD.J, BUD.lin = prior["residual"], prior["trial"], prior["J"], prior["lin"]; BUD.t0 = time.monotonic() - prior["elapsed_s"]; BUD.j_max = 26
    bad = check_hashes() + [p for p, h in C2_NEED.items() if sha(R / p) != h]
    if bad: raise Stop("输入漂移：" + ",".join(bad))
    scp = SCR / "c2gate/selfcheck.json"; sc = json.loads(scp.read_text()) if scp.is_file() else {}
    if not sc.get("ok"): raise Stop("C2 自检未通过或缺少落盘")
    out = exclusive(SCR / "c2"); s = load_all(); anc = np.load(SCR / "a/anchors.npz"); refs = {"P0": json.loads((SCR / "rev/c/P0_G.json").read_text()), "Pq": json.loads((SCR / "c/Pq_G.json").read_text())}
    prefs = {"P0": json.loads((SCR / "rev/c/P0.json").read_text()), "Pq": json.loads((SCR / "c/Pq.json").read_text())}; currents = {}
    for tag in ("P0", "Pq"):
        x, y, F = anc[f"{tag}_x"], anc[f"{tag}_y"], anc[f"{tag}_F"]; b = np.load(SCR / "b" / f"{tag}.npz"); Ju, C = b["Ju1"], b["Cu"]; u0 = to_u(x, y, s["I"])
        du_f, _, rel_f, err_f = solve_u(Ju, F, C, s); g = solve_G(Ju, F, C, u0, s); half = trial_phys(u0, g["du"], 0.5, F, Ju, s)
        if not half.get("feasible") or abs(float(half.get("alpha", -1)) - 0.5) > 0: raise Stop(tag + " G 半步不可复现")
        for k in ("projected", "gas", "solid", "energy", "merit", "phi"):
            ok, _ = close_scalar(half.get(k), refs[tag]["main"].get(k))
            if not ok: raise Stop(f"{tag} G 半步 {k} 偏离存档")
        for k in ("status", "nit", "cost", "optimality"):
            ok, _ = close_scalar(g.get(k), prefs[tag]["G_solve"].get(k))
            if not ok: raise Stop(f"{tag} 当前 G {k} 偏离存档")
        diag = diagnose(Ju, F, C, u0, s, du_f, g)
        dump(out / f"{tag}_current.json", {"tag": tag, "kind": "current", "F_rel": rel_f, "F_err": err_f, "half": {k: v for k, v in half.items() if k not in ("x", "y", "u", "F")},
                                           "diag": {k: v for k, v in diag.items() if k not in ("rows", "r", "g", "A_n")}, "budget": BUD.snap()})
        dump(out / f"{tag}_current_cols.json", diag["rows"])
        np.savez(out / f"{tag}_current.npz", Ju=Ju, F=F, C=C, u=u0, z=g["z"], mask=g["active_mask"], lb=g["lb"], du_f=np.array([] if du_f is None else du_f),
                 du_g=g["du"], unbounded_z=g["unbounded_z"], r=diag["r"], g=diag["g"], n=diag["A_n"])
        currents[tag] = {"u": half["u"], "F": half["F"]}
    dump(out / "current_done.json", {"ok": True, "budget": BUD.snap()}); succs = {}
    for tag, expect_J in (("Pq", 25), ("P0", 26)):
        u, F = currents[tag]["u"], currents[tag]["F"]; Fu, stu, rsu = eval_u(u, s)
        if stu != "ok": raise Stop(tag + " 后继基准不可评价：" + rsu)
        ok, d, bit = close_array(Fu, F)
        if not ok: raise Stop(tag + " 后继同表示残差不一致")
        Ju = mixed_Ju(u, Fu, s, 1.0)
        if BUD.J != expect_J: raise Stop(f"{tag} 后继建阵计数不是 {expect_J}")
        C = C_uni(u_to_x(u, s["tr"], s["I"]), y_from_u(u, s["I"]), s); du_f, _, rel_f, err_f = solve_u(Ju, Fu, C, s); g = solve_G(Ju, Fu, C, u, s); diag = diagnose(Ju, Fu, C, u, s, du_f, g)
        rec = {"tag": tag, "kind": "succ", "F_ok": bool(ok), "F_diff": d, "F_bit": bit, "F_rel": rel_f, "F_err": err_f,
               "diag": {k: v for k, v in diag.items() if k not in ("rows", "r", "g", "A_n")}, "budget": BUD.snap()}
        if tag == "P0": rec["vs_rev"] = {"alpha": refs["P0"]["succ"].get("alpha"), "G": refs["P0"]["succ"].get("G")}
        dump(out / f"{tag}_succ.json", rec); dump(out / f"{tag}_succ_cols.json", diag["rows"])
        np.savez(out / f"{tag}_succ.npz", Ju=Ju, F=Fu, C=C, u=u, z=g["z"], mask=g["active_mask"], lb=g["lb"], du_f=np.array([] if du_f is None else du_f),
                 du_g=g["du"], unbounded_z=g["unbounded_z"], r=diag["r"], g=diag["g"], n=diag["A_n"]); succs[tag] = rec
    dump(out / "final.json", {"prior": prior, "budget": BUD.snap(), "succ": {k: {"G_ok": v["diag"]["Gsol"]["ok"], "opt": v["diag"]["Gsol"]["optimality"], "alpha": v["diag"]["G"]["bound"]["alpha_max"]} for k, v in succs.items()}})
    print(json.dumps(jsonable({"ok": True, "budget": BUD.snap()}), ensure_ascii=False))
def main():
    signal.signal(signal.SIGALRM, on_alarm); signal.alarm(int(WALL_S) + 60)
    if len(sys.argv) > 1 and sys.argv[1] == "--revise":
        revise(); return
    if len(sys.argv) > 1 and sys.argv[1] == "--c2":
        c2(); return
    BUD.t0 = time.monotonic(); bad = check_hashes()
    if bad: raise Stop("输入漂移：" + ",".join(bad))
    sc = json.loads((SCR / "gate/selfcheck.json").read_text()) if (SCR / "gate/selfcheck.json").is_file() else {}
    if not sc.get("ok"): raise Stop("自检未通过或缺少落盘")
    s = load_all(); stages = {}; tA = time.monotonic(); anchors, gate = stage_a(s); stages["A"] = time.monotonic() - tA; tB = time.monotonic(); bsum = stage_b(s, anchors); stages["B"] = time.monotonic() - tB
    tC = time.monotonic(); paths = stage_c(s, anchors, bsum); stages["C"] = time.monotonic() - tC; decision = decide(paths, bsum)
    report = {"gate_ok": gate["ok"], "decision": decision, "budget": BUD.snap(), "stages_s": stages,
              "csv_next": sha(R / "reports/t50-newton-globalization/d3_next_dir.csv")}
    dump(SCR / "c/final.json", report); print(json.dumps(jsonable({"ok": True, "verdict": decision["verdict"], "budget": BUD.snap(), "stages_s": stages}), ensure_ascii=False))
if __name__ == "__main__":
    try:
        main()
    except Stop as exc:
        dest = SCR / "c2/fuse.json" if (len(sys.argv) > 1 and sys.argv[1] == "--c2") else SCR / "fuse.json"; dump(dest, {"fuse": True, "reason": str(exc), "budget": BUD.snap()}); print("FUSE", exc); raise SystemExit(2)
