# -*- coding: utf-8 -*-
"""T50 阶段 B/C：第四轮首步离线反事实与 C2 代表步反证。新增预计算 0。"""
from __future__ import annotations
import json, pickle, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.solver.gates import ResidualBlocks, inner_met
from hamel.solver.newton import Transform, _at, _column_scale, _grouped_jacobian, _newton_step, _row_weights, build_rule, build_transform
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import jacobian_layout, unknown_slots, unpack_state
from common import C2, C2_STEPS, SCR, T48, ZERO3, block_norms, close_array, close_scalar, dogleg, dump, phi_of, project_power, svd_report, weights, zero_sets

A, B, C, LIMIT_S, J_MAX = SCR / "a", SCR / "b", SCR / "c", 2700.0, 60
class StopBC(Exception): pass
BUD = {"trial": 0, "residual": 0, "J": 0, "lin": 0, "precalc": 0}

def clock(t0):
    if time.monotonic() - t0 > LIMIT_S: raise StopBC("阶段 B/C 墙钟到点")

def ev_of(frozen):
    def ev(x):
        BUD["residual"] += 1
        return evaluate_residual(x, frozen).values
    return ev

def eval_point(y, frozen, rule, transform, trial=True):
    if trial: BUD["trial"] += 1
    return _at(y, ev_of(frozen), rule.trial, transform, rule.explain)

def fill_rec(rec, y, point, values, F, J, W, blocks, transform):
    bn, b0 = block_norms(values, W, blocks), block_norms(F, W, blocks)
    p, predF = point - y, F + J @ (point - y)
    phi0, act, pred = phi_of(F, W), phi_of(F, W) - phi_of(values, W), phi_of(F, W) - phi_of(predF, W)
    rec.update(bn); rec.update(phi_act_drop=act, phi_pred_drop=pred, rho=None if pred <= max(1e-14 * phi0, 1e-300) else act / pred,
                               max_log_disp=float(np.max(np.abs(p))), descent=bool(bn["merit"] < b0["merit"]),
                               block_growth={k: bn[k] - b0[k] for k in ("gas", "solid", "energy")},
                               nl_block={k: float(np.linalg.norm((W * (values - predF))[np.asarray(getattr(blocks, k), int)])) for k in ("gas", "solid", "energy")},
                               worst_row=int(np.argmax(0.5 * ((W * values) ** 2 - (W * F) ** 2))),
                               max_phys_dx=float(np.max(np.abs(transform.to_x(point) - transform.to_x(y)))))
    return rec

def trial_alpha(y, delta, alpha, frozen, rule, transform, project, W, blocks, F, J):
    point, nproj, overshoot = project_power(y + alpha * delta, transform, project)
    values, status, reason = eval_point(point, frozen, rule, transform)
    rec = {"alpha": float(alpha), "status": status, "reason": reason, "projected": nproj, "overshoot": overshoot, "feasible": status == "ok"}
    if status == "ok": fill_rec(rec, y, point, values, F, J, W, blocks, transform)
    return rec, values, point

def next_feat(delta, y, scales, names):
    C = _column_scale(y, scales); i = int(np.argmax(np.abs(delta)))
    out = {"max_abs_dy": float(abs(delta[i])), "max_slot": names[i], "scaled_norm": float(np.linalg.norm(delta / C)), "trace": []}
    for name in ZERO3:
        if name not in names: continue
        j = names.index(name); yj, dy = float(y[j]), float(delta[j])
        out["trace"].append({"name": name, "y": yj, "dy": dy, "y_full": yj + dy,
                             "exp_underflow_if_full": bool(yj + dy < np.log(np.nextafter(0.0, 1.0)))})
    return out

def probe_J(y, F, frozen, rule, transform, scales, layout, blocks, names):
    if BUD["J"] >= J_MAX: raise StopBC("分组 J 超过 60 次")
    matrix, stats = _grouped_jacobian(y, F, ev_of(frozen), scales, rule.trial, layout, transform=transform)
    BUD["J"] += 1
    cols, rows = zero_sets(matrix)
    out = {"stats": stats, "zero_cols": [names[i] for i in cols], "zero_rows": [names[i] for i in rows], "finite": bool(np.isfinite(matrix).all())}
    try:
        BUD["lin"] += 1
        delta = _newton_step(matrix, F, y, scales, blocks); R = _row_weights(len(y), blocks)
        rel = float(np.linalg.norm(R * (matrix @ delta + F)) / max(np.linalg.norm(R * F), 1e-300))
        out.update(solvable=True, finite_dir=bool(np.isfinite(delta).all()), lin_rel=rel, lin_ok=rel <= 1e-8, next=next_feat(delta, y, scales, names))
    except np.linalg.LinAlgError as exc:
        out.update(solvable=False, error=str(exc), lin_ok=False)
    return matrix, out

def rule2_ok(rec, merit0):
    return bool(rec.get("feasible") and rec.get("descent") and all(g <= 0.1 * merit0 for g in rec["block_growth"].values()))

def scan_rules(y, delta, frozen, rule, transform, project, W, blocks, F, J):
    merit0 = block_norms(F, W, blocks)["merit"]; rows, first = [], {1: None, 2: None}
    for i in range(31):
        rec, _, _ = trial_alpha(y, delta, 2.0 ** (-i), frozen, rule, transform, project, W, blocks, F, J)
        rec["i"] = i; rows.append(rec)
        if first[1] is None and rec.get("feasible") and rec.get("descent"): first[1] = rec
        if first[2] is None and rule2_ok(rec, merit0): first[2] = rec
    return rows, first, merit0

def scan_cached(snap, meta, y, delta, transform, W, blocks, F, J):
    merit0 = block_norms(F, W, blocks)["merit"]; rows, first = [], {1: None, 2: None}
    trials, ok, Fres = meta.get("trials") or [], snap["trial_ok"], snap["trial_residuals"]
    for i, t in enumerate(trials):
        rec = {"i": t.get("i", i), "alpha": float(t.get("step", 2.0 ** (-i))), "status": t.get("status"), "reason": t.get("reason"),
               "projected": t.get("projected", 0), "overshoot": t.get("overshoot", 0.0), "feasible": bool(ok[i]), "cached": True}
        if ok[i]:
            point = y + rec["alpha"] * delta
            fill_rec(rec, y, point, Fres[i], F, J, W, blocks, transform)
        rows.append(rec)
        if first[1] is None and rec.get("feasible") and rec.get("descent"): first[1] = rec
        if first[2] is None and rule2_ok(rec, merit0): first[2] = rec
    return rows, first, merit0

def dogleg_rule(y, F, J, scales, W, frozen, rule, transform, project, blocks):
    C = _column_scale(y, scales); merit0 = block_norms(F, W, blocks)["merit"]; picks, chosen = [], None
    try:
        BUD["lin"] += 1
        zN = float(np.linalg.norm(_newton_step(J, F, y, scales, blocks) / C))
    except np.linalg.LinAlgError:
        return {"chosen": None, "reason": "entry_singular", "trials": picks}
    for frac, lab in ((0.5, "1/2"), (0.125, "1/8"), (1.0 / 32.0, "1/32")):
        BUD["lin"] += 1
        step, kind, nN = dogleg(J, F, y, scales, W, frac * zN)
        rec = {"radius": lab, "kind": kind, "nN": nN}
        if step is None: rec["status"] = "degenerate"; picks.append(rec); continue
        point, nproj, ov = project_power(y + step, transform, project)
        values, status, reason = eval_point(point, frozen, rule, transform)
        rec.update(status=status, reason=reason, projected=nproj, overshoot=ov)
        if status == "ok":
            bn = block_norms(values, W, blocks); rec.update(bn)
            rec.update(descent=bn["merit"] < merit0, phi_drop=phi_of(F, W) - phi_of(values, W), y=point, F=values)
            if chosen is None and rec["descent"]: chosen = rec
        picks.append({k: v for k, v in rec.items() if k not in ("y", "F")})
        if chosen is not None: break
    return {"chosen": None if chosen is None else {k: v for k, v in chosen.items() if k not in ("y", "F")},
            "y": None if chosen is None else chosen.get("y"), "F": None if chosen is None else chosen.get("F"), "trials": picks, "nN": zN}

def load_r4():
    z = np.load(A / "r4_step.npz", allow_pickle=True)
    blocks = json.loads((A / "r4_blocks.json").read_text()); trd = json.loads((A / "r4_transform.json").read_text())
    names = pickle.loads((A / "r4_names.pkl").read_bytes())["names"]
    frozen = pickle.loads((A / "frozen_08.pkl").read_bytes())
    tr = Transform(np.array(trd["log"], int), np.array(trd["power"], int), np.array(trd["order"], float), np.array(trd["power_scale"], float))
    blk = ResidualBlocks(np.array(blocks["gas"], int), np.array(blocks["solid"], int), np.array(blocks["energy"], int),
                         blocks["n_dot_ref"], blocks["m_dot_ref"], blocks["q_dot_ref"])
    return z, frozen, tr, blk, names

def stock_tot(st):
    return {"bed_char": float(np.sum(st.bed_char_kg)), "free_char": float(np.sum(st.freeboard_char_free_kg)),
            "hover_char": float(np.sum(st.freeboard_char_hover_kg)), "free_ash": float(np.sum(st.freeboard_ash_free_kg)),
            "hover_ash": float(np.sum(st.freeboard_ash_hover_kg))}

def b1(frozen3, frozen4, names3, names4, F3, F4, W4, blocks4, x3, x4):
    set3, set4 = set(names3), set(names4)
    common, added, removed = [n for n in names4 if n in set3], [n for n in names4 if n not in set3], [n for n in names3 if n not in set4]
    i3, i4 = {n: i for i, n in enumerate(names3)}, {n: i for i, n in enumerate(names4)}
    dF = np.array([F4[i4[n]] - F3[i3[n]] for n in common]) if common else np.array([])
    contrib = {}
    for blk in ("gas", "solid", "energy"):
        idx = [i4[n] for n in common if i4[n] in set(np.asarray(getattr(blocks4, blk), int).tolist())]
        if not idx: contrib[blk] = None; continue
        a = np.array([F3[i3[names4[i]]] for i in idx]); b, w = F4[idx], W4[idx]
        contrib[blk] = float(np.sum((w * b) ** 2) - np.sum((w * a) ** 2))
    s3, s08, s4 = unpack_state(x3, frozen3), pickle.loads((A / "state_08.pkl").read_bytes()), unpack_state(x4, frozen4)
    drop = []
    for n in removed:
        drop.append({"name": n, "x3": float(x3[i3[n]]), "state_08": None, "x4_unpacked": 0.0})
    # 退出槽在第四轮布局上不再是未知量；state_08 仍保留第三轮末悬停存量
    hover_cells = []
    for i in range(frozen3.n_freeboard):
        for k in range(frozen3.n_class):
            if bool(frozen3.hover[i, k]) and not bool(frozen4.hover[i, k]):
                hover_cells.append({"balance": i, "class": k + 1,
                                    "char_x3": float(s3.freeboard_char_hover_kg[i, k]), "char_state08": float(s08.freeboard_char_hover_kg[i, k]),
                                    "char_x4": float(s4.freeboard_char_hover_kg[i, k]),
                                    "ash_x3": float(s3.freeboard_ash_hover_kg[i, k]), "ash_state08": float(s08.freeboard_ash_hover_kg[i, k]),
                                    "ash_x4": float(s4.freeboard_ash_hover_kg[i, k])})
    t3, t08, t4 = stock_tot(s3), stock_tot(s08), stock_tot(s4)
    d_char, d_ash = t3["hover_char"] - t4["hover_char"], t3["hover_ash"] - t4["hover_ash"]
    remap = {"ok": False, "note": "第四轮布局打包会共同裁掉退出槽，不能单独证明存量保留"}
    try:
        from hamel.solver.vector import pack_state
        x_re = pack_state(s3, frozen4)
        tr = build_transform(unknown_slots(frozen4), x_re, blocks4.n_dot_ref)
        rule = build_rule(unknown_slots(frozen4), frozen4, tr, tau=SolverConfig().stock_roundoff_relative * float(frozen4.geometric_mass_kg.sum()),
                          tau_n=SolverConfig().stock_roundoff_relative * blocks4.n_dot_ref)
        vals, status, reason = eval_point(tr.from_x(x_re), frozen4, rule, tr, trial=False)
        remap.update(names_match=[s.name for s in unknown_slots(frozen4)] == names4, status=status, reason=reason,
                     x_vs_entry_max=float(np.max(np.abs(x_re - x4))) if x_re.shape == np.asarray(x4).shape else None)
        if status == "ok":
            remap.update(ok=True, merit=block_norms(vals, W4, blocks4), vs_entry_max_dF=float(np.max(np.abs(vals - F4))))
    except Exception as exc:
        remap["error"] = f"{type(exc).__name__}: {exc}"
    fd = {}
    for k in ("k_auf_per_s", "m_dot_ab_kg_s", "k_bd_per_s", "feed_to_suspension", "drain_ash_kg_s"):
        a, b = np.asarray(getattr(frozen3, k), float), np.asarray(getattr(frozen4, k), float)
        fd[k] = float(np.max(np.abs(b - a))) if a.shape == b.shape else "shape"
    return {"n3": len(names3), "n4": len(names4), "n_common": len(common), "added": added, "removed": removed,
            "common_max_abs_dF": None if dF.size == 0 else float(np.max(np.abs(dF))), "entry": block_norms(F4, W4, blocks4),
            "max_row_entry": names4[int(np.argmax(np.abs(W4 * F4)))], "block_sq_delta_common": contrib, "repack": remap, "frozen_delta": fd,
            "states": {"x3": t3, "state_08": t08, "x4": t4}, "removed_slots": drop, "hover_mask_off": hover_cells,
            "hover_char_drop_kg": d_char, "hover_char_drop_g": d_char * 1000.0, "hover_char_drop_pct": 100.0 * d_char / t3["hover_char"],
            "hover_ash_drop_kg": d_ash, "hover_ash_drop_mg": d_ash * 1e6, "hover_ash_drop_pct": 100.0 * d_ash / t3["hover_ash"],
            "bed_free_unchanged": all(abs(t3[k] - t4[k]) == 0.0 for k in ("bed_char", "free_char", "free_ash")),
            "state08_keeps_hover": bool(np.array_equal(s08.freeboard_char_hover_kg, s3.freeboard_char_hover_kg) and np.array_equal(s08.freeboard_ash_hover_kg, s3.freeboard_ash_hover_kg)),
            "nonzero_drop_confirmed": bool(d_char > 0.0 or d_ash > 0.0),
            "conservation_or_newton_cause_unproven": True}

def c2_setup():
    man = json.loads((C2 / "manifest.json").read_text()); frozen = pickle.loads((T48 / "frozen.pkl").read_bytes())
    blocks = ResidualBlocks(np.array(man["blocks"]["gas"], int), np.array(man["blocks"]["solid"], int), np.array(man["blocks"]["energy"], int), *man["refs"])
    tr = Transform(np.array(man["transform"]["log"], int), np.array(man["transform"]["power"], int), np.array(man["transform"]["order"], float), np.array(man["transform"]["power_scale"], float))
    slots = unknown_slots(frozen); cfg = SolverConfig()
    rule = build_rule(slots, frozen, tr, tau=cfg.stock_roundoff_relative * float(frozen.geometric_mass_kg.sum()), tau_n=cfg.stock_roundoff_relative * man["refs"][0])
    return dict(frozen=frozen, names=man["names"], blocks=blocks, tr=tr, rule=rule, W=weights(len(man["names"]), blocks), layout=jacobian_layout(slots, frozen))

def run():
    t0 = time.monotonic(); B.mkdir(parents=True, exist_ok=True); C.mkdir(parents=True, exist_ok=True)
    z, frozen4, tr4, blk4, names4 = load_r4(); W4 = weights(len(names4), blk4)
    slots4 = unknown_slots(frozen4); cfg = SolverConfig(); m_tot = float(frozen4.geometric_mass_kg.sum())
    rule4 = build_rule(slots4, frozen4, tr4, tau=cfg.stock_roundoff_relative * m_tot, tau_n=cfg.stock_roundoff_relative * blk4.n_dot_ref)
    layout4 = jacobian_layout(slots4, frozen4)
    y0, F0, J1, delta1, scales4 = z["y0"], z["F0"], z["J1"], z["delta1"], z["scales"]
    r3 = np.load(A / "round_3_end.npz", allow_pickle=True); names3 = [str(x) for x in r3["names"]]
    frozen3 = pickle.loads((A / "frozen_07.pkl").read_bytes())
    x4 = z["x0"] if "x0" in z.files else tr4.to_x(y0)
    dump(B / "b1.json", b1(frozen3, frozen4, names3, names4, r3["F"], F0, W4, blk4, r3["x"], x4))
    rec1, F1, y1 = trial_alpha(y0, delta1, 1.0, frozen4, rule4, tr4, True, W4, blk4, F0, J1)
    align = {"alpha1": rec1}
    if F1 is not None and "F_after" in z.files:
        ok, mx, bit = close_array(F1, z["F_after"]); align.update(F_ok=ok, F_max=mx, F_bit=bit)
    dump(B / "align.json", align)
    if not align.get("F_ok"): raise StopBC("D3 α=1 离线重放未对齐")
    rows, first, merit0 = scan_rules(y0, delta1, frozen4, rule4, tr4, True, W4, blk4, F0, J1)
    y2 = z["y_proj"] if "y_proj" in z.files else y1
    F2 = z["F2"] if "F2" in z.files else z["F_after"]; J2 = z["J2"] if "J2" in z.files else None
    zrep = []
    for name in ZERO3:
        j = names4.index(name); h = np.sqrt(np.finfo(float).eps) * max(abs(float(y2[j])), float(scales4[j]))
        trial = y2.copy(); trial[j] += h; vals, status, reason = eval_point(trial, frozen4, rule4, tr4)
        rec = {"name": name, "y": float(y2[j]), "x": float(tr4.to_x(y2)[j]), "h": float(h), "status": status,
               "J2_col_zero": bool(J2 is not None and np.all(J2[:, j] == 0.0))}
        if status == "ok":
            dF = vals - F2; rec.update(n_changed=int(np.count_nonzero(dF)), max_abs_dF=float(np.max(np.abs(dF))),
                                       underflow_x=bool(tr4.to_x(trial)[j] == 0.0 and tr4.to_x(y2)[j] > 0.0))
        zrep.append(rec)
    dump(B / "zero_cols.json", zrep)
    descent, probes, solvable = [r for r in rows if r.get("feasible") and r.get("descent")], [], []
    for r in descent:
        clock(t0)
        point, _, _ = project_power(y0 + r["alpha"] * delta1, tr4, True)
        vals, status, _ = eval_point(point, frozen4, rule4, tr4)
        if status != "ok": probes.append({"alpha": r["alpha"], "status": status}); continue
        matrix, info = probe_J(point, vals, frozen4, rule4, tr4, scales4, layout4, blk4, names4)
        info["alpha"] = r["alpha"]; info["merit"] = r["merit"]; probes.append(info)
        if info.get("solvable") and info.get("lin_ok") and info.get("finite_dir") and not info.get("zero_cols") and not info.get("zero_rows"):
            solvable.append({"alpha": r["alpha"], "merit": r["merit"], "y": point, "F": vals, "J": matrix, "next": info.get("next")})
        if len(solvable) >= 2: break
    if first[2] is not None and first[2]["alpha"] not in [p.get("alpha") for p in probes]:
        pt, _, _ = project_power(y0 + first[2]["alpha"] * delta1, tr4, True)
        vals, status, _ = eval_point(pt, frozen4, rule4, tr4)
        if status == "ok":
            _, info = probe_J(pt, vals, frozen4, rule4, tr4, scales4, layout4, blk4, names4)
            info["alpha"] = first[2]["alpha"]; info["merit"] = first[2]["merit"]; probes.append(info)
    dump(B / "scan.json", {"rows": rows, "first": first, "probes": probes, "n_solvable": len(solvable),
                           "untested_descent": [r["alpha"] for r in descent if r["alpha"] not in [p.get("alpha") for p in probes]],
                           "next_dir": {str(s["alpha"]): s.get("next") for s in solvable}})
    svd = {"entry": svd_report(J1, _row_weights(len(y0), blk4), _column_scale(y0, scales4))}
    if J2 is not None: svd["full"] = svd_report(J2, _row_weights(len(y2), blk4), _column_scale(y2, scales4))
    if solvable:
        ys = solvable[0]["y"]; svd["max_solvable"] = svd_report(solvable[0]["J"], _row_weights(len(ys), blk4), _column_scale(ys, scales4))
        svd["max_solvable_alpha"] = solvable[0]["alpha"]
    dump(B / "svd.json", svd)
    d3_r3 = dogleg_rule(y0, F0, J1, scales4, W4, frozen4, rule4, tr4, True, blk4)
    if d3_r3.get("y") is not None:
        _, info = probe_J(d3_r3["y"], d3_r3["F"], frozen4, rule4, tr4, scales4, layout4, blk4, names4)
        d3_r3["solvability"] = info
    dump(B / "d3_rule3.json", {k: v for k, v in d3_r3.items() if k not in ("y", "F")})
    r2sol = None if first[2] is None else next((p for p in probes if p.get("alpha") == first[2]["alpha"]), None)
    s = c2_setup(); journal = json.loads((C2 / "journal.json").read_text()); crows = []
    for n in C2_STEPS:
        clock(t0)
        snap = np.load(C2 / f"snap_{n:03d}.npz", allow_pickle=True); meta = json.loads(str(snap["meta"]))
        y, F, J, delta, scales_eq = snap["y"], snap["F"], snap["J"], snap["delta"], np.asarray(snap["col_scale"], float)
        jacc = next((t for t in journal["iterations"][n - 1].get("trials") or [] if t.get("accepted")), None)
        base_ok, base_d = close_scalar(meta.get("merit_before"), journal["iterations"][n - 1].get("merit"))
        acc_ok = meta.get("accepted_i") == (None if jacc is None else jacc.get("i"))
        if "trial_residuals" in snap.files and meta.get("trials"):
            rows_c, first_c, _ = scan_cached(snap, meta, y, delta, s["tr"], s["W"], s["blocks"], F, J); cache_used = True
        else:
            rows_c, first_c, _ = scan_rules(y, delta, s["frozen"], s["rule"], s["tr"], False, s["W"], s["blocks"], F, J); cache_used = False
        r3c = dogleg_rule(y, F, J, scales_eq, s["W"], s["frozen"], s["rule"], s["tr"], False, s["blocks"])
        def solv_at(yy, FF, snap=snap, n=n):
            if n < 246 and np.allclose(yy, snap["y_after"]): return {"cited_next_success": True, "solvable": True}
            if n == 246: return {"terminal_gate": True, "solvable": True}
            _, info = probe_J(yy, FF, s["frozen"], s["rule"], s["tr"], scales_eq, s["layout"], s["blocks"], s["names"])
            return info
        sel = {}
        for key, src in (("rule1", first_c[1]), ("rule2", first_c[2])):
            if src is None: continue
            pt = y + src["alpha"] * delta
            vals = None
            if src.get("cached") and src.get("feasible"):
                vals = snap["trial_residuals"][src["i"]]; stt = "ok"
            else:
                vals, stt, _ = eval_point(pt, s["frozen"], s["rule"], s["tr"])
            sel[key] = {"alpha": src["alpha"], "i": src.get("i"), "merit": src["merit"], "phi_drop": src["phi_act_drop"], "rho": src.get("rho"),
                        "block_growth": src.get("block_growth"), "sol": None if stt != "ok" else solv_at(pt, vals), "y": pt, "F": vals}
        if r3c.get("y") is not None:
            sel["rule3"] = {"kind": (r3c.get("chosen") or {}).get("kind"), "merit": (r3c.get("chosen") or {}).get("merit"),
                            "phi_drop": (r3c.get("chosen") or {}).get("phi_drop"), "sol": solv_at(r3c["y"], r3c["F"])}
        term = None
        if n == 246:
            src = first_c[2] or first_c[1]
            pt = y + src["alpha"] * delta; x_sel = s["tr"].to_x(pt)
            Fres = ev_of(s["frozen"])(x_sel); BUD["trial"] += 1
            term = {"source": "rule2_selected" if first_c[2] is not None else "rule1_selected",
                    "inner_met": bool(inner_met(Fres, s["blocks"], SolverConfig().residual_tolerance)),
                    "merit": float(np.linalg.norm(s["W"] * Fres)), "final_ok": bool(s["rule"].final(x_sel).get("ok")),
                    "matches_hist_x_after": bool(np.allclose(x_sel, snap["x_after"]))}
        crows.append({"step": n, "base_merit_ok": base_ok, "base_merit_diff": base_d, "accepted_i_ok": acc_ok,
                      "accepted_i": meta.get("accepted_i"), "cache_used": cache_used,
                      "rule1": None if sel.get("rule1") is None else {k: v for k, v in sel["rule1"].items() if k not in ("y", "F")},
                      "rule2": None if sel.get("rule2") is None else {k: v for k, v in sel["rule2"].items() if k not in ("y", "F")},
                      "rule3": sel.get("rule3"), "rule3_trials": r3c.get("trials"), "terminal": term})
    dump(C / "c2_table.json", crows)
    if not all(r["base_merit_ok"] and r["accepted_i_ok"] for r in crows): raise StopBC("C2 代表步基准未对齐")
    d3_has = len(solvable) >= 1
    r2_rejects = bool(rows) and not rule2_ok(rows[0], merit0)
    r2_picks = bool(r2sol and r2sol.get("solvable") and r2sol.get("lin_ok") and r2sol.get("finite_dir") and not r2sol.get("zero_cols") and not r2sol.get("zero_rows"))
    r3_picks = bool((d3_r3.get("solvability") or {}).get("solvable") and (d3_r3.get("chosen") or {}).get("descent"))
    verdict, reasons = "不推进", []
    if not d3_has:
        reasons.append("原方向扫描范围内无可解下降步")
    else:
        def r2_row_ok(r):
            if not r.get("rule2"): return False
            if r["step"] == 246:
                t = r.get("terminal") or {}
                return bool(t.get("inner_met") and t.get("final_ok"))
            return bool((r["rule2"].get("sol") or {}).get("solvable"))
        c2_r2_ok = all(r2_row_ok(r) for r in crows)
        def bt_ok(step):
            row = next(x for x in crows if x["step"] == step)
            if not row.get("rule2"): return False
            return int(round(-np.log2(row["rule2"]["alpha"]))) <= int(row["accepted_i"]) + 1
        term246 = next(x for x in crows if x["step"] == 246).get("terminal") or {}
        if r2_rejects and r2_picks and c2_r2_ok and bt_ok(186) and bt_ok(240) and term246.get("inner_met") and term246.get("final_ok"):
            verdict = "方向保留"
        else:
            n_double, plat_detail = 0, []
            for st in (60, 100, 200, 225):
                row = next(x for x in crows if x["step"] == st)
                o = None if not row.get("rule1") else row["rule1"].get("phi_drop")
                c = None if not row.get("rule3") else row["rule3"].get("phi_drop")
                ok = o is not None and c is not None and o > 0 and c >= 2.0 * o
                n_double += int(ok); plat_detail.append({"step": st, "orig": o, "rule3": c, "double": ok})
            others = [x for x in crows if x["step"] not in (60, 100, 200, 225, 246)]
            others_ok = all(x.get("rule3") and (x["rule3"].get("sol") or {}).get("solvable") and (x["rule3"].get("phi_drop") or 0) > 0 for x in others)
            if r3_picks and n_double >= 3 and others_ok:
                verdict = "方向调整"; reasons.append({"platform": plat_detail, "n_double": n_double})
            else:
                reasons.append({"d3_solvable": d3_has, "r2_rejects_full": r2_rejects, "r2_picks_solvable": r2_picks, "c2_r2_ok": c2_r2_ok,
                                "r3_picks": r3_picks, "n_double": n_double, "others_ok": others_ok, "term246": term246})
    elapsed = time.monotonic() - t0
    summary = {"elapsed_s": elapsed, "budget": BUD, "verdict": verdict, "reasons": reasons, "n_solvable_found": len(solvable),
               "d3_rule1": None if first[1] is None else {"alpha": first[1]["alpha"], "merit": first[1]["merit"], "rho": first[1].get("rho")},
               "d3_rule2": None if first[2] is None else {"alpha": first[2]["alpha"], "merit": first[2]["merit"], "rho": first[2].get("rho")},
               "d3_rule2_sol": r2sol, "d3_rule3": {k: v for k, v in d3_r3.items() if k not in ("y", "F")}, "align": align, "precalc": 0,
               "c2_cache": "代表步规则 1/2 复用 C2 快照 trial_residuals；规则 3 与终态门重新评价",
               "next_dir": {str(s["alpha"]): s.get("next") for s in solvable}}
    dump(B / "summary.json", summary); dump(C / "summary.json", summary)
    print(json.dumps({"verdict": verdict, "elapsed_s": elapsed, "budget": BUD, "n_solvable": len(solvable)}, ensure_ascii=False, default=str))
    return 0

if __name__ == "__main__":
    try: raise SystemExit(run())
    except StopBC as exc:
        dump(SCR / "b/stop.json", {"stop": str(exc)}); raise SystemExit(2)
