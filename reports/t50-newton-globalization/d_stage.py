# -*- coding: utf-8 -*-
"""T50 阶段 D：第四轮冻结量下的规则 2 多步回放与活动槽切换只读审计。预计算 0。"""
from __future__ import annotations
import json, os, pickle, signal, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.solver.gates import ResidualBlocks, inner_met
from hamel.solver.newton import Transform, _at, _column_scale, _grouped_jacobian, _newton_step, _row_weights, build_rule
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import jacobian_layout, pack_state, unknown_slots, unpack_state
from common import SCR, ZERO3, block_norms, close_scalar, dump, project_power, sha, weights

A, D, LIMIT_S, J_MAX = SCR / "a", SCR / "d", 2700.0, 220
BUD = {"J": 0, "residual": 0, "lin": 0, "trial": 0, "precalc": 0}
class StopD(Exception): pass

def clock(t0):
    if time.monotonic() - t0 > LIMIT_S: raise StopD("阶段 D 墙钟到点")

def ev_of(frozen):
    def ev(x):
        BUD["residual"] += 1
        return evaluate_residual(x, frozen).values
    return ev

def setup():
    frozen = pickle.loads((A / "frozen_08.pkl").read_bytes())
    z = np.load(A / "r4_step.npz", allow_pickle=True)
    trd = json.loads((A / "r4_transform.json").read_text()); blk = json.loads((A / "r4_blocks.json").read_text())
    names = pickle.loads((A / "r4_names.pkl").read_bytes())["names"]
    tr = Transform(np.array(trd["log"], int), np.array(trd["power"], int), np.array(trd["order"], float), np.array(trd["power_scale"], float))
    blocks = ResidualBlocks(np.array(blk["gas"], int), np.array(blk["solid"], int), np.array(blk["energy"], int), blk["n_dot_ref"], blk["m_dot_ref"], blk["q_dot_ref"])
    cfg = SolverConfig(); slots = unknown_slots(frozen)
    rule = build_rule(slots, frozen, tr, tau=cfg.stock_roundoff_relative * float(frozen.geometric_mass_kg.sum()), tau_n=cfg.stock_roundoff_relative * blocks.n_dot_ref)
    return dict(frozen=frozen, y=np.array(z["y0"], float), F=np.array(z["F0"], float), scales=np.array(z["scales"], float),
                tr=tr, blocks=blocks, names=names, rule=rule, W=weights(len(names), blocks), layout=jacobian_layout(slots, frozen), cfg=cfg)

def dxdy(x, y, tr):
    d = np.ones_like(x); d[tr.log] = x[tr.log]
    for k, n in zip(tr.power, tr.order):
        d[k] = 0.0 if y[k] == 0.0 else (1.0 / n) * (abs(y[k]) ** (1.0 / n - 1.0))
    return d

def slot_pack(names, y, delta, J, x, tr, idx):
    out = []
    for i in idx:
        out.append({"name": names[i], "y": float(y[i]), "dy": float(delta[i]), "x": float(x[i]),
                    "dx_lin": float(dxdy(x, y, tr)[i] * delta[i]), "J_col": float(np.linalg.norm(J[:, i])),
                    "identifiable": bool(np.linalg.norm(J[:, i]) > 0.0)})
    return out

def damp_rule2(y, delta, F, merit0, frozen, rule, tr, W, blocks, log_cap):
    first_reject, trials = None, 0
    b0 = block_norms(F, W, blocks)
    for i in range(31):
        trials += 1; BUD["trial"] += 1
        point, nproj, ov = project_power(y + delta / (2.0 ** i), tr, True)
        vals, status, reason = _at(point, ev_of(frozen), rule.trial, tr, rule.explain)
        if status != "ok":
            first_reject = first_reject or ("feasible_or_project", reason); continue
        bn = block_norms(vals, W, blocks)
        if not (bn["merit"] < merit0):
            first_reject = first_reject or ("merit_not_down", ""); continue
        if any(bn[k] - b0[k] > 0.1 * merit0 for k in ("gas", "solid", "energy")):
            first_reject = first_reject or ("rule2_block", ""); continue
        if log_cap is not None and tr.log.size and float(np.max(np.abs(point[tr.log] - y[tr.log]))) > log_cap:
            first_reject = first_reject or ("log_cap", ""); continue
        return point, vals, bn, {"i": i, "alpha": 2.0 ** (-i), "projected": nproj, "overshoot": ov, "trials": trials, "first_reject": first_reject}
    return None, None, None, {"trials": trials, "first_reject": first_reject}

def newton_step_at(y, F, frozen, rule, tr, scales, layout, blocks):
    if BUD["J"] >= J_MAX: raise StopD("分组 J 超过 220 次")
    J, stats = _grouped_jacobian(y, F, ev_of(frozen), scales, rule.trial, layout, transform=tr)
    BUD["J"] += 1
    cols = np.flatnonzero(np.all(J == 0.0, axis=0))
    try:
        BUD["lin"] += 1
        delta = _newton_step(J, F, y, scales, blocks)
        R = _row_weights(len(y), blocks)
        rel = float(np.linalg.norm(R * (J @ delta + F)) / max(np.linalg.norm(R * F), 1e-300))
        return J, delta, cols, rel, stats, None
    except np.linalg.LinAlgError as exc:
        return J, None, cols, None, stats, str(exc)

def record_step(it, y, F, J, delta, cols, rel, acc, names, tr, scales, W, blocks, y_acc):
    C = _column_scale(y, scales); x = tr.to_x(y)
    gmax = int(np.argmax(np.abs(delta))); log_idx = tr.log if tr.log.size else np.array([gmax])
    lmax = int(log_idx[np.argmax(np.abs(delta[log_idx]))])
    watch = [names.index(n) for n in ZERO3 if n in names] + [gmax, lmax]
    rec = {"iteration": it, "merit": block_norms(F, W, blocks)["merit"], "blocks": block_norms(F, W, blocks),
           "alpha": None if acc is None else acc.get("alpha"), "trials": None if acc is None else acc.get("trials"),
           "first_reject": None if acc is None else acc.get("first_reject"), "projected": None if acc is None else acc.get("projected"),
           "zero_cols": [names[i] for i in cols], "lin_rel": rel, "scaled_norm": float(np.linalg.norm(delta / C)),
           "max_dy": {"slot": names[gmax], "value": float(delta[gmax])},
           "max_dy_log": {"slot": names[lmax], "value": float(delta[lmax])},
           "watch": slot_pack(names, y, delta, J, x, tr, list(dict.fromkeys(watch)))}
    if y_acc is not None:
        rec["accepted_dx"] = (tr.to_x(y_acc) - x).tolist()
        rec["watch_dx_act"] = [{"name": names[i], "dx": float(tr.to_x(y_acc)[i] - x[i])} for i in dict.fromkeys(watch)]
    return rec

def check_gate(s, scan, y1, F1, J2=None, delta2=None):
    row = next(r for r in scan["rows"] if r.get("alpha") == 0.25)
    ref = scan["next_dir"]["0.25"]
    bn = block_norms(F1, s["W"], s["blocks"])
    checks = []
    def add(name, a, b):
        ok, d = close_scalar(a, b); checks.append({"name": name, "got": float(a) if a is not None else a, "ref": float(b) if b is not None else b, "ok": bool(ok), "diff": d})
    add("merit", bn["merit"], row["merit"]); add("gas", bn["gas"], row["gas"]); add("solid", bn["solid"], row["solid"]); add("energy", bn["energy"], row["energy"])
    if J2 is None or delta2 is None:
        J2, delta2, cols, rel, stats, err = newton_step_at(y1, F1, s["frozen"], s["rule"], s["tr"], s["scales"], s["layout"], s["blocks"])
        if err: return {"ok": False, "error": err, "checks": checks}
    add("next_max_abs_dy", float(np.max(np.abs(delta2))), ref["max_abs_dy"])
    add("next_scaled_norm", float(np.linalg.norm(delta2 / _column_scale(y1, s["scales"]))), ref["scaled_norm"])
    for t in ref["trace"]:
        j = s["names"].index(t["name"]); add(t["name"] + ".y", float(y1[j]), t["y"]); add(t["name"] + ".dy", float(delta2[j]), t["dy"])
    return {"ok": all(c["ok"] for c in checks), "checks": checks, "J": J2, "delta": delta2, "y": y1, "F": F1}

def run_traj(tag, start, nu_max, log_cap, t0, s, journal_from=1, scan=None):
    y, F = np.array(start["y"], float), np.array(start["F"], float)
    frozen, rule, tr, scales, layout, blocks, names, W, cfg = s["frozen"], s["rule"], s["tr"], s["scales"], s["layout"], s["blocks"], s["names"], s["W"], s["cfg"]
    journal, status, reason = [], "NOT_CONVERGED", ""
    if inner_met(F, blocks, cfg.residual_tolerance) and rule.final(tr.to_x(y)).get("ok"):
        return {"status": "CONVERGED", "reason": "", "iterations": 0, "journal": journal, "y": y, "F": F}
    for it in range(journal_from, journal_from + nu_max):
        clock(t0)
        J, delta, cols, rel, stats, err = newton_step_at(y, F, frozen, rule, tr, scales, layout, blocks)
        if err:
            journal.append({"iteration": it, "error": err, "zero_cols": [names[i] for i in cols]})
            return {"status": "NOT_CONVERGED", "reason": err, "iterations": it, "journal": journal, "y": y, "F": F, "J": J, "fail": "singular"}
        merit0 = block_norms(F, W, blocks)["merit"]
        point, vals, bn, acc = damp_rule2(y, delta, F, merit0, frozen, rule, tr, W, blocks, log_cap)
        rec = record_step(it, y, F, J, delta, cols, rel, acc, names, tr, scales, W, blocks, point)
        journal.append(rec)
        if point is None:
            return {"status": "DAMPING_FAILED", "reason": "没有使规则 2 接受的可行下降步", "iterations": it, "journal": journal, "y": y, "F": F, "J": J, "fail": "damping"}
        y, F = point, vals
        if it == 1 and tag == "d1a":
            # 第 1 步接受点 y1/x1/F1；接受点上的下一步 J2/delta2。门禁在进入第 2 步阻尼之前。
            J2, delta2, cols2, rel2, stats2, err2 = newton_step_at(y, F, frozen, rule, tr, scales, layout, blocks)
            np.savez(D / "d1a/step1_branch.npz", y1=y, x1=tr.to_x(y), F1=F, J2=J2, delta2=np.array([] if delta2 is None else delta2),
                     y=y, x=tr.to_x(y), F=F, J=J2, delta=np.array([] if delta2 is None else delta2), scales=scales)
            if err2: raise StopD("第 1 步接受点下一步线性求解失败: " + err2)
            gate = check_gate(s, scan, y, F, J2, delta2)
            dump(D / "d1a/gate.json", {k: v for k, v in gate.items() if k not in ("J", "delta", "y", "F")})
            if not gate.get("ok"): raise StopD("第 1 步硬复现门失败")
        if inner_met(F, blocks, cfg.residual_tolerance):
            fin = rule.final(tr.to_x(y))
            if fin.get("ok"):
                return {"status": "CONVERGED", "reason": "", "iterations": it, "journal": journal, "y": y, "F": F, "final": fin}
            return {"status": "FINAL_CHECK_FAILED", "reason": fin.get("message", ""), "iterations": it, "journal": journal, "y": y, "F": F, "fail": "final"}
    tail = [{"iteration": r["iteration"], "merit": r.get("merit"), "alpha": r.get("alpha")} for r in journal[-20:]]
    return {"status": "NOT_CONVERGED", "reason": "内层超过 nu_max", "iterations": journal_from + nu_max - 1, "journal": journal, "y": y, "F": F, "fail": "numax", "tail": tail}

def stock_tot(st, frozen):
    inert = frozen.geometric_mass_kg - st.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    fb_ash = float(np.sum(st.freeboard_ash_free_kg) + np.sum(st.freeboard_ash_hover_kg))
    return {"bed_char": float(np.sum(st.bed_char_kg)), "free_char": float(np.sum(st.freeboard_char_free_kg)),
            "hover_char": float(np.sum(st.freeboard_char_hover_kg)), "free_ash": float(np.sum(st.freeboard_ash_free_kg)),
            "hover_ash": float(np.sum(st.freeboard_ash_hover_kg)), "bed_inert": float(np.sum(inert)),
            "freeboard_ash_all": fb_ash,
            "char_all": float(np.sum(st.bed_char_kg) + np.sum(st.freeboard_char_free_kg) + np.sum(st.freeboard_char_hover_kg)),
            "ash_all": float(np.sum(inert)) + fb_ash}

def _coeff(arr, i, k):
    return None if arr is None else float(np.asarray(arr)[i, k])

def run_d2():
    missing = []
    ends = {r: np.load(A / f"round_{r}_end.npz", allow_pickle=True) for r in (1, 2, 3)}
    z4 = np.load(A / "r4_step.npz", allow_pickle=True)
    frozen = {i: pickle.loads((A / f"frozen_{i:02d}.pkl").read_bytes()) for i in range(1, 9)}
    fmap = {1: frozen[5], 2: frozen[6], 3: frozen[7], 4: frozen[8]}
    returned = {1: pickle.loads((A / "state_06.pkl").read_bytes()), 2: pickle.loads((A / "state_07.pkl").read_bytes()),
                3: pickle.loads((A / "state_08.pkl").read_bytes())}
    ident = []
    for r, st_i in ((1, 6), (2, 7), (3, 8)):
        x_old = pack_state(returned[r], fmap[r])
        ok = bool(np.array_equal(x_old, ends[r]["x"]))
        ident.append({"round": r, "state": f"state_{st_i:02d}.pkl", "old_layout_bitwise": ok,
                      "max_abs": float(np.max(np.abs(x_old - ends[r]["x"])))})
        if not ok: missing.append(f"state_{st_i:02d} 与 round_{r}_end 旧布局不一致")
    names = {r: [s.name for s in unknown_slots(fmap[r])] for r in (1, 2, 3, 4)}
    trans = []
    for a, b in ((1, 2), (2, 3), (3, 4)):
        sa, sb = set(names[a]), set(names[b])
        packed = unpack_state(pack_state(returned[a], fmap[b]), fmap[b])
        packed_x = pack_state(returned[a], fmap[b])
        entry_x = np.array(z4["x0"], float) if b == 4 else packed_x
        entry = unpack_state(entry_x, fmap[b])
        ta, tp, te = stock_tot(returned[a], fmap[a]), stock_tot(packed, fmap[b]), stock_tot(entry, fmap[b])
        trans.append({"from": a, "to": b, "added": sorted(sb - sa), "removed": sorted(sa - sb),
                      "precalc_return": ta, "entry": te, "repack": tp,
                      "entry_repack_max_abs": float(np.max(np.abs(packed_x - entry_x))),
                      "entry_matches_repack": bool(np.max(np.abs(packed_x - entry_x)) <= 1e-14),
                      "hover_char_drop": ta["hover_char"] - tp["hover_char"], "hover_ash_drop": ta["hover_ash"] - tp["hover_ash"],
                      "hover_char_drop_share": None if ta["hover_char"] == 0 else (ta["hover_char"] - tp["hover_char"]) / ta["hover_char"],
                      "char_all_drop_share": None if ta["char_all"] == 0 else (ta["char_all"] - tp["char_all"]) / ta["char_all"],
                      "freeboard_ash_drop_share": None if ta["freeboard_ash_all"] == 0 else (ta["freeboard_ash_all"] - tp["freeboard_ash_all"]) / ta["freeboard_ash_all"],
                      "ash_all_drop_share": None if ta["ash_all"] == 0 else (ta["ash_all"] - tp["ash_all"]) / ta["ash_all"]})
    f3, f4 = fmap[3], fmap[4]
    need = ("c_up_per_s", "c_down_per_s", "theta_up", "theta_down", "drift_hover_per_s", "drift_free_per_s",
            "a_hover_per_s", "b_hover_per_s", "char_gen_hover_kg_s", "ash_gen_hover_kg_s", "hover")
    for name in need:
        if getattr(f4, name, None) is None: missing.append("frozen_08 缺 " + name)
    dropped = []
    slots4 = unknown_slots(f4)
    for i in range(f3.n_freeboard):
        for k in range(f3.n_class):
            if bool(f3.hover[i, k]) and not bool(f4.hover[i, k]):
                rec = {"balance": i, "class": k + 1, "hover4": bool(f4.hover[i, k]),
                       "gen_char": float(f4.char_gen_hover_kg_s[i, k]), "gen_ash": float(f4.ash_gen_hover_kg_s[i, k]),
                       "a_hover": _coeff(f4.a_hover_per_s, i, k), "b_hover": _coeff(f4.b_hover_per_s, i, k),
                       "theta_up": _coeff(f4.theta_up, i, k), "theta_down": _coeff(f4.theta_down, i, k),
                       "c_up": _coeff(f4.c_up_per_s, i, k), "c_down": _coeff(f4.c_down_per_s, i, k),
                       "drift_hover": _coeff(f4.drift_hover_per_s, i, k), "drift_free": _coeff(f4.drift_free_per_s, i, k),
                       "above_c_down": None if i == 0 else _coeff(f4.c_down_per_s, i - 1, k),
                       "above_theta_down": None if i == 0 else _coeff(f4.theta_down, i - 1, k),
                       "below_c_down": None if i + 1 >= f4.n_freeboard else _coeff(f4.c_down_per_s, i + 1, k),
                       "below_theta_down": None if i + 1 >= f4.n_freeboard else _coeff(f4.theta_down, i + 1, k),
                       "below_hover": None if i + 1 >= f4.n_freeboard else bool(f4.hover[i + 1, k]),
                       "in_unknowns": any(s.kind in ("char", "ash") and s.phase == "hover" and s.balance_index == i and s.size_class == k for s in slots4)}
                if any(rec[n] is None for n in ("a_hover", "b_hover", "theta_up", "theta_down", "c_up", "c_down", "drift_hover", "drift_free")):
                    missing.append(f"脱落格 {i}/k{k+1} 关键系数缺失")
                dropped.append(rec)
    snap = np.load(D / "d1a/step1_branch.npz")
    x_acc = np.array(snap["x1"] if "x1" in snap.files else snap["x"], float)
    try:
        BUD["residual"] += 1; r_entry = evaluate_residual(np.array(z4["x0"], float), f4)
        BUD["residual"] += 1; r_acc = evaluate_residual(x_acc, f4)
        gaps = {"entry": {"char_gap_kg_s": float(r_entry.char_gap_kg_s), "ash_gap_kg_s": float(r_entry.ash_gap_kg_s)},
                "accepted_alpha_0_25": {"char_gap_kg_s": float(r_acc.char_gap_kg_s), "ash_gap_kg_s": float(r_acc.ash_gap_kg_s)},
                "residual_evals": 2}
    except Exception as exc:
        missing.append("evaluate_residual 失败: " + str(exc)); gaps = {"residual_evals": BUD["residual"], "error": str(exc)}
    leak = any(d["in_unknowns"] or d["hover4"] or d["gen_char"] != 0.0 or d["gen_ash"] != 0.0
               or d["a_hover"] not in (0.0, None) or d["b_hover"] not in (0.0, None) or d["theta_up"] not in (0.0, None)
               or d["c_up"] not in (0.0, None) or d["drift_hover"] not in (0.0, None) or d["drift_free"] not in (0.0, None)
               or (d["above_c_down"] not in (0.0, None)) or (d["above_theta_down"] not in (0.0, None)) for d in dropped)
    gap_closed = (not missing) and "error" not in gaps and all(abs(gaps[p][k]) <= 1e-12 for p in ("entry", "accepted_alpha_0_25") for k in ("char_gap_kg_s", "ash_gap_kg_s"))
    if missing or not dropped: M = "M3"
    elif leak or not gap_closed: M = "M2"
    else: M = "M1"
    names4 = names[4]; F4 = np.array(z4["F0"], float)
    row = names4.index("freeboard[b=15,geo=0].ash.free.k7") if "freeboard[b=15,geo=0].ash.free.k7" in names4 else int(np.argmax(np.abs(F4)))
    d2c = {"max_solid_row": names4[row], "F": float(F4[row]), "dropped": dropped,
           "identifiable": False, "note": "无免假设反事实，脱落与冻结量刷新对入口残差及首步方向的各自占比不可辨识"}
    return {"identity": ident, "transitions": trans, "dropped_round4": dropped, "assembly_gaps": gaps, "M": M, "missing": missing, "d2c": d2c,
            "propositions": {"initial_transfer_conserved": False, "assembly_closed": M == "M1", "reachable_solution": "未判定",
                             "mask_switch_convergence_effect": "装配闭合不代表活动掩码更新对收敛没有影响"}}

def decide(d1a, d1b, M, fuse):
    if fuse: return {"fuse": True, "N": None, "M": M, "path": "执行熔断"}
    a_ok = d1a.get("status") == "CONVERGED"
    b_ok = bool(d1b) and d1b.get("status") == "CONVERGED"
    a_fail = d1a.get("fail") in ("singular", "damping", "final")
    b_fail = bool(d1b) and d1b.get("fail") in ("singular", "damping", "final")
    if a_ok: N = "N1"
    elif b_ok: N = "N2"
    elif d1b and a_fail and b_fail: N = "N3"
    else: N = "N4"
    if M == "M2": path = "任意N+M2"
    elif M == "M3": path = "任意N+M3"
    else: path = f"{N}+M1"
    return {"fuse": False, "N": N, "M": M, "path": path, "d1a_numax": d1a.get("fail") == "numax"}

def main():
    t0 = time.monotonic(); D.mkdir(parents=True, exist_ok=True)
    for sub in ("d1a", "d1b", "d2"): (D / sub).mkdir(parents=True, exist_ok=True)
    expect = json.loads((D / "input_hashes.json").read_text())
    bad = [k for k, v in expect.items() if sha(ROOT / k) != v]
    if bad: raise StopD("输入哈希不符: " + ",".join(bad))
    d2_only = "--d2-only" in sys.argv
    if d2_only:
        d2 = run_d2(); dump(D / "d2/audit.json", d2)
        elapsed = time.monotonic() - t0
        prev = json.loads((D / "summary.json").read_text()) if (D / "summary.json").is_file() else {}
        d1a = prev.get("d1a") or json.loads((D / "d1a/journal.json").read_text())
        d1b = prev.get("d1b") or json.loads((D / "d1b/journal.json").read_text())
        verdict = decide(d1a, d1b, d2["M"], False)
        summary = dict(prev)
        summary.update({"d2_M": d2["M"], "verdict": verdict, "d2_repair": {"elapsed_s": elapsed, "residual_evals": BUD["residual"],
                        "precalc": 0, "J": 0, "note": "仅离线补跑 D2，未重跑 D1-a/D1-b/阶段 A"}})
        dump(D / "summary.json", summary)
        print(json.dumps({"d2_M": d2["M"], "elapsed_s": elapsed, "residual": BUD["residual"], "verdict": verdict, "missing": d2["missing"]}, ensure_ascii=False))
        return 0
    signal.signal(signal.SIGALRM, lambda s, f: (_ for _ in ()).throw(StopD("阶段 D 进程硬超时")))
    signal.alarm(int(LIMIT_S))
    s = setup(); scan = json.loads((SCR / "b/scan.json").read_text())
    d1a = run_traj("d1a", {"y": s["y"], "F": s["F"]}, 100, None, t0, s, 1, scan)
    dump(D / "d1a/journal.json", {k: v for k, v in d1a.items() if k not in ("y", "F", "J")})
    gate_ok = (D / "d1a/gate.json").is_file() and json.loads((D / "d1a/gate.json").read_text()).get("ok")
    if not gate_ok: raise StopD("D1-a 未在第 1 步接受后通过复现门")
    d1b = None; skip = None
    if d1a.get("status") == "CONVERGED":
        skip = "D1-a 已通过 inner_met 与第 3 层 final，跳过 D1-b"
    elif BUD["J"] + 99 <= J_MAX:
        snap = np.load(D / "d1a/step1_branch.npz")
        yb = snap["y1"] if "y1" in snap.files else snap["y"]; Fb = snap["F1"] if "F1" in snap.files else snap["F"]
        d1b = run_traj("d1b", {"y": yb, "F": Fb}, 99, 20.0, t0, s, 2)
        dump(D / "d1b/journal.json", {k: v for k, v in d1b.items() if k not in ("y", "F", "J")})
    else:
        skip = "剩余分组 J 不足，未启动 D1-b"
    d2 = run_d2(); dump(D / "d2/audit.json", d2)
    verdict = decide(d1a, d1b, d2["M"], False)
    elapsed = time.monotonic() - t0
    summary = {"elapsed_s": elapsed, "budget": BUD, "d1a": {k: d1a.get(k) for k in ("status", "reason", "iterations", "fail")},
               "d1b": None if d1b is None else {k: d1b.get(k) for k in ("status", "reason", "iterations", "fail")},
               "skip_d1b": skip, "gate_ok": True, "d2_M": d2["M"], "verdict": verdict,
               "d1a_tail": d1a.get("tail"), "d1b_tail": None if d1b is None else d1b.get("tail")}
    dump(D / "summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False, default=str))
    signal.alarm(0)
    return 0

if __name__ == "__main__":
    try: raise SystemExit(main())
    except StopD as exc:
        dump(D / "fuse.json", {"fuse": True, "reason": str(exc), "budget": BUD}); raise SystemExit(2)
