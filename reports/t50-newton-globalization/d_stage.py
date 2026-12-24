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

def run_traj(tag, start, nu_max, log_cap, t0, s, journal_from=1):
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
            np.savez(D / "d1a/step1_branch.npz", x=tr.to_x(y), y=y, F=F, J=J, delta=delta, scales=scales)
        if inner_met(F, blocks, cfg.residual_tolerance):
            fin = rule.final(tr.to_x(y))
            if fin.get("ok"):
                return {"status": "CONVERGED", "reason": "", "iterations": it, "journal": journal, "y": y, "F": F, "final": fin}
            return {"status": "FINAL_CHECK_FAILED", "reason": fin.get("message", ""), "iterations": it, "journal": journal, "y": y, "F": F, "fail": "final"}
    tail = [{"iteration": r["iteration"], "merit": r.get("merit"), "alpha": r.get("alpha")} for r in journal[-20:]]
    return {"status": "NOT_CONVERGED", "reason": "内层超过 nu_max", "iterations": journal_from + nu_max - 1, "journal": journal, "y": y, "F": F, "fail": "numax", "tail": tail}

def gate_step1(traj, scan):
    row = next(r for r in scan["rows"] if r.get("alpha") == 0.25)
    ref = scan["next_dir"]["0.25"]
    rec = traj["journal"][0]
    checks = []
    def add(name, a, b):
        ok, d = close_scalar(a, b); checks.append({"name": name, "got": a, "ref": b, "ok": ok, "diff": d})
    add("alpha", rec.get("alpha"), 0.25)
    add("merit", rec["blocks"]["merit"] if rec.get("accepted_dx") is None else None, row["merit"])
    # 接受后 merit 在下一步入口；第 1 步记录的是入口 merit。改用分叉快照。
    snap = np.load(D / "d1a/step1_branch.npz")
    W = None
    return checks, row, ref, snap

def check_gate(s, scan):
    snap = np.load(D / "d1a/step1_branch.npz")
    row = next(r for r in scan["rows"] if r.get("alpha") == 0.25)
    ref = scan["next_dir"]["0.25"]
    bn = block_norms(snap["F"], s["W"], s["blocks"])
    checks = []
    def add(name, a, b):
        ok, d = close_scalar(a, b); checks.append({"name": name, "got": float(a) if a is not None else a, "ref": float(b) if b is not None else b, "ok": bool(ok), "diff": d})
    add("merit", bn["merit"], row["merit"]); add("gas", bn["gas"], row["gas"]); add("solid", bn["solid"], row["solid"]); add("energy", bn["energy"], row["energy"])
    # 下一步方向：分叉快照保存的是第 1 步入口 J/delta；下一步须在接受点重算
    J, delta, cols, rel, stats, err = newton_step_at(snap["y"], snap["F"], s["frozen"], s["rule"], s["tr"], s["scales"], s["layout"], s["blocks"])
    if err: return {"ok": False, "error": err, "checks": checks}
    add("next_max_abs_dy", float(np.max(np.abs(delta))), ref["max_abs_dy"])
    add("next_scaled_norm", float(np.linalg.norm(delta / _column_scale(snap["y"], s["scales"]))), ref["scaled_norm"])
    for t in ref["trace"]:
        j = s["names"].index(t["name"]); add(t["name"] + ".y", float(snap["y"][j]), t["y"]); add(t["name"] + ".dy", float(delta[j]), t["dy"])
    return {"ok": all(c["ok"] for c in checks), "checks": checks, "J": J, "delta": delta, "y": snap["y"], "F": snap["F"]}

def stock_tot(st):
    return {"bed_char": float(np.sum(st.bed_char_kg)), "free_char": float(np.sum(st.freeboard_char_free_kg)),
            "hover_char": float(np.sum(st.freeboard_char_hover_kg)), "free_ash": float(np.sum(st.freeboard_ash_free_kg)),
            "hover_ash": float(np.sum(st.freeboard_ash_hover_kg)),
            "char_all": float(np.sum(st.bed_char_kg) + np.sum(st.freeboard_char_free_kg) + np.sum(st.freeboard_char_hover_kg)),
            "ash_all": float(np.sum(st.freeboard_ash_free_kg) + np.sum(st.freeboard_ash_hover_kg))}

def run_d2():
    rounds = []
    ends = {1: np.load(A / "round_1_end.npz", allow_pickle=True), 2: np.load(A / "round_2_end.npz", allow_pickle=True),
            3: np.load(A / "round_3_end.npz", allow_pickle=True)}
    z4 = np.load(A / "r4_step.npz", allow_pickle=True)
    frozen = {i: pickle.loads((A / f"frozen_{i:02d}.pkl").read_bytes()) for i in range(1, 9)}
    # 轮入口冻结量：precalc 5/6/7/8 对应第 1–4 轮
    fmap = {1: frozen[5], 2: frozen[6], 3: frozen[7], 4: frozen[8]}
    states = {r: unpack_state(ends[r]["x"], fmap[r]) for r in (1, 2, 3)}
    states[4] = unpack_state(z4["x0"], fmap[4])
    names = {r: [s.name for s in unknown_slots(fmap[r])] for r in (1, 2, 3, 4)}
    trans = []
    for a, b in ((1, 2), (2, 3), (3, 4)):
        sa, sb = set(names[a]), set(names[b])
        packed = unpack_state(pack_state(states[a], fmap[b]), fmap[b])
        ta, tb, tp = stock_tot(states[a]), stock_tot(states[b]), stock_tot(packed)
        trans.append({"from": a, "to": b, "added": sorted(sb - sa), "removed": sorted(sa - sb),
                      "end": ta, "entry": tb, "repack": tp,
                      "hover_char_drop": ta["hover_char"] - tp["hover_char"], "hover_ash_drop": ta["hover_ash"] - tp["hover_ash"],
                      "hover_char_drop_share": None if ta["hover_char"] == 0 else (ta["hover_char"] - tp["hover_char"]) / ta["hover_char"],
                      "char_all_drop_share": None if ta["char_all"] == 0 else (ta["char_all"] - tp["char_all"]) / ta["char_all"],
                      "ash_all_drop_share": None if ta["ash_all"] == 0 else (ta["ash_all"] - tp["ash_all"]) / ta["ash_all"]})
    f3, f4 = fmap[3], fmap[4]
    dropped = []
    for i in range(f3.n_freeboard):
        for k in range(f3.n_class):
            if bool(f3.hover[i, k]) and not bool(f4.hover[i, k]):
                dropped.append({"balance": i, "class": k + 1, "hover4": bool(f4.hover[i, k]),
                                "gen_char": float(f4.char_gen_hover_kg_s[i, k]), "gen_ash": float(f4.ash_gen_hover_kg_s[i, k]),
                                "a_hover": float(np.asarray(f4.a_hover_per_s)[i, k]), "b_hover": float(np.asarray(f4.b_hover_per_s)[i, k]),
                                "theta_up": None if f4.theta_up is None else float(f4.theta_up[i, k]),
                                "in_unknowns": any(s.kind in ("char", "ash") and s.phase == "hover" and s.balance_index == i and s.size_class == k for s in unknown_slots(f4))})
    gap = any(d["in_unknowns"] or d["gen_char"] != 0.0 or d["gen_ash"] != 0.0 for d in dropped)
    # 方程装配：hover 为假时 residual 不写悬停衡算；生成项须为 0
    m = "M2" if gap else "M1"
    names4 = names[4]; F4 = np.array(z4["F0"], float)
    row = names4.index("freeboard[b=15,geo=0].ash.free.k7") if "freeboard[b=15,geo=0].ash.free.k7" in names4 else int(np.argmax(np.abs(F4)))
    d2c = {"max_solid_row": names4[row], "F": float(F4[row]), "dropped": dropped,
           "identifiable": False, "note": "无免假设反事实，脱落与冻结量刷新对入口残差及首步方向的各自占比不可辨识"}
    return {"transitions": trans, "dropped_round4": dropped, "M": m, "d2c": d2c,
            "propositions": {"initial_transfer_conserved": False, "assembly_closed": m == "M1", "reachable_solution": "未判定"}}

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
    signal.signal(signal.SIGALRM, lambda s, f: (_ for _ in ()).throw(StopD("阶段 D 进程硬超时")))
    signal.alarm(int(LIMIT_S))
    s = setup(); scan = json.loads((SCR / "b/scan.json").read_text())
    d1a = run_traj("d1a", {"y": s["y"], "F": s["F"]}, 100, None, t0, s, 1)
    dump(D / "d1a/journal.json", {k: v for k, v in d1a.items() if k not in ("y", "F", "J")})
    gate = None; d1b = None; skip = None
    if d1a.get("journal") and (D / "d1a/step1_branch.npz").is_file():
        gate = check_gate(s, scan); dump(D / "d1a/gate.json", {k: v for k, v in gate.items() if k not in ("J", "delta", "y", "F")})
        if not gate.get("ok"): raise StopD("第 1 步硬复现门失败")
    else:
        raise StopD("D1-a 未完成第 1 步，无法做复现门")
    if d1a.get("status") == "CONVERGED":
        skip = "D1-a 已通过 inner_met 与第 3 层 final，跳过 D1-b"
    elif BUD["J"] + 99 <= J_MAX:
        snap = np.load(D / "d1a/step1_branch.npz")
        # 分叉后从第 2 步继续；先用接受点状态，下一步 J 由轨迹内计算
        d1b = run_traj("d1b", {"y": snap["y"], "F": snap["F"]}, 99, 20.0, t0, s, 2)
        dump(D / "d1b/journal.json", {k: v for k, v in d1b.items() if k not in ("y", "F", "J")})
    else:
        skip = "剩余分组 J 不足，未启动 D1-b"
    d2 = run_d2(); dump(D / "d2/audit.json", d2)
    verdict = decide(d1a, d1b, d2["M"], False)
    elapsed = time.monotonic() - t0
    summary = {"elapsed_s": elapsed, "budget": BUD, "d1a": {k: d1a.get(k) for k in ("status", "reason", "iterations", "fail")},
               "d1b": None if d1b is None else {k: d1b.get(k) for k in ("status", "reason", "iterations", "fail")},
               "skip_d1b": skip, "gate_ok": None if gate is None else gate.get("ok"), "d2_M": d2["M"], "verdict": verdict,
               "d1a_tail": d1a.get("tail"), "d1b_tail": None if d1b is None else d1b.get("tail")}
    dump(D / "summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False, default=str))
    signal.alarm(0)
    return 0

if __name__ == "__main__":
    try: raise SystemExit(main())
    except StopD as exc:
        dump(D / "fuse.json", {"fuse": True, "reason": str(exc), "budget": BUD}); raise SystemExit(2)
