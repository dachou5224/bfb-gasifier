# -*- coding: utf-8 -*-
"""T50 阶段 A：一次 D3 定向前缀回放。到第四轮第二次线性求解即止，不写回 T49。"""
from __future__ import annotations
import json, os, pickle, signal, sys, time, traceback
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.solver import driver, initial, newton
from hamel.solver.vector import unknown_slots
from common import D3, S16, S16_SHA, SCR, ZERO3, close_array, close_scalar, dump, sha, zero_sets

OUT, LIMIT_S, PRECALC_MAX = SCR / "a", 3600.0, 8
class StopA(Exception): pass
_arr = lambda a: None if a is None else np.array(a, dtype=float, copy=True)

def cmp_journal(got, ref, tag):
    structural, diffs, max_d = [], [], 0.0
    if len(got) != len(ref):
        return {"ok": False, "structural": [f"{tag}.n_steps"], "max_abs": max_d, "n_diff": 0, "n_struct": 1}
    for i, (a, b) in enumerate(zip(got, ref)):
        for k in ("iteration", "jacobian_ok", "projected"):
            if a.get(k) != b.get(k): structural.append(f"{tag}.it{i+1}.{k}")
        for k in ("merit", "overshoot"):
            ok, d = close_scalar(a.get(k), b.get(k)); max_d = max(max_d, d)
            if not ok: diffs.append(f"{tag}.it{i+1}.{k}")
        for blk in ("gas", "solid", "energy", "bottom"):
            ok, d = close_scalar((a.get("blocks") or {}).get(blk), (b.get("blocks") or {}).get(blk)); max_d = max(max_d, d)
            if not ok: diffs.append(f"{tag}.it{i+1}.{blk}")
        ta, tb = a.get("trials") or [], b.get("trials") or []
        if len(ta) != len(tb): structural.append(f"{tag}.it{i+1}.n_trials")
        for j, (xa, xb) in enumerate(zip(ta, tb)):
            for k in ("i", "status", "reason", "accepted", "projected"):
                if xa.get(k) != xb.get(k): structural.append(f"{tag}.it{i+1}.t{j}.{k}")
            for k in ("merit", "step", "overshoot"):
                ok, d = close_scalar(xa.get(k), xb.get(k)); max_d = max(max_d, 0.0 if xa.get(k) is None and xb.get(k) is None else d)
                if not ok: diffs.append(f"{tag}.it{i+1}.t{j}.{k}")
        ok, d = close_scalar((a.get("step") or {}).get("norm"), (b.get("step") or {}).get("norm"))
        max_d = max(max_d, 0.0 if (a.get("step") or {}).get("norm") is None and (b.get("step") or {}).get("norm") is None else d)
        if not ok: diffs.append(f"{tag}.it{i+1}.step.norm")
    return {"ok": not structural and not diffs, "structural": structural[:30], "n_struct": len(structural),
            "n_diff": len(diffs), "first_diff": diffs[:12], "max_abs": max_d}

def main():
    if sha(S16) != S16_SHA: raise SystemExit("S16 哈希不符")
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "started.json").exists(): raise SystemExit("阶段 A 已有启动标记，拒绝重跑")
    t0 = time.monotonic()
    dump(OUT / "started.json", {"t0": t0, "limit_s": LIMIT_S, "pid": os.getpid(), "case_sha256": sha(S16),
                                "baseline": "01bfdac52595dd094c5be28294a14b5503e7edfd"})
    signal.signal(signal.SIGALRM, lambda s, f: (_ for _ in ()).throw(StopA("阶段 A 进程硬超时")))
    signal.alarm(int(LIMIT_S))
    ref_rounds = (json.loads((D3 / "run.json").read_text()).get("diagnostics") or {}).get("rounds") or []
    st = {"precalc": 0, "full_round": 0, "in_full": False, "lin": 0, "damp": 0, "trial_F": [], "rounds": [], "r4": {},
          "stop": None, "error": None, "precalc_log": []}
    orig = {k: getattr(newton, k) for k in ("_damp", "_at", "_newton_step", "_grouped_jacobian", "_jacobian")}
    orig_pre, orig_full, orig_solid = driver.precalculate, driver.damped_newton, initial.damped_newton

    def counted(path, case_id, previous, **k):
        if st["precalc"] >= PRECALC_MAX: raise StopA("第 9 次生产预计算前强制停止")
        rec = {"i": st["precalc"] + 1, "iteration": k.get("iteration"), "consistency": k.get("consistency"),
               "drain": k.get("previous_drain_kg_s"), "fuel_return": k.get("previous_fuel_return_kg_s"),
               "reaction": None if k.get("reaction_solid_kg_s") is None else np.asarray(k.get("reaction_solid_kg_s"), float).tolist()}
        result = orig_pre(path, case_id, previous, **k)
        st["precalc"] += 1
        rec["n_slots"] = len(unknown_slots(result.frozen)); rec["bottom"] = float(result.bottom_residual_kg_s)
        pickle.dump(result.frozen, (OUT / f"frozen_{st['precalc']:02d}.pkl").open("wb"), protocol=pickle.HIGHEST_PROTOCOL)
        pickle.dump(result.state, (OUT / f"state_{st['precalc']:02d}.pkl").open("wb"), protocol=pickle.HIGHEST_PROTOCOL)
        st["precalc_log"].append(rec); dump(OUT / "precalc_log.json", st["precalc_log"])
        return result

    def rec_at(y, evaluate, feasible, transform=newton.IDENTITY, explain=None):
        v, status, reason = orig["_at"](y, evaluate, feasible, transform, explain)
        if st["in_full"] and st["full_round"] == 4:
            st["trial_F"].append(None if v is None else _arr(v))
            if st["r4"].get("F0") is None and v is not None and st["lin"] == 0:
                st["r4"].update(y0=_arr(y), F0=_arr(v), x0=_arr(transform.to_x(y)))
        return v, status, reason

    def rec_jac(y, residual, evaluate, scales, feasible, layout, transform=newton.IDENTITY):
        matrix, stats = orig["_grouped_jacobian"](y, residual, evaluate, scales, feasible, layout, transform=transform)
        if st["in_full"] and st["full_round"] == 4:
            st["r4"]["J1" if st["lin"] == 0 else "J2"] = _arr(matrix)
            st["r4"].update(F_now=_arr(residual), y_now=_arr(y), jac_stats=stats)
        return matrix, stats

    def rec_step(matrix, residual, y, scales, blocks):
        if st["in_full"] and st["full_round"] == 4: st["lin"] += 1
        try:
            delta = orig["_newton_step"](matrix, residual, y, scales, blocks)
        except Exception as exc:
            if st["in_full"] and st["full_round"] == 4 and st["lin"] >= 2:
                st["r4"].update(J2=_arr(matrix), F2=_arr(residual), y2=_arr(y), scales=_arr(scales),
                                step2_error=f"{type(exc).__name__}: {exc}")
                raise StopA("第四轮第二次线性求解抛错") from exc
            raise
        if st["in_full"] and st["full_round"] == 4:
            if st["lin"] == 1:
                st["r4"].update(delta1=_arr(delta), scales=_arr(scales),
                                blocks={"gas": np.asarray(blocks.gas, int).tolist(), "solid": np.asarray(blocks.solid, int).tolist(),
                                        "energy": np.asarray(blocks.energy, int).tolist(), "n_dot_ref": float(blocks.n_dot_ref),
                                        "m_dot_ref": float(blocks.m_dot_ref), "q_dot_ref": float(blocks.q_dot_ref)})
            if st["lin"] >= 2:
                st["r4"].update(delta2=_arr(delta), J2=_arr(matrix), F2=_arr(residual), y2=_arr(y))
                raise StopA("第四轮第二次线性求解返回")
        return delta

    def rec_damp(y, delta, merit, evaluate, feasible, merit_of, limit, deadline_, trials=None, explain=None, transform=newton.IDENTITY, project=False):
        if st["in_full"] and st["full_round"] == 4:
            st["damp"] += 1
            if st["damp"] >= 2: raise StopA("禁止进入第四轮第二次阻尼")
            st["trial_F"] = []
            st["r4"].update(y_before=_arr(y), merit_before=float(merit), project=bool(project),
                            transform={"log": transform.log.tolist(), "power": transform.power.tolist(),
                                       "order": transform.order.tolist(), "power_scale": transform.power_scale.tolist()})
        out = orig["_damp"](y, delta, merit, evaluate, feasible, merit_of, limit, deadline_, trials, explain, transform, project)
        if st["in_full"] and st["full_round"] == 4 and st["damp"] == 1:
            st["r4"]["trials"] = [dict(t) for t in (trials or [])]; st["r4"]["trial_F"] = list(st["trial_F"])
            if out is None: raise StopA("第四轮首步阻尼失败")
            point, values, tmerit = out
            acc = next((t for t in (trials or []) if t.get("accepted")), None)
            st["r4"].update(y_proj=_arr(point), F_after=_arr(values), merit_after=float(tmerit), accepted=None if acc is None else dict(acc))
            if acc is None or acc.get("i") != 0 or int(acc.get("projected") or 0) != 18:
                raise StopA("第四轮首步出现额外回溯或投影数不一致")
        return out

    def rec_full(x0, evaluate, scales, converged, feasible, merit_of, config, deadline_=None, journal=None, blocks=None,
                 jacobian_layout=None, verify_jacobian=False, transform=newton.IDENTITY, final_check=None, project=False):
        st["full_round"] += 1; st["in_full"] = True; st["lin"] = 0; st["damp"] = 0
        mark = 0 if journal is None else len(journal.setdefault("iterations", []))
        names = None if journal is None else list(journal.get("names") or [])
        rnd = st["full_round"]
        if rnd == 4:
            st["r4"].update(x_entry=_arr(x0), scales=_arr(scales), names=names, project=bool(project), precalc_at_entry=st["precalc"])
            pickle.dump({"names": names, "n": len(names or [])}, (OUT / "r4_names.pkl").open("wb"))
        try:
            out = orig_full(x0, evaluate, scales, converged, feasible, merit_of, config, deadline_, journal, blocks,
                            jacobian_layout, verify_jacobian, transform, final_check, project)
        finally:
            st["in_full"] = False
        got = [] if journal is None else journal["iterations"][mark:]
        ref_row = ref_rounds[rnd - 1] if rnd - 1 < len(ref_rounds) else {}
        cmp = cmp_journal(got, ref_row.get("newton") or [], f"r{rnd}")
        row = {"round": rnd, "inner": out.status, "reason": out.reason, "n_steps": len(got), "n_slots": len(names or []),
               "ref_inner": ref_row.get("inner"), "ref_steps": len(ref_row.get("newton") or []), "cmp": cmp,
               "precalc_at_entry": st["precalc"]}
        if out.x is not None:
            np.savez(OUT / f"round_{rnd}_end.npz", x=np.asarray(out.x),
                     F=np.asarray(out.residual) if out.residual is not None else np.array([]), names=np.asarray(names or []))
        st["rounds"].append(row); dump(OUT / "round_cmp.json", st["rounds"])
        if rnd <= 3 and (out.status != "CONVERGED" or not cmp["ok"] or row["n_steps"] != row["ref_steps"] or row["inner"] != row["ref_inner"]):
            raise StopA(f"第 {rnd} 轮 journal 漂移")
        if rnd == 3:
            pickle.dump({"precalc": st["precalc"]}, (OUT / "r3_meta.pkl").open("wb"))
        return out

    def rec_solid(*a, **k):
        return orig_solid(*a, **k)

    driver.precalculate, driver.damped_newton, initial.damped_newton = counted, rec_full, rec_solid
    newton._damp, newton._at, newton._newton_step = rec_damp, rec_at, rec_step
    newton._grouped_jacobian, newton._jacobian = rec_jac, orig["_jacobian"]
    try:
        driver.solve_case(str(S16), "1", adiabatic=False, deadline=lambda: time.monotonic() - t0 >= LIMIT_S,
                          config=SolverConfig(), artifact_dir=str(OUT / "artifacts"), restart=None, nested_start=None)
        st["error"] = "solve_case 在停止点前返回"
    except StopA as exc:
        st["stop"] = str(exc)
    except Exception as exc:
        st["error"] = f"{type(exc).__name__}: {exc}\n{traceback.format_exc()}"
    finally:
        signal.alarm(0)
        driver.precalculate, driver.damped_newton, initial.damped_newton = orig_pre, orig_full, orig_solid
        for k, fn in orig.items(): setattr(newton, k, fn)

    elapsed = time.monotonic() - t0
    r4, fail = st["r4"], np.load(D3 / "failure.npz", allow_pickle=True)
    acc = r4.get("accepted") or {}
    repro = {"alpha1": acc.get("i") == 0 and acc.get("step") == 1.0, "projected_18": int(acc.get("projected") or 0) == 18,
             "singular": bool(r4.get("step2_error") and "Singular" in r4.get("step2_error", "")), "arrays": {}}
    if r4.get("F0") is not None and r4.get("F_after") is not None and r4.get("blocks"):
        b = r4["blocks"]; g0 = float(np.linalg.norm(r4["F0"][b["gas"]] / b["n_dot_ref"]))
        g1 = float(np.linalg.norm(r4["F_after"][b["gas"]] / b["n_dot_ref"]))
        repro.update(gas_before=g0, gas_after=g1, gas_amp=None if g0 == 0 else g1 / g0,
                     gas_amp_ok=bool(g0 > 0 and abs(g1 / g0 - 33.0) / 33.0 <= 0.05))
    names = list(r4.get("names") or [])
    if r4.get("J2") is not None and r4.get("y_proj") is not None and r4.get("transform"):
        cols, rows = zero_sets(r4["J2"]); ref_cols, ref_rows = zero_sets(fail["J"])
        repro.update(zero_cols=[names[i] for i in cols], zero_rows=[names[i] for i in rows],
                     zero_cols_equal=list(cols) == list(ref_cols) and list(rows) == list(ref_rows),
                     names_ok=names == [str(x) for x in fail["names"]])
        tr = newton.Transform(np.array(r4["transform"]["log"]), np.array(r4["transform"]["power"]),
                              np.array(r4["transform"]["order"]), np.array(r4["transform"]["power_scale"]))
        x2 = tr.to_x(r4["y_proj"])
        for key, got, refa in (("x", x2, fail["x"]), ("y", r4["y_proj"], fail["y"]),
                               ("F", r4.get("F2", r4.get("F_after")), fail["F"]), ("J", r4["J2"], fail["J"])):
            ok, mx, bit = close_array(got, refa); repro["arrays"][key] = {"ok": ok, "max_abs": mx, "bitwise": bit}
        rel = [abs(float(x2[names.index(n)]) - float(fail["x"][names.index(n)])) / max(abs(float(fail["x"][names.index(n)])), 1e-300) for n in ZERO3 if n in names]
        repro.update(three_col_rel=rel, three_col_ok=bool(rel) and all(v <= 1e-8 for v in rel))
    slot_hist = [{"round": r["round"], "n_slots": r["n_slots"], "precalc_at_entry": r["precalc_at_entry"]} for r in st["rounds"]]
    if names: slot_hist.append({"round": 4, "n_slots": len(names), "note": "入口"})
    passed = bool(st["stop"] and not st["error"] and repro.get("alpha1") and repro.get("projected_18") and repro.get("gas_amp_ok")
                  and repro.get("singular") and repro.get("zero_cols_equal") and repro.get("names_ok") and repro.get("three_col_ok")
                  and all(v.get("ok") for v in (repro.get("arrays") or {}).values())
                  and all(r["cmp"]["ok"] for r in st["rounds"][:3]) and st["precalc"] <= 8)
    arrays = {k: np.asarray(v) for k, v in r4.items() if isinstance(v, np.ndarray)}
    if r4.get("trial_F") and r4.get("F0") is not None:
        arrays["trial_F"] = np.vstack([np.full_like(r4["F0"], np.nan) if v is None else v for v in r4["trial_F"]])
    if arrays: np.savez(OUT / "r4_step.npz", **arrays)
    for name, key in (("r4_blocks.json", "blocks"), ("r4_transform.json", "transform"), ("r4_trials.json", "trials")):
        if r4.get(key) is not None: dump(OUT / name, r4[key])
    gate = {"stop": st["stop"], "error": st["error"], "precalc": st["precalc"], "elapsed_s": elapsed, "passed": passed,
            "rounds": [{k: r[k] for k in r if k != "cmp"} | {"cmp_ok": r["cmp"]["ok"], "max_abs": r["cmp"]["max_abs"]} for r in st["rounds"]],
            "repro": repro, "slot_hist": slot_hist, "precalc_log": st["precalc_log"]}
    dump(OUT / "gate.json", gate)
    dump(OUT / "summary.json", {"elapsed_s": elapsed, "precalc": st["precalc"], "stop": st["stop"], "error": st["error"], "passed": passed, "formal_solve": 0})
    print(json.dumps({"passed": passed, "stop": st["stop"], "error": st["error"], "elapsed_s": elapsed, "precalc": st["precalc"],
                      "gas_amp": repro.get("gas_amp"), "slot_hist": slot_hist}, ensure_ascii=False, default=str))
    return 0 if passed else 1

if __name__ == "__main__":
    raise SystemExit(main())
