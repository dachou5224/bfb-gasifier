"""T48 阶段 C：S16 守恒嵌套初值与一次对照（ADR 0064，accepted）。保留（可复现）。
单一硬墙钟 10800 s；几何探查 1 次、起点预计算 1 次、生产预计算总计 <=40 次、正式全炉求解 <=1 次。"""
from __future__ import annotations
import importlib.util, json, pickle, signal, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.cases.assemble import assemble_case
from hamel.hydrodynamics.bed import geldart_group
from hamel.solver import driver, precalc
from hamel.solver.precalc import (
    PrecalcError, _adaptive_bed, _bed_gas, _diameters, _equilibrium,
    _exchange_diffusivity, _feed_share, _free_volume, _fuel_feed_balance_index, _segregate,
    _flows, _load, _transport, initial_temperature_k, precalculate,
)
from hamel.solver.residual import evaluate_residual
from hamel.solver.gates import block_ratios
from hamel.solver.newton import _at, _grouped_jacobian, _newton_step, build_rule, build_transform, normalized_merit, _normalize
from hamel.solver.sensitivity import redirect_feedback
from hamel.solver.vector import ReactorState, jacobian_layout, pack_state, unknown_slots, unpack_state
from tools import campaign, driver_report
SCRATCH = ROOT / ".scratch/t48"
OUT = SCRATCH / ("s16_coldstart" if "--cold-start" in sys.argv else ("s16_o2floor" if "--o2floor" in sys.argv else "s16"))
CASE = ROOT / "data/cases/vtt_pressurized.json"
SRC = ROOT / ".scratch/t35/1x"
RELEASE = ROOT / ".scratch/t40-hotstart/release.pkl"
LIMIT, MAX_PRECALC = 10800.0, 40
class InitError(Exception): pass
class _Timeout(BaseException): pass
def _bench():
    spec = importlib.util.spec_from_file_location("t48_bench", ROOT / "reports/t47-opt1-solver-performance/bench.py")
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module); return module
def _sha(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest() if Path(path).is_file() else "MISSING"
def _write(name, payload):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=str) + "\n", encoding="utf-8")
    tmp.replace(path)
def _require(cond, message):
    if not cond: raise InitError(message)
def _extend_temp(parent, n):
    t = np.asarray(parent, dtype=float); out = np.empty(2 * t.size)
    out[0::2] = t; out[1::2] = t; return out
def _extend_gas(parent_bed, parent_free, n_bed, n_free, n_sp):
    beds = np.zeros((parent_bed.shape[0] * 2, 2, n_sp)); free = np.zeros((parent_free.shape[0] * 2, n_sp))
    beds[0::2] = parent_bed; beds[1::2] = parent_bed; free[0::2] = parent_free; free[1::2] = parent_free
    if beds.shape[0] != n_bed or free.shape[0] != n_free: raise InitError("气相延拓格数不符")
    return beds, free
def _alloc_bed(parent_char, masses):
    out = np.zeros((2 * parent_char.shape[0], parent_char.shape[1]))
    for i in range(parent_char.shape[0]):
        m0, m1 = float(masses[2 * i]), float(masses[2 * i + 1])
        _require(m0 > 0.0 and m1 > 0.0, f"床格 {i} 几何容量非正")
        for k in range(parent_char.shape[1]):
            total = float(parent_char[i, k]); up = total * m0 / (m0 + m1); low = total - up
            _require(low >= 0.0, f"床焦炭差值为负 i={i} k={k}")
            _require(up <= m0 and low <= m1 and total <= m0 + m1, f"容量不足 bed i={i} k={k}")
            out[2 * i, k] = up; out[2 * i + 1, k] = low
    return out
def _alloc_free(parent_free, parent_hover, absent, hover, volumes, label):
    n_bed, n_class = parent_free.shape
    free = np.zeros((2 * n_bed, n_class)); hov = np.zeros((2 * n_bed, n_class))
    mask_log, transfer_log = [], []
    for i in range(n_bed):
        v0, v1 = float(volumes[2 * i]), float(volumes[2 * i + 1]); vsum = v0 + v1
        _require(v0 > 0.0 and v1 > 0.0 and vsum > 0.0, f"自由空间体积非正 i={i}")
        for k in range(n_class):
            f_par, h_par = float(parent_free[i, k]), float(parent_hover[i, k])
            total = f_par + h_par
            _require(np.isfinite(total) and total >= 0.0, f"自由空间库存非法 {label} i={i} k={k}")
            if total == 0.0:
                continue
            ok0 = (not bool(absent[2 * i, k])) or bool(hover[2 * i, k])
            ok1 = (not bool(absent[2 * i + 1, k])) or bool(hover[2 * i + 1, k])
            if not ok0 and not ok1:
                raise InitError(f"正库存无合法承载槽 {label} i={i} k={k}")
            if ok0 and ok1:
                a0 = total * v0 / vsum; a1 = total - a0
            elif ok0:
                a0, a1 = total, 0.0
                transfer_log.append({"kind": label, "parent": i, "class": k, "absent_child": 2 * i + 1, "receiver": 2 * i, "mass_kg": total * v1 / vsum})
            else:
                a0, a1 = 0.0, total
                transfer_log.append({"kind": label, "parent": i, "class": k, "absent_child": 2 * i, "receiver": 2 * i + 1, "mass_kg": total * v0 / vsum})
            for p, ap in ((2 * i, a0), (2 * i + 1, a1)):
                if ap == 0.0: continue
                free_ok = not bool(absent[p, k]); hover_ok = bool(hover[p, k])
                if free_ok and hover_ok:
                    free[p, k] = ap * f_par / total; hov[p, k] = ap - free[p, k]
                elif free_ok:
                    free[p, k] = ap
                    mask_log.append({"kind": label, "parent": i, "class": k, "child": p, "from": "hover", "to": "free", "mass_kg": ap * h_par / total})
                elif hover_ok:
                    hov[p, k] = ap
                    mask_log.append({"kind": label, "parent": i, "class": k, "child": p, "from": "free", "to": "hover", "mass_kg": ap * f_par / total})
                else:
                    raise InitError(f"子格无合法槽 {label} parent={i} k={k} child={p}")
    return free, hov, {"mask_incompatible_mass": mask_log, "slot_absent_transfer_mass": transfer_log}
def _rel_ok(a, b, denom_floor, limit=1e-12):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()): return False, None
    diff = np.abs(a - b); scale = np.maximum(np.abs(b), denom_floor)
    worst = float(np.max(diff / scale)) if a.size else 0.0
    return worst <= limit, worst
def _prepare_case():
    rows, bad = _bench().verify_inputs()
    if bad:
        print(json.dumps({"inputs": rows, "rejected": bad}, ensure_ascii=False, indent=1)); raise SystemExit(2)
    OUT.mkdir(parents=True, exist_ok=True)
    spec = next(item for item in campaign.run_specs() if item.name == "S16")
    copy = SCRATCH / "s16_case.json"
    campaign.overlay(str(CASE), str(copy), spec)
    a, b = json.loads(CASE.read_text(encoding="utf-8")), json.loads(copy.read_text(encoding="utf-8"))
    a["shared"]["cell_heights"]["value"] = b["shared"]["cell_heights"]["value"]
    _require(a == b and b["shared"]["cell_heights"]["value"] == [0.075] * 16 + [0.14375] * 16, "S16 副本除 cell_heights 外有改动或格高不符")
    return rows, copy
def _load_parent():
    x = np.load(SRC / "state.npz")["x"]
    frozen = pickle.loads((SRC / "frozen.pkl").read_bytes())
    release = pickle.loads(RELEASE.read_bytes())
    state = unpack_state(x, frozen)
    _require(frozen.n_bed == 8 and frozen.n_freeboard == 8 and frozen.hover_closure == "A", "父态不是闭合 A 的 8+8")
    return state, frozen, release
def _probe(copy, parent_state, fine):
    t0 = time.monotonic()
    equilibrium = _equilibrium(fine, False)
    fractions = np.asarray(parent_state.bed_char_kg, dtype=float).sum(axis=0)
    fractions = fractions / float(fractions.sum())
    d_bar, d_sv = _diameters(fine.diameters_m, fractions, fine.phi_s)
    probe_state = ReactorState(
        np.zeros((fine.n_bed, 2, len(equilibrium.primary_mol_s))), np.zeros((fine.n_free, len(equilibrium.primary_mol_s))),
        _extend_temp(parent_state.bed_temperature_k, fine.n_bed), _extend_temp(parent_state.freeboard_temperature_k, fine.n_free),
        np.zeros((fine.n_bed, fine.diameters_m.size)), np.zeros((fine.n_free, fine.diameters_m.size)),
        np.zeros((fine.n_free, fine.diameters_m.size)), np.zeros((fine.n_free, fine.diameters_m.size)),
        np.zeros((fine.n_free, fine.diameters_m.size)),
    )
    probe_state.bed_gas_mol_s, probe_state.freeboard_gas_mol_s = _extend_gas(
        parent_state.bed_gas_mol_s, parent_state.freeboard_gas_mol_s, fine.n_bed, fine.n_free, len(equilibrium.primary_mol_s))
    flow = _flows(fine, probe_state, equilibrium, False, 0.0)
    gas = _bed_gas(flow)
    rho_p, profile, conditions, intervals, substeps = _adaptive_bed(fine, flow, gas, d_bar)
    profile = _exchange_diffusivity(fine, flow, profile, conditions)
    group = geldart_group(d_sv, rho_p, gas.rho)
    share = _feed_share(fine, flow, conditions, intervals)
    ejection, accounting, rho_free, mu_free, trajectory = _segregate(fine, flow, profile, rho_p, d_bar)
    packed, hover, absent = _transport(accounting)
    volumes = _free_volume(fine)
    masses = np.asarray(profile.solids_mass, dtype=float)
    _require(masses.shape == (16,) and np.all(np.isfinite(masses)) and np.all(masses > 0.0), "床层容量非有限或非正")
    _require(volumes.shape == (16,) and np.all(np.isfinite(volumes)) and np.all(volumes > 0.0), "自由空间体积非有限或非正")
    _require(hover.shape == (16, 7) and absent.shape == (16, 7), "活动掩码形状错误")
    probe = {
        "elapsed_s": time.monotonic() - t0, "t_ad_k": float(equilibrium.temperature), "t_init_k": initial_temperature_k(float(equilibrium.temperature)),
        "d_bar_m": float(d_bar), "d_sv_m": float(d_sv), "geldart": group, "rho_p_kg_m3": float(rho_p),
        "bed_intervals": int(intervals), "substeps": len(substeps), "feed_to_suspension": float(share),
        "solids_mass_kg": masses.tolist(), "volumes_m3": volumes.tolist(),
        "hover": hover.tolist(), "free_absent": absent.tolist(), "ejection_mass_flow": float(ejection.mass_flow),
        "trajectory_summary": {k: trajectory[k] for k in ("max_segments", "max_time_s", "p99_time_s") if k in trajectory},
    }
    _write("probe.json", probe)
    return probe, fractions, d_bar, d_sv, masses, volumes, hover, absent
def _board(copy, parent, parent_frozen, fine, probe, fractions, masses, volumes, hover, absent):
    ns = len(parent.bed_gas_mol_s[0, 0]); n_bed, n_free, nc = 16, 16, int(fine.diameters_m.size)
    _require(fine.n_bed == n_bed and fine.n_free == n_free and nc == 7, "细网格格数或粒级数不符")
    _require(len(probe["solids_mass_kg"]) == n_bed and len(probe["volumes_m3"]) == n_free, "探查输出长度不符")
    pstub = type("C", (), {"n_free": 8, "free_cell_m": parent_frozen.freeboard_height_m, "bed_diameter_m": parent_frozen.bed_diameter_m, "free_diameter_m": parent_frozen.freeboard_diameter_m})()
    pvol = np.asarray(_free_volume(pstub), dtype=float)
    for i in range(8):
        _require(abs(volumes[2 * i] + volumes[2 * i + 1] - pvol[i]) <= 1e-12 * max(abs(pvol[i]), 1e-15), f"自由空间父子体积不配对 i={i}")
    mapped = ReactorState(
        np.zeros((n_bed, 2, ns)), np.zeros((n_free, ns)),
        _extend_temp(parent.bed_temperature_k, n_bed), _extend_temp(parent.freeboard_temperature_k, n_free),
        _alloc_bed(parent.bed_char_kg, masses), np.zeros((n_free, nc)), np.zeros((n_free, nc)),
        np.zeros((n_free, nc)), np.zeros((n_free, nc)),
    )
    mapped.bed_gas_mol_s, mapped.freeboard_gas_mol_s = _extend_gas(parent.bed_gas_mol_s, parent.freeboard_gas_mol_s, n_bed, n_free, ns)
    mapped.freeboard_char_free_kg, mapped.freeboard_char_hover_kg, d1 = _alloc_free(
        parent.freeboard_char_free_kg, parent.freeboard_char_hover_kg, absent, hover, volumes, "char")
    mapped.freeboard_ash_free_kg, mapped.freeboard_ash_hover_kg, d2 = _alloc_free(
        parent.freeboard_ash_free_kg, parent.freeboard_ash_hover_kg, absent, hover, volumes, "ash")
    _write("mapping_diagnostics.json", d1 | d2)
    return mapped, d1 | d2
def _raise_o2(state, frozen):
    x = pack_state(state, frozen); slots = unknown_slots(frozen); log = []
    for slot in slots:
        if slot.kind == "gas_outflow" and slot.species == "O2" and float(x[slot.index]) < 1e-24:
            old = float(x[slot.index]); x[slot.index] = 1e-24
            log.append({"slot": slot.name, "old": old, "lift": 1e-24 - old, "exact_zero": old == 0.0})
    _require(len(log) == 28, f"O2 下界槽位应为 28，实际 {len(log)}")
    _require(sum(1 for item in log if item["exact_zero"]) == 16, "O2 精确零槽位应为 16")
    return unpack_state(x, frozen), {"count": len(log), "exact_zero": 16, "slots": log}
def _probe_obs(values, slots, blocks):
    norm = _normalize(values, blocks)
    k7 = [slot.index for slot in slots if slot.zone == "freeboard" and slot.kind == "ash" and slot.phase == "free" and slot.size_class == 6]
    kv = norm[k7]; l2 = float(np.linalg.norm(kv)); imax = int(np.argmax(np.abs(kv)))
    cells = sorted({slots[i].balance_index for i in k7})
    en = {slot.balance_index: slot.index for slot in slots if slot.zone == "freeboard" and slot.kind == "temperature"}
    energy = {str(c): float(norm[en[c]]) for c in cells if c in en}; ec = max(energy, key=lambda c: abs(energy[c])) if energy else None
    total = float(np.sum(norm ** 2)); largest = int(np.argmax(np.abs(norm)))
    return {"k7_free_ash_norm_l2": l2, "k7_max_abs_component": float(kv[imax]), "k7_max_abs_slot": slots[k7[imax]].name,
            "k7_merit_sq_share": float(np.sum(kv ** 2) / total) if total > 0.0 else 0.0,
            "cell_energy_norm": {"max_abs": energy.get(ec) if ec is not None else None, "max_cell": int(ec) if ec is not None else None, "cells": energy},
            "max_abs_residual_slot": slots[largest].name, "max_abs_residual_norm": float(norm[largest]), "merit_sq_total": total}
def _pick_accept(trials, merit):
    acc = next((t for t in trials if t.get("accepted")), None)
    return acc, bool(acc is not None and acc.get("merit") is not None and acc["merit"] < merit)
def _probe_f1(copy, raised, f0, refs):
    reaction, redirect = driver.solid_feedback(raised, f0.frozen); bed_return, _ash_out, fuel_out = redirect_feedback("A", redirect); f0f = f0.frozen
    t0 = time.monotonic(); pre = precalculate(str(copy), "1", raised, reaction_solid_kg_s=reaction,
        previous_drain_kg_s=float(f0f.drain_ash_kg_s + np.sum(f0f.drain_char_kg_s)), previous_fuel_return_kg_s=float(np.sum(f0f.fuel_down_free_kg_s[-1])),
        previous_release=f0.solid_context.released, adiabatic=False, iteration=1, consistency=False, solver=SolverConfig(),
        redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out, previous_fine_share=float(f0f.bed_ash_fine_share),
        fly_ash_fraction=1.0, bed_exchange_factor=1.0, wall_kw_bed_ratio=1.0, r8_rate_scale=1.0)
    elapsed = time.monotonic() - t0; frozen, state = pre.frozen, pre.state; x = pack_state(state, frozen); slots = unknown_slots(frozen); cfg = SolverConfig()
    n_ref, m_ref, q_ref = refs; blocks = driver._blocks(frozen, *refs); m_tot = float(frozen.geometric_mass_kg.sum()); transform = build_transform(slots, x, n_ref)
    rule = build_rule(slots, frozen, transform, tau=float(cfg.stock_roundoff_relative) * m_tot, tau_n=float(cfg.stock_roundoff_relative) * n_ref)
    scales = transform.scaled(driver._scales(frozen, n_ref, m_tot)); layout = jacobian_layout(slots, frozen); y = np.asarray(transform.from_x(x), dtype=float)
    def evaluate(values): return evaluate_residual(values, frozen).values
    base, status, reason = _at(y, evaluate, rule.trial, transform)
    info = {"f1_precalc_elapsed_s": elapsed, "cell_division": pre.reported.get("cell_division"), "n_unknown": len(x),
            "slot_names_sha": __import__("hashlib").sha256("\n".join(s.name for s in slots).encode()).hexdigest(), "fuel_feed_balance_index": frozen.fuel_feed_index(),
            "secondary_balance_index": int(frozen.secondary_balance_index), "masks": {"hover_sum": int(np.sum(frozen.hover)), "free_absent_sum": int(np.sum(frozen.free_absent))},
            "frozen_shapes": {"bed_mass": list(frozen.geometric_mass_kg.shape), "class": frozen.n_class}}
    if status != "ok": return pre, {"passed": False, "status": "base_not_ok", "reason": reason, **info}, None
    merit = normalized_merit(base, blocks); start_obs = _probe_obs(base, slots, blocks); start_obs["o2_boundary_rejections"] = 0
    try:
        matrix, stats = _grouped_jacobian(y, base, evaluate, scales, rule.trial, layout, transform=transform); step = _newton_step(matrix, base, y, scales, blocks)
    except Exception as exc:
        return pre, {"passed": False, "status": "jacobian_or_step_failed", "reason": f"{type(exc).__name__}: {exc}", "start": start_obs, **info}, None
    trials, accepted = [], None
    for i in range(int(cfg.damping_index_limit) + 1):
        point = y + step / (2.0 ** i); vals, st, rsn = _at(point, evaluate, rule.trial, transform); tm = normalized_merit(vals, blocks) if st == "ok" else None
        trials.append({"i": i, "step": float(2.0 ** (-i)), "status": st, "reason": rsn, "merit": tm, "accepted": False})
        if st == "ok" and tm < merit: trials[-1]["accepted"] = True; accepted = (vals, tm, i); break
    acc, passed = _pick_accept(trials, merit); o2_rej = sum(1 for t in trials if t["status"] != "ok" and ("s < 0" in str(t["reason"]) or "O2" in str(t["reason"])))
    reasons = {}
    for t in trials:
        if t["status"] != "ok":
            key = "s<0" if "s < 0" in str(t["reason"]) else ("domain" if t["status"] == "domain" else "reject"); reasons[key] = reasons.get(key, 0) + 1
    end_obs = _probe_obs(accepted[0], slots, blocks) if accepted else None
    if end_obs is not None:
        end_obs["o2_boundary_rejections"] = o2_rej; end_obs["k7_change"] = "reduce" if end_obs["k7_free_ash_norm_l2"] < start_obs["k7_free_ash_norm_l2"] else ("increase" if end_obs["k7_free_ash_norm_l2"] > start_obs["k7_free_ash_norm_l2"] else "unchanged")
    info.update({"passed": passed, "status": "PASS" if passed else "NO_ACCEPTED_STEP", "start_merit": merit, "accepted": {"i": accepted[2], "step": float(2.0 ** (-accepted[2])), "merit": accepted[1]} if accepted else None,
                 "trials": trials, "reject_reason_counts": reasons, "o2_boundary_rejections_total": o2_rej, "start": start_obs, "accepted_obs": end_obs, "jacobian_stats": stats,
                 "step_norm": float(np.linalg.norm(step / scales)), "step_max": {"slot": slots[int(np.argmax(np.abs(step / scales)))].name, "value": float(np.max(np.abs(step / scales)))}})
    return pre, info, (accepted, slots, blocks, y, step)
def _start_precalc(copy, mapped):
    t0 = time.monotonic()
    pre = precalculate(str(copy), "1", mapped, reaction_solid_kg_s=np.zeros(16), previous_drain_kg_s=0.0, previous_fuel_return_kg_s=0.0, previous_release=None, adiabatic=False, iteration=1, consistency=False, solver=SolverConfig(), redirected_return_kg_s=0.0, redirected_fuel_out_kg_s=0.0, previous_fine_share=None, fly_ash_fraction=1.0, bed_exchange_factor=1.0, wall_kw_bed_ratio=1.0, r8_rate_scale=1.0)
    return pre, time.monotonic() - t0
def main() -> int:
    prior = 0.0
    for path in sorted(OUT.glob("stage_c_run_attempt*.json")):
        try: prior += float(json.loads(path.read_text(encoding="utf-8")).get("elapsed_s", 0.0))
        except Exception: pass
    core_started = time.monotonic(); remaining = max(0.1, LIMIT - prior); deadline = core_started + remaining
    prior_precalc = 6 if "--cold-start" in sys.argv else (2 if "--o2floor" in sys.argv else 0)
    evidence = {"status": "ENUM", "started_mono": core_started, "limit_s": LIMIT, "prior_elapsed_s": prior, "stages": {}, "formal_runs": 0, "production_precalc": 0, "first_run_precalc_used": prior_precalc}
    def expire(signum, frame): raise _Timeout()
    old_sig = signal.signal(signal.SIGALRM, expire)
    signal.setitimer(signal.ITIMER_REAL, remaining)
    try:
        rows, copy = _prepare_case()
        evidence["inputs"] = rows; evidence["s16_case_sha256"] = _sha(copy)
        if "--o2floor" in sys.argv:
            first = SCRATCH / "s16" / "stage_c_run.json"
            _require(first.is_file() and json.loads(first.read_text(encoding="utf-8")).get("s16_case_sha256") == _sha(copy), "首轮证据缺失或 S16 副本哈希不一致")
            _require((SCRATCH / "s16" / "probe.json").is_file(), "首轮探查文件缺失")
        if "--cold-start" in sys.argv:
            first = SCRATCH / "s16" / "stage_c_run.json"
            _require(first.is_file() and json.loads(first.read_text(encoding="utf-8")).get("s16_case_sha256") == _sha(copy), "首轮证据缺失或 S16 副本哈希不一致")
            fine = _load(copy, "1", SolverConfig())
            _require(fine.n_bed == 16 and fine.n_free == 16 and _fuel_feed_balance_index(fine) == 14, "S16 冷启动网格或进料格不符")
            calls = []; original_precalc = driver.precalculate
            def counted(*args, **kwargs):
                evidence["production_precalc"] += 1
                if evidence["production_precalc"] > MAX_PRECALC: raise PrecalcError("PRECALC_LIMIT")
                st = time.monotonic(); out = original_precalc(*args, **kwargs)
                calls.append({"n": evidence["production_precalc"], "iteration": kwargs.get("iteration"), "consistency": kwargs.get("consistency"), "elapsed_s": time.monotonic() - st})
                evidence["precalc_calls"] = calls
                _write("progress.json", {"production_precalc": evidence["production_precalc"], "formal_runs": evidence["formal_runs"], "remaining_s": max(0.0, deadline - time.monotonic())})
                return out
            driver.precalculate = counted; evidence["formal_runs"] = 1
            try:
                result = driver.solve_case(str(copy), "1", adiabatic=False, deadline=lambda: time.monotonic() >= deadline, config=SolverConfig(), artifact_dir=str(OUT), restart=None, nested_start=None)
            except (driver.SolveTimeout, PrecalcError, _Timeout) as exc:
                result = driver.SolveResult("TIMEOUT" if isinstance(exc, _Timeout) else "PRECALC_STOP", str(exc))
            finally:
                driver.precalculate = original_precalc
            record = driver_report.convert({
                "name": "S16", "change": "cell 数加倍（16+16，ADR 0039 §2）；默认标准冷启动一次求解", "source": "ADR 0064 §4.5（目标所有者批准）",
                "status": result.status, "reason": result.reason, "rounds": result.rounds, "iterations": result.iterations,
                "elapsed_s": time.monotonic() - core_started, "ratios": result.ratios, "balance": result.balance,
                "nonnegative": result.nonnegative, "measurements": result.measurements, "diagnostics": result.diagnostics})
            _write("run.json", record)
            initial = (result.diagnostics or {}).get("initial") or {}
            evidence.update({"status": result.status, "cold_start": True, "reason": result.reason, "rounds": result.rounds, "iterations": result.iterations,
                             "initial": {"loops": len(initial.get("loops") or []), "note": initial.get("note"), "phi_init": initial.get("phi_init"), "phi": initial.get("phi")},
                             "measurements": result.measurements, "balance": result.balance, "ratios": result.ratios,
                             "terminal_checks": {"converged": result.status == "CONVERGED", "nonnegative": result.nonnegative, "balance_ok": (result.balance or {}).get("ok"), "heat_relative": (result.balance or {}).get("heat_relative"), "ratios": result.ratios},
                             "elapsed_s": time.monotonic() - core_started, "cumulative_precalc": 6 + evidence["production_precalc"],
                             "stages": {"formal": {"precalc_calls": calls, "rounds": len((result.diagnostics or {}).get("rounds", []) or [])}}})
            print(json.dumps({"status": evidence["status"], "reason": result.reason, "rounds": result.rounds, "iterations": result.iterations, "elapsed_s": evidence["elapsed_s"], "production_precalc": evidence["production_precalc"]}, ensure_ascii=False))
            return 0 if result.status == "CONVERGED" else 1
        parent, parent_frozen, parent_release = _load_parent()
        fine = _load(copy, "1", SolverConfig())
        _require(_fuel_feed_balance_index(fine) == 14, "S16 fuel_feed_balance_index 不是 14")
        fractions = np.asarray(parent.bed_char_kg, dtype=float).sum(axis=0); fractions = fractions / float(fractions.sum())
        probe_src = (SCRATCH / "s16" / "probe.json") if "--o2floor" in sys.argv else (OUT / "probe.json")
        if ("--resume-probe" in sys.argv or "--o2floor" in sys.argv) and probe_src.is_file():
            probe = json.loads(probe_src.read_text(encoding="utf-8")); evidence["probe_resumed"] = True
            masses = np.asarray(probe["solids_mass_kg"], dtype=float); volumes = np.asarray(probe["volumes_m3"], dtype=float)
            hover = np.asarray(probe["hover"], dtype=bool); absent = np.asarray(probe["free_absent"], dtype=bool)
            d_bar, d_sv = float(probe["d_bar_m"]), float(probe["d_sv_m"])
        else:
            probe, fractions, d_bar, d_sv, masses, volumes, hover, absent = _probe(copy, parent, fine)
        evidence["stages"]["probe"] = probe
        mapped, diag = _board(copy, parent, parent_frozen, fine, probe, fractions, masses, volumes, hover, absent)
        _write("mapped_state_summary.json", {"bed_char_sum": float(mapped.bed_char_kg.sum()), "max_fine_vol_ratio": float(np.max((mapped.freeboard_char_free_kg.sum(axis=1) + mapped.freeboard_char_hover_kg.sum(axis=1) + mapped.freeboard_ash_free_kg.sum(axis=1) + mapped.freeboard_ash_hover_kg.sum(axis=1)) / probe["rho_p_kg_m3"] / volumes))})
        pre, pre_s = _start_precalc(copy, mapped)
        evidence["production_precalc"] = 1
        evidence["stages"]["start_precalc"] = {"elapsed_s": pre_s, "cell_division": pre.reported.get("cell_division"), "bottom_residual_kg_s": float(pre.bottom_residual_kg_s), "fuel_feed_balance_index": pre.frozen.fuel_feed_index(), "ash_balance": pre.reported.get("ash_balance")}
        frozen_init, release_init = pre.frozen, pre.solid_context.released
        _require(frozen_init.fuel_feed_index() == 14 and pre.reported.get("cell_division") == "16×0.075 m + 16×0.14375 m", "细网格冻结量格号或 cell_division 不符")
        x_rt = pack_state(mapped, frozen_init); back = unpack_state(x_rt, frozen_init)
        rt = {}
        for name in ("bed_char_kg", "freeboard_char_free_kg", "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg"):
            ok, worst = _rel_ok(getattr(mapped, name), getattr(back, name), 1e-15); rt[name] = {"ok": ok, "worst_rel": worst}
            _require(ok, f"打包往返丢量 {name} worst={worst}")
        evidence["stages"]["pack_roundtrip"] = rt
        temp_ok, _ = _rel_ok(mapped.bed_temperature_k, np.repeat(parent.bed_temperature_k, 2), 1e-15, 0.0)
        free_t_ok, _ = _rel_ok(mapped.freeboard_temperature_k, np.repeat(parent.freeboard_temperature_k, 2), 1e-15, 0.0)
        gas_ok, gw = _rel_ok(mapped.bed_gas_mol_s[0::2], parent.bed_gas_mol_s, 1e-15); fgas_ok, fgw = _rel_ok(mapped.freeboard_gas_mol_s[0::2], parent.freeboard_gas_mol_s, 1e-15)
        _require(temp_ok and free_t_ok and gas_ok and fgas_ok, f"直接映射气相/温度不守恒 {gw}/{fgw}")
        bc_ok, bcw = _rel_ok(mapped.bed_char_kg[0::2] + mapped.bed_char_kg[1::2], parent.bed_char_kg, 1e-15)
        fc_ok, fcw = _rel_ok(mapped.freeboard_char_free_kg[0::2] + mapped.freeboard_char_free_kg[1::2] + mapped.freeboard_char_hover_kg[0::2] + mapped.freeboard_char_hover_kg[1::2], parent.freeboard_char_free_kg + parent.freeboard_char_hover_kg, 1e-15)
        fa_ok, faw = _rel_ok(mapped.freeboard_ash_free_kg[0::2] + mapped.freeboard_ash_free_kg[1::2] + mapped.freeboard_ash_hover_kg[0::2] + mapped.freeboard_ash_hover_kg[1::2], parent.freeboard_ash_free_kg + parent.freeboard_ash_hover_kg, 1e-15)
        _require(bc_ok and fc_ok and fa_ok, f"固相映射不守恒 {bcw}/{fcw}/{faw}")
        inert = frozen_init.geometric_mass_kg - mapped.bed_char_kg.sum(axis=1) - frozen_init.fuel_bed_kg.sum(axis=1)
        _require(np.all(np.isfinite(mapped.bed_gas_mol_s)) and np.all(np.isfinite(mapped.freeboard_gas_mol_s)), "状态非有限")
        _require(np.all(mapped.bed_char_kg >= 0.0) and np.all(mapped.freeboard_char_free_kg >= 0.0) and np.all(mapped.freeboard_char_hover_kg >= 0.0) and np.all(mapped.freeboard_ash_free_kg >= 0.0) and np.all(mapped.freeboard_ash_hover_kg >= 0.0), "映射库存为负")
        _require(np.all(inert >= 0.0), "负惰性库存")
        ash = pre.reported.get("ash_balance") or {}
        _require(float(ash.get("E0", -1)) <= float(ash.get("target", -2)) <= float(ash.get("E1", -3)), "灰平衡括号不成立")
        res = evaluate_residual(x_rt, frozen_init)
        _require(np.all(np.isfinite(res.values)), "起点残差非有限")
        refs = driver._references(assemble_case(str(CASE), "1").physical)
        blocks = driver._blocks(frozen_init, *refs)
        evidence["stages"]["launch_gate"] = {
            "passed": True, "dims": {"n_bed": frozen_init.n_bed, "n_free": frozen_init.n_freeboard, "n_class": frozen_init.n_class, "n_species": len(parent.bed_gas_mol_s[0, 0])},
            "shapes": {"bed_gas": list(mapped.bed_gas_mol_s.shape), "free_gas": list(mapped.freeboard_gas_mol_s.shape), "solids": [list(getattr(mapped, n).shape for n in ("bed_char_kg",))[0]], "fuel_feed_balance_index": frozen_init.fuel_feed_index(), "secondary_balance_index": int(frozen_init.secondary_balance_index), "cell_division": pre.reported.get("cell_division")},
            "conservation": {"bed_char_worst": bcw, "free_char_worst": fcw, "free_ash_worst": faw, "gas_worst": gw, "free_gas_worst": fgw},
            "inert_min_kg": float(inert.min()), "ash_balance": ash, "initial_residual_norm": block_ratios(res.values, blocks), "initial_residual_max": float(np.max(np.abs(res.values))),
            "mapping_diagnostics": diag,
        }
        if "--probe-only" in sys.argv:
            evidence["status"] = "PROBE_OK"; return 0
        formal_state, formal_frozen, formal_release = mapped, frozen_init, release_init
        f1pre = None
        if "--o2floor" in sys.argv:
            raised, lift_log = _raise_o2(mapped, frozen_init)
            _write("o2_lift.json", lift_log); evidence["stages"]["o2_lift"] = {"count": lift_log["count"], "exact_zero": lift_log["exact_zero"], "total_lift": float(sum(x["lift"] for x in lift_log["slots"]))}
            f0, f0_s = _start_precalc(copy, raised); evidence["production_precalc"] += 1; evidence["stages"]["f0_precalc"] = {"elapsed_s": f0_s, "cell_division": f0.reported.get("cell_division"), "bottom_residual_kg_s": float(f0.bottom_residual_kg_s), "fuel_feed_balance_index": f0.frozen.fuel_feed_index(), "ash_balance": f0.reported.get("ash_balance")}
            _require(f0.frozen.fuel_feed_index() == 14 and f0.reported.get("cell_division") == "16×0.075 m + 16×0.14375 m", "F0 格号或 cell_division 不符")
            f1pre, probe_info, _accepted_pack = _probe_f1(copy, raised, f0, refs); evidence["production_precalc"] += 1
            probe_info["f0_precalc_elapsed_s"] = f0_s; probe_info["o2_lift"] = {"count": lift_log["count"], "exact_zero": lift_log["exact_zero"]}
            _write("o2_probe.json", probe_info); evidence["stages"]["o2_probe"] = probe_info
            if not probe_info["passed"]:
                evidence["status"] = "PROBE_FAILED"; evidence["reason"] = probe_info.get("status", "")
                print(json.dumps({"status": "PROBE_FAILED", "reason": probe_info.get("status"), "formal_runs": 0, "production_precalc": evidence["production_precalc"]}, ensure_ascii=False)); return 2
            formal_state, formal_frozen, formal_release = raised, f0.frozen, f0.solid_context.released
        cfg = SolverConfig()
        calls = []
        original_precalc = driver.precalculate
        def counted(*args, **kwargs):
            evidence["production_precalc"] += 1
            evidence["cumulative_precalc"] = prior_precalc + evidence["production_precalc"]
            if evidence["cumulative_precalc"] > MAX_PRECALC: raise PrecalcError("PRECALC_LIMIT")
            st = time.monotonic()
            out = original_precalc(*args, **kwargs)
            calls.append({"n": evidence["production_precalc"], "iteration": kwargs.get("iteration"), "consistency": kwargs.get("consistency"), "elapsed_s": time.monotonic() - st})
            evidence["precalc_calls"] = calls
            _write("progress.json", {"production_precalc": evidence["production_precalc"], "formal_runs": evidence["formal_runs"], "remaining_s": max(0.0, deadline - time.monotonic())})
            return out
        driver.precalculate = counted
        evidence["formal_runs"] = 1
        try:
            result = driver.solve_case(str(copy), "1", adiabatic=False, deadline=lambda: time.monotonic() >= deadline, config=cfg, artifact_dir=str(OUT), nested_start=(formal_state, formal_frozen, formal_release))
        except (driver.SolveTimeout, PrecalcError, _Timeout) as exc:
            result = driver.SolveResult("TIMEOUT" if isinstance(exc, _Timeout) else "PRECALC_STOP", str(exc))
        finally:
            driver.precalculate = original_precalc
        record = driver_report.convert({
            "name": "S16", "change": "cell 数加倍（16+16，ADR 0039 §2）；守恒嵌套初值一次求解", "source": "ADR 0064（accepted）",
            "status": result.status, "reason": result.reason, "rounds": result.rounds, "iterations": result.iterations,
            "elapsed_s": time.monotonic() - core_started, "ratios": result.ratios, "balance": result.balance,
            "nonnegative": result.nonnegative, "measurements": result.measurements, "diagnostics": result.diagnostics})
        _write("run.json", record)
        evidence["status"] = "CONVERGED" if result.status == "CONVERGED" else result.status
        evidence["result_status"] = result.status; evidence["reason"] = result.reason
        evidence["rounds"] = result.rounds; evidence["iterations"] = result.iterations
        evidence["measurements"] = result.measurements; evidence["balance"] = result.balance; evidence["ratios"] = result.ratios
        evidence["terminal_checks"] = {"converged": result.status == "CONVERGED", "nonnegative": result.nonnegative, "balance_ok": (result.balance or {}).get("ok"), "heat_relative": (result.balance or {}).get("heat_relative"), "ratios": result.ratios}
        evidence["elapsed_s"] = time.monotonic() - core_started
        evidence["cumulative_precalc"] = prior_precalc + evidence["production_precalc"]
        evidence["stages"]["formal"] = {"elapsed_s": evidence["elapsed_s"] - probe["elapsed_s"] - pre_s, "precalc_calls": calls, "rounds": len((result.diagnostics or {}).get("rounds", []) or [])}
        if f1pre is not None and result.status != "CONVERGED" and (OUT / "frozen.pkl").is_file():
            sf = pickle.loads((OUT / "frozen.pkl").read_bytes())
            evidence["stages"]["probe_post_check"] = {"masks_equal": bool(np.array_equal(sf.hover, f1pre.frozen.hover) and np.array_equal(sf.free_absent, f1pre.frozen.free_absent)), "fuel_index_equal": sf.fuel_feed_index() == 14, "secondary_equal": int(sf.secondary_balance_index) == 13, "slots_len": len(unknown_slots(sf))}
        print(json.dumps({"status": evidence["status"], "reason": result.reason, "rounds": result.rounds, "iterations": result.iterations, "elapsed_s": evidence["elapsed_s"], "production_precalc": evidence["production_precalc"], "cumulative_precalc": evidence["cumulative_precalc"]}, ensure_ascii=False))
        return 0 if result.status == "CONVERGED" else 1
    except _Timeout:
        evidence["status"] = "TIMEOUT"; evidence["elapsed_s"] = time.monotonic() - core_started; evidence["cumulative_elapsed_s"] = prior + evidence["elapsed_s"]
        print("TIMEOUT", json.dumps(evidence, ensure_ascii=False)); return 4
    except Exception as exc:
        evidence["status"] = evidence.get("status", "INIT_FAILED") if evidence.get("formal_runs", 0) else "INIT_FAILED"
        evidence["error"] = f"{type(exc).__name__}: {exc}"; evidence["elapsed_s"] = time.monotonic() - core_started; evidence["cumulative_elapsed_s"] = prior + evidence["elapsed_s"]
        print("INIT_FAILED", evidence["error"], flush=True); return 3
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0); signal.signal(signal.SIGALRM, old_sig)
        evidence["elapsed_s"] = time.monotonic() - core_started; evidence["cumulative_elapsed_s"] = prior + evidence["elapsed_s"]; evidence["cumulative_precalc"] = prior_precalc + evidence["production_precalc"]
        _write("stage_c_run.json", evidence)
if __name__ == "__main__":
    raise SystemExit(main())
