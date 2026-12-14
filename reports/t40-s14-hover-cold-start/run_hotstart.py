"""T40 第二次运行：同工况 A → C 收敛态热启动的 S14（闭合 C）。保留（可复现）。
求解手段（ADR 0062，proposed）：(a) 已收敛 A 态剥离悬停槽位后映射为 C 态作 ``restart``；(b) O₂ 初值下界
1e-24 mol/s（复用 ADR 0060 第 2 项，只留在本文件）。不改残差、动力学、灰闭合、收敛门与有效域。``--precheck``
只做启动前预检；不带参数时预检通过后跑一次全炉求解。硬墙钟 28 800 s，单次，失败即停。
"""
from __future__ import annotations
import dataclasses, hashlib, json, pickle, signal, sys, time
from dataclasses import replace
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402
from hamel.cases import assemble  # noqa: E402
from hamel.solver import driver, newton, precalc, sensitivity, vector  # noqa: E402
from tools import campaign, driver_report  # noqa: E402
CASE, SRC, OUT = (ROOT / "data" / "cases" / "vtt_pressurized.json",
                  ROOT / ".scratch" / "t35" / "1x", ROOT / ".scratch" / "t40-hotstart")
EXPECT = {"state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
          "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
          "release.pkl": "86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c"}
LIMIT, ROUNDS, FLOOR = 28800.0, 26, 1e-24
class _Timeout(BaseException):
    """进程级硬墙钟。继承 BaseException，``except Exception`` 吞不掉（同 tools.campaign）。"""

def _expire(signum, frame):  # 只是把信号翻成异常，交给下面的捕获
    raise _Timeout()

def _positive_o2(state, frozen, floor=FLOOR):
    """ADR 0060 第 2 项：只把低于 floor 的 O₂ 出流抬到 floor，给幂变量正起点。不动方程。"""
    values, names = vector.pack_state(state, frozen), []
    for slot in vector.unknown_slots(frozen):
        if slot.kind == "gas_outflow" and slot.species == "O2" and values[slot.index] < floor:
            values[slot.index] = floor
            names.append(slot.name)
    return vector.unpack_state(values, frozen), names

def _no_hover(state, frozen):
    """ADR 0062 第 (a) 项：闭合 C 的无悬停冻结量与状态。只改不存在的悬停槽位与生成量。"""
    g = dataclasses.replace(
        frozen, hover_closure="C", hover=0.0 * frozen.hover,
        char_gen_hover_kg_s=0.0 * frozen.char_gen_hover_kg_s, ash_gen_hover_kg_s=0.0 * frozen.ash_gen_hover_kg_s,
        char_gen_free_kg_s=frozen.char_gen_free_kg_s + frozen.char_gen_hover_kg_s,
        ash_gen_free_kg_s=frozen.ash_gen_free_kg_s + frozen.ash_gen_hover_kg_s,
        drift_hover_per_s=0.0 * frozen.drift_hover_per_s, drift_free_per_s=0.0 * frozen.drift_free_per_s,
        ejection_to_free=np.ones_like(frozen.ejection_to_free), ejection_to_hover=0.0 * frozen.ejection_to_hover)
    return dataclasses.replace(state, freeboard_char_hover_kg=0.0 * state.freeboard_char_hover_kg,
                               freeboard_ash_hover_kg=0.0 * state.freeboard_ash_hover_kg), g

def _domain(state, frozen, bottom_kg_s: float, m_ref: float) -> dict:
    """ADR 0009／0012 的有效域：床底残差、下行流、床格惰性物、有限性。"""
    inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    relative = abs(float(bottom_kg_s)) / m_ref
    return {"bottom_relative": relative, "bottom_ok": relative <= 1.0e-6,
            "m_dot_ab_min_kg_s": float(np.min(frozen.m_dot_ab_kg_s)), "m_dot_ab_ok": bool(np.all(frozen.m_dot_ab_kg_s >= 0.0)),
            "inert_min_kg": float(np.min(inert)), "inert_ok": bool(np.all(inert >= 0.0)),
            "finite_ok": bool(np.all(np.isfinite(vector.pack_state(state, frozen))))}

def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True); hashes, missing = {}, []
    for name in ("state.npz", "frozen.pkl", "release.pkl"):
        hashes[name] = hashlib.sha256((SRC / name).read_bytes()).hexdigest() if (SRC / name).is_file() else None
        if name in EXPECT and hashes[name] != EXPECT[name]:
            missing.append(f"{name} {'缺失' if hashes[name] is None else '哈希不符'}")
    if missing:
        print("BLOCKED_MISSING_SNAPSHOT:", "; ".join(missing), flush=True); return 2
    frozen, release = pickle.load((SRC / "frozen.pkl").open("rb")), pickle.load((SRC / "release.pkl").open("rb"))
    base = vector.unpack_state(np.load(SRC / "state.npz")["x"], frozen)
    dropped = {"hover_char_kg": float(base.freeboard_char_hover_kg.sum()), "hover_ash_kg": float(base.freeboard_ash_hover_kg.sum()),
               "char_gen_hover_kg_s": float(frozen.char_gen_hover_kg_s.sum()), "ash_gen_hover_kg_s": float(frozen.ash_gen_hover_kg_s.sum())}  # 悬停存量与生成量
    s_c, g_c = _no_hover(base, frozen)
    s_c, nudged = _positive_o2(s_c, g_c)
    config = replace(campaign.config_for("S14"), outer_round_limit=ROUNDS, wall_timeout_s=LIMIT)
    _n_ref, m_ref, _q_ref = driver._references(assemble.assemble_case(str(CASE), "1").physical)
    reaction, redirect = driver.solid_feedback(s_c, g_c)
    bed_return, _ash_out, fuel_out = sensitivity.redirect_feedback("C", redirect)
    pre = precalc.precalculate(
        str(CASE), "1", s_c, reaction_solid_kg_s=reaction,
        previous_drain_kg_s=float(g_c.drain_ash_kg_s + np.sum(g_c.drain_char_kg_s)),
        previous_fuel_return_kg_s=float(np.sum(g_c.fuel_down_free_kg_s[-1])), previous_release=release,
        adiabatic=False, iteration=1, consistency=False, solver=config, redirected_return_kg_s=bed_return,
        redirected_fuel_out_kg_s=fuel_out, previous_fine_share=float(g_c.bed_ash_fine_share), fly_ash_fraction=1.0)
    balance = dict(pre.reported.get("ash_balance") or {})
    domain = _domain(pre.state, pre.frozen, pre.bottom_residual_kg_s, m_ref)
    precheck = {"n_unknown": len(vector.unknown_slots(g_c)), "hover_slots": int(g_c.hover.sum()), "ash": balance,
                "o2_slots_nudged": len(nudged), "o2_slot_names": nudged, "w_f": balance.get("w"), "dropped": dropped,
                "ash_window_ok": bool(balance.get("E0", 0.0) <= balance.get("target", -1.0) <= balance.get("E1", 0.0)),
                "fine_share": float(pre.frozen.bed_ash_fine_share), "domain": domain, "input_hashes": hashes,
                "config": {"hover_closure": config.hover_closure, "outer_round_limit": config.outer_round_limit,
                           "wall_timeout_s": config.wall_timeout_s}}
    precheck["passed"] = bool(precheck["n_unknown"] == 496 and precheck["hover_slots"] == 0 and precheck["ash_window_ok"] and
                              precheck["w_f"] is not None and all(domain[k] for k in ("bottom_ok", "m_dot_ab_ok", "inert_ok", "finite_ok")))
    (OUT / "precheck.json").write_text(json.dumps(precheck, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("precheck", json.dumps({k: precheck[k] for k in ("passed", "n_unknown", "hover_slots", "o2_slots_nudged")}),
          "ash", json.dumps(balance, ensure_ascii=False), flush=True)
    if not precheck["passed"] or "--precheck" in sys.argv:
        return 0 if precheck["passed"] else 3
    started, end = time.monotonic(), time.monotonic() + LIMIT
    previous = signal.signal(signal.SIGALRM, _expire); signal.setitimer(signal.ITIMER_REAL, LIMIT + 0.05)
    try:
        try:
            result = driver.solve_case(str(CASE), "1", adiabatic=False, deadline=lambda: time.monotonic() >= end,
                                       config=config, artifact_dir=str(OUT), restart=(s_c, g_c, release))
        except (newton.SolveTimeout, _Timeout):
            result = driver.SolveResult("TIMEOUT", f"运行超过墙钟上限 {LIMIT:.0f} s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0)
        signal.signal(signal.SIGALRM, previous)
    record = driver_report.convert({
        "name": "S14", "change": "悬停样本计为出口带出（同工况 A → C 收敛态热启动）",
        "source": "ADR 0026 第 6 项；ADR 0038；ADR 0062（proposed）", "status": result.status,
        "reason": result.reason, "rounds": result.rounds, "iterations": result.iterations,
        "elapsed_s": time.monotonic() - started, "ratios": result.ratios, "balance": result.balance,
        "nonnegative": result.nonnegative, "measurements": result.measurements, "diagnostics": result.diagnostics})
    record["restart"] = {"source": str(SRC.relative_to(ROOT)), "o2_floor_mol_s": FLOOR, "o2_slots_nudged": len(nudged),
                         "o2_slot_names": nudged, "input_hashes": hashes, "precheck_passed": True, "dropped": dropped}
    tmp = OUT / "run.json.tmp"; tmp.write_text(json.dumps(record, ensure_ascii=False) + "\n", encoding="utf-8"); tmp.replace(OUT / "run.json")
    print(result.status, result.rounds, result.iterations, f"{record['elapsed_s']:.1f}s", flush=True)
    return 0 if result.status == "CONVERGED" else 1
if __name__ == "__main__":
    raise SystemExit(main())
