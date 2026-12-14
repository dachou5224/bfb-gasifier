"""T42b：闭合 A 上全炉统一 ``r8_rate_scale`` 的单因素耦合诊断入口。保留（可复现）。

求解手段全部来自 ADR 0063：诊断乘子透传、闭合 A 收敛态热启动、``1e-24 mol/s`` O₂ 初值下界、
默认拒绝的 ``0.2×`` 延拓门控。不改残差、动力学、灰闭合、收敛门与任何默认设置；至多三次全炉求解。
硬墙钟 28 800 s，按进程实际经历时间计（休眠计入），另记求解耗时。
"""

from __future__ import annotations

import hashlib
import json
import pickle
import signal
import sys
import time
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases import assemble  # noqa: E402
from hamel.solver import driver, newton, precalc, sensitivity, vector  # noqa: E402
from tools import driver_report  # noqa: E402

CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
BASE = ROOT / ".scratch" / "t35" / "1x"
OUT = ROOT / ".scratch" / "t42b"
LIMIT, ROUNDS, FLOOR, TARGET = 28800.0, 26, 1.0e-24, 0.1
FILES = ("state.npz", "frozen.pkl", "release.pkl")
# ADR 0063 第 3 项：基线三件套的预期 SHA-256。
EXPECT = {"state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
          "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
          "release.pkl": "86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c"}
# ADR 0063 第 4 项：默认拒绝，只放行这三条 (status, reason)，且要求终态床温检查未执行。
WHITELIST = (("DAMPING_FAILED", "没有使归一残差严格下降的可行步"),
             ("NOT_CONVERGED", "内层超过 nu_max"),
             ("NOT_CONVERGED", "外层超过 outer_round_limit"))
# ADR 0012／0009／0029／0055：收敛解须同时过的数值门。只读 solve_case 已经算出的量。
LIMITS = {"residual_gas": 1e-6, "residual_solid": 1e-6, "residual_energy": 1e-6,
          "element_C": 1e-3, "element_H": 1e-3, "element_O": 1e-3, "energy_balance": 5e-3,
          "wall_heat_relative": 1e-4, "bottom_relative": 1e-6, "ash_relative": 1e-4}

class _Timeout(BaseException):
    """进程级硬墙钟。继承 BaseException，``except Exception`` 吞不掉（同 tools.campaign）。"""

def _expire(signum, frame):
    raise _Timeout()

def _write(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(driver_report.convert(payload), ensure_ascii=False, indent=1) + "\n", encoding="utf-8")

def _sha256(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None

def _verify(folder: Path, expect=None) -> dict:
    """加载前的硬门：三份统一 exists() + SHA-256。expect 为空时另与本段落盘记录自洽比对。"""
    files = {name: _sha256(folder / name) for name in FILES}
    bad = [name for name, value in files.items() if value is None]
    if not expect and (folder / "summary.json").is_file():
        expect = json.loads((folder / "summary.json").read_text(encoding="utf-8")).get("output_hashes") or {}
    if expect:
        bad += [name for name, value in files.items() if value is not None and value != expect.get(name)]
    return {"files": files, "expected": dict(expect or {}), "ok": not bad, "bad": sorted(set(bad))}

def _positive_o2(state, frozen):
    """ADR 0060 第 2 项：只把低于 FLOOR 的 O₂ 出流抬到 FLOOR，给幂变量正起点。不动方程。"""
    values, names = vector.pack_state(state, frozen), []
    for slot in vector.unknown_slots(frozen):
        if slot.kind == "gas_outflow" and slot.species == "O2" and values[slot.index] < FLOOR:
            values[slot.index] = FLOOR
            names.append(slot.name)
    return vector.unpack_state(values, frozen), names

def _domain(state, frozen, bottom_kg_s: float, m_ref: float) -> dict:
    """ADR 0009／0012 的有效域：床底残差、下行流、床格惰性物、有限性。"""
    inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    relative = abs(float(bottom_kg_s)) / m_ref
    return {"bottom_relative": relative, "bottom_ok": relative <= 1e-6,
            "m_dot_ab_min_kg_s": float(np.min(frozen.m_dot_ab_kg_s)), "m_dot_ab_ok": bool(np.all(frozen.m_dot_ab_kg_s >= 0.0)),
            "inert_min_kg": float(np.min(inert)), "inert_ok": bool(np.all(inert >= 0.0)),
            "finite_ok": bool(np.all(np.isfinite(vector.pack_state(state, frozen))))}

def _precheck(stage: str, state, frozen, release, config, target: float, m_ref: float) -> dict:
    """ADR 0063 第 3 项：在同一份已施加下界的 (state, frozen, release) 上做一次只读预计算。"""
    reaction, redirect = driver.solid_feedback(state, frozen)
    bed_return, _ash_out, fuel_out = sensitivity.redirect_feedback(config.hover_closure, redirect)
    result = precalc.precalculate(
        str(CASE), "1", state, reaction_solid_kg_s=reaction,
        previous_drain_kg_s=float(frozen.drain_ash_kg_s + np.sum(frozen.drain_char_kg_s)),
        previous_fuel_return_kg_s=float(np.sum(frozen.fuel_down_free_kg_s[-1])), previous_release=release,
        adiabatic=False, iteration=1, consistency=False, fly_ash_fraction=1.0, solver=config,
        redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out,
        previous_fine_share=float(frozen.bed_ash_fine_share), r8_rate_scale=target,
    )
    ash = dict(result.reported.get("ash_balance") or {})
    window = bool(ash.get("E0", 0.0) <= ash.get("target", -1.0) <= ash.get("E1", 0.0))
    domain = _domain(result.state, result.frozen, result.bottom_residual_kg_s, m_ref)
    record = {"stage": stage, "target_scale": target, "n_unknown": len(vector.unknown_slots(frozen)),
              "scale_in_frozen": float(result.frozen.r8_rate_scale), "ash": ash, "w_f": ash.get("w"),
              "ash_window_ok": window, "domain": domain,
              "readonly_state_changed": bool(np.any(vector.pack_state(result.state, result.frozen) != vector.pack_state(state, frozen)))}
    record["passed"] = bool(record["n_unknown"] == 518 and record["scale_in_frozen"] == target and window
                            and record["w_f"] is not None
                            and all(domain[k] for k in ("bottom_ok", "m_dot_ab_ok", "inert_ok", "finite_ok")))
    return record

def _gates(result) -> dict:
    """收敛解须同时过的门。ADR 0012／0009／0029／0055／0059，阈值不在这里另设。"""
    ratios, balance = result.ratios or {}, result.balance or {}
    diag, peak = result.diagnostics or {}, (result.diagnostics or {}).get("bed_temperature_peak") or {}
    elements = balance.get("ratios") or {}
    values = {"residual_gas": ratios.get("gas"), "residual_solid": ratios.get("solid"),
              "residual_energy": ratios.get("energy"), "element_C": elements.get("C"),
              "element_H": elements.get("H"), "element_O": elements.get("O"),
              "energy_balance": elements.get("energy"), "wall_heat_relative": balance.get("heat_relative"),
              "bottom_relative": diag.get("bottom_relative"), "ash_relative": diag.get("consistent_ash_relative")}
    rows = {name: {"value": value, "limit": LIMITS[name], "ok": value is not None and float(value) <= LIMITS[name]}
            for name, value in values.items()}
    rows["nonnegative"] = {"value": None if result.nonnegative is None else bool(result.nonnegative),
                           "ok": result.nonnegative is not None and bool(result.nonnegative)}
    rows["corella_check"] = {"value": peak.get("check"), "ok": peak.get("check") == "passed"}
    rows["all_passed"] = all(row["ok"] for row in rows.values())
    return rows

def _continue_via_02_allowed(summary) -> bool:
    """ADR 0063 第 4 项：默认 False。只有 (status, reason) 精确命中白名单且终态床温检查未执行才放行。"""
    if (summary.get("bed_peak") or {}).get("check") is not None:
        return False
    return (summary.get("status"), summary.get("reason")) in WHITELIST

def _record(path: dict) -> None:
    _write(OUT / "paths.json", path)

def _rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix() if str(path).startswith(str(ROOT)) else str(path)

def _run_stage(stage: str, source: Path, target: float, config, m_ref: float, expect=None):
    """一段全炉求解：哈希硬门 → O₂ 下界 → 只读预检 → solve_case → 数值门。"""
    folder = OUT / stage
    folder.mkdir(parents=True, exist_ok=True)
    check = _verify(source, expect)
    summary = {"stage": stage, "target_scale": target, "source": _rel(source), "artifact_dir": _rel(folder),
               "input_hashes": check["files"], "expected_hashes": check["expected"]}
    if not check["ok"]:
        summary.update(status="BLOCKED_MISSING_SNAPSHOT", reason="缺或失配：" + ",".join(check["bad"]))
        _write(folder / "summary.json", summary)
        return 2, summary
    frozen = replace(pickle.loads((source / "frozen.pkl").read_bytes()), r8_rate_scale=target)
    release = pickle.loads((source / "release.pkl").read_bytes())
    state, nudged = _positive_o2(vector.unpack_state(np.load(source / "state.npz")["x"], frozen), frozen)
    summary.update(o2_slots_nudged=len(nudged), o2_slot_names=nudged)
    pre = _precheck(stage, state, frozen, release, config, target, m_ref)
    _write(OUT / f"precheck_{stage}.json", pre)
    summary["precheck"] = pre
    if not pre["passed"]:
        summary.update(status="PRECHECK_FAILED", reason="启动前只读预检未通过")
        _write(folder / "summary.json", summary)
        return 3, summary
    start_wall, start_cpu, end = time.time(), time.monotonic(), time.time() + LIMIT
    previous = signal.signal(signal.SIGALRM, _expire)
    signal.setitimer(signal.ITIMER_REAL, LIMIT + 0.05)
    try:
        try:
            result = driver.solve_case(str(CASE), "1", adiabatic=False, deadline=lambda: time.time() >= end,
                                       config=config, artifact_dir=str(folder),
                                       r8_rate_scale=target, restart=(state, frozen, release))
        except (newton.SolveTimeout, _Timeout):
            result = driver.SolveResult("TIMEOUT", f"运行超过墙钟上限 {LIMIT:.0f} s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0)
        signal.signal(signal.SIGALRM, previous)
    wall, cpu = time.time() - start_wall, time.monotonic() - start_cpu
    gates = _gates(result) if result.status == "CONVERGED" else {}
    _write(folder / "run.json", {"name": stage, "change": f"全炉统一 r8_rate_scale = {target}", "source": "ADR 0063",
                                 "status": result.status, "reason": result.reason, "rounds": result.rounds,
                                 "iterations": result.iterations, "elapsed_s": cpu, "ratios": result.ratios,
                                 "balance": result.balance, "nonnegative": result.nonnegative,
                                 "measurements": result.measurements, "diagnostics": result.diagnostics})
    summary.update(status=result.status, reason=result.reason, rounds=result.rounds,
                   iterations=result.iterations, gates=gates, bed_peak=(result.diagnostics or {}).get("bed_temperature_peak"),
                   wall_elapsed_s=wall, solver_elapsed_s=cpu, wall_start=start_wall, wall_end=time.time(),
                   read_passed=(result.status == "CONVERGED" and bool(gates.get("all_passed"))),
                   output_hashes={name: _sha256(folder / name) for name in FILES})
    _write(folder / "summary.json", summary)
    return (0 if summary["read_passed"] else 1), summary

def _run_path(config, m_ref: float) -> tuple[int, dict]:
    """ADR 0063 第 4 项的执行顺序：直跑 0.1×，仅命中白名单时经 0.2× 续接一次。至多三次。"""
    path = {"task": "T42b", "case": CASE.relative_to(ROOT).as_posix(), "case_sha256": _sha256(CASE),
            "limit": {"outer_round_limit": config.outer_round_limit, "wall_clock_s": LIMIT,
                      "o2_floor_mol_s": FLOOR, "target_scale": TARGET},
            "stages": [], "exit": None, "exit_code": None, "attempts": 0}
    code, first = _run_stage("direct_0p1x", BASE, TARGET, config, m_ref, EXPECT)
    path["stages"].append(first)
    path["attempts"] = len(path["stages"])
    if code == 2:
        path.update(exit="blocked_missing_snapshot", exit_code=2)
    elif first.get("read_passed"):
        path.update(exit="direct_0p1x_converged", exit_code=0)
    elif not _continue_via_02_allowed(first):
        path.update(exit="stopped_after_direct_0p1x", exit_code=1)
    else:
        code, second = _run_stage("step_0p2x", BASE, 0.2, config, m_ref, EXPECT)
        path["stages"].append(second)
        path["attempts"] = len(path["stages"])
        if not second.get("read_passed"):
            path.update(exit="stopped_after_step_0p2x", exit_code=2 if code == 2 else 1)
        else:
            code, third = _run_stage("cont_0p1x", OUT / "step_0p2x", TARGET, config, m_ref, None)
            path["stages"].append(third)
            path["attempts"] = len(path["stages"])
            path.update(exit="continued_0p1x_converged" if third.get("read_passed") else "continued_0p1x_failed",
                        exit_code=0 if third.get("read_passed") else 1)
    _record(path)
    return path["exit_code"], path

def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    assembled = assemble.assemble_case(str(CASE), "1")
    config = replace(assembled.solver, outer_round_limit=ROUNDS, wall_timeout_s=LIMIT)
    _n_ref, m_ref, _q_ref = driver._references(assembled.physical)
    code, path = _run_path(config, float(m_ref))
    if code == 2:
        print("BLOCKED_MISSING_SNAPSHOT", flush=True)
    rows = [{key: row.get(key) for key in ("stage", "status", "read_passed", "wall_elapsed_s", "solver_elapsed_s")}
            for row in path["stages"]]
    print(json.dumps({"exit": path["exit"], "exit_code": code, "attempts": path["attempts"], "stages": rows},
                     ensure_ascii=False), flush=True)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
