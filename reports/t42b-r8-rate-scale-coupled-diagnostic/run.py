"""T42b：闭合 A 上全炉统一 ``r8_rate_scale`` 的单因素耦合诊断入口。保留（可复现）。
求解手段全部来自 ADR 0063；不改残差、动力学、灰闭合、收敛门与默认设置；至多三次全炉求解。
硬墙钟 28 800 s（进程实际经历，休眠计入）。预检失败、求解异常与 TIMEOUT 均落盘状态、理由与可得诊断。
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
# ADR 0063 第 3 项：基线三件套的预期 SHA-256；第 4 项：白名单与默认拒绝。
EXPECT = {
    "state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
    "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
    "release.pkl": "86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c",
}
WHITELIST = (
    ("DAMPING_FAILED", "没有使归一残差严格下降的可行步"),
    ("NOT_CONVERGED", "内层超过 nu_max"),
    ("NOT_CONVERGED", "外层超过 outer_round_limit"),
)
# ADR 0012／0009／0029／0055：收敛解须同时过的数值门。只读 solve_case 已经算出的量。
LIMITS = {
    "residual_gas": 1e-6, "residual_solid": 1e-6, "residual_energy": 1e-6,
    "element_C": 1e-3, "element_H": 1e-3, "element_O": 1e-3, "energy_balance": 5e-3,
    "wall_heat_relative": 1e-4, "bottom_relative": 1e-6, "ash_relative": 1e-4,
}

class _Timeout(BaseException):
    """进程级硬墙钟。继承 BaseException，``except Exception`` 吞不掉（同 tools.campaign）。"""

def _expire(signum, frame):
    raise _Timeout()

def _write(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(driver_report.convert(payload), ensure_ascii=False, indent=1) + "\n", encoding="utf-8")

def _sha256(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None

def _rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix() if str(path).startswith(str(ROOT)) else str(path)

def _verify(folder: Path, expect=None) -> dict:
    """加载前的硬门：三份统一 exists() + SHA-256。expect 为空时另与本段落盘记录自洽比对。"""
    files = {name: _sha256(folder / name) for name in FILES}
    bad = [name for name, value in files.items() if value is None]
    if not expect and (folder / "summary.json").is_file():
        expect = json.loads((folder / "summary.json").read_text(encoding="utf-8")).get("output_hashes") or {}
    if expect:
        bad += [name for name, value in files.items() if value is not None and value != expect.get(name)]
    expected = {name: expect.get(name) for name in FILES} if expect else {}
    return {"files": files, "expected": expected, "ok": not bad, "bad": sorted(set(bad))}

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
            "m_dot_ab_min_kg_s": float(np.min(frozen.m_dot_ab_kg_s)),
            "m_dot_ab_ok": bool(np.all(frozen.m_dot_ab_kg_s >= 0.0)),
            "inert_min_kg": float(np.min(inert)), "inert_ok": bool(np.all(inert >= 0.0)),
            "finite_ok": bool(np.all(np.isfinite(vector.pack_state(state, frozen))))}

def _precheck(stage: str, state, frozen, release, config, target: float, m_ref: float) -> dict:
    """ADR 0063 第 3 项：在同一份已施加下界的 (state, frozen, release) 上做一次只读预计算。"""
    reaction, redirect = driver.solid_feedback(state, frozen)
    bed_return, _ash_out, fuel_out = sensitivity.redirect_feedback(config.hover_closure, redirect)
    result = precalc.precalculate(
        str(CASE), "1", state, reaction_solid_kg_s=reaction,
        previous_drain_kg_s=float(frozen.drain_ash_kg_s + np.sum(frozen.drain_char_kg_s)),
        previous_fuel_return_kg_s=float(np.sum(frozen.fuel_down_free_kg_s[-1])),
        previous_release=release, adiabatic=False, iteration=1, consistency=False,
        fly_ash_fraction=1.0, solver=config, redirected_return_kg_s=bed_return,
        redirected_fuel_out_kg_s=fuel_out, previous_fine_share=float(frozen.bed_ash_fine_share),
        r8_rate_scale=target,
    )
    ash = dict(result.reported.get("ash_balance") or {})
    window = bool(ash.get("E0", 0.0) <= ash.get("target", -1.0) <= ash.get("E1", 0.0))
    domain = _domain(result.state, result.frozen, result.bottom_residual_kg_s, m_ref)
    changed = bool(np.any(vector.pack_state(result.state, result.frozen) != vector.pack_state(state, frozen)))
    record = {"stage": stage, "target_scale": target, "n_unknown": len(vector.unknown_slots(frozen)),
              "scale_in_frozen": float(result.frozen.r8_rate_scale), "ash": ash, "w_f": ash.get("w"),
              "ash_window_ok": window, "domain": domain, "readonly_state_changed": changed}
    record["passed"] = bool(
        record["n_unknown"] == 518 and record["scale_in_frozen"] == target and window
        and record["w_f"] is not None
        and all(domain[key] for key in ("bottom_ok", "m_dot_ab_ok", "inert_ok", "finite_ok")))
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
              "bottom_relative": diag.get("bottom_relative"),
              "ash_relative": diag.get("consistent_ash_relative")}
    rows = {key: {"value": value, "limit": LIMITS[key], "ok": value is not None and float(value) <= LIMITS[key]}
            for key, value in values.items()}
    rows["nonnegative"] = {"value": None if result.nonnegative is None else bool(result.nonnegative),
                           "ok": result.nonnegative is not None and bool(result.nonnegative)}
    rows["corella_check"] = {"value": peak.get("check"), "ok": peak.get("check") == "passed"}
    rows["all_passed"] = all(row["ok"] for row in rows.values())
    return rows

def _continue_via_02_allowed(summary) -> bool:
    """ADR 0063 第 4 项：默认 False。只有 (status, reason) 精确命中白名单且终态床温检查未执行才放行。"""
    check = (summary.get("bed_peak") or {}).get("check")
    return check is None and (summary.get("status"), summary.get("reason")) in WHITELIST

def _artifact_hashes(folder: Path) -> dict:
    """阶段工件的实际哈希：三件套与 run.json（失败阶段合法缺失的记 None）。"""
    return {name: _sha256(folder / name) for name in FILES + ("run.json",)}

def _run_stage(stage: str, source: Path, target: float, config, m_ref: float, expect=None):
    """一段全炉求解：哈希硬门 → O₂ 下界 → 只读预检 → solve_case → 数值门。

    预检失败、求解抛异常与 TIMEOUT 都落盘阶段 status／具体理由与截至停止点可得的诊断；峰值确实不可得时写明原因。
    """
    folder = OUT / stage
    folder.mkdir(parents=True, exist_ok=True)
    check = _verify(source, expect)
    summary = {"stage": stage, "target_scale": target, "source": _rel(source), "artifact_dir": _rel(folder),
               "input_hashes": check["files"], "expected_hashes": check["expected"], "precheck_sha256": None}
    status, reason, code, result, extra, diagnostics = None, "", None, None, {}, {}
    if not check["ok"]:
        status, code = "BLOCKED_MISSING_SNAPSHOT", 2
        reason = "缺或失配：" + ",".join(check["bad"])
    else:
        status, reason, code, result, extra, diagnostics = _solve_stage(
            stage, source, target, config, m_ref, folder, summary)
    if extra.get("peak_missing_reason"):
        diagnostics["peak_missing_reason"] = extra["peak_missing_reason"]
    gates = _gates(result) if result is not None and status == "CONVERGED" else {}
    record = {"name": stage, "change": f"全炉统一 r8_rate_scale = {target}", "source": "ADR 0063",
              "status": status, "reason": reason, "rounds": extra.get("rounds", 0),
              "iterations": extra.get("iterations", 0), "elapsed_s": extra.get("solver_elapsed_s"),
              "ratios": extra.get("ratios"), "balance": extra.get("balance"),
              "nonnegative": extra.get("nonnegative"), "measurements": extra.get("measurements"),
              "diagnostics": diagnostics}
    _write(folder / "run.json", record)
    summary.update(status=status, reason=reason, rounds=extra.get("rounds", 0),
                   iterations=extra.get("iterations", 0), gates=gates,
                   bed_peak=diagnostics.get("bed_temperature_peak"),
                   peak_missing_reason=diagnostics.get("peak_missing_reason"),
                   wall_elapsed_s=extra.get("wall_elapsed_s"), solver_elapsed_s=extra.get("solver_elapsed_s"),
                   wall_start=extra.get("wall_start"), wall_end=extra.get("wall_end"),
                   read_passed=bool(status == "CONVERGED" and gates.get("all_passed")),
                   output_hashes=_artifact_hashes(folder))
    _write(folder / "summary.json", summary)
    entry = dict(summary)
    entry["summary_sha256"] = _sha256(folder / "summary.json")
    if code is None:
        code = 0 if summary["read_passed"] else 1
    return code, entry

def _solve_stage(stage, source, target, config, m_ref, folder, summary):
    """哈希门通过后的加载、O₂ 下界、只读预检与求解；返回状态、理由、退出码、结果与附加记录。"""
    frozen = replace(pickle.loads((source / "frozen.pkl").read_bytes()), r8_rate_scale=target)
    release = pickle.loads((source / "release.pkl").read_bytes())
    state, nudged = _positive_o2(vector.unpack_state(np.load(source / "state.npz")["x"], frozen), frozen)
    summary.update(o2_slots_nudged=len(nudged), o2_slot_names=nudged)
    pre = {"passed": False, "stage": stage, "target_scale": target}
    try:
        pre = _precheck(stage, state, frozen, release, config, target, m_ref)
    except Exception as exc:  # noqa: BLE001 - 预检异常同样落盘并停跑
        pre["error"] = f"{type(exc).__name__}: {exc}"
    _write(OUT / f"precheck_{stage}.json", pre)
    summary["precheck_sha256"] = _sha256(OUT / f"precheck_{stage}.json")
    if not pre["passed"]:
        reason = "启动前只读预检未通过" + (f"：{pre['error']}" if pre.get("error") else "")
        return "PRECHECK_FAILED", reason, 3, None, {}, {}
    start_wall, start_cpu, end = time.time(), time.monotonic(), time.time() + LIMIT
    previous = signal.signal(signal.SIGALRM, _expire)
    signal.setitimer(signal.ITIMER_REAL, LIMIT + 0.05)
    extra, diagnostics, result = {}, {}, None
    try:
        result = driver.solve_case(
            str(CASE), "1", adiabatic=False, deadline=lambda: time.time() >= end,
            config=config, artifact_dir=str(folder), r8_rate_scale=target,
            restart=(state, frozen, release))
    except (newton.SolveTimeout, _Timeout):
        status, reason = "TIMEOUT", f"运行超过墙钟上限 {LIMIT:.0f} s"
        extra["peak_missing_reason"] = (
            "solve_case 超时由 deadline 抛 SolveTimeout，不返回内部 journal 与逐轮峰值；本阶段床温峰值不可得（未改 hamel/）")
    except Exception as exc:  # noqa: BLE001 - 未捕获异常同样落盘并停跑
        status, reason = "EXCEPTION", f"{type(exc).__name__}: {exc}"
        extra["peak_missing_reason"] = (
            "solve_case 抛出未捕获异常，不返回内部 journal 与逐轮峰值；本阶段床温峰值不可得（未改 hamel/）")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0)
        signal.signal(signal.SIGALRM, previous)
    extra.update(wall_elapsed_s=time.time() - start_wall, solver_elapsed_s=time.monotonic() - start_cpu,
                 wall_start=start_wall, wall_end=time.time())
    if result is not None:
        status, reason = result.status, result.reason
        diagnostics = dict(result.diagnostics or {})
        extra.update(ratios=result.ratios, balance=result.balance,
                     nonnegative=None if result.nonnegative is None else bool(result.nonnegative),
                     measurements=result.measurements, rounds=result.rounds, iterations=result.iterations)
    return status, reason, None, result, extra, diagnostics

def _run_path(config, m_ref: float) -> tuple[int, dict]:
    """ADR 0063 第 4 项的执行顺序：直跑 0.1×，仅命中白名单时经 0.2× 续接一次。至多三次。

    每段结束（含异常）即把阶段登记写入 paths.json；控制流异常也落盘并停跑。
    """
    path = {"task": "T42b", "case": CASE.relative_to(ROOT).as_posix(), "case_sha256": _sha256(CASE),
            "limit": {"outer_round_limit": config.outer_round_limit, "wall_clock_s": LIMIT,
                      "o2_floor_mol_s": FLOOR, "target_scale": TARGET},
            "stages": [], "exit": None, "exit_code": None, "attempts": 0}

    def go(stage, source, target, expect=None):
        try:
            code, row = _run_stage(stage, source, target, config, m_ref, expect)
        except Exception as exc:  # noqa: BLE001 - 控制流异常也落盘并停跑
            folder = OUT / stage
            folder.mkdir(parents=True, exist_ok=True)
            row = {"stage": stage, "target_scale": target, "status": "EXCEPTION",
                   "reason": f"{type(exc).__name__}: {exc}", "read_passed": False, "bed_peak": None,
                   "peak_missing_reason": "run.py 控制流异常，未取得诊断",
                   "output_hashes": _artifact_hashes(folder)}
            _write(folder / "summary.json", row)
            row = dict(row, summary_sha256=_sha256(folder / "summary.json"))
            code = 1
        path["stages"].append(row)
        path["attempts"] = len(path["stages"])
        _write(OUT / "paths.json", path)
        return code, row

    try:
        code, first = go("direct_0p1x", BASE, TARGET, EXPECT)
        if code == 2:
            path.update(exit="blocked_missing_snapshot", exit_code=2)
        elif first.get("read_passed"):
            path.update(exit="direct_0p1x_converged", exit_code=0)
        elif not _continue_via_02_allowed(first):
            path.update(exit="stopped_after_direct_0p1x", exit_code=1)
        else:
            code, second = go("step_0p2x", BASE, 0.2, EXPECT)
            if not second.get("read_passed"):
                path.update(exit="stopped_after_step_0p2x", exit_code=2 if code == 2 else 1)
            else:
                code, third = go("cont_0p1x", OUT / "step_0p2x", TARGET, None)
                path.update(exit="continued_0p1x_converged" if third.get("read_passed") else "continued_0p1x_failed",
                            exit_code=0 if third.get("read_passed") else 1)
    finally:
        if path["exit"] is None:
            path.update(exit="unexpected_stop", exit_code=1)
        _write(OUT / "paths.json", path)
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
