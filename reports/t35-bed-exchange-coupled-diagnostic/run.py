"""T35 耦合诊断入口。m=1 与 m=2 只差 bed_exchange_factor。硬超时 7200 s。"""
from __future__ import annotations

import json
import signal
import sys
import time
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from hamel.cases.config import SolverConfig  # noqa: E402
from hamel.solver.driver import SolveResult, solve_case  # noqa: E402
from hamel.solver.newton import SolveTimeout  # noqa: E402
from tools.driver_report import convert  # noqa: E402

CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
T31 = ROOT / ".scratch" / "t31"
LIMIT, ROUNDS = 7200.0, 26


class _Timeout(BaseException):
    pass


def _same(left, right, ignore):
    if isinstance(left, dict) and isinstance(right, dict):
        keys = (set(left) | set(right)) - ignore
        for key in sorted(keys):
            if key not in left or key not in right:
                return f"缺键 {key}"
            found = _same(left[key], right[key], ignore)
            if found:
                return f"{key}.{found}"
        return ""
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return f"长度 {len(left)}/{len(right)}"
        for index, (a, b) in enumerate(zip(left, right)):
            found = _same(a, b, ignore)
            if found:
                return f"[{index}].{found}"
        return ""
    if left != right:
        return f"{left!r} != {right!r}"
    return ""


def _check_baseline(record, folder: Path) -> str:
    import numpy as np
    with np.load(folder / "state.npz") as new, np.load(T31 / "state.npz") as old:
        if not np.array_equal(new["x"], old["x"]):
            return "state.npz 与 T31 不一致"
    previous = json.loads((T31 / "run.json").read_text(encoding="utf-8"))
    return _same(record, previous, {"elapsed_s"})


def main() -> int:
    factor = float(sys.argv[1])
    label = "1x" if factor == 1.0 else f"{factor:g}x"
    folder = ROOT / ".scratch" / "t35" / label
    folder.mkdir(parents=True, exist_ok=True)
    config = replace(SolverConfig(), wall_timeout_s=LIMIT, outer_round_limit=ROUNDS)
    started, end = time.monotonic(), time.monotonic() + LIMIT

    def expire(signum, frame):
        raise _Timeout()

    previous = signal.signal(signal.SIGALRM, expire)
    signal.setitimer(signal.ITIMER_REAL, LIMIT + 0.05)
    try:
        try:
            result = solve_case(
                str(CASE), adiabatic=False, deadline=lambda: time.monotonic() >= end,
                config=config, artifact_dir=str(folder), bed_exchange_factor=factor,
            )
        except (SolveTimeout, _Timeout):
            result = SolveResult("TIMEOUT", f"运行超过墙钟上限 {LIMIT:.0f} s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0)
        signal.signal(signal.SIGALRM, previous)
    record = convert({
        "name": "baseline" if factor == 1.0 else label,
        "change": "不改冻结项" if factor == 1.0 else f"诊断 m={factor:g}",
        "source": "ADR 0030" if factor == 1.0 else "T35 诊断，不是模型设置",
        "status": result.status, "reason": result.reason, "rounds": result.rounds,
        "iterations": result.iterations, "elapsed_s": time.monotonic() - started,
        "ratios": result.ratios, "balance": result.balance, "nonnegative": result.nonnegative,
        "measurements": result.measurements, "diagnostics": result.diagnostics,
    })
    (folder / "run.json").write_text(json.dumps(record, ensure_ascii=False), encoding="utf-8")
    mismatch = _check_baseline(record, folder) if factor == 1.0 and result.status == "CONVERGED" else ""
    print(json.dumps({
        "factor": factor, "status": result.status, "reason": result.reason,
        "rounds": result.rounds, "iterations": result.iterations,
        "elapsed_s": record["elapsed_s"], "mismatch": mismatch,
        "ratios": result.ratios, "measurements": result.measurements,
        "exchange_max": max((item["max_relative"] for item in (result.diagnostics or {}).get("bed_exchange") or []), default=None),
    }, ensure_ascii=False))
    if mismatch:
        return 3
    return 0 if result.status == "CONVERGED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
