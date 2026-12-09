"""T35 耦合诊断入口。冷启动只传倍率；continue 从 1× 终态按 1.25、1.5、2 延拓。硬超时 7200 s。"""
from __future__ import annotations

import json
import pickle
import signal
import sys
import time
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases.config import SolverConfig  # noqa: E402
from hamel.properties.data import GAS_SPECIES  # noqa: E402
from hamel.solver.driver import SolveResult, solve_case  # noqa: E402
from hamel.solver.newton import SolveTimeout  # noqa: E402
from hamel.solver.vector import pack_state, unknown_slots, unpack_state  # noqa: E402
from tools.driver_report import convert  # noqa: E402

CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
T31 = ROOT / ".scratch" / "t31"
LIMIT, ROUNDS = 7200.0, 26


class _Timeout(BaseException):
    pass


def _expire(signum, frame):
    raise _Timeout()


def _same(left, right, ignore):
    if isinstance(left, dict) and isinstance(right, dict):
        keys = (set(left) | set(right)) - ignore
        for key in sorted(keys):
            if key not in left or key not in right:
                return f"缺键 {key}"
            if (found := _same(left[key], right[key], ignore)):
                return f"{key}.{found}"
        return ""
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return f"长度 {len(left)}/{len(right)}"
        for index, (a, b) in enumerate(zip(left, right)):
            if (found := _same(a, b, ignore)):
                return f"[{index}].{found}"
        return ""
    return "" if left == right else f"{left!r} != {right!r}"


def _check_baseline(record, folder: Path) -> str:
    """与 T31 存档比较。``outer`` 是只报告字段，T31 没有；同口令入口也必生成它，故排除。P2-1。"""
    with np.load(folder / "state.npz") as new, np.load(T31 / "state.npz") as old:
        if not np.array_equal(new["x"], old["x"]):
            return "state.npz 与 T31 不一致"
    return _same(record, json.loads((T31 / "run.json").read_text(encoding="utf-8")), {"elapsed_s", "outer"})


def _load_restart(folder: Path):
    frozen = pickle.load((folder / "frozen.pkl").open("rb"))
    release = pickle.load((folder / "release.pkl").open("rb"))
    state = unpack_state(np.load(folder / "state.npz")["x"], frozen)
    return state, frozen, release


def _positive_o2(state, frozen, floor: float = 1e-24):
    """初值构造，不动方程：只把低于 floor 的 O₂ 出流抬到 floor（比二次风低约 23 个数量级）。"""
    values = pack_state(state, frozen)
    changed = 0
    for slot in unknown_slots(frozen):
        if slot.kind == "gas_outflow" and slot.species == "O2" and values[slot.index] < floor:
            values[slot.index] = floor
            changed += 1
    return unpack_state(values, frozen), changed


def _marks(folder: Path) -> dict:
    """床 7 氧、床 7／床 2 温度、床顶与锥段水：倍率延拓的响应标记。"""
    frozen = pickle.load((folder / "frozen.pkl").open("rb"))
    state = unpack_state(np.load(folder / "state.npz")["x"], frozen)
    water, oxygen = GAS_SPECIES.index("H2O"), GAS_SPECIES.index("O2")
    return {"o2_bed7": float(state.bed_gas_mol_s[7, :, oxygen].sum()), "o2_bed6": float(state.bed_gas_mol_s[6, :, oxygen].sum()),
            "T_bed7": float(state.bed_temperature_k[7]), "T_bed2": float(state.bed_temperature_k[2]),
            "h2o_bed0": float(state.bed_gas_mol_s[0, :, water].sum()), "h2o_free7": float(state.freeboard_gas_mol_s[7, water])}

def _solve(factor: float, folder: Path, restart=None) -> tuple[int, dict]:
    folder.mkdir(parents=True, exist_ok=True)
    nudged = 0
    if restart is not None:
        state, frozen, release = restart
        state, nudged = _positive_o2(state, frozen)
        restart = (state, frozen, release)
    config = replace(SolverConfig(), wall_timeout_s=LIMIT, outer_round_limit=ROUNDS)
    started, end = time.monotonic(), time.monotonic() + LIMIT
    previous = signal.signal(signal.SIGALRM, _expire)
    signal.setitimer(signal.ITIMER_REAL, LIMIT + 0.05)
    try:
        try:
            result = solve_case(
                str(CASE), adiabatic=False, deadline=lambda: time.monotonic() >= end,
                config=config, artifact_dir=str(folder), bed_exchange_factor=factor, restart=restart,
            )
        except (SolveTimeout, _Timeout):
            result = SolveResult("TIMEOUT", f"运行超过墙钟上限 {LIMIT:.0f} s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0)
        signal.signal(signal.SIGALRM, previous)
    record = convert({
        "name": "baseline" if factor == 1.0 else f"{factor:g}x",
        "change": "不改冻结项" if factor == 1.0 else f"诊断 m={factor:g}",
        "source": "ADR 0030" if factor == 1.0 else "T35 诊断延拓，不是模型设置",
        "status": result.status, "reason": result.reason, "rounds": result.rounds,
        "iterations": result.iterations, "elapsed_s": time.monotonic() - started,
        "ratios": result.ratios, "balance": result.balance, "nonnegative": result.nonnegative,
        "measurements": result.measurements, "diagnostics": result.diagnostics,
    })
    if restart is not None:
        record["restart"] = {"o2_floor_mol_s": 1e-24, "o2_slots_nudged": int(nudged)}
    (folder / "run.json").write_text(json.dumps(record, ensure_ascii=False), encoding="utf-8")
    mismatch = _check_baseline(record, folder) if factor == 1.0 and restart is None and result.status == "CONVERGED" else ""
    summary = {
        "factor": factor, "status": result.status, "reason": result.reason,
        "rounds": result.rounds, "iterations": result.iterations,
        "elapsed_s": record["elapsed_s"], "mismatch": mismatch,
        "ratios": result.ratios, "measurements": result.measurements,
        "o2_slots_nudged": nudged,
        "exchange_max": max((item["max_relative"] for item in (result.diagnostics or {}).get("bed_exchange") or []), default=None),
    }
    if result.status == "CONVERGED":
        summary["marks"] = _marks(folder)
    print(json.dumps(summary, ensure_ascii=False), flush=True)
    if mismatch:
        return 3, summary
    return (0 if result.status == "CONVERGED" else 2), summary


_RETRY_REASON = "外部平衡、非负或壁面散热未通过"


def _retry_allowed(summary: dict) -> bool:
    """ADR 0060 第 1 项 B：只允许外层已对齐、最终一致性检查未过这一类。

    DOMAIN_STOP、DAMPING_FAILED、内层 ν_max、TIMEOUT、外层超轮数与 ADR 0059 拒绝都不重试。
    """
    return summary.get("status") == "NOT_CONVERGED" and summary.get("reason") == _RETRY_REASON


def _run_factor(factor: float, restart, base: Path) -> tuple[int, dict, Path]:
    """一个倍率最多两次：A 起点一次；失败态再启动（B）一次，只在 _retry_allowed 允许时。"""
    folder = base / f"{factor:g}"
    code, summary = _solve(factor, folder, restart)
    if code == 0 or not _retry_allowed(summary):
        return code, summary, folder
    code, summary = _solve(factor, folder / "pass2", _load_restart(folder))
    summary["pass"] = 2
    return code, summary, folder / "pass2"


def _latest(base: Path) -> Path:
    return base / "pass2" if (base / "pass2" / "state.npz").is_file() else base


def main() -> int:
    if len(sys.argv) > 1 and sys.argv[1] == "jump":
        factor, label = float(sys.argv[2]), sys.argv[3]
        restart = _load_restart(_latest(ROOT / ".scratch" / "t35" / "cont" / label))
        return _run_factor(factor, restart, ROOT / ".scratch" / "t35" / "jump")[0]
    if len(sys.argv) > 1 and sys.argv[1] == "continue":
        factors = (1.0, 1.25, 1.5, 2.0)
        first = float(sys.argv[2]) if len(sys.argv) > 2 else factors[0]
        prior = [item for item in factors if item < first]
        restart = _load_restart(_latest(ROOT / ".scratch" / "t35" / "cont" / f"{max(prior):g}") if prior
                                else ROOT / ".scratch" / "t35" / "1x")
        for factor in [item for item in factors if item >= first]:
            code, _summary, done = _run_factor(factor, restart, ROOT / ".scratch" / "t35" / "cont")
            if code != 0:
                return code
            restart = _load_restart(done)
        return 0
    return _solve(float(sys.argv[1]), ROOT / ".scratch" / "t35" / ("1x" if float(sys.argv[1]) == 1.0 else f"{float(sys.argv[1]):g}x"))[0]


if __name__ == "__main__":
    raise SystemExit(main())
