"""T36 壁面热损分区诊断入口。static 只算面积与冻结温度热流；其余跑 1→2→4 延拓。硬超时 7200 s。"""
from __future__ import annotations
import json, pickle, signal, sys, time
from dataclasses import replace
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402
from hamel.cases.config import SolverConfig  # noqa: E402
from hamel.solver.driver import SolveResult, solve_case  # noqa: E402
from hamel.solver.newton import SolveTimeout  # noqa: E402
from hamel.solver.residual import wall_area_m2  # noqa: E402
from hamel.solver.vector import pack_state, unknown_slots, unpack_state  # noqa: E402
from tools.driver_report import convert  # noqa: E402
CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
T31, SCRATCH = ROOT / ".scratch" / "t31", ROOT / ".scratch" / "t36"
LIMIT, ROUNDS, AMBIENT, SEQUENCE = 7200.0, 26, 298.15, (1.0, 2.0, 4.0)
INTERMEDIATE = {2.0: 1.5, 4.0: 3.0}
_RETRY_REASON = "外部平衡、非负或壁面散热未通过"
_STOP_STATUS, _CORELLA_PREFIX = ("DOMAIN_STOP", "TIMEOUT"), "收敛解床区最高"
class _Timeout(BaseException): pass
def _expire(signum, frame):
    raise _Timeout()
def _same(left, right, ignore) -> str:
    """递归比较；``outer`` 与 ``elapsed_s`` 是只报告字段。P2-1。"""
    if isinstance(left, dict) and isinstance(right, dict):
        for key in sorted((set(left) | set(right)) - ignore):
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
    """与 T31 存档比较；状态、三块残差、七项量与其余物量都严格比较。"""
    with np.load(folder / "state.npz") as new, np.load(T31 / "state.npz") as old:
        if not np.array_equal(new["x"], old["x"]):
            return "state.npz 与 T31 不一致"
    if float(getattr(pickle.load((folder / "frozen.pkl").open("rb")), "wall_kw_bed_ratio", 1.0)) != 1.0:
        return "frozen.wall_kw_bed_ratio 不是 1.0"
    return _same(record, json.loads((T31 / "run.json").read_text(encoding="utf-8")), {"elapsed_s", "outer"})
def _load_restart(folder: Path):
    frozen = pickle.load((folder / "frozen.pkl").open("rb"))
    return (unpack_state(np.load(folder / "state.npz")["x"], frozen), frozen, pickle.load((folder / "release.pkl").open("rb")))
def _positive_o2(state, frozen, floor: float = 1e-24):
    """不进 hamel/：只把低于 floor 的 O₂ 出流抬到 floor。ADR 0060 第 2 项。"""
    values, changed = pack_state(state, frozen), 0
    for slot in unknown_slots(frozen):
        if slot.kind == "gas_outflow" and slot.species == "O2" and values[slot.index] < floor:
            values[slot.index], changed = floor, changed + 1
    return unpack_state(values, frozen), changed
def _solve(ratio: float, folder: Path, restart=None) -> tuple[int, dict]:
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
            result = solve_case(str(CASE), adiabatic=False, deadline=lambda: time.monotonic() >= end,
                                config=config, artifact_dir=str(folder), wall_kw_bed_ratio=ratio, restart=restart)
        except (SolveTimeout, _Timeout):
            result = SolveResult("TIMEOUT", f"运行超过墙钟上限 {LIMIT:.0f} s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0)
        signal.signal(signal.SIGALRM, previous)
    record = convert({"name": "baseline" if ratio == 1.0 else f"wall-{ratio:g}x",
                      "change": "不改冻结项" if ratio == 1.0 else f"诊断 r_W={ratio:g}",
                      "source": "ADR 0030" if ratio == 1.0 else "T36 诊断，不是模型设置",
                      "status": result.status, "reason": result.reason, "rounds": result.rounds,
                      "iterations": result.iterations, "elapsed_s": time.monotonic() - started,
                      "ratios": result.ratios, "balance": result.balance, "nonnegative": result.nonnegative,
                      "measurements": result.measurements, "diagnostics": result.diagnostics})
    if restart is not None:
        record["restart"] = {"o2_floor_mol_s": 1e-24, "o2_slots_nudged": int(nudged)}
    if ratio != 1.0:
        record["wall_kw_bed_ratio"] = {"value": ratio, "fixed_mid_run": False}
    (folder / "run.json").write_text(json.dumps(record, ensure_ascii=False), encoding="utf-8")
    mismatch = _check_baseline(record, folder) if ratio == 1.0 and restart is None and result.status == "CONVERGED" else ""
    summary = {"ratio": ratio, "mismatch": mismatch, "o2_slots_nudged": nudged, "heat_relative": (result.balance or {}).get("heat_relative"),
               "bottom_relative": (result.diagnostics or {}).get("bottom_relative"), **{k: record[k] for k in ("status", "reason", "rounds", "iterations", "elapsed_s", "ratios", "measurements")}}
    print(json.dumps(summary, ensure_ascii=False), flush=True)
    return (3 if mismatch else 0 if result.status == "CONVERGED" else 2), summary
def _retry_allowed(summary: dict) -> bool:
    """ADR 0060 第 1 项 B：只允许外层已对齐、最终一致性检查未过这一类。"""
    return summary.get("status") == "NOT_CONVERGED" and summary.get("reason") == _RETRY_REASON
def _run_ratio(ratio: float, restart, base: Path) -> tuple[int, dict, Path]:
    """一个比值最多两次：A 起点一次；失败态再启动（B）一次，只在 _retry_allowed 允许时。"""
    folder = base / f"{ratio:g}"
    code, summary = _solve(ratio, folder, restart)
    if code == 0 or not _retry_allowed(summary):
        return code, summary, folder
    code, summary = _solve(ratio, folder / "pass2", _load_restart(folder))
    summary.update({"pass": 2, "retry_failure_item": f"bottom_relative={summary.get('bottom_relative')}"})
    return code, summary, folder / "pass2"

def _latest(base: Path) -> Path:
    return base / "pass2" if (base / "pass2" / "state.npz").is_file() else base
def _interpolate_allowed(summary: dict) -> bool:
    """跨档插步门，与同档 B 重试门分开。卡上停止条件的三类失败不插步，立即停止该分支。

    DOMAIN_STOP、Corella 950 °C 检查线拒绝与 7200 s 硬超时一律直接返回；普通不收敛
    （DAMPING_FAILED、外层超过轮数上限）允许在两档之间插一档中间值一次。
    """
    if summary.get("status") in _STOP_STATUS:
        return False
    return not str(summary.get("reason") or "").startswith(_CORELLA_PREFIX)
def _advance(target: float, previous: float, restart, base: Path) -> tuple[int, dict, Path]:
    """先直接解目标档。只有普通不收敛才插一档中间值；中间点收敛后立即登记，再解目标。"""
    code, summary, folder = _run_ratio(target, restart, base / "direct")
    if code in (0, 3) or not _interpolate_allowed(summary):
        return code, summary, folder
    mid = INTERMEDIATE.get(target)
    if mid is None:  # 1.0 没有中间档可插
        return code, summary, folder
    print(json.dumps({"event": "interpolate", "from": previous, "mid": mid, "to": target}, ensure_ascii=False), flush=True)
    code, middling, folder_mid = _run_ratio(mid, restart, base / "intermediate")
    if code != 0:
        return code, {"failed_at": mid, "mid": middling, "target": summary}, folder_mid
    _record_path(mid, _latest(folder_mid))
    return _run_ratio(target, _load_restart(_latest(folder_mid)), base / "final")
def static() -> int:
    """A.2 静态预检：只算面积与 T31 冻结温度下的壁面热流。"""
    frozen = pickle.load((T31 / "frozen.pkl").open("rb"))
    state = unpack_state(np.load(T31 / "state.npz")["x"], frozen)
    bed = [wall_area_m2("bed", i, 8, frozen.bed_height_m, frozen.bed_diameter_m, frozen.freeboard_diameter_m) for i in range(8)]
    free = [wall_area_m2("freeboard", i, 8, frozen.freeboard_height_m, frozen.bed_diameter_m, frozen.freeboard_diameter_m) for i in range(8)]
    b_sum = sum(a * (float(t) - AMBIENT) for a, t in zip(bed, state.bed_temperature_k))
    f_sum = sum(a * (float(t) - AMBIENT) for a, t in zip(free, state.freeboard_temperature_k))
    rows = []
    for ratio in (1.0, 2.0, 4.0, 8.4):
        coefficient = 21700.0 / (ratio * b_sum + f_sum)
        rows.append({"ratio": ratio, "k_free": coefficient, "k_bed": ratio * coefficient,
                     "bed_w": coefficient * ratio * b_sum, "free_w": coefficient * f_sum,
                     "total_w": coefficient * (ratio * b_sum + f_sum), "bed_share": coefficient * ratio * b_sum / 21700.0})
    extra = rows[2]["k_bed"] * bed[-1] * (float(state.bed_temperature_k[-1]) - AMBIENT) - frozen.k_w_w_m2_k * bed[-1] * (float(state.bed_temperature_k[-1]) - AMBIENT)
    print(json.dumps({"areas_m2": {"bed_total": sum(bed), "cone_free7": free[-1], "free_cyl": sum(free[:-1])},
                      "B_A_dT": b_sum, "F_A_dT": f_sum, "uniform_k": frozen.k_w_w_m2_k, "rows": rows, "bed7_4x_extra_w": extra}, ensure_ascii=False, indent=1))
    return 0
def _paths() -> dict:
    path = SCRATCH / "paths.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
def _record_path(ratio: float, folder: Path) -> None:
    paths = _paths()
    paths[f"{ratio:g}x"] = str(folder.relative_to(ROOT))
    SCRATCH.mkdir(parents=True, exist_ok=True)
    (SCRATCH / "paths.json").write_text(json.dumps(paths, ensure_ascii=False), encoding="utf-8")
def main() -> int:
    if len(sys.argv) > 1 and sys.argv[1] == "static":
        return static()
    first = float(sys.argv[2]) if len(sys.argv) > 1 and sys.argv[1] == "from" else 1.0
    prior = [item for item in SEQUENCE if item < first]
    previous, restart = max(prior) if prior else 1.0, None
    if prior:
        # 只有延拓才需要上一档；冷启动不从空 paths.json 起步。
        known, key = _paths(), f"{previous:g}x"
        if key not in known:
            print(json.dumps({"error": "缺少上一档收敛点登记，不能延拓", "need": key,
                              "have": sorted(known), "hint": "先用 from 1.0 跑完整序列"}, ensure_ascii=False), flush=True)
            return 2
        restart = _load_restart(_latest(ROOT / known[key]))
    for target in [item for item in SEQUENCE if item >= first]:
        code, summary, done = _advance(target, previous, restart, SCRATCH)
        previous = target
        if code != 0:
            print(json.dumps({"stop": target, "detail": summary}, ensure_ascii=False), flush=True)
            return code
        restart = _load_restart(done)
        _record_path(target, done)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
