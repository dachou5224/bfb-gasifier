# -*- coding: utf-8 -*-
"""T42b 延拓门控：默认拒绝，只放行三条精确白名单；0.2× 与续接的执行顺序。ADR 0063 第 4 项。"""

from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t42b_run", ROOT / "reports" / "t42b-r8-rate-scale-coupled-diagnostic" / "run.py")
t42b = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(t42b)
_RSPEC = importlib.util.spec_from_file_location(
    "t42b_replay", ROOT / "reports" / "t42b-r8-rate-scale-coupled-diagnostic" / "replay.py")
replay = importlib.util.module_from_spec(_RSPEC)
_RSPEC.loader.exec_module(replay)
_HAS_BASE = (t42b.BASE / "state.npz").is_file() and (t42b.BASE / "frozen.pkl").is_file() and (t42b.BASE / "release.pkl").is_file()
_NEEDS_BASE = pytest.mark.skipif(not _HAS_BASE, reason="需要 .scratch/t35/1x/ 的闭合 A 收敛快照")

_REFUSED = [
    ("DOMAIN_STOP", "粗灰带出超过目标"),
    ("DOMAIN_STOP", "细灰不足"),
    ("TIMEOUT", "运行超过墙钟上限 28800 s"),
    ("JACOBIAN_MISMATCH", "分组雅可比与逐列差分不一致"),
    ("FINAL_CHECK_FAILED", "最终一致性检查未过"),
    ("NOT_CONVERGED", "外部平衡、非负或壁面散热未通过"),
    ("NOT_CONVERGED", "灰平衡复核未通过：|E − T| / T = 1.500e-04 ≥ 0.0001"),
    ("NOT_CONVERGED", "置零后灰平衡复核未通过"),
    ("NOT_CONVERGED", "置零后 2(b) 复核未通过"),
    ("NOT_CONVERGED", "初值不可行或残差不是有限数"),
    ("NOT_CONVERGED", "雅可比不能求解：singular matrix"),
    ("NOT_CONVERGED", "收敛解床区最高 960.000000 °C 高于 Corella 检查线 950 °C：工况超出动力学参数的适用范围"),
    ("BLOCKED_MISSING_SNAPSHOT", "缺或失配：state.npz"),
    ("PRECHECK_FAILED", "启动前只读预检未通过"),
]


def _summary(status, reason, check=None):
    return {"status": status, "reason": reason, "bed_peak": {"check": check}}


@pytest.mark.parametrize("status,reason", t42b.WHITELIST)
def test_three_whitelisted_failures_are_continued(status, reason):
    """三条精确白名单且终态床温检查未执行（check is None）才放行。"""
    assert t42b._continue_via_02_allowed(_summary(status, reason)) is True


@pytest.mark.parametrize("status,reason", _REFUSED)
def test_everything_else_is_refused(status, reason):
    """DOMAIN_STOP、TIMEOUT、Corella 拒绝、数值门未过、灰平衡复核失败、基线失配等一律拒绝。"""
    assert t42b._continue_via_02_allowed(_summary(status, reason)) is False


@pytest.mark.parametrize("status,reason", t42b.WHITELIST)
def test_check_line_outcome_blocks_the_whitelist(status, reason):
    """同样的 (status, reason) 只要终态床温检查已执行（passed 或 rejected），即不放行。"""
    assert t42b._continue_via_02_allowed(_summary(status, reason, "passed")) is False
    assert t42b._continue_via_02_allowed(_summary(status, reason, "rejected")) is False


def test_near_miss_text_is_refused():
    """理由串必须逐字相同：附加「（切换前）」后缀或缺末字都不放行（热启动下该后缀不应出现）。"""
    for status, reason in t42b.WHITELIST:
        assert t42b._continue_via_02_allowed(_summary(status, reason + "（切换前）")) is False
        assert t42b._continue_via_02_allowed(_summary(status, reason[:-1])) is False


def _stage(name, passed, status="CONVERGED", reason="", check="passed", code=None):
    return {"stage": name, "status": status, "reason": reason, "read_passed": passed,
            "bed_peak": {"check": check}, "gates": {"all_passed": passed},
            "code": (0 if passed else 1) if code is None else code}


def _setup(monkeypatch, tmp_path, rows):
    monkeypatch.setattr(t42b, "OUT", tmp_path)
    queue, calls = list(rows), []

    def fake(stage, source, target, config, m_ref, expect=None):
        calls.append({"stage": stage, "target": target, "source": Path(source).name})
        row = queue.pop(0)
        assert row["stage"] == stage
        return row["code"], row

    monkeypatch.setattr(t42b, "_run_stage", fake)
    return calls


_CONFIG = SimpleNamespace(outer_round_limit=26)


def _passing(nonnegative):
    """除 nonnegative 之外全部达标的 solve_case 结果替身。"""
    return SimpleNamespace(
        status="CONVERGED", nonnegative=nonnegative,
        ratios={"gas": 1.9e-8, "solid": 3.0e-7, "energy": 7.4e-8},
        balance={"ratios": {"C": 9.1e-8, "H": 4.1e-8, "O": 2.7e-8, "energy": 5.3e-10}, "heat_relative": 1.7e-16},
        diagnostics={"bottom_relative": 2.7e-7, "consistent_ash_relative": 4.0e-7,
                     "bed_temperature_peak": {"check": "passed"}})


def test_gates_accept_numpy_boolean_nonnegative():
    """回归：solve_case 的 nonnegative 可能是 numpy 布尔（与 np.all 相与），门判定不能用 ``is True``。"""
    assert t42b._gates(_passing(np.bool_(True)))["all_passed"] is True
    assert t42b._gates(_passing(np.bool_(False)))["all_passed"] is False
    assert t42b._gates(_passing(None))["all_passed"] is False
    rejected = _passing(np.bool_(True))
    rejected.diagnostics["bed_temperature_peak"]["check"] = "rejected"
    assert t42b._gates(rejected)["all_passed"] is False


def test_02_converges_then_continuation_fails_stops_and_keeps_the_record(monkeypatch, tmp_path):
    """0.1× 命中白名单 → 0.2× 收敛 → 续接 0.1× 失败：停跑，不再试第三次，保留 0.2× 收敛登记。"""
    calls = _setup(monkeypatch, tmp_path, [
        _stage("direct_0p1x", False, "DAMPING_FAILED", "没有使归一残差严格下降的可行步", check=None),
        _stage("step_0p2x", True),
        _stage("cont_0p1x", False, "NOT_CONVERGED", "内层超过 nu_max", check=None),
    ])
    code, path = t42b._run_path(_CONFIG, 1.0)
    assert code == 1 and path["exit"] == "continued_0p1x_failed" and path["attempts"] == 3
    assert [item["stage"] for item in calls] == ["direct_0p1x", "step_0p2x", "cont_0p1x"]
    assert [item["target"] for item in calls] == [0.1, 0.2, 0.1]
    assert calls[2]["source"] == "step_0p2x"
    saved = json.loads((tmp_path / "paths.json").read_text(encoding="utf-8"))
    assert [row["stage"] for row in saved["stages"]] == ["direct_0p1x", "step_0p2x", "cont_0p1x"]
    assert saved["stages"][1]["read_passed"] is True and saved["stages"][1]["gates"]["all_passed"] is True
    assert saved["exit_code"] == 1 and saved["attempts"] == 3


def test_failed_02_stops_before_the_continuation(monkeypatch, tmp_path):
    """0.2× 本身失败：立即停止，不启动续接。"""
    calls = _setup(monkeypatch, tmp_path, [
        _stage("direct_0p1x", False, "NOT_CONVERGED", "外层超过 outer_round_limit", check=None),
        _stage("step_0p2x", False, "NOT_CONVERGED", "外层超过 outer_round_limit", check=None),
    ])
    code, path = t42b._run_path(_CONFIG, 1.0)
    assert code == 1 and path["exit"] == "stopped_after_step_0p2x" and path["attempts"] == 2
    assert [item["stage"] for item in calls] == ["direct_0p1x", "step_0p2x"]


def test_direct_success_ends_the_path_without_02(monkeypatch, tmp_path):
    """直跑 0.1× 收敛且过全部门：结束，不补跑 0.2×。"""
    calls = _setup(monkeypatch, tmp_path, [_stage("direct_0p1x", True)])
    code, path = t42b._run_path(_CONFIG, 1.0)
    assert code == 0 and path["exit"] == "direct_0p1x_converged" and path["attempts"] == 1
    assert [item["stage"] for item in calls] == ["direct_0p1x"]


def test_refused_direct_failure_stops_immediately(monkeypatch, tmp_path):
    """直跑失败但不在白名单（此处为数值门未过）：立即停跑，不启动 0.2×。"""
    calls = _setup(monkeypatch, tmp_path, [
        _stage("direct_0p1x", False, "NOT_CONVERGED", "外部平衡、非负或壁面散热未通过", check="passed")])
    code, path = t42b._run_path(_CONFIG, 1.0)
    assert code == 1 and path["exit"] == "stopped_after_direct_0p1x" and path["attempts"] == 1
    assert [item["stage"] for item in calls] == ["direct_0p1x"]


def test_baseline_mismatch_exits_with_code_two(monkeypatch, tmp_path):
    """基线三件套缺失或失配：退出码 2，不启动任何求解，也不进入 0.2×。"""
    calls = _setup(monkeypatch, tmp_path, [
        _stage("direct_0p1x", False, "BLOCKED_MISSING_SNAPSHOT", "缺或失配：state.npz", check=None, code=2)])
    code, path = t42b._run_path(_CONFIG, 1.0)
    assert code == 2 and path["exit"] == "blocked_missing_snapshot" and path["attempts"] == 1
    assert [item["stage"] for item in calls] == ["direct_0p1x"]


def test_run_stage_refuses_a_tampered_baseline_before_loading(monkeypatch, tmp_path):
    """哈希硬门在加载与预检之前：失配即退出码 2，不读快照、不调预计算。"""
    monkeypatch.setattr(t42b, "OUT", tmp_path)

    def forbidden(*args, **kwargs):
        raise AssertionError("哈希硬门失败时不得加载快照或调用预计算")

    monkeypatch.setattr(t42b, "precalc", SimpleNamespace(precalculate=forbidden))
    tampered = {**t42b.EXPECT, "state.npz": "0" * 64}
    code, summary = t42b._run_stage("direct_0p1x", t42b.BASE, 0.1, _CONFIG, 1.0, tampered)
    assert code == 2 and summary["status"] == "BLOCKED_MISSING_SNAPSHOT" and "state.npz" in summary["reason"]
    saved = json.loads((tmp_path / "direct_0p1x" / "summary.json").read_text(encoding="utf-8"))
    assert saved["status"] == "BLOCKED_MISSING_SNAPSHOT"


def _real_config():
    return SimpleNamespace(outer_round_limit=26, hover_closure="A")


@_NEEDS_BASE
def test_precheck_exception_persists_status_reason_and_path(monkeypatch, tmp_path):
    """预检抛异常：落盘阶段状态、具体理由、预检记录与 paths.json，不启动求解器。"""
    monkeypatch.setattr(t42b, "OUT", tmp_path)

    def boom(*args, **kwargs):
        raise RuntimeError("precheck boom")

    monkeypatch.setattr(t42b, "_precheck", boom)
    code, path = t42b._run_path(_real_config(), 1.0)
    assert code == 1 and path["exit"] == "stopped_after_direct_0p1x" and path["attempts"] == 1
    stage = path["stages"][0]
    assert stage["status"] == "PRECHECK_FAILED" and "precheck boom" in stage["reason"]
    saved = json.loads((tmp_path / "paths.json").read_text(encoding="utf-8"))
    assert saved["stages"][0]["status"] == "PRECHECK_FAILED"
    assert (tmp_path / "direct_0p1x" / "summary.json").is_file()
    assert (tmp_path / "direct_0p1x" / "run.json").is_file()
    pre = json.loads((tmp_path / "precheck_direct_0p1x.json").read_text(encoding="utf-8"))
    assert pre["passed"] is False and "precheck boom" in pre["error"]


@_NEEDS_BASE
def test_solver_exception_persists_and_records_missing_peak_reason(monkeypatch, tmp_path):
    """solve_case 抛未捕获异常：summary／run.json／paths.json 齐落盘，并写明峰值不可得的原因。"""
    monkeypatch.setattr(t42b, "OUT", tmp_path)
    monkeypatch.setattr(t42b, "_precheck", lambda *args, **kwargs: {"passed": True})

    def boom(*args, **kwargs):
        raise RuntimeError("solver boom")

    monkeypatch.setattr(t42b.driver, "solve_case", boom)
    code, path = t42b._run_path(_real_config(), 1.0)
    assert code == 1 and path["exit"] == "stopped_after_direct_0p1x"
    stage = path["stages"][0]
    assert stage["status"] == "EXCEPTION" and "solver boom" in stage["reason"]
    assert "未捕获异常" in stage["peak_missing_reason"]
    run = json.loads((tmp_path / "direct_0p1x" / "run.json").read_text(encoding="utf-8"))
    assert run["status"] == "EXCEPTION" and "solver boom" in run["reason"]
    assert "未捕获异常" in run["diagnostics"]["peak_missing_reason"]
    assert (tmp_path / "direct_0p1x" / "summary.json").is_file()
    assert json.loads((tmp_path / "paths.json").read_text(encoding="utf-8"))["stages"][0]["status"] == "EXCEPTION"


@_NEEDS_BASE
def test_timeout_persists_and_records_missing_peak_reason(monkeypatch, tmp_path):
    """TIMEOUT：落盘 TIMEOUT 状态与理由；峰值确实不可得时登记具体原因，不冒充完整记录。"""
    monkeypatch.setattr(t42b, "OUT", tmp_path)
    monkeypatch.setattr(t42b, "_precheck", lambda *args, **kwargs: {"passed": True})

    def boom(*args, **kwargs):
        raise t42b.newton.SolveTimeout("t")

    monkeypatch.setattr(t42b.driver, "solve_case", boom)
    code, path = t42b._run_path(_real_config(), 1.0)
    assert code == 1 and path["exit"] == "stopped_after_direct_0p1x"
    stage = path["stages"][0]
    assert stage["status"] == "TIMEOUT" and "28800" in stage["reason"]
    assert "SolveTimeout" in stage["peak_missing_reason"]
    run = json.loads((tmp_path / "direct_0p1x" / "run.json").read_text(encoding="utf-8"))
    assert run["status"] == "TIMEOUT" and "SolveTimeout" in run["diagnostics"]["peak_missing_reason"]
    assert (tmp_path / "direct_0p1x" / "summary.json").is_file()
    assert json.loads((tmp_path / "paths.json").read_text(encoding="utf-8"))["stages"][0]["status"] == "TIMEOUT"


def test_control_flow_exception_records_stage_and_path(monkeypatch, tmp_path):
    """_run_stage 本身抛异常：控制流仍把阶段与路径落盘并停跑。"""
    monkeypatch.setattr(t42b, "OUT", tmp_path)

    def boom(*args, **kwargs):
        raise ValueError("flow boom")

    monkeypatch.setattr(t42b, "_run_stage", boom)
    code, path = t42b._run_path(_CONFIG, 1.0)
    assert code == 1 and path["attempts"] == 1
    assert path["stages"][0]["status"] == "EXCEPTION" and "flow boom" in path["stages"][0]["reason"]
    saved = json.loads((tmp_path / "paths.json").read_text(encoding="utf-8"))
    assert saved["stages"][0]["status"] == "EXCEPTION" and saved["exit_code"] == 1
    assert (tmp_path / "direct_0p1x" / "summary.json").is_file()


_STAGE_DIR = ROOT / ".scratch" / "t42b"
_HAS_STAGE = _HAS_BASE and (_STAGE_DIR / "direct_0p1x" / "summary.json").is_file() and (_STAGE_DIR / "paths.json").is_file()
_NEEDS_STAGE = pytest.mark.skipif(not _HAS_STAGE, reason="需要 .scratch/t42b/ 的阶段工件")


def _copy_stage_tree(tmp_path):
    base_dst, stage_dst = tmp_path / ".scratch" / "t35" / "1x", tmp_path / ".scratch" / "t42b" / "direct_0p1x"
    base_dst.mkdir(parents=True)
    stage_dst.mkdir(parents=True)
    for name in ("state.npz", "frozen.pkl", "release.pkl", "run.json"):
        shutil.copy2(replay.BASE / name, base_dst / name)
    for name in ("state.npz", "frozen.pkl", "release.pkl", "run.json", "summary.json"):
        shutil.copy2(replay.STAGES / "direct_0p1x" / name, stage_dst / name)
    shutil.copy2(replay.STAGES / "precheck_direct_0p1x.json", tmp_path / ".scratch" / "t42b" / "precheck_direct_0p1x.json")
    shutil.copy2(replay.STAGES / "paths.json", tmp_path / ".scratch" / "t42b" / "paths.json")
    return base_dst, stage_dst


def _point_replay_at(monkeypatch, tmp_path, base_dst):
    monkeypatch.setattr(replay, "ROOT", tmp_path)
    monkeypatch.setattr(replay, "BASE", base_dst)
    monkeypatch.setattr(replay, "STAGES", tmp_path / ".scratch" / "t42b")
    monkeypatch.setattr(replay, "T31", ROOT / ".scratch" / "t31" / "run.json")
    monkeypatch.setattr(replay, "CASE", ROOT / "data" / "cases" / "vtt_pressurized.json")
    monkeypatch.setattr(replay, "OUT", tmp_path / "ledger.json")


@_NEEDS_STAGE
def test_replay_verify_requires_run_json_and_exits_two_when_missing(monkeypatch, tmp_path):
    """阶段 run.json 缺失：verify 判失配，main 写诊断 ledger、打印 BLOCKED_MISSING_SNAPSHOT、退出码 2。"""
    import signal

    base_dst, stage_dst = _copy_stage_tree(tmp_path)
    _point_replay_at(monkeypatch, tmp_path, base_dst)
    assert replay.verify()["ok"] is True
    (stage_dst / "run.json").unlink()
    checks = replay.verify()
    assert checks["ok"] is False and checks["stages"]["direct_0p1x"]["ok"] is False
    try:
        with pytest.raises(SystemExit) as exc:
            replay.main()
        assert exc.value.code == 2
    finally:
        signal.alarm(0)
    ledger = json.loads((tmp_path / "ledger.json").read_text(encoding="utf-8"))
    assert ledger["gates"]["hashes"]["status"] == "BLOCKED_MISSING_SNAPSHOT"


@_NEEDS_STAGE
def test_replay_verify_detects_tampered_run_json_and_precheck(monkeypatch, tmp_path):
    """阶段 run.json 或预检记录被改写：哈希失配，verify 判失败。"""
    base_dst, stage_dst = _copy_stage_tree(tmp_path)
    _point_replay_at(monkeypatch, tmp_path, base_dst)
    run_path = stage_dst / "run.json"
    original = run_path.read_bytes()
    run_path.write_bytes(original + b" ")
    assert replay.verify()["ok"] is False
    run_path.write_bytes(original)
    assert replay.verify()["ok"] is True
    pre = tmp_path / ".scratch" / "t42b" / "precheck_direct_0p1x.json"
    pre_original = pre.read_bytes()
    pre.write_bytes(pre_original + b" ")
    assert replay.verify()["ok"] is False
    pre.write_bytes(pre_original)
    assert replay.verify()["ok"] is True


def _forbid_residual(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("完整性失败时不得评价残差或加载快照")

    monkeypatch.setattr(replay, "evaluate_residual", forbidden)
    monkeypatch.setattr(replay, "load", forbidden)


@_NEEDS_STAGE
def test_truncated_summary_exits_two_before_any_snapshot_load(monkeypatch, tmp_path, capsys):
    """summary.json 截断：先比对字节哈希，不解析；写诊断账本、打印标记、退出码 2。"""
    import signal

    base_dst, stage_dst = _copy_stage_tree(tmp_path)
    _point_replay_at(monkeypatch, tmp_path, base_dst)
    _forbid_residual(monkeypatch)
    (stage_dst / "summary.json").write_text("{", encoding="utf-8")
    checks = replay.verify()
    assert checks["ok"] is False
    assert any("summary.json" in item for item in checks["stages"]["direct_0p1x"]["issues"])
    try:
        with pytest.raises(SystemExit) as exc:
            replay.main()
        assert exc.value.code == 2
    finally:
        signal.alarm(0)
    assert "BLOCKED_MISSING_SNAPSHOT" in capsys.readouterr().out
    ledger = json.loads((tmp_path / "ledger.json").read_text(encoding="utf-8"))
    assert ledger["gates"]["hashes"]["status"] == "BLOCKED_MISSING_SNAPSHOT"
    assert "book" not in ledger


@_NEEDS_STAGE
def test_corrupt_paths_json_exits_two_before_any_snapshot_load(monkeypatch, tmp_path, capsys):
    """paths.json 不可解析：记为完整性失败，不进入快照加载或残差评价。"""
    import signal

    base_dst, _stage_dst = _copy_stage_tree(tmp_path)
    _point_replay_at(monkeypatch, tmp_path, base_dst)
    _forbid_residual(monkeypatch)
    (tmp_path / ".scratch" / "t42b" / "paths.json").write_text("{", encoding="utf-8")
    checks = replay.verify()
    assert checks["ok"] is False and "不可解析" in checks["paths"]
    try:
        with pytest.raises(SystemExit) as exc:
            replay.main()
        assert exc.value.code == 2
    finally:
        signal.alarm(0)
    assert "BLOCKED_MISSING_SNAPSHOT" in capsys.readouterr().out
    ledger = json.loads((tmp_path / "ledger.json").read_text(encoding="utf-8"))
    assert ledger["gates"]["hashes"]["status"] == "BLOCKED_MISSING_SNAPSHOT"
    assert "不可解析" in ledger["identity"]["paths"]
