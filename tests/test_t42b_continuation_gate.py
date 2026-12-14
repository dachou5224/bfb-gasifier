# -*- coding: utf-8 -*-
"""T42b 延拓门控：默认拒绝，只放行三条精确白名单；0.2× 与续接的执行顺序。ADR 0063 第 4 项。"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t42b_run", ROOT / "reports" / "t42b-r8-rate-scale-coupled-diagnostic" / "run.py")
t42b = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(t42b)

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
