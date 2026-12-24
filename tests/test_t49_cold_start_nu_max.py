# -*- coding: utf-8 -*-
"""ADR 0066：标准冷启动首轮内层上限 cold_start_first_nu_max 的校验、传播与作用范围。不跑全炉。"""
from __future__ import annotations

import numpy as np
import pytest

from hamel.cases.config import SolverConfig
from hamel.solver import driver, initial
from hamel.solver.gates import OuterMonitor, ResidualBlocks
from hamel.solver.newton import IDENTITY, NewtonResult

from test_initial_state import _M_REF, _system


class _Rule:
    transform = IDENTITY
    final = None

    def trial(self, trial):
        return bool(np.all(np.asarray(trial) > 0.0))

    def explain(self, trial):
        return "可行条件不满足"


def _tiny_loop(monkeypatch, seen):
    """与 test_driver 相同的三变量替身外层；记录每次 damped_newton 收到的上限。"""
    target = np.array([1.0, 0.5, 1100.0])
    blocks = ResidualBlocks(np.array([0]), np.array([1]), np.array([2]), 1.0, 1.0, 1.0e3)

    def fake(x0, evaluate, scales, converged, feasible, merit_of, config, *args, **kwargs):
        seen.append(int(config.nu_max))
        x = np.asarray(target, dtype=float)
        return NewtonResult("CONVERGED", "", x, x - target, 1, 0.0)

    monkeypatch.setattr(driver, "damped_newton", fake)

    def refresh(x, iteration, consistency):
        vector = np.array([1.2, 0.6, 1110.0]) if x is None else np.asarray(x, dtype=float)
        return type("Opened", (), {"x": vector, "info": {"round": iteration}})()

    def consistent(values, iteration):
        return type("Checked", (), {"residual": np.asarray(values) - target, "blocks": blocks, "info": {}})()

    return dict(refresh=refresh, evaluate=lambda trial, opened: np.asarray(trial) - target,
                prepare=lambda opened: (blocks, np.ones(3), _Rule(), (1.0, 1.0, 1.0e3, 1.0)),
                monitor_from=lambda opened, values: OuterMonitor(values[2:3], values[1:2], values[1:2], values[0:1]), consistent=consistent)


def test_config_default_and_validation():
    config = SolverConfig()
    assert config.nu_max == 200 and config.cold_start_first_nu_max == 300
    for bad in (0, -1, 2.5, True, "300"):
        with pytest.raises(ValueError):
            SolverConfig(cold_start_first_nu_max=bad)


def test_first_config_only_applies_to_round_one(monkeypatch):
    seen = []
    loop = _tiny_loop(monkeypatch, seen)
    config = SolverConfig()
    result = driver.solve_aligned(loop["refresh"], loop["evaluate"], loop["prepare"], loop["monitor_from"], loop["consistent"], config,
                                  first_config=SolverConfig(nu_max=config.cold_start_first_nu_max))
    assert result.status == "CONVERGED" and len(seen) >= 2
    assert seen[0] == 300 and all(v == 200 for v in seen[1:])


def test_solve_aligned_without_first_config_keeps_original_behaviour(monkeypatch):
    seen = []
    loop = _tiny_loop(monkeypatch, seen)
    result = driver.solve_aligned(loop["refresh"], loop["evaluate"], loop["prepare"], loop["monitor_from"], loop["consistent"], SolverConfig())
    assert result.status == "CONVERGED" and seen and all(v == 200 for v in seen)


def test_solid_initial_newton_keeps_nu_max_200(monkeypatch):
    frozen, state, context = _system()
    seen = []
    real = initial.damped_newton

    def spy(*args, **kwargs):
        seen.append(int(args[6].nu_max))
        return real(*args, **kwargs)

    monkeypatch.setattr(initial, "damped_newton", spy)
    initial.solve_solids(state, frozen, context, _M_REF, config=SolverConfig())
    initial.solve_solids(state, frozen, context, _M_REF)
    assert seen == [200, 200]


@pytest.mark.parametrize("route", ["cold", "restart", "nested"])
def test_solve_case_passes_first_config_only_for_standard_cold_start(monkeypatch, route):
    captured = {}

    class _Stop(Exception):
        pass

    def fake_aligned(*args, **kwargs):
        captured["first"] = kwargs.get("first_config")
        raise _Stop  # 记录传入的首轮配置后立即停止，不进入预计算与外层

    monkeypatch.setattr(driver, "solve_aligned", fake_aligned)
    kwargs = {}
    if route in ("restart", "nested"):  # 只借用已保存快照满足入口校验；solve_aligned 已被替身截停，不发生预计算
        import pickle
        from pathlib import Path
        folder = Path(".scratch/t31" if route == "restart" else ".scratch/t48/s16_coldstart")
        if not (folder / "frozen.pkl").is_file():
            pytest.skip(f"缺少本地快照 {folder}")
        frozen = pickle.loads((folder / "frozen.pkl").read_bytes())
        state = driver.unpack_state(np.load(folder / "state.npz")["x"], frozen)
        release = pickle.loads((folder / "release.pkl").read_bytes()) if (folder / "release.pkl").is_file() else None
        kwargs["restart" if route == "restart" else "nested_start"] = (state, frozen, release)
    with pytest.raises(_Stop):
        driver.solve_case("data/cases/vtt_pressurized.json", "1", **kwargs)
    if route == "cold":
        assert captured["first"] is not None and captured["first"].nu_max == 300 and captured["first"].cold_start_first_nu_max == 300
    else:
        assert captured["first"] is None
