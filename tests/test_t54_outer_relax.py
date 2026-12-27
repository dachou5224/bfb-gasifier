"""ADR 0068：外层预计算输入欠松弛的合成测试。不跑全炉，不调用生产预计算。"""
from types import SimpleNamespace

import numpy as np
import pytest

from hamel.cases.config import SolverConfig
from hamel.solver.driver import (
    copy_reactor_state, mix_precalc_input, project_inactive_slots, solve_aligned,
)
from hamel.solver.gates import OuterMonitor, ResidualBlocks, outer_met
from hamel.solver.newton import IDENTITY
from hamel.solver.vector import ReactorState


def _state(fill=1.0, hover=2.0, free=3.0):
    ones = lambda shape: np.full(shape, fill, dtype=float)
    return ReactorState(
        ones((1, 2, 1)), ones((1, 1)), ones(1), ones(1), ones((1, 1)),
        np.full((1, 1), free), np.full((1, 1), hover),
        np.full((1, 1), free), np.full((1, 1), hover),
    )


def _frozen(hover=True, absent=False):
    return SimpleNamespace(
        hover=np.array([[hover]]), free_absent=np.array([[absent]]),
        a_free_per_s=np.zeros((1, 1)), a_hover_per_s=np.zeros((1, 1)),
        k_auf_per_s=np.array([0.1]), geometric_mass_kg=np.array([1.0]),
        m_dot_ab_kg_s=np.array([0.0]), drain_char_kg_s=np.array([0.0]),
        drain_ash_kg_s=0.0, fuel_bed_kg=np.zeros((1, 1)),
        bed_pressure_pa=np.array([1.0e5]),
    )


def test_relax_config_rejects_unapproved_values():
    assert SolverConfig().outer_precalc_relax == 1.0
    for bad in (True, 0.5, -0.25, 2.0):
        with pytest.raises(ValueError):
            SolverConfig(outer_precalc_relax=bad)
    assert SolverConfig(outer_precalc_relax=0.25).outer_precalc_relax == 0.25
    assert SolverConfig(outer_precalc_relax=0).outer_precalc_relax == 0.0


def test_omega_one_returns_solved_copy_without_mixing():
    previous, solved = _state(1.0), _state(5.0)
    mixed = mix_precalc_input(previous, solved, 1.0, _frozen())
    assert mixed.bed_temperature_k[0] == 5.0
    assert previous.bed_temperature_k[0] == 1.0
    assert solved.bed_temperature_k[0] == 5.0
    mixed.bed_temperature_k[0] = 9.0
    assert solved.bed_temperature_k[0] == 5.0


def test_quarter_recursion_and_original_arrays_unchanged():
    previous, solved = _state(0.0), _state(4.0)
    before_p = previous.bed_char_kg.copy()
    before_s = solved.bed_char_kg.copy()
    mixed = mix_precalc_input(previous, solved, 0.25, _frozen())
    assert mixed.bed_char_kg[0, 0] == pytest.approx(1.0)
    assert mixed.bed_temperature_k[0] == pytest.approx(1.0)
    np.testing.assert_array_equal(previous.bed_char_kg, before_p)
    np.testing.assert_array_equal(solved.bed_char_kg, before_s)


def test_exited_slot_is_projected_to_zero_and_does_not_revive():
    previous = _state(hover=4.0)
    solved = _state(hover=0.0)
    frozen_exit = _frozen(hover=False)
    after_exit = mix_precalc_input(previous, solved, 0.25, frozen_exit)
    assert after_exit.freeboard_char_hover_kg[0, 0] == 0.0
    stay_off = mix_precalc_input(after_exit, _state(hover=0.0), 0.25, frozen_exit)
    assert stay_off.freeboard_char_hover_kg[0, 0] == 0.0
    revived = mix_precalc_input(stay_off, _state(hover=8.0), 0.25, _frozen(hover=True))
    assert revived.freeboard_char_hover_kg[0, 0] == pytest.approx(2.0)


def test_project_uses_known_mask_only():
    state = _state(hover=5.0, free=6.0)
    projected = project_inactive_slots(state, _frozen(hover=False, absent=True))
    assert projected.freeboard_char_hover_kg[0, 0] == 0.0
    assert projected.freeboard_char_free_kg[0, 0] == 0.0
    assert state.freeboard_char_hover_kg[0, 0] == 5.0


class _Rule:
    transform = IDENTITY
    final = None

    def trial(self, trial):
        return True

    def explain(self, trial):
        return ""


def _aligned_loop(extra_gate=None, rounds_needed=2):
    config = SolverConfig(outer_round_limit=8)
    target = np.array([1.0, 0.5, 1100.0])
    blocks = ResidualBlocks(np.array([0]), np.array([1]), np.array([2]), 1.0, 1.0, 1.0e3)
    seen = {"consistent": 0, "refresh": []}

    def refresh(x, iteration, consistency):
        seen["refresh"].append((iteration, consistency, None if x is None else np.array(x, copy=True)))
        vector = np.array([1.2, 0.6, 1110.0]) if x is None else np.asarray(x, dtype=float)
        if iteration >= rounds_needed:
            vector = target.copy()
        return type("Opened", (), {"x": vector, "info": {"round": iteration}})()

    def consistent(values, iteration):
        seen["consistent"] += 1
        residual = np.asarray(values, dtype=float) - target
        return type("Checked", (), {"residual": residual, "blocks": blocks, "info": {"round": iteration}})()

    result = solve_aligned(
        refresh, lambda trial, opened: np.asarray(trial, dtype=float) - target,
        lambda opened: (blocks, np.ones(3), _Rule(), (1.0, 1.0, 1.0e3, 1.0)),
        lambda opened, values: OuterMonitor(values[2:3], values[1:2], values[1:2], values[0:1]),
        consistent, config, extra_gate=extra_gate,
    )
    return result, seen


def test_default_extra_gate_none_keeps_original_two_round_path():
    result, seen = _aligned_loop()
    assert result.status == "CONVERGED"
    assert result.rounds == 2
    assert seen["consistent"] == 1


def test_cross_round_pass_but_unrelaxed_step_blocks_withdrawal():
    calls = {"n": 0}

    def extra_gate(round_index, monitor, previous, refs, aligned):
        calls["n"] += 1
        del round_index, monitor, previous, refs, aligned
        return False

    result, seen = _aligned_loop(extra_gate=extra_gate, rounds_needed=5)
    assert result.status == "NOT_CONVERGED"
    assert seen["consistent"] == 0
    assert calls["n"] >= 4


def test_first_dual_pass_does_not_call_consistent_and_withdraws_once():
    state = {"relaxing": True, "withdrawn": 0, "unrelaxed": 0, "consistent_rounds": []}

    def extra_gate(round_index, monitor, previous, refs, aligned):
        if round_index < 4:
            return False
        if state["relaxing"]:
            if aligned:
                state["relaxing"] = False
                state["withdrawn"] += 1
            return False
        state["unrelaxed"] += 1
        if state["unrelaxed"] < 2:
            return False
        return aligned

    result, seen = _aligned_loop(extra_gate=extra_gate, rounds_needed=2)
    assert state["withdrawn"] == 1
    assert seen["consistent"] == 1
    assert result.status == "CONVERGED"
    assert result.rounds >= 6


def test_unrelaxed_monitor_uses_same_frozen_and_outer_met():
    frozen = _frozen()
    current = OuterMonitor(np.array([1100.0]), np.array([0.1]), np.array([1.0]), np.array([1.0]))
    previous = OuterMonitor(np.array([1100.05]), np.array([0.1]), np.array([1.0]), np.array([1.0]))
    assert outer_met(current, previous, m_dot_ref=1.0, n_dot_ref=1.0, m_tot=1.0,
                     temperature_tolerance=0.1, relative_tolerance=1.0e-4)
    far = OuterMonitor(np.array([1100.2]), np.array([0.1]), np.array([1.0]), np.array([1.0]))
    assert not outer_met(current, far, m_dot_ref=1.0, n_dot_ref=1.0, m_tot=1.0,
                         temperature_tolerance=0.1, relative_tolerance=1.0e-4)
    del frozen


def test_budget_stops_before_forty_first_production_call():
    from pathlib import Path
    import importlib.util
    path = Path(__file__).resolve().parents[1] / "reports" / "t54-outer-input-relaxation" / "budget.py"
    spec = importlib.util.spec_from_file_location("t54_budget", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    ledger = module.CallBudget(production_limit=40, bypass_limit=2)
    for _ in range(40):
        ledger.note_production()
    with pytest.raises(module.BudgetExceeded):
        ledger.note_production()
    bypass = module.CallBudget(production_limit=40, bypass_limit=2)
    bypass.note_bypass()
    bypass.note_bypass()
    with pytest.raises(module.BudgetExceeded):
        bypass.note_bypass()


def test_consistent_residual_failure_continues_under_original_rule():
    config = SolverConfig(outer_round_limit=3)
    target = np.array([1.0, 0.5, 1100.0])
    blocks = ResidualBlocks(np.array([0]), np.array([1]), np.array([2]), 1.0, 1.0, 1.0e3)
    seen = {"consistent": 0}

    def refresh(x, iteration, consistency):
        return type("Opened", (), {"x": target.copy(), "info": {}})()

    def consistent(values, iteration):
        seen["consistent"] += 1
        residual = np.array([1.0, 1.0, 1.0])
        return type("Checked", (), {"residual": residual, "blocks": blocks, "info": {}})()

    result = solve_aligned(
        refresh, lambda trial, opened: np.asarray(trial, dtype=float) - target,
        lambda opened: (blocks, np.ones(3), _Rule(), (1.0, 1.0, 1.0e3, 1.0)),
        lambda opened, values: OuterMonitor(values[2:3], values[1:2], values[1:2], values[0:1]),
        consistent, config,
    )
    assert seen["consistent"] >= 1
    assert result.status == "NOT_CONVERGED"


def test_relaxing_refresh_packs_true_solution_not_mixed_input():
    previous, solved = _state(0.0), _state(4.0)
    mixed = mix_precalc_input(previous, solved, 0.25, _frozen())
    packed_true = solved.bed_char_kg[0, 0]
    packed_mixed = mixed.bed_char_kg[0, 0]
    assert packed_true == 4.0
    assert packed_mixed == pytest.approx(1.0)
    assert packed_true != packed_mixed


def test_copy_reactor_state_is_independent():
    state = _state()
    copied = copy_reactor_state(state)
    copied.bed_char_kg[0, 0] = 99.0
    assert state.bed_char_kg[0, 0] == 1.0
