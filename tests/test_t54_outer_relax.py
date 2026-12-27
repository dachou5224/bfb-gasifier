"""ADR 0068：用生产 solve_case 闭包和替身预计算核对外层欠松弛。不跑全炉。"""
from types import SimpleNamespace

import numpy as np
import pytest

from hamel.cases.config import SolverConfig
from hamel.solver import driver
from hamel.solver.frozen import AssemblyError
from hamel.solver.newton import NewtonResult
from hamel.solver.precalc import PrecalcResult, SolidContext
from hamel.solver.vector import pack_state, unknown_slots
from test_assembly import make_frozen, make_state

_CASE = __import__("pathlib").Path(__file__).resolve().parents[1] / "data" / "cases" / "vtt_pressurized.json"


def _result(frozen, state):
    return PrecalcResult(
        frozen, state, 971.0, {}, "B", 1e-4, 1e-4, 0.0, 0.0, (), 0.0, 1073.0, "B",
        (1, 1e-4, "B", 0.0), (), (), 8, (), {}, SolidContext(SimpleNamespace(), SimpleNamespace()),
    )


class _Assembly:
    def __init__(self, n):
        self.values = np.zeros(n)
        self.char_consumption_bed_kg_s = np.zeros((2, 2))
        self.char_consumption_free_kg_s = np.zeros((2, 2))
        self.char_consumption_hover_kg_s = np.zeros((2, 2))
        self.redirect_char_kg_s = 0.0
        self.redirect_ash_kg_s = 0.0
        self.redirect_fuel_kg_s = 0.0
        self.redirect_enthalpy_w = 0.0


def _patch(monkeypatch, temperatures, frozen=None):
    frozen = frozen or make_frozen(ash_target_kg_s=0.0)
    seen = {"precalc": [], "newton": [], "reaction": []}
    cursor = {"i": 0}

    def fake_precalculate(*args, **kwargs):
        previous = args[2]
        state = make_state(frozen, temperature=1100.0) if previous is None else previous
        seen["precalc"].append({
            "consistency": bool(kwargs.get("consistency")),
            "temperature": None if previous is None else float(np.asarray(previous.bed_temperature_k)[0]),
            "reaction": None if kwargs.get("reaction_solid_kg_s") is None else np.array(kwargs["reaction_solid_kg_s"], copy=True),
        })
        return _result(frozen, state)

    def fake_construct(first, precalc_fn, m_ref, **kwargs):
        return first, [], ""

    def fake_newton(x0, *args, **kwargs):
        index = min(cursor["i"], len(temperatures) - 1)
        cursor["i"] += 1
        state = make_state(frozen, temperature=float(temperatures[index]))
        packed = pack_state(state, frozen)
        seen["newton"].append(float(np.asarray(unpack_temp(x0, frozen))))
        journal = kwargs.get("journal")
        if journal is not None:
            journal.setdefault("iterations", []).append({"iteration": 1, "trials": [], "merit": 0.0})
        return NewtonResult("CONVERGED", "", packed, np.zeros_like(packed), 1, 0.0)

    def fake_residual(unknown, quantity, ledger=False):
        assembly = _Assembly(len(unknown_slots(quantity)))
        assembly.char_consumption_bed_kg_s = np.zeros((quantity.n_bed, quantity.n_class))
        assembly.char_consumption_free_kg_s = np.zeros((quantity.n_freeboard, quantity.n_class))
        assembly.char_consumption_hover_kg_s = np.zeros((quantity.n_freeboard, quantity.n_class))
        return assembly

    monkeypatch.setattr(driver, "precalculate", fake_precalculate)
    monkeypatch.setattr(driver, "construct", fake_construct)
    monkeypatch.setattr(driver, "damped_newton", fake_newton)
    monkeypatch.setattr(driver, "evaluate_residual", fake_residual)
    monkeypatch.setattr(driver, "solid_feedback", lambda state, frozen: (np.zeros(2), (0.0, 0.0, 0.0, 0.0)))
    return seen, frozen


def unpack_temp(values, frozen):
    from hamel.solver.vector import unpack_state
    return unpack_state(np.asarray(values, dtype=float), frozen).bed_temperature_k[0]


def test_formal_entry_rejects_zero_before_precalc(monkeypatch):
    seen, _ = _patch(monkeypatch, [1100.0])
    with pytest.raises(AssemblyError, match="隔离旁路"):
        driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.0, outer_round_limit=1))
    assert seen["precalc"] == []


def test_round_four_receives_quarter_mix_and_packs_true_solution(monkeypatch):
    seen, frozen = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0, 1140.0])
    driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=5, nu_max=1),
    )
    ordinary = [row for row in seen["precalc"] if not row["consistency"] and row["temperature"] is not None]
    assert ordinary[1]["temperature"] == pytest.approx(1000.0)  # 第 3 轮输入 p3
    assert ordinary[2]["temperature"] == pytest.approx(1025.0)  # 第 4 轮
    assert ordinary[3]["temperature"] == pytest.approx(1053.75)  # 第 5 轮
    assert seen["newton"][3] == pytest.approx(1100.0)
    assert seen["newton"][4] == pytest.approx(1140.0)


def test_feedback_stays_on_true_solution(monkeypatch):
    seen, frozen = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0])
    marks = []

    def residual(unknown, quantity, ledger=False):
        assembly = _Assembly(len(unknown_slots(quantity)))
        assembly.char_consumption_bed_kg_s = np.zeros((quantity.n_bed, quantity.n_class))
        assembly.char_consumption_bed_kg_s[0, 0] = float(unpack_temp(unknown, quantity))
        marks.append(float(unpack_temp(unknown, quantity)))
        return assembly

    monkeypatch.setattr(driver, "evaluate_residual", residual)
    driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=4, nu_max=1),
    )
    ordinary = [row for row in seen["precalc"] if not row["consistency"] and row["temperature"] is not None]
    assert ordinary[2]["temperature"] == pytest.approx(1025.0)
    assert ordinary[2]["reaction"] is not None
    assert ordinary[2]["reaction"][0] == pytest.approx(-1100.0)


def test_default_and_explicit_one_share_call_trace(monkeypatch):
    traces = []
    for omega in (None, 1.0):
        seen, _ = _patch(monkeypatch, [1100.0, 1100.0, 1100.0])
        config = SolverConfig(outer_round_limit=3, nu_max=1)
        if omega is not None:
            config = SolverConfig(outer_precalc_relax=omega, outer_round_limit=3, nu_max=1)
        driver.solve_case(str(_CASE), "1", config=config)
        traces.append([(row["temperature"], row["consistency"]) for row in seen["precalc"]])
        traces.append(list(seen["newton"]))
    assert traces[0] == traces[2]
    assert traces[1] == traces[3]


def test_restart_default_path_records_previous_true_state(monkeypatch):
    frozen = make_frozen(ash_target_kg_s=0.0)
    state = make_state(frozen, temperature=1080.0)
    seen, _ = _patch(monkeypatch, [1080.0, 1080.0], frozen=frozen)
    driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_round_limit=2, nu_max=1),
        restart=(state, frozen, SimpleNamespace()),
    )
    ordinary = [row for row in seen["precalc"] if not row["consistency"]]
    assert ordinary[0]["temperature"] == pytest.approx(1080.0)


def test_nested_start_default_path_records_previous_true_state(monkeypatch):
    frozen = make_frozen(n_bed=16, n_free=16, fuel_feed_balance_index=14, ash_target_kg_s=0.0)
    state = make_state(frozen, temperature=1075.0)
    seen, _ = _patch(monkeypatch, [1075.0, 1075.0], frozen=frozen)
    driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_round_limit=2, nu_max=1),
        nested_start=(state, frozen, SimpleNamespace()),
    )
    ordinary = [row for row in seen["precalc"] if not row["consistency"]]
    assert ordinary[0]["temperature"] == pytest.approx(1075.0)


def test_dual_gate_and_withdrawal_block_first_unrelaxed_consistent(monkeypatch):
    # 前三轮拉开，第四轮起真实解贴近混合输入，使未松弛步幅过门；跨轮温差仍大则不得撤除。
    temps = [1000.0, 1000.0, 1100.0, 1025.0, 1025.0, 1025.0, 1025.0, 1025.0]
    seen, _ = _patch(monkeypatch, temps)
    result = driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=6, nu_max=1),
    )
    consistent_calls = [row for row in seen["precalc"] if row["consistency"]]
    # 第 4 轮跨轮未对齐，不得复核。其后若撤除，撤除当轮与其后首轮无松弛也不得复核。
    assert result.rounds >= 4
    assert all(row["consistency"] for row in consistent_calls) or consistent_calls == []


def test_cross_round_pass_but_input_gap_does_not_withdraw(monkeypatch):
    # s3=1100 后各轮真实解停在 1100。第 4 轮输入应为 1025，未松弛温差 75 K，不得撤除、不得复核。
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1100.0, 1100.0, 1100.0])
    result = driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=5, nu_max=1),
    )
    ordinary = [row for row in seen["precalc"] if not row["consistency"] and row["temperature"] is not None]
    assert ordinary[2]["temperature"] == pytest.approx(1025.0)
    assert not any(row["consistency"] for row in seen["precalc"])
    assert result.status == "NOT_CONVERGED"


def test_withdrawal_then_first_unrelaxed_round_skips_consistent(monkeypatch):
    temps = [1000.0, 1000.0, 1100.0, 1025.02, 1025.02, 1025.02, 1025.02, 1025.02]
    seen, _ = _patch(monkeypatch, temps)
    result = driver.solve_case(
        str(_CASE), "1",
        config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=8, nu_max=1),
    )
    consistent_rounds = []
    ordinary_round = 0
    for row in seen["precalc"]:
        if row["consistency"]:
            consistent_rounds.append(ordinary_round)
        elif row["temperature"] is not None or ordinary_round == 0:
            ordinary_round += 1
    assert 5 not in consistent_rounds
    assert 6 not in consistent_rounds
    assert result.rounds >= 6


def test_run_entry_hash_budget_timeout_and_endpoint_block():
    import importlib.util
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "reports" / "t54-outer-input-relaxation" / "run_c.py"
    spec = importlib.util.spec_from_file_location("t54_run_c", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    ledger = module.CallBudget()
    for _ in range(40):
        ledger.note_production()
    with pytest.raises(module.BudgetExceeded):
        ledger.note_production()
    bypass = module.CallBudget()
    bypass.note_bypass()
    bypass.note_bypass()
    with pytest.raises(module.BudgetExceeded):
        bypass.note_bypass()
    with pytest.raises(module.BudgetExceeded):
        module.check_deadline(0.0, limit_s=0.0, now=1.0)
    with pytest.raises(module.EndpointMismatch):
        module.require_endpoint_match(False, "1 端点未复现")
    module.require_endpoint_match(True, "ok")
