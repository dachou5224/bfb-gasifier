# -*- coding: utf-8 -*-
"""T42b：R8 反应进度诊断乘子的透传与单因素隔离。ADR 0063。

四组离线用例：默认 1.0 逐位一致、历史冻结量回退 1.0、0.1× 固定态严格单因素隔离、
非法值拒绝，以及 solve_case 全链透传（轻量桩替换预计算）。不启动全炉求解。
"""

from __future__ import annotations

import dataclasses
import pickle
from pathlib import Path

import numpy as np
import pytest

from hamel.solver import driver
from hamel.solver.frozen import FrozenQuantities
from hamel.solver.precalc import PrecalcError, SolidContext, precalculate
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import unknown_slots, unpack_state

ROOT = Path(__file__).resolve().parents[1]
SNAP = ROOT / ".scratch" / "t35" / "1x"
CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
_JG = ("CO", "H2O", "H2", "CO2")
_NEEDS_SNAPSHOT = pytest.mark.skipif(
    not (SNAP / "state.npz").is_file() or not (SNAP / "frozen.pkl").is_file(),
    reason="需要 .scratch/t35/1x/ 的闭合 A 收敛快照（任务卡 B 项）",
)


def _snapshot():
    return np.load(SNAP / "state.npz")["x"], pickle.loads((SNAP / "frozen.pkl").read_bytes())


def _book(result) -> dict:
    """反应账：(zone, cell, phase, reaction, phi, tar) → {物种: 带符号 q}。"""
    return {(r["zone"], r["cell"], r["phase"], r["reaction"], r["phi"], r["tar"]): r["q"] for r in result.ledger}


def _site(slot) -> tuple:
    """残差槽位与反应账的同一坐标：自由空间记为 free。"""
    return (slot.zone, slot.balance_index, "free" if slot.zone == "freeboard" else slot.phase, slot.species)


@_NEEDS_SNAPSHOT
def test_default_scale_is_bit_identical():
    """1.0 与原始冻结态逐位一致：显式 1.0 不引入任何数值扰动。"""
    values, frozen = _snapshot()
    assert getattr(frozen, "r8_rate_scale", None) == 1.0
    base = evaluate_residual(values, frozen, ledger=True)
    explicit = evaluate_residual(values, dataclasses.replace(frozen, r8_rate_scale=1.0), ledger=True)
    assert np.array_equal(base.values, explicit.values)
    assert _book(base) == _book(explicit)


@_NEEDS_SNAPSHOT
def test_historical_frozen_without_the_field_falls_back_to_one(monkeypatch):
    """不含该字段的历史 frozen.pkl 回退到 1.0（ADR 0063 第 2 项的 getattr 写法）。"""
    values, frozen = _snapshot()
    legacy = dataclasses.replace(frozen)
    object.__delattr__(legacy, "r8_rate_scale")
    monkeypatch.delattr(FrozenQuantities, "r8_rate_scale")  # 同时去掉类默认值，模拟旧 pickle
    assert not hasattr(legacy, "r8_rate_scale")
    base = evaluate_residual(values, frozen, ledger=True)
    again = evaluate_residual(values, legacy, ledger=True)
    assert np.array_equal(base.values, again.values)
    assert _book(base) == _book(again)


@_NEEDS_SNAPSHOT
def test_tenth_scale_isolates_r8_only():
    """0.1×：R8 账逐位 ×0.1，其余反应账与固相／能量槽逐位不变，只有四个气相槽移动。"""
    values, frozen = _snapshot()
    base = evaluate_residual(values, frozen, ledger=True)
    tenth_result = evaluate_residual(values, dataclasses.replace(frozen, r8_rate_scale=0.1), ledger=True)
    one, tenth = _book(base), _book(tenth_result)
    assert set(one) == set(tenth)
    r8 = [key for key in one if key[3] == "R8"]
    assert len(r8) == 24  # 8 格 × 2 相 + 8 格自由空间
    for key in r8:  # R8 的计量系数为 ±1，乘 0.1 无舍入，逐位相等
        assert tenth[key] == {name: 0.1 * value for name, value in one[key].items()}
    for key in one:
        if key[3] != "R8":
            assert tenth[key] == one[key], key
    delta = tenth_result.values - base.values
    slots = unknown_slots(frozen)
    moved = [slot for slot in slots if delta[slot.index] != 0.0]
    assert all(slot.kind == "gas_outflow" for slot in moved)  # 固相、能量槽逐位不变
    assert all(slot.species in _JG for slot in moved)
    source = {(key[0], key[1], key[2], name): tenth[key][name] - one[key][name] for key in r8 for name in one[key]}
    expected = {_site(slot) for slot in slots if slot.kind == "gas_outflow" and source.get(_site(slot), 0.0) != 0.0}
    assert {_site(slot) for slot in moved} == expected
    worst = max(abs(abs(delta[slot.index]) - abs(source[_site(slot)])) for slot in moved)
    assert worst <= 1.0e-15, worst  # 差值只来自残差求和的舍入（约 1e-18），不是模型项
    for key in r8:  # 计量对称在残差槽上同样成立
        zone, cell, phase = key[0], key[1], key[2]
        cell_delta = {name: source[(zone, cell, phase, name)] for name in _JG}
        assert cell_delta["CO"] == pytest.approx(cell_delta["H2O"], rel=1e-12, abs=1e-300)
        assert cell_delta["H2"] == pytest.approx(cell_delta["CO2"], rel=1e-12, abs=1e-300)
        assert cell_delta["CO"] == pytest.approx(-cell_delta["H2"], rel=1e-12, abs=1e-300)


@pytest.mark.parametrize("scale", [0.0, -0.1, float("nan"), float("inf")])
def test_invalid_scale_raises_precalc_error(scale):
    """非法值在加载工况之前即被拒绝（ADR 0063 第 1 项）。"""
    with pytest.raises(PrecalcError):
        precalculate(str(CASE), "1", None, r8_rate_scale=scale)


@_NEEDS_SNAPSHOT
def test_solve_case_passes_the_scale_through_the_whole_chain(monkeypatch):
    """外层轮、2(b) 复算、置零复检与最终 ledger 评价都收到同一 0.1。

    预计算与残差值都用轻量桩替换：物理预计算要数分钟，残差门则由前三项用例保证。
    桩仍逐次记录调用点收到的 ``frozen.r8_rate_scale``，这就是本用例的对象。
    """
    values, frozen = _snapshot()
    release = pickle.loads((SNAP / "release.pkl").read_bytes())
    scaled = dataclasses.replace(frozen, r8_rate_scale=0.1)
    zero = next(slot for slot in unknown_slots(frozen) if slot.kind == "char" and values[slot.index] == 0.0)
    nudged = np.array(values, dtype=float, copy=True)
    nudged[zero.index] = -1.0e-16  # 触发 ADR 0058 第 2 项的置零复检路径
    restart = (unpack_state(nudged, scaled), scaled, release)
    seen = {"precalc": [], "residual": []}

    def fake_precalc(*args, **kwargs):
        seen["precalc"].append({"consistency": bool(kwargs["consistency"]), "scale": kwargs["r8_rate_scale"]})
        return _Result(scaled, unpack_state(nudged, scaled), release)

    def fake_residual(unknown, quantity, ledger=False):
        seen["residual"].append({"ledger": bool(ledger), "scale": float(getattr(quantity, "r8_rate_scale", -1.0))})
        return _Assembly(len(unknown_slots(quantity)), ledger, len(quantity.diameter_m))

    monkeypatch.setattr(driver, "precalculate", fake_precalc)
    monkeypatch.setattr(driver, "evaluate_residual", fake_residual)
    config = dataclasses.replace(driver.assemble_case(str(CASE), "1").solver, outer_round_limit=4)
    result = driver.solve_case(str(CASE), "1", config=config, r8_rate_scale=0.1, restart=restart)

    assert result.status == "CONVERGED"
    assert seen["precalc"] and all(item["scale"] == 0.1 for item in seen["precalc"])
    assert seen["precalc"][0]["consistency"] is False
    assert sum(item["consistency"] for item in seen["precalc"]) >= 2  # 2(b) 复算与置零复检各一次
    assert result.diagnostics["negative_floor"]["applied"] is True
    assert result.diagnostics["negative_floor"]["components"][0][0] == zero.name
    assert all(item["scale"] == 0.1 for item in seen["residual"])
    assert any(item["ledger"] for item in seen["residual"])  # 收敛解上的最终反应账


class _Result:
    """预计算结果的替身：只提供求解驱动读取的字段，冻结量与状态是真的。"""

    def __init__(self, frozen, state, release):
        self.frozen, self.state = frozen, state
        self.t_ad_k, self.y_ad, self.geldart = 1200.0, {}, "B"
        self.d_bar_m = self.d_sv_m = 1.0e-3
        self.bottom_residual_kg_s = 0.0
        self.f0_a_kg_s, self.release_to_gas, self.t_init_k = 0.0, 0.0, 1200.0
        self.hover_balance, self.yield_notes, self.slip_ratios, self.substep_history = (), (), (), ()
        self.hydro_group, self.geldart_record = "B", (1, 1.0e-3, "B", 0.0)
        self.bed_intervals, self.reported = 8, {}
        self.solid_context = SolidContext(driver.assemble_case(str(CASE), "1"), release)


class _Assembly:
    """残差装配的替身：全零残差，只为走通外层、2(b)、置零复检与最终账的调用链。"""

    def __init__(self, size, ledger, n_class):
        self.values = np.zeros(size)
        self.ledger = [] if ledger else None
        self.m_inert_bed_kg = np.zeros(8)
        self.char_consumption_bed_kg_s = np.zeros((8, n_class))
        self.char_consumption_free_kg_s = np.zeros((8, n_class))
        self.char_consumption_hover_kg_s = np.zeros((8, n_class))
        self.redirect_char_kg_s = self.redirect_ash_kg_s = self.redirect_fuel_kg_s = self.redirect_enthalpy_w = 0.0
        self.redirect_char_by_class_kg_s = self.redirect_ash_by_class_kg_s = self.redirect_fuel_by_class_kg_s = None
        self.gas_suspension_mol_s = self.gas_bubble_mol_s = self.gas_free_mol_s = self.gas_exchange_mol_s = None
