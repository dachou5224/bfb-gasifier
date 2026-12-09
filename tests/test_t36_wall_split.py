# -*- coding: utf-8 -*-
"""T36：分区壁面传热系数的诊断透传。ADR 0061。"""
from types import SimpleNamespace

import numpy as np
import pytest

from hamel.solver.driver import _wall_heat
from hamel.solver.precalc import PrecalcError, wall_coefficient
from hamel.solver.residual import _Context, wall_area_m2

BED_T = np.linspace(1100.0, 1180.0, 8)
FREE_T = np.linspace(1000.0, 1320.0, 8)
ARGS = (0.15, 0.2875, 0.15, 0.25)
LOSS = 21700.0
AMBIENT = 298.15


def _frozen(coefficient, ratio):
    return SimpleNamespace(
        n_bed=8, n_freeboard=8, bed_height_m=0.15, freeboard_height_m=0.2875,
        bed_diameter_m=0.15, freeboard_diameter_m=0.25,
        k_w_w_m2_k=coefficient, wall_kw_bed_ratio=ratio,
    )


def _state():
    return SimpleNamespace(bed_temperature_k=BED_T, freeboard_temperature_k=FREE_T)


def _residual(frozen):
    obj = object.__new__(_Context)
    obj.frozen, obj.state = frozen, _state()
    return obj


def _areas(zone, count, height):
    return np.array([wall_area_m2(zone, index, count, height, 0.15, 0.25) for index in range(count)])


def test_uniform_ratio_is_bit_identical():
    """r_W = 1.0 与原均一 k_W 路径逐位相同。"""
    assert wall_coefficient(BED_T, FREE_T, *ARGS, LOSS, adiabatic=False, bed_ratio=1.0) == \
        wall_coefficient(BED_T, FREE_T, *ARGS, LOSS, adiabatic=False)
    coefficient = wall_coefficient(BED_T, FREE_T, *ARGS, LOSS, adiabatic=False)
    frozen = _frozen(coefficient, 1.0)
    bed = _areas("bed", 8, 0.15)
    free = _areas("freeboard", 8, 0.2875)
    expected = 0.0
    for area, temperature in zip(bed, BED_T):
        expected += coefficient * area * (float(temperature) - AMBIENT)
    for area, temperature in zip(free, FREE_T):
        expected += coefficient * area * (float(temperature) - AMBIENT)
    assert _wall_heat(_state(), frozen) == expected
    residual = _residual(frozen)
    assert np.array_equal(residual._wall("bed"), coefficient * bed * (BED_T - AMBIENT))
    assert np.array_equal(residual._wall("freeboard"), coefficient * free * (FREE_T - AMBIENT))


@pytest.mark.parametrize("ratio", [2.0, 4.0])
def test_split_conserves_total_and_ratio(ratio):
    """r_W ≠ 1.0：总散热守恒，床区／自由空间 k_W 之比精确等于 r_W。"""
    free_coefficient = wall_coefficient(BED_T, FREE_T, *ARGS, LOSS, adiabatic=False, bed_ratio=ratio)
    assert _wall_heat(_state(), _frozen(free_coefficient, ratio)) == pytest.approx(LOSS, rel=1e-12)
    bed = _areas("bed", 8, 0.15)
    residual = _residual(_frozen(free_coefficient, ratio))
    per_cell_ratio = residual._wall("bed") / (free_coefficient * bed * (BED_T - AMBIENT))
    assert np.all(per_cell_ratio == ratio)
    assert (free_coefficient * ratio) / free_coefficient == ratio


@pytest.mark.parametrize("ratio", [0.0, -1.0])
def test_nonpositive_ratio_raises(ratio):
    with pytest.raises(PrecalcError):
        wall_coefficient(BED_T, FREE_T, *ARGS, LOSS, adiabatic=False, bed_ratio=ratio)
