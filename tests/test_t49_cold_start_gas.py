# -*- coding: utf-8 -*-
"""T49 ADR 0065 v2：平衡基底 + 内部释放输运下界的标准冷启动气相初值。"""
from __future__ import annotations
from types import SimpleNamespace
import numpy as np
import pytest

from hamel.properties.data import GAS_SPECIES
from hamel.solver import initial
from hamel.solver.initial import SolidSolve, construct
from hamel.solver.newton import build_transform
from hamel.solver.precalc import PrecalcError, cold_start_gas
from hamel.solver.vector import unknown_slots

from test_assembly import make_frozen, make_state

INDEX = {name: i for i, name in enumerate(GAS_SPECIES)}
NS = len(GAS_SPECIES)


def _frozen(n_bed, n_free, share=0.6, secondary_index=0, bed_sources=None, free_sources=None,
            species="C10H8", **overrides):
    bed = np.zeros((n_bed, NS)); free = np.zeros((n_free, NS))
    for cell, value in (bed_sources or {}).items():
        bed[cell, INDEX[species]] = value
    for cell, value in (free_sources or {}).items():
        free[cell, INDEX[species]] = value
    if n_bed > 8:
        overrides.setdefault("fuel_feed_balance_index", n_bed - 2)
    return make_frozen(n_bed=n_bed, n_free=n_free, feed_to_suspension=share,
                       secondary_balance_index=secondary_index,
                       pyro_bed_mol_s=bed, pyro_freeboard_mol_s=free, **overrides)


def _base(n_bed, n_free, bed_totals=None, free=None):
    """平衡基底：bed_totals[(cell, species)] 为该格床气总流；相分配故意用 0.3/0.7 以检验重分相。"""
    bed = np.zeros((n_bed, 2, NS)); free_arr = np.zeros((n_free, NS))
    for (cell, sp), value in (bed_totals or {}).items():
        bed[cell, 0, sp] = 0.3 * value
        bed[cell, 1, sp] = 0.7 * value
    for (cell, sp), value in (free or {}).items():
        free_arr[cell, sp] = value
    return bed, free_arr


def test_s16_topology_release_below_feed_lifts_both_phases_with_equal_fraction():
    share = 0.65
    frozen = _frozen(16, 16, share=share, secondary_index=13,
                     bed_sources={15: 1.0e-3, 14: 2.0e-3, 3: 0.5e-3}, free_sources={15: 1.0e-5})
    base_bed, base_free = _base(16, 16, bed_totals={(c, INDEX["CO"]): 0.2 for c in range(16)},
                                free={(c, INDEX["CO"]): 0.3 for c in range(16)})
    bed, free = cold_start_gas(base_bed, base_free, frozen)
    sp = INDEX["C10H8"]
    assert bed.shape == (16, 2, NS) and free.shape == (16, NS)
    # 进料格 bed 14 之下的 bed 15 有释放：两相与上游格均严格正；床顶合流后自由空间全部为正。
    assert np.all(bed[:, :, sp] > 0.0) and np.all(free[:, sp] > 0.0)
    assert bed[15, 0, sp] == pytest.approx(share * 1.0e-3)
    assert bed[15, 1, sp] == pytest.approx((1.0 - share) * 1.0e-3)
    assert bed[14, 0, sp] == pytest.approx(share * 3.0e-3)
    assert bed[3, 0, sp] == pytest.approx(share * 3.5e-3)
    # 两相摩尔分数一致（内部释放按 share 分相、基底同组成重分相）。
    frac_s = bed[:, 0, :] / bed[:, 0, :].sum(axis=1, keepdims=True)
    frac_b = bed[:, 1, :] / bed[:, 1, :].sum(axis=1, keepdims=True)
    assert np.allclose(frac_s, frac_b)
    # 平衡基底按冻结 share 对齐分相（不是保留输入里的 0.3/0.7）。
    assert bed[0, 0, INDEX["CO"]] == pytest.approx(share * 0.2)
    assert bed[0, 1, INDEX["CO"]] == pytest.approx((1.0 - share) * 0.2)
    # 自由空间：基底在下、床顶合流向上累计内部释放。
    assert free[15, sp] == pytest.approx(3.5e-3 + 1.0e-5)
    assert free[0, sp] == pytest.approx(3.5e-3 + 1.0e-5)


def test_8x8_dominant_species_not_double_counted_o2_and_ar():
    share = 0.7
    co, ar, o2 = INDEX["CO"], INDEX["Ar"], INDEX["O2"]
    pyro = np.zeros((8, NS)); pyro[7, co] = 0.01; pyro[7, INDEX["C10H8"]] = 2.0e-3
    free_pyro = np.zeros((8, NS)); free_pyro[2, INDEX["C10H8"]] = 3.0e-6
    frozen = make_frozen(n_bed=8, n_free=8, feed_to_suspension=share, secondary_balance_index=6,
                         pyro_bed_mol_s=pyro, pyro_freeboard_mol_s=free_pyro)
    bed_totals = {}
    for c in range(8):
        bed_totals[(c, co)] = 1.0
        bed_totals[(c, o2)] = 1.0e-23
    base_bed, base_free = _base(8, 8, bed_totals=bed_totals,
                                free={(c, co): 1.2 for c in range(8)} | {(c, o2): 0.5e-23 for c in range(8)})
    bed, free = cold_start_gas(base_bed, base_free, frozen)
    # CO：max(平衡, 内部释放累计)，不重复叠加为 share*(1.0+0.01)。
    assert bed[7, 0, co] == pytest.approx(share * 1.0)
    assert bed[0, 0, co] == pytest.approx(share * 1.0)
    assert free[0, co] == pytest.approx(1.2)
    # O2：热解释放为 0，保留平衡还原态极小值，不引入一次风未反应氧；Ar 精确 0。
    assert np.allclose(bed[:, 0, o2], share * 1.0e-23, rtol=1e-12)
    assert np.allclose(bed[:, 1, o2], (1.0 - share) * 1.0e-23, rtol=1e-12)
    assert np.allclose(free[:, o2], 0.5e-23, rtol=1e-12)
    assert np.all(bed[:, :, ar] == 0.0) and np.all(free[:, ar] == 0.0)
    # Ar 在 build_transform 中不变换；有源物种进入对数坐标。
    small = _frozen(2, 2, share=0.6)
    slots = unknown_slots(small)
    v = np.zeros(len(slots))
    for slot in slots:
        if slot.kind == "gas_outflow" and slot.species == "C10H8":
            v[slot.index] = 1.0e-9
        elif slot.kind == "temperature":
            v[slot.index] = 1000.0
    transform = build_transform(slots, v, 0.8)
    ar_slots = {s.index for s in slots if s.species == "Ar"}
    tar_slots = {s.index for s in slots if s.species == "C10H8"}
    assert not ar_slots & set(transform.log.tolist() + transform.power.tolist())
    assert tar_slots <= set(transform.log.tolist())
    # 源随位置移动：底格源移到上一格后，最底格不再有该源，上游累计不变。
    pyro2 = np.zeros((8, NS)); pyro2[6, INDEX["C10H8"]] = 2.0e-3
    moved = make_frozen(n_bed=8, n_free=8, feed_to_suspension=share, secondary_balance_index=6,
                        pyro_bed_mol_s=pyro2, pyro_freeboard_mol_s=free_pyro)
    bed2, _ = cold_start_gas(base_bed, base_free, moved)
    sp = INDEX["C10H8"]
    assert bed2[7, 0, sp] == 0.0 and bed[7, 0, sp] > 0.0
    assert bed2[5, 0, sp] == pytest.approx(bed[5, 0, sp])


def test_permutation_trace_errors_and_construct_only_replaces_gas(monkeypatch):
    share = 0.4
    frozen = _frozen(3, 5, share=share, secondary_index=2, bed_sources={2: 1.0e-5, 0: 4.0e-6},
                     free_sources={4: 1.0e-30}, species="H2S")
    base_bed, base_free = _base(3, 5, bed_totals={(1, INDEX["N2"]): 0.5}, free={(0, INDEX["N2"]): 0.8})
    bed, free = cold_start_gas(base_bed, base_free, frozen)
    # 物种置换：同步置换基底物种轴与冻结量 pyro 物种轴，输出等价。
    order = np.arange(NS); order[[INDEX["C10H8"], INDEX["Ar"]]] = order[[INDEX["Ar"], INDEX["C10H8"]]]
    perm = make_frozen(n_bed=3, n_free=5, feed_to_suspension=share, secondary_balance_index=2,
                       pyro_bed_mol_s=frozen.pyro_bed_mol_s[:, order],
                       pyro_freeboard_mol_s=frozen.pyro_freeboard_mol_s[:, order])
    bed_p, free_p = cold_start_gas(base_bed[:, :, order], base_free[:, order], perm)
    assert np.array_equal(bed_p, bed[:, :, order]) and np.array_equal(free_p, free[:, order])
    # 仅自由空间痕量源（无床区源）；床区基线为 0 时保持精确 0，自由空间传播为痕量值。
    trace = _frozen(3, 5, share=share, secondary_index=2, free_sources={4: 1.0e-30}, species="H2S")
    bed_t, free_t = cold_start_gas(base_bed, base_free, trace)
    sp = INDEX["H2S"]
    assert np.allclose(free_t[:, sp], 1.0e-30, rtol=1e-12) and np.all(bed_t[:, :, sp] == 0.0)
    # 输入校验（share 非法由构造器直接测试，绕过 FrozenQuantities 的 0..1 输入检查）。
    raw = SimpleNamespace(n_bed=frozen.n_bed, n_freeboard=frozen.n_freeboard, feed_to_suspension=0.4,
                          pyro_bed_mol_s=frozen.pyro_bed_mol_s, pyro_freeboard_mol_s=frozen.pyro_freeboard_mol_s)
    for bad in (0.0, 1.0, -0.1, float("nan")):
        with pytest.raises(PrecalcError):
            cold_start_gas(base_bed, base_free, SimpleNamespace(**{**vars(raw), "feed_to_suspension": bad}))
    with pytest.raises(PrecalcError):
        cold_start_gas(base_bed * -1.0, base_free, frozen)
    with pytest.raises(PrecalcError):
        cold_start_gas(base_bed, base_free * np.nan, frozen)
    with pytest.raises(PrecalcError):
        cold_start_gas(base_bed, base_free, _frozen(3, 5, bed_sources={0: -1.0e-3}))
    with pytest.raises(PrecalcError):
        cold_start_gas(np.zeros((2, 2, NS)), base_free, frozen)
    # construct 仅替换气相数组：其余 7 个字段逐位不变、对象身份不变。
    state_frozen = _frozen(2, 2, share=0.6, secondary_index=0, bed_sources={1: 2.0e-6}, free_sources={0: 5.0e-6})
    state = make_state(state_frozen, temperature=1100.0)
    base_bed_s = np.array(state.bed_gas_mol_s, copy=True)
    base_free_s = np.array(state.freeboard_gas_mol_s, copy=True)
    expected_bed, expected_free = cold_start_gas(base_bed_s, base_free_s, state_frozen)
    before = {name: np.array(getattr(state, name), copy=True) for name in (
        "bed_temperature_k", "freeboard_temperature_k", "bed_char_kg", "freeboard_char_free_kg",
        "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg")}
    opened = SimpleNamespace(frozen=state_frozen, state=state, solid_context=None)
    monkeypatch.setattr(initial, "solve_solids", lambda *args, **kwargs: SolidSolve(
        state, 1, (1.0, 1.0e-9), 1.0e-9, 1.5e-4, np.array([2.5e-4]), np.zeros(2), np.zeros(2), 0.0, 1.0, np.zeros(2)))
    result, records, _note = construct(opened, lambda previous, drain: opened, 1.0e-3, max_loops=1)
    assert result.state is state
    assert np.array_equal(state.bed_gas_mol_s, expected_bed)
    assert np.array_equal(state.freeboard_gas_mol_s, expected_free)
    for name, value in before.items():
        assert np.array_equal(getattr(state, name), value), name
    assert result.frozen is state_frozen and records
