# -*- coding: utf-8 -*-
"""T49 ADR 0065：标准冷启动气相初值（边界 + 逐格释放的无反应输运预测）。"""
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


def _frozen(n_bed, n_free, primary=0.0, secondary=0.0, share=0.6, secondary_index=0,
            bed_sources=None, free_sources=None, species="C10H8", **overrides):
    n_sp = len(GAS_SPECIES)
    p = np.zeros(n_sp); s = np.zeros(n_sp)
    p[INDEX[species]] = primary; s[INDEX[species]] = secondary
    bed = np.zeros((n_bed, n_sp)); free = np.zeros((n_free, n_sp))
    for cell, value in (bed_sources or {}).items():
        bed[cell, INDEX[species]] = value
    for cell, value in (free_sources or {}).items():
        free[cell, INDEX[species]] = value
    if n_bed > 8:
        overrides.setdefault("fuel_feed_balance_index", n_bed - 2)
    return make_frozen(n_bed=n_bed, n_free=n_free, primary_feed_mol_s=p, secondary_feed_mol_s=s,
                       feed_to_suspension=share, secondary_balance_index=secondary_index,
                       pyro_bed_mol_s=bed, pyro_freeboard_mol_s=free, **overrides)


def _raw(frozen, **changes):
    fields = ("n_bed", "n_freeboard", "feed_to_suspension", "secondary_balance_index",
              "primary_feed_mol_s", "secondary_feed_mol_s", "pyro_bed_mol_s", "pyro_freeboard_mol_s")
    values = {name: getattr(frozen, name) for name in fields}
    values.update(changes)
    return SimpleNamespace(**values)


def test_s16_topology_release_below_feed_secondary_step_and_zero_source_ar():
    frozen = _frozen(16, 16, primary=0.4, secondary=0.1, share=0.65, secondary_index=13,
                     bed_sources={15: 1.0e-3, 14: 2.0e-3, 3: 0.5e-3}, free_sources={15: 1.0e-5})
    bed, free = cold_start_gas(frozen)
    sp = INDEX["C10H8"]
    assert bed.shape == (16, 2, 13) and free.shape == (16, 13)
    # 进料格 bed 14 之下的 bed 15 有释放：两相与各上游格均严格正；床顶合流后自由空间全部为正。
    assert np.all(bed[:, :, sp] > 0.0) and np.all(free[:, sp] > 0.0)
    assert bed[15, 0, sp] == pytest.approx(0.65 * (1.0e-3 + 0.4))
    assert bed[15, 1, sp] == pytest.approx(0.35 * (1.0e-3 + 0.4))
    assert bed[14, 0, sp] == pytest.approx(bed[15, 0, sp] + 0.65 * 2.0e-3)
    assert bed[3, 0, sp] == pytest.approx(bed[4, 0, sp] + 0.65 * 0.5e-3)
    # 二次风只在 i_sec=13 及上方注入；下方 free 14/15 不含二次风。
    sp_n = INDEX["N2"]
    n2 = frozen.secondary_feed_mol_s[sp_n]
    bed_top_n2 = bed[0, 0, sp_n] + bed[0, 1, sp_n]
    assert free[13, sp_n] == pytest.approx(bed_top_n2 + n2)
    assert free[14, sp_n] == pytest.approx(bed_top_n2)
    assert free[15, sp_n] == pytest.approx(bed_top_n2)
    # 全炉无源物种 Ar 精确 0 且不变换；有源物种进入对数坐标。
    ar = INDEX["Ar"]
    assert np.all(bed[:, :, ar] == 0.0) and np.all(free[:, ar] == 0.0)
    small = _frozen(2, 2)
    slots = unknown_slots(small)
    v = np.zeros(len(slots))
    for slot in slots:
        if slot.kind == "gas_outflow" and slot.species == "C10H8":
            v[slot.index] = 1.0e-9
        elif slot.kind == "temperature":
            v[slot.index] = 1000.0
    transform = build_transform(slots, v, 0.8)
    ar_slots = {slot.index for slot in slots if slot.species == "Ar"}
    tar_slots = {slot.index for slot in slots if slot.species == "C10H8"}
    assert not ar_slots & set(transform.log.tolist() + transform.power.tolist())
    assert tar_slots <= set(transform.log.tolist())


def test_8x8_topology_conservation_and_species_permutation():
    frozen = _frozen(8, 8, primary=0.3, secondary=0.2, share=0.7, secondary_index=6,
                     bed_sources={7: 4.0e-4, 5: 1.0e-4}, free_sources={2: 3.0e-6, 7: 1.0e-6})
    bed, free = cold_start_gas(frozen)
    total = (frozen.primary_feed_mol_s + frozen.secondary_feed_mol_s
             + frozen.pyro_bed_mol_s.sum(axis=0) + frozen.pyro_freeboard_mol_s.sum(axis=0))
    # 无反应输运预测：顶格出口逐物种等于全部边界与释放之和，恰加入一次。
    assert np.array_equal(free[0], total)
    # 分相合计与 feed_to_suspension 一致；床顶合流后自由空间格 7 只加本格释放。
    for cell in range(8):
        assert np.allclose(bed[cell, 0] + bed[cell, 1], bed[cell, 0] / 0.7)
    assert np.array_equal(free[7], bed[0, 0] + bed[0, 1] + frozen.pyro_freeboard_mol_s[7])
    # 源随位置移动：底格源上移两格后，格 7 与格 6 的变化直接可见。
    moved = _frozen(8, 8, primary=0.3, secondary=0.2, share=0.7, secondary_index=6,
                    bed_sources={7: 0.0, 6: 0.0, 5: 5.0e-4}, free_sources={2: 3.0e-6, 7: 1.0e-6})
    bed2, _free2 = cold_start_gas(moved)
    sp = INDEX["C10H8"]
    assert np.all(bed2[7, :, sp] < bed[7, :, sp]) and np.all(bed2[6, :, sp] < bed[6, :, sp])
    # 物种置换等价：同步置换冻结字段的物种轴，输出随之逐位置换。
    order = np.arange(len(GAS_SPECIES))
    order[[INDEX["C10H8"], INDEX["Ar"]]] = order[[INDEX["Ar"], INDEX["C10H8"]]]
    perm = make_frozen(n_bed=8, n_free=8, primary_feed_mol_s=frozen.primary_feed_mol_s[order],
                       secondary_feed_mol_s=frozen.secondary_feed_mol_s[order], feed_to_suspension=0.7,
                       secondary_balance_index=6, pyro_bed_mol_s=frozen.pyro_bed_mol_s[:, order],
                       pyro_freeboard_mol_s=frozen.pyro_freeboard_mol_s[:, order])
    bed_p, free_p = cold_start_gas(perm)
    assert np.array_equal(bed_p, bed[:, :, order]) and np.array_equal(free_p, free[:, order])


def test_trace_source_secondary_step_nonuniform_and_errors():
    # 仅自由空间痕量源、非底格二次风、3+5 非均匀格数。
    trace = _frozen(3, 5, share=0.4, secondary_index=2, free_sources={4: 1.0e-30}, species="H2S")
    bed, free = cold_start_gas(trace)
    sp = INDEX["H2S"]
    assert np.all(bed[:, :, sp] == 0.0) and np.allclose(free[:, sp], 1.0e-30)
    step = _frozen(3, 5, secondary=0.05, share=0.4, secondary_index=2, species="N2")
    _bed, free2 = cold_start_gas(step)
    sp_n = INDEX["N2"]
    assert free2[4, sp_n] == 0.0 and free2[3, sp_n] == 0.0
    assert free2[2, sp_n] == pytest.approx(0.05)
    assert free2[1, sp_n] == pytest.approx(0.05) and free2[0, sp_n] == pytest.approx(0.05)
    base = _frozen(2, 2)
    for changes in (dict(feed_to_suspension=0.0), dict(feed_to_suspension=1.0),
                    dict(feed_to_suspension=-0.1), dict(secondary_balance_index=2),
                    dict(secondary_balance_index=True), dict(pyro_bed_mol_s=np.full_like(base.pyro_bed_mol_s, -1.0)),
                    dict(primary_feed_mol_s=np.array([np.nan] * 13))):
        with pytest.raises(PrecalcError):
            cold_start_gas(_raw(base, **changes))


def _stub(result):
    return SolidSolve(result, 1, (1.0, 1.0e-9), 1.0e-9, 1.5e-4, np.array([2.5e-4]),
                      np.zeros(2), np.zeros(2), 0.0, 1.0, np.zeros(2))


def test_construct_replaces_only_gas_arrays(monkeypatch):
    frozen = _frozen(2, 2, primary=0.3, secondary=0.1, share=0.6, secondary_index=0,
                     bed_sources={1: 2.0e-3}, free_sources={0: 5.0e-6})
    state = make_state(frozen, temperature=1100.0)
    before = {name: np.array(getattr(state, name), copy=True) for name in (
        "bed_temperature_k", "freeboard_temperature_k", "bed_char_kg", "freeboard_char_free_kg",
        "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg")}
    opened = SimpleNamespace(frozen=frozen, state=state, solid_context=None)
    monkeypatch.setattr(initial, "solve_solids", lambda *args, **kwargs: _stub(state))
    result, records, _note = construct(opened, lambda previous, drain: opened, 1.0e-3, max_loops=1)
    assert result.state is state
    bed, free = cold_start_gas(frozen)
    assert np.array_equal(state.bed_gas_mol_s, bed) and np.array_equal(state.freeboard_gas_mol_s, free)
    for name, value in before.items():
        assert np.array_equal(getattr(state, name), value), name
    assert result.frozen is frozen and records
