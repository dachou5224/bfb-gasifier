"""T48 阶段 B 进料格一致性专项门：局部错位、旧快照、非法下标与两处调用一致。"""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from hamel.properties import (
    ash_specific_heat_j_per_kg_k, char_specific_enthalpy_j_per_kg, enthalpy_j_mol,
)
from hamel.properties.data import GAS_SPECIES
from hamel.pyrolysis.release import release_distribution
from hamel.pyrolysis.yields import PYROLYSIS_GAS_SPECIES, lignite_yields
from hamel.solver import initial
from hamel.solver.frozen import AssemblyError
from hamel.solver.precalc import (
    PrecalcError, _bounds, _fuel_feed_balance_index, bed_downflow, bed_release_terms,
)
from hamel.solver.residual import _Context
from hamel.solver.vector import pack_state, unpack_state, unknown_slots
from hamel.solver.sensitivity import interface_balance_index
from hamel.pyrolysis.release import feed_cell_index
from test_assembly import make_frozen, make_state

AMBIENT = 298.15
_MOISTURE, _ASH = 0.118, 0.043


def _case(n_bed, n_free, bed_h, free_h, feed_height=0.12):
    return SimpleNamespace(
        n_bed=n_bed, n_free=n_free, bed_cell_m=bed_h, free_cell_m=free_h,
        physical=SimpleNamespace(fuel_feed_height=feed_height),
    )


def _manual_down(up, feed, reaction, returned, drain, loss, fuel_exit, fuel_index):
    """独立手算加入向量、递推下行流与最底格残差（不调用 downward_mass_flow）。"""
    up = np.asarray(up, dtype=float)
    added = np.zeros(up.size)
    leaving = np.zeros(up.size)
    added[fuel_index] = float(feed)
    leaving[-1] = float(drain) + float(fuel_exit)
    reacted = np.asarray(reaction, dtype=float)
    if loss is not None:
        reacted = reacted - np.asarray(loss, dtype=float)
    down = np.zeros(up.size)
    incoming = float(returned)
    for index in range(up.size - 1):
        down[index] = added[index] + up[index + 1] + incoming - up[index] - leaving[index] + reacted[index]
        incoming = down[index]
    residual = added[-1] + incoming - up[-1] - leaving[-1] + reacted[-1]
    return down, residual, added, leaving


def test_geometry_derives_feed_cell_baseline_and_s16_and_rejects_out_of_bed():
    base = _case(8, 8, 0.15, 0.2875)
    fine = _case(16, 16, 0.075, 0.14375)
    bottoms, tops = _bounds(base)
    assert feed_cell_index(0.12, bottoms, tops) == 15
    assert _fuel_feed_balance_index(base) == 7
    assert interface_balance_index(1.4875, 1.2, 8, 0.2875) == 6
    bottoms, tops = _bounds(fine)
    full = feed_cell_index(0.12, bottoms, tops)
    assert full == 30 and _fuel_feed_balance_index(fine) == 14
    assert bottoms[full] == 0.075 and tops[full] == 0.15
    assert interface_balance_index(1.4875, 1.2, 16, 0.14375) == 13
    with pytest.raises(PrecalcError):
        _fuel_feed_balance_index(_case(16, 16, 0.075, 0.14375, feed_height=1.30))


@pytest.mark.parametrize(
    ("n_bed", "fuel_index", "legacy"),
    [(8, 7, True), (16, 14, False), (3, 1, False)],
    ids=["baseline-bottom", "s16-second-from-bottom", "small-nonbottom"],
)
def test_downflow_matches_hand_calculation_for_baseline_s16_and_nonbottom(n_bed, fuel_index, legacy):
    up = np.linspace(0.20, 0.35, n_bed)
    reaction = np.linspace(-0.004, -0.001, n_bed)
    loss = np.linspace(0.001, 0.002, n_bed)
    feed, returned, drain, fuel_exit = 0.013, 0.004, 0.0007, 0.0002
    expected, expected_residual, added, leaving = _manual_down(
        up, feed, reaction, returned, drain, loss, fuel_exit, fuel_index)
    down, residual = bed_downflow(
        up, feed, reaction, returned, drain, loss, fuel_exit, fuel_index=fuel_index)
    assert np.allclose(down, expected, rtol=1e-15, atol=1e-16)
    assert residual == pytest.approx(expected_residual, rel=1e-14, abs=1e-16)
    assert np.count_nonzero(added) == 1 and added[fuel_index] == feed
    assert leaving[-1] == pytest.approx(drain + fuel_exit, rel=1e-15)
    if legacy:
        legacy_down, legacy_residual = bed_downflow(up, feed, reaction, returned, drain, loss, fuel_exit)
        assert np.array_equal(down, legacy_down) and residual == legacy_residual


def test_misplacing_mass_one_cell_is_detected_even_when_total_feed_and_bottom_residual_match():
    up = np.linspace(0.2, 0.35, 16)
    reaction = np.zeros(16)
    loss = None
    correct, res_correct, _, _ = _manual_down(up, 0.02, reaction, 0.0, 0.0, loss, 0.0, 14)
    wrong, res_wrong, _, _ = _manual_down(up, 0.02, reaction, 0.0, 0.0, loss, 0.0, 15)
    assert res_correct == pytest.approx(res_wrong, abs=1e-15)
    assert correct[14] - wrong[14] == pytest.approx(0.02, rel=1e-15)
    assert not np.allclose(correct, wrong, rtol=0, atol=1e-18)
    got, got_res = bed_downflow(up, 0.02, reaction, 0.0, 0.0, None, 0.0, fuel_index=14)
    assert np.array_equal(got[14], correct[14]) and got_res == res_correct
    assert abs(got[14] - wrong[14]) > 0.0


@pytest.mark.parametrize("bad", [-1, 16, 30, 14.0, True, "14"])
def test_illegal_and_mixed_full_bed_index_rejected(bad):
    up = np.ones(16)
    with pytest.raises(PrecalcError):
        bed_downflow(up, 0.01, np.zeros(16), 0.0, 0.0, fuel_index=bad)
    # 基准 8+8 的全炉下标 15 与床区下标 7 混用必须拒绝。
    with pytest.raises(PrecalcError):
        bed_downflow(np.ones(8), 0.01, np.zeros(8), 0.0, 0.0, fuel_index=15)


def test_frozen_feed_field_legacy_and_validation():
    legacy = make_frozen(n_bed=8, n_free=8, n_class=1)
    explicit = make_frozen(n_bed=8, n_free=8, n_class=1, fuel_feed_balance_index=7)
    assert legacy.fuel_feed_index() == 7 and explicit.fuel_feed_index() == 7
    copied = replace(legacy)
    object.__delattr__(copied, "fuel_feed_balance_index")  # 模拟旧 pickle 无该属性
    assert copied.fuel_feed_index() == 7
    fine = make_frozen(n_bed=16, n_free=2, n_class=1, fuel_feed_balance_index=14)
    assert fine.fuel_feed_index() == 14
    with pytest.raises(AssemblyError):
        make_frozen(n_bed=16, n_free=2, n_class=1)
    with pytest.raises(AssemblyError):
        make_frozen(n_bed=16, n_free=2, n_class=1, fuel_feed_balance_index=30)
    with pytest.raises(AssemblyError):
        make_frozen(n_bed=16, n_free=2, n_class=1, fuel_feed_balance_index=-1)
    with pytest.raises(AssemblyError):
        make_frozen(n_bed=16, n_free=2, n_class=1, fuel_feed_balance_index=True)
    with pytest.raises(AssemblyError):
        make_frozen(n_bed=8, n_free=8, n_class=1, fuel_feed_balance_index=15)


def _enthalpy_context(frozen, state):
    obj = object.__new__(_Context)
    obj.frozen, obj.state = frozen, state
    obj.m_inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    return obj


def _expected_external(frozen, fuel_index):
    external = np.zeros(frozen.n_bed)
    primary = sum(float(flow) * enthalpy_j_mol(name, frozen.primary_temperature_k)
                  for flow, name in zip(frozen.primary_feed_mol_s, GAS_SPECIES) if float(flow))
    fuel_mass = float(np.sum(frozen.fuel_feed_kg_s))
    fuel = fuel_mass * (frozen.fuel_formation_j_per_kg + frozen.fuel_heat_capacity_j_per_kg_k * (
        frozen.fuel_feed_temperature_k - AMBIENT))
    external[frozen.n_bed - 1] += primary
    external[fuel_index] += fuel
    return external, primary, fuel


def test_bed_enthalpy_external_vector_s16_primary_bottom_drain_bottom_and_detection():
    fine = make_frozen(
        n_bed=16, n_free=2, n_class=1, geometric_mass_kg=np.full(16, 0.4),
        k_auf_per_s=np.full(16, 0.05), m_dot_ab_kg_s=np.full(16, 0.01),
        fuel_feed_kg_s=np.array([0.02]), drain_char_kg_s=np.array([0.001]), drain_ash_kg_s=0.002,
        fuel_exit_bed_kg_s=np.zeros((16, 1)), fuel_feed_balance_index=14,
    )
    state = make_state(fine, temperature=1100.0, char=2.0e-3, ash=1.0e-4)
    state.bed_temperature_k[:] = 1000.0 + 10.0 * np.arange(16)
    up, down, leaving, external = _enthalpy_context(fine, state)._bed_enthalpy()
    expected, primary, fuel = _expected_external(fine, 14)
    assert np.allclose(external, expected, rtol=0.0, atol=1e-12)
    assert external[15] == pytest.approx(primary, rel=1e-15, abs=1e-12)
    assert external[14] == pytest.approx(fuel, rel=1e-15, abs=1e-12)
    assert np.all(external[15] == primary) and np.all(external[14] == fuel)
    bottom_t = state.bed_temperature_k[-1]
    expected_leaving = 0.001 * char_specific_enthalpy_j_per_kg(bottom_t) + 0.002 * ash_specific_heat_j_per_kg_k() * (
        bottom_t - AMBIENT)
    assert leaving[-1] == pytest.approx(expected_leaving, rel=1e-14, abs=1e-9)
    # 故意把燃料焓错放一格：总量不变，但逐格向量必须能检出。
    wrong = replace(fine, fuel_feed_balance_index=13)
    _, _, _, external_wrong = _enthalpy_context(wrong, state)._bed_enthalpy()
    assert float(np.sum(external_wrong)) == pytest.approx(float(np.sum(external)), rel=1e-15)
    assert not np.allclose(external_wrong, external, rtol=0, atol=1e-18)
    assert external_wrong[13] < 0.0 and external_wrong[14] == 0.0
    # 基准 8+8：显式 7 与旧底格 None 逐位相同，一次风与燃料焓都在底格。
    base = make_frozen(n_bed=8, n_free=8, n_class=1, fuel_feed_kg_s=np.array([0.02]))
    state8 = make_state(base, temperature=1100.0)
    _, _, _, ext_none = _enthalpy_context(base, state8)._bed_enthalpy()
    explicit = replace(base, fuel_feed_balance_index=7)
    _, _, _, ext_seven = _enthalpy_context(explicit, state8)._bed_enthalpy()
    assert np.array_equal(ext_none, ext_seven)
    assert ext_none[7] == pytest.approx(primary + fuel, rel=1e-15, abs=1e-9)


def test_initial_recompute_uses_same_derived_index_and_release_spreads_along_transport():
    n_bed, n_free, n_class = 16, 2, 1
    frozen = make_frozen(
        n_bed=n_bed, n_free=n_free, n_class=n_class, geometric_mass_kg=np.full(n_bed, 0.4),
        k_auf_per_s=np.full(n_bed, 0.05), fuel_feed_balance_index=14,
    )
    state = make_state(frozen, temperature=1100.0, char=2.0e-3, ash=1.0e-4)
    cells = n_free + n_bed
    zeros = np.zeros((cells, n_class))
    released = SimpleNamespace(
        fuel_up_kg_s=np.zeros((n_free, n_class)), undried_exit_kg_s=zeros,
        dried_exit_kg_s=zeros.copy(), water_kg_s=np.zeros(cells),
        gas_mol_s={name: np.zeros(cells) for name in PYROLYSIS_GAS_SPECIES},
        benzene_mol_s=np.zeros(cells), naphthalene_mol_s=np.zeros(cells),
    )
    case = SimpleNamespace(
        physical=SimpleNamespace(moisture_mass_fraction=_MOISTURE, ash_mass_fraction_wf=_ASH),
        fuel_kg_s=0.013027777777777777, n_free=n_free, fly_ash_fraction=1.0,
    )
    context = SimpleNamespace(
        case=case, released=released, redirected_fuel_out_kg_s=0.0, redirected_return_kg_s=0.0,
    )
    reaction = np.zeros(n_bed)
    inert, drain_ash, drain_char, down, closure, returned = initial.recompute_flows(state, frozen, context, reaction)
    loss, fuel_exit = bed_release_terms(released, n_free)
    up = frozen.k_auf_per_s * frozen.geometric_mass_kg
    expected, expected_res, _, _ = _manual_down(
        up, case.fuel_kg_s, reaction, returned, 0.0, loss, fuel_exit, 14)
    assert np.allclose(down, expected, rtol=1e-14, atol=1e-16)
    assert closure == pytest.approx(expected_res, rel=1e-13, abs=1e-16)
    legacy, _ = bed_downflow(up, case.fuel_kg_s, reaction, returned, 0.0, loss, fuel_exit)
    assert down[14] - legacy[14] == pytest.approx(case.fuel_kg_s, rel=1e-14)
    assert np.allclose(down[:14], legacy[:14], rtol=1e-14, atol=1e-16)
    assert down[-1] == 0.0

    yields = lignite_yields(5.0e5, 1092.15, 0.638, 0.046, 0.262, 0.008, 0.003, 0.043)
    dist = release_distribution(
        np.array([1.0]), 0.10, np.array([0.15, 0.0]), np.array([0.30, 0.15]),
        np.array([[0.0], [0.5]]), np.zeros((2, 1)), np.zeros((2, 1)),
        np.array([1.0]), np.array([1.0]), 0.1, 0.05, yields, 1092.15, 5.0e5,
    )
    assert dist.water_kg_s[0] > 0.0 and dist.water_kg_s[1] > 0.0
    assert dist.char_kg_s[0] > 0.0 and dist.char_kg_s[1] > 0.0
    assert dist.ash_kg_s[0] > 0.0 and dist.ash_kg_s[1] > 0.0
    assert sum(float(np.sum(flow)) for flow in dist.gas_mol_s.values()) > 0.0


from pathlib import Path as PSPath


def _stage_c(name):
    import importlib.util
    path = PSPath(__file__).resolve().parents[1] / "reports/t48-feed-cell-alignment-and-s16-grid-refinement" / name
    spec = importlib.util.spec_from_file_location(f"t48_{name}", path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module); return module


def test_stage_c_mapping_t0_transfer_and_mask_incompatibility():
    run = _stage_c("run_s16.py")
    pf = np.array([[1.0, 0.0]]); ph = np.array([[1.0, 0.0]]); absent = np.zeros((2, 2), bool); hover = np.zeros((2, 2), bool)
    absent[1, 0] = True
    free, hov, diag = run._alloc_free(pf, ph, absent, hover, np.array([1.0, 3.0]), "char")
    assert free[1, 0] == 0.0 and free[0, 0] == 2.0 and hov.sum() == 0.0
    assert diag["slot_absent_transfer_mass"][0]["mass_kg"] == pytest.approx(1.5) and diag["mask_incompatible_mass"]
    zero, _h, _d = run._alloc_free(np.array([[0.0]]), np.array([[0.0]]), np.array([[True]]), np.array([[False]]), np.array([1.0, 2.0]), "ash")
    assert zero.sum() == 0.0
    with pytest.raises(run.InitError):
        run._alloc_free(pf, ph, np.ones((2, 2), bool), np.zeros((2, 2), bool), np.array([1.0, 3.0]), "char")
    assert run._extend_gas(np.zeros((8, 2, 13)), np.zeros((8, 13)), 16, 16, 13)[0].shape == (16, 2, 13)


def test_nested_start_and_restart_are_mutually_exclusive():
    from hamel.solver.driver import solve_case
    with pytest.raises(AssemblyError):
        solve_case("missing.json", "1", restart=(1, 1, 1), nested_start=(1, 1, 1))


def test_failure_state_forbids_physical_judgement():
    out = _stage_c("analyze.py").decide({"numeric_passed": False}, {}, {}, {})
    assert out["category"] == "blocked" and "未取得合格数值解" in out["recommendation"]


def test_stage_c_o2_floor_probe_and_strict_terminal_gate():
    run, analyze = _stage_c("run_s16.py"), _stage_c("analyze.py")
    frozen = make_frozen(n_bed=16, n_free=16, n_class=7, fuel_feed_balance_index=14); state = make_state(frozen)
    x = pack_state(state, frozen); slots = unknown_slots(frozen); o2 = [s for s in slots if s.kind == "gas_outflow" and s.species == "O2"]
    for j, s in enumerate(o2): x[s.index] = 0.0 if j < 16 else (1e-30 if j < 28 else 1e-3)
    st = unpack_state(x, frozen); raised, log = run._raise_o2(st, frozen)
    assert log["count"] == 28 and log["exact_zero"] == 16 and all(e["slot"] and e["lift"] > 0.0 for e in log["slots"])
    xr = pack_state(raised, frozen); assert all(xr[s.index] == 1e-24 for s in o2 if x[s.index] < 1e-24) and pack_state(st, frozen).tolist() == x.tolist()
    assert run._pick_accept([{"accepted": False, "status": "reject", "reason": "s<0"}, {"accepted": True, "status": "ok", "merit": 1.0}], 2.0)[1] is True
    assert run._pick_accept([{"accepted": False, "status": "reject", "reason": "s<0", "merit": None}], 2.0)[1] is False
    good = {"status": "CONVERGED", "ratios": {"gas": 1e-7, "solid": 1e-7, "energy": 1e-7}, "balance": {"ok": True, "ratios": {"C": 1e-7, "H": 1e-7, "O": 1e-7, "energy": 1e-7}, "heat_relative": 1e-5}, "nonnegative": True, "diagnostics": {"final_check": {"ok": True}}}
    assert analyze._strict_terminal(good)[0] is True
    bad = dict(good); bad["balance"] = dict(good["balance"], heat_relative=None); assert analyze._strict_terminal(bad)[0] is False
    src = PSPath(run.__file__).read_text(encoding="utf-8"); main_src = src[src.index("def main()"):]; assert main_src.index("_start_precalc(copy, mapped)") < main_src.index("_raise_o2(mapped") < main_src.index("_probe_f1(copy")


def test_stage_c_cold_start_entry_boundaries():
    src = PSPath(_stage_c("run_s16.py").__file__).read_text(encoding="utf-8"); main_src = src[src.index("def main()"):]
    cold = main_src[main_src.index('if "--cold-start" in sys.argv:'):]
    assert "nested_start=None" in cold and "restart=None" in cold and "SolverConfig()" in cold
    assert ".scratch" not in cold and "s16_coldstart" in src and "MAX_PRECALC" in cold
