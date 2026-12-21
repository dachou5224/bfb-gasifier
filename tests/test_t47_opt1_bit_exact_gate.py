"""T47（OPT-1）逐位门与缓存隔离专项测试：小例子，不依赖本地快照或长基准。"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import shutil
import struct
import sys
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pytest

from hamel.cases.config import SolverConfig
from hamel.freeboard import (
    FreeboardError,
    cell_mean_velocity,
    cell_state,
    drag_groups,
    motion_coefficients,
    particle_acceleration,
    time_to_velocity,
    trace_until_fate,
)
from hamel.freeboard.accounting import ClassWindow, account_freeboard, drift_windows, stable_equilibria
from hamel.properties.data import PropertyError
from hamel.properties.transport import (
    mixture_thermal_conductivity_w_m_k,
    mixture_viscosity_pa_s,
    thermal_conductivity_w_m_k,
    viscosity_pa_s,
)
from hamel.pyrolysis.particle import heat_transfer_coefficient
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import pack_state

ROOT = Path(__file__).resolve().parents[1]
BENCH_PATH = ROOT / "reports/t47-opt1-solver-performance/bench.py"


def _bench():
    spec = importlib.util.spec_from_file_location("t47_bench_gate", BENCH_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _bits(value) -> bytes:
    if isinstance(value, np.generic):
        return np.asarray(value).tobytes()
    return struct.pack(">d", float(value))


def _make_frozen_state():
    spec = importlib.util.spec_from_file_location("t47_test_assembly", ROOT / "tests/test_assembly.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    frozen = module.make_frozen()
    state = module.make_state(frozen)
    return frozen, state


def test_bench_input_hash_rejection(monkeypatch):
    bench = _bench()
    base = ROOT / ".scratch/t47"
    base.mkdir(parents=True, exist_ok=True)
    temp = Path(tempfile.mkdtemp(dir=base))
    try:
        case = temp / "case.json"; case.write_bytes(b'{"cases": {}}')
        snap = {"A": temp / "A", "C": temp / "C"}
        release = {"A": temp / "A_release.pkl", "C": temp / "C_release.pkl"}
        for key in ("A", "C"):
            snap[key].mkdir()
            for name in ("state.npz", "frozen.pkl", "run.json"):
                (snap[key] / name).write_bytes((key + name).encode())
            release[key].write_bytes((key + "release").encode())
        expected = {key: {name: hashlib.sha256((snap[key] / name).read_bytes()).hexdigest()
                          for name in ("state.npz", "frozen.pkl", "run.json")} for key in ("A", "C")}
        doc = {"identity": {"case_sha256": hashlib.sha256(case.read_bytes()).hexdigest()},
               "snapshots": {key: {"verification": {"expected": expected[key]}} for key in ("A", "C")}}
        t41 = temp / "t41.json"; t41.write_text(json.dumps(doc), encoding="utf-8")
        monkeypatch.setattr(bench, "T41", t41)
        monkeypatch.setattr(bench, "CASE", case)
        monkeypatch.setattr(bench, "SNAP", snap)
        monkeypatch.setattr(bench, "RELEASE", release)
        monkeypatch.setattr(bench, "RELEASE_SHA", {key: hashlib.sha256(release[key].read_bytes()).hexdigest() for key in ("A", "C")})
        rows, bad = bench.verify_inputs()
        assert bad == [] and all(row["status"] == "OK" for row in rows)
        case.write_bytes(b"tampered")
        (snap["C"] / "frozen.pkl").unlink()
        rows, bad = bench.verify_inputs()
        statuses = {row["path"]: row["status"] for row in rows}
        assert statuses["data/cases/vtt_pressurized.json"] == "HASH_MISMATCH"
        assert any(status == "MISSING" for status in statuses.values())
        assert any("HASH_MISMATCH" in item for item in bad)
        monkeypatch.setattr(sys, "argv", ["bench.py", "baseline"])
        assert bench.main() == 2
    finally:
        shutil.rmtree(temp, ignore_errors=True)


def test_bitwise_comparator_distinguishes_bits_and_structure():
    bench = _bench()
    assert bench.first_diff(0.0, -0.0)["reason"] == "float_bits"
    assert bench.first_diff(np.float32(0.0), np.float32(-0.0))["reason"] == "bytes"
    left = np.array([1.0, 2.0, 3.0])
    right = left.copy()
    right[1] = np.nextafter(2.0, 3.0)
    diff = bench.first_diff(left, right)
    assert diff["reason"] == "bytes" and diff["index"] == 1
    assert diff["left_bits"] != diff["right_bits"]
    assert bench.first_diff(np.zeros(2, dtype=np.float32), np.zeros(2, dtype=np.float64))["reason"] == "dtype"
    assert bench.first_diff(np.zeros(2), np.zeros(3))["reason"] == "shape"
    assert bench.first_diff([1.0, 2.0], [2.0, 1.0])["path"] == "$[0]"
    missing = bench.first_diff({"a": 1.0, "b": 2.0}, {"a": 1.0})
    assert missing["reason"] == "key_set" and missing["missing"] == ["b"]
    with pytest.raises(ValueError):
        bench.summarize(float("nan"))
    with pytest.raises(ValueError):
        bench.summarize(np.array([1.0, np.inf]))
    with pytest.raises(ValueError):
        bench.first_diff(np.array([np.nan]), np.array([np.nan]))
    @dataclass
    class Sample:
        value: float

    assert bench.first_diff(Sample(1.0), Sample(2.0))["path"] == "$.value"


def test_transport_cache_exact_adjacent_inputs_and_composition():
    cache = {}
    temperature, pressure = 900.0, 1.0e5
    adjacent = np.nextafter(temperature, math.inf)
    for name in ("N2", "CO2"):
        direct = viscosity_pa_s(name, temperature, pressure)
        assert _bits(viscosity_pa_s(name, temperature, pressure, cache=cache)) == _bits(direct)
        assert _bits(viscosity_pa_s(name, adjacent, pressure, cache=cache)) == _bits(viscosity_pa_s(name, adjacent, pressure))
        assert _bits(thermal_conductivity_w_m_k(name, temperature, pressure, cache=cache)) == _bits(thermal_conductivity_w_m_k(name, temperature, pressure))
        assert _bits(thermal_conductivity_w_m_k(name, adjacent, pressure, cache=cache)) == _bits(thermal_conductivity_w_m_k(name, adjacent, pressure))
        assert ("viscosity_pa_s", name, temperature, pressure) in cache
        assert ("viscosity_pa_s", name, adjacent, pressure) in cache
        assert ("thermal_conductivity_w_m_k", name, temperature, pressure) in cache
        assert ("thermal_conductivity_w_m_k", name, adjacent, pressure) in cache
    mixture = {"N2": 0.79, "O2": 0.21}
    changed = {"N2": 0.78, "O2": 0.22}
    renamed = {"CO": 0.79, "CO2": 0.21}
    reordered = {"O2": 0.21, "N2": 0.79}
    for tag, function in (("mixture_viscosity_pa_s", mixture_viscosity_pa_s),
                          ("mixture_thermal_conductivity_w_m_k", mixture_thermal_conductivity_w_m_k)):
        base = function(mixture, temperature, pressure)
        assert _bits(function(mixture, temperature, pressure, cache=cache)) == _bits(base)
        assert (tag, tuple(mixture.items()), temperature, pressure) in cache
        for composition in (changed, renamed, reordered):
            expected = function(composition, temperature, pressure)
            assert _bits(function(composition, temperature, pressure, cache=cache)) == _bits(expected)
            assert (tag, tuple(composition.items()), temperature, pressure) in cache
        assert _bits(function(mixture, adjacent, pressure, cache=cache)) == _bits(function(mixture, adjacent, pressure))
        assert (tag, tuple(mixture.items()), adjacent, pressure) in cache
    assert _bits(mixture_viscosity_pa_s(changed, temperature, pressure)) != _bits(mixture_viscosity_pa_s(mixture, temperature, pressure))
    assert _bits(mixture_thermal_conductivity_w_m_k(renamed, temperature, pressure)) != _bits(mixture_thermal_conductivity_w_m_k(mixture, temperature, pressure))


def test_cache_exception_isolation_standalone_interfaces_and_cross_call():
    cache = {}
    with pytest.raises(PropertyError):
        mixture_viscosity_pa_s({"N2": -1.0}, 900.0, 1.0e5, cache=cache)
    assert cache == {}
    with pytest.raises(PropertyError):
        mixture_viscosity_pa_s({}, 900.0, 1.0e5, cache=cache)
    assert cache == {}
    good = mixture_viscosity_pa_s({"N2": 1.0}, 900.0, 1.0e5, cache=cache)
    assert _bits(mixture_viscosity_pa_s({"N2": 1.0}, 900.0, 1.0e5)) == _bits(good)
    other_cache = {}
    assert _bits(mixture_viscosity_pa_s({"N2": 1.0}, 900.0, 1.0e5, cache=other_cache)) == _bits(good)
    assert cache is not other_cache
    alpha = heat_transfer_coefficient(2.0e-4, 1100.0, 1100.0, 1.0e5, {"N2": 0.8, "O2": 0.2}, 0.5, 1.0)
    cached_alpha = heat_transfer_coefficient(2.0e-4, 1100.0, 1100.0, 1.0e5, {"N2": 0.8, "O2": 0.2}, 0.5, 1.0, cache={})
    assert all(_bits(a) == _bits(b) for a, b in zip(alpha, cached_alpha))

    frozen, state = _make_frozen_state()
    valid = pack_state(state, frozen)
    import hamel.solver.residual as residual_module
    from hamel.solver.frozen import TrialNotEvaluable
    seen, active = [], ["first"]
    original = residual_module.mixture_viscosity_pa_s

    def spy(mole_fractions, temperature_k, pressure_pa, *, cache=None):
        if cache is not None:
            seen.append((active[0], id(cache), len(cache)))
        return original(mole_fractions, temperature_k, pressure_pa, cache=cache)

    residual_module.mixture_viscosity_pa_s = spy
    try:
        first = evaluate_residual(valid, frozen)
        active[0] = "failure"
        bad_state = replace(state, freeboard_gas_mol_s=np.zeros_like(state.freeboard_gas_mol_s))
        with pytest.raises(TrialNotEvaluable):
            evaluate_residual(pack_state(bad_state, frozen), frozen)
        active[0] = "second"
        second = evaluate_residual(valid, frozen)
    finally:
        residual_module.mixture_viscosity_pa_s = original
    assert first is not second
    assert _bytes_equal(first.values, second.values)
    first_rows = [row for row in seen if row[0] == "first"]
    failure_rows = [row for row in seen if row[0] == "failure"]
    second_rows = [row for row in seen if row[0] == "second"]
    assert first_rows and second_rows
    first_ids = {row[1] for row in first_rows}
    second_ids = {row[1] for row in second_rows}
    assert first_rows[0][2] == 0 and second_rows[0][2] == 0
    assert first_ids.isdisjoint(second_ids)
    assert failure_rows and {row[1] for row in failure_rows}.isdisjoint(second_ids)
    assert evaluate_residual(valid, frozen).values.tobytes() == first.values.tobytes()


def _bytes_equal(left, right) -> bool:
    return left.shape == right.shape and left.dtype == right.dtype and left.tobytes(order="C") == right.tobytes(order="C")


def test_trajectory_reuse_standalone_compatibility_and_bitwise():
    edges = np.array([0.0, 0.5, 1.0])
    speeds = (1.2, 0.8)

    def gas(_cell, _height):
        return float(speeds[_cell])

    rho, mu = np.array([1.2, 1.2]), np.array([2.0e-5, 2.0e-5])
    diameter, rho_p, phi = 2.0e-4, 1200.0, 0.8
    cell_speeds = tuple(cell_mean_velocity(gas, index, float(edges[index]), float(edges[index + 1])) for index in range(2))
    equilibria = stable_equilibria(edges, gas, rho, mu, diameter, rho_p, phi)
    assert equilibria == stable_equilibria(edges, gas, rho, mu, diameter, rho_p, phi, cell_speeds=cell_speeds)
    window = ClassWindow(1.0e-4, 3.0e-4, 1.0)
    assert drift_windows(edges, gas, rho, mu, rho_p, [phi], window) == drift_windows(
        edges, gas, rho, mu, rho_p, [phi], window, cell_speeds=cell_speeds)
    config = SolverConfig()
    base_fate = trace_until_fate(0.2, 0.5, edges, gas, rho, mu, diameter, rho_p, phi, config, equilibria)
    reused_fate = trace_until_fate(0.2, 0.5, edges, gas, rho, mu, diameter, rho_p, phi, config, equilibria, cell_speeds=cell_speeds)
    assert base_fate == reused_fate
    drag = drag_groups(1.2, 2.0e-5, diameter, rho_p, phi)
    assert motion_coefficients(1.0, True, 1.2, 2.0e-5, diameter, rho_p, phi, drag=drag) == motion_coefficients(
        1.0, True, 1.2, 2.0e-5, diameter, rho_p, phi)
    relative = 0.5 - 1.0
    assert particle_acceleration(0.5, 1.0, 1.2, 2.0e-5, diameter, rho_p, phi) == -drag[0] * relative - drag[1] * relative * abs(relative) - drag[2]
    tau = time_to_velocity(*motion_coefficients(1.0, True, 1.2, 2.0e-5, diameter, rho_p, phi), 1.0, 0.0)
    assert tau is not None and cell_state(tau, *motion_coefficients(1.0, True, 1.2, 2.0e-5, diameter, rho_p, phi), 1.0, 0.0)[0] == pytest.approx(0.0, abs=1.0e-10)
    with pytest.raises(FreeboardError):
        cell_state(float("nan"), 1.0, 2.0, 3.0, 4.0, 5.0)
    book = account_freeboard(
        edges, gas, rho, mu, diameter, rho_p, phi, np.array([1.0, 1.5]), np.array([0.4, 0.4]), 0.2,
        replace(SolverConfig(), freeboard_boundary_bisections=0), samples=((diameter, phi, 1.0),),
    )
    book_again = account_freeboard(
        edges, gas, rho, mu, diameter, rho_p, phi, np.array([1.0, 1.5]), np.array([0.4, 0.4]), 0.2,
        replace(SolverConfig(), freeboard_boundary_bisections=0), samples=((diameter, phi, 1.0),),
    )
    bench = _bench()
    assert bench.first_diff(book, book_again) is None


def test_ledger_precalc_breakdown_does_not_double_count():
    ledger_path = ROOT / "reports/t47-opt1-solver-performance/ledger.json"
    data = json.loads(ledger_path.read_text(encoding="utf-8"))
    assert data["after"] is not None
    for side in ("baseline", "after"):
        for key in ("A", "C"):
            precalc = data[side]["summary"][key]["precalc"]
            breakdown = precalc["breakdown_s"]
            assert set(breakdown) == {"_adaptive_bed", "_segregate", "_release", "update_fine_share", "other"}
            assert math.isclose(sum(breakdown.values()), precalc["elapsed_s"], rel_tol=1.0e-12, abs_tol=1.0e-9)
            nested = precalc["account_freeboard"]
            assert nested["count"] == 7 and nested["nested_in"] == "_segregate"
            assert len(nested["by_class"]) == 7
            assert nested["sum_s"] <= breakdown["_segregate"] + 1.0e-9
