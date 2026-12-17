"""T45 门：哈希失配发生在装配之前；残差符号、源迁置、8 源加和与非负。"""
from __future__ import annotations

import importlib.util
import json
import signal
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t45_replay", ROOT / "reports" / "t45-k34-refinement-and-freeboard-tracer-audit" / "replay.py")
replay = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(replay)


def _coef(n_free, n_class, **values):
    coef = {name: np.zeros((n_free, n_class)) for name in ("a", "b", "c_up", "c_down", "theta_up", "theta_down", "drift_h", "drift_f", "mu")}
    coef["hover"] = np.zeros((n_free, n_class), dtype=bool)
    coef["absent"] = np.zeros((n_free, n_class), dtype=bool)
    for name, value in values.items():
        coef[name] = value
    return coef


def _blocked(monkeypatch, tmp_path, **replace):
    monkeypatch.setattr(replay, "OUT", tmp_path / "ledger.json")
    monkeypatch.setattr(replay, "EXPECT", {**replay.EXPECT, **replace})
    monkeypatch.setattr(replay, "evaluate_residual", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("不应评价残差")))
    monkeypatch.setattr(replay, "assemble_case", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("不应装配工况")))
    monkeypatch.setattr(replay, "account_freeboard", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("不应重放轨迹")))
    try:
        with pytest.raises(SystemExit) as exc:
            replay.main()
        assert exc.value.code == 2
    finally:
        signal.alarm(0)
    text = (tmp_path / "ledger.json").read_text(encoding="utf-8")
    assert "BLOCKED_MISSING_SNAPSHOT" in text
    return json.loads(text)


def test_case_hash_mismatch_exits_before_assembly(monkeypatch, tmp_path):
    ledger = _blocked(monkeypatch, tmp_path, **{"vtt_pressurized.json": "0" * 64})
    assert ledger["verification"]["status"] == "MISSING"
    assert "vtt_pressurized.json" in ledger["verification"]["mismatch"]


def test_snapshot_mismatch_exits_before_residual(monkeypatch, tmp_path):
    ledger = _blocked(monkeypatch, tmp_path, **{"state.npz": "1" * 64})
    assert "state.npz" in ledger["verification"]["mismatch"]


def test_residual_sign_matches_rebuilt_sinks():
    """r = s − L m。单格自由态的残差等于抛出减炉顶、回床和反应。"""
    coef = _coef(1, 1)
    coef["a"][0, 0], coef["b"][0, 0] = 2.0, 1.0
    alpha_f, alpha_h, q_step = np.array([[3.0]]), np.zeros((1, 1)), np.zeros(1)
    matrix, slots, issues = replay.build_operator(coef, alpha_f, alpha_h, q_step)
    assert issues == []
    columns, full, _moved, illegal = replay.source_columns(slots, coef, np.array([5.0]), np.zeros((1, 1)), np.zeros((1, 1)))
    assert illegal == []
    mass = np.array([4.0])
    residual = full - matrix @ mass
    free, hover = replay.scatter(slots, mass, (1, 1))
    top, back, reaction = replay.fluxes(coef, alpha_f, alpha_h, free, hover)
    assert residual[0] == pytest.approx(-19.0)
    assert residual[0] == pytest.approx(5.0 - top[0] - back[0] - reaction[0])
    assert top[0] == pytest.approx(8.0) and back[0] == pytest.approx(4.0) and reaction[0] == pytest.approx(12.0)
    assert float(columns.sum()) == pytest.approx(5.0)


def test_generation_conserves_or_flags_missing_landing():
    gen_f, gen_h = np.array([[0.2]]), np.array([[0.3]])
    alive = np.array([[False]]), np.array([[True]])
    placed_f, placed_h, moved, illegal = replay.place_generation(gen_f, gen_h, *alive)
    assert placed_f[0, 0] == pytest.approx(0.2) and placed_h[0, 0] == pytest.approx(0.3)
    assert moved == [] and illegal == []
    placed_f, placed_h, moved, illegal = replay.place_generation(gen_f, gen_h, np.array([[True]]), np.array([[True]]))
    assert placed_f[0, 0] == 0.0 and placed_h[0, 0] == pytest.approx(0.5)
    assert moved[0]["kg_s"] == pytest.approx(0.2) and illegal == []
    placed_f, placed_h, moved, illegal = replay.place_generation(gen_f, gen_h, np.array([[True]]), np.array([[False]]))
    assert placed_f[0, 0] == 0.0 and placed_h[0, 0] == 0.0 and moved == []
    assert sum(item["kg_s"] for item in illegal) == pytest.approx(0.5)
    coef = _coef(1, 1)
    coef["c_down"][0, 0] = 0.2
    _matrix, _slots, issues = replay.build_operator(coef, np.zeros((1, 1)), np.zeros((1, 1)), np.zeros(1))
    assert any(item["kind"] == "no_landing" for item in issues)


def test_eight_sources_sum_and_stay_nonnegative():
    coef = _coef(1, 7)
    coef["a"][:] = 1.0
    alpha_f, alpha_h = np.full((1, 7), 0.5), np.zeros((1, 7))
    matrix, slots, issues = replay.build_operator(coef, alpha_f, alpha_h, np.zeros(7))
    assert issues == [] and len(slots) == 7
    eject, gen_f = np.arange(1, 8, dtype=float), np.full((1, 7), 0.1)
    columns, full, _moved, illegal = replay.source_columns(slots, coef, eject, gen_f, np.zeros((1, 7)))
    assert illegal == [] and columns.shape == (7, 8)
    solved = np.linalg.solve(matrix, np.column_stack([columns, full]))
    assert np.allclose(solved[:, :-1].sum(axis=1), solved[:, -1])
    assert np.all(solved >= -1.0e-15)
    for index in range(columns.shape[1]):
        free, hover = replay.scatter(slots, solved[:, index], (1, 7))
        top, back, reaction = replay.fluxes(coef, alpha_f, alpha_h, free, hover)
        assert np.all(top >= -1.0e-15) and np.all(back >= -1.0e-15) and np.all(reaction >= -1.0e-15)
        assert top.sum() + back.sum() + reaction.sum() == pytest.approx(float(columns[:, index].sum()))
