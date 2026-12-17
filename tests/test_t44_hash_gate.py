"""T44 加载前哈希门，以及未发射份额非零时两套分母仍闭合。"""
from __future__ import annotations

import importlib.util
import json
import signal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t44_replay", ROOT / "reports" / "t44-bed-surface-return-and-elutriation-audit" / "replay.py")
replay = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(replay)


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


def test_residual_closer_than_tolerance_but_not_bitwise_fails():
    """差 1e-11 仍小于 1e-10，但与 run.json 不是逐位相同，门必须失败。"""
    row = {
        "k": 1, "residual_kg_s": 0.0, "slot_kg_s": 0.0, "up_kg_s": 0.0, "back_kg_s": 0.0,
        "top_mol_s": 0.0, "gen_mol_s": 0.0, "cons_mol_s": 0.0, "mig_in_mol_s": 0.0, "mig_out_mol_s": 0.0,
    }
    gates = replay._gates(
        [row], [{"k": 1, "full_sum": 1.0, "launched_sum": 1.0}],
        {"worst_rel": 0.0, "status": "OK"},
        {"gas": 1.0, "solid": 1.0, "energy": 1.0},
        {"ratios": {"gas": 1.0 + 1.0e-11, "solid": 1.0, "energy": 1.0}},
        [row], 1.0,
    )
    assert gates["blocks"]["gas"]["exact"] is False
    assert abs(gates["blocks"]["gas"]["replay"] - gates["blocks"]["gas"]["run_json"]) < 1.0e-10
    assert gates["status"] == "FAIL"


def test_unlaunched_share_keeps_both_denominators_closed():
    """D 非零时，全样本与已发射样本各自合成 1，且已发射回落不再把 D 算进去。"""
    closed = replay.close_shares(0.5, 0.3, 0.2, 0.2)
    assert abs(closed["full_sum"] - 1.0) <= 1.0e-10
    assert abs(closed["launched_sum"] - 1.0) <= 1.0e-10
    assert closed["launched"]["R"] == pytest.approx((0.5 - 0.2) / 0.8)
    assert closed["launched"]["H"] == pytest.approx(0.3 / 0.8)
    assert closed["launched"]["E"] == pytest.approx(0.2 / 0.8)
    assert closed["full"]["R"] == pytest.approx(0.5)
