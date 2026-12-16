"""T43 加载前哈希门：工况文件或快照失配时退出码 2，且不评价残差。"""
from __future__ import annotations

import importlib.util
import json
import signal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t43_replay", ROOT / "reports" / "t43-bed-r2-char-residence-audit" / "replay.py")
replay = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(replay)


def _blocked(monkeypatch, tmp_path, **replace):
    monkeypatch.setattr(replay, "OUT", tmp_path / "ledger.json")
    monkeypatch.setattr(replay, "EXPECT", {**replay.EXPECT, **replace})
    monkeypatch.setattr(replay, "evaluate_residual", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("不应评价残差")))
    monkeypatch.setattr(replay, "assemble_case", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("不应装配工况")))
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
