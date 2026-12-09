"""T36 基线比较器：只报告字段不得误报，物理量变化必须报出。P2-1。"""
import importlib.util
import json
import pickle
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t36_run", ROOT / "reports" / "t36-wall-heat-loss-split-diagnostic" / "run.py")
t36 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(t36)


def _record(**over):
    base = {"rounds": 1, "ratios": {"gas": 1.0e-7}, "measurements": {"X_C": 86.63883804995233},
            "diagnostics": {"rounds": [{"round": 1, "inner": "CONVERGED"}]}}
    base.update(over)
    return base


def _archive(tmp_path, monkeypatch, record, vector=(1.0, 2.0)):
    (tmp_path / "run.json").write_text(json.dumps(record), encoding="utf-8")
    np.savez(tmp_path / "state.npz", x=np.array(vector))
    monkeypatch.setattr(t36, "T31", tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    np.savez(out / "state.npz", x=np.array(vector))
    with (out / "frozen.pkl").open("wb") as handle:
        pickle.dump(SimpleNamespace(wall_kw_bed_ratio=1.0), handle)
    return out


def test_report_only_field_is_ignored(tmp_path, monkeypatch):
    out = _archive(tmp_path, monkeypatch, _record())
    record = _record(diagnostics={"rounds": [{"round": 1, "inner": "CONVERGED", "outer": {"gas": 9.8e-6}}]}, elapsed_s=1.0)
    assert t36._check_baseline(record, out) == ""


def test_physical_change_is_reported(tmp_path, monkeypatch):
    out = _archive(tmp_path, monkeypatch, _record())
    assert t36._check_baseline(_record(ratios={"gas": 2.0e-7}), out) != ""
    assert t36._check_baseline(_record(measurements={"X_C": 86.6}), out) != ""


def test_state_mismatch_is_reported(tmp_path, monkeypatch):
    out = _archive(tmp_path, monkeypatch, _record())
    np.savez(out / "state.npz", x=np.array([1.0, 2.5]))
    assert "state.npz" in t36._check_baseline(_record(), out)
