"""T46 专项门测试：哈希退出码 2、闭合门退出码 1、三块残差逐位核对、参考温度场同 C 时零附加功率。"""
from __future__ import annotations

import copy
import importlib.util
import json
import signal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t46_replay", ROOT / "reports" / "t46-zonal-heat-budget-and-t40-heating-audit" / "replay.py")
replay = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(replay)
HAS_SNAPS = all((replay.SNAPS[k] / f).is_file() for k in ("A", "C") for f in replay.FILES)


def _forbid(*_a, **_k):
    raise AssertionError("哈希门应在装配、反序列化与残差评价之前停止")


def _blocked_ledger(monkeypatch, tmp_path, replace_expected=None, replace_snaps=None):
    out = tmp_path / "ledger.json"
    monkeypatch.setattr(replay, "OUT", out)
    if replace_expected is not None:
        monkeypatch.setattr(replay, "expected_hashes", replace_expected)
    if replace_snaps is not None:
        for key, value in replace_snaps.items():
            monkeypatch.setitem(replay.SNAPS, key, value)
    monkeypatch.setattr(replay, "assemble_case", _forbid)
    monkeypatch.setattr(replay, "evaluate", _forbid)
    monkeypatch.setattr(replay.np, "load", _forbid)
    monkeypatch.setattr(replay.pickle, "loads", _forbid)
    with pytest.raises(SystemExit) as exc:
        replay.main()
    assert exc.value.code == 2
    text = out.read_text(encoding="utf-8")
    assert "BLOCKED_MISSING_SNAPSHOT" in text
    return json.loads(text)


def test_hash_mismatch_exits_2_before_assembly(monkeypatch, tmp_path):
    original = replay.expected_hashes

    def bad_expected():
        data = copy.deepcopy(original())
        data["case"]["expected"] = "0" * 64
        return data

    ledger = _blocked_ledger(monkeypatch, tmp_path, replace_expected=bad_expected)
    assert ledger["verification"]["status"] == "MISSING"
    assert ledger["gates"]["hashes"]["status"] == "BLOCKED_MISSING_SNAPSHOT"
    assert "vtt_pressurized.json" in ledger["verification"]["mismatch"]


def test_missing_snapshot_exits_2_before_residual(monkeypatch, tmp_path):
    missing = tmp_path / "missing-a"
    ledger = _blocked_ledger(monkeypatch, tmp_path, replace_snaps={"A": missing})
    assert ledger["verification"]["status"] == "MISSING"
    assert any(item.startswith("A/") for item in ledger["verification"]["mismatch"])


@pytest.mark.skipif(not HAS_SNAPS, reason="T46 本地快照不存在，跳过实际残差评价的闭合门测试")
def test_stream_mismatch_makes_closure_gate_exit_1(monkeypatch, tmp_path, capsys):
    out = tmp_path / "ledger.json"
    monkeypatch.setattr(replay, "OUT", out)
    original = replay.gas_enthalpy
    monkeypatch.setattr(replay, "gas_enthalpy", lambda flow, temperature: original(flow, temperature) + 1.0)
    with pytest.raises(SystemExit) as exc:
        replay.main()
    assert exc.value.code == 1
    ledger = json.loads(out.read_text(encoding="utf-8"))
    assert ledger["gates"]["reconstruction"]["status"] == "FAIL"
    assert "GATES_FAILED=" in capsys.readouterr().out


@pytest.mark.skipif(not HAS_SNAPS, reason="T46 本地快照不存在，跳过实际残差评价的闭合门测试")
def test_redirect_sign_flip_makes_closure_gate_exit_1(monkeypatch, tmp_path, capsys):
    out = tmp_path / "ledger.json"
    monkeypatch.setattr(replay, "OUT", out)
    original = replay.redirect_tables

    def flipped(items, state, frozen, free_override=None):
        red, rref, rsens, srcs = original(items, state, frozen, free_override)
        return ({k: -v for k, v in red.items()}, {k: -v for k, v in rref.items()},
                {k: -v for k, v in rsens.items()}, srcs)

    monkeypatch.setattr(replay, "redirect_tables", flipped)
    with pytest.raises(SystemExit) as exc:
        replay.main()
    assert exc.value.code == 1
    ledger = json.loads(out.read_text(encoding="utf-8"))
    failed = [k for k, v in ledger["gates"].items() if v["status"] != "OK"]
    assert "reconstruction" in failed or "redirect" in failed
    assert "GATES_FAILED=" in capsys.readouterr().out


@pytest.fixture(scope="module")
def normal_ledger(tmp_path_factory):
    if not HAS_SNAPS:
        pytest.skip("T46 本地快照不存在，跳过完整账本测试")
    out = tmp_path_factory.mktemp("t46") / "ledger.json"
    old_out = replay.OUT
    replay.OUT = out
    try:
        replay.main()
    finally:
        replay.OUT = old_out
    return json.loads(out.read_text(encoding="utf-8"))


@pytest.mark.skipif(not HAS_SNAPS, reason="T46 本地快照不存在")
def test_three_block_residuals_bitwise_equal_run_json(normal_ledger):
    assert normal_ledger["gates"]["blocks"]["status"] == "OK"
    for key in ("A", "C"):
        for name in ("gas", "solid", "energy"):
            row = normal_ledger["gates"]["blocks"][key][name]
            assert row["bitwise_equal"] is True
            assert row["abs_diff"] == 0.0
            assert row["recomputed"] == row["run_json"]


@pytest.mark.skipif(not HAS_SNAPS, reason="T46 本地快照不存在")
def test_reference_field_same_as_c_has_zero_additional_power(normal_ledger):
    assert normal_ledger["reference_zero_check"]["max_abs_additional_power_W"] == 0.0
    energy = normal_ledger["walls"]["reference_field"]["additional_power_total_W"]
    assert energy != 0.0
    assert normal_ledger["gates"]["reconstruction"]["status"] == "OK"
