"""T36 延拓门：强制停止类失败不得插步；插步收敛点必须登记且可被 ledger 收集。"""
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "reports" / "t36-wall-heat-loss-split-diagnostic"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


t36 = _load("t36_run", REPORT / "run.py")
ledger = _load("t36_ledger", REPORT / "ledger.py")

ORDINARY = {"status": "DAMPING_FAILED", "reason": "没有使归一残差严格下降的可行步"}
STOP = [
    pytest.param({"status": "DOMAIN_STOP", "reason": "有效域拒绝"}, id="domain-stop"),
    pytest.param({"status": "TIMEOUT", "reason": "运行超过墙钟上限 7200 s"}, id="timeout"),
    pytest.param({"status": "NOT_CONVERGED", "reason": "收敛解床区最高 961.0 °C 高于 Corella 检查线 950 °C：工况超出动力学参数的适用范围"}, id="corella"),
]


def _wire(monkeypatch, tmp_path, script):
    monkeypatch.setattr(t36, "SCRATCH", tmp_path)
    monkeypatch.setattr(t36, "ROOT", tmp_path)
    monkeypatch.setattr(t36, "_load_restart", lambda folder: ("state", "frozen", "release"))
    calls = []

    def fake_run(ratio, restart, base):
        calls.append(("run", ratio))
        code, summary = script.pop(0)
        return code, summary, base / f"{ratio:g}"

    monkeypatch.setattr(t36, "_run_ratio", fake_run)
    return calls


@pytest.mark.parametrize("summary", STOP)
def test_mandatory_stop_blocks_interpolation(monkeypatch, tmp_path, summary):
    """卡上停止条件的三类失败：不插步、不登记、直接返回。"""
    calls = _wire(monkeypatch, tmp_path, [(2, summary)])
    code, out, _folder = t36._advance(2.0, 1.0, None, tmp_path)
    assert calls == [("run", 2.0)]
    assert code == 2 and out == summary
    assert not (tmp_path / "paths.json").is_file()


def test_baseline_mismatch_blocks_interpolation(monkeypatch, tmp_path):
    """1× 与 T31 不一致（码 3）时立即停止，不进入插步。"""
    calls = _wire(monkeypatch, tmp_path, [(3, {"status": "CONVERGED", "mismatch": "diagnostics 与 T31 不一致"})])
    code, _out, _folder = t36._advance(1.0, 1.0, None, tmp_path)
    assert calls == [("run", 1.0)] and code == 3


def test_cold_start_failure_does_not_interpolate(monkeypatch, tmp_path):
    """1.0 没有中间档可插，失败即返回。"""
    calls = _wire(monkeypatch, tmp_path, [(2, ORDINARY)])
    code, _out, _folder = t36._advance(1.0, 1.0, None, tmp_path)
    assert calls == [("run", 1.0)] and code == 2


def test_intermediate_recorded_when_target_fails_again(monkeypatch, tmp_path):
    """普通跨步失败插一档；目标最终再失败时，插步收敛点仍要登记。"""
    script = [(2, ORDINARY), (0, {"status": "CONVERGED", "reason": ""}),
              (2, {"status": "NOT_CONVERGED", "reason": "外层超过 outer_round_limit"})]
    calls = _wire(monkeypatch, tmp_path, script)
    code, _out, _folder = t36._advance(2.0, 1.0, None, tmp_path)
    assert calls == [("run", 2.0), ("run", 1.5), ("run", 2.0)]
    assert code == 2
    assert json.loads((tmp_path / "paths.json").read_text(encoding="utf-8")) == {"1.5x": "intermediate/1.5"}


def test_interpolation_then_target_converges(monkeypatch, tmp_path):
    """插步收敛并登记后，目标档用插步终态作初值重试。"""
    script = [(2, ORDINARY), (0, {"status": "CONVERGED", "reason": ""}), (0, {"status": "CONVERGED", "reason": ""})]
    _wire(monkeypatch, tmp_path, script)
    code, _out, folder = t36._advance(2.0, 1.0, None, tmp_path)
    assert code == 0 and folder == tmp_path / "final" / "2"
    assert json.loads((tmp_path / "paths.json").read_text(encoding="utf-8")) == {"1.5x": "intermediate/1.5"}


def _wire_main(monkeypatch, tmp_path, argv, statuses):
    """main 的入口接线：不跑模型，只记录调用与重启来源。"""
    monkeypatch.setattr(t36, "SCRATCH", tmp_path)
    monkeypatch.setattr(t36, "ROOT", tmp_path)
    monkeypatch.setattr(t36, "sys", SimpleNamespace(argv=argv))
    monkeypatch.setattr(t36, "_load_restart", lambda folder: ("state", "frozen", "release"))
    calls = []

    def fake_solve(ratio, folder, restart=None):
        calls.append((ratio, restart is not None))
        folder.mkdir(parents=True, exist_ok=True)
        code, summary = statuses.pop(0)
        return code, summary

    monkeypatch.setattr(t36, "_solve", fake_solve)
    return calls


def test_cold_start_from_empty_scratch(monkeypatch, tmp_path):
    """空 .scratch 下 from 1.0 必须能冷启动：不读 paths.json，通过基线门后写出登记。"""
    calls = _wire_main(monkeypatch, tmp_path, ["run.py", "from", "1.0"],
                       [(0, {"status": "CONVERGED", "reason": "", "mismatch": ""})] * 3)
    assert t36.main() == 0
    assert calls == [(1.0, False), (2.0, True), (4.0, True)]
    assert json.loads((tmp_path / "paths.json").read_text(encoding="utf-8")) == \
        {"1x": "direct/1", "2x": "direct/2", "4x": "direct/4"}


def test_cold_start_stops_before_registering_on_baseline_mismatch(monkeypatch, tmp_path):
    """基线门失败（码 3）时不登记 1x，也不继续 2x。"""
    calls = _wire_main(monkeypatch, tmp_path, ["run.py", "from", "1.0"],
                       [(3, {"status": "CONVERGED", "mismatch": "diagnostics 与 T31 不一致"})])
    assert t36.main() == 3
    assert calls == [(1.0, False)] and not (tmp_path / "paths.json").is_file()


def test_continuation_without_previous_point_reports_clearly(monkeypatch, tmp_path):
    """延拓缺上一档时给出可读错误，不用 traceback，也不启动求解。"""
    calls = _wire_main(monkeypatch, tmp_path, ["run.py", "from", "2.0"], [])
    assert t36.main() == 2 and calls == []


_HASHED = ("run.py", "ledger.py", "data/cases/vtt_pressurized.json", "hamel/solver/precalc.py",
           "hamel/solver/frozen.py", "hamel/solver/residual.py", "hamel/solver/driver.py",
           "docs/adr/0029-vtt-wall-heat-loss.md", "docs/adr/0060-restart-and-exchange-continuation.md",
           "docs/adr/0061-t36-wall-kw-bed-ratio.md", "refs/hamel/answers/T36-wall-heat-loss-scope.md")


def test_ledger_collects_recorded_intermediate(tmp_path, monkeypatch):
    """目标最终失败时，已登记的插步点仍进入 ledger 的 points（不跑模型）。"""
    for name in _HASHED:
        target = tmp_path / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.symlink_to(REPORT / name if "/" not in name else ROOT / name)
    (tmp_path / "paths.json").write_text(json.dumps({"1.5x": "intermediate/1.5"}), encoding="utf-8")
    monkeypatch.setattr(ledger, "ROOT", tmp_path)
    monkeypatch.setattr(ledger, "SCRATCH", tmp_path)
    monkeypatch.setattr(ledger, "OUT", tmp_path / "ledger.json")
    monkeypatch.setattr(ledger, "_pack", lambda folder: {"status": "CONVERGED"})
    monkeypatch.setattr(ledger, "signal", SimpleNamespace(SIGALRM=None, signal=lambda *a: None, alarm=lambda *a: None))
    monkeypatch.setattr(ledger, "subprocess", SimpleNamespace(check_output=lambda *a, **k: "deadbeef\n"))
    assert ledger.main() == 0
    data = json.loads((tmp_path / "ledger.json").read_text(encoding="utf-8"))
    assert list(data["points"]) == ["1.5x"]
