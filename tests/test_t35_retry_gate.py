"""T35 重试入口：只允许「外层已对齐、最终一致性检查未过」，其余失败一律不重试。ADR 0060。"""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "t35_run", ROOT / "reports" / "t35-bed-exchange-coupled-diagnostic" / "run.py")
t35 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(t35)

_RETRY = "外部平衡、非负或壁面散热未通过"


def _setup(monkeypatch, tmp_path, status, reason):
    calls = []
    folder = tmp_path / "1.5"
    folder.mkdir(exist_ok=True)
    (folder / "state.npz").write_bytes(b"placeholder")  # 存在与否不再影响判定

    def fake_solve(factor, dest, restart=None):
        calls.append(Path(dest))
        return (0 if status == "CONVERGED" else 2), {"status": status, "reason": reason}

    monkeypatch.setattr(t35, "_solve", fake_solve)
    monkeypatch.setattr(t35, "_load_restart", lambda path: ("state", "frozen", "release"))
    return calls, folder


def test_balance_failure_retries_once(monkeypatch, tmp_path):
    calls, folder = _setup(monkeypatch, tmp_path, "NOT_CONVERGED", _RETRY)
    code, summary, done = t35._run_factor(1.5, None, tmp_path)
    assert [path.name for path in calls] == ["1.5", "pass2"]
    assert code == 2 and summary["pass"] == 2 and done == folder / "pass2"


def test_outer_round_limit_does_not_retry(monkeypatch, tmp_path):
    calls, folder = _setup(monkeypatch, tmp_path, "NOT_CONVERGED", "外层超过 outer_round_limit")
    code, summary, done = t35._run_factor(1.5, None, tmp_path)
    assert [path.name for path in calls] == ["1.5"]
    assert code == 2 and "pass" not in summary and done == folder


def test_other_excluded_classes_do_not_retry(monkeypatch, tmp_path):
    for status, reason in (("DOMAIN_STOP", "有效域拒绝"), ("NOT_CONVERGED", "内层超过 nu_max"),
                           ("TIMEOUT", "运行超过墙钟上限 7200 s"), ("DAMPING_FAILED", "没有使归一残差严格下降的可行步")):
        calls, _folder = _setup(monkeypatch, tmp_path, status, reason)
        t35._run_factor(1.5, None, tmp_path)
        assert [path.name for path in calls] == ["1.5"], (status, reason)
