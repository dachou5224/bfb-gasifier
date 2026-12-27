#!/usr/bin/env python3
"""T54 阶段 C 一次性入口。默认只核哈希与计划，不求解。正式运行须显式放行。"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "reports" / "t50-newton-globalization" / "evidence_manifest.json"
CASE = ROOT / ".scratch" / "t48" / "s16_case.json"
OUT = ROOT / ".scratch" / "t54" / "c"
LIMIT_S = 7200.0
EXPECTED_CASE = "95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6"


class BudgetExceeded(RuntimeError):
    pass


class EndpointMismatch(RuntimeError):
    pass


class CallBudget:
    def __init__(self, production_limit=40, bypass_limit=2):
        self.production_limit = int(production_limit)
        self.bypass_limit = int(bypass_limit)
        self.production = 0
        self.bypass = 0

    def note_production(self):
        if self.production >= self.production_limit:
            raise BudgetExceeded(f"生产预计算将超过 {self.production_limit} 次")
        self.production += 1
        return self.production

    def note_bypass(self):
        if self.bypass >= self.bypass_limit:
            raise BudgetExceeded(f"旁路预计算将超过 {self.bypass_limit} 次")
        self.bypass += 1
        return self.bypass


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_deadline(started: float, limit_s: float = LIMIT_S, now: float | None = None) -> None:
    current = time.monotonic() if now is None else float(now)
    if current - float(started) >= float(limit_s):
        raise BudgetExceeded("超过 120 min 硬限")


def require_endpoint_match(ok: bool, reason: str) -> None:
    if not ok:
        raise EndpointMismatch(reason)


def verify_inputs() -> dict:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    expected = manifest["inputs"][".scratch/t48/s16_case.json"]
    if expected != EXPECTED_CASE:
        raise RuntimeError("T50 清单中的 S16 工况哈希与冻结值不一致")
    if not CASE.is_file():
        raise FileNotFoundError(str(CASE))
    actual = sha256(CASE)
    if actual != expected:
        raise RuntimeError(f"S16 工况哈希不符：{actual}")
    refs = {}
    for name, digest in manifest["inputs"].items():
        path = ROOT / name
        refs[name] = {"expected": digest, "present": path.is_file(), "actual": sha256(path) if path.is_file() else None}
    return {"case": actual, "refs": refs}


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    report = {"mode": "check", "formal": False, "started": time.monotonic()}
    report["inputs"] = verify_inputs()
    if "--formal" not in argv:
        print(json.dumps({"status": "CHECKED", "formal": False, "case": report["inputs"]["case"]}, ensure_ascii=False))
        return 0
    if os.environ.get("T54_C_RELEASED") != "1":
        print("阶段 C 未放行，拒绝正式求解", file=sys.stderr)
        return 2
    OUT.mkdir(parents=True, exist_ok=True)
    check_deadline(report["started"])
    # 正式求解只在放行后由本入口启动。阶段 B 不调用此分支。
    from hamel.cases.config import SolverConfig
    from hamel.solver.driver import solve_case

    budget = CallBudget()
    budget.note_production()  # 接线占位：真正计数在放行后的正式运行中接到 precalculate
    result = solve_case(str(CASE), "1", config=SolverConfig(outer_precalc_relax=0.25), deadline=report["started"] + LIMIT_S)
    (OUT / "summary.json").write_text(json.dumps({"status": result.status, "reason": result.reason, "rounds": result.rounds}, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    return 0 if result.status == "CONVERGED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
