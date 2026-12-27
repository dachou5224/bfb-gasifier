#!/usr/bin/env python3
"""T54 阶段 C 一次性入口。默认只核哈希，不求解。正式运行须显式放行。"""
from __future__ import annotations

import hashlib, json, os, pickle, platform, subprocess, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "reports/t50-newton-globalization/evidence_manifest.json"
CASE, OUT, LIMIT_S = ROOT / ".scratch/t48/s16_case.json", ROOT / ".scratch/t54/c", 7200.0
EXPECTED_CASE = "95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6"
STATE = ("bed_gas_mol_s", "freeboard_gas_mol_s", "bed_temperature_k", "freeboard_temperature_k",
         "bed_char_kg", "freeboard_char_free_kg", "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg")
FKEYS = ("hover", "free_absent", "drain_char_kg_s", "geometric_mass_kg", "primary_feed_mol_s")


class BudgetExceeded(RuntimeError): pass
class EndpointMismatch(RuntimeError): pass
class SitePollution(RuntimeError): pass


class CallBudget:
    def __init__(self, production_limit=40, bypass_limit=2):
        self.production_limit, self.bypass_limit, self.production, self.bypass = int(production_limit), int(bypass_limit), 0, 0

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


def make_deadline(started: float, limit_s: float = LIMIT_S, clock=time.monotonic):
    stop = float(started) + float(limit_s)
    return lambda: clock() >= stop


def check_deadline(started: float, limit_s: float = LIMIT_S, now: float | None = None) -> None:
    if (time.monotonic() if now is None else float(now)) - float(started) >= float(limit_s):
        raise BudgetExceeded("超过 120 min 硬限")


def require_endpoint_match(ok: bool, reason: str) -> None:
    if not ok:
        raise EndpointMismatch(reason)


def _close(actual, reference) -> bool:
    left, right = np.asarray(actual), np.asarray(reference)
    if left.shape != right.shape:
        return False
    if np.array_equal(left, right):
        return True
    if not np.all(np.abs(left.astype(float) - right.astype(float)) <= 1e-14 + 1e-10 * np.abs(right.astype(float))):
        return False
    if np.any((right == 0) & (left != 0)):
        return False
    positive = (right > 0) & (np.abs(right) <= 1e-12)
    return not (np.any(positive) and np.any(np.abs(left[positive] - right[positive]) / np.abs(right[positive]) > 1e-8))


def verify_inputs(root: Path = ROOT, manifest_path: Path = MANIFEST, case: Path = CASE) -> dict:
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    expected = manifest["inputs"][".scratch/t48/s16_case.json"]
    if expected != EXPECTED_CASE:
        raise RuntimeError("T50 清单中的 S16 工况哈希与冻结值不一致")
    refs = {}
    for group in ("inputs", "stage_d_inputs"):
        for name, digest in manifest.get(group, {}).items():
            path = Path(root) / name
            if not path.is_file():
                raise FileNotFoundError(f"缺少清单原件：{name}")
            actual = sha256(path)
            if actual != digest:
                raise RuntimeError(f"清单原件哈希漂移：{name}")
            refs[name] = actual
    if sha256(case) != expected:
        raise RuntimeError("S16 工况哈希不符")
    return {"case": expected, "refs": refs, "n_refs": len(refs)}


def claim_output(out: Path) -> None:
    try:
        Path(out).mkdir(parents=True, exist_ok=False)
    except FileExistsError as exc:
        raise RuntimeError(f"{out} 已存在，拒绝复用") from exc


def _dump(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=str) + "\n", encoding="utf-8")


def _copy_state(state):
    from hamel.solver.driver import copy_reactor_state
    return copy_reactor_state(state)


def _same(left, right) -> bool:
    return all(np.array_equal(getattr(left, name), getattr(right, name)) for name in STATE)


def compare_prefix(site, root: Path = ROOT) -> bool:
    from hamel.solver.vector import pack_state, unknown_slots
    frozen = pickle.loads((root / ".scratch/t50/a/frozen_07.pkl").read_bytes())
    state = pickle.loads((root / ".scratch/t50/a/state_07.pkl").read_bytes())
    end = np.load(root / ".scratch/t50/a/round_3_end.npz")
    names = [slot.name for slot in unknown_slots(site["frozen"])]
    return (len(names) == 1042 == len(unknown_slots(frozen)) and names == [str(n) for n in end["names"]]
            and all(_close(getattr(site["frozen"], k), getattr(frozen, k)) for k in FKEYS)
            and all(_close(getattr(site["s3"], n), getattr(state, n)) for n in STATE)
            and _close(pack_state(site["s3"], site["frozen"]), end["x"]))


def compare_endpoint_one(result, site, root: Path = ROOT) -> bool:
    from hamel.solver.vector import pack_state, unknown_slots, unpack_state
    frozen = pickle.loads((root / ".scratch/t50/a/frozen_08.pkl").read_bytes())
    names = pickle.loads((root / ".scratch/t50/a/r4_names.pkl").read_bytes())
    slots = unknown_slots(result.frozen)
    packed = pack_state(site["s3"], result.frozen)
    return (len(unknown_slots(site["frozen"])) == 1042 and len(slots) == 1034
            and [s.name for s in slots] == list(names["names"])
            and all(_close(getattr(result.frozen, k), getattr(frozen, k)) for k in FKEYS)
            and _close(packed, pack_state(unpack_state(packed, result.frozen), result.frozen)))


def _feedback_kwargs(site, config):
    from hamel.solver.driver import solid_feedback
    from hamel.solver.sensitivity import redirect_feedback
    reaction, redirect = solid_feedback(site["s3"], site["frozen"])
    bed_return, _ash, fuel_out = redirect_feedback(config.hover_closure, redirect)
    last = site["result"]
    return dict(reaction_solid_kg_s=reaction, previous_drain_kg_s=float(last.frozen.drain_ash_kg_s + np.sum(last.frozen.drain_char_kg_s)),
                previous_fuel_return_kg_s=float(np.sum(last.frozen.fuel_down_free_kg_s[-1])), previous_release=last.solid_context.released,
                redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out, previous_fine_share=float(last.frozen.bed_ash_fine_share),
                solver=config, iteration=4, consistency=False)


def run_bypasses(site, *, case, budget, deadline, real_precalc, config, compare_one, out: Path):
    from hamel.solver.driver import project_inactive_slots
    from hamel.solver.newton import SolveTimeout
    from hamel.solver.precalc import PrecalcError
    from hamel.solver.vector import unknown_slots
    p3, s3 = site["p3"], site["s3"]
    before = (_copy_state(p3), _copy_state(s3), budget.production)
    site["p3_projection_differs"] = not _same(project_inactive_slots(p3, site["frozen"]), p3)
    kwargs = _feedback_kwargs(site, config)
    if deadline():
        raise SolveTimeout("运行超过墙钟上限")
    budget.note_bypass()
    one = real_precalc(str(case), "1", _copy_state(s3), **kwargs)
    zero = zero_error = None
    try:
        if deadline():
            raise SolveTimeout("运行超过墙钟上限")
        budget.note_bypass()
        zero = real_precalc(str(case), "1", _copy_state(p3), **kwargs)
    except PrecalcError as exc:
        zero_error = str(exc)
    if not _same(p3, before[0]) or not _same(s3, before[1]) or budget.production != before[2]:
        raise SitePollution("旁路污染了第三轮现场或生产计数")
    matched = bool(compare_one(one, site))
    if not _same(p3, before[0]) or not _same(s3, before[1]) or budget.production != before[2]:
        raise SitePollution("旁路污染了第三轮现场或生产计数")
    require_endpoint_match(matched, "1 端点未复现 T50 第四轮普通刷新")
    _dump(out / "endpoints.json", {"p3_projection_differs": site["p3_projection_differs"], "zero_missing": zero_error,
                                   "one_slots": len(unknown_slots(one.frozen)), "zero_slots": None if zero is None else len(unknown_slots(zero.frozen))})
    with (out / "site_round3.pkl").open("wb") as handle:
        pickle.dump({"p3": p3, "s3": s3, "frozen": site["frozen"]}, handle, protocol=pickle.HIGHEST_PROTOCOL)
    return one, zero, zero_error


def run_formal(*, out: Path = OUT, case: Path = CASE, manifest: Path = MANIFEST, root: Path = ROOT, released: bool | None = None,
               solve=None, clock=time.monotonic, limit_s: float = LIMIT_S, compare_prefix_fn=None, compare_one_fn=None, skip_hash: bool = False) -> int:
    from hamel.cases.config import SolverConfig
    from hamel.solver import driver
    from hamel.solver.newton import SolveTimeout
    from hamel.solver.vector import unpack_state
    if released is None:
        released = os.environ.get("T54_C_RELEASED") == "1"
    if not released:
        raise RuntimeError("阶段 C 未放行，拒绝正式求解")
    inputs = {"skipped": True} if skip_hash else verify_inputs(root=root, manifest_path=manifest, case=case)
    claim_output(out)
    started, deadline = clock(), None
    deadline = make_deadline(started, limit_s, clock)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True).strip()
    _dump(out / "started.json", {"commit": head, "limit_s": limit_s, "case": str(case), "inputs": inputs,
                                 "python": sys.version, "platform": platform.platform(), "started": started})
    budget, real_precalc, real_aligned = CallBudget(), driver.precalculate, driver.solve_aligned
    site, config = {"rounds": 0, "last": None, "log": []}, SolverConfig(outer_precalc_relax=0.25)

    def counted(*args, **kwargs):
        if deadline():
            raise SolveTimeout("运行超过墙钟上限")
        budget.note_production()
        result = real_precalc(*args, **kwargs)
        previous = args[2] if len(args) > 2 else kwargs.get("previous")
        site["log"].append({"consistency": bool(kwargs.get("consistency")), "iteration": kwargs.get("iteration")})
        if not kwargs.get("consistency"):
            site["last"] = {"previous": None if previous is None else _copy_state(previous), "result": result}
        return result

    def aligned_hook(refresh, evaluate, prepare, monitor_from, consistent, cfg, deadline_cb=None, journal=None, **kwargs):
        def monitor_hook(opened, values):
            monitor = monitor_from(opened, values)
            site["rounds"] += 1
            if site["rounds"] == 3:
                last, frozen = site["last"], site["last"]["result"].frozen
                captured = {"p3": _copy_state(last["previous"]), "s3": unpack_state(np.asarray(values, dtype=float), frozen),
                            "frozen": frozen, "result": last["result"], "monitor": monitor}
                prefix_ok = compare_prefix(captured, root=root) if compare_prefix_fn is None else compare_prefix_fn(captured)
                require_endpoint_match(prefix_ok, "前三轮共同前缀未复现")
                compare_one = compare_one_fn or ((lambda result, _site: True) if skip_hash else (lambda result, cap=captured: compare_endpoint_one(result, cap, root=root)))
                run_bypasses(captured, case=case, budget=budget, deadline=deadline, real_precalc=real_precalc, config=config, compare_one=compare_one, out=out)
            return monitor
        return real_aligned(refresh, evaluate, prepare, monitor_hook, consistent, cfg, deadline_cb, journal, **kwargs)

    driver.precalculate, driver.solve_aligned = counted, aligned_hook
    result = error = None
    try:
        runner = driver.solve_case if solve is None else solve
        result = runner(str(case), "1", config=config, deadline=deadline, artifact_dir=str(out), restart=None, nested_start=None)
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        _dump(out / "failure.json", {"error": error, "production": budget.production, "bypass": budget.bypass, "rounds": site["rounds"]})
    finally:
        driver.precalculate, driver.solve_aligned = real_precalc, real_aligned
    elapsed = clock() - started
    _dump(out / "summary.json", {"status": None if result is None else result.status, "reason": error if result is None else result.reason,
                                 "rounds": None if result is None else result.rounds, "elapsed_s": elapsed, "timed_out": elapsed >= limit_s or (error or "").startswith("SolveTimeout"),
                                 "production_precalc": budget.production, "bypass_precalc": budget.bypass, "error": error, "commit": head})
    _dump(out / "rounds.json", {"log": site["log"], "diagnostics": None if result is None else result.diagnostics})
    return 1 if error or result is None or result.status != "CONVERGED" else 0


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    inputs = verify_inputs()
    if "--formal" not in argv:
        print(json.dumps({"status": "CHECKED", "formal": False, "case": inputs["case"], "n_refs": inputs["n_refs"]}, ensure_ascii=False))
        return 0
    if os.environ.get("T54_C_RELEASED") != "1":
        print("阶段 C 未放行，拒绝正式求解", file=sys.stderr)
        return 2
    try:
        return run_formal()
    except Exception as exc:
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
