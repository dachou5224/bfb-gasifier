#!/usr/bin/env python3
"""T54 阶段 C 一次性入口。默认只核哈希，不求解。正式运行须显式放行。"""
from __future__ import annotations

import copy, hashlib, json, os, pickle, platform, subprocess, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "reports/t50-newton-globalization/evidence_manifest.json"
CASE, OUT, LIMIT_S = ROOT / ".scratch/t48/s16_case.json", ROOT / ".scratch/t54/c", 7200.0
EXPECTED_CASE = "95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6"
STATE = ("bed_gas_mol_s", "freeboard_gas_mol_s", "bed_temperature_k", "freeboard_temperature_k",
         "bed_char_kg", "freeboard_char_free_kg", "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg")

class BudgetExceeded(RuntimeError): pass
class EndpointMismatch(RuntimeError): pass
class SitePollution(RuntimeError): pass
class CallBudget:
    def __init__(self, production_limit=40, bypass_limit=2):
        self.production_limit, self.bypass_limit, self.production, self.bypass = int(production_limit), int(bypass_limit), 0, 0
    def note_production(self):
        if self.production >= self.production_limit: raise BudgetExceeded(f"生产预计算将超过 {self.production_limit} 次")
        self.production += 1; return self.production
    def note_bypass(self):
        if self.bypass >= self.bypass_limit: raise BudgetExceeded(f"旁路预计算将超过 {self.bypass_limit} 次")
        self.bypass += 1; return self.bypass

def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()

def make_deadline(started: float, limit_s: float = LIMIT_S, clock=time.monotonic):
    stop = float(started) + float(limit_s)
    return lambda: clock() >= stop

def check_deadline(started: float, limit_s: float = LIMIT_S, now: float | None = None) -> None:
    if (time.monotonic() if now is None else float(now)) - float(started) >= float(limit_s): raise BudgetExceeded("超过 120 min 硬限")

def require_endpoint_match(ok: bool, reason: str) -> None:
    if not ok: raise EndpointMismatch(reason)

def _close(actual, reference) -> bool:
    left, right = np.asarray(actual), np.asarray(reference)
    if left.shape != right.shape: return False
    if np.array_equal(left, right): return True
    if not np.all(np.abs(left.astype(float) - right.astype(float)) <= 1e-14 + 1e-10 * np.abs(right.astype(float))): return False
    return not np.any((right == 0) & (left != 0))

def _close_gas(actual, reference) -> bool:
    if not _close(actual, reference): return False
    left, right = np.asarray(actual), np.asarray(reference)
    positive = (right > 0) & (np.abs(right) <= 1e-12)
    return not (np.any(positive) and np.any(np.abs(left[positive] - right[positive]) / np.abs(right[positive]) > 1e-8))

def _frozen_close(actual, reference) -> bool:
    for name, value in reference.__dict__.items():
        got = getattr(actual, name)
        if isinstance(value, np.ndarray) or isinstance(got, np.ndarray):
            if (value is None or got is None) and value is not got: return False
            if value is not None and got is not None and not _close(got, value): return False
        elif got != value: return False
    return True

def verify_inputs(root: Path = ROOT, manifest_path: Path = MANIFEST, case: Path = CASE) -> dict:
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    expected = manifest["inputs"][".scratch/t48/s16_case.json"]
    if expected != EXPECTED_CASE: raise RuntimeError("T50 清单中的 S16 工况哈希与冻结值不一致")
    refs = {}
    for group in ("inputs", "stage_d_inputs"):
        for name, digest in manifest.get(group, {}).items():
            path = Path(root) / name
            if not path.is_file(): raise FileNotFoundError(f"缺少清单原件：{name}")
            actual = sha256(path)
            if actual != digest: raise RuntimeError(f"清单原件哈希漂移：{name}")
            refs[name] = actual
    if sha256(case) != expected: raise RuntimeError("S16 工况哈希不符")
    return {"case": expected, "refs": refs, "n_refs": len(refs)}

def claim_output(out: Path) -> None:
    try: Path(out).mkdir(parents=True, exist_ok=False)
    except FileExistsError as exc: raise RuntimeError(f"{out} 已存在，拒绝复用") from exc

def _jsonable(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, (np.floating, np.integer)): return value.item()
    if isinstance(value, dict): return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [_jsonable(v) for v in value]
    return value

def _dump(path: Path, payload) -> None:
    path.write_text(json.dumps(_jsonable(payload), ensure_ascii=False, indent=1) + "\n", encoding="utf-8")

def _copy_state(state):
    from hamel.solver.driver import copy_reactor_state
    return copy_reactor_state(state)

def _same(left, right) -> bool:
    return all(np.array_equal(getattr(left, name), getattr(right, name)) for name in STATE)

def _state_close(left, right) -> bool:
    gas = {"bed_gas_mol_s", "freeboard_gas_mol_s"}
    return all((_close_gas if name in gas else _close)(getattr(left, name), getattr(right, name)) for name in STATE)

def compare_prefix(site, root: Path = ROOT) -> bool:
    from hamel.solver.residual import evaluate_residual
    from hamel.solver.vector import pack_state, unknown_slots, unpack_state
    frozen = pickle.loads((root / ".scratch/t50/a/frozen_07.pkl").read_bytes())
    p3 = pickle.loads((root / ".scratch/t50/a/state_07.pkl").read_bytes())
    s3 = pickle.loads((root / ".scratch/t50/a/state_08.pkl").read_bytes())
    end = np.load(root / ".scratch/t50/a/round_3_end.npz")
    d3 = json.loads((root / ".scratch/t49/d3/run.json").read_text(encoding="utf-8"))
    rounds = d3["diagnostics"]["rounds"][:3]
    names, packed, live = [slot.name for slot in unknown_slots(site["frozen"])], pack_state(site["s3"], site["frozen"]), site.get("live_rounds") or []
    return (all(row.get("inner") == "CONVERGED" for row in rounds) and rounds[0].get("phi_init") == 0.3 and rounds[0].get("phi") == 1.0 and rounds[1].get("switched") is True
            and len(live) >= 3 and all(item.get("inner") == "CONVERGED" for item in live[:3]) and live[0].get("phi") == 0.3 and all(item.get("phi") == 1.0 for item in live[1:3])
            and len(names) == 1042 == len(unknown_slots(frozen)) and names == [str(n) for n in end["names"]] and _frozen_close(site["frozen"], frozen)
            and _state_close(site["p3"], p3) and _state_close(site["s3"], s3) and _state_close(site["s3"], unpack_state(end["x"], frozen))
            and _close(packed, end["x"]) and _close(evaluate_residual(packed, site["frozen"]).values, end["F"]))

def _n_ref(root: Path = ROOT) -> float:
    from hamel.cases.assemble import assemble_case
    from hamel.solver.driver import _references
    return float(_references(assemble_case(str(Path(root) / ".scratch/t48/s16_case.json"), "1").physical)[0])

def same_representation(x_entry, frozen, n_ref):
    from hamel.solver.newton import build_transform
    from hamel.solver.vector import unknown_slots
    transform = build_transform(unknown_slots(frozen), np.asarray(x_entry, dtype=float), n_ref)
    return transform.to_x(transform.from_x(np.asarray(x_entry, dtype=float)))

def compare_endpoint_one(result, site, root: Path = ROOT) -> bool:
    from hamel.solver.residual import evaluate_residual
    from hamel.solver.vector import pack_state, unknown_slots
    frozen = pickle.loads((root / ".scratch/t50/a/frozen_08.pkl").read_bytes())
    names = pickle.loads((root / ".scratch/t50/a/r4_names.pkl").read_bytes())
    step = np.load(root / ".scratch/t50/a/r4_step.npz")
    slots = unknown_slots(result.frozen)
    packed = pack_state(site["s3"], result.frozen)
    x0 = same_representation(packed, result.frozen, _n_ref(root))
    residual = evaluate_residual(x0, result.frozen).values
    site["endpoint_eval_x"], site["endpoint_eval_F"] = np.array(x0, copy=True), np.array(residual, copy=True)
    return (len(unknown_slots(site["frozen"])) == 1042 and len(slots) == 1034 and [s.name for s in slots] == list(names["names"])
            and _frozen_close(result.frozen, frozen) and np.array_equal(packed, step["x_entry"]) and np.array_equal(x0, step["x0"]) and np.array_equal(residual, step["F0"]))

def _domain_missing(exc) -> bool:
    from hamel.solver.frozen import FreeboardDomainError
    text = str(exc)
    return isinstance(exc, FreeboardDomainError) or "有效域" in text

def _save_site(out: Path, site) -> None:
    payload = {k: site.get(k) for k in ("p3", "s3", "frozen", "release", "feedback", "monitor", "round", "live_rounds")}
    with (out / "site_round3.pkl").open("wb") as handle:
        pickle.dump(payload, handle, protocol=pickle.HIGHEST_PROTOCOL)
    arrays = {f"p3_{name}": np.asarray(getattr(site["p3"], name)) for name in STATE}
    arrays.update({f"s3_{name}": np.asarray(getattr(site["s3"], name)) for name in STATE})
    np.savez(out / "site_round3.npz", **arrays)

def save_point(out: Path, tag: str, result, state, n_ref: float, x0=None, residual=None, x_entry=None) -> dict:
    from hamel.solver.residual import evaluate_residual
    from hamel.solver.vector import pack_state, unknown_slots
    frozen = result.frozen
    x_entry = pack_state(state, frozen) if x_entry is None else np.asarray(x_entry, dtype=float)
    x0 = same_representation(x_entry, frozen, n_ref) if x0 is None else np.asarray(x0, dtype=float)
    residual = evaluate_residual(x0, frozen).values if residual is None else np.asarray(residual, dtype=float)
    names = [slot.name for slot in unknown_slots(frozen)]
    with (out / f"{tag}_frozen.pkl").open("wb") as handle: pickle.dump(frozen, handle, protocol=pickle.HIGHEST_PROTOCOL)
    np.savez(out / f"{tag}.npz", x_entry=x_entry, x0=x0, F=residual, names=np.array(names), geometric_mass_kg=np.asarray(frozen.geometric_mass_kg),
             k_auf_per_s=np.asarray(frozen.k_auf_per_s), m_dot_ab_kg_s=np.asarray(frozen.m_dot_ab_kg_s), fuel_down_bed_kg_s=np.asarray(frozen.fuel_down_bed_kg_s),
             fuel_up_bed_kg_s=np.asarray(frozen.fuel_up_bed_kg_s), bottom=np.array([result.bottom_residual_kg_s]))
    i15, i14 = min(15, frozen.n_bed - 1), min(14, frozen.n_bed - 1)
    u15, d14 = float(frozen.k_auf_per_s[i15] * frozen.geometric_mass_kg[i15]), float(frozen.m_dot_ab_kg_s[i14])
    energy = next((i for i, name in enumerate(names) if name.endswith(".temperature") and "bed[b=15" in name), None)
    return {"tag": tag, "slots": len(names), "U_15": u15, "D_14": d14, "N": d14 - u15, "bottom": float(result.bottom_residual_kg_s), "energy_row": None if energy is None else float(residual[energy])}

def recover_evidence(out: Path) -> dict:
    out, points = Path(out), {}
    for tag in ("endpoint_one", "endpoint_zero", "formal_quarter"):
        path = out / f"{tag}.npz"
        if path.is_file(): data = np.load(path); points[tag] = {k: data[k] for k in data.files}
    rounds = json.loads((out / "rounds.json").read_text(encoding="utf-8")) if (out / "rounds.json").is_file() else {}
    table = json.loads((out / "endpoints.json").read_text(encoding="utf-8")) if (out / "endpoints.json").is_file() else {}
    withdrawn = rounds.get("withdrawn_round") or next((row.get("round") for row in rounds.get("live_rounds") or [] if row.get("withdrawn")), None)
    consistent = next((row.get("iteration") for row in rounds.get("log") or [] if row.get("consistency")), None)
    return {"points": points, "table": table, "rounds": rounds, "withdrawn_round": withdrawn, "first_consistent": consistent, "r4_first": rounds.get("r4_first")}

def classify_c2(jump_quarter, jump_one, singular, same_cols) -> str:
    if not jump_one: return "undetermined"
    ratio = abs(float(jump_quarter)) / abs(float(jump_one))
    if ratio <= 0.10 and singular and same_cols: return "strong_veto"
    if 0.10 < ratio <= 0.35 and same_cols: return "expected_drop_still_fail"
    return "not_reduced" if ratio > 0.35 else "other"

def run_bypasses(site, *, case, budget, deadline, real_precalc, kwargs, compare_one, out: Path):
    from hamel.solver.driver import project_inactive_slots
    from hamel.solver.newton import SolveTimeout
    from hamel.solver.precalc import PrecalcError
    p3, s3 = site["p3"], site["s3"]
    before = {"p3": _copy_state(p3), "s3": _copy_state(s3), "production": budget.production, "kwargs": copy.deepcopy(kwargs)}
    site["p3_projection_differs"] = not _same(project_inactive_slots(p3, site["frozen"]), p3)
    if deadline(): raise SolveTimeout("运行超过墙钟上限")
    budget.note_bypass(); one = real_precalc(str(case), "1", _copy_state(s3), **copy.deepcopy(kwargs))
    if deadline(): raise SolveTimeout("运行超过墙钟上限")
    n_ref, matched = site.get("n_ref") or 1.0, bool(compare_one(one, site))
    if not _same(p3, before["p3"]) or not _same(s3, before["s3"]) or budget.production != before["production"] or not _same_kwargs(kwargs, before["kwargs"]):
        raise SitePollution("旁路污染了第三轮现场或生产计数")
    one_row = save_point(out, "endpoint_one", one, s3, n_ref, site.get("endpoint_eval_x"), site.get("endpoint_eval_F"))
    require_endpoint_match(matched, "1 端点未复现 T50 第四轮普通刷新")
    zero = zero_error = zero_row = None
    try:
        if deadline(): raise SolveTimeout("运行超过墙钟上限")
        budget.note_bypass(); zero = real_precalc(str(case), "1", _copy_state(p3), **copy.deepcopy(kwargs))
        if deadline(): raise SolveTimeout("运行超过墙钟上限")
        zero_row = save_point(out, "endpoint_zero", zero, s3, n_ref)
    except PrecalcError as exc:
        if not _domain_missing(exc): raise
        zero_error = str(exc)
    if not _same(p3, before["p3"]) or not _same(s3, before["s3"]) or budget.production != before["production"] or not _same_kwargs(kwargs, before["kwargs"]):
        raise SitePollution("旁路污染了第三轮现场或生产计数")
    _dump(out / "endpoints.json", {"p3_projection_differs": site["p3_projection_differs"], "zero_missing": zero_error, "one": one_row, "zero": zero_row, "one_matched": True})
    return one, zero, zero_error

def _same_kwargs(left, right) -> bool:
    for key in ("reaction_solid_kg_s", "previous_drain_kg_s", "previous_fuel_return_kg_s", "previous_fine_share", "redirected_return_kg_s", "redirected_fuel_out_kg_s"):
        a, b = left.get(key), right.get(key)
        if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
            if not np.array_equal(np.asarray(a), np.asarray(b)): return False
        elif a != b: return False
    return pickle.dumps(left.get("previous_release")) == pickle.dumps(right.get("previous_release"))

def run_formal(*, out: Path = OUT, case: Path = CASE, manifest: Path = MANIFEST, root: Path = ROOT, released: bool | None = None,
               solve=None, clock=time.monotonic, limit_s: float = LIMIT_S, compare_prefix_fn=None, compare_one_fn=None, skip_hash: bool = False) -> int:
    from hamel.cases.config import SolverConfig
    from hamel.solver import driver
    from hamel.solver.newton import SolveTimeout
    from hamel.solver.vector import unpack_state
    released = os.environ.get("T54_C_RELEASED") == "1" if released is None else released
    if not released: raise RuntimeError("阶段 C 未放行，拒绝正式求解")
    inputs = {"skipped": True} if skip_hash else verify_inputs(root=root, manifest_path=manifest, case=case)
    claim_output(out)
    started = clock()
    deadline = make_deadline(started, limit_s, clock)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True).strip()
    _dump(out / "started.json", {"commit": head, "limit_s": limit_s, "case": str(case), "inputs": inputs,
                                 "python": sys.version, "platform": platform.platform(), "started": started})
    budget, real_precalc, real_aligned = CallBudget(), driver.precalculate, driver.solve_aligned
    real_eval, real_newton = driver.evaluate_residual, driver.damped_newton
    from hamel.solver import newton as newton_mod
    real_note = newton_mod._note
    def note_hook(journal, iteration, merit, residual, delta, trials, scales, jacobian_ok=True):
        if site.get("newton_calls") == 4 and site.get("r4_delta") is None and delta is not None:
            from hamel.solver.gates import block_ratios
            from hamel.solver.newton import build_transform
            from hamel.solver.vector import unknown_slots
            site["r4_delta"] = np.array(delta, copy=True)
            log = np.asarray(build_transform(unknown_slots(site["last"]["result"].frozen), np.asarray(site.get("opened_x"), dtype=float), n_ref).log, dtype=int)
            names = [] if journal is None else (journal.get("names") or [])
            peak = None if not len(log) else {"index": int(log[int(np.argmax(np.abs(site["r4_delta"][log])))]), "value": float(site["r4_delta"][int(log[int(np.argmax(np.abs(site["r4_delta"][log])))])])}
            if peak is not None: peak["name"] = names[peak["index"]] if peak["index"] < len(names) else str(peak["index"])
            accepted = any(item.get("accepted") for item in (trials or []))
            blocks_before = None if journal is None or journal.get("blocks") is None else block_ratios(residual, journal["blocks"])
            site["r4_log"] = log
            site["r4_first"] = {"partial": True, "max_log": peak, "blocks_before": blocks_before, "blocks_after": None if not accepted else "pending", "accepted": accepted}
            np.savez(out / "r4_delta.npz", delta=site["r4_delta"], log=log)
        return real_note(journal, iteration, merit, residual, delta, trials, scales, jacobian_ok)
    newton_mod._note = note_hook
    n_ref = 1.0 if skip_hash else _n_ref(root)
    site, config = {"rounds": 0, "last": None, "log": [], "live_rounds": [], "need_bypass": False, "n_ref": n_ref, "phi": None}, SolverConfig(outer_precalc_relax=0.25)

    def counted(*args, **kwargs):
        if deadline(): raise SolveTimeout("运行超过墙钟上限")
        site["phi"] = kwargs.get("fly_ash_fraction")
        if site["need_bypass"] and not kwargs.get("consistency"):
            captured = site["captured"]
            captured["feedback"] = {k: copy.deepcopy(kwargs.get(k)) for k in kwargs}
            captured["release"] = copy.deepcopy(kwargs.get("previous_release")); captured["n_ref"] = n_ref
            _save_site(out, captured)
            compare_one = compare_one_fn or ((lambda result, _site: True) if skip_hash else (lambda result, cap=captured: compare_endpoint_one(result, cap, root=root)))
            run_bypasses(captured, case=case, budget=budget, deadline=deadline, real_precalc=real_precalc, kwargs=kwargs, compare_one=compare_one, out=out)
            site["need_bypass"] = False; site["formal_pending"] = True
            if deadline(): raise SolveTimeout("运行超过墙钟上限")
        budget.note_production(); result = real_precalc(*args, **kwargs)
        if deadline(): raise SolveTimeout("运行超过墙钟上限")
        previous = args[2] if len(args) > 2 else kwargs.get("previous")
        site["log"].append({"consistency": bool(kwargs.get("consistency")), "iteration": kwargs.get("iteration"),
                            "phi": kwargs.get("fly_ash_fraction"), "elapsed_s": clock() - started,
                            "temperature": None if previous is None else float(np.asarray(previous.bed_temperature_k)[0]),
                            "reaction": None if kwargs.get("reaction_solid_kg_s") is None else np.asarray(kwargs.get("reaction_solid_kg_s")).tolist()})
        if not kwargs.get("consistency"):
            site["last"] = {"previous": None if previous is None else _copy_state(previous), "result": result}
        return result

    def eval_hook(unknown, quantity, ledger=False):
        assembly = real_eval(unknown, quantity, ledger=ledger)
        if site.get("formal_pending") and site.get("formal_armed") and not ledger:
            last = site.get("last") or {}
            result = last.get("result")
            row = save_point(out, "formal_quarter", result if result is not None else type("R", (), {"frozen": quantity, "bottom_residual_kg_s": 0.0})(),
                             site["s3"], n_ref, unknown, assembly.values, x_entry=site.get("opened_x"))
            site["formal_row"] = row
            site["formal_pending"] = False
        return assembly

    def newton_hook(x0, *args, **kwargs):
        journal = kwargs.get("journal") if "journal" in kwargs else (args[7] if len(args) > 7 else None)
        site["journal"] = journal
        site["newton_calls"] = int(site.get("newton_calls") or 0) + 1
        site["formal_armed"] = site.get("newton_calls") == 4
        mark = 0 if journal is None else len(journal.get("iterations") or [])
        site.setdefault("newton_spans", []).append({"call": site["newton_calls"], "start": mark, "attempted_round": site.get("attempted_round")})
        try:
            result = real_newton(x0, *args, **kwargs)
        except Exception:
            site["newton_spans"][-1]["end"] = 0 if journal is None else len(journal.get("iterations") or [])
            site["newton_spans"][-1]["failed"] = True
            site["failed_round"] = site.get("attempted_round")
            raise
        site["newton_spans"][-1]["end"] = 0 if journal is None else len(journal.get("iterations") or [])
        if site.get("newton_calls") == 4:
            rows = [] if journal is None else (journal.get("iterations") or [])
            first = site.get("r4_first") or {}
            if result.iterations == 0 or len(rows) <= mark:
                site["r4_first"] = {"iterations": int(result.iterations), "zero_step": True}
            else:
                second = rows[mark + 1] if len(rows) > mark + 1 else None
                blocks_after = "missing" if not first.get("accepted") else None
                if first.get("accepted") and result.residual is not None and journal is not None and journal.get("blocks") is not None:
                    from hamel.solver.gates import block_ratios
                    blocks_after = block_ratios(result.residual, journal["blocks"]) if result.iterations == 1 or second is None else second.get("blocks")
                site["r4_first"] = {"iterations": int(result.iterations), "merit": rows[mark].get("merit"), "blocks_before": rows[mark].get("blocks"),
                                    "blocks_after": blocks_after, "max_log": first.get("max_log"), "second": None if second is None else {"merit": second.get("merit"), "jacobian_ok": second.get("jacobian_ok")}}
        site["formal_armed"] = False
        return result

    def aligned_hook(refresh, evaluate, prepare, monitor_from, consistent, cfg, deadline_cb=None, journal=None, **kwargs):
        site["journal"] = journal
        extra = kwargs.get("extra_gate")
        def refresh_wrap(x, iteration, consistency):
            site["attempted_round"] = int(iteration)
            site["omega"] = 0.25 if (not consistency and int(iteration) >= 4 and site.get("withdrawn_round") is None) else 1.0
            opened = refresh(x, iteration, consistency)
            site["opened_x"] = np.array(opened.x, copy=True)
            site.setdefault("attempts", []).append({"round": int(iteration), "consistency": bool(consistency), "omega": site["omega"]})
            return opened
        def monitor_hook(opened, values):
            monitor = monitor_from(opened, values)
            site["rounds"] += 1
            last = site.get("last") or {}
            previous = last.get("previous")
            solved = unpack_state(np.asarray(values, dtype=float), last["result"].frozen)
            gap = None if previous is None else float(np.max(np.abs(solved.bed_temperature_k - previous.bed_temperature_k)))
            omega = site.get("omega", 1.0)
            site["live_rounds"].append({"round": site["rounds"], "inner": "CONVERGED", "phi": site.get("phi"), "omega": omega, "completed": True,
                                        "gap_k": gap, "ash_relative": getattr(monitor, "ash_relative", None), "elapsed_s": clock() - started,
                                        "s_temp": float(solved.bed_temperature_k[0])})
            site["s_last"] = _copy_state(solved)
            if site["rounds"] == 3:
                frozen = last["result"].frozen
                captured = {"p3": _copy_state(last["previous"]), "s3": solved,
                            "frozen": frozen, "result": last["result"], "monitor": monitor, "round": 3,
                            "live_rounds": list(site["live_rounds"]), "release": last["result"].solid_context.released, "n_ref": n_ref}
                _save_site(out, captured)
                prefix_ok = compare_prefix(captured, root=root) if compare_prefix_fn is None else compare_prefix_fn(captured)
                require_endpoint_match(prefix_ok, "前三轮共同前缀未复现")
                site["captured"] = captured
                site["need_bypass"] = True
                site["s3"] = _copy_state(solved)
            return monitor
        def gate_hook(round_index, monitor, previous, refs, aligned):
            from hamel.solver.driver import _monitor
            from hamel.solver.gates import outer_met
            last, step_ok = site.get("last") or {}, None
            if round_index >= 4 and site.get("withdrawn_round") is None and site.get("s_last") is not None and last.get("previous") is not None:
                step_ok = bool(outer_met(_monitor(site["s_last"], last["result"].frozen), _monitor(last["previous"], last["result"].frozen), m_dot_ref=refs[1], n_dot_ref=refs[0], m_tot=refs[3], temperature_tolerance=cfg.outer_temperature_tolerance_k, relative_tolerance=cfg.outer_relative_tolerance))
            out_gate = extra(round_index, monitor, previous, refs, aligned) if extra is not None else aligned
            row = site["live_rounds"][-1]
            row.update(aligned_in=bool(aligned), aligned_out=bool(out_gate), step_ok=step_ok, omega=site.get("omega", 1.0), withdrawn=False)
            if site.get("withdrawn_round") is None and round_index >= 4 and aligned and step_ok:
                site["withdrawn_round"] = int(round_index); row["withdrawn"] = True
            return out_gate
        kwargs["extra_gate"] = gate_hook if extra is not None else None
        return real_aligned(refresh_wrap, evaluate, prepare, monitor_hook, consistent, cfg, deadline_cb, journal, **kwargs)

    driver.precalculate, driver.solve_aligned = counted, aligned_hook
    driver.evaluate_residual, driver.damped_newton = eval_hook, newton_hook
    result = error = None
    try:
        runner = driver.solve_case if solve is None else solve
        result = runner(str(case), "1", config=config, deadline=deadline, artifact_dir=str(out), restart=None, nested_start=None)
        if deadline(): raise SolveTimeout("运行超过墙钟上限")
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"; site["failed_round"] = site.get("failed_round") or site.get("attempted_round")
        _dump(out / "failure.json", {"error": error, "production": budget.production, "bypass": budget.bypass, "rounds": site["rounds"], "failed_round": site.get("failed_round")})
    finally:
        driver.precalculate, driver.solve_aligned = real_precalc, real_aligned
        driver.evaluate_residual, driver.damped_newton = real_eval, real_newton
        newton_mod._note = real_note
        journal = site.get("journal") or {}
        _dump(out / "rounds.json", {"log": site["log"], "live_rounds": site["live_rounds"], "attempts": site.get("attempts"),
                                    "r4_first": site.get("r4_first"), "formal": site.get("formal_row"), "withdrawn_round": site.get("withdrawn_round"),
                                    "failed_round": site.get("failed_round"), "newton_spans": site.get("newton_spans"),
                                    "journal": None if not journal else {"iterations": journal.get("iterations"), "names": journal.get("names")},
                                    "diagnostics": None if result is None else result.diagnostics})
    elapsed = clock() - started
    timed_out = elapsed >= limit_s or (error or "").startswith("SolveTimeout") or deadline()
    _dump(out / "summary.json", {"status": None if result is None else result.status, "reason": error if result is None else result.reason,
                                 "rounds": None if result is None else result.rounds, "elapsed_s": elapsed, "timed_out": timed_out,
                                 "production_precalc": budget.production, "bypass_precalc": budget.bypass, "error": error, "commit": head})
    if error or timed_out or result is None or result.status != "CONVERGED":
        return 1
    return 0

def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    inputs = verify_inputs()
    if "--formal" not in argv:
        print(json.dumps({"status": "CHECKED", "formal": False, "case": inputs["case"], "n_refs": inputs["n_refs"]}, ensure_ascii=False)); return 0
    if os.environ.get("T54_C_RELEASED") != "1":
        print("阶段 C 未放行，拒绝正式求解", file=sys.stderr); return 2
    try: return run_formal()
    except Exception as exc: print(f"{type(exc).__name__}: {exc}", file=sys.stderr); return 1

if __name__ == "__main__":
    raise SystemExit(main())
