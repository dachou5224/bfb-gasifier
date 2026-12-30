"""ADR 0068：用生产 solve_case 闭包和替身预计算核对外层欠松弛。不跑全炉。"""
import json, pickle
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from hamel.cases.config import SolverConfig
from hamel.solver import driver
from hamel.solver.frozen import AssemblyError
from hamel.solver.newton import NewtonResult
from hamel.solver.precalc import PrecalcResult, SolidContext
from hamel.solver.vector import pack_state, unknown_slots, unpack_state
from test_assembly import make_frozen, make_state

_CASE = Path(__file__).resolve().parents[1] / "data" / "cases" / "vtt_pressurized.json"
_ROOT = Path(__file__).resolve().parents[1]

def _result(frozen, state):
    return PrecalcResult(frozen, state, 971.0, {}, "B", 1e-4, 1e-4, 0.0, 0.0, (), 0.0, 1073.0, "B",
                         (1, 1e-4, "B", 0.0), (), (), 8, (), {}, SolidContext(SimpleNamespace(), SimpleNamespace()))

class _Assembly:
    def __init__(self, n):
        self.values, self.char_consumption_bed_kg_s = np.zeros(n), np.zeros((2, 2))
        self.char_consumption_free_kg_s = self.char_consumption_hover_kg_s = np.zeros((2, 2))
        self.redirect_char_kg_s = self.redirect_ash_kg_s = self.redirect_fuel_kg_s = self.redirect_enthalpy_w = 0.0

def _patch(monkeypatch, temperatures, frozen=None):
    frozen = frozen or make_frozen(ash_target_kg_s=0.0)
    seen, cursor = {"precalc": [], "newton": []}, {"i": 0}

    def fake_precalculate(*args, **kwargs):
        previous = args[2]
        state = make_state(frozen, temperature=1100.0) if previous is None else previous
        seen["precalc"].append({"consistency": bool(kwargs.get("consistency")), "temperature": None if previous is None else float(np.asarray(previous.bed_temperature_k)[0]),
                                "reaction": None if kwargs.get("reaction_solid_kg_s") is None else np.array(kwargs["reaction_solid_kg_s"], copy=True)})
        return _result(frozen, state)

    def fake_newton(x0, evaluate, scales, converged, feasible, merit_of, config, deadline=None, journal=None, *args, **kwargs):
        residual = np.asarray(evaluate(x0), dtype=float)
        index = min(cursor["i"], len(temperatures) - 1); cursor["i"] += 1
        packed = pack_state(make_state(frozen, temperature=float(temperatures[index])), frozen)
        seen["newton"].append(float(unpack_state(np.asarray(x0, dtype=float), frozen).bed_temperature_k[0]))
        if journal is not None:
            from hamel.solver import newton as newton_mod
            names = journal.setdefault("names", [slot.name for slot in unknown_slots(frozen)])
            delta = np.zeros_like(np.asarray(x0, dtype=float))
            for i, name in enumerate(names):
                if name.endswith(".Ar"): delta[i] = 1e-5
                if name.endswith(".H2") and ".gas_outflow." in name: delta[i] = -5e-6; break
            newton_mod._note(journal, 1, 0.0, residual, delta, [{"accepted": True}], np.ones_like(delta))
        return NewtonResult("CONVERGED", "", packed, residual, 1, 0.0)

    def fake_residual(unknown, quantity, ledger=False):
        assembly = _Assembly(len(unknown_slots(quantity)))
        assembly.char_consumption_bed_kg_s = np.zeros((quantity.n_bed, quantity.n_class))
        assembly.char_consumption_free_kg_s = assembly.char_consumption_hover_kg_s = np.zeros((quantity.n_freeboard, quantity.n_class))
        return assembly

    monkeypatch.setattr(driver, "precalculate", fake_precalculate)
    monkeypatch.setattr(driver, "construct", lambda first, precalc_fn, m_ref, **kwargs: (first, [], ""))
    monkeypatch.setattr(driver, "damped_newton", fake_newton)
    monkeypatch.setattr(driver, "evaluate_residual", fake_residual)
    monkeypatch.setattr(driver, "solid_feedback", lambda state, frozen: (np.zeros(2), (0.0, 0.0, 0.0, 0.0)))
    return seen, frozen

def _ordinary(seen):
    return [row for row in seen["precalc"] if not row["consistency"] and row["temperature"] is not None]

def _consistent_rounds(seen):
    rounds, ordinary_round = [], 0
    for row in seen["precalc"]:
        if row["consistency"]: rounds.append(ordinary_round)
        elif row["temperature"] is not None or ordinary_round == 0: ordinary_round += 1
    return rounds

def _load_run_c():
    import importlib.util
    path = _ROOT / "reports" / "t54-outer-input-relaxation" / "run_c.py"
    spec = importlib.util.spec_from_file_location("t54_run_c", path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module

def _stub_solve(path, case_id, **kwargs):
    return driver.solve_case(path, case_id, config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=4, nu_max=1),
                             deadline=kwargs.get("deadline"), artifact_dir=kwargs.get("artifact_dir"))

def test_formal_entry_rejects_zero_before_precalc(monkeypatch):
    seen, _ = _patch(monkeypatch, [1100.0])
    with pytest.raises(AssemblyError, match="隔离旁路"): driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.0, outer_round_limit=1))
    assert seen["precalc"] == []

def test_round_four_receives_quarter_mix_and_packs_true_solution(monkeypatch):
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0, 1140.0])
    driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=5, nu_max=1))
    ordinary = _ordinary(seen)
    assert [ordinary[i]["temperature"] for i in (1, 2, 3)] == [pytest.approx(1000.0), pytest.approx(1025.0), pytest.approx(1053.75)]
    assert seen["newton"][3] == pytest.approx(1100.0) and seen["newton"][4] == pytest.approx(1140.0)

def test_feedback_stays_on_true_solution(monkeypatch):
    seen, frozen = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0])
    def residual(unknown, quantity, ledger=False):
        assembly = _Assembly(len(unknown_slots(quantity))); assembly.char_consumption_bed_kg_s = np.zeros((quantity.n_bed, quantity.n_class))
        assembly.char_consumption_bed_kg_s[0, 0] = float(unpack_state(np.asarray(unknown, dtype=float), quantity).bed_temperature_k[0]); return assembly
    monkeypatch.setattr(driver, "evaluate_residual", residual)
    driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=4, nu_max=1))
    assert _ordinary(seen)[2]["temperature"] == pytest.approx(1025.0) and _ordinary(seen)[2]["reaction"][0] == pytest.approx(-1100.0)

def test_default_restart_nested_and_explicit_one_share_call_trace(monkeypatch):
    traces = []
    for omega in (None, 1.0):
        seen, _ = _patch(monkeypatch, [1100.0, 1100.0, 1100.0])
        config = SolverConfig(outer_round_limit=3, nu_max=1) if omega is None else SolverConfig(outer_precalc_relax=omega, outer_round_limit=3, nu_max=1)
        driver.solve_case(str(_CASE), "1", config=config)
        traces.append(([(row["temperature"], row["consistency"]) for row in seen["precalc"]], list(seen["newton"])))
    assert traces[0] == traces[1]
    for frozen, temp, start in ((make_frozen(ash_target_kg_s=0.0), 1080.0, "restart"), (make_frozen(n_bed=16, n_free=16, fuel_feed_balance_index=14, ash_target_kg_s=0.0), 1075.0, "nested_start")):
        seen, _ = _patch(monkeypatch, [temp, temp], frozen=frozen)
        driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_round_limit=2, nu_max=1), **{start: (make_state(frozen, temperature=temp), frozen, SimpleNamespace())})
        assert [row for row in seen["precalc"] if not row["consistency"]][0]["temperature"] == pytest.approx(temp)

def test_dual_gate_withdrawal_ash_and_cross_round_cases(monkeypatch):
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1025.0, 1025.0, 1025.0, 1025.0, 1025.0])
    result = driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=8, nu_max=1))
    assert _consistent_rounds(seen) == [7] and result.rounds >= 7
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1100.0, 1100.0, 1100.0])
    result = driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=5, nu_max=1))
    assert _ordinary(seen)[2]["temperature"] == pytest.approx(1025.0) and _consistent_rounds(seen) == [] and result.status == "NOT_CONVERGED"
    frozen = make_frozen(ash_target_kg_s=1.0e-3)
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1025.02, 1025.02, 1025.02, 1025.02], frozen=frozen)
    result = driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=6, nu_max=1))
    assert _ordinary(seen)[3]["temperature"] == pytest.approx(1025.005) and _consistent_rounds(seen) == []
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1025.02, 1100.0, 1100.0])
    driver.solve_case(str(_CASE), "1", config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=5, nu_max=1))
    assert _ordinary(seen)[3]["temperature"] == pytest.approx(1025.005) and _consistent_rounds(seen) == []

def test_mask_exit_stays_inactive_then_reentry_does_not_revive_inventory():
    frozen_on = make_frozen(); previous = solved = make_state(frozen_on)
    previous.freeboard_char_free_kg[0, 0] = solved.freeboard_char_free_kg[0, 0] = 8.0
    frozen_off = make_frozen(free_absent=np.array(frozen_on.free_absent, copy=True)); frozen_off.free_absent[0, 0] = True
    exited = driver.mix_precalc_input(previous, solved, 0.25, frozen_off)
    stayed = driver.mix_precalc_input(exited, exited, 0.25, frozen_off)
    revived = make_state(frozen_on); revived.freeboard_char_free_kg[0, 0] = 4.0
    entered = driver.mix_precalc_input(stayed, revived, 0.25, frozen_on)
    assert exited.freeboard_char_free_kg[0, 0] == stayed.freeboard_char_free_kg[0, 0] == pytest.approx(0.0)
    assert entered.freeboard_char_free_kg[0, 0] == pytest.approx(1.0)

def test_run_entry_hash_budget_timeout_and_endpoint_block():
    module = _load_run_c(); ledger, bypass = module.CallBudget(), module.CallBudget()
    for _ in range(40): ledger.note_production()
    bypass.note_bypass(); bypass.note_bypass()
    with pytest.raises(module.BudgetExceeded): ledger.note_production()
    with pytest.raises(module.BudgetExceeded): bypass.note_bypass()
    with pytest.raises(module.BudgetExceeded): module.check_deadline(0.0, limit_s=0.0, now=1.0)
    with pytest.raises(module.EndpointMismatch): module.require_endpoint_match(False, "1 端点未复现")
    assert callable(module.make_deadline(0.0, limit_s=1.0, clock=lambda: 2.0))

def test_formal_orchestration_uses_callable_deadline_and_real_clock(tmp_path):
    module, seen, ticks = _load_run_c(), {"precalc": 0}, {"n": 0}
    def clock():
        ticks["n"] += 1; return 0.0 if ticks["n"] == 1 else 10.0
    def solve(path, case_id, *, deadline=None, config=None, artifact_dir=None, **kwargs):
        driver._clock(deadline); driver.precalculate(path, case_id, None); seen["precalc"] += 1
        return driver.SolveResult("NOT_CONVERGED", "stub", 0)
    assert module.run_formal(out=tmp_path / "late", case=_CASE, released=True, solve=solve, skip_hash=True, clock=clock, limit_s=1.0) == 1
    assert seen["precalc"] == 0 and "SolveTimeout" in json.loads((tmp_path / "late" / "failure.json").read_text(encoding="utf-8"))["error"]

def test_formal_orchestration_blocks_hash_existing_dir_budget_pollution_and_endpoint(tmp_path, monkeypatch):
    module = _load_run_c(); bad_case = tmp_path / "bad.json"; bad_case.write_text("{}", encoding="utf-8")
    with pytest.raises(RuntimeError, match="哈希"): module.run_formal(out=tmp_path / "hash", case=bad_case, released=True, skip_hash=False)
    existing = tmp_path / "used"; existing.mkdir()
    with pytest.raises(RuntimeError, match="拒绝复用"): module.run_formal(out=existing, case=_CASE, released=True, skip_hash=True, solve=lambda *a, **k: None)
    def boom_budget(path, case_id, *, deadline=None, **kwargs):
        for _ in range(41): driver.precalculate(path, case_id, None)
        return driver.SolveResult("NOT_CONVERGED", "budget", 0)
    frozen = make_frozen(ash_target_kg_s=0.0)
    monkeypatch.setattr(driver, "precalculate", lambda *a, **k: _result(frozen, make_state(frozen)))
    assert module.run_formal(out=tmp_path / "budget", case=_CASE, released=True, skip_hash=True, solve=boom_budget) == 1
    seen, _ = _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0])
    assert module.run_formal(out=tmp_path / "endpoint", case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: False, solve=_stub_solve) == 1
    assert all(row["temperature"] != pytest.approx(1025.0) for row in _ordinary(seen)) and (tmp_path / "endpoint" / "site_round3.pkl").is_file()
    _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0])
    assert module.run_formal(out=tmp_path / "pollute", case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: site["p3"].bed_temperature_k.__setitem__(0, -1.0) or True, solve=_stub_solve) == 1
    assert "SitePollution" in json.loads((tmp_path / "pollute" / "failure.json").read_text(encoding="utf-8"))["error"]

def test_formal_orchestration_same_site_bypass_then_quarter_refresh(tmp_path, monkeypatch):
    module = _load_run_c(); _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0, 1140.0])
    temps, real = [], driver.precalculate
    def tracking(*args, **kwargs):
        previous = args[2]; temps.append(None if previous is None else float(np.asarray(previous.bed_temperature_k)[0])); return real(*args, **kwargs)
    monkeypatch.setattr(driver, "precalculate", tracking)
    assert module.run_formal(out=tmp_path / "ok", case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: True, solve=_stub_solve) == 1
    assert 1100.0 in temps and 1000.0 in temps and 1025.0 in temps
    recovered = module.recover_evidence(tmp_path / "ok"); s3 = pickle.loads((tmp_path / "ok" / "site_round3.pkl").read_bytes())["s3"]
    for tag in ("endpoint_one", "endpoint_zero", "formal_quarter"):
        frozen_i = pickle.loads((tmp_path / "ok" / f"{tag}_frozen.pkl").read_bytes())
        assert np.allclose(recovered["points"][tag]["x_entry"], pack_state(s3, frozen_i)) and recovered["points"][tag]["F"].shape == recovered["points"][tag]["x0"].shape
    assert recovered["table"]["one"]["U_15"] is not None and recovered["r4_first"] is not None

def _require_t50():
    module = _load_run_c()
    try: module.verify_inputs()
    except (FileNotFoundError, RuntimeError): pytest.skip("缺少已核哈希的 T50 存档")
    return module

def test_t50_prefix_and_endpoint_comparators_accept_originals_and_reject_swaps(monkeypatch):
    module = _require_t50()
    frozen3, frozen4 = pickle.loads((_ROOT / ".scratch/t50/a/frozen_07.pkl").read_bytes()), pickle.loads((_ROOT / ".scratch/t50/a/frozen_08.pkl").read_bytes())
    p3, s3 = pickle.loads((_ROOT / ".scratch/t50/a/state_07.pkl").read_bytes()), pickle.loads((_ROOT / ".scratch/t50/a/state_08.pkl").read_bytes())
    live = [{"inner": "CONVERGED", "phi": 0.3}, {"inner": "CONVERGED", "phi": 1.0}, {"inner": "CONVERGED", "phi": 1.0}]
    site = {"p3": p3, "s3": s3, "frozen": frozen3, "live_rounds": live}
    assert module.compare_prefix(site) and not module.compare_prefix({"p3": s3, "s3": p3, "frozen": frozen3, "live_rounds": live})
    assert not module.compare_prefix({"p3": p3, "s3": s3, "frozen": frozen3}) and not module.compare_prefix({"p3": p3, "s3": s3, "frozen": frozen3, "live_rounds": [{"inner": "CONVERGED", "phi": 0.9}] * 3})
    seen, real = [], __import__("hamel.solver.residual", fromlist=["evaluate_residual"]).evaluate_residual
    monkeypatch.setattr("hamel.solver.residual.evaluate_residual", lambda unknown, frozen, ledger=False: seen.append(np.array(unknown, copy=True)) or real(unknown, frozen, ledger=ledger))
    result = _result(frozen4, s3)
    assert module.compare_endpoint_one(result, site) and seen and np.array_equal(seen[-1], np.load(_ROOT / ".scratch/t50/a/r4_step.npz")["x0"])
    perturbed = driver.copy_reactor_state(s3); perturbed.bed_temperature_k[-1] += 50.0
    assert not module.compare_endpoint_one(result, {"p3": p3, "s3": perturbed, "frozen": frozen3, "live_rounds": live})
    assert module.classify_c2(-1.6, -16.9, True, True) == "strong_veto"

def test_release_deepcopy_blocks_bypasses_from_mutating_production_site(tmp_path, monkeypatch):
    module, release = _load_run_c(), SimpleNamespace(mark=0)
    _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1140.0, 1140.0]); real = driver.precalculate
    def wrapped(*args, **kwargs):
        rel = kwargs.get("previous_release")
        if rel is not None and hasattr(rel, "mark"): rel.mark += 1
        result = real(*args, **kwargs); result.solid_context = SolidContext(SimpleNamespace(), release); return result
    monkeypatch.setattr(driver, "precalculate", wrapped)
    assert module.run_formal(out=tmp_path / "release", case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: True, solve=_stub_solve) == 1
    assert release.mark == 3 and pickle.loads((tmp_path / "release" / "site_round3.pkl").read_bytes())["feedback"]["previous_release"].mark == 2

def test_timeout_after_last_precalc_cannot_return_success(tmp_path, monkeypatch):
    module, ticks, frozen = _load_run_c(), {"n": 0}, make_frozen(ash_target_kg_s=0.0)
    monkeypatch.setattr(driver, "precalculate", lambda *a, **k: _result(frozen, make_state(frozen)))
    def clock():
        ticks["n"] += 1; return 0.0 if ticks["n"] <= 3 else 10.0
    def solve(path, case_id, *, deadline=None, **kwargs):
        driver.precalculate(path, case_id, None); return driver.SolveResult("CONVERGED", "", 1)
    assert module.run_formal(out=tmp_path / "late_ok", case=_CASE, released=True, skip_hash=True, solve=solve, clock=clock, limit_s=1.0) == 1
    assert json.loads((tmp_path / "late_ok" / "summary.json").read_text(encoding="utf-8"))["timed_out"] is True

def _gate_solve(path, case_id, **kwargs):
    return driver.solve_case(path, case_id, config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=8, nu_max=1), deadline=kwargs.get("deadline"), artifact_dir=kwargs.get("artifact_dir"))

def _r4_blocks(out, monkeypatch, *, interrupt, fail_second):
    from hamel.cases.assemble import assemble_case
    from hamel.solver import newton as newton_mod
    from hamel.solver.newton import SolveTimeout
    module = _load_run_c(); _patch(monkeypatch, [1000.0, 1000.0, 1100.0, 1025.02])
    fake, real_note = driver.damped_newton, newton_mod._note
    frozen = make_frozen(ash_target_kg_s=0.0); n_ref = float(driver._references(assemble_case(str(_CASE), "1").physical)[0])
    slots = unknown_slots(frozen); t_idx = next(slot.index for slot in slots if slot.kind == "temperature")
    gas = [slot.index for slot in slots if slot.kind == "gas_outflow"]; mark = {"x0": None, "notes": 0, "steps": 0, "calls": 0}
    def residual(unknown, quantity, ledger=False):
        assembly = _Assembly(len(unknown_slots(quantity))); x = np.asarray(unknown, dtype=float)
        if mark["calls"] >= 4:
            if mark["x0"] is None: mark["x0"] = x.copy()
            scale = 1.0 - min(1.0, abs(float(x[t_idx] - mark["x0"][t_idx]))) * (1.0 - (0.1 if fail_second else 1e-8))
            assembly.values[gas[0]], assembly.values[gas[1]] = 3.0 * n_ref * scale, 4.0 * n_ref * scale
        assembly.char_consumption_bed_kg_s = np.zeros((quantity.n_bed, quantity.n_class))
        assembly.char_consumption_free_kg_s = assembly.char_consumption_hover_kg_s = np.zeros((quantity.n_freeboard, quantity.n_class))
        return assembly
    def step(matrix, residual, y, scales, blocks):
        mark["steps"] += 1
        if fail_second and mark["steps"] >= 2: raise np.linalg.LinAlgError("second")
        delta = np.zeros_like(np.asarray(y, dtype=float)); delta[t_idx] = -1.0; return delta
    def wrapped(x0, *args, **kwargs):
        mark["calls"] += 1
        return (newton_mod.damped_newton if mark["calls"] >= 4 else fake)(x0, *args, **kwargs)
    def note(journal, iteration, merit, residual, delta, trials, scales, jacobian_ok=True):
        real_note(journal, iteration, merit, residual, delta, trials, scales, jacobian_ok); mark["notes"] += 1
        if interrupt and mark["notes"] == 4: raise SolveTimeout("r4 first note")
    monkeypatch.setattr(driver, "evaluate_residual", residual); monkeypatch.setattr(newton_mod, "_newton_step", step)
    monkeypatch.setattr(driver, "damped_newton", wrapped); monkeypatch.setattr(newton_mod, "_note", note)
    solve = lambda path, case_id, **kwargs: driver.solve_case(path, case_id, config=SolverConfig(outer_precalc_relax=0.25, outer_round_limit=4, nu_max=2), deadline=kwargs.get("deadline"), artifact_dir=kwargs.get("artifact_dir"))
    module.run_formal(out=out, case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: True, solve=solve)
    return module.recover_evidence(out)["r4_first"]["blocks_after"]

def test_recover_normal_round4_interrupt_and_round6_interrupt(tmp_path, monkeypatch):
    module = _load_run_c(); temps = [1000.0, 1000.0, 1100.0, 1025.02, 1025.02, 1025.02, 1025.02, 1025.02]; _patch(monkeypatch, temps)
    module.run_formal(out=tmp_path / "gate", case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: True, solve=_gate_solve)
    recovered = module.recover_evidence(tmp_path / "gate"); live = recovered["rounds"]["live_rounds"]
    assert recovered["withdrawn_round"] == 5 and recovered["first_consistent"] == 7 and live[5]["omega"] == 1.0 and live[4]["step_ok"] is True
    assert recovered["r4_first"]["max_log"]["name"].endswith(".H2") and recovered["r4_first"]["max_log"]["value"] == pytest.approx(-5e-6) and (tmp_path / "gate" / "r4_delta.npz").is_file()
    after = [_r4_blocks(tmp_path / tag, monkeypatch, interrupt=interrupt, fail_second=fail_second) for tag, interrupt, fail_second in (("one", False, False), ("cut", True, False), ("second", False, True))]
    assert after[0]["gas"] == pytest.approx(5e-8, rel=1e-6) and after[0] == after[1] and after[2]["gas"] == pytest.approx(0.5)
    _patch(monkeypatch, temps); calls = {"n": 0}; real_newton = driver.damped_newton
    def boom_r6(x0, *args, **kwargs):
        calls["n"] += 1
        if calls["n"] == 6: raise RuntimeError("r6 entry interrupt")
        return real_newton(x0, *args, **kwargs)
    monkeypatch.setattr(driver, "damped_newton", boom_r6)
    assert module.run_formal(out=tmp_path / "r6cut", case=_CASE, released=True, skip_hash=True, compare_prefix_fn=lambda site: True, compare_one_fn=lambda result, site: True, solve=_gate_solve) == 1
    late = module.recover_evidence(tmp_path / "r6cut")
    assert late["withdrawn_round"] == 5 and late["rounds"]["failed_round"] == 6 and late["rounds"]["attempts"][-1]["omega"] == 1.0
