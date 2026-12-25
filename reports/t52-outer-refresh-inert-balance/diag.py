"""T52 阶段 C1、C2、D 诊断。命令、额度与判据见同目录 plan.md。

selfcheck：合成自检。c1：8+8 同一状态单次刷新。c2：惰性物料与分组建阵成本。
d：S16 第三轮末到第四轮入口的已存证据与固定矩阵线性分解。finalize：汇总表格与账本。
"""
from __future__ import annotations
import copy, csv, hashlib, importlib.util, json, pickle, platform, signal, sys, time
from dataclasses import fields
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
HERE, OUT = Path(__file__).resolve().parent, ROOT / ".scratch/t52"
CASE, T31, T50 = ROOT / "data/cases/vtt_pressurized.json", ROOT / ".scratch/t31", ROOT / ".scratch/t50/a"
RELEASE, RELEASE_SHA = ".scratch/t35/1x/release.pkl", "86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c"
LIMIT_RES, WALL_S = 600, 1800.0
ALARM = {"selfcheck": 60, "c1": 900, "c2": 300, "d": 300, "d_rev": 300, "d_review": 120}
C1_IN = ["data/cases/vtt_pressurized.json", ".scratch/t31/state.npz", ".scratch/t31/frozen.pkl", ".scratch/t31/run.json", RELEASE]
D_IN = [f".scratch/t50/a/{n}" for n in ("frozen_07.pkl", "frozen_08.pkl", "state_07.pkl", "state_08.pkl", "round_3_end.npz", "r4_step.npz",
                                         "r4_blocks.json", "r4_transform.json", "r4_names.pkl", "precalc_log.json", "round_cmp.json")]
NONREACTIVE = ("N2", "Ar", "NH3", "H2S")

class Fuse(RuntimeError): pass
class StageTimeout(RuntimeError): pass

def tol_ok(got, ref):
    got, ref = np.asarray(got, float), np.asarray(ref, float)
    return bool(got.shape == ref.shape and np.all(np.abs(got - ref) <= 1e-14 + 1e-10 * np.abs(ref)))

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def _plain(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, (np.floating, np.integer, np.bool_)): return value.item()
    if isinstance(value, (set, tuple)): return list(value)
    return str(value)

def dump(path, obj): Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=_plain), encoding="utf-8")
def load(path): return json.loads(Path(path).read_text(encoding="utf-8"))

def references():
    t41 = load(ROOT / "reports/t41-freeboard-enthalpy-and-profile-audit/ledger.json")
    manifest = load(ROOT / "reports/t50-newton-globalization/evidence_manifest.json")
    ref = {"data/cases/vtt_pressurized.json": t41["identity"]["case_sha256"], RELEASE: RELEASE_SHA}
    for name in ("state.npz", "frozen.pkl", "run.json"):
        ref[f".scratch/t31/{name}"] = t41["snapshots"]["A"]["verification"]["expected"][name]
    ref.update({item["path"]: item["sha256"] for item in manifest["artifacts"]})
    ref.update(manifest["stage_d_inputs"])
    return ref

def verify(paths):
    ref, rows = references(), []
    for rel in paths:
        got = sha(ROOT / rel) if (ROOT / rel).exists() else "MISSING"
        rows.append({"path": rel, "expected": ref.get(rel), "actual": got, "ok": got == ref.get(rel)})
    if not all(row["ok"] for row in rows): raise SystemExit(f"输入哈希不符或缺失：{[r for r in rows if not r['ok']]}")
    return rows

class Budget:
    """跨子命令累计的额度。上限在调用前检查，超额前熔断。"""
    def __init__(self, stage, path=None, wall=WALL_S):
        self.path = OUT / "budget.json" if path is None else path
        empty = {"residual": 0, "precalc": 0, "jacobian": 0, "precalc_internal_residual": 0, "linear_solves": 0, "wall_s": 0.0, "stages": {}}
        self.data = load(self.path) if self.path.exists() else empty
        if self.data["wall_s"] + ALARM.get(stage, 0) > wall: raise SystemExit("累计墙钟额度不足，拒绝启动")
        self.stage, self.t0 = stage, time.monotonic()
    def take(self, key, limit=None, n=1):
        if limit is not None and self.data[key] + n > limit:
            self.save(fuse=f"{key} 第 {self.data[key] + n} 次超过上限 {limit}"); raise Fuse(f"{key} 即将超额")
        self.data[key] += n
    def save(self, **extra):
        self.data["stages"][self.stage] = {"elapsed_s": time.monotonic() - self.t0, **extra}
        self.data["wall_s"] = float(sum(item["elapsed_s"] for item in self.data["stages"].values()))
        dump(self.path, self.data)

def start(stage):
    folder = OUT / stage
    if (folder / "started.json").exists(): raise SystemExit(f"{stage} 已有启动标记，拒绝重跑")
    folder.mkdir(parents=True, exist_ok=True)
    budget = Budget(stage)
    dump(folder / "started.json", {"stage": stage, "alarm_s": ALARM[stage], "head": _head(), "python": sys.version, "numpy": np.__version__})
    def alarm(_s, _f): raise StageTimeout(f"{stage} 进程硬超时 {ALARM[stage]} s")
    signal.signal(signal.SIGALRM, alarm); signal.alarm(ALARM[stage])
    return folder, budget

def _head():
    ref = (ROOT / ".git/HEAD").read_text().strip()
    return (ROOT / ".git" / ref[5:]).read_text().strip() if ref.startswith("ref: ") else ref

def counted(budget, key="residual", limit=LIMIT_RES):
    from hamel.solver.residual import evaluate_residual
    def wrapper(*args, **kwargs):
        budget.take(key, limit); return evaluate_residual(*args, **kwargs)
    return wrapper

def align(old, new):
    """按槽名对齐。返回旧下标、新下标、新增名、退出名。缺槽不填零。"""
    io, inew = {n: i for i, n in enumerate(old)}, {n: i for i, n in enumerate(new)}
    if len(io) != len(old) or len(inew) != len(new): raise ValueError("槽名重复")
    common = [n for n in new if n in io]
    return (np.array([io[n] for n in common], int), np.array([inew[n] for n in common], int),
            [n for n in new if n not in io], [n for n in old if n not in inew])

def kind(name): return name.split("].", 1)[1].split(".")[0]
def block(name): k = kind(name); return "gas" if k == "gas_outflow" else "energy" if k == "temperature" else "solid"
def part(name):
    """D 的四个互斥右端：气相、能量、灰、其余固相。"""
    b = block(name); return b if b != "solid" else ("ash" if kind(name) == "ash" else "other_solid")
def sub(name):
    k = kind(name); return k if k in ("gas_outflow", "temperature") else f"{name.split('].', 1)[0].split('[')[0]}.{name.split('].', 1)[1]}".rsplit(".k", 1)[0]

def weights(names, refs):
    return np.array([1.0 / refs[0] if block(n) == "gas" else 1.0 / refs[2] if block(n) == "energy" else 1.0 / refs[1] for n in names])

def norms(values, names, key=block):
    out = {}
    for label in sorted({key(n) for n in names}):
        idx = [i for i, n in enumerate(names) if key(n) == label]
        v = np.asarray(values, float)[idx]; at = int(np.argmax(np.abs(v)))
        out[label] = {"n": len(idx), "l2": float(np.linalg.norm(v)), "sq": float(v @ v), "inf": float(abs(v[at])), "argmax": names[idx[at]], "signed": float(v[at])}
    return out

def compare(old, new):
    """旧、新同名字段。数组：逐位、最大绝对差与位置、非零参考相对差、零与非零转换、T51 §3。"""
    if old is None or new is None or isinstance(old, str): return {"bitwise": old == new, "old": old, "new": new}
    a, b = np.asarray(old), np.asarray(new)
    if a.shape != b.shape: return {"bitwise": False, "shape_old": list(a.shape), "shape_new": list(b.shape)}
    if a.dtype == bool:
        changed = np.argwhere(a != b)
        return {"bitwise": not changed.size, "changed": int(len(changed)), "where": changed.tolist(), "true_old": int(a.sum()), "true_new": int(b.sum())}
    a, b = a.astype(float), b.astype(float); d = np.abs(b - a)
    at = tuple(int(i) for i in np.unravel_index(int(np.argmax(d)), d.shape)) if d.size else ()
    nz = a != 0.0
    return {"bitwise": a.tobytes() == b.tobytes(), "max_abs": float(d.max()) if d.size else 0.0, "at": list(at),
            "old_at": float(a[at]) if d.size else float(a), "new_at": float(b[at]) if d.size else float(b),
            "max_rel_nonzero_ref": float(np.max(d[nz] / np.abs(a[nz]))) if nz.any() else None,
            "zero_to_nonzero": int(np.sum(~nz & (b != 0))), "nonzero_to_zero": int(np.sum(nz & (b == 0))), "t51_tol": tol_ok(b, a)}

def state_bits(state):
    return {f.name: np.asarray(getattr(state, f.name)).tobytes() for f in fields(state)}

def t47_digest():
    spec = importlib.util.spec_from_file_location("t47_bench", ROOT / "reports/t47-opt1-solver-performance/bench.py")
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    ledger = load(ROOT / "reports/t47-opt1-solver-performance/ledger.json")["after"]["summary"]["A"]["precalc"]["digests"]
    return module.summarize, ledger

# ---------------------------------------------------------------- selfcheck
def selfcheck():
    folder, _ = start("selfcheck"); rows = {}
    ia, ib, added, exited = align(["a", "b", "c", "d"], ["c", "a", "e"])
    rows["align"] = ia.tolist() == [2, 0] and ib.tolist() == [0, 1] and added == ["e"] and exited == ["b", "d"]
    rng = np.random.default_rng(52); n = 12
    names = [f"bed[b={i},geo={i}].{k}" for i, k in enumerate(["gas_outflow.suspension.CO"] * 4 + ["temperature"] * 2 + ["ash.free.k1"] * 3 + ["char.bed.k1"] * 3)]
    J, F = rng.normal(size=(n, n)) + 4 * np.eye(n), rng.normal(size=n)
    parts = {p: np.where([part(nm) == p for nm in names], F, 0.0) for p in ("gas", "energy", "ash", "other_solid")}
    cover = sum((np.array([part(nm) == p for nm in names])).astype(int) for p in parts)
    sols = {p: np.linalg.solve(J, -v) for p, v in parts.items()}
    rows["partition"] = bool(np.all(cover == 1)) and tol_ok(sum(sols.values()), np.linalg.solve(J, -F))
    y, d, order = np.array([0.3, 2.0, -1.0]), np.array([0.1, -0.2, 0.05]), 0.5
    x_of = lambda v: np.array([np.exp(v[0]), np.sign(v[1]) * abs(v[1]) ** (1 / order), v[2]])
    numeric = (x_of(y + 1e-7 * d) - x_of(y - 1e-7 * d)) / 2e-7
    analytic = np.array([np.exp(y[0]) * d[0], abs(y[1]) ** (1 / order - 1) / order * d[1], d[2]])
    rows["tangent"] = bool(np.allclose(numeric, analytic, rtol=1e-6))
    test = Budget("selfcheck", folder / "fuse_budget.json", wall=1e9)
    try:
        for _ in range(4): test.take("residual", 3)
        rows["fuse"] = False
    except Fuse:
        rows["fuse"] = test.data["residual"] == 3
    rows["missing_not_zero"] = "b" in exited and "b" not in [["c", "a", "e"][i] for i in ib]
    rows["ok"] = all(rows.values()); dump(folder / "selfcheck.json", rows); print(json.dumps(rows))
    signal.alarm(0)
    return 0 if rows["ok"] else 1

# ---------------------------------------------------------------- C1
def c1():
    folder, budget = start("c1"); report = {"inputs": verify(C1_IN)}
    from hamel.cases.assemble import assemble_case
    from hamel.solver import driver, inert_balance
    from hamel.solver.driver import _ash_relative, _blocks, _case_field, _monitor, _references, solid_feedback
    from hamel.solver.gates import block_ratios, inner_met
    from hamel.solver.precalc import precalculate
    from hamel.solver.sensitivity import redirect_feedback
    from hamel.solver.vector import pack_state, unknown_slots, unpack_state
    x = np.load(T31 / "state.npz")["x"]; frozen = pickle.loads((T31 / "frozen.pkl").read_bytes())
    release = pickle.loads((ROOT / RELEASE).read_bytes()); run = load(T31 / "run.json")
    assembled = assemble_case(str(CASE), "1"); refs = tuple(float(v) for v in _references(assembled.physical)); config = assembled.solver
    phi = float(_case_field(str(CASE), "1", "fly_ash_fraction")); names0 = [s.name for s in unknown_slots(frozen)]
    if len(x) != 518 or len(names0) != 518 or frozen.hover_closure != "A" or config.hover_closure != "A" or phi != 1.0:
        raise SystemExit("8+8 A 快照身份不符")
    state = unpack_state(x, frozen); res = counted(budget)
    checks = {"pack_roundtrip_bitwise": pack_state(state, frozen).tobytes() == x.tobytes(), "refs": refs}
    r0 = res(x, frozen); blocks0 = _blocks(frozen, *refs); ratios0 = block_ratios(r0.values, blocks0)
    checks["ratios"] = {k: {"got": v, "ref": run["ratios"][k], "ok": tol_ok(v, run["ratios"][k])} for k, v in ratios0.items()}
    checks["inner_met"] = inner_met(r0.values, blocks0, config.residual_tolerance)
    checks["ash_relative"] = {"got": _ash_relative(state, frozen, r0), "ref_after_floor": run["diagnostics"]["negative_floor"].get("ash_after")}
    checks["floored"] = run["diagnostics"]["negative_floor"]["components"]
    original = driver.evaluate_residual; driver.evaluate_residual = res
    try: reaction, redirect = solid_feedback(state, frozen)
    finally: driver.evaluate_residual = original
    drain = float(frozen.drain_ash_kg_s + np.sum(frozen.drain_char_kg_s)); fuel_return = float(np.sum(frozen.fuel_down_free_kg_s[-1]))
    fine = float(frozen.bed_ash_fine_share); bed_return, _, fuel_out = redirect_feedback(config.hover_closure, redirect)
    feedback = {"reaction_kg_s": reaction, "redirect": redirect, "drain_kg_s": drain, "fuel_return_kg_s": fuel_return, "fine_share": fine,
                "bed_return_kg_s": bed_return, "fuel_out_kg_s": fuel_out, "phi": phi, "iteration": 1, "consistency": False}
    before = {"state": state_bits(state), "frozen": pickle.dumps(frozen), "release": pickle.dumps(release), "reaction": np.array(reaction).tobytes()}
    keep_state, keep_frozen = copy.deepcopy(state), copy.deepcopy(frozen)
    budget.take("precalc", 1); inner_original = inert_balance.evaluate_residual
    inert_balance.evaluate_residual = counted(budget, "precalc_internal_residual", None)
    t0 = time.monotonic(); signal.alarm(600)
    try:
        result = precalculate(str(CASE), "1", state, reaction_solid_kg_s=reaction, previous_drain_kg_s=drain, previous_fuel_return_kg_s=fuel_return,
                              previous_release=release, adiabatic=False, iteration=1, consistency=False, solver=config,
                              redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out, previous_fine_share=fine,
                              fly_ash_fraction=phi, bed_exchange_factor=1.0, wall_kw_bed_ratio=1.0, r8_rate_scale=1.0)
    finally:
        inert_balance.evaluate_residual = inner_original; signal.alarm(max(1, int(ALARM["c1"] - (time.monotonic() - budget.t0))))
    precalc_s = time.monotonic() - t0; f1 = result.frozen
    mutation = {"result_state_is_input": result.state is state, "release_is_input": result.solid_context.released is release,
                "state_changed": [k for k, v in state_bits(state).items() if v != before["state"][k]],
                "input_frozen_changed": pickle.dumps(frozen) != before["frozen"], "release_changed": pickle.dumps(release) != before["release"],
                "reaction_changed": np.array(reaction).tobytes() != before["reaction"],
                "deepcopy_state_equal": state_bits(keep_state) == state_bits(state), "deepcopy_frozen_equal": pickle.dumps(keep_frozen) == pickle.dumps(frozen)}
    field_rows = {f.name: compare(getattr(frozen, f.name), getattr(f1, f.name)) for f in fields(frozen)}
    summarize, t47 = t47_digest()
    same_caliber = {"FrozenQuantities": [summarize(f1)["sha256"], t47["FrozenQuantities"]["sha256"], summarize(f1).get("field_count"), t47["FrozenQuantities"].get("field_count")],
                    "bottom_residual_kg_s": [summarize(float(result.bottom_residual_kg_s))["sha256"], t47["bottom_residual_kg_s"]["sha256"]],
                    "reported.ash_balance": [summarize(result.reported.get("ash_balance"))["sha256"] if _canon_ok(summarize, result.reported.get("ash_balance")) else "UNCANONICAL", t47["reported.ash_balance"]["sha256"]]}
    names1 = [s.name for s in unknown_slots(f1)]; ia, ib, added, exited = align(names0, names1)
    x1 = pack_state(result.state, f1)
    mapping = {"n_old": len(names0), "n_new": len(names1), "added": added, "exited": exited,
               "common_bitwise": x1[ib].tobytes() == x[ia].tobytes(), "added_values": {n: float(x1[names1.index(n)]) for n in added},
               "exited_values": {n: float(x[names0.index(n)]) for n in exited}, "m_tot_old": float(frozen.geometric_mass_kg.sum()), "m_tot_new": float(f1.geometric_mass_kg.sum())}
    r1 = res(x1, f1); w0, w1 = weights(names0, refs), weights(names1, refs)
    diff = (r1.values[ib] - r0.values[ia]) * w1[ib]; common = [names1[i] for i in ib]
    blocks1 = _blocks(f1, *refs); m0, m1 = _monitor(state, frozen, r0), _monitor(result.state, f1, r1)
    residuals = {"old_full": norms(r0.values * w0, names0), "new_full": norms(r1.values * w1, names1), "common_diff": norms(diff, common),
                 "common_diff_sub": norms(diff, common, sub), "added_new": norms(r1.values[[names1.index(n) for n in added]] * w1[[names1.index(n) for n in added]], added) if added else {},
                 "exited_old": norms(r0.values[[names0.index(n) for n in exited]] * w0[[names0.index(n) for n in exited]], exited) if exited else {},
                 "ratios_new": block_ratios(r1.values, blocks1), "inner_met_new": inner_met(r1.values, blocks1, config.residual_tolerance),
                 "bottom_relative_old_run": run["diagnostics"]["bottom_relative"], "bottom_relative_new": abs(float(result.bottom_residual_kg_s)) / refs[1],
                 "ash_relative_new": _ash_relative(result.state, f1, r1),
                 "gaps": {k: [float(np.linalg.norm(np.atleast_1d(getattr(r, k)))) for r in (r0, r1)] for k in ("gas_gap_mol_s", "char_gap_kg_s", "ash_gap_kg_s", "energy_gap_w")},
                 "monitor_delta": {k: float(np.max(np.abs(np.asarray(getattr(m1, k)) - np.asarray(getattr(m0, k))))) for k in ("temperature_k", "solid_flow_kg_s", "inventory_kg", "gas_flow_mol_s")},
                 "ash_balance": result.reported.get("ash_balance")}
    pickle.dump(f1, (folder / "frozen_new.pkl").open("wb"), protocol=pickle.HIGHEST_PROTOCOL)
    np.savez(folder / "residuals.npz", r0=r0.values, r1=r1.values, x0=x, x1=x1, names0=np.array(names0), names1=np.array(names1),
             m_inert_bed_kg=r0.m_inert_bed_kg, char_consumption_bed_kg_s=r0.char_consumption_bed_kg_s, reaction=np.asarray(reaction, float))
    report.update(checks=checks, feedback=feedback, precalc_s=precalc_s, mutation=mutation, fields=field_rows, same_caliber=same_caliber,
                  mapping=mapping, residuals=residuals, counts=dict(budget.data))
    dump(folder / "c1.json", report); budget.save(precalc_s=precalc_s); signal.alarm(0)
    print(json.dumps({"precalc_s": precalc_s, "counts": budget.data, "mapping": {k: mapping[k] for k in ("n_old", "n_new", "common_bitwise")},
                      "changed_fields": [k for k, v in field_rows.items() if not v["bitwise"]]}, ensure_ascii=False, default=_plain))
    return 0

def _canon_ok(summarize, value):
    try: summarize(value); return True
    except ValueError: return False

# ---------------------------------------------------------------- C2
def c2():
    folder, budget = start("c2"); report = {"inputs": verify(C1_IN + [".scratch/t50/a/r4_step.npz", ".scratch/t50/a/r4_names.pkl"])}
    from hamel.cases.assemble import assemble_case
    from hamel.properties.data import GAS_SPECIES
    from hamel.solver.driver import _blocks, _references, _scales
    from hamel.solver.gates import inner_met
    from hamel.solver.newton import _at, _grouped_jacobian, build_rule, build_transform
    from hamel.solver.vector import jacobian_layout, unknown_slots, unpack_state
    x = np.load(T31 / "state.npz")["x"]; frozen = pickle.loads((T31 / "frozen.pkl").read_bytes())
    assembled = assemble_case(str(CASE), "1"); config = assembled.solver; refs = tuple(float(v) for v in _references(assembled.physical))
    slots = unknown_slots(frozen); names = [s.name for s in slots]; m_tot = float(frozen.geometric_mass_kg.sum())
    transform = build_transform(slots, x, refs[0]); layout = jacobian_layout(slots, frozen)
    rule = build_rule(slots, frozen, transform, tau=float(config.stock_roundoff_relative) * m_tot, tau_n=float(config.stock_roundoff_relative) * refs[0])
    scales = transform.scaled(_scales(frozen, refs[0], m_tot)); y = np.asarray(transform.from_x(x), float)
    res = counted(budget); evaluate = lambda values: res(values, frozen).values
    base, status, reason = _at(y, evaluate, rule.trial, transform)
    if status != "ok": raise SystemExit(f"基点不可评价：{status} {reason}")
    zero_step = inner_met(base, _blocks(frozen, *refs), config.residual_tolerance)
    budget.take("jacobian", 1); before = budget.data["residual"]; t0 = time.perf_counter()
    J, stats = _grouped_jacobian(y, base, evaluate, scales, rule.trial, layout, transform=transform)
    jac_s, jac_calls = time.perf_counter() - t0, budget.data["residual"] - before
    nodes, within, separate = layout; groups = {}
    for column in range(len(names)):
        if not separate[column]: groups.setdefault((int(nodes[column]) % 3, int(within[column])), []).append(column)
    category = [_category(n) for n in names]
    group_rows = [{"key": list(k), "size": len(cols), "categories": sorted({category[c] for c in cols})} for k, cols in groups.items()]
    exclusive = {}
    for row in group_rows:
        if len(row["categories"]) == 1: exclusive[row["categories"][0]] = exclusive.get(row["categories"][0], 0) + 1
    struct = _structure(J, names, category)
    state = unpack_state(x, frozen); idx = {s: i for i, s in enumerate(GAS_SPECIES)}
    gas = {sp: {"primary_in": float(frozen.primary_feed_mol_s[idx[sp]]), "secondary_in": float(frozen.secondary_feed_mol_s[idx[sp]]),
                "pyro_bed": float(frozen.pyro_bed_mol_s[:, idx[sp]].sum()), "pyro_free": float(frozen.pyro_freeboard_mol_s[:, idx[sp]].sum()),
                "top_out": float(state.freeboard_gas_mol_s[0, idx[sp]]), "bed_zero_slots": int(np.sum(state.bed_gas_mol_s[:, :, idx[sp]] == 0.0)),
                "free_zero_slots": int(np.sum(state.freeboard_gas_mol_s[:, idx[sp]] == 0.0))} for sp in NONREACTIVE}
    residual_npz = np.load(OUT / "c1/residuals.npz") if (OUT / "c1/residuals.npz").exists() else None
    ash = {"geometric_kg": frozen.geometric_mass_kg, "bed_char_kg": state.bed_char_kg.sum(axis=1), "fuel_bed_kg": frozen.fuel_bed_kg.sum(axis=1),
           "inert_kg": frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1),
           "inert_from_c1_assembly": None if residual_npz is None else residual_npz["m_inert_bed_kg"],
           "free_ash_kg": state.freeboard_ash_free_kg.sum(axis=0), "hover_ash_kg": state.freeboard_ash_hover_kg.sum(axis=0),
           "top_ash_kg_s": float(np.sum(frozen.a_free_per_s[0] * state.freeboard_ash_free_kg[0])), "target_kg_s": float(frozen.ash_target_kg_s),
           "drain_ash_kg_s": float(frozen.drain_ash_kg_s), "fine_share": float(frozen.bed_ash_fine_share), "phi": float(frozen.fly_ash_fraction),
           "ash_gen_bed_kg_s": float(frozen.ash_gen_bed_kg_s.sum()), "ash_gen_free_kg_s": float(frozen.ash_gen_free_kg_s.sum()), "ash_gen_hover_kg_s": float(frozen.ash_gen_hover_kg_s.sum()),
           "ejection_bed_ash_kg_s": float(frozen.k_auf_per_s[0] * (frozen.geometric_mass_kg[0] - state.bed_char_kg[0].sum() - frozen.fuel_bed_kg[0].sum()))}
    step = np.load(T50 / "r4_step.npz"); s16 = pickle.loads((T50 / "r4_names.pkl").read_bytes())["names"]
    s16_struct = _structure(step["J1"], s16, [_category(n) for n in s16])
    np.savez(folder / "jacobian.npz", J=J, y=y, base=base, scales=scales, names=np.array(names))
    report.update(zero_step_exit=zero_step, stats=stats, jacobian_s=jac_s, jacobian_calls=jac_calls, groups=len(groups), group_rows=group_rows,
                  exclusive_groups=exclusive, structure=struct, s16_structure=s16_struct, gas=gas, ash=ash, counts=dict(budget.data),
                  categories={c: category.count(c) for c in sorted(set(category))}, ar_values=[float(x[i]) for i, n in enumerate(names) if n.endswith(".Ar")])
    dump(folder / "c2.json", report); budget.save(jacobian_s=jac_s); signal.alarm(0)
    print(json.dumps({"zero_step": zero_step, "stats": stats, "calls": jac_calls, "jacobian_s": jac_s, "exclusive": exclusive}, ensure_ascii=False, default=_plain))
    return 0

def _category(name):
    zone, rest = name.split("[", 1)[0], name.split("].", 1)[1]
    k = kind(name)
    if k == "gas_outflow":
        species = rest.rsplit(".", 1)[1]
        label = species if species in NONREACTIVE else "reactive"
        return f"{zone}.gas.{rest.split('.')[1]}.{label}" if zone == "bed" else f"{zone}.gas.{label}"
    return f"{zone}.T" if k == "temperature" else f"{zone}.{rest.rsplit('.k', 1)[0]}"

def _structure(J, names, category):
    """按类统计非零：列类对行块的非零数、跨块非零与零列。结构判断另依残差代码。"""
    nz = np.asarray(J) != 0.0; rows_block = np.array([block(n) for n in names]); out = {}
    for cat in sorted(set(category)):
        cols = [i for i, c in enumerate(category) if c == cat]; sub_nz = nz[:, cols]
        out[cat] = {"columns": len(cols), "zero_columns": int(np.sum(~sub_nz.any(axis=0))),
                    **{f"rows_{b}": int(sub_nz[rows_block == b].sum()) for b in ("gas", "energy", "solid")},
                    "rows_ash": int(sub_nz[[kind(n) == "ash" for n in names]].sum())}
    out["_total"] = {"nonzero": int(nz.sum()), "cross_block": int(sum(nz[np.ix_(rows_block == a, rows_block == b)].sum()
                                                                     for a in ("gas", "energy", "solid") for b in ("gas", "energy", "solid") if a != b))}
    return out

# ---------------------------------------------------------------- D
def d_stage(stage="d"):
    folder, budget = start(stage); report = {"inputs": verify(D_IN)}
    from hamel.solver.newton import Transform, _column_scale, _newton_step, _row_weights
    from hamel.solver.gates import ResidualBlocks
    from hamel.solver.vector import pack_state, unknown_slots
    frozen = {i: pickle.loads((T50 / f"frozen_0{i}.pkl").read_bytes()) for i in (7, 8)}
    state = {i: pickle.loads((T50 / f"state_0{i}.pkl").read_bytes()) for i in (7, 8)}
    r3, step = np.load(T50 / "round_3_end.npz"), np.load(T50 / "r4_step.npz")
    names3, names4 = [str(n) for n in r3["names"]], list(pickle.loads((T50 / "r4_names.pkl").read_bytes())["names"])
    bj, tj = load(T50 / "r4_blocks.json"), load(T50 / "r4_transform.json"); log = load(T50 / "precalc_log.json")
    refs = (bj["n_dot_ref"], bj["m_dot_ref"], bj["q_dot_ref"])
    order = {"precalc_7": {k: log[6][k] for k in ("i", "iteration", "consistency", "n_slots", "bottom")},
             "precalc_8": {k: log[7][k] for k in ("i", "iteration", "consistency", "n_slots", "bottom")},
             "names3_from_frozen07": [s.name for s in unknown_slots(frozen[7])] == names3, "names4_from_frozen08": [s.name for s in unknown_slots(frozen[8])] == names4}
    ia, ib, added, exited = align(names3, names4)
    tr = Transform(np.array(tj["log"], int), np.array(tj["power"], int), np.array(tj["order"], float), np.array(tj["power_scale"], float))
    x_entry, x0, y0 = step["x_entry"], step["x0"], step["y0"]
    entry = {"n3": len(names3), "n4": len(names4), "added": added, "exited": exited, "exited_x3": {n: float(r3["x"][names3.index(n)]) for n in exited},
             "added_x_entry": {n: float(x_entry[names4.index(n)]) for n in added}, "common_x_entry_eq_x3": x_entry[ib].tobytes() == r3["x"][ia].tobytes(),
             "x_entry_eq_pack_state08": pack_state(state[8], frozen[8]).tobytes() == x_entry.tobytes(),
             "y0_eq_from_x_entry": tr.from_x(x_entry).tobytes() == y0.tobytes(), "x0_eq_to_x_y0": tr.to_x(y0).tobytes() == x0.tobytes(),
             "x0_vs_x_entry": compare(x_entry, x0), "x0_neq_slots": int(np.sum(x0 != x_entry)),
             "x0_neq_by_class": {c: int(np.sum((x0 != x_entry)[m])) for c, m in _classes(len(names4), tr).items()}}
    w4 = weights(names4, refs); F3, F0 = r3["F"], step["F0"]
    diff = (F0[ib] - F3[ia]) * w4[ib]; common = [names4[i] for i in ib]; total_sq = float(diff @ diff)
    bn = norms(diff, common); jump = {"common": bn, "common_sub": norms(diff, common, sub), "total_sq": total_sq,
            "solid_share": None if total_sq == 0 else bn["solid"]["sq"] / total_sq,
            "added_sq": float(np.sum((F0[[names4.index(n) for n in added]] * w4[[names4.index(n) for n in added]]) ** 2)) if added else 0.0,
            "exited_sq": float(np.sum((F3[[names3.index(n) for n in exited]] * weights(exited, refs)) ** 2)) if exited else 0.0,
            "F3_full": norms(F3 * weights(names3, refs), names3), "F0_full": norms(F0 * w4, names4), "F0_full_sub": norms(F0 * w4, names4, sub)}
    top = jump["F0_full"]; worst = max(top.values(), key=lambda v: v["inf"])["argmax"]
    jump["max_row_chain"] = _chain(worst, names3, names4, F3, F0, frozen, state, r3["x"], x_entry)
    jump["block_max_chains"] = {b: _chain(v["argmax"], names3, names4, F3, F0, frozen, state, r3["x"], x_entry) for b, v in top.items()}
    entry["state08_eq_unpack_x3_under_frozen07"] = all(np.asarray(getattr(state[8], f.name)).tobytes() == np.asarray(getattr(_unpack(r3["x"], frozen[7]), f.name)).tobytes() for f in fields(state[8]))
    blocks = ResidualBlocks(np.array(bj["gas"]), np.array(bj["solid"]), np.array(bj["energy"]), *refs)
    J1, scales = step["J1"], step["scales"]
    budget.take("linear_solves"); delta = _newton_step(J1, F0, y0, scales, blocks)
    repro = {"bitwise": delta.tobytes() == step["delta1"].tobytes(), "t51": tol_ok(delta, step["delta1"]), "max_abs": float(np.max(np.abs(delta - step["delta1"])))}
    C, R = _column_scale(y0, scales), _row_weights(F0.size, blocks); A = J1 * C * R[:, None]
    labels = np.array([part(n) for n in names4]); members = {p: labels == p for p in ("gas", "energy", "ash", "other_solid")}
    coverage = {"each_row_once": bool(np.all(sum(m.astype(int) for m in members.values()) == 1)),
                "gas_eq_block": sorted(np.flatnonzero(members["gas"]).tolist()) == sorted(bj["gas"]),
                "energy_eq_block": sorted(np.flatnonzero(members["energy"]).tolist()) == sorted(bj["energy"]),
                "solid_eq_ash_plus_other": sorted(np.flatnonzero(members["ash"] | members["other_solid"]).tolist()) == sorted(bj["solid"])}
    pieces, linear = {}, {}
    for p, m in members.items():
        rhs = -np.where(m, F0, 0.0) * R; budget.take("linear_solves")
        z = np.linalg.solve(A, rhs); pieces[p] = C * z
        denom = float(np.linalg.norm(rhs)); linear[p] = {"rhs_norm": denom, "ratio": None if denom == 0 else float(np.linalg.norm(A @ z - rhs) / denom),
                                                         "zero_rhs_zero_solution": None if denom else bool(np.all(z == 0))}
    rhs = -F0 * R; linear["full"] = {"ratio": float(np.linalg.norm(A @ (delta / C) - rhs) / np.linalg.norm(rhs))}
    summed = sum(pieces.values()); err = np.abs(summed - delta); bound = 1e-14 + 1e-10 * np.abs(delta)
    cancel = np.sum([np.abs(v) for v in pieces.values()], axis=0) / np.maximum(np.abs(delta), 1e-300)
    recon = {"ok": bool(np.all(err <= bound)), "n_fail": int(np.sum(err > bound)), "max_abs": float(err.max()), "worst": names4[int(np.argmax(err / bound))],
             "max_err_over_bound": float(np.max(err / bound)),
             "strong_cancel": [{"slot": names4[i], "sum_abs_over_abs": float(cancel[i]), "delta": float(delta[i])} for i in np.argsort(-cancel)[:10]]}
    cls = _classes(len(names4), tr); observe = {}
    for label, mask in (("log_gas", cls["log"]), ("temperature", np.array([block(n) == "energy" for n in names4])), ("ash_inventory", np.array([kind(n) == "ash" for n in names4]))):
        i = int(np.flatnonzero(mask)[np.argmax(np.abs(delta[mask]))]); contrib = {p: float(v[i]) for p, v in pieces.items()}
        total_abs = sum(abs(v) for v in contrib.values())
        observe[label] = {"slot": names4[i], "delta_y": float(delta[i]), "tangent_x": float(_tangent(i, y0, delta, tr)), "x0": float(x0[i]),
                          "contrib_y": contrib, "contrib_tangent_x": {p: float(_tangent(i, y0, v, tr)) for p, v in pieces.items()},
                          "abs_share": {p: (None if total_abs == 0 else abs(v) / total_abs) for p, v in contrib.items()},
                          "minus_solid": contrib["gas"] + contrib["energy"]}
    obs = observe["log_gas"]; screen = {"solid_share_gt_half": jump["solid_share"] is not None and jump["solid_share"] > 0.5,
                                        "log_gas_halved_after_solid_removed": abs(obs["minus_solid"]) < 0.5 * abs(obs["delta_y"])}
    screen["passed"] = screen["solid_share_gt_half"] and screen["log_gas_halved_after_solid_removed"] and recon["ok"] and repro["t51"]
    report.update(order=order, entry=entry, jump=jump, repro=repro, coverage=coverage, linear=linear, reconstruction=recon, observe=observe,
                  screen=screen, physical=_physical(frozen[8], state[8]), counts=dict(budget.data))
    np.savez(folder / "pieces.npz", delta=delta, **pieces); dump(folder / "d.json", report); budget.save(); signal.alarm(0)
    print(json.dumps({"repro": repro, "coverage": coverage, "linear": {k: v["ratio"] for k, v in linear.items()}, "recon": {k: recon[k] for k in ("ok", "n_fail", "max_err_over_bound")},
                      "solid_share": jump["solid_share"], "screen": screen, "worst_row": worst}, ensure_ascii=False, default=_plain))
    return 0

def _unpack(x, frozen):
    from hamel.solver.vector import unpack_state
    return unpack_state(x, frozen)

def _classes(n, tr):
    log, power = np.zeros(n, bool), np.zeros(n, bool); log[tr.log] = True; power[tr.power] = True
    return {"log": log, "power": power, "identity": ~(log | power)}

def _tangent(i, y, d, tr):
    """dx = (∂x/∂y)·dy。对数：x·dy；幂：|s|^(1/n−1)/n·ds；其余恒等。"""
    if i in set(tr.log.tolist()): return np.exp(y[i]) * d[i]
    where = np.flatnonzero(tr.power == i)
    if where.size: n = float(tr.order[where[0]]); return abs(y[i]) ** (1.0 / n - 1.0) / n * d[i]
    return d[i]

BED_KEYS = ("k_auf_per_s", "m_dot_ab_kg_s", "geometric_mass_kg", "k_bd_per_s", "v_bubble_exchange_m3", "v_suspension_m3", "v_bubble_m3",
            "pyro_bed_mol_s", "char_gen_bed_kg_s", "ash_gen_bed_kg_s", "fuel_bed_kg", "fuel_up_bed_kg_s", "fuel_down_bed_kg_s", "fuel_exit_bed_kg_s", "u_r_bed_m_s")
FREE_KEYS = ("a_free_per_s", "b_free_per_s", "c_up_per_s", "c_down_per_s", "theta_up", "theta_down", "drift_free_per_s", "drift_hover_per_s",
             "migration_mu_per_s", "ash_gen_free_kg_s", "ash_gen_hover_kg_s", "char_gen_free_kg_s", "hover", "free_absent", "fuel_up_free_kg_s",
             "fuel_down_free_kg_s", "pyro_freeboard_mol_s")

def _chain(name, names3, names4, F3, F0, frozen, state, x3, x4):
    """同一状态（第三轮末解，即 state_08）分别配第 7、8 次冻结量时，该行所在格的系数。不拼接两套冻结量。"""
    head = name.split("].", 1)[0]; zone = head.split("[")[0]; cell = int(head.split("b=")[1].split(",")[0])
    klass = int(name.rsplit(".k", 1)[1]) - 1 if ".k" in name else None
    out = {"slot": name, "F3": float(F3[names3.index(name)]) if name in names3 else None, "F0": float(F0[names4.index(name)]),
           "x3": float(x3[names3.index(name)]) if name in names3 else None, "x_entry": float(x4[names4.index(name)]), "terms": {}}
    s = state[8]
    for i in (7, 8):
        f, row = frozen[i], {}
        for k in (BED_KEYS if zone == "bed" else FREE_KEYS):
            value = np.asarray(getattr(f, k))[cell]
            row[k] = _plain(value[klass] if klass is not None and value.ndim == 1 and value.size == f.n_class else value.sum() if value.ndim else value)
        inert = f.geometric_mass_kg - s.bed_char_kg.sum(axis=1) - f.fuel_bed_kg.sum(axis=1)
        row.update(bed_inert_top_kg=float(inert[0]), k_auf_top_bed=float(f.k_auf_per_s[0]), fine_share=float(f.bed_ash_fine_share),
                   coarse_ejection_to_free_bottom_kg_s=float(f.k_auf_per_s[0] * (1.0 - f.bed_ash_fine_share) * inert[0]),
                   bed_inert_cell_kg=float(inert[cell]) if zone == "bed" else None, m_tot=float(f.geometric_mass_kg.sum()), ash_target=float(f.ash_target_kg_s))
        out["terms"][f"precalc_{i}"] = row
    return out

def _physical(frozen, state):
    """T48 问题的已有证据：进料与一次风位置、热解释放与 O₂、二次风前后。只做算术，不评残差。"""
    from hamel.properties.data import GAS_SPECIES
    o2, idx = GAS_SPECIES.index("O2"), {s: i for i, s in enumerate(GAS_SPECIES)}
    pyro = frozen.pyro_bed_mol_s.sum(axis=1)
    return {"n_bed": frozen.n_bed, "n_freeboard": frozen.n_freeboard, "fuel_feed_balance_index": frozen.fuel_feed_index(),
            "primary_balance_index": frozen.n_bed - 1, "secondary_balance_index": int(frozen.secondary_balance_index),
            "bed_O2_out_mol_s": state.bed_gas_mol_s[:, :, o2].sum(axis=1), "bed_pyro_mol_s": pyro,
            "bed_pyro_share": pyro / max(pyro.sum(), 1e-300), "bed_T_K": state.bed_temperature_k, "free_T_K": state.freeboard_temperature_k,
            "free_O2_out_mol_s": state.freeboard_gas_mol_s[:, o2], "free_pyro_mol_s": frozen.pyro_freeboard_mol_s.sum(axis=1),
            "primary_O2_mol_s": float(frozen.primary_feed_mol_s[o2]), "secondary_O2_mol_s": float(frozen.secondary_feed_mol_s[o2]),
            "bed_H2O_out_mol_s": state.bed_gas_mol_s[:, :, idx["H2O"]].sum(axis=1), "m_dot_ab_kg_s": frozen.m_dot_ab_kg_s,
            "fuel_down_free_bottom_kg_s": float(frozen.fuel_down_free_kg_s[-1].sum())}

def d_review():
    """复审补充：Aᵀv = e_i 的逐行贡献；水流与合并摩尔源构成。只用快照，不评残差、不建阵。"""
    folder, budget = start("d_review"); report = {"inputs": verify(D_IN)}
    from hamel.properties.data import GAS_SPECIES
    from hamel.solver.gates import ResidualBlocks
    from hamel.solver.newton import _column_scale, _row_weights
    step, bj = np.load(T50 / "r4_step.npz"), load(T50 / "r4_blocks.json")
    names4 = list(pickle.loads((T50 / "r4_names.pkl").read_bytes())["names"])
    refs = (bj["n_dot_ref"], bj["m_dot_ref"], bj["q_dot_ref"])
    blocks = ResidualBlocks(np.array(bj["gas"]), np.array(bj["solid"]), np.array(bj["energy"]), *refs)
    F0, y0, delta = step["F0"], step["y0"], step["delta1"]
    C, R = _column_scale(y0, step["scales"]), _row_weights(F0.size, blocks); A = step["J1"] * C * R[:, None]
    slot = load(OUT / "d_rev/d.json")["observe"]["log_gas"]["slot"]; i = names4.index(slot); e = np.zeros(F0.size); e[i] = 1.0
    budget.data.setdefault("review_linear_solves", 0); budget.take("review_linear_solves"); v = np.linalg.solve(A.T, e)
    contrib = C[i] * v * (-R * F0); labels = np.array([part(n) for n in names4])
    energy = labels == "energy"
    frozen, state = pickle.loads((T50 / "frozen_08.pkl").read_bytes()), pickle.loads((T50 / "state_08.pkl").read_bytes())
    bottom = names4.index(next(n for n in names4 if block(n) == "energy" and n.startswith(f"bed[b={frozen.n_bed - 1},")))
    order = np.argsort(-np.abs(contrib))
    report["adjoint"] = {"slot": slot, "delta_y": float(delta[i]), "sum": float(contrib.sum()), "transpose_residual": float(np.linalg.norm(A.T @ v - e)),
                         "by_part": {p: float(contrib[labels == p].sum()) for p in ("gas", "energy", "ash", "other_solid")},
                         "bed_bottom_energy_row": {"slot": names4[bottom], "contrib": float(contrib[bottom]), "F0_w": float(F0[bottom])},
                         "other_energy_rows": float(contrib[energy].sum() - contrib[bottom]),
                         "top_rows": [{"slot": names4[j], "contrib": float(contrib[j])} for j in order[:12]]}
    sp = {s: k for k, s in enumerate(GAS_SPECIES)}; h2o = sp["H2O"]; pre = int(frozen.secondary_balance_index) + 1
    report["water"] = {"bed_top_two_phase_mol_s": float(state.bed_gas_mol_s[0, :, h2o].sum()),
                       "free_before_secondary": {"balance_index": pre, "mol_s": float(state.freeboard_gas_mol_s[pre, h2o])},
                       "free_secondary_cell_mol_s": float(state.freeboard_gas_mol_s[pre - 1, h2o]), "free_top_mol_s": float(state.freeboard_gas_mol_s[0, h2o])}
    pyro = frozen.pyro_bed_mol_s; cells = {"fuel_feed": frozen.fuel_feed_index(), "primary": frozen.n_bed - 1}
    report["merged_source"] = {"bed_total_mol_s": float(pyro.sum()), "free_total_mol_s": float(frozen.pyro_freeboard_mol_s.sum()),
                               "cells": {k: {"balance_index": c, "total_mol_s": float(pyro[c].sum()), "share_of_bed": float(pyro[c].sum() / pyro.sum()),
                                             "by_species_mol_s": {s: float(pyro[c, k]) for s, k in sp.items() if pyro[c, k] != 0.0}} for k, c in cells.items()},
                               "missing": ["H2O 列含干燥水与热解水，S16 快照无 release 对象，无法拆分", "挥发分质量口径的释放份额"]}
    report["counts"] = dict(budget.data); dump(folder / "d_review.json", report); budget.save(); signal.alarm(0)
    print(json.dumps({k: report[k] for k in ("adjoint", "water")}, ensure_ascii=False, indent=1, default=_plain))
    return 0

# ---------------------------------------------------------------- finalize
def finalize():
    c1r, c2r = (load(OUT / s / f"{s}.json") for s in ("c1", "c2"))
    dr = load(OUT / "d_rev/d.json") if (OUT / "d_rev/d.json").exists() else load(OUT / "d/d.json")
    budget = load(OUT / "budget.json")
    rows = list(csv.DictReader((HERE / "refresh.csv").open(encoding="utf-8")))
    measured = ("bitwise", "max_abs", "at", "max_rel_nonzero_ref", "zero_to_nonzero", "nonzero_to_zero", "t51_tol", "changed")
    for row in rows:
        got = c1r["fields"].get(row["field"]) if row["group"] == "FrozenQuantities" else None
        for key in measured: row[f"c1_{key}"] = "" if got is None or key not in got else json.dumps(got[key], ensure_ascii=False)
    with (HERE / "refresh.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), lineterminator="\n"); writer.writeheader(); writer.writerows(rows)
    with (HERE / "matrix_cost.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n"); writer.writerow(["source", "category", "columns", "zero_columns", "rows_gas", "rows_energy", "rows_solid", "rows_ash", "exclusive_groups"])
        for source, struct in (("8+8 C2", c2r["structure"]), ("S16 J1", c2r["s16_structure"])):
            for cat, v in struct.items():
                if cat != "_total": writer.writerow([source, cat, v["columns"], v["zero_columns"], v["rows_gas"], v["rows_energy"], v["rows_solid"], v["rows_ash"],
                                                     c2r["exclusive_groups"].get(cat, 0) if source == "8+8 C2" else ""])
    ash, gas = c2r["ash"], c2r["gas"]
    with (HERE / "materials.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n"); writer.writerow(["object", "quantity", "value", "unit"])
        for key, value in ash.items(): writer.writerow(["ash", key, json.dumps(value), "kg 或 kg/s"])
        for species, items in gas.items():
            for key, value in items.items(): writer.writerow([species, key, value, "mol/s 或 个"])
    outputs = sorted(str(p.relative_to(ROOT)) for p in OUT.rglob("*") if p.is_file() and "crops" not in p.parts and p.name != "review_a_gemini.md")
    manifest = {"inputs": {row["path"]: row["actual"] for s in (c1r, c2r, dr) for row in s["inputs"]},
                "outputs": {p: sha(ROOT / p) for p in outputs},
                "reports": {p.name: sha(p) for p in sorted(HERE.iterdir()) if p.is_file() and p.name not in ("manifest.json", "ledger.json")}}
    dump(HERE / "manifest.json", manifest)
    lines = sum(p.read_text().count("\n") for p in HERE.glob("*.py"))
    dump(HERE / "ledger.json", {"head": _head(), "env": {"python": sys.version, "numpy": np.__version__, "platform": platform.platform()},
                                "budget": budget, "limits": {"residual": LIMIT_RES, "precalc": 1, "jacobian": 1, "wall_s": WALL_S},
                                "python_lines": lines, "selfcheck": load(OUT / "selfcheck/selfcheck.json"),
                                "c1": {k: c1r[k] for k in ("checks", "feedback", "precalc_s", "mutation", "same_caliber", "mapping", "residuals")},
                                "c2": {k: c2r[k] for k in ("zero_step_exit", "stats", "jacobian_s", "jacobian_calls", "groups", "exclusive_groups", "categories", "gas", "ash")},
                                "d": {k: dr[k] for k in ("order", "entry", "jump", "repro", "coverage", "linear", "reconstruction", "observe", "screen", "physical")},
                                "d_review": load(OUT / "d_review/d_review.json") if (OUT / "d_review/d_review.json").exists() else None})
    print(json.dumps({"python_lines": lines, "budget": budget}, ensure_ascii=False))
    return 0

if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    table = {"selfcheck": selfcheck, "c1": c1, "c2": c2, "d": d_stage, "d_rev": lambda: d_stage("d_rev"), "d_review": d_review, "finalize": finalize}
    if command not in table: raise SystemExit(f"用法：diag.py {{{'|'.join(table)}}}")
    raise SystemExit(table[command]())
