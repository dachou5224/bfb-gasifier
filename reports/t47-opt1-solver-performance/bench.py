"""T47（OPT-1）基准与逐位门：只测快照上的残差、雅可比/线性步与单轮预计算。"""
from __future__ import annotations
import contextlib, hashlib, io, json, math, os, pickle, platform, signal, struct, subprocess, sys, time
from dataclasses import fields, is_dataclass, replace
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.assemble import assemble_case
from hamel.solver.driver import _blocks, _case_field, _references, _scales, solid_feedback
from hamel.solver.newton import _at, _grouped_jacobian, _jacobian, _newton_step, build_rule, build_transform
from hamel.solver.precalc import precalculate
from hamel.solver.residual import evaluate_residual
from hamel.solver.sensitivity import redirect_feedback
from hamel.solver.vector import jacobian_layout, unknown_slots, unpack_state
HERE, TMP = Path(__file__).resolve().parent, ROOT / ".scratch/t47"
CASE, T41 = ROOT / "data/cases/vtt_pressurized.json", ROOT / "reports/t41-freeboard-enthalpy-and-profile-audit/ledger.json"
SNAP = {"A": ROOT / ".scratch/t31", "C": ROOT / ".scratch/t40-hotstart"}
RELEASE = {"A": ROOT / ".scratch/t35/1x/release.pkl", "C": ROOT / ".scratch/t40-hotstart/release.pkl"}
RELEASE_SHA = {"A": "86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c",
               "C": "731bf4bd0c8fd0a53afe1ba92ba33a3c326cc2a8088fac04b3fd8fc3cd57e792"}
EXPECTED_N = {"A": 518, "C": 496}
REPORTED_KEYS = ("reference_return_share", "reference_elutriation_share", "trajectory", "hover_drift", "ash_balance")
TIMEOUT_S = 600.0
def _sha(path):
    path = Path(path); return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "MISSING"
def verify_inputs():
    rows, bad = [], []
    if not T41.exists():
        return [{"path": str(T41.relative_to(ROOT)), "expected": "file", "actual": "MISSING", "status": "MISSING"}], ["T41 ledger MISSING"]
    doc = json.loads(T41.read_text(encoding="utf-8"))
    items = [("data/cases/vtt_pressurized.json", CASE, doc["identity"]["case_sha256"])]
    for key in ("A", "C"):
        expected = doc["snapshots"][key]["verification"]["expected"]
        for name in ("state.npz", "frozen.pkl", "run.json"):
            items.append((f"{SNAP[key].relative_to(ROOT)}/{name}", SNAP[key] / name, expected[name]))
        items.append((str(RELEASE[key].relative_to(ROOT)), RELEASE[key], RELEASE_SHA[key]))
    for rel, path, expected in items:
        actual = _sha(path); status = "OK" if actual != "MISSING" and actual == expected else ("MISSING" if actual == "MISSING" else "HASH_MISMATCH")
        rows.append({"path": rel, "expected": expected, "actual": actual, "status": status})
        if status != "OK": bad.append(f"{rel}: {status} (expected {expected}, got {actual})")
    return rows, bad
def git_head():
    try: return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception as exc: return f"UNAVAILABLE: {exc}"
def source_digest():
    digest, lines = hashlib.sha256(), 0
    for path in sorted((ROOT / "hamel").rglob("*.py")):
        if "__pycache__" in path.parts: continue
        data = path.read_bytes(); digest.update(str(path.relative_to(ROOT)).encode() + b"\0" + data); lines += data.count(b"\n")
    return digest.hexdigest(), lines
def environment():
    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer): np.__config__.show()
    import scipy
    keys = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLAS")
    return {"python": sys.version, "executable": sys.executable, "platform": platform.platform(), "machine": platform.machine(),
            "processor": platform.processor(), "node": platform.node(), "cpu_count": os.cpu_count(), "numpy": np.__version__,
            "scipy": scipy.__version__, "blas_config": buffer.getvalue().strip(), "thread_env": {k: os.environ.get(k) for k in keys}}
def _canon(value, out):
    if value is None: out.append(b"N")
    elif isinstance(value, np.generic):
        arr = np.asarray(value)
        if arr.dtype.kind in "fc" and not np.isfinite(arr).all(): raise ValueError("non-finite numpy scalar")
        out.append(b"G" + arr.dtype.str.encode() + b":" + arr.tobytes())
    elif isinstance(value, np.ndarray):
        if value.dtype.kind in "fc" and not np.isfinite(value).all(): raise ValueError("non-finite array")
        if value.dtype.kind not in "biuf": raise ValueError(f"unsupported array dtype {value.dtype}")
        raw = np.ascontiguousarray(value).tobytes(order="C")
        out.append(b"A" + value.dtype.str.encode() + b":" + repr(tuple(value.shape)).encode() + b":" + str(len(raw)).encode() + b":" + raw)
    elif isinstance(value, bool): out.append(b"B1" if value else b"B0")
    elif isinstance(value, int): out.append(b"I" + str(value).encode() + b";")
    elif isinstance(value, float):
        if not math.isfinite(value): raise ValueError("non-finite float")
        out.append(b"D" + struct.pack(">d", value))
    elif isinstance(value, str): raw = value.encode(); out.append(b"S" + str(len(raw)).encode() + b":" + raw)
    elif is_dataclass(value) and not isinstance(value, type):
        out.append(b"O" + f"{type(value).__module__}.{type(value).__qualname__}".encode() + b"{")
        for field in fields(value): out.append(field.name.encode() + b"="); _canon(getattr(value, field.name), out)
        out.append(b"}")
    elif isinstance(value, dict):
        out.append(b"M" + str(len(value)).encode() + b"{")
        for key in sorted(value, key=lambda item: (type(item).__name__, repr(item))):
            _canon(key, out); out.append(b":"); _canon(value[key], out)
        out.append(b"}")
    elif isinstance(value, (list, tuple)):
        out.append(b"L" if isinstance(value, list) else b"T"); out.append(str(len(value)).encode() + b"[")
        for item in value: _canon(item, out)
        out.append(b"]")
    else: raise ValueError(f"unsupported type {type(value).__name__}")
def canonical(value):
    chunks = []; _canon(value, chunks); return b"".join(chunks)
def summarize(value):
    raw = canonical(value)
    info = {"type": type(value).__name__, "sha256": hashlib.sha256(raw).hexdigest(), "canonical_bytes": len(raw)}
    if isinstance(value, np.ndarray): info.update(dtype=str(value.dtype), shape=list(value.shape))
    elif is_dataclass(value) and not isinstance(value, type):
        info.update(class_name=f"{type(value).__module__}.{type(value).__qualname__}", field_count=len(fields(value)))
    return info
def first_diff(left, right, path="$"):
    if type(left) is not type(right):
        return {"path": path, "reason": "type", "left": type(left).__name__, "right": type(right).__name__}
    if left is None: return None
    if isinstance(left, np.generic): left, right, scalar = np.asarray(left), np.asarray(right), True
    else: scalar = False
    if isinstance(left, np.ndarray):
        if left.dtype != right.dtype: return {"path": path, "reason": "dtype", "left": str(left.dtype), "right": str(right.dtype)}
        if left.shape != right.shape: return {"path": path, "reason": "shape", "left": list(left.shape), "right": list(right.shape)}
        if left.dtype.kind in "fc" and not (np.isfinite(left).all() and np.isfinite(right).all()): raise ValueError("non-finite array")
        a, b = np.ascontiguousarray(left).tobytes(order="C"), np.ascontiguousarray(right).tobytes(order="C")
        if a == b: return None
        byte = next(i for i, (x, y) in enumerate(zip(a, b)) if x != y); flat = byte // max(left.dtype.itemsize, 1)
        lf, rf = left.reshape(-1, order="C"), right.reshape(-1, order="C")
        lb = lf.tobytes().hex() if scalar else (lf[flat].tobytes().hex() if flat < lf.size else "")
        rb = rf.tobytes().hex() if scalar else (rf[flat].tobytes().hex() if flat < rf.size else "")
        return {"path": path, "reason": "bytes", "index": int(flat), "byte": int(byte), "left_bits": lb, "right_bits": rb}
    if isinstance(left, bool): return None if left is right else {"path": path, "reason": "bool", "left": left, "right": right}
    if isinstance(left, int): return None if left == right else {"path": path, "reason": "int", "left": left, "right": right}
    if isinstance(left, float):
        a, b = struct.pack(">d", left), struct.pack(">d", right)
        return None if a == b else {"path": path, "reason": "float_bits", "left": a.hex(), "right": b.hex()}
    if isinstance(left, str): return None if left == right else {"path": path, "reason": "str", "left": left, "right": right}
    if is_dataclass(left) and not isinstance(left, type):
        lf, rf = [f.name for f in fields(left)], [f.name for f in fields(right)]
        if lf != rf: return {"path": path, "reason": "field_set", "left": lf, "right": rf}
        for name in lf:
            diff = first_diff(getattr(left, name), getattr(right, name), f"{path}.{name}")
            if diff is not None: return diff
        return None
    if isinstance(left, dict):
        lk, rk = set(left), set(right)
        if lk != rk: return {"path": path, "reason": "key_set", "missing": sorted(lk - rk, key=repr), "extra": sorted(rk - lk, key=repr)}
        for key in sorted(lk, key=lambda item: (type(item).__name__, repr(item))):
            diff = first_diff(left[key], right[key], f"{path}[{key!r}]")
            if diff is not None: return diff
        return None
    if isinstance(left, (list, tuple)):
        if len(left) != len(right): return {"path": path, "reason": "length", "left": len(left), "right": len(right)}
        for index, (a, b) in enumerate(zip(left, right)):
            diff = first_diff(a, b, f"{path}[{index}]")
            if diff is not None: return diff
        return None
    raise ValueError(f"unsupported type {type(left).__name__}")
def timing_summary(samples):
    arr = np.asarray(samples, dtype=float)
    return {"n": int(arr.size), "samples_s": [float(x) for x in samples], "mean_s": float(np.mean(arr)),
            "median_s": float(np.median(arr)), "min_s": float(np.min(arr)), "max_s": float(np.max(arr))}
def flatten_residual(ref): return {"plain": ref["plain"], "ledger": ref["ledger"], "common": ref["common"]}
def flatten_jacobian(ref): return {"base_residual": ref["base"], "grouped_matrix": ref["matrix"], "stats": ref["stats"], "linear_step": ref["linear_step"]}
def flatten_precalc(ref):
    out = {"FrozenQuantities": ref["frozen"], "bottom_residual_kg_s": ref["bottom_residual_kg_s"]}
    for key in REPORTED_KEYS: out[f"reported.{key}"] = ref["reported"][key]
    return out
def collect_state(key, config, refs):
    x = np.load(SNAP[key] / "state.npz")["x"]
    frozen = pickle.loads((SNAP[key] / "frozen.pkl").read_bytes())
    release = pickle.loads(RELEASE[key].read_bytes())
    if len(x) != EXPECTED_N[key] or len(unknown_slots(frozen)) != EXPECTED_N[key]:
        raise RuntimeError(f"{key} 未知量数不是 {EXPECTED_N[key]}（x={len(x)}, slots={len(unknown_slots(frozen))}）")
    for _ in range(3): evaluate_residual(x, frozen)
    samples = []
    for _ in range(20):
        start = time.perf_counter_ns(); plain = evaluate_residual(x, frozen); samples.append((time.perf_counter_ns() - start) * 1e-9)
    ledgered = evaluate_residual(x, frozen, ledger=True)
    common_plain, common_ledger = replace(plain, ledger=None), replace(ledgered, ledger=None)
    common_ok = plain.ledger is None and isinstance(ledgered.ledger, list) and first_diff(common_plain, common_ledger) is None
    slots = unknown_slots(frozen); blocks = _blocks(frozen, *refs); m_tot = float(frozen.geometric_mass_kg.sum())
    transform = build_transform(slots, x, refs[0])
    rule = build_rule(slots, frozen, transform, tau=float(config.stock_roundoff_relative) * m_tot, tau_n=float(config.stock_roundoff_relative) * refs[0])
    scales = transform.scaled(_scales(frozen, refs[0], m_tot)); layout = jacobian_layout(slots, frozen)
    y = np.asarray(transform.from_x(x), dtype=float); base_calls = [0]
    def base_evaluate(values): base_calls[0] += 1; return evaluate_residual(values, frozen).values
    base_residual, status, reason = _at(y, base_evaluate, rule.trial, transform)
    if status != "ok": raise RuntimeError(f"{key} 雅可比基点不可评价：{status} {reason}")
    def jac_once():
        count = [0]
        def evaluate(values): count[0] += 1; return evaluate_residual(values, frozen).values
        begin = time.perf_counter_ns(); matrix, stats = _grouped_jacobian(y, base_residual, evaluate, scales, rule.trial, layout, transform=transform)
        return matrix, stats, count[0], (time.perf_counter_ns() - begin) * 1e-9
    matrix_verify, _, calls_verify, _ = jac_once(); full_calls = [0]
    def full_evaluate(values): full_calls[0] += 1; return evaluate_residual(values, frozen).values
    full_matrix = _jacobian(y, base_residual, full_evaluate, scales, rule.trial, transform=transform)
    mismatch = np.nonzero(matrix_verify != full_matrix)
    verification = {"mismatch": int(mismatch[0].size), "columns": len(slots), "grouped_residual_calls": int(calls_verify),
                    "per_column_residual_calls": int(full_calls[0]), "base_residual_calls": int(base_calls[0])}
    if mismatch[0].size: raise RuntimeError(f"{key} 分组雅可比与逐列差分不一致：{mismatch[0].size} 处")
    warm_matrix, _, warm_calls, _ = jac_once(); _newton_step(warm_matrix, base_residual, y, scales, blocks)
    jac_samples, step_samples, call_counts, last_stats = [], [], [], None; matrix = step = None
    for _ in range(3):
        count = [0]
        def evaluate(values): count[0] += 1; return evaluate_residual(values, frozen).values
        begin = time.perf_counter_ns(); matrix, stats = _grouped_jacobian(y, base_residual, evaluate, scales, rule.trial, layout, transform=transform)
        jac_samples.append((time.perf_counter_ns() - begin) * 1e-9)
        begin = time.perf_counter_ns(); step = _newton_step(matrix, base_residual, y, scales, blocks)
        step_samples.append((time.perf_counter_ns() - begin) * 1e-9)
        call_counts.append(int(count[0])); last_stats = dict(stats)
    jacobian_info = {"verification": verification, "stats": last_stats, "residual_calls": call_counts, "warmup_residual_calls": int(warm_calls)}
    state = unpack_state(x, frozen); reaction, redirect = solid_feedback(state, frozen)
    bed_return, _, fuel_out = redirect_feedback(frozen.hover_closure, redirect)
    drain = float(frozen.drain_ash_kg_s + np.sum(frozen.drain_char_kg_s)); fuel_return = float(np.sum(frozen.fuel_down_free_kg_s[-1]))
    fine = float(frozen.bed_ash_fine_share); phi = float(_case_field(str(CASE), "1", "fly_ash_fraction"))
    if phi != 1.0 or frozen.hover_closure != key: raise RuntimeError(f"{key} 闭合/φ 不符：{frozen.hover_closure}/{phi}")
    precalc_config = replace(config, hover_closure=key)
    import hamel.solver.precalc as precalc_module
    names = ("_adaptive_bed", "_segregate", "_release", "update_fine_share")
    original = {name: getattr(precalc_module, name) for name in names}; original_account = precalc_module.account_freeboard
    split = {name: 0.0 for name in names}; account_times = []
    def timed(label, function):
        def wrapper(*args, **kwargs):
            begin = time.perf_counter_ns()
            try: return function(*args, **kwargs)
            finally: split[label] += (time.perf_counter_ns() - begin) * 1e-9
        return wrapper
    def account_wrapper(*args, **kwargs):
        begin = time.perf_counter_ns()
        try: return original_account(*args, **kwargs)
        finally: account_times.append({"class": len(account_times) + 1, "diameter_m": float(args[4]) if len(args) > 4 else None,
                                       "elapsed_s": (time.perf_counter_ns() - begin) * 1e-9})
    class _Alarm(Exception): pass
    def alarm(_signum, _frame): raise _Alarm()
    old_handler, old_timer = signal.signal(signal.SIGALRM, alarm), signal.setitimer(signal.ITIMER_REAL, TIMEOUT_S)
    result, total, timed_out = None, 0.0, False
    try:
        for name in names: setattr(precalc_module, name, timed(name, original[name]))
        precalc_module.account_freeboard = account_wrapper
        begin = time.perf_counter_ns(); result = precalculate(
            str(CASE), "1", state, reaction_solid_kg_s=reaction, previous_drain_kg_s=drain, previous_fuel_return_kg_s=fuel_return,
            previous_release=release, adiabatic=False, iteration=1, consistency=False, solver=precalc_config,
            redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out, previous_fine_share=fine,
            fly_ash_fraction=phi, bed_exchange_factor=1.0, wall_kw_bed_ratio=1.0, r8_rate_scale=1.0)
        total = (time.perf_counter_ns() - begin) * 1e-9
    except _Alarm: timed_out = True
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0.0); signal.signal(signal.SIGALRM, old_handler)
        for name in names: setattr(precalc_module, name, original[name])
        precalc_module.account_freeboard = original_account
    ref = {"residual": {"plain": plain, "ledger": ledgered, "common": common_plain},
           "jacobian": {"base": base_residual, "matrix": matrix, "stats": last_stats, "linear_step": step}, "precalc": None}
    summary = {"unknown_count": len(x), "closure": frozen.hover_closure,
               "residual": {"timing": timing_summary(samples), "common_fields_ok": bool(common_ok),
                            "digests": {name: summarize(v) for name, v in flatten_residual(ref["residual"]).items()}},
               "jacobian": {"timing": {"jacobian": timing_summary(jac_samples), "linear_step": timing_summary(step_samples)},
                            "info": jacobian_info, "digests": {name: summarize(v) for name, v in flatten_jacobian(ref["jacobian"]).items()}},
               "precalc": {"status": "TIMEOUT" if timed_out else "OK", "timeout_s": TIMEOUT_S}}
    if not timed_out:
        missing = [name for name in REPORTED_KEYS if name not in result.reported]
        if missing: raise RuntimeError(f"{key} 预计算 reported 缺字段：{missing}")
        precalc_ref = {"frozen": result.frozen, "bottom_residual_kg_s": float(result.bottom_residual_kg_s),
                       "reported": {name: result.reported[name] for name in REPORTED_KEYS}}
        ref["precalc"] = precalc_ref
        summary["precalc"].update({"elapsed_s": float(total), "samples_s": [float(total)],
            "breakdown_s": {**{name: float(value) for name, value in split.items()}, "other": float(total - sum(split.values()))},
            "account_freeboard": {"count": len(account_times), "sum_s": float(sum(item["elapsed_s"] for item in account_times)),
                                  "by_class": account_times, "nested_in": "_segregate"},
            "digests": {name: summarize(v) for name, v in flatten_precalc(precalc_ref).items()}})
    return summary, ref
def _write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True); path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "compare"
    if mode not in {"baseline", "compare"}: print("用法: bench.py baseline|compare"); return 3
    rows, bad = verify_inputs()
    if bad: print(json.dumps({"inputs": rows, "rejected": bad}, ensure_ascii=False, indent=2)); return 2
    source, lines = source_digest(); env = environment()
    meta_base = {"task": "T47", "script_sha": _sha(Path(__file__)), "environment": env, "inputs": rows}
    if mode == "baseline":
        if (TMP / "baseline.json").exists() or (TMP / "reference.pkl").exists(): print("基线已存在，拒绝覆盖（复测不得重建旧参考）"); return 3
        assembled = assemble_case(str(CASE), "1"); n_ref, m_ref, q_ref = (float(v) for v in _references(assembled.physical))
        summary, refs = {}, {}
        for key in ("A", "C"): summary[key], refs[key] = collect_state(key, assembled.solver, (n_ref, m_ref, q_ref))
        meta = {"mode": "baseline", "baseline_commit": git_head(), "source_sha": source, "hamel_total_lines": int(lines), "run_order": ["A", "C"], **meta_base}
        TMP.mkdir(parents=True, exist_ok=True); _write_json(TMP / "baseline.json", {"meta": meta, "summary": summary})
        with (TMP / "reference.pkl").open("wb") as handle: pickle.dump(refs, handle, protocol=pickle.HIGHEST_PROTOCOL)
        _write_json(HERE / "ledger.json", {"task": "T47", "baseline": {"meta": meta, "summary": summary}, "after": None, "gates": "PENDING"})
        timed_out = any(summary[key]["precalc"]["status"] == "TIMEOUT" for key in ("A", "C"))
        print(json.dumps({"mode": mode, "baseline_commit": meta["baseline_commit"], "source_sha": source,
                          "residual_median_s": {key: summary[key]["residual"]["timing"]["median_s"] for key in ("A", "C")},
                          "precalc_s": {key: summary[key]["precalc"].get("elapsed_s") for key in ("A", "C")},
                          "status": "TIMEOUT" if timed_out else "OK"}, ensure_ascii=False))
        return 4 if timed_out else 0
    if not (TMP / "baseline.json").exists() or not (TMP / "reference.pkl").exists(): print("缺少冻结基线 .scratch/t47/baseline.json 或 reference.pkl"); return 3
    saved = json.loads((TMP / "baseline.json").read_text(encoding="utf-8")); base_meta, base_summary = saved["meta"], saved["summary"]
    with (TMP / "reference.pkl").open("rb") as handle: base_refs = pickle.load(handle)
    if meta_base["script_sha"] != base_meta["script_sha"]: print("脚本摘要与基线不匹配；拒绝比较"); return 3
    if env != base_meta["environment"]: print("运行环境与基线不匹配；拒绝比较"); return 3
    if rows != base_meta["inputs"]: print("输入身份记录与基线不匹配；拒绝比较"); return 3
    assembled = assemble_case(str(CASE), "1"); n_ref, m_ref, q_ref = (float(v) for v in _references(assembled.physical))
    after_summary, after_refs = {}, {}
    for key in ("A", "C"): after_summary[key], after_refs[key] = collect_state(key, assembled.solver, (n_ref, m_ref, q_ref))
    meta_after = {"mode": "compare", "baseline_commit": base_meta["baseline_commit"], "current_commit": git_head(),
                  "source_sha": source, "hamel_total_lines": int(lines), "run_order": ["A", "C"], **meta_base}
    bitwise, performance = {"A": {}, "C": {}}, {}; all_ok = True
    for key in ("A", "C"):
        for group, flat in (("residual", flatten_residual), ("jacobian", flatten_jacobian), ("precalc", flatten_precalc)):
            if after_refs[key][group] is None:
                bitwise[key][f"{group}.all"] = {"ok": False, "error": "TIMEOUT 或不完整结果"}; all_ok = False; continue
            left, right = flat(base_refs[key][group]), flat(after_refs[key][group])
            if set(left) != set(right):
                bitwise[key][f"{group}.fields"] = {"ok": False, "left": sorted(left), "right": sorted(right)}; all_ok = False; continue
            for item in left:
                try:
                    entry = {"ok": first_diff(left[item], right[item]) is None, "baseline": summarize(left[item]), "after": summarize(right[item])}
                    entry["diff"] = first_diff(left[item], right[item]); ok = entry["ok"]
                except Exception as exc: ok, entry = False, {"ok": False, "error": str(exc)}
                bitwise[key][f"{group}.{item}"] = entry; all_ok = all_ok and ok
        common = bool(base_summary[key]["residual"]["common_fields_ok"] and after_summary[key]["residual"]["common_fields_ok"] and bitwise[key]["residual.common"]["ok"])
        bitwise[key]["residual.common_fields_check"] = {"ok": common, "baseline": base_summary[key]["residual"]["common_fields_ok"], "after": after_summary[key]["residual"]["common_fields_ok"]}
        all_ok = all_ok and common
        before, after = base_summary[key]["residual"]["timing"]["median_s"], after_summary[key]["residual"]["timing"]["median_s"]
        speedup = float(before / after) if after > 0.0 else float("nan"); perf_ok = bool(math.isfinite(speedup) and speedup >= 3.0)
        performance[key] = {"median_before_s": float(before), "median_after_s": float(after), "speedup": speedup, "threshold": 3.0, "ok": perf_ok,
            "jacobian_speedup": base_summary[key]["jacobian"]["timing"]["jacobian"]["median_s"] / max(after_summary[key]["jacobian"]["timing"]["jacobian"]["median_s"], 1e-300),
            "linear_step_speedup": base_summary[key]["jacobian"]["timing"]["linear_step"]["median_s"] / max(after_summary[key]["jacobian"]["timing"]["linear_step"]["median_s"], 1e-300),
            "precalc_speedup": (base_summary[key]["precalc"].get("elapsed_s") or 0.0) / (after_summary[key]["precalc"].get("elapsed_s") or 1.0)}
        all_ok = all_ok and perf_ok and after_summary[key]["precalc"]["status"] != "TIMEOUT"
    ledger = {"task": "T47", "baseline": {"meta": base_meta, "summary": base_summary}, "after": {"meta": meta_after, "summary": after_summary},
              "gates": {"bitwise": bitwise, "performance": performance, "overall_ok": bool(all_ok)}}
    _write_json(HERE / "ledger.json", ledger)
    print(json.dumps({"mode": mode, "baseline_commit": base_meta["baseline_commit"], "current_commit": meta_after["current_commit"],
                      "source_sha": source, "hamel_total_lines": int(lines),
                      "bitwise_ok": all(bool(entry.get("ok")) for state in bitwise.values() for entry in state.values()),
                      "performance": performance, "overall_ok": bool(all_ok)}, ensure_ascii=False))
    return 0 if all_ok else 1
if __name__ == "__main__": raise SystemExit(main())
