"""T45 只读审计。一次 evaluate_residual(ledger=True)，零次全炉求解。任意 cwd。"""
from __future__ import annotations

import hashlib, json, pickle, signal, sys, time
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.freeboard._common import FreeboardError  # noqa: E402
from hamel.freeboard.accounting import account_freeboard, within_class_samples  # noqa: E402
from hamel.freeboard.ejection import ejection_velocity_samples  # noqa: E402
from hamel.freeboard.motion import terminal_settling_velocity  # noqa: E402
from hamel.freeboard.transport import ghost_bubble_velocity, superficial_velocity  # noqa: E402
from hamel.properties import molar_mass_kg_mol  # noqa: E402
from hamel.solver.driver import _references  # noqa: E402
from hamel.solver.frozen import AssemblyError  # noqa: E402
from hamel.solver.precalc import _class_window, _transport  # noqa: E402
from hamel.solver.residual import _Context, _cell_volume_m3, _particle_masses, _phase_point, evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402

OUT = Path(__file__).resolve().parent / "ledger.json"
SNAP, CASE = ROOT / ".scratch" / "t35" / "1x", ROOT / "data" / "cases" / "vtt_pressurized.json"
T43 = ROOT / "reports" / "t43-bed-r2-char-residence-audit" / "ledger.json"
T44 = ROOT / "reports" / "t44-bed-surface-return-and-elutriation-audit" / "ledger.json"
CACHE = ROOT / ".scratch" / "t45" / "cache"
CLOCK = CACHE.parent / "clock.json"
FILES = ("state.npz", "frozen.pkl", "run.json")
EXPECT = {
    "state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
    "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
    "run.json": "2ec5275754f3e9f7f510e6f3ae927f4b73fe8ce32ba2e7449c6296e4a75a0e11",
    "vtt_pressurized.json": "0cf281c96dcc9c1a1ed886c1ffbe34fc0949eeee09ed3fbcecad64492d5ce852",
}
COEF = (("a", "a_free_per_s"), ("b", "b_free_per_s"), ("c_up", "c_up_per_s"), ("c_down", "c_down_per_s"),
        ("theta_up", "theta_up"), ("theta_down", "theta_down"), ("drift_h", "drift_hover_per_s"),
        ("drift_f", "drift_free_per_s"), ("mu", "migration_mu_per_s"))
FIELDS = tuple(name for name, _attr in COEF)
GATE, ROUND, SCHEMA = 1.0e-10, 1.0e-15, 1
KEY = ("R", "H", "E")
CELL_FIELDS = ("theta_up", "theta_down", "free_state", "a_f", "b_f", "c_up", "c_down", "drift_hover", "drift_free", "migration_mu", "hover_slip_m_s", "mean_slip_m_s")

class _Timeout(Exception):
    pass

def _die(code: int, token: str) -> None:
    print(token)
    raise SystemExit(code)
def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "MISSING"
def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))
def _dump(payload: dict) -> None:
    def conv(obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, np.generic):
            return obj.item()
        raise TypeError(type(obj))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=conv) + "\n", encoding="utf-8")
def verify() -> dict:
    got = {name: _sha(SNAP / name) for name in FILES}
    got["vtt_pressurized.json"] = _sha(CASE)
    bad = [name for name in EXPECT if got[name] != EXPECT[name]]
    return {"dir": ".scratch/t35/1x", "files": got, "expected": EXPECT, "mismatch": bad, "status": "OK" if not bad else "MISSING"}
def close_shares(returned: float, captured: float, elutriated: float, direct: float) -> dict:
    full = (returned, captured, elutriated)
    scaled = tuple((item - (direct if i == 0 else 0.0)) / (1.0 - direct) for i, item in enumerate(full))
    return {"D": direct, "full": dict(zip(KEY, full)), "launched": dict(zip(KEY, scaled)), "full_sum": float(sum(full)), "launched_sum": float(sum(scaled))}
def _arm(seconds: float) -> None:
    signal.signal(signal.SIGALRM, lambda *_a: (_ for _ in ()).throw(_Timeout()))
    signal.alarm(max(1, int(seconds)))
def _timed(data: dict, name: str, fn):
    allow, spent, _status = allowance(data, name)
    if allow <= 1.0:
        return {"skipped": True, "exhausted": True, "status": "TIMEOUT", "seconds": spent}
    _arm(allow)
    t0 = time.monotonic()
    try:
        return {"value": fn(), "stage": charge(data, name, time.monotonic() - t0, "OK")}
    except _Timeout:
        return {"skipped": True, "timed_out": True, "status": "TIMEOUT", "seconds": charge(data, name, time.monotonic() - t0, "TIMEOUT")["seconds"]}
    finally:
        signal.alarm(0)
def load_clock() -> dict:
    if CLOCK.exists():
        data = _load(CLOCK)
        data.setdefault("stages", {})
        return data
    data = {"stages": {}}
    if OUT.exists():
        for name, row in (_load(OUT).get("stages") or {}).items():
            if row.get("status") in ("OK", "TIMEOUT") and "seconds" in row:
                data["stages"][name] = {"seconds": float(row["seconds"]), "status": row["status"]}
        CLOCK.parent.mkdir(parents=True, exist_ok=True)
        CLOCK.write_text(json.dumps(data), encoding="utf-8")
    return data
def _write_clock(data: dict) -> None:
    CLOCK.parent.mkdir(parents=True, exist_ok=True)
    CLOCK.write_text(json.dumps(data), encoding="utf-8")
def allowance(data: dict, name: str):
    row = data["stages"].get(name) or {}
    spent, status = float(row.get("seconds", 0.0)), row.get("status")
    total = sum(float(item.get("seconds", 0.0)) for item in data["stages"].values())
    if status == "TIMEOUT" or spent >= 300.0 or total >= 900.0:
        return 0.0, spent, "TIMEOUT"
    return max(0.0, min(300.0 - spent, 900.0 - total)), spent, status or "OPEN"
def charge(data: dict, name: str, seconds: float, status: str) -> dict:
    row = data["stages"].setdefault(name, {"seconds": 0.0, "status": "OK"})
    row["seconds"] = float(row.get("seconds", 0.0)) + float(seconds)
    row["status"] = "TIMEOUT" if status == "TIMEOUT" or row["seconds"] >= 300.0 else "OK"
    _write_clock(data)
    return row
def _speed(column, mode):
    edges, diameters, flows = column["edges_m"], column["edge_diameter_m"], column["volume_flow_m3_s"]
    bubble, width = float(column["bubble_m_s"]), float(column["bubble_diameter_m"])
    def speed(cell, height, mode=mode):
        if mode == "superficial":
            return superficial_velocity(cell, height, edges, diameters, flows)
        return ghost_bubble_velocity(cell, height, edges, diameters, flows, bubble, width)
    return speed
def _export(book) -> dict:
    cells = [{name: getattr(item, name) for name in CELL_FIELDS} for item in book.cells]
    keep = ("return_share", "capture_share", "elutriation_share", "ejection_free", "ejection_hover", "capture_cells", "stable_heights_m")
    return {"cells": cells, **{name: getattr(book, name) if name not in ("capture_cells", "stable_heights_m") else list(getattr(book, name)) for name in keep}}
def _import(raw):
    keep = ("return_share", "capture_share", "elutriation_share", "ejection_free", "ejection_hover", "capture_cells", "stable_heights_m")
    return SimpleNamespace(cells=[SimpleNamespace(**item) for item in raw["cells"]], **{name: raw[name] for name in keep})
def _cache(mode, n_vel, n_d, n_phi, klass):
    return CACHE / f"{mode}-v{n_vel}-d{n_d}-p{n_phi}-k{klass}.json"
def _hit(mode, n_vel, n_d, n_phi, klass, inputs):
    path = _cache(mode, n_vel, n_d, n_phi, klass)
    if not path.exists():
        return None
    raw = _load(path)
    meta = raw.get("meta", {})
    if meta.get("schema") != SCHEMA or meta.get("inputs") != inputs or meta.get("k") != klass + 1:
        return None
    return _import(raw["book"]), float(raw["direct"])
def _save(mode, n_vel, n_d, n_phi, klass, inputs, book, direct) -> None:
    path = _cache(mode, n_vel, n_d, n_phi, klass)
    path.parent.mkdir(parents=True, exist_ok=True)
    meta = {"schema": SCHEMA, "inputs": inputs, "mode": mode, "n_vel": n_vel, "n_d": n_d, "n_phi": n_phi, "k": klass + 1}
    path.write_text(json.dumps({"meta": meta, "direct": direct, "book": _export(book)}, ensure_ascii=False, default=lambda o: o.item() if isinstance(o, np.generic) else list(o)), encoding="utf-8")
def _book(column, bounds, solver, mode, klass, samples, speeds, shares, direct):
    diameters = np.asarray(column["diameter_m"], dtype=float)
    lower, upper = float(bounds[klass]), float(bounds[klass + 1])
    return account_freeboard(
        column["edges_m"], _speed(column, mode), column["rho_g"], column["mu_g"], float(diameters[klass]),
        float(column["rho_p"]), float(column["phi_s"]), speeds, shares, direct, solver, samples=samples,
        class_window=_class_window(SimpleNamespace(diameters_m=diameters), klass, lower, upper), first_class=klass == 0)
def load_books(column, bounds, solver, mode, n_vel, n_d, n_phi, inputs, only=None):
    speeds, shares, direct = ejection_velocity_samples(float(column["bubble_m_s"]), int(n_vel))
    books = []
    for klass, (lower, upper) in enumerate(zip(bounds[:-1], bounds[1:])):
        use_default = only is not None and klass not in only
        key = (mode, 48, 8, 8, klass) if use_default else (mode, n_vel, n_d, n_phi, klass)
        hit = _hit(*key, inputs)
        if hit is None and use_default:
            raise RuntimeError(f"缺少默认轨迹缓存 k={klass + 1} {mode}")
        if hit is None:
            samples = within_class_samples(float(lower), float(upper), diameters=n_d, sphericities=n_phi)
            book = _book(column, bounds, solver, mode, klass, samples, speeds, shares, direct)
            _save(mode, n_vel, n_d, n_phi, klass, inputs, book, direct)
        else:
            book = hit[0]
        books.append(book)
    return books, float(direct)
def pack_books(books):
    try:
        packed, hover, absent = _transport(tuple(books))
    except (FreeboardError, AssemblyError) as exc:
        return None, str(exc)
    arrays, drift = packed[2], packed[6]
    out = {"a": np.array(arrays["a_f"], float), "b": np.array(arrays["b_f"], float), "c_up": np.array(arrays["c_up"], float),
           "c_down": np.array(arrays["c_down"], float), "theta_up": np.array(packed[3], float), "theta_down": np.array(packed[4], float),
           "drift_h": np.array(drift["drift_hover_per_s"], float), "drift_f": np.array(drift["drift_free_per_s"], float),
           "mu": np.array(packed[7], float), "hover": np.array(hover, bool), "absent": np.array(absent, bool), "hover_slip": np.array(packed[5], float)}
    return out, None
def slips(books, pack, column, diameters):
    free_u, hover_u = np.zeros_like(pack["a"]), np.zeros_like(pack["a"])
    rho_p, phi = float(column["rho_p"]), float(column["phi_s"])
    for klass, book in enumerate(books):
        for cell, item in enumerate(book.cells):
            balance = free_u.shape[0] - 1 - cell
            if item.mean_slip_m_s is not None:
                free_u[balance, klass] = float(item.mean_slip_m_s)
            if pack["hover"][balance, klass]:
                slip = float(pack["hover_slip"][balance, klass])
                hover_u[balance, klass] = slip if slip > 0.0 else float(terminal_settling_velocity(
                    float(column["rho_g"][cell]), float(column["mu_g"][cell]), float(diameters[klass]), rho_p, phi))
    return free_u, hover_u
def fates(books, direct: float) -> list:
    rows = []
    for klass, book in enumerate(books):
        closed = close_shares(float(book.return_share), float(book.capture_share), float(book.elutriation_share), direct)
        rows.append({"k": klass + 1, "capture_cells_trajectory": [int(v) for v in book.capture_cells], **closed})
    return rows
def weighted(rows, weights, indexes) -> dict:
    weight = np.asarray([weights[i] for i in indexes], float)
    total = float(weight.sum())
    out = {label: None if total <= 0.0 else float(np.dot(weight, [rows[i]["launched"][label] for i in indexes]) / total) for label in KEY}
    out["ejected_char_kg_s"] = total
    return out
def align_frozen(pack, frozen) -> dict:
    masks = {"hover": bool(np.array_equal(pack["hover"], np.asarray(frozen.hover))),
             "free_absent": bool(np.array_equal(pack["absent"], np.asarray(frozen.free_absent))),
             "ejection_to_hover_zero": bool(np.all(np.asarray(frozen.ejection_to_hover) == 0.0)),
             "ejection_to_free_one": bool(np.all(np.asarray(frozen.ejection_to_free) == 1.0))}
    gaps = []
    for name, attr in COEF:
        base = np.asarray(getattr(frozen, attr), float)
        rel = np.abs(pack[name] - base) / np.maximum(1.0, np.abs(base))
        cell, klass = np.unravel_index(int(np.argmax(rel)), rel.shape)
        gaps.append({"field": attr, "rel": float(rel[cell, klass]), "balance_cell": int(cell), "k": int(klass) + 1})
    worst = max(gaps, key=lambda item: item["rel"])
    return {"worst": worst, "masks": masks, "status": "OK" if worst["rel"] <= GATE and all(masks.values()) else "FAIL"}
def place_generation(gen_free, gen_hover, absent, hover):
    placed_f, placed_h = np.zeros_like(gen_free, float), np.zeros_like(gen_hover, float)
    moved, illegal = [], []
    for cell, klass in np.ndindex(np.shape(gen_free)):
        survivors = (["free"] if not absent[cell, klass] else []) + (["hover"] if hover[cell, klass] else [])
        for origin, amount, alive, sink in (
            ("free", float(gen_free[cell, klass]), not bool(absent[cell, klass]), placed_f),
            ("hover", float(gen_hover[cell, klass]), bool(hover[cell, klass]), placed_h),
        ):
            if amount == 0.0:
                continue
            if alive:
                sink[cell, klass] += amount
            elif len(survivors) == 1:
                (placed_f if survivors[0] == "free" else placed_h)[cell, klass] += amount
                moved.append({"cell": int(cell), "k": int(klass) + 1, "from": origin, "to": survivors[0], "kg_s": amount})
            else:
                illegal.append({"cell": int(cell), "k": int(klass) + 1, "from": origin, "kg_s": amount, "kind": "pyrolysis"})
    return placed_f, placed_h, moved, illegal
def _slots(pack):
    slots = []
    for cell, klass in np.ndindex(pack["absent"].shape):
        if not pack["absent"][cell, klass]:
            slots.append((int(cell), int(klass), 0))
        if pack["hover"][cell, klass]:
            slots.append((int(cell), int(klass), 1))
    return slots
def build_operator(pack, alpha_f, alpha_h, q_step):
    slots = _slots(pack)
    index = {slot: i for i, slot in enumerate(slots)}
    matrix, issues = np.zeros((len(slots), len(slots))), []

    def leave(src, coeff, dest, external=False):
        if coeff == 0.0:
            return
        if coeff < -ROUND:
            issues.append({"kind": "negative_coeff", "src": list(src), "coeff": float(coeff)})
        matrix[index[src], index[src]] += coeff
        if external:
            return
        if dest not in index:
            issues.append({"kind": "no_landing", "src": list(src), "dest": None if dest is None else list(dest), "coeff": float(coeff)})
            return
        matrix[index[dest], index[src]] -= coeff

    n_free = pack["a"].shape[0]
    for src in slots:
        cell, klass, phase = src
        alpha = float((alpha_h if phase else alpha_f)[cell, klass])
        leave(src, alpha, None, True)
        step = float(pack["mu"][cell, klass] if phase else q_step[klass])
        if klass > 0 and step != 0.0:
            up, down = float(pack["theta_up"][cell, klass - 1]), float(pack["theta_down"][cell, klass - 1])
            if up < -ROUND or down < -ROUND or up + down > 1.0 + 1.0e-9:
                issues.append({"kind": "theta", "cell": cell, "k": klass, "up": up, "down": down})
            rate = alpha * step
            leave(src, rate * (1.0 - up - down), (cell, klass - 1, 0))
            leave(src, rate * up, (cell, klass - 1, 1))
            leave(src, rate * down, (cell + 1, klass - 1, 1))
        if phase:
            leave(src, alpha * float(pack["drift_h"][cell, klass]), (cell - 1, klass, 1))
            leave(src, alpha * float(pack["drift_f"][cell, klass]), (cell - 1, klass, 0))
        else:
            leave(src, float(pack["a"][cell, klass]), None if cell == 0 else (cell - 1, klass, 0), cell == 0)
            leave(src, float(pack["b"][cell, klass]), None if cell == n_free - 1 else (cell + 1, klass, 0), cell == n_free - 1)
            leave(src, float(pack["c_up"][cell, klass]), (cell, klass, 1))
            leave(src, float(pack["c_down"][cell, klass]), (cell + 1, klass, 1))
    return matrix, slots, issues
def source_columns(slots, pack, eject, gen_free, gen_hover):
    index = {slot: i for i, slot in enumerate(slots)}
    placed_f, placed_h, moved, illegal = place_generation(gen_free, gen_hover, pack["absent"], pack["hover"])
    columns = np.zeros((len(slots), len(eject) + 1))
    bottom = pack["a"].shape[0] - 1
    for klass, amount in enumerate(np.asarray(eject, float)):
        if amount == 0.0:
            continue
        key = (bottom, int(klass), 0)
        if key not in index:
            illegal.append({"kind": "ejection", "k": int(klass) + 1, "kg_s": float(amount)})
        else:
            columns[index[key], klass] = float(amount)
    for cell, klass in np.ndindex(placed_f.shape):
        if placed_f[cell, klass] != 0.0:
            columns[index[(int(cell), int(klass), 0)], -1] += placed_f[cell, klass]
        if placed_h[cell, klass] != 0.0:
            columns[index[(int(cell), int(klass), 1)], -1] += placed_h[cell, klass]
    return columns, columns.sum(axis=1), moved, illegal
def scatter(slots, values, shape):
    free, hover = np.zeros(shape), np.zeros(shape)
    for (cell, klass, phase), value in zip(slots, values):
        (hover if phase else free)[cell, klass] = value
    return free, hover
def fluxes(pack, alpha_f, alpha_h, free, hover):
    return pack["a"][0] * free[0], pack["b"][-1] * free[-1], (alpha_f * free + alpha_h * hover).sum(axis=0)
def domain_issues(frozen, pack, alpha_f, alpha_h, q_step, char_f, char_h, ash_f, ash_h, ash_gen_h):
    issues = []
    n_free, n_class = pack["a"].shape
    for cell in range(n_free):
        solid = float(char_f[cell].sum() + char_h[cell].sum() + ash_f[cell].sum() + ash_h[cell].sum())
        limit = _cell_volume_m3("freeboard", cell, frozen) * (1.0 - float(frozen.epsilon_mf))
        if solid / float(frozen.rho_p_kg_m3) > limit:
            issues.append({"kind": "volume", "cell": cell, "solid_m3": solid / float(frozen.rho_p_kg_m3), "limit_m3": float(limit)})
        for klass in range(n_class):
            if pack["hover"][cell, klass] and float(alpha_h[cell, klass]) == 0.0:
                issues.append({"kind": "silent_hover", "cell": cell, "k": klass + 1})
        if not pack["hover"][cell, 0]:
            continue
        inflow = float(ash_gen_h[cell, 0] + pack["c_up"][cell, 0] * ash_f[cell, 0])
        if cell:
            inflow += float(pack["c_down"][cell - 1, 0] * ash_f[cell - 1, 0])
        if cell + 1 < n_free and pack["hover"][cell + 1, 0]:
            inflow += float(alpha_h[cell + 1, 0] * ash_h[cell + 1, 0] * pack["drift_h"][cell + 1, 0])
        if n_class > 1:
            mig = lambda at: float(alpha_f[at, 1] * ash_f[at, 1] * q_step[1] + alpha_h[at, 1] * ash_h[at, 1] * pack["mu"][at, 1])
            inflow += float(pack["theta_up"][cell, 0]) * mig(cell) + (float(pack["theta_down"][cell - 1, 0]) * mig(cell - 1) if cell else 0.0)
        if pack["absent"][cell, 0]:
            inflow += float(np.sum(alpha_f[cell] * ash_f[cell] + alpha_h[cell] * ash_h[cell]))
        if inflow > ROUND:
            issues.append({"kind": "k1_hover_ash", "cell": cell, "kg_s": inflow})
    return issues
def alphas(frozen, state, pack, free_u, hover_u, consumption=None):
    masses = _particle_masses(frozen)
    inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    ctx = _Context(frozen, state, molar_mass_kg_mol("C_gr"), masses, inert, False)
    alpha_f = np.zeros_like(pack["a"])
    alpha_h = np.zeros_like(pack["a"])
    q_step = np.array([0.0 if k == 0 or masses[k] == masses[k - 1] else float(masses[k - 1] / (masses[k] - masses[k - 1])) for k in range(len(masses))])
    gaps = []
    for cell in range(pack["a"].shape[0]):
        fraction, conc, named, mu, rho = _phase_point(state.freeboard_gas_mol_s[cell], state.freeboard_temperature_k[cell], frozen.freeboard_pressure_pa[cell])
        temperature, pressure = float(state.freeboard_temperature_k[cell]), float(frozen.freeboard_pressure_pa[cell])
        for klass in range(pack["a"].shape[1]):
            for phase, target, slip in ((0, alpha_f, free_u), (1, alpha_h, hover_u)):
                alive = bool(pack["hover"][cell, klass] if phase else not pack["absent"][cell, klass])
                if not alive:
                    continue
                char = state.freeboard_char_hover_kg if phase else state.freeboard_char_free_kg
                ash = state.freeboard_ash_hover_kg if phase else state.freeboard_ash_free_kg
                mass = float(char[cell, klass])
                probe = mass if mass > 0.0 else 1.0
                factor = float(pack["mu"][cell, klass]) if phase else None
                _gas, consumed, _mig, *_rest, alpha = ctx._char_rate(
                    probe, float(ash[cell, klass]), klass, temperature, pressure, float(slip[cell, klass]), fraction, conc, named, mu, rho, migration_factor=factor)
                target[cell, klass] = float(alpha)
                if mass > 0.0 and consumption is not None:
                    gaps.append(abs(float(consumption[phase][cell, klass]) - alpha * mass))
    return alpha_f, alpha_h, q_step, (max(gaps) if gaps else 0.0)
def _solve(matrix, columns):
    try:
        return np.linalg.solve(matrix, columns), None
    except np.linalg.LinAlgError as exc:
        return None, str(exc)
def _gap(where, diff, scale):
    norm = abs(float(diff)) / float(scale) if scale else 1.0
    return {"where": where, "diff": float(diff), "scale": float(scale), "norm": norm if np.isfinite(norm) else 1.0}
def _view(pack, alpha_f, alpha_h, slots, column, molar):
    free, hover = scatter(slots, column, pack["a"].shape)
    top, back, reaction = fluxes(pack, alpha_f, alpha_h, free, hover)
    return {"top_mol_s": (top / molar).tolist(), "back_mol_s": (back / molar).tolist(), "reaction_mol_s": (reaction / molar).tolist(),
            "top_kg_s": float(top.sum()), "back_kg_s": float(back.sum()), "reaction_kg_s": float(reaction.sum()),
            "neg": min(float(np.min(free)), float(np.min(hover)), float(np.min(top)), float(np.min(back)), float(np.min(reaction))),
            "free": free, "hover": hover, "top": top, "back": back, "reaction": reaction}
def run_tracer(frozen, state, pack, alpha_f, alpha_h, q_step, eject, molar):
    matrix, slots, issues = build_operator(pack, alpha_f, alpha_h, q_step)
    columns, full, moved, illegal = source_columns(slots, pack, eject, frozen.char_gen_free_kg_s, frozen.char_gen_hover_kg_s)
    issues = [*issues, *illegal]
    if issues:
        return {"status": "当前对照未定", "issues": issues, "moved": moved, "slots": len(slots)}
    solved, error = _solve(matrix, np.column_stack([columns, full]))
    if solved is None:
        return {"status": "当前对照未定", "issues": [{"kind": "singular", "detail": error}], "moved": moved, "slots": len(slots)}
    views = [_view(pack, alpha_f, alpha_h, slots, solved[:, i], molar) for i in range(solved.shape[1])]
    full_view, finite = views[-1], bool(np.isfinite(solved).all())
    domain = domain_issues(frozen, pack, alpha_f, alpha_h, q_step, full_view["free"], full_view["hover"], state.freeboard_ash_free_kg, state.freeboard_ash_hover_kg, frozen.ash_gen_hover_kg_s)
    neg = min(view["neg"] for view in views)
    status = "FAIL" if (not finite or neg < -ROUND) else "当前对照未定" if domain else "OK"
    return {"status": status, "issues": issues, "moved": moved, "slots": len(slots), "matrix": matrix,
            "slots_index": slots, "columns": columns, "full_source": full, "solved": solved, "views": views[:-1], "full": full_view,
            "domain": domain, "finite": finite, "neg": neg}
def carbon_rows(frozen, state, pack, alpha_f, alpha_h, q_step, molar):
    free, hover = state.freeboard_char_free_kg, state.freeboard_char_hover_kg
    top, back, reaction = fluxes(pack, alpha_f, alpha_h, free, hover)
    mout = [float(np.sum(alpha_f[:, k] * free[:, k] * q_step[k] + alpha_h[:, k] * hover[:, k] * pack["mu"][:, k])) for k in range(frozen.n_class)]
    rows = []
    for klass in range(frozen.n_class):
        gen = float(frozen.char_gen_free_kg_s[:, klass].sum() + frozen.char_gen_hover_kg_s[:, klass].sum())
        drift = float(np.sum(alpha_h[:, klass] * hover[:, klass] * (pack["drift_h"][:, klass] + pack["drift_f"][:, klass])))
        entered = 0.0 if klass + 1 == frozen.n_class else mout[klass + 1]
        rows.append({"k": klass + 1, "up_kg_s": float(frozen.k_auf_per_s[0] * state.bed_char_kg[0, klass]), "back_kg_s": float(back[klass]),
                     "top_mol_s": float(top[klass]) / molar, "gen_mol_s": gen / molar, "cons_mol_s": float(reaction[klass]) / molar,
                     "mig_in_mol_s": entered / molar, "mig_out_mol_s": mout[klass] / molar, "drift_kg_s": drift})
    return rows
def _share_gap(rows, reference) -> float:
    return max(abs(row["launched"][label] - old["launched"][label]) for row, old in zip(rows, reference) for label in KEY)
def _masked_rel(new, old, mask) -> float:
    if not np.any(mask):
        return 0.0
    rel = np.abs(new - old) / np.maximum(1.0, np.abs(old))
    return float(np.max(rel[mask]))
def closure_gaps(item, m_ref: float, inventory: float) -> list:
    if "matrix" not in item:
        return [_gap("missing solve", 1.0, 1.0)]
    matrix, columns, solved = item["matrix"], item["columns"], item["solved"]
    rhs = np.column_stack([columns, columns.sum(axis=1)])
    gaps = [_gap("solve residual", float(np.max(np.abs(matrix @ solved - rhs))), m_ref),
            _gap("eight inventory", float(np.max(np.abs(solved[:, :-1].sum(axis=1) - solved[:, -1]))), inventory)]
    for name in ("top", "back", "reaction"):
        total = sum(view[name] for view in item["views"])
        gaps.append(_gap(f"eight {name}", float(np.max(np.abs(total - item["full"][name]))), m_ref))
    for index, view in enumerate(item["views"]):
        leaving = view["top_kg_s"] + view["back_kg_s"] + view["reaction_kg_s"]
        gaps.append(_gap(f"source {index + 1}", leaving - float(columns[:, index].sum()), m_ref))
    full = item["full"]
    gaps.append(_gap("full source", full["top_kg_s"] + full["back_kg_s"] + full["reaction_kg_s"] - float(columns.sum()), m_ref))
    neg = min(view["neg"] for view in (*item["views"], full))
    if neg < -ROUND or not item.get("finite", False):
        gaps.append(_gap("sign or finite", max(-neg, 1.0 if not item.get("finite", False) else 0.0), 1.0))
    return gaps
def channel_status(delta0, refined, changes_a, changes_s, unseen: bool) -> str:
    if unseen:
        return "本次未观察到该通道"
    if not refined or any(item is None for item in refined) or len(refined) < 2:
        return "未定"
    signs = [np.sign(delta0), *(np.sign(item) for item in refined)]
    bound = max(changes_a) + max(changes_s)
    if signs[0] == 0.0 or any(item != signs[0] for item in signs) or abs(delta0) <= bound:
        return "未定"
    return "可辨"
def top_direction(deltas, shifts_a, shifts_s, moved_kg_s: float, separable: bool) -> str:
    if not separable or any(item is None for item in deltas) or len(deltas) < 3:
        return "未定"
    signs = [np.sign(item) for item in deltas]
    bound = max(shifts_a) + max(shifts_s) + moved_kg_s
    if signs[0] == 0.0 or any(item != signs[0] for item in signs) or abs(deltas[0]) <= bound:
        return "未定"
    return "正" if deltas[0] > 0.0 else "负"
def _public(item):
    if "full" not in item:
        return {"status": item["status"], "issues": item.get("issues", []), "moved": item.get("moved", []), "slots": item.get("slots")}
    names = [f"k{k}" for k in range(1, 8)] + ["pyrolysis"]
    sources = []
    for name, view in zip(names, item["views"]):
        sources.append({"source": name, "top_mol_s": view["top_mol_s"], "back_mol_s": view["back_mol_s"], "reaction_mol_s": view["reaction_mol_s"],
                        "top_sum_mol_s": sum(view["top_mol_s"]), "back_sum_mol_s": sum(view["back_mol_s"]), "reaction_sum_mol_s": sum(view["reaction_mol_s"])})
    full = item["full"]
    return {"status": item["status"], "slots": item["slots"], "moved_kg_s": float(sum(row["kg_s"] for row in item["moved"])), "moved": item["moved"],
            "domain": item["domain"], "finite": item["finite"], "negative_min_kg": min(full["neg"], *(view["neg"] for view in item["views"])), "by_source": sources,
            "top_kg_s": full["top_kg_s"], "back_kg_s": full["back_kg_s"], "reaction_kg_s": full["reaction_kg_s"],
            "top_by_class_mol_s": full["top_mol_s"], "back_by_class_mol_s": full["back_mol_s"], "reaction_by_class_mol_s": full["reaction_mol_s"],
            "k3_top_from_k3_mol_s": item["views"][2]["top_mol_s"][2], "k3_top_from_k4_mol_s": item["views"][3]["top_mol_s"][2]}
def _guard(item, m_ref: float, inventory: float):
    if "matrix" not in item:
        item.setdefault("closure", {"status": "当前对照未定", "worst": None})
        return item
    worst = max(closure_gaps(item, m_ref, inventory), key=lambda row: row["norm"])
    if item.get("status") == "FAIL" or worst["norm"] > GATE:
        item["closure"] = {"status": "FAIL", "worst": worst}; item["status"] = "FAIL"
    elif item.get("status") == "当前对照未定":
        item["closure"] = {"status": "当前对照未定", "worst": worst}
    else:
        item["closure"] = {"status": "OK", "worst": worst}
    return item
def _pair(books, alt_books, direct, frozen, state, column, eject, molar, m_ref, inventory):
    pack, error = pack_books(books)
    alt, alt_error = pack_books(alt_books)
    if pack is None or alt is None:
        return {"status": "当前对照未定", "error": error or alt_error}
    a_slip, s_slip = slips(books, pack, column, frozen.diameter_m), slips(alt_books, alt, column, frozen.diameter_m)
    a_alpha, s_alpha = alphas(frozen, state, pack, *a_slip), alphas(frozen, state, alt, *s_slip)
    a_run = _guard(run_tracer(frozen, state, pack, *a_alpha[:3], eject, molar), m_ref, inventory)
    s_run = _guard(run_tracer(frozen, state, alt, *s_alpha[:3], eject, molar), m_ref, inventory)
    failed = a_run["status"] == "FAIL" or s_run["status"] == "FAIL"
    return {"status": "FAIL" if failed else "OK" if a_run["status"] == "OK" and s_run["status"] == "OK" else "当前对照未定",
            "direct": direct, "fates_A": fates(books, direct), "fates_S17": fates(alt_books, direct),
            "A": _public(a_run), "S17": _public(s_run), "pack_A": pack, "pack_S17": alt,
            "closure": {"A": a_run.get("closure"), "S17": s_run.get("closure")}}
def _one_channel(picker, default_rows, alt_rows, pairs):
    a0, s0 = picker(default_rows), picker(alt_rows)
    detail = {"A": a0, "S17": s0, "delta": s0 - a0}
    refined, changes_a, changes_s, ready = [], [], [], True
    for name in ("d16", "v96"):
        item = pairs.get(name) or {}
        if item.get("status") != "OK":
            ready = False
            continue
        a1, s1 = picker(item["fates_A"]), picker(item["fates_S17"])
        refined.append(s1 - a1); changes_a.append(abs(a1 - a0)); changes_s.append(abs(s1 - s0))
        detail[name] = {"A": a1, "S17": s1, "delta": s1 - a1, "change_A": changes_a[-1], "change_S17": changes_s[-1]}
    detail["status"] = channel_status(s0 - a0, refined if ready else None, changes_a, changes_s, a0 == 0.0 and s0 == 0.0)
    return detail
def _compare(default, pairs, weights, alt_public, a_public, m_ref: float):
    base_rows, alt_rows = fates(default["books"], default["direct"]), fates(default["alt"], default["direct"])
    channels = {f"group_{key}": _one_channel(lambda rows, key=key: weighted(rows, weights, [2, 3])[key], base_rows, alt_rows, pairs) for key in KEY}
    for klass, tag in ((2, "k3"), (3, "k4")):
        for key in KEY:
            channels[f"{tag}_{key}"] = _one_channel(lambda rows, klass=klass, key=key: rows[klass]["launched"][key], base_rows, alt_rows, pairs)
    deltas, notes, shifts_a, shifts_s, balance_gaps, moved = [], [], [], [], [], 0.0
    separable = a_public["status"] == "OK" and alt_public["status"] == "OK"
    base_a, base_s = a_public.get("top_kg_s"), alt_public.get("top_kg_s")
    for label, left, right in (("default", a_public, alt_public), ("d16", (pairs.get("d16") or {}).get("A"), (pairs.get("d16") or {}).get("S17")), ("v96", (pairs.get("v96") or {}).get("A"), (pairs.get("v96") or {}).get("S17"))):
        if not left or not right or left.get("status") != "OK" or right.get("status") != "OK" or "top_kg_s" not in left:
            deltas.append(None); notes.append({"config": label, "status": "未定"}); separable = False; continue
        delta = right["top_kg_s"] - left["top_kg_s"]
        deltas.append(delta)
        change_a = 0.0 if label == "default" else abs(left["top_kg_s"] - base_a)
        change_s = 0.0 if label == "default" else abs(right["top_kg_s"] - base_s)
        if label != "default":
            shifts_a.append(change_a); shifts_s.append(change_s)
        moved = max(moved, float(left.get("moved_kg_s") or 0.0), float(right.get("moved_kg_s") or 0.0))
        identity = delta + (right["back_kg_s"] - left["back_kg_s"]) + (right["reaction_kg_s"] - left["reaction_kg_s"])
        if abs(identity) / m_ref > GATE:
            separable = False; balance_gaps.append(_gap(f"{label} balance", identity, m_ref))
        if left.get("domain") or right.get("domain") or min(left["negative_min_kg"], right["negative_min_kg"]) < -ROUND:
            separable = False
        notes.append({"config": label, "delta_top_kg_s": delta, "change_A_kg_s": change_a, "change_S17_kg_s": change_s,
                      "delta_back_kg_s": right["back_kg_s"] - left["back_kg_s"], "delta_reaction_kg_s": right["reaction_kg_s"] - left["reaction_kg_s"],
                      "balance_kg_s": identity, "top_by_class_mol_s": [b - a for a, b in zip(left["top_by_class_mol_s"], right["top_by_class_mol_s"])],
                      "source_top_diff_mol_s": {l["source"]: [b - a for a, b in zip(l["top_mol_s"], r["top_mol_s"])] for l, r in zip(left["by_source"], right["by_source"])},
                      "k3_top_from_k3_mol_s": right["k3_top_from_k3_mol_s"] - left["k3_top_from_k3_mol_s"],
                      "k3_top_from_k4_mol_s": right["k3_top_from_k4_mol_s"] - left["k3_top_from_k4_mol_s"]})
    return {"channels": channels, "top_direction": top_direction(deltas, shifts_a or [0.0], shifts_s or [0.0], moved, separable and len(shifts_a) == 2),
            "tops": notes, "moved_bound_kg_s": moved, "top_shift_A_kg_s": shifts_a, "top_shift_S17_kg_s": shifts_s, "balance_gate": "FAIL" if balance_gaps else "OK", "balance_gaps": balance_gaps}
def _coef_shift(left, right) -> float:
    return max(float(np.max(np.abs(left[name][:, 2:4] - right[name][:, 2:4]))) for name in FIELDS)
def main() -> None:
    checked = verify()
    if checked["status"] != "OK":
        _dump({"task": "T45", "verification": checked, "gates": {"status": "BLOCKED_MISSING_SNAPSHOT"}})
        _die(2, "BLOCKED_MISSING_SNAPSHOT")
    column = _load(SNAP / "run.json")["diagnostics"]["trajectory"]
    bounds = _load(CASE)["cases"]["1"]["fuel_size_class_bounds"]["value"]
    missing = [name for name in ("edges_m", "volume_flow_m3_s", "edge_diameter_m", "rho_g", "mu_g", "bubble_m_s", "bubble_diameter_m", "rho_p", "phi_s", "diameter_m") if name not in column]
    if missing or len(bounds) != 8 or len(column["diameter_m"]) != 7:
        _dump({"task": "T45", "verification": checked, "inputs": {"missing": missing}, "gates": {"status": "FAIL"}})
        _die(1, "GATES_FAILED=inputs")
    payload = {"task": "T45", "base_commit": "3ed06f991aba075f34629755444fb19ad2501617", "snapshot": ".scratch/t35/1x",
               "evaluations": 0, "full_furnace_solves": 0, "verification": checked, "run_json_refinement_used": False,
               "reuse": "式 (2.6)、轨迹与缩粒沿用 T43/T44 已审口径。线性示踪不是新的物理闭合。", "stages": {}}
    data, stage_name, stage_t = load_clock(), "default", time.monotonic()
    try:
        case = assemble_case(CASE, "1")
        n_ref, m_ref, q_ref = (float(value) for value in _references(case.physical))
        inputs, frozen = checked["files"], pickle.loads((SNAP / "frozen.pkl").read_bytes())
        allow, spent, _status = allowance(data, "default")
        if allow <= 1.0:
            payload["stages"]["default"] = {"status": "TIMEOUT", "seconds": spent, "samples": [48, 8, 8]}
            payload["gates"] = {"status": "TIMEOUT"}; _dump(payload); _die(1, "TIMEOUT")
        _arm(allow)
        stage_t = time.monotonic()
        base, direct = load_books(column, bounds, case.solver, "ghost_bubble", 48, 8, 8, inputs)
        alt_books, _alt_direct = load_books(column, bounds, case.solver, "superficial", 48, 8, 8, inputs)
        default = {"books": base, "alt": alt_books, "direct": direct}
        pack, pack_error = pack_books(base)
        alt_pack, alt_error = pack_books(alt_books)
        if pack is None or alt_pack is None:
            payload.update(pack_error=pack_error or alt_error, gates={"status": "FAIL"}); _dump(payload); _die(1, "ALIGNMENT_MISMATCH")
        alignment = align_frozen(pack, frozen)
        t44 = _load(T44)
        base_fates, alt_fates = fates(base, direct), fates(alt_books, direct)
        share_gap = max(_share_gap(base_fates, t44["fates"]), _share_gap(alt_fates, t44["s17"]["fates"]))
        payload.update(alignment=alignment, direct_return_share=direct, share_gap_vs_t44=share_gap, references={"n_ref_mol_s": n_ref, "m_ref_kg_s": m_ref, "q_ref_w": q_ref})
        if alignment["status"] != "OK" or share_gap > 1.0e-9:
            payload["gates"] = {"status": "FAIL"}; _dump(payload); _die(1, "ALIGNMENT_MISMATCH")
        vector = np.load(SNAP / "state.npz")["x"]
        result = evaluate_residual(vector, frozen, ledger=True)
        payload["evaluations"] = 1
        state, molar = unpack_state(vector, frozen), molar_mass_kg_mol("C_gr")
        free_u, hover_u = slips(base, pack, column, frozen.diameter_m)
        slip_gap = max(_masked_rel(free_u, frozen.u_r_freeboard_m_s, ~pack["absent"]), _masked_rel(hover_u, frozen.u_r_hover_m_s, pack["hover"]))
        alpha_f, alpha_h, q_step, alpha_gap = alphas(frozen, state, pack, free_u, hover_u, (result.char_consumption_free_kg_s, result.char_consumption_hover_kg_s))
        eject = np.asarray(frozen.k_auf_per_s[0] * state.bed_char_kg[0], float)
        weights = [float(item) for item in eject]
        inventory = float(state.freeboard_char_free_kg.sum() + state.freeboard_char_hover_kg.sum())
        built = run_tracer(frozen, state, pack, alpha_f, alpha_h, q_step, eject, molar)
        if built["status"] != "OK" or "matrix" not in built:
            payload.update(tracer_A={"status": built["status"], "issues": built.get("issues", []), "domain": built.get("domain", [])}, gates={"status": "FAIL"}); _dump(payload); _die(1, "GATES_FAILED=operator")
        mass = np.array([float((state.freeboard_char_hover_kg if phase else state.freeboard_char_free_kg)[cell, klass]) for cell, klass, phase in built["slots_index"]])
        model = [next(slot.index for slot in result.slots if slot.zone == "freeboard" and slot.kind == "char" and slot.balance_index == cell and slot.size_class == klass and slot.phase == ("hover" if phase else "free")) for cell, klass, phase in built["slots_index"]]
        model = np.array([float(result.values[index]) for index in model])
        rebuilt = built["full_source"] - built["matrix"] @ mass
        rows = carbon_rows(frozen, state, pack, alpha_f, alpha_h, q_step, molar)
        gaps = [_gap("slot residual", rebuilt[i] - model[i], m_ref) for i in range(model.size)]
        for mine, old in zip(rows, _load(T43)["freeboard_by_class"]):
            for key in ("up_kg_s", "back_kg_s", "top_mol_s", "gen_mol_s", "cons_mol_s", "mig_in_mol_s", "mig_out_mol_s"):
                gaps.append(_gap(f"T43 k={mine['k']} {key}", mine[key] - old[key], m_ref if key.endswith("kg_s") else m_ref / molar))
        for mine, old in zip(rows, t44["carbon"]):
            gaps.append(_gap(f"T44 drift k={mine['k']}", mine["drift_kg_s"] - old["drift_kg_s"], m_ref))
        solved_full = built["solved"][:, -1]
        gaps.extend(closure_gaps(_guard(built, m_ref, inventory), m_ref, inventory))
        gaps.append(_gap("L(m_solve-m_A)-r_A", float(np.max(np.abs(built["matrix"] @ (solved_full - mass) - model))), m_ref))
        gaps.append(_gap("alpha vs consumption", alpha_gap, m_ref))
        for row in (*base_fates, *alt_fates):
            gaps.append(_gap(f"full k={row['k']}", row["full_sum"] - 1.0, 1.0))
            gaps.append(_gap(f"launched k={row['k']}", row["launched_sum"] - 1.0, 1.0))
        if slip_gap > GATE:
            gaps.append(_gap("slip", slip_gap, 1.0))
        worst = max(gaps, key=lambda item: item["norm"])
        gates = {"limit": GATE, "worst": worst, "status": "OK" if worst["norm"] <= GATE else "FAIL", "alpha_gap_kg_s": alpha_gap, "slip_rel": slip_gap}
        a_public = _public(built)
        payload.update(gates=gates, carbon=rows, groups_default={"A": weighted(base_fates, weights, [2, 3]), "S17": weighted(alt_fates, weights, [2, 3])},
                       tracer_A=a_public, tracer_A_closure=built.get("closure"), snapshot_slot_residual_max_kg_s=float(np.max(np.abs(model))),
                       tracer_match_max_kg_s=float(np.max(np.abs(rebuilt - model))),
                       snapshot_vs_steady_inventory_kg=float(np.max(np.abs(built["full"]["free"] - state.freeboard_char_free_kg) + np.abs(built["full"]["hover"] - state.freeboard_char_hover_kg))),
                       roundoff_floor_kg=ROUND)
        if gates["status"] != "OK" or built.get("status") == "FAIL":
            _dump(payload); _die(1, "GATES_FAILED=baseline")
        alt_u, alt_h = slips(alt_books, alt_pack, column, frozen.diameter_m)
        alt_alpha = alphas(frozen, state, alt_pack, alt_u, alt_h)
        alt = _guard(run_tracer(frozen, state, alt_pack, *alt_alpha[:3], eject, molar), m_ref, inventory)
        alt_public = _public(alt)
        payload["tracer_S17"] = alt_public
        payload["tracer_S17_closure"] = alt.get("closure")
        if alt.get("status") == "FAIL":
            payload["gates"] = {"status": "FAIL", "worst": alt["closure"]["worst"]}
            _dump(payload); _die(1, "GATES_FAILED=closure")
        signal.alarm(0)
        default_row = charge(data, "default", time.monotonic() - stage_t, "OK")
        payload["stages"]["default"] = {"status": default_row["status"], "seconds": default_row["seconds"], "samples": [48, 8, 8]}
        if default_row["status"] != "OK": _dump(payload); _die(1, "TIMEOUT")
        pairs = {}
        for name, counts in (("d16", (48, 16, 16)), ("v96", (96, 8, 8))):
            stage_name = name
            def work(counts=counts):
                b1, d1 = load_books(column, bounds, case.solver, "ghost_bubble", *counts, inputs, only=(2, 3))
                b2, _d2 = load_books(column, bounds, case.solver, "superficial", *counts, inputs, only=(2, 3))
                pair = _pair(b1, b2, d1, frozen, state, column, eject, molar, m_ref, inventory)
                if pair.get("pack_A") is not None:
                    pair["coef_shift_k34"] = {"A": _coef_shift(pack, pair.pop("pack_A")), "S17": _coef_shift(alt_pack, pair.pop("pack_S17"))}
                if pair.get("fates_A"):
                    pair["capture"] = {"A": [row["capture_cells_trajectory"] for row in pair["fates_A"][2:4]], "S17": [row["capture_cells_trajectory"] for row in pair["fates_S17"][2:4]]}
                return pair
            res = _timed(data, name, work)
            if res.get("skipped"):
                payload["stages"][name] = {"status": "TIMEOUT", "seconds": res["seconds"], "samples": list(counts)}
                if res.get("timed_out"): raise _Timeout()
                continue
            row, pair = res["stage"], res["value"]
            payload["stages"][name] = {"status": row["status"], "seconds": row["seconds"], "samples": list(counts)}
            if row["status"] != "OK": raise _Timeout()
            if pair.get("status") == "FAIL":
                payload["gates"] = {"status": "FAIL", "worst": (pair.get("closure") or {}).get("A", {}).get("worst") or (pair.get("closure") or {}).get("S17", {}).get("worst")}
                payload["pairs_partial"] = {name: {"status": "FAIL", "closure": pair.get("closure")}}; _dump(payload); _die(1, "GATES_FAILED=closure")
            for rows in (pair.get("fates_A") or [], pair.get("fates_S17") or []):
                for row in rows:
                    if abs(row["full_sum"] - 1.0) > GATE or abs(row["launched_sum"] - 1.0) > GATE:
                        payload["gates"]["status"] = "FAIL"
                        payload["gates"]["worst"] = _gap(f"{name} shares k={row['k']}", row["launched_sum"] - 1.0, 1.0)
                        _dump(payload); _die(1, "GATES_FAILED=shares")
            pairs[name] = pair
        payload["pairs_closure"] = {name: item.get("closure") for name, item in pairs.items()}
        payload["comparison"] = _compare(default, pairs, weights, alt_public, a_public, m_ref)
        payload["comparison"]["coef_shift_k34"] = {name: item.get("coef_shift_k34") for name, item in pairs.items()}
        payload["comparison"]["capture_k34"] = {name: item.get("capture") for name, item in pairs.items()}
        if payload["comparison"].get("balance_gate") != "OK":
            payload["gates"] = {"status": "FAIL", "worst": payload["comparison"]["balance_gaps"][0]}; _dump(payload); _die(1, "GATES_FAILED=balance")
        _dump(payload)
        print(json.dumps({"gate": gates["worst"]["norm"], "direction": payload["comparison"]["top_direction"], "s17": alt_public["status"]}, ensure_ascii=False))
    except _Timeout:
        signal.alarm(0)
        if stage_name not in payload["stages"]:
            timed = charge(data, stage_name, time.monotonic() - stage_t, "TIMEOUT")
            payload["stages"][stage_name] = {"status": "TIMEOUT", "seconds": timed["seconds"]}
        payload["timeout"] = "已停下。过门阶段保留，缺的加密配对记未定。累计耗时不因重启清零。"
        if payload.get("gates", {}).get("status") == "OK":
            try:
                payload["comparison"] = _compare(default, pairs, weights, alt_public, a_public, m_ref)
            except NameError:
                payload["comparison"] = {"top_direction": "未定", "channels": {}, "tops": []}
            _dump(payload)
            print("TIMEOUT")
            raise SystemExit(0)
        payload["gates"] = {**payload.get("gates", {}), "status": "TIMEOUT"}
        _dump(payload); _die(1, "TIMEOUT")
    finally:
        signal.alarm(0)
if __name__ == "__main__":
    main()
