"""T44 只读审计。一次 evaluate_residual(ledger=True)，零次全炉求解。原配置与 S17 共用 300 s。任意 cwd。"""
from __future__ import annotations

import hashlib
import json
import pickle
import signal
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.freeboard.accounting import account_freeboard, within_class_samples  # noqa: E402
from hamel.freeboard.ejection import ejection_velocity_samples  # noqa: E402
from hamel.freeboard.motion import cell_mean_velocity, terminal_settling_velocity  # noqa: E402
from hamel.freeboard.transport import ghost_bubble_velocity, superficial_velocity  # noqa: E402
from hamel.kinetics.heterogeneous import (  # noqa: E402
    r2_steam_gasification_rate, r3_boudouard_rate, r4_hydrogasification_rate,
)
from hamel.properties import gas_constant_j_mol_k  # noqa: E402
from hamel.properties.data import GAS_SPECIES, atomic_weight  # noqa: E402
from hamel.solver.driver import _blocks, _references, block_ratios  # noqa: E402
from hamel.solver.precalc import _class_window, _transport  # noqa: E402
from hamel.solver.residual import _phase_point, evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402

OUT = Path(__file__).resolve().parent / "ledger.json"
SNAP = ROOT / ".scratch" / "t35" / "1x"
CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
T43 = ROOT / "reports" / "t43-bed-r2-char-residence-audit" / "ledger.json"
T40 = ROOT / "reports" / "t40-s14-hover-cold-start" / "ledger.json"
FILES = ("state.npz", "frozen.pkl", "run.json")
EXPECT = {
    "state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
    "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
    "run.json": "2ec5275754f3e9f7f510e6f3ae927f4b73fe8ce32ba2e7449c6296e4a75a0e11",
    "vtt_pressurized.json": "0cf281c96dcc9c1a1ed886c1ffbe34fc0949eeee09ed3fbcecad64492d5ce852",
}
NEED = (
    "edges_m", "volume_flow_m3_s", "edge_diameter_m", "rho_g", "mu_g",
    "bubble_m_s", "bubble_diameter_m", "rho_p", "phi_s", "diameter_m",
)
COEF = (("a_f", "a_free_per_s"), ("b_f", "b_free_per_s"), ("c_up", "c_up_per_s"), ("c_down", "c_down_per_s"))
GATE = 1.0e-10
IDX = {name: i for i, name in enumerate(GAS_SPECIES)}

def _die(code: int, token: str) -> None:
    print(token)
    raise SystemExit(code)

def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "MISSING"

def _dump(payload: dict) -> None:
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))

def verify() -> dict:
    got = {name: _sha(SNAP / name) for name in FILES}
    got["vtt_pressurized.json"] = _sha(CASE)
    bad = [name for name in EXPECT if got[name] != EXPECT[name]]
    return {"dir": ".scratch/t35/1x", "case": "data/cases/vtt_pressurized.json", "files": got, "expected": EXPECT, "mismatch": bad, "status": "OK" if not bad else "MISSING"}

def close_shares(returned: float, captured: float, elutriated: float, direct: float) -> dict:
    """全样本 R/H/E 含 D；已发射样本用 (R−D)/(1−D)、H/(1−D)、E/(1−D)。"""
    launched = 1.0 - direct
    full = (returned, captured, elutriated)
    scaled = tuple((item - (direct if i == 0 else 0.0)) / launched for i, item in enumerate(full))
    keys = ("R", "H", "E")
    return {
        "D": direct, "full": dict(zip(keys, full)), "launched": dict(zip(keys, scaled)),
        "full_sum": float(sum(full)), "launched_sum": float(sum(scaled)),
    }

def _rel_gate(new: float, old: float) -> float:
    return abs(new - old) / max(1.0, abs(old))

def _rel_pair(new: float, old: float) -> float:
    scale = max(abs(new), abs(old))
    return 0.0 if scale == 0.0 else abs(new - old) / scale

def _velocity(column: dict, mode: str):
    edges, diameters, flows = column["edges_m"], column["edge_diameter_m"], column["volume_flow_m3_s"]
    bubble, width = float(column["bubble_m_s"]), float(column["bubble_diameter_m"])

    def speed(cell, height, mode=mode):
        if mode == "superficial":
            return superficial_velocity(cell, height, edges, diameters, flows)
        return ghost_bubble_velocity(cell, height, edges, diameters, flows, bubble, width)

    return speed

def _books(column: dict, bounds, solver, mode: str):
    speed = _velocity(column, mode)
    samples_n = int(solver.freeboard_ejection_samples)
    speeds, shares, direct = ejection_velocity_samples(float(column["bubble_m_s"]), samples_n)
    diameters = np.asarray(column["diameter_m"], dtype=float)
    holder = SimpleNamespace(diameters_m=diameters)
    books = []
    for klass, diameter in enumerate(diameters):
        lower, upper = float(bounds[klass]), float(bounds[klass + 1])
        books.append(account_freeboard(
            column["edges_m"], speed, column["rho_g"], column["mu_g"], float(diameter),
            float(column["rho_p"]), float(column["phi_s"]), speeds, shares, direct, solver,
            samples=within_class_samples(lower, upper),
            class_window=_class_window(holder, klass, lower, upper), first_class=klass == 0,
        ))
    return books, float(direct), speed

def _peak(values, base, field: str) -> dict:
    gap, where = 0.0, {"field": field, "balance_cell": 0, "k": 1, "replay": 0.0, "frozen": 0.0}
    for cell, klass in np.ndindex(np.shape(base)):
        rel = _rel_gate(float(values[cell, klass]), float(base[cell, klass]))
        if rel >= gap:
            gap = rel
            where = {"field": field, "balance_cell": int(cell), "k": int(klass) + 1, "replay": float(values[cell, klass]), "frozen": float(base[cell, klass])}
    return {"rel": gap, **where}

def _align(books, frozen) -> dict:
    """轨迹格从床面向上，衡算格从炉顶向下。系数按 |Δ|/max(1, |原值|)，掩码须逐位一致。"""
    packed, hover, absent = _transport(tuple(books))
    arrays, drift = packed[2], packed[6]
    pairs = [(arrays[name], getattr(frozen, attr), attr) for name, attr in COEF]
    pairs += [
        (packed[3], frozen.theta_up, "theta_up"), (packed[4], frozen.theta_down, "theta_down"),
        (drift["drift_hover_per_s"], frozen.drift_hover_per_s, "drift_hover_per_s"),
        (drift["drift_free_per_s"], frozen.drift_free_per_s, "drift_free_per_s"),
        (packed[7], frozen.migration_mu_per_s, "migration_mu_per_s"),
    ]
    rows = [_peak(values, base, field) for values, base, field in pairs]
    worst = max(row["rel"] for row in rows)
    n_free = len(books[0].cells)
    crossed = []
    for klass, book in enumerate(books):
        raw = book.cells[0].b_f
        expect = 0.0 if raw is None else float(raw)
        if float(arrays["b_f"][n_free - 1, klass]) != expect:
            crossed.append({"k": klass + 1, "trajectory_cell": 0, "balance_cell": n_free - 1, "field": "b_f"})
    masks = {
        "hover": bool(np.array_equal(hover, np.asarray(frozen.hover))),
        "free_absent": bool(np.array_equal(absent, np.asarray(frozen.free_absent))),
        "ejection_to_hover_zero": bool(np.all(np.asarray(frozen.ejection_to_hover) == 0.0)),
        "ejection_to_free_one": bool(np.all(np.asarray(frozen.ejection_to_free) == 1.0)),
    }
    ok = worst <= GATE and all(masks.values()) and not crossed
    return {"worst_rel": worst, "rows": rows, "masks": masks, "index_mismatch": crossed, "status": "OK" if ok else "FAIL"}

def _profile(column, speed, diameters) -> dict:
    edges = column["edges_m"]
    gas = [float(cell_mean_velocity(speed, i, float(edges[i]), float(edges[i + 1]))) for i in range(len(edges) - 1)]
    settling = []
    for diameter in diameters:
        settling.append([float(terminal_settling_velocity(
            float(column["rho_g"][i]), float(column["mu_g"][i]), float(diameter), float(column["rho_p"]), float(column["phi_s"]),
        )) for i in range(len(gas))])
    return {"u_g_m_s": gas, "v_t_m_s": settling}

def _fates(books, direct: float) -> list:
    rows = []
    for klass, book in enumerate(books):
        closed = close_shares(float(book.return_share), float(book.capture_share), float(book.elutriation_share), direct)
        rows.append({
            "k": klass + 1, "D": direct, "ejection_free": float(book.ejection_free), "ejection_hover": float(book.ejection_hover),
            "capture_cells_trajectory": [int(cell) for cell in book.capture_cells],
            "stable_heights_m": [float(height) for height in book.stable_heights_m], **closed,
        })
    return rows

def _reactions(frozen, state, result, molar: float) -> list:
    """R2–R4 按格子气温重算；R1 碳是总消耗减去这三项，与 T43 床区同一减法。"""
    rows = []
    for klass in range(frozen.n_class):
        acc = {"R2": 0.0, "R3": 0.0, "R4": 0.0}
        diameter, rho = float(frozen.diameter_m[klass]), float(frozen.rho_p_kg_m3)
        for cell in range(frozen.n_freeboard):
            fraction, conc, *_rest = _phase_point(state.freeboard_gas_mol_s[cell], state.freeboard_temperature_k[cell], frozen.freeboard_pressure_pa[cell])
            temp, pres = float(state.freeboard_temperature_k[cell]), float(frozen.freeboard_pressure_pa[cell])
            gas_r = gas_constant_j_mol_k()
            for mass in (float(state.freeboard_char_free_kg[cell, klass]), float(state.freeboard_char_hover_kg[cell, klass])):
                if mass == 0.0:
                    continue
                acc["R2"] += float(r2_steam_gasification_rate(mass, rho, diameter, float(conc[IDX["H2O"]]), temp).extent_mol_s)
                acc["R3"] += float(r3_boudouard_rate(mass, molar, float(fraction[IDX["CO2"]]) * pres, float(fraction[IDX["CO"]]) * pres, temp, gas_r).extent_mol_s)
                acc["R4"] += float(r4_hydrogasification_rate(mass, rho, diameter, float(conc[IDX["H2"]]), temp).extent_mol_s)
        cons = float(result.char_consumption_free_kg_s[:, klass].sum() + result.char_consumption_hover_kg_s[:, klass].sum()) / molar
        acc["R1"] = cons - acc["R2"] - acc["R3"] - acc["R4"]
        acc["cons"] = cons
        rows.append(acc)
    return rows

def _carbon(frozen, state, result, molar: float) -> list:
    """自由空间逐级：抛出 − 回落 + 生成 − 消耗 + 迁入 − 迁出 − 炉顶带出。悬停库存用 kg。"""
    bottom = frozen.n_freeboard - 1
    slots = np.zeros(frozen.n_class)
    for slot in result.slots:
        if slot.zone == "freeboard" and slot.kind == "char":
            slots[slot.size_class] += float(result.values[slot.index])
    rates = _reactions(frozen, state, result, molar)
    rows = []
    for klass in range(frozen.n_class):
        gen = float(frozen.char_gen_free_kg_s[:, klass].sum() + frozen.char_gen_hover_kg_s[:, klass].sum())
        cons = float(result.char_consumption_free_kg_s[:, klass].sum() + result.char_consumption_hover_kg_s[:, klass].sum())
        mout = float(result.char_migration_free_kg_s[:, klass].sum() + result.char_migration_hover_kg_s[:, klass].sum())
        min_ = 0.0 if klass + 1 == frozen.n_class else float(result.char_migration_free_kg_s[:, klass + 1].sum() + result.char_migration_hover_kg_s[:, klass + 1].sum())
        eject = float(frozen.k_auf_per_s[0] * state.bed_char_kg[0, klass])
        back = float(frozen.b_free_per_s[bottom, klass] * state.freeboard_char_free_kg[bottom, klass])
        top = float(frozen.a_free_per_s[0, klass] * state.freeboard_char_free_kg[0, klass])
        capture = float(np.sum((frozen.c_up_per_s[:, klass] + frozen.c_down_per_s[:, klass]) * state.freeboard_char_free_kg[:, klass]))
        drift = float(np.sum((frozen.drift_hover_per_s[:, klass] + frozen.drift_free_per_s[:, klass]) * state.freeboard_char_hover_kg[:, klass]))
        residual = (eject - back) + gen - cons - mout + min_ - top
        rows.append({
            "k": klass + 1, "up_kg_s": eject, "back_kg_s": back, "net_kg_s": eject - back,
            "gen_mol_s": gen / molar, "cons_mol_s": cons / molar, "R1_mol_s": rates[klass]["R1"],
            "R2_mol_s": rates[klass]["R2"], "R3_mol_s": rates[klass]["R3"], "R4_mol_s": rates[klass]["R4"],
            "mig_in_mol_s": min_ / molar, "mig_out_mol_s": mout / molar, "top_mol_s": top / molar, "top_kg_s": top,
            "hover_kg": float(state.freeboard_char_hover_kg[:, klass].sum()),
            "capture_kg_s": capture, "drift_kg_s": drift,
            "residual_kg_s": residual, "slot_kg_s": float(slots[klass]),
        })
    return rows

def _weighted(fates, carbon, indexes) -> dict:
    weight = np.array([carbon[i]["up_kg_s"] for i in indexes], dtype=float)
    total = float(weight.sum())
    out = {}
    for label in ("R", "H", "E"):
        values = np.array([fates[i]["launched"][label] for i in indexes], dtype=float)
        out[label] = None if total <= 0.0 else float(np.dot(weight, values) / total)
    out["ejected_char_kg_s"] = total
    return out

def _s17_class(base_books, alt_books, refine_rows) -> list:
    rows = []
    for klass, (base, alt, refine) in enumerate(zip(base_books, alt_books, refine_rows)):
        worst = 0.0
        for cell, (left, right) in enumerate(zip(base.cells, alt.cells)):
            for name in ("a_f", "b_f", "c_up", "c_down"):
                a, b = getattr(left, name), getattr(right, name)
                if a is None and b is None:
                    continue
                if a is None or b is None:
                    worst = max(worst, 1.0)
                    continue
                worst = max(worst, _rel_pair(float(a), float(b)))
        ref = float(refine["relative_change"])
        met = bool(refine["met"])
        close = worst <= 1.0e-4 if met else worst <= 10.0 * max(ref, 1.0e-4)
        rows.append({"k": klass + 1, "refinement_relative": ref, "refinement_met": met, "s17_coefficient_relative": worst, "resolution": "未定" if close else "可分辨"})
    return rows

def _t40(molar: float) -> dict:
    carbon = _load(T40)["carbon"]

    def part(block, key):
        return float(block["total"][key]) / molar

    ordinary = part(carbon["HOT"], "entrained_char_kg_s") - part(carbon["A"], "entrained_char_kg_s")
    redirected = part(carbon["HOT"], "redirect_char_kg_s") - part(carbon["A"], "redirect_char_kg_s")
    return {
        "ordinary_top_delta_mol_s": ordinary, "redirect_delta_mol_s": redirected,
        "A_top_mol_s": float(carbon["A"]["total"]["total_char_mol_c_s"]),
        "C_top_mol_s": float(carbon["HOT"]["total"]["total_char_mol_c_s"]),
        "note": "只读 T40 账本 carbon.HOT（闭合 C）。这次去悬停不是新的求解。",
    }

def _gates(carbon, fates, align, ratios, run, t43_rows, m_ref) -> dict:
    gaps = []

    def add(where, diff, scale):
        gaps.append({"where": where, "diff": float(diff), "scale": float(scale), "norm": abs(float(diff)) / float(scale)})

    for row in carbon:
        add(f"free class {row['k']} rebuilt-slot", row["residual_kg_s"] - row["slot_kg_s"], m_ref)
    for mine, old in zip(carbon, t43_rows):
        for key in ("up_kg_s", "back_kg_s", "top_mol_s", "gen_mol_s", "cons_mol_s", "mig_in_mol_s", "mig_out_mol_s"):
            add(f"T43 k={mine['k']} {key}", mine[key] - old[key], m_ref if key.endswith("kg_s") else 1.0)
    for row in fates:
        add(f"full shares k={row['k']}", row["full_sum"] - 1.0, 1.0)
        add(f"launched shares k={row['k']}", row["launched_sum"] - 1.0, 1.0)
    blocks = {}
    for name in ("gas", "solid", "energy"):
        blocks[name] = {"replay": float(ratios[name]), "run_json": float(run["ratios"][name]), "exact": ratios[name] == run["ratios"][name]}
        add(f"block {name}", 0.0 if blocks[name]["exact"] else ratios[name] - run["ratios"][name], 1.0)
    add("coefficient alignment", align["worst_rel"], 1.0)
    if align["status"] != "OK":
        gaps.append({"where": "masks or index", "diff": 1.0, "scale": 1.0, "norm": 1.0})
    worst = max(gaps, key=lambda item: item["norm"])
    return {"limit": GATE, "worst": worst, "blocks": blocks, "status": "OK" if worst["norm"] <= GATE else "FAIL"}

def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_a: _die(1, "TIMEOUT 300 s"))
    signal.alarm(300)
    checked = verify()
    if checked["status"] != "OK":
        _dump({"task": "T44", "verification": checked, "gates": {"status": "BLOCKED_MISSING_SNAPSHOT"}})
        _die(2, "BLOCKED_MISSING_SNAPSHOT")
    column = _load(SNAP / "run.json")["diagnostics"]["trajectory"]
    missing = [name for name in NEED if name not in column]
    bounds = _load(CASE)["cases"]["1"]["fuel_size_class_bounds"]["value"]
    if missing or len(column["diameter_m"]) != 7 or len(bounds) != 8:
        _dump({"task": "T44", "verification": checked, "inputs": {"missing": missing, "bounds": len(bounds)}, "gates": {"status": "FAIL"}})
        _die(1, "GATES_FAILED=inputs")
    solver = assemble_case(CASE, "1").solver
    physical = assemble_case(CASE, "1").physical
    n_ref, m_ref, q_ref = (float(value) for value in _references(physical))
    vector = np.load(SNAP / "state.npz")["x"]
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes())
    run = _load(SNAP / "run.json")
    result = evaluate_residual(vector, frozen, ledger=True)
    state = unpack_state(vector, frozen)
    molar = float(atomic_weight("C")) * 1.0e-3
    books, direct, speed = _books(column, bounds, solver, "ghost_bubble")
    align = _align(books, frozen)
    fates = _fates(books, direct)
    carbon = _carbon(frozen, state, result, molar)
    ratios = block_ratios(result.values, _blocks(frozen, n_ref, m_ref, q_ref))
    t43 = _load(T43)
    gates = _gates(carbon, fates, align, ratios, run, t43["freeboard_by_class"], m_ref)
    profile = _profile(column, speed, column["diameter_m"])
    groups = {"k3-4": _weighted(fates, carbon, [2, 3]), "k5-7": _weighted(fates, carbon, [4, 5, 6])}
    payload = {
        "task": "T44", "snapshot": ".scratch/t35/1x", "evaluations": 1, "full_furnace_solves": 0,
        "verification": checked, "references": {"n_ref_mol_s": n_ref, "m_ref_kg_s": m_ref, "q_ref_w": q_ref},
        "index_map": [{"trajectory_cell": i, "balance_cell": frozen.n_freeboard - 1 - i, "z_low_m": float(column["edges_m"][i]), "z_high_m": float(column["edges_m"][i + 1])} for i in range(frozen.n_freeboard)],
        "direct_return_share": direct, "alignment": align, "profile": profile,
        "fates": fates, "groups_launched_mass_weighted": groups, "carbon": carbon,
        "t40_C": _t40(molar), "gates": gates,
        "blocks": {"recomputed": {name: float(ratios[name]) for name in ("gas", "solid", "energy")}, "run_json": run["ratios"], "solver_residual_not_reconstruction": True},
    }
    if gates["status"] != "OK":
        _dump(payload)
        _die(1, "GATES_FAILED=alignment")
    alt, _direct_s17, _speed_s17 = _books(column, bounds, solver, "superficial")
    refine = run["diagnostics"]["refinement"]["trajectory"]["rows"]
    s17_rows = _s17_class(books, alt, refine)
    s17_fates = _fates(alt, direct)
    payload["s17"] = {
        "change": "轨迹气速改为逐格表观气速；其余输入冻结。ADR 0048 第 3 项。",
        "classes": s17_rows, "fates": s17_fates,
        "groups": {"k3-4": _weighted(s17_fates, carbon, [2, 3]), "k5-7": _weighted(s17_fates, carbon, [4, 5, 6])},
        "top_carbon_increment": "未定",
        "refinement_gate": refine and {"relative_change": run["diagnostics"]["refinement"]["trajectory"]["relative_change"], "met": run["diagnostics"]["refinement"]["trajectory"]["met"]},
    }
    for row in s17_fates:
        if abs(row["full_sum"] - 1.0) > GATE or abs(row["launched_sum"] - 1.0) > GATE:
            payload["gates"]["status"] = "FAIL"
    _dump(payload)
    print(json.dumps({"direct": direct, "align": align["worst_rel"], "gate": gates["worst"], "s17": s17_rows}, ensure_ascii=False))
    if payload["gates"]["status"] != "OK":
        _die(1, "GATES_FAILED=s17_shares")

if __name__ == "__main__":
    main()
