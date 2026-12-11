"""T37 离线复算：R2 逐粒级与四因子分解、冻结态温度探针、床区焦炭控制体、free 5→0 双态焦炭与灰、逐格水账与 R8 方向。硬超时 300 s，不重解。"""
from __future__ import annotations
import hashlib, json, math, pickle, signal, subprocess, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402
import hamel.solver.residual as residual_mod  # noqa: E402
from hamel.kinetics import r2_steam_gasification_rate, r8_equilibrium_constant  # noqa: E402
from hamel.properties import chemical_potential_j_mol, gas_constant_j_mol_k  # noqa: E402
from hamel.properties.data import GAS_SPECIES  # noqa: E402
from hamel.solver.residual import _particle_k, _phase_point, bed_ash_by_class, evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402
SCRATCH, OUT = ROOT / ".scratch", Path(__file__).resolve().parent / "ledger.json"
SNAPS = {"t31": SCRATCH / "t31", "t35": SCRATCH / "t35/jump/2", "t36": SCRATCH / "t36/intermediate/1.5"}
LEDGERS = {"t31": "reports/t33-bed-to-secondary-audit/ledger.json", "t35": "reports/t35-bed-exchange-coupled-diagnostic/ledger.json",
           "t36": "reports/t36-wall-heat-loss-split-diagnostic/ledger.json"}
FILES, I = ("state.npz", "frozen.pkl", "run.json"), {n: i for i, n in enumerate(GAS_SPECIES)}
W, O2, R_G, _CAP = I["H2O"], I["O2"], gas_constant_j_mol_k(), {}
_ASHES = residual_mod._Context.ashes
def _capture(self):
    _CAP.update({k: getattr(self, k).copy() for k in ("ash_release_free", "ash_release_hover", "ash_migration_free", "ash_migration_hover", "ash_drift", "ash_drift_hover", "char_drift", "char_drift_hover")})
    return _ASHES(self)
residual_mod._Context.ashes = _capture
_seg = lambda zone, cell: ("bed_7" if cell == 7 else "bed_6..0") if zone == "bed" else {7: "free_7", 6: "free_6"}.get(cell, "free_5..0")
def _files(name):
    present = {f: hashlib.sha256((SNAPS[name] / f).read_bytes()).hexdigest() for f in FILES if (SNAPS[name] / f).is_file()}
    return present, [f for f in FILES if f not in present]
def _load(name):
    path, frozen = SNAPS[name], pickle.load((SNAPS[name] / "frozen.pkl").open("rb"))
    vector = np.load(path / "state.npz")["x"]
    _CAP.clear()
    result = evaluate_residual(vector, frozen, ledger=True)
    return {"frozen": frozen, "state": unpack_state(vector, frozen), "result": result, "captured": {k: v.copy() for k, v in _CAP.items()}, "run": json.loads((path / "run.json").read_text(encoding="utf-8")), "sha256": {f: hashlib.sha256((path / f).read_bytes()).hexdigest() for f in FILES}}
def _gate(gaps, label, diff, scale):
    gaps.append({"where": label, "diff": float(diff), "scale": float(scale), "norm": abs(float(diff)) / float(scale)})
def _lmdi(a, b):
    zero = {"M_C": 0.0, "a_bar": 0.0, "T": 0.0, "c": 0.0}
    if a["r"] == 0.0 and b["r"] == 0.0:
        return {**zero, "zero_shift": 0.0, "delta": 0.0, "reason": "两端进度皆为零"}
    if a["r"] == 0.0 or b["r"] == 0.0:
        return {**zero, "zero_shift": b["r"] - a["r"], "delta": b["r"] - a["r"], "reason": "单端为零：整项差记入零值转换项"}
    same = a["r"] == b["r"]
    weight = a["r"] if same else (b["r"] - a["r"]) / (math.log(b["r"]) - math.log(a["r"]))
    item = {"M_C": weight * math.log(b["M_C"] / a["M_C"]), "a_bar": weight * math.log(b["a_bar"] / a["a_bar"]), "T": weight * math.log(b["k"] / a["k"]),
            "c": weight * math.log(b["c"] / a["c"]), "zero_shift": 0.0, "delta": b["r"] - a["r"], "reason": "两端速率同值：L(r,r)=r" if same else "两端为正，LMDI"}
    item["a_mass"], item["a_rho"] = weight * math.log(b["S"] / a["S"]), weight * math.log(a["rho"] / b["rho"])
    item["c_y"], item["c_P"], item["c_T"] = weight * math.log(b["y"] / a["y"]), weight * math.log(b["P"] / a["P"]), -weight * math.log(b["T"] / a["T"])
    return item
def _r2_classes(frozen, state, result):
    booked, rows = {}, {}
    for rec in result.ledger:
        if rec["reaction"] == "R2":
            key = (rec["zone"], int(rec["cell"]), rec["phase"]); booked[key] = booked.get(key, 0.0) - float(rec["q"].get("H2O", 0.0))
    points = [(("bed", c, "suspension"), state.bed_char_kg[c], state.bed_gas_mol_s[c, 0], float(state.bed_temperature_k[c]), float(frozen.bed_pressure_pa[c]), np.ones(frozen.n_class, bool)) for c in range(frozen.n_bed)]
    for c in range(frozen.n_freeboard):
        for hover in (False, True):
            points.append((("freeboard", c, "hover" if hover else "free"), state.freeboard_char_hover_kg[c] if hover else state.freeboard_char_free_kg[c],
                           state.freeboard_gas_mol_s[c], float(state.freeboard_temperature_k[c]), float(frozen.freeboard_pressure_pa[c]), frozen.hover[c] if hover else ~frozen.free_absent[c]))
    for key, mass, flow, temperature, pressure, mask in points:
        _y, c, *_ = _phase_point(flow, temperature, pressure)
        ext = [r2_steam_gasification_rate(float(mass[k]), frozen.rho_p_kg_m3, float(d), float(c[W]), temperature).extent_mol_s if mask[k] else 0.0 for k, d in enumerate(frozen.diameter_m)]
        total = sum(ext)
        rows[f"{key[0]}{key[1]}_{key[2]}"] = {"zone": key[0], "cell": key[1], "phase": key[2], "T_K": temperature, "P_Pa": pressure, "C_H2O_mol_m3": float(c[W]),
            "k_m_s": 3.42 * temperature * math.exp(-15_600.0 / temperature), "rho_P_kg_m3": frozen.rho_p_kg_m3, "d_m": frozen.diameter_m.tolist(), "active": mask.tolist(),
            "stock_kg": mass.tolist(), "area_m2": [6.0 * float(mass[k]) / (frozen.rho_p_kg_m3 * float(d)) if mask[k] else 0.0 for k, d in enumerate(frozen.diameter_m)], "extent_mol_s": ext,
            "share": [v / total if total else 0.0 for v in ext], "total_extent_mol_s": total, "ledger_extent_mol_s": booked.get(key, 0.0)}
    return rows
def _probe(frozen, state, base):
    rows = []
    for zone, count in (("bed", frozen.n_bed), ("freeboard", frozen.n_freeboard)):
        for cell in range(count):
            temperature = float(state.bed_temperature_k[cell] if zone == "bed" else state.freeboard_temperature_k[cell]); pressure = float(frozen.bed_pressure_pa[cell] if zone == "bed" else frozen.freeboard_pressure_pa[cell])
            flow = state.bed_gas_mol_s[cell, 0] if zone == "bed" else state.freeboard_gas_mol_s[cell]
            _y, c, fractions, mu, rho = _phase_point(flow, temperature, pressure)
            states = (((None, state.bed_char_kg[cell], np.ones(frozen.n_class, bool)),) if zone == "bed" else ((False, state.freeboard_char_free_kg[cell], ~frozen.free_absent[cell]), (True, state.freeboard_char_hover_kg[cell], frozen.hover[cell])))
            for phase, mass, mask in states:
                key = (zone, cell, "suspension") if zone == "bed" else (zone, cell, "hover" if phase else "free")
                for k, d in enumerate(frozen.diameter_m):
                    if key not in base or not mask[k]:
                        continue
                    velocity = float(frozen.u_r_bed_m_s[cell]) if zone == "bed" else float(frozen.u_r_hover_m_s[cell, k] if phase else frozen.u_r_freeboard_m_s[cell, k])
                    tp = _particle_k(float(d), temperature, pressure, velocity, c, fractions, mu, rho, frozen)
                    ratio = (3.42 * tp * math.exp(-15_600.0 / tp)) / base[key]["k"]
                    rows.append({"zone": zone, "cell": cell, "phase": key[2], "k": k + 1, "T_cell_K": temperature, "T_P_K": tp, "dT_P_minus_cell_K": tp - temperature,
                                 "C_O2_mol_m3": float(c[O2]), "k_ratio": ratio, "delta_extent_mol_s": (ratio - 1.0) * 6.0 * float(mass[k]) / (frozen.rho_p_kg_m3 * float(d)) * float(c[W]) * base[key]["k"]})
    return rows
def _balance(frozen, state, result, cap, m_inert, kind):
    """kind='char'|'ash'：逐格逐粒级双态收支；返回 (逐格行, free 残差, hover 残差)。"""
    nf, nc, rows = frozen.n_freeboard, frozen.n_class, {}
    own_f, own_h = (result.char_consumption_free_kg_s, result.char_consumption_hover_kg_s) if kind == "char" else (cap["ash_release_free"], cap["ash_release_hover"])
    mig_f, mig_h = (result.char_migration_free_kg_s, result.char_migration_hover_kg_s) if kind == "char" else (cap["ash_migration_free"], cap["ash_migration_hover"]); drift, drift_h = (cap["char_drift"], cap["char_drift_hover"]) if kind == "char" else (cap["ash_drift"], cap["ash_drift_hover"])
    stock_f, stock_h = (state.freeboard_char_free_kg, state.freeboard_char_hover_kg) if kind == "char" else (state.freeboard_ash_free_kg, state.freeboard_ash_hover_kg)
    gen_f, gen_h = (frozen.char_gen_free_kg_s, frozen.char_gen_hover_kg_s) if kind == "char" else (frozen.ash_gen_free_kg_s, frozen.ash_gen_hover_kg_s)
    mig_fin, mig_hup, mig_hdown = np.zeros((nf, nc)), np.zeros((nf, nc)), np.zeros((nf, nc))
    for cell in range(nf):
        for k in range(nc - 1):
            total, up, down = float(mig_f[cell, k + 1] + mig_h[cell, k + 1]), float(frozen.theta_up[cell, k]), float(frozen.theta_down[cell, k])
            mig_fin[cell, k], mig_hup[cell, k] = (1.0 - up - down) * total, up * total
            mig_hdown[min(cell + 1, nf - 1), k] += down * total
    eject = frozen.k_auf_per_s[0] * bed_ash_by_class(m_inert, frozen.bed_ash_fine_share, nc)[0] if kind == "ash" else None
    free, hover = np.zeros((nf, nc)), np.zeros((nf, nc))
    for cell in range(nf):
        col = {key: [0.0] * nc for key in ("gen_f", "gen_h", "release", "mig_f", "mig_h", "eject", "in_below", "in_above_f", "in_above_h", "same_up", "cap_down", "drift_in_f", "drift_in_h", "drift_out_f", "drift_out_h", "out_up", "out_down")}
        rel_cell = float(np.sum(cap["ash_release_free"][cell] + cap["ash_release_hover"][cell])) if kind == "ash" else 0.0
        for k in range(nc):
            col["gen_f"][k], col["gen_h"][k] = float(gen_f[cell, k]), float(gen_h[cell, k])
            col["release"][k] = float(cap["ash_release_free"][cell, k] + cap["ash_release_hover"][cell, k]) if kind == "ash" else 0.0
            col["mig_f"][k], col["mig_h"][k] = float(mig_fin[cell, k]), float(mig_hup[cell, k] + mig_hdown[cell, k])
            col["eject"][k] = float(eject[k]) if (kind == "ash" and cell == nf - 1) else 0.0; col["in_below"][k] = float(frozen.a_free_per_s[cell + 1, k] * stock_f[cell + 1, k]) if cell + 1 < nf else 0.0
            col["in_above_f"][k] = float(frozen.b_free_per_s[cell - 1, k] * stock_f[cell - 1, k]) if cell else 0.0
            col["in_above_h"][k] = float(frozen.c_down_per_s[cell - 1, k] * stock_f[cell - 1, k]) if cell else 0.0
            col["same_up"][k], col["cap_down"][k] = float(frozen.c_up_per_s[cell, k]) * float(stock_f[cell, k]), float(frozen.c_down_per_s[cell, k]) * float(stock_f[cell, k])
            col["out_up"][k], col["out_down"][k] = float(frozen.a_free_per_s[cell, k]) * float(stock_f[cell, k]), float(frozen.b_free_per_s[cell, k]) * float(stock_f[cell, k])
            col["drift_out_f"][k], col["drift_out_h"][k] = float(drift[cell, k] - drift_h[cell, k]), float(drift_h[cell, k])
            col["drift_in_f"][k] = float(drift[cell + 1, k] - drift_h[cell + 1, k]) if cell + 1 < nf else 0.0
            col["drift_in_h"][k] = float(drift_h[cell + 1, k]) if cell + 1 < nf else 0.0
            entering_f = col["gen_f"][k] + col["mig_f"][k] + col["in_below"][k] + col["in_above_f"][k] + col["eject"][k] + col["drift_in_f"][k] + (rel_cell if k == 0 and not frozen.free_absent[cell, 0] else 0.0)
            entering_h = col["gen_h"][k] + col["mig_h"][k] + col["in_above_h"][k] + col["same_up"][k] + col["drift_in_h"][k] + (rel_cell if k == 0 and frozen.free_absent[cell, 0] else 0.0)
            if not frozen.free_absent[cell, k]:
                free[cell, k] = entering_f - col["out_up"][k] - col["out_down"][k] - col["same_up"][k] - col["cap_down"][k] - float(own_f[cell, k]) - float(mig_f[cell, k])
            if frozen.hover[cell, k]:
                hover[cell, k] = entering_h - float(own_h[cell, k]) - float(mig_h[cell, k]) - float(drift[cell, k])
        rows[cell] = {"cell": cell, "k": list(range(1, nc + 1)), **col, "stock_f": stock_f[cell].tolist(), "stock_h": stock_h[cell].tolist(),
                      "own_f": own_f[cell].tolist(), "own_h": own_h[cell].tolist(), "res_f": free[cell].tolist(), "res_h": hover[cell].tolist()}
    return rows, free, hover
def _water(frozen, state, result, n_ref):
    rows, gaps = {}, []
    for zone, count in (("bed", frozen.n_bed), ("freeboard", frozen.n_freeboard)):
        for cell in range(count):
            flow = state.bed_gas_mol_s[cell].sum(axis=0) if zone == "bed" else state.freeboard_gas_mol_s[cell]
            if zone == "bed":
                inflow = state.bed_gas_mol_s[cell + 1].sum(axis=0)[W] if cell + 1 < count else float(frozen.primary_feed_mol_s[W])
            else:
                inflow = (state.freeboard_gas_mol_s[cell + 1][W] if cell + 1 < count else float(state.bed_gas_mol_s[0].sum(axis=0)[W])) + (float(frozen.secondary_feed_mol_s[W]) if cell == frozen.secondary_balance_index else 0.0)
            release = float(frozen.pyro_bed_mol_s[cell, W] if zone == "bed" else frozen.pyro_freeboard_mol_s[cell, W])
            parts, phases = {"R2": 0.0, "R11": 0.0, "R8": 0.0, "other": 0.0}, {"free": 0.0, "hover": 0.0}
            for rec in result.ledger:
                if rec["zone"] == zone and int(rec["cell"]) == cell:
                    q = float(rec["q"].get("H2O", 0.0))
                    parts[rec["reaction"] if rec["reaction"] in parts else "other"] += q
                    if rec["reaction"] == "R2" and rec["phase"] in phases:
                        phases[rec["phase"]] += q
            reaction = sum(parts.values())
            slots = sum(float(v) for s, v in zip(result.slots, result.values) if s.kind == "gas_outflow" and s.zone == zone and s.balance_index == cell and s.species == "H2O"); _gate(gaps, f"water {zone}{cell}", inflow + release + reaction - flow[W] - slots, n_ref)
            rows[f"{zone}{cell}"] = {"zone": zone, "cell": cell, "segment": _seg(zone, cell), "in_mol_s": float(inflow), "out_mol_s": float(flow[W]), "release_mol_s": release,
                **{f"{k}_mol_s": v for k, v in parts.items()}, "R2_free_mol_s": phases["free"], "R2_hover_mol_s": phases["hover"], "reaction_mol_s": reaction, "net_consumption_mol_s": float(inflow - flow[W]), "residual_mol_s": float(inflow + release + reaction - flow[W])}
    return rows, gaps
def _r8(frozen, state, result, m_inert):
    rows = {}
    for zone in ("bed", "freeboard"):
        for cell in range(frozen.n_bed if zone == "bed" else frozen.n_freeboard):
            flow = state.bed_gas_mol_s[cell].sum(axis=0) if zone == "bed" else state.freeboard_gas_mol_s[cell]
            temperature = float(state.bed_temperature_k[cell] if zone == "bed" else state.freeboard_temperature_k[cell]); pressure = float(frozen.bed_pressure_pa[cell] if zone == "bed" else frozen.freeboard_pressure_pa[cell])
            y, *_ = _phase_point(flow, temperature, pressure)
            ash = float(m_inert[cell]) if zone == "bed" else float(state.freeboard_ash_free_kg[cell].sum() + state.freeboard_ash_hover_kg[cell].sum())
            keq = r8_equilibrium_constant(*[chemical_potential_j_mol(n, temperature) for n in ("CO", "H2O", "H2", "CO2")], temperature, R_G)
            q = float(y[I["CO2"]] * y[I["H2"]] / (y[I["CO"]] * y[W])) if y[I["CO"]] * y[W] else None
            extent = -sum(float(rec["q"].get("H2O", 0.0)) for rec in result.ledger if rec["reaction"] == "R8" and rec["zone"] == zone and int(rec["cell"]) == cell)
            ratio = q / keq if q is not None else None
            rows[f"{zone}{cell}"] = {"zone": zone, "cell": cell, "segment": _seg(zone, cell), "T_K": temperature, "Q": q, "K_eq": keq, "Q_over_Keq": ratio, "ash_kg": ash,
                "extent_mol_s": extent, "per_ash_mol_s_kg": extent / ash if ash else None, "direction": "forward" if extent > 0.0 else ("reverse" if extent < 0.0 else "zero"),
                "sign_consistent": None if extent == 0.0 else (extent > 0.0) == (ratio < 1.0), "near_equilibrium": abs(ratio - 1.0) <= 0.15 if ratio is not None else None}
    return rows
def main():
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(SystemExit("TIMEOUT 300 s")))
    signal.alarm(300); head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    snaps, identity, gaps, ledger = {}, {"git": head}, [], {}
    for name in SNAPS:
        present, missing = _files(name); actual = {f".scratch/{SNAPS[name].relative_to(SCRATCH)}/{f}": v for f, v in present.items()}
        try:
            data = json.loads((ROOT / LEDGERS[name]).read_text(encoding="utf-8"))
            expected = {f".scratch/t31/{k}": v for k, v in data["identity"]["files"].items()} if name == "t31" else data["hashes"]
        except (OSError, KeyError): expected = {}
        if missing or any(expected.get(path) != value for path, value in actual.items()):
            identity[name] = {"status": "MISSING" if missing else "HASH_MISMATCH", "missing": missing, "expected": expected, "actual": actual}
            continue
        snaps[name] = snap = _load(name); run = snap["run"]
        identity[name] = {"sha256": actual, "status": run.get("status"), "rounds": run.get("rounds"), "iterations": run.get("iterations"), "ratios": run.get("ratios")}
        frozen, state, result = snap["frozen"], snap["state"], snap["result"]
        n_ref, m_ref = float(frozen.primary_feed_mol_s.sum() + frozen.secondary_feed_mol_s.sum()), float(frozen.fuel_feed_kg_s.sum()); snap["n_ref"], snap["m_ref"] = n_ref, m_ref
        rows, local, factors = _r2_classes(frozen, state, result), [], {}
        for item in rows.values():
            mass = np.asarray(item["stock_kg"], dtype=float); total = float(mass.sum())
            factors[(item["zone"], item["cell"], item["phase"])] = {"M_C": total, "a_bar": (sum(item["area_m2"]) / total) if total else 0.0,
                "S": (sum(item["area_m2"]) * frozen.rho_p_kg_m3 / total) if total else 0.0, "rho": frozen.rho_p_kg_m3, "k": item["k_m_s"], "c": item["C_H2O_mol_m3"],
                "y": item["C_H2O_mol_m3"] * R_G * item["T_K"] / item["P_Pa"], "P": item["P_Pa"], "T": item["T_K"], "r": item["total_extent_mol_s"], "w": (mass / total).tolist() if total else [0.0] * len(mass)}
            _gate(local, f"R2 {item['zone']}{item['cell']}_{item['phase']}", item["total_extent_mol_s"] - item["ledger_extent_mol_s"], n_ref)
        snap["factors"] = factors
        up, recycle = frozen.k_auf_per_s[0] * state.bed_char_kg[0], frozen.b_free_per_s[-1] * state.freeboard_char_free_kg[-1]; gen, cons, drain = float(frozen.char_gen_bed_kg_s.sum()), float(result.char_consumption_bed_kg_s.sum()), float(frozen.drain_char_kg_s.sum())
        control = {"pyro_gen_kg_s": gen, "consumption_kg_s": cons, "surface_up_kg_s": float(up.sum()), "cone_return_kg_s": float(recycle.sum()), "drain_kg_s": drain,
            "bed_slots_kg_s": float(sum(float(v) for s, v in zip(result.slots, result.values) if s.kind == "char" and s.zone == "bed")), "rebuilt_kg_s": gen - cons + float(recycle.sum()) - float(up.sum()) - drain, "net_surface_out_share": (float(up.sum()) - float(recycle.sum())) / gen if gen else None,
            "free0_elutriation_kg_s": float((frozen.a_free_per_s[0] * state.freeboard_char_free_kg[0]).sum())}
        _gate(local, "bed char control", control["rebuilt_kg_s"] - control["bed_slots_kg_s"], m_ref)
        gaps.extend(local)
        ledger[name] = {"n_ref_mol_s": n_ref, "m_ref_kg_s": m_ref, "r2_extent_mol_s": float(sum(item["total_extent_mol_s"] for item in rows.values())),
            "residuals": {"gas_max": max(abs(float(v)) for s, v in zip(result.slots, result.values) if s.kind == "gas_outflow") / n_ref,
                          "solid_max": max(abs(float(v)) for s, v in zip(result.slots, result.values) if s.kind in ("char", "ash")) / m_ref,
                          "energy_inf_W": max(abs(float(v)) for s, v in zip(result.slots, result.values) if s.kind == "temperature")},
            "outlet_y_mol_mol": {n: float(state.freeboard_gas_mol_s[0][i] / state.freeboard_gas_mol_s[0].sum()) for n, i in I.items()}, "r8_H2O_mol_s": float(sum(float(rec["q"].get("H2O", 0.0)) for rec in result.ledger if rec["reaction"] == "R8")),
            "r2_classes": rows, "bed_control": control, "gate_max": max(i["norm"] for i in local)}
        m_inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1); crows, free, hover = _balance(frozen, state, result, snap["captured"], m_inert, "char")
        arows, afree, ahover = _balance(frozen, state, result, snap["captured"], m_inert, "ash")
        slot = {(s.kind, s.phase, s.balance_index, s.size_class): float(v) for s, v in zip(result.slots, result.values) if s.zone == "freeboard"}
        for cell in range(6):
            for k in range(frozen.n_class):
                _gate(gaps, f"char free {cell}{k}", free[cell, k] - slot.get(("char", "free", cell, k), 0.0), m_ref)
                _gate(gaps, f"ash free {cell}{k}", afree[cell, k] - slot.get(("ash", "free", cell, k), 0.0), m_ref)
                if frozen.hover[cell, k]:
                    _gate(gaps, f"char hover {cell}{k}", hover[cell, k] - slot.get(("char", "hover", cell, k), 0.0), m_ref)
                    _gate(gaps, f"ash hover {cell}{k}", ahover[cell, k] - slot.get(("ash", "hover", cell, k), 0.0), m_ref)
        water, water_gaps = _water(frozen, state, result, n_ref); gaps.extend(water_gaps)
        ledger[f"free_{name}"] = {"char": crows, "ash": arows, "water": water, "r8": _r8(frozen, state, result, m_inert),
            "free0_elutriation_kg_s": float((frozen.a_free_per_s[0] * state.freeboard_char_free_kg[0]).sum()),
            "ash_interface": {"up_6_to_5_free_kg_s": float((frozen.a_free_per_s[6] * state.freeboard_ash_free_kg[6]).sum()),
                              "down_5_to_6_free_kg_s": float((frozen.b_free_per_s[5] * state.freeboard_ash_free_kg[5]).sum()),
                              "down_5_to_6_hover_kg_s": float((frozen.c_down_per_s[5] * state.freeboard_ash_free_kg[5]).sum()),
                              "release_free6_kg_s": float(snap["captured"]["ash_release_free"][6].sum() + snap["captured"]["ash_release_hover"][6].sum()),
                              "release_free5_kg_s": float(snap["captured"]["ash_release_free"][5].sum() + snap["captured"]["ash_release_hover"][5].sum()), "w_f": float(frozen.bed_ash_fine_share)},
            "ash_stock": {str(c): {"free_kg": float(state.freeboard_ash_free_kg[c].sum()), "hover_kg": float(state.freeboard_ash_hover_kg[c].sum()), "hover_share": float(state.freeboard_ash_hover_kg[c].sum() / max(state.freeboard_ash_free_kg[c].sum() + state.freeboard_ash_hover_kg[c].sum(), 1e-30))} for c in range(6)}}
    base = snaps.get("t31")
    if base is not None:
        probe, groups = _probe(base["frozen"], base["state"], base["factors"]), {}
        for item in probe: groups.setdefault(("bed_7" if item["cell"] == 7 else "bed_6..0") if item["zone"] == "bed" else ("free_6" if item["cell"] == 6 else "freeboard_其他"), []).append(item)
        bed_r2 = sum(ledger["t31"]["r2_classes"][f"bed{c}_suspension"]["total_extent_mol_s"] for c in range(base["frozen"].n_bed))
        ledger["probe_t31"] = {"rows": probe, "bed_r2_mol_s": bed_r2, "ten_percent_bed_r2": 0.1 * bed_r2, "max_abs_dT_K": max(abs(it["dT_P_minus_cell_K"]) for it in probe) if probe else None, "max_C_O2_mol_m3": max(it["C_O2_mol_m3"] for it in probe) if probe else None,
            "summary": {key: {"delta_extent_mol_s": float(sum(it["delta_extent_mol_s"] for it in group)),
                              "T_P_minus_cell_K": float(np.average([it["dT_P_minus_cell_K"] for it in group], weights=[abs(it["delta_extent_mol_s"]) + 1e-30 for it in group]))} for key, group in groups.items()}}
    for name in ("t36", "t35"):
        if base is None or name not in snaps:
            ledger[f"lmdi_t31_to_{name}"] = {"status": f"缺项：{'T31' if base is None else name} 快照不可用"}
            continue
        a, b, rows = base["factors"], snaps[name]["factors"], []
        for key in sorted(set(a) | set(b)):
            left, right = a.get(key), b.get(key)
            if left is None or right is None:
                side = left or right
                item = {"M_C": 0.0, "a_bar": 0.0, "T": 0.0, "c": 0.0, "zero_shift": side["r"] if left else -side["r"], "delta": side["r"] if left else -side["r"],
                        "reason": "该状态只在一端活动", "r0": left["r"] if left else 0.0, "r1": right["r"] if right else 0.0}
            else:
                item = _lmdi(left, right)
                item.update({"r0": left["r"], "r1": right["r"], "w0": left["w"], "w1": right["w"], "y0": left["y"], "y1": right["y"], "P0": left["P"], "P1": right["P"], "T0": left["T"], "T1": right["T"]})
            item.update({"zone": key[0], "cell": key[1], "phase": key[2], "segment": _seg(key[0], key[1])})
            item["closure_mol_s"] = sum(item[k] for k in ("M_C", "a_bar", "T", "c", "zero_shift")) - item["delta"]
            rows.append(item)
        groups = {}
        for item in rows: groups.setdefault(item["segment"], []).append(item)
        groups["全床"], groups["全炉"] = [it for it in rows if it["zone"] == "bed"], rows
        summary = {key: {term: float(sum(it[term] for it in group)) for term in ("M_C", "a_bar", "T", "c", "zero_shift", "delta")} for key, group in groups.items()}  # noqa: E501
        for key, item in summary.items():
            total_abs = sum(abs(it["T"]) for it in groups[key])
            item.update({"closure_mol_s": sum(item[term] for term in ("M_C", "a_bar", "T", "c", "zero_shift")) - item["delta"],
                         "delta_T_abs_share": abs(item["T"]) / total_abs if total_abs else None, "temperature_flag": "温度项抵消或过小" if total_abs and abs(item["T"]) / total_abs <= 0.10 else "",
                         "compensation": -item["M_C"] / item["T"] if item["T"] < 0.0 and item["M_C"] > 0.0 else None})
        ledger[f"lmdi_t31_to_{name}"] = {"rows": rows, "summary": summary}
    if "t31" in snaps and "t36" in snaps:
        w31, w36 = ledger["free_t31"]["water"], ledger["free_t36"]["water"]
        cells = [f"freeboard{c}" for c in range(6)]
        keys = ("R2_mol_s", "R11_mol_s", "R8_mol_s", "other_mol_s", "release_mol_s", "reaction_mol_s", "net_consumption_mol_s", "R2_free_mol_s", "R2_hover_mol_s")
        block = {key: float(sum(w36[c][key] - w31[c][key] for c in cells)) for key in keys}
        block["segment_net_consumption_delta_mol_s"] = block.pop("net_consumption_mol_s")
        block["water_entering_free5_delta_mol_s"] = float(snaps["t36"]["state"].freeboard_gas_mol_s[6][W] - snaps["t31"]["state"].freeboard_gas_mol_s[6][W])
        block["reference_target_mol_s"] = 0.001469; block["closure_mol_s"] = block["segment_net_consumption_delta_mol_s"] + block["reaction_mol_s"] + block["release_mol_s"]
        split = {}
        for c in range(6):
            key, t = f"freeboard{c}", [float(snaps[n]["state"].freeboard_temperature_k[c]) for n in ("t31", "t36")]
            k = [float(snaps[n]["frozen"].serio_frequency_per_s) * math.exp(-float(snaps[n]["frozen"].serio_activation_j_mol) / (R_G * tv)) for n, tv in zip(("t31", "t36"), t)]
            r = [-ledger[f"free_{n}"]["water"][key]["R11_mol_s"] for n in ("t31", "t36")]
            w = (r[1] - r[0]) / (math.log(r[1]) - math.log(r[0])) if r[0] > 0.0 and r[1] > 0.0 and r[1] != r[0] else 0.0
            split[key] = {"delta_R11_mol_s": float(r[1] - r[0]), "T_part_mol_s": float(w * math.log(k[1] / k[0])), "c_tar_part_mol_s": float(w * math.log((r[1] / k[1]) / (r[0] / k[0]))), "T_K": t}
        block["R11_serio_split"] = split
        block["by_cell"] = {c: {key: w36[c][key] - w31[c][key] for key in keys} for c in cells}
        ledger["free_delta_t31_to_t36"] = block
    closures = [abs(it["closure_mol_s"]) for key in ("lmdi_t31_to_t36", "lmdi_t31_to_t35") for block in (ledger.get(key),) if isinstance(block, dict) and "rows" in block for it in block["rows"] + list(block["summary"].values())]
    ledger["closure"] = {"max_abs_mol_s": max(closures) if closures else None, "ok": bool(closures) and max(closures) <= 1e-12}; ledger["reconstruction"] = {"max_norm": max(i["norm"] for i in gaps) if gaps else 0.0, "ok": bool(gaps) and max(i["norm"] for i in gaps) <= 1e-10, "worst": sorted(gaps, key=lambda i: i["norm"])[-5:] if gaps else []}
    ledger = {"identity": identity, **ledger}
    signal.alarm(0)
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"reconstruction_max": ledger["reconstruction"]["max_norm"], "reconstruction_ok": ledger["reconstruction"]["ok"], "lmdi_closure_max": ledger["closure"]["max_abs_mol_s"], "lmdi_ok": ledger["closure"]["ok"]}, ensure_ascii=False))
if __name__ == "__main__": main()
