from __future__ import annotations
import hashlib, json, pickle, signal, subprocess, sys
from itertools import product
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np
from hamel.kinetics.arrhenius import arrhenius_rate_constant
from hamel.kinetics.common import _particle_count, _sphere_area_m2
from hamel.kinetics.heterogeneous import r2_steam_gasification_rate
from hamel.kinetics.stoichiometry import reaction_stoichiometry
from hamel.properties import enthalpy_j_mol
from hamel.properties.data import GAS_SPECIES
from hamel.solver.residual import _gas_enthalpy, _phase_point, wall_area_m2
from hamel.solver.vector import unpack_state
from tools.ledger_account import gas_residual_rows
import hamel.solver.residual as residual_mod
SCRATCH = ROOT / ".scratch" / "t31"
OUT = Path(__file__).resolve().parent / "ledger.json"
SHOW = ("O2", "H2O", "H2", "CO", "CO2", "CH4")
CARBON = {"CO": 1, "CO2": 1, "CH4": 1, "C2H4": 2, "C6H6": 6, "C10H8": 10}
INDEX = {name: i for i, name in enumerate(GAS_SPECIES)}
AMBIENT = 298.15
AIR_N2 = 0.50715  # 只含一次风空气。冻结 N2 已含吹扫，不再加 0.07684
FOCUS = {("bed", i) for i in range(8)} | {("freeboard", 7), ("freeboard", 6)}
NAMES = ("H2O", "H2", "CO", "CO2", "CH4")
def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(SystemExit("TIMEOUT")))
    signal.alarm(300)
    frozen, state, vector, run, identity = _load()
    captured = _patch()
    result = residual_mod.evaluate_residual(vector, frozen, ledger=True)
    signal.alarm(0)
    gaps = []
    ledger = {
        "identity": identity, "adr0012": _adr0012(frozen, run, result),
        "gas": _gas(frozen, state, result, gaps),
        "energy": _energy(frozen, state, captured, result, gaps),
        "char_bed": (char := _char(frozen, state, result, gaps))[0], "char_cone": char[1],
        "water": _water(frozen, state, result), "oxygen": _oxygen(frozen, result),
        "carbon": _carbon(state), "r2": _r2(frozen, state, result),
        "tracer": _tracer(frozen, state), "hamel_total_carbon": "缺失", "hamel_cell_char": "缺失",
    }
    ledger["reconstruction_max"] = max(gaps) if gaps else 0.0
    ledger["reconstruction_ok"] = bool(gaps) and ledger["reconstruction_max"] <= 1e-10
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"reconstruction_max={ledger['reconstruction_max']:.3e} ok={ledger['reconstruction_ok']}")
def _load():
    files = {name: SCRATCH / name for name in ("state.npz", "frozen.pkl", "run.json")}
    vector, frozen = np.load(files["state.npz"])["x"], pickle.load(files["frozen.pkl"].open("rb"))
    run = json.loads(files["run.json"].read_text(encoding="utf-8"))
    identity = {
        "files": {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in files.items()},
        "git": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "t31": {"status": run["status"], "rounds": run["rounds"], "iterations": run["iterations"], "elapsed_s": run["elapsed_s"],
                "ratios": run["ratios"], "measurements": run["measurements"], "heat_w": run["balance"]["heat_w"]},
        "primary_n2_mol_s": float(frozen.primary_feed_mol_s[INDEX["N2"]]), "air_n2_mol_s": AIR_N2,
        "purge_check_mol_s": float(frozen.primary_feed_mol_s[INDEX["N2"]] - 0.07684),
        "secondary_index": int(frozen.secondary_balance_index), "k_w": float(frozen.k_w_w_m2_k), "hover_closure": frozen.hover_closure,
    }
    return frozen, unpack_state(vector, frozen), vector, run, identity
def _patch():
    box = []
    original = residual_mod.energy_residual
    def record(*args, **kwargs):
        box.append([np.asarray(arg, dtype=float).copy() for arg in args])
        return original(*args, **kwargs)
    residual_mod.energy_residual = record
    return box
def _gas(frozen, state, result, gaps):
    slots = {}
    for slot, value in zip(result.slots, result.values):
        if slot.kind == "gas_outflow":
            phase = "free" if slot.zone == "freeboard" else slot.phase
            slots[(slot.zone, slot.balance_index, phase, slot.species)] = float(value)
    rows = []
    for row in gas_residual_rows(frozen, state, result, result.ledger):
        parts = [row["inflow"], row["outflow"], row["reaction"], row["exchange"]]
        for name in GAS_SPECIES:
            diff = float(row["residual"][INDEX[name]] - slots[(row["zone"], row["cell"], row["phase"], name)])
            gaps.append(_norm(diff, *[part[INDEX[name]] for part in parts]))
        if (row["zone"], row["cell"]) not in FOCUS:
            continue
        picked = {key: {name: float(row[key][INDEX[name]]) for name in SHOW} for key in ("inflow", "outflow", "reaction", "exchange", "residual")}
        rows.append({"zone": row["zone"], "cell": row["cell"], "phase": row["phase"], **picked})
    return rows
def _energy(frozen, state, captured, result, gaps):
    target = {}
    for slot, value in zip(result.slots, result.values):
        if slot.kind == "temperature":
            target[(slot.zone, slot.balance_index)] = float(value)
    def gas_at(zone, cell):
        flow = state.bed_gas_mol_s[cell].sum(axis=0) if zone == "bed" else state.freeboard_gas_mol_s[cell]
        temperature = state.bed_temperature_k[cell] if zone == "bed" else state.freeboard_temperature_k[cell]
        return _gas_enthalpy(flow, float(temperature))
    rows = []
    for zone, cells, args in (("bed", range(7, -1, -1), captured[0]), ("freeboard", (7, 6), captured[1])):
        external, _recycle, up, down, out, wall, _exchanger = args
        count = len(up)
        height = frozen.bed_height_m if zone == "bed" else frozen.freeboard_height_m
        for cell in cells:
            below = float(up[cell + 1]) if cell + 1 < count else 0.0
            above = float(down[cell - 1]) if cell > 0 else 0.0
            ext, upward, downward, leaving = (float(external[cell]), float(up[cell]), float(down[cell]), float(out[cell]))
            temperature = float(state.bed_temperature_k[cell] if zone == "bed" else state.freeboard_temperature_k[cell])
            area = wall_area_m2(zone, cell, count, height, frozen.bed_diameter_m, frozen.freeboard_diameter_m)
            q_formula = float(frozen.k_w_w_m2_k * area * (temperature - AMBIENT))
            q_used = float(wall[cell])
            gas_up = gas_at(zone, cell)
            gas_below = gas_at(zone, cell + 1) if cell + 1 < count else 0.0
            gas_ext = (_gas_enthalpy(frozen.primary_feed_mol_s, frozen.primary_temperature_k) if cell == count - 1 else 0.0) if zone == "bed" else (_gas_enthalpy(frozen.secondary_feed_mol_s, frozen.secondary_temperature_k) if cell == frozen.secondary_balance_index else gas_at("bed", 0) if cell == count - 1 else 0.0)
            terms = (ext, below, above, upward, downward, leaving, q_used)
            rebuilt = ext + below + above - upward - downward - leaving - q_used
            gaps.append(_norm(rebuilt - target[(zone, cell)], *terms))
            gaps.append(_norm(q_formula - q_used, q_formula, q_used))
            rows.append({"zone": zone, "cell": cell, "T_K": temperature, "H_ext_W": ext, "H_from_below_W": below, "H_from_above_W": above,
                         "H_up_W": upward, "H_down_W": downward, "H_out_W": leaving, "Q_W": q_used, "gas_up_W": gas_up,
                         "gas_from_below_W": gas_below, "gas_ext_W": gas_ext, "gas_net_W": gas_up - gas_below - gas_ext,
                         "solid_up_W": upward - gas_up, "solid_net_W": (upward - gas_up) + downward + leaving - (below - gas_below) - above - (ext - gas_ext),
                         "residual_W": target[(zone, cell)], "reaction_W": _heat(result, zone, cell)})
    entering = state.freeboard_gas_mol_s[7] + frozen.secondary_feed_mol_s
    rows.append({"kind": "no_reaction_mix", "cell": 6, "T_cone_K": float(state.freeboard_temperature_k[7]),
                 "T_cell_K": float(state.freeboard_temperature_k[6]), "T_secondary_K": float(frozen.secondary_temperature_k),
                 "y": {name: float(entering[INDEX[name]] / entering.sum()) for name in SHOW},
                 "secondary_sensible_W": _gas_enthalpy(frozen.secondary_feed_mol_s, float(state.freeboard_temperature_k[6])) - _gas_enthalpy(frozen.secondary_feed_mol_s, frozen.secondary_temperature_k)})
    return rows
def _heat(result, zone, cell):
    heat = {}
    for record in result.ledger:
        if (record["zone"], int(record["cell"])) != (zone, cell):
            continue
        stoich = reaction_stoichiometry(record["reaction"], phi_c=record["phi"], tar=record["tar"])
        extent = next(record["q"][name] / nu for name, nu in stoich.items() if nu)
        heat[record["reaction"]] = heat.get(record["reaction"], 0.0) + sum(
            nu * enthalpy_j_mol("C_gr" if name == "C" else name, AMBIENT) * extent for name, nu in stoich.items())
    return heat
def _char(frozen, state, result, gaps):
    upward = frozen.k_auf_per_s[:, None] * state.bed_char_kg
    downward = frozen.m_dot_ab_kg_s[:, None] * state.bed_char_kg / frozen.geometric_mass_kg[:, None]
    leaving, recycle = np.zeros_like(state.bed_char_kg), np.zeros_like(state.bed_char_kg)
    leaving[-1], recycle[0] = frozen.drain_char_kg_s, frozen.b_free_per_s[-1] * state.freeboard_char_free_kg[-1]
    entered = np.zeros_like(result.char_migration_bed_kg_s)
    entered[:, :-1] = result.char_migration_bed_kg_s[:, 1:]
    reaction = frozen.char_gen_bed_kg_s - result.char_consumption_bed_kg_s
    target = {(slot.zone, slot.balance_index, slot.phase, slot.size_class): float(value)
              for slot, value in zip(result.slots, result.values) if slot.kind == "char"}
    below, above = np.zeros_like(upward), np.zeros_like(downward)
    below[:-1], above[1:] = upward[1:], downward[:-1]
    bed = []
    for cell in range(8):
        rebuilt_row = []
        for k in range(frozen.n_class):
            terms = (float(recycle[cell, k]), float(leaving[cell, k]), float(upward[cell, k]), float(downward[cell, k]), float(below[cell, k]),
                     float(above[cell, k]), float(reaction[cell, k]), float(entered[cell, k]), float(result.char_migration_bed_kg_s[cell, k]))
            rebuilt = terms[0] - terms[1] - terms[2] - terms[3] + terms[4] + terms[5] + terms[6] + terms[7] - terms[8]
            gaps.append(_norm(rebuilt - target[("bed", cell, "bed", k)], *terms))
            rebuilt_row.append(rebuilt)
        bed.append({"cell": cell, "stock_kg": state.bed_char_kg[cell].tolist(), "gen_kg_s": frozen.char_gen_bed_kg_s[cell].tolist(),
                    "consumption_kg_s": result.char_consumption_bed_kg_s[cell].tolist(), "up_kg_s": upward[cell].tolist(), "down_kg_s": downward[cell].tolist(),
                    "from_below_kg_s": below[cell].tolist(), "from_above_kg_s": above[cell].tolist(),
                    "migration_out_kg_s": result.char_migration_bed_kg_s[cell].tolist(), "residual_kg_s": rebuilt_row})
    return bed, _cone(frozen, state, result, target, gaps)
def _cone(frozen, state, result, target, gaps):
    cell, count = frozen.n_freeboard - 1, frozen.n_class
    from_bed = frozen.k_auf_per_s[0] * state.bed_char_kg[0]
    above = state.freeboard_char_free_kg[cell - 1]
    free_in = from_bed + frozen.b_free_per_s[cell - 1] * above
    hover_in = frozen.c_down_per_s[cell - 1] * above + frozen.c_up_per_s[cell] * state.freeboard_char_free_kg[cell]
    outflow = (frozen.a_free_per_s[cell] + frozen.b_free_per_s[cell] + frozen.c_up_per_s[cell] + frozen.c_down_per_s[cell]) * state.freeboard_char_free_kg[cell]
    cons_f, cons_h = result.char_consumption_free_kg_s[cell], result.char_consumption_hover_kg_s[cell]
    mig_f, mig_h = result.char_migration_free_kg_s[cell], result.char_migration_hover_kg_s[cell]
    drift = cons_h * (frozen.drift_hover_per_s[cell] + frozen.drift_free_per_s[cell])
    rows = []
    for k in range(count):
        mig_in = float(mig_f[k + 1] + mig_h[k + 1]) if k + 1 < count else 0.0
        up, down = float(frozen.theta_up[cell, k]), float(frozen.theta_down[cell, k])
        dropped = float(frozen.theta_down[cell - 1, k] * (result.char_migration_free_kg_s[cell - 1, k + 1] + result.char_migration_hover_kg_s[cell - 1, k + 1])) if k + 1 < count else 0.0
        row = {"k": k + 1, "stock_free_kg": float(state.freeboard_char_free_kg[cell, k]), "stock_hover_kg": float(state.freeboard_char_hover_kg[cell, k]),
               "from_bed_kg_s": float(from_bed[k]), "in_free_kg_s": float(free_in[k]), "in_hover_kg_s": float(hover_in[k]), "out_free_kg_s": float(outflow[k]),
               "gen_free_kg_s": float(frozen.char_gen_free_kg_s[cell, k]), "gen_hover_kg_s": float(frozen.char_gen_hover_kg_s[cell, k]),
               "consumption_free_kg_s": float(cons_f[k]), "consumption_hover_kg_s": float(cons_h[k]),
               "migration_free_kg_s": float(mig_f[k]), "migration_hover_kg_s": float(mig_h[k]), "drift_kg_s": float(drift[k]),
               "migration_in_free_kg_s": (1.0 - up - down) * mig_in, "migration_in_hover_kg_s": up * mig_in, "dropped_kg_s": dropped}
        row["residual_free_kg_s"] = row["in_free_kg_s"] + row["gen_free_kg_s"] - row["out_free_kg_s"] - row["consumption_free_kg_s"] - row["migration_free_kg_s"] + row["migration_in_free_kg_s"]
        row["residual_hover_kg_s"] = row["in_hover_kg_s"] + row["gen_hover_kg_s"] - row["consumption_hover_kg_s"] - row["migration_hover_kg_s"] - row["drift_kg_s"] + row["migration_in_hover_kg_s"] + row["dropped_kg_s"]
        gaps.append(_norm(row["residual_free_kg_s"] - target[("freeboard", cell, "free", k)], row["in_free_kg_s"], row["gen_free_kg_s"], row["out_free_kg_s"], row["consumption_free_kg_s"], row["migration_free_kg_s"], row["migration_in_free_kg_s"]))
        gaps.append(_norm(row["residual_hover_kg_s"] - target.get(("freeboard", cell, "hover", k), 0.0), row["in_hover_kg_s"], row["gen_hover_kg_s"], row["consumption_hover_kg_s"], row["migration_hover_kg_s"], row["drift_kg_s"], row["migration_in_hover_kg_s"], row["dropped_kg_s"]))
        rows.append(row)
    return rows
def _out(state, zone, cell, name):
    if zone == "bed":
        return float(state.bed_gas_mol_s[cell, :, INDEX[name]].sum())
    return float(state.freeboard_gas_mol_s[cell, INDEX[name]])
def _sources(result, species):
    grouped = {}
    for record in result.ledger:
        q = float(record["q"].get(species, 0.0))
        if q:
            key = (record["zone"], int(record["cell"]), record["phase"], record["reaction"])
            grouped[key] = grouped.get(key, 0.0) + q
    return [{"zone": k[0], "cell": k[1], "phase": k[2], "reaction": k[3], "q_mol_s": v}
            for k, v in sorted(grouped.items()) if k[0] == "bed" or k[1] >= 6]
def _water(frozen, state, result):
    bed7, bed0, cone = _out(state, "bed", 7, "H2O"), _out(state, "bed", 0, "H2O"), _out(state, "freeboard", 7, "H2O")
    free6 = _out(state, "freeboard", 6, "H2O")
    return {"bed7_out_mol_s": bed7, "bed0_out_mol_s": bed0, "free7_out_mol_s": cone, "free6_out_mol_s": free6,
            "net_bed7_out_to_top_mol_s": bed7 - bed0, "net_cone_mol_s": bed0 - cone, "net_free6_mol_s": free6 - cone,
            "primary_steam_mol_s": float(frozen.primary_feed_mol_s[INDEX["H2O"]]),
            "pyro_h2o_combined_bed_mol_s": frozen.pyro_bed_mol_s[:, INDEX["H2O"]].tolist(),
            "pyro_h2o_combined_free_mol_s": frozen.pyro_freeboard_mol_s[:, INDEX["H2O"]].tolist(),
            "pyro_note": "干燥水与热解 H2O 在 pyro_*_mol_s 中合计，快照没有分开的 water_kg_s", "reaction_mol_s": _sources(result, "H2O")}
def _oxygen(frozen, result):
    return {"primary_mol_s": float(frozen.primary_feed_mol_s[INDEX["O2"]]), "secondary_mol_s": float(frozen.secondary_feed_mol_s[INDEX["O2"]]),
            "sources": _sources(result, "O2")}
def _carbon(state):
    def pack(flow):
        return {"three_mol_s": float(sum(flow[INDEX[name]] for name in ("CO", "CO2", "CH4"))),
                "all_gas_mol_s": float(sum(CARBON[name] * flow[INDEX[name]] for name in CARBON))}
    rows = {f"bed{cell}": pack(state.bed_gas_mol_s[cell].sum(axis=0)) for cell in range(8)}
    rows.update({f"free{cell}": pack(state.freeboard_gas_mol_s[cell]) for cell in (7, 6)})
    return rows
def _r2(frozen, state, result):
    rows = []
    for cell in (7, 0):
        _y, concentration, *_rest = _phase_point(state.bed_gas_mol_s[cell, 0], float(state.bed_temperature_k[cell]), float(frozen.bed_pressure_pa[cell]))
        temperature = float(state.bed_temperature_k[cell])
        factor = arrhenius_rate_constant(3.42 * temperature, temperature, activation_temperature_k=15_600.0)
        classes, area, extent = [], 0.0, 0.0
        for klass, diameter in enumerate(frozen.diameter_m):
            piece = _particle_count(float(state.bed_char_kg[cell, klass]), frozen.rho_p_kg_m3, float(diameter)) * _sphere_area_m2(float(diameter))
            rate = r2_steam_gasification_rate(float(state.bed_char_kg[cell, klass]), frozen.rho_p_kg_m3, float(diameter), float(concentration[INDEX["H2O"]]), temperature)
            area, extent = area + piece, extent + rate.extent_mol_s
            classes.append({"k": klass + 1, "area_m2": piece, "extent_mol_s": rate.extent_mol_s})
        ledger = sum(float(record["q"].get("C", 0.0)) for record in result.ledger if record["zone"] == "bed" and int(record["cell"]) == cell and record["reaction"] == "R2")
        rows.append({"cell": cell, "T_cell_K": temperature, "C_H2O_mol_m3": float(concentration[INDEX["H2O"]]), "k_m_s": factor,
                     "area_m2": area, "extent_mol_s": extent, "ledger_C_mol_s": ledger, "classes": classes,
                     "temperature_source": "格子气温。式 (5.25) 的温度对象未裁定，颗粒温度不是该调用的自变量"})
    return rows
def _tracer(frozen, state):
    figure = json.loads((ROOT / "data" / "digitized" / "fig_7_8.json").read_text(encoding="utf-8"))
    error, points = figure["est_error"], {round(point["xi"], 2): point for point in figure["points"]}
    n2_full = float(frozen.primary_feed_mol_s[INDEX["N2"]])
    model_top = _out(state, "bed", 0, "H2O")
    model_cone = _out(state, "freeboard", 7, "H2O")
    out = []
    for xi in (0.26, 0.28, 0.30, 0.32):
        base = {name: float(points[xi][name]) for name in NAMES}
        nominal = _flow(base, 0.005, n2_full, "含吹扫", "名义")
        low = high = nominal
        span = (0.0,) if xi < 0.30 else (-0.02, 0.0, 0.02)
        for (n2, n2_name), others, dco, dh2, signs in product(
            ((n2_full, "含吹扫"), (AIR_N2, "仅一次风")), (0.0, 0.005, 0.012), span, span, product((-1.0, 1.0), repeat=5)):
            y = {name: base[name] + sign * float(error[name]) for name, sign in zip(NAMES, signs)}
            y["CO"] += dco
            y["H2"] += dh2
            tag = "无交叉附加" if dco == dh2 == 0.0 else f"CO{dco:+.2f}/H2{dh2:+.2f}"
            item = _flow(y, others, n2, n2_name, tag)
            if item is not None:
                low, high = (item, high) if item["water_mol_s"] < low["water_mol_s"] else (low, item if item["water_mol_s"] > high["water_mol_s"] else high)
        out.append({"xi": xi, "y": base, "T_K": points[xi]["T_K"], "O2_unread": points[xi]["O2"] is None, "cross": xi >= 0.30,
                    "nominal": nominal, "water_low": low, "water_high": high, "model_bed_top_mol_s": model_top, "model_cone_mol_s": model_cone})
    return out
def _flow(y, others, n2, n2_name, tag):
    y_n2 = 1.0 - sum(y.values()) - others
    if y_n2 <= 0.0:
        return None
    total = n2 / y_n2
    return {"F_mol_s": total, "water_mol_s": total * y["H2O"], "three_carbon_mol_s": total * (y["CO"] + y["CO2"] + y["CH4"]), "y_n2": y_n2, "y_others": others, "n2": n2_name, "tag": tag}
def _adr0012(frozen, run, result):
    moisture = float(run["diagnostics"]["final"]["sensitivity"]["moisture_mass_fraction"])
    n_ref = float(frozen.primary_feed_mol_s.sum() + frozen.secondary_feed_mol_s.sum())
    m_ref = float(frozen.fuel_feed_kg_s.sum()) * (1.0 - moisture)
    peak = lambda kinds: max(abs(float(value)) for slot, value in zip(result.slots, result.values) if slot.kind in kinds)
    return {"n_ref_mol_s": n_ref, "m_ref_kg_s": m_ref, "moisture": moisture,
            "replay": {"gas": peak(("gas_outflow",)) / n_ref, "solid": peak(("char", "ash")) / m_ref, "energy_inf_W": peak(("temperature",))},
            "t31": run["ratios"], "q_ref_implied_W": peak(("temperature",)) / run["ratios"]["energy"]}
def _norm(diff, *terms) -> float:
    return abs(float(diff)) / max(sum(float(np.sum(np.abs(np.asarray(term, dtype=float)))) for term in terms), 1.0)
if __name__ == "__main__":
    main()
