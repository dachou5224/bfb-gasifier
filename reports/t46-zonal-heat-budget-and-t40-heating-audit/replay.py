"""T46 只读离线审计：A/C 流股焓账、反应热、分区对账与冻结温度场壁损参照。
A、C 各调用一次 evaluate_residual(..., ledger=True)，零次全炉求解，硬超时 300 s，任意 cwd 可跑。"""
from __future__ import annotations
import hashlib, json, pickle, signal, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
import numpy as np
import hamel.solver.residual as residual_mod
from hamel.cases.assemble import assemble_case
from hamel.kinetics.stoichiometry import reaction_stoichiometry
from hamel.properties import ash_specific_heat_j_per_kg_k as ash_cp, char_specific_enthalpy_j_per_kg as ch_h, enthalpy_j_mol as hj, molar_mass_kg_mol as mm
from hamel.properties.data import GAS_SPECIES as GS
from hamel.solver.driver import _blocks, _references, block_ratios
from hamel.solver.residual import evaluate_residual, wall_area_m2 as warea
from hamel.solver.sensitivity import redirect_ledger
from hamel.solver.vector import unpack_state
from tools.ledger_account import gas_residual_rows
T0 = 298.15; GATE = 1e-10; IDX = {n: i for i, n in enumerate(GS)}; ZERO = np.zeros(len(GS)); M_C = mm("C_gr")
ZV = {"total": 0.0, "ref": 0.0, "sens": 0.0, "gas": 0.0, "solid": 0.0}; GROUPS = ("R2_bed", "R2_free", "R2_hover", "R1_R3_R4", "R5_R6_R7_R10", "R8_R9_R11")
T41 = ROOT / "reports/t41-freeboard-enthalpy-and-profile-audit/ledger.json"; T40 = ROOT / "reports/t40-s14-hover-cold-start/ledger.json"
CASE = ROOT / "data/cases/vtt_pressurized.json"; SNAPS = {"A": ROOT / ".scratch/t31", "C": ROOT / ".scratch/t40-hotstart"}
FILES = ("state.npz", "frozen.pkl", "run.json"); OUT = Path(__file__).resolve().parent / "ledger.json"
SEGMENTS = {"bed_all": ("bed", range(8)), "bed_0": ("bed", [0]), "free_7": ("freeboard", [7]), "free_6": ("freeboard", [6]), "free_5_0": ("freeboard", range(6)), "free_all": ("freeboard", range(8))}
MOLE_SEGMENTS = {"bed_7": ("bed", [7]), "bed_6_0": ("bed", list(range(7))), "free_7": ("freeboard", [7]), "free_6": ("freeboard", [6]), "free_5_0": ("freeboard", list(range(6)))}
S71 = {"R1": "[-393.5,-110.5]", "R2": 131.4, "R3": 172.5, "R4": -74.9, "R5": -283.0, "R6": -241.9, "R7": -519.4, "R8": -41.1, "R9": 206.3, "R10": "<0 (no value)", "R11": ">0 (no value)"}
_CAP = {}
def _sha(path: Path) -> str: return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "MISSING"
def expected_hashes() -> dict:
    doc = json.loads(T41.read_text(encoding="utf-8"))
    return {"case": {"path": "data/cases/vtt_pressurized.json", "expected": doc["identity"]["case_sha256"]},
            "A": {"dir": ".scratch/t31", "expected": doc["snapshots"]["A"]["verification"]["expected"]},
            "C": {"dir": ".scratch/t40-hotstart", "expected": doc["snapshots"]["C"]["verification"]["expected"]}}
def verify() -> dict:
    exp = expected_hashes(); got = _sha(CASE); mism = []; case_ok = got != "MISSING" and got == exp["case"]["expected"]
    if not case_ok: mism.append("vtt_pressurized.json")
    ver = {"case": {"path": exp["case"]["path"], "expected": exp["case"]["expected"], "actual": got, "status": "OK" if case_ok else ("MISSING" if got == "MISSING" else "HASH_MISMATCH")}}
    for key in ("A", "C"):
        files = {}
        for name in FILES:
            g, w = _sha(SNAPS[key] / name), exp[key]["expected"][name]; ok = g != "MISSING" and g == w
            files[name] = {"expected": w, "actual": g, "status": "OK" if ok else ("MISSING" if g == "MISSING" else "HASH_MISMATCH")}
            if not ok: mism.append(f"{key}/{name}")
        ver[key] = {"dir": exp[key]["dir"], "files": files, "status": "OK" if all(v["status"] == "OK" for v in files.values()) else "MISSING"}
    ver.update({"status": "OK" if not mism else "MISSING", "mismatch": mism}); return ver
def evaluate(key: str) -> dict:
    folder = SNAPS[key]; vector = np.load(folder / "state.npz")["x"]; frozen = pickle.loads((folder / "frozen.pkl").read_bytes())
    run = json.loads((folder / "run.json").read_text(encoding="utf-8")); _CAP.clear(); box, original = [], residual_mod.energy_residual
    original_ashes = residual_mod._Context.ashes
    def catch_ashes(self):
        _CAP.update({n: np.array(getattr(self, n), copy=True) for n in ("ash_release_free", "ash_release_hover", "ash_migration_free", "ash_migration_hover", "char_drift", "ash_drift")})
        return original_ashes(self)
    def record(*args, **kwargs):
        box.append([np.array(a, dtype=float, copy=True) if isinstance(a, np.ndarray) else a for a in args]); return original(*args, **kwargs)
    residual_mod.energy_residual = record; residual_mod._Context.ashes = catch_ashes
    try: result = evaluate_residual(vector, frozen, ledger=True)
    finally: residual_mod.energy_residual = original; residual_mod._Context.ashes = original_ashes; assert len(box) == 2, "energy_residual 应只被调用两次（床区、自由空间）"
    return {"frozen": frozen, "state": unpack_state(vector, frozen), "run": run, "result": result, "box": box,
            "ash": {k: np.array(v, copy=True) for k, v in _CAP.items()}}
def gas_enthalpy(flow, temperature: float) -> float: return float(sum(float(flow[i]) * hj(n, temperature) for i, n in enumerate(GS)))
def stream_vals(gas, char: float, ash: float, fuel: float, temperature: float, frozen) -> dict:
    gt = gas_enthalpy(gas, temperature); total = (gt + char * ch_h(temperature) + ash * ash_cp() * (temperature - T0)
             + fuel * (frozen.fuel_formation_j_per_kg + frozen.fuel_heat_capacity_j_per_kg_k * (temperature - T0)))
    ref = gas_enthalpy(gas, T0) + char * ch_h(T0) + fuel * frozen.fuel_formation_j_per_kg
    return {"total": total, "ref": ref, "sens": total - ref, "gas": gt, "solid": total - gt}
def _temp_at(tkey, zone, cell, frozen, tmap) -> float:
    if tkey == "cell": return float(tmap["bed" if zone == "bed" else "free"][cell])
    return float(tmap["bed"][0] if tkey == "bed0" else tmap["free"][frozen.n_freeboard - 1] if tkey == "free_bottom" else tmap[tkey])
def _stream(comp, frozen, zone, cell, tmap) -> dict: gas, char, ash, fuel, tkey = comp; return stream_vals(gas, char, ash, fuel, _temp_at(tkey, zone, cell, frozen, tmap), frozen)
def raw_streams(frozen, state, result, ash):
    nb, nf = frozen.n_bed, frozen.n_freeboard; kk = frozen.n_class - 1; inv = {"bed": [], "freeboard": []}
    for zone, n in (("bed", nb), ("freeboard", nf)):
        for c in range(n):
            if zone == "bed":
                inert = float(result.m_inert_bed_kg[c]); scale = frozen.m_dot_ab_kg_s[c] / frozen.geometric_mass_kg[c]
                v = {"gas": state.bed_gas_mol_s[c, 0] + state.bed_gas_mol_s[c, 1], "cu": float((frozen.k_auf_per_s[c] * state.bed_char_kg[c]).sum()),
                     "au": float(frozen.k_auf_per_s[c] * inert), "fu": float(frozen.fuel_up_bed_kg_s[c].sum()), "cd": float((scale * state.bed_char_kg[c]).sum()),
                     "ad": float(scale * inert), "fd": float(frozen.fuel_down_bed_kg_s[c].sum()), "lc": float(frozen.drain_char_kg_s.sum()) if c == nb - 1 else 0.0,
                     "la": float(frozen.drain_ash_kg_s) if c == nb - 1 else 0.0, "lf": float(frozen.fuel_exit_bed_kg_s[c].sum())}
            else:
                a, ab = frozen.a_free_per_s[c], frozen.b_free_per_s[c] + frozen.c_down_per_s[c]
                tc = sum(float(frozen.theta_down[c, k]) * (result.char_migration_free_kg_s[c, k + 1] + result.char_migration_hover_kg_s[c, k + 1]) for k in range(kk))
                ta = sum(float(frozen.theta_down[c, k]) * (ash["ash_migration_free"][c, k + 1] + ash["ash_migration_hover"][c, k + 1]) for k in range(kk))
                v = {"gas": state.freeboard_gas_mol_s[c], "cu": float((a * state.freeboard_char_free_kg[c]).sum() + ash["char_drift"][c].sum()),
                     "au": float((a * state.freeboard_ash_free_kg[c]).sum() + ash["ash_drift"][c].sum()), "fu": float(frozen.fuel_up_free_kg_s[c].sum()),
                     "cd": float((ab * state.freeboard_char_free_kg[c]).sum()) + tc, "ad": float((ab * state.freeboard_ash_free_kg[c]).sum()) + ta,
                     "fd": float(frozen.fuel_down_free_kg_s[c].sum()), "lc": 0.0, "la": 0.0, "lf": 0.0}
            inv[zone].append(v)
    streams = {}
    for zone, n in (("bed", nb), ("freeboard", nf)):
        up, down, leave, ext = [], [], [], []
        for i, v in enumerate(inv[zone]):
            up.append([(v["gas"], v["cu"], v["au"], v["fu"], "cell")]); down.append([(ZERO, v["cd"], v["ad"], v["fd"], "cell")]); leave.append([(ZERO, v["lc"], v["la"], v["lf"], "cell")])
            if zone == "bed" and i == nb - 1: ext.append([(frozen.primary_feed_mol_s, 0.0, 0.0, 0.0, "primary"), (ZERO, 0.0, 0.0, float(frozen.fuel_feed_kg_s.sum()), "fuel_feed")])
            elif zone == "bed" and i == 0: vf = inv["freeboard"][nf - 1]; ext.append([(ZERO, vf["cd"], vf["ad"], vf["fd"], "free_bottom")])
            elif zone == "freeboard" and i == nf - 1: vb = inv["bed"][0]; ext.append([(vb["gas"], vb["cu"], vb["au"], vb["fu"], "bed0")])
            elif zone == "freeboard" and i == frozen.secondary_balance_index: ext.append([(frozen.secondary_feed_mol_s, 0.0, 0.0, 0.0, "secondary")])
            else: ext.append([])
        streams[zone] = {"up": up, "down": down, "leave": leave, "ext": ext}
    return inv, streams
def redirect_items(frozen, state, result, ash):
    if frozen.hover_closure == "A": return ()
    return redirect_ledger(frozen, state, result.char_migration_free_kg_s, result.char_migration_hover_kg_s,
                           ash["ash_migration_free"], ash["ash_migration_hover"], ash["ash_release_free"], ash["ash_release_hover"])
def redirect_tables(items, state, frozen, free_override=None):
    red, rref, rsens, srcs = {}, {}, {}, []; free = state.freeboard_temperature_k if free_override is None else np.asarray(free_override, float)
    for item in items:
        zone, index = item["undo"]; zone = "freeboard" if zone == "free" else zone
        cands = [i for i in range(frozen.n_freeboard) if float(state.freeboard_temperature_k[i]) == float(item["temperature"])]
        if len(cands) != 1: raise ValueError("改送源格温度不唯一，无法追溯源温")
        src = cands[0]; srcs.append(src); vals = stream_vals(ZERO, float(item["char"]), float(item["ash"]), float(item["fuel"]), float(free[src]), frozen)
        for book, key in ((red, "total"), (rref, "ref"), (rsens, "sens")): book[(zone, index)] = book.get((zone, index), 0.0) - vals[key]
    return red, rref, rsens, srcs
def compute_cells(frozen, state, result, box, ash, free=None, bed=None, wall_override=None) -> dict:
    nb, nf = frozen.n_bed, frozen.n_freeboard; inv, streams = raw_streams(frozen, state, result, ash); items = redirect_items(frozen, state, result, ash)
    red, red_ref, red_sens, srcs = redirect_tables(items, state, frozen, free)
    tmap = {"bed": state.bed_temperature_k if bed is None else np.asarray(bed, float), "free": state.freeboard_temperature_k if free is None else np.asarray(free, float),
            "primary": float(frozen.primary_temperature_k), "secondary": float(frozen.secondary_temperature_k), "fuel_feed": float(frozen.fuel_feed_temperature_k)}
    slots = {(s.zone, s.balance_index): float(v) for s, v in zip(result.slots, result.values) if s.kind == "temperature"}; rows, max_gap, max_cap, max_wall = [], 0.0, 0.0, 0.0
    for zone, n, height, ratio, args in (("bed", nb, frozen.bed_height_m, getattr(frozen, "wall_kw_bed_ratio", 1.0), box[0]), ("freeboard", nf, frozen.freeboard_height_m, 1.0, box[1])):
        st = streams[zone]; uv = [_stream(st["up"][i][0], frozen, zone, i, tmap) for i in range(n)]
        dv = [_stream(st["down"][i][0], frozen, zone, i, tmap) for i in range(n)]; lv = [_stream(st["leave"][i][0], frozen, zone, i, tmap) for i in range(n)]; ev = []
        for i in range(n):
            acc = {k: 0.0 for k in ZV}
            for comp in st["ext"][i]:
                val = _stream(comp, frozen, zone, i, tmap)
                for k in acc: acc[k] += val[k]
            ev.append(acc)
        external, _rec, up_arg, down_arg, leave_arg, wall_arg, _exch = [np.asarray(x, dtype=float) for x in args]
        for i in range(n):
            below = uv[i + 1] if i + 1 < n else ZV; above = dv[i - 1] if i >= 1 else ZV; ins, outs = (ev[i], below, above), (uv[i], dv[i], lv[i])
            net = {k: sum(x[k] for x in ins) - sum(x[k] for x in outs) for k in ZV}; T = float(tmap["bed" if zone == "bed" else "free"][i])
            area = warea(zone, i, n, height, frozen.bed_diameter_m, frozen.freeboard_diameter_m)
            q_w = wall_override[zone][i] if wall_override is not None else frozen.k_w_w_m2_k * (ratio if zone == "bed" else 1.0) * area * (T - T0)
            h_red = red.get((zone, i), 0.0); rebuilt = net["sens"] + net["ref"] + h_red - q_w; slot = slots[(zone, i)]
            cap = float(external[i] + (up_arg[i + 1] if i + 1 < n else 0.0) + (down_arg[i - 1] if i >= 1 else 0.0) - up_arg[i] - down_arg[i] - leave_arg[i] - wall_arg[i])
            max_gap = max(max_gap, abs(rebuilt - slot)); max_cap = max(max_cap, abs(cap - slot))
            if wall_override is None: max_wall = max(max_wall, abs(q_w - wall_arg[i]))
            rows.append({"zone": zone, "cell": i, "T_K": T, "H_sens_W": net["sens"], "H_net0_W": net["ref"], "H_redirect_W": h_red,
                "H_red_ref_W": red_ref.get((zone, i), 0.0), "Q_W": q_w, "rebuilt_W": rebuilt, "slot_W": slot, "assembly_args_W": cap,
                "H_ext_W": ev[i]["total"], "H_below_W": below["total"], "H_above_W": above["total"], "H_up_W": -uv[i]["total"],
                "H_down_W": -dv[i]["total"], "H_leave_W": -lv[i]["total"], "gas_up_W": uv[i]["gas"], "solid_up_W": uv[i]["solid"],
                "solid_down_W": dv[i]["solid"]})
    cancel = {}
    for zone in ("bed", "freeboard"):
        zr = [r for r in rows if r["zone"] == zone]; n = len(zr); d_up = sum(-zr[i]["H_up_W"] for i in range(1, n)) - sum(zr[i]["H_below_W"] for i in range(n - 1))
        d_dn = sum(-zr[i]["H_down_W"] for i in range(n - 1)) - sum(zr[i]["H_above_W"] for i in range(1, n)); cancel[zone] = {"up_W": d_up, "down_W": d_dn, "max_abs_W": max(abs(d_up), abs(d_dn))}
    bed0 = next(r for r in rows if r["zone"] == "bed" and r["cell"] == 0); free7 = next(r for r in rows if r["zone"] == "freeboard" and r["cell"] == nf - 1)
    cross = {"bed0_to_free7_pair_W": bed0["H_up_W"] + free7["H_ext_W"], "free7_to_bed0_pair_W": free7["H_down_W"] + bed0["H_ext_W"]}
    feeds = (sum(_stream(c, frozen, "bed", nb - 1, tmap)["total"] for c in streams["bed"]["ext"][nb - 1])
             + sum(_stream(c, frozen, "freeboard", frozen.secondary_balance_index, tmap)["total"] for c in streams["freeboard"]["ext"][frozen.secondary_balance_index]))
    top = _stream(streams["freeboard"]["up"][0][0], frozen, "freeboard", 0, tmap)["total"]; bed_out = sum(_stream(streams["bed"]["leave"][i][0], frozen, "bed", i, tmap)["total"] for i in range(nb))
    wall_total, red_total = sum(r["Q_W"] for r in rows), -sum(red.values()); ext_bal = feeds - top - bed_out - wall_total - red_total
    sum_slots, sum_rebuilt = sum(r["slot_W"] for r in rows), sum(r["rebuilt_W"] for r in rows)
    return {"rows": rows, "inv": inv, "streams": streams, "items": items, "srcs": srcs, "red": red, "red_ref": red_ref, "red_sens": red_sens, "slots": slots,
            "max_gap_W": max_gap, "max_cap_W": max_cap, "max_wall_W": max_wall, "cancel": cancel, "cross": cross, "feeds_W": feeds, "top_W": top, "bed_out_W": bed_out,
            "wall_total_W": wall_total, "red_total_W": red_total, "ext_bal_W": ext_bal, "sum_slots_W": sum_slots, "sum_rebuilt_W": sum_rebuilt,
            "furnace_pair_gap_W": sum_slots - ext_bal, "furnace_rebuilt_gap_W": sum_rebuilt - ext_bal}
def _group_of(rec) -> str:
    r, z, ph = rec["reaction"], rec["zone"], rec["phase"]
    if r == "R2": return "R2_bed" if z == "bed" else ("R2_hover" if ph == "hover" else "R2_free")
    return "R1_R3_R4" if r in ("R1", "R3", "R4") else "R5_R6_R7_R10" if r in ("R5", "R6", "R7", "R10") else "R8_R9_R11"
def reaction_heat(result, state) -> dict:
    by_group, local = {g: 0.0 for g in GROUPS}, {g: 0.0 for g in GROUPS}; by_cell, r11, r11_local, combos = {}, {}, {}, set()
    for rec in result.ledger:
        z, cell = rec["zone"], int(rec["cell"]); T = float((state.bed_temperature_k if z == "bed" else state.freeboard_temperature_k)[cell])
        q0 = -sum((float(q) * M_C * ch_h(T0) if n == "C" else float(q) * hj(n, T0)) for n, q in rec["q"].items())
        qt = -sum((float(q) * M_C * ch_h(T) if n == "C" else float(q) * hj(n, T)) for n, q in rec["q"].items())
        g, r = _group_of(rec), rec["reaction"]; by_group[g] += q0; local[g] += qt; by_cell.setdefault(f"{'Bed' if z == 'bed' else 'Free'}_{cell}", {x: 0.0 for x in GROUPS})[g] += q0
        if r == "R11": tar = rec["tar"] or "None"; r11[tar] = r11.get(tar, 0.0) + q0; r11_local[tar] = r11_local.get(tar, 0.0) + qt
        combos.add((r, rec["phi"] if r == "R1" else None, rec["tar"] if r in ("R10", "R11") else None))
    model = {}
    for r, phi, tar in combos:
        stoich = reaction_stoichiometry(r, phi_c=phi, tar=tar); dh = sum(nu * (M_C * ch_h(T0) if n == "C" else hj(n, T0)) for n, nu in stoich.items()) / 1000.0
        if r == "R1": model.setdefault("R1", []).append(dh)
        else: model[r if r not in ("R10", "R11") else f"{r}_{tar}"] = dh
    if "R1" in model: vals = model["R1"]; model["R1"] = {"min": min(vals), "max": max(vals), "n_unique_phi": len(vals)}
    return {"by_group_W": by_group, "by_group_local_W": local, "by_cell_W": by_cell, "R11_by_tar_W": r11, "R11_by_tar_local_W": r11_local,
            "total_W": sum(by_group.values()), "total_local_W": sum(local.values()), "model_dh_kJ_per_mol": model, "printed_S71_kJ_per_mol": S71}
def segment_summary(rows, rh) -> dict:
    rmap = {(r["zone"], r["cell"]): r for r in rows}; out = {}
    for name, (zone, cells) in SEGMENTS.items():
        rs = [rmap[(zone, int(c))] for c in cells]; pref = "Bed" if zone == "bed" else "Free"; groups = {g: sum(rh["by_cell_W"][f"{pref}_{int(c)}"][g] for c in cells) for g in GROUPS}
        item = {k: sum(r[k] for r in rs) for k in ("H_sens_W", "H_net0_W", "H_redirect_W", "Q_W", "rebuilt_W", "slot_W")}
        item |= {"cells": [int(c) for c in cells], "R2_W": sum(groups[g] for g in ("R2_bed", "R2_free", "R2_hover")),
                 "other_reaction_W": sum(groups[g] for g in ("R1_R3_R4", "R5_R6_R7_R10", "R8_R9_R11"))}
        item["Q_r0_W"] = item["R2_W"] + item["other_reaction_W"]; out[name] = item
    return out
def mole_balance(frozen, state, result) -> dict:
    def rxn(zone, cells, sp=None):
        return sum((float(rec["q"].get(sp, 0.0)) if sp else sum(float(q) for n, q in rec["q"].items() if n in IDX)) for rec in result.ledger if rec["zone"] == zone and int(rec["cell"]) in cells)
    flows = {"bed_7": (frozen.primary_feed_mol_s, state.bed_gas_mol_s[7].sum(axis=0)), "bed_6_0": (state.bed_gas_mol_s[7].sum(axis=0), state.bed_gas_mol_s[0].sum(axis=0)),
             "free_7": (state.bed_gas_mol_s[0].sum(axis=0), state.freeboard_gas_mol_s[7]), "free_6": (state.freeboard_gas_mol_s[7] + frozen.secondary_feed_mol_s, state.freeboard_gas_mol_s[6]),
             "free_5_0": (state.freeboard_gas_mol_s[6], state.freeboard_gas_mol_s[0])}
    out = {}
    for name, (zone, cells) in MOLE_SEGMENTS.items():
        cs = set(cells); inf, outf = flows[name]; pyro = np.sum((frozen.pyro_bed_mol_s if zone == "bed" else frozen.pyro_freeboard_mol_s)[cells], axis=0)
        row = {sp: {"in_mol_s": float(inf[IDX[sp]]), "out_mol_s": float(outf[IDX[sp]]), "net_source_mol_s": float(outf[IDX[sp]] - inf[IDX[sp]]), "pyro_mol_s": float(pyro[IDX[sp]]),
                    "reaction_net_mol_s": rxn(zone, cs, sp), "closure_mol_s": float(outf[IDX[sp]] - inf[IDX[sp]] - pyro[IDX[sp]] - rxn(zone, cs, sp))} for sp in ("CO", "H2O")}
        row["total"] = {"in_mol_s": float(inf.sum()), "out_mol_s": float(outf.sum()), "net_source_mol_s": float(outf.sum() - inf.sum()), "pyro_mol_s": float(pyro.sum()),
                        "reaction_net_mol_s": rxn(zone, cs), "closure_mol_s": float(outf.sum() - inf.sum() - pyro.sum() - rxn(zone, cs))}; out[name] = row
    out["outlets"] = {}
    for nm, flow in (("bed_7_out", state.bed_gas_mol_s[7].sum(axis=0)), ("bed_0_out", state.bed_gas_mol_s[0].sum(axis=0)),
                     ("free_7_out", state.freeboard_gas_mol_s[7]), ("free_6_out", state.freeboard_gas_mol_s[6]),
                     ("free_0_out", state.freeboard_gas_mol_s[0])):
        total = float(flow.sum()); out["outlets"][nm] = {"F_tot_mol_s": total, "CO_mol_s": float(flow[IDX["CO"]]), "H2O_mol_s": float(flow[IDX["H2O"]]),
                              "y_CO": float(flow[IDX["CO"]] / total), "y_H2O": float(flow[IDX["H2O"]] / total)}
    return out
def wall_arrays(frozen, k_w: float, Tbed, Tfree) -> dict:
    return {zone: np.array([k_w * warea(zone, i, len(temps), height, frozen.bed_diameter_m, frozen.freeboard_diameter_m) * (float(temps[i]) - T0) for i in range(len(temps))])
            for zone, temps, height in (("bed", Tbed, frozen.bed_height_m), ("freeboard", Tfree, frozen.freeboard_height_m))}
def reference_field(cacc, frozen, state, result, box, ash, frozenA, Tfree_ref) -> dict:
    Tbed, Tfree = np.asarray(state.bed_temperature_k, float), np.asarray(Tfree_ref, float); unit = wall_arrays(frozen, 1.0, Tbed, Tfree)
    S_bed, S_free = float(unit["bed"].sum()), float(unit["freeboard"].sum()); k_new = 21700.0 / (S_bed + S_free)
    q_norm, q_fixed = wall_arrays(frozen, k_new, Tbed, Tfree), wall_arrays(frozenA, float(frozenA.k_w_w_m2_k), Tbed, Tfree)
    new = compute_cells(frozen, state, result, box, ash, free=Tfree, bed=Tbed, wall_override=q_norm)
    old_map, new_map = {(r["zone"], r["cell"]): r for r in cacc["rows"]}, {(r["zone"], r["cell"]): r for r in new["rows"]}; cells, P = [], {}
    for zone, temps in (("bed", Tbed), ("freeboard", Tfree)):
        for i in range(len(temps)):
            o, cur = old_map[(zone, i)], new_map[(zone, i)]; p = cur["rebuilt_W"] - o["rebuilt_W"]; P[(zone, i)] = p
            cells.append({"zone": zone, "cell": i, "T_old_K": o["T_K"], "T_ref_K": cur["T_K"], "H_sens_new_W": cur["H_sens_W"],
                "H_redirect_new_W": cur["H_redirect_W"], "Q_W_new": cur["Q_W"], "Q_W_fixed_A": float(q_fixed[zone][i]),
                "fixed_minus_norm_W": float(q_fixed[zone][i] - q_norm[zone][i]), "additional_power_W": p})
    old_bed_wall, old_free_wall = sum(r["Q_W"] for r in cacc["rows"] if r["zone"] == "bed"), sum(r["Q_W"] for r in cacc["rows"] if r["zone"] == "freeboard")
    new_bed_wall, new_free_wall = float(q_norm["bed"].sum()), float(q_norm["freeboard"].sum()); fixed_bed, fixed_free = float(q_fixed["bed"].sum()), float(q_fixed["freeboard"].sum())
    q_bed_r1 = 21700.0 * S_bed / (S_bed + S_free); b0o, b0n = old_map[("bed", 0)], new_map[("bed", 0)]
    f7o, f7n = old_map[("freeboard", frozen.n_freeboard - 1)], new_map[("freeboard", frozen.n_freeboard - 1)]
    return {"T_ref_bed_K": [float(x) for x in Tbed], "T_ref_freeboard_K": [float(x) for x in Tfree], "S_bed_m2_K": S_bed, "S_free_m2_K": S_free,
            "k_w_norm_new": k_new, "Q_W_norm_total_W": new_bed_wall + new_free_wall, "cells": cells,
            "additional_power_segments_W": {n: float(sum(P[(z, int(c))] for c in cs_)) for n, (z, cs_) in SEGMENTS.items()},
            "additional_power_all_freeboard_W": float(sum(P[("freeboard", i)] for i in range(frozen.n_freeboard))),
            "additional_power_total_W": float(sum(P.values())),
            "bed_interface": {"bed0_up_delta_W": (-b0n["H_up_W"]) - (-b0o["H_up_W"]), "bed0_up_gas_delta_W": b0n["gas_up_W"] - b0o["gas_up_W"],
                              "bed0_up_solid_delta_W": b0n["solid_up_W"] - b0o["solid_up_W"], "free7_down_delta_W": (-f7n["H_down_W"]) - (-f7o["H_down_W"])},
            "bed_wall": {"old_W": old_bed_wall, "new_W": new_bed_wall, "delta_W": new_bed_wall - old_bed_wall},
            "free_wall": {"old_W": old_free_wall, "new_W": new_free_wall, "delta_W": new_free_wall - old_free_wall},
            "fixed_A_on_Tref": {"q_w_bed_W": fixed_bed, "q_w_freeboard_W": fixed_free, "q_w_total_W": fixed_bed + fixed_free,
                                "fixed_minus_norm": {"bed_W": fixed_bed - new_bed_wall, "freeboard_W": fixed_free - new_free_wall, "total_W": fixed_bed + fixed_free - 21700.0}},
            "adr0061": {"r_W_1": {"bed_W": q_bed_r1, "freeboard_W": 21700.0 - q_bed_r1}, "limit_r_W_to_0_plus": {"bed_W": 0.0, "freeboard_W": 21700.0},
                        "max_transfer_bed_to_free_W": q_bed_r1, "bed_cooling_reduction_W": q_bed_r1, "fixed_A_bed_minus_r1_W": fixed_bed - q_bed_r1,
                        "fixed_A_free_minus_r1_W": fixed_free - (21700.0 - q_bed_r1)},
            "T_FRB_K": {"ref_mean": float(np.mean(Tfree)), "T41_A": float(np.mean(state.freeboard_temperature_k))}}
def _rel(value: float, ref: float, scale: float) -> float: return abs(float(value) - float(ref)) / (abs(float(ref)) if float(ref) != 0.0 else float(scale))
def _gate(gates, where: str, diff: float, scale: float) -> dict:
    norm = abs(float(diff)) / float(scale); gates.append({"where": where, "norm": norm, "ok": norm <= GATE}); return gates[-1]
def _anchor(where, got, ref, scale): return {"where": where, "value": got, "reference": ref, "rel": _rel(got, ref, scale)}
def _die(code: int, token: str) -> None: print(token); raise SystemExit(code)
def _write(payload: dict) -> None: OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_: _die(1, "TIMEOUT 300 s")); signal.setitimer(signal.ITIMER_REAL, 300.0)
    try: _run()
    finally: signal.setitimer(signal.ITIMER_REAL, 0.0)
def _run() -> None:
    ver = verify()
    if ver["status"] != "OK":
        _write({"task": "T46", "verification": ver, "gates": {"hashes": {"status": "BLOCKED_MISSING_SNAPSHOT", "mismatch": ver["mismatch"]}}}); _die(2, "BLOCKED_MISSING_SNAPSHOT")
    physical = assemble_case(CASE, "1").physical; n_ref, m_ref, q_ref = (float(x) for x in _references(physical))
    data = {k: evaluate(k) for k in ("A", "C")}; rh = {k: reaction_heat(data[k]["result"], data[k]["state"]) for k in ("A", "C")}
    acc = {k: compute_cells(data[k]["frozen"], data[k]["state"], data[k]["result"], data[k]["box"], data[k]["ash"]) for k in ("A", "C")}
    seg = {k: segment_summary(acc[k]["rows"], rh[k]) for k in ("A", "C")}; mole = {k: mole_balance(data[k]["frozen"], data[k]["state"], data[k]["result"]) for k in ("A", "C")}
    cmap, amap = {(r["zone"], r["cell"]): r for r in acc["C"]["rows"]}, {(r["zone"], r["cell"]): r for r in acc["A"]["rows"]}
    num_keys = ("H_sens_W", "H_net0_W", "H_redirect_W", "H_red_ref_W", "Q_W", "rebuilt_W", "slot_W", "gas_up_W", "solid_up_W", "solid_down_W")
    c_minus_a_cells = [{"zone": z, "cell": i, "T_K": cmap[(z, i)]["T_K"] - amap[(z, i)]["T_K"],
                        **{k: cmap[(z, i)][k] - amap[(z, i)][k] for k in num_keys}} for z in ("bed", "freeboard") for i in range(8)]
    seg_delta = {n: {k: seg["C"][n][k] - seg["A"][n][k] for k in seg["A"][n] if k != "cells"} for n in SEGMENTS}; interfaces = []
    for zlo, ilo, zup, iup in ([("bed", i, "bed", i - 1) for i in range(7, 0, -1)] + [("bed", 0, "freeboard", 7)] + [("freeboard", i, "freeboard", i - 1) for i in range(7, 0, -1)]):
        a = {"gas_up_W": amap[(zlo, ilo)]["gas_up_W"], "solid_up_W": amap[(zlo, ilo)]["solid_up_W"], "solid_down_W": amap[(zup, iup)]["solid_down_W"]}
        c = {"gas_up_W": cmap[(zlo, ilo)]["gas_up_W"], "solid_up_W": cmap[(zlo, ilo)]["solid_up_W"], "solid_down_W": cmap[(zup, iup)]["solid_down_W"]}
        interfaces.append({"interface": f"{zlo}_{ilo}/{zup}_{iup}", "A": a, "C": c, "C_minus_A": {k: c[k] - a[k] for k in a}})
    fA, fC, sA, sC = data["A"]["frozen"], data["C"]["frozen"], data["A"]["state"], data["C"]["state"]
    fixed_A_on_C = wall_arrays(fC, float(fA.k_w_w_m2_k), sC.bed_temperature_k, sC.freeboard_temperature_k); old_wall_c = {"bed_W": sum(r["Q_W"] for r in acc["C"]["rows"] if r["zone"] == "bed"),
                  "freeboard_W": sum(r["Q_W"] for r in acc["C"]["rows"] if r["zone"] == "freeboard")}
    old_wall_c["total_W"] = old_wall_c["bed_W"] + old_wall_c["freeboard_W"]; fixed_q = {"k_w_w_m2_k": float(fA.k_w_w_m2_k), "q_w_bed_W": float(fixed_A_on_C["bed"].sum()),
               "q_w_freeboard_W": float(fixed_A_on_C["freeboard"].sum()),
               "q_w_total_W": float(fixed_A_on_C["bed"].sum() + fixed_A_on_C["freeboard"].sum())}
    fixed_q["delta_vs_21700_W"] = fixed_q["q_w_total_W"] - 21700.0; fixed_q["delta_vs_C_original_W"] = {"bed_W": fixed_q["q_w_bed_W"] - old_wall_c["bed_W"],
                                        "freeboard_W": fixed_q["q_w_freeboard_W"] - old_wall_c["freeboard_W"],
                                        "total_W": fixed_q["q_w_total_W"] - old_wall_c["total_W"]}
    ref = reference_field(acc["C"], fC, sC, data["C"]["result"], data["C"]["box"], data["C"]["ash"], fA, sA.freeboard_temperature_k)
    mA,mC=float(np.mean(sA.freeboard_temperature_k)),float(np.mean(sC.freeboard_temperature_k)); ref["T_FRB_K"] |= {"T41_A": mA, "T41_C": mC, "delta_C_minus_A_K": mC - mA, "ref_minus_C_K": mA - mC}
    zero_power = max(abs(c["additional_power_W"]) for c in reference_field(acc["C"], fC, sC, data["C"]["result"], data["C"]["box"], data["C"]["ash"], fA, sC.freeboard_temperature_k)["cells"])
    path_gates, material_abs = [], 0.0
    for key in ("A", "C"):
        frozen, state, result = data[key]["frozen"], data[key]["state"], data[key]["result"]; led_bed = np.zeros((frozen.n_bed, 2, len(GS))); led_free = np.zeros((frozen.n_freeboard, len(GS)))
        for rec in result.ledger:
            z, c, ph = rec["zone"], int(rec["cell"]), rec["phase"]
            for name, q in rec["q"].items():
                if name != "C":
                    if z == "bed": led_bed[c, 0 if ph == "suspension" else 1, IDX[name]] += float(q)
                    else: led_free[c, IDX[name]] += float(q)
        _gate(path_gates, f"{key} reaction_bed ledger", float(np.max(np.abs(led_bed - result.reaction_bed))), n_ref)
        _gate(path_gates, f"{key} reaction_free ledger", float(np.max(np.abs(led_free - result.reaction_free))), n_ref)
        slots = {(s.zone, s.balance_index, s.phase, s.species): float(v) for s, v in zip(result.slots, result.values) if s.kind == "gas_outflow"}
        for row in gas_residual_rows(frozen, state, result, result.ledger):
            z, c, ph = row["zone"], row["cell"], row["phase"]; ph_slot = "gas" if z == "freeboard" else ph
            for sp in ("CO", "H2O"):
                sv = slots[(z, c, ph_slot, sp)]; _gate(path_gates, f"{key} {z}_{c}_{ph}_{sp} path", float(row["residual"][IDX[sp]] - sv), n_ref); material_abs = max(material_abs, abs(sv))
    rec_gates, red_gates, blocks = [], [], {}
    for key in ("A", "C"):
        a, frozen, run, result = acc[key], data[key]["frozen"], data[key]["run"], data[key]["result"]
        checks = (("cell max reconstruction", a["max_gap_W"]), ("captured assembly args", a["max_cap_W"]),
                  ("wall formula", a["max_wall_W"]), ("internal cancel", max(v["max_abs_W"] for v in a["cancel"].values())),
                  ("cross interface", max(abs(v) for v in a["cross"].values())), ("furnace external pair", a["furnace_pair_gap_W"]),
                  ("furnace external rebuilt", a["furnace_rebuilt_gap_W"]), ("furnace energy_gap_w", float(result.energy_gap_w)))
        for name, diff in checks: _gate(rec_gates, f"{key} {name}", diff, q_ref); ratios = block_ratios(result.values, _blocks(frozen, n_ref, m_ref, q_ref))
        blocks[key] = {n: {"recomputed": float(ratios[n]), "run_json": float(run["ratios"][n]),
                           "abs_diff": abs(float(ratios[n]) - float(run["ratios"][n])),
                           "bitwise_equal": float(ratios[n]) == float(run["ratios"][n])} for n in ("gas", "solid", "energy")}
        _gate(red_gates, f"{key} redirect cell sum vs result", -sum(r["H_redirect_W"] for r in a["rows"]) - float(result.redirect_enthalpy_w), q_ref)
    t41, t40 = json.loads(T41.read_text(encoding="utf-8")), json.loads(T40.read_text(encoding="utf-8")); wr = t41["wall_reference"]; anchor_gates = []
    fixed_fields = (("k_w_w_m2_k", fixed_q["k_w_w_m2_k"]), ("q_w_bed_w", fixed_q["q_w_bed_W"]),
                    ("q_w_freeboard_w", fixed_q["q_w_freeboard_W"]), ("q_w_total_w", fixed_q["q_w_total_W"]),
                    ("delta_vs_21700_w", fixed_q["delta_vs_21700_W"]))
    anchor_gates += [_anchor(f"T41 wall_reference {f}", got, wr[f], 1.0 if f == "k_w_w_m2_k" else q_ref) for f, got in fixed_fields]
    for f, got in (("q_w_bed_w", old_wall_c["bed_W"]), ("q_w_freeboard_w", old_wall_c["freeboard_W"]), ("total_w", old_wall_c["total_W"])):
        anchor_gates.append(_anchor(f"T40 wall.HOT {f}", got, t40["wall"]["HOT"][f], q_ref))
    for key in ("A", "C"):
        arrs = {"bed": data[key]["state"].bed_temperature_k, "freeboard": data[key]["state"].freeboard_temperature_k}; anchor_gates += [_anchor(f"T41 T_K {key} {kk}",
            float(arrs["bed" if kk.startswith("bed") else "freeboard"][int(kk.split("_")[1])]), val, 1.0)
            for kk, val in t41["segments"][key]["T_K"].items()]
    rC = data["C"]["result"]; item_energy = sum(stream_vals(ZERO, float(it["char"]), float(it["ash"]), float(it["fuel"]), float(it["temperature"]), fC)["total"]
                      for it in acc["C"]["items"])
    item_char = sum(float(it["char"]) for it in acc["C"]["items"]); anchor_gates += [_anchor(w, got, refv, scale) for w, got, refv, scale in (
        ("T41 A redirect_enthalpy_w", float(data["A"]["result"].redirect_enthalpy_w), t41["freeboard"]["A"]["redirect_enthalpy_w"], q_ref),
        ("T41 C redirect_enthalpy_w", float(rC.redirect_enthalpy_w), t41["freeboard"]["C"]["redirect_enthalpy_w"], q_ref),
        ("T40 C redirect_enthalpy_w", float(rC.redirect_enthalpy_w), t40["carbon"]["HOT"]["total"]["redirect_enthalpy_w"], q_ref),
        ("T40 C redirect_char_kg_s", item_char, t40["carbon"]["HOT"]["total"]["redirect_char_kg_s"], m_ref))]
    _gate(red_gates, "C redirect items enthalpy vs result", item_energy - float(rC.redirect_enthalpy_w), q_ref)
    ok = lambda rows: all(r["ok"] for r in rows); blocks_ok = all(v["bitwise_equal"] for k in blocks for v in blocks[k].values())
    gates = {"hashes": {"status": "OK", "files": "7/7"}, "reconstruction": {"status": "OK" if ok(rec_gates) else "FAIL", "max_norm": max(r["norm"] for r in rec_gates), "rows": rec_gates},
             "path_ledger": {"status": "OK" if ok(path_gates) else "FAIL", "max_norm": max(r["norm"] for r in path_gates), "material_residual_abs_max_mol_s": material_abs, "rows": path_gates},
             "redirect": {"status": "OK" if ok(red_gates) else "FAIL", "rows": red_gates, "C_items_enthalpy_W": item_energy},
             "blocks": {"status": "OK" if blocks_ok else "FAIL", "A": blocks["A"], "C": blocks["C"]},
             "anchors": {"status": "OK" if all(r["rel"] <= GATE for r in anchor_gates) else "FAIL", "max_rel": max(r["rel"] for r in anchor_gates), "rows": anchor_gates}}
    outlets, reaction_ref = {}, {}
    for k in ("A", "C"):
        rows = acc[k]["rows"]; fl = data[k]["frozen"]; ti = acc[k]["inv"]["freeboard"][0]; ch = sum(float(it["char"]) for it in acc[k]["items"])
        top_row = cmap[("freeboard", 0)] if k == "C" else amap[("freeboard", 0)]
        ordinary = {"H_W": -top_row["H_up_W"], "char_kg_s": ti["cu"], "char_carbon_mol_s": ti["cu"] / M_C, "ash_kg_s": ti["au"], "fuel_kg_s": ti["fu"]}
        redirect = {"H_W": -sum(r["H_redirect_W"] for r in rows), "char_kg_s": ch, "char_carbon_mol_s": ch / M_C, "ash_kg_s": sum(float(it["ash"]) for it in acc[k]["items"]),
                    "fuel_kg_s": sum(float(it["fuel"]) for it in acc[k]["items"]), "source_cells": acc[k]["srcs"]}
        outlets[k] = {"ordinary_top": ordinary, "redirect": redirect}; net0 = sum(r["H_net0_W"] for r in rows); rref = sum(r["H_red_ref_W"] for r in rows); qr = rh[k]["total_W"]
        pyro_ref = sum(sum(float(q) * hj(n, T0) for n, q in zip(GS, vec))
                       for vec in (fl.pyro_bed_mol_s.sum(axis=0), fl.pyro_freeboard_mol_s.sum(axis=0)))
        reaction_ref[k] = {"H_net0_W": net0, "sum_Q_r0_W": qr, "H_net0_minus_sum_Q_r0_W": net0 - qr, "H_redirect_ref_W": rref,
                           "pyro_reference_source_W": float(pyro_ref), "fuel_feed_reference_W": float(fl.fuel_feed_kg_s.sum() * fl.fuel_formation_j_per_kg)}
    furnace = {k: {"external_balance_W": acc[k]["ext_bal_W"], "external_balance_norm_q_ref": abs(acc[k]["ext_bal_W"]) / q_ref,
                   "wall_total_W": acc[k]["wall_total_W"], "redirect_out_W": acc[k]["red_total_W"], "sum_slots_W": acc[k]["sum_slots_W"], "sum_rebuilt_W": acc[k]["sum_rebuilt_W"]} for k in ("A", "C")}
    ledger = {"task": "T46", "identity": {"base_commit": "9f838e009c52a0d96d4a6fa5809cecf55843d007", "case_sha256": _sha(CASE)}, "verification": ver,
              "references": {"n_ref_mol_s": n_ref, "m_ref_dry_kg_s": m_ref, "q_ref_w": q_ref},
              "cells": {"A": acc["A"]["rows"], "C": acc["C"]["rows"], "C_minus_A": c_minus_a_cells}, "interfaces": interfaces,
              "segments": {"A": seg["A"], "C": seg["C"], "C_minus_A": seg_delta}, "reaction_heat": rh, "mole_balance": mole,
              "walls": {"fixed_A_on_C": fixed_q, "C_original": old_wall_c, "reference_field": ref},
              "reference_zero_check": {"max_abs_additional_power_W": zero_power}, "outlets": outlets, "reaction_reference": reaction_ref, "furnace": furnace, "gates": gates}
    _write(ledger); print("gates=" + json.dumps({k: v["status"] for k, v in gates.items()}, ensure_ascii=False)); failed = [k for k, v in gates.items() if v["status"] != "OK"]
    if failed: print("GATES_FAILED=" + ",".join(failed)); raise SystemExit(1)
    print("reconstruction_max_norm=%.3e path_max_norm=%.3e anchors_max_rel=%.3e" % (gates["reconstruction"]["max_norm"], gates["path_ledger"]["max_norm"], gates["anchors"]["max_rel"]))
    print("reference_additional_power_total_W=", ref["additional_power_total_W"], "zero_reference_max_W=", zero_power)
if __name__ == "__main__":
    main()
