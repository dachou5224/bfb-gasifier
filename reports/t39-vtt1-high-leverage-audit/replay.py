"""T39 离线只读审计：悬停炭／R2 有效面积，R8 与 R5／R6 氧分配。每份基线快照只调一次
evaluate_residual(..., ledger=True)，另在 T31 按无悬停未知量重建 B、C 冻结态各调一次；
不调 Newton、预计算或耦合求解，硬超时 300 s。"""
from __future__ import annotations

import dataclasses
import hashlib
import json
import math
import pickle
import signal
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:  # 任意 cwd 可复跑，不依赖 editable 安装（同 T37／T38）
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

import hamel.solver.residual as residual_mod  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.kinetics import r2_steam_gasification_rate, r5_co_oxidation_rate, r8_equilibrium_constant, r8_water_gas_shift_rate  # noqa: E402
from hamel.properties import chemical_potential_j_mol, gas_constant_j_mol_k, molar_mass_kg_mol  # noqa: E402
from hamel.properties.data import GAS_SPECIES, atomic_weight  # noqa: E402
from hamel.solver.driver import _blocks, _references, block_ratios  # noqa: E402
from hamel.solver.residual import _phase_point, evaluate_residual  # noqa: E402
from hamel.solver.sensitivity import redirect_feedback, redirect_ledger, solid_enthalpy_w  # noqa: E402
from hamel.solver.vector import jacobian_layout, pack_state, unknown_slots, unpack_state  # noqa: E402

OUT = Path(__file__).resolve().parent / "ledger.json"
FILES = ("state.npz", "frozen.pkl", "run.json")
SNAPS = {"t31": ROOT / ".scratch/t31", "t35": ROOT / ".scratch/t35/jump/2", "t36": ROOT / ".scratch/t36/intermediate/1.5"}
LEDGERS = {"t31": "reports/t33-bed-to-secondary-audit/ledger.json", "t35": "reports/t35-bed-exchange-coupled-diagnostic/ledger.json",
           "t36": "reports/t36-wall-heat-loss-split-diagnostic/ledger.json"}
I = {n: k for k, n in enumerate(GAS_SPECIES)}; R_G, MOLAR_C = float(gas_constant_j_mol_k()), float(molar_mass_kg_mol("C_gr"))
SPECIES4, R4SET = ("H2O", "CO2", "H2", "CO"), ("O2", "CO", "H2O", "N2")
CAPTURE = ("ash_release_free", "ash_release_hover", "ash_migration_free", "ash_migration_hover", "ash_drift", "ash_drift_hover",
           "char_drift", "char_drift_hover", "consumption_free", "consumption_hover", "migration_free", "migration_hover")
_CAP: dict = {}
_ORIG_ASHES = residual_mod._Context.ashes

def _capture_ashes(self):
    _CAP.update({k: np.array(getattr(self, k), copy=True) for k in CAPTURE})
    return _ORIG_ASHES(self)

residual_mod._Context.ashes = _capture_ashes
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
def expected_hashes():
    load = lambda rel: json.loads((ROOT / rel).read_text(encoding="utf-8"))
    t33, t35, t36 = load(LEDGERS["t31"])["identity"]["files"], load(LEDGERS["t35"])["hashes"], load(LEDGERS["t36"])["hashes"]
    return {"t31": (SNAPS["t31"], {f: t33[f] for f in FILES}),
            "t35": (SNAPS["t35"], {f: t35[f".scratch/t35/jump/2/{f}"] for f in FILES}),
            "t36": (SNAPS["t36"], {f: t36[f".scratch/t36/intermediate/1.5/{f}"] for f in FILES})}
def verify(directory: Path, expected: dict) -> dict:
    files, status = {}, "OK"
    for name, want in expected.items():
        path = directory / name
        if not path.is_file():
            files[name], status = {"status": "MISSING", "expected": want, "actual": None}, "MISSING"; continue
        got = sha256_file(path)
        files[name] = {"status": "OK" if got == want else "HASH_MISMATCH", "expected": want, "actual": got}
        if got != want and status == "OK":
            status = "HASH_MISMATCH"
    return {"status": status, "dir": str(directory), "files": files}
def load(name: str) -> dict:
    directory = SNAPS[name]
    frozen = pickle.loads((directory / "frozen.pkl").read_bytes())
    vector = np.load(directory / "state.npz")["x"]
    _CAP.clear()
    result = evaluate_residual(vector, frozen, ledger=True)
    return {"frozen": frozen, "state": unpack_state(vector, frozen), "result": result, "captured": {k: v.copy() for k, v in _CAP.items()},
            "run": json.loads((directory / "run.json").read_text(encoding="utf-8"))}
def gate(gates: list, where: str, diff: float, scale: float, tol: float = 1e-10) -> None:
    gates.append({"where": where, "diff": float(diff), "scale": float(scale), "norm": abs(float(diff)) / float(scale), "tol": tol})
def slots_of(result) -> dict:
    return {(s.kind, s.zone, s.phase, s.balance_index, s.size_class): float(v) for s, v in zip(result.slots, result.values)}

def section_a(f, s, r, cap, gates, n_ref, m_ref) -> dict:
    het, booked = {}, {}
    for e in r.ledger:
        key = (e["zone"], int(e["cell"]), e["phase"])
        if e["reaction"] in ("R1", "R2", "R3", "R4"):
            het[key + (e["reaction"],)] = het.get(key + (e["reaction"],), 0.0) - float(e["q"].get("C", 0.0))
        if e["reaction"] == "R2":
            booked[key] = booked.get(key, 0.0) - float(e["q"].get("H2O", 0.0))
    rows, sf, sh = [], s.freeboard_char_free_kg, s.freeboard_char_hover_kg
    for zone in ("bed", "freeboard"):
        count, ts = (f.n_bed, s.bed_temperature_k) if zone == "bed" else (f.n_freeboard, s.freeboard_temperature_k)
        ps = f.bed_pressure_pa if zone == "bed" else f.freeboard_pressure_pa
        for c in range(count):
            temp, pres = float(ts[c]), float(ps[c])
            flow = s.bed_gas_mol_s[c, 0] if zone == "bed" else s.freeboard_gas_mol_s[c]
            ch2o = float(_phase_point(flow, temp, pres)[1][I["H2O"]])
            for k, d in enumerate(f.diameter_m):
                cand = [("suspension", float(s.bed_char_kg[c, k]))] if zone == "bed" else [("free", float(sf[c, k])), ("hover", float(sh[c, k]))]
                for phase, mass in cand:
                    area = 6.0 * mass / (f.rho_p_kg_m3 * float(d)) if mass else 0.0
                    ext = r2_steam_gasification_rate(mass, f.rho_p_kg_m3, float(d), ch2o, temp).extent_mol_s
                    kv = 3.42 * temp * math.exp(-15_600.0 / temp)
                    cons = (r.char_consumption_bed_kg_s if zone == "bed" else
                            (r.char_consumption_hover_kg_s if phase == "hover" else r.char_consumption_free_kg_s))[c, k]
                    rows.append({"zone": zone, "cell": c, "phase": phase, "k": k + 1, "d_m": float(d), "mass_kg": mass,
                                 "area_m2": float(area), "k_m_s": kv, "c_H2O_mol_m3": ch2o, "extent_mol_s": float(ext),
                                 "cons_kg_s": float(cons), "cons_mol_C_s": float(cons) / MOLAR_C})
    het_rows = [{"zone": z, "cell": c, "phase": p, "r1_mol_s": het.get((z, c, p, "R1"), 0.0), "r2_mol_s": het.get((z, c, p, "R2"), 0.0), "r3_mol_s": het.get((z, c, p, "R3"), 0.0), "r4_mol_s": het.get((z, c, p, "R4"), 0.0)}
                for (z, c, p) in sorted({k[:3] for k in het})]
    for key, want in booked.items():
        got = sum(row["extent_mol_s"] for row in rows if (row["zone"], row["cell"], row["phase"]) == key)
        gate(gates, f"R2 {key}", got - want, n_ref)
    slots, hover, ash_hover = slots_of(r), [], []
    af, ah = s.freeboard_ash_free_kg, s.freeboard_ash_hover_kg
    for c in range(f.n_freeboard):
        for k in range(f.n_class):
            if not f.hover[c, k]:
                continue
            here = float(r.char_migration_free_kg_s[c, k + 1] + r.char_migration_hover_kg_s[c, k + 1]) if k + 1 < f.n_class else 0.0
            above = float(r.char_migration_free_kg_s[c - 1, k + 1] + r.char_migration_hover_kg_s[c - 1, k + 1]) if (c and k + 1 < f.n_class) else 0.0
            ain_here = float(cap["ash_migration_free"][c, k + 1] + cap["ash_migration_hover"][c, k + 1]) if k + 1 < f.n_class else 0.0
            ain_above = float(cap["ash_migration_free"][c - 1, k + 1] + cap["ash_migration_hover"][c - 1, k + 1]) if (c and k + 1 < f.n_class) else 0.0
            entry = {"c_up_kg_s": float(f.c_up_per_s[c, k]) * float(sf[c, k]), "c_down_kg_s": float(f.c_down_per_s[c - 1, k]) * float(sf[c - 1, k]) if c else 0.0,
                     "theta_up_kg_s": float(f.theta_up[c, k]) * here, "theta_down_kg_s": float(f.theta_down[c - 1, k]) * above if c else 0.0,
                     "drift_in_kg_s": float(cap["char_drift_hover"][c + 1, k]) if c + 1 < f.n_freeboard else 0.0, "gen_kg_s": float(f.char_gen_hover_kg_s[c, k])}
            exit_ = {"consumption_kg_s": float(r.char_consumption_hover_kg_s[c, k]), "migration_kg_s": float(r.char_migration_hover_kg_s[c, k]),
                     "drift_out_kg_s": float(cap["char_drift"][c, k])}
            res = sum(entry.values()) - sum(exit_.values())
            hover.append({"cell": c, "k": k + 1, "stock_kg": float(sh[c, k]), "free_stock_kg": float(sf[c, k]),
                          **entry, **exit_, "residual_kg_s": res, "slot_kg_s": slots.get(("char", "freeboard", "hover", c, k))})
            gate(gates, f"hover char {c}/{k + 1}", res - slots[("char", "freeboard", "hover", c, k)], m_ref)
            ae = {"c_up_kg_s": float(f.c_up_per_s[c, k]) * float(af[c, k]), "c_down_kg_s": float(f.c_down_per_s[c - 1, k]) * float(af[c - 1, k]) if c else 0.0,
                  "theta_up_kg_s": float(f.theta_up[c, k]) * ain_here, "theta_down_kg_s": float(f.theta_down[c - 1, k]) * ain_above if c else 0.0,
                  "drift_in_kg_s": float(cap["ash_drift_hover"][c + 1, k]) if c + 1 < f.n_freeboard else 0.0, "gen_kg_s": float(f.ash_gen_hover_kg_s[c, k])}
            ax = {"migration_kg_s": float(cap["ash_migration_hover"][c, k]), "release_kg_s": float(cap["ash_release_hover"][c, k]),
                  "drift_out_kg_s": float(cap["ash_drift"][c, k])}
            ares = sum(ae.values()) - sum(ax.values())
            ash_hover.append({"cell": c, "k": k + 1, "stock_kg": float(ah[c, k]), "free_same_class_kg": float(af[c, k]),
                              **ae, **ax, "residual_kg_s": ares, "slot_kg_s": slots.get(("ash", "freeboard", "hover", c, k))})
            gate(gates, f"hover ash {c}/{k + 1}", ares - slots[("ash", "freeboard", "hover", c, k)], m_ref)
    up = float((f.k_auf_per_s[0] * s.bed_char_kg[0]).sum())
    ret = float((f.b_free_per_s[-1] * sf[-1]).sum())
    control = {"pyro_gen_bed_kg_s": float(f.char_gen_bed_kg_s.sum()), "consumption_bed_kg_s": float(r.char_consumption_bed_kg_s.sum()),
               "surface_up_kg_s": up, "cone_return_kg_s": ret, "surface_net_out_kg_s": up - ret,
               "free0_elutriation_kg_s": float((f.a_free_per_s[0] * sf[0]).sum()), "drain_kg_s": float(f.drain_char_kg_s.sum()),
               "bed_slots_kg_s": float(sum(v for sl, v in zip(r.slots, r.values) if sl.kind == "char" and sl.zone == "bed"))}
    control["rebuilt_kg_s"] = control["pyro_gen_bed_kg_s"] - control["consumption_bed_kg_s"] + ret - up - control["drain_kg_s"]
    gate(gates, "bed char control", control["rebuilt_kg_s"] - control["bed_slots_kg_s"], m_ref)
    totals = {"r2_mol_s": sum(x["extent_mol_s"] for x in rows), "r2_bed_mol_s": sum(x["extent_mol_s"] for x in rows if x["zone"] == "bed"),
              "r2_free_mol_s": sum(x["extent_mol_s"] for x in rows if x["zone"] == "freeboard"), "r2_hover_mol_s": sum(x["extent_mol_s"] for x in rows if x["phase"] == "hover"),
              "r2_free_phase_mol_s": sum(x["extent_mol_s"] for x in rows if x["phase"] == "free"),
              "hover_consumption_mol_C_s": r.char_consumption_hover_kg_s.sum() / MOLAR_C, "free_consumption_mol_C_s": r.char_consumption_free_kg_s.sum() / MOLAR_C,
              "bed_consumption_mol_C_s": r.char_consumption_bed_kg_s.sum() / MOLAR_C}
    release = float(cap["ash_release_free"].sum() + cap["ash_release_hover"].sum())
    return {"r2_rows": rows, "het_rows": het_rows, "hover_rows": hover, "ash_hover_rows": ash_hover, "bed_char_control": control,
            "r2_identity_max_rel": max((abs(row["extent_mol_s"] - row["k_m_s"] * row["area_m2"] * row["c_H2O_mol_m3"]) / row["extent_mol_s"] for row in rows if row["extent_mol_s"]), default=0.0),
            "stocks": {"hover_char_kg": float(sh.sum()), "free_char_kg": float(sf.sum()), "hover_ash_kg": float(ah.sum()), "free_ash_kg": float(af.sum()),
                       "hover_char_by_class_kg": [float(sh[:, k].sum()) for k in range(f.n_class)], "hover_ash_by_class_kg": [float(ah[:, k].sum()) for k in range(f.n_class)],
                       "free_ash_by_class_kg": [float(af[:, k].sum()) for k in range(f.n_class)],
                       "hover_mask": [[int(f.hover[c, k]) for k in range(f.n_class)] for c in range(f.n_freeboard)]},
            "ash": {"release_total_kg_s": release, "release_to_k1_free_kg_s": release,
                    "capture_to_hover_kg_s": float(sum(x["c_up_kg_s"] + x["c_down_kg_s"] for x in ash_hover)),
                    "drift_to_hover_kg_s": float(sum(x["drift_in_kg_s"] for x in ash_hover)), "w_f": float(f.bed_ash_fine_share)},
            "totals": {k: float(v) for k, v in totals.items()}}

def section_adr(f, section, feed_c) -> dict:
    counts = {k: 0 for k in range(1, f.n_class + 1)}
    for row in section["r2_rows"]:
        if row["phase"] == "hover" and row["mass_kg"] > 0.0:
            counts[row["k"]] += 1
    return {"literal": [
        {"item": "R2 A_C 的几何定义", "original": "原文未说明（S. 88 式旁）；S. 86 缩粒模型以外表面反应为前提", "adr": "ADR 0044 取外表面（解释性选择）", "numerical": "A_C=6m/(ρ_P d_k)"},
        {"item": "R2 颗粒数", "original": "原文未给由焦炭与灰存量换算颗粒数的方法", "adr": "ADR 0044：N_C=M_C/(ρ_P π d_k³/6)", "numerical": f"最大恒等式相对差 {section['r2_identity_max_rel']:.3e}"},
        {"item": "ρ_C = ρ_P", "original": "S. 86 只写焦炭密度恒定", "adr": "ADR 0017 第 19 项、ADR 0044", "numerical": f"ρ_P={f.rho_p_kg_m3:.6f} kg/m³（压降，ADR 0014 A4）"},
        {"item": "代表粒径 d_k／温度对象", "original": "d_k 与式 (5.25) 的 T 原文未说明", "adr": "ADR 0023 Sauter 平均径；温度无专条，现行格子气温是实现约定", "numerical": "反应与迁移仍用 d_k（ADR 0048 第 1 项）；本卡不取新温度，T37 冻结态 T_P 探针为 0"},
        {"item": "自由空间通量／悬停", "original": "原文未说明（无悬停情形）", "adr": "ADR 0016／0026／0048／0051", "numerical": "c↑／c↓／θ↑／θ↓ 与漂移是 ADR 口径"}],
        "feed_c_mol_s": feed_c, "class_diameter_m": [float(d) for d in f.diameter_m], "hover_cell_count_by_class": counts}

def section_r8(f, s, r, gates, n_ref) -> dict:
    """逐相计算 Q/K：R8 只在带灰的相发生；床区两相合流值只作混合气诊断，不参与方向判定。"""
    m_inert = f.geometric_mass_kg - s.bed_char_kg.sum(axis=1) - f.fuel_bed_kg.sum(axis=1)
    rows, mixed = [], {}
    for zone in ("bed", "freeboard"):
        count = f.n_bed if zone == "bed" else f.n_freeboard
        ts, ps = (s.bed_temperature_k, f.bed_pressure_pa) if zone == "bed" else (s.freeboard_temperature_k, f.freeboard_pressure_pa)
        for c in range(count):
            temp, pres = float(ts[c]), float(ps[c])
            mu = [chemical_potential_j_mol(n, temp) for n in ("CO", "H2O", "H2", "CO2")]
            keq = r8_equilibrium_constant(mu[0], mu[1], mu[2], mu[3], temp, R_G)
            flows = {"suspension": s.bed_gas_mol_s[c, 0], "bubble": s.bed_gas_mol_s[c, 1]} if zone == "bed" else {"free": s.freeboard_gas_mol_s[c]}
            ashes = {"suspension": float(m_inert[c]), "bubble": 0.0} if zone == "bed" else {"free": float(s.freeboard_ash_free_kg[c].sum() + s.freeboard_ash_hover_kg[c].sum())}
            for ph, flow in flows.items():
                y = _phase_point(flow, temp, pres)[0]
                qv = float(y[I["CO2"]]) * float(y[I["H2"]]) / (float(y[I["CO"]]) * float(y[I["H2O"]])) if y[I["CO"]] * y[I["H2O"]] else None
                ext = -sum(float(e["q"].get("H2O", 0.0)) for e in r.ledger if e["reaction"] == "R8" and e["zone"] == zone and int(e["cell"]) == c and e["phase"] == ph)
                rec = r8_water_gas_shift_rate(float(y[I["CO"]]), float(y[I["H2O"]]), float(y[I["H2"]]), float(y[I["CO2"]]),
                                              mu[0], mu[1], mu[2], mu[3], temp, pres, R_G, ashes[ph]).extent_mol_s
                gate(gates, f"R8 {zone}{c}/{ph}", rec - ext, n_ref)
                rows.append({"zone": zone, "cell": c, "phase": ph, "T_K": temp, "P_Pa": pres, "Q": qv, "K_eq": keq,
                             "Q_over_K": qv / keq if qv is not None else None, "ash_kg": ashes[ph], "extent_mol_s": ext,
                             "per_ash_mol_s_kg": ext / ashes[ph] if ashes[ph] else None, "q_H2O_mol_s": -ext,
                             "direction": "forward" if ext > 0.0 else ("reverse" if ext < 0.0 else "zero")})
            ym = _phase_point(sum(flows.values()), temp, pres)[0]
            qm = float(ym[I["CO2"]]) * float(ym[I["H2"]]) / (float(ym[I["CO"]]) * float(ym[I["H2O"]])) if ym[I["CO"]] * ym[I["H2O"]] else None
            mixed[f"{zone}{c}"] = {"Q": qm, "K_eq": keq, "Q_over_K": qm / keq if qm is not None else None, "note": "床区两相合流的混合气诊断，仅列参考；反应方向以同相 Q/K 与同相灰质量判定"}
    q = {}
    for e in r.ledger:
        if e["reaction"] == "R8":
            for sp in SPECIES4:
                q[(e["zone"], sp)] = q.get((e["zone"], sp), 0.0) + float(e["q"].get(sp, 0.0))
    deltas = {label: {sp: -sum(q.get((z, sp), 0.0) for z in zones) for sp in SPECIES4}
              for label, zones in (("full", ("bed", "freeboard")), ("bed_only", ("bed",)), ("free_only", ("freeboard",)))}
    return {"rows": rows, "mixed_gas_diagnostic": mixed, "zeroing_deltas_mol_s": deltas, "bed_ash_kg": [float(v) for v in m_inert],
            "totals_mol_s": {"bed": float(sum(x["extent_mol_s"] for x in rows if x["zone"] == "bed")),
                             "free": float(sum(x["extent_mol_s"] for x in rows if x["zone"] == "freeboard")),
                             "all": float(sum(x["extent_mol_s"] for x in rows))}}

def section_r5(f, s, r) -> dict:
    o2 = {}
    for e in r.ledger:
        used = -float(e["q"].get("O2", 0.0))
        if used:
            key = (e["reaction"], e["zone"], int(e["cell"]), e["phase"])
            o2[key] = o2.get(key, 0.0) + used
    by_cell, totals = {}, {}
    for (rxn, zone, cell, phase), v in o2.items():
        key = f"{zone}{cell}"
        by_cell.setdefault(key, {"zone": zone, "cell": cell, "by_reaction": {}, "by_phase_reaction": {}})
        by_cell[key]["by_reaction"][rxn] = by_cell[key]["by_reaction"].get(rxn, 0.0) + v
        by_cell[key]["by_phase_reaction"][f"{phase}:{rxn}"] = v
        totals[rxn] = totals.get(rxn, 0.0) + v
    alt = {}
    for zone, cell, phases in (("freeboard", 6, ("free",)), ("bed", 7, ("suspension", "bubble"))):
        temp = float(s.freeboard_temperature_k[cell] if zone == "freeboard" else s.bed_temperature_k[cell])
        pres = float(f.freeboard_pressure_pa[cell] if zone == "freeboard" else f.bed_pressure_pa[cell])
        for phase in phases:
            flow = s.freeboard_gas_mol_s[cell] if zone == "freeboard" else s.bed_gas_mol_s[cell, 0 if phase == "suspension" else 1]
            c, vol = _phase_point(flow, temp, pres)[1], float(f.v_freeboard_m3[cell] if zone == "freeboard" else (f.v_suspension_m3[cell] if phase == "suspension" else f.v_bubble_m3[cell]))
            for mode in ("bubble", "suspension"):
                rate = r5_co_oxidation_rate(mode, float(c[I["CO"]]), float(c[I["O2"]]), temp, vol, float(c[I["H2O"]]))
                alt[f"{zone}{cell}_{phase}_as_{mode}"] = {"extent_mol_s": rate.extent_mol_s, "o2_mol_s": 0.5 * rate.extent_mol_s}
    exch = [{"cell": 7, "species": sp, "ledger_mol_s": float(r.gas_exchange_mol_s[7, I[sp]]),
             "k_v_dc_mol_s": float(f.k_bd_per_s[7] * f.v_bubble_exchange_m3[7] * (_phase_point(s.bed_gas_mol_s[7, 0], float(s.bed_temperature_k[7]), float(f.bed_pressure_pa[7]))[1][I[sp]] - _phase_point(s.bed_gas_mol_s[7, 1], float(s.bed_temperature_k[7]), float(f.bed_pressure_pa[7]))[1][I[sp]]))}
            for sp in ("O2", "CO", "H2O", "H2")]
    return {"by_cell": by_cell, "totals_o2_mol_s": totals, "r5_alternatives": alt, "exchange_bed7": exch,
            "primary_feed_split": {"to_suspension": {sp: float(f.primary_feed_mol_s[I[sp]] * f.feed_to_suspension) for sp in R4SET},
                                   "to_bubble": {sp: float(f.primary_feed_mol_s[I[sp]] * (1.0 - f.feed_to_suspension)) for sp in R4SET}},
            "secondary_at": int(f.secondary_balance_index)}

def section_bc(f, s) -> dict:
    """B／C：悬停状态不是未知量，冻结量与向量映射按无悬停合同重建；另做源／汇两端与焓的独立核对。"""
    out = {"A": {"n_unknown": len(unknown_slots(f)), "hover_slots": int(f.hover.sum()), "redirect_char_kg_s": 0.0, "redirect_ash_kg_s": 0.0, "redirect_fuel_kg_s": 0.0, "redirect_enthalpy_w": 0.0}}
    for closure in ("B", "C"):
        g = dataclasses.replace(f, hover_closure=closure, hover=np.zeros_like(f.hover), char_gen_hover_kg_s=np.zeros_like(f.char_gen_hover_kg_s), ash_gen_hover_kg_s=np.zeros_like(f.ash_gen_hover_kg_s),
                                char_gen_free_kg_s=f.char_gen_free_kg_s + f.char_gen_hover_kg_s, ash_gen_free_kg_s=f.ash_gen_free_kg_s + f.ash_gen_hover_kg_s,
                                drift_hover_per_s=np.zeros_like(f.drift_hover_per_s), drift_free_per_s=np.zeros_like(f.drift_free_per_s),
                                ejection_to_free=np.ones_like(f.ejection_to_free), ejection_to_hover=np.zeros_like(f.ejection_to_hover))
        s2 = dataclasses.replace(s, freeboard_char_hover_kg=np.zeros_like(s.freeboard_char_hover_kg), freeboard_ash_hover_kg=np.zeros_like(s.freeboard_ash_hover_kg))
        vector = pack_state(s2, g)
        r = evaluate_residual(vector, g, ledger=True)
        cur = {k: v.copy() for k, v in _CAP.items()}  # B／C 自己的捕获，不能沿用 A 的悬停迁移流
        items = redirect_ledger(g, s2, r.char_migration_free_kg_s, r.char_migration_hover_kg_s,
                                cur["ash_migration_free"], cur["ash_migration_hover"], cur["ash_release_free"], cur["ash_release_hover"])
        enthalpy = sum(solid_enthalpy_w(it["char"], it["ash"], it["fuel"], it["temperature"], g) for it in items)
        totals = tuple(sum(it[k] for it in items) for k in ("char", "ash", "fuel"))
        nodes, within, separate = jacobian_layout(unknown_slots(g), g)
        feedback = redirect_feedback(closure, totals)
        out[closure] = {"n_unknown": len(vector), "hover_slots": int(g.hover.sum()), "destination": "bed_top" if closure == "B" else "outlet",
                        "redirect_char_kg_s": r.redirect_char_kg_s, "redirect_ash_kg_s": r.redirect_ash_kg_s,
                        "redirect_fuel_kg_s": r.redirect_fuel_kg_s, "redirect_enthalpy_w": r.redirect_enthalpy_w,
                        "redirect_char_mol_C_s": r.redirect_char_kg_s / MOLAR_C,
                        "char_by_class_kg_s": [float(v) for v in r.redirect_char_by_class_kg_s], "ash_by_class_kg_s": [float(v) for v in r.redirect_ash_by_class_kg_s],
                        "fuel_by_class_kg_s": [float(v) for v in r.redirect_fuel_by_class_kg_s], "items_n": len(items),
                        "items_totals_kg_s": {"char": totals[0], "ash": totals[1], "fuel": totals[2]},
                        "totals_match_model": {"char": totals[0] - r.redirect_char_kg_s, "ash": totals[1] - r.redirect_ash_kg_s, "fuel": totals[2] - r.redirect_fuel_kg_s},
                        "enthalpy_recomputed_w": enthalpy, "enthalpy_match_w": enthalpy - r.redirect_enthalpy_w,
                        "enthalpy_rel_diff": abs(enthalpy - r.redirect_enthalpy_w) / abs(r.redirect_enthalpy_w) if r.redirect_enthalpy_w else 0.0,
                        "source_temperatures_k": sorted({round(float(it["temperature"]), 6) for it in items}),
                        "receiver": {"bed_return_kg_s": feedback[0], "ash_out_kg_s": feedback[1], "fuel_out_kg_s": feedback[2]},
                        "gaps": {"char_kg_s": r.char_gap_kg_s, "ash_kg_s": r.ash_gap_kg_s, "energy_w": r.energy_gap_w,
                                 "element_kg_s": {k: float(v) for k, v in r.element_gap_kg_s.items()}},
                        "jacobian": {"separate_columns": int(np.count_nonzero(separate)), "nodes": int(nodes.max()) + 1},
                        "compatibility": ["hamel/solver/precalc.py:179 — hover_closure != 'A' 时悬停掩码与悬停生成量归零并并入自由态",
                                          "hamel/pyrolysis/release.py:323 — 只有 closure == 'A' 才生成悬停燃料节点，随行燃料不重计",
                                          "hamel/solver/residual.py:511／574 — 非 A 跳过悬停目标检查；B 把改送焓加到 bed_ext[0]，C 计入外部离开",
                                          "hamel/solver/vector.py:86 — B 的自由空间非相邻列单独成组；无悬停槽位时自动为空",
                                          "hamel/solver/frozen.py:237 — B／C 禁止任何悬停状态与悬停生成量，构造时自动校验"],
                        "not_verified": "未运行初值构造与牛顿；冷启动、块雅可比数值路径与衰减行为未验证，本项只证装配与单次残差可评价"}
    return out

def main() -> dict:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(SystemExit("TIMEOUT 300 s")))
    signal.alarm(300)
    started = time.perf_counter()
    physics = assemble_case(ROOT / "data/cases/vtt_pressurized.json", "1").physical
    n_ref, m_ref, q_ref = (float(v) for v in _references(physics))
    feed_c = m_ref * float(physics.carbon_mass_fraction_wf) / (float(atomic_weight("C")) * 1e-3)
    ledger = {"task": "T39", "references": {"n_ref_mol_s": n_ref, "m_ref_dry_kg_s": m_ref, "q_ref_w": q_ref,
                                            "feed_c_mol_s": feed_c, "gas_constant_j_mol_k": R_G}, "snapshots": {}, "gates": []}
    gates, loaded = ledger["gates"], {}
    for label, (directory, expected) in expected_hashes().items():
        verification = verify(directory, expected)
        if verification["status"] != "OK":
            ledger["snapshots"][label] = {"verification": verification, "status": "BLOCKED_MISSING_SNAPSHOT"}
            continue
        data = load(label)
        loaded[label] = data
        f, s, r, cap = data["frozen"], data["state"], data["result"], data["captured"]
        section = section_a(f, s, r, cap, gates, n_ref, m_ref)
        ratios = block_ratios(r.values, _blocks(f, n_ref, m_ref, q_ref))
        vals = lambda kind: max(abs(float(v)) for sl, v in zip(r.slots, r.values) if sl.kind == kind)
        ledger["snapshots"][label] = {
            "verification": verification, "status": "OK",
            "run": {k: data["run"].get(k) for k in ("status", "rounds", "iterations", "ratios", "measurements")},
            "residuals": {"gas_norm": vals("gas_outflow") / n_ref, "solid_norm": max(vals("char"), vals("ash")) / m_ref, "energy_w": vals("temperature")},
            "ratios_recomputed": ratios, "ratios_abs_diff": {k: abs(ratios[k] - float(data["run"]["ratios"][k])) for k in ratios},
            "outlet_y": {n: float(s.freeboard_gas_mol_s[0][i] / s.freeboard_gas_mol_s[0].sum()) for n, i in I.items()},
            "global_gaps": {"char_kg_s": r.char_gap_kg_s, "ash_kg_s": r.ash_gap_kg_s, "energy_w": r.energy_gap_w, "element_kg_s": {k: float(v) for k, v in r.element_gap_kg_s.items()}},
            "a": section, "a2": section_adr(f, section, feed_c), "b_r8": section_r8(f, s, r, gates, n_ref), "b_r5r6": section_r5(f, s, r)}
    if "t31" in loaded:
        base, f31 = loaded["t31"], loaded["t31"]["frozen"]
        ledger["a3_bc"] = section_bc(f31, base["state"])
        ledger["a3_bc"]["state_construction"] = {
            "hover_char_dropped_kg": float(base["state"].freeboard_char_hover_kg.sum()), "hover_ash_dropped_kg": float(base["state"].freeboard_ash_hover_kg.sum()),
            "char_gen_hover_moved_to_free_kg_s": float(f31.char_gen_hover_kg_s.sum()), "ash_gen_hover_moved_to_free_kg_s": float(f31.ash_gen_hover_kg_s.sum()),
            "drift_zeroed": True, "free_stocks_unchanged": True,
            "note": "B／C 下悬停状态不是未知量；只做固定状态记账，改送量不是耦合后的碳转化差"}
        ledger["a3_bc"]["assembly_checks"] = {"a_hover_max_per_s": float(np.max(f31.a_hover_per_s)), "b_hover_max_per_s": float(np.max(f31.b_hover_per_s)),
            "ejection_to_hover_sum": float(f31.ejection_to_hover.sum()), "drift_cells": int((f31.drift_hover_per_s + f31.drift_free_per_s > 0).sum()),
            "c_up_cells": int((f31.c_up_per_s > 0).sum()), "c_down_cells": int((f31.c_down_per_s > 0).sum()),
            "theta_up_cells": int((f31.theta_up > 0).sum()), "theta_down_cells": int((f31.theta_down > 0).sum())}
        for closure in ("B", "C"):
            block = ledger["a3_bc"][closure]
            checks = (("totals_kg_s", max(abs(v) for v in block["totals_match_model"].values()), m_ref, 1e-9),
                      ("char_gap_kg_s", abs(block["gaps"]["char_kg_s"]), m_ref, 1e-9), ("ash_gap_kg_s", abs(block["gaps"]["ash_kg_s"]), m_ref, 1e-9),
                      ("energy_gap_w", abs(block["gaps"]["energy_w"]), q_ref, 1e-9), ("enthalpy_rel_diff", abs(block["enthalpy_rel_diff"]), 1.0, 1e-6))
            for key, diff, scale, tol in checks:
                gate(gates, f"BC {closure} {key}", diff, scale, tol)
    else:
        ledger["a3_bc"] = {"status": "BLOCKED_MISSING_SNAPSHOT"}
    worst = max((item["norm"] for item in gates), default=None)
    failed = [item for item in gates if item["norm"] > item["tol"]]
    ledger["reconstruction"] = {"max_norm": worst, "ok": worst is not None and not failed, "failed": failed[:6],
                                "worst": sorted(gates, key=lambda item: item["norm"])[-5:] if gates else [],
                                "note": "默认门 1e-10（重建差 vs 槽位，用 Ṅ_ref／ṁ_ref／Q̇_ref 归一）；BC 的质量／gap 用 1e-9、焓用 1e-6 相对门。区别重建差与快照求解残差（见 snapshots.*.residuals）"}
    ledger["elapsed_seconds"] = time.perf_counter() - started
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    signal.alarm(0)
    print(json.dumps({"status": {k: v.get("verification", {}).get("status") for k, v in ledger["snapshots"].items()},
                      "reconstruction_max": worst, "bc_char_kg_s": {k: v.get("redirect_char_kg_s") for k, v in ledger["a3_bc"].items() if k in ("B", "C")},
                      "elapsed_s": ledger["elapsed_seconds"]}, ensure_ascii=False))
    return ledger
if __name__ == "__main__":
    main()
