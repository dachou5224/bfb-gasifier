"""T38 offline read-only audit: tar budget, R11 attribution, and frozen probes.

Reads frozen snapshots under .scratch/, calls evaluate_residual(..., ledger=True)
once per verified snapshot, never calls precalc/solvers, with a 300 s alarm.
"""
from __future__ import annotations

import hashlib, json, math, pickle, signal, sys, time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:  # 以子目录脚本直接运行时，仓库根需先入路径（同 T37）
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.kinetics.homogeneous import r11_corella_rate, r11_serio_rate  # noqa: E402
from hamel.properties.data import atomic_weight  # noqa: E402
from hamel.solver.driver import _blocks, _references, block_ratios  # noqa: E402
from hamel.solver.residual import evaluate_residual, gas_constant_j_mol_k, unpack_state  # noqa: E402
from hamel.solver.sensitivity import section_volume_m3  # noqa: E402

OUT_PATH = Path(__file__).resolve().parent / "ledger.json"
R_G, T_CLAMP, Y_TARGET = float(gas_constant_j_mol_k()), 1173.15, 0.122
TARS, TID = ("C6H6", "C10H8"), {"C6H6": 11, "C10H8": 12}
W_H2O = {"C6H6": 4.5, "C10H8": 23.0 / 3.0}
STOICH = {
    "C6H6": {"H2O": -4.5, "CO": 4.5, "H2": 4.5, "CH4": 1.5},
    "C10H8": {"H2O": -23.0 / 3.0, "CO": 23.0 / 3.0, "H2": 7.0, "CH4": 7.0 / 3.0},
}
CHANNELS = ("corella_susp", "serio_bub", "serio_free")
CH_ZONE = {"corella_susp": "bed", "serio_bub": "bed", "serio_free": "freeboard"}
FILES = ("state.npz", "frozen.pkl", "run.json")
BED_ALL = [("bed", c) for c in range(7, -1, -1)]
FREE_ALL = [("freeboard", c) for c in range(7, -1, -1)]
SEGMENTS = {
    "bed_7": [("bed", 7)], "bed_6_0": BED_ALL[1:], "free_7": [("freeboard", 7)],
    "free_6": [("freeboard", 6)], "free_5_0": FREE_ALL[2:],
    "bed_total": BED_ALL, "free_total": FREE_ALL, "total": BED_ALL + FREE_ALL,
}

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def expected_hashes() -> dict[str, tuple[Path, dict[str, str]]]:
    load = lambda p: json.loads((ROOT / p).read_text())
    t33 = load("reports/t33-bed-to-secondary-audit/ledger.json")["identity"]["files"]
    t35 = load("reports/t35-bed-exchange-coupled-diagnostic/ledger.json")["hashes"]
    t36 = load("reports/t36-wall-heat-loss-split-diagnostic/ledger.json")["hashes"]
    return {
        "t31": (ROOT / ".scratch/t31", {f: t33[f] for f in FILES}),
        "t35": (ROOT / ".scratch/t35/jump/2", {f: t35[f".scratch/t35/jump/2/{f}"] for f in FILES}),
        "t36": (ROOT / ".scratch/t36/intermediate/1.5", {f: t36[f".scratch/t36/intermediate/1.5/{f}"] for f in FILES}),
    }

def verify_snapshot(snap_dir: Path, expected: dict[str, str]) -> dict[str, Any]:
    files, status = {}, "OK"
    for fname, exp in expected.items():
        fp = snap_dir / fname
        if not fp.is_file():
            files[fname], status = {"status": "MISSING", "expected": exp, "actual": None}, "MISSING"
        else:
            act = sha256_file(fp)
            ok = act == exp
            files[fname] = {"status": "OK" if ok else "HASH_MISMATCH", "expected": exp, "actual": act}
            status = "HASH_MISMATCH" if (not ok and status == "OK") else status
    rel = str(snap_dir.relative_to(ROOT)) if snap_dir.is_relative_to(ROOT) else str(snap_dir)
    return {"status": status, "dir": rel, "files": files}

def conc(flow: np.ndarray, tk: float, pa: float) -> tuple[np.ndarray, np.ndarray]:
    y = np.asarray(flow, dtype=float) / float(np.sum(flow))
    return y, y * pa / (R_G * tk)

def pack_tar(vals: dict[str, float]) -> dict[str, float]:
    b, n = float(vals["C6H6"]), float(vals["C10H8"])
    return {"C6H6": b, "C10H8": n, "tar": b + n, "tar_c": 6.0 * b + 10.0 * n, "h2o_eq": W_H2O["C6H6"] * b + W_H2O["C10H8"] * n}

def sub_dict(a: dict[str, float], b: dict[str, float], keys: tuple[str, ...] | None = None) -> dict[str, float]:
    return {k: b[k] - a[k] for k in (keys or tuple(a.keys()))}

def add_tar_totals(bucket: dict[str, dict[str, float]], keys: tuple[str, ...]) -> None:
    bucket["tar"] = {k: bucket["C6H6"][k] + bucket["C10H8"][k] for k in keys}
    bucket["tar_c"] = {k: 6.0 * bucket["C6H6"][k] + 10.0 * bucket["C10H8"][k] for k in keys}

def log_mean(a: float, b: float) -> float:
    return a if math.isclose(a, b, rel_tol=1e-14, abs_tol=0.0) else (a - b) / math.log(a / b)

def agg_factor(items: list[tuple[str, int, str, float]]) -> dict[str, Any]:
    s, a = sum(v for *_, v in items), sum(abs(v) for *_, v in items)
    rho = 0.0 if a == 0.0 else 1.0 - abs(s) / a
    out: dict[str, Any] = {"sum": s, "abs_sum": a, "rho": rho, "flagged": rho >= 0.90}
    if out["flagged"]:
        top = lambda seq: [{"channel": ch, "cell": c, "tar": t, "value": v} for ch, c, t, v in seq[:4]]
        out["top_pos"] = top(sorted((x for x in items if x[3] > 0.0), key=lambda x: -x[3]))
        out["top_neg"] = top(sorted((x for x in items if x[3] < 0.0), key=lambda x: x[3]))
    return out

def k_serio(tk: float, k0: float = 54200.0, ea: float = 100500.0, clamp: bool = False) -> float:
    return float(r11_serio_rate(1.0, min(tk, T_CLAMP) if clamp else tk, R_G, 1.0, frequency_per_s=k0, activation_energy_j_mol=ea).extent_mol_s)

def k_corella(tk: float, mode: str = "extrapolate") -> float:
    return float(r11_corella_rate(1.0, tk, R_G, 1.0, high_temperature=mode).extent_mol_s)

def analyze_snapshot(label: str, snap_dir: Path, refs: tuple[float, float, float], feed_c: float, verif: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    n_ref, m_ref, q_ref = refs
    x = np.load(snap_dir / "state.npz")["x"]
    fr = pickle.loads((snap_dir / "frozen.pkl").read_bytes())
    run = json.loads((snap_dir / "run.json").read_text())
    st = unpack_state(x, fr)
    res = evaluate_residual(x, fr, ledger=True)
    recomp = block_ratios(res.values, _blocks(fr, n_ref, m_ref, q_ref))
    rdiff = {k: abs(recomp[k] - float(run["ratios"][k])) for k in recomp}
    assert fr.pyro_bed_mol_s.ndim == 2
    gs, gb, gf = st.bed_gas_mol_s[:, 0], st.bed_gas_mol_s[:, 1], st.freeboard_gas_mol_s

    rxn, o2_b7, r6_h2o = {}, {"suspension": {}, "bubble": {}, "total": {}}, 0.0
    for e in res.ledger:
        q = {sp: float(v) for sp, v in e["q"].items()}
        if e["reaction"] in ("R10", "R11"):
            rxn[(e["zone"], int(e["cell"]), e["phase"], e["reaction"], e["tar"])] = q
        if e["zone"] == "bed" and int(e["cell"]) == 7 and "O2" in q:
            o2_b7[e["phase"]][e["reaction"]] = o2_b7[e["phase"]].get(e["reaction"], 0.0) + q["O2"]
            o2_b7["total"][e["reaction"]] = o2_b7["total"].get(e["reaction"], 0.0) + q["O2"]
        if e["reaction"] == "R6":
            r6_h2o += q.get("H2O", 0.0)

    cs_a, cb_a, cf_a = np.zeros((8, 2)), np.zeros((8, 2)), np.zeros((8, 2))
    g_bd = np.asarray(fr.k_bd_per_s, float) * np.asarray(fr.v_bubble_exchange_m3, float)
    tau_f, bed_cells, free_cells, c6_rows, raw_r11 = np.zeros(8), [], [], [], {}
    max_ex = max_norm = max_res_gap = f7_gap = 0.0
    for c in range(7, -1, -1):
        tk, pa = float(st.bed_temperature_k[c]), float(fr.bed_pressure_pa[c])
        _, cs = conc(gs[c], tk, pa)
        _, cb = conc(gb[c], tk, pa)
        cs_a[c], cb_a[c] = [float(cs[TID[t]]) for t in TARS], [float(cb[TID[t]]) for t in TARS]
        qb, vb = float(gb[c].sum()) * R_G * tk / pa, float(fr.v_bubble_m3[c])
        m_ch, m_in = float(st.bed_char_kg[c].sum()), float(res.m_inert_bed_kg[c])
        kc, kb = k_corella(tk, fr.corella_high_temperature), k_serio(tk, fr.serio_frequency_per_s, fr.serio_activation_j_mol)
        pd, c6_sp = {"suspension": {}, "bubble": {}}, {}
        for i, t in enumerate(TARS):
            idx = TID[t]
            jv = float(g_bd[c] * (cs_a[c, i] - cb_a[c, i]))
            max_ex = max(max_ex, abs(jv - float(res.gas_exchange_mol_s[c, idx])))
            for ph, flow, rarr, sgn, fsh in (("suspension", gs, res.gas_suspension_mol_s, -1.0, fr.feed_to_suspension), ("bubble", gb, res.gas_bubble_mol_s, 1.0, 1.0 - fr.feed_to_suspension)):
                inf = float(fr.primary_feed_mol_s[idx] * fsh) if c == 7 else float(flow[c + 1, idx])
                py = float(fr.pyro_bed_mol_s[c, idx]) if ph == "suspension" else 0.0
                r10, r11, outf = -rxn[("bed", c, ph, "R10", t)][t], -rxn[("bed", c, ph, "R11", t)][t], float(flow[c, idx])
                rv = inf + py + sgn * jv - r10 - r11 - outf
                max_norm, max_res_gap = max(max_norm, abs(rv) / n_ref), max(max_res_gap, abs(rv - float(rarr[c, idx])))
                pd[ph][t] = {"pyro": py, "inflow": inf, "exchange_J": jv, "r10": r10, "r11": r11, "outflow": outf, "residual": rv, "norm_residual": rv / n_ref}
            raw_r11[("corella_susp", c, t)] = (kc, m_ch + m_in, cs_a[c, i], pd["suspension"][t]["r11"])
            raw_r11[("serio_bub", c, t)] = (kb, vb, cb_a[c, i], pd["bubble"][t]["r11"])
            c6_sp[t] = {k: pd["bubble"][t][k] for k in ("inflow", "outflow", "exchange_J", "r10", "r11")} | {"c_s": cs_a[c, i], "c_b": cb_a[c, i], "c_b_over_c_s": cb_a[c, i] / cs_a[c, i]}
        for ph in ("suspension", "bubble"):
            add_tar_totals(pd[ph], ("pyro", "inflow", "exchange_J", "r10", "r11", "outflow", "residual"))
        bed_cells.append({"cell": c, "T_k": tk, "T_c": tk - 273.15, "P_pa": pa, "m_char_kg": m_ch, "m_inert_kg": m_in, "m_cat_kg": m_ch + m_in, "G_bd_m3_s": float(g_bd[c]), "Q_b_m3_s": qb, "Q_b_over_G_bd": qb / float(g_bd[c]), "phases": pd})
        c6_rows.append({"cell": c, "T_k": tk, "Q_b_m3_s": qb, "G_bd_m3_s": float(g_bd[c]), "Q_b_over_G_bd": qb / float(g_bd[c]), "G_rxn_b_m3_s": kb * vb, "Da_b": kb * vb / float(g_bd[c]), "species": c6_sp})

    for c in range(7, -1, -1):
        tk, pa, vf = float(st.freeboard_temperature_k[c]), float(fr.freeboard_pressure_pa[c]), float(fr.v_freeboard_m3[c])
        cf_a[c] = [float(conc(gf[c], tk, pa)[1][TID[t]]) for t in TARS]
        qf = float(gf[c].sum()) * R_G * tk / pa
        tau_f[c] = vf / qf
        kf, fd = k_serio(tk, fr.serio_frequency_per_s, fr.serio_activation_j_mol), {}
        for i, t in enumerate(TARS):
            idx = TID[t]
            btop = float(gs[0, idx] + gb[0, idx])
            inf = btop if c == 7 else float(gf[c + 1, idx])
            inf += float(fr.secondary_feed_mol_s[idx]) if c == fr.secondary_balance_index else 0.0
            py, r10, r11, outf = float(fr.pyro_freeboard_mol_s[c, idx]), -rxn[("freeboard", c, "free", "R10", t)][t], -rxn[("freeboard", c, "free", "R11", t)][t], float(gf[c, idx])
            rv = inf + py - r10 - r11 - outf
            max_norm, max_res_gap = max(max_norm, abs(rv) / n_ref), max(max_res_gap, abs(rv - float(res.gas_free_mol_s[c, idx])))
            f7_gap = max(f7_gap, abs(inf - btop)) if c == 7 else f7_gap
            fd[t] = {"pyro": py, "inflow": inf, "r10": r10, "r11": r11, "outflow": outf, "residual": rv, "norm_residual": rv / n_ref}
            raw_r11[("serio_free", c, t)] = (kf, vf, cf_a[c, i], r11)
        add_tar_totals(fd, ("pyro", "inflow", "r10", "r11", "outflow", "residual"))
        free_cells.append({"cell": c, "T_k": tk, "T_c": tk - 273.15, "P_pa": pa, "V_m3": vf, "Q_m3_s": qf, "tau_s": float(tau_f[c]), "species": fd})

    py_b = {t: float(fr.pyro_bed_mol_s[:, TID[t]].sum()) for t in TARS}
    py_f = {t: float(fr.pyro_freeboard_mol_s[:, TID[t]].sum()) for t in TARS}
    py_t = {t: py_b[t] + py_f[t] for t in TARS}
    r10_t = {t: sum(-v[t] for (*_, r, tt), v in rxn.items() if r == "R10" and tt == t) for t in TARS}
    r11_t = {t: sum(-v[t] for (*_, r, tt), v in rxn.items() if r == "R11" and tt == t) for t in TARS}
    out_t = {t: float(gf[0, TID[t]]) for t in TARS}
    gap_t = {t: py_t[t] - r10_t[t] - r11_t[t] - out_t[t] for t in TARS}
    r10_cell = lambda z, c, ph: pack_tar({t: -rxn[(z, c, ph, "R10", t)][t] for t in TARS}) | {"o2": sum(-rxn[(z, c, ph, "R10", t)]["O2"] for t in TARS)}
    b7s, b7b = r10_cell("bed", 7, "suspension"), r10_cell("bed", 7, "bubble")
    ys7, cs7 = conc(gs[7], float(st.bed_temperature_k[7]), float(fr.bed_pressure_pa[7]))
    yb7, cb7 = conc(gb[7], float(st.bed_temperature_k[7]), float(fr.bed_pressure_pa[7]))
    cratios = [float(a[c, 11] / a[c, 12]) for a in (fr.pyro_bed_mol_s, fr.pyro_freeboard_mol_s) for c in range(8) if a[c, 12] > 0.0]
    sec = lambda v: pack_tar({t: float(v[TID[t]]) for t in TARS})
    f_out = float(gf[0].sum())
    free0 = sec(gf[0]) | {"F_out_mol_s": f_out, "wet_ppm_tar": 1e6 * sum(out_t.values()) / f_out, "wet_ppm_c6h6": 1e6 * out_t["C6H6"] / f_out, "wet_ppm_c10h8": 1e6 * out_t["C10H8"] / f_out, "pct_of_feed_c": 100.0 * (6.0 * out_t["C6H6"] + 10.0 * out_t["C10H8"]) / feed_c, "y_h2o_wet": float(gf[0, 3] / f_out), "y_ch4_wet": float(gf[0, 4] / f_out)}
    seg_r11 = {sg: -sum(raw_r11[(ch, c, t)][3] * W_H2O[t] for ch in CHANNELS for z, c in cs if CH_ZONE[ch] == z for t in TARS) for sg, cs in SEGMENTS.items()}
    ch_sto: dict[str, Any] = {}
    for ch in CHANNELS:
        sp_s, ov, ov_c = {sp: 0.0 for sp in ("H2O", "CO", "H2", "CH4")}, 0.0, []
        ts = st.bed_temperature_k if CH_ZONE[ch] == "bed" else st.freeboard_temperature_k
        for c in range(7, -1, -1):
            ceq = sum(raw_r11[(ch, c, t)][3] * W_H2O[t] for t in TARS)
            for t in TARS:
                for sp, nu in STOICH[t].items():
                    sp_s[sp] += raw_r11[(ch, c, t)][3] * nu
            if float(ts[c]) > T_CLAMP:
                ov += ceq
                ov_c.append({"zone": CH_ZONE[ch], "cell": c, "T_k": float(ts[c]), "T_c": float(ts[c] - 273.15), "dT_over_900_k": float(ts[c] - T_CLAMP), "h2o_eq_mol_s": ceq})
        ch_sto[ch] = sp_s | {"over_900c_h2o_eq_mol_s": ov, "over_900c_cells": ov_c}
    tot_sp = {sp: sum(ch_sto[ch][sp] for ch in CHANNELS) for sp in ("H2O", "CO", "H2", "CH4")}
    for ch in CHANNELS:
        ch_sto[ch] |= {"share_of_total_pct": {sp: 100.0 * ch_sto[ch][sp] / tot_sp[sp] for sp in tot_sp}, "over_900c_share_of_total_r11_pct": 100.0 * ch_sto[ch]["over_900c_h2o_eq_mol_s"] / (-tot_sp["H2O"]), "over_900c_share_of_channel_pct": 100.0 * ch_sto[ch]["over_900c_h2o_eq_mol_s"] / (-ch_sto[ch]["H2O"])}
    ch_sto |= {"total": tot_sp, "note": "non_coupled_ledger_share_only_not_extrapolation_error_or_bound"}
    dz, db, df = float(fr.freeboard_height_m), float(fr.bed_diameter_m), float(fr.freeboard_diameter_m)
    vf_ref, vf_act = [float(section_volume_m3((7 - c) * dz, (8 - c) * dz, db, df)) for c in range(8)], [float(v) for v in fr.v_freeboard_m3]
    summary = {
        "label": label, "verification": verif,
        "a_replay": {"ratios_recomputed": recomp, "ratios_run_json": run["ratios"], "ratios_abs_diff": rdiff, "max_ratio_diff": max(rdiff.values()), "max_exchange_diff_mol_s": max_ex, "max_tar_norm_residual": max_norm, "max_tar_res_gap_mol_s": max_res_gap, "max_tar_res_norm_gap": max_res_gap / n_ref, "free7_inflow_gap_mol_s": f7_gap, "pyro_bubble_max_mol_s": 0.0, "measurements": run.get("measurements", {})},
        "b1_global": {"pyro": pack_tar(py_t), "r10": pack_tar(r10_t), "r11": pack_tar(r11_t), "out": pack_tar(out_t), "closure_gap": pack_tar(gap_t), "r11_q_h2o_mol_s": tot_sp["H2O"], "r10_o2_total_mol_s": sum(-v["O2"] for (*_, r, _), v in rxn.items() if r == "R10"), "r6_h2o_total_mol_s": r6_h2o, "r10_key_cells": {"bed_7": {"suspension": b7s, "bubble": b7b, "total": {k: b7s[k] + b7b[k] for k in b7s}}, "free_6": r10_cell("freeboard", 6, "free")}, "bed7_o2_by_reaction": o2_b7, "bed7_state": {"T_k": float(st.bed_temperature_k[7]), "G_bd_m3_s": float(g_bd[7]), "F_s_mol_s": float(gs[7].sum()), "F_b_mol_s": float(gb[7].sum()), "y_O2_s": float(ys7[7]), "y_O2_b": float(yb7[7]), "c_O2_s": float(cs7[7]), "c_O2_b": float(cb7[7]), "c_H2_s": float(cs7[2]), "c_H2_b": float(cb7[2]), "c_CO_s": float(cs7[0]), "c_CO_b": float(cb7[0]), "c_tar_s": {t: float(cs_a[7, i]) for i, t in enumerate(TARS)}, "c_tar_b": {t: float(cb_a[7, i]) for i, t in enumerate(TARS)}}},
        "b2_cells": {"bed": bed_cells, "freeboard": free_cells},
        "b3_pyrolysis": {"bed": pack_tar(py_b) | {"ratio_c6_to_c10": py_b["C6H6"] / py_b["C10H8"]}, "freeboard": pack_tar(py_f) | {"ratio_c6_to_c10": py_f["C6H6"] / py_f["C10H8"]}, "total": pack_tar(py_t) | {"ratio_c6_to_c10": py_t["C6H6"] / py_t["C10H8"]}, "ratio_nonzero_cells_min": min(cratios), "ratio_nonzero_cells_max": max(cratios), "bed7_share_of_bed_tar": float(fr.pyro_bed_mol_s[7, [11, 12]].sum() / fr.pyro_bed_mol_s[:, [11, 12]].sum()), "bed_cell_h2o_eq_7_to_0": [sec(fr.pyro_bed_mol_s[c])["h2o_eq"] for c in range(7, -1, -1)], "free_cell_h2o_eq_7_to_0": [sec(fr.pyro_freeboard_mol_s[c])["h2o_eq"] for c in range(7, -1, -1)]},
        "b4_sections": {"bed0_s": sec(gs[0]), "bed0_b": sec(gb[0]), "bed0_total": sec(gs[0] + gb[0]), "free7_to_6": sec(gf[7]), "free6_to_5": sec(gf[6]), "free0_out": free0, "r11_q_h2o_segments": seg_r11},
        "b5_channels": ch_sto,
        "b6_volumes": {"v_freeboard_m3_0_to_7": vf_act, "v_freeboard_sum_m3": sum(vf_act), "v_freeboard_ref_m3_0_to_7": vf_ref, "v_freeboard_max_diff_m3": max(abs(a - b) for a, b in zip(vf_act, vf_ref)), "v_suspension_m3_0_to_7": [float(v) for v in fr.v_suspension_m3], "v_suspension_sum_m3": float(fr.v_suspension_m3.sum()), "v_bubble_m3_0_to_7": [float(v) for v in fr.v_bubble_m3], "v_bubble_sum_m3": float(fr.v_bubble_m3.sum()), "v_bubble_exchange_matches_bubble": bool(np.array_equal(fr.v_bubble_exchange_m3, fr.v_bubble_m3)), "bed_gas_sum_m3": float(fr.v_suspension_m3.sum() + fr.v_bubble_m3.sum()), "bed_geom_sum_m3": float(8.0 * math.pi * (0.5 * db) ** 2 * fr.bed_height_m)},
        "c6_bubble_metrics": c6_rows,
    }
    return summary, {"raw_r11": raw_r11, "g_bd": g_bd, "c_s": cs_a, "c_b": cb_a, "st": st, "tau_f": tau_f, "bed0_eq": summary["b4_sections"]["bed0_total"]["h2o_eq"], "bed0_c": summary["b4_sections"]["bed0_total"]["tar_c"]}


def compare_pair(s0: dict[str, Any], c0: dict[str, Any], s1: dict[str, Any], c1: dict[str, Any]) -> dict[str, Any]:
    g0, g1 = s0["b1_global"], s1["b1_global"]
    d_py, d_r10, d_r11, d_out = (sub_dict(g0[m], g1[m]) for m in ("pyro", "r10", "r11", "out"))
    dq = g1["r11_q_h2o_mol_s"] - g0["r11_q_h2o_mol_s"]
    rnames = sorted(set(g0["bed7_o2_by_reaction"]["total"]) | set(g1["bed7_o2_by_reaction"]["total"]))
    d_o2 = {ph: {r: g1["bed7_o2_by_reaction"][ph].get(r, 0.0) - g0["bed7_o2_by_reaction"][ph].get(r, 0.0) for r in rnames} for ph in ("suspension", "bubble", "total")}
    tkeys = ("C6H6", "C10H8", "tar", "tar_c", "h2o_eq")
    sdiff = {k: sub_dict(s0["b4_sections"][k], s1["b4_sections"][k], tkeys) | {"tar_pct_change": 100.0 * (s1["b4_sections"][k]["tar"] - s0["b4_sections"][k]["tar"]) / s0["b4_sections"][k]["tar"]} for k in ("bed0_s", "bed0_b", "bed0_total", "free7_to_6", "free6_to_5", "free0_out")}
    fnames = ("dr", "k_T", "scale", "c_tar", "zero_shift")
    ieq, rows, me_ext, me_eq = {f: [] for f in fnames}, [], 0.0, 0.0
    for ch in CHANNELS:
        for c in range(7, -1, -1):
            for t in TARS:
                k0, sc0, ct0, r0 = c0["raw_r11"][(ch, c, t)]
                k1, sc1, ct1, r1 = c1["raw_r11"][(ch, c, t)]
                dr = r1 - r0
                vals = (dr, log_mean(r1, r0) * math.log(k1 / k0), log_mean(r1, r0) * math.log(sc1 / sc0), log_mean(r1, r0) * math.log(ct1 / ct0), 0.0) if min(k0, k1, sc0, sc1, ct0, ct1, r0, r1) > 0.0 else (dr, 0.0, 0.0, 0.0, dr)
                err, weq = abs(sum(vals[1:]) - dr), W_H2O[t]
                me_ext, me_eq = max(me_ext, err), max(me_eq, err * weq)
                d_ext = dict(zip(fnames, vals))
                d_eq = {f: v * weq for f, v in d_ext.items()}
                rows.append({"channel": ch, "cell": c, "tar": t, "scale_name": "m_cat" if ch == "corella_susp" else "V", "r0": r0, "r1": r1, "err": err} | d_ext | {"h2o_eq": d_eq})
                for f in fnames:
                    ieq[f].append((ch, c, t, d_eq[f]))
    seg_lmdi = {sg: {"all_channels": {f: agg_factor([x for x in ieq[f] if (CH_ZONE[x[0]], x[1]) in cs]) for f in fnames}, "by_channel": {ch: {f: agg_factor([x for x in ieq[f] if x[0] == ch and (CH_ZONE[ch], x[1]) in cs]) for f in fnames} for ch in CHANNELS if any(z == CH_ZONE[ch] for z, _ in cs)}} for sg, cs in SEGMENTS.items()}
    mcat = [{"cell": b0["cell"], "m_char_0": b0["m_char_kg"], "m_char_1": b1["m_char_kg"], "d_m_char": b1["m_char_kg"] - b0["m_char_kg"], "m_inert_0": b0["m_inert_kg"], "m_inert_1": b1["m_inert_kg"], "d_m_inert": b1["m_inert_kg"] - b0["m_inert_kg"], "d_m_cat": b1["m_cat_kg"] - b0["m_cat_kg"]} for b0, b1 in zip(s0["b2_cells"]["bed"], s1["b2_cells"]["bed"])]
    dj_rows, dj_mt, dj_me = [], 0.0, 0.0
    for c in range(7, -1, -1):
        g_0, g_1 = float(c0["g_bd"][c]), float(c1["g_bd"][c])
        for i, t in enumerate(TARS):
            dc0, dc1 = float(c0["c_s"][c, i] - c0["c_b"][c, i]), float(c1["c_s"][c, i] - c1["c_b"][c, i])
            j0, j1 = g_0 * dc0, g_1 * dc1
            d_conc, d_cond = 0.5 * (g_0 + g_1) * (dc1 - dc0), 0.5 * (dc0 + dc1) * (g_1 - g_0)
            err = abs((d_conc + d_cond) - (j1 - j0))
            dj_mt, dj_me = max(dj_mt, err), max(dj_me, err * W_H2O[t])
            bd = {"J0": j0, "J1": j1, "dJ": j1 - j0, "dJ_conc": d_conc, "dJ_cond": d_cond}
            dj_rows.append({"cell": c, "tar": t, "err": err} | bd | {"h2o_eq": {k: v * W_H2O[t] for k, v in bd.items()}})
    dj_seg = {sg: {u: {m: agg_factor([("exchange", r["cell"], r["tar"], r[m] if u == "tar" else r["h2o_eq"][m]) for r in dj_rows if ("bed", r["cell"]) in SEGMENTS[sg]]) for m in ("dJ", "dJ_conc", "dJ_cond")} for u in ("tar", "h2o_eq")} for sg in ("bed_7", "bed_6_0", "bed_total")}
    pb0, pb1 = s0["b3_pyrolysis"]["bed_cell_h2o_eq_7_to_0"], s1["b3_pyrolysis"]["bed_cell_h2o_eq_7_to_0"]
    return {
        "status": "OK",
        "b1_diff": {"d_pyro": d_py, "d_r10": d_r10, "d_r11": d_r11, "d_out": d_out, "d_q_r11_h2o_mol_s": dq, "closure_gap_h2o_eq": (d_r10["h2o_eq"] - d_py["h2o_eq"] + d_out["h2o_eq"]) - dq, "shares_of_d_q_r11_h2o_pct": {"d_r10_eq": 100.0 * d_r10["h2o_eq"] / dq, "neg_d_pyro_eq": -100.0 * d_py["h2o_eq"] / dq, "d_out_eq": 100.0 * d_out["h2o_eq"] / dq}, "d_r10_o2_total_mol_s": g1["r10_o2_total_mol_s"] - g0["r10_o2_total_mol_s"], "d_r6_h2o_total_mol_s": g1["r6_h2o_total_mol_s"] - g0["r6_h2o_total_mol_s"], "d_r10_bed7": {ph: sub_dict(g0["r10_key_cells"]["bed_7"][ph], g1["r10_key_cells"]["bed_7"][ph]) for ph in ("suspension", "bubble", "total")}, "d_r10_free6": sub_dict(g0["r10_key_cells"]["free_6"], g1["r10_key_cells"]["free_6"]), "d_bed7_o2_by_reaction": d_o2},
        "b4_diff": {"sections": sdiff, "r11_q_h2o_segments": sub_dict(s0["b4_sections"]["r11_q_h2o_segments"], s1["b4_sections"]["r11_q_h2o_segments"]), "d_pyro_bed7_h2o_eq": pb1[0] - pb0[0], "d_pyro_bed6_0_h2o_eq": sum(pb1[1:]) - sum(pb0[1:]), "d_pyro_free_h2o_eq": s1["b3_pyrolysis"]["freeboard"]["h2o_eq"] - s0["b3_pyrolysis"]["freeboard"]["h2o_eq"]},
        "c_lmdi": {"sign_convention": "positive = more R11 tar/H2O consumed in target snapshot", "max_err_extent_mol_s": me_ext, "max_err_h2o_eq_mol_s": me_eq, "segments_h2o_eq": seg_lmdi, "m_cat_breakdown": mcat, "items": rows},
        "c5_exchange_diff": {"max_err_tar_mol_s": dj_mt, "max_err_h2o_eq_mol_s": dj_me, "segments": dj_seg, "items": dj_rows},
    }


def run_probes(ctx: dict[str, Any], gap_f: float, gap_d: float, feed_c: float, with_cells: bool) -> dict[str, Any]:
    specs = {
        "base": (54200.0, 100500.0, False, "extrapolate", 1.0),
        "P1_serio_clamp_900C": (54200.0, 100500.0, True, "extrapolate", 1.0),
        "P2a_serio_s15": (996.0, 64500.0, False, "extrapolate", 1.0),
        "P2b_serio_s15_clamp_900C": (996.0, 64500.0, True, "extrapolate", 1.0),
        "P3_corella_truncate_900C": (54200.0, 100500.0, False, "truncate", 1.0),
        "P4_freeboard_serio_zero": (54200.0, 100500.0, False, "extrapolate", 0.0),
    }
    st, tau_f = ctx["st"], ctx["tau_f"]
    out: dict[str, Any] = {"note": "non_coupled_frozen_state_probes_not_predictions_or_bounds", "sum_tau_s": float(tau_f.sum()), "free7_in_h2o_eq_mol_s": ctx["bed0_eq"], "probes": {}}
    base_ch, base_r = {}, 0.0
    for name, (k0, ea, clamp, cmode, fmult) in specs.items():
        ch_sp, cells = {ch: {sp: 0.0 for sp in ("H2O", "CO", "H2", "CH4", "tar")} for ch in CHANNELS}, []
        for ch in CHANNELS:
            ts = st.bed_temperature_k if CH_ZONE[ch] == "bed" else st.freeboard_temperature_k
            for c in range(7, -1, -1):
                tk = float(ts[c])
                kp = k_corella(tk, cmode) if ch == "corella_susp" else (fmult if ch == "serio_free" else 1.0) * k_serio(tk, k0, ea, clamp)
                b_eq = p_eq = 0.0
                for t in TARS:
                    _, sc_t, ct_t, rb_t = ctx["raw_r11"][(ch, c, t)]
                    rp_t = kp * sc_t * ct_t
                    ch_sp[ch]["tar"] += rp_t
                    for sp, nu in STOICH[t].items():
                        ch_sp[ch][sp] += rp_t * nu
                    b_eq, p_eq = b_eq + rb_t * W_H2O[t], p_eq + rp_t * W_H2O[t]
                if with_cells:
                    cells.append({"channel": ch, "cell": c, "T_c": tk - 273.15, "k_base": ctx["raw_r11"][(ch, c, "C6H6")][0], "k_probe": kp, "base_h2o_eq": b_eq, "probe_h2o_eq": p_eq, "d_q_h2o_saved": b_eq - p_eq})
        ch_sp["total"] = {sp: sum(ch_sp[ch][sp] for ch in CHANNELS) for sp in ch_sp["corella_susp"]}
        ktau = [fmult * k_serio(float(st.freeboard_temperature_k[c]), k0, ea, clamp) * float(tau_f[c]) for c in range(7, -1, -1)]
        rc, rp = math.prod(1.0 / (1.0 + v) for v in ktau), math.exp(-sum(ktau))
        if name == "base":
            base_ch, base_r = ch_sp, rc
        dq, dc_h2o = sub_dict(base_ch["total"], ch_sp["total"]), ctx["bed0_eq"] * (rc - base_r)
        entry: dict[str, Any] = {
            "single_step_channels": {ch: {"base_h2o_eq": -base_ch[ch]["H2O"], "probe_h2o_eq": -ch_sp[ch]["H2O"], "d_q_h2o_saved": ch_sp[ch]["H2O"] - base_ch[ch]["H2O"], "rel_change_pct": 100.0 * (ch_sp[ch]["H2O"] - base_ch[ch]["H2O"]) / base_ch[ch]["H2O"]} for ch in (*CHANNELS, "total")},
            "single_step_d_q_mol_s": dq, "single_step_h2o_pct_gap_const_f": 100.0 * dq["H2O"] / gap_f, "single_step_h2o_pct_gap_const_dry": 100.0 * dq["H2O"] / gap_d,
            "freeboard_cascade": {"k_tau_7_to_0": ktau, "sum_k_tau": sum(ktau), "R_cstr": rc, "X_cstr_pct": 100.0 * (1.0 - rc), "R_pfr": rp, "X_pfr_pct": 100.0 * (1.0 - rp), "slip_h2o_eq_mol_s": ctx["bed0_eq"] * rc, "d_h2o_saved_vs_base_mol_s": dc_h2o, "pct_gap_const_f": 100.0 * dc_h2o / gap_f, "pct_gap_const_dry": 100.0 * dc_h2o / gap_d, "slip_c_pct_of_feed_c": 100.0 * ctx["bed0_c"] * rc / feed_c},
        }
        out["probes"][name] = entry | ({"cells": cells} if with_cells else {})
    return out


def main(hash_map: dict[str, tuple[Path, dict[str, str]]] | None = None, out_path: Path = OUT_PATH) -> dict[str, Any]:
    t0 = time.perf_counter()
    signal.alarm(300)
    phys = assemble_case(ROOT / "data/cases/vtt_pressurized.json", "1").physical
    refs = tuple(float(v) for v in _references(phys))
    feed_c = refs[1] * float(phys.carbon_mass_fraction_wf) / (float(atomic_weight("C")) * 1e-3)
    snaps, ctxs = {}, {}
    for label, (sdir, exp) in (hash_map or expected_hashes()).items():
        v = verify_snapshot(sdir, exp)
        if v["status"] == "OK":
            snaps[label], ctxs[label] = analyze_snapshot(label, sdir, refs, feed_c, v)
        else:
            snaps[label] = {"label": label, "verification": v, "status": v["status"]}
    scales = None
    if "t31" in ctxs:
        f_out, y0 = snaps["t31"]["b4_sections"]["free0_out"]["F_out_mol_s"], snaps["t31"]["b4_sections"]["free0_out"]["y_h2o_wet"]
        dy = Y_TARGET - y0
        scales = {"y0_wet": y0, "y_target_wet": Y_TARGET, "delta_y": dy, "t31_f_out_mol_s": f_out, "gap_const_f_mol_s": f_out * dy, "gap_const_dry_mol_s": f_out * dy / (1.0 - Y_TARGET)}
    pairs = {f"{a}_to_{b}": (compare_pair(snaps[a], ctxs[a], snaps[b], ctxs[b]) if (a in ctxs and b in ctxs) else {"status": "BLOCKED_MISSING_SNAPSHOT", "missing": [k for k in (a, b) if k not in ctxs]}) for a, b in (("t31", "t36"), ("t31", "t35"))}
    probes = {k: (run_probes(ctxs[k], scales["gap_const_f_mol_s"], scales["gap_const_dry_mol_s"], feed_c, k == "t31") if (k in ctxs and scales) else {"status": "BLOCKED_MISSING_SNAPSHOT"}) for k in ("t31", "t36", "t35")}
    ledger = {"task": "T38", "base_commit": "7ef77bb", "references": {"n_ref_mol_s": refs[0], "m_ref_dry_kg_s": refs[1], "q_ref_w": refs[2], "feed_c_mol_s": feed_c, "gas_constant_j_mol_k": R_G}, "water_gap_scales": scales, "snapshots": snaps, "pairs": pairs, "probes": probes, "elapsed_seconds": time.perf_counter() - t0}
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(ledger, indent=2) + "\n")
    signal.alarm(0)
    return ledger


if __name__ == "__main__":
    main()
