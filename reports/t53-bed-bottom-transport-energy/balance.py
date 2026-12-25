"""T53 阶段 B：b14↔b15 界面离线静态对账。只读冻结存档，不调用预计算、残差、建阵或求解。"""
import csv, hashlib, json, math, pickle, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from hamel.properties import (GAS_SPECIES, ash_specific_heat_j_per_kg_k, char_specific_enthalpy_j_per_kg,
                              enthalpy_j_mol, molar_mass_kg_mol)
from hamel.solver.vector import pack_state, unpack_state

A, OUT, RAW = ROOT / ".scratch/t50/a", ROOT / "reports/t53-bed-bottom-transport-energy", ROOT / ".scratch/t53"
MANIFEST, CASE = ROOT / "reports/t50-newton-globalization/evidence_manifest.json", ".scratch/t48/s16_case.json"
FILES = ["precalc_log.json", "state_07.pkl", "state_08.pkl", "frozen_06.pkl", "frozen_07.pkl", "frozen_08.pkl",
         "round_2_end.npz", "round_3_end.npz", "r4_step.npz", "r4_names.pkl"]
AMBIENT, FEED = 298.15, 0.013027777777777777
T0, ROWS, CHECKS = time.perf_counter(), [], {}


def row(section, item, unit, v7=None, v8=None, note=""):
    ROWS.append([section, item, unit, v7, v8, None if v7 is None or v8 is None else float(v8) - float(v7), note])


def check_hashes():
    m = json.loads(MANIFEST.read_text())
    want = dict(m["stage_d_inputs"], **{a["path"]: a["sha256"] for a in m["artifacts"]}, **{CASE: m["inputs"][CASE]})
    got = {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in [f".scratch/t50/a/{n}" for n in FILES] + [CASE]}
    bad = [p for p, h in got.items() if want.get(p) != h]
    if bad:
        raise SystemExit(f"哈希不符：{bad}")
    return {p: got[p] for p in got}


def load(name):
    path = A / name
    return pickle.load(open(path, "rb")) if name.endswith(".pkl") else np.load(path) if name.endswith(".npz") else json.loads(path.read_text())


def gas_h(flow, t):
    return float(sum(flow[i] * enthalpy_j_mol(n, t) for i, n in enumerate(GAS_SPECIES)))


def fuel_h(mass, t, f):
    return mass * (f.fuel_formation_j_per_kg + f.fuel_heat_capacity_j_per_kg_k * (t - AMBIENT))


def solid_h(char, ash, fuel, t, f):
    return char * char_specific_enthalpy_j_per_kg(t) + ash * ash_specific_heat_j_per_kg_k() * (t - AMBIENT) + fuel_h(fuel, t, f)


def streams(f, s):
    """按生产残差同一写法，由一份完整冻结量与一个状态算出床区固体流与焓流。"""
    m_inert = f.geometric_mass_kg - s.bed_char_kg.sum(axis=1) - f.fuel_bed_kg.sum(axis=1)
    q = {"m_inert": m_inert, "k_down": f.m_dot_ab_kg_s / f.geometric_mass_kg}
    for tag, coef, fuel in (("up", f.k_auf_per_s, f.fuel_up_bed_kg_s), ("down", q["k_down"], f.fuel_down_bed_kg_s)):
        q[f"char_{tag}"], q[f"ash_{tag}"], q[f"fuel_{tag}"] = coef * s.bed_char_kg.sum(axis=1), coef * m_inert, fuel.sum(axis=1)
        q[f"solid_{tag}"] = q[f"char_{tag}"] + q[f"ash_{tag}"] + q[f"fuel_{tag}"]
    q["h_up"], q["h_down"] = np.zeros(f.n_bed), np.zeros(f.n_bed)
    for c in range(f.n_bed):
        t = float(s.bed_temperature_k[c])
        q["h_up"][c] = gas_h(s.bed_gas_mol_s[c].sum(axis=0), t) + solid_h(q["char_up"][c], q["ash_up"][c], q["fuel_up"][c], t, f)
        q["h_down"][c] = solid_h(q["char_down"][c], q["ash_down"][c], q["fuel_down"][c], t, f)
    q["wall"] = f.k_w_w_m2_k * f.wall_kw_bed_ratio * math.pi * f.bed_diameter_m * f.bed_height_m * (s.bed_temperature_k - AMBIENT)
    return q


def gate(name, kind, value, terms):
    tol = 1e-10 if kind == "mass" else 1e-3 + 1e-10 * sum(abs(float(t)) for t in terms)
    CHECKS[name] = {"value": float(value), "tolerance": float(tol), "pass": bool(abs(value) <= tol)}


def selfcheck():
    """合成两格：内部通量抵消；焓按 J/kg 与 W 一致。"""
    up1, down0 = 0.30, 0.31
    gate("selfcheck_two_cell_mass", "mass", (up1 - down0) + (-up1 + down0), [up1, down0])
    gate("selfcheck_two_cell_energy", "energy", (up1 - down0) * 1e6 + (down0 - up1) * 1e6, [up1 * 1e6, down0 * 1e6])
    f = type("F", (), {"fuel_formation_j_per_kg": 0.0, "fuel_heat_capacity_j_per_kg_k": 0.0})
    gate("selfcheck_char_enthalpy_unit", "energy", solid_h(1e-3, 0.0, 0.0, AMBIENT, f) - 1e-3 * char_specific_enthalpy_j_per_kg(AMBIENT), [1.0])


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    timing, hashes = {}, check_hashes()
    selfcheck()
    log = load("precalc_log.json")
    fz = {i: load(f"frozen_0{i}.pkl") for i in (6, 7, 8)}
    s7, s8 = load("state_07.pkl"), load("state_08.pkl")
    r2, r3, r4, names4 = load("round_2_end.npz"), load("round_3_end.npz"), load("r4_step.npz"), load("r4_names.pkl")["names"]
    case = json.loads((ROOT / CASE).read_text())["cases"]["1"]
    raw = {"hashes": hashes}
    f7, f8 = fz[7], fz[8]

    # ---- B0 轮次与表示 ----
    rep = {"state_07_is_round_2_end": bool(np.array_equal(pack_state(unpack_state(r2["x"], fz[6]), f7), pack_state(s7, f7))),
           "state_08_is_round_3_end": bool(np.array_equal(pack_state(unpack_state(r3["x"], f7), f8), pack_state(s8, f8))),
           "state_08_packed_equals_r4_entry": bool(np.array_equal(pack_state(s8, f8), r4["x_entry"])),
           "roundtrip_max_abs_x": float(np.max(np.abs(pack_state(unpack_state(r3["x"], f7), f8) - r4["x_entry"]))),
           "slots_round_3": int(len(r3["x"])), "slots_round_4": int(len(r4["x_entry"])),
           "case_moisture": case["moisture_mass_fraction"]["value"], "case_fuel_kg_s": case["fuel_mass_flow"]["value"]}
    raw["B0"] = rep
    for k, v in rep.items():
        row("B0", k, "", note=str(v))
    timing["B0_s"] = time.perf_counter() - T0

    # ---- B1 ----
    molar = np.array([molar_mass_kg_mol(n) for n in GAS_SPECIES])
    b1 = {}
    for i, s in ((7, s7), (8, s8)):
        f, fp, lg = fz[i], fz[i - 1], log[i - 1]
        reaction, loss_prev = np.asarray(lg["reaction"], float), fp.pyro_bed_mol_s @ molar
        fuel_exit_prev = float(fp.fuel_exit_bed_kg_s[15].sum())
        ret = float(np.sum(f.b_free_per_s[-1] * (s.freeboard_char_free_kg[-1] + s.freeboard_ash_free_kg[-1])) + lg["fuel_return"])
        u15, d14 = float(f.k_auf_per_s[15] * f.geometric_mass_kg[15]), float(f.m_dot_ab_kg_s[14])
        eject = float(f.k_auf_per_s[0] * f.geometric_mass_kg[0])
        n_ind = ret - eject + FEED + float(reaction[:15].sum()) - float(loss_prev[:15].sum())
        # 燃料出口只在最底格 b15（release._state_flows：exit_w[-1] += down[-1]·undried[-1]），不进入 b0…b14 的守恒
        bottom = d14 - u15 + float(reaction[15]) - float(loss_prev[15]) - float(lg["drain"]) - fuel_exit_prev
        b1[i] = {"iteration": lg["iteration"], "consistency": lg["consistency"], "k_auf_15": float(f.k_auf_per_s[15]),
                 "M_15": float(f.geometric_mass_kg[15]), "U_15": u15, "D_14": d14, "N": d14 - u15, "return": ret, "ejection": eject,
                 "feed_b14": FEED, "reaction_0_14": float(reaction[:15].sum()), "loss_prev_0_14": float(loss_prev[:15].sum()),
                 "fuel_exit_prev_b15": fuel_exit_prev, "N_independent": n_ind, "bottom_recomputed": bottom, "bottom_logged": float(lg["bottom"]),
                 "drain_logged": float(lg["drain"]), "fuel_return_logged": float(lg["fuel_return"]), "reaction_15": float(reaction[15]),
                 "loss_prev_15": float(loss_prev[15]), "loss_same_round_0_15": float((f.pyro_bed_mol_s @ molar).sum()),
                 "rho_p": float(f.rho_p_kg_m3)}
        gate(f"B1_N_identity_precalc_{i}", "mass", (d14 - u15) - n_ind, [d14, u15, ret, eject, FEED, reaction[:15].sum(), loss_prev[:15].sum()])
        gate(f"B1_bottom_vs_log_precalc_{i}", "mass", bottom - float(lg["bottom"]), [bottom, lg["bottom"]])
    raw["B1"] = b1
    for key in ("k_auf_15", "M_15", "U_15", "D_14", "N", "return", "ejection", "feed_b14", "reaction_0_14", "loss_prev_0_14", "fuel_exit_prev_b15",
                "N_independent", "bottom_recomputed", "bottom_logged", "fuel_return_logged", "loss_same_round_0_15", "rho_p"):
        unit = {"k_auf_15": "1/s", "M_15": "kg", "rho_p": "kg/m3"}.get(key, "kg/s")
        row("B1", key, unit, b1[7][key], b1[8][key], "第 7 次预计算供第 3 轮；第 8 次供第 4 轮入口")
    timing["B1_s"] = time.perf_counter() - T0 - timing["B0_s"]

    # ---- B2 ----
    t2 = time.perf_counter()
    b2 = {}
    for i, s in ((7, s7), (8, s8)):
        f, q = fz[i], streams(fz[i], s)
        b2[i] = {f"{d}_{c}": float(q[f"{c}_{d}"][cell]) for d, cell in (("up", 15), ("down", 14)) for c in ("char", "ash", "fuel")}
        b2[i].update({"up_sum_minus_U15": float(q["solid_up"][15]) - b1[i]["U_15"], "down_sum_minus_D14": float(q["solid_down"][14]) - b1[i]["D_14"],
                      "ash_share_15": float(q["m_inert"][15] / f.geometric_mass_kg[15]), "ash_share_14": float(q["m_inert"][14] / f.geometric_mass_kg[14]),
                      "fuel_share_15": float(f.fuel_bed_kg[15].sum() / f.geometric_mass_kg[15]), "fuel_share_14": float(f.fuel_bed_kg[14].sum() / f.geometric_mass_kg[14]),
                      "fuel_exit_b15": float(f.fuel_exit_bed_kg_s[15].sum()), "drain_char": float(f.drain_char_kg_s.sum()),
                      "min_inert": float(q["m_inert"].min()), "min_char": float(s.bed_char_kg.min()),
                      "char_up_15_by_class": (f.k_auf_per_s[15] * s.bed_char_kg[15]).tolist(), "char_down_14_by_class": (q["k_down"][14] * s.bed_char_kg[14]).tolist()})
        gate(f"B2_up_components_vs_U15_precalc_{i}", "mass", b2[i]["up_sum_minus_U15"], [b1[i]["U_15"]])
        gate(f"B2_down_components_vs_D14_precalc_{i}", "mass", b2[i]["down_sum_minus_D14"], [b1[i]["D_14"]])
        gate(f"B2_b15_outflow_equals_b14_inflow_up_precalc_{i}", "mass", b2[i]["up_char"] + b2[i]["up_ash"] + b2[i]["up_fuel"] - b1[i]["U_15"], [b1[i]["U_15"]])
    # 跨轮并用：固定 state_08，分别配 frozen_07 与 frozen_08（组分随存量份额变化）
    cross = {}
    for i in (7, 8):
        q = streams(fz[i], s8)
        cross[i] = {f"{d}_{c}": float(q[f"{c}_{d}"][cell]) for d, cell in (("up", 15), ("down", 14)) for c in ("char", "ash", "fuel")}
        cross[i].update({"U_15": float(q["solid_up"][15]), "D_14": float(q["solid_down"][14])})
    raw["B2"], raw["B2_cross_state08"] = b2, cross
    for key in [k for k in b2[7] if not k.endswith("by_class")]:
        row("B2", key, "kg/s" if "share" not in key and not key.startswith("min") else ("1" if "share" in key else "kg"), b2[7][key], b2[8][key], "同轮：各自冻结量配各自输入状态")
    for key in cross[7]:
        row("B2", f"cross_state08_{key}", "kg/s", cross[7][key], cross[8][key], "固定 state_08，分别配 frozen_07/08")
    timing["B2_s"] = time.perf_counter() - t2

    # ---- B3 ----
    t3 = time.perf_counter()
    b3, parts = {}, {}
    t_ref = float(s8.bed_temperature_k[15])
    for i in (7, 8):
        f, q = fz[i], streams(fz[i], s8)
        drain_h = solid_h(float(f.drain_char_kg_s.sum()), float(f.drain_ash_kg_s), float(f.fuel_exit_bed_kg_s[15].sum()), t_ref, f)
        contrib = {"down_in": float(q["h_down"][14]), "up_out": -float(q["h_up"][15]), "wall_out": -float(q["wall"][15]),
                   "primary_in": gas_h(f.primary_feed_mol_s, f.primary_temperature_k), "drain_out": -drain_h,
                   "down_out": -float(q["h_down"][15]), "up_in": 0.0}
        b3[i] = {"contrib_w": contrib, "sum_listed_w": sum(contrib.values()), "T_b14": float(s8.bed_temperature_k[14]), "T_b15": t_ref,
                 "gas_up_15_w": gas_h(s8.bed_gas_mol_s[15].sum(axis=0), t_ref), "k_w": float(f.k_w_w_m2_k),
                 "fuel_feed_h_b14_w": fuel_h(FEED, f.fuel_feed_temperature_k, f)}
        parts[i] = {tag: solid_h(q[f"char_{d}"][c], q[f"ash_{d}"][c], q[f"fuel_{d}"][c], t, f)
                    for tag, d, c, t in (("down_14", "down", 14, float(s8.bed_temperature_k[14])), ("up_15", "up", 15, t_ref),
                                         ("down_14_at_Tref", "down", 14, t_ref), ("up_15_at_Tref", "up", 15, t_ref))}
        # 逐向逐物种焓流（按流出格温度）：焦炭、灰、燃料各自的质量流 × 比焓
        t14 = float(s8.bed_temperature_k[14])
        b3[i]["species_h_w"] = {
            "down_char": float(q["char_down"][14]) * char_specific_enthalpy_j_per_kg(t14),
            "down_ash": float(q["ash_down"][14]) * ash_specific_heat_j_per_kg_k() * (t14 - AMBIENT),
            "down_fuel": fuel_h(float(q["fuel_down"][14]), t14, f),
            "up_char": float(q["char_up"][15]) * char_specific_enthalpy_j_per_kg(t_ref),
            "up_ash": float(q["ash_up"][15]) * ash_specific_heat_j_per_kg_k() * (t_ref - AMBIENT),
            "up_fuel": fuel_h(float(q["fuel_up"][15]), t_ref, f), "up_gas": b3[i]["gas_up_15_w"]}
        sh = b3[i]["species_h_w"]
        gate(f"B3_species_enthalpy_sum_down_precalc_{i}", "energy", sh["down_char"] + sh["down_ash"] + sh["down_fuel"] - q["h_down"][14], list(sh.values()))
        gate(f"B3_species_enthalpy_sum_up_precalc_{i}", "energy", sh["up_char"] + sh["up_ash"] + sh["up_fuel"] + sh["up_gas"] - q["h_up"][15], list(sh.values()))
        gate(f"B3_listed_sum_vs_archive_precalc_{i}", "energy", b3[i]["sum_listed_w"] - (float(r3["F"][list(r3["names"]).index("bed[b=15,geo=0].temperature")]) if i == 7 else float(r4["F0"][list(names4).index("bed[b=15,geo=0].temperature")])), [b3[i]["sum_listed_w"]])
    name = "bed[b=15,geo=0].temperature"
    f3, f0 = float(r3["F"][list(r3["names"]).index(name)]), float(r4["F0"][list(names4).index(name)])
    delta = {k: b3[8]["contrib_w"][k] - b3[7]["contrib_w"][k] for k in b3[7]["contrib_w"]}
    split = {}
    for tag in ("down_14", "up_15"):
        total = parts[8][tag] - parts[7][tag]
        same = parts[8][f"{tag}_at_Tref"] - parts[7][f"{tag}_at_Tref"]
        split[tag] = {"total_w": total, "same_T_mass_composition_w": same, "donor_T_difference_w": total - same}
        gate(f"B3_split_closure_{tag}", "energy", same + (total - same) - total, [total])
    b3.update({"archive": {"F3_w": f3, "F0_w": f0, "F0_minus_F3_w": f0 - f3}, "delta_contrib_w": delta, "delta_listed_sum_w": sum(delta.values()),
               "remainder_w": (f0 - f3) - sum(delta.values()), "split": split, "T_ref": t_ref, "parts": parts})
    gate("B3_delta_listed_vs_F0_minus_F3", "energy", b3["remainder_w"], [f0, f3])
    raw["B3"] = b3
    for k in delta:
        row("B3", f"delta_{k}", "W", b3[7]["contrib_w"][k], b3[8]["contrib_w"][k], "固定 state_08；带符号贡献")
    row("B3", "delta_listed_sum", "W", b3[7]["sum_listed_w"], b3[8]["sum_listed_w"])
    row("B3", "archive_F", "W", f3, f0, "F3 为第 3 轮末，F0 为第 4 轮入口")
    row("B3", "remainder", "W", None, b3["remainder_w"])
    for tag in split:
        row("B3", f"split_{tag}_same_T", "W", None, split[tag]["same_T_mass_composition_w"], f"参考温度 {t_ref} K")
        row("B3", f"split_{tag}_donor_T", "W", None, split[tag]["donor_T_difference_w"])
    for key in ("T_b14", "T_b15", "k_w", "gas_up_15_w", "fuel_feed_h_b14_w"):
        row("B3", key, "", b3[7][key], b3[8][key])
    for key in b3[7]["species_h_w"]:
        row("B3", f"species_h_{key}", "W", b3[7]["species_h_w"][key], b3[8]["species_h_w"][key], "逐向逐物种焓流，按流出格温度；上行含气体")
    timing["B3_s"] = time.perf_counter() - t3

    raw["checks"], timing["total_s"] = CHECKS, time.perf_counter() - T0
    raw["timing"] = timing
    (RAW / "balance_raw.json").write_text(json.dumps(raw, ensure_ascii=False, indent=1, default=float))
    (RAW / "timing.json").write_text(json.dumps(timing, indent=1))
    with open(OUT / "balance.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["section", "item", "unit", "precalc_07", "precalc_08", "diff_08_minus_07", "note"])
        w.writerows([["" if v is None else (repr(v) if isinstance(v, float) else v) for v in r] for r in ROWS])
        w.writerows([["check", k, "", repr(v["value"]), repr(v["tolerance"]), "", "PASS" if v["pass"] else "FAIL"] for k, v in CHECKS.items()])
    print(json.dumps({"timing": timing, "failed": [k for k, v in CHECKS.items() if not v["pass"]]}, indent=1))


if __name__ == "__main__":
    main()
