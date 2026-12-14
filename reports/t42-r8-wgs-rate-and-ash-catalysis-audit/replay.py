"""T42 只读离线审计：R8 逐格逐相账、双口径反应热、Da_R8、式(5.49) 冻结参照、冻结计量平移与自由空间翻号、
跨基准 Q_WGS、bed 7 逐相氧分配与 T41 三行合同核对。每份快照只调一次 evaluate_residual(..., ledger=True)；硬超时 300 s。"""
import hashlib, json, math, pickle, signal, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:  # 任意 cwd 可复跑，不依赖 editable 安装
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.kinetics import r8_equilibrium_constant, r8_water_gas_shift_rate  # noqa: E402
from hamel.properties import chemical_potential_j_mol, enthalpy_j_mol, gas_constant_j_mol_k  # noqa: E402
from hamel.properties.data import GAS_SPECIES, atoms  # noqa: E402
from hamel.solver.driver import _blocks, _references, block_ratios  # noqa: E402
from hamel.solver.residual import evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402

EXEC_COMMIT = "dec5ce9"  # dec5ce9=核心速率与账目；6c4078c=仅重生成字段（cho_projection 增报、气泡 Da 0.0）
OUT = Path(__file__).resolve().parent / "ledger.json"
SNAPS = {"A": ROOT / ".scratch/t31", "C": ROOT / ".scratch/t40-hotstart"}
FILES = ("state.npz", "frozen.pkl", "run.json")
T33, T40 = "reports/t33-bed-to-secondary-audit/ledger.json", "reports/t40-s14-hover-cold-start/ledger.json"
T41 = "reports/t41-freeboard-enthalpy-and-profile-audit/ledger.json"
I = {name: index for index, name in enumerate(GAS_SPECIES)}
AMBIENT, JG = 298.15, ("CO", "H2O", "H2", "CO2")
TARGET = {"CO": (0.164, 0.0164, 0.009), "CO2": (0.091, 0.015, 0.004),
          "H2": (0.109, 0.015, 0.004), "H2O": (0.122, 0.015, 0.013)}
SCALE = (0.5, 0.2, 0.1, 0.05, 0.02, 0.01)


def _norm(diff, *terms) -> float:
    return abs(float(diff)) / max(sum(abs(float(t)) for t in terms), 1.0)


def _mu(T):
    return [chemical_potential_j_mol(n, T) for n in JG]


def r8_k(T, p) -> float:
    """式 (5.45) 的比速率前因子，mol/(s·kg 灰)。a_R8 = 0.02（ADR 0013），p 取 atm（ADR 0010 第 2 条）。"""
    atm = p / 101_325.0
    return 0.02 * 2.77e8 * math.exp(-13_971.0 / T) * atm ** (0.5 - atm / 250.0) * math.exp(-8.91 + 5_553.0 / T)


def delta_h(T) -> float:
    """式 (5.42) 计量 CO + H2O → H2 + CO2 的反应焓，J/mol CO。负为放热。"""
    h = {n: enthalpy_j_mol(n, T) for n in JG}
    return -h["CO"] - h["H2O"] + h["H2"] + h["CO2"]


def verify() -> dict:
    """加载前逐份 exists() + SHA-256；期望值取自 T33/T40 账本。"""
    load = lambda rel: json.loads((ROOT / rel).read_text(encoding="utf-8"))
    a, c = load(T33)["identity"]["files"], load(T40)["identity"]["snapshots"]["HOT"]["files"]
    want = {"A": {f: (a[f]["actual"] if isinstance(a[f], dict) else a[f]) for f in FILES}, "C": {f: c[f]["expected"] for f in FILES}}
    checks = {}
    for key, expected in want.items():
        got = {f: hashlib.sha256((SNAPS[key] / f).read_bytes()).hexdigest() if (SNAPS[key] / f).exists() else "MISSING"
               for f in FILES}
        bad = [f for f in FILES if got[f] != expected[f]]
        checks[key] = {"dir": str(SNAPS[key].relative_to(ROOT)), "files": got, "expected": expected,
                       "status": "OK" if not bad else "MISSING", "mismatch": bad}
    return checks


def evaluate(key: str):
    vector = np.load(SNAPS[key] / "state.npz")["x"]
    frozen = pickle.loads((SNAPS[key] / "frozen.pkl").read_bytes())
    run = json.loads((SNAPS[key] / "run.json").read_text(encoding="utf-8"))
    return frozen, unpack_state(vector, frozen), run, evaluate_residual(vector, frozen, ledger=True)


def row(zone, cell, phase, flow, ash, T, P, extent, q_ledger, mus, R, ash_free=None, ash_hover=None) -> dict:
    """一格一相（或自由空间一格）的 R8 完整账。Q 的分母 ≤ 0 时记 None。"""
    total = float(flow.sum())
    y = {n: float(flow[I[n]]) / total for n in JG}
    K = r8_equilibrium_constant(*mus, T, R)
    y_eq = y["CO2"] * y["H2"] / (K * y["H2O"]) if y["H2O"] > 0.0 else None
    Q = y["CO2"] * y["H2"] / (y["CO"] * y["H2O"]) if (y["CO"] > 0.0 and y["H2O"] > 0.0) else None
    rebuilt = r8_water_gas_shift_rate(y["CO"], y["H2O"], y["H2"], y["CO2"], *mus, T, P, R, ash).extent_mol_s
    k = r8_k(T, P)
    e = y["H2"] * y["CO2"] / (K * y["H2O"]) if y["H2O"] > 0.0 else None
    # 合法零灰相（气泡相）按连续极限记 0.0，只有非法分母才记 None。
    da = (k * ash / total * (1.0 + e * (1.0 / y["H2O"] + 1.0 / y["H2"] + 1.0 / y["CO2"]))
          if total > 0.0 and min(y["H2O"], y["H2"], y["CO2"]) > 0.0 else None)
    dm = {n: y[n] * P for n in JG}
    extent_49 = 8.82e-7 * math.exp(-90_853.0 / (R * T)) * (
        dm["CO"] * dm["H2O"] - dm["H2"] * dm["CO2"] / K) * ash
    return {
        "zone": zone, "cell": cell, "phase": phase, "T_K": T, "P_Pa": P, "F_mol_s": total, "m_ash_kg": ash,
        "ash_free_kg": ash_free, "ash_hover_kg": ash_hover, **{f"y_{n}": y[n] for n in JG},
        "K_eq": K, "y_eq_CO": y_eq, "driving": None if y_eq is None else y["CO"] - y_eq,
        "Q_WGS": Q, "Q_over_K": None if Q is None else Q / K,
        "extent_mol_s": extent, "q_ledger_CO2": q_ledger, "extent_rebuilt_mol_s": rebuilt,
        "recon_norm": None if q_ledger is None else _norm(rebuilt - q_ledger, rebuilt, q_ledger),
        "dH_T_J_mol": delta_h(T), "dH_298_J_mol": delta_h(AMBIENT),
        "heat_T_W": extent * delta_h(T), "heat_298_W": extent * delta_h(AMBIENT),
        "k_R8_mol_s_kg": k, "Da_R8": da, "one_over_1pDa": None if da is None else 1.0 / (1.0 + da),
        "k_m_over_F": k * ash / total if total > 0.0 else None, "extent_49_mol_s": extent_49,
    }


def r8_book(frozen, state, result, key) -> dict:
    R = gas_constant_j_mol_k()
    by = {(r["zone"], r["cell"], r["phase"]): float(r["q"]["CO2"]) for r in result.ledger if r["reaction"] == "R8"}
    rows = []
    for cell in range(frozen.n_bed):
        T, P, mus, ash = float(state.bed_temperature_k[cell]), float(frozen.bed_pressure_pa[cell]), _mu(float(state.bed_temperature_k[cell])), float(result.m_inert_bed_kg[cell])
        for phase, idx, a in (("suspension", 0, ash), ("bubble", 1, 0.0)):
            rows.append(row("bed", cell, phase, state.bed_gas_mol_s[cell, idx], a, T, P,
                            by.get(("bed", cell, phase), 0.0), by.get(("bed", cell, phase), 0.0), mus, R))
        rows.append(row("bed", cell, "mix", state.bed_gas_mol_s[cell].sum(axis=0), ash, T, P,
                        sum(by.get(("bed", cell, p), 0.0) for p in ("suspension", "bubble")), None, mus, R))
    for cell in range(frozen.n_freeboard):
        T, P = float(state.freeboard_temperature_k[cell]), float(frozen.freeboard_pressure_pa[cell])
        free, hover = float(state.freeboard_ash_free_kg[cell].sum()), float(state.freeboard_ash_hover_kg[cell].sum())
        q = by.get(("freeboard", cell, "free"), 0.0)
        rows.append(row("freeboard", cell, "free", state.freeboard_gas_mol_s[cell], free + hover, T, P, q, q, _mu(T), R, free, hover))
    gaps = [r["recon_norm"] for r in rows if r["recon_norm"] is not None]
    sym = []
    for rec in result.ledger:
        if rec["reaction"] == "R8":
            q = [float(rec["q"].get(n, 0.0)) for n in ("CO", "H2O", "CO2", "H2")]
            sym.append(max(abs(q[0] - q[1]), abs(q[0] + q[2]), abs(q[0] + q[3])))
    ext = {(r["zone"], r["cell"], r["phase"]): r["extent_mol_s"] for r in rows}
    seg = {"bed_forward": sum(v for (z, c, p), v in ext.items() if z == "bed" and p != "mix" and v > 0.0),
           "bed_reverse": sum(v for (z, c, p), v in ext.items() if z == "bed" and p != "mix" and v < 0.0),
           "bed7": ext[("bed", 7, "mix")], "free7": ext[("freeboard", 7, "free")], "free6": ext[("freeboard", 6, "free")]}
    seg["bed_net"] = seg["bed_forward"] + seg["bed_reverse"]
    seg["free5_0"] = sum(ext[("freeboard", c, "free")] for c in range(5, -1, -1))
    seg["free_net"] = sum(ext[("freeboard", c, "free")] for c in range(8))
    seg["free7_6"] = seg["free7"] + seg["free6"]
    seg["whole_net"] = seg["bed_net"] + seg["free_net"]
    share = lambda a, b: None if abs(b) < 1e-15 else a / b
    seg.update(bed7_share_net=share(seg["bed7"], seg["bed_net"]), bed7_share_forward=share(seg["bed7"], seg["bed_forward"]),
               free7_6_share_net=share(seg["free7_6"], seg["free_net"]))
    heat = {}
    for name, cells, zone in (("bed7", [7], "bed"), ("bed_net", range(8), "bed"), ("free7", [7], "freeboard"),
                              ("free6", [6], "freeboard"), ("free5_0", range(6), "freeboard"), ("free_net", range(8), "freeboard")):
        pick = [r for r in rows if r["zone"] == zone and r["cell"] in cells and r["phase"] != "mix"]
        heat[name] = {"heat_T_W": sum(r["heat_T_W"] for r in pick), "heat_298_W": sum(r["heat_298_W"] for r in pick), "extent_mol_s": sum(r["extent_mol_s"] for r in pick)}
    bed = [r for r in rows if r["zone"] == "bed" and r["phase"] == "suspension"]
    da = {f"{s:g}x": {"bed7_Da": s * next(r["Da_R8"] for r in bed if r["cell"] == 7),
                      "bed_max_Da": max(s * r["Da_R8"] for r in bed), "bed_cells_ge_1": sum(s * r["Da_R8"] >= 1.0 for r in bed)}
          for s in SCALE}
    e49 = {"bed7_mol_s": next(r["extent_49_mol_s"] for r in rows if r["zone"] == "bed" and r["cell"] == 7 and r["phase"] == "suspension"),
           "bed_net_mol_s": sum(r["extent_49_mol_s"] for r in rows if r["zone"] == "bed" and r["phase"] == "suspension"),
           "free_net_mol_s": sum(r["extent_49_mol_s"] for r in rows if r["zone"] == "freeboard")}
    e49.update(bed7_ratio=share(e49["bed7_mol_s"], seg["bed7"]), bed_net_ratio=share(e49["bed_net_mol_s"], seg["bed_net"]),
               free_net_ratio=share(e49["free_net_mol_s"], seg["free_net"]))
    return {"cells": rows, "segments": seg, "heat": heat, "da_scaling": da, "eq549": e49,
            "recon_max_normalized": max(gaps), "recon_count": len(gaps), "symmetry_max": max(sym)}


def shift(state, xi) -> dict:
    """冻结计量平移：固定 F_tot 与其他反应，扣减 ξ（1:1:1:1）。静态边界，不是耦合预测。"""
    f = state.freeboard_gas_mol_s[0].astype(float).copy()
    for n, sign in (("CO", 1.0), ("H2O", 1.0), ("H2", -1.0), ("CO2", -1.0)):
        f[I[n]] += sign * xi
    y = {n: float(f[I[n]]) / float(f.sum()) for n in JG}
    Q = y["CO2"] * y["H2"] / (y["CO"] * y["H2O"]) if y["CO"] > 0.0 and y["H2O"] > 0.0 else None
    return {"y": y, "Q_WGS": Q}


def metering(state, xi_bed, xi_all) -> dict:
    out = {name: shift(state, xi) for name, xi in (("current", 0.0), ("deduct_bed_net", xi_bed), ("deduct_whole_net", xi_all))}
    for name in out:
        out[name]["vs_target"] = {n: {"value": out[name]["y"][n], "target": t, "delta": out[name]["y"][n] - t,
                                      "inside_tolerance": abs(out[name]["y"][n] - t) <= tol,
                                      "inside_est_error": abs(out[name]["y"][n] - t) <= err}
                                  for n, (t, tol, err) in TARGET.items()}
    return out


def free_flip(frozen, state, xi_bed) -> dict:
    """把床区净 R8 沿计量加回自由空间各格（保持当地 T、P、K_eq），比较 Q0/K 与 Q1/K。"""
    out, R = {}, gas_constant_j_mol_k()
    for cell in (7, 6, 5):
        T = float(state.freeboard_temperature_k[cell])
        K = r8_equilibrium_constant(*_mu(T), T, R)
        y = {}
        for tag, xi in (("0", 0.0), ("1", xi_bed)):
            f = state.freeboard_gas_mol_s[cell].astype(float).copy()
            for n, sign in (("CO", 1.0), ("H2O", 1.0), ("H2", -1.0), ("CO2", -1.0)):
                f[I[n]] += sign * xi
            y[tag] = {n: float(f[I[n]]) / float(f.sum()) for n in JG}
        Q = lambda v: v["CO2"] * v["H2"] / (v["CO"] * v["H2O"]) if v["CO"] > 0 and v["H2O"] > 0 else None
        q0, q1 = Q(y["0"]), Q(y["1"])
        out[f"free_{cell}"] = {"K_eq": K, "Q0": q0, "Q0_over_K": None if q0 is None else q0 / K,
                               "Q1": q1, "Q1_over_K": None if q1 is None else q1 / K,
                               "flip_reverse_to_forward": bool(q0 and q1 and q0 / K > 1.0 and q1 / K < 1.0)}
    return out


def cho_projection(frozen, state) -> dict:
    """指定边界条件下的守恒投影：固定出口**全部非水组分流量**，H2O 由进料 H、O 平衡分别反算。
    同时报流量、固定非水总流量与摩尔分数；不与任务卡所引 0.1085–0.1091 作跨单位相减。"""
    case_all = json.loads((ROOT / "data/cases/vtt_pressurized.json").read_text(encoding="utf-8"))
    case, fuel = case_all["cases"]["1"], case_all["fuels"][case_all["cases"]["1"]["fuel_id"]]
    wet = float(case["fuel_mass_flow"]["value"]) * float(case["moisture_mass_fraction"]["value"])
    dry = float(case["fuel_mass_flow"]["value"]) - wet
    steam = float(frozen.primary_feed_mol_s[I["H2O"]] + frozen.secondary_feed_mol_s[I["H2O"]])
    h_in = dry * float(fuel["hydrogen_mass_fraction_wf"]["value"]) / 0.001008 + 2.0 * (wet / 0.018015 + steam)
    o_in = dry * float(fuel["oxygen_mass_fraction_wf"]["value"]) / 0.016 + wet / 0.018015 + steam + 2.0 * float(
        frozen.primary_feed_mol_s[I["O2"]] + frozen.secondary_feed_mol_s[I["O2"]])
    flow, h_other, o_other = state.freeboard_gas_mol_s[0], 0.0, 0.0
    for n in GAS_SPECIES:
        if n != "H2O":
            h_other += atoms(n).get("H", 0) * float(flow[I[n]])
            o_other += atoms(n).get("O", 0) * float(flow[I[n]])
    water_h, water_o = (h_in - h_other) / 2.0, o_in - o_other
    fixed = float(flow.sum()) - float(flow[I["H2O"]])  # 固定的非水组分总流量
    co, co2, h2 = (float(flow[I[n]]) for n in ("CO", "CO2", "H2"))
    return {"method": "固定出口全部非水组分流量；H2O 由进料 H、O 平衡分别反算",
            "H_in_mol_s": h_in, "O_in_mol_s": o_in, "H2O_from_H_mol_s": water_h, "H2O_from_O_mol_s": water_o,
            "fixed_nonwater_mol_s": fixed, "F_total_from_H_mol_s": fixed + water_h, "F_total_from_O_mol_s": fixed + water_o,
            "y_H2O_from_H": water_h / (fixed + water_h), "y_H2O_from_O": water_o / (fixed + water_o),
            "y_H2O_outlet_mol_per_mol": float(flow[I["H2O"]]) / float(flow.sum()),
            "Q_from_H": co2 * h2 / (co * water_h), "Q_from_O": co2 * h2 / (co * water_o),
            "note": "指定边界条件下的守恒投影，不是 Hamel 真实水位；本边界恢复的是现行出口水分数（约 0.0603 mol/mol），"
                    "任务卡所引 0.1085–0.1091 的固定集合未能唯一确定，登记为「旧边界下的投影未复现」。"}


def oxygen(frozen, state, result) -> dict:
    """bed 7 逐相氧收支与 bed 6 残余；一次风按 feed_to_suspension 分相。"""
    ex, o2 = result.gas_exchange_mol_s[7], I["O2"]
    out = {"bed7": {}, "bed6": {}}
    for phase, idx, sign in (("suspension", 0, -1.0), ("bubble", 1, 1.0)):
        share = float(frozen.feed_to_suspension) if idx == 0 else 1.0 - float(frozen.feed_to_suspension)
        inflow = float(frozen.primary_feed_mol_s[o2]) * share
        reactions = {}
        for rec in result.ledger:
            if rec["zone"] == "bed" and rec["cell"] == 7 and rec["phase"] == phase:
                reactions[rec["reaction"]] = reactions.get(rec["reaction"], 0.0) + float(rec["q"].get("O2", 0.0))
        reaction, swapped = sum(reactions.values()), sign * float(ex[o2])
        outflow = float(state.bed_gas_mol_s[7, idx][o2])
        slot = float(result.gas_suspension_mol_s[7, o2] if idx == 0 else result.gas_bubble_mol_s[7, o2])
        rebuilt = inflow + reaction + swapped - outflow
        out["bed7"][phase] = {"primary_in_mol_s": inflow, "reaction_mol_s": reaction, "reaction_by_name": reactions,
                              "exchange_mol_s": swapped, "outflow_mol_s": outflow,
                              "outlet_y_O2": outflow / float(state.bed_gas_mol_s[7, idx].sum()),
                              "rebuilt_residual_mol_s": rebuilt, "slot_residual_mol_s": slot,
                              "recon_norm": _norm(rebuilt - slot, inflow, reaction, swapped, outflow)}
    out["bed7"]["exchange_susp_to_bub_mol_s"] = float(ex[o2])
    out["bed6"] = {"in_mol_s": float(state.bed_gas_mol_s[7, 0][o2] + state.bed_gas_mol_s[7, 1][o2]),
                   "out_mol_s": float(state.bed_gas_mol_s[6, 0][o2] + state.bed_gas_mol_s[6, 1][o2])}
    out["bed6"]["out_over_in"] = out["bed6"]["out_mol_s"] / max(out["bed6"]["in_mol_s"], 1e-30)
    return out


def cross_baseline(frozen, state, book) -> dict:
    src = json.loads((ROOT / "data/digitized/fig_7_10.json").read_text(encoding="utf-8"))
    ask = lambda rows, z, c, p: next(r["Q_WGS"] for r in rows if r["zone"] == z and r["cell"] == c and r["phase"] == p)
    out = {key: {f: ask(book[key]["cells"], *site) for f, site in
                 (("bed7_suspension", ("bed", 7, "suspension")), ("bed7_mix", ("bed", 7, "mix")),
                  ("bed0_suspension", ("bed", 0, "suspension")), ("bed0_mix", ("bed", 0, "mix")),
                  ("free0", ("freeboard", 0, "free")))} for key in ("A", "C")}
    pts = json.loads((ROOT / "data/digitized/fig_7_8.json").read_text(encoding="utf-8"))["points"]
    drop = lambda p: None in [p["CO"], p["CO2"], p["H2"], p["H2O"]] or any(lo <= p["xi"] <= hi for lo, hi in
                                                                          ((0.30, 0.32), (0.40, 0.52), (0.76, 0.90)))
    keep = [{"xi": p["xi"], "Q_WGS": p["CO2"] * p["H2"] / (p["CO"] * p["H2O"])} for p in pts if not drop(p)]
    out["bild_7_8"] = {"points": keep, "excluded_xi": [p["xi"] for p in pts if drop(p)],
                       "note": "T41 标为 low_confidence 的贴网／交叠段（0.30–0.32、0.40–0.52、0.76–0.90）已排除，未作可靠锚点"}
    c1 = next(c for c in src["cases"] if c["case_label_in_figure"] == "1")
    out["bild_7_10"] = {"sim": {n: c1[n][1] for n in JG}, "exp": {n: c1[n][0] for n in JG}}
    for tag in ("sim", "exp"):
        v = out["bild_7_10"][tag]
        out["bild_7_10"][f"{tag}_Q"] = v["CO2"] * v["H2"] / (v["CO"] * v["H2O"])
    k1 = src["kurkela_experimental"]["cases"]["1"]
    out["kurkela_table5"] = dict(k1, Q_WGS=k1["CO2"] * k1["H2"] / (k1["CO"] * k1["H2O"]))
    out["cho_projection"] = cho_projection(frozen, state)
    return out


def gates(book, checks, data, anchors, oxy) -> dict:
    g = {name: {"status": "OK"} for name in ("hashes", "reconstruction", "symmetry", "t41_anchors", "oxygen", "block_ratios")}
    g["hashes"].update(files="6/6", cross_checked=[T33, T40])
    if any(v["status"] != "OK" for v in checks.values()):
        g["hashes"]["status"] = "FAIL"
    recon = [r["recon_norm"] for key in ("A", "C") for r in book[key]["cells"] if r["recon_norm"] is not None]
    g["reconstruction"].update(limit=1e-10, max_normalized=max(recon), count=len(recon),
                               status="OK" if max(recon) <= 1e-10 else "FAIL")
    sym = max(book["A"]["symmetry_max"], book["C"]["symmetry_max"])
    g["symmetry"].update(limit=1e-12, max=sym, status="OK" if sym <= 1e-12 else "FAIL")
    g["t41_anchors"]["checks"] = anchors
    if max(v["rel"] for v in anchors.values()) > 1e-9:
        g["t41_anchors"]["status"] = "FAIL"
    g["oxygen"]["checks"] = {f"{key}:{p}": v["recon_norm"] for key in ("A", "C") for p, v in oxy[key]["bed7"].items() if isinstance(v, dict)}
    if max(g["oxygen"]["checks"].values()) > 1e-10:
        g["oxygen"]["status"] = "FAIL"
    for key in ("A", "C"):
        diff = {n: abs(v - float(data[key][4][n])) for n, v in data[key][5].items()}
        g["block_ratios"][key] = diff
        if max(diff.values()) > 1e-12:
            g["block_ratios"]["status"] = "FAIL"
    return g


def contract() -> list:
    """T41 §7 候选一的三行静态合同核对（只登记，不硬映射 ξ↔z）。"""
    return [
        {"item": "式 (5.25) 温度实参", "file": "hamel/solver/residual.py", "line": 431, "source": "T37 答卷 §1；原文未说明温度对象",
         "fact": "r2_steam_gasification_rate(..., temperature)：传入格子气温，不是 _particle_k"},
        {"item": "A_C 几何口径", "file": "hamel/kinetics/heterogeneous.py", "line": 212, "source": "ADR 0044；T41 §7",
         "fact": "_sphere_area_m2(diameter) * _particle_count(mass, rho_P, diameter)：外表面"},
        {"item": "bed 7 耗氧位置与 S. 134", "file": "hamel/solver/residual.py", "line": 268, "source": "ADR 0014 B；Hamel S. 134",
         "fact": "一次风进 feed_s[-1]/feed_b[-1]（bed 7 = 床底）；S. 134 只说氧在第二格耗尽，不硬映射 ξ↔z"}]


def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(SystemExit("TIMEOUT 300 s")))
    signal.alarm(300)
    physical = assemble_case(ROOT / "data/cases/vtt_pressurized.json", "1").physical
    n_ref, m_ref, q_ref = (float(x) for x in _references(physical))
    checks = verify()
    ledger = {"task": "T42", "identity": {"git": EXEC_COMMIT,
              "case_sha256": hashlib.sha256((ROOT / "data/cases/vtt_pressurized.json").read_bytes()).hexdigest()},
              "references": {"n_ref_mol_s": n_ref, "m_ref_dry_kg_s": m_ref, "q_ref_w": q_ref},
              "snapshots": {k: {"verification": v} for k, v in checks.items()}}
    if any(v["status"] != "OK" for v in checks.values()):
        ledger["gates"] = {"hashes": {"status": "BLOCKED_MISSING_SNAPSHOT"}}
        OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print("BLOCKED_MISSING_SNAPSHOT")
        sys.exit(2)
    data, book, anchors, oxy = {}, {}, {}, {}
    t41 = json.loads((ROOT / T41).read_text(encoding="utf-8"))
    for key in ("A", "C"):
        frozen, state, run, result = evaluate(key)
        book[key] = r8_book(frozen, state, result, key)
        oxy[key] = oxygen(frozen, state, result)
        for seg, zone, cells in (("bed_7", "bed", [7]), ("bed_6_0", "bed", range(7)),
                                 ("free_7", "freeboard", [7]), ("free_6", "freeboard", [6])):
            ref = next(w for w in t41["segments"][key]["water"] if w["segment"] == seg)["reactions_mol_s"]["R8"]
            val = -sum(r["extent_mol_s"] for r in book[key]["cells"]
                       if r["zone"] == zone and r["cell"] in cells and r["phase"] != "mix")
            anchors[f"{key}:{seg}"] = {"value": val, "t41": ref, "rel": abs(val - ref) / max(abs(ref), 1e-12)}
        blocks = _blocks(frozen, n_ref, m_ref, q_ref)
        book[key]["blocks"] = {"recomputed": block_ratios(result.values, blocks), "run_json": run["ratios"], "energy_raw_w": float(np.max(np.abs(result.values[blocks.energy])))}
        data[key] = (frozen, state, run, result, run["ratios"], book[key]["blocks"]["recomputed"])
    xi = {k: (book[k]["segments"]["bed_net"], book[k]["segments"]["whole_net"]) for k in ("A", "C")}
    ledger.update({"r8": book, "metering_shift": {k: metering(data[k][1], *xi[k]) for k in ("A", "C")},
                   "free_flip": {k: free_flip(data[k][0], data[k][1], xi[k][0]) for k in ("A", "C")},
                   "q_wgs_cross_baseline": cross_baseline(data["A"][0], data["A"][1], book),
                   "oxygen": oxy, "contract": contract()})
    ledger["reconstruction"] = {"max_normalized": max(book["A"]["recon_max_normalized"], book["C"]["recon_max_normalized"]),
                                "count": book["A"]["recon_count"] + book["C"]["recon_count"], "limit": 1e-10}
    ledger["gates"] = gates(book, checks, data, anchors, oxy)
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"reconstruction_max={ledger['reconstruction']['max_normalized']:.3e} count={ledger['reconstruction']['count']}")
    print("segments_A=" + json.dumps({k: book["A"]["segments"][k] for k in ("bed_forward", "bed_reverse", "bed_net", "free_net", "whole_net")}))
    print("gates=" + json.dumps({k: v["status"] for k, v in ledger["gates"].items()}, ensure_ascii=False))
    failed = [k for k, v in ledger["gates"].items() if v["status"] != "OK"]
    if failed:
        print("GATES_FAILED=" + ",".join(failed))
        sys.exit(1)


if __name__ == "__main__":
    main()
