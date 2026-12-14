"""T41 只读离线审计：A/C 自由空间分段焓账、bed 7→free 6 的 C−A 增量、Bild 7.8 缺陷登记与冻结态壁面参照。
每份快照只调一次 evaluate_residual(..., ledger=True)；不跑 Newton、预计算、参数扫描或耦合求解；硬超时 300 s。"""
import hashlib, json, pickle, signal, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:  # 任意 cwd 可复跑，不依赖 editable 安装
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import hamel.solver.residual as residual_mod  # noqa: E402
from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.kinetics.stoichiometry import reaction_stoichiometry  # noqa: E402
from hamel.properties import enthalpy_j_mol  # noqa: E402
from hamel.properties.data import GAS_SPECIES  # noqa: E402
from hamel.solver.driver import _blocks, _references, block_ratios  # noqa: E402
from hamel.solver.residual import _gas_enthalpy, evaluate_residual, wall_area_m2  # noqa: E402
from hamel.solver.sensitivity import redirect_ledger  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402
from tools.ledger_account import gas_residual_rows  # noqa: E402

EXEC_COMMIT = "b8cb4bc5cacf06f025ec9eef367128577c921873"  # 2026-12-14 执行提交（账本数值来源）
OUT = Path(__file__).resolve().parent / "ledger.json"
SNAPS = {"A": ROOT / ".scratch/t31", "C": ROOT / ".scratch/t40-hotstart"}
FILES = ("state.npz", "frozen.pkl", "run.json")
T33, T40 = "reports/t33-bed-to-secondary-audit/ledger.json", "reports/t40-s14-hover-cold-start/ledger.json"
I = {name: index for index, name in enumerate(GAS_SPECIES)}
WATER, AMBIENT = "H2O", 298.15
NAMES = tuple(f"R{i}" for i in range(1, 12))
MASS = ("char_up_kg_s", "ash_up_kg_s", "fuel_up_kg_s", "char_down_kg_s", "ash_down_kg_s", "fuel_down_kg_s",
        "char_redirect_kg_s", "ash_redirect_kg_s", "fuel_redirect_kg_s")
_SLOTS, _GAS, _ASH = {}, {}, {}
CELL_KEYS = ("zone", "cell", "T_K", "H_ext_W", "H_redirect_W", "H_from_below_W", "H_from_above_W", "H_up_out_W",
             "H_down_out_W", "H_out_W", "Q_W", "rebuilt_residual_W", "residual_W", "gas_ext_W", "gas_up_W",
             "gas_from_below_W", "solid_ext_W", "solid_up_W", "solid_from_below_W", "gas_net_W", "solid_net_W")
_ORIG_ASHES = residual_mod._Context.ashes

def _catch_ashes(self):  # 灰的迁移／释放与悬停漂移：只记录，不改数值路径
    _ASH.update({n: np.array(getattr(self, n), copy=True) for n in (
        "ash_release_free", "ash_release_hover", "ash_migration_free", "ash_migration_hover", "char_drift", "ash_drift")})
    return _ORIG_ASHES(self)

residual_mod._Context.ashes = _catch_ashes

def evaluate(key: str):
    """只调一次 evaluate_residual，并记录两次 energy_residual 的逐格参数。"""
    vector = np.load(SNAPS[key] / "state.npz")["x"]
    frozen, run = pickle.loads((SNAPS[key] / "frozen.pkl").read_bytes()), json.loads((SNAPS[key] / "run.json").read_text(encoding="utf-8"))
    box, original = [], residual_mod.energy_residual
    def record(*args, **kwargs):
        box.append([np.array(a, dtype=float, copy=True) if isinstance(a, np.ndarray) else a for a in args])
        return original(*args, **kwargs)
    residual_mod.energy_residual = record
    try:
        result = evaluate_residual(vector, frozen, ledger=True)
    finally:
        residual_mod.energy_residual = original
    assert len(box) == 2, "energy_residual 应只被调用两次（床区、自由空间）"
    return frozen, unpack_state(vector, frozen), run, result, box

def stream_gas(zone, frozen, state, cell, count=None, external=False) -> float:
    """本格上行的气相焓；external=True 时给外部入流的气相焓。"""
    if external:
        return (_gas_enthalpy(state.bed_gas_mol_s[0, 0] + state.bed_gas_mol_s[0, 1], float(state.bed_temperature_k[0]))
                if zone == "freeboard" and cell == count - 1 else
                _gas_enthalpy(frozen.secondary_feed_mol_s, float(frozen.secondary_temperature_k))
                if zone == "freeboard" and cell == frozen.secondary_balance_index else
                _gas_enthalpy(frozen.primary_feed_mol_s, float(frozen.primary_temperature_k))
                if zone == "bed" and cell == count - 1 else 0.0)
    flow = state.freeboard_gas_mol_s[cell] if zone == "freeboard" else state.bed_gas_mol_s[cell, 0] + state.bed_gas_mol_s[cell, 1]
    return _gas_enthalpy(flow, float((state.freeboard_temperature_k if zone == "freeboard" else state.bed_temperature_k)[cell]))

def mass_rows(zone, frozen, state, result, m_inert) -> dict:
    """逐格双向固体质量流（kg/s），与 _bed_enthalpy／_free_enthalpy 同一组输运系数、同一方向约定。"""
    count = frozen.n_bed if zone == "bed" else frozen.n_freeboard
    out = {k: np.zeros(count) for k in MASS}
    for cell in range(count):
        if zone == "bed":
            scale = frozen.m_dot_ab_kg_s[cell] / frozen.geometric_mass_kg[cell]
            out["char_up_kg_s"][cell], out["ash_up_kg_s"][cell] = float((frozen.k_auf_per_s[cell] * state.bed_char_kg[cell]).sum()), float(frozen.k_auf_per_s[cell] * m_inert[cell])
            out["char_down_kg_s"][cell], out["ash_down_kg_s"][cell] = float((scale * state.bed_char_kg[cell]).sum()), float(scale * m_inert[cell])
            up, down = frozen.fuel_up_bed_kg_s[cell], frozen.fuel_down_bed_kg_s[cell]
        else:
            a, ab = frozen.a_free_per_s[cell], frozen.b_free_per_s[cell] + frozen.c_down_per_s[cell]
            theta = [(k, float(frozen.theta_down[cell, k])) for k in range(frozen.n_class - 1)]
            char, ash = state.freeboard_char_free_kg[cell], state.freeboard_ash_free_kg[cell]
            out["char_up_kg_s"][cell] = float((a * char).sum() + _ASH["char_drift"][cell].sum())
            out["ash_up_kg_s"][cell] = float((a * ash).sum() + _ASH["ash_drift"][cell].sum())
            out["char_down_kg_s"][cell] = float((ab * char).sum()) + sum(t * (result.char_migration_free_kg_s[cell, k + 1] + result.char_migration_hover_kg_s[cell, k + 1]) for k, t in theta)
            out["ash_down_kg_s"][cell] = float((ab * ash).sum()) + sum(t * (_ASH["ash_migration_free"][cell, k + 1] + _ASH["ash_migration_hover"][cell, k + 1]) for k, t in theta)
            up, down = frozen.fuel_up_free_kg_s[cell], frozen.fuel_down_free_kg_s[cell]
        out["fuel_up_kg_s"][cell], out["fuel_down_kg_s"][cell] = float(up.sum()), float(down.sum())
    return out

def redirect_by_cell(frozen, state, result, count: int):
    """改送账按源格（undo）汇总：焓与三份质量分开返回，不与普通输运重复计数。"""
    items = redirect_ledger(frozen, state, result.char_migration_free_kg_s, result.char_migration_hover_kg_s,
                            _ASH["ash_migration_free"], _ASH["ash_migration_hover"], _ASH["ash_release_free"], _ASH["ash_release_hover"])
    heat = np.zeros(count)
    parts = {k: np.zeros(count) for k in ("char", "ash", "fuel")}
    for item in items:
        zone, index = item["undo"]
        if zone == "free":
            heat[index] += float(item["enthalpy"])
            for key in parts:
                parts[key][index] += item[key]
    return heat, parts["char"], parts["ash"], parts["fuel"]

def cell_rows(zone, frozen, state, args, count, gaps, red, mass) -> list:
    """逐格式 (2.7) 边界；物流焓拆气相／固相，上下行两股流分列。下行流与上方来流全为固相。"""
    external, _recycle, up, down, leaving, wall, _exchanger = (np.asarray(a, dtype=float) for a in args)
    temperature = state.freeboard_temperature_k if zone == "freeboard" else state.bed_temperature_k
    height = frozen.freeboard_height_m if zone == "freeboard" else frozen.bed_height_m
    below, above = np.append(up[1:], 0.0), np.append(0.0, down[:-1])
    g_up = np.array([stream_gas(zone, frozen, state, i) for i in range(count)])
    g_below = np.append(g_up[1:], 0.0)
    g_ext = np.array([stream_gas(zone, frozen, state, i, count, True) for i in range(count)])
    withdrawn = np.asarray(red if zone == "freeboard" else np.zeros(count))  # C 闭合：源格扣出的改送焓
    ext = external + withdrawn
    rebuilt = external + below + above - up - down - leaving - wall
    q_formula = frozen.k_w_w_m2_k * np.array([wall_area_m2(zone, i, count, height, frozen.bed_diameter_m, frozen.freeboard_diameter_m)
                                             for i in range(count)]) * (np.asarray(temperature) - AMBIENT)
    for i in range(count):
        gaps.append(_norm(rebuilt[i] - _SLOTS[(zone, i)], ext[i], below[i], above[i], up[i], down[i], leaving[i], wall[i]))
        gaps.append(_norm(q_formula[i] - wall[i], q_formula[i], wall[i]))
    gas_net, solid_net = g_up - g_below - g_ext, (up - g_up) + down + leaving - (below - g_below) - above - (ext - g_ext)
    rows = []
    for i in range(count):
        row = dict(zip(CELL_KEYS, (zone, i, float(temperature[i]), ext[i], -withdrawn[i], below[i], above[i], up[i], down[i],
                                   leaving[i], wall[i], rebuilt[i], _SLOTS[(zone, i)], g_ext[i], g_up[i], g_below[i],
                                   ext[i] - g_ext[i], up[i] - g_up[i], below[i] - g_below[i], gas_net[i], solid_net[i])))
        rows.append(row | {k: float(mass[k][i]) for k in MASS})
    return rows

def bind_slots(result) -> None:
    for slot, value in zip(result.slots, result.values):
        if slot.kind == "temperature":
            _SLOTS[(slot.zone, slot.balance_index)] = float(value)
        elif slot.kind == "gas_outflow" and slot.species == WATER:
            _GAS[(slot.zone, slot.balance_index, "free" if slot.zone == "freeboard" else slot.phase)] = float(value)

def water_gaps(frozen, state, result, gaps: list) -> None:
    """逐格水收支重建差：床区按相（含相间交换），自由空间按格；分母仍取该行各项绝对值之和、下限 1。"""
    for row in gas_residual_rows(frozen, state, result, result.ledger):
        key = (row["zone"], row["cell"], row["phase"] if row["zone"] == "bed" else "free")
        terms = [float(part[I[WATER]]) for part in (row["inflow"], row["reaction"], row["outflow"])]
        if row["zone"] == "bed":
            terms.append(float(row["exchange"][I[WATER]]))
        gaps.append(_norm(float(row["residual"][I[WATER]]) - _GAS[key], *terms))

def reaction_heat(result) -> dict:
    """298.15 K 解释性反应焓，W。只作机制解释，不进入式 (2.7) 闭合。"""
    out = {}
    for record in result.ledger:
        if record["zone"] != "freeboard" or record["cell"] > 6:
            continue
        stoich = reaction_stoichiometry(record["reaction"], phi_c=record["phi"], tar=record["tar"])
        pair = next(((n, nu) for n, nu in stoich.items() if nu and n in record["q"]), None)
        if pair is None:
            continue
        extent = float(record["q"][pair[0]]) / pair[1]  # ν_i × extent = q → 反解进度
        key = (record["cell"], record["reaction"], record["phase"] if record["reaction"] == "R2" else "*")
        out[key] = out.get(key, 0.0) + sum(nu * enthalpy_j_mol("C_gr" if n == "C" else n, AMBIENT) * extent for n, nu in stoich.items())
    return {f"{c}|{r}|{p}": v for (c, r, p), v in sorted(out.items())}

def flow_of(state, zone: str, cell: int):
    return state.freeboard_gas_mol_s[cell] if zone == "freeboard" else state.bed_gas_mol_s[cell].sum(axis=0)

def water_out(state, zone: str, cell: int) -> float:
    return float(flow_of(state, zone, cell)[I[WATER]])

def segments(frozen, state, result, zone: str, groups: dict) -> list:
    """四区段的进水、出水、净源项、冻结热解水与逐反应带符号水源项（mol/s）。"""
    pyro = frozen.pyro_freeboard_mol_s if zone == "freeboard" else frozen.pyro_bed_mol_s
    rows = []
    for name, cells in groups.items():
        if zone == "bed":
            inflow = float(frozen.primary_feed_mol_s[I[WATER]]) if 7 in cells else water_out(state, "bed", 7)
        else:
            inflow = water_out(state, "bed", 0) if 7 in cells else water_out(state, "freeboard", 7) + float(frozen.secondary_feed_mol_s[I[WATER]])
        outflow = water_out(state, zone, cells[0])
        reaction = {r: 0.0 for r in NAMES}
        for record in result.ledger:
            if record["zone"] == zone and record["cell"] in cells:
                reaction[record["reaction"]] += float(record["q"].get(WATER, 0.0))
        pyro_sum, net = float(sum(pyro[c][I[WATER]] for c in cells)), outflow - inflow
        rows.append({"segment": name, "in_mol_s": inflow, "out_mol_s": outflow, "net_source_mol_s": net, "reaction_net_mol_s": sum(reaction.values()),
                     "pyro_water_mol_s": pyro_sum, "reactions_mol_s": reaction, "closure_mol_s": net - sum(reaction.values()) - pyro_sum})
    return rows

def interface(state, zone: str, cell: int) -> dict:
    flow = flow_of(state, zone, cell)
    return {"where": f"{zone}_{cell}_out", "F_tot_mol_s": float(flow.sum()), "y_H2O": float(flow[I[WATER]] / flow.sum())}

def _norm(diff, *terms) -> float:
    return abs(float(diff)) / max(sum(abs(float(np.sum(np.abs(term)))) for term in terms), 1.0)

def wall_power(frozen, bed_temperature, freeboard_temperature) -> dict:
    """同一冻结 k_W 下两区与合计壁面功率；另报相对 21 700 W 的差额。固定的是系数 k_W，不是热流。"""
    ratio, out = float(getattr(frozen, "wall_kw_bed_ratio", 1.0)), {"k_w_w_m2_k": float(frozen.k_w_w_m2_k)}
    for zone, count, temperature in (("bed", frozen.n_bed, bed_temperature), ("freeboard", frozen.n_freeboard, freeboard_temperature)):
        height = frozen.bed_height_m if zone == "bed" else frozen.freeboard_height_m
        areas = np.array([wall_area_m2(zone, i, count, height, frozen.bed_diameter_m, frozen.freeboard_diameter_m) for i in range(count)])
        out[f"q_w_{zone}_w"] = float(frozen.k_w_w_m2_k * (ratio if zone == "bed" else 1.0) * (areas * (temperature - AMBIENT)).sum())
    out["q_w_total_w"] = out["q_w_bed_w"] + out["q_w_freeboard_w"]
    out["delta_vs_21700_w"] = out["q_w_total_w"] - 21_700.0
    out["delta_vs_21700_pct"] = 100.0 * out["delta_vs_21700_w"] / 21_700.0
    return out

BILD = {
    "source": {"png": "refs/hamel/pages/077.png", "pdf_page_1based": 77, "printed_page": "135", "half": "right",
               "render": "PyMuPDF zoom=6（432 dpi），4938×3271 px；077.png 同页 300 dpi，比例 1.44",
               "calibration": "fig_7_8.json：x=3276↔0.0、3484↔0.10、3692↔0.20、3899↔0.30 mol/mol；x=4061↔800 K、4687↔1400 K；y=1598↔ξ=1.0、y=2731↔ξ=0.0", "evidence_grade": "本次读图所得，不沿用 T33 对同页审查"},
    "temperature_plateau": {"digitized_xi": [0.44, 0.56], "digitized_T_K": 1221.8, "verdict": "误抓文本框右边框",
                            "box_borders_px": {"left": 4073.5, "right": 4500.5, "top": 2095, "bottom": 2244}, "box_xi_range": [0.429, 0.560],
                            "box_right_edge_T_K": 1221.76, "curve_visible_endpoints": {"below_xi": 0.415, "below_T_K": 1218.4, "above_xi": 0.574, "above_T_K": 1181.1}, "mask": "masked/exclude",
                            "note": "框内白色底遮住温度曲线与两条竖网格；内部读数不插值"},
    "h2_grid": {"grid_x_px": 3484, "grid_value": 0.100, "digitized_xi_ranges": [[0.40, 0.52], [0.76, 0.88]], "digitized_H2": 0.1020,
                "verdict": "low_confidence：0.1020 落在 0.10 网格线右缘（x≈3488，线宽 4–5 px），与曲线不可分", "top_region_separate_trace_H2": 0.1077,
                "top_region_separate_trace_xi": 0.84, "mask": "low_confidence"},
    "crossings": {"xi_0_30_0_32": "low_confidence：H2/CO/H2O 在二次风前的 ξ=0.30–0.32 段合并成宽 26–68 px 墨迹团，无法逐线跟踪",
                  "xi_0_88_0_90": "low_confidence：H2 与 H2O 靠近（本次读图 0.108/0.120），digitized 0.1109/0.1051 与墨迹不符",
                  "co2_xi_0_86": "low_confidence：digitized 0.0992 落在 0.10 网格线上，可见曲线 0.0906", "mask": "low_confidence"},  # noqa: E501
    "top_tail": {"xi_range": [0.86, 1.00], "T_K": 1143.6, "x_px": 4418, "verdict": "该段温度曲线近似竖直（T≈1143 K）；digitized 只到 ξ=0.92",
                 "attribution": "无法判定属于上部自由空间还是连接管／旋风：ξ_R-V、ξ_V-Z 与 3.5 m 分段高度原文均未给出"},
    "unchanged_acceptance": {"H2O": 0.122, "tolerance": 0.015, "est_error": 0.013, "note": "Bild 7.10 工况 1 的 0.122 仍为唯一验收目标；容差与读图误差分列"}}

def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(SystemExit("TIMEOUT 300 s")))
    signal.alarm(300)
    physical = assemble_case(ROOT / "data/cases/vtt_pressurized.json", "1").physical
    n_ref, m_ref, q_ref = (float(x) for x in _references(physical))
    load = lambda rel: json.loads((ROOT / rel).read_text(encoding="utf-8"))
    a, c = load(T33)["identity"]["files"], load(T40)["identity"]["snapshots"]["HOT"]["files"]
    want = {"A": {f: a[f]["actual"] if isinstance(a[f], dict) else a[f] for f in FILES}, "C": {f: c[f]["expected"] for f in FILES}}
    checks = {}
    for key, expected in want.items():  # 加载前统一区分缺失与失配：任一不满足即退出 2
        got = {f: hashlib.sha256((SNAPS[key] / f).read_bytes()).hexdigest() if (SNAPS[key] / f).exists() else "MISSING" for f in FILES}
        bad = [f for f in FILES if got[f] != expected[f]]
        checks[key] = {"dir": str(SNAPS[key].relative_to(ROOT)), "files": got, "expected": expected, "status": "MISSING" if bad else "OK", "mismatch": bad}
    ledger = {"task": "T41", "identity": {"git": EXEC_COMMIT,  # 数值出自该提交；不用 rev-parse HEAD，避免仅改文字后重生成就漂移（同 T40）
                                          "case_sha256": hashlib.sha256((ROOT / "data/cases/vtt_pressurized.json").read_bytes()).hexdigest()},
              "references": {"n_ref_mol_s": n_ref, "m_ref_dry_kg_s": m_ref, "q_ref_w": q_ref},
              "snapshots": {k: {"verification": v} for k, v in checks.items()}, "freeboard": {}, "segments": {},
              "C_minus_A": {}, "wall_reference": {}, "bild_7_8_quality": BILD, "gates": {"hashes": {"status": "OK", "files": "6/6", "cross_checked": [T33, T40]}}}
    if any(v["status"] != "OK" for v in checks.values()):
        ledger["gates"]["hashes"]["status"] = "BLOCKED_MISSING_SNAPSHOT"
        print("BLOCKED_MISSING_SNAPSHOT")
        OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        sys.exit(2)
    gaps, data = [], {}
    for key in ("A", "C"):
        frozen, state, run, result, box = evaluate(key)
        data[key] = (frozen, state, run, result)
        bind_slots(result)
        water_gaps(frozen, state, result, gaps)
        red, red_c, red_a, red_f = redirect_by_cell(frozen, state, result, frozen.n_freeboard)
        free_mass = mass_rows("freeboard", frozen, state, result, result.m_inert_bed_kg)
        free_mass["char_redirect_kg_s"], free_mass["ash_redirect_kg_s"], free_mass["fuel_redirect_kg_s"] = red_c, red_a, red_f
        free = cell_rows("freeboard", frozen, state, box[1], frozen.n_freeboard, gaps, red, free_mass)
        bed = cell_rows("bed", frozen, state, box[0], frozen.n_bed, gaps, [0.0] * frozen.n_bed,
                        mass_rows("bed", frozen, state, result, result.m_inert_bed_kg))
        ledger["freeboard"][key] = {
            "cells": [row for row in reversed(free) if row["cell"] <= 6], "cone": free[7],
            "aggregate_free_5_0": _aggregate(free[:6]), "reaction_heat_298": reaction_heat(result),
            "wall": {k: v for k, v in wall_power(frozen, state.bed_temperature_k, state.freeboard_temperature_k).items() if not k.startswith("delta_")},
            "redirect_enthalpy_w": float(result.redirect_enthalpy_w),
            "ratios_recomputed": block_ratios(result.values, _blocks(frozen, n_ref, m_ref, q_ref)), "run_ratios": run["ratios"]}
        ledger["segments"][key] = {
            "water": segments(frozen, state, result, "bed", {"bed_7": [7], "bed_6_0": list(range(7))})
                     + segments(frozen, state, result, "freeboard", {"free_7": [7], "free_6": [6]}),
            "interfaces": [interface(state, z, i) for z, i in (("bed", 7), ("bed", 0), ("freeboard", 7), ("freeboard", 6), ("freeboard", 0))],
            "energy": {"bed_7": _aggregate([bed[7]]), "bed_6_0": _aggregate(bed[:7]),
                       "free_7": _aggregate([free[7]]), "free_6": _aggregate([free[6]])},
            "T_K": {"bed_7": float(state.bed_temperature_k[7]), "bed_2": float(state.bed_temperature_k[2]),
                    "bed_0": float(state.bed_temperature_k[0]), "free_7": float(state.freeboard_temperature_k[7]),
                    "free_6": float(state.freeboard_temperature_k[6])}}
    ledger["wall_reference"] = wall_power(data["A"][0], data["C"][1].bed_temperature_k, data["C"][1].freeboard_temperature_k)
    ledger["C_minus_A"] = {"water": _delta(ledger["segments"], "water"), "energy": _delta(ledger["segments"], "energy"),
                           "T_K": {k: ledger["segments"]["C"]["T_K"][k] - ledger["segments"]["A"]["T_K"][k] for k in ledger["segments"]["A"]["T_K"]}}
    ledger["reconstruction"] = {"max_normalized": max(gaps), "limit": 1e-10, "count": len(gaps)}
    ledger["gates"] = _gates(ledger, gaps, data)
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"reconstruction_max={max(gaps):.3e} limit=1e-10 count={len(gaps)}")
    print("gates=" + json.dumps({k: v["status"] for k, v in ledger["gates"].items()}, ensure_ascii=False))
    print("wall_reference=" + json.dumps(ledger["wall_reference"], ensure_ascii=False))
    failed = [k for k, v in ledger["gates"].items() if v["status"] != "OK"]
    if failed:  # 门失败时保留账本，但不让交付命令的 rc=0 掩盖失败
        print("GATES_FAILED=" + ",".join(failed))
        sys.exit(1)

def _aggregate(rows) -> dict:
    keys = ("Q_W", "gas_net_W", "solid_net_W", "H_redirect_W", "H_ext_W", "H_up_out_W", "residual_W") + MASS
    return {key: float(sum(row[key] for row in rows)) for key in keys} | {"cells": [row["cell"] for row in rows]}

def _delta(book, kind: str):
    if kind == "energy":
        return {name: {k: book["C"]["energy"][name][k] - book["A"]["energy"][name][k] for k in ("Q_W", "gas_net_W", "solid_net_W")}
                for name in book["A"]["energy"]}
    keys = ("in_mol_s", "out_mol_s", "net_source_mol_s", "reaction_net_mol_s", "pyro_water_mol_s")
    return [{"segment": a["segment"], **{k: c[k] - a[k] for k in keys},
             "reactions_mol_s": {r: c["reactions_mol_s"][r] - a["reactions_mol_s"][r] for r in NAMES}} for a, c in zip(book["A"]["water"], book["C"]["water"])]

def _gates(ledger, gaps, data) -> dict:
    t33, t40 = (json.loads((ROOT / rel).read_text(encoding="utf-8")) for rel in (T33, T40))
    gates = {name: {"status": "OK"} for name in ("hashes", "reconstruction", "block_ratios", "a_anchors", "redirect_enthalpy", "wall_total")}
    gates["hashes"].update(files="6/6", cross_checked=[T33, T40])
    gates["reconstruction"].update(limit=1e-10, max_normalized=max(gaps), count=len(gaps), status="OK" if max(gaps) <= 1e-10 else "FAIL")
    for key in ("A", "C"):
        exp = ledger["freeboard"][key]["ratios_recomputed"]
        diff = {name: abs(exp[name] - float(ledger["freeboard"][key]["run_ratios"][name])) for name in exp}
        ledger["freeboard"][key]["ratios_abs_diff"] = diff
        if max(diff.values()) > 1e-9:
            gates["block_ratios"]["status"] = "FAIL"
        wall, run_wall = ledger["freeboard"][key]["wall"], float(data[key][2]["balance"]["heat_w"])
        gates["wall_total"][key] = {"sum_w": wall["q_w_total_w"], "run_json_w": run_wall, "rel_vs_21700": abs(wall["q_w_total_w"] - 21_700.0) / 21_700.0,
                                    "rel_vs_run_json": abs(wall["q_w_total_w"] - run_wall) / max(abs(run_wall), 1e-12)}
        if gates["wall_total"][key]["rel_vs_21700"] > 1e-4:
            gates["wall_total"]["status"] = "FAIL"
    free = {row["cell"]: row for row in t33["energy"] if row.get("zone") == "freeboard"}
    a, w = ledger["freeboard"]["A"], ledger["segments"]["A"]["water"]
    keys = ("bed7_out_mol_s", "bed0_out_mol_s", "free7_out_mol_s", "free6_out_mol_s")
    pairs = [(k, w[i]["out_mol_s"], t33["water"][k]) for i, k in enumerate(keys)]
    pairs += [("free6_Q_W", a["cells"][0]["Q_W"], free[6]["Q_W"]), ("free6_gas_net_W", a["cells"][0]["gas_net_W"], free[6]["gas_net_W"]),
              ("free6_solid_net_W", a["cells"][0]["solid_net_W"], free[6]["solid_net_W"]), ("free7_Q_W", a["cone"]["Q_W"], free[7]["Q_W"])]
    gates["a_anchors"]["checks"] = {name: {"value": value, "t33": ref, "rel": abs(value - ref) / max(abs(ref), 1e-12)} for name, value, ref in pairs}
    if max(item["rel"] for item in gates["a_anchors"]["checks"].values()) > 1e-9:
        gates["a_anchors"]["status"] = "FAIL"
    registered = float(t40["carbon"]["HOT"]["total"]["redirect_enthalpy_w"])
    redirect = ledger["freeboard"]["C"]["redirect_enthalpy_w"]
    gates["redirect_enthalpy"].update(value=redirect, t40=registered, rel=abs(redirect - registered) / max(abs(registered), 1e-12))
    if gates["redirect_enthalpy"]["rel"] > 1e-6:
        gates["redirect_enthalpy"]["status"] = "FAIL"
    return gates

if __name__ == "__main__":
    main()
