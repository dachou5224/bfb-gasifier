"""T42b 只读对账：输入输出哈希、逐阶段一次 evaluate_residual(ledger=True)、R8 缩放与 R9 未缩放重建差、
七项验收指标、全 16 格温度与 ADR 0059 路径峰值、逐格逐相 Q_WGS、全反应水源／氧源增量与碳消耗分段。
任意 cwd 可跑，进程内硬超时 300 s，不启动求解器。退出码：0 全通过；1 数值门失败；2 输入／工件缺失。
"""

import hashlib
import json
import pickle
import signal
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:  # 任意 cwd 可复跑，不依赖 editable 安装
    sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from hamel.cases.assemble import assemble_case  # noqa: E402
from hamel.kinetics import r8_equilibrium_constant, r8_water_gas_shift_rate, r9_methane_reforming_rate  # noqa: E402
from hamel.properties import chemical_potential_j_mol, enthalpy_j_mol, gas_constant_j_mol_k  # noqa: E402
from hamel.properties.data import GAS_SPECIES  # noqa: E402
from hamel.solver.driver import _blocks, _references, block_ratios  # noqa: E402
from hamel.solver.residual import evaluate_residual  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402

OUT = Path(__file__).resolve().parent / "ledger.json"
CASE = ROOT / "data" / "cases" / "vtt_pressurized.json"
BASE = ROOT / ".scratch" / "t35" / "1x"
T31 = ROOT / ".scratch" / "t31" / "run.json"
STAGES = ROOT / ".scratch" / "t42b"
FIG = ROOT / "data" / "digitized" / "fig_7_10.json"
FILES = ("state.npz", "frozen.pkl", "release.pkl")
# ADR 0063 第 3 项登记的基线身份（含 `.scratch/t35/1x/run.json` 的参考哈希）。
EXPECT = {"state.npz": "09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b",
          "frozen.pkl": "96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6",
          "release.pkl": "86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c",
          "run.json": "2ec5275754f3e9f7f510e6f3ae927f4b73fe8ce32ba2e7449c6296e4a75a0e11"}
T31_SHA = "00f3546a486253aceb2bd2c6673f8316f39231c17f334b36cc650094c17e5656"
CASE_SHA = "0cf281c96dcc9c1a1ed886c1ffbe34fc0949eeee09ed3fbcecad64492d5ce852"
I = {name: index for index, name in enumerate(GAS_SPECIES)}
JG, AMBIENT = ("CO", "H2O", "H2", "CO2"), 298.15
# CHARTER §2.2：绝对容差与相对容差取较宽者；读数误差 est_error 只决定「边界待定」。
TOL = {"T_FRB_K": (20.0, 0.0), "X_C": (3.0, 0.0), "CO": (0.015, 0.1), "CO2": (0.015, 0.1),
       "H2": (0.015, 0.1), "H2O": (0.015, 0.1), "CH4": (0.005, 0.2)}
LIMITS = {"residual_gas": 1e-6, "residual_solid": 1e-6, "residual_energy": 1e-6, "element_C": 1e-3,
          "element_H": 1e-3, "element_O": 1e-3, "energy_balance": 5e-3, "wall_heat_relative": 1e-4,
          "bottom_relative": 1e-6, "ash_relative": 1e-4}
# T41 报告 §5.6 的地标并列（Hamel 读数见 Bild 7.8；自由空间峰取该段上端 1226.1 K，与 T41 同口径）。
LANDMARKS = (("bed 7", "bed", 7, 1221.3), ("bed 2", "bed", 2, 1205.5), ("bed 0", "bed", 0, 1214.6),
             ("free 6", "freeboard", 6, 1226.1), ("free 4", "freeboard", 4, 1170.9), ("free 0", "freeboard", 0, 1143.1))

def _norm(diff, *terms) -> float:
    return abs(float(diff)) / max(sum(abs(float(t)) for t in terms), 1.0)

def _mu(temperature):
    return [chemical_potential_j_mol(name, temperature) for name in JG]

def _sha(path):
    path = Path(path)
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None

def _read_json(path):
    """读取 JSON；缺失、不可解析都返回 (None, 原因)，不抛异常。"""
    if not path.is_file():
        return None, "缺失"
    try:
        return json.loads(path.read_text(encoding="utf-8")), ""
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return None, f"不可解析：{type(exc).__name__}: {exc}"

def delta_h(temperature) -> float:
    """式 (5.42) 计量 CO + H2O → H2 + CO2 的反应焓，J/mol CO，负为放热。只作解释，不重复加进式 (2.7)。"""
    h = {name: enthalpy_j_mol(name, temperature) for name in JG}
    return -h["CO"] - h["H2O"] + h["H2"] + h["CO2"]

def stage_check(row: dict) -> dict:
    """一个阶段的完整性：先核对存在与字节哈希，再解析 summary；任一缺失、损坏或失配都记入 issues。"""
    stage = row.get("stage")
    folder = ROOT / row.get("artifact_dir", "")
    source = ROOT / row.get("source", "")
    precheck = STAGES / f"precheck_{stage}.json"
    summary_file = folder / "summary.json"
    issues = []
    inputs = {name: _sha(source / name) for name in FILES}
    recorded_in, expected_in = row.get("input_hashes") or {}, row.get("expected_hashes") or {}
    if inputs != recorded_in or any(value is None for value in inputs.values()):
        issues.append("输入哈希与登记不符或缺失")
    if expected_in and inputs != expected_in:
        issues.append("输入哈希与预期不符")
    required = FILES + ("run.json",) if row.get("status") == "CONVERGED" else ()
    outputs = {name: _sha(folder / name) for name in FILES + ("run.json",)}
    if outputs != (row.get("output_hashes") or {}):
        issues.append("输出工件哈希与登记不符")
    if any(outputs[name] is None for name in required):
        issues.append("已收敛阶段缺少必备工件")
    pre_sha = _sha(precheck)
    if pre_sha is None or pre_sha != row.get("precheck_sha256"):
        issues.append("预检记录缺失或哈希不符")
    summary_sha = _sha(summary_file)
    if summary_sha is None or summary_sha != row.get("summary_sha256"):
        issues.append("summary.json 缺失或哈希不符")
    else:
        summary, error = _read_json(summary_file)
        if error:
            issues.append(f"summary.json {error}")
        elif summary != {key: value for key, value in row.items() if key != "summary_sha256"}:
            issues.append("summary.json 内容与路径登记不符")
    return {"source": row.get("source"), "artifact_dir": row.get("artifact_dir"), "status": row.get("status"),
            "inputs": inputs, "outputs": outputs, "precheck_sha256": pre_sha,
            "summary_sha256": summary_sha, "required_when_converged": list(required),
            "issues": issues, "ok": not issues}

def verify() -> dict:
    """基线、T31、paths.json 与每个阶段的完整性；任何缺失、损坏或失配都判 BLOCKED_MISSING_SNAPSHOT。"""
    base = {}
    for name, value in EXPECT.items():
        actual = _sha(BASE / name)
        base[name] = {"actual": actual, "expected": value, "ok": actual == value}
    t31_actual, case_actual = _sha(T31), _sha(CASE)
    checks = {"base": base,
              "t31_run_json": {"actual": t31_actual, "expected": T31_SHA, "ok": t31_actual == T31_SHA},
              "case": {"actual": case_actual, "expected": CASE_SHA, "ok": case_actual == CASE_SHA},
              "stages": {}}
    paths, error = _read_json(STAGES / "paths.json")
    if error or not isinstance(paths, dict) or not isinstance(paths.get("stages"), list):
        checks.update(ok=False, paths=error or "paths.json 结构不合法")
        return checks
    for row in paths["stages"]:
        if not isinstance(row, dict) or not all(row.get(key) for key in ("stage", "artifact_dir", "source")):
            checks.update(ok=False, paths="paths.json 的阶段登记不完整")
            return checks
        checks["stages"][row["stage"]] = stage_check(row)
    checks["ok"] = (all(item["ok"] for item in base.values()) and checks["t31_run_json"]["ok"]
                    and checks["case"]["ok"] and all(item["ok"] for item in checks["stages"].values()))
    return checks

def load(folder: Path):
    frozen = pickle.loads((folder / "frozen.pkl").read_bytes())
    values = np.load(folder / "state.npz")["x"]
    run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    return frozen, values, run

def r8_row(zone, cell, phase, flow, ash, temperature, pressure, ledger_q, scale):
    """一格一相的 R8 账：Q_WGS、Q/K、Da、双口径反应热，以及缩放重建差（归一化）。

    ``ledger_q`` 为 None 时是只作显示的 mix 行，不参与重建门（同 T42 的记法）。
    """
    total, mus = float(flow.sum()), _mu(temperature)
    y = {name: float(flow[I[name]]) / total for name in JG} if total > 0.0 else {name: 0.0 for name in JG}
    equilibrium = r8_equilibrium_constant(*mus, temperature, gas_constant_j_mol_k())
    rebuilt = scale * r8_water_gas_shift_rate(y["CO"], y["H2O"], y["H2"], y["CO2"], *mus, temperature, pressure,
                                              gas_constant_j_mol_k(), ash).extent_mol_s
    q = y["CO2"] * y["H2"] / (y["CO"] * y["H2O"]) if min(y["CO"], y["H2O"]) > 0.0 else None
    return {"zone": zone, "cell": cell, "phase": phase, "T_K": temperature, "F_mol_s": total, "m_ash_kg": ash,
            **{f"y_{name}": y[name] for name in JG}, "K_eq": equilibrium, "Q_WGS": q,
            "Q_over_K": None if q is None else q / equilibrium,
            "direction": None if q is None else ("正" if q / equilibrium < 1.0 else "逆"),
            "extent_mol_s": rebuilt, "q_ledger_CO2": ledger_q, "scale": scale,
            "recon_norm": None if ledger_q is None else _norm(rebuilt - ledger_q, rebuilt, ledger_q),
            "dH_T_J_mol": delta_h(temperature), "dH_298_J_mol": delta_h(AMBIENT),
            "heat_T_W": rebuilt * delta_h(temperature), "heat_298_W": rebuilt * delta_h(AMBIENT)}

def r8_book(frozen, state, result) -> dict:
    """全 16 格逐相 R8 账、区段汇总与 R9 未缩放重建差。"""
    scale = float(getattr(frozen, "r8_rate_scale", 1.0))
    by = {(rec["zone"], rec["cell"], rec["phase"]): float(rec["q"]["CO2"])
          for rec in result.ledger if rec["reaction"] == "R8"}
    r9 = {(rec["zone"], rec["cell"], rec["phase"]): float(rec["q"]["CO"])
          for rec in result.ledger if rec["reaction"] == "R9"}
    rk = gas_constant_j_mol_k()
    rows, r9_gap = [], []
    for zone in ("bed", "freeboard"):
        count = frozen.n_bed if zone == "bed" else frozen.n_freeboard
        for cell in range(count):
            temperature = float(state.bed_temperature_k[cell] if zone == "bed" else state.freeboard_temperature_k[cell])
            pressure = float(frozen.bed_pressure_pa[cell] if zone == "bed" else frozen.freeboard_pressure_pa[cell])
            phases = ("suspension", "bubble") if zone == "bed" else ("free",)
            for phase in phases:
                if zone == "bed":
                    flow = state.bed_gas_mol_s[cell, 0 if phase == "suspension" else 1]
                    ash = float(result.m_inert_bed_kg[cell]) if phase == "suspension" else 0.0
                else:
                    flow = state.freeboard_gas_mol_s[cell]
                    ash = float(state.freeboard_ash_free_kg[cell].sum() + state.freeboard_ash_hover_kg[cell].sum())
                rows.append(r8_row(zone, cell, phase, flow, ash, temperature, pressure,
                                   by.get((zone, cell, phase), 0.0), scale))
                methane = float(flow[I["CH4"]]) / float(flow.sum()) * pressure  # 摩尔分数 × 压力，同 residual
                rebuilt = r9_methane_reforming_rate(methane, temperature, rk, ash).extent_mol_s
                r9_gap.append(_norm(rebuilt - r9.get((zone, cell, phase), 0.0), rebuilt, r9.get((zone, cell, phase), 0.0)))
                if zone == "bed" and cell in (7, 0) and phase == "bubble":
                    # 混合流只作显示：气量为两相之和、进度与反应热为两相之和，不参与重建门（同 T42）。
                    mixed = r8_row("bed", cell, "mix", state.bed_gas_mol_s[cell].sum(axis=0),
                                   float(result.m_inert_bed_kg[cell]), temperature, pressure, None, scale)
                    mixed["extent_mol_s"] = rows[-2]["extent_mol_s"] + rows[-1]["extent_mol_s"]
                    mixed["heat_T_W"] = rows[-2]["heat_T_W"] + rows[-1]["heat_T_W"]
                    mixed["heat_298_W"] = rows[-2]["heat_298_W"] + rows[-1]["heat_298_W"]
                    rows.append(mixed)
    extent = {(row["zone"], row["cell"], row["phase"]): row["extent_mol_s"] for row in rows if row["phase"] != "mix"}
    free = [extent[("freeboard", cell, "free")] for cell in range(frozen.n_freeboard)]
    bed = [extent[("bed", cell, phase)] for cell in range(frozen.n_bed) for phase in ("suspension", "bubble")]
    segments = {"bed_forward": sum(value for value in bed if value > 0.0),
                "bed_reverse": sum(value for value in bed if value < 0.0),
                "bed7": extent[("bed", 7, "suspension")], "free7": free[7], "free6": free[6], "free5": free[5],
                "free7_5_sum": free[7] + free[6] + free[5], "free5_0": sum(free[:6]),
                "free_net": sum(free), "free7_6": free[7] + free[6]}
    segments["bed_net"] = segments["bed_forward"] + segments["bed_reverse"]
    segments["whole_net"] = segments["bed_net"] + segments["free_net"]
    heat = {}
    for name, cells in (("bed7", [7]), ("bed_net", range(8)), ("free7_6", [7, 6]), ("free_net", range(8))):
        pick = [row for row in rows if row["zone"] == ("bed" if name.startswith("bed") else "freeboard")
                and row["cell"] in cells and row["phase"] != "mix"]
        heat[name] = {"heat_T_W": sum(row["heat_T_W"] for row in pick),
                      "heat_298_W": sum(row["heat_298_W"] for row in pick),
                      "extent_mol_s": sum(row["extent_mol_s"] for row in pick)}
    sites = {f"{row['zone']} {row['cell']} {row['phase']}": row["Q_WGS"] for row in rows
             if (row["zone"], row["cell"]) in {("bed", 7), ("bed", 0), ("freeboard", 0)}}
    return {"cells": rows, "segments": segments, "heat": heat, "sites": sites,
            "r8_recon_max": max(row["recon_norm"] for row in rows if row["recon_norm"] is not None),
            "r8_recon_count": sum(row["recon_norm"] is not None for row in rows),
            "r9_recon_max": max(r9_gap), "r9_recon_count": len(r9_gap), "scale": scale}

def species_book(result) -> dict:
    """全反应的水源与氧源（mol/s，带符号 q），按区与相分列；单列 bed 7 逐相氧与碳消耗分段。"""
    water, oxygen, bed7, char = {}, {}, {}, {}
    for rec in result.ledger:
        reaction, zone, phase = rec["reaction"], rec["zone"], rec["phase"]
        for tag, species, store in (("water", "H2O", water), ("oxygen", "O2", oxygen)):
            value = float(rec["q"].get(species, 0.0))
            key = f"{reaction}@{zone}/{phase}"
            store[key] = store.get(key, 0.0) + value
            if tag == "oxygen" and zone == "bed" and rec["cell"] == 7:
                bed7[f"{reaction}@{phase}"] = bed7.get(f"{reaction}@{phase}", 0.0) + value
    for key, value in (("bed", result.char_consumption_bed_kg_s),
                       ("free", result.char_consumption_free_kg_s),
                       ("hover", result.char_consumption_hover_kg_s)):
        char[key] = float(np.sum(value)) if value is not None else 0.0
    return {"water_mol_s": water, "oxygen_mol_s": oxygen, "bed7_oxygen_mol_s": bed7, "char_kg_s": char}

def closure_book(frozen, state, result) -> dict:
    """出口流量闭合：出口流量 = 热解源 + 外部进料 + 全部反应净源（余差为残差量级），并给总出口流量与摩尔分数。"""
    out = state.freeboard_gas_mol_s[0]
    total = float(out.sum())
    rows = {}
    for sp in ("CO", "H2O", "H2", "CO2", "CH4"):
        rx = sum(float(rec["q"].get(sp, 0.0)) for rec in result.ledger)
        py_bed = float(frozen.pyro_bed_mol_s[:, I[sp]].sum())
        py_free = float(frozen.pyro_freeboard_mol_s[:, I[sp]].sum())
        feed = float(frozen.primary_feed_mol_s[I[sp]] + frozen.secondary_feed_mol_s[I[sp]])
        flow = float(out[I[sp]])
        rows[sp] = {"reaction_net_mol_s": rx, "pyrolysis_bed_mol_s": py_bed,
                    "pyrolysis_free_mol_s": py_free, "pyrolysis_mol_s": py_bed + py_free,
                    "external_feed_mol_s": feed, "outlet_flow_mol_s": flow, "outlet_y": flow / total,
                    "closure_residual_mol_s": flow - (rx + py_bed + py_free + feed)}
    return {"species": rows, "outlet_total_mol_s": total}

def temperatures(state, run) -> dict:
    """全 16 格温度、ADR 0059 路径峰值与 T41 §5.6 的地标并列。"""
    bed = [float(value) for value in state.bed_temperature_k]
    free = [float(value) for value in state.freeboard_temperature_k]
    peak = (run.get("diagnostics") or {}).get("bed_temperature_peak") or {}
    cells = {f"bed {index}": value for index, value in enumerate(bed)}
    cells.update({f"free {index}": value for index, value in enumerate(free)})
    marks = {}
    for name, zone, index, hamel in LANDMARKS:
        value = bed[index] if zone == "bed" else free[index]
        marks[name] = {"hamel_k": hamel, "value_k": value, "gap_k": value - hamel}
    return {"cells_k": cells, "peak": peak, "landmarks": marks}

def acceptance(measures) -> dict:
    """CHARTER §2.2 的七项对照：容差内为通过，距合格区间端点小于 est_error 为边界待定。"""
    source = json.loads(FIG.read_text(encoding="utf-8"))
    case = next(item for item in source["cases"] if item["case_label_in_figure"] == "1")
    rows = {}
    for name, (absolute, relative) in TOL.items():
        target, error = float(case[name][1]), float(source["est_error"][name])
        tolerance = max(absolute, relative * abs(target))
        value = float(measures[name])
        gap = abs(abs(value - target) - tolerance)
        verdict = "通过" if abs(value - target) <= tolerance else "不通过"
        if gap < error:
            verdict = "边界待定"
        rows[name] = {"value": value, "target": target, "delta": value - target, "tolerance": tolerance,
                      "est_error": error, "distance_to_edge": gap, "verdict": verdict}
    verdicts = [row["verdict"] for row in rows.values()]
    status = "不通过" if "不通过" in verdicts else "边界待定" if "边界待定" in verdicts else "通过"
    return {"rows": rows, "status": status}

def numeric(book) -> dict:
    """数值门：三块无量纲残差、外部平衡、壁面散热、床底与灰平衡，以及块比的重算一致性。"""
    rows = {}
    for name, item in book.items():
        run = item["run"]
        ratios, balance = run.get("ratios") or {}, run.get("balance") or {}
        elements, diag = balance.get("ratios") or {}, run.get("diagnostics") or {}
        peak = diag.get("bed_temperature_peak") or {}
        values = {"residual_gas": ratios.get("gas"), "residual_solid": ratios.get("solid"),
                  "residual_energy": ratios.get("energy"), "element_C": elements.get("C"),
                  "element_H": elements.get("H"), "element_O": elements.get("O"),
                  "energy_balance": elements.get("energy"), "wall_heat_relative": balance.get("heat_relative"),
                  "bottom_relative": diag.get("bottom_relative"),
                  "ash_relative": diag.get("consistent_ash_relative")}
        row = {key: {"value": value, "limit": LIMITS[key], "ok": value is not None and float(value) <= LIMITS[key]}
               for key, value in values.items()}
        row["energy_raw_w"] = item["energy_raw_w"]
        row["recomputed_ratios"] = item["ratios"]
        row["run_json_ratios"] = ratios
        row["block_match"] = all(abs(float(item["ratios"][key]) - float(ratios[key])) <= 1e-12
                                 for key in ("gas", "solid", "energy"))
        row["nonnegative"] = {"value": run.get("nonnegative"), "ok": bool(run.get("nonnegative"))}
        row["corella_check"] = {"value": peak.get("check"), "ok": peak.get("check") == "passed"}
        row["k_w"] = balance.get("k_w")
        row["heat_w"] = balance.get("heat_w")
        row["negative_floor"] = diag.get("negative_floor")
        row["converged"] = run.get("status") == "CONVERGED"
        row["ok"] = row["converged"] and row["block_match"] and all(
            value["ok"] for value in row.values() if isinstance(value, dict) and "ok" in value)
        rows[name] = row
    return rows

def book_for(folder: Path, n_ref, m_ref, q_ref) -> dict:
    """一个阶段的只读账：一次残差评价，以及逐格逐相 R8、反应源、出口闭合、温度与验收。"""
    frozen, values, run = load(folder)
    result = evaluate_residual(values, frozen, ledger=True)
    state = unpack_state(values, frozen)
    blocks = _blocks(frozen, n_ref, m_ref, q_ref)
    return {"run": run, "energy_raw_w": float(np.max(np.abs(result.values[blocks.energy]))),
            "ratios": block_ratios(result.values, blocks),
            "r8": r8_book(frozen, state, result), "species": species_book(result),
            "closure": closure_book(frozen, state, result),
            "temperatures": temperatures(state, run), "acceptance": acceptance(run["measurements"])}

def main() -> None:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(SystemExit("TIMEOUT 300 s")))
    signal.alarm(300)
    physical = assemble_case(CASE, "1").physical
    n_ref, m_ref, q_ref = (float(value) for value in _references(physical))
    checks = verify()
    ledger = {"task": "T42b", "identity": checks,
              "references": {"n_ref_mol_s": n_ref, "m_ref_dry_kg_s": m_ref, "q_ref_w": q_ref}}
    if not checks["ok"]:
        ledger["gates"] = {"hashes": {"status": "BLOCKED_MISSING_SNAPSHOT"}}
        OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")
        print("BLOCKED_MISSING_SNAPSHOT")
        sys.exit(2)
    paths, _ = _read_json(STAGES / "paths.json")
    ledger["path"] = {"exit": paths.get("exit"), "exit_code": paths.get("exit_code"),
                      "attempts": paths.get("attempts"),
                      "stages": [{key: row.get(key) for key in
                                  ("stage", "target_scale", "status", "reason", "read_passed",
                                   "wall_elapsed_s", "solver_elapsed_s", "o2_slots_nudged")}
                                 for row in paths.get("stages", [])]}
    book = {"A": book_for(BASE, n_ref, m_ref, q_ref)}
    for row in paths.get("stages", []):
        if row.get("status") == "CONVERGED":
            book[row["stage"]] = book_for(ROOT / row["artifact_dir"], n_ref, m_ref, q_ref)
    base_closure = book["A"]["closure"]
    for name, item in book.items():
        if name == "A":
            continue
        d_total = item["closure"]["outlet_total_mol_s"] - base_closure["outlet_total_mol_s"]
        item["delta"] = {
            "species": {tag: {key: value - book["A"]["species"][tag].get(key, 0.0)
                              for key, value in item["species"][tag].items()}
                        for tag in ("water_mol_s", "oxygen_mol_s", "bed7_oxygen_mol_s", "char_kg_s")},
            "cells_k": {key: value - book["A"]["temperatures"]["cells_k"][key]
                        for key, value in item["temperatures"]["cells_k"].items()},
            "measures": {key: value - book["A"]["run"]["measurements"][key]
                         for key, value in item["run"]["measurements"].items()},
            "outlet_total_mol_s": d_total,
            "closure": {sp: {**{key: value - base_closure["species"][sp][key]
                                for key, value in rows.items()},
                             "y_from_flow_change": (
                                 rows["outlet_flow_mol_s"] - base_closure["species"][sp]["outlet_flow_mol_s"]
                                 - base_closure["species"][sp]["outlet_y"] * d_total)
                             / base_closure["outlet_total_mol_s"]}
                        for sp, rows in item["closure"]["species"].items()},
        }
    ledger["book"] = {name: {key: item[key] for key in
                             ("ratios", "r8", "species", "closure", "temperatures", "acceptance", "delta")
                             if key in item} for name, item in book.items()}
    ledger["gates"] = numeric(book)
    recon = max(item["r8"]["r8_recon_max"] for item in book.values())
    r9 = max(item["r8"]["r9_recon_max"] for item in book.values())
    ledger["reconstruction"] = {
        "r8_max_normalized": recon,
        "r8_count": sum(item["r8"]["r8_recon_count"] for item in book.values()),
        "r9_max_normalized": r9,
        "r9_count": sum(item["r8"]["r9_recon_count"] for item in book.values()),
        "limit": 1e-10, "ok": recon <= 1e-10 and r9 <= 1e-10}
    ledger["summary"] = {name: item["acceptance"]["status"] for name, item in book.items()}
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"r8_recon_max={recon:.3e} r9_recon_max={r9:.3e} "
          f"count={ledger['reconstruction']['r8_count']}/{ledger['reconstruction']['r9_count']}")
    print("acceptance=" + json.dumps(ledger["summary"], ensure_ascii=False))
    failed = [name for name, rows in ledger["gates"].items() if not rows["ok"]]
    if not ledger["reconstruction"]["ok"]:
        failed.append("reconstruction")
    if failed:
        print("GATES_FAILED=" + ",".join(failed))
        sys.exit(1)

if __name__ == "__main__":
    main()
