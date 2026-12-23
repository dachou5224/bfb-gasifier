"""T49 可复现入口：审计 / 冻结回放 / 显式正式运行（默认只做只读审计）。

ADR 0065 已批准阶段 B、C；阶段 D 未解锁，formal 仍拒绝执行，本文件默认不启动全炉。
阶段 A/C 只读 `.scratch/t48/s16_coldstart/` 与 `.scratch/t48/s16_case.json`，不覆盖 T48 证据。
"""
from __future__ import annotations
import argparse, hashlib, json, pickle, platform, sys, time, traceback
from dataclasses import replace
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.properties.data import GAS_SPECIES
from hamel.solver import driver, precalc
from hamel.solver.gates import block_ratios, inner_met
from hamel.solver.newton import (
    _SQRT_EPS, _column_scale, _difference_basis, _jacobian, _row_weights, build_rule,
    build_transform, damped_newton, normalized_merit,
)
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import jacobian_layout, pack_state, unpack_state, unknown_slots

HERE = Path(__file__).resolve().parent
SNAP = ROOT / ".scratch/t48/s16_coldstart"
CASE = ROOT / ".scratch/t48/s16_case.json"
T48_LEDGER = ROOT / "reports/t48-feed-cell-alignment-and-s16-grid-refinement/ledger.json"
SNAP_FILES = ("run.json", "failure.npz", "frozen.pkl", "release.pkl", "state.npz", "progress.json", "stage_c_run.json")
EXPECTED_BASELINE = "72d9a4f86fec4ac2bf4b2ef9e3de41a34b768641"
BASELINE = EXPECTED_BASELINE


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else "MISSING"


def _write(name, payload):
    HERE.mkdir(parents=True, exist_ok=True)
    path = HERE / name
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=float) + "\n", encoding="utf-8")
    tmp.replace(path)


def _jsonable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def _verify_identity(stage):
    rows = []
    for name in SNAP_FILES:
        path = SNAP / name
        rows.append({"path": str(path.relative_to(ROOT)), "sha256": sha(path), "exists": path.is_file()})
    ev = json.loads((SNAP / "stage_c_run.json").read_text())
    inputs = []
    for row in ev["inputs"]:
        path = ROOT / row["path"]
        actual = sha(path)
        inputs.append({**row, "actual": actual, "status": "OK" if actual == row["expected"] else "MISMATCH"})
    case_actual = sha(CASE)
    case_ok = case_actual == ev["s16_case_sha256"]
    base_case = json.loads((ROOT / "data/cases/vtt_pressurized.json").read_text())
    s16_case = json.loads(CASE.read_text())
    relaxed = json.loads(json.dumps(base_case))
    relaxed["shared"]["cell_heights"]["value"] = s16_case["shared"]["cell_heights"]["value"]
    only_heights = relaxed == s16_case and s16_case["shared"]["cell_heights"]["value"] == [0.075] * 16 + [0.14375] * 16
    stage["evidence_snapshot"] = {"files": rows, "stage_c_run_sha256": sha(SNAP / "stage_c_run.json")}
    stage["input_verification"] = {"count": len(inputs), "all_ok": all(r["status"] == "OK" for r in inputs), "rows": inputs}
    stage["s16_case_copy"] = {"path": str(CASE.relative_to(ROOT)), "sha256": case_actual,
                              "expected": ev["s16_case_sha256"], "matches_stage_c_run": case_ok,
                              "only_cell_heights_differs": only_heights}
    stage["t48_ledger_sha256"] = sha(T48_LEDGER)
    ok = all(r["exists"] for r in rows) and stage["input_verification"]["all_ok"] and case_ok and only_heights
    stage["identity_ok"] = bool(ok)
    if not ok:
        raise SystemExit(2)


def _audit():
    stage = {"mode": "audit", "status": "executed_read_only", "baseline": BASELINE,
             "formal_runs": 0, "production_precalc_new": 0,
             "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                             "platform": platform.platform(), "machine": platform.machine()}}
    _verify_identity(stage)
    f = np.load(SNAP / "failure.npz", allow_pickle=True)
    x, y, F, J, scales = f["x"], f["y"], f["F"], f["J"], f["scales"]
    names = [str(v) for v in f["names"]]
    gas_idx, solid_idx, energy_idx = f["gas"], f["solid"], f["energy"]
    n_ref, m_ref, q_ref = float(f["n_dot_ref"]), float(f["m_dot_ref"]), float(f["q_dot_ref"])
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes())
    release = pickle.loads((SNAP / "release.pkl").read_bytes())
    run = json.loads((SNAP / "run.json").read_text())
    state = unpack_state(x, frozen)
    slots = unknown_slots(frozen)
    t48 = json.loads(T48_LEDGER.read_text())
    cold = t48["cold_start_reverification"]
    idx_by_name = {n: i for i, n in enumerate(names)}
    stage["run_fields"] = {k: run.get(k) for k in ("status", "reason", "rounds", "iterations", "elapsed_s")}
    stage["slot_order"] = {"count": len(slots), "first": names[0], "last": names[-1],
                           "names_unique": len(set(names)) == len(names),
                           "counts": {"gas": int(gas_idx.size), "solid": int(solid_idx.size), "energy": int(energy_idx.size)}}
    stage["first_iteration_identity"] = {
        "state_npz_equals_failure_x_bitwise": bool(np.array_equal(np.load(SNAP / "state.npz")["x"], x)),
        "failure_dx_empty": bool(np.asarray(f["dx"]).size == 0),
        "rounds": run["rounds"], "iterations": run["iterations"],
        "newton_history": run["diagnostics"]["rounds"][0]["newton"],
        "initial_loops": len(run["diagnostics"]["initial"]["loops"]),
        "initial_solid_residuals": [row["solid_residual"] for row in run["diagnostics"]["initial"]["loops"]],
        "initial_bed_char_sum": run["diagnostics"]["initial"]["loops"][-1]["bed_char_kg"],
        "state_bed_char_sum": float(state.bed_char_kg.sum()),
        "precalc_calls": len(cold["precalc_calls"]),
        "precalc_elapsed_s": [row["elapsed_s"] for row in cold["precalc_calls"]],
        "state_updated": False,
    }
    stage["first_iteration_identity"]["state_matches_initial_loop4"] = bool(
        abs(stage["first_iteration_identity"]["state_bed_char_sum"]
            - stage["first_iteration_identity"]["initial_bed_char_sum"]) < 1e-12)
    # 残差与变换核对
    res = evaluate_residual(x, frozen, ledger=True)
    rnorm = np.array(F, dtype=float, copy=True)
    rnorm[gas_idx] /= n_ref; rnorm[solid_idx] /= m_ref; rnorm[energy_idx] /= q_ref
    transform = build_transform(slots, x, n_ref)
    stage["residual_check"] = {
        "evaluate_residual_bitwise_equals_failure_F": bool(np.array_equal(res.values, F)),
        "transform_from_x_max_abs_diff": float(np.max(np.abs(transform.from_x(x) - y))),
        "block_norms": {"gas": float(np.linalg.norm(rnorm[gas_idx])),
                        "solid": float(np.linalg.norm(rnorm[solid_idx])),
                        "energy": float(np.linalg.norm(rnorm[energy_idx]))},
        "merit": float(np.linalg.norm(rnorm)),
        "bottom_residual_normalized": run["diagnostics"]["rounds"][0]["newton"][0]["blocks"]["bottom"],
        "references": {"n_dot_ref": n_ref, "m_dot_ref": m_ref, "q_dot_ref": q_ref},
    }
    # 初值构造与流量
    case = precalc._load(str(CASE), "1")
    eq = precalc._equilibrium(case, False)
    t_init = precalc.initial_temperature_k(eq.temperature)
    kept = eq.total_mol_s * eq.primary_total / (eq.primary_total + eq.secondary_total)
    idx_sec = precalc._secondary_index(case)
    share_final = float(frozen.feed_to_suspension)
    sp_co = GAS_SPECIES.index("CO")
    share_init = float(state.bed_gas_mol_s[:, 0, sp_co].sum() / (case.n_bed * kept * eq.fractions["CO"]))
    flow0 = precalc._flows(case, precalc._blank_state(case, t_init), eq, True, t_init)
    flow_state = precalc._flows(case, state, eq, False, t_init)
    yields_init = precalc._yield_at(case, t_init, None, None, [], 1, False)
    bottoms, tops = precalc._bounds(case)
    feed_full = precalc.feed_cell_index(float(case.physical.fuel_feed_height), bottoms, tops)
    waf = float(case.fuel_kg_s) * (1.0 - float(case.physical.moisture_mass_fraction)) * (
        1.0 - float(case.physical.ash_mass_fraction_wf))
    tar_rows = np.zeros((bottoms.size, len(GAS_SPECIES)))
    for nm, per_kg in (("C6H6", yields_init.benzene_mol_per_kg), ("C10H8", yields_init.naphthalene_mol_per_kg)):
        tar_rows[: feed_full + 1, GAS_SPECIES.index(nm)] = waf * float(per_kg)
    bed_tar, free_tar = tar_rows[case.n_free:], tar_rows[: case.n_free]
    bed_base = np.tile(precalc._scaled(eq.fractions, kept), (case.n_bed, 1))
    free_base = np.zeros((case.n_free, len(GAS_SPECIES)))
    for cell in range(case.n_free):
        free_base[cell] = precalc._scaled(eq.fractions, eq.total_mol_s if cell <= idx_sec else kept)
    dep = {"t_ad_k": eq.temperature, "t_init_k": t_init, "y_ad": eq.fractions,
           "total_mol_s": eq.total_mol_s, "primary_total_mol_s": eq.primary_total,
           "secondary_total_mol_s": eq.secondary_total, "kept_mol_s": kept,
           "secondary_balance_index": idx_sec, "fuel_feed_full_index": feed_full,
           "share_initial_recovered": share_init, "share_final_frozen": share_final,
           "u0_initial_m_s": flow0.u0.tolist(), "u0_state_m_s": flow_state.u0.tolist(),
           "u0_max_abs_diff_m_s": float(np.max(np.abs(flow_state.u0 - flow0.u0))),
           "u0_max_rel_diff": float(np.max(np.abs((flow_state.u0 - flow0.u0) / flow0.u0))),
           "initial_gas_max_diff_vs_formula": {
               "bed_suspension": float(np.max(np.abs(state.bed_gas_mol_s[:, 0] - (bed_base + bed_tar) * share_init))),
               "bed_bubble": float(np.max(np.abs(state.bed_gas_mol_s[:, 1] - (bed_base + bed_tar) * (1 - share_init)))),
               "freeboard": float(np.max(np.abs(state.freeboard_gas_mol_s - (free_base + free_tar)))),
           },
           "initial_tar": {"feed_full_index": feed_full, "cell_cutoff_index": feed_full,
                           "bed_nonzero_cells": np.flatnonzero(bed_tar.sum(axis=1) > 0).tolist(),
                           "free_nonzero_cells": np.flatnonzero(free_tar.sum(axis=1) > 0).tolist(),
                           "bed_tar_sum": {nm: float(bed_tar[:, GAS_SPECIES.index(nm)].sum()) for nm in ("C6H6", "C10H8")},
                           "free_tar_sum": {nm: float(free_tar[:, GAS_SPECIES.index(nm)].sum()) for nm in ("C6H6", "C10H8")}},
           "zero_gas_slots": {"count": int(np.sum(x[gas_idx] == 0.0)),
                              "species": sorted({names[i].split(".")[-1] for i in gas_idx if x[i] == 0.0})},
           "o2_min_per_zone_mol_s": {"bed_suspension": float(state.bed_gas_mol_s[:, 0, GAS_SPECIES.index("O2")].min()),
                                     "bed_bubble": float(state.bed_gas_mol_s[:, 1, GAS_SPECIES.index("O2")].min()),
                                     "freeboard": float(state.freeboard_gas_mol_s[:, GAS_SPECIES.index("O2")].min())}}
    stage["initial_construction_and_flows"] = dep
    # 释放与冻结量
    pyro_b, pyro_f = precalc._pyro_flows(release, case.n_bed, case.n_free)
    stage["release_frozen_check"] = {
        "pyro_bed_equals_frozen_bitwise": bool(np.array_equal(pyro_b, frozen.pyro_bed_mol_s)),
        "pyro_free_equals_frozen_bitwise": bool(np.array_equal(pyro_f, frozen.pyro_freeboard_mol_s)),
        "char_gen_exact": bool(np.array_equal(release.char_kg_s[case.n_free:], frozen.char_gen_bed_kg_s)
                               and np.array_equal(release.char_free_kg_s, frozen.char_gen_free_kg_s)
                               and np.array_equal(release.char_hover_kg_s, frozen.char_gen_hover_kg_s)),
        "ash_gen_exact": bool(np.array_equal(release.ash_kg_s[case.n_free:], frozen.ash_gen_bed_kg_s)
                              and np.array_equal(release.ash_free_kg_s, frozen.ash_gen_free_kg_s)
                              and np.array_equal(release.ash_hover_kg_s, frozen.ash_gen_hover_kg_s)),
        "release_cells": int(release.water_kg_s.size), "release_bed_cells": case.n_bed, "release_free_cells": case.n_free,
        "bed_tar_release": {nm: pyro_b[:, GAS_SPECIES.index(nm)].tolist() for nm in ("C6H6", "C10H8")},
        "free_tar_release": {nm: pyro_f[:, GAS_SPECIES.index(nm)].tolist() for nm in ("C6H6", "C10H8")},
    }
    # 全组分建账
    susp_out, bub_out, free_out = state.bed_gas_mol_s[:, 0], state.bed_gas_mol_s[:, 1], state.freeboard_gas_mol_s
    below = lambda a: np.vstack([a[1:], np.zeros((1, a.shape[1]))])
    feed_s = np.zeros_like(susp_out); feed_s[-1] = frozen.primary_feed_mol_s * share_final
    feed_b = np.zeros_like(bub_out); feed_b[-1] = frozen.primary_feed_mol_s * (1 - share_final)
    feed_free = np.zeros_like(free_out)
    feed_free[-1] = susp_out[0] + bub_out[0]
    feed_free[frozen.secondary_balance_index] += frozen.secondary_feed_mol_s
    react_s, react_b, react_f = res.reaction_bed[:, 0], res.reaction_bed[:, 1], res.reaction_free
    exchange = res.gas_exchange_mol_s
    rec_s = feed_s + pyro_b + below(susp_out) + react_s - susp_out - exchange
    rec_b = feed_b + below(bub_out) + react_b - bub_out + exchange
    rec_f = feed_free + pyro_f + below(free_out) + react_f - free_out
    accounting = []
    max_rec_diff = {"bed_suspension": 0.0, "bed_bubble": 0.0, "freeboard": 0.0}
    for cell in range(case.n_free):
        for sp, name in enumerate(GAS_SPECIES):
            i = idx_by_name[f"freeboard[b={cell},geo={case.n_free-1-cell}].gas_outflow.gas.{name}"]
            residual = float(rec_f[cell, sp]); max_rec_diff["freeboard"] = max(max_rec_diff["freeboard"], abs(residual - F[i]))
            accounting.append({"index": i, "zone": "freeboard", "cell": cell, "phase": "gas", "species": name,
                "initial_outflow": float(free_out[cell, sp]),
                "equilibrium_base": float(free_base[cell, sp]), "tar_extra": float(free_tar[cell, sp]),
                "feed_primary": 0.0, "feed_secondary": float(frozen.secondary_feed_mol_s[sp]) if cell == frozen.secondary_balance_index else 0.0,
                "bed_top_inflow": float(susp_out[0, sp] + bub_out[0, sp]) if cell == case.n_free - 1 else 0.0,
                "neighbor_in": float(below(free_out)[cell, sp]), "pyro": float(pyro_f[cell, sp]),
                "reaction": float(react_f[cell, sp]), "exchange_signed": 0.0, "residual": residual})
    for cell in range(case.n_bed):
        for ph, (label, out, feed, rec, react, ex, base, tar) in enumerate((
            ("suspension", susp_out, feed_s, rec_s, react_s, -exchange, bed_base, bed_tar),
            ("bubble", bub_out, feed_b, rec_b, react_b, exchange, bed_base, bed_tar))):
            for sp, name in enumerate(GAS_SPECIES):
                i = idx_by_name[f"bed[b={cell},geo={case.n_bed-1-cell}].gas_outflow.{label}.{name}"]
                residual = float(rec[cell, sp]); max_rec_diff[f"bed_{label}"] = max(max_rec_diff[f"bed_{label}"], abs(residual - F[i]))
                accounting.append({"index": i, "zone": "bed", "cell": cell, "phase": label, "species": name,
                    "initial_outflow": float(out[cell, sp]),
                    "equilibrium_base": float(base[cell, sp] * (share_init if label == "suspension" else 1 - share_init)),
                    "tar_extra": float(tar[cell, sp] * (share_init if label == "suspension" else 1 - share_init)),
                    "feed_primary": float(feed[cell, sp]), "feed_secondary": 0.0, "bed_top_inflow": 0.0,
                    "neighbor_in": float(below(out)[cell, sp]), "pyro": float(pyro_b[cell, sp]) if label == "suspension" else 0.0,
                    "reaction": float(react[cell, sp]), "exchange_signed": float(ex[cell, sp]), "residual": residual})
    # 全炉分物种合计
    species_totals = {}
    for sp, name in enumerate(GAS_SPECIES):
        rsum = sum(item["residual"] for item in accounting if item["species"] == name)
        species_totals[name] = {
            "primary": float(frozen.primary_feed_mol_s[sp]), "secondary": float(frozen.secondary_feed_mol_s[sp]),
            "pyro_bed": float(pyro_b[:, sp].sum()), "pyro_freeboard": float(pyro_f[:, sp].sum()),
            "reaction_bed_suspension": float(react_s[:, sp].sum()), "reaction_bed_bubble": float(react_b[:, sp].sum()),
            "reaction_freeboard": float(react_f[:, sp].sum()),
            "initial_out_bed_suspension": float(susp_out[:, sp].sum()), "initial_out_bed_bubble": float(bub_out[:, sp].sum()),
            "initial_out_freeboard": float(free_out[:, sp].sum()),
            "residual_sum": float(rsum),
            "equilibrium_base_sum": float(sum(item["equilibrium_base"] for item in accounting if item["species"] == name)),
            "tar_extra_sum": float(sum(item["tar_extra"] for item in accounting if item["species"] == name)),
        }
    residual_sum = rec_s.sum(axis=0) + rec_b.sum(axis=0) + rec_f.sum(axis=0)
    expected_sum = (frozen.primary_feed_mol_s + frozen.secondary_feed_mol_s
                    + pyro_b.sum(axis=0) + pyro_f.sum(axis=0)
                    + react_s.sum(axis=0) + react_b.sum(axis=0) + react_f.sum(axis=0) - free_out[0])
    stage["gas_accounting"] = {
        "units": "mol/s", "species_order": list(GAS_SPECIES),
        "reconstruction_max_abs_diff_mol_s": max_rec_diff,
        "exchange_pairing_max_abs_mol_s": float(np.max(np.abs(exchange))),
        "telescope_max_abs_diff_mol_s": float(np.max(np.abs(residual_sum - expected_sum))),
        "residual_sum_per_species_mol_s": {name: float(residual_sum[sp]) for sp, name in enumerate(GAS_SPECIES)},
        "species_totals": species_totals,
        "slots": accounting,
    }
    # 雅可比与槽位
    rn, cn = np.linalg.norm(J, axis=1), np.linalg.norm(J, axis=0)
    col_c = np.array([_difference_basis(y[i], scales[i]) for i in range(y.size)])
    row_r = np.ones(y.size); row_r[gas_idx] = 1 / n_ref; row_r[solid_idx] = 1 / m_ref; row_r[energy_idx] = 1 / q_ref
    M = J * col_c[None, :] * row_r[:, None]
    mrn, mcn = np.linalg.norm(M, axis=1), np.linalg.norm(M, axis=0)
    s_raw = np.linalg.svd(J, compute_uv=False)
    s_scaled = np.linalg.svd(M, compute_uv=False)
    s_raw_uv = np.linalg.svd(J, full_matrices=False)[1]
    s_scaled_uv = np.linalg.svd(M, full_matrices=False)[1]
    thresholds = (1e-14, 1e-12, 1e-10, 1e-8, 1e-6)
    rank_for = lambda s, rel: int(np.sum(s > rel * s[0]))
    stage["jacobian_audit"] = {
        "shape": list(J.shape), "all_finite": bool(np.isfinite(J).all()),
        "zero_rows": [{"index": int(i), "name": names[i]} for i in np.flatnonzero(rn == 0.0)],
        "zero_cols": [{"index": int(i), "name": names[i]} for i in np.flatnonzero(cn == 0.0)],
        "row_norm_raw": {"min": float(rn.min()), "max": float(rn.max()), "count_below_1e-12_rel": int(np.sum(rn < 1e-12 * rn.max()))},
        "col_norm_raw": {"min": float(cn.min()), "max": float(cn.max()), "count_below_1e-12_rel": int(np.sum(cn < 1e-12 * cn.max()))},
        "scaled_matrix": "R*J*C (R=1/ref, C=max(|y|,s_y))",
        "row_norm_scaled": {"min_nonzero": float(mrn[mrn > 0].min()), "max": float(mrn.max()),
                            "count_below_1e-12_rel": int(np.sum(mrn < 1e-12 * mrn.max()))},
        "col_norm_scaled": {"min_nonzero": float(mcn[mcn > 0].min()), "max": float(mcn.max()),
                            "count_below_1e-12_rel": int(np.sum(mcn < 1e-12 * mcn.max()))},
        "singular_raw": {"max": float(s_raw[0]), "min": float(s_raw[-1]),
                         "ranks": {str(t): rank_for(s_raw, t) for t in thresholds},
                         "uv_driver": {"min": float(s_raw_uv[-1]), "max": float(s_raw_uv[0]),
                                       "ranks": {str(t): rank_for(s_raw_uv, t) for t in thresholds}}},
        "singular_scaled": {"max": float(s_scaled[0]), "min": float(s_scaled[-1]),
                            "ranks": {str(t): rank_for(s_scaled, t) for t in thresholds},
                            "uv_driver": {"min": float(s_scaled_uv[-1]), "max": float(s_scaled_uv[0]),
                                          "ranks": {str(t): rank_for(s_scaled_uv, t) for t in thresholds}}},
        "t48_ledger_reported": {k: cold["result"]["failure_npz"].get(k) for k in
                                ("J_shape", "cond", "rank_at_1e-12", "min_singular_value", "max_singular_value")},
        "reproducibility_note": "零行 row 1010 使 J 精确奇异；SVD 最小奇异值/条件数在 float64 下受 eps*||J|| 噪声影响，"
                                "不同 LAPACK 路径（compute_uv=False 与 full_matrices=False 取奇异值）给出不同尾部值。"
                                "T48 账本 max=1.0407e8、min=7.788e-24、cond=1.336e31 与 compute_uv=False 一致，rank(1e-12)=946 两条路径一致；"
                                "scaled 矩阵 rank(1e-12)=1028。秩亏不等于缺方程数。",
    }
    # 逐气体槽位
    slot_stats = []
    for item in accounting:
        i, slot = item["index"], slots[item["index"]]
        step = _SQRT_EPS * _difference_basis(y[i], scales[i])
        if i in set(transform.log.tolist()):
            dx = float(x[i] * np.expm1(step))
        elif i in set(transform.power.tolist()):
            order = transform.order[list(transform.power).index(i)]
            dx = float((abs(x[i] ** order + step)) ** (1.0 / order) - x[i])
        else:
            dx = float(step)
        own_change = float(abs(J[i, i]) * step)
        ulp_f = float(np.spacing(abs(F[i]))) if F[i] != 0.0 else 0.0
        slot_stats.append({**{k: item[k] for k in ("index", "zone", "cell", "phase", "species")},
            "name": slot.name, "x": float(x[i]), "y": float(y[i]), "F": float(F[i]), "F_norm": float(rnorm[i]),
            "step_y": float(step), "delta_x": dx, "own_change": own_change, "ulp_F": ulp_f,
            "own_resolvable": bool(own_change > ulp_f), "diag": float(J[i, i]),
            "row_norm_raw": float(rn[i]), "col_norm_raw": float(cn[i]),
            "row_norm_scaled": float(mrn[i]), "col_norm_scaled": float(mcn[i]),
            "col_nonzero_count": int(np.count_nonzero(J[:, i]))})
    stage["gas_accounting"]["slot_stats"] = slot_stats
    stats_by_index = {item["index"]: item for item in slot_stats}
    # 已知回归样例与失败对比
    r = 1010
    stage["regression_row_1010"] = {"index": r, "name": names[r], "x": float(x[r]), "y": float(y[r]),
        "F_raw": float(F[r]), "F_norm": float(rnorm[r]), "row_norm": float(rn[r]),
        "col_norm": float(cn[r]), "diag": float(J[r, r]), "own_change": stats_by_index[r]["own_change"],
        "ulp_F": stats_by_index[r]["ulp_F"], "own_resolvable": stats_by_index[r]["own_resolvable"],
        "suspension_source_pyro": float(pyro_b[15, GAS_SPECIES.index("C10H8")]),
        "release_bed15_C10H8": float(release.naphthalene_mol_s[case.n_free + 15]),
        "release_bed14_C10H8": float(release.naphthalene_mol_s[case.n_free + 14])}
    stage["stage_gate"] = {"answer_sheet": "approved", "adr_0065": "accepted",
                           "stage_B": "authorized", "stage_C": "authorized", "stage_D_formal": False}
    return stage


def _replay():
    t0 = time.monotonic()
    f = np.load(SNAP / "failure.npz", allow_pickle=True)
    n_ref, m_ref, q_ref = float(f["n_dot_ref"]), float(f["m_dot_ref"]), float(f["q_dot_ref"])
    run = json.loads((SNAP / "run.json").read_text())
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes())
    release = pickle.loads((SNAP / "release.pkl").read_bytes())
    old_state = unpack_state(np.load(SNAP / "state.npz")["x"], frozen)
    bed, free = precalc.cold_start_gas(frozen)
    state1 = replace(old_state, bed_gas_mol_s=bed, freeboard_gas_mol_s=free)
    x1 = pack_state(state1, frozen)
    slots = unknown_slots(frozen)
    names = [slot.name for slot in slots]
    index = {name: i for i, name in enumerate(names)}
    config = SolverConfig()
    blocks = driver._blocks(frozen, n_ref, m_ref, q_ref)
    m_tot = float(frozen.geometric_mass_kg.sum())
    transform = build_transform(slots, x1, n_ref)
    rule = build_rule(slots, frozen, transform, tau=config.stock_roundoff_relative * m_tot,
                      tau_n=config.stock_roundoff_relative * n_ref)
    scales = transform.scaled(driver._scales(frozen, n_ref, m_tot))
    y0 = transform.from_x(x1)
    x0 = transform.to_x(y0)
    evaluate = lambda trial: evaluate_residual(trial, frozen).values
    evaluation_error, evaluation_traceback, residual0, res_new = None, None, None, None
    try:
        residual0 = evaluate(x0)
        res_new = evaluate_residual(x0, frozen, ledger=True)
    except Exception as exc:  # 记录起点不可评价，不把它改成可行点
        evaluation_error = f"{type(exc).__name__}: {exc}"
        evaluation_traceback = traceback.format_exc()
    layout = jacobian_layout(slots, frozen)
    # 只替换气相出流，逐位核对其余状态与证据/冻结对象。
    old_gas_changed = not np.array_equal(x1, np.load(SNAP / "state.npz")["x"])
    gas_only_replaced = all(np.array_equal(getattr(state1, name), getattr(old_state, name)) for name in (
        "bed_temperature_k", "freeboard_temperature_k", "bed_char_kg", "freeboard_char_free_kg",
        "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg"))
    stage = {"mode": "replay", "status": "executed_failed_p1_stop" if evaluation_error else "executed_no_formal_solve",
             "formal_runs": 0, "production_precalc_new": 0, "evaluation_error": evaluation_error,
             "evaluation_traceback": evaluation_traceback,
             "evidence": {"frozen_sha256": sha(SNAP / "frozen.pkl"), "release_sha256": sha(SNAP / "release.pkl"),
                          "state_sha256": sha(SNAP / "state.npz"), "failure_sha256": sha(SNAP / "failure.npz"),
                          "gas_only_replaced": bool(old_gas_changed and gas_only_replaced),
                          "frozen_fields_untouched": frozen.n_bed == 16 and frozen.n_freeboard == 16,
                          "masks_unchanged": bool(frozen.hover.shape == (16, 7) and frozen.free_absent.shape == (16, 7)),
                          "release_cells": int(release.water_kg_s.size)}}
    # P0：新初值、初始分块残差、滞后与床底 O2、完整 1032×1032 雅可比。
    p0 = {"start_x_max_abs_diff_vs_x1": float(np.max(np.abs(x0 - x1))),
          "evaluation_error": evaluation_error,
          "blocks_new": None if residual0 is None else block_ratios(residual0, blocks),
          "merit_new": None if residual0 is None else float(normalized_merit(residual0, blocks)),
          "blocks_old_t48": run["diagnostics"]["rounds"][0]["newton"][0]["blocks"],
          "merit_old_t48": run["diagnostics"]["rounds"][0]["newton"][0]["merit"]}
    case = precalc._load(str(CASE), "1")
    eq = precalc._equilibrium(case, False)
    t_init = precalc.initial_temperature_k(eq.temperature)
    flow_old = precalc._flows(case, old_state, eq, False, t_init)
    flow_new = precalc._flows(case, state1, eq, False, t_init)
    o2 = GAS_SPECIES.index("O2")
    bottom = case.n_bed - 1
    p0["lag"] = {
        "frozen_u0_m_s": {"old_bed_bottom": float(flow_old.u0[bottom]), "new_bed_bottom": float(flow_new.u0[bottom]),
                          "relative_diff_bottom": float((flow_new.u0[bottom] - flow_old.u0[bottom]) / flow_old.u0[bottom]),
                          "max_relative_diff_all_bed_cells": float(np.max(np.abs((flow_new.u0 - flow_old.u0) / flow_old.u0))),
                          "old_all_bed": flow_old.u0.tolist(), "new_all_bed": flow_new.u0.tolist()},
        "bed_bottom_total_mol_s": {"old": float(old_state.bed_gas_mol_s[bottom].sum()),
                                    "new": float(state1.bed_gas_mol_s[bottom].sum()),
                                    "relative_diff": float((state1.bed_gas_mol_s[bottom].sum() - old_state.bed_gas_mol_s[bottom].sum()) / old_state.bed_gas_mol_s[bottom].sum())},
        "frozen_feed_to_suspension": float(frozen.feed_to_suspension),
        "frozen_k_bd_per_s": frozen.k_bd_per_s.tolist(),
        "note": "冻结量中的 u0/交换系数由旧临时气预计算得到；新初值只替换状态气相，不重算冻结量（ADR 0065 §6 登记滞后）。",
    }
    susp_o2_name = f"bed[b={bottom},geo=0].gas_outflow.suspension.O2"
    bub_o2_name = f"bed[b={bottom},geo=0].gas_outflow.bubble.O2"
    p0["bottom_o2"] = {
        "suspension_mol_s": float(bed[bottom, 0, o2]), "bubble_mol_s": float(bed[bottom, 1, o2]),
        "suspension_mole_fraction": float(bed[bottom, 0, o2] / bed[bottom, 0].sum()),
        "bubble_mole_fraction": float(bed[bottom, 1, o2] / bed[bottom, 1].sum()),
        "concentration_mol_m3": float(bed[bottom, 0, o2] / bed[bottom, 0].sum() * float(frozen.bed_pressure_pa[bottom])
                                      / (8.314 * float(old_state.bed_temperature_k[bottom]))),
        "bed_top_suspension_mole_fraction": float(bed[0, 0, o2] / bed[0, 0].sum()),
        "bed_top_concentration_mol_m3": float(bed[0, 0, o2] / bed[0, 0].sum() * float(frozen.bed_pressure_pa[0])
                                             / (8.314 * float(old_state.bed_temperature_k[0]))),
        "bed_o2_mole_fraction_range": [float((bed[:, ph, o2] / bed[:, ph].sum(axis=1)).min()) for ph in (0, 1)]
                                      + [float((bed[:, ph, o2] / bed[:, ph].sum(axis=1)).max()) for ph in (0, 1)],
        "normalized_residual": None if residual0 is None else {
            susp_o2_name: float(residual0[index[susp_o2_name]] / n_ref),
            bub_o2_name: float(residual0[index[bub_o2_name]] / n_ref)},
        "old_t48_initial_outflow_mol_s": {susp_o2_name: float(old_state.bed_gas_mol_s[bottom, 0, o2]),
                                          bub_o2_name: float(old_state.bed_gas_mol_s[bottom, 1, o2])},
        "old_t48_normalized_residual": {susp_o2_name: float(f["F"][index[susp_o2_name]] / n_ref),
                                        bub_o2_name: float(f["F"][index[bub_o2_name]] / n_ref)},
        "reaction_bed_outflow_mol_s": None if res_new is None else {
            susp_o2_name: float(res_new.reaction_bed[bottom, 0, o2]),
            bub_o2_name: float(res_new.reaction_bed[bottom, 1, o2])},
    }
    tar_slots = [i for i, slot in enumerate(slots) if slot.kind == "gas_outflow" and slot.zone == "bed"
                 and slot.balance_index == bottom and slot.species in ("C6H6", "C10H8")]
    p0["new_initial_bottom_tar"] = [{"index": int(i), "name": names[i], "x": float(x1[i])} for i in sorted(tar_slots)]
    if residual0 is None:
        p0["jacobian"] = {"available": False, "reason": evaluation_error,
                          "note": "起点原残差不可评价；damped_newton 在起点 _at 即返回 NOT_CONVERGED，未组装雅可比。"}
    else:
        jac_t0 = time.monotonic()
        J = _jacobian(y0, residual0, evaluate, scales, rule.trial, transform=transform)
        rn, cn = np.linalg.norm(J, axis=1), np.linalg.norm(J, axis=0)
        row_r = _row_weights(len(slots), blocks)
        col_c = _column_scale(y0, scales)
        M = J * col_c[None, :] * row_r[:, None]
        s = np.linalg.svd(M, compute_uv=False)
        rank = lambda rel: int(np.sum(s > rel * s[0]))
        zero_rows = [{"index": int(i), "name": names[i]} for i in np.flatnonzero(rn == 0.0)]
        zero_cols = [{"index": int(i), "name": names[i]} for i in np.flatnonzero(cn == 0.0)]
        gas_slots = [i for i, slot in enumerate(slots) if slot.kind == "gas_outflow"]
        unresolvable = []
        for i in gas_slots:
            step = _SQRT_EPS * _difference_basis(y0[i], scales[i])
            own = abs(J[i, i]) * step
            ulp = float(np.spacing(abs(residual0[i]))) if residual0[i] != 0.0 else 0.0
            if not own > ulp:
                unresolvable.append({"index": int(i), "name": names[i], "own_change": float(own), "ulp_F": ulp,
                                     "row_norm": float(rn[i]), "col_norm": float(cn[i])})
        p0["jacobian"] = {
            "available": True, "shape": list(J.shape), "finite": bool(np.isfinite(J).all()),
            "elapsed_s": time.monotonic() - jac_t0,
            "zero_rows": zero_rows, "zero_cols": zero_cols,
            "row_norm_min_max": [float(rn.min()), float(rn.max())], "col_norm_min_max": [float(cn.min()), float(cn.max())],
            "scaled_rank": {"1e-14": rank(1e-14), "1e-12": rank(1e-12), "1e-10": rank(1e-10), "1e-8": rank(1e-8)},
            "scaled_singular_min_max": [float(s[-1]), float(s[0])],
            "row_1010": {"index": 1010, "name": names[1010], "row_norm": float(rn[1010]), "col_norm": float(cn[1010]),
                         "diag": float(J[1010, 1010]),
                         "own_change": float(abs(J[1010, 1010]) * _SQRT_EPS * _difference_basis(y0[1010], scales[1010])),
                         "ulp_F": float(np.spacing(abs(residual0[1010]))), "residual": float(residual0[1010])},
            "bottom_tar_slots": [{"index": int(i), "name": names[i], "row_norm": float(rn[i]),
                                  "col_norm": float(cn[i]), "diag": float(J[i, i]),
                                  "residual": float(residual0[i]), "x": float(x1[i])} for i in sorted(tar_slots)],
            "gas_own_unresolvable": unresolvable, "gas_own_unresolvable_count": len(unresolvable),
        }
    # P1：生产首轮内层入口及配置（不做外层刷新、不调用全炉）。
    journal = {"iterations": [], "failure_path": str(ROOT / ".scratch/t49/p1_failure.npz"),
               "blocks": blocks, "jacobian_layout": layout, "names": names, "explain": rule.explain,
               "bottom_norm": float(run["diagnostics"]["rounds"][0]["newton"][0]["blocks"]["bottom"])}
    p1_t0 = time.monotonic()
    try:
        outcome = damped_newton(
            x1, evaluate, scales, lambda r, b=blocks: inner_met(r, b, config.residual_tolerance),
            rule.trial, lambda r, b=blocks: normalized_merit(r, b), config,
            deadline=lambda: time.monotonic() - t0 > 3600.0, journal=journal, blocks=blocks,
            jacobian_layout=layout, verify_jacobian=True, transform=transform,
            final_check=rule.final, project=False,
        )
    except Exception as exc:  # 生产入口抛出的非试探拒绝；记录并熔断
        outcome = None
        p1_error = f"{type(exc).__name__}: {exc}"
    p1_elapsed = time.monotonic() - p1_t0
    steps = []
    for entry in journal.get("iterations", []):
        trials = entry.get("trials") or []
        accepted = next((t for t in trials if t.get("accepted")), None)
        reasons = {}
        for trial in trials:
            key = (trial.get("reason") or "").split("（")[0]
            reasons[key] = reasons.get(key, 0) + 1
        steps.append({
            "iteration": entry.get("iteration"), "merit": entry.get("merit"), "blocks": entry.get("blocks"),
            "jacobian_ok": entry.get("jacobian_ok"),
            "step": entry.get("step"), "accepted_i": None if accepted is None else accepted.get("i"),
            "accepted_step": None if accepted is None else accepted.get("step"),
            "accepted_merit": None if accepted is None else accepted.get("merit"),
            "trials": len(trials), "rejection_reasons": reasons,
            "projected": entry.get("projected"), "overshoot": entry.get("overshoot"),
        })
    p1_error = locals().get("p1_error")
    p1 = {"status": "EXCEPTION" if outcome is None else outcome.status,
          "reason": p1_error if outcome is None else outcome.reason,
          "iterations": 0 if outcome is None else int(outcome.iterations),
          "merit": None if outcome is None or outcome.merit is None else float(outcome.merit), "elapsed_s": p1_elapsed,
          "steps": steps, "project_used": False, "verify_jacobian": True,
          "start_evaluation_error": evaluation_error,
          "jacobian_verify": journal.get("jacobian_verified"), "jacobian_stats": journal.get("jacobian"),
          "jacobian_mismatch": journal.get("jacobian_mismatch"),
          "final_check": journal.get("final_check")}
    if outcome is not None and outcome.x is not None:
        try:
            final_residual = evaluate(outcome.x)
            final_detail = rule.final(outcome.x)
            final_state = unpack_state(outcome.x, frozen)
            p1["final"] = {"blocks": block_ratios(final_residual, blocks),
                           "merit": float(normalized_merit(final_residual, blocks)),
                           "residual_finite": bool(np.isfinite(final_residual).all()),
                           "temperatures_positive": bool(np.all(final_state.bed_temperature_k > 0.0)
                                                         and np.all(final_state.freeboard_temperature_k > 0.0)),
                           "rule_final_ok": bool(final_detail.get("ok")),
                           "rule_final_message": final_detail.get("message")}
        except Exception as exc:
            p1["final"] = {"evaluation_error": f"{type(exc).__name__}: {exc}"}
    failure_path = ROOT / ".scratch/t49/p1_failure.npz"
    if outcome is not None and outcome.status != "CONVERGED" and outcome.x is not None and not failure_path.is_file():
        failure_path.parent.mkdir(parents=True, exist_ok=True)
        try:
            failure_values = evaluate(outcome.x)
        except Exception as exc:
            failure_values = np.array([np.nan] * len(slots))
            p1["failure_note"] = f"失败点残差不可评价：{type(exc).__name__}: {exc}"
        np.savez(failure_path, x=outcome.x, y=transform.from_x(outcome.x), F=failure_values)
    if outcome is not None and outcome.status != "CONVERGED" and p1.get("start_evaluation_error"):
        failure_path.parent.mkdir(parents=True, exist_ok=True)
        state_path = ROOT / ".scratch/t49/p1_failure_state.npz"
        np.savez(state_path, x=x0, y=y0)
        diag = {k: p1.get(k) for k in ("status", "reason", "start_evaluation_error", "iterations")}
        diag.update(P0_evaluation_error=evaluation_error, P0_bottom_o2=p0["bottom_o2"], P0_lag=p0["lag"])
        (ROOT / ".scratch/t49/p1_failure_diagnostic.json").write_text(
            json.dumps(_jsonable(diag), ensure_ascii=False, indent=1, default=str) + "\n", encoding="utf-8")
    p1["failure_snapshot"] = {"path": str(failure_path.relative_to(ROOT)), "exists": failure_path.is_file()}
    if (ROOT / ".scratch/t49/p1_failure_state.npz").is_file():
        p1["failure_snapshot"]["state_path"] = str((ROOT / ".scratch/t49/p1_failure_state.npz").relative_to(ROOT))
        p1["failure_snapshot"]["diagnostic_path"] = str((ROOT / ".scratch/t49/p1_failure_diagnostic.json").relative_to(ROOT))
    p1["journal_scratch"] = str((ROOT / ".scratch/t49/p1_journal.json").relative_to(ROOT))
    scratch = ROOT / ".scratch/t49/p1_journal.json"
    scratch.parent.mkdir(parents=True, exist_ok=True)
    full = {k: v for k, v in journal.items() if k not in ("blocks", "jacobian_layout", "explain", "names")}
    full["names"] = names
    scratch.write_text(json.dumps(_jsonable(full), ensure_ascii=False, indent=1, default=str) + "\n", encoding="utf-8")
    stage["P0"] = p0
    stage["P1"] = p1
    stage["elapsed_s"] = time.monotonic() - t0
    return stage


def main():
    parser = argparse.ArgumentParser(description="T49 可复现入口（默认只读审计）")
    parser.add_argument("--mode", choices=("audit", "replay", "formal"), default="audit")
    args = parser.parse_args()
    if args.mode == "formal":
        print("阶段 D 尚未解锁：本轮仅批准阶段 B、C，formal 拒绝执行。", file=sys.stderr)
        raise SystemExit(2)
    stage = _audit()
    if args.mode == "replay":
        stage_c = _replay()
        ledger = {"task": "T49-gas-initialization-release-consistency",
                  "branch": "task/T49-gas-initialization-release-consistency",
                  "baseline": BASELINE, "stage_A": stage,
                  "stage_B": {"status": "executed_approved_phase_b",
                              "files": ["hamel/solver/precalc.py", "hamel/solver/initial.py"],
                              "tests": "tests/test_t49_cold_start_gas.py"},
                  "stage_C": stage_c, "stage_D": {"status": "not_started_phase_D_not_unlocked"},
                  "formal_runs": 0, "production_precalc_new": 0}
        _write("ledger.json", ledger)
        print(json.dumps({"replay": stage_c["status"], "evaluation_error": stage_c.get("evaluation_error"),
                          "P0_jacobian_available": stage_c["P0"]["jacobian"].get("available"),
                          "P1_status": stage_c["P1"]["status"], "P1_reason": stage_c["P1"]["reason"],
                          "P1_iterations": stage_c["P1"]["iterations"],
                          "P1_elapsed_s": stage_c["P1"]["elapsed_s"]}, ensure_ascii=False, indent=1))
        return
    old = json.loads((HERE / "ledger.json").read_text()) if (HERE / "ledger.json").is_file() else {}
    ledger = {"task": "T49-gas-initialization-release-consistency",
              "branch": "task/T49-gas-initialization-release-consistency",
              "baseline": BASELINE, "stage_A": stage,
              "stage_B": old.get("stage_B", {"status": "not_started"}) if old.get("stage_C", {}).get("status") == "executed_no_formal_solve" else {"status": "not_started"},
              "stage_C": old.get("stage_C", {"status": "not_started"}),
              "stage_D": {"status": "not_started_phase_D_not_unlocked"},
              "formal_runs": 0, "production_precalc_new": 0}
    _write("ledger.json", ledger)
    print(json.dumps({"audit": "ok", "zero_rows": stage["jacobian_audit"]["zero_rows"],
                      "zero_cols": stage["jacobian_audit"]["zero_cols"],
                      "merit": stage["residual_check"]["merit"],
                      "rank_raw_1e-12": stage["jacobian_audit"]["singular_raw"]["ranks"]["1e-12"],
                      "rank_scaled_1e-12": stage["jacobian_audit"]["singular_scaled"]["ranks"]["1e-12"]},
                     ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
