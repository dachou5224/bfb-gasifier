"""T49 可复现入口：审计 / 冻结回放 / 显式正式运行（默认只做只读审计）。

阶段门：原文答卷与 ADR 0065 获批前，replay 与 formal 均拒绝执行；本文件不启动全炉。
阶段 A 的审计只读 `.scratch/t48/s16_coldstart/` 与 `.scratch/t48/s16_case.json`，不覆盖 T48 证据。
"""
from __future__ import annotations
import argparse, hashlib, json, pickle, platform, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from hamel.properties.data import GAS_SPECIES
from hamel.solver import precalc
from hamel.solver.newton import _SQRT_EPS, _difference_basis, build_transform
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import unpack_state, unknown_slots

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
    stage["stage_gate"] = {"answer_sheet": "submitted_pending_approval",
                           "adr_0065": "proposed_pending_approval",
                           "stage_B_started": False, "stage_C_replay": False, "stage_D_formal": False}
    return stage


def main():
    parser = argparse.ArgumentParser(description="T49 可复现入口（默认只读审计）")
    parser.add_argument("--mode", choices=("audit", "replay", "formal"), default="audit")
    args = parser.parse_args()
    if args.mode != "audit":
        print("ADR 0065 与原文答卷尚未获批：阶段 B/C/D 未放行，replay/formal 拒绝执行。", file=sys.stderr)
        raise SystemExit(2)
    stage = _audit()
    _write("ledger.json", {"task": "T49-gas-initialization-release-consistency",
                           "branch": "task/T49-gas-initialization-release-consistency",
                           "baseline": BASELINE, "stage_A": stage,
                           "stage_B": {"status": "not_started_pending_approval"},
                           "stage_C": {"status": "not_started_pending_approval"},
                           "stage_D": {"status": "not_started_pending_approval"},
                           "formal_runs": 0, "production_precalc_new": 0})
    print(json.dumps({"audit": "ok", "zero_rows": stage["jacobian_audit"]["zero_rows"],
                      "zero_cols": stage["jacobian_audit"]["zero_cols"],
                      "merit": stage["residual_check"]["merit"],
                      "rank_raw_1e-12": stage["jacobian_audit"]["singular_raw"]["ranks"]["1e-12"],
                      "rank_scaled_1e-12": stage["jacobian_audit"]["singular_scaled"]["ranks"]["1e-12"]},
                     ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
