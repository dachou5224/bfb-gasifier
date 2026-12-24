"""T49 可复现入口：默认只读审计；--mode replay 执行冻结快照 P0/P1 隔离回放；formal 未解锁。

ADR 0065 v2 已批准阶段 B/C；阶段 D 未解锁，本文件不调用 solve_case、不跑 precalculate、不启动全炉。
只读 `.scratch/t48/s16_coldstart/` 与 `.scratch/t48/s16_case.json`，不覆盖 T48 证据；v2 快照写 `.scratch/t49/v2_*`。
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
BASELINE = "72d9a4f86fec4ac2bf4b2ef9e3de41a34b768641"
NS = len(GAS_SPECIES); SI = {name: i for i, name in enumerate(GAS_SPECIES)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else "MISSING"


def _write(name, payload):
    HERE.mkdir(parents=True, exist_ok=True)
    path = HERE / name
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=1, default=float) + "\n", encoding="utf-8")
    tmp.replace(path)


def _load_ledger():
    return json.loads((HERE / "ledger.json").read_text()) if (HERE / "ledger.json").is_file() else {}


def _jsonable(v):
    if isinstance(v, np.ndarray): return v.tolist()
    if isinstance(v, (np.floating, np.integer)): return v.item()
    if isinstance(v, dict): return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)): return [_jsonable(x) for x in v]
    return v


def _write_scratch(name, payload):
    path = ROOT / ".scratch/t49" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_jsonable(payload), ensure_ascii=False, indent=1, default=str) + "\n", encoding="utf-8")


def _verify(stage):
    rows = [{"path": str((SNAP / n).relative_to(ROOT)), "sha256": sha(SNAP / n), "exists": (SNAP / n).is_file()} for n in SNAP_FILES]
    ev = json.loads((SNAP / "stage_c_run.json").read_text())
    inputs = []
    for row in ev["inputs"]:
        actual = sha(ROOT / row["path"])
        inputs.append({**row, "actual": actual, "status": "OK" if actual == row["expected"] else "MISMATCH"})
    case_actual = sha(CASE)
    base_case = json.loads((ROOT / "data/cases/vtt_pressurized.json").read_text())
    s16_case = json.loads(CASE.read_text())
    relaxed = json.loads(json.dumps(base_case))
    relaxed["shared"]["cell_heights"]["value"] = s16_case["shared"]["cell_heights"]["value"]
    only_heights = relaxed == s16_case and s16_case["shared"]["cell_heights"]["value"] == [0.075] * 16 + [0.14375] * 16
    ok = all(r["exists"] for r in rows) and all(r["status"] == "OK" for r in inputs) and case_actual == ev["s16_case_sha256"] and only_heights
    stage.update(evidence_snapshot={"files": rows, "stage_c_run_sha256": sha(SNAP / "stage_c_run.json")},
                 input_verification={"count": len(inputs), "all_ok": all(r["status"] == "OK" for r in inputs), "rows": inputs},
                 s16_case_copy={"path": str(CASE.relative_to(ROOT)), "sha256": case_actual, "expected": ev["s16_case_sha256"],
                                "matches_stage_c_run": case_actual == ev["s16_case_sha256"], "only_cell_heights_differs": only_heights},
                 t48_ledger_sha256=sha(T48_LEDGER), identity_ok=bool(ok))
    if not ok: raise SystemExit(2)


def _jac_check(J, names, y, scales, blocks, slots, residual, bottom=0.0):
    rn, cn = np.linalg.norm(J, axis=1), np.linalg.norm(J, axis=0)
    M = J * _column_scale(y, scales)[None, :] * _row_weights(len(slots), blocks)[:, None]
    s = np.linalg.svd(M, compute_uv=False)
    rank = lambda rel: int(np.sum(s > rel * s[0]))
    zero_rows = [{"index": int(i), "name": names[i]} for i in np.flatnonzero(rn == 0.0)]
    zero_cols = [{"index": int(i), "name": names[i]} for i in np.flatnonzero(cn == 0.0)]
    gas = [i for i, slot in enumerate(slots) if slot.kind == "gas_outflow"]
    unres = []
    for i in gas:
        step = _SQRT_EPS * _difference_basis(y[i], scales[i])
        own = abs(J[i, i]) * step
        ulp = float(np.spacing(abs(residual[i]))) if residual[i] != 0.0 else 0.0
        if not own > ulp:
            unres.append({"index": int(i), "name": names[i], "own_change": float(own), "ulp_F": ulp,
                          "row_norm": float(rn[i]), "col_norm": float(cn[i])})
    return {"available": True, "shape": list(J.shape), "finite": bool(np.isfinite(J).all()),
            "zero_rows": zero_rows, "zero_cols": zero_cols,
            "row_norm_min_max": [float(rn.min()), float(rn.max())], "col_norm_min_max": [float(cn.min()), float(cn.max())],
            "scaled_rank": {"1e-14": rank(1e-14), "1e-12": rank(1e-12), "1e-10": rank(1e-10), "1e-8": rank(1e-8)},
            "scaled_singular_min_max": [float(s[-1]), float(s[0])],
            "gas_own_unresolvable": unres, "gas_own_unresolvable_count": len(unres),
            "rn": rn, "cn": cn, "M_rank_1e-14": rank(1e-14)}


def _tar_rows(J, names, slots, residual, x, bottom, y, scales, rn, cn):
    out = []
    for i in sorted(i for i, s in enumerate(slots) if s.kind == "gas_outflow" and s.zone == "bed"
                    and s.balance_index == bottom and s.species in ("C6H6", "C10H8")):
        out.append({"index": int(i), "name": names[i], "x": float(x[i]), "residual": float(residual[i]),
                    "row_norm": float(rn[i]), "col_norm": float(cn[i]), "diag": float(J[i, i]),
                    "own_change": float(abs(J[i, i]) * _SQRT_EPS * _difference_basis(y[i], scales[i])),
                    "ulp_F": float(np.spacing(abs(residual[i]))) if residual[i] != 0 else 0.0})
    return out


def _audit():
    stage = {"mode": "audit", "status": "executed_read_only", "baseline": BASELINE, "formal_runs": 0,
             "production_precalc_new": 0,
             "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                             "platform": platform.platform(), "machine": platform.machine()}}
    _verify(stage)
    f = np.load(SNAP / "failure.npz", allow_pickle=True)
    x, y, F, J, scales = f["x"], f["y"], f["F"], f["J"], f["scales"]
    names = [str(v) for v in f["names"]]
    gas_idx, solid_idx, energy_idx = f["gas"], f["solid"], f["energy"]
    n_ref, m_ref, q_ref = float(f["n_dot_ref"]), float(f["m_dot_ref"]), float(f["q_dot_ref"])
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes())
    release = pickle.loads((SNAP / "release.pkl").read_bytes())
    run = json.loads((SNAP / "run.json").read_text())
    t48 = json.loads(T48_LEDGER.read_text())
    cold = t48["cold_start_reverification"]
    state = unpack_state(x, frozen); slots = unknown_slots(frozen)
    names_slots = [s.name for s in slots]; idx = {n: i for i, n in enumerate(names_slots)}
    ident = {"state_npz_equals_failure_x_bitwise": bool(np.array_equal(np.load(SNAP / "state.npz")["x"], x)),
             "failure_dx_empty": bool(np.asarray(f["dx"]).size == 0), "rounds": run["rounds"], "iterations": run["iterations"],
             "newton_history": run["diagnostics"]["rounds"][0]["newton"],
             "initial_loops": len(run["diagnostics"]["initial"]["loops"]),
             "initial_solid_residuals": [r["solid_residual"] for r in run["diagnostics"]["initial"]["loops"]],
             "initial_bed_char_sum": run["diagnostics"]["initial"]["loops"][-1]["bed_char_kg"],
             "state_bed_char_sum": float(state.bed_char_kg.sum()),
             "precalc_calls": len(cold["precalc_calls"]), "precalc_elapsed_s": [r["elapsed_s"] for r in cold["precalc_calls"]], "state_updated": False}
    ident["state_matches_initial_loop4"] = bool(abs(ident["state_bed_char_sum"] - ident["initial_bed_char_sum"]) < 1e-12)
    stage.update(run_fields={k: run.get(k) for k in ("status", "reason", "rounds", "iterations", "elapsed_s")},
                 slot_order={"count": len(slots), "first": names[0], "last": names[-1], "names_unique": len(set(names)) == len(names),
                             "counts": {"gas": int(gas_idx.size), "solid": int(solid_idx.size), "energy": int(energy_idx.size)}},
                 first_iteration_identity=ident)
    res = evaluate_residual(x, frozen, ledger=True)
    rnorm = np.array(F, dtype=float, copy=True); rnorm[gas_idx] /= n_ref; rnorm[solid_idx] /= m_ref; rnorm[energy_idx] /= q_ref
    transform = build_transform(slots, x, n_ref)
    stage["residual_check"] = {"evaluate_residual_bitwise_equals_failure_F": bool(np.array_equal(res.values, F)),
        "transform_from_x_max_abs_diff": float(np.max(np.abs(transform.from_x(x) - y))),
        "block_norms": {"gas": float(np.linalg.norm(rnorm[gas_idx])), "solid": float(np.linalg.norm(rnorm[solid_idx])), "energy": float(np.linalg.norm(rnorm[energy_idx]))},
        "merit": float(np.linalg.norm(rnorm)), "bottom_residual_normalized": run["diagnostics"]["rounds"][0]["newton"][0]["blocks"]["bottom"],
        "references": {"n_dot_ref": n_ref, "m_dot_ref": m_ref, "q_dot_ref": q_ref}}
    case = precalc._load(str(CASE), "1"); eq = precalc._equilibrium(case, False)
    t_init = precalc.initial_temperature_k(eq.temperature)
    kept = eq.total_mol_s * eq.primary_total / (eq.primary_total + eq.secondary_total)
    share_final = float(frozen.feed_to_suspension)
    sp_co = SI["CO"]
    share_init = float(state.bed_gas_mol_s[:, 0, sp_co].sum() / (case.n_bed * kept * eq.fractions["CO"]))
    flow0 = precalc._flows(case, precalc._blank_state(case, t_init), eq, True, t_init)
    flow_state = precalc._flows(case, state, eq, False, t_init)
    bottoms, tops = precalc._bounds(case)
    feed_full = precalc.feed_cell_index(float(case.physical.fuel_feed_height), bottoms, tops)
    yields_init = precalc._yield_at(case, t_init, None, None, [], 1, False)
    waf = float(case.fuel_kg_s) * (1.0 - float(case.physical.moisture_mass_fraction)) * (1.0 - float(case.physical.ash_mass_fraction_wf))
    tar_rows = np.zeros((bottoms.size, NS))
    for nm, per_kg in (("C6H6", yields_init.benzene_mol_per_kg), ("C10H8", yields_init.naphthalene_mol_per_kg)):
        tar_rows[: feed_full + 1, SI[nm]] = waf * float(per_kg)
    bed_tar, free_tar = tar_rows[case.n_free:], tar_rows[: case.n_free]
    bed_base = np.tile(precalc._scaled(eq.fractions, kept), (case.n_bed, 1))
    free_base = np.zeros((case.n_free, NS))
    idx_sec = precalc._secondary_index(case)
    for cell in range(case.n_free):
        free_base[cell] = precalc._scaled(eq.fractions, eq.total_mol_s if cell <= idx_sec else kept)
    stage["initial_construction_and_flows"] = {
        "t_ad_k": eq.temperature, "t_init_k": t_init, "y_ad": eq.fractions, "total_mol_s": eq.total_mol_s,
        "primary_total_mol_s": eq.primary_total, "secondary_total_mol_s": eq.secondary_total, "kept_mol_s": kept,
        "secondary_balance_index": idx_sec, "fuel_feed_full_index": feed_full, "share_initial_recovered": share_init,
        "share_final_frozen": share_final, "u0_initial_m_s": flow0.u0.tolist(), "u0_state_m_s": flow_state.u0.tolist(),
        "u0_max_abs_diff_m_s": float(np.max(np.abs(flow_state.u0 - flow0.u0))), "u0_max_rel_diff": float(np.max(np.abs((flow_state.u0 - flow0.u0) / flow0.u0))),
        "initial_gas_max_diff_vs_formula": {"bed_suspension": float(np.max(np.abs(state.bed_gas_mol_s[:, 0] - (bed_base + bed_tar) * share_init))),
            "bed_bubble": float(np.max(np.abs(state.bed_gas_mol_s[:, 1] - (bed_base + bed_tar) * (1 - share_init)))),
            "freeboard": float(np.max(np.abs(state.freeboard_gas_mol_s - (free_base + free_tar))))},
        "initial_tar": {"feed_full_index": feed_full, "cell_cutoff_index": feed_full,
                        "bed_nonzero_cells": np.flatnonzero(bed_tar.sum(axis=1) > 0).tolist(), "free_nonzero_cells": np.flatnonzero(free_tar.sum(axis=1) > 0).tolist(),
                        "bed_tar_sum": {nm: float(bed_tar[:, SI[nm]].sum()) for nm in ("C6H6", "C10H8")}, "free_tar_sum": {nm: float(free_tar[:, SI[nm]].sum()) for nm in ("C6H6", "C10H8")}},
        "zero_gas_slots": {"count": int(np.sum(x[gas_idx] == 0.0)), "species": sorted({names[i].split(".")[-1] for i in gas_idx if x[i] == 0.0})},
        "o2_min_per_zone_mol_s": {"bed_suspension": float(state.bed_gas_mol_s[:, 0, SI["O2"]].min()), "bed_bubble": float(state.bed_gas_mol_s[:, 1, SI["O2"]].min()), "freeboard": float(state.freeboard_gas_mol_s[:, SI["O2"]].min())}}
    pyro_b, pyro_f = precalc._pyro_flows(release, case.n_bed, case.n_free)
    stage["release_frozen_check"] = {
        "pyro_bed_equals_frozen_bitwise": bool(np.array_equal(pyro_b, frozen.pyro_bed_mol_s)), "pyro_free_equals_frozen_bitwise": bool(np.array_equal(pyro_f, frozen.pyro_freeboard_mol_s)),
        "char_gen_exact": bool(np.array_equal(release.char_kg_s[case.n_free:], frozen.char_gen_bed_kg_s) and np.array_equal(release.char_free_kg_s, frozen.char_gen_free_kg_s) and np.array_equal(release.char_hover_kg_s, frozen.char_gen_hover_kg_s)),
        "ash_gen_exact": bool(np.array_equal(release.ash_kg_s[case.n_free:], frozen.ash_gen_bed_kg_s) and np.array_equal(release.ash_free_kg_s, frozen.ash_gen_free_kg_s) and np.array_equal(release.ash_hover_kg_s, frozen.ash_gen_hover_kg_s)),
        "release_cells": int(release.water_kg_s.size), "release_bed_cells": case.n_bed, "release_free_cells": case.n_free,
        "bed_tar_release": {nm: pyro_b[:, SI[nm]].tolist() for nm in ("C6H6", "C10H8")}, "free_tar_release": {nm: pyro_f[:, SI[nm]].tolist() for nm in ("C6H6", "C10H8")}}
    susp, bub, free_out = state.bed_gas_mol_s[:, 0], state.bed_gas_mol_s[:, 1], state.freeboard_gas_mol_s
    below = lambda a: np.vstack([a[1:], np.zeros((1, a.shape[1]))])
    feed_s = np.zeros_like(susp); feed_s[-1] = frozen.primary_feed_mol_s * share_final
    feed_b = np.zeros_like(bub); feed_b[-1] = frozen.primary_feed_mol_s * (1 - share_final)
    feed_free = np.zeros_like(free_out); feed_free[-1] = susp[0] + bub[0]
    feed_free[frozen.secondary_balance_index] += frozen.secondary_feed_mol_s
    react_s, react_b, react_f = res.reaction_bed[:, 0], res.reaction_bed[:, 1], res.reaction_free
    exchange = res.gas_exchange_mol_s
    rec_s = feed_s + pyro_b + below(susp) + react_s - susp - exchange
    rec_b = feed_b + below(bub) + react_b - bub + exchange
    rec_f = feed_free + pyro_f + below(free_out) + react_f - free_out
    slots_out = []
    for cell in range(case.n_free):
        for sp, name in enumerate(GAS_SPECIES):
            i = idx[f"freeboard[b={cell},geo={case.n_free-1-cell}].gas_outflow.gas.{name}"]
            slots_out.append({"index": i, "zone": "freeboard", "cell": cell, "phase": "gas", "species": name, "initial_outflow": float(free_out[cell, sp]),
                "equilibrium_base": float(free_base[cell, sp]), "tar_extra": float(free_tar[cell, sp]), "feed_primary": 0.0,
                "feed_secondary": float(frozen.secondary_feed_mol_s[sp]) if cell == frozen.secondary_balance_index else 0.0,
                "bed_top_inflow": float(susp[0, sp] + bub[0, sp]) if cell == case.n_free - 1 else 0.0, "neighbor_in": float(below(free_out)[cell, sp]),
                "pyro": float(pyro_f[cell, sp]), "reaction": float(react_f[cell, sp]), "exchange_signed": 0.0, "residual": float(rec_f[cell, sp])})
    for cell in range(case.n_bed):
        for label, out, feed, rec, react, ex, base, tar in (("suspension", susp, feed_s, rec_s, react_s, -exchange, bed_base, bed_tar), ("bubble", bub, feed_b, rec_b, react_b, exchange, bed_base, bed_tar)):
            for sp, name in enumerate(GAS_SPECIES):
                i = idx[f"bed[b={cell},geo={case.n_bed-1-cell}].gas_outflow.{label}.{name}"]; fr = share_init if label == "suspension" else 1 - share_init
                slots_out.append({"index": i, "zone": "bed", "cell": cell, "phase": label, "species": name, "initial_outflow": float(out[cell, sp]),
                    "equilibrium_base": float(base[cell, sp] * fr), "tar_extra": float(tar[cell, sp] * fr), "feed_primary": float(feed[cell, sp]), "feed_secondary": 0.0,
                    "bed_top_inflow": 0.0, "neighbor_in": float(below(out)[cell, sp]), "pyro": float(pyro_b[cell, sp]) if label == "suspension" else 0.0,
                    "reaction": float(react[cell, sp]), "exchange_signed": float(ex[cell, sp]), "residual": float(rec[cell, sp])})
    species_totals = {}
    for sp, name in enumerate(GAS_SPECIES):
        species_totals[name] = {"primary": float(frozen.primary_feed_mol_s[sp]), "secondary": float(frozen.secondary_feed_mol_s[sp]),
            "pyro_bed": float(pyro_b[:, sp].sum()), "pyro_freeboard": float(pyro_f[:, sp].sum()), "reaction_bed_suspension": float(react_s[:, sp].sum()),
            "reaction_bed_bubble": float(react_b[:, sp].sum()), "reaction_freeboard": float(react_f[:, sp].sum()), "initial_out_bed_suspension": float(susp[:, sp].sum()),
            "initial_out_bed_bubble": float(bub[:, sp].sum()), "initial_out_freeboard": float(free_out[:, sp].sum()),
            "residual_sum": float(sum(it["residual"] for it in slots_out if it["species"] == name)),
            "equilibrium_base_sum": float(sum(it["equilibrium_base"] for it in slots_out if it["species"] == name)),
            "tar_extra_sum": float(sum(it["tar_extra"] for it in slots_out if it["species"] == name))}
    residual_sum = rec_s.sum(axis=0) + rec_b.sum(axis=0) + rec_f.sum(axis=0)
    expected_sum = (frozen.primary_feed_mol_s + frozen.secondary_feed_mol_s + pyro_b.sum(axis=0) + pyro_f.sum(axis=0)
                    + react_s.sum(axis=0) + react_b.sum(axis=0) + react_f.sum(axis=0) - free_out[0])
    recon = {"bed_suspension": 0.0, "bed_bubble": 0.0, "freeboard": 0.0}
    for cell in range(case.n_bed):
        for sp, name in enumerate(GAS_SPECIES):
            i_s = idx[f"bed[b={cell},geo={case.n_bed-1-cell}].gas_outflow.suspension.{name}"]; i_b = idx[f"bed[b={cell},geo={case.n_bed-1-cell}].gas_outflow.bubble.{name}"]
            recon["bed_suspension"] = max(recon["bed_suspension"], abs(float(rec_s[cell, sp] - F[i_s]))); recon["bed_bubble"] = max(recon["bed_bubble"], abs(float(rec_b[cell, sp] - F[i_b])))
    for cell in range(case.n_free):
        for sp, name in enumerate(GAS_SPECIES):
            recon["freeboard"] = max(recon["freeboard"], abs(float(rec_f[cell, sp] - F[idx[f"freeboard[b={cell},geo={case.n_free-1-cell}].gas_outflow.gas.{name}"]])))
    stage["gas_accounting"] = {"units": "mol/s", "species_order": list(GAS_SPECIES), "reconstruction_max_abs_diff_mol_s": recon,
        "exchange_pairing_max_abs_mol_s": float(np.max(np.abs(exchange))), "telescope_max_abs_diff_mol_s": float(np.max(np.abs(residual_sum - expected_sum))),
        "residual_sum_per_species_mol_s": {name: float(residual_sum[sp]) for sp, name in enumerate(GAS_SPECIES)}, "species_totals": species_totals, "slots": slots_out}
    rn0, cn0 = np.linalg.norm(J, axis=1), np.linalg.norm(J, axis=0); col_c = _column_scale(y, scales)
    row_r = np.ones(len(slots)); row_r[gas_idx] = 1 / n_ref; row_r[solid_idx] = 1 / m_ref; row_r[energy_idx] = 1 / q_ref
    M = J * col_c[None, :] * row_r[:, None]; s_raw = np.linalg.svd(J, compute_uv=False); s_scaled = np.linalg.svd(M, compute_uv=False)
    thresholds = (1e-14, 1e-12, 1e-10, 1e-8, 1e-6); rank_for = lambda s, rel: int(np.sum(s > rel * s[0]))
    s_raw_uv = np.linalg.svd(J, full_matrices=False)[1]; s_scaled_uv = np.linalg.svd(M, full_matrices=False)[1]
    mr, mc = np.linalg.norm(M, axis=1), np.linalg.norm(M, axis=0)
    stage["jacobian_audit"] = {"shape": list(J.shape), "all_finite": bool(np.isfinite(J).all()),
        "zero_rows": [{"index": int(i), "name": names[i]} for i in np.flatnonzero(rn0 == 0.0)], "zero_cols": [{"index": int(i), "name": names[i]} for i in np.flatnonzero(cn0 == 0.0)],
        "row_norm_raw": {"min": float(rn0.min()), "max": float(rn0.max()), "count_below_1e-12_rel": int(np.sum(rn0 < 1e-12 * rn0.max()))},
        "col_norm_raw": {"min": float(cn0.min()), "max": float(cn0.max()), "count_below_1e-12_rel": int(np.sum(cn0 < 1e-12 * cn0.max()))}, "scaled_matrix": "R*J*C (R=1/ref, C=max(|y|,s_y))",
        "row_norm_scaled": {"min_nonzero": float(mr[mr > 0].min()), "max": float(mr.max()), "count_below_1e-12_rel": int(np.sum(mr < 1e-12 * mr.max()))},
        "col_norm_scaled": {"min_nonzero": float(mc[mc > 0].min()), "max": float(mc.max()), "count_below_1e-12_rel": int(np.sum(mc < 1e-12 * mc.max()))},
        "singular_raw": {"max": float(s_raw[0]), "min": float(s_raw[-1]), "ranks": {str(t): rank_for(s_raw, t) for t in thresholds}, "uv_driver": {"min": float(s_raw_uv[-1]), "max": float(s_raw_uv[0]), "ranks": {str(t): rank_for(s_raw_uv, t) for t in thresholds}}},
        "singular_scaled": {"max": float(s_scaled[0]), "min": float(s_scaled[-1]), "ranks": {str(t): rank_for(s_scaled, t) for t in thresholds}, "uv_driver": {"min": float(s_scaled_uv[-1]), "max": float(s_scaled_uv[0]), "ranks": {str(t): rank_for(s_scaled_uv, t) for t in thresholds}}},
        "t48_ledger_reported": {k: cold["result"]["failure_npz"].get(k) for k in ("J_shape", "cond", "rank_at_1e-12", "min_singular_value", "max_singular_value")},
        "reproducibility_note": "零行 row 1010 使 J 精确奇异；SVD 尾部对 LAPACK 路径敏感；T48 账本 max/min/cond 与 compute_uv=False 一致，rank(1e-12)=946 两路径一致；scaled 矩阵 rank(1e-12)=1028。秩亏不等于缺方程数。"}
    stats = []
    for it in slots_out:
        i, slot = it["index"], slots[it["index"]]
        step = _SQRT_EPS * _difference_basis(y[i], scales[i])
        if i in set(transform.log.tolist()):
            dx = float(x[i] * np.expm1(step))
        elif i in set(transform.power.tolist()):
            order = transform.order[list(transform.power).index(i)]
            dx = float((abs(x[i] ** order + step)) ** (1.0 / order) - x[i])
        else:
            dx = float(step)
        own = float(abs(J[i, i]) * step); ulp = float(np.spacing(abs(F[i]))) if F[i] != 0.0 else 0.0
        stats.append({**{k: it[k] for k in ("index", "zone", "cell", "phase", "species")}, "name": slot.name,
                      "x": float(x[i]), "y": float(y[i]), "F": float(F[i]), "F_norm": float(rnorm[i]),
                      "step_y": float(step), "delta_x": dx, "own_change": own, "ulp_F": ulp, "own_resolvable": bool(own > ulp),
                      "diag": float(J[i, i]), "row_norm_raw": float(rn0[i]), "col_norm_raw": float(cn0[i]),
                      "col_nonzero_count": int(np.count_nonzero(J[:, i]))})
    stage["gas_accounting"]["slot_stats"] = stats
    by = {s["index"]: s for s in stats}
    stage["regression_row_1010"] = {"index": 1010, "name": names[1010], "x": float(x[1010]), "y": float(y[1010]),
        "F_raw": float(F[1010]), "F_norm": float(rnorm[1010]), "row_norm": float(rn0[1010]), "col_norm": float(cn0[1010]),
        "diag": float(J[1010, 1010]), "own_change": by[1010]["own_change"], "ulp_F": by[1010]["ulp_F"],
        "own_resolvable": by[1010]["own_resolvable"], "suspension_source_pyro": float(pyro_b[15, SI["C10H8"]]),
        "release_bed15_C10H8": float(release.naphthalene_mol_s[case.n_free + 15]),
        "release_bed14_C10H8": float(release.naphthalene_mol_s[case.n_free + 14])}
    stage["stage_gate"] = {"answer_sheet": "approved", "adr_0065": "accepted_v2",
                           "stage_B": "authorized", "stage_C": "authorized", "stage_D_formal": False}
    return stage


def _replay():
    t0 = time.monotonic()
    f = np.load(SNAP / "failure.npz", allow_pickle=True)
    n_ref, m_ref, q_ref = float(f["n_dot_ref"]), float(f["m_dot_ref"]), float(f["q_dot_ref"])
    run = json.loads((SNAP / "run.json").read_text())
    frozen = pickle.loads((SNAP / "frozen.pkl").read_bytes())
    release = pickle.loads((SNAP / "release.pkl").read_bytes())
    old_x = np.load(SNAP / "state.npz")["x"]
    old = unpack_state(old_x, frozen)
    slots = unknown_slots(frozen); names = [s.name for s in slots]; idx = {n: i for i, n in enumerate(names)}
    config = SolverConfig(); blocks = driver._blocks(frozen, n_ref, m_ref, q_ref)
    m_tot = float(frozen.geometric_mass_kg.sum()); layout = jacobian_layout(slots, frozen)
    evalx = lambda trial: evaluate_residual(trial, frozen).values
    bottom_norm = float(run["diagnostics"]["rounds"][0]["newton"][0]["blocks"]["bottom"])
    deadline = lambda: time.monotonic() - t0 > 3000.0
    # ---- P0：未修改 T48 原始状态上的生产首轮入口复现 ----
    tr0 = build_transform(slots, old_x, n_ref)
    rule0 = build_rule(slots, frozen, tr0, tau=config.stock_roundoff_relative * m_tot,
                       tau_n=config.stock_roundoff_relative * n_ref)
    sc0 = tr0.scaled(driver._scales(frozen, n_ref, m_tot))
    j0 = {"iterations": [], "failure_path": str(ROOT / ".scratch/t49/v2_p0_failure.npz"), "blocks": blocks,
          "jacobian_layout": layout, "names": names, "explain": rule0.explain, "bottom_norm": bottom_norm}
    tp0 = time.monotonic()
    out0 = damped_newton(old_x, evalx, sc0, lambda r, b=blocks: inner_met(r, b, config.residual_tolerance),
                         rule0.trial, lambda r, b=blocks: normalized_merit(r, b), config, deadline=deadline,
                         journal=j0, blocks=blocks, jacobian_layout=layout, verify_jacobian=True,
                         transform=tr0, final_check=rule0.final, project=False)
    dt_p0 = time.monotonic() - tp0
    p0_path = ROOT / ".scratch/t49/v2_p0_failure.npz"
    J0 = np.load(p0_path)["J"]
    y0_0 = tr0.from_x(old_x)
    c0 = _jac_check(J0, names, y0_0, sc0, blocks, slots, evaluate_residual(tr0.to_x(y0_0), frozen).values)
    sraw0 = np.linalg.svd(J0, compute_uv=False)
    p0 = {"status": out0.status, "reason": out0.reason, "iterations": int(out0.iterations), "elapsed_s": dt_p0,
          "trials": int(sum(len(e.get("trials") or []) for e in j0["iterations"])),
          "jacobian_verify": j0.get("jacobian_verified"),
          "zero_rows": c0["zero_rows"], "zero_cols": c0["zero_cols"],
          "rank_raw_1e-12": int(np.sum(sraw0 > 1e-12 * sraw0[0])), "raw_singular_min_max": [float(sraw0[-1]), float(sraw0[0])],
          "scaled_rank_1e-12": c0["scaled_rank"]["1e-12"], "scaled_rank_1e-14": c0["scaled_rank"]["1e-14"],
          "scaled_singular_min_max": c0["scaled_singular_min_max"],
          "row_1010": _tar_rows(J0, names, slots, evaluate_residual(tr0.to_x(y0_0), frozen).values, old_x,
                                15, y0_0, sc0, c0["rn"], c0["cn"])[1],
          "failure_snapshot": str(p0_path.relative_to(ROOT))}
    # ---- P1：v2 新初值（平衡基底 + 内部释放输运下界） ----
    case = precalc._load(str(CASE), "1"); eq = precalc._equilibrium(case, False)
    t_init = precalc.initial_temperature_k(eq.temperature)
    flow0 = precalc._flows(case, precalc._blank_state(case, t_init), eq, True, t_init)
    share = float(frozen.feed_to_suspension)
    base_bed = np.stack([flow0.bed_mol_s * share, flow0.bed_mol_s * (1.0 - share)], axis=1)
    base_free = flow0.free_mol_s
    q_bed, q_free = precalc._release_cumulative(frozen)
    bed, free = precalc.cold_start_gas(base_bed, base_free, frozen)
    state1 = replace(old, bed_gas_mol_s=bed, freeboard_gas_mol_s=free)
    x1 = pack_state(state1, frozen)
    other = ("bed_temperature_k", "freeboard_temperature_k", "bed_char_kg", "freeboard_char_free_kg",
             "freeboard_char_hover_kg", "freeboard_ash_free_kg", "freeboard_ash_hover_kg")
    only_gas = all(np.array_equal(getattr(state1, n), getattr(old, n)) for n in other) and not np.array_equal(x1, old_x)
    evidence = {"frozen_sha256": sha(SNAP / "frozen.pkl"), "release_sha256": sha(SNAP / "release.pkl"),
                "state_sha256": sha(SNAP / "state.npz"), "failure_sha256": sha(SNAP / "failure.npz"),
                "gas_only_replaced": bool(only_gas), "frozen_fields_untouched": frozen.n_bed == 16 and frozen.n_freeboard == 16,
                "masks_unchanged": bool(frozen.hover.shape == (16, 7) and frozen.free_absent.shape == (16, 7)),
                "release_cells": int(release.water_kg_s.size)}
    # 主导物种诊断：N_eq 与 Q_cum 逐物种比较
    dom = {}
    for sp, name in enumerate(GAS_SPECIES):
        eq_t = float(base_bed[:, :, sp].sum() + base_free[:, sp].sum())
        q_t = float(q_bed[:, :, sp].sum() + q_free[:, sp].sum())
        eq_slots = np.concatenate([base_bed[:, :, sp].ravel(), base_free[:, sp]])
        q_slots = np.concatenate([q_bed[:, :, sp].ravel(), q_free[:, sp]])
        dom[name] = {"eq_total": eq_t, "q_total": q_t, "winner": "eq" if eq_t >= q_t else "q",
                     "eq_dominant_slots": int(np.sum(eq_slots >= q_slots)), "q_dominant_slots": int(np.sum(q_slots > eq_slots))}
    # 滞后与床底 O2
    flow_old = precalc._flows(case, old, eq, False, t_init)
    flow_new = precalc._flows(case, state1, eq, False, t_init)
    bottom = case.n_bed - 1; o2 = SI["O2"]
    lag = {"u0_old_state_m_s": flow_old.u0.tolist(), "u0_new_state_m_s": flow_new.u0.tolist(),
           "u0_bottom_old_new_m_s": [float(flow_old.u0[bottom]), float(flow_new.u0[bottom])],
           "u0_max_relative_diff_all_bed": float(np.max(np.abs((flow_new.u0 - flow_old.u0) / flow_old.u0))),
           "bed_bottom_total_mol_s": {"old_state": float(old.bed_gas_mol_s[bottom].sum()),
                                       "new_state": float(state1.bed_gas_mol_s[bottom].sum()),
                                       "relative_diff": float((state1.bed_gas_mol_s[bottom].sum() - old.bed_gas_mol_s[bottom].sum()) / old.bed_gas_mol_s[bottom].sum())},
           "frozen_feed_to_suspension": share, "frozen_k_bd_per_s": frozen.k_bd_per_s.tolist(),
           "note": "冻结量 u0/k_bd 由旧临时气预计算得到；v2 只替换状态气相，不重算冻结量（ADR 0065 §6）。"}
    bottom_o2 = {"suspension_mol_s": float(bed[bottom, 0, o2]), "bubble_mol_s": float(bed[bottom, 1, o2]),
                 "suspension_mole_fraction": float(bed[bottom, 0, o2] / bed[bottom, 0].sum()),
                 "bubble_mole_fraction": float(bed[bottom, 1, o2] / bed[bottom, 1].sum()),
                 "concentration_mol_m3": float(bed[bottom, 0, o2] / bed[bottom, 0].sum() * float(frozen.bed_pressure_pa[bottom]) / (8.314 * float(old.bed_temperature_k[bottom]))),
                 "old_t48_outflow_mol_s": [float(old.bed_gas_mol_s[bottom, 0, o2]), float(old.bed_gas_mol_s[bottom, 1, o2])],
                 "old_t48_normalized_residual": {f"bed[b={bottom},geo=0].gas_outflow.suspension.O2": float(f["F"][idx[f"bed[b={bottom},geo=0].gas_outflow.suspension.O2"]] / n_ref),
                                                 f"bed[b={bottom},geo=0].gas_outflow.bubble.O2": float(f["F"][idx[f"bed[b={bottom},geo=0].gas_outflow.bubble.O2"]] / n_ref)}}
    # 起点残差与雅可比
    tr1 = build_transform(slots, x1, n_ref)
    rule1 = build_rule(slots, frozen, tr1, tau=config.stock_roundoff_relative * m_tot,
                       tau_n=config.stock_roundoff_relative * n_ref)
    sc1 = tr1.scaled(driver._scales(frozen, n_ref, m_tot))
    y1 = tr1.from_x(x1); x1r = tr1.to_x(y1)
    residual1 = evalx(x1r)
    blk1 = block_ratios(residual1, blocks)
    merit1 = float(normalized_merit(residual1, blocks))
    jac_t = time.monotonic()
    J1 = _jacobian(y1, residual1, evalx, sc1, rule1.trial, transform=tr1)
    c1 = _jac_check(J1, names, y1, sc1, blocks, slots, residual1)
    tar1 = _tar_rows(J1, names, slots, residual1, x1, bottom, y1, sc1, c1["rn"], c1["cn"])
    p0_start = {"start_x_max_abs_diff_vs_x1": float(np.max(np.abs(x1r - x1))),
                "blocks": blk1, "merit": merit1, "bottom": bottom_norm,
                "dominance": dom, "lag": lag, "bottom_o2": bottom_o2,
                "jacobian": {k: v for k, v in c1.items() if k not in ("rn", "cn")},
                "jacobian_elapsed_s": time.monotonic() - jac_t,
                "bottom_tar_slots": tar1}
    p0_start["jacobian"]["row_1010"] = tar1[1] if len(tar1) > 1 else None
    # P1：生产首轮内层 damped_newton（未修改求解器）
    j1 = {"iterations": [], "failure_path": str(ROOT / ".scratch/t49/v2_p1_failure.npz"), "blocks": blocks,
          "jacobian_layout": layout, "names": names, "explain": rule1.explain, "bottom_norm": bottom_norm}
    tp1 = time.monotonic()
    try:
        out1 = damped_newton(x1, evalx, sc1, lambda r, b=blocks: inner_met(r, b, config.residual_tolerance),
                             rule1.trial, lambda r, b=blocks: normalized_merit(r, b), config, deadline=deadline,
                             journal=j1, blocks=blocks, jacobian_layout=layout, verify_jacobian=True,
                             transform=tr1, final_check=rule1.final, project=False)
        err = None
    except Exception as exc:
        out1 = None; err = f"{type(exc).__name__}: {exc}\n{traceback.format_exc()}"
    dt_p1 = time.monotonic() - tp1
    steps = []
    for e in j1.get("iterations", []):
        trials = e.get("trials") or []
        acc = next((t for t in trials if t.get("accepted")), None)
        reasons = {}
        for t in trials:
            k = (t.get("reason") or "").split("（")[0]
            reasons[k] = reasons.get(k, 0) + 1
        steps.append({"iteration": e.get("iteration"), "merit": e.get("merit"), "blocks": e.get("blocks"),
                      "jacobian_ok": e.get("jacobian_ok"), "step": e.get("step"),
                      "accepted_i": None if acc is None else acc.get("i"),
                      "accepted_step": None if acc is None else acc.get("step"),
                      "accepted_merit": None if acc is None else acc.get("merit"),
                      "trials": len(trials), "rejection_reasons": reasons,
                      "projected": e.get("projected"), "overshoot": e.get("overshoot")})
    p1 = {"status": "EXCEPTION" if out1 is None else out1.status,
          "reason": err if out1 is None else out1.reason,
          "iterations": 0 if out1 is None else int(out1.iterations),
          "merit": None if out1 is None or out1.merit is None else float(out1.merit),
          "elapsed_s": dt_p1, "steps": steps, "project_used": False, "verify_jacobian": True,
          "jacobian_verify": j1.get("jacobian_verified"), "jacobian_stats": j1.get("jacobian"),
          "jacobian_mismatch": j1.get("jacobian_mismatch"), "final_check": j1.get("final_check")}
    if out1 is not None and out1.x is not None:
        try:
            fr = evalx(out1.x); detail = rule1.final(out1.x); fs = unpack_state(out1.x, frozen)
            p1["final"] = {"blocks": block_ratios(fr, blocks), "merit": float(normalized_merit(fr, blocks)),
                           "residual_finite": bool(np.isfinite(fr).all()),
                           "temperatures_positive": bool(np.all(fs.bed_temperature_k > 0.0) and np.all(fs.freeboard_temperature_k > 0.0)),
                           "rule_final_ok": bool(detail.get("ok")), "rule_final_message": detail.get("message")}
            np.savez(ROOT / ".scratch/t49/v2_p1_final_state.npz", x=out1.x, y=tr1.from_x(out1.x))
        except Exception as exc:
            p1["final"] = {"evaluation_error": f"{type(exc).__name__}: {exc}"}
    fail_path = ROOT / ".scratch/t49/v2_p1_failure.npz"
    if out1 is not None and out1.status != "CONVERGED" and out1.x is not None and not fail_path.is_file():
        np.savez(fail_path, x=out1.x, y=tr1.from_x(out1.x), F=evalx(out1.x))
    if out1 is None or out1.status != "CONVERGED":
        np.savez(ROOT / ".scratch/t49/v2_p1_state.npz", x=x1, y=y1)
        _write_scratch("v2_p1_diagnostic.json", {"P0": p0_start, "P1": p1, "P0_original": p0})
    p1["failure_snapshot"] = {"path": str(fail_path.relative_to(ROOT)), "exists": fail_path.is_file()}
    _write_scratch("v2_p1_journal.json", {k: v for k, v in j1.items() if k not in ("blocks", "jacobian_layout", "explain")} | {"names": names})
    elapsed = time.monotonic() - t0
    status = "executed_v2_converged" if out1 is not None and out1.status == "CONVERGED" else "executed_v2_failed_stop"
    return {"schema": "v2", "mode": "replay", "status": status, "formal_runs": 0, "production_precalc_new": 0,
            "elapsed_s": elapsed, "evidence": evidence, "P0": p0, "P0_new_initial": p0_start, "P1": p1,
            "verification_levels": {
                "stage_C_isolated_replay": "本回放只在 T48 冻结快照上隔离验证初值与首轮内层牛顿（不调用 solve_case / precalculate；未刷新外层；不是正式起点）",
                "stage_D_full_cold_start": "正式冷启动全炉求解与终态核验，未解锁、未执行；结果与阶段 C 不可互替"}}


def main():
    parser = argparse.ArgumentParser(description="T49 可复现入口（默认只读审计）")
    parser.add_argument("--mode", choices=("audit", "replay", "c2-replay", "formal"), default="audit")
    parser.add_argument("--stage", choices=("d1", "d2", "d3"), default=None)
    args = parser.parse_args()
    if args.mode == "formal":
        # 阶段 D 已于 2026-12-23 批准（ADR 0066）；仍须显式 --stage，默认不启动全炉。
        if args.stage is None:
            print("formal 须显式指定 --stage d1|d2|d3；D2/D3 各至多 1 次。", file=sys.stderr)
            raise SystemExit(2)
        if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
        import d_formal
        raise SystemExit(d_formal.d1() if args.stage == "d1" else d_formal.solve(args.stage))
    if args.mode == "c2-replay":
        if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
        from c2_replay import run_replay
        run_replay(); return
    stage_a = _audit()
    old = _load_ledger()
    if args.mode == "replay":
        stage_c = _replay()
        v1 = old.get("stage_C") if old.get("stage_C") and old.get("stage_C", {}).get("schema") != "v2" else old.get("stage_C_v1")
        ledger = {"task": "T49-gas-initialization-release-consistency",
                  "branch": "task/T49-gas-initialization-release-consistency", "baseline": BASELINE,
                  "stage_A": stage_a, "stage_B": {"status": "executed_approved_phase_b_v2",
                     "files": ["hamel/solver/precalc.py", "hamel/solver/initial.py"],
                     "tests": "tests/test_t49_cold_start_gas.py",
                     "rule": "ADR 0065 v2: N_eq + internal release transport lower bound via elementwise max"},
                  "stage_C_v1": v1, "stage_C": stage_c,
                  "stage_D": {"status": "not_started_phase_D_not_unlocked"},
                  "formal_runs": 0, "production_precalc_new": 0}
        _write("ledger.json", ledger)
        print(json.dumps({"replay": stage_c["status"], "P0_status": stage_c["P0"]["status"],
                          "P0_zero_rows": [x["index"] for x in stage_c["P0"]["zero_rows"]],
                          "P0_rank_raw_1e-12": stage_c["P0"]["rank_raw_1e-12"],
                          "P0_rank_scaled_1e-12": stage_c["P0"]["scaled_rank_1e-12"],
                          "P1_status": stage_c["P1"]["status"], "P1_iterations": stage_c["P1"]["iterations"],
                          "P1_elapsed_s": stage_c["P1"]["elapsed_s"], "elapsed_s": stage_c["elapsed_s"]},
                         ensure_ascii=False, indent=1))
        return
    ledger = {"task": "T49-gas-initialization-release-consistency",
              "branch": "task/T49-gas-initialization-release-consistency", "baseline": BASELINE,
              "stage_A": stage_a,
              "stage_B": old.get("stage_B", {"status": "not_started"}),
              "stage_C_v1": old.get("stage_C_v1"), "stage_C": old.get("stage_C", {"status": "not_started"}),
              "stage_D": {"status": "not_started_phase_D_not_unlocked"},
              "formal_runs": 0, "production_precalc_new": 0}
    _write("ledger.json", ledger)
    print(json.dumps({"audit": "ok", "zero_rows": stage_a["jacobian_audit"]["zero_rows"],
                      "zero_cols": stage_a["jacobian_audit"]["zero_cols"],
                      "merit": stage_a["residual_check"]["merit"],
                      "rank_raw_1e-12": stage_a["jacobian_audit"]["singular_raw"]["ranks"]["1e-12"],
                      "rank_scaled_1e-12": stage_a["jacobian_audit"]["singular_scaled"]["ranks"]["1e-12"]},
                     ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
