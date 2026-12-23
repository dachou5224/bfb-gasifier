# -*- coding: utf-8 -*-
"""T49 C2-2/3/4 离线只读分析与出图：只读 .scratch/t49/c2/ 快照、T48 冻结量与 T31/T40 历史 run.json；不调用 solve_case/precalculate，不改 hamel/。"""
from __future__ import annotations
import json, pickle, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig
from hamel.properties import gas_constant_j_mol_k
from hamel.properties.data import GAS_SPECIES
from hamel.solver.newton import _SQRT_EPS, _at, build_rule, build_transform
from hamel.solver.residual import evaluate_residual
from hamel.solver.vector import unknown_slots, unpack_state
from run_t49 import SNAP, _jsonable
C2 = ROOT / ".scratch/t49/c2"; OUT = ROOT / ".scratch/t49/c2/analysis"; SI = {n: i for i, n in enumerate(GAS_SPECIES)}
M = json.loads((C2 / "manifest.json").read_text()); NAMES = M["names"]; BLK = M["blocks"]; REFS = M["refs"]; LOG = set(M["transform"]["log"])
W = np.ones(len(NAMES))
for b, r in zip(("gas", "solid", "energy"), REFS): W[BLK[b]] = 1.0 / r
FROZEN = pickle.loads((SNAP / "frozen.pkl").read_bytes()); SLOTS = unknown_slots(FROZEN); RGAS = gas_constant_j_mol_k()
CFG = SolverConfig(); MTOT = float(FROZEN.geometric_mass_kg.sum()); NREF = REFS[0]
REP = (1, 20, 60, 100, 180, 186, 200, 225, 230, 240, 246); CELLS = (15, 14, 13, 7, 0); FREES = (13, 12)
def region(n):
    for r in ("bed[b=15", "bed[b=14", "freeboard[b=13", "freeboard[b=12"):
        if n.startswith(r): return r.split("[")[0] + n.split("[")[1].split(",")[0]
    return "bed_other" if n.startswith("bed") else "free_other"
REG = np.array([region(n) for n in NAMES]); BED1514 = np.isin(REG, ("bedb=15", "bedb=14"))
def blk_of(i): return "gas" if i in BLK["gas"] else "solid" if i in BLK["solid"] else "energy"
def snap(it):
    z = np.load(C2 / f"snap_{it:03d}.npz", allow_pickle=True); return z, json.loads(str(z["meta"]))
def phi(F): return 0.5 * float(np.sum((W * F) ** 2))
def safe_eval(x):
    try: return evaluate_residual(x, FROZEN).values
    except Exception: return None
def tools(x):
    tr = build_transform(SLOTS, x, NREF); rule = build_rule(SLOTS, FROZEN, tr, tau=CFG.stock_roundoff_relative * MTOT, tau_n=CFG.stock_roundoff_relative * NREF)
    return tr, rule
def dxdy_of(x, y, tr):
    d = np.ones_like(x); d[tr.log] = x[tr.log]
    for k, n in zip(tr.power, tr.order): d[k] = (1.0 / n) * y[k] ** (1.0 / n - 1.0)
    return d

def c2_3(it):
    """四类步的 rho(alpha)、逐方程 dPhi、区域/块净贡献与单点反事实。"""
    z, meta = snap(it); F, J, d, y, x = z["F"], z["J"], z["delta"], z["y"], z["x"]; trials = meta["trials"]; p0 = phi(F)
    rows = []
    for k, t in enumerate(trials):
        a = t["step"]; rec = {"i": t["i"], "alpha": a, "status": t["status"], "reason": t["reason"], "accepted": t["accepted"]}
        if t["status"] == "ok":
            Ft = z["trial_residuals"][k]; Fp = F + a * (J @ d); pred = p0 - phi(Fp); act = p0 - phi(Ft); dphi = 0.5 * ((W * Ft) ** 2 - (W * F) ** 2)
            worse = float(dphi[dphi > 0].sum()); pos = np.flatnonzero(dphi > 0.0); top = pos[np.argsort(-dphi[pos])][:10]  # 前 10 只取实际恶化方程，不足 10 个不补入改善方程
            neg_net = float(-dphi[dphi < 0].sum()); rnet = {r: float(dphi[REG == r].sum()) for r in sorted(set(REG))}
            rec.update(merit=t["merit"], phi_pred_drop=pred, phi_act_drop=act, rho=None if pred <= max(1e-14 * p0, 1e-300) else act / pred,
                       dphi_sum_check=abs(float(dphi.sum()) - (phi(Ft) - p0)), worsen_sum=worse, net=float(dphi.sum()), n_worsening=int(pos.size),
                       top10_bed1514=int(sum(BED1514[i] for i in top)), top10_count=int(top.size), bed1514_worsen_share=None if worse <= 0 else float(dphi[BED1514 & (dphi > 0)].sum() / worse),
                       bed1514_net_share_of_improvement=None if neg_net <= 0 else float(-dphi[BED1514 & (dphi < 0)].sum() / neg_net),
                       region_net=rnet, region_net_share={r: (None if dphi.sum() == 0 else v / float(dphi.sum())) for r, v in rnet.items()}, block_net={b: float(dphi[BLK[b]].sum()) for b in ("gas", "solid", "energy")},
                       top_worse=[(NAMES[i], float(dphi[i]), float(F[i]), float(Ft[i])) for i in top],
                       top_better=[(NAMES[i], float(dphi[i])) for i in np.argsort(dphi)[:10] if dphi[i] < 0])
        rows.append(rec)
    feas = [k for k, t in enumerate(trials) if t["status"] == "ok"]; acc = next((k for k, t in enumerate(trials) if t["accepted"]), None)
    kinds = {"full": 0, "first_feasible": feas[0] if feas else None, "pre_accept": None if acc in (None, 0) else acc - 1, "accepted": acc}
    tr, rule = tools(x); bed15 = np.array([n.startswith("bed[b=15") for n in NAMES]); gas = np.array([".gas_outflow." in n for n in NAMES]); temp = np.array([n.endswith(".temperature") for n in NAMES])
    cf = {}
    for lab in ("first_feasible", "accepted"):
        k = kinds[lab]
        if k is None or trials[k]["status"] != "ok": continue
        a = trials[k]["step"]; out = {}
        for nm, mask in (("bed15_only", bed15), ("non_bed15", ~bed15), ("gas_only", gas), ("temp_only", temp)):
            dd = np.where(mask, d, 0.0); v, st, rs = _at(y + a * dd, lambda xx: evaluate_residual(xx, FROZEN).values, rule.trial, tr)
            pred = p0 - phi(F + a * (J @ dd)); out[nm] = {"status": st, "reason": rs, "pred_drop": pred}
            if st == "ok": act = p0 - phi(v); out[nm].update(merit=float(np.linalg.norm(W * v)), act_drop=act, rho=None if pred <= max(1e-14 * p0, 1e-300) else act / pred)
        xp = x + a * dxdy_of(x, y, tr) * d; vp = safe_eval(xp) if np.all(xp[gas] >= 0.0) else None
        out["physical_linear_path"] = {"evaluable": vp is not None, "min_gas": float(xp[gas].min()), "merit": None if vp is None else float(np.linalg.norm(W * vp)),
                                       "transformed_merit": trials[k]["merit"]}
        cf[lab] = {"alpha": a, **out}
    dmax = int(np.argmax(np.abs(d)))
    return {"iteration": it, "merit_before": meta["merit_before"], "phi": p0, "linear_solve_rel": float(np.abs(J @ d + F).max() / np.abs(F).max()),
            "max_delta": {"name": NAMES[dmax], "value": float(d[dmax])}, "kinds": kinds, "trials": rows, "counterfactual": cf,
            "rejects": [(t["i"], t["reason"]) for t in trials if t["status"] != "ok"]}

def timescales(x):
    r = evaluate_residual(x, FROZEN, ledger=True); st = unpack_state(x, FROZEN); out = []
    def one(tag, N, T, P, V, net, exch, ledger_sel):
        hold = P * V / (RGAS * T); tau_tr = hold / N.sum(); rec = {"cell": tag, "T_k": float(T), "N_total_mol_s": float(N.sum()), "holdup_mol": float(hold), "tau_transport_s": float(tau_tr)}
        if exch is not None:  # tau_exchange_s：净交换通量时间尺度；tau_exchange_relax_s：固定存量与 k_bd 下两相浓度差的松弛时间 [k_bd V_bx (1/V_s + 1/V_b)]^-1
            tot = float(np.abs(exch).sum()); b_ = int(tag[3:].split(".")[0]); kex = FROZEN.k_bd_per_s[b_] * FROZEN.v_bubble_exchange_m3[b_]
            rec.update(exchange_mol_s=tot, tau_exchange_s=None if tot <= 0 else float(hold / tot), tau_exchange_relax_s=None if kex <= 0 else float(1.0 / (kex * (1.0 / FROZEN.v_suspension_m3[b_] + 1.0 / FROZEN.v_bubble_m3[b_]))))
        for sp in ("O2", "H2", "CO", "H2O", "CO2", "CH4", "C6H6", "C10H8"):
            j = SI[sp]; rate = abs(float(net[j])); hj = hold * N[j] / N.sum(); rec[f"Da_{sp}"] = None if rate <= 0 else float(tau_tr / (hj / rate)); rec[f"net_{sp}"] = float(net[j])
        by = {}
        for e in ledger_sel:
            for sp, q in e["q"].items(): by.setdefault(e["reaction"], {}).setdefault(sp, 0.0); by[e["reaction"]][sp] += q
        rec["O2_by_reaction"] = {k: v.get("O2", 0.0) for k, v in by.items() if abs(v.get("O2", 0.0)) > 0}
        rec["H2_by_reaction"] = {k: v.get("H2", 0.0) for k, v in by.items() if abs(v.get("H2", 0.0)) > 0}
        return rec
    for b in CELLS:
        for p, ph in ((0, "suspension"), (1, "bubble")):
            V = FROZEN.v_suspension_m3[b] if p == 0 else FROZEN.v_bubble_m3[b]
            out.append(one(f"bed{b}.{ph[:3]}", st.bed_gas_mol_s[b, p], st.bed_temperature_k[b], FROZEN.bed_pressure_pa[b], V, r.reaction_bed[b, p], r.gas_exchange_mol_s[b],
                           [e for e in r.ledger if e["zone"] == "bed" and e["cell"] == b and e["phase"] == ph]))
    for b in FREES:
        out.append(one(f"free{b}", st.freeboard_gas_mol_s[b], st.freeboard_temperature_k[b], FROZEN.freeboard_pressure_pa[b], FROZEN.v_freeboard_m3[b], r.reaction_free[b], None,
                       [e for e in r.ledger if e["zone"] == "freeboard" and e["cell"] == b]))
    return out

def jac_audit(it):
    z, meta = snap(it); J, y, x, F, d = z["J"], z["y"], z["x"], z["F"], z["delta"]; tr, _ = tools(x); dxdy = dxdy_of(x, y, tr); Jx = J / dxdy[None, :]
    S = np.linalg.svd(J * z["col_scale"][None, :] * z["row_scale"][:, None], compute_uv=False); Sr = np.linalg.svd(J, compute_uv=False)
    U, _, Vt = np.linalg.svd(J * z["col_scale"][None, :] * z["row_scale"][:, None]); v = Vt[-1]; u = U[:, -1]
    gas = np.array(BLK["gas"]); bedgas = np.array([k for k in gas if NAMES[k].startswith("bed")]); temp = np.array([i for i, n in enumerate(NAMES) if n.endswith(".temperature")])
    # 解析输运/交换块（物理坐标，仅气相行×气相列）；输运：自身 −1、下方同相来流 +1、自由空间底格 ← 床顶两相 +1
    idx = {(s.zone, s.balance_index, s.phase, s.species): s.index for s in SLOTS if s.kind == "gas_outflow"}
    Jt = np.zeros_like(J); Je = np.zeros_like(J); st = unpack_state(x, FROZEN)
    for s in SLOTS:
        if s.kind != "gas_outflow": continue
        i = s.index; Jt[i, i] = -1.0; n = FROZEN.n_bed if s.zone == "bed" else FROZEN.n_freeboard
        if s.balance_index + 1 < n: Jt[i, idx[(s.zone, s.balance_index + 1, s.phase, s.species)]] = 1.0
        elif s.zone == "freeboard":
            Jt[i, idx[("bed", 0, "suspension", s.species)]] = 1.0; Jt[i, idx[("bed", 0, "bubble", s.species)]] = 1.0
    for b in range(FROZEN.n_bed):  # E_j = K (y_s,j − y_b,j)，K = k_bd V_bx P/(R T)；F_s −= E、F_b += E；D_p = ∂y_p/∂N_p = (δ_jk − y_p,j)/ΣN_p
        K = FROZEN.k_bd_per_s[b] * FROZEN.v_bubble_exchange_m3[b] * FROZEN.bed_pressure_pa[b] / (RGAS * st.bed_temperature_k[b])
        for q, phq in ((0, "suspension"), (1, "bubble")):
            sq = -1.0 if q == 0 else 1.0
            for p, php in ((0, "suspension"), (1, "bubble")):
                Np = st.bed_gas_mol_s[b, p]; yp = Np / Np.sum(); sgn = sq * (1.0 if p == 0 else -1.0)  # ∂E/∂N_s = +K D_s，∂E/∂N_b = −K D_b；D_p 用列相 p 自身的 y 与 ΣN
                for sp in GAS_SPECIES:
                    for sp2 in GAS_SPECIES:
                        Je[idx[("bed", b, phq, sp)], idx[("bed", b, php, sp2)]] += sgn * K * ((1.0 if sp == sp2 else 0.0) - yp[SI[sp]]) / Np.sum()
    cons = max(abs(float(Je[idx[("bed", b, "suspension", sp)], c] + Je[idx[("bed", b, "bubble", sp)], c])) for b in range(FROZEN.n_bed) for sp in GAS_SPECIES for c in
               [idx[("bed", b, ph, sp2)] for ph in ("suspension", "bubble") for sp2 in GAS_SPECIES])  # 守恒自检：每列 J_ex,s + J_ex,b = 0
    Jr = Jx - Jt - Je; gg = np.ix_(gas, gas); bg = np.ix_(bedgas, bedgas); act = np.abs(Jx[gg]) > 1e-300; off = Jt[gg] == 1.0
    def share(rows):  # 自身对角线上 |J_reaction| / |J_x| 的中位数、90% 分位与最大值
        rr = np.array([i for i in rows]); v = np.abs(np.diag(Jr)[rr]) / np.maximum(np.abs(np.diag(Jx)[rr]), 1e-300)
        return {"n": int(rr.size), "median": float(np.median(v)), "p90": float(np.quantile(v, 0.9)), "max": float(v.max())}
    bedname = lambda b, ph=None: [i for i in bedgas if NAMES[i].startswith(f"bed[b={b},") and (ph is None or f".{ph}." in NAMES[i])]
    rshare = {"bed_all": share(bedgas), "bed15": share(bedname(15)), "bed14": share(bedname(14)), "bed_suspension": share([i for i in bedgas if ".suspension." in NAMES[i]]),
              "bed_bubble": share([i for i in bedgas if ".bubble." in NAMES[i]]), "bed15_suspension": share(bedname(15, "suspension")), "bed15_bubble": share(bedname(15, "bubble")),
              "by_species_bed_median": {sp: float(np.median([abs(Jr[i, i]) / max(abs(Jx[i, i]), 1e-300) for i in bedgas if NAMES[i].endswith("." + sp)])) for sp in GAS_SPECIES},
              "exchange_diag_share_bed_median": float(np.median([abs(Je[i, i]) / max(abs(Jx[i, i]), 1e-300) for i in bedgas])), "conservation_max_abs": cons}
    resolved = off & (np.abs(Jx[gg]) > 1e-300); matched = resolved & (np.abs(Jx[gg] - 1.0) <= 1e-6); bad = [(int(gas[c]), float(Jx[gg][r, c])) for r, c in zip(*np.nonzero(resolved & ~matched))]
    unres = [int(gas[c]) for c in np.nonzero(off & ~resolved)[1]]  # 输运 +1 项：对数列核对到 1e-6；痕量 O2 幂列差分失真或低于分辨率，单列
    fro = lambda A: float(np.linalg.norm(A))
    bed15 = np.array([i for i, n in enumerate(NAMES) if n.startswith("bed[b=15")])
    # 方向导数一致性（沿 delta 的中心差分）与对数坐标曲率：接受步长处 |F(y+a d) − F − a J d| / |F|
    eps = 1e-6; fp = safe_eval(tr.to_x(y + eps * d)); fm = safe_eval(tr.to_x(y - eps * d)); dd = None if fp is None or fm is None else (fp - fm) / (2 * eps)
    fwd = None  # 起点 y − eps·d 因 O2 幂变量 s < 0 不可行时，改用 eps = 1e-8 的前向方向导数，按统一权重 W 归一
    if dd is None and fp is not None:
        f8 = safe_eval(tr.to_x(y + 1e-8 * d)); fwd = None if f8 is None else {"eps": 1e-8, "W_rel_err": float(np.linalg.norm(W * ((f8 - F) / 1e-8 - J @ d)) / np.linalg.norm(W * (J @ d))),
                                                                             "max_rel_err": float(np.abs((f8 - F) / 1e-8 - J @ d).max() / np.abs(J @ d).max())}
    acc = next((t for t in meta["trials"] if t["accepted"]), None); curv = None
    if acc is not None:
        k = meta["trials"].index(acc); Ft = z["trial_residuals"][k]; nl = Ft - F - acc["step"] * (J @ d)
        logrows = np.array(sorted(LOG)); curv = {"alpha": acc["step"], "max_abs_nonlinear": float(np.abs(nl).max()), "rel_to_maxF": float(np.abs(nl).max() / np.abs(F).max()),
                                                 "log_rows_share": float(np.sum(nl[logrows] ** 2) / max(np.sum(nl ** 2), 1e-300)), "worst_row": NAMES[int(np.argmax(np.abs(nl)))]}
    o2 = []
    for k, n in zip(tr.power, tr.order):
        s = float(y[k]); sy = float(NREF ** n); h = _SQRT_EPS * max(abs(s), sy); hc = min(h, 0.25 * abs(s)); ek = np.eye(1, len(y), k)[0]
        fp = safe_eval(tr.to_x(y + ek * h)); fpc = fp if hc == h else safe_eval(tr.to_x(y + ek * hc)); fm = safe_eval(tr.to_x(y - ek * hc)) if s > 0 else None
        cen = None if fpc is None or fm is None else (fpc - fm) / (2 * hc)  # 安全中心步长 h_c ≤ s/4，48 列全部纳入；生产前向列仍用步长 h
        o2.append({"name": NAMES[k], "x": float(x[k]), "s": s, "s_y": sy, "h_s": h, "h_c": hc, "h_over_s": h / s if s != 0 else None, "central_feasible": cen is not None,
                   "fwd_vs_stored_max": None if fp is None else float(np.abs((fp - F) / h - J[:, k]).max()),
                   "fwd_vs_central_rel": None if cen is None or fp is None else float(np.abs((fp - F) / h - cen).max() / max(np.abs(cen).max(), 1e-300)),
                   "direction_impact_rel": None if cen is None or fp is None else float(np.abs((fp - F) / h - cen).max() * abs(d[k]) / np.abs(F).max()),
                   "direction_impact_W": None if cen is None or fp is None else float(np.linalg.norm(W * ((fp - F) / h - cen)) * abs(d[k]) / np.linalg.norm(W * F))})
    rel = [o for o in o2 if o["fwd_vs_central_rel"] is not None]
    return {"iteration": it, "scaled_sigma_max": float(S[0]), "scaled_sigma_min": float(S[-1]), "scaled_cond": float(S[0] / S[-1]), "raw_cond": float(Sr[0] / Sr[-1]),
            "ranks": {f"{t:.0e}": int((S > t * S[0]).sum()) for t in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6)},
            "min_right_vec": [(NAMES[i], float(v[i])) for i in np.argsort(-np.abs(v))[:6]], "min_left_vec": [(NAMES[i], float(u[i])) for i in np.argsort(-np.abs(u))[:6]],
            "min_right_block_share": {b: float(np.sum(v[BLK[b]] ** 2)) for b in ("gas", "solid", "energy")},
            "gas_block_share": {"exchange_to_J_median": float(np.median(np.abs(Je[gg])[act] / np.abs(Jx[gg])[act])), "reaction_remainder_to_J_median": float(np.median(np.abs(Jr[gg])[act] / np.abs(Jx[gg])[act])),
                                "reaction_diag_share": rshare,
                                "transport_offdiag_total": int(off.sum()), "transport_offdiag_matched_1e-6": int(matched.sum()), "transport_matched_max_dev": float(np.abs(Jx[gg][matched] - 1.0).max()),
                                "transport_distorted": len(bad), "transport_distorted_all_O2": all(NAMES[c].endswith(".O2") for c, _ in bad), "transport_distorted_ratio_range": None if not bad else [min(v for _, v in bad), max(v for _, v in bad)],
                                "transport_distorted_max_x": max((float(x[c]) for c, _ in bad), default=None), "transport_unresolved": len(unres), "transport_unresolved_all_O2": all(NAMES[c].endswith(".O2") for c in unres),
                                },
            "bed15_gas_fro": fro(Jx[np.ix_(bed15, bed15)]), "full_fro": fro(Jx), "gas_temp_cross_fro": fro(Jx[np.ix_(gas, temp)]), "temp_gas_cross_fro": fro(Jx[np.ix_(temp, gas)]),
            "bed15_gas_temp_cross_fro": fro(Jx[np.ix_([i for i in bed15 if ".gas_outflow." in NAMES[i]], [i for i in bed15 if NAMES[i].endswith("temperature")])]),
            "energy_dFdT": {f"bed{b}": float(Jx[NAMES.index(f"bed[b={b},geo={15 - b}].temperature"), NAMES.index(f"bed[b={b},geo={15 - b}].temperature")]) for b in (15, 14)},
            "directional_rel_err": None if dd is None else float(np.abs(dd - J @ d).max() / np.abs(J @ d).max()), "directional_forward_fallback": fwd, "curvature_at_accepted": curv,
            "o2_columns": {"n": len(o2), "central_feasible": len(rel), "max_h_over_s": max(o["h_over_s"] for o in o2), "median_h_over_s": float(np.median([o["h_over_s"] for o in o2])),
                           "max_fwd_vs_central_rel": max((o["fwd_vs_central_rel"] for o in rel), default=None), "max_direction_impact_rel": max((o["direction_impact_rel"] for o in rel), default=None),
                           "sum_direction_impact_W": float(sum(o["direction_impact_W"] for o in rel)), "worst_column": max(rel, key=lambda o: o["fwd_vs_central_rel"])["name"] if rel else None,
                           "focus": [o for o in o2 if any(t in o["name"] for t in ("bed[b=15", "bed[b=14", "freeboard[b=13", "freeboard[b=12", "freeboard[b=0,"))]}}

def history():
    out = {}
    for tag, path in (("T31_A", ROOT / ".scratch/t31/run.json"), ("T40_S14", ROOT / ".scratch/t40/run.json")):
        r = json.loads(path.read_text()); nw = r["diagnostics"]["rounds"][0]["newton"]; ms = [e["merit"] for e in nw]; ai = [next((t["i"] for t in e["trials"] if t["accepted"]), None) for e in nw]
        first_micro = next((e["iteration"] for e, i in zip(nw, ai) if i is not None and i >= 7), None)
        recover = None if first_micro is None else next((e["iteration"] for e, i in zip(nw, ai) if e["iteration"] > first_micro and i is not None and i <= 2), None)
        h2 = [(e["iteration"], e["largest"][0]["name"], e["largest"][0]["value"]) for e in nw if "H2" in e["largest"][0]["name"].split(".")[-1]]
        tar = [(e["iteration"], e["largest"][0]["name"]) for e in nw if e["largest"][0]["name"].split(".")[-1] in ("C6H6", "C10H8")]
        out[tag] = {"status": r["status"], "reason": r.get("reason"), "round1_inner": r["diagnostics"]["rounds"][0]["inner"], "iterations": len(nw), "merit_first": ms[0], "merit_last": ms[-1],
                    "blocks_first": nw[0]["blocks"], "first_micro_step_ge_2^-7": first_micro, "first_recover_i_le_2": recover, "accepted_i": ai, "merit": ms,
                    "largest_is_H2_steps": len(h2), "largest_is_tar_steps": len(tar), "first_tar_dominant": tar[0] if tar else None,
                    "rejects_s_lt_0": sum(1 for e in nw for t in e["trials"] if "s < 0" in t["reason"]), "trials": sum(len(e["trials"]) for e in nw),
                    "note": "T40 为 φ 切换失败、非全炉成功，仅作首轮内层轨迹对照" if tag == "T40_S14" else "T31 A 8+8 首轮 122 步收敛"}
    j = json.loads((C2 / "journal.json").read_text())["iterations"]; ms = [e["merit"] for e in j]; ai = [next((t["i"] for t in e["trials"] if t["accepted"]), None) for e in j]
    tar = [(e["iteration"], e["largest"][0]["name"]) for e in j if e["largest"][0]["name"].split(".")[-1] in ("C6H6", "C10H8")]
    out["T49_C2"] = {"iterations": len(j), "merit_first": ms[0], "merit_last_before_final_step": ms[-1], "blocks_first": j[0]["blocks"], "accepted_i": ai, "merit": ms,
                     "first_micro_step_ge_2^-7": next((e["iteration"] for e, i in zip(j, ai) if i is not None and i >= 7), None),
                     "first_recover_i_le_2": next((e["iteration"] for e, i in zip(j, ai) if i is not None and i <= 2 and e["iteration"] > next(f["iteration"] for f, g in zip(j, ai) if g is not None and g >= 7)), None),
                     "largest_is_H2_steps": sum(1 for e in j if e["largest"][0]["name"].split(".")[-1] == "H2"), "largest_is_tar_steps": len(tar), "first_tar_dominant": tar[0] if tar else None,
                     "rejects_s_lt_0": sum(1 for e in j for t in e["trials"] if "s < 0" in t["reason"]), "trials": sum(len(e["trials"]) for e in j),
                     "plateau_slope_per_step": {"20_180": (ms[179] - ms[19]) / 160, "190_229": (ms[228] - ms[189]) / 39, "231_246": (ms[245] - ms[230]) / 15}}
    return out

def svg(path, series, title, xlabel, ylabel, logy=False):
    Wd, H, L, B = 760, 380, 70, 45; xs = [x for s in series for x, _ in s["pts"]]; ys = [np.log10(max(y, 1e-12)) if logy else y for s in series for _, y in s["pts"]]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys); y1 = y1 if y1 > y0 else y0 + 1; cols = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]
    px = lambda x: L + (x - x0) / ((x1 - x0) or 1) * (Wd - L - 20); py = lambda y: H - B - ((np.log10(max(y, 1e-12)) if logy else y) - y0) / ((y1 - y0) or 1) * (H - B - 30)
    leg = "".join(f'<rect x="{L + 10 + (i % 6) * 110}" y="{22 + 12 * (i // 6)}" width="10" height="10" fill="{cols[i % 6]}"/><text x="{L + 24 + (i % 6) * 110}" y="{31 + 12 * (i // 6)}" font-size="11">{s["name"]}</text>' for i, s in enumerate(series))
    ticks = "".join(f'<text x="{px(x0 + (x1 - x0) * k / 5):.0f}" y="{H - B + 14}" font-size="10" text-anchor="middle">{x0 + (x1 - x0) * k / 5:.0f}</text>' for k in range(6))
    ticks += "".join(f'<text x="{L - 4}" y="{py(10 ** (y0 + (y1 - y0) * k / 4)) if logy else py(y0 + (y1 - y0) * k / 4):.0f}" font-size="10" text-anchor="end">{(10 ** (y0 + (y1 - y0) * k / 4)) if logy else (y0 + (y1 - y0) * k / 4):.3g}</text>' for k in range(5))
    body = "".join(f'<polyline fill="none" stroke="{cols[i % 6]}" stroke-width="1.6" points="{" ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in s["pts"])}"/>' for i, s in enumerate(series))
    Path(path).write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="{Wd}" height="{H}"><rect width="100%" height="100%" fill="white"/><text x="{Wd / 2}" y="15" text-anchor="middle" font-size="13">{title}</text>{leg}'
                          f'<line x1="{L}" y1="{H - B}" x2="{Wd - 20}" y2="{H - B}" stroke="#333"/><line x1="{L}" y1="36" x2="{L}" y2="{H - B}" stroke="#333"/>{ticks}{body}'
                          f'<text x="{Wd / 2}" y="{H - 6}" text-anchor="middle" font-size="11">{xlabel}</text><text x="14" y="{H / 2}" text-anchor="middle" font-size="11" transform="rotate(-90 14 {H / 2})">{ylabel}{"（对数）" if logy else ""}</text></svg>', encoding="utf-8")

def main():
    t0 = time.monotonic(); OUT.mkdir(parents=True, exist_ok=True); j = json.loads((C2 / "journal.json").read_text())["iterations"]; summ = json.loads((C2 / "summary.json").read_text())
    res = {"c2_1": {k: summ[k] for k in ("status", "elapsed_s", "iterations", "outcome_status", "merit", "gate_200", "j_snapshots", "light_turn_snapshots")}, "c2_3": [], "c2_2_timescales": {}, "c2_2_jacobian": []}
    for it in REP: res["c2_3"].append(c2_3(it))
    for it in (1, 100, 200, 246):
        z, _ = snap(it); res["c2_2_timescales"][str(it)] = timescales(z["x_after"] if it == 246 else z["x"])
    for it in (1, 100, 200, 230, 246): res["c2_2_jacobian"].append(jac_audit(it))
    res["c2_4"] = history(); res["elapsed_s"] = time.monotonic() - t0
    (OUT / "c2_analysis.json").write_text(json.dumps(_jsonable(res), ensure_ascii=False, indent=1) + "\n")
    its = [e["iteration"] for e in j]
    svg(HERE / "c2-merit.svg", [{"name": "merit", "pts": list(zip(its, [e["merit"] for e in j]))}, {"name": "gas", "pts": list(zip(its, [e["blocks"]["gas"] for e in j]))},
                                {"name": "solid", "pts": list(zip(its, [e["blocks"]["solid"] for e in j]))}, {"name": "energy", "pts": list(zip(its, [e["blocks"]["energy"] for e in j]))}],
        "T49 C2-1 冻结回放：merit 与三块归一残差（246 步收敛）", "迭代", "归一残差", logy=True)
    svg(HERE / "c2-step.svg", [{"name": "接受步长 2^-i", "pts": [(e["iteration"], 2.0 ** -next(t["i"] for t in e["trials"] if t["accepted"])) for e in j]}], "T49 C2-1 接受步长", "迭代", "alpha", logy=True)
    traj = []
    for nm, lab in (("bed[b=15,geo=0].temperature", "T bed15"), ("bed[b=14,geo=1].temperature", "T bed14"), ("freeboard[b=13,geo=2].temperature", "T free13")):
        pts = []
        for s in summ["snapshots"]:
            z, _ = snap(s["iteration"]); pts.append((s["iteration"], float(z["x"][NAMES.index(nm)])))
        traj.append({"name": lab, "pts": pts})
    svg(HERE / "c2-temperature.svg", traj, "T49 C2-1 床底与自由空间底部温度（节点快照）", "迭代", "K")
    sp = []
    for nm, lab in (("bed[b=15,geo=0].gas_outflow.suspension.H2", "bed15 sus H2"), ("bed[b=15,geo=0].gas_outflow.suspension.O2", "bed15 sus O2"), ("freeboard[b=0,geo=15].gas_outflow.gas.O2", "free0 O2")):
        pts = [(s["iteration"], float(snap(s["iteration"])[0]["x"][NAMES.index(nm)])) for s in summ["snapshots"]]; sp.append({"name": lab, "pts": pts})
    svg(HERE / "c2-species.svg", sp, "T49 C2-1 关键物种出流（节点快照）", "迭代", "mol/s", logy=True)
    h = res["c2_4"]
    svg(HERE / "c2-history.svg", [{"name": "T31 A 8+8", "pts": list(enumerate(h["T31_A"]["merit"], 1))}, {"name": "T40 S14 首轮(φ切换失败)", "pts": list(enumerate(h["T40_S14"]["merit"], 1))},
                                  {"name": "T49 C2 S16", "pts": list(zip(its, h["T49_C2"]["merit"]))}], "首轮内层 merit 对照：T31 A / T40 S14 / T49 C2", "迭代", "merit", logy=True)
    hs = [{"name": t, "pts": [(k + 1, 2.0 ** -i) for k, i in enumerate(h[t]["accepted_i"]) if i is not None]} for t in ("T31_A", "T40_S14", "T49_C2")]
    svg(HERE / "c2-history-step.svg", hs, "首轮内层接受步长对照", "迭代", "alpha", logy=True)
    snaps = [s["iteration"] for s in summ["snapshots"]]; dl = []
    for nm, lab in (("bed[b=15,geo=0].gas_outflow.suspension.H2", "bed15 sus H2"), ("bed[b=15,geo=0].gas_outflow.suspension.C6H6", "bed15 sus C6H6"), ("bed[b=15,geo=0].gas_outflow.suspension.C10H8", "bed15 sus C10H8"),
                    ("bed[b=15,geo=0].gas_outflow.bubble.H2", "bed15 bub H2"), ("bed[b=15,geo=0].gas_outflow.bubble.C10H8", "bed15 bub C10H8")):
        dl.append({"name": lab, "pts": [(it, abs(float(snap(it)[0]["delta"][NAMES.index(nm)]))) for it in snaps]})
    svg(HERE / "c2-delta-species.svg", dl, "T49 C2-1 未阻尼牛顿修正量 |Δy|（对数坐标，节点快照）", "迭代", "|Δy|", logy=True)
    cells = [s for s in SLOTS if s.kind == "gas_outflow"]
    xs = lambda s: s.balance_index if s.zone == "freeboard" else 16 + s.balance_index  # 横轴：自由空间顶 free 0 → 床底 bed 15
    spat = []
    for it in (1, 100, 186, 200, 230, 246):
        z, _ = snap(it); Fv = z["F_after"] if it == 246 else z["F"]; agg = {}
        for s in cells: agg.setdefault(xs(s), 0.0); agg[xs(s)] += float((W[s.index] * Fv[s.index]) ** 2)
        spat.append({"name": f"it {it}", "pts": sorted((k, np.sqrt(v)) for k, v in agg.items())})
    svg(HERE / "c2-spatial-residual.svg", spat, "逐格气相归一残差 L2（横轴 0–15 自由空间顶→底，16–31 床顶→床底 bed 15）", "格序", "‖W F_gas‖", logy=True)
    res["figures_extra"] = ["c2-delta-species.svg", "c2-spatial-residual.svg"]
    print(json.dumps({"elapsed_s": res["elapsed_s"], "c2_3_points": len(res["c2_3"]), "jac_points": len(res["c2_2_jacobian"])}, ensure_ascii=False))
    if res["elapsed_s"] > 900: raise SystemExit("C2-2/3/4 超过 15 min 预算")

if __name__ == "__main__": main()
