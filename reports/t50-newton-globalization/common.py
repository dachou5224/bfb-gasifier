# -*- coding: utf-8 -*-
"""T50 共用：哈希、比较器、merit 权重、投影、双折线。不调用预计算。"""
from __future__ import annotations
import hashlib, json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S16 = ROOT / ".scratch/t48/s16_case.json"
D3, C2, T48 = ROOT / ".scratch/t49/d3", ROOT / ".scratch/t49/c2", ROOT / ".scratch/t48/s16_coldstart"
V2, SCR = ROOT / ".scratch/t49/v2_p1_state.npz", ROOT / ".scratch/t50"
S16_SHA = "95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6"
C2_STEPS = (60, 100, 180, 186, 200, 225, 240, 246)
ATOL, RTOL = 1e-14, 1e-10
ZERO3 = ("bed[b=15,geo=0].gas_outflow.bubble.H2", "bed[b=15,geo=0].gas_outflow.bubble.C6H6",
         "bed[b=15,geo=0].gas_outflow.bubble.C10H8")

def sha(path):
    path = Path(path)
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else "MISSING"

def jsonable(v):
    if isinstance(v, np.ndarray): return v.tolist()
    if isinstance(v, (np.floating, np.integer)): return v.item()
    if isinstance(v, np.bool_): return bool(v)
    if isinstance(v, dict): return {str(k): jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)): return [jsonable(x) for x in v]
    return v

def dump(path, payload):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(jsonable(payload), ensure_ascii=False, indent=1) + "\n", encoding="utf-8")

def close_scalar(a, b):
    if a is None or b is None: return a is b, 0.0 if a is b else float("inf")
    if isinstance(a, (str, bool)) or isinstance(b, (str, bool)): return a == b, 0.0 if a == b else float("inf")
    d = abs(float(a) - float(b))
    return (d == 0.0) or (d <= ATOL + RTOL * abs(float(b))), d

def close_array(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape: return False, float("inf"), False
    if np.array_equal(a, b): return True, 0.0, True
    d = np.abs(a - b)
    return bool(np.all(d <= ATOL + RTOL * np.abs(b))), float(np.max(d)), False

def weights(n, blocks):
    w = np.ones(int(n), dtype=float)
    w[np.asarray(blocks.gas, int)] = 1.0 / float(blocks.n_dot_ref)
    w[np.asarray(blocks.solid, int)] = 1.0 / float(blocks.m_dot_ref)
    w[np.asarray(blocks.energy, int)] = 1.0 / float(blocks.q_dot_ref)
    return w

def phi_of(F, W):
    return 0.5 * float(np.sum((W * np.asarray(F, float)) ** 2))

def block_norms(F, W, blocks):
    s = W * np.asarray(F, float)
    out = {k: float(np.linalg.norm(s[np.asarray(getattr(blocks, k), int)])) for k in ("gas", "solid", "energy")}
    out["merit"] = float(np.linalg.norm(s)); out["phi"] = phi_of(F, W)
    return out

def project_power(point, transform, project):
    point = np.array(point, dtype=float, copy=True)
    count, overshoot = 0, 0.0
    if project and transform.power.size:
        power = point[transform.power]
        mask = np.isfinite(power) & (power < 0.0)
        count = int(np.count_nonzero(mask))
        if count:
            overshoot = float(-np.min(power[mask])); point[transform.power[mask]] = 0.0
    return point, count, overshoot

def dogleg(J, F, y, scales, W, radius):
    from hamel.solver.newton import _column_scale
    C = _column_scale(y, scales)
    A = (np.asarray(W, float)[:, None] * np.asarray(J, float)) * C[None, :]
    b = np.asarray(W, float) * np.asarray(F, float)
    try: zN = np.linalg.solve(A, -b)
    except np.linalg.LinAlgError: return None, "newton_singular", None
    nN = float(np.linalg.norm(zN))
    if not np.isfinite(nN) or nN == 0.0: return None, "newton_degenerate", nN
    if nN <= radius: return C * zN, "newton", nN
    g = A.T @ b; Ag = A @ g; denom = float(Ag @ Ag)
    if denom <= 0.0 or not np.isfinite(denom): return None, "cauchy_degenerate", nN
    zC = -(float(g @ g) / denom) * g; nC = float(np.linalg.norm(zC))
    if nC >= radius or nC == 0.0:
        return C * (zC * (radius / nC) if nC else zC), "cauchy", nN
    d = zN - zC
    aa, bb, cc = float(d @ d), 2.0 * float(zC @ d), float(zC @ zC) - radius ** 2
    disc = bb * bb - 4.0 * aa * cc
    if aa <= 0.0 or disc < 0.0: return None, "intersect_degenerate", nN
    t = (-bb + math.sqrt(disc)) / (2.0 * aa)
    return C * (zC + t * d), "dogleg", nN

def zero_sets(J):
    J = np.asarray(J, float)
    return np.flatnonzero(np.all(J == 0.0, axis=0)), np.flatnonzero(np.all(J == 0.0, axis=1))

def svd_report(J, R, C):
    raw = np.linalg.svd(np.asarray(J, float), compute_uv=False)
    scaled = np.linalg.svd(np.asarray(R, float)[:, None] * np.asarray(J, float) * np.asarray(C, float)[None, :], compute_uv=False)
    def pack(s):
        smax = float(s[0]) if s.size else 0.0
        return {"sigma_max": smax, "sigma_min": float(s[-1]) if s.size else 0.0, "n": int(s.size),
                "ranks": {f"{t:.0e}": int(np.sum(s > t * smax)) for t in (1e-14, 1e-12, 1e-10, 1e-8)}}
    return {"raw": pack(raw), "scaled": pack(scaled)}
