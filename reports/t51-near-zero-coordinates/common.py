# -*- coding: utf-8 -*-
"""T51 共用：哈希、比较器、预算、投影与坐标。不调用预计算或正式求解。"""
from __future__ import annotations
import hashlib, json, math, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; SCR, T50 = ROOT / ".scratch/t51", ROOT / ".scratch/t50"
A_DIR, B_DIR, D1A, D1B = T50 / "a", T50 / "b", T50 / "d/d1a", T50 / "d/d1b"; ATOL, RTOL, RELZ = 1e-14, 1e-10, 1e-8; EPS = float(np.finfo(float).eps); SQRT_EPS = math.sqrt(EPS)
ZERO3 = ("bed[b=15,geo=0].gas_outflow.bubble.H2", "bed[b=15,geo=0].gas_outflow.bubble.C6H6",
         "bed[b=15,geo=0].gas_outflow.bubble.C10H8")
NEED = {
    ".scratch/t50/a/frozen_08.pkl": "50285b42d3df80db3d2c9f37ed238405475f9ded1c399d39767085d32dbc3d47",
    ".scratch/t50/a/r4_step.npz": "80ae608800ebaa25d7d836d97660c3c8e451eb6b2ce06b20e78955c50e19439c",
    ".scratch/t50/a/r4_transform.json": "a40868e7c7a405a6bc19460808b2594279c468a521971db6d5e96a2183fc3a78",
    ".scratch/t50/a/r4_blocks.json": "cfe31a993f6d970e3000db106c2310c755803693e8bcdbaf91dae693acc5c0a3",
    ".scratch/t50/a/r4_names.pkl": "8837035402f5fd6996ba5bad54638b4e099f98dbc49d31ee5bece27c82e7865f",
    ".scratch/t50/b/scan.json": "77c7e0bce4a34c642be207ac19c86a4f57f75f2e862df49d21727ee170f8dd13",
    ".scratch/t50/d/d1a/step1_branch.npz": "096fb933d6b2772411aaf0159b8a7e3cac8247b647f9975c019db347f0d8b308",
    ".scratch/t50/d/d1a/journal.json": "f1d85d1e26f222d68ce6139e8e7a96897809d7967c92c4072dd5929a100eb0dc",
    ".scratch/t50/d/d1b/journal.json": "5e0b811b9d1358ca65a275f045e08df09beff8da519d14b608fad492fdd1720c",
    "reports/t50-newton-globalization/d3_scan.csv": "b50ca548d941a54f2e28c2309bdb0689f5cdd455ca2dd6ca0cd14cae3e270c16",
}
CSV_NEXT = ("reports/t50-newton-globalization/d3_next_dir.csv", "f112704b773b4748a3e79fb5c12d58fb11e5a166ef2dd44a0c25136e15605d77"); J_MAX, RES_MAX, WALL_S = 24, 6000, 45.0 * 60.0
class Stop(Exception):
    """执行熔断。"""
def sha(path):
    path = Path(path); return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else "MISSING"
def jsonable(v):
    if isinstance(v, np.ndarray): return v.tolist()
    if isinstance(v, (np.floating, np.integer, np.bool_)): return v.item()
    if isinstance(v, dict): return {str(k): jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)): return [jsonable(x) for x in v]
    return v
def dump(path, payload):
    Path(path).parent.mkdir(parents=True, exist_ok=True); Path(path).write_text(json.dumps(jsonable(payload), ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
def exclusive(path):
    path = Path(path)
    if path.exists(): raise Stop(f"拒绝覆盖已有输出：{path}")
    path.mkdir(parents=True); return path
def close_scalar(a, b):
    if a is None or b is None: return a is b, 0.0 if a is b else float("inf")
    if isinstance(a, (str, bool)) or isinstance(b, (str, bool)): return a == b, 0.0 if a == b else float("inf")
    d = abs(float(a) - float(b))
    return (d == 0.0) or (d <= ATOL + RTOL * abs(float(b))), d
def close_array(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape: return False, float("inf"), False
    if np.array_equal(a, b): return True, 0.0, True
    d = np.abs(a - b); return bool(np.all(d <= ATOL + RTOL * np.abs(b))), float(np.max(d)), False
def near_zero_ok(got, ref):
    got, ref = np.asarray(got, float), np.asarray(ref, float)
    if got.shape != ref.shape: return False, "shape"
    z = ref == 0.0
    if np.any(got[z] != 0.0): return False, "zero_id"
    pos = ref > 0.0
    if np.any(pos) and float(np.max(np.abs(got[pos] - ref[pos]) / np.maximum(np.abs(ref[pos]), 1e-300))) > RELZ:
        return False, "rel"
    return True, 0.0
def weights(n, blocks):
    w = np.ones(int(n), dtype=float); w[np.asarray(blocks.gas, int)] = 1.0 / float(blocks.n_dot_ref); w[np.asarray(blocks.solid, int)] = 1.0 / float(blocks.m_dot_ref)
    w[np.asarray(blocks.energy, int)] = 1.0 / float(blocks.q_dot_ref)
    return w
def phi_of(F, W):
    return 0.5 * float(np.sum((W * np.asarray(F, float)) ** 2))
def block_norms(F, W, blocks):
    s = W * np.asarray(F, float); out = {k: float(np.linalg.norm(s[np.asarray(getattr(blocks, k), int)])) for k in ("gas", "solid", "energy")}
    out["merit"] = float(np.linalg.norm(s)); out["phi"] = phi_of(F, W); return out
def project_power(point, transform, project=True):
    point = np.array(point, dtype=float, copy=True); count, overshoot = 0, 0.0
    if project and transform.power.size:
        power = point[transform.power]; mask = np.isfinite(power) & (power < 0.0); count = int(np.count_nonzero(mask))
        if count: overshoot = float(-np.min(power[mask])); point[transform.power[mask]] = 0.0
    return point, count, overshoot
def zero_sets(J):
    J = np.asarray(J, float)
    return np.flatnonzero(np.all(J == 0.0, axis=0)), np.flatnonzero(np.all(J == 0.0, axis=1))
def diag_D(x, I):
    d = np.ones(np.size(x), dtype=float); d[np.asarray(I, int)] = np.asarray(x, float)[np.asarray(I, int)]; return d
def to_u(x, y, I):
    u = np.array(y, dtype=float, copy=True); u[np.asarray(I, int)] = np.asarray(x, float)[np.asarray(I, int)]; return u
def u_to_x(u, transform, I):
    x = np.array(u, dtype=float, copy=True); p = transform.power
    with np.errstate(over="ignore", invalid="ignore"):
        x[p] = np.sign(u[p]) * np.abs(u[p]) ** (1.0 / transform.order)
    x[np.asarray(I, int)] = np.asarray(u, float)[np.asarray(I, int)]; return x
def y_from_u(u, I):
    y = np.array(u, dtype=float, copy=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        y[np.asarray(I, int)] = np.log(y[np.asarray(I, int)])
    return y
def map_Ju(Jy, D, I):
    Ju = np.array(Jy, dtype=float, copy=True); dI = np.asarray(D, float)[np.asarray(I, int)]
    if np.any(dI == 0.0): raise Stop("B0 映射遇到 I 槽精确零")
    Ju[:, np.asarray(I, int)] = Ju[:, np.asarray(I, int)] / dI[None, :]; return Ju
def check_hashes():
    bad = [rel for rel, exp in NEED.items() if sha(ROOT / rel) != exp]
    if sha(ROOT / CSV_NEXT[0]) != CSV_NEXT[1]: bad.append(CSV_NEXT[0])
    return bad
def rule2_ok(rec, merit0):
    return bool(rec.get("feasible") and rec.get("descent") and all(g <= 0.1 * merit0 for g in rec["block_growth"].values()))
def rel_ref(cand, ref, W):
    nr = float(np.linalg.norm(W * np.asarray(ref, float)))
    if nr == 0.0: return None, "unidentifiable"
    return float(np.linalg.norm(W * (np.asarray(cand, float) - np.asarray(ref, float))) / nr), "ok"
class Budget:
    def __init__(self, t0=None):
        self.t0 = time.monotonic() if t0 is None else t0; self.residual = self.trial = self.J = self.lin = 0; self.precalc = self.outer = self.replay = self.solve = 0; self.j_max = J_MAX
    def clock(self):
        if time.monotonic() - self.t0 > WALL_S: raise Stop("数值诊断墙钟到点")
    def add_J(self):
        if self.J >= self.j_max: raise Stop(f"整阵雅可比超过 {self.j_max} 次")
        self.J += 1
    def add_res(self):
        if self.residual >= RES_MAX: raise Stop("生产残差评价超过 6000 次")
        self.residual += 1; self.clock()
    def snap(self):
        return {"residual": self.residual, "trial": self.trial, "J": self.J, "lin": self.lin,
                "precalc": self.precalc, "outer": self.outer, "replay": self.replay, "solve": self.solve,
                "elapsed_s": time.monotonic() - self.t0}
