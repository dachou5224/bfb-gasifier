#!/usr/bin/env python3
"""数字化 Bild 7.8 模拟曲线（PDF idx 76 右 / S. 135）。诊断参照，不是验收目标。

    .venv/bin/python tools/digitize_fig_7_8.py --check
    .venv/bin/python tools/digitize_fig_7_8.py --write
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import fitz
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PDF = ROOT / "docs" / (
    "_2001_VDI-Dis._Mathematische Modellierung und experimentelle "
    "Untersuchung der Vergasung verschiedener fester Brennstoffe.pdf"
)
OUT = ROOT / "data" / "digitized" / "fig_7_8.json"
PAGE, ZOOM, DARK = 76, 6, 145
NAMES = ("CH4", "CO2", "H2", "H2O", "CO")
LIMIT = {"CH4": 0.02, "CO2": 0.025, "H2": 0.025, "H2O": 0.03, "CO": 0.045}

def render():
    pix = fitz.open(PDF)[PAGE].get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), colorspace=fitz.csGRAY, alpha=False)
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width).copy()


def _peaks(score, minimum):
    found, i = [], 0
    while i < len(score):
        if score[i] >= minimum:
            j = i
            while j < len(score) and score[j] >= minimum * 0.4:
                j += 1
            found.append(i + int(np.argmax(score[i:j])))
            i = j + 6
        else:
            i += 1
    return found


def _chain(lines, step, tol):
    best = []
    ordered = sorted(lines)
    for i, start in enumerate(ordered):
        seq, cursor = [start], start
        for nxt in ordered[i + 1:]:
            if abs((nxt - cursor) - step) <= tol:
                seq.append(nxt)
                cursor = nxt
        best = seq if len(seq) > len(best) else best
    return best


def _fit(px, values):
    slope, intercept = np.polyfit(np.asarray(px, float), np.asarray(values, float), 1)
    resid = float(np.max(np.abs(slope * np.asarray(px, float) + intercept - np.asarray(values, float))))
    return float(slope), float(intercept), resid


def calibrate(img):
    h, w = img.shape
    y0, x0 = int(0.42 * h), int(0.55 * w)
    sub = img[y0:int(0.92 * h), x0:]
    mask = sub < DARK
    hlines = [y + y0 for y in _peaks(mask.sum(1), 400)]
    vlines = [x + x0 for x in _peaks(mask.sum(0), 500)]
    hy = sorted(_chain(hlines, 226, 16))[:6]
    comp = _chain(vlines, 208, 14)[:4]
    temp = _chain([x for x in vlines if x > comp[-1] + 80], 208, 14)[:4]
    if len(hy) < 6 or len(comp) < 4 or len(temp) < 4:
        raise SystemExit(f"网格不足 hy={hy} comp={comp} temp={temp}")
    sy, iy, ry = _fit(hy, [1, 0.8, 0.6, 0.4, 0.2, 0])
    sx, ix, rx = _fit(comp, [0, 0.1, 0.2, 0.3])
    st, it, rt = _fit(temp, [800, 1000, 1200, 1400])
    return dict(y_xi_px=hy, mol_x_px=comp, temp_x_px=temp, sy=sy, iy=iy, sx=sx, ix=ix,
                st=st, it=it, resid_xi=ry, resid_mol=rx, resid_T=rt)


def _y(cal, xi):
    return int(round((xi - cal["iy"]) / cal["sy"]))


def _mol(cal, x):
    return cal["sx"] * x + cal["ix"]


def _kelvin(cal, x):
    return cal["st"] * x + cal["it"]


def _xi(cal, y):
    return cal["sy"] * y + cal["iy"]


def ink_mask(img, cal):
    ink = img < DARK
    for y in cal["y_xi_px"]:
        ink[max(0, int(y) - 3): int(y) + 4, :] = False
    for x in cal["mol_x_px"] + cal["temp_x_px"]:
        ink[:, max(0, int(x) - 3): int(x) + 4] = False
    ys = np.arange(img.shape[0])[:, None]
    xs = np.arange(img.shape[1])[None, :]
    xi, mol, temp = _xi(cal, ys), _mol(cal, xs), _kelvin(cal, xs)
    ink[(xi > 0.63) & (xi < 0.98) & (mol > 0.195) & (mol < 0.45)] = False
    ink[(xi > 0.42) & (xi < 0.63) & (temp > 780) & (temp < 1180)] = False
    return ink


def clusters(ink, y, left, right):
    if not 0 <= y < ink.shape[0]:
        return []
    xs = np.where(ink[y, left:right])[0] + left
    if len(xs) == 0:
        return []
    out, a, b = [], int(xs[0]), int(xs[0])
    for x in map(int, xs[1:]):
        if x - b > 4:
            out.append(0.5 * (a + b))
            a = x
        b = x
    out.append(0.5 * (a + b))
    return out


def _px_merge(ink, y, left, right, tol):
    out = []
    for c in clusters(ink, y, left, right):
        if out and c - out[-1] < tol:
            out[-1] = 0.5 * (out[-1] + c)
        else:
            out.append(c)
    return out


def composition(ink, cal):
    """ξ=0.90 自左向右五团：CH4、CO2、H2、H2O、CO。按像素合并后向下跟。"""
    left, right = int(cal["mol_x_px"][0]) + 8, int(cal["mol_x_px"][-1]) - 8
    y0, y1 = _y(cal, 0.90), _y(cal, 0.04)
    seed = sorted(_mol(cal, c) for c in _px_merge(ink, y0, left, right, 10))
    while len(seed) > 5:
        i = int(np.argmin(np.diff(seed)))
        seed[i] = 0.5 * (seed[i] + seed.pop(i + 1))
    if len(seed) != 5:
        raise SystemExit(f"ξ=0.90 曲线没有分成 5 条：{[round(v, 3) for v in seed]}")
    state = {name: [seed[i], 0.0] for i, name in enumerate(NAMES)}
    raw = {name: {} for name in NAMES}
    step = 4 if y1 > y0 else -4
    y = y0
    while (y1 - y) * step > 0:
        y += step
        obs = sorted({round(_mol(cal, c), 4) for c in _px_merge(ink, y, left, right, 8)})
        pred = {name: state[name][0] + state[name][1] for name in NAMES}
        pairs = sorted((abs(value - pred[name]), name, value) for name in NAMES for value in obs)
        used_n, used_v = set(), set()
        for dist, name, value in pairs:
            if name in used_n or value in used_v or dist > LIMIT[name]:
                continue
            used_n.add(name)
            used_v.add(value)
            state[name][1] = 0.4 * state[name][1] + 0.6 * (value - state[name][0])
            state[name][0] = value
        key = round(round(_xi(cal, y) / 0.02) * 0.02, 2)
        for name in NAMES:
            raw[name].setdefault(key, []).append(state[name][0])
    series = {name: {k: float(np.median(v)) for k, v in buckets.items()} for name, buckets in raw.items()}
    if series["H2O"].get(0.1, 0) < 0.2 or series["CO"].get(0.9, 0) < 0.15:
        raise SystemExit("曲线追踪串线，停止写读数")
    return series, [round(v, 4) for v in seed]

def _follow_temp(ink, cal, xi0, t0, xi_a, xi_b):
    left, right = int(cal["temp_x_px"][0]) + 8, int(cal["temp_x_px"][-1]) - 8
    y = _y(cal, xi0)
    cands = [c for c in clusters(ink, y, left, right) if abs(_kelvin(cal, c) - t0) < 40]
    if not cands:
        return []
    x = min(cands, key=lambda c: abs(_kelvin(cal, c) - t0))
    y_a, y_b = _y(cal, xi_a), _y(cal, xi_b)
    pts = []
    for y_end in (y_a, y_b):
        yy, xx, step = y, x, 1 if y_end > y else -1
        miss = 0
        while (y_end - yy) * step >= 0:
            near = [c for c in clusters(ink, yy, left, right) if abs(c - xx) <= 16 and 1100 < _kelvin(cal, c) < 1320]
            if near:
                xx = min(near, key=lambda c: abs(c - xx))
                pts.append((yy, xx))
                miss = 0
            elif (miss := miss + 1) > 16:
                break
            yy += step
    return pts

def temperature(ink, cal):
    pts = _follow_temp(ink, cal, 0.25, 1205, 0.04, 0.56) + _follow_temp(ink, cal, 0.90, 1143, 0.64, 0.92)
    buckets = {}
    for y, x in pts:
        key = round(round(_xi(cal, y) / 0.02) * 0.02, 2)
        if 0.04 <= key <= 0.92:
            buckets.setdefault(key, []).append(_kelvin(cal, x))
    return {k: float(np.median(v)) for k, v in buckets.items()}

def oxygen(ink, cal, ch4):
    left, right = int(cal["mol_x_px"][0]) + 6, int(cal["mol_x_px"][1])
    found = {}
    for xi in np.round(np.arange(0.04, 0.10, 0.02), 2):
        y = _y(cal, float(xi))
        vals = [_mol(cal, c) for c in clusters(ink, y, left, right)]
        ref = ch4.get(float(xi), ch4.get(0.04))
        extra = [v for v in vals if ref is None or v < ref - 0.008]
        if extra:
            found[float(xi)] = float(min(extra))
    return found


def digitize():
    img = render()
    cal = calibrate(img)
    ink = ink_mask(img, cal)
    series, seed = composition(ink, cal)
    series["T_K"] = temperature(ink, cal)
    o2 = oxygen(ink, cal, series["CH4"])
    keys = sorted(set().union(*series.values()) | set(o2))
    points = []
    for xi in keys:
        row = {"xi": xi, "O2": None if xi not in o2 else round(o2[xi], 4)}
        for name in NAMES:
            row[name] = None if xi not in series[name] else round(series[name][xi], 4)
        row["T_K"] = None if xi not in series["T_K"] else round(series["T_K"][xi], 1)
        points.append(row)
    return {
        "figure": "7.8", "case": 1, "pdf_page_index": PAGE, "pdf_page_1based": PAGE + 1,
        "printed_page": "135", "left_or_right": "right", "read_date": "2026-12-04",
        "tool": "PyMuPDF zoom=6；网格线性拟合；墨迹质心。tools/digitize_fig_7_8.py",
        "not_acceptance_target": True, "basis_gas": "wet",
        "basis_note": "横轴原文为 mol/mol feucht。纵轴保留图上原生 ξ，不换算成米。",
        "label_in_figure": "Sim.-Nr. 1 / Rhein. Braunkohle / P = 0,5 MPa / VM = Luft/Dampf",
        "caption_agrees_with_label": True,
        "est_error": {"xi": 0.01, "O2": 0.015, "CO": 0.01, "CO2": 0.012, "H2": 0.012,
                      "H2O": 0.012, "CH4": 0.008, "T_K": 20},
        "o2_readability": "ξ>0.08 的 O2 虚线贴纵轴，与 CH4 分不开，记 null。底部若 CH4 左侧另有墨迹才单列。",
        "species_order_at_xi_0_90": "自左向右 CH4、CO2、H2、H2O、CO，与图例线型及上端位置一致。",
        "calibration": cal, "seed_mol_at_xi_0_90": seed, "points": points,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    doc = digitize()
    if args.check:
        saved = json.loads(OUT.read_text(encoding="utf-8"))
        new_pts, old_pts = doc["points"], saved["points"]
        if len(new_pts) != len(old_pts) or [r["xi"] for r in new_pts] != [r["xi"] for r in old_pts]:
            raise SystemExit(f"点数或 ξ 不一致：复算 {len(new_pts)}，文件 {len(old_pts)}")
        bad = []
        for new, old in zip(new_pts, old_pts):
            for key, val in new.items():
                other = old.get(key)
                tol = 0.6 if key == "T_K" else 0.002
                if val != other and (val is None or other is None or abs(float(val) - float(other)) > tol):
                    bad.append((new["xi"], key, val, other))
        if bad:
            raise SystemExit(f"不一致 {bad[:8]}")
        print(f"check ok {len(doc['points'])}")
        return
    if args.write:
        OUT.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(f"wrote {OUT}")
    for row in doc["points"]:
        if abs(row["xi"] * 50 - round(row["xi"] * 50)) < 1e-6:
            print(row)


if __name__ == "__main__":
    main()
