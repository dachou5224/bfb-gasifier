"""从 .scratch/t31 读 16 格剖面。不进入求解。

    .venv/bin/python reports/t32-diagnosis/model_profile.py
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from hamel.properties.data import GAS_SPECIES  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402

SPECS = ("O2", "CO", "CO2", "H2", "H2O", "CH4")
INDEX = {name: i for i, name in enumerate(GAS_SPECIES)}


def main():
    x = np.load(ROOT / ".scratch/t31/state.npz")["x"]
    frozen = pickle.load(open(ROOT / ".scratch/t31/frozen.pkl", "rb"))
    state = unpack_state(x, frozen)
    bed_h, free_h = 0.15, 0.2875  # 模型／ADR 0014 B：床 1.2 m／8，自由空间 2.3 m／8
    print("v_free_m3", float(np.sum(frozen.v_freeboard_m3)))
    print("v_bed_gas_m3", float(np.sum(frozen.v_suspension_m3) + np.sum(frozen.v_bubble_m3)))
    print("ash_free_kg", float(np.sum(state.freeboard_ash_free_kg)))
    print("ash_hover_kg", float(np.sum(state.freeboard_ash_hover_kg)))
    print("cell z0 z1 zc T O2 CO CO2 H2 H2O CH4")
    rows = []
    for cell in range(frozen.n_bed - 1, -1, -1):
        z0 = (7 - cell) * bed_h
        rows.append(_row("bed", cell, z0, z0 + bed_h, state.bed_temperature_k[cell], state.bed_gas_mol_s[cell].sum(0)))
    for cell in range(frozen.n_freeboard - 1, -1, -1):
        z0 = 1.2 + (7 - cell) * free_h
        rows.append(_row("free", cell, z0, z0 + free_h, state.freeboard_temperature_k[cell], state.freeboard_gas_mol_s[cell]))
    _plot(rows)


def _row(zone, cell, z0, z1, temperature, flow):
    total = float(np.sum(flow))
    y = {name: float(flow[INDEX[name]]) / total for name in SPECS}
    vals = " ".join(f"{y[name]:.4f}" for name in SPECS)
    print(f"{zone}{cell} {z0:.4f} {z1:.4f} {0.5*(z0+z1):.4f} {float(temperature):.2f} {vals}")
    return (0.5 * (z0 + z1), y["CO"], y["CO2"], y["H2"], y["H2O"], y["CH4"], float(temperature))


def _plot(rows):
    """几何 z 向上。左：摩尔分数；右：温度。不用第三方绘图库。"""
    colors = ("#1f4e79", "#b85c38", "#2e7d32", "#6a3d9a", "#555555")
    names = ("CO", "CO2", "H2", "H2O", "CH4")

    def poly(idx, x0, x1, y0, y1, lo, hi):
        pts = []
        for z, *vals in rows:
            x = x0 + (vals[idx] - lo) / (hi - lo) * (x1 - x0)
            y = y1 - (z - 0.0) / 3.5 * (y1 - y0)
            pts.append(f"{x:.1f},{y:.1f}")
        return " ".join(pts)

    lines = []
    for i, color in enumerate(colors):
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.6" points="{poly(i, 70, 280, 36, 250, 0, 0.28)}"/>')
    lines.append(f'<polyline fill="none" stroke="#222" stroke-width="1.6" points="{poly(5, 360, 520, 36, 250, 1000, 1400)}"/>')
    legend = "".join(
        f'<line x1="70" y1="{268+i*14}" x2="92" y2="{268+i*14}" stroke="{colors[i]}" stroke-width="2"/>'
        f'<text x="98" y="{272+i*14}" font-size="11">{names[i]}</text>'
        for i in range(5)
    )
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="560" height="360" font-family="sans-serif">
<text x="70" y="18" font-size="13">本模型 16 格剖面，纵轴为几何 z（布风板为零）</text>
<text x="150" y="300" font-size="12">摩尔分数</text>
<text x="410" y="300" font-size="12">T / K</text>
<text x="28" y="150" font-size="12" transform="rotate(-90 28 150)">z / m</text>
{''.join(lines)}
{legend}
<text x="400" y="282" font-size="11">温度</text>
</svg>
'''
    (Path(__file__).resolve().parent / "model_profile.svg").write_text(svg, encoding="utf-8")


if __name__ == "__main__":
    main()
