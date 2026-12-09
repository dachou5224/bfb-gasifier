"""T35 诊断交换：净流不变，床面与床底不动。"""
import numpy as np

from hamel.solver.precalc import exchange_bed_flows


def test_exchange_keeps_net_and_ends():
    up = np.array([0.50, 0.40, 0.30, 0.22, 0.18, 0.16, 0.14, 0.11])
    down = np.array([0.21, 0.25, 0.19, 0.17, 0.20, 0.13, 0.09, 0.0])
    risen, fallen, delta, worst, rows = exchange_bed_flows(up, down, 2.0)
    assert risen[0] == up[0] and fallen[-1] == down[-1] == 0.0
    assert delta[0] == 0.0 and worst <= 1.0e-12 and len(rows) == 7
    assert np.array_equal(risen, up + delta)
    base = down.copy()
    base[:-1] = base[:-1] + delta[1:]
    assert np.array_equal(fallen, base)
    shifted = down + np.linspace(0.01, -0.004, 8)
    shifted[-1] = 0.0
    again = shifted.copy()
    again[:-1] = again[:-1] + delta[1:]
    for upper in range(7):
        old = up[upper + 1] - shifted[upper]
        new = (up + delta)[upper + 1] - again[upper]
        scale = abs(old) if old != 0.0 else 1.0
        assert abs(new - old) / scale <= 1.0e-12
