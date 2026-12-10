"""T36 床面热账按净焓流归因：固相上行与锥段回落方向相反而抵消，增量主要在气相焓流。

数值取自入库的 ledger.json，不跑模型。用于防止「只看固相上行降 6.68 kW」这类单边归因：
两股反向流的净变化只有 +43 W，与气相 −1703 W 合计才是床区多散的 1659 W。
"""
import json
from pathlib import Path

LEDGER = Path(__file__).resolve().parents[1] / "reports" / "t36-wall-heat-loss-split-diagnostic" / "ledger.json"


def _rows(point: dict) -> dict:
    return {(row["zone"], row["cell"]): row for row in point["enthalpy"]}


def _surface_delta(base: dict, other: dict) -> dict:
    left, right = _rows(base), _rows(other)
    solid_up = right[("bed", 0)]["solid_up_W"] - left[("bed", 0)]["solid_up_W"]
    cone_down = right[("freeboard", 7)]["down_W"] - left[("freeboard", 7)]["down_W"]
    gas_up = right[("bed", 0)]["gas_up_W"] - left[("bed", 0)]["gas_up_W"]
    return {"solid_up": solid_up, "cone_down": cone_down, "solid_net": solid_up - cone_down,
            "gas_up": gas_up, "total": solid_up - cone_down + gas_up}


def test_bed_surface_delta_closes_the_wall_change():
    """净固相 + 气相 = 床区实际多散的反号。"""
    points = json.loads(LEDGER.read_text(encoding="utf-8"))["points"]
    delta = _surface_delta(points["1x"], points["1.5x"])
    wall = points["1.5x"]["Q_W_bed_W"] - points["1x"]["Q_W_bed_W"]
    assert abs(delta["total"] + wall) < 0.05
    assert abs(delta["solid_up"] + 6677.7) < 0.5 and abs(delta["cone_down"] + 6721.1) < 0.5
    assert abs(delta["gas_up"] + 1702.5) < 0.5


def test_bed_surface_attribution_is_gas_dominated():
    """固相两股反向流抵消后只剩几十瓦，增量由气相焓流承担；不能写成「主要从固相抽走」。"""
    points = json.loads(LEDGER.read_text(encoding="utf-8"))["points"]
    delta = _surface_delta(points["1x"], points["1.5x"])
    assert abs(delta["solid_net"]) < 100.0
    assert abs(delta["gas_up"]) > 15 * abs(delta["solid_net"])
