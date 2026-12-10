"""T36 离线对账：逐格热账、水账、温度与出口。硬超时 300 s，不重解。"""
from __future__ import annotations
import hashlib, json, pickle, signal, subprocess, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402
import hamel.solver.residual as residual_mod  # noqa: E402
from hamel.properties.data import GAS_SPECIES, molar_mass_kg_mol  # noqa: E402
from hamel.solver.residual import _gas_enthalpy, evaluate_residual, wall_area_m2  # noqa: E402
from hamel.solver.vector import unpack_state  # noqa: E402
SCRATCH, OUT = ROOT / ".scratch" / "t36", Path(__file__).resolve().parent / "ledger.json"
AMBIENT, INDEX = 298.15, {name: index for index, name in enumerate(GAS_SPECIES)}
SEGMENTS = ("bed_7", "bed_6_to_0", "free_7", "free_6", "free_5_to_0")
def _split(values) -> dict:
    return {"bed_7": float(values[15]), "bed_6_to_0": float(values[8:15].sum()),
            "free_7": float(values[7]), "free_6": float(values[6]), "free_5_to_0": float(values[:6].sum())}
def _segment(zone: str, cell: int) -> str:
    if zone == "bed":
        return "bed_7" if cell == 7 else "bed_6_to_0"
    return {7: "free_7", 6: "free_6"}.get(cell, "free_5_to_0")
def _areas(frozen):
    bed = [wall_area_m2("bed", i, 8, frozen.bed_height_m, frozen.bed_diameter_m, frozen.freeboard_diameter_m) for i in range(8)]
    free = [wall_area_m2("freeboard", i, 8, frozen.freeboard_height_m, frozen.bed_diameter_m, frozen.freeboard_diameter_m) for i in range(8)]
    return np.array(bed), np.array(free)
def _wall(frozen, state):
    ratio, bed, free = float(getattr(frozen, "wall_kw_bed_ratio", 1.0)), *_areas(frozen)
    coefficient = float(frozen.k_w_w_m2_k)
    return (coefficient * ratio * bed * (state.bed_temperature_k - AMBIENT),
            coefficient * free * (state.freeboard_temperature_k - AMBIENT), coefficient, ratio)
def _water(state, frozen, release, result):
    dry = release.water_kg_s / molar_mass_kg_mol("H2O")
    pyro = release.gas_mol_s["H2O"]
    bed_out = state.bed_gas_mol_s[:, :, INDEX["H2O"]].sum(axis=1)
    free_out = state.freeboard_gas_mol_s[:, INDEX["H2O"]]
    bounds = {"bed_7": (float(frozen.primary_feed_mol_s[INDEX["H2O"]]), float(bed_out[7])),
              "bed_6_to_0": (float(bed_out[7]), float(bed_out[0])),
              "free_7": (float(bed_out[0]), float(free_out[7])),
              "free_6": (float(free_out[7]), float(free_out[6])),
              "free_5_to_0": (float(free_out[6]), float(free_out[0]))}
    reaction = {name: {key: 0.0 for key in ("R2", "R11", "R8", "R6", "net")} for name in SEGMENTS}
    for item in result.ledger:
        q = float(item["q"].get("H2O", 0.0))
        if q:
            slot = reaction[_segment(item["zone"], int(item["cell"]))]
            slot[item["reaction"]] = slot.get(item["reaction"], 0.0) + q
            slot["net"] += q
    return {"release_dry_mol_s": _split(dry), "release_pyro_mol_s": _split(pyro), "reaction_mol_s": reaction,
            "boundary_in_out_mol_s": {name: {"in": value[0], "out": value[1]} for name, value in bounds.items()}}
def _enthalpy(state, frozen, vector):
    box, original = [], residual_mod.energy_residual

    def record(*args, **kwargs):
        box.append([np.asarray(arg, dtype=float).copy() for arg in args])
        return original(*args, **kwargs)
    residual_mod.energy_residual = record
    try:
        evaluate_residual(vector, frozen, ledger=True)
    finally:
        residual_mod.energy_residual = original
    rows = []
    for zone, args in (("bed", box[0]), ("freeboard", box[1])):
        external, _recycle, up, down, out, wall, _exchanger = args
        count = len(up)
        temperature = state.bed_temperature_k if zone == "bed" else state.freeboard_temperature_k
        flow = state.bed_gas_mol_s.sum(axis=1) if zone == "bed" else state.freeboard_gas_mol_s
        for cell in range(count):
            gas_up = _gas_enthalpy(flow[cell], float(temperature[cell]))
            gas_below = _gas_enthalpy(flow[cell + 1], float(temperature[cell + 1])) if cell + 1 < count else 0.0
            if zone == "bed":
                gas_ext = _gas_enthalpy(frozen.primary_feed_mol_s, frozen.primary_temperature_k) if cell == count - 1 else 0.0
            elif cell == int(frozen.secondary_balance_index):
                gas_ext = _gas_enthalpy(frozen.secondary_feed_mol_s, frozen.secondary_temperature_k)
            elif cell == count - 1:
                gas_ext = _gas_enthalpy(state.bed_gas_mol_s[0].sum(axis=0), float(state.bed_temperature_k[0]))
            else:
                gas_ext = 0.0
            below = float(up[cell + 1]) if cell + 1 < count else 0.0
            above = float(down[cell - 1]) if cell > 0 else 0.0
            rows.append({"zone": zone, "cell": cell, "T_K": float(temperature[cell]), "Q_W": float(wall[cell]),
                         "external_W": float(external[cell]), "up_W": float(up[cell]), "down_W": float(down[cell]),
                         "out_W": float(out[cell]), "gas_up_W": gas_up, "solid_up_W": float(up[cell]) - gas_up,
                         "gas_net_W": gas_up - gas_below - gas_ext,
                         "solid_net_W": (float(up[cell]) - gas_up) + float(down[cell]) + float(out[cell])
                         - (below - gas_below) - above - (float(external[cell]) - gas_ext)})
    return rows

def _pack(folder: Path) -> dict:
    run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    if not (folder / "state.npz").is_file():
        return {key: run.get(key) for key in ("status", "reason", "rounds", "iterations", "elapsed_s")}
    frozen = pickle.load((folder / "frozen.pkl").open("rb"))
    vector = np.load(folder / "state.npz")["x"]
    state, result = unpack_state(vector, frozen), evaluate_residual(vector, frozen, ledger=True)
    qb, qf, coefficient, ratio = _wall(frozen, state)
    release = pickle.load((folder / "release.pkl").open("rb"))
    body = {key: run.get(key) for key in ("status", "reason", "rounds", "iterations", "elapsed_s", "ratios",
                                          "balance", "nonnegative", "measurements", "restart")}
    body.update({"k_w_free": coefficient, "wall_kw_bed_ratio": ratio, "k_w_bed": coefficient * ratio,
                 "Q_W_bed_W": float(qb.sum()), "Q_W_free_W": float(qf.sum()), "bed_share": float(qb.sum() / (qb.sum() + qf.sum())),
                 "Q_W_cell_W": {"bed": qb.tolist(), "free": qf.tolist()},
                 "temperature_k": {"bed": state.bed_temperature_k.tolist(), "free": state.freeboard_temperature_k.tolist()},
                 "o2_out_mol_s": {"bed": state.bed_gas_mol_s[:, :, INDEX["O2"]].sum(axis=1).tolist(),
                                  "free": state.freeboard_gas_mol_s[:, INDEX["O2"]].tolist()},
                 "h2o_out_mol_s": {"bed": state.bed_gas_mol_s[:, :, INDEX["H2O"]].sum(axis=1).tolist(),
                                   "free": state.freeboard_gas_mol_s[:, INDEX["H2O"]].tolist()},
                 "water": _water(state, frozen, release, result),
                 "char_consumption_kg_s": {"bed": float(result.char_consumption_bed_kg_s.sum()),
                                           "free": float(result.char_consumption_free_kg_s.sum()),
                                           "hover": float(result.char_consumption_hover_kg_s.sum())},
                 "enthalpy": _enthalpy(state, frozen, vector),
                 "release_share": {"water_bed7": (float(release.water_kg_s[15] / molar_mass_kg_mol("H2O") + release.gas_mol_s["H2O"][15])
                                                 / max(release.water_kg_s.sum() / molar_mass_kg_mol("H2O") + release.gas_mol_s["H2O"].sum(), 1e-30)),
                                   "char_bed7": float(release.char_kg_s[15].sum() / max(release.char_kg_s.sum(), 1e-30))}})
    return body
def main() -> int:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError("TIMEOUT 300 s")))
    signal.alarm(300)
    paths = json.loads((SCRATCH / "paths.json").read_text(encoding="utf-8"))
    points = {name: _pack(ROOT / folder) for name, folder in paths.items()}
    if "1x" in points:
        frozen = pickle.load((ROOT / paths["1x"] / "frozen.pkl").open("rb"))
        state = unpack_state(np.load(ROOT / paths["1x"] / "state.npz")["x"], frozen)
        bed, free = _areas(frozen)
        b_sum = float(np.sum(bed * (state.bed_temperature_k - AMBIENT)))
        f_sum = float(np.sum(free * (state.freeboard_temperature_k - AMBIENT)))
        for ratio in (1.0, 1.5, 2.0, 4.0, 8.4):
            coefficient = 21700.0 / (ratio * b_sum + f_sum)
            bed_w = coefficient * ratio * bed * (state.bed_temperature_k - AMBIENT)
            free_w = coefficient * free * (state.freeboard_temperature_k - AMBIENT)
            points["1x"].setdefault("imposed_wall", {})[f"{ratio:g}x"] = {"ratio": ratio, "k_free": coefficient, "k_bed": coefficient * ratio, "bed_W": float(bed_w.sum()), "free_W": float(free_w.sum()), "Q_W_cell_W": {"bed": bed_w.tolist(), "free": free_w.tolist()}}
        points["1x"]["static"] = {"area_bed_m2": float(bed.sum()), "area_cone_m2": float(free[-1]),
                                  "area_cyl_m2": float(free[:-1].sum()), "B_A_dT": b_sum, "F_A_dT": f_sum}
    failures = {}
    for path in sorted(SCRATCH.rglob("run.json")):
        run = json.loads(path.read_text(encoding="utf-8"))
        if run.get("status") != "CONVERGED":
            failures[str(path.parent.relative_to(ROOT))] = {key: run.get(key) for key in
                                                             ("status", "reason", "rounds", "iterations", "elapsed_s")}
    hashes = {}
    for path in (ROOT / "data/cases/vtt_pressurized.json", OUT.parent / "run.py", OUT.parent / "ledger.py",
                 ROOT / "hamel/solver/precalc.py", ROOT / "hamel/solver/frozen.py", ROOT / "hamel/solver/residual.py",
                 ROOT / "hamel/solver/driver.py", ROOT / "docs/adr/0029-vtt-wall-heat-loss.md",
                 ROOT / "docs/adr/0060-restart-and-exchange-continuation.md", ROOT / "docs/adr/0061-t36-wall-kw-bed-ratio.md",
                 ROOT / "refs/hamel/answers/T36-wall-heat-loss-scope.md"):
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    for folder in [*paths.values(), *failures]:
        for item in ("state.npz", "frozen.pkl", "release.pkl", "run.json"):
            if (ROOT / folder / item).is_file():
                hashes[str((ROOT / folder / item).relative_to(ROOT))] = hashlib.sha256((ROOT / folder / item).read_bytes()).hexdigest()
    ledger = {"head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "commands": [".venv/bin/python reports/t36-wall-heat-loss-split-diagnostic/run.py static",
                           ".venv/bin/python reports/t36-wall-heat-loss-split-diagnostic/run.py from 1.0",
                           ".venv/bin/python reports/t36-wall-heat-loss-split-diagnostic/ledger.py"],
              "commands_note": "from 1.0 从空 .scratch/t36 冷启动并顺序推进 1→2→4，遇停止条件即停；1x 过基线门后才写 paths.json。from <档> 只在上一档已登记时用作续跑，不是独立步骤。",
              "hashes": hashes, "points": points, "failures": failures}
    signal.alarm(0)
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({name: {key: item.get(key) for key in ("status", "rounds", "k_w_free", "bed_share")}
                      for name, item in points.items()}, ensure_ascii=False))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
