"""T35 离线对账：1×、延拓点与失败点。硬超时 300 s，不重解。"""
from __future__ import annotations

import hashlib, json, pickle, signal, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np
from hamel.kinetics.stoichiometry import reaction_stoichiometry
from hamel.properties import enthalpy_j_mol
from hamel.properties.data import GAS_SPECIES
from hamel.solver.residual import _gas_enthalpy, evaluate_residual
from hamel.solver.vector import unpack_state
import hamel.solver.residual as residual_mod

SCRATCH = ROOT / ".scratch" / "t35"
OUT = Path(__file__).resolve().parent / "ledger.json"
POINTS = (("1x", SCRATCH / "1x"), ("1.25x", SCRATCH / "cont" / "1.25" / "pass2"),
          ("1.5x", SCRATCH / "cont" / "1.5"), ("2x", SCRATCH / "jump" / "2"))
INDEX = {name: i for i, name in enumerate(GAS_SPECIES)}
AMBIENT, ZONES = 298.15, ("bed_7", "bed_6", "bed_7_6", "bed_5_to_top", "above_bed")


def _zones(values) -> dict:
    values = np.asarray(values, dtype=float)
    values = values.sum(axis=1) if values.ndim > 1 else values
    bed, total = values[-8:], float(np.sum(values))
    parts = {"bed_7": float(bed[7]), "bed_6": float(bed[6]), "bed_7_6": float(bed[7] + bed[6]),
             "bed_5_to_top": float(np.sum(bed[:6])), "above_bed": float(np.sum(values[:-8])), "total": total}
    parts["share"] = {key: (parts[key] / total if total else 0.0) for key in ZONES}
    return parts


def _heat(record) -> float:
    stoich = reaction_stoichiometry(record["reaction"], phi_c=record["phi"], tar=record["tar"])
    extent = next(record["q"][name] / nu for name, nu in stoich.items() if nu)
    return sum(nu * enthalpy_j_mol("C_gr" if name == "C" else name, AMBIENT) * extent for name, nu in stoich.items())


def _failure(run: dict) -> dict:
    row = ((run.get("diagnostics") or {}).get("rounds") or [{}])[-1]
    newton = (row.get("newton") or [None])[-1] or {}
    return {"status": run.get("status"), "reason": run.get("reason"), "rounds": run.get("rounds"),
            "iterations": run.get("iterations"), "elapsed_s": run.get("elapsed_s"),
            "stopped": {"inner": row.get("inner"), "merit": newton.get("merit"), "blocks": newton.get("blocks")},
            "outer": [{"round": item.get("round"), **(item.get("outer") or {})}
                      for item in (run.get("diagnostics") or {}).get("rounds") or []]}


def _pack(folder: Path) -> dict:
    run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    if not (folder / "state.npz").is_file():
        return _failure(run)
    frozen = pickle.load((folder / "frozen.pkl").open("rb"))
    release = pickle.load((folder / "release.pkl").open("rb"))
    vector = np.load(folder / "state.npz")["x"]
    state = unpack_state(vector, frozen)
    box, original = [], residual_mod.energy_residual

    def record(*args, **kwargs):
        box.append([np.asarray(arg, dtype=float).copy() for arg in args])
        return original(*args, **kwargs)

    residual_mod.energy_residual = record
    try:
        result = evaluate_residual(vector, frozen, ledger=True)
    finally:
        residual_mod.energy_residual = original
    inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    body = {
        "status": run.get("status"), "reason": run.get("reason"), "rounds": run.get("rounds"),
        "iterations": run.get("iterations"), "elapsed_s": run.get("elapsed_s"),
        "ratios": run.get("ratios"), "balance": run.get("balance"), "nonnegative": run.get("nonnegative"),
        "measurements": run.get("measurements"), "restart": run.get("restart"),
        "exchange_max_relative": max((item["max_relative"] for item in (run.get("diagnostics") or {}).get("bed_exchange") or []), default=None),
        "bottom_relative": (run.get("diagnostics") or {}).get("bottom_relative"),
        "m_inert_min_kg": float(np.min(inert)), "m_dot_ab_min_kg_s": float(np.min(frozen.m_dot_ab_kg_s)),
        "k_w": float(frozen.k_w_w_m2_k),
        "release": {"water": _zones(release.water_kg_s), "char": _zones(release.char_kg_s),
                    "fuel_exit": _zones(release.undried_exit_kg_s + release.dried_exit_kg_s)},
        "temperature_k": {"bed": state.bed_temperature_k.tolist(), "free": state.freeboard_temperature_k.tolist()},
        "o2_out_mol_s": {"bed": state.bed_gas_mol_s[:, :, INDEX["O2"]].sum(axis=1).tolist(),
                         "free": state.freeboard_gas_mol_s[:, INDEX["O2"]].tolist()},
        "h2o_out_mol_s": {"bed": state.bed_gas_mol_s[:, :, INDEX["H2O"]].sum(axis=1).tolist(),
                          "free": state.freeboard_gas_mol_s[:, INDEX["H2O"]].tolist()},
    }
    reactions = {}
    for item in result.ledger:
        for name in ("O2", "H2O"):
            value = float(item["q"].get(name, 0.0))
            if not value:
                continue
            key = (item["zone"], int(item["cell"]), item["phase"], item["reaction"], name)
            slot = reactions.setdefault(key, {"q_mol_s": 0.0, "heat_w": 0.0})
            slot["q_mol_s"] += value
            if name == "O2" and item["reaction"] in {"R5", "R6"}:
                slot["heat_w"] += _heat(item)
    body["reactions"] = [{"zone": k[0], "cell": k[1], "phase": k[2], "reaction": k[3], "species": k[4], **v}
                         for k, v in sorted(reactions.items())]
    enthalpy = []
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
            enthalpy.append({"zone": zone, "cell": cell, "T_K": float(temperature[cell]), "Q_W": float(wall[cell]),
                             "gas_net_W": gas_up - gas_below - gas_ext,
                             "solid_net_W": (float(up[cell]) - gas_up) + float(down[cell]) + float(out[cell]) - (below - gas_below) - above - (float(external[cell]) - gas_ext)})
    body["enthalpy"] = enthalpy
    body["wall_w"] = {"bed": float(box[0][5].sum()), "free": float(box[1][5].sum()),
                      "total": float(box[0][5].sum() + box[1][5].sum())}
    return body


def main() -> int:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError("TIMEOUT 300 s")))
    signal.alarm(300)
    points = {name: _pack(folder) for name, folder in POINTS if (folder / "run.json").is_file()}
    hashes = {}
    for path in (ROOT / "data/cases/vtt_pressurized.json", OUT.parent / "run.py", OUT.parent / "ledger.py",
                 ROOT / "hamel/solver/precalc.py", ROOT / "hamel/solver/driver.py", ROOT / "hamel/solver/initial.py",
                 ROOT / "docs/adr/0060-restart-and-exchange-continuation.md",
                 ROOT / "reports/t34-bed-solid-exchange/ledger.json", SCRATCH / "1x/state.npz", SCRATCH / "1x/run.json"):
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    for name, folder in POINTS:
        for item in ("state.npz", "frozen.pkl", "release.pkl", "run.json"):
            if (folder / item).is_file():
                hashes[str((folder / item).relative_to(ROOT))] = hashlib.sha256((folder / item).read_bytes()).hexdigest()
    ledger = {
        "head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "commands": [".venv/bin/python reports/t35-bed-exchange-coupled-diagnostic/run.py 1", ".venv/bin/python reports/t35-bed-exchange-coupled-diagnostic/run.py continue", ".venv/bin/python reports/t35-bed-exchange-coupled-diagnostic/run.py jump 2.0 1.25", ".venv/bin/python reports/t35-bed-exchange-coupled-diagnostic/ledger.py"],
        "hashes": hashes, "points": points,
    }
    signal.alarm(0)
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    brief = {name: {key: item.get(key) for key in ("status", "rounds", "reason")} for name, item in points.items()}
    for name, item in points.items():
        if "release" in item:
            brief[name].update(bed7_water=item["release"]["water"]["share"]["bed_7"],
                               bed7_char=item["release"]["char"]["share"]["bed_7"],
                               h2o_bed0=item["h2o_out_mol_s"]["bed"][0], h2o_free7=item["h2o_out_mol_s"]["free"][7],
                               o2_bed7=item["o2_out_mol_s"]["bed"][7])
    print(json.dumps(brief, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
