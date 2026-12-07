"""T35 离线对账。硬超时 300 s。不重解。"""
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
T34 = ROOT / "reports" / "t34-bed-solid-exchange" / "ledger.json"
OUT = Path(__file__).resolve().parent / "ledger.json"
INDEX = {name: i for i, name in enumerate(GAS_SPECIES)}
AMBIENT = 298.15
KEYS = ("bed_7", "bed_6", "bed_7_6", "bed_5_to_top", "above_bed")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _zones(values) -> dict:
    values = np.asarray(values, dtype=float)
    if values.ndim > 1:
        values = values.sum(axis=1)
    bed = values[-8:]
    total = float(np.sum(values))
    parts = {"bed_7": float(bed[7]), "bed_6": float(bed[6]), "bed_7_6": float(bed[7] + bed[6]),
             "bed_5_to_top": float(np.sum(bed[:6])), "above_bed": float(np.sum(values[:-8])), "total": total}
    parts["share"] = {key: (parts[key] / total if total else 0.0) for key in KEYS}
    return parts


def _heat(record) -> float:
    stoich = reaction_stoichiometry(record["reaction"], phi_c=record["phi"], tar=record["tar"])
    extent = next(record["q"][name] / nu for name, nu in stoich.items() if nu)
    return sum(nu * enthalpy_j_mol("C_gr" if name == "C" else name, AMBIENT) * extent for name, nu in stoich.items())


def _pack(folder: Path) -> dict:
    run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    frozen = pickle.load((folder / "frozen.pkl").open("rb"))
    vector = np.load(folder / "state.npz")["x"]
    state = unpack_state(vector, frozen)
    release = pickle.load((folder / "release.pkl").open("rb"))
    box = []
    original = residual_mod.energy_residual

    def record(*args, **kwargs):
        box.append([np.asarray(arg, dtype=float).copy() for arg in args])
        return original(*args, **kwargs)

    residual_mod.energy_residual = record
    try:
        result = evaluate_residual(vector, frozen, ledger=True)
    finally:
        residual_mod.energy_residual = original
    inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    gas = {name: np.asarray(release.gas_mol_s[name], dtype=float) for name in release.gas_mol_s}
    pyro = sum(gas.values())
    body = {
        "status": run.get("status"), "reason": run.get("reason"), "rounds": run.get("rounds"),
        "iterations": run.get("iterations"), "elapsed_s": run.get("elapsed_s"),
        "ratios": run.get("ratios"), "balance": run.get("balance"), "nonnegative": run.get("nonnegative"),
        "measurements": run.get("measurements"),
        "exchange_max_relative": max((item["max_relative"] for item in (run.get("diagnostics") or {}).get("bed_exchange") or []), default=None),
        "exchange_calls": (run.get("diagnostics") or {}).get("bed_exchange"),
        "bottom_relative": (run.get("diagnostics") or {}).get("bottom_relative"),
        "m_inert_min_kg": float(np.min(inert)), "m_dot_ab_min_kg_s": float(np.min(frozen.m_dot_ab_kg_s)),
        "k_w": float(frozen.k_w_w_m2_k),
        "release": {
            "water": _zones(release.water_kg_s), "char": _zones(release.char_kg_s),
            "pyro_gas_mol_s": _zones(pyro),
            "fuel_exit": _zones(release.undried_exit_kg_s + release.dried_exit_kg_s),
        },
        "temperature_k": {
            "bed": state.bed_temperature_k.tolist(), "free": state.freeboard_temperature_k.tolist(),
        },
        "o2_out_mol_s": {
            "bed": state.bed_gas_mol_s[:, :, INDEX["O2"]].sum(axis=1).tolist(),
            "free": state.freeboard_gas_mol_s[:, INDEX["O2"]].tolist(),
        },
        "h2o_out_mol_s": {
            "bed": state.bed_gas_mol_s[:, :, INDEX["H2O"]].sum(axis=1).tolist(),
            "free": state.freeboard_gas_mol_s[:, INDEX["H2O"]].tolist(),
        },
    }
    reactions = {}
    for item in result.ledger:
        species = item["q"]
        for name in ("O2", "H2O"):
            value = float(species.get(name, 0.0))
            if not value:
                continue
            key = (item["zone"], int(item["cell"]), item["phase"], item["reaction"], name)
            slot = reactions.setdefault(key, {"q_mol_s": 0.0, "heat_w": 0.0})
            slot["q_mol_s"] += value
            if name == "O2" and item["reaction"] in {"R5", "R6"}:
                slot["heat_w"] += _heat(item)
    body["reactions"] = [
        {"zone": key[0], "cell": key[1], "phase": key[2], "reaction": key[3], "species": key[4], **value}
        for key, value in sorted(reactions.items())
    ]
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
            enthalpy.append({
                "zone": zone, "cell": cell, "T_K": float(temperature[cell]), "Q_W": float(wall[cell]),
                "gas_net_W": gas_up - gas_below - gas_ext,
                "solid_net_W": (float(up[cell]) - gas_up) + float(down[cell]) + float(out[cell]) - (below - gas_below) - above - (float(external[cell]) - gas_ext),
            })
    body["enthalpy"] = enthalpy
    body["wall_w"] = {"bed": float(box[0][5].sum()), "free": float(box[1][5].sum()), "total": float(box[0][5].sum() + box[1][5].sum())}
    return body


def main() -> int:
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError("TIMEOUT 300 s")))
    signal.alarm(300)
    solved = {}
    for label in ("1x", "2x"):
        folder = SCRATCH / label
        if not (folder / "run.json").is_file():
            continue
        if (folder / "state.npz").is_file():
            solved[label] = _pack(folder)
            continue
        run = json.loads((folder / "run.json").read_text(encoding="utf-8"))
        row = (run.get("diagnostics") or {}).get("rounds") or [{}]
        newton = (row[0].get("newton") or [None])[-1] or {}
        solved[label] = {
            "status": run.get("status"), "reason": run.get("reason"), "rounds": run.get("rounds"),
            "iterations": run.get("iterations"), "elapsed_s": run.get("elapsed_s"),
            "exchange_max_relative": max((item["max_relative"] for item in (run.get("diagnostics") or {}).get("bed_exchange") or []), default=None),
            "exchange_calls": (run.get("diagnostics") or {}).get("bed_exchange"),
            "stopped": {"inner": row[0].get("inner"), "merit": newton.get("merit"), "blocks": newton.get("blocks"),
                        "jacobian_ok": newton.get("jacobian_ok"), "final_check_ok": (newton.get("final_check") or {}).get("ok")},
        }
    frozen = json.loads(T34.read_text(encoding="utf-8"))["factors"]
    ledger = {
        "head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "command": ".venv/bin/python reports/t35-bed-exchange-coupled-diagnostic/run.py <1|2>",
        "ledger_command": ".venv/bin/python reports/t35-bed-exchange-coupled-diagnostic/ledger.py",
        "hashes": {str(path.relative_to(ROOT)): _sha(path) for path in (
            ROOT / "data" / "cases" / "vtt_pressurized.json",
            ROOT / "reports" / "t35-bed-exchange-coupled-diagnostic" / "run.py",
            ROOT / "reports" / "t35-bed-exchange-coupled-diagnostic" / "ledger.py",
            ROOT / "hamel" / "solver" / "precalc.py", ROOT / "hamel" / "solver" / "driver.py",
            ROOT / "hamel" / "solver" / "initial.py", T34,
            ROOT / ".scratch" / "t31" / "state.npz", ROOT / ".scratch" / "t31" / "run.json",
        ) if path.is_file()},
        "t34_frozen_share": {factor: {name: item["release"][name]["share"] for name in ("char_kg_s", "water_kg_s")}
                             for factor, item in frozen.items()},
        "runs": solved,
    }
    for label, folder in (("1x", SCRATCH / "1x"), ("2x", SCRATCH / "2x")):
        for name in ("state.npz", "frozen.pkl", "release.pkl", "run.json"):
            path = folder / name
            if path.is_file():
                ledger["hashes"][f".scratch/t35/{label}/{name}"] = _sha(path)
    signal.alarm(0)
    OUT.write_text(json.dumps(ledger, ensure_ascii=False, indent=1), encoding="utf-8")
    brief = {}
    for label, item in solved.items():
        brief[label] = {"status": item["status"], "rounds": item["rounds"], "reason": item.get("reason")}
        if "release" in item:
            brief[label].update(bed7_water=item["release"]["water"]["share"]["bed_7"],
                                bed7_char=item["release"]["char"]["share"]["bed_7"],
                                h2o_bed0=item["h2o_out_mol_s"]["bed"][0], h2o_free7=item["h2o_out_mol_s"]["free"][7])
    print(json.dumps(brief, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
