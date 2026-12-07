"""T34：冻结态释放的 1×、2×、4×。不跑预计算，不迭代求解。硬超时 300 s。"""
from __future__ import annotations

import ast
import hashlib
import json
import signal
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from hamel.cases.config import SolverConfig  # noqa: E402
from hamel.pyrolysis.particle import lignite_particle_properties, particle_release_times  # noqa: E402
from hamel.pyrolysis.release import FuelTransport, release_distribution  # noqa: E402
from hamel.pyrolysis.yields import PYROLYSIS_GAS_SPECIES, lignite_yields  # noqa: E402
from hamel.solver.precalc import _bounds  # noqa: E402

SCRATCH = ROOT / ".scratch" / "t31"
OUT = Path(__file__).resolve().parent
INPUT_COMMIT = "38ab7c9a812ecfb495ee44a62f24a43dcac10f4f"
SOLVER_FIELDS = (
    "pyrolysis_radial_intervals", "pyrolysis_time_rtol", "pyrolysis_activation_nodes",
    "pyrolysis_tail_delta_t_k", "pyrolysis_initial_shell_fraction",
)
CASE_FIELDS = (
    "fuel_mass_flow", "fuel_feed_height", "ash_mass_fraction_wf", "volatiles_mass_fraction_waf",
    "moisture_mass_fraction", "carbon_mass_fraction_wf", "hydrogen_mass_fraction_wf",
    "oxygen_mass_fraction_wf", "nitrogen_mass_fraction_wf", "sulfur_mass_fraction_wf",
    "fuel_size_class_mass_fractions", "fuel_size_class_diameters", "cell_heights",
    "solid_feed_temperature", "pressure",
)
PYRO_KEYS = (
    "diameter_m", "temperature_k", "pressure_pa", "moisture_mass_fraction", "feed_temperature_k",
    "gas", "relative_velocity_m_s", "ultimate_volatile_mass_fraction",
)


class _Timeout(BaseException):
    pass


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _git(*args: str) -> str:
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def _show(spec: str) -> str:
    return _git("show", f"{INPUT_COMMIT}:{spec}")


def _field(doc: dict, name: str):
    case, fuel = doc["cases"]["1"], doc["fuels"][doc["cases"]["1"]["fuel_id"]]
    for container in (case, fuel, doc.get("shared", {})):
        obj = container.get(name) if isinstance(container, dict) else None
        if isinstance(obj, dict) and "status" in obj:
            if obj.get("status") == "missing" or obj.get("value") is None:
                return None
            return obj["value"]
    return None


def _solver_from_commit() -> tuple[SolverConfig, dict]:
    text = _show("hamel/cases/config.py")
    found = {}
    for name in SOLVER_FIELDS:
        line = next(item for item in text.splitlines() if item.startswith(f"    {name}:"))
        found[name] = ast.literal_eval(line.split("=", 1)[1].strip())
    return SolverConfig(**{name: found[name] for name in SOLVER_FIELDS}), found


def _flows(frozen) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    mass = np.asarray(frozen.geometric_mass_kg, dtype=float)
    up = np.asarray(frozen.k_auf_per_s, dtype=float) * mass
    down = np.asarray(frozen.m_dot_ab_kg_s, dtype=float)
    return up, down, mass


def _perturb(up, down, mass, factor: float) -> tuple[np.ndarray, np.ndarray, list]:
    """床内界面各加 (m-1)·min(J↑,J↓)。床 0 上沿与床底下行不动。"""
    risen, fallen = up.copy(), down.copy()
    rows = []
    for upper in range(up.size - 1):
        lower = upper + 1
        ascent, descent = float(up[lower]), float(down[upper])
        extra = (factor - 1.0) * min(ascent, descent)
        risen[lower] = ascent + extra
        fallen[upper] = descent + extra
        base, new = ascent - descent, float(risen[lower] - fallen[upper])
        relative = abs(new - base) / abs(base) if base != 0.0 else abs(new - base)
        rows.append({"upper": upper, "lower": lower, "J_up": ascent, "J_down": descent,
                     "net": base, "net_new": new, "relative": relative})
    if risen[0] != up[0] or fallen[-1] != down[-1]:
        raise RuntimeError("床面抛出或床底下行被改动")
    return risen / mass, fallen / mass, rows


def _zones(values: np.ndarray) -> dict:
    bed = np.asarray(values, dtype=float)[-8:]
    free = float(np.sum(values[:-8]))
    total = float(np.sum(values))
    parts = {"bed_7": float(bed[7]), "bed_6": float(bed[6]), "bed_7_6": float(bed[7] + bed[6]),
             "bed_5_to_top": float(np.sum(bed[:6])), "above_bed": free, "total": total}
    parts["share"] = {key: (parts[key] / total if total else 0.0) for key in
                      ("bed_7", "bed_6", "bed_7_6", "bed_5_to_top", "above_bed")}
    return parts


def _release_at(kwargs, k_up, k_down, k_exit):
    cells = kwargs["upward"].shape[0]
    upward, downward, leaving = np.zeros((cells, 1)), np.zeros((cells, 1)), np.zeros((cells, 1))
    upward[-8:, 0], downward[-8:, 0], leaving[-8:, 0] = k_up, k_down, k_exit
    full = {**kwargs, "k_up_per_s": np.repeat(upward, kwargs["feed_kg_s"].size, axis=1),
            "k_down_per_s": np.repeat(downward, kwargs["feed_kg_s"].size, axis=1),
            "k_exit_per_s": np.repeat(leaving, kwargs["feed_kg_s"].size, axis=1)}
    full.pop("upward")
    return release_distribution(**full)


def _pack(result) -> dict:
    char = np.sum(result.char_kg_s, axis=1)
    water = np.asarray(result.water_kg_s, dtype=float)
    gas = {name: np.asarray(result.gas_mol_s[name], dtype=float) for name in PYROLYSIS_GAS_SPECIES}
    fuel = np.sum(result.undried_exit_kg_s + result.dried_exit_kg_s, axis=1)
    body = {"char_kg_s": _zones(char), "water_kg_s": _zones(water), "fuel_exit_kg_s": _zones(fuel),
            "gas_mol_s": {name: _zones(gas[name]) for name in PYROLYSIS_GAS_SPECIES}}
    body["cells"] = {"char_kg_s": char.tolist(), "water_kg_s": water.tolist(),
                     "fuel_exit_kg_s": fuel.tolist(),
                     "gas_mol_s": {name: gas[name].tolist() for name in PYROLYSIS_GAS_SPECIES}}
    return body


def _expire(signum, frame):
    raise _Timeout()


def main() -> int:
    signal.signal(signal.SIGALRM, _expire)
    signal.setitimer(signal.ITIMER_REAL, 300.0)
    missing = []
    files = {name: SCRATCH / name for name in ("state.npz", "frozen.pkl", "run.json")}
    if any(not path.is_file() for path in files.values()):
        missing.append("scratch 文件 state.npz、frozen.pkl 或 run.json")
    record = json.loads(files["run.json"].read_text()) if not missing else {}
    pyro = (((record.get("diagnostics") or {}).get("final") or {}).get("sensitivity") or {}).get("pyrolysis")
    if not isinstance(pyro, dict):
        missing.append("diagnostics.final.sensitivity.pyrolysis")
    else:
        missing.extend(key for key in PYRO_KEYS if key not in pyro)
    doc = json.loads(_show("data/cases/vtt_pressurized.json"))
    case = {name: _field(doc, name) for name in CASE_FIELDS}
    missing.extend(name for name, value in case.items() if value is None)
    if missing:
        print(json.dumps({"stopped": missing}, ensure_ascii=False, indent=1))
        return 2
    paired = {"moisture_mass_fraction": "moisture_mass_fraction",
              "ultimate_volatile_mass_fraction": "volatiles_mass_fraction_waf",
              "diameter_m": "fuel_size_class_diameters", "feed_temperature_k": "solid_feed_temperature",
              "pressure_pa": "pressure"}
    for name, key in paired.items():
        left, right = pyro[name], case[key]
        if not np.allclose(left, right):
            print(json.dumps({"stopped": [f"{name} 与工况文件不一致"]}, ensure_ascii=False))
            return 2
    import pickle
    with (SCRATCH / "frozen.pkl").open("rb") as handle:
        frozen = pickle.load(handle)
    drain = float(frozen.drain_ash_kg_s) + float(np.sum(frozen.drain_char_kg_s))
    if drain != 0.0:
        print(json.dumps({"stopped": ["k_exit 所用的上一轮排灰没有单独保存，冻结排灰不是 0"]}, ensure_ascii=False))
        return 2
    config, solver_values = _solver_from_commit()
    material = lignite_particle_properties()
    yields = lignite_yields(float(pyro["pressure_pa"]), float(pyro["temperature_k"]),
                            *(float(case[name]) for name in (
                                "carbon_mass_fraction_wf", "hydrogen_mass_fraction_wf", "oxygen_mass_fraction_wf",
                                "nitrogen_mass_fraction_wf", "sulfur_mass_fraction_wf", "ash_mass_fraction_wf")))
    taus = [particle_release_times(
        float(diameter), float(pyro["temperature_k"]), float(pyro["pressure_pa"]), float(pyro["moisture_mass_fraction"]),
        float(pyro["feed_temperature_k"]), {key: float(value) for key, value in pyro["gas"].items()},
        float(pyro["relative_velocity_m_s"]), float(pyro["ultimate_volatile_mass_fraction"]), material, config,
    ) for diameter in pyro["diameter_m"]]
    heights = np.asarray(case["cell_heights"], dtype=float)
    n_bed = int(np.sum(np.isclose(heights, heights[0])))
    holder = type("C", (), {"n_bed": n_bed, "n_free": int(heights.size - n_bed),
                            "bed_cell_m": float(heights[0]), "free_cell_m": float(heights[n_bed])})()
    bottoms, tops = _bounds(holder)
    feed = float(case["fuel_mass_flow"]) * np.asarray(case["fuel_size_class_mass_fractions"], dtype=float)
    transport = FuelTransport(
        n_bed, np.asarray(frozen.hover), np.asarray(frozen.free_absent),
        np.asarray(frozen.a_free_per_s), np.asarray(frozen.b_free_per_s),
        np.asarray(frozen.c_up_per_s), np.asarray(frozen.c_down_per_s), closure=str(frozen.hover_closure),
    )
    kwargs = {"feed_kg_s": feed, "fuel_feed_height_m": float(case["fuel_feed_height"]),
              "cell_bottom_m": bottoms, "cell_top_m": tops, "upward": np.zeros((heights.size, 1)),
              "tau_dry_s": np.array([item.tau_dry_s for item in taus]),
              "tau_pyr_s": np.array([item.tau_pyr_s for item in taus]),
              "moisture_mass_fraction": float(pyro["moisture_mass_fraction"]),
              "ash_mass_fraction_wf": float(case["ash_mass_fraction_wf"]),
              "yields": yields, "temperature_k": float(pyro["temperature_k"]),
              "pressure_pa": float(pyro["pressure_pa"]), "transport": transport}
    up, down, mass = _flows(frozen)
    factors = {}
    for factor in (1.0, 2.0, 4.0):
        k_up, k_down, rows = _perturb(up, down, mass, factor)
        if k_up[0] != up[0] / mass[0]:
            print(json.dumps({"stopped": ["床 0 上沿抛出被改动"]}, ensure_ascii=False))
            return 2
        if any(row["relative"] > 1.0e-12 for row in rows):
            print(json.dumps({"stopped": ["净流相对差超过 1e-12"], "rows": rows}, ensure_ascii=False))
            return 2
        zero = np.zeros_like(k_up)
        factors[f"{factor:g}x"] = {"interfaces": rows, "release": _pack(_release_at(kwargs, k_up, k_down, zero))}
    ledger = {
        "code": {"head": _git("rev-parse", "HEAD"),
                 "hamel_at": _git("rev-parse", "HEAD:hamel/pyrolysis/release.py"),
                 "input_commit": INPUT_COMMIT,
                 "input_commit_record": "run.json 未内嵌 SHA。T31 交付提交见 docs/STATUS.md，本脚本从该提交只读工况与 SolverConfig。"},
        "files": {name: _sha(path) for name, path in files.items()},
        "case_blob": _git("rev-parse", f"{INPUT_COMMIT}:data/cases/vtt_pressurized.json"),
        "sources": {
            "particle_release_times": "diagnostics.final.sensitivity.pyrolysis，即 precalc._release 返回的 inputs",
            "SolverConfig": {name: solver_values[name] for name in SOLVER_FIELDS},
            "lignite_yields": "温度、压力用上述 inputs；元素与灰用 38ab7c9 的 vtt_pressurized.json 工况 1 / rhein_braunkohle",
            "fuel_feed_height_m": case["fuel_feed_height"],
            "feed_kg_s": feed.tolist(),
            "k_exit_per_s": "0。冻结 drain_ash 与 drain_char 之和为 0，φ = 1 时 precalc 不设排出系数",
            "bed_flows": "frozen.k_auf_per_s × geometric_mass_kg 与 m_dot_ab_kg_s",
            "freeboard": "frozen 的 hover、free_absent、a_free、b_free、c_up、c_down，三档相同",
        },
        "pyrolysis_inputs": pyro,
        "yields": {"x_char": yields.x_char, "x_tar": yields.x_tar},
        "tau_dry_s": kwargs["tau_dry_s"].tolist(),
        "tau_pyr_s": kwargs["tau_pyr_s"].tolist(),
        "baseline_kg_s": {"up": up.tolist(), "down": down.tolist(), "mass": mass.tolist()},
        "factors": factors,
    }
    (OUT / "ledger.json").write_text(json.dumps(ledger, ensure_ascii=False, indent=1), encoding="utf-8")
    signal.setitimer(signal.ITIMER_REAL, 0.0)
    print(json.dumps({key: {name: item["release"]["char_kg_s"]["share"][name] for name in
                            ("bed_7", "bed_6", "bed_7_6", "bed_5_to_top", "above_bed")}
                      for key, item in factors.items()}, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except _Timeout:
        print(json.dumps({"stopped": ["TIMEOUT 300 s"]}, ensure_ascii=False))
        raise SystemExit(2)
