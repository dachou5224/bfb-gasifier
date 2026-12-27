"""外层对齐与工况求解。每轮重算预计算，内层从上一轮单元解出发。
求解手段：ADR 0012；ADR 0017 第 10、14 项；ADR 0035 第 2 项；ADR 0045；ADR 0054；ADR 0056；ADR 0068。
"""
from __future__ import annotations

import pickle
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from hamel.cases.assemble import assemble_case
from hamel.cases.config import SolverConfig
from hamel.cases.balance import ElementStream, external_balance
from hamel.properties import (
    ash_specific_heat_j_per_kg_k, char_specific_enthalpy_j_per_kg,
    enthalpy_j_mol, gas_constant_j_mol_k, molar_mass_kg_mol,
)
from hamel.properties.data import GAS_SPECIES, atomic_weight, atoms
from hamel.kinetics.homogeneous import CORELLA_CHECK_K
from hamel.solver.frozen import AssemblyError, bounded_share, FreeboardDomainError, TrialNotEvaluable
from hamel.solver.inert_balance import ASH_RELATIVE_TOLERANCE
from hamel.solver.sensitivity import bubble_balance_ratio, redirect_feedback
from hamel.solver.gates import (
    OuterMonitor, ResidualBlocks, ash_met, balance_met, block_ratios, inner_met, outer_met,
)
from hamel.solver.initial import DomainRejected, InitialStateError, construct
from hamel.solver.newton import SolveTimeout, build_rule, build_transform, damped_newton, normalized_merit
from hamel.solver.precalc import PrecalcError, precalculate
from hamel.solver.residual import evaluate_residual, wall_area_m2
from hamel.solver.vector import PathPeaks, ReactorState, jacobian_layout, pack_state, unknown_slots, unpack_state

# ADR 0029。不是新的阈值。
_AMBIENT_K = 298.15
# ADR 0059 第 4 项要报告的下界：900 °C 是 Corella 原表上界（ADR 0010 第 9 条）。
_CORELLA_UPPER_K = 900.0 + 273.15
_WALL_RELATIVE = 1.0e-4
_DRY_GAS = ("CO", "CO2", "CH4", "C2H4", "C6H6", "C10H8")
# 求解手段：ADR 0056。0,3 取自 S18，是 φ_init 的上限，不是为本工况另选。
PHI_INIT_CAP = 0.3
_RELAX_FROM = 4
_STATE_ARRAYS = (
    "bed_gas_mol_s", "freeboard_gas_mol_s", "bed_temperature_k", "freeboard_temperature_k",
    "bed_char_kg", "freeboard_char_free_kg", "freeboard_char_hover_kg",
    "freeboard_ash_free_kg", "freeboard_ash_hover_kg",
)


def copy_reactor_state(state: ReactorState) -> ReactorState:
    """复制九个同形数组。求解手段：ADR 0068。"""
    return ReactorState(*(np.array(getattr(state, name), copy=True) for name in _STATE_ARRAYS))


def project_inactive_slots(state: ReactorState, frozen) -> ReactorState:
    """按已知冻结量把不存在的自由态、悬停态槽置零。求解手段：ADR 0068。"""
    out = copy_reactor_state(state)
    absent = np.asarray(frozen.free_absent, dtype=bool)
    hover = np.asarray(frozen.hover, dtype=bool)
    out.freeboard_char_free_kg[absent] = 0.0
    out.freeboard_ash_free_kg[absent] = 0.0
    out.freeboard_char_hover_kg[~hover] = 0.0
    out.freeboard_ash_hover_kg[~hover] = 0.0
    return out


def mix_precalc_input(previous: ReactorState, solved: ReactorState, omega: float, frozen) -> ReactorState:
    """物理单位混合后再按本轮冻结量投影。ω=1 直接返回真实解副本。求解手段：ADR 0068。"""
    if float(omega) == 1.0:
        return copy_reactor_state(solved)
    mixed = copy_reactor_state(previous)
    weight = float(omega)
    for name in _STATE_ARRAYS:
        old = np.asarray(getattr(previous, name), dtype=float)
        new = np.asarray(getattr(solved, name), dtype=float)
        setattr(mixed, name, old + weight * (new - old))
    return project_inactive_slots(mixed, frozen)


@dataclass
class SolveResult:
    status: str
    reason: str
    rounds: int = 0
    iterations: int = 0
    ratios: dict = field(default_factory=dict)
    balance: dict | None = None
    nonnegative: bool | None = None
    measurements: dict | None = None
    diagnostics: dict = field(default_factory=dict)
    x: np.ndarray | None = None


def solve_aligned(refresh, evaluate, prepare, monitor_from, consistent, config, deadline=None, journal=None, gate_from=2, switch_at=None, first_config=None, extra_gate=None) -> SolveResult:
    """refresh(x, round, consistency) 给出本轮起点。x 为 None 时是第一次。
    (a) 比较相邻两轮结束时的监测量。(b) 用最终单元解重算预计算，再查内层门。
    """
    diagnostics = {"rounds": []}
    x = None
    previous = None
    refs = None
    iterations = 0
    for round_index in range(1, int(config.outer_round_limit) + 1):
        _clock(deadline)
        try:
            opened = refresh(x, round_index, False)
        except PrecalcError as exc:
            return SolveResult("DOMAIN_STOP", _switch_note(exc, round_index, switch_at, True), round_index, iterations, diagnostics=diagnostics, x=x)
        blocks, scales, rule, refs = prepare(opened)
        mark = 0 if journal is None else len(journal.setdefault("iterations", []))
        # 核对绑定首次实际构造的雅可比，不绑定外层轮号：0 次内层迭代不消耗这次核对。ADR 0046 第 5 项。
        layout = None if journal is None else journal.get("jacobian_layout")
        verify = layout is not None and not journal.get("jacobian_verified")
        try:
            inner = damped_newton(
                opened.x, lambda trial, opened=opened: evaluate(trial, opened), scales,
                lambda residual, blocks=blocks: inner_met(residual, blocks, config.residual_tolerance),
                rule.trial, lambda residual, blocks=blocks: normalized_merit(residual, blocks),
                config if round_index > 1 or first_config is None else first_config, deadline, journal, blocks, layout, verify,
                rule.transform, rule.final, project=round_index >= 3,
            )
        except SolveTimeout:
            raise
        except PrecalcError as exc:
            return SolveResult("DOMAIN_STOP", _switch_note(exc, round_index, switch_at, True), round_index, iterations, diagnostics=diagnostics, x=x)
        iterations += inner.iterations
        row = {"round": round_index, "inner": inner.status, "reason": inner.reason, "info": opened.info}
        if journal is not None:
            row["newton"] = journal["iterations"][mark:]
            if journal.get("failure_npz"):
                diagnostics["failure_npz"] = journal["failure_npz"]
        diagnostics["rounds"].append(row)
        if inner.status != "CONVERGED":
            return SolveResult(inner.status, _switch_note(inner.reason, round_index, switch_at, False), round_index, iterations, diagnostics=diagnostics, x=inner.x)
        try:
            monitor = monitor_from(opened, inner.x)
        except TrialNotEvaluable as exc:
            return SolveResult("NOT_CONVERGED", str(exc), round_index, iterations, diagnostics=diagnostics, x=inner.x)
        aligned = previous is not None and round_index >= gate_from and outer_met(
            monitor, previous, m_dot_ref=refs[1], n_dot_ref=refs[0], m_tot=refs[3],
            temperature_tolerance=config.outer_temperature_tolerance_k, relative_tolerance=config.outer_relative_tolerance,
        ) and ash_met(monitor, ASH_RELATIVE_TOLERANCE)
        if extra_gate is not None:
            aligned = bool(extra_gate(round_index, monitor, previous, refs, aligned))
        if previous is not None:
            # 只报告：本轮外层判据的四个量，供交替诊断。不参与判定。
            row["outer"] = {
                "temperature_k": float(np.max(np.abs(monitor.temperature_k - previous.temperature_k))),
                "solid": float(np.max(np.abs(monitor.solid_flow_kg_s - previous.solid_flow_kg_s)) / refs[1]),
                "inventory": float(np.max(np.abs(monitor.inventory_kg - previous.inventory_kg)) / refs[3]),
                "gas": float(np.max(np.abs(monitor.gas_flow_mol_s - previous.gas_flow_mol_s)) / refs[0]),
            }
        diagnostics["rounds"][-1]["ash_relative"] = monitor.ash_relative
        previous = monitor
        x = inner.x
        if not aligned:
            continue
        try:
            checked = consistent(inner.x, round_index)
        except PrecalcError as exc:
            return SolveResult("DOMAIN_STOP", str(exc), round_index, iterations, diagnostics=diagnostics, x=inner.x)
        diagnostics["consistent_ash_relative"] = getattr(checked, "ash_relative", None)
        ash_relative = getattr(checked, "ash_relative", None)
        if ash_relative is not None and ash_relative >= ASH_RELATIVE_TOLERANCE:
            reason = (
                f"灰平衡复核未通过：|E − T| / T = {ash_relative:.3e} ≥ {ASH_RELATIVE_TOLERANCE:g}"
            )
            return SolveResult("NOT_CONVERGED", reason, round_index, iterations, diagnostics=diagnostics, x=inner.x)
        ratios = block_ratios(checked.residual, checked.blocks)
        if inner_met(checked.residual, checked.blocks, config.residual_tolerance):
            diagnostics["consistent"] = checked.info
            return SolveResult("CONVERGED", "", round_index, iterations, ratios, diagnostics=diagnostics, x=inner.x)
    return SolveResult("NOT_CONVERGED", "外层超过 outer_round_limit", int(config.outer_round_limit), iterations, diagnostics=diagnostics, x=x)


def solve_case(path, case_id: str = "1", *, adiabatic: bool = False, deadline=None, config: SolverConfig | None = None, artifact_dir=None, bed_exchange_factor: float = 1.0, wall_kw_bed_ratio: float = 1.0, r8_rate_scale: float = 1.0, restart=None, nested_start=None) -> SolveResult:
    """第 1 关入口。绝热对照传 adiabatic=True：k_W = 0，初值不扣散热。

    config 是 SolverConfig 副本。缺省时用工况装配的默认配置。
    restart 为 (state, frozen, release) 时从该收敛态进入外层，跳过初值构造和 φ_init。
    求解手段：CHARTER §5 的初值与延拓。缺省 restart 时路径与原先相同。
    wall_kw_bed_ratio 是诊断比值 k_W,bed/k_W,free，缺省 1.0 走均一 k_W 路径（ADR 0061）。
    r8_rate_scale 是 R8 反应进度的诊断乘子，缺省 1.0 走冻结速率（ADR 0063）。
    nested_start 是 T48/S16 独立嵌套起点（ADR 0064），与 restart 互斥；固定 φ_init=φ=1.0、gate_from=2、switch_at=None。
    """
    if restart is not None and nested_start is not None:
        raise AssemblyError("restart 与 nested_start 互斥")
    assembled = assemble_case(path, case_id)
    config = assembled.solver if config is None else config
    physical = assembled.physical
    n_ref, m_ref, q_ref = _references(physical)
    case_phi = bounded_share("fly_ash_fraction", _case_field(path, case_id, "fly_ash_fraction"), exclude_zero=True)
    phi_init = min(case_phi, PHI_INIT_CAP)
    switching = phi_init != case_phi
    holder = {"state": None, "reaction": None, "drain": 0.0, "fuel_return": 0.0, "release": None, "records": [], "redirect": (0.0, 0.0, 0.0, 0.0), "fine": None, "exchange": [],
              "precalc_input": None, "p_used": None, "relaxing": False, "withdrawn_round": None, "unrelaxed_done": 0}
    source = restart if restart is not None else nested_start
    if source is not None:
        if nested_start is not None:
            if case_phi != 1.0 or nested_start[1].n_bed != 16 or nested_start[1].n_freeboard != 16 or nested_start[1].fuel_feed_index() != 14:
                raise AssemblyError("nested_start 要求 16+16、fuel_feed_balance_index=14 且 φ=1.0")
            try:
                unpack_state(pack_state(nested_start[0], nested_start[1]), nested_start[1])
            except Exception as exc:
                raise AssemblyError(f"nested_start 状态形状或格号不符：{exc}") from exc
            phi_init, switching = 1.0, False
        else:
            phi_init, switching = case_phi, False  # 已在工况 φ 上的收敛态。CHARTER §5。
        state, frozen, release = source
        reaction, redirect = solid_feedback(state, frozen)
        holder.update(
            state=state, reaction=reaction, redirect=redirect, release=release,
            drain=float(frozen.drain_ash_kg_s + np.sum(frozen.drain_char_kg_s)),
            fuel_return=float(np.sum(frozen.fuel_down_free_kg_s[-1])),
            fine=float(frozen.bed_ash_fine_share),
        )
    journal = {"iterations": []}
    # ADR 0059 第 2a 项（2026-11-23 修订）：950 °C 只判最终解，路径上的峰值逐轮与全程报告。
    peaks, track = [], PathPeaks()
    if artifact_dir is not None:
        folder = Path(artifact_dir)
        folder.mkdir(parents=True, exist_ok=True)
        journal["failure_path"] = str(folder / "failure.npz")

    def _feedback(state):
        """从已解固相与它对应的冻结量更新床区反应汇与改送反馈。
        求解手段：ADR 0054 第 3 项（原 ADR 0052 第 1 项第 5 步）；PR #130 审查 P2。
        """
        if not holder["records"]:
            return
        reaction, redirect = solid_feedback(state, holder["records"][-1].frozen)
        holder["reaction"] = reaction
        holder["redirect"] = redirect

    def _precalc(iteration, consistency, state=None, drain=None):
        """一轮预计算。drain 给出时用收敛固相重算的排灰作 previous_drain_kg_s。

        求解手段：ADR 0054 第 3 项（回馈排灰；原 ADR 0052 第 1 项第 5 步）。
        """
        if state is not None:
            used = state
            _feedback(state)
        elif not consistency and holder.get("precalc_input") is not None:
            used = holder["precalc_input"]
        else:
            used = holder["state"]
        if drain is not None:
            holder["drain"] = float(drain[0] + np.sum(drain[1]))
        bed_return, _ash_out, fuel_out = redirect_feedback(config.hover_closure, holder["redirect"])
        result = precalculate(
            path, case_id, used, reaction_solid_kg_s=holder["reaction"],
            previous_drain_kg_s=holder["drain"], previous_fuel_return_kg_s=holder["fuel_return"],
            previous_release=holder["release"],
            adiabatic=adiabatic, iteration=iteration, consistency=consistency, solver=config,
            redirected_return_kg_s=bed_return, redirected_fuel_out_kg_s=fuel_out,
            previous_fine_share=holder["fine"],
            fly_ash_fraction=phi_init if holder["state"] is None and not consistency else case_phi,
            bed_exchange_factor=bed_exchange_factor,
            wall_kw_bed_ratio=wall_kw_bed_ratio,
            r8_rate_scale=r8_rate_scale,
        )
        audit = result.reported.get("bed_exchange")
        if audit is not None:
            holder["exchange"].append({"iteration": int(iteration), "consistency": bool(consistency), "max_relative": audit["max_relative"]})
        holder["drain"] = float(result.frozen.drain_ash_kg_s + result.frozen.drain_char_kg_s.sum())
        holder["fuel_return"] = float(result.frozen.fuel_down_free_kg_s[-1].sum())
        holder["release"] = result.solid_context.released
        # 上一次预计算的 w_f 传给下一次（含初值构造的交替与外层）。ADR 0055 第 3 项。
        holder["fine"] = float(result.frozen.bed_ash_fine_share)
        holder["records"].append(result)
        return result

    def _initial(iteration):
        """初值：焦油另加，固相、排灰与床区向下流按同一状态联立牛顿，再与预计算交替。求解手段：ADR 0054 第 3 项"""
        first = _precalc(iteration, False)
        loops: list = []
        # 先挂上空列表：交替中途停止时，已完成的记录仍写进报告。
        holder["initial"] = {"loops": loops, "note": "停止"}
        try:
            result, loops, note = construct(
                first, lambda state, drain: _precalc(iteration, False, state, drain), m_ref,
                gate=float(config.residual_tolerance), config=config, records=loops, path=track)
        except DomainRejected as exc:
            holder["initial"] = {"loops": loops, "note": f"停止：{exc.phase}的有效域拒绝"}
            raise PrecalcError(f"初值构造停止：{exc}") from exc
        except FreeboardDomainError as exc:
            holder["initial"] = {"loops": loops, "note": "停止：有效域拒绝"}
            raise PrecalcError(f"初值构造停止：有效域拒绝：{exc}") from exc
        except InitialStateError as exc:
            holder["initial"] = {"loops": loops, "note": "停止"}
            raise PrecalcError(f"初值构造停止：{exc}") from exc
        holder["initial"] = {"loops": loops, "note": note}
        return result

    def refresh(x, iteration, consistency):
        del x
        omega = float(config.outer_precalc_relax)
        if holder["state"] is None and not consistency:
            holder["precalc_input"] = None
            result = _initial(iteration)
            holder["p_used"] = copy_reactor_state(result.state)
            return _Opened(pack_state(result.state, result.frozen), _info(result))
        relaxing_now = (not consistency) and omega != 1.0 and iteration >= _RELAX_FROM and holder.get("withdrawn_round") is None
        if relaxing_now:
            holder["relaxing"] = True
            holder["precalc_input"] = holder["p_used"]
            holder["relax_input"] = copy_reactor_state(holder["p_used"])
            result = _precalc(iteration, False)
            # 牛顿起点必须是上一轮真实解，不能打包混合输入。ADR 0068 第 4 节。
            return _Opened(pack_state(holder["state"], result.frozen), _info(result))
        holder["precalc_input"] = None
        result = _precalc(iteration, consistency)
        holder["p_used"] = copy_reactor_state(result.state)
        holder["relax_input"] = copy_reactor_state(result.state)
        return _Opened(pack_state(result.state, result.frozen), _info(result))

    def evaluate(trial, opened):
        track.note(trial, holder["records"][-1].frozen)  # 第 2a 项：全程评价点，只报告
        return evaluate_residual(trial, holder["records"][-1].frozen).values

    def prepare(opened):
        frozen = holder["records"][-1].frozen
        blocks = _blocks(frozen, n_ref, m_ref, q_ref)
        m_tot = float(frozen.geometric_mass_kg.sum())
        slots = unknown_slots(frozen)
        transform = build_transform(slots, opened.x, n_ref)
        # 三层规则：τ = 系数·M_tot，τ_n = 系数·ṅ_ref。求解手段：ADR 0054 第 2 项。
        rule = build_rule(
            slots, frozen, transform,
            tau=float(config.stock_roundoff_relative) * m_tot,
            tau_n=float(config.stock_roundoff_relative) * n_ref,
        )
        journal["blocks"] = blocks
        journal["jacobian_layout"] = jacobian_layout(slots, frozen)
        journal["names"] = [slot.name for slot in slots]
        journal["explain"] = rule.explain
        bottom = opened.info.get("bottom_residual_kg_s")
        journal["bottom_norm"] = None if bottom is None else abs(float(bottom)) / m_ref
        return blocks, transform.scaled(_scales(frozen, n_ref, m_tot)), rule, (n_ref, m_ref, q_ref, m_tot)

    def monitor_from(opened, values):
        frozen = holder["records"][-1].frozen
        state = unpack_state(values, frozen)
        holder["state"] = state
        track.note(values, frozen)
        assembly = evaluate_residual(values, frozen)
        holder["reaction"] = -assembly.char_consumption_bed_kg_s.sum(axis=1)
        holder["redirect"] = _redirect_tuple(assembly)
        peaks.append({"round": len(peaks) + 1, **_peak_row(state.bed_temperature_k)})  # 第 2a 项：本轮内层收敛解
        omega = float(config.outer_precalc_relax)
        if holder.get("relaxing") and omega != 1.0:
            holder["p_used"] = mix_precalc_input(holder["relax_input"], state, omega, frozen)
        else:
            holder["p_used"] = copy_reactor_state(state)
        return _monitor(state, frozen, assembly)

    def extra_gate(round_index, monitor, previous, refs, aligned):
        del monitor, previous
        omega = float(config.outer_precalc_relax)
        if omega == 1.0 or round_index < _RELAX_FROM:
            return aligned
        frozen = holder["records"][-1].frozen
        step_ok = outer_met(
            _monitor(holder["state"], frozen), _monitor(holder["relax_input"], frozen),
            m_dot_ref=refs[1], n_dot_ref=refs[0], m_tot=refs[3],
            temperature_tolerance=config.outer_temperature_tolerance_k, relative_tolerance=config.outer_relative_tolerance,
        )
        if holder.get("relaxing"):
            if aligned and step_ok:
                holder["relaxing"] = False
                holder["withdrawn_round"] = int(round_index)
                holder["unrelaxed_done"] = 0
            return False
        if holder.get("withdrawn_round") is not None:
            holder["unrelaxed_done"] = int(holder.get("unrelaxed_done") or 0) + 1
            if holder["unrelaxed_done"] < 2:
                return False
        return aligned

    def consistent(values, iteration):
        state = unpack_state(values, holder["records"][-1].frozen)
        holder["state"] = state
        track.note(values, holder["records"][-1].frozen)
        result = _precalc(iteration, True)
        residual = evaluate_residual(pack_state(state, result.frozen), result.frozen)
        holder["redirect"] = _redirect_tuple(residual)
        holder["assembly"] = residual
        holder["final"] = result
        holder["state"] = state
        return _Checked(
            residual.values, _blocks(result.frozen, n_ref, m_ref, q_ref), _info(result),
            _ash_relative(state, result.frozen, residual),
        )

    # 仅标准冷启动第 1 轮用 cold_start_first_nu_max；restart/nested_start 不传。ADR 0066。
    first = None if source is not None else replace(config, nu_max=config.cold_start_first_nu_max)
    outcome = solve_aligned(refresh, evaluate, prepare, monitor_from, consistent, config, deadline, journal,
                            gate_from=3 if switching else 2, switch_at=2 if switching else None, first_config=first,
                            extra_gate=None if float(config.outer_precalc_relax) == 1.0 else extra_gate)
    outcome.diagnostics["initial"] = {**(holder.get("initial") or {}), "phi_init": phi_init, "phi": case_phi}
    if nested_start is not None:
        outcome.diagnostics["nested_initial"] = {
            "converged_restart": False, "mapped_initial": True, "phi_init": 1.0, "switching": False,
            "gate_from": 2, "switch_at": None, "cell_division": holder["records"][-1].reported.get("cell_division"),
        }
    for row in outcome.diagnostics.get("rounds") or []:
        if row.get("round") == 1:
            row["phi_init"], row["phi"] = phi_init, case_phi
        elif switching and row.get("round") == 2:
            row["switched"] = True
    outcome.diagnostics["final_check"] = journal.get("final_check")
    outcome.diagnostics["bed_peak_per_round"] = peaks  # 第 2a 项：逐轮峰值与全程评价点
    outcome.diagnostics["trial_bottom_peak_k"] = None if track.bottom_k == -np.inf else track.bottom_k
    outcome.diagnostics["trial_bed_peak_k"] = None if track.peak_k == -np.inf else track.peak_k
    if artifact_dir is not None and outcome.status == "DAMPING_FAILED" and holder["records"]:
        frozen_path = Path(artifact_dir) / "frozen.pkl"
        with frozen_path.open("wb") as handle:
            pickle.dump(holder["records"][-1].frozen, handle, protocol=pickle.HIGHEST_PROTOCOL)
        outcome.diagnostics["frozen_path"] = str(frozen_path)
    outcome.diagnostics["geldart"] = [item.geldart_record for item in holder["records"]]
    if holder["exchange"]:
        outcome.diagnostics["bed_exchange"] = holder["exchange"]
    outcome.diagnostics["adiabatic"] = adiabatic
    if holder["records"]:
        # ADR 0050 第 5 项：本次预计算的最大段数、归宿时刻最大值与 99 % 分位、最长的 (粒级, d, φ_S, 起点)。
        outcome.diagnostics["trajectory"] = holder["records"][-1].reported.get("trajectory")
        # ADR 0051 第 2 项：第 1 次预计算的 δ、μ 与逐 φ_p 的去向，只报告。
        outcome.diagnostics["hover_drift"] = holder["records"][0].reported.get("hover_drift")
    def fail(result, *, state=None, check=None):
        """ADR 0059 第 4 项：任何失败出口都打包已有路径记录。"""
        result.diagnostics["bed_temperature_peak"] = _path_peak(peaks, track, state=state, check=check)
        return result

    if outcome.status != "CONVERGED":
        if artifact_dir is not None and outcome.x is not None and holder["records"]:
            # 诊断用：外层未对齐时也保留最后一个状态与冻结量，供同倍率再启动。
            folder = Path(artifact_dir)
            folder.mkdir(parents=True, exist_ok=True)
            np.savez(folder / "state.npz", x=outcome.x)
            with (folder / "frozen.pkl").open("wb") as handle:
                pickle.dump(holder["records"][-1].frozen, handle, protocol=pickle.HIGHEST_PROTOCOL)
            with (folder / "release.pkl").open("wb") as handle:
                pickle.dump(holder["records"][-1].solid_context.released, handle, protocol=pickle.HIGHEST_PROTOCOL)
        return fail(outcome)
    result = holder["final"]
    state = holder["state"]
    # ADR 0058 第 2 项：极小负固相存量置零，在置零后的状态上重做 2(b) 与全部检验。
    try:
        values, report, reason = _floor_and_recheck(
            pack_state(state, result.frozen), result.frozen, config, consistent, outcome.rounds, outcome.ratios,
        )
    except PrecalcError as exc:
        return fail(SolveResult("DOMAIN_STOP", str(exc), outcome.rounds, outcome.iterations, diagnostics=outcome.diagnostics, x=outcome.x))
    outcome.diagnostics["negative_floor"] = report
    if reason:
        return fail(SolveResult("NOT_CONVERGED", reason, outcome.rounds, outcome.iterations, diagnostics=outcome.diagnostics, x=outcome.x))
    outcome.ratios = report["ratios_after"]
    result, state = holder["final"], holder["state"]
    outcome.x = pack_state(state, result.frozen)
    # ADR 0059 第 2 项（2026-11-23 修订）：950 °C 只判最终解；越界按 ADR 0022 C4 的收敛解分支停止。
    reason = converged_bed_peak_reason(state)
    if reason:
        return fail(SolveResult("NOT_CONVERGED", reason, outcome.rounds, outcome.iterations, diagnostics=outcome.diagnostics, x=outcome.x), state=state, check="rejected")
    heat = _wall_heat(state, result.frozen)
    gap_in, gap_out, inlet_mol = _streams(state, result.frozen, physical, holder.get("redirect"))
    gap = external_balance(gap_in, gap_out)
    outcome.balance = balance_met(gap, inlet_mol, heat, q_ref, config.element_balance_tolerance, config.energy_balance_tolerance)
    outcome.balance["heat_w"] = heat
    outcome.balance["k_w"] = float(result.frozen.k_w_w_m2_k)
    target = 0.0 if adiabatic else float(_case_heat(path, case_id))
    outcome.balance["heat_target_w"] = target
    outcome.balance["heat_relative"] = None if target <= 0.0 else abs(heat - target) / target
    bottom = abs(float(result.bottom_residual_kg_s)) / m_ref
    outcome.nonnegative = _nonnegative(state, result.frozen) and bottom <= config.residual_tolerance and np.all(result.frozen.m_dot_ab_kg_s >= 0.0)
    outcome.diagnostics["bottom_relative"] = bottom
    outcome.diagnostics["final"] = _with_sensitivity(_info(result), state, result.frozen, holder["assembly"])
    heights = np.full(state.freeboard_temperature_k.shape, float(result.frozen.freeboard_height_m))
    outcome.measurements = _measurements(state, physical, heights)
    heat_ok = adiabatic or (outcome.balance["heat_relative"] is not None and outcome.balance["heat_relative"] <= _WALL_RELATIVE)
    if not outcome.balance["ok"] or not outcome.nonnegative or not heat_ok:
        outcome.status = "NOT_CONVERGED"
        outcome.reason = "外部平衡、非负或壁面散热未通过"
        if artifact_dir is not None:
            # 诊断用：平衡门未过时也保留终态，供同倍率再启动。不改变判定与数值。
            folder = Path(artifact_dir)
            folder.mkdir(parents=True, exist_ok=True)
            np.savez(folder / "state.npz", x=outcome.x)
            with (folder / "frozen.pkl").open("wb") as handle:
                pickle.dump(result.frozen, handle, protocol=pickle.HIGHEST_PROTOCOL)
            with (folder / "release.pkl").open("wb") as handle:
                pickle.dump(result.solid_context.released, handle, protocol=pickle.HIGHEST_PROTOCOL)
        return fail(outcome, state=state, check="passed")
    # T31：只在通过 §2.1、2(b) 与 ADR 0059 检查线之后的收敛解上再评价一次，记录反应路径账。
    # 不进入牛顿迭代、雅可比、初值构造或任何试探路径；求解时间与数值不受影响。
    logged = evaluate_residual(pack_state(state, result.frozen), result.frozen, ledger=True)
    outcome.diagnostics["reaction_ledger"] = {
        "records": logged.ledger,
        "gas_suspension_mol_s": logged.gas_suspension_mol_s,
        "gas_bubble_mol_s": logged.gas_bubble_mol_s,
        "gas_free_mol_s": logged.gas_free_mol_s,
        "gas_exchange_mol_s": logged.gas_exchange_mol_s,
    }
    if artifact_dir is not None:
        folder = Path(artifact_dir)
        folder.mkdir(parents=True, exist_ok=True)
        np.savez(folder / "state.npz", x=outcome.x)
        with (folder / "frozen.pkl").open("wb") as handle:
            pickle.dump(result.frozen, handle, protocol=pickle.HIGHEST_PROTOCOL)
        with (folder / "release.pkl").open("wb") as handle:
            pickle.dump(result.solid_context.released, handle, protocol=pickle.HIGHEST_PROTOCOL)
    from tools.run_prep import attach_converged
    attach_converged(
        outcome, state, result.frozen, holder["assembly"], physical, result.reported,
        config, (n_ref, m_ref, q_ref),
    )
    return outcome


@dataclass
class _Opened:
    x: np.ndarray
    info: dict


@dataclass
class _Checked:
    residual: np.ndarray
    blocks: ResidualBlocks
    info: dict
    ash_relative: float | None = None


def solid_feedback(state, frozen):
    """从已解固相与冻结量取床区反应汇与改送流，供下一次预计算回馈。

    求解手段：ADR 0054 第 3 项（原 ADR 0052 第 1 项第 5 步）；PR #130 审查 P2。
    """
    assembly = evaluate_residual(pack_state(state, frozen), frozen)
    return -assembly.char_consumption_bed_kg_s.sum(axis=1), _redirect_tuple(assembly)


def _peak_row(temperature) -> dict:
    """床区温度快照：峰值、所在格、超 900／950 °C 的幅度。ADR 0059 第 2a、4 项。"""
    values = np.asarray(temperature, dtype=float)
    index, peak = int(np.argmax(values)), float(np.max(values))
    return {"peak_k": peak, "peak_c": peak - 273.15, "from_top": index + 1, "balance_index": index,
            "above_900c_k": max(peak - _CORELLA_UPPER_K, 0.0),
            "above_900c_cells": int(np.count_nonzero(values > _CORELLA_UPPER_K)),
            "above_950c_k": max(peak - CORELLA_CHECK_K, 0.0)}


def _path_peak(peaks, track, *, state=None, check=None) -> dict:
    """ADR 0059 第 2a、4 项：床区温度记录，收敛与失败同一结构。``state`` 给定时是终解（converged=True），
    否则取最后一轮并标 converged=False；``check`` 记检查线 rejected／passed／None（未执行）。"""
    if state is None:
        peak = dict(converged=False, above_900c_k=0.0, above_900c_cells=0, above_950c_k=0.0,
                    peak_k=None, peak_c=None, from_top=None, balance_index=None)
        peak.update({k: v for k, v in (peaks[-1] if peaks else {}).items() if k != "round"})
    else:
        peak = {"converged": True, **_peak_row(state.bed_temperature_k)}
    peak.update(per_round=list(peaks), check=check,
                trial_bottom_peak_k=None if track.bottom_k == -np.inf else track.bottom_k,
                trial_bed_peak_k=None if track.peak_k == -np.inf else track.peak_k,
                check_line_c=CORELLA_CHECK_K - 273.15)
    return peak


def converged_bed_peak_reason(state) -> str:
    """ADR 0059 第 2 项（2026-11-23 修订）：最终收敛解的床区峰值是否越过检查线。

    越界返回理由串（ADR 0022 C4 的收敛解分支：报告并停止，不截断温度）；未越界返回空串。
    速率式本身不设上限，所以这是唯一的温度越界判定点。
    """
    peak = _peak_row(state.bed_temperature_k)["peak_k"]
    if peak <= CORELLA_CHECK_K:
        return ""
    return (f"收敛解床区最高 {peak - 273.15:.6f} °C 高于 Corella 检查线 "
            f"{CORELLA_CHECK_K - 273.15:.0f} °C：工况超出动力学参数的适用范围")


def _references(physical):
    dry = float(physical.fuel_mass_flow) * (1.0 - float(physical.moisture_mass_fraction))
    steam = float(physical.steam_mass_flow) / molar_mass_kg_mol("H2O")
    gas = float(physical.primary_air_amount_flow) + float(physical.secondary_air_amount_flow)
    gas += float(physical.nitrogen_purge_volume_flow) + steam
    return gas, dry, float(physical.heating_value) * float(physical.fuel_mass_flow)


def _blocks(frozen, n_ref, m_ref, q_ref) -> ResidualBlocks:
    gas, solid, energy = [], [], []
    for slot in unknown_slots(frozen):
        (gas if slot.kind == "gas_outflow" else energy if slot.kind == "temperature" else solid).append(slot.index)
    return ResidualBlocks(np.array(gas), np.array(solid), np.array(energy), n_ref, m_ref, q_ref)


def _scales(frozen, n_ref, m_tot) -> np.ndarray:
    """固体尺度取 M_tot。解释性选择：ADR 0037。"""
    scale = np.empty(len(unknown_slots(frozen)))
    for slot in unknown_slots(frozen):
        if slot.kind == "gas_outflow":
            scale[slot.index] = n_ref
        elif slot.kind == "temperature":
            scale[slot.index] = 1.0
        else:
            scale[slot.index] = m_tot
    return scale


def _monitor(state, frozen, assembly=None) -> OuterMonitor:
    temperature = np.concatenate([state.freeboard_temperature_k, state.bed_temperature_k])
    elutriation = (frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]) * (
        state.freeboard_char_free_kg[0] + state.freeboard_ash_free_kg[0]
    )
    solid = np.concatenate([
        frozen.k_auf_per_s * frozen.geometric_mass_kg, frozen.m_dot_ab_kg_s, elutriation,
        np.zeros(1), frozen.drain_char_kg_s, np.array([frozen.drain_ash_kg_s]),
    ])
    inert = frozen.geometric_mass_kg - state.bed_char_kg.sum(axis=1) - frozen.fuel_bed_kg.sum(axis=1)
    gas = np.concatenate([state.bed_gas_mol_s.ravel(), state.freeboard_gas_mol_s.ravel(), _exchange(state, frozen).ravel()])
    ash = None if assembly is None else _ash_relative(state, frozen, assembly)
    return OuterMonitor(temperature, solid, np.concatenate([frozen.geometric_mass_kg, inert]), gas, ash)


def _ash_relative(state, frozen, assembly) -> float | None:
    """|E − T| / T。E 为内层解的顶部带出灰，闭合 C 含改送出口灰（ADR 0026 第 6 项）。ADR 0055 第 7 项。"""
    target = float(frozen.ash_target_kg_s)
    if not target > 0.0:
        return None
    top = float(np.sum(frozen.a_free_per_s[0] * state.freeboard_ash_free_kg[0]))
    if frozen.hover_closure == "C":
        top += float(assembly.redirect_ash_kg_s)
    return abs(top - target) / target


def _exchange(state, frozen):
    """与残差中的交换流同一式。ADR 0011 第 3 条。"""
    gas_r = gas_constant_j_mol_k()
    exchange = np.zeros_like(state.bed_gas_mol_s[:, 0])
    for cell in range(frozen.n_bed):
        exchange[cell] = frozen.k_bd_per_s[cell] * frozen.v_bubble_exchange_m3[cell] * (
            _concentration(state.bed_gas_mol_s[cell, 0], state.bed_temperature_k[cell], frozen.bed_pressure_pa[cell], gas_r)
            - _concentration(state.bed_gas_mol_s[cell, 1], state.bed_temperature_k[cell], frozen.bed_pressure_pa[cell], gas_r)
        )
    return exchange


def _concentration(flow, temperature, pressure, gas_r):
    total = float(np.sum(flow))
    if total <= 0.0:
        raise TrialNotEvaluable("气相总摩尔流不是正数，交换流没有定义")
    return flow / total * pressure / (gas_r * temperature)


def _wall_heat(state, frozen) -> float:
    total = 0.0
    pairs = (("bed", state.bed_temperature_k, frozen.bed_height_m), ("freeboard", state.freeboard_temperature_k, frozen.freeboard_height_m))
    ratio = float(getattr(frozen, "wall_kw_bed_ratio", 1.0))
    for zone, temperatures, height in pairs:
        coefficient = frozen.k_w_w_m2_k * (ratio if zone == "bed" else 1.0)
        for index, temperature in enumerate(temperatures):
            area = wall_area_m2(zone, index, len(temperatures), height, frozen.bed_diameter_m, frozen.freeboard_diameter_m)
            total += coefficient * area * (float(temperature) - _AMBIENT_K)
    return float(total)


def _negative_stocks(values, frozen, epsilon):
    """固相存量中 [−ε_0, 0) 的分量置零；低于 −ε_0 的只记录，不截断。解释性选择：ADR 0058 第 2 项。"""
    floor = float(epsilon)  # 合法范围由 SolverConfig 保证。
    vector, floored, below = np.array(values, dtype=float, copy=True), [], []
    for slot in unknown_slots(frozen):
        value = float(vector[slot.index])
        if slot.kind in ("gas_outflow", "temperature") or value >= 0.0:
            continue
        if value < -floor:
            below.append((slot.name, value))
            continue
        floored.append((slot.name, value))
        vector[slot.index] = 0.0
    return vector, floored, below


def _floor_and_recheck(values, frozen, config, consistent, round_index, before_ratios):
    """置零 [−ε_0, 0) 的固相存量并重做 2(b)。解释性选择：ADR 0058 第 2 项。"""
    floored_values, floored, below = _negative_stocks(values, frozen, config.final_negative_floor_kg)
    ratios = dict(before_ratios or {})
    report = {"applied": bool(floored), "count": len(floored), "components": floored, "below_floor": below, "ratios_before": ratios, "ratios_after": ratios}
    if not floored:
        return values, report, None
    checked = consistent(floored_values, round_index)
    report.update(ratios_after=block_ratios(checked.residual, checked.blocks), ash_after=checked.ash_relative)
    if checked.ash_relative is not None and checked.ash_relative >= ASH_RELATIVE_TOLERANCE:
        return floored_values, report, "置零后灰平衡复核未通过"
    if not inner_met(checked.residual, checked.blocks, config.residual_tolerance):
        return floored_values, report, "置零后 2(b) 复核未通过"
    return floored_values, report, None


def _nonnegative(state, frozen) -> bool:
    """最终解的非负（ADR 0012 第 4 项、ADR 0017 第 14 项）：按第 3 层、τ = τ_n = 0 判定，另查 T > 0。"""
    values = pack_state(state, frozen)
    rule = build_rule(unknown_slots(frozen), frozen, build_transform((), values, 1.0), tau=0.0, tau_n=0.0)
    temperature = np.concatenate([state.bed_temperature_k, state.freeboard_temperature_k])
    return bool(rule.final(values)["ok"]) and bool(np.all(temperature > 0.0)) and bool(np.all(np.isfinite(values)))


def _measurements(state, physical, freeboard_dh_m) -> dict:
    """验收量。解释性选择：ADR 0040。

    T̄_FRB = Σ T_i·Δh_i / Σ Δh_i，对自由空间全部 cell（含锥段）按高度加权。
    等高时公因子约去，用算术平均，与现行求值逐位相同。
    X_C = 自由空间出口气体（含焦油蒸气）中的碳 / 加入燃料中的碳。
    分母只计燃料碳；分子不计带出焦炭与排灰中的碳。
    """
    exit_flow = state.freeboard_gas_mol_s[0]
    total = float(np.sum(exit_flow))
    named = {name: float(exit_flow[GAS_SPECIES.index(name)]) / total for name in ("CO", "CO2", "H2", "CH4", "H2O")}
    carbon_out = sum(float(exit_flow[index]) * atoms(name).get("C", 0) for index, name in enumerate(GAS_SPECIES) if name in _DRY_GAS or atoms(name).get("C", 0))
    carbon_in = _fuel_moles(physical, float(physical.fuel_mass_flow))[0]
    temperatures = np.asarray(state.freeboard_temperature_k, dtype=float)
    heights = np.asarray(freeboard_dh_m, dtype=float)
    if heights.shape != temperatures.shape or heights.size < 1 or np.any(heights <= 0.0):
        raise TrialNotEvaluable("自由空间格子高度必须与气体温度一一对应，且为正")
    if np.all(heights == heights[0]):
        named["T_FRB_K"] = float(np.mean(temperatures))
    else:
        named["T_FRB_K"] = float(np.dot(temperatures, heights) / np.sum(heights))
    named["X_C"] = 100.0 * carbon_out / carbon_in
    return named


def _redirect_tuple(assembly) -> tuple:
    return (
        float(assembly.redirect_char_kg_s), float(assembly.redirect_ash_kg_s),
        float(assembly.redirect_fuel_kg_s), float(assembly.redirect_enthalpy_w),
    )
def _streams(state, frozen, physical, redirect=None):
    inlet = {name: 0.0 for name in ("C", "H", "O")}
    fuel_mass = float(frozen.fuel_feed_kg_s.sum())
    per_kg = _fuel_moles(physical, 1.0)
    for index, name in enumerate(("C", "H", "O")):
        inlet[name] += per_kg[index] * fuel_mass
    _add_gas(inlet, frozen.primary_feed_mol_s)
    _add_gas(inlet, frozen.secondary_feed_mol_s)
    outlet = {name: 0.0 for name in ("C", "H", "O")}
    _add_gas(outlet, state.freeboard_gas_mol_s[0])
    char_top = float(((frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]) * state.freeboard_char_free_kg[0]).sum())
    char_drain = float(frozen.drain_char_kg_s.sum())
    outlet["C"] += (char_top + char_drain) / (atomic_weight("C") * 1.0e-3)
    fuel_out = float(frozen.fuel_up_free_kg_s[0].sum() + frozen.fuel_exit_bed_kg_s.sum())
    for index, name in enumerate(("C", "H", "O")):
        outlet[name] += per_kg[index] * fuel_out
    inlet_h = _gas_enthalpy(frozen.primary_feed_mol_s, frozen.primary_temperature_k)
    inlet_h += _gas_enthalpy(frozen.secondary_feed_mol_s, frozen.secondary_temperature_k)
    inlet_h += _fuel_enthalpy(fuel_mass, frozen.fuel_feed_temperature_k, frozen)
    top = float(state.freeboard_temperature_k[0])
    outlet_h = _gas_enthalpy(state.freeboard_gas_mol_s[0], top)
    outlet_h += char_top * char_specific_enthalpy_j_per_kg(top)
    ash_top = float(((frozen.a_free_per_s[0] + frozen.a_hover_per_s[0]) * state.freeboard_ash_free_kg[0]).sum())
    outlet_h += ash_top * ash_specific_heat_j_per_kg_k() * (top - _AMBIENT_K)
    outlet_h += _fuel_enthalpy(float(frozen.fuel_up_free_kg_s[0].sum()), top, frozen)
    bottom = float(state.bed_temperature_k[-1])
    outlet_h += char_drain * char_specific_enthalpy_j_per_kg(bottom)
    outlet_h += float(frozen.drain_ash_kg_s) * ash_specific_heat_j_per_kg_k() * (bottom - _AMBIENT_K)
    outlet_h += _fuel_enthalpy(float(frozen.fuel_exit_bed_kg_s.sum()), bottom, frozen)
    if frozen.hover_closure == "C" and redirect is not None:
        char_mass, _ash_mass, fuel_mass, enthalpy = redirect
        outlet["C"] += char_mass / (atomic_weight("C") * 1.0e-3)
        for index, name in enumerate(("C", "H", "O")):
            outlet[name] += per_kg[index] * fuel_mass
        outlet_h += enthalpy
    return (
        [ElementStream(inlet, inlet_h)], [ElementStream(outlet, outlet_h)],
        (inlet["C"], inlet["H"], inlet["O"]),
    )


def _fuel_moles(physical, mass):
    moisture = float(physical.moisture_mass_fraction)
    dry = mass * (1.0 - moisture)
    water = mass * moisture
    carbon = dry * float(physical.carbon_mass_fraction_wf) / (atomic_weight("C") * 1.0e-3)
    hydrogen = dry * float(physical.hydrogen_mass_fraction_wf) / (atomic_weight("H") * 1.0e-3)
    hydrogen += 2.0 * water / molar_mass_kg_mol("H2O")
    oxygen = dry * float(physical.oxygen_mass_fraction_wf) / (atomic_weight("O") * 1.0e-3)
    oxygen += water / molar_mass_kg_mol("H2O")
    return carbon, hydrogen, oxygen


def _add_gas(total, flow) -> None:
    for index, name in enumerate(GAS_SPECIES):
        for element, count in atoms(name).items():
            if element in total:
                total[element] += float(flow[index]) * count


def _gas_enthalpy(flow, temperature) -> float:
    return float(sum(float(flow[index]) * enthalpy_j_mol(name, temperature) for index, name in enumerate(GAS_SPECIES) if float(flow[index])))


def _fuel_enthalpy(mass, temperature, frozen) -> float:
    sensible = frozen.fuel_formation_j_per_kg + frozen.fuel_heat_capacity_j_per_kg_k * (float(temperature) - _AMBIENT_K)
    return float(mass) * sensible

def _info(result) -> dict:
    frozen = result.frozen
    names = (
        "t_ad_k", "t_init_k", "y_ad", "geldart", "d_bar_m", "d_sv_m", "bottom_residual_kg_s", "f0_a_kg_s",
        "hover_balance", "release_to_gas", "hydro_group", "geldart_record",
        "yield_notes", "slip_ratios", "bed_intervals", "substep_history",
    )
    copied = (
        "rho_p_kg_m3", "k_w_w_m2_k", "drain_ash_kg_s", "drain_char_kg_s", "ejection_to_free",
        "ejection_to_hover", "a_free_per_s", "a_hover_per_s", "b_free_per_s", "b_hover_per_s",
        "c_up_per_s", "c_down_per_s", "theta_up", "theta_down",
        "hover", "theta", "u_r_bed_m_s", "u_r_freeboard_m_s", "u_r_hover_m_s", "m_dot_ab_kg_s",
        # ADR 0055：飞灰份额、细灰份额与飞灰目标 T。
        "fly_ash_fraction", "bed_ash_fine_share", "ash_target_kg_s",
    )
    info = {name: getattr(result, name) for name in names}
    info.update({name: getattr(frozen, name) for name in copied})
    info["sensitivity"] = result.reported
    return info


def _with_sensitivity(info, state, frozen, assembly) -> dict:
    reported = dict(info.get("sensitivity") or {})
    visible = reported.get("visible_bubble_m3_s")
    if visible is not None:
        reported["bubble_balance_over_visible"] = [
            bubble_balance_ratio(
                float(state.bed_gas_mol_s[cell, 1].sum()), float(state.bed_temperature_k[cell]),
                float(frozen.bed_pressure_pa[cell]), float(visible[cell]),
            )
            for cell in range(frozen.n_bed)
        ]
    consumed = float(
        assembly.char_consumption_bed_kg_s.sum()
        + assembly.char_consumption_free_kg_s.sum()
        + assembly.char_consumption_hover_kg_s.sum()
    )
    hover = float(assembly.char_consumption_hover_kg_s.sum())
    reported["hover_char_consumption_fraction"] = 0.0 if consumed == 0.0 else hover / consumed
    info["sensitivity"] = reported
    return info


def _case_heat(path, case_id) -> float:
    return float(_case_field(path, case_id, "wall_heat_loss"))


def _case_field(path, case_id, name):
    from hamel.cases.assemble import load_case_file, resolve_case_key
    doc = load_case_file(path)
    return doc["cases"][resolve_case_key(doc, case_id)][name]["value"]


def _switch_note(reason, round_index, switch_at, precalc) -> str:
    """切换前／切换时。求解手段：ADR 0056 第 2 项。"""
    if switch_at is None:
        return str(reason)
    tag = "切换时" if precalc and round_index == switch_at else "切换前" if round_index < switch_at else ""
    return f"{reason}（{tag}）" if tag else str(reason)


def _clock(deadline) -> None:
    if deadline is not None and deadline():
        raise SolveTimeout("运行超过墙钟上限")
