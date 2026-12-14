---
status: accepted
---

# 求解手段登记：T42b R8 反应进度诊断乘子 `r8_rate_scale`、闭合 A 热启动与有条件 `0.2×` 延拓（CHARTER §5／§9；不改默认冻结值）

> **状态：已批准（2026-12-14 总司令批准，目标所有者确认；审查方 codex 于 `32edd78` 技术复审通过，本提交只改状态与批准记录）。** 起草基于合并 PR #205 后的 `origin/main` `9bfb870`。按 [CHARTER §8](../CHARTER.md)，本类 ADR 由总司令裁定批准，审查方 codex 独立审查，目标所有者可否决；其前置硬门「ADR 0063 须为 `accepted`」已由本批准记录满足。 本 ADR 只登记 [T42b 任务卡](../tasks/T42b-r8-rate-scale-coupled-diagnostic.md) 使用的诊断乘子透传、闭合 A 收敛态热启动、O₂ 初值下界与至多一次有条件 `0.2×` 延拓；**不修改** [均相动力学](../../hamel/kinetics/homogeneous.py) 中已冻结的式 (5.45) 与 `_A_R8 = 0.02`（[ADR 0013](0013-first-run-preregistration.md) 第 3 项），**不改** R9 的灰质量输入与速率式，**不改**任何默认模型设置、残差闭合、收敛门、有效域、Corella 检查线或验收判据。

## 依据

- **外推参数与原文边界（[T42 答卷](../../refs/hamel/answers/T42-r8-wgs-rate-and-ash-catalysis-audit.md) `087950b`、[T42 报告](../../reports/t42-r8-wgs-rate-and-ash-catalysis-audit/report.md) §5）**：[ADR 0013](0013-first-run-preregistration.md) 第 3 项冻结了 Wen & Chaung (1979) 式 (5.45) 的形式；`a_R8 = 0.02` 是把气流床参数外推到流化床的解释性选择（Hamel S. 94）。T42 对 Hamel 与已批准的 `docs/kurkela1992.pdf`（SHA-256 前缀 `6f7a4c0d93ab`）核查确认，床灰与飞灰比活性差异及“仅部分 `m_inert` 参与 R8”均为**「原文未说明」**；在 [ADR 0014](0014-vtt1-input-rulings.md) A1 无惰性砂床前提下，全炉统一缩放 R8 是**引入最少新增分区假设**的诊断选择，**不**等同于文献证明各区比活性相同。
- **按无量纲串联尺度选定单一目标档 `0.1×`（不涉及 CHARTER §2.2 验收量，符合 [ADR 0013](0013-first-run-preregistration.md) 总则第 4 条）**：T42 冻结态下基准 A（闭合 A）床区 8 格悬浮相单格 `Da_R8` 自 `bed 7` 至 `bed 0` 为 `0.9842` 至 `1.7547`，全床累计 $\sum_{i=0}^{7}\mathrm{Da}_{R8,i} = 10.3300$；自由空间下段 `free 7`（`0.4221`）与 `free 6`（`0.2658`）之和亦为 `0.688`。按理想 8 级串联 CSTR 的线性化上游扰动传递因子 $\prod_{i=0}^{7}(1 + s\,\mathrm{Da}_{R8,i})^{-1}$ 复算（T42 账本）：

  | 倍率 $s$ | A 单格 `Da_R8` 范围（`bed 7..0`） | A `Σ Da_bed` | 理想串联传递因子 $\prod_i(1+s\,\mathrm{Da}_i)^{-1}$ |
  | --- | --- | --- | --- |
  | `1.0×`（现行冻结） | `0.984–1.755` | `10.330` | `0.0014` |
  | `0.5×` | `0.492–0.877` | `5.165` | `0.0190` |
  | `0.2×`（有条件中间档） | `0.197–0.351` | `2.066` | `0.1601` |
  | **`0.1×`（单一目标档）** | **`0.098–0.175`** | **`1.033`** | **`0.3792`** |

  虽然 `0.5×` 已使 A 的单格 `Da_R8 < 1`，八格串联叠加后的传递因子仍仅 `0.0190`，可能明显削弱上游扰动；`0.1×` 使全床累计 `Σ Da_bed` 跨越 $\mathcal{O}(1)$、传递因子升至 `0.3792`（约 `0.5×` 的 20 倍），更适合作为单次诊断档。*注：该传递因子仅描述理想串联系统中上游扰动的线性化传递，全炉各格同时改速率后的净响应须由耦合求解给出。*
- **相对 T42 报告 §9 的首选档修订（`0.5×` → `0.1×`）**：[T42 报告](../../reports/t42-r8-wgs-rate-and-ash-catalysis-audit/report.md) §9 与 [STATUS](../STATUS.md) 的登记以「单格 `Da_R8` 跨越 1」为准，给出 `0.5×`（`bed 7` `0.49`、床区最大 `0.88`）。本 ADR 改用「全床 8 格串联后的累计松弛」：单格 `Da < 1` 不等于全床脱离近平衡，`0.5×` 的串联传递因子仍只有 `0.0190`，与 `1.0×` 同属「上游扰动几乎不影响出口」的区间；`0.1×` 把 $\sum_i \mathrm{Da}_{R8,i}$ 拉到 `1.03`、传递因子 `0.3792`，才进入可观测区。两个判据都只依赖冻结态与无量纲数，不涉及 [CHARTER §2.2](../CHARTER.md) 验收量，故不违反 [ADR 0013](0013-first-run-preregistration.md) 总则第 4 条。本 ADR **不撤销** T42 的 `0.5×` 数值结论，只是本卡不跑该档；STATUS 的 T42 行同步追加一条首选档修订说明，不改已登记结论。
- **复用热启动与有条件延拓的依据**：冷启动须经 `φ_init = 0.3` 偏热态（T40 第 1 次冷启动即因此触发 [ADR 0055](0055-bed-ash-fly-bottom-split.md) 粗灰带出超目标）；[ADR 0060](0060-restart-and-exchange-continuation.md) 与 [ADR 0062](0062-s14-hover-restart.md) 已建立同工况收敛态热启动与 `1e-24 mol/s` O₂ 初值下界先例。由于 `1.0× → 0.1×` 一步跨幅为一个数量级，先直跑 `0.1×`，仅在直跑因求解环内不收敛受阻时允许经已收敛的 `0.2×` 续接一次，避免盲目多跑或无门控重试。

## 裁定（待批准）

### 1. 参数 `r8_rate_scale`

- `r8_rate_scale` 为全炉统一的 R8 反应进度诊断乘子，缺省 **`1.0`**。
- 它**不是**物理输入：不进入 `PhysicalConfig`，不写入 `SolverConfig`，不写入 [`data/cases/vtt_pressurized.json`](../../data/cases/vtt_pressurized.json)，也不进入默认求解配置。
- 合法域校验：在 [`hamel/solver/precalc.py`](../../hamel/solver/precalc.py)（参照第 109 行 `wall_kw_bed_ratio` 校验）检查 `math.isfinite(r8_rate_scale) and r8_rate_scale > 0.0`；非有限数、负数或 `0.0` 一律抛 `PrecalcError`（`0×` 静态边界已在 T42 完成，本 ADR 不开放归零开关）。

### 2. 透传与唯一作用点（不改 `homogeneous.py` 与 R9）

- **单链透传**：参照 [ADR 0061](0061-t36-wall-kw-bed-ratio.md) 对 `wall_kw_bed_ratio` 的透传模式，仅经以下链路传递缺省值 `1.0`：
  - `solve_case(..., r8_rate_scale: float = 1.0)`（[`hamel/solver/driver.py`](../../hamel/solver/driver.py) 第 137 行）
  - `_precalc(...)`（[`hamel/solver/driver.py`](../../hamel/solver/driver.py) 第 182、202 行旁）
  - `precalculate(...)` / `_precalculate(...)` / `_frozen(...)`（[`hamel/solver/precalc.py`](../../hamel/solver/precalc.py) 第 131、145、214、901、942 行旁）
  - `FrozenQuantities.r8_rate_scale: float = 1.0`（[`hamel/solver/frozen.py`](../../hamel/solver/frozen.py) 第 130 行旁）
- **冻结动力学零改动**：[`hamel/kinetics/homogeneous.py`](../../hamel/kinetics/homogeneous.py) **不得修改**，`_A_R8 = 0.02`（第 12 行）与 `r8_water_gas_shift_rate`（第 139 行）原样保持冻结。
- **残差装配唯一作用点**：在 [`hamel/solver/residual.py`](../../hamel/solver/residual.py) 第 461 行（`_homogeneous` 内），通过 `scale = float(getattr(self.frozen, "r8_rate_scale", 1.0))` 读取倍率（参照第 602 行 `wall_kw_bed_ratio` 写法，兼容不含该字段的历史 `frozen.pkl`）。`scale == 1.0` 时跳过乘法直接传入原 `extent_mol_s`（保证默认路径逐位一致）；`scale != 1.0` 时传入 `scale * extent_mol_s`。
- **残差与反应账同源、R9 不受影响**：缩放后的 `extent` 经 `_apply(gas, "R8", extent, self.molar, sink=sink)`（第 653 行，唯一记账入口）同时写入气相残差与反应路径账，自动覆盖 `_homogeneous` 的全部三处调用——床区悬浮相（第 190 行）、床区气泡相（第 192 行，`ash = 0.0` 仍得 `0.0`）与自由空间（第 196 行）。第 462 行的 `R9` 保留原 `ash` 输入与速率式，不受 `r8_rate_scale` 影响。
- **外层与复算一致性**：经 `_precalc` 透传后，全部外层轮、`consistent` 的 2(b) 复算（[`hamel/solver/driver.py`](../../hamel/solver/driver.py) 第 280 行）、`_floor_and_recheck` 置零复检（第 574 行）与收敛后 `evaluate_residual(..., ledger=True)` 反应账记录（第 387 行）均接收同一 `r8_rate_scale`。热启动入口 `solid_feedback(state, frozen)`（第 425 行）只读取异相床区耗炭与改送流，不依赖均相 R8。

### 3. 闭合 A 收敛态热启动、O₂ 初值下界与启动前预检

- **基线重启源**：唯一允许的初始重启源为 `.scratch/t35/1x/{state.npz, frozen.pkl, release.pkl}`（同一次运行写出的闭合 A 收敛终态，518 未知量，无需状态映射；`.scratch/t31/` 不含 `release.pkl`，不作为重启源）：

  | 文件 | 预期 SHA-256 | 说明 |
  | --- | --- | --- |
  | `state.npz` | `09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b` | 与 `.scratch/t31/state.npz` 逐位一致 |
  | `frozen.pkl` | `96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6` | 与 `.scratch/t31/frozen.pkl` 逐位一致 |
  | `release.pkl` | `86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c` | 与 [ADR 0062](0062-s14-hover-restart.md) 登记值一致 |

  *（参考：`.scratch/t35/1x/run.json` SHA-256 为 `2ec5275754f3e9f7f510e6f3ae927f4b73fe8ce32ba2e7449c6296e4a75a0e11`；`.scratch/t31/run.json` 为 `00f3546a486253aceb2bd2c6673f8316f39231c17f334b36cc650094c17e5656`。）*
- **三份输入完整性硬门**：在任何加载与预计算**之前**对三份文件统一执行 `exists()` 与 SHA-256 校验；任一缺失或失配即写出诊断摘要、打印 `BLOCKED_MISSING_SNAPSHOT` 并以退出码 **`2`** 终止，不启动求解器。若条件触发 `0.2× → 0.1×` 续接，对 `.scratch/t42b/step_0p2x/` 同次落盘的三件套执行同样校验。
- **绕过初值构造**：沿用 `solve_case(..., restart=(state, frozen, release), r8_rate_scale=...)`（`switching = False`，直接取工况 `φ = 1`），不走 [ADR 0056](0056-initial-phi-start-o2-projection.md) 的 `φ_init = 0.3` 冷启动路径。
- **O₂ 初值下界**：沿用 [ADR 0060](0060-restart-and-exchange-continuation.md) 第 2 项与 [ADR 0062](0062-s14-hover-restart.md) 第 (b) 项，**只写在** `reports/t42b-r8-rate-scale-coupled-diagnostic/run.py`，不进 `hamel/`；仅将 `restart` 状态中 `gas_outflow` 物种为 `O2` 且值 `< 1e-24 mol/s` 的槽位抬升至 `1e-24 mol/s`，逐次运行记录抬升数量（`o2_slots_nudged`，基准 A 预期为 `14`）与全部槽位名。
- **启动前只读预检**：每次调用 `solve_case` 前，使用**同一份**已施加 O₂ 初值下界的 `(state, frozen, release)`（含 `solid_feedback` 算得的 `reaction`／`redirect` 及 `frozen` 携带的 `drain`、`fuel_return`、`fine`）执行一次完整只读 `precalculate(iteration=1, consistency=False, fly_ash_fraction=1.0, solver=run_config, r8_rate_scale=target_scale, ...)`，核验：① 未知量数 **`518`**（闭合 A）；② `result.frozen.r8_rate_scale == target_scale`；③ [ADR 0055](0055-bed-ash-fly-bottom-split.md) 灰平衡括号 `E(0) ≤ T ≤ E(1)` 成立且求得 `w_f`；④ 床底残差、下行流、床格惰性物与有限性全部满足 ADR 0009／0012。预检结果落盘 `.scratch/t42b/precheck_<stage>.json`；任一不通过即停止，不启动求解器。

### 4. 单一目标档、有条件 `0.2×` 延拓门控与运行上限

- **执行顺序**：唯一目标档为 **`r8_rate_scale = 0.1`**。先直跑 `1.0× → 0.1×`（`.scratch/t42b/direct_0p1x/`）。若收敛且通过全部核验即结束，**不**补跑 `0.2×`。
- **单次运行上限**：在 `run.py` 中构造 `SolverConfig` 副本设 `outer_round_limit = 26`（沿用 T30／T36／T40 先例，不改默认值 `100`）；硬墙钟上限 **`28 800 s`（8 h）**，按**进程实际经历时间计（系统休眠计入）**（沿用 [ADR 0062](0062-s14-hover-restart.md) 批准约束 5）。
- **默认拒绝的延拓门控 `_continue_via_02_allowed(summary)`**：仅在直跑 `0.1×` 未收敛、`diagnostics["bed_temperature_peak"]["check"] is None`，且 `(status, reason)` **精确匹配**下列三项之一时返回 `True`：
  1. `status == "DAMPING_FAILED"` 且 `reason == "没有使归一残差严格下降的可行步"`（[`hamel/solver/newton.py`](../../hamel/solver/newton.py) 第 244 行）；
  2. `status == "NOT_CONVERGED"` 且 `reason == "内层超过 nu_max"`（[`hamel/solver/newton.py`](../../hamel/solver/newton.py) 第 248 行）；
  3. `status == "NOT_CONVERGED"` 且 `reason == "外层超过 outer_round_limit"`（[`hamel/solver/driver.py`](../../hamel/solver/driver.py) 第 134 行）。

  *（热启动时 `switching = False`，`_switch_note` 不附加后缀，上述精确匹配有效。）*

  **其余一切情形均返回 `False` 并立即停跑**，明确包括：`DOMAIN_STOP`（若由 [ADR 0055](0055-bed-ash-fly-bottom-split.md) 灰平衡括号失败引起，报告须标注优先提前查 [`C11`](CANDIDATES.md)）、`TIMEOUT`、`JACOBIAN_MISMATCH`、`FINAL_CHECK_FAILED`、终态床温越过 Corella `950 °C` 检查线（[`hamel/solver/driver.py`](../../hamel/solver/driver.py) 第 355 行返回 `status == "NOT_CONVERGED"` 且 `check == "rejected"`，须显式拦截）、外部平衡／非负／壁面散热未过（第 373 行，`status == "NOT_CONVERGED"` 且 `check == "passed"`）、`"灰平衡复核未通过：..."`、`"置零后灰平衡复核未通过"`、`"置零后 2(b) 复核未通过"`、`"初值不可行或残差不是有限数"`、`"雅可比不能求解：..."`，以及未捕获异常。
- **病因记录责任（沿用 [ADR 0061](0061-t36-wall-kw-bed-ratio.md) 批准约束 1）**：代码门控只能按 `status`／`reason`／`check` 放行，不能自行证明病因。若触发 `0.2×` 延拓，报告须逐条给出直跑 `0.1×` 的失败记录（停止轮次、内层迭代数、归一残差、最小阻尼步或可行性边界／外层监测量幅值），说明为何指向跨步过大。
- **续接规则与硬禁令**：
  - 仅当直跑 `0.1×` 通过 `_continue_via_02_allowed` 时，从 `.scratch/t35/1x/`（经同套哈希门、O₂ 下界与 `0.2×` 预检）运行一次 `1.0× → 0.2×`（`.scratch/t42b/step_0p2x/`）。
  - 仅当 `0.2×` 为 `CONVERGED` 且通过全部 ADR 0012／0009／0029／0055／0059 核验后，才以其同次落盘的三件套（经哈希门、O₂ 下界与 `0.1×` 预检）续接一次 `0.2× → 0.1×`（`.scratch/t42b/cont_0p1x/`）。若 `0.2×` 本身未过全部核验，立即停止。
  - 若 `0.2×` 收敛但随后的 `0.2× → 0.1×` 失败，仍须完整保留并将 `0.2×` 的收敛终态与全部核验写入 `ledger.json` 与报告。
  - 全程**至多 3 次**全炉求解；**严禁**同倍率失败态 B 类重试（不启用 [ADR 0060](0060-restart-and-exchange-continuation.md) 第 1 项 B）、**严禁**追加其他倍率（`0.5×`、`0.3×`、`0.05×`、`0×`）、**严禁**切换至闭合 B／C，**严禁**放宽任何收敛门、灰平衡门或 Corella 检查线。

### 5. 结果地位

- 收敛且通过全部数值门的结果，只记为**「现行闭合 A 与灰闭合下、经本 ADR 热启动路径取得的 `r8_rate_scale` 单因素敏感性诊断解」**。
- 它**不证明**目标倍率下解的唯一性，**不构成**对 `r8_rate_scale ≠ 1.0` 的物理正当性认定，也**不构成**修改默认 `a_R8 = 0.02` 的依据。
- 按 [ADR 0013](0013-first-run-preregistration.md) 总则第 2、4 条，即使 `0.1×`（或条件 `0.2×`）使部分或全部验收量更接近 `Bild 7.10`，也**不得**据此改选默认冻结值；未来任何修订默认 `a_R8` 的提案须另立 ADR 并基于与验收量无关的新证据（如经目标所有者按 CHARTER §4.3 批准引入 Wen & Chaung 1979 原文）。

## 与现有 ADR 的关系

| 现有条目 | 关系 |
| --- | --- |
| [ADR 0010](0010-kinetics-source-gaps.md) 第 1–3、11 条；[ADR 0013](0013-first-run-preregistration.md) 第 3 项 | **不改**。式 (5.45)、`p` 取 `atm`、式 (5.43) 与默认 `a_R8 = 0.02` 原样冻结；`homogeneous.py` 零改动 |
| [ADR 0014](0014-vtt1-input-rulings.md) A1／A6 | **不改**。床料与催化灰质量口径不变；R9 与 Corella 催化剂输入不变 |
| [ADR 0029](0029-vtt-wall-heat-loss.md) | **不改**。均一 `k_W`、总壁面散热 `21 700 W`、外侧温度 `298.15 K` 与 `≤ 10⁻⁴` 外层门原样使用 |
| ADR 0044、[ADR 0055](0055-bed-ash-fly-bottom-split.md) | **不改**。若灰平衡括号触发 `DOMAIN_STOP`，停止并转查 [`C11`](CANDIDATES.md) |
| ADR 0054、[ADR 0056](0056-initial-phi-start-o2-projection.md) | 热启动时绕过初值构造与 `φ_init = 0.3`；冷启动默认路径不变 |
| [ADR 0058](0058-within-class-boundary-quadrature.md) | **不改**。置零后 2(b) 复检接收同一 `r8_rate_scale` |
| [ADR 0059](0059-corella-extrapolation-to-950c.md) 第 2、2a、4 项 | **不改**。`950 °C` 仅判最终收敛解，越线（`check = "rejected"`）直接停跑不延拓；无论成败均逐轮及全程报告路径床温峰值 |
| [ADR 0060](0060-restart-and-exchange-continuation.md) | 仅复用第 1 项 A 类收敛态热启动与第 2 项 `1e-24 mol/s` O₂ 初值下界；**不启用**第 1 项 B 类同倍率失败态重试 |
| [ADR 0061](0061-t36-wall-kw-bed-ratio.md) | 沿用其诊断乘子透传、`== 1.0` 逐位保真与结果地位约束 |
| [ADR 0062](0062-s14-hover-restart.md) | 沿用其 `.scratch/t35/1x/` 三件套哈希硬门、启动前只读预检与「休眠计入 8 h 墙钟」口径 |
| ADR 0009、ADR 0012 | **不改**。全部收敛门、外部 C/H/O 与能量门、床底固体守恒与有效域原样执行 |

## 验证（开跑全炉求解前必须通过）

1. **`tests/test_t42b_r8_scale.py`**（离线单测，不跑全炉求解；快照相关用例在 `.scratch/t35/1x/` 缺失时以 `pytest.mark.skipif` 跳过，参照 `tests/test_hover_drift_study.py`；任务卡要求交付时用 `-rs` 记录这些用例**未被跳过**）：
   - **默认逐位一致**：在 `.scratch/t35/1x/{state.npz, frozen.pkl}` 上，显式构造 `r8_rate_scale = 1.0` 与原始冻结态调用 `evaluate_residual(..., ledger=True)`，残差向量与全部反应账逐位相同（最大绝对差 `0.0`）；缺少 `r8_rate_scale` 属性的历史冻结量回退到 `1.0`。
   - **单因素隔离（`0.1×`）**：在同一冻结态上仅设 `r8_rate_scale = 0.1`，核验 ① `R8` 账目每条记录精确等于 `0.1 × extent_1x`（浮点舍入误差内）；② `R1–R7`、`R9`、`R10`、`R11` 全部账目逐位不变；③ 固相残差槽、能量残差槽（式 2.7 按进出口物种总焓装配，不直接加反应热）及除 `CO/H₂O/H₂/CO₂` 外的气相残差槽均逐位不变；④ 仅 `CO/H₂O/H₂/CO₂` 四个气相残差槽按缩放后的 `R8` 源项差值精确变化。
   - **非法值拒绝**：`r8_rate_scale` 取 `0.0`、`-0.1`、`float("nan")`、`float("inf")` 时 `precalculate` 抛 `PrecalcError`。
   - **全链透传核验**（轻量桩／替换）：验证 `solve_case(..., r8_rate_scale=0.1)` 的每一轮外层预计算、`consistent` 2(b) 复算、`_floor_and_recheck` 置零复检与最终 `evaluate_residual(..., ledger=True)` 均收到 `r8_rate_scale == 0.1`。
2. **`tests/test_t42b_continuation_gate.py`**（离线单测）：
   - 三项白名单状态（`DAMPING_FAILED` 精确理由、`NOT_CONVERGED` + `"内层超过 nu_max"`、`NOT_CONVERGED` + `"外层超过 outer_round_limit"`，且 `check is None`）返回 `True`。
   - `DOMAIN_STOP`、`TIMEOUT`、`JACOBIAN_MISMATCH`、`FINAL_CHECK_FAILED`、`NOT_CONVERGED` + `check == "rejected"`（Corella `950 °C` 拒绝）、`NOT_CONVERGED` + `check == "passed"`（外部平衡／非负／壁面散热未过）、`"灰平衡复核未通过：..."`、`"置零后灰平衡复核未通过"`、`"置零后 2(b) 复核未通过"`、`"初值不可行或残差不是有限数"`、`"雅可比不能求解：..."` 及退出码 `2`（基线失配）全部返回 `False`。
   - 模拟 `0.1×` 命中白名单、`0.2×` 收敛、续接 `0.2× → 0.1×` 失败时，控制流停跑不再试第三次且完整保留 `0.2×` 收敛登记；模拟 `0.2×` 本身失败时立即停止，不启动续接。

## 审查与批准记录

- 2026-12-14：本地起草（`status: proposed`），采纳 codex 同日复核的三项收紧（仅乘 R8 反应进度且残差／账本同源、先直跑 `0.1×` 并将 `0.2×` 设为默认拒绝白名单门控的有条件延拓、将预期写成可检验假设）。
- 2026-12-14：`32edd78` 提交 PR #206。codex 技术审查**通过**（`32edd783102e5b0e1f5a9448a76b012610b0d6c4`）：独立复算 `ΣDa = 10.3299567232`、四档传递因子 `0.0013762184 / 0.0190003324 / 0.1601279776 / 0.3792078179` 与表一致，并确认「理想串联传递因子不是实际床区出口传递函数、不保证 `0.1×` 响应可观测」的读法须在实施报告中保留。审查方同时确认：单次 `8 h` × 至多 `3` 次的累计上限 `24 h` 已足够，无需另立总预算；任一次 `TIMEOUT` 即停止，剩余次数不得当重试额度。
- 2026-12-14：**总司令裁定批准，目标所有者确认**，`status` 改为 `accepted`（PR #206 末次提交）。自本记录起，本 ADR 第 1–4 项对 `T42b` 生效；[T42b 任务卡](../tasks/T42b-r8-rate-scale-coupled-diagnostic.md) 的前置硬门「ADR 0063 须为 accepted」自此满足。批准不改变本 ADR 第 5 项的结果地位：仍为诊断敏感性解，不证明唯一性、不构成物理正当性、不构成修改默认 `a_R8 = 0.02` 的依据。
