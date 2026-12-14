# T42b：全炉统一 `0.1×` R8 反应进度单因素耦合诊断

> 2026-12-14 本地草稿。任务状态只记在 [STATUS](../STATUS.md) 的任务表中（CHARTER v0.10 §8），本卡不设状态栏。

| 字段 | 内容 |
| --- | --- |
| 工况 | VTT 加压褐煤工况 1（`CASE_VTT_PRESSURIZED_1`，0.5 MPa、莱茵褐煤、无旋风返料、`φ = 1`、闭合 A、518 未知量、`Q_W,total = 21 700 W`），按 Hamel `Bild 7.10` 的七项指标对照 |
| 执行者 | 由目标所有者指定执行会话 |
| 审查方 | 由目标所有者指定独立审查方（总司令／codex，按 [CHARTER §8](../CHARTER.md) 审查分级；含 `hamel/` 改动须 codex 审查） |
| 前置任务与硬门 | [T42 报告](../../reports/t42-r8-wgs-rate-and-ash-catalysis-audit/report.md)（PR #205 已合并至 `origin/main` `9bfb870`）；**[ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 须在启动求解前审查通过并转为 `status: accepted`**；`.scratch/t35/1x/{state.npz, frozen.pkl, release.pkl}` 闭合 A 收敛快照。执行分支须从合并 ADR 0063 与本卡后的最新 `origin/main` 切出 |
| 分支 | `task/T42b-r8-rate-scale-coupled-diagnostic` |
| 时间与求解预算 | 单次外层上限 `outer_round_limit = 26`（`SolverConfig` 副本，不改默认值 `100`），单次硬墙钟 **`28 800 s`（8 h，按进程实际经历时间计，休眠计入）**。直跑 `0.1×` 成功则仅跑 **1 次**；仅在命中 [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 第 4 项白名单门控时允许条件触发一次 `0.2×` 延拓与续接，全程**至多 3 次**全炉求解 |
| 代码上限与产物 | `hamel/` 最小透传：目标 **`≤ 40` 行**，停止线 **`80` 行**（当前 `hamel/` 总计 `11,025` 行，章程 v0.15 上限 `11,400` 行，余量 `375` 行）。单测：`tests/test_t42b_r8_scale.py`、`tests/test_t42b_continuation_gate.py`。运行与离线对账：`reports/t42b-r8-rate-scale-coupled-diagnostic/{run.py, replay.py, ledger.json, report.md}`（`run.py` 硬上限 **`240` 行**、`replay.py` 硬上限 **`360` 行**，均声明「保留（可复现）」，`replay.py` 单次硬超时 `300 s`）。运行时工件落盘 `.scratch/t42b/`（不入 Git） |

## 目标

在保持默认冻结模型（含 `a_R8 = 0.02`、式 5.45 与 `R9` 催化灰口径）不变的前提下，按 [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 在基准 A（闭合 A、518 未知量）上完成一次**全炉统一 `r8_rate_scale = 0.1`** 的受控单因素耦合诊断：

1. **接入最小诊断透传并在开跑前验证隔离性**：仅在 [`hamel/solver/residual.py`](../../hamel/solver/residual.py) 第 461 行对传入 `_apply` 的 R8 反应进度乘以 `r8_rate_scale`，保证残差与反应路径账同源、[`hamel/kinetics/homogeneous.py`](../../hamel/kinetics/homogeneous.py) 零改动、`R9` 零改动、`1.0×` 逐位一致、`0.1×` 固定态严格隔离。
2. **获取耦合响应（先直跑 `0.1×`，有条件保留一次 `0.2×` 延拓）**：从 `.scratch/t35/1x/` 三件套热启动，经哈希硬门、O₂ 初值下界（`1e-24 mol/s`）与只读预检后直跑 `0.1×`；仅命中白名单环内不收敛门控时经 `0.2×` 续接一次。
3. **完成全反应账对账并给出唯一分流建议**：对照基准 A 量化七项验收指标、全 16 格温度与 [ADR 0059](../adr/0059-corella-extrapolation-to-950c.md) 路径峰值、全炉 `Q_WGS`（含 `free 7–5` 方向）、全反应水源／氧源增量（`R8`、`R2`、`R3/R4`、`R5/R6`、`R7`、`R9`、`R10`、`R11`）、[ADR 0055](../adr/0055-bed-ash-fly-bottom-split.md) 灰平衡余量与 [ADR 0029](../adr/0029-vtt-wall-heat-loss.md) 重标定 `k_W`，据此决定下一步去向。

## 已有事实与基线锚点

- **目标档 `0.1×` 的无量纲依据（[ADR 0013](../adr/0013-first-run-preregistration.md) 总则第 4 条，严禁按出口反推）**：按 T42 冻结账本，基准 A 床区 8 格悬浮相单格 `Da_R8` 为 `0.9842–1.7547`，全床累计 `Σ Da_bed = 10.3300`。按理想 8 级串联 CSTR 的线性化上游扰动传递因子 $\prod_{i=0}^{7}(1 + s\,\mathrm{Da}_{R8,i})^{-1}$，`1.0×` 为 `0.0014`，`0.5×` 为 `0.0190`（`Σ = 5.165`），`0.2×` 为 `0.1601`（`Σ = 2.066`），**`0.1×` 为 `0.3792`（`Σ = 1.033`）**。自由空间下段 `free 7`（`0.4221`）与 `free 6`（`0.2658`）之和为 `0.688`。该传递因子仅刻画理想串联系统的上游扰动传递，**不是**全炉同时改速率后的耦合预测。**首选档修订**：T42 报告 §9 与旧 STATUS 登记的首选为 `0.5×`（以单格 `Da_R8` 跨越 1 为界）；本卡按 [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 依据第 2 项改用 `0.1×`（以全床串联 `Σ Da_bed` 与传递因子为界），STATUS 的 T42 行已同步追加修订说明。
- **基准 A（`.scratch/t31/run.json`，16 轮 / 180 次 / `5 580.13 s`）与 `Bild 7.10` 工况 1 模拟值（[`data/digitized/fig_7_10.json`](../../data/digitized/fig_7_10.json)，读图误差 `est_error` 与验收容差分列）**：

  | 指标 | 基准 A（`T31`） | T42 冻结扣全炉 R8（静态参考） | `Bild 7.10` 模拟 | 读图误差 `est_error` | 验收容差（CHARTER §2.2） |
  | --- | --- | --- | --- | --- | --- |
  | `T̄_FRB`（`K`） | `1 174.58` | — | `1 164` | `13` | `±20` |
  | `X_C`（`%`） | `86.6388` | — | `78.1` | `1.3` | `±3 pt` |
  | `CO`（湿基） | `0.16550` | `0.1840` | `0.164` | `0.009` | `±0.0164` |
  | `CO₂`（湿基） | `0.11152` | `0.0931` | `0.091` | `0.004` | `±0.015` |
  | `H₂`（湿基） | `0.15081` | `0.1323` | `0.109` | `0.004` | `±0.015` |
  | `CH₄`（湿基） | `0.01748` | — | `0.013` | `0.004` | `±0.005` |
  | `H₂O`（湿基） | `0.06027` | `0.0787` | `0.122` | `0.013` | `±0.015` |
  | `Q_WGS`（派生参考） | `1.6861` | `0.8503` | `0.4958` | — | — |

  *(基准 A 其余锚点：床峰温度 `908.9453 °C`［`bed 7`，`from_top = 8`，`balance_index = 7`，超 `900 °C` `8.9453 K`］，全程试探点床峰 `972.9790 °C`［`1 246.1290 K`］；自由空间峰值 `free 6 = 1 042.56 °C`［`1 315.71 K`］；`k_W = 10.762502 W/(m²·K)`；`w_f = 0.00182738`；`ash_target = 4.940915×10⁻⁴ kg/s`；`consistent_ash_relative = 3.248×10⁻⁷`；T42 冻结态扣床区净 R8 的静态 `H₂O` 参考为 `0.0863`、`CO` 为 `0.1915`。)*
- **基准 A 的 T42 冻结态 R8 参考量**：床区净进度 `+0.046635 mol/s`（`bed 7` `+0.030932`，当地温度反应热床区净 `−1 542.7 W`／`bed 7` `−1 020.4 W`）；自由空间净进度 `−0.013535 mol/s`（`free 7` `−0.004604`、`free 6` `−0.008367`，当地温度反应热净 `+437.6 W`）；全炉净进度 `+0.033100 mol/s`。
- **对比参考（不改变本卡闭合 A 口径）**：[T40 报告](../../reports/t40-s14-hover-cold-start/report.md) 的 S14 热启动（闭合 C）在 `3 476.87 s`（墙钟约 `9.5 h`，含休眠）收敛，使 `X_C` 降 `4.802 pp`、`T̄_FRB` 升 `37.04 K`、`H₂O` 由 `0.06027` 升至 `0.07737`（`+0.01710`）。

## 待检验的物理假设（非预测）

以下为供耦合终态实测检验或证伪的四项假设，**不得**写作既定结论或耦合预测：

- **H1（直接热效应与轴向温度重分配）**：压低 R8 的直接热效应是减少床区放热（基准 A 当地口径 `−1 542.7 W`）并减少自由空间吸热（`+437.6 W`）。实测耦合后全 16 格温度变化、`k_W` 重标定幅值（总散热锁定 `21 700 W`），以及相对 [T41 报告](../../reports/t41-freeboard-enthalpy-and-profile-audit/report.md) §5.6 地标温差（中上床偏冷约 `85–98 K`、二次风格偏热约 `90–106 K`）的扩大或收窄方向。
- **H2（WGS 平衡弛豫与 `free 7–5` 驱动力方向）**：检验 `0.1×` 下床底 `bed 7`、床顶 `bed 0`（悬浮相与混合流分列）与出口 `free 0` 的 `Q_WGS` 与湿基主组分变化幅值；实测 `free 7／6／5` 的 `Q/K` 是否由逆向（`> 1`）翻为正向（`< 1`），或仅逆向速率减弱。
- **H3（间接反应通道与 `X_C` 响应）**：重点追踪 **`R2`（水蒸气气化）** 在床温变化与 `y_H₂O` 变化竞争下的净增量及其对 `X_C` 的拉动；**同步追踪** `R3/R4`、**`R5/R6` 氧分配**（尤其 `bed 7` 与 `free 6`）、`R7`、**`R9` 与 `R11`（Corella／Serio）水源与氢源**及 `R10` 的分区增量（`0.1× − A`），完整解释出口 `H₂O` 与 `CO` 为何改善、放大或被抵消。
- **H4（灰平衡与 Corella 检查线余量）**：实测 `ADR 0055` 的 `w_f`、`|E − T| / T`、床底固体守恒残差与 `ADR 0059` 床峰温度（含逐轮内层峰值与全程试探点峰值）相对基准 A 的余量变化。

## 范围内

### A. 最小代码透传与开跑前单元测试

严格按 [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 第 1–2 项实现（`hamel/` 目标 `≤ 40` 行、停止线 `80` 行）：

1. 在 `hamel/solver/{frozen, precalc, driver}.py` 透传缺省参数 `r8_rate_scale: float = 1.0`；在 `precalc.py` 校验 `math.isfinite(r8_rate_scale) and r8_rate_scale > 0.0`，否则抛 `PrecalcError`。
2. 在 [`hamel/solver/residual.py`](../../hamel/solver/residual.py) 第 461 行调用 `_apply(gas, "R8", ...)` 前读取 `scale = float(getattr(self.frozen, "r8_rate_scale", 1.0))`，仅当 `scale != 1.0` 时缩放 `extent_mol_s`；**不改** [`hamel/kinetics/homogeneous.py`](../../hamel/kinetics/homogeneous.py) 与第 462 行的 `R9`。
3. 编写并通过 `tests/test_t42b_r8_scale.py`（`1.0×` 逐位一致、历史 `frozen.pkl` 回退 `1.0`、`0.1×` 固定态严格单因素隔离、非法值抛 `PrecalcError`、外层／2(b) 复算／置零复检／`ledger=True` 全链透传；快照相关用例在 `.scratch/t35/1x/` 缺失时 `pytest.mark.skipif` 跳过，参照 `tests/test_hover_drift_study.py`）与 `tests/test_t42b_continuation_gate.py`（覆盖全部白名单与拒绝分支及 `0.2×` 产物留档逻辑）。**上述单测全部通过后方得启动求解器**；交付时须贴 `-rs` 输出，证明快照相关用例在本机**未被跳过**。非快照用例（非法值、门控、桩透传）必须无条件运行。

### B. 输入完整性硬门、O₂ 初值下界与只读预检

在 `reports/t42b-r8-rate-scale-coupled-diagnostic/run.py`（`≤ 240` 行，插入仓库根至 `sys.path`）中：

1. 加载前逐份执行 `exists()` 与 SHA-256 核验（见下文预期哈希表）；任一缺失或失配写出诊断摘要、打印 `BLOCKED_MISSING_SNAPSHOT` 并以退出码 **`2`** 终止。
2. 仅在 `run.py` 内对 `restart` 状态的 `gas_outflow` `O2` 槽位施加 `1e-24 mol/s` 下界，记录 `o2_slots_nudged` 与槽位名列表。
3. 每次调用 `solve_case` 前，在**同一份**已施加下界的 `(state, frozen, release)` 上执行一次只读 `precalculate(iteration=1, consistency=False, fly_ash_fraction=1.0, solver=run_config, r8_rate_scale=target_scale, ...)`，核验未知量数 `518`、`result.frozen.r8_rate_scale == target_scale`、`E(0) ≤ T ≤ E(1)`、`w_f`、床底残差、下行流、床格惰性物与有限性，落盘 `.scratch/t42b/precheck_<stage>.json`；不通过即退出且不调用 `solve_case`。

### C. 耦合求解与有条件 `0.2×` 延拓

1. 构造 `SolverConfig` 副本设 `outer_round_limit = 26`，设 `28 800 s` 墙钟超时（记录**启动与结束的墙钟时间戳**、`wall_elapsed_s`［含休眠］与 `solver_elapsed_s`，二者分列，不以 `solver_elapsed_s` 替代墙钟预算判定）。
2. 直跑 `1.0× → 0.1×`，输出写入 `.scratch/t42b/direct_0p1x/`（落盘 `state.npz`、`frozen.pkl`、`release.pkl`、`run.json`、`summary.json`）。
3. 仅当直跑 `0.1×` 失败且 `_continue_via_02_allowed(summary)` 返回 `True`（严格执行 [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 第 4 项三条精确白名单）时，按同套门控运行 `1.0× → 0.2×`（`.scratch/t42b/step_0p2x/`）；仅当 `0.2×` 收敛并通过全部数值门时，以其三件套续接一次 `0.2× → 0.1×`（`.scratch/t42b/cont_0p1x/`）。无论哪步成功或失败，均如实落盘 `paths.json` 记录实际路径、退出状态与理由。
4. 若直跑或续接的终态收敛，须完整核验 ADR 0012 三块无量纲残差（`≤ 10⁻⁶`）、外部 C/H/O（`≤ 10⁻³`）与能量（`≤ 5×10⁻³`）闭合、[ADR 0029](../adr/0029-vtt-wall-heat-loss.md) 总壁面散热相对差（`≤ 10⁻⁴`）、ADR 0009 床底固体守恒（`≤ 10⁻⁶`）与非负有效域、[ADR 0055](../adr/0055-bed-ash-fly-bottom-split.md) `consistent_ash_relative`，以及 [ADR 0059](../adr/0059-corella-extrapolation-to-950c.md) `950 °C` 终态床温检查线（`check == "passed"`）。

### D. 只读对账脚本、账本与报告

编写 `reports/t42b-r8-rate-scale-coupled-diagnostic/replay.py`（`≤ 360` 行，硬超时 `300 s`，任意 `cwd` 可跑，不启动求解器），读取基线 `.scratch/t35/1x/`（及 `.scratch/t31/run.json`）与 `.scratch/t42b/` 下全部已执行阶段产物，校验全部输入与输出哈希（缺失／失配打印 `BLOCKED_MISSING_SNAPSHOT`、退出码 `2`；数值门失败保留写出 `ledger.json`、打印 `GATES_FAILED=<项>`、退出码 `1`；全部通过退出码 `0`），对每个**已收敛阶段**重跑 `evaluate_residual(..., ledger=True)` **各 1 次**并核对：

1. **三块无量纲残差与能量原始范数（`W`，单列）**、外部 C/H/O／能量、壁面散热、`k_W`、灰平衡余量（`w_f`、`|E − T| / T`）、床底固体守恒与 `ADR 0058` 负存量置零记录。
2. **R8 缩放重建差**：独立调用 `r8_water_gas_shift_rate` 并乘以 `frozen.r8_rate_scale`，与同次 `ledger` 中全部 24 个 `(cell, phase)` 的 `R8` 项逐一比较，按 `max(|q_rebuilt| + |q_ledger|, 1.0)` 归一，最坏值 **`≤ 1×10⁻¹⁰`**；同步核对 `R9` 未被缩放（与原 `r9_methane_reforming_rate` 逐位一致或归一化差 `≤ 1×10⁻¹⁰`）。
3. **七项验收指标对照表**：并列基准 A、`0.1×`（若 `0.2×` 亦收敛则一并单列）、`0.1× − A` 增量与 `Bild 7.10` 工况 1 模拟值（`est_error` 与容差分列），逐项判定通过／边界待定／不通过，并注明整案状态。
4. **全 16 格温度与 [ADR 0059](../adr/0059-corella-extrapolation-to-950c.md) 路径峰值**：不取整终态床峰（`°C`／`K`、所在格、超 `900 °C`／`950 °C` 幅度与格数）、逐轮内层峰值、全程试探点峰值（未收敛阶段同样写出）；对照 [T41 报告](../../reports/t41-freeboard-enthalpy-and-profile-audit/report.md) §5.6 地标温度（中上床、床顶、`free 6` 二次风格、`free 0` 及峰后温降）。
5. **逐格逐相 `Q_WGS` 与 `R8` 级联**：床区正向／逆向／净进度（`bed 7` 单列）、自由空间 `free 7`／`free 6`／`free 5→0`／净进度（明确给出 `free 7–5` 实际 `Q/K` 与方向）、全炉净进度、双口径 R8 反应热（$\Delta H_R(T)$ 与 `298.15 K`，负为放热，注明不重复加进式 2.7），以及 `bed 7`、`bed 0`（悬浮／气泡／混合三列分列）、`free 0` 的 `Q_WGS`。
6. **全反应气相水源与氧源差异账（`0.1× − A`，`mol/s`，分床区与自由空间）**：完整覆盖 `R1`、`R2`、`R3`、`R4`、`R5`、`R6`（含 `bed 7` 逐相氧分配摘要）、`R7`、`R8`、`R9`、`R10`（苯／萘注明合并或分列）与 `R11`（Corella 悬浮相与 Serio 气泡／自由空间分列），并附焦炭碳消耗分段增量（床区／自由空间自由态／自由空间悬停态），支撑对 H1–H4 的逐条检验。

## 范围外（明确禁止）

- 修改 [`hamel/kinetics/homogeneous.py`](../../hamel/kinetics/homogeneous.py)、`data/`（含 `vtt_pressurized.json`、`fig_7_8.json`、`fig_7_10.json`）、既有已批准 ADR，或回改已交付的历史答卷／报告。
- 在代码中修改 `R9` 的灰质量或速率式，或把 `r8_rate_scale` 写入默认配置／`PhysicalConfig`／`SolverConfig`。
- 启用同倍率失败态 B 类重试（ADR 0060 第 1 项 B），或追加 `0.5×`、`0.3×`、`0.05×`、`0×` 等未授权倍率。
- 在本卡中切换至闭合 B／C（S13／S14），或按 `Bild 7.10` 出口残差拟合／反推 `a_R8` 倍率（违反 [ADR 0013](../adr/0013-first-run-preregistration.md) 总则第 4 条）。
- 未经目标所有者批准打开外部未批准文献（Wen & Chaung 1979、Chen et al. 1987、`docs/kurkela1992_part2.pdf`）。
- 修改或删除 `.scratch/t31/`、`.scratch/t35/1x/`、`.scratch/t40-hotstart/` 中的任何已有文件。
- 使用未合并的包装脚本或修改 `OPENBLAS_NUM_THREADS` 替代 `.venv/bin/python`。
- 在本卡中顺带实施 `C11`、`T43`、`fixed_wall_kw`、`S15` 或 Serio `> 900 °C` 治理改动。

## 原文答卷

本卡**不新增**原文页面判读、**不引入**外部未批准文献，沿用已完成审查并合并的 [T42 原文答卷](../../refs/hamel/answers/T42-r8-wgs-rate-and-ash-catalysis-audit.md)（`087950b`）及既批 ADR 0010／0013／0014／0029／0055／0058／0059／0060／0061／0062；在启动任何全炉求解前须核验 [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 已改为 `status: accepted`。执行中若发现必须查阅 Wen & Chaung (1979) 或其他外部文献，或发现方程／实现冲突，立即停止上报。

## 交付物

- `hamel/solver/{frozen, precalc, residual, driver}.py`（最小诊断透传，合计净增目标 `≤ 40` 行、停止线 `80` 行）
- `tests/test_t42b_r8_scale.py` 与 `tests/test_t42b_continuation_gate.py`
- `reports/t42b-r8-rate-scale-coupled-diagnostic/run.py`（`≤ 240` 行，保留（可复现））
- `reports/t42b-r8-rate-scale-coupled-diagnostic/replay.py`（`≤ 360` 行，保留（可复现））
- `reports/t42b-r8-rate-scale-coupled-diagnostic/ledger.json`（全精度账本，含输入／输出 SHA-256、预检记录、`o2_slots_nudged` 与槽位名、实际运行路径与墙钟／求解耗时、ADR 0059 逐轮与全程峰值、全部收敛与重建门、七项对比、全 16 格温度与 `Q_WGS`、R8 级联与双口径热、全反应水源／氧源与碳消耗增量）
- `reports/t42b-r8-rate-scale-coupled-diagnostic/report.md`（精简报告：结论、ADR 0063 批准引用与身份哈希、开跑前单测与预检结果、求解路径与门槛［含墙钟与休眠说明］、H1–H4 逐条实测检验、限制与偏离登记、退出码验证、**唯一首选后续动作与分流**）
- 正式交付 PR 同步原地更新 [STATUS](../STATUS.md) 中受影响条目（CHARTER §8）

## 验收证据与门槛

1. **基线输入 SHA-256 硬核验**（`.scratch/t35/1x/`，加载前统一 `exists()` + 校验，缺失或失配打印 `BLOCKED_MISSING_SNAPSHOT`、退出码 `2`）：

   | 文件 | 预期 SHA-256 |
   | --- | --- |
   | `.scratch/t35/1x/state.npz` | `09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b` |
   | `.scratch/t35/1x/frozen.pkl` | `96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6` |
   | `.scratch/t35/1x/release.pkl` | `86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c` |
   | `data/cases/vtt_pressurized.json` | `0cf281c96dcc9c1a1ed886c1ffbe34fc0949eeee09ed3fbcecad64492d5ce852` |

2. **数值门与退出码**：
   - 开跑前两份 `T42b` 单测全部通过，且 `-rs` 输出显示快照相关用例**未被跳过**（若被跳过，不得启动求解器，须先补齐 `.scratch/t35/1x/`）；`run.py` 对 `0.1×`（及条件 `0.2×`）先落盘预检通过记录再启动求解；
   - 收敛解须同时满足三块无量纲残差 `≤ 10⁻⁶`、外部 C/H/O `≤ 10⁻³`、外部能量 `≤ 5×10⁻³`、壁面散热相对差 `≤ 10⁻⁴`、床底固体守恒 `≤ 10⁻⁶`、非负有效域、`consistent_ash_relative` 达标、Corella `950 °C` 检查线 `passed`；
   - `replay.py` 独立核对 R8 缩放重建差与 R9 未缩放重建差均 `≤ 1×10⁻¹⁰`；退出码 `0`（全通过）、`1`（任一数值门失败，保留写出 `ledger.json` 并打印 `GATES_FAILED=<项>`）、`2`（输入／工件缺失或哈希失配，打印 `BLOCKED_MISSING_SNAPSHOT`），并在报告中记录三分支验证方式。
3. **交付命令**（PR 说明中贴出退出码、`hamel/` 实际净增行数及 `run.py`／`replay.py` 行数；禁止修改 `OPENBLAS_NUM_THREADS`）：

   ```bash
   .venv/bin/python -m pytest -q -rs tests/test_t42b_r8_scale.py tests/test_t42b_continuation_gate.py
   .venv/bin/python reports/t42b-r8-rate-scale-coupled-diagnostic/run.py
   .venv/bin/python reports/t42b-r8-rate-scale-coupled-diagnostic/replay.py
   .venv/bin/python -m pytest -q
   .venv/bin/python tools/check_citations.py
   .venv/bin/python tools/drift_check.py
   ```

   *(既有无关环境项——若本机仍因缺 `pdfplumber` 仅失败 `test_cli_skip_render_does_not_rewrite_png`，或 `drift_check.py` 仅触发既有未跟踪文件与指标未变提示——须逐项核实并如实登记，不得隐匿。)*

## 末尾唯一建议与分流规则（排序，不是因果裁决）

报告末尾须给出**唯一一个**首选后续动作，并显式重申：**本卡结果是闭合 A 下经热启动路径取得的诊断敏感性解，不证明解唯一，也不构成修改默认 `a_R8 = 0.02` 的依据。** 按以下顺序分流：

1. **未收敛／硬停优先分流**：
   - 若因 [ADR 0055](../adr/0055-bed-ash-fly-bottom-split.md) 灰平衡括号失败触发 `DOMAIN_STOP`（无根或粗灰带出超目标），唯一首选为**提前转查 [`C11`](../adr/CANDIDATES.md)**（`ADR 0044 × ADR 0055` 粗灰 `k7` 口径）。
   - 若因其他 `DOMAIN_STOP`、`TIMEOUT`、Corella `950 °C` 终态检查线拒绝（`check = "rejected"`），或经条件 `0.2×` 延拓后仍未收敛于 `0.1×`，如实登记失败（若 `0.2×` 已收敛则一并单列其账目，不外推至 `0.1×`）并上报裁定，**不**自动追加其他倍率。
2. **`0.1×` 收敛并通过全部门时的分流**（综合七项验收差额、分区温度与全反应账判定；`H₂O = 0.085 mol/mol` 仅作相对冻结全扣静态参考 `0.0787` 的**描述性量级参考**，不作硬性阈值）：
   - **分支 A（弱响应）**：床顶 `bed 0` 与出口 `free 0` 的 `Q_WGS` 与气体组分变化均微弱 → 降低 R8 优先级，唯一首选为**转入 `T43`（`X_C`／床区 R2 通道）**。
   - **分支 B（混合响应）**：`Q_WGS`、`H₂`、`CO₂` 明显向 `Bild 7.10` 靠拢，但 `H₂O` 仍留有显著缺口，或伴随 `CO`／`T̄_FRB` 恶化、轴向温差剪刀差扩大 → 登记 R8 为部分杠杆但非唯一根因；结合全反应账在 **`T43`（`X_C`／床区 R2 通道）** 与 **`fixed_wall_kw` 热边界受控诊断** 之间给出唯一首选，并将「R8 × 去悬停 C」登记为待评估的双因子候选。
   - **分支 C（强组分响应且 `X_C` 同步回落）**：`R8 → 床温 → R2` 等耦合通道显著压低 `X_C`，`H₂O` 明显高于冻结全扣静态参考（参照 `~0.085` 量级）且 `CO` 未明显越界 → 唯一首选为**上报目标所有者决定是否按 CHARTER §4.3 申请引入 Wen & Chaung (1979) 原文**以获取与验收量无关的 `a_R8` 独立定标依据，再评估是否补做响应曲线点（如 `0.2×`／`0.05×`）或与去悬停 C 的联合检验。
3. **并列次选简表**（报告中不超过 4 行）：简要注明 `T43`、`C11`、`fixed_wall_kw`、`S15` 的问题对象、成本与本次延后原因；重申 Serio `> 900 °C` 治理 ADR 可独立并行登记。

## 停止条件

- [ADR 0063](../adr/0063-t42b-r8-rate-scale.md) 尚未处于 `status: accepted`：禁止启动全炉求解（可仅停留在单测与预检前准备）。
- 基线三件套（或续接时 `step_0p2x` 三件套）缺失或 SHA-256 失配：打印 `BLOCKED_MISSING_SNAPSHOT` 并以退出码 `2` 终止。
- 启动前只读预检未通过、或运行命中 `_continue_via_02_allowed` 之外的任意失败（含 `DOMAIN_STOP`、`TIMEOUT`、Corella `950 °C` 拒绝 `check = "rejected"` 与平衡／复核门失败）：立即停止并如实交付诊断记录。
- `hamel/` 净增超过 `80` 行、或 `run.py` 超过 `240` 行、或 `replay.py` 超过 `360` 行：立即停止上报申请授权，不得删减校验门或压缩为难读代码。
- 发现 `hamel/` 与既批 ADR 存在未登记冲突，或必须引入未批准外部文献才能继续：立即停止并在 PR 与 [STATUS](../STATUS.md) 中说明所需裁定。
