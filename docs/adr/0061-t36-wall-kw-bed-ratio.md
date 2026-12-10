---
status: accepted
---

# 求解手段登记：T36 壁面热损分区比值 `wall_kw_bed_ratio`（CHARTER §5／§9；不改方程与默认设置）

> **状态：已批准（2026-12-10 总司令批准，目标所有者确认；审查方 codex 于 `5b048ac` 技术复审通过）。** 按 CHARTER §8，本类 ADR 由总司令裁定批准，审查方 codex 审查，目标所有者可否决。本 ADR 只登记 T36 诊断的**比值参数与透传**，不改变 ADR 0029 的壁面热流形式、总散热 21 700 W 与外侧温度 298,15 K，也不把任何比值写入默认模型设置。批准附两条约束，见「批准记录」。
>
> 起因：T36 任务卡（PR #191，复审提交 `3fe055c`）要求在固定总壁面散热的前提下，把床区与自由空间的壁面传热系数比 \(r_W=k_{W,\mathrm{bed}}/k_{W,\mathrm{free}}\) 作为受控诊断量。原文答卷 `refs/hamel/answers/T36-wall-heat-loss-scope.md` 已写明：Hamel 表 2.1 只列一个 „Wärmedurchgangskoeffizient der Reaktorwand“ 输入项，式 (2.7) 每格只有一个 \(\dot Q_{W,i}\)，§7.1.3 与 Kurkela & Ståhlberg (1992) 均未给出分区比值；该比值是**诊断性构造**，不是原文数据。

## 裁定（待批准）

1. **参数**：`wall_kw_bed_ratio` 为诊断比值 \(r_W=k_{W,\mathrm{bed}}/k_{W,\mathrm{free}}\)，缺省 `1.0`。它不是物理输入，不进入 `PhysicalConfig`，不写入 `data/cases/vtt_pressurized.json`，也不进入默认求解配置。
2. **透传**：只从 `precalc.py` 经 `frozen.py` 透到 `residual.py` 与 `driver.py`。`wall_kw_bed_ratio == 1.0` 时走既有均一 \(k_W\) 路径，数值逐位不变；`r_W \ne 1.0` 时床区 8 格的 \(k_{W,\mathrm{bed}}=r_W\,k_{W,\mathrm{free}}\)，自由空间 8 格（含锥段 `free 7`）统一为 \(k_{W,\mathrm{free}}\)。
3. **守恒**：每轮外层按 \(\dot Q_{W,\mathrm{target}}=21\,700\,\mathrm{W}\) 求 \(k_{W,\mathrm{free}}\)：
   \[
   k_{W,\mathrm{free}}=\frac{21\,700}{r_W\sum_{i\in\mathrm{bed}}A_{W,i}(T_i-T_{\mathrm{amb}})+\sum_{j\in\mathrm{free}}A_{W,j}(T_j-T_{\mathrm{amb}})},
   \]
   \(T_{\mathrm{amb}}=298{,}15\,\mathrm{K}\)。外层收敛时总壁面散热相对差须满足 ADR 0029 的 \(\le 10^{-4}\)。`residual.py` 与 `driver._wall_heat` 共用 `frozen.k_w_w_m2_k`（存 \(k_{W,\mathrm{free}}\)）与同一比值，不各算一套。
4. **固定项**：`bed_exchange_factor = 1.0`，ADR 0009、ADR 0029、ADR 0055 与全部动力学、自由空间闭合不变；总散热与外侧温度不变。
5. **失败与重试**：本比值只用于 T36 的受控诊断。求解手段复用 ADR 0060 时，A 路径只接受同工况、已通过 ADR 0012／0009 全部核验的上一档收敛终态；B 路径同一比值至多重试一次，只限「外层已对齐、最终一致性检查未过」且确由上一轮释放分布滞后造成，须经 `_retry_allowed` 门控并逐例写明失败项与滞后依据。超轮数、`DOMAIN_STOP`、`DAMPING_FAILED`、内层 \(\nu_{\max}\)、`TIMEOUT`、Corella `950\,^\circ\mathrm{C}\) 检查线拒绝一律不重试。

## ADR 0060 在本卡的复用边界

- **只用于 T36 诊断**，不自动扩展到正式验收主线，也不使任何 \(r_W\ne 1.0\) 成为默认设置或应采纳的闭合。
- `restart` 接口的 A 路径只接同工况、已通过 ADR 0012／0009 全部核验的上一档收敛终态（`state.npz` + `frozen.pkl` + `release.pkl`，同一次运行同一状态写出）。
- B 路径同一 \(r_W\) 至多一次，入口按 `_retry_allowed` 逐字判定；报告须写明具体失败项（T36 预期为 ADR 0009 床底固体守恒残差）与「上一轮释放分布滞后」的依据。该类别之外的失败不重试。
- O₂ 零出流单侧边界的 \(10^{-24}\,\mathrm{mol/s}\) 初值下界只写在 `reports/t36-wall-heat-loss-split-diagnostic/run.py`，不进 `hamel/`；逐点记录 `o2_slots_nudged`。
- 两档之间允许插入一档中间值（`1.5` 或 `3.0`）各一次；**插步门与同档 B 重试门分开**：`DOMAIN_STOP`、Corella `950\,^\circ\mathrm{C}` 检查线拒绝与 7200 s 硬超时一律**不插步**、立即停止该分支（`_interpolate_allowed`）。插步点通过收敛核验后先登记（`_record_path`）再解目标档，目标再次失败时该点仍进入 `ledger`。不放宽任何残差门、外层门、有效域或 Corella 检查线。
- 单次全炉求解硬超时 7200 s。

## 与现有 ADR 的关系

| 现有条目 | 关系 |
|---|---|
| ADR 0029（壁面散热） | 不改。形式、总量 21 700 W、外侧温度 298,15 K、面积公式与 \(\le 10^{-4}\) 外层门原样使用；本 ADR 只把单一 \(k_W\) 拆成诊断比值下的两个系数 |
| ADR 0060（restart、O₂ 下界、延拓） | 仅在本卡范围内复用，边界见上节；不扩大其适用范围 |
| ADR 0012（收敛门） | 不改 |
| ADR 0009（床内固体输运） | 不改；`bed_exchange_factor = 1.0` |
| ADR 0059（Corella 950 °C） | 不改 |

## 验证

- `tests/test_t36_wall_split.py`（5 项）：`r_W = 1.0` 与原均一 \(k_W\) 路径逐位相同；\(r_W=2.0,4.0\) 时总散热守恒且每格床区／自由空间系数比精确等于 \(r_W\)；非正比值报错。
- `tests/test_t36_baseline_compare.py`（3 项）：只报告字段不误报、物理量改动必报、状态不一致必报。
- `tests/test_t36_interpolation_gate.py`（11 项，不跑模型）：`DOMAIN_STOP`／`TIMEOUT`／Corella 拒绝不插步；码 3 基线失配不插步；1.0 无中间档即返回；普通跨步失败插一档且目标再失败时插步点仍登记；`ledger` 能收集该点；空 `.scratch` 下 `from 1.0` 可冷启动并在基线门通过后写 `paths.json`；基线失配时不登记；延拓缺上一档时报可读错误且不启动求解。
- 冷启动 `r_W = 1.0` 的 `state.npz` 须与 T31 基准同 SHA-256，`run.json` 物理量逐项一致（只排除 `elapsed_s` 与只报告字段 `outer`）。
- 收敛点须通过 ADR 0012 三块残差、外部 C/H/O 与能量、ADR 0029 总壁面散热相对差、ADR 0009 床底固体守恒与有效域、ADR 0059 的 Corella 检查线；逐项写入 T36 报告与 `ledger.json`。

## 批准记录

- 2026-12-09 执行者起草。待总司令裁定、codex 审查、目标所有者可否决。
- 2026-12-10 按 PR #192 首轮独立审查（P1：插步门；P2：插步点登记）修订「失败与重试」与「验证」两节；技术内容仍待审查方确认后按 CHARTER §8 完成裁定／批准记录。
- 2026-12-10 按复审 P2（空 `.scratch` 下 `from 1.0` 因无条件读 `paths.json` 而失败）修订：冷启动不读 `paths.json`，只有延拓才校验上一档登记；复算命令改为单条 `from 1.0`。
- **2026-12-10 批准**：总司令裁定本 ADR 全部条款生效，目标所有者确认；审查方 codex 于 `5b048ac` 技术复审通过（诊断接口、失败交付与复算控制流）。附两条约束：
  1. **第 5 项的重试与插步**：代码只能按 `status`／`reason` 判定失败类别，不能自行验证「释放分布滞后」这一病因。因此报告须逐例给出具体失败项与滞后依据；仅凭通用 reason 文字重试，视为超出本 ADR 范围。对 T36，实际出现的是 `DAMPING_FAILED`（O₂ 幂变量单侧边界）与「外层超过 `outer_round_limit`」（固体流与灰平衡摆动），两者都不进入 B 重试。
  2. **适用范围**：本 ADR 只覆盖诊断参数、透传与守恒式，**不构成任何 \(r_W\ne1.0\) 的物理正当性**，也不构成分区壁面散热假说已获支持。「接口已批准」不得读作「分区分配已被接受」。任何比值要进入默认模型，须另立基于独立物理依据（衬里热阻、分区散热实测等）的裁定，并改写 ADR 0029。
- 批准时的执行状态（只作记录，不参与本 ADR 的效力）：T36 的 `2×` 两条路径均未收敛，`4×` 未启动，`8.4×` 未跑；已收敛点只有 `1×`（与 T31 同哈希）与 `1.5×`（插步），归类记为未定／未完成。
