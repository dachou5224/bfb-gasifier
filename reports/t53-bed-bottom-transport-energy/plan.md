# T53 阶段 B 计划（冻结稿）

- 任务卡：[T53](../../docs/tasks/T53-bed-bottom-transport-energy.md) §3；放行：阶段 A 复核提交 `ab30ee2` 通过独立审查后放行阶段 B。
- 分支 `task/T53-bed-bottom-audit`，阶段 B 起点 `ab30ee2`。
- 本计划在写脚本、运行之前冻结并单独提交；冻结后不改。执行中如需偏离，在 `report.md` 中登记，不回改本文件。

## 1. 输入与哈希（先核后用）

哈希来源：`reports/t50-newton-globalization/evidence_manifest.json`（`stage_d_inputs` 与 `artifacts`）。运行脚本第一步逐项重算 SHA-256，任一不符即停止。文件已在 `.scratch/t50/a/` 就地存在，无需解包；不重建任何历史求解。

| 文件 | SHA-256 | 用途 |
|---|---|---|
| `.scratch/t50/a/precalc_log.json` | `615b6c94a3a884753524ebbaad64db851965bfa7e665903e13b0b1d452e818bc` | 8 次预计算的轮次、反馈输入与床底余差 |
| `.scratch/t50/a/state_07.pkl` | `314e43653ef7aa5c94033a56053d8729dc0a553a357dc8b76bec2be900b66970` | 第 2 轮末状态（第 7 次预计算的输入状态） |
| `.scratch/t50/a/state_08.pkl` | `4b31bc31b9dba7e44f3e4d85efa655cb3f239fed1505549c005e7f1d732e0466` | 第 3 轮末状态（第 8 次预计算的输入状态；B3 固定状态） |
| `.scratch/t50/a/frozen_07.pkl` | `106e907283ec21baf4731c96d73960630340bd57284f935b1b6ad62ec4d96477` | 第 7 次预计算冻结量（第 3 轮使用） |
| `.scratch/t50/a/frozen_08.pkl` | `50285b42d3df80db3d2c9f37ed238405475f9ded1c399d39767085d32dbc3d47` | 第 8 次预计算冻结量（第 4 轮入口使用） |
| `.scratch/t50/a/round_3_end.npz` | `1ef7b0aaa8325062bf26f1cd4dda63a7fb32092039b1754a8a3df09f355c4c01` | 第 3 轮末 `x`、`F`、槽名 |
| `.scratch/t50/a/r4_step.npz` | `80ae608800ebaa25d7d836d97660c3c8e451eb6b2ce06b20e78955c50e19439c` | 第 4 轮入口 `x_entry`、`F0` |
| `.scratch/t50/a/r4_names.pkl` | `8837035402f5fd6996ba5bad54638b4e099f98dbc49d31ee5bece27c82e7865f` | 第 4 轮槽名 |
| `.scratch/t50/a/frozen_06.pkl` | `1128d728cacefb42a238b218340327826274920f052116f21aad67e299902e29` | 只用于核实上一轮反馈 |
| `.scratch/t50/a/round_2_end.npz` | `7183a3aa2505535c5015b6bb134eb087739e43f7ee6ad4bc13e9876f9f0e2587` | 只用于核实上一轮反馈 |
| `.scratch/t48/s16_case.json` | `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6` | 同清单工况：燃料水分、灰分、进料流率 |

已做的只读预检（不计入诊断脚本）：`state_08` 在 `frozen_08` 下打包与 `r4_step.x_entry` 逐位相同；`round_3_end.x` 按 `frozen_07` 解包后与 `state_08` 的床温、焦炭存量差为 0；`round_2_end.x` 按 `frozen_06` 解包后与 `state_07` 一致。

缺测处理：本卡需要而清单中没有的量（例如释放分布对象 `release.pkl` 不在 `.scratch/t50/a/`）明记为缺测，按任务卡允许的替代口径处理（用 `pyro_bed_mol_s` 乘摩尔质量求总失重），不重建。

## 2. 命令与计时

```
.venv/bin/python reports/t53-bed-bottom-transport-energy/balance.py
```

- 脚本第一步核哈希，第二步合成两格自检，然后依次 B1、B2、B3。
- 计时：脚本内部 `time.perf_counter()` 记录总墙钟与各段墙钟，写入 `.scratch/t53/timing.json`；累计墙钟含失败尝试，上限 10 min。
- 原始输出只写 `.scratch/t53/`：`timing.json`、`balance_raw.json`（未舍入数）、`hash_check.json`。
- 交付：`reports/t53-bed-bottom-transport-energy/balance.csv`（LF 行尾）、`report.md`、`manifest.json`（输入与计数清单）。

## 3. 限额与禁止

- 诊断 Python 净增 ≤ 250 行（`balance.py` 一个文件）。
- 生产改动 0、预计算 0、`evaluate_residual` 调用 0、建阵 0、牛顿步 0、全炉求解 0。
- 只用数组运算、单位换算与既有物性函数（`enthalpy_j_mol`、`char_specific_enthalpy_j_per_kg`、`ash_specific_heat_j_per_kg_k`、`molar_mass_kg_mol`）以及 `pack_state`／`unpack_state` 做表示变换核对。
- 不拼接 `frozen_07` 与 `frozen_08` 的字段：B3 的两组计算各自使用一份完整冻结量。
- 不改参数、不扫描。

## 4. 核账口径

### B1 上行与净下行

1. 由 `precalc_log.json` 与驱动代码列出第 7、8 次预计算的外层轮次、输入状态、是否复核，以及 reaction、回落、fuel_return、改送、释放失重、排灰、燃料外排各项的发生轮、消费轮、符号与单位。如实写明一致性复核不调用 `_feedback` 的时序（本样本第 4 轮未进入复核，只作代码事实记录）。
2. `U_15 = k_auf,15 · M_15`、`D_14 = m_dot_ab,14`、`N = D_14 − U_15`，分别对 `frozen_07`、`frozen_08` 计算；分开报告 `k_auf,15` 与 `M_15` 的变化。
3. 独立求 `N`：对 `b0…b14` 整体固体守恒，`N_ind = 床面回落 − 床面抛出 + 进料(b14) + Σ_{0..14} reaction − Σ_{0..14} 失重`。回落取 `b_free[-1]·(焦炭+灰)[-1] + fuel_return`，其中自由空间存量取该次预计算的输入状态；reaction 取日志中该次预计算的输入；失重取上一次冻结量的 `pyro_bed_mol_s @ 摩尔质量`（ADR 0053 第 3 项：取上一次预计算）。禁止用 `D_14` 倒推任何缺项。
4. 由 `b15` 核对日志 `bottom`：`b15` 余差 = `D_14 − U_15 + reaction_15 − 失重_15 − 排灰`。
5. 以 kg/s 报两轮及差值；共同循环量取 `U_15`，净流量取 `N`。T52 导航值：上行 0.38664→0.48481、下行 0.39698→0.48771、净下行约 10.33→2.89 g/s，只作导航。

### B2 组分

- 上行（`b15 → b14`）：焦炭 `k_auf,15·m_C,15,k` 求和、灰 `k_auf,15·m_inert,15`、燃料 `Σ fuel_up_bed[15]`；下行（`b14 → b15`）：焦炭 `m_dot_ab,14·m_C,14,k/M_14` 求和、灰 `m_dot_ab,14·m_inert,14/M_14`、燃料 `Σ fuel_down_bed[14]`。`m_inert = M − Σ m_C − Σ fuel_bed`。
- 组分和与 B1 总量比较，保留有符号差额；同一界面两格的对应收支核对等大反号（同一冻结量与同一状态下按定义成立，记为同轮恒等式）。
- 燃料干湿基：`fuel_bed` 为实际质量（湿燃料 + (1−水分)×干燥后燃料当量），`fuel_up/down` 为实际质量流；用工况水分核对口径。
- 分列：同轮代数恒等式；冻结输运与新库存并用的差异；只在外层收敛时才要求的闭合。过渡态余差非零或相邻轮变化大，单独不判错。

### B3 焓

- 固定 `state_08`，分别配完整 `frozen_07`、`frozen_08`。先报第三轮解、第四轮入口与变换往返（`frozen_07` 解包 → `frozen_08` 打包）的差别。
- 逐向按流出格温度、同一焓基准分列焦炭、灰、燃料与气体的质量流和焓流；核对两格内部通量抵消。
- 床底能量行带符号贡献：下行流入 `+H_down,14`、上行流出 `−H_up,15`、壁损流出 `−Q_W,15`、其余（上行流入 `+H_up,16 = 0`、下行流出 `−H_down,15 = 0`、一次风、排灰、反应与释放不在本脚本重算的项）。两组之差与存档 `F0 − F3` 对照；`F3` 取 `round_3_end.F` 的 `bed[b=15,geo=0].temperature` 行，`F0` 取 `r4_step.F0` 的同名行。T52 导航值 +96.856、−113.766、−0.009 kW，合计 −16.920 kW。
- 以 `state_08` 的 `b15` 温度为共同参考，把固体焓变化拆成同温质量与组成项、流出格温差项，两项之和须还原原值；该拆分依赖参考温度，不据此认定热点或反馈错误。
- 反应与释放焓不在本脚本重算（需要生产残差路径），其贡献由 `F0 − F3` 与已算各项之差给出，并标明为“未独立重算”。

## 5. 判据

- 合成两格自检：两格界面上行、下行流向，内部通量抵消，单位 kg/s 与 W。
- 同状态、同口径的代数恒等式：质量 ≤ 1·10⁻¹⁰ kg/s，能量 ≤ 1·10⁻³ W + 1·10⁻¹⁰·Σ|参与项|，用未舍入数。
- 跨表示差异（如 `frozen_07` 与 `frozen_08` 槽表不同、往返变换）另列可验证的修正或误差界。
- 超差先定位首个不等式；无法解释即记未决。
- 这些是离线复算精度，不替代求解收敛门。

## 6. 交付判定

`report.md` 首页直接回答：首个不相符项（或未发现）、−16.920 kW 是否对清、能否恢复 S16、按任务卡 §4 优先级给出的唯一一项建议。提交前运行 `pytest -q`、`tools/check_citations.py`、`tools/drift_check.py`、`git diff --check origin/main...HEAD`；`pytest` 缺 `pdfplumber` 与 `drift_check` 的本地未跟踪文件、31 天指标停滞按已确认的章程 §9 口径单列。
