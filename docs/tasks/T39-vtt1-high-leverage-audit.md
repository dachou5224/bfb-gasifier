# T39：VTT 工况 1 高杠杆偏差审计

> 2026-12-11 本地草稿。任务状态按 CHARTER §8 登记在 [STATUS](../STATUS.md)。

| 字段 | 内容 |
|---|---|
| 工况 | VTT 加压褐煤工况 1，按 Hamel Bild 7.10 的七项指标验收 |
| 执行与审查 | 由目标所有者指定执行会话和独立审查方 |
| 前置 | T31、T35、T36 收敛快照，T33、T35–T38 的报告及账本，以及既有 `S13 / S14` 记录（`reports/t26b-vtt1/driver_report.md`、`reports/t26c-diagnosis/`、`reports/t26i-jacobian/report.md`）。以派发时最新 `origin/main` 为基线 |
| 预算与产物 | 1 个工作日；纯只读离线审计，`hamel/`、`data/`、`docs/adr/`、`tools/` 零改动。答卷：`refs/hamel/answers/T39-vtt1-high-leverage-audit.md`；报告与脚本：`reports/t39-vtt1-high-leverage-audit/{replay.py,ledger.json,report.md}`（`replay.py` 硬上限 **360 行**，目标所有者 2026-12-11 派发前书面批准、登记在 STATUS；声明「保留（可复现）」，单次运行硬超时 300 s） |

## 目标

从 **悬停炭滞留与 R2 有效反应面积**、**床底 R8 与 R5／R6 氧分配**中，选出至多一个有独立证据、值得下一轮验证的差异或既有敏感性对照。优先级同时看证据强度、碳和水的量级、对 H₂／CO₂／CH₄／温度的联动，以及取得耦合结果的成本。若没有达到这一要求的候选，写明最能区分现有解释的一项证据缺口。

## 量级参照

- **出口计量筛选（非耦合，不作调参依据）**：用 T31 湿基出口通量（`F_out = 1.79284 mol/s`）做精确 C/H/O/N 守恒平移。R2 进度减少 `0.0521 mol/s`、等效正向 WGS 减少 `0.0389 mol/s` 时，`F_out ≈ 1.7407 mol/s`，得到 `X_C ≈ 78.10%`、`CO ≈ 0.1629`、`CO₂ ≈ 0.0925`、`H₂ ≈ 0.1030`、`H₂O ≈ 0.1144`、`CH₄ ≈ 0.0180`。其中 H₂O、CH₄ 按现行读图误差仍为边界待定，计量投影也不给出自由空间均温。另按 `data/digitized/fig_7_10.json` 的现行 `est_error` 与 [CHARTER §2.2](../CHARTER.md#2-验收判据)，`target ± (tol − est_error)` 严格通过内窗为：`H₂O [0.1200, 0.1240]`（`est_error = 0.013`）、`CH₄ [0.0120, 0.0140]`（`0.004`）、`T̄_FRB [1157, 1171 K]`（`13 K`），后文须区分“物理偏差”与“读图内窗过窄”。
  - **反投影边界（务必遵守）**：上述 `0.0521` 与 `0.0389 mol/s` 是**从验收缺口反推**得到的（`0.0521 = (0.86639 − 0.7810) × 0.610352`，再加一个等效正向 WGS），不是任何机制的独立测量值。它们只作**量级标尺**，用来判断某候选的影响量级是否与缺口同阶。末尾那一条唯一建议必须按**机制证据强度与可实现 Δ(mol/s)** 排序，**不得**按「谁更快把缺口关上」排序；也不得用这份投影去挑选或标定任何模型设定（CHARTER §1 末段）。
- **悬停炭与 R2 锚点（T31 基准）**：R2 耗水按床区、自由态、悬停态分别为 `0.246357 / 0.016487 / 0.032666 mol/s`（悬停态 R2 单项约 `5.35` 个百分点入炉碳；叠加 `R3 0.001637` 与 `R4 0.000070 mol C/s` 后，悬停态 R1–R4 合计约 `0.03437 mol C/s`，等效 `5.63` 个百分点）。悬停态焦炭存量 `0.08757 kg`（高于自由态全粒级合计 `0.04061 kg`），且全部集中在两个粒级：`k = 3`（`d = 0.347 mm`，`0.05765 kg`，活跃格 `free 7..1`）与 `k = 4`（`d = 0.593 mm`，`0.02992 kg`，活跃格 `free 7..4`）；同期悬停态灰存量仅 `5.98×10⁻⁷ kg`（自由态灰为 `0.08406 kg`）。存量、回落和带出会随闭合改变，当前份额只用于筛选；T37 的全床 `83%` 代偿限于 T31→T36 的终态分解。 [T37 R2 与焦炭账](../../reports/t37-r2-factor-freeboard-transport-audit/report.md)
- **等效 WGS 锚点（T31 基准）**：在固定其它反应进度的计量比较中，若 `0.0195 mol O₂/s` 由 R5 改走 R6，增量等价于正向 WGS 减少 `0.039 mol/s`。T31 的 R8 净耗水按床区、自由空间、全炉分别为 `−0.04663 / +0.01353 / −0.03310 mol/s`；即使冻结态把全炉 R8 源项整体归零，净节水仍低于 `0.0389 mol/s` 的筛选量级，故须分别以两个区段的带符号通量评估方向与大小。

## A. 悬停炭与 R2

1. 复用 T31、T33、T37 的快照和账本，按格、粒级及自由态／悬停态列出焦炭与灰存量、R2 有效外表面积与耗水、R1–R4 分项及总碳消耗。闭合床面净出入、自由空间回落、炉顶带出和底排。重点查明：`freeboard_char_hover_kg = 0.08757 kg` 为何全部聚集在 `k = 3, 4`（列出各格进入项 `c↑ / c↓ / θ↑ / θ↓`），以及悬停态灰存量为何低至 `5.98×10⁻⁷ kg`（区分粒级密度、燃尽释灰去向与捕获／漂移）；说明缩粒、漂移、回落与带出如何影响净碳损失。
2. 对照 Hamel §3.2 与 [ADR 0026](../adr/0026-freeboard-hover-closure.md)、[ADR 0048](../adr/0048-within-class-trajectory-sampling.md)、[ADR 0051](../adr/0051-hover-within-class-drift.md)，逐项标明原文要求、已裁定的悬停窗口及数值近似。对照 [ADR 0044](../adr/0044-char-particle-count.md) 和现行调用，核对 R2 已按 $N_C=M_C/(\rho_P\pi d_k^3/6)$ 计反应颗粒数（`ADR 0017` 第 19 项旧的 $M_C+M_A$ 口径已修订，不重审），并集中核对仍属解释性选择的两项：`ρ_C = ρ_P` 假定与代表粒径 $d_k$／外表面积来源。
3. 复核既有 [S13／S14](../adr/0038-hover-sensitivity-b-c-closure.md) 在当前代码（`hamel/solver/{precalc,residual,driver,frozen,inert_balance}.py`、`hamel/pyrolysis/release.py`）的回落／带出改送、碳灰燃料与焓守恒，以及经历 `T26j / T26k / T26p / T26w` 后的入口、块三对角雅可比和初值兼容性（特别核对 `ADR 0048` 改用 `c↑ / c↓ / θ↑ / θ↓`、`a^t = b^t = F^ej,t = 0` 与 `ADR 0051` 无漂移后改送账是否无重计或漏项）。结合 `reports/t26b-vtt1/driver_report.md`（迭代 1 `DOMAIN_STOP`）与 `T26c` 修正记录，说明早期失败点与当前是否仍存在阻断；**并在 `T31` 冻结态上仅做只读残差／记账核对**，报告 `hover_closure = "B" / "C"` 的 `redirect_char / redirect_ash / redirect_fuel / redirect_enthalpy`（`kg/s`、`mol C/s` 与 `W`），不启动 Newton 或外层求解。若未找到独立支持的闭合修正，基于现有证据比较 `S13` 与 `S14` 哪一个最先能辨别滞留与出口碳的关系。

## B. R8 与 R5／R6 的氧分配

1. 核对 R8 式 (5.43)、(5.45)–(5.46) 的化学势、压力单位、符号、催化灰质量和相区（明确代码传入 `m_A` 还是 `m_A + m_inert`，以及自由空间是否同时计入 `freeboard_ash_free_kg` 与 `freeboard_ash_hover_kg`）。按 `bed 7..5`、其余床格、`free 7`、`free 6`、`free 5..0` 列出 $Q/K$、灰质量、单位灰速率及带符号水源项。在固定状态下做两项只读离线归零对照（全炉 `R8 = 0`、仅床区 `R8 = 0`），并列 `Δq_H2O / Δq_CO2 / Δq_H2 / Δq_CO` 并标注为非耦合离线量、不作耦合预测，以说明全炉统一改变 R8 如何同时影响床区耗水与自由空间逆向产水。区分原式实现差异、床区 `m_inert` 口径与 [ADR 0013](../adr/0013-first-run-preregistration.md) 对 $a_{R8}=0.02$ 的已登记外推。
2. 复用 [T33 原文答卷 §8](../../refs/hamel/answers/T33-bed-to-secondary-audit.md) 的 R5 式 (5.36)–(5.37) 和表 5.3，比较表列两套参数、浓度基准、现行调用及 `free 6` 混合高温（`T31` 约 `1042.56 °C`）下的 `R5 / R6` 速率比。只核对 `free 6`（单相）和 `bed 7`（拆悬浮／气泡两相）的一次／二次风入口与分相、床内相间交换符号、R5／R6／R10 耗氧（`T31` 锚点：全炉 `R5 = 0.07331`、`R6 = 0.13947 mol O₂/s`；`free 6` `R5 = 0.04164`、`R6 = 0.03670`；`bed 7` 合计 `R5 = 0.03167`、`R6 = 0.10277`、`R10 = 0.00037`）。用同一控制体列出 T31 基准与 T35、T36 的可比证据。不重查 `R6 / R7` 原论文量纲（T32 已排除）；单独的 `bed 7` 富氢／贫氢阈值研究留待主线定位后安排。

## 原文与验收

- **原文答卷与硬门**：优先复用已审答卷与冻结转录（[T37 原文答卷](../../refs/hamel/answers/T37-r2-and-freeboard-upper.md) §1、§3、§4、§5，[T33 原文答卷](../../refs/hamel/answers/T33-bed-to-secondary-audit.md) §4、§7、§8、§9、§11，`refs/hamel/transcription/ch3_2_freeboard.md`、`refs/hamel/transcription/ch5_kinetics.md`），不重复抄录已核定条目。凡需新增核对或逐项复查的原页，执行者须按 `hamel-source-check` **亲自查看 `refs/hamel/pages/NNN.png` 像素**（索引页码：式 (2.6) `PDF 18 右／S. 17`；§3.2 `PDF 28 左／S. 36` 起，其中 §3.2.4 `PDF 31 右–34 右／S. 43–49`、式 (3.82) `PDF 32 左／S. 44`、式 (3.88) `PDF 33 左／S. 46`；R2 与缩粒外表面式 (5.11) `PDF 53 左／S. 86`、式 (5.24)–(5.25) `PDF 54 左／S. 88`；R5 式 (5.36)–(5.37) 与表 5.3 `PDF 55 左–右／S. 90–91`；R8 式 (5.43) `PDF 56 左／S. 92`、式 (5.45)–(5.46) `PDF 57 左／S. 94`）。**若执行环境无法读图，须立即停机回报**；答卷写至 `refs/hamel/answers/T39-vtt1-high-leverage-audit.md`，**经总司令明文批准后方可编写诊断脚本**。
- **脚本与复算校验**：T31 用 `reports/t33-bed-to-secondary-audit/ledger.json` 的 `identity.files` SHA-256 核验，T35、T36 分别用 `reports/t35-bed-exchange-coupled-diagnostic/ledger.json` 与 `reports/t36-wall-heat-loss-split-diagnostic/ledger.json` 的 `hashes` 核验；快照缺失或失配时输出 `BLOCKED_MISSING_SNAPSHOT`，不触发任何求解器。`replay.py` 在导入 `hamel` 前须先把仓库根插入 `sys.path`（脱离 editable 安装、任意 `cwd` 可复跑）；仅允许有限次只读调用 `evaluate_residual`（每份基线快照 `1` 次 + A.3 `B / C` 冻结态记账核对），严禁调用 Newton、预计算迭代或耦合求解器。归一化复用 `hamel/solver/driver.py:_references(physical)`（干基燃料参考流 `0.0114905 kg/s`，ADR 0012），区分重建差与求解残差，保留分相、分区和全炉的带符号收支。发现差异时给出原页／ADR、代码位置、受影响格态及数量级。
- **验收口径与边界项**：出口判定沿用 [CHARTER §2](../CHARTER.md#2-验收判据)。并列七项当前判定及 `target ± (tol − est_error)` 严格通过内窗，列清化学计量检查无法给出的温度结果与 CH₄ 约束。`Bild 7.10` 边界点复核（重点评估 `H₂O / CH₄ / T̄_FRB` 的 `est_error`）作为**可并行另开的辅助读图任务**，不在本卡内修改 `data/digitized/fig_7_10.json`；位于读数误差带内的点继续登记为边界待定。
- **交付与唯一建议**：交付 `reports/t39-vtt1-high-leverage-audit/report.md` 短报告及 `ledger.json` 全精度表。末尾只给一个首选后续动作，写明证据、预计的影响方向、需求量级、耦合验证成本与停止／验收条件。优先采用经证实的实现修正；若只有敏感性证据，首选已登记的单一对照（如 `S13` 或 `S14`）。正式交付时运行 `tools/check_citations.py` 与 `tools/drift_check.py`，并原地更新 `docs/STATUS.md` 的 T39 条目。

## 范围边界

本卡限于原页、ADR、实现和已有收敛快照的只读审计。模型改动、参数扫描、验收 JSON 改写与全炉求解另行立卡。若主线结果显示 CH₄ 仍卡边界，随后核对热解焦油／焦炭分配和式 (4.21)–(4.24) 的 `wf`／`waf`，沿用章程转化为干气加焦油的 $X_C$ 口径。Serio 超温另行提交 ADR 裁定（主线无需等待）；Serio／S15 耦合、`bed 7` 两相氢供给专卡、T36 高倍率续跑和颗粒温度专卡排在本轮之后。到达时限时交付已核实项、候选及证据缺口。
