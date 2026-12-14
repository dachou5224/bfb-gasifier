# T42：R8 水煤气变换速率、催化灰口径与 `bed 7` 氧分配只读审计

> 2026-12-14 本地草稿。任务状态只记在 [STATUS](../STATUS.md) 的任务表中（CHARTER v0.10 §8），本卡不设状态栏。

| 字段 | 内容 |
|---|---|
| 工况 | VTT 加压褐煤工况 1（`CASE_VTT_PRESSURIZED_1`），按 Hamel Bild 7.10 的七项指标验收 |
| 执行者 | 由目标所有者指定执行会话 |
| 审查方 | 由目标所有者指定独立审查方（总司令／codex，按 CHARTER §8 审查分级） |
| 前置任务 | T31（基准 A）、T40 热启动（S14，PR #200，基准 C）收敛快照；[T33 报告](../../reports/t33-bed-to-secondary-audit/report.md)、[T37 报告](../../reports/t37-r2-factor-freeboard-transport-audit/report.md)、[T40 报告](../../reports/t40-s14-hover-cold-start/report.md)、[T41 报告](../../reports/t41-freeboard-enthalpy-and-profile-audit/report.md)（PR #203 合并后）及对应 `ledger.json`。以合并 PR #203 后的最新 `origin/main` 为基线 |
| 分支 | `task/T42-r8-wgs-rate-and-ash-catalysis-audit` |
| 时间上限 | 0.5–1 个工作日 |
| 预算与产物 | 纯只读离线审计，**`hamel/`、`tools/`、`data/`、`docs/adr/` 零改动**。答卷：`refs/hamel/answers/T42-r8-wgs-rate-and-ash-catalysis-audit.md`（原文核查与覆盖率卷，**须先审后写脚本**）；脚本与报告：`reports/t42-r8-wgs-rate-and-ash-catalysis-audit/{replay.py,ledger.json,report.md}`（`replay.py` 硬上限 **360 行**，沿用 T38／T39／T41 已批准档位，声明「保留（可复现）」，单次运行硬超时 `300 s`；**若容纳不下，按停止条件交付缺口并申请另行批准**，不得删除校验门、压成难读代码或增加 `evaluate_residual` 调用次数） |

## 目标

在不启动求解器、不修改冻结动力学与 ADR 的前提下，围绕 R8 水煤气变换反应（$\mathrm{CO + H_2O \rightleftharpoons H_2 + CO_2}$）完成三件事，并附表收口 T41 候选一的零求解开放项：

1. **逐格逐相 R8 账与平衡裕度**：在基准 A（`.scratch/t31`）与 C（`.scratch/t40-hotstart`）全炉 16 格上给出参与反应相的组分、催化灰质量、`K_eq(T)`、`Q_WGS`、`Q/K`、带符号速率、**双口径反应热**（当地温度 $\Delta H_R(T)$ 与 `298.15 K` 基准）及无量纲松弛数 `Da_R8`，量化床区下段正向／上段逆向级联与自由空间 `free 7–6` 聚集效应。
2. **原文与催化灰口径核查**：回到 Hamel 与 Kurkela & Ståhlberg (1992) 的渲染页面，核清 `a_R8 = 0.02` 外推边界、床灰与飞灰是否存在活性区分依据，以及 Hamel 第 92 页／Bild 5.11（莱茵褐煤实验 $K_{\exp}$ 高于 $K_{eq}$）与 Bild 7.10 模拟出口（$Q \approx 0.496$）之间的张力；同步纠正既往 T37／T39 答卷把 ADR 0010 第 3 条仍记为“暂定”的陈旧引述。
3. **`T42b` 出口接口裁定依据**（**本卡不立 `T42b`、不运行耦合**）：为后续单因素耦合卡 `T42b` 的三项待定参数——**是否启动**、**作用范围（全炉统一 `a_R8` vs. 仅床区催化灰因子）**、**非零倍率量级**——提供可核验的数据与文献依据；并在**附表**完成 `bed 7` 逐相氧分配与 T41 §7 候选一实现合同核对。

## 已有事实与口径约束（执行前务必遵守）

- **ADR 冻结层级（务必勿沿用 T37／T39 旧记法）**：[ADR 0010](../adr/0010-kinetics-source-gaps.md) 第 3 条原将 R8 选式记为“暂定 A/B”，**已由 [ADR 0013](../adr/0013-first-run-preregistration.md) 第 3 项（2026-10-17 批准）取代**。现行冻结口径为：采用 Wen & Chaung (1979) **式 (5.45)**，$p$ 取 `atm`（ADR 0010 第 2 条），$k_{eq,R8}$ 取式 (5.43)（ADR 0010 第 1 条），保留逆向有符号进度（ADR 0010 第 11 条）；**`a_R8 = 0.02`**（式 5.48，[R8 速率实现](../../hamel/kinetics/homogeneous.py) 第 12 行）是把气流床模拟参数**外推**到流化床的解释性选择。**ADR 0013 总则第 4 条禁止以“更接近验收出口值”作为修改冻结项或挑选倍率的依据。**
- **现行灰质量传参与线性性**：按 [残差装配](../../hamel/solver/residual.py) 第 97、190、192、196、461–462 行，床区悬浮相向 R8 传入 `m_inert[cell] = geometric_mass_kg - bed_char_kg.sum() - fuel_bed_kg.sum()`，气泡相传 `0.0`，自由空间传入 `freeboard_ash_free_kg.sum() + freeboard_ash_hover_kg.sum()`；**R9（甲烷重整）在同一处共用同一 `ash` 参数**。[ADR 0014](../adr/0014-vtt1-input-rulings.md) A1 裁定工况 1 床料由燃料焦炭与灰组成、**不含惰性砂**；A6 仅覆盖 Corella 催化剂质量（`bed_char + m_inert`），未另给 R8 有效灰份额。式 (5.45) 对 `a_R8 × m_ash` 严格线性。
- **已知 T33／T41 基准锚点（复算须一致，不重复 T33／T41 全表）**：
  - `bed 7 / bed 6→0 / free 7 / free 6` 的 R8 气相水源项（`mol/s`，等于 R8 进度 $\dot\xi_{R8}$ 的相反数）：A 为 `−0.030932 / −0.015702 / +0.004604 / +0.008367`；C 为 `−0.032807 / −0.013999 / +0.004918 / +0.009698`（[T41 报告](../../reports/t41-freeboard-enthalpy-and-profile-audit/report.md) §4.1）。
  - 床顶 `bed 0` 出口：`y_H2O` 在 A 为 `0.09615`（`F_tot = 1.3777 mol/s`）、C 为 `0.09518`（`F_tot = 1.3824 mol/s`）；体系出口 `free 0`：A 为 `0.06027`（`1.79284 mol/s`）、C 为 `0.07737`（`1.76475 mol/s`）。
  - 地标温度差：按 T41 §5.6，模型中上床与床顶比 Bild 7.8 低约 `85–98 K`，二次风格高约 `90–106 K`。
  - 冻结态壁面参照：C 温度代入 A 冻结 `k_W` 得 `22 468.80 W`（对 `21 700 W` 为 `+768.80 W`／`+3.54%`，T41 §3.6）；热边界诊断暂缓，本卡不展开。
- **验收口径与守恒投影边界**：[Bild 7.10 数字化数据](../../data/digitized/fig_7_10.json) 工况 1 模拟值仍是唯一验收目标（湿基，按 [CHARTER §2.2](../CHARTER.md#2-验收判据)，读图误差 `est_error` 与验收容差分列）：`T̄_FRB = 1164 K`（`est_error = 13`，`±20 K`）、`X_C = 78.1%`（`1.3`，`±3 pt`）、`CO = 0.164`（`0.009`，`±0.0164`）、`CO₂ = 0.091`（`0.004`，`±0.015`）、`H₂ = 0.109`（`0.004`，`±0.015`）、`CH₄ = 0.013`（`0.004`，`±0.005`）、`H₂O = 0.122`（`0.013`，`±0.015`）。T31 进料与固定微量组分下的严格 CHO 闭合值（约 `0.1091`）仅可称为**指定边界条件下的守恒投影**，不得称作 Hamel 真实水位。
- **坐标与归因边界**：维持 T41 规则——不把 `ξ` 与模型 `z / 3.5 m` 硬映射，不以“氧在第二格已耗尽”的格号字面是否重合作为排除门；**所有冻结计量平移与 `Da_R8` 均为局部／静态尺度，不得写成耦合预测或因果占比**。

## 范围内

### A. 全炉逐格逐相 R8 账、双口径反应热与松弛尺度（A 与 C 并列）

1. 调用 `evaluate_residual(x, frozen, ledger=True)`（A、C **各 1 次，共 2 次**），逐格输出 `bed 7..0` 与 `free 7..0` 共 16 格的 R8 完整账目：
   - 格温 `T`（`K`）、压力 `P`（`Pa`）、参与反应相灰质量 `m_ash`（床区悬浮相为 `m_inert`，自由空间分列 `ash_free`、`ash_hover` 及其和；气泡相显式记 `0.0`）、床区悬浮相与气泡相各自摩尔流 `F_susp`、`F_bub` 及混合流 `F_mix`（自由空间为 `F_free`）。
   - 参与反应相的湿基 `y_CO`、`y_H2O`、`y_H2`、`y_CO2`、`K_eq(T)`（复用 `r8_equilibrium_constant`）、`y_eq,CO`、驱动力 `(y_CO − y_eq,CO)`，以及**逐相反应商 `Q_WGS = (y_CO₂·y_H₂)/(y_CO·y_H₂O)` 与 `Q/K`**（床区须把 `suspension`、`bubble` 与 `mix` **三列分开**，严禁用 `mix` 代替 `suspension` 判断局部 R8 驱动力；分母 `≤ 0` 记 `null`）。
   - 带符号 R8 进度速率 $\dot\xi_{R8}$（`mol/s`，正为 `CO + H₂O → H₂ + CO₂`），并独立调用 `r8_water_gas_shift_rate` 逐格复算核对重建差。
   - **区段汇总**：床区正向段（$\dot\xi_{R8} > 0$，如 `bed 7–4`）、床区逆向段（$\dot\xi_{R8} < 0$，如 `bed 3–0`）、床区净合计、`bed 7` 占床区净值与正向段的比例；自由空间 `free 7`、`free 6`、`free 5→0`、自由空间净合计，以及 `free 7 + free 6` 占自由空间净值的比例；全炉净合计。
2. **双口径 R8 反应热（`W`，明确标清吸放热符号：负为放热、正为吸热）**：逐格与分区同时报告——(a) **当地温度反应焓** $\dot\xi_{R8}\cdot\Delta H_R(T)$（按 `hamel.properties.enthalpy_j_mol` 在本格温度计算）；(b) **`298.15 K` 基准反应焓** $\dot\xi_{R8}\cdot\Delta H_R(298.15\text{ K})$（与 T33／T41 口径对齐）。注明两列均属解释性热效应，**不重复加进式 (2.7) 闭合**。
3. **无量纲松弛数 `Da_R8`（用于评估床区级联缓冲与后续倍率尺度）**：对每个 `m_ash > 0`、`F_phase > 0` 且 `y_H2O, y_H2, y_CO2 > 0` 的参与相，在恒温恒压与等摩尔计量（$\mathrm{CO:-1,\,H_2O:-1,\,H_2:+1,\,CO_2:+1}$）下计算线性化一阶松弛数（气泡相记 `0.0`，非法分母记 `null`）：

   $$\mathrm{Da}_{R8} = -\frac{\partial \dot\xi_{R8}}{\partial \eta} = \frac{k_{R8}(T, p)\left[1 + e\left(\frac{1}{y_{\mathrm{H_2O}}} + \frac{1}{y_{\mathrm{H_2}}} + \frac{1}{y_{\mathrm{CO_2}}}\right)\right]m_{\mathrm{ash}}}{F_{\mathrm{phase}}}, \qquad e = \frac{y_{\mathrm{H_2}}y_{\mathrm{CO_2}}}{K_{eq}(T)\,y_{\mathrm{H_2O}}}$$

   **三条必须先说清的读法（2026-12-14 审查确认）**：

   - **求导变量是流量型进度 $\eta$（`mol/s`）**，不是物质的量 $\xi$（`mol`）。定义为 $F_i(\eta) = F_i + \nu_i\eta$、$\nu=(-1,-1,+1,+1)$（CO、H₂O 减，H₂、CO₂ 加），总流量 $F$ 不变。由于 $\dot\xi_{R8}$ 与 $\eta$ 同为 `mol/s`，**$-\partial\dot\xi_{R8}/\partial\eta$ 自身已无量纲**，就是 $\mathrm{Da}_{R8}$，不要再乘除任何速率尺度。若改用 $\xi$（mol），导数带 `1/s`，两种写法不得混称。
   - **式 (5.45) 的压力幂因子 $p^{0.5-p/250}$ 只依赖 $p$**：恒温恒压下前因子固定，**组成依赖来自驱动力 $y_{\mathrm{CO}} - y_{eq,\mathrm{CO}}$**。注意 $e = y_{\mathrm{H_2}}y_{\mathrm{CO_2}}/(K_{eq}y_{\mathrm{H_2O}})$ 本身**不含**倒数项；方括号里的 $1/y_{\mathrm{H_2O}}$、$1/y_{\mathrm{H_2}}$、$1/y_{\mathrm{CO_2}}$ 是**对 $e$ 沿计量方向求导后**才出现的。因此上式是式 (5.45) 的**局部精确一阶导数**，不是把某一幂次近似成一级。审查方用 A／C 两份快照的 32 个活跃点、对**不含任何额外归一化**的实际速率函数沿该方向做中心差分核对，最大相对差 `1.1796×10⁻¹⁰`。
   - $k_{R8}(T,p)$ 直接由式 (5.45) 的 $T$／$p$ 前因子计算；$\dot\xi_{R8}/\left[m_{\mathrm{ash}}\left(y_{\mathrm{CO}}-y_{eq,\mathrm{CO}}\right)\right]$ 只是**非零驱动力处的等价写法**，恰达平衡时为 $0/0$，须按连续极限处理，**不得**把近平衡敏感性记成缺失（`null`）。

   其中 $k_{R8}(T, p)$ 为式 (5.45) 的比速率系数 $\dot\xi_{R8} / [m_{\mathrm{ash}}(y_{\mathrm{CO}} - y_{eq,\mathrm{CO}})]$（`mol/(s·kg_Asche)`）。报告逐格 `Da_R8`、`1 / (1 + Da_R8)` 及 `k_R8·m_ash / F_phase`，并简要给出在冻结 `Da_R8` 尺度下将单格／床区 `a_R8 × m_ash` 缩放到 `0.5×`、`0.2×`、`0.1×`、`0.05×`、`0.02×`、`0.01×` 时对应 `Da_R8` 跨过 `~1` 的量级区间（**明确标注为局部线性化尺度，不是耦合结果**）。
4. **单行式 (5.49) 冻结参照**：在同一 A、C 冻结状态上，按 Chen et al. (1987) 式 (5.49)（SI `Pa`、`R_g` 取 `gas_constant_j_mol_k()`、`K_eq` 取式 5.43、去前导负号使正向为正）计算 `bed 7`、床区净合计与自由空间净合计（`mol/s`）及相对式 (5.45) 的比值，留档于 `ledger.json` 与紧凑小表（**不重开 ADR 0013 选式冻结**）。

### B. 冻结态计量平移、`Q_WGS` 对照与自由空间翻号诊断（A 与 C 并列）

1. **全炉出口冻结计量平移**（固定 `F_tot` 与非 WGS 反应不变，仅按 `1:1:1:1` 计量扣减净进度；**明确标注为静态计量边界，不是耦合预测**）：分别对 **A（`T42b` 实际热启动基准）** 与 **C（S14）** 列出三种状态——(i) 现行收敛态；(ii) 扣除床区净 R8（`bed 7..0`）；(iii) 扣除全炉净 R8（`bed + free`）——的湿基 `CO`、`H₂O`、`H₂`、`CO₂` 与 `Q_WGS`，并与 `Bild 7.10` 工况 1 模拟值／容差（含 `est_error` 分列）对照。
2. **自由空间下段 `free 7 / free 6 / free 5` 驱动力翻号检核**：在 A、C 冻结态下，将净 `bed R8` 沿计量加回自由空间各格气相摩尔流（保持当地 `T`、`P` 与 `K_eq(T)` 不变），并列扣除前 `Q₀ / K` 与扣除后 `Q₁ / K`。若由 `Q₀ / K > 1` 翻为 `Q₁ / K < 1`，在报告中明确写出其对 `T42b` “仅床区 vs. 全炉统一缩放”设计的影响（即在冻结场下保留自由空间 `1×` 并不必然维持原有的逆向产水与吸热）。
3. **跨基准 `Q_WGS` 对照表**：单表并列 `T31`（A `bed 7`／`bed 0` 混合与悬浮／`free 0`）、`T40`（C 同三处）、`Bild 7.8` 非遮挡可读点（严禁引用 T41 标为 `low_confidence` 的贴网／交叠点作为可靠锚点；若并列须显式注明标记）、`Bild 7.10` 工况 1 模拟值（`0.122`）、CHO 守恒投影（注明为“指定边界条件下的守恒投影”）、`Bild 7.10` 实验值，以及 `KURKELA_1992` 表 5 实验值（直接读取 [Bild 7.10 数字化数据](../../data/digitized/fig_7_10.json) `kurkela_experimental.cases["1"]`）。

### C. 原文与催化灰口径核查（写入 `refs/hamel/answers/T42-r8-wgs-rate-and-ash-catalysis-audit.md`）

1. 对照下节指定的 **Hamel 渲染页** 与 **`KURKELA_1992` 原文页**，逐项回答并标注「原文写明／原文未说明／已由某 ADR 裁定」：
   - **Q1（选式与 `a_R8`）**：核实 PDF 49 右／S. 79 对 Wen & Chaung (1979) 的引用范围、PDF 56 右／S. 93 末段式 (5.45) 单位 `mol CO/(s·kg_Asche)`、PDF 57 左／S. 94 式 (5.48) `a_R8 = 0.02` 的气流床来源；检查 Hamel §7.1.3（S. 132–137）是否另有提及 R8、水煤气变换、`a_R8` 或对 VTT 工况的调整。同时**显式登记勘误注记**：T37 答卷 §5／§7 与 T39 答卷把 ADR 0010 第 3 条仍记为“暂定”，漏引了已批准的 ADR 0013 第 3 项（**本卡只在新答卷里登记勘误注记、精确链接旧节与取代条款**：写明「T37 答卷 §5／§7 与 T39 答卷记为暂定，已被 ADR 0013 第 3 项取代」，**不另建 ERRATA／handoff 文件，也不改写已冻结的历史答卷**）。
   - **Q2（催化灰质量与床灰／飞灰区分）**：核实 Hamel §5.2 开头（S. 90）、S. 94（含式 5.48 原句 „Kohlenasche bzw. des Kokses“ 及 Chen et al. 1987 煤灰床对比砂床的陈述）、§5.2.5（S. 95，R9 悬浮相灰质量）及 §7.1.3（S. 132–137），以及 `KURKELA_1992` p. 3、6、7、16（褐煤灰分、无惰性砂床、床料取样与底灰／飞灰说明），给出明确判断：**原文与已批准文献是否存在“床灰比活性不同于飞灰”或“仅有部分 `m_inert` 参与 R8 催化”的直接依据**；若无，如实标为「原文未说明」，**不得**把「未找到差异」写成「已证实相同」。本次核查只允许打开获批的 `docs/kurkela1992.pdf`；`kurkela1992_part2.pdf` 为未批准的氮化合物报告，不得引用（见上表）。若确有必要使用 Part II，须先由目标所有者另行授权并登记范围，本卡的技术审查不构成来源批准。
   - **Q3（`Bild 5.11` 与 `Bild 7.10` 的内在张力）**：核实 Hamel S. 92 正文对莱茵褐煤实验 $K_{\exp}$ 的原句与 S. 93 `Bild 5.11` 中 Kurkela & Ståhlberg (1992) 莱茵褐煤符号（`▲`）相对 $K_{eq}$ 曲线的位置（仅作定性核查，**不新做像素数字化**），与 `Bild 7.10` 工况 1 模拟出口 `Q_WGS`（显著低于 $K_{eq}$ 与 `▲`）及实验值并列登记；检查 S. 134–137 是否解释了这一偏离，未解释则如实记「原文未说明」。

### D. 附表：`bed 7` 逐相氧分配与 T41 §7 候选一实现合同收口

复用同一对 `evaluate_residual(x, frozen, ledger=True)` 返回值（**不增加调用次数**）：

1. 输出 A、C 的 `bed 7` 逐相（`suspension` vs. `bubble`）氧收支表（`mol/s`）：一次风分相进氧、各耗氧反应（`R1`、`R5`、`R6`、`R7`、`R10`，其中 `R10` 合并或分列苯／萘注明）、相间交换 `exchange[7]`（标明正方向 `susp → bub`）、出流残余氧摩尔流与湿基分数，以及单格氧重建差（并入数值闭合门）。
2. 输出 `bed 6` 进／出氧残余量（单行确认 `bed 7` 是否已实质耗尽一次风氧）。
3. 以 3 行紧凑核对表收口 T41 §7 候选一开放项（静态代码检查，附文件与行号）。**该表只能收口「输入对象／几何口径／原文格号边界」三件事**，不能收口式 (5.25) 温度对象的原文空白，也不能证明 `bed 7` 耗尽氧的网格或传质因果贡献（这两项仍按原文未说明登记）：(a) 式 (5.25) `r2_steam_gasification_rate` 的温度实参（[残差装配](../../hamel/solver/residual.py) 第 431 行传入格子气温 `temperature` 而非 `particle_k`，并引 T37 缺氧态结果）；(b) `A_C` 几何口径（ADR 0044 外表面；完整的 `X_C`／床区 R2 通道留归后续 `T43`，本卡不展开）；(c) `bed 7` 耗氧位置与 Hamel S. 134 叙述（仅登记事实，不硬映射 `ξ ↔ z`、不作排除门）。

## 范围外（明确禁止）

- 修改 `hamel/`、`tools/`、`data/`（含 `fig_7_8.json`、`fig_7_10.json` 与 `vtt_pressurized.json`）、`docs/adr/`，或回改已交付的历史答卷／报告文件。
- 启动 Newton 迭代、外层循环、参数扫描、热启动续跑或任何耦合求解。
- 在本卡中起草或提交 `T42b` 的 ADR 或代码改动，或**依据 `Bild 7.10` 出口目标值反推 `a_R8` 倍率**（违反 ADR 0013 总则第 4 条）。
- 将冻结态计量平移、`Q₁/K` 翻号或 `Da_R8` 写成耦合出口预测或偏差因果占比。
- 重新打开 ADR 0013 对式 (5.45) 的冻结、重做 T33／T41 全床水账或自由空间焓账、新做 `Bild 5.11` 或 `Bild 7.8` 像素数字化。
- 在本卡中引入外部未批准文献（如未经目标所有者另行批准直接打开 Wen & Chaung 1979 或 Chen et al. 1987 原文）。
- 处理 `C11`（`ADR 0044 × ADR 0055` 粗灰 `k7`）、`S15`（Serio 第二对参数）或 `fixed_wall_kw` 热边界诊断（Serio `> 900 °C` 治理 ADR 若需并行，另开独立 PR，不混入本卡）。

## 原文答卷

本卡同时包含**既有已审条目的复用**与 **C 项的新增页面核查**（S. 79、S. 90、S. 92–95、S. 132–137、S. 155 与 `KURKELA_1992`）。`refs/hamel/answers/T42-r8-wgs-rate-and-ash-catalysis-audit.md` 须把**沿用的已审条目**与**本次在渲染页／PDF 图像上新核的条目**明确分栏标注（不得凭文本层推断），并按 CHARTER §4.4 **经总司令明文批准后再编写 `replay.py`**：

| 本卡条目 | 原文页码／文件 | 状态与既有来源 |
|---|---|---|
| §5.1.1.2 简化模型选用 Wen & Chaung (1979) | `refs/hamel/pages/049.png`（PDF 49 右／S. 79） | **本次复核**（此前 ADR 0013 证据状态已核；T37／T39 漏引） |
| §5.2 开头固体催化 R8／R9 陈述 | `refs/hamel/pages/055.png`（PDF 55 左／S. 90） | 复用 [ADR 0010](../adr/0010-kinetics-source-gaps.md) 第 3 条；**本次补摘催化原句** |
| 式 (5.42)–(5.44)、S. 92 褐煤 $K_{\exp}$ 正文、`Bild 5.11` 与式 (5.45) 单位句 | `refs/hamel/pages/056.png`（PDF 56 左–右／S. 92–93） | 复用 [T37 答卷 §5](../../refs/hamel/answers/T37-r2-and-freeboard-upper.md)；**本次新核 S. 92 原句与 `Bild 5.11` `▲` 定性位置** |
| 式 (5.45)–(5.49)、`a_R8 = 0.02` 与 Chen 煤灰／砂床对比、式 (5.51) R9 | `refs/hamel/pages/057.png`（PDF 57 左–右／S. 94–95） | 复用 [T37 答卷 §5](../../refs/hamel/answers/T37-r2-and-freeboard-upper.md)；**本次补核 „Kohlenasche bzw. des Kokses“ 与 Chen 对比段** |
| §7.1.3、`Bild 7.7`、`Bild 7.8`、`Bild 7.10` 正文（检索是否提 R8／`a_R8`／灰活性） | `refs/hamel/pages/076.png`、`077.png`、`078.png`（PDF 76–78／S. 132–137） | 复用 [T33 答卷 §§11–12](../../refs/hamel/answers/T33-bed-to-secondary-audit.md)；**本次专查 R8／催化灰与耗氧句** |
| S. 155 平衡常数量级句（若引用） | `refs/hamel/pages/087.png`（PDF 87／S. 155） | 复用 [ADR 0010](../adr/0010-kinetics-source-gaps.md) 第 1 条（不新扩） |
| `KURKELA_1992` 褐煤灰分、无砂床、底灰／飞灰说明 | **仅** `docs/kurkela1992.pdf`（SHA-256 前缀 `6f7a4c0d93ab`；Hamel 引用的那一份）。页码一律按印刷页 p. 3、6、7、16 记，并在答卷附 PDF 页序以便复核 | 复用 [ADR 0014](../adr/0014-vtt1-input-rulings.md) 证据状态；**本次专查床灰／飞灰催化差异说明**。**`docs/kurkela1992_part2.pdf` 不得使用**：那是 Part II 氮化合物报告（SHA-256 前缀 `a17bcc95582a`），Hamel 未引用、**目前未获批准**（CHARTER §4.3），本卡的四页核查与它无关 |
| 式 (5.25) R2 与 `A_C` 开放项（附表 D） | 已审来源 | 复用 [T37 答卷 §1](../../refs/hamel/answers/T37-r2-and-freeboard-upper.md)、[T41 报告 §7](../../reports/t41-freeboard-enthalpy-and-profile-audit/report.md) 与 ADR 0044 |

若执行中发现需查阅未批准外部文献（如 Wen & Chaung 1979、Chen et al. 1987）或发现上表之外的方程／单位冲突，**立即停下回报**，不得自行推断或外部补页。

## 交付物

- `refs/hamel/answers/T42-r8-wgs-rate-and-ash-catalysis-audit.md`（原文核查与覆盖率卷；须先审后写脚本）
- `reports/t42-r8-wgs-rate-and-ash-catalysis-audit/replay.py`（`≤ 360 行`，只读可复现脚本，声明「保留（可复现）」）
- `reports/t42-r8-wgs-rate-and-ash-catalysis-audit/ledger.json`（全精度账本，含身份与 6 份哈希、全部门槛与分块残差、A/C 16 格逐相 R8 账与双口径反应热及 `Da_R8`、式 (5.49) 冻结参照、冻结计量平移与 `free 7–5` 翻号检核、跨基准 `Q_WGS` 对照、`bed 7` 逐相氧分配与 `bed 6` 氧残余）
- `reports/t42-r8-wgs-rate-and-ash-catalysis-audit/report.md`（精简报告：结论、输入哈希与门槛、A 项、B 项、C 项原文结论摘要、D 项附表、限制与偏离登记、退出码说明、**唯一首选后续动作与 `T42b` 出口裁定建议**）
- 正式交付 PR 同步原地更新 [STATUS](../STATUS.md) 中受影响的条目（CHARTER §8）

## 验收证据与门槛

1. **快照 SHA-256 硬核验**：`replay.py` 在加载任何快照前，先用 `exists()` 检查全部 6 个文件并重算 SHA-256，与 `reports/t33-bed-to-secondary-audit/ledger.json`（`identity.files`）及 `reports/t40-s14-hover-cold-start/ledger.json`（`identity.snapshots.HOT.files`）交叉核实；**任一缺失或失配不得抛未捕获异常**，须写出诊断版 `ledger.json`、打印 `BLOCKED_MISSING_SNAPSHOT` 并以退出码 **`2`** 终止，不触发求解器。

   | 快照 | 文件 | 预期 SHA-256 |
   |---|---|---|
   | A（`.scratch/t31`） | `state.npz` | `09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b` |
   | A（`.scratch/t31`） | `frozen.pkl` | `96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6` |
   | A（`.scratch/t31`） | `run.json` | `00f3546a486253aceb2bd2c6673f8316f39231c17f334b36cc650094c17e5656` |
   | C（`.scratch/t40-hotstart`） | `state.npz` | `058b6efa564999cd65cedc8addfc37de01a98e5a4e9ca36575ed3f128b8e733b` |
   | C（`.scratch/t40-hotstart`） | `frozen.pkl` | `ac7baac46a98b39e9ad4ea5f3c1822f825c2d3d4845257877f2d8ce54180dee3` |
   | C（`.scratch/t40-hotstart`） | `run.json` | `c3366afee028e5cc0261c0017fcd9efbd204f4668fdf7bf139cda08dad51be0b` |

   （`.scratch/t40-hotstart/release.pkl` 的 SHA-256 为 `731bf4bd0c8fd0a53afe1ba92ba33a3c326cc2a8088fac04b3fd8fc3cd57e792`，本卡不运行预计算，仅可选登记。）
2. **只读、运行与退出码约束**：
   - `replay.py` 在导入 `hamel` 前把仓库根插入 `sys.path`（任意 `cwd` 可跑，不依赖 editable 安装）；
   - 仅调用 `evaluate_residual(..., ledger=True)` **共 2 次**（A、C 各 1 次），设进程内硬超时 `300 s`；行数 `≤ 360`；
   - 退出码约定：全部门槛通过返回 `0`；快照缺失或哈希失配返回 `2`（`BLOCKED_MISSING_SNAPSHOT`）；任一数值门失败须**保留写出 `ledger.json`**、打印 `GATES_FAILED=<项>` 并返回 `1`（在报告退出码节记录三分支实测或只读探针验证方式，验证后不留临时改动）。
3. **数值闭合门（重建差与求解残差严格分列）**：
   - **R8 逐格速率重建差**：独立调用 `r8_water_gas_shift_rate` 重算 A、C 各 16 格（含床区悬浮／气泡 2 相 × 8 格 + 自由空间 8 格 = 48 项），减同次 `evaluate_residual` 的 `ledger` 中 `R8` 的 `q["CO2"]`，按 `max(|q_rebuilt| + |q_ledger|, 1.0)` 归一，最坏值 **`≤ 1×10⁻¹⁰`**（同时核对 `q["CO"] = q["H2O"] = −q["CO2"] = −q["H2"]` 计量对称）。
   - **T41 R8 水源锚点核对**：A、C 各自的 `bed 7`、`bed 6→0`、`free 7`、`free 6` 四段 R8 水源项（8 项）与 `reports/t41-freeboard-enthalpy-and-profile-audit/ledger.json` 相对差 **`≤ 1×10⁻⁹`**。
   - **`bed 7` 逐相氧重建差**：A、C 各 2 相（共 4 项），由一次风分相进氧、反应耗氧、相间交换与出流残余氧重建减 `gas_suspension_mol_s[7, O2]`／`gas_bubble_mol_s[7, O2]` 残差槽位，按该行各项绝对值之和（下限 `1.0`）归一，最坏值 **`≤ 1×10⁻¹⁰`**。
   - **快照求解残差分列**：复用 `hamel/solver/driver.py:_references(physical)`（`Ṅ_ref = 1.196678424288042 mol/s`、干基 `ṁ_ref = 0.0114905 kg/s`、`Q̇_ref = 273 583.3333 W`），三块无量纲无穷范数与 A、C 各自 `run.json` 一致；能量原始范数（`W`）单独成行，不与 `1×10⁻⁶` 无量纲门混列。
4. **交付命令**（并在 PR 说明中贴出退出码与 `replay.py` 实际行数；禁止通过未合并的包装脚本或修改 `OPENBLAS_NUM_THREADS` 替代 `.venv/bin/python`）：

   ```bash
   .venv/bin/python reports/t42-r8-wgs-rate-and-ash-catalysis-audit/replay.py
   .venv/bin/python -m pytest -q
   .venv/bin/python tools/check_citations.py
   .venv/bin/python tools/drift_check.py
   ```

   （若 `pytest` 仍仅因缺可选依赖 `pdfplumber` 失败 `test_cli_skip_render_does_not_rewrite_png`，或 `drift_check.py` 仅触发会话前已存在的未跟踪文件与项目级无指标变化提示，须在报告限制节逐项核实并注明，不得隐匿。）

## 末尾唯一建议与 `T42b` 出口判据

报告末尾须给出**唯一一个**首选后续动作（**排序与分流，不是因果裁决**）。必须明写：**本卡未执行任何耦合求解，冻结平移、`Q₁/K` 翻号与 `Da_R8` 不构成耦合响应预测或偏差根因证明。**

按以下顺序决策，**不预设结论**：

1. **先看门槛与实现差异**：
   - 若任一数值门失败、快照失配，或发现 `r8_water_gas_shift_rate`／`residual.py` 存在与 ADR 0010／0013／0014 不符的程序错误，唯一建议为**修复或最小补证据卡**，暂停进入 `T42b`。
   - 若 C 项发现须查阅 Wen & Chaung (1979) 或 Chen et al. (1987) 原文才能裁定关键口径，先上报目标所有者决定是否批准引入外部文献。
2. **若门槛通过且无程序错误，形成 `T42b` 三项出口接口建议**（`T42b` 须另立单因素 ADR，从**基准 A** 热启动，保持 **R9 冻结**，并在终态同时报告七项验收差额、分区温度、全炉 `Q_WGS`、`X_C` 与灰平衡余量，用以决定是否进入 **`T43`**［`X_C`／床区 R2 通道］；若灰平衡再次触发 `DOMAIN_STOP`，则优先提前 `C11`）：
   - **作用范围（本卡须对比，不提前锁死）**：
     - 若 C 项**未找到**床灰与飞灰比活性差异的来源依据（在 ADR 0014 A1 无惰性砂床前提下），答卷必须**保留「原文未说明」**，并说明为什么优先检验**全炉统一缩放 `a_R8`**：这是**引入最少新增分区假设**的诊断建议，不是文献证明各区比活性相同。同时对照 B.2 的 `free 7–6` 翻号结果，说明仅缩放床区可能引发下游正向回补、掩盖床区响应。**不得**把「未找到差异」写成「已证实相同」；若关键识别证据不足，应允许唯一建议为「先补证据」而不是强制把原文空白裁成物理默认。
     - 仅当 C 项找到区分床灰与飞灰有效催化份额的依据，或目标所有者明确批准做“分区归因数值探针”（而非机理修订）时，才将 `T42b` 设为**仅床区催化灰因子缩放**。
   - **非零倍率选择（归零留作静态／极端边界，不作为唯一首选）**：依据 A.3 的 `Da_R8` 级联松弛尺度挑选能跨过床区近平衡缓冲区的**单一或至多两档非零倍率**（如使主力床格 `Da_R8` 落到 $\mathcal{O}(0.1\text{–}1)$ 的离散档位），**严禁参考 `Bild 7.10` 出口残差拟合或挑选倍率**（ADR 0013 总则第 4 条）。
   - **若 A/B 项意外显示 R8 速率或松弛裕度不足以支撑单独耦合试验**：如实建议跳过 `T42b`，直接并列转入 `T43`（`X_C`／床区 R2 通道）或热边界受控诊断。
3. **并列说明（简表）**：若同时存在次选（`T43`、`fixed_wall_kw` 或 `S15`），用不超过 4 行注明各自能回答什么、成本与本次延后原因，并重申 Serio `> 900 °C` 治理 ADR 可独立并行登记。

## 停止条件

- 快照缺失或 SHA-256 失配：写出诊断版 `ledger.json`、打印 `BLOCKED_MISSING_SNAPSHOT` 并以退出码 `2` 终止，不启动求解器。
- 发现 `hamel/`、`data/`、`tools/`、`docs/adr/` 与已批准 ADR 冲突，或必须改动上述目录／引入未批准外部文献才能继续：立即停止并在 PR／`docs/STATUS.md` 中说明卡点与所需决策。
- `replay.py` 接近 `360` 行上限或任务到达时间上限：交付已完成且通过门槛的部分与缺口清单，不扩范围、不删校验门、不额外调用 `evaluate_residual`。
