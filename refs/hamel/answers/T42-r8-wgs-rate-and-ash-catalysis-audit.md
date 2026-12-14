# T42 原文答卷：R8 水煤气变换速率、催化灰口径与 `bed 7` 氧分配

| 项 | 内容 |
|---|---|
| 任务卡 | [`docs/tasks/T42-r8-wgs-rate-and-ash-catalysis-audit.md`](../../../docs/tasks/T42-r8-wgs-rate-and-ash-catalysis-audit.md)（PR #204） |
| 执行者 | cursor |
| 分支 | `task/T42-r8-wgs-rate-and-ash-catalysis-audit`，自 `origin/main` `6ff0f2f` 切出 |
| 日期 | 2026-12-14 |
| 审查方 | 总司令（CHARTER §4.4、§8）。本卷经明文批准前不写 `replay.py` |
| 本卷性质 | **覆盖率卷＋渲染页新核卷**。沿用已审条目与本次新核条目分栏；不含任何由快照算出的数 |

## 0. 证据路线、图像参数与限制

1. **本会话的读图条件（硬约束，必须先声明）**：本会话所用模型**无法接收图像**——读取 `refs/hamel/pages/NNN.png` 的调用返回的是「图像已省略」，不是像素。因此本卷**没有做人工目视判读**，改按 T41 的机器读页先例执行：
   - **渲染**：PyMuPDF（MuPDF 1.26.10）从 Hamel PDF（`docs/_2001_VDI-Dis._Mathematische Modellierung und experimentelle Untersuchung der Vergasung verschiedener fester Brennstoffe.pdf`）与 `docs/kurkela1992.pdf` 按指定 clip 直接渲染，zoom = 4／8／10／11／12／14／16／40（72 dpi × zoom）。裁图存于仓库内已忽略的 `.scratch/t42/`，不入库。
   - **读字**：macOS Vision `VNRecognizeTextRequest`（`recognitionLevel = .accurate`，关闭语言纠正，`de-DE`／`en-US`），输出逐行文本与**像素包围框**。
   - **读图位置**：`numpy` + `scipy.ndimage` 的连通域、形态学腐蚀与逐列墨迹扫描，用于图例符号、`▲` 与 `K_eq` 曲线墨迹的几何定位。
2. **证据等级**：第 2 节的每条都是**「本次机器读页」**，**不升级为「目视已核」**。本卷不把 T33／T37 的目视记录算作本会话的目视，也不冒充。**人工目视复核仍是未完成项**（见 §4.3）。
3. **不使用文本层推断**：`refs/hamel/pages/NNN.txt` 只用于检索定位。第 2 节的判定都能在 §3 的渲染裁图上以像素框复现；公式、常数、单位取渲染页读数。
4. **文献边界**：只打开 `docs/kurkela1992.pdf`（SHA-256 前 16 位复核为 `6f7a4c0d93ab0b5f`）。`docs/kurkela1992_part2.pdf`（前缀 `a17bcc95582a`）**未打开**；Wen & Chaung (1979)、Chen et al. (1987) 原文**未打开**。
5. **冲突核查结论**：**未发现覆盖卷之外的新方程或单位冲突**。三处最易误读的位置都落在已审裁定内：式 (5.47) 的点号（ADR 0010 第 1 条）、式 (5.45) 的 `p` 单位（第 2 条）、式 (5.45) 的每 kg 灰单位句位置（T37 答卷 §5 与 PR #194 更正）。逐条见 §2.9。

## 1. 沿用的已审条目（本次不重判）

| 条目 | 页码／文件 | 沿用来源 | 本次如何使用 |
|---|---|---|---|
| 式 (5.42) 计量与 −41,1 kJ/mol CO | PDF 56 左／S. 92 | [T37 答卷 §5](../answers/T37-r2-and-freeboard-upper.md)（PR #194） | `Q_WGS` 与带符号进度的计量定义；不重抄数值 |
| 式 (5.43) `K_eq` 与式 (5.44) `K_exp` | PDF 56 左／S. 92 | T37 答卷 §5；ADR 0010 第 1 条 | `K_eq(T)` 用 `r8_equilibrium_constant`；`K_exp` 只作 `Q_WGS` 定义 |
| 式 (5.45)、(5.46) 与每 kg 灰口径 | PDF 57 左／S. 94；单位句在 PDF 56 右／S. 93 末段 | T37 答卷 §5；冻结转录 `refs/hamel/transcription/ch5_kinetics.md` §13（T4，经 ADR 0010） | A 项的 `k_R8(T,p)` 与驱动力按式 (5.45) 前因子；不重判 |
| `p` 取 atm、`k_eq` 取 (5.43)、R8 保留逆向 | 同上 | ADR 0010 第 1、2、11 条 | 逐格 `Q/K` 的翻号方向与 `Da_R8` 的正负 |
| 式 (5.49) 印刷式（`8,82·10⁻⁷`、`90.853` 读作 90853、前导负号） | PDF 57 左／S. 94 | T37 答卷 §5；冻结转录 `ch5_kinetics.md` §13 | A.4 的式 (5.49) 冻结参照；本次只复核指数为 `−7`（§2.9） |
| 式 (5.51) R9 只在有固体的悬浮相 | PDF 57 右／S. 95 | T37 答卷 §5；ADR 0010 第 11 条 | 说明 R8 与 R9 不是同一条分相规则；本卡不改 R9 |
| `Bild 5.11` 的 `K_eq` 目视读数（1050 K≈1,20 … 1250 K≈0,65） | PDF 56 右／S. 93 | ADR 0010 第 1 条证据状态 | 只作 `K_eq` 曲线量级旁证，不作本卡判定依据 |
| §7.1.3 的装置、表格与 Bild 7.7／7.8／7.10 | PDF 76–78／S. 132–137 | [T33 答卷 §§11–12](../answers/T33-bed-to-secondary-audit.md)（PR #186） | 只查「有无 R8／`a_R8`／灰活性」与耗氧句；不重做剖面或图 |
| S. 155 平衡常数量级为 1 | PDF 87／S. 155 | ADR 0010 第 1 条（不新扩） | 只用于 `Q/K` 的量级语境 |

**没有沿用、也没有重开的**：ADR 0013 对式 (5.45) 的选式冻结；T33／T41 的全床水账与自由空间焓账；`Bild 5.11`、`Bild 7.8` 的像素数字化。

## 2. 本次在渲染页上新核的条目（Q1–Q6）

### 2.1 Wen & Chaung (1979) 的引用范围（S. 79）

❓ **Q1 出处**：PDF 49 右半页／S. 79，§5.1.1.2 „Beschreibung des reduzierten Simulationsmodells“，段末。裁图 `.scratch/t42/s79_paragraph.png`（clip `(455,140,800,214)` pt，zoom = 8，2760×592 px）；整句裁图 `.scratch/t42/s79_wen3.png`（clip `(455,176,800,202)` pt，zoom = 10，3450×260 px）。

❓ **Q2 变量与单位**：本句不含符号、数值或单位。它只给出「均相水煤气反应」与文献名 (Wen und Chaung 1979)。原文**没有**写速率式编号、指前因子、`a_R8` 或适用范围。

❓ **Q3 德文原句**：„Als Gasphasenreaktion wird die homogene Wassergasreaktion (Wen und Chaung 1979) eingebunden, um die im Vergaser vorliegenden Gaskonzentrationen nachzubilden.“（像素框 `[90,73]–[3350,195]`）

❓ **Q4 上游依赖**：该句所在小节是**简化参数模型**：燃烧用 Field et al. (1967)、气化用 Sowa (1991)（同段前两句），与本项目主模型的 Hobbs 动力学**不是同一套**。因此本句证明「Hamel 的程序里用过 Wen & Chaung 的式子」，**不证明**主模型采用式 (5.45)。

❓ **Q5 原文空白**：
- **原文写明**：简化模型把均相 WGS（Wen und Chaung 1979）作为气相反应纳入。
- **原文未说明**：主模型是否同式、用 (5.45) 还是 (5.49)、`a_R8` 取多少。S. 79 不支持任何 `a_R8` 数值。
- 进一步的范围证据：§5.2.4（PDF 56 左／S. 92）把 Wen und Chaung (1979) 列在「采用动力学」的文献清单里（„Andere Autoren unterstellen eine unvollständige Gleichgewichtseinstellung und benutzen zur Berechnung kinetische Ansätze (Wen und Chaung 1979, Govind und Shah 1984, Neogi et al. 1986, Weimer und Clough 1981).“，裁图 `.scratch/t42/s92_citation_list2.png`，clip `(35,50,368,118)` pt，zoom = 10，3330×680 px）。这仍是**清单**，不是「本模型采用 (5.45)」的采用句。
- 已由 **ADR 0013 第 3 项**裁定：形式冻结为 (5.45)，`a_R8 = 0,02` 是外推的解释性选择。

❓ **Q6 与归档旧代码的差异**：未查看归档代码；本卷不据实现反推原文。

### 2.2 式 (5.45) 的每 kg 灰单位句（S. 93 末段）

❓ **Q1 出处**：PDF 56 右半页／S. 93，末段（式 (5.45) 印在 S. 94）。裁图 `.scratch/t42/s93_unit2.png`（clip `(455,484,795,516)` pt，zoom = 14，4760×448 px）。

❓ **Q2 变量与单位**：原句写 **`mol CO/(s kgAsche)`**（按每 kg 灰的 CO 摩尔速率）。这是式 (5.45) 的引介单位；`kg Asche` 是**灰**，不是 Corella 的催化剂质量，也不是气体体积。

❓ **Q3 德文原句**：„Wen und Chaung (1979) geben für die homogene Wassergasreaktion die folgende Reaktionsrate in mol CO/(s kgAsche) an:“（第一行像素框 `[104,55]–[4642,221]`，第二行 `[118,234]–[4421,386]`）

❓ **Q4 上游依赖**：单位句后紧接 S. 94 的式 (5.45)–(5.48)。式 (5.45) 的 `y_i` 取该格气相摩尔分数，`T` 取格子温度，`p` 的单位由 ADR 0010 第 2 条取 atm。

❓ **Q5 原文空白**：
- **原文写明**：单位是每 kg 灰；速率式是「folgende Reaktionsrate」。
- **原文未说明**：乘哪一份灰（床灰、飞灰、本格灰存量、全炉灰）、灰是否分床／飞灰两种活性。单位句本身不含乘子。
- 位置更正沿革：T37 答卷 §5 与 PR #194 两轮审查已把单位句从 S. 92 更正到 **S. 93 末段**；本卷复核一致。

❓ **Q6 与归档旧代码的差异**：未查看归档。现行实现的灰乘子（床区 `m_inert[cell]`、气泡相 `0.0`、自由空间双态灰之和）是解释性选择，本卷不据它反推原文。

### 2.3 式 (5.48) `a_R8 = 0,02` 与气流床来源（S. 94）

❓ **Q1 出处**：PDF 57 左半页／S. 94，式 (5.48) 及其前一句。裁图 `.scratch/t42/s94_ar8b.png`（clip `(35,158,370,212)` pt，zoom = 12，4020×648 px）。

❓ **Q2 变量与单位**：`a_R8` 无量纲（原文未印单位）；`0,02` 是纯数。式 (5.45) 中它与 `2,77·10⁸`、两个指数项和 `p^(0,5−p/250)` 相乘，整体给出 `mol CO/(s·kg Asche)`。

❓ **Q3 德文原句**：„Als Faktor, der die katalytische Aktivität der **Kohlenasche bzw. des Kokses** beinhaltet, verwenden Wen und Chaung für die eigene Simulation eines **Flugstrom-Kohlevergasers** `a_R8 = 0,02`.“（像素框 `[56,105]–[3947,231]`、`[56,257]–[3548,372]`、`[284,429]–[838,584]`；式号 `[3691,432]–[3939,537]`）

❓ **Q4 上游依赖**：`a_R8` 只进式 (5.45)；式 (5.49) 不含 `a_R8`。`a_R8` 的物理含义是「煤灰或焦炭的催化活性」的总括因子，不是灰质量本身。

❓ **Q5 原文空白**：
- **原文写明**：`0,02` 是 Wen & Chaung 为**他们自己的气流床**模拟取的值；因子名目是「煤灰或焦炭的催化活性」。
- **原文未说明**：Hamel 的主模型是否采用它、取多少；也没有把它指给流化床。把它外推到流化床是 **ADR 0013 第 3 项**的解释性选择（目标所有者 2026-10-17 决定方案 a），本卷不改。
- `Kohlenasche bzw. des Kokses` 是并列的两种固体，**没有**区分床灰与飞灰，也没有「只有部分灰参与」的份额。

❓ **Q6 与归档旧代码的差异**：未查看归档。现行 `_A_R8 = 0.02` 标注为「解释性选择（外推）：ADR 0013」，与本句的原文归属一致。

### 2.4 §7.1.3（S. 132–137）有无 R8／`a_R8`／灰活性调整

❓ **Q1 出处**：PDF 76–78／S. 132–137，§7.1.3 „Simulation des Druckwirbelschichtvergasers des VTT Finnland“。渲染 `.scratch/t42/z4_p076_L.png` … `z4_p078_R.png`（zoom = 4，六张半页）；耗氧句裁图 `.scratch/t42/s134_o2.png`（PDF 77 左，clip `(48,500,382,533)` pt，zoom = 12）；WGS 平衡句裁图 `.scratch/t42/s135_wgs.png`（PDF 77 右，clip `(460,145,792,175)` pt，zoom = 12）。

❓ **Q2 变量与单位**：本节只有装置参数、表 7.2 的运行数据与 Bild 7.7／7.8／7.10 的坐标。没有 R8 速率、`a_R8`、灰活性或催化灰质量的数值。

❓ **Q3 德文原句**：
- S. 134：„Der Sauerstoff ist bereits in der zweiten Zelle verzehrt, die Vergasungsreaktionen, deutlich erkennbar am Anstieg von CO und H₂, bestimmen die Gaszusammensetzung.“（像素框 `[63,39]–[3957,206]`、`[64,198]–[3956,332]`）
- S. 135（泥炭工况 6）：„Durch die verstärkte Zufuhr von Wasserdampf im Fall Nr. 6 wird die Gleichgewichtslage der homogenen Wassergasreaktion … dahingehend beeinflusst, dass die CO-Konzentration bei gleichzeitiger Zunahme von CO₂ abnimmt.“（像素框 `[66,33]–[3967,180]`、`[98,188]–[3978,315]`）

❓ **Q4 上游依赖**：S. 134 的耗氧句属于工况 1（褐煤）的 Bild 7.8 讨论；S. 135 的平衡句属于工况 6（泥炭），不是工况 1。两者都不是 R8 速率的说明。

❓ **Q5 原文空白**：
- **原文写明**：氧在第二格已耗尽（工况 1）；泥炭工况 6 加大蒸汽使 WGS 平衡移动。
- **原文未说明**：§7.1.3 **没有**任何 R8 速率式、`a_R8`、床灰／飞灰活性或针对 VTT 工况 1 的 WGS 参数调整。表 7.2 的 `Asche (wf) 4,3 Gew.-%` 是**燃料灰分**，不是催化灰质量。
- 因此不能从 §7.1.3 推出「Hamel 对 VTT 调过 R8」；本卡只登记事实，不作 `ξ ↔ z` 硬映射。

❓ **Q6 与归档旧代码的差异**：未查看归档。

### 2.5 催化灰：Hamel 的四处（S. 90、94、95、132–137）

❓ **Q1 出处**：
- S. 90（PDF 55 左）§5.2 开头：`.scratch/t42/s90_phase2.png`（clip `(32,52,368,110)` pt，zoom = 11）与 `.scratch/t42/s90_kat.png`（clip `(32,140,365,183)` pt，zoom = 12）。
- S. 94（PDF 57 左）Chen 对比段：`.scratch/t42/s94_chen.png`（clip `(35,210,368,340)` pt，zoom = 10，3330×1300 px）。
- S. 95（PDF 57 右）R9 句：`.scratch/t42/s95_r9.png`（clip `(460,70,792,112)` pt，zoom = 12）。
- S. 132–137：同 §2.4。

❓ **Q2 变量与单位**：S. 90 与 S. 94 只有定性陈述（「固体催化」「快一个数量级」「快近两个数量级」），没有给出床灰／飞灰的质量份额或比活性；S. 95 的 R9 句不给灰质量口径。

❓ **Q3 德文原句**：
- S. 90：„Im Gegensatz dazu **katalysiert der Feststoff** die homogene Wassergasreaktion und die Methanreformierung innerhalb der Wirbelschicht, deren **rein homogene Reaktionsraten dagegen gering** sind.“（像素框 `[133,50]–[3963,200]`、`[133,166]–[3946,333]`）
- S. 94：„Chen et al. (1987) untersuchten die katalytische Wirksamkeit von **Kohleasche** auf die homogene Wassergasreaktion und die Methanisierung in der Wirbelschicht. Die Reaktionsrate … in einem Wirbelbett aus **Asche der Kohle „Ohio Clarion 4A“** ist etwa **eine Größenordnung schneller** als in vergleichbaren Experimenten mit einem **Wirbelbett aus Sand**. … über einem kommerziellen **Katalysator** um nahezu **zwei Größenordnungen** schneller als im Wirbelbett mit Kohleasche.“
- S. 95：„Da die Methanreformierung nur durch die katalytische Wirksamkeit des Feststoffs nennenswerte Reaktionsgeschwindigkeiten erreicht, wird die Reaktion im Simulationsprogramm nur in der **feststoffbeladenen Suspensionsphase** berücksichtigt.“（像素框 `[69,48]–[3950,128]`、`[33,179]–[3967,325]`、`[55,325]–[2478,454]`）

❓ **Q4 上游依赖**：S. 90 的「固体」是床内固体的总称；S. 94 的对象是 Chen 的**煤灰流化床**与**砂床**；S. 95 的对象是 **R9**，不是 R8。三者都不能直接给出 R8 的催化灰口径。

❓ **Q5 原文空白**：
- **原文写明**：WGS 与甲烷重整由固体催化；煤灰床比砂床快约一个数量级；商用催化剂比煤灰床快近两个数量级；R9 只计入有固体的悬浮相。
- **原文未说明**：床灰与飞灰的比活性是否有差异；是否只有部分 `m_inert` 参与 R8；R8 的催化灰是床内哪一份。**不得**把「未找到差异」写成「已证实相同」。
- ADR 0014 A1（工况 1 无惰性砂床，床料为焦炭与灰）与 A6（Corella 催化剂质量为 `bed_char + m_inert`）都不覆盖 R8 的有效灰份额。

❓ **Q6 与归档旧代码的差异**：未查看归档。现行实现床区乘 `m_inert[cell]`、气泡相 0、自由空间乘双态灰之和；这是解释性乘子，不是原文值。

### 2.6 催化灰：Kurkela & Ståhlberg (1992) p. 3、6、7、16

❓ **Q1 出处**：`docs/kurkela1992.pdf`，PDF 页 = 印刷页（1 起）。裁图与 clip 见 §3 表；关键句：
- p. 3：„Rhenish brown coal was thermally dried and sieved below 4 mm particle size at the briquetting factory of Rheinische Braunkohlewerke AG at Berrenrath.“；Table 1 的褐煤 `Ash 4,3 wt%`（dry basis）。
- p. 6：„Samples of bed material were discharged from the bottom of the bed through a 35 mm pipe.“；„The elutriated fines from the first cyclone were either collected into ash silo or recycled back to the fluidized bed.“；„The feedstock, separated fines and bottom ashes were sampled throughout the test runs.“
- p. 7：„All data are from such set points where the removal rate of bottom ash was insignificant and the carbon losses were completely composed of the elutriated particles.“；„The ash balance (out/in) was in the range of 80–105% in the peat and brown coal runs.“
- p. 16：„These results point to a possible catalysis by **calcium** of tar cracking reactions. … the finely dispersed calcium in coal seems to catalyze the gasification and tar cracking reactions.“；„The validity of this assumption can be checked by performing gasification experiments using **inert bed materials like silica sand**.“

❓ **Q2 变量与单位**：p. 3 的 `4,3 wt%` 是**燃料灰分**（dry basis）；p. 7 的 `80–105%` 是灰平衡 out/in；p. 16 的「一个／两个数量级」是焦油产率与裂解，不是 WGS 速率。

❓ **Q3 德文／英文原句**：见 Q1（原文为英文）。

❓ **Q4 上游依赖**：p. 3 的燃料分析进 Table 1；p. 6–7 的取样与灰平衡支撑「底灰排出不显著、碳损失主要来自带出细颗粒」；p. 16 的钙催化针对**焦油裂解**，砂床是**建议今后做的对照试验**。

❓ **Q5 原文空白**：这四页**没有**比较床灰与飞灰对 WGS 的催化活性，也**没有**「只有部分床料参与」的份额。判为**「原文未说明」**。

❓ **Q6 与归档旧代码的差异**：未查看归档；未把 Kurkela 的燃料灰分当作催化灰质量。

### 2.7 `Bild 5.11`：S. 92 原句与 `▲` 的定性位置

❓ **Q1 出处**：S. 92 正文（PDF 56 左，clip `(35,377,368,407)` pt，zoom = 12，`.scratch/t42/s92_kexp.png`）；`Bild 5.11`（PDF 56 右／S. 93，图区 clip `(520,95,790,315)` pt，zoom = 8，`.scratch/t42/fig511_z8.png`，2160×1760 px）；图例 clip `(455,40,560,70)` pt，zoom = 14，`.scratch/t42/fig511_legend_z14.png`。

❓ **Q2 变量与单位**：`K_exp` 与 `K_eq` 无量纲（`Bild 5.11` 的纵轴）。横轴是 `Freiraumtemperatur in K`（1050–1250 K）。本卷**不把 `▲` 换算成 `K_exp` 数值**，只做同帧位置比较。

❓ **Q3 德文原句**：„Die Luft-/Wasserdampfvergasung von **Rheinischer Braunkohle** liefert dagegen Werte für `K_exp`, die **deutlich oberhalb der Gleichgewichtslage** zu finden sind. Dieses Verhalten wird auf die unterschiedliche Pyrolyse von Braunkohlen und Torf und auf deren **katalytisch aktive Bestandteile** im Gegensatz zur Biomasse erklärt (Kurkela und Stahlberg 1992).“（像素框 `[64,46]–[3950,168]`、`[58,197]–[3950,302]`）

❓ **Q4 上游依赖**：`K_exp` 的定义是式 (5.44)；`K_eq` 是式 (5.43)。图上的曲线是 Hamel 按 (5.43) 计算的 `K_eq`，符号是各文献的实验 `K_exp`。

❓ **Q5 位置判据与原文空白**：
- **图例映射**：图例文字 „Rhein. Braunkohle  Torf  Holz“ 下三个符号的页面位置为 `▲` x≈485 pt、`■` x≈513 pt、`●` x≈537 pt（y≈57 pt）。形状判据：`▲` 原始连通域 75×72 px、填充率 0.53（实心三角形）；`■` 78×78 px、填充率 0.97（实心方）；`●` 80×78 px、填充率 0.76（实心圆）。图中 33×37 px、填充率 **0.50** 的符号与图例 `▲` 同族（实心三角），而实心方为 0.90–1.00、实心圆约 0.76、空心环为 17–21 px。
- **同帧位置比较（不做数字化；本会话机器读页的局限已由审查方目视补足）**：`fig511_z8.png` 中可分离的 `▲` bbox 约 `(1501,622)–(1534,656)` px；逐列扫描 `x = 1510` 时，该符号墨迹在 `y = 637–656` px，`K_eq` 曲线墨迹在同一 `x` 为 `y = 782–794` px（同帧另有水平网格线 `y = 578–579`、`1019–1024`、`1244–1247`、`1464–1467`、`1683–1688`，已排除）。**该符号在曲线上方**（同帧 y 更小 = 数值更大）。
- **审查方目视更正（2026-12-14，PR #205 首轮）**：审查方亲自查看原页后指出，`Bild 5.11` 上**至少有四个**与 `K_eq` 曲线分离的实心三角形，且**均在曲线上方**，图例确认其对应莱茵褐煤。本会话的连通域程序只把其中一个分离出来，**不能**据此写成「独立 `▲` 只有一个、其余与曲线重叠」。**本卷接受该目视更正**，并把定性结论改为：**图中可分辨的莱茵褐煤 `▲` 位于 `K_eq` 曲线上方，数量 ≥ 4**；仍**不做数字化**，不登记任何 `K_exp` 数值，也不扩展到「全部 `▲`」（与曲线重叠者仍不可分辨）。
- **坐标轴标定只用于建立同帧比较**：x 轴刻度标签中心（页面 pt）约 `1050 → 609.8`、`1100 → 653.4`、`1150 → 697.9`、`1200 → 741.1`、`1250 → 775.3`；y 轴刻度标签中心约 `1,4 → 113.4`、`1,2 → 141.3`、`1,0 → 167.9`、`0,8 → 195.6`、`0,6 → 222.3`、`0,4 → 250.6`、`0,2 → 278.4`、`0,0 → 306.3`。本卷**不在答卷中登记由该标定换算出的 `K_exp` 数值**。
- **原文写明**：S. 92 的文字明确说莱茵褐煤的 `K_exp` 明显高于平衡。**原文未说明**：`Bild 5.11` 与 `Bild 7.10` 模拟出口之间的差异原因。

❓ **Q6 与归档旧代码的差异**：未查看归档；本卷未新做 `Bild 5.11` 的像素数字化。

### 2.8 `Bild 7.10` 的 `Q_WGS` 与 S. 134–137 的解释缺口

❓ **Q1 出处**：[`data/digitized/fig_7_10.json`](../../../data/digitized/fig_7_10.json) `cases[0]`（`case_label_in_figure = "1"`），每个分量按 `[实验值, 模拟值]` 存储；`Bild 7.10` 在 PDF 78／S. 136–137。`K_eq` 用本项目 `r8_equilibrium_constant`（式 5.43 实现）。

❓ **Q2 变量与单位**：`y_i` 为湿基摩尔分数；`Q_WGS = (y_CO₂·y_H₂)/(y_CO·y_H₂O)` 无量纲；`K_eq` 无量纲。Δν = 0，理想气体 `K_p` 与 `K_y` 数值相同。

❓ **Q3 数值并列（不是本卷新读图）**：

| 口径 | CO | CO₂ | H₂ | H₂O | `Q_WGS` | 同温度 `K_eq` |
|---|---|---|---|---|---|---|
| Bild 7.10 工况 1 **模拟** | 0,164 | 0,091 | 0,109 | **0,122** | **0,4958** | `K_eq(1164 K) = 0,8061` |
| Bild 7.10 工况 1 **实验** | 0,159 | 0,103 | 0,131 | 0,079 | **1,0742** | `K_eq(1156 K) = 0,8254` |

（`0,122` 是模拟侧的 H₂O，不是 `Q_WGS`；模拟出口 `Q ≈ 0,496` 低于 `K_eq`，实验出口 `Q ≈ 1,074` 高于 `K_eq`。）

❓ **Q4 上游依赖**：模拟侧的四组分来自 `fig_7_10.json` 的 Sim. 值；实验侧来自同文件的 Mess. 值；`T_FRB` 取 `[1156, 1164]` K（同一 `[实验, 模拟]` 排列）。`K_eq` 只作量级语境，不是 Hamel 图上的读数。

❓ **Q5 原文空白**：
- **原文写明**：S. 92 说莱茵褐煤实验 `K_exp` 明显高于平衡；`Bild 7.10` 的模拟出口是 0,496。
- **原文未说明**：S. 134–137 **没有**解释「为什么褐煤实验的 `K_exp` 高于 `K_eq`、而模型模拟出口低于 `K_eq`」。S. 135 只对**泥炭工况 6** 说明加大蒸汽使 WGS 平衡移动；S. 134 只写氧在第二格耗尽；S. 136–137 是图与图注。判为**「原文未说明」**。

❓ **Q6 与归档旧代码的差异**：未查看归档。本卷不据 `Bild 7.10` 出口反推 `a_R8` 或任何输入（ADR 0013 总则第 4 条）。

### 2.9 冲突核查（逐项）

| 位置 | 本次渲染读数 | 与已审状态的关系 | 结论 |
|---|---|---|---|
| 式 (5.49) 的指数 | `8,82·10⁻⁷`（指数裁图 `.scratch/t42/eq549_sup_z40.png`，clip `(100,345,145,362)` pt，zoom = 40，OCR 为 `32-10-7.exp`；整式 `.scratch/t42/eq549_z14.png`，clip `(55,335,340,378)` pt，zoom = 14） | 与冻结转录 `ch5_kinetics.md` §13 的 `8,82·10⁻⁷` 一致 | 无冲突 |
| 式 (5.49) 的单位行 | 右侧 `mol / (s·kg Asche)`（像素框 `[3539,138]–[3855,424]`） | 与 T37 §5「显式单位行在 (5.49) 旁」一致 | 无冲突 |
| 式 (5.45) 的单位句 | S. 93 末段 `mol CO/(s kgAsche)` | 与 T37 §5／PR #194 更正一致 | 无冲突 |
| 式 (5.47) 的点号 | 未重判字形 | ADR 0010 第 1 条已裁定不用 (5.47) | 不新开 |
| 式 (5.45) 的 `p` 单位 | 未重判字形 | ADR 0010 第 2 条取 atm | 不新开 |
| 式 (5.25) 的温度对象 | 未在本卷重判 | T37 §1 与 T41 §7 已登记为原文未说明 | 不新开 |

### 2.10 勘误注记（只登记，不改历史答卷）

[T37 答卷 §5](../answers/T37-r2-and-freeboard-upper.md) 的 Q5 表把 R8 选式写成「ADR 0010 第 3 条：A／B 比较，比较前默认 A=(5.49)」；[T37 答卷 §7](../answers/T37-r2-and-freeboard-upper.md) 第 3 项与 [T39 答卷 §3](../answers/T39-vtt1-high-leverage-audit.md) 第 4 项写「ADR 0010 第 3 条仍暂定」。**这些表述已被 [ADR 0013 第 3 项](../../../docs/adr/0013-first-run-preregistration.md)（2026-10-17 批准）取代**：现行冻结为式 (5.45)、`p` 取 atm、`a_R8 = 0,02`（外推的解释性选择），不再做以出口为目标的 A／B 比较。上述旧答卷按当时状态保留，不回改；不另建 ERRATA。

## 3. 逐行像素框与裁图清单

所有 clip 为 PDF point（原点左上）；bbox 为该裁图 PNG 的像素坐标（原点左上）；zoom 为 72 dpi 的倍数。裁图均在 `.scratch/t42/`（本地、不入库）。

### 3.1 Hamel

| 文件 | PDF 页／印刷页／半页 | clip（pt） | zoom | PNG 尺寸 | 行像素框（px） |
|---|---|---|---|---|---|
| `s79_paragraph.png` | 49／79／右 | `(455,140,800,214)` | 8 | 2760×592 | `[74,46,2669,129]`；`[63,124,2679,246]`；`[57,212,2680,343]`；`[71,336,2681,442]`；`[76,443,1567,541]` |
| `s79_wen3.png` | 49／79／右 | `(455,176,800,202)` | 10 | 3450×260 | `[90,73,3350,195]` |
| `s92_citation_list2.png` | 56／92／左 | `(35,50,368,118)` | 10 | 3330×680 | `[42,28,3288,139]`；`[42,153,3282,261]`；`[54,295,3285,394]`；`[111,402,3288,527]`；`[48,529,3279,647]` |
| `s90_phase2.png` | 55／90／左 | `(32,52,368,110)` | 11 | 3696×638 | `[46,26,3620,182]`；`[53,178,3622,307]`；`[55,316,3606,440]`；`[46,441,3619,562]` |
| `s90_kat.png` | 55／90／左 | `(32,140,365,183)` | 12 | 3996×516 | `[133,50,3963,200]`；`[133,166,3946,333]`；`[62,350,1694,469]` |
| `s92_kexp.png` | 56／92／左 | `(35,377,368,407)` | 12 | 3996×360 | `[64,46,3950,168]`；`[58,197,3950,302]` |
| `s93_unit2.png` | 56／93／右 | `(455,484,795,516)` | 14 | 4760×448 | `[104,55,4642,221]`；`[118,234,4421,386]` |
| `s94_ar8b.png` | 57／94／左 | `(35,158,370,212)` | 12 | 4020×648 | `[56,105,3947,231]`；`[56,257,3548,372]`；`[284,429,838,584]`；式号 `[3691,432,3939,537]` |
| `s94_chen.png` | 57／94／左 | `(35,210,368,340)` | 10 | 3330×1300 | 10 行，见 OCR 记录 `ocr_crops.txt` |
| `s95_r9.png` | 57／95／右 | `(460,70,792,112)` | 12 | 3984×504 | `[69,48,3950,128]`；`[33,179,3967,325]`；`[55,325,2478,454]` |
| `s134_o2.png` | 77／134／左 | `(48,500,382,533)` | 12 | 4008×396 | `[63,39,3957,206]`；`[64,198,3956,332]` |
| `s135_wgs.png` | 77／135／右 | `(460,145,792,175)` | 12 | 3984×360 | `[66,33,3967,180]`；`[98,188,3978,315]` |
| `s155_keq2.png` | 87／155／右 | `(455,446,795,496)` | 12 | 4080×600 | `[68,83,3944,200]`；`[85,245,3947,350]`；`[68,367,3961,500]` |
| `fig511_z8.png` | 56／93／右 | `(520,95,790,315)` | 8 | 2160×1760 | 图区；`▲` bbox `(1501,622)–(1534,656)`；`x=1510` 曲线 `y=782–794` |
| `fig511_legend_z14.png` | 56／93／右 | `(455,40,560,70)` | 14 | 1470×420 | `▲` x≈485 pt、`■` x≈513 pt、`●` x≈537 pt（y≈57 pt） |
| `eq549_z14.png` | 57／94／左 | `(55,335,340,378)` | 14 | 3990×602 | 整式；单位行 `[3539,138,3855,424]` |
| `eq549_sup_z40.png` | 57／94／左 | `(100,345,145,362)` | 40 | 1800×680 | 指数 `8,82·10⁻⁷` |

### 3.2 Kurkela & Ståhlberg (1992)

PDF 页 = 印刷页（1 起）。

| 文件 | 页 | clip（pt） | zoom | PNG 尺寸 | 行像素框（px） |
|---|---|---|---|---|---|
| `k_p3_coal_head2.png` | 3 | `(60,368,470,394)` | 14 | 5740×364 | `[142,66,5164,215]`；`[96,218,5214,340]` |
| `k_p3_coal2.png` | 3 | `(60,382,470,412)` | 16 | 6560×480 | `[137,0,5931,267]`；`[137,213,5931,454]` |
| `k_p3_ash.png` | 3 | `(120,525,470,560)` | 10 | 3500×350 | 褐煤 `4,3` → `[219,142,341,228]` |
| `k_p6_beddischarge2.png` | 6 | `(60,97,470,113)` | 16 | 6560×256 | `[137,0,5904,230]` |
| `k_p6_beddischarge3.png` | 6 | `(60,108,470,126)` | 16 | 6560×288 | `[137,0,5931,262]` |
| `k_p6_elutriated2.png` | 6 | `(60,160,470,190)` | 14 | 5740×420 | `[142,24,5173,173]`；`[142,197,5164,346]` |
| `k_p6_sampling2.png` | 6 | `(60,426,470,454)` | 14 | 5740×392 | `[292,25,5181,200]`；`[142,209,5181,367]` |
| `k_p7_all_data2.png` | 7 | `(60,528,470,570)` | 14 | 5740×588 | `[142,17,5173,174]`；`[167,187,5166,401]`；`[142,364,5173,522]` |
| `k_p7_ashbal2.png` | 7 | `(60,273,470,303)` | 14 | 5740×420 | `[96,0,5190,233]`；`[96,187,5166,397]` |
| `k_p16_calcium2.png` | 16 | `(60,448,470,480)` | 14 | 5740×448 | `[125,37,5165,235]`；`[72,212,5142,424]` |
| `k_p16_calcium3.png` | 16 | `(60,470,470,494)` | 14 | 5740×336 | `[96,95,5166,312]` |
| `k_p16_sand2.png` | 16 | `(60,574,470,608)` | 14 | 5740×476 | `[133,67,5173,217]`；`[96,214,2416,405]` |

## 4. 覆盖卷判定与缺口

### 4.1 条目覆盖

| 卡上条目 | 覆盖状态 | 说明 |
|---|---|---|
| Q1 S. 79 引用范围 | **本次已核**（§2.1） | 原文写明「纳入」，未写式号／`a_R8`；§5.2.4 只是文献清单 |
| Q1 S. 93 单位句 | **本次已核**（§2.2） | `mol CO/(s kgAsche)`，S. 93 末段 |
| Q1 S. 94 `a_R8` 气流床来源 | **本次已核**（§2.3） | `Flugstrom-Kohlevergasers`，`a_R8 = 0,02` |
| Q1 S. 132–137 有无其它提及 | **本次已核**（§2.4） | 无 R8／`a_R8`／灰活性调整 |
| Q1 勘误注记 | **本卷登记**（§2.10） | 只登记，不回改 T37／T39 |
| Q2 S. 90／94／95／132–137 | **本次已核**（§2.5） | 床灰／飞灰差异**原文未说明** |
| Q2 Kurkela p. 3／6／7／16 | **本次已核**（§2.6） | 燃料灰分、底灰／飞灰去向、钙催化焦油；**无** WGS 床灰／飞灰对比 |
| Q3 S. 92 原句与 `Bild 5.11` `▲` 位置 | **本次已核**（§2.7） | 定性：`▲` 在 `K_eq` 曲线上方；不做数字化 |
| Q3 `Bild 7.10` 并列 | **本次已核**（§2.8） | 模拟 0,4958；实验 1,0742 |
| Q3 S. 134–137 解释 | **本次已核**（§2.8） | **原文未说明** |
| S. 155 | **沿用**（§1） | ADR 0010 第 1 条，不新扩 |

### 4.2 未触发的停止条件

未发现覆盖卷未覆盖的方程或单位冲突；不需要打开未批准文献；不需要改 `hamel/`、`data/`、`tools/`、`docs/adr/`。

### 4.3 目视项：已由审查方完成（2026-12-14，PR #205 首轮）

本会话模型**无法接收图像**，第 2 节是 PyMuPDF 渲染 + macOS Vision OCR + 连通域几何的**机器读页**。审查方在 PR #205 首轮自行查看了本地 Hamel 原页、裁图与获准的 `docs/kurkela1992.pdf`，并明确复核了：Wen & Chaung 引用范围、灰质量单位、气流床 `a_R8 = 0,02`、Chen 煤灰／砂床比较、R9 悬浮相限制，以及 Kurkela 灰分、取样与衡算说明；结论是**现有页面没有给出床灰与飞灰的 R8 比活性定量区分，也不能反推两者比活性相同**。未打开未获准的 Part II。

- **目视状态**：**已完成**，由审查方执行；记录归审查方，不记为执行会话目视。
- **一处更正**：§2.7 的 `▲` 数量已按审查方目视改为「可分辨的莱茵褐煤 `▲` 位于 `K_eq` 曲线上方，数量 ≥ 4」；本会话程序只分离出一个，原写法「独立 `▲` 只有一个」作废。
- **仍未做的**：不做 `Bild 5.11` 的像素数字化，不登记任何 `K_exp` 数值，不扩展到与曲线重叠的符号。

## 5. 本卷没有取的数

- 没有由 `.scratch/t31`、`.scratch/t40-hotstart` 任何快照算出的数；没有 `evaluate_residual` 调用。
- 没有 `K_exp` 的像素数字化值；没有 `Bild 7.8` 的读数；没有 `Bild 5.11` 上任何数据点的数值。
- 没有改 `hamel/`、`tools/`、`data/`、`docs/adr/`，没有回改 T37／T39 历史答卷，没有新建 ERRATA。

## 6. 流程登记

- 本卷单独成提交；**在总司令明文批准前不写** `reports/t42-r8-wgs-rate-and-ash-catalysis-audit/replay.py`，不做数值复算（CHARTER §4.4）。
- 批准后按任务卡 A–D 项执行；`replay.py` 硬上限 360 行、`evaluate_residual` 共 2 次、进程内硬超时 300 s。
- 本卷不处理 `C11`、`S15`、`fixed_wall_kw`；不重开 ADR 0013 的式 (5.45) 冻结。
