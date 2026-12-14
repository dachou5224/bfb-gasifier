# T42 原文答卷：R8 水煤气变换速率、催化灰口径与 `bed 7` 氧分配

| 项 | 内容 |
|---|---|
| 任务卡 | [`docs/tasks/T42-r8-wgs-rate-and-ash-catalysis-audit.md`](../../../docs/tasks/T42-r8-wgs-rate-and-ash-catalysis-audit.md)（PR #204） |
| 执行者 | cursor |
| 分支 | `task/T42-r8-wgs-rate-and-ash-catalysis-audit`，自 `origin/main` `6ff0f2f` 切出 |
| 日期 | 2026-12-14 |
| 审查方 | 总司令（CHARTER §4.4、§8）。本卷经明文批准前不写 `replay.py` |
| 本卷性质 | **覆盖率卷＋渲染页新核卷**。沿用已审条目与本会话新核条目分栏登记；不含任何由快照算出的数 |

## 0. 证据路线、图像参数与限制

1. **本会话的读图条件（必须先声明）**：本会话所用模型无法把页面图像送入上下文——对 `refs/hamel/pages/NNN.png` 的读取调用返回的是「图像被省略」，不是像素。因此本卷**没有做人工目视判读**，改按 T41 的机器读页先例执行：
   - **渲染**：PyMuPDF（MuPDF 1.26.10）从 `docs/_2001_VDI-Dis._Mathematische Modellierung und experimentelle Untersuchung der Vergasung verschiedener fester Brennstoffe.pdf` 按指定 clip 直接渲染，zoom = 4／8／10／11／12／14（72 dpi × zoom）。裁图存于仓库内已忽略的 `.scratch/t42/`，不入库。
   - **读字**：macOS Vision `VNRecognizeTextRequest`（`recognitionLevel = .accurate`，关闭语言纠正，`de-DE`／`en-US`），输出逐行文本与**像素包围框**。
   - **读图位置**：`numpy` + `scipy.ndimage` 的连通域、形态学腐蚀与逐列墨迹扫描，用于图例符号与 `K_eq` 曲线墨迹的几何定位。
2. **证据等级**：本卷第 2 节的每条都是**「本次机器读页」**，**不升级为「目视已核」**。若审查方要求人工目视复核，须由能接收图像的会话重做第 2 节；本卷不冒充目视，也不把 T33／T37 的目视记录算作本会话的目视。
3. **不使用文本层推断**：`refs/hamel/pages/NNN.txt` 只用于检索定位。第 2 节的每一条判定都能在下列渲染裁图上以像素框复现；凡公式、常数、单位，均取渲染页上的读数。
4. **文献边界**：只打开 `docs/kurkela1992.pdf`（SHA-256 前 16 位复核为 `6f7a4c0d93ab0b5f`）。`docs/kurkela1992_part2.pdf`（前缀 `a17bcc95582a`）**未打开**；Wen & Chaung (1979)、Chen et al. (1987) 原文**未打开**。
5. **冲突核查结论**：本卷**未发现覆盖卷之外的新方程或单位冲突**。三处最容易被误读的位置都落在已审裁定的范围内：式 (5.47) 的点号（ADR 0010 第 1 条）、式 (5.45) 的 `p` 单位（第 2 条）、式 (5.45) 的每 kg 灰单位句位置（T37 答卷 §5 与 PR #194 更正）。逐条见 §2.1 的「冲突核查」。

## 1. 沿用的已审条目（本次不重判）

| 条目 | 页码／文件 | 沿用来源 | 本次如何使用 |
|---|---|---|---|
| 式 (5.42) 计量与 −41,1 kJ/mol CO | PDF 56 左／S. 92 | [T37 答卷 §5](../answers/T37-r2-and-freeboard-upper.md)（PR #194） | 作为 `Q_WGS` 与带符号进度的计量定义；不重抄数值 |
| 式 (5.43) `K_eq` 与式 (5.44) `K_exp` | PDF 56 左／S. 92 | T37 答卷 §5；ADR 0010 第 1 条 | `K_eq(T)` 用本项目 `r8_equilibrium_constant`；`K_exp` 只作 `Q_WGS` 的定义 |
| 式 (5.45)、(5.46) 与每 kg 灰口径 | PDF 57 左／S. 94；单位句在 PDF 56 右／S. 93 末段 | T37 答卷 §5；冻结转录 `refs/hamel/transcription/ch5_kinetics.md` §13（T4，经 ADR 0010） | A 项的 `k_R8(T,p)` 与驱动力按式 (5.45) 的前因子；不重判 |
| `p` 取 atm、`k_eq` 取 (5.43)、R8 保留逆向 | 同上 | ADR 0010 第 1、2、11 条 | 逐格 `Q/K` 的翻号方向与 `Da_R8` 的正负 |
| 式 (5.49) 的印刷式（含 `8,82·10⁻⁷`、`90.853` 读作 90853、前导负号） | PDF 57 左／S. 94 | T37 答卷 §5；冻结转录 `ch5_kinetics.md` §13 | A.4 的式 (5.49) 冻结参照；本次只复核指数为 `−7`（见 §2.1 冲突核查） |
| 式 (5.51) R9 只在有固体的悬浮相 | PDF 57 右／S. 95 | T37 答卷 §5；ADR 0010 第 11 条 | 说明 R8 与 R9 不是同一条分相规则；本卡不改 R9 |
| `Bild 5.11` 的 `K_eq` 目视读数（1050 K≈1,20 … 1250 K≈0,65） | PDF 56 右／S. 93 | ADR 0010 第 1 条证据状态 | 只作 `K_eq` 曲线量级的旁证，不作本卡判定依据 |
| §7.1.3 的装置、表格与 Bild 7.7／7.8／7.10 | PDF 76–78／S. 132–137 | [T33 答卷 §§11–12](../answers/T33-bed-to-secondary-audit.md)（PR #186） | 只查「有无 R8／`a_R8`／灰活性」与耗氧句；不重做剖面或图 |
| S. 155 平衡常数量级为 1 | PDF 87／S. 155 | ADR 0010 第 1 条（不新扩） | 只用于 `Q/K` 的量级语境 |

**没有沿用、也没有重开的**：ADR 0013 对式 (5.45) 的选式冻结；T33／T41 的全床水账与自由空间焓账；`Bild 5.11`、`Bild 7.8` 的像素数字化。

## 2. 本次在渲染页上新核的条目

### 2.1 Q1：选式、单位与 `a_R8 = 0,02`

**(a) S. 79 的 Wen & Chaung 引用范围。**
渲染：PDF 49 右半页，clip `(455, 176, 800, 202)` pt，zoom = 10，`.scratch/t42/s79_wen3.png`。像素框 `[90,73]–[3350,195]`。
读出的原句：„wird die homogene Wassergasreaktion (Wen und Chaung 1979) eingebunden, um die im Vergaser vorliegenden Gaskonzentrationen nachzubilden.“

判定：
- **原文写明**：Hamel 的**简化模型**（§5.1.1.2，PDF 49 右／S. 79）把「均相水煤气反应（Wen und Chaung 1979）」作为气相反应**纳入**。
- **原文未说明**：本句**没有**写「Reaktionsrate」「Gl. (5.45)」「`a_R8`」，也没有写主模型（Hobbs 动力学）是否同式。它支持的是「程序中确有 Wen & Chaung 的式子」，而不是「主模型采用 (5.45)」——这一区分已由 ADR 0013 第 3 项写明，本卷不扩大。
- 该句所在小节的燃料转化动力学用 Sowa (1991)，与主模型不同；本卷只按 S. 79 的字面引用范围登记。

**(b) S. 93 末段的单位句。**
渲染：PDF 56 右半页，clip `(455, 484, 795, 516)` pt，zoom = 14，`.scratch/t42/s93_unit2.png`。像素框：第一行 `[104,55]–[4642,221]`，第二行 `[118,234]–[4421,386]`。
读出的原句：„Wen und Chaung (1979) geben für die homogene Wassergasreaktion die folgende Reaktionsrate in **mol CO/(s kgAsche)** an:“

判定：
- **原文写明**：式 (5.45) 的引介单位句在 **S. 93 末段**，单位 **mol CO/(s·kg Asche)**。
- 位置与 T37 答卷 §5／T39 答卷 §1 的更正一致：单位句**不在** S. 92，也**不是**式 (5.49) 旁那一行。
- 该句只有单位与「folgende Reaktionsrate」，没有写乘哪一份灰；乘子问题见 §2.2。

**(c) S. 94 的 `a_R8 = 0,02` 与气流床来源。**
渲染：PDF 57 左半页，clip `(35, 158, 370, 212)` pt，zoom = 12，`.scratch/t42/s94_ar8b.png`。像素框：`[56,105]–[3947,231]`、`[56,257]–[3548,372]`、`[284,429]–[838,584]`，式号 `[3691,432]–[3939,537]`。
读出的原句：„Als Faktor, der die katalytische Aktivität der **Kohlenasche bzw. des Kokses** beinhaltet, verwenden Wen und Chaung für die eigene Simulation eines **Flugstrom-Kohlevergasers** `a_R8 = 0,02`.“（式 5.48）

判定：
- **原文写明**：`a_R8` 是「煤灰或焦炭的催化活性」因子；`0,02` 是 Wen & Chaung **为他们自己的气流床**模拟取的值。
- **原文未说明**：Hamel 的主模型是否采用 `a_R8`、取多少；S. 94 没有把 `0,02` 指给流化床。把它外推到流化床是 **ADR 0013 第 3 项**的解释性选择（本卷不改）。
- 「`Kohlenasche bzw. des Kokses`」是并列的两种固体，**没有**区分床灰与飞灰，也没有给出「只有部分灰参与」的份额。

**(d) §7.1.3（S. 132–137）有无 R8／水煤气变换／`a_R8` 的其它提及。**
渲染：PDF 76–78 六个半页，zoom = 4（`.scratch/t42/z4_p076_L.png` 等），逐页 OCR；关键词按渲染页复核，并回到 text 层只作检索索引。
结果：
- **S. 134**（PDF 77 左）只有耗氧句：„Der Sauerstoff ist bereits in der zweiten Zelle verzehrt, die Vergasungsreaktionen, deutlich erkennbar am Anstieg von CO und H₂, bestimmen die Gaszusammensetzung.“（clip `(48,500,382,533)`，zoom 12，`.scratch/t42/s134_o2.png`）
- **S. 135**（PDF 77 右）只有泥炭工况 6 的平衡语：„Durch die verstärkte Zufuhr von Wasserdampf im Fall Nr. 6 wird die Gleichgewichtslage der homogenen Wassergasreaktion … dahingehend beeinflusst, dass die CO-Konzentration bei gleichzeitiger Zunahme von CO₂ abnimmt.“（clip `(460,145,792,175)`，zoom 12）
- 表 7.2 的行 `Asche (wf) 4,3 Gew.-%` 是**燃料灰分**，不是催化灰质量。
- **未出现** `R8`、式 (5.45)／(5.49)、`a_R8`、`Kohlenasche`、以及针对 VTT 工况 1 的 WGS 速率或灰活性调整。
- 判定：**原文未说明**（§7.1.3 没有对 VTT 工况的 R8 参数作任何调整或说明）。

**冲突核查（逐项）**：

| 位置 | 本次渲染读数 | 与已审状态的关系 | 结论 |
|---|---|---|---|
| 式 (5.49) 的指数 | `8,82·10⁻⁷`（zoom = 40 的指数裁图 `.scratch/t42/eq549_sup_z40.png` OCR 为 `32-10-7.exp`；整式裁图 `.scratch/t42/eq549_z14.png` 为 `Rco =-8,82.10…`） | 与冻结转录 `ch5_kinetics.md` §13 的 `8,82·10⁻⁷` 一致 | 无冲突 |
| 式 (5.49) 的单位行 | 右侧 `mol / (s·kg Asche)`（`eq549_z14.png` 像素框 `[3539,138]–[3855,424]`） | 与 T37 §5「显式单位行在 (5.49) 旁」一致 | 无冲突 |
| 式 (5.45) 的单位句 | S. 93 末段 `mol CO/(s kgAsche)` | 与 T37 §5／PR #194 更正一致 | 无冲突 |
| 式 (5.47) 的点号 | 未重判字形 | ADR 0010 第 1 条已裁定不用 (5.47) | 不新开 |
| 式 (5.45) 的 `p` 单位 | 未重判字形 | ADR 0010 第 2 条取 atm | 不新开 |

**勘误注记（本卷新登记，不改历史答卷、不另建 ERRATA）**：
[T37 答卷 §5](../answers/T37-r2-and-freeboard-upper.md) 的 Q5 表把 R8 选式写成「ADR 0010 第 3 条：A／B 比较，比较前默认 A=(5.49)」，[T37 答卷 §7](../answers/T37-r2-and-freeboard-upper.md) 第 3 项与 [T39 答卷 §3](../answers/T39-vtt1-high-leverage-audit.md) 第 4 项写「ADR 0010 第 3 条仍暂定」。**这些表述已被 [ADR 0013 第 3 项](../../../docs/adr/0013-first-run-preregistration.md)（2026-10-17 批准）取代**：现行冻结为式 (5.45)、`p` 取 atm、`a_R8 = 0,02`（外推的解释性选择），不再做以出口为目标的 A／B 比较。上述旧答卷按当时状态保留，不回改；本卡只在此登记。

### 2.2 Q2：催化灰质量与「床灰／飞灰」区分

**(a) Hamel S. 90 §5.2 开头。**
渲染：PDF 55 左半页，clip `(32, 52, 368, 110)` pt，zoom = 11，`.scratch/t42/s90_phase2.png`。
读出的原句：„Während die heterogenen Umsatzreaktionen des Kokses per Definition nur in der Suspensionsphase berücksichtigt werden, können die Gasphasenreaktionen sowohl im Gasraum der Suspensionsphase als auch in der Blase auftreten.“；„Im Gegensatz dazu **katalysiert der Feststoff** die homogene Wassergasreaktion und die Methanreformierung innerhalb der Wirbelschicht, deren **rein homogene Reaktionsraten dagegen gering** sind.“（后半句裁图 `.scratch/t42/s90_kat.png`，像素框 `[133,50]–[3963,200]`、`[133,166]–[3946,333]`）

判定：
- **原文写明**：WGS 与甲烷重整由**固体**催化，纯均相速率小；气相反应可发生在悬浮相与气泡两相。
- **原文未说明**：「固体」指床内哪一份（床灰、飞灰、焦炭、床料），也没有给出床灰／飞灰的活性差异。

**(b) Hamel S. 94 的 Chen 对比段。**
渲染：PDF 57 左半页，clip `(35, 210, 368, 340)` pt，zoom = 10，`.scratch/t42/s94_chen.png`。
读出的要点：„Chen et al. (1987) untersuchten die katalytische Wirksamkeit von **Kohleasche** auf die homogene Wassergasreaktion und die Methanisierung in der Wirbelschicht. Die Reaktionsrate … in einem Wirbelbett aus **Asche der Kohle „Ohio Clarion 4A“** ist etwa **eine Größenordnung schneller** als in vergleichbaren Experimenten mit einem **Wirbelbett aus Sand**. … über einem kommerziellen **Katalysator** um nahezu **zwei Größenordnungen** schneller als im Wirbelbett mit Kohleasche.“

判定：
- **原文写明**：煤灰床比砂床快约一个数量级；商用催化剂又比煤灰床快近两个数量级。这支持「灰有催化作用」，**不支持**「床灰与飞灰有不同活性」。
- Chen 的对比对象是**煤灰 vs 砂**，不是**床灰 vs 飞灰**。

**(c) Hamel S. 95 的 R9 句。**
渲染：PDF 57 右半页，clip `(460, 70, 792, 112)` pt，zoom = 12，`.scratch/t42/s95_r9.png`。
读出的原句：„Da die Methanreformierung nur durch die katalytische Wirksamkeit des Feststoffs nennenswerte Reaktionsgeschwindigkeiten erreicht, wird die Reaktion im Simulationsprogramm nur in der **feststoffbeladenen Suspensionsphase** berücksichtigt.“
判定：**原文写明**，但对象是 **R9（甲烷重整）**，不是 R8。原文没有为 R8 写「只在悬浮相」；不能把 R9 的分相规则外推给 R8。

**(d) Hamel S. 132–137。**
同 §2.1(d) 的渲染页：没有床灰／飞灰活性、灰质量份额或 R8 催化灰的任何说明。判定：**原文未说明**。

**(e) Kurkela & Ståhlberg (1992) p. 3、6、7、16。**
渲染：`docs/kurkela1992.pdf` PDF 页 3、6、7、16（印刷页与 PDF 页同号，1 起），zoom = 4，`.scratch/t42/kurkela_p03_z4.png`、`p06`、`p07`、`p16`。
- **p. 3**：褐煤经热干燥并筛到 < 4 mm；Table 1 的褐煤 `Ash 4,3 wt%`（dry basis）。**燃料灰分**，不是床内催化灰质量。
- **p. 6**：床料从床底经 35 mm 管排出；一级旋风捕集的细颗粒或入灰仓或返回流化床；燃料、分离细颗粒与底灰在整个试验中取样。
- **p. 7**：„All data are from such set points where the removal rate of bottom ash was insignificant and the carbon losses were completely composed of the elutriated particles.“；灰平衡（out/in）在褐煤与泥炭运行中为 80–105%。
- **p. 16**：„These results point to a possible catalysis by **calcium** of tar cracking reactions. … the finely dispersed calcium in coal seems to catalyze the gasification and tar cracking reactions.“；„The validity of this assumption can be checked by performing gasification experiments using **inert bed materials like silica sand**.“
- 判定：这四页讲的是**燃料灰分、床料取样、底灰/飞灰去向与钙对焦油裂解的催化**，**没有**比较床灰与飞灰对 WGS 的催化活性，也没有「只有部分床料参与」的份额。砂床是**建议今后做的对照试验**，不是本次做过。

**Q2 结论（必须原样保留）**：Hamel S. 90／94／95／132–137 与 Kurkela p. 3／6／7／16 **都没有**给出「床灰比活性不同于飞灰」或「仅有部分 `m_inert` 参与 R8 催化」的直接依据。记为**「原文未说明」**。**不得**把「未找到差异」写成「已证实相同」；ADR 0014 A1（VTT 工况 1 无惰性砂床、床料为焦炭与灰）与 A6（Corella 催化剂质量为 `bed_char + m_inert`）都不覆盖 R8 的有效灰份额。

### 2.3 Q3：`Bild 5.11` 与 `Bild 7.10` 的内在张力

**(a) S. 92 正文原句。**
渲染：PDF 56 左半页，clip `(35, 377, 368, 407)` pt，zoom = 12，`.scratch/t42/s92_kexp.png`。
读出的原句：„Die Luft-/Wasserdampfvergasung von **Rheinischer Braunkohle** liefert dagegen Werte für `K_exp`, die **deutlich oberhalb der Gleichgewichtslage** zu finden sind. Dieses Verhalten wird auf die unterschiedliche Pyrolyse von Braunkohlen und Torf und auf deren **katalytisch aktive Bestandteile** im Gegensatz zur Biomasse erklärt (Kurkela und Stahlberg 1992).“
判定：**原文写明**「莱茵褐煤的 `K_exp` 明显高于平衡」，并把原因归于热解差异与催化活性组分；**没有**给出床灰／飞灰的区分。

**(b) `Bild 5.11` 中 `▲` 相对 `K_eq` 曲线的定性位置（只看位置，不做数字化）。**
渲染：PDF 56 右半页图区，clip `(520, 95, 790, 315)` pt，zoom = 8，`.scratch/t42/fig511_z8.png`（2160×1760 px）。
- **图例**：clip `(455, 40, 560, 70)` pt，zoom = 14，`.scratch/t42/fig511_legend_z14.png`。图例文字 „Rhein. Braunkohle  Torf  Holz“ 下三个符号的像素位置分别为 **`▲` x≈485 pt、`■` x≈513 pt、`●` x≈537 pt**（y≈57 pt）；即 **`▲` = Rhein. Braunkohle**。
- **图中可分离的 `▲`**：在 `fig511_z8.png` 中 bbox 约 `(1501,622)–(1534,656)` px，中心约 `(1518,640)` px；同帧换算约 page `(709,7, 175,0)` pt。逐列扫描 `x = 1510` 时，该符号墨迹在 `y = 637–656` px，而 `K_eq` 曲线墨迹在同一 `x` 为 `y = 782–794` px（同帧另有水平网格线 `y = 578–579`、`1019–1024` 等，已排除）。**符号在曲线上方**（同帧像素坐标上，y 更小 = 数值更大）。
- **边界**：本渲染中可与曲线墨迹分开识别的独立 `▲` 只有这一个；与曲线重叠的符号在不做数字化的前提下无法分离。本卷**不给出任何 `K_exp` 数值**，也不把这一条升级为「整张图的 `▲` 全部在曲线上方」。

**(c) `Bild 7.10` 工况 1 的出口 `Q_WGS` 与实验值并列。**
数据源：[`data/digitized/fig_7_10.json`](../../../data/digitized/fig_7_10.json) 的 `cases[0]`（`case_label_in_figure = "1"`），每个分量按 `[实验值, 模拟值]` 存储。`Q_WGS = (y_CO₂·y_H₂)/(y_CO·y_H₂O)`；因 Δν = 0，理想气体的 `K_p` 与 `K_y` 数值相同。

| 口径 | CO | CO₂ | H₂ | H₂O | `Q_WGS` | 同温度 `K_eq`（式 5.43 实现） |
|---|---|---|---|---|---|---|
| Bild 7.10 工况 1 **模拟** | 0,164 | 0,091 | 0,109 | **0,122** | **0,4958** | `K_eq(1164 K) = 0,8061` |
| Bild 7.10 工况 1 **实验** | 0,159 | 0,103 | 0,131 | 0,079 | **1,0742** | `K_eq(1156 K) = 0,8254` |

（`K_eq` 两列按本项目 `r8_equilibrium_constant` 在 `T_FRB` 的实验／模拟读数上计算，只作量级语境，不是 Hamel 图上的读数。）
判定：模拟出口 `Q ≈ 0,496` **明显低于** `K_eq`；实验出口 `Q ≈ 1,074` **高于** `K_eq`。这与 S. 92 的「莱茵褐煤 `K_exp` 明显高于平衡」同向，而与模拟出口相反。**张力原文写明于 S. 92（褐煤实验在上方）与 Bild 7.10（模拟在下方的 0,496）**，但两者的并列不构成因果解释。

**(d) S. 134–137 是否解释这一偏离。**
同 §2.1(d) 的渲染：S. 135 只对**泥炭工况 6** 说明「加大蒸汽使 WGS 平衡移动、CO 降 CO₂ 升」；S. 134 只写氧在第二格耗尽；S. 136–137 是 Bild 7.10 的图与图注。**没有任何一句**解释「为什么褐煤实验的 `K_exp` 高于 `K_eq`、而本模型的模拟出口低于 `K_eq`」。判定：**原文未说明**。

## 3. 覆盖卷判定与缺口

| 卡上条目 | 覆盖状态 | 说明 |
|---|---|---|
| Q1 S. 79 引用范围 | **本次已核**（§2.1a） | 原文写明「纳入」，未写式号／`a_R8` |
| Q1 S. 93 单位句 | **本次已核**（§2.1b） | `mol CO/(s kgAsche)`，位置在 S. 93 末段 |
| Q1 S. 94 `a_R8` 气流床来源 | **本次已核**（§2.1c） | `Flugstrom-Kohlevergasers`，`a_R8 = 0,02` |
| Q1 S. 132–137 有无其它提及 | **本次已核**（§2.1d） | 无 R8／`a_R8`／灰活性调整 |
| Q1 勘误注记 | **本卷登记**（§2.1 末） | 只登记，不回改 T37／T39 |
| Q2 S. 90／94／95／132–137 | **本次已核**（§2.2a–d） | 床灰／飞灰差异**原文未说明** |
| Q2 Kurkela p. 3／6／7／16 | **本次已核**（§2.2e） | 燃料灰分、底灰／飞灰去向、钙催化焦油；**无** WGS 床灰／飞灰对比 |
| Q3 S. 92 原句与 `Bild 5.11` `▲` 位置 | **本次已核**（§2.3a–b） | 定性：`▲` 在 `K_eq` 曲线上方；不做数字化 |
| Q3 `Bild 7.10` 并列 | **本次已核**（§2.3c） | 模拟 0,4958；实验 1,0742 |
| Q3 S. 134–137 解释 | **本次已核**（§2.3d） | **原文未说明** |
| S. 155 | **沿用**（§1） | ADR 0010 第 1 条，不新扩 |

**停机判定**：未触发任务卡的「覆盖卷未覆盖的方程或单位冲突」停止条件；也没有需要打开未批准文献才能裁定的口径。**唯一的限制是 §0 第 1–2 条的证据等级**：本会话不能接收图像，第 2 节是机器读页而非目视。若审查方要求目视，须另派能读图的会话复核；本卷在该复核完成前不应被当作目视已核。

## 4. 本卷没有取的数

- 没有由 `.scratch/t31`、`.scratch/t40-hotstart` 任何快照算出的数；没有 `evaluate_residual` 调用。
- 没有 `K_exp` 的像素数字化值；没有 `Bild 7.8` 的读数；没有 `Bild 5.11` 上任何数据点的数值。
- 没有改 `hamel/`、`tools/`、`data/`、`docs/adr/`，没有回改 T37／T39 历史答卷，没有新建 ERRATA。

## 5. 流程登记

- 本卷单独成一个提交；**在总司令明文批准前不写** `reports/t42-r8-wgs-rate-and-ash-catalysis-audit/replay.py`，不做数值复算（CHARTER §4.4）。
- 批准后按任务卡 A–D 项执行；`replay.py` 硬上限 360 行、`evaluate_residual` 共 2 次、进程内硬超时 300 s。
- 本卷不处理 `C11`、`S15`、`fixed_wall_kw`；不重开 ADR 0013 的式 (5.45) 冻结。
