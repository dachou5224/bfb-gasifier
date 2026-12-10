# T36 原文答卷：壁面热损在床区与自由空间之间的分配

| 项 | 内容 |
|---|---|
| 任务卡 | T36（`docs/tasks/T36-wall-heat-loss-split-diagnostic.md`） |
| 执行者 | cursor |
| 会话 | 本卡执行会话。从 `origin/main` `532c0d4`（PR #191）切出 `task/T36-wall-heat-loss-split-diagnostic`。不是独立转录任务 |
| 日期 | 2026-12-09 |
| 审查方 | 总司令（CHARTER §4.4、§8）。审查通过前不改 `hamel/`，不跑耦合求解 |
| 本卡做什么 | 只核对卡片指定的原页：Hamel 表 2.1、式 (2.7)、§7.1.3 的 VTT 段；Kurkela & Ståhlberg (1992) pp. 4、18（TABLE 3 在其 p. 5，见 §4）。不新选数值，不改 `data/`、ADR 或默认闭合 |
| 修订 | 2026-12-10，按 PR #192 独立审查第 4 项：把正文与 TABLE 3 分开定位，TABLE 3 改到 p. 5（第 4 页只有 TABLE 2 与前向引用）。数值未改，只正出土地点 |

原页：页面图像在主工作树 `refs/hamel/pages/`（`016.png`、`019.png`、`076.png`），文本层只用于定位。Kurkela 原文用 `docs/kurkela1992.pdf` 的文本层逐页核对（pypdf）。未打开归档代码，未用现行实现反推原文。

---

## 1. Hamel 表 2.1（Anlagenparameter）

❓ **Q1 出处**：PDF 16 右半页／S. 13，§2.1，Tabelle 2.1 „Zusammenstellung der Anlagenparameter als Eingabedaten für die Simulationsrechnungen“。

❓ **Q2 变量与单位**：表内只有一项 „Wärmedurchgangskoeffizient der Reaktorwand“，列在 „Anlagenparameter“ 下。表内没有给出数值、单位、床区与自由空间的分区，也没有给出面积或外侧温度。

❓ **Q3 德文原句**：„Wärmedurchgangskoeffizient der Reaktor-wand“。

❓ **Q4 上游依赖**：该表把壁面传热系数列为**装置输入参数**；式 (2.7) 的 \(\dot Q_{W,i}\) 是每格的壁面热流。表 2.1 不提供 \(\dot Q_{W,i}\) 的计算式。

❓ **Q5 原文空白**：表 2.1 只列一个壁面传热系数项。**原文未说明**它是否按床区与自由空间分区、是否随高度变化、数值取多少、单位与外侧参考温度是什么。因此不能从本表推出 \(k_{W,\mathrm{bed}}\ne k_{W,\mathrm{free}}\)，也不能反推两者相等；两种做法都超出本表。

❓ **Q6 与归档旧代码的差异**：未查看归档。

---

## 2. Hamel 式 (2.7)（格子能量平衡中的壁面项）

❓ **Q1 出处**：PDF 19 右半页／S. 19，§2.2.3 „Bilanzierung der Energieströme“，Gleichung (2.7)。符号定义在同页式下。

❓ **Q2 变量与单位**：

\[
0=\dot H_{zu,i}+\dot H_{rez,i}+\dot H_{auf,i+1}+\dot H_{ab,i-1}
-\dot H_{auf,i}-\dot H_{ab,i}-\dot H_{aus,i}-\dot Q_{W,i}-\dot Q_{WÜ,i}
\]

\(\dot Q_{W,i}\) 定义为 „durch Wärmeaustausch durch die Reaktorwand auftretender Energiestrom“，单位原文未印；SI 为 W。\(\dot Q_{WÜ,i}\) 是反应器内换热面的热流。式 (2.7) 对每个格子只写**一个**壁面项，没有区段下标。

❓ **Q3 德文原句**：„Qw,i durch Wärmeaustausch durch die Reaktorwand auftretender Energiestrom“；同页机制句把 „Wärmeleitung durch die Reaktorwand“ 与物流焓、反应能量转化并列为能量输运机制。

❓ **Q4 上游依赖**：\(\dot Q_{W,i}\) 的符号和大小依赖表 2.1 的壁面传热系数项，以及该格的温度与壁面面积。本页没有给出三者的关系式；它只把 \(\dot Q_{W,i}\) 作为每格的一个减项。S. 11（PDF 15）另写 „es ist lediglich ein Verlustwärmestrom an die Umgebung zu berücksichtigen“ 和 „Berücksichtigt wird der Wärmetransport über die Reaktorwand“；这两句同样没有给出分区系数或数值。

❓ **Q5 原文空白**：

- 原页**没有**写出 \(\dot Q_{W,i}\) 的计算式（没有 \(k_W\)、\(A_{W,i}\)、\(T_{\mathrm{amb}}\) 的组合形式）。本工况的形式由 ADR 0029 第 1 项闭合为 \(\dot Q_{W,i}=k_W A_{W,i}(T_i-T_{\mathrm{amb}})\)，那是解释性选择，不是式 (2.7) 印出的内容。
- 原页**没有**区分床区与自由空间的 \(k_W\)，也没有给出床区／自由空间的面积分配。式 (2.7) 只有一个每格壁面项，**不构成**对分区 \(k_W\) 的授权，也不禁止分区；原文未说明。
- 原页**没有**给出 \(T_{\mathrm{amb}}\)、壁温或外侧对流条件。ADR 0029 第 2 项取 \(T_{\mathrm{amb}}=298{,}15\,\mathrm{K}\)，同属解释性选择。

❓ **Q6 与归档旧代码的差异**：未查看归档。壁面形式对照 ADR 0029，不从现行散热函数反推。

---

## 3. Hamel §7.1.3（VTT 加压装置几何与工况）

❓ **Q1 出处**：PDF 76 左半页／S. 132，§7.1.3 „Simulation des Druckwirbelschichtvergasers des VTT Finnland“；同页右半页／S. 133 为 Tabelle 7.2 与 Bild 7.7。PDF 77 右半页／S. 135 为 Bild 7.8 及正文续段。

❓ **Q2 变量与单位**：正文给床层区直径 \(0{,}15\,\mathrm{m}\)、自由空间直径 \(0{,}25\,\mathrm{m}\)、装置总高 \(3{,}5\,\mathrm{m}\)，并注明数据取自 Kurkela und Stahlberg (1992)。表 7.2 工况 1 给压力 \(0{,}5\,\mathrm{MPa}\)、燃料 \(46{,}9\,\mathrm{kg/h}\)、一次风 \(51{,}8\)、二次风 \(30{,}1\,\mathrm{m^3(V_N)/h}\)、蒸汽 \(6{,}8\,\mathrm{kg/h}\)、\(\lambda_{O_2}=0{,}33\)、Rezirkulation = Nein。这里没有壁面传热系数，也没有热损失数值。

❓ **Q3 德文原句**：„Der Reaktordurchmesser beträgt im Bereich der Wirbelschicht 0,15 m und erweitert sich auf 0,25 m im Freiraum.“；„Die Gesamtanlagenhöhe beträgt 3,5 m.“

❓ **Q4 上游依赖**：直径用于壁面面积；3,5 m 是**装置总高**，没有拆成床、自由空间、连接管与旋风。Bild 7.1（PDF 72）的 \(\xi\) 分母是各组件高度之和，不等于炉体几何高度，也不等于 3,5 m 的一个分段。

❓ **Q5 原文空白**：本节**原文未说明**：床区与自由空间是否采用不同壁面传热系数；壁面传热系数的数值；装置总热损；床壁、锥段、自由空间直筒各自的散热份额；耐火衬里的材料、厚度与外侧边界条件。3,5 m 与 0,15/0,25 m 只提供几何，不能单独定量分区热阻。

❓ **Q6 与归档旧代码的差异**：未查看归档。

---

## 4. Kurkela & Ståhlberg (1992) p. 4 正文与 p. 5 TABLE 3（压力壳与耐火衬里内径）

❓ **Q1 出处**：压力壳与衬里内径见 `docs/kurkela1992.pdf` **第 4 页**（PDF 页序 4；期刊页眉 „4 E. Kurkela and P. Ståhlberg / Fuel Processing Technol. 31 (1992) 1–21“）的 „Test facility and sampling systems“ 段；该页只有 TABLE 2，正文写 „some of the technical data for the rig are presented in Table 3“，是前向引用。**TABLE 3 „Technical data on the VTT-PFBG test rig“ 实际在 PDF 第 5 页**（页眉 „5“），不在第 4 页。

❓ **Q2 变量与单位**：正文原句给出压力壳高 \(5{,}6\,\mathrm{m}\)、内径 \(0{,}6\,\mathrm{m}\)；内部经耐火衬里后，床层区直径 \(0{,}15\,\mathrm{m}\)、自由空间直径 \(0{,}25\,\mathrm{m}\)；从布风板到气体出口管的高度 \(3{,}7\,\mathrm{m}\)。**p. 5 TABLE 3** 给 „Bed diameter and height“ \(0{,}15\,\mathrm{m},\ 1{,}2\,\mathrm{m}\)，„Freeboard diameter and height“ \(0{,}25\,\mathrm{m},\ 2{,}3\,\mathrm{m}\)。

❓ **Q3 原文原句**：„The hearth of the facility is the reactor, which is a 5.6 m high pressure vessel of 0.6 m inside diameter. Its inside is refractory-lined to provide a bed diameter of 0.15 m and freeboard diameter of 0.25 m.“

❓ **Q4 上游依赖**：这组尺寸给出压力壳内径、衬里后的床／自由空间内径，以及床与自由空间的直筒高度。它**没有**给出衬里材料、衬里厚度、各层热导率、外侧壁温或环境温度。

❓ **Q5 原文空白**：**原文未说明**：耐火衬里的材料与分层厚度；衬里热阻；压力壳外壁的散热条件；床区与自由空间是否采用不同壁面传热系数；21,7 kW 在床壁、锥段、自由空间、连接管、旋风之间如何分配。压力壳内径 \(0{,}6\,\mathrm{m}\) 只是几何外径线索，不能据此算出 \(k_W\)。

❓ **Q6 与归档旧代码的差异**：不适用（外部文献）。

---

## 5. Kurkela & Ståhlberg (1992) p. 18（21,7 kW 的能量平衡差额）

❓ **Q1 出处**：`docs/kurkela1992.pdf` 第 18 页（PDF 页序 18；页眉 „18 E. Kurkela and P. Ståhlberg / Fuel Processing Technol. 31 (1992) 1–21“），TABLE 6 „Representative energy balances for different fuels“。

❓ **Q2 变量与单位**：TABLE 6 分 Peat／Sawdust／Brown coal 三组、共六列，逐列依次为 Recycle of fines = No／Yes／No／No／No／Yes，equivalence ratio = 0,32／0,40／0,27／0,38／0,32／0,44。褐煤（Brown coal）是最后两列：Recycle = No、equivalence ratio = 0,32 的列，与 Recycle = Yes、equivalence ratio = 0,44 的列。对应行 „Heat losses (as diff.)“ 六列为 \(22{,}4／23{,}9／17{,}8／19{,}7／21{,}7／25{,}0\)，因此**褐煤、无返料、equivalence ratio 0,32 的列取 \(21{,}7\,\mathrm{kW}\)**（与 Hamel 工况 1 的 Rezirkulation = Nein 对应），有返料的褐煤列取 \(25{,}0\,\mathrm{kW}\)。单位 kW。表内同时列 „Total input“ 与 „Total output“，该行标题写明 „as diff.“。

❓ **Q3 原文原句**：„Heat losses (as diff.)“；表题 „Representative energy balances for different fuels“。

❓ **Q4 上游依赖**：该值由整套装置的能量平衡输入与输出之差得到（„as diff.“），输入含燃料 LHV 与气化剂显热，输出含干气 LHV、焦油 LHV、产品气显热、固体 LHV 与热损失。它**不是**单测反应器侧壁的散热量。

❓ **Q5 原文空白**：**原文未说明**：21,7 kW 中有多少来自反应器侧壁、多少来自连接管与旋风；该差额是否包含其它未计项；外侧参考温度；壁面传热系数；床区与自由空间的分区。把 21,7 kW **全部**归到反应器侧壁是 ADR 0029 第 5 项的处理（连接管与旋风按 ADR 0014 X2、X2a 为不计传热的输运段），**不是原文给定的侧壁散热量**。

❓ **Q6 与归档旧代码的差异**：不适用（外部文献）。

---

## 6. 三项结论（本卡要回答的内容）

1. **Hamel 是否对床区和自由空间用不同的 \(k_W\)**：**原文未说明**。表 2.1 只列一个 „Wärmedurchgangskoeffizient der Reaktorwand“ 输入项；式 (2.7) 每格只有一个 \(\dot Q_{W,i}\)，没有区段下标，也没有 \(k_W\) 的表达式或面积分配；§7.1.3 只给 VTT 的几何与工况，没有壁面系数或热损。原文既没有写分区，也没有写均一。ADR 0029 的均一 \(k_W\) 是已生效的解释性选择，不是原文的分区依据；本卡的分区比值 \(r_W=k_{W,\mathrm{bed}}/k_{W,\mathrm{free}}\) 同样是**诊断性构造**，原文未说明。
2. **Kurkela 1992 的原始记载**：p. 4 正文给压力壳 \(5{,}6\,\mathrm{m}\) 高、内径 \(0{,}6\,\mathrm{m}\)，耐火衬里后床径 \(0{,}15\,\mathrm{m}\)、自由空间径 \(0{,}25\,\mathrm{m}\)；床高与自由空间高（\(1{,}2\,\mathrm{m}\)、\(2{,}3\,\mathrm{m}\)）来自 **p. 5 TABLE 3**，p. 4 只有 TABLE 2 与指向 TABLE 3 的前向引用。p. 18 的 TABLE 6 给褐煤、无返料、equivalence ratio 0,32 列的 „Heat losses (as diff.)“ = \(21{,}7\,\mathrm{kW}\)，是**整套装置**的能量平衡差额。衬里材料、厚度、热阻、外侧边界条件与分区散热份额均未说明。
3. **缺失项按 CHARTER §4.5**：壁面传热系数的数值、床区／自由空间是否分区、分区比值、外侧参考温度、衬里热阻、21,7 kW 的侧壁—连接管—旋风分配，全部记为「**原文未说明**」。本卡的 \(r_W\) 只作受控诊断，不写入默认模型设置，不修改 ADR 0029 的 21,7 kW 总量与 298,15 K 外侧温度。

## 7. 本卡的处理边界

- 总壁面散热固定为 \(21{,}700\,\mathrm{W}\)，外侧温度固定为 \(298{,}15\,\mathrm{K}\)（ADR 0029）。本卡只改变床区／自由空间的**分配比值** \(r_W\)，不改总量。
- 床区 8 格取 \(k_{W,\mathrm{bed}}=r_W\,k_{W,\mathrm{free}}\)，自由空间 8 格（含锥段 `free 7`）统一取 \(k_{W,\mathrm{free}}\)；\(k_{W,\mathrm{free}}\) 每轮外层按总散热严格等于 21 700 W 求解。\(r_W=1{,}0\) 必须走既有均一 \(k_W\) 路径，数值逐位不变。
- 结果只作机制诊断，不构成对 VTT 壁面分配的物理论断，也不外推到连接管与旋风。
