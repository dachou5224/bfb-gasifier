# T54 原页摘录（冻结稿）

- 任务卡：[T54](../../docs/tasks/T54-outer-input-relaxation.md)，阶段 A 第 1 步
- 执行者：cursor（主执行者）；**全新会话**
- 日期：2026-12-27；基线 `f23fe71`（PR #232 合并后的 `origin/main`），执行分支 `task/T54-s16-relaxation`
- 冻结前接触的材料：`docs/CHARTER.md`、`AGENTS.md`、`hamel-source-check` skill、T54 任务卡、`docs/STATUS.md` 顶部摘要与 T53/T54 行、已审答卷 `T52-outer-refresh-inert-balance.md` 与 `T53-bed-bottom-transport-energy.md`（派发要求开工必读）、`refs/hamel/index.json`、Hamel 页面图像 PDF 15–17、20，以及 Wirsum 页面图像 PDF 17、20、21。OCR 文本只用于导航。
- 冻结前越界接触（不作本摘录证据）：为确认 Wirsum 采用范围打开了 `docs/adr/0002-damped-newton-solver.md`；为核对摘录体例打开了 T52、T53 的冻结摘录。本摘录的公式、短句与回路一律按页面图像重读，不抄既有摘录。
- 冻结前**未打开**：`hamel/` 任何实现代码、`tools/`、其它 ADR 正文。
- 口径：只记页面图像上直接可见的德文短句、式号、符号、单位、原文关系与原文空白。公式、上下标以图像为准。冻结后本文件不再改写；比对中若发现笔误，只登记在答卷更正小节。
- 本步不写求解手段方案，不把欠松弛、启用轮次或系数写成原文规定。

页码写作“PDF 页 左/右 · 印刷页”。

---

## E1　§2.1 正文：预计算、单元模型与外层对齐

### E1.1 程序三模块（PDF 15 右 · S. 11）

- 「Das Simulationsprogramm ist in die drei, in Bild 2.2 dargestellten, Hauptmodule „Konfiguration“, „Vorabrechnung“ und „Zellenmodell“ unterteilt。」
- Konfiguration 读入的控制变量包括：「Kennzeichnung der Ein- und Ausgabedateien, Fehlerschranken für das Zellenmodell sowie Angaben zur Startwertwahl」。
- 同段继续读入模型变量、装置数据（Tabelle 2.1）和运行数据（Tabelle 2.2）。本页未给出外层回路。

### E1.2 预计算内容与外层再入（PDF 16 左 · S. 12）

- 初值：「Die für das Iterationsverfahren benötigten Startwerte werden entsprechend der Benutzervorgabe neu generiert oder wahlweise aus Ergebnissen vorangegangener Simulationen ermittelt。」
- 预计算位置：「erfolgt deren Berechnung im Modul „Vorabrechnung“ vor der Formulierung der Zellenbilanzgleichungen。」
- 预计算名单（正文）：「Hierzu zählen insbesondere die Berechnung der Strömungsmechanik, von Segregationserscheinungen und der Trocknung und Pyrolyse des Brennstoffs。」
- 流动模型输出：「die auf- und abwärts gerichteten Gas- und Feststoffströme, die Porosität, der Stoffaustausch und die Verweilzeiten von Gas und Feststoff」。
- 释放前提：「unter der Annahme, dass der eingebrachte Brennstoff an der berechneten Feststoffvermischung teilnimmt」。
- 映射到单元：「die jeder Zelle zugeführten Anteile der Pyrolyseprodukte und die Zu- und Abfuhrströme von Feststoff in jeder Zelle entsprechend des strömungsmechanischen Modells zugeordnet。」预计算结果「liefern die zur Bilanzierung notwendigen Stoff- und Energieströme。」
- 单元模型：「die für jede Zelle und für jede Bilanzvariable aufgestellten Bilanzgleichungen mit Hilfe eines geeigneten numerischen Verfahrens simultan gelöst。」
- 外层原文：「Da die berechneten Zellentemperaturen und Stoffströme eine Rückwirkung auf die strömungsmechanischen Vorgänge und den Trocknungs- und Pyrolyseverlauf des Brennstoffs im Reaktor haben, wird über eine zweite Iterationsschleife mit der Lösung des Zellenmodells erneut die „Vorabrechnung“ durchgeführt. Auf diese Weise werden die „Vorabrechnung“ und das „Zellenmodell“ abgeglichen, bis die Konvergenzkriterien erfüllt sind (siehe Bild 2.2).」

**本段明示的关系**

- 反馈量是单元温度与物流（„Zellentemperaturen und Stoffströme“）。
- 受影响的是流动过程，以及干燥与热解进程。
- 外层用单元模型的解再次做预计算，直到 „Konvergenzkriterien“ 满足。

**本段未写出**

- „Konvergenzkriterien“ 的定义、阈值、范数。
- 再次进入预计算时，各字段取哪一轮的哪些量。
- 是否允许欠松弛、滞后或冻结某些量。
- 下一轮单元模型的起点是否取上一轮单元解。

---

## E2　Bild 2.2：外层回到何处，预计算与单元模型如何对齐

出处：PDF 17 左 · S. 14，§2.1。图题：「Bild 2.2: Programmstruktur des Simulationsmodells」。

### E2.1 逐框照录

| 框／连接 | 原图文字 |
|---|---|
| 起点 | 「Start Vergasermodell」 |
| Konfiguration · 输入 | Einlesen：Allgemeine Vorgaben für die Simulation z.B. — Ein- und Ausgabedateien、Abbruchkriterium、Startwertwahl；「Anlagendaten (siehe Tab. 3.1)」；「Betriebsdaten (siehe Tab. 3.2)」；「Modellvariablen, z.B. Zellenzahl je Anlagensegment」 |
| Konfiguration · 初始化 | 「Initialisierung und Belegung intern benötigter Felder für den Simulationslauf, z.B.」：Zusammenstellung der zu bilanzierenden Feststoffe und Gase；Anzahl der Partikelgrößenklassen aller bilanzierten aktiven Feststoffe；Anzahl der Partikelgrößenklassen des inerten Bettmaterials；Ermittlung der zu berücksichtigenden chemischen Reaktionen；Bestimmung der Verknüpfung zwischen den Bilanzräumen |
| Konfiguration · 初值 | 「Belegung der Startwerte aller Bilanzvariablen」：a) Generierung der Startwerte für einen neuen Simulationsfall；b) Verwendung von Ergebnissen vorangegangener Simulationen |
| 连接符 Ⓐ | 位于初值框之后、Vorabrechnung 之前 |
| Vorabrechnung | 自上而下三框：「Strömungsmechanik (s. Kap. 4)」→「Trocknung und Pyrolyse des Brennstoffs (s. Kap. 5)」→「Abgleich der Inertmaterialbilanz」 |
| 连接符 Ⓑ | 位于 Vorabrechnung 之后，进入 Zellenmodell 顶部 |
| Zellenmodell | 「Berechnung der Umsätze aller chemischen Reaktionen (s. Kap. 6)」→「Berechnung der Wärmeübertragung」→「Formulierung der Bilanzgleichungen aller Zellen」（Stoffstrombilanzen der gasförmigen Substanzen in Blase und Suspension；Feststoffmassenstrombilanz aller Feststoffe und Partikelgrößenklassen；Energiestrombilanz）→「Newton-Raphson-Iteration」 |
| 内层判定 | 「Lösung für alle Bilanzgleichungen gefunden ?」：nein 回到 Zellenmodell 顶部汇合点，位于反应转化框之前；ja 向下 |
| 外层判定 | 「Abgleich zwischen Vorabrechnung und Zellenmodell」：nein 回到 Ⓐ；ja 进入输出 |
| 终点 | 「Ausgabe der Simulationsergebnisse und aller Anlagen- und Betriebsdaten」→「Ende Vergasermodell」 |

### E2.2 图中章号、表号

流程图印作 Tab. 3.1、Tab. 3.2、Kap. 4、Kap. 5、Kap. 6。同章正文对应 Tabelle 2.1、2.2（S. 13）以及第 3、4、5 章。图中各号整体比正文大 1，属原图印刷。

### E2.3 回路追踪（只按图面箭头）

- 外层判定为 nein 时，箭头回到 Ⓐ。Ⓐ 在初值框之后、预计算之前。该返回**不经过** Konfiguration 的读入、初始化和初值框。
- 因此外层再次进入的是 Vorabrechnung 的三个框，再经 Ⓑ 进入 Zellenmodell。
- 内层判定为 nein 时，箭头回到 Zellenmodell 顶部，即反应转化框之前。图面表示每次内层未通过时都重新进入反应转化、传热和方程列写。
- 「Abgleich der Inertmaterialbilanz」位于预计算第三框，在 Zellenmodell 之外、Ⓑ 之前。
- 外层判定框的文字是预计算与单元模型之间的对齐（„Abgleich zwischen Vorabrechnung und Zellenmodell“），不是惰性料协调本身。

### E2.4 图与正文名单的差别

- 正文 S. 12 的预计算名单含 Segregationserscheinungen；Bild 2.2 的预计算框没有单独的离析框。
- 图中有「Abgleich der Inertmaterialbilanz」；S. 12 正文没有出现这一步的名称、方程或输出量。

### E2.5 图面未写出

- 外层 nein 回到 Ⓐ 时，预计算实际接收单元解中的哪些字段。
- 每次再入时各字段是否全部重算。流程图只表示再次进入模块。
- 「Newton-Raphson-Iteration」与内层判定框是否一一对应一个牛顿步。
- 外层对齐的数值判据。
- 任何外层欠松弛、启用轮次或松弛系数。

---

## E3　§2.3：内层求解、阻尼与停机

出处：PDF 20 左 · S. 20，§2.3「Berechnungsverfahren zur Lösung der Bilanzgleichungen」。同页上方为 Bild 2.5（能量衡算示意），与本节求解文字分开。

### E3.1 德文短句

- 「Die beschriebene Form der Stoff- und Energiebilanzierung am Zellenmodell führt auf ein nichtlineares Gleichungssystem。」
- 「Das Verfahren zur Lösung des Gleichungssystems basiert auf einem von Wozny (1983) verwendeten Newton-Raphson-Algorithmus。」
- 「Die eindimensionale Anordnung der Bilanzräume in Hauptströmungsrichtung und die Abhängigkeit der Bilanzgleichungen nach Bilanzvariablen in derselben Zelle und nach Bilanzvariablen in benachbarten Zellen führt auf eine blocktridiagonale Struktur der Funktionalmatrix。」
- 「Ausnahmen die zur Besetzung von Nebenelementen in der Funktionalmatrix führen, bilden hier nur solche Zellen, in die Stoff- oder Energieströme aus nicht benachbarten Zellen gelangen, beispielsweise durch Feststoffrezirkulation aus dem Zyklon zurück in die Wirbelschicht。」
- 「Ausgehend von einem Variablenvektor \(\underline{x}^{\nu}\), der die Startwerte aller Bilanzvariablen enthält, gilt für die verbesserte Lösung im \(\nu\)-ten Iterationsschritt:」
- 「Um im Falle von weit von der Lösung entfernten Startwerten das Konvergenzverhalten des Lösungsverfahrens zu verbessern, findet in dieser Arbeit ebenfalls die von Wirsum (1998) verwendete „gedämpfte“ Variante des Newton-Verfahrens Anwendung. Eine detaillierte Beschreibung des Lösungsverfahrens ist ebenfalls in Wirsum (1998) zu finden。」

### E3.2 式 (2.9)

页面印作：

\[
\Delta\underline{x}^{\nu}=-\left(\frac{\partial\underline{F}}{\partial\underline{x}}\right)^{\nu}\underline{F}^{\nu},\qquad
\underline{x}^{\nu+1}=\underline{x}^{\nu}+\Delta\underline{x}^{\nu}
\tag{2.9}
\]

- 变量向量与残差向量带下划线；迭代上标为 \(\nu\)。
- 矩阵因子写作 \(\left(\partial\underline{F}/\partial\underline{x}\right)^{\nu}\)，页面**没有**印出逆矩阵记号 \({}^{-1}\)。
- 式 (2.9) 本身是未阻尼的加法更新。阻尼出现在随后一句，并指向 Wirsum (1998)。

### E3.3 §2.3 未写出

- 外层对齐、外层回到何处、预计算输入取哪一轮单元解。这些内容在 §2.1 与 Bild 2.2，不在 §2.3。
- 阻尼的步长序列、接受准则、范数。
- 内层停机条件、\(\nu_{\max}\)、阈值。
- 外层欠松弛。
- 变量变换、列尺度、行权重。

Hamel 把阻尼算法的详细描述交给 Wirsum (1998)。下列 E4 只摘 Hamel §2.3 所指向的求解段落，不扩大到 Wirsum 的其它模型内容。

---

## E4　Hamel 指向的 Wirsum (1998) 求解段

Hamel §2.3（S. 20）写明采用 Wirsum (1998) 的阻尼牛顿变体，详细描述见该文献。本地页面为 Wirsum 学位论文扫描。

### E4.1 外层对齐的一句（Wirsum PDF 17 右 · S. 15）

- 「Da zur Berechnung einzelner Prozesse in der Regel der Temperaturverlauf und andere wesentliche Größen benötigt werden, muß zwischen Vorabrechnung und Zellenmodell iterativ ein Abgleich erfolgen。」
- 该句的迭代对象是预计算与单元模型之间的协调。同页没有给出对齐判据、欠松弛或反馈字段清单。
- Bild 2.1 图题：「Schematische Darstellung der Struktur des Gesamtmodells bestehend aus den hierarchischen Ebenen (von innen nach außen) Zellenmodell, Vorabrechnung und Modellkonfiguration。」

### E4.2 牛顿写法（Wirsum PDF 21 左 · S. 22，§2.3.3）

- 式 (2.15)：\(\mathbf{F}(\mathbf{x})=\vec{0}\)。
- 式 (2.18)：在 \(\mathbf{x}_0\) 处展开到线性项。
- 式 (2.19)：\(\Delta\mathbf{x}=-\left[\left(\frac{\partial\mathbf{F}}{\partial\mathbf{x}}\right)_{\mathbf{x}_0}\right]^{-1}\mathbf{F}(\mathbf{x}_0)\)。此处印出逆矩阵。
- 式 (2.20)：\(\left(\frac{\partial\mathbf{F}}{\partial\mathbf{x}}\right)_{\mathbf{x}_0}=\mathbf{F}'(\mathbf{x}_0)\)。
- 式 (2.21)：\(\mathbf{F}'(\mathbf{x}_0)\Delta\mathbf{x}=-\mathbf{F}(\mathbf{x}_0)\)。
- 式 (2.22)：\(\mathbf{x}^{(\nu+1)}=\mathbf{x}^{(\nu)}+\delta\mathbf{x}^{(\nu)}\)。更新量用小写 \(\delta\)。

Hamel 式 (2.9) 把矩阵因子写成 \(\left(\partial\underline{F}/\partial\underline{x}\right)^{\nu}\) 且未印逆号；Wirsum 式 (2.19) 印出逆号，式 (2.21) 改写成线性方程组。两处印刷并列，本摘录不作取舍。

### E4.3 阻尼与算法步骤（Wirsum PDF 21 右 · S. 23）

- 「Das Newton-Verfahren konvergiert schnell für den Fall, daß die Startwerte \(\mathbf{x}_0\) nahe genug an der Lösung \(\mathbf{x}^*\) liegen. Bei weit von der Lösung entfernten Startwerten ist hingegen oft Divergenz zu beobachten。」
- 「Zur Lösung des Gleichungssystems wird daher die „gedämpfte“ Variante des Newton-Verfahrens angewandt. Eine Newton-Iterierte \(\mathbf{x}^{(\nu+1)}\) wird erst dann akzeptiert, wenn für die Euklidische Norm des Funktionsvektors gilt:」
- 式 (2.23)：\(\|\mathbf{F}^{(\nu+1)}\|_2\le\|\mathbf{F}^{(\nu)}\|_2\)。
- 步骤照录：
  1. 「Auswählen von Startwerten für alle Bilanzvariablen \(\mathbf{x}_0\) und initialisieren des Iterationszählers \(\nu=0\).」
  2. 「Aufstellen des Funktionsvektors \(\mathbf{F}(\mathbf{x}^{(\nu)})\) und der Funktionalmatrix \(\mathbf{F}'(\mathbf{x}_0)\).」函数向量在 \(\mathbf{x}^{(\nu)}\)，矩阵印在 \(\mathbf{x}_0\)。
  3. 「Berechnung von \(\Delta\mathbf{x}^{(\nu+1)}\) durch Lösen des linearen Gleichungssystems (2.21)。」
  4. \(j\stackrel{\mathrm{def}}{=}\min\left\{i\mid i\ge 0,\ \|\mathbf{F}(\mathbf{x}^{(\nu)}+\frac{1}{2^i}\Delta\mathbf{x}^{(\nu+1)})\|_2<\|\mathbf{F}(\mathbf{x}^{(\nu)})\|_2\right\}\)。二分指数从 0 起；此处用严格小于。
  5. \(\mathbf{x}^{(\nu+1)}=\mathbf{x}^{(\nu)}+\frac{\Delta\mathbf{x}^{(\nu+1)}}{2^j}\)。
  6. 「Wiederholen der Berechnungen ab Punkt 2。」
- 停机：「Im Simulationsmodell wird die Lösungsbedingung \(\mathbf{F}(\mathbf{x}^{(\nu)})=\vec{0}\) durch Abbruchbedingungen für den Iterationsprozeß ersetzt. Mögliche Abbruchbedingungen sind:」
  1. \(\nu\ge\nu_{\max}\)
  2. \(\|\mathbf{x}^{(\nu+1)}-\mathbf{x}^{(\nu)}\|\le\delta\)，\(\delta>0\)
  3. \(\|\mathbf{F}(\mathbf{x}^{(\nu+1)})\|\le\epsilon\)，\(\epsilon>0\)

### E4.4 Wirsum 本段未写出

- 式 (2.23) 的 \(\le\) 与第 4 步的 \(<\) 如何统一。
- 第 4 步找不到 \(j\) 时如何处理。
- 三条停机条件如何组合（或、与、任选），以及 \(\nu_{\max}\)、\(\delta\)、\(\epsilon\) 的数值；第 2、3 条未标明范数种类。
- 第 2 步矩阵固定在 \(\mathbf{x}_0\) 还是每步更新。
- 任何外层更新公式、外层松弛、跨轮滞后。S. 22–23 只写单元方程组的内层迭代。

---

## E5　与本卡相关的原文空白汇总

在已核读的 Hamel PDF 15–17、20 与 Wirsum PDF 17、21 范围内：

1. 外层回到 Bild 2.2 的 Ⓐ，再次进入预计算，直到预计算与单元模型对齐。对齐判据原文未给出。
2. 外层反馈量在 S. 12 写为单元温度与物流；图面没有给出字段级传递规则。
3. 内层采用阻尼牛顿；Hamel 只声明采用 Wirsum 的阻尼变体。阻尼步长为 \(1/2^i\)，接受准则见 Wirsum 式 (2.23) 与第 4 步。
4. 内层停机在 Wirsum 中只列为 „mögliche“ 三条，组合与数值未给出。Hamel §2.3 未另写停机条件。
5. 外层欠松弛、启用轮次、松弛系数，Hamel 与上述 Wirsum 页均未写出。
6. 下一轮内层起点是否取上一轮单元解，原文未写出。S. 12 只说初值可新生成或取自先前模拟结果。
7. 预计算再入时是否整份重算、哪些量允许滞后，原文未写出。

本摘录到此冻结。
