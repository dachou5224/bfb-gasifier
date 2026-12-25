# T52 原页摘录（冻结稿）

- 任务卡：[T52](../../docs/tasks/T52-outer-refresh-inert-balance.md) 阶段 A 第 1 步
- 执行会话：全新会话，2026-12-25。执行分支 `task/T52-outer-refresh-audit`，起点 `origin/main` `083afe4`（含 `7d62a8b`、`1f3b6ac`）
- 冻结前接触的材料：`docs/CHARTER.md`、`hamel-source-check` skill、T52 任务卡、`refs/hamel/index.json`、Hamel 页面图像 PDF 7–9、15–20、76–77，以及 Wirsum 页面图像 PDF 17、20、21。为导航检索过 Hamel 第 2–4 章和符号表的 OCR 文本。下列越界接触如实登记：Wirsum PDF 17 左半页（S.14 Bild 2.1）的图像、PDF 19（S.19–20 前后）和 PDF 20 左半页的 OCR 文本。这些内容**不作证据**，只在第 6 节列为待授权线索。
- 冻结前**未打开**：`hamel/`、`tools/`、既有答卷、ADR 正文、`docs/STATUS.md`、T48–T51 报告与账本、`.scratch/` 中的既有快照。
- 读法：公式、上下标和数值都按扫描图核对，OCR 只用于导航。裁图只保存在本地 `.scratch/t52/crops/`，不入库。
- 标注：**明示**指原文明确写出；**可推导**指能从原文直接推出；**未说明**指在所列范围内未见规定；**仓库解释**须到比对阶段才能核实，本稿不作此类判断。

## 1. Hamel §2.1 与 Bild 2.2（PDF 15 右 – 17 左，S.11–14）

### 1.1 正文（S.11–12）

- S.11：程序分为三个主模块，即 „Konfiguration“、„Vorabrechnung“ 和 „Zellenmodell“（Bild 2.2）。Konfiguration 读入控制变量（包括 „Fehlerschranken für das Zellenmodell“ 和 „Angaben zur Startwertwahl“）、模型变量、装置数据（Tab. 2.1）和运行数据（Tab. 2.2）。
- S.12：根据进料物质、粒级、热解产物和反应确定 „die Anzahl der Bilanzvariablen“，并初始化内部数组。初值 „neu generiert oder wahlweise aus Ergebnissen vorangegangener Simulationen ermittelt“。
- S.12：Vorabrechnung 在列写单元方程之前计算 „Strömungsmechanik, von Segregationserscheinungen und der Trocknung und Pyrolyse des Brennstoffs“。流动模型先给出上下行气固流、孔隙率、相间交换和气固停留时间。然后在 „unter der Annahme, dass der eingebrachte Brennstoff an der berechneten Feststoffvermischung teilnimmt“ 的前提下，确定水分和热解产物随反应器高度的释放。最后把热解产物份额和各单元固体进出流分配到单元。
- S.12：Zellenmodell 对 „für jede Zelle und für jede Bilanzvariable“ 列出的方程 „simultan gelöst“。
- S.12 外层：„Da die berechneten Zellentemperaturen und Stoffströme eine Rückwirkung auf die strömungsmechanischen Vorgänge und den Trocknungs- und Pyrolyseverlauf des Brennstoffs im Reaktor haben, wird über eine zweite Iterationsschleife mit der Lösung des Zellenmodells erneut die „Vorabrechnung“ durchgeführt. … abgeglichen, bis die Konvergenzkriterien erfüllt sind.“
  - **明示**：反馈量是单元温度和物流（„Zellentemperaturen und Stoffströme“）；受影响的是流动过程以及干燥和热解进程；外层会再次执行 Vorabrechnung。
  - **未说明**：外层收敛判据（„Konvergenzkriterien“）的定义、阈值和范数；是否欠松弛；哪些量取哪一轮的值；单元模型的初值是否取上一轮解。

### 1.2 Bild 2.2（PDF 17 左，S.14）逐框照录

| 框／连接 | 原图文字（照录） |
|---|---|
| 起点 | „Start Vergasermodell“ |
| Konfiguration · 输入框 | Einlesen：Allgemeine Vorgaben (Ein-/Ausgabedateien, Abbruchkriterium, Startwertwahl)；„Anlagendaten (siehe Tab. 3.1)“；„Betriebsdaten (siehe Tab. 3.2)“；Modellvariablen (Zellenzahl je Anlagensegment) |
| Konfiguration · 初始化框 | Zusammenstellung der zu bilanzierenden Feststoffe und Gase；Anzahl der Partikelgrößenklassen aller bilanzierten aktiven Feststoffe；„**Anzahl der Partikelgrößenklassen des inerten Bettmaterials**“；Ermittlung der zu berücksichtigenden chemischen Reaktionen；Bestimmung der Verknüpfung zwischen den Bilanzräumen |
| Konfiguration · 初值框 | „Belegung der Startwerte aller Bilanzvariablen“：a) Generierung … für einen neuen Simulationsfall；b) Verwendung von Ergebnissen vorangegangener Simulationen |
| 连接符 Ⓐ | 位于初值框之后、Vorabrechnung 之前 |
| Vorabrechnung | 依次为 „Strömungsmechanik (s. Kap. 4)“、„Trocknung und Pyrolyse des Brennstoffs (s. Kap. 5)“、„**Abgleich der Inertmaterialbilanz**“ |
| 连接符 Ⓑ | 位于 Vorabrechnung 之后，跳入 Zellenmodell 顶部 |
| Zellenmodell | 依次为 „Berechnung der Umsätze aller chemischen Reaktionen (s. Kap. 6)“、„Berechnung der Wärmeübertragung“、„Formulierung der Bilanzgleichungen aller Zellen“（气相物流衡算：Blase 与 Suspension；所有固体及粒级的质量流衡算；能量衡算）、„Newton-Raphson-Iteration“ |
| 内层判定框 | „Lösung für alle Bilanzgleichungen gefunden?“：nein 回到 Zellenmodell 顶部汇合点，即 Umsätze 框之前；ja 向下 |
| 外层判定框 | „Abgleich zwischen Vorabrechnung und Zellenmodell“：nein → Ⓐ；ja → 输出框 |
| 终点 | „Ausgabe der Simulationsergebnisse und aller Anlagen- und Betriebsdaten“ → „Ende Vergasermodell“ |

**章号与表号的原图印刷**：流程图写作 Tab. 3.1/3.2、Kap. 4、Kap. 5、Kap. 6；正文对应 Tab. 2.1/2.2（S.13）、第 3 章（流动）、第 4 章（干燥热解）、第 5 章（化学反应，按 `index.json` 小节表）。原图各号整体比正文大 1，属原图印刷，正文以第 3、4、5 章为准。

**回路追踪**：

- 外层回路（外层判定框为 nein 时 → Ⓐ）：**明示（图）**，回到 Vorabrechnung 入口，**不经过** Konfiguration 的读入、初始化和初值框。所以外层返回时逻辑上重新进入流动、干燥热解和惰性料协调三个模块，再经 Ⓑ 进入 Zellenmodell。
- 内层回路（内层判定框为 nein 时）：**明示（图）**，回到 Zellenmodell 顶部，即反应速率框之前。所以逻辑上每次内层迭代都要再进入反应转化、传热和方程列写。图中的 „Newton-Raphson-Iteration“ 与判定框是否一一对应于一个牛顿步，**未说明**。
- 惰性料协调位置：**明示（图）**，它是 Vorabrechnung 的第三步，位于干燥热解之后、Ⓑ 之前，在 Zellenmodell 之外。正文 S.11–12 和 §2.2 **未出现**这一步的文字说明、方程或输出量（检索范围：PDF 15–20 正文；OCR 检索第 3–4 章 PDF 20–46 中的 „inert“、„Inertmaterial“、„Bettmaterial“、„Inventar“，未见相关方程）。
- „逻辑上再次进入模块“与„数值上逐项重算“：流程图只表示模块会再次进入。每次进入时各字段是否全部重算，**原文未说明**，不能由流程图推定。

### 1.3 表 2.1、表 2.2（PDF 16 右，S.13）

- Tab. 2.1 装置参数：各段几何（Wirbelschicht, Freiraum, Verbindungsleitungen, Zyklon, Rückführleitungen）；燃料、气化剂进口和 „Ascheabzugstellen“ 的位置与数量；„Lage der Feststoff- und Gasrückführungen“；„Wärmedurchgangskoeffizient der Reaktorwand“。示意图标有 h_Seg1–4、l_Seg5–7、d1–d4、h_VM2、h_B。
- Tab. 2.2 运行参数：燃料质量流；工业分析、元素分析和热值；燃料初始粒径分布；各进口气化剂体积流；所有进气组成、温度和压力；„Zusammensetzung und Partikelgrößenverteilung des **Feststoffinventars** oder Angabe eines mittleren Partikeldurchmessers des Feststoffinventars“；„Wirbelbetthöhe (Wird als Eingabeparameter verwendet, da im realen Anlagenbetrieb die Wirbelbetthöhe über Druckdifferenzmessungen konstant gehalten wird)“。
- **明示**：床高是输入，床料存量只给组成和粒径，或只给平均粒径。存量总质量是否为输入、是否由床高推出，**原文此处未说明**。

## 2. Hamel §2.2–2.3（PDF 17 右 – 20 左，S.15–20）

### 2.1 衡算对象（S.15）

- 物种选取 **明示**：„alle im Modell dem Reaktor zugeführten, bei Pyrolyseprozessen freigesetzten Stoffe sowie alle durch chemische Reaktionen zusätzlich entstehenden Stoffe zu erfassen“。所以凡是**进料**的物种都要衡算，与它是否参与反应无关。N₂、Ar 等入选气体按这一条判断。原文没有点名 N₂ 或 Ar，所以这些具体物种是否入选属于**可推导**，取决于进料组成。
- 两相计数 **明示**：„sind die gasförmigen Spezies, im Gegensatz zu Feststoffen, je Zelle in beiden Phasen zu bilanzieren“；气泡相无固体，固体只在 Suspension 中衡算。
- 固体 **明示**：沿用 Dersch 的焦炭 10 粒级和 Wirsum 的任意粒级扩展，„mehrere feste Brennstoffe, als auch zusätzlich andere **aktive** Feststoffe, wie z.B. Kalkstein“ 可带粒径分布一起衡算。
- 能量 **明示**：每格只有一条总能量衡算，与相数无关；规定温度时可以不衡算能量。

### 2.2 式 (2.1)–(2.3)（S.15–16）

- (2.1)：$N_{Bil}=N_{Phs}\cdot N_{Gas}+\sum_{j=1}^{N_{Fst}}N_{dp,j}+1$；(2.2) 为不衡算能量时，去掉末项 $+1$。
- 符号：$N_{Phs}$ 为每个衡算空间的相数；$N_{Gas}$ 为 „Anzahl der verschiedenen bilanzierten gasförmigen Substanzen“；$N_{Fst}$ 为固体种类数；$N_{dp,j}$ 为各固体的粒级数。都是无量纲计数。
- (2.3)：$N_{Ges}=N_Z\cdot N_{Bil}$，并写明 „Da für alle Zellen N_Z dieselben Größen bilanziert werden“。
- **明示**：每格变量数相同，每个入选气体在两相中各计一个变量。
- **可推导**：在原文的计数中，入选气体在每格每相都有一个变量，惰性气体也包括在内。$N_{Fst}$ 求和是否包括惰性床料，原文没有直接说明：§2.2 只写到“aktive Feststoffe”，Bild 2.2 则把“aktive Feststoffe”与“inertes Bettmaterial”的粒级数分开列出。见 Q5。
- **原文未说明**：实现是否必须为每个计数项保留独立未知量，或允许用守恒关系消元后再代回；是否允许跨单元改变变量集合（“dieselben Größen”只描述原文结构）。

### 2.3 式 (2.4)–(2.6)（S.16–17）

- (2.4) Suspension：$0=\dot N_{zu,d,j,i}+\dot N_{rez,d,j,i}+\dot N_{d,j,i+1}+\dot N_{r,d,j,i}-\dot N_{d,j,i}-\dot N_{ex,bd,j,i}$
- (2.5) Blase：$0=\dot N_{zu,b,j,i}+\dot N_{rez,b,j,i}+\dot N_{b,j,i+1}+\dot N_{r,b,j,i}-\dot N_{b,j,i}+\dot N_{ex,bd,j,i}$
- 单位按符号表 PDF 7 右：全部为 mol/s。索引 i+1 是下方单元，i−1 是上方单元：$\dot N_{d,j,i}$ 是从格 i 进入格 i−1 的物流。
- **明示**：化学源项 $\dot N_r$ 只是方程中的一项。原文没有“无化学源时可以不衡算”的说法；按 2.1 节，进料物种都必须衡算。
- (2.6) 固体粒级 k、种类 j、格 i：
  $0=\dot m_{zu,j,k,i}+\dot m_{rez,j,k,i}-\dot m_{aus,j,k,i}-\dot m_{auf,j,k,i}-\dot m_{ab,j,k,i}+\dot m_{auf,j,i+1}+\dot m_{ab,j,k,i-1}+\dot m_{r,j,k,i}+\dot m_{\leftarrow,j,k,i}-\dot m_{\rightarrow,j,k,i}$
  - **印刷注记**：第二行 $\dot m_{auf,j,i+1}$ 漏印下标 k，而 S.18 的定义写作 $\dot m_{auf,j,k,i+1}$。按定义理解，不改原式。
  - 单位：kg/s（符号表 PDF 7 左）。$\dot m_{rez}$ 为 „in den Bilanzraum i eintretender rezirkulierter Stoffstrom“，即非相邻连接；$\dot m_{aus}$ 为 „aus dem Bilanzraum i und aus dem System austretender“，即排出系统的部分，例如排灰。
  - **明示**：固体方程包含上下行回混，不含相间交换项（S.17）。

### 2.4 式 (2.7)–(2.8)（S.19）

- (2.7)：$0=\dot H_{zu,i}+\dot H_{rez,i}+\dot H_{auf,i+1}+\dot H_{ab,i-1}-\dot H_{auf,i}-\dot H_{ab,i}-\dot H_{aus,i}-\dot Q_{W,i}-\dot Q_{WÜ,i}$，单位 W。
- (2.8)（引 Wirsum 1998）：$\dot H_i=\sum_{l=1}^{N_{phs}}\sum_{j=1}^{N_{Gas}}\dot N_{l,j,i}\cdot\hbar_{l,j}+\sum_{j=1}^{N_{Fst}}\sum_{k=1}^{N_{dp,j}}\dot m_{j,k,i}\cdot\hbar_{j,k}+\dot m_s\cdot\hbar_s$
  - 原文随后只写一句：„Die Energieströme der **aktiven** Gase und Feststoffe beinhalten die Standardbildungsenthalpie.“
  - **原文未说明**：$\dot m_s$、$\hbar_s$ 的含义。S.19 正文和符号表 PDF 6–9 中都没有定义。这一项在固体求和之外单列，又排除在“aktive”之外，**可推导**为非活性固体（惰性床料）携带的焓流。但“s”代表什么、是否分粒级、它的质量流从哪里来，原文均未说明。
  - **可推导**：惰性固体即使不作为方程 (2.6) 的变量，也通过 $\dot m_s\hbar_s$ 参与能量衡算。

### 2.5 §2.3 与式 (2.9)（S.20）

- 求解器沿用 Wozny (1983) 的 Newton-Raphson。一维排列给出 „blocktridiagonale Struktur der Funktionalmatrix“。非相邻连接（例如 „Feststoffrezirkulation aus dem Zyklon zurück in die Wirbelschicht“）会产生副对角线外的元素。
- (2.9)：$\Delta\underline x^{\nu}=-\left(\frac{\partial F}{\partial x}\right)^{\nu}\underline F^{\nu}$，$\underline x^{\nu+1}=\underline x^{\nu}+\Delta\underline x^{\nu}$。印刷式中，雅可比项带上标 ν，并有双下划线，表示矩阵。原式写的就是这个矩阵（未写逆），按通常读法应为逆矩阵，**原文未写出**。
- 阻尼：„findet … ebenfalls die von Wirsum (1998) verwendete „gedämpfte“ Variante des Newton-Verfahrens Anwendung“，细节见 Wirsum。
- **未说明**：变量变换（对数、幂等）、列尺度、行权重、外层松弛、跨轮滞后。§2.3 全文都没有提到。

## 3. Hamel 第 3、4 章（只摘与外层反馈、惰性衡算、释放次序直接相关的内容）

- 第 3 章导言（PDF 20 右，S.21）**明示**：流动模型给出 „die auf- und abwärtsgerichteten Gas- und Feststoffströme, den Lückengrad, die Verweilzeiten … und den Stoffaustausch“，并为传热、干燥热解以及非均相和固体催化反应的速率提供边界条件。这说明温度和物流会通过流动模型反馈到其后的各个子模型（呼应 S.12）。
- 第 3–4 章 OCR 检索（PDF 20–46，关键词 inert / Inertmaterial / Bettmaterial / Inventar / Wirbelbetthöhe）**未发现**惰性料衡算协调的方程或算法。第 4 章导言（PDF 35，S.50–51）只给出干燥热解模型的假设，没有提到外层反馈的取值方式。
- 其余与 T52 相关的第 3–4 章原式（u_mf、气泡、相间交换、夹带、释放分布），按任务卡在冻结后索引已审答卷，不在此重抄。

## 4. Hamel Bild 7.7–7.8 与 S.132–135（PDF 76–77）

- Bild 7.7（S.132）照录：自下而上为 „Wirbelschicht“（灰色分格）、锥段、„Freiraum“（白色分格），顶部出口接 „Zyklon“，再由 „Feststoffrückführung“ 回到床底附近。图例为 Produktgas（双线箭头）、Brennstoff（虚线方块箭头）、Vergasungsmittel（单线箭头）。参数：Betriebsdruck 0,5–1,0 MPa；Reaktordurchmesser 0,15 m / 0,25 m；Durchsatz ≈ 25–75 kg Brennstoff/h；Vergasungsmittel Luft/Dampf。
  - 放大目视计数：床层灰格约 8 格，床顶标有 ∇；自由空间的直筒段与锥段合计约 7 格。分格线印刷较细，以上计数**仅供辨认**，不作为网格的原文依据。
  - 进口位置（目视）：燃料箭头进入最下一格的右侧；一次气化剂由底部左侧进入；二次气化剂箭头位于锥段起点附近的左侧；回料管进入床底附近，具体格号无法从图上确认。
- S.133 **明示**：旋风器尺寸未知，„im Simulationsmodell mit zwei Zellen gemäß (Bild 7.7) angenommen“。
- Tab. 7.2（S.133）：Nr. 1 为 Rhein. Braunk.，0,5 MPa，ṁ_B 46,9 kg/h，Primärluft 51,8 m³(V_N)/h，Sekundärluft 30,1 m³(V_N)/h，Dampf 6,8 kg/h，λ_O2 0,33，**Rezirkulation „Nein“**；Asche (wf) 4,3 Gew.-%。Nr. 1 不回料，而 Bild 7.7 画出了回料管：图是装置示意，不代表每个工况都回料。
- S.135 释放与耗氧次序 **明示**：„Der zugeführte Dampf wird dabei in allen Fällen mit der Primärluft über den Düsenboden zugeführt. Im Freiraum oberhalb des Wirbelbettes wird zur Nachvergasung Sekundärluft eingedüst.“ „Die Brennstoffzufuhr, unmittelbar über dem Düsenboden, und die damit einhergehende Trocknung und Pyrolyse sowie die Luftzufuhr führen … zunächst zu einem Anstieg der CO₂- und H₂O-Konzentration. Eine Freisetzung von Pyrolyseprodukten wird jedoch … noch in den folgenden Zellen berechnet. Der Sauerstoff ist bereits in der zweiten Zelle verzehrt“。
  - 这段描述的是 Hamel 的计算结果，属于定性次序：燃料从紧贴布风板的位置进入，干燥和热解从第一格开始，并延续到其后各格；O₂ 在第二格耗尽。这里的“zweite Zelle”按自下而上计数，属于**可推导**。原文**没有**说明这是网格要求或判据。按任务卡，不从 Bild 7.8 的曲线反推参数。Bild 7.8 只确认图题与坐标轴（归一化高度 ξ；湿基 mol/mol；温度 K），未读曲线数值。

## 5. Wirsum（PDF 17 右；PDF 20 右 – 21，S.15、S.21–23）

### 5.1 S.15（PDF 17 右）：只核相关语境

- „Da zur Berechnung einzelner Prozesse in der Regel der Temperaturverlauf und andere wesentliche Größen benötigt werden, muß zwischen Vorabrechnung und Zellenmodell iterativ ein Abgleich erfolgen.“ 这句与 Hamel S.12 的外层描述一致，但同样**没有**给出松弛、滞后或判据。
- §2.3.1：所选物种是 „den minimalen, zur vollständigen Beschreibung des Reaktionsgeschehens gerade notwendigen Satz von Bilanzvariablen“。两相时，每个气体物种 „in beiden Phasen gleichzeitig vorhanden“，且相间交换“jedes gasförmigen Stoffs”。这些只作语境核查，不扩展为新的闭合依据。

### 5.2 S.21（PDF 20 右）

- (2.14)：$\dot H_i=\sum_{k=1}^{N_{Phs}}\sum_{j=1}^{N_{Gas}}\dot n_{k,j,i}\hbar_{k,j}+\sum_{j=1}^{N_{Fst}}\sum_{l=1}^{N_{dp,j}}\dot m_{j,l,i}\hbar_{j,l}+\dot m_s\hbar_s$。与 Hamel (2.8) 同构，Hamel 的相下标为 l、粒级为 k，Wirsum 相反。随后同样只写 „im Falle der aktiven Gase und Feststoffe auch die Standardbildungsenthalpie“。本页也没有定义 $\dot m_s$。
- §2.3.3 开头：Wozny 算法 „speziell auf Systeme mit blocktridiagonalen Funktionalmatritzen angepaßt“。

### 5.3 S.22（PDF 21 左）

- (2.15)–(2.21)：$\mathbf F(\mathbf x)=\vec 0$；按泰勒展开取一阶项，得到 $\mathbf F'(\mathbf x_0)\Delta\mathbf x=-\mathbf F(\mathbf x_0)$，即 (2.21)。
- (2.22)：$\mathbf x^{(\nu+1)}=\mathbf x^{(\nu)}+\delta\mathbf x^{(\nu)}$。这一式用小写 δ，与 S.23 步骤中的 Δ 不同。

### 5.4 S.23（PDF 21 右）

- (2.23)，**非严格下降**：„Eine Newton-Iterierte x^(ν+1) wird erst dann akzeptiert, wenn für die Euklidische Norm des Funktionsvektors gilt: $\|\mathbf F^{(\nu+1)}\|_2\le\|\mathbf F^{(\nu)}\|_2$“。
- 算法步骤照录：
  1. 选初值 $\mathbf x_0$，令 $\nu=0$。
  2. „Aufstellen des Funktionsvektors $\mathbf F(\mathbf x^{(\nu)})$ und der Funktionalmatrix $\mathbf F'(\mathbf x_0)$“。**印刷下标**：矩阵写作 $\mathbf x_0$，函数向量写作 $\mathbf x^{(\nu)}$，两者不一致。
  3. 解 (2.21) 得到 $\Delta\mathbf x^{(\nu+1)}$。
  4. **严格下降**：$j\overset{\text{def}}{=}\min\{i\mid i\ge0,\ \|\mathbf F(\mathbf x^{(\nu)}+\tfrac1{2^i}\Delta\mathbf x^{(\nu+1)})\|_2<\|\mathbf F(\mathbf x^{(\nu)})\|_2\}$。二分索引为 i（从 0 开始），选中的是 j。
  5. $\mathbf x^{(\nu+1)}=\mathbf x^{(\nu)}+\Delta\mathbf x^{(\nu+1)}/2^j$。
  6. 从第 2 步开始重复。
- 停机：„Im Simulationsmodell wird die Lösungsbedingung … durch Abbruchbedingungen … ersetzt. **Mögliche** Abbruchbedingungen sind:“ ① $\nu\ge\nu_{max}$；② $\|\mathbf x^{(\nu+1)}-\mathbf x^{(\nu)}\|\le\delta,\ \delta>0$；③ $\|\mathbf F(\mathbf x^{(\nu+1)})\|\le\epsilon,\ \epsilon>0$。
  - **原文未说明**：三项条件如何组合（取或、取与、还是任选其一）；$\nu_{max}$、δ、ε 的数值；②③ 使用哪种范数（未标下标，而 (2.23) 和第 4 步明确写 2-范数）；第 4 步若找不到满足条件的 i，应如何处理。
- (2.23) 用 ≤，第 4 步用 <，两处不一致，如实并列。
- 上述规则只针对**单元方程组的牛顿迭代**，即内层。S.21–23 没有关于 Vorabrechnung 与 Zellenmodell 外层更新的任何规则，不得外推。
- 本页末段：方程通常只依赖本格和相邻格的变量，例外是存在非相邻物流或能量流的单元。

## 6. 越界接触登记（不作证据）

- Wirsum PDF 19 的 OCR 文本（约 S.19–20，§2.3.2.2）有 „Bilanziert werden nur sogenannte „aktive“ Feststoffe, also solche Stoffe, welche an Umsatzreaktionen beteiligt sind“ 一句。它可能直接关系到惰性床料是否设变量，但该页**不在任务卡点名的 Wirsum 范围内**，也未核对扫描图。本卡不作证据，是否授权查阅请总司令决定。
- Wirsum PDF 17 左（S.14 Bild 2.1，三层结构图）与 PDF 20 左（S.20，式 2.13）：曾看到图像或 OCR，不作证据。

## 7. 冻结时的初步判断表（待答卷 Q5 正式上报）

| 判断 | 标注 | 依据 |
|---|---|---|
| 外层返回不经过配置和初值 | 明示（图） | Bild 2.2：外层判定框 nein → Ⓐ |
| 外层逻辑上重新进入流动、干燥热解和惰性协调 | 明示（图、文） | Bild 2.2；S.12 „erneut die Vorabrechnung“ |
| 外层每次重算全部系数 | 未说明 | 只说明要重新执行，没有字段级规定 |
| 内层每次迭代重新进入反应速率和传热计算 | 明示（图） | Bild 2.2 内层回路接到 Umsätze 框之前 |
| 惰性料协调属于预计算，在单元模型之外 | 明示（图） | Bild 2.2 |
| 惰性料协调的方程、输入和输出 | 未说明 | 检索范围见 1.2 节 |
| 惰性床料在能量方程中以 $\dot m_s\hbar_s$ 出现 | 可推导；符号未定义 | (2.8)；符号表 PDF 6–9 |
| 进料惰性气体（N₂、Ar）须衡算，两相各计一次 | 可推导 | S.15 的选取原则；(2.1) |
| 无反应即可移出内层 | 未说明（与 S.15 的计数原则存在张力） | (2.1)、(2.4)、(2.5) |
| 实现必须为每个计数项保留独立未知量 | 未说明 | (2.1)–(2.3) 只给出计数 |
| 外层欠松弛因子 | 原文空白 | Hamel S.12、S.14、S.20；Wirsum S.15、S.21–23 |
| 跨轮滞后哪些量 | 原文空白 | 同上 |
| 全气体对数或 O₂ 幂坐标变换 | 原文空白 | Hamel §2.3、Wirsum S.21–23 |
| N₂、Ar 移出内层消元 | 原文空白 | 同上 |
| 内层接受准则 | 明示，但 ≤ 与 < 不一致 | Wirsum (2.23)、第 4 步 |
| 内层停机的组合、阈值和范数 | 未说明（原文写“mögliche”） | Wirsum S.23 |
| 牛顿矩阵每步更新还是固定在 $\mathbf x_0$ | 印刷不一致，原文未裁定 | Wirsum S.23 第 2 步；Hamel (2.9) 写 $(\partial F/\partial x)^\nu$ |
