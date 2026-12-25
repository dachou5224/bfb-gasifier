# T53 原页摘录（冻结稿）

- 任务卡：[T53](../../docs/tasks/T53-bed-bottom-transport-energy.md)，阶段 A 第 1 步
- 执行者：cursor（主执行者）；**全新会话**
- 日期：2026-12-25；基线 `b8813fd`（PR #230 合并后的 `origin/main`），执行分支 `task/T53-bed-bottom-audit`
- 冻结前接触的材料：`docs/CHARTER.md`、`AGENTS.md`、`hamel-source-check` skill、T53 任务卡、`docs/STATUS.md` 顶部摘要与 T52/T53 两行（其中含 T52 结论的摘要文字）、`refs/hamel/index.json`、`refs/hamel/pages/` 页面图像（OCR 文本只用于检索定位）。
- 冻结前**未打开**：`docs/adr/` 任何文件、`hamel/` 任何代码、`refs/hamel/answers/` 既有答卷、T52 报告与历史报告、归档代码。
- 口径：只记页面图像上直接可见的内容。公式、上下标以图像为准；“原文空白”只说明这些页面没有写什么，不作解释。冻结后本文件不再改写，笔误在答卷的更正小节登记。

页码写作“PDF 页 左/右 · 印刷页”。

---

## E1　Bild 2.1、§2.1、Bild 2.2：程序结构与外层时序

### E1.1 Bild 2.1（PDF 15 右 · S. 11）

- 图题：„Beispiel für die Formulierung der Bilanzgleichungen einer Zelle in der Wirbelschicht“。
- 图中左侧反应器示意：格号自上而下为 `i-1`、`Zelle i`、`Zelle i+1`。
- 单格示意中的固体箭头：„Feststoffstrom zu Zelle i-1“（向上离开）、„Feststoffstrom aus Zelle i-1“（向下进入）、„Feststoffstrom aus Zelle i+1“（向上进入）、„Feststoffstrom zu Zelle i+1“（向下离开）、„Feststoffrezirkulationsstrom“、„Feststofffeedstrom“（进入）、„Feststoffentnahmestrom“（离开）；另有 „Wärmeabfuhr“。
- 固体只画在 „Suspension“ 一侧；„Blase“ 一侧只有 „Gas“。

### E1.2 §2.1 正文（PDF 15 右 · S. 11 至 PDF 16 左 · S. 12）

- 三个主模块：„Konfiguration“、„Vorabrechnung“、„Zellenmodell“（„in Bild 2.2 dargestellten“）。
- Vorabrechnung 的内容：„Hierzu zählen insbesondere die Berechnung der Strömungsmechanik, von Segregationserscheinungen und der Trocknung und Pyrolyse des Brennstoffs.“
- „Nachdem mit Hilfe des strömungsmechanischen Modells die auf- und abwärts gerichteten Gas- und Feststoffströme, die Porosität, der Stoffaustausch und die Verweilzeiten von Gas und Feststoff berechnet wurden, kann, unter der Annahme, dass der eingebrachte Brennstoff an der berechneten Feststoffvermischung teilnimmt, die Freisetzung von Wasser und Pyrolyseprodukten in Abhängigkeit der Reaktorhöhe bestimmt werden.“
- „… die jeder Zelle zugeführten Anteile der Pyrolyseprodukte und die Zu- und Abfuhrströme von Feststoff in jeder Zelle entsprechend des strömungsmechanischen Modells zugeordnet.“
- 外层：„Da die berechneten Zellentemperaturen und Stoffströme eine Rückwirkung auf die strömungsmechanischen Vorgänge und den Trocknungs- und Pyrolyseverlauf des Brennstoffs im Reaktor haben, wird über eine zweite Iterationsschleife mit der Lösung des Zellenmodells erneut die „Vorabrechnung“ durchgeführt. Auf diese Weise werden die „Vorabrechnung“ und das „Zellenmodell“ abgeglichen, bis die Konvergenzkriterien erfüllt sind (siehe Bild 2.2).“

### E1.3 Tabelle 2.1、2.2 示意图（PDF 16 右 · S. 13）

- Tab. 2.1 列项：„Position und Anzahl der: Brennstoffzufuhrstellen, Vergasungsmittelzufuhrstellen, Ascheabzugstellen“；„Lage der Feststoff- und Gasrückführungen“；„Wärmedurchgangskoeffizient der Reaktorwand“。示意图中燃料进口标高 `h_B`、二次风 `h_VM2`，底部有向左的排出箭头。
- Tab. 2.2 列项含 „Zusammensetzung und Partikelgrößenverteilung des Feststoffinventars oder Angabe eines mittleren Partikeldurchmessers des Feststoffinventars“；„Wirbelbetthöhe (Wird als Eingabeparameter verwendet …)“。示意图：`VM_1` 自底部向上进入；燃料 `ṁ_B, x_i(d_P,B,i), W, A, F` 自侧面进入底段。

### E1.4 Bild 2.2（PDF 17 左 · S. 14）

- 图题：„Programmstruktur des Simulationsmodells“。
- Konfiguration 框：初始化列项分列 „Anzahl der Partikelgrößenklassen aller bilanzierten aktiven Feststoffe“ 与 „Anzahl der Partikelgrößenklassen des inerten Bettmaterials“；„Belegung der Startwerte aller Bilanzvariablen a) Generierung … b) Verwendung von Ergebnissen vorangegangener Simulationen“；其后为连接点 Ⓐ。
- Vorabrechnung 框（Ⓐ 之后，自上而下三框）：„Strömungsmechanik (s. Kap. 4)“ → „Trocknung und Pyrolyse des Brennstoffs (s. Kap. 5)“ → „Abgleich der Inertmaterialbilanz“ → Ⓑ。
- Zellenmodell 框（Ⓑ 之后）：„Berechnung der Umsätze aller chemischen Reaktionen (s. Kap. 6)“ → „Berechnung der Wärmeübertragung“ → „Formulierung der Bilanzgleichungen aller Zellen“（列项：气体两相物料、„Feststoffmassenstrombilanz aller Feststoffe und Partikelgrößenklassen“、„Energiestrombilanz“）→ „Newton-Raphson-Iteration“ → 判断 „Lösung für alle Bilanzgleichungen gefunden?“，„nein“ 回到 Zellenmodell 框顶部。
- 外层判断：„Abgleich zwischen Vorabrechnung und Zellenmodell“，„nein“ → Ⓐ，„ja“ → 输出。
- 图中所注章号（Kap. 4、5、6）与正文实际章号（流动第 3 章、热解第 4 章、反应第 5 章）不一致，照录。

**E1 原文空白**：这些页面没有给出“Abgleich der Inertmaterialbilanz”的方程或对象；没有给出外层“Abgleich”的判据；没有逐字段说明重新进入 Vorabrechnung 时用哪一轮的哪些量，只有“mit der Lösung des Zellenmodells”一句；没有说明欠松弛、滞后或冻结哪些量。

---

## E2　§2.2 起始（PDF 17 右 · S. 15）

- „… zur Beschreibung von durchströmten Reaktoren unter Berücksichtigung von interner Feststoffzirkulation …“
- „Bei der Modellierung wird davon ausgegangen, dass die Blasenphase als feststofffrei betrachtet werden kann. Das heißt, dass innerhalb der Blase nur die gasförmigen Substanzen bilanziert werden, während in der Suspensionsphase sowohl Gase als auch Feststoffe berücksichtigt werden.“
- „Die Energiebilanz wird jeweils für den gesamten Bilanzraum formuliert, unabhängig davon, ob im Modell eine oder zwei Phasen berücksichtigt werden.“
- 式 2.1：`N_Bil = N_Phs · N_Gas + Σ_{j=1}^{N_Fst} N_dp,j + 1`；式 2.2 为不计能量时去掉 `+1`。`N_Fst` = „Anzahl der verschiedenen bilanzierten Feststoffsorten j“，`N_dp,j` = „Anzahl der Partikelgrößenklassen jeder Feststoffsorte j“。
- 页面上式 2.1 只计已衡算固体种类的粒级数与一个能量量；惰性床料是否计入 `N_Fst`，本页未写。

---

## E3　§2.2.2 固体物料衡算（PDF 18 右 · S. 17；PDF 19 左 · S. 18）

### E3.1 正文（PDF 18 右 · S. 17）

- „Das Simulationsprogramm erlaubt die Integration einer beliebigen Anzahl verschiedener aktiver Feststoffarten, die an chemischen Umsatzreaktionen beteiligt sind, in das Bilanzierungsschema. Für jede Feststoffart kann wiederum jeweils eine diskrete Partikelgrößenverteilung berücksichtigt werden.“
- „… mit dem Unterschied, dass bei der Feststoffbilanzierung auch Rückvermischungsströme zwischen benachbarten Zellen berücksichtigt werden und der Stoffaustauschterm zwischen Blase und Suspension aufgrund der Annahme feststofffreier Blasen entfällt (Bild 2.4).“
- „Ferner steht der Index k bei den Feststoffen für die verschiedenen Partikelgrößenklassen der Feststoffart j.“

### E3.2 式 2.6（PDF 18 右 · S. 17，按图像）

```
0 = ṁ_zu,j,k,i + ṁ_rez,j,k,i − ṁ_aus,j,k,i − ṁ_auf,j,k,i − ṁ_ab,j,k,i
    + ṁ_auf,j,i+1 + ṁ_ab,j,k,i−1 + ṁ_r,j,k,i + ṁ_←,j,k,i − ṁ_→,j,k,i        (2.6)
```

- 排印：式中第二行印作 `ṁ_auf,j,i+1`，**无粒级下标 k**；同页之后的符号表写作 `ṁ_auf,j,k,i+1`（见 E3.3）。照录两处。
- 单位：页面未注单位（符号为质量流 `ṁ`）。

### E3.3 式 2.6 符号表（PDF 19 左 · S. 18，按图像）

| 符号 | 原文 |
|---|---|
| `ṁ_zu,j,k,i` | „dem Bilanzraum i von außen zugeführter Stoffstrom der Partikelklasse k der Feststoffsorte j“ |
| `ṁ_aus,j,k,i` | „aus dem Bilanzraum i und aus dem System austretender Stoffstrom …“ |
| `ṁ_rez,j,k,i` | „in den Bilanzraum i eintretender rezirkulierter Stoffstrom …“ |
| `ṁ_auf,j,k,i` | „Aufwärtsgerichteter Stoffstrom der Partikelklasse k der Feststoffsorte j im Bilanzraum i“ |
| `ṁ_ab,j,k,i` | „Abwärtsgerichteter Stoffstrom … im Bilanzraum i“ |
| `ṁ_auf,j,k,i+1` | „Aufwärtsgerichteter Stoffstrom … im Bilanzraum i+1“ |
| `ṁ_ab,j,k,i−1` | „Abwärtsgerichteter Stoffstrom … im Bilanzraum i-1“ |
| `ṁ_r,j,k,i` | „Quelle-/Senke … durch chemische Reaktion“ |
| `ṁ_←,j,k,i` | „Stoffstrom in die Partikelklasse k … aus einer größeren oder kleineren Partikelklasse durch Schrumpfung oder Wachstum“ |
| `ṁ_→,j,k,i` | „Stoffstrom aus der Partikelklasse k … in eine größere oder kleinere Partikelklasse“ |

### E3.4 Bild 2.4（PDF 19 左 · S. 18）

- 图题：„Bilanzierung der Stoffströme einer Partikelgrößenklasse k der Feststoffsorte j im Bilanzraum i des Zellenmodells.“
- 三个框均为 „Suspensionsphase“：上 „Zelle i-1“、中 „Zelle i“、下 „Zelle i+1“。
- 上界面：`ṁ_auf,j,k,i` 由 Zelle i 向上进入 Zelle i-1；`ṁ_ab,j,k,i-1` 由 Zelle i-1 向下进入 Zelle i。
- 下界面：`ṁ_auf,j,k,i+1` 由 Zelle i+1 向上进入 Zelle i；`ṁ_ab,j,k,i` 由 Zelle i 向下进入 Zelle i+1。
- 侧向：`ṁ_zu,j,k,i`（左，进入）、`ṁ_rez,j,k,i`（右，进入）、`ṁ_aus,j,k,i`（右，离开）；格内 `ṁ_r,j,k,i`、`ṁ_←,j,k,i`、`ṁ_→,j,k,i`。

**E3 原文关系（页面直接可读）**：格号自上而下增大（E1.1、Bild 2.3、Bild 2.4 一致）。每个界面有两股同种同粒级的固体流：下格的 `auf` 与上格的 `ab`；同一股流在流出格记为负、在流入格记为正，下标均为流出格号。式 2.6 逐 (j, k, i) 成立；粒级迁移只以 `ṁ_←`、`ṁ_→` 两项写出。

**E3 原文空白**：
1. 这些页面没有 `ṁ_auf`、`ṁ_ab` 的计算式，也没有说明它们由单格存量、流动量还是其它量决定。
2. 没有写最底格（无下邻格）和床顶格（上邻为自由空间）的边界项取值。
3. 没有给出 `ṁ_←` 与 `ṁ_→` 的配对关系式（例如一粒级的 `→` 是否等于相邻粒级的 `←`），也没有给出收缩的计算式。
4. 没有逐 j 求和到“整体固体”的式子；惰性床料、灰、燃料是否作为 j 写入式 2.6，页面只写“aktiver Feststoffarten, die an chemischen Umsatzreaktionen beteiligt sind”，未列种类。
5. `ṁ_zu`、`ṁ_aus` 的落格位置与份额未写；“aus dem System austretend”未指明对应排灰还是其它出口。

---

## E4　§2.2.3 能量衡算（PDF 19 右 · S. 19；PDF 20 左 · S. 20）

### E4.1 正文与式 2.7（PDF 19 右 · S. 19，按图像）

- „Die Transportmechanismen für die Energie in eine Zelle sind zu- und abgeführte Stoffströme, Energieumwandlung durch chemische Reaktionen und Wärmeleitung durch die Reaktorwand.“
- „Die Bilanzierung der Energieströme erfolgt dabei unabhängig von der Anzahl der Phasen jeweils für die gesamte Zelle (Bild 2.5).“

```
0 = Ḣ_zu,i + Ḣ_rez,i + Ḣ_auf,i+1 + Ḣ_ab,i−1 − Ḣ_auf,i − Ḣ_ab,i − Ḣ_aus,i − Q̇_W,i − Q̇_WÜ,i      (2.7)
```

### E4.2 式 2.7 符号表（PDF 19 右 · S. 19）

| 符号 | 原文 |
|---|---|
| `Ḣ_zu,i` | „durch Gase und Feststoffe dem Bilanzraum i von außen zugeführte Energie“ |
| `Ḣ_rez,i` | „Energiestrom in den Bilanzraum i durch Rezirkulation von Gasen und Feststoffen aus anderen Bilanzräumen“ |
| `Ḣ_auf,i+1` | „Energiestrom in den Bilanzraum i durch Gas- und Feststoffströme aus der Zelle i+1“ |
| `Ḣ_ab,i−1` | „Energiestrom in den Bilanzraum i durch Gas- und Feststoffströme aus der Zelle i-1“ |
| `Ḣ_auf,i` | „Energiestrom in die Zelle i-1 durch aus der Zelle i austretende Gas- und Feststoffströme“ |
| `Ḣ_ab,i` | „Energiestrom in die Zelle i+1 durch aus der Zelle i austretende Gas- und Feststoffströme“ |
| `Ḣ_aus,i` | „durch Gas- und Feststoffströme aus dem Bilanzsystem austretender Energiestrom“ |
| `Q̇_W,i` | „durch Wärmeaustausch durch die Reaktorwand auftretender Energiestrom“ |
| `Q̇_WÜ,i` | „durch Wärmeaustausch mit Wärmeübertragerflächen im Reaktor auftretender Energiestrom“ |

### E4.3 式 2.8（PDF 19 右 · S. 19，按图像）

- „Bei der Formulierung der Energiebilanz werden potentielle und kinetische Energien vernachlässigt. Die an Stoffströme gebundenen Energieströme setzen sich wie folgt zusammen (Wirsum 1998):“

```
Ḣ_i = Σ_{l=1}^{N_phs} Σ_{j=1}^{N_Gas} Ṅ_l,j,i · ħ_l,j  +  Σ_{j=1}^{N_Fst} Σ_{k=1}^{N_dp,j} ṁ_j,k,i · ħ_j,k  +  ṁ_s · ħ_s      (2.8)
```

- „Die Energieströme der aktiven Gase und Feststoffe beinhalten die Standardbildungsenthalpie.“
- 页面所印下标：`ħ_l,j`、`ħ_j,k` 无格号 i；末项 `ṁ_s · ħ_s` 无格号 i，也无 j、k。

### E4.4 Bild 2.5（PDF 20 左 · S. 20）

- 图题：„Bilanzierung der Energieströme am Bilanzraum i des Zellenmodells.“
- 虚线控制体包住同一格的 „Suspensionsphase“ 与 „Blasenphase“ 两相。
- 上界面：`Ḣ_auf,i` 向上离开；`Ḣ_ab,i-1` 向下进入。下界面：`Ḣ_auf,i+1` 向上进入；`Ḣ_ab,i` 向下离开。左侧进入 `Ḣ_zu,i`、`Ḣ_rez,i`；右侧离开 `Ḣ_aus,i`、`Q̇_W,i`、`Q̇_WÜ,i`。

### E4.5 相关的 §2.1 引言句（PDF 15 右 · S. 11）

- „… es ist lediglich ein Verlustwärmestrom an die Umgebung zu berücksichtigen.“；„Da es sich bei den für diese Arbeit verfügbaren Vergaserdaten um autotherme Betriebszustände ohne Wärmeeinkopplung handelt …, wird die vorgesehene Beschreibung der Wärmeübertragerflächen nicht benötigt und es werden hier lediglich Verlustwärmeströme an die Umgebung berechnet.“

**E4 原文关系（页面直接可读）**：能量按整格（两相合并）一行；界面能流与固体式 2.6 同向同号（流出格下标，流出负、流入正），但 `Ḣ_auf`、`Ḣ_ab` 包括“Gas- und Feststoffströme”。随物料带入的能量按式 2.8 是“流量 × 比焓”之和；反应热不单列一项，活性气体与固体的能流含标准生成焓。壁面换热 `Q̇_W,i` 与 `Q̇_WÜ,i` 另列，不随物料；本文工况只算向环境的散热。

**E4 原文空白**：
1. 式 2.8 中 `ħ` 按哪一温度取值（流出格温度、流入格温度或其它），页面未写；`ħ` 无格号。
2. 下标 `s` 页面未定义；`ṁ_s · ħ_s` 指何种物料、是否含生成焓，未写。
3. 惰性床料（或非“aktiv”的固体）的能流是否含生成焓、用何焓基准，未写。
4. `Q̇_W,i` 的计算式与壁面传热系数取法不在这些页面；`Ḣ_aus,i` 在床底对应哪股物料未写。
5. 式 2.8 的 `ṁ_j,k,i` 求和是否含燃料（未热解部分）、灰，未写。

---

## E5　§3.2.1 床面抛出（PDF 28 右 · S. 37；PDF 29 右 · S. 39；续 PDF 30 左 · S. 40）

### E5.1 小节起始（PDF 28 左 · S. 36）

- §3.2：„An der Wirbelschichtoberfläche wird durch zerplatzende Blasen Feststoff aus der Wirbelschicht in den Freiraum geschleudert. Ein Teil der Partikel wird mit dem Gasstrom aus dem Reaktor ausgetragen, während der Großteil der Feststoffs zurück in die Wirbelschicht fällt.“
- §3.2.1：„Zur quantitativen Bestimmung des Feststoffaustrags F_0 an der Wirbelschichtoberfläche …“

### E5.2 PDF 28 右 · S. 37（按图像）

- 式 3.52：`F_0,r = d̄_P · ρ_P · (1 − ε_mf) · 3·ε_b·u_b / d_b`；„Damit wird die gesamte durch den Roof-Mechanismus bedingte ausgeworfene, flächenbezogene Feststoffmasse zu:“
- 式 3.53：同式 3.52，以 `(1 − ε_d)` 代 `(1 − ε_mf)`（„ε_d > ε_mf“）。
- 式 3.54：`F_0,w = ζ_w · f_w · ε_b · u_b · ρ_P · (1 − ε_d)`；„Der flächen- und zeitbezogene Feststoffaustrag durch den Wake-Mechanismus wird nach Pemberton und Davidson (1986) durch … berechnet.“
- „Dabei ist ζ_w der Anteil des im Blasen-Wake befindlichen Feststoffs, der in den Freiraum geschleudert wird. Nach George und Grace (1981) beträgt dieser Anteil etwa 40 % des im Blasen-Wake befindlichen Feststoffs.“
- 页面未写 `F_0,w` 的单位；按“flächen- und zeitbezogen”，量纲为单位床面积单位时间的质量。

### E5.3 PDF 29 右 · S. 39（按图像）

- 式 3.61–3.63：合并概率 `P''`、`P''_k = (1 − P'')·P''_{k−1}`（Briens et al. 1988）。
- „Briens et al. (1988) trifft daraus die Annahme, dass bei Koaleszenz von k Blasen in Wirbelbettoberflächennähe Feststoff aus k-1 Blasen-Wakes in den Freiraum geschleudert wird.“
- 式 3.64：`F_0,w = ζ_w · f_w · ε_b · u_b · ρ_P · (1 − ε_d) · Σ_{k=2}^{n_B} (k − 1) · P''_k`。
- „Die maximale Anzahl … n_B kann zur Berechnung auf n_B = 5 beschränkt werden (Briens et al. 1988).“
- „Pemberton und Davidson (1986) nehmen nach George und Grace (1981) für den Volumenanteil des Blasen-Wakes an der Blase f_w = 0,25 an, sowie dass 40 % des sich im Blasen-Wake befindlichen Feststoffs durch den Wake-Mechanismus ausgeworfen werden ζ_w = 0,4.“
- „Milioli und Foster (1995) erreichen durch Einführen eines mit dem Verhältnis u_0/u_mf steigenden Produktes ζ_w f_w eine bessere Anpassung …“

### E5.4 续 PDF 30 左 · S. 40（按图像）

- 式 3.65：`f_w · ζ_w = 0,1`（`u_0/u_mf < 10`）；`= 0,5 · (1 − e^{(9,5 − u_0/u_mf)})`（`u_0/u_mf ≥ 10`）。
- 式 3.66：`F_0 = F_0,r + F_0,w`；式 3.67：`F_0 = ε_b · u_b · ρ_P · (1 − ε_d) · [3·d̄_P/d_b + (ζ_w·f_w − 3·d̄_P/d_b) · Σ_{k=2}^{n_B} (k−1)·P''_k]`。

### E5.5 第 3 章引言与 §3.1.2 起句（OCR 检索后按图像核对）

- 第 3 章引言（PDF 20 右 · S. 21）：„Es legt die auf- und abwärtsgerichteten Gas- und Feststoffströme, den Lückengrad, die Verweilzeiten von Gas und Feststoff im Reaktor und den Stoffaustausch zwischen verschiedenen Phasen fest.“
- §3.1.2 起句（PDF 21 右 · S. 23）：„Aufsteigende Blasen bewirken eine vertikale Durchmischung der Feststoffpartikel in der Wirbelschicht …“；同页列 Clift und Grace (1985) 气体输运第 4 项 „die Rückvermischung des Gases innerhalb der Suspensionsphase durch Feststoffzirkulation“。

**E5 原文关系（页面直接可读）**：`ζ_w` 是尾涡内固体中**被抛入自由空间**的份额；`f_w` 是尾涡体积占气泡的份额；式 3.54/3.64 给出的是**床面向自由空间**的单位面积抛出通量 `F_0,w`，不是床内格间的上行流。

**E5 原文空白**：
1. 在本稿核读的页面（PDF 20 右、28、29 右、30 左）中，没有床内逐格上行 `ṁ_auf` 或下行 `ṁ_ab` 的计算式；第 3 章引言只说流动模型“legt … fest”。对 §3.1（PDF 21–27）只做了 OCR 关键词检索（Feststoffstr、Feststoffaustausch、Feststofftransport、Durchmischung、Verweilzeit、Wake、aufwärts、abwärts），未逐页看图像；检索未命中床内固体流的计算式。
2. `F_0` 按粒级 k 或物种 j 的分配，这些页面未写（式中只出现 `d̄_P`、`ρ_P`）。
3. 尾涡携带量（`f_w` 部分）中未被抛出的 `1 − ζ_w` 去向，未写。

---

## E6　VTT 工况 1 的进料与配风位置（PDF 77 左 · S. 134，按图像）

- „Der zugeführte Dampf wird dabei in allen Fällen mit der Primärluft über den Düsenboden zugeführt. Im Freiraum oberhalb des Wirbelbettes wird zur Nachvergasung Sekundärluft eingedüst.“
- „Die Brennstoffzufuhr, unmittelbar über dem Düsenboden, und die damit einhergehende Trocknung und Pyrolyse sowie die Luftzufuhr führen … zunächst zu einem Anstieg der CO₂- und H₂O-Konzentration.“
- „Eine Freisetzung von Pyrolyseprodukten wird jedoch aufgrund der aufwärts gerichteten Bewegung des eingebrachten Brennstoffs, verbunden mit dem zeitlichen Ablauf der Pyrolyse, noch in den folgenden Zellen berechnet.“

**E6 原文空白**：进料具体标高与落格未给数值（“unmittelbar über dem Düsenboden”）；燃料“aufwärts gerichtete Bewegung”的计算式不在此页。

---

## 汇总：本界面在原页上的直接可见关系与空白

| 项 | 原页直接可见 | 原页未写 |
|---|---|---|
| 几何顺序 | 格号自上而下增大；`i+1` 在下（E1.1、E3.4、E4.4） | 床内格数、底格编号 |
| 上行一股 | `ṁ_auf,j,k,i+1` 自下格进入上格；下格记 `−ṁ_auf,j,k,i`（E3） | `ṁ_auf` 计算式、所用面积和存量 |
| 下行一股 | `ṁ_ab,j,k,i` 自上格进入下格；下格记 `+ṁ_ab,j,k,i−1`（E3） | `ṁ_ab` 计算式；是否由递推得到 |
| 物种与粒级 | 式 2.6 逐 j、k；粒级迁移 `ṁ_←`、`ṁ_→`（E3） | 求和到整体固体的式子；惰性料、灰、燃料是否为 j |
| 能量 | 整格一行；界面能流同向同号、含气固；物料能流 = 流量 × 比焓，含标准生成焓；`Q̇_W` 另列（E4） | `ħ` 取哪格温度；`s` 的定义；惰性料焓基准 |
| 床面抛出 | `F_0,w` 是向自由空间的单位面积通量，`ζ_w` 为尾涡固体被抛出份额（E5） | 床内上行/下行；`F_0` 的粒级分配 |
| 外层时序 | Ⓐ → 流动 → 干燥热解 → 惰性料协调 → Ⓑ；外层“mit der Lösung des Zellenmodells”重做 Vorabrechnung（E1） | 惰性料协调方程；字段级取哪一轮；松弛与滞后 |
