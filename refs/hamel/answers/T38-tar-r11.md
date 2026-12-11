# T38 原文看图复核答卷：焦油热解配比、R10/R11 动力学与 VTT 几何

| 字段 | 内容 |
| :--- | :--- |
| 任务编号 | `T38`（`docs/tasks/T38-tar-budget-r11-audit.md`） |
| 基线提交 | `7ef77bb`（分支 `task/T38-tar-budget-r11-audit`） |
| 读图与成文日期 | `2026-12-11` |
| 读图方式 | 执行会话通过视觉文件接口直接打开并查验以下 6 张 PDF 渲染页 PNG 栅格图像（非转写稿/文本层代读） |
| 审批状态 | **待总司令审批**（经目标所有者于 `2026-12-11` 因原执行端无法读图直接指示由本会话继续执行并一次性落盘本地待审交付，**尚未取得实施前总司令签字**；另按 `docs/CHARTER.md` §8 角色独立性要求，本会话先前参与过 T38 任务卡起草与修订，**不自审自批**，须由独立复核人 / 总司令另行审签） |
| 复用说明 | 增量复核；不重复抄写 T4 冻结转写、`refs/hamel/transcription/ch5_kinetics.md`、`refs/hamel/answers/T25d-serio.md`、`docs/research/tab54-serio-corella-units.md` 及 ADR 0010 / 0014 / 0015 / 0022 / 0059 已冻结内容。本卡未重查 R1–R4、R5–R9 或 Bild 7.8 曲线数字化。 |

## 0. 直接查验的 PDF 渲染页清单

| 渲染页路径 | 原始像素尺寸 | 对应书页（双页扫图） | 核查内容 |
| :--- | :--- | :--- | :--- |
| `refs/hamel/pages/057.png` | `3400×2288` | PDF 57 左 `S. 94` / 右 `S. 95` | §5.2.6 苯／萘代表物配比原则；式 (5.52)–(5.57) |
| `refs/hamel/pages/058.png` | `3400×2280` | PDF 58 左 `S. 96` / 右 `S. 97` | 式 (5.58)–(5.61)；合并重整说明句；床内相区选用句；Tabelle 5.4 |
| `refs/hamel/pages/041.png` | `3408×2271` | PDF 41 左 `S. 62` / 右 `S. 63` | §4.2.1.2 褐煤热解适用范围正文；式 (4.21) |
| `refs/hamel/pages/042.png` | `3438×2271` | PDF 42 左 `S. 64` / 右 `S. 65` | 式 (4.22)–(4.24)；Tabelle 4.3 拟合系数 |
| `refs/hamel/pages/076.png` | `3429×2271` | PDF 76 左 `S. 132` / 右 `S. 133` | §7.1.3 VTT 尺寸文字、Bild 7.7 网格示意、Tabelle 7.2 工况 1 参数 |
| `refs/hamel/pages/077.png` | `3429×2271` | PDF 77 左 `S. 134` / 右 `S. 135` | S. 134 进料与约 `60%` 一次风位置说明（未对右侧 Bild 7.8 曲线做数字化） |

---

## 1. §5.2.6 焦油代表物、R10/R11 化学计量与动力学（`PDF 57 右 – 58 右 / S. 95–97`）

### 1.1 `PDF 57 右 / S. 95`（`refs/hamel/pages/057.png`）

- **代表物选取与配比原则（原文摘录）**：
  > „Im Simulationsprogramm werden die Teere, die tatsächlich ein Gemisch aus zahlreichen höheren Kohlenwasserstoffen darstellen, durch zwei Substanzen repräsentiert. Das Verhältnis der zwei Teerrepräsentanten wird so eingestellt, dass das H/C-Verhältnis des Gesamtteers nachgebildet wird.“
  - 莱茵褐煤（Rheinische Braunkohle）选用 **Benzol（`C₆H₆`，摩尔 `H/C = 1.0`）** 与 **Naphtalin（`C₁₀H₈`，摩尔 `H/C = 0.8`）**（第 6 章褐煤摩尔 `H/C = 0,856`；生物质／木质燃料 `H/C ≈ 1,364` 则改用 `C₁₀H₈` + `C₁₆H₃₄`）。
  - 结合下文式 (4.24)“总焦油摩尔 `H/C` 等于原煤摩尔 `H/C`”，`n(C₆H₆) / n(C₁₀H₈)` 仅由燃料元素分析 `x_H / x_C` 唯一决定，与局部格温 `T` 和压力 `P` 无关。对 VTT 工况 1（`C = 63,8`、`H = 4,6 Gew.-% wf`），ADR 0015 第 4 项及 `hamel/pyrolysis/yields.py` 给出恒定热解摩尔比 `≈ 0.69948`，与三份存档一致。
- **化学计量式核对**（与 `hamel/kinetics/stoichiometry.py` 一致）：
  - **R10**：式 `(5.52)` `C₆H₆ + 3 O₂ → 6 CO + 3 H₂`；式 `(5.53)` `C₁₀H₈ + 5 O₂ → 10 CO + 4 H₂`；式 `(5.54)` `C₁₆H₃₄ + 8 O₂ → 16 CO + 17 H₂`。
  - **R11**：式 `(5.55)` `C₆H₆ + 9/2 H₂O → 9/2 CO + 9/2 H₂ + 3/2 CH₄`（耗水系数 **`4.5`**）；式 `(5.56)` `C₁₀H₈ + 23/3 H₂O → 23/3 CO + 7 H₂ + 7/3 CH₄`（耗水系数 **`23/3`**）；式 `(5.57)` `C₁₆H₃₄ + 21/2 H₂O → 21/2 CO + 33/2 H₂ + 11/2 CH₄`。

### 1.2 `PDF 58 左 / S. 96`（`refs/hamel/pages/058.png`）

- **R10 氧化动力学**：式 `(5.58)` `C_mH_n + (m/2) O₂ → m CO + (n/2) H₂`；式 `(5.59)` `R_{C_mH_n} = dC_{C_mH_n}/dt = -k₁₀ · exp(-E/(R_g·T)) · T · P^{0,3} · C_{C_mH_n}^{0,5} · C_{O₂}`（引自 Smoot & Smith 1985 所引 Siminski et al. 1972）；式 `(5.60)` 烯烃 `k₁₀ = 59,8 m^{1,5}/(mol^{0,5}·K·Pa^{0,3}·s)`、`E/R_g = 12.200 K`；式 `(5.61)` 芳烃 `k₁₀ = 20.700 m^{1,5}/(mol^{0,5}·K·Pa^{0,3}·s)`、`E/R_g = 9.650 K`。与 `hamel/kinetics/homogeneous.py:r10_tar_oxidation_rate` 一致。
- **合并二次热解与蒸汽重整说明句**（实印于 **PDF 58 左 / S. 96**，紧接式 5.61 下方）：
  > „Die Umsetzung des Teeres in Form von Sekundärpyrolyse oder Dampfreformierung wird zusammenfassend durch die stöchiometrischen Reaktionsgleichungen (5.55) und (5.56) beschrieben.“
- **正文关于 Serio 与反应级数的要点**：S. 96 指出单步一级常低于部分烃类文献速率，Serio 三组分模型将第 3 组分视为惰性；动力学形式中不出现 `H₂O` 或 `CO₂` 反应级数。
- **已冻结转写页码偏差登记（未改冻结文件）**：`refs/hamel/transcription/ch5_kinetics.md` 第 691 行在 S. 97 条目下写作“同页稍前”系跨页简写，上述合并原句实际位于 **`PDF 58 左 / S. 96`**。

### 1.3 `PDF 58 右 / S. 97`（`refs/hamel/pages/058.png`）

- **床内相区选用句（段首正文）**：
  > „...auf die von Corella et al. (1991) und Serio et al. (1987) ermittelten kinetischen Parameter zurückgegriffen. Die Ergebnisse von Serio et al. (1987) zur homogenen Teerpyrolyse werden dabei für die feststofffreie Blasenphase und die in der Wirbelschicht ermittelten Parameter von Corella et al. (1991) in der Suspensionsphase zugrundegelegt.“
  - **关键边界**：S. 97 仅明文指定**无固体气泡相用 Serio**、**床悬浮相用 Corella**，**未明文指定自由空间相区归属**（当前模型将自由空间归属 Serio 系 ADR 0017 第 18 项 / ADR 0022 C3 的工程裁定）。
- **Tabelle 5.4 定向核对**（与代码实现一致）：
  - **Serio et al. 1987**（Pittsburgh #8 热解焦油，空管 `LR`，**`500–900 °C`**，`Bettmaterial -`，`Gas He`）：两组上下对应参数 `k₀ = 5,42·10⁴`、`E = 100,5 kJ/mol` 与 `k₀ = 9,96·10² 1/s *)`、`E = 64,5 kJ/mol *)`（注：印刷版在 *Aktivierungsenergie* 列标题上亦带轻微上标 `*)` 排版细节，脚注 `*)` 定义的是反应速率与 `k₀` 的体积基准）。
  - **Corella et al. 1991**（生物质气化焦油，流化床 `WS`，`Sand`，`Rohgas`）：`600–740 °C` 段 `7,5·10⁻⁴ **)` / `5,9 kJ/mol`；`740–900 °C` 段 `0,7 **)` / `63,1 kJ/mol`。
  - **脚注**：
    - `*)` *„Gültig für eine Reaktion erster Ordnung, bezogen auf das Reaktionsvolumen (R_(Teer) in mol·(s·m³)⁻¹).“*
    - `**)` *„Gültig für eine Reaktion erster Ordnung, bezogen auf die Masse des Katalysators (R_(Teer) in mol·(s·kg_Kat)⁻¹). Der Frequenzfaktor hat die Einheit m³·(s·kg_Kat)⁻¹.“*

---

## 2. §4.2.1.2 褐煤热解产率与总焦油 H/C 约束（`PDF 41 右 – 42 左 / S. 63–64`）

- 对应图像：`refs/hamel/pages/041.png`（S. 63 右）与 `refs/hamel/pages/042.png`（S. 64 左），基于 Hegermann (1990) 流化床热解数据的经验关联（`P_WS` 单位 `Pa`，`T_WS` 单位 `K`）。
- **公式复核**：
  - `(4.21)`（S. 63 右）：`x_{C,Koks} = ξ₁ · P_WS^{ξ₂} · ξ₃^{(10⁻⁶·P_WS)} · T_WS^{ξ₄}` [`kg C im Koks / kg C im Brennstoff (waf)`]
  - `(4.22)`（S. 64 左）：`x_{C,Teer} = ξ₁ · P_WS^{ξ₂} · T_WS^{ξ₃} + ξ₄` [`kg C im Teer / kg C im Brennstoff (waf)`]
  - `(4.23)`（S. 64 左）：`x_{Koks,B(waf)} = x_{C,B(waf)} · x_{C,Koks}` [`kg Koks / kg Brennstoff (waf)`]
  - `(4.24)`（S. 64 左）：`x_{Teer,B(waf)} = x_{C,B(waf)} · x_{C,Teer} · (1 + x_{H,B(waf)} / x_{C,B(waf)})` [`kg Teer / kg Brennstoff (waf)`]（假设焦油仅含 C、H，*„dass das molare H/C-Verhältnis des Teeres gleich dem der Ausgangskohle ist“*）。
- **Tabelle 4.3（S. 64 左）系数**：
  - 式 `(4.21)`：`ξ₁ = 0,3027`，`ξ₂ = 0,1047`，`ξ₃ = 0,9356`，`ξ₄ = −0,08578`；
  - 式 `(4.22)`：`ξ₁ = −0,2168`，`ξ₂ = 0,04148`，`ξ₃ = 0,1566`，`ξ₄ = 1,333`。
- **状态变量依赖与工况差异解释**：
  - 焦炭与总焦油碳份额显式依赖 **`P_WS` 与 `T_WS`**。式 (4.22) 中 `ξ₁ < 0`、`ξ₃ > 0`，故在固定 `P_WS = 0,5 MPa` 下，热解发生处局部温度越高、`x_{C,Teer}` 略低，这直接定性解释了为何热解区整体偏热的 `T35` 总热解焦油略降而床区偏冷的 `T36` 总热解焦油略增。
  - 总焦油摩尔 `H/C`（以及由此导出的 `C₆H₆ / C₁₀H₈`）仅依赖煤的 `x_H / x_C`，不随 `T_WS`、`P_WS` 变化。
- **原文微小差异登记**：S. 63 正文写适用压力下限为 `0,2 bis 2,5 MPa`（`800–1.000 °C`），而 S. 64 `Tabelle 4.3` 印作 `0,1 MPa ≤ P_WS ≤ 2,5 MPa`（`1.073 K ≤ T_WS ≤ 1.273 K`）。VTT 工况 1 为 `0,5 MPa`，位于两者之内。

---

## 3. §7.1.3 VTT 反应器几何与网格划分（`PDF 76 左–右 / S. 132–133`，辅查 `PDF 77 左 / S. 134`）

- **原文几何尺寸（`refs/hamel/pages/076.png`，S. 132–133，引自 Kurkela & Ståhlberg 1992）**：
  - 最大设计压力 `1,0 MPa`；床区（流化床段）内径 **`0,15 m`**，自由空间扩径至 **`0,25 m`**，装置总高 **`3,5 m`**。
  - 原文 **S. 132–133 未单独给出床段高度、自由空间高度或实际变径锥段高度**；模型所用 `1,2 m` 床段（`8 × 0,15 m`）+ `2,3 m` 自由空间（`8 × 0,2875 m`）= `3,5 m` 源自 ADR 0005 / ADR 0014 B 对 Kurkela & Ståhlberg (1992) Table 3 的取值，并将锥段处理为底部 1 个自由空间格（高 `0,2875 m`，直径由 `0,15 m` 线性过渡至 `0,25 m`）。
- **`Bild 7.7` 网格拓扑**：示意图包含 **8 格双相床区**、**1 格渐扩锥段 + 7 格等径自由空间 = 8 格自由空间**，以及 **2 格旋风分离器**（`Tabelle 7.2` 工况 1 标明 `Rezirkulation = Nein`），与代码 `8 + 8` 反应器离散拓扑一致。
- **`Tabelle 7.2` 工况 1（S. 133 右）要点核对**：莱茵褐煤、`0,5 MPa`、`46,9 kg/h`、一次风 `51,8 m³(V_N)/h`、二次风 `30,1 m³(V_N)/h`、蒸汽 `6,8 kg/h`、`λ_O2 = 0,33`、无循环；水分 `11,8`、灰分(wf) `4,3`、挥发分(waf) `53,0`、C `63,8`、H `4,6`、O `26,2`、N `0,8`、S `0,3 Gew.-%`。`PDF 77 左 / S. 134` 确认燃料与一次风/蒸汽由分布板进入，二次风位于床面上方（一次风约占 `60%`）。
- **与 `v_freeboard_m3` / ADR 0014 差异登记**：**相对 ADR 0014 无口径差异**。按 `1` 格圆台（高 `0.2875 m`，`d = 0.15 → 0.25 m`，`0.009220247 m³`）+ `7` 格圆柱（高 `0.2875 m`，`d = 0.25 m`，单格 `0.014112623 m³`）计算，自由空间总容积为 **`0.108008610 m³`**，具体快照比对见 `reports/t38-tar-budget-r11-audit/ledger.json`（B.6 节）。需保留的文献边界：实际锥段高度未在 Hamel S. 132–133 印出，`0.2875 m` 为 ADR 0014 B 已登记的离散化约定。
