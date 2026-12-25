# T53 原文答卷：床底界面固体输运与能量耦合

- 任务卡：[T53](../../../docs/tasks/T53-bed-bottom-transport-energy.md)，阶段 A（原文答卷）
- 执行者：cursor（主执行者）。**全新会话**：本会话在本卡中只接触任务卡允许的材料，不沿用其它会话的结论。
- 日期：2026-12-25
- 基线 SHA：`b8813fd`（PR #230 合并后的 `origin/main`）；执行分支 `task/T53-bed-bottom-audit`
- 冻结摘录：[`reports/t53-bed-bottom-transport-energy/source_excerpt.md`](../../../reports/t53-bed-bottom-transport-energy/source_excerpt.md)，提交 `f1dc078`。冻结后未改写；冻结后补看的页面与笔误登记在第 9 节。
- 读法：式、上下标、单位按 `refs/hamel/pages/NNN.png` 页面图像核对；OCR 只用于检索定位。裁图只放在已忽略的 `.scratch/t53/pages/`。
- 本轮范围：只做阶段 A。生产代码改动、诊断脚本、预计算、生产残差调用、建阵、牛顿步、全炉求解均为 0；未解包 `.scratch/` 快照，未做任何数值核账。
- 判断标注：**原文明示**（页面写出）、**原文可推导**（由页面直接推出，不引入新选择）、**已批解释**（已批准 ADR 的解释性选择或求解手段，不是原文）、**代码实现**（文件与行号，只读核对）、**原文未说明**。

## 0. 本界面的几何与格号（只为定位，不是原文内容）

- Hamel 的格号自上而下增大：`i−1` 在上、`i+1` 在下（冻结摘录 E1.1、E3.4、E4.4；第 9 节补记 S. 10）。
- 仓库床区衡算下标 `b` 同样自顶向底：8+8 为 `b0…b7`，S16 为 `b0…b15`（ADR 0039 §2、ADR 0064 表）。本卡界面是 **`b15 → b14` 上行**（Hamel 记号 `ṁ_auf,j,k,i+1`，`i` 为 b14、`i+1` 为 b15）与 **`b14 → b15` 下行**（`ṁ_ab,j,k,i`）。
- 进料：Hamel S. 134 只写 „unmittelbar über dem Düsenboden“（冻结摘录 E6）；0.12 m 是 KURKELA_1992 的 cited 字段（ADR 0005）。S16 每格 0.075 m，0.12 m 落在 `b14`（`[0.075, 0.15] m`），`b15` 为 `[0, 0.075) m`（T48 答卷第 1 节、ADR 0064 表）。一次风与蒸汽 „über den Düsenboden“（S. 134），仓库放在 `b15`。

## 1. 本界面涉及的 ADR（逐号列齐）

| ADR | 与本界面的关系 | 条款 |
|---|---|---|
| [0002](../../../docs/adr/0002-damped-newton-solver.md) | Wirsum 1998 的采用范围 | 式 2.8 的“物流携带能量写法”在采用范围内 |
| [0005](../../../docs/adr/0005-vtt-pressurized-cited-fields.md) | 进料高度 0.12 m 的 cited 来源 | — |
| [0007](../../../docs/adr/0007-solid-balance-variable.md) | 粒级输运按存量份额闭合；整体流与存量内层冻结 | 裁定 1–3；假定 A1–A3 |
| [0008](../../../docs/adr/0008-eq26-size-class-subscript.md) | 式 2.6 第二行 `ṁ_auf,j,i+1` 按带 k 处理 | — |
| [0009](../../../docs/adr/0009-bed-solids-transport-inventory.md) | 床内上行取尾涡通量、下行由整体守恒递推、几何存量、惰性料校正、式 2.8 的 s、排灰 | 第 1–6 项；有效域第 1–5 条 |
| [0011](../../../docs/adr/0011-balances-hydrodynamics-source-gaps.md) | 式 2.8 的 s 转引 0009 | 第 4 条 |
| [0012](../../../docs/adr/0012-convergence-and-balance-thresholds.md) | 外层 2(b) 用最终单元解重算全部预计算输出 | 第 2 项 (b) |
| [0014](../../../docs/adr/0014-vtt1-input-rulings.md) | VTT 修订：惰性料按燃料灰、s 为灰、ρ_P 由压降反求、排灰 A5、8+8 分格 B | “对 ADR 0009 的 VTT 适用修订”第 1–3 项；A4、A5、B |
| [0015](../../../docs/adr/0015-pyrolysis-source-gaps.md) | 燃料两库存随输运闭合分布，释放沿高度进入各格 | 第 10 项 |
| [0016](../../../docs/adr/0016-freeboard-source-gaps.md) | 床面回落 = 自由空间最下格向下流，进入床顶格 | 第 10 条 |
| [0017](../../../docs/adr/0017-solver-open-interfaces.md) | 预计算四步每次外层全部重算；外层起点取上一轮单元解；床底余差容差；每格一个温度 | 第 2、5、10、13 项 |
| [0018](../../../docs/adr/0018-property-data-sources.md) | 燃料生成焓、焦炭焓取石墨、灰比热 | 第 4、5、6 项 |
| [0026](../../../docs/adr/0026-freeboard-hover-closure.md)、[0038](../../../docs/adr/0038-hover-sensitivity-b-c-closure.md) | 悬停闭合 A；B、C 改送只用于敏感性（本卡工况为 A） | 0026 第 6 项；0038 |
| [0029](../../../docs/adr/0029-vtt-wall-heat-loss.md) | 壁面散热 k_W 的计算形式 | 第 4 项 |
| [0031](../../../docs/adr/0031-char-size-class-migration.md) | 焦炭缩粒迁移 `ṁ_←`、`ṁ_→` | 第 1 项 |
| [0032](../../../docs/adr/0032-fuel-inventories-hover.md) | 未转化燃料计入几何存量扣除与能量衡算；燃料回落 | 第 4 项 |
| [0039](../../../docs/adr/0039-sensitivity-parameter-fields.md) | S16 网格 16×0.075 m | §2 |
| [0044](../../../docs/adr/0044-char-particle-count.md) | 焦炭消耗、迁移按单位焦炭质量系数乘存量 | 第 3、4 项 |
| [0048](../../../docs/adr/0048-within-class-trajectory-sampling.md) | 床面抛出进入自由空间最下格的拆分 | 第 2 项 |
| [0053](../../../docs/adr/0053-bed-downflow-release-and-fuel-exit.md) | 下行递推补入干燥热解失重与随排灰离开的燃料；两项取**上一次预计算**的值 | 第 1–3 项 |
| [0054](../../../docs/adr/0054-consolidated-solver-path.md) | 初值构造交替中回馈反应汇、排灰、燃料回落与改送；外层规则不变 | 第 3、4 项 |
| [0055](../../../docs/adr/0055-bed-ash-fly-bottom-split.md) | 灰 = M − Σ焦炭 − 燃料；飞灰份额 φ；w_f 的惰性料校正；φ = 1 时排灰为 0 | 第 1–4、6 项 |
| [0060](../../../docs/adr/0060-restart-and-exchange-continuation.md)、[0064](../../../docs/adr/0064-s16-nested-initialization.md) | 热启动与 S16 嵌套起点的反馈取值（`drain`、`fuel_return`、`fine` 取自冻结量；S16 探查反馈取零） | 0060；0064 §7 |
| [0065](../../../docs/adr/0065-gas-initialization-release-consistency.md) | 冷启动气相初值与释放一致 | — |

---

## 2. 式 2.6 与 Bild 2.4：逐物种、粒级的上下行收支与粒级迁移

❓ **Q1 出处**：PDF 18 右 · S. 17（§2.2.2 正文、式 2.6）；PDF 19 左 · S. 18（符号表、Bild 2.4）；PDF 15 左 · S. 10（第 9 节补记）；符号表 PDF 7 左 · S. X（单位）。

❓ **Q2 变量与单位**：
- 式 2.6 各项均为 `ṁ`，符号表 S. X 给 kg/s。
- 下标：`j` 固体种类，`k` 粒级，`i` 格号。
- 式 2.6 第二行印作 `ṁ_auf,j,i+1`，无 k；同页之后的符号表与 Bild 2.4 写 `ṁ_auf,j,k,i+1`（冻结摘录 E3.2、E3.3）。

❓ **Q3 德文原句**：
- „bei der Feststoffbilanzierung auch Rückvermischungsströme zwischen benachbarten Zellen berücksichtigt werden“（S. 17）。
- „Aufwärtsgerichteter Stoffstrom der Partikelklasse k der Feststoffsorte j im Bilanzraum i+1“（S. 18）。
- „Stoffstrom in die Partikelklasse k … durch Schrumpfung oder Wachstum“（S. 18）。

❓ **Q4 上游依赖**：`ṁ_auf`、`ṁ_ab` 的数值来源，S. 12 与 S. 21 只说由流动模型给出（„die auf- und abwärts gerichteten Gas- und Feststoffströme … berechnet“；„Es legt die auf- und abwärtsgerichteten Gas- und Feststoffströme … fest“），没有计算式。

**原文明示 / 可推导**

| 判断 | 标注 |
|---|---|
| 式 2.6 对每个 (j, k, i) 成立，是稳态质量流衡算 | 原文明示 |
| 每个界面有两股同种同粒级的固体流：下格的 `auf` 向上、上格的 `ab` 向下；流出格记负、流入格记正，下标为流出格号 | 原文可推导（Bild 2.4 与符号表） |
| 因此 `b15 → b14` 上行在 b15 记 `−ṁ_auf,j,k,b15`、在 b14 记 `+ṁ_auf,j,k,b15`；`b14 → b15` 下行在 b14 记 `−ṁ_ab,j,k,b14`、在 b15 记 `+ṁ_ab,j,k,b14`。同一股流在两格等大反号 | 原文可推导 |
| 粒级迁移只以 `ṁ_←`、`ṁ_→` 两项写出 | 原文明示 |
| 固体只在悬浮相衡算，气泡相无固体 | 原文明示（S. 15、S. 17） |

**原文未说明**

1. `ṁ_auf,j,k,i`、`ṁ_ab,j,k,i` 的计算式：本卡核读页面与 T12 的检索范围内都没有。
2. 粒级流与整体流的关系：原文没有印出不带 j、k 的整体固体流，也没有写出“按存量份额随整体流移动”。
3. `ṁ_←` 与 `ṁ_→` 的配对式、收缩或长大的计算式。
4. 式 2.6 的 j 是否包括灰、未转化燃料、惰性床料：§2.2.2 只写 „aktiver Feststoffarten, die an chemischen Umsatzreaktionen beteiligt sind“；Bild 2.2 把惰性床料的粒级数单列。
5. 最底格的 `ṁ_ab` 取 0、作外排还是另有边界条件（T12 问题 4 已列）。

**已批解释**

- ADR 0008：`ṁ_auf,j,i+1` 视为漏印 k。
- ADR 0007 裁定 1–3、假定 A1：衡算变量取存量 `m_j,k,i`；`ṁ_auf,j,k,i = K_auf,i·m_j,k,i`，`ṁ_ab,j,k,i = K_ab,i·m_j,k,i`，`K = Ṁ/M`。这是解释性选择，不是原文印出的式子。
- ADR 0031 第 1 项：焦炭只向更小粒级迁移，迁移量由颗粒数与代表粒径给出。
- ADR 0015 第 10 项、ADR 0032：未转化燃料按与同粒级焦炭相同的输运闭合分布，燃料无粒级迁移。

**代码实现**（只读核对）

- 焦炭上行 `k_auf_per_s[:, None] * bed_char_kg`、下行 `m_dot_ab_kg_s[:, None] * bed_char_kg / geometric_mass_kg[:, None]`：[`hamel/solver/residual.py`](../../../hamel/solver/residual.py) 第 290–291 行；残差按式 2.6 组装：第 302 行；衡算函数 [`hamel/balances/solid.py`](../../../hamel/balances/solid.py) 第 24–77 行。
- 燃料上下行：[`hamel/pyrolysis/release.py`](../../../hamel/pyrolysis/release.py) 第 400–403 行，`k_auf/k_ab × (湿燃料 + (1−水分)×干燥后燃料当量存量)`，冻结进 `fuel_up_bed_kg_s`、`fuel_down_bed_kg_s`（[`precalc.py`](../../../hamel/solver/precalc.py) 第 951–952、973 行）。
- 灰：床区灰不逐格求解，只在床面抛出与排灰处用 `m_inert`（`residual.py` 第 97、396 行）。

❓ **Q5 原文空白**：见上“原文未说明”1–5。

❓ **Q6 与既有答卷、ADR 的差异**：未查看归档代码。T8 冻结稿、T12 问题 2 与本卷一致：式 2.6 没有存量与比例系数，`ṁ_auf`、`ṁ_ab` 无计算式。ADR 0007、0008 的裁定与本卷读图一致。

---

## 3. 求和到整体固体：界面上的物料、源汇与边界

❓ **Q1 出处**：式 2.6 与 Bild 2.4（同上）；S. 12（预计算段）；S. 134（进料与配风）；Bild 2.2（惰性料校正框）。

❓ **Q2 变量与单位**：整体流 kg/s；几何存量 kg。

❓ **Q3 德文原句**：「die Zu- und Abfuhrströme von Feststoff in jeder Zelle entsprechend des strömungsmechanischen Modells zugeordnet」（S. 12）；「Die Brennstoffzufuhr, unmittelbar über dem Düsenboden」（S. 134）。

❓ **Q4 上游依赖**：床顶格的下行入流来自自由空间回落（ADR 0009 第 2 项、ADR 0016 第 10 条）；`b14` 的下行出流取决于 `b0…b14` 各格的全部源汇。

**原文可推导**：把式 2.6 对全部 j、k 求和，粒级迁移项两两抵消（前提是 `ṁ_→` 与相邻粒级的 `ṁ_←` 配对，原文未写，见第 2 节空白 3），得到每格整体固体的稳态守恒：外部加入 + 返料 + 下方上行入 + 上方下行入 − 上行出 − 下行出 − 外排 + 反应源汇 = 0。对 `b0…b14` 求和，内部界面流抵消，`b14 → b15` 的净下行等于 `b0…b14` 的外部加入与源汇之和减去床面净离开量。这是衡算式的代数结果，不依赖任何输运闭合。

**原文未说明**

1. 惰性床料、灰、未转化燃料是否进入整体求和，以及它们在床内怎样随上下行流移动。
2. 干燥水、热解气与焦油作为整体固体失重在哪一格计入。
3. 进料落格：原文只给 „unmittelbar über dem Düsenboden“。
4. 床底格的外排与下行出流怎样区分。

**已批解释**

- ADR 0009 第 2 项：`Ṁ_ab,i` 由整体固体守恒自上而下递推，`Ṁ_zu` 含燃料带入，`Ṁ_aus` 含排灰与带出，`Ṁ_r` 为反应与热解的整体固体净变化；最底格 `Ṁ_ab = 0`，其余差只报告。
- ADR 0009 第 3 项：`M_i` 为含全部固体的几何存量（引入 Wirsum 式 3.26）；ADR 0014 A4 以压降反求 ρ_P。
- ADR 0009 第 4 项与 ADR 0014 修订、ADR 0055 第 2 项：灰（惰性物）`m_inert,i = M_i − Σ_k m_C,k,i − m_F,i`，即“差额灰”；灰随整体流按 `m_inert,i/M_i` 流动。
- ADR 0053 第 1、2 项：递推的 `Ṁ_r` 再减去干燥热解失重，最底格外排加上随排灰离开的燃料。
- ADR 0055 第 1、4 项：φ = 1 时排灰为 0。
- ADR 0039 §2、ADR 0064：S16 进料落在 `b14`；一次风与排灰留在 `b15`。

**代码实现**

- 上行：`upflow = bed_upflow((1.0 - ejection.direct) * ejection.mass_flow, profile.internal_wake_upflow)`，`k_up = upflow / masses`（`precalc.py` 第 190–192 行）。床内界面取 `internal_wake_upflow`，即各格**上边界**处的尾涡通量 `f_w·ε_b·u_b·ρ_P·(1−ε_d)·A`（[`hamel/hydrodynamics/bed.py`](../../../hamel/hydrodynamics/bed.py) 第 620–622、669–687 行）；床顶格取床面抛出。因此 `b15 → b14` 上行用的是 `b15` 上边界（0.075 m）处的气泡量。
- 下行：`bed_downflow`（`precalc.py` 第 769–788 行）→ `downward_mass_flow`（第 83–101 行），从 `b0` 递推到 `b14`，`b15` 的下行为 0；回落 `returned` 在第 194–197 行，失重与燃料出口在第 198 行取 `previous_release`。
- 进料落格：`_fuel_feed_balance_index`（第 871–877 行）与 `feed_cell_index`（`release.py` 第 65–74 行）；`bed_downflow` 按 `fuel_index` 加入（第 777–782 行）。
- 差额灰：预计算 `inert = masses − bed_char.sum − fuel_bed`（第 212–214 行）；残差中 `m_inert`（`residual.py` 第 97 行）。

**本界面的直接含义（供阶段 B，不作数值判断）**：`bed_downflow` 把新鲜燃料写入 `added[fuel_index]`（`precalc.py` 第 776–782 行），`downward_mass_flow` 对 `index ∈ range(count − 1)` 递推 `down[index] = added[index] + …`（第 97–99 行），最底格不递推、只算余差（第 100 行）。

- **S16**：进料落在 `b14`，`fuel_index = 14` 在 `range(15)` 内，因此 `b14 → b15` 下行（`down[14]`）**含**新鲜燃料 `added[14]`；`b15` 自身 `added[15] = 0`，经 `incoming = down[14]` 间接承接该进料。这与阶段 B1 由 `b0…b14` 守恒独立求净下行 `N` 的口径一致：`N` 包含 `b14` 的进料。
- **8+8**：进料落在最底格 `b7`，`index = 7` 不在 `range(7)` 内，因此 `b6 → b7` 下行（`down[6]`）**不含**新鲜燃料，进料直接进入 `b7` 的底格余差。

❓ **Q5 原文空白**：见上 1–4。

❓ **Q6**：未查看归档。T12 问题 1、2、4 与本卷一致。ADR 0009 第 1–4 项、ADR 0053 都是在原文空白上的解释或实现补项，本卷未发现它们被写成原文明示。

---

## 4. 式 2.7–2.8 与 Bild 2.5：整格能量账

❓ **Q1 出处**：PDF 19 右 · S. 19（§2.2.3、式 2.7、符号表、式 2.8）；PDF 20 左 · S. 20（Bild 2.5）；PDF 15 右 · S. 11（只算向环境散热）；符号表 PDF 6 右 · S. IX（`Ḣ` 单位 W，`h` 单位 J/kg、J/mol）。

❓ **Q2 变量与单位**：式 2.7 各项 W；式 2.8 `Ḣ_i = Σ_l Σ_j Ṅ_l,j,i·ħ_l,j + Σ_j Σ_k ṁ_j,k,i·ħ_j,k + ṁ_s·ħ_s`。页面所印 `ħ_l,j`、`ħ_j,k`、`ṁ_s·ħ_s` 均无格号。

❓ **Q3 德文原句**：
- 「Die Bilanzierung der Energieströme erfolgt dabei unabhängig von der Anzahl der Phasen jeweils für die gesamte Zelle (Bild 2.5).」
- 「Ḣ_auf,i+1：Energiestrom in den Bilanzraum i durch Gas- und Feststoffströme aus der Zelle i+1」
- 「Die Energieströme der aktiven Gase und Feststoffe beinhalten die Standardbildungsenthalpie.」

❓ **Q4 上游依赖**：式 2.8 的物流来自式 2.4–2.6 一类衡算；式 2.8 引 Wirsum 1998（ADR 0002 采用范围内）。

**原文明示 / 可推导**

| 判断 | 标注 |
|---|---|
| 能量按整格（两相合并）一行；界面能流含气与固 | 原文明示 |
| `Ḣ_auf,i+1` 是下格 `i+1` 流出、进入本格的能流；`Ḣ_ab,i` 是本格流出、进入下格的能流。界面两格的能流同向同号配对 | 原文可推导（符号表与 Bild 2.5） |
| 随物料带入的能量按“流量 × 比焓”求和；活性气体与固体含标准生成焓；反应热不单列 | 原文明示 |
| 壁面换热 `Q̇_W,i`、`Q̇_WÜ,i` 另列，不随物料；本文工况只算向环境散热 | 原文明示 |
| 外部加入 `Ḣ_zu,i` 含气与固；离开体系 `Ḣ_aus,i` 含气与固 | 原文明示 |

**原文未说明**

1. `ħ` 按哪一格温度取值（流出格、流入格或其它）。
2. 下标 `s` 的定义；`ṁ_s·ħ_s` 指何种物料、是否含生成焓。
3. 惰性料、灰、未转化燃料的焓基准；燃料是否在式 2.8 的 j 求和内。
4. `Q̇_W,i` 的计算式；`Ḣ_aus,i` 在床底对应哪股物料。

**已批解释**

- ADR 0017 第 5 项：每格一个温度，气固同温，各股流的焓由该格温度求出。据此，界面流的焓取**流出格**温度（上行取 b15，下行取 b14）。这是由“每格一个温度”推出的仓库写法，原文没有写“流出格”。
- ADR 0009 第 5 项、ADR 0011 第 4 条、ADR 0014 修订第 3 项：`s` 为惰性床料，VTT 为灰，只计显热。
- ADR 0018 第 4–6 项：燃料焓 = 生成焓 + 比热×(T − 298.15 K)；焦炭焓取石墨；灰比热 950 J/(kg·K)。
- ADR 0032 第 4 项：未转化燃料计入能量衡算。
- ADR 0029 第 4 项、章程 v0.11 §1：k_W 由 21.7 kW 热损失反求。
- ADR 0055 第 6 项：底灰按最底格温度计焓。

**代码实现**

- `_bed_enthalpy`（`residual.py` 第 609–633 行）：每格以本格温度 `state.bed_temperature_k[cell]` 计算上行与下行焓流；上行含气、焦炭、灰、燃料，下行含焦炭、灰、燃料（第 619–625 行）；`b15` 另计排灰与一次风（第 626–628 行）；燃料进料焓加在进料格（第 631–632 行）。
- 焓函数：`_stream_enthalpy`（第 747–750 行）、`_fuel_enthalpy`（第 743–745 行）。灰只计显热，焦炭、气体、燃料含生成焓。
- 能量残差：第 371 行调用 [`hamel/balances/energy.py`](../../../hamel/balances/energy.py) 第 27–72 行，界面入流取相邻格的出流（第 61–62 行）。
- 壁损：`_wall`（第 600–608 行）。

**哪些随物料带入，哪些另列**（按代码）：随物料带入的是一次风、燃料进料、界面气固焓流、排灰焓流；另列的只有壁损。生成焓随气体、焦炭、燃料的焓进入，反应热不另加，因此不重复入账——这一点须在阶段 B 以同一状态逐项核对，本卷不作数值判断。

❓ **Q5 原文空白**：见上 1–4。

❓ **Q6**：未查看归档。T8 冻结稿式 2.8 的 Q5 与本卷一致（s 无定义、`ṁ_j,k,i` 无方向下标）。T52 答卷第 4 节与本卷一致。

---

## 5. 式 3.54 与尾涡参数：床面抛出与尾涡携带

❓ **Q1 出处**：PDF 28 右 · S. 37（式 3.52–3.54、`ζ_w` 定义）；PDF 29 右 · S. 39（式 3.64、`f_w = 0,25`、`ζ_w = 0,4`）；PDF 30 左 · S. 40（式 3.65–3.67）；符号表 PDF 6 左 · S. VIII（`F_0`、`F_0,r`、`F_0,w` 单位 kg/(m² s)，`f_w` 无量纲）。

❓ **Q2 变量与单位**：`F_0,w = ζ_w·f_w·ε_b·u_b·ρ_P·(1 − ε_d)`，单位面积单位时间质量；`ζ_w`、`f_w` 无量纲。

❓ **Q3 德文原句**：「Dabei ist ζ_w der Anteil des im Blasen-Wake befindlichen Feststoffs, der in den Freiraum geschleudert wird.」（S. 37）；「40 % des sich im Blasen-Wake befindlichen Feststoffs durch den Wake-Mechanismus ausgeworfen werden ζ_w = 0,4」（S. 39）。

❓ **Q4 上游依赖**：`ε_b`、`u_b`、`ε_d` 来自 §3.1；`F_0` 是床面处的量（§3.2.1 标题 „Feststoffaustrag in den Freiraum“）。

**原文明示**

- `ζ_w` 是尾涡固体中**被抛入自由空间**的份额；`f_w` 是尾涡体积占气泡的份额。
- 式 3.54、3.64 给出的是床面向自由空间的抛出通量，不是床内格间流。
- 式 3.66：`F_0 = F_0,r + F_0,w`。

**原文未说明**

1. 床内上行、下行固体流的计算式（冻结摘录 E5 空白 1；T12 问题 2）。
2. 去掉 `ζ_w` 后的 `f_w·ε_b·u_b·ρ_P·(1 − ε_d)` 是否就是床内上行通量。原文没有这样写；这是 ADR 0009 第 1 项的解释。
3. `F_0` 按粒级或物种的分配。
4. 尾涡中未被抛出的 `1 − ζ_w` 部分的去向。

**已批解释**：ADR 0009 第 1 项：床内 `Ṁ_auf,i = f_w·ε_b,i·u_b,i·ρ_P·(1 − ε_d,i)·A_i`，气泡量取该格上边界；床顶格取 `F_0·A`。ADR 0007 假定 A1：粒级与物种按存量份额分配。

**代码实现**：`wake_solids_upflow`（`bed.py` 第 669–687 行，`F_W = 0.25`）；`bed_upflow`（第 688–699 行）把床面值放在下标 0。

❓ **Q5**：见上 1–4。

❓ **Q6**：未查看归档。T12 问题 2 的结论（`f_w`、`ζ_w` 只出现在床面抛出，§3.1 无床内固体流）与本卷读图一致。

---

## 6. Bild 2.2 与求解说明：预计算、惰性料校正与反馈时序

❓ **Q1 出处**：PDF 15 右–16 左 · S. 11–12（§2.1）；PDF 17 左 · S. 14（Bild 2.2）；PDF 20 左 · S. 20（§2.3）。

❓ **Q2 变量与单位**：本节无新物理量。

❓ **Q3 德文原句**：「wird über eine zweite Iterationsschleife mit der Lösung des Zellenmodells erneut die „Vorabrechnung“ durchgeführt」（S. 12）；Bild 2.2 预计算框依次为 „Strömungsmechanik“、„Trocknung und Pyrolyse des Brennstoffs“、„Abgleich der Inertmaterialbilanz“。

❓ **Q4 上游依赖**：外层以单元模型的解重新进入预计算。

**原文明示**

- 预计算先于单元模型；单元模型的温度与物流反过来影响流动与干燥热解，因此外层重新做预计算直到一致。
- 惰性料校正位于预计算第三框。

**原文未说明**

1. 惰性料校正的方程与对象。
2. 重新进入预计算时，各字段取哪一轮的哪些量；原文只有 „mit der Lösung des Zellenmodells“ 一句。
3. 是否允许某些量滞后一轮、欠松弛或冻结。
4. 外层一致的判据。

**已批解释**

- ADR 0017 第 2 项：预计算四步（流动 → 离析 → 干燥热解 → 惰性料校正），每次外层全部重算。第 10 项：外层从上一轮单元解出发。
- ADR 0012 第 2 项 (b)：最终一致性复核用最终单元解重算全部预计算输出。
- ADR 0009 第 4 项、ADR 0055 第 3 项：惰性料校正的内容（差额灰、w_f 求根）。
- ADR 0053 第 3 项：下行递推中的失重与燃料出口取**上一次预计算**的值。
- ADR 0054 第 3 项：初值构造交替中回馈反应汇、排灰、燃料回落与改送。
- ADR 0060、0064：热启动与 S16 起点的反馈取值。

**代码实现**（外层一轮的取值）

- `refresh` 调用 `_precalc(iteration, consistency)`（[`driver.py`](../../../hamel/solver/driver.py) 第 251–257 行），状态取 `holder["state"]`，即上一轮内层解（第 200 行；`monitor_from` 第 286 行写入）。
- 反应汇与改送在每轮内层收敛后由 `monitor_from` 更新（第 289–290 行）。
- `_precalc` 只在显式传入 `state` 时才调用 `_feedback(state)`（第 200–202 行）；全文件唯一传入 `state` 的调用点是初值构造交替（第 237 行）。
- 一致性复核 `consistent`（第 294–303 行）先写 `holder["state"]`，再调用 `_precalc(iteration, True)`，**未传 `state`**，因此复核预计算时 `_feedback` 不执行：反应汇 `holder["reaction"]` 沿用最近一次 `monitor_from` 的值；改送 `holder["redirect"]` 同样沿用该值参与复核预计算，直到复核预计算**之后**（第 300 行）才按新残差更新。
- 排灰、燃料回落、释放分布、w_f 在每次预计算结束时更新（第 221–225 行）。因此第 r 轮预计算使用：上一轮内层解；上一轮内层解上的反应汇与改送；**上一次预计算**输出的排灰、燃料回落、释放分布（失重与燃料出口）与 w_f。复核预计算使用最终内层解，反应汇与改送仍是该轮 `monitor_from` 的值。
- 预计算内部顺序：上行与 `k_up`（`precalc.py` 第 190–192 行）→ 下行递推（第 194–199 行）→ `k_down`（第 207 行）→ 释放分布（第 211 行）→ 差额灰（第 213 行）→ 排灰（第 216 行）→ 冻结（第 218 行）→ w_f 更新（第 221–230 行）。所以同一次预计算中，释放分布用的是本次的 `k_up`、`k_down`，而下行递推用的是上一次的释放分布。

**跨轮滞后的归属**：上述“上一轮”“上一次预计算”的取值全部是仓库求解手段（ADR 0017 第 10 项、ADR 0053 第 3 项、ADR 0054 第 3 项），**原文未规定取哪一轮**。

❓ **Q5**：见上 1–4。

❓ **Q6**：未查看归档。T18 问题 1、3 与 T52 答卷第 1 节的结论（外层判据、字段级取值、惰性料校正方程均为原文空白）与本卷一致。

---

## 7. 四类切分总表（本界面）

| 项 | 原文明示 | 已批解释 | 代码实现 | 原文未说明 |
|---|---|---|---|---|
| 上行 `b15 → b14` | 式 2.6 有 `ṁ_auf,j,k,i+1`，两格等大反号 | ADR 0009 第 1 项尾涡通量；ADR 0007 份额闭合 | `bed.py` 620–622、669–687；`precalc.py` 190–192；`residual.py` 290 | 床内上行计算式；粒级分配 |
| 下行 `b14 → b15` | 式 2.6 有 `ṁ_ab,j,k,i` | ADR 0009 第 2 项递推；ADR 0053 补项 | `precalc.py` 83–101、769–788；`residual.py` 291 | 下行计算式；是否由递推得到 |
| 组分 | 式 2.6 逐 j、k | 差额灰（0009 第 4 项、0014、0055）；燃料两库存（0015、0032） | `residual.py` 97、290–291；`release.py` 400–403 | 灰、燃料、惰性料是否为 j |
| 焓 | 式 2.7 整格；式 2.8 流量×比焓，含生成焓；壁损另列 | 每格一温度（0017 第 5 项）；s 为灰（0009、0014）；物性（0018） | `residual.py` 609–633、743–750 | `ħ` 取哪格温度；s 的定义 |
| 轮次 | 外层以单元解重做预计算 | 0017 第 2、10 项；0053 第 3 项；0054 第 3 项 | `driver.py` 195–227、251–257、283–292 | 字段级取哪一轮 |

---

## 8. 阶段 A 结论（只就原文与实现的对应关系，不作数值判断）

1. 原文明示的只有衡算结构：界面两股流在两格等大反号、能量整格一行、物料能流含生成焓、壁损另列。
2. 床内尾涡上行、整体下行递推、差额灰、份额闭合、燃料两库存、每格一温度，都是已批解释，不是原文。
3. 跨轮滞后（失重与燃料出口取上一次预计算、排灰与燃料回落取上一次预计算、反应汇取上一轮内层解）是仓库求解手段，原文未规定。
4. 代码在本界面的结构上与已批解释一致：上行、下行在 b14 与 b15 用同一组冻结系数与同一状态存量；焓按流出格温度。是否在数值上自洽，留给阶段 B。
5. 本卷不提出新的裁定，不重开任何 ADR。

---

## 9. 冻结后补记与更正（不改冻结稿）

1. **补看 PDF 15 左 · S. 10**（冻结后为核对 T12 引文而看）：「Bei der Betrachtung der Feststoffströmung muss neben dem aufwärts auch ein abwärts gerichteter Feststoffstrom bilanziert werden, um die wirbelschichttypische interne Feststoffzirkulation berücksichtigen zu können. Ferner werden von außen zugeführte Feststoffströme, Feststoffentnahmeströme, z.B. im Falle eines Ascheabzugs, sowie Verknüpfungen mit nicht benachbarten Zellen, z.B. im Falle der Feststoffrückführung aus einem Zyklonabscheider, berücksichtigt.」同页：「Die Zellen sind dabei entsprechend der Flussrichtung durch Gas- und Feststoffpartikelströme miteinander gekoppelt.」这只说明固体同时衡算向上与向下流，没有给出计算式；不改变冻结稿判断。
2. **补看符号表 PDF 6–9 · S. VIII–XIV**：`ṁ` kg/s（S. X）、`Ḣ` W、`h` J/kg 或 J/mol（S. IX）、`F_0`、`F_0,r`、`F_0,w` kg/(m² s)、`f_w` 无量纲（S. VIII）。符号表中未见 `ṁ_s`、`h_s` 的定义（按 S. IX–X 页面核对）。
3. **冻结稿 E5.5** 写“§3.1（PDF 21–27）只做了 OCR 关键词检索”。补充：§3.1 各页未逐页看图像，本卷关于“床内无固体流计算式”的判断沿用 T12 问题 2 的检索结论，并在本卷中标为“原文未说明（在所列检索范围内）”。
4. 冻结稿 E1.4 记录的 Bild 2.2 章号偏移，ADR 0011 第 13 条已裁定；本卷不重开。
5. **PR #231 独立审查（Gemini，所审提交 `e6808d4`）两处 P1 修订**，只改本答卷，冻结稿未动：
   - 第 3 节“本界面的直接含义”原写“S16 下 `b14 → b15` 下行不含新鲜燃料”，与 `precalc.py` 第 97–100、776–782 行相反，已改为：S16 下 `down[14]` 含进料，8+8 下 `down[6]` 不含进料。
   - 第 6 节原写“一致性复核时由 `_feedback` 按最终解更新”，与 `driver.py` 第 200–202、237、294–303 行不符，已改为：复核预计算不调用 `_feedback`，反应汇沿用最近一次 `monitor_from` 的值，改送在复核预计算之后才更新。

---

## 10. 待独立审查的事项

1. 第 2–6 节的“原文未说明”是否完整，尤其是 `ħ` 的取值格与 `s` 的定义。
2. 第 6 节对跨轮取值的描述是否与代码一致（只读核对，未运行）。
3. 第 3 节“本界面的直接含义”：S16 下 `down[14]` 含 `b14` 的新鲜燃料、8+8 下 `down[6]` 不含进料，是否与代码一致，且只作几何定位、未被读成数值结论。（首次提交写反，已按 PR #231 审查 P1 第 1 条修订，见第 9 节第 5 条。）

审查通过前，不写阶段 B 代码、不解包快照、不做数值核账。
