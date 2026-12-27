# T54 原文答卷：外层对齐、内层阻尼与预计算输入欠松弛的原文边界

- 任务卡：`T54`，阶段 A
- 执行者：cursor（主执行者）
- **全新会话**：本会话在本卡中只接触任务卡允许的材料，不沿用其它会话的结论。
- 日期：2026-12-27
- 基线 SHA：`f23fe71`（PR #232 合并后的 `origin/main`）；执行分支 `task/T54-s16-relaxation`
- 冻结摘录：[`reports/t54-outer-input-relaxation/source_excerpt.md`](../../../reports/t54-outer-input-relaxation/source_excerpt.md)，提交 `87f52f8`。冻结后未改写。
- 读法：式、上下标、符号与单位按 `refs/hamel/pages/NNN.png` 页面图像核对；OCR 只用于导航。
- 本轮范围：只做阶段 A。生产代码改动、测试、预计算、生产残差调用、建阵、牛顿步、全炉求解均为 0。
- 判断标注：**原文明示**、**原文可推导**、**已批解释**（具体 ADR 编号与条款）、**原文空白**。
- 本卡只检验求解路径假设。外层欠松弛、启用轮次、系数 \(\omega=1/4\) 与撤除规则一律标为章程 §5 的求解选择，**不是** Hamel 规定。不重开物理闭合审计。

## 已生效 ADR（逐号列齐，本答卷只引用，不重开）

| ADR | 与本卡相关的条款 |
|---|---|
| [0002](../../../docs/adr/0002-damped-newton-solver.md) | 采用 Hamel §2.3 的阻尼牛顿法；Wirsum 1998 的采用范围包括 §2.3 阻尼与求解过程的详细描述 |
| [0012](../../../docs/adr/0012-convergence-and-balance-thresholds.md) | 第 1 项内层门；第 2(a) 项相邻两轮监测量；第 2(b) 项最终一致性重算。外层判据是项目选择，不是原文数值 |
| [0017](../../../docs/adr/0017-solver-open-interfaces.md) | 第 2 项预计算四步且每次外层全部重算；第 6 项每步重算雅可比；第 7 项严格下降与阻尼上限；第 8 项终止；第 10 项外层从上一轮单元解出发 |
| [0054](../../../docs/adr/0054-consolidated-solver-path.md) | 第 1 项变量变换；第 4 项外层规则不变 |
| [0056](../../../docs/adr/0056-initial-phi-start-o2-projection.md) | 第 1–2 项 \(\varphi_{\mathrm{init}}\) 与第 2 轮切回；第 5 项自第 3 轮起投影。未决段记录过 \(w_f\) 欠松弛诊断，未采用为生产规则 |
| [0060](../../../docs/adr/0060-restart-and-exchange-continuation.md) | 热启动反馈取值；`restart` 缺省路径不变 |
| [0065](../../../docs/adr/0065-gas-initialization-release-consistency.md) | 冷启动气相初值；后续外层刷新不走该构造；§6 登记冻结量滞后 |
| [0066](../../../docs/adr/0066-cold-start-first-round-iteration-limit.md) | 标准冷启动首轮 `cold_start_first_nu_max=300`；其后仍为 `nu_max=200` |

---

## 1. Bild 2.2 与 §2.1：外层回到何处，预计算与单元模型如何对齐

❓ **Q1 出处**：PDF 15 右 · S. 11 至 PDF 16 左 · S. 12，§2.1；PDF 17 左 · S. 14，Bild 2.2。

❓ **Q2 变量与单位**：本节是程序结构。外层反馈量明示为单元温度（K）与物流（气体 mol/s，固体 kg/s）。无新的物理常数。

❓ **Q3 德文原句**：
- S. 12：「wird über eine zweite Iterationsschleife mit der Lösung des Zellenmodells erneut die „Vorabrechnung“ durchgeführt。」
- S. 12：「Auf diese Weise werden die „Vorabrechnung“ und das „Zellenmodell“ abgeglichen, bis die Konvergenzkriterien erfüllt sind (siehe Bild 2.2)。」
- Bild 2.2 外层判定框：「Abgleich zwischen Vorabrechnung und Zellenmodell」。

❓ **Q4 上游依赖与回路**：

| 判断 | 标注 |
|---|---|
| 程序分为 Konfiguration、Vorabrechnung、Zellenmodell | 原文明示（S. 11；Bild 2.2） |
| 预计算在列写单元方程之前；正文名单为流动、离析、干燥与热解 | 原文明示（S. 12） |
| 图中预计算三框为流动、干燥与热解、惰性料协调 | 原文明示（Bild 2.2）；与正文名单不同 |
| 单元温度与物流回馈到流动以及干燥、热解进程 | 原文明示（S. 12） |
| 外层判定 nein 回到 Ⓐ；Ⓐ 在初值框之后、预计算之前，不重走 Konfiguration | 原文明示（图） |
| 内层判定 nein 回到 Zellenmodell 顶部，即反应转化框之前 | 原文明示（图） |
| 惰性料协调位于预计算第三框、单元模型之外 | 原文明示（图） |
| 图中 Tab. 3.1/3.2、Kap. 4/5/6 比正文大 1 | 原图印刷；已批解释见 ADR 0017 第 1 项 |

❓ **Q5 原文空白**：
1. 「Konvergenzkriterien」的定义、阈值、范数。已批解释：ADR 0012 第 2 项。
2. 再次进入预计算时，各字段取哪一轮的哪些量。原文只有「mit der Lösung des Zellenmodells」。
3. 每次再入是否全部重算。已批解释：ADR 0017 第 2 项。
4. 下一轮内层起点是否取上一轮单元解。已批解释：ADR 0017 第 10 项。
5. 外层欠松弛、启用轮次、松弛系数。原文未写出。
6. 惰性料协调的方程。本卡不重开。

❓ **Q6**：未查看归档。与 T52 答卷第 1 节、T53 答卷第 6 节一致：外层回到 Ⓐ，对齐判据与字段级取值均为原文空白。本卡冻结摘录与上述已审答卷无冲突。

---

## 2. §2.3：内层阻尼与停机

❓ **Q1 出处**：PDF 20 左 · S. 20，§2.3 与式 (2.9)。Hamel 写明详细描述见 Wirsum (1998)。按 ADR 0002 的采用范围，核读 Wirsum PDF 21 · S. 22–23；外层对齐的一句另见 Wirsum PDF 17 右 · S. 15。

❓ **Q2 变量与单位**：\(\underline{x}\) 为全部衡算变量向量，分量单位随变量而异；\(\underline{F}\) 为衡算残差。式 (2.9) 本身无阻尼系数。

❓ **Q3 德文原句**：
- Hamel S. 20：「findet in dieser Arbeit ebenfalls die von Wirsum (1998) verwendete „gedämpfte“ Variante des Newton-Verfahrens Anwendung。」
- Hamel S. 20：「Eine detaillierte Beschreibung des Lösungsverfahrens ist ebenfalls in Wirsum (1998) zu finden。」
- Wirsum S. 23：「Mögliche Abbruchbedingungen sind」。

❓ **Q4 上游依赖**：
- 式 (2.9) 印作 \(\Delta\underline{x}^{\nu}=-(\partial\underline{F}/\partial\underline{x})^{\nu}\underline{F}^{\nu}\)，\(\underline{x}^{\nu+1}=\underline{x}^{\nu}+\Delta\underline{x}^{\nu}\)。矩阵因子未印逆号。已批解释：ADR 0002 所采 Wirsum 写法，按线性方程组求解。
- Wirsum 式 (2.23) 用 \(\le\)；第 4 步用 \(<\)，步长为 \(1/2^i\)。已批解释：ADR 0017 第 7 项取严格下降。
- Wirsum 第 2 步矩阵印在 \(\mathbf{x}_0\)。已批解释：ADR 0017 第 6 项每步重算。
- 停机三条为「mögliche」。已批解释：成功只按 ADR 0012；失败上限见 ADR 0017 第 8 项、ADR 0066。

❓ **Q5 原文空白**：
1. §2.3 全文不写外层对齐、外层返回点或预计算输入。这些在 §2.1 与 Bild 2.2。
2. Hamel 未给出阻尼步长、范数、停机数值。
3. Wirsum 停机组合、\(\nu_{\max}\)、\(\delta\)、\(\epsilon\) 未给出。
4. 变量变换。已批解释：ADR 0054 第 1 项、ADR 0056 第 5 项。
5. 外层欠松弛。Wirsum S. 22–23 只写内层。不得把内层二分阻尼外推为外层更新规则。

❓ **Q6**：未查看归档。T52 答卷第 5、6 节与本卷一致：式 (2.9) 未印逆号；Wirsum 的 \(\le\) 与 \(<\) 并列；内层规则不能外推为外层更新。

---

## 3. 原文明示 / 已批解释 / 原文空白

| 项 | 原文明示 | 已批解释 | 原文空白 |
|---|---|---|---|
| 外层返回 | Bild 2.2：nein → Ⓐ，再入预计算 | ADR 0017 第 2、10 项 | 字段级取值 |
| 外层对齐 | S. 12 与判定框写出对齐，直到 Konvergenzkriterien | ADR 0012 第 2(a)(b) 项 | 判据定义与数值 |
| 内层阻尼 | Hamel 采用 Wirsum 阻尼变体；Wirsum 给出 \(1/2^i\) 与范数条件 | ADR 0002；ADR 0017 第 7 项 | Hamel 未写步长细节 |
| 内层停机 | Wirsum 列出三条可能条件 | ADR 0012 第 1 项；ADR 0017 第 8 项；ADR 0066 | 组合与原文数值 |
| 变量变换 | 无 | ADR 0054 第 1 项；ADR 0056 第 5 项 | 原文未说明 |
| 冷启动初值与首轮上限 | S. 12 只说初值可新生成或取自先前结果 | ADR 0065；ADR 0066 | 气相初值公式 |
| 热启动反馈 | 无 | ADR 0060 | 原文未说明 |
| \(\varphi\) 切换 | 无 | ADR 0056 第 1–2 项 | 原文未说明 |
| 外层欠松弛 | **无** | 已批准 ADR 未采用为生产规则 | **原文空白** |
| 启用轮次、\(\omega=1/4\)、撤除规则 | **无** | 本卡 ADR 0068 草案拟登记为章程 §5 求解选择 | **原文空白** |

---

## 4. 与 T52、T53 已审答卷的比对

| 来源 | 一致之处 | 本卡补充 |
|---|---|---|
| T52 第 1、5、6、9 节 | 外层回到 Ⓐ；§2.3 不写外层；欠松弛为原文空白；内层规则不可外推 | 本卡把欠松弛明确排除出 Hamel 规定，并把它交给求解手段 ADR |
| T53 第 6 节 | 跨轮滞后是仓库求解手段；`refresh` 用上一轮内层解；`_precalc(state=...)` 会调用 `_feedback` | 本卡不重开床底输运与能量审计 |
| ADR 0056 未决段 | 曾诊断 \(w_f\) 欠松弛，不是本卡的状态输入欠松弛 | 不把该诊断写成已批准生产规则 |

未发现原文明示内容与上列 ADR 冲突。ADR 0017 第 2、10 项、ADR 0053、ADR 0060、ADR 0065 的滞后，都是原文空白上的解释或求解手段。

---

## 5. 冻结稿更正

冻结后按页面图像复核 [`source_excerpt.md`](../../../reports/t54-outer-input-relaxation/source_excerpt.md)，未发现须更正的笔误。冻结稿保持 `87f52f8` 原文。

---

## 6. 待独立审查的事项

1. 第 1–2 节的原文空白是否完整，尤其是外层字段级取值与停机组合。
2. 第 3 节是否把欠松弛、启用轮次、\(\omega=1/4\) 与撤除规则全部标成章程 §5 求解选择，没有写成 Hamel 规定。
3. 本卷未提出新的物理解释，也未重开 T52、T53 的闭合审计。

审查通过前，不写阶段 B 代码，不改 `hamel/`，不跑 S16 冷启动。
