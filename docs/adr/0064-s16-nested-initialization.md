---
status: proposed
---

# 求解手段登记：S16 守恒嵌套初值、细网格几何探查与单次对照启动门（CHARTER §5／§9）

> **状态：第 4 版增补待审查批准（第 2 版曾于 2026-12-21 经目标所有者明确批准转为 `accepted`，并已按该版完成 T48 阶段 C 首轮：初始化通过、正式求解 1 次 `DAMPING_FAILED`，记录保留；第 3 版增补未获批准，已按 Codex 审查 5 项意见修订为第 4 版）。** 2026-12-21 目标所有者正式授权在当前 T48 分支内追加一次 **O₂ 初值下界受控复验**（不另开新卡），并要求按本第 4 版增补条款提交审查；**增补版获批前不得修改 `run_s16.py`/专项测试/`analyze.py`、不得执行 O₂ 下界复验或新的 S16 求解**。本 ADR 是 T48 阶段 C 的前置硬门之一；按 CHARTER §5／§8，本类 ADR 由总司令裁定批准、审查方 codex 审查、目标所有者可否决。本 ADR 只登记求解手段与启动门，不改 `hamel/`、残差、方程、动力学、壁损、灰闭合、悬停闭合、默认 8+8 网格、收敛门与有效域，不把任何映射态或抬升后初值标为已收敛 restart。

## 依据与范围

- T48 任务卡 §3 阶段 C：以通过数值门的 T31 A（闭合 A，8+8，21.7 kW，φ=1）为父态，按物理高度配对到 S16（仅改 `cell_heights` 为床区 16×0.075 m + 自由空间 16×0.14375 m，ADR 0039 §2）。S16 只作**预登记敏感性**，一次对照不足以证明网格收敛或解唯一，不据此更换默认 8+8 网格（ADR 0013）。
- 原文 S. 12 只允许初值“新算例生成”或“使用此前模拟的结果”（T18 答卷问题 1 已核），没有给出跨网格映射、守恒分配、误差分母、容限、预计算次数上限或失败条件。以上全部由本 ADR 在见到 S16 出口前固定，属于 CHARTER §5 的求解手段；不新增物理模型、不改变原方程的任何残差项。
- 父态唯一来源：`.scratch/t31/{state.npz,frozen.pkl}` 与 `.scratch/t35/1x/release.pkl`（T31 A 的同一收敛终态；三份文件的 SHA-256 见 T41 账本与 T47/T48 输入表）。父态只用于构造细网格初值；不使用父态冻结量作为细网格残差系数，不把粗网格数组传入细网格函数。
- **运行预算**：从阶段 C 第一次细网格数值构造（几何探查开始）起，预检、初始化与正式运行累计硬墙钟 **180 分钟（10800 s）**；单一单调计时器，不重启、不暂停累计。正式全炉求解至多 **1 次**；禁止补跑、失败态重试、自动换冷启动、延拓或附加倍率。过程证据增量写入 `.scratch/t48/`；超时保留最后完成轮与当前阶段。

## 1. 固定几何、格号、维数与父—子配对

| 项 | 8+8 父态 | S16 子网格 |
|---|---|---|
| 床区 | 8×0.15 m，平衡下标 0（顶）…7（底） | 16×0.075 m，平衡下标 0（顶）…15（底） |
| 自由空间 | 8×0.2875 m，下标 0（顶）…7（锥段/底） | 16×0.14375 m，下标 0（顶）…15（锥段下格/底） |
| 燃料口 0.12 m | `bed 7`（全炉 15） | **`bed 14`**（全炉 30；区间 [0.075,0.15] m） |
| 一次风+蒸汽+吹扫氮 / 排灰 | `bed 7`（全炉 15） | `bed 15`（全炉 31；最底床格） |
| 二次风 1.4875 m | `free 6`（全炉 6） | `free 13`（**全炉下标 13**；区间 1.4875–1.63125 m；必须落在格下边界） |
| 锥段 0.2875 m | `free 7`（全炉 7） | `free 15 + free 14`（全炉 15、14；`free 15=[0,0.14375]`，`free 14=[0.14375,0.2875]`，直径 0.15→0.25 线性） |

- **全炉数组顺序**：先排自由空间（全炉下标 0…15，等于自由空间平衡下标），再排床区（全炉下标 16…31）；故 `free 13` 的全炉下标为 **13**，`bed 14` 全炉 30，`bed 15` 全炉 31。
- **维数与字段（细网格）**：气相物种数 **13**（`GAS_SPECIES` 长度）；床区两相气相摩尔流 `bed_gas_mol_s` 形状 **`(16, 2, 13)`**，自由空间气相摩尔流 `freeboard_gas_mol_s` 形状 **`(16, 13)`**；温度 `bed_temperature_k`、`freeboard_temperature_k` 各 `(16,)`；固相状态数组共 **5 个**，均为 **`(16, 7)`**：`bed_char_kg`（床区焦炭）、`freeboard_char_free_kg`（自由空间自由态焦炭）、`freeboard_char_hover_kg`（自由空间悬停态焦炭）、`freeboard_ash_free_kg`（自由空间自由态灰）、`freeboard_ash_hover_kg`（自由空间悬停态灰）。
- **配对**：对床区与自由空间分别有粗格 \(i\in\{0,\dots,7\}\leftrightarrow\) 细格 \(2i\)（上子格）与 \(2i+1\)（下子格）；每一对子格的物理高度并集必须与父格区间相同（高度差 ≤ \(10^{-12}\) m）。二次风高度与燃料高度的边界关系由 `interface_balance_index()` 与 `feed_cell_index()` 核对；`fuel_feed_balance_index` 必须为 14，越界或落入自由空间即失败。
- **工况副本**：只在内存或 `.scratch/t48/` 用 `tools/campaign.py` 的 S16 覆盖生成 `cell_heights` 副本；与原始 `data/cases/vtt_pressurized.json` 的结构差异必须**只有** `cell_heights` 一个值；记录副本 SHA-256 与改动摘要。其余物理字段、SolverConfig、φ=1、21.7 kW、闭合 A 不变。
- **输入身份门**：在反序列化父态和任何细网格数值构造前核验 T48 阶段 A 的 9 份输入 SHA-256 与 S16 副本来源；缺件或失配列出路径/原因并以退出码 2 停止（不计入阶段 C 数值预算）。

## 2. 父态→细网格的直接量延拓与探查输入（探查前完成）

本节只延拓探查与后续映射必需的温度、气相出流和粒径输入，**不在本节分配固相库存**；外部进料、一次风、二次风、回落、排灰等边界流不映射到状态数组，由细网格生产路径在固定格（`bed 14`、`bed 15`、`free 13`、`bed 0 ↔ free 15`）重新装配。

### 2.1 温度（逐位常值延拓）

- `fine.bed_temperature_k[2i] = fine.bed_temperature_k[2i+1] = parent.bed_temperature_k[i]`；自由空间同理 `fine.freeboard_temperature_k[2i] = fine.freeboard_temperature_k[2i+1] = parent.freeboard_temperature_k[i]`。常值延拓，逐位相等，不改值、不插值。

### 2.2 逐相逐物种气相摩尔流（保留粗格上界面出口通量，流率不按库存减半）

- 床区：`fine.bed_gas_mol_s[2i, phase, sp] = parent.bed_gas_mol_s[i, phase, sp]`（保留粗格上界面出口通量）；内部界面（细格 \(2i\) 与 \(2i+1\) 之间，即下子格 \(2i+1\) 的上出流）的确定性初猜取**同一粗格同相同物种出流**：`fine.bed_gas_mol_s[2i+1, phase, sp] = parent.bed_gas_mol_s[i, phase, sp]`。不把粗格摩尔流除以 2，不按库存或容量分摊流率。
- 自由空间：同一规则 `fine.freeboard_gas_mol_s[2i] = fine.freeboard_gas_mol_s[2i+1] = parent.freeboard_gas_mol_s[i]`（顶出流与新增内部界面初猜均取同值，逐物种）。
- 映射后核对每个粗格上界面（细格 \(2i\)）逐相逐物种等于父格出流。

### 2.3 粒径输入：由父态各粒级床焦炭总量确定

- 探查与后续起点预计算的粒径输入由父态各粒级床区焦炭总量导出：`fractions = parent.bed_char_kg.sum(axis=0) / parent.bed_char_kg.sum()`，与 `_class_fractions(parent_state, fine_case)` 相同；再调用 `_diameters(fine_case.diameters_m, fractions, fine_case.phi_s)` 得 `d_bar`、`d_sv`。不得用燃料新料粒径分布（`previous is None` 分支）或未放置固体前的空/零床焦炭分布替代。
- §4 守恒分配后细网格各粒级床焦炭总量等于父态对应总量，正式起点预计算由 `_class_fractions(mapped_state, fine_case)` 得到同一 fractions；若分配后与父态粒级总量在容差内不一致，按 §5 失败停止。

## 3. 细网格几何探查（`initial=False`，预计算前段）

**目的**：在放置固体库存之前，使用 §2 延拓后的细网格温度与逐相气相摩尔流，以 `initial=False` 的生产前段取得床层容量、自由空间真实体积、轨迹与活动掩码。

- **输入**：`_load` 读取 S16 工况副本（`cell_heights` 为 16×0.075 m + 16×0.14375 m）；`_equilibrium(case, adiabatic=False)` 只作与生产入口一致的记录/辅助量（T_ad 等），**不得**用其平衡气相替代 §2 延拓气相；以 §2 延拓温度、气相数组构造探查状态（固相数组暂为零、未放置库存，不进入正式残差或终点判定）；§2.3 的 parent 床焦炭粒级总量给出 `fractions` 与 `d_bar`、`d_sv`。
- **探查调用**：以 `initial=False` 调用 `_flows(case, probe_state, equilibrium, initial=False, t_init)`（用延拓后的各格温度与气相总流求 `u0` 等，不走 `initial=True` 的 T_init/平衡初值气速路径）；接着依生产顺序调用 `_bed_gas`、`_adaptive_bed`（ρ_P、床剖面、子步与 `profile.solids_mass` 床层容量）、`_exchange_diffusivity`、`_feed_share`、`_segregate`（抛出、参考轨迹与 accounting）与 `_transport`（掩码和输运系数）。探查不调用完整 `precalculate`，不生成伪固体稳态，不把探查结果当收敛或终态。
- **探查输入反馈一律取零/空**：反应汇 \(=0\)（长 16）、上一轮排灰 \(=0\)、上一轮燃料回落 \(=0\)、上一轮释放 `None`（失重与燃料出口取 0）、无粗网格标量反馈；求解配置沿用默认 `SolverConfig`（闭合 A，各诊断倍率 1.0）。若前段因水力/离析/轨迹/有效域失败，立即记为「初始化未通过」，正式运行 0 次，保留首个失败位置与已算量；不得改用粗网格冻结量、错维数组、冷启动或伪造掩码绕过。
- **探查输出（记入 `.scratch/t48/probe.json`）**：`n_bed=16`、`n_free=16`；各床子格几何容量 \(M_j=\text{profile.solids\_mass}_j\)（kg，必须有限正）；各自由空间子格真实体积 \(V_p\)（由 `sensitivity.section_volume_m3` / `diameter_at` 按 [z0,z1] 分段求积，**含锥段**，不得用等高圆柱代替）；`hover[16×7]`、`free_absent[16×7]` 活动掩码；ρ_P、`epsilon_mf` 与轨迹/accounting 摘要；探查耗时单列。若任一 \(M_j\le0\)、体积 ≤0、掩码形状不符或场非有限，停止。

## 4. 固相库存守恒分配、直接映射守恒复核与正式起点预计算

### 4.1 床区焦炭（按细网格容量保守分配）

- 对每个粗床格 \(i\in0\dots7\)、粒级 \(k\)：细子格 \(j=2i,2i+1\) 的容量 \(M_j\) 由 §3 探查给出且为正。令
\[
C_{2i,k}=C_{i,k}^{\rm parent}\frac{M_{2i}}{M_{2i}+M_{2i+1}},\qquad
C_{2i+1,k}=C_{i,k}^{\rm parent}-C_{2i,k}.
\]
- 下子格取差以保证父格质量精确守恒；若 \(C_{j,k}>M_j\) 或总焦炭超过容量，记「容量不足」并停止，不裁剪、不删除质量。
- 床区灰不是状态未知量（ADR 0017/0055）；细网格生产路径按细几何与细焦炭/燃料重新求 `m_inert = M_fine − 细焦炭 − 未转化燃料`，禁止令其等于粗格灰。

### 4.2 自由空间焦炭与灰（按真实子格体积，各父格各粒级自由+悬停之和守恒）

对每个粗自由格 \(i\in0\dots7\)、粒级 \(k\)、状态族 \(Y\in\{\text{char},\text{ash}\}\)：

- 父质量 \(F=Y^{\rm free}_{i,k}\)、\(H=Y^{\rm hover}_{i,k}\)，合计 \(T=F+H\)。
- **统一 T = 0 分支（先于所有分支与除法）**：若 \(T=0.0\)（父态自由与悬停库存均为零），直接令两个子格的自由与悬停库存均为 0.0，不进入合法槽检查、体积分配、比例或掩码分支，**不做任何除以 T 或体积和的运算**；记录 \(T=0\) 秩并继续下一（\(i,k,Y\)）。不得先计算 \(F/T\) 或 \(H/T\) 后再判断 T=0。
- 细子格 \(p\in\{2i,2i+1\}\) 的真实体积 \(V_p\) 由 §3 探查几何逐段（含锥段）求积；若一对细格体积之和与父格体积差 > \(10^{-12}\cdot\max(V_{\rm parent},10^{-15}\,\mathrm{m^3})\)，停止。
- 合法承载槽：自由槽合法当且仅当 `not probe.free_absent[p,k]`；悬停槽合法当且仅当 `probe.hover[p,k]`。子格“有槽”指其自由槽或悬停槽至少一个合法。若 \(T>0\) 且两个子格均无任何合法槽，记「正库存无合法承载槽」并停止。
- 体积分配（\(T>0\)）：只在有槽的子格间按真实体积 \(V_p\) 分配总质量 \(T\)；若两子格都有槽，令上子格 \(A_{2i}=T\,V_{2i}/(V_{2i}+V_{2i+1})\)、下子格 \(A_{2i+1}=T-A_{2i}\)；若只有一个子格有槽，它取全部 \(T\)，另一无槽子格取 0。不得把未分配质量移出父格对，也不得裁剪、删量。
- **因子格无合法槽导致的跨子格质量转移记录**：当 \(T>0\) 且恰有一个子格 \(p_{\rm none}\) 无任何合法槽时，除按上项把 \(T\) 全部分配给有槽兄弟格 \(p_{\rm sib}\) 外，必须记录 `slot_absent_transfer_mass`：状态族 \(Y\)、父格 \(i\)、粒级 \(k\)、无槽子格 \(p_{\rm none}\)、接收子格 \(p_{\rm sib}\)、转移量
\[
M_{\rm transfer}=T\frac{V_{p_{\rm none}}}{V_{2i}+V_{2i+1}}.
\]
该量是原按体积会给无槽子格的份额被移到兄弟格的部分，逐项写入初始化诊断；两子格均无槽的处理是停止（上一项），不产生转移；两子格均有槽时转移量为 0、不记录该条目。
- **同粒级掩码不兼容时的状态归属**（在分到质量 \(A_p>0\) 的子格内；\(T>0\) 已保证）：
  - 若自由槽与悬停槽都合法：按父合计比例分成自由 \(A_p F/T\)、悬停 \(A_p H/T\)（或自由取 \(A_p F/T\)、悬停取 \(A_p-\)自由以精确保持该子格合计为 \(A_p\)）；
  - 若仅自由槽合法：全部 \(A_p\) 记自由；把本应属悬停的份额 \(A_p H/T\) 逐项记入 `mask_incompatible_mass`（状态族 \(Y\)、父格 \(i\)、粒级 \(k\)、子格 \(p\)、悬停→自由、数值）；
  - 若仅悬停槽合法：全部 \(A_p\) 记悬停；把本应属自由的份额 \(A_p F/T\) 逐项记入 `mask_incompatible_mass`（自由→悬停、数值）；
  - 若两者都不合法：停止（与“正库存无合法承载槽”一致），不静默处理。
  所有受影响质量逐项写入初始化诊断，不暗改归宿。
- 分别对焦炭与灰执行；核对每个（父格 \(i\)、粒级 \(k\)）的细格自由+悬停之和等于父合计 \(T\)（误差门见 §5）。自由空间固体体积按 \(V_{\rm solid}=(\sum_k(C^{\rm free}+C^{\rm hover}+A^{\rm free}+A^{\rm hover}))/(\rho_P^{\rm probe})\) 核对，任一细自由格超过 \((1-\varepsilon_{mf})V_p\) 即「容量不足」停止。

### 4.3 正式起点预计算与直接映射守恒／打包往返复核

1. **起点生产预计算（1 次，计入预算）**：固相分配及 §2 气相/温度延拓完成后，对映射后的细网格状态调用生产 `precalculate(str(case_copy), "1", mapped_state, ...)`（`previous=mapped_state`，因此内部 `_flows` 使用 `initial=False` 与映射温度/气相；`_class_fractions` 由分配后的床焦炭粒级总量给出，须与 §2.3 父态总量一致），参数固定：
   - `reaction_solid_kg_s = zeros(16)`（尚无细网格残差反应汇；不使用粗格反应向量）；
   - `previous_drain_kg_s = 0.0`、`previous_fuel_return_kg_s = 0.0`、`previous_release = None`（ADR 0053 的首次预计算取 0 规则；不使用粗格 release 对象）；
   - `previous_fine_share = None`（按细网格生产 `_start_fine_share` 初值，并由 `update_fine_share` 在细网格上重解 \(E(w)=T\) 得细灰份额；不传粗格标量）；
   - `redirected_return_kg_s = 0.0`、`redirected_fuel_out_kg_s = 0.0`；
   - `iteration=1`、`consistency=False`、`adiabatic=False`、`solver=SolverConfig()`（闭合 A、已冻结配置）、`fly_ash_fraction=1.0`、`bed_exchange_factor=1.0`、`wall_kw_bed_ratio=1.0`、`r8_rate_scale=1.0`。
   此调用必须走完整的细网格生产路径：带 `fuel_feed_balance_index=14` 的 `bed_downflow()`、`_release` 的湿/干燃料沿输运与干燥热解、`_drain_terms` 的底格排灰、`_frozen` 的细网格壁损系数与 `update_fine_share` 的灰平衡；不得用粗网格冻结量或错维数组替代任何数组。失败（`PrecalcError`、`InertBalanceError`、括号越界、非有限、容量/惰性为负等）即「初始化未通过」，正式运行 0 次。
2. **直接映射守恒与打包往返复核（在 `frozen_init` 取得后）**：
   - **直接映射量**：温度（逐位）、上界面气相出流（逐相逐物种）、床焦炭（按父格、粒级）、自由空间焦炭与灰（按父格、粒级、自由+悬停合计）。直接映射量逐项核对守恒；不得用总体和代替逐父格逐粒级核对。
   - **打包往返门**：以细网格冻结量 `frozen_init` 的 `unknown_slots` 做 `x=pack_state(mapped_state, frozen_init)` → `state_back=unpack_state(x, frozen_init)`，再与原映射态逐字段比较。凡映射态中的正库存未被任何未知槽承载（`free_absent`/`hover` 掩码缺槽导致丢量）即停止；不得静默丢失。通过后才允许进入 §5 启动门。
   - **重新求得的量**（不直接映射、也不比较其与粗格相等）：未转化燃料 W/P（细网格 `release_distribution` 重求）、床区灰/惰性物、细网格输运系数、壁损、灰平衡细灰份额。报告列出重建前后总量（床焦炭、床未转化燃料、床灰/惰性物、自由空间焦炭与灰、总固体质量、总碳、总灰）及差额来源（映射守恒项 / 细网格释放重求 / 细网格几何容量 / 细网格灰平衡重求），不得强行令重建库存等于粗格，也不得拿初始库存差代替终态外部平衡。
3. **反馈刷新时点**：
   - 上述起点预计算成功后，细网格起点三元组为 `(mapped_state, frozen_init, release_init=result.solid_context.released)`。
   - 启动门通过后，正式求解以**独立的嵌套起点入口** `solve_case(..., nested_start=(state, frozen_init, release_init))` 进入（接口约束见 §7）；入口内立即用 `solid_feedback(state, frozen_init)` 现算反应汇与改送、`holder.drain=frozen_init.drain_ash+frozen_init.drain_char.sum()`、`holder.fuel_return=frozen_init.fuel_down_free_kg_s[-1].sum()`、`holder.release=release_init`、`holder.fine=frozen_init.bed_ash_fine_share`。不得调用 `restart`（ADR 0060 A/B）、不得带 `converged` 标记、不得把该三元组登记为收敛 restart。
   - 正式外层第 1 轮 `_precalc` 即用上述起点反馈重做一次生产预计算（预计算计数 +1），此后每轮沿用现有 driver 生产路径刷新（预计算→内层→外层监测→对齐时的一致性预计算、置零复检；全部由同一生产路径产生，不复制公式、不改反馈时点）。
   - `fuel_feed_balance_index=14` 必须由细网格生产 `precalculate` 显式写入 `FrozenQuantities`；若缺字段、为 None、越界或与几何不符，启动门拒绝。`primary_feed` 与排灰保持 `bed 15`；二次风 `free 13`；燃料质量与燃料焓只加入 `bed 14` 一次。

### 4.4 O₂ 初值下界与冻结态单步探针（2026-12-21 增补第 4 版，待批准）

T48 阶段 C 首轮正式求解（第 2 版，无 O₂ 下界）在外层第 1 轮内层第 1 次迭代以 `DAMPING_FAILED` 停止：31/31 阻尼试探因 O₂ 幂变量 `s<0` 被拒。目标所有者授权在 T48 分支内追加 **至多 1 次** O₂ 初值下界受控复验（不另开新卡）。增补条款如下，优先于 §2–§4 中与 O₂ 初值相关的顺序。定义：**F₀** 为抬升 O₂ 下界后、零反馈（`reaction=zeros(16)`、`previous_drain=0`、`previous_fuel_return=0`、`previous_release=None`、`previous_fine_share=None`、`redirected_return=0`、`redirected_fuel_out=0`）的起点生产预计算结果；**F₁** 为带 F₀ 的 `solid_feedback` 固相反馈（反应汇、改送）与 F₀ 的排灰/燃料回落/释放/细灰份额，按 driver 正式外层第 1 轮 `_precalc` 逻辑重算的冻结量结果。

**(a) 原始守恒门先于抬升。** 原始映射态（§2–§4.3，未施加 O₂ 下界）仍须先通过 §5 全部守恒与打包往返门：维数/形状/格号、父子几何与容量、直接映射守恒、打包往返无丢量、掩码与轨迹、有限非负、灰平衡括号、原方程起点残差可评价。任一项未过即按 §5 失败停止，正式求解 0 次，**不得**先施加 O₂ 下界绕过任何守恒门。该原始启动门在复验中须重做 1 次生产 `precalculate`（计入 §6 累计上限）。

**(b) 独立初值副本上的 O₂ 下界、F₀ 刷新与反馈边界。** §5 门全部通过后，在一份**独立的初值副本**（不改原始 `mapped_state`、不写回 `mapped_state` 或任何冻结量文件）上，对细网格未知向量中所有 `kind=gas_outflow`、物种为 `O2` 且数值 `< 1e-24 mol/s` 的槽位施加 `max(n_O2, 1e-24)`；沿用 ADR 0060 §2 先例。首轮记录确认应覆盖全部 **28** 个槽位（**16 个精确零** + **12 个极小正值**；父态 A 精确零槽位共 8 个：自由空间 `free 1`、`free 2` 共 2 个，床气泡相 `bed 0–5` 共 6 个，延拓 ×2 后为 16 个）。逐项记录槽位名、原值与抬升量（`1e-24 − 原值`），写入复验证据。抬升后对副本做一次零反馈起点生产 `precalculate` 得 **F₀**（按 §4.3 参数，计入生产预计算次数）；F₀ 仍只是嵌套初值，**永不标为已收敛 restart**，不调用 ADR 0060/0062 的 `restart` 路径，不做冷启动回退。**关于 `free_ash_state`**：禁止在复验脚本中额外调用 `free_ash_state` 对自由空间灰库存作预热、覆盖或替换（不叠加自由空间灰预解）；生产 `precalculate` 内部正常的 `update_fine_share`/灰平衡调用链照常保留，不在禁止之列。除此之外唯一变量仅为上述 O₂ 槽位下界：不修改 `hamel/`、残差、有效域、收敛门，不加大阻尼或牛顿迭代上限。

**(c) 冻结态单步探针门禁（对象为正式外层第 1 轮冻结态 F₁；正式求解前强制执行）。**
1. **对象与复现 F₁**：探针不得以零反馈 F₀ 为对象。须按 §7 `nested_start` 的正式首轮逻辑先构造 F₁：以抬升后的状态 `state_raised` 与 F₀ 为输入，调用 `solid_feedback(state_raised, F₀)` 得反应汇与改送；按 `driver.solve_case` 中 `_precalc` 的同一规则取 `previous_drain = F₀.drain_ash + sum(F₀.drain_char)`、`previous_fuel_return = sum(F₀.fuel_down_free_kg_s[-1])`、`previous_release = F₀.solid_context.released`、`previous_fine_share = F₀.bed_ash_fine_share`、`redirected_return/fuel_out = redirect_feedback("A", redirect)`，以 `iteration=1, consistency=False, adiabatic=False, solver=default SolverConfig, fly_ash_fraction=1.0, bed_exchange_factor=1.0, wall_kw_bed_ratio=1.0, r8_rate_scale=1.0` 调用一次细网格生产 `precalculate`（计入 §6 计数）得 F₁ 的 `result.state` 与 `result.frozen`。用 `x1 = pack_state(result.state, result.frozen)` 得到正式牛顿起点。**一致性核对**：记录并核对探针的未知量数/槽位名顺序、冻结量 `FrozenQuantities` 形状、`fuel_feed_balance_index=14`、`secondary_balance_index=13`、`cell_division` 与活动掩码 `hover/free_absent` 与正式首轮一致；不一致即停止。
2. **单步操作**：在 `x1` 与 `frozen = F₁.result.frozen` 上，按生产 driver 的同一变量变换（`build_transform`）、参考尺度 `_scales`、分块 `_blocks`、三层试探规则 `build_rule` 与阻尼索引上限 30（`damping_index_limit`，步长序列 `2^-i`、`i=0…30`）执行：`_at` 取基点残差与可行性（normalized merit = `normalized_merit(residual, blocks)`），组装**一次**分组雅可比（`_grouped_jacobian`，不增加逐列全量回退；若生产首次逐列核验与分组不一致则按生产逻辑处理并记录），调用一次 `_newton_step` 求牛顿方向，再按 `damped_newton` 同一试探逻辑逐级 `_at` 做阻尼试探（不做线搜索矩阵重算、不更新外层、**不写回任何初值或正式求解状态**）。
3. **记录项（起点与首个接受步均记录）**：
   - ① 起点与首个接受步的归一 merit；
   - ② 是否存在可行且使归一 merit 严格下降的接受步；首个接受步的阻尼索引 i、步长 `2^-i`、接受后 merit；
   - ③ O₂ 是否仍为主要限制项：全部被拒试探的首要拒绝原因统计（按原因归类与次数），以及 O₂ 槽位在起点最大残差分量/牛顿步最大分量中的位置；**O₂ 边界拒绝次数**（原因含「幂变量 s < 0」或 O₂ 相关的拒绝数，起点与接受步分别记录）；
   - ④ **k7 自由相灰残差**（`unknown_slots` 中 `zone=freeboard`、`kind=ash`、`size_class=6` 的自由态灰行；对每个自由空间格的 k7 自由灰残差行整体统计）：起点与首个接受步分别记录：归一残差二范数 `sqrt(sum(r_norm^2))`、最大绝对值分量 `max|r_norm|` 及其槽位名、**k7 对总 merit 平方的贡献比例** `sum(r_k7_norm^2) / sum(r_all_norm^2)`（其中 `r_norm` 为 ADR 0012 分块参考流归一后的残差，即 `_normalize(values, blocks)`）；对应格能量残差（k7 自由相灰所在各自由空间格的温度残差归一值，报最大绝对分量及给最大分量的格，另附各格列表）；k7 变化方向（接受步减起点：减小/增大/不变/未评价）；若对试探点因不可评价未取得残差，记「未评价」并保留原因；
   - ⑤ 是否暴露新障碍（见下项定义）。
4. **探针通过判据（可执行定义）**：**通过**当且仅当：在 31 级阻尼回溯（`i=0…30`）内存在至少一个接受步（`_at` 返回 `status=ok`、三层规则可行、接受点所有残差有限且有效域无异常、归一 merit 严格小于起点），且未暴露新障碍。**正常阻尼回溯容许项**：较大步长（较小 i）因有效域/定义域、幂变量边界 `s<0`、三层可行性或试探点不可评价而被拒，随后较小步长（较大 i）可行且严格下降——这是正常回溯，**不得**误判为「暴露新障碍」，只需如实记录拒绝原因统计与接受步索引。**新障碍**指：雅可比组装失败（含差分点不可评价无法构造矩阵）、`_newton_step` 线性求解失败/非有限方向、基点残差或雅可比基点不可评价、接受点非有限或有效域异常、生产首次逐列核验不一致、31 级全部试探被拒而无接受步、或抛出未预期的异常（如 Corella 拒绝、`PrecalcError` 等非试探拒绝）。**单步探针未过即停止：正式求解 0 次，不得缩小/调整探针条件后重试。**
5. **不写回**：探针接受步仅作诊断记录，不更新起点、不写入冻结量/释放/状态文件；正式调用仍为 `solve_case(..., nested_start=(state_raised, F₀.frozen, F₀.release))`（传入抬升后的 F₀ 三元组），由正式外层第 1 轮按同一 F₁ 逻辑自行重算，避免重复推进一次反馈。若探针复现的 F₁ 与正式首轮实际 F₁ 的未知向量/冻结量/掩码不一致，须停止并在报告中列明差异。

**(d) 复验执行预算、预计算细目、留痕与硬止损。**
- **预计算累计细目（总上限仍为 40 次）**：首轮已用 **2** 次 + 复验原始启动门 **1** 次 + 抬升刷新 F₀ **1** 次 + 单步探针复现 F₁ **1** 次 + 正式首轮 F₁ **1** 次 = **6** 次（其中首轮 2 次已消耗，复验本次新增 4 次）；累计后剩余 **34** 次（40 − 6），后续轮次全部生产 `precalculate`（外层刷新、对齐一致性复核、置零复检等）共用，达到 40 次仍继续需要即 `PRECALC_LIMIT`，不增加第 41 次。任何一项（含探针复现 F₁、正式首轮、原始启动门重做）都实报计数，不得漏记或重复计。
- 本次复验**至多 1 次**正式 S16 全炉求解，使用**独立**单调硬墙钟 **180 min（10800 s）**。首轮 `.scratch/t48/s16/` 全部失败记录与证据原样保留、不得覆盖；本次复验证据写入独立子目录 `.scratch/t48/s16_o2floor/`（报告与账本分节对照两次运行）。
- 输入身份与 S16 副本哈希与首轮一致时，允许沿用首轮已落盘的几何探查结果（`.scratch/t48/s16/probe.json`），不重复探查；哈希不一致即停止上报。
- **硬止损线**：本次只给这一次 O₂ 下界复验机会。若单步探针未过，或本次正式求解再次失败（包括被 k7 粗灰残差/灰平衡卡死、`DAMPING_FAILED`、`NOT_CONVERGED`、`DOMAIN_STOP`、`TIMEOUT` 等），立即止损收尾并交付 T48（保住阶段 B 修复与首轮失败记录），**绝不在 T48 内再叠第二次补丁、重试、延拓或冷启动**。
- **成功后的物理判读**：仅当本次正式求解 `CONVERGED` 且 §6 终态核验全部通过（**逐字段检查，任何必需字段缺失（含 `balance.heat_relative is None`）一律判未通过，禁止 `or 0.0` 等缺省替代**）时，才运行 `analyze.py` 产出五组物理诊断、共同物理控制体聚合、七项湿基对照与预登记分流结论；否则按硬止损只交付失败诊断（单列 k7 灰残差与对应能量残差表现），**禁止填物理对照表或下机制结论**。
- **代码预算放宽与步骤 2 文件范围**：目标所有者 2026-12-21 授权全卡净增代码上限由 800 行放宽至 **900 行**；`run_s16.py` 若需超过 360 行，上限同步放宽至 **420 行**；`hamel/` 保持**零新增**（维持 11,146 行、全卡 `hamel/` 净增 53 行，不突破 60 行停止线）。步骤 2 允许修改：`run_s16.py`、专项测试文件，以及 **`analyze.py` 的最小修改**——仅允许增加/调整复验输入目录参数与独立输出文件路径参数（例如支持从 `.scratch/t48/s16_o2floor/` 读取、避免硬编码首轮失败目录 `.scratch/t48/s16/`）、以及收紧终态数值门核验逻辑（必需字段缺失含 `heat_relative=None` 判失败）。全部增行计入同一 900 行预算。步骤 2 的专项测试须覆盖 28 槽位抬升记录、原始守恒门先于抬升、冻结态 F₁ 单步探针门禁（含正常回溯不算新障碍、探针未过正式求解 0 次）、以及 `analyze.py` 终态字段缺失判失败。

## 5. 启动门（初始化通过判据；不要求满足终态收敛门）

任一项不满足即记为「初始化未通过」、正式运行 0 次、保留首个失败位置与诊断，不得裁剪、忽略或换冷启动。全部通过后才允许按 §4.4（若执行 O₂ 初值下界复验）施加下界、刷新起点并通过单步探针，再调用正式求解 1 次。

| # | 检查 | 固定分母与容限／判据 |
|---|---|---|
| 1 | 输入身份与工况副本 | 9 份父态输入哈希与 T41 账本/登记值一致；S16 副本仅 `cell_heights` 改变且哈希记录；否则退出码 2 |
| 2 | 维数、数组形状与格号 | 细网格 `n_bed=n_free=16`、`n_class=7`、气相物种数 **13**；`bed_gas_mol_s` 形状 **`(16,2,13)`**、`freeboard_gas_mol_s` 形状 **`(16,13)`**、`bed_temperature_k`/`freeboard_temperature_k` 各 `(16,)`；5 个固相数组 `bed_char_kg`、`freeboard_char_free_kg`、`freeboard_char_hover_kg`、`freeboard_ash_free_kg`、`freeboard_ash_hover_kg` 均为 **`(16,7)`**；`fuel_feed_balance_index=14`、`secondary_balance_index=13`（全炉下标 13）、一次风与排灰在床区 15（全炉 31）；不满足即失败 |
| 3 | 几何配对与容量 | 父子高度并集差 ≤ \(10^{-12}\) m；探查 \(M_j>0,V_p>0\)；床焦炭 \(C_{j,k}\le M_j\)；自由格固体体积 ≤ \((1-\varepsilon_{mf})V_p\)；任一超限即「容量不足」 |
| 4 | 直接映射守恒 | 温度逐位相等；气相上界面出流逐相逐物种相对差 \(\le10^{-12}\)，分母 \(\max(|F_{\rm parent}|,10^{-15}\,\mathrm{mol/s})\)；床焦炭与自由空间焦炭/灰按父格粒级合计相对差 \(\le10^{-12}\)，分母 \(\max(|m_{\rm parent}|,10^{-15}\,\mathrm{kg})\)；打包往返逐分量相对差 \(\le10^{-12}\)（同分母）且无正库存落到无槽状态；分配后床焦炭各粒级总量与父态一致 |
| 5 | 掩码与轨迹 | 细网格 `hover/free_absent` 为探查所得；正库存均有合法承载槽；`slot_absent_transfer_mass` 与 `mask_incompatible_mass` 已逐项记录；`m_dot_ab[-1]=0`、床/自由输运系数有限非负；否则「正库存无合法承载槽」或掩码失败 |
| 6 | 有限与非负 | 状态、冻结量、release 全部有限；映射库存严格 ≥0；细网格 `m_inert = M_fine − 细焦炭 − 细未转化燃料` 全部 ≥0（无容差；负即「负惰性库存」停止）；不得置零截断 |
| 7 | 灰平衡括号 | 起点生产预计算 `update_fine_share` 成功返回；记录 \(T=\phi\dot M_A\)、\(E(0)\)、\(E(1)\)、\(w_f\)，要求 \(E(0)\le T\le E(1)\)（同 ADR 0055 容差）；求根失败/粗灰带出超目标/细灰不足即失败 |
| 8 | 有效域与起点残差 | 用 `evaluate_residual(pack_state(mapped_state, frozen_init), frozen_init)` 评价原方程；必须可评价、有限、通过自由空间有效域（含体积、最小粒级悬停灰域等）；记录三块初始残差原始值与归一值（气/固/能分母 `_references` 的 \(\dot N_{\rm ref},\dot m_{\rm ref},\dot Q_{\rm ref}\)）。不要求过 `residual_tolerance`，只要求可评价与有限 |
| 9 | 反馈与预计算记录 | 起点 `frozen_init.fuel_feed_balance_index==14`；release 形状（cells 轴 32、粒级轴 7、自由/悬停拆分轴 16）与 `n_free=16` 切分一致；**`cell_division` 取自起点生产预计算返回的 `result.reported["cell_division"]`**，应为 `"16×0.075 m + 16×0.14375 m"`（不从 frozen 直读）；记录底格残差（ADR 0009 报告量，不要求过终态门）、细灰份额与预计算耗时 |

## 6. 正式运行配置、预计算次数上限与失败条件

- **求解配置**：沿用默认 `SolverConfig`（不改阻尼、容差、门限或冻结配置）：`outer_round_limit=100`、`nu_max=200`、`damping_index_limit=30`、`residual_tolerance=1e-6`、`stock_roundoff_relative=1e-12`、`outer_temperature_tolerance_k=0.1`、`outer_relative_tolerance=1e-4`、`element_balance_tolerance=1e-3`、`energy_balance_tolerance=5e-3`；闭合 A，各诊断倍率 1.0；不传任何 restart/延拓/倍率/交换系数/壁损比/冷启动回退；`nested_start` 的起算参数见 §7（`phi_init=phi=1.0`、`switching=False`、`gate_from=2`、`switch_at=None`）。
- **预计算次数上限**：细网格几何探查（前段，不调用 `precalculate`）至多 **1** 次；阶段 C 全部生产 `precalculate` 调用累计至多 **40** 次。若按 §4.4 执行 O₂ 下界复验，累计细目固定为：首轮已用 **2** + 复验原始启动门 **1** + 抬升刷新 F₀ **1** + 单步探针复现 F₁ **1** + 正式首轮 F₁ **1** = **6** 次，剩余 **34** 次供后续外层刷新、对齐一致性复核、置零复检使用；达到 40 次仍继续需要预计算即停止，记 `PRECALC_LIMIT`，不增加第 41 次。首轮 2 次、复验新增 4 次均须逐次落盘计数。
- **计时与证据**：`run_s16.py` 在首次细网格数值构造前启动单一单调计时器；在 `finally` 中恢复任何计时包装（`signal.setitimer`、函数包装）。逐次/逐轮增量写入 `.scratch/t48/`：几何探查（单列）、起点预计算与子项（`_adaptive_bed`、`_segregate`（内含 `account_freeboard` 只列不重复计时）、`_release`、`update_fine_share`）、每轮外层预计算耗时与子项、牛顿步数与耗时、接受步长分布、O₂ 边界拒绝数、外层四项（温度/固体流/库存/气相）变化、灰平衡（\(T,E,w_f\), 相对差）。初值、额外一致性复核与收尾检查单列；嵌套子项不重复计时。每完成一步/一轮即落盘，超时或停止时保留最后完成轮和当前阶段。
- **失败即停止（不重试、不补救）**：① 初始化任一启动门失败（含探查/起点预计算失败、容量不足、无合法承载槽、负惰性库存、打包往返丢量、灰括号失败、残差不可评价）或 §4.4 单步探针未过；② `PRECALC_LIMIT`；③ 正式运行出现 `NOT_CONVERGED`、`DOMAIN_STOP`、`DAMPING_FAILED`、内层 `nu_max`、外层超过 100 轮、`TIMEOUT`、异常退出或 Corella 检查线拒绝；④ 终态任一核验未过；⑤ 累计墙钟达到 10800 s。任一发生立即停止并如实交付：正式运行调用次数（0 或 1）、首个失败位置/轮次与诊断；**未取得合格数值解时只作失败诊断，不得填物理对照表、不得给验收结论或机制判断**，也不得抹去阶段 B 已通过的修复回归。
- **终态核验（全部通过才可进入物理判读）**：原方程气相/固相/能量三块残差按 ADR 0012 归一与阈值；外层对齐与最终一致性复核；ADR 0009 床底固体守恒残差；灰平衡（\(|E-T|/T\) 阈值沿用 ADR 0055 的 1e-4）；非负（按 ADR 0054 第 3 层与 ADR 0009 有效域，无截断）；自由空间有效域；Corella 950 °C 检查线；外部 C/H/O 元素与总能量平衡（`SolverConfig` 容差）；总壁面散热 21.7 kW 相对差 ≤1e-4。任一未过仅作失败诊断，禁止验收或机制判断。终态核验须逐字段严格判定：`ratios`/残差三块、`balance`、`nonnegative`、`heat_relative`、有效域/Corella/元素/总能量等任何必需字段缺失或为 `None`（尤其 `balance.heat_relative is None`）一律判未通过，禁止以 `or 0.0` 或缺省值视为通过。
- **结果地位（批准附约束）**：本路径只提供 S16 的一次守恒嵌套初值与一次正式求解；映射态只作初值，永不标为已收敛 restart。一次 S16 仅作预登记敏感性，不能证明网格收敛或解唯一，不据此更换默认 8+8 网格。未获本 ADR 明文批准前，不实现第 2–4 节的映射、不写 `run_s16.py` 的映射逻辑、不启动几何探查或任何细网格数值构造。

## 7. 界面、起算参数与代码预算

- **`nested_start` 与 `restart` 互斥**：`solve_case` 新增独立入口参数 `nested_start=(state, frozen, release)`（默认 `None`）；若同时传入 `restart` 与 `nested_start`（两者均非 `None`），在构造 holder、调用预计算或求解之前立即报错拒绝（如 `AssemblyError`/`ValueError`，不得静默择一或忽略其一）。未传 `nested_start` 时原 `restart` 与默认路径逐位不变。
- **起算参数固定**：使用 `nested_start` 时显式固定 `phi_init = phi = 1.0`（校验工况 `case_phi == 1.0`，不等即拒绝）、`switching = False`、`gate_from = 2`、`switch_at = None`；不经过 ADR 0056 的 `phi_init = min(phi, 0.3)` 切换分支，也不进入 ADR 0060 的 A/B 热启动判定。`restart` 缺省 `None` 时路径不变。
- **诊断与来源**：入口设置 `outcome.diagnostics["nested_initial"] = {"converged_restart": False, "mapped_initial": True, ...}`，记录 `phi_init=1.0`、`switching=False`、`gate_from=2`、`switch_at=None`、来源三元组形状/格号/哈希与 `cell_division`；不调用 ADR 0060 A/B 路径，不写任何收敛标记，不把映射态或起点三元组标为已收敛 restart。起点三元组必须为细网格同一次生产预计算写出；形状/格号/`fuel_feed_balance_index=14`/哈希不匹配即拒绝。若最终不需要改 `driver.py`，则用同等的独立入口完成相同约束并在此登记；不得把跨网格映射代码写入 `hamel/`。
- **代码预算（2026-12-21 扩权后）**：阶段 A/B/C 首轮交付后，`hamel/` 11,146 行（全卡 `hamel/` 净增 **53**，停止线 60，总量上限 11,400）；代码合计净增 800 行（`hamel/` 53 + 专项测试 273 + `run_s16.py` 332 + `analyze.py` 142）。目标所有者 2026-12-21 授权放宽：全卡净增代码上限 **900 行**，`run_s16.py` 若需超出 360 行则上限放宽至 **420 行**；`hamel/` 保持**零新增**（不得突破 60 行停止线或 11,400 总量）。步骤 2 允许修改 `run_s16.py`、专项测试文件与 `analyze.py`（仅限 §4.4(d) 所述最小修改：复验输入/输出路径参数与终态逐字段核验），全部增行计入同一 900 行预算；超出上限或需突破 `hamel/` 停止线立即停下上报。
- **报告脚本**：`reports/t48-feed-cell-alignment-and-s16-grid-refinement/run_s16.py`（首轮 332 行；增补后上限 **420 行**）负责输入门、§2 温度/气相延拓与粒径输入、§3 `initial=False` 几何探查、§4 守恒分配、起点预计算、直接映射/打包往返复核、启动门、§4.4 O₂ 下界抬升/刷新/单步探针、一次正式求解、计时与证据落盘（首轮证据 `.scratch/t48/s16/`；O₂ 下界复验证据 `.scratch/t48/s16_o2floor/`）；`analyze.py`（首轮 142 行，≤360；步骤 2 允许最小修改：仅增复验输入目录与独立输出文件路径参数、收紧终态数值门逐字段判定含 `heat_relative=None` 判失败）只在数值门全过后做五组诊断、共同物理控制体聚合与分流判据，失败时只输出失败诊断；跨网格守恒映射只在 `run_s16.py`。两者均保留可复现入口，不改 `data/`、既有报告或已批准物理 ADR。

## 8. 批准与修订记录

- 2026-12-21 执行者起草（第 1 版），`status: proposed`。
- 2026-12-21 按目标所有者/审查四点意见修订第 2 版（仍 `status: proposed`，未获批）：① §1/§5 修正气相物种数 13、数组形状 `(16,2,13)`/`(16,13)`、固相 `(16,7)`×5（含床焦炭）、二次风全炉下标 13、`cell_division` 取自 `result.reported`；② §2–§4 重排为“父态温度与逐相气相延拓及粒径输入 → `initial=False` 几何探查 → 固相守恒分配与正式起点预计算/复核”；③ §4.2 统一先处理 `T=0` 防除零，并记录因子格无合法槽导致的跨子格质量转移 `slot_absent_transfer_mass`；④ §7 明确 `nested_start`/`restart` 互斥及固定 `phi_init=phi=1.0`、`switching=False`、`gate_from=2`、`switch_at=None`，并登记剩余代码预算（全卡 526 行、`hamel/` 24 行）。
- **2026-12-21 批准记录**：目标所有者明确批准 ADR 0064 第 2 版，状态转为 `accepted`，正式解锁 T48 阶段 C（至多 1 次 S16 求解、180 min 单一硬墙钟、预计算总计 ≤40 次）。批准范围仅限本 ADR 已固定的求解手段、启动门与失败条件；不改变模型方程、容差、默认 8+8 网格，不构成网格收敛或解唯一证据。
- **2026-12-21 第 3 版增补（提交审查后未获批准；已由第 4 版取代，`status: proposed`，未获批前不执行）**：T48 阶段 C 首轮正式 S16 求解以 `DAMPING_FAILED` 失败（31/31 阻尼试探因 O₂ 幂变量 `s<0` 被拒；根因是父态 A 自由空间 `free 1/2` 与床气泡相 `bed 0–5` 精确零 O₂ 出流延拓后共 16 个精确零槽位、连同 12 个极小正值共 28 个 `<1e-24 mol/s` 槽位；父态床气泡相 `bed 6=2.694e-36`、`bed 7=1.351e-9`，并非全零）。目标所有者正式授权在 T48 分支内追加一次 O₂ 初值下界受控复验，不另开新卡。本次增补：① 新增 §4.4：原始守恒门先于抬升、独立初值副本上对全部 `<1e-24` O₂ 出流槽位施加 `max(n_O2, 1e-24)` 并逐项记录槽位名/原值/抬升量及刷新起点预计算与反馈、正式求解前强制冻结态单步探针（含 O₂ 主要限制项与 k7 灰残差方向记录，探针未过正式求解 0 次）；② 复验至多 1 次正式 S16 求解、独立 180 min 单调硬墙钟、生产预计算阶段 C 累计 ≤40 次、首轮失败证据原样保留、复验落盘 `.scratch/t48/s16_o2floor/`、硬止损（探针或求解任一失败即止损交付，不再叠第二次补丁）；③ 代码预算放宽为全卡净增 ≤900 行、`run_s16.py` 上限 ≤420 行、`hamel/` 零新增；④ §7 与 §5/§6 相应更新。待审查批准后按步骤 2 仅修改 `run_s16.py` 与专项测试。
- **2026-12-21 第 4 版增补（按 Codex 审查 5 项意见修订，仍 `status: proposed`，未获批前不执行）**：对第 3 版作 5 处修订：
  1. [P1-1] §4.4(c) 单步探针对象改为正式外层第 1 轮冻结态 **F₁**：明确 F₀/F₁ 定义；探针须按 driver 逻辑复现 F₁ 并以 `pack_state(result.state, result.frozen)` 得正式牛顿起点；核对未知向量、冻结量、槽位顺序与掩码；接受步仅诊断不写回，正式 `solve_case(..., nested_start=...)` 仍传抬升后 F₀ 三元组。
  2. [P1-2] §4.4(d)/§6 明确累计 40 次细目：首轮 2 + 复验原始启动门 1 + 抬升刷新 F₀ 1 + 单步探针复现 F₁ 1 + 正式首轮 F₁ 1 = 6，后续剩余 34；§4.4(b) 的 `free_ash_state` 限定为禁止额外调用预热/覆盖，保留生产 `precalculate` 内部正常灰平衡调用链。
  3. [P1-3] 放行步骤 2 对 `analyze.py` 的最小修改（仅增复验输入目录与独立输出路径参数、收紧终态逐字段核验含 `heat_relative=None` 判失败），并在 §4.4/§6/§7 明确缺失字段一律判未通过，禁止 `or 0.0`。
  4. [P2-1] §4.4(c) 给出探针通过的可执行定义：正常阻尼回溯中较大步长有效域/边界拒绝、较小步长可行且 merit 严格下降且接受点无异常，允许通过；不误判为「暴露新障碍」。
  5. [P2-2] §4.4(c) 起点与首个接受步均记录 k7 自由相灰残差归一二范数及最大分量、k7 对总 merit 平方贡献比例、对应格能量残差与 O₂ 边界拒绝次数。
