# T49 报告：气相冷启动初值与实际释放分布自洽性及 S16 验证

| 项 | 内容 |
|---|---|
| 任务卡 | [`docs/tasks/T49-gas-initialization-release-consistency.md`](../../docs/tasks/T49-gas-initialization-release-consistency.md)（PR #222） |
| 执行分支 / 起点 | `task/T49-gas-initialization-release-consistency`；基线 `origin/main` `72d9a4f86fec4ac2bf4b2ef9e3de41a34b768641`（已确认含 T48 交付记录 `9b6fccd`） |
| 日期 | 2026-12-23 |
| 执行阶段 | **阶段 A（只读审计）已完成；答卷审查通过、ADR 0065 已批准转 accepted；阶段 B（实现 + 合成测试）完成；阶段 C（冻结快照 P0/P1 回放）已执行并在 P1 起点不可评价处熔断停止；阶段 D 未开始**（未执行全炉求解；正式求解 0 次、新增预计算 0 次；未提交 PR） |
| 交付文件 | [`refs/hamel/answers/T49-gas-initialization.md`](../../refs/hamel/answers/T49-gas-initialization.md)、[`docs/adr/0065-gas-initialization-release-consistency.md`](../../docs/adr/0065-gas-initialization-release-consistency.md)、`hamel/solver/{precalc,initial}.py`、`tests/test_t49_cold_start_gas.py`、本目录 `run_t49.py`（审计/回放入口）、`ledger.json`、`report.md` |

## 0. 结论摘要

1. **证据身份通过**：`.scratch/t48/s16_coldstart/` 7 个文件齐全，SHA-256 已登记；T48 账本的 9 份输入当前全部 `OK`；S16 工况副本 `.scratch/t48/s16_case.json` 哈希 `95c3ce55…` 与 `stage_c_run.json` 一致，与 `data/cases/vtt_pressurized.json` 仅 `cell_heights` 不同（16×0.075 m + 16×0.14375 m）。
2. **首轮状态与 T48 记录一致**：`state.npz` 的 `x` 与 `failure.npz` 的 `x` 逐位相同；`dx` 为空、首轮内层 `iterations=1`、`trials=0`、无接受步，确认为**第一次迭代、尚未更新**的状态。`evaluate_residual(x, frozen, ledger=True).values` 与 `failure.npz` 的 `F` 逐位相同；三块归一残差 **0.284393 / 0.001153 / 0.184318**、merit **0.338901** 复现。
3. **数据流与当轮源项一致**：初值构造 5 次生产预计算（首预计算 + 4 次“固相牛顿 → 预计算”交替环）；`_pyro_flows(release)` 与 `frozen.pyro_bed_mol_s`/`pyro_freeboard_mol_s` 逐位相同，焦炭/灰生成数组与冻结量逐位相同；用 `frozen` 显式源重建的 624 个气相残差槽与 `failure.npz` 的 `F` 最大差 ≤ `5.6e-17 mol/s`。5 次预计算中实际释放已进入冻结源项，但气相初猜仍是平衡基底 + 规则焦油，未随释放更新。
4. **初值构造的两处自洽缺陷**：
   - `_initial_tar` 的 `rows[:feed_full+1]`（`feed_full=30`）只覆盖全炉下标 0–30，漏掉最底床格 `bed 15`（全炉 31）：`bed 15` 的 `C6H6`/`C10H8` 初值只剩平衡组成 `1.6445e-13` / `1.01215e-20 mol/s`，而同轮 `pyro_bed_mol_s` 为 `1.3245e-3` / `1.89357e-3 mol/s`。`row 1010` 唯一全零行即由此产生：对数扰动 \(\Delta x\approx6.94\times10^{-27}\) 被残差 `1.89e-3` 的舍入（间距 `2.17e-19`）吞掉，整行导数为 0；`row 1009/1022/1023` 同源且行/列范数在阈值下。
   - T48 初值构造中，首预计算用“不含焦油”的平衡气得到 `feed_to_suspension=0.5969596503`，后续预计算用“含焦油”的状态气得到 `0.6665281429`；而首轮残差使用 `frozen.feed_to_suspension=0.6665281429`，初始床气分相使用 `0.5969596503`；`u0` 最大相对差 **1.267%**（`1.27249 → 1.28861 m/s`）。这是临时气与冻结系数滞后的实证，ADR 0065 临时气去除规则焦油以避免该分裂并登记新滞后。
5. **13 物种全格建账完成**：按自由空间 16 格 + 床区 16 格×2 相共 624 个气相槽（mol/s）列出平衡基底、旧焦油附加、一次风/蒸汽/吹扫、二次风、干燥水/热解气/焦油（`pyro`）、相邻格来流、相间交换、反应净源、初始出流与原方程残差；全表见 `ledger.json` `stage_A.gas_accounting.slots`。内部交换成对抵消（最大绝对值 `9.02e-17 mol/s`）；全炉残差求和与“全部边界+释放+反应−顶格出口”吻合（最大差 `5.55e-17 mol/s`）。平衡组成是全局绝热平衡，无法唯一拆成各股进料来源，本报告不虚构分项。
6. **雅可比审计**：1032×1032、全部有限；**零行 1 个（`row 1010`）、零列 0 个**。原始矩阵在相对阈值 `1e-12` 下秩 **946/1032**（阈值从 `1e-14` 到 `1e-6` 时秩 979/946/753/373/64）；按 `R·J·C` 缩放后秩 **1028/1032**（1e-14 与 1e-12 均 1028；1e-10/1e-8/1e-6 为 1001/973/786）。T48 账本的最大奇异值 `1.0407e8`、最小奇异值 `7.788e-24`、条件数 `1.336e31` 与 `np.linalg.svd(..., compute_uv=False)` 一致；`full_matrices=False` 路径给出不同尾部奇异值（`6.84e-9`、`4.19e-12`），但两路径的阈值秩完全一致。秩亏不等于缺方程数：所有 1032 槽都有原方程，唯一全零行是导数被舍入吞掉；原始阈值的 86 维亏缺包含 48 个 `C2H4` 小行与 4 个 `bed 15` 焦油行，缩放后 4 维亏缺集中在 `bed 15` 的 `C6H6/C10H8` 两相槽。
7. **阶段 A 后的审批与转正（已完成）**：2026-12-23 阶段 A（提交 `22cf8fc`）审查通过，原文答卷获批准，ADR 0065 转 `status: accepted`；授权连续推进阶段 B、C，并在阶段 C 门禁处暂停汇报，未授权阶段 D、不提交 PR。按审查意见完成文档小修：ADR 状态转正；第 3 节改为“仅替换 `result.state` 的气相数组，其余字段与本次 `construct` 结束态逐位相同”；删除第 2 节 `(5th=15)` 笔误；第 3 节 `route` 改 `restart`；本报告 §2.2 删除重复 `CO2`；ADR 审查记录补批准与范围登记。
8. **阶段 B 实现（已完成）**：`hamel/solver/precalc.py` 新增唯一共用纯函数 `cold_start_gas(frozen)`（13 物种统一的无反应输运累加：床区自底向上逐格累加释放+一次风并按 `feed_to_suspension` 分相，床顶合流后自由空间自底向上累加释放+二次风于 `secondary_balance_index`；零源/零入口 `Ar` 保持精确 0 且不变换；非法输入抛 `PrecalcError`）；删除 `_initial_tar`，`_initial_inventory` 构造循环临时气只用平衡基底（消除 `0.59696→0.66653` 分相分叉）；`initial.construct` 在固相交替结束后用最后同轮冻结量调用 `cold_start_gas` **一次**，仅替换 `result.state` 的两组气相数组，不改变固相/温度/冻结量/释放/记录/交替判据；不改 `newton.py`、`driver.py`、残差、变换、容差等冻结边界。`tests/test_t49_cold_start_gas.py` 4 项合成测试覆盖 S16 拓扑（进料上方与底格释放）、8+8 拓扑、零源 Ar 精确 0 不变换、非反应质量守恒（顶格出口=全部边界+释放）、分相份额一致、源随位置移动、物种置换等价、二次风阶跃与下方无该输入、痕量源、3+5 非均匀格数、非法输入与 `construct` 仅替换气相数组；默认集无本地快照依赖、不跑全炉。旧 `tests/test_initial_state.py` 中 `_initial_tar` 两项过期测试随函数删除。
9. **阶段 C P0 结果（在起点残差评价处熔断）**：对 T48 冻结快照用 `cold_start_gas(frozen)` 生成新气相初值（`frozen.pkl`、`release.pkl` 哈希不变；只替换气相出流，其余 7 个状态字段逐位相同；掩码 `hover/free_absent` 形状与格号不变）。**新起点的原残差在 `evaluate_residual` 内不可评价**：`hamel/solver/residual.py:713` 的 `_particle_k` 抛出 `TrialNotEvaluable: 式 (5.22) 的颗粒温度没有和膜温对齐`。首个失败调用为床区 `b=0` 悬浮相 `k4`（`d=5.928e-4 m`，`T=1073 K`，`c_O2=6.25367 mol/m³`）；冻结的 `coupling_max_iterations=16` 固定点迭代单调逼近但第 16 次差 `0.08998 K`，仍大于 `coupling_tolerance_k=1e-3 K`（轨迹见 `.scratch/t49/p1_start_diagnosis.json`）。因此**初始分块残差、完整 1032×1032 雅可比、零行/零列与缩放矩阵 `R·J·C` 秩、`row 1010`/床底 4 焦油槽位导数均无法在 P0 取得**（不是已测得零行=0 或满秩；是评价阶段提前报错）。已定量登记 ADR 0065 §6 要求的滞后与床底 O₂：冻结 u0 床底旧 `1.272486 m/s` → 新 `0.904308 m/s`（-28.93%），床底总摩尔流旧 `1.260264` → 新 `0.895622 mol/s`（-28.93%），床区全部格相对差最大 28.93%；冻结 `k_bd_per_s` 未重算；床底两相 `y_O2=0.150523`（`c_O2=8.4365 mol/m³`），床顶 `y_O2=0.111583`（`c_O2=6.2540 mol/m³`）；新初始床底 4 焦油槽 `C6H6/C10H8` 悬浮相 `8.828254e-4 / 1.262120e-3`、气泡相 `4.416879e-4 / 6.314533e-4 mol/s`（`row 1010` 从 `1.01215e-20` 变为 `1.26212e-3 mol/s`，与源项 `1.89357e-3` 同量级；旧 T48 初始 `O2` 残差归一值 `0.07509/0.03757`）。
10. **阶段 C P1 结果（熔断停止，未进入阶段 D）**：在未修改的 `newton.py` 上按生产首轮内层入口及默认 `SolverConfig()`（`build_transform` 起点、分组雅可比+首次逐列核验、三层规则、无投影）调用 `damped_newton`：起点 `_at` 因 `evaluate_residual` 抛 `TrialNotEvaluable` 即返回 `NOT_CONVERGED`「初值不可行或残差不是有限数」，`iterations=0`、无分组雅可比、无阻尼试探、无接受步，其余 `P1 elapsed 0.010 s`。按熔断条件立即停止；失败诊断已保存 `.scratch/t49/{p1_failure.npz,p1_failure_state.npz,p1_failure_diagnostic.json,p1_journal.json,p1_start_diagnosis.json}`。根因是 ADR 0065 无反应输运初值把一次风 O₂ 带到全床（高 `c_O2`），使冻结残差的颗粒温度–膜温耦合固定点（`coupling_max_iterations=16`）在起点就不对齐；不是方程缺行/雅可比奇异/阻尼失败，也不修改 `newton.py`、残差、容差或初值规则来绕过。阶段 D 未解锁未执行，正式求解 0 次。

---

## 1. 阶段 A · 证据身份、软件环境与首轮状态

### 1.1 证据快照与输入哈希

| 文件（`.scratch/t48/s16_coldstart/`） | 字节数 | SHA-256 |
|---|---:|---|
| `failure.npz` | 8,746,282 | `5b115a84988c01a00796ee87445942cc091f31ae7f51ae9705a41d876f8532c2` |
| `frozen.pkl` | 31,922 | `45779a5738a884785a57f5cb3c36d1516f959235c462deff78f7ca3242eda41b` |
| `progress.json` | 84 | `93d910aa05287b398cfac402dd38b3c2728111f2f2d16bbc1476853566c752dc` |
| `release.pkl` | 27,296 | `70d0db8dab591afa8f6b3b7dc71c9e832fd411fc958451013c7a6711d537bcac` |
| `run.json` | 568,787 | `58f511425bd4b31e3c29e3bda6a16946a7aa01365c3501bc2593759b5b8bcd5e` |
| `stage_c_run.json` | 3,991 | `6fd4a39c84391dccaf7a0190d7b9ef3f34f079d3f93f8af48e567aed0fd638de` |
| `state.npz` | 8,512 | `799ab2523a9d04038a008a39527ca232b3d38ae8a807a090bf5722b04734c3c8` |

- 9 份输入（`stage_c_run.json.inputs`）当前实际 SHA-256 全部等于 `expected`（`status=OK`）；包括 `data/cases/vtt_pressurized.json` `0cf281c9…`、`.scratch/t31/{state.npz,frozen.pkl,run.json}`、`.scratch/t35/1x/release.pkl`、`.scratch/t40-hotstart/{state.npz,frozen.pkl,run.json,release.pkl}`。
- `.scratch/t48/s16_case.json` SHA-256 `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6` 与 `stage_c_run.json` 一致；与原工况相比仅 `shared.cell_heights.value` 改为 `[0.075]×16 + [0.14375]×16`。
- T48 账本 `cold_start_reverification` 的状态、轮次、预计算计时（95.67/108.90/108.31/108.23/107.84 s，合计 529.0 s）、初值 4 环残差、失败诊断与快照一致；T48 账本 SHA-256 记入 `ledger.json`。
- 软件环境：Python 3.9.6、NumPy 1.23.5、macOS 26.7.1（arm64）；所有数值命令在 Cursor 沙箱外运行（`caffeinate -i .venv/bin/python ...`），未改 `OPENBLAS_NUM_THREADS`，未写 workaround。

### 1.2 槽位名与顺序

- 未知量 1032 个：气相出流槽 **624**、固相槽 **376**、温度槽 **32**；`unknown_slots` 顺序先自由空间自顶向下（衡算下标 0..15），再床区自顶向下（0..15）；每格先气相（床区悬浮相 13 物种后气泡相 13 物种；自由空间 13 物种），再温度，再各粒级焦炭/灰（按遮罩）。首槽 `freeboard[b=0,geo=15].gas_outflow.gas.CO`，末槽 `bed[b=15,geo=0].char.bed.k7`；名字唯一。
- `frozen.pkl`：`n_bed=16`、`n_freeboard=16`、`n_class=7`、`fuel_feed_balance_index=14`、`secondary_balance_index=13`、`feed_to_suspension=0.6665281429187337`。
- `state.npz` 的 `x` 与 `failure.npz` 的 `x` 逐位相同；`failure.npz` 的 `dx` 长度 0；`run.json` 第 1 轮 `rounds=1`、`iterations=1`、`iterations[0]` 中 `trials=0`、`rejected_trials=0`、`merit=0.33890087168109995`、雅可比组装后求解即 `Singular matrix`。因此首轮没有接受步，失败态即初值构造末端状态（未更新）。
- 初值构造记录：4 个交替环，固相残差 `3.679989e-7 → 4.204492e-10 → 1.303577e-10 → 1.644826e-8`，末态床区焦炭合计 `3.044550 kg` 与 `state.npz` 解包后的 `bed_char_kg.sum()` 一致（差 < `1e-12 kg`）；`progress.json` 记录 `production_precalc=5`、`formal_runs=1`、剩余墙钟 `10109.54 s`（T48 运行 712.50 s < 10800 s）。

---

## 2. 阶段 A · 数据流追溯：`_flows → _initial_inventory/_initial_tar → _release → _pyro_flows → _frozen → construct`

### 2.1 首预计算与临时气量

- `_equilibrium(case, adiabatic=False)`：`T_ad=971.520010 K`，`T_init=min(max(T_ad,1073),1273)=1073 K`；`total_mol_s=1.831038174`，`primary_total=0.823647680`（一次风+蒸汽+吹扫氮），`secondary_total=0.373030745`，`kept=total·primary/(primary+secondary)=1.260263670`；`y_ad` 中 `Ar=0`、`C6H6=2.18595e-13`、`C10H8=1.34536e-20`、`O2=2.18328e-23`（其余物种见 `ledger.json`）。
- `_flows(initial=True)`：床区 16 格均为 `kept·y_ad`；自由空间衡算下标 0..13（二次风格及上方）取 `total_mol_s·y_ad`，14、15（二次风下方）取 `kept·y_ad`；`u0=1.27249 m/s`（16 个床格相同）。
- `_initial_inventory`：床区按首预计算得到的 `feed_to_suspension=0.5969596503` 把 `flow.bed_mol_s` 分到悬浮相/气泡相；自由空间直接取 `flow.free_mol_s`。随后 `_initial_tar` 仅对 `C6H6`、`C10H8` 按 T_init 热解产率（`0.59778389`、`0.85461394 mol/kg waf`）写入全炉下标 `0..30`（进料格 `bed 14` 全炉 30 以内），返回 `rows[16:]`/`rows[:16]`：床区非零行为 0..14（`bed 15` 缺失），自由空间 16 格全部非零。床区初始焦油总和（悬浮相加，按 old 分相份额）：`C6H6 0.098602`、`C10H8 0.140965`；自由空间：`C6H6 0.105176`、`C10H8 0.150363`；每格均匀。
- 用 `share_init=0.5969596503`、`y_ad` 与旧 `_initial_tar` 公式重建初始气相，与 `state.npz` 解包结果最大差：床悬浮相 `5.55e-17`、气泡相 `2.78e-17`、自由空间 `1.39e-17 mol/s`（确认初始状态就是旧公式产物）。

### 2.2 固相交替中的预计算与滞后

- `construct` 首预计算（#1）用临时气（平衡+规则焦油）给出初始固相、释放 `release#1` 与 `frozen#1`；随后 4 个环各执行 `solve_solids` 与一次预计算（#2–#5）。#2–#5 调用 `_precalculte(previous=state)`，`_flows(initial=False)` 读取 `state.bed_gas_mol_s`（仍为初值气，含规则焦油），故床区总流从 `1.260263670` 升至 `1.276234830 mol/s`（0..14 格；底格仍 `1.260263670`），`u0` 升至 `1.28861 m/s`（0..14 格，底格不变），最大相对差 `1.267%`；`feed_to_suspension` 由 `0.59695965` 变为 `0.66652814`（第 5 次预计算写入 `frozen.pkl`）。释放与冻结量随固相解更新，但初始气自身未被替换。
- `run.json` 的 4 个交替环记录与 5 次预计算耗时见 §1.2；`frozen.pkl` 即第 5 次预计算的冻结量，`release.pkl` 即同轮 `solid_context.released`。核对：
  - `_pyro_flows(release,16,16)` 与 `frozen.pyro_bed_mol_s`/`frozen.pyro_freeboard_mol_s` **逐位相同**；
  - `release.char_kg_s[16:]`、`char_free_kg_s`、`char_hover_kg_s` 与 `frozen.char_gen_*` 逐位相同；`release.ash_*` 与 `frozen.ash_gen_*` 逐位相同；
  - `evaluate_residual(x,frozen,ledger=True)` 的 `values` 与 `failure.npz F` 逐位相同，说明送入首轮残差的显式源就是同一轮 `_pyro_flows` 的产物。
- 当轮释放的逐格特征（`ledger.json release_frozen_check`）：`C10H8` 床区 16 格均非零（`3.04e-5 … 1.97037e-3`，其中底格 `bed 15=1.893573e-3`、进料格 `bed 14=1.970366e-3`），自由空间 16 格非零（`2.04e-7 … 7.93e-6`）；`C6H6` 床底 `1.324513e-3`、进料格 `1.378228e-3`；`H2O/CO/CO2/H2/CH4/…` 床区与自由空间均 16 格非零（`C2H4` 床区 `1.88e-9…`、自由空间 `2.15e-11` 量级）。旧初值焦油在床区 0..14 每格均为 `5.610e-3`（`C10H8` 悬浮相）而实际释放变化约 60 倍且底格未覆盖；在自由空间每格 `9.398e-3` 而实际释放仅 `1e-7…8e-6`，明显不对应逐格释放。

---

## 3. 阶段 A · 13 气体 × 床区两相 × 自由空间全格建账（mol/s）

### 3.1 口径与不可拆分项

- **初猜中隐含的量**：`equilibrium_base` 是首预计算平衡气按旧公式（`kept`/`total` 与 `share_init`）赋给床区两相或自由空间的量；`tar_extra` 是旧 `_initial_tar` 另加的苯/萘量；两者之和等于 `state` 的初始出流（账本逐槽验证到 `5.6e-17`）。全炉平衡组成是全炉进料元素的绝热平衡，**无法唯一拆成一次风、二次风、燃料/水分各股来源**，本账只把它作为“初猜来源”列在 `equilibrium_base`，不把它当作原方程源项，也不虚构分项。
- **原方程显式源项**：`feed_primary`（只床底，按 `frozen.feed_to_suspension=0.6665281429` 分到两相）、`feed_secondary`（只自由空间格 13）、`pyro`（床区释放在原方程只进入悬浮相 `pyro_bed_mol_s`；自由空间 `pyro_freeboard_mol_s`）、`neighbor_in`（下方相邻格同相出流，顶床出流进入自由空间格 15 另列 `bed_top_inflow`）、`exchange_signed`（悬浮相残差 −`exchange`、气泡相 +`exchange`，`exchange=K_bd V_b(c_s−c_b)`）、`reaction`（`evaluate_residual` 的 `reaction_bed`/`reaction_free` 净源）。`residual` 与 `failure.npz` 逐槽吻合（最大差 `5.55e-17`）。
- 逐槽全表（624 行）在 `ledger.json` `stage_A.gas_accounting.slots`；下面只列汇总与定位样例。内部交换每对 `(s,b)` 的绝对值最大 `9.02e-17 mol/s`，全炉求和抵消；邻格传递逐项望远镜求和后仅剩顶格出口；全炉残差求和与 `primary+secondary+Σpyro+Σreaction−free_out[0]` 差 `5.55e-17 mol/s`。

### 3.2 分物种全炉汇总（mol/s；正为源，负为反应耗/残差项）

| 物种 | 一次风 | 二次风 | pyro床 | pyro自由 | 反应床悬 | 反应床泡 | 反应自由 | 初出床悬 | 初出床泡 | 初出自由 | 初始残差和 | 平衡基底和 | 旧焦油附加 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CO | 0 | 0 | 5.2995e-2 | 1.2265e-4 | 1.6904e-1 | 2.3709e-2 | 2.8884e-1 | 2.4842 | 1.6772 | 5.8106 | 1.5682e-1 | 9.9720 | 0 |
| CO2 | 0 | 0 | 3.2774e-2 | 7.5853e-5 | -6.1669e-2 | 7.8587e-5 | -1.5710e-3 | 1.1555 | 7.8013e-1 | 2.7027 | -2.0608e-1 | 4.6383 | 0 |
| H2 | 0 | 0 | 1.1934e-1 | 2.7620e-4 | 4.4796e-2 | 2.2321e-2 | 2.6954e-1 | 1.7243 | 1.1642 | 4.0332 | 1.9398e-1 | 6.9218 | 0 |
| H2O | 1.0485e-1 | 0 | 1.5351e-1 | 1.5801e-4 | -4.5700e-2 | -2.3788e-2 | -2.8466e-1 | 4.9456e-1 | 3.3391e-1 | 1.1568 | -1.7085e-1 | 1.9852 | 0 |
| CH4 | 0 | 0 | 2.4727e-3 | 5.7229e-6 | 3.2006e-3 | 7.4404e-3 | 7.5270e-2 | 3.7274e-1 | 2.5165e-1 | 8.7183e-1 | 3.1691e-2 | 1.4962 | 0 |
| C2H4 | 0 | 0 | 9.2812e-9 | 2.1481e-11 | 0 | 0 | 0 | 3.4024e-6 | 2.2971e-6 | 7.9581e-6 | -5.0825e-7 | 1.3658e-5 | 0 |
| N2 | 5.8399e-1 | 2.9469e-1 | 0 | 0 | 0 | 0 | 0 | 5.7972 | 3.9140 | 13.5596 | -3.1592e-3 | 23.2709 | 0 |
| O2 | 1.3481e-1 | 7.8336e-2 | 0 | 0 | -3.6533e-10 | -3.9294e-5 | -5.2045e-4 | 2.6281e-22 | 1.7744e-22 | 6.1470e-22 | 2.1259e-1 | 1.0549e-21 | 0 |
| NH3 | 0 | 0 | 6.5132e-3 | 1.5074e-5 | 0 | 0 | 0 | 1.6065e-3 | 1.0846e-3 | 3.7576e-3 | 6.2839e-3 | 6.4487e-3 | 0 |
| H2S | 0 | 0 | 1.0671e-3 | 2.4697e-6 | 0 | 0 | 0 | 7.0685e-3 | 4.7723e-3 | 1.6533e-2 | -5.6511e-6 | 2.8374e-2 | 0 |
| Ar | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| C6H6 | 0 | 0 | 6.5238e-3 | 1.5099e-5 | -6.3055e-4 | -1.5386e-3 | -1.5533e-2 | 5.8862e-2 | 3.9741e-2 | 1.0518e-1 | -1.7737e-2 | 1.0562e-11 | 2.0378e-1 |
| C10H8 | 0 | 0 | 9.3267e-3 | 2.1586e-5 | -9.0145e-4 | -2.1996e-3 | -2.2206e-2 | 8.4151e-2 | 5.6815e-2 | 1.5036e-1 | -2.5357e-2 | 6.5007e-19 | 2.9133e-1 |

说明：`一次风`/`二次风` 为各自全炉总进料；`pyro床/自由` 之和为全炉释放；`反应床悬/泡/自由` 为当前状态（初值气、初值温度/固相）下的反应净源，不是常数；`初出` 为初始气相出流；`初始残差和` 为 624 气相槽原始残差全炉求和（不是分块归一范数）；`平衡基底和` 与 `旧焦油附加` 为初值分解，不等于原方程源。床区初始气两相和等于床区总气；`Ar` 全零（无边界、无释放、无反应）；`O2` 初始出流均为正但仅 `2.63e-22/1.77e-22/6.15e-22`（总），与一次/二次风实际 O2 边界 `1.35e-1/7.83e-2` 量级严重不符——这是平衡基底初值的另一直接表现（`O2` 反应净源很小，残差几乎等于边界源）。

### 3.3 关键槽位样例（mol/s；完整 624 槽见账本）

| 槽位 | 初出 | 平衡基底 | 旧焦油 | 显式源/来流 | 反应 | 交换 | 残差 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `bed 15` 悬浮相 `C10H8` (`row 1010`) | 1.01215e-20 | 1.01215e-20 | 0 | pyro +1.89357e-3 | -1.0627e-22 | -7.68e-35 | +1.89357e-3 |
| `bed 15` 气泡相 `C10H8` (`row 1023`) | 6.83359e-21 | 6.83359e-21 | 0 | neighbor_in 0 | -2.726e-22 | +7.68e-35 | -7.106e-21 |
| `bed 15` 悬浮相 `C6H6` (`row 1009`) | 1.64455e-13 | 1.64455e-13 | 0 | pyro +1.32451e-3 | -1.727e-15 | -2.97e-28 | +1.32451e-3 |
| `bed 15` 气泡相 `C6H6` (`row 1022`) | 1.11032e-13 | 1.11032e-13 | 0 | neighbor_in 0 | -4.430e-15 | +2.97e-28 | -1.1546e-13 |
| `free 13` `O2` (`row 399`) | 3.99767e-23 | 3.99767e-23 | 0 | 二次风 +7.83365e-2；来流 2.7515e-23 | -3.4022e-5 | 0 | +7.83024e-2 |
| `free 13` `N2` (`row 398`) | 8.81839e-1 | 8.81839e-1 | 0 | 二次风 +2.94694e-1；来流 6.06950e-1 | 0 | 0 | +1.98060e-2 |

（`free 13` 为二次风格；上方 0..13 自由格收二次风，下方 14/15 不含二次风；`bed 15` 为最底床格，一次风与燃料释放均进入其源项；`bed 14` 是进料格，旧 `_initial_tar` 覆盖到 `bed 14`，但 `bed 15` 漏掉。）

---

## 4. 阶段 A · 首步残差、雅可比、零行列与差分可分辨性复核

### 4.1 残差与首个失败

- 三块归一残差（参考流 `n_dot_ref=1.196678424`、`m_dot_ref=0.0114905`、`q_dot_ref=273583.333`）：气 `0.2843930768821296`、固 `0.0011534253592355814`、能 `0.18431779148434144`；欧氏 merit `0.33890087168109995`；床底归一报告量 `2.287900497e-4`。与 `run.json`/`analysis_coldstart.json` 完全一致。
- 残差最大的气相槽（归一）：`bed 15` 悬浮相 CO `-0.11199`、`bed 15` 气泡相 CO `-0.08760`、`free 13` CO `-0.08117`、`bed 15` 悬浮相 O2 `+0.07509`、`free 13` O2 `+0.06543`、`bed 15` 悬浮相 H2 `-0.06727` 等，集中在床底进料/反应区和二次风格。
- `J`（1032×1032）来自首轮内层第 1 次迭代的分组差分；`np.linalg.solve` 抛出 `Singular matrix`，`dx` 空、无阻尼试探；失败发生在求解方向之前。

### 4.2 零行列、范数与秩（缩放前后）

| 量 | 原始 `J`（按 \(y\) 差分） | 缩放 `R·J·C`（`R=1/ref`，`C=max(|y|,s_y)`，`_newton_step` 所用） |
|---|---:|---:|
| 零行 | **1**（`row 1010`，床15悬浮相 C10H8） | 1（同一行） |
| 零列 | 0 | 0 |
| 行范数 min / max | 0 / 8.1871e7 | 1.0575e-18（非零最小）/ 3.0818e4 |
| 列范数 min / max | 1.5427e-20 / 6.3172e7 | 5.9352e-19 / 4.6228e4 |
| 行/列范数 < `1e-12·max` 的个数 | 52 行 / 4 列 | 4 行 / 4 列 |
| 最大奇异值 | 1.040651567e8 | 4.622818565e4 |
| 最小奇异值（`compute_uv=False` / `full_matrices=False`） | 7.78807e-24 / 6.84034e-9 | 1.26135e-22 / 4.18815e-12 |
| 秩阈值 `1e-14` | 979 | 1028 |
| 秩阈值 `1e-12` | **946** | **1028** |
| 秩阈值 `1e-10` | 753 | 1001 |
| 秩阈值 `1e-8` | 373 | 973 |
| 秩阈值 `1e-6` | 64 | 786 |

- **与 T48 账本对照**：`max=1.04065157e8`、`min=7.788069e-24`、`rank_at_1e-12=946`、`cond=1.3362125e31` 由 `np.linalg.svd(J, compute_uv=False)` 复现；`full_matrices=False` 取奇异值路径尾部给出 `6.84e-9`（原始）/`4.19e-12`（缩放）。差异来自 float64 下 `eps·||J||` 的舍入噪声（`eps·1.04e8≈2.3e-8`），属于数值零；两条路径的阈值秩相同，且**精确零行已独立证明 J 奇异**，不依赖最小奇异值读数。
- **零行/阈值下小行的来源分类**（`ledger.json stage_A.gas_accounting.slot_stats`）：
  1. **结构无源**（不造成零行）：`Ar` 共 48 个气相槽（16 自由 + 16×2 床相）精确为 0，且无边界输入/释放/反应/交换；因 `build_transform` 对非 O2 的零出流不取对数，其残差对自身不变换变量的导数为 −1，行范数 `1.41–3.39`，**不是问题槽**。
  2. **相间可达但初值量级过小**：`bed 15` 气泡相 `C10H8`（`row 1023`，初值 `6.83e-21`，pyro 只进入悬浮相，气泡靠交换/反应但交换仅 `7.68e-35`）行范数 `4.77e-20`、列范数 `2.25e-20`；`bed 15` 气泡相 `C6H6`（`row 1022`，初值 `1.11e-13`）行/列 `7.74e-13/6.10e-13`；`bed 15` 悬浮相 `C6H6`（`row 1009`，初值 `1.64e-13`）行/列 `3.06e-10/1.02e-12`。这些行不是缺方程，是初值与源项不同量级。
  3. **差分消失**：`row 1010`（床15悬浮相 `C10H8`）源项 `1.893572979e-3`、初值 `1.012151840e-20`、对数步长 `Δy=6.86e-7`、`Δx=6.94e-27`；有限差分预测变化 `|ΔF|=0`（全部吸收进 `F≈1.89e-3` 的舍入间距 `2.17e-19`），整行（以及对自身列）为零。唯一 `own_change <= ulp_F` 的气相槽就是 `row 1010`（`own_change=0`，其余 623 槽 own_change > ulp_F；`row 1009` 仅 `4.34e-19` 对 `2.17e-19`，接近边界）。
  4. **C2H4 整体小量级**：`y_ad[C2H4]=2.83e-7`，其 48 个槽（16 自由+32 床）初始出流 `1.4e-7…3.4e-6`、pyro 源 `9.28e-9`（床）/`2.15e-11`（自由）；原始行范数 `2.4e-7…1.0e-5`，低于 `1e-12·8.19e7=8.19e-5`，故计入原始阈值下的 52 个小行（48 C2H4 + 4 个 `bed 15` 焦油行）。其 own 差分仍可分辨（`~5.6e-14` 对 `~1e-24` 残差间距），并非缺方程。
  5. **真实缺方程**：本次审计未发现任何结构缺方程：1032 个槽均有对应原残差行；零行 `1010` 是导数数值消失而非缺行。原始阈值下的秩亏 86 维不能解释为 86 个缺方程：缩放到 `_newton_step` 实际使用的 `R·J·C` 后秩亏降为 4（集中在 4 个 `bed 15` 焦油槽，且含精确零行 1010）；其余方向由小量级行（C2H4、床底焦油）与尺度/舍入造成。T48 报告“秩亏 86”是原始矩阵 `1e-12` 相对阈值读数，不应当作缺方程数；精确结构诊断是零行 1、零列 0、唯一不可分辨差分 `row 1010`。

---

## 5. 原文答卷与 ADR 0065 状态

- 原文答卷：[`refs/hamel/answers/T49-gas-initialization.md`](../../refs/hamel/answers/T49-gas-initialization.md)。已审条目链接 T18（§2.1、Bild 2.2、§2.3）、T33（式 2.4–2.8、释放沿高度、边界）、T48（格号、进料焓、释放位置、VTT 边界、S16 几何）、T25b（预计算数值项）、T36/A0055/T16 转录；新增/歧义项按六问列出，区分原文、既有解释（ADR 0045 §2 等）与 ADR 0065 数值选择。原文明确：初值只有 a/b 两种来源，无气相初值公式，无初值必须满足稳态衡算的要求；S. 134 明确热解产物继续在后续格释放。
- ADR 0065：[`docs/adr/0065-gas-initialization-release-consistency.md`](../../docs/adr/0065-gas-initialization-release-consistency.md)，**`status: accepted`（2026-12-23 审查通过并批准）**。明确修订 ADR 0045 §2 与 ADR 0054 气相初值前提及其适用边界，保留历史决定（ADR 0045 第 1/5 项、ADR 0054 变换/三层规则/外层、ADR 0056 φ 起点、ADR 0009/0014/0015/0017/0039/0053/0055、ADR 0064 止损）。给出可逐格手算的构造与两个反例（进料下方释放；二次风下方无该边界输入），并登记单位、适用范围、零源处理、更新时点、失败判据、预期副作用、滞后量化与 8+8 回归容限（七项、温度剖面、关键流量）。已按审查意见完成文档小修（状态转正、第 3 节去掉对 T48/旧路径逐位相同的过强断言、笔误 `(5th=15)` 与 `route`→`restart`、报告重复 `CO2`）。
- **阶段门与本轮放行**：阶段 A（`22cf8fc`）审查通过，答卷与 ADR 0065 均已获批；本轮授权阶段 B 实现/测试与阶段 C 冻结回放，阶段 C 在起点不可评价处熔断停止。阶段 D 全炉求解**未解锁、未执行**；`run_t49.py --mode replay` 仅调用冻结快照与生产 `newton.py`（不调用 `solve_case`、不跑 `precalculate`）；`--mode formal` 仍拒绝执行（退出码 2），默认 `--mode audit` 只做只读审计。

---

## 6. 复现命令、检查与预算

```sh
# 阶段 A 只读审计（默认不启动全炉；不覆盖 T48 证据）。数值命令在沙箱外运行
caffeinate -i .venv/bin/python reports/t49-gas-initialization-release-consistency/run_t49.py
# 阶段 C 冻结回放（只读 frozen/release/state 快照 + 生产 newton.py；不跑 precalculate、不调用 solve_case）
caffeinate -i .venv/bin/python reports/t49-gas-initialization-release-consistency/run_t49.py --mode replay
# 阶段 D formal 未解锁，当前 --mode formal 直接拒绝（退出码 2）

# 专项测试与全仓检查
caffeinate -i .venv/bin/python -m pytest -q tests/test_t49_cold_start_gas.py
caffeinate -i .venv/bin/python -m pytest -q
.venv/bin/python tools/check_citations.py
.venv/bin/python tools/drift_check.py
git diff --check origin/main...HEAD
```

| 检查/预算 | 结果 |
|---|---|
| 阶段 A 审计墙钟 | 约 **1.5 s**（含证据哈希、残差/释放/冻结核对、13×48 槽建账、SVD；远低于“审计与冻结回放累计 60 min”预算） |
| 阶段 C 回放墙钟 | 合计约 **1.88 s**（审计 + P0 起点评价失败 + P1 起点 `NOT_CONVERGED` 0 步，P1 0.010 s）；远低于 60 min 累计预算 |
| 正式求解次数 | **0**（阶段 D 未解锁；8+8 A 与 S16 A 各至多 1 次均未使用；`solve_case` 未调用） |
| 新增生产预计算 | **0**（冻结回放不调用 `precalculate`；`replay` 仅读 `frozen.pkl`/`release.pkl`/`state.npz`） |
| 代码预算（全卡相对 `origin/main`） | `hamel/` **11,146 → 11,171（+25 行；停止线 ≤100/200，总量 ≤11,400）**：`precalc.py` +21（新增 `cold_start_gas`、删除 `_initial_tar` 等）、`initial.py` +4；`tests/test_t49_cold_start_gas.py` **+152 行**；`tests/test_initial_state.py` **−28 行**（删过期 `_initial_tar` 两项）；`reports/t49.../run_t49.py` **621 行**（原 368，阶段 B/C 扩展 253）。全卡代码净增 **25 + 152 − 28 + 621 = 770 行 ≤800**（余量 30 行）。未改 `newton.py`、`driver.py`、残差/变换/容差/数据/默认网格 |
| 专项测试（阶段 B） | `pytest -q tests/test_t49_cold_start_gas.py tests/test_initial_state.py` → **19 passed**（新增 4 项 + 既有 15 项）；新增测试仅 0.75 s、无本地快照依赖、不跑全炉 |
| `pytest -q`（阶段 B/C 后全量） | **669 passed, 1 failed, 5 deselected**（38.64 s）；唯一失败 `tests/test_hamel_source_index.py::SourceIndexTests::test_cli_skip_render_does_not_rewrite_png`，原因本机 `.venv` 无 `pdfplumber`（`ModuleNotFoundError`），属环境缺件、与本卡无关，未安装依赖或改测试 |
| `tools/check_citations.py` | 退出码 **0**（无输出） |
| `tools/drift_check.py` | 退出码 **1**：触发 `dirty`（开工前已存在的未跟踪环境文件 `.agents/`、`.claude/skills/`、`.cursor/skills/`、`.licenses/`、`docs/research/`、`recent_prs.json`、`uv.lock`，以及本阶段修改/新增文件提交前后；非本卡产物不入库）与 `metrics_stale`（工况指标最近变化 2026-11-24，距检查日 29 天；阶段 B/C 无物理求解、不改工况指标）。其余通过：`hamel/` 11,171 行 ≤11,400、`tools/` 15,083 行 ≤16,000、配置字段 29/34 未变、无阶段后缀、skill 副本一致 |
| `git diff --check origin/main...HEAD` | 退出码 **0**（无输出；补入新测试文件后再次执行） |

---

## 7. 阶段门与下一步

| 阶段 | 状态 | 证据 |
|---|---|---|
| 阶段 A 只读审计 | **已执行**（`22cf8fc` 审查通过） | 本文 §1–§4；`ledger.json`；`run_t49.py --mode audit` |
| 原文答卷 | **已批准**（2026-12-23） | `refs/hamel/answers/T49-gas-initialization.md` |
| ADR 0065 | **accepted**（2026-12-23，授权 B/C；D 未解锁） | `docs/adr/0065-gas-initialization-release-consistency.md` |
| 阶段 B 实现与专项测试 | **已完成** | 本文 §0 第 8 条；`hamel/solver/{precalc,initial}.py`；`tests/test_t49_cold_start_gas.py` 4 passed；全量 669 passed（1 既有环境失败） |
| 阶段 C 冻结回放（P0/P1） | **已执行，熔断失败**：新起点原残差不可评价（`TrialNotEvaluable` 式 5.22 颗粒温度/膜温未对齐）；P0 完整雅可比未组装；P1 `NOT_CONVERGED` 0 步 | 本文 §0 第 9–10 条；`ledger.json` `stage_C`；`.scratch/t49/p1_failure*`、`p1_journal.json`、`p1_start_diagnosis.json` |
| 阶段 D 8+8 回归与 S16 标准冷启动 | **未开始**（阶段 C 熔断、阶段 D 未解锁） | — |
| 正式求解 | **0 次** | — |

下一步：按任务卡与审查指令，阶段 C 已在熔断条件处停止，不修改 `newton.py`/残差/容差/初值规则、不换规则重试、不进入阶段 D；等待审查对“无反应输运气相初值把一次风 O₂ 带至全床导致冻结颗粒温度耦合固定点在起点不收敛”的裁定（是否需修订求解手段或另行处理高 O₂ 初值），本分支仅提交阶段 B/C 交付与失败诊断，不提交 PR。

---

## 8. 阶段 B（实现与合成测试）详细记录

- **改动文件（仅允许的两处生产文件）**：
  - `hamel/solver/precalc.py`：新增 `cold_start_gas(frozen)`：校验 `0<feed_to_suspension<1`、`secondary_balance_index` 合法、4 个物种/格数组非负有限；床区 `b=n_bed-1..0` 累加 `local=pyro_bed[b]+[b 为底格]primary_feed`，`N_s=N_s+share*local`、`N_b=N_b+(1-share)*local` 并写 `bed[b]=[N_s,N_b]`；床顶合流后自由空间 `i=n_free-1..0` 累加 `local=pyro_free[i]+[i 为 secondary_balance_index]secondary_feed`，`carry+=local`、`free[i]=carry`；13 物种同一循环，无任何物种/格号/网格/工况特判。删除 `_initial_tar`，`_initial_inventory` 不再叠加规则焦油，临时气只使用平衡基底（并复制 `flow.free_mol_s`），使构造循环内 `feed_to_suspension` 不再在首预计算与后续预计算之间分叉。
  - `hamel/solver/initial.py`：`construct` 在交替结束后调用 `cold_start_gas(result.frozen)` 一次，把返回的床区/自由空间气相数组赋给 `result.state` 的两字段（对象身份与其他字段不变）；不改 `restart`/`nested_start`、`consistent`、外层刷新路径与 `solve_solids`。
  - **未改动**：`newton.py`、`driver.py`、`residual.py`、`frozen.py`、`vector.py`、任何化学/输运/流体力/能量方程、配置、容差、`data/`、默认网格、`tools/`。
- **合成测试** `tests/test_t49_cold_start_gas.py`（4 项，均过）：
  1. S16（16+16）：`bed 15`（进料格 `bed 14` 下方）释放 → 床区两相与上游格严格正；`bed 14`/`bed 3` 逐格累加手算期望；二次风只在 `i_sec=13` 及上方注入，`free 14/15` 不含；`Ar` 精确 0 且 `build_transform` 不为其建 log/power；有源物种进入 log 变换。
  2. 8+8（进料格=床底格）：顶格逐物种等于全部边界+释放（无重复计量）；每格两相合计与 `feed_to_suspension` 一致；床顶合流到最下自由格；底格源上移两格后格 7/6 变化可检；物种轴置换同步置换冻结字段后输出逐位置换等价（独立手算/性质验证）。
  3. 3+5 非均匀格数、二次风阶跃、仅自由空间痕量源（`1e-30`）传播、无床区源时床区保持 0；非法 `feed_to_suspension`（0/1/负）、越界/布尔 `secondary_balance_index`、负源、NaN 输入均抛 `PrecalcError`。
  4. `construct` 仅替换气相数组：桩 `solve_solids` 与预计算回调下一次交替，核对 `result.state` 同一对象、两气相数组等于 `cold_start_gas(frozen)`、其余 7 个字段逐位不变、`result.frozen` 未变。
- **阶段 B 验证**：`pytest -q tests/test_t49_cold_start_gas.py tests/test_initial_state.py` → 19 passed；全量 `pytest -q` → 669 passed、1 失败（既有 `pdfplumber` 缺件）、5 deselected。`tests/test_initial_state.py` 删除原 `_initial_tar` 两项过期测试（该函数已按 ADR 0065 删除）。阶段 B 不再重跑 T48 生产预计算（任务卡要求冻结快照回放不重新跑 `precalculate`）。

## 9. 阶段 C（冻结快照 P0/P1 回放）详细记录

- **证据与范围**：只读 `.scratch/t48/s16_coldstart/{frozen.pkl,release.pkl,state.npz,failure.npz,run.json}`；SHA-256 与阶段 A 相同（`frozen 45779a57…`、`release 70d0db8d…`、`state 799ab252…`、`failure 5b115a84…`）；`run_t49.py --mode replay` 不调用 `driver.solve_case`、不调用 `precalculate`，新增生产预计算 0 次、正式求解 0 次。
- **新初值生成**：`bed_gas, free_gas = precalc.cold_start_gas(frozen)`；用 `dataclasses.replace` 只替换 `old_state` 的 `bed_gas_mol_s`/`freeboard_gas_mol_s`；核对其余 7 个状态字段逐位相同、冻结/释放哈希不变、掩码形状 `(16,7)` 与格号不变（`gas_only_replaced=True`）。`build_transform` 起点与 `pack_state` 起点最大差 `5.55e-17`（log-exp 往返舍入）。
- **P0（起点评价与雅可比核查）**：
  - **失败位置**：`evaluate_residual(x0, frozen)` 在 `residual.py:99` 的 `heterogeneous()` 内调用 `_char_rate` → `residual.py:425` `_particle_k` → `residual.py:713` 抛出 `TrialNotEvaluable: 式 (5.22) 的颗粒温度没有和膜温对齐`；异常栈见 `ledger.json stage_C.evaluation_traceback`。
  - **首个失败调用**（`.scratch/t49/p1_start_diagnosis.json`）：床区 `b=0` 悬浮相、粒级 `k4`，`d=5.928e-4 m`，`T=1073 K`，`c_O2=6.253673680 mol/m³`；冻结 `coupling_max_iterations=16`、`coupling_tolerance_k=1e-3 K`；该粒级在固定点耦合的 16 次更新末值 `1341.012028 K`、`guess=1340.922053 K`、差 `0.089975 K`（单调收缩率约 0.59，仍差约 10 次），于是在第 16 次报错。
  - **未能取得的 P0 项**：因起点原残差评价先行失败，`evaluate_residual` 未返回任何残差块，故新初值的三块归一残差/merit、完整 1032×1032 雅可比、零行/零列、`R·J·C` 缩放矩阵在 `1e-14/1e-12` 下的秩、`row 1010` 及床底 4 个焦油槽位的导数均**未取得**（不是测得其为零/满秩，而是评价阶段已终止）。旧 T48 记录仍为：气 0.284393、固 0.001153、能 0.184318、底 0.0002288、merit 0.338901。
  - **可核对的新初值数值**（不依赖原残差评价）：床底 4 焦油槽 `row 1009/1010/1022/1023` 初始出流分别为 `8.828253e-4`、`1.262120e-3`、`4.416879e-4`、`6.314533e-4 mol/s`（旧对应为 `1.6445e-13`、`1.01215e-20`、`1.1103e-13`、`6.8336e-21`）；`row 1010` 与源项 `1.89357e-3` 同量级，已消除旧初值比源项低 17 个数量级的量级错配（但由于起点不可评价，未在本轮回放中进一步验证其雅可比导数）。
  - **滞后登记**：冻结 `u0` 床底 `1.272486 m/s` → 新初值对应 `0.904308 m/s`（相对差 `-28.93%`，床区全部格最大相对差同值）；床底总摩尔流 `1.260264 → 0.895622 mol/s`（`-28.93%`）；冻结 `k_bd_per_s` 逐格未重算（列表在 `ledger.json`）；这是 ADR 0065 §6 预期登记的滞后。
  - **床底 O₂ 高浓度起点影响**：新初值床底 `bed 15` 两相 `y_O2=0.150523`（`c_O2=8.436503 mol/m³`），床顶 `bed 0` 两相 `y_O2=0.111583`（`c_O2=6.254022 mol/m³`）；旧 T48 初值床底 O₂ 出流仅 `1.6425e-23/1.1090e-23 mol/s`（归一律残差 `0.07509/0.03757`）。新初值把一次风 O₂ 未经反应就带到全床/自由空间，直接触发颗粒温度固定点在起点不收敛；这是本次 P1 熔断的直接原因。
- **P1（生产首轮内层回放）**：
  - 调用参数：`damped_newton(x1, evaluate, scales, inner_met(…, residual_tolerance), rule.trial, normalized_merit, SolverConfig(), journal=…, blocks=driver._blocks(...), jacobian_layout=jacobian_layout(slots,frozen), verify_jacobian=True, transform=transform, final_check=rule.final, project=False)`；模型未修改、无投影、无外层刷新、不调用全炉。
  - 结果：`status=NOT_CONVERGED`，`reason=初值不可行或残差不是有限数`，`iterations=0`，`merit=None`；起点 `_at` 调用 `feasible`/`evaluate` 时 `evaluate_residual` 抛 `TrialNotEvaluable`（`_SHRINK` 捕获为不可评价），故无分组雅可比、无线性求解、无阻尼试探、无接受步；`P1 elapsed 0.010 s`，`verify_jacobian` 状态 `null`（尚未到雅可比组装）。`P1` 失败即触发任务卡熔断，不修改 `newton.py`、不换初值/规则重试、不进入阶段 D。
- **失败快照**：`.scratch/t49/p1_failure.npz`（x、y、F=nan，因失败点原残差不可评价）、`.scratch/t49/p1_failure_state.npz`（x0、y0）、`.scratch/t49/p1_failure_diagnostic.json`（状态/原因/滞后/床底 O₂）、`.scratch/t49/p1_journal.json`（空迭代 journal 与 blocks 元数据）、`.scratch/t49/p1_start_diagnosis.json`（首失败调用与固定点迭代轨迹）。T48 证据目录 `.scratch/t48/s16_coldstart/` 未修改。
- **结论边界**：阶段 C 未通过任务卡放行门（P0 无法完成雅可比检查，P1 未产生首步/迭代）；不是“方向可解但内层失败”，而是**起点原残差在当前冻结求解器（`coupling_max_iterations=16`）下不可评价**。按卡不追加求解器修改、不换规则重跑、不进入阶段 D，也不给出任何 S16 物理判读。
