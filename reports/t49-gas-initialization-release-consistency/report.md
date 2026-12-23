# T49 报告：气相冷启动初值与实际释放分布自洽性及 S16 验证

| 项 | 内容 |
|---|---|
| 任务卡 | [`docs/tasks/T49-gas-initialization-release-consistency.md`](../../docs/tasks/T49-gas-initialization-release-consistency.md)（PR #222） |
| 执行分支 / 起点 | `task/T49-gas-initialization-release-consistency`；基线 `origin/main` `72d9a4f86fec4ac2bf4b2ef9e3de41a34b768641`（含 T48 交付 `9b6fccd`） |
| 日期 | 2026-12-23 |
| 执行阶段 | **阶段 A（只读审计，`22cf8fc`）审查通过；原文答卷批准；ADR 0065 v1 批准 → v1 实现/回放熔断（`344aed4`）→ ADR 0065 v2 批准；阶段 B v2（实现与合成测试）完成；阶段 C v2（冻结快照隔离回放 P0/P1）已执行并在 P1 内层 `nu_max=200` 未收敛处熔断；阶段 D 未解锁、未执行**（正式全炉求解 0 次、新增生产预计算 0 次、未提交 PR） |
| 交付文件 | [`refs/hamel/answers/T49-gas-initialization.md`](../../refs/hamel/answers/T49-gas-initialization.md)、[`docs/adr/0065-gas-initialization-release-consistency.md`](../../docs/adr/0065-gas-initialization-release-consistency.md)（v2 accepted）、`hamel/solver/{precalc,initial}.py`、`tests/test_t49_cold_start_gas.py`、本目录 `run_t49.py`（审计/回放入口）、`ledger.json`、`report.md` |

## 0. 结论摘要

1. **阶段 A 证据身份与审计（保留）**：`.scratch/t48/s16_coldstart/` 7 文件齐全、9 份输入哈希全 `OK`、S16 副本 `95c3ce55…` 仅 `cell_heights` 改动；首轮为未更新第一次迭代（`state.npz == failure.npz x` 逐位、`dx` 空、`trials=0`）；三块归一残差 0.284393/0.001153/0.184318、merit 0.338901；释放=冻结源逐位一致；唯一全零行 `row 1010`（零列 0）；原始 J 秩 `946/1032`、`R·J·C` 缩放后 `1028/1032`；旧 `_initial_tar` 漏 `bed 15`，旧临时气 `feed_to_suspension` 0.59695965→0.66652814、`u0` 最大差 1.267%。详见 §1–§4 与 `ledger.json stage_A`。
2. **v1 失败（历史，证据保留）**：v1 方案“纯边界 + 逐格释放的无反应输运”在阶段 C 起点 `evaluate_residual` 抛 `TrialNotEvaluable: 式 (5.22) 的颗粒温度没有和膜温对齐`（`residual.py:713` `_particle_k`），P1 `NOT_CONVERGED`、`iterations=0`。根因：v1 把一次风 O₂ 未经反应带到全床（床底两相 `y_O2=0.150523`、床顶 `0.111583`），冻结 `coupling_max_iterations=16` 固定点上限未能对齐（首失败 `bed b=0` 悬浮相 `k4`，`c_O2=6.25367 mol/m³`，第 16 次差 0.08998 K）。v1 证据保留在 `.scratch/t49/{p1_failure*,p1_journal.json,p1_start_diagnosis.json}`，未覆盖；未改 `newton.py`/`residual.py`/容差/规则，未进入阶段 D。
3. **v2 规则（本次批准）**：保留全炉绝热平衡基底 \(N_{\mathrm{eq}}\)（床区每格总流按当前冻结 `feed_to_suspension` 重新对齐分相，构造循环继续删除 `_initial_tar`）；对全部 13 物种统一计算**纯内部释放**（不含一次风/二次风边界 \(P_j,S_j\)）的无反应输运累计 \(Q_{\mathrm{cum}}\)（床区自底向上按 \(s:(1-s)\) 分相，作为床区两相交换准平衡近似 \(c_s\approx c_b\)；床顶合流后自由空间自底向上累加）；逐格逐相逐物种取 `max(N_eq, Q_cum)`。无物种名/格号/网格/工况特判，无新开关或下界。
4. **阶段 B v2 实现与测试**：修改仅 `hamel/solver/precalc.py` 与 `hamel/solver/initial.py`。新增 `cold_start_gas(base_bed, base_free, frozen)` 与私有 `_release_cumulative(frozen)`；`initial.construct` 在固相交替结束后用 `result.state` 平衡气相与 `result.frozen` 调用一次，仅替换气相数组。严格冻结 `newton.py`、`driver.py`、`residual.py`、`frozen.py`、`vector.py`、方程、容差、迭代上限、默认网格与 `data/`。合成测试 `tests/test_t49_cold_start_gas.py` 覆盖 S16/8+8 拓扑、进料下方 `bed 15` 释放两相抬升且两相摩尔分数一致、主导组分不重复叠加、O2 保持平衡还原态（不引入一次风未反应氧）、Ar 精确 0 不变换、源位置移动、物种置换等价、自由空间痕量源、非均匀网格、非法输入与 `construct` 仅替换气相数组；与 `test_initial_state.py` 合计 18 passed。
5. **阶段 C P0（原状态复现，通过）**：在未修改 T48 `state.npz + frozen.pkl` 上通过生产 `damped_newton` 入口（`verify_jacobian=True`）复现第 1 步雅可比奇异：`NOT_CONVERGED`「雅可比不能求解：Singular matrix」、`iterations=1`、`trials=0`、耗时 20.66 s；唯一零行 `row 1010`、零列 0；原始 J 秩 `1e-12` 阈值 **946/1032**；缩放 \(R\cdot J\cdot C\) 秩 `1e-12`/`1e-14` 均为 **1028/1032**；`raw_singular min/max=3.949e-24 / 1.040651567e8`，`scaled 1.574e-22 / 46228.19`；`row 1010` 行范数 0、列范数 1.543e-20、对角 0、own_change 0（< ulp_F 2.17e-19）。失败快照 `.scratch/t49/v2_p0_failure.npz`（未覆盖 T48 证据）。
6. **阶段 C P0（v2 新初值初始残差与雅可比，通过）**：新初值仅替换气相数组，其余 7 个状态字段逐位不变（`gas_only_replaced=True`），冻结/释放哈希不变。初始残差可评价：L2 分块 **气 0.296390 / 固 0.064427 / 能 0.144517**（底格归一 2.2879e-4），merit **0.335981**（旧 T48 气/固/能 0.284393/0.001153/0.184318、merit 0.338901）。完整 1032×1032 雅可比：**`zero_rows=0`、`zero_cols=0`**、有限；缩放矩阵 \(R\cdot J\cdot C\) 在 `1e-12` 与 `1e-14` 阈值下均满秩 **1032/1032**（`1e-10` 1007、`1e-8` 983），scaled 奇异值范围 `1.681e-7 … 4.1047e4`；`row 1009/1010/1022/1023` 恢复有效导数（行范数 0.004107/0.005870/0.003940/0.005633，列范数 263.87/629.53/132.02/314.96，own_change 2.19e-10/2.97e-10/1.91e-10/2.61e-10 均远大于各槽残差 ulp）。`gas_own_unresolvable_count=0`。
7. **阶段 C P1（v2 完整首轮内层回放，未收敛熔断）**：未修改 `newton.py` 的 `damped_newton`（默认 `SolverConfig()`、`verify_jacobian=True`、无投影、无外层刷新）从新初值执行 200 次迭代，返回 **`NOT_CONVERGED`「内层超过 nu_max」**，耗时 **635.55 s**（plus P0 等总回放墙钟 681.99 s）。200 次均有接受步（无阻尼失败、无线性求解失败、无分组/逐列不一致；分组 102 组、fallbacks 0、separate 0；首次逐列核验通过）。merit 从 **0.335981** 降至 **0.093412**（末态分块 L2：气 0.092056/固 0.004621/能 0.015165；对应生产 `block_ratios` 最大绝对归一值 0.056233/0.002207/0.012195），仍远高于 1e-6；末态有限、温度正、`rule.final` 通过。迭代 20–180 步长被压低至 \(2^{-12}\)–\(2^{-14}\)、merit 停滞在约 0.1284；试验共 2489 次，其中 200 次接受、202 次因 O₂ 幂变量 `s<0` 拒绝、2087 次可行但未使 merit 严格下降（继续减半）。未出现 O₂/H₂/焦油或其他痕量组分归零或负值退化：唯一零气体槽仍是 48 个 Ar；末态 O₂ 范围 `1.324e-30 … 7.017e-6 mol/s`（幂变量，正）、H₂ 最小 `7.668e-9`（log y −18.686，无下溢）、C6H6 最小 `1.132e-7`、C10H8 最小 `2.594e-7`、C2H4 最小 `8.09e-9`。按熔断条件已停止，**不修改 `newton.py`/残差/容差/初值规则、不换规则重试、不进入阶段 D**。诊断快照写入 `.scratch/t49/v2_p1_*`。
8. **\(N_{\mathrm{eq}}\) vs \(Q_{\mathrm{cum}}\) 主导摘要**（总量 mol/s，48 个气相槽求和）：CO 9.9720 vs 1.5467（eq）；CO2 4.6383 vs 0.9566（eq）；H2 6.9218 vs 3.4831（eq）；H2O 1.9852 vs 4.6251（**q**；Q 在 46/48 槽更大）；CH4 1.4962 vs 0.0722（eq）；C2H4 1.366e-5 vs 2.709e-7（eq）；N2 23.271 vs 0（eq）；O2 1.055e-21 vs 0（eq，保持还原态）；NH3 6.449e-3 vs 0.1901（**q**，48/48 槽）；H2S 2.837e-2 vs 3.115e-2（**q**，28/48 槽）；Ar 0 vs 0（eq，全精确 0）；C6H6 1.056e-11 vs 0.1904（**q**，48/48 槽）；C10H8 6.501e-19 vs 0.2722（**q**，48/48 槽）。结论：平衡主导的常规气体/惰性气体保留 \(N_{\mathrm{eq}}\)（不重复叠加燃料/释放元素、O₂ 留在还原态），实际释放物种（C6H6/C10H8、NH3、H2S 及 H2O 局部）由 \(Q_{\mathrm{cum}}\) 抬升；Ar 精确 0 不变换。
9. **滞后登记（v2，相对 T48 冻结量）**：冻结量 `u0/k_bd_per_s/feed_to_suspension` 仍来自 T48 #5 预计算（旧临时气含规则焦油），v2 新初值只替换状态气相；床区旧/新 `u0` 范围 1.28861→1.39794（顶格）与 1.272486→1.276900（床底），床区最大相对差 **8.485%**（顶格）；床底总摩尔流 1.260264→1.264636 mol/s（**+0.347%**）；`frozen.feed_to_suspension=0.6665281429` 未重算；床底 O₂ 新初值两相 `y_O2=2.17573e-23`（`c_O2=1.21945e-21 mol/m³`），旧 T48 床底 O₂ 出流 1.6425e-23/1.1090e-23、旧归一残差 0.07509/0.03757。本 ADR 无新反馈循环。
10. **代码预算与工作树**：全卡相对 `origin/main` 代码净增 **695 / 800 行**（余量 **105 行**，为阶段 D 留出 80–100+ 行）：`hamel/` **11,146 → 11,179（+33 行；目标 ≤100、停止线 200、总量 ≤11,400；`precalc.py` +26、`initial.py` +7）**；`tests/test_t49_cold_start_gas.py` **170 行**；`tests/test_initial_state.py` −28 行（删除过期 `_initial_tar` 两项）；`reports/t49.../run_t49.py` **520 行**（已由 621 行精简重构，阶段 A 审计/SVD/建账功能保留）。未改 `newton.py`、`driver.py`、`residual.py`、`frozen.py`、`vector.py`、`data/`、默认网格。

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

- 9 份输入 SHA-256 全部 `OK`；`.scratch/t48/s16_case.json` SHA-256 `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6`，仅 `shared.cell_heights.value` 改为 `[0.075]×16 + [0.14375]×16`。软件环境 Python 3.9.6、NumPy 1.23.5、macOS 26.7.1（arm64）；所有数值命令沙箱外运行（`caffeinate -i .venv/bin/python ...`），未改 `OPENBLAS_NUM_THREADS`。
- 未知量 1032 个：气相出流 624、固相 376、温度 32；顺序先自由空间（0..15）再床区（0..15），每格气相（床区悬浮相 13+气泡相 13；自由空间 13）→温度→各粒级焦炭/灰。首槽 `freeboard[b=0,geo=15].gas_outflow.gas.CO`，末槽 `bed[b=15,geo=0].char.bed.k7`。`frozen.pkl`：16+16、7 粒级、`fuel_feed_balance_index=14`、`secondary_balance_index=13`、`feed_to_suspension=0.6665281429187337`。
- `state.npz` 的 `x` 与 `failure.npz` 的 `x` 逐位相同；`dx` 空；`run.json` 第 1 轮 `iterations=1`、`trials=0`、merit `0.33890087168109995`，雅可比求解即 `Singular matrix`。初值构造 4 环结束，末态床区焦炭 `3.044550 kg` 与 `state.npz` 解包一致（差 <1e-12 kg）；`progress.json` production_precalc=5、formal_runs=1、剩余墙钟 10109.54 s（T48 运行 712.50 s < 10800 s）。

---

## 2. 阶段 A · 数据流追溯

- 首预计算：`_equilibrium(False)` 得 `T_ad=971.520010 K`、`T_init=1073 K`、`total_mol_s=1.831038174`、`primary_total=0.823647680`、`secondary_total=0.373030745`、`kept=1.260263670`；`y_ad` 中 Ar=0、C6H6=2.18595e-13、C10H8=1.34536e-20、O2=2.18328e-23。`_flows(initial=True)` 床区 16 格均 `kept·y_ad`，自由空间 0..13 取 `total_mol_s·y_ad`、14/15 取 `kept·y_ad`，`u0=1.27249 m/s`。
- `_initial_inventory` 用首预计算 `feed_to_suspension=0.5969596503` 分相；旧 `_initial_tar` 按 T_init 产率（C6H6 0.59778389、C10H8 0.85461394 mol/kg waf）只写全炉下标 `0..30`（进料格 `bed 14` 上限），漏掉最底床格 `bed 15`（全炉 31）：床区非零 0..14、自由空间 16 格全非零；床区焦油总和（悬浮相加）C6H6 0.098602、C10H8 0.140965；自由空间 C6H6 0.105176、C10H8 0.150363。重建初始气相与 `state.npz` 最大差 ≤5.6e-17 mol/s。
- 固相交替 4 环（#2–#5 预计算）：旧临时气含规则焦油使床区总流 0..14 从 1.260264 升至 1.276235 mol/s、`u0` 1.27249→1.28861（+1.267%），`feed_to_suspension` 0.59695965→0.66652814（#5 写入冻结量）；释放与冻结源更新但初始气未替换。
- `_pyro_flows(release)` 与 `frozen.pyro_bed_mol_s`/`pyro_freeboard_mol_s` 逐位相同，焦炭/灰生成数组逐位相同；`evaluate_residual` 对 `x` 与 `failure.npz F` 逐位相同。当轮释放：C10H8 床区 16 格非零（底格 `bed 15` 1.893573e-3、进料格 `bed 14` 1.970366e-3）、自由空间 16 格非零；C6H6 床底 1.324513e-3、进料格 1.378228e-3；H2O/CO/CO2/H2/CH4 床区与自由空间均 16 格非零；C2H4 为 1.88e-9/2.15e-11 量级。

---

## 3. 阶段 A · 13 气体 × 床区两相 × 自由空间全格建账

完整 624 槽表与槽位统计在 `ledger.json stage_A.gas_accounting.slots` / `slot_stats`。口径：`equilibrium_base` 为旧初值平衡基底按旧 `share_init` 分相的量，`tar_extra` 为旧 `_initial_tar` 附加；全炉平衡组成无法唯一拆成各股进料来源，不虚构分项。显式源：一次风（床底按 `frozen.feed_to_suspension` 分相）、二次风（只格 13）、`pyro`（床区释放进悬浮相、自由空间进同格）、邻格来流、相间交换（悬浮相 −、气泡相 +，成对最大 9.02e-17 mol/s 抵消）、反应净源；残差重建最大差 ≤5.6e-17，全炉残差求和与“全部边界+释放+反应−顶格出口”差 5.55e-17。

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

关键样例：`bed 15` 悬浮相 C10H8（`row 1010`）初出 1.01215e-20、pyro +1.89357e-3、残差 +1.89357e-3；同格气泡相（`row 1023`）初出 6.8336e-21、残差 −7.106e-21；`bed 15` 悬浮/气泡 C6H6（`row 1009/1022`）初出 1.6445e-13/1.1103e-13、pyro +1.3245e-3；`free 13` O2 初出 3.9977e-23、二次风 +7.83365e-2、残差 +7.83024e-2。

---

## 4. 阶段 A · 首步残差与雅可比复核

| 量 | 原始 `J` | 缩放 `R·J·C` |
|---|---:|---:|
| 零行 / 零列 | **1**（row 1010）/ 0 | 1 / 0 |
| 行范数 min / max | 0 / 8.1871e7 | 1.0575e-18（非零最小）/ 3.0818e4 |
| 列范数 min / max | 1.5427e-20 / 6.3172e7 | 5.9352e-19 / 4.6228e4 |
| 行/列范数 < `1e-12·max` | 52 / 4 | 4 / 4 |
| 最大/最小奇异值（`compute_uv=False`） | 1.040651567e8 / 7.78807e-24 | 4.622818565e4 / 1.26135e-22 |
| 秩 `1e-14` / `1e-12` / `1e-10` / `1e-8` / `1e-6` | 979 / **946** / 753 / 373 / 64 | 1028 / **1028** / 1001 / 973 / 786 |

- T48 账本 `max=1.04065157e8`、`min=7.788069e-24`、`rank(1e-12)=946`、`cond=1.336e31` 可用 `compute_uv=False` 复现；`full_matrices=False` 路径尾部给出 `6.84e-9`/`4.19e-12`，阈值秩相同；float64 尾部奇异值受 `eps·||J||` 噪声影响，精确零行已独立证明奇异。
- 槽位分类：Ar 48 槽精确 0 但不变换、导数 −1、不是问题槽；`row 1023/1022/1009` 为 `bed 15` 焦油初值与源项量级失配；`row 1010` 是差分消失（自身 own_change=0，唯一 `own_change ≤ ulp_F`）；C2H4 48 槽小量级但 own 差分可分辨；未发现结构缺方程，原始阈值秩亏 86 维不能解释为缺方程数（缩放后亏缺 4，集中 4 个 bed15 焦油槽）。

---

## 5. 原文答卷与 ADR 0065 状态

- 原文答卷 [`refs/hamel/answers/T49-gas-initialization.md`](../../refs/hamel/answers/T49-gas-initialization.md) 已批准；内容链接 T18/T33/T48/T25b/T36/A0055/T16，按六问列出初值来源、释放沿高度、分相、边界等原文空白，区分原文、既有解释与 ADR 0065 数值选择。
- ADR 0065 v2 已批准（`status: accepted`）：[`docs/adr/0065-gas-initialization-release-consistency.md`](../../docs/adr/0065-gas-initialization-release-consistency.md)。修订记录含：v1 规则与阶段 C `iterations=0` 熔断根因（全床 11–15% 未反应 O₂ 触发 `_particle_k` 16 次固定点上限）；v2 批准规则（\(N_{\mathrm{eq}}\) + 纯内部释放 \(Q_{\mathrm{cum}}\) + 逐槽 max）、自洽性质、两个反例、更新时点、零源/O₂/Ar、失败判据、滞后登记与回归容限。保留 ADR 0045 第 1/5 项、ADR 0054 变换/三层规则/外层、ADR 0056、ADR 0009/0014/0015/0017/0039/0053/0055、ADR 0064 止损。
- 阶段门：阶段 A 审查通过（`22cf8fc`）；ADR 0065 v1 与 v2 已批准；阶段 B/C 本轮授权；阶段 D 未解锁、未执行。`run_t49.py --mode formal` 直接拒绝（退出码 2）；`--mode replay` 不调用 `solve_case`/`precalculate`。

---

## 6. 复现命令、检查与预算

```sh
# 阶段 A 只读审计（默认不启动全炉；不覆盖 T48 证据）
caffeinate -i .venv/bin/python reports/t49-gas-initialization-release-consistency/run_t49.py
# 阶段 C v2 冻结快照隔离回放 P0/P1（不跑 precalculate、不调用 solve_case；v2 快照写 .scratch/t49/v2_*）
caffeinate -i .venv/bin/python reports/t49-gas-initialization-release-consistency/run_t49.py --mode replay
# 阶段 D formal 未解锁，拒绝执行

# 专项测试与全仓检查
caffeinate -i .venv/bin/python -m pytest -q tests/test_t49_cold_start_gas.py
caffeinate -i .venv/bin/python -m pytest -q
.venv/bin/python tools/check_citations.py
.venv/bin/python tools/drift_check.py
git diff --check origin/main...HEAD
```

| 检查/预算 | 结果 |
|---|---|
| 阶段 A 审计墙钟 | 约 1.5 s（哈希、残差/释放/冻结核对、624 槽建账、SVD） |
| 阶段 C v2 回放墙钟 | **681.99 s**：P0 原状态复现 20.66 s、P0 新初值完整雅可比核查 ~25.0 s、P1 200 次内层 635.55 s；与阶段 A 合计 << 审计与冻结回放 60 min 预算 |
| 正式求解次数 | **0**（阶段 D 未解锁；8+8 A 与 S16 A 各至多 1 次未使用；`solve_case` 未调用） |
| 新增生产预计算 | **0**（回放只读 `frozen.pkl`/`release.pkl`/`state.npz`，不调用 `precalculate`） |
| 代码预算（全卡相对 `origin/main`） | 净增 **695 / 800 行**（余量 105）：`hamel/` **11,146 → 11,179（+33 行；`precalc.py` +26、`initial.py` +7）**；`tests/test_t49_cold_start_gas.py` +170；`tests/test_initial_state.py` −28；`reports/t49.../run_t49.py` 520（精简约 101 行）。`hamel/` 总量 11,179 ≤11,400，净增 33 ≤100，停止线 ≤200。未改 `newton.py`、`driver.py`、`residual.py`、`frozen.py`、`vector.py`、`data/`/默认网格 |
| 专项测试 | `pytest -q tests/test_t49_cold_start_gas.py tests/test_initial_state.py` → **18 passed**（v2 合成测试 3 项 + 既有 15 项）；默认集无本地快照依赖、不跑全炉 |
| 全量 `pytest -q` | **668 passed, 1 failed, 5 deselected**（38.42 s）；唯一失败 `tests/test_hamel_source_index.py::SourceIndexTests::test_cli_skip_render_does_not_rewrite_png`，原因本机 `.venv` 缺 `pdfplumber`（`ModuleNotFoundError`），属环境缺件、与本卡无关，未安装依赖或改测试 |
| `tools/check_citations.py` | 退出码 **0**（无输出） |
| `tools/drift_check.py` | 退出码 **1**：触发 `dirty`（既有未跟踪环境文件 `.agents/`、`.claude/skills/`、`.cursor/skills/`、`.licenses/`、`docs/research/`、`recent_prs.json`、`uv.lock` 及本轮未提交修改）与 `metrics_stale`（工况指标最近变化 2026-11-24，距检查日 29 天；本轮无物理求解）。其余通过：`hamel/` 11,179 ≤11,400、`tools/` 15,083 ≤16,000、配置字段 29/34 未变、无阶段后缀、skill 副本一致 |
| `git diff --check origin/main...HEAD` | 退出码 **0**（无输出；`git diff --check` 工作树亦 0） |

---

## 7. 阶段门与下一步

| 阶段 | 状态 | 证据 |
|---|---|---|
| 阶段 A 只读审计 | **已完成**（`22cf8fc` 审查通过） | §1–§4；`ledger.json stage_A` |
| 原文答卷 / ADR 0065 | **已批准**（v1 → v2 accepted） | `refs/hamel/answers/T49-gas-initialization.md`；`docs/adr/0065...md` |
| 阶段 B v2 实现与合成测试 | **已完成** | §8；`hamel/solver/{precalc,initial}.py`；`tests/test_t49_cold_start_gas.py` 18 passed |
| 阶段 C v2 隔离回放（P0/P1） | **已执行；P0 原奇异复现通过、新初值残差可评价且雅可比满秩；P1 未收敛（`nu_max=200`）熔断** | §9；`ledger.json stage_C`；`.scratch/t49/v2_*`；v1 历史 `stage_C_v1` + `.scratch/t49/p1_*` |
| 阶段 D 8+8 回归与 S16 标准冷启动 | **未开始**（阶段 C 熔断、阶段 D 未解锁） | — |
| 正式求解 | **0 次** | — |

下一步：按任务卡与审查指令停在阶段 C 熔断处，不修改 `newton.py`/残差/容差/初值规则、不换规则重试、不进入阶段 D；等待审查对 P1 内层 200 次未收敛的裁定（`merit` 0.336→0.0934，停滞区步长 2^-12–2^-14、末段床底 H2O/H2/O2 残差主导，无 O₂/H₂/焦油归零或雅可比奇异）。本分支仅提交阶段 B/C v2 交付与诊断，不提交 PR。

---

## 8. 阶段 B v2（实现与合成测试）详细记录

- **`hamel/solver/precalc.py`**：
  - 新增 `_release_cumulative(frozen)`：校验 `feed_to_suspension∈(0,1)`、`pyro_bed_mol_s`/`pyro_freeboard_mol_s` shape 与非负有限；床区自底向上 `C_s += s·Q^b_b`、`C_b += (1-s)·Q^b_b`，`bed[b]=[C_s,C_b]`；床顶合流 `C_f=bed[0,0]+bed[0,1]` 后自由空间自底向上 `C_f += Q^f_i`、`free[i]=C_f`；不含一次风/二次风边界。
  - `cold_start_gas(base_bed, base_free, frozen)`：校验 `base_bed` `(n_bed,2,13)`、`base_free` `(n_free,13)` 非负有限；`total=base_bed.sum(axis=1)`，按当前冻结 `share` 重分相 `eq_bed[:,0]=total*share`、`eq_bed[:,1]=total*(1-share)`；返回 `np.maximum(eq_bed, q_bed)` 与 `np.maximum(base_free, q_free)`；全部 13 物种同一循环，无物种/格号/网格/工况特判。
  - 删除 `_initial_tar`；`_initial_inventory` 临时气只保留全炉平衡基底（`state.bed_gas_mol_s` 按首预计算 `share` 分相、`freeboard=flow.free_mol_s.copy()`），无规则焦油附加。
- **`hamel/solver/initial.py`**：`construct` 交替结束后调用 `cold_start_gas(result.state.bed_gas_mol_s, result.state.freeboard_gas_mol_s, result.frozen)` 一次，替换 `result.state` 两组气相数组；固相、温度、`frozen`、release、solid_context、记录与交替判据不动；`restart`/`nested_start`/`consistent`/后续刷新不经过 `construct`。
- **未改**：`newton.py`、`driver.py`、`residual.py`、`frozen.py`、`vector.py`、任何方程/动力学/输运/灰闭合/温度/容差/迭代上限/默认网格/`data/`/`tools/`。
- **合成测试** `tests/test_t49_cold_start_gas.py`（3 项测试函数，覆盖任务卡与 ADR v2 要求）：
  1. S16（16+16）：`bed 15`（进料格 `bed 14` 下方）释放使两相及上游严格正；两相摩尔分数一致；平衡床区总量按冻结 `share=0.65` 重分相（不保留输入 0.3/0.7）；自由空间床顶合流向上累计释放（3.5e-3+1e-5）。
  2. 8+8：CO 平衡主导取 \(N_{\mathrm{eq}}\)（不重复加 0.01 释放），O2 保持平衡极小还原态且不引入一次风氧，Ar 精确 0 且 `build_transform` 不变换、有源物种进入 log；源位置移动后最底格无源且上游累计不变。
  3. 物种置换等价（同步置换基底与冻结 pyro 物种轴）、仅自由空间 `1e-30` 痕量源传播且床区 0、非法 share（0/1/负/NaN，绕过 FrozenQuantities 输入检查直接测构造器）/负基底/NaN/负源/shape 错误均 `PrecalcError`；`construct` 仅替换气相数组，其余 7 字段逐位不变。
- 旧 `tests/test_initial_state.py` 中依赖已删 `_initial_tar` 的两项过期测试已移除。

---

## 9. 阶段 C v2（冻结快照隔离回放）详细记录

### 9.1 阶段 C 与阶段 D 的层次区分

- **阶段 C（本回放，已执行）**：只读 `.scratch/t48/s16_coldstart/{state.npz,frozen.pkl,release.pkl,failure.npz,run.json}`，在**冻结快照**上隔离验证：(P0) 原状态生产入口复现奇异；(P0-v2) 新初值原残差可评价与完整雅可比核查；(P1) 未修改 `newton.py` 的首轮内层 `damped_newton` 一次。不调用 `driver.solve_case`、不调用 `precalculate`、不刷新外层、不运行 φ 切换/外层对齐/终态核验。回放状态/失败态不是正式起点，`stage_C` 通过或不通过都不等同于正式冷启动通过。
- **阶段 D（未解锁、未执行）**：8+8 A 回归快照 + 8+8 A 标准冷启动一次 + T31 A 对照七项/温度剖面/关键流量，通过后 S16 同哈希副本 16+16 A 标准冷启动一次（含完整终态核验、21.7 kW 壁损、元素/能量、Corella 检查线、灰平衡、非负有效域、共同控制体/五组/Bild 7.10 七项对照）。本轮未触及。

### 9.2 证据与 P0 原状态复现（通过）

- 证据：`frozen 45779a57…`、`release 70d0db8d…`、`state 799ab252…`、`failure 5b115a84…`（与阶段 A 相同）；新增生产预计算 0、正式求解 0。
- P0 原状态：用未修改 `state.npz` 的 `x`、生产 `build_transform`/`build_rule`/`damped_newton`（`verify_jacobian=True`）：`status=NOT_CONVERGED`、`reason=雅可比不能求解：Singular matrix`、`iterations=1`、`trials=0`、20.66 s；`jacobian_verify=True`；失败矩阵 `.scratch/t49/v2_p0_failure.npz`：`zero_rows=[row 1010 bed[b=15,geo=0].gas_outflow.suspension.C10H8]`、`zero_cols=[]`、原始秩 `1e-12` 阈值 **946/1032**、缩放 \(R\cdot J\cdot C\) 秩 `1e-12`/`1e-14` 均 **1028/1032**、raw 奇异值 min/max 3.949e-24/1.040651567e8、scaled 1.574e-22/46228.19；`row 1010` x=1.01215e-20、残差 1.89357e-3、行范数 0、列范数 1.543e-20、diag 0、own_change 0、ulp_F 2.17e-19。与 T48 记录一致（SVD 尾部微差为 LAPACK 数值路径，秩与最大奇异值一致）。

### 9.3 P0 v2 新初值（通过）

- 新初值：从 `_equilibrium`/`_flows(initial=True)` 取纯平衡基底（未使用旧 `_initial_tar` 残留）；床区按 `frozen.feed_to_suspension=0.6665281429` 重分相；`cold_start_gas` 与纯内部释放累计 \(Q_{\mathrm{cum}}\) 逐槽 `max`；仅替换 `old` 状态的 `bed_gas_mol_s`/`freeboard_gas_mol_s`（`gas_only_replaced=True`，其余 7 字段逐位相同；`frozen.pkl`/`release.pkl` 哈希不变；掩码形状 `(16,7)` 不变）。
- **初始残差**（新初值，生产 L2 归一）：气 **0.296390**、固 **0.064427**、能 **0.144517**、底格 **2.2879e-4**、merit **0.335981**。旧 T48 初始 L2 为气 0.284393/固 0.001153/能 0.184318/merit 0.338901；总 merit 略降，但固相块由 0.001153 增至 0.064427，气相块由 0.2844 升至 0.2964，能量块由 0.1843 降至 0.1445（新气相组成改变反应/交换耦合，不是重复计量或方程改动）。
- **完整 1032×1032 雅可比（新初值，生产 `_jacobian`）**：有限；`zero_rows=[]`、`zero_cols=[]`；行范数 2.057e-7…8.187e7、列范数 0.01801…6.317e7；缩放矩阵 `R·J·C` 秩：`1e-14` **1032/1032**、`1e-12` **1032/1032**（`1e-10` 1007、`1e-8` 983）；scaled 奇异值 `1.681e-7 … 4.1047e4`；`gas_own_unresolvable_count=0`。`row 1009/1010/1022/1023` 恢复有效导数：`bed 15` 焦油槽 x=`8.828253e-4 / 1.262120e-3 / 4.416879e-4 / 6.314533e-4`，残差 `4.334e-4 / 6.196e-4 / -4.629e-4 / -6.618e-4`，行范数 `0.004107 / 0.005870 / 0.003940 / 0.005633`，列范数 `263.87 / 629.53 / 132.02 / 314.96`，diag `-2.091e-3 / -2.988e-3 / -1.663e-3 / -2.376e-3`，own_change `2.19e-10 / 2.97e-10 / 1.91e-10 / 2.61e-10`，ulp_F `5.42e-20 / 1.08e-19 / 5.42e-20 / 1.08e-19`，全部可分辨。
- **\(N_{\mathrm{eq}}\) vs \(Q_{\mathrm{cum}}\) 主导摘要**：见 §0 第 8 条及 `ledger.json stage_C.P0_new_initial.dominance`。要点：CO/CO2/H2/CH4/C2H4/N2/O2/Ar 由平衡基底主导（Ar 全 0；O2 保持还原态）；H2O（46/48 槽）、NH3（48/48）、H2S（28/48）、C6H6（48/48）、C10H8（48/48）由内部释放累计主导；无释放重复叠加到平衡主导组分上。
- **滞后与床底 O₂**：旧/新床区 `u0`：顶格 `1.28861→1.39794 m/s`、床底 `1.272486→1.276900 m/s`，最大相对差 8.485%（顶格）；床底总摩尔流 `1.260264→1.264636 mol/s`（+0.347%）；`frozen.feed_to_suspension=0.6665281429` 未重算；`frozen.k_bd_per_s` 未重算。新初值床底两相 `y_O2=2.17573e-23`（`c_O2=1.21945e-21 mol/m³`），旧 T48 床底 O2 出流 1.6425e-23/1.1090e-23（旧归一残差 0.07509/0.03757）；v2 将 O₂ 保持平衡还原态，不再有全床未反应 O₂。

### 9.4 P1 v2 完整首轮内层（未收敛，熔断停止）

- 调用：未修改 `newton.py` 的 `damped_newton(x1, evalx, sc1, inner_met(..., residual_tolerance=1e-6), rule1.trial, normalized_merit, SolverConfig(), journal=..., blocks=..., jacobian_layout=..., verify_jacobian=True, transform=..., final_check=rule1.final, project=False, deadline=3000s)`；无外层刷新、无 `solve_case`、无投影。首次逐列核验 `jacobian_verify=True`，无 `jacobian_mismatch`；200 次迭代分组雅可比均 102 组、fallbacks=0、separate=0。
- 结果：**`NOT_CONVERGED`，`reason=内层超过 nu_max`，`iterations=200`，耗时 635.55 s**（P0 原状态 20.66 s + P1 完整雅可比 25.00 s + 其余审计/组装，总回放 681.99 s）。
- **逐步 merit 与阻尼**（完整 200 步在 `ledger.json stage_C.P1.steps` 与 `.scratch/t49/v2_p1_journal.json`；下表为里程碑）：

| 迭代 | merit | 气/固/能（L2） | 接受步长 i / 2^-i | 试验数 | 主要最大步分量 |
|---:|---:|---|---:|---:|---|
| 1（起点） | 0.335981 | 0.29639 / 0.06443 / 0.14452 | i=6 / 0.015625 | 7 | free 13 温度 358.18 K |
| 2 | 0.334580 | 0.29605 / 0.06340 / 0.14240 | i=3 / 0.125 | 4 | free 13 温度 340.77 K |
| 3 | 0.301030 | 0.26238 / 0.05515 / 0.13687 | i=2 / 0.25 | 3 | free 13 温度 248.02 K |
| 5 | 0.152151 | 0.12129 / 0.04746 / 0.07865 | i=2 / 0.25 | 3 | free 13 温度 118.45 K |
| 10 | 0.130279 | 0.11765 / 0.02413 / 0.05048 | i=7 / 0.0078125 | 8 | free 13 温度 83.73 K |
| 20 | 0.129081 | 0.11738 / 0.02315 / 0.04845 | i=10 / 9.7656e-4 | 11 | free 13 温度 80.87 K |
| 40 | 0.128705 | 0.11724 / 0.02290 / 0.04792 | i=12 / 2.4414e-4 | 13 | bed15 悬浮 H2 −110.25 |
| 60 | 0.128586 | 0.11719 / 0.02282 / 0.04776 | i=13 / 1.2207e-4 | 14 | bed15 悬浮 H2 −157.57 |
| 100 | 0.128465 | 0.11713 / 0.02274 / 0.04763 | i=14 / 6.1035e-5 | 15 | bed15 悬浮 H2 −204.44 |
| 160 | 0.128230 | 0.11703 / 0.02260 / 0.04729 | i=12 / 2.4414e-4 | 13 | bed15 悬浮 H2 −104.39 |
| 180 | 0.127438 | 0.11669 / 0.02209 / 0.04623 | i=7 / 0.0078125 | 8 | free 13 温度 71.29 K |
| 200 | 0.093439 | 0.09208 / 0.00463 / 0.01519 | i=9 / 0.001953125 | 10 | bed15 气泡 C10H8 −183.67 |

- 阻尼统计：200 次全部有接受步（`accepted_i` 分布：i=14 55 次、13 49、12 24、9 17、11 17、10 10、7 7、8 6、6 4、2 3、4 3、1 2、5 2、3 1）；总试验 2489 次，200 接受、**202 次因 O₂ 幂变量 `s<0` 拒绝**、其余 2087 次为可行但 merit 未严格下降（继续减半）；全程 `projected=0`。第 10–180 次位于步长 \(2^{-12}\)–\(2^{-14}\) 的停滞平台（merit ≈0.1284），末段 180–200 降至 0.0934；没有阻尼失败、没有雅可比奇异/线性求解失败、没有分组回退。
- **终态（第 200 次后）**：merit **0.09341157**；L2 分块 气 **0.092056**、固 **0.004621**、能 **0.015165**（底格 2.2879e-4）；生产 `block_ratios`（最大绝对归一）气 0.056233、固 0.002207、能 0.012195，均仍远大于 `residual_tolerance=1e-6`；`residual_finite=True`、`temperatures_positive=True`、`rule.final ok=True`（非负/有效域检查通过）。失败前 15 大归一残差集中在床底：`bed15` 悬浮 H2O −0.05623、悬浮 H2 +0.04176、悬浮 O2 +0.03587、气泡 CO2 −0.03305、气泡 O2 +0.02231、床底温度 +0.01220、气泡 CO +0.01110 等。
- **痕量/组分退化检查**：末态 624 个气相槽中无负值、无新增零槽（48 个零槽仍全为 Ar，按设计精确 0 且不变换）；O2 末态范围 `1.3238e-30 … 7.0174e-6 mol/s`（幂变量，始终 >0；初值 9.18e-24…4.00e-23，中途可降至 1e-30 量级但未为零、未被投影）；H2 最小 `7.668e-9 mol/s`（`bed15` 气泡，log y=−18.686，无 exp 下溢）；C6H6 最小 `1.132e-7`、C10H8 最小 `2.594e-7`、C2H4 最小 `8.09e-9`；均有限正值，无组分归零或下溢。全部 log 变量最小 −18.686；无 `x<1e-30` 的非 Ar 气相槽。
- **失败快照（v2，保留；v1 不覆盖）**：`.scratch/t49/v2_p0_failure.npz`（P0 原 J）、`.scratch/t49/v2_p1_failure.npz`（第 200 次 x/y/F）、`.scratch/t49/v2_p1_state.npz`（v2 起点 x/y）、`.scratch/t49/v2_p1_final_state.npz`（第 200 次 x/y）、`.scratch/t49/v2_p1_journal.json`（200 次完整迭代、每步 trial/merit/blocks/largest/step）、`.scratch/t49/v2_p1_diagnostic.json`（P0/P0_new/P1 诊断）。v1 失败证据 `.scratch/t49/{p1_failure*,p1_journal.json,p1_start_diagnosis.json}` 未改动。
- **结论边界**：阶段 C v2 通过 P0 原奇异复现、通过新初值残差可评价与完整雅可比满秩/焦油槽导数恢复；但 P1 首轮内层在 `nu_max=200` 内未达到 `residual_tolerance=1e-6`（merit 0.336→0.0934），故按熔断停止，不进入阶段 D、不修改求解器/残差/容差/初值规则、不换规则重试，不给出任何 S16 物理判读。与 v1（起点 `TrialNotEvaluable`、0 步）相比已越过“初值不可评价/雅可比奇异”障碍，当前障碍属于方向可解但内层收敛/停滞与步长受限（O₂ 幂变量边界拒绝+可行未降试验）。
