# T48 报告：进料边界离散自洽性修复与 S16 守恒嵌套热启动对照

| 项 | 内容 |
|---|---|
| 任务卡 | [`docs/tasks/T48-feed-cell-alignment-and-s16-grid-refinement.md`](../../docs/tasks/T48-feed-cell-alignment-and-s16-grid-refinement.md)（PR #220） |
| 执行分支 / 起点 | `task/T48-feed-cell-alignment-and-s16-grid-refinement`；起点 `origin/main` `71a7f19d714e4e2239f89c12aa62f19c0ed0d3f8`（PR #220 已合并） |
| 物理基线 | PR #219 合并提交 `bbcd1071d8d574b7a3e12c7fdc385f6e96c24638`；开工前 `git diff bbcd107 origin/main -- hamel/` 为空 |
| 日期 | 2026-12-21 |
| 执行阶段 | **阶段 A（只读审计）已执行；阶段 B（修复 + 8+8 逐位回归）已执行；阶段 C 三轮均已执行：① 嵌套初值 1 次 `DAMPING_FAILED`；② O₂ 下界 F₁ 探针通过、正式复验 1 次 `NOT_CONVERGED`（雅可比奇异）止损；③ 2026-12-22 目标所有者终止嵌套热启动、改用现行默认标准冷启动 1 次 S16：初值构造通过，外层第 1 轮（切换前、`φ_init=0.3`）第 1 次内层迭代即 `NOT_CONVERGED`（雅可比奇异），已按硬止损交付失败诊断，未作物理判读** |
| 交付文件 | [`refs/hamel/answers/T48-feed-cell-alignment.md`](../../refs/hamel/answers/T48-feed-cell-alignment.md)、[`docs/adr/0064-s16-nested-initialization.md`](../../docs/adr/0064-s16-nested-initialization.md)、`hamel/solver/{frozen,precalc,initial,residual,driver}.py`、`tests/test_t48_feed_cell_alignment_gate.py`、本目录 `run_s16.py`、`analyze.py`、`analysis.json`、`ledger.json`、`report.md` |

## 0. 结论摘要

1. **输入身份**：阶段 A 要求的 9 份输入 SHA-256 全部 `OK`（A/C 的 7 个文件取 T41 账本的 `identity.case_sha256` 与 `snapshots.{A,C}.verification.expected`；另加 A `.scratch/t35/1x/release.pkl`、C `.scratch/t40-hotstart/release.pkl`）。未在反序列化前失配。
2. **阶段 A 缺陷定位**：生产路径中影响 S16 对照的固定底格假设只有三处：`precalc.bed_downflow()` 把新鲜燃料质量固定加到 `[-1]`；`residual._Context._bed_enthalpy()` 把燃料进料焓固定加到床底格；`initial.recompute_flows()` 调用 `bed_downflow()` 时没有传进料格。其余床底 `[-1]`（排灰、一次风、底格焦炭、自由空间底格/顶格）按 ADR 0009/0014 与模型结构保留。另有既有报告/诊断脚本的固定 8 格切片，已登记，不在阶段 C 复用时直接套用。
3. **阶段 B 修复**：复用 `_bounds()` 与 `feed_cell_index()` 派生燃料床区下标（全炉下标减 `n_free`，先判确属床区）；新预计算显式写入 `FrozenQuantities.fuel_feed_balance_index`（基准 8+8 → `7`，S16 几何 → `14`）；同一字段驱动两处 `bed_downflow()` 调用与 `_bed_enthalpy()` 的燃料焓项，一次风与排灰保持最底床格。字段缺失/None 的 8+8 历史快照保留原底格行为；细化网格缺字段、越界、bool/非整数或全炉/床区下标混用拒绝。
4. **8+8 逐位回归通过**：改前（T47 合并版同机）冻结 A/C 参考；改后同输入重放。A/C 的原快照与补入显式格号 `7` 的等价副本分别以 `ledger=False/True` 重放，完整 `AssemblyResidual` 均与对应参考逐位一致；A/C 分别一次生产预计算（硬超时 600 s，实测 47.355 s／47.190 s），`FrozenQuantities` 全部 77 个旧字段按字段名/类型/形状/原始字节逐位一致，`bottom_residual_kg_s` 与五项 `REPORTED_KEYS` 逐位一致；唯一结构增量为 `fuel_feed_balance_index=7`（`int`）。旧整对象摘要未直接比较。
5. **代码预算（全卡交付）**：阶段 B 后 `hamel/` 11,093 → 11,129（净增 36）；阶段 C 增加 `driver.py` 极简 `nested_start` 入口后 `hamel/` 为 **11,146** 行（全卡 `hamel/` 净增 **53**，仍在 60 行停止线内，总量 ≤11,400）。全卡代码合计净增 **800 行整**（`hamel/` 53 + 专项测试 273 + `run_s16.py` 332 + `analyze.py` 142，恰达 800 上限；`run_s16.py`/`analyze.py` 各自 ≤360）。未修改 `data/`、既有报告或已批准物理 ADR。
6. **阶段 C 首轮已执行并失败于首个内层牛顿步**：2026-12-21 答案卷获批准（并登记阶段 B 先于批准执行的程序偏差，保留 A/B 不重做）；ADR 0064 第 2 版获批准转 `accepted`，解锁阶段 C。几何探查 1 次、起点生产预计算 1 次、正式全炉求解 **1 次**（生产预计算总计 2 次 ≤40；累计墙钟 **351.51 s**，含代码缺陷排查前的探测/映射试跑 97.03 s，远低于 10800 s）。**初始化全部通过**（维数/形状/格号、父子几何、直接映射守恒、打包往返、灰平衡括号、有效域与起点残差可评价）；正式求解外层第 1 轮内层第 1 次迭代即 `DAMPING_FAILED`（「没有使归一残差严格下降的可行步」）：31/31 个阻尼试探全部因 O₂ 幂变量 `s < 0` 被拒绝（首个 `freeboard[b=0,geo=15].gas_outflow.gas.O2 = -1.100e-21`，末个 `freeboard[b=3,geo=12]...O2 = -1.141e-29`）。首个阻断是**内层牛顿在 O₂ 幂变量单侧边界 s≥0 上无可接受步**（父态 A 自由空间 `free 1/2` 与床气泡相 `bed 0–5` 为精确 0，床气泡相 `bed 6 = 2.694e-36 mol/s`、`bed 7 = 1.351e-9 mol/s` 并非全零；父态精确零槽位共 8 个，延拓后 16 个精确零槽位，连同 12 个极小正值共 28 个 `< 1e-24 mol/s` 槽位；ADR 0064 第 2 版未授权 O₂ 初值下界），不是映射守恒、容量、掩码、打包丢量或灰平衡失败。**首轮没有数值解，未产出五组物理诊断、共同控制体对照或七项验收表；`analyze.py` 仅输出失败诊断并返回非零。** 2026-12-21 目标所有者已在 T48 分支内授权一次 O₂ 初值下界受控复验（ADR 0064 第 3 版增补条款提交审查，待批准；批准后执行，见 §3.5）。
6b. **阶段 C O₂ 初值下界受控复验（2026-12-21，ADR 0064 第 4 版获批后）**：完成 `run_s16.py`（393 行 ≤420）、`analyze.py` 最小修改（161 行，路径参数 + 终态逐字段核验）与专项测试（18 passed）；原始守恒门通过后对 28 个 `<1e-24 mol/s` O₂ 出流槽位施加 `1e-24` 下界（16 精确零 + 12 极小正值，总抬升 2.8e-23 mol/s），刷新零反馈 F₀（114.02 s），按 driver 逻辑复现正式外层第 1 轮冻结态 F₁（112.66 s）并执行单步探针：**探针通过**（首接受步 i=2/step=0.25，merit 21.7071→16.2797；i=0,1 为可行性拒绝，O₂ 边界拒绝 0 次；起点 k7 自由灰占 merit² 97.18%、二范数 21.399→16.049 减小；对应格能量残差 max 0.6707→0.4871）。正式唯一一次 S16 复验（独立墙钟 488.88 s，生产预计算累计 6/40 次）外层第 1 轮内层第 3 次迭代以 `NOT_CONVERGED`「雅可比不能求解：Singular matrix」停止（iter1 merit 21.707→iter2 16.280→iter3 9.322，iter3 雅可比奇异，正式运行 1 次已用尽）；失败态 k7 自由灰二范数 8.024（占 merit² 74.09%，最大分量 5.602 在 `freeboard[b=15,geo=0].ash.free.k7`），能量块范数 0.984、最大格 15 能量残差 0.235。按硬止损不再重试/补丁；无收敛解，不产出物理对照/验收/机制判断。详见 §3.6。
6c. **标准冷启动一次 S16 复核（2026-12-22，ADR 0064 §4.5）**：按目标所有者决定终止嵌套热启动路线（`63f0377` 失败定位为 `bed 7` 映射到强氧化 `bed 15` 叠加 k7 灰失配导致 `bed 14/15` 对数 H2 下溢与雅可比奇异，不为单组分加补丁），改用现行默认标准冷启动路径（`nested_start=None`、`restart=None`、`SolverConfig()`、`φ_init=0.3→φ=1.0`、`gate_from=3`、`switch_at=2`）执行 **1 次** S16 全炉求解（`caffeinate -i`，墙钟 **712.50 s**，生产预计算 5/40 次、阶段 C 累计 11/46 次）。**初值构造通过**（4 个交替环，固相残差 `3.68e-7 → 4.20e-10 → 1.30e-10 → 1.64e-8`）；**外层第 1 轮（切换前、`φ_init=0.3`）第 1 次内层迭代即 `NOT_CONVERGED`「雅可比不能求解：Singular matrix（切换前）」**：无阻尼试探、直接奇异（merit 0.3389：气 0.2844、固 0.00115、能 0.1843、底 0.000229；雅可比 1032×1032、有限、条件数 1.336e31、秩 946、最小奇异值 7.79e-24；失败态 k7 自由灰仅 5.44e-5、占 merit² 2.57e-8，最大格能量残差在 freeboard 格 13 为 0.1007）。按硬止损立即停止，未重试/未改求解器；未收敛，未产出物理对照、验收或机制判断。详见 §3.7。
7. **专项测试**：`pytest -q tests/test_t48_feed_cell_alignment_gate.py`：**14 passed, 0 skipped**。默认测试集、引用检查与 `git diff --check` 结果见 §6。

---

## 1. 阶段 A：源项与边界只读审计

### 1.1 两套网格的几何区间、来源层级与实际格号

| 几何项 | 8+8 基准（A） | S16（16+16） | 来源层级 |
|---|---|---|---|
| 床区总高 / 直径 | 1.2 m / 0.15 m | 同左 | Hamel S.132–133 引用 Kurkela & Ståhlberg (1992) Table 3 p.5；ADR 0005 |
| 自由空间总高 / 直径 | 2.3 m / 0.25 m | 同左 | 同上 |
| 床区格高 / 格数 | 0.15 m × 8 | 0.075 m × 16 | 8+8 与锥段归自由空间最下格：ADR 0014 B；S16 `cell_heights` 覆盖：ADR 0039 §2 / `tools/campaign.py` |
| 自由空间格高 / 格数 | 0.2875 m × 8 | 0.14375 m × 16 | 同上 |
| 燃料口高度 0.12 m | **`bed 7`**（全炉 15；区间 0–0.15 m） | **`bed 14`**（全炉 30；区间 0.075–0.15 m） | 高度 0.12 m：Kurkela p.5–6 cited、ADR 0005，与 Hamel S.134 „unmittelbar über dem Düsenboden“ 相符；格号由 ADR 0014 B/0039 几何与 `feed_cell_index()` 求 |
| 一次风 + 蒸汽 + 吹扫氮 | `bed 7`（区间 0–0.15 m） | `bed 15`（区间 0–0.075 m） | 入口在布风板：ADR 0014 B、S.134；加入温度/混合等效焓：ADR 0014 C2 |
| 排灰 | `bed 7` | `bed 15` | 最底床格：ADR 0014 A5/ADR 0055 实现边界；任务卡固定边界 |
| 二次风高度 1.4875 m | **`free 6`**（区间 1.4875–1.775 m） | **`free 13`**（区间 1.4875–1.63125 m） | 高度 = 1.2 + 2.3/8 的派生几何：ADR 0014 B；必须落在格下边界：`interface_balance_index()`；S.132–135 原文只说“床层之上的自由空间”，无米制高度 |
| 锥段高度 0.2875 m | `free 7`（1.2–1.4875 m；直径 0.15→0.25） | **`free 15 + free 14`**（1.2–1.34375 m 直径 0.15→0.20；1.34375–1.4875 m 直径 0.20→0.25） | 原文与 Kurkela 未给锥段实际高度，ADR 0014 B 记为自由空间第 1 格 0.2875 m；S16 格高减半但锥段高度不缩放（ADR 0039 §2 只改 `cell_heights`） |
| 床区格号区间（衡算下标 0 为顶） | `bed 0` 1.05–1.2；`bed 1` 0.9–1.05；`bed 2` 0.75–0.9；`bed 3` 0.6–0.75；`bed 4` 0.45–0.6；`bed 5` 0.3–0.45；`bed 6` 0.15–0.3；`bed 7` 0–0.15 m | `bed 0` 1.125–1.2；`bed 1` 1.05–1.125；`bed 2` 0.975–1.05；`bed 3` 0.9–0.975；`bed 4` 0.825–0.9；`bed 5` 0.75–0.825；`bed 6` 0.675–0.75；`bed 7` 0.6–0.675；`bed 8` 0.525–0.6；`bed 9` 0.45–0.525；`bed 10` 0.375–0.45；`bed 11` 0.3–0.375；`bed 12` 0.225–0.3；`bed 13` 0.15–0.225；`bed 14` 0.075–0.15；`bed 15` 0–0.075 m | 由 `precalc._bounds()` 生成 |
| 自由空间格号区间 | `free 0` 3.2125–3.5；`free 1` 2.925–3.2125；`free 2` 2.6375–2.925；`free 3` 2.35–2.6375；`free 4` 2.0625–2.35；`free 5` 1.775–2.0625；`free 6` 1.4875–1.775；`free 7` 1.2–1.4875 m | `free 0` 3.35625–3.5；`free 1` 3.2125–3.35625；`free 2` 3.06875–3.2125；`free 3` 2.925–3.06875；`free 4` 2.78125–2.925；`free 5` 2.6375–2.78125；`free 6` 2.49375–2.6375；`free 7` 2.35–2.49375；`free 8` 2.20625–2.35；`free 9` 2.0625–2.20625；`free 10` 1.91875–2.0625；`free 11` 1.775–1.91875；`free 12` 1.63125–1.775；`free 13` 1.4875–1.63125；`free 14` 1.34375–1.4875；`free 15` 1.2–1.34375 m | 由 `precalc._bounds()` 与 `diameter_at()` 生成 |

已知对照（未改）：0.12 m 燃料口在 8+8 取 `bed 7`（全炉 15），S16 取 `bed 14`（全炉 30）；二次风 `free 6`／`free 13`；错置燃料参考焓流 `0.0130278 kg/s × −3,911,193 J/kg = −50.954 kW` 只用于定位，不据此估计净热差。

### 1.2 源项与边界调用位置（阶段 B 修改后行号）

| 环节 | 位置 | 审计结论 |
|---|---|---|
| 进料高度 → 格号 | `hamel/pyrolysis/release.py:65` `feed_cell_index()`；`hamel/solver/precalc.py:854` `_bounds()`；`precalc.py:845` `_fuel_feed_balance_index()` | 全炉数组先排自由空间（0..n_free-1），床区从 n_free 起；全炉 15→床 7、全炉 30→床 14；先判 `cell >= n_free`，再减 `n_free`，禁止负索引绕回 |
| 新鲜燃料入库（释放源） | `release.py:121/175` 调用 `feed_cell_index()`；`release.py:223` `_feed_sources()` 只向进料格当前状态加一次新鲜燃料；`release.py:395` `_state_flows()` | 床区燃料库存 W/P 与同粒级焦炭同输运；自由空间优先自由态；不把新鲜燃料加到其它格 |
| 未干燥/已干燥库存输运 | `release.py:251` `_two_inventories()`（`_nodes`/`_outflows`/`_linear solve`）；`release.py:395` `_state_flows()` | W、P 依 k_up/k_down/k_exit 与自由空间系数逐格输运；`τ=0` 即时极限不除法；床区最底格 down=0，经 `k_exit[-1]` 排出的未转化燃料在底格 |
| 逐格干燥与热解源 | `release.py:release_distribution()/_release_states()`；`precalc.py:803` `_release()`；`precalc.py:969` `_pyro_flows()`；`precalc.py:791` `bed_release_terms()` | 干燥释放水、热解释放气体/焦油并生成焦炭与灰；产物按库存所在格释放，**不强制全在进料格**；`_release` 把床区行放到 `[n_free:]`，形状与数组顺序一致 |
| 进料焓与外部焓向量 | `residual.py:609` `_Context._bed_enthalpy()`（阶段 B 修改）；`residual.py:362` `energies()`；`driver.py:_streams()` | 炉级外部进料总焓不变；逐格 `external` 中一次风/蒸汽混合等效焓在 `bed n_bed-1`，燃料焓在 `fuel_feed_index`；排灰出口焓仍在最底格 `leaving[-1]`；`gases()` 中一次风分相 `feed_s[-1]`/`feed_b[-1]` 保持底格；二次风在 `secondary_balance_index` |
| 固体下行递推 | `precalc.py:743` `bed_downflow()`、`precalc.py:83` `downward_mass_flow()`；调用点 `precalc.py:150/199` 与 `initial.py:70/95` | 加入向量 `added` 由燃料格号决定；排灰+燃料出口 `leaving[-1]` 仍在最底格；反应汇减失重；最底格残差只报告不改写 Ṁ_ab=0；两处调用使用同一派生格号（基准 7、S16 14） |
| 排灰与飞灰/底灰 | `precalc.py:884` `_drain_terms()` | 排灰组成取最底床格局部组成；φ=1 时排灰为 0；不随燃料口位置移动；`fuel_drain` 汇总床区出口燃料 |
| 初值重算 | `initial.py:70` `recompute_flows()`；`precalc.py:580` `_initial_tar()` | `recompute_flows` 复用 `_drain_terms`、`bed_downflow`、`bed_release_terms`；`_initial_tar` 用 `_bounds`+`feed_cell_index`，焦油初值只加进料格及以上（全炉下标 `rows[:cell+1]`），床区/自由空间切分 `rows[free:]`/`rows[:free]`；不把燃料初值固定最底格 |
| 自由空间体积与壁面 | `precalc.py:1011` `_free_volume()`；`residual.py:wall_area_m2()`/`_cell_volume_m3()`；`solver/sensitivity.py:section_volume_m3()/diameter_at()` | 含锥段真实体积与侧面积，按自由空间格几何 `count-1-balance` 计算；S16 锥段跨 `free 15+14`，不按固定 8 格或等高圆柱 |
| 二次风格界面 | `precalc.py:472` `_secondary_index()`；`release.py` 自由空间输运；`residual.py:280` `secondary_balance_index` | `interface_balance_index()` 校验 1.4875 m 必须落在格下边界；8+8=6、S16=13；不接受插值 |

### 1.3 `[-1]` 检索与固定 8 格假设

- **`hamel/` 内 `[-1]` 逐项审阅**：
  - `precalc.py:752` `added[-1]`（阶段 B 原固定底格 bug，已改为按 `fuel_index`，None 才底格）；
  - `residual.py` `_bed_enthalpy` 原底格燃料焓（阶段 B 已改为 `fuel_feed_index`）；`residual.py:269-270` 一次风相分到 `[-1]` 是设计边界（最底床格），`residual.py:366-367` 床面/自由空间底格耦合、`free_ext[-1]`、`free_up[0]`、`bed_up[0]`、`bed_down[-1]` 是床—自由空间界面与最底排灰边界，通用；`residual.py:289/293/351` 自由空间最底格回落与最底床格排灰是结构边界；
  - `precalc.py:100` `downward_mass_flow` 最底残差、`precalc.py:195-196` 自由空间最底格回落、`precalc.py:210` `k_exit[-1]` 最底床格排灰、`precalc.py:541-542` 床底 `flow.u0[-1]` 进料气泡份额、`precalc.py:758` 排灰/燃料出口底格、`precalc.py:800` 燃料出口底格、`precalc.py:910/914/918` 最底床格排灰组成与惰性份额——均为 ADR 0009/0014/0053/0055 规定的底格结构，不随燃料口位置变，未平移；
  - `release.py:415-416` 底格 downward 出流累加到体系出口、`release.py:488-490` 自由空间最底格回落系数、`release.py:325` 节点列表末项判状态——通用底/顶结构；
  - `initial.py:61-62/86-87` 自由空间回落与自由空间最底格存量、`driver.py:162/210` 燃料回落取自由空间最底格、`driver.py:655` 排灰出口温度取床底、`frozen.py:227` 最底床格 Ṁ_ab=0、`frozen.py:275` 自由空间最底格 θ↓=0、`frozen.py:306` 自由空间最底格掩码检查——通用结构边界。
  - 其他 `[-1]`（`pyrolysis/particle.py` 径向/时间网格末点、`newton.py` 历史/最小底格灰分、`driver.py` 记录尾项、`vector.py` 温度峰值等）与网格进料无关。
- **固定 8 格 / 固定二次风格 / 固定锥段假设**：
  - 生产 `hamel/` 中未发现除上述已修进料 bug 外的固定 8 格下标假设；`vector.py` 的 `CASE1_BED_CELLS/FREEBOARD_CELLS` 常量只供测试/默认参数；`precalc._load` 按 `cell_heights` 动态求 n_bed/n_free；自由空间体积与壁面按 `n_free` 动态；`residual`/`frozen` 所有数组按 frozen 形状校验。`tools/campaign.py` 的 S16 覆盖只改 `cell_heights`，无其它字段。
  - **报告与诊断工具**存在固定 8 格切片，已登记，阶段 C 的 `analyze.py` 不得直接复用这些切片：
    * `reports/t33-bed-to-secondary-audit/replay.py:25,150,219`：`FOCUS`、`range(8)`、`bed{cell}` 固定 8；
    * `reports/t46-zonal-heat-budget-and-t40-heating-audit/replay.py:24-25,182,196,264`：`SEGMENTS`/`MOLE_SEGMENTS` 固定 `bed 7`、`free 6/7` 与 `range(8)`；
    * `reports/t41-freeboard-enthalpy-and-profile-audit/replay.py:264,270-277`：固定 `free 7/6`、`bed 7/2/0` 与 `range(7)`；
    * `reports/t42-.../replay.py`、`reports/t42b-.../replay.py`、`reports/t35-.../ledger.py`、`reports/t36-.../{run.py,ledger.py}`、`reports/t37-.../replay.py`、`reports/t38-.../replay.py`：固定 `bed 7`、`free 6/7`、`range(8)`、`np.full(8,...)`、`values[-8:]`；
    * `tools/precheck_hover.py:428,767,883`：`CELL_LENGTH_M=0.2875`（自由空间 8 格）与 `np.full(8, u_bed)`；
    * `tools/initial_solids_diagnostic.py:97`、`tools/alternation_diagnostic.py:55`：调用 `bed_downflow` 未传 `fuel_index`（按默认底格，仅 8+8 正确）。
  - 这些报告/工具不在阶段 B 允许修改范围，未改动；它们不参与生产残差与 8+8 回归。阶段 C 计划在 `analyze.py` 中只按共同物理高度区间和 frozen 动态形状做聚合，禁止套用固定 8 格切片（见任务卡 §4）。

### 1.4 范围外缺陷判定

阶段 A 未发现影响 8+8 对照或阶段 C 生产路径的其它范围外缺陷。上述固定 8 格仅存在于既有报告/一次性诊断工具，已记录证据并在阶段 C 报告口径中规避；不触发停止上报。若审查方认为某个工具需要修复，应另立卡，不在本卡越界修改。

---

## 2. 阶段 B：统一燃料入口与局部守恒

### 2.1 修改（仅允许的四个生产文件）

| 文件 | 修改 | 净增行 |
|---|---|---:|
| `hamel/solver/frozen.py` | 新增 `fuel_feed_balance_index: int | None = None`；新增 `fuel_feed_index()`：字段缺失/None 且 `n_bed <= 8` 取历史底格 `n_bed-1`，`n_bed > 8` 缺字段拒绝；显式值须为非 bool 整数且在 `[0,n_bed)`；`__post_init__` 对显式值或细化网格调用校验 | +16 |
| `hamel/solver/precalc.py` | `_precalculate` 首部求一次 `fuel_index = _fuel_feed_balance_index(case)`；`bed_downflow` 新增 `fuel_index=None`（None 保持历史底格，显式值校验整数/范围，`added[fuel_index]=feed`，排灰 `leaving[-1]` 保持底格）；`_frozen` 透传并写入冻结量；新增 `_fuel_feed_balance_index(case)` 复用 `_bounds()`+`feed_cell_index()`，全炉下标 `< n_free` 即拒绝 | +17（22 增 5 删） |
| `hamel/solver/initial.py` | `recompute_flows` 调用 `bed_downflow` 时传 `frozen.fuel_feed_index()` | +1 |
| `hamel/solver/residual.py` | `_bed_enthalpy` 取 `fuel_feed_index = frozen.fuel_feed_index()`；一次风焓保留 `cell == n_bed-1`，燃料焓改由 `cell == fuel_feed_index` 加入（基准顺序保持 primary 后 fuel，逐位不变） | +2（3 增 1 删） |
| **合计** | 未改方程、动力学、壁损、悬停闭合、容差、默认 8+8 网格、`data/`、既有报告/ADR、`tools/` | **+36** |

预算：`hamel/` 11,093 → 11,129 行（净增 36，目标 ≤30、停止线 60、总量 ≤11,400）。超目标 6 行的原因见 §0 第 5 条；没有为压行数牺牲历史快照兼容与非法/混用下标校验。

### 2.2 8+8 逐位回归（同机、同输入、改前冻结 → 改后重放）

- **基线冻结（改生产代码前）**：HEAD `71a7f19`，`hamel/` 源码摘要 `22be43155b869814829da96502082dbc85216d639a91235ea7d265796b641eab`（与 T47 报告一致），11,093 行；A/C 未知量 518/496，闭合 A/C。参考由 `.scratch/t48/stage_b_ref.py baseline` 写入 `.scratch/t48/stage_b_baseline.{json,pkl}`；脚本复用 T47 `bench.py` 的输入哈希、环境、比较器与 `REPORTED_KEYS`，未改 T47 文件。
- **口径**：与 T47 §3 相同，按快照闭合分别传 `solver=replace(config, hover_closure=A/C)`、工况 φ=1、`iteration=1`、`consistency=False`、非绝热、诊断倍率 1.0；反馈 `solid_feedback`/`redirect_feedback` 在计时区外重建；单轮预计算硬超时 600 s。baseline A 预计算 **47.325 s**、C **46.513 s**（均 OK）。
- **参考摘要（改前）**：
  - A：残差 `ledger=False` sha256 前 16 位 `3ff23ffa415bf2c5`，`ledger=True` `3a7cf8161559cbad`；`bottom_residual_kg_s` canonical sha256 `207404fdcb22feb0…`。
  - C：残差 plain `fb802cf9bd7c6038`，ledger `efbd103071f4bcdf`；`bottom_residual_kg_s` canonical sha256 `16c915b8bb8198e1…`。
  - 完整字段摘要（77 字段、各项 `REPORTED_KEYS` 与原始字节）见本目录 `ledger.json` 的 `stage_B.baseline_summary`；本地完整参考仅保留 `.scratch/t48/`，未入库。
- **改后重放（同机新进程）**：`stage_b_ref.py compare`，输入 9 文件再次核验 OK；对每个状态执行：
  1. 原快照 `frozen.pkl`（无新字段/None）与 `replace(frozen, fuel_feed_balance_index=7)` 等价副本分别评价 `evaluate_residual(x, frozen, ledger=False/True)`；四个完整 `AssemblyResidual` 对象逐一与对应参考以 `bench.first_diff`（字段集合、类型、dtype、形状、C 顺序原始字节、正负零、标量位模式）比较，全部返回 `None`（逐位一致）；
  2. 同输入重放一次 `precalculate`：A **47.355 s**、C **47.190 s**（OK，均 <600 s）；`FrozenQuantities` 的 77 个旧字段逐字段按类型/形状/原始字节比较全部一致；唯一额外字段为 `fuel_feed_balance_index`，类型 `int`、值 `7`；`bottom_residual_kg_s` 与五项 `REPORTED_KEYS`（`reference_return_share`、`reference_elutriation_share`、`trajectory`、`hover_drift`、`ash_balance`）逐位一致；没有缺失旧字段。
- **门结果**：`overall_ok = true`；A/C 的 `residual.ok` 与 `precalc.ok` 均为 `true`。没有直接比较新旧整个 `FrozenQuantities` 的摘要（因为新增了格号字段），而是逐旧字段比较 + 单验新字段值。完整前后摘要/差异字段记录见 `ledger.json` 与 `.scratch/t48/stage_b_compare.json`。

### 2.3 局部测试覆盖

`tests/test_t48_feed_cell_alignment_gate.py`（14 项，全过无跳过）：

| 覆盖项 | 断言 |
|---|---|
| 基准/S16/非底格小例子 | `_bounds`+`feed_cell_index` 派生 15→7、30→14；燃料高度落在自由空间时报 `PrecalcError` |
| 独立手算加入向量、相邻界面下行流、最底残差 | 参数化 `(8,7)`、`(16,14)`、`(3,1)`：独立循环手算 `added`、`leaving`、`down`、`residual`，与 `bed_downflow` 逐位/等精度一致；燃料只在 `fuel_index` 加一次，排灰+燃料出口只在 `[-1]` |
| 旧快照与非法下标 | 8+8 无字段/None 与显式 7 等价，`replace` 后删除属性模拟旧 pickle；S16 缺字段/越界/bool/非整数/基准全炉下标 15 均拒绝 |
| 全炉/床区下标混用 | S16 传全炉 30、基准传全炉 15 均拒绝；定义域内 `fuel_index` 只接受床区整数下标 |
| 错放一格即使总和不变 | 质量错放：`fuel_index=14` 与 `15` 的 `down` 在第 14 格差进料量，底部残差与总进料相同，逐格比较可检出；焓错放：燃料焓从 14 移到 13 时外部焓向量总和不变，逐格 `external` 与逐格评价可检出 |
| 一次风/排灰仍在底格 | S16 合成冻结量：`external[15]` 只有一次风混合等效焓，`external[14]` 只有燃料进料焓；`leaving[-1]` 含底格排灰焦炭+灰焓；基准 8+8 显式7/None 的外部焓向量逐位相同且在底格 |
| 两条下行调用一致 | `initial.recompute_flows`（S16 `fuel_feed_balance_index=14`）结果与独立手算及直接 `bed_downflow(..., fuel_index=14)` 一致，与旧底格调用相比只在第 14 格差进料量；`precalc._fuel_feed_balance_index` 与 frozen 字段派生同值 |
| 释放仍沿输运逐格生成 | 小例子 `release_distribution`（进料在底格、向上输运）在上格与进料格均产生水、热解气、焦炭、灰，不把释放强制集中在进料格 |
| 掩码/几何校验 | 细化网格缺字段、越界、bool、全炉下标混用拒绝；旧 8+8 缺字段保留底格行为；燃料口落入自由空间几何拒绝 |

说明：工况 A/C 实景逐位回归由 `.scratch/t48/stage_b_ref.py` 强制入口执行并记录于 `ledger.json`；默认测试不依赖本地快照、不启动全炉（符合任务卡测试分层）。 任务卡 §6 另列的父子映射、掩码不兼容与失败状态禁止物理判定的测试属于阶段 C 实现范围；因审批硬门未满足，映射代码未实现，对应测试项随阶段 C 一并加入，未以 skip 占位。

---

## 3. 阶段 C：已执行（初始化通过，正式求解 1 次失败，仅失败诊断）

### 3.1 批准、预算与尝试记录

- 答案卷 2026-12-21 已明文批准；答卷 §8 登记阶段 B 先于批准执行的 CHARTER §4.4 程序偏差，追认并保留 A/B 成果不重做。
- ADR 0064 第 2 版 2026-12-21 获目标所有者批准，`status: accepted`；解锁约束：至多 1 次 S16 求解、180 min 单一硬墙钟、生产预计算 ≤40 次。
- 执行脚本 `run_s16.py`（332 行）与 `analyze.py`（142 行）。试跑记录如实登记：
  - attempt1：数组广播代码缺陷（`_extend_gas` 形状用错），在几何探查前停止（0.23 s，正式 0 次）。
  - attempt2：几何探查 1 次成功（96.78 s），映射时 `parent` 体积桩代码缺陷导致停止（96.80 s，正式 0 次）；随后修复并以 `--resume-probe` 复用已保存的一次探查结果，未重复探查。
  - 正式执行：几何探查沿用 attempt2 的 1 次结果；起点生产预计算 1 次（113.96 s）；正式全炉求解 1 次；累计墙钟 **351.51 s**（96.80 + 254.48 + 0.23），单一预算未超。正式运行 1 次、预计算总计 2 次，均无补跑/重试/换冷启动/延拓。

### 3.2 几何探查（`initial=False`，1 次，96.78 s）

- 细网格 `n_bed=n_free=16`、`n_class=7`；气相物种 13；Geldart B；`rho_p = 856.5566 kg/m³`；`d_bar = 1.415612e-3 m`、`d_sv = 7.512122e-4 m`；`T_ad = 971.520 K`（`T_init = 1073 K`）；`feed_to_suspension = 0.683798`。
- 床层容量 `profile.solids_mass` 16 格均为正，范围 `0.2394–0.2657 kg`（总和 **3.962915 kg**）；自由空间真实体积（含锥段两格 `free 15=0.003481`、`free 14=0.005739 m³`）总和 **0.1080086 m³**；活动掩码 `hover[16×7]`（粒级 3 共 15 格、粒级 4 共 8 格悬停）与 `free_absent[16×7]` 全 0；最大段数 32、最大轨迹时间 66567.9 s、p99 32870.0 s。

### 3.3 守恒映射、起点预计算与启动门（全部通过）

- 父态 A `.scratch/t31` 温度常值延拓、逐相逐物种气相出流保留上界面通量；父态各粒级床焦炭总量 `[0.05394, 0.06009, 0.10602, 0.06409, 0.06600, 0.08057, 0.41008]`（合计 `0.840779 kg`）；16+16 自由空间与床区按几何配对。
- 直接映射守恒最坏相对差：床焦炭 `0.0`、自由空间焦炭 `1.409e-16`、自由空间灰 `0.0`、气相上界面 `0.0`；打包往返全部 5 个固相数组逐分量 ≤1e-12（实际逐位一致）；掩码不兼容记录 51 项但受影响质量均为 `0.0 kg`，无 `slot_absent_transfer_mass`（0 项）；细自由格最大固体体积比 `0.01425 ≤ 1−ε_mf`。
- 起点生产预计算（`previous=mapped`、`previous_release=None`、`previous_drain=0`、`previous_fine_share=None`、φ=1、闭合 A、全参数 1.0）：`cell_division = "16×0.075 m + 16×0.14375 m"`、`fuel_feed_balance_index = 14`、`secondary_balance_index = 13`、底格残差报告量 `-0.071911 kg/s`（仅报告，不要求过终态门）；灰平衡 `T = 4.940915e-4`、`E0 = 1.566042e-4`、`E1 = 1.849722e-1`、`E = 4.940915e-4`、`w_f = 1.826076e-3`（`E0 ≤ T ≤ E1` 成立）。
- 启动门 9 项全部通过：维数/形状 `(16,2,13)`、`(16,13)`、5 个固相 `(16,7)`；格号 `fuel=14`、`secondary=13`、一次风/排灰床底 15；床格惰性物最小 `0.1903 kg ≥ 0`；状态/冻结/释放有限非负；有效域与起点残差可评价（三块归一残差：气 **0.09606**、固 **14.9376**、能 **0.67075**，原始最大绝对值 **183505.58**；不要求终态收敛门）。

### 3.4 正式求解与首个阻断（失败诊断；禁止物理判读）

- 正式全炉求解 **1 次**（`nested_start=(mapped_state, frozen_init, release_init)`；`nested_initial` 标记 `converged_restart=false, mapped_initial=true, phi_init=1.0, switching=false, gate_from=2, switch_at=null`）：外层第 1 轮、内层第 1 次迭代即 `DAMPING_FAILED`（`rounds=1, iterations=1`），原因「没有使归一残差严格下降的可行步」，总运行 43.74 s（正式段）。
- 首个失败位置：内层第 1 次迭代、merit=21.7071（气 0.20338、固 21.6820、能 1.02365、底格 7.20782），差分雅可比可解（`jacobian_ok=true`），步长范数 674.67（最大分量自由空间顶格温度 225.07 K）；31 次阻尼试探（i=0…30，步长 1→9.31e-10）**全部 reject**，拒绝原因均为「幂变量 s < 0」，首个 `freeboard[b=0,geo=15].gas_outflow.gas.O2 = -1.100e-21`，末个 `freeboard[b=3,geo=12].gas_outflow.gas.O2 = -1.141e-29`；接受步数 0，O₂ 越界拒绝 31 次。
- **根因定位（2026-12-21 事实更正）**：父态 A 的自由空间 O₂ 出流在 `free 1`、`free 2` 为精确 0（`free 0/3/4/5/7` 为 1e-89–1e-84 量级极小正值，`free 6` 为 2.32e-15）；床区气泡相 O₂ 出流实际为 `bed 0–5 = 0`、`bed 6 = 2.693908e-36 mol/s`、`bed 7 = 1.350592e-9 mol/s`（**并非 8 格全为 0**；早期草稿该处有笔误，已按父态快照逐槽位更正）。父态精确零槽位共 8 个（自由空间 2 + 床气泡相 6），按 ADR 0064 §2 延拓 ×2 后为 16 个精确零槽位；连同延拓后 12 个极小正值（< 1e-24 mol/s），共 28 个 O₂ 出流槽位低于 1e-24。ADR 0064 第 2 版固定规则未包含 O₂ 初值下界，首步任何负的 s 分量在 s≥0 定义域被拒，缩步无法得到可行且下降的试探点。该阻断为**内层牛顿 O₂ 幂变量零/单侧边界**，非映射守恒、容量、掩码不兼容、打包丢量、负惰性库存或灰平衡括号失败；首轮正式运行次数已达 1 上限，按 ADR 0064 第 2 版失败即停。
- **终态核验与物理判读未执行**：无收敛解，三块终态残差、外层对齐、床底、灰、非负、有效域、Corella、元素、总能量与 21.7 kW 均不进入通过判定；五组物理诊断量、共同控制体聚合、七项湿基验收对照、S16−A 偏差与分流判据均**不产出**（`analysis.json` 仅记录 `converged=false, numeric_passed=false, status=DAMPING_FAILED`；`analyze.py` 返回 1）。失败不得填入物理对照表，也不抹去阶段 B 已通过的修复回归。
- **首轮唯一下一步建议（任务卡 §5）**：未取得合格数值解，首个阻断已定位为 S16 嵌套起点 O₂ 幂变量零边界初值（父态零 O₂ 出流被精确映射）。后续应另立求解手段 ADR 或按目标所有者授权在 T48 内增补 ADR 条款，审查是否参照 ADR 0060 第 2 项/ADR 0062(b) 为 S16 嵌套起点引入 O₂ 初值下界；在本卡内不改映射/方程/容差。2026-12-21 目标所有者已据此授权一次 O₂ 初值下界受控复验（见 §3.5）。

### 3.5 T48 阶段 C 增补：O₂ 初值下界受控复验授权（步骤 1 文档已完成，ADR 待批准，求解未执行）

- **2026-12-21 目标所有者授权**（不另开新卡，在当前 T48 分支内执行）：
  1. **唯一变量**：沿用 ADR 0060 §2 先例，仅对求解初值副本中全部 `< 1e-24 mol/s` 的 O₂ 气相出流槽位施加 `max(n_O2, 1e-24)`（按父态快照核对为全部 **28** 个槽位：**16 个精确零 + 12 个极小正值**）；不修改 `hamel/`、残差/有效域/收敛门，不加大阻尼或牛顿迭代上限，不叠加 `free_ash_state` 或冷启动回退。
  2. **代码预算放宽**：全卡净增代码上限由 800 行放宽至 **900 行**；`run_s16.py` 若需超出 360 行，上限同步放宽至 **420 行**；`hamel/` 保持零新增（不突破 60 行停止线）。
  3. **求解额度与留痕**：阶段 C 追加至多 **1 次**正式 S16 全炉求解（独立单调计时、硬墙钟 180 min、生产 `precalculate` 阶段 C 累计 ≤40 次，含首轮已用 2 次）；首轮 `DAMPING_FAILED` 记录与 `.scratch/t48/s16/` 证据完整保留不得覆盖；复验证据落盘独立子目录 `.scratch/t48/s16_o2floor/`，报告与账本分节对照两次运行。
  4. **硬止损线**：仅此一次 O₂ 下界复验机会。若冻结态单步探针未过，或本次求解再次失败（含被 k7 粗灰残差/灰平衡卡死），立即止损收尾并交付 T48（保住阶段 B 修复），绝不在 T48 内叠加第二次补丁。
- **步骤 1（本次提交，已完成）**：修订 `docs/adr/0064-s16-nested-initialization.md` 增补 §4.4（原始映射态先通过 §5 全部守恒与打包往返门 → 独立初值副本上施加 O₂ 下界并逐项记录槽位名/原值/抬升量 → 刷新起点预计算与反馈 → 正式求解前强制冻结态单步探针，记录接受步/O₂ 主要限制项/k7 灰残差方向/新障碍，探针未过正式求解 0 次）；更正本报告与账本的父态床气泡相 O₂ 事实笔误；同步更新 `docs/STATUS.md` 登记扩权与 900 行上限。**ADR 0064 第 3 版增补当前为 `status: proposed`，提交并等待审查批准；获批前不修改 `run_s16.py` 与专项测试，不执行复验或任何新的 S16 求解。**
- **当前计数**：步骤 2 未开始；本次授权尚未新增任何正式求解、生产预计算或探查调用（阶段 C 仍为正式全炉求解 1 次、生产预计算 2 次、探查 1 次、首轮累计 351.51 s；复验独立计时 0 s）。
- **2026-12-21 第 4 版增补修订（按 Codex 审查 5 项意见，仍待审查批准，求解仍暂缓）**：ADR 0064 第 3 版未获批准，已修订为第 4 版（`status: proposed`）：① [P1-1] 单步探针对象改为正式外层第 1 轮冻结态 F₁（F₀ 为零反馈起点；探针按 driver 复现 F₁ 并以 `pack_state(result.state, result.frozen)` 取正式起点，核对未知向量/冻结量/槽位/掩码；接受步仅诊断不写回，正式 `nested_start` 仍传 F₀ 三元组）；② [P1-2] 预计算累计 40 次细目固定为首轮 2 + 复验原始启动门 1 + 抬升刷新 F₀ 1 + 探针复现 F₁ 1 + 正式首轮 F₁ 1 = 6，剩余 34；`free_ash_state` 仅禁止额外预热/覆盖，保留生产 `precalculate` 内部正常灰平衡链；③ [P1-3] 步骤 2 允许最小修改 `analyze.py`（仅增复验输入目录/独立输出路径参数与收紧终态逐字段核验，`heat_relative=None` 等缺失一律判失败，禁止 `or 0.0`）；④ [P2-1] 探针通过定义容许正常阻尼回溯拒绝，仅以无接受步/异常/新障碍判未过；⑤ [P2-2] 起点与首个接受步均记录 k7 自由相灰残差归一二范数、最大分量、对总 merit 平方贡献比例、对应格能量残差与 O₂ 边界拒绝次数。步骤 2 仍未开始，新增求解/预计算/探针/计时均为 0。

### 3.6 阶段 C O₂ 初值下界受控复验结果（2026-12-21，ADR 0064 第 4 版 `accepted`）

- **批准与执行**：2026-12-21 目标所有者批准 ADR 0064 第 4 版转 `accepted`，放行步骤 2。仅修改 `run_s16.py`、`analyze.py`（最小：路径参数 + 终态逐字段核验）与专项测试；`hamel/` 零新增。执行命令：
  - `.venv/bin/python reports/t48-feed-cell-alignment-and-s16-grid-refinement/run_s16.py --o2floor`（从首轮已落盘探查 `.scratch/t48/s16/probe.json` 复用，不重复探查；证据全部写入 `.scratch/t48/s16_o2floor/`，首轮目录原样保留）
  - `.venv/bin/python reports/t48-feed-cell-alignment-and-s16-grid-refinement/analyze.py --s16-dir .scratch/t48/s16_o2floor --out reports/t48-feed-cell-alignment-and-s16-grid-refinement/analysis_o2floor.json`（返回码 1，仅失败诊断）
- **预算与计数**：独立单调硬墙钟 **488.88 s**（< 10800 s）；生产 `precalculate` 累计 **6/40** 次：首轮 2 + 复验原始启动门 1（113.62 s）+ 抬升刷新 F₀ 1（114.02 s）+ 探针复现 F₁ 1（112.66 s）+ 正式首轮 F₁ 1（113.51 s）= 6，剩余 34 次；正式全炉求解 **1 次**（已用尽本次授权额度），无重试/补跑/冷启动/延拓。累计阶段 C 两次运行墙钟 351.51 + 488.88 = 840.39 s。
- **原始守恒门（抬升前）**：首轮 `.scratch/t48/s16/` 记录的 9 份输入哈希与 S16 副本哈希 `95c3ce55…` 再次核对一致；原始映射态直接映射守恒（床焦炭 0.0、自由空间焦炭 1.409e-16、自由空间灰 0.0、气相上界面 0.0）、打包往返 5 个固相数组逐位一致（最坏 0.0）、边界耦合、有效域与起点残差可评价均通过；原始启动门生产预计算 113.62 s 通过。
- **O₂ 下界抬升（独立初值副本；不写回原始映射态）**：对 `gas_outflow`/`O2`/`<1e-24` 槽位施加 `max(n_O2, 1e-24)`，共 **28** 个槽位（**16 个精确零** + **12 个极小正值**），每项槽位名/原值/抬升量见 `.scratch/t48/s16_o2floor/o2_lift.json`；总抬升量 `2.80e-23 mol/s`；未调用 `free_ash_state` 额外预热/覆盖。
- **F₀ 与 F₁**：抬升后零反馈起点预计算得 F₀（114.02 s；`cell_division="16×0.075 m + 16×0.14375 m"`、`fuel_feed_balance_index=14`、`secondary_balance_index=13`、`bottom_residual_kg_s=-0.071911`、灰平衡 `w_f=1.826076e-3`、`E0=1.566e-4 ≤ T=4.940e-4 ≤ E1=0.1850`）。按 driver 首轮 `_precalc` 逻辑以 `solid_feedback(state_raised, F₀)` 与 F₀ 的排灰/燃料回落/释放/细灰份额重算得 F₁（112.66 s，`n_unknown=1038`、`cell_division`、`fuel_feed_balance_index=14`、`secondary_balance_index=13`、`masks hover_sum=23/free_absent_sum=0`、槽位名摘要 `c08f3ea8…`）。探针保存的 F₁ 与正式首轮一致（正式 iter1 merit 21.70708 与探针起点 merit 完全相同；正式首轮 frozen 的掩码、格号、`n_unknown=1038` 与探针核对一致：`masks_equal=true, fuel_index_equal=true, secondary_equal=true, slots_len=1038`）。
- **F₁ 冻结态单步探针（通过）**：在 F₁ 起点 `pack_state(result.state, result.frozen)` 上按生产变换/尺度/分块/分组雅可比/三层规则/30 级阻尼执行一次牛顿步：
  - 分组雅可比 102 组、0 回退、0 逐列回退；步长范数 674.674（最大分量 `freeboard[b=15,geo=0].temperature` 225.072 K）；
  - 归一 merit 起点 **21.7071**（气 0.2034、固 21.6820、能 1.02365、底 7.20782）；i=0、1 因「feasible 不满足」拒绝，i=2（step=0.25）接受，**merit=16.2797**；O₂ 边界拒绝 **0** 次；正常阻尼回溯拒绝未判新障碍；
  - k7 自由相灰（起点 → 首接受步）：归一二范数 **21.399 → 16.049**（减小），最大分量 **14.9376 → 11.2030**（槽位 `freeboard[b=15,geo=0].ash.free.k7`），对总 merit² 贡献比例 **97.18% → 97.18%**（仍绝对主导）；对应自由格能量残差（归一，最大格 15）**0.67075 → 0.48706**（逐格值见 `o2_probe.json`）；k7/能量变化方向均为减小；
  - 接受步仅作诊断，未写回初值；正式 `solve_case(..., nested_start=(state_raised, F₀.frozen, F₀.release))` 传入抬升后 F₀ 三元组。
- **正式唯一一次 S16 复验（失败，硬止损）**：`NOT_CONVERGED`「雅可比不能求解：Singular matrix」，外层 `rounds=1`、内层 `iterations=3`，正式段 278.47 s（含首轮 F₁ 预计算 113.51 s）。
  - iter1：merit 21.7071（气 0.2034/固 21.6820/能 1.02365/底 7.20782）；阻尼试探 i=0、1 因 O₂ 幂变量 `s<0` 拒绝，i=2（0.25）接受 → merit 16.2797；
  - iter2：merit 16.2797（气 0.2502/固 16.2606/能 0.7490/底 7.20782）；i=0 因 `s<0` 拒绝，i=1（0.5）接受 → merit 9.3222；
  - iter3：merit 9.3222（气 4.4545/固 8.1298/能 0.9835/底 7.20782，其中气相块由 0.250 明显回涨），**雅可比线性求解 Singular matrix**（`jacobian_ok=false`），无试探步，随即停止；
  - 失败态残差（`analysis_o2floor.json` failure_diagnostics）：k7 自由相灰归一二范数 **8.0242**、最大分量 **5.6016**（`freeboard[b=15,geo=0].ash.free.k7`）、占 merit² **74.09%**；自由格能量残差最大格 15 **0.2350**（逐格 0–9 约 ±0.001–0.002，10–15 依次 -0.0177/+0.0295/-0.0619/+0.1287/-0.2210/+0.2350）；块范数气 4.4545、固 8.1298、能 0.9835；
  - **首个阻断定位**：不是 O₂ 零边界（探针与 iter1/iter2 均可接受步），而是在第 3 次内层迭代进入气相残差回涨/床底及灰-能量耦合区后分组雅可比奇异、无法解出牛顿方向；当前不得在 T48 内再叠第二次补丁或重试（硬止损线）。
- **终态核验与物理判读**：未收敛，`terminal_checks` 仅 `converged=false`；未产出五组物理诊断、共同物理控制体聚合、七项湿基对照或分流结论（`analysis_o2floor.json` 只有失败诊断，`analyze.py` 返回 1）。阶段 B 已通过的修复与 8+8 逐位回归保留不变。
- **唯一下一步（硬止损交付）**：T48 内不再重试/补丁；若继续，应另立卡或授权分析第 3 次迭代雅可比奇异的成因（气相块回涨、k7 自由灰仍占 merit² 74%、床底残差 7.21 未降）及是否需 O₂ 下界以外的求解手段；本报告不给出 S16 物理对照或机制结论。

### 3.7 标准冷启动一次 S16 复核（2026-12-22，ADR 0064 §4.5，失败止损）

- **批准与口径**：目标所有者 2026-12-22 决定终止嵌套热启动路线，改用现行默认标准冷启动路径执行一次 S16（16+16，闭合 A）全炉求解，直接检验 S16 在自洽初值下的收敛性与物理响应；`hamel/` 零新增（`git diff origin/main...HEAD -- hamel/` 与 `63f0377` 完全一致，5 文件净增 +53 行）；不引入新数值技巧或特定组分补丁；代码预算上限调至 960 行、`run_s16.py` ≤440、`analyze.py` 0 改动；本次独立预计算上限 40 次（阶段 C 累计上限 46），单次硬墙钟 10,800 s。
- **入口**：`run_s16.py --cold-start`（429 行）；输出目录 `.scratch/t48/s16_coldstart/`；启动前复核 `s16_case.json` SHA-256 与 `.scratch/t48/s16/stage_c_run.json` 一致（`95c3ce55…`），`fine.n_bed=16`、`fine.n_free=16`、`_fuel_feed_balance_index(fine)=14`；直接调用 `driver.solve_case(..., config=SolverConfig(), restart=None, nested_start=None)`，挂载 `driver.precalculate` 计数包装与 10,800 s 超时；`.scratch/t48/s16/`、`.scratch/t48/s16_o2floor/`、`analysis.json`、`analysis_o2floor.json` 均保持原样未覆盖。
- **执行命令**：
  - `caffeinate -i .venv/bin/python reports/t48-feed-cell-alignment-and-s16-grid-refinement/run_s16.py --cold-start`
  - `.venv/bin/python reports/t48-feed-cell-alignment-and-s16-grid-refinement/analyze.py --s16-dir .scratch/t48/s16_coldstart --out reports/t48-feed-cell-alignment-and-s16-grid-refinement/analysis_coldstart.json`（返回码 1，仅失败诊断）
- **耗时与预计算**：总墙钟 **712.50 s**（< 10,800 s）；`production_precalc=5`（≤40，阶段 C 累计 `6+5=11` ≤46），全部 `iteration=1, consistency=false`，单次耗时 95.67、108.90、108.31、108.23、107.84 s，合计 529.0 s；其余约 183.5 s 为初值构造与首次内层雅可比组装/求解。
- **初值构造（通过）**：4 个“固相牛顿 → 预计算”交替环，各环固相残差 `3.680e-7`（5 步）、`4.204e-10`（3 步）、`1.304e-10`（2 步）、`1.645e-8`（1 步），交替相对变化末环 `up 1.11e-3 / down 2.03e-3 / return 3.33e-3`；`φ_init = 0.3`，`φ = 1.0`；`note` 空（未超交替上限）。
- **外层第 1 轮（切换前）**：`φ_init = 0.3`；内层第 1 次迭代即 `NOT_CONVERGED`「雅可比不能求解：Singular matrix（切换前）」，**雅可比奇异发生在求解方向之前，无任何阻尼试探（trials=0）**；首轮 `iterations=1`、`rounds=1`。失败点 merit **0.3389**（气 0.2844、固 0.001153、能 0.1843、底 0.000229）；`jacobian_ok=false`，`step norm/max` 均为空。保存的 `failure.npz`：`J` 形状 1032×1032、全部有限、条件数 **1.336e31**、1e-12 相对阈值下秩 **946**、最小奇异值 **7.79e-24**、最大奇异值 1.0407e8；未知量数 1032（槽位名首 `freeboard[b=0,geo=15].gas_outflow.gas.CO`，末 `bed[b=15,geo=0].char.bed.k7`）。失败态诊断：自由空间 k7 自由灰归一二范数 **5.438e-5**、最大分量 4.773e-5（`freeboard[b=15,geo=0].ash.free.k7`）、占 merit² **2.57e-8**；自由格能量残差归一值最大在 `freeboard` 格 13 为 **0.1007**（其余格约 −0.0038…−0.0024）；块范数气 0.2844、固 0.001153、能 0.1843。
- **奇异矩阵精确根因（离线复核确认）**：对 `failure.npz` 中 `1032×1032` 雅可比 `J` 复核：`zero_cols = 0`（无零列），**唯一全零行为 `row 1010`**，对应槽位 `bed[b=15,geo=0].gas_outflow.suspension.C10H8`（床底格悬浮相萘出流）。该槽初值仅 `1.01215e-20 mol/s`（对数坐标 `y = -46.0396`），而床区固体下行混合在 `bed 15` 实际释放的萘源项与衡算残差为 `+1.89357e-3 mol/s`（即 `pyro_bed_mol_s[15, C10H8]`，与 `bed 14` 进料格焦油初值错位同源）；对数坐标下有限差分扰动 `|ΔF| ~ 1.8e-26`，远低于该残差处的 float64 精度间距 `~2.2e-19`，差分被舍入吞掉，整行导数为零，导致 `J` 数值奇异（秩 946/1032）。上游来源为 `hamel/solver/precalc.py:571–593` 的 `_initial_tar`：其 `rows[: cell + 1, ...]` 按进料格 `cell` 向上赋焦油初值，但阶段 B 修复后退料口 `bed 14` 与最底床格 `bed 15` 分离，导致最底床格 `bed 15` 漏加焦油初值（8+8 时进料格即最底格 `bed 7`，二者重合未暴露），从而打破了 ADR 0054 第 59 行“焦油初值按热解产率赋正值，不是 `10⁻²⁰`”的前提。该根因属初值构造（`hamel/` 实现）问题，按目标所有者与 Codex 决定**不在 T48 内修补**，移交 T49 处理。
- **首个阻断条件**：冷启动初值构造成功后、外层第 1 轮（`φ=0.3` 切换前）第 1 次内层迭代的分组雅可比为数值奇异矩阵（秩亏 86，最小奇异值 7.79e-24），无法解出牛顿方向；未进入 `φ=0.3→1.0` 切换第 2 轮，亦未进入任何阻尼试探。按硬止损立即停止：正式求解 1 次（已用尽本次授权额度），无重试、无补丁、未改求解器。
- **终态核验与物理判读**：未收敛，`terminal_checks` 仅 `converged=false`（其余字段为空）；未产出五组物理诊断、共同物理控制体聚合、七项湿基对照或分流结论（`analysis_coldstart.json` 仅失败诊断，`analyze.py` 返回 1）。阶段 B 已通过的修复与 8+8 逐位回归、三轮阶段 C 失败记录全部保留。
- **结论性说明（非物理判断）**：T48 三次阶段 C 尝试（嵌套初值、O₂ 下界 F₁ 探针后正式求解、标准冷启动）均未获得 S16 收敛解，全部为失败诊断；按 CHARTER §2.1/§2.2 不进入 S16 验收或机制判断。`docs/STATUS.md` 与 `ledger.json` 已同步登记终止与结项。

---

## 4. 阶段门与证据状态

| 阶段 | 状态 | 证据 |
|---|---|---|
| 阶段 A 只读审计 | 已执行 | 本文 §1；9/9 输入哈希；几何/调用表 |
| 阶段 B 修复 + 8+8 回归 | 已执行并通过 | 本文 §2；`ledger.json`；专项测试 14 passed |
| 答案卷 | **2026-12-21 已明文批准**（追认阶段 B 先于批准的偏差，保留 A/B 成果） | `refs/hamel/answers/T48-feed-cell-alignment.md` §8；`docs/STATUS.md` |
| ADR 0064 | 第 2 版已批准并执行首轮；第 4 版（§4.4 O₂ 初值下界+F₁ 单步探针）2026-12-21 已批准并执行复验；**2026-12-22 增补 §4.5：终止嵌套热启动，批准一次默认标准冷启动 S16 复核** | `docs/adr/0064-s16-nested-initialization.md` §4.4、§4.5、§8 |
| 阶段 C S16 映射/探查/求解 | **已执行：初始化通过，正式求解 1 次失败（DAMPING_FAILED）** | 本文 §3；`analysis.json`；`ledger.json` `stage_C` |
| O₂ 初值下界受控复验 | **已执行：F₁ 探针通过，正式复验 1 次 `NOT_CONVERGED`（雅可比奇异）止损；仅失败诊断** | 本文 §3.6；`analysis_o2floor.json`；`ledger.json` `o2_floor_reverification` |
| 标准冷启动一次 S16 复核（§4.5） | **已执行：初值构造通过，外层第 1 轮第 1 次内层迭代 `NOT_CONVERGED`（雅可比奇异）止损；仅失败诊断** | 本文 §3.7；`analysis_coldstart.json`；`ledger.json` `cold_start_reverification` |
| 物理判读/验收对照 | **未执行（无收敛解，禁止物理判断）** | 任务卡 §5/§6；本文 §3.4 |

---

## 5. 复现命令

```sh
# 阶段 A 输入哈希（9/9；缺失/失配退出码 2；复用 T47 bench.verify_inputs，不覆盖 T47 账本）
.venv/bin/python -c "import importlib.util as u; s=u.spec_from_file_location('b','reports/t47-opt1-solver-performance/bench.py'); b=u.module_from_spec(s); s.loader.exec_module(b); rows,bad=b.verify_inputs(); print(len(rows),'inputs;', 'OK' if not bad else bad); raise SystemExit(2 if bad else 0)"

# 阶段 B 专项测试（默认集，无跳过）
.venv/bin/python -m pytest -q tests/test_t48_feed_cell_alignment_gate.py

# 阶段 B A/C 逐位回归（本地快照，硬超时 600 s/次；参考已在 .scratch/t48 冻结）
.venv/bin/python .scratch/t48/stage_b_ref.py compare
```

注：`stage_b_ref.py` 为临时复现脚本，位于 `.scratch/t48/`，不入库；完整参考 `.scratch/t48/stage_b_baseline.pkl` 与重放结果 `.scratch/t48/stage_b_compare.json` 留在本地；账本保存摘要与门结果。数值命令均在 Cursor 沙箱外运行；未改 `OPENBLAS_NUM_THREADS`，未写包装脚本。

---

## 6. 测试、检查与代码预算

| 检查 | 命令 | 结果 |
|---|---|---|
| 专项测试 | `.venv/bin/python -m pytest -q tests/test_t48_feed_cell_alignment_gate.py` | **19 passed**，0 skipped |
| 默认测试集 | `.venv/bin/python -m pytest -q` | **666 passed, 1 failed, 5 deselected**；唯一失败 `tests/test_hamel_source_index.py::SourceIndexTests::test_cli_skip_render_does_not_rewrite_png`，原因本机 `.venv` 无 `pdfplumber`（`ModuleNotFoundError: No module named 'pdfplumber'`），属环境缺件、与本卡无关；未安装依赖或改测试 |
| 引用检查 | `.venv/bin/python tools/check_citations.py` | 退出码 **0**（无输出） |
| 空白检查 | `git diff --check` | 退出码 0 |
| 代码预算 | `bench.source_digest()` 行数/`git diff --numstat` | 全卡最终：`hamel/` 11,093 → **11,146**（`hamel/` 净增 **53**，停止线 60，总量 ≤11,400，相对 `63f0377` 零改动）；代码合计净增 **940**（hamel 53 + 测试 297 + `run_s16.py` 429 + `analyze.py` 161，放宽后上限 960；`run_s16.py` ≤440、`analyze.py` 0 改动=161）；`hamel/` 零新增 |
| 其他禁区 | `git status` / `git diff --name-only` | `data/`、既有报告、已批准物理 ADR、`tools/` 零改动；仅四个允许的 `hamel/solver/` 文件、新测试、新答卷/ADR/本报告目录 |

> 专项测试、默认测试、引用检查与 `git diff --check` 均已实际运行；唯一默认测试失败为既有 `pdfplumber` 环境缺件，已如实单列，不记为通过。

---

## 7. 唯一下一步建议

阶段 A/B 修复与 8+8 逐位回归保留；阶段 C 三次尝试（嵌套初值 `DAMPING_FAILED`、O₂ 下界 F₁ 探针通过但正式复验 `NOT_CONVERGED`、2026-12-22 标准冷启动初值构造通过后外层第 1 轮第 1 次内层迭代 `NOT_CONVERGED`）均未获得 S16 收敛解，且标准冷启动失败于 `φ=0.3` 切换前的数值奇异雅可比（秩 946/1032、最小奇异值 7.79e-24、失败态 k7 自由灰占 merit² 仅 2.57e-8、最大能量残差在 freeboard 格 13 的 0.1007）。按硬止损与章程 §2.1/§2.2，T48 内不再重试、补丁或改求解器，不产出任何 S16 物理对照、验收或机制结论；T48 以阶段 B 修复回归与阶段 C 失败诊断结项。若继续 S16，须另立卡并先定位默认冷启动外层第 1 轮（`φ_init=0.3`）奇异雅可比的具体秩亏列来源。

---

## 8. T48 结项与移交边界

- **已完成收口、提交终审合并（PR #221）**：按目标所有者与审查方（Codex）一致决定，T48 正式收口，不再在 T48 内修改求解器或重跑 S16；标准冷启动暴露的 `_initial_tar` 漏格问题转入下一张独立任务卡 **T49**。
- **已交付并保留**：
  1. 阶段 A 进料/边界只读审计与 `refs/hamel/answers/T48-feed-cell-alignment.md`（已批准；阶段 B 先于批准的 CHARTER §4.4 程序偏差已登记追认）；
  2. 阶段 B 进料格对齐修复：`hamel/solver/{frozen,precalc,initial,residual,driver}.py` 5 文件净增 **+53** 行（`hamel/` 11,093 → 11,146，≤60 停止线、≤11,400 总量），以及 8+8 基准 A/C 逐位回归门禁（残差 `ledger=False/True` 与 77 旧冻结字段、`bottom_residual_kg_s`、五项 `REPORTED_KEYS` 全部逐位一致，全部通过）；
  3. 阶段 C 三次独立可复现的 S16 失败诊断记录：① 嵌套初值 `DAMPING_FAILED`（`.scratch/t48/s16/`、`analysis.json`）；② O₂ 初值下界复验 F₁ 单步探针通过后正式求解 `NOT_CONVERGED`（雅可比奇异，`.scratch/t48/s16_o2floor/`、`analysis_o2floor.json`）；③ 默认标准冷启动一次 S16 `NOT_CONVERGED`（`row 1010` 零行，`.scratch/t48/s16_coldstart/`、`analysis_coldstart.json`）。三次均未收敛，不给出任何 S16 物理对照、验收或机制结论。
  4. ADR 0064（含 §4.4 O₂ 下界与 F₁ 探针、§4.5 嵌套热启动终止与标准冷启动复核）、`tests/test_t48_feed_cell_alignment_gate.py`（19 passed）、`ledger.json`、`report.md`；全卡代码净增 **940 / 960** 行（`hamel/` 53 + 测试 297 + `run_s16.py` 429 + `analyze.py` 161）。
- **移交 T49**：
  1. 气相初值（含 `_initial_tar` 对细网格进料格与最底床格分离后的赋初值范围）与实际热解释放分布自洽性修复，使最底床格 `bed 15` 的 `C10H8` 初值与 `pyro_bed_mol_s[15, C10H8]` 源项量级自洽，消除 `row 1010` 全零行；
  2. 冻结快照首轮内层回放（验证修复后的首轮内层可解）；
  3. 8+8 回归门槛与 S16 冷启动验证；若涉及 ADR 0045/初始态构造的裁定，由 T49 修订相应 ADR。
- **不做的事**：不在 T48 内改 `hamel/` 代码、不改求解器/残差/容差、不重跑 S16；不把失败诊断填入物理对照表；不修改首轮与 O₂ 下界复验的历史证据目录。
