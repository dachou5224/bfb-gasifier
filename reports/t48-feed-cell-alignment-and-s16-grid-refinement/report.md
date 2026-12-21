# T48 报告：进料边界离散自洽性修复与 S16 守恒嵌套热启动对照

| 项 | 内容 |
|---|---|
| 任务卡 | [`docs/tasks/T48-feed-cell-alignment-and-s16-grid-refinement.md`](../../docs/tasks/T48-feed-cell-alignment-and-s16-grid-refinement.md)（PR #220） |
| 执行分支 / 起点 | `task/T48-feed-cell-alignment-and-s16-grid-refinement`；起点 `origin/main` `71a7f19d714e4e2239f89c12aa62f19c0ed0d3f8`（PR #220 已合并） |
| 物理基线 | PR #219 合并提交 `bbcd1071d8d574b7a3e12c7fdc385f6e96c24638`；开工前 `git diff bbcd107 origin/main -- hamel/` 为空 |
| 日期 | 2026-12-21 |
| 执行阶段 | **阶段 A（只读审计）已执行；阶段 B（修复 + 8+8 逐位回归）已执行；阶段 C 未执行**（2026-12-21 答案卷已明文批准并登记阶段 B 先于批准执行的程序偏差；ADR 0064 第 2 版仍待审查/批准，阶段 C 暂缓） |
| 交付文件 | [`refs/hamel/answers/T48-feed-cell-alignment.md`](../../refs/hamel/answers/T48-feed-cell-alignment.md)、[`docs/adr/0064-s16-nested-initialization.md`](../../docs/adr/0064-s16-nested-initialization.md)、`hamel/solver/{frozen,precalc,initial,residual}.py`、`tests/test_t48_feed_cell_alignment_gate.py`、本目录 `ledger.json`、`report.md` |

## 0. 结论摘要

1. **输入身份**：阶段 A 要求的 9 份输入 SHA-256 全部 `OK`（A/C 的 7 个文件取 T41 账本的 `identity.case_sha256` 与 `snapshots.{A,C}.verification.expected`；另加 A `.scratch/t35/1x/release.pkl`、C `.scratch/t40-hotstart/release.pkl`）。未在反序列化前失配。
2. **阶段 A 缺陷定位**：生产路径中影响 S16 对照的固定底格假设只有三处：`precalc.bed_downflow()` 把新鲜燃料质量固定加到 `[-1]`；`residual._Context._bed_enthalpy()` 把燃料进料焓固定加到床底格；`initial.recompute_flows()` 调用 `bed_downflow()` 时没有传进料格。其余床底 `[-1]`（排灰、一次风、底格焦炭、自由空间底格/顶格）按 ADR 0009/0014 与模型结构保留。另有既有报告/诊断脚本的固定 8 格切片，已登记，不在阶段 C 复用时直接套用。
3. **阶段 B 修复**：复用 `_bounds()` 与 `feed_cell_index()` 派生燃料床区下标（全炉下标减 `n_free`，先判确属床区）；新预计算显式写入 `FrozenQuantities.fuel_feed_balance_index`（基准 8+8 → `7`，S16 几何 → `14`）；同一字段驱动两处 `bed_downflow()` 调用与 `_bed_enthalpy()` 的燃料焓项，一次风与排灰保持最底床格。字段缺失/None 的 8+8 历史快照保留原底格行为；细化网格缺字段、越界、bool/非整数或全炉/床区下标混用拒绝。
4. **8+8 逐位回归通过**：改前（T47 合并版同机）冻结 A/C 参考；改后同输入重放。A/C 的原快照与补入显式格号 `7` 的等价副本分别以 `ledger=False/True` 重放，完整 `AssemblyResidual` 均与对应参考逐位一致；A/C 分别一次生产预计算（硬超时 600 s，实测 47.355 s／47.190 s），`FrozenQuantities` 全部 77 个旧字段按字段名/类型/形状/原始字节逐位一致，`bottom_residual_kg_s` 与五项 `REPORTED_KEYS` 逐位一致；唯一结构增量为 `fuel_feed_balance_index=7`（`int`）。旧整对象摘要未直接比较。
5. **代码预算**：`hamel/` 11,093 → **11,129** 行，净增 **36** 行（新增 42、删除 6），超过 30 行目标 6 行，低于 60 行停止线与总量 11,400 上限。超目标原因：新增字段的历史快照兼容分支、显式整数/范围校验与几何派生 helper；未做无关注释/格式扩张。全卡代码合计净增 274 行（`hamel/` 36 + 专项测试 238），800 行上限剩余 **526 行**；`hamel/` 停止线剩余 **24 行**，阶段 C 须统筹控行。
6. **阶段 C 未执行（暂缓）**：2026-12-21 目标所有者正式批准 `refs/hamel/answers/T48-feed-cell-alignment.md`，并登记**程序偏差**：阶段 B 在答卷明文批准前执行，违反 CHARTER §4.4 的先批后写顺序；现追认并保留阶段 A/B 成果、不重做。`docs/adr/0064-s16-nested-initialization.md` 按四点审查意见修订为第 2 版（`status: proposed`，未获批），阶段 C 按指示暂缓启动。ADR 未获批前未实现跨网格映射，未创建 `run_s16.py` / `analyze.py` 的映射或求解逻辑，未启动几何探查或 S16；阶段 C 计时 0 s、几何探查 0 次、生产预计算 0 次、正式全炉求解 0 次。S16 无任何物理对照/验收结论；首个阻断条件是 **ADR 0064 审批硬门未满足**，不是数值失败。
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

## 3. 阶段 C：未执行（ADR 审批硬门，暂缓启动）

- **程序偏差登记（2026-12-21）**：阶段 A 答卷提交后，阶段 B 的修复与 8+8 逐位回归在答卷明文批准前执行，属于 CHARTER §4.4 的先后顺序偏差。目标所有者已正式批准 `refs/hamel/answers/T48-feed-cell-alignment.md`，**保留阶段 A/B 修复与回归成果，不重做**；偏差与追认记录已写入答卷 §8、`docs/STATUS.md` 与 `ledger.json`。
- **必要前提 1（已满足）**：`refs/hamel/answers/T48-feed-cell-alignment.md` 已获 2026-12-21 明文批准。
- **必要前提 2（未满足，阶段 C 暂缓）**：`docs/adr/0064-s16-nested-initialization.md` 第 2 版仍为 `status: proposed`，**未获批**；目标所有者指示阶段 C 暂缓启动，ADR 按四点修订后重新提交审查：
  1. 修正 §1/§5 启动门维数与字段：气相物种数 **13**、气相数组形状 **`(16,2,13)` / `(16,13)`**、固相 **`(16,7)` ×5（含床焦炭）**、二次风全炉下标 **13**、`cell_division` 取自 `result.reported`；
  2. 重排 §2–§4：先延拓父态温度与逐相气相摩尔流、由父态各粒级床焦炭总量定粒径输入，再用 `initial=False` 探查细网格取得容量/轨迹/活动掩码，随后守恒分配固相库存并做正式起点预计算与复核；
  3. §4.2（原 §3.4）在所有分支前统一处理 `T = 0` 防除零，并记录因子格无合法槽导致的跨子格质量转移 `slot_absent_transfer_mass`；
  4. §7 明确 `nested_start` 与 `restart` 互斥，且固定 `phi_init = phi = 1.0`、`switching = False`、`gate_from = 2`、`switch_at = None`；同时登记剩余代码预算：全卡仅余 **526 行**（已用 274/800），`hamel/` 仅余 **24 行**到 60 行停止线（净增 36），阶段 C 需统筹控行。
  ADR 仍固定：几何配对与格号、`initial=False` 几何探查前段、温度/气相/粒径输入与固相守恒分配、`T=0` 统一分支与掩码不兼容/跨子格转移记录、守恒误差分母与容限、打包往返门、细网格生产重算与首轮反馈来源/刷新时点、启动门 9 项、SolverConfig 实际上限、生产预计算次数上限（探查≤1、起点≤1、总生产 precalculate≤40）、180 min 单一累计硬墙钟、失败即停止与禁止重试/冷启动/延拓、终态核验与结果地位、独立 `nested_start` 起点接口（不标为已收敛 restart）。
- **未做事项**：未实现跨网格映射；未创建 `reports/t48-feed-cell-alignment-and-s16-grid-refinement/run_s16.py` 与 `analyze.py` 的映射/求解/分析逻辑；未启动 S16 几何探查；未运行任何细网格数值构造；未生成或读取 S16 出口。
- **阶段 C 计数**：首次细网格数值构造次数 **0**；几何探查 **0**；生产预计算 **0**；正式全炉求解 **0**；累计墙钟 **0 s**；S16 数据 **无**；物理对照表/验收/机制判断 **未产出**。
- **首个阻断条件**：ADR 0064 未批准、阶段 C 暂缓启动（非数值失败）。获准后，按修订 ADR 0064 在剩余代码预算（全卡 526 行、`hamel/` 24 行）内实现 `run_s16.py`/`analyze.py`，并在 180 min 单一预算内至多执行 1 次 S16；在此之前不越界。

---

## 4. 阶段门与证据状态

| 阶段 | 状态 | 证据 |
|---|---|---|
| 阶段 A 只读审计 | 已执行 | 本文 §1；9/9 输入哈希；几何/调用表 |
| 阶段 B 修复 + 8+8 回归 | 已执行并通过 | 本文 §2；`ledger.json`；专项测试 14 passed |
| 答案卷 | **2026-12-21 已明文批准**（追认阶段 B 先于批准的偏差，保留 A/B 成果） | `refs/hamel/answers/T48-feed-cell-alignment.md` §8；`docs/STATUS.md` |
| ADR 0064 | 第 2 版已按四点意见修订（`status: proposed`），待审查/批准；阶段 C 暂缓 | `docs/adr/0064-s16-nested-initialization.md` §8 |
| 阶段 C S16 映射/探查/求解 | **未执行（暂缓）** | 本节；`ledger.json` `stage_C` |
| 物理判读/验收对照 | **未执行（无数据）** | 任务卡禁止在审批前启动 |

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
| 专项测试 | `.venv/bin/python -m pytest -q tests/test_t48_feed_cell_alignment_gate.py` | **14 passed**，0 skipped |
| 默认测试集 | `.venv/bin/python -m pytest -q` | **662 passed, 1 failed, 5 deselected**（38.36 s）；唯一失败 `tests/test_hamel_source_index.py::SourceIndexTests::test_cli_skip_render_does_not_rewrite_png`，原因本机 `.venv` 无 `pdfplumber`（`ModuleNotFoundError: No module named 'pdfplumber'`），属环境缺件、与本卡无关；未安装依赖或改测试 |
| 引用检查 | `.venv/bin/python tools/check_citations.py` | 退出码 **0**（无输出） |
| 空白检查 | `git diff --check` | 退出码 0 |
| `hamel/` 预算 | `bench.source_digest()` 行数/`git diff --numstat` | 11,093 → 11,129，净增 **36**（目标 ≤30，停止线 60，总量 ≤11,400；超目标原因已说明） |
| 其他禁区 | `git status` / `git diff --name-only` | `data/`、既有报告、已批准物理 ADR、`tools/` 零改动；仅四个允许的 `hamel/solver/` 文件、新测试、新答卷/ADR/本报告目录 |

> 专项测试、默认测试、引用检查与 `git diff --check` 均已实际运行；唯一默认测试失败为既有 `pdfplumber` 环境缺件，已如实单列，不记为通过。

---

## 7. 唯一下一步建议

答案卷已于 2026-12-21 明文批准（阶段 B 先于批准执行的程序偏差已登记追认，A/B 成果保留不重做）。当前唯一阻断转为 **ADR 0064 审批硬门**：阶段 C 按指示暂缓，待 `docs/adr/0064-s16-nested-initialization.md` 第 2 版独立审查并获批后，才在剩余预算（全卡代码 526 行、`hamel/` 24 行）内实现 `run_s16.py` 与 `analyze.py`，按 180 min 单一预算至多运行 1 次 S16；获得合格数值解与终态数值门前不给出任何 S16 验收或机制结论。不得据一次 S16 声称网格收敛或解唯一，也不得更换默认 8+8 网格。
