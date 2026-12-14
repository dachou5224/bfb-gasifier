# T41：自由空间分段焓账、C−A 床区增量与 Bild 7.8 缺陷核验

> 2026-12-14 本地草稿。任务状态只记在 [STATUS](../STATUS.md) 的任务表中（CHARTER v0.10 §8），本卡不设状态栏。

| 字段 | 内容 |
|---|---|
| 工况 | VTT 加压褐煤工况 1（`CASE_VTT_PRESSURIZED_1`），按 Hamel Bild 7.10 的七项指标验收 |
| 执行者 | 由目标所有者指定执行会话 |
| 审查方 | 由目标所有者指定独立审查方（总司令／codex，按 CHARTER §8 审查分级） |
| 前置任务 | T31、T40 热启动（PR #200）收敛快照；[T33 报告](../../reports/t33-bed-to-secondary-audit/report.md)、[T37 报告](../../reports/t37-r2-factor-freeboard-transport-audit/report.md)、[T40 报告](../../reports/t40-s14-hover-cold-start/report.md)及对应 `ledger.json`。以最新 `origin/main` 为基线 |
| 分支 | `task/T41-freeboard-enthalpy-and-profile-audit` |
| 时间上限 | 0.5–1 个工作日 |
| 预算与产物 | 纯只读离线审计，**`hamel/`、`tools/`、`data/`、`docs/adr/` 零改动**。答卷：`refs/hamel/answers/T41-freeboard-enthalpy-and-profile-audit.md`（覆盖率登记卷）；脚本与报告：`reports/t41-freeboard-enthalpy-and-profile-audit/{replay.py,ledger.json,report.md}`（`replay.py` 硬上限 **300 行**，声明「保留（可复现）」，单次运行硬超时 `300 s`） |

## 目标

在不重做 T33 既有基准长表、不启动求解器的前提下，补齐 **A（T31）与 C（T40 S14 热启动）在 `free 6 → free 0` 的逐格分段焓账**、**`bed 7 → free 6` 的 `C − A` 增量核对**，以及 **`Bild 7.8` 取线缺陷登记与物理边界定性对齐**，服务于 VTT 加压工况 1 的 `T̄_FRB`、`H₂O`、`X_C`、`CO₂`、`H₂` 偏差定位，并为下一张耦合或热边界裁定卡提供单一、可核验的分流依据。

## 已有事实与口径约束（执行前务必遵守）

- **不重做 T33 基准全床水账**：[T33 报告](../../reports/t33-bed-to-secondary-audit/report.md) 已将 A（T31）自 `bed 7` 至 `free 6` 的逐格水、碳、氧与能量残差闭合至 `4.07×10⁻²⁰`；关键锚点包括：`bed 7` 进水 `0.104851 →` 出水 `0.285898 mol/s`（冻结 `pyro_*_mol_s` 含水 `+0.114360`、`R6 +0.205543`、`R2 −0.102194`、`R8 −0.030932`、`R11 −0.005707`）；`bed 7 → bed 0` 净耗水 `0.153430 mol/s`（反应消耗 `0.188708`，其中 `R2 −0.144163`、`R11 −0.028652`、`R8 −0.015702`、`R9 −0.000191`，减冻结释水 `0.035278`；全床 `R2` 合计 `−0.246357 mol/s`）；锥段 `free 7` 净耗水 `0.024608 mol/s`（`R11 −0.020448`、`R2 −0.008782`、`R8 +0.004604`）；二次风格 `free 6` 净补水 `0.040373 mol/s`，壁面散热 `2472.873 W`，气相净焓差 `−16.99 kW`，固相净焓差 `+14.52 kW`（解释焓 `R5 −23.57 kW`、`R6 −17.75 kW`，冷风升温 `10.35 kW`）。[T37 报告](../../reports/t37-r2-factor-freeboard-transport-audit/report.md) 已补 `free 5 → free 0` 固相输运与水账，但未补逐格能量边界。
- **水流量与湿基分数的表述边界**：快照气相水流量 A 为 `bed 7 = 0.2859 → bed 0 = 0.1325 → free 7 = 0.1079 → free 6 = 0.1482 → free 0 = 0.1081 mol/s`，C 为 `0.2889 → 0.1316 → 0.1111 → 0.1550 → 0.1365 mol/s`。`bed 0` 与 `Bild 7.8`（`ξ = 0.32` 约 `0.1711`）之间的 `~0.075 mol/mol` 须写为**二次风前湿基水分差**，不得直接归因于单一反应；须区分干燥与热解释水、氧化产水、气化耗水、WGS 及气相总摩尔流变化。床温差按区段表述：A 中上床相对 `Bild 7.8` 约低 `90–100 K`，床底约低 `40 K`。
- **坐标不可硬映射**：依 T33 已审原文答卷 §§10–12，Hamel §7.1.1（`Bild 7.1`）的 `ξ` 是**床层、自由空间、连接管与旋风**按主流动方向串接后的总高归一化坐标；`ξ_R-V`、`ξ_V-Z` 与 `3.5 m` 的分段高度原文未给出。本模型仅含床 8 格（高 `1.2 m`）与自由空间 8 格（高 `2.3 m`，每格 `0.2875 m`），按总高 `3.5 m` 折算的界面位置为：**床顶界面 `0.3429`**、**二次风入口界面（`free 7 / free 6`）`0.4250`**、**`free 6` 格中心 `0.4661`**。不得把 `ξ` 与模型 `z / 3.5 m` 强行拟合为同一把尺子，也不得将 `Bild 7.8` 温度曲线积分到模型壁面面积来反推 Hamel 的 `k_W` 或分段散热量。
- **`H₂O = 0.122` 验收口径**：[Bild 7.10 数字化数据](../../data/digitized/fig_7_10.json) 中工况 1 `H₂O = 0.122` 继续作为唯一验收目标；依 [CHARTER §2.2](../CHARTER.md#2-验收判据)，**验收容差为 `±0.015 mol/mol`（或 `10%` 相对，取较宽者）**，`±0.013` 是读图误差 `est_error`，二者不得混写。在 T31 进料与固定微量组分下的严格 CHO 闭合值（约 `0.1085–0.1091`）仅可称为**指定边界条件下的守恒投影**，不得称作 Hamel 的真实水位。
- **散热归因边界**：现行均一 `k_W` 与 `21 700 W` 全归反应器侧壁属于 [ADR 0029](../adr/0029-vtt-wall-heat-loss.md) 的解释性选择（来源为 Kurkela & Ståhlberg 1992 表 6 整套装置能量差额）。对峰后温降（`Bild 7.8` 约 `83 K` vs. 模型 A `249.71 K`、C `211.46 K`）仅作量级对照，**不得**据此断言“Hamel 不可能在自由空间散掉约 `16 kW`”，审慎表述为“现行均一散热分配值得核查”。
- **为什么 `data/digitized/fig_7_8.json` 在本卡保持只读**：`tools/digitize_fig_7_8.py --check` 将该 JSON 与生成脚本绑定。本卡在 `ledger.json` 与 `report.md` 中完整登记遮挡与低可信区段，不手改 JSON，避免破坏生成脚本校验。

## 范围内

### A. 自由空间分段焓账（A 与 C 并列，`free 6 → free 0`）

1. 复用 T33 的残差边界导出方式（`evaluate_residual(x, frozen, ledger=True)`），对 A（`.scratch/t31`）与 C（`.scratch/t40-hotstart`）逐格列出 **`free 6`、`free 5`、`free 4`、`free 3`、`free 2`、`free 1`、`free 0`** 的完整式 (2.7) 能量边界（单位 `W`）：外部入焓（含 `free 6` 二次风）、下方上行入焓、上方下行入焓、本格上行出焓、本格下行出焓、顶部排出／出口焓、C 闭合改送焓（按源格或出口端标明，与 [T40 报告](../../reports/t40-s14-hover-cold-start/report.md) 登记值核对）、壁面散热 `Q_W,i`（逐格对照 [ADR 0029](../adr/0029-vtt-wall-heat-loss.md) 与冻结 `k_W`：A `10.762501513976199`、C `10.394246645183022 W/(m²·K)`），以及重建残差。
2. 逐格把物流净焓差拆成**气相净焓差**与**固相净焓差**（上下行两股流同时单列，避免与净差混写，尤其标明 `free 6 ↔ free 5` 及以上各道界面的双向固体质量流与焓流），给出 `free 5 → free 0` 六格区段汇总（含 `A`、`C` 及 `C − A`），量化壁面散热、气相净焓差、固相净焓差与 C 改送焓各自的绝对值（`W`）和相对占比。
3. **另表**列出 `free 6 → free 0` 逐格与 `free 5 → free 0` 合计的 **298.15 K 解释性反应焓**（`R2` 拆自由态／悬停态、`R3`、`R4`、`R5`、`R6`、`R8`、`R11`），明确注明该表仅作机制解释、**不重复加进式 (2.7) 闭合**（依 T33 答卷 §5–6 与 ADR 0018）。
4. 附一项**冻结态壁面散热参照复算**：把 C 的终态 16 格温度场代入 A 的冻结系数 `k_W = 10.762501513976199 W/(m²·K)`（`wall_kw_bed_ratio = 1.0`），报告 `Q_W,bed`、`Q_W,free`、`Q_W,total` 及其相对 `21 700 W` 的差额 `ΔQ_W`（`W` 与 `%`）。**仅报功率，严禁将其除以固定 `C_p` 或线性化分母写成耦合降温 `K` 数预测。**

### B. 床区至二次风格 `C − A` 增量核对（`bed 7 → free 6`）

1. 用同一套只读提取逻辑处理 A 与 C 的 `bed 7..0`、`free 7` 与 `free 6`。A 侧仅做锚点核对（核实与 T33 报告上述数值一致），不重复展开 T33 的全部基准叙述与氮示踪情景矩阵。
2. 输出紧凑的 **`C − A` 增量表**：
   - 水收支（`mol/s`，带符号，正为气相增加）：`bed 7`、`bed 6→0` 合计、`free 7`、`free 6`，逐项列总进水、总出水、净源项、冻结 `pyro_*_mol_s` 含水、`R2`、`R6`、`R8`、`R11`、`R9`，并并列各界面**气相总摩尔流 `F_tot`（`mol/s`）与湿基 `y_H2O`**。明注快照中冻结 `pyro_*_mol_s` 合并了干燥水与热解水，本卡不拆。
   - 能量收支（`W`）：同四段并列 `C − A` 的壁面散热 `Q_W`、气相净焓差、固相净焓差与代表格温差 `ΔT`（`bed 7`、`bed 2`、`bed 0`、`free 7`、`free 6`）。

### C. `Bild 7.8` 取线缺陷核验与物理边界定性对齐

1. 对照 `refs/hamel/pages/077.png`（及需要时 PDF p. 77 渲染图像；**仅用于既有数字化点的墨迹与遮挡核验，不新读任何方程参数**），逐段核查 [Bild 7.8 数字化数据](../../data/digitized/fig_7_8.json)，并在 `ledger.json` 的 `bild_7_8_quality` 与 `report.md` 中明确登记：
   - **温度曲线遮挡段**：核实 `ξ = 0.44–0.56` 的 `1221.8 K` 平台是否误抓文本框 „Genaue Position der Temperaturmessstellen ist nicht angegeben“ 右边框，记录曲线实际穿入／穿出文本框的 `ξ` 范围及对应非遮挡端读数，将遮挡段标为 `masked / exclude`。
   - **气体曲线贴网与交叠段**：核实 `H₂` 在 `ξ = 0.40–0.52` 与 `0.76–0.88` 贴住 `0.10` 竖网格线的点，以及 `ξ = 0.30–0.32` 和 `ξ = 0.88–0.90` 附近交叠／跳变点，标为 `low_confidence`（或列出按线型核对的 `ξ = 0.85–0.97` 自左向右五组分顺序：`CH₄`、`CO₂`、`H₂`、`H₂O`、`CO`）。
   - **顶部温度平直尾段**：记录 `ξ ≈ 0.86–1.00` 竖直段起止位置与读数；如实记明因 `ξ_R-V`、`ξ_V-Z` 缺失，**无法判定**该段属于上部自由空间还是连接管／旋风段。
2. 简要并列 `Bild 7.8` 顶部非遮挡 `H₂O` 读数与 [Bild 7.10 数字化数据](../../data/digitized/fig_7_10.json) 工况 1 `H₂O = 0.122`（`est_error = ±0.013`，验收容差 `±0.015`），明确维持 `0.122` 验收目标不变。
3. 以**物理区段／特征地标**（床底、中上床与二次风前段、二次风注入引起的 `H₂/CO` 下降与温峰、峰后自由空间冷却段、顶部尾段）将 `Bild 7.8` 非遮挡读数与 A、C 做**定性并列对照**；表中同时保留两套原生坐标（Hamel `ξ` 与模型格号／`z / 3.5 m` 格中点，附注床顶界面 `0.3429` 与二次风入口界面 `0.4250`）。

## 范围外（明确禁止）

- 修改 `hamel/`、`tools/`、`data/`（含 `fig_7_8.json` 与 `fig_7_10.json`）、`docs/adr/` 下的任何文件。
- 启动 Newton 迭代、预计算外层循环、参数扫描、热启动续跑或任何耦合求解。
- 在本卡中新增或提交 `fixed_wall_kw` 的 ADR 或代码实现，或把固定 `k_W` 设为所有机理对照的通用强制规则。
- 将冻结态壁面散热差额 `ΔQ_W` 折算成耦合降温预测（如“< 10 K”或“11.6 K”），或断言“Hamel 不可能在自由空间散掉约 `16 kW`”。
- 建立数值 `ξ ↔ z` 映射、用温峰／出口反推 `ξ_R-V / ξ_V-Z`、或将 `Bild 7.8` 曲线积分到模型壁面面积。
- 重做 T33 的完整氮示踪情景网格、重开 T30／T40 的七项验收结论，或处理 `C11`（`ADR 0044 × ADR 0055` 粗灰 `k7` 口径）。
- 在 `tools/digitize_fig_7_8.py` 中改写数字化程序（如需把缺陷掩码写回 JSON，另开小型数据 PR 同步脚本与数据）。

## 原文答卷

本卡涉及的全部方程与坐标定义均已被已审答卷覆盖，**无需新增方程转录或重审已定条文**；`refs/hamel/answers/T41-freeboard-enthalpy-and-profile-audit.md` 为**覆盖率登记卷**（逐条登记「条目 → 已审来源 → 是否够用」及本卡不取值的开放项），须按 CHARTER §4.4 经总司令明文批准后再编写 `replay.py`：

| 本卡条目 | 原文页码 | 已审来源 |
|---|---|---|
| 表 2.1 壁面传热系数输入项 | PDF 16 右／S. 13 | [T36 答卷 §1](../../refs/hamel/answers/T36-wall-heat-loss-scope.md) |
| 式 (2.7) 格子能量流与壁面热流符号（[ADR 0029](../adr/0029-vtt-wall-heat-loss.md)） | PDF 19 右／S. 19 | [T33 答卷 §5](../../refs/hamel/answers/T33-bed-to-secondary-audit.md)；[T36 答卷 §2](../../refs/hamel/answers/T36-wall-heat-loss-scope.md) |
| 式 (2.8) 物流焓与 298.15 K 解释性反应焓的区分 | PDF 19 右／S. 19 | [T33 答卷 §6](../../refs/hamel/answers/T33-bed-to-secondary-audit.md) |
| `Bild 7.1`（§7.1.1 归一化展开坐标 `ξ`） | PDF 72 左／S. 124 | [T33 答卷 §10](../../refs/hamel/answers/T33-bed-to-secondary-audit.md) |
| `Bild 7.7` 与 §7.1.3 几何／工况 | PDF 76 左–右／S. 132–133 | [T33 答卷 §11](../../refs/hamel/answers/T33-bed-to-secondary-audit.md)；[T36 答卷 §3](../../refs/hamel/answers/T36-wall-heat-loss-scope.md) |
| S. 134–135 正文与 `Bild 7.8` 坐标／缺项 | PDF 77 左–右／S. 134–135 | [T33 答卷 §12](../../refs/hamel/answers/T33-bed-to-secondary-audit.md) |
| Kurkela & Ståhlberg (1992) 表 6（`21.7 kW` 差额来源） | Kurkela p. 18 | [T36 答卷 §5](../../refs/hamel/answers/T36-wall-heat-loss-scope.md) |

`C 项` 对 `refs/hamel/pages/077.png` 的查看仅限核对 `fig_7_8.json` 既有像素点的遮挡与跟线缺陷，须在报告中注明核验图像路径与渲染倍率；若执行中发现上表未覆盖的方程或坐标问题，**立即停下回报**，不得自行凭文本层或推断补页。

## 交付物

- `refs/hamel/answers/T41-freeboard-enthalpy-and-profile-audit.md`（覆盖率登记卷；须先审后写脚本）
- `reports/t41-freeboard-enthalpy-and-profile-audit/replay.py`（≤ **300 行**，只读可复现脚本，声明「保留（可复现）」）
- `reports/t41-freeboard-enthalpy-and-profile-audit/ledger.json`（全精度账本，含输入哈希、A/C `free 6 → free 0` 能量边界与解释焓、冻结 `k_W` 参照热损、`bed 7 → free 6` `C − A` 增量、`bild_7_8_quality`）
- `reports/t41-freeboard-enthalpy-and-profile-audit/report.md`（精简报告：输入哈希、门槛、A 项、B 项、C 项、限制登记、**唯一首选后续动作**）
- 正式交付 PR 同步原地更新 [STATUS](../STATUS.md) 中受影响的条目（CHARTER §8）

## 验收证据与门槛

1. **快照 SHA-256 硬核验**：`replay.py` 启动时核对下列文件并与 `reports/t33-bed-to-secondary-audit/ledger.json`（`identity.files`）及 `reports/t40-s14-hover-cold-start/ledger.json`（`identity.snapshots.A` 与 `identity.snapshots.HOT`）交叉核实；任一缺失或失配即打印 `BLOCKED_MISSING_SNAPSHOT` 并以退出码 `2` 终止，不触发求解器。

   | 快照 | 文件 | 预期 SHA-256 |
   |---|---|---|
   | A（`.scratch/t31`） | `state.npz` | `09b587621e57f334603f5231b300ed926907e02d71c2f55769745c7b2278f26b` |
   | A（`.scratch/t31`） | `frozen.pkl` | `96ae1501a76b0b218a1526add4b14e55b029fb2e7936e35cc7249c94d51699c6` |
   | A（`.scratch/t31`） | `run.json` | `00f3546a486253aceb2bd2c6673f8316f39231c17f334b36cc650094c17e5656` |
   | C（`.scratch/t40-hotstart`） | `state.npz` | `058b6efa564999cd65cedc8addfc37de01a98e5a4e9ca36575ed3f128b8e733b` |
   | C（`.scratch/t40-hotstart`） | `frozen.pkl` | `ac7baac46a98b39e9ad4ea5f3c1822f825c2d3d4845257877f2d8ce54180dee3` |
   | C（`.scratch/t40-hotstart`） | `run.json` | `c3366afee028e5cc0261c0017fcd9efbd204f4668fdf7bf139cda08dad51be0b` |

   （`.scratch/t40-hotstart/release.pkl` 的 SHA-256 为 `731bf4bd0c8fd0a53afe1ba92ba33a3c326cc2a8088fac04b3fd8fc3cd57e792`，本卡不运行预计算，仅可选登记。）
   **启动方式**：一律用 `tools/py`（而不是直接 `.venv/bin/python`）。本机 numpy 1.23.5 自带的 OpenBLAS 0.3.20 在 macOS 26 / Apple M5 上会突发 SIGSEGV（`gemm_thread_n`，退出码 139），`tools/py` 只在启动预检阶段重试、不改任何数值设置。**不得**改 `OPENBLAS_NUM_THREADS` 规避——实测线程数会改变结果哈希，破坏与 T31／T40 快照的逐位相等。若 `tools/py` 连续预检失败，按停止条件停下回报。
2. **只读与运行约束**：`replay.py` 在导入 `hamel` 前把仓库根插入 `sys.path`（任意 `cwd` 可跑，不依赖 editable 安装）；仅调用 `evaluate_residual(..., ledger=True)` **共 2 次**（A、C 各 1 次），设进程内硬超时 `300 s`；行数 `≤ 300`。
3. **数值闭合门（重建差与求解残差分列）**：
   - 逐格能量与水收支的重建差（脚本由各格自身导出项重建减同次 `evaluate_residual` 槽位，按该行各项绝对值之和、下限 `1` 归一）**`≤ 1×10⁻¹⁰`**。
   - A、C 各自的块无穷范数（复用 `hamel/solver/driver.py:_references(physical)`，干基燃料参考流 `0.0114905 kg/s`，ADR 0012）与各自 `run.json` 一致。
   - A 侧 `bed 7 → free 6` 水／焓锚点与 T33 报告一致；A、C 总壁面散热各自与 `21 700 W` 闭合在现有 `run.json` 口径内；C 侧改送焓与 `reports/t40-s14-hover-cold-start/ledger.json` 登记值一致（相对差 `≤ 1×10⁻⁶`）。
4. **交付命令**（并在 PR 说明中贴出退出码与 `replay.py` 实际行数）：

   ```bash
   tools/py reports/t41-freeboard-enthalpy-and-profile-audit/replay.py
   tools/py -m pytest -q
   .venv/bin/python tools/check_citations.py
   .venv/bin/python tools/drift_check.py
   ```

   （若 `drift_check.py` 仅触发会话前已存在的未跟踪文件或项目级「两周无工况指标变化」，须在报告限制节逐项核实并说明，不得隐匿。）

## 末尾唯一建议与分流判据

报告末尾须给出**唯一一个**首选后续动作（附证据、目标物理量、成本与停止条件），按 A/B/C 实测结果在以下三条路径中择一，不预设结论：

1. **床区机制／输入核查**：若 B 项确认 S14 后床区水账与焓账几乎未变（全床 `R2` 仍主导二次风前 `0.132 mol/s` 水位），且 A 项显示 `free 5 → free 0` 温降主要由既有壁面散热与气相热容线性承载、不存在异常固相／残差项，优先转入针对二次风前湿基水分差与床温偏低的单一立项核查（如另核床区 `R2` 温度对象／表面积开放项或 `bed 7` 一次风单格耗尽氧的成因，不重复 T33）。
2. **壁面热边界单因素诊断**：若 A 项表明壁面散热在 `free 5 → free 0` 温降及 A/C `T̄_FRB` 差异中占绝对主导且需在固定传热系数下评估后续敏感性，建议**单独立 ADR** 引入受控诊断参数 `fixed_wall_kw`（仅作单因素热边界诊断，暂不设为全部机理对照的通用规则），并写明三项最低约束：从同一收敛基准快照锚定系数、终态能量守恒按实算壁面热流门控、保留 `21 700 W` 为只读参考差额。是否同步重评 `21 700 W` 的侧壁份额或另设分区比值，须在该 ADR 范围外单独说明依据。
3. **证据缺口收口**：若 A/B/C 结果无法区分上述两路，或需先把 `fig_7_8.json` 缺陷掩码同步落盘供后续复用，则唯一建议为最小范围的补证据／数据修正卡。

## 停止条件

- 快照缺失或 SHA-256 失配：输出 `BLOCKED_MISSING_SNAPSHOT` 并停止，不启动求解器。
- 发现覆盖率登记卷未覆盖的原文方程／坐标需求，或必须改动 `hamel/`、`data/`、`tools/`、`docs/adr/` 才能完成任务：立即停止并在 PR／`docs/STATUS.md` 中说明卡点与所需决策。
- `replay.py` 接近 `300` 行上限或任务到达时间上限：交付已完成且通过门槛的部分与缺口清单，不扩范围、不删校验门。
