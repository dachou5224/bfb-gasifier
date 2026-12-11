# T40｜VTT 工况 1 的 S14 冷启动耦合对照

> 2026-12-11 本地审查稿。派发与执行状态按 [CHARTER §8](../CHARTER.md#8-角色与流程) 登记在 [STATUS](../STATUS.md)。

| 字段 | 内容 |
|---|---|
| 执行与审查 | 由目标所有者指定执行会话与独立审查方 |
| 工况 | VTT 加压褐煤工况 1（0.5 MPa，无旋风返料） |
| 前置 | 执行分支包含 [T39 交付](../../reports/t39-vtt1-high-leverage-audit/report.md#7-唯一的首选后续动作)，并可读取经核验的 T31 收敛快照 |
| 执行分支 | `task/T40-s14-hover-cold-start`，派发后从最新 `origin/main` 在主仓库切分支 |
| 运行预算 | 一次全炉耦合冷启动，上限 **26 个外层迭代、28 800 s 硬墙钟**，沿用 T30 的运行上限 |
| 改动预算 | 复用现有运行、记账和验收入口；`hamel/`、`tools/`、`data/`、ADR 零改动。后处理复算脚本 `replay.py` 声明「保留（可复现）」，硬上限 **300 行**（若需调整须派发前书面批准），单次运行硬超时 **300 s** |

## 目标

用一次 S14 耦合运行测量取消自由空间悬停滞留、将相应固体流改送出口后，**出口焦炭碳是否增加、全炉 `X_C` 实际下降多少、七项验收差额如何变化**。闭合 C 是 [ADR 0038](../adr/0038-hover-sensitivity-b-c-closure.md) 登记的敏感性边界。结果用于排序后续诊断，正式基准仍按闭合 A 管理。

T39 在固定 T31 状态下核得悬停 R2 耗水 `0.032666 mol/s`、悬停炭反应消耗 `0.034373 mol C/s`（占入炉碳 `5.63%`）及 C 改送焦炭 `0.075995 mol C/s`。这些量只用于判断是否值得开展耦合对照。T39 验证了固定态改送守恒及无悬停向量的残差装配；S14 曾在 T26c 的第一外层出现 `DAMPING_FAILED`（1 轮／11 次迭代），本卡需实测当前代码的冷启动路径。 [T39 §2.5](../../reports/t39-vtt1-high-leverage-audit/report.md#25-s13s14-冻结态记账a3) · [T26c S14 记录](../../reports/t26c-diagnosis/S14/record.json)

## A｜运行与停止

1. **只读锁定 A 基准。** 用 [T33 账本](../../reports/t33-bed-to-secondary-audit/ledger.json) 的 `identity.files` 核对 `.scratch/t31/{run.json,state.npz,frozen.pkl}`，确认 T31 收敛且通过当时的数值前提；并在当前执行分支上对 `.scratch/t31` 做一次只读 `evaluate_residual` 重放，核对三块归一残差与 `run.json` 的 `ratios` 一致（以弥补 `diagnostics.used` 未收录提交哈希、工况输入哈希及全部求解器开关）。同时记录执行提交、工况输入哈希和有效配置，核对 `config_for("S14")` 相对工况默认配置仅 `hover_closure` 由 `"A"` 变为 `"C"`。基准缺失、哈希不符、残差复核失配或非诊断设定存在实质差异时，启动前停止并报告；本卡不补跑 A。
2. **只调用一次 S14。** 从未使用的 `.scratch/t40/` 运行，使用 `data/cases/vtt_pressurized.json`，`adiabatic=False`。复用 `tools.campaign.execute` 的 S14 配置（`hover_closure="C"`）和计时保护，传入 `outer_round_limit=26`、`wall_timeout_s=28800` 和 `artifact_dir`。由于 `execute` 仅返回字典而不写 `run.json`（`solve_case` 的 `artifact_dir` 只写快照与失败数组），开始前先创建 `.scratch/t40/`、保存命令、将标准输出与标准错误**分文件**定向，并由脚本原子写出 `.scratch/t40/run.json`（使用仓库 `.venv/bin/python` 并在导入前将仓库根插入 `sys.path`）。运行上限为 8 小时，建议采取防休眠或脱离终端中断的方式启动；`execute` 捕获硬超时后会返回 `status="TIMEOUT"` 字典并正常落盘 `run.json`。

   ```bash
   mkdir -p .scratch/t40
   .venv/bin/python - <<'PY' > .scratch/t40/stdout.log 2> .scratch/t40/stderr.log
   import json, sys
   from pathlib import Path

   sys.path.insert(0, str(Path.cwd()))
   from tools.campaign import execute

   record = execute(
       "S14", "data/cases/vtt_pressurized.json", False,
       outer_round_limit=26, wall_timeout_s=28800, artifact_dir=".scratch/t40",
   )
   out = Path(".scratch/t40/run.json")
   tmp = out.with_suffix(".json.tmp")
   tmp.write_text(json.dumps(record, ensure_ascii=False) + "\n", encoding="utf-8")
   tmp.replace(out)
   print(record.get("status"), record.get("rounds"), record.get("iterations"), f"{record.get('elapsed_s', 0):.1f}s")
   PY
   ```

3. **保留既有冷启动和收敛合同。** 由求解器从工况输入构造 C 的初值、预计算冻结量和未知量映射，确认悬停未知量为零。T31 状态仅用于事后对比，禁止作为 `restart` 输入。唯一物理改动是闭合 C；其余沿用基准，包括 21.7 kW 总散热与均一壁面传热系数的现行更新规则、床内交换、进料、动力学和网格。允许耦合状态及内生通量随解变化。
4. **失败即停。** `DOMAIN_STOP`、`DAMPING_FAILED`、`NOT_CONVERGED`、`TIMEOUT`、异常退出或数值前提失败均终止本卡的求解。保留已有日志、`.scratch/t40/run.json`、最后有效轮次、迭代次数、失败层、原因、残差或快照；缺项标明原因。注：按现行 `hamel/solver/driver.py` 合同，`artifact_dir` 仅在外层未收敛（L327）、平衡／非负未过（L375）和全部通过（L395）时写 `state.npz`／`frozen.pkl`／`release.pkl`（`DAMPING_FAILED` 另写 `failure.npz`／`frozen.pkl`）；若内层收敛后停在负固相置零再复核（L341–348）或 ADR 0059 终态 950 °C 检查线（L353–355），驱动直接返回且**不写终态快照**，届时以 `run.json` 中的路径与失败记录为准，不得因此改动 `hamel/`。把 S14 的耦合响应与七项差值记为未取得，失败点仅供数值诊断。禁止重启、热启动、延拓、调参、放宽收敛门或转跑 S13。

## B｜收敛后的交付证据

1. **核验数值前提。** 按 [CHARTER §2.1](../CHARTER.md#2-验收判据) 和 [ADR 0012](../adr/0012-convergence-and-balance-thresholds.md) 记录三块归一残差、外层判据与终态再预计算复核、元素 C/H/O 和总能量闭合、有限非负、床底固体守恒及 21.7 kW 散热差。按 ADR 0059 记录求解路径与终态的床区峰值和 950 °C 终态检查线判定。只有数值前提全部通过才进入下两项。
2. **逐项报告七个验收差额。** 用 `hamel.cases.targets` 和 `hamel.cases.judge` 复用现行判定，对 `T_FRB_K`、`X_C`、`CO`、`CO2`、`H2`、`CH4`、`H2O` 列 T31 A、S14 C、**C − A**、各自相对 Hamel 模拟目标的有符号差、容差、读数误差、`target ± (tol − est_error)` 严格通过内窗、距最近名义边界的距离及逐项判定，以区分物理偏差与窄读数内窗。组分为湿基，自由空间均温含锥段并按格高加权，`X_C` 分子为出口气体与焦油蒸气的碳，分母为入炉燃料碳。沿用 Bild 7.10 的读数误差规则；边界待定照实登记。
3. **闭合出口焦炭碳账。** 用同一自由空间出口边界及同一单位比较 A 和 C，逐粒级及全炉分列普通夹带焦炭、C 改送焦炭及二者合计（`kg/s`、`mol C/s`）；改送只计一次。按 ADR 0038 分列随行灰、燃料和源温焓，并报告各粒级改送流占该粒级自由空间总入流的份额，写明分母口径。另列底排焦炭碳、未转化燃料碳与气体及焦油碳，量化它们如何共同解释 `X_C` 的变化。复用终态外部平衡与自由空间边界账；各流用终态实际值，T39 的固定态改送量只作参照。
4. **汇总反应路径与壁面散热变化。** 直接复用收敛解自带的 `reaction_ledger`（`driver.py` L387–394）与 `balance`，并列 T31 A 与 S14 C（及 C − A）的：R2 耗水（床区／自由态／悬停态／全炉）、R8 带符号水源项（床区／自由空间／全炉，注明符号口径）、R5／R6／R10 耗氧（`free 6` 单相与 `bed 7` 悬浮／气泡两相）、全炉 R11 耗水，以及均一 `k_W` 与床区／自由空间壁面散热（`Q_W,bed`、`Q_W,free`），直接支撑 C 节的后续排序；此项仅做只读汇总，不新增求解。

## C｜用结果决定下一步

- 单列 **`X_C` 下降量 = A − C**（百分点，正值表示改善）。从 T31 的 `86.639%` 到名义上界 `81.1%` 需要下降约 `5.54` 个百分点；到计及当前读数误差的严格通过上界 `79.8%` 需要下降约 `6.84` 个百分点。量级判读同时看下降方向、已消除的缺口、出口焦炭碳实际增加量及碳账其余分项。
- 若出口焦炭碳增加并解释了 `X_C` 的实质下降，按七项剩余差额定位下一处。若 `H2O` 仍偏低且 `H2 / CO2` 仍偏高，先用已保存的反应账看床区与自由空间 R8 净水源项、二次风格 R5/R6 耗氧是否代偿，再据此排序后续核查。若剩余问题集中在读数边界，列出具体指标，供目标所有者决定是否另行复核原图。
- 若出口焦炭碳或 `X_C` 变化弱、方向相反，或碳增量被其它出口流抵消，按实际碳账写清这个 C 边界对缺口的解释程度。一次收敛结果只约束 C；一次失败只记录数值失败。S13 只有在仍需区分“回床”与“带出”两种归宿时才可作为另卡建议，由目标所有者决定。本卡没有追加运行的触发规则。
- 报告末尾给一个首选后续动作及证据，或说明为何无需追加诊断。七项均过时，记录为 S14 敏感性结果。采纳新默认闭合须另有物理证据与 ADR 裁定。

## 原文与范围

沿用 [ADR 0026](../adr/0026-freeboard-hover-closure.md)、ADR 0038、ADR 0040 和 [Bild 7.10 冻结读数](../../data/digitized/fig_7_10.json)。本卡为已裁定敏感性的运行与报告，无新增方程、常数、原文判读或闭合，无新原文答卷。R2、R8、R5/R6、热解、Serio、壁面散热和判据的变更均另案处理。

## 交付物

- `reports/t40-s14-hover-cold-start/report.md`、`ledger.json` 与只读后处理脚本 `replay.py`（声明「保留（可复现）」，硬上限 **300 行**，硬超时 **300 s**；导入 `hamel` 前将仓库根插入 `sys.path`，任意工作目录可离线复跑，快照缺失或哈希失配时输出 `BLOCKED_MISSING_SNAPSHOT` 且不触发任何求解器）。内容须含运行命令、有效配置、输入和快照哈希、原始输出路径、终态或失败记录；若收敛，同时提供七项差额、碳账及 B.4 反应／散热摘要的全精度数据与下一步建议。
- 原始输出与可用快照留在 `.scratch/t40/`（含 `run.json`、`stdout.log`、`stderr.log` 及驱动写出的可用快照）。正式交付时运行 `tools/check_citations.py` 与 `tools/drift_check.py`（如实登记结果及既有的未跟踪工作树、工况指标连续超两周未变等项目级提醒），并原地登记 [STATUS](../STATUS.md) 的 T40 任务记录，保留第 1 关基准验收记录。
