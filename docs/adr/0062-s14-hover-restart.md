---
status: proposed
---

# 求解手段登记：T40 的 S14 同工况 A → C 热启动与 O₂ 初值下界

> **状态：proposed（2026-12-12 目标所有者书面授权起草，随 PR 送审查方复审、由总司令裁定）。** 按 CHARTER §5，初值构造与阻尼一类手段须登记 ADR；本文件只登记 T40 第二次运行用到的两项求解手段，不改残差、动力学、灰闭合、冻结值、收敛门、有效域与任何默认设置。目标所有者 2026-12-12 的补充指示同时明确：粗灰口径（ADR 0044 与 ADR 0055 叠加）单独立项、本轮不改；本 ADR 不处理该项。

## 依据

- T40 第 1 次运行（冷启动）在外层第 2 轮切回 φ = 1 的预计算停止，ADR 0055 第 3 项判「粗灰带出超过目标」：`T = 4.931190e-4`、`E0 = 5.486354e-4`（1.1126 T）、`E1 = 2.352367e-1`、`w_f = 3.059304e-3`，`[0, 1]` 内无根（`reports/t40-s14-hover-cold-start/report.md` §2）。
- 目标所有者复核该停止点：来自现行 ADR 0044 线性灰处理与 ADR 0055 粗床灰并入 k7 叠加后，偏热 R1 态（φ_init = 0.3）触发的 k7 → k1 释灰超标；不是牛顿发散，也不是闭合 C 的改送灰导致。
- ADR 0060 已登记同工况收敛态热启动与 O₂ 初值下界（`1e-24 mol/s`），批准附三条约束；本 ADR 只把该格局沿用到闭合 C，不新造参数。
- 失败点是初值构造后的灰平衡括号检查，不是终态不可行：T31 的收敛 A 态本身满足 ADR 0012／0009 的全部核验，可作为同工况热启动来源。

## 裁定（求解手段）

### (a) 同工况 A → C 收敛态热启动

- **来源**：`.scratch/t35/1x/{state.npz,frozen.pkl,release.pkl}`（与 T31 同一收敛终态，`state.npz` 与 `frozen.pkl` 的 SHA-256 与 T31 一致；`release.pkl` 登记为 `86f364a5a9dfe2b3b6ec7aab8d2a0fe3991a22e35dee66437726a92aa0c0991c`）。三份文件须同一次运行同一状态写出；任一缺失或哈希与登记值不符即在加载与预计算之前停止（`BLOCKED_MISSING_SNAPSHOT`，退出码 2）。
- **映射**：把 A 态映射为闭合 C 的无悬停态，只做 ADR 0038 已登记的差异：
  - `hover_closure = "C"`；`hover`、`char_gen_hover_kg_s`、`ash_gen_hover_kg_s`、`drift_hover_per_s`、`drift_free_per_s`、`ejection_to_hover` 全置零；
  - `ejection_to_free` 全置 1；原 `char_gen_hover_kg_s`、`ash_gen_hover_kg_s` 分别并入同格自由态生成量；
  - 状态中 `freeboard_char_hover_kg`、`freeboard_ash_hover_kg` 清零。悬停存量按 ADR 0038 记为「不存在」，不入自由态。
- **接口**：`solve_case(..., restart=(s_c, g_c, rel))`，`restart` 缺省仍为 `None`，默认路径与合并前逐位相同。
- **绕过初值构造**：热启动直接取工况 φ（`switching = False`），不走 ADR 0056 的 φ_init = min(φ, 0.3)；`reaction`／`redirect` 由 `solid_feedback(s_c, g_c)` 现算，`drain`、`fuel_return`、`fine` 取自同一冻结量。
- **上限与次数**：一次运行，26 个外层迭代、28 800 s 硬墙钟（沿用 T30／T36）。出现 `DOMAIN_STOP`、`DAMPING_FAILED`、`NOT_CONVERGED`、`TIMEOUT`、异常退出或任一数值前提未通过即停止并如实交付，**不重试**（包括 ADR 0060 第 1 项 B 的同类重试）、不延拓、不改参数、不改跑 S13。

### (b) O₂ 初值下界

- **位置与范围**：只写在 `reports/t40-s14-hover-cold-start/run_hotstart.py`，不进 `hamel/`。只作用于 `restart` 给出的状态，且只作用于 `gas_outflow` 中物种为 O₂、值低于下界的槽位。
- **取值**：`1e-24 mol/s`，与 ADR 0060 第 2 项相同。本工况实际抬升 14 个槽位（与 ADR 0060 记录的 1× 终态一致），槽位名随结果报告。
- **依据**：二次风 O₂ 为 `7.8336e-2 mol/s`，`1e-24` 比它低约 22.9 个数量级，远低于任何验收量、残差门与 ADR 0009 有效域门。只给幂变量正起点，终解仍由未修改的残差决定，`s` 可再回到 0。

### 启动前预检（不通过即不启动求解）

在送入 `solve_case` 的同一份 `(s_c, g_c, rel)` 上先做一次完整只读 `precalculate`（`iteration=1`、`consistency=False`、`fly_ash_fraction=1.0`、`solver=config_c`），确认：

| 项 | 期望 |
|---|---|
| 未知量数 / 悬停槽位 | 496 / 0 |
| E(0) ≤ T ≤ E(1) | 成立（参考预检值 `T = 4.940910e-4`、`E(0) = 1.563941e-4 kg/s`） |
| w_f | 求得（参考 `1.827380e-3`） |
| 床底残差、下行流、床格惰性物、有限性 | 全部满足 ADR 0009／0012 |

预检结果落盘 `.scratch/t40-hotstart/precheck.json`。任一不通过即停止，不启动全炉求解。

## 与现有 ADR 的关系

| 现有条目 | 关系 |
|---|---|
| ADR 0026 第 6 项、ADR 0038 | 本 ADR 只提供到达该闭合的一次求解路径，不改闭合本身 |
| ADR 0044、ADR 0055 | **不改**。粗灰口径（k7 → k1 释灰）单独立项，本轮不处理 |
| ADR 0054 第 3 项、ADR 0056 | 热启动时绕过初值构造与 φ_init；冷启动路径不变 |
| ADR 0060 | 复用其第 2 项下界与第 1 项 A 类热启动格局；本 ADR 不启用第 1 项 B（失败态重试） |
| ADR 0012、0009 | 不改；每一层门原样用于热启动 |

## 结果地位

`solve_case` 收敛且 B.1 全部数值前提通过时，结果为**现行灰闭合下、经本 ADR 热启动路径取得的 S14 敏感性响应**：

- 不证明该工况下闭合 C 的解唯一（ADR 0038 登记的是边界情形，不是新物理模型）；
- 不等同于修正 k7 粗灰口径后的结果；
- 不构成采纳闭合 C 为默认的证据（采纳须另有物理证据与 ADR 裁定）。

T40 第 1 次冷启动的 `DOMAIN_STOP` 作为历史失败完整保留，不改写。

## 实施

`reports/t40-s14-hover-cold-start/run_hotstart.py`（保留（可复现），≤ 120 行）；报告与账本在 `reports/t40-s14-hover-cold-start/`。原 `.scratch/t40/` 全部文件原样保留，本次产物写入 `.scratch/t40-hotstart/`。
