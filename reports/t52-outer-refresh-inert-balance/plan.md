# T52 阶段 B–D 执行计划（数值执行前冻结）

任务卡：[`docs/tasks/T52-outer-refresh-inert-balance.md`](../../docs/tasks/T52-outer-refresh-inert-balance.md)。阶段 A 答卷：[`refs/hamel/answers/T52-outer-refresh-inert-balance.md`](../../refs/hamel/answers/T52-outer-refresh-inert-balance.md)（PR #229 审查通过，P2 已在 `f7dc029` 改正）。

## 1. 基线与环境

| 项 | 值 |
|---|---|
| 分支 | `task/T52-outer-refresh-audit` |
| 冻结时 HEAD | `f7dc02924546ba34e4ff6f287891b2438047a3ae` |
| 解释器 | `.venv/bin/python`，Python 3.9.6，NumPy 1.23.5，SciPy 1.10.1，macOS arm64 |
| 线程 | 不设线程环境变量，沿用 T47/T50 的默认 BLAS；实际值写入 `ledger.json` |
| 生产代码 | `hamel/`、`tools/`、`tests/`、`data/`、配置、ADR、历史报告一律只读 |

## 2. 输入与参照哈希

先核完整 SHA-256，再反序列化。参照只取已审账本，不用本次新算值替代。

| 文件 | 参照来源 |
|---|---|
| `data/cases/vtt_pressurized.json` | T41 `ledger.json` → `identity.case_sha256` |
| `.scratch/t31/state.npz`、`frozen.pkl`、`run.json` | T41 `ledger.json` → `snapshots.A.verification.expected` |
| `.scratch/t35/1x/release.pkl` | T47 `bench.py` 的 `RELEASE_SHA["A"]`（`86f364a5…c0991c`） |
| `.scratch/t50/a/{frozen_07,frozen_08,state_07,state_08}.pkl`、`round_3_end.npz`、`r4_step.npz`、`r4_blocks.json`、`r4_transform.json`、`r4_names.pkl` | T50 `evidence_manifest.json` → `stage_d_inputs` |
| `.scratch/t50/a/precalc_log.json`、`round_cmp.json` | T50 `evidence_manifest.json` → `artifacts` |

T49 D2 的 8+8 记录只作旁证，不混入闭合 C、S16 或其他轮次的释放量。

## 3. 命令（依次执行，各阶段独占输出目录）

```bash
caffeinate -i .venv/bin/python reports/t52-outer-refresh-inert-balance/diag.py selfcheck
caffeinate -i .venv/bin/python reports/t52-outer-refresh-inert-balance/diag.py c1
caffeinate -i .venv/bin/python reports/t52-outer-refresh-inert-balance/diag.py c2
caffeinate -i .venv/bin/python reports/t52-outer-refresh-inert-balance/diag.py d
.venv/bin/python reports/t52-outer-refresh-inert-balance/diag.py finalize
```

原始输出写 `.scratch/t52/{selfcheck,c1,c2,d}/`。目录已有 `started.json` 时拒绝重跑。`finalize` 只读前述输出，生成本目录的 `refresh.csv`、`materials.csv`、`matrix_cost.csv`、`ledger.json` 与 `manifest.json`，不调用生产函数。

## 4. 计数、额度与硬超时

| 量 | 上限 | 预计 | 计法 |
|---|---|---|---|
| 8+8 生产 `precalculate` | 1 | 1（C1） | 包装计数，第 2 次调用前熔断 |
| 分组整阵雅可比 | 1 | 1（C2） | 包装计数；不另造逐列整阵，不做 ADR 0046 逐列核对 |
| 诊断路径生产残差评价 | 600 | C1：存档残差 1、`solid_feedback` 1、新冻结量残差 1；C2：`_at` 基点 1、分组约 102（含退回） | 包装 `evaluate_residual`，含反馈恢复、基点、差分退回和失败调用；跨子命令累计于 `.scratch/t52/budget.json`，第 601 次调用前熔断 |
| 预计算内部残差（E(w) 子求解） | 单列 | 未知 | 包装 `inert_balance.evaluate_residual` 单独计数，与上行分开报告，不计入 600 |
| 离线线性求解（D） | 单列 | 5 | 生产 `_newton_step` 复现 1 次，四个互斥右端各 1 次 |
| 全炉牛顿迭代、正式求解、S16 残差或建阵 | 0 | 0 | — |
| 数值诊断墙钟 | 30 min | 约 3 min | 单调时钟累计 |

进程内硬超时（`signal.alarm`）：selfcheck 60 s；C1 900 s，其中 `precalculate` 600 s；C2 300 s；D 300 s。四段合计 1 560 s，低于 1 800 s。累计墙钟与本段上限之和超过 1 800 s 时，该段拒绝启动。

## 5. 判据

- **复现门**沿用 [T51 §3](../../docs/tasks/T51-near-zero-coordinates.md)：逐位优先，否则逐元素 `|a−b| ≤ 1e-14 + 1e-10·|ref|`；零身份单列。
- **C1 存档复算**：三块比值与 `run.json` 的 `ratios`（置零后）按上行比较；槽序与打包往返须逐位一致。
- **C1 刷新比较**：先按槽名（含 `b=`、`geo=`）对齐。共同槽、新增、退出分列，缺槽不填零。新预计算的差异只作观测。
- **D 线性分解**：对每个非零右端及合计，行加权线性余量与加权右端的范数比 ≤ 1e-8；零右端核零解；四解之和与完整解逐槽按 T51 §3 容差核对。行划分：气相＝`gas` 块；能量＝`energy` 块；灰＝`solid` 块中 `.ash.` 槽；其余固相＝`solid` 块其余槽。须全覆盖、无重叠。
- **§6 第 2 条筛查线**：固相占共同槽加权残差跳变平方和 > 50%，且扣除两项固相贡献后，最大对数气体槽修正的绝对值降至原值一半以下。仅用于选择后续验证。

## 6. 自检（selfcheck，不调用生产残差）

合成数据覆盖：槽名对齐（重排、新增、退出、缺失不填零）、四块右端分解与加和重构、对数和幂变量的物理切向量链式法则、额度熔断（上限 3 时第 4 次调用抛错）。

## 7. 停机

输入缺失、哈希不符、复现门失败、异常、超时或即将超额时，停止受影响路径，落盘已有证据并标为缺测。不补跑全炉，不重启求解，不做 BVLS、松弛、延拓或冻结多步。
