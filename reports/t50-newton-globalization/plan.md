# T50 执行计划（启动门写定，消耗回放额度前冻结）

日期：2026-12-24。执行分支 `task/T50-newton-globalization-audit`。执行基线 `origin/main` = `01bfdac52595dd094c5be28294a14b5503e7edfd`（含 T49 合并 `a59c31e` 与 T50 规格 `48dfe01`／`7b7d486`）。数值路径相对 `a59c31e`：`hamel/`、`tools/`、`tests/`、`data/` 无差异。本卡冻结生产代码，正式求解 0 次。

## 1. 命令

工作目录为仓库根。数值命令在沙箱外运行，不改 `OPENBLAS_NUM_THREADS`。

```bash
caffeinate -i .venv/bin/python reports/t50-newton-globalization/selfcheck.py
caffeinate -i .venv/bin/python -m pytest -q
caffeinate -i .venv/bin/python reports/t50-newton-globalization/replay_a.py
caffeinate -i .venv/bin/python reports/t50-newton-globalization/offline_bc.py
.venv/bin/python tools/check_citations.py
.venv/bin/python tools/drift_check.py
git diff --check origin/main...HEAD
```

`selfcheck.py` 只用 C2 快照与微型合成向量，不调用 `precalculate`／`solve_case`。`replay_a.py` 是唯一一次前缀回放。`offline_bc.py` 只读阶段 A 缓存与 C2 快照。

## 2. 环境

| 项 | 值 |
|---|---|
| Python | 3.9.6（`.venv/bin/python`） |
| NumPy / SciPy | 1.23.5 / 1.10.1 |
| 平台 | macOS-26.7.1 arm64 |
| `pdfplumber` | 本机 `.venv` 未安装；预授权例外仅覆盖 `tests/test_hamel_source_index.py::SourceIndexTests::test_cli_skip_render_does_not_rewrite_png` |

## 3. 只读输入 SHA-256

完整清单见 `.scratch/t50/gate/input_hashes.json`。启动门必核：

| 文件 | SHA-256 |
|---|---|
| `.scratch/t48/s16_case.json` | `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6` |
| `.scratch/t49/d3/started.json` | `b896deec3d6ba59c96c8ac43b62704120debccd6d509fd98519321399c36b921` |
| `.scratch/t49/d3/run.json` | `088c811676bce26acaf9008639407adea4333a8d8ef77bfed657acdcadb55085` |
| `.scratch/t49/d3/failure.npz` | `34836f526bd612c0509fe4d7a6ab9a11fb9e7d1b0d8c4324776440d39591c62e` |
| `.scratch/t49/d3/frozen.pkl` | `50285b42d3df80db3d2c9f37ed238405475f9ded1c399d39767085d32dbc3d47` |
| `.scratch/t49/d3/state.npz` | `5e77775a232b5169f01b5fc611d447879a1878361ddbfaf675da885487b5df6b` |
| `.scratch/t49/c2/manifest.json` | `936dbbe44359184e1169307c98b9590a9084487f765874eced14e5465ba1f662` |
| `.scratch/t49/c2/journal.json` | `7ff6fab8b2f9e6fabf5dc00f99d1e2124297dc69ef5852d3af7269e69156a3b2` |
| `.scratch/t48/s16_coldstart/frozen.pkl` | `45779a5738a884785a57f5cb3c36d1516f959235c462deff78f7ca3242eda41b` |
| `.scratch/t48/s16_coldstart/failure.npz` | `5b115a84988c01a00796ee87445942cc091f31ae7f51ae9705a41d876f8532c2` |
| `.scratch/t48/s16_coldstart/state.npz` | `799ab2523a9d04038a008a39527ca232b3d38ae8a807a090bf5722b04734c3c8` |
| `.scratch/t48/s16_coldstart/release.pkl` | `70d0db8dab591afa8f6b3b7dc71c9e832fd411fc958451013c7a6711d537bcac` |
| `.scratch/t49/v2_p1_state.npz` | `9359fc1c2fbcce2d75ad65f4b2245d8b5993b3c79198979d534566c664c5cb30` |

`failure.npz` 与 `state.npz` 的 `x` 均为第四轮第二步失败点，不作第四轮入口。C2 构造入口只核对其所需 T48 冻结输入与 T49 v2 初值，不重跑 C2，不用 C2 终态替代前三轮。历史 `.scratch/t48/`、`.scratch/t49/` 只读，禁止覆盖。

C2 代表步快照：`snap_060/100/180/186/200/225/240/246.npz`，哈希见上表文件。

## 4. 进程内观测捕获点

独立诊断进程从 `driver.solve_case` 进入。包装规则：原函数原参数调用一次，复制返回值，退出恢复；不额外评价，不改变分支。

| 捕获点 | 用途 |
|---|---|
| `driver.precalculate` | 计数；第 9 次调用前强制停止；保存输入反馈与返回冻结量 |
| `driver.damped_newton` | 全炉内层；逐轮比对 D3 journal |
| `initial.damped_newton` | 固相初值牛顿，与全炉内层分列，不计入第四轮步号 |
| `newton._grouped_jacobian` / `_jacobian` | 复制生产 `J` |
| `newton._newton_step` | 复制 `Δy`；第四轮第二次线性求解返回或抛错即止 |
| `newton._damp` / `_at` | 复制试探顺序、投影、残差与接受记录 |
| `driver.solve_aligned` 的 `prepare`/`refresh` | 保存各轮入口打包态、变换、尺度、槽名 |

禁止调用 `reports/t49-.../d_formal.py` 或任何会写回 `.scratch/t49/` 的入口。`artifact_dir` 只指向 `.scratch/t50/a/artifacts/`。

## 5. 单调计时与计数护栏

- 阶段 A：首次构造前写独占标记 `.scratch/t50/a/started.json`；若该文件已存在则拒绝启动。单调时钟，进程级硬超时 60 min。生产预计算 ≤ 8 次（含初值交替）。最多 1 次启动。断电、超时或漂移不自动重试，不得用剩余额度重跑 A。
- 阶段 A 停止点：第四轮第二次 `_newton_step` 返回或抛错。禁止进入第二次阻尼或第五轮。若第四轮首步出现额外回溯或与 D3 不一致，立即停。
- 阶段 B+C：合计墙钟 ≤ 45 min；新增分组 `J` 构造 ≤ 60 次；新增预计算 0 次。超额立即停止并保存已有证据。
- 正式求解计数保持 0。`solve_case` 仅作为阶段 A 前缀诊断入口，在既定停止点熔断，不形成收敛解。

## 6. C2 代表步与预登记判据

代表步：60、100、180、186、200、225、240、246。沿用 C2 当轮起始变换（manifest）、T48 冻结量、原尺度、`project=False`。先复现基准接受索引与残差；第 246 步核对原终态门。

标量比较：优先逐位；否则绝对差 ≤ `1e-14 + 1e-10 × |ref|`，并报告最大差。数组非逐位时按同一逐元素容差；失败快照另核三列物理值相对差 ≤ `1e-8`，零列集合精确相同。禁止用默认秩代替零列检查。

复现门（须同时满足，否则只交漂移诊断，禁止 B/C）：第四轮首步 `α = 1`、18 个幂变量投影、气相残差放大约 33 倍、下一步线性求解奇异；与 `.scratch/t49/d3/failure.npz` 核对槽名、`x/y/F/J`、零列与零行。

三项规则（阈值不事后移动）：

1. 原全局二分与总范数严格下降。
2. 同方向同顺序，附加每块范数增长量 ≤ 入口总范数的 10%；单列 `ρ`。
3. `z` 坐标用生产列尺度 `C` 与 merit 权重 `W` 构造标准双折线（`WJC` 与 `WF`，`Δy = C z`），半径取完整缩放牛顿步范数的 `1/2`、`1/8`、`1/32`，从大到小取首个可行且总范数下降点。不调参、不搜索半径。

`W` 与 `R_eq` 严格区分：`Φ = ‖WF‖²/2` 用 merit 分块权重；线性求解用 `R_eq·J·C`。实际位移 `p = y_proj − y_0`，不用未投影的 `αΔy`。底部外层残差单列。

分流门按任务卡 §6，只给出 **方向保留** / **方向调整** / **不推进** 之一。

## 7. 输出路径

| 路径 | 内容 |
|---|---|
| `reports/t50-newton-globalization/` | `plan.md`、脚本、`report.md`、`ledger.json`、扫描表、对照表、证据哈希清单 |
| `.scratch/t50/gate/` | 启动门哈希与自检记录 |
| `.scratch/t50/a/` | 阶段 A 标记、日志、快照、journal 比对 |
| `.scratch/t50/b/` | 阶段 B 扫描与 `J` 探针 |
| `.scratch/t50/c/` | 阶段 C 代表步对照 |

大数组不入库。脚本保留供复现。全卡新增 Python 净增 ≤ 800 行。

## 8. 异常退出

| 情形 | 处理 |
|---|---|
| 输入缺失或哈希不符 | 启动门失败，回放 0 次，写 `.scratch/t50/gate/` 后停止 |
| 自检或 pytest 出现预授权例外以外的失败 | 停止，不启动 A |
| 阶段 A 超时、第 9 次预计算、journal 漂移、复现门失败 | 保存已捕获证据，只交漂移诊断，不进入 B/C，不重试 |
| 阶段 B/C 超时或 `J` 超过 60 次 | 保存已有证据，按未测全口径，不判“不存在” |
| 包装异常 | 恢复原函数，落盘已有记录，非零退出 |

意料内的不可行试探与奇异点记为观测结果。
