# T54 阶段 B 报告

- 分支：`task/T54-s16-relaxation`
- 阶段 A 复审：`6379086`；ADR 0068 批准登记：`85e0f0e`
- 本阶段：最小实施、合成测试、运行计划。正式求解 0，历史全炉回放 0，S16 冷启动 0。

## 实现

- `SolverConfig.outer_precalc_relax` 默认 `1.0`，只接受 `0`、`1/4`、`1`
- 默认 `1` 不挂 `extra_gate`，预计算输入仍取上一轮真实解
- `0.25` 自第 4 轮起：预计算接收 \(P_r[p_r+\frac14(s_r-p_r)]\)，牛顿起点打包上一轮真实解
- 撤除须原跨轮门、真实解灰门与同一 \(F_r\) 上的未松弛监测量门同时成立；当轮不调用 `consistent()`
- 撤除后第 1 轮无松弛解不触发 `consistent()`；连续两轮无松弛解按原门比较后才进入原复核

## 测试

见 `tests/test_t54_outer_relax.py`。覆盖端点、四分之一递推、原数组不变、失活槽退出与再进入、默认路径、跨轮合格但步幅未过、双门同过只撤除一次、复核失败继续、预算熔断。

相关测试：`tests/test_t54_outer_relax.py`、`tests/test_hamel_skeleton.py`、`tests/test_driver.py`、`tests/test_t49_cold_start_nu_max.py`、`tests/test_adr0056.py` 共 73 passed。默认 `pytest -q`：688 passed，1 failed（`test_hamel_source_index.py::test_cli_skip_render_does_not_rewrite_png`，缺 `pdfplumber`，本机既有环境门禁）。`hamel/` 净增 91 行（`driver.py` +86，`config.py` +5），低于目标 100。

## 未做

未跑 S16，未加载历史快照做回放，未改 `newton.py`、残差、变换、差分、容差或工况。
