---
status: accepted
---

# 标准冷启动首轮内层迭代上限：新增 `cold_start_first_nu_max`

| 项 | 内容 |
|---|---|
| 状态 | **accepted**（2026-12-23 起草；2026-12-23 目标所有者批准提交 `95f8343` 中的本 ADR、任务卡 §9 与预算扩充，放行阶段 D 实施与执行） |
| 任务卡 | `docs/tasks/T49-gas-initialization-release-consistency.md` §9 |
| 依据 | T49 阶段 C2 交付经 Codex 复审通过（`bb072e3`、`f0ed6ef`）：预登记第 1 条（C2-1 第 246 步自然收敛，merit 9.606×10⁻⁷）+ 第 8 条（机制责任无法唯一分离） |
| 决定类型 | 求解手段（CHARTER §5）；不改方程、残差、雅可比、变量变换、尺度、阻尼、投影、有效域、容差与外层顺序 |

## 1. 背景

T49 阶段 C v2 在冻结快照上以生产 `nu_max=200` 回放首轮内层，200 步时 merit 为 0.0934，未达 `1e-6`。阶段 C2 在同一起点、同一求解器下仅把诊断入口的 `nu_max` 放宽到 600，第 246 步收敛。C2 结论是 `nu_max=200` 只构成迭代上限瓶颈；机制归因按第 8 条交付，没有单一机制可作为修改反应、交换、温度反馈或阻尼的依据。因此本 ADR 只考虑放宽标准冷启动首轮的迭代上限，不改任何算法。

C2 回放使用的是 T48 冻结量，正式冷启动的冻结量由新气相初值重新预计算，两者轨迹不保证相同。300 步是否足够，只能由阶段 D 的正式运行检验。

## 2. 决定

1. **保持不变**：ADR 0065 v2 气相初值构造、ADR 0054 变量变换与三层规则、阻尼序列、有限差分与分组雅可比、行列缩放、有效域规则、内外层收敛门与全部容差均不变。`SolverConfig.nu_max` 默认值保持 **200**。`hamel/solver/newton.py` 不修改。
2. **新配置字段**：在 `hamel/cases/config.py` 的 `SolverConfig` 中新增 `cold_start_first_nu_max: int = 300`。`__post_init__` 校验其为正整数（`bool` 不算整数），非法值抛 `ValueError`。字段名以本节字面为准。
3. **作用范围**：`hamel/solver/driver.py` 的 `solve_aligned` 增加可选参数 `first_config=None`，仅在 `round_index == 1` 且 `first_config` 不为 `None` 时，用 `first_config` 调用 `damped_newton`；其余各轮仍用 `config`。`solve_case` 仅在标准冷启动（`source is None`，即既非 `restart` 也非 `nested_start`）时传入 `dataclasses.replace(config, nu_max=config.cold_start_first_nu_max)`。
4. **不受影响的路径**：固相初值牛顿（`initial.py` 使用调用方传入的 `config` 或默认 `SolverConfig()`）、外层第 2 轮及以后、`restart`、`nested_start`、T49 冻结回放与 C2 诊断入口、其他直接调用 `solve_aligned` 或 `damped_newton` 的路径，一律维持 `nu_max=200`（或调用方显式给定的 `nu_max`）。
5. **不做特判**：不按格数、工况名、组分名或网格选择上限；8+8 与 16+16 的标准冷启动适用同一规则。
6. **失败处理**：首轮在 300 步内仍未收敛时，按原失败判据返回 `NOT_CONVERGED`，不追加延拓、补丁或重试。

## 3. 验证

- 配置校验：`cold_start_first_nu_max` 取 0、负数、非整数、`True` 时拒绝；默认值为 300；`nu_max` 默认值仍为 200。
- 传播：标准冷启动第 1 轮实际使用的上限为 `cold_start_first_nu_max`，第 2 轮及以后为 `nu_max`。
- 作用范围：`initial.py` 固相初值牛顿记录的 `nu_max` 仍为 200；`restart` 与 `nested_start` 的第 1 轮上限为 200；直接调用 `solve_aligned` 而不传 `first_config` 时行为与修改前一致。
- 回归：T31 A / T40 C 已收敛快照同输入回归逐位不变；全量 `pytest` 通过。

## 4. 预算

- 本次新增生产代码目标 ≤30 行；`hamel/` 全卡累计净增保持 ≤100 行。
- T49 全卡 Python 净增上限申请由 1,195 行扩至 1,450 行，须目标所有者批准并按 `drift_check` 识别格式登记于 `docs/STATUS.md`。
- C2 专项脚本上限保持 500 行。

## 5. 与既有 ADR 的关系

- ADR 0017 第 8 项与 ADR 0037：`nu_max=200` 作为失败判据保留，默认值不变；本 ADR 只为标准冷启动首轮增加一个独立上限字段。
- ADR 0056：φ_init=0.3、第 2 轮切回、第 3 轮起投影的外层顺序不变。
- ADR 0065：v2 气相初值规则与 C2 诊断增补不变；C2 回放终态仍不得作为正式起点。
- ADR 0064：T48 止损不撤销。

## 6. 审批记录

- 2026-12-23：起草为 `proposed`，与任务卡 §9 一并提交独立审查。本轮不修改生产代码、不启动求解、不提交 PR。
- 2026-12-23：目标所有者正式批准 `95f8343` 中的本 ADR、任务卡 §9 与代码预算扩充（全卡 Python 净增上限 1,450 行；`hamel/` 累计净增 ≤100 行，本次生产改动目标 ≤30 行；C2 专项脚本 ≤500 行；`newton.py` 零修改），状态转 `accepted`，放行阶段 D 实施与执行。不提交 PR。
