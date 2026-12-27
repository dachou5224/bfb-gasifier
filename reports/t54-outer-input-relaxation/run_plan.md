# T54 阶段 C 运行计划（阶段 B 冻结，未执行）

本计划在阶段 B 提交，供独立审查。阶段 C 未放行前不得执行。

## 入口与工况

- 标准冷启动：`solve_case(..., restart=None, nested_start=None)`
- 配置：`SolverConfig(outer_precalc_relax=0.25)`，其余默认
- 工况：T48 S16 副本。加载前按 [`reports/t50-newton-globalization/evidence_manifest.json`](../t50-newton-globalization/evidence_manifest.json) 核对 `.scratch/t48/s16_case.json` 的 SHA-256 `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6`
- 禁止用 T50 第三轮缺档伪造 restart
- 禁止先做一次生产冷启动准备检查点

## 硬限

- 全炉求解 ≤ 1 次
- 墙钟 120 min，`time.monotonic()`，含初值、端点对照和复核
- 生产预计算 ≤ 40 次，旁路 ≤ 2 次；第 41 次生产或第 3 次旁路调用前由 [`budget.py`](budget.py) 拦截
- 首轮内层 300，其后 200；原 `outer_round_limit` 不变

## 计数与观测

每轮记录：松弛系数、实际输入与真实解的监测量差、反馈、内层步数、三块残差、外层对齐、灰平衡、耗时。第四轮另存首步最大对数修正、阻尼、接受前后分块变化、下一次实际线性求解结果及首次失败证据。

旁路：同一份第三轮末现场各做一次 \(\omega=1\)、\(0\) 的隔离预计算，最后只提交一次 \(1/4\) 正式刷新。旁路不推进生产记录。

## 停止

任一生产失败、强否决线、预算或超时即停。不调系数、不加补丁、不换初值、不从失败态续跑。阶段 C 须 B 门通过并经目标所有者再次放行。
