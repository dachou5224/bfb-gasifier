# T54 阶段 B 修订报告

- 审查退回提交：`3e54df8`
- 本修订：修正第四轮未欠松弛、正式入口拒绝 \(\omega=0\)、生产闭包测试、可执行运行入口
- 正式求解 0，S16 冷启动 0

## 修正

- 第 4 轮起在 `refresh` 起始处用上一轮实际输入、真实解和已知 \(F_{r-1}\) 形成 \(p_r\)
- `monitor_from` 不再改写预计算输入
- 正式 `solve_case` 在首次计算前拒绝 `outer_precalc_relax=0`
- 默认 \(\omega=1\) 恢复原 `refresh` / `monitor_from` 路径，不额外复制状态
- 测试改为生产 `solve_case` 闭包加替身，断言第 4、5 轮输入为 1025 K、1053.75 K，牛顿起点为真实解

## 验证

- `tests/test_t54_outer_relax.py` 通过
- 默认 `pytest -q`：685 passed，1 failed（缺 `pdfplumber`）
- `run_c.py` 默认只核哈希，退出码 0
