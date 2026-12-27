# T54 阶段 B 修订报告

- 审查退回提交：`77e1687`
- 本修订：三点评价改用 \(s_3\) 打包入口，并按生产位置参数记录撤除与第四轮首步
- 正式求解 0，S16 冷启动 0

## 修正

- 0 端点预计算仍用 \(p_3\)，基点评价改为 \(s_3\) 按该端冻结量打包
- 正式点保存真实牛顿入口 `opened.x`，沿用已有同表示 `x0`/`F`，不再反解重打包
- `damped_newton` 按位置读取 journal；第四轮用实际 delta 与气体对数槽保存最大修正
- 在原门判定处记录 ω、双门和撤除轮次；异常时保留已完成 journal

## 验证

- `tests/test_t54_outer_relax.py`：14 passed
- 默认 `pytest -q`：689 passed，1 failed（缺 `pdfplumber`）
- 全卡 Python 净增 795 / 800；`hamel/` 净增 87
