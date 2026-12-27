# T54 阶段 C 运行计划（阶段 B 冻结，未执行）

阶段 C 未放行前，入口只做哈希核验，不求解。

## 命令

```bash
.venv/bin/python reports/t54-outer-input-relaxation/run_c.py
```

正式求解仅在目标所有者放行且 `T54_C_RELEASED=1` 时：

```bash
T54_C_RELEASED=1 .venv/bin/python reports/t54-outer-input-relaxation/run_c.py --formal
```

## 入口与工况

- 入口：[`run_c.py`](run_c.py)
- 标准冷启动，`outer_precalc_relax=0.25`
- 加载前核对本文件与 T50 清单中 `.scratch/t48/s16_case.json` 的 SHA-256 `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6`
- 输出独占目录 `.scratch/t54/c/`
- 禁止伪造 restart，禁止预跑真实前三轮

## 硬限

- 全炉 ≤ 1 次，墙钟 120 min
- 生产预计算 ≤ 40，旁路 ≤ 2；第 41 / 第 3 次调用前由 `CallBudget` 拦截
- 1 端点不复现则阻断正式四分之一点

## 同现场流程

第三轮 monitor 后保存 \(p_3,s_3\) 与反馈。同一现场做 \(\omega=1\)、\(0\) 旁路，再提交一次 \(1/4\) 正式刷新。旁路不推进生产记录。0 端点使用原始 \(p_3\)，不无条件投影。
