# T54 阶段 C 运行计划

阶段 C 已按本计划执行一次。结果见 [`report.md`](report.md)。入口默认仍只核哈希；正式求解须 `T54_C_RELEASED=1`。`.scratch/t54/c/` 已占用，再次运行会被拒绝复用。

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
- 标准冷启动，`outer_precalc_relax=0.25`，`deadline` 为单调时钟布尔回调
- 加载前核对本清单 `inputs` 与 `stage_d_inputs` 全部原件的存在与 SHA-256；缺件或漂移即停
- S16 工况哈希 `95c3ce55ece29319df626db87cccb2fa87d064fa265896feed4478f0e876a3b6`
- 输出独占目录 `.scratch/t54/c/`；目录已存在则拒绝复用
- 禁止伪造 restart，禁止预跑真实前三轮

## 硬限

- 全炉 ≤ 1 次，墙钟 120 min，覆盖预计算、旁路与复核
- 生产预计算 ≤ 40，旁路 ≤ 2；第 41 / 第 3 次调用前拦截
- 超时、哈希不符、现场污染、1 端点不匹配、超额或已有目录均在相应调用前阻断并落盘

## 同现场流程

第三轮 monitor 后保存 \(p_3,s_3\)、冻结量、release、反馈、监测量和现场 φ，并核共同前缀：\(p_3\) 对 T50 `state_07`，\(s_3\) 对第三轮末解及 `state_08`，第 1 轮 `φ_init=0.3`、其后 `φ=1.0`。第四轮生产预计算前截取真实 kwargs，深拷贝后先做 \(\omega=1\)：对照 `x_entry`，再按牛顿变换得到同表示 `x0`，只在该点评价一次并对照 `F0`。然后做 \(\omega=0\)，最后只提交一次 \(1/4\) 正式刷新。三点与正式点立即保存完整冻结量、槽表、基点和残差。旁路不推进生产记录。0 端点使用原始 \(p_3\)。正式点只截取现成评价，不额外建阵。
