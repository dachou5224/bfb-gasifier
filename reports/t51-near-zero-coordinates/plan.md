# T51 执行计划（数值执行前冻结）

日期：2026-12-24。执行分支 `task/T51-near-zero-audit`。起点 `origin/main` = `20db2a8927e7adc0773db70f98bbc61b7130f3eb`（含 T50 合并 `1e8d68b` 与 T51 规格审查 `e98ede0`）。本文件在任何生产残差评价之前写定；执行中不改判据、预算或分流规则。ADR 0067 的多步授权不沿用。

## 1. 命令

工作目录为仓库根。数值命令使用 `.venv/bin/python`，在沙箱外运行，不改 `OPENBLAS_NUM_THREADS`。长步骤用 `caffeinate -i`、`time.monotonic()` 与进程级超时。

```bash
caffeinate -i .venv/bin/python reports/t51-near-zero-coordinates/selfcheck.py
caffeinate -i .venv/bin/python -m pytest -q
caffeinate -i .venv/bin/python reports/t51-near-zero-coordinates/audit.py
.venv/bin/python tools/check_citations.py
.venv/bin/python tools/drift_check.py
git diff --check origin/main...HEAD
```

`selfcheck.py` 只用合成向量与比较器，不调用 `evaluate_residual`、`solve_case`、`precalculate`、`damped_newton`。`audit.py` 按 A→B→C 顺序执行；A 复现门未通过不得进入 B。禁止覆盖 `.scratch/t50/`、`.scratch/t49/`、`.scratch/t48/` 与 T50 报告。

## 2. 环境

| 项 | 冻结值 |
|---|---|
| Python | 3.9.6，`/Users/liuzhen/AI-projects/bfb-gasifier/.venv/bin/python` |
| NumPy / SciPy | 1.23.5 / 1.10.1 |
| BLAS | OpenBLAS 0.3.20，`USE64BITINT DYNAMIC_ARCH NO_AFFINITY`，库 `numpy/.dylibs/libopenblas64_.0.dylib` |
| 线程 | `OPENBLAS_NUM_THREADS`、`OMP_NUM_THREADS`、`VECLIB_MAXIMUM_THREADS` 均未设置；本机逻辑 CPU 15。执行中不改这些环境变量 |
| 平台 | macOS-26.7.1 arm64 |
| `pdfplumber` | 本机 `.venv` 未安装。预授权例外仅覆盖 `tests/test_hamel_source_index.py::SourceIndexTests::test_cli_skip_render_does_not_rewrite_png`，且须其余 675 项全过 |

G 路径只调用 `scipy.optimize.lsq_linear(method="bvls", tol=1e-10, max_iter=None)`。SciPy 1.10.1 在 `max_iter is None` 时取 `max_iter = n`（本问题 n = 1034），外加初始化迭代；不改该默认值。保存同一次返回的 `unbounded_sol = (x, residual_sum, rank, s)`。

## 3. 只读输入与参照哈希

参照哈希只取自 `reports/t50-newton-globalization/evidence_manifest.json`，禁止用本次新算哈希替换清单中的值。任一缺失或不符即输入漂移，停止。

| 文件 | SHA-256（T50 清单） |
|---|---|
| `.scratch/t50/a/frozen_08.pkl` | `50285b42d3df80db3d2c9f37ed238405475f9ded1c399d39767085d32dbc3d47` |
| `.scratch/t50/a/r4_step.npz` | `80ae608800ebaa25d7d836d97660c3c8e451eb6b2ce06b20e78955c50e19439c` |
| `.scratch/t50/a/r4_transform.json` | `a40868e7c7a405a6bc19460808b2594279c468a521971db6d5e96a2183fc3a78` |
| `.scratch/t50/a/r4_blocks.json` | `cfe31a993f6d970e3000db106c2310c755803693e8bcdbaf91dae693acc5c0a3` |
| `.scratch/t50/a/r4_names.pkl` | `8837035402f5fd6996ba5bad54638b4e099f98dbc49d31ee5bece27c82e7865f` |
| `.scratch/t50/b/scan.json` | `77c7e0bce4a34c642be207ac19c86a4f57f75f2e862df49d21727ee170f8dd13` |
| `.scratch/t50/d/d1a/step1_branch.npz` | `096fb933d6b2772411aaf0159b8a7e3cac8247b647f9975c019db347f0d8b308` |
| `.scratch/t50/d/d1a/journal.json` | `f1d85d1e26f222d68ce6139e8e7a96897809d7967c92c4072dd5929a100eb0dc` |
| `.scratch/t50/d/d1b/journal.json` | `5e0b811b9d1358ca65a275f045e08df09beff8da519d14b608fad492fdd1720c` |
| `reports/t50-newton-globalization/d3_scan.csv` | `b50ca548d941a54f2e28c2309bdb0689f5cdd455ca2dd6ca0cd14cae3e270c16` |

`reports/t50-newton-globalization/d3_next_dir.csv` 不在 T50 清单中。完整精度方向以 `scan.json` 的 `next_dir` 为准；该 CSV 只作只读展示，开工时本地 SHA-256 为 `f112704b773b4748a3e79fb5c12d58fb11e5a166ef2dd44a0c25136e15605d77`，执行结束再核对该值未变。

历史 `step1_branch.npz` 的 `J/delta` 属于 P0，A 阶段只核对其与 `J1/delta1` 逐位一致，P¼ 重建不得读取这两项作参照方向。

## 4. 对象、掩码与起点

VTT 加压褐煤 1，S16，闭合 A，第四轮 `frozen_08.pkl`。未知量 1034。气体 624：I = 原 `log` 528，P = 原 `power` 48，U = 其余气体 48。掩码只从 `r4_transform.json` 读取，不按物种名或后续点正负重建。三个锚点的 U 须为精确零。保持 O₂ 幂变量与第四轮 `project=True`。

| 点 | 唯一起点 |
|---|---|
| P0 | `r4_step.npz` 的 `x0/y0/F0/J1/delta1` |
| P¼ | `step1_branch.npz` 的 `x/y/F` |
| PF | `r4_step.npz` 的 `y2/F2/J2`，x 由原变换从 `y2` 还原 |

后续比较一律从锚点原始物理 x 出发。先用原 y 还原 x 并核对，不用重新取对数的往返值作起点。每个差分分子减去同一数值表示、同一残差入口的未扰动值；比较前核对各表示下基准 F 一致。

## 5. 判据

比较器：优先逐位；否则逐元素绝对差 ≤ `1e-14 + 1e-10 × |ref|`。近零气体另核精确零身份，正值相对误差 ≤ `1e-8`。槽序、掩码、形状、投影计数、接受索引、零列集合必须完全一致。参考值读完整精度原件。

- **A 复现门**（进入 B 前落盘）：P0 复算原残差、分组 J 与方向；按原顺序检查全步、半步、四分之一步，记录投影数、分块范数、总范数和规则 2。全步投影 18 槽后复现 PF。规则 2 首个接受点为 P¼。P¼ 核对该 1/4 投影点，重建生产 J 与方向，核对 `scan.json` 的 α=0.25 行、`next_dir["0.25"]` 及两条 journal 第 2 步阻尼前共同字段（merit、三块、方向、缩放范数、线性相对残差、观察槽 y/Δy）。两条轨迹第 2 步的接受步长、试探次数、投影数和实际位移已分叉，不要求相等，也不重跑 D1-b。PF 复现 0 零行、3 个精确零列与奇异，三个物理流量仍为正；禁止与 D1-a 第 3 步下溢点混用，禁止用数值秩代替精确零列。PF 预期奇异计为复现成功。
- **规则 2**：试探可行、总 merit 严格下降，且气、固、能各块范数增长 ≤ 当步入口总范数的 10%。主比较点是首个同时通过规则 2 的下降点；后续检查不合格也不另挑步长。P0 与 P¼ 的 L 路径须分别选中 1/4 与 1/2，且 P¼ 半步须复现三槽下溢；不符按复现偏差停机。
- **B2 稳定参照**：只用三档局部正向割线。两个相邻区间均有非零响应且差异 ≤ 5% 时，最细列作稳定参照。B0、B1 相对该参照的加权列误差 > 10% 或无稳定参照时，标记为割线或未决。禁止用大扰动得到非零列宣称恢复导数。
- **无约束方向**：有限，且行平衡相对残差 ≤ `1e-8`。G 须方向有限、满足下界、线性预测下降为正；仅因代价变化停止且最优性未达 `1e-10` 列为未决。
- **推荐门**：主比较点同时通过原试探门、气体非负、规则 2 和后继检查；实际 Φ 相对下降 ≥ 1%；后继方向在直接物理气体上允许至少 `2^{-30}` 的正步长。G 在当前和后继线性子问题均须求解成功、有限、满足约束且预测下降为正。P¼ 是主淘汰点，P0 是回归点，PF 不能单独放行。多个方向均通过时按 X、F、G 只选一个。不得以出口偏差选策略。

## 6. 计数、输出与停机

| 项 | 上限 |
|---|---|
| 数值诊断累计墙钟 | 45 min |
| 整阵雅可比构造 | 24 次（A 3 + B1 9 + C 后继 ≤ 12）。每套差分步长算一次；纯代数换元不计。B1 观察槽逐列抽查与 B2 局部探针只计残差 |
| 生产残差评价 | 6,000。向量化分组及退回逐列的每次 `evaluate_residual` 都计数 |
| 预计算 / 外层刷新 / 非线性多步回放 / 正式求解 | 各 0 |
| 全卡 Python 净增 | ≤ 800 行 |

原始输出只写新建 `.scratch/t51/{gate,a,b,c}/`。目录或关键文件已存在则拒绝覆盖。超额前停，保留部分结果。下列情况立即停，不作数值结论：A 复现失败、输入漂移、脚本异常、超预算、pytest 出现预授权例外以外的失败、需要改生产代码或越出任务卡。B/C 的预期奇异、不可行或候选未达标按观测交付，不把缺测计作失败。

阶段 A 通过后才允许 B；B 完成后才允许 C。不得从试探点再沿新方向迭代，不得评价后继方向上的试探。

## 7. C2 增补（2026-12-25 冻结，数值执行前）

基线提交 `ea6e120`。任务卡 `71bbe73` §5.4。不重跑 A/B/C，不覆盖 `.scratch/t51/{gate,a,b,c,rev}/` 与既有 `fuse.json`。独占 `.scratch/t51/c2/`。

计数起点取 `rev/final.json` 与 `fuse.json` 的较大账：整阵 24、残差 2,663、试探 227、线性求解 38、墙钟 222.954651458 s。

C2 输入哈希（执行前核对，漂移即停）：

| 文件 | SHA-256 |
|---|---|
| `.scratch/t51/a/anchors.npz` | `2a57943b991669e915cce5c7b4e024ef7bf4b34ad5bf30b16774e3e3f38e6325` |
| `.scratch/t51/b/P0.npz` | `9f13cd951fe86c8ec04623458b90699dbad4b38e2d368806a2ca1d37d2b19925` |
| `.scratch/t51/b/Pq.npz` | `9afd1898650ded7027a8c2ab197eae1f9152edd5b111e3096a0ed5043cd6ec01` |
| `.scratch/t51/c/Pq.json` | `1dd6a7b23fbb958f1102baa572b3571bb42fe62b11039e5d827bfc182cddb351` |
| `.scratch/t51/c/Pq_G.json` | `ae597eaac686df3a7e5e95a13b4ef3d47feb957e0251e266426da106051f1663` |
| `.scratch/t51/rev/c/P0.json` | `0c04db22a9da75f8f129e01e1f51f5e5097a075501063c4ea613f61857f41a42` |
| `.scratch/t51/rev/c/P0_G.json` | `4466eaf01173ff98d53bba7db56c6d44803764543ef4fd662cd48fb91235adf5` |
| `.scratch/t51/rev/final.json` | `9ced23869ba8678708b08d7a6193a170803493a0e09273ccd069da69a6cb2bf2` |
| `.scratch/t51/fuse.json` | `9d65c276e2d03957609ffd4684a3fcbce8f34092d06dd4098d4d52a9ff798e4d` |
| `reports/t51-near-zero-coordinates/evidence_manifest.json` | `7a3c791cec5af57eb58c2d1ce5d6d7576a2e6d8546674ba9993ed141f5ebe882` |首次 C 终账残差 1,909；修订起算 1,911。差额 2 次来自修订前对 P0 F 主点对数往返的只读核对，无法从首次进程账本逐条回放，保守沿用 1,911。C2 整阵上限 26：第 25 阵只用于 P¼ G 后继，第 26 阵只用于 P0 G 后继。

```bash
caffeinate -i .venv/bin/python reports/t51-near-zero-coordinates/selfcheck.py --c2
caffeinate -i .venv/bin/python -m pytest -q
caffeinate -i .venv/bin/python reports/t51-near-zero-coordinates/audit.py --c2
.venv/bin/python tools/check_citations.py
.venv/bin/python tools/drift_check.py
git diff --check origin/main...HEAD
```

历史命令 `selfcheck.py`、`audit.py`、`audit.py --revise` 保留。C2 只复用 A 锚点、B1 主矩阵与尺度、首次/修订版 C 记录。两个当前点先落盘，再按 u 重建后继矩阵。后继只解线性方向，不评价后继方向上的非线性试探。BVLS 仍为 `method="bvls", tol=1e-10, max_iter=None`。SciPy 1.10.1 的 `compute_kkt_optimality` 对自由列取 `|g_i|`，对活动界列取 `g_i * on_bound`；本卡另按自由列 `|g_i|`、下界列 `max(0,-g_i)` 复算，并与返回的 `optimality` 对照。`status=2` 只表示相对代价变化小于 `tol`，返回值不含末次代价变化的正负。
