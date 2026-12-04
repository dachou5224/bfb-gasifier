# 研究类 skills 的安装、凭据与使用边界

本文件记录本机研究类 skill 的落位方式与**在本仓库中的使用约束**。它不改变 CHARTER 的任何规定；与章程冲突时以章程为准（CHARTER 首段）。

## 1. 落位结构（本机环境）

三个目录共同构成同一套 skill 的三个视图，**内容只有一个来源**，靠符号链接保持一致：

| 目录 | 作用 | 本仓库内 |
|---|---|---|
| `.claude/skills/` | Claude 侧视图 | `hamel-source-check` 为**实体**（入库）；其余为指向 `.agents/skills/` 的符号链接 |
| `.agents/skills/` | Google 官方 skill 的安装位置 | 8 个研究类 skill 为**实体**（本机安装、不入库）；`hamel-source-check` 是指向 `.claude/skills/` 的符号链接 |
| `.cursor/skills/` | Cursor 侧视图 | 全部为符号链接，分别指向上述两处 |

`tools/drift_check.py` 的 `skill_mismatches()` 比较 `.claude/skills` 与 `.cursor/skills` 的同名 `SKILL.md`。三视图齐全时该检查通过。

**为什么符号链接而不是复制**：Google 官方 skill 的正文与脚本属其发布方（`metadata.publisher: google`），且会随版本更新；复制入库会造成版本漂移与版权问题。链接只在本机有效，未跟踪，不影响他人检出。

**重建链接（在新机器或 skill 重装后）**：假设 Google skill 已装入 `.agents/skills/`，则

```sh
for n in credentials gemini-interactions-api literature-search-arxiv literature-search-biorxiv \
         literature-search-europepmc literature-search-openalex \
         scientific-citation-checker scientific-dataset-curator uv; do
  ln -sfn "../../.agents/skills/$n" ".cursor/skills/$n"
  ln -sfn "../../.agents/skills/$n" ".claude/skills/$n"
done
```

`hamel-source-check` 例外：实体在 `.claude/skills/`，`.agents/skills/` 与 `.cursor/skills/` 指向它（方向相反）。重建后跑 §6 的自检确认。

## 2. Skill 清单

| Skill | 用途 | 需要凭据 |
|---|---|---|
| `gemini-interactions-api` | 调用 Gemini API：Deep Research 代理、Google Search 接地、后台长任务、结构化输出 | `GEMINI_API_KEY` |
| `literature-search-arxiv` | arXiv 检索与元数据／全文 | 无（公开 API，须遵守 1 次/3 秒） |
| `literature-search-biorxiv` | bioRxiv 检索 | 无 |
| `literature-search-europepmc` | Europe PMC 检索 | 无 |
| `literature-search-openalex` | OpenAlex 检索 | `OPENALEX_API_KEY` |
| `scientific-citation-checker` | 引用核对 | 无 |
| `scientific-dataset-curator` | 数据集整理与来源核验（#181 用过） | 无 |
| `credentials` | 凭据的安全读取协议（只验证存在，不打印取值） | — |
| `uv` | Python 脚本运行器（其余 skill 的前提） | — |

凭据写在仓库根目录 `.env`（**已 gitignore**）；模板见 `.env.example`。验证存在而不泄露取值：

```sh
grep -sq "^GEMINI_API_KEY=" .env && echo 有 || echo 无
```

## 3. 在本仓库中的使用边界（重要）

这些 skill 会**取回仓库外的文献与文本**，因此必须服从以下既有规定：

1. **CHARTER §11（原文与版权）**：论文 PDF、逐页图像、逐页全文只在本地保留。检索到的论文全文、`references/` 缓存、`scripts/` 输出**不得入库**，放入 `.scratch/`。
2. **CHARTER §4（来源层级）与 `hamel-source-check`**：检索和核验可以做。结果只是证据，写明作者、年份、式号或页码，以及 Hamel 是否引用了它。检索结果**不得**直接写进 `hamel/` 代码或 `data/`。采纳为模型依据时按来源分开：
   - Hamel 明确引用的子模型文献：可以使用，标注「Hamel 引用的 X（Hamel 式号／页码）」（§4.2）。
   - Hamel 未引用的文献：须目标所有者批准并登记 ADR（§4.3）。
   - 原文没有说明的取值、封闭关系或适用范围：如实写「原文未说明」，上报裁定；裁定结果登记 ADR，代码注释标为「解释性选择」（§4.5）。
   任务卡只记录检索证据和待裁定事项。批准与 ADR 仍按上面三条，任务卡不代替它们。涉及方程的任务卡仍须先交原文答卷（§4.4）。
3. **CHARTER §1 末段（禁止据验收量调参）**：不得用检索结果反推或挑选模型参数以改善验收指标。文献只用来**判断实现与原文是否相符**。
4. **CHARTER §2.2**：检索到的数值**不得**充当验收目标；目标值只能来自 `data/digitized/` 已登记的图。

## 4. 本关最值得用它的两个缺口

这两处都是「查原文／原始文献，不改模型」的性质：

| 缺口 | 出处 | 需要的文献 |
|---|---|---|
| R6／R7 的浓度基准（`mol/m³` 还是 `kmol/m³`） | T32 卡 P1；#178 §3.1 | **Jensen et al. (1995)**（R6 速率常数来源）、**de Souza-Santos (1989)**（R7） |
| Serio 与 Corella 的参数细节是否读全 | #179 | Serio et al. (1983, 1987)、Corella et al. (1991) 原表 |

若检索到单位或参数写法，先作为证据留下。要进入模型，按 §3 第 2 条：Hamel 已引用的标注引用位置；Hamel 未引用的须目标所有者批准并登记 ADR；原文空白须上报裁定并登记 ADR。这一步不改代码。

## 5. 运行隔离（不要污染求解环境）

### ⚠️ 硬性规定：在项目内调用 skill 脚本必须加 `--no-project`

项目根有 `pyproject.toml`（声明了 `streamlit`、`plotly` 等旧仪表盘依赖）。**在项目目录内直接 `uv run scripts/...`，uv 会把本仓库当成待构建的包，读取 `pyproject.toml`，并把依赖装进项目 `.venv`**——在 arm64 机器上会拉入 **x86_64 轮子**，导致 numpy/scipy 无法导入，求解环境当场损坏。

**正确写法**：

```sh
cd .agents/skills/literature-search-arxiv
uv run --no-project scripts/search_arxiv.py --query 'all:gasification' --max_results 5
```

`--no-project` 让 uv 忽略当前项目配置、使用独立缓存环境。**已实测（2026-12-04）**：加该参数后脚本正常返回结果，项目 `.venv` 未被改动。

### 事故记录与恢复（2026-12-04）

**经过**：在不加 `--no-project` 的情况下运行 `literature-search-openalex` 的脚本，uv 输出 `Building bfb-gasifier @ file:///…`，随后下载并安装了 `numpy 1.26.4`、`pandas 2.3.3`、`pyarrow`、`plotly`、`streamlit`、`pydeck` 到项目 `.venv`。结果 `import numpy` 抛 `incompatible architecture (have 'x86_64', need 'arm64')`，**求解环境不可用**。

**恢复步骤**（本次实际执行，已验证）：

```sh
.venv/bin/pip install --force-reinstall --no-deps --only-binary=:all: "numpy==1.23.5"
.venv/bin/pip install --force-reinstall --no-deps --only-binary=:all: "scipy==1.10.1"
.venv/bin/pip uninstall -y streamlit plotly pyarrow pydeck pandas
```

**恢复后的验证基线**：`arch arm64 / py 3.9.6 / numpy 1.23.5 / scipy 1.10.1`；`import hamel.solver.driver` 通过；`pytest` 为 **547 passed、1 failed**（失败项是既有问题 `test_hamel_source_index.py::test_cli_skip_render_does_not_rewrite_png`，与本次事故无关，历来如此）。

**判定依据**：恢复前该套件同样是 547 passed / 1 failed，故环境已回到事故前状态。

### 需要外部依赖时（如 Gemini 调用）

不要装进项目 `.venv`。用独立环境：

```sh
uv venv .scratch/research-venv --python 3.12
uv pip install --python .scratch/research-venv/bin/python -U google-genai

set -a; . ./.env; set +a
.scratch/research-venv/bin/python your_script.py
```

**本机实测（2026-12-04）**：CPython 3.12.14、**google-genai 3.7.0** 可 `import google.genai`；项目 `.venv` 未被改动。

**注意**：`genai.Client()` 在**构造时**就校验凭据——无 key 时直接抛 `ValueError: No API key was provided`，不会静默失败。

## 6. 环境自检

```sh
# 三视图一致性（应输出「skill 副本一致」）
.venv/bin/python tools/drift_check.py | rg skill

# 求解环境架构与版本（必须 arm64 / 3.9.6 / 1.23.5 / 1.10.1）
.venv/bin/python -c "import platform,numpy,scipy; \
  print(platform.machine(), platform.python_version(), numpy.__version__, scipy.__version__)"

# 项目 .venv 不应出现这些包（出现即说明被 uv run 污染）
ls .venv/lib/python3.9/site-packages/ | rg -i '^(streamlit|plotly|pyarrow|pydeck|pandas)'
```

**若最后一条有输出**：按 §5 的「事故记录与恢复」重装 numpy/scipy 并清除多余包，然后跑 `pytest` 确认回到 547 passed。
