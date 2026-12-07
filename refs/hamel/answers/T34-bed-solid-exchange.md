# T34 原文答卷：床内双向固体交换

| 项 | 内容 |
|---|---|
| 任务卡 | T34（`docs/tasks/T34-bed-solid-exchange.md`） |
| 执行者 | cursor |
| 会话 | 本卡执行的新会话。从 `origin/main` `66f199d` 切出 `task/T34-bed-solid-exchange`。该提交含 PR #186（T33 交付 `e5fe8f1`）与 PR #187（本任务卡，复审 `0555669`）。不是独立转录 |
| 日期 | 2026-12-07 |
| 审查方 | 总司令（CHARTER §4.4、§8）。审查通过前不写 `replay.py`，不跑 1×、2×、4× |
| 本卡做什么 | 核对床内相邻格固体流在 Hamel 原文和 ADR 0009 里分别写到哪里。不改 `hamel/`、`data/`、ADR、求解配置，不新选闭合，不跑耦合求解 |

页面图像在主工作树 `refs/hamel/pages/`。文本层只用于定位。式子、数值和下面引用的德文短语已对照页面图像。导航用已审答卷 T12、T13 与 ADR 0009，不把它们当成原文。未打开归档代码，未用现行实现反推原文。

已读原页：

- PDF 16 左／S. 12：预计算叙述里点名向上、向下的气体与固体流。
- PDF 20 右／S. 21：第 3 章起段，同一句点名。
- PDF 21 右／S. 23：§3.1.2，上升气泡与颗粒纵向混合。
- PDF 6 左／S. VIII：\(f_w\)、\(F_0\)、\(F_{0,w}\) 的符号。
- PDF 9 左／S. XIV：\(\zeta_w\) 的符号。
- PDF 28 左至右／S. 36–37：§3.2.1，式 (3.49)–(3.55)，其中式 (3.54)。
- PDF 29 右／S. 39：\(f_w=0{,}25\)、\(\zeta_w=0{,}4\)，以及式 (3.64)。
- PDF 30 左／S. 40：式 (3.66)。

文本层检索 Nachlauf、Blasen-Wake、Wake-Mechanismus，命中只在 PDF 6、28、29、30。§3.1 的页面上没有尾涡固体质量流的计算式。

四件事的结论先写在这里，后面按问作答。

1. Hamel 没有给出床区相邻 cell 的 \(\dot M_{\mathrm{auf},i}\)、\(\dot M_{\mathrm{ab},i}\) 计算式。S. 12 与 S. 21 只点名由流动模型确定这两股流。式 (2.6) 把它们当作衡算项，不计算它们。
2. \(f_w=0{,}25\) 与 \(\zeta_w=0{,}4\) 写在床面抛出。式 (3.54) 是抛入自由空间的尾涡面通量，没有被写成床内格间流。
3. 现行床内上行是 ADR 0009 第 1 项已经接受的选择：式 (3.54) 去掉 \(\zeta_w\) 后的尾涡通量。本卡沿用，不把它写成 Hamel 已经印出的床内公式，也不替换这条闭合。第 1 关出口已经超出 CHARTER §2.2，复核条件已经触发；触发只说明要检查。
4. Wirsum 式 (5.30) 是砂／污泥分离模型里的砂尾涡体积流。只可作量级参照。本卡不采用，也不把「现行上行是它的约 1/2.4」写成偏差。

## 1. 床区相邻 cell 的 \(\dot M_{\mathrm{auf},i}\) 与 \(\dot M_{\mathrm{ab},i}\)

❓ **Q1 出处**：PDF 16 左／S. 12，预计算一段；PDF 20 右／S. 21，第 3 章起段；PDF 21 右／S. 23，§3.1.2。衡算符号 \(\dot m_{\mathrm{auf}}\)、\(\dot m_{\mathrm{ab}}\) 的位置沿用 T12：PDF 18 右／S. 17，式 (2.6)。本会话没有在这些页上找到相邻 cell 整体质量流的计算式。

❓ **Q2 变量与单位**：S. 12 与 S. 21 说的是 Gas- und Feststoffströme，没有在这两页给出符号、单位或按 cell 编号的公式。符号表里向上、向下的粒级流以 kg/s 列出（T12：PDF 7 左／S. X）。整体流 \(\dot M_{\mathrm{auf},i}\)、\(\dot M_{\mathrm{ab},i}\) 的计算式原文未印出，因此这里没有可换算的原文单位。

❓ **Q3 德文原句**：S. 12：„die auf- und abwärts gerichteten Gas- und Feststoffströme … berechnet wurden“。S. 21：„Es legt die auf- und abwärtsgerichteten Gas- und Feststoffströme … fest.“ S. 23：„Aufsteigende Blasen bewirken eine vertikale Durchmischung der Feststoffpartikel in der Wirbelschicht“.

❓ **Q4 上游依赖**：S. 12 把这两股流算在预计算的流动模型里，再据此把热解产物分到各 cell。S. 23 紧接着列出的四条是气体穿过床层的机制（可见气泡流、绕流、密相通过、悬浮相气体返混），不是固体质量流的公式。式 (2.6) 使用 \(\dot m_{\mathrm{auf}}\)、\(\dot m_{\mathrm{ab}}\)，不定义它们。

❓ **Q5 原文空白**：相邻 cell 的整体向上流、向下流怎么算，原文未说明。可选解释已由 ADR 0009 第 1、2 项裁定，本卡不重开，也不另列候选公式。S. 23 的「纵向混合」没有给出扩散系数或格间交换率。

❓ **Q6 与归档旧代码的差异**：未查看归档。现行实现见第 3 节，只作与 ADR 0009 的对应，不反推原文。

## 2. \(f_w=0{,}25\) 与 \(\zeta_w=0{,}4\)：式 (3.54) 的床面抛出

❓ **Q1 出处**：PDF 28 右／S. 37，§3.2.1，式 (3.54)。数值在 PDF 29 右／S. 39。符号：\(f_w\) 在 PDF 6 左／S. VIII；\(\zeta_w\) 在 PDF 9 左／S. XIV。同一节的式 (3.64)（S. 39）与式 (3.66)（PDF 30 左／S. 40）仍是床面抛出。

❓ **Q2 变量与单位**：对照图像，式 (3.54) 为

\[
F_{0,w}=\zeta_w\cdot f_w\cdot\varepsilon_b\cdot u_b\cdot\rho_P\cdot(1-\varepsilon_d)
\]

\(F_{0,w}\) 是面通量，符号表单位 kg/(m²·s)。\(f_w\)：尾涡体积占整颗气泡的份额，符号表单位栏为「-」，无量纲。\(\zeta_w\)：气泡破裂时从尾涡抛出的固体份额，符号表单位栏为「-」，无量纲。\(\varepsilon_b\)、\(\varepsilon_d\) 无量纲；\(u_b\) 为 m/s；\(\rho_P\) 为 kg/m³。乘积的量纲与 kg/(m²·s) 一致。S. 39 写 \(f_w=0{,}25\)，\(\zeta_w=0{,}4\)。S. 37 对 \(\zeta_w\) 写的是约 40 %（George und Grace 1981）。式 (3.66) 为 \(F_0=F_{0,r}+F_{0,w}\)，仍是床面总抛出。

❓ **Q3 德文原句**：式 (3.54) 的引导句：„Der flächen- und zeitbezogene Feststoffaustrag durch den Wake-Mechanismus“. 定义句：„Dabei ist \(\zeta_w\) der Anteil des im Blasen-Wake befindlichen Feststoffs, der in den Freiraum geschleudert wird.“ S. 39：„für den Volumenanteil des Blasen-Wakes an der Blase \(f_w=0{,}25\)“，以及 „40 % des sich im Blasen-Wake befindlichen Feststoffs … ausgeworfen werden \(\zeta_w=0{,}4\)“. 符号表：\(f_w\) 为 „Volumenanteil des Blasen-Wakes an der gesamten Blase“；\(\zeta_w\) 为 „Feststoffanteil im Blasen-wake der bei Blaseneruption ausgeworfen wird“.

❓ **Q4 上游依赖**：式 (3.54) 用床面的 \(\varepsilon_b\)、\(u_b\)、\(\varepsilon_d\) 与床料密度。节题是 „Berechnung des Feststoffaustrags in den Freiraum“。式 (3.64) 在同一 \(F_{0,w}\) 上再乘聚并概率，对象仍是抛入自由空间的尾涡固体。式 (3.66) 把顶盖与尾涡合成床面总抛出。这三处都没有 cell 下标，也没有写成相邻床格之间的 \(\dot M_{\mathrm{auf}}\)、\(\dot M_{\mathrm{ab}}\)。

❓ **Q5 原文空白**：原文没有把式 (3.54) 去掉 \(\zeta_w\) 之后用于床内格间界面。S. 39 还提到 Milioli und Foster（1995）用随 \(u_0/u_{mf}\) 上升的 \(\zeta_w f_w\) 去拟合抛出数据；那仍是床面抛出的拟合，不是床内格间流。床面抛出采用哪一式，已在 ADR 0016，本卡不重开。把去掉 \(\zeta_w\) 的尾涡通量用作床内上行，是 ADR 0009 第 1 项已经接受的解释性选择，不是本页印出的公式。

❓ **Q6 与归档旧代码的差异**：未查看归档。

## 3. 现行床内上行与 ADR 0009 第 1、2 项

这一节对照的是已经生效的 ADR 和现行调用，不是把现行代码读成 Hamel 原文。

ADR 0009 第 1 项：床区内部

\[
\dot M_{\mathrm{auf},i}=f_w\cdot\varepsilon_{b,i}\cdot u_{b,i}\cdot\rho_P\cdot(1-\varepsilon_{d,i})\cdot A_i
\]

\(f_w=0{,}25\)，不乘 \(\zeta_w\)。\(\varepsilon_b\)、\(u_b\)、\(\varepsilon_d\) 取 cell 上边界。最上一层床区 cell 的向上流另行取床面抛出 \(F_0\cdot A\)（式 3.66），不把第 1 项的尾涡通量套到床面上。

现行对应：

- `hamel/hydrodynamics/bed.py` 的 `F_W = 0.25`。`wake_solids_upflow` 计算 \(f_w\,\varepsilon_b\,u_b\,\rho_P\,(1-\varepsilon_d)\,A\)。函数说明写明不要用于床面，并标 `解释性选择：ADR 0009`，来源句指向式 (3.54)。
- `bed_profile` 只把下标 `[1:]` 送进 `wake_solids_upflow`。下标 0 是最上层。床内界面用的是这条尾涡通量，床面不走它。
- `bed_upflow` 的第 0 项由调用方传入。`precalc._precalculate` 传入的是 \((1-e_{\mathrm{direct}})\) 乘床面抛出质量流。抛出本身在 `ejection_flux` 里保留 \(\zeta_w f_w\)（ADR 0016，式 3.66）。直接回落不在本卡里改。

ADR 0009 第 2 项：向下流由整体固体稳态质量守恒自上而下确定，最底格 \(\dot M_{\mathrm{ab}}=0\) 是结构事实，残差只报告、不改写成 0。现行 `downward_mass_flow` 与 `bed_downflow` 按这一条递推。递推里的失重和随排灰离开的燃料是 ADR 0053 补进守恒的项，不改变第 1 项的上行定义。本卡不改这两条。

复核条件：ADR 0009 写明，第 1 关首次完整运行后，若碳转化率或气体组成与 Hamel 模拟值的偏差超出 CHARTER §2.2，先检查本 ADR 的闭合。T30 已登记整案不通过：\(X_C\)、CO₂、H₂、H₂O 不通过，\(\bar T_{\mathrm{FRB}}\) 与 CH₄ 为边界待定（`docs/STATUS.md` 工况指标与 T30 行）。这条条件已经触发。触发只说明要检查该闭合。它不授权更换闭合，也不授权把 \(m=2\) 或 \(m=4\) 收成模型设置。本卡的检查是冻结释放上的守恒扰动；扰动脚本等本答卷审查通过后再写。

❓ **Q5（本节）**：原文空白仍是第 1 节那一条。填补已经在 ADR 0009 第 1 项里，状态为已接受。本卡沿用，不新增、不替换。

## 4. Wirsum 式 (5.30)

❓ **Q1 出处**：Wirsum 式 (5.30)，T13 记在 PDF 52 右／S. 85，对象是 §5.6 的砂／污泥分离。Hamel 正文没有把该式印成床区相邻 cell 的质量流。本会话没有重开 Wirsum 原页；印刷形式与第二个 \(f_w\) 的删字以已审查的 T13 为准。

❓ **Q2 变量与单位**：T13 确认后的形式是

\[
W_1=0{,}67\,f_w\,(1-\varepsilon_{mf})\,(u_0-u_{mf})\,A
\]

\(W_1\) 是体积流，m³/s，不是 kg/s。它不带 cell 下标。第二个印刷 \(f_w\) 已由目标所有者 2026-10-16 判为笔误并删去。

❓ **Q3 德文原句**：T13 所引：„Feststoffvolumenstrom im Nachlauf der Blasen“，以及 \(W_1\) „nur aus jetsam-Material (Sand) besteht“.

❓ **Q4 上游依赖**：\(W_1\) 用尾涡份额、最小流化空隙率、表观气速与最小流化速度、截面积。它服务的是 Gibilaro–Rowe 分离里的砂浓度剖面。Hamel 表 2.2、式 (2.6)、§3.1、§3.2.1 都没有把 \(W_1\) 写成 \(\dot M_{\mathrm{auf},i}\)。

❓ **Q5 原文空白**：Hamel 没有引用式 (5.30) 作为床内格间流。ADR 0009 的不采用清单写明不采用 Wirsum 的 \(W_1\)、\(W_2\)。底稿里「现行上行约为按该式重算的 \(W_1\rho_P\) 的 1/2.4」只是量级参照。两式的气泡体积流和固体体积分数不是同一口径。本卡不采用式 (5.30)，也不把这个倍数写成模型偏差。

❓ **Q6 与归档旧代码的差异**：未查看归档。

## 本卡不更换闭合

Hamel 仍未给出床内 \(\dot M_{\mathrm{auf}}\)、\(\dot M_{\mathrm{ab}}\) 的计算式。更换床内闭合缺少这一独立依据。本答卷不提出候选公式。审查通过之后的 1×、2×、4× 只在现行 ADR 0009 第 1 项上做净流不变的扰动，床 0 上沿的抛出、直接回落和自由空间返料保持 1×。
