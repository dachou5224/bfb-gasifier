# Hamel 算例数据来源复核

2026-12-03；任务分支 `task/hamel-case-provenance-audit`。使用本地新安装的 `scientific-dataset-curator` 与 `hamel-source-check`。本报告不是模型验收结论，也不是原文独立转录的审查批准。

## 已核对的原文与结果

逐页查看 PDF 72、73、74、76、77、79、81 的页面图像，以 `refs/hamel/index.json` 定位，重新录入表 7.1–7.4 所有 **29 个工况**：HTW 3、VTT 加压 15、VTT 常压 5、WSV400 6。复核正文给出的装置尺寸和设计处理量。表 7.2 跨页续表、燃料分析合并单元格均按实际列归属展开。

共形成 **574 个字段**：552 个非空值有逐字段原文摘录、原 PDF 路径、PDF 页、印刷页、半页、表行与工况列／正文定位；22 个表内短横保留为 null。每个表字段同时保留原始数值、原始单位、目标单位、换算式和基准。空气流量保留标准体积的性质，不擅自换算为 mol/s；装置设计容量不充当工况给料量。原始 PDF、页面图像和 OCR 文本有 SHA256 清单。

对 `data/validation_cases.json` 的 15 个 CASE 下全部叶子，以及 `data/cases/vtt_pressurized.json`、`data/cases/wsv400.json` 的全部 `value` 字段建立了 **2272 项账目**。数组逐元素登记。未涵盖旧文件顶层的说明／装置目录元数据，也未重审 `data/digitized/` 已有数字化工作。

| 旧字段状态 | 数量 | 含义 |
|---|---:|---|
| consistent | 437 | 与本次原页转录或明确单位换算数值一致；不表示旧字段全部语义、派生依据获批 |
| conflict | 25 | 原页数值与旧值不一致 |
| adr_override | 2 | WSV400 F 氧含量，现用值来自既有 ADR，区别于印刷值 |
| source_dash | 20 | 旧值为数值，原表为短横；不统一判为零 |
| missing_or_placeholder | 232 | 旧值为空或占位符 |
| unverified | 954 | 尚无本次逐字段原页数值核对，主要是旧出口、曲线、计算量与粒径等 |
| text_not_rechecked | 486 | 旧字符串、注释、解释、标签等未逐项复核 |
| decision_not_rechecked | 62 | 既有 ADR／解释性选择，本次不重新裁定 |
| cited_not_rechecked | 54 | 引用文献补充值，本次没有以原文重新核对 |

**未核实并不等于错误，也不等于原文未提供。** 这是来源覆盖清单，不能把这些项纳入“原文已证实”的集合。本次完成的是表格／正文尺寸的原页核对与旧字段的完整登记，尚未完成旧文件全部科学内容的核验。

## 发现的数值不一致

机器可读逐项路径、旧值、SI 值和原页定位见 `conflicts.json`。旧文件保持原样，未自动写回模型或验收数据。

| 旧文件工况／字段 | 旧值 | 原页值 | 证据 |
|---|---|---|---|
| VTT 加压 13 水分 | 16.0% | 16.1% | 表 7.2 续表，PDF 77 左／S.134，第13列 |
| VTT 常压 D/E 灰分 | 4.3% | 5.2% | 表 7.3，PDF 79 右／S.139，A–E 合并单元格 |
| VTT 常压 D/E C、H、O（干基） | 54.5、5.6、33.6% | 54.3、5.7、33.1% | 同上；旧值误用了加压泥炭分析 |
| VTT 常压 D/E `height_m` | 3.5 m | 总装置高度 3.65 m | §7.1.4，PDF 79 右／S.139；字段口径仍须明确 |
| VTT 常压 D/E 床径 | 0.15 m | 0.158 m | 同上，Bild 7.11 |
| WSV400 B–E 水分 | 25.8% | 25.82% | 表 7.4，PDF 81 右／S.143；属于精度损失，区别于批次错配 |
| WSV400 B–E 灰分／挥发分 | 0.23／93.05% | 6.34／93.62% | 同表；旧值误用了 F 批次 |

WSV400 F 的 O 原文印刷 **4.16%**，`validation_cases.json` 与模型输入文件采用 **41.6%**，依据 ADR 0003。两项标记为 `adr_override`，不把既有裁定当成转录错误，也不以质量和自行改写原文。

## 必须保留的来源与语义限制

- 表 7.1 表题将 Berrenrath／Wesseling 名称倒置；§7.1.2、Bild 7.2–7.6 支持工况 1–2 为 Wesseling，3 为 Berrenrath。表题冲突原样记录，未修改索引或裁定新 ADR。
- HTW 表 7.1 没有蒸汽绝对流量和各层气化剂分配。旧文件的计算流量不是直接测量；本次未重新验证其计算链。
- §7.1.1（PDF 72 左／S.124）定义归一高度包含床、自由空间、连接管和旋风。不能把图上 ξ 直接乘裸反应器高度当喷口实测位置。Wesseling 的 14.5 m 只到旋风连接管起点。
- Bild 7.4（PDF 74 右／S.129）模拟温度峰约在 ξ=0.4，旧数组和文字解释放在 ξ=0.6；这是一项图像目视发现，**没有生成经标定的新曲线或不确定度**，所有旧剖面与出口读数继续为待重读，不进入通过项。
- VTT 加压装置的 800 mm 二次风高度不能从常压装置移用；原页在常压 §7.1.4 明确给 800 mm，加压 §7.1.3 只给出床上自由空间进气。旧加压位置字段未核实。
- VTT 3.5 m 是 Gesamtanlagenhöhe，模型的有效筒体高度涉及既有 ADR，不能只以数值相同签发物理口径一致。
- WSV400 空气经过可电预热的两路管线，§7.1.5 没给 293 K。旧环境温度、床高、粒径、散热比例等不能当作本次确认的原文输入。
- 本次没有打开外部补充文献逐页重核，没有替代 ADR 的有效性审查。`cited_not_rechecked`／`decision_not_rechecked` 的来源声明保留供后续审查。

## 数据包与复现

同目录文件：

- `hamel_records.jsonl`、`hamel_records.json`：本篇论文逐字段原文证据及 SI 数据；JSON 供直接浏览，JSONL 供 skill 校验。
- `legacy_field_audit.jsonl`：旧字段逐项账目，含旧值、核对状态、对应原文证据。
- `conflicts.json`：25 项冲突与 2 项既有 ADR 取值差异，附字段路径、单位归一结果和原页定位。
- `unverified.json`：全部缺失／短横／待核实项，不静默丢弃。
- `verification.json`：skill 的证据文字匹配完整结果；`schema.json` 为规则，`manifest.json` 为输入哈希，`summary.json` 为统计。

**版权存放边界**：按 CHARTER §11，包含连续原文摘录的数据包和验证详情只在本地保存，由本目录 `.gitignore` 排除；提交生成入口、schema、哈希、统计、本报告和去除引文的冲突定位表。未提交 PDF、原页图像或逐页全文。完整证据已落盘，并非交付后再补。

在项目根目录执行：

```sh
python3 reports/hamel-case-provenance/build.py
python3 .agents/skills/scientific-dataset-curator/scripts/verify_provenance.py reports/hamel-case-provenance/hamel_records.jsonl --root . --output reports/hamel-case-provenance/verification.json
```

2026-12-03 检查：552 个非空字段文字匹配，22 个空字段如实记为 missing_value；`passed=true`，共574项。**检查器不验证数值转录、换算、表列归属或科学含义**；数值依据为本会话对原页图像的查看，仍待独立审查。未运行物理模型或改变任何验收目标。

附加检查通过：29 个工况键唯一且各组数量正确；每条记录 data／provenance／fields 键集合一致；全部原页文件存在；关键转录值与输入 SHA256 一致；重复生成结果逐字节一致；`data/` 无改动。未新增物理参数，未运行模型测试。`drift_check.py --base origin/main --today 2026-12-03 --json` 报告工作树不干净与既有 skill 副本不一致；开工前未跟踪文件按用户授权保留，未混入本任务提交。
