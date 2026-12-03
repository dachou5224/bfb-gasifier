# Hamel 算例逐字段来源复核

| 字段 | 内容 |
|---|---|
| 执行者 | Codex（目标所有者 2026-12-03 直接委派） |
| 审查方 | 总司令：数据整理；原文转录须另由独立会话审查 |
| 分支 | `task/hamel-case-provenance-audit` |
| 范围 | 既有 HTW、VTT 加压／常压、WSV400 算例 JSON 的来源审计 |

## 目标与交付

复核表 7.1–7.4 与装置正文，保留字段级原值、单位、换算和原页定位；逐项列出旧 JSON 一致项、冲突项、缺失与未核实项。交付于 `reports/hamel-case-provenance/`。模型参数与验收目标不自动写回，不运行求解，不引入外部文献。现有引用文献补充字段及 ADR 解释性选择单独标识，不冒充 Hamel 直接给值。

## 原文答卷与验证

见 `refs/hamel/answers/hamel-case-provenance-audit.md`。数值均看页面图像，OCR 仅作可机检证据定位。脚本只生成审计数据，不实现物理模型。运行新安装 skill 的 `verify_provenance.py`；检查跨页表 7.2、合并单元格归属和全量旧字段覆盖。生成入口 `reports/hamel-case-provenance/build.py` 保留以便复现。

## 边界

不裁定原文冲突；图上旧读数缺少逐点标定时列入待重读，不签发通过。用户允许保留原有未跟踪文件，任务仅提交自身产物。
