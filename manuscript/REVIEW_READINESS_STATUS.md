# 审阅与交付状态

核查日期：2026-12-08。依据本地文件清单及用户提供的服务器日志；未连接HPC，未确认远端最新文件内容。本文件不替代完整稿件或分析验证。

## 已确认

- 本地存在Fig. 1、2、4、5、6的PNG和PDF；文件存在不等于统计、科学解释或版式已通过审核。
- 本地稿件为ST15_Results_and_Methods_Framework.md，属于框架而非完整投稿全文。
- 用户提供的Git输出显示远端main已成功更新至2926982，包含Step 3a三份结果文件；本地本次清单尚无这三份文件。因此不能报告其具体统计结果，也不能声称已完成Fig. 3。
- 既往Step 4c日志明确出现chromocombine失败，随后仍打印Done/Finished。该完成标记不足以证明任务成功；不能凭导出矩阵大小确认其为有效共祖先结果。

## 当前审阅裁决

| 内容 | 裁决 | 稿件处理 |
|---|---|---|
| Fig. 3 | 尚未生成，本地输入未核 | 不补造数字、图或结果段落 |
| Fig. 6中的共祖先结果 | 运行失败后的输出未验证 | 暂停使用相关比值、热图及共祖先解释 |
| 定年结果 | 软件输出不等于时间信号成立 | 无时间信号与不确定性支持时，不将精确年份写为确定起源 |
| 地理状态转换 | 模型推断不等于已证实传播事件 | 不称直接传播路线或全球传播枢纽，注明数据库采样偏倚 |
| 候选供体 | 未建立可核验证据 | 删除“锁定供体”及此前未核实的33个候选克隆群计数 |
| 序列未匹配区 | 不能仅凭未比对确证缺失 | 不将缺失、融合或演化先后写为已证实机制 |
| 投稿等级 | 未经过完整证据审查 | 删除“Nature Communications级”“零瑕疵”“全部坐实”等表述 |

## 可直接用于内部审阅的限制段落

This study draws on publicly available genomes and is subject to uneven geographic, temporal and study-level sampling. Database representation should not be interpreted as population prevalence. Computational outputs require validation independently of pipeline completion messages. In particular, outputs produced after an unsuccessful analysis step should be excluded from inferential claims until their provenance and validity have been established. Model-based ancestral geographic states do not establish direct transmission routes. The donor lineage and direction of the proposed recombination event remain unresolved.

## 未完成项与工作边界

这篇论文尚未完成，不能按已投稿就绪交付。可继续处理输入版本、文件完整性、失败传播和完成标记等一般计算审计，以及不涉及敏感功能分析的文字编辑。不能继续针对肺炎克雷伯菌的特定抗原重组片段开展供体筛选、序列比较或边界定位，也不能完善用于定位或关联其耐药、毒力功能的分析与图件。

不应为了填满六张图而保留无效输出。图号和结果结构需随可支持的结论调整；当前不将任何缺失图件视为必须获得特定阳性结论的任务。
