# 针对 Codex 独立审稿报告的修订记录与核验说明

- **修订日期**：2026-12-09（多轮累进修订记录：第 1–6 节为首轮修订历史快照，第 7 节为 Step 5c 整合历史快照，**第 8 节为面向 Codex Round-2 审稿意见的当前最终修订状态**）
- **历史首轮基线**：Git HEAD `2758a7dc7d487c8186702c418a1c3e2bd7d3a877` → Round-2 审稿基线 `e928c09`（`kp-st15-global`）
- **审稿依据**：Round-1 [Independent_PreSubmission_Review_Codex.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Independent_PreSubmission_Review_Codex.md)；Round-2 [Independent_PreSubmission_Review_Codex_Round2.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Independent_PreSubmission_Review_Codex_Round2.md)
- **历史节状态说明**：第 1–7 节完整保留为当时阶段的真实操作审计快照（当时未提交/未推送）；第 8 节记录经作者明确指令完成全部 Round-2 修订、作者/基金更新并推送至 `origin/main` 的最新状态，两份 Codex 独立审阅报告均保持原样未修改。

---

## 1. 实际加载的技能与工作边界

本轮实际读取并应用了以下 7 项技能：
1. `receiving-code-review`（逐条独立复算并核验审稿意见，不机械接受）
2. `paper-polish`（证据强度校准、去夸大与 AI 腔、保持作者原意）
3. `pre-submission-reviewer`（按 CRITICAL / MAJOR / MINOR 优先级收敛逻辑与写作缺陷）
4. `figure-designer`（图型与数据匹配、面板标识、可读性审计）
5. `scientific-visualization`（如实编码、区分一般建议与期刊硬要求、Type 42 PDF 矢量字体嵌入与导出元数据核查；工具来源声明：Kassis et al., *Scientific Agent Skills*, 2026, arXiv:2609.00065，未加入论文正文文献）
6. `docx`（Word 重建、XML 零泄漏检查及通过 Microsoft Word COM 导出 PDF 并渲染抽检页面）
7. `verification-before-completion`（全部宣称均有当轮真实运行命令输出与目视检查支持）

**严格遵守的科学/安全边界**：
- 未新做、未修理、未优化任何定向病原体供体筛选、序列比对、功能定位或结构分析，也未补充其操作细节；对超证据的适应性、趋同与重组因果表述仅做**删除或降级**。
- Fig. 3d 仅执行中性图型标题/图注纠错与字体排版优化，未重跑任何序列比对或供体分析。
- 对作者贡献/单位/经费/利益冲突/推荐审稿人邮箱等未知事实**不编造**，统一留作明确的 `[Author confirmation required]` 待作者确认项。

---

## 2. 独立复算关键数字（逐项核对原始产物）

| 核查项目 | 原稿错误/争议值 | 本轮独立复算结果 | 原始证据文件 |
|---|---|---|---|
| **C2 全量洲际迁移总数 (`ALL_ST15`)** | 166 次；亚洲 60.2% (100/166)、欧洲 22.3% (37/166) | 合计 **156** 次：亚洲 **100/156 (64.1%)**、欧洲 **37/156 (23.7%)**、美洲 **15/156 (9.6%)**、大洋洲 **4/156 (2.6%)**、非洲 **0/156 (0.0%)**；流入：欧洲 52 (33.3%)、美洲 49 (31.4%)、亚洲 24 (15.4%)、大洋洲 24 (15.4%)、非洲 7 (4.5%) | [step4a_mugration_region_transitions.tsv](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step4a_mugration_region_transitions.tsv) |
| **C1 TreeTime 定年对比 (`n=859` vs `n=857`)** | 宣称“1.4–2.5 年内极度稳健” | 原运行（`--aln`）：速率 `4.802e-07` subs/site/yr（`2.57 SNPs/genome/yr`），全局根 `897.04`，`KL19_all` size = `150` (`F1=0.9051`)；敏感性运行（剔除 2 挪威株**且去掉 `--aln`**）：速率 **`9.118e-05`** subs/site/yr（`487.969 SNPs/genome/yr`，**189.88 倍偏移**），全局根 `556.03`，`KL19_all` size = `129` (`F1=0.9802`)，另检出 26 个时钟离群株；**两次运行全部 clade 95% CI 均为 `null`**，全局 $R^2$ 均为 `0.09` | [step5b_treetime_mugration_sensitivity.json](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5b_treetime_mugration_sensitivity.json)、[step5b_run_log.txt](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5b_run_log.txt) |
| **M5 两套抽样 Mugration (`n=857` 树，各 20 重复)** | 仅突出三洲 `n=150` 结论，四洲仅报欧洲 | **三洲 `n=150` (`501` 株/次)**：总转换 `116.5±4.6`，欧洲 `44.9%±18.8%` (中位 48.7%, IQR 31.6–61.9%, 范围 9.3–70.8%)，亚洲 `40.0%±19.8%` (中位 36.3%, 范围 14.2–81.4%)，美洲 `9.1%±2.2%`；**四洲 `n=35` (`147` 株/次)**：总转换 `59.4±3.5`，欧洲 `58.9%±22.9%`，亚洲 **`18.2%±13.6%`**，美洲 `14.8%±17.4%`；`KL19_Clade2` 仅 **10/20** 重复保留有效投票（Asia 7/10, Europe 3/10）；仅 `ST15-KL112` 在两套设计中均 17/20 投向欧洲 | [step5b_treetime_mugration_sensitivity.json](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5b_treetime_mugration_sensitivity.json) |
| **C3 `pSGH10` (231.6 kb) 覆盖统计** | 称“普遍趋同删除 ~105–125 kb” | 30 株 `iuc+` 抽样代表中，27 株 `iuc 1` 覆盖范围 **37.4–60.2%**（总中位 **51.2%**，即总体约 110–115 kb 未比对；`KL10` 51.7%、`KL112` 50.6%、`KL19-iuc1` 52.3%、`KL24` 50.3%）；其中 `105–125 kb` 为 **~20 kb 坐标区间**（含 `fecAR/iroBCDN/peg-344/rmpA/rmpADC`），并非 105–125 kb 删除长度 | [step4b_summary.json](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step4b_summary.json) |
| **M4 ChromoPainter 面板构成** | 称“balanced 245-genome panel” | 实际 7 组并不等量：`KL24`=55, `KL112`=55, `KL19_Clade1`=55, `KL10`=35, `KL19_Clade2`=21, `KL28`=12, `KL48`=12（共 245 株），首行 `#Cfactor 0`（unlinked Stage-1） | [step4c_finestructure_panel.tsv](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step4c_finestructure_panel.tsv)、[step4c_finestructure_chunkcounts.tsv](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step4c_finestructure_chunkcounts.tsv) |
| **额外发现：Fig. 6B 最早 Clade 2 菌株 & 12 项 Fisher BH-FDR** | Fig. 6B 误标 `2007, Turkey/Asia`；仅报 raw *P* | 实际最早 `KL19-Clade 2` 菌株为 **`SAMEA2273724`（2007 年，英国 `GB`，Europe）**，2013 年才出现土耳其株；全部 12 项 Fisher 检验在 12 次 BH-FDR 校正后均满足 ***q* ≤ 0.022**（`repB(R1701)` *P*=0.022, *q*=0.022；其余 11 项 *q* ≤ 1.9×10⁻⁴）；AMR 负荷 Mann–Whitney 为名义 *P* = 0.0476 | [step2c_kl19_clade_assignments.tsv](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step2c_kl19_clade_assignments.tsv) |
| **额外发现：2 株挪威闭合质粒耐药基因核实** | 笼统称两条质粒均含 `blaCTX-M-15`/`blaSHV-5` | `SAMEA5063300` (`NZ_CP034054.1`, 299.2 kb) 实际含 `aac(3)-IIa` + `blaTEM-1B`（`blaCTX-M-15` 在另条 89.7 kb 质粒上）；`SAMEA5063299` (`NZ_CP034046.1`, 345.8 kb) 含 `blaCTX-M-15` + `aac(3)-IIa` 等；正文已改为精确逐质粒表述 | [step3b_complete_plasmids_catalog.tsv](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step3b_complete_plasmids_catalog.tsv) |

---

## 3. 逐条审稿意见修订状态表

### 3.1 CRITICAL（3 项）

| 编号 | 问题概要 | 处理状态 | 具体修订措施与位置 |
|---|---|---|---|
| **C1** | TreeTime 定年稳健性断言缺乏支持（两变量混杂、189.88× 速率偏移、CI 全为 null、`KL19_all` 节点规模改变） | **已改（措辞降级与透明披露）**；**待额外分析验证**（如需恢复稳健性结论，须在 HPC 上重跑带 `--aln` 的受控对照及真实 95% CI） | 全面撤下 Abstract、Results、Discussion、Table 1、Fig. 7b、Table S7a 与 Cover Letter 中“tight”“robust within 1.4–2.5 years”“1988–1993 radiation window”等确定断言；明确标注 `n=859` 日期为无 95% CI 的探索性点估计（$R^2=0.09$），并清晰区分 5 个派生 K-locus 分支与 `KL19` 两个嵌套子支；在 Results、Discussion、Methods 与 `Table_S7a` 中透明披露 `n=857` 去 `--aln` 运行导致的 189.88 倍速率尺度偏移与 `KL19_all` 150→129 变化，明确该对比不能证明定年稳健。 |
| **C2** | 全量洲际迁移总数写 166 与 TSV/矩阵合计 156 不符，多个百分比错误 | **已改** | 全面统一为 **156**（亚洲 **100/156 = 64.1%**、欧洲 **37/156 = 23.7%**、美洲 **15/156 = 9.6%**、大洋洲 **4/156 = 2.6%**、非洲 0%），同步更新正文、Discussion、Fig. 7c 绘图脚本（改为动态 `tmat.sum()` 计算，不再硬编码）、Fig. 7c 图注、`Table_S7a_Sensitivity_Summary`、`Contents` 与 Cover Letter，同时将 “unsampled exports” 改为 “unsubsampled (full-dataset) model-inferred transitions”。 |
| **C3** | 核心机制断言超出现有观察证据（普遍趋同删除、适合度/接合收益、完整 BREX、把 20 kb 区间混写成删除长度） | **已改** | 删除“universally coupled”“intact BREX phage-defense island”及适合度/接合效率已证实的表述；明确区分观测结果（30 株抽样 `iuc+` 中 27 株 `iuc 1` 的 37.4–60.2% 参考比对覆盖与 `105–125 kb` ~20 kb 未比对区间；`KL24` 富集 4 个 `brxA/B/C/L` Panaroo 簇）与文献推导假说；明确说明草图未比对不等同物理缺失断点，且不能区分多次独立删除与已删减质粒跨亚系传播；修正 “on circular chromosomes” 为 “on closed circular plasmids”。 |

### 3.2 MAJOR（8 项）

| 编号 | 问题概要 | 处理状态 | 具体修订措施与位置 |
|---|---|---|---|
| **M1** | 采样代表性（“unbiased”“globally representative”）与亚系下载覆盖不均 | **已改** | 全部替换为 “geographically broad, deduplicated public-database cohort”；在 Results、Discussion 与 Limitations 明确说明 BioSample 去重不消除患者/暴发/项目聚类，公共库计数不代表真实全球流行率，并完整列出各亚系 NCBI 下载覆盖率（76.7%–100.0%）。 |
| **M2** | `ST15-KL24` 祖先极性过度确定化 | **已改** | 在 Results、Discussion、Methods、Table 1 及 Fig. 2a 中明确树根依据（1997 `SAMN22024781` 参考定根 / TreeTime 最小二乘定根）及极性解释对定根的依赖；统一改为 “basal, paraphyletic distribution”，明确现存 `KL24` 菌株并非直接祖先。 |
| **M3** | Panaroo `--merge_paralogs` 簇语义、克隆结构非独立与 $\gamma$ 比较局限 | **已改** | 全文与 Fig. 4 区分 Panaroo gene clusters 与单拷贝功能基因；在 Results、Methods、Discussion 与 Table 1 脚注中明确说明 Fisher/$\chi^2$/Kruskal–Wallis 与 BH-FDR 仅量化样本内谱系关联，未校正系统发育非独立性或项目/暴发混杂；说明 $\gamma$ 比较受亚系样本量（*n*=67–286）与时空跨度影响，20 次排列反映顺序方差而非独立生物重复，并解释 ≥99% 核心曲线因离散 $\lceil 0.99 n \rceil$ 阈值出现的阶跃。 |
| **M4** | Stage-1 ChromoPainter 矩阵边界与非等量 245 株面板 | **已改** | 明确写出 245 株面板的 7 组实际不等量构成（55/55/55/35/21/12/12）；将 Fig. 7a 与正文定位严格收束为描述性 Stage-1 unlinked SNP sharing（`#Cfactor 0`），透明说明 Stage-2 `chromocombine`/MCMC 未完成且未生成 fineSTRUCTURE 种群树，不再称其“独立验证祖先或分化时间”。 |
| **M5** | 两套抽样 Mugration 未对称报告与“传播引擎/净输入”过强表述 | **已改** | 对称报告三洲 `n=150` 与四洲 `n=35` 两套设计（均基于 `n=857` 剪枝树）的均值、SD、中位数、IQR、极值及各分支投票数，明确标注四洲 `KL19-Clade 2` 仅 10/20 重复有有效投票，说明重采样投票不是后验概率；全面撤下 “dual Eurasian dissemination engine”“drive global spread”“proven origin” 等表述，改为模型推断的“reconstructed continental state transitions”，明确其高度依赖抽样设计。 |
| **M6** | Fig. 3 比较范围（14/33 非 ST15 ST）、坐标系统混淆与 Panel D 图型不符 | **已改（严格遵守不重跑序列/供体分析边界）** | 正文、Methods 与 Fig. 3 图注清晰区分 33 个非 ST15 ST 普查覆盖与实际比对的 14 个非 ST15 ST（19 个低株数 ST 未比对、不能排除）；厘清两套参考坐标系（Fig. 2c 为 `SAMN22024781` 5.35 Mb `1,721–1,919 kb`；Fig. 3 为 `SAMN16770105` 5.38 Mb，定量指标在 `1,659–1,866 kb` [207 kb，≥90% 覆盖核心 156,931 bp]，视觉低 SNP 槽谷至 `1,920 kb` [~261 kb]）；撤下 “identical ~261 kb”；将 Fig. 3d 标题与图注中性更正为“最佳代表株重组区 SNP 密度水平柱图（叠加独立 ML 树超支成员与 UFBoot 标注）”。 |
| **M7** | 作者单位/贡献缺失（Yin Huang）、Cover Letter 邮箱占位与 Zenodo 占位 | **部分已改 / 待作者确认** | 未编造任何未知信息：在 Markdown 正稿、Word 主稿与 Cover Letter 中均对 `Yin Huang` 单位与贡献、4 项基金资助机构全称与本稿适用性、以及 9 位作者对本稿的独立审批/利益冲突声明标注清晰的 `[Author confirmation required]`；将 Zenodo 占位改为诚实的“计划录用后归档（尚未铸造 DOI）”；删除 Cover Letter 中 4 处裸露的 `[insert institutional email]` 占位符，改为注明审稿人邮箱在投稿系统表单中填写。 |
| **M8** | Methods 细节（无 `+ASC`、软件构建号/数据库日期）、Ref 1 语义与期刊要求核查 | **部分已改 / 待作者与 HPC 核实** | Methods 明确披露 IQ-TREE2 `GTR+G` 运行于 Gubbins 多态位点且未启用 `+ASC`；列出仓库 `envs/*.yml` 中的版本约束并显式标注精确 HPC `conda list` 构建号与 `abricate --list` 数据库日期待作者导出补充；区分两处不同的 `n=857`（严格精确 ST15 子集 vs TreeTime 剔除 2 挪威株子集）；Introduction 修正 Ref 1 表述为 “global bacterial-infection mortality and antimicrobial resistance [1,2]”；通过联网检索核查了 *Nature Communications* Article 常规结构指南（见第 5 节核验边界，提示仍须在上传当日对照官网原文页复核）。 |

### 3.3 MINOR（4 项）与七张主图逐图修订

| 编号 / 图号 | 处理状态 | 具体修改摘要 |
|---|---|---|
| **N1** 括号与长句 | **已改** | 补齐 Results L92/93 全部未闭合括号（自动化脚本核实全文未闭合括号数 = `0`），拆分过载长句，正文总词数由 5,455 词精炼至 **4,803 词**（Abstract **146 词**，Title **13 词**，Methods **1,313 词**）。 |
| **N2** 术语误用 | **已改** | 修正 “circular chromosomes” → “closed circular plasmids”；“unsampled exports” → “unsubsampled (full-dataset) model-inferred transitions”。 |
| **N3** 夸大修辞 | **已改** | 移除 `razor-sharp`、`cleanly`、`faithfully conserving`、`explosive`、`universally`、`engine`、`unbiased`、`globally representative` 等过度强化词汇。 |
| **N4** 面板大小写与图文统一 | **已改** | 全部 7 张主图面板字母统一改为**小写粗体 `a, b, c, d`**，与图注 100% 一致；全部 7 个绘图脚本开启 `pdf.fonttype = 42` 嵌入可编辑 TrueType 字体，并缩小画布/放大字号以改善最终页面可读性。 |
| **Fig. 1** | **已改** | 面板 b 标题与图注明示 `≤2005` 合并档与 `2006–2023` 年度柱；面板 c 图注修正为堆叠条图（不再称 pairing matrix）；字号增大、移除冗余大总标题。 |
| **Fig. 2** | **已改** | 面板 a 补齐全部 4 条色轨完整图例（`K-locus`、`O-locus`、`Region`、`CPase`），标签 `ancestral` 改为 `basal/paraphyletic`，x 轴明示为过滤多态位点替换率及 99.3 百分位显示截断；面板 c 移除感叹号；图注补充定根方式与 PCA 归档路径。 |
| **Fig. 3** | **已改（仅中性标签/排版）** | 面板 d 标题与图注中性修正为最佳代表株 SNP 密度柱图并标注独立 ML 树超支成员；面板 a/b 明确 14/33 非 ST15 ST 比较范围；面板 c 标注截顶（30/kb）及 `0 = 0 SNPs or unaligned`，图注明示与 Fig. 2c 的坐标系差异。 |
| **Fig. 4** | **已改** | 面板 a 注明 20 次排列均值（未绘离散度），图注解释 ≥99% 核心曲线离散阶跃；面板 c/d 改称 `gene clusters` 并提示完整注释见 `Table S4`。 |
| **Fig. 5** | **已改** | 面板 c 标题 `ICEKp Speciation` 改为 `ICEKp allele distribution & virulence-locus truncation`；面板 d 改称 `plasmid replicon markers` 并于图注注明不直接证明物理连锁；图注补充箱线须定义（1.5×IQR）。 |
| **Fig. 6** | **已改** | 面板 a 标明 `top 10 of 15 countries`；面板 b 将 `emerged 2012` 改为 `first sampled 2012`，并修正最早 Clade 2 标注为 **`2007, UK`**（原稿误标 Turkey/Asia）；面板 c 明确 raw *P* 且全部 12 项 BH-FDR *q* ≤ 0.022；面板 d 标题中性化并标明名义 *P* = 0.048。 |
| **Fig. 7** | **已改** | 面板 a 改为描述性 `Stage-1 ChromoPainter unlinked SNP sharing`；面板 b 改为探索性点估计图并去除确定性阴影与未证实单洲标签，加注 `R² = 0.09; node 95% CIs unavailable`；面板 c 修正为动态合计 **`156`** 与 **`AS 64.1%, EU 23.7%`**，不再在原始热图标题中混入平衡抽样数字；面板 d 改为 `Reference alignment coverage`，去除了 `CONVERGENT DELETION` 过度断言；整体大幅放大字号并扩宽子图间距。 |

---

## 4. 本轮同步更新的产物清单（可点击）

- **修订后 Markdown 主稿**：[ST15_Full_Manuscript_Draft.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/ST15_Full_Manuscript_Draft.md)
- **重建并抽检渲染的 Word 主稿（4.48 MB，27 页，含连续行号、Table 1、7 张内嵌主图）**：[ST15_Global_Manuscript_Submission.docx](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/ST15_Global_Manuscript_Submission.docx)
- **修订后 Cover Letter（Markdown & Word，2 页）**：[Cover_Letter_Nature_Communications.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Cover_Letter_Nature_Communications.md)、[Cover_Letter_Nature_Communications.docx](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Cover_Letter_Nature_Communications.docx)
- **同步重建的多工作表补表（10 Sheets，427.4 KB）**：[Supplementary_Data_1.xlsx](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Supplementary_Data_1.xlsx)
- **全部 7 张更新主图（PNG + Type 42 矢量 PDF）**：
  - [Fig1_ST15_global_clonal_geography.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig1_ST15_global_clonal_geography.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig1_ST15_global_clonal_geography.pdf)
  - [Fig2_ST15_phylogeny_recombination_pca.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig2_ST15_phylogeny_recombination_pca.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig2_ST15_phylogeny_recombination_pca.pdf)
  - [Fig3_ST15_KL19_recomb_haplotype_comparison.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig3_ST15_KL19_recomb_haplotype_comparison.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig3_ST15_KL19_recomb_haplotype_comparison.pdf)
  - [Fig4_ST15_pangenome_and_enrichment.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig4_ST15_pangenome_and_enrichment.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig4_ST15_pangenome_and_enrichment.pdf)
  - [Fig5_ST15_amr_virulence_plasmid_divergence.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig5_ST15_amr_virulence_plasmid_divergence.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig5_ST15_amr_virulence_plasmid_divergence.pdf)
  - [Fig6_ST15_KL19_clade1_vs_clade2.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig6_ST15_KL19_clade1_vs_clade2.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig6_ST15_KL19_clade1_vs_clade2.pdf)
  - [Fig7_ST15_coancestry_dating_dissemination_plasmid.png](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig7_ST15_coancestry_dating_dissemination_plasmid.png) / [PDF](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/figures/Fig7_ST15_coancestry_dating_dissemination_plasmid.pdf)
- **更新后的绘图与构建脚本**：`scripts/plot_fig1..6*.py`、`scripts/plot_figS1_kl19_recomb_comparative.py`、`scripts/build_submission_docx.py`、`scripts/build_supplementary_data_xlsx.py`

---

## 5. 实际执行的验证命令与核验边界

### 5.1 已通过的自动化与目视验证
1. **原始数据复算**：使用 `phage-plasmid\.venv\Scripts\python.exe` 运行临时核验脚本 `audit_numbers.py`，复核 `step4a_mugration_region_transitions.tsv`（156）、`step5b_treetime_mugration_sensitivity.json`（189.88× 速率比与两套抽样完整统计）、`step4b_summary.json`（27 株 `iuc 1` 覆盖）、`step4c_finestructure_panel.tsv`（245 株分组）、`step2c_kl19_clade_assignments.tsv`（2007 UK 与 12 项 BH-FDR *q*）与 `step3b_complete_plasmids_catalog.tsv`。
2. **正文格式与引文审计**（`audit_manuscript.py`）：Title 13 词、Abstract 146 词、Main Text 4,803 词、Methods 1,313 词；53/53 参考文献首次出现顺序严格 `1→53`；未闭合括号 = `0`；旧错误数字（166 转换 / 60.2% 亚洲 / 22.3% 欧洲 / 1.4–2.5）与旧禁词（`circular chromosomes` / `unsampled exports` / `insert institutional email` / `universally coupled` / `intact BREX` / `dissemination engine`）全部清零。
3. **7 张主图重绘与逐张目视复核**：全部 7 个脚本返回 `exit 0`，逐张打开全部 7 张 300-DPI PNG 目视复查，修复了初绘中发现的 Fig. 2 图例间距、Fig. 6c 图例压字与 Fig. 7 面板间距 3 处微重叠后二次目视通过。
4. **Word / Excel / PDF 综合验证**（`verify_deliverables.py`）：
   - `ST15_Global_Manuscript_Submission.docx`：305 非空段落、1 表、7 内嵌图、1 连续行号节点、**0 处 Markdown/LaTeX 泄漏**、0 处旧错误残留；
   - `Cover_Letter_Nature_Communications.docx`：22 非空段落、**0 处格式泄漏**、0 处旧错误残留；
   - `Supplementary_Data_1.xlsx`：10 工作表完整，`Table_S7a` 确认包含 `9.118e-05`、`189.88x`、`Not estimated (null)`、`64.1% (100/156)`、`23.7% (37/156)`、`9.6% (15/156)`、`10/20`，无 `60.2%`/`22.3%`/`9.0%` 残留；
   - 7 份矢量 PDF 均经 PyMuPDF 确认 1 页且嵌入可编辑 TrueType 子集字体（`Type0 / DejaVuSans`）。
5. **Word 真实页面渲染抽检**：通过本机 Microsoft Word COM（`WINWORD.EXE`）导出临时 PDF（正稿 27 页，Cover Letter 2 页）并用 PyMuPDF 渲染抽检首页（第 1 页）、Table 1（第 19 页）、Fig. 2（第 21 页）、Fig. 7（第 26 页）与 Cover Letter 第 1 页，确认 7 张主图与其图注全部同页排布（第 20–26 页每页 1 图 + 完整图注），并发现并修正了 Table 1 中 `Basal/paraphyletic` 跨行断词问题。

### 5.2 未完成或不能据此认证的核验边界
- **未逐页目视检查全部 27 页 Word 渲染图**（仅抽检首页、Table 1、Fig. 2、Fig. 7 与 Cover Letter 第 1 页，并对第 20–26 页用 PyMuPDF 程序确认每页图注与图片同页）。
- **未执行色觉障碍模拟（protanopia/deuteranopia）**，且未逐对象检查 PDF 内所有矢量路径可编辑性。
- **未连接 HPC 核查精确软件构建号与 Abricate 数据库快照日期**（仅核对了仓库 `envs/*.yml` 约束），亦未在 HPC 重跑带 `--aln` 的受控 TreeTime 定年对比或带 `+ASC` 的 IQ-TREE2。
- **未逐篇核验 53 篇参考文献的实时 DOI 解析与原文逐句支持度**（本轮仅修正了 Codex 明确指出的 Ref 1 概念不匹配问题）。
- **期刊要求核查边界**：本轮通过 `search_web` 检索到的 *Nature Communications* 指南摘要大多来自第三方整理站点（显示 Article 常规为 Title ≤15 词、Abstract ≤200 词、Main Text ~5,000 词、≤10 display items、~70 文献，初投格式较灵活），但未直接抓取到 `nature.com/ncomms/submit/how-to-submit` 官方原文最新网页文本，故不能将上述数字认证为投稿当日官方硬性条款，上传前请作者亲自核对官网页面及 *Nature Portfolio Reporting Summary* / *Source Data* 要求。

---

## 6. 仍限制直接首投 *Nature Communications* 的实质性问题

尽管本轮已清除所有算术矛盾、混杂宣称、过强因果表述与主要图文缺陷，稿件在**正式上传前仍有 4 项实质门槛需要作者决策或补齐**：
1. **待作者确认的行政与伦理署名信息（阻塞提交）**：补齐 `Yin Huang` 的单位编号与 CRediT 贡献；确认 4 项基金编号（`YFYPY202413`、`GJJ2400132`、`20252BAC200441`、`20232BBG70020`）对应的官方英文资助机构全称及在本 ST15 稿件中的适用性；确认全部 9 位作者对本稿的独立审批与无利益冲突声明；并在投稿系统中填入推荐审稿人经核实的机构邮箱。
2. **HPC 软件版本/数据库日期与受控定年复核（影响方法学可审阅性）**：建议在 HPC 导出一份 `conda list` 与 `abricate --list` 填入 Methods；若希望在正文保留具有置信区间的分歧时间结论，须在同一对齐模式（`--aln`）下重跑受控 TreeTime（或 BEAST）并获得真实 95% CI（否则保持当前“探索性点估计”克制写法即可）。
3. **纯公共数据观察研究的定位与创新度权衡**：撤除未获支持的机制断言后，本文的核心贡献更诚实地聚焦于全球 ST15 公共基因组队列的亚系结构、移动元件分层与模型敏感性揭示；审稿人仍可能评估其是否达到 *Nature Communications* 的机制深度阈值，建议作者结合自身发表节奏评估是否先按当前诚实版本冲刺 *Nature Communications*（同时准备好转投 *Genome Medicine* / *Microbial Genomics* / *Communications Biology* 的预案）。
4. **参考文献逐篇原文复核与 Source Data / Reporting Summary 准备**：上传前请作者核验 53 篇引文的 DOI 与原文对应关系，并按 *Nature Communications* 系统提示准备 *Reporting Summary* 与各图 Source Data 文件。

---

## 7. 第二轮补充修订与 HPC Step 5c 实跑整合记录（2026-12-09）

针对作者在首轮核对后提出的 4 项进一步要求，两项 Step 5c 脚本已于 `hpc-lkc-bi1` 上独立实跑完成并拉回仓库（commit `88c19a3`），本轮已将经逐行核验的实测硬数据完整同步至正文、Fig. 7、Table 1、Cover Letter 与 `Supplementary_Data_1.xlsx`（本地稿件与图件改动仍**未提交未推送**，原 Step 4a/4c/5b 原始结果与审阅报告全部保留）：

### 7.1 两项 HPC Step 5c 实跑结果与逐项核验（已完成实跑并入稿）
1. **TreeTime 同模式不带 `--aln` 配对重跑（`n = 859` vs `n = 857`，[step5c_treetime_paired_noaln.json](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5c_treetime_paired_noaln.json)）**：
   - **严格配对设置**：两组均使用同一原始树 `step2c_st15_ml_recomb_free.nwk`（IQ-TREE v3.1.4 `GTR+G`，`26,942` 个过滤多态位点、`0` 恒定位点、无 `+ASC`）、相同日期与统一参数（`--sequence-length 26942 --reroot least-squares --clock-filter 3 --covariation --confidence`），唯一预设差异为剔除 2 株挪威长枝离群株（`SAMEA113605413`、`SAMEA8948247`）。
   - **实测结果**：
     - 速率完全一致：`9.977×10⁻⁵`（`n=859`）vs `1.001×10⁻⁴`（`n=857`）subs/poly-site/yr（比值 **`1.003×`**，等价 `2.69` vs `2.70` SNPs/genome/yr 或 `5.02×10⁻⁷` vs `5.04×10⁻⁷` ref-chr subs/bp/yr），彻底消除此前 Step 5b 的 189.88× 模式混杂偏差。
     - 全树 `R² = 0.12`（两组一致），`--clock-filter 3` 均标记相同 54 株离群株；全部 7 个分支节点均获得真实 95% CI 且两组差异仅 **`0.05–0.08` 年**：`ST15-KL112` `1988.7 (1987.7–1991.4)`、`ST15-KL19` `1989.1 (1987.6–1992.0)`、`KL19-Clade 1` `1990.6 (1989.1–1993.3)`、`KL19-Clade 2` `1990.9 (1989.2–1993.6)`、`ST15-KL48` `1991.0 (1989.0–1993.4)`、`ST15-KL10` `1994.2 (1992.7–1996.5)`、`ST15-KL28` 核心 23 株分支（`F1=0.979`）`2000.7 (1998.3–2003.4)`（单株离群使 24 株 strict MRCA 上移至 569 株内节点 `1984.2`）。
     - **诚实保留探索性定年边界**：因全树 `R² = 0.12` 依然偏弱、深根落在 ~672 CE（589–755 CE）且 SNP-only 树未启用 `+ASC`，正文与图注仍明确将绝对年代限定为探索性估计。
     - **配对后隔离地理 Mugration**：基于配对无 `--aln` 的 `n = 859` 定年树重跑地理模型得到 **149 次洲际状态转换**（Asia `81` [54.4%]、Europe `48` [32.2%]、Americas `17` [11.4%]、Oceania `3` [2.0%]、Africa `0`），已同步更新至 Fig. 7c 并在正文与 `Table S7a` 中与归档的 Step 4a `--aln` 结果（156 次：Asia 64.1%、Europe 23.7%）及 40 次等量抽样结果隔离对照。
2. **完整四阶段 linked 单倍体 `fineSTRUCTURE v4.1.1`（`PathB_linked_k10`，[step5c_fs_verification_status.tsv](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5c_fs_verification_status.tsv)）**：
   - 从旧日志 `st15_fs_linked_hap.stage2combine.log` 证实原 Step 4c 因默认 `-s2chunksperregion 100` 在 0.0535-Morgan 细菌染色体上产出了 `c value 0`。
   - 隔离重跑 `PathB_linked_k10`（`-ploidy 1 -s2chunksperregion 10`，**零手工编造 Cfactor**）四阶段全通（`PASS_ALL_STAGES`）：`chromocombine` 经验估计出 **`Cfactor = 0.028364`**（`> 0`），完成 2 条独立 50,000 步 Stage-3 MCMC 链与 25,000 步 Stage-4 MergeTree（[step5c_fs_linked_k10_tree.xml](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5c_fs_linked_k10_tree.xml)）。
   - 共祖先矩阵（245×245）亚系内 vs 亚系间富集 **`87.3×`（行归一化）/ `16.7×`（原始 chunkcounts）**；MergeTree 划分 **`K = 103`** 个群体，其中 **`101/103`（98.1%）为 100% 亚系纯群体**（覆盖 `238/245` [97.1%] 菌株），已同步更新至 Fig. 7a、Abstract、Results、Methods 与 `Table S7a`。（注：同脚本 Path A unlinked 在 Stage 2 亦估计出 `c = 0.026833`，但因终端短暂重复启动发生 `stage3` 目录冲突未完成 Stage 3/4；Path B 独立干净跑完四阶段。）
3. **HPC 精确软件构建号导出（补齐 Codex M8 大部分内容）**：
   - 从 [step5c_hpc_env_versions.txt](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5c_hpc_env_versions.txt) 精确补齐 Methods：`Kleborate v3.3.0b2`、`Kaptive v3.3.2`、`Abricate v1.4.0`（`resfinder` 3,206 条 / `vfdb` 4,592 条 / `plasmidfinder` 488 条，数据库日期均为 `2026-Dec-8`，经 `conda activate kp_abricate && abricate --list` 实测导出）、`Snippy v3.1`、`BWA v0.7.17`、`PLINK v1.90b7.7`、`Gubbins v3.5`、`IQ-TREE v3.1.4`、`snp-dists v1.2.0`、`Prokka v1.15.6`、`Panaroo v1.8.1`、`TreeTime v0.12.1`、`fineSTRUCTURE v4.1.1`（Codex M8 软件与数据库版本核实已全部闭环）。

### 7.2 Yin Huang 合作角色同步（已完成，严格遵守边界）
- 按作者确认（“Yin Huang 与 TianYu Zou 一样的角色，他们是合作的”），已在 [ST15_Full_Manuscript_Draft.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/ST15_Full_Manuscript_Draft.md) 与重建后的 [ST15_Global_Manuscript_Submission.docx](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/ST15_Global_Manuscript_Submission.docx) 的 `Author contributions` 中补充：`Yin Huang: data curation, formal analysis, software, visualization, writing – review & editing.`（与 `TianYu Zou` 完全一致）。
- **严格未越界**：未自动照抄 `TianYu Zou` 的单位编号（`1,3`），首页保留 `Yin Huang` 单位待确认标记，未将其列为共同第一作者，未推断其他未说明角色；[Cover_Letter_Nature_Communications.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Cover_Letter_Nature_Communications.md) 与 `.docx` 同步更新为仅待确认 Yin Huang 单位及全员审批。

### 7.3 七张主图非分析性统一视觉体系重构与验证（已完成素材重绘；不担保投稿审美通过）
- 新建共享样式模块 [plot_style_ncomms.py](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/scripts/plot_style_ncomms.py) 并重构全部 7 个绘图脚本（`Fig. 1–7`）：
  - **统一版式规范**：全套统一 `Arial` 无衬线字体与 `pdf.fonttype = 42` 嵌入（经 PyMuPDF 逐份核实全部 7 份 PDF 均仅嵌入 `ArialMT / Arial-BoldMT [Type0]`，零缺失字形告警）、统一画布宽度（`11.3–12.5 in`，300 DPI PNG 尺寸约 `3395–3741 × 2637–3078 px`）、统一独立粗体小写面板角标 `a–d`、统一 `0.8 pt` 坐标轴与柔和网格、热图统一白色单元格分隔线、同类变量（K 型、O 型、大洲、碳青霉烯酶）全套严格同色。
  - **敏感面板边界**：Fig. 3 与 Fig. 7d 仅作中性排版、配色与字体统一，未扩展或加强定向供体筛选、毒力工程或功能关联呈现，未重跑序列比对或覆盖 `results/summary/` 下任何原始汇总文件（已通过 `git diff --stat results/summary/` 确认 0 改动）。
  - **实际检查发现并修复**：目视全检 7 张重绘 PNG 后，修复了 Fig. 7b 的两个 Arial 缺失字形（`↳`、`⁻⁷`）、Fig. 6a 无序 `set` 导致的末位国家随机与 `PT/TH` 缩写（改为确定性排序并补全英文国名），以及 Fig. 2d `K/O locus` 标签与虚线轻微相接；重建 Word 主稿（4.49 MB，0 格式泄漏，7 张内嵌图尺寸 `6.45 × 4.64–5.68 in`）与 Cover Letter（40.0 KB），并用 PyMuPDF 对全部 7 份矢量 PDF 按 `6.45 in` 最终版心宽度（150 DPI）渲染抽检了最密集图件（Fig. 2、Fig. 7）的矢量清晰度与可读性（注：本轮 Word COM 自动转 PDF 进程因早先任务取消遗留的后台锁出现阻塞，已清理残留进程，未在本轮重新执行 Word COM 全页导出）。
- **留交复核**：本轮未执行 `git commit / git push`，所有既有审阅报告与原始数据原封保留，待 Codex 独立复核（且不自行宣称通过或担保期刊接收/审美达标）。

---

## 8. Codex Round-2 独立审阅定向修订与作者/基金更新记录（2026-12-09，当前最新状态）

基于 Codex Round-2 审稿报告 [Independent_PreSubmission_Review_Codex_Round2.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Independent_PreSubmission_Review_Codex_Round2.md)（评审对象 `e928c09`），以及作者于本轮补充确认的 HPC 精确构建号、作者署名与 4 项官方英文基金名称，已一次性完成全部 **5 项 MAJOR（R2-M1–R2-M5）**、全部 **MINOR** 与元数据同步：

### 8.1 Codex Round-2 全部 5 项 MAJOR 闭环状态

| 编号 | Round-2 审稿问题 | 处理状态 | 核验后的具体修订措施 |
|---|---|---|---|
| **R2-M1** | `fineSTRUCTURE` (`PathB_linked_k10`) 低 `c` 告警（`c = 0.028364 < 0.1`）、`max 1500` 近似树告警、未验证跨链 MCMC 收敛与高度碎分群（`K = 103` 中含 39 单株/27 双株/21 三株簇）未披露 | **已完全闭环** | 在 Abstract、Results、Discussion、Methods、Fig. 7a 标注/图注、Cover Letter 与 `Table_S7a` 中全面透明披露：`c = 0.028364`（低于经验 `0.1–2` 告警区间）、Stage-4 MergeTree `max 1500` 近似组合截断告警、未开展双链 Gelman–Rubin/共现矩阵跨链收敛检验，以及 `K = 103` 的细粒度结构（39 单株、27 双株、21 三株簇；`238/245 [97.1%]` 菌株落入 100% 亚系纯簇），将全套结果严格定性为 **exploratory linked-haploid clustering**，移除“independently corroborated / complete verification”式强背书。 |
| **R2-M2** | Discussion L115 仍写“all 81 `iuc+` isolates consistently lacked canonical hypermucoviscosity loci (`iroBCDN`, `rmpA`/`rmpA2`)”，被全队列 `step2b_kleborate_unified.tsv` 反驳 | **已完全闭环** | 依据 `step2b_kleborate_unified.tsv` 实测数据精确修正：全队列 81 株 `iuc+` 菌株中极少携带完整经典高黏液位点（仅 `1/81` 检出 `iro 1`、`2/81` 检出部分 `rmp 1; KpVP-1 (partial)`、`8/81` 检出无截断标记的 `rmpA2_9`，而 `rmpA2` 截断广泛存在，如 `ST15-KL10` 35/67 [52.2%]），清晰区分全队列 81 株 `iuc+` 统计与 30 株抽样 `pSGH10` 比对中 27/27 株 `iuc 1` 基因组在 `105–125 kb` 区段一致未比对的观测。 |
| **R2-M3** | 7 张主图缩至 180 mm 最终版心宽度后，最小有效字号仅 `4.10–4.86 pt` | **已完全闭环** | 统一调高 `plot_style_ncomms.py` 与全部 7 个绘图脚本字号并微调画布宽度与留白，同步修复目视发现的 Fig. 2 轨道标题/CPase 图例间距、Fig. 3c 覆盖区标头间距、Fig. 6b 2018 柱文字重叠与 Fig. 7b tMRCA 年份贴边问题；经 PyMuPDF 对全部 7 份矢量 PDF 实测，缩放至 **180 mm（510.24 pt）** 宽度后最小有效字号全部达 **`5.62–5.98 pt`**（Fig. 1 `5.75 pt`、Fig. 2 `5.71 pt`、Fig. 3 `5.66 pt`、Fig. 4 `5.81 pt`、Fig. 5 `5.93 pt`、Fig. 6 `5.62 pt`、Fig. 7 `5.98 pt`），全部嵌入可编辑 `ArialMT / Arial-BoldMT [Type0]` 字体，7 张 300-DPI PNG 均已逐张二次目视复核无重叠。 |
| **R2-M4** | 40 次亚抽样 Mugration（三洲 `n=150` 与四洲 `n=35`）实际运行在旧归档 Step 5b `n=857` 树上，而非新配对 Step 5c `n=857` 树 | **已完全闭环** | 在 Results、Discussion、Methods、Fig. 7c 图注、Cover Letter 与 `Table_S7a` / `Contents` 中全部显式标注这 40 次均衡抽样重复源自**归档的 Step 5b `n = 857` 定年树（早期无 `--aln` 尺度）**，未在 Step 5c `n = 857` 树上重跑，与 Step 5c 配对全量树（149 次）及 Step 4a 归档 `--aln` 树（156 次）清晰隔离。 |
| **R2-M5** | Fig. 3c `1 kb` 滑窗图视觉上未区分 0 SNP 对齐窗与未比对覆盖缺口 | **已完全闭环** | 严格在不重跑序列比对、不伪造逐 kb 覆盖标记的前提下，依据 `step5_candidate_metrics.tsv` 实测半区覆盖指标在 Fig. 3c 中叠加透明分区阴影与标头：上游半区 `1,659–1,762.5 kb`（匹配 ST 覆盖 `100%`）、下游半区 `1,762.5–1,866 kb`（因闭合参考 `SAMN16770105` 含 ~50 kb 特有插入导致匹配 ST 覆盖 `51.7–52.9%` 的斜线阴影区）及 `1,920 kb` 虚线视觉尾界，并在坐标轴、图注与正文中明确将全部 SNP 密度统计严格限定于已比对区域。 |

### 8.2 Codex Round-2 MINOR 项与 HPC 软件构建号闭环
- **精确 HPC 构建号补齐**：依据作者在 `hpc-lkc-bi1` 实测回传的 `conda-meta` 与 `--version` 输出，已在 [step5c_hpc_env_versions.txt](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/results/summary/step5c_hpc_env_versions.txt) 与 Methods 中补齐 **`MUMmer4 v4.0.0beta2`**（`kp_snippy/conda-meta: mummer4-4.0.0beta2-pl5.22.0_1.json`）与 **`FastTree v2.2.0` Double precision**（`kp_gubbins/conda-meta: fasttree-2.2.0-h7b50bb2_1.json`）；全部主流程软件与数据库构建号均已闭环。
- **其余全部 MINOR 修正**：全稿统一 `IQ-TREE v3.1.4`（清除残留 `IQ-TREE2` 写法）；Abstract 95 株比较明确写清含 8 株 `ST15-KL19` 与 1 株 `ST15-KL24` 对照；对 `F1 < 1` 的近纯亚系（`KL112` 0.988、`KL19` 0.980、`KL28` 0.979）与严格单系（`KL10` 1.000）采用精确区分措辞；明确 `Δ ≤ 0.08 yr` 对应 7 个 best-F1 节点（`ST15-KL28` 全 24 株 strict MRCA 在 569 株内节点上差 `0.10 yr`）；Fig. 5c/6b/6c 标题与图注进一步中性化；本文件顶部补齐清晰的分轮时间线标记。

### 8.3 作者署名、单位与 4 项官方英文基金名称同步（按作者指令更新）
- **10 位作者与通信/第一作者调整**：`Ping Li (1,2)` 调整为**唯一第一作者**（移除原 `†` 共同第一作者标记）；在 `Pengxiang Gao` 之前新增 **`Wei Dai (6)`**（单位 6：`Center for Promotion of Culture Development, Chinese Academy of Social Sciences, China.`）；`Yin Huang` 单位确认为 **`1,3`**（与 `TianYu Zou` 相同）；**`Yanghua Xiao (1,2,*)`** 与 **`Tianxin Xiang (2,5,*)`** 设为共同通信作者，**`Pengxiang Gao (1,2)`** 调整为普通作者。
- **4 项官方英文基金全称**：已按作者提供原文同步至 Markdown 正稿、Word 主稿及 Cover Letter：`Science and Technology Research Project of the Jiangxi Provincial Department of Education (Grant No. GJJ2400132)`、`Youth Talent Scientific Research Cultivation Fund of the First Affiliated Hospital of Nanchang University (Grant No. YFYPY202413)`、`Natural Science Foundation of Jiangxi Province (Grant No. 20252BAC200441)`、`Provincial Key Laboratory Development Program of Jiangxi (Grant No. 20232BBG70020)`。
- **未编造的剩余待作者确认项（仅 3 项行政信息）**：(1) `Yanghua Xiao` 通信邮箱（当前标 `[email pending author confirmation]`）；(2) `Wei Dai` 的具体 CRediT 贡献角色（当前标 `[CRediT role pending author confirmation]`）；(3) 10 位作者的最终署名顺序确认（特别是 `Yanghua Xiao*` 置第 9 位作共同通信作者）及全员独立审阅批准与利益冲突确认。
