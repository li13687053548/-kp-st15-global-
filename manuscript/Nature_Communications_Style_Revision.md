# *Nature Communications* 风格对照与稿件/七图修订记录

- **修订日期**：2026-12-09
- **修订基线**：Git HEAD `35c25ae`（`kp-st15-global`；本轮按要求**未执行** `git commit` / `git push`，既有审阅记录 `Independent_PreSubmission_Review_Codex.md`、`Independent_PreSubmission_Review_Codex_Round2.md` 与 `Revision_Response_To_Codex.md` 均原样保留，未安排 Codex 审稿）
- **实际加载的技能**：`using-superpowers`、`brainstorming`、`paper-polish`、`figure-designer`、`scientific-visualization`、`docx`、`verification-before-completion`
- **检索与查看方式说明**：本环境无交互式图形浏览器，采用 `search_web` 结合公开科研接口/开放获取直链（`nature.com` 官方指南页面/PDF、Europe PMC REST API 与 Springer Nature CC-BY 原图直链，未绕过任何访问限制或验证码）直接抓取原文与原图，并逐张目视检查 5 篇 2026 年已发表文章的高清原图与正文结构。

---

## 1. *Nature Communications* 官方指南与 5 篇 2026 近期范例对照证据

### 1.1 实查官方文件（2026-12-09 实时抓取验证）
1. **官方格式化指南 PDF**：[Nature Communications Guide to Formatting Articles](https://www.nature.com/documents/ncomms-formatting-instructions.pdf)（Rev. 2021-05-07，6 页）
2. **官方投稿简明指南 PDF**：[Brief Guide for Submission to Nature Communications](https://www.nature.com/documents/ncomms-submission-guide.pdf)（Rev. 2019-05-03，3 页）
3. **官方 Article 页面**：[Nature Communications — Article Content Type](https://www.nature.com/ncomms/submit/article) 与 [How to Submit](https://www.nature.com/ncomms/submit/how-to-submit)（注：`submission-guidelines` 返回 303 重定向循环，`nature-portfolio/for-authors/initial-submission` 与 `final-submission` 返回 404，核心条款均在前述 3 份可访问官方页面/PDF 中核验）

### 1.2 实查 5 篇 2026 年开放获取微生物群体基因组原始研究（均已实际查看正文结构与高清发表原图）

| 序号 | 文章标题 / 领域 | DOI（可点击） | 发表日期 | 实际目视检查原图 | 正文结构与列表实测 | 图内小标题观察 |
|---|---|---|---|---|---|---|
| **1** | *Genomic dissection of the clonal background and global dissemination of hypervirulent Klebsiella pneumoniae CG23-KL57 lineage*（Li et al.） | [10.1038/s41467-025-68184-4](https://doi.org/10.1038/s41467-025-68184-4) | 2026-01-08 | **Fig. 1** 原图（`media.springernature.com/full/.../41467_2025_68184_Fig1_HTML.png`） | Results 8 个信息性小节（`ul/ol = 0`）；Discussion 0 小节、`ul/ol = 0` | **无任何子图上方小标题**；仅含面板角标、轴标签与图例标题（`Continent`、`Count`） |
| **2** | *Preferred evolutionary routes of convergence in Klebsiella pneumoniae favor siderophore acquisition over hypervirulence*（Sapre et al.） | [10.1038/s41467-026-78501-0](https://doi.org/10.1038/s41467-026-78501-0) | 2026-10-21 | **Fig. 1** 原图（`41467_2026_78501_Fig1_HTML.png`） | Results 7 个信息性小节（`ul/ol = 0`）；Discussion 0 小节、`ul/ol = 0` | **无任何子图上方小标题**；仅含面板角标、坐标轴标签（`# Genomes`、`# Virulence Biomarkers`）、环轨标签与紧凑图例 |
| **3** | *Topology and evolution of global transcriptional regulatory networks across the Klebsiella pneumoniae pan-genome* | [10.1038/s41467-026-78154-z](https://doi.org/10.1038/s41467-026-78154-z) | 2026-10-22 | **Fig. 1** 原图（`41467_2026_78154_Fig1_HTML.png`） | Results 11 个信息性小节（`ul/ol = 0`）；Discussion 0 小节、`ul/ol = 0` | 面板 **a/b/c/e 无小标题**；仅在无独立轴标的并列分面 **d/f** 使用 1–3 词短功能标识（`Number of peaks`、`Peak width`、`Monomer`、`Dimer`） |
| **4** | *Global genomic surveillance uncovers emergence and spatiotemporal patterns of World Health Organization priority antibiotic resistance in invasive Salmonella* | [10.1038/s41467-026-76354-1](https://doi.org/10.1038/s41467-026-76354-1) | 2026-08-18 | **Fig. 1** 原图（`41467_2026_76354_Fig1_HTML.png`） | Results 7 个信息性小节（`ul/ol = 0`）；Intro/Discussion 0 小节、`ul/ol = 0` | 面板 **A/D/E–N 无小标题**；仅在轴结构完全相同的双柱图 **B/C** 顶栏标出短数据集区分标（`Public data (Total = 6,781)`） |
| **5** | *Whole-genome sequencing reveals inter-household networks of gut-colonising ESBL-producing Escherichia coli in two rural Malawian districts* | [10.1038/s41467-026-78449-1](https://doi.org/10.1038/s41467-026-78449-1) | 2026-10-14 | **Fig. 1** 原图（`41467_2026_78449_Fig1_HTML.png`） | Results 4 个信息性小节（`ul/ol = 0`）；Intro/Discussion 0 小节、`ul/ol = 0` | **无任何子图上方小标题**；仅含粗体小写 **a/b/c**、清晰坐标轴标签与右侧分类图例 |

### 1.3 区分“官方硬要求 / 已发表成品惯例 / 作者选择”
- **官方硬要求（修订/录用阶段严格执行，首投灵活）**：
  - 固定章节顺序（Title / Authors / Abstract / Introduction / Results / Discussion / Methods / Data Availability / Code Availability / References / Acknowledgements / Author Contributions / Competing Interests / Figures / Tables）；
  - Title ≤15 词、无标点；Abstract ≤150 词（Article 页放宽至 ≤200 词），末句以 `"Here, we show..."` / `"In this work..."` 引出并采用现在时；Introduction 与 Discussion **不得设小标题**；Results 与 Methods 设不编号的短小节标题（官方建议 ≤60 字符）；
  - 正文避免非技术性加粗/斜体/下划线，避免 `novel / unprecedented / extremely` 等夸大词；物种名与基因名用斜体；
  - 每张图配独立简短粗体总标题 + **<350 词**图注，按小写粗体 **a, b, c, d** 依次解释各面板，不用 “top/bottom/left/right” 指代面板；矢量文件可编辑文字（Arial/Helvetica），成图实际尺寸下最佳字号 **5–8 pt**（双栏满版宽度 ≤179–183 mm）。
- **已发表成品惯例（5/5 篇一致）**：
  - **图内不放句子式面板小标题**：凡描述“该面板展示什么”的标题文字均写入文末 Figure Legend 的 **a/b/c/d** 句中，图内仅保留坐标轴标签、色轨/图例标题，以及在无独立轴标时必需的 1–3 词功能识别短标；
  - **Results 与 Discussion 零项目符号/编号提纲（5/5 篇 `ul/ol = 0`）**：全部采用“论点驱动、证据紧随”的连贯学术段落，不使用 `1. / 2. / -` 列表或 `First, **加粗总起句**` 提纲式写法。
- **作者选择**：
  - 保留 7 张四面板 2×2 组合图结构与既有无障碍色盲友好配色体系；图注内将大 Excel 补表规范引用为 `Supplementary Data 1 Table S1–S7`；在首投 Word 中保持连续行号与单图单页+同页图注方便审稿人阅读。

---

## 2. 七张主图逐图决策与实测尺寸（移除冗余描述性小标题，保留功能性识读标识）

全部 7 个绘图脚本与共享样式模块 [plot_style_ncomms.py](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/scripts/plot_style_ncomms.py) 已更新并重绘（未重跑任何上游分析，未触碰原始汇总数据）：

| 图号 | 图内移除项（已完整纳入对应 Figure Legend） | 图内保留的功能性识读标识 | 实测 PDF 尺寸与有效最小字号 |
|---|---|---|---|
| **Fig. 1** | 移除 **a–d** 四条描述性面板小标题 | 保留大洲/年份/亚系/国家轴标、K/O 色图例、补充 `Collection year (1980–2005 binned as ≤2005)` 与 `K-locus sublineage (top 15 countries)` 清晰轴标 | `827.0 × 661.7 pt`；**180 mm = `5.74 pt`**；Word `6.45 in`（163.8 mm）= `5.22 pt` |
| **Fig. 2** | 移除 **a–d** 四条描述性面板小标题 | 保留 **a** 四条旋转色轨标题（`K-locus/O-locus/Region/CPase`）及紧凑图例、**c** 重组区框注、**d** `K/O locus` 虚线标与 `Gubbins recombination block coordinate` 轴标 | `821.6 × 670.2 pt`；**180 mm = `5.71 pt`**；Word `6.45 in` = `5.20 pt` |
| **Fig. 3** | *（仅作最低限度非实质版式清理，不增强供体/抗原转移呈现）* 移除 **a–d** 四条描述性面板小标题 | 保留 **c** 必需的覆盖分区功能标识（`1,659–1,763 (100% cov)`、`1,763–1,866 (52% cov gap)`、`1,920`）与全部中性轴标 | `828.0 × 693.2 pt`；**180 mm = `6.04 pt`**；Word `6.45 in` = `5.50 pt` |
| **Fig. 4** | 移除 **a–d** 四条描述性面板小标题 | **a** 图例标题补注 `Solid: pan-genome; dashed: ≥99% core`，保留 **b–d** 全部清晰轴标与分类图例 | `808.6 × 740.4 pt`；**180 mm = `5.81 pt`**；Word `6.45 in` = `5.28 pt` |
| **Fig. 5** | 移除 **a–d** 四条描述性面板小标题 | 保留 **a** Kruskal–Wallis 统计框、**b** `CPase+` 柱顶总值与图例、**c/d** 全部行标签与色条标签 | `843.5 × 623.0 pt`；**180 mm = `5.93 pt`**；Word `6.45 in` = `5.40 pt` |
| **Fig. 6** | 移除 **a–d** 四条描述性面板小标题 | 保留 **a** `top 10 of 15 countries` 轴标、**b** 最早 2007 UK 与 2015–2020 标注（无压柱）、**c** raw *P* 标注、**d** Mann–Whitney 框 | `814.8 × 623.4 pt`；**180 mm = `6.14 pt`**；Word `6.45 in` = `5.59 pt` |
| **Fig. 7** | *（d 仅作中性去标题清理）* 移除 **a–d** 四条描述性面板小标题；**a** 底注简化为一句探索性标识 `Exploratory fineSTRUCTURE v4.1.1 (n = 245; 87.3× within/between)` | 保留 **a** 亚系色条与旋转组标、**b** 95% CI 时间轴与探索性框注、**c** 来源/去向大洲轴标、**d** 中性参考位点覆盖标识（`sil/pco`、`iroBCDN/peg-344/rmpA`、`iuc`、`ter`） | `795.1 × 716.6 pt`；**180 mm = `6.29 pt`**；Word `6.45 in` = `5.72 pt` |

---

## 3. 正文结构、措辞与 R2-M1 / R2-M2 分层校准改动

同步修订了 [ST15_Full_Manuscript_Draft.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/ST15_Full_Manuscript_Draft.md)、[ST15_Global_Manuscript_Submission.docx](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/ST15_Global_Manuscript_Submission.docx)、[Cover_Letter_Nature_Communications.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Cover_Letter_Nature_Communications.md) 与 [Cover_Letter_Nature_Communications.docx](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/manuscript/Cover_Letter_Nature_Communications.docx)（作者名单、单位、4 项官方基金名称及 3 处待作者确认占位均未擅动）：

1. **消除 Results / Discussion 全部分点提纲与非技术加粗**：
   - 将 Results 中原有的 **5 处编号/项目符号列表**（四大亚系、五大派生分支、四大 Panaroo 富集谱、AMR/ICEKp/毒力/质粒四小点、`KL19-Clade 1/2` 两小点）及 Discussion 中机械的 `First, **...** / Second, **...** / Third, **...** / Fourth, **...**` 提纲全部改写为论点驱动、证据紧随的英文连贯段落；
   - 全部 **6 个 Results 小节标题**与 **6 个 Methods 小节标题**均精炼至 **≤60 字符**、不编号、无句末标点；仅保留 Supplementary Tables Directory 与 References 等真正列表；
   - Abstract 调整为以 `"Here, we show..."` 现在时总结核心发现（135 词，≤150 词官方上限）；所有 7 条 Figure Legends 均控制在 **<350 词**（实测 `128–293` 词）并完整承接原图内小标题信息。
2. **R2-M1（fineSTRUCTURE 披露去重复、分级保留）**：
   - **Methods 与 `Supplementary_Data_1.xlsx`（`Table_S7a`）**：完整保留 `c = 0.028364`、低 `c` 告警（`expected c = 0.1–2`）、Stage-4 `max 1500` 近似组合告警及未行正式跨链收敛检验的全部技术记录；
   - **Results**：简洁报告四阶段 linked-haploid 富集度（`87.3×` 行归一化 / `16.7×` 原始）并将 `238/245 (97.1%)` 亚系纯簇占比与 `K = 103` 中包含 `39` 个单株簇并列呈现，说明单株簇会抬高簇级纯度故定位为探索性聚类；
   - **Fig. 7a 图面与图注**：图面仅保留一句简明探索性标注，图注用一句话说明探索性聚类并指向 Methods 与 Supplementary Data 1；
   - **Abstract 与 Cover Letter**：不再复述软件告警日志，也不在 Abstract 中强调 `K = 103` 群数；Discussion 仅在方法学局限段作一句克制归纳。
3. **R2-M2（`iuc+` 高黏液位点精准分层表述）**：
   - 保留原事实修正（绝不恢复“一致缺失”）；
   - 将全队列 81 株 `iuc+` 的精确 Kleborate 计数（`1/81` `iro 1`、`2/81` 部分 `rmp 1; KpVP-1 (partial)`、`8/81` 无截断标记 `rmpA2_9` 及各亚系 `rmpA2` 截断计数）收束在 **Results**（并明确注明“无截断标记不等于证实高黏液功能表型，草图未比对不等于证实物理缺失断点”）；
   - **Discussion** 仅作谨慎概括（在本队列中经典高黏液位点少见而非一致缺失，且 30 株 `pSGH10` 比对子集的结果不外推至全部 81 株 `iuc+`）。
4. **顺手修复的构建细节**：
   - 修复 [build_submission_docx.py](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/scripts/build_submission_docx.py) 中 Table 1 脚注残留的旧版 `n = 859 (--aln), R² = 0.09, CIs unavailable` 表述，现已与表内 Step 5c 配对无 `--aln` 95% CI 数据 100% 同步，并移除了表数据单元内的冗余加粗。

---

## 4. 实际执行的验证与边界声明

- **已实际验证**：
  1. 全部 7 个绘图脚本 `exit 0` 生成全新 300-DPI PNG 与 Type-42 矢量 PDF；
  2. **逐张目视检查全部 7 张新 PNG**：确认 2×2 `a/b/c/d` 对齐、零重叠、无冗余小标题、关键坐标轴/覆盖区/探索性标识完整清晰；
  3. **PyMuPDF 矢量字体与版心实测**：7 份 PDF 均仅嵌入可编辑 `ArialMT / Arial-BoldMT [Type0]`；缩至期刊双栏 **180 mm** 后最小有效字号 **`5.71–6.29 pt`**，缩至 Word 正文版心 **`6.45 in`（163.8 mm）** 后最小有效字号 **`5.20–5.72 pt`**（均落入官方 5–8 pt 推荐区间）；
  4. **正文与交付件自动化核验**：Abstract = 135 词（≤150）、Main Text = 5,062 词（符合首投灵活及 ≤6,000 词上限；注：Article 页面理想建议为 ≤5,000 词，见下边界说明）、Methods = 1,354 词（<3,000）、全部 6 个 Results 与 6 个 Methods 小标题均 **≤60 字符**、Results/Discussion 中项目符号与编号列表数 = **`0`**、全部 7 条 Figure Legends 均 **<350 词**（128–293 词）、53/53 文献严格单调 `1..53`、未闭合括号 = `0`、两份重建 `.docx` 均为 `0` Markdown/HTML 泄漏且 Word 内嵌 7 图与磁盘 PNG 的 SHA256 100% 一致。
- **验证边界与待作者确认项**：
  - 本轮未启动 Microsoft Word COM 逐页渲染抽检全部页面（沿用已验证的单图单页 6.45 in 模板并通过 `python-docx` XML 与 SHA256 核验结构与嵌图一致）；
  - Main Text 实测 5,062 词（低于格式化 PDF 6,000 词上限，略高于 Article 页面“理想 5,000 词”建议 62 词，首投阶段官方明确允许，如需严格压至 ≤5,000 词可随时微缩）；
  - 未执行色盲视觉模拟；
  - 3 项作者行政信息仍保留明确占位未代填：`Yanghua Xiao` 通信邮箱、`Wei Dai` 的 CRediT 贡献角色，以及 10 位作者的最终署名顺序/独立审阅与利益冲突确认。
  - 本轮未执行 `git commit` 或 `git push`。
