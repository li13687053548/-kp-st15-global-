# *Microbial Genomics* 投稿前全面质量复审与精修报告（2026-12-10）

本报告记录对 `kp-st15-global/iuc_sampling/revisions/audit_20261210/`（Git 提交 `470aed8`）的独立投稿前复审结果，以及同步完成的 **4 张出版级高清图件重绘** 与 ***Microbial Genomics* 完整英文投稿论文撰写**。

所有数值均严格读取自冻结的 v2 聚合结果（`iuc_sampling/results/c1_dualpath_v2/` 与 `c2_benchmark_v2/`）；未改动任何冻结生产文件，未联网重取数据，未接触菌株级 SQLite，未新增 `iuc` 亚型、毒力组合或克隆风险排序。

---

## 一、对 `audit_20261210`（`470aed8`）的逐项复审结论

### 1. 代码与统计公式核验（通过）
- **`stats_engine.py` Sato (1989) 稀疏一致方差**：对 `mantel_haenszel()` 中 `P_i`、`Q_i` 与 `var_sato = (mh_ard * sum_P + sum_Q) / (rd_den ** 2)` 完成代数期望核验，确认其严格等价于 Sato (1989, *Biometrics* 45:1323–1324) 的无偏稀疏一致方差估计公式。
- **ST-only 聚类诊断清理**：确认 `temporal_models_reader_copy.tsv` 已正确置空 `MH_Stratified_ST` 的项目级聚类字段（`n_bioprojects`、`effective_n_bioprojects`、主导项目权重及 Bootstrap 区间），而 `BioProject × ST` 路径保持完整可用。
- **C1 / C2 分母对账**：确认 C1 并集 `17,154 + 24,221 − 6,187 = 35,188`（可分类 `35,178`，无法判定 `10`）；C2 九个基准项目共 `10,087` 条（可分类 `10,083`），与 C1 重叠 `3,411` 条，净新增 `6,676` 条，合计 `41,864` 条（可分类 `41,851`），且 `0/9` 项目同时覆盖 `≤2018` 与 `≥2022`。

### 2. 原修订稿件（`audit_20261210/C1/Manuscript_Draft_EN.md`）发现并已修复的问题

| 编号 | 严重度 | 复审发现的问题 | 本轮修复情况 |
|---|---|---|---|
| **M-1** | **MAJOR** | 缺少 *Microbial Genomics* 必需体例与学术证据链：无 **Impact Statement**、无 **Data Summary**、无 **References**（0 篇文献）、无 **Table 2（完整分层/敏感性模型表）**、无整合的 **Table 3（C2 外部参照表）**，也无作者/基金/利益冲突/伦理/AI 声明模块。 | 已在 [Manuscript_Microbial_Genomics.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/iuc_sampling/revisions/mgen_submission_20261210/Manuscript_Microbial_Genomics.md) 中完整补齐，全部 **27 篇参考文献**均经联网逐项核验真实标题、年份、卷期与 DOI/URL。 |
| **M-2** | **MAJOR** | 末尾的 `## Audit correction: estimands, clustering and external references` 为事后补丁口吻，未与 Methods / Results / Discussion 自然融合。 | 已彻底拆解并自然融入 Data Summary、Methods、Results、Table 2–3 与 Discussion，形成结构连贯的单篇完整论文。 |
| **M-3** | **MAJOR** | 正文承诺测试但遗漏了已算出的关键敏感性与诊断结果：① 第 13 行承诺的重复 BioSample 冲突剔除敏感性（`Excl_DupDiscordant`，n=8,870 / 1,595）在 Results 中完全未汇报；② 同时剔除 `PRJNA288601` 与未核实协议血流队列 `PRJNA1438095` 的敏感性（n=1,425, MH OR 1.77）未汇报；③ 全项目 LOPO 波动范围（剔除其余任意项目 OR 仍为 7.16–9.55）未汇报；④ BioProject 聚类 Bootstrap 95% CI 与 `G_eff < 5` 不可靠警示未在表内并列呈现；⑤ 2012–2026 年度曲线（2024 峰 48.4% → 2025 骤降至 24.0%）与标本部位分层明细未写入正文。 | 全部已从冻结 v2 聚合表核对并完整写入 Results、Table 2 与 Figure 2 / Figure 4b。 |
| **m-1** | **MINOR** | 脚本正则删图注残留多处格式瑕疵：如 `79.8% .`、`side by side .`、`clarified data sparsity .` 及双空格 `sampling frames  and individual`，且部分同支持粗略 ARD 缺少 `+` 号。 | 已全部清除并统一符号格式（pp、en-dash、千位分隔符与斜体 *iuc*）。 |

### 3. 原四张图件（`audit_20261210/C1/Figure1–4`）目视审查发现并已精修的问题

| 图号 | 原图目视审查缺陷 | 精修升级内容（600 DPI PNG + 矢量 PDF/SVG） |
|---|---|---|
| **Figure 1** | 默认四边粗黑框；面板 a（`50,000`）与面板 b（`5000`）千位分隔符不统一；缺少每步筛除比例、Layer A/B 组成、以及同 75,810 去重宇宙的 ENA 元数据完整度对比。 | 升级为三面板（a 筛选与去重分母、b 同 75,810 宇宙 ENA 回填完整度、c Option C1 报告可用性 + C2 关系脚注），去顶右框线，统一字体与千位分隔符。 |
| **Figure 2** | 仅单面板 4 行 ARD，大量留白，缺少直接数值标注、MH OR、聚类 Bootstrap 区间、`G_eff` 诊断以及 2012–2024 / ≥2020 敏感性行。 | 升级为双面板森林图（a 同支持粗略 ARD + MH ARD Sato 95% CI + `G_eff ≥ 5` 聚类 Bootstrap 区间；b 对齐的对数尺度 MH OR + RBG 95% CI 与 `G_eff`），覆盖主对比、中期对比、双剔除与时间窗口/切点敏感性共 7 行。 |
| **Figure 3** | x 轴拉到 100% 导致右半幅约 45% 空白；无数值与项目数标注；缺少 C2 外部参照队列对照。 | 升级为上下双面板（a C1 Layer-A 10 个采样框架，保持字母序避免风险排序误解；b C2 九个外部参照队列，明确分为早期 7 项 vs 中晚期 2 项并标注 C1 重叠数），x 轴紧凑收至 0–60% 区间并附完整直接数值标签。 |
| **Figure 4** | **面板 b 存在严重可读性缺陷**：`PRJNA288601`（n=10,021）将另外 17 个 Tier-1 项目（n=211–1,046）压缩成 2–4 mm 不可辨识细条，完全看不出各项目的时期覆盖；面板 a 缺分层与项目数信息。 | 升级为三面板（a 暴露共同支持柱图含项目数与信息分层数；b 2012–2026 年度未校正轨迹含 2024 峰值与 2025 骤降注释；c 18 个 Tier-1 项目的 100% 归一化时期构成图 + 右侧精确 `total (early/mid/late)` 计数与 8 项缺失端点的 `†` 标记）。 |

---

## 二、自动核查与交付物清单

所有新产出集中存放于 `iuc_sampling/revisions/mgen_submission_20261210/`，并由独立脚本 [build_mgen_figures.py](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/iuc_sampling/c1_dualpath/build_mgen_figures.py) 可复现生成：

- 完整英文投稿稿件：[Manuscript_Microbial_Genomics.md](file:///C:/Users/LP/AppData/Roaming/Orbital/scratch/kp-st15-global/iuc_sampling/revisions/mgen_submission_20261210/Manuscript_Microbial_Genomics.md)
- 4 张精修高清主图（共 12 文件：600 DPI PNG + TrueType 字体嵌入 PDF + SVG）及溯源清单：
  - `figures/Figure1_denominators.{png,pdf,svg}`
  - `figures/Figure2_same_support.{png,pdf,svg}`
  - `figures/Figure3_sampling_frames.{png,pdf,svg}`
  - `figures/Figure4_temporal_support.{png,pdf,svg}`
  - `figures/figure_data.json` 与 `figures/figure_build_manifest.json`（含全部冻结输入 SHA-256 校验，确认输入零修改）
- 两轮目视检查：首轮发现并修复了 2 处 Arial 缺失字形（`∪`、`★`）及 4 处图例/注释轻微重叠；二轮重新渲染无任何警告（exit code 0）且 4 张 PNG 均经人工逐张目视确认零重叠、高可读。

---

## 三、正式投稿前仍须作者本人确认的事项

1. **署名与行政声明落实**：请填写并确认正文中的 `[AUTHOR CONFIRMATION REQUIRED]` 占位项（全体作者姓名、顺序、ORCID、单位、通讯邮箱、基金项目官方英文名称与编号、利益冲突声明、CRediT 贡献、伦理及 AI 工具使用声明）。
2. **公开仓库与长期归档链接**：在 `Data Summary` 中填入最终公开的 GitHub release tag 与 Zenodo DOI。
3. **可选后续打包**：如确认上述内容无误，可立即为你生成 *Microbial Genomics* 投稿格式 Word 主稿（`.docx`）、规范化 Excel 附表（`Supplementary_Tables.xlsx`，含 LOPO 全表、年度表、标本部位表与读表副本）及 Cover Letter。
4. **（可选）HPC 完整溯源重跑**：若审稿人或作者希望消除历史 v2 生产缓存缺失 SHA-256 的局限，可在 HPC 上使用新 `--run-id`（切勿覆盖 `c1_dualpath_v2` / `c2_benchmark_v2`）运行已补齐溯源日志的 `run_c1_pipeline.py`。
