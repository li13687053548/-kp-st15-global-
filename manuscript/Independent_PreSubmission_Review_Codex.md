# ST15 Nature Communications 首投独立审阅报告

审阅日期：2026-12-09。审阅对象：本地 Git HEAD `2758a7dc7d487c8186702c418a1c3e2bd7d3a877`。结论：**Needs major revision before submission；目前不建议直接上传首投。** 这是证据与表述一致性审查，不是对文章潜力的否定，也不估计录用概率。

## 审阅范围与实际完成情况

实际读取并应用了用户安装的 `pre-submission-reviewer`、`figure-designer`、`scientific-visualization` 和 `docx` 技能。采用审稿技能的优先级分类、图件技能的编码/可读性检查，以及科学可视化技能关于“输出存在不等于结果有效”“一般建议不等于期刊硬要求”的边界。未机械照搬计算机会议模板，也未将破折号、使用 PNG 或未达到技能统一字体偏好判为科学性致命缺陷。

已检查：完整 Markdown 主稿与 Cover Letter；两份 Word 的 document.xml（正文文本、占位符、主稿图片/表格/行号结构）；Excel 的工作表名称与 XML 行数；Fig. 1–7 原始 PNG 的逐张目视检查和像素/DPI 元数据；关键汇总 JSON、迁移计数 TSV、Step 3/5b 日志和相关一般计算/绘图代码。没有修改主稿、图件或分析脚本，没有提交或推送。

未完成或不能据此认证的事项：未连接 HPC，未重跑序列分析；未执行定向供体筛选、下载或功能关联分析；未逐条实时核验 53 篇文献的 DOI/元数据和原文支持力度；未联网核实 Nature Communications 当日官方要求；未将 Word 渲染为逐页 PDF/图片，故不认证分页、图注同页、断行和页眉最终视觉效果；未检查 PDF 内所有字体是否嵌入及对象是否可编辑；未作色觉模拟。Word XML 检查不能替代渲染。当前 shell 无 python/pandoc/LibreOffice 命令；本次未启动 Word 自动化。

仓库初始有两个既存未跟踪文件：`manuscript/REVIEW_READINESS_STATUS.md`、`results/summary/step4b_kl19_donor_st_screen.json`。前者描述的是更早阶段，不能当作当前文件清单，但其中关于失败标记和证据边界的提醒仍值得核对。本报告是唯一新增交付物。

## 总体判断

计数：**CRITICAL 3 项，MAJOR 8 项，MINOR 4 项**。其余逐图和文字建议是这些问题的具体表现，不重复计数。主观投稿就绪度：**4/10**，不是研究价值评分。

稿件的可取之处是队列分层较清楚、补表结构完整、七图叙事基本连贯，且正文承认部分模型限制。但是此前“全部坐实”“零遗漏”“可直接投稿”的交付判断过强。本次查到一个可直接复算的关键分母错误，以及一个不能解释为单因素敏感性检验的定年比较；机制性结论也多次从关联跳到了因果。

## CRITICAL：首投前必须解决

### C1 定年稳健性结论没有得到当前输出支持

定位：主稿 L99、L119、Methods L143；`scripts/step4a_treetime_dating_and_mugration.py:94`；`scripts/step5b_treetime_sensitivity_and_subsampling.py:314`；`results/summary/step5b_treetime_mugration_sensitivity.json`。

原文：“all six monophyletic derived clades yielded tight, highly concordant tMRCAs”；“reproducing every derived-clade tMRCA within 1.4–2.5 years”。

实际证据：原分析带 `--aln`，敏感性版本去掉了该参数，同时剔除两个样本，因此同时改变数据和分析模式。JSON 报告原速率 `4.802e-07`，敏感性速率 `9.118e-05` substitutions/site/year，相差 **189.88 倍**；对应每基因组每年 2.57 与 487.969 SNP。两次 R² 均为 0.09，所有列出的 clade `ci_low/ci_high` 均为 null。原/新 KL19 clade_size 还从 150 变为 129，须澄清节点定义和定根对可比性的影响。

判定：日期相近并不能抵消速率/模型尺度不一致，不能证明剔除离群株后稳健。null 不代表区间窄；R² 不变也不能证明不确定性源于 KL24 固有多样性。tMRCA 不是具体重组事件发生日期。正文所谓“六个单系派生分支”与列出对象还应明确：KL19 总支与其两个子支并非独立重复。

最短修订：撤下 Abstract、Results、Discussion、Cover Letter 中“tight”“robust”“1988–1993 radiation window”的确定性措辞，将现有日期标为探索性模型估计；解释模式混杂、单位/枝长尺度和缺失 CI。只有在模型尺度、节点及不确定性均得到独立核查后，才恢复定年稳健性主张。本轮没有修理或重跑分析。

### C2 全量迁移总数与原始表不符，多个百分比随之错误

定位：主稿 L101/L117、Fig. 7C、Cover Letter 第四亮点；`results/summary/step4a_mugration_region_transitions.tsv`，筛选 `scope=ALL_ST15`。

原文：“166 intercontinental transitions”；“60.2% (100/166)”；“37/166, 22.3%”。

本次对 TSV 数值求和得到 **156**。图中各行合计为 100 + 37 + 15 + 4 + 0 = **156**，列合计 24 + 52 + 49 + 24 + 7 也为 **156**。若 TSV 就是本文应报告的统计口径，则亚洲为 **100/156=64.1%**、欧洲 **37/156=23.7%**，不是 60.2% 和 22.3%。绘图脚本把 `total = 166 events` 写成了常量。

最短修订：先确定唯一计数定义。如果另有十次转换，必须说明其来源、筛选差异及为何未在矩阵/补表出现；否则以 156 统一正文、图注、图中文字、补表摘要及 Cover Letter。不能只改一处百分比。报告中的替代百分比仅是对现有 TSV 的算术核查，不认证模型转换是真实传播事件。

### C3 核心机制结论超出现有观察性证据

定位：Discussion L111/L113/L115、Abstract、Cover Letter 亮点 1/3。

原文：“virulence-plasmid acquisition in ST15 is universally coupled with convergent ~50% structural deletion”；“likely reduces the severe fitness cost ... without sacrificing competitive growth or conjugation efficiency”；Cover Letter：“an intact BREX phage-defense island”。

现有展示主要为基因簇富集、共现、参考比对覆盖和有限闭合组装。它们不直接证明完整防御系统的功能、丢失造成 DNA 获取增加、独立重复删除的演化次数，或适合度/接合效率改善。选取的 30 株代表不能支持 ST15 全体的“universally”。Fig. 7D 中 105–125 kb 是约 20 kb 的坐标区间，不能和总覆盖减少约 50%（约 116 kb）混写成一个“~105–125 kb”删除长度。未比对也不自动等于结构缺失。

最短修订：将观察性结果与机制假说明确分段，删除普遍性和已证明适应性收益的断言；限定到实际观测样本和测量指标，区分参考覆盖、坐标区间、删除长度和历史事件。不要靠补引文把本研究未测的机制写成已验证。本轮仅评估断言强度，不提供敏感功能验证或工程操作方案。

## MAJOR：第一轮审稿很可能追问

| 编号 | 具体证据与问题 | 修订建议 |
|---|---|---|
| M1 采样代表性 | L35 “unbiased”；Introduction “globally representative”。6419→4214→1049→1031 是元数据完整性筛选，862/1031 还存在不同亚系下载覆盖（如 KL112 76.7%、KL10 100%）。 | 改为 geographically broad/publicly sampled；给出筛选流图和缺失数据限制，不称随机或无偏全球人群。BioSample 去重不等于患者/暴发去重。 |
| M2 祖先极性 | L51 “paraphyletic basal trunk”、L111 “represents the ancestral state”。较早采样、更高多样性和旁系分布本身不能唯一确定祖先状态。 | 明确树根依据及该解释对定根的依赖；使用 consistent with a basal/paraphyletic distribution 等限定语，避免把现存 KL24 菌株当直接祖先。 |
| M3 泛基因组解释及非独立 | L69/L139 明确 `--merge_paralogs`，L139/L147 使用 Fisher/χ²/Kruskal–Wallis，但没有处理强克隆结构、研究项目/地区/年份相关性的说明。 | 把 gene cluster 与基因拷贝/完整功能分开；把富集称为本样本的谱系关联，不写独立因果适应。BH-FDR 不能消除系统发育非独立。γ 比较须承认样本量、跨度与组成不同，20 次排列不是独立生物重复。 |
| M4 Stage-1 矩阵证据边界 | L119 承认 Stage-2 `chromocombine` 未完成；L97 却称“independently ... confirming”。文件首行确为 `#Cfactor 0`，panel 为 245 株，分组 55/55/55/21/35/12/12，并非等组数。 | 保留为描述性 unlinked SNP sharing，不能称 fineSTRUCTURE 完成或独立验证祖先/分化时间。记录实际失败日志与中间产物来源；形状完整不等于统计有效。此次未取得原始 Step 4c 完整失败日志，不能断言失败的唯一原因。 |
| M5 抽样结论不普遍稳健 | L101 强调三洲 n150 的亚洲 40.0%/欧洲44.9%，四洲结果只给欧洲。JSON 四洲亚洲18.16±13.56%、欧洲58.91±22.90%；KL28 投票 Oceania12/20、Asia7/20，KL10 Asia9/20、Europe8/20。 | 两套设计对称报告，解释设计依赖和大波动；四洲 KL19-Clade2 只有10个有效投票，注明缺失分母。20次重采样频率不是祖先状态后验概率。用 reconstructed geographic state changes，删除“drive global spread”“origin”确定断言；出口份额低也不单独证明净输入。 |
| M6 Fig. 3 的可支持范围 | L67 “all remaining ... clones”“identical ~261 kb”；实际文字为34个ST普查、14个非ST15 ST代表进入比较；图D标“ML Phylogeny”实际是最佳代表 SNP密度柱图。 | 将普查覆盖与比较覆盖分开，结论限于已比较代表；不能排除未分析19个ST，也不能由非零差异和约157kb可比位点写整段完全相同。图D改成与实际图形一致的标题/图注；共享关系不能确证供体、方向或地理起源。本轮没有重新分析该片段。 |
| M7 作者/贡献/投稿声明 | 作者行 L3 中 Yin Huang 无单位；L204 无其贡献；Cover Letter 保留4个 `[insert institutional email]`；L196 有 Zenodo 占位。 | 请作者核实本稿的实际贡献、单位及独立批准，不可直接沿用另一稿声明作为完成证明。填入经核实信息或删除可选推荐审稿人模块；Zenodo 可诚实标注计划归档，不伪造 DOI。经费机构全称及本稿适用性待作者确认。 |
| M8 方法与文献/期刊核查未闭环 | Methods L135 为 filtered polymorphic sites + GTR+G，未说明 SNP-only ascertainment 处理；多种工具无版本/数据库日期；前序声称≤15词/≤70文献等均是“硬要求”。 | 澄清模型和数据类型、软件/数据库版本及可追溯版本。53篇首次引用次序本次核实为1→53，但未认证DOI和每处引文支持。按NC Article初投官方页逐条记录 checked/recommended/required/unknown，不能沿用旗舰Nature或技能模板数字冒充NC硬要求。 |

## 七张图逐张目视审查

以下均实际打开了对应原始 PNG。大图预览可读不等于 Word 最终尺寸合格；七图均有 PDF 文件，但未逐对象鉴定矢量内容。DPI 元数据约300，Word插图宽度均为 6.45 inch，原始 PNG 宽 4113–4761 px，有足够像素不代表字够大。Fig. 7 的脚本画布宽17.6 inch、基础字8.6pt，按6.45inch缩放约3.15pt；需在实际页面核验并增大字。字体结论是尺寸推算，不是假称已看Word渲染。

| 图 | 类型与当前优点 | 问题及建议 |
|---|---|---|
| Fig. 1 | 描述性分布图；大陆总数和热图数值直观，颜色跨图大体一致。 | B把≤2005合成一档，图注却称annual trajectory from1980；明确合并。C实际为堆叠条图，非图注所称pairing matrix。D色条log10(count+1)有标识可保留；颜色分类需补冗余识别。 |
| Fig. 2 | 树、距离热图与区域示意具有叙事关联。 | A的Region/CPase色轨没有完整可见颜色键；“ancestral”标签超证据；树轴的SNP-only单位需解释。图注未说明根法、主要支持率呈现方式。PCA在Results提及，但图中没有PCA面板，宜指向具体补充产物。 |
| Fig. 3 | 多面板比较信息丰富；B不同形状区分部分组。 | D柱图不能冒充树；A普查ST数不能解释成所有该ST都具备同一特征；C说明“capped at30”是透明做法，但应清楚标识截顶和缺测，不能让无有效比较与0差异混淆。原始参考区间不同导致与Fig2的长度不一致须在图注明确坐标系。 |
| Fig. 4 | 实线/虚线区分pan/core，D黑点/条形对照较好。 | A20次排列未展示分布；≥99%核心数随n阈值跳变可以非单调，需说明不是严格交集。D多个功能名被截断，应在表中有完整映射；Panaroo簇不能直接当功能存在/缺失。缩小后文字密集。 |
| Fig. 5 | 原始点+箱图、百分比热图有助区分分布和比例。 | 箱线须定义须线；图C “ICEKp Speciation”容易误解为物种形成，改为allele/element distribution。D展示复制子而不是已证实的单质粒骨架，避免把共现解释为物理连锁。 |
| Fig. 6 | 双组配色与散点有利比较；分母103/21可见。 | C显示P而Methods说BH，须分清raw P与q。D P≈0.048很弱，不宜用标题放大为稳健优势。B “emerged2012”应为first sampled2012，不能与模型tMRCA混用；A只展示部分国家要注明。 |
| Fig. 7 | A明确标Stage1 unlinked；B图例区分采样跨度和点估计；C标inferred transitions。 | C总数错误见C2；标题混合原始矩阵与平衡摘要，读者可能误以为热图是抽样均值。B无CI，采样跨度不是CI，需显示弱时间信号和模型限制。D覆盖图不能单独证明独立删除/适应，见C3。全图文字缩放风险最大。 |

通用版式：实际图面板均为大写 A/B/C/D，而图注为小写 a/b/c/d，前序声称已全部改为小写不成立。此项应统一，但是否属于NC初投强制格式，本次未实时确认。大总标题与长面板标题占比偏大；应优先让轴、图例和样本分母在最终尺寸可读。没有发现需要凭空认定的图像伪造证据，也不能以“目视无明显重叠”认证全部图件正确。

## 正文、英文及版式细节（MINOR 4项）

| 编号 | 定位与实例 | 建议 |
|---|---|---|
| N1 标点/句子负担 | L92/L93多处“(74.8% vs0.0%”等括号未闭；L92/101长句容纳过多数字。 | 补闭括号；按语法技能G4，一句围绕一个主结论，数字留表，缩短句子。 |
| N2 术语错误 | L115 “confirms on circular chromosomes”上下文讲闭合质粒；L101 “unsampled exports”指全量分析。 | 分别改为相应闭合质粒/未降采样模型转换的准确术语，不把基因组装结构与染色体混称。 |
| N3 文风 | “razor-sharp”“cleanly”“faithfully conserving”“explosive”等强化叙事。 | 改用测量及范围表述；没有证据时不以修辞替代置信度。不要求为删词而机械替换所有reveal或yet。 |
| N4 图注与格式统一 | Fig1C图型名称、Fig6 emerged、Fig7 events，以及大写面板/小写图注不一致。 | 对照实际图面统一。Word已确认7个inline images、1个table、1个连续行号节点；最终页内布局仍需渲染，不能声称“零格式问题”。 |

## 全文词汇和破折号扫描

实际扫描了 Markdown 全部266行（含图注与References），未只抽样。技能词表命中：yet L23/45/71；reveal及派生 L23/67/71/81/90/99/117/172/220；yielding L127。L220是文献原题，不应改写。其余词表项未见精确/本次模式匹配命中；这不是AI写作检测。

连接性长破折号出现在 L29/31/52/81/111/115/119，共17个字符。技能将其列为风格警报，本报告合并到N3，不把标点习惯列为拒稿级问题。专业生物医学行文允许有合理破折号；优先修复科学性问题。

## 分母、补表与引用核验记录

- 主稿描述的6419−2205=4214、1049−18=1031在算术上成立；本地队列TSV实数1031行，但未逐条复核原始6419条排除理由。
- 862为可下载分析集，741=264+286+124+67，124=103+21；859为删除3个样本后的集，Reference是额外树条目，不能再从862多扣一次。857有两种不同含义：严格ST15过滤的857/862，以及定年额外剔除两株后的857/859；必须分别命名。
- 148词Abstract在空白分词口径下核实；不能因此认证所有投稿字数限制。Abstract仍有机制/时间/地理断言需要修改。
- Excel实际10个工作表。除表头后：S1 29行、S2 49行、S3 1031行、S4 1559行、S5 386行、S6a 34行、S6b 95行、S7a 16行、S7b 40行；与目录条目规模一致。未逐单元格重算统计/比对源文件，未认证每行内容正确。
- 正文53篇引用按首次出现顺序确为1→53；Word XML可见引文已转排版文本。本次不重复此前“52篇实时PubMed验证”声明。参考文献1的细菌病原体死亡负担与“耐药归因死亡”概念并不相同，引用内容需作者按原文复核。
- 图件PNG均记录约300DPI，PDF配套存在。Word图像宽均6.45inch；本次未实测逐页最终字体大小和所有PDF对象类型。

## 投稿适配与最短修订路线

研究主题属于NC可能考虑的细菌进化/群体基因组范围，但“与2026年文章使用类似分析”不等于创新性已达到该刊标准。应把可支持的描述性发现和跨层次整合讲清楚，而不是用多个机制故事同时拉高证据等级。

1. **先统一证据**：解决156/166分母；撤下未获支持的定年稳健性和普遍适应性机制断言；两套抽样结果完整报告。同步Abstract、Discussion、Cover Letter，避免正文已降调而信件继续夸大。
2. **再澄清方法**：祖先极性、样本选择、模型尺度、节点与区间、Stage1来源、克隆相关性，以及簇/基因/复制子/物理质粒的区别。无法核实的结果应标探索性或移除，不能用流水线Finished替代验证。
3. **再整合图文**：图D名称与图型一致；图7原始与重采样摘要分开说明；图注提供有效分母、指标和不确定性定义；以最终尺寸检查字体。
4. **最后投稿文件检查**：作者针对本稿确认贡献/经费；清理邮箱和归档占位；实时核对NC Article初投官方页面、Reporting Summary、Data/Code与Source Data要求；Word逐页渲染复检后才能给排版完成结论。

本轮不需要先增加更强的结论。通过收敛措辞、修正分母、公开模型限制，可以先形成诚实且可审阅的下一版；是否需要额外研究，由作者结合独立方法学意见决定。

## 使用的技能来源

- `C:/Users/LP/AppData/Roaming/Orbital/skills/pre-submission-reviewer/SKILL.md`
- `C:/Users/LP/AppData/Roaming/Orbital/skills/figure-designer/SKILL.md`（仅用其图件审计部分）
- `C:/Users/LP/AppData/Roaming/Orbital/skills/scientific-visualization/SKILL.md`
- `C:/Users/LP/AppData/Roaming/Orbital/skills/docx/SKILL.md`

scientific-visualization技能提供的来源声明：Kassis et al., *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents* (2026), https://doi.org/10.48550/arXiv.2609.00065。本次未联网验证该条记录，列作工具来源声明，不是经核实的论文参考文献，未加入主稿。
