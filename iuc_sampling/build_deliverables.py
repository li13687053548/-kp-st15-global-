#!/usr/bin/env python3
"""Build figures and evidence-grounded Results/Methods/Discussion from a real run.

Requires matplotlib. Source TSV/JSON files are never rewritten. No network calls.
Python >=3.6; output is an exploratory writing draft, not a submission-ready paper.
"""
import argparse
import collections
import csv
import hashlib
import html
import json
from pathlib import Path

STATES = ('detected_reported', 'not_detected_reported', 'indeterminate')
LABELS = ('Reported detected', 'Reported not detected', 'Indeterminate')
COLORS = ('#0072B2', '#D55E00', '#909090')
HATCHES = ('', '//', '..')


def read_table(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def create_package(results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    required = ('run_manifest.json', 'pilot_records.tsv', 'descriptive_comparison.tsv', 'BioProject_ST_support.tsv')
    for name in required:
        if not (results/name).is_file():
            raise ValueError('Run is not complete; missing ' + name)
    manifest = json.loads((results/'run_manifest.json').read_text(encoding='utf-8-sig'))
    records = read_table(results/'pilot_records.tsv')
    analytic = [r for r in records if r['included'] == '1']
    counts = collections.Counter(r['status'] for r in analytic)
    if set(counts)-set(STATES): raise ValueError('Unexpected call category')
    if len(analytic) != manifest['pilot_analyzed']: raise ValueError('Analyzed denominator mismatch')
    for state in STATES:
        if counts[state] != manifest['pilot_status_counts'].get(state, 0):
            raise ValueError('Manifest/call-count mismatch for ' + state)
    comparison = read_table(results/'descriptive_comparison.tsv')
    support = read_table(results/'BioProject_ST_support.tsv')
    for dim in ('ST', 'year', 'country', 'BioProject'):
        if sum(sum(int(r[s]) for s in STATES) for r in comparison if r['dimension'] == dim) != len(analytic):
            raise ValueError('Grouped denominator mismatch: ' + dim)
    mixed = [r for r in support if int(r[STATES[0]]) and int(r[STATES[1]])]
    common = sum(int(r['shared_year_country_cells']) > 0 for r in mixed)
    full = sum(int(r['shared_year_country_source_cells']) > 0 for r in mixed)
    missing_source = sum(not r['source'] for r in analytic)
    missing_project = sum(not r['BioProject'] for r in analytic)
    out = results/'deliverables'
    out.mkdir(exist_ok=True)
    legend = [Patch(facecolor=c, edgecolor='white', hatch=h, label=l) for c,h,l in zip(COLORS,HATCHES,LABELS)]
    figures = []

    def export(fig, stem, caption):
        fig.canvas.draw()
        for suffix in ('png','pdf','svg'):
            fig.savefig(out/(stem+'.'+suffix), dpi=300, facecolor='white')
            if suffix == 'svg':
                svg=out/(stem+'.svg')
                svg.write_text('\n'.join(line.rstrip() for line in svg.read_text(encoding='utf8').splitlines())+'\n',encoding='utf8')
        figures.append(dict(stem=stem, caption=caption, width_inches=fig.get_figwidth(), height_inches=fig.get_figheight()))
        plt.close(fig)

    with plt.rc_context({'font.family':'DejaVu Sans','font.size':10,
                         'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
                         'axes.spines.top':False,'axes.spines.right':False}):
        # Counts are text in a flow diagram; box areas do not encode sample size.
        fig, ax = plt.subplots(figsize=(8,8))
        ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
        stages = [
            'Retrieved QC-filtered search UUIDs\nn = {:,}'.format(manifest['unique_UUIDs']),
            'Exact ST + canonical date + country\nn = {:,}'.format(manifest['metadata_eligible_UUIDs']),
            'Outcome-blind random pilot\nn = {:,}'.format(manifest['pilot_selected']),
            'Analyzed after detail verification and BioSample deduplication\nn = {:,}'.format(len(analytic))]
        ys=(0.86,0.66,0.46,0.26)
        for i,(label,y) in enumerate(zip(stages,ys)):
            ax.text(0.5,y,label,ha='center',va='center',bbox=dict(boxstyle='round,pad=0.7',facecolor='#EAF2F8',edgecolor='#234E70'),fontsize=10)
            if i: ax.annotate('',xy=(0.5,y+0.075),xytext=(0.5,ys[i-1]-0.075),arrowprops=dict(arrowstyle='->',color='#234E70'))
        ax.text(0.5,0.08,'Detected: {}   |   Not detected: {}   |   Indeterminate: {}'.format(*(counts[s] for s in STATES)),ha='center',fontsize=10)
        ax.set_title('Metadata screening and iuc report ascertainment',pad=14)
        export(fig,'Figure1_screening_flow',
               'Figure 1. Search-level metadata screening and pilot annotation flow. Counts refer to platform UUIDs before within-pilot BioSample deduplication; patient independence is unverified. Equal box sizes do not represent sample size. Search QC filtering is subsequently checked in pilot details.')

        fig, axes = plt.subplots(2,2,figsize=(13,11))
        fig.subplots_adjust(left=0.19,right=0.96,bottom=0.07,top=0.86,wspace=0.72,hspace=0.45)
        panels=[]
        for dim in ('country','ST','year','BioProject'):
            rr=[r for r in comparison if r['dimension']==dim]
            # Select display categories on total n, not iuc fractions; retain all others.
            rr=sorted(rr,key=lambda r:(-sum(int(r[s]) for s in STATES),r['value']))
            if len(rr)>10:
                other={'value':'Other categories'}
                other.update({s:sum(int(r[s]) for r in rr[10:]) for s in STATES})
                rr=rr[:10]+[other]
            panels.append(rr)
        maximum=max([sum(int(r[s]) for s in STATES) for rr in panels for r in rr]+[1])
        for letter,dim,rr,ax in zip('abcd',('country','ST','year','BioProject'),panels,axes.flat):
            left=[0]*len(rr)
            for state,color,hatch in zip(STATES,COLORS,HATCHES):
                vals=[int(r[state]) for r in rr]
                ax.barh(range(len(rr)),vals,left=left,color=color,edgecolor='white',hatch=hatch,height=0.75)
                left=[a+b for a,b in zip(left,vals)]
            ax.set_yticks(range(len(rr)))
            ax.set_yticklabels([('ST'+r['value'] if dim=='ST' and r['value'].isdigit() else r['value']) for r in rr],fontsize=8)
            ax.set_ylim(max(len(rr),5)-0.5,-0.5);ax.set_xlim(0,maximum*1.18)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            for i,n in enumerate(left):ax.text(n+maximum*0.015,i,str(n),va='center',fontsize=8)
            ax.set_title(dim if dim!='BioProject' else 'NCBI BioProject',fontsize=11)
            ax.set_xlabel('Pilot records (count)');ax.grid(axis='x',alpha=0.2);ax.set_axisbelow(True)
            ax.text(-0.04,1.1,letter,transform=ax.transAxes,fontweight='bold',fontsize=14)
            if not rr: ax.text(0.5,0.5,'No analyzed records',transform=ax.transAxes,ha='center')
        fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(0.5,0.94),ncol=3,frameon=False)
        fig.suptitle('Observed iuc report status across the pilot',y=0.985,fontsize=14)
        export(fig,'Figure2_pilot_distributions',
               'Figure 2. Pilot record counts by country, exact ST, collection year and BioProject. The ten largest categories by total records are shown separately; remaining categories are pooled as Other categories. Indeterminate results remain visible. Panels share a count scale. Bars describe selected records, not population prevalence or adjusted effects.')

        fig, ax = plt.subplots(figsize=(10,5.5))
        vals=[len(mixed),common,full]
        labels=['Mixed status\nBioProject x ST','Shared year\nand country','Shared year, country\nand source']
        ax.bar(range(3),vals,color=['#234E70','#0072B2','#6699AA'],edgecolor='black',hatch=['','//','..'],width=0.55)
        ax.set_xticks(range(3));ax.set_xticklabels(labels)
        ax.set_ylabel('Number of BioProject x ST groups')
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_ylim(0,max(vals+[1])*1.3)
        for i,v in enumerate(vals):ax.text(i,v+max(vals+[1])*0.035,str(v),ha='center')
        ax.set_title('Within-project sampling overlap',pad=14)
        ax.text(0.5,-0.23,'Shared metadata do not establish hospital or patient matching.',transform=ax.transAxes,ha='center',fontsize=9)
        fig.subplots_adjust(left=0.12,bottom=0.25,top=0.88,right=0.97)
        export(fig,'Figure3_common_support',
               'Figure 3. BioProject x exact-ST groups containing both reported-detected and reported-not-detected pilot records, followed by nested counts with at least one common year-country cell and one common year-country-source cell. Missing source values cannot establish source overlap. These counts are not effect estimates or evidence of exchangeability.')

    denominated=counts[STATES[0]]+counts[STATES[1]]
    fraction='{:.1f}%'.format(100*counts[STATES[0]]/denominated) if denominated else 'not estimable'
    def example_groups(dimension):
        rr=sorted([r for r in comparison if r['dimension']==dimension],
                  key=lambda r:(-sum(int(r[s]) for s in STATES),r['value']))[:3]
        return '; '.join('{}: {} detected, {} not detected, {} indeterminate'.format(
            ('ST'+r['value']) if dimension=='ST' else r['value'], *(int(r[s]) for s in STATES)) for r in rr)
    group_description=('The three largest ST categories by total analyzed records were '+example_groups('ST')+'. '
                       'The three largest country categories were '+example_groups('country')+'. '
                       'These are unadjusted sample counts and do not establish differences attributable to iuc carriage.')
    title='Sampling comparability of public Klebsiella pneumoniae records with and without reported iuc detection'
    abstract=(
        'We audited sampling metadata and existing iuc reports in public Klebsiella pneumoniae records from Pathogenwatch. '
        'The QC-filtered search returned {search:,} unique platform records, of which {eligible:,} had an exact ST, a canonical collection date and a country. '
        'An outcome-blind pilot selected {selected} records, retaining {n} after detail verification and within-pilot BioSample deduplication. '
        'Reported iuc detection, non-detection and indeterminate status occurred in {pos}, {neg} and {unknown} records, respectively. '
        'Among {mixed} mixed-status BioProject-by-ST groups, {common} had shared year-country cells and {full} had shared year-country-source cells. '
        'These observations describe the pilot and its metadata coverage; they do not establish population carriage prevalence or causal differences.'
    ).format(search=manifest['unique_UUIDs'],eligible=manifest['metadata_eligible_UUIDs'],selected=manifest['pilot_selected'],
             n=len(analytic),pos=counts[STATES[0]],neg=counts[STATES[1]],unknown=counts[STATES[2]],mixed=len(mixed),common=common,full=full)
    methods=(
        'Public Pathogenwatch search records were queried for K. pneumoniae taxonomy identifier 573 with platform QC=true. '
        'The search began at {}. Exact numeric ST, an ISO-like collection date with valid calendar components, and a resolved country code were required. '
        'Eligible platform UUIDs were ordered by SHA-256 of a fixed seed and UUID before any iuc report was retrieved; the first {} were selected. '
        'Selected details were checked for QC, species identifier and agreement of ST, and duplicate BioSamples within the selected set were excluded. '
        'The explicitly labelled Aerobactin lineage/ST row in existing platform reports defined the outcome. Numbered, unknown-lineage, incomplete or truncated iuc calls were reported detected. '
        'Dashes in both lineage and ST cells were reported not detected; absent or unrecognized rows and report failures were indeterminate. '
        'Failed selections were not replaced. Counts were tabulated by ST, year, country and actual studyAccession, rather than internal platform project labels. '
        'Within-project-by-ST overlap required a shared year-country cell, with source added where available. '
        'No inferential tests were performed because patient independence, clonal dependence and study selection were unresolved.'
    ).format(manifest['started_utc'],manifest['pilot_selected'])
    results_text=(
        'The search and completeness screen retained {:,} of {:,} retrieved UUIDs as metadata-eligible (Fig. 1). '
        'The pilot selected {} UUIDs and analyzed {} records; {} selected records were excluded. '
        'The analyzed status counts were {} reported detected, {} reported not detected and {} indeterminate. '
        'The detected fraction among the {} classifiable analyzed records was {}; this is a descriptive pilot fraction. '
        'Category counts are shown in Fig. 2. Missing BioProject assignment affected {} of the analyzed records, and source was missing in {}. '
        'There were {} mixed-status project-by-ST groups; {} had a common year-country cell and {} had a common year-country-source cell (Fig. 3). '
        'Request failures totaled {}. {}'
    ).format(manifest['metadata_eligible_UUIDs'],manifest['unique_UUIDs'],manifest['pilot_selected'],len(analytic),manifest['pilot_excluded'],
             counts[STATES[0]],counts[STATES[1]],counts[STATES[2]],denominated,fraction,missing_project,missing_source,len(mixed),common,full,
             manifest['request_errors'],('The retrieved UUID count matched the stable API-reported count across pagination.' if manifest['census_count_consistent'] else 'The pagination consistency criteria were not met.'))
    results_text += ' ' + group_description
    discussion=(
        'This audit separates the availability of ST, collection date and country from the availability of a classifiable iuc report and a comparable sampling context. '
        'The full search denominator concerns metadata screening, whereas iuc classification was limited to the preselected pilot. '
        'The presence of both report statuses within a project and ST does not alone establish comparable sampling. '
        'Shared country and year do not identify a common hospital, clinical sampling frame or patient population, and source labels may require harmonization. '
        'Source overlap used exact lowercased original labels; lack of a match can reflect missingness or inconsistent terminology rather than demonstrated biological or clinical separation. '
        'Reported detection does not establish an intact or expressed locus, and reported non-detection is not experimental confirmation of absence. '
        'The outcome-blind selection limits deliberate selection on iuc status but does not remove public-database selection bias. '
        'Selection was over platform UUIDs; global BioSample and patient deduplication were not established. '
        'Interpretation must therefore remain descriptive until study inclusion rules, repeated patients and source comparability are verified.'
    )
    prose='# '+title+'\n\n## Abstract\n\n'+abstract+'\n\n## Results\n\n'+results_text+'\n\n## Methods\n\n'+methods+'\n\n## Discussion\n\n'+discussion+'\n\n## Figure legends\n\n'+'\n\n'.join(f['caption'] for f in figures)+'\n'
    (out/'English_Results_Methods_Discussion_Draft.md').write_text(prose,encoding='utf8')
    summary=('''# Pathogenwatch iuc 携带试点：结果与判断

## 已完成的工作

按平台 QC=true 遍历 {search:,} 条唯一 UUID；其中 {eligible:,} 条满足精确 ST、规范采样日期和国家字段要求。按固定种子、在读取 iuc 结果前预选 {selected} 条；核实后保留 {n} 条。这里的全库范围只指元数据筛查，iuc 核查范围为试点。

| iuc 报告状态 | 记录数 |
|---|---:|
| 检出 | {pos} |
| 未检出 | {neg} |
| 无法判定 | {unknown} |

在 {classifiable} 条可判定记录中，检出比例为 {fraction}。这是试点样本的描述性比例，不是全球流行率。缺失或超时未记为阴性。

## 阳性/阴性的可比性

有 {mixed} 个 BioProject × 精确 ST 分层同时包含检出与未检出记录。其中 {common} 个有共同年份-国家单元，{full} 个有共同年份-国家-来源原文单元。{missing_source}/{n} 条缺来源，{missing_project} 条缺项目号。

来源仅按原文去空格和统一大小写，未完成标本术语规范化；没有精确来源交集，不等于已证明标本类别完全不同。医院、患者重复、研究臂和耐药入组规则尚未核实，因此没有输出会误导为独立样本比较的 p 值或因果结论。

## 图文交付

- Figure 1：全库元数据筛查及试点分母流程。
- Figure 2：按国家、ST、年份和 BioProject 展示三种 iuc 状态的计数；按总样本数选前十类别，其他类别汇总，不按阳性比例挑选。
- Figure 3：同项目同 ST 内共同采样背景的覆盖数量。
- 每图均提供 PNG、PDF 和 SVG；图片数字来自本次表格。
- 英文稿包含 Title、Abstract、Results、Methods、Discussion 和三张图注。它是数据支撑的试点写作初稿，尚非完成文献综述和投稿审查的完整投稿稿。

## 本轮核验与下一步

图文生成前核对原始记录、运行清单及各维度分组总数。完整原始结果保留在上一级目录；不覆盖服务器输出。统计表可以定位后续须核实的公开研究，但不应仅按 iuc 阳性挑选队列。

下一阶段优先补核共同年份-国家分层的逐株标本来源和研究纳入规则，再决定是否扩大样本及采用考虑项目/克隆依赖的比较模型。
''').format(search=manifest['unique_UUIDs'],eligible=manifest['metadata_eligible_UUIDs'],selected=manifest['pilot_selected'],n=len(analytic),
            pos=counts[STATES[0]],neg=counts[STATES[1]],unknown=counts[STATES[2]],classifiable=denominated,fraction=fraction,
            mixed=len(mixed),common=common,full=full,missing_source=missing_source,missing_project=missing_project)
    (out/'Chinese_Findings_and_Readiness.md').write_text(summary,encoding='utf8')
    evidence={'draft_scope':'Data-grounded Abstract/Results/Methods/Discussion; no literature review or submission-readiness claim',
              'sources':{name:hashlib.sha256((results/name).read_bytes()).hexdigest() for name in required},
              'figure_software':{'matplotlib':matplotlib.__version__},'figures':figures,
              'transformations':'Counts only; ten largest categories by total n; others pooled; unknown retained; no smoothing or confidence intervals.',
              'manual_visual_review':'PENDING for each actual-data export; file generation is not visual verification',
              'citation_scope':'Methods reflect the supplied executable workflow and public Pathogenwatch API; no independently verified literature citations added.'}
    (out/'evidence_and_figure_manifest.json').write_text(json.dumps(evidence,ensure_ascii=False,indent=2),encoding='utf8')
    report=['<!doctype html><html lang="en"><meta charset="utf-8"><title>iuc pilot results</title>',
            '<style>body{max-width:1080px;margin:2em auto;font:17px/1.6 system-ui;color:#172B4D;padding:0 1em}img{width:100%;height:auto}figure{margin:2em 0}figcaption{font-size:14px}table{border-collapse:collapse}td,th{padding:.5em;border:1px solid #ddd}</style>',
            '<h1>Pathogenwatch iuc pilot: integrated results</h1>',
            '<p>Exploratory descriptive report. The iuc pilot is distinct from the full metadata search. Figures require final visual review.</p>',
            '<p>'+html.escape(abstract)+'</p>']
    for fig in figures:
        report.append('<figure><img src="'+fig['stem']+'.png" alt="'+html.escape(fig['caption'],quote=True)+'"><figcaption>'+html.escape(fig['caption'])+'</figcaption></figure>')
    report.append('<h2>English writing draft</h2>')
    for heading,body in [('Results',results_text),('Methods',methods),('Discussion',discussion)]:
        report.append('<h3>'+heading+'</h3><p>'+html.escape(body)+'</p>')
    report.append('<p>Source tables are in the parent run directory. Provenance: evidence_and_figure_manifest.json.</p></html>')
    (out/'Integrated_Report.html').write_text('\n'.join(report),encoding='utf8')
    print('Created integrated report, 3 figures (PNG/PDF/SVG), English writing draft and evidence manifest: '+str(out))
    return out


if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results',type=Path,required=True)
    args=ap.parse_args()
    create_package(args.results.resolve())
