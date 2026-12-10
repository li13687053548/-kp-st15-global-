"""Aggregate-only report rebuilding. Frozen production results are never overwritten."""
import csv
import hashlib
import html
import json
import platform
import subprocess
from datetime import datetime, timezone
from pathlib import Path

CLUSTER_FIELDS = ('effective_n_bioprojects','top_project_id','top_project_weight_share',
                  'boot_or_lo','boot_or_hi','boot_ard_lo','boot_ard_hi','cluster_boot_reliable')

def read_table(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def fingerprint(path):
    p=Path(path)
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return dict(sha256=h.hexdigest(),bytes=p.stat().st_size)

def production_provenance(code_dir, inputs, cache_id, cache_files):
    """Future production only: stream byte hashes; do not parse or export cache records."""
    try:
        commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=str(code_dir),stderr=subprocess.DEVNULL,text=True).strip()
    except (OSError,subprocess.CalledProcessError): commit=None
    return dict(scope='production_snapshot_not_report_rebuild',git_commit=commit,
                code={p.name:fingerprint(p) for p in sorted(Path(code_dir).glob('*.py'))},
                inputs={k:fingerprint(v) for k,v in inputs.items()},cache_id=cache_id,
                cache_fingerprints={k:fingerprint(v) for k,v in cache_files.items() if Path(v).is_file()},
                cache_fingerprint_scope='byte snapshots only; origin prior to snapshot not established')

def cohort_scope(m, benchmarks):
    union=m['c1_layer_A_total']+m['c1_layer_B_total']-m['c1_both_layers_total']
    overlap=sum(int(r['overlap_with_C1_n']) for r in benchmarks)
    new=sum(int(r['net_new_C2_n']) for r in benchmarks)
    selected=m.get('selected_total',m['c1_selected_total'])
    if m.get('include_benchmarks') and union+new!=selected:
        raise ValueError('C1 union + net-new benchmark records does not equal C2 total')
    return dict(c1_union=union,selected=selected,overlap=overlap,net_new=new)

def write_reports(out,en,zh,title,figures=()):
    out.mkdir(parents=True,exist_ok=True)
    (out/'Manuscript_Draft_EN.md').write_text(en,encoding='utf-8')
    (out/'Chinese_Summary_and_Readiness.md').write_text(zh,encoding='utf-8')
    pictures=''.join('<figure><img style="max-width:100%%" src="%s.png" alt="%s"><figcaption>%s</figcaption></figure>'%(stem,html.escape(cap),html.escape(cap)) for stem,cap in figures)
    (out/'Integrated_Report.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>'+html.escape(title)+'</title><style>body{max-width:1050px;margin:30px auto;font:16px Arial;line-height:1.6}pre{white-space:pre-wrap}</style><h1>'+html.escape(title)+'</h1>'+pictures+'<pre>'+html.escape(en)+'</pre><pre>'+html.escape(zh)+'</pre></html>',encoding='utf-8')

def create_reference_report(res_dir,out=None):
    res_dir=Path(res_dir);out=Path(out) if out else res_dir/'deliverables_revision'
    m=json.loads((res_dir/'run_manifest.json').read_text(encoding='utf-8'))
    rows=read_table(res_dir/'benchmark_9cohorts_summary.tsv')
    s=cohort_scope(m,rows)
    lines=['# C2 descriptive external reference',
           '\nThe C1 union contains {:,} records (Layer A {:,} + Layer B {:,} minus overlap {:,}). The C2 expanded set contains {:,} records. The nine benchmark projects contain {:,} records, including {:,} already in C1 and {:,} net-new records. They are not independent of C1.'.format(s['c1_union'],m['c1_layer_A_total'],m['c1_layer_B_total'],m['c1_both_layers_total'],s['selected'],sum(int(r['total']) for r in rows),s['overlap'],s['net_new']),
           '\nThese projects provide descriptive references by sampling frame and period coverage. None covers both the early (≤2018) and late (≥2022) windows. No pooled temporal model, temporal effect estimate, or independent longitudinal validation is presented for C2. Mixed-period projects are described by their coverage; their overall proportions are not period-specific estimates.',
           '\n| Project | Sampling frame | Years | Early / middle / late n | Classifiable n | Reported detection % (Wilson 95% CI) | C1 overlap / net new |',
           '|---|---|---|---|---:|---|---|']
    for r in sorted(rows,key=lambda r:(r['broad_frame'],r['BioProject'])):
        lines.append('| {BioProject} | {broad_frame} | {min_year}–{max_year} | {early_n} / {mid_n} / {late_n} | {classifiable} | {p:.2f} ({lo:.2f}–{hi:.2f}) | {overlap_with_C1_n} / {net_new_C2_n} |'.format(**r,p=100*float(r['prop']),lo=100*float(r['ci_lo']),hi=100*float(r['ci_hi'])))
    lines+=['\nProportions refer to repository-reported detection among classifiable records, not population prevalence. Wilson intervals are record-level descriptive intervals and do not account for project selection or within-project dependence.',
            '\nHistorical v2 temporal tables remain frozen in the source directory and are excluded from this report. This is a report rebuild, not a production rerun. Historical code/input/cache provenance was not recorded sufficiently and cannot be reconstructed by relabeling the old manifest.']
    en='\n'.join(lines)+'\n'
    zh='# C2 描述性外部参照（修订版）\n\nC1 两层并集为 {:,}；C2 扩展集合为 {:,}。九个项目共有 10,087 条，其中 {:,} 条与 C1 重叠，净新增 {:,} 条，不能称为独立验证。\n\n按采样框架及早/中/晚期覆盖描述，不做扩展集合的时间趋势检验。项目总体比例不能当成单时期估计。历史时间模型保留为冻结记录，本报告不引用。旧生产运行的来源信息无法事后补证。\n'.format(s['c1_union'],s['selected'],s['overlap'],s['net_new'])
    write_reports(out,en,zh,'C2 descriptive external reference')
    return dict(figures_built=0,deliverables_dir=str(out),scope='descriptive_only')

def sanitized_models(res_dir):
    rows=read_table(Path(res_dir)/'temporal_model_comparison.tsv')
    for r in rows:
        if r['model']=='MH_Stratified_ST':
            for k in CLUSTER_FIELDS: r[k]=''
            # The historical project count used the same invalid assignment.
            r['n_bioprojects']=''
            r['cluster_diagnostic_status']='not_applicable_cross_project_strata'
        else: r['cluster_diagnostic_status']='historical_project_strata_or_unadjusted'
    return rows

def rebuild_c1(res_dir,out):
    """Render four methodological figures; no clone ranking or functional inference."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    res_dir=Path(res_dir);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    m=json.loads((res_dir/'run_manifest.json').read_text(encoding='utf-8'))
    stats=json.loads((res_dir/'statistical_summary.json').read_text(encoding='utf-8'))
    rows=sanitized_models(res_dir)
    with (out/'temporal_models_reader_copy.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    models={(r['model'],r['contrast']):r for r in rows}
    late='late_ge2022_vs_early_le2018';mid='mid_2019_2021_vs_early_le2018'
    def model(name,contrast=late):return models[(name,contrast)]
    figures=[];data={}
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'})
    def save(fig,stem,caption,values):
        fig.set_facecolor('white')
        for ext in ('png','pdf','svg'):fig.savefig(out/(stem+'.'+ext),dpi=300,facecolor='white')
        plt.close(fig);figures.append((stem,caption));data[stem]=values
    fig,ax=plt.subplots(1,2,figsize=(11,5),layout='constrained')
    labels=['QC passing','Metadata eligible','Deduplicated universe','C1 union']
    values=[m['pw_total_uuids'],m['pw_metadata_eligible_uuids'],m['unique_biosamples_universe'],m['c1_selected_total']]
    ax[0].barh(labels[::-1],values[::-1],color='#0072B2');ax[0].set(xlabel='Repository records',title='a  Selection denominators')
    for i,v in enumerate(values[::-1]):ax[0].text(v+1500,i,f'{v:,}',va='center',fontsize=9)
    ax[0].set_xlim(0,max(values)*1.25)
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter
    ax[0].xaxis.set_major_locator(MaxNLocator(4))
    ax[0].xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    statuses=m['c1_status_counts'];sl=['Reported detection','Reported non-detection','Indeterminate'];sv=[statuses[k] for k in ('detected_reported','not_detected_reported','indeterminate')]
    ax[1].barh(sl[::-1],sv[::-1],color='#555555');ax[1].set(xlabel='C1 records',title='b  Report-call availability')
    for i,v in enumerate(sv[::-1]):ax[1].text(v+400,i,f'{v:,}',va='center')
    ax[1].set_xlim(0,max(sv)*1.25)
    save(fig,'Figure1_denominators','Figure 1. Selection and call denominators. Counts refer to records; deduplicated records include entries lacking standard BioSample identifiers.',dict(selection=dict(zip(labels,values)),call_counts=dict(zip(sl,sv))))
    names=['MH_Stratified_BioProject_x_ST','MH_BioProject_x_ST_LeaveOut_PRJNA288601']
    # Resolve audited historical model spelling explicitly below.
    available={r['model'] for r in rows}
    if names[1] not in available:
        candidates=[n for n in available if 'LeaveOut_PRJNA288601' in n and 'BioProject_x_ST' in n and 'Source' not in n]
        if len(candidates)!=1:raise ValueError('Cannot uniquely resolve project×ST leave-out model: '+repr(candidates))
        names[1]=candidates[0]
    selected=[model(n,c) for c in (late,mid) for n in names]
    fig,ax=plt.subplots(figsize=(11,6),layout='constrained');ys=np.arange(len(selected))
    textlabels=[]
    for y,r in zip(ys,selected):
        a,lo,hi=[100*float(r[k]) for k in ('ard','ard_lo','ard_hi')]
        ax.errorbar(a,y,xerr=[[a-lo],[hi-a]],fmt='o',color='#0072B2',capsize=4)
        ax.scatter(100*float(r['same_support_crude_ard']),y,marker='D',color='#333333')
        textlabels.append(('Late' if r['contrast']==late else 'Middle')+' vs early; '+('excluding umbrella' if 'LeaveOut' in r['model'] else 'all projects')+f"\nn={int(r['n_analyzed']):,}; k={r['both_arm_strata']}; informative={r['informative_strata']}")
    ax.set_yticks(ys,textlabels);ax.invert_yaxis();ax.axvline(0,color='#888888',ls='--');ax.set(xlabel='Reported-detection difference (percentage points)',title='Matched-support comparisons')
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([],[],marker='o',color='#0072B2',label='MH difference: Sato 95% CI'),Line2D([],[],marker='D',color='#333333',ls='',label='Crude difference: identical support')],loc='lower right')
    save(fig,'Figure2_same_support','Figure 2. Crude and MH differences on identical supported records within each row. Sato intervals are not project-cluster intervals. Rows have different supports and weights; differences between rows cannot quantify a percentage explained.',selected)
    frames=[r for r in read_table(res_dir/'by_frame_period_summary.tsv') if r['period']=='ALL' and int(r['classifiable'])>0]
    frames.sort(key=lambda r:r['sampling_frame'])
    fig,ax=plt.subplots(figsize=(11,8),layout='constrained')
    for y,r in enumerate(frames):
        p,lo,hi=[100*float(r[k]) for k in ('prop','ci_lo','ci_hi')]
        ax.errorbar(p,y,xerr=[[p-lo],[hi-p]],fmt='s',color='#0072B2',capsize=3)
    import textwrap
    ax.set_yticks(range(len(frames)),['\n'.join(textwrap.wrap(r['sampling_frame'].replace('_',' '),40))+f" (n={int(r['classifiable']):,})" for r in frames]);ax.invert_yaxis();ax.set(xlim=(0,100),xlabel='Reported detection among classifiable records (%)',title='Sampling-frame descriptions (alphabetical order)')
    save(fig,'Figure3_sampling_frames','Figure 3. C1 Layer-A Tier-1 sampling-frame descriptions in alphabetical order, with record-level Wilson 95% intervals. These are not standardized frame comparisons or population prevalence estimates; intervals omit project dependence.',frames)
    support=stats['temporal_exposure_support'];t1=read_table(res_dir/'tier1_bioproject_summary.tsv');t1.sort(key=lambda r:r['BioProject'])
    fig,ax=plt.subplots(1,2,figsize=(12,8),layout='constrained')
    cats=['Late vs early','Middle vs early'];tot=[support[c]['both_period_n_all'] for c in (late,mid)];exc=[support[c]['both_period_n_excl_PRJNA288601'] for c in (late,mid)]
    y=np.arange(2);ax[0].barh(y-.18,tot,height=.32,color='#0072B2',label='All projects');ax[0].barh(y+.18,exc,height=.32,color='#555555',label='Excluding umbrella');ax[0].set_yticks(y,cats);ax[0].set(xlabel='Records in strata covering both periods',title='a  Exposure common support');ax[0].legend(loc='upper right')
    for i,(a,b) in enumerate(zip(tot,exc)):
        ax[0].text(a+60,i-.18,f'{a:,}',va='center');ax[0].text(b+60,i+.18,f'{b:,}',va='center')
    ax[0].set_xlim(0,max(tot)*1.25)
    left=np.zeros(len(t1));y=np.arange(len(t1))
    for col,label,color,hatch in [('early_n','≤2018','#777777',''),('mid_n','2019–2021','#0072B2','//'),('late_n','≥2022','#E69F00','..')]:
        vals=[int(r[col]) for r in t1];ax[1].barh(y,vals,left=left,label=label,color=color,hatch=hatch);left+=vals
    ax[1].set_yticks(y,[r['BioProject'] for r in t1]);ax[1].invert_yaxis();ax[1].set(xlabel='Selected Tier-1 records',title='b  Period coverage by project');ax[1].legend(loc='lower right')
    save(fig,'Figure4_temporal_support','Figure 4. Exposure common support and Tier-1 period coverage. Bars describe separate supports, not a nested funnel. Period counts include all selected project records; common-support counts exclude indeterminate calls.',dict(support=support,projects=t1))
    (out/'figure_data.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    # Preserve the original manuscript structure, changing only authorized claims and obsolete figure references.
    original_path=res_dir/'deliverables/Manuscript_Draft_EN.md'
    if original_path.is_file() and m['c1_selected_total']==35188:
        original=original_path.read_text(encoding='utf-8')
    else:
        primary=model(names[0]);excluded=model(names[1])
        original=('# Aggregate repository audit\n\n## Methods\n'
                  'This report summarizes repository-reported calls. Temporal contrasts are exploratory. '
                  'MH analytic intervals do not account for project dependence.\n\n## Results\n'
                  f"The selected set contains {m['c1_selected_total']:,} records. "
                  f"The early/late project×ST analysis uses {int(primary['n_analyzed']):,} records, "
                  f"compared with {int(excluded['n_analyzed']):,} after excluding the umbrella project.\n")
    import re
    original=re.sub(r'; Fig\. [^)]*','',original)
    original=re.sub(r'\(Fig\. [^)]*\)','',original)
    original=original.split('## Figure Legends')[0]
    original=original.replace('95%%','95%').replace('50%%','50%')
    original=re.sub(r'ARD ([+-]?\d+\.\d+)%',r'ARD \1 pp',original)
    original=original.replace('unique BioSamples','deduplicated records')
    original=original.replace('same-support unadjusted ARD 31.5%','same-support unadjusted ARD +31.5 pp')
    original=re.sub(r' Similarly, within-clone post-2022 comparisons.*?longitudinal representation\.','',original)
    original=original.replace('In the deduplicated universe, relative shares among the four largest hospital clones shifted markedly across calendar periods .','')
    # Suppress obsolete clone-specific results rather than present a new clone ranking.
    lines=original.splitlines();kept=[];skip=False
    for line in lines:
        if line.startswith('### '): skip=any(w in line.lower() for w in ('clone','clonal'))
        elif line.startswith('## '):skip=False
        if not skip:kept.append(line)
    en='\n'.join(kept).strip()
    # Invalid ST-only clustering diagnostics are not rendered in manuscript tables.
    en=en.replace('exact Mantel-Haenszel pooling','Mantel-Haenszel pooling')
    en+='\n\n## Audit correction: estimands, clustering and external references\n\n'
    if m['c1_selected_total']==35188:
        en+='C1 is the union of the two selection layers (35,188 records). The frozen C2 v2 expanded set contains 41,864 records after adding 6,676 net-new benchmark records. Of 10,087 records in the nine benchmark projects, 3,411 already occur in C1. C2 is therefore not independent of C1. The benchmark projects are descriptive external references by sampling frame and period coverage; no expanded-set temporal model is used. None spans both the early and late windows.\n\n'
    en+='ST-only strata may contain multiple projects. Historical ST-only effective project counts, dominant-project weights and project-cluster bootstrap intervals are withdrawn because the implementation assigned each entire stratum to one project. Non-cluster MH point estimates and analytic intervals have a different interpretation and do not account for project dependence. The project×ST estimates are not affected by that assignment defect, but their cluster intervals remain sensitive to limited effective project counts. We do not treat analytic significance as evidence of independent replication.\n\n'
    en+='The revised Figures 1–4 show denominators, same-support contrasts, sampling-frame descriptions and period support, respectively. They replace the previous figure set. The reference report is supplied separately. Historical production provenance is incomplete; this aggregate-only report rebuild records input hashes and rendering software without claiming to reconstruct the old production environment.\n\n'
    en+='## Revised figure legends\n\n'+'\n\n'.join(cap for _,cap in figures)+'\n'
    zh='# C1 稿件与图表修订说明\n\n主分析维持 C1 35,188 条；C2 41,864 条仅作描述性参照，其中九项目 10,087 条与 C1 重叠 3,411 条，净新增 6,676 条。\n\nST-only 的历史有效项目数、主导项目权重和项目聚类 Bootstrap 区间撤回，不在本版图文引用；项目×ST 主模型不受该归属错误影响，但少量有效项目使聚类区间仍可能不稳定。各行同支持粗略与校正结果可并列，跨行的样本和权重改变不能解释为“解释了多少百分比”。\n\n本轮仅从冻结 v2 聚合表重建报告，未重跑生产统计或取数。旧运行缺失的代码、输入和缓存绑定不作事后伪回填。图 1–4 分别展示分母、同支持比较、采样框架和跨期覆盖，替代旧版图号。\n'
    write_reports(out,en,zh,'C1 aggregate audit revision',figures)
    return dict(figures_built=4,deliverables_dir=str(out),matplotlib=matplotlib.__version__)

def create_deliverables(res_dir):
    res_dir=Path(res_dir)
    m=json.loads((res_dir/'run_manifest.json').read_text(encoding='utf-8'))
    if m.get('include_benchmarks'):return create_reference_report(res_dir)
    return rebuild_c1(res_dir,res_dir/'deliverables_revision')
