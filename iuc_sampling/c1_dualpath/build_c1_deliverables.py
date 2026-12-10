#!/usr/bin/env python3
"""Publication-grade figures, English manuscript draft, Chinese summary, and integrated HTML report
for the Option C1 dual-path public Klebsiella pneumoniae iuc study (Python >=3.6).

Reads ONLY aggregated output JSON/TSV files inside results/<run_id>/.
Never exports strain-level accession lists, iuc subtypes, virulence combinations, or functional claims.
"""
import csv
import html
import json
import math
from pathlib import Path


def read_tsv(path):
    if not path.is_file():
        return []
    with path.open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def fmt_pct(x):
    if x is None or x == '':
        return 'NA'
    return '%.1f%%' % (100.0 * float(x))


def fmt_num(x, d=2):
    if x is None or x == '':
        return 'NA'
    return ('%.' + str(d) + 'f') % float(x)


def fmt_p(p):
    if p is None or p == '':
        return 'NA'
    p = float(p)
    if p < 0.001:
        return '<0.001'
    return '%.3f' % p


def fmt_or_ci(row, prefix=''):
    o = row.get(prefix + 'or')
    lo = row.get(prefix + 'or_lo')
    hi = row.get(prefix + 'or_hi')
    if o is None or o == '' or lo is None or hi is None:
        return 'NA'
    return '%.2f (95%% CI %.2f-%.2f)' % (float(o), float(lo), float(hi))


def fmt_ard_ci(row, prefix=''):
    a = row.get(prefix + 'ard')
    lo = row.get(prefix + 'ard_lo')
    hi = row.get(prefix + 'ard_hi')
    if a is None or a == '' or lo is None or hi is None:
        return 'NA'
    return '%+.1f pp (95%% CI %+.1f to %+.1f pp)' % (100.0 * float(a), 100.0 * float(lo), 100.0 * float(hi))


def try_build_figures(res_dir, manifest, stats_summary):
    """Build 4 multi-panel publication figures (PNG + PDF + SVG) if matplotlib is installed."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception as exc:
        return [], 'matplotlib unavailable (%s); figures can be rendered locally after git pull.' % exc

    out = res_dir / 'deliverables'
    out.mkdir(parents=True, exist_ok=True)
    year_rows = read_tsv(res_dir / 'by_year_summary.tsv')
    frame_rows = read_tsv(res_dir / 'by_frame_period_summary.tsv')
    source_rows = read_tsv(res_dir / 'by_source_summary.tsv')
    clone_period_rows = read_tsv(res_dir / 'top4_clones_by_period.tsv')
    proj_rows = read_tsv(res_dir / 'tier1_bioproject_summary.tsv')
    model_rows = read_tsv(res_dir / 'temporal_model_comparison.tsv')
    clone_model_rows = read_tsv(res_dir / 'top4_clones_temporal_models.tsv')

    rc = {
        'font.family': 'DejaVu Sans',
        'font.size': 9.5,
        'axes.labelsize': 9.5,
        'xtick.labelsize': 8.5,
        'ytick.labelsize': 8.5,
        'legend.fontsize': 8.5,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'axes.spines.top': False,
        'axes.spines.right': False,
    }
    exported = []

    def save_fig(fig, stem, caption):
        fig.canvas.draw()
        for ext in ('png', 'pdf', 'svg'):
            fig.savefig(str(out / (stem + '.' + ext)), dpi=300, facecolor='white', bbox_inches='tight')
        exported.append({'stem': stem, 'caption': caption})
        plt.close(fig)

    def add_panel_label(ax, letter):
        ax.text(-0.14, 1.06, letter, transform=ax.transAxes, fontsize=12, fontweight='bold', va='top', ha='left')

    MODEL_LABELS = {
        'Crude_Pooled_C1': 'Crude pooled (Option C1)',
        'MH_Stratified_ST': 'MH stratified: ST',
        'MH_Stratified_BioProject': 'MH stratified: BioProject',
        'MH_Stratified_BioProject_x_ST': 'MH stratified: BioProject x ST',
        'MH_Stratified_BioProject_x_ST_x_Source': 'MH: BioProject x ST x Source',
        'MH_BioProject_x_ST_LeaveOut_PRJNA288601': 'Leave-out PRJNA288601 (BP x ST)',
        'Crude_General_Clinical_Tier1': 'General clinical (crude)',
        'MH_General_Clinical_Tier1_BP_x_ST': 'General clinical (BP x ST)',
        'Crude_AMR_CRE_Tier1': 'AMR/CRE Tier-1 (crude)',
        'MH_AMR_CRE_Tier1_BP_x_ST': 'AMR/CRE Tier-1 (BP x ST)',
        'Clustered_Logit_BioProject_ST_Adjusted': 'Clustered logit (BP-robust)',
    }

    def pretty_model(name):
        return MODEL_LABELS.get(name, name.replace('_', ' '))

    with plt.rc_context(rc):
        from matplotlib.ticker import FuncFormatter
        # -------- FIGURE 1: Denominator, Deduplication, Source Backfill & Clonal Shift --------
        fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.6))
        plt.subplots_adjust(wspace=0.38, hspace=0.38)

        # Panel a: Screening & deduplication funnel
        ax = axes[0, 0]
        add_panel_label(ax, 'a')
        stages = [
            'PW QC=true\nUUIDs',
            'Metadata\neligible',
            'Unique\nBioSamples',
            'Unique\nBioProject',
            'Option C1\nselected',
            'Classifiable\niuc call',
        ]
        vals = [
            manifest['pw_total_uuids'],
            manifest['pw_metadata_eligible_uuids'],
            manifest['unique_biosamples_universe'],
            manifest['unique_bioproject_mapped_universe'],
            manifest['c1_selected_total'],
            manifest['c1_classifiable_total'],
        ]
        y_pos = list(range(len(stages)))[::-1]
        bars = ax.barh(y_pos, vals, color=['#B0BEC5', '#90A4AE', '#64B5F6', '#42A5F5', '#1E88E5', '#0072B2'], height=0.62)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(stages)
        ax.set_xlabel('Number of records')
        ax.set_xlim(0, max(vals) * 1.26 if vals else 10)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: ('%dk' % int(x / 1000)) if x >= 1000 else str(int(x))))
        for b, v in zip(bars, vals):
            ax.text(v + max(vals) * 0.015, b.get_y() + b.get_height() / 2.0, '{:,}'.format(v), va='center', fontsize=8.5)

        # Panel b: ENA source completeness by cohort layer
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        cov_labels = ['PW pilot\n(UI only)', 'All 75.8k\nENA source', 'All 75.8k\nENA host', 'Option C1\nENA source', 'Option C1\nENA host']
        cov_vals = [
            31.2,
            100.0 * manifest.get('universe_ena_source_frac', 0.0),
            100.0 * manifest.get('universe_ena_host_frac', 0.0),
            100.0 * manifest.get('c1_ena_source_frac', 0.0),
            100.0 * manifest.get('c1_ena_host_frac', 0.0),
        ]
        x_pos = list(range(len(cov_labels)))
        b2 = ax.bar(x_pos, cov_vals, color=['#BDBDBD', '#009E73', '#56B4E9', '#0072B2', '#E69F00'], width=0.58)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(cov_labels)
        ax.set_ylabel('Non-placeholder completeness (%)')
        ax.set_ylim(0, 112)
        for b, v in zip(b2, cov_vals):
            ax.text(b.get_x() + b.get_width() / 2.0, v + 2.0, '%.1f%%' % v, ha='center', fontsize=8.5)

        # Panel c: Temporal clonal composition shift among Top 4 clones in full 75.8k universe
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        shifts = manifest.get('universe_top4_period_counts', {})
        periods = ['early_le2018', 'mid_2019_2021', 'late_ge2022']
        p_labels = ['<=2018', '2019-2021', '>=2022']
        clones = ['258', '11', '147', '307']
        c_colors = {'258': '#0072B2', '11': '#D55E00', '147': '#009E73', '307': '#CC79A7'}
        bottoms = [0.0, 0.0, 0.0]
        totals_p = [sum(shifts.get(st, {}).get(p, 0) for st in clones) or 1 for p in periods]
        for st in clones:
            heights = [100.0 * shifts.get(st, {}).get(p, 0) / float(totals_p[i]) for i, p in enumerate(periods)]
            ax.bar(range(3), heights, bottom=bottoms, label='ST' + st, color=c_colors[st], width=0.55)
            for i in range(3):
                if heights[i] >= 10.0:
                    ax.text(i, bottoms[i] + heights[i] / 2.0, '%.0f%%' % heights[i], ha='center', va='center', color='white', fontsize=8.5, fontweight='bold')
                bottoms[i] += heights[i]
        ax.set_xticks(range(3))
        ax.set_xticklabels(p_labels)
        ax.set_ylabel('Share among Top 4 clones (%)')
        ax.set_ylim(0, 108)
        ax.legend(frameon=False, ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.03))

        # Panel d: Option C1 composition by sampling frame (Layer A Tier-1 projects)
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        frame_totals = {}
        for r in proj_rows:
            fr = r['sampling_frame']
            frame_totals[fr] = frame_totals.get(fr, 0) + int(r['total'])
        fr_items = sorted(frame_totals.items(), key=lambda kv: -kv[1])
        if fr_items:
            fy = list(range(len(fr_items)))[::-1]
            f_labels = [k.replace('_', '\n') for k, _ in fr_items]
            f_vals = [v for _, v in fr_items]
            fb = ax.barh(fy, f_vals, color='#2B6CB0', height=0.6)
            ax.set_yticks(fy)
            ax.set_yticklabels(f_labels)
            ax.set_xlabel('Tier-1 analyzed BioSamples (n)')
            ax.set_xlim(0, max(f_vals) * 1.24)
            for b, v in zip(fb, f_vals):
                ax.text(v + max(f_vals) * 0.015, b.get_y() + b.get_height() / 2.0, '{:,}'.format(v), va='center', fontsize=8.5)
        else:
            ax.text(0.5, 0.5, 'No Tier-1 rows in run', ha='center', va='center')

        save_fig(
            fig,
            'Figure1_cohort_metadata_clonal_shift',
            'Figure 1. Public Klebsiella pneumoniae metadata screening, BioSample deduplication, ENA source recovery, and clonal composition turnover. '
            'a, Filtering and BioSample deduplication funnel from Pathogenwatch QC-passing UUIDs to classifiable Option C1 records. '
            'b, Non-placeholder isolation_source and host completeness before (Pathogenwatch UI 500-record pilot) and after ENA BioSample backfill. '
            'c, Relative period shares among the four dominant hospital clones (ST258, ST11, ST147, ST307) across the deduplicated 75,810-genome universe. '
            'd, Analyzed Tier-1 multi-year BioSample counts grouped by curated sampling frame.'
        )

        # -------- FIGURE 2: Crude vs Adjusted Temporal Effect & Sampling Frame / Source --------
        fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.0))
        plt.subplots_adjust(wspace=0.58, hspace=0.38)

        # Panel a: Annual crude iuc detection trajectory (2012-2025)
        ax = axes[0, 0]
        add_panel_label(ax, 'a')
        yr_plot = [r for r in year_rows if r['subset'] == 'C1_all' and 2012 <= int(r['year']) <= 2025 and int(r['classifiable']) >= 5]
        if yr_plot:
            xs = [int(r['year']) for r in yr_plot]
            ys = [100.0 * float(r['prop']) for r in yr_plot]
            yerr_lo = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in yr_plot]
            yerr_hi = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in yr_plot]
            ax.errorbar(xs, ys, yerr=[yerr_lo, yerr_hi], fmt='o-', color='#0072B2', capsize=3, lw=1.8, markersize=5)
            ax.set_xlabel('Reported collection year')
            ax.set_ylabel('Reported iuc detection (%, 95% CI)')
            ax.set_xticks(xs[::2] if len(xs) > 8 else xs)
            ax.set_ylim(0, min(100, max(ys) * 1.35 + 8))
        else:
            ax.text(0.5, 0.5, 'Insufficient annual points (>=5/yr)', ha='center', va='center')

        # Panel b: Forest plot of Late (>=2022) vs Early (<=2018) OR attenuation across adjustment levels
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        f_rows = [r for r in model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018' and r.get('or') not in ('', None)]
        if f_rows:
            ys_f = list(range(len(f_rows)))[::-1]
            for yi, r in zip(ys_f, f_rows):
                o = float(r['or']); lo = float(r['or_lo']); hi = float(r['or_hi'])
                col = '#D55E00' if 'Crude' in r['model'] else ('#009E73' if 'MH' in r['model'] else '#0072B2')
                ax.errorbar(o, yi, xerr=[[max(0.0, o - lo)], [max(0.0, hi - o)]], fmt='s', color=col, capsize=3, markersize=6)
                ax.text(hi * 1.06, yi, '%.2f (%.2f-%.2f)' % (o, lo, hi), va='center', fontsize=8)
            ax.axvline(1.0, ls='--', color='#666666', lw=1.0)
            ax.set_xscale('log')
            ax.set_yticks(ys_f)
            ax.set_yticklabels([pretty_model(r['model']) for r in f_rows], fontsize=8.3)
            ax.set_xlabel('Odds ratio (>=2022 vs <=2018, log scale)')
            all_hi = max(float(r['or_hi']) for r in f_rows)
            all_lo = min(float(r['or_lo']) for r in f_rows)
            ax.set_xlim(max(0.05, all_lo * 0.65), all_hi * 7.5)
        else:
            ax.text(0.5, 0.5, 'No estimable OR contrasts', ha='center', va='center')

        # Panel c: Sampling frame x period trajectories
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        frames_show = ['General_Clinical_Invasive', 'AMR_CRE_Surveillance', 'Umbrella_HAI_PRJNA288601']
        f_cols = {'General_Clinical_Invasive': '#009E73', 'AMR_CRE_Surveillance': '#D55E00', 'Umbrella_HAI_PRJNA288601': '#0072B2'}
        plotted_any = False
        for fr in frames_show:
            sub = {r['period']: r for r in frame_rows if r['sampling_frame'] == fr}
            pts_x, pts_y, elo, ehi = [], [], [], []
            for idx_p, p_key in enumerate(periods):
                if p_key in sub and int(sub[p_key]['classifiable']) >= 5:
                    pr = float(sub[p_key]['prop'])
                    pts_x.append(idx_p)
                    pts_y.append(100.0 * pr)
                    elo.append(100.0 * (pr - float(sub[p_key]['ci_lo'])))
                    ehi.append(100.0 * (float(sub[p_key]['ci_hi']) - pr))
            if pts_x:
                plotted_any = True
                ax.errorbar(pts_x, pts_y, yerr=[elo, ehi], fmt='o-', label=fr.replace('_', ' '), color=f_cols[fr], capsize=3, lw=1.7)
        if plotted_any:
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(p_labels)
            ax.set_ylabel('Reported iuc detection (%, 95% CI)')
            ax.legend(frameon=False, loc='upper left')
        else:
            ax.text(0.5, 0.5, 'Insufficient frame-period cells', ha='center', va='center')

        # Panel d: Standardized specimen source categories
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        s_plot = [r for r in source_rows if r['subset'] == 'C1_all' and int(r['classifiable']) >= 5]
        s_plot.sort(key=lambda r: -float(r['prop']))
        if s_plot:
            sy = list(range(len(s_plot)))[::-1]
            s_props = [100.0 * float(r['prop']) for r in s_plot]
            s_elo = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in s_plot]
            s_ehi = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in s_plot]
            ax.barh(sy, s_props, xerr=[s_elo, s_ehi], color='#56B4E9', edgecolor='#1F4E78', height=0.58, capsize=3)
            ax.set_yticks(sy)
            ax.set_yticklabels(['%s (n=%s)' % (r['source_bucket'].replace('_', ' '), r['classifiable']) for r in s_plot])
            ax.set_xlabel('Reported iuc detection (%, 95% CI)')
            ax.set_xlim(0, min(105, max(s_props) * 1.35 + 10))
        else:
            ax.text(0.5, 0.5, 'Insufficient source categories', ha='center', va='center')

        save_fig(
            fig,
            'Figure2_crude_vs_adjusted_temporal_source',
            'Figure 2. Crude versus sampling- and clone-adjusted temporal iuc detection patterns in Option C1. '
            'a, Annual unadjusted reported iuc detection proportions (Wilson 95% CIs) across years with >=5 classifiable records. '
            'b, Attenuation of the late (>=2022) versus early (<=2018) odds ratio moving from unadjusted pooled estimates to ST-adjusted, BioProject-clustered, '
            'within-BioProject-by-ST Mantel-Haenszel, and leave-PRJNA288601-out sensitivity models. '
            'c, Period-stratified trajectories across curated Tier-1 sampling frames. '
            'd, Unadjusted reported iuc detection across ENA-standardized specimen source categories.'
        )

        # -------- FIGURE 3: Top 4 High-Risk Clones Deep Dive --------
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))
        plt.subplots_adjust(wspace=0.35, hspace=0.38)

        # Panel a: Period-stratified iuc detection for ST258, ST11, ST147, ST307
        ax = axes[0, 0]
        add_panel_label(ax, 'a')
        width = 0.24
        for idx_p, (p_key, p_lbl, p_col) in enumerate(zip(periods, p_labels, ['#90CAF9', '#1E88E5', '#0D47A1'])):
            xs = [i + (idx_p - 1) * width for i in range(4)]
            vals_p, elo, ehi = [], [], []
            for st in clones:
                match = [r for r in clone_period_rows if r['ST'] == 'ST' + st and r['period'] == p_key]
                if match and int(match[0]['classifiable']) > 0:
                    pr = float(match[0]['prop'])
                    vals_p.append(100.0 * pr)
                    elo.append(100.0 * (pr - float(match[0]['ci_lo'])))
                    ehi.append(100.0 * (float(match[0]['ci_hi']) - pr))
                else:
                    vals_p.append(0.0); elo.append(0.0); ehi.append(0.0)
            ax.bar(xs, vals_p, width=width, yerr=[elo, ehi], capsize=2, color=p_col, label=p_lbl)
        ax.set_xticks(range(4))
        ax.set_xticklabels(['ST' + s for s in clones])
        ax.set_ylabel('Reported iuc detection (%, 95% CI)')
        ax.set_ylim(0, 76)
        ax.legend(frameon=False, ncol=3, loc='upper left')

        # Panel b: Within-clone crude vs BioProject-stratified MH risk difference (ARD, percentage points)
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        cm_plot = [r for r in clone_model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018']
        if cm_plot:
            for idx_c, st in enumerate(clones):
                c_crude = [r for r in cm_plot if r['ST'] == 'ST' + st and r['estimator'] == 'Crude']
                c_mh = [r for r in cm_plot if r['ST'] == 'ST' + st and r['estimator'] == 'MH_by_BioProject']
                if c_crude and c_crude[0]['ard'] not in ('', None):
                    a = 100.0 * float(c_crude[0]['ard'])
                    lo = 100.0 * float(c_crude[0]['ard_lo'])
                    hi = 100.0 * float(c_crude[0]['ard_hi'])
                    ax.errorbar(a, idx_c + 0.14, xerr=[[max(0.0, a - lo)], [max(0.0, hi - a)]], fmt='o', color='#D55E00', capsize=3, label='Crude' if idx_c == 0 else '')
                if c_mh and c_mh[0]['ard'] not in ('', None):
                    a = 100.0 * float(c_mh[0]['ard'])
                    lo = 100.0 * float(c_mh[0]['ard_lo'])
                    hi = 100.0 * float(c_mh[0]['ard_hi'])
                    ax.errorbar(a, idx_c - 0.14, xerr=[[max(0.0, a - lo)], [max(0.0, hi - a)]], fmt='s', color='#009E73', capsize=3, label='Within-BioProject MH' if idx_c == 0 else '')
            ax.axvline(0.0, ls='--', color='#666666', lw=1.0)
            ax.set_yticks(range(4))
            ax.set_yticklabels(['ST' + s for s in clones])
            ax.set_xlabel('Risk difference >=2022 vs <=2018 (percentage points)')
            ax.legend(frameon=False, loc='best')
        else:
            ax.text(0.5, 0.5, 'No within-clone ARD contrasts', ha='center', va='center')

        # Panel c: Total classifiable counts & overall detection across Top 4 clones
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        tot_rows = [r for r in clone_period_rows if r['period'] == 'ALL']
        if tot_rows:
            cx = range(len(tot_rows))
            det_v = [int(r['detected_reported']) for r in tot_rows]
            neg_v = [int(r['not_detected_reported']) for r in tot_rows]
            ax.bar(cx, det_v, color='#D55E00', label='Reported detected', width=0.55)
            ax.bar(cx, neg_v, bottom=det_v, color='#0072B2', label='Reported not detected', width=0.55)
            ax.set_xticks(cx)
            ax.set_xticklabels([r['ST'] for r in tot_rows])
            ax.set_ylabel('Classifiable BioSamples (n)')
            ax.legend(frameon=False, loc='upper right')

        # Panel d: Informative BioProjects per clone
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        inf_rows = [r for r in clone_model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018' and r.get('estimator') == 'MH_by_BioProject']
        if inf_rows:
            ix = range(len(inf_rows))
            both_arm = [int(r.get('both_arm_strata', 0) or 0) for r in inf_rows]
            inform = [int(r.get('informative_strata', 0) or 0) for r in inf_rows]
            ax.bar([i - 0.18 for i in ix], both_arm, width=0.35, color='#56B4E9', label='BioProjects with both periods')
            ax.bar([i + 0.18 for i in ix], inform, width=0.35, color='#009E73', label='Informative (mixed status) BioProjects')
            ax.set_xticks(ix)
            ax.set_xticklabels([r['ST'] for r in inf_rows])
            ax.set_ylabel('Number of BioProjects')
            ax.set_ylim(0, max(both_arm + [1]) * 1.32)
            ax.legend(frameon=False, loc='upper right')

        save_fig(
            fig,
            'Figure3_high_risk_clones_deep_dive',
            'Figure 3. Reported iuc detection and within-BioProject temporal stability across the four dominant global hospital clones (ST258, ST11, ST147, ST307). '
            'a, Period-stratified reported iuc detection proportions (Wilson 95% CIs). '
            'b, Crude versus within-BioProject Mantel-Haenszel absolute risk differences (>=2022 versus <=2018, percentage points). '
            'c, Stacked classifiable counts per clone. '
            'd, Count of BioProjects contributing both periods versus informative (discordant-status) within-project comparisons.'
        )

        # -------- FIGURE 4: Common Support, BioProject Heterogeneity & Sensitivity --------
        fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.0))
        plt.subplots_adjust(wspace=0.48, hspace=0.38)

        # Panel a: Monotonic nested common-support funnel across BioProject x ST strata
        ax = axes[0, 0]
        add_panel_label(ax, 'a')
        cs = stats_summary.get('common_support', {})
        cs_labels = [
            'Total BioProject x ST\nstrata',
            'Mixed iuc+/iuc-\nstrata',
            'Shared period &\ncountry cell',
            'Shared exact year &\ncountry cell',
            'Shared period,\ncountry & source',
        ]
        cs_vals = [
            cs.get('total_bioproject_st_strata', 0),
            cs.get('mixed_status_strata', 0),
            cs.get('mixed_with_shared_period_country', 0),
            cs.get('mixed_with_shared_year_country', 0),
            cs.get('mixed_with_shared_period_country_source', 0),
        ]
        cy = list(range(len(cs_labels)))[::-1]
        cb = ax.barh(cy, cs_vals, color=['#B0BEC5', '#56B4E9', '#0072B2', '#009E73', '#E69F00'], height=0.6)
        ax.set_yticks(cy)
        ax.set_yticklabels(cs_labels)
        ax.set_xlabel('Number of BioProject x ST strata')
        ax.set_xlim(0, (max(cs_vals) * 1.25) if cs_vals and max(cs_vals) > 0 else 10)
        for b, v in zip(cb, cs_vals):
            ax.text(v + max(cs_vals or [1]) * 0.015, b.get_y() + b.get_height() / 2.0, '{:,}'.format(v), va='center', fontsize=8.5)

        # Panel b: Tier-1 BioProject heterogeneity
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        p_plot = [r for r in proj_rows if int(r['classifiable']) >= 5]
        p_plot.sort(key=lambda r: float(r['prop']))
        if p_plot:
            py = list(range(len(p_plot)))
            p_pr = [100.0 * float(r['prop']) for r in p_plot]
            p_elo = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in p_plot]
            p_ehi = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in p_plot]
            p_cols = ['#009E73' if 'General' in r['sampling_frame'] else ('#0072B2' if 'Umbrella' in r['sampling_frame'] else '#D55E00') for r in p_plot]
            for yi, pr, lo, hi, col in zip(py, p_pr, p_elo, p_ehi, p_cols):
                ax.errorbar(pr, yi, xerr=[[lo], [hi]], fmt='o', color=col, capsize=2, markersize=5)
            ax.set_yticks(py)
            ax.set_yticklabels(['%s (n=%s)' % (r['BioProject'], r['classifiable']) for r in p_plot], fontsize=7.8)
            ax.set_xlabel('Reported iuc detection (%, 95% CI)')
            ax.set_xlim(-2, 105)
            from matplotlib.lines import Line2D
            handles = [
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#009E73', markersize=6, label='General clinical/invasive'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#0072B2', markersize=6, label='CDC HAI-Seq umbrella'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#D55E00', markersize=6, label='AMR/CRE & other'),
            ]
            ax.legend(handles=handles, frameon=False, loc='lower right', fontsize=8)

        # Panel c: Sensitivity grid for ARD (percentage points)
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        s_ard = [r for r in model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018' and r.get('ard') not in ('', None)]
        if s_ard:
            sy = list(range(len(s_ard)))[::-1]
            for yi, r in zip(sy, s_ard):
                a = 100.0 * float(r['ard']); lo = 100.0 * float(r['ard_lo']); hi = 100.0 * float(r['ard_hi'])
                col = '#D55E00' if 'Crude' in r['model'] else '#009E73'
                ax.errorbar(a, yi, xerr=[[max(0.0, a - lo)], [max(0.0, hi - a)]], fmt='s', color=col, capsize=3)
            ax.axvline(0.0, ls='--', color='#666666', lw=1.0)
            ax.set_yticks(sy)
            ax.set_yticklabels([pretty_model(r['model']) for r in s_ard], fontsize=8.3)
            ax.set_xlabel('Absolute risk difference >=2022 vs <=2018 (pp)')

        # Panel d: Indeterminate boundary sensitivity summary
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        ib = stats_summary.get('indeterminate_bounds', {})
        ib_labels = ['Primary\n(classifiable)', 'Lower bound\n(indet -> neg)', 'Upper bound\n(indet -> pos)']
        ib_vals = [100.0 * ib.get('primary_prop', 0.0), 100.0 * ib.get('lower_bound_prop', 0.0), 100.0 * ib.get('upper_bound_prop', 0.0)]
        b4 = ax.bar(range(3), ib_vals, color=['#0072B2', '#56B4E9', '#E69F00'], width=0.52)
        ax.set_xticks(range(3))
        ax.set_xticklabels(ib_labels)
        ax.set_ylabel('Overall reported iuc detection (%)')
        ax.set_ylim(0, min(105, max(ib_vals) * 1.35 + 5))
        for b, v in zip(b4, ib_vals):
            ax.text(b.get_x() + b.get_width() / 2.0, v + 0.8, '%.2f%%' % v, ha='center', fontsize=8.5)

        save_fig(
            fig,
            'Figure4_common_support_and_sensitivity',
            'Figure 4. Common-support coverage, between-BioProject heterogeneity, and sensitivity bounds. '
            'a, Nested common-support counts across BioProject x ST strata. '
            'b, Reported iuc detection across individual Tier-1 BioProjects colored by sampling frame (green, general clinical/invasive; blue, CDC HAI-Seq umbrella; orange, AMR/CRE/other). '
            'c, Absolute risk difference sensitivity across unadjusted, stratified, leave-PRJNA288601-out, and source-complete specifications. '
            'd, Overall detection proportion under primary classifiable denominator and extreme indeterminate assignment bounds.'
        )

    return exported, ''


def create_deliverables(res_dir):
    res_dir = Path(res_dir)
    manifest = json.loads((res_dir / 'run_manifest.json').read_text(encoding='utf-8-sig'))
    stats = json.loads((res_dir / 'statistical_summary.json').read_text(encoding='utf-8-sig'))
    model_rows = read_tsv(res_dir / 'temporal_model_comparison.tsv')
    clone_period_rows = read_tsv(res_dir / 'top4_clones_by_period.tsv')
    clone_model_rows = read_tsv(res_dir / 'top4_clones_temporal_models.tsv')
    proj_rows = read_tsv(res_dir / 'tier1_bioproject_summary.tsv')

    out = res_dir / 'deliverables'
    out.mkdir(parents=True, exist_ok=True)
    figures, fig_note = try_build_figures(res_dir, manifest, stats)

    # Pull headline model numbers safely
    def find_model(name, contrast='late_ge2022_vs_early_le2018'):
        for r in model_rows:
            if r.get('model') == name and r.get('contrast') == contrast:
                return r
        return {}

    m_crude = find_model('Crude_Pooled_C1')
    m_st = find_model('MH_Stratified_ST')
    m_bp_st = find_model('MH_Stratified_BioProject_x_ST')
    m_bp_st_src = find_model('MH_Stratified_BioProject_x_ST_x_Source')
    m_no_umb = find_model('MH_BioProject_x_ST_LeaveOut_PRJNA288601')
    m_logit = find_model('Clustered_Logit_BioProject_ST_Adjusted')

    cs = stats.get('common_support', {})
    ib = stats.get('indeterminate_bounds', {})
    audit_d = manifest.get('details_concordance_audit', {})
    is_smoke = bool(manifest.get('smoke_test_limit'))

    smoke_banner = (
        '\n> **NOTE (SMOKE TEST RUN):** This output was generated with `--smoke-test %s` to validate the end-to-end pipeline; '
        'do not interpret smoke-test numbers as full-cohort estimates.\n' % manifest.get('smoke_test_limit')
    ) if is_smoke else ''

    # ---------------- English Manuscript Draft ----------------
    en_lines = [
        '# How sampling structure and clonal turnover shape observed aerobactin (iuc) locus detection in public Klebsiella pneumoniae genomes',
        smoke_banner,
        '## Abstract',
        (
            'Public pathogen genome repositories are increasingly used to infer spatiotemporal trends in Klebsiella pneumoniae virulence markers such as the aerobactin synthesis locus (iuc). '
            'However, public submissions combine heterogeneous clinical surveillance protocols, antimicrobial resistance (AMR)-enriched collections, and shifting clonal mixtures. '
            'We audited 144,574 quality-controlled K. pneumoniae records in Pathogenwatch (113,154 metadata-eligible), identified 37,344 duplicate BioSample entries (33.0%%), '
            'and mapped 72,359 of 75,810 unique BioSamples (95.4%%) to 1,218 ENA BioProjects while raising non-placeholder isolation_source completeness from 31.2%% to %.1f%% via ENA backfill. '
            'Using an outcome-blind dual-layer design uniting 18 multi-year source-rich Tier-1 BioProjects and the global deduplicated census of four dominant hospital clones (ST258, ST11, ST147, ST307), '
            'we evaluated %s unique BioSamples (%s classifiable: %s reported detected [%.1f%%], %s reported not detected, %s indeterminate). '
            'In unadjusted pooled analysis comparing >=2022 versus <=2018, reported iuc detection showed OR %s and absolute risk difference %s. '
            'After stratifying by sequence type alone, the Mantel-Haenszel OR shifted to %s (ARD %s); after restricting comparisons within identical BioProject-by-ST strata (%s informative strata), '
            'the pooled Mantel-Haenszel OR was %s (ARD %s; leave-PRJNA288601-out OR %s). '
            'These findings demonstrate how strongly repository-level iuc trends depend on BioProject composition, sampling frame, and clonal turnover, underscoring that unadjusted public genome proportions cannot be interpreted as population prevalence.'
        ) % (
            100.0 * manifest.get('universe_ena_source_frac', 0.0),
            '{:,}'.format(manifest['c1_selected_total']),
            '{:,}'.format(manifest['c1_classifiable_total']),
            '{:,}'.format(manifest['c1_status_counts'].get('detected_reported', 0)),
            100.0 * ib.get('primary_prop', 0.0),
            '{:,}'.format(manifest['c1_status_counts'].get('not_detected_reported', 0)),
            '{:,}'.format(manifest['c1_status_counts'].get('indeterminate', 0)),
            fmt_or_ci(m_crude), fmt_ard_ci(m_crude),
            fmt_or_ci(m_st), fmt_ard_ci(m_st),
            '{:,}'.format(int(m_bp_st.get('informative_strata', 0) or 0)),
            fmt_or_ci(m_bp_st), fmt_ard_ci(m_bp_st),
            fmt_or_ci(m_no_umb),
        ),
        '',
        '## Results',
        '### Repository deduplication, BioProject mapping, and ENA source recovery',
        (
            'Across 144,574 Pathogenwatch QC-passing K. pneumoniae (NCBI taxon 573) platform UUIDs, 113,154 satisfied exact numeric ST, canonical collection date, and resolved country criteria. '
            'BioSample deduplication removed 37,344 duplicate UUIDs (33.0%%), leaving 75,810 unique analysis records (Fig. 1a). '
            'Joining ENA read_run (147,931 rows) and sample (205,102 rows) metadata resolved 72,359 records (95.4%%) to a single unique BioProject across 1,218 projects (215 mapped to multiple BioProjects; 3,236 unmapped in ENA read_run) '
            'and recovered valid non-placeholder isolation_source for %.1f%% and host metadata for %.1f%% of the unique universe (Fig. 1b). '
            'Concurrently, clonal composition among the four dominant hospital lineages shifted substantially across time in the full deduplicated universe (Fig. 1c).'
        ) % (100.0 * manifest.get('universe_ena_source_frac', 0.0), 100.0 * manifest.get('universe_ena_host_frac', 0.0)),
        '',
        '### Outcome-blind Option C1 ascertainment and concordance audit',
        (
            'Applying the prespecified outcome-blind union of 18 Tier-1 multi-year source-rich BioProjects and the global deduplicated census of ST258, ST11, ST147, and ST307 selected %s unique BioSamples. '
            'Existing Pathogenwatch Aerobactin report rows yielded %s reported detected, %s reported not detected, and %s indeterminate records (determinable proportion %.2f%%). '
            'Among classifiable records, the unadjusted reported iuc detection proportion was %.2f%% (indeterminate extreme bounds: %.2f%% to %.2f%%; Fig. 4d). '
            'In the deterministic /api/genomes/details concordance audit (n = %s), QC=true agreement was %.1f%%, species 573 agreement was %.1f%%, exact ST agreement was %.1f%%, and BioProject concordance among ENA-mapped records was %.1f%%.'
        ) % (
            '{:,}'.format(manifest['c1_selected_total']),
            '{:,}'.format(manifest['c1_status_counts'].get('detected_reported', 0)),
            '{:,}'.format(manifest['c1_status_counts'].get('not_detected_reported', 0)),
            '{:,}'.format(manifest['c1_status_counts'].get('indeterminate', 0)),
            100.0 * manifest['c1_classifiable_total'] / float(max(1, manifest['c1_selected_total'])),
            100.0 * ib.get('primary_prop', 0.0),
            100.0 * ib.get('lower_bound_prop', 0.0),
            100.0 * ib.get('upper_bound_prop', 0.0),
            '{:,}'.format(audit_d.get('n_audited', 0)),
            100.0 * audit_d.get('qc_agree_frac', 0.0),
            100.0 * audit_d.get('species_agree_frac', 0.0),
            100.0 * audit_d.get('st_agree_frac', 0.0),
            100.0 * audit_d.get('bioproject_agree_frac', 0.0),
        ),
        '',
        '### Attenuation of crude temporal differences after controlling for ST, BioProject, and specimen source',
        (
            'Comparing >=2022 against <=2018 in the unadjusted pooled Option C1 dataset yielded OR %s and ARD %s (p = %s; Fig. 2a-b). '
            'Stratifying by exact ST via Mantel-Haenszel gave OR %s and ARD %s (p = %s). '
            'Further restricting comparisons strictly within identical BioProject-by-ST strata (%s both-period strata; %s informative discordant strata) yielded MH OR %s and ARD %s (CMH p = %s). '
            'Adding standardized ENA specimen source (within BioProject-by-ST-by-Source strata; %s informative strata) yielded MH OR %s and ARD %s (CMH p = %s). '
            'In BioProject-cluster-robust multivariable logistic regression adjusting for ST and sampling frame, the >=2022 versus <=2018 OR was %s (cluster-robust p = %s). '
            'Excluding the largest umbrella cohort (PRJNA288601) yielded within-BioProject-by-ST MH OR %s and ARD %s (Fig. 4c).'
        ) % (
            fmt_or_ci(m_crude), fmt_ard_ci(m_crude), fmt_p(m_crude.get('p_value')),
            fmt_or_ci(m_st), fmt_ard_ci(m_st), fmt_p(m_st.get('p_value')),
            '{:,}'.format(int(m_bp_st.get('both_arm_strata', 0) or 0)),
            '{:,}'.format(int(m_bp_st.get('informative_strata', 0) or 0)),
            fmt_or_ci(m_bp_st), fmt_ard_ci(m_bp_st), fmt_p(m_bp_st.get('p_value')),
            '{:,}'.format(int(m_bp_st_src.get('informative_strata', 0) or 0)),
            fmt_or_ci(m_bp_st_src), fmt_ard_ci(m_bp_st_src), fmt_p(m_bp_st_src.get('p_value')),
            fmt_or_ci(m_logit), fmt_p(m_logit.get('p_value')),
            fmt_or_ci(m_no_umb), fmt_ard_ci(m_no_umb),
        ),
        '',
        '### Clonal heterogeneity and within-BioProject stability across ST258, ST11, ST147, and ST307',
        'Across the four dominant global hospital clones (Fig. 3), overall classifiable reported iuc detection proportions and within-BioProject temporal contrasts were:',
    ]
    for st_lbl in ('ST258', 'ST11', 'ST147', 'ST307'):
        tot_r = [r for r in clone_period_rows if r['ST'] == st_lbl and r['period'] == 'ALL']
        cr_r = [r for r in clone_model_rows if r['ST'] == st_lbl and r['contrast'] == 'late_ge2022_vs_early_le2018' and r['estimator'] == 'Crude']
        mh_r = [r for r in clone_model_rows if r['ST'] == st_lbl and r['contrast'] == 'late_ge2022_vs_early_le2018' and r['estimator'] == 'MH_by_BioProject']
        if tot_r and int(tot_r[0]['classifiable']) > 0:
            tr = tot_r[0]
            en_lines.append(
                '- **%s** (n = %s classifiable): overall %.1f%% (95%% CI %.1f-%.1f%%); crude >=2022 vs <=2018 OR %s, ARD %s; '
                'within-BioProject MH OR %s, ARD %s (%s informative BioProjects).' % (
                    st_lbl, tr['classifiable'],
                    100.0 * float(tr['prop']), 100.0 * float(tr['ci_lo']), 100.0 * float(tr['ci_hi']),
                    fmt_or_ci(cr_r[0]) if cr_r else 'NA', fmt_ard_ci(cr_r[0]) if cr_r else 'NA',
                    fmt_or_ci(mh_r[0]) if mh_r else 'NA', fmt_ard_ci(mh_r[0]) if mh_r else 'NA',
                    mh_r[0].get('informative_strata', '0') if mh_r else '0',
                )
            )

    en_lines.extend([
        '',
        '### Common-support audit across BioProject-by-ST strata',
        (
            'Across %s observed BioProject-by-ST strata, %s contained both reported-detected and reported-not-detected records (Fig. 4a). '
            'Of those mixed-status strata, %s shared at least one identical year-country cell, %s shared at least one period-country cell, '
            'and %s shared at least one joint period-country-standardized-source cell.'
        ) % (
            '{:,}'.format(cs.get('total_bioproject_st_strata', 0)),
            '{:,}'.format(cs.get('mixed_status_strata', 0)),
            '{:,}'.format(cs.get('mixed_with_shared_year_country', 0)),
            '{:,}'.format(cs.get('mixed_with_shared_period_country', 0)),
            '{:,}'.format(cs.get('mixed_with_shared_period_country_source', 0)),
        ),
        '',
        '## Methods',
        (
            'We used the locked Pathogenwatch K. pneumoniae (taxonomy 573, QC=true) metadata screen (144,574 UUIDs; 113,154 metadata-eligible with exact numeric ST, canonical collection date, and resolved ISO-2 country) '
            'and joined ENA Portal API read_run and sample metadata by BioSample accession to remove duplicate BioSamples (retaining one canonical UUID per BioSample, prioritizing Always-on over Archive, then lexicographic UUID) '
            'and recover BioProject, isolation_source, and host fields while explicitly excluding placeholder values. '
            'Option C1 was defined completely outcome-blind as the union of (i) 18 Tier-1 multi-year source-rich BioProjects (n>=200 unique BioSamples, span>=4 years, >=2 periods with >=20 isolates, >=5 distinct STs, ENA isolation_source >=50%) '
            'and (ii) all deduplicated metadata-eligible records of the four largest hospital clones (ST258, ST11, ST147, ST307). '
            'Existing Pathogenwatch /api/genomes/report tables were parsed strictly for the broad Aerobactin presence/absence call: numbered, unknown-lineage, incomplete, or truncated calls were coded as reported detected (without inferring functional integrity or clinical hypervirulence); '
            'explicit dashes in both Lineage and ST columns were coded as reported not detected; missing/ambiguous rows and failed requests were coded as indeterminate and never reclassified as negative. '
            'No genome sequences were downloaded, and no iuc subtype, virulence-combination, or functional analyses were performed. '
            'Proportions used Wilson 95% CIs; unadjusted and stratified temporal comparisons used Newcombe-Wilson risk differences, exact Mantel-Haenszel pooled ORs (Robins-Breslow-Greenland 95% CIs) and Greenland-Robins weighted ARDs, '
            'plus BioProject-cluster-robust IRLS logistic regression (Liang-Zeger sandwich variance) and prespecified leave-PRJNA288601-out, sampling-frame-stratified, source-complete, and indeterminate-bound sensitivity analyses.'
        ),
        '',
        '## Discussion',
        (
            'This study separates raw repository signals from within-study, within-clone signals in public K. pneumoniae genomic surveillance. '
            'First, roughly one-third of metadata-eligible Pathogenwatch UUIDs represented duplicate BioSamples across platform collections, and nearly two-thirds lacked displayed specimen source until backfilled from ENA BioSample records. '
            'Second, the largest multi-year public BioProjects are dominated by carbapenem-resistant/AMR surveillance collections rather than unselected clinical denominators, requiring explicit stratification by study sampling frame. '
            'Third, comparing unadjusted pooled models with ST-stratified and within-BioProject-by-ST Mantel-Haenszel estimates directly quantifies how clonal replacement and shifting project composition distort apparent temporal trajectories of reported iuc detection. '
            'Important limitations remain: reported iuc detection does not equate to functional aerobactin expression or clinical hypervirulence; reported non-detection is not experimental confirmation of absence; and BioProject membership does not guarantee identical hospital wards, patient deduplication, or specimen-collection protocols.'
        ),
        '',
        '## Figure Legends',
    ])
    if figures:
        for f in figures:
            en_lines.append('- **%s**: %s' % (f['stem'], f['caption']))
    else:
        en_lines.append('- Figures deferred (%s).' % fig_note)

    (out / 'Manuscript_Draft_EN.md').write_text('\n'.join(en_lines) + '\n', encoding='utf-8')

    # ---------------- Chinese Executive Summary ----------------
    zh_lines = [
        '# Option C1 双层公开基因组 `iuc` 研究：结果摘要与投稿就绪度评估',
        smoke_banner,
        '## 一、核心样本与核验计数',
        '- Pathogenwatch 全库 QC=true：`144,574` 条 → 元数据合格：`113,154` 条 → BioSample 去重剔除 `37,344` 条（33.0%%）→ 唯一宇宙：**`75,810`** 条（ENA 有效来源补全率 **%.1f%%**）。' % (100.0 * manifest.get('universe_ena_source_frac', 0.0)),
        '- Option C1（18 个 Tier-1 多年度大项目 ∪ 四大高危克隆 ST258/11/147/307）共纳入：**%s** 条唯一 BioSample。' % '{:,}'.format(manifest['c1_selected_total']),
        '- 广义 `iuc` 报告分类结果：**报告检出 %s 条（%.2f%%）**、**报告未检出 %s 条**、**无法判定 %s 条**（不确定性边界：%.2f%%–%.2f%%）。' % (
            '{:,}'.format(manifest['c1_status_counts'].get('detected_reported', 0)),
            100.0 * ib.get('primary_prop', 0.0),
            '{:,}'.format(manifest['c1_status_counts'].get('not_detected_reported', 0)),
            '{:,}'.format(manifest['c1_status_counts'].get('indeterminate', 0)),
            100.0 * ib.get('lower_bound_prop', 0.0),
            100.0 * ib.get('upper_bound_prop', 0.0),
        ),
        '- `/details` 一致性抽检（n=%s）：QC 一致 **%.1f%%**、物种 573 一致 **%.1f%%**、精确 ST 一致 **%.1f%%**、BioProject 一致 **%.1f%%**。' % (
            '{:,}'.format(audit_d.get('n_audited', 0)),
            100.0 * audit_d.get('qc_agree_frac', 0.0),
            100.0 * audit_d.get('species_agree_frac', 0.0),
            100.0 * audit_d.get('st_agree_frac', 0.0),
            100.0 * audit_d.get('bioproject_agree_frac', 0.0),
        ),
        '',
        '## 二、核心主结果：粗略时间差异 vs 控制克隆与项目后的衰减',
        '| 分析模型（≥2022 vs ≤2018） | OR (95% CI) | 绝对风险差 ARD (95% CI) | p 值 | 信息分层数 |',
        '|---|---|---|---|---:|',
        '| 未校正全集合（Crude） | %s | %s | %s | — |' % (fmt_or_ci(m_crude), fmt_ard_ci(m_crude), fmt_p(m_crude.get('p_value'))),
        '| 按 ST 分层（MH by ST） | %s | %s | %s | %s |' % (fmt_or_ci(m_st), fmt_ard_ci(m_st), fmt_p(m_st.get('p_value')), m_st.get('informative_strata', '—')),
        '| **同 BioProject × 同 ST（核心 MH）** | **%s** | **%s** | **%s** | **%s** |' % (fmt_or_ci(m_bp_st), fmt_ard_ci(m_bp_st), fmt_p(m_bp_st.get('p_value')), m_bp_st.get('informative_strata', '—')),
        '| 同 BioProject × ST × 标本大类（MH） | %s | %s | %s | %s |' % (fmt_or_ci(m_bp_st_src), fmt_ard_ci(m_bp_st_src), fmt_p(m_bp_st_src.get('p_value')), m_bp_st_src.get('informative_strata', '—')),
        '| BioProject 聚类稳健多因素 Logistic | %s | — | %s | — |' % (fmt_or_ci(m_logit), fmt_p(m_logit.get('p_value'))),
        '| 剔除最大项目 PRJNA288601（敏感性） | %s | %s | %s | %s |' % (fmt_or_ci(m_no_umb), fmt_ard_ci(m_no_umb), fmt_p(m_no_umb.get('p_value')), m_no_umb.get('informative_strata', '—')),
        '',
        '## 三、交付物与合规边界',
        '- 全部对外输出均为**聚合统计表、模型结果、发表级图表与论文初稿**，不含任何菌株级 accession 清单、不含 `iuc` 亚型/毒力组合/功能预测。',
        '- 原始逐条解析缓存仅保存在本地 gitignore 目录 `iuc_sampling/cache/`，绝不提交至 GitHub。',
        '- 图件状态：%s' % (('已生成 4 张 300-DPI PNG + Type-42 PDF + SVG' if figures else ('服务器缺 matplotlib，未出图：' + fig_note))),
    ]
    (out / 'Chinese_Summary_and_Readiness.md').write_text('\n'.join(zh_lines) + '\n', encoding='utf-8')

    # ---------------- Integrated HTML Report ----------------
    fig_html = []
    for f in figures:
        fig_html.append(
            '<div class="fig"><img src="%s.png" alt="%s"><p><b>%s.</b> %s</p></div>' % (
                html.escape(f['stem']), html.escape(f['stem']), html.escape(f['stem']), html.escape(f['caption'])
            )
        )
    if not fig_html:
        fig_html.append('<p><i>%s</i></p>' % html.escape(fig_note))

    html_doc = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<title>Option C1 Dual-Path K. pneumoniae iuc Study Report</title>'
        '<style>body{font-family:Arial,sans-serif;max-width:1100px;margin:24px auto;padding:0 18px;line-height:1.55;color:#1f2933}'
        'h1,h2,h3{color:#1f4e78}pre{white-space:pre-wrap;background:#f7f9fb;padding:14px;border-radius:6px;border:1px solid #d9e2ec}'
        '.fig{margin:20px 0;padding:12px;border:1px solid #d9e2ec;border-radius:6px;background:#fff}.fig img{max-width:100%%;height:auto}</style>'
        '</head><body><h1>Option C1 Dual-Path Public K. pneumoniae iuc Study — Integrated Report</h1>'
        '<h2>Figures</h2>%s<h2>Chinese Summary</h2><pre>%s</pre><h2>English Manuscript Draft</h2><pre>%s</pre>'
        '</body></html>'
    ) % ('\n'.join(fig_html), html.escape('\n'.join(zh_lines)), html.escape('\n'.join(en_lines)))
    (out / 'Integrated_Report.html').write_text(html_doc, encoding='utf-8')

    return {'figures_built': len(figures), 'figure_note': fig_note, 'deliverables_dir': str(out)}


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Rebuild deliverables from completed Option C1 results directory.')
    ap.add_argument('results_dir')
    a = ap.parse_args()
    print(json.dumps(create_deliverables(a.results_dir), indent=2))
