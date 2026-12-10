#!/usr/bin/env python3
"""Publication-grade figures, audited English manuscript draft, Chinese summary, and HTML report
for the Option C1 dual-path public Klebsiella pneumoniae iuc metadata study (v2, Python >=3.6).

Reads ONLY aggregated output JSON/TSV files inside results/<run_id>/.
Never exports strain-level accession lists, iuc subtypes, virulence combinations, or functional claims.
"""
import csv
import html
import json
from pathlib import Path


def read_tsv(path):
    if not path.is_file():
        return []
    with path.open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def fmt_int(x):
    if x is None or x == '':
        return 'NA'
    return '{:,}'.format(int(float(x)))


def fmt_pct(x, d=1):
    if x is None or x == '':
        return 'NA'
    return ('%.' + str(d) + 'f%%') % (100.0 * float(x))


def fmt_p_clause(p, label='p'):
    if p is None or p == '':
        return label + ' not estimable'
    pv = float(p)
    if pv < 0.001:
        return '%s < 0.001' % label
    return '%s = %.3f' % (label, pv)


def fmt_p_cell(p):
    if p is None or p == '':
        return 'NE'
    pv = float(p)
    if pv < 0.001:
        return '<0.001'
    return '%.3f' % pv


def fmt_or_ci(row, prefix=''):
    o = row.get(prefix + 'or')
    lo = row.get(prefix + 'or_lo')
    hi = row.get(prefix + 'or_hi')
    if o is None or o == '' or lo is None or lo == '' or hi is None or hi == '':
        note = row.get('or_note') or ''
        if 'zero_reference_positives' in note:
            return 'not estimable (zero reference positives)'
        if 'zero_exposed_positives' in note:
            return 'not estimable (zero exposed positives)'
        if 'no_informative_strata' in note:
            return 'not estimable (no informative strata)'
        return 'not estimable'
    return '%.2f (95%% CI %.2f-%.2f)' % (float(o), float(lo), float(hi))


def fmt_ard_ci(row, prefix=''):
    a = row.get(prefix + 'ard')
    lo = row.get(prefix + 'ard_lo')
    hi = row.get(prefix + 'ard_hi')
    if a is None or a == '' or lo is None or lo == '' or hi is None or hi == '':
        return 'not estimable'
    return '%+.1f pp (95%% CI %+.1f to %+.1f pp)' % (100.0 * float(a), 100.0 * float(lo), 100.0 * float(hi))


def fmt_singular_plural(n, singular, plural):
    n_int = int(n or 0)
    return '%s %s' % ('{:,}'.format(n_int), singular if n_int == 1 else plural)


FRAME_LABELS = {
    'Umbrella_HAI_PRJNA288601': 'CDC HAI-Seq umbrella (PRJNA288601)',
    'AMR_CRE_Surveillance': 'AMR/CRE surveillance (8 projects)',
    'Carriage_Surveillance_ARCH': 'Community/hospital carriage (ARCH)',
    'Outbreak_Triggered_CRKP': 'Outbreak-triggered CRKP (2 projects)',
    'Hospital_HAI_Surveillance_EDSHAT': 'Hospital HAI surveillance (EDS-HAT)',
    'Unverified_BSI_PRJNA1438095': 'Unverified-protocol BSI (PRJNA1438095)',
    'Hospital_Clinical_Unverified': 'Hospital clinical, unverified protocol',
    'Veterinary_Surveillance': 'Veterinary surveillance (Vet-LIRN)',
    'Public_Health_HAI_Unverified': 'State PHL HAI, unverified protocol',
    'Invasive_Clinical_Surveillance': 'Neonatal invasive clinical (Kenya)',
}


def try_build_figures(res_dir, manifest, stats_summary):
    """Build 4 audited multi-panel publication figures (PNG + PDF + SVG) if matplotlib is installed."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.ticker import FuncFormatter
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
    sens_rows = read_tsv(res_dir / 'sensitivity_windows_and_cutoffs.tsv')

    rc = {
        'font.family': 'DejaVu Sans',
        'font.size': 9.2,
        'axes.labelsize': 9.2,
        'xtick.labelsize': 8.2,
        'ytick.labelsize': 8.2,
        'legend.fontsize': 8.0,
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
        'Crude_C1_LeaveOut_PRJNA288601': 'Crude excl. PRJNA288601',
        'MH_Stratified_ST': 'MH stratified: ST',
        'MH_Stratified_BioProject': 'MH stratified: BioProject',
        'MH_Stratified_BioProject_x_ST': 'MH stratified: BioProject x ST',
        'MH_Stratified_BioProject_x_ST_x_AnatomicalSource': 'MH: BP x ST x Anatomical source',
        'MH_BioProject_x_ST_LeaveOut_PRJNA288601': 'MH BP x ST (excl. PRJNA288601)',
        'MH_BioProject_x_ST_LeaveOut_PRJNA288601_and_PRJNA1438095': 'MH BP x ST (excl. 288601 & 1438095)',
        'MH_AMR_CRE_Tier1_BP_x_ST': 'AMR/CRE Tier-1 (BP x ST)',
        'Marginal_Logit_Top12ST_Frame_ClusterSE': 'Marginal logit (top-12 ST + frame, cluster SE)',
        'Marginal_Logit_Top12ST_Frame_LeaveOut_PRJNA288601': 'Marginal logit (excl. PRJNA288601)',
        'Window_2012_2024_MH_BP_x_ST': 'Window 2012-2024 (BP x ST)',
        'Window_2012_2024_MH_BP_x_ST_LeaveOut_PRJNA288601': 'Window 2012-2024 (excl. 288601)',
        'Cutoff_ge2020_vs_pre2020_MH_BP_x_ST': 'Cutoff >=2020 vs <=2019 (BP x ST)',
        'Cutoff_ge2020_vs_pre2020_MH_BP_x_ST_LeaveOut_PRJNA288601': 'Cutoff >=2020 (excl. 288601)',
    }

    def pretty_model(name):
        return MODEL_LABELS.get(name, name.replace('_', ' '))

    periods = ['early_le2018', 'mid_2019_2021', 'late_ge2022']
    p_labels = ['<=2018', '2019-2021', '>=2022']
    clones = ['258', '11', '147', '307']

    with plt.rc_context(rc):
        # -------- FIGURE 1: Screening Funnel, Same-Population ENA Completeness, Clonal Shift, Verified Frames --------
        fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8))
        plt.subplots_adjust(wspace=0.62, hspace=0.40)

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
        ax.set_xlim(0, max(vals) * 1.28 if vals else 10)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: ('%dk' % int(x / 1000)) if x >= 1000 else str(int(x))))
        for b, v in zip(bars, vals):
            ax.text(v + max(vals) * 0.015, b.get_y() + b.get_height() / 2.0, '{:,}'.format(v), va='center', fontsize=8.3)

        # Panel b: Same-population ENA metadata completeness (explicitly separating raw non-placeholder vs anatomical site)
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        cov_labels = [
            'Non-ph\nsource',
            'Anatom.\nsite',
            'Host',
            'Non-ph\nsource',
            'Anatom.\nsite',
            'Host',
        ]
        cov_vals = [
            100.0 * manifest.get('universe_ena_source_frac', 0.0),
            100.0 * manifest.get('universe_ena_anatomical_source_frac', manifest.get('universe_ena_source_frac', 0.0)),
            100.0 * manifest.get('universe_ena_host_frac', 0.0),
            100.0 * manifest.get('c1_ena_source_frac', 0.0),
            100.0 * manifest.get('c1_ena_anatomical_source_frac', manifest.get('c1_ena_source_frac', 0.0)),
            100.0 * manifest.get('c1_ena_host_frac', 0.0),
        ]
        x_pos = [0, 1, 2, 3.6, 4.6, 5.6]
        b2 = ax.bar(x_pos, cov_vals, color=['#56B4E9', '#009E73', '#E69F00', '#0072B2', '#00695C', '#D55E00'], width=0.68)
        ax.axvline(2.8, ls=':', color='#888888', lw=1.0)
        ax.text(1.0, 111, 'All 75.8k universe', ha='center', va='bottom', fontsize=8.2, fontweight='bold', color='#333333')
        ax.text(4.6, 111, 'Option C1*', ha='center', va='bottom', fontsize=8.2, fontweight='bold', color='#333333')
        ax.set_xticks(x_pos)
        ax.set_xticklabels(cov_labels, fontsize=8.0)
        ax.set_ylabel('Completeness (%)')
        ax.set_ylim(0, 119)
        for b, v in zip(b2, cov_vals):
            ax.text(b.get_x() + b.get_width() / 2.0, v + 2.0, '%.1f%%' % v, ha='center', fontsize=8.0)

        # Panel c: Temporal clonal composition shift among Top 4 clones in full 75.8k universe
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        shifts = manifest.get('universe_top4_period_counts', {})
        c_colors = {'258': '#0072B2', '11': '#D55E00', '147': '#009E73', '307': '#CC79A7'}
        bottoms = [0.0, 0.0, 0.0]
        totals_p = [sum(shifts.get(st, {}).get(p, 0) for st in clones) or 1 for p in periods]
        for st in clones:
            heights = [100.0 * shifts.get(st, {}).get(p, 0) / float(totals_p[i]) for i, p in enumerate(periods)]
            ax.bar(range(3), heights, bottom=bottoms, label='ST' + st, color=c_colors[st], width=0.55)
            for i in range(3):
                if heights[i] >= 10.0:
                    ax.text(i, bottoms[i] + heights[i] / 2.0, '%.0f%%' % heights[i], ha='center', va='center', color='white', fontsize=8.3, fontweight='bold')
                bottoms[i] += heights[i]
        ax.set_xticks(range(3))
        ax.set_xticklabels(['%s\n(n=%s)' % (pl, '{:,}'.format(tp)) for pl, tp in zip(p_labels, totals_p)])
        ax.set_ylabel('Share among Top 4 clones (%)')
        ax.set_ylim(0, 110)
        ax.legend(frameon=False, ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.03))

        # Panel d: Layer A Tier-1 BioSample counts by audited sampling frame
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        frame_totals = {}
        for r in proj_rows:
            fr = r['sampling_frame']
            frame_totals[fr] = frame_totals.get(fr, 0) + int(r['total'])
        fr_items = sorted(frame_totals.items(), key=lambda kv: -kv[1])
        if fr_items:
            fy = list(range(len(fr_items)))[::-1]
            f_labels = [FRAME_LABELS.get(k, k.replace('_', ' ')) for k, _ in fr_items]
            f_vals = [v for _, v in fr_items]
            f_cols = ['#0072B2' if 'Umbrella' in k else ('#D55E00' if 'AMR' in k or 'Outbreak' in k else ('#CC79A7' if 'Unverified' in k else '#009E73')) for k, _ in fr_items]
            fb = ax.barh(fy, f_vals, color=f_cols, height=0.62)
            ax.set_yticks(fy)
            ax.set_yticklabels(f_labels, fontsize=7.6)
            ax.set_xlabel('Layer A Tier-1 BioSamples (n = %s)' % '{:,}'.format(sum(f_vals)))
            ax.set_xlim(0, max(f_vals) * 1.28)
            for b, v in zip(fb, f_vals):
                ax.text(v + max(f_vals) * 0.015, b.get_y() + b.get_height() / 2.0, '{:,}'.format(v), va='center', fontsize=8.0)
        else:
            ax.text(0.5, 0.5, 'No Tier-1 rows', ha='center', va='center')

        save_fig(
            fig,
            'Figure1_cohort_metadata_clonal_shift',
            'Figure 1. Public Klebsiella pneumoniae metadata screening, BioSample deduplication, ENA metadata completeness, and clonal composition turnover. '
            'a, Filtering and BioSample deduplication funnel from Pathogenwatch QC-passing UUIDs to classifiable Option C1 records. '
            'b, ENA non-placeholder isolation_source, standardized anatomical specimen site (excluding host/setting-only and ambiguous labels), and host completeness within the deduplicated 75,810-genome universe (left) and Option C1 (right; *elevated in part by the Layer A >=50% source criterion). '
            'c, Relative period shares among the four dominant hospital clones (ST258, ST11, ST147, ST307) across the 75,810-genome universe. '
            'd, Layer A Tier-1 multi-year BioSample counts grouped by audited sampling frame (separating verified protocols from unverified-protocol cohorts).'
        )

        # -------- FIGURE 2: Annual Trajectory, Grouped OR Forest (with n & k_inf), Audited Frames, Source --------
        fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.4))
        plt.subplots_adjust(wspace=0.66, hspace=0.38)

        # Panel a: Annual unadjusted trajectory (2012-2025, explicitly showing C1 all vs excl. PRJNA288601!)
        ax = axes[0, 0]
        add_panel_label(ax, 'a')
        yr_all = [r for r in year_rows if r['subset'] == 'C1_all' and 2012 <= int(r['year']) <= 2025 and int(r['classifiable']) >= 5]
        yr_no288 = [r for r in year_rows if r['subset'] == 'C1_excl_PRJNA288601' and 2012 <= int(r['year']) <= 2025 and int(r['classifiable']) >= 5]
        if yr_all:
            xs = [int(r['year']) for r in yr_all]
            ys = [100.0 * float(r['prop']) for r in yr_all]
            elo = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in yr_all]
            ehi = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in yr_all]
            ax.errorbar(xs, ys, yerr=[elo, ehi], fmt='o-', color='#0072B2', capsize=2.5, lw=1.7, markersize=4.5, label='All Option C1')
        if yr_no288:
            xs2 = [int(r['year']) for r in yr_no288]
            ys2 = [100.0 * float(r['prop']) for r in yr_no288]
            elo2 = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in yr_no288]
            ehi2 = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in yr_no288]
            ax.errorbar(xs2, ys2, yerr=[elo2, ehi2], fmt='s--', color='#D55E00', capsize=2.5, lw=1.4, markersize=4.2, label='Excl. PRJNA288601')
        ax.axvspan(2024.5, 2025.6, color='#EEEEEE', alpha=0.8, zorder=0)
        ax.text(2025.0, 56, '2025\nrecent', ha='center', fontsize=7.5, color='#555555')
        ax.set_xlabel('Platform-reported year (2012-2025 window)')
        ax.set_ylabel('Unadjusted reported iuc detection (%, 95% CI)')
        ax.set_xticks(range(2012, 2026, 2))
        ax.set_ylim(0, 62)
        ax.legend(frameon=False, loc='upper left')

        # Panel b: Grouped Forest Plot of >=2022 vs <=2018 OR with explicit n and k_inf
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        keep_order = [
            'Crude_Pooled_C1',
            'Crude_C1_LeaveOut_PRJNA288601',
            'MH_Stratified_ST',
            'MH_Stratified_BioProject',
            'MH_Stratified_BioProject_x_ST',
            'MH_Stratified_BioProject_x_ST_x_AnatomicalSource',
            'MH_BioProject_x_ST_LeaveOut_PRJNA288601',
            'MH_BioProject_x_ST_LeaveOut_PRJNA288601_and_PRJNA1438095',
            'MH_AMR_CRE_Tier1_BP_x_ST',
            'Marginal_Logit_Top12ST_Frame_ClusterSE',
            'Marginal_Logit_Top12ST_Frame_LeaveOut_PRJNA288601',
        ]
        by_m = {r['model']: r for r in model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018'}
        f_rows = [by_m[m] for m in keep_order if m in by_m and by_m[m].get('or') not in ('', None)]
        if f_rows:
            ys_f = list(range(len(f_rows)))[::-1]
            for yi, r in zip(ys_f, f_rows):
                o = float(r['or']); lo = float(r['or_lo']); hi = float(r['or_hi'])
                col = '#D55E00' if 'Crude' in r['model'] else ('#0072B2' if 'Marginal' in r['model'] else ('#CC79A7' if 'LeaveOut' in r['model'] else '#009E73'))
                ax.errorbar(o, yi, xerr=[[max(0.0, o - lo)], [max(0.0, hi - o)]], fmt='s', color=col, capsize=2.8, markersize=5.5)
                k_txt = (', k=%s' % r['informative_strata']) if r.get('informative_strata') not in ('', None) else ''
                ax.text(hi * 1.07, yi, '%.2f (%.2f-%.2f) | n=%s%s' % (o, lo, hi, fmt_int(r['n_analyzed']), k_txt), va='center', fontsize=7.2)
            ax.axvline(1.0, ls='--', color='#666666', lw=1.0)
            ax.set_xscale('log')
            ax.set_yticks(ys_f)
            ax.set_yticklabels([pretty_model(r['model']) for r in f_rows], fontsize=7.6)
            ax.set_xlabel('Odds ratio (>=2022 vs <=2018, log scale)')
            all_hi = max(float(r['or_hi']) for r in f_rows)
            all_lo = min(float(r['or_lo']) for r in f_rows)
            ax.set_xlim(max(0.08, all_lo * 0.65), all_hi * 40.0)
        else:
            ax.text(0.5, 0.5, 'No estimable OR contrasts', ha='center', va='center')

        # Panel c: Audited sampling-frame period trajectories (separating ARCH, EDS-HAT, Unverified Taiwan BSI, AMR/CRE, Umbrella)
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        frames_show = [
            ('Umbrella_HAI_PRJNA288601', 'CDC HAI-Seq umbrella', '#0072B2', 'o-'),
            ('AMR_CRE_Surveillance', 'AMR/CRE (8 projects)', '#D55E00', 's-'),
            ('Unverified_BSI_PRJNA1438095', 'Unverified BSI (PRJNA1438095)', '#CC79A7', '^--'),
            ('Carriage_Surveillance_ARCH', 'Carriage (ARCH)', '#009E73', 'd-'),
            ('Hospital_HAI_Surveillance_EDSHAT', 'Hospital HAI (EDS-HAT)', '#56B4E9', 'v-'),
        ]
        for fr, lbl, col, sty in frames_show:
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
                ax.errorbar(pts_x, pts_y, yerr=[elo, ehi], fmt=sty, label=lbl, color=col, capsize=2.5, lw=1.6, markersize=4.8)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(p_labels)
        ax.set_ylabel('Unadjusted reported iuc detection (%, 95% CI)')
        ax.set_ylim(-2, 72)
        ax.legend(frameon=False, loc='upper right', fontsize=7.5)

        # Panel d: Audited standardized specimen source categories (unadjusted cross-project)
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        s_plot = [r for r in source_rows if r['subset'] == 'C1_all' and int(r['classifiable']) >= 5]
        s_plot.sort(key=lambda r: -float(r['prop']))
        if s_plot:
            sy = list(range(len(s_plot)))[::-1]
            s_props = [100.0 * float(r['prop']) for r in s_plot]
            s_elo = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in s_plot]
            s_ehi = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in s_plot]
            s_cols = ['#BDBDBD' if ('Missing' in r['source_bucket'] or 'Unspecified' in r['source_bucket'] or 'Ambiguous' in r['source_bucket']) else '#56B4E9' for r in s_plot]
            ax.barh(sy, s_props, xerr=[s_elo, s_ehi], color=s_cols, edgecolor='#1F4E78', height=0.58, capsize=2.5)
            ax.set_yticks(sy)
            ax.set_yticklabels(['%s (n=%s)' % (r['source_bucket'].replace('_', ' '), fmt_int(r['classifiable'])) for r in s_plot], fontsize=7.6)
            ax.set_xlabel('Unadjusted reported iuc detection (%, 95% CI)\n(anatomical site != clinical infection)')
            ax.set_xlim(0, min(105, max(s_props) * 1.35 + 8))
        else:
            ax.text(0.5, 0.5, 'Insufficient source categories', ha='center', va='center')

        save_fig(
            fig,
            'Figure2_crude_vs_adjusted_temporal_source',
            'Figure 2. Unadjusted versus stratified temporal iuc detection patterns across Option C1 models, audited sampling frames, and specimen source categories. '
            'a, Annual unadjusted reported iuc detection proportions (Wilson 95% CIs) across the 2012-2025 window (years with >=5 classifiable records; 2025 shaded as recent reporting window) for all Option C1 and excluding PRJNA288601. '
            'b, Odds ratios (>=2022 versus <=2018) across unadjusted, Mantel-Haenszel stratified, leave-PRJNA288601-out, and marginal clustered-logit specifications, annotated with analyzed sample size (n) and informative discordant strata (k). '
            'c, Unadjusted period trajectories separated by audited Tier-1 sampling frame. '
            'd, Unadjusted cross-project reported iuc detection across audited ENA specimen categories (grey bars denote missing, host/setting-only, unspecified, or ambiguous multi-site labels).'
        )

        # -------- FIGURE 3: Top 4 Clones (WITH Leave-PRJNA288601-Out & Dominant-Project Weight Share!) --------
        fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))
        plt.subplots_adjust(wspace=0.38, hspace=0.38)

        # Panel a: Period-stratified detection for ST258, ST11, ST147, ST307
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
        ax.set_ylabel('Unadjusted reported iuc detection (%, 95% CI)')
        ax.set_ylim(0, 76)
        ax.legend(frameon=False, ncol=3, loc='upper left')

        # Panel b: Crude vs Within-BP MH (Sato CI) vs Within-BP MH excl. PRJNA288601 (Sato CI)
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        cm_plot = [r for r in clone_model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018']
        if cm_plot:
            for idx_c, st in enumerate(clones):
                for est, dy, col, mk, lbl in [
                    ('Crude', 0.22, '#D55E00', 'o', 'Crude'),
                    ('MH_by_BioProject', 0.0, '#009E73', 's', 'Within-BP MH (Sato CI)'),
                    ('MH_by_BioProject_LeaveOut_PRJNA288601', -0.22, '#CC79A7', '^', 'Within-BP MH excl. PRJNA288601'),
                ]:
                    m = [r for r in cm_plot if r['ST'] == 'ST' + st and r['estimator'] == est]
                    if m and m[0]['ard'] not in ('', None):
                        a = 100.0 * float(m[0]['ard'])
                        lo = 100.0 * float(m[0]['ard_lo'])
                        hi = 100.0 * float(m[0]['ard_hi'])
                        ax.errorbar(a, idx_c + dy, xerr=[[max(0.0, a - lo)], [max(0.0, hi - a)]], fmt=mk, color=col, capsize=2.8, markersize=5.2, label=lbl if idx_c == 0 else '')
            ax.axvline(0.0, ls='--', color='#666666', lw=1.0)
            ax.set_yticks(range(4))
            ax.set_yticklabels(['ST' + s for s in clones])
            ax.set_ylim(-0.6, 3.6)
            ax.set_xlabel('Risk difference >=2022 vs <=2018 (pp, Sato/Newcombe 95% CI)')
            ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.48, 1.15), ncol=2, fontsize=7.4)
        else:
            ax.text(0.5, 0.5, 'No within-clone ARD contrasts', ha='center', va='center')

        # Panel c: Total classifiable counts per clone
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

        # Panel d: Informative BioProjects & Top-Project MH Weight Share (%)
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        inf_rows = [r for r in clone_model_rows if r.get('contrast') == 'late_ge2022_vs_early_le2018' and r.get('estimator') == 'MH_by_BioProject']
        if inf_rows:
            ix = range(len(inf_rows))
            both_arm = [int(r.get('both_arm_strata', 0) or 0) for r in inf_rows]
            inform = [int(r.get('informative_strata', 0) or 0) for r in inf_rows]
            ax.bar([i - 0.18 for i in ix], both_arm, width=0.35, color='#56B4E9', label='BioProjects with both periods')
            ax.bar([i + 0.18 for i in ix], inform, width=0.35, color='#009E73', label='Informative (mixed-status) BioProjects')
            for i, r in enumerate(inf_rows):
                top_w = float(r.get('top_project_weight_share') or 0.0) * 100.0
                top_id = r.get('top_project_id') or ''
                lbl_top = ('Top: %.0f%%\n(%s)' % (top_w, top_id[-6:])) if top_id else ''
                ax.text(i, max(both_arm[i], inform[i]) + 0.5, lbl_top, ha='center', va='bottom', fontsize=7.0, color='#333333')
            ax.set_xticks(ix)
            ax.set_xticklabels([r['ST'] for r in inf_rows])
            ax.set_ylabel('Number of BioProjects (>=2022 vs <=2018)')
            ax.set_ylim(0, max(both_arm + [1]) * 1.48)
            ax.legend(frameon=False, loc='upper right', fontsize=7.5)

        save_fig(
            fig,
            'Figure3_high_risk_clones_deep_dive',
            'Figure 3. Reported iuc detection and within-BioProject temporal comparisons across ST258, ST11, ST147, and ST307. '
            'a, Unadjusted period-stratified reported iuc detection proportions (Wilson 95% CIs). '
            'b, Crude versus within-BioProject Mantel-Haenszel absolute risk differences (>=2022 versus <=2018, Sato 1989 sparse-consistent 95% CIs) with and without PRJNA288601. '
            'c, Stacked classifiable counts per clone. '
            'd, Count of BioProjects spanning both periods versus informative mixed-status BioProjects, annotated with the dominant BioProject MH weight share.'
        )

        # -------- FIGURE 4: TRUE Temporal Common-Support, Tier-1 Heterogeneity, Same-Support ARD & Period Coverage --------
        fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.4))
        plt.subplots_adjust(wspace=0.56, hspace=0.40)

        # Panel a: TRUE Temporal Exposure Common-Support (NOT outcome-coexistence funnel!)
        ax = axes[0, 0]
        add_panel_label(ax, 'a')
        ts_el = stats_summary.get('temporal_exposure_support', {}).get('late_ge2022_vs_early_le2018', {})
        if ts_el:
            cs_labels = [
                'All BP x ST strata\n(unique BioProject)',
                'Both <=2018 & >=2022\n(all projects)',
                'Both periods + shared\ncountry cell',
                'Both periods + shared\ncountry & anatomical site',
                'Both <=2018 & >=2022\n(excl. PRJNA288601)',
                'Informative discordant\n(excl. PRJNA288601)',
            ]
            cs_vals = [
                ts_el.get('total_bioproject_st_strata', 0),
                ts_el.get('both_period_strata_all', 0),
                ts_el.get('both_period_shared_country_strata', 0),
                ts_el.get('both_period_shared_country_anatomical_source_strata', 0),
                ts_el.get('both_period_strata_excl_PRJNA288601', 0),
                ts_el.get('informative_discordant_strata_excl_PRJNA288601', 0),
            ]
            cy = list(range(len(cs_labels)))[::-1]
            cb = ax.barh(cy, cs_vals, color=['#B0BEC5', '#56B4E9', '#0072B2', '#009E73', '#E69F00', '#CC79A7'], height=0.60)
            ax.axhline(1.5, ls=':', color='#666666', lw=1.0)
            ax.set_yticks(cy)
            ax.set_yticklabels(cs_labels, fontsize=7.6)
            ax.set_xlabel('Number of BioProject x ST strata (>=2022 vs <=2018)')
            ax.set_xlim(0, max(cs_vals + [10]) * 1.26)
            for b, v in zip(cb, cs_vals):
                ax.text(v + max(cs_vals + [1]) * 0.015, b.get_y() + b.get_height() / 2.0, '{:,}'.format(v), va='center', fontsize=8.0)
        else:
            ax.text(0.5, 0.5, 'Temporal support summary unavailable', ha='center', va='center')

        # Panel b: Tier-1 BioProject heterogeneity with year span
        ax = axes[0, 1]
        add_panel_label(ax, 'b')
        p_plot = [r for r in proj_rows if int(r['classifiable']) >= 5]
        p_plot.sort(key=lambda r: float(r['prop']))
        if p_plot:
            py = list(range(len(p_plot)))
            p_pr = [100.0 * float(r['prop']) for r in p_plot]
            p_elo = [100.0 * (float(r['prop']) - float(r['ci_lo'])) for r in p_plot]
            p_ehi = [100.0 * (float(r['ci_hi']) - float(r['prop'])) for r in p_plot]
            p_cols = [
                '#0072B2' if 'Umbrella' in r['sampling_frame'] else
                ('#D55E00' if ('AMR' in r['sampling_frame'] or 'Outbreak' in r['sampling_frame']) else
                 ('#CC79A7' if 'Unverified' in r['sampling_frame'] else '#009E73'))
                for r in p_plot
            ]
            for yi, pr, lo, hi, col in zip(py, p_pr, p_elo, p_ehi, p_cols):
                ax.errorbar(pr, yi, xerr=[[lo], [hi]], fmt='o', color=col, capsize=2, markersize=4.8)
            ax.set_yticks(py)
            ax.set_yticklabels(['%s (%s-%s, n=%s)' % (r['BioProject'], r['min_year'], r['max_year'], r['classifiable']) for r in p_plot], fontsize=7.2)
            ax.set_xlabel('Unadjusted reported iuc detection (%, 95% CI)')
            ax.set_xlim(-2, 105)
            handles = [
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#0072B2', markersize=5.5, label='CDC HAI-Seq umbrella'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#D55E00', markersize=5.5, label='AMR/CRE & outbreak'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#009E73', markersize=5.5, label='Verified clinical/carriage/vet'),
                Line2D([0], [0], marker='o', color='w', markerfacecolor='#CC79A7', markersize=5.5, label='Unverified protocol'),
            ]
            ax.legend(handles=handles, frameon=False, loc='lower right', fontsize=7.2)

        # Panel c: Same-support Crude vs MH Sato ARD vs Fixed-N Standardized ARD & Sensitivity Windows
        ax = axes[1, 0]
        add_panel_label(ax, 'c')
        ard_keys = [
            ('model', 'Crude_Pooled_C1'),
            ('model', 'MH_Stratified_ST'),
            ('model', 'MH_Stratified_BioProject_x_ST'),
            ('model', 'MH_Stratified_BioProject_x_ST_x_AnatomicalSource'),
            ('model', 'MH_BioProject_x_ST_LeaveOut_PRJNA288601'),
            ('sens', 'Window_2012_2024_MH_BP_x_ST'),
            ('sens', 'Window_2012_2024_MH_BP_x_ST_LeaveOut_PRJNA288601'),
            ('sens', 'Cutoff_ge2020_vs_pre2020_MH_BP_x_ST'),
            ('sens', 'Cutoff_ge2020_vs_pre2020_MH_BP_x_ST_LeaveOut_PRJNA288601'),
        ]
        by_s = {r['model']: r for r in sens_rows}
        ard_rows = []
        for src_kind, k in ard_keys:
            rec = by_m.get(k) if src_kind == 'model' else by_s.get(k)
            if rec and rec.get('ard') not in ('', None):
                ard_rows.append(rec)
        if ard_rows:
            sy = list(range(len(ard_rows)))[::-1]
            for yi, r in zip(sy, ard_rows):
                a = 100.0 * float(r['ard']); lo = 100.0 * float(r['ard_lo']); hi = 100.0 * float(r['ard_hi'])
                col = '#D55E00' if 'Crude' in r['model'] else ('#CC79A7' if 'LeaveOut' in r['model'] else '#009E73')
                ax.errorbar(a, yi, xerr=[[max(0.0, a - lo)], [max(0.0, hi - a)]], fmt='s', color=col, capsize=2.8, markersize=5.2)
                if r.get('same_support_crude_ard') not in ('', None) and 'Crude' not in r['model']:
                    ss_a = 100.0 * float(r['same_support_crude_ard'])
                    ax.plot(ss_a, yi, marker='D', mfc='none', mec='#333333', markersize=5.0, linestyle='none')
            ax.axvline(0.0, ls='--', color='#666666', lw=1.0)
            ax.set_yticks(sy)
            ax.set_yticklabels(['%s (n=%s)' % (pretty_model(r['model']), fmt_int(r['n_analyzed'])) for r in ard_rows], fontsize=7.3)
            ax.set_xlabel('Absolute risk difference (pp, Sato/Newcombe 95% CI)')
            h_ard = [
                Line2D([0], [0], marker='s', color='w', markerfacecolor='#D55E00', markersize=5.5, label='Crude (Newcombe CI)'),
                Line2D([0], [0], marker='s', color='w', markerfacecolor='#009E73', markersize=5.5, label='MH ARD (Sato CI)'),
                Line2D([0], [0], marker='s', color='w', markerfacecolor='#CC79A7', markersize=5.5, label='Excl. PRJNA288601 (Sato CI)'),
                Line2D([0], [0], marker='D', color='w', markerfacecolor='none', markeredgecolor='#333333', markersize=5.2, label='Same-support crude ARD'),
            ]
            ax.legend(handles=h_ard, frameon=False, loc='upper center', bbox_to_anchor=(0.45, 1.15), ncol=2, fontsize=6.9)

        # Panel d: Period Composition of All 18 Tier-1 BioProjects (shows directly why 8/18 lack early-late overlap!)
        ax = axes[1, 1]
        add_panel_label(ax, 'd')
        if proj_rows:
            p_ord = sorted(proj_rows, key=lambda r: int(r['total']))
            py2 = list(range(len(p_ord)))
            e_pct = [100.0 * int(r.get('early_n', 0)) / float(max(1, int(r['total']))) for r in p_ord]
            m_pct = [100.0 * int(r.get('mid_n', 0)) / float(max(1, int(r['total']))) for r in p_ord]
            l_pct = [100.0 * int(r.get('late_n', 0)) / float(max(1, int(r['total']))) for r in p_ord]
            ax.barh(py2, e_pct, color='#90CAF9', height=0.68, label='<=2018')
            ax.barh(py2, m_pct, left=e_pct, color='#1E88E5', height=0.68, label='2019-2021')
            ax.barh(py2, l_pct, left=[e + m for e, m in zip(e_pct, m_pct)], color='#0D47A1', height=0.68, label='>=2022')
            ax.set_yticks(py2)
            ax.set_yticklabels([r['BioProject'] for r in p_ord], fontsize=7.2)
            ax.set_xlabel('Period share within each Tier-1 BioProject (%)')
            ax.set_xlim(0, 102)
            ax.legend(frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, 1.07), fontsize=7.6)

        save_fig(
            fig,
            'Figure4_common_support_and_sensitivity',
            'Figure 4. Temporal exposure common-support, between-BioProject heterogeneity, same-support risk-difference sensitivity, and Tier-1 period coverage. '
            'a, Temporal exposure common-support across BioProject x ST strata for the >=2022 versus <=2018 contrast (distinct from non-nested outcome-coexistence counts reported in Results). '
            'b, Unadjusted reported iuc detection across all 18 Tier-1 BioProjects annotated with reported year span and sample size. '
            'c, Absolute risk differences across main, leave-PRJNA288601-out, 2012-2024 window, and >=2020 versus <=2019 cutoff specifications (filled squares, MH ARD with Sato 1989 95% CI; open diamonds, unadjusted ARD on the identical both-arm common-support subset). '
            'd, Period composition (<=2018, 2019-2021, >=2022) of all 18 Tier-1 BioProjects, illustrating why 8 of 18 projects contribute zero records to within-project >=2022 versus <=2018 contrasts.'
        )

    return exported, ''


def legacy_create_deliverables(res_dir):
    res_dir = Path(res_dir)
    manifest = json.loads((res_dir / 'run_manifest.json').read_text(encoding='utf-8-sig'))
    stats = json.loads((res_dir / 'statistical_summary.json').read_text(encoding='utf-8-sig'))
    model_rows = read_tsv(res_dir / 'temporal_model_comparison.tsv')
    sens_rows = read_tsv(res_dir / 'sensitivity_windows_and_cutoffs.tsv')
    lopo_rows = read_tsv(res_dir / 'leave_one_project_out.tsv')
    clone_period_rows = read_tsv(res_dir / 'top4_clones_by_period.tsv')
    clone_model_rows = read_tsv(res_dir / 'top4_clones_temporal_models.tsv')
    proj_rows = read_tsv(res_dir / 'tier1_bioproject_summary.tsv')

    out = res_dir / 'deliverables'
    out.mkdir(parents=True, exist_ok=True)
    figures, fig_note = try_build_figures(res_dir, manifest, stats)

    def find_model(name, contrast='late_ge2022_vs_early_le2018'):
        for r in model_rows:
            if r.get('model') == name and r.get('contrast') == contrast:
                return r
        return {}

    def find_sens(name):
        for r in sens_rows:
            if r.get('model') == name:
                return r
        return {}

    m_crude = find_model('Crude_Pooled_C1')
    m_crude_no288 = find_model('Crude_C1_LeaveOut_PRJNA288601')
    m_st = find_model('MH_Stratified_ST')
    m_bp = find_model('MH_Stratified_BioProject')
    m_bp_st = find_model('MH_Stratified_BioProject_x_ST')
    m_bp_st_src = find_model('MH_Stratified_BioProject_x_ST_x_AnatomicalSource')
    m_no_umb = find_model('MH_BioProject_x_ST_LeaveOut_PRJNA288601')
    m_logit = find_model('Marginal_Logit_Top12ST_Frame_ClusterSE')
    m_logit_no288 = find_model('Marginal_Logit_Top12ST_Frame_LeaveOut_PRJNA288601')

    mid_crude = find_model('Crude_Pooled_C1', 'mid_2019_2021_vs_early_le2018')
    mid_bp_st = find_model('MH_Stratified_BioProject_x_ST', 'mid_2019_2021_vs_early_le2018')
    mid_no_umb = find_model('MH_BioProject_x_ST_LeaveOut_PRJNA288601', 'mid_2019_2021_vs_early_le2018')

    s_win = find_sens('Window_2012_2024_MH_BP_x_ST')
    s_win_no288 = find_sens('Window_2012_2024_MH_BP_x_ST_LeaveOut_PRJNA288601')
    s_cut = find_sens('Cutoff_ge2020_vs_pre2020_MH_BP_x_ST')
    s_cut_no288 = find_sens('Cutoff_ge2020_vs_pre2020_MH_BP_x_ST_LeaveOut_PRJNA288601')

    ts_el = stats.get('temporal_exposure_support', {}).get('late_ge2022_vs_early_le2018', {})
    oc = stats.get('outcome_coexistence_diagnostics', {})
    ib = stats.get('indeterminate_bounds', {})
    audit_d = manifest.get('details_concordance_audit', {})
    is_smoke = bool(manifest.get('smoke_test_limit'))

    smoke_banner = (
        '\n> **NOTE (SMOKE TEST RUN):** Generated with `--smoke-test %s`; do not interpret as full-cohort estimates.\n' % manifest.get('smoke_test_limit')
    ) if is_smoke else ''

    # ---------------- Audited English Manuscript Draft (Clean, Disciplined Prose) ----------------
    en_lines = [
        '# Sensitivity of reported aerobactin (iuc) locus detection trends in public Klebsiella pneumoniae genomes to BioProject composition, clonal turnover, and temporal common support',
        smoke_banner,
        '## Abstract',
        (
            'Public genomic surveillance repositories are frequently queried to describe temporal patterns in Klebsiella pneumoniae markers such as the aerobactin synthesis locus (iuc). '
            'Because public submissions combine heterogeneous sampling frames, multi-laboratory umbrella repositories, and changing clonal mixtures, unadjusted repository proportions cannot be equated with population prevalence. '
            'We audited 144,574 quality-controlled K. pneumoniae records in Pathogenwatch (113,154 metadata-eligible), removed 37,344 duplicate BioSample UUIDs (33.0%%), and mapped 72,359 of 75,810 unique BioSamples (95.4%%) to 1,218 ENA BioProjects. '
            'Using an outcome-blind union of 18 multi-year source-rich Tier-1 BioProjects and the global deduplicated census of four dominant hospital clones (ST258, ST11, ST147, ST307), '
            'we evaluated %s unique BioSamples (%s classifiable: %s reported detected [%s], %s reported not detected, %s indeterminate). '
            'Across exploratory period contrasts comparing isolates from 2022 onward with those from 2018 or earlier, unadjusted pooled Option C1 estimates gave OR %s and ARD %s (n = %s). '
            'Within identical BioProject-by-ST strata, support narrowed to n = %s (%s; MH OR %s; Sato-variance MH ARD %s; same-support unadjusted ARD %s), with a single multi-state umbrella repository (PRJNA288601) contributing %.1f%% of total MH weight (effective BioProjects G_eff = %s). '
            'Excluding PRJNA288601 reduced within-BioProject-by-ST support to n = %s (%s across %s BioProjects), producing MH OR %s and MH ARD %s (%s; %s). '
            'The wide confidence interval after excluding the dominant umbrella repository neither confirms a broad post-2022 cross-project increase nor excludes a modest increase, showing that unadjusted public genome proportions are highly sensitive to project composition and temporal common support.'
        ) % (
            fmt_int(manifest['c1_selected_total']),
            fmt_int(manifest['c1_classifiable_total']),
            fmt_int(manifest['c1_status_counts'].get('detected_reported', 0)),
            fmt_pct(ib.get('primary_prop', 0.0)),
            fmt_int(manifest['c1_status_counts'].get('not_detected_reported', 0)),
            fmt_int(manifest['c1_status_counts'].get('indeterminate', 0)),
            fmt_or_ci(m_crude), fmt_ard_ci(m_crude), fmt_int(m_crude.get('n_analyzed')),
            fmt_int(m_bp_st.get('n_analyzed')), fmt_singular_plural(m_bp_st.get('informative_strata'), 'informative stratum', 'informative strata'),
            fmt_or_ci(m_bp_st), fmt_ard_ci(m_bp_st), fmt_pct(m_bp_st.get('same_support_crude_ard')),
            100.0 * float(m_bp_st.get('top_project_weight_share') or 0.0), str(m_bp_st.get('effective_n_bioprojects') or 'NA'),
            fmt_int(m_no_umb.get('n_analyzed')), fmt_singular_plural(m_no_umb.get('informative_strata'), 'informative stratum', 'informative strata'),
            fmt_int(m_no_umb.get('n_bioprojects')), fmt_or_ci(m_no_umb), fmt_ard_ci(m_no_umb),
            fmt_p_clause(m_no_umb.get('p_cmh'), 'CMH p'), fmt_p_clause(m_no_umb.get('p_rd_sato'), 'Sato RD p'),
        ),
        '',
        '## Introduction',
        (
            'Public bacterial genome repositories such as Pathogenwatch and the International Nucleotide Sequence Database Collaboration (INSDC/ENA) aggregate tens of thousands of Klebsiella pneumoniae assemblies annotated with standardized sequence types (STs) and virulence locus reports. '
            'These resources are increasingly used to monitor changes in reported detection of the aerobactin synthesis locus (iuc) across geographic regions, clinical niches, and calendar years.'
        ),
        (
            'Despite this scale, public sequence archives are convenience compilations rather than probability samples of clinical or community infections. '
            'Submissions merge unselected bloodstream or urinary surveillance cohorts, carbapenem-resistant Enterobacterales (CRE) collections, outbreak investigations, carriage surveys, and large multi-laboratory umbrella BioProjects whose inclusion criteria evolve over time. '
            'Simultaneously, the clonal composition of submitted hospital genomes has shifted over the past decade, and duplicate BioSample entries across overlapping platform collections can distort raw counts.'
        ),
        (
            'Without explicitly auditing deduplication, sampling-frame composition, temporal common support, and dominant-project leverage, differences between unadjusted and adjusted repository proportions can be misread either as proof of global prevalence surges or as proof that no biological change occurred. '
            'Here, we conduct an outcome-blind, aggregate-level methodological audit of public K. pneumoniae genomes in Pathogenwatch linked to ENA BioProject and BioSample metadata to quantify how repository structure, clonal turnover, and single-project dominance shape observed temporal contrasts in reported iuc detection.'
        ),
        '',
        '## Results',
        '### Repository deduplication, BioProject linkage, and ENA metadata recovery',
        (
            'Across 144,574 Pathogenwatch QC-passing K. pneumoniae (NCBI taxonomy 573) platform UUIDs retrieved on 9 December 2026, 113,154 satisfied exact numeric ST, canonical platform-reported date, and resolved ISO-2 country criteria. '
            'BioSample deduplication removed 37,344 duplicate platform UUIDs (33.0%%, primarily overlapping Always-on and Archive collections), leaving 75,810 unique analysis records (including %s records lacking standard BioSample identifiers; Fig. 1a). '
            'Among duplicated BioSamples prior to canonical selection, metadata discordance occurred in %s BioSamples for ST, %s for reported year, and %s for country (total %s discordant BioSamples, tested in sensitivity analysis below).'
        ) % (
            fmt_int(manifest.get('pw_non_biosample_records', 0)),
            fmt_int(manifest.get('dup_biosample_st_discordant', 0)),
            fmt_int(manifest.get('dup_biosample_year_discordant', 0)),
            fmt_int(manifest.get('dup_biosample_country_discordant', 0)),
            fmt_int(manifest.get('dup_biosample_any_discordant', 0)),
        ),
        (
            'Joining ENA read_run and sample metadata mapped 72,359 of 75,810 unique records (95.4%%) to a single unique BioProject across 1,218 BioProjects (215 mapped to multiple BioProjects; 3,236 unmapped in ENA read_run). '
            'Within the same 75,810-genome deduplicated universe, ENA backfill provided non-placeholder isolation_source text for %s, standardized anatomical or animal/environmental site labels for %s (excluding host-only, facility-only, unspecified clinical, and ambiguous multi-site strings), and valid host metadata for %s (Fig. 1b). '
            'In the deduplicated universe, relative shares among the four largest hospital clones shifted markedly across calendar periods (Fig. 1c).'
        ) % (
            fmt_pct(manifest.get('universe_ena_source_frac', 0.0)),
            fmt_pct(manifest.get('universe_ena_anatomical_source_frac', 0.0)),
            fmt_pct(manifest.get('universe_ena_host_frac', 0.0)),
        ),
        '',
        '### Outcome-blind Option C1 ascertainment and platform-internal concordance audit',
        (
            'The outcome-blind union of 18 multi-year source-rich Tier-1 BioProjects (Layer A, n = %s) and the global deduplicated census of ST258, ST11, ST147, and ST307 (Layer B, n = %s; overlap n = %s) selected %s unique BioSamples. '
            'Existing Pathogenwatch Aerobactin report rows gave %s reported detected, %s reported not detected, and %s indeterminate records (classifiable proportion %.2f%%; unadjusted detected proportion %.2f%%, indeterminate extreme bounds %.2f%% to %.2f%%). '
            'In the deterministic platform-internal /api/genomes/details field concordance audit (n = %s), internal agreement was %.1f%% for QC=true, %.1f%% for species 573, %.1f%% for exact ST, and %.1f%% for ENA BioProject among %s checkable records (%s records were not checkable because ENA mapping or platform studyAccession was absent or multi-project). '
            'This audit verifies platform-internal field consistency rather than external biological or clinical validity.'
        ) % (
            fmt_int(manifest.get('c1_layer_A_total', 0)),
            fmt_int(manifest.get('c1_layer_B_total', 0)),
            fmt_int(manifest.get('c1_both_layers_total', 0)),
            fmt_int(manifest['c1_selected_total']),
            fmt_int(manifest['c1_status_counts'].get('detected_reported', 0)),
            fmt_int(manifest['c1_status_counts'].get('not_detected_reported', 0)),
            fmt_int(manifest['c1_status_counts'].get('indeterminate', 0)),
            100.0 * manifest['c1_classifiable_total'] / float(max(1, manifest['c1_selected_total'])),
            100.0 * ib.get('primary_prop', 0.0),
            100.0 * ib.get('lower_bound_prop', 0.0),
            100.0 * ib.get('upper_bound_prop', 0.0),
            fmt_int(audit_d.get('n_audited', 0)),
            100.0 * audit_d.get('qc_agree_frac', 0.0),
            100.0 * audit_d.get('species_agree_frac', 0.0),
            100.0 * audit_d.get('st_agree_frac', 0.0),
            100.0 * audit_d.get('bioproject_agree_frac', 0.0),
            fmt_int(audit_d.get('bioproject_checked_n', 0)),
            fmt_int(audit_d.get('bioproject_unchecked_n', 0)),
        ),
        '',
        '### Temporal contrasts under changing support, weighting, and umbrella-project dominance',
        (
            'Because unadjusted and stratified estimators operate on different common-support denominators and stratum weights, we report analyzed sample sizes, same-support unadjusted baselines, fixed-N directly standardized ARDs, Sato (1989) sparse-consistent MH ARD intervals, and BioProject effective cluster counts (G_eff) side by side (Fig. 2a-b, Fig. 4c). '
            'Comparing isolates from 2022 onward with those from 2018 or earlier across all Option C1 classifiable records (n = %s) gave unadjusted OR %s and ARD %s (%s). '
            'Excluding PRJNA288601 from the unadjusted pool still produced a substantial cross-project difference (n = %s, OR %s, ARD %s), showing that cross-project clonal and cohort composition shifts also occur outside PRJNA288601.'
        ) % (
            fmt_int(m_crude.get('n_analyzed')), fmt_or_ci(m_crude), fmt_ard_ci(m_crude), fmt_p_clause(m_crude.get('p_cmh')),
            fmt_int(m_crude_no288.get('n_analyzed')), fmt_or_ci(m_crude_no288), fmt_ard_ci(m_crude_no288),
        ),
        (
            'Stratifying by exact ST alone (n = %s; %s) produced MH OR %s and MH ARD %s (same-support unadjusted ARD %s; fixed-N standardized ARD %s). '
            'Restricting comparisons within identical BioProject-by-ST strata narrowed support to n = %s across %s BioProjects (%s; %s), giving MH OR %s and MH ARD %s (same-support unadjusted ARD %s; fixed-N standardized ARD %s; %s; %s). '
            'However, a single multi-state CDC umbrella repository (PRJNA288601) accounted for %.1f%% of the within-BioProject-by-ST MH weight (effective BioProjects G_eff = %s, rendering BioProject cluster bootstrap intervals unreliable). '
            'When PRJNA288601 was excluded, within-BioProject-by-ST support dropped to n = %s across %s BioProjects (%s; %s; G_eff = %s), giving MH OR %s and MH ARD %s (same-support unadjusted ARD %s; %s; %s). '
            'This wide confidence interval indicates limited statistical precision rather than evidence of zero effect.'
        ) % (
            fmt_int(m_st.get('n_analyzed')), fmt_singular_plural(m_st.get('informative_strata'), 'informative stratum', 'informative strata'),
            fmt_or_ci(m_st), fmt_ard_ci(m_st), fmt_pct(m_st.get('same_support_crude_ard')), fmt_pct(m_st.get('std_n_ard')),
            fmt_int(m_bp_st.get('n_analyzed')), fmt_int(m_bp_st.get('n_bioprojects')),
            fmt_singular_plural(m_bp_st.get('both_arm_strata'), 'both-period stratum', 'both-period strata'),
            fmt_singular_plural(m_bp_st.get('informative_strata'), 'informative stratum', 'informative strata'),
            fmt_or_ci(m_bp_st), fmt_ard_ci(m_bp_st), fmt_pct(m_bp_st.get('same_support_crude_ard')), fmt_pct(m_bp_st.get('std_n_ard')),
            fmt_p_clause(m_bp_st.get('p_cmh'), 'CMH p'), fmt_p_clause(m_bp_st.get('p_rd_sato'), 'Sato RD p'),
            100.0 * float(m_bp_st.get('top_project_weight_share') or 0.0), str(m_bp_st.get('effective_n_bioprojects') or 'NA'),
            fmt_int(m_no_umb.get('n_analyzed')), fmt_int(m_no_umb.get('n_bioprojects')),
            fmt_singular_plural(m_no_umb.get('both_arm_strata'), 'both-period stratum', 'both-period strata'),
            fmt_singular_plural(m_no_umb.get('informative_strata'), 'informative stratum', 'informative strata'),
            str(m_no_umb.get('effective_n_bioprojects') or 'NA'),
            fmt_or_ci(m_no_umb), fmt_ard_ci(m_no_umb), fmt_pct(m_no_umb.get('same_support_crude_ard')),
            fmt_p_clause(m_no_umb.get('p_cmh'), 'CMH p'), fmt_p_clause(m_no_umb.get('p_rd_sato'), 'Sato RD p'),
        ),
        (
            'In the intermediate contrast comparing 2019-2021 with 2018 or earlier, unadjusted pooled C1 gave OR %s and ARD %s (n = %s). '
            'Within-BioProject-by-ST MH analysis (n = %s, %s) produced MH OR %s and MH ARD %s (%s; %s). '
            'Excluding PRJNA288601 retained broader multi-project support for 2019-2021 versus 2018 or earlier (n = %s across %s BioProjects; %s; G_eff = %s), giving MH OR %s and MH ARD %s (%s; %s). '
            'Adding anatomical specimen source (complete-case BioProject-by-ST-by-source strata, n = %s for >=2022 vs <=2018) gave MH OR %s and MH ARD %s, reflecting simultaneous restriction to source-complete projects and finer stratification rather than a purely missing-data effect. '
            'In marginal logistic regression adjusting for the top 12 STs and curated sampling frames with BioProject-clustered sandwich SEs (a marginal model, not a within-BioProject fixed-effects estimator; n = %s across %s clusters, G_eff = %s), the >=2022 versus <=2018 OR was %s (%s), shifting to %s (%s) after excluding PRJNA288601.'
        ) % (
            fmt_or_ci(mid_crude), fmt_ard_ci(mid_crude), fmt_int(mid_crude.get('n_analyzed')),
            fmt_int(mid_bp_st.get('n_analyzed')), fmt_singular_plural(mid_bp_st.get('informative_strata'), 'informative stratum', 'informative strata'),
            fmt_or_ci(mid_bp_st), fmt_ard_ci(mid_bp_st), fmt_p_clause(mid_bp_st.get('p_cmh'), 'CMH p'), fmt_p_clause(mid_bp_st.get('p_rd_sato'), 'Sato RD p'),
            fmt_int(mid_no_umb.get('n_analyzed')), fmt_int(mid_no_umb.get('n_bioprojects')),
            fmt_singular_plural(mid_no_umb.get('informative_strata'), 'informative stratum', 'informative strata'),
            str(mid_no_umb.get('effective_n_bioprojects') or 'NA'),
            fmt_or_ci(mid_no_umb), fmt_ard_ci(mid_no_umb), fmt_p_clause(mid_no_umb.get('p_cmh'), 'CMH p'), fmt_p_clause(mid_no_umb.get('p_rd_sato'), 'Sato RD p'),
            fmt_int(m_bp_st_src.get('n_analyzed')), fmt_or_ci(m_bp_st_src), fmt_ard_ci(m_bp_st_src),
            fmt_int(m_logit.get('n_analyzed')), fmt_int(m_logit.get('n_bioprojects')), str(m_logit.get('effective_n_bioprojects') or 'NA'),
            fmt_or_ci(m_logit), fmt_p_clause(m_logit.get('p_rd_sato'), 'cluster p'),
            fmt_or_ci(m_logit_no288), fmt_p_clause(m_logit_no288.get('p_rd_sato'), 'cluster p'),
        ),
        (
            'Sensitivity analyses restricting the calendar window to 2012-2024 (excluding historical archives and 2025-2026 recent submissions) gave within-BioProject-by-ST MH OR %s overall (n = %s) and %s after excluding PRJNA288601 (n = %s). '
            'Using an alternative binary cutoff (>=2020 versus <=2019) gave within-BioProject-by-ST MH OR %s overall (n = %s) and %s after excluding PRJNA288601 (n = %s). '
            'Separating audited Tier-1 sampling frames (Fig. 2c) and individual Tier-1 BioProjects (Fig. 4b, d) showed pronounced between-project heterogeneity and confirmed that 8 of 18 Tier-1 BioProjects lacked observations in either <=2018 or >=2022.'
        ) % (
            fmt_or_ci(s_win), fmt_int(s_win.get('n_analyzed')), fmt_or_ci(s_win_no288), fmt_int(s_win_no288.get('n_analyzed')),
            fmt_or_ci(s_cut), fmt_int(s_cut.get('n_analyzed')), fmt_or_ci(s_cut_no288), fmt_int(s_cut_no288.get('n_analyzed')),
        ),
        '',
        '### Within-clone comparisons across ST258, ST11, ST147, and ST307 with leave-PRJNA288601-out checks',
        'Across the four dominant hospital clones (Fig. 3), overall classifiable proportions and >=2022 versus <=2018 within-BioProject estimates (with and without PRJNA288601) were:',
    ]
    for st_lbl in ('ST258', 'ST11', 'ST147', 'ST307'):
        tot_r = [r for r in clone_period_rows if r['ST'] == st_lbl and r['period'] == 'ALL']
        cr_r = [r for r in clone_model_rows if r['ST'] == st_lbl and r['contrast'] == 'late_ge2022_vs_early_le2018' and r['estimator'] == 'Crude']
        mh_r = [r for r in clone_model_rows if r['ST'] == st_lbl and r['contrast'] == 'late_ge2022_vs_early_le2018' and r['estimator'] == 'MH_by_BioProject']
        lo_r = [r for r in clone_model_rows if r['ST'] == st_lbl and r['contrast'] == 'late_ge2022_vs_early_le2018' and r['estimator'] == 'MH_by_BioProject_LeaveOut_PRJNA288601']
        if tot_r and int(tot_r[0]['classifiable']) > 0:
            tr = tot_r[0]
            mhr = mh_r[0] if mh_r else {}
            lor = lo_r[0] if lo_r else {}
            top_w = 100.0 * float(mhr.get('top_project_weight_share') or 0.0)
            top_id = mhr.get('top_project_id') or 'NA'
            en_lines.append(
                '- **%s** (n = %s classifiable): overall %.1f%% (95%% CI %.1f-%.1f%%); crude OR %s, ARD %s; '
                'within-BioProject MH OR %s, Sato ARD %s (%s; top project %s holds %.1f%% of MH weight); '
                'excluding PRJNA288601: n = %s (%s), MH OR %s, Sato ARD %s.' % (
                    st_lbl, fmt_int(tr['classifiable']),
                    100.0 * float(tr['prop']), 100.0 * float(tr['ci_lo']), 100.0 * float(tr['ci_hi']),
                    fmt_or_ci(cr_r[0]) if cr_r else 'not estimable', fmt_ard_ci(cr_r[0]) if cr_r else 'not estimable',
                    fmt_or_ci(mhr), fmt_ard_ci(mhr),
                    fmt_singular_plural(mhr.get('informative_strata'), 'informative BioProject', 'informative BioProjects'),
                    top_id, top_w,
                    fmt_int(lor.get('n_analyzed')),
                    fmt_singular_plural(lor.get('informative_strata'), 'informative BioProject', 'informative BioProjects'),
                    fmt_or_ci(lor), fmt_ard_ci(lor),
                )
            )

    en_lines.extend([
        '',
        '### Temporal exposure common-support versus outcome-coexistence diagnostics',
        (
            'Separating exposure-defined temporal support from outcome coexistence clarified data sparsity (Fig. 4a). '
            'Among %s unique-BioProject BioProject-by-ST strata, %s contained classifiable observations in both <=2018 and >=2022 (total n = %s across %s BioProjects); '
            '%s shared at least one country cell across both periods, and %s shared a joint country and standardized anatomical source cell. '
            'Excluding PRJNA288601 left %s both-period strata (n = %s across %s BioProjects) and %s informative discordant strata. '
            'Separately, non-nested outcome-coexistence diagnostics showed %s strata containing both reported-detected and reported-not-detected records overall (%s with a shared year-country cell, %s with a shared period-country cell, and %s with a shared period-country-anatomical-source cell).'
        ) % (
            fmt_int(ts_el.get('total_bioproject_st_strata', 0)),
            fmt_int(ts_el.get('both_period_strata_all', 0)),
            fmt_int(ts_el.get('both_period_n_all', 0)),
            fmt_int(ts_el.get('both_period_bioprojects_all', 0)),
            fmt_int(ts_el.get('both_period_shared_country_strata', 0)),
            fmt_int(ts_el.get('both_period_shared_country_anatomical_source_strata', 0)),
            fmt_int(ts_el.get('both_period_strata_excl_PRJNA288601', 0)),
            fmt_int(ts_el.get('both_period_n_excl_PRJNA288601', 0)),
            fmt_int(ts_el.get('both_period_bioprojects_excl_PRJNA288601', 0)),
            fmt_int(ts_el.get('informative_discordant_strata_excl_PRJNA288601', 0)),
            fmt_int(oc.get('mixed_status_strata', 0)),
            fmt_int(oc.get('mixed_with_shared_year_country', 0)),
            fmt_int(oc.get('mixed_with_shared_period_country', 0)),
            fmt_int(oc.get('mixed_with_shared_period_country_anatomical_source', 0)),
        ),
        '',
        '## Table 1. Audited Tier-1 Multi-Year Public BioProjects (Layer A, n = %s)' % fmt_int(manifest.get('c1_layer_A_total', 0)),
        '| BioProject | Audited Sampling Frame | Total (n) | Years | <=2018 | 2019-2021 | >=2022 | Reported iuc+ (%) | Anatomical Site (%) |',
        '|---|---|---:|---|---:|---:|---:|---:|---:|',
    ])
    for r in proj_rows:
        en_lines.append(
            '| %s | %s | %s | %s-%s | %s | %s | %s | %.1f%% | %.1f%% |' % (
                r['BioProject'], FRAME_LABELS.get(r['sampling_frame'], r['sampling_frame']),
                fmt_int(r['total']), r['min_year'], r['max_year'],
                fmt_int(r.get('early_n', 0)), fmt_int(r.get('mid_n', 0)), fmt_int(r.get('late_n', 0)),
                100.0 * float(r['prop']), float(r.get('ena_anatomical_source_pct', r.get('ena_source_valid_pct', 0.0))),
            )
        )

    en_lines.extend([
        '',
        '## Methods',
        '### Data sources, BioSample deduplication, and ENA linkage',
        (
            'We used the locked Pathogenwatch K. pneumoniae (NCBI taxonomy 573, platform QC=true) metadata screen retrieved on 9 December 2026 (144,574 UUIDs; 113,154 metadata-eligible with exact numeric ST, canonical platform-reported date, and resolved ISO-2 country). '
            'To avoid counting overlapping Always-on and Archive entries twice, we deduplicated records by standard BioSample accession (prioritizing Always-on over Archive, then lexicographic UUID) while auditing and flagging BioSamples with discordant ST, year, or country values across duplicate UUIDs. '
            'ENA Portal API read_run and sample tables were joined by BioSample accession to map BioProjects and recover isolation_source and host fields after removing placeholder values.'
        ),
        '### Cohort selection, sampling-frame taxonomy, and specimen standardization',
        (
            'Cohort selection was outcome-blind, uniting (i) 18 Tier-1 multi-year source-rich BioProjects (n >= 200 unique BioSamples, span >= 4 years, >= 2 periods with >= 20 isolates, >= 5 distinct STs, ENA non-placeholder isolation_source >= 50%%) and (ii) all deduplicated metadata-eligible records of ST258, ST11, ST147, and ST307. '
            'Because the three calendar periods (<=2018, 2019-2021, >=2022) were finalized after a descriptive 500-record pilot, period-stratified contrasts are treated as exploratory and accompanied by alternative window (2012-2024) and cutoff (>=2020 versus <=2019) sensitivities. '
            'Tier-1 sampling frames were assigned from official ENA/NCBI study descriptions and published protocols, separating multi-laboratory umbrella surveillance (PRJNA288601), community/hospital carriage (ARCH), hospital HAI surveillance (EDS-HAT), verified AMR/CRE and outbreak collections, veterinary surveillance, and cohorts whose original inclusion protocol remains unverified in peer-reviewed literature.'
        ),
        (
            'Specimen sources were standardized with an order-independent rule set that recognizes British and American spellings (including faeces/faecal, rectum, balf, and colonisation), excludes negated sterile labels (non-sterile) from sterile body fluids, prioritizes non-human host and animal/environmental indicators before human anatomical sites, routes multi-site or mixed human-environmental strings to Ambiguous_Or_MultiSite, and separates host-only or facility-only text (Unspecified_Host_Or_Setting) from anatomical sites. '
            'Anatomical specimen categories do not establish clinical infection versus colonization.'
        ),
        '### Outcome ascertainment and statistical analysis',
        (
            'Existing Pathogenwatch /api/genomes/report tables were parsed strictly for the broad Aerobactin call: numbered, unknown-lineage, incomplete, or truncated calls were coded as reported detected without inferring functional integrity or clinical hypervirulence; explicit dashes in both Lineage and ST columns were coded as reported not detected; missing/ambiguous rows and request failures were coded as indeterminate and never reclassified as negative. '
            'No genome sequences were downloaded, and no iuc subtype, virulence-combination, or functional analyses were performed.'
        ),
        (
            'Proportions used Wilson 95%% CIs, and unadjusted risk differences used Newcombe-Wilson 95%% CIs. '
            'Stratified odds ratios used exact Mantel-Haenszel pooling with Robins-Breslow-Greenland (1986) 95%% CIs and CMH p-values. '
            'Stratified risk differences used Mantel-Haenszel weighting with Sato (1989) / Greenland-Robins (1985) sparse-data-consistent variance and separate two-sided Wald p-values (p_RD_Sato), reported alongside same-support unadjusted baselines and fixed total-stratum-size (N_i) directly standardized ARDs on the exact same both-arm strata. '
            'To assess project-level leverage and clustering, we computed effective BioProject counts (G_eff = 1 / sum(w_p^2)), BioProject-cluster bootstrap intervals (1,000 replicates, flagged unreliable whenever G_eff < 5), leave-one-BioProject-out (LOPO) diagnostics, and marginal BioProject-cluster-robust IRLS logistic regression (adjusting for top-12 STs and sampling frames, explicitly not a within-BioProject fixed-effects model).'
        ),
        '',
        '## Discussion',
        (
            'This audit demonstrates that apparent temporal trajectories of reported iuc detection in public K. pneumoniae repositories depend heavily on sampling structure, clonal turnover, and single-project leverage. '
            'First, one-third of metadata-eligible Pathogenwatch UUIDs were duplicate BioSample entries, and distinguishing true anatomical specimen labels from host-only or facility-only ENA strings materially clarifies metadata usability. '
            'Second, comparing unadjusted repository proportions against within-BioProject-by-ST stratified estimates shows that common-support restriction drops two-thirds of genomes, while a single multi-state umbrella repository (PRJNA288601) accounts for more than four-fifths of remaining within-project support for >=2022 versus <=2018.'
        ),
        (
            'Third, removing PRJNA288601 leaves small, imprecise within-project support for >=2022 versus <=2018 (n = %s across %s BioProjects), whereas 2019-2021 versus <=2018 retains broader multi-project support (n = %s across %s BioProjects). '
            'Crucially, non-significance after excluding PRJNA288601 does not prove the absence of a true increase, nor does the large within-PRJNA288601 shift prove a uniform population trend, because umbrella repositories integrate changing state-level submission rules and outbreak referrals over time. '
            'Similarly, within-clone post-2022 comparisons for ST147, ST258, and ST307 are heavily concentrated in PRJNA288601, whereas ST11 shows broader multi-project longitudinal representation.'
        ) % (
            fmt_int(m_no_umb.get('n_analyzed')), fmt_int(m_no_umb.get('n_bioprojects')),
            fmt_int(mid_no_umb.get('n_analyzed')), fmt_int(mid_no_umb.get('n_bioprojects')),
        ),
        (
            'Several limitations constrain interpretation. '
            'Reported iuc detection is a sequence-report indicator that includes incomplete loci and does not establish functional aerobactin expression or clinical hypervirulence; reported non-detection does not exclude plasmid loss or assembly fragmentation. '
            'BioSample deduplication does not achieve patient-level deduplication, and shared BioProject membership does not guarantee identical wards, patient populations, or culturing protocols. '
            'Platform-reported dates include year-only entries and were not independently cross-validated against clinical sampling logs, and several public cohorts lack peer-reviewed protocol documentation. '
            'Public genomic surveillance summaries should therefore report deduplication counts, verified sampling frames, temporal common support, and dominant-project leave-one-out sensitivities alongside any aggregate marker proportion.'
        ),
        '',
        '## Data and Code Availability',
        (
            'All analyzed metadata derive from public Pathogenwatch (https://pathogen.watch, NCBI taxonomy 573; locked search snapshot 9 December 2026) and ENA Portal API records. '
            'Aggregate summary tables, statistical scripts, and visualization code are available in the accompanying repository; no isolate-level accession lists or subtype/virulence-combination tables are published.'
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

    # ---------------- Audited Chinese Summary ----------------
    zh_lines = [
        '# Option C1 公开肺炎克雷伯菌 `iuc` 元数据审计（v2 审稿修订版）：核心结果与可辩护结论',
        smoke_banner,
        '## 一、核心样本、去重冲突与元数据核验',
        '- Pathogenwatch 全库 QC=true：`144,574` 条 → 元数据合格：`113,154` 条 → BioSample 去重剔除 `37,344` 条（33.0%%）→ 唯一宇宙：**`75,810`** 条（含 `%s` 条非标准 BioSample；去重前重复 BioSample 元数据冲突：ST `%s`、年份 `%s`、国家 `%s`）。' % (
            fmt_int(manifest.get('pw_non_biosample_records', 0)),
            fmt_int(manifest.get('dup_biosample_st_discordant', 0)),
            fmt_int(manifest.get('dup_biosample_year_discordant', 0)),
            fmt_int(manifest.get('dup_biosample_country_discordant', 0)),
        ),
        '- 同 75,810 唯一宇宙内 ENA 回填完整度：非占位 `isolation_source` **%s**、标准化解剖部位/非人源 **%s**、宿主 **%s**。' % (
            fmt_pct(manifest.get('universe_ena_source_frac', 0.0)),
            fmt_pct(manifest.get('universe_ena_anatomical_source_frac', 0.0)),
            fmt_pct(manifest.get('universe_ena_host_frac', 0.0)),
        ),
        '- Option C1 并集：**%s** 条唯一 BioSample（可分类 `%s`：报告检出 `%s` [%s]、报告未检出 `%s`、无法判定 `%s`，极端边界 %.2f%%–%.2f%%）。' % (
            fmt_int(manifest['c1_selected_total']), fmt_int(manifest['c1_classifiable_total']),
            fmt_int(manifest['c1_status_counts'].get('detected_reported', 0)), fmt_pct(ib.get('primary_prop', 0.0), 2),
            fmt_int(manifest['c1_status_counts'].get('not_detected_reported', 0)), fmt_int(manifest['c1_status_counts'].get('indeterminate', 0)),
            100.0 * ib.get('lower_bound_prop', 0.0), 100.0 * ib.get('upper_bound_prop', 0.0),
        ),
        '- 平台内部 `/details` 字段一致性审计（n=%s，非外部生物学验证）：QC/物种/ST 一致性 **100.0%%**，ENA BioProject 在 `%s` 条可核查记录中一致 **%.1f%%**（另 `%s` 条因 ENA 未映射/多项目或平台缺 `studyAccession` 未计入）。' % (
            fmt_int(audit_d.get('n_audited', 0)), fmt_int(audit_d.get('bioproject_checked_n', 0)),
            100.0 * audit_d.get('bioproject_agree_frac', 0.0), fmt_int(audit_d.get('bioproject_unchecked_n', 0)),
        ),
        '',
        '## 二、主对比（≥2022 vs ≤2018）与中期对比（2019–2021 vs ≤2018）：同支持基线、Sato 稀疏区间与项目杠杆',
        '| 模型与时期 | `n` | 项目数 (`G_eff`) | 主导项目权重 | 同支持粗略 ARD | MH OR (95% CI) | MH ARD (Sato 95% CI) | 固定 N 标化 ARD | `p_CMH` / `p_RD` |',
        '|---|---:|---|---:|---:|---|---|---:|---|',
    ]
    for lbl, r in [
        ('≥2022 vs ≤2018：Crude C1', m_crude),
        ('≥2022 vs ≤2018：Crude excl. PRJNA288601', m_crude_no288),
        ('≥2022 vs ≤2018：MH by ST', m_st),
        ('≥2022 vs ≤2018：MH BP×ST', m_bp_st),
        ('≥2022 vs ≤2018：MH BP×ST×AnatomicalSource', m_bp_st_src),
        ('≥2022 vs ≤2018：MH BP×ST excl. PRJNA288601', m_no_umb),
        ('2019–2021 vs ≤2018：MH BP×ST', mid_bp_st),
        ('2019–2021 vs ≤2018：MH BP×ST excl. PRJNA288601', mid_no_umb),
        ('敏感性 2012–2024：MH BP×ST excl. PRJNA288601', s_win_no288),
        ('敏感性 ≥2020 vs ≤2019：MH BP×ST excl. PRJNA288601', s_cut_no288),
    ]:
        if not r:
            continue
        geff = str(r.get('effective_n_bioprojects')) if r.get('effective_n_bioprojects') not in ('', None) else '—'
        tw = ('%.1f%%' % (100.0 * float(r['top_project_weight_share']))) if r.get('top_project_weight_share') not in ('', None) else '—'
        zh_lines.append(
            '| %s | %s | %s (%s) | %s | %s | %s | %s | %s | %s / %s |' % (
                lbl, fmt_int(r.get('n_analyzed')), fmt_int(r.get('n_bioprojects')), geff, tw,
                fmt_pct(r.get('same_support_crude_ard')), fmt_or_ci(r), fmt_ard_ci(r),
                fmt_pct(r.get('std_n_ard')), fmt_p_cell(r.get('p_cmh')), fmt_p_cell(r.get('p_rd_sato')),
            )
        )

    zh_lines.extend([
        '',
        '## 三、关键方法学纠偏说明（已落地至代码与输出）',
        '- **禁止跨分母归因**：每行分层模型均附带完全相同双臂支持子集的 `same_support_crude_ard` 与固定总样本权重标化 `std_n_ard`，不将跨分母差值解释为“解释了 X%”。',
        '- **Sato (1989) 稀疏一致方差与分离 p 值**：替换原插件方差，并分开报告 `p_CMH` 与 `p_RD_Sato`，同时输出 BioProject 聚类 Bootstrap 与有效簇数 `G_eff`。',
        '- **伞形项目透明隔离与 LOPO**：报告全项目逐一剔除表（`leave_one_project_out.tsv`）及四大克隆各自的 `leave-PRJNA288601-out` 敏感性。',
        '- **严格区分暴露共同支持与结果共存**：Fig. 4a 改为真实的早晚期暴露共同支持，不再把非嵌套的结果共存画成漏斗。',
        '- **图件状态**：%s' % (('已生成 4 张 300-DPI PNG + Type-42 PDF + SVG' if figures else ('服务器缺 matplotlib，未出图：' + fig_note))),
    ])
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
        '<title>Option C1 Dual-Path K. pneumoniae iuc Study Report (v2 Audited)</title>'
        '<style>body{font-family:Arial,sans-serif;max-width:1120px;margin:24px auto;padding:0 18px;line-height:1.55;color:#1f2933}'
        'h1,h2,h3{color:#1f4e78}pre{white-space:pre-wrap;background:#f7f9fb;padding:14px;border-radius:6px;border:1px solid #d9e2ec}'
        '.fig{margin:20px 0;padding:12px;border:1px solid #d9e2ec;border-radius:6px;background:#fff}.fig img{max-width:100%%;height:auto}</style>'
        '</head><body><h1>Option C1 Dual-Path Public K. pneumoniae iuc Study (v2 Audited)</h1>'
        '<h2>Figures</h2>%s<h2>Chinese Summary</h2><pre>%s</pre><h2>English Manuscript Draft</h2><pre>%s</pre>'
        '</body></html>'
    ) % ('\n'.join(fig_html), html.escape('\n'.join(zh_lines)), html.escape('\n'.join(en_lines)))
    (out / 'Integrated_Report.html').write_text(html_doc, encoding='utf-8')

    return {'figures_built': len(figures), 'figure_note': fig_note, 'deliverables_dir': str(out)}


from revision_reporting import create_deliverables

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='Rebuild audited v2 deliverables from completed results directory.')
    ap.add_argument('results_dir')
    a = ap.parse_args()
    print(json.dumps(create_deliverables(a.results_dir), indent=2))
