#!/usr/bin/env python3
"""Build publication-ready figures for the Microbial Genomics submission.

Reads ONLY frozen v2 aggregate tables from:
  - iuc_sampling/results/c1_dualpath_v2/
  - iuc_sampling/results/c2_benchmark_v2/
Never modifies any frozen production file or accesses isolate-level records.

Outputs PNG (600 DPI), PDF (vector, fonttype 42), SVG, figure_data.json,
and figure_build_manifest.json into:
  iuc_sampling/revisions/mgen_submission_20261210/figures/
"""
import csv
import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import StrMethodFormatter
import numpy as np
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parents[2]
C1_DIR = REPO_ROOT / 'iuc_sampling' / 'results' / 'c1_dualpath_v2'
C2_DIR = REPO_ROOT / 'iuc_sampling' / 'results' / 'c2_benchmark_v2'
OUT_DIR = REPO_ROOT / 'iuc_sampling' / 'revisions' / 'mgen_submission_20261210' / 'figures'

# Colorblind-safe Okabe-Ito / publication palette
PALETTE = {
    'blue': '#0072B2',
    'dark_blue': '#004E7C',
    'sky': '#56B4E9',
    'vermilion': '#D55E00',
    'orange': '#E69F00',
    'teal': '#009E73',
    'purple': '#CC79A7',
    'charcoal': '#2B2B2B',
    'slate': '#5A6570',
    'light_gray': '#D9DEE3',
    'pale_bg': '#F6F8FA',
}

FRAME_LABELS = {
    'AMR_CRE_Surveillance': 'AMR / CRE surveillance (k=8)',
    'Carriage_Surveillance_ARCH': 'Community/hospital carriage, ARCH (k=1)',
    'Hospital_Clinical_Unverified': 'Hospital clinical, unverified protocol (k=1)',
    'Hospital_HAI_Surveillance_EDSHAT': 'Hospital HAI surveillance, EDS-HAT (k=1)',
    'Invasive_Clinical_Surveillance': 'Neonatal invasive clinical, Kenya (k=1)',
    'Outbreak_Triggered_CRKP': 'Outbreak-triggered CRKP (k=2)',
    'Public_Health_HAI_Unverified': 'State PHL HAI, unverified protocol (k=1)',
    'Umbrella_HAI_PRJNA288601': 'CDC HAI-Seq umbrella, PRJNA288601 (k=1)',
    'Unverified_BSI_PRJNA1438095': 'Unverified-protocol BSI, PRJNA1438095 (k=1)',
    'Veterinary_Surveillance': 'Veterinary surveillance, Vet-LIRN (k=1)',
}

BENCHMARK_SHORT = {
    'PRJEB10018': 'EuSCAPE (AMR quota, 31 countries)',
    'PRJEB27256': 'NOR-KLEB (clinical, Norway)',
    'PRJEB27342': 'SpARK (One Health, Italy)',
    'PRJEB48268': 'NORKAB (clinical, Norway)',
    'PRJEB63349': 'COMBACTE-EURECA (CRKP, 9 countries)',
    'PRJNA1369306': 'Johannesburg BSI (invasive, S. Africa)',
    'PRJNA1429228': 'INTEGRATE (LTACH CRE, USA)',
    'PRJNA376414': 'Houston Methodist (ESBL clinical, USA)',
    'PRJNA658369': 'CRACKLE-2 (CRE, 8 countries)',
}


def sha256_file(path: Path) -> dict:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return {'sha256': h.hexdigest(), 'bytes': path.stat().st_size}


def read_tsv(path: Path) -> list:
    with path.open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def configure_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'DejaVu Sans', 'Helvetica'],
        'font.size': 8.5,
        'axes.titlesize': 9.5,
        'axes.titleweight': 'bold',
        'axes.labelsize': 8.5,
        'xtick.labelsize': 8.0,
        'ytick.labelsize': 8.0,
        'legend.fontsize': 7.5,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.edgecolor': '#444444',
        'axes.linewidth': 0.8,
        'xtick.color': '#333333',
        'ytick.color': '#333333',
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'figure.facecolor': 'white',
        'axes.facecolor': 'white',
    })


def style_axes(ax, grid_axis='x'):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis=grid_axis, color='#E5E8EC', linestyle='-', linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)


def save_figure(fig, stem: str) -> list:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    saved = []
    for ext in ('png', 'pdf', 'svg'):
        p = OUT_DIR / f'{stem}.{ext}'
        dpi = 600 if ext == 'png' else 300
        fig.savefig(p, dpi=dpi, facecolor='white', bbox_inches='tight', pad_inches=0.12)
        info = {'file': p.name, **sha256_file(p)}
        if ext == 'png':
            with Image.open(p) as im:
                im.load()
                info['dimensions'] = list(im.size)
                info['dpi'] = [round(float(x), 1) for x in im.info.get('dpi', (0, 0))]
        saved.append(info)
    plt.close(fig)
    return saved


def build_figure1(c1_manifest: dict, c2_manifest: dict, c2_bench: list):
    """Figure 1: Denominators, ENA metadata completeness, and C1 call availability."""
    fig = plt.figure(figsize=(7.4, 5.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.15, 1.0], width_ratios=[1.22, 1.0],
                           wspace=0.42, hspace=0.45)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    # Panel a: Selection funnel / denominators
    a_labels = [
        'Pathogenwatch QC-passing (taxid 573)',
        'Metadata-eligible (ST, date, ISO-2)',
        'Deduplicated BioSample universe',
        'Unique ENA BioProject mapped',
        'Option C1 union (Layer A + Layer B)',
    ]
    a_vals = [
        c1_manifest['pw_total_uuids'],
        c1_manifest['pw_metadata_eligible_uuids'],
        c1_manifest['unique_biosamples_universe'],
        c1_manifest['unique_bioproject_mapped_universe'],
        c1_manifest['c1_selected_total'],
    ]
    a_notes = [
        '144,574 (100%)',
        '113,154 (78.3% of QC-passing)',
        '75,810 (−37,344 dup. UUIDs; −33.0%)',
        '72,359 (95.4% of universe; 1,218 BioProjects)',
        '35,188 (Layer A 17,154 + Layer B 24,221; overlap 6,187)',
    ]
    a_colors = ['#A6C8E0', '#6BAED6', '#3182BD', '#08519C', PALETTE['vermilion']]

    y_a = np.arange(len(a_labels))
    ax_a.barh(y_a, a_vals, height=0.62, color=a_colors, edgecolor='none', zorder=3)
    ax_a.set_yticks(y_a, a_labels)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 228000)
    ax_a.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax_a.set_xlabel('Repository records (n)')
    style_axes(ax_a, 'x')
    for i, (v, note) in enumerate(zip(a_vals, a_notes)):
        ax_a.text(v + 2500, i, note, va='center', ha='left', fontsize=7.6, color=PALETTE['charcoal'])
    ax_a.set_title('a   Repository screening, BioSample deduplication, and Option C1 cohort selection',
                   loc='left', pad=7)

    # Panel b: ENA metadata recovery on identical 75,810 deduplicated universe
    b_labels = [
        'Unique ENA\nBioProject',
        'Valid host\nmetadata',
        'Non-placeholder\nisolation_source',
        'Standardized site\n(anatomical / non-human)',
    ]
    u_n = c1_manifest['unique_biosamples_universe']
    b_pcts = [
        100.0 * c1_manifest['unique_bioproject_mapped_universe'] / u_n,
        100.0 * c1_manifest['universe_ena_host_frac'],
        100.0 * c1_manifest['universe_ena_source_frac'],
        100.0 * c1_manifest['universe_ena_anatomical_source_frac'],
    ]
    y_b = np.arange(len(b_labels))
    ax_b.barh(y_b, b_pcts, height=0.58, color=PALETTE['teal'], alpha=0.88, zorder=3)
    ax_b.set_yticks(y_b, b_labels)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 118)
    ax_b.set_xlabel('Completeness in universe (%)')
    style_axes(ax_b, 'x')
    for i, pct in enumerate(b_pcts):
        ax_b.text(pct + 1.8, i, f'{pct:.1f}%', va='center', ha='left', fontsize=7.8,
                  fontweight='bold', color=PALETTE['charcoal'])
    ax_b.set_title('b   ENA backfill (n = 75,810 universe)', loc='left', pad=7)

    # Panel c: C1 iuc report-call availability
    st = c1_manifest['c1_status_counts']
    c_labels = ['Reported\nnot detected', 'Reported\ndetected ($\\mathit{iuc}$+)', 'Indeterminate\n(excluded)']
    c_vals = [st['not_detected_reported'], st['detected_reported'], st['indeterminate']]
    c_colors = [PALETTE['slate'], PALETTE['blue'], PALETTE['orange']]
    c_tot = c1_manifest['c1_selected_total']
    c_cls = c1_manifest['c1_classifiable_total']
    c_notes = [
        f"{c_vals[0]:,} ({100*c_vals[0]/c_cls:.2f}%)",
        f"{c_vals[1]:,} ({100*c_vals[1]/c_cls:.2f}%)",
        f"{c_vals[2]:,} ({100*c_vals[2]/c_tot:.2f}%)",
    ]
    y_c = np.arange(len(c_labels))
    ax_c.barh(y_c, c_vals, height=0.56, color=c_colors, zorder=3)
    ax_c.set_yticks(y_c, c_labels)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 44500)
    ax_c.set_xticks([0, 10000, 20000, 30000])
    ax_c.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax_c.set_xlabel('Option C1 records (n)')
    style_axes(ax_c, 'x')
    for i, (v, note) in enumerate(zip(c_vals, c_notes)):
        ax_c.text(v + 700, i, note, va='center', ha='left', fontsize=7.7, color=PALETTE['charcoal'])
    # Footnote clarifying C2 external reference relationship
    overlap = sum(int(r['overlap_with_C1_n']) for r in c2_bench)
    net_new = sum(int(r['net_new_C2_n']) for r in c2_bench)
    ax_c.text(
        0.02, -0.34,
        f"Classifiable: {c_cls:,}/{c_tot:,} (99.97%). C2 descriptive ref: {c2_manifest['c1_selected_total']:,}\n"
        f"= C1 + {net_new:,} net-new from 9 cohorts ({overlap:,} already in C1).",
        transform=ax_c.transAxes, fontsize=6.9, color=PALETTE['slate'], va='top'
    )
    ax_c.set_title('c   Option C1 Aerobactin calls', loc='left', pad=7)

    saved = save_figure(fig, 'Figure1_denominators')
    return saved, {
        'selection': dict(zip(a_labels, a_vals)),
        'ena_universe_pct': dict(zip(['unique_bioproject', 'host', 'source_text', 'anatomical_site'],
                                     [round(x, 2) for x in b_pcts])),
        'c1_calls': st,
        'c2_overlap': overlap,
        'c2_net_new': net_new,
    }


def build_figure2(models_rows: list, sens_rows: list):
    """Figure 2: Matched-support ARD and MH Odds Ratios with umbrella-project & sensitivity rows."""
    m_map = {(r['model'], r['contrast']): r for r in models_rows}
    s_map = {(r['model'], r['contrast']): r for r in sens_rows}

    late = 'late_ge2022_vs_early_le2018'
    mid = 'mid_2019_2021_vs_early_le2018'

    specs = [
        ('Late vs early (≥2022 vs ≤2018)\nAll projects', m_map[('MH_Stratified_BioProject_x_ST', late)], 'primary'),
        ('Late vs early (≥2022 vs ≤2018)\nExcl. PRJNA288601', m_map[('MH_BioProject_x_ST_LeaveOut_PRJNA288601', late)], 'leaveout'),
        ('Late vs early (≥2022 vs ≤2018)\nExcl. PRJNA288601 & PRJNA1438095', m_map[('MH_BioProject_x_ST_LeaveOut_PRJNA288601_and_PRJNA1438095', late)], 'leaveout'),
        ('Mid vs early (2019–2021 vs ≤2018)\nAll projects', m_map[('MH_Stratified_BioProject_x_ST', mid)], 'mid'),
        ('Mid vs early (2019–2021 vs ≤2018)\nExcl. PRJNA288601', m_map[('MH_BioProject_x_ST_LeaveOut_PRJNA288601', mid)], 'mid_lo'),
        ('2012–2024 window (≥2022 vs ≤2018)\nExcl. PRJNA288601', s_map[('Window_2012_2024_MH_BP_x_ST_LeaveOut_PRJNA288601', 'late_2022_2024_vs_early_2012_2018')], 'sens'),
        ('Binary cutoff (≥2020 vs ≤2019)\nExcl. PRJNA288601', s_map[('Cutoff_ge2020_vs_pre2020_MH_BP_x_ST_LeaveOut_PRJNA288601', 'ge2020_vs_le2019')], 'sens'),
    ]

    fig = plt.figure(figsize=(7.6, 5.6))
    gs = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.15, 1.0], wspace=0.10)
    ax_ard = fig.add_subplot(gs[0, 0])
    ax_or = fig.add_subplot(gs[0, 1], sharey=ax_ard)

    y_pos = np.array([0.0, 1.0, 2.0, 3.35, 4.35, 5.7, 6.7])
    ylabels = []
    exported = []

    # Subtle horizontal group dividers
    for sep_y in (2.68, 5.02):
        ax_ard.axhline(sep_y, color='#D0D6DC', linestyle=':', linewidth=0.9, zorder=1)
        ax_or.axhline(sep_y, color='#D0D6DC', linestyle=':', linewidth=0.9, zorder=1)

    for y, (lbl, r, grp) in zip(y_pos, specs):
        n_a = int(r['n_analyzed'])
        k_both = int(r['both_arm_strata'])
        k_inf = int(r['informative_strata'])
        geff = float(r['effective_n_bioprojects'])
        boot_rel = str(r['cluster_boot_reliable']).strip().lower() == 'true'

        ard = 100.0 * float(r['ard'])
        ard_lo = 100.0 * float(r['ard_lo'])
        ard_hi = 100.0 * float(r['ard_hi'])
        crude_ard = 100.0 * float(r['same_support_crude_ard'])
        b_ard_lo = 100.0 * float(r['boot_ard_lo'])
        b_ard_hi = 100.0 * float(r['boot_ard_hi'])

        or_v = float(r['or'])
        or_lo = float(r['or_lo'])
        or_hi = float(r['or_hi'])
        b_or_lo = float(r['boot_or_lo'])
        b_or_hi = float(r['boot_or_hi'])

        col = PALETTE['vermilion'] if grp in ('leaveout', 'mid_lo', 'sens') else PALETTE['blue']

        # Panel a: Cluster bootstrap interval (only drawn when G_eff >= 5, else flagged)
        if boot_rel:
            ax_ard.plot([b_ard_lo, b_ard_hi], [y + 0.19, y + 0.19], color=col, alpha=0.45,
                        linewidth=3.0, solid_capstyle='round', zorder=2)
        # Sato 95% CI + MH ARD
        ax_ard.errorbar(ard, y - 0.04, xerr=[[ard - ard_lo], [ard_hi - ard]],
                        fmt='o', markersize=5.2, color=col, ecolor=col, elinewidth=1.4,
                        capsize=3.0, zorder=4)
        # Same-support crude ARD
        ax_ard.scatter(crude_ard, y - 0.04, marker='D', s=28, facecolor='white',
                       edgecolor=PALETTE['charcoal'], linewidth=1.2, zorder=5)
        # Direct value label for MH ARD
        ard_txt = f'{ard:+.1f} pp ({ard_lo:+.1f}, {ard_hi:+.1f})'
        # Place cleanly to the right of the rightmost point in that row (unless crude is far right)
        if crude_ard > 20:
            ax_ard.text(ard_hi + 1.0, y - 0.04, ard_txt, va='center', ha='left', fontsize=6.9, color=col, fontweight='bold')
            ax_ard.text(crude_ard, y + 0.25, f'Crude {crude_ard:+.1f}', va='top', ha='center', fontsize=6.5, color=PALETTE['charcoal'])
        else:
            right_x = max(ard_hi, crude_ard, b_ard_hi if boot_rel else ard_hi)
            ax_ard.text(right_x + 1.4, y - 0.02, ard_txt, va='center', ha='left', fontsize=6.9, color=col, fontweight='bold')

        # Panel b: MH OR (log scale)
        if boot_rel:
            ax_or.plot([b_or_lo, b_or_hi], [y + 0.19, y + 0.19], color=col, alpha=0.45,
                       linewidth=3.0, solid_capstyle='round', zorder=2)
        ax_or.errorbar(or_v, y - 0.04, xerr=[[or_v - or_lo], [or_hi - or_v]],
                       fmt='o', markersize=5.2, color=col, ecolor=col, elinewidth=1.4,
                       capsize=3.0, zorder=4)
        geff_flag = '' if boot_rel else '*'
        or_txt = f'{or_v:.2f} ({or_lo:.2f}–{or_hi:.2f}) | $G_{{\\mathrm{{eff}}}}$={geff:.1f}{geff_flag}'
        ax_or.text(14.5, y - 0.02, or_txt, va='center', ha='left', fontsize=6.9, color=PALETTE['charcoal'])

        ylabels.append(f'{lbl}\n[n={n_a:,}; {k_both} strata ({k_inf} inf.)]')
        exported.append({
            'label': lbl.replace('\n', ' — '),
            'n_analyzed': n_a, 'both_arm_strata': k_both, 'informative_strata': k_inf,
            'effective_n_bioprojects': geff, 'cluster_boot_reliable': boot_rel,
            'same_support_crude_ard_pp': round(crude_ard, 2),
            'mh_ard_pp': round(ard, 2), 'sato_ci_lo_pp': round(ard_lo, 2), 'sato_ci_hi_pp': round(ard_hi, 2),
            'mh_or': round(or_v, 3), 'rbg_ci_lo': round(or_lo, 3), 'rbg_ci_hi': round(or_hi, 3),
        })

    ax_ard.set_yticks(y_pos, ylabels)
    ax_ard.invert_yaxis()
    ax_ard.axvline(0.0, color='#666666', linestyle='--', linewidth=0.9, zorder=1)
    ax_ard.set_xlim(-6.5, 36.5)
    ax_ard.set_xlabel('Risk difference (percentage points)')
    ax_ard.set_title('a   Same-support crude vs. MH ARD', loc='left', pad=7)
    style_axes(ax_ard, 'x')

    ax_or.set_xscale('log')
    ax_or.axvline(1.0, color='#666666', linestyle='--', linewidth=0.9, zorder=1)
    ax_or.set_xlim(0.45, 165.0)
    ax_or.set_xticks([0.5, 1.0, 2.0, 5.0, 10.0])
    ax_or.set_xticklabels(['0.5', '1', '2', '5', '10'])
    ax_or.tick_params(axis='y', left=False, labelleft=False)
    ax_or.set_xlabel('Within-BioProject × ST MH OR (log scale)')
    ax_or.set_title('b   MH OR (RBG 95% CI) & $G_{\\mathrm{eff}}$', loc='left', pad=7)
    style_axes(ax_or, 'x')

    # Shared legend at bottom
    handles = [
        Line2D([], [], marker='o', color=PALETTE['blue'], lw=1.4, markersize=5.2,
               label='MH point estimate & analytic 95% CI (Sato RD / RBG OR; all projects)'),
        Line2D([], [], marker='o', color=PALETTE['vermilion'], lw=1.4, markersize=5.2,
               label='MH estimate excluding PRJNA288601'),
        Line2D([], [], marker='D', markerfacecolor='white', markeredgecolor=PALETTE['charcoal'],
               lw=0, markersize=5.2, label='Same-support unadjusted ARD'),
        Line2D([], [], color='#666666', alpha=0.45, lw=3.0,
               label='BioProject-cluster bootstrap 95% CI (shown only when $G_{\\mathrm{eff}}$ ≥ 5; *$G_{\\mathrm{eff}}$ < 5 unreliable)'),
    ]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.54, -0.09),
               ncol=2, frameon=False, fontsize=7.2)

    saved = save_figure(fig, 'Figure2_same_support')
    return saved, exported


def build_figure3(frame_rows: list, c2_bench: list):
    """Figure 3: C1 Layer-A sampling frames (panel a) and C2 9 external reference cohorts (panel b)."""
    frames = [r for r in frame_rows if r['period'] == 'ALL' and int(r['classifiable']) > 0]
    frames.sort(key=lambda r: r['sampling_frame'])

    # Separate C2 cohorts by period coverage (early-only vs mid/late), alphabetical within group
    c2_early = sorted([r for r in c2_bench if int(r['early_n']) > 0 and int(r['late_n']) == 0],
                      key=lambda r: r['BioProject'])
    c2_late = sorted([r for r in c2_bench if int(r['late_n']) > 0],
                     key=lambda r: r['BioProject'])
    c2_ordered = c2_early + c2_late

    fig = plt.figure(figsize=(7.6, 6.8))
    gs = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.08, 1.0], hspace=0.34)
    ax_a = fig.add_subplot(gs[0])
    ax_b = fig.add_subplot(gs[1])

    # Panel a: C1 Layer-A Tier-1 Sampling Frames (alphabetical order)
    y_a = np.arange(len(frames))
    a_ylabels = []
    for i, r in enumerate(frames):
        sf = r['sampling_frame']
        p = 100.0 * float(r['prop'])
        lo = 100.0 * float(r['ci_lo'])
        hi = 100.0 * float(r['ci_hi'])
        n_cls = int(r['classifiable'])
        is_special = sf in ('Umbrella_HAI_PRJNA288601', 'Unverified_BSI_PRJNA1438095',
                            'Hospital_Clinical_Unverified', 'Public_Health_HAI_Unverified')
        col = PALETTE['vermilion'] if sf in ('Umbrella_HAI_PRJNA288601', 'Unverified_BSI_PRJNA1438095') else (
            PALETTE['orange'] if is_special else PALETTE['blue'])
        ax_a.errorbar(p, i, xerr=[[p - lo], [hi - p]], fmt='s', markersize=5.0,
                      color=col, ecolor=col, elinewidth=1.4, capsize=3.0, zorder=4)
        ax_a.text(hi + 1.0, i, f'{p:.1f}% ({lo:.1f}–{hi:.1f}%)  [n={n_cls:,}]',
                  va='center', ha='left', fontsize=7.3, color=PALETTE['charcoal'])
        a_ylabels.append(FRAME_LABELS.get(sf, sf.replace('_', ' ')))

    ax_a.set_yticks(y_a, a_ylabels)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-1.0, 78.0)
    ax_a.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax_a.set_xlabel('Reported $\\mathit{iuc}$ detection among classifiable records (%) — Wilson 95% CI')
    ax_a.set_title('a   C1 Layer-A Tier-1 sampling frames (18 BioProjects, alphabetical; n = 17,151 classifiable)',
                   loc='left', pad=7)
    style_axes(ax_a, 'x')
    handles_a = [
        Line2D([], [], marker='s', color=PALETTE['blue'], lw=1.4, markersize=5, label='Verified surveillance / outbreak / veterinary frame'),
        Line2D([], [], marker='s', color=PALETTE['orange'], lw=1.4, markersize=5, label='Unverified-protocol clinical / PHL frame'),
        Line2D([], [], marker='s', color=PALETTE['vermilion'], lw=1.4, markersize=5, label='Dominant umbrella (PRJNA288601) / high-$\\mathit{iuc}$ unverified BSI'),
    ]
    ax_a.legend(handles=handles_a, loc='upper right', frameon=True, facecolor='white',
                edgecolor='#E0E4E8', fontsize=6.9)

    # Panel b: C2 External Benchmark Cohorts (descriptive reference only, grouped by period coverage)
    y_b = np.array([0, 1, 2, 3, 4, 5, 6, 7.6, 8.6])
    ax_b.axhline(6.8, color='#C8CFD6', linestyle='--', linewidth=0.9, zorder=1)
    ax_b.text(76.5, 0.0, 'Early-only (≤2018; 7 cohorts)', va='center', ha='right',
              fontsize=7.2, fontweight='bold', color=PALETTE['slate'],
              bbox=dict(boxstyle='round,pad=0.2', facecolor=PALETTE['pale_bg'], edgecolor='#D9DEE3'))
    ax_b.text(76.5, 7.6, 'Mid/late only (≥2021; 2 cohorts)', va='center', ha='right',
              fontsize=7.2, fontweight='bold', color=PALETTE['teal'],
              bbox=dict(boxstyle='round,pad=0.2', facecolor='#EDF8F4', edgecolor='#BFE4D7'))

    b_ylabels = []
    for y, r in zip(y_b, c2_ordered):
        bp = r['BioProject']
        p = 100.0 * float(r['prop'])
        lo = 100.0 * float(r['ci_lo'])
        hi = 100.0 * float(r['ci_hi'])
        n_cls = int(r['classifiable'])
        ov = int(r['overlap_with_C1_n'])
        is_late = int(r['late_n']) > 0
        col = PALETTE['teal'] if is_late else PALETTE['slate']
        ax_b.errorbar(p, y, xerr=[[p - lo], [hi - p]], fmt='o', markersize=5.0,
                      color=col, ecolor=col, elinewidth=1.4, capsize=3.0, zorder=4)
        ax_b.text(hi + 1.0, y,
                  f"{p:.1f}% ({lo:.1f}–{hi:.1f}%)  [n={n_cls:,}; {r['min_year']}–{r['max_year']}; C1 ovlp {ov:,}]",
                  va='center', ha='left', fontsize=7.2, color=PALETTE['charcoal'])
        b_ylabels.append(f"{bp}: {BENCHMARK_SHORT.get(bp, r['benchmark_label'])}")

    ax_b.set_yticks(y_b, b_ylabels)
    ax_b.invert_yaxis()
    ax_b.set_xlim(-1.0, 78.0)
    ax_b.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax_b.set_xlabel('Reported $\\mathit{iuc}$ detection among classifiable records (%) — Wilson 95% CI')
    ax_b.set_title('b   C2 external descriptive benchmark cohorts (9 BioProjects; 0/9 span both ≤2018 and ≥2022)',
                   loc='left', pad=7)
    style_axes(ax_b, 'x')

    saved = save_figure(fig, 'Figure3_sampling_frames')
    return saved, {'c1_layerA_frames': frames, 'c2_benchmarks': c2_ordered}


def build_figure4(stats_json: dict, tier1_rows: list, year_rows: list):
    """Figure 4: Exposure common support (a), annual trajectory 2012-2026 (b), Tier-1 period coverage (c)."""
    fig = plt.figure(figsize=(7.6, 8.0))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[0.90, 1.52], width_ratios=[1.04, 1.12],
                           wspace=0.34, hspace=0.44)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Panel a: Exposure common support
    sup = stats_json['temporal_exposure_support']
    late = 'late_ge2022_vs_early_le2018'
    mid = 'mid_2019_2021_vs_early_le2018'
    cats = ['≥2022 vs ≤2018\n(Primary)', '2019–2021 vs ≤2018\n(Intermediate)']
    tot = [sup[late]['both_period_n_all'], sup[mid]['both_period_n_all']]
    exc = [sup[late]['both_period_n_excl_PRJNA288601'], sup[mid]['both_period_n_excl_PRJNA288601']]
    tot_meta = [
        f"{tot[0]:,} ({sup[late]['both_period_bioprojects_all']} proj., {sup[late]['informative_discordant_strata_all']} inf.)",
        f"{tot[1]:,} ({sup[mid]['both_period_bioprojects_all']} proj., {sup[mid]['informative_discordant_strata_all']} inf.)",
    ]
    exc_meta = [
        f"{exc[0]:,} (−82.0%; {sup[late]['informative_discordant_strata_excl_PRJNA288601']} inf.)",
        f"{exc[1]:,} (−30.4%; {sup[mid]['informative_discordant_strata_excl_PRJNA288601']} inf.)",
    ]

    y_a = np.arange(2)
    ax_a.barh(y_a - 0.18, tot, height=0.32, color=PALETTE['blue'], label='All projects', zorder=3)
    ax_a.barh(y_a + 0.18, exc, height=0.32, color=PALETTE['vermilion'], label='Excl. PRJNA288601', zorder=3)
    ax_a.set_yticks(y_a, cats)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 16200)
    ax_a.set_xticks([0, 3000, 6000, 9000])
    ax_a.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax_a.set_xlabel('Both-period BioProject × ST records (n)')
    ax_a.set_title('a   Exposure common support', loc='left', pad=22)
    style_axes(ax_a, 'x')
    for i in range(2):
        ax_a.text(tot[i] + 220, i - 0.18, tot_meta[i], va='center', ha='left', fontsize=6.9, color=PALETTE['charcoal'])
        ax_a.text(exc[i] + 220, i + 0.18, exc_meta[i], va='center', ha='left', fontsize=6.9, color=PALETTE['vermilion'], fontweight='bold')
    ax_a.legend(loc='lower left', bbox_to_anchor=(0.0, 1.01), ncol=2, frameon=False, fontsize=7.1)

    # Panel b: Annual reported detection trajectory 2012-2026
    yr_all = [r for r in year_rows if r['subset'] == 'C1_all' and 2012 <= int(r['year']) <= 2026]
    yr_exc = [r for r in year_rows if r['subset'] == 'C1_excl_PRJNA288601' and 2012 <= int(r['year']) <= 2026]
    yrs = [int(r['year']) for r in yr_all]
    p_all = np.array([100.0 * float(r['prop']) for r in yr_all])
    lo_all = np.array([100.0 * float(r['ci_lo']) for r in yr_all])
    hi_all = np.array([100.0 * float(r['ci_hi']) for r in yr_all])

    p_exc = np.array([100.0 * float(r['prop']) for r in yr_exc])
    lo_exc = np.array([100.0 * float(r['ci_lo']) for r in yr_exc])
    hi_exc = np.array([100.0 * float(r['ci_hi']) for r in yr_exc])

    ax_b.axvspan(2024.5, 2026.5, color='#FFF3E0', alpha=0.65, zorder=0)
    ax_b.fill_between(yrs, lo_all, hi_all, color=PALETTE['blue'], alpha=0.16, zorder=2)
    ax_b.plot(yrs, p_all, '-o', markersize=3.8, linewidth=1.6, color=PALETTE['blue'],
              label='Option C1 all', zorder=4)
    ax_b.fill_between(yrs, lo_exc, hi_exc, color=PALETTE['vermilion'], alpha=0.14, zorder=2)
    ax_b.plot(yrs, p_exc, '--s', markersize=3.4, linewidth=1.4, color=PALETTE['vermilion'],
              label='C1 excl. PRJNA288601', zorder=4)
    ax_b.annotate('2024 peak\n48.4%', xy=(2024, p_all[yrs.index(2024)]),
                  xytext=(2020.2, 48.0), fontsize=7.0, fontweight='bold', color=PALETTE['dark_blue'],
                  arrowprops=dict(arrowstyle='->', color=PALETTE['dark_blue'], lw=0.8))
    ax_b.annotate('2025 drop\n(24.0% / 19.3%)', xy=(2025, p_exc[yrs.index(2025)]),
                  xytext=(2021.3, 4.5), fontsize=6.7, color=PALETTE['slate'],
                  arrowprops=dict(arrowstyle='->', color=PALETTE['slate'], lw=0.8))
    ax_b.text(2025.5, 58.2, 'Recent /\npartial\nyears', ha='center', va='top', fontsize=6.3,
              color='#9A6700', style='italic')
    ax_b.set_xlim(2011.6, 2026.6)
    ax_b.set_ylim(-2, 60)
    ax_b.set_xticks([2012, 2014, 2016, 2018, 2020, 2022, 2024, 2026])
    ax_b.set_xlabel('Platform-reported year')
    ax_b.set_ylabel('Reported $\\mathit{iuc}$+ (%)')
    ax_b.set_title('b   Annual unadjusted C1 trajectory (2012–2026)', loc='left', pad=22)
    style_axes(ax_b, 'y')
    ax_b.legend(loc='lower left', bbox_to_anchor=(0.0, 1.01), ncol=2, frameon=False, fontsize=7.0)

    # Panel c: Tier-1 BioProject 100% normalized period composition + exact n callouts
    t1 = sorted(tier1_rows, key=lambda r: r['BioProject'])
    y_c = np.arange(len(t1))
    e_pct = np.array([100.0 * int(r['early_n']) / int(r['total']) for r in t1])
    m_pct = np.array([100.0 * int(r['mid_n']) / int(r['total']) for r in t1])
    l_pct = np.array([100.0 * int(r['late_n']) / int(r['total']) for r in t1])

    ax_c.barh(y_c, e_pct, height=0.66, color='#7D8B99', label='≤2018 (Early)', zorder=3)
    ax_c.barh(y_c, m_pct, left=e_pct, height=0.66, color=PALETTE['blue'], label='2019–2021 (Middle)', zorder=3)
    ax_c.barh(y_c, l_pct, left=e_pct + m_pct, height=0.66, color=PALETTE['orange'], label='≥2022 (Late)', zorder=3)

    c_ylabels = []
    for i, r in enumerate(t1):
        bp = r['BioProject']
        tot_n = int(r['total'])
        en, mn, ln = int(r['early_n']), int(r['mid_n']), int(r['late_n'])
        both_el = int(r['has_both_early_and_late']) == 1
        star = '' if both_el else ' †'
        tag = '  [Umbrella; 58.4% of Layer A]' if bp == 'PRJNA288601' else ''
        c_ylabels.append(f'{bp}{star}')
        txt_col = PALETTE['vermilion'] if bp == 'PRJNA288601' else (PALETTE['charcoal'] if both_el else PALETTE['slate'])
        weight = 'bold' if bp == 'PRJNA288601' else 'normal'
        ax_c.text(101.5, i, f'n={tot_n:,}  ({en:,} / {mn:,} / {ln:,}){tag}',
                  va='center', ha='left', fontsize=7.0, color=txt_col, fontweight=weight)

    ax_c.set_yticks(y_c, c_ylabels)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 166)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_xticklabels(['0%', '25%', '50%', '75%', '100%'])
    ax_c.set_xlabel('Period share within each Tier-1 BioProject (% of selected records); exact counts (≤2018 / 2019–2021 / ≥2022) at right')
    ax_c.set_title('c   Tier-1 BioProject period composition (18 projects; † = 8 projects lacking ≤2018 or ≥2022 records)',
                   loc='left', pad=22)
    style_axes(ax_c, 'x')
    ax_c.legend(loc='lower left', bbox_to_anchor=(0.0, 1.005), ncol=3,
                frameon=False, fontsize=7.2)

    saved = save_figure(fig, 'Figure4_temporal_support')
    return saved, {
        'exposure_support': sup,
        'annual_2012_2026_n_years': len(yrs),
        'tier1_projects_count': len(t1),
        'tier1_missing_early_or_late': sum(1 for r in t1 if int(r['has_both_early_and_late']) == 0),
    }


def main():
    configure_style()
    frozen_inputs = [
        C1_DIR / 'run_manifest.json',
        C1_DIR / 'statistical_summary.json',
        C1_DIR / 'temporal_model_comparison.tsv',
        C1_DIR / 'sensitivity_windows_and_cutoffs.tsv',
        C1_DIR / 'by_frame_period_summary.tsv',
        C1_DIR / 'tier1_bioproject_summary.tsv',
        C1_DIR / 'by_year_summary.tsv',
        C2_DIR / 'run_manifest.json',
        C2_DIR / 'benchmark_9cohorts_summary.tsv',
    ]
    before_hashes = {str(p.relative_to(REPO_ROOT)): sha256_file(p) for p in frozen_inputs}

    c1_manifest = json.loads((C1_DIR / 'run_manifest.json').read_text(encoding='utf-8'))
    c2_manifest = json.loads((C2_DIR / 'run_manifest.json').read_text(encoding='utf-8'))
    stats_json = json.loads((C1_DIR / 'statistical_summary.json').read_text(encoding='utf-8'))
    models_rows = read_tsv(C1_DIR / 'temporal_model_comparison.tsv')
    sens_rows = read_tsv(C1_DIR / 'sensitivity_windows_and_cutoffs.tsv')
    frame_rows = read_tsv(C1_DIR / 'by_frame_period_summary.tsv')
    tier1_rows = read_tsv(C1_DIR / 'tier1_bioproject_summary.tsv')
    year_rows = read_tsv(C1_DIR / 'by_year_summary.tsv')
    c2_bench = read_tsv(C2_DIR / 'benchmark_9cohorts_summary.tsv')

    all_saved = []
    fig_data = {}
    for fn, args, key in [
        (build_figure1, (c1_manifest, c2_manifest, c2_bench), 'Figure1_denominators'),
        (build_figure2, (models_rows, sens_rows), 'Figure2_same_support'),
        (build_figure3, (frame_rows, c2_bench), 'Figure3_sampling_frames'),
        (build_figure4, (stats_json, tier1_rows, year_rows), 'Figure4_temporal_support'),
    ]:
        saved, payload = fn(*args)
        all_saved.extend(saved)
        fig_data[key] = payload

    after_hashes = {str(p.relative_to(REPO_ROOT)): sha256_file(p) for p in frozen_inputs}
    assert before_hashes == after_hashes, 'Frozen inputs were modified!'

    (OUT_DIR / 'figure_data.json').write_text(json.dumps(fig_data, indent=2), encoding='utf-8')
    manifest = {
        'scope': 'microbial_genomics_figure_refinement_aggregate_only',
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'rendering_environment': {
            'python': platform.python_version(),
            'platform': platform.platform(),
            'matplotlib': matplotlib.__version__,
            'numpy': np.__version__,
            'pillow': Image.__version__,
        },
        'frozen_inputs_unchanged': True,
        'input_fingerprints': before_hashes,
        'outputs': all_saved,
    }
    (OUT_DIR / 'figure_build_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    print(f'Successfully built {len(all_saved)} figure files in {OUT_DIR}')


if __name__ == '__main__':
    main()
