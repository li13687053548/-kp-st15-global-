import csv
import json
import os
import sys
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style_ncomms import (
    apply_ncomms_style, add_panel_label, save_figure,
    KL_COLORS, INK, CHARCOAL, MUTED, CARD_BG, CARD_EC
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
apply_ncomms_style()

census = list(csv.DictReader(open("results/summary/step5_pw_kl19_ol2a2_st_census.tsv", encoding="utf-8"), delimiter="\t"))
metrics = list(csv.DictReader(open("results/summary/step5_candidate_metrics.tsv", encoding="utf-8"), delimiter="\t"))
prof_rows = list(csv.DictReader(open("results/summary/step5_1kb_snp_profiles.tsv", encoding="utf-8"), delimiter="\t"))

COLORS = {
    "ST15_KL19-Clade1": KL_COLORS["KL19"],
    "ST15_KL19-Clade2": "#7F1D1D",
    "ST15_KL24": KL_COLORS["KL24"],
    "ST2237": "#F87171",
    "ST1161": KL_COLORS["KL112"],
    "ST967": KL_COLORS["KL10"],
    "ST29": KL_COLORS["KL48"],
    "ST16": "#D97706",
    "ST859": KL_COLORS["KL28"],
    "ST340": "#3B82F6",
    "ST11": "#B45309",
    "OTHER": "#94A3B8",
}

fig = plt.figure(figsize=(13.4, 11.0))
gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[0.95, 1.15], hspace=0.38)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[0.96, 1.10], wspace=0.30)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.04, 1.00], wspace=0.56)

# Panel a: Pathogenwatch census of KL19 + OL2a.2 (n = 865 unique BioSamples)
axA = fig.add_subplot(gs_top[0, 0])
top_c = [r for r in census if r["st"] != "UNASSIGNED" and len(r["st"]) <= 6][:13]
y_a = np.arange(len(top_c))
vals_a = [int(r["n_unique"]) for r in top_c]
bar_cols_a = []
for r in top_c:
    st = r["st"]
    if st == "15": bar_cols_a.append(KL_COLORS["KL19"])
    elif st == "29": bar_cols_a.append(COLORS["ST29"])
    elif st == "967": bar_cols_a.append(COLORS["ST967"])
    elif st == "1161": bar_cols_a.append(COLORS["ST1161"])
    elif st == "2237": bar_cols_a.append(COLORS["ST2237"])
    elif st in ("16", "859", "340"): bar_cols_a.append("#D97706")
    else: bar_cols_a.append("#CBD5E1")

axA.barh(y_a, vals_a, height=0.64, color=bar_cols_a, edgecolor="white", linewidth=0.5)
for i, r in enumerate(top_c):
    st = r["st"]
    n = int(r["n_unique"])
    tag = ""
    if st == "15": tag = " (Focal ST15)"
    elif st in ("29", "967", "1161"): tag = " (Shared tract, compared)"
    elif st == "2237": tag = " (CG15-SLV)"
    elif st in ("16", "859", "340"): tag = " (Partial downstream)"
    axA.text(n + 6, i, f"{n}{tag}", va="center", ha="left", fontsize=7.8,
             fontweight="bold" if st in ("15", "29", "967", "1161") else "normal", color=CHARCOAL)

axA.set_yticks(y_a)
axA.set_yticklabels([f"ST{r['st']}" for r in top_c], fontweight="bold", fontsize=8.2)
axA.invert_yaxis()
axA.set_xlim(0, 680)
axA.set_xlabel("Unique BioSamples (n = 865; 14 of 33 non-ST15 STs compared)")
axA.set_title("Pathogenwatch census of K. pneumoniae KL19 + OL2α.2", loc="left", pad=8)
add_panel_label(axA, "a", x=-0.15, y=1.05)
axA.grid(axis="x")
axA.set_axisbelow(True)

# Panel b: Tract vs background divergence across 95 compared genomes
axB = fig.add_subplot(gs_top[0, 1])
axB.add_patch(plt.Rectangle((5.7, -0.45), 1.75, 1.30, facecolor="#EFF6FF", edgecolor=KL_COLORS["KL112"],
                            lw=1.0, ls="--", alpha=0.85, zorder=1))
axB.annotate("Shared low-SNP tract (compared STs)\nST1161 (12 SNPs), ST967 (12–16),\nST29 (30); 34×–84× contrast",
             xy=(6.45, 0.10), xytext=(1.65, 0.55),
             fontsize=7.6, fontweight="bold", color="#1E3A5F",
             bbox=dict(boxstyle="round,pad=0.30", facecolor="#EFF6FF", edgecolor="#93C5FD", lw=0.8),
             arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL112"], lw=1.0))

for r in metrics:
    g = r["group"]
    x = float(r["bg_snps_per_kb"])
    y = float(r["tract_snps_per_kb"])
    col = COLORS.get(g, COLORS["OTHER"])
    mk, sz, z = "o", 34, 3
    if g in ("ST15_KL19-Clade1", "ST15_KL19-Clade2"): mk, sz, z = "D", 40, 5
    elif g == "ST15_KL24": mk, sz, z = "s", 58, 5
    elif g == "ST2237": mk, sz, z = "^", 40, 4
    elif g in ("ST1161", "ST967", "ST29"): mk, sz, z = "o", 46, 5
    axB.scatter([x], [y], color=col, marker=mk, s=sz, edgecolors="white", linewidths=0.5, alpha=0.92, zorder=z)

axB.annotate("ST15-KL24 (1997 ref.)\n(12.88 vs 0.18/kb)", xy=(0.18, 12.88), xytext=(1.05, 12.2),
             fontsize=7.8, fontweight="bold", color=KL_COLORS["KL24"],
             arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL24"], lw=0.9))
axB.annotate("ST15-KL19 controls\n+ ST2237 (CG15-SLV)", xy=(0.08, 0.04), xytext=(0.45, 2.55),
             fontsize=7.6, fontweight="bold", color="#7F1D1D",
             arrowprops=dict(arrowstyle="->", color="#7F1D1D", lw=0.9))
axB.annotate("Partial downstream match\n(ST16, ST859, ST340, ST11-CL)",
             xy=(6.40, 3.05), xytext=(1.85, 4.65),
             fontsize=7.6, color="#92400E",
             arrowprops=dict(arrowstyle="->", color="#D97706", lw=0.9))
axB.annotate("Divergent compared STs\n(ST1, ST1440, ST17, ST13, ST659)",
             xy=(6.45, 8.30), xytext=(1.85, 9.65),
             fontsize=7.6, color=CHARCOAL,
             arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.9))

axB.set_xlim(-0.35, 7.65)
axB.set_ylim(-0.7, 14.0)
axB.set_xlabel("Background divergence outside 207 kb tract (SNPs / kb)")
axB.set_ylabel("Recombinant tract divergence (SNPs / kb)")
axB.set_title("Tract vs background divergence across 95 compared genomes", loc="left", pad=8)
add_panel_label(axB, "b", x=-0.12, y=1.05)
axB.grid(True)
axB.set_axisbelow(True)

# Panel c: 1 kb sliding-window SNP profiles across 1,659-1,920 kb (SAMN16770105)
gs_c = gridspec.GridSpecFromSubplotSpec(6, 1, subplot_spec=gs_bot[0, 0], hspace=0.20)
tracks = [
    ("ST15_KL24_REF__SAMN22024781", "ST15-KL24 ref.\n(France 1997)", KL_COLORS["KL24"]),
    ("ST1161__SAMN29188336",        "ST1161 (BD 2005)\n12 SNPs (0.08/kb)", KL_COLORS["KL112"]),
    ("ST967__SAMEA7077359",         "ST967 (TH 2018)\n13 SNPs (0.08/kb)", KL_COLORS["KL10"]),
    ("ST29__SAMN42353899",          "ST29 (BG 2009)\n30 SNPs (0.19/kb)", KL_COLORS["KL48"]),
    ("ST16__SAMEA4532093",          "ST16 (partial)\n302 SNPs (1.91/kb)", "#D97706"),
    ("ST859__SAMN25166420",         "ST859 (partial)\n637 SNPs (3.10/kb)", KL_COLORS["KL28"]),
]

prof_by_lbl = defaultdict(list)
for r in prof_rows:
    prof_by_lbl[r["label"]].append((int(r["win_kb"]), int(r["snps"])))

for idx, (lbl, tname, col) in enumerate(tracks):
    ax = fig.add_subplot(gs_c[idx, 0])
    pts = sorted(prof_by_lbl[lbl])
    xs = np.array([p[0] for p in pts])
    ys = np.array([min(p[1], 30) for p in pts])
    mask = (xs >= 1580) & (xs <= 1960)
    xs, ys = xs[mask], ys[mask]

    ax.axvspan(1659, 1920, facecolor="#F1F5F9", alpha=0.90, zorder=0)
    ax.axvline(1659, color=KL_COLORS["KL19"], lw=0.95, ls="--", zorder=4)
    ax.axvline(1920, color=KL_COLORS["KL19"], lw=0.95, ls="--", zorder=4)
    ax.bar(xs, ys, width=1.0, color=col, edgecolor="none", alpha=0.92, zorder=2)

    ax.set_xlim(1580, 1960)
    ax.set_ylim(0, 32)
    ax.set_yticks([0, 20])
    ax.set_ylabel(tname, rotation=0, ha="right", va="center", fontsize=7.6, fontweight="bold", color=col, labelpad=8)
    ax.tick_params(axis="y", labelsize=7.4)
    if idx == 0:
        ax.set_title("1 kb SNP profiles across 1,659–1,920 kb (SAMN16770105)", loc="left", pad=20)
        add_panel_label(ax, "c", x=-0.16, y=1.35)
        ax.text(1659, 33.5, "1,659 kb", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=KL_COLORS["KL19"])
        ax.text(1920, 33.5, "1,920 kb", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=KL_COLORS["KL19"])
    if idx < len(tracks) - 1:
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
    else:
        ax.set_xlabel("SAMN16770105 coordinate (kb; capped at 30/kb; 0 = 0 SNPs or unaligned)")

# Panel d: Neutral ranked bar chart of best-isolate tract SNP density + ML super-clade status
axD = fig.add_subplot(gs_bot[0, 1])
clade_bars = [
    ("ST15-KL19 Clade 1 (n=4)",      0.035, "Focal ST15-KL19",   KL_COLORS["KL19"]),
    ("ST15-KL19 Clade 2 (n=4)",      0.045, "Focal ST15-KL19",   "#7F1D1D"),
    ("ST2237 (n=8, CG15-SLV)",       0.044, "Nested in C1 (96%)", "#F87171"),
    ("ST1161 (n=8, BD/SG/CL)*",      0.076, "Super-clade (85%)", KL_COLORS["KL112"]),
    ("ST967 (n=8, Asia/Global)*",    0.083, "Super-clade (100%)", KL_COLORS["KL10"]),
    ("ST29 (n=8, Global n=234)*",    0.191, "Super-clade (100%)", KL_COLORS["KL48"]),
    ("ST11-Chile (n=2, nested)",     1.588, "In ST1161 (84%)",   "#B45309"),
    ("ST16 (n=5, partial)",          1.908, "Outgroup (100%)",   "#D97706"),
    ("ST859 (n=5, partial)",         3.097, "Outgroup (100%)",   KL_COLORS["KL28"]),
    ("ST340 (n=8, partial)",         3.653, "Outgroup (100%)",   "#3B82F6"),
    ("ST1 (n=8)",                    5.987, "Outgroup (100%)",   "#94A3B8"),
    ("ST1440 / ST17 / ST13 / ST659", 8.500, "Outgroup (100%)",   "#CBD5E1"),
    ("ST15-KL24 ref. (n=1)",        12.882, "ST15-KL24 ref.",    KL_COLORS["KL24"]),
]

y_d = np.arange(len(clade_bars))
vals_d = [x[1] for x in clade_bars]
cols_d = [x[3] for x in clade_bars]

axD.barh(y_d, vals_d, height=0.64, color=cols_d, edgecolor="white", linewidth=0.5)
axD.axhline(5.5, color=KL_COLORS["KL112"], lw=1.0, ls="--")
axD.text(23.5, 4.95, "↑ ML tree UFBoot = 100%\nShared-haplotype\nsuper-clade (n = 43)",
         ha="right", va="bottom", fontsize=7.4, fontweight="bold", color="#1E3A5F",
         bbox=dict(boxstyle="round,pad=0.28", facecolor="#EFF6FF", edgecolor="#93C5FD", lw=0.8))

for i, (nm, snpkb, note, col) in enumerate(clade_bars):
    axD.text(snpkb + 0.25, i, f"{snpkb:.2f}/kb | {note}", va="center", ha="left",
             fontsize=7.5, fontweight="bold" if "*" in nm else "normal", color=CHARCOAL)

axD.set_yticks(y_d)
axD.set_yticklabels([x[0] for x in clade_bars], fontsize=7.8, fontweight="bold")
axD.invert_yaxis()
axD.set_xlim(0, 24.2)
axD.set_xlabel("Best-isolate SNP density in 207 kb tract (SNPs / kb; * = non-CG15)")
axD.set_title("Best-isolate tract SNP density & ML super-clade status", loc="left", pad=8)
add_panel_label(axD, "d", x=-0.30, y=1.05)
axD.grid(axis="x")
axD.set_axisbelow(True)

save_figure(fig, "results/figures/Fig3_ST15_KL19_recomb_haplotype_comparison")
