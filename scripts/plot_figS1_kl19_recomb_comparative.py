import csv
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
    apply_ncomms_style, align_2x2_panel_labels, save_figure,
    KL_COLORS, INK, CHARCOAL, MUTED, CARD_BG, CARD_EC
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
apply_ncomms_style()

census = list(csv.DictReader(open("results/summary/step5_pw_kl19_ol2a2_st_census.tsv", encoding="utf-8"), delimiter="\t"))
metrics = list(csv.DictReader(open("results/summary/step5_candidate_metrics.tsv", encoding="utf-8"), delimiter="\t"))
prof_rows = list(csv.DictReader(open("results/summary/step5_1kb_snp_profiles.tsv", encoding="utf-8"), delimiter="\t"))

# Count how many representatives per ST were actually aligned
comp_counts = defaultdict(int)
for m in metrics:
    comp_counts[m["st_pw"]] += 1

ST_COL = {
    "ST15": KL_COLORS["KL19"],
    "ST15_KL19-Clade1": KL_COLORS["KL19"],
    "ST15_KL19-Clade2": "#7F1D1D",
    "ST15_KL24": KL_COLORS["KL24"],
    "ST1161": KL_COLORS["KL112"],
    "ST967": KL_COLORS["KL10"],
    "ST29": KL_COLORS["KL48"],
    "ST2237": "#F87171",
    "ST16": "#D97706",
    "ST859": KL_COLORS["KL28"],
    "ST340": "#3B82F6",
    "ST11": "#B45309",
    "ST1": "#94A3B8",
    "ST1440": "#CBD5E1",
    "ST17": "#CBD5E1",
    "ST13": "#CBD5E1",
    "ST659": "#CBD5E1",
    "ST1271": "#CBD5E1",
}

fig = plt.figure(figsize=(12.2, 11.2))
gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[0.96, 1.24], hspace=0.40)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.05, 1.05], wspace=0.34)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.00, 1.06], wspace=0.50)

# Panel a: Pathogenwatch global census of KL19 + OL2a.2 (n = 865 unique BioSamples)
axA = fig.add_subplot(gs_top[0, 0])
top_c = [r for r in census if r["st"] not in ("Unassigned", "ST15-1LV")][:13]
y_a = np.arange(len(top_c))
vals_a = [int(r["n_unique"]) for r in top_c]
cols_a = [ST_COL.get(f"ST{r['st']}", "#CBD5E1") for r in top_c]

axA.barh(y_a, vals_a, height=0.66, color=cols_a, edgecolor="white", linewidth=0.5)
for i, r in enumerate(top_c):
    st_num = r["st"]
    st = f"ST{st_num}"
    n = int(r["n_unique"])
    nc = comp_counts.get(st_num, 0)
    if st == "ST15":
        tag = " (focal; 8 ctrl)"
    elif st in ("ST29", "ST967", "ST1161"):
        tag = f" (shared; {nc} aligned)"
    elif st == "ST2237":
        tag = f" (CG15-SLV; {nc})"
    elif st in ("ST16", "ST859", "ST340"):
        tag = f" (partial; {nc})"
    elif nc > 0:
        tag = f" ({nc} aligned)"
    else:
        tag = ""
    axA.text(n + 8, i, f"{n}{tag}", va="center", ha="left", fontsize=9.8,
             fontweight="bold" if st in ("ST15", "ST29", "ST967", "ST1161") else "normal",
             color=CHARCOAL)

axA.set_yticks(y_a)
axA.set_yticklabels([f"ST{r['st']}" for r in top_c], fontweight="bold", fontsize=9.8)
axA.invert_yaxis()
axA.set_xlim(0, 745)
axA.set_xlabel("Unique BioSamples (n = 865; 14 of 33 non-ST15 STs compared)")
axA.set_title("Pathogenwatch census of K. pneumoniae KL19 + OL2α.2", loc="left", pad=8)
axA.grid(axis="x")
axA.set_axisbelow(True)

# Panel b: Tract SNP Density vs Chromosomal Background Divergence (n = 95)
axB = fig.add_subplot(gs_top[0, 1])
axB.add_patch(plt.Rectangle((5.7, -0.35), 1.75, 1.35, facecolor="#EFF6FF", edgecolor=KL_COLORS["KL112"],
                            lw=1.1, ls="--", zorder=1))
axB.annotate(
    "Shared low-SNP tract\nST1161 (12), ST967 (12–16),\nST29 (30); 34×–84× contrast",
    xy=(6.48, 0.14), xytext=(1.25, 0.25),
    fontsize=9.8, fontweight="bold", color="#1E3A5F",
    bbox=dict(boxstyle="round,pad=0.30", facecolor="#EFF6FF", edgecolor="#93C5FD", lw=0.8),
    arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL112"], lw=1.1),
)

for r in metrics:
    g = r["group"]
    bg = float(r["bg_snps_per_kb"])
    tr = float(r["tract_snps_per_kb"])
    col = ST_COL.get(g, "#94A3B8")
    mk = "D" if r["role"] == "st15_kl19_ctrl" else ("s" if r["role"] == "outgroup_ref" else "o")
    sz = 56 if g in ("ST1161", "ST967", "ST29", "ST15_KL24") else 38
    zo = 6 if g in ("ST1161", "ST967", "ST29", "ST15_KL24") else 4
    axB.scatter(bg, tr, s=sz, color=col, marker=mk, edgecolors="white", linewidths=0.7, zorder=zo)

axB.annotate("ST15-KL24 ref.\n(12.88 vs 0.18/kb)", xy=(0.18, 12.88), xytext=(1.1, 11.7),
             fontsize=9.8, fontweight="bold", color=KL_COLORS["KL24"],
             arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL24"], lw=1.0))
axB.annotate("ST15-KL19 ctrl +\nST2237 (CG15-SLV)", xy=(0.14, 0.08), xytext=(0.45, 3.1),
             fontsize=9.8, fontweight="bold", color="#7F1D1D",
             arrowprops=dict(arrowstyle="->", color="#7F1D1D", lw=1.0))
axB.annotate("Partial downstream\n(ST16, ST859, ST340)",
             xy=(6.40, 3.10), xytext=(1.85, 5.2),
             fontsize=9.8, color="#92400E",
             arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.0))
axB.annotate("Divergent STs\n(ST1, ST1440, ST17, ST13)",
             xy=(6.45, 8.35), xytext=(1.85, 9.1),
             fontsize=9.8, color=CHARCOAL,
             arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.9))

axB.set_xlim(-0.35, 7.65)
axB.set_ylim(-0.6, 14.0)
axB.set_xlabel("Background divergence outside 207 kb tract (SNPs / kb)")
axB.set_ylabel("Aligned tract divergence (SNPs / kb)")
axB.set_title("Tract vs background divergence across 95 compared genomes", loc="left", pad=8)
axB.grid(True)
axB.set_axisbelow(True)

# Panel c: 1 kb Sliding-Window SNP Profiles with explicit quantified-window & coverage-gap bands
gs_c = gridspec.GridSpecFromSubplotSpec(6, 1, subplot_spec=gs_bot[0, 0], hspace=0.22)
tracks = [
    ("ST15_KL24_REF__SAMN22024781", "ST15-KL24 ref.\n83% cov (83/82%)", KL_COLORS["KL24"]),
    ("ST1161__SAMN29188336",        "ST1161 (BD 2005)\n12 SNPs | 76% cov", KL_COLORS["KL112"]),
    ("ST967__SAMEA7077359",         "ST967 (TH 2018)\n13 SNPs | 76% cov", KL_COLORS["KL10"]),
    ("ST29__SAMN42353899",          "ST29 (BG 2009)\n30 SNPs | 76% cov", KL_COLORS["KL48"]),
    ("ST16__SAMEA4532093",          "ST16 (partial)\n302 SNPs | 76% cov", "#D97706"),
    ("ST859__SAMN25166420",         "ST859 (partial)\n637 SNPs | 99% cov", KL_COLORS["KL28"]),
]

prof_by_lbl = defaultdict(list)
for r in prof_rows:
    prof_by_lbl[r["label"]].append((int(r["win_kb"]), int(r["snps"])))

axes_c = []
for idx, (lbl, tname, col) in enumerate(tracks):
    ax = fig.add_subplot(gs_c[idx, 0])
    axes_c.append(ax)
    pts = sorted(prof_by_lbl[lbl])
    xs = np.array([p[0] for p in pts])
    ys = np.array([min(p[1], 30) for p in pts])
    mask = (xs >= 1580) & (xs <= 1960)
    xs, ys = xs[mask], ys[mask]

    # Upstream half (1,659-1,762.5 kb): 100% aligned coverage in matched STs
    ax.axvspan(1659, 1762.5, facecolor="#EFF6FF", alpha=0.95, zorder=0)
    # Downstream half (1,762.5-1,866 kb): ~52% aligned coverage (ref-specific ~50 kb gap)
    ax.axvspan(1762.5, 1866, facecolor="#FEF3C7", edgecolor="#F59E0B", hatch="///", alpha=0.35, lw=0.0, zorder=0)
    # Boundaries: quantified tract 1,659-1,866 kb (dashed crimson) + visual tail 1,920 kb (dotted slate)
    ax.axvline(1659, color=KL_COLORS["KL19"], lw=1.0, ls="--", zorder=4)
    ax.axvline(1866, color=KL_COLORS["KL19"], lw=0.95, ls="--", zorder=4)
    ax.axvline(1920, color=MUTED, lw=0.85, ls=":", zorder=4)
    ax.bar(xs, ys, width=1.0, color=col, edgecolor="none", alpha=0.92, zorder=2)

    ax.set_xlim(1580, 1960)
    ax.set_ylim(0, 32)
    ax.set_yticks([0, 20])
    ax.set_ylabel(tname, rotation=0, ha="right", va="center", fontsize=9.8, fontweight="bold", color=col, labelpad=6)
    ax.tick_params(axis="y", labelsize=9.8)
    if idx == 0:
        ax.set_title("1 kb SNP profiles & coverage zones (SAMN16770105)", loc="left", pad=36)
        ax.text(1710, 33.5, "1,659–1,763\n(100% cov)", ha="center", va="bottom", fontsize=9.8, fontweight="bold", color="#1E40AF")
        ax.text(1816, 33.5, "1,763–1,866\n(52% cov gap)", ha="center", va="bottom", fontsize=9.8, fontweight="bold", color="#92400E")
        ax.text(1920, 33.5, "1,920", ha="center", va="bottom", fontsize=9.8, fontweight="bold", color=MUTED)
    if idx < len(tracks) - 1:
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
    else:
        ax.set_xlabel("SAMN16770105 kb (capped 30/kb; per-kb gaps not separated)")

# Panel d: Neutral ranked bar chart of best-isolate tract SNP density + ML super-clade status
axD = fig.add_subplot(gs_bot[0, 1])
clade_bars = [
    ("ST15-KL19 C1 (n=4)",         0.035, "Focal ST15-KL19",   KL_COLORS["KL19"]),
    ("ST15-KL19 C2 (n=4)",         0.045, "Focal ST15-KL19",   "#7F1D1D"),
    ("ST2237 (n=8, CG15-SLV)",     0.044, "In C1 (96%)",       "#F87171"),
    ("ST1161 (n=8, BD/SG/CL)*",    0.076, "Super-clade (85%)", KL_COLORS["KL112"]),
    ("ST967 (n=8, Asia/Global)*",  0.083, "Super-clade (100%)", KL_COLORS["KL10"]),
    ("ST29 (n=8, Global n=234)*",  0.191, "Super-clade (100%)", KL_COLORS["KL48"]),
    ("ST11-Chile (n=2)",           1.588, "In ST1161 (84%)",   "#B45309"),
    ("ST16 (n=5, partial)",        1.908, "Outgroup (100%)",   "#D97706"),
    ("ST859 (n=5, partial)",       3.097, "Outgroup (100%)",   KL_COLORS["KL28"]),
    ("ST340 (n=8, partial)",       3.653, "Outgroup (100%)",   "#3B82F6"),
    ("ST1 (n=8)",                  5.987, "Outgroup (100%)",   "#94A3B8"),
    ("ST1440/17/13/659",           8.500, "Outgroup (100%)",   "#CBD5E1"),
    ("ST15-KL24 ref. (n=1)",      12.882, "KL24 ref.",         KL_COLORS["KL24"]),
]

y_d = np.arange(len(clade_bars))
vals_d = [x[1] for x in clade_bars]
cols_d = [x[3] for x in clade_bars]

axD.barh(y_d, vals_d, height=0.64, color=cols_d, edgecolor="white", linewidth=0.5)
axD.axhline(5.5, color=KL_COLORS["KL112"], lw=1.0, ls="--")
axD.text(25.0, 4.95, "↑ ML UFBoot = 100%\nShared-haplotype\nsuper-clade (n = 43)",
         ha="right", va="bottom", fontsize=9.8, fontweight="bold", color="#1E3A5F",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="#EFF6FF", edgecolor="#93C5FD", lw=0.8))

for i, (nm, snpkb, note, col) in enumerate(clade_bars):
    axD.text(snpkb + 0.30, i, f"{snpkb:.2f}/kb | {note}", va="center", ha="left",
             fontsize=9.8, fontweight="bold" if "*" in nm else "normal", color=CHARCOAL)

axD.set_yticks(y_d)
axD.set_yticklabels([x[0] for x in clade_bars], fontsize=9.8, fontweight="bold")
axD.invert_yaxis()
axD.set_xlim(0, 26.2)
axD.set_xlabel("Best-isolate aligned SNP density (SNPs/kb; * = non-CG15)")
axD.set_title("Best-isolate tract SNP density & ML super-clade status", loc="left", pad=36)
axD.grid(axis="x")
axD.set_axisbelow(True)

align_2x2_panel_labels(fig, axA, axB, axes_c[0], axD, extra_c=axes_c[1:])
save_figure(fig, "results/figures/Fig3_ST15_KL19_recomb_haplotype_comparison")
