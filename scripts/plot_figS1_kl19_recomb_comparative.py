import csv
import json
import os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

census = list(csv.DictReader(open("results/summary/step5_pw_kl19_ol2a2_st_census.tsv", encoding="utf-8"), delimiter="\t"))
metrics = list(csv.DictReader(open("results/summary/step5_candidate_metrics.tsv", encoding="utf-8"), delimiter="\t"))
prof_rows = list(csv.DictReader(open("results/summary/step5_1kb_snp_profiles.tsv", encoding="utf-8"), delimiter="\t"))
s5 = json.load(open("results/summary/step5_summary.json", encoding="utf-8"))

COLORS = {
    "ST15_KL19-Clade1": "#C53030",
    "ST15_KL19-Clade2": "#9B2C2C",
    "ST15_KL24": "#DD6B20",
    "ST2237": "#E53E3E",
    "ST1161": "#2B6CB0",
    "ST967": "#2F855A",
    "ST29": "#805AD5",
    "ST16": "#D69E2E",
    "ST859": "#319795",
    "ST340": "#3182CE",
    "ST11": "#B7791F",
    "OTHER": "#A0AEC0",
}

fig = plt.figure(figsize=(17.6, 13.6))
gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[0.95, 1.15], hspace=0.34)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[0.95, 1.10], wspace=0.28)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.08, 0.98], wspace=0.46)

# ==============================================================================
# Panel A: Pathogenwatch Global Census of KL19 + OL2a.2 (n = 865 unique BioSamples)
# ==============================================================================
axA = fig.add_subplot(gs_top[0, 0])
top_c = [r for r in census if r["st"] != "UNASSIGNED" and len(r["st"]) <= 6][:13]
y_a = np.arange(len(top_c))
vals_a = [int(r["n_unique"]) for r in top_c]
bar_cols_a = []
for r in top_c:
    st = r["st"]
    if st == "15":
        bar_cols_a.append("#C53030")
    elif st == "29":
        bar_cols_a.append(COLORS["ST29"])
    elif st == "967":
        bar_cols_a.append(COLORS["ST967"])
    elif st == "1161":
        bar_cols_a.append(COLORS["ST1161"])
    elif st == "2237":
        bar_cols_a.append("#FC8181")
    elif st in ("16", "859", "340"):
        bar_cols_a.append("#D69E2E")
    else:
        bar_cols_a.append("#CBD5E0")

axA.barh(y_a, vals_a, height=0.66, color=bar_cols_a, edgecolor="white")
for i, r in enumerate(top_c):
    st = r["st"]
    n = int(r["n_unique"])
    tag = ""
    if st == "15":
        tag = " (Focal clone)"
    elif st in ("29", "967", "1161"):
        tag = " (Shared ~261 kb haplotype)"
    elif st == "2237":
        tag = " (CG15-SLV)"
    elif st in ("16", "859", "340"):
        tag = " (Partial downstream match)"
    axA.text(n + 5, i, f"{n}{tag}", va="center", ha="left", fontsize=7.5,
             fontweight="bold" if st in ("15", "29", "967", "1161") else "normal", color="#2D3748")

axA.set_yticks(y_a)
axA.set_yticklabels([f"ST{r['st']}" for r in top_c], fontweight="bold", fontsize=8.0)
axA.invert_yaxis()
axA.set_xlim(0, 620)
axA.set_xlabel("Unique BioSamples in Pathogenwatch (total n = 865 across ST15 + 33 non-ST15 STs)")
axA.set_title("A   Global Pathogenwatch Census of K. pneumoniae KL19 + OL2α.2", loc="left", pad=10)
axA.grid(axis="x", linestyle="--", alpha=0.28)
axA.set_axisbelow(True)

# ==============================================================================
# Panel B: Recombinant-Tract vs Background Chromosome SNP Density (n = 95)
# ==============================================================================
axB = fig.add_subplot(gs_top[0, 1])

# Highlight the "External Shared Haplotype Zone" (high bg SNP/kb, near-zero tract SNP/kb)
axB.add_patch(plt.Rectangle((5.7, -0.4), 1.75, 1.25, facecolor="#EBF8FF", edgecolor="#2B6CB0",
                            lw=1.1, ls="--", alpha=0.75, zorder=1))
axB.annotate("External Shared Haplotype\n(ST1161 12 SNPs; ST967 12–16 SNPs;\nST29 30 SNPs; 34×–84× contrast)",
             xy=(6.45, 0.10), xytext=(2.05, 0.45),
             fontsize=7.3, fontweight="bold", color="#1A365D",
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#EBF8FF", edgecolor="#63B3ED", alpha=0.95),
             arrowprops=dict(arrowstyle="->", color="#2B6CB0", lw=1.1))

# Plot points by category
for r in metrics:
    g = r["group"]
    x = float(r["bg_snps_per_kb"])
    y = float(r["tract_snps_per_kb"])
    col = COLORS.get(g, COLORS["OTHER"])
    mk = "o"
    sz = 38
    z = 3
    if g in ("ST15_KL19-Clade1", "ST15_KL19-Clade2"):
        mk, sz, z = "D", 44, 5
    elif g == "ST15_KL24":
        mk, sz, z = "s", 65, 5
    elif g == "ST2237":
        mk, sz, z = "^", 44, 4
    elif g in ("ST1161", "ST967", "ST29"):
        mk, sz, z = "o", 52, 5
    axB.scatter([x], [y], color=col, marker=mk, s=sz, edgecolors="white", linewidths=0.5, alpha=0.92, zorder=z)

# Direct clean annotations (zero overlap)
axB.annotate("ST15-KL24 ancestral\n(12.88 vs 0.18/kb)", xy=(0.18, 12.88), xytext=(1.05, 12.3),
             fontsize=7.6, fontweight="bold", color="#C05621",
             arrowprops=dict(arrowstyle="->", color="#C05621", lw=0.9))
axB.annotate("ST15-KL19 controls\n+ ST2237 (CG15-SLV)", xy=(0.08, 0.04), xytext=(0.45, 2.35),
             fontsize=7.4, fontweight="bold", color="#9B2C2C",
             arrowprops=dict(arrowstyle="->", color="#9B2C2C", lw=0.9))
axB.annotate("Partial downstream match\n(ST16, ST859, ST340, ST11-CL)",
             xy=(6.40, 3.05), xytext=(2.20, 4.45),
             fontsize=7.4, color="#744210",
             arrowprops=dict(arrowstyle="->", color="#B7791F", lw=0.9))
axB.annotate("Divergent KL19-OL2α.2 STs\n(ST1, ST1440, ST17, ST13, ST659)",
             xy=(6.45, 8.30), xytext=(2.20, 9.60),
             fontsize=7.4, color="#4A5568",
             arrowprops=dict(arrowstyle="->", color="#718096", lw=0.9))

axB.set_xlim(-0.35, 7.65)
axB.set_ylim(-0.7, 14.0)
axB.set_xlabel("Background chromosome divergence outside tract (SNPs / kb vs ST15-KL19)")
axB.set_ylabel("Recombinant tract divergence (SNPs / kb)")
axB.set_title("B   Tract vs Background Chromosome Divergence Across 95 Genomes", loc="left", pad=10)
axB.grid(True, linestyle="--", alpha=0.28)
axB.set_axisbelow(True)

# ==============================================================================
# Panel C: Exact 1 kb Sliding-Window Breakpoint Cliff Profiles (1,580–1,960 kb)
# ==============================================================================
gs_c = gridspec.GridSpecFromSubplotSpec(6, 1, subplot_spec=gs_bot[0, 0], hspace=0.18)
tracks = [
    ("ST15_KL24_REF__SAMN22024781", "Ancestral ST15-KL24\n(France 1997)", "#DD6B20"),
    ("ST1161__SAMN29188336",        "ST1161 (BD 2005)\n12 SNPs (0.08/kb)", "#2B6CB0"),
    ("ST967__SAMEA7077359",         "ST967 (TH 2018)\n13 SNPs (0.08/kb)", "#2F855A"),
    ("ST29__SAMN42353899",          "ST29 (BG 2009)\n30 SNPs (0.19/kb)", "#805AD5"),
    ("ST16__SAMEA4532093",          "ST16 (partial)\n302 SNPs (1.91/kb)", "#D69E2E"),
    ("ST859__SAMN25166420",         "ST859 (partial)\n637 SNPs (3.10/kb)", "#319795"),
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

    # Shade exact 1,659 - 1,920 kb recombinant block
    ax.axvspan(1659, 1920, facecolor="#EDF2F7", alpha=0.85, zorder=0)
    ax.axvline(1659, color="#C53030", lw=1.0, ls="--", zorder=4)
    ax.axvline(1920, color="#C53030", lw=1.0, ls="--", zorder=4)
    ax.bar(xs, ys, width=1.0, color=col, edgecolor="none", alpha=0.90, zorder=2)

    ax.set_xlim(1580, 1960)
    ax.set_ylim(0, 32)
    ax.set_yticks([0, 20])
    ax.set_ylabel(tname, rotation=0, ha="right", va="center", fontsize=7.2, fontweight="bold", color=col, labelpad=8)
    ax.tick_params(axis="y", labelsize=6.8)
    if idx == 0:
        ax.set_title("C   1 kb Sliding-Window SNP Profiles Across Exact Breakpoints (1,659–1,920 kb)", loc="left", pad=22)
        ax.text(1659, 33.5, "Left cliff: 1,659 kb", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#C53030")
        ax.text(1920, 33.5, "Right cliff: 1,920 kb", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#C53030")
    if idx < len(tracks) - 1:
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
    else:
        ax.set_xlabel("SAMN16770105 (ST15-KL19) chromosome coordinate (kb; capped at 30 SNPs/kb)")

# ==============================================================================
# Panel D: Outgroup-Rooted Recombinant-Tract Haplotype Divergence & Clade Nesting
# ==============================================================================
axD = fig.add_subplot(gs_bot[0, 1])

# Show ranked clade-level summary from the 96-taxon x 156,931 bp IQ-TREE2 ML phylogeny
# (comparing patristic distance to REF_ST15_KL19 & clade UFBoot status)
clade_bars = [
    ("ST15-KL19 Clade 1 (n=4)",      0.035, 99.99, "Focal ST15-KL19",   "#C53030"),
    ("ST15-KL19 Clade 2 (n=4)",      0.045, 99.98, "Focal ST15-KL19",   "#9B2C2C"),
    ("ST2237 (n=8, CG15-SLV)",       0.044, 99.99, "Nested in C1 (96%)", "#FC8181"),
    ("ST1161 (n=8, BD/SG/CL)*",      0.076, 99.32, "Super-clade (85%)", "#2B6CB0"),
    ("ST967 (n=8, Asia/Global)*",    0.083, 99.28, "Super-clade (100%)", "#2F855A"),
    ("ST29 (n=8, Global n=234)*",    0.191, 99.31, "Super-clade (100%)", "#805AD5"),
    ("ST11-Chile (n=2, nested)",     1.588, 99.28, "In ST1161 (84%)",   "#B7791F"),
    ("ST16 (n=5, partial)",          1.908, 99.30, "Outgroup (100%)",   "#D69E2E"),
    ("ST859 (n=5, partial)",         3.097, 99.41, "Outgroup (100%)",   "#319795"),
    ("ST340 (n=8, partial)",         3.653, 99.26, "Outgroup (100%)",   "#3182CE"),
    ("ST1 (n=8)",                    5.987, 99.30, "Outgroup (100%)",   "#A0AEC0"),
    ("ST1440 / ST17 / ST13 / ST659", 8.500, 99.30, "Outgroup (100%)",   "#CBD5E0"),
    ("ST15-KL24 ancestral (n=1)",   12.882, 99.97, "Ancestral root",    "#DD6B20"),
]

y_d = np.arange(len(clade_bars))
vals_d = [x[1] for x in clade_bars]
cols_d = [x[4] for x in clade_bars]

axD.barh(y_d, vals_d, height=0.66, color=cols_d, edgecolor="white")
axD.axhline(5.5, color="#2B6CB0", lw=1.1, ls="--")
axD.text(20.6, 4.95, "↑ UFBoot = 100%\nShared KL19-OL2α.2\nSuper-Clade (n = 43)",
         ha="right", va="bottom", fontsize=7.1, fontweight="bold", color="#2A4365",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="#EBF8FF", edgecolor="#90CDF4", alpha=0.95))

for i, (nm, snpkb, bgid, note, col) in enumerate(clade_bars):
    axD.text(snpkb + 0.18, i, f"{snpkb:.2f}/kb | {note}", va="center", ha="left",
             fontsize=7.3, fontweight="bold" if "*" in nm else "normal", color="#2D3748")

axD.set_yticks(y_d)
axD.set_yticklabels([x[0] for x in clade_bars], fontsize=7.5, fontweight="bold")
axD.invert_yaxis()
axD.set_xlim(0, 21.0)
axD.set_xlabel("Best-isolate SNP density in recombinant tract (SNPs / kb; * = external non-CG15)")
axD.set_title("D   156.9 kb Recombinant-Tract ML Phylogeny & Super-Clade Membership", loc="left", pad=10)
axD.grid(axis="x", linestyle="--", alpha=0.28)
axD.set_axisbelow(True)

fig.suptitle("Comparative Genomic Dissection of the ~261 kb ST15-KL19-OL2α.2 Recombination Haplotype Across Global K. pneumoniae Lineages",
             fontsize=12.2, fontweight="bold", y=0.985)

fig.savefig("results/figures/FigS1_KL19_recomb_haplotype_comparison.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/FigS1_KL19_recomb_haplotype_comparison.pdf", bbox_inches="tight", facecolor="white")
print("Saved FigS1_KL19_recomb_haplotype_comparison.{png,pdf}")
