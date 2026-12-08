import csv
import json
import os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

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

GRP_ORDER = ["KL24", "KL112", "KL19_Clade1", "KL19_Clade2", "KL10", "KL28", "KL48"]
GRP_LABELS = {
    "KL24": "KL24",
    "KL112": "KL112",
    "KL19_Clade1": "KL19-C1",
    "KL19_Clade2": "KL19-C2",
    "KL10": "KL10",
    "KL28": "KL28",
    "KL48": "KL48",
}
GRP_COLORS = {
    "KL24": "#DD6B20",
    "KL112": "#2B6CB0",
    "KL19_Clade1": "#C53030",
    "KL19_Clade2": "#9B2C2C",
    "KL10": "#2F855A",
    "KL28": "#319795",
    "KL48": "#805AD5",
}

# ==============================================================================
# Load ChromoPainter 245x245 Co-Ancestry Matrix
# ==============================================================================
panel = {r["sampleAccession"]: r for r in csv.DictReader(open("results/summary/step4c_finestructure_panel.tsv", encoding="utf-8"), delimiter="\t")}
lines = [l.strip() for l in open("results/summary/step4c_finestructure_chunkcounts.tsv", encoding="utf-8") if l.strip() and not l.startswith("#")]
donors = lines[0].split()[1:]
recips = []
raw_mat = []
for l in lines[1:]:
    p = l.split()
    recips.append(p[0])
    raw_mat.append([float(x) for x in p[1:]])
M_raw = np.array(raw_mat, dtype=float)
assert M_raw.shape == (len(recips), len(donors))

# Order individuals by sublineage group (and hierarchically within each group by row similarity!)
from scipy.cluster.hierarchy import linkage, leaves_list
idx_by_grp = defaultdict(list)
for i, s in enumerate(recips):
    idx_by_grp[panel[s]["sublineage_group"]].append(i)

ordered_idx = []
grp_spans = []
cur = 0
for g in GRP_ORDER:
    idxs = idx_by_grp[g]
    if len(idxs) >= 3:
        sub = M_raw[np.ix_(idxs, idxs)]
        Z = linkage(np.log1p(sub * 100), method="average")
        idxs = [idxs[k] for k in leaves_list(Z)]
    ordered_idx.extend(idxs)
    grp_spans.append((g, cur, cur + len(idxs)))
    cur += len(idxs)

# Map donor column order identically
donor_pos = {s: i for i, s in enumerate(donors)}
col_order = [donor_pos[recips[i]] for i in ordered_idx]
M_ord = M_raw[np.ix_(ordered_idx, col_order)]
# Log-transform for crisp ChromoPainter visualization (standard log10(x + eps) scaling!)
# Row-normalize to relative co-ancestry proportion so every strain's donor profile is directly comparable
row_sums = M_ord.sum(axis=1, keepdims=True)
M_rel = M_ord / np.maximum(row_sums, 1e-12)
M_vis = np.log10(M_rel + 1e-4)

# Compute mean within-group vs between-group relative co-ancestry!
within_vals, between_vals = [], []
grp_arr = [panel[recips[i]]["sublineage_group"] for i in ordered_idx]
for i in range(len(grp_arr)):
    for j in range(len(grp_arr)):
        if i == j: continue
        if grp_arr[i] == grp_arr[j]:
            within_vals.append(M_rel[i, j])
        else:
            between_vals.append(M_rel[i, j])
fold_enrich = float(np.mean(within_vals) / max(1e-12, np.mean(between_vals)))
print(f"ChromoPainter co-ancestry enrichment (within vs between sublineage): {fold_enrich:.1f}x")

fig = plt.figure(figsize=(17.6, 13.2))
gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.15, 1.0], hspace=0.38)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.08, 1.0], wspace=0.42)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.02, 1.06], wspace=0.36)

# ==============================================================================
# Panel A: ChromoPainter 245x245 Co-Ancestry Matrix (Stage 1 unlinked chunkcounts)
# ==============================================================================
axA = fig.add_subplot(gs_top[0, 0])
cmap_cp = LinearSegmentedColormap.from_list("cp_heat", ["#F7FAFC", "#FEEBC8", "#F6AD55", "#DD6B20", "#C53030", "#742A2A", "#1A202C"])
N = M_vis.shape[0]
imA = axA.imshow(M_vis, cmap=cmap_cp, vmin=-3.8, vmax=-1.1, aspect="equal", interpolation="nearest")

# Draw crisp sublineage boundary lines and colored margin bars
bar_thick = 7.5
for g, s, e in grp_spans:
    if s > 0:
        axA.axhline(s - 0.5, color="white", lw=0.75, alpha=0.9)
        axA.axvline(s - 0.5, color="white", lw=0.75, alpha=0.9)
    # Left color strip
    axA.add_patch(plt.Rectangle((-bar_thick - 2, s - 0.5), bar_thick, e - s, facecolor=GRP_COLORS[g], edgecolor="none", clip_on=False))
    # Top color strip
    axA.add_patch(plt.Rectangle((s - 0.5, -bar_thick - 2), e - s, bar_thick, facecolor=GRP_COLORS[g], edgecolor="none", clip_on=False))
    mid = 0.5 * (s + e)
    axA.text(-bar_thick - 5, mid, GRP_LABELS[g], ha="right", va="center", fontsize=7.6, fontweight="bold", color=GRP_COLORS[g])
    top_x = mid - 2 if g == "KL28" else (mid + 3 if g == "KL48" else mid)
    axA.text(top_x, -bar_thick - 4, GRP_LABELS[g], ha="left", va="bottom", fontsize=7.3, fontweight="bold", color=GRP_COLORS[g], rotation=42)

axA.set_xlim(-0.5, N - 0.5)
axA.set_ylim(N - 0.5, -0.5)
axA.set_xticks([])
axA.set_yticks([])
for sp in axA.spines.values():
    sp.set_visible(False)
cbA = fig.colorbar(imA, ax=axA, fraction=0.042, pad=0.03)
cbA.set_label("log10(relative co-ancestry)", fontsize=8.0)
axA.set_title(f"A   ChromoPainter Co-Ancestry (Stage 1 unlinked; n = 245, {fold_enrich:.1f}× within-clade)", loc="left", pad=48)

# ==============================================================================
# Panel B: TreeTime Dated Sublineage Radiation Timeline (1985–2023)
# ==============================================================================
axB = fig.add_subplot(gs_top[0, 1])
timeline = [
    ("ST15-KL112\n(n=281, Europe)",        1988.9, 2004, 2023, "#2B6CB0"),
    ("ST15-KL19 (all)\n(n=124, Asia)",     1990.1, 2007, 2023, "#E53E3E"),
    ("  ↳ KL19-Clade 1\n  (n=103, East Asia)", 1991.4, 2012, 2023, "#C53030"),
    ("  ↳ KL19-Clade 2\n  (n=21, Asia)",   1991.6, 2007, 2020, "#9B2C2C"),
    ("ST15-KL48\n(n=21, Asia)",            1990.2, 2012, 2022, "#805AD5"),
    ("ST15-KL10\n(n=67, Vietnam/Asia)",    1993.3, 2012, 2020, "#2F855A"),
    ("ST15-KL28\n(n=24, Thailand/Asia)",   2001.7, 2013, 2020, "#319795"),
]

y_t = np.arange(len(timeline))
for i, (lbl, tmrca, first_yr, last_yr, col) in enumerate(timeline):
    # Unsampled evolutionary lag (tMRCA -> first sampled year) as dashed line
    axB.plot([tmrca, first_yr], [i, i], linestyle="--", color=col, lw=1.6, alpha=0.8)
    # Observed global sampling span (first_yr -> last_yr) as thick solid bar
    axB.plot([first_yr, last_yr], [i, i], linestyle="-", color=col, lw=6.5, solid_capstyle="round", alpha=0.85)
    # tMRCA diamond marker
    axB.scatter([tmrca], [i], marker="D", s=48, color=col, edgecolors="white", linewidths=0.7, zorder=4)
    axB.text(tmrca - 0.6, i, f"{tmrca:.1f}", ha="right", va="center", fontsize=7.8, fontweight="bold", color=col)
    axB.text(last_yr + 0.6, i, f"{first_yr}–{last_yr}", ha="left", va="center", fontsize=7.6, color="#4A5568")

axB.axvspan(1988, 1994, facecolor="#EDF2F7", alpha=0.7, zorder=0)
axB.text(1991.0, -0.58, "1988–1993\nrapid radiation", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#2D3748")

axB.set_yticks(y_t)
axB.set_yticklabels([x[0] for x in timeline], fontsize=8.0, fontweight="bold")
axB.invert_yaxis()
axB.set_xlim(1983, 2031)
axB.set_ylim(len(timeline) - 0.15, -1.05)
axB.set_xlabel("Calendar year (TreeTime molecular clock: 4.80×10⁻⁷ subs/site/yr ≈ 2.57 SNPs/genome/yr)")
axB.set_title("B   Dated Clonal Radiation of Major ST15 Sublineages (TreeTime)", loc="left", pad=12)
axB.grid(axis="x", linestyle="--", alpha=0.3)
axB.set_axisbelow(True)
leg_b = [
    plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#4A5568", markersize=6.5, label="Inferred tMRCA"),
    plt.Line2D([0], [0], color="#4A5568", lw=1.6, ls="--", label="Pre-sampling lag"),
    plt.Line2D([0], [0], color="#4A5568", lw=5.5, label="Observed sampling span"),
]
axB.legend(handles=leg_b, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.48, -0.14), fontsize=7.6, columnspacing=1.2)

# ==============================================================================
# Panel C: Global Intercontinental Transmission Matrix (TreeTime Mugration, n=166)
# ==============================================================================
axC = fig.add_subplot(gs_bot[0, 0])
regs = ["Asia", "Europe", "Americas", "Oceania", "Africa"]
tmat = np.zeros((5, 5), dtype=int)
for r in csv.DictReader(open("results/summary/step4a_mugration_region_transitions.tsv", encoding="utf-8"), delimiter="\t"):
    if r["scope"] == "ALL_ST15" and r["source"] in regs and r["destination"] in regs:
        tmat[regs.index(r["source"]), regs.index(r["destination"])] = int(r["transitions"])

cmap_m = LinearSegmentedColormap.from_list("mug_blue", ["#F7FAFC", "#BEE3F8", "#4299E1", "#2B6CB0", "#1A365D"])
imC = axC.imshow(tmat, cmap=cmap_m, aspect="auto", vmin=0, vmax=48)
for i in range(5):
    for j in range(5):
        if i == j:
            axC.text(j, i, "—", ha="center", va="center", color="#CBD5E0", fontsize=10)
        else:
            v = tmat[i, j]
            tc = "white" if v >= 22 else ("#A0AEC0" if v == 0 else "#1A202C")
            axC.text(j, i, str(v), ha="center", va="center", fontsize=9.2, fontweight="bold" if v >= 10 else "normal", color=tc)

row_tot = tmat.sum(axis=1)
col_tot = tmat.sum(axis=0)
axC.set_yticks(np.arange(5))
axC.set_yticklabels([f"{r}\n(out={row_tot[i]})" for i, r in enumerate(regs)], fontweight="bold")
axC.set_xticks(np.arange(5))
axC.set_xticklabels([f"{r}\n(in={col_tot[i]})" for i, r in enumerate(regs)], fontweight="bold")
axC.set_xlabel("Destination continent (TreeTime mugration across 859 genomes; total = 166 events)")
axC.set_ylabel("Source continent")
axC.set_title("C   Global Intercontinental Dissemination Matrix (Asia = 60.2% of Exports)", loc="left", pad=10)
cbC = fig.colorbar(imC, ax=axC, fraction=0.042, pad=0.03)
cbC.set_label("Inferred transitions", fontsize=8.0)

# ==============================================================================
# Panel D: Virulence Plasmid Structural Alignment vs pSGH10 (231.6 kb, Nat Commun 2026 Fig. 4)
# ==============================================================================
axD = fig.add_subplot(gs_bot[0, 1])
coords = list(csv.DictReader(open("results/summary/step4b_plasmid_vs_pSGH10_coords.tsv", encoding="utf-8"), delimiter="\t"))
s4b = json.load(open("results/summary/step4b_summary.json", encoding="utf-8"))
pl_meta = s4b["virulence_plasmid_vs_pSGH10"]

# Order samples by KL10 (12), KL19 (7), KL112 (6), KL24 (5)
kl_rank = {"KL10": 0, "KL19": 1, "KL112": 2, "KL24": 3}
pl_meta_ord = sorted(pl_meta, key=lambda x: (kl_rank.get(x["K_locus"], 9), -x["pSGH10_cov_pct"]))
sample_y = {x["sample"]: i for i, x in enumerate(pl_meta_ord)}
n_pl = len(pl_meta_ord)

# Shade key pSGH10 functional zones behind alignment bars!
# 25-50 kb: sil/czc/pco heavy-metal island (deleted in KL10)
axD.axvspan(23, 48, facecolor="#FEFCBF", alpha=0.55, zorder=0)
# 105-125 kb: fecAR + iroBCDN + peg-344 + rmpA/rmpADC (CONVERGENTLY DELETED across ST15!)
axD.axvspan(105, 125, facecolor="#FED7D7", alpha=0.70, zorder=0)
# 141-150 kb: iucABCD-iutA (CONSERVED across all ST15 iuc+!)
axD.axvspan(141, 150, facecolor="#C6F6D5", alpha=0.75, zorder=0)
# 177-189 kb: terABCDEW (CONSERVED!)
axD.axvspan(177, 189, facecolor="#BEE3F8", alpha=0.55, zorder=0)

# Draw each sample's nucmer aligned blocks (in kb)
kl_bar_col = {"KL10": "#2F855A", "KL19": "#C53030", "KL112": "#2B6CB0", "KL24": "#DD6B20"}
for r in coords:
    s = r["sample"]
    if s not in sample_y: continue
    y = sample_y[s]
    x1, x2 = int(r["ref_start"]) / 1000.0, int(r["ref_end"]) / 1000.0
    axD.barh(y, x2 - x1, left=x1, height=0.68, color=kl_bar_col[r["K_locus"]], edgecolor="none", alpha=0.88, zorder=3)

# Draw KL group divider lines & left labels
cur_y = 0
for kl in ["KL10", "KL19", "KL112", "KL24"]:
    cnt = sum(1 for x in pl_meta_ord if x["K_locus"] == kl)
    if cur_y > 0:
        axD.axhline(cur_y - 0.5, color="#4A5568", lw=0.8, ls="--")
    med_cov = np.median([x["pSGH10_cov_pct"] for x in pl_meta_ord if x["K_locus"] == kl])
    axD.text(-3, cur_y + cnt/2 - 0.5, f"ST15-{kl}\n(n={cnt}, {med_cov:.0f}%)", ha="right", va="center",
             fontsize=7.8, fontweight="bold", color=kl_bar_col[kl])
    cur_y += cnt

# Top landmark labels on pSGH10 (aligned cleanly over exact shaded bands, staggered to avoid crowding!)
axD.text(35.5, -1.2, "sil/pco\n(KL10 del.)", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#975A16")
axD.text(115.0, -3.1, "iroBCDN / peg-344 / rmpA\n(CONVERGENT DELETION)", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#9B2C2C")
axD.plot([115.0, 115.0], [-2.9, -0.7], color="#9B2C2C", lw=0.8, alpha=0.8)
axD.text(145.5, -1.2, "iucABCD\n(kept)", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#22543D")
axD.text(183.0, -1.2, "ter\n(kept)", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#2A4365")

axD.set_xlim(0, 232)
axD.set_ylim(n_pl - 0.3, -5.8)
axD.set_yticks([])
axD.spines["left"].set_visible(False)
axD.set_xlabel("Reference virulence plasmid pSGH10 (CP025081.1, 231.6 kb) coordinate (kb)")
axD.set_title("D   Convergent ~50% Virulence Plasmid Deletion Across ST15 vs pSGH10", loc="left", pad=10)

fig.suptitle("Co-Ancestry Structure, Dated Global Dissemination, and Convergent Virulence Plasmid Decay in K. pneumoniae ST15",
             fontsize=12.4, fontweight="bold", y=0.985)

fig.savefig("results/figures/Fig6_ST15_coancestry_dating_dissemination_plasmid.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/Fig6_ST15_coancestry_dating_dissemination_plasmid.pdf", bbox_inches="tight", facecolor="white")
print("Saved Fig6_ST15_coancestry_dating_dissemination_plasmid.{png,pdf}")
