import csv
import json
import os
import sys
from collections import defaultdict
import numpy as np
from scipy.cluster.hierarchy import linkage, leaves_list
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
os.makedirs("results/figures", exist_ok=True)

from plot_style_ncomms import (
    apply_ncomms_style, add_panel_label, style_heatmap_cells, style_colorbar, save_figure,
    INK, CHARCOAL, MUTED, CARD_BG, CARD_EC,
    KL_COLORS, CMAP_BLUE, CMAP_WARM,
)

apply_ncomms_style()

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
    "KL24": KL_COLORS["KL24"],
    "KL112": KL_COLORS["KL112"],
    "KL19_Clade1": KL_COLORS["KL19"],
    "KL19_Clade2": "#7F1D1D",
    "KL10": KL_COLORS["KL10"],
    "KL28": KL_COLORS["KL28"],
    "KL48": KL_COLORS["KL48"],
}

# ==============================================================================
# Load Completed 4-Stage fineSTRUCTURE v4.1.1 Linked Haploid Chunkcounts (c = 0.0284)
# ==============================================================================
panel = {r["sampleAccession"]: r for r in csv.DictReader(open("results/summary/step4c_finestructure_panel.tsv", encoding="utf-8"), delimiter="\t")}
lines = [l.strip() for l in open("results/summary/step5c_fs_linked_k10_chunkcounts.tsv", encoding="utf-8") if l.strip()]
cfactor_val = float(lines[0].split()[1])
donors = lines[1].split()[1:]
recips, raw_mat = [], []
for l in lines[2:]:
    p = l.split()
    recips.append(p[0])
    raw_mat.append([float(x) for x in p[1:]])
M_raw = np.array(raw_mat, dtype=float)
assert M_raw.shape == (len(recips), len(donors))

idx_by_grp = defaultdict(list)
for i, s in enumerate(recips):
    idx_by_grp[panel[s]["sublineage_group"]].append(i)

ordered_idx, grp_spans = [], []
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

donor_pos = {s: i for i, s in enumerate(donors)}
col_order = [donor_pos[recips[i]] for i in ordered_idx]
M_ord = M_raw[np.ix_(ordered_idx, col_order)]
row_sums = M_ord.sum(axis=1, keepdims=True)
M_rel = M_ord / np.maximum(row_sums, 1e-12)
M_vis = np.log10(M_rel + 1e-4)

within_vals, between_vals = [], []
grp_arr = [panel[recips[i]]["sublineage_group"] for i in ordered_idx]
for i in range(len(grp_arr)):
    for j in range(len(grp_arr)):
        if i == j:
            continue
        if grp_arr[i] == grp_arr[j]:
            within_vals.append(M_rel[i, j])
        else:
            between_vals.append(M_rel[i, j])
fold_enrich = float(np.mean(within_vals) / max(1e-12, np.mean(between_vals)))
print(f"fineSTRUCTURE linked-haploid co-ancestry (c={cfactor_val:.4f}) enrichment: {fold_enrich:.1f}x")

# Load verified Step 5c paired no---aln TreeTime (n = 859 vs n = 857)
tt5c = json.load(open("results/summary/step5c_treetime_paired_noaln.json", encoding="utf-8"))
armA = tt5c["arm_A_full_n859_noaln"]
clA = armA["clades"]

fig = plt.figure(figsize=(13.6, 11.3))
gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.12, 1.0], hspace=0.46)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.0, 1.08], wspace=0.58)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[0.96, 1.08], wspace=0.50)

# ==============================================================================
# Panel a: Completed fineSTRUCTURE v4.1.1 Linked-Haploid Co-Ancestry Matrix (245 x 245)
# ==============================================================================
axA = fig.add_subplot(gs_top[0, 0])
N = M_vis.shape[0]
imA = axA.imshow(M_vis, cmap=CMAP_WARM, vmin=-3.8, vmax=-1.1, aspect="equal", interpolation="nearest")

bar_thick = 7.5
for g, s, e in grp_spans:
    if s > 0:
        axA.axhline(s - 0.5, color="white", lw=0.75, alpha=0.92)
        axA.axvline(s - 0.5, color="white", lw=0.75, alpha=0.92)
    axA.add_patch(plt.Rectangle((-bar_thick - 2, s - 0.5), bar_thick, e - s,
                                facecolor=GRP_COLORS[g], edgecolor="none", clip_on=False))
    axA.add_patch(plt.Rectangle((s - 0.5, -bar_thick - 2), e - s, bar_thick,
                                facecolor=GRP_COLORS[g], edgecolor="none", clip_on=False))
    mid = 0.5 * (s + e)
    axA.text(-bar_thick - 5, mid, GRP_LABELS[g], ha="right", va="center",
             fontsize=8.2, fontweight="bold", color=GRP_COLORS[g])
    top_x = mid - 2 if g == "KL28" else (mid + 3 if g == "KL48" else mid)
    axA.text(top_x, -bar_thick - 4, GRP_LABELS[g], ha="left", va="bottom",
             fontsize=7.9, fontweight="bold", color=GRP_COLORS[g], rotation=42)

axA.set_xlim(-0.5, N - 0.5)
axA.set_ylim(N - 0.5, -0.5)
axA.set_xticks([])
axA.set_yticks([])
for sp in axA.spines.values():
    sp.set_visible(False)
cbA = fig.colorbar(imA, ax=axA, fraction=0.044, pad=0.03)
style_colorbar(cbA, "log10(relative co-ancestry)")
axA.text(0.5, -0.055, "fineSTRUCTURE v4.1.1 linked haploid (-s2chunksperregion 10): K = 103 pops (98.1% sublineage-pure)",
         transform=axA.transAxes, ha="center", va="top", fontsize=7.6, color=CHARCOAL)

# ==============================================================================
# Panel b: Exploratory Matched No---aln TreeTime (n = 859, 95% CIs, Δ <= 0.08 yr vs n = 857)
# ==============================================================================
axB = fig.add_subplot(gs_top[0, 1])
timeline = [
    ("ST15-KL112 (n=281)",        "ST15-KL112",       2004, 2023, KL_COLORS["KL112"]),
    ("ST15-KL19 all (n=124)",     "ST15-KL19_all",    2007, 2023, "#DC2626"),
    ("   – KL19-Clade 1 (n=103)", "ST15-KL19_Clade1", 2012, 2023, KL_COLORS["KL19"]),
    ("   – KL19-Clade 2 (n=21)",  "ST15-KL19_Clade2", 2007, 2020, "#7F1D1D"),
    ("ST15-KL48 (n=21)",          "ST15-KL48",        2012, 2022, KL_COLORS["KL48"]),
    ("ST15-KL10 (n=67)",          "ST15-KL10",        2012, 2020, KL_COLORS["KL10"]),
    ("ST15-KL28 (n=23 clade)",    "ST15-KL28",        2013, 2020, KL_COLORS["KL28"]),
]

y_t = np.arange(len(timeline))
for i, (lbl, key, first_yr, last_yr, col) in enumerate(timeline):
    rec = clA[key]["best_F1_node"]
    tmrca = rec["tMRCA_year"]
    ci_lo = rec["ci_low"]
    ci_hi = rec["ci_high"]
    # Pre-sampling dashed line
    axB.plot([tmrca, first_yr], [i, i], linestyle="--", color=col, lw=1.4, alpha=0.75, zorder=2)
    # Observed sampling span bar
    axB.plot([first_yr, last_yr], [i, i], linestyle="-", color=col, lw=5.8, solid_capstyle="round", alpha=0.85, zorder=3)
    # 95% CI horizontal error bar
    axB.plot([ci_lo, ci_hi], [i, i], linestyle="-", color=INK, lw=1.8, zorder=4)
    axB.plot([ci_lo, ci_lo], [i - 0.14, i + 0.14], color=INK, lw=1.2, zorder=4)
    axB.plot([ci_hi, ci_hi], [i - 0.14, i + 0.14], color=INK, lw=1.2, zorder=4)
    # Point estimate diamond
    axB.scatter([tmrca], [i], marker="D", s=44, color=col, edgecolors="white", linewidths=0.7, zorder=5)
    axB.text(ci_lo - 0.6, i, f"{tmrca:.1f}", ha="right", va="center", fontsize=8.2, fontweight="bold", color=col)
    axB.text(last_yr + 0.65, i, f"{first_yr}–{last_yr}", ha="left", va="center", fontsize=8.0, color=CHARCOAL)

axB.text(
    0.02, 0.03,
    f"Matched no --aln (L = 26,942 poly sites): global R² = {armA['root_to_tip_r2']:.2f}; Δ(n=857 vs 859) ≤ 0.08 yr\n"
    "(exploratory dating: weak global clock & SNP-only branch lengths without +ASC)",
    transform=axB.transAxes, ha="left", va="bottom", fontsize=7.3, color=CHARCOAL,
    bbox=dict(boxstyle="round,pad=0.28", facecolor=CARD_BG, edgecolor=CARD_EC, lw=0.7),
)

axB.set_yticks(y_t)
axB.set_yticklabels([x[0] for x in timeline], fontsize=8.3, fontweight="bold")
axB.invert_yaxis()
axB.set_xlim(1980.0, 2033)
axB.set_ylim(len(timeline) + 0.55, -0.75)
axB.set_xlabel(r"Calendar year (TreeTime n = 859, $9.98 \times 10^{-5}$ subs/poly-site/yr)")
axB.grid(axis="x")
axB.set_axisbelow(True)
leg_b = [
    plt.Line2D([0], [0], marker="D", color=INK, markerfacecolor=CHARCOAL, lw=1.6, markersize=6.0, label="tMRCA + 95% CI"),
    plt.Line2D([0], [0], color=CHARCOAL, lw=1.4, ls="--", label="Pre-sampling interval"),
    plt.Line2D([0], [0], color=CHARCOAL, lw=5.2, label="Observed span"),
]
axB.legend(handles=leg_b, ncol=3, loc="upper center", bbox_to_anchor=(0.48, -0.17),
           fontsize=8.0, columnspacing=1.0, handlelength=1.4)

# ==============================================================================
# Panel c: Reconstructed Continental Transitions on Paired No---aln n = 859 Tree (n = 149)
# ==============================================================================
axC = fig.add_subplot(gs_bot[0, 0])
regs = ["Asia", "Europe", "Americas", "Oceania", "Africa"]
tmat = np.zeros((5, 5), dtype=int)
for r in csv.DictReader(open("results/summary/step5c_mugration_paired_noaln_region.tsv", encoding="utf-8"), delimiter="\t"):
    if r["source"] in regs and r["destination"] in regs:
        tmat[regs.index(r["source"]), regs.index(r["destination"])] = int(r["transitions"])

total_events = int(tmat.sum())
imC = axC.imshow(tmat, cmap=CMAP_BLUE, aspect="auto", vmin=0, vmax=38)
style_heatmap_cells(axC, 5, 5, lw=1.1)
for i in range(5):
    for j in range(5):
        if i == j:
            axC.text(j, i, "—", ha="center", va="center", color="#94A3B8", fontsize=10.0)
        else:
            v = tmat[i, j]
            tc = "white" if v >= 18 else ("#94A3B8" if v == 0 else INK)
            axC.text(j, i, str(v), ha="center", va="center", fontsize=9.8,
                     fontweight="bold" if v >= 10 else "normal", color=tc)

row_tot = tmat.sum(axis=1)
col_tot = tmat.sum(axis=0)
asia_pct = 100.0 * row_tot[0] / total_events
eu_pct = 100.0 * row_tot[1] / total_events
axC.set_yticks(np.arange(5))
axC.set_yticklabels([f"{r}\n(out={row_tot[i]})" for i, r in enumerate(regs)], fontweight="bold", fontsize=8.4)
axC.set_xticks(np.arange(5))
axC.set_xticklabels([f"{r}\n(in={col_tot[i]})" for i, r in enumerate(regs)], fontweight="bold", fontsize=8.2)
axC.set_xlabel(f"Destination continent (paired no --aln n = 859 tree; total = {total_events})")
axC.set_ylabel("Source continent")
axC.set_title(f"Reconstructed continental transitions (AS {asia_pct:.1f}%, EU {eu_pct:.1f}%)", loc="left", pad=10)
add_panel_label(axC, "c", x=-0.24, y=1.06)
cbC = fig.colorbar(imC, ax=axC, fraction=0.044, pad=0.03)
style_colorbar(cbC, "Inferred transitions")

# ==============================================================================
# Panel d: Neutral Reference Alignment Coverage vs pSGH10 (30 sampled iuc+ assemblies)
# ==============================================================================
axD = fig.add_subplot(gs_bot[0, 1])
coords = list(csv.DictReader(open("results/summary/step4b_plasmid_vs_pSGH10_coords.tsv", encoding="utf-8"), delimiter="\t"))
s4b = json.load(open("results/summary/step4b_summary.json", encoding="utf-8"))
pl_meta = s4b["virulence_plasmid_vs_pSGH10"]

kl_rank = {"KL10": 0, "KL19": 1, "KL112": 2, "KL24": 3}
pl_meta_ord = sorted(pl_meta, key=lambda x: (kl_rank.get(x["K_locus"], 9), -x["pSGH10_cov_pct"]))
sample_y = {x["sample"]: i for i, x in enumerate(pl_meta_ord)}
n_pl = len(pl_meta_ord)

axD.axvspan(23, 48, facecolor="#FEF3C7", alpha=0.65, zorder=0)
axD.axvspan(105, 125, facecolor="#FEE2E2", alpha=0.72, zorder=0)
axD.axvspan(141, 150, facecolor="#D1FAE5", alpha=0.75, zorder=0)
axD.axvspan(177, 189, facecolor="#DBEAFE", alpha=0.65, zorder=0)

for r in coords:
    s = r["sample"]
    if s not in sample_y:
        continue
    y = sample_y[s]
    x1, x2 = int(r["ref_start"]) / 1000.0, int(r["ref_end"]) / 1000.0
    axD.barh(y, x2 - x1, left=x1, height=0.68, color=KL_COLORS[r["K_locus"]], edgecolor="none", alpha=0.88, zorder=3)

cur_y = 0
for kl in ["KL10", "KL19", "KL112", "KL24"]:
    cnt = sum(1 for x in pl_meta_ord if x["K_locus"] == kl)
    if cur_y > 0:
        axD.axhline(cur_y - 0.5, color="#94A3B8", lw=0.75, ls="--")
    med_cov = np.median([x["pSGH10_cov_pct"] for x in pl_meta_ord if x["K_locus"] == kl])
    lbl_d = f"ST15-{kl}\n(n={cnt}, med {med_cov:.0f}%)" if kl != "KL19" else "ST15-KL19\n(n=7: 4 iuc 1,\n3 iuc 5)"
    axD.text(-3.5, cur_y + cnt / 2 - 0.5, lbl_d, ha="right", va="center",
             fontsize=8.0, fontweight="bold", color=KL_COLORS[kl])
    cur_y += cnt

axD.text(35.5, -1.2, "sil/pco\n(unaligned KL10)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#92400E")
axD.text(115.0, -4.3, "iroBCDN / peg-344 / rmpA\n(unaligned in 27/27 iuc 1)", ha="center", va="bottom",
         fontsize=7.4, fontweight="bold", color="#991B1B")
axD.plot([115.0, 115.0], [-4.0, -0.7], color="#991B1B", lw=0.75, alpha=0.8)
axD.text(145.5, -1.2, "iucABCD\n(aligned)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#065F46")
axD.text(183.0, -1.2, "ter\n(aligned)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#1E40AF")

axD.set_xlim(0, 232)
axD.set_ylim(n_pl - 0.3, -7.6)
axD.set_yticks([])
axD.spines["left"].set_visible(False)
axD.set_xlabel("Reference plasmid pSGH10 (CP025081.1, 231.6 kb) coordinate (kb)")
axD.set_title("Alignment coverage of 30 sampled iuc+ assemblies vs pSGH10", loc="left", pad=10)
add_panel_label(axD, "d", x=-0.26, y=1.06)

# Align Panel a and Panel b precisely on the exact same top horizontal baseline
fig.canvas.draw()
posA = axA.get_position()
posB = axB.get_position()
# Shift axA down slightly so its rotated column labels sit neatly below the shared top header line,
# while aligning axA's and axB's bottoms cleanly.
new_hA = posA.height * 0.90
axA.set_position([posA.x0, posB.y0, posA.width * 0.90, new_hA])
fig.canvas.draw()
posA2 = axA.get_position()
posC = axC.get_position()
posD = axD.get_position()
# Keep colorbar tightly attached to resized axA
posCB = cbA.ax.get_position()
cbA.ax.set_position([posA2.x1 + 0.012, posA2.y0, posCB.width, posA2.height])

# Exact shared top baseline for a/b titles and a/b badges
y_top_title = posB.y1 + 0.016
y_top_badge = posB.y1 + 0.018
fig.text(posA2.x0, y_top_title, f"fineSTRUCTURE linked co-ancestry (n = 245, c = {cfactor_val:.4f}, {fold_enrich:.1f}×)",
         fontsize=10.4, fontweight="bold", color=INK, ha="left", va="bottom")
fig.text(posB.x0, y_top_title, "Exploratory matched no --aln TreeTime tMRCAs (with 95% CIs)",
         fontsize=10.4, fontweight="bold", color=INK, ha="left", va="bottom")
# Match x-offset of a/c badges and b/d badges cleanly
x_left_badge = posC.x0 - 0.24 * posC.width
x_right_badge = posD.x0 - 0.26 * posD.width
fig.text(x_left_badge, y_top_badge, "a", fontsize=14.0, fontweight="bold", color=INK, ha="left", va="bottom")
fig.text(x_right_badge, y_top_badge, "b", fontsize=14.0, fontweight="bold", color=INK, ha="left", va="bottom")

save_figure(fig, "results/figures/Fig7_ST15_coancestry_dating_dissemination_plasmid")
