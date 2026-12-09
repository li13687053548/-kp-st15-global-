import csv
import os
import sys
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style_ncomms import (
    apply_ncomms_style, add_panel_label, style_heatmap_cells, style_colorbar, save_figure,
    KL_COLORS, OL_COLORS, CMAP_BLUE, INK, CHARCOAL, MUTED, CARD_BG, CARD_EC
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
apply_ncomms_style()

rows = list(csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t"))
assert len(rows) == 1031

KL_ORDER = ["KL112", "KL24", "KL19", "KL10", "KL48", "KL28", "Other"]

def norm_kl(k):
    return k if k in KL_COLORS and k not in ("Other", "ALL") else "Other"

for r in rows:
    r["kl_grp"] = norm_kl(r["kaptiveK"])
    r["yr_int"] = int(r["year"])

fig = plt.figure(figsize=(12.8, 9.8))
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.12, 1.0], height_ratios=[0.96, 1.10], wspace=0.32, hspace=0.40)

# Panel a: Continental distribution stacked horizontal bar (n = 1,031)
axA = fig.add_subplot(gs[0, 0])
reg_order = ["Asia", "Americas", "Europe", "Oceania", "Africa"]
reg_totals = Counter(r["region"] for r in rows)
y_pos = np.arange(len(reg_order))
left = np.zeros(len(reg_order))

for kl in KL_ORDER:
    vals = np.array([sum(1 for r in rows if r["region"] == reg and r["kl_grp"] == kl) for reg in reg_order])
    axA.barh(y_pos, vals, left=left, height=0.60, color=KL_COLORS[kl], edgecolor="white", linewidth=0.6, label=kl)
    left += vals

for i, reg in enumerate(reg_order):
    tot = reg_totals[reg]
    axA.text(tot + 7, i, f"n = {tot} ({100*tot/len(rows):.1f}%)", va="center", ha="left",
             fontsize=8.8, fontweight="bold", color=CHARCOAL)

axA.set_yticks(y_pos)
axA.set_yticklabels(reg_order, fontweight="bold")
axA.invert_yaxis()
axA.set_xlim(0, max(reg_totals.values()) * 1.38)
axA.set_xlabel("QC-passed ST15 genomes (total n = 1,031)")
axA.set_title("Continental distribution of ST15 sublineages", loc="left", pad=8)
add_panel_label(axA, "a", x=-0.14, y=1.05)
axA.grid(axis="x")
axA.set_axisbelow(True)
axA.legend(title="K-locus", ncol=4, loc="lower right", bbox_to_anchor=(1.0, 0.01), handlelength=1.1, columnspacing=0.9)

# Panel b: Temporal trajectory (<=2005 binned, then annual 2006-2023)
axB = fig.add_subplot(gs[0, 1])
bins = ["≤2005"] + [str(y) for y in range(2006, 2024)]
def yr_bin(y):
    return "≤2005" if y <= 2005 else str(y)

x_pos = np.arange(len(bins))
bottom = np.zeros(len(bins))
for kl in KL_ORDER:
    vals = np.array([sum(1 for r in rows if yr_bin(r["yr_int"]) == b and r["kl_grp"] == kl) for b in bins])
    axB.bar(x_pos, vals, bottom=bottom, width=0.76, color=KL_COLORS[kl], edgecolor="white", linewidth=0.45, label=kl)
    bottom += vals

axB.annotate("KL24 earliest\n(1980)", xy=(0, bottom[0] + 1), xytext=(0.4, bottom.max() * 0.78),
             fontsize=8.4, fontweight="bold", color=KL_COLORS["KL24"],
             arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL24"], lw=1.0))
idx_2015 = bins.index("2015")
axB.annotate("Peak public\ncollection (2015–2018)", xy=(idx_2015, bottom[idx_2015] + 1),
             xytext=(idx_2015 - 6.3, bottom.max() * 0.90), fontsize=8.4, color=CHARCOAL,
             arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.9))

axB.set_xticks(x_pos)
axB.set_xticklabels(bins, rotation=45, ha="right", fontsize=8.0)
axB.set_ylabel("Number of genomes")
axB.set_ylim(0, bottom.max() * 1.16)
axB.set_title("Temporal sampling (≤2005 binned; annual 2006–2023)", loc="left", pad=8)
add_panel_label(axB, "b", x=-0.13, y=1.05)
axB.grid(axis="y")
axB.set_axisbelow(True)

# Panel c: O-locus proportions across top 6 K-locus sublineages
axC = fig.add_subplot(gs[1, 0])
top6_kl = ["KL112", "KL24", "KL19", "KL10", "KL48", "KL28"]
ol_cats = ["OL2α.1", "OL2α.2", "Other O-locus"]

def norm_ol(o):
    if o == "OL2α.1": return "OL2α.1"
    if o == "OL2α.2": return "OL2α.2"
    return "Other O-locus"

y_c = np.arange(len(top6_kl))
left_c = np.zeros(len(top6_kl))
kl_ns = [sum(1 for r in rows if r["kaptiveK"] == k) for k in top6_kl]

for oc in ol_cats:
    pcts = np.array([
        100.0 * sum(1 for r in rows if r["kaptiveK"] == k and norm_ol(r["kaptiveO"]) == oc) / max(1, n)
        for k, n in zip(top6_kl, kl_ns)
    ])
    axC.barh(y_c, pcts, left=left_c, height=0.56, color=OL_COLORS[oc], edgecolor="white", linewidth=0.7, label=oc)
    for i, p in enumerate(pcts):
        if p >= 12:
            axC.text(left_c[i] + p / 2, i, f"{p:.1f}%", va="center", ha="center",
                     color="white", fontweight="bold", fontsize=8.8)
    left_c += pcts

for i, (k, n) in enumerate(zip(top6_kl, kl_ns)):
    regs = Counter(r["region"] for r in rows if r["kaptiveK"] == k)
    top_reg, top_rn = regs.most_common(1)[0]
    axC.text(102.5, i, f"n = {n} | {top_reg} {100*top_rn/n:.0f}%", va="center", ha="left", fontsize=8.5,
             fontweight="bold" if k == "KL19" else "normal",
             color=KL_COLORS["KL19"] if k == "KL19" else CHARCOAL)

axC.set_yticks(y_c)
axC.set_yticklabels([f"ST15-{k}" for k in top6_kl], fontweight="bold")
axC.invert_yaxis()
axC.set_xlim(0, 158)
axC.set_xticks([0, 25, 50, 75, 100])
axC.set_xlabel("Proportion of O-antigen locus (%)")
axC.set_title("O-locus proportions across major sublineages", loc="left", pad=8)
add_panel_label(axC, "c", x=-0.14, y=1.05)
axC.legend(title="O-locus (Kaptive)", ncol=3, loc="upper center", bbox_to_anchor=(0.35, -0.17), handlelength=1.1)

# Panel d: Top 15 Countries x Major K-locus Heatmap
axD = fig.add_subplot(gs[1, 1])
ctry_counts = Counter(r["country_iso2"] for r in rows).most_common(15)
top_ctrys = [c for c, _ in ctry_counts]
ctry_name_map = {r["country_iso2"]: r["country_name"] for r in rows}
short_names = {
    "United States of America": "USA",
    "United Kingdom of Great Britain and Northern Ireland": "United Kingdom",
    "Viet Nam": "Vietnam",
}

mat = np.zeros((len(top_ctrys), len(KL_ORDER)), dtype=int)
for i, c in enumerate(top_ctrys):
    for j, kl in enumerate(KL_ORDER):
        mat[i, j] = sum(1 for r in rows if r["country_iso2"] == c and r["kl_grp"] == kl)

im = axD.imshow(np.log10(mat + 1), aspect="auto", cmap=CMAP_BLUE)
style_heatmap_cells(axD, mat.shape[0], mat.shape[1], color="white", lw=0.8)

for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        val = mat[i, j]
        if val > 0:
            txt_col = "white" if np.log10(val + 1) > 1.25 else INK
            axD.text(j, i, str(val), ha="center", va="center", fontsize=8.2,
                     fontweight="bold" if val >= 15 else "normal", color=txt_col)
        else:
            axD.text(j, i, "·", ha="center", va="center", fontsize=8.5, color="#CBD5E1")

ylabels = []
for c, tot in ctry_counts:
    nm = short_names.get(ctry_name_map.get(c, c), ctry_name_map.get(c, c))
    if len(nm) > 15:
        nm = c
    ylabels.append(f"{nm} ({tot})")

axD.set_yticks(np.arange(len(top_ctrys)))
axD.set_yticklabels(ylabels, fontsize=8.4)
axD.set_xticks(np.arange(len(KL_ORDER)))
axD.set_xticklabels(KL_ORDER, rotation=32, ha="right", fontweight="bold", fontsize=8.6)
axD.set_title("Country-level sublineage counts (top 15 countries)", loc="left", pad=8)
add_panel_label(axD, "d", x=-0.16, y=1.05)
cbar = fig.colorbar(im, ax=axD, fraction=0.040, pad=0.03)
style_colorbar(cbar, "log10(count + 1)")

save_figure(fig, "results/figures/Fig1_ST15_global_clonal_geography")
