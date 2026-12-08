import csv
import os
from collections import Counter, defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/summary", exist_ok=True)

# Clean Nature-style typography
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

rows = list(csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t"))
assert len(rows) == 1031

KL_ORDER = ["KL112", "KL24", "KL19", "KL10", "KL48", "KL28", "Other"]
KL_COLORS = {
    "KL112": "#2B6CB0",  # deep blue
    "KL24":  "#DD6B20",  # warm orange
    "KL19":  "#C53030",  # crimson red (East Asia OL2a.2 focus)
    "KL10":  "#2F855A",  # emerald green (SE Asia convergent)
    "KL48":  "#805AD5",  # purple
    "KL28":  "#319795",  # teal
    "Other": "#CBD5E0",  # neutral light gray
}

def norm_kl(k):
    return k if k in KL_COLORS and k != "Other" else "Other"

for r in rows:
    r["kl_grp"] = norm_kl(r["kaptiveK"])
    r["yr_int"] = int(r["year"])

fig = plt.figure(figsize=(15.5, 11.2))
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.05], wspace=0.28, hspace=0.34)

# ==============================================================================
# Panel A: Continental distribution stacked horizontal bar (exact n=1,031)
# ==============================================================================
axA = fig.add_subplot(gs[0, 0])
reg_order = ["Asia", "Americas", "Europe", "Oceania", "Africa"]
reg_totals = Counter(r["region"] for r in rows)
y_pos = np.arange(len(reg_order))
left = np.zeros(len(reg_order))

for kl in KL_ORDER:
    vals = np.array([sum(1 for r in rows if r["region"] == reg and r["kl_grp"] == kl) for reg in reg_order])
    axA.barh(y_pos, vals, left=left, height=0.62, color=KL_COLORS[kl], edgecolor="white", linewidth=0.5, label=kl)
    left += vals

for i, reg in enumerate(reg_order):
    tot = reg_totals[reg]
    axA.text(tot + 6, i, f"n = {tot} ({100*tot/len(rows):.1f}%)", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#2D3748")

axA.set_yticks(y_pos)
axA.set_yticklabels(reg_order, fontweight="bold")
axA.invert_yaxis()
axA.set_xlim(0, max(reg_totals.values()) * 1.28)
axA.set_xlabel("Number of QC-passed ST15 genomes (total n = 1,031)")
axA.set_title("A   Continental Distribution of Global ST15 Sublineages", loc="left", pad=10)
axA.grid(axis="x", linestyle="--", alpha=0.3)
axA.set_axisbelow(True)
axA.legend(title="K-locus", frameon=False, ncol=4, loc="lower right", bbox_to_anchor=(1.0, 0.02))

# ==============================================================================
# Panel B: Temporal trajectory (<=2005 grouped, then yearly 2006-2023)
# ==============================================================================
axB = fig.add_subplot(gs[0, 1])
bins = ["≤2005"] + [str(y) for y in range(2006, 2024)]
def yr_bin(y):
    return "≤2005" if y <= 2005 else str(y)

x_pos = np.arange(len(bins))
bottom = np.zeros(len(bins))
for kl in KL_ORDER:
    vals = np.array([sum(1 for r in rows if yr_bin(r["yr_int"]) == b and r["kl_grp"] == kl) for b in bins])
    axB.bar(x_pos, vals, bottom=bottom, width=0.78, color=KL_COLORS[kl], edgecolor="white", linewidth=0.4, label=kl)
    bottom += vals

# Annotate earliest appearance years of the 4 major sublineages
axB.annotate("KL24 earliest\n(1980)", xy=(0, bottom[0]), xytext=(0.4, bottom.max()*0.82),
             fontsize=7.8, fontweight="bold", color=KL_COLORS["KL24"],
             arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL24"], lw=1.0))
idx_2015 = bins.index("2015")
axB.annotate("Peak global\ncollection (2015–2018)", xy=(idx_2015, bottom[idx_2015]),
             xytext=(idx_2015 - 5.5, bottom.max()*0.90), fontsize=7.8, color="#2D3748",
             arrowprops=dict(arrowstyle="->", color="#4A5568", lw=0.9))

axB.set_xticks(x_pos)
axB.set_xticklabels(bins, rotation=45, ha="right", fontsize=7.8)
axB.set_ylabel("Number of genomes")
axB.set_ylim(0, bottom.max() * 1.15)
axB.set_title("B   Temporal Sampling Dynamics of ST15 Sublineages (1980–2023)", loc="left", pad=10)
axB.grid(axis="y", linestyle="--", alpha=0.3)
axB.set_axisbelow(True)

# ==============================================================================
# Panel C: K-locus x O-locus structural lock-in & geographic dominance
# ==============================================================================
axC = fig.add_subplot(gs[1, 0])
top6_kl = ["KL112", "KL24", "KL19", "KL10", "KL48", "KL28"]
ol_cats = ["OL2α.1", "OL2α.2", "Other O-locus"]
ol_colors = {"OL2α.1": "#4A90E2", "OL2α.2": "#E53E3E", "Other O-locus": "#A0AEC0"}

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
    axC.barh(y_c, pcts, left=left_c, height=0.58, color=ol_colors[oc], edgecolor="white", linewidth=0.6, label=oc)
    for i, p in enumerate(pcts):
        if p >= 12:
            axC.text(left_c[i] + p/2, i, f"{p:.1f}%", va="center", ha="center", color="white", fontweight="bold", fontsize=8.5)
    left_c += pcts

# Add right-hand metadata badges (n and dominant continent)
for i, (k, n) in enumerate(zip(top6_kl, kl_ns)):
    regs = Counter(r["region"] for r in rows if r["kaptiveK"] == k)
    top_reg, top_rn = regs.most_common(1)[0]
    axC.text(102, i, f"n={n} | {top_reg} {100*top_rn/n:.0f}%", va="center", ha="left", fontsize=8.2,
             fontweight="bold" if k == "KL19" else "normal",
             color="#C53030" if k == "KL19" else "#2D3748")

axC.set_yticks(y_c)
axC.set_yticklabels([f"ST15-{k}" for k in top6_kl], fontweight="bold")
axC.invert_yaxis()
axC.set_xlim(0, 146)
axC.set_xticks([0, 25, 50, 75, 100])
axC.set_xlabel("Proportion of O-antigen locus (%)")
axC.set_title("C   O-Locus Lock-In Across Major ST15 Sublineages", loc="left", pad=10)
axC.legend(title="O-locus (Kaptive)", frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.35, -0.24))

# ==============================================================================
# Panel D: Top 15 Countries x Major K-locus Heatmap (exact counts)
# ==============================================================================
axD = fig.add_subplot(gs[1, 1])
ctry_counts = Counter(r["country_iso2"] for r in rows).most_common(15)
top_ctrys = [c for c, _ in ctry_counts]
ctry_name_map = {r["country_iso2"]: r["country_name"] for r in rows}
short_names = {
    "United States of America": "USA",
    "United Kingdom of Great Britain and Northern Ireland": "UK",
    "Viet Nam": "Vietnam",
}

mat = np.zeros((len(top_ctrys), len(KL_ORDER)), dtype=int)
for i, c in enumerate(top_ctrys):
    for j, kl in enumerate(KL_ORDER):
        mat[i, j] = sum(1 for r in rows if r["country_iso2"] == c and r["kl_grp"] == kl)

cmap = LinearSegmentedColormap.from_list("nature_blue", ["#F7FAFC", "#BEE3F8", "#4299E1", "#2B6CB0", "#1A365D"])
im = axD.imshow(np.log10(mat + 1), aspect="auto", cmap=cmap)

for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        val = mat[i, j]
        if val > 0:
            txt_col = "white" if np.log10(val + 1) > 1.25 else "#1A202C"
            axD.text(j, i, str(val), ha="center", va="center", fontsize=8, fontweight="bold" if val >= 15 else "normal", color=txt_col)
        else:
            axD.text(j, i, "·", ha="center", va="center", fontsize=8, color="#CBD5E0")

ylabels = []
for c, tot in ctry_counts:
    nm = ctry_name_map.get(c, c)
    nm = short_names.get(nm, nm)
    if len(nm) > 14:
        nm = c
    ylabels.append(f"{nm} ({tot})")

axD.set_yticks(np.arange(len(top_ctrys)))
axD.set_yticklabels(ylabels, fontsize=8.2)
axD.set_xticks(np.arange(len(KL_ORDER)))
axD.set_xticklabels(KL_ORDER, rotation=30, ha="right", fontweight="bold")
axD.set_title("D   Country-Level Sublineage Segregation (Top 15 Countries)", loc="left", pad=10)
cbar = fig.colorbar(im, ax=axD, fraction=0.035, pad=0.03)
cbar.set_label("log10(count + 1)", fontsize=8)

fig.suptitle("Global Geographic, Temporal, and K/O-Locus Clonal Structure of Klebsiella pneumoniae ST15 (n = 1,031, 55 Countries)",
             fontsize=12.5, fontweight="bold", y=0.98)

fig.savefig("results/figures/Fig1_ST15_global_clonal_geography.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/Fig1_ST15_global_clonal_geography.pdf", bbox_inches="tight", facecolor="white")
print("Saved Fig1_ST15_global_clonal_geography.{png,pdf}")
