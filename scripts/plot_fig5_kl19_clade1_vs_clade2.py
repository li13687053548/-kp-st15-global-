import csv
import os
import re
import sys
from collections import Counter
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
os.makedirs("results/figures", exist_ok=True)

from plot_style_ncomms import (
    apply_ncomms_style, add_panel_label, save_figure,
    INK, CHARCOAL, MUTED, CARD_BG, CARD_EC, KL_COLORS,
)

apply_ncomms_style()

cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}
abr_pls = {}
with open("results/summary/step2b_abricate_plasmidfinder_summary.tsv", encoding="utf-8") as f:
    rdr = csv.DictReader(f, delimiter="\t")
    gcols = [c for c in rdr.fieldnames if c not in ("#FILE", "NUM_FOUND")]
    for r in rdr:
        sid = os.path.basename(r["#FILE"]).replace(".fna", "")
        abr_pls[sid] = {g for g in gcols if r[g] != "."}

# Load exact disjoint Clade 1 (n=103) and Clade 2 (n=21) KL19 sets from summary table (read-only)
c1_set, c2_set = set(), set()
for r in csv.DictReader(open("results/summary/step2c_kl19_clade_assignments.tsv", encoding="utf-8"), delimiter="\t"):
    if r["kl19_clade"] == "KL19-Clade1":
        c1_set.add(r["sampleAccession"])
    elif r["kl19_clade"] == "KL19-Clade2":
        c2_set.add(r["sampleAccession"])

assert len(c1_set) == 103 and len(c2_set) == 21 and len(c1_set & c2_set) == 0

C1_COL = KL_COLORS["KL19"]   # editorial crimson (#B91C1C)
C2_COL = KL_COLORS["KL112"]  # deep ocean blue (#0072B2)

fig = plt.figure(figsize=(13.2, 10.0))
gs = gridspec.GridSpec(
    2, 2, figure=fig,
    width_ratios=[1.12, 1.0],
    height_ratios=[1.0, 1.08],
    wspace=0.34, hspace=0.44,
)

# ==============================================================================
# Panel a: Geographic Distribution of KL19 Clade 1 (n=103) vs Clade 2 (n=21)
# ==============================================================================
axA = fig.add_subplot(gs[0, 0])
ctry_all = Counter(cohort[s]["country_iso2"] for s in sorted(c1_set | c2_set))
ctry_labels = {
    "CN": "China", "JP": "Japan", "TR": "Turkey", "US": "USA", "PY": "Paraguay",
    "DE": "Germany", "IE": "Ireland", "VN": "Vietnam", "AU": "Australia", "GB": "UK",
    "BR": "Brazil", "MT": "Malta", "NG": "Nigeria", "PT": "Portugal", "TH": "Thailand",
    "FR": "France", "ES": "Spain", "IT": "Italy", "SG": "Singapore", "MY": "Malaysia",
}
top_ctrys = [c for c, _ in sorted(ctry_all.items(), key=lambda kv: (-kv[1], ctry_labels.get(kv[0], kv[0])))[:10]]

y_a = np.arange(len(top_ctrys))
v1 = np.array([sum(1 for s in c1_set if cohort[s]["country_iso2"] == c) for c in top_ctrys])
v2 = np.array([sum(1 for s in c2_set if cohort[s]["country_iso2"] == c) for c in top_ctrys])

axA.barh(y_a, v1, height=0.60, color=C1_COL, edgecolor="white", lw=0.5, label="KL19-Clade 1 (n = 103; 2012–2023)")
axA.barh(y_a, v2, left=v1, height=0.60, color=C2_COL, edgecolor="white", lw=0.5, label="KL19-Clade 2 (n = 21; 2007–2020)")

for i, (a, b) in enumerate(zip(v1, v2)):
    tot = a + b
    lbl = f"{a} + {b}" if (a > 0 and b > 0) else str(tot)
    axA.text(tot + 1.2, i, lbl, va="center", ha="left", fontsize=8.5, fontweight="bold", color=CHARCOAL)

axA.set_yticks(y_a)
axA.set_yticklabels([ctry_labels.get(c, c) for c in top_ctrys], fontweight="bold")
axA.invert_yaxis()
axA.set_xlim(0, max(v1 + v2) * 1.20)
axA.set_xlabel("Number of ST15-KL19-OL2α.2 isolates")
axA.set_title("Geographic distribution (top 10 of 15 countries)", loc="left", pad=10)
add_panel_label(axA, "a", x=-0.16, y=1.05)
axA.grid(axis="x")
axA.set_axisbelow(True)
axA.legend(loc="lower right", fontsize=8.2)

# ==============================================================================
# Panel b: Annual Sampling Counts (2007-2023)
# ==============================================================================
axB = fig.add_subplot(gs[0, 1])
yrs = list(range(2007, 2024))
y1 = np.array([sum(1 for s in c1_set if int(cohort[s]["year"]) == y) for y in yrs])
y2 = np.array([sum(1 for s in c2_set if int(cohort[s]["year"]) == y) for y in yrs])
x_b = np.arange(len(yrs))

axB.bar(x_b, y2, width=0.72, color=C2_COL, edgecolor="white", lw=0.5, label="KL19-Clade 2 (first sampled 2007)")
axB.bar(x_b, y1, bottom=y2, width=0.72, color=C1_COL, edgecolor="white", lw=0.5, label="KL19-Clade 1 (first sampled 2012)")

axB.annotate(
    "Clade 2 earliest\n(2007, UK)",
    xy=(0, y2[0]), xytext=(0.4, 21),
    fontsize=8.2, fontweight="bold", color=C2_COL,
    arrowprops=dict(arrowstyle="->", color=C2_COL, lw=0.95),
)
axB.annotate(
    "Clade 1 China-enriched\nKPC-2 surge (2015–2020)",
    xy=(yrs.index(2018), y1[yrs.index(2018)] + y2[yrs.index(2018)]),
    xytext=(2.5, 31.5),
    fontsize=8.3, fontweight="bold", color=C1_COL,
    arrowprops=dict(arrowstyle="->", color=C1_COL, lw=1.0),
)

axB.set_xticks(x_b)
axB.set_xticklabels([str(y) for y in yrs], rotation=45, ha="right", fontsize=8.1)
axB.set_ylabel("Number of genomes")
axB.set_ylim(0, max(y1 + y2) * 1.25)
axB.set_title("Annual sampling counts of ST15-KL19 subclades (2007–2023)", loc="left", pad=10)
add_panel_label(axB, "b", x=-0.14, y=1.05)
axB.grid(axis="y")
axB.set_axisbelow(True)
axB.legend(loc="upper left", fontsize=8.2)

# ==============================================================================
# Panel c: Divergent Features (Fisher raw P; all BH-FDR q <= 0.022)
# ==============================================================================
axC = fig.add_subplot(gs[1, 0])
features = [
    ("China origin (CN)",       lambda s: cohort[s]["country_iso2"] == "CN"),
    ("blaKPC (KPC-2/3)",        lambda s: "KPC" in kleb[s]["Bla_Carb_acquired"]),
    ("ybt 14; ICEKp12",         lambda s: kleb[s]["Yersiniabactin"].startswith("ybt 14")),
    ("IncFIB(K)_Kpn3",          lambda s: "IncFIB(K)_1_Kpn3" in abr_pls.get(s, set())),
    ("repB(R1701)",             lambda s: "repB(R1701)_1" in abr_pls.get(s, set())),
    ("IncFII(pSDP9R)",          lambda s: "IncFII(pSDP9R)_1" in abr_pls.get(s, set())),
    ("blaIMP-1",                lambda s: "IMP" in kleb[s]["Bla_Carb_acquired"]),
    ("blaOXA-48",               lambda s: "OXA-48" in kleb[s]["Bla_Carb_acquired"]),
    ("ybt 16; ICEKp12",         lambda s: kleb[s]["Yersiniabactin"].startswith("ybt 16")),
    ("IncHI1B(pNDM-MAR)",       lambda s: "IncHI1B_1_pNDM-MAR" in abr_pls.get(s, set())),
    ("repFIB(pC39)",            lambda s: "repFIB_1_pC39" in abr_pls.get(s, set())),
    ("IncL/M (pMU407/OXA-48)",  lambda s: any("IncL/M" in g for g in abr_pls.get(s, set()))),
]

y_c = np.arange(len(features))
p1_list, p2_list, pvals = [], [], []
for _, fn in features:
    a = sum(fn(s) for s in c1_set); b = len(c1_set) - a
    c = sum(fn(s) for s in c2_set); d = len(c2_set) - c
    _, pv = stats.fisher_exact([[a, b], [c, d]])
    p1_list.append(100.0 * a / len(c1_set))
    p2_list.append(100.0 * c / len(c2_set))
    pvals.append(pv)

bar_h = 0.36
axC.barh(y_c - bar_h / 2, p1_list, height=bar_h, color=C1_COL, edgecolor="white", lw=0.4, label="KL19-Clade 1 (n = 103)")
axC.barh(y_c + bar_h / 2, p2_list, height=bar_h, color=C2_COL, edgecolor="white", lw=0.4, label="KL19-Clade 2 (n = 21)")

for i, (p1, p2, pv) in enumerate(zip(p1_list, p2_list, pvals)):
    mx = max(p1, p2)
    ptxt = f"P = {pv:.1e}" if pv < 0.001 else f"P = {pv:.3f}"
    axC.text(mx + 2.0, i, ptxt, va="center", ha="left", fontsize=8.0,
             fontweight="bold" if pv < 0.001 else "normal", color=INK)

axC.set_yticks(y_c)
axC.set_yticklabels([f[0] for f in features], fontsize=8.3, fontweight="bold")
axC.invert_yaxis()
axC.set_xlim(0, 134)
axC.set_xticks([0, 25, 50, 75, 100])
axC.set_xlabel("Prevalence within subclade (%)")
axC.set_title("Divergent features (Fisher raw P; all BH-FDR q ≤ 0.022)", loc="left", pad=10)
add_panel_label(axC, "c", x=-0.34, y=1.05)
axC.grid(axis="x")
axC.set_axisbelow(True)
axC.legend(frameon=True, facecolor="white", edgecolor=CARD_EC, loc="center right",
           bbox_to_anchor=(0.99, 0.38), fontsize=8.0)

# ==============================================================================
# Panel d: Acquired Resistance Gene Burden (Clade 1 vs Clade 2)
# ==============================================================================
axD = fig.add_subplot(gs[1, 1])
g1 = [int(kleb[s]["num_resistance_genes"]) for s in c1_set]
g2 = [int(kleb[s]["num_resistance_genes"]) for s in c2_set]
u_stat, mw_p = stats.mannwhitneyu(g1, g2, alternative="two-sided")

bp = axD.boxplot(
    [g1, g2],
    positions=[0, 1],
    widths=0.44,
    patch_artist=True,
    showfliers=False,
    medianprops=dict(color=INK, lw=1.9),
    whiskerprops=dict(color=CHARCOAL, lw=1.1),
    capprops=dict(color=CHARCOAL, lw=1.1),
    boxprops=dict(edgecolor=CHARCOAL, lw=0.8),
)
bp["boxes"][0].set_facecolor(C1_COL); bp["boxes"][0].set_alpha(0.72)
bp["boxes"][1].set_facecolor(C2_COL); bp["boxes"][1].set_alpha(0.72)

rng = np.random.default_rng(7)
for idx, (vals, col) in enumerate([(g1, C1_COL), (g2, C2_COL)]):
    jit = rng.normal(idx, 0.072, size=len(vals))
    axD.scatter(jit, vals, s=16, alpha=0.42, color=col, edgecolors="white", linewidths=0.3, zorder=3)
    top_y = max(bp["caps"][2 * idx + 1].get_ydata()[0], max(vals))
    axD.text(
        idx, top_y + 1.8,
        f"median = {np.median(vals):.0f}\n(IQR {np.percentile(vals, 25):.0f}–{np.percentile(vals, 75):.0f})",
        ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=col,
    )

axD.set_xticks([0, 1])
axD.set_xticklabels(
    [
        "ST15-KL19 Clade 1\n(n = 103)\nKPC-2 + ybt 14 / ICEKp12",
        "ST15-KL19 Clade 2\n(n = 21)\nIMP-1 / OXA-48 + IncHI1B/L/M",
    ],
    fontweight="bold", fontsize=8.4,
)
axD.set_ylabel("Acquired resistance genes\n(Kleborate v3 count)")
axD.set_ylim(0, max(max(g1), max(g2)) + 17)
axD.text(
    0.5, 0.94, f"Mann–Whitney U = {u_stat:.0f}, nominal P = {mw_p:.3f}",
    transform=axD.transAxes, ha="center", va="top", fontsize=8.5, fontweight="bold", color=INK,
    bbox=dict(boxstyle="round,pad=0.30", fc=CARD_BG, ec=CARD_EC, lw=0.7),
)
axD.set_title("Acquired resistance gene burden (Clade 1 vs Clade 2)", loc="left", pad=10)
add_panel_label(axD, "d", x=-0.16, y=1.05)
axD.grid(axis="y")
axD.set_axisbelow(True)

save_figure(fig, "results/figures/Fig6_ST15_KL19_clade1_vs_clade2")
print(f"MW P={mw_p:.4f}")
