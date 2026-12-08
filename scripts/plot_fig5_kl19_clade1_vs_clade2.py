import csv
import os
import re
from collections import Counter
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/summary", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}
abr_pls = {}
with open("results/summary/step2b_abricate_plasmidfinder_summary.tsv", encoding="utf-8") as f:
    rdr = csv.DictReader(f, delimiter="\t")
    gcols = [c for c in rdr.fieldnames if c not in ("#FILE", "NUM_FOUND")]
    for r in rdr:
        sid = os.path.basename(r["#FILE"]).replace(".fna", "")
        abr_pls[sid] = {g for g in gcols if r[g] != "."}

# Extract exact disjoint Clade 1 (n=103) and Clade 2 (n=21) KL19 sets from Gubbins GFF
gff = [l for l in open("results/summary/step2c_gubbins_recomb_regions.gff", encoding="utf-8") if not l.startswith("#") and l.strip()]
c1_set, c2_set = set(), set()
for l in gff:
    p = l.rstrip("\n").split("\t")
    st = int(p[3])
    m_t = re.search(r'taxa="([^"]+)"', p[8])
    taxa = set(m_t.group(1).strip().split()) if m_t else set()
    k19 = {t for t in taxa if kleb.get(t, {}).get("K_locus") == "KL19"}
    if len(k19) == 103 and 1700000 <= st <= 1730000:
        c1_set = k19
    if len(k19) == 21 and 1700000 <= st <= 1730000:
        c2_set = k19

assert len(c1_set) == 103 and len(c2_set) == 21 and len(c1_set & c2_set) == 0

# Save exact KL19 Clade 1 vs Clade 2 assignment table to results/summary/
with open("results/summary/step2c_kl19_clade_assignments.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["sampleAccession", "kl19_clade", "country_iso2", "region", "year", "kaptiveO", "carbapenemase", "yersiniabactin", "aerobactin", "num_resistance_genes"])
    for cl_name, grp in [("KL19-Clade1", sorted(c1_set)), ("KL19-Clade2", sorted(c2_set))]:
        for s in grp:
            c = cohort[s]; k = kleb[s]
            w.writerow([s, cl_name, c["country_iso2"], c["region"], c["year"], k["O_locus"], k["Bla_Carb_acquired"], k["Yersiniabactin"], k["Aerobactin"], k["num_resistance_genes"]])

C1_COL = "#C53030"  # Epidemic KPC-2 China-anchored Clade 1
C2_COL = "#2B6CB0"  # Basal Japan-IMP / Turkey-OXA48 Clade 2

fig = plt.figure(figsize=(16.4, 11.4))
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.05], wspace=0.30, hspace=0.38)

# ==============================================================================
# Panel A: Geographic Segregation of KL19 Clade 1 (n=103) vs Clade 2 (n=21)
# ==============================================================================
axA = fig.add_subplot(gs[0, 0])
ctry_all = Counter(cohort[s]["country_iso2"] for s in (c1_set | c2_set))
top_ctrys = [c for c, _ in ctry_all.most_common(10)]
ctry_labels = {
    "CN": "China", "JP": "Japan", "TR": "Turkey", "US": "USA", "PY": "Paraguay",
    "DE": "Germany", "IE": "Ireland", "VN": "Vietnam", "AU": "Australia", "GB": "UK",
    "BR": "Brazil", "MT": "Malta", "NG": "Nigeria"
}

y_a = np.arange(len(top_ctrys))
v1 = np.array([sum(1 for s in c1_set if cohort[s]["country_iso2"] == c) for c in top_ctrys])
v2 = np.array([sum(1 for s in c2_set if cohort[s]["country_iso2"] == c) for c in top_ctrys])

axA.barh(y_a, v1, height=0.58, color=C1_COL, edgecolor="white", label="KL19-Clade 1 (n = 103; 2012–2023)")
axA.barh(y_a, v2, left=v1, height=0.58, color=C2_COL, edgecolor="white", label="KL19-Clade 2 (n = 21; 2007–2020)")

for i, (a, b) in enumerate(zip(v1, v2)):
    tot = a + b
    lbl = f"{a} + {b}" if (a > 0 and b > 0) else str(tot)
    axA.text(tot + 1.2, i, lbl, va="center", ha="left", fontsize=8.2, fontweight="bold", color="#2D3748")

axA.set_yticks(y_a)
axA.set_yticklabels([ctry_labels.get(c, c) for c in top_ctrys], fontweight="bold")
axA.invert_yaxis()
axA.set_xlim(0, max(v1 + v2) * 1.18)
axA.set_xlabel("Number of ST15-KL19-OL2α.2 isolates")
axA.set_title("A   Geographic Bifurcation of ST15-KL19 Clade 1 vs Clade 2", loc="left", pad=10)
axA.grid(axis="x", linestyle="--", alpha=0.3)
axA.set_axisbelow(True)
axA.legend(frameon=False, loc="lower right")

# ==============================================================================
# Panel B: Temporal Emergence (2007–2023) of KL19 Clade 1 vs Clade 2
# ==============================================================================
axB = fig.add_subplot(gs[0, 1])
yrs = list(range(2007, 2024))
y1 = np.array([sum(1 for s in c1_set if int(cohort[s]["year"]) == y) for y in yrs])
y2 = np.array([sum(1 for s in c2_set if int(cohort[s]["year"]) == y) for y in yrs])
x_b = np.arange(len(yrs))

axB.bar(x_b, y2, width=0.72, color=C2_COL, edgecolor="white", label="KL19-Clade 2 (earliest 2007)")
axB.bar(x_b, y1, bottom=y2, width=0.72, color=C1_COL, edgecolor="white", label="KL19-Clade 1 (emerged 2012)")

axB.annotate("Clade 2 earliest\n(2007, Turkey/Asia)", xy=(0, y2[0]), xytext=(0.4, 21),
             fontsize=7.8, fontweight="bold", color=C2_COL,
             arrowprops=dict(arrowstyle="->", color=C2_COL, lw=1.0))
axB.annotate("Clade 1 China-anchored\nKPC-2 surge (2015–2020)", xy=(yrs.index(2018), y1[yrs.index(2018)] + y2[yrs.index(2018)]),
             xytext=(3.2, 31), fontsize=8.0, fontweight="bold", color=C1_COL,
             arrowprops=dict(arrowstyle="->", color=C1_COL, lw=1.1))

axB.set_xticks(x_b)
axB.set_xticklabels([str(y) for y in yrs], rotation=45, ha="right", fontsize=7.8)
axB.set_ylabel("Number of genomes")
axB.set_ylim(0, max(y1 + y2) * 1.22)
axB.set_title("B   Temporal Trajectory of ST15-KL19 Subclades (2007–2023)", loc="left", pad=10)
axB.grid(axis="y", linestyle="--", alpha=0.3)
axB.set_axisbelow(True)
axB.legend(frameon=False, loc="upper left")

# ==============================================================================
# Panel C: Genomic Determinant Polarity (Fisher's exact test, C1 vs C2)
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
    ("IncL/M(pMU407 / OXA-48)", lambda s: any("IncL/M" in g for g in abr_pls.get(s, set()))),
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
axC.barh(y_c - bar_h/2, p1_list, height=bar_h, color=C1_COL, edgecolor="white", label="KL19-Clade 1 (n=103)")
axC.barh(y_c + bar_h/2, p2_list, height=bar_h, color=C2_COL, edgecolor="white", label="KL19-Clade 2 (n=21)")

for i, (p1, p2, pv) in enumerate(zip(p1_list, p2_list, pvals)):
    mx = max(p1, p2)
    ptxt = f"P = {pv:.1e}" if pv < 0.001 else f"P = {pv:.3f}"
    axC.text(mx + 2.0, i, ptxt, va="center", ha="left", fontsize=7.6,
             fontweight="bold" if pv < 0.001 else "normal", color="#1A202C")

axC.set_yticks(y_c)
axC.set_yticklabels([f[0] for f in features], fontsize=8.1, fontweight="bold")
axC.invert_yaxis()
axC.set_xlim(0, 122)
axC.set_xticks([0, 25, 50, 75, 100])
axC.set_xlabel("Prevalence within subclade (%)")
axC.set_title("C   Divergent AMR, ICEKp, and Plasmid Repertoires (Fisher's Exact Test)", loc="left", pad=10)
axC.grid(axis="x", linestyle="--", alpha=0.28)
axC.set_axisbelow(True)
axC.legend(frameon=False, loc="lower right")

# ==============================================================================
# Panel D: Resistance Gene Burden & Intercontinental Spillover of KL19-Clade 1 vs Clade 2
# ==============================================================================
axD = fig.add_subplot(gs[1, 1])
g1 = [int(kleb[s]["num_resistance_genes"]) for s in c1_set]
g2 = [int(kleb[s]["num_resistance_genes"]) for s in c2_set]
u_stat, mw_p = stats.mannwhitneyu(g1, g2, alternative="two-sided")

bp = axD.boxplot([g1, g2], positions=[0, 1], widths=0.45, patch_artist=True, showfliers=False,
                 medianprops=dict(color="black", lw=2.0), whiskerprops=dict(lw=1.2), capprops=dict(lw=1.2))
bp["boxes"][0].set_facecolor(C1_COL); bp["boxes"][0].set_alpha(0.75)
bp["boxes"][1].set_facecolor(C2_COL); bp["boxes"][1].set_alpha(0.75)

rng = np.random.default_rng(7)
for idx, (vals, col) in enumerate([(g1, C1_COL), (g2, C2_COL)]):
    jit = rng.normal(idx, 0.075, size=len(vals))
    axD.scatter(jit, vals, s=18, alpha=0.45, color=col, edgecolors="white", linewidths=0.3, zorder=3)
    top_y = max(bp["caps"][2*idx + 1].get_ydata()[0], max(vals))
    axD.text(idx, top_y + 1.8, f"median = {np.median(vals):.0f}\n(IQR {np.percentile(vals,25):.0f}–{np.percentile(vals,75):.0f})",
             ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=col)

axD.set_xticks([0, 1])
axD.set_xticklabels(["ST15-KL19 Clade 1\n(n = 103)\nKPC-2 + ybt 14 / ICEKp12", "ST15-KL19 Clade 2\n(n = 21)\nIMP-1 / OXA-48 + IncHI1B/L/M"], fontweight="bold")
axD.set_ylabel("Acquired resistance gene burden\n(Kleborate v3 count)")
axD.set_ylim(0, max(max(g1), max(g2)) + 16)
axD.text(0.5, 0.92, f"Mann-Whitney U = {u_stat:.0f}, P = {mw_p:.2e}", transform=axD.transAxes,
         ha="center", fontsize=8.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.35", fc="#EDF2F7", ec="none"))
axD.set_title("D   Elevated AMR Burden in Epidemic KL19-Clade 1", loc="left", pad=10)
axD.grid(axis="y", linestyle="--", alpha=0.3)
axD.set_axisbelow(True)

fig.suptitle("Bifurcation of the Global ST15-KL19-OL2α.2 Lineage into Two Genetically & Geographically Distinct Subclades (n = 124)",
             fontsize=12.2, fontweight="bold", y=0.985)

fig.savefig("results/figures/Fig5_ST15_KL19_clade1_vs_clade2.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/Fig5_ST15_KL19_clade1_vs_clade2.pdf", bbox_inches="tight", facecolor="white")
print(f"Saved Fig5_ST15_KL19_clade1_vs_clade2.{{png,pdf}} | MW P={mw_p:.2e}")
