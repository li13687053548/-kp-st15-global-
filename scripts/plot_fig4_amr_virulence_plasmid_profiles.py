import csv
import os
from collections import Counter
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/summary", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

# Load Kleborate v3 unified table + Abricate summaries (n = 862)
krows = list(csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t"))
assert len(krows) == 862

def load_abricate(db):
    p = f"results/summary/step2b_abricate_{db}_summary.tsv"
    res = {}
    with open(p, encoding="utf-8") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        gcols = [c for c in rdr.fieldnames if c not in ("#FILE", "NUM_FOUND")]
        for r in rdr:
            sid = os.path.basename(r["#FILE"]).replace(".fna", "")
            res[sid] = {
                "num_found": int(r["NUM_FOUND"]),
                "genes": {g for g in gcols if r[g] != "."},
            }
    return res

abr_res = load_abricate("resfinder")
abr_vf  = load_abricate("vfdb")
abr_pls = load_abricate("plasmidfinder")

MAJOR_KLS = ["KL24", "KL112", "KL19", "KL10"]
KL_COLORS = {
    "KL24":  "#DD6B20",
    "KL112": "#2B6CB0",
    "KL19":  "#C53030",
    "KL10":  "#2F855A",
}

by_kl = {k: [r for r in krows if r["K_locus"] == k] for k in MAJOR_KLS}

def classify_cpase(val):
    if not val or val == "-":
        return "None"
    v = val.upper()
    fams = []
    for f in ["KPC", "NDM", "OXA-48", "OXA-181", "OXA-232", "OXA-244", "VIM", "IMP"]:
        if f in v:
            fams.append("OXA-48-like" if f.startswith("OXA-") else f)
    fams = sorted(set(fams))
    if len(fams) >= 2:
        return "Dual/Multi"
    return fams[0] if fams else "Other"

def is_rmpa2_intact(val):
    if not val or val == "-":
        return False
    # Kleborate marks truncated alleles with "-XX%" (e.g. rmpA2_4*-34%)
    return "%" not in val

def is_rmpa2_trunc(val):
    if not val or val == "-":
        return False
    return "%" in val

# ==============================================================================
# Rigorous statistical table across the 4 major ST15 sublineages (Chi2/KW + BH-FDR)
# ==============================================================================
stat_rows = []
def add_binary_stat(feature_name, category, fn):
    counts = []
    pcts = []
    table = []
    for k in MAJOR_KLS:
        sub = by_kl[k]
        pos = sum(1 for r in sub if fn(r))
        neg = len(sub) - pos
        counts.append(f"{pos}/{len(sub)}")
        pcts.append(100.0 * pos / len(sub))
        table.append([pos, neg])
    # Chi-square / G-test across 4x2 table
    arr = np.array(table)
    if arr[:, 0].sum() == 0 or arr[:, 1].sum() == 0:
        pval = 1.0
    else:
        _, pval, _, _ = stats.chi2_contingency(arr)
    stat_rows.append({
        "category": category,
        "feature": feature_name,
        "KL24_n264": f"{counts[0]} ({pcts[0]:.1f}%)",
        "KL112_n286": f"{counts[1]} ({pcts[1]:.1f}%)",
        "KL19_n124": f"{counts[2]} ({pcts[2]:.1f}%)",
        "KL10_n67": f"{counts[3]} ({pcts[3]:.1f}%)",
        "test": "Chi2_4x2",
        "p_value": pval,
    })

add_binary_stat("Triple QRDR (gyrA S83F/D87A + parC S80I)", "AMR", lambda r: "gyrA:p.S83F;gyrA:p.D87A;parC:p.S80I" in r.get("Flq_mutations", ""))
add_binary_stat("Any acquired carbapenemase", "AMR", lambda r: r.get("Bla_Carb_acquired", "-") != "-")
add_binary_stat("blaKPC-2 (Abricate ResFinder)", "AMR", lambda r: "blaKPC-2_1" in abr_res.get(r["strain"], {}).get("genes", set()))
add_binary_stat("blaCTX-M-15 (Abricate ResFinder)", "AMR", lambda r: "blaCTX-M-15_1" in abr_res.get(r["strain"], {}).get("genes", set()))
add_binary_stat("dfrA23 (Abricate ResFinder)", "AMR", lambda r: "dfrA23_1" in abr_res.get(r["strain"], {}).get("genes", set()))
add_binary_stat("aac(3)-IId (Abricate ResFinder)", "AMR", lambda r: "aac(3)-IId_1" in abr_res.get(r["strain"], {}).get("genes", set()))
add_binary_stat("ybt 10; ICEKp4", "Virulence", lambda r: r.get("Yersiniabactin", "").startswith("ybt 10; ICEKp4"))
add_binary_stat("ybt 14; ICEKp12", "Virulence", lambda r: r.get("Yersiniabactin", "").startswith("ybt 14; ICEKp12"))
add_binary_stat("ybt 16; ICEKp12", "Virulence", lambda r: r.get("Yersiniabactin", "").startswith("ybt 16; ICEKp12"))
add_binary_stat("ybt 17; ICEKp10 + clb 3", "Virulence", lambda r: r.get("Colibactin", "-") != "-")
add_binary_stat("Aerobactin (iuc+)", "Virulence", lambda r: r.get("Aerobactin", "-") != "-")
add_binary_stat("rmpA2 intact", "Virulence", lambda r: is_rmpa2_intact(r.get("rmpA2", "-")))
add_binary_stat("rmpA2 truncated (decay)", "Virulence", lambda r: is_rmpa2_trunc(r.get("rmpA2", "-")))
add_binary_stat("Salmochelin (iro+)", "Virulence", lambda r: r.get("Salmochelin", "-") != "-")
add_binary_stat("RmpADC+", "Virulence", lambda r: r.get("RmpADC", "-") != "-")
add_binary_stat("Convergent Carbapenemase + iuc+", "Convergence", lambda r: r.get("Bla_Carb_acquired", "-") != "-" and r.get("Aerobactin", "-") != "-")
for rep_name, label in [
    ("IncFII_1_pKP91", "IncFII(pKP91)"),
    ("IncFIB(pKPHS1)_1_pKPHS1", "IncFIB(pKPHS1)"),
    ("ColpVC_1", "ColpVC"),
    ("repB(R1701)_1", "repB(R1701)"),
    ("IncFII(pSDP9R)_1", "IncFII(pSDP9R)"),
    ("IncN_1", "IncN"),
    ("IncA/C2_1", "IncA/C2"),
    ("IncFII(pHN7A8)_1_pHN7A8", "IncFII(pHN7A8)"),
    ("IncHI1B_1_pNDM-MAR", "IncHI1B(pNDM-MAR)"),
    ("IncFIB(Mar)_1_pNDM-Mar", "IncFIB(Mar)"),
]:
    add_binary_stat(label, "Plasmid", lambda r, rn=rep_name: rn in abr_pls.get(r["strain"], {}).get("genes", set()))

# Continuous features (Kruskal-Wallis)
for fname, fn in [
    ("Kleborate num_resistance_genes", lambda r: int(r["num_resistance_genes"])),
    ("Abricate ResFinder gene count", lambda r: abr_res[r["strain"]]["num_found"]),
    ("Abricate PlasmidFinder replicon count", lambda r: abr_pls.get(r["strain"], {"num_found": 0})["num_found"]),
]:
    groups = [[fn(r) for r in by_kl[k]] for k in MAJOR_KLS]
    _, pval = stats.kruskal(*groups)
    meds = [f"{np.median(g):.0f} ({np.percentile(g,25):.0f}-{np.percentile(g,75):.0f})" for g in groups]
    stat_rows.append({
        "category": "Burden",
        "feature": fname,
        "KL24_n264": meds[0],
        "KL112_n286": meds[1],
        "KL19_n124": meds[2],
        "KL10_n67": meds[3],
        "test": "Kruskal_Wallis",
        "p_value": pval,
    })

# BH-FDR adjustment
pvals = np.array([r["p_value"] for r in stat_rows])
order = np.argsort(pvals)
m = len(pvals)
qvals = np.empty(m)
prev = 1.0
for rank_idx in range(m - 1, -1, -1):
    idx = order[rank_idx]
    q = min(prev, pvals[idx] * m / (rank_idx + 1))
    qvals[idx] = q
    prev = q
for r, q in zip(stat_rows, qvals):
    r["p_value"] = f"{r['p_value']:.2e}"
    r["q_value_BH"] = f"{q:.2e}"

with open("results/summary/table_S1_kl_sublineage_stats.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(stat_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(stat_rows)

# ==============================================================================
# Build 4-Panel Nature Communications Style Figure 4
# ==============================================================================
fig = plt.figure(figsize=(16.8, 12.6))
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.12], height_ratios=[0.95, 1.15], wspace=0.42, hspace=0.48)

# Panel A: AMR gene burden across the 4 major sublineages (boxplot + jitter + KW p)
axA = fig.add_subplot(gs[0, 0])
data_amr = [[int(r["num_resistance_genes"]) for r in by_kl[k]] for k in MAJOR_KLS]
kw_stat, kw_p = stats.kruskal(*data_amr)

bp = axA.boxplot(data_amr, positions=np.arange(len(MAJOR_KLS)), widths=0.50, patch_artist=True, showfliers=False,
                 medianprops=dict(color="black", lw=1.8), whiskerprops=dict(lw=1.1), capprops=dict(lw=1.1))
for patch, k in zip(bp["boxes"], MAJOR_KLS):
    patch.set_facecolor(KL_COLORS[k])
    patch.set_alpha(0.75)

rng = np.random.default_rng(42)
for i, (vals, k) in enumerate(zip(data_amr, MAJOR_KLS)):
    jit = rng.normal(i, 0.085, size=len(vals))
    axA.scatter(jit, vals, s=8, alpha=0.25, color=KL_COLORS[k], edgecolors="none", zorder=2)
    med = np.median(vals)
    top_y = max(bp["caps"][2*i + 1].get_ydata()[0], np.max(vals))
    axA.text(i, top_y + 2.0, f"med={med:.0f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=KL_COLORS[k])

axA.set_xticks(np.arange(len(MAJOR_KLS)))
axA.set_xticklabels([f"ST15-{k}\n(n={len(by_kl[k])})" for k in MAJOR_KLS], fontweight="bold")
axA.set_ylabel("Acquired resistance gene burden\n(Kleborate v3 count)")
axA.set_ylim(-1, max(max(v) for v in data_amr) + 14)
axA.text(0.02, 0.94, f"Kruskal-Wallis H = {kw_stat:.1f}, P = {kw_p:.1e}", transform=axA.transAxes,
         fontsize=8.3, fontweight="bold", bbox=dict(boxstyle="round,pad=0.3", fc="#EDF2F7", ec="none"))
axA.set_title("A   Antimicrobial Resistance Gene Burden by Sublineage", loc="left", pad=10)
axA.grid(axis="y", linestyle="--", alpha=0.3)
axA.set_axisbelow(True)

# Panel B: Carbapenemase architecture stacked bars (%)
axB = fig.add_subplot(gs[0, 1])
cp_cats = ["KPC", "NDM", "OXA-48-like", "Dual/Multi", "VIM", "IMP", "None"]
cp_colors = {
    "KPC": "#C53030",
    "NDM": "#3182CE",
    "OXA-48-like": "#D69E2E",
    "Dual/Multi": "#805AD5",
    "VIM": "#319795",
    "IMP": "#ED64A6",
    "None": "#E2E8F0",
}
x_b = np.arange(len(MAJOR_KLS))
bot_b = np.zeros(len(MAJOR_KLS))
for cat in cp_cats:
    pcts = np.array([
        100.0 * sum(1 for r in by_kl[k] if classify_cpase(r.get("Bla_Carb_acquired", "-")) == cat) / len(by_kl[k])
        for k in MAJOR_KLS
    ])
    axB.bar(x_b, pcts, bottom=bot_b, width=0.56, color=cp_colors[cat], edgecolor="white", linewidth=0.5, label=cat)
    for i, p in enumerate(pcts):
        if p >= 8.0:
            tc = "white" if cat not in ("None", "OXA-48-like") else "#1A202C"
            axB.text(i, bot_b[i] + p/2, f"{p:.0f}%", ha="center", va="center", fontsize=8, fontweight="bold", color=tc)
    bot_b += pcts

# Top annotation: total carbapenemase+ %
for i, k in enumerate(MAJOR_KLS):
    pos = sum(1 for r in by_kl[k] if r.get("Bla_Carb_acquired", "-") != "-")
    axB.text(i, 102, f"CPase+ {100*pos/len(by_kl[k]):.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#2D3748")

axB.set_xticks(x_b)
axB.set_xticklabels([f"ST15-{k}\n(n={len(by_kl[k])})" for k in MAJOR_KLS], fontweight="bold")
axB.set_ylim(0, 114)
axB.set_ylabel("Proportion of isolates (%)")
axB.set_title("B   Divergent Carbapenemase Architecture Across Sublineages", loc="left", pad=10)
axB.legend(title="Carbapenemase", frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.15))

# Panel C: Virulence loci & adaptive decay heatmap (%)
axC = fig.add_subplot(gs[1, 0])
vir_defs = [
    ("ybt 10; ICEKp4", lambda r: r.get("Yersiniabactin", "").startswith("ybt 10; ICEKp4")),
    ("ybt 14; ICEKp12", lambda r: r.get("Yersiniabactin", "").startswith("ybt 14; ICEKp12")),
    ("ybt 16; ICEKp12", lambda r: r.get("Yersiniabactin", "").startswith("ybt 16; ICEKp12")),
    ("ybt 17; ICEKp10 + clb 3", lambda r: r.get("Colibactin", "-") != "-"),
    ("Aerobactin (iuc+)", lambda r: r.get("Aerobactin", "-") != "-"),
    ("rmpA2 intact", lambda r: is_rmpa2_intact(r.get("rmpA2", "-"))),
    ("rmpA2 truncated (decay)", lambda r: is_rmpa2_trunc(r.get("rmpA2", "-"))),
    ("Salmochelin (iro+)", lambda r: r.get("Salmochelin", "-") != "-"),
    ("RmpADC+", lambda r: r.get("RmpADC", "-") != "-"),
    ("Convergent CPase + iuc+", lambda r: r.get("Bla_Carb_acquired", "-") != "-" and r.get("Aerobactin", "-") != "-"),
]

vmat = np.zeros((len(vir_defs), len(MAJOR_KLS)))
for i, (_, fn) in enumerate(vir_defs):
    for j, k in enumerate(MAJOR_KLS):
        vmat[i, j] = 100.0 * sum(1 for r in by_kl[k] if fn(r)) / len(by_kl[k])

cmap_v = LinearSegmentedColormap.from_list("vir_red", ["#F7FAFC", "#FED7D7", "#FC8181", "#E53E3E", "#9B2C2C"])
imC = axC.imshow(vmat, aspect="auto", cmap=cmap_v, vmin=0, vmax=70)
for i in range(vmat.shape[0]):
    for j in range(vmat.shape[1]):
        val = vmat[i, j]
        tc = "white" if val >= 38 else "#1A202C"
        axC.text(j, i, f"{val:.1f}%", ha="center", va="center", fontsize=8, fontweight="bold" if val >= 10 else "normal", color=tc)

axC.set_yticks(np.arange(len(vir_defs)))
axC.set_yticklabels([x[0] for x in vir_defs], fontsize=8.3)
axC.set_xticks(np.arange(len(MAJOR_KLS)))
axC.set_xticklabels([f"ST15-{k}" for k in MAJOR_KLS], fontweight="bold")
axC.set_title("C   ICEKp Speciation & Virulence Plasmid Decay (iuc+ / iro− / rmpA2 trunc.)", loc="left", pad=10)
cbC = fig.colorbar(imC, ax=axC, fraction=0.04, pad=0.03)
cbC.set_label("Prevalence (%)", fontsize=8)

# Panel D: Signature Plasmid Replicon Matrix (Abricate PlasmidFinder, %)
axD = fig.add_subplot(gs[1, 1])
pls_defs = [
    ("ColpVC", "ColpVC_1"),
    ("IncFII(pKP91)", "IncFII_1_pKP91"),
    ("IncFIB(pKPHS1)", "IncFIB(pKPHS1)_1_pKPHS1"),
    ("repB(R1701)", "repB(R1701)_1"),
    ("IncFII(pSDP9R)", "IncFII(pSDP9R)_1"),
    ("IncN", "IncN_1"),
    ("IncA/C2", "IncA/C2_1"),
    ("IncFII(pHN7A8)", "IncFII(pHN7A8)_1_pHN7A8"),
    ("IncHI1B(pNDM-MAR)", "IncHI1B_1_pNDM-MAR"),
    ("IncFIB(Mar)", "IncFIB(Mar)_1_pNDM-Mar"),
]

pmat = np.zeros((len(pls_defs), len(MAJOR_KLS)))
for i, (_, rn) in enumerate(pls_defs):
    for j, k in enumerate(MAJOR_KLS):
        pmat[i, j] = 100.0 * sum(1 for r in by_kl[k] if rn in abr_pls.get(r["strain"], {}).get("genes", set())) / len(by_kl[k])

cmap_p = LinearSegmentedColormap.from_list("pls_teal", ["#F7FAFC", "#B2F5EA", "#4FD1C5", "#2C7A7B", "#1D4044"])
imD = axD.imshow(pmat, aspect="auto", cmap=cmap_p, vmin=0, vmax=95)
for i in range(pmat.shape[0]):
    for j in range(pmat.shape[1]):
        val = pmat[i, j]
        tc = "white" if val >= 50 else "#1A202C"
        axD.text(j, i, f"{val:.1f}%", ha="center", va="center", fontsize=8, fontweight="bold" if val >= 30 else "normal", color=tc)

axD.set_yticks(np.arange(len(pls_defs)))
axD.set_yticklabels([x[0] for x in pls_defs], fontsize=8.3)
axD.set_xticks(np.arange(len(MAJOR_KLS)))
axD.set_xticklabels([f"ST15-{k}" for k in MAJOR_KLS], fontweight="bold")
axD.set_title("D   Sublineage-Specific Plasmid Replicon Niches (PlasmidFinder)", loc="left", pad=10)
cbD = fig.colorbar(imD, ax=axD, fraction=0.04, pad=0.03)
cbD.set_label("Prevalence (%)", fontsize=8)

fig.suptitle("Divergent Antimicrobial Resistance, Virulence Plasmid Decay, and Plasmid Architecture Across Major ST15 Sublineages (n = 741 / 862)",
             fontsize=12.2, fontweight="bold", y=0.98)

fig.savefig("results/figures/Fig4_ST15_amr_virulence_plasmid_divergence.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/Fig4_ST15_amr_virulence_plasmid_divergence.pdf", bbox_inches="tight", facecolor="white")
print("Saved Fig4_ST15_amr_virulence_plasmid_divergence.{png,pdf} and table_S1_kl_sublineage_stats.tsv")
