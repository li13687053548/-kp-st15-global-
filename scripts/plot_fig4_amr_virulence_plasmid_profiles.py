import csv
import os
import sys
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
    apply_ncomms_style, add_panel_label, style_heatmap_cells, style_colorbar, save_figure,
    INK, CHARCOAL, MUTED, CARD_BG, CARD_EC,
    KL_COLORS, CP_COLORS, CMAP_CRIMSON, CMAP_TEAL,
)

apply_ncomms_style()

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

abr_pls = load_abricate("plasmidfinder")

MAJOR_KLS = ["KL24", "KL112", "KL19", "KL10"]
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
    return "%" not in val

def is_rmpa2_trunc(val):
    if not val or val == "-":
        return False
    return "%" in val

# ==============================================================================
# Build 4-Panel Unified Editorial Figure 5
# ==============================================================================
fig = plt.figure(figsize=(13.2, 10.6))
gs = gridspec.GridSpec(
    2, 2, figure=fig,
    width_ratios=[1.0, 1.08],
    height_ratios=[0.95, 1.22],
    wspace=0.46, hspace=0.52,
)

# Panel a: AMR gene burden across the 4 major sublineages
axA = fig.add_subplot(gs[0, 0])
data_amr = [[int(r["num_resistance_genes"]) for r in by_kl[k]] for k in MAJOR_KLS]
kw_stat, kw_p = stats.kruskal(*data_amr)

bp = axA.boxplot(
    data_amr,
    positions=np.arange(len(MAJOR_KLS)),
    widths=0.48,
    patch_artist=True,
    showfliers=False,
    medianprops=dict(color=INK, lw=1.8),
    whiskerprops=dict(color=CHARCOAL, lw=1.0),
    capprops=dict(color=CHARCOAL, lw=1.0),
    boxprops=dict(edgecolor=CHARCOAL, lw=0.8),
)
for patch, k in zip(bp["boxes"], MAJOR_KLS):
    patch.set_facecolor(KL_COLORS[k])
    patch.set_alpha(0.72)

rng = np.random.default_rng(42)
for i, (vals, k) in enumerate(zip(data_amr, MAJOR_KLS)):
    jit = rng.normal(i, 0.08, size=len(vals))
    axA.scatter(jit, vals, s=7, alpha=0.22, color=KL_COLORS[k], edgecolors="none", zorder=2)
    med = np.median(vals)
    top_y = max(bp["caps"][2 * i + 1].get_ydata()[0], np.max(vals))
    axA.text(i, top_y + 1.8, f"med = {med:.0f}", ha="center", va="bottom",
             fontsize=8.6, fontweight="bold", color=KL_COLORS[k])

axA.set_xticks(np.arange(len(MAJOR_KLS)))
axA.set_xticklabels([f"ST15-{k}\n(n={len(by_kl[k])})" for k in MAJOR_KLS], fontweight="bold")
axA.set_ylabel("Acquired resistance genes\n(Kleborate v3 count)")
axA.set_ylim(-1, max(max(v) for v in data_amr) + 15)
axA.text(
    0.03, 0.94, f"Kruskal–Wallis H = {kw_stat:.1f}, P = {kw_p:.1e}",
    transform=axA.transAxes, fontsize=8.4, fontweight="bold", color=INK, va="top",
    bbox=dict(boxstyle="round,pad=0.30", fc=CARD_BG, ec=CARD_EC, lw=0.7),
)
axA.set_title("Antimicrobial resistance gene burden by sublineage", loc="left", pad=10)
add_panel_label(axA, "a", x=-0.16, y=1.05)
axA.grid(axis="y")
axA.set_axisbelow(True)

# Panel b: Carbapenemase family composition (%)
axB = fig.add_subplot(gs[0, 1])
cp_cats = ["KPC", "NDM", "OXA-48-like", "Dual/Multi", "VIM", "IMP", "None"]
x_b = np.arange(len(MAJOR_KLS))
bot_b = np.zeros(len(MAJOR_KLS))
for cat in cp_cats:
    pcts = np.array([
        100.0 * sum(1 for r in by_kl[k] if classify_cpase(r.get("Bla_Carb_acquired", "-")) == cat) / len(by_kl[k])
        for k in MAJOR_KLS
    ])
    axB.bar(x_b, pcts, bottom=bot_b, width=0.54, color=CP_COLORS[cat], edgecolor="white", linewidth=0.6, label=cat)
    for i, p in enumerate(pcts):
        if p >= 8.0:
            tc = "white" if cat not in ("None", "OXA-48-like") else INK
            axB.text(i, bot_b[i] + p / 2, f"{p:.0f}%", ha="center", va="center",
                     fontsize=8.3, fontweight="bold", color=tc)
    bot_b += pcts

for i, k in enumerate(MAJOR_KLS):
    pos = sum(1 for r in by_kl[k] if r.get("Bla_Carb_acquired", "-") != "-")
    axB.text(i, 102.2, f"CPase+ {100 * pos / len(by_kl[k]):.1f}%",
             ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=CHARCOAL)

axB.set_xticks(x_b)
axB.set_xticklabels([f"ST15-{k}\n(n={len(by_kl[k])})" for k in MAJOR_KLS], fontweight="bold")
axB.set_ylim(0, 114)
axB.set_ylabel("Proportion of isolates (%)")
axB.set_title("Carbapenemase family composition across sublineages", loc="left", pad=10)
add_panel_label(axB, "b", x=-0.14, y=1.05)
axB.legend(title="Carbapenemase family", ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.20),
           columnspacing=1.0, handlelength=1.1)

# Panel c: ICEKp allele distribution & virulence-locus truncation heatmap (%)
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

imC = axC.imshow(vmat, aspect="auto", cmap=CMAP_CRIMSON, vmin=0, vmax=70)
style_heatmap_cells(axC, len(vir_defs), len(MAJOR_KLS), lw=1.0)
for i in range(vmat.shape[0]):
    for j in range(vmat.shape[1]):
        val = vmat[i, j]
        tc = "white" if val >= 36 else INK
        axC.text(j, i, f"{val:.1f}%", ha="center", va="center", fontsize=8.3,
                 fontweight="bold" if val >= 10 else "normal", color=tc)

axC.set_yticks(np.arange(len(vir_defs)))
axC.set_yticklabels([x[0] for x in vir_defs], fontsize=8.6)
axC.set_xticks(np.arange(len(MAJOR_KLS)))
axC.set_xticklabels([f"ST15-{k}" for k in MAJOR_KLS], fontweight="bold")
axC.set_title("ICEKp allele distribution & virulence-locus truncation", loc="left", pad=10)
add_panel_label(axC, "c", x=-0.42, y=1.05)
cbC = fig.colorbar(imC, ax=axC, fraction=0.044, pad=0.03)
style_colorbar(cbC, "Prevalence (%)")

# Panel d: Sublineage-associated plasmid replicon markers (%)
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

imD = axD.imshow(pmat, aspect="auto", cmap=CMAP_TEAL, vmin=0, vmax=95)
style_heatmap_cells(axD, len(pls_defs), len(MAJOR_KLS), lw=1.0)
for i in range(pmat.shape[0]):
    for j in range(pmat.shape[1]):
        val = pmat[i, j]
        tc = "white" if val >= 48 else INK
        axD.text(j, i, f"{val:.1f}%", ha="center", va="center", fontsize=8.3,
                 fontweight="bold" if val >= 30 else "normal", color=tc)

axD.set_yticks(np.arange(len(pls_defs)))
axD.set_yticklabels([x[0] for x in pls_defs], fontsize=8.6)
axD.set_xticks(np.arange(len(MAJOR_KLS)))
axD.set_xticklabels([f"ST15-{k}" for k in MAJOR_KLS], fontweight="bold")
axD.set_title("Sublineage-associated plasmid replicon markers", loc="left", pad=10)
add_panel_label(axD, "d", x=-0.38, y=1.05)
cbD = fig.colorbar(imD, ax=axD, fraction=0.044, pad=0.03)
style_colorbar(cbD, "Prevalence (%)")

save_figure(fig, "results/figures/Fig5_ST15_amr_virulence_plasmid_divergence")
