import csv
import json
import os
from collections import Counter, defaultdict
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

s3 = json.load(open("results/summary/step3a_pangenome_summary.json", encoding="utf-8"))
curves = s3["curves"]
enr_rows = list(csv.DictReader(open("results/summary/step3a_sublineage_enriched_genes.tsv", encoding="utf-8"), delimiter="\t"))

MAJOR_KLS = ["KL24", "KL112", "KL19", "KL10"]
KL_COLORS = {
    "ALL":   "#1A202C",
    "KL24":  "#DD6B20",
    "KL112": "#2B6CB0",
    "KL19":  "#C53030",
    "KL10":  "#2F855A",
}

fig = plt.figure(figsize=(17.2, 12.6))
gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[0.92, 1.15], hspace=0.34)
gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.05, 1.05], wspace=0.26)
gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[0.88, 1.12], wspace=0.62)

# ==============================================================================
# Panel A: Pan-genome & Core-genome Rarefaction Curves (All ST15 + 4 Major Sublineages)
# ==============================================================================
axA = fig.add_subplot(gs_top[0, 0])
for key in ["ALL", "KL112", "KL24", "KL19", "KL10"]:
    if key not in curves:
        continue
    c = curves[key]
    x = np.array(c["curve_n"])
    yp = np.array(c["curve_pan_mean"])
    yc = np.array(c["curve_core_mean"])
    lbl = f"{'All ST15' if key=='ALL' else 'ST15-'+key} (n={c['n_genomes']}, γ={c['heaps_gamma']:.3f})"
    axA.plot(x, yp, color=KL_COLORS[key], lw=2.2 if key == "ALL" else 1.8, label=lbl)
    axA.plot(x, yc, color=KL_COLORS[key], lw=1.3, ls="--", alpha=0.75)

axA.set_xlabel("Number of genomes sampled")
axA.set_ylabel("Gene clusters (Panaroo strict)")
axA.set_title("A   Pan-Genome (Solid) and Core-Genome (Dashed) Accumulation Curves", loc="left", pad=10)
axA.grid(True, linestyle="--", alpha=0.28)
axA.set_axisbelow(True)
axA.legend(frameon=True, facecolor="white", framealpha=0.9, edgecolor="#E2E8F0", loc="upper left", fontsize=7.6)

# ==============================================================================
# Panel B: Core / Soft-Core / Accessory Composition & Heaps' Law Openness
# ==============================================================================
axB = fig.add_subplot(gs_top[0, 1])
x_b = np.arange(len(MAJOR_KLS))
core99 = np.array([curves[k]["strict_core_99pct"] for k in MAJOR_KLS])
soft_only = np.array([curves[k]["soft_core_95pct"] - curves[k]["strict_core_99pct"] for k in MAJOR_KLS])
acc = np.array([curves[k]["total_pan_genes"] - curves[k]["soft_core_95pct"] for k in MAJOR_KLS])
gammas = [curves[k]["heaps_gamma"] for k in MAJOR_KLS]

axB.bar(x_b, core99, width=0.52, color="#2B6CB0", edgecolor="white", label="Strict core (≥99%)")
axB.bar(x_b, soft_only, bottom=core99, width=0.52, color="#63B3ED", edgecolor="white", label="Soft core (95–99%)")
axB.bar(x_b, acc, bottom=core99 + soft_only, width=0.52, color="#CBD5E0", edgecolor="white", label="Accessory (<95%)")

for i, k in enumerate(MAJOR_KLS):
    tot = curves[k]["total_pan_genes"]
    axB.text(i, tot + 250, f"Pan={tot:,}\nγ={gammas[i]:.3f}", ha="center", va="bottom",
             fontsize=8.0, fontweight="bold", color=KL_COLORS[k])
    axB.text(i, core99[i] / 2, f"{core99[i]:,}", ha="center", va="center", color="white", fontweight="bold", fontsize=8.2)

axB.set_xticks(x_b)
axB.set_xticklabels([f"ST15-{k}\n(n={curves[k]['n_genomes']})" for k in MAJOR_KLS], fontweight="bold")
axB.set_ylabel("Number of Panaroo gene clusters")
axB.set_ylim(0, max(curves[k]["total_pan_genes"] for k in MAJOR_KLS) * 1.24)
axB.set_title("B   Pan-Genome Architecture & Openness Across Major Sublineages", loc="left", pad=10)
axB.grid(axis="y", linestyle="--", alpha=0.28)
axB.set_axisbelow(True)
axB.legend(frameon=False, loc="upper right")

# ==============================================================================
# Panel C: Sublineage-Specific Enriched Accessory Gene Counts (BH-FDR q < 0.01, Δ ≥ 30%)
#          Categorized by Functional Theme (annotated vs hypothetical)
# ==============================================================================
axC = fig.add_subplot(gs_bot[0, 0])

def func_cat(ann, gene):
    a = (ann + " " + gene).lower()
    if not ann or "hypothetical" in a:
        return "Hypothetical / uncharacterized"
    if any(w in a for w in ("capsul", "lipopolysacch", "o-antigen", "wzy", "wzx", "wzc", "gal", "mannos", "glycosyltransfer", "rfb", "kps", "cps")):
        return "Capsule / O-antigen / surface"
    if any(w in a for w in ("yersiniabactin", "aerobactin", "siderophore", "iron", "colibactin", "fimbri", "pilus", "secretion", "t6ss", "virul", "rmpa", "iuc", "ybt", "clb")):
        return "Virulence / iron / secretion"
    if any(w in a for w in ("beta-lactam", "resist", "efflux", "aminoglycoside", "tetracyclin", "chloramphenicol", "sulfonamide", "trimethoprim", "kpc", "ctx", "ndm", "oxa")):
        return "Antimicrobial resistance"
    if any(w in a for w in ("transpos", "integras", "phage", "plasmid", "conjug", "mobil", "recombinas", "resolv", "tra", "trb", "par", "rep", "is", "crispr")):
        return "Mobile elements / phage / plasmid"
    return "Metabolism / transport / regulation"

CAT_ORDER = [
    "Capsule / O-antigen / surface",
    "Virulence / iron / secretion",
    "Antimicrobial resistance",
    "Mobile elements / phage / plasmid",
    "Metabolism / transport / regulation",
    "Hypothetical / uncharacterized",
]
CAT_COLORS = {
    "Capsule / O-antigen / surface": "#C53030",
    "Virulence / iron / secretion": "#DD6B20",
    "Antimicrobial resistance": "#805AD5",
    "Mobile elements / phage / plasmid": "#2B6CB0",
    "Metabolism / transport / regulation": "#2F855A",
    "Hypothetical / uncharacterized": "#CBD5E0",
}

by_kl_cat = {k: Counter() for k in MAJOR_KLS}
for r in enr_rows:
    k = r["sublineage"]
    if k in by_kl_cat:
        by_kl_cat[k][func_cat(r.get("annotation", ""), r.get("gene", ""))] += 1

y_c = np.arange(len(MAJOR_KLS))
left_c = np.zeros(len(MAJOR_KLS))
for cat in CAT_ORDER:
    vals = np.array([by_kl_cat[k][cat] for k in MAJOR_KLS])
    axC.barh(y_c, vals, left=left_c, height=0.56, color=CAT_COLORS[cat], edgecolor="white", linewidth=0.5, label=cat)
    left_c += vals

for i, k in enumerate(MAJOR_KLS):
    tot = int(left_c[i])
    axC.text(tot + max(3, left_c.max() * 0.015), i, f"n = {tot}", va="center", ha="left", fontsize=8.4, fontweight="bold", color=KL_COLORS[k])

axC.set_yticks(y_c)
axC.set_yticklabels([f"ST15-{k}" for k in MAJOR_KLS], fontweight="bold")
axC.invert_yaxis()
axC.set_xlim(0, left_c.max() * 1.24 if left_c.max() > 0 else 10)
axC.set_xlabel("Sublineage-enriched accessory genes (Fisher BH-FDR q < 0.01, Δ ≥ 30%)")
axC.set_title("C   Functional Composition of Sublineage-Specific Accessory Genes", loc="left", pad=10)
axC.grid(axis="x", linestyle="--", alpha=0.28)
axC.set_axisbelow(True)
axC.legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.48, -0.15), fontsize=7.6)

# ==============================================================================
# Panel D: Top Annotated Sublineage-Specific Marker Genes (Top 4 named genes per KL)
# ==============================================================================
axD = fig.add_subplot(gs_bot[0, 1])

def clean_gene_symbol(raw):
    parts = []
    for p in raw.split("~~~"):
        base = p.split("_")[0]
        if base not in parts:
            parts.append(base)
    return "/".join(parts[:2])

top_markers = []
for k in MAJOR_KLS:
    sub = [r for r in enr_rows if r["sublineage"] == k and r.get("annotation", "") and "hypothetical" not in r.get("annotation", "").lower()]
    # Prefer informative non-generic annotations
    sub.sort(key=lambda r: -float(r["diff_pct"]))
    seen_ann = set()
    picked = 0
    for r in sub:
        ann = r["annotation"].split(";")[0].strip()
        gname = r["gene"]
        short = ann if len(ann) <= 28 else ann[:26].rstrip() + "…"
        key_id = short.lower()
        if key_id in seen_ann:
            continue
        seen_ann.add(key_id)
        if gname.startswith("group_"):
            lbl = f"[{k}] {short}"
        else:
            gsym = clean_gene_symbol(gname)
            lbl = f"[{k}] {gsym}: {short}"
        top_markers.append((k, lbl, float(r["in_pct"]), float(r["out_pct"]), float(r["diff_pct"])))
        picked += 1
        if picked >= 4:
            break

y_d = np.arange(len(top_markers))
for i, (k, lbl, p_in, p_out, diff) in enumerate(top_markers):
    axD.barh(i, p_in, height=0.62, color=KL_COLORS[k], alpha=0.88, edgecolor="white")
    axD.scatter([p_out], [i], color="#1A202C", s=20, zorder=4, label="Prevalence in other 3 KLs (%)" if i == 0 else None)
    axD.text(p_in + 1.5, i, f"{p_in:.0f}% vs {p_out:.0f}%", va="center", ha="left", fontsize=7.6, fontweight="bold", color="#2D3748")

axD.set_yticks(y_d)
axD.set_yticklabels([x[1] for x in top_markers], fontsize=7.7)
axD.invert_yaxis()
axD.set_xlim(0, 128)
axD.set_xticks([0, 25, 50, 75, 100])
axD.set_xlabel("Gene prevalence in target sublineage (%) vs other 3 sublineages (black dot)")
axD.set_title("D   Top Annotated Sublineage-Specific Marker Genes", loc="left", pad=10)
axD.grid(axis="x", linestyle="--", alpha=0.28)
axD.set_axisbelow(True)
axD.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.50, -0.15), fontsize=7.8)

fig.suptitle(f"Pan-Genome Dynamics and Lineage-Specific Accessory Repertoire of Global K. pneumoniae ST15 (n = {s3['n_genomes']}, {s3['n_genes_total']:,} Gene Clusters)",
             fontsize=12.2, fontweight="bold", y=0.985)

fig.savefig("results/figures/Fig3_ST15_pangenome_and_enrichment.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/Fig3_ST15_pangenome_and_enrichment.pdf", bbox_inches="tight", facecolor="white")
print("Saved Fig3_ST15_pangenome_and_enrichment.{png,pdf}")
