import csv
import json
import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style_ncomms import (
    apply_ncomms_style, add_panel_label, style_heatmap_cells, style_colorbar, save_figure,
    KL_COLORS, OL_COLORS, REG_COLORS, CP_COLORS, CMAP_BLUE, INK, CHARCOAL, MUTED
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("results/figures", exist_ok=True)
apply_ncomms_style()

cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}

def norm_kl(k): return k if k in KL_COLORS and k not in ("Other", "ALL") else "Other"
def norm_ol(o): return o if o in ("OL2α.1", "OL2α.2") else "Other"
def norm_cp(val):
    if not val or val == "-": return "None"
    v = val.upper()
    fams = sorted(set("OXA-48-like" if f.startswith("OXA-") else f for f in ["KPC","NDM","OXA-48","OXA-181","OXA-232","OXA-244","VIM","IMP"] if f in v))
    if len(fams) >= 2: return "Dual/Multi"
    return fams[0] if fams else "None"

class Node:
    __slots__ = ("name", "length", "children", "parent", "x", "y", "n_leaves")
    def __init__(self, name="", length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None
        self.x = 0.0
        self.y = 0.0
        self.n_leaves = 0

def parse_newick(s):
    s = s.strip()
    if s.endswith(";"): s = s[:-1]
    tokens = re.findall(r"\(|\)|,|[^(),]+", s)
    root = Node()
    curr = root
    for tok in tokens:
        if tok == "(":
            ch = Node(); ch.parent = curr; curr.children.append(ch); curr = ch
        elif tok == ",":
            curr = curr.parent
            ch = Node(); ch.parent = curr; curr.children.append(ch); curr = ch
        elif tok == ")":
            curr = curr.parent
        else:
            if ":" in tok:
                nm, ln = tok.split(":", 1)
                curr.name = nm.strip()
                try: curr.length = float(ln)
                except: curr.length = 0.0
            else:
                curr.name = tok.strip()
    return root

def ladderize_and_layout(root):
    stack = [root]
    order = []
    while stack:
        n = stack.pop()
        order.append(n)
        for ch in n.children:
            stack.append(ch)
    for n in reversed(order):
        if not n.children:
            n.n_leaves = 1
        else:
            n.children.sort(key=lambda c: c.n_leaves, reverse=True)
            n.n_leaves = sum(c.n_leaves for c in n.children)
    root.x = 0.0
    leaf_idx = 0
    leaves = []
    stack = [root]
    while stack:
        n = stack.pop()
        if not n.children:
            n.y = leaf_idx
            leaf_idx += 1
            leaves.append(n)
        else:
            for ch in reversed(n.children):
                ch.x = n.x + max(0.0, ch.length)
                stack.append(ch)
    for n in reversed(order):
        if n.children:
            n.y = 0.5 * (n.children[0].y + n.children[-1].y)
    return order, leaves

nwk = open("results/summary/step2c_st15_ml_recomb_free.nwk", encoding="utf-8").read()
root = parse_newick(nwk)
all_nodes, leaves = ladderize_and_layout(root)
n_tips = len(leaves)
leaf_xs = [l.x for l in leaves]
x_cap = float(np.percentile(leaf_xs, 99.3))

fig = plt.figure(figsize=(13.2, 10.1))
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.22, 1.0], height_ratios=[1.22, 0.92], wspace=0.30, hspace=0.38)

# Panel a: Recombination-free ML Phylogeny (n = 862 + Reference) with 4 color tracks
axA = fig.add_subplot(gs[0, 0])
h_segs, v_segs = [], []
for n in all_nodes:
    if n.children:
        nx = min(n.x, x_cap)
        ys = [c.y for c in n.children]
        v_segs.append([(nx, min(ys)), (nx, max(ys))])
        for c in n.children:
            cx = min(c.x, x_cap)
            h_segs.append([(nx, c.y), (cx, c.y)])

axA.add_collection(LineCollection(h_segs, colors="#475569", linewidths=0.40, alpha=0.85))
axA.add_collection(LineCollection(v_segs, colors="#475569", linewidths=0.40, alpha=0.85))

strip_w = x_cap * 0.088
gap = x_cap * 0.018
x_starts = [x_cap + gap + i * (strip_w + gap * 0.65) for i in range(4)]
track_labels = ["K-locus", "O-locus", "Region", "CPase"]

def draw_track(ax, x0, width, color_list):
    rgba = np.array([mcolors.to_rgba(c) for c in color_list]).reshape(-1, 1, 4)
    ax.imshow(rgba, aspect="auto", interpolation="nearest", extent=[x0, x0 + width, n_tips - 0.5, -0.5])

kl_cols, ol_cols, reg_cols, cp_cols = [], [], [], []
for l in leaves:
    sid = l.name
    k = kleb.get(sid, {})
    c = cohort.get(sid, {})
    kl_cols.append(KL_COLORS[norm_kl(k.get("K_locus", "Other"))])
    ol_cols.append(OL_COLORS[norm_ol(k.get("O_locus", "Other"))])
    reg_cols.append(REG_COLORS.get(c.get("region", ""), "#F1F5F9"))
    cp_cols.append(CP_COLORS[norm_cp(k.get("Bla_Carb_acquired", "-"))])

for x0, clist, tlbl in zip(x_starts, [kl_cols, ol_cols, reg_cols, cp_cols], track_labels):
    draw_track(axA, x0, strip_w, clist)
    axA.text(x0 + strip_w / 2, -20, tlbl, ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=CHARCOAL, rotation=38)

x_ann = x_starts[-1] + strip_w + gap
for kl_lbl, f1_txt in [
    ("KL112", "KL112 (F1 = 0.988)"),
    ("KL19",  "KL19-OL2α.2 (F1 = 0.980)"),
    ("KL10",  "KL10 (F1 = 1.000)"),
    ("KL24",  "KL24 (basal, paraphyletic)"),
    ("KL28",  "KL28 (F1 = 0.979)"),
]:
    ys = [l.y for l in leaves if kleb.get(l.name, {}).get("K_locus") == kl_lbl]
    if ys:
        axA.text(x_ann, float(np.median(ys)), f1_txt, va="center", ha="left",
                 fontsize=7.8, fontweight="bold", color=KL_COLORS[kl_lbl])

axA.set_xlim(-x_cap * 0.02, x_starts[-1] + strip_w + x_cap * 0.72)
axA.set_ylim(n_tips + 14, -65)
axA.set_yticks([])
axA.spines["left"].set_visible(False)
axA.set_xlabel("Substitutions / polymorphic site (IQ-TREE 3.1.4 GTR+G; 99.3rd pct cap)")
axA.set_title("Recombination-free core ML phylogeny of ST15 (n = 862)", loc="left", pad=14)
add_panel_label(axA, "a", x=-0.06, y=1.05)

# Place compact vertical legends in 100% branch-free zones:
# Far-left single column (K-locus, O-locus, Region; stays well left of x=0.006 & above basal trunk)
# plus CPase in the wide open right-hand pocket directly beside the CPase track (between KL112 & KL24)
kl_handles = [Patch(fc=KL_COLORS[k], label=k) for k in ["KL112", "KL24", "KL19", "KL10", "KL28", "KL48", "Other"]]
ol_handles = [Patch(fc=OL_COLORS[k], label=k) for k in ["OL2α.1", "OL2α.2", "Other"]]
reg_handles = [Patch(fc=REG_COLORS[k], label=k) for k in ["Asia", "Americas", "Europe", "Oceania", "Africa"]]
cp_handles = [Patch(fc=CP_COLORS[k], edgecolor="#94A3B8" if k == "None" else "none", label=k) for k in ["KPC", "NDM", "OXA-48-like", "Dual/Multi", "VIM", "IMP", "None"]]

leg_kw = dict(frameon=False, handlelength=0.90, handletextpad=0.40, labelspacing=0.20,
              fontsize=7.2, title_fontsize=7.5, borderpad=0.15, alignment="left")
leg1 = axA.legend(handles=kl_handles, title="K-locus", ncol=1, loc="upper left", bbox_to_anchor=(-0.02, 0.97), **leg_kw)
leg1.get_title().set_fontweight("bold")
axA.add_artist(leg1)

leg2 = axA.legend(handles=ol_handles, title="O-locus", ncol=1, loc="upper left", bbox_to_anchor=(-0.02, 0.65), **leg_kw)
leg2.get_title().set_fontweight("bold")
axA.add_artist(leg2)

leg3 = axA.legend(handles=reg_handles, title="Region", ncol=1, loc="upper left", bbox_to_anchor=(-0.02, 0.46), **leg_kw)
leg3.get_title().set_fontweight("bold")
axA.add_artist(leg3)

leg4 = axA.legend(handles=cp_handles, title="CPase", ncol=2, loc="upper left",
                  bbox_to_anchor=(0.67, 0.74), columnspacing=0.65, **leg_kw)
leg4.get_title().set_fontweight("bold")

# Panel b: Pairwise Recombination-Free Core SNP Distance Matrix
axB = fig.add_subplot(gs[0, 1])
s2c = json.load(open("results/summary/step2c_phylogeny_recomb_summary.json", encoding="utf-8"))
within_d = s2c["recomb_free_snp_within_KL"]
between_d = s2c["recomb_free_snp_between_KL"]

kl4 = ["KL24", "KL112", "KL19", "KL10"]
dmat = np.zeros((4, 4))
lbl_mat = [[""] * 4 for _ in range(4)]
for i, ki in enumerate(kl4):
    for j, kj in enumerate(kl4):
        st = within_d[ki] if i == j else between_d[f"{min(ki, kj)}_vs_{max(ki, kj)}"]
        dmat[i, j] = st["median"]
        lbl_mat[i][j] = f"{st['median']}\n({st['p25']}–{st['p75']})"

imB = axB.imshow(dmat, cmap=CMAP_BLUE, vmin=50, vmax=280, aspect="auto")
style_heatmap_cells(axB, 4, 4, color="white", lw=1.2)

for i in range(4):
    for j in range(4):
        val = dmat[i, j]
        tc = "white" if val >= 175 else INK
        axB.text(j, i, lbl_mat[i][j], ha="center", va="center", fontsize=9.0,
                 fontweight="bold" if i == j else "normal", color=tc)
        if i == j:
            axB.add_patch(plt.Rectangle((j - 0.49, i - 0.49), 0.98, 0.98, fill=False, edgecolor=KL_COLORS["KL19"], linewidth=2.0, zorder=4))

axB.set_xticks(np.arange(4))
axB.set_xticklabels([f"ST15-{k}" for k in kl4], fontweight="bold")
axB.set_yticks(np.arange(4))
axB.set_yticklabels([f"ST15-{k}\n(n={sum(1 for r in kleb.values() if r['K_locus']==k)})" for k in kl4], fontweight="bold")
axB.set_xlabel("Median (IQR) recombination-free core SNPs")
axB.set_title("Within- vs between-sublineage core SNP divergence", loc="left", pad=10)
add_panel_label(axB, "b", x=-0.18, y=1.05)
cbB = fig.colorbar(imB, ax=axB, fraction=0.045, pad=0.04)
style_colorbar(cbB, "Median core SNPs")
axB.text(0.5, -0.155, "Red outline = within-sublineage diversity; off-diagonal = between-sublineage",
         transform=axB.transAxes, ha="center", va="top", fontsize=7.6, style="italic", color=MUTED)

# Panel c: MUMmer 1 kb Sliding-Window SNP Density
axC = fig.add_subplot(gs[1, 0])
wins = list(csv.DictReader(open("results/summary/step2c_mummer_KL19_vs_KL24_1kb_snps.tsv", encoding="utf-8"), delimiter="\t"))
x_mb = np.array([int(r["window_kb_start"]) / 1e6 for r in wins])
y_snps = np.array([int(r["snp_count"]) for r in wins])

axC.axvspan(1.7208, 1.919, color="#FEE2E2", alpha=0.75, zorder=1)
axC.plot(x_mb, y_snps, color=CHARCOAL, lw=0.72, zorder=2)
hi = y_snps >= 10
axC.scatter(x_mb[hi], y_snps[hi], color=KL_COLORS["KL19"], s=9, zorder=3)

axC.annotate("K/O-locus recombination tract\n1.72–1.92 Mb (~198 kb)\n2,304 / 3,283 SNPs (70.2%)\nKL24+OL2α.1 vs KL19+OL2α.2",
             xy=(1.82, 128), xytext=(2.48, 86),
             fontsize=8.2, fontweight="bold", color="#7F1D1D",
             bbox=dict(boxstyle="round,pad=0.35", fc="#FEF2F2", ec=KL_COLORS["KL19"], lw=0.8),
             arrowprops=dict(arrowstyle="->", color=KL_COLORS["KL19"], lw=1.1, connectionstyle="arc3,rad=-0.12"))

axC.set_xlim(0, max(x_mb) + 0.05)
axC.set_ylim(-3, max(y_snps) * 1.14)
axC.set_xlabel("Reference chromosome position (Mb, SAMN22024781)")
axC.set_ylabel("SNPs per 1 kb window")
axC.set_title("1 kb SNP density: ST15-KL19-OL2α.2 vs ST15-KL24-OL2α.1", loc="left", pad=8)
add_panel_label(axC, "c", x=-0.12, y=1.05)
axC.grid(axis="y")
axC.set_axisbelow(True)

# Panel d: Gubbins Clade-Associated Recombination Blocks at the K/O Hotspot
axD = fig.add_subplot(gs[1, 1])
clade_blocks = [
    ("ST15-KL19 Clade 1\n(n=103, r/m=303.9)", [(1720.8, 1875.0)], KL_COLORS["KL19"], "154.1 kb | 1,508 SNPs"),
    ("ST15-KL19 Clade 2\n(n=21, r/m=729.0)",  [(1720.8, 1888.5)], "#7F1D1D", "167.7 kb | 1,736 SNPs"),
    ("ST15-KL10\n(n=67, F1=1.000)",           [(1785.7, 1863.5)], KL_COLORS["KL10"], "77.7 kb | 917 SNPs"),
    ("ST15-KL28\n(n=23, r/m=155.0)",          [(1493.7, 1588.2), (1591.4, 1710.1), (1710.9, 1875.0)], KL_COLORS["KL28"], "377.3 kb (3 tracts) | 2,788 SNPs"),
    ("ST15-KL112 subclade\n(n=71, r/m=152.5)",[(1882.4, 1933.3)], KL_COLORS["KL112"], "50.9 kb | 886 SNPs"),
    ("ST15-KL24 subclade\n(n=17)",            [(1882.9, 1933.5)], KL_COLORS["KL24"], "50.7 kb | 772 SNPs"),
]

axD.axvspan(1795, 1820, facecolor="#F1F5F9", edgecolor="#94A3B8", linestyle="--", lw=0.8, zorder=1)
axD.text(1807.5, -0.78, "K/O locus", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=MUTED,
         bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))

for i, (lbl, segs, col, note) in enumerate(clade_blocks):
    for (st, en) in segs:
        axD.barh(i, en - st, left=st, height=0.46, color=col, edgecolor="white", linewidth=0.6, alpha=0.92, zorder=3)
    max_en = max(e for _, e in segs)
    axD.text(max_en + 8, i, note, va="center", ha="left", fontsize=7.9, fontweight="bold", color=col)

axD.set_yticks(np.arange(len(clade_blocks)))
axD.set_yticklabels([x[0] for x in clade_blocks], fontsize=8.1, fontweight="bold")
axD.invert_yaxis()
axD.set_xlim(1470, 2210)
axD.set_ylim(len(clade_blocks) - 0.35, -0.82)
axD.set_xlabel("Reference coordinate (kb, SAMN22024781)")
axD.set_title("Gubbins recombination blocks at the K/O hotspot", loc="left", pad=8)
add_panel_label(axD, "d", x=-0.22, y=1.05)
axD.grid(axis="x")
axD.set_axisbelow(True)

save_figure(fig, "results/figures/Fig2_ST15_phylogeny_recombination_pca")
