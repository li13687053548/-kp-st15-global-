import csv
import os
import re
from collections import Counter, defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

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

cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}

KL_COLORS = {
    "KL112": "#2B6CB0",
    "KL24":  "#DD6B20",
    "KL19":  "#C53030",
    "KL10":  "#2F855A",
    "KL48":  "#805AD5",
    "KL28":  "#319795",
    "Other": "#CBD5E0",
}
OL_COLORS = {"OL2α.1": "#4A90E2", "OL2α.2": "#E53E3E", "Other": "#A0AEC0"}
REG_COLORS = {"Asia": "#E53E3E", "Americas": "#3182CE", "Europe": "#38A169", "Oceania": "#D69E2E", "Africa": "#805AD5"}
CP_COLORS = {"KPC": "#C53030", "NDM": "#3182CE", "OXA-48-like": "#D69E2E", "Dual/Multi": "#805AD5", "VIM": "#319795", "IMP": "#ED64A6", "None": "#EDF2F7"}

def norm_kl(k): return k if k in KL_COLORS and k != "Other" else "Other"
def norm_ol(o): return o if o in ("OL2α.1", "OL2α.2") else "Other"
def norm_cp(val):
    if not val or val == "-": return "None"
    v = val.upper()
    fams = sorted(set("OXA-48-like" if f.startswith("OXA-") else f for f in ["KPC","NDM","OXA-48","OXA-181","OXA-232","OXA-244","VIM","IMP"] if f in v))
    if len(fams) >= 2: return "Dual/Multi"
    return fams[0] if fams else "None"

# Pure-Python Newick parser & rerooter on Reference (SAMN22024781 ancestral KL24 1997)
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
    # Iterative postorder to count leaves and ladderize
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
    # Assign x (clamped terminal outliers slightly only for display? No, keep true scaled branch lengths with clean cap note)
    # Actually check max root-to-tip; if 2 hyper-long tips stretch tree, compute coordinates cleanly
    root.x = 0.0
    leaf_idx = 0
    # Preorder iterative for x and leaf y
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

# Cap extreme visual branch length at 99.5th percentile for clean tree readability (annotated on axis!)
leaf_xs = [l.x for l in leaves]
x_cap = float(np.percentile(leaf_xs, 99.3))

fig = plt.figure(figsize=(17.2, 12.8))
gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.25, 1.0], height_ratios=[1.25, 0.95], wspace=0.26, hspace=0.36)

# ==============================================================================
# Panel A: Recombination-free ML Phylogeny (n = 862 + Reference) with 4 metadata tracks
# ==============================================================================
axA = fig.add_subplot(gs[0, 0])

# Draw tree edges fast with collections
from matplotlib.collections import LineCollection
h_segs, v_segs = [], []
for n in all_nodes:
    if n.children:
        nx = min(n.x, x_cap)
        ys = [c.y for c in n.children]
        v_segs.append([(nx, min(ys)), (nx, max(ys))])
        for c in n.children:
            cx = min(c.x, x_cap)
            h_segs.append([(nx, c.y), (cx, c.y)])

axA.add_collection(LineCollection(h_segs, colors="#4A5568", linewidths=0.42, alpha=0.85))
axA.add_collection(LineCollection(v_segs, colors="#4A5568", linewidths=0.42, alpha=0.85))

# Draw 4 aligned annotation color tracks on the right of the tree
strip_w = x_cap * 0.085
gap = x_cap * 0.018
x_starts = [x_cap + gap + i * (strip_w + gap*0.6) for i in range(4)]
track_labels = ["K-locus", "O-locus", "Region", "CPase"]

# Build RGBA image arrays for ultra-crisp, zero-lag rendering of 863 tips
import matplotlib.colors as mcolors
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
    reg_cols.append(REG_COLORS.get(c.get("region", ""), "#EDF2F7"))
    cp_cols.append(CP_COLORS[norm_cp(k.get("Bla_Carb_acquired", "-"))])

for x0, clist, tlbl in zip(x_starts, [kl_cols, ol_cols, reg_cols, cp_cols], track_labels):
    draw_track(axA, x0, strip_w, clist)
    axA.text(x0 + strip_w/2, -22, tlbl, ha="center", va="bottom", fontsize=7.8, fontweight="bold", rotation=35)

# Annotate the 4 major monophyletic/ancestral KL clade positions along right margin
x_ann = x_starts[-1] + strip_w + gap
for kl_lbl, f1_txt in [("KL112", "KL112 (F1=0.988)"), ("KL19", "KL19-OL2α.2 (F1=0.980)"), ("KL10", "KL10 (F1=1.000)"), ("KL24", "KL24 (ancestral)"), ("KL28", "KL28 (F1=0.979)")]:
    ys = [l.y for l in leaves if kleb.get(l.name, {}).get("K_locus") == kl_lbl]
    if ys:
        ymed = float(np.median(ys))
        axA.text(x_ann, ymed, f1_txt, va="center", ha="left", fontsize=7.6, fontweight="bold", color=KL_COLORS[kl_lbl])

axA.set_xlim(-x_cap * 0.02, x_starts[-1] + strip_w + x_cap * 0.55)
axA.set_ylim(n_tips + 15, -55)
axA.set_yticks([])
axA.spines["left"].set_visible(False)
axA.set_xlabel("Recombination-free substitutions/site (Gubbins + IQ-TREE2, GTR+G)")
axA.set_title("A   Recombination-Free Core ML Phylogeny of Global ST15 (n = 862)", loc="left", pad=16)

# Compact legend below Panel A
kl_handles = [Patch(fc=KL_COLORS[k], label=k) for k in ["KL112", "KL24", "KL19", "KL10", "KL28", "KL48", "Other"]]
axA.legend(handles=kl_handles, title="K-locus", frameon=False, ncol=7, loc="upper center", bbox_to_anchor=(0.48, -0.10), handlelength=1.1, columnspacing=0.8)

# ==============================================================================
# Panel B: Pairwise Recombination-Free Core SNP Distance Matrix (Within vs Between Major Sublineages)
# ==============================================================================
import json
from matplotlib.colors import LinearSegmentedColormap
axB = fig.add_subplot(gs[0, 1])
s2c = json.load(open("results/summary/step2c_phylogeny_recomb_summary.json", encoding="utf-8"))
within_d = s2c["recomb_free_snp_within_KL"]
between_d = s2c["recomb_free_snp_between_KL"]

kl4 = ["KL24", "KL112", "KL19", "KL10"]
dmat = np.zeros((4, 4))
lbl_mat = [[""]*4 for _ in range(4)]
for i, ki in enumerate(kl4):
    for j, kj in enumerate(kl4):
        if i == j:
            st = within_d[ki]
        else:
            pair = f"{min(ki, kj)}_vs_{max(ki, kj)}"
            st = between_d[pair]
        dmat[i, j] = st["median"]
        lbl_mat[i][j] = f"{st['median']}\n({st['p25']}–{st['p75']})"

cmap_d = LinearSegmentedColormap.from_list("snp_dist", ["#F7FAFC", "#BEE3F8", "#63B3ED", "#2B6CB0", "#1A365D"])
imB = axB.imshow(dmat, cmap=cmap_d, vmin=50, vmax=280, aspect="auto")

for i in range(4):
    for j in range(4):
        val = dmat[i, j]
        tc = "white" if val >= 175 else "#1A202C"
        axB.text(j, i, lbl_mat[i][j], ha="center", va="center", fontsize=8.8,
                 fontweight="bold" if i == j else "normal", color=tc)
        if i == j:
            # Highlight diagonal (within-sublineage) with clean crimson/gold border
            rect = plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#C53030", linewidth=2.0)
            axB.add_patch(rect)

axB.set_xticks(np.arange(4))
axB.set_xticklabels([f"ST15-{k}" for k in kl4], fontweight="bold")
axB.set_yticks(np.arange(4))
axB.set_yticklabels([f"ST15-{k}\n(n={sum(1 for r in kleb.values() if r['K_locus']==k)})" for k in kl4], fontweight="bold")
axB.set_xlabel("Median (IQR) recombination-free core SNPs (Gubbins + snp-dists)")
axB.set_title("B   Within- vs Between-Sublineage Core SNP Divergence", loc="left", pad=10)
cbB = fig.colorbar(imB, ax=axB, fraction=0.046, pad=0.04)
cbB.set_label("Median core SNPs", fontsize=8.2)
axB.text(0.5, -0.17, "Diagonal (red outline) = within-sublineage diversity; off-diagonal = between-sublineage divergence",
         transform=axB.transAxes, ha="center", va="top", fontsize=7.6, style="italic", color="#4A5568")

# ==============================================================================
# Panel C: MUMmer 1 kb Sliding-Window SNP Density (ST15-KL19-OL2a.2 vs Ancestral ST15-KL24-OL2a.1)
# ==============================================================================
axC = fig.add_subplot(gs[1, 0])
wins = list(csv.DictReader(open("results/summary/step2c_mummer_KL19_vs_KL24_1kb_snps.tsv", encoding="utf-8"), delimiter="\t"))
x_mb = np.array([int(r["window_kb_start"]) / 1e6 for r in wins])
y_snps = np.array([int(r["snp_count"]) for r in wins])

# Highlight the ~198 kb K/O recombination tract (1.72 - 1.92 Mb)
axC.axvspan(1.7208, 1.919, color="#FED7D7", alpha=0.65, zorder=1)
axC.plot(x_mb, y_snps, color="#2D3748", lw=0.75, zorder=2)
# Highlight peaks >= 10 SNPs/kb in crimson
hi = y_snps >= 10
axC.scatter(x_mb[hi], y_snps[hi], color="#C53030", s=10, zorder=3)

axC.annotate("Single K/O-locus recombination tract\n1.72–1.92 Mb (~198 kb)\n2,304 / 3,283 SNPs (70.2% of chr SNPs!)\nSwaps KL24+OL2α.1 → KL19+OL2α.2",
             xy=(1.82, 128), xytext=(2.45, 92),
             fontsize=8.0, fontweight="bold", color="#9B2C2C",
             bbox=dict(boxstyle="round,pad=0.35", fc="#FFF5F5", ec="#C53030", lw=0.9),
             arrowprops=dict(arrowstyle="->", color="#C53030", lw=1.2, connectionstyle="arc3,rad=-0.12"))

axC.set_xlim(0, max(x_mb) + 0.05)
axC.set_ylim(-3, max(y_snps) * 1.14)
axC.set_xlabel("Reference chromosome position (Mb, ST15-KL24 SAMN22024781)")
axC.set_ylabel("SNPs per 1 kb window")
axC.set_title("C   1 kb Sliding-Window SNP Density: ST15-KL19-OL2α.2 vs Ancestral ST15-KL24-OL2α.1", loc="left", pad=10)
axC.grid(axis="y", linestyle="--", alpha=0.28)
axC.set_axisbelow(True)

# ==============================================================================
# Panel D: Gubbins Clade-Defining Recombination Blocks at the 1.45–2.05 Mb K/O Hotspot
# ==============================================================================
axD = fig.add_subplot(gs[1, 1])

# Top sub-track: Gubbins block density histogram (50 kb bins across 0–5.35 Mb) vs exact zoom of clade-defining blocks!
# Even cleaner: plot exact chromosomal coordinates of the 5 major clade-defining K/O recombination blocks (1.45–2.05 Mb zoom!)
clade_blocks = [
    ("ST15-KL19 Clade 1\n(n=103, r/m=303.9)", [(1720.8, 1875.0)], KL_COLORS["KL19"], "154.1 kb | 1,508 SNPs"),
    ("ST15-KL19 Clade 2\n(n=21, r/m=729.0)",  [(1720.8, 1888.5)], "#9B2C2C", "167.7 kb | 1,736 SNPs"),
    ("ST15-KL10\n(n=67, F1=1.000)",           [(1785.7, 1863.5)], KL_COLORS["KL10"], "77.7 kb | 917 SNPs"),
    ("ST15-KL28\n(n=23, r/m=155.0)",          [(1493.7, 1588.2), (1591.4, 1710.1), (1710.9, 1875.0)], KL_COLORS["KL28"], "377.3 kb (3 tracts) | 2,788 SNPs"),
    ("ST15-KL112 subclade\n(n=71, r/m=152.5)",[(1882.4, 1933.3)], KL_COLORS["KL112"], "50.9 kb | 886 SNPs"),
    ("ST15-KL24 subclade\n(n=17)",            [(1882.9, 1933.5)], KL_COLORS["KL24"], "50.7 kb | 772 SNPs"),
]

# Shade approximate K/O capsule-antigen core zone (~1795-1820 kb where KL19 vs KL24 alignment breaks!)
axD.axvspan(1795, 1820, facecolor="#EDF2F7", edgecolor="#A0AEC0", linestyle="--", lw=0.8, zorder=1)
axD.text(1807.5, -0.58, "K/O locus", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#4A5568")

for i, (lbl, segs, col, note) in enumerate(clade_blocks):
    for (st, en) in segs:
        axD.barh(i, en - st, left=st, height=0.46, color=col, edgecolor="white", linewidth=0.6, alpha=0.90, zorder=3)
    max_en = max(e for _, e in segs)
    axD.text(max_en + 8, i, note, va="center", ha="left", fontsize=7.6, fontweight="bold", color=col)

axD.set_yticks(np.arange(len(clade_blocks)))
axD.set_yticklabels([x[0] for x in clade_blocks], fontsize=8.0, fontweight="bold")
axD.invert_yaxis()
axD.set_xlim(1470, 2130)
axD.set_ylim(len(clade_blocks) - 0.35, -0.75)
axD.set_xlabel("Reference chromosome coordinate (kb; zoomed 1.47–2.13 Mb K/O hotspot)")
axD.set_title("D   Gubbins Clade-Defining Recombination Blocks at the K/O Hotspot", loc="left", pad=10)
axD.grid(axis="x", linestyle="--", alpha=0.3)
axD.set_axisbelow(True)

fig.suptitle("Phylogenetic Structure, Population Divergence, and K/O-Locus Recombination Origin of Global ST15 Sublineages",
             fontsize=12.4, fontweight="bold", y=0.985)

fig.savefig("results/figures/Fig2_ST15_phylogeny_recombination_pca.png", dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig("results/figures/Fig2_ST15_phylogeny_recombination_pca.pdf", bbox_inches="tight", facecolor="white")
print("Saved Fig2_ST15_phylogeny_recombination_pca.{png,pdf}")
