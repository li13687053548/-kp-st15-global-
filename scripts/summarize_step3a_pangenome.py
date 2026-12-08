import csv
import json
import os
import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

rtab_path = "work/panaroo/out/gene_presence_absence.Rtab"
gpa_csv = "work/panaroo/out/gene_presence_absence.csv"
k_path = "results/summary/step2b_kleborate_unified.tsv"

# Load KL mapping (from unified Kleborate v3)
kl_map = {r["strain"]: r["K_locus"] for r in csv.DictReader(open(k_path, encoding="utf-8"), delimiter="\t")}

# Load gene annotation descriptions from Panaroo CSV
gene_desc = {}
with open(gpa_csv, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        gene_desc[r["Gene"]] = r.get("Annotation", "")

# Load presence/absence binary matrix (genes x genomes)
with open(rtab_path, encoding="utf-8") as f:
    samples = f.readline().rstrip("\n").split("\t")[1:]
    genes = []
    mat_rows = []
    for line in f:
        parts = line.rstrip("\n").split("\t")
        genes.append(parts[0])
        mat_rows.append([int(x) for x in parts[1:]])

M = np.array(mat_rows, dtype=np.uint8)  # shape: (n_genes, n_samples)
n_genes, n_samples = M.shape
print(f"[summarize_step3a] Loaded Panaroo matrix: {n_genes} genes x {n_samples} genomes")

# 1. Rarefaction / Pan-genome & Core-genome accumulation curves (overall + 4 major KL sublineages)
MAJOR_KLS = ["KL24", "KL112", "KL19", "KL10"]
rng = np.random.default_rng(42)

def rarefaction_curve(sub_M, n_perm=20):
    ng, ns = sub_M.shape
    step_pts = sorted(set(list(range(1, min(ns, 20) + 1)) + list(np.linspace(1, ns, min(ns, 40), dtype=int))))
    pan_means, core_means = [], []
    # Compute full cumulative over permutations
    pan_acc = np.zeros((n_perm, len(step_pts)))
    core_acc = np.zeros((n_perm, len(step_pts)))
    for p in range(n_perm):
        perm = rng.permutation(ns)
        S = sub_M[:, perm]
        csum = np.cumsum(S, axis=1)
        for idx, k in enumerate(step_pts):
            col = csum[:, k - 1]
            pan_acc[p, idx] = np.sum(col > 0)
            core_acc[p, idx] = np.sum(col >= int(np.ceil(0.99 * k)))
    # Fit Heaps' law P(n) = kappa * n^gamma on step_pts >= 5
    pts_arr = np.array(step_pts, dtype=float)
    pm = pan_acc.mean(axis=0)
    cm = core_acc.mean(axis=0)
    mask = pts_arr >= 5
    gamma = float(np.polyfit(np.log(pts_arr[mask]), np.log(pm[mask]), 1)[0]) if mask.sum() >= 3 else None
    return {
        "n_genomes": int(ns),
        "total_pan_genes": int(np.sum(sub_M.sum(axis=1) > 0)),
        "strict_core_99pct": int(np.sum(sub_M.sum(axis=1) >= 0.99 * ns)),
        "soft_core_95pct": int(np.sum(sub_M.sum(axis=1) >= 0.95 * ns)),
        "heaps_gamma": round(gamma, 4) if gamma is not None else None,
        "curve_n": [int(x) for x in step_pts],
        "curve_pan_mean": [round(float(x), 1) for x in pm],
        "curve_core_mean": [round(float(x), 1) for x in cm],
    }

curves = {"ALL": rarefaction_curve(M, n_perm=15)}
for kl in MAJOR_KLS:
    idxs = [i for i, s in enumerate(samples) if kl_map.get(s) == kl]
    if len(idxs) >= 10:
        curves[kl] = rarefaction_curve(M[:, idxs], n_perm=20)

# 2. Sublineage-specific accessory gene enrichment (each KL vs other 3 major KLs; Fisher + BH-FDR)
major_idxs = [i for i, s in enumerate(samples) if kl_map.get(s) in MAJOR_KLS]
enriched_rows = []
for kl in MAJOR_KLS:
    in_idx = [i for i in major_idxs if kl_map.get(samples[i]) == kl]
    out_idx = [i for i in major_idxs if kl_map.get(samples[i]) != kl]
    n_in, n_out = len(in_idx), len(out_idx)
    c_in = M[:, in_idx].sum(axis=1)
    c_out = M[:, out_idx].sum(axis=1)
    p_in = c_in / n_in
    p_out = c_out / n_out

    # Pre-filter candidate genes with >= 30% prevalence difference (fast & biologically meaningful)
    cand = np.where((p_in - p_out) >= 0.30)[0]
    pvals = []
    recs = []
    for gi in cand:
        a, b = int(c_in[gi]), int(n_in - c_in[gi])
        c, d = int(c_out[gi]), int(n_out - c_out[gi])
        _, pv = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        pvals.append(pv)
        recs.append((genes[gi], a, n_in, p_in[gi], c, n_out, p_out[gi], pv, gene_desc.get(genes[gi], "")))

    # BH-FDR across all genes tested for this KL (conservative denominator = total variable genes)
    m_tests = int(np.sum((M[:, major_idxs].sum(axis=1) > 0) & (M[:, major_idxs].sum(axis=1) < len(major_idxs))))
    order = np.argsort(pvals)
    qvals = np.ones(len(pvals))
    prev = 1.0
    for r_idx in range(len(pvals) - 1, -1, -1):
        idx = order[r_idx]
        q = min(prev, pvals[idx] * max(1, m_tests) / (r_idx + 1))
        qvals[idx] = q
        prev = q
    for rec, qv in zip(recs, qvals):
        if qv < 0.01:
            enriched_rows.append({
                "sublineage": kl,
                "gene": rec[0],
                "in_count": f"{rec[1]}/{rec[2]}",
                "in_pct": round(100.0 * rec[3], 1),
                "out_count": f"{rec[4]}/{rec[5]}",
                "out_pct": round(100.0 * rec[6], 1),
                "diff_pct": round(100.0 * (rec[3] - rec[6]), 1),
                "p_value": f"{rec[7]:.2e}",
                "q_value_BH": f"{qv:.2e}",
                "annotation": rec[8],
            })

enriched_rows.sort(key=lambda x: (x["sublineage"], -x["diff_pct"]))
out_enr = "results/summary/step3a_sublineage_enriched_genes.tsv"
if enriched_rows:
    with open(out_enr, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(enriched_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(enriched_rows)

summary = {
    "n_genes_total": int(n_genes),
    "n_genomes": int(n_samples),
    "curves": curves,
    "enriched_gene_counts_q001_diff30pct": {
        kl: sum(1 for r in enriched_rows if r["sublineage"] == kl) for kl in MAJOR_KLS
    },
}
with open("results/summary/step3a_pangenome_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)

print("[summarize_step3a] Summary:", json.dumps({k: v for k, v in summary.items() if k != "curves"}, indent=2))
for k, v in curves.items():
    print(f"  [{k:5s}] N={v['n_genomes']:3d} | pan={v['total_pan_genes']:5d} | core99={v['strict_core_99pct']:4d} | core95={v['soft_core_95pct']:4d} | Heaps_gamma={v['heaps_gamma']}")
