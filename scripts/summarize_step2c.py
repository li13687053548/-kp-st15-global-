import csv
import json
import os
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

cohort = {
    r["sampleAccession"]: r
    for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")
}

summary = {}

# 1. Summarize pairwise recombination-free SNP distances within/between major KL sublineages
dist_file = "work/gubbins/st15_recomb_free_snp_dists.tsv"
if os.path.exists(dist_file):
    with open(dist_file, encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")[1:]
        kl_of = [cohort.get(s, {}).get("kaptiveK", "OTHER") for s in header]
        top_kls = {"KL112", "KL24", "KL19", "KL10"}
        within = defaultdict(list)
        between = defaultdict(list)
        for i, line in enumerate(f):
            parts = line.rstrip("\n").split("\t")
            vals = parts[1:]
            ki = kl_of[i]
            if ki not in top_kls:
                continue
            for j in range(i + 1, len(vals)):
                kj = kl_of[j]
                if kj not in top_kls:
                    continue
                d = int(vals[j])
                if ki == kj:
                    within[ki].append(d)
                else:
                    pair = f"{min(ki, kj)}_vs_{max(ki, kj)}"
                    between[pair].append(d)

    def stats(arr):
        if not arr:
            return None
        arr.sort()
        n = len(arr)
        return {
            "pairs": n,
            "min": arr[0],
            "p25": arr[n // 4],
            "median": arr[n // 2],
            "p75": arr[(3 * n) // 4],
            "max": arr[-1],
        }

    summary["recomb_free_snp_within_KL"] = {k: stats(v) for k, v in sorted(within.items())}
    summary["recomb_free_snp_between_KL"] = {k: stats(v) for k, v in sorted(between.items())}

# 2. Summarize MUMmer 1 kb sliding-window SNP density (KL19-OL2a.2 vs KL24-OL2a.1)
mummer_snps = "work/mummer/kl19_vs_kl24.snps"
if os.path.exists(mummer_snps):
    win_counts = Counter()
    total_snps = 0
    with open(mummer_snps, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if parts and parts[0].isdigit():
                pos = int(parts[0])
                win_counts[pos // 1000] += 1
                total_snps += 1
    out_win = "results/summary/step2c_mummer_KL19_vs_KL24_1kb_snps.tsv"
    max_win = max(win_counts.keys()) if win_counts else 0
    high_wins = []
    with open(out_win, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["window_kb_start", "window_kb_end", "snp_count"])
        for k in range(max_win + 1):
            c = win_counts.get(k, 0)
            w.writerow([k * 1000, (k + 1) * 1000, c])
            if c >= 10:
                high_wins.append((k, c))
    summary["mummer_KL19_vs_KL24"] = {
        "total_snps": total_snps,
        "windows_1kb_with_ge10_snps": len(high_wins),
        "top_15_dense_1kb_windows": sorted(high_wins, key=lambda x: x[1], reverse=True)[:15],
    }

# 3. Summarize Gubbins per-branch recombination stats (r/m)
gub_stats = "results/summary/step2c_gubbins_branch_stats.csv"
if os.path.exists(gub_stats):
    rm_vals = []
    total_recomb_blocks = 0
    with open(gub_stats, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t" if "\t" in open(gub_stats).readline() else ","):
            try:
                rb = int(r.get("Num of Recombination Blocks", 0))
                total_recomb_blocks += rb
                rm = float(r.get("r/m", 0))
                if rm > 0:
                    rm_vals.append(rm)
            except Exception:
                pass
    rm_vals.sort()
    summary["gubbins_recombination"] = {
        "total_recomb_blocks": total_recomb_blocks,
        "branches_with_recomb": len(rm_vals),
        "median_r_over_m": rm_vals[len(rm_vals) // 2] if rm_vals else None,
        "max_r_over_m": rm_vals[-1] if rm_vals else None,
    }

with open("results/summary/step2c_phylogeny_recomb_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)

print(json.dumps(summary, indent=2, ensure_ascii=False))
