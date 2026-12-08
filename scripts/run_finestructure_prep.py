import csv
import gzip
import json
import os
import random
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("work/finestructure", exist_ok=True)
os.makedirs("results/summary", exist_ok=True)

# 1. Select a balanced, geographically & temporally representative panel (~240 genomes)
#    preserving 100% of KL19-Clade2 (21) and covering all major clades cleanly for ChromoPainter/fineSTRUCTURE!
cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}
kl19_clade = {r["sampleAccession"]: r["kl19_clade"] for r in csv.DictReader(open("results/summary/step2c_kl19_clade_assignments.tsv", encoding="utf-8"), delimiter="\t")}

# Also perform the strict-ST15 sensitivity check (excluding the 5 non-exact ST15 rows)
strict_st15 = [r for r in kleb.values() if r["ST"] == "ST15"]
non_exact = [r for r in kleb.values() if r["ST"] != "ST15"]
sens = {
    "total_862": len(kleb),
    "strict_ST15_exact": len(strict_st15),
    "non_exact_ST15_count": len(non_exact),
    "non_exact_ST15_list": [{"strain": r["strain"], "ST": r["ST"], "K_locus": r["K_locus"], "O_locus": r["O_locus"]} for r in non_exact],
    "strict_ST15_KL_counts": dict(Counter(r["K_locus"] for r in strict_st15).most_common(10)),
    "strict_ST15_KL19_OL2a2_pct": round(100.0 * sum(1 for r in strict_st15 if r["K_locus"]=="KL19" and r["O_locus"]=="OL2α.2") / max(1, sum(1 for r in strict_st15 if r["K_locus"]=="KL19")), 2),
    "strict_ST15_KL10_convergent_pct": round(100.0 * sum(1 for r in strict_st15 if r["K_locus"]=="KL10" and r["Bla_Carb_acquired"]!="-" and r["Aerobactin"]!="-") / max(1, sum(1 for r in strict_st15 if r["K_locus"]=="KL10")), 2),
}
with open("results/summary/step4c_sensitivity_strict_st15.json", "w", encoding="utf-8") as f:
    json.dump(sens, f, indent=2, ensure_ascii=False)
print(f"[Step 4c] Saved strict-ST15 sensitivity check (strict={len(strict_st15)}/862)")

# Read VCF sample list from work/pca/core_biallelic.vcf.gz
vcf_path = "work/pca/core_biallelic.vcf.gz"
opener = gzip.open if vcf_path.endswith(".gz") else open
with opener(vcf_path, "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#CHROM"):
            vcf_samples = line.rstrip("\n").split("\t")[9:]
            break

# Stratify selection (fixed seed=42, spread across countries & years)
rng = random.Random(42)
def pick_stratified(candidates, k):
    candidates = sorted(candidates, key=lambda s: (cohort.get(s, {}).get("country_iso2", ""), cohort.get(s, {}).get("year", ""), s))
    if len(candidates) <= k:
        return candidates
    step = len(candidates) / k
    return [candidates[int(i * step)] for i in range(k)]

valid_pool = [s for s in vcf_samples if s in kleb and kleb[s]["ST"] == "ST15" and s not in ("SAMEA113605413", "SAMN16614889")]
groups = {
    "KL24":        [s for s in valid_pool if kleb[s]["K_locus"] == "KL24"],
    "KL112":       [s for s in valid_pool if kleb[s]["K_locus"] == "KL112"],
    "KL19_Clade1": [s for s in valid_pool if kl19_clade.get(s) == "KL19-Clade1"],
    "KL19_Clade2": [s for s in valid_pool if kl19_clade.get(s) == "KL19-Clade2"],
    "KL10":        [s for s in valid_pool if kleb[s]["K_locus"] == "KL10"],
    "KL28":        [s for s in valid_pool if kleb[s]["K_locus"] == "KL28"],
    "KL48":        [s for s in valid_pool if kleb[s]["K_locus"] == "KL48"],
}
quotas = {"KL24": 55, "KL112": 55, "KL19_Clade1": 55, "KL19_Clade2": 21, "KL10": 35, "KL28": 12, "KL48": 12}

selected = []
selected_meta = []
for gname, q in quotas.items():
    picked = pick_stratified(groups[gname], q)
    for s in picked:
        selected.append(s)
        selected_meta.append((s, gname, cohort[s]["country_iso2"], cohort[s]["region"], cohort[s]["year"]))

sel_indices = [vcf_samples.index(s) for s in selected]
print(f"[Step 4c] Selected {len(selected)} balanced ST15 genomes for ChromoPainter/fineSTRUCTURE:", Counter(x[1] for x in selected_meta))

# Save panel metadata
with open("results/summary/step4c_finestructure_panel.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["sampleAccession", "sublineage_group", "country_iso2", "region", "year"])
    w.writerows(selected_meta)

# Build ChromoPainter .phase and .recombfile (haploid bacterial format: -ploidy 1)
# Keep polymorphic biallelic sites with MAF >= 0.01 across selected panel and <= 5% missing
positions = []
hap_cols = [[] for _ in selected]  # one list of alleles per selected isolate
with opener(vcf_path, "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        pos = int(p[1])
        ref, alt = p[3], p[4]
        if len(ref) != 1 or len(alt) != 1:
            continue
        gts = p[9:]
        alleles = []
        n0 = n1 = nmiss = 0
        for idx in sel_indices:
            gt = gts[idx].split(":")[0]
            if gt in ("0", "0/0", "0|0"):
                alleles.append("0"); n0 += 1
            elif gt in ("1", "1/1", "1|1"):
                alleles.append("1"); n1 += 1
            else:
                alleles.append("0"); nmiss += 1
        if nmiss > 0.05 * len(selected):
            continue
        maf = min(n0, n1) / max(1, n0 + n1)
        if maf < 0.01:
            continue
        if positions and pos <= positions[-1]:
            continue
        positions.append(pos)
        for i, a in enumerate(alleles):
            hap_cols[i].append(a)

L = len(positions)
print(f"[Step 4c] Kept {L} informative biallelic core SNPs across {len(selected)} genomes for ChromoPainter.")

# Write ChromoPainter ID file
with open("work/finestructure/st15.ids", "w", encoding="utf-8") as f:
    for s, gname, _, _, _ in selected_meta:
        f.write(f"{s} {gname} 1\n")

# Write ChromoPainter haploid phasefile (N_inds, L_snps, P positions, then 1 haplotype line per haploid individual!)
with open("work/finestructure/st15.phase", "w", encoding="utf-8") as f:
    f.write(f"{len(selected)}\n")
    f.write(f"{L}\n")
    f.write("P " + " ".join(str(x) for x in positions) + "\n")
    for row in hap_cols:
        f.write("".join(row) + "\n")

# Write uniform bacterial recombination map (1e-8 Morgans/bp standard for K. pneumoniae ChromoPainter)
with open("work/finestructure/st15.recombfile", "w", encoding="utf-8") as f:
    f.write("start.pos recom.rate.perbp\n")
    for i, pos in enumerate(positions):
        rate = 0.0 if i == L - 1 else 1e-8
        f.write(f"{pos} {rate:.1e}\n")

print("[Step 4c] ChromoPainter input files written to work/finestructure/st15.{ids,phase,recombfile}")
