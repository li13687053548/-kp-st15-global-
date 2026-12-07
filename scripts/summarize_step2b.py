import csv
import glob
import json
import os
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

# Locate Kleborate output (v3 directory output or v2 single TSV)
k_candidates = [
    "work/kleborate/klebsiella_pneumo_complex_output.txt",
    "work/kleborate/kleborate_out.tsv",
] + glob.glob("work/kleborate/*output*.txt")

k_file = next((p for p in k_candidates if os.path.exists(p)), None)
if not k_file:
    raise FileNotFoundError("Kleborate output file not found under work/kleborate/")

rows = list(csv.DictReader(open(k_file, encoding="utf-8"), delimiter="\t"))
cohort = {
    r["sampleAccession"]: r
    for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")
}

# Copy cleaned Kleborate table to results/summary (compact ~1 MB TSV, ideal for git)
out_k = "results/summary/step2b_kleborate_unified.tsv"
with open(out_k, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

def pick_col(keys, candidates):
    kl = {k.lower(): k for k in keys}
    for c in candidates:
        if c.lower() in kl:
            return kl[c.lower()]
    for c in candidates:
        for k in keys:
            if c.lower() in k.lower():
                return k
    return None

keys = list(rows[0].keys())
c_strain = pick_col(keys, ["strain"])
c_st = pick_col(keys, ["ST"])
c_kl = pick_col(keys, ["K_locus"])
c_kconf = pick_col(keys, ["K_locus_confidence"])
c_ol = pick_col(keys, ["O_locus"])
c_vscore = pick_col(keys, ["virulence_score"])
c_rscore = pick_col(keys, ["resistance_score"])
c_ybt = pick_col(keys, ["Yersiniabactin"])
c_clb = pick_col(keys, ["Colibactin"])
c_iuc = pick_col(keys, ["Aerobactin"])
c_iro = pick_col(keys, ["Salmochelin"])
c_rmp = pick_col(keys, ["RmpADC"])
c_rmpa2 = pick_col(keys, ["rmpA2"])
c_carb = pick_col(keys, ["Bla_Carb_acquired"])

def norm_strain(s):
    return os.path.basename(s).replace(".fna", "").replace(".fasta", "")

def summarize(sub):
    n = len(sub)
    return {
        "N": n,
        "ST_top": Counter(r.get(c_st, "") for r in sub).most_common(5) if c_st else [],
        "K_locus_top": Counter(r.get(c_kl, "") for r in sub).most_common(8) if c_kl else [],
        "O_locus_top": Counter(r.get(c_ol, "") for r in sub).most_common(5) if c_ol else [],
        "virulence_score": dict(sorted(Counter(r.get(c_vscore, "") for r in sub).items())) if c_vscore else {},
        "resistance_score": dict(sorted(Counter(r.get(c_rscore, "") for r in sub).items())) if c_rscore else {},
        "ybt_pos": sum(r.get(c_ybt, "-") not in ("", "-", "0") for r in sub) if c_ybt else None,
        "clb_pos": sum(r.get(c_clb, "-") not in ("", "-", "0") for r in sub) if c_clb else None,
        "iuc_pos": sum(r.get(c_iuc, "-") not in ("", "-", "0") for r in sub) if c_iuc else None,
        "iro_pos": sum(r.get(c_iro, "-") not in ("", "-", "0") for r in sub) if c_iro else None,
        "rmpADC_pos": sum(r.get(c_rmp, "-") not in ("", "-", "0") for r in sub) if c_rmp else None,
        "rmpA2_pos": sum(r.get(c_rmpa2, "-") not in ("", "-", "0") for r in sub) if c_rmpa2 else None,
        "carbapenemase_pos": sum(r.get(c_carb, "-") not in ("", "-", "0") for r in sub) if c_carb else None,
        "carbapenemase_top": Counter(r.get(c_carb, "-") for r in sub).most_common(10) if c_carb else [],
    }

summary = {
    "kleborate_source_file": k_file,
    "n_genomes": len(rows),
    "overall": summarize(rows),
    "by_KL": {
        kl: summarize([r for r in rows if c_kl and r.get(c_kl) == kl])
        for kl in ["KL112", "KL24", "KL19", "KL10", "KL48", "KL28"]
    },
}

with open("results/summary/step2b_kleborate_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)

print(json.dumps(summary["overall"], indent=2, ensure_ascii=False))
