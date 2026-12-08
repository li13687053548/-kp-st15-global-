import csv
import json
import os
import subprocess
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

# Step 3b: Extract all complete plasmids (5 kb - 600 kb) from the 20 Complete Genomes in our cohort
# and annotate exact replicons, carbapenemases, ARGs, and virulence genes per closed plasmid contig!
os.makedirs("work/complete_plasmids", exist_ok=True)

map_rows = list(csv.DictReader(open("cohort/ncbi_862_map.tsv", encoding="utf-8"), delimiter="\t"))
comp = [r for r in map_rows if r["ncbi_assembly_level"] == "Complete Genome"]
print(f"[Step 3b] Complete Genomes found in cohort: {len(comp)}")

plasmid_records = []
combined_fa = "work/complete_plasmids/all_complete_plasmids.fna"
with open(combined_fa, "w", encoding="utf-8") as out_fa:
    for r in comp:
        bs = r["sampleAccession"]
        fna = os.path.join("data", "genomes", f"{bs}.fna")
        if not os.path.exists(fna):
            continue
        hdr, seqs = None, []
        contigs = []
        with open(fna, encoding="utf-8") as f:
            for line in f:
                if line.startswith(">"):
                    if hdr is not None:
                        contigs.append((hdr, "".join(seqs)))
                    hdr = line[1:].strip()
                    seqs = []
                else:
                    seqs.append(line.strip())
            if hdr is not None:
                contigs.append((hdr, "".join(seqs)))
        for idx, (h, s) in enumerate(contigs):
            L = len(s)
            if 5000 <= L <= 600000:
                cid = h.split()[0]
                pid = f"{bs}__{cid}"
                gc = 100.0 * (s.upper().count("G") + s.upper().count("C")) / max(1, L)
                out_fa.write(f">{pid}\n")
                for i in range(0, L, 80):
                    out_fa.write(s[i:i+80] + "\n")
                plasmid_records.append({
                    "plasmid_id": pid,
                    "sampleAccession": bs,
                    "ncbi_assembly": r["ncbi_assembly_accession"],
                    "kaptiveK": r["kaptiveK"],
                    "kaptiveO": r["kaptiveO"],
                    "country": r["country_iso2"],
                    "year": r["year"],
                    "contig_header": h,
                    "length_bp": L,
                    "gc_pct": round(gc, 2),
                })

print(f"[Step 3b] Extracted {len(plasmid_records)} complete plasmid contigs -> {combined_fa}")

# Annotate each closed plasmid using Abricate (plasmidfinder, resfinder, vfdb)
# Prepend kp_abricate/bin to PATH so abricate finds blastn & any2fasta cleanly!
abri_bin = os.path.expanduser("~/.conda/envs/kp_abricate/bin")
abri = os.path.join(abri_bin, "abricate")
abri_env = os.environ.copy()
abri_env["PATH"] = f"{abri_bin}:{abri_env.get('PATH', '')}"
hits = {db: defaultdict(list) for db in ("plasmidfinder", "resfinder", "vfdb")}
if os.path.exists(abri) and plasmid_records:
    for db in ("plasmidfinder", "resfinder", "vfdb"):
        out_raw = f"work/complete_plasmids/abricate_{db}.tsv"
        res = subprocess.run([abri, "--db", db, "--minid", "90", "--mincov", "80", combined_fa],
                             capture_output=True, text=True, check=True, env=abri_env)
        open(out_raw, "w", encoding="utf-8").write(res.stdout)
        for line in res.stdout.splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 6:
                seq_id, gene = parts[1], parts[5]
                if gene not in hits[db][seq_id]:
                    hits[db][seq_id].append(gene)

for rec in plasmid_records:
    pid = rec["plasmid_id"]
    rec["replicons"] = ";".join(sorted(hits["plasmidfinder"][pid]))
    rec["resfinder_genes"] = ";".join(sorted(hits["resfinder"][pid]))
    rec["vfdb_genes"] = ";".join(sorted(hits["vfdb"][pid]))

out_tsv = "results/summary/step3b_complete_plasmids_catalog.tsv"
if plasmid_records:
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(plasmid_records[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(plasmid_records)
print(f"[Step 3b] Saved {len(plasmid_records)} annotated complete plasmids -> {out_tsv}")
