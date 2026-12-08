import csv
import json
import os
import re
import subprocess
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("work/step4b/donor", exist_ok=True)
os.makedirs("work/step4b/plasmids", exist_ok=True)
os.makedirs("results/summary", exist_ok=True)

SNIPPY_BIN = os.path.expanduser("~/.conda/envs/kp_snippy/bin")
NUCMER = os.path.join(SNIPPY_BIN, "nucmer")
SHOW_COORDS = os.path.join(SNIPPY_BIN, "show-coords")
DELTA_FILTER = os.path.join(SNIPPY_BIN, "delta-filter")


def read_fasta(path):
    recs = []
    hdr, seqs = None, []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(seqs)))
                hdr = line[1:].strip()
                seqs = []
            else:
                seqs.append(line.strip())
        if hdr is not None:
            recs.append((hdr, "".join(seqs)))
    return recs


def ncbi_efetch_fasta(acc, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 10000:
        return out_path
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "AcademicResearchAudit/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        data = resp.read().decode("utf-8")
    open(out_path, "w", encoding="utf-8").write(data)
    return out_path


def run_remote_megablast(query_seq, label, hitlist_size=40):
    """Run polite NCBI BLAST REST megablast restricted to Klebsiella pneumoniae (txid573)."""
    put_url = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
    params = urllib.parse.urlencode({
        "CMD": "Put",
        "PROGRAM": "blastn",
        "MEGABLAST": "on",
        "DATABASE": "nt",
        "ENTREZ_QUERY": "txid573[ORGN] AND complete genome[Title]",
        "HITLIST_SIZE": str(hitlist_size),
        "QUERY": query_seq,
        "FORMAT_TYPE": "JSON2_S",
    }).encode("utf-8")
    req = urllib.request.Request(put_url, data=params, headers={"User-Agent": "AcademicResearchAudit/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        txt = resp.read().decode("utf-8", errors="ignore")
    m_rid = re.search(r"RID = ([A-Z0-9]+)", txt)
    if not m_rid:
        print(f"  [BLAST {label}] Failed to obtain RID")
        return []
    rid = m_rid.group(1)
    print(f"  [BLAST {label}] Submitted RID={rid}, polling politely...")
    for _ in range(30):
        time.sleep(10)
        chk_url = f"{put_url}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}"
        with urllib.request.urlopen(urllib.request.Request(chk_url, headers={"User-Agent": "AcademicResearchAudit/1.0"}), timeout=30) as r:
            s = r.read().decode("utf-8", errors="ignore")
        if "Status=READY" in s:
            break
        if "Status=FAILED" in s or "Status=UNKNOWN" in s:
            print(f"  [BLAST {label}] Status failed/unknown")
            return []
    get_url = f"{put_url}?CMD=Get&FORMAT_TYPE=JSON2_S&RID={rid}"
    with urllib.request.urlopen(urllib.request.Request(get_url, headers={"User-Agent": "AcademicResearchAudit/1.0"}), timeout=60) as r:
        res = json.loads(r.read().decode("utf-8"))
    hits = []
    try:
        raw_hits = res["BlastOutput2"][0]["report"]["results"]["search"]["hits"]
        for h in raw_hits:
            desc = h["description"][0]
            hsp = h["hsps"][0]
            aln_len = hsp["align_len"]
            ident = hsp["identity"]
            pct_id = 100.0 * ident / max(1, aln_len)
            cov = 100.0 * aln_len / len(query_seq)
            hits.append({
                "query_label": label,
                "accession": desc.get("accession", ""),
                "title": desc.get("title", ""),
                "pct_identity": round(pct_id, 3),
                "query_cov_pct": round(cov, 2),
                "align_len": aln_len,
                "mismatches": aln_len - ident,
                "bit_score": hsp.get("bit_score", 0),
            })
    except Exception as e:
        print(f"  [BLAST {label}] Parse err: {e}")
    return hits


def main():
    summary = {}

    # ==========================================================================
    # PART 1: Recombination Donor Tracing for ST15-KL19-OL2a.2 (1.72-1.92 Mb tract)
    # ==========================================================================
    print("[Step 4b] Part 1: Mapping KL19-OL2a.2 recombinant flanks onto SAMN16770105 chromosome...")
    kl19_chr_path = "data/ref/ST15_KL19_SAMN16770105_chr.fna"
    delta_1 = "work/mummer/kl19_vs_kl24.1delta"
    donor_hits = []

    if os.path.exists(kl19_chr_path) and os.path.exists(delta_1):
        coords_out = subprocess.run([SHOW_COORDS, "-rclT", delta_1], capture_output=True, text=True, check=True).stdout
        # Find query (KL19) coordinates corresponding to reference 1,725-1,785 kb (upstream flank of K/O swap)
        # and reference 1,835-1,910 kb (downstream flank of K/O swap)
        _, kl19_seq = read_fasta(kl19_chr_path)[0]
        up_q, dn_q = None, None
        for line in coords_out.splitlines()[4:]:
            p = line.split("\t")
            if len(p) < 7:
                continue
            r1, r2, q1, q2 = int(p[0]), int(p[1]), int(p[2]), int(p[3])
            # Check overlap with upstream recombinant flank (1730-1770 kb)
            if r1 <= 1740000 <= r2 and up_q is None:
                offset = 1740000 - r1
                qpos = (q1 + offset) if q2 > q1 else (q1 - offset)
                up_q = (max(0, min(qpos, len(kl19_seq) - 10000)), min(len(kl19_seq), qpos + 10000))
            if r1 <= 1850000 <= r2 and dn_q is None:
                offset = 1850000 - r1
                qpos = (q1 + offset) if q2 > q1 else (q1 - offset)
                dn_q = (max(0, min(qpos, len(kl19_seq) - 10000)), min(len(kl19_seq), qpos + 10000))

        queries = []
        if up_q:
            queries.append(("KL19_recomb_upstream_10kb_ref1740kb", kl19_seq[up_q[0]:up_q[1]]))
        if dn_q:
            queries.append(("KL19_recomb_downstream_10kb_ref1850kb", kl19_seq[dn_q[0]:dn_q[1]]))

        # Save extracted recombinant query tracts for reproducibility
        with open("work/step4b/donor/kl19_recomb_flanks.fna", "w", encoding="utf-8") as f:
            for lbl, seq in queries:
                f.write(f">{lbl}\n{seq}\n")

        for lbl, seq in queries:
            try:
                donor_hits.extend(run_remote_megablast(seq, lbl, hitlist_size=35))
            except Exception as e:
                print(f"  [BLAST {lbl}] Network/API warning: {e}")

    if donor_hits:
        out_dh = "results/summary/step4b_recomb_donor_hits.tsv"
        with open(out_dh, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(donor_hits[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(donor_hits)
        summary["donor_blast_hits_total"] = len(donor_hits)
        summary["donor_top_hits"] = [
            {"query": h["query_label"], "acc": h["accession"], "pct_id": h["pct_identity"], "cov": h["query_cov_pct"], "title": h["title"][:90]}
            for h in donor_hits[:12]
        ]

    # ==========================================================================
    # PART 2: Virulence Plasmid Structural Alignment vs pSGH10 (CP025081.1, Nat Commun 2026 Fig. 4 ref!)
    # ==========================================================================
    print("[Step 4b] Part 2: Aligning ST15 iuc+ strains against reference virulence plasmid pSGH10 (CP025081.1)...")
    psgh10_fa = ncbi_efetch_fasta("CP025081.1", "work/step4b/plasmids/pSGH10_CP025081.fna")
    pk2044_fa = ncbi_efetch_fasta("AP006726.1", "work/step4b/plasmids/pK2044_AP006726.fna")

    kleb = list(csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t"))
    # Select representative iuc+ genomes: up to 12 KL10, all 7 KL19, up to 6 KL112, up to 5 KL24
    selected_iuc = []
    for kl, cap in [("KL10", 12), ("KL19", 10), ("KL112", 6), ("KL24", 5)]:
        sub = [r for r in kleb if r["K_locus"] == kl and r.get("Aerobactin", "-") != "-"]
        selected_iuc.extend(sub[:cap])

    p_coords_rows = []
    p_cov_summary = []
    for r in selected_iuc:
        sid = r["strain"]
        fna = os.path.join("data", "genomes", f"{sid}.fna")
        if not os.path.exists(fna):
            continue
        pref = f"work/step4b/plasmids/{sid}_vs_pSGH10"
        subprocess.run([NUCMER, "--prefix", pref, psgh10_fa, fna], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        c_out = subprocess.run([SHOW_COORDS, "-rclT", f"{pref}.delta"], capture_output=True, text=True, check=True).stdout
        # Merge aligned intervals on pSGH10 (231,583 bp) with >= 90% identity & >= 500 bp
        intervals = []
        ref_len = 231583
        for line in c_out.splitlines()[4:]:
            p = line.split("\t")
            if len(p) < 13:
                continue
            r1, r2, q1, q2, l1, l2, pid = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]), int(p[5]), float(p[6])
            ref_len = int(p[7])
            if pid >= 90.0 and l1 >= 500:
                intervals.append((min(r1, r2), max(r1, r2)))
                p_coords_rows.append({
                    "sample": sid,
                    "K_locus": r["K_locus"],
                    "Aerobactin": r.get("Aerobactin", ""),
                    "rmpA2": r.get("rmpA2", ""),
                    "ref_start": min(r1, r2),
                    "ref_end": max(r1, r2),
                    "aln_len": l1,
                    "pct_identity": pid,
                    "query_contig": p[12],
                })
        # Compute union coverage bp on pSGH10
        intervals.sort()
        merged = []
        for s, e in intervals:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        cov_bp = sum(e - s + 1 for s, e in merged)
        p_cov_summary.append({
            "sample": sid,
            "K_locus": r["K_locus"],
            "Aerobactin": r.get("Aerobactin", ""),
            "Salmochelin": r.get("Salmochelin", ""),
            "RmpADC": r.get("RmpADC", ""),
            "rmpA2": r.get("rmpA2", ""),
            "pSGH10_covered_bp": cov_bp,
            "pSGH10_cov_pct": round(100.0 * cov_bp / max(1, ref_len), 2),
        })

    if p_coords_rows:
        with open("results/summary/step4b_plasmid_vs_pSGH10_coords.tsv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(p_coords_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(p_coords_rows)
    summary["virulence_plasmid_vs_pSGH10"] = p_cov_summary

    # ==========================================================================
    # PART 3: Pairwise Synteny of Closed blaKPC / Major Resistance Plasmids from 20 Complete Genomes
    # ==========================================================================
    cat_path = "results/summary/step3b_complete_plasmids_catalog.tsv"
    all_pl_fa = "work/complete_plasmids/all_complete_plasmids.fna"
    kpc_pl_summary = []
    if os.path.exists(cat_path) and os.path.exists(all_pl_fa):
        cat_rows = list(csv.DictReader(open(cat_path, encoding="utf-8"), delimiter="\t"))
        carb_pls = [r for r in cat_rows if any(k in r.get("resfinder_genes", "").upper() for k in ("KPC", "NDM", "OXA-48", "IMP", "VIM"))]
        print(f"[Step 4b] Part 3: Found {len(carb_pls)} closed carbapenemase plasmids among 20 Complete Genomes.")
        kpc_pl_summary = carb_pls
        # Write closed carbapenemase plasmids FASTA and run all-vs-all nucmer if >=2
        if len(carb_pls) >= 2:
            want = {r["plasmid_id"] for r in carb_pls}
            sub_fa = "work/step4b/plasmids/closed_cpase_plasmids.fna"
            with open(sub_fa, "w", encoding="utf-8") as out:
                for h, s in read_fasta(all_pl_fa):
                    pid = h.split()[0]
                    if pid in want:
                        out.write(f">{pid}\n{s}\n")
            pref = "work/step4b/plasmids/cpase_all_vs_all"
            subprocess.run([NUCMER, "--maxmatch", "--prefix", pref, sub_fa, sub_fa], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            c_out = subprocess.run([SHOW_COORDS, "-rclT", f"{pref}.delta"], capture_output=True, text=True, check=True).stdout
            syn_rows = []
            for line in c_out.splitlines()[4:]:
                p = line.split("\t")
                if len(p) >= 13 and p[11] != p[12] and int(p[4]) >= 2000 and float(p[6]) >= 95.0:
                    syn_rows.append({
                        "plasmid_A": p[11], "plasmid_B": p[12],
                        "A_start": p[0], "A_end": p[1], "B_start": p[2], "B_end": p[3],
                        "aln_len": p[4], "pct_id": p[6], "A_len": p[7], "B_len": p[8],
                    })
            if syn_rows:
                with open("results/summary/step4b_cpase_plasmid_synteny.tsv", "w", newline="", encoding="utf-8") as f:
                    w = csv.DictWriter(f, fieldnames=list(syn_rows[0].keys()), delimiter="\t")
                    w.writeheader()
                    w.writerows(syn_rows)
    summary["closed_carbapenemase_plasmids"] = kpc_pl_summary

    with open("results/summary/step4b_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("[Step 4b] Done! Summary saved to results/summary/step4b_summary.json")


if __name__ == "__main__":
    main()
