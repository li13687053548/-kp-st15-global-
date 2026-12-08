#!/usr/bin/env python3
"""
Step 5: Comparative genomic analysis of the ST15-KL19-OL2a.2 chromosomal recombination tract
across global non-ST15 K. pneumoniae lineages carrying KL19 + OL2a.2.

Stages:
  1. Full auditable Pathogenwatch census of K. pneumoniae (taxon 573) KL19 + OL2a.2 records
     (BioSample deduplication, UTC timestamp, ST/country/year counts, NCBI assembly lookup).
  2. Download geographically/temporally diverse representative assemblies per top candidate ST
     via NCBI datasets + independent Kleborate v3 verification of ST, K-locus, and O-locus.
  3. Parallel base-pair MUMmer4 (nucmer / delta-filter / show-coords / show-snps) comparison
     of every candidate + ST15 controls against closed ST15-KL19 chromosome (SAMN16770105):
       - Exact recombinant tract boundaries (derived from SAMN16770105 vs ancestral SAMN22024781)
       - Full-tract nucleotide identity, coverage, and SNP/kb vs background chromosome ANI
       - 1 kb sliding-window SNP density profiles spanning +/- 100 kb beyond both breakpoints
  4. Recombinant-tract consensus alignment & IQ-TREE2 ML phylogeny (GTR+G, 1000 UFBoot)
     to evaluate haplotype nesting and transfer directionality.
"""

import concurrent.futures
import csv
import datetime
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

THREADS = int(os.environ.get("THREADS", "16"))
MAX_PER_ST = int(os.environ.get("MAX_PER_ST", "8"))
MIN_ST_COUNT = int(os.environ.get("MIN_ST_COUNT", "3"))

ENV_BASE = os.path.expanduser("~/.conda/envs")
SNIPPY_BIN = os.path.join(ENV_BASE, "kp_snippy", "bin")
GUBBINS_BIN = os.path.join(ENV_BASE, "kp_gubbins", "bin")
KLEBORATE_BIN = os.path.join(ENV_BASE, "kp_kleborate", "bin")

NUCMER = shutil.which("nucmer", path=f"{SNIPPY_BIN}:{GUBBINS_BIN}:{os.environ.get('PATH', '')}") or os.path.join(SNIPPY_BIN, "nucmer")
DELTA_FILTER = shutil.which("delta-filter", path=f"{SNIPPY_BIN}:{GUBBINS_BIN}:{os.environ.get('PATH', '')}") or os.path.join(SNIPPY_BIN, "delta-filter")
SHOW_COORDS = shutil.which("show-coords", path=f"{SNIPPY_BIN}:{GUBBINS_BIN}:{os.environ.get('PATH', '')}") or os.path.join(SNIPPY_BIN, "show-coords")
SHOW_SNPS = shutil.which("show-snps", path=f"{SNIPPY_BIN}:{GUBBINS_BIN}:{os.environ.get('PATH', '')}") or os.path.join(SNIPPY_BIN, "show-snps")
IQTREE2 = shutil.which("iqtree2", path=f"{GUBBINS_BIN}:{os.environ.get('PATH', '')}") or shutil.which("iqtree", path=f"{GUBBINS_BIN}:{os.environ.get('PATH', '')}")
KLEBORATE = shutil.which("kleborate", path=f"{KLEBORATE_BIN}:{os.environ.get('PATH', '')}") or os.path.join(KLEBORATE_BIN, "kleborate")

WORK_DIR = "work/step5"
GENOME_DIR = os.path.join(WORK_DIR, "genomes")
MUMMER_DIR = os.path.join(WORK_DIR, "mummer")
KLEB_DIR = os.path.join(WORK_DIR, "kleborate")
TREE_DIR = os.path.join(WORK_DIR, "tree")
for d in [WORK_DIR, GENOME_DIR, MUMMER_DIR, KLEB_DIR, TREE_DIR, "results/summary"]:
    os.makedirs(d, exist_ok=True)

REF_KL19 = "data/ref/ST15_KL19_SAMN16770105_chr.fna"
REF_KL24 = "data/ref/ST15_ref_SAMN22024781_chr.fna"
if not os.path.exists(REF_KL24) and os.path.exists("data/genomes/SAMN22024781.fna"):
    REF_KL24 = "data/genomes/SAMN22024781.fna"

BIOSAMPLE_RE = re.compile(r"^(SAM[END][A-Z]?\d+)$")
PRIORITY_STS = {"29", "967", "1161", "16", "859", "340", "1440", "1", "11", "13", "17", "2237"}


def get_json(url, timeout=45):
    delay = 1.0
    for attempt in range(6):
        req = urllib.request.Request(
            url,
            headers={
                "Accept": "application/json",
                "User-Agent": "AcademicResearch/1.0",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if attempt == 5:
                raise
            print(f"  [WARN] GET {url[:90]}... failed ({e}), retrying in {delay:.1f}s...", flush=True)
            time.sleep(delay)
            delay = min(delay * 2.0, 20.0)


def post_json(url, payload, timeout=45):
    data = json.dumps(payload).encode("utf-8")
    delay = 1.0
    for attempt in range(6):
        req = urllib.request.Request(
            url,
            data=data,
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "AcademicResearch/1.0",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if attempt == 5:
                raise
            print(f"  [WARN] POST {url} failed ({e}), retrying in {delay:.1f}s...")
            time.sleep(delay)
            delay = min(delay * 2.0, 20.0)


def read_single_fasta(path):
    hdr = None
    chunks = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    break
                hdr = line[1:].strip().split()[0]
            else:
                chunks.append(line.strip().upper())
    return hdr, "".join(chunks)


def parse_year(s):
    if not s:
        return None
    m = re.match(r"^(\d{4})", str(s).strip())
    if not m:
        return None
    y = int(m.group(1))
    return y if 1950 <= y <= 2026 else None


def parse_country(loc):
    if not loc:
        return ""
    return str(loc).split(" - ")[0].strip()


# ==============================================================================
# STAGE 1: Full Auditable Pathogenwatch Census of K. pneumoniae KL19 + OL2a.2
# ==============================================================================
def fetch_pathogenwatch_kl19_ol2a2():
    cache_path = os.path.join(WORK_DIR, "pw_kl19_ol2a2_raw.json")
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 1000:
        cached = json.load(open(cache_path, encoding="utf-8"))
        print(f"[Stage 1] Loaded cached Pathogenwatch census: {len(cached['records'])} raw records ({cached['query_utc']})")
        return cached

    print("[Stage 1] Querying Pathogenwatch API for K. pneumoniae (573) KL19 + OL2α.2...")
    query_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    payload = {"organismId": "573", "kaptiveK": ["KL19"], "kaptiveO": ["OL2α.2"]}
    records = []
    cursor = None
    total_reported = None
    page = 0

    while True:
        page += 1
        url = "https://pathogen.watch/api/search/genomes?limit=500"
        if cursor:
            url += f"&after={cursor}"
        res = post_json(url, payload)
        meta = res.get("meta", {})
        if total_reported is None:
            total_reported = meta.get("count")
        batch = res.get("genomes", [])
        if not batch:
            break
        records.extend(batch)
        print(f"  Page {page}: fetched {len(batch)} (cumulative {len(records)}/{total_reported})")
        next_cursor = meta.get("endCursor")
        if not next_cursor or next_cursor == cursor or len(batch) < 500:
            break
        cursor = next_cursor
        time.sleep(0.3)

    out = {
        "query_utc": query_utc,
        "query_payload": payload,
        "total_reported_by_api": total_reported,
        "records": records,
    }
    json.dump(out, open(cache_path, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    return out


def deduplicate_and_census(pw_data):
    # Deduplicate by BioSample (name matching SAM...) preferring Always-on over Archive
    by_key = {}
    raw_count = len(pw_data["records"])
    for rec in pw_data["records"]:
        name = str(rec.get("name") or "").strip()
        uuid = str(rec.get("uuid") or "").strip()
        proj = str(rec.get("project") or "").strip()
        st_raw = str(rec.get("typing") or "").strip()
        loc = str(rec.get("location") or "").strip()
        yr = parse_year(rec.get("metadataDate"))
        is_bs = bool(BIOSAMPLE_RE.match(name))
        key = name if is_bs else f"UUID:{uuid}"
        rank = (1 if proj == "Always-on" else 0, 1 if yr is not None else 0, 1 if loc else 0)
        entry = {
            "dedup_key": key,
            "biosample": name if is_bs else "",
            "uuid": uuid,
            "name": name,
            "st": st_raw if st_raw else "UNASSIGNED",
            "project": proj,
            "country": parse_country(loc),
            "location": loc,
            "year": yr if yr is not None else "",
            "_rank": rank,
        }
        prev = by_key.get(key)
        if prev is None or entry["_rank"] > prev["_rank"]:
            by_key[key] = entry

    dedup = list(by_key.values())
    dedup.sort(key=lambda r: (r["st"], str(r["year"]), r["biosample"], r["uuid"]))

    with open("results/summary/step5_pw_kl19_ol2a2_all_dedup.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["biosample", "uuid", "name", "st", "project", "country", "year", "location"])
        for r in dedup:
            w.writerow([r["biosample"], r["uuid"], r["name"], r["st"], r["project"], r["country"], r["year"], r["location"]])

    # Build per-ST summary census
    by_st = defaultdict(list)
    for r in dedup:
        by_st[r["st"]].append(r)

    census_rows = []
    for st, rows in sorted(by_st.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        yrs = [int(x["year"]) for x in rows if str(x["year"]).isdigit()]
        ctys = Counter(x["country"] for x in rows if x["country"])
        n_bs = sum(1 for x in rows if x["biosample"])
        census_rows.append({
            "st": st,
            "is_st15": "yes" if st == "15" else "no",
            "n_unique": len(rows),
            "n_with_biosample": n_bs,
            "min_year": min(yrs) if yrs else "",
            "max_year": max(yrs) if yrs else "",
            "n_countries": len(ctys),
            "top_countries": ";".join(f"{k}:{v}" for k, v in ctys.most_common(6)),
        })

    with open("results/summary/step5_pw_kl19_ol2a2_st_census.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(census_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(census_rows)

    n_non_st15_sts = sum(1 for r in census_rows if r["st"] not in ("15", "UNASSIGNED"))
    print(f"[Stage 1] Raw={raw_count} -> Dedup={len(dedup)} | Non-ST15 assigned STs={n_non_st15_sts}")
    for r in census_rows[:15]:
        print(f"    ST{r['st']:>8s}: n={r['n_unique']:>4d} (BioSample={r['n_with_biosample']:>4d}) | {r['min_year']}-{r['max_year']} | {r['top_countries']}")
    return dedup, census_rows


def query_ncbi_assemblies(biosamples):
    """Batch-query NCBI Datasets v2 GET REST API to map BioSamples -> best Assembly accession."""
    cache_path = os.path.join(WORK_DIR, "ncbi_biosample_map.json")
    raw_cache = json.load(open(cache_path, encoding="utf-8")) if os.path.exists(cache_path) else {}
    # Only keep entries from successful prior queries (ignore empty/all-None caches from failed runs)
    result = {k: v for k, v in raw_cache.items() if v is not None} if any(v is not None for v in raw_cache.values()) else {}
    todo = [b for b in sorted(set(biosamples)) if b and b not in result]
    if todo:
        print(f"[Stage 1] Querying NCBI Datasets v2 GET API for {len(todo)} candidate BioSamples (batch=40)...", flush=True)
        for i in range(0, len(todo), 40):
            batch = todo[i:i + 40]
            bs_csv = ",".join(batch)
            url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/biosample/{bs_csv}/dataset_report?page_size=500"
            try:
                data = get_json(url)
            except Exception as e:
                print(f"  [WARN] NCBI batch {i} failed: {e}", flush=True)
                continue
            for rep in data.get("reports", []):
                acc = rep.get("accession", "")
                info = rep.get("assembly_info", {})
                bs = info.get("biosample", {}).get("accession", "")
                lvl = info.get("assembly_level", "")
                stats = rep.get("assembly_stats", {})
                n50 = stats.get("contig_n50", 0)
                n_contigs = stats.get("number_of_contigs", 9999)
                if bs and acc:
                    rank_new = (
                        1 if lvl == "Complete Genome" else 0,
                        1 if acc.startswith("GCF_") else 0,
                        int(n50 or 0),
                    )
                    prev = result.get(bs)
                    rank_old = tuple(prev["rank"]) if prev and "rank" in prev else (-1, -1, -1)
                    if rank_new > rank_old:
                        result[bs] = {
                            "accession": acc,
                            "level": lvl,
                            "n50": int(n50 or 0),
                            "contigs": int(n_contigs or 0),
                            "rank": list(rank_new),
                        }
            for bs in batch:
                if bs not in result:
                    result[bs] = None
            time.sleep(0.25)
        n_found = sum(1 for v in result.values() if v is not None)
        print(f"[Stage 1] NCBI assemblies mapped: {n_found}/{len(result)} BioSamples", flush=True)
        json.dump(result, open(cache_path, "w", encoding="utf-8"), indent=2)
    return result


def select_representatives(dedup, census_rows, ncbi_map):
    """Select geographically/temporally diverse representatives per candidate ST + ST15 controls."""
    eligible_sts = set(PRIORITY_STS)
    for r in census_rows:
        if r["st"] not in ("15", "UNASSIGNED") and r["n_unique"] >= MIN_ST_COUNT:
            eligible_sts.add(r["st"])

    by_st = defaultdict(list)
    for r in dedup:
        if r["st"] in eligible_sts and r["biosample"]:
            info = ncbi_map.get(r["biosample"])
            if info and info.get("accession") and info.get("n50", 0) >= 30000:
                by_st[r["st"]].append({**r, **info})

    selected = []
    for st in sorted(by_st.keys(), key=lambda x: (-len(by_st[x]), x)):
        pool = by_st[st]
        # Sort: Complete Genomes first, then earliest year, then highest N50
        pool.sort(key=lambda x: (
            0 if x["level"] == "Complete Genome" else 1,
            int(x["year"]) if str(x["year"]).isdigit() else 9999,
            -x["n50"],
        ))
        picked = []
        used_bs = set()
        used_cty = set()
        # Pass 1: maximize country diversity (1 per country first)
        for item in pool:
            cty = item["country"] or "UNK"
            if cty not in used_cty and item["biosample"] not in used_bs:
                picked.append(item)
                used_bs.add(item["biosample"])
                used_cty.add(cty)
                if len(picked) >= MAX_PER_ST:
                    break
        # Pass 2: fill up to MAX_PER_ST with best remaining (Complete / earliest / highest N50)
        if len(picked) < MAX_PER_ST:
            for item in pool:
                if item["biosample"] not in used_bs:
                    picked.append(item)
                    used_bs.add(item["biosample"])
                    if len(picked) >= MAX_PER_ST:
                        break
        for item in picked:
            selected.append({
                "label": f"ST{st}__{item['biosample']}",
                "group": f"ST{st}",
                "role": "candidate",
                "st_pw": st,
                "biosample": item["biosample"],
                "accession": item["accession"],
                "level": item["level"],
                "country": item["country"],
                "year": item["year"],
                "n50": item["n50"],
                "fasta_path": os.path.join(GENOME_DIR, f"ST{st}__{item['biosample']}.fna"),
            })

    # Add ST15-KL19 controls (Clade 1 + Clade 2 diverse isolates already in data/genomes/)
    kl19_meta_path = "results/summary/step2c_kl19_clade_assignments.tsv"
    if os.path.exists(kl19_meta_path):
        kl19_rows = list(csv.DictReader(open(kl19_meta_path, encoding="utf-8"), delimiter="\t"))
        for clade_name in ("KL19-Clade1", "KL19-Clade2"):
            sub = [r for r in kl19_rows if r["kl19_clade"] == clade_name and os.path.exists(f"data/genomes/{r['sampleAccession']}.fna")]
            sub.sort(key=lambda r: (int(r["year"]) if str(r["year"]).isdigit() else 9999, r["country_iso2"]))
            picked_c = []
            seen_cty = set()
            for r in sub:
                if r["sampleAccession"] == "SAMN16770105":
                    continue
                if r["country_iso2"] not in seen_cty:
                    picked_c.append(r)
                    seen_cty.add(r["country_iso2"])
                if len(picked_c) >= 4:
                    break
            if len(picked_c) < 4:
                for r in sub:
                    if r["sampleAccession"] != "SAMN16770105" and r not in picked_c:
                        picked_c.append(r)
                    if len(picked_c) >= 4:
                        break
            for r in picked_c:
                bs = r["sampleAccession"]
                selected.append({
                    "label": f"ST15_{clade_name}__{bs}",
                    "group": f"ST15_{clade_name}",
                    "role": "st15_kl19_ctrl",
                    "st_pw": "15",
                    "biosample": bs,
                    "accession": "LOCAL_ST15",
                    "level": "Local",
                    "country": r["country_iso2"],
                    "year": r["year"],
                    "n50": 0,
                    "fasta_path": f"data/genomes/{bs}.fna",
                })

    # Add ancestral ST15-KL24 control (SAMN22024781)
    if os.path.exists(REF_KL24):
        selected.append({
            "label": "ST15_KL24_REF__SAMN22024781",
            "group": "ST15_KL24",
            "role": "st15_kl24_outgroup",
            "st_pw": "15",
            "biosample": "SAMN22024781",
            "accession": "GCF_020526025.1",
            "level": "Complete Genome",
            "country": "FR",
            "year": 1997,
            "n50": 5351032,
            "fasta_path": REF_KL24,
        })

    print(f"[Stage 1] Selected {len(selected)} total genomes ({sum(1 for x in selected if x['role']=='candidate')} non-ST15 candidates across {len(by_st)} STs + controls)")
    return selected


# ==============================================================================
# STAGE 2: Download Candidate Genomes & Verify with Kleborate v3
# ==============================================================================
def download_candidates(selected):
    need = [x for x in selected if x["role"] == "candidate" and not (os.path.exists(x["fasta_path"]) and os.path.getsize(x["fasta_path"]) > 100000)]
    if need:
        acc_list = sorted({x["accession"] for x in need})
        acc_file = os.path.join(WORK_DIR, "candidate_accessions.txt")
        open(acc_file, "w", encoding="utf-8").write("\n".join(acc_list) + "\n")
        zip_file = os.path.join(WORK_DIR, "candidates.zip")
        pkg_dir = os.path.join(WORK_DIR, "pkg")
        if os.path.exists(zip_file):
            os.remove(zip_file)
        if os.path.exists(pkg_dir):
            shutil.rmtree(pkg_dir)

        print(f"[Stage 2] Downloading {len(acc_list)} candidate NCBI assemblies via datasets...")
        subprocess.run([
            "datasets", "download", "genome", "accession",
            "--inputfile", acc_file, "--include", "genome",
            "--dehydrated", "--filename", zip_file,
        ], check=True)
        os.makedirs(pkg_dir, exist_ok=True)
        subprocess.run(["unzip", "-qo", zip_file, "-d", pkg_dir], check=True)
        workers = str(min(16, max(4, THREADS)))
        subprocess.run(["datasets", "rehydrate", "--directory", pkg_dir, "--max-workers", workers], check=True)

        pkg_data = os.path.join(pkg_dir, "ncbi_dataset", "data")
        copied = 0
        for x in need:
            acc = x["accession"]
            cands = glob.glob(os.path.join(pkg_data, acc, "*_genomic.fna"))
            if not cands and acc.startswith("GCF_"):
                cands = glob.glob(os.path.join(pkg_data, "GCA_" + acc[4:], "*_genomic.fna"))
            if cands:
                shutil.copyfile(cands[0], x["fasta_path"])
                copied += 1
        print(f"[Stage 2] Copied {copied}/{len(need)} candidate FASTA files")

    avail = [x for x in selected if os.path.exists(x["fasta_path"]) and os.path.getsize(x["fasta_path"]) > 100000]
    print(f"[Stage 2] Available genomes ready for analysis: {len(avail)}/{len(selected)}")
    return avail


def verify_candidates_kleborate(avail):
    kleb_out = os.path.join(KLEB_DIR, "kleborate_candidates_out")
    tsv_path = os.path.join(kleb_out, "klebsiella_pneumo_complex_output.txt")
    cands = [x for x in avail if x["role"] == "candidate"]
    if not cands:
        return {}
    if not (os.path.exists(tsv_path) and os.path.getsize(tsv_path) > 200):
        n_workers = min(16, max(4, THREADS))
        chunk_size = max(1, (len(cands) + n_workers - 1) // n_workers)
        chunks = [cands[i:i + chunk_size] for i in range(0, len(cands), chunk_size)]
        print(f"[Stage 2] Running parallel Kleborate v3 on {len(cands)} candidates ({len(chunks)} chunks x {n_workers} workers)...", flush=True)
        env = os.environ.copy()
        env["PATH"] = f"{KLEBORATE_BIN}:{env.get('PATH', '')}"

        def run_chunk(idx, chunk):
            cdir = os.path.join(KLEB_DIR, f"chunk_{idx:02d}")
            ctsv = os.path.join(cdir, "klebsiella_pneumo_complex_output.txt")
            if not (os.path.exists(ctsv) and os.path.getsize(ctsv) > 100):
                if os.path.exists(cdir):
                    shutil.rmtree(cdir)
                cmd = [KLEBORATE, "-p", "kpsc", "-o", cdir, "-a"] + [x["fasta_path"] for x in chunk]
                subprocess.run(cmd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
            return ctsv

        chunk_tsvs = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
            futs = [ex.submit(run_chunk, idx, ch) for idx, ch in enumerate(chunks)]
            for fut in concurrent.futures.as_completed(futs):
                chunk_tsvs.append(fut.result())

        os.makedirs(kleb_out, exist_ok=True)
        header = None
        all_lines = []
        for p in sorted(chunk_tsvs):
            if os.path.exists(p):
                with open(p, encoding="utf-8") as f:
                    lines = f.readlines()
                if lines:
                    if header is None:
                        header = lines[0]
                    all_lines.extend(lines[1:])
        if header:
            with open(tsv_path, "w", encoding="utf-8") as fout:
                fout.write(header)
                fout.writelines(all_lines)
        print(f"[Stage 2] Parallel Kleborate v3 finished: {len(all_lines)} verified rows", flush=True)

    verified = {}
    if os.path.exists(tsv_path):
        for r in csv.DictReader(open(tsv_path, encoding="utf-8"), delimiter="\t"):
            strain = r.get("strain", "")
            verified[strain] = {
                "kleb_ST": r.get("ST", ""),
                "kleb_K": r.get("K_locus", ""),
                "kleb_O": r.get("O_locus", ""),
                "kleb_K_conf": r.get("K_locus_confidence", ""),
                "kleb_O_conf": r.get("O_locus_confidence", ""),
            }
    return verified


# ==============================================================================
# STAGE 3: Detect Exact Tract Coordinates & Parallel Base-Pair MUMmer Analysis
# ==============================================================================
def run_mummer_pair(ref_fa, qry_fa, prefix):
    """Run nucmer -> delta-filter -1 -> show-coords & show-snps. Caches results."""
    coords_out = f"{prefix}.coords"
    snps_out = f"{prefix}.snps"
    if os.path.exists(coords_out) and os.path.exists(snps_out):
        return coords_out, snps_out

    env = os.environ.copy()
    env["PATH"] = f"{SNIPPY_BIN}:{GUBBINS_BIN}:{env.get('PATH', '')}"
    subprocess.run([NUCMER, "--maxmatch", "-c", "100", "-l", "20", "-p", prefix, ref_fa, qry_fa],
                   env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    delta = f"{prefix}.delta"
    delta1 = f"{prefix}.1delta"
    with open(delta1, "w", encoding="utf-8") as fout:
        subprocess.run([DELTA_FILTER, "-1", delta], env=env, stdout=fout, stderr=subprocess.DEVNULL, check=True)
    with open(coords_out, "w", encoding="utf-8") as fout:
        subprocess.run([SHOW_COORDS, "-rclT", delta1], env=env, stdout=fout, stderr=subprocess.DEVNULL, check=True)
    with open(snps_out, "w", encoding="utf-8") as fout:
        subprocess.run([SHOW_SNPS, "-ClrT", delta1], env=env, stdout=fout, stderr=subprocess.DEVNULL, check=True)
    for tmp in (delta, delta1):
        if os.path.exists(tmp):
            os.remove(tmp)
    return coords_out, snps_out


def parse_coords_and_snps(coords_path, snps_path, ref_len):
    """Return merged reference intervals, weighted identity, and SNP dict {pos_1based: alt_base}."""
    intervals = []
    # show-coords -rclT skips first 4 header lines
    with open(coords_path, encoding="utf-8") as f:
        lines = f.readlines()
    for line in lines[4:]:
        parts = line.strip().split("\t")
        if len(parts) < 9:
            continue
        try:
            s1, e1 = int(parts[0]), int(parts[1])
            aln_len = int(parts[4])
            pid = float(parts[6])
        except ValueError:
            continue
        if s1 > e1:
            s1, e1 = e1, s1
        intervals.append((s1, e1, aln_len, pid))

    snps = {}  # 1-based ref pos -> alt base (only substitutions, skip indels '.')
    with open(snps_path, encoding="utf-8") as f:
        lines = f.readlines()
    for line in lines[4:]:
        parts = line.strip().split("\t")
        if len(parts) < 4:
            continue
        try:
            pos = int(parts[0])
        except ValueError:
            continue
        ref_b = parts[1].upper()
        alt_b = parts[2].upper()
        if ref_b in "ACGT" and alt_b in "ACGT" and ref_b != alt_b:
            snps[pos] = alt_b
    return intervals, snps


def merge_intervals(iv_list, lo=None, hi=None):
    clipped = []
    for s, e, *_ in iv_list:
        cs = max(s, lo) if lo is not None else s
        ce = min(e, hi) if hi is not None else e
        if cs <= ce:
            clipped.append((cs, ce))
    if not clipped:
        return []
    clipped.sort()
    merged = [clipped[0]]
    for s, e in clipped[1:]:
        ps, pe = merged[-1]
        if s <= pe + 1:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def interval_stats(intervals, snps, lo, hi):
    span = max(1, hi - lo + 1)
    merged = merge_intervals(intervals, lo, hi)
    cov_bp = sum(e - s + 1 for s, e in merged)
    n_snps = sum(1 for p in snps if lo <= p <= hi)
    # Weighted pct_id across overlapping segments
    w_num, w_den = 0.0, 0.0
    for s, e, _, pid in intervals:
        cs, ce = max(s, lo), min(e, hi)
        if cs <= ce:
            ov = ce - cs + 1
            w_num += ov * pid
            w_den += ov
    pct_id = (w_num / w_den) if w_den > 0 else 0.0
    snps_per_kb = (1000.0 * n_snps / cov_bp) if cov_bp > 0 else 0.0
    return {
        "cov_bp": cov_bp,
        "cov_pct": round(100.0 * cov_bp / span, 2),
        "n_snps": n_snps,
        "snps_per_kb": round(snps_per_kb, 4),
        "pct_id": round(pct_id, 4),
    }


def detect_tract_on_kl19_ref(ref_len):
    """Map ancestral ST15-KL24 onto ST15-KL19 closed chr to find exact recombinant tract coordinates on SAMN16770105."""
    prefix = os.path.join(MUMMER_DIR, "CALIB_KL24_vs_KL19ref")
    coords_p, snps_p = run_mummer_pair(REF_KL19, REF_KL24, prefix)
    intervals, snps = parse_coords_and_snps(coords_p, snps_p, ref_len)

    # Bin SNPs into 1 kb windows and find dense recombinant cluster (>= 5 SNPs/kb or gap > 10 kb in K/O region)
    win_snps = Counter((p - 1) // 1000 for p in snps)
    dense_wins = sorted(w for w, c in win_snps.items() if c >= 5)
    # Cluster dense windows separated by <= 40 kb (bridging the non-homologous K/O insertion itself!)
    clusters = []
    for w in dense_wins:
        if not clusters or w - clusters[-1][-1] > 40:
            clusters.append([w])
        else:
            clusters[-1].append(w)
    # Pick the cluster with the highest total SNPs (the K/O recombinant tract!)
    best_cl = max(clusters, key=lambda cl: sum(win_snps[w] for w in cl))
    t_start = best_cl[0] * 1000 + 1
    t_end = (best_cl[-1] + 1) * 1000
    cl_snps = sum(1 for p in snps if t_start <= p <= t_end)
    print(f"[Stage 3] Exact recombinant tract on SAMN16770105 chr ({ref_len:,} bp): "
          f"{t_start:,}..{t_end:,} ({(t_end - t_start + 1)/1000:.1f} kb) | "
          f"{cl_snps}/{len(snps)} SNPs ({100.0*cl_snps/max(1,len(snps)):.1f}%)")
    return t_start, t_end


def analyze_one_genome(item, ref_len, t_start, t_end):
    lbl = item["label"]
    prefix = os.path.join(MUMMER_DIR, lbl)
    coords_p, snps_p = run_mummer_pair(REF_KL19, item["fasta_path"], prefix)
    intervals, snps = parse_coords_and_snps(coords_p, snps_p, ref_len)

    # Full recombinant tract stats
    tract = interval_stats(intervals, snps, t_start, t_end)
    # Split recombinant tract into upstream half & downstream half to detect partial donors (like ST859/ST340)
    t_mid = (t_start + t_end) // 2
    tract_up = interval_stats(intervals, snps, t_start, t_mid)
    tract_dn = interval_stats(intervals, snps, t_mid + 1, t_end)
    # Immediate outside flanks (50 kb left of t_start, 50 kb right of t_end)
    out_left = interval_stats(intervals, snps, max(1, t_start - 50000), max(1, t_start - 1))
    out_right = interval_stats(intervals, snps, min(ref_len, t_end + 1), min(ref_len, t_end + 50000))
    # Background chromosome (everything outside [t_start - 50 kb, t_end + 50 kb])
    bg1 = interval_stats(intervals, snps, 1, max(1, t_start - 50000))
    bg2 = interval_stats(intervals, snps, min(ref_len, t_end + 50000), ref_len)
    bg_cov_bp = bg1["cov_bp"] + bg2["cov_bp"]
    bg_span = max(1, (t_start - 50000) + (ref_len - (t_end + 50000)))
    bg_snps = bg1["n_snps"] + bg2["n_snps"]
    bg_snps_kb = round(1000.0 * bg_snps / max(1, bg_cov_bp), 4)
    bg_id = round((bg1["pct_id"] * bg1["cov_bp"] + bg2["pct_id"] * bg2["cov_bp"]) / max(1, bg_cov_bp), 4)

    # 1 kb sliding-window SNP counts across [t_start - 100 kb, t_end + 100 kb]
    prof_lo = max(0, (t_start - 100000) // 1000)
    prof_hi = min(ref_len // 1000, (t_end + 100000) // 1000)
    win_counts = Counter((p - 1) // 1000 for p in snps if prof_lo * 1000 < p <= (prof_hi + 1) * 1000)
    profile = [(w, win_counts.get(w, 0)) for w in range(prof_lo, prof_hi + 1)]

    # Build consensus bases across recombinant tract for Stage 4 phylogeny
    merged_tract = merge_intervals(intervals, t_start, t_end)
    tract_snps_local = {p - t_start: b for p, b in snps.items() if t_start <= p <= t_end}

    return {
        "item": item,
        "metrics": {
            "label": lbl,
            "group": item["group"],
            "role": item["role"],
            "st_pw": item["st_pw"],
            "biosample": item["biosample"],
            "accession": item["accession"],
            "country": item["country"],
            "year": item["year"],
            "tract_cov_pct": tract["cov_pct"],
            "tract_snps": tract["n_snps"],
            "tract_snps_per_kb": tract["snps_per_kb"],
            "tract_pct_id": tract["pct_id"],
            "tract_up_snps_per_kb": tract_up["snps_per_kb"],
            "tract_up_cov_pct": tract_up["cov_pct"],
            "tract_dn_snps_per_kb": tract_dn["snps_per_kb"],
            "tract_dn_cov_pct": tract_dn["cov_pct"],
            "out_left_50kb_snps_per_kb": out_left["snps_per_kb"],
            "out_right_50kb_snps_per_kb": out_right["snps_per_kb"],
            "bg_cov_pct": round(100.0 * bg_cov_bp / bg_span, 2),
            "bg_snps_per_kb": bg_snps_kb,
            "bg_pct_id": bg_id,
            "ratio_bg_to_tract_snp_density": round(bg_snps_kb / max(0.01, tract["snps_per_kb"]), 2),
        },
        "profile": profile,
        "merged_tract": merged_tract,
        "tract_snps_local": tract_snps_local,
    }


# ==============================================================================
# STAGE 4: Recombinant-Tract Haplotype Phylogeny (Directionality Test)
# ==============================================================================
def build_tract_phylogeny(ref_seq, t_start, t_end, results):
    tract_ref = ref_seq[t_start - 1:t_end]
    L = len(tract_ref)

    # Keep all ST15 controls + candidates with >= 65% coverage across the full recombinant tract
    kept = []
    for r in results:
        m = r["metrics"]
        if m["role"] != "candidate" or m["tract_cov_pct"] >= 65.0:
            kept.append(r)

    if len(kept) < 4:
        print("[Stage 4] Too few high-coverage genomes for tract phylogeny.")
        return None

    print(f"[Stage 4] Building recombinant-tract consensus alignment across {len(kept) + 1} sequences ({L:,} bp)...")
    seqs = {"REF_ST15_KL19__SAMN16770105": list(tract_ref)}
    cov_counts = [1] * L  # reference covers all sites

    for r in kept:
        arr = ["N"] * L
        for s, e in r["merged_tract"]:
            i0 = max(0, s - t_start)
            i1 = min(L, e - t_start + 1)
            arr[i0:i1] = list(tract_ref[i0:i1])
            for idx in range(i0, i1):
                cov_counts[idx] += 1
        for offset, alt_b in r["tract_snps_local"].items():
            if 0 <= offset < L and arr[offset] != "N":
                arr[offset] = alt_b
        seqs[r["metrics"]["label"]] = arr

    # Keep sites covered in >= 90% of sequences and polymorphic (or write full 90%-covered core alignment)
    min_cov = int(0.90 * len(seqs))
    keep_sites = [i for i, c in enumerate(cov_counts) if c >= min_cov and tract_ref[i] in "ACGT"]
    poly_sites = []
    for i in keep_sites:
        bases = {arr[i] for arr in seqs.values() if arr[i] in "ACGT"}
        if len(bases) >= 2:
            poly_sites.append(i)

    aln_path = os.path.join(TREE_DIR, "recomb_tract_core90.aln")
    with open(aln_path, "w", encoding="utf-8") as f:
        for name, arr in seqs.items():
            f.write(f">{name}\n")
            s = "".join(arr[i] for i in keep_sites)
            for j in range(0, len(s), 100):
                f.write(s[j:j + 100] + "\n")

    print(f"[Stage 4] Core90 tract alignment: {len(seqs)} taxa x {len(keep_sites):,} sites ({len(poly_sites):,} polymorphic)")

    if not IQTREE2 or len(poly_sites) < 10:
        print("[Stage 4] IQ-TREE2 not found or <10 polymorphic sites; skipping tree inference.")
        return {"n_taxa": len(seqs), "aln_sites": len(keep_sites), "poly_sites": len(poly_sites), "tree_file": None}

    out_prefix = os.path.join(TREE_DIR, "recomb_tract_ml")
    treefile = f"{out_prefix}.treefile"
    env = os.environ.copy()
    env["PATH"] = f"{GUBBINS_BIN}:{env.get('PATH', '')}"
    nt = str(min(16, max(4, THREADS)))
    cmd = [
        IQTREE2, "-s", aln_path, "-m", "GTR+G", "-B", "1000",
        "-T", nt, "--prefix", out_prefix, "-redo",
    ]
    subprocess.run(cmd, env=env, check=True)

    dst_nwk = "results/summary/step5_recomb_tract_ml.nwk"
    shutil.copyfile(treefile, dst_nwk)
    print(f"[Stage 4] Wrote ML phylogeny -> {dst_nwk}")
    return {"n_taxa": len(seqs), "aln_sites": len(keep_sites), "poly_sites": len(poly_sites), "tree_file": dst_nwk}


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    if not os.path.exists(REF_KL19) or not os.path.exists(REF_KL24):
        sys.exit(f"ERROR: Reference chromosomes not found ({REF_KL19}, {REF_KL24}). Run Step 2a first.")

    pw_data = fetch_pathogenwatch_kl19_ol2a2()
    dedup, census_rows = deduplicate_and_census(pw_data)

    # Query NCBI for all non-ST15 BioSamples in eligible STs
    eligible_sts = set(PRIORITY_STS) | {r["st"] for r in census_rows if r["st"] not in ("15", "UNASSIGNED") and r["n_unique"] >= MIN_ST_COUNT}
    cand_bs = [r["biosample"] for r in dedup if r["st"] in eligible_sts and r["biosample"]]
    ncbi_map = query_ncbi_assemblies(cand_bs)

    selected = select_representatives(dedup, census_rows, ncbi_map)
    avail = download_candidates(selected)
    kleb_ver = verify_candidates_kleborate(avail)

    ref_hdr, ref_seq = read_single_fasta(REF_KL19)
    ref_len = len(ref_seq)
    t_start, t_end = detect_tract_on_kl19_ref(ref_len)

    print(f"[Stage 3] Running parallel MUMmer4 analysis on {len(avail)} genomes using {THREADS} workers...")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(THREADS, 24)) as ex:
        futs = [ex.submit(analyze_one_genome, item, ref_len, t_start, t_end) for item in avail]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            m = res["metrics"]
            kv = kleb_ver.get(m["label"], {})
            m["kleb_ST"] = kv.get("kleb_ST", "ST15" if m["role"] != "candidate" else "")
            m["kleb_K"] = kv.get("kleb_K", "")
            m["kleb_O"] = kv.get("kleb_O", "")
            results.append(res)

    results.sort(key=lambda r: (r["metrics"]["tract_snps_per_kb"], -r["metrics"]["tract_cov_pct"]))

    # Write candidate metrics table
    metric_fields = list(results[0]["metrics"].keys())
    with open("results/summary/step5_candidate_metrics.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=metric_fields, delimiter="\t")
        w.writeheader()
        for r in results:
            w.writerow(r["metrics"])

    # Write 1 kb sliding-window profiles (compact: best 2 per ST group + ST15 controls)
    by_grp = defaultdict(list)
    for r in results:
        by_grp[r["metrics"]["group"]].append(r)

    with open("results/summary/step5_1kb_snp_profiles.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["label", "group", "role", "win_kb", "snps"])
        for grp, rlist in sorted(by_grp.items()):
            rlist.sort(key=lambda r: (r["metrics"]["tract_snps_per_kb"], -r["metrics"]["tract_cov_pct"]))
            for r in rlist[:2]:
                m = r["metrics"]
                for win_kb, cnt in r["profile"]:
                    w.writerow([m["label"], m["group"], m["role"], win_kb, cnt])

    # Stage 4: Recombinant-tract ML phylogeny
    tree_info = build_tract_phylogeny(ref_seq, t_start, t_end, results)

    # Summarize per-ST medians for external candidates (bg_pct_id < 99.5% to flag CG15 SLVs separately)
    st_summary = []
    for grp, rlist in sorted(by_grp.items()):
        ms = [r["metrics"] for r in rlist]
        ms.sort(key=lambda x: x["tract_snps_per_kb"])
        best = ms[0]
        st_summary.append({
            "group": grp,
            "role": best["role"],
            "n_analyzed": len(ms),
            "best_sample": best["biosample"],
            "best_kleb_ST": best["kleb_ST"],
            "best_tract_cov_pct": best["tract_cov_pct"],
            "best_tract_snps": best["tract_snps"],
            "best_tract_snps_per_kb": best["tract_snps_per_kb"],
            "best_tract_pct_id": best["tract_pct_id"],
            "best_tract_up_snps_per_kb": best["tract_up_snps_per_kb"],
            "best_tract_dn_snps_per_kb": best["tract_dn_snps_per_kb"],
            "best_out_left_snps_per_kb": best["out_left_50kb_snps_per_kb"],
            "best_out_right_snps_per_kb": best["out_right_50kb_snps_per_kb"],
            "best_bg_pct_id": best["bg_pct_id"],
            "best_bg_snps_per_kb": best["bg_snps_per_kb"],
            "is_external_non_cg15": best["bg_pct_id"] < 99.5,
        })
    st_summary.sort(key=lambda x: (0 if x["role"] == "candidate" and x["is_external_non_cg15"] else 1, x["best_tract_snps_per_kb"]))

    summary = {
        "query_utc": pw_data["query_utc"],
        "pw_kl19_ol2a2_raw": len(pw_data["records"]),
        "pw_kl19_ol2a2_dedup": len(dedup),
        "ref_kl19_chr": ref_hdr,
        "ref_kl19_len_bp": ref_len,
        "tract_start_bp": t_start,
        "tract_end_bp": t_end,
        "tract_len_bp": t_end - t_start + 1,
        "n_genomes_analyzed": len(results),
        "tree_info": tree_info,
        "top_st_ranking": st_summary,
    }
    json.dump(summary, open("results/summary/step5_summary.json", "w", encoding="utf-8"), indent=2)

    print("\n=== Step 5 Top Non-CG15 Candidate Ranking (Full Recombinant Tract) ===")
    for row in st_summary[:15]:
        flag = "EXT" if row["is_external_non_cg15"] else "CG15/CTRL"
        print(f"  [{flag:9s}] {row['group']:16s} (n={row['n_analyzed']:>2d}) | "
              f"tract={row['best_tract_cov_pct']:5.1f}% cov, {row['best_tract_snps']:>4d} SNPs ({row['best_tract_snps_per_kb']:5.2f}/kb, {row['best_tract_pct_id']:.3f}%) | "
              f"up={row['best_tract_up_snps_per_kb']:4.2f} dn={row['best_tract_dn_snps_per_kb']:4.2f} | "
              f"outL={row['best_out_left_snps_per_kb']:5.1f} outR={row['best_out_right_snps_per_kb']:5.1f} | "
              f"bg={row['best_bg_pct_id']:.2f}% ({row['best_bg_snps_per_kb']:.1f}/kb)")


if __name__ == "__main__":
    main()
