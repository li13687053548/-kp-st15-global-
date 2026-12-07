import concurrent.futures
import csv
import json
import os
import re
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter

ROOT = r"C:\Users\LP\AppData\Roaming\Orbital\scratch\kp-st15-global"
IN_1049 = r"C:\Users\LP\AppData\Roaming\Orbital\scratch\st15_locked_1049_cohort.tsv"
OUT_COHORT = os.path.join(ROOT, "cohort", "st15_locked_1031_qc_pass.tsv")
OUT_GENO_TSV = os.path.join(ROOT, "results", "summary", "step1_st15_1031_genotypes_and_ncbi.tsv")
OUT_SUMMARY_JSON = os.path.join(ROOT, "results", "summary", "step1_st15_1031_summary.json")
RAW_CACHE = os.path.join(ROOT, "work", "pw_reports_1031.jsonl")

os.makedirs(os.path.join(ROOT, "cohort"), exist_ok=True)
os.makedirs(os.path.join(ROOT, "results", "summary"), exist_ok=True)
os.makedirs(os.path.join(ROOT, "work"), exist_ok=True)


def get_texts(n):
    if isinstance(n, str):
        return [n]
    if isinstance(n, dict):
        if n.get("type") == "text":
            return [n.get("value", "")]
        res = []
        for ch in n.get("children", []):
            res.extend(get_texts(ch))
        return res
    if isinstance(n, list):
        res = []
        for ch in n:
            res.extend(get_texts(ch))
        return res
    return []


def collect_tables(node, out):
    if isinstance(node, dict):
        if node.get("tagName") == "table":
            trows = []
            def walk_tr(x):
                if isinstance(x, dict):
                    if x.get("tagName") == "tr":
                        cells = []
                        for ch in x.get("children", []):
                            if isinstance(ch, dict) and ch.get("tagName") in ("td", "th"):
                                cells.append(" ".join("".join(get_texts(ch)).split()))
                        if cells:
                            trows.append(cells)
                        return
                    for ch in x.get("children", []):
                        walk_tr(ch)
                elif isinstance(x, list):
                    for ch in x:
                        walk_tr(ch)
            walk_tr(node)
            out.append(trows)
            return
        for ch in node.get("children", []):
            collect_tables(ch, out)
    elif isinstance(node, list):
        for ch in node:
            collect_tables(ch, out)


def collect_kv_pairs(node, out):
    """Extract <dt>/<dd> or label/value pairs from HAST."""
    if isinstance(node, dict):
        children = node.get("children", [])
        if node.get("tagName") == "dl":
            k = None
            for ch in children:
                if isinstance(ch, dict):
                    tg = ch.get("tagName")
                    val = " ".join("".join(get_texts(ch)).split())
                    if tg == "dt":
                        k = val
                    elif tg == "dd" and k is not None:
                        out[k] = val
                        k = None
        for ch in children:
            collect_kv_pairs(ch, out)
    elif isinstance(node, list):
        for ch in node:
            collect_kv_pairs(ch, out)


def parse_report(uuid, rep):
    ast = rep.get("reportAST", [])
    full_sec_texts = [" ".join("".join(get_texts(s)).split()) for s in ast]

    # Identify sections dynamically by heading text
    sec_typing = ""
    sec_amr = None
    sec_plasmid = None
    sec_vir = None
    sec_vir_txt = ""
    for s, txt in zip(ast, full_sec_texts):
        if "Core (cgMLST) lineage" in txt or "LIN code" in txt or "Sublineage" in txt:
            sec_typing = txt
        if "Kleborate AMR" in txt or "Drug/Class" in txt:
            sec_amr = s
        if "Plasmid Inc types" in txt or "PlasmidFinder" in txt:
            sec_plasmid = s
        if "Virulence score" in txt or "Yersiniabactin" in txt:
            sec_vir = s
            sec_vir_txt = txt

    # Typing: Pasteur Sublineage, Clonal group, LIN code
    m_sl = re.search(r"Sublineage\s+(\S+)", sec_typing)
    m_cg = re.search(r"Clonal group\s+(\S+)", sec_typing)
    m_lin = re.search(r"LIN code\s+([0-9_]+)", sec_typing)
    sublineage = m_sl.group(1) if m_sl else ""
    clonal_group = m_cg.group(1) if m_cg else ""
    lin_code = m_lin.group(1) if m_lin else ""

    # AMR table
    amr_map = {}
    if sec_amr is not None:
        tables = []
        collect_tables(sec_amr, tables)
        for tbl in tables:
            if tbl and tbl[0][:2] == ["Drug/Class", "Resistance Determinants"]:
                for tr in tbl[1:]:
                    if len(tr) >= 2:
                        amr_map[tr[0]] = "" if tr[1].strip().lower() == "none found" else tr[1].strip()

    # PlasmidFinder table
    inc_types = []
    if sec_plasmid is not None:
        tables = []
        collect_tables(sec_plasmid, tables)
        for tbl in tables:
            if tbl and tbl[0] and "Inc" in tbl[0][0]:
                for tr in tbl[1:]:
                    if tr and tr[0]:
                        inc_types.append(tr[0].strip())
    # Deduplicate preserving sorted order
    inc_unique = sorted(set(inc_types))

    # Virulence score, Hypermucoidy, and loci table
    m_vs = re.search(r"Virulence score\s+(\d+)", sec_vir_txt)
    vir_score = m_vs.group(1) if m_vs else ""
    m_hm = re.search(r"Hypermucoidy\s*\(RmpADC\s*/\s*rmpA2\)\s*(.+?)\s+Factor\s+Lineage", sec_vir_txt)
    hypermucoidy = m_hm.group(1).strip() if m_hm else ""

    vir_loci = {}
    if sec_vir is not None:
        tables = []
        collect_tables(sec_vir, tables)
        for tbl in tables:
            if tbl and tbl[0][:2] == ["Factor", "Lineage"]:
                for tr in tbl[1:]:
                    if len(tr) >= 2:
                        val = tr[1].strip()
                        st = tr[2].strip() if len(tr) >= 3 else ""
                        vir_loci[tr[0].strip()] = "" if val == "-" else (f"{val} ({st})" if st and st != "-" else val)

    return {
        "uuid": uuid,
        "pasteur_sublineage": sublineage,
        "pasteur_cg": clonal_group,
        "pasteur_lin_code": lin_code,
        "amr_carbapenems": amr_map.get("Carbapenems", ""),
        "amr_ceph3": amr_map.get("Cephalosporins (3rd gen.)", ""),
        "amr_colistin": amr_map.get("Colistin", ""),
        "amr_fluoroquinolones": amr_map.get("Fluoroquinolones", ""),
        "amr_aminoglycosides": amr_map.get("Aminoglycosides", ""),
        "amr_tetracyclines": amr_map.get("Tetracyclines", ""),
        "amr_sulfonamides": amr_map.get("Sulfonamides", ""),
        "amr_trimethoprim": amr_map.get("Trimethoprim", ""),
        "amr_phenicols": amr_map.get("Phenicols", ""),
        "amr_fosfomycin": amr_map.get("Fosfomycin", ""),
        "amr_macrolides": amr_map.get("Macrolides", ""),
        "amr_all_classes_json": json.dumps({k: v for k, v in amr_map.items() if v}, ensure_ascii=False),
        "plasmid_inc_types": ";".join(inc_unique),
        "plasmid_inc_count": len(inc_unique),
        "virulence_score": vir_score,
        "hypermucoidy_rmp": hypermucoidy,
        "vir_yersiniabactin": vir_loci.get("Yersiniabactin", ""),
        "vir_colibactin": vir_loci.get("Colibactin", ""),
        "vir_aerobactin": vir_loci.get("Aerobactin", ""),
        "vir_salmochelin": vir_loci.get("Salmochelin", ""),
    }


def fetch_report(uuid):
    url = f"https://pathogen.watch/api/genomes/report?id={uuid}"
    delay = 0.5
    for _ in range(6):
        req = urllib.request.Request(url, headers={"User-Agent": "AcademicResearchAudit/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                rep = json.loads(resp.read().decode("utf-8"))
                return ("ok", uuid, parse_report(uuid, rep))
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(delay)
                delay = min(delay * 2, 16.0)
                continue
            return ("err", uuid, f"HTTP {e.code}")
        except Exception:
            time.sleep(delay)
            delay = min(delay * 2, 16.0)
    return ("err", uuid, "max retries")


def query_ncbi_assemblies(biosamples):
    """Map BioSample accessions -> NCBI Assembly (GCA_/GCF_) using NCBI Datasets v2 REST API (public, fast batch POST)."""
    result = {}
    url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/dataset_report"
    batch_size = 100
    for i in range(0, len(biosamples), batch_size):
        batch = biosamples[i:i + batch_size]
        # Use GET with biosample_accession query or POST filters? NCBI Datasets v2 supports POST /genome/biosample/dataset_report
        post_url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/biosample/dataset_report"
        payload = json.dumps({"accessions": batch, "page_size": 1000}).encode("utf-8")
        req = urllib.request.Request(post_url, data=payload, headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "AcademicResearchAudit/1.0",
        })
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            for rep in data.get("reports", []):
                acc = rep.get("accession", "")
                bs = rep.get("assembly_info", {}).get("biosample", {}).get("accession", "")
                lvl = rep.get("assembly_info", {}).get("assembly_level", "")
                if bs and acc:
                    prev = result.get(bs)
                    # Prefer GCF over GCA, and Complete Genome over Contig
                    rank_new = (1 if acc.startswith("GCF_") else 0, 1 if lvl == "Complete Genome" else 0)
                    rank_old = (1 if prev[0].startswith("GCF_") else 0, 1 if prev[1] == "Complete Genome" else 0) if prev else (-1, -1)
                    if rank_new > rank_old:
                        result[bs] = (acc, lvl)
        except Exception as e:
            print(f"NCBI batch {i}-{i+len(batch)} ERR: {e}", flush=True)
        time.sleep(0.25)
    return result


def classify_carbapenemase(s):
    if not s:
        return "None"
    sl = s.upper()
    hits = []
    for fam in ["KPC", "NDM", "OXA-48", "OXA-181", "OXA-232", "OXA-244", "VIM", "IMP", "GES", "IMI"]:
        if fam in sl:
            hits.append(fam)
    if hits:
        return "+".join(hits)
    if "OMPK" in sl:
        return "Porin_only"
    return "Other"


def main():
    # 1. Lock 1,031 QC-pass cohort
    all_1049 = list(csv.DictReader(open(IN_1049, encoding="utf-8"), delimiter="\t"))
    cohort = [r for r in all_1049 if r["qc"] == "True"]
    assert len(cohort) == 1031, f"Expected 1031, got {len(cohort)}"
    with open(OUT_COHORT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(cohort[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cohort)
    print(f"Locked cohort saved: {len(cohort)} QC-pass ST15 genomes -> {OUT_COHORT}", flush=True)

    # 2. Fetch all 1,031 Pathogenwatch reports (with resume cache)
    parsed = {}
    if os.path.exists(RAW_CACHE):
        with open(RAW_CACHE, "r", encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    obj = json.loads(line)
                    parsed[obj["uuid"]] = obj
    todo = [r["uuid"] for r in cohort if r["uuid"] not in parsed]
    print(f"Pathogenwatch reports: cached={len(parsed)}, todo={len(todo)}", flush=True)

    if todo:
        lock = threading.Lock()
        t0 = time.time()
        ok_n = err_n = 0
        with open(RAW_CACHE, "a", encoding="utf-8") as out_f:
            with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
                futs = {ex.submit(fetch_report, u): u for u in todo}
                for fut in concurrent.futures.as_completed(futs):
                    st, u, payload = fut.result()
                    with lock:
                        if st == "ok":
                            parsed[u] = payload
                            out_f.write(json.dumps(payload, ensure_ascii=False) + "\n")
                            ok_n += 1
                        else:
                            err_n += 1
                            print(f"  ERR {u}: {payload}", flush=True)
                        done_n = ok_n + err_n
                        if done_n % 200 == 0 or done_n == len(todo):
                            out_f.flush()
                            print(f"  Reports progress: {len(parsed)}/{len(cohort)} ({done_n/(time.time()-t0):.1f} rec/s)", flush=True)
        print(f"Reports done: ok={ok_n}, err={err_n} in {time.time()-t0:.1f}s", flush=True)

    # 3. Check NCBI Assembly availability for all 1,031 BioSamples
    t1 = time.time()
    biosamples = [r["sampleAccession"] for r in cohort]
    ncbi_map = query_ncbi_assemblies(biosamples)
    print(f"NCBI Datasets v2 Assembly check done in {time.time()-t1:.1f}s: matched {len(ncbi_map)}/{len(biosamples)}", flush=True)

    # 4. Merge and write master table
    merged = []
    for r in cohort:
        g = parsed.get(r["uuid"], {})
        acc, lvl = ncbi_map.get(r["sampleAccession"], ("", ""))
        row = dict(r)
        row.update({k: v for k, v in g.items() if k != "uuid"})
        row["carbapenemase_family"] = classify_carbapenemase(row.get("amr_carbapenems", ""))
        row["ncbi_assembly_accession"] = acc
        row["ncbi_assembly_level"] = lvl
        merged.append(row)

    with open(OUT_GENO_TSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(merged[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(merged)

    # 5. Summarize by overall & top 4 K-loci (KL112, KL24, KL19, KL10)
    def summarize_group(grp):
        n = len(grp)
        carb = Counter(x["carbapenemase_family"] for x in grp)
        has_cpase = sum(x["carbapenemase_family"] not in ("None", "Porin_only") for x in grp)
        has_esbl = sum("CTX-M" in x.get("amr_ceph3", "") or "SHV-" in x.get("amr_ceph3", "") for x in grp)
        has_colistin = sum(bool(x.get("amr_colistin", "")) for x in grp)
        vs = Counter(x.get("virulence_score", "") for x in grp)
        has_iuc = sum(bool(x.get("vir_aerobactin", "")) for x in grp)
        has_iro = sum(bool(x.get("vir_salmochelin", "")) for x in grp)
        has_ybt = sum(bool(x.get("vir_yersiniabactin", "")) for x in grp)
        has_rmp = sum(x.get("hypermucoidy_rmp", "") not in ("", "- / -", "-") for x in grp)
        has_cpase_and_iuc = sum((x["carbapenemase_family"] not in ("None", "Porin_only")) and bool(x.get("vir_aerobactin", "")) for x in grp)
        inc_cnt = Counter()
        for x in grp:
            for it in (x.get("plasmid_inc_types") or "").split(";"):
                if it:
                    inc_cnt[it] += 1
        lin_prefix = Counter("_".join((x.get("pasteur_lin_code") or "").split("_")[:5]) for x in grp if x.get("pasteur_lin_code"))
        ncbi_ok = sum(bool(x["ncbi_assembly_accession"]) for x in grp)
        ncbi_complete = sum(x["ncbi_assembly_level"] == "Complete Genome" for x in grp)
        return {
            "N": n,
            "ncbi_assembly_available": ncbi_ok,
            "ncbi_complete_genome": ncbi_complete,
            "carbapenemase_any": has_cpase,
            "carbapenemase_breakdown": dict(carb.most_common(10)),
            "esbl_ceph3": has_esbl,
            "colistin_det": has_colistin,
            "virulence_score_dist": dict(sorted(vs.items())),
            "ybt_pos": has_ybt,
            "iuc_pos": has_iuc,
            "iro_pos": has_iro,
            "rmp_pos": has_rmp,
            "convergent_cpase_plus_iuc": has_cpase_and_iuc,
            "top_plasmid_inc": inc_cnt.most_common(10),
            "top_lin_prefix5": lin_prefix.most_common(8),
        }

    summary = {
        "cohort_N": len(merged),
        "reports_parsed": len(parsed),
        "overall": summarize_group(merged),
        "by_top_KL": {
            kl: summarize_group([x for x in merged if x["kaptiveK"] == kl])
            for kl in ["KL112", "KL24", "KL19", "KL10", "KL48", "KL28"]
        },
        "lin_code_nonempty": sum(bool(x.get("pasteur_lin_code")) for x in merged),
    }

    with open(OUT_SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n=== STEP 1 SUMMARY ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
