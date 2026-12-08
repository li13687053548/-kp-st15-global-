#!/usr/bin/env python3
"""
Step 5b: Reviewer-proof sensitivity analyses for TreeTime dating and Mugration phylogeography.

Test A (TreeTime clock & deep-root sensitivity, n = 857):
  Prune the 2 basal Norway hyper-recombinant long-branch isolates (SAMEA113605413, SAMEA8948247)
  in addition to Reference + 3 prior extreme outliers, re-run TreeTime molecular clock dating,
  and verify updated root-to-tip R^2, substitution rate, global root age, and all 6 clade tMRCAs + 95% CIs.

Test B (Balanced Continental Subsampling Mugration, 20 replicates x 2 designs):
  - Design A (Equal 3 Major Continents): subsample Asia, Europe, Americas to equal n = 150 each
    (+ all Oceania & Africa), 20 random seeds.
  - Design B (Strict Equal 4 Continents): subsample Asia, Europe, Americas, Oceania to equal n = 35 each
    (+ all Africa), 20 random seeds.
  Re-run `treetime mugration --attribute region` in parallel across replicates and summarize
  Asia's export share, intercontinental transition counts, and ancestral region stability for all 6 clades.
"""

import concurrent.futures
import csv
import json
import os
import random
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
import numpy as np
from Bio import Phylo

sys.setrecursionlimit(20000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

THREADS = int(os.environ.get("THREADS", "16"))
N_REPS = int(os.environ.get("N_REPS", "20"))
CHR_LEN = 5351706

WORK_DIR = "work/step5b"
os.makedirs(WORK_DIR, exist_ok=True)
os.makedirs("results/summary", exist_ok=True)


def write_clean_newick_iterative(tree_obj, out_path):
    stack = [(tree_obj.root, False)]
    parts = {}
    while stack:
        node, visited = stack.pop()
        if not node.clades:
            nm = node.name or ""
            bl = node.branch_length if node.branch_length is not None else 0.0
            parts[id(node)] = f"{nm}:{bl:.6f}"
        elif visited:
            ch_str = ",".join(parts[id(c)] for c in node.clades)
            nm = node.name or ""
            bl = f":{node.branch_length:.6f}" if node.branch_length is not None else ""
            parts[id(node)] = f"({ch_str}){nm}{bl}"
        else:
            stack.append((node, True))
            for c in reversed(node.clades):
                stack.append((c, False))
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(parts[id(tree_obj.root)] + ";\n")


def parse_treetime_dates_and_clock(tt_dir, clade_sets):
    node_dates = {}
    dates_tsv = os.path.join(tt_dir, "dates.tsv")
    if os.path.exists(dates_tsv):
        with open(dates_tsv, encoding="utf-8") as f:
            lines = [l for l in f if not l.startswith("#") and l.strip()]
        for r in csv.DictReader(lines, delimiter="\t"):
            nd = r.get("node", "").strip()
            try:
                num = float(r.get("numeric date", "nan"))
                lo = float(r.get("lower bound", r.get("lower", "nan")))
                hi = float(r.get("upper bound", r.get("upper", "nan")))
                node_dates[nd] = (num, lo, hi)
            except Exception:
                pass

    rate, r2 = None, None
    clk_file = os.path.join(tt_dir, "molecular_clock.txt")
    if os.path.exists(clk_file):
        txt = open(clk_file, encoding="utf-8").read()
        m_r = re.search(r"rate:\s*([0-9.eE+-]+)", txt)
        m_r2 = re.search(r"r\^2:\s*([0-9.eE+-]+)", txt)
        rate = float(m_r.group(1)) if m_r else None
        r2 = float(m_r2.group(1)) if m_r2 else None

    # Load dated tree from timetree.nexus and parse node dates via both name and comment
    t_dated = Phylo.read(os.path.join(tt_dir, "timetree.nexus"), "nexus")

    def extract_node_date(cl):
        # 1. Try direct node name in dates.tsv
        if cl.name and cl.name in node_dates:
            return cl.name, node_dates[cl.name]
        # 2. Try comment string [&date=1990.12]
        if cl.comment:
            m_d = re.search(r"date=([0-9.+-]+)", cl.comment)
            if m_d:
                val = float(m_d.group(1))
                return cl.name or "comment_node", (val, None, None)
        return cl.name or "", None

    # Also compute exact root-to-tip dates from tip dates minus branch lengths as fallback
    tip_date_map = {}
    for nd, tup in node_dates.items():
        if not nd.startswith("NODE_"):
            tip_date_map[nd] = tup[0]

    def calc_node_year_from_tips(cl):
        # Average (tip_year - dist(cl, tip)) across descendant tips with known numeric date
        vals = []
        stack = [(cl, 0.0)]
        while stack:
            u, d = stack.pop()
            if not u.clades:
                if u.name in tip_date_map:
                    vals.append(tip_date_map[u.name] - d)
            else:
                for c in u.clades:
                    stack.append((c, d + (c.branch_length or 0.0)))
        return round(float(np.median(vals)), 2) if vals else None

    root_nm, root_ci = extract_node_date(t_dated.root)
    root_est = round(root_ci[0], 2) if root_ci else calc_node_year_from_tips(t_dated.root)

    clade_out = {}
    for cname, tset in clade_sets.items():
        best = (0.0, None, 0, 0)
        for cl in t_dated.get_nonterminals():
            lvs = {t.name for t in cl.get_terminals()}
            hit = len(lvs & tset)
            if hit == 0:
                continue
            f1 = 2.0 * hit / (len(lvs) + len(tset))
            if f1 > best[0]:
                best = (f1, cl, hit, len(lvs))
        f1, cl, hit, sz = best
        if cl is None:
            continue
        nd_nm, d_ci = extract_node_date(cl)
        yr_est = round(d_ci[0], 2) if d_ci else calc_node_year_from_tips(cl)
        clade_out[cname] = {
            "n_target": len(tset),
            "clade_hits": hit,
            "clade_size": sz,
            "F1": round(f1, 4),
            "mrca_node": nd_nm,
            "tMRCA_year": yr_est,
            "ci_low": round(d_ci[1], 2) if (d_ci and d_ci[1] is not None and not np.isnan(d_ci[1])) else None,
            "ci_high": round(d_ci[2], 2) if (d_ci and d_ci[2] is not None and not np.isnan(d_ci[2])) else None,
        }

    return {
        "clock_rate_subs_per_site_per_year": rate,
        "clock_rate_snps_per_genome_per_year": round(rate * CHR_LEN, 3) if rate else None,
        "root_to_tip_r2": r2,
        "global_root_year": root_est,
        "global_root_ci": [round(x, 2) if (x is not None and not np.isnan(x)) else None for x in root_ci] if root_ci else None,
        "clade_tMRCAs": clade_out,
    }


def run_mugration_replicate(design_name, rep_idx, base_tree_path, sampled_tips, cohort, clade_sets):
    rdir = os.path.join(WORK_DIR, f"mug_{design_name}_r{rep_idx:02d}")
    os.makedirs(rdir, exist_ok=True)
    sub_nwk = os.path.join(rdir, "sub.nwk")
    sub_csv = os.path.join(rdir, "states.csv")
    ann_nex = os.path.join(rdir, "annotated_tree.nexus")

    if not os.path.exists(ann_nex):
        t = Phylo.read(base_tree_path, "newick")
        keep_set = set(sampled_tips)
        for tip in list(t.get_terminals()):
            if tip.name not in keep_set:
                t.prune(tip)
        write_clean_newick_iterative(t, sub_nwk)

        with open(sub_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["name", "region"])
            for s in sorted(keep_set):
                w.writerow([s, cohort[s]["region"]])

        subprocess.run([
            "treetime", "mugration",
            "--tree", sub_nwk,
            "--states", sub_csv,
            "--attribute", "region",
            "--outdir", rdir,
        ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

    # Parse intercontinental transitions and clade ancestral regions
    tm = Phylo.read(ann_nex, "nexus")

    def get_reg(cl):
        if cl.comment:
            m = re.search(r'region="([^"]+)"|region=([^,\]]+)', cl.comment)
            if m:
                return (m.group(1) or m.group(2)).strip()
        if not cl.clades and cl.name in cohort:
            return cohort[cl.name]["region"]
        return None

    trans = Counter()
    stack = [tm.root]
    while stack:
        u = stack.pop()
        ru = get_reg(u)
        for c in u.clades:
            rc = get_reg(c)
            if ru and rc and ru != rc:
                trans[(ru, rc)] += 1
            stack.append(c)

    # Ancestral region of each major clade in this replicate
    clade_anc = {}
    for cname, tset in clade_sets.items():
        sub_tset = tset & set(sampled_tips)
        if len(sub_tset) < 3:
            continue
        best = (0.0, None)
        for cl in tm.get_nonterminals():
            lvs = {x.name for x in cl.get_terminals()}
            hit = len(lvs & sub_tset)
            if hit == 0:
                continue
            f1 = 2.0 * hit / (len(lvs) + len(sub_tset))
            if f1 > best[0]:
                best = (f1, cl)
        if best[1] is not None and best[0] >= 0.7:
            clade_anc[cname] = get_reg(best[1])

    total_events = sum(trans.values())
    by_src = Counter()
    for (src, dst), cnt in trans.items():
        by_src[src] += cnt

    return {
        "design": design_name,
        "rep": rep_idx,
        "n_tips": len(sampled_tips),
        "total_transitions": total_events,
        "asia_out": by_src["Asia"],
        "europe_out": by_src["Europe"],
        "americas_out": by_src["Americas"],
        "oceania_out": by_src["Oceania"],
        "africa_out": by_src["Africa"],
        "asia_export_pct": round(100.0 * by_src["Asia"] / max(1, total_events), 2),
        "europe_export_pct": round(100.0 * by_src["Europe"] / max(1, total_events), 2),
        "americas_export_pct": round(100.0 * by_src["Americas"] / max(1, total_events), 2),
        "asia_to_europe": trans[("Asia", "Europe")],
        "asia_to_americas": trans[("Asia", "Americas")],
        "asia_to_oceania": trans[("Asia", "Oceania")],
        "europe_to_asia": trans[("Europe", "Asia")],
        "americas_to_asia": trans[("Americas", "Asia")],
        "clade_anc": clade_anc,
    }


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)

    cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
    kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}
    kl19_clade = {r["sampleAccession"]: r["kl19_clade"] for r in csv.DictReader(open("results/summary/step2c_kl19_clade_assignments.tsv", encoding="utf-8"), delimiter="\t")}

    tree_in = "results/summary/step2c_st15_ml_recomb_free.nwk"
    aln_in = "work/gubbins/st15.filtered_polymorphic_sites.fasta"

    # ==========================================================================
    # TEST A: TreeTime sensitivity excluding 2 Norway basal hyper-recombinants
    # ==========================================================================
    print("[Test A] Pruning Reference + 3 prior outliers + 2 Norway basal hyper-recombinants...", flush=True)
    t = Phylo.read(tree_in, "newick")
    drop_tips = {"Reference", "SAMN10241275", "SAMN10241276", "SAMN05213496", "SAMEA113605413", "SAMEA8948247"}
    tips_all = {x.name for x in t.get_terminals()}
    for dt in drop_tips:
        if dt in tips_all:
            t.prune(dt)
    kept_tips = {x.name for x in t.get_terminals()}
    print(f"[Test A] Retained tips: {len(kept_tips)}", flush=True)

    clean_nwk = os.path.join(WORK_DIR, "st15_no_norway2.nwk")
    clean_aln = os.path.join(WORK_DIR, "st15_no_norway2.fasta")
    meta_csv = os.path.join(WORK_DIR, "st15_no_norway2_dates.csv")
    write_clean_newick_iterative(t, clean_nwk)

    with open(aln_in, encoding="utf-8") as fin, open(clean_aln, "w", encoding="utf-8") as fout:
        keep = False
        for line in fin:
            if line.startswith(">"):
                nm = line[1:].strip().split()[0]
                keep = nm in kept_tips
                if keep:
                    fout.write(f">{nm}\n")
            elif keep:
                fout.write(line)

    with open(meta_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["name", "date", "region", "country"])
        for sid in sorted(kept_tips):
            c = cohort[sid]
            w.writerow([sid, f"{int(c['year']) + 0.5:.1f}", c["region"], c["country_iso2"]])

    tt_sens_dir = os.path.join(WORK_DIR, "treetime_no_norway2")
    if not os.path.exists(os.path.join(tt_sens_dir, "timetree.nexus")):
        print("[Test A] Running TreeTime dating (no 2 Norway basal outliers)...", flush=True)
        subprocess.run([
            "treetime",
            "--tree", clean_nwk,
            "--aln", clean_aln,
            "--dates", meta_csv,
            "--sequence-length", str(CHR_LEN),
            "--reroot", "least-squares",
            "--clock-filter", "3",
            "--confidence",
            "--outdir", tt_sens_dir,
        ], check=True)

    clade_sets = {
        "ST15-KL112": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL112"},
        "ST15-KL19_all": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL19"},
        "ST15-KL19_Clade1": {s for s in kept_tips if kl19_clade.get(s) == "KL19-Clade1"},
        "ST15-KL19_Clade2": {s for s in kept_tips if kl19_clade.get(s) == "KL19-Clade2"},
        "ST15-KL10": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL10"},
        "ST15-KL28": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL28"},
        "ST15-KL48": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL48"},
    }

    test_a_res = parse_treetime_dates_and_clock(tt_sens_dir, clade_sets)
    test_a_res["n_tips"] = len(kept_tips)
    test_a_res["pruned_tips"] = sorted(drop_tips)
    print(f"[Test A] Clock rate={test_a_res['clock_rate_subs_per_site_per_year']} "
          f"({test_a_res['clock_rate_snps_per_genome_per_year']} SNPs/yr), "
          f"R^2={test_a_res['root_to_tip_r2']}, root_year={test_a_res['global_root_year']}", flush=True)
    for cname, info in test_a_res["clade_tMRCAs"].items():
        print(f"    {cname:18s}: tMRCA={info['tMRCA_year']} (95% CI: {info['ci_low']}..{info['ci_high']}), F1={info['F1']}", flush=True)

    # Also re-parse original Step 4a TreeTime dating with exact non-null CIs for direct comparison!
    orig_tt_dir = "work/treetime/dating"
    orig_res = parse_treetime_dates_and_clock(orig_tt_dir, clade_sets) if os.path.exists(os.path.join(orig_tt_dir, "timetree.nexus")) else None

    # Prepare clean dated Newick from Test A for Test B mugration subsampling
    base_dated_nwk = os.path.join(WORK_DIR, "st15_no_norway2_dated.nwk")
    t_dnex = Phylo.read(os.path.join(tt_sens_dir, "timetree.nexus"), "nexus")
    write_clean_newick_iterative(t_dnex, base_dated_nwk)

    # ==========================================================================
    # TEST B: Balanced Continental Subsampling Mugration (20 replicates x 2 designs)
    # ==========================================================================
    by_reg = defaultdict(list)
    for s in sorted(kept_tips):
        by_reg[cohort[s]["region"]].append(s)
    reg_counts = {k: len(v) for k, v in sorted(by_reg.items())}
    print(f"\n[Test B] Full dated tree continent counts (n={len(kept_tips)}): {reg_counts}", flush=True)

    cap_3major = min(len(by_reg["Asia"]), len(by_reg["Europe"]), len(by_reg["Americas"]), 150)
    cap_4cont = min(len(by_reg["Asia"]), len(by_reg["Europe"]), len(by_reg["Americas"]), len(by_reg["Oceania"]), 35)

    jobs = []
    for design_name, cap_map in [
        (f"equal_3major_n{cap_3major}", {"Asia": cap_3major, "Europe": cap_3major, "Americas": cap_3major}),
        (f"equal_4cont_n{cap_4cont}", {"Asia": cap_4cont, "Europe": cap_4cont, "Americas": cap_4cont, "Oceania": cap_4cont}),
    ]:
        for rep in range(1, N_REPS + 1):
            rng = random.Random(202600 + rep * 17 + (0 if "3major" in design_name else 1000))
            sampled = []
            for reg, pool in sorted(by_reg.items()):
                cap = cap_map.get(reg)
                if cap is not None and len(pool) > cap:
                    sampled.extend(rng.sample(pool, cap))
                else:
                    sampled.extend(pool)
            jobs.append((design_name, rep, sampled))

    print(f"[Test B] Running {len(jobs)} balanced mugration replicates across {min(THREADS, 16)} workers...", flush=True)
    rep_results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(THREADS, 16)) as ex:
        futs = [ex.submit(run_mugration_replicate, d, r, base_dated_nwk, s, cohort, clade_sets) for d, r, s in jobs]
        for fut in concurrent.futures.as_completed(futs):
            rep_results.append(fut.result())

    rep_results.sort(key=lambda x: (x["design"], x["rep"]))

    # Write per-replicate TSV
    tsv_cols = [
        "design", "rep", "n_tips", "total_transitions",
        "asia_out", "europe_out", "americas_out", "oceania_out", "africa_out",
        "asia_export_pct", "europe_export_pct", "americas_export_pct",
        "asia_to_europe", "asia_to_americas", "asia_to_oceania", "europe_to_asia", "americas_to_asia",
    ]
    with open("results/summary/step5b_mugration_subsampling_replicates.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=tsv_cols, delimiter="\t")
        w.writeheader()
        for r in rep_results:
            w.writerow({k: r[k] for k in tsv_cols})

    # Aggregate summaries per design
    design_summaries = {}
    for dname in sorted({r["design"] for r in rep_results}):
        sub = [r for r in rep_results if r["design"] == dname]
        def stat_block(key):
            arr = np.array([r[key] for r in sub], dtype=float)
            return {
                "mean": round(float(np.mean(arr)), 2),
                "sd": round(float(np.std(arr, ddof=1)), 2) if len(arr) > 1 else 0.0,
                "median": round(float(np.median(arr)), 2),
                "iqr": [round(float(np.percentile(arr, 25)), 2), round(float(np.percentile(arr, 75)), 2)],
                "min": round(float(np.min(arr)), 2),
                "max": round(float(np.max(arr)), 2),
            }

        anc_votes = {}
        for cname in clade_sets:
            votes = Counter(r["clade_anc"].get(cname) for r in sub if r["clade_anc"].get(cname))
            if votes:
                anc_votes[cname] = dict(votes.most_common())

        design_summaries[dname] = {
            "n_replicates": len(sub),
            "n_tips_per_rep": sub[0]["n_tips"],
            "total_transitions": stat_block("total_transitions"),
            "asia_export_pct": stat_block("asia_export_pct"),
            "europe_export_pct": stat_block("europe_export_pct"),
            "americas_export_pct": stat_block("americas_export_pct"),
            "asia_to_europe": stat_block("asia_to_europe"),
            "asia_to_americas": stat_block("asia_to_americas"),
            "europe_to_asia": stat_block("europe_to_asia"),
            "clade_ancestral_region_votes": anc_votes,
        }
        print(f"\n=== Design: {dname} ({len(sub)} reps, n={sub[0]['n_tips']} tips) ===", flush=True)
        print(f"  Asia export share:     {design_summaries[dname]['asia_export_pct']['mean']:.1f}% ± {design_summaries[dname]['asia_export_pct']['sd']:.1f}% "
              f"(median {design_summaries[dname]['asia_export_pct']['median']:.1f}%, IQR {design_summaries[dname]['asia_export_pct']['iqr']})", flush=True)
        print(f"  Europe export share:   {design_summaries[dname]['europe_export_pct']['mean']:.1f}% ± {design_summaries[dname]['europe_export_pct']['sd']:.1f}%", flush=True)
        print(f"  Americas export share: {design_summaries[dname]['americas_export_pct']['mean']:.1f}% ± {design_summaries[dname]['americas_export_pct']['sd']:.1f}%", flush=True)
        print(f"  Asia->EU vs EU->Asia:  {design_summaries[dname]['asia_to_europe']['mean']:.1f} vs {design_summaries[dname]['europe_to_asia']['mean']:.1f}", flush=True)
        print(f"  Clade ancestral votes: {anc_votes}", flush=True)

    out_json = {
        "full_continent_counts_n857": reg_counts,
        "original_treetime_n859_reparsed": orig_res,
        "sensitivity_treetime_no_norway2_n857": test_a_res,
        "balanced_mugration_subsampling": design_summaries,
    }
    json.dump(out_json, open("results/summary/step5b_treetime_mugration_sensitivity.json", "w", encoding="utf-8"), indent=2)
    print("\n[DONE] Saved results/summary/step5b_treetime_mugration_sensitivity.json", flush=True)


if __name__ == "__main__":
    main()
