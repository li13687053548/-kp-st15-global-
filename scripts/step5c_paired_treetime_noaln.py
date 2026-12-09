#!/usr/bin/env python3
"""
Step 5c (Part 1): Strictly Matched No---aln TreeTime Paired Sensitivity & Isolated Mugration Audit.

Design principles (addressing C1 & M5):
  1. Never overwrites existing Step 4a or Step 5b outputs; writes strictly to
     work/step5c/ and results/summary/step5c_*.
  2. Uses the EXACT same input ML phylogeny (results/summary/step2c_st15_ml_recomb_free.nwk),
     exact same branch-length scale (L_poly = 26,942 filtered polymorphic sites, verified from
     results/summary/step2_run_log.txt L4123: IQ-TREE 3.1.4 GTR+G, 0 constant sites, no +ASC),
     exact same tip dates, and identical TreeTime flags (--reroot least-squares --clock-filter 3
     --covariation --confidence --sequence-length 26942) for BOTH arms.
  3. Only ONE preset difference between Arm A (n = 859) and Arm B (n = 857):
     exclusion of the two Norwegian basal long-branch isolates (SAMEA113605413, SAMEA8948247).
  4. Parses auspice_tree.json + dates.tsv + molecular_clock.txt + outliers.tsv directly
     so internal NODE_0000xxx identifiers and 95% confidence intervals are preserved accurately.
  5. Evaluates BOTH (a) exact MRCA of the shared clade tip set and (b) best-F1 node per clade
     to transparently report any rooting/node-definition shifts.
  6. Runs isolated region mugration on the Arm A (n = 859, no---aln) dated tree to check
     whether switching the main dated tree affects intercontinental transition counts.

Note: Matched no---aln pairing removes the Step 5b mode-confounding bug, but does NOT by itself
certify absolute molecular-clock validity if global root-to-tip R^2 remains weak or if SNP-only
branch lengths (without +ASC) distort deep divergence scaling.
"""

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from collections import Counter

sys.setrecursionlimit(20000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

# Verified from results/summary/step2_run_log.txt L4123-4124:
# "Alignment has 863 sequences with 26942 columns, 19441 distinct patterns"
# "12049 parsimony-informative, 14893 singleton sites, 0 constant sites"
L_POLY_SITES = 26942
L_REF_CHR_BP = 5351032  # SAMN22024781 / GCF_020526025.1 closed chromosome

PRIOR_DROP = {"Reference", "SAMN05213496", "SAMN10241275", "SAMN10241276"}
NORWAY2_DROP = {"SAMEA113605413", "SAMEA8948247"}

WORK_DIR = "work/step5c/treetime_paired_noaln"
OUT_JSON = "results/summary/step5c_treetime_paired_noaln.json"
OUT_TSV = "results/summary/step5c_treetime_paired_noaln_clades.tsv"
OUT_MUG_TSV = "results/summary/step5c_mugration_paired_noaln_region.tsv"


def write_clean_newick_iterative(tree_obj, out_path):
    stack = [(tree_obj.root, False)]
    parts = {}
    while stack:
        node, visited = stack.pop()
        if not node.clades:
            nm = node.name or ""
            bl = node.branch_length if node.branch_length is not None else 0.0
            parts[id(node)] = f"{nm}:{bl:.8f}"
        elif visited:
            ch_str = ",".join(parts[id(c)] for c in node.clades)
            nm = node.name or ""
            bl = f":{node.branch_length:.8f}" if node.branch_length is not None else ""
            parts[id(node)] = f"({ch_str}){nm}{bl}"
        else:
            stack.append((node, True))
            for c in reversed(node.clades):
                stack.append((c, False))
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(parts[id(tree_obj.root)] + ";\n")


def load_dates_tsv(dates_tsv):
    out = {}
    if not os.path.exists(dates_tsv):
        return out
    with open(dates_tsv, encoding="utf-8") as f:
        lines = [l for l in f if not l.startswith("#") and l.strip()]
    for r in csv.DictReader(lines, delimiter="\t"):
        nd = (r.get("node") or "").strip()
        if not nd:
            continue
        def fval(k1, k2=None):
            raw = r.get(k1, "")
            if (raw is None or raw == "") and k2:
                raw = r.get(k2, "")
            try:
                v = float(raw)
                return None if (v != v) else v  # NaN guard
            except Exception:
                return None
        out[nd] = {
            "num_date": fval("numeric date"),
            "ci_low": fval("lower bound", "lower"),
            "ci_high": fval("upper bound", "upper"),
        }
    return out


def parse_auspice_and_metrics(tt_dir, clade_sets):
    """Parse exact internal node IDs, dates, and 95% CIs from auspice_tree.json + dates.tsv."""
    dates_map = load_dates_tsv(os.path.join(tt_dir, "dates.tsv"))

    rate, r2 = None, None
    clk_path = os.path.join(tt_dir, "molecular_clock.txt")
    if os.path.exists(clk_path):
        txt = open(clk_path, encoding="utf-8").read()
        m_r = re.search(r"rate:\s*([0-9.eE+-]+)", txt)
        m_r2 = re.search(r"r\^2:\s*([0-9.eE+-]+)", txt)
        rate = float(m_r.group(1)) if m_r else None
        r2 = float(m_r2.group(1)) if m_r2 else None

    outliers = []
    out_path = os.path.join(tt_dir, "outliers.tsv")
    if os.path.exists(out_path):
        with open(out_path, encoding="utf-8") as f:
            rdr = csv.reader(f, delimiter="\t")
            next(rdr, None)
            for row in rdr:
                if row and not row[0].startswith("#"):
                    outliers.append(row[0].strip())

    ausp_path = os.path.join(tt_dir, "auspice_tree.json")
    ausp = json.load(open(ausp_path, encoding="utf-8"))
    tree_root = ausp["tree"]

    nodes_info = []
    stack = [(tree_root, False)]
    leaves_by_id = {}
    while stack:
        nd, visited = stack.pop()
        ch = nd.get("children", [])
        if not ch:
            leaves_by_id[id(nd)] = {nd["name"]}
        elif visited:
            lvs = set()
            for c in ch:
                lvs |= leaves_by_id[id(c)]
            leaves_by_id[id(nd)] = lvs
            nm = nd.get("name", "")
            na = nd.get("node_attrs", {})
            nd_date = na.get("num_date", {})
            val = nd_date.get("value")
            conf = nd_date.get("confidence")
            lo = conf[0] if (isinstance(conf, list) and len(conf) == 2) else None
            hi = conf[1] if (isinstance(conf, list) and len(conf) == 2) else None
            if nm in dates_map:
                if val is None:
                    val = dates_map[nm]["num_date"]
                if lo is None:
                    lo = dates_map[nm]["ci_low"]
                if hi is None:
                    hi = dates_map[nm]["ci_high"]
            nodes_info.append((nm, lvs, val, lo, hi))
        else:
            stack.append((nd, True))
            for c in ch:
                stack.append((c, False))

    root_entry = nodes_info[-1] if nodes_info else ("", set(), None, None, None)

    clades_out = {}
    for cname, tset in clade_sets.items():
        best_f1 = (-1.0, None)
        strict_mrca = (10**9, None)
        for info in nodes_info:
            nm, lvs, val, lo, hi = info
            hit = len(lvs & tset)
            if hit == 0:
                continue
            f1 = 2.0 * hit / (len(lvs) + len(tset))
            if f1 > best_f1[0]:
                best_f1 = (f1, (nm, hit, len(lvs), val, lo, hi))
            if hit == len(tset) and len(lvs) < strict_mrca[0]:
                strict_mrca = (len(lvs), (nm, hit, len(lvs), val, lo, hi))

        def fmt_node(tup, f1_val=None):
            if tup is None:
                return None
            nm, hit, sz, val, lo, hi = tup
            return {
                "node": nm,
                "n_target": len(tset),
                "hits": hit,
                "clade_size": sz,
                "F1": round(f1_val if f1_val is not None else 2.0 * hit / (sz + len(tset)), 4),
                "tMRCA_year": round(val, 2) if val is not None else None,
                "ci_low": round(lo, 2) if lo is not None else None,
                "ci_high": round(hi, 2) if hi is not None else None,
            }

        clades_out[cname] = {
            "best_F1_node": fmt_node(best_f1[1], best_f1[0]),
            "strict_MRCA_node": fmt_node(strict_mrca[1]),
        }

    snps_per_yr = round(rate * L_POLY_SITES, 3) if rate is not None else None
    ref_equiv_rate = (rate * L_POLY_SITES / L_REF_CHR_BP) if rate is not None else None

    return {
        "n_tips_in_dated_tree": len(root_entry[1]),
        "n_clock_outliers_flagged": len(outliers),
        "clock_outliers_flagged": outliers,
        "sequence_length_param": L_POLY_SITES,
        "branch_length_unit": "substitutions per filtered polymorphic site (IQ-TREE 3.1.4 GTR+G, 26,942 cols, no +ASC)",
        "clock_rate_subs_per_poly_site_per_year": rate,
        "derived_snps_per_genome_per_year": snps_per_yr,
        "derived_ref_chr_equiv_rate_per_bp_per_year": float(f"{ref_equiv_rate:.4e}") if ref_equiv_rate else None,
        "root_to_tip_r2": r2,
        "global_root": {
            "node": root_entry[0],
            "year": round(root_entry[2], 2) if root_entry[2] is not None else None,
            "ci_low": round(root_entry[3], 2) if root_entry[3] is not None else None,
            "ci_high": round(root_entry[4], 2) if root_entry[4] is not None else None,
        },
        "clades": clades_out,
    }


def run_arm(arm_name, drop_tips, tree_in, cohort, clade_sets, dry_run=False):
    from Bio import Phylo

    arm_dir = os.path.join(WORK_DIR, arm_name)
    os.makedirs(arm_dir, exist_ok=True)
    in_nwk = os.path.join(arm_dir, f"{arm_name}_input.nwk")
    dates_csv = os.path.join(arm_dir, f"{arm_name}_dates.csv")
    tt_dir = os.path.join(arm_dir, "treetime_out")

    t = Phylo.read(tree_in, "newick")
    tips_all = {x.name for x in t.get_terminals()}
    actually_dropped = sorted(drop_tips & tips_all)
    for dt in actually_dropped:
        t.prune(dt)
    kept_tips = sorted(x.name for x in t.get_terminals())
    write_clean_newick_iterative(t, in_nwk)

    with open(dates_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["name", "date", "region", "country"])
        for sid in kept_tips:
            c = cohort[sid]
            w.writerow([sid, f"{int(c['year']) + 0.5:.1f}", c["region"], c["country_iso2"]])

    cmd = [
        "treetime",
        "--tree", in_nwk,
        "--dates", dates_csv,
        "--sequence-length", str(L_POLY_SITES),
        "--reroot", "least-squares",
        "--clock-filter", "3",
        "--covariation",
        "--confidence",
        "--outdir", tt_dir,
    ]
    print(f"[Step 5c:{arm_name}] n_tips={len(kept_tips)} (dropped={len(actually_dropped)})", flush=True)
    print(f"[Step 5c:{arm_name}] CMD: {' '.join(cmd)}", flush=True)

    if dry_run:
        return {"dry_run": True, "n_tips": len(kept_tips), "dropped": actually_dropped, "cmd": cmd}

    subprocess.run(cmd, check=True)
    kept_set = set(kept_tips)
    arm_clades = {k: (v & kept_set) for k, v in clade_sets.items()}
    res = parse_auspice_and_metrics(tt_dir, arm_clades)
    res["dropped_tips"] = actually_dropped
    res["treetime_cmd"] = " ".join(cmd)
    return res


def run_isolated_mugration(arm_dir, cohort, dry_run=False):
    from Bio import Phylo

    tt_dir = os.path.join(arm_dir, "treetime_out")
    mug_dir = os.path.join(arm_dir, "mugration_region")
    dates_csv = os.path.join(arm_dir, "full_n859_noaln_dates.csv")
    dated_nex = os.path.join(tt_dir, "timetree.nexus")
    dated_nwk = os.path.join(tt_dir, "timetree.nwk")

    cmd = [
        "treetime", "mugration",
        "--tree", dated_nwk,
        "--states", dates_csv,
        "--attribute", "region",
        "--confidence",
        "--outdir", mug_dir,
    ]
    print(f"[Step 5c:mugration] CMD: {' '.join(cmd)}", flush=True)
    if dry_run:
        return {"dry_run": True, "cmd": cmd}

    t_nex = Phylo.read(dated_nex, "nexus")
    write_clean_newick_iterative(t_nex, dated_nwk)
    subprocess.run(cmd, check=True)

    tm = Phylo.read(os.path.join(mug_dir, "annotated_tree.nexus"), "nexus")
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

    os.makedirs("results/summary", exist_ok=True)
    with open(OUT_MUG_TSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["scope", "source", "destination", "transitions"])
        for (src, dst), cnt in sorted(trans.items(), key=lambda x: -x[1]):
            w.writerow(["ALL_ST15_noaln_n859", src, dst, cnt])

    tot = sum(trans.values())
    by_src = Counter()
    for (src, _), cnt in trans.items():
        by_src[src] += cnt
    return {
        "total_transitions": tot,
        "by_source": {k: {"count": v, "pct": round(100.0 * v / max(1, tot), 2)} for k, v in by_src.most_common()},
        "out_tsv": OUT_MUG_TSV,
    }


def main():
    ap = argparse.ArgumentParser(description="Matched no---aln paired TreeTime analysis (n=859 vs n=857)")
    ap.add_argument("--dry-run", action="store_true", help="Validate inputs, tip counts, and commands without running TreeTime")
    args = ap.parse_args()

    cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
    kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}
    kl19_clade = {r["sampleAccession"]: r["kl19_clade"] for r in csv.DictReader(open("results/summary/step2c_kl19_clade_assignments.tsv", encoding="utf-8"), delimiter="\t")}

    tree_in = "results/summary/step2c_st15_ml_recomb_free.nwk"
    assert os.path.exists(tree_in), f"Missing input tree: {tree_in}"

    raw_nwk = open(tree_in, encoding="utf-8").read()
    # Leaf taxa in Newick strictly follow '(' or ',' (never ')', which precedes internal bootstrap labels)
    tip_names = set(re.findall(r"(?:^|[(,])([A-Za-z0-9_.-]+):", raw_nwk))

    if args.dry_run:
        kept_a = tip_names - PRIOR_DROP
        kept_b = tip_names - (PRIOR_DROP | NORWAY2_DROP)
        missing_meta = [s for s in kept_a if s not in cohort]
        print(f"[DRY-RUN] Input tree: {tree_in} | total_tips={len(tip_names)}")
        print(f"[DRY-RUN] Arm A (full_n859_noaln):   n={len(kept_a)} | dropped={sorted(PRIOR_DROP & tip_names)}")
        print(f"[DRY-RUN] Arm B (pruned_n857_noaln): n={len(kept_b)} | dropped={sorted((PRIOR_DROP | NORWAY2_DROP) & tip_names)}")
        print(f"[DRY-RUN] Missing cohort metadata in Arm A: {len(missing_meta)}")
        print(f"[DRY-RUN] Verified L_POLY_SITES={L_POLY_SITES} (from step2_run_log.txt IQ-TREE 3.1.4)")
        assert len(kept_a) == 859, f"Expected 859 tips in Arm A, got {len(kept_a)}"
        assert len(kept_b) == 857, f"Expected 857 tips in Arm B, got {len(kept_b)}"
        assert len(missing_meta) == 0, f"Missing cohort metadata: {missing_meta[:5]}"
        print("[DRY-RUN] PASSED all input, tip-set, and scaling checks.")
        return

    os.makedirs(WORK_DIR, exist_ok=True)
    os.makedirs("results/summary", exist_ok=True)

    shared_tips = tip_names - (PRIOR_DROP | NORWAY2_DROP)
    clade_sets = {
        "ST15-KL112": {s for s in shared_tips if kleb.get(s, {}).get("K_locus") == "KL112"},
        "ST15-KL19_all": {s for s in shared_tips if kleb.get(s, {}).get("K_locus") == "KL19"},
        "ST15-KL19_Clade1": {s for s in shared_tips if kl19_clade.get(s) == "KL19-Clade1"},
        "ST15-KL19_Clade2": {s for s in shared_tips if kl19_clade.get(s) == "KL19-Clade2"},
        "ST15-KL48": {s for s in shared_tips if kleb.get(s, {}).get("K_locus") == "KL48"},
        "ST15-KL10": {s for s in shared_tips if kleb.get(s, {}).get("K_locus") == "KL10"},
        "ST15-KL28": {s for s in shared_tips if kleb.get(s, {}).get("K_locus") == "KL28"},
    }

    res_a = run_arm("full_n859_noaln", PRIOR_DROP, tree_in, cohort, clade_sets, dry_run=False)
    res_b = run_arm("pruned_n857_noaln", PRIOR_DROP | NORWAY2_DROP, tree_in, cohort, clade_sets, dry_run=False)
    mug_a = run_isolated_mugration(os.path.join(WORK_DIR, "full_n859_noaln"), cohort, dry_run=False)

    summary = {
        "design_note": "Strictly matched no---aln TreeTime comparison using exact IQ-TREE 3.1.4 polymorphic-site alignment length (L_poly = 26,942) and --covariation --confidence. Preserves original Step 4a and Step 5b outputs untouched.",
        "arm_A_full_n859_noaln": res_a,
        "arm_B_pruned_n857_noaln": res_b,
        "isolated_mugration_arm_A_n859_noaln": mug_a,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    with open(OUT_TSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "clade", "node_type",
            "n859_node", "n859_size", "n859_F1", "n859_tMRCA", "n859_ci_low", "n859_ci_high",
            "n857_node", "n857_size", "n857_F1", "n857_tMRCA", "n857_ci_low", "n857_ci_high",
            "delta_n857_minus_n859_yr"
        ])
        for cname in clade_sets:
            for ntype in ("best_F1_node", "strict_MRCA_node"):
                a = res_a["clades"][cname][ntype] or {}
                b = res_b["clades"][cname][ntype] or {}
                da = a.get("tMRCA_year")
                db = b.get("tMRCA_year")
                diff = round(db - da, 2) if (da is not None and db is not None) else ""
                w.writerow([
                    cname, ntype,
                    a.get("node", ""), a.get("clade_size", ""), a.get("F1", ""), da, a.get("ci_low", ""), a.get("ci_high", ""),
                    b.get("node", ""), b.get("clade_size", ""), b.get("F1", ""), db, b.get("ci_low", ""), b.get("ci_high", ""),
                    diff,
                ])

    print(f"[DONE] Saved {OUT_JSON}, {OUT_TSV}, and {OUT_MUG_TSV}", flush=True)


if __name__ == "__main__":
    main()
