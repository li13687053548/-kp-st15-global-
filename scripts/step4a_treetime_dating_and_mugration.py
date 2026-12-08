import csv
import json
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
import numpy as np
from Bio import Phylo

sys.setrecursionlimit(20000)


def write_clean_newick_iterative(tree_obj, out_path):
    """Non-recursive clean Newick writer (immune to Python recursion limits and NEXUS comment bugs)."""
    # Iterative postorder serialization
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

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("work/treetime", exist_ok=True)
os.makedirs("results/summary", exist_ok=True)

cohort = {r["sampleAccession"]: r for r in csv.DictReader(open("cohort/st15_locked_1031_qc_pass.tsv", encoding="utf-8"), delimiter="\t")}
kleb = {r["strain"]: r for r in csv.DictReader(open("results/summary/step2b_kleborate_unified.tsv", encoding="utf-8"), delimiter="\t")}
kl19_clade = {r["sampleAccession"]: r["kl19_clade"] for r in csv.DictReader(open("results/summary/step2c_kl19_clade_assignments.tsv", encoding="utf-8"), delimiter="\t")}

TREE_IN = "results/summary/step2c_st15_ml_recomb_free.nwk"
ALN_IN = "work/gubbins/st15.filtered_polymorphic_sites.fasta"
CHR_LEN = 5351706  # exact ST15_ref_SAMN22024781_chr length from snippy-core

# 1. Prune synthetic "Reference" tip (duplicate of SAMN22024781) and extreme long-branch hyper-mutator/non-ST15 outliers
#    so molecular clock regression is not distorted by the 2 extreme tips (SAMN10241275/76, SAMN05213496 ST3622)
tree = Phylo.read(TREE_IN, "newick")
tips = [t.name for t in tree.get_terminals()]
drop_tips = {"Reference", "SAMN10241275", "SAMN10241276", "SAMN05213496"}
for dt in drop_tips:
    if dt in tips:
        tree.prune(dt)

kept_tips = {t.name for t in tree.get_terminals()}
print(f"[Step 4a] Tree tips after pruning Reference & 3 extreme outliers: {len(kept_tips)}")

CLEAN_TREE = "work/treetime/st15_clean.nwk"
write_clean_newick_iterative(tree, CLEAN_TREE)

# Filter polymorphic alignment to exact kept_tips
CLEAN_ALN = "work/treetime/st15_clean_poly.fasta"
with open(ALN_IN, encoding="utf-8") as fin, open(CLEAN_ALN, "w", encoding="utf-8") as fout:
    keep = False
    for line in fin:
        if line.startswith(">"):
            name = line[1:].strip().split()[0]
            keep = name in kept_tips
            if keep:
                fout.write(f">{name}\n")
        elif keep:
            fout.write(line)

# Write TreeTime metadata CSV (name, date, region, country)
META_CSV = "work/treetime/st15_dates_geo.csv"
with open(META_CSV, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["name", "date", "region", "country"])
    for sid in sorted(kept_tips):
        c = cohort[sid]
        # Mid-year decimal date for integer years (standard phylodynamics practice)
        w.writerow([sid, f"{int(c['year']) + 0.5:.1f}", c["region"], c["country_iso2"]])

# 2. Run TreeTime molecular clock dating (with full chromosome sequence length for accurate rate!)
TT_DATE_DIR = "work/treetime/dating"
if not os.path.exists(os.path.join(TT_DATE_DIR, "timetree.nexus")):
    cmd = [
        "treetime",
        "--tree", CLEAN_TREE,
        "--aln", CLEAN_ALN,
        "--dates", META_CSV,
        "--sequence-length", str(CHR_LEN),
        "--reroot", "least-squares",
        "--clock-filter", "3",
        "--confidence",
        "--outdir", TT_DATE_DIR,
    ]
    print("[Step 4a] Running TreeTime dating:", " ".join(cmd))
    subprocess.run(cmd, check=True)

# 3. Run TreeTime mugration on Region (5 continents) and Country (55 countries)
DATED_NEX = os.path.join(TT_DATE_DIR, "timetree.nexus")
DATED_NWK = os.path.join(TT_DATE_DIR, "timetree.nwk")
if not os.path.exists(DATED_NWK) or os.path.getsize(DATED_NWK) < 100:
    t_nex = Phylo.read(DATED_NEX, "nexus")
    write_clean_newick_iterative(t_nex, DATED_NWK)

for attr in ("region", "country"):
    mdir = f"work/treetime/mugration_{attr}"
    if not os.path.exists(os.path.join(mdir, "annotated_tree.nexus")):
        cmd = [
            "treetime", "mugration",
            "--tree", DATED_NWK,
            "--states", META_CSV,
            "--attribute", attr,
            "--confidence",
            "--outdir", mdir,
        ]
        print(f"[Step 4a] Running TreeTime mugration ({attr})...")
        subprocess.run(cmd, check=True)

# 4. Parse TreeTime dating outputs (clock rate, R^2, tMRCA + 95% CI for major clades)
tt_summary = {"n_tips_input": len(kept_tips), "pruned_outliers": sorted(drop_tips)}

# Parse dates.tsv (node, date, numeric date, lower, upper)
node_dates = {}
dates_tsv = os.path.join(TT_DATE_DIR, "dates.tsv")
if os.path.exists(dates_tsv):
    with open(dates_tsv, encoding="utf-8") as f:
        lines = [l for l in f if not l.startswith("#") and l.strip()]
    rdr = csv.DictReader(lines, delimiter="\t")
    for r in rdr:
        nd = r.get("node", "").strip()
        try:
            num = float(r.get("numeric date", "nan"))
            lo = float(r.get("lower bound", r.get("lower", "nan")))
            hi = float(r.get("upper bound", r.get("upper", "nan")))
            node_dates[nd] = (num, lo, hi)
        except Exception:
            pass

# Parse molecular_clock.txt for rate & R^2
clk_file = os.path.join(TT_DATE_DIR, "molecular_clock.txt")
if os.path.exists(clk_file):
    txt = open(clk_file, encoding="utf-8").read()
    m_r = re.search(r"rate:\s*([0-9.eE+-]+)", txt)
    m_r2 = re.search(r"r\^2:\s*([0-9.eE+-]+)", txt)
    rate = float(m_r.group(1)) if m_r else None
    r2 = float(m_r2.group(1)) if m_r2 else None
    tt_summary["clock_rate_subs_per_site_per_year"] = rate
    tt_summary["clock_rate_snps_per_genome_per_year"] = round(rate * CHR_LEN, 3) if rate else None
    tt_summary["root_to_tip_r2"] = r2

# Load dated tree with internal node names from timetree.nexus to find exact MRCA of each clade
t_dated = Phylo.read(os.path.join(TT_DATE_DIR, "timetree.nexus"), "nexus")
root_name = t_dated.root.name or "NODE_0000000"
tt_summary["global_ST15_mrca"] = {"node": root_name, "date_ci": node_dates.get(root_name)}

clade_sets = {
    "ST15-KL112": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL112" and s not in ("SAMEA113605413", "SAMEA8948247")},
    "ST15-KL19_all": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL19"},
    "ST15-KL19_Clade1": {s for s in kept_tips if kl19_clade.get(s) == "KL19-Clade1"},
    "ST15-KL19_Clade2": {s for s in kept_tips if kl19_clade.get(s) == "KL19-Clade2"},
    "ST15-KL10": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL10"},
    "ST15-KL28": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL28"},
    "ST15-KL48": {s for s in kept_tips if kleb.get(s, {}).get("K_locus") == "KL48"},
}

def find_best_mrca(tree_obj, target_set):
    # Find internal clade with highest F1 to target_set (robust against 1-2 rogue tips)
    best = (0.0, None, 0, 0)
    for cl in tree_obj.get_nonterminals():
        lvs = {t.name for t in cl.get_terminals()}
        hit = len(lvs & target_set)
        if hit == 0:
            continue
        prec = hit / len(lvs)
        rec = hit / len(target_set)
        f1 = 2 * prec * rec / (prec + rec)
        if f1 > best[0]:
            best = (f1, cl, hit, len(lvs))
    return best

tt_summary["clade_tMRCAs"] = {}
for cname, tset in clade_sets.items():
    if len(tset) < 3:
        continue
    f1, cl, hit, sz = find_best_mrca(t_dated, tset)
    nd_name = cl.name if cl else ""
    d_ci = node_dates.get(nd_name)
    tt_summary["clade_tMRCAs"][cname] = {
        "n_target": len(tset),
        "clade_hits": hit,
        "clade_size": sz,
        "F1": round(f1, 4),
        "mrca_node": nd_name,
        "tMRCA_year": round(d_ci[0], 2) if d_ci else None,
        "ci_low": round(d_ci[1], 2) if d_ci else None,
        "ci_high": round(d_ci[2], 2) if d_ci else None,
    }

# 5. Extract exact transitions (parent_state -> child_state) from mugration annotated trees!
def parse_mugration(attr):
    nex_path = f"work/treetime/mugration_{attr}/annotated_tree.nexus"
    t_m = Phylo.read(nex_path, "nexus")
    def get_state(clade):
        if clade.comment:
            m = re.search(rf'{attr}="([^"]+)"|{attr}=([^,\]]+)', clade.comment)
            if m:
                return (m.group(1) or m.group(2)).strip()
        return None

    # Map each node -> state and track transitions along parent -> child edges
    all_trans = Counter()
    by_clade_trans = {k: Counter() for k in ("ST15-KL112", "ST15-KL19_Clade1", "ST15-KL19_Clade2", "ST15-KL10", "ST15-KL24")}
    # Also record ancestral state at each clade's MRCA
    anc_states = {}
    for cname, tset in clade_sets.items():
        if len(tset) >= 3:
            _, cl, _, _ = find_best_mrca(t_m, tset)
            if cl:
                anc_states[cname] = get_state(cl)

    def walk(parent):
        ps = get_state(parent)
        for ch in parent.clades:
            cs = get_state(ch)
            if ps and cs and ps != cs:
                all_trans[(ps, cs)] += 1
                # Attribute transition to dominant KL of child subtree
                lvs = [t.name for t in ch.get_terminals()]
                kls = Counter(kleb.get(x, {}).get("K_locus", "Other") for x in lvs)
                top_kl, top_n = kls.most_common(1)[0]
                if top_n / len(lvs) >= 0.7:
                    if top_kl == "KL19":
                        c1n = sum(1 for x in lvs if kl19_clade.get(x) == "KL19-Clade1")
                        key = "ST15-KL19_Clade1" if c1n >= len(lvs) / 2 else "ST15-KL19_Clade2"
                        by_clade_trans[key][(ps, cs)] += 1
                    elif f"ST15-{top_kl}" in by_clade_trans:
                        by_clade_trans[f"ST15-{top_kl}"][(ps, cs)] += 1
            walk(ch)

    walk(t_m.root)
    out_tsv = f"results/summary/step4a_mugration_{attr}_transitions.tsv"
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["scope", "source", "destination", "transitions"])
        for (src, dst), cnt in all_trans.most_common():
            w.writerow(["ALL_ST15", src, dst, cnt])
        for sc, cdict in by_clade_trans.items():
            for (src, dst), cnt in cdict.most_common():
                w.writerow([sc, src, dst, cnt])
    return anc_states, all_trans.most_common(15)

reg_anc, reg_top = parse_mugration("region")
ctry_anc, ctry_top = parse_mugration("country")
tt_summary["ancestral_region_by_clade"] = reg_anc
tt_summary["ancestral_country_by_clade"] = ctry_anc
tt_summary["top_15_region_transitions"] = [[s, d, c] for (s, d), c in reg_top]
tt_summary["top_15_country_transitions"] = [[s, d, c] for (s, d), c in ctry_top]

# Export dated tree + root-to-tip table for plotting
write_clean_newick_iterative(t_dated, "results/summary/step4a_treetime_dated.nwk")
if os.path.exists(os.path.join(TT_DATE_DIR, "root_to_tip_regression.tsv")):
    import shutil
    shutil.copyfile(os.path.join(TT_DATE_DIR, "root_to_tip_regression.tsv"), "results/summary/step4a_root_to_tip.tsv")

with open("results/summary/step4a_treetime_dating_summary.json", "w", encoding="utf-8") as f:
    json.dump(tt_summary, f, indent=2, ensure_ascii=False)

print("[Step 4a] TreeTime summary:")
print(json.dumps(tt_summary, indent=2, ensure_ascii=False))
