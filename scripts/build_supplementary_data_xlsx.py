#!/usr/bin/env python3
"""
Package all 7 audited supplementary datasets into a publication-ready multi-sheet Excel workbook:
  manuscript/Supplementary_Data_1.xlsx

Sheets:
  0. Contents                  - Overview & exact row counts / denominators
  1. Table_S1_Sublineage_Stats - 4-way statistical tests across KL24/KL112/KL19/KL10 (n=741)
  2. Table_S2_Complete_Plasmids- 49 closed circular plasmids from 20 complete ST15 genomes
  3. Table_S3_Cohort_1031      - Complete 1,031 locked ST15 cohort metadata, QC, genotypes & NCBI accessions
  4. Table_S4_Panaroo_Enriched - 1,559 BH-FDR q<0.01 sublineage-enriched Panaroo accessory genes
  5. Table_S5_Mugration        - Intercontinental (region) and inter-country TreeTime mugration transitions
  6. Table_S6a_KL19_ST_Census  - Global Pathogenwatch KL19+OL2a.2 ST census (865 unique BioSamples, 34 STs)
  7. Table_S6b_KL19_Tract_95   - Base-pair MUMmer4 recombinant-tract vs background metrics (95 genomes)
  8. Table_S7_Sensitivity      - Outlier-pruned TreeTime (n=857) & 40 balanced continental mugration replicates
"""

import csv
import json
import os
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

OUT_XLSX = "manuscript/Supplementary_Data_1.xlsx"

HDR_FILL = PatternFill("solid", fgColor="1A365D")
HDR_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
SUB_FILL = PatternFill("solid", fgColor="EDF2F7")
SUB_FONT = Font(name="Calibri", size=10, bold=True, color="1A365D")
BODY_FONT = Font(name="Calibri", size=9.5, color="111111")
ALT_FILL = PatternFill("solid", fgColor="F7FAFC")
THIN_SIDE = Side(style="thin", color="CBD5E0")
BORDER_CELL = Border(bottom=THIN_SIDE)


def auto_cast(v):
    if v is None:
        return ""
    s = str(v).strip()
    if not s:
        return ""
    # Preserve accession/ID-like strings or leading zeros
    if s.startswith(("0", "SAM", "GCA", "GCF", "NZ_", "CP", "ERR", "SRR", "PRJ", "ST", "KL", "OL")):
        return s
    try:
        if "." not in s and "e" not in s.lower():
            return int(s)
        return float(s)
    except ValueError:
        return s


def write_sheet_table(wb, title, headers, rows, freeze="A2", max_col_width=42):
    ws = wb.create_sheet(title=title)
    ws.append(headers)
    for col_idx in range(1, len(headers) + 1):
        cell = ws.cell(row=1, column=col_idx)
        cell.fill = HDR_FILL
        cell.font = HDR_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    col_lens = [len(str(h)) for h in headers]
    for r_idx, row in enumerate(rows, start=2):
        casted = [auto_cast(x) for x in row]
        ws.append(casted)
        is_alt = (r_idx % 2 == 1)
        for c_idx, val in enumerate(casted, start=1):
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.font = BODY_FONT
            cell.border = BORDER_CELL
            if is_alt:
                cell.fill = ALT_FILL
            if isinstance(val, (int, float)):
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center")
            col_lens[c_idx - 1] = max(col_lens[c_idx - 1], min(len(str(val)), max_col_width))

    for c_idx, w in enumerate(col_lens, start=1):
        ws.column_dimensions[get_column_letter(c_idx)].width = min(max(w + 3, 10), max_col_width)
    ws.row_dimensions[1].height = 24
    ws.freeze_panes = freeze
    ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{len(rows) + 1}"
    return ws


def read_tsv(path, drop_cols=None):
    drop_cols = set(drop_cols or [])
    with open(path, encoding="utf-8") as f:
        rdr = csv.reader(f, delimiter="\t")
        raw_hdr = next(rdr)
        keep_idx = [i for i, h in enumerate(raw_hdr) if h not in drop_cols]
        hdr = [raw_hdr[i] for i in keep_idx]
        rows = [[r[i] if i < len(r) else "" for i in keep_idx] for r in rdr]
    return hdr, rows


def main():
    wb = openpyxl.Workbook()
    ws0 = wb.active
    ws0.title = "Contents"

    # Sheet 1: Table S1
    h1, r1 = read_tsv("results/summary/table_S1_kl_sublineage_stats.tsv")
    write_sheet_table(wb, "Table_S1_Sublineage_Stats", h1, r1)

    # Sheet 2: Table S2
    h2, r2 = read_tsv("results/summary/step3b_complete_plasmids_catalog.tsv")
    write_sheet_table(wb, "Table_S2_Complete_Plasmids", h2, r2, max_col_width=48)

    # Sheet 3: Table S3 (1,031 locked cohort + NCBI mapping; drop redundant raw JSON col)
    h3, r3 = read_tsv("results/summary/step1_st15_1031_genotypes_and_ncbi.tsv", drop_cols={"amr_all_classes_json"})
    write_sheet_table(wb, "Table_S3_Cohort_1031", h3, r3, max_col_width=36)

    # Sheet 4: Table S4 (1,559 Panaroo sublineage-enriched genes)
    h4, r4 = read_tsv("results/summary/step3a_sublineage_enriched_genes.tsv")
    write_sheet_table(wb, "Table_S4_Panaroo_Enriched", h4, r4, max_col_width=48)

    # Sheet 5: Table S5 (Mugration region + country combined cleanly with level column)
    h5r, r5r = read_tsv("results/summary/step4a_mugration_region_transitions.tsv")
    h5c, r5c = read_tsv("results/summary/step4a_mugration_country_transitions.tsv")
    h5 = ["geographic_level"] + h5r
    r5 = [["Region"] + row for row in r5r] + [["Country"] + row for row in r5c]
    write_sheet_table(wb, "Table_S5_Mugration", h5, r5)

    # Sheet 6a & 6b: Table S6 (KL19+OL2a.2 Pathogenwatch census + 95-genome base-pair metrics)
    h6a, r6a = read_tsv("results/summary/step5_pw_kl19_ol2a2_st_census.tsv")
    write_sheet_table(wb, "Table_S6a_KL19_ST_Census", h6a, r6a)

    h6b, r6b = read_tsv("results/summary/step5_candidate_metrics.tsv")
    write_sheet_table(wb, "Table_S6b_KL19_Tract_95", h6b, r6b)

    # Sheet 7: Table S7 (TreeTime sensitivity summary + 40 balanced subsampling replicates)
    s5b = json.load(open("results/summary/step5b_treetime_mugration_sensitivity.json", encoding="utf-8"))
    h7_rep, r7_rep = read_tsv("results/summary/step5b_mugration_subsampling_replicates.tsv")

    # Put TreeTime sensitivity comparison on Table_S7a and 40 replicates on Table_S7b
    h7a = ["clade_or_metric", "full_n859_value", "pruned_no_norway2_n857_value", "difference_yrs_or_note"]
    orig = s5b["original_treetime_n859_reparsed"]
    sens = s5b["sensitivity_treetime_no_norway2_n857"]
    r7a = [
        ["n_tips", 859, 857, "Excluded 2 Norway basal hyper-recombinants (SAMEA113605413, SAMEA8948247)"],
        ["root_to_tip_R2", orig["root_to_tip_r2"], sens["root_to_tip_r2"], "Intrinsic paraphyletic KL24 deep diversity"],
        ["clock_rate_subs_per_site_per_yr", orig["clock_rate_subs_per_site_per_year"], "Branch-length sensitivity mode", "Full alignment rate = 4.80e-7 (~2.57 SNPs/genome/yr)"],
    ]
    for cl in ("ST15-KL112", "ST15-KL19_all", "ST15-KL19_Clade1", "ST15-KL19_Clade2", "ST15-KL48", "ST15-KL10", "ST15-KL28"):
        v1 = orig["clade_tMRCAs"][cl]["tMRCA_year"]
        v2 = sens["clade_tMRCAs"][cl]["tMRCA_year"]
        r7a.append([f"{cl} tMRCA (year)", v1, v2, f"Delta = {round(v2 - v1, 2)} yr (F1={sens['clade_tMRCAs'][cl]['F1']})"])
    for dname, dinfo in s5b["balanced_mugration_subsampling"].items():
        r7a.append([f"Mugration [{dname}] Asia export % (mean ± SD)", "Full raw: 60.2%", f"{dinfo['asia_export_pct']['mean']}% ± {dinfo['asia_export_pct']['sd']}%", f"Median {dinfo['asia_export_pct']['median']}%, IQR {dinfo['asia_export_pct']['iqr']}"])
        r7a.append([f"Mugration [{dname}] Europe export % (mean ± SD)", "Full raw: 22.3%", f"{dinfo['europe_export_pct']['mean']}% ± {dinfo['europe_export_pct']['sd']}%", f"Median {dinfo['europe_export_pct']['median']}%, IQR {dinfo['europe_export_pct']['iqr']}"])
        r7a.append([f"Mugration [{dname}] Americas export % (mean ± SD)", "Full raw: 9.0%", f"{dinfo['americas_export_pct']['mean']}% ± {dinfo['americas_export_pct']['sd']}%", f"Median {dinfo['americas_export_pct']['median']}%, IQR {dinfo['americas_export_pct']['iqr']}"])
    write_sheet_table(wb, "Table_S7a_Sensitivity_Summary", h7a, r7a, max_col_width=56)
    write_sheet_table(wb, "Table_S7b_Mugration_40Reps", h7_rep, r7_rep)

    # Populate Cover Sheet ("Contents")
    ws0.append(["Supplementary Data 1 — Genomic Dissection of Global Klebsiella pneumoniae ST15"])
    ws0.merge_cells("A1:D1")
    ws0["A1"].font = Font(name="Calibri", size=13, bold=True, color="1A365D")
    ws0.row_dimensions[1].height = 28

    ws0.append(["Sheet Name", "Table ID", "Rows", "Description"])
    for c in range(1, 5):
        cell = ws0.cell(row=2, column=c)
        cell.fill = HDR_FILL
        cell.font = HDR_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center")
    ws0.row_dimensions[2].height = 22

    contents_rows = [
        ("Table_S1_Sublineage_Stats", "Table S1", len(r1), "Four-way statistical comparison (AMR, ICEKp, virulence decay, plasmid replicons) across KL24/KL112/KL19/KL10 (n = 741, BH-FDR corrected)."),
        ("Table_S2_Complete_Plasmids", "Table S2", len(r2), "Complete catalog of 49 closed circular plasmids extracted from 20 complete ST15 genomes (PlasmidFinder, ResFinder, VFDB)."),
        ("Table_S3_Cohort_1031", "Table S3", len(r3), "Audited global cohort of 1,031 QC-passed ST15 genomes (55 countries, 1980–2023) with Pathogenwatch genotypes and 862 NCBI assembly accessions."),
        ("Table_S4_Panaroo_Enriched", "Table S4", len(r4), "All 1,559 Panaroo strict sublineage-enriched accessory gene clusters (Fisher BH-FDR q < 0.01, Δ ≥ 30%) with Prokka annotations."),
        ("Table_S5_Mugration", "Table S5", len(r5), "Complete TreeTime mugration intercontinental (region) and inter-country transition counts across 859 genomes."),
        ("Table_S6a_KL19_ST_Census", "Table S6a", len(r6a), "Auditable Pathogenwatch global census of 865 deduplicated KL19 + OL2α.2 BioSamples across ST15 and 33 non-ST15 STs (UTC 2026-12-08)."),
        ("Table_S6b_KL19_Tract_95", "Table S6b", len(r6b), "Base-pair MUMmer4 recombinant-tract (1,659–1,920 kb) vs chromosomal-background divergence metrics for 95 comparative genomes."),
        ("Table_S7a_Sensitivity_Summary", "Table S7a", len(r7a), "Outlier-pruned TreeTime dating sensitivity (n = 857 vs 859) and aggregated 20-replicate equal-continent mugration subsampling summaries."),
        ("Table_S7b_Mugration_40Reps", "Table S7b", len(r7_rep), "All 40 individual balanced continental subsampling mugration replicates (20 reps x n=150 3-major-continent + 20 reps x n=35 4-continent)."),
    ]
    for r_idx, crow in enumerate(contents_rows, start=3):
        ws0.append(list(crow))
        for c_idx in range(1, 5):
            cell = ws0.cell(row=r_idx, column=c_idx)
            cell.font = Font(name="Calibri", size=10, bold=(c_idx <= 2), color="111111")
            cell.border = BORDER_CELL
            if r_idx % 2 == 0:
                cell.fill = ALT_FILL
            cell.alignment = Alignment(horizontal="right" if c_idx == 3 else "left", vertical="center", wrap_text=(c_idx == 4))
        ws0.row_dimensions[r_idx].height = 24

    ws0.column_dimensions["A"].width = 30
    ws0.column_dimensions["B"].width = 14
    ws0.column_dimensions["C"].width = 10
    ws0.column_dimensions["D"].width = 92
    ws0.freeze_panes = "A3"

    wb.save(OUT_XLSX)
    sz_kb = os.path.getsize(OUT_XLSX) / 1024
    print(f"Successfully generated {OUT_XLSX} ({sz_kb:.1f} KB, {len(wb.sheetnames)} sheets)")


if __name__ == "__main__":
    main()
