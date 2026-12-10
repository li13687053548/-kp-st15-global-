#!/usr/bin/env python3
"""Build Microbial Genomics submission package:
  - Manuscript_Microbial_Genomics.docx (with native tables + embedded 600 DPI Figures 1-4)
  - Supplementary_Tables_Microbial_Genomics.xlsx (8 audited aggregate sheets + README)
  - Cover_Letter_Microbial_Genomics.md and .docx

Uses python-docx and openpyxl (run with .submission_python312/python.exe).
Reads ONLY from frozen v2 aggregate tables and mgen_submission_20261210/.
"""
import csv
import re
import zipfile
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter


REPO_ROOT = Path(__file__).resolve().parents[2]
PKG_DIR = REPO_ROOT / 'iuc_sampling' / 'revisions' / 'mgen_submission_20261210'
FIG_DIR = PKG_DIR / 'figures'
C1_DIR = REPO_ROOT / 'iuc_sampling' / 'results' / 'c1_dualpath_v2'
C2_DIR = REPO_ROOT / 'iuc_sampling' / 'results' / 'c2_benchmark_v2'
AUDIT_C1 = REPO_ROOT / 'iuc_sampling' / 'revisions' / 'audit_20261210' / 'C1'


def set_cell_shading(cell, fill_hex: str):
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="8" w:space="0" w:color="2B2B2B"/>'
        '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="2B2B2B"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D0D6DC"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)


def add_formatted_runs(p, text: str, font_name='Arial', font_size=10.5, base_color=None):
    """Parse lightweight markdown (**bold**, *italic*, `code`, ^sup^) into Word runs."""
    # Tokenize **bold**, *italic*, `code`, ^sup^
    pattern = re.compile(r'(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`|\^[^^]+\^)')
    pos = 0
    for m in pattern.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = font_name
            r.font.size = Pt(font_size)
            if base_color:
                r.font.color.rgb = base_color
        tok = m.group(0)
        if tok.startswith('**') and tok.endswith('**'):
            r = p.add_run(tok[2:-2])
            r.bold = True
        elif tok.startswith('*') and tok.endswith('*'):
            r = p.add_run(tok[1:-1])
            r.italic = True
        elif tok.startswith('`') and tok.endswith('`'):
            r = p.add_run(tok[1:-1])
            r.font.name = 'Consolas'
        elif tok.startswith('^') and tok.endswith('^'):
            r = p.add_run(tok[1:-1])
            r.font.superscript = True
        else:
            r = p.add_run(tok)
        if not (tok.startswith('`') and tok.endswith('`')):
            r.font.name = font_name
        r.font.size = Pt(font_size)
        if base_color:
            r.font.color.rgb = base_color
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = font_name
        r.font.size = Pt(font_size)
        if base_color:
            r.font.color.rgb = base_color


def build_manuscript_docx():
    md_text = (PKG_DIR / 'Manuscript_Microbial_Genomics.md').read_text(encoding='utf-8')
    doc = Document()

    # Page setup: A4, 1 inch margins
    for sec in doc.sections:
        sec.page_width = Inches(8.27)
        sec.page_height = Inches(11.69)
        sec.top_margin = Inches(0.9)
        sec.bottom_margin = Inches(0.9)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    normal = doc.styles['Normal']
    normal.font.name = 'Arial'
    normal.font.size = Pt(10.5)
    normal.paragraph_format.line_spacing = 1.35
    normal.paragraph_format.space_after = Pt(5)

    lines = md_text.splitlines()
    i = 0
    in_references = False
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip() or line.strip() == '---':
            i += 1
            continue

        # Markdown table block
        if line.lstrip().startswith('|') and i + 1 < len(lines) and lines[i + 1].lstrip().startswith('|---'):
            tbl_lines = []
            while i < len(lines) and lines[i].lstrip().startswith('|'):
                tbl_lines.append(lines[i].strip())
                i += 1
            header = [c.strip() for c in tbl_lines[0].strip('|').split('|')]
            data_rows = [[c.strip() for c in row.strip('|').split('|')] for row in tbl_lines[2:]]
            table = doc.add_table(rows=1 + len(data_rows), cols=len(header))
            table.alignment = WD_TABLE_ALIGNMENT.CENTER
            set_table_borders(table)
            # Header row
            hdr_cells = table.rows[0].cells
            trPr = table.rows[0]._tr.get_or_add_trPr()
            trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
            for j, htxt in enumerate(header):
                set_cell_shading(hdr_cells[j], 'EBF2F7')
                p = hdr_cells[j].paragraphs[0]
                p.paragraph_format.space_before = Pt(2)
                p.paragraph_format.space_after = Pt(2)
                p.paragraph_format.line_spacing = 1.05
                add_formatted_runs(p, f'**{htxt}**', font_size=7.5)
            for r_idx, row in enumerate(data_rows):
                cells = table.rows[r_idx + 1].cells
                bg = 'F8FAFC' if r_idx % 2 == 1 else None
                for j, val in enumerate(row[:len(header)]):
                    if bg:
                        set_cell_shading(cells[j], bg)
                    p = cells[j].paragraphs[0]
                    p.paragraph_format.space_before = Pt(1.5)
                    p.paragraph_format.space_after = Pt(1.5)
                    p.paragraph_format.line_spacing = 1.05
                    add_formatted_runs(p, val, font_size=7.3)
            doc.add_paragraph().paragraph_format.space_after = Pt(2)
            continue

        if line.startswith('# '):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(8)
            add_formatted_runs(p, f'**{line[2:].strip()}**', font_size=14.0, base_color=RGBColor(0x11, 0x22, 0x33))
        elif line.startswith('## '):
            heading = line[3:].strip()
            in_references = (heading == 'References')
            if heading in ('Tables', 'Figure Legends'):
                doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, f'**{heading}**', font_size=12.0, base_color=RGBColor(0x00, 0x4E, 0x7C))
        elif line.startswith('### '):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, f'**{line[4:].strip()}**', font_size=10.5, base_color=RGBColor(0x1E, 0x3A, 0x5F))
        elif line.startswith('- '):
            p = doc.add_paragraph(style='List Bullet')
            p.paragraph_format.space_after = Pt(3)
            add_formatted_runs(p, line[2:].strip(), font_size=10.0)
        elif re.match(r'^\d+\.\s+', line) and in_references:
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.28)
            p.paragraph_format.first_line_indent = Inches(-0.28)
            p.paragraph_format.space_after = Pt(2.5)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, line.strip(), font_size=9.0)
        else:
            p = doc.add_paragraph()
            add_formatted_runs(p, line.strip(), font_size=10.0)
        i += 1

    # Embed all 4 figures cleanly at the end on dedicated pages
    fig_specs = [
        ('Figure1_denominators.png', 'Figure 1. Repository screening denominators, ENA metadata backfill completeness, and Option C1 broad Aerobactin (iuc) call availability.'),
        ('Figure2_same_support.png', 'Figure 2. Same-support temporal contrasts, umbrella-project leverage, and sensitivity analyses within BioProject × ST strata.'),
        ('Figure3_sampling_frames.png', 'Figure 3. Reported iuc detection across curated Option C1 Layer-A sampling frames and Option C2 external descriptive benchmark cohorts.'),
        ('Figure4_temporal_support.png', 'Figure 4. Exposure temporal common support, annual unadjusted Option C1 trajectories, and Tier-1 BioProject period coverage.'),
    ]
    for fname, cap in fig_specs:
        doc.add_page_break()
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.add_run().add_picture(str(FIG_DIR / fname), width=Inches(6.4))
        p_cap = doc.add_paragraph()
        p_cap.paragraph_format.space_before = Pt(6)
        add_formatted_runs(p_cap, f'**{cap}**', font_size=9.5)

    out_path = PKG_DIR / 'Manuscript_Microbial_Genomics.docx'
    doc.save(str(out_path))
    return out_path


def build_supplementary_xlsx():
    wb = openpyxl.Workbook()
    ws_readme = wb.active
    ws_readme.title = 'README'

    header_fill = PatternFill(start_color='1F4E78', end_color='1F4E78', fill_type='solid')
    header_font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
    body_font = Font(name='Arial', size=9.5)
    thin = Side(border_style='thin', color='D0D6DC')
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    readme_rows = [
        ['Supplementary Tables — Microbial Genomics Submission'],
        ['Title', 'Sensitivity of reported aerobactin (iuc) locus detection trends in public Klebsiella pneumoniae genomes to BioProject composition, clonal turnover, and temporal common support'],
        ['Scope', 'Aggregate-only public outputs; no isolate-level accession lists with iuc status, no iuc subtypes, no virulence combinations, no functional predictions.'],
        ['Source', 'Frozen v2 aggregate outputs (iuc_sampling/results/c1_dualpath_v2 and c2_benchmark_v2) + audited reader copy (audit_20261210/C1/temporal_models_reader_copy.tsv).'],
        [''],
        ['Sheet Name', 'Contents'],
        ['Table_S1_Temporal_Models', 'Full audited C1 temporal model comparison (ST-only cross-project cluster diagnostics blanked as not applicable).'],
        ['Table_S2_LOPO_Diagnostics', 'Leave-one-BioProject-out (LOPO) influence diagnostics for primary (>=2022 vs <=2018) and intermediate (2019-2021 vs <=2018) contrasts.'],
        ['Table_S3_Window_Cutoffs', 'Sensitivity analyses: 2012-2024 window, >=2020 vs <=2019 binary cutoff, and exclusion of duplicate-discordant BioSamples.'],
        ['Table_S4_Tier1_BioProjects', 'Summary of 18 audited Tier-1 multi-year, source-rich BioProjects (Option C1 Layer A, n = 17,154).'],
        ['Table_S5_Frame_by_Period', 'Curated Layer-A sampling frames stratified by calendar period (ALL, <=2018, 2019-2021, >=2022).'],
        ['Table_S6_Specimen_Sources', 'Standardized ENA specimen-source categories across Option C1, Layer A, Layer B, and C1 excluding PRJNA288601.'],
        ['Table_S7_Annual_2012_2026', 'Annual unadjusted reported iuc detection counts and Wilson 95% CIs across subsets.'],
        ['Table_S8_C2_Benchmarks', 'Option C2 descriptive external reference cohorts (9 BioProjects, n = 10,087; 3,411 overlap with C1, 6,676 net-new; descriptive only).'],
    ]
    for r_idx, r in enumerate(readme_rows, 1):
        for c_idx, val in enumerate(r, 1):
            cell = ws_readme.cell(row=r_idx, column=c_idx, value=val)
            cell.font = Font(name='Arial', size=11, bold=True) if r_idx == 1 else (header_font if r_idx == 6 else body_font)
            if r_idx == 6:
                cell.fill = header_fill
    ws_readme.column_dimensions['A'].width = 28
    ws_readme.column_dimensions['B'].width = 110

    sheets = [
        ('Table_S1_Temporal_Models', AUDIT_C1 / 'temporal_models_reader_copy.tsv'),
        ('Table_S2_LOPO_Diagnostics', C1_DIR / 'leave_one_project_out.tsv'),
        ('Table_S3_Window_Cutoffs', C1_DIR / 'sensitivity_windows_and_cutoffs.tsv'),
        ('Table_S4_Tier1_BioProjects', C1_DIR / 'tier1_bioproject_summary.tsv'),
        ('Table_S5_Frame_by_Period', C1_DIR / 'by_frame_period_summary.tsv'),
        ('Table_S6_Specimen_Sources', C1_DIR / 'by_source_summary.tsv'),
        ('Table_S7_Annual_2012_2026', C1_DIR / 'by_year_summary.tsv'),
        ('Table_S8_C2_Benchmarks', C2_DIR / 'benchmark_9cohorts_summary.tsv'),
    ]

    counts = {}
    for sheet_name, tsv_path in sheets:
        ws = wb.create_sheet(title=sheet_name)
        with tsv_path.open('r', encoding='utf-8-sig', newline='') as f:
            rows = list(csv.reader(f, delimiter='\t'))
        for r_idx, row in enumerate(rows, 1):
            for c_idx, val in enumerate(row, 1):
                # Convert numeric strings cleanly
                out_val = val
                if r_idx > 1 and val != '':
                    try:
                        out_val = int(val) if re.fullmatch(r'-?\d+', val) else float(val)
                    except ValueError:
                        out_val = val
                cell = ws.cell(row=r_idx, column=c_idx, value=out_val)
                cell.border = border
                if r_idx == 1:
                    cell.fill = header_fill
                    cell.font = header_font
                    cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
                else:
                    cell.font = body_font
        ws.freeze_panes = 'A2'
        # Auto-fit column widths (capped)
        for col_idx in range(1, len(rows[0]) + 1):
            col_letter = get_column_letter(col_idx)
            max_len = max(len(str(ws.cell(row=r, column=col_idx).value or '')) for r in range(1, min(len(rows), 50) + 1))
            ws.column_dimensions[col_letter].width = min(max(max_len + 3, 10), 34)
        counts[sheet_name] = len(rows) - 1

    out_xlsx = PKG_DIR / 'Supplementary_Tables_Microbial_Genomics.xlsx'
    wb.save(str(out_xlsx))
    return out_xlsx, counts


def build_cover_letter():
    md = """# Cover Letter — *Microbial Genomics*

10 December 2026

Dear Editors of *Microbial Genomics*,

We are pleased to submit our Research Article, **"Sensitivity of reported aerobactin (*iuc*) locus detection trends in public *Klebsiella pneumoniae* genomes to BioProject composition, clonal turnover, and temporal common support,"** for consideration in *Microbial Genomics*.

Public genomic surveillance repositories such as Pathogenwatch and the European Nucleotide Archive (ENA/INSDC) are increasingly queried to evaluate global temporal trends in *K. pneumoniae* virulence markers, particularly the aerobactin synthesis locus (*iuc*) following international alerts on carbapenem-resistant hypervirulent *K. pneumoniae*. However, because public archives aggregate convenience-sampled cohorts with heterogeneous inclusion protocols, overlapping curation streams, and evolving multi-laboratory umbrella repositories, unadjusted repository proportions cannot be equated with population prevalence.

In this outcome-blind, aggregate-level methodological audit of 144,574 quality-controlled Pathogenwatch *K. pneumoniae* records (75,810 deduplicated BioSamples; 35,188 records in our dual-layer Option C1 cohort, alongside 9 external descriptive benchmark cohorts in Option C2), we demonstrate four methodological findings directly relevant to *Microbial Genomics* readers:

1. **Deduplication and metadata hygiene materially alter denominators:** BioSample deduplication removed 37,344 duplicate platform UUIDs (33.0%) and uncovered 570 discordant BioSamples, while separating standardized anatomical/non-human specimen labels (55.2%) from raw non-placeholder `isolation_source` text (70.7%) prevents host-only or veterinary records from contaminating clinical comparisons.
2. **Same-support stratification and umbrella-project leverage:** Unadjusted post-2022 versus pre-2019 comparisons yielded OR 8.99 (ARD +29.9 percentage points; *n* = 26,961), whereas within-BioProject-by-ST stratification narrowed support to *n* = 8,877 (MH OR 7.23, Sato MH ARD +9.8 pp), with one multi-state umbrella repository (`PRJNA288601`) contributing 82.0% of supported records and 77.3% of MH weight (*G*_eff = 1.66).
3. **Imprecision rather than proof of null after excluding the umbrella repository:** Excluding `PRJNA288601` left *n* = 1,596 across 22 BioProjects (*G*_eff = 8.38; MH OR 1.45 [95% CI 0.79–2.67]; MH ARD +1.9 pp [95% CI −1.2 to +4.9 pp]; *p*_CMH = 0.209), neither confirming a broad cross-project surge nor excluding a modest increase, whereas 2019–2021 versus ≤2018 retained broader non-umbrella support (*n* = 6,068 across 73 BioProjects; *G*_eff = 20.58; MH OR 1.79 [95% CI 1.39–2.31]).
4. **Practical reporting safeguards for public genomic archives:** We pair sparse-data-consistent Sato (1989) variance estimation, same-support baselines, effective cluster counts (*G*_eff), leave-one-BioProject-out diagnostics, annual trajectory inspection (revealing a 2024 peak at 48.4% followed by a 2025 drop to 24.0%), and period-specific external benchmark references into a reproducible audit framework.

All aggregate summary tables, statistical scripts, and figure-rendering code are openly available in our public GitHub repository (`https://github.com/li13687053548/-kp-st15-global-`, under `iuc_sampling/`), in full alignment with *Microbial Genomics*' Open Data policy. No isolate-level *iuc* tables, subtype calls, or functional risk rankings are published.

We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have approved the manuscript and declare no competing interests. We thank you for your time and consideration.

Sincerely,

**Tianxin Xiang** (ORCID: 0009-0007-2638-5518; ndyfy02258@ncu.edu.cn)
Jiangxi Medical Center for Critical Public Health Events, The First Affiliated Hospital of Nanchang University, Nanchang 330052, Jiangxi, China

**Yanghua Xiao** (xiaoyanghua07@163.com)
Department of Respiratory and Critical Care Medicine, The First Affiliated Hospital, Jiangxi Medical College, Nanchang University, Nanchang 330006, Jiangxi, China

On behalf of all co-authors
"""
    md_path = PKG_DIR / 'Cover_Letter_Microbial_Genomics.md'
    md_path.write_text(md.strip() + '\n', encoding='utf-8')

    doc = Document()
    for sec in doc.sections:
        sec.page_width = Inches(8.27)
        sec.page_height = Inches(11.69)
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)
    doc.styles['Normal'].font.name = 'Arial'
    doc.styles['Normal'].font.size = Pt(10.5)
    doc.styles['Normal'].paragraph_format.line_spacing = 1.25

    for line in md.strip().splitlines():
        if not line.strip():
            continue
        if line.startswith('# '):
            p = doc.add_paragraph()
            add_formatted_runs(p, f'**{line[2:].strip()}**', font_size=13.0, base_color=RGBColor(0x00, 0x4E, 0x7C))
        else:
            p = doc.add_paragraph()
            add_formatted_runs(p, line.strip(), font_size=10.5)

    docx_path = PKG_DIR / 'Cover_Letter_Microbial_Genomics.docx'
    doc.save(str(docx_path))
    return md_path, docx_path


def verify_zip_office(path: Path):
    with zipfile.ZipFile(path, 'r') as zf:
        bad = zf.testzip()
        assert bad is None, f'Corrupt ZIP entry in {path}: {bad}'
        return len(zf.namelist())


def main():
    ms_docx = build_manuscript_docx()
    sup_xlsx, counts = build_supplementary_xlsx()
    cl_md, cl_docx = build_cover_letter()

    n_ms = verify_zip_office(ms_docx)
    n_xl = verify_zip_office(sup_xlsx)
    n_cl = verify_zip_office(cl_docx)

    # Verify embedded image count in manuscript docx
    with zipfile.ZipFile(ms_docx, 'r') as zf:
        media = [n for n in zf.namelist() if n.startswith('word/media/')]
    assert len(media) == 4, f'Expected 4 embedded figures, found {len(media)}'

    print(f'Manuscript DOCX OK ({ms_docx.stat().st_size:,} bytes, {n_ms} ZIP parts, {len(media)} embedded figures)')
    print(f'Supplementary XLSX OK ({sup_xlsx.stat().st_size:,} bytes, {n_xl} ZIP parts, sheets={counts})')
    print(f'Cover Letter DOCX OK ({cl_docx.stat().st_size:,} bytes, {n_cl} ZIP parts)')


if __name__ == '__main__':
    main()
