#!/usr/bin/env python3
"""
Build a Nature Communications-style submission Word (.docx) manuscript directly from
manuscript/ST15_Full_Manuscript_Draft.md, verified summary tables, and all 6 main figures
+ Supplementary Figure S1.
"""

import csv
import json
import os
import re
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

MD_PATH = "manuscript/ST15_Full_Manuscript_Draft.md"
OUT_DOCX = "manuscript/ST15_Global_Manuscript_Submission.docx"

NAVY = RGBColor(0x1A, 0x36, 0x5D)
SLATE = RGBColor(0x2D, 0x37, 0x48)
MUTED = RGBColor(0x4A, 0x55, 0x68)
BLACK = RGBColor(0x11, 0x11, 0x11)

# Gene prefixes / exact gene names that should be italicized in scientific typography
GENE_EXACT = {
    "gyrA", "parC", "ybt", "clb", "iuc", "iro", "rmpA", "rmpADC", "rmpA2", "peg-344",
    "wbdB", "wcaJ", "rfbP", "rfbC", "rfbD", "rffG", "rffH", "brxA", "brxB", "brxC", "brxL",
    "ecoRIIM", "repA", "repE", "rop", "umuD", "hns", "intA", "cscB", "ykoT", "mshA", "bshA",
    "pimB", "tuaB", "murJ", "dfrA23", "fecAR", "terABCDEW", "sil", "czc", "pco",
    "iucABCD-iutA", "iucABCD–iutA", "iroBCDN", "blaKPC", "blaKPC-2", "blaKPC-3", "blaKPC-2/3",
    "blaCTX-M-15", "blaNDM", "blaNDM-1", "blaOXA-48", "blaOXA-232", "blaVIM", "blaVIM-4",
    "blaIMP", "blaIMP-1", "blaSHV-5", "blaTEM-1B", "aac(3)-IId", "aac(3)-IIa", "catA2",
    "rffH/rffG/rfbD/rfbC", "brxA/B/C/L", "sil/czc/pco", "rmpA/rmpADC", "rmpADC/rmpA2",
    "blaIMP-1/blaOXA-48", "iro/rmpADC", "iuc+", "iro+",
}


def clean_latex_math(text):
    """Replace inline LaTeX math with clean Unicode scientific typography."""
    repl = [
        (r"\$\\gamma\s*=\s*([0-9.]+)\$", r"γ = \1"),
        (r"\$\\gamma\$", "γ"),
        (r"\$\\chi\^2\$", "χ²"),
        (r"\$\\beta\$", "β"),
        (r"\$\\Delta\s*\\ge\s*30\\%\$", "Δ ≥ 30%"),
        (r"\$R\^2\s*=\s*([0-9.]+)\$", r"R² = \1"),
        (r"\$P\(n\)\s*=\s*\\kappa n\^\{\\gamma\}\$", "P(n) = κn^γ"),
    ]
    out = text
    for pat, sub in repl:
        out = re.sub(pat, sub, out)
    # Catch any remaining $...$ safely
    out = out.replace("$", "")
    return out


def is_gene_token(tok):
    if tok in GENE_EXACT:
        return True
    if tok.startswith("bla") or tok.startswith("rmpA2_") or tok.startswith("iuc ") or tok.startswith("ybt ") or tok.startswith("clb "):
        return True
    return False


def is_cli_token(tok):
    return tok.startswith("--") or tok.startswith("-") or " " in tok and any(
        w in tok for w in ("kleborate", "treetime", "nucmer", "show-snps", "delta-filter", "show-coords", "snippy", "iqtree")
    )


def add_formatted_runs(p, text, base_size=11, base_color=BLACK, base_bold=False, parse_citations=True):
    """Parse `code`, **bold** (allowing nested *italic*), *italic*, and Nature-style [1,2] superscript citations."""
    text = clean_latex_math(text)
    if parse_citations:
        pattern = re.compile(r"(`[^`]+`|\*\*(?:(?!\*\*).)+\*\*|\*[^*\n]+\*|\s?\[\d+(?:[–\-]\d+)?(?:,\s*\d+(?:[–\-]\d+)?)*\])")
    else:
        pattern = re.compile(r"(`[^`]+`|\*\*(?:(?!\*\*).)+\*\*|\*[^*\n]+\*)")
    pos = 0
    for m in pattern.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            inner = tok[2:-2]
            add_formatted_runs(p, inner, base_size=base_size, base_color=base_color, base_bold=True, parse_citations=parse_citations)
        elif tok.startswith("*") and tok.endswith("*"):
            r = p.add_run(tok[1:-1])
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = True
        elif tok.startswith("`") and tok.endswith("`"):
            inner = tok[1:-1]
            r = p.add_run(inner)
            if is_cli_token(inner):
                r.font.name = "Consolas"
                r.font.size = Pt(max(9, base_size - 1.5))
                r.font.color.rgb = SLATE
            else:
                r.font.name = "Times New Roman"
                r.font.size = Pt(base_size)
                r.font.color.rgb = base_color
                if is_gene_token(inner):
                    r.italic = True
            r.bold = base_bold
        elif parse_citations and "[" in tok and tok.endswith("]"):
            cite_nums = tok.strip()[1:-1]
            r = p.add_run(cite_nums)
            r.font.name = "Times New Roman"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.font.superscript = True
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = "Times New Roman"
        r.font.size = Pt(base_size)
        r.font.color.rgb = base_color
        r.bold = base_bold


def add_page_number_footer(section):
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r1 = p.add_run("Page ")
    r1.font.name = "Times New Roman"
    r1.font.size = Pt(9.5)
    r1.font.color.rgb = MUTED

    fld1 = OxmlElement("w:fldChar")
    fld1.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = "PAGE"
    fld2 = OxmlElement("w:fldChar")
    fld2.set(qn("w:fldCharType"), "separate")
    fld3 = OxmlElement("w:fldChar")
    fld3.set(qn("w:fldCharType"), "end")
    r_pg = p.add_run()
    r_pg.font.name = "Times New Roman"
    r_pg.font.size = Pt(9.5)
    r_pg.font.color.rgb = MUTED
    r_pg._r.append(fld1)
    r_pg._r.append(instr)
    r_pg._r.append(fld2)
    r_pg._r.append(fld3)


def set_three_line_table_borders(table):
    """Apply classic Nature three-line horizontal borders (no vertical lines)."""
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '  <w:top w:val="single" w:sz="12" w:space="0" w:color="1A365D"/>'
        '  <w:bottom w:val="single" w:sz="12" w:space="0" w:color="1A365D"/>'
        '  <w:left w:val="none"/>'
        '  <w:right w:val="none"/>'
        '  <w:insideH w:val="none"/>'
        '  <w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)
    # Bottom rule under header row
    for cell in table.rows[0].cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tcPr.append(parse_xml(
            f'<w:tcBorders {nsdecls("w")}>'
            '  <w:bottom w:val="single" w:sz="6" w:space="0" w:color="1A365D"/>'
            '</w:tcBorders>'
        ))
        tcPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="EDF2F7"/>'))


def style_cell(cell, text, bold=False, align=WD_ALIGN_PARAGRAPH.LEFT, size=8.8, shade=None):
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    p = cell.paragraphs[0]
    p.alignment = align
    p.paragraph_format.space_before = Pt(2.5)
    p.paragraph_format.space_after = Pt(2.5)
    p.paragraph_format.line_spacing = 1.05
    add_formatted_runs(p, text, base_size=size, base_color=BLACK, base_bold=bold)
    if shade:
        cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{shade}"/>'))


def add_section_heading(doc, text, level=1):
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    if level == 1:
        p.paragraph_format.space_before = Pt(14)
        p.paragraph_format.space_after = Pt(6)
        r = p.add_run(text)
        r.font.name = "Times New Roman"
        r.font.size = Pt(13.5)
        r.bold = True
        r.font.color.rgb = NAVY
    else:
        p.paragraph_format.space_before = Pt(10)
        p.paragraph_format.space_after = Pt(4)
        add_formatted_runs(p, text, base_size=11.5, base_color=SLATE, base_bold=True)
    return p


def add_body_paragraph(doc, text, space_after=6, line_spacing=1.18, first_line_indent=0.0):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    if first_line_indent:
        p.paragraph_format.first_line_indent = Inches(first_line_indent)
    add_formatted_runs(p, text, base_size=11, base_color=BLACK)
    return p


def add_bullet_paragraph(doc, text):
    p = doc.add_paragraph(style="List Bullet")
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_before = Pt(1)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.line_spacing = 1.15
    add_formatted_runs(p, text, base_size=10.5, base_color=BLACK)
    return p


def parse_markdown_sections(md_text):
    """Parse top-level ## sections from ST15_Full_Manuscript_Draft.md."""
    lines = md_text.splitlines()
    title = ""
    running_title = ""
    keywords = ""
    sections = []
    cur_h2 = None
    cur_lines = []

    for line in lines:
        if line.startswith("# ") and not title:
            title = line[2:].strip()
            continue
        if line.startswith("**Running title:**"):
            running_title = line.split("**Running title:**", 1)[1].strip()
            continue
        if line.startswith("**Keywords:**"):
            keywords = line.split("**Keywords:**", 1)[1].strip()
            continue
        if line.strip() == "---":
            continue
        if line.startswith("## "):
            if cur_h2 is not None:
                sections.append((cur_h2, cur_lines))
            cur_h2 = line[3:].strip()
            cur_lines = []
        elif cur_h2 is not None:
            cur_lines.append(line)
    if cur_h2 is not None:
        sections.append((cur_h2, cur_lines))
    return title, running_title, keywords, sections


def render_markdown_block(doc, lines):
    """Render paragraphs, ### headings, and bullet/numbered items cleanly."""
    buf = []

    def flush_buf():
        if buf:
            text = " ".join(x.strip() for x in buf if x.strip())
            if text:
                add_body_paragraph(doc, text)
            buf.clear()

    for line in lines:
        s = line.strip()
        if not s:
            flush_buf()
            continue
        if s.startswith("### "):
            flush_buf()
            add_section_heading(doc, s[4:].strip(), level=2)
        elif s.startswith("- "):
            flush_buf()
            add_bullet_paragraph(doc, s[2:].strip())
        elif re.match(r"^\d+\.\s+", s):
            flush_buf()
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.left_indent = Inches(0.25)
            p.paragraph_format.space_before = Pt(1)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, s, base_size=10.5, base_color=BLACK)
        else:
            buf.append(s)
    flush_buf()


def build_table1(doc):
    """Build native three-line Table 1 summarizing the 4 major ST15 sublineages."""
    doc.add_page_break()
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_before = Pt(4)
    p_cap.paragraph_format.space_after = Pt(6)
    p_cap.paragraph_format.keep_with_next = True
    add_formatted_runs(
        p_cap,
        "**Table 1 | Genomic, antimicrobial resistance, virulence, and plasmid profiles of the four major *Klebsiella pneumoniae* ST15 sublineages.**",
        base_size=10.5, base_color=NAVY
    )

    # Load verified pan-genome + Table S1 stats
    s3 = json.load(open("results/summary/step3a_pangenome_summary.json", encoding="utf-8"))["curves"]
    s1_rows = list(csv.DictReader(open("results/summary/table_S1_kl_sublineage_stats.tsv", encoding="utf-8"), delimiter="\t"))
    s1_map = {r["feature"]: r for r in s1_rows}

    headers = ["Feature", "ST15-KL24", "ST15-KL112", "ST15-KL19", "ST15-KL10", "BH-FDR q"]
    rows_data = [
        ("Global cohort isolates (n = 1,031)", "310 (30.1%)", "373 (36.2%)", "128 (12.4%)", "67 (6.5%)", "—"),
        ("Sampling span (years)", "1980–2023", "2004–2023", "2007–2023", "2012–2020", "—"),
        ("Dominant O-antigen locus", "OL2α.1 (100%)", "OL2α.1 (99.2%)", "OL2α.2 (100%)", "OL2α.1 (100%)", "—"),
        ("NCBI assemblies analyzed (n = 862)", "264", "286", "124", "67", "—"),
        ("Core-tree monophyly (F1) / median SNPs", "Basal, paraphyletic / 140", "0.988 / 133", "0.980 / 124", "1.000 / 65", "—"),
        ("Pan-genome clusters / Heaps' γ",
         f"{s3['KL24']['total_pan_genes']:,} / {s3['KL24']['heaps_gamma']:.3f}",
         f"{s3['KL112']['total_pan_genes']:,} / {s3['KL112']['heaps_gamma']:.3f}",
         f"{s3['KL19']['total_pan_genes']:,} / {s3['KL19']['heaps_gamma']:.3f}",
         f"{s3['KL10']['total_pan_genes']:,} / {s3['KL10']['heaps_gamma']:.3f}", "—"),
        ("Strict core clusters (≥99% prevalence)",
         f"{s3['KL24']['strict_core_99pct']:,}",
         f"{s3['KL112']['strict_core_99pct']:,}",
         f"{s3['KL19']['strict_core_99pct']:,}",
         f"{s3['KL10']['strict_core_99pct']:,}", "—"),
        ("Exploratory tMRCA (TreeTime n=859, 95% CI)", "Basal, paraphyletic", "1988.7 (1987.7–1991.4)", "1989.1 (1987.6–1992.0)", "1994.2 (1992.7–1996.5)", "—"),
    ]

    key_feats = [
        ("Triple QRDR (gyrA S83F/D87A + parC S80I)", "Triple QRDR (`gyrA`/`parC`)"),
        ("Any acquired carbapenemase", "Any acquired carbapenemase"),
        ("blaKPC-2 (Abricate ResFinder)", "`blaKPC-2` (ResFinder)"),
        ("blaCTX-M-15 (Abricate ResFinder)", "`blaCTX-M-15` (ResFinder)"),
        ("Kleborate num_resistance_genes", "Acquired AMR genes, median (IQR)"),
        ("ybt 10; ICEKp4", "`ybt 10`; ICEKp4"),
        ("ybt 14; ICEKp12", "`ybt 14`; ICEKp12"),
        ("ybt 17; ICEKp10 + clb 3", "`ybt 17`; ICEKp10 + `clb 3`"),
        ("Aerobactin (iuc+)", "Aerobactin (`iuc+`)"),
        ("rmpA2 truncated (decay)", "Truncated `rmpA2`"),
        ("Convergent Carbapenemase + iuc+", "Carbapenemase + `iuc+` co-occurrence"),
        ("repB(R1701)", "Plasmid replicon `repB(R1701)`"),
        ("IncFII(pSDP9R)", "Plasmid replicon `IncFII(pSDP9R)`"),
        ("IncHI1B(pNDM-MAR)", "Plasmid replicon `IncHI1B(pNDM-MAR)`"),
        ("Abricate PlasmidFinder replicon count", "Plasmid replicons, median (IQR)"),
    ]
    for feat_key, disp in key_feats:
        r = s1_map.get(feat_key)
        if not r:
            continue
        rows_data.append((disp, r["KL24_n264"], r["KL112_n286"], r["KL19_n124"], r["KL10_n67"], r["q_value_BH"]))

    table = doc.add_table(rows=1 + len(rows_data), cols=6)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    col_widths = [Inches(2.15), Inches(0.92), Inches(0.92), Inches(0.92), Inches(0.92), Inches(0.67)]

    for j, h in enumerate(headers):
        cell = table.rows[0].cells[j]
        cell.width = col_widths[j]
        style_cell(cell, h, bold=True, align=WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER, size=8.6)

    for i, rvals in enumerate(rows_data, start=1):
        shade = "F7FAFC" if i % 2 == 0 else None
        for j, val in enumerate(rvals):
            cell = table.rows[i].cells[j]
            cell.width = col_widths[j]
            style_cell(cell, val, bold=(j == 0 and i in (1, 4)), align=WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER, size=8.2, shade=shade)

    set_three_line_table_borders(table)

    p_fn = doc.add_paragraph()
    p_fn.paragraph_format.space_before = Pt(4)
    p_fn.paragraph_format.space_after = Pt(8)
    add_formatted_runs(
        p_fn,
        "*Notes:* Categorical four-way lineage-association comparisons (*n* = 741 major-sublineage NCBI assemblies) used 4×2 Pearson's χ² tests; continuous counts used Kruskal–Wallis tests with Benjamini–Hochberg FDR correction (not adjusted for phylogenetic non-independence). Exploratory TreeTime tMRCAs are point estimates from the *n* = 859 alignment-based run ($R^2 = 0.09$; node-level 95% CIs unavailable). Complete 29-feature comparisons are provided in Supplementary Table S1.",
        base_size=8.8, base_color=MUTED
    )


def parse_figure_legends(lines):
    """Extract individual figure legend blocks keyed by Figure 1..6 and Supplementary Figure S1."""
    legends = {}
    cur_key = None
    cur_title = ""
    cur_body = []
    for line in lines:
        s = line.strip()
        if not s:
            continue
        m = re.match(r"^\*\*(Supplementary Figure S\d+|Figure \d+)\s*\|(.*)\*\*$", s)
        if m:
            if cur_key:
                legends[cur_key] = (cur_title, " ".join(cur_body))
            cur_key = m.group(1).strip()
            cur_title = s
            cur_body = []
        elif cur_key:
            cur_body.append(s)
    if cur_key:
        legends[cur_key] = (cur_title, " ".join(cur_body))
    return legends


def add_figure_pages(doc, legends):
    fig_specs = [
        ("Figure 1", "results/figures/Fig1_ST15_global_clonal_geography.png"),
        ("Figure 2", "results/figures/Fig2_ST15_phylogeny_recombination_pca.png"),
        ("Figure 3", "results/figures/Fig3_ST15_KL19_recomb_haplotype_comparison.png"),
        ("Figure 4", "results/figures/Fig4_ST15_pangenome_and_enrichment.png"),
        ("Figure 5", "results/figures/Fig5_ST15_amr_virulence_plasmid_divergence.png"),
        ("Figure 6", "results/figures/Fig6_ST15_KL19_clade1_vs_clade2.png"),
        ("Figure 7", "results/figures/Fig7_ST15_coancestry_dating_dissemination_plasmid.png"),
    ]
    for key, img_path in fig_specs:
        doc.add_page_break()
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.space_before = Pt(0)
        p_img.paragraph_format.space_after = Pt(8)
        p_img.paragraph_format.keep_with_next = True
        if os.path.exists(img_path):
            p_img.add_run().add_picture(img_path, width=Inches(6.45))
        else:
            p_img.add_run(f"[Missing figure: {img_path}]")

        if key in legends:
            title_md, body_md = legends[key]
            p_leg = doc.add_paragraph()
            p_leg.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p_leg.paragraph_format.space_before = Pt(2)
            p_leg.paragraph_format.space_after = Pt(6)
            p_leg.paragraph_format.line_spacing = 1.12
            add_formatted_runs(p_leg, title_md + " " + body_md, base_size=9.5, base_color=BLACK)


def main():
    md_text = open(MD_PATH, encoding="utf-8").read()
    title, running_title, keywords, sections = parse_markdown_sections(md_text)
    sec_map = {name: lines for name, lines in sections}

    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Inches(8.5)
    sec.page_height = Inches(11.0)
    sec.top_margin = Inches(0.95)
    sec.bottom_margin = Inches(0.95)
    sec.left_margin = Inches(1.0)
    sec.right_margin = Inches(1.0)
    sec.different_first_page_header_footer = True

    # Enable continuous line numbering (Nature Communications reviewer-friendly standard)
    ln_num = OxmlElement("w:lnNumType")
    ln_num.set(qn("w:countBy"), "1")
    ln_num.set(qn("w:restart"), "continuous")
    sec._sectPr.append(ln_num)

    # Running header (pages 2+)
    hp = sec.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    hr = hp.add_run(clean_latex_math(running_title.replace("*", "")))
    hr.font.name = "Times New Roman"
    hr.font.size = Pt(9.0)
    hr.italic = True
    hr.font.color.rgb = MUTED
    add_page_number_footer(sec)

    # Set default Normal style
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)

    # ==================== TITLE PAGE ====================
    p_type = doc.add_paragraph()
    p_type.paragraph_format.space_after = Pt(8)
    rt = p_type.add_run("ARTICLE  |  MANUSCRIPT SUBMISSION DRAFT")
    rt.font.name = "Arial"
    rt.font.size = Pt(8.5)
    rt.bold = True
    rt.font.color.rgb = NAVY

    p_title = doc.add_paragraph()
    p_title.paragraph_format.space_before = Pt(4)
    p_title.paragraph_format.space_after = Pt(12)
    p_title.paragraph_format.line_spacing = 1.18
    add_formatted_runs(p_title, title, base_size=16, base_color=NAVY, base_bold=True)

    # Author list with true Word superscripts
    authors = [
        ("Ping Li", "1,2,†"),
        ("Yanghua Xiao", "1,2,†"),
        ("TianYu Zou", "1,3"),
        ("Yin Huang", "[affiliation pending]"),
        ("Jingwen Zhang", "1,3"),
        ("Feng Nie", "3,5"),
        ("Ying Liu", "2,4"),
        ("Pengxiang Gao", "1,2,*"),
        ("Tianxin Xiang", "2,5,*"),
    ]
    p_auth = doc.add_paragraph()
    p_auth.paragraph_format.space_after = Pt(6)
    p_auth.paragraph_format.line_spacing = 1.15
    for idx, (name, sup) in enumerate(authors):
        if idx > 0:
            r_sep = p_auth.add_run(", ")
            r_sep.font.name = "Times New Roman"
            r_sep.font.size = Pt(11)
            r_sep.font.color.rgb = SLATE
            r_sep.bold = True
        r_name = p_auth.add_run(name)
        r_name.font.name = "Times New Roman"
        r_name.font.size = Pt(11)
        r_name.font.color.rgb = SLATE
        r_name.bold = True
        if sup:
            r_sup = p_auth.add_run(sup)
            r_sup.font.name = "Times New Roman"
            r_sup.font.size = Pt(11)
            r_sup.font.color.rgb = SLATE
            r_sup.bold = True
            r_sup.font.superscript = True

    affiliations = [
        ("1", "Jiangxi Provincial Key Laboratory of Respiratory Diseases, Jiangxi Institute of Respiratory Diseases, Department of Respiratory and Critical Care Medicine, Jiangxi Clinical Research Center for Respiratory Diseases, The First Affiliated Hospital, Jiangxi Medical College, Nanchang University, Nanchang 330006, Jiangxi, China."),
        ("2", "China-Japan Friendship Jiangxi Hospital, National Regional Center for Respiratory Medicine, Nanchang 330200, Jiangxi, China."),
        ("3", "First Clinical Medical College of Nanchang University, Nanchang University, Nanchang 330006, Jiangxi, China."),
        ("4", "Department of Emergency, The First Affiliated Hospital, Jiangxi Medical College, Nanchang University, Nanchang 330006, Jiangxi, China."),
        ("5", "Jiangxi Medical Center for Critical Public Health Events, The First Affiliated Hospital of Nanchang University, Nanchang 330052, Jiangxi, China."),
    ]
    for num, aff_text in affiliations:
        p_af = doc.add_paragraph()
        p_af.paragraph_format.space_before = Pt(0)
        p_af.paragraph_format.space_after = Pt(2)
        p_af.paragraph_format.line_spacing = 1.08
        r_num = p_af.add_run(num)
        r_num.font.name = "Times New Roman"
        r_num.font.size = Pt(9.2)
        r_num.font.color.rgb = MUTED
        r_num.font.superscript = True
        r_txt = p_af.add_run(" " + aff_text)
        r_txt.font.name = "Times New Roman"
        r_txt.font.size = Pt(9.2)
        r_txt.font.color.rgb = MUTED

    p_eq = doc.add_paragraph()
    p_eq.paragraph_format.space_before = Pt(3)
    p_eq.paragraph_format.space_after = Pt(2)
    r_dag = p_eq.add_run("†")
    r_dag.font.name = "Times New Roman"
    r_dag.font.size = Pt(9.2)
    r_dag.font.color.rgb = MUTED
    r_dag.font.superscript = True
    r_eq = p_eq.add_run("These authors contributed equally to this work.")
    r_eq.font.name = "Times New Roman"
    r_eq.font.size = Pt(9.2)
    r_eq.font.color.rgb = MUTED
    r_eq.italic = True

    p_cor = doc.add_paragraph()
    p_cor.paragraph_format.space_before = Pt(1)
    p_cor.paragraph_format.space_after = Pt(8)
    p_cor.paragraph_format.line_spacing = 1.08
    r_star = p_cor.add_run("*")
    r_star.font.name = "Times New Roman"
    r_star.font.size = Pt(9.2)
    r_star.font.color.rgb = MUTED
    r_star.font.superscript = True
    r_cor_lbl = p_cor.add_run("Correspondence: ")
    r_cor_lbl.font.name = "Times New Roman"
    r_cor_lbl.font.size = Pt(9.2)
    r_cor_lbl.font.color.rgb = MUTED
    r_cor_lbl.bold = True
    r_cor_txt = p_cor.add_run(
        "Tianxin Xiang, Jiangxi Medical Center for Critical Public Health Events, The First Affiliated Hospital of Nanchang University, "
        "Nanchang 330052, Jiangxi, China (ndyfy02258@ncu.edu.cn; ORCID: 0009-0007-2638-5518); "
        "Pengxiang Gao, Department of Respiratory and Critical Care Medicine, The First Affiliated Hospital, Jiangxi Medical College, "
        "Nanchang University, Nanchang 330006, Jiangxi, China (gpx@email.ncu.edu.cn)."
    )
    r_cor_txt.font.name = "Times New Roman"
    r_cor_txt.font.size = Pt(9.2)
    r_cor_txt.font.color.rgb = MUTED

    p_meta = doc.add_paragraph()
    p_meta.paragraph_format.space_after = Pt(12)
    p_meta.paragraph_format.line_spacing = 1.15
    add_formatted_runs(p_meta, f"**Running title:** {running_title}\n**Keywords:** {keywords}", base_size=10.0, base_color=SLATE)

    # Abstract on Page 1
    if "Abstract" in sec_map:
        add_section_heading(doc, "Abstract", level=1)
        render_markdown_block(doc, sec_map["Abstract"])

    # ==================== MAIN TEXT ====================
    doc.add_page_break()
    for sec_name in ("Introduction", "Results", "Discussion", "Methods", "Data availability", "Code availability"):
        if sec_name in sec_map:
            add_section_heading(doc, sec_name, level=1)
            render_markdown_block(doc, sec_map[sec_name])

    # ==================== REFERENCES ====================
    if "References" in sec_map:
        doc.add_page_break()
        add_section_heading(doc, "References", level=1)
        for line in sec_map["References"]:
            s = line.strip()
            if not s:
                continue
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.left_indent = Inches(0.30)
            p.paragraph_format.first_line_indent = Inches(-0.30)
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(3.5)
            p.paragraph_format.line_spacing = 1.08
            add_formatted_runs(p, s, base_size=9.5, base_color=BLACK, parse_citations=False)

    # ==================== MANDATORY NATURE COMMUNICATIONS DECLARATIONS ====================
    for sec_name in ("Acknowledgements", "Author contributions", "Competing interests"):
        if sec_name in sec_map:
            add_section_heading(doc, sec_name, level=1)
            render_markdown_block(doc, sec_map[sec_name])

    # ==================== TABLE 1 ====================
    build_table1(doc)

    # ==================== FIGURES 1-7 ====================
    legends = parse_figure_legends(sec_map.get("Figure Legends", []))
    add_figure_pages(doc, legends)

    # ==================== SUPPLEMENTARY TABLES DIRECTORY ====================
    supp_key = next((k for k in sec_map if k.startswith("Supplementary Tables Directory")), None)
    if supp_key:
        doc.add_page_break()
        add_section_heading(doc, "Supplementary Tables Directory (Supplementary_Data_1.xlsx)", level=1)
        render_markdown_block(doc, sec_map[supp_key])

    doc.save(OUT_DOCX)
    sz_mb = os.path.getsize(OUT_DOCX) / (1024 * 1024)
    print(f"Successfully generated {OUT_DOCX} ({sz_mb:.2f} MB)")


if __name__ == "__main__":
    main()
