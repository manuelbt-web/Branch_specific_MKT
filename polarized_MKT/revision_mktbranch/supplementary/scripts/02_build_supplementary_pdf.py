"""Revised Supplementary Material PDF (mktbranch results). Same layout as article/supplemental_pdf/build_supplementary_pdf.py.
Figures: 1-2 UpSet plots (scripts/01_upset_plots.R), 3-4 expression (expression/results/fig_expression_*.png).
Removed: chromosomal distribution figures (old 3-4), GO enrichment figure (no significant term).
Tables: 1 summary of the four MKT tests (results/four_species/summary.tsv), 2-3 PRGdb best hits
(functional/immunity/results/prgdb_final_65_70_v2.tsv), 4-6 pathways with DN/DS > PN/PS and Fisher p < 0.05
(pathways_ppi/results/2dns/fisher_results.tsv, positive_pathways_by_layer.tsv).
Run with the article .venv python (reportlab), from revision_mktbranch/supplementary:
  ../../../../.venv/Scripts/python.exe scripts/02_build_supplementary_pdf.py"""
import csv, re
from pathlib import Path
from PIL import Image
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Table, TableStyle, Paragraph, Spacer, PageBreak, Image as RLImage

HERE = Path(__file__).resolve().parent.parent          # revision_mktbranch/supplementary
REV = HERE.parent                                       # revision_mktbranch
PMKT = REV.parent                                       # polarized_MKT
OUTFILE = HERE / "Supplementary_material.pdf"
FIG = {1: HERE / "figures/supp_fig1_upset4.png", 2: HERE / "figures/supp_fig2_upset6.png", 3: HERE / "figures/supp_fig_upset6_selfers.png",
       4: REV / "expression/results/fig_expression_significant_speltoides.png",
       5: REV / "expression/results/fig_expression_significant_mutica.png"}
# Retained mRNA per species (manuscript Table data_summary), for the percentages of Table 1
NMRNA = {"speltoides": 37209, "mutica": 40905, "tauschii": 39597, "urartu": 37961}
USABLE_WIDTH = letter[0] - 1.0 * inch
USABLE_HEIGHT = letter[1] - 1.0 * inch
SPN = {"speltoides": "Ae. speltoides", "mutica": "Ae. mutica", "tauschii": "Ae. tauschii", "urartu": "T. urartu"}


def build_table(data, col_widths, repeat_rows=1):
    t = Table(data, colWidths=col_widths, repeatRows=repeat_rows)
    t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.35, colors.black), ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#eaeaea")),
                           ("VALIGN", (0, 0), (-1, -1), "TOP"), ("ALIGN", (0, 0), (-1, -1), "LEFT"),
                           ("LEFTPADDING", (0, 0), (-1, -1), 4), ("RIGHTPADDING", (0, 0), (-1, -1), 4),
                           ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
    return t


def fitted_image(path, max_w, max_h):
    with Image.open(path) as im:
        w, h = im.size
    r = min(max_w / w, max_h / h)
    return RLImage(str(path), width=w * r, height=h * r, hAlign="CENTER")


def tsv(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def mating_system_tables(P, heading, build_table, Spacer):
    """Supplementary Tables 7-8: comparison between mating systems at equal polymorphism (P), divergence (D) and branch
    length (t). Sources: outputs/point7_stratified/tables/04_stratified_tests.tsv (CMH, van Elteren),
    outputs/point7_regression/01_regression_results.tsv (Firth, median regression), outputs/point7_testability/03 and 04
    (testable genes only)."""
    O = REV / "outputs"
    TL = {"2sp MKT": "MKT 2sp", "2sp impMKT": "impMKT 2sp", "BS old MKT": "MKT BS", "BS MKT": "MKT BS",
          "BS old impMKT": "impMKT BS", "BS impMKT": "impMKT BS"}
    ORDER = ["MKT 2sp", "impMKT 2sp", "MKT BS", "impMKT BS"]
    fp = lambda p: "&lt;1e-15" if float(p) < 1e-15 else (f"{float(p):.3f}" if float(p) >= 0.001 else f"{float(p):.1e}")
    ci = lambda a, lo, hi, d=2: f"{float(a):.{d}f} [{float(lo):.{d}f}; {float(hi):.{d}f}]"
    st = [r for r in tsv(O / "point7_stratified/tables/04_stratified_tests.tsv") if r["role"] == "main"]
    rg = tsv(O / "point7_regression/01_regression_results.tsv")
    t3 = tsv(O / "point7_testability/03_testable_only_stratified_5x5x5.tsv")
    t4 = tsv(O / "point7_testability/04_testable_only_regression.tsv")
    sets = [("P x D x t (genes with t)", [r for r in st if r["variant"] == "PDt"], {TL[r["test"]]: r for r in rg if r["set"] == "common5"}),
            ("P x D (all two-species genes)", [r for r in st if r["variant"] == "PD"], {TL[r["test"]]: r for r in rg if r["set"] == "all_2sp"}),
            ("P x D x t, testable genes only", None, {TL[r["test"]]: r for r in t4})]
    cand = [[P("<b>Stratification</b>"), P("<b>Test</b>"), P("<b>Genes S / O</b>"), P("<b>Candidates S / O</b>"), P("<b>CMH OR [95% CI]</b>"),
             P("<b>P<sub>Holm</sub></b>"), P("<b>Firth OR [95% CI]</b>"), P("<b>P<sub>Holm</sub></b>")]]
    dos = [[P("<b>Stratification</b>"), P("<b>Test</b>"), P("<b>Genes S / O</b>"), P("<b>Median DoS S / O</b>"), P("<b>van Elteren Z</b>"),
            P("<b>P<sub>Holm</sub></b>"), P("<b>Median regression [95% CI]</b>"), P("<b>P<sub>Holm</sub></b>")]]
    for lab, srows, reg in sets:
        if srows is None:   # testable genes only
            srows = [dict(test=r["test"], n_selfer=r["n_selfer"], n_outcrosser=r["n_outcrosser"], n_cand_selfer=r["cand_selfer"],
                          n_cand_outcrosser=r["cand_outcrosser"], cmh_OR=r["cmh_OR"], cmh_OR_ci_low=r["cmh_OR_ci_low"],
                          cmh_OR_ci_high=r["cmh_OR_ci_high"], cmh_p_holm=r["cmh_p_holm"], ve_Z=r["ve_Z"], ve_p=r["ve_p_holm"],
                          median_DoS_selfer=r["median_DoS_selfer"], median_DoS_outcrosser=r["median_DoS_outcrosser"]) for r in t3]
        srows = sorted(srows, key=lambda r: ORDER.index(TL[r["test"]]))
        for i, r in enumerate(srows):
            t = TL[r["test"]]; g = reg[t]
            fpv = g.get("firth_p_holm"); qpv = g.get("qr_p_holm")
            qlo, qhi = (g["qr_ci_low"], g["qr_ci_high"])
            first = P(lab) if i == 0 else P("")
            cand.append([first, P(t), P(f"{int(r['n_selfer']):,} / {int(r['n_outcrosser']):,}"), P(f"{r['n_cand_selfer']} / {r['n_cand_outcrosser']}"),
                         P(ci(r["cmh_OR"], r["cmh_OR_ci_low"], r["cmh_OR_ci_high"])), P(fp(r["cmh_p_holm"])),
                         P(ci(g["firth_OR"], g.get("firth_OR_ci_low", g.get("firth_ci_low")), g.get("firth_OR_ci_high", g.get("firth_ci_high")))),
                         P(fp(fpv))])
            dos.append([first, P(t), P(f"{int(r['n_selfer']):,} / {int(r['n_outcrosser']):,}"),
                        P(f"{float(r['median_DoS_selfer']):.3f} / {float(r['median_DoS_outcrosser']):.3f}"),
                        P(f"{float(r['ve_Z']):.2f}"), P(fp(r["ve_p"])), P(ci(g["qr_beta"], qlo, qhi, 3)), P(fp(qpv))])
    w = [1.35 * inch, 0.75 * inch, 0.85 * inch, 0.8 * inch, 1.15 * inch, 0.6 * inch, 1.15 * inch, 0.6 * inch]
    note = ("Genes of the two selfing species (S: <i>Ae. tauschii</i>, <i>T. urartu</i>) and of the two outcrossing species "
            "(O: <i>Ae. speltoides</i>, <i>Ae. mutica</i>) were pooled and stratified into quintiles of total polymorphism (P = Pn + Ps), "
            "total divergence (D = Dn + Ds) and branch length (t, codeml; focal branch for the branch-specific (BS) tests, focal plus "
            "outgroup branch for the two-species (2sp) tests); only strata containing both mating systems were kept (5 x 5 x 5 strata; "
            "5 x 5 for P x D). Testable genes: genes for which p &lt; 0.05 with DoS &gt; 0 is attainable given the table margins. "
            "Regressions: mating system and natural cubic splines (3 df) of log P, log D and log t (log P and log D for P x D). "
            "P values corrected with the Holm method over the MKT versions of each analysis.")
    return [Paragraph("Supplementary Table 7. Proportion of positively selected genes (DoS &gt; 0 and <i>p</i> &lt; 0.05) in selfing and "
                      "outcrossing species at equal polymorphism, divergence and branch length.", heading),
            build_table(cand, w), Spacer(1, 0.08 * inch),
            P("CMH: exact Cochran-Mantel-Haenszel common odds ratio of being a candidate in O vs. S. Firth: Firth penalized logistic "
              "regression (odds ratio O vs. S). " + note), PageBreak(),
            Paragraph("Supplementary Table 8. Direction of selection (DoS) in selfing and outcrossing species at equal polymorphism, "
                      "divergence and branch length.", heading),
            build_table(dos, w), Spacer(1, 0.08 * inch),
            P("Median DoS of S and of O genes in the common strata. van Elteren: stratified Wilcoxon rank-sum test (Z &gt; 0: higher DoS "
              "in O). Median regression: difference of conditional median DoS (O - S), 95% CI from 1,000 bootstrap resamples. " + note)]


def go_mutica_table(P, heading, build_table, Spacer):
    """Supplementary Table 9: GO terms of the Ae. mutica candidates against the genome and against the tested genes.
    Source: functional/go/results/table_mutica_go_both_backgrounds.tsv (functional/go/scripts/06_mutica_both_backgrounds.py)."""
    rows = tsv(REV / "functional/go/results/table_mutica_go_both_backgrounds.tsv")
    data = [[P("<b>Ontology</b>"), P("<b>GO term</b>"), P("<b>Candidates</b>"), P("<b>Genome: genes</b>"), P("<b>Genome: adj. <i>p</i></b>"),
             P("<b>Tested genes: genes</b>"), P("<b>Tested genes: adj. <i>p</i></b>"), P("<b><i>T. aestivum</i> genes</b>")]]
    for r in rows:
        data.append([P(r["ontology"]), P(f"{r['description']} ({r['GO_ID']})"), P(r["candidates"]), P(r["genome_background"]),
                     P(f"{float(r['padj_genome']):.3f}"), P(r["tested_background"]), P(f"{float(r['padj_tested']):.3f}"), P(r["genes"])])
    return [Paragraph("Supplementary Table 9. Gene Ontology terms most enriched among the <i>Ae. mutica</i> candidate genes, with the whole "
                      "genome and with the tested genes as background.", heading),
            build_table(data, [0.8 * inch, 1.65 * inch, 0.8 * inch, 0.75 * inch, 0.65 * inch, 0.7 * inch, 0.65 * inch, 1.5 * inch]),
            Spacer(1, 0.08 * inch),
            P("Candidates: number of annotated candidate genes with the term / annotated candidate genes (21 of the 42 branch-specific "
              "candidates; <i>T. aestivum</i> orthologs). Genome: TriticeaeExpDB enrichment against all annotated genes of the genome. "
              "Tested genes: hypergeometric test against the 506 annotated genes tested by the branch-specific MKT or impMKT. Adjusted "
              "<i>p</i>: Benjamini-Hochberg correction. Terms shown: adjusted <i>p</i> &lt; 0.06 against the genome. No term is "
              "significant against the tested genes, and most terms are supported by the same two or three genes.")]


def main():
    ss = getSampleStyleSheet()
    title = ParagraphStyle("T", parent=ss["Title"], fontName="Helvetica-Bold", fontSize=16, leading=19, alignment=TA_LEFT, spaceAfter=10)
    section = ParagraphStyle("S", parent=ss["Heading1"], fontName="Helvetica-Bold", fontSize=14, leading=17, alignment=TA_LEFT, spaceBefore=4, spaceAfter=10)
    heading = ParagraphStyle("H", parent=ss["Heading2"], fontName="Helvetica-Bold", fontSize=12, leading=14, alignment=TA_LEFT, spaceBefore=8, spaceAfter=8)
    body = ParagraphStyle("B", parent=ss["BodyText"], fontName="Helvetica", fontSize=8.5, leading=10, alignment=TA_LEFT)
    cap = ParagraphStyle("C", parent=ss["BodyText"], fontName="Helvetica", fontSize=9.5, leading=12.5, alignment=TA_LEFT, spaceBefore=8)
    idx = ParagraphStyle("I", parent=ss["BodyText"], fontName="Helvetica", fontSize=10, leading=13.5, alignment=TA_LEFT, leftIndent=14, spaceAfter=4)
    P = lambda t: Paragraph(t, body)

    fig_caps = {
        1: ("UpSet plot comparing significant genes detected by MKT-based methods in <i>Ae. speltoides</i> and <i>Ae. mutica</i> (four methods).",
            "UpSet plot comparing the genes under positive selection (DoS &gt; 0 and <i>p</i> &lt; 0.05) detected by four MKT-based methods "
            "(standard MKT and impMKT on two-species alignments, branch-specific MKT and impMKT) in <i>Ae. speltoides</i> and <i>Ae. mutica</i>, "
            "among the genes tested by the four methods (1,070 genes in <i>Ae. speltoides</i>, 652 in <i>Ae. mutica</i>)."),
        2: ("UpSet plot comparing significant genes detected by MKT-based methods (six methods).",
            "UpSet plot comparing the genes under positive selection (DoS &gt; 0 and <i>p</i> &lt; 0.05) detected by six MKT-based methods "
            "(standard MKT and impMKT computed on two-species (2sp) and three-species (3sp) alignments, plus branch-specific (BS) MKT and impMKT) "
            "in <i>Ae. speltoides</i> and <i>Ae. mutica</i>. Each set contains all the candidates of the corresponding method."),
        3: ("UpSet plot comparing significant genes detected by MKT-based methods in <i>Ae. tauschii</i> and <i>T. urartu</i> (six methods).",
            "UpSet plot comparing the genes under positive selection (DoS &gt; 0 and <i>p</i> &lt; 0.05) detected by the six MKT-based methods "
            "of Supplementary Figure 2 in the selfing species <i>Ae. tauschii</i> and <i>T. urartu</i>. Methods without any candidate gene "
            "(branch-specific MKT and impMKT in <i>T. urartu</i>) are not shown. Among the genes tested by the four methods of Supplementary "
            "Figure 1, the same 2 genes were detected by the four methods in <i>Ae. tauschii</i>, and no gene in <i>T. urartu</i>."),
        4: ("Proportion of upregulated genes among candidate genes in <i>Ae. speltoides</i> under powdery mildew and fusarium stresses.",
            "Proportion of up-regulated genes among the branch-specific candidate genes (red) and the other tested genes (blue) of "
            "<i>Ae. speltoides</i>, using the <i>T. aestivum</i> orthologs, for the stresses with a significant difference: powdery mildew "
            "(<i>Blumeria graminis</i>, isolate E09) and stripe rust (<i>Puccinia striiformis</i>, isolate CYR31) infection time courses, and "
            "<i>Fusarium graminearum</i> infection time course. Two-sided Fisher's exact tests: * <i>p</i> &lt; 0.05, ** <i>p</i> &lt; 0.01 "
            "(none significant after Benjamini-Hochberg correction)."),
        5: ("Proportion of up- or downregulated genes among candidate genes in <i>Ae. mutica</i> under heat, powdery mildew, PAMP and fusarium stresses.",
            "Proportion of down-regulated (heat and drought, powdery mildew and stripe rust, <i>Fusarium graminearum</i>) or up-regulated "
            "(PAMP: chitin and flg22) genes among the branch-specific candidate genes (red) and the other tested genes (blue) of "
            "<i>Ae. mutica</i>, using the <i>T. aestivum</i> orthologs, for the stresses with a significant difference. Two-sided Fisher's exact "
            "tests: * <i>p</i> &lt; 0.05 (none significant after Benjamini-Hochberg correction)."),
    }
    story = [Paragraph("Supplementary Material", title), Spacer(1, 0.05 * inch), Paragraph("Supplementary Figures", section)]
    for i in sorted(fig_caps):
        story.append(Paragraph(f"&bull;&nbsp;&nbsp;<b>Supplementary Figure {i}</b>: {fig_caps[i][0]}", idx))
    story.append(PageBreak())
    for i in sorted(fig_caps):
        story += [Paragraph(f"Supplementary Figure {i}", heading), fitted_image(FIG[i], USABLE_WIDTH, USABLE_HEIGHT - 1.6 * inch),
                  Paragraph(fig_caps[i][1], cap), PageBreak()]

    story += [Paragraph("Supplementary Tables", section), Spacer(1, 0.05 * inch)]
    # Table 1: four tests on the three-species alignments
    S = {(r["species"], r["test"]): r for r in tsv(PMKT / "results/four_species/summary.tsv")}
    story.append(Paragraph("Supplementary Table 1. Summary of standard MKT, impMKT (cutoff 0.15), branch-specific MKT, and branch-specific "
                           "impMKT (cutoff 0.15) results across species.", heading))
    t1 = [[P("<b>Species</b>"), P("<b>Set</b>"), P("<b>MKT</b>"), P("<b>impMKT 0.15</b>"), P("<b>Branch-specific MKT</b>"),
           P("<b>Branch-specific impMKT 0.15</b>")]]
    for sp in ("speltoides", "mutica", "tauschii", "urartu"):
        tests = ("MKT_2sp", "impMKT_2sp", "MKT_BS", "impMKT_BS")
        t1.append([P(f"<i>{SPN[sp]}</i>"), P("Analyzed")] +
                  [P(f"{int(S[(sp, t)]['n_tested']):,} ({100 * int(S[(sp, t)]['n_tested']) / NMRNA[sp]:.2f}%)") for t in tests])
        pos = []
        for t in tests:
            n, k = int(S[(sp, t)]["n_tested"]), int(S[(sp, t)]["n_candidates_raw"])
            pos.append(P(f"{k} ({100 * k / n:.2f}%)"))
        t1.append([P(""), P("Positive")] + pos)
    story += [build_table(t1, [1.05 * inch, 0.72 * inch, 1.0 * inch, 1.0 * inch, 1.15 * inch, 1.25 * inch]), Spacer(1, 0.08 * inch),
              P("Tests computed on the three-species alignments: standard MKT and impMKT use the focal species and outgroup 1, the branch-specific "
                "tests use the divergence of the focal branch. For each species, the table shows the number of analyzed genes (with the percentage "
                "relative to the number of retained mRNA of the focal species' transcriptome) and the number of "
                "candidate genes under positive selection (i.e. DoS &gt; 0 and <i>p</i> &lt; 0.05) along with its percentage relative to the "
                "number of analyzed genes."), PageBreak()]
    # Tables 2-3: PRGdb
    PFX = [("Traes_", "Triticum aestivum"), ("TRIUR3_", "Triticum urartu"), ("EMT", "Aegilops tauschii"), ("LOC_Os", "Oryza sativa"),
           ("ORGLA", "Oryza glaberrima"), ("OPUNC", "Oryza punctata"), ("Sevir.", "Setaria viridis"), ("Lus", "Linum usitatissimum"),
           ("MDP", "Malus domestica"), ("Zosma", "Zostera marina"), ("GSMUA_", "Musa acuminata"), ("evm.model.supercontig", "Carica papaya")]
    OLD = {"EVM0007799.1": ("Traes_4AL_AEEF11733.2", "Triticum aestivum")}
    hits = tsv(REV / "functional/immunity/results/prgdb_final_65_70_v2.tsv")
    for n, sp in ((2, "speltoides"), (3, "mutica")):
        story.append(Paragraph(f"Supplementary Table {n}. Best BLAST hits of <i>{SPN[sp]}</i> candidate genes against the PRGdb database.", heading))
        rows = [[P("<b>Gene ID</b>"), P("<b>Gene name</b>"), P("<b>Species</b>"), P("<b>Identity (%)</b>"), P("<b>Coverage (%)</b>")]]
        for r in (r for r in hits if r["species"] == sp):
            name, spe = OLD.get(r["gene"], (re.sub(r"^\d+_", "", r["subject"]), None))
            if spe is None:
                spe = next((s for p_, s in PFX if name.startswith(p_)), "")
            rows.append([P(r["gene"]), P(name), P(f"<i>{spe}</i>" if spe else "not recorded"), P(f"{float(r['identity']):.2f}"),
                         P(f"{float(r['qcov']):.1f}")])
        story += [build_table(rows, [1.35 * inch, 2.4 * inch, 1.7 * inch, 0.8 * inch, 0.8 * inch]), Spacer(1, 0.08 * inch),
                  P("For each gene, PRGdb matches include the gene name, source species, identity percentage and the percentage of the candidate "
                    "protein covered by the alignment (filters: E-value &le; 10<super>-5</super>, identity &ge; 65%, coverage &ge; 70%, "
                    "alignment &ge; 50 amino acids). Species are given when the gene identifier unambiguously identifies the source proteome."),
                  PageBreak()]
    # Tables 4-6: pathways
    fis = [r for r in tsv(REV / "pathways_ppi/results/2dns/fisher_results.tsv")
           if r["direction"] == "DN/DS > PN/PS" and float(r["p_two_sided"]) < 0.05]
    # robust = all four layers with the consistent jackknife (scripts/10_consistent_layers_and_enrichment.py), as in the main-text table
    robust = {(r["species"], r["pathway"]) for r in tsv(REV / "pathways_ppi/results/2dns/robust_pathways_consistent.tsv")}
    lay = {k: {"L4_robust": "TRUE"} for k in robust}
    head = [P("<b>Gene Set</b>"), P("<b>Genes</b>"), P("<b>Length (kb)</b>"), P("<b>Dn/Ds</b>"), P("<b>Pn/Ps</b>"), P("<b><i>P</i></b>"),
            P("<b><i>q</i></b>"), P("<b>Robust</b>")]
    for n, sp in ((4, "speltoides"), (5, "mutica"), (6, "tauschii")):
        rows = [head]
        for r in sorted((r for r in fis if r["species"] == sp), key=lambda r: float(r["p_two_sided"])):
            rob = lay.get((sp, r["pathways"]), {}).get("L4_robust") == "TRUE"
            rows.append([P(r["pathways"]), P(r["n_genes"]), P(f"{float(r['set_length']) / 1000:.1f}"), P(f"{int(r['DN']) / int(r['DS']):.3f}"),
                         P(f"{int(r['PN']) / int(r['PS']):.3f}"), P(f"{float(r['p_two_sided']):.2e}"), P(f"{float(r['q_bh_two_sided']):.2e}"),
                         P("yes" if rob else "")])
        story += [Paragraph(f"Supplementary Table {n}. Pathways showing an excess of nonsynonymous divergence (<i>Dn/Ds</i> &gt; <i>Pn/Ps</i>, "
                            f"two-sided Fisher's exact test <i>P</i> &lt; 0.05) in <i>{SPN[sp]}</i> ({len(rows) - 1} pathways).", heading),
                  build_table(rows, [2.45 * inch, 0.5 * inch, 0.6 * inch, 0.55 * inch, 0.55 * inch, 0.7 * inch, 0.7 * inch, 0.55 * inch]),
                  Spacer(1, 0.08 * inch),
                  P("Genes: number of genes of the pathway; Length: total coding length of the genes; <i>q</i>: Benjamini-Hochberg adjusted "
                    "<i>P</i>. Robust: pathways that also passed the stratified permutation test and the jackknife analysis (main text Table "
                    "of candidate pathways).")]
        if n < 6:
            story.append(PageBreak())
    story.append(PageBreak())
    story += mating_system_tables(P, heading, build_table, Spacer)
    story.append(PageBreak())
    story += go_mutica_table(P, heading, build_table, Spacer)
    doc = SimpleDocTemplate(str(OUTFILE), pagesize=letter, leftMargin=0.5 * inch, rightMargin=0.5 * inch, topMargin=0.5 * inch,
                            bottomMargin=0.5 * inch, title="Supplementary Material", author="")
    doc.build(story)
    print(f"Wrote {OUTFILE} ({OUTFILE.stat().st_size / 1048576:.2f} MB)")
    for sp in ("speltoides", "mutica", "tauschii"):
        print(sp, "pathways:", sum(r["species"] == sp for r in fis), "robust:", sum(lay.get((sp, r["pathways"]), {}).get("L4_robust") == "TRUE" for r in fis if r["species"] == sp))


if __name__ == "__main__":
    main()
