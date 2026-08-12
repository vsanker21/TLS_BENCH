# -*- coding: utf-8 -*-
"""Build TLS-BENCH Aim 1 Results/Methods Word draft with embedded figures."""
from __future__ import annotations

from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
RES = ROOT / "results" / "aim1"
FIG = RES / "figures"
OUT = ROOT / "TLS_BENCH_Aim1_Results_Methods_Draft.docx"


def set_run_font(run, size=11, bold=False, italic=False, color=None):
    run.font.name = "Times New Roman"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    if color is not None:
        run.font.color.rgb = color


def add_para(doc, text, *, size=11, bold=False, italic=False, space_after=8, first_line=True):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(space_after)
    pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    if first_line:
        pf.first_line_indent = Inches(0.3)
    run = p.add_run(text)
    set_run_font(run, size=size, bold=bold, italic=italic)
    return p


def add_heading_custom(doc, text, level=1):
    h = doc.add_heading(text, level=level)
    for run in h.runs:
        set_run_font(run, size=14 if level == 1 else 12, bold=True)
    return h


def add_figure(doc, path: Path, caption: str, width=6.3):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.first_line_indent = Inches(0)
    p.paragraph_format.space_before = Pt(6)
    p.paragraph_format.space_after = Pt(2)
    if path.exists():
        run = p.add_run()
        run.add_picture(str(path), width=Inches(width))
    else:
        run = p.add_run(f"[Missing figure: {path.name}]")
        set_run_font(run, italic=True, color=RGBColor(0x99, 0x00, 0x00))

    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    cap.paragraph_format.first_line_indent = Inches(0)
    cap.paragraph_format.space_after = Pt(12)
    cap.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    r = cap.add_run(caption)
    set_run_font(r, size=10, italic=True)


def add_table_from_df(doc, df: pd.DataFrame, caption: str):
    cap = doc.add_paragraph()
    cap.paragraph_format.first_line_indent = Inches(0)
    cap.paragraph_format.space_before = Pt(6)
    r = cap.add_run(caption)
    set_run_font(r, size=10, italic=True, bold=True)

    table = doc.add_table(rows=1, cols=len(df.columns))
    table.style = "Table Grid"
    hdr = table.rows[0].cells
    for i, c in enumerate(df.columns):
        hdr[i].text = str(c)
        for p in hdr[i].paragraphs:
            for run in p.runs:
                set_run_font(run, size=9, bold=True)
    for _, row in df.iterrows():
        cells = table.add_row().cells
        for i, c in enumerate(df.columns):
            val = row[c]
            if isinstance(val, float):
                cells[i].text = f"{val:.3f}"
            else:
                cells[i].text = str(val)
            for p in cells[i].paragraphs:
                for run in p.runs:
                    set_run_font(run, size=9)
    doc.add_paragraph()


def main():
    jack = pd.read_csv(RES / "aim1_leaderboard_mean_z.csv")
    summary = pd.read_csv(RES / "aim1_summary_all_slides.csv")
    clean = pd.read_csv(RES / "aim1_summary_excl_KC2_LC4.csv")

    label_map = {
        "meylan_tls_rcc": "Meylan RCC TLS",
        "pdac_tls_maturation_core": "PDAC maturation core",
        "nine_gene_tls": "9-gene TLS",
        "twelve_chemokine_tls": "12-chemokine TLS",
    }

    doc = Document()
    section = doc.sections[0]
    section.top_margin = Inches(1)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(1)
    section.right_margin = Inches(1)

    # Title
    t = doc.add_paragraph()
    t.alignment = WD_ALIGN_PARAGRAPH.CENTER
    t.paragraph_format.space_after = Pt(6)
    tr = t.add_run(
        "TLS-BENCH Aim 1 draft: Benchmarking published TLS gene signatures against expert spatial annotation"
    )
    set_run_font(tr, size=16, bold=True)

    st = doc.add_paragraph()
    st.alignment = WD_ALIGN_PARAGRAPH.CENTER
    st.paragraph_format.space_after = Pt(18)
    sr = st.add_run(
        "Results and Methods (computational Analysis draft) — generated 2026-08-12 from locked Aim 1 plan"
    )
    set_run_font(sr, size=11, italic=True)

    note = doc.add_paragraph()
    note.paragraph_format.first_line_indent = Inches(0)
    nr = note.add_run(
        "Working draft for internal revision / Nature Communications Analysis framing. "
        "Claims are discover/predict/nominate only; no wet-lab causality. "
        "Aim 2 confirmatory margin analyses are summarized briefly and expanded elsewhere."
    )
    set_run_font(nr, size=10, italic=True, color=RGBColor(0x44, 0x44, 0x44))

    # Abstract-like blurb
    add_heading_custom(doc, "Summary", 1)
    add_para(
        doc,
        "Tertiary lymphoid structure (TLS) gene signatures are widely used as bulk and spatial proxies for "
        "organised antitumour immunity, yet their agreement with expert histopathological TLS annotation at "
        "Visium resolution is poorly quantified. Using eight expert-annotated kidney and lung Visium slides "
        "(Zenodo 14620362), we benchmarked four published TLS signatures against a hard negative class of "
        "inflammatory aggregates (INFL) and against a generic B-cell control. No candidate signature cleared "
        "a pre-specified mean Δ PR-AUC threshold of +0.05 versus B-cell. The widely used 12-chemokine panel "
        "underperformed B-cell control (mean Δ = −0.043 ± 0.017 jackknife SE; signature-failure). "
        "Lymphoid-structured panels (Meylan; PDAC maturation core) showed only cautionary gains. "
        "These results support a measurement-standard conclusion: published TLS transcriptomic scores are not "
        "interchangeable with expert spatial TLS when discrimination from inflammatory aggregates is required.",
        first_line=True,
    )

    # METHODS
    add_heading_custom(doc, "Methods", 1)
    add_heading_custom(doc, "Datasets and ground truth", 2)
    add_para(
        doc,
        "Primary ground truth comprised eight 10x Visium slides with expert spot labels from Zenodo deposit "
        "14620362 (kidney KC1–KC3; lung LC1–LC5). The authoritative label column was manual_anno, with classes "
        "TLS, INFL (inflammatory/immune aggregate), TUM, NOR, and UNASSIGNED (LC3 additionally contains LN). "
        "Maturity-resolved labels in manual_anno_tls (ETLS, MTLS, GC) were reserved for Aim 2 and were not used "
        "in the Aim 1 primary endpoint. Slides KC2 and LC4 were pre-flagged for possible spatial misalignment "
        "and were retained in primary reporting with a pre-specified leave-out sensitivity analysis.",
    )
    add_para(
        doc,
        "External supportive resources (not required for Aim 1 primary inference) included GSE277116 PDAC "
        "Visium with CODA TLS masks, Zenodo 13764100 PDAC imaging mass cytometry, and CRC Visium/Visium HD "
        "scale-tier deposits (GSE280313; 10x CDN; GSE226997). DAC-restricted raw FASTQ layers were not used.",
    )

    add_heading_custom(doc, "Signature panel and scoring", 2)
    add_para(
        doc,
        "Candidate TLS signatures were locked a priori: twelve_chemokine_tls (Coppola/Messina lineage), "
        "meylan_tls_rcc, nine_gene_tls, and pdac_tls_maturation_core. Negative controls were generic_bcell "
        "(primary) and generic_lymphocyte_aggregate (secondary). Gene lists are deposited in "
        "data/raw/signatures/tls_signature_panel.json. Two scorers were applied without learned gene weights: "
        "(i) mean_z — gene-wise z-score across spots followed by mean over recovered signature genes; "
        "(ii) rank_mean — within-spot percentile ranks averaged over signature genes (AUCell-lite). "
        "Expression matrices were log1p-transformed when maximum values suggested raw counts.",
    )

    add_heading_custom(doc, "Endpoints and decision rules", 2)
    add_para(
        doc,
        "The primary task was binary discrimination of TLS versus INFL spots within each slide. "
        "The primary metric was average precision (PR-AUC). Across slides, we summarised mean "
        "Δ PR-AUC = PR-AUC(signature) − PR-AUC(generic_bcell). Pre-locked decision thresholds were: "
        "mean Δ > +0.05, clear signature advantage; mean Δ < −0.02, signature failure; otherwise cautionary. "
        "Uncertainty for the mean_z leaderboard used leave-one-slide jackknife standard errors. "
        "Secondary analyses included TLS versus all annotated non-TLS spots (excluding UNASSIGNED), "
        "AUROC, and a 4×4 spatial-grid block mean PR-AUC to acknowledge spatial autocorrelation.",
    )
    add_para(
        doc,
        "Analysis code: scripts/aim1_benchmark.py; analysis plan: docs/AIM1_ANALYSIS_PLAN.md; "
        "OSF methods-lock draft: docs/OSF_PREREGISTRATION_DRAFT.md.",
        first_line=False,
    )

    # RESULTS
    add_heading_custom(doc, "Results", 1)
    add_heading_custom(doc, "Expert labels join expression cleanly across all slides", 2)
    add_para(
        doc,
        "All eight h5ad objects loaded with recoverable gene symbols and non-empty TLS and INFL classes. "
        "For the 12-chemokine panel, 11 of 12 genes were present (CCL3 absent from the Visium feature table). "
        "Generic B-cell genes were fully recovered (9/9). Gate 0 confirmed label–expression join integrity "
        "prior to the full Aim 1 panel.",
    )

    add_heading_custom(doc, "No TLS signature clears the pre-specified advantage threshold", 2)
    add_para(
        doc,
        "On the primary TLS-versus-INFL task using mean_z scoring, no candidate exceeded +0.05 mean Δ PR-AUC "
        "versus generic B-cell (Figure 1; Table 1). Meylan RCC TLS ranked first (mean Δ = +0.036, jackknife SE = 0.016; "
        "cautionary). PDAC maturation core was second (+0.028 ± 0.020; cautionary). The 9-gene panel "
        "(−0.021 ± 0.020) and the 12-chemokine panel (−0.043 ± 0.017) met the signature-failure threshold. "
        "Thus H1-insurance is activated for widely used chemokine-centric TLS calling.",
    )

    add_figure(
        doc,
        FIG / "Fig1_aim1_leaderboard_mean_z.png",
        "Figure 1. Aim 1 primary leaderboard. Bars show mean Δ PR-AUC versus generic B-cell on TLS vs INFL "
        "(mean_z scorer) across eight slides; error bars are leave-one-slide jackknife SE. Dashed lines mark "
        "pre-locked decision thresholds (+0.05 clear advantage; −0.02 signature failure).",
    )

    # Table 1
    t1 = jack.copy()
    t1["Signature"] = t1["signature"].map(label_map)
    t1 = t1[["Signature", "mean_delta_pr_auc_vs_bcell", "jackknife_se", "verdict", "n_slides"]]
    t1.columns = ["Signature", "Mean Δ PR-AUC", "Jackknife SE", "Verdict", "n slides"]
    add_table_from_df(doc, t1, "Table 1. mean_z leaderboard for TLS vs INFL (primary endpoint).")

    add_heading_custom(doc, "Per-slide heterogeneity and flagged-slide sensitivity", 2)
    add_para(
        doc,
        "Per-slide Δ PR-AUC values were heterogeneous but directionally consistent for the 12-chemokine failure "
        "(negative on 7/8 slides; Figure 2). Excluding pre-flagged KC2 and LC4 did not rescue chemokine panels "
        "and did not elevate Meylan or PDAC maturation above the +0.05 threshold (best leave-out: Meylan mean_z "
        "Δ = +0.044). Absolute PR-AUC values were often high because TLS outnumbered INFL on several slides; "
        "ranking relative to B-cell therefore remains the decision-relevant quantity (Figure 4).",
    )
    add_figure(
        doc,
        FIG / "Fig2_aim1_per_slide_delta_heatmap.png",
        "Figure 2. Per-slide Δ PR-AUC heatmap (TLS vs INFL; mean_z). Bold red sample labels denote slides "
        "pre-flagged for possible misalignment (KC2, LC4).",
    )
    add_figure(
        doc,
        FIG / "Fig4_aim1_absolute_prauc_box.png",
        "Figure 4. Absolute PR-AUC distributions for each TLS signature versus the paired generic B-cell "
        "control across slides (mean_z).",
    )

    add_heading_custom(doc, "Dual scorers and spatial-block analyses agree on failures", 2)
    add_para(
        doc,
        "Rank_mean scoring reproduced the qualitative leaderboard: PDAC maturation and Meylan remained cautionary "
        "(+0.015 and +0.013), whereas 9-gene and 12-chemokine failed (−0.052 and −0.089). Slide-wise concordance "
        "between scorers is shown in Figure 3. Mean spatial-block Δ PR-AUC (4×4 array grid) agreed in sign with "
        "slide-level Δ for both failing chemokine/compact panels and the top lymphoid-structured candidates "
        "(Figure 5), indicating that the primary conclusions are not artefacts of ignoring spatial dependence "
        "in a single pooled AUROC.",
    )
    add_figure(
        doc,
        FIG / "Fig3_aim1_scorer_concordance.png",
        "Figure 3. Concordance of slide-level Δ PR-AUC between mean_z and rank_mean scorers.",
    )
    add_figure(
        doc,
        FIG / "Fig5_aim1_spatial_block_concordance.png",
        "Figure 5. Agreement between slide-level and spatial-block mean Δ PR-AUC (mean_z).",
    )

    add_heading_custom(doc, "Brief Aim 2 context (not primary)", 2)
    add_para(
        doc,
        "Exploratory and confirmatory Aim 2 analyses asked whether organiser-fibroblast programmes separate "
        "mature (MTLS/GC) from early (ETLS) TLS after residualizing on B-cell, including excluded-margin collars. "
        "The pre-specified confirmatory margin residual contrast did not meet success criteria "
        "(mean Δ ≈ +0.014; Wilcoxon p = 1.0; n = 6 slides). A PDAC CODA TLS-versus-non-TLS residual transfer "
        "was directionally supportive (mean Δ ≈ +0.085 across 12 samples) but does not establish mature-versus-early "
        "mechanisms. Aim 2 is therefore reported as cautionary/null at the confirmatory endpoint and does not "
        "override the Aim 1 measurement conclusion.",
    )

    add_heading_custom(doc, "Discussion points for the Analysis paper", 1)
    add_para(
        doc,
        "First, TLS signature choice materially changes apparent performance against expert spatial labels; "
        "chemokine-only scores can be inferior to a generic B-cell programme on the scientifically relevant "
        "hard negative (INFL). Second, high absolute PR-AUC should not be interpreted as TLS specificity without "
        "B-cell-controlled contrasts and prevalence-aware metrics. Third, kidney/lung expert Visium remains the "
        "primary ground truth here; CRC/PDAC resources provide scale and transfer context rather than replacing "
        "expert TLS/INFL labels. These findings nominate a reporting standard for spatial immuno-oncology: "
        "TLS signatures should be benchmarked against expert annotation with inflammatory-aggregate negatives "
        "and explicit negative-control programmes before being used as TLS callers.",
    )

    add_heading_custom(doc, "Data and code availability (draft text)", 1)
    add_para(
        doc,
        "Expert-annotated Visium objects: Zenodo 14620362. Signature panel and Aim 1 scripts are in the TLS_BENCH "
        "repository (scripts/aim1_benchmark.py; scripts/make_aim1_figures.py). Figure source data corresponding to "
        "Tables/Figures are in results/aim1/*.csv. An OSF methods-lock draft is prepared in "
        "docs/OSF_PREREGISTRATION_DRAFT.md for timestamped deposition.",
        first_line=False,
    )

    # Supplementary-ish numeric appendix
    add_heading_custom(doc, "Appendix: summary tables", 1)
    s1 = summary[summary["scorer"] == "mean_z"].copy()
    s1["Signature"] = s1["signature"].map(label_map)
    s1 = s1[
        [
            "Signature",
            "mean_delta_pr_auc_vs_bcell",
            "mean_pr_auc",
            "mean_pr_auc_bcell",
            "mean_delta_block_pr_auc_vs_bcell",
            "n_slides_sig_wins_bcell",
        ]
    ]
    s1.columns = [
        "Signature",
        "Mean Δ",
        "Mean PR-AUC",
        "Mean PR-AUC B-cell",
        "Mean block Δ",
        "Slides signature > B-cell",
    ]
    add_table_from_df(doc, s1, "Table A1. mean_z aggregate metrics (all slides).")

    c1 = clean[clean["scorer"] == "mean_z"].copy()
    c1["Signature"] = c1["signature"].map(label_map)
    c1 = c1[["Signature", "mean_delta_pr_auc_vs_bcell", "n_slides_sig_wins_bcell"]]
    c1.columns = ["Signature", "Mean Δ (excl. KC2/LC4)", "Slides signature > B-cell"]
    add_table_from_df(doc, c1, "Table A2. Sensitivity excluding flagged slides KC2 and LC4 (mean_z).")

    doc.save(OUT)
    print("Wrote", OUT)


if __name__ == "__main__":
    main()
