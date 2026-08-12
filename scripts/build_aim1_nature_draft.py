# -*- coding: utf-8 -*-
"""Nature-standard Aim 1 revised Results/Methods Word draft."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
RES = ROOT / "results" / "aim1_revision"
FIG = RES / "figures"
OUT = ROOT / "TLS_BENCH_Aim1_Nature_Draft_Revised.docx"

LABELS = {
    "meylan_tls_rcc": "Meylan RCC TLS",
    "pdac_tls_maturation_core": "PDAC maturation core",
    "nine_gene_tls": "9-gene TLS",
    "eleven_chemokine_measurable": "11-chemokine (Visium-measurable)",
    "twelve_chemokine_tls": "12-chemokine (nominal)",
}


def font(run, size=11, bold=False, italic=False, color=None):
    run.font.name = "Times New Roman"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    if color:
        run.font.color.rgb = color


def para(doc, text, *, size=11, bold=False, italic=False, indent=True, after=8):
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.first_line_indent = Inches(0.3 if indent else 0)
    r = p.add_run(text)
    font(r, size=size, bold=bold, italic=italic)
    return p


def heading(doc, text, level=1):
    h = doc.add_heading(text, level=level)
    for r in h.runs:
        font(r, size=14 if level == 1 else 12, bold=True)


def figure(doc, path: Path, caption: str, width=6.3):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.first_line_indent = Inches(0)
    if path.exists():
        p.add_run().add_picture(str(path), width=Inches(width))
    else:
        r = p.add_run(f"[Missing {path.name}]")
        font(r, italic=True, color=RGBColor(0x99, 0, 0))
    c = doc.add_paragraph()
    c.paragraph_format.first_line_indent = Inches(0)
    c.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    c.paragraph_format.space_after = Pt(12)
    r = c.add_run(caption)
    font(r, size=9, italic=True)


def table(doc, df: pd.DataFrame, caption: str):
    c = doc.add_paragraph()
    c.paragraph_format.first_line_indent = Inches(0)
    r = c.add_run(caption)
    font(r, size=9, bold=True, italic=True)
    t = doc.add_table(rows=1, cols=len(df.columns))
    t.style = "Table Grid"
    for i, col in enumerate(df.columns):
        t.rows[0].cells[i].text = str(col)
        for p in t.rows[0].cells[i].paragraphs:
            for run in p.runs:
                font(run, size=8, bold=True)
    for _, row in df.iterrows():
        cells = t.add_row().cells
        for i, col in enumerate(df.columns):
            v = row[col]
            cells[i].text = f"{v:.3f}" if isinstance(v, float) else str(v)
            for p in cells[i].paragraphs:
                for run in p.runs:
                    font(run, size=8)
    doc.add_paragraph()


def main():
    report = json.loads((RES / "AIM1_REVISION_REPORT.json").read_text(encoding="utf-8"))
    vis = pd.read_csv(RES / "aim1_visium_leaderboard.csv")
    pdac = pd.read_csv(RES / "aim1_pdac_coda_leaderboard.csv")
    prev = pd.read_csv(RES / "aim1_tls_infl_prevalence.csv")
    organ = pd.read_csv(RES / "aim1_organ_stratified_delta.csv")
    mat = pd.read_csv(RES / "aim1_maturity_staging_summary.csv")
    bulk = json.loads((RES / "bulk_11_vs_12_concordance.json").read_text(encoding="utf-8"))
    dol = report["division_of_labour"]
    aim2 = report["aim2_pvalue_note"]

    doc = Document()
    for s in doc.sections:
        s.top_margin = s.bottom_margin = s.left_margin = s.right_margin = Inches(1)

    # Title — actionable recommendation framing
    t = doc.add_paragraph()
    t.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = t.add_run(
        "A generic B-cell programme outperforms published TLS gene signatures "
        "for spatial detection of tertiary lymphoid structures versus inflammatory aggregates"
    )
    font(r, size=14, bold=True)

    st = doc.add_paragraph()
    st.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = st.add_run(
        "TLS-BENCH Aim 1 — revised Results & Methods draft (Nature Communications Analysis framing)\n"
        "Computational study · generated 2026-08-12 · pre-locked thresholds retained"
    )
    font(r, size=10, italic=True)

    para(
        doc,
        "Working manuscript text for internal revision. Discover/predict/nominate claims only. "
        "Pre-locked Δ PR-AUC thresholds (+0.05 clear advantage; −0.02 signature failure) and "
        "leave-one-slide jackknife standard errors are unchanged from the locked Aim 1 plan.",
        indent=False,
        italic=True,
        size=9,
    )

    heading(doc, "Abstract", 1)
    para(
        doc,
        "Tertiary lymphoid structure (TLS) transcriptomic signatures are widely used as spatial and bulk "
        "proxies for organised antitumour immunity, yet their agreement with expert annotation—and their "
        "advantage over simpler lymphoid programmes—remains poorly quantified. We benchmarked published TLS "
        "signatures against expert Visium spot labels (Zenodo 14620362; kidney and lung; n = 8 slides) on the "
        "hard task of separating TLS from inflammatory aggregates (INFL), using a generic B-cell score as the "
        "primary control. No candidate cleared a pre-specified mean Δ PR-AUC of +0.05 versus B-cell. The "
        "classical 12-chemokine panel cannot be completely measured on these Visium feature tables (CCL3 "
        "absent); its Visium-measurable 11-gene subset underperformed B-cell control (mean Δ = −0.043 ± 0.017). "
        "Bulk TCGA scores of the 11- and 12-gene panels were nearly identical (Pearson r = 0.996), indicating "
        "that spatial underperformance is not an artefact of omitting CCL3 alone. Promoting PDAC Visium with "
        "H&E-derived CODA TLS masks (GSE277116; n = 12) as an Aim 1 replication cohort preserved the ranking "
        "of lymphoid-structured panels above chemokine panels, without any signature exceeding +0.05. "
        "Critically, generic B-cell scores failed to stage mature (MTLS/GC) versus early (ETLS) TLS "
        f"(mean AUROC = {dol['bcell_mean_auroc_mature_vs_early']:.3f}), whereas organiser-fibroblast programmes "
        f"improved staging (Δ AUROC = +{dol['best_structured']['mean_delta_auroc_vs_bcell']:.3f}). "
        "We therefore recommend a division of labour: use a compact B-cell programme for spatial TLS detection "
        "against inflammatory aggregates, and reserve structured lymphoid/organiser signatures for maturity staging.",
    )

    heading(doc, "Methods", 1)
    heading(doc, "Primary ground truth and replication cohort", 2)
    para(
        doc,
        "Primary ground truth was Zenodo 14620362 Visium with expert manual_anno labels (TLS, INFL, TUM, NOR, "
        "UNASSIGNED) on kidney (KC1–KC3) and lung (LC1–LC5) slides. The primary task was TLS versus INFL. "
        "Maturity labels (manual_anno_tls: ETLS, MTLS, GC) were used only for the staging analysis below. "
        "KC2 and LC4 were pre-flagged for possible misalignment and retained with leave-out sensitivity.",
    )
    para(
        doc,
        "As an Aim 1 replication cohort with an independent annotation modality, we analysed GSE277116 PDAC "
        "Visium joined to CODA TLS masks (0–100). TLS-positive spots were defined as TLS ≥ 50; negatives were "
        "TLS = 0, preferentially restricted to tumour-rich CODA context when available. This yields twelve "
        "samples and an H&E/CODA-derived rather than expert spot-histology label, testing whether the "
        "leaderboard transfers across annotation methods.",
    )

    heading(doc, "Signature operationalisation and the CCL3 measurement issue", 2)
    para(
        doc,
        "Candidate signatures: Meylan RCC TLS, PDAC maturation core, 9-gene TLS, and the Coppola/Messina "
        "12-chemokine panel. Primary negative control: generic B-cell (MS4A1, CD79A/B, CD19, BANK1, CD22, "
        "PAX5, IGKC, IGHM). Scorer for primary reporting: mean_z (pre-locked).",
    )
    para(
        doc,
        "CCL3 was absent from both Zenodo USZ and GSE277116 Visium feature tables. We therefore treat the "
        "Visium-measurable 11-gene chemokine subset (all 12-chemokine genes except CCL3) as the "
        "platform-honest operationalisation of that panel and report it as the primary chemokine result. "
        "The nominal 12-gene score on Visium is numerically identical to the 11-gene score when CCL3 is "
        "missing. To test whether the subset recapitulates the full panel where CCL3 is present, we computed "
        "both scores across TCGA bulk tumours (Toil RSEM gene TPM via UCSC Xena; "
        f"n = {bulk['n_samples']}). Pearson r = {bulk['pearson_r_11_vs_12']:.4f}; "
        f"Spearman ρ = {bulk['spearman_r_11_vs_12']:.4f}.",
    )

    heading(doc, "Endpoints, prevalence, and decision rules", 2)
    para(
        doc,
        "Primary endpoint: within-slide PR-AUC for TLS versus INFL (or TLS+ versus TLS− in PDAC CODA); "
        "across slides/samples, mean Δ PR-AUC versus generic B-cell. Pre-locked thresholds: Δ > +0.05 clear "
        "advantage; Δ < −0.02 signature failure; otherwise cautionary. Jackknife SE across slides for the "
        "Visium cohort. Because TLS outnumbered INFL on most Visium slides, absolute PR-AUC is prevalence-"
        "inflated; we therefore co-report per-slide TLS prevalence, AUROC, and AP − prevalence, while "
        "retaining Δ-versus-B-cell as the decision metric.",
    )

    heading(doc, "Staging (division-of-labour) analysis", 2)
    para(
        doc,
        "To test whether B-cell control advantage on detection is tautological, we asked whether the same "
        "B-cell score distinguishes mature (MTLS+GC) from early (ETLS) TLS. Structured programmes "
        "(Meylan, PDAC maturation, organiser fibroblast), including B-cell-residualised organiser scores, "
        "were compared by within-slide AUROC and PR-AUC. A division of labour is supported if B-cell staging "
        "AUROC is near chance while structured programmes improve staging.",
    )

    heading(doc, "Results", 1)
    heading(doc, "A generic B-cell programme wins the detection leaderboard", 2)
    para(
        doc,
        "On expert Visium TLS-versus-INFL, no candidate cleared +0.05 mean Δ PR-AUC versus B-cell (Figure 1a; "
        "Table 1). Meylan ranked first but remained cautionary (+0.036 ± 0.016). The Visium-measurable "
        "11-chemokine panel failed (−0.043 ± 0.017), identical to the nominal 12-gene score on this platform. "
        "AUROC deltas agreed in sign (Table 1). On PDAC CODA replication (Figure 1b), Meylan again ranked "
        "first without clearing threshold (+0.019), and chemokine panels were near zero versus B-cell "
        "(cautionary, not failure, under a different negative-class definition).",
    )
    figure(
        doc,
        FIG / "Fig1_dual_cohort_leaderboard.png",
        "Figure 1. Dual-cohort Aim 1 leaderboard. Mean Δ PR-AUC versus generic B-cell for published TLS "
        "signatures on (a) expert Visium TLS vs INFL and (b) PDAC CODA TLS+ vs TLS−. Dashed lines: pre-locked "
        "thresholds (+0.05 / −0.02). Error bars in (a): leave-one-slide jackknife SE.",
    )

    t1 = vis[vis["signature"].isin(LABELS)].copy()
    t1["Signature"] = t1["signature"].map(LABELS)
    t1 = t1[["Signature", "mean_delta_pr", "jackknife_se", "mean_delta_auroc", "mean_prevalence", "verdict", "n_slides"]]
    t1.columns = ["Signature", "Mean Δ PR-AUC", "Jackknife SE", "Mean Δ AUROC", "Mean TLS prevalence", "Verdict", "n"]
    table(doc, t1, "Table 1. Expert Visium leaderboard (TLS vs INFL; mean_z). Pre-locked thresholds applied.")

    t1b = pdac[pdac["signature"].isin(LABELS)].copy()
    t1b["Signature"] = t1b["signature"].map(LABELS)
    t1b = t1b[["Signature", "mean_delta_pr", "mean_delta_auroc", "mean_prevalence", "verdict", "n_slides"]]
    t1b.columns = ["Signature", "Mean Δ PR-AUC", "Mean Δ AUROC", "Mean TLS prevalence", "Verdict", "n"]
    table(doc, t1b, "Table 2. PDAC CODA replication leaderboard (TLS+ vs TLS−; mean_z).")

    heading(doc, "The 12-chemokine panel is incompletely measurable on Visium", 2)
    para(
        doc,
        "CCL3 was missing from Visium feature tables in both cohorts. Bulk TCGA concordance between 11- and "
        f"12-gene chemokine scores was near-perfect (Pearson r = {bulk['pearson_r_11_vs_12']:.3f}; Figure 5). "
        "Thus the spatial finding is correctly framed as: the classical 12-chemokine TLS panel cannot be "
        "completely measured on the dominant spatial transcriptomic platform used here, and its measurable "
        "subset underperforms a generic B-cell control for TLS-versus-INFL discrimination. This is a "
        "measurement-standard result, not a claim about an unevaluable full 12-gene vector.",
    )
    figure(
        doc,
        FIG / "Fig5_bulk_11_vs_12_concordance.png",
        "Figure 5. TCGA bulk concordance of 11-gene Visium-measurable versus full 12-chemokine scores.",
    )

    heading(doc, "Prevalence inflates absolute PR-AUC; Δ and AUROC protect inference", 2)
    para(
        doc,
        "TLS prevalence among TLS+INFL spots exceeded 0.5 on six of eight slides and reached 0.89 on LC3 "
        "(Figure 2a; Table 3). Absolute PR-AUC is therefore not interpretable as rare-event precision. "
        "Slide-level Δ PR-AUC and Δ AUROC versus B-cell remained concordant (Figure 2b), and AP − prevalence "
        "deltas preserved the chemokine failure and Meylan cautionary status.",
    )
    figure(
        doc,
        FIG / "Fig2_prevalence_and_auroc.png",
        "Figure 2. (a) Per-slide TLS prevalence on the TLS-vs-INFL task. (b) Concordance of Δ PR-AUC and Δ AUROC.",
    )
    prev_t = prev.copy()
    prev_t["TLS prevalence"] = prev_t["tls_prevalence"].round(3)
    prev_t = prev_t.rename(columns={"sample": "Slide", "organ": "Organ", "n_tls": "n TLS", "n_infl": "n INFL"})
    table(doc, prev_t[["Slide", "Organ", "n TLS", "n INFL", "TLS prevalence"]], "Table 3. Per-slide class counts and TLS prevalence (TLS vs INFL).")

    heading(doc, "Meylan’s cautionary rank is not a kidney-only transfer artefact", 2)
    para(
        doc,
        "Because Meylan was derived in RCC and three Visium slides are kidney, we stratified Δ PR-AUC by organ "
        "(Figure 4). Meylan’s mean Δ was lower in kidney (+0.014; n = 3) than in lung (+0.049; n = 5). "
        "The cautionary overall rank is therefore not explained by home-tissue advantage; if anything, "
        "kidney performance is weaker. Neither organ stratum cleared +0.05.",
    )
    figure(
        doc,
        FIG / "Fig4_organ_stratification.png",
        "Figure 4. Organ-stratified mean Δ PR-AUC versus B-cell on expert Visium.",
    )

    heading(doc, "Division of labour: B-cell detects; structured programmes stage", 2)
    para(
        doc,
        f"Generic B-cell AUROC for mature versus early TLS was {dol['bcell_mean_auroc_mature_vs_early']:.3f} "
        "(near chance), despite B-cell superiority on TLS-versus-INFL detection. Organiser-fibroblast "
        f"scoring improved staging (mean AUROC = {dol['best_structured']['mean_auroc']:.3f}; "
        f"Δ versus B-cell = +{dol['best_structured']['mean_delta_auroc_vs_bcell']:.3f}; "
        f"{int(dol['best_structured']['n_slides_beats_bcell'])}/7 slides). "
        "This complementary test shows that the B-cell control is not merely a tautological TLS detector: "
        "it fails the staging task that structured TLS/organiser programmes begin to address (Figure 3). "
        "The actionable recommendation is therefore not that TLS biology reduces to B cells, but that "
        "detection and staging require different score classes.",
    )
    figure(
        doc,
        FIG / "Fig3_division_of_labour.png",
        "Figure 3. Division of labour. Detection (TLS vs INFL PR-AUC) versus staging (mature vs early AUROC).",
    )

    mshow = mat[mat["programme"].isin([
        "generic_bcell", "organiser_fibroblast", "meylan_tls_rcc", "pdac_tls_maturation_core",
        "organiser_fibroblast__resid_bcell", "eleven_chemokine_measurable",
    ])].copy()
    mshow["Programme"] = mshow["programme"].map(lambda x: LABELS.get(x, x))
    mshow = mshow[["Programme", "mean_auroc", "mean_delta_auroc_vs_bcell", "mean_pr_auc", "n_slides_beats_bcell"]]
    mshow.columns = ["Programme", "Mean AUROC", "Δ AUROC vs B-cell", "Mean PR-AUC", "Slides > B-cell"]
    table(doc, mshow, "Table 4. Maturity staging (MTLS/GC vs ETLS) on expert Visium.")

    figure(
        doc,
        FIG / "Fig6_cross_cohort_forest.png",
        "Figure 6. Cross-cohort forest plot for Meylan and Visium-measurable chemokine Δ PR-AUC versus B-cell.",
    )

    heading(doc, "Aim 2 confirmatory margin contrast — reporting note", 2)
    para(
        doc,
        f"The pre-specified Aim 2 excluded-margin organiser residual contrast (n = {aim2['n_slides']} slides) "
        f"yielded mean Δ = {aim2['mean_delta']:.3f} and Wilcoxon p = {aim2['wilcoxon_p']}. "
        f"{aim2['correct_interpretation']}",
    )

    heading(doc, "Discussion", 1)
    para(
        doc,
        "What the pre-specified thresholds support is operational, not rhetorical: use a B-cell programme "
        "for spatial TLS-versus-inflammatory detection; do not use chemokine panels as spatial TLS callers; "
        "treat maturity staging as unresolved. No published TLS signature cleared a pre-specified advantage "
        "threshold over a compact generic B-cell programme, and chemokine-based panels underperformed that "
        "control on expert Visium. Chemokine panels are additionally handicapped on Visium by incomplete "
        "gene recovery (CCL3). Structured lymphoid signatures remain useful candidates for maturity staging, "
        "where B-cell scores are near chance. Replication across expert Visium labels and CODA masks moves "
        "the claim from a single-dataset observation toward a benchmark. Pre-locked thresholds were retained; "
        "that the best Visium candidate missed +0.05 is a feature of analytical credibility, not a weakness.",
    )

    heading(doc, "Data and code", 1)
    para(
        doc,
        "Primary Visium ground truth: Zenodo 14620362. Transfer: GSE277116 + CODA; supportive IMC: Zenodo 13764100. "
        "TCGA expression via UCSC Xena Toil (exploratory Aim 3 only; hard-stop inconclusive). "
        "Analysis code and frozen outputs: https://github.com/vsanker21/TLS_BENCH (release tag v1.0.0-benchmark); "
        "archived code DOI: https://doi.org/10.5281/zenodo.21906810. "
        "Methods-lock / OSF registration (verifies pre-locked thresholds): https://osf.io/PENDING. "
        "Key scripts: aim1_revision_suite.py, aim2_formal_margin.py, aim3_bulk_consequence.py; "
        "plan: docs/AIM1_ANALYSIS_PLAN.md.",
        indent=False,
    )

    doc.save(OUT)
    print("Wrote", OUT)


if __name__ == "__main__":
    main()
