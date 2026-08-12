# -*- coding: utf-8 -*-
"""
Targeted manuscript spine rewrite around Amendment A1 (no full regenerate).
Edits TLS_BENCH_Aim1_Nature_Draft_Revised.docx in place.
"""
from __future__ import annotations

import json
from copy import deepcopy
from pathlib import Path

from docx import Document
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
DOCX = ROOT / "TLS_BENCH_Aim1_Nature_Draft_Revised.docx"
OUT_VERIFY = ROOT / "results" / "aim_extension_a1" / "_spine_patch_verify.txt"

TITLE = (
    "Spatial TLS calling is composition-limited on Visium: gene-signature failure, "
    "synthetic purity breakdown, method-class benchmarking, and a calibrated caller"
)

SUBTITLE = (
    "TLS-BENCH — Nature Communications Analysis draft · Amendment A1 integrated · "
    "Aim 1 thresholds unchanged · OSF 10.17605/OSF.IO/QPKBF (parent) · "
    "10.17605/OSF.IO/HZ9JM (A1) · Zenodo 10.5281/zenodo.21907502"
)

FRAMING = (
    "Working manuscript for submission freeze. Aim 1 pre-locked Δ PR-AUC thresholds "
    "(+0.05 clear advantage; −0.02 signature failure) remain unchanged. Amendment A1 "
    "analyses were declared openly (OSF/Zenodo) and are promoted here from appendices "
    "into the primary claim: spatial TLS detection is composition-limited more than "
    "size-limited; chemokine panels fail purity recovery; unsupervised domains and "
    "NNLS deconvolution do not rescue detection; a calibrated gene-set caller is released."
)

ABSTRACT = (
    "Tertiary lymphoid structure (TLS) gene signatures are widely used to call organised "
    "immunity from spatial transcriptomes, yet it has been unclear whether their failures "
    "reflect gene-list choice, Visium resolution, spot composition, or method class. "
    "We benchmarked published TLS signatures against expert Visium labels (Zenodo 14620362; "
    "n = 8 slides) on TLS versus inflammatory aggregate under pre-locked Δ PR-AUC thresholds "
    "versus a generic B-cell programme. No signature cleared +0.05; the Visium-measurable "
    "11-chemokine panel failed (< −0.02). Region-size stratification (Amendment A1.1) did not "
    "support a simple sub-resolution floor: detection AUROC did not increase with 8-connected "
    "TLS size. In 3,000 synthetic 55 µm spots with known TLS-like purity (A1.2), chemokine "
    "scores were anti-correlated with purity and never reached AUROC ≥ 0.70 versus low-purity "
    "spots, whereas B-cell and structured lymphoid programmes recovered purity (breakdown "
    "≈ 0.20–0.35). Method-class comparators (A1.3)—Leiden-spatial domains and NNLS "
    "deconvolution—did not outperform the best curated signature (Meylan). A leave-one-slide-out "
    "elastic-net on the locked gene union (A1.4) achieved mean AUROC 0.74 with reported "
    "calibration and transferred to PDAC CODA as held out. Spatial TLS calling on Visium is "
    "therefore best framed as composition- and biology-limited, not merely a leaderboard of "
    "gene lists; we release a calibrated caller with fixed operating characteristics."
)

A1_METHODS = (
    "Amendment A1 (OSF DOI 10.17605/OSF.IO/HZ9JM; Zenodo 10.5281/zenodo.21907502) added "
    "four declared extensions without changing Aim 1 thresholds: (i) 8-connected TLS-region "
    "size versus within-slide AUROC against INFL; (ii) synthetic Visium-depth spots mixed from "
    "public lymphoid scRNA (PBMC3k) across a TLS-purity × myeloid grid; (iii) method-class "
    "benchmarks (Leiden on expression–spatial neighbours; NNLS programme deconvolution; "
    "SpaGCN attempted but non-viable on this host); (iv) nested leave-one-slide-out elastic-net "
    "calibration on the union of locked panel genes, with PDAC CODA external evaluation."
)

H2_RES = "Failure is not explained by TLS region size alone"
RES_RES = (
    "If Visium’s 55 µm spots simply could not resolve small TLS, detection should improve "
    "with annotated region size. Defining TLS regions as 8-connected components on the Visium "
    "array (4-connectivity incorrectly atomised diagonally touching spots), we found no "
    "support for the pre-specified resolution-collapse claim: mean AUROC did not rise from "
    "small (n ≤ 4 spots, ~≤200 µm proxy) to large (n ≥ 16, ~≥400 µm) regions, and Spearman "
    "correlations between log10(n_spots) and AUROC were weakly negative and non-significant "
    "for all signatures (Figure A1). Chemokine panels remained near chance across bins. "
    "Signature failure on TLS-versus-INFL is therefore not reducible to a pure sub-resolution "
    "detection floor under this region definition."
)

H2_SYN = "Chemokine panels do not recover known TLS-like composition"
RES_SYN = (
    "To isolate spot composition from tissue morphogenesis, we simulated 3,000 Visium-depth "
    "spots with factorial TLS purity (B+Tfh fraction), B-within-TLS share, and myeloid "
    "contamination (Figure A2). Chemokine 11/12 scores were anti-correlated with true purity "
    "(Pearson ≈ −0.12 / −0.15) and never achieved AUROC ≥ 0.70 against purity = 0.05 spots. "
    "Generic B-cell recovered purity (Pearson ≈ 0.57; AUROC ≥ 0.70 from purity ≈ 0.20); "
    "PDAC maturation and Meylan programmes recovered purity from ≈ 0.35. A panel that fails "
    "as a spatial TLS caller can therefore fail because it does not measure TLS-like "
    "composition at all—providing a mechanistic account of the Aim 1 chemokine failure that "
    "gene-list ranking alone could not."
)

H2_METH = "Unsupervised domains and deconvolution do not rescue detection"
RES_METH = (
    "Broadening beyond gene lists, we scored Leiden domains on expression–spatial neighbour "
    "graphs and NNLS coefficients for B-cell and chemokine programmes against the same "
    "TLS-versus-INFL labels (Figure A3). Mean AUROC ranked Meylan (0.696) above PDAC "
    "maturation (0.677), NNLS-Meylan (0.664), and generic B-cell (0.639); Leiden-spatial "
    "B-cell domain scores (0.564) and NNLS-chemokine (0.550) underperformed the B-cell "
    "control. SpaGCN was installed but not environment-viable (histology mode dtype failure; "
    "spatial-only mode non-completing). Switching method class without switching biology "
    "does not overturn the Aim 1 ranking: actionable gains track lymphoid/B-cell programmes, "
    "not domain detection per se."
)

H2_CALL = "A calibrated gene-set caller outperforms uncalibrated signature means"
RES_CALL = (
    "We trained an elastic-net logistic model on the union of locked panel genes under "
    "leave-one-slide-out validation, reporting calibration curves and a train-only operating "
    "point (Figure A4). Mean LOSLO AUROC was 0.743 (PR-AUC 0.834; Brier 0.228), exceeding "
    "uncalibrated signature means including Meylan. An external PDAC CODA check "
    "(TLS ≥ 50 versus TLS = 0), training on all expert Visium slides, is reported in "
    "Table A1 / results/aim_extension_a1/calibrated_caller/. Overfitting risk at n = 8 "
    "slides remains real; synthetic purity recovery (above) supplies the mechanistic "
    "support for releasing a calibrated instrument rather than gene-list advice alone."
)

DISCUSSION = (
    "What the pre-specified Aim 1 thresholds plus Amendment A1 jointly support is a "
    "measurement claim about spatial TLS calling—not a rhetorical preference among gene lists. "
    "Published TLS signatures do not clear a pre-locked advantage over a compact B-cell "
    "programme for TLS-versus-inflammatory detection, and chemokine panels underperform that "
    "control on expert Visium. That failure is not explained by TLS region size alone, and "
    "synthetic spots show chemokine scores fail to track TLS-like purity whereas B-cell and "
    "structured lymphoid programmes do. Unsupervised domains and simple deconvolution do not "
    "rescue detection when they encode the wrong biology; a calibrated model on the locked "
    "gene union does improve discrimination under leave-one-slide-out and is released with "
    "operating characteristics. Maturity staging remains unresolved (organiser-versus-B-cell "
    "staging Δ does not yet exclude zero at n = 7). Aim 1 thresholds were retained; Amendment "
    "A1 was declared openly rather than folded silently into the parent plan. Missing +0.05 "
    "is not the same statement as losing to B-cell; chemokine failure plus composition "
    "non-recovery is the robust underperformance claim."
)

CAP_A1 = "Figure A1. Per-TLS-region AUROC versus region size (8-connected spot count)."
CAP_A2 = "Figure A2. Signature scores and AUROC versus synthetic TLS purity (n = 3,000 spots)."
CAP_A3 = "Figure A3. Method-class leaderboard (mean AUROC, TLS vs INFL)."
CAP_A4 = "Figure A4. Leave-one-slide-out calibration of the elastic-net TLS caller."


def set_runs(p: Paragraph, text: str, *, bold: bool | None = None, italic: bool | None = None, size_pt: float | None = None):
    if p.runs:
        for r in p.runs:
            r.text = ""
        p.runs[0].text = text
        if bold is not None:
            p.runs[0].bold = bold
        if italic is not None:
            p.runs[0].italic = italic
    else:
        run = p.add_run(text)
        if bold is not None:
            run.bold = bold
        if italic is not None:
            run.italic = italic


def insert_paragraph_before(paragraph: Paragraph, text: str, style: str | None = None) -> Paragraph:
    new_p = paragraph._element.makeelement(qn("w:p"), {})
    paragraph._element.addprevious(new_p)
    new_para = Paragraph(new_p, paragraph._parent)
    if style:
        new_para.style = style
    new_para.add_run(text)
    return new_para


def find_para(doc: Document, pred):
    for i, p in enumerate(doc.paragraphs):
        if pred(p):
            return i, p
    return None, None


def main():
    doc = Document(DOCX)

    # Title / subtitle / framing
    set_runs(doc.paragraphs[0], TITLE, bold=True)
    set_runs(doc.paragraphs[1], SUBTITLE)
    set_runs(doc.paragraphs[2], FRAMING)

    # Abstract
    _, abs_h = find_para(doc, lambda p: p.text.strip() == "Abstract")
    # abstract body is next non-empty after heading
    for i, p in enumerate(doc.paragraphs):
        if p.text.strip() == "Abstract":
            # find next substantial para
            for j in range(i + 1, len(doc.paragraphs)):
                if doc.paragraphs[j].text.strip():
                    set_runs(doc.paragraphs[j], ABSTRACT)
                    break
            break

    # Methods: insert A1 methods after staging methods para (before Results)
    _, results_h = find_para(doc, lambda p: p.style.name.startswith("Heading") and p.text.strip() == "Results")
    if results_h is not None:
        insert_paragraph_before(results_h, A1_METHODS, style="Normal")
        insert_paragraph_before(results_h, "Amendment A1 extensions (declared)", style="Heading 2")

    # Before Discussion: insert A1 results spine (H2 + paras + captions)
    _, disc_h = find_para(doc, lambda p: p.style.name.startswith("Heading") and p.text.strip() == "Discussion")
    if disc_h is not None:
        # insert in reverse order before Discussion
        blocks = [
            ("Heading 2", H2_RES),
            ("Normal", RES_RES),
            ("Normal", CAP_A1),
            ("Heading 2", H2_SYN),
            ("Normal", RES_SYN),
            ("Normal", CAP_A2),
            ("Heading 2", H2_METH),
            ("Normal", RES_METH),
            ("Normal", CAP_A3),
            ("Heading 2", H2_CALL),
            ("Normal", RES_CALL),
            ("Normal", CAP_A4),
        ]
        # insert_paragraph_before adds just before, so reverse to keep order
        for style, text in reversed(blocks):
            np = insert_paragraph_before(disc_h, text, style=style)
            if style == "Normal" and text.startswith("Figure A"):
                for r in np.runs:
                    r.italic = True

    # Discussion rewrite
    for i, p in enumerate(doc.paragraphs):
        if p.text.strip() == "Discussion" and p.style.name.startswith("Heading"):
            for j in range(i + 1, len(doc.paragraphs)):
                if doc.paragraphs[j].text.strip():
                    set_runs(doc.paragraphs[j], DISCUSSION)
                    break
            break

    # Remove misplaced trailing "Results — Amendment A1 extensions" block
    for p in list(doc.paragraphs):
        t = p.text.strip()
        if t.startswith("Results — Amendment A1") or (
            t.startswith("Extension analyses (OSF Amendment A1")
        ):
            set_runs(p, "")

    # Data and code: ensure A1 DOIs present
    for p in doc.paragraphs:
        if "10.5281/zenodo.21906810" in p.text or p.text.startswith("Primary Visium ground truth"):
            text = (
                "Primary Visium ground truth: Zenodo 14620362. Transfer: GSE277116 + CODA; supportive IMC: Zenodo 13764100. "
                "Analysis code and frozen outputs: https://github.com/vsanker21/TLS_BENCH "
                "(tags v1.0.0-benchmark; v1.1.0-amendment-a1). Code DOI: https://doi.org/10.5281/zenodo.21906810. "
                "Amendment A1 plan/outputs: https://doi.org/10.5281/zenodo.21907502. "
                "OSF parent methods lock: https://osf.io/qpkbf (DOI 10.17605/OSF.IO/QPKBF); "
                "Amendment A1 registration: https://osf.io/hz9jm (DOI 10.17605/OSF.IO/HZ9JM). "
                "Key scripts: aim1_revision_suite.py; a1_resolution_limit.py; a1_synthetic_spots.py; "
                "a1_method_benchmark.py; a1_calibrated_caller.py."
            )
            set_runs(p, text)
            break

    doc.save(DOCX)

    # verify outline
    doc2 = Document(DOCX)
    lines = []
    for i, p in enumerate(doc2.paragraphs):
        t = p.text.strip()
        if not t:
            continue
        if p.style.name.startswith("Heading") or i < 5 or t.startswith("What the pre-specified"):
            lines.append(f"{i}\t{p.style.name}\t{t[:220]}")
    OUT_VERIFY.write_text("\n".join(lines), encoding="utf-8")
    print("patched", DOCX)
    print("\n".join(lines[:40]))


if __name__ == "__main__":
    main()
