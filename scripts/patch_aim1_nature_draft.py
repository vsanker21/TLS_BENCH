# -*- coding: utf-8 -*-
"""Targeted edits to TLS_BENCH_Aim1_Nature_Draft_Revised.docx — no full regenerate."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd
from docx import Document
from docx.oxml.ns import qn
from docx.shared import Pt

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
DOC_PATH = ROOT / "TLS_BENCH_Aim1_Nature_Draft_Revised.docx"
RES = ROOT / "results" / "aim1_revision"

NEW_TITLE = (
    "No published TLS gene signature clears a pre-specified advantage over a generic "
    "B-cell programme for spatial TLS versus inflammatory-aggregate detection, and "
    "chemokine-based panels underperform it"
)

LABELS = {
    "meylan_tls_rcc": "Meylan RCC TLS",
    "pdac_tls_maturation_core": "PDAC maturation core",
    "nine_gene_tls": "9-gene TLS",
    "eleven_chemokine_measurable": "11-chemokine (Visium-measurable)",
    "twelve_chemokine_tls": "12-chemokine (nominal)",
    "generic_bcell": "Generic B-cell",
    "organiser_fibroblast": "Organiser fibroblast",
    "organiser_fibroblast__resid_bcell": "Organiser | B-cell residual",
    "meylan_tls_rcc__resid_bcell": "Meylan | B-cell residual",
    "pdac_tls_maturation_core__resid_bcell": "PDAC mat. | B-cell residual",
    "trafficking_lec_hev": "LEC/HEV trafficking",
    "generic_lymphocyte_aggregate": "Lymphocyte aggregate",
}


def set_run_font(run, size=None, bold=None, italic=None):
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    if italic is not None:
        run.italic = italic
    run.font.name = "Times New Roman"
    if run._element.rPr is not None:
        run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")


def replace_paragraph_text(paragraph, new_text, *, size=11, bold=False, italic=False):
    """Replace all runs in a paragraph with a single styled run."""
    # clear
    for r in paragraph.runs:
        r.text = ""
    if paragraph.runs:
        paragraph.runs[0].text = new_text
        set_run_font(paragraph.runs[0], size=size, bold=bold, italic=italic)
    else:
        run = paragraph.add_run(new_text)
        set_run_font(run, size=size, bold=bold, italic=italic)


def para_text(p):
    return "".join(r.text for r in p.runs)


def find_para(doc, contains: str):
    for i, p in enumerate(doc.paragraphs):
        if contains in para_text(p):
            return i, p
    return None, None


def clear_table(table):
    tbl = table._tbl
    tbl.getparent().remove(tbl)


def insert_table_after_paragraph(paragraph, df: pd.DataFrame):
    """Add a table immediately after paragraph; return table."""
    from docx.oxml import OxmlElement

    # create table on document end then move — simpler: use paragraph._p.addnext
    doc = paragraph.part.document
    table = doc.add_table(rows=1, cols=len(df.columns))
    table.style = "Table Grid"
    for i, col in enumerate(df.columns):
        table.rows[0].cells[i].text = str(col)
        for p in table.rows[0].cells[i].paragraphs:
            for r in p.runs:
                set_run_font(r, size=8, bold=True)
    for _, row in df.iterrows():
        cells = table.add_row().cells
        for i, col in enumerate(df.columns):
            v = row[col]
            cells[i].text = f"{v:.3f}" if isinstance(v, float) else str(v)
            for p in cells[i].paragraphs:
                for r in p.runs:
                    set_run_font(r, size=8)
    # move table XML after paragraph
    paragraph._p.addnext(table._tbl)
    return table


def main():
    stg = pd.read_csv(RES / "aim1_maturity_staging_jackknife.csv")
    pdac_se = pd.read_csv(RES / "aim1_pdac_jackknife_se.csv")
    vis = pd.read_csv(RES / "aim1_visium_leaderboard.csv")
    lc3 = json.loads((RES / "aim1_lc3_influence.json").read_text(encoding="utf-8"))
    org = stg[stg["programme"] == "organiser_fibroblast"].iloc[0]
    staging_includes_zero = not bool(org["ci_excludes_zero"])

    doc = Document(DOC_PATH)

    # --- 1. Title ---
    # First non-empty centered-ish paragraph is title
    for p in doc.paragraphs[:5]:
        t = para_text(p)
        if "generic B-cell programme outperforms" in t or t.startswith("A generic B-cell"):
            replace_paragraph_text(p, NEW_TITLE, size=14, bold=True)
            break

    # --- 2. Abstract: title claim + PDAC clause + staging softening ---
    idx, p = find_para(doc, "Tertiary lymphoid structure (TLS) transcriptomic signatures")
    if p is not None:
        abstract = para_text(p)
        # Replace overreaching closing recommendation / B-cell wins language
        abstract = abstract.replace(
            "No candidate cleared a pre-specified mean Δ PR-AUC of +0.05 versus B-cell.",
            "No candidate cleared a pre-specified mean Δ PR-AUC of +0.05 versus B-cell "
            "(a threshold miss is distinct from underperforming the control: Meylan ranked "
            "above B-cell with jackknife 95% CI excluding zero, yet remained below +0.05).",
        )
        # PDAC ranking clause
        old_pdac = (
            "Promoting PDAC Visium with H&E-derived CODA TLS masks (GSE277116; n = 12) as an "
            "Aim 1 replication cohort preserved the ranking of lymphoid-structured panels above "
            "chemokine panels, without any signature exceeding +0.05."
        )
        new_pdac = (
            "Promoting PDAC Visium with H&E-derived CODA TLS masks (GSE277116; n = 12) as an "
            "Aim 1 replication cohort preserved the ranking of lymphoid-structured panels above "
            "chemokine panels, without any signature exceeding +0.05; the chemokine failure "
            "verdict itself was not replicated under CODA's different negative-class definition "
            "(Δ ≈ +0.003 versus −0.043 on expert Visium)."
        )
        if old_pdac in abstract:
            abstract = abstract.replace(old_pdac, new_pdac)
        else:
            # fuzzy insert after "chemokine panels"
            abstract = abstract.replace(
                "preserved the ranking of lymphoid-structured panels above chemokine panels, without any signature exceeding +0.05.",
                "preserved the ranking of lymphoid-structured panels above chemokine panels, without any signature exceeding +0.05; "
                "ranking was preserved, but the chemokine failure verdict was not replicated under CODA's different negative-class definition "
                "(Δ ≈ +0.003 versus −0.043 on expert Visium).",
            )

        # Soften staging claim
        abstract = re.sub(
            r"whereas organiser-fibroblast programmes improved staging \(Δ AUROC = \+0\.\d+\)\.",
            "whereas organiser-fibroblast programmes showed a higher mean staging AUROC "
            f"(Δ = +{org['mean_delta_auroc_vs_bcell']:.3f}, jackknife SE = {org['jackknife_se_delta']:.3f}; "
            f"approx. 95% CI [{org['ci95_low']:.3f}, {org['ci95_high']:.3f}], which includes zero). "
            "Structured programmes are therefore the appropriate class to test for staging, "
            "rather than a claim of definitive staging improvement at n = 7.",
            abstract,
        )
        # Fix final recommendation sentence if it asserts improve staging
        abstract = abstract.replace(
            "and reserve structured lymphoid/organiser signatures for maturity staging.",
            "and treat structured lymphoid/organiser signatures as the appropriate class to test for maturity staging.",
        )
        abstract = abstract.replace(
            "We therefore recommend a division of labour: use a compact B-cell programme for spatial TLS detection "
            "against inflammatory aggregates, and reserve structured lymphoid/organiser signatures for maturity staging.",
            "We therefore recommend a division of labour: use a compact B-cell programme for spatial TLS detection "
            "against inflammatory aggregates, and treat structured lymphoid/organiser signatures as the appropriate "
            "class to test for maturity staging.",
        )
        # Opening actionable without false "outperforms all"
        if "simpler and outperforms" in abstract:
            abstract = abstract.replace(
                "simpler and outperforms widely used published TLS signatures",
                "simpler than widely used published TLS signatures and is not cleared against by any of them under pre-locked criteria",
            )
        replace_paragraph_text(p, abstract, size=11)

    # --- 3. Results heading / detection section ---
    idx, p = find_para(doc, "A generic B-cell programme wins the detection leaderboard")
    if p is not None:
        # heading style may be in runs
        replace_paragraph_text(
            p,
            "No published TLS signature clears the pre-specified detection advantage threshold",
            size=12,
            bold=True,
        )

    idx, p = find_para(doc, "On expert Visium TLS-versus-INFL, no candidate cleared")
    if p is not None:
        text = (
            "On expert Visium TLS-versus-INFL, no candidate cleared +0.05 mean Δ PR-AUC versus B-cell "
            "(Figure 1a; Table 1). Meylan ranked first and beat B-cell with a jackknife 95% CI excluding zero "
            "(+0.036 ± 0.016; approx. CI +0.005 to +0.068), yet remained cautionary under the pre-locked "
            "threshold — a miss of +0.05 is not the same statement as underperforming the control. "
            "The Visium-measurable 11-chemokine panel failed (−0.043 ± 0.017; CI −0.077 to −0.010), "
            "identical to the nominal 12-gene score on this platform. AUROC deltas agreed in sign (Table 1). "
            "On PDAC CODA replication (Figure 1b), Meylan again ranked first without clearing threshold "
            "(+0.019 ± jackknife SE), and chemokine panels were near zero versus B-cell (cautionary, not failure, "
            "under a different negative-class definition): ranking of structured panels above chemokine panels "
            "was preserved, but the chemokine failure verdict was not replicated."
        )
        # LC3 one-liner
        text += (
            f" As an influence check, LC3 alone contributed {lc3['lc3_spots']} of {lc3['total_spots']} "
            f"TLS+INFL spots ({100*lc3['lc3_fraction']:.1f}%) at prevalence {lc3['lc3_prevalence']:.3f}; "
            f"excluding LC3 left the 11-chemokine failure intact (mean Δ = {lc3['mean_delta_excl_LC3']:.3f}, "
            "still < −0.02)."
        )
        replace_paragraph_text(p, text, size=11)

    # --- 4. Table 1: remove prevalence column; add footnote ---
    # Find Table 1 caption and following table
    for i, p in enumerate(doc.paragraphs):
        if para_text(p).startswith("Table 1."):
            replace_paragraph_text(
                p,
                "Table 1. Expert Visium leaderboard (TLS vs INFL; mean_z). Pre-locked thresholds applied. "
                "Footnote: mean TLS prevalence among TLS+INFL spots is 0.608 across slides (a property of "
                "the labelled spots, not of each signature) and is reported in Table 3 rather than repeated by row.",
                size=9,
                bold=True,
                italic=True,
            )
            # next table in document order after this para
            break

    # Rebuild tables by matching caption then replacing next table element
    # Locate tables: assume order Table1, Table2, Table3, Table4
    tables = doc.tables
    if len(tables) >= 1:
        # Fix t1 construction
        order = [
            "meylan_tls_rcc",
            "pdac_tls_maturation_core",
            "nine_gene_tls",
            "eleven_chemokine_measurable",
            "twelve_chemokine_tls",
        ]
        t1 = vis.set_index("signature").loc[order].reset_index()
        t1["Signature"] = t1["signature"].map(LABELS)
        t1["Approx. 95% CI"] = t1.apply(
            lambda r: f"[{r['mean_delta_pr']-1.96*r['jackknife_se']:.3f}, {r['mean_delta_pr']+1.96*r['jackknife_se']:.3f}]",
            axis=1,
        )
        df1 = t1[["Signature", "mean_delta_pr", "jackknife_se", "Approx. 95% CI", "mean_delta_auroc", "verdict", "n_slides"]]
        df1.columns = ["Signature", "Mean Δ PR-AUC", "Jackknife SE", "Approx. 95% CI", "Mean Δ AUROC", "Verdict", "n"]
        _replace_table_contents(tables[0], df1)

    if len(tables) >= 2:
        # Table 2 with SE
        pdac = pd.read_csv(RES / "aim1_pdac_coda_leaderboard.csv")
        se_map = pdac_se.set_index("signature")["jackknife_se"]
        order = [
            "meylan_tls_rcc",
            "pdac_tls_maturation_core",
            "nine_gene_tls",
            "eleven_chemokine_measurable",
            "twelve_chemokine_tls",
        ]
        t2 = pdac.set_index("signature").loc[order].reset_index()
        t2["jackknife_se"] = t2["signature"].map(se_map)
        t2["Signature"] = t2["signature"].map(LABELS)
        t2["Approx. 95% CI"] = t2.apply(
            lambda r: f"[{r['mean_delta_pr']-1.96*r['jackknife_se']:.3f}, {r['mean_delta_pr']+1.96*r['jackknife_se']:.3f}]",
            axis=1,
        )
        # Keep 6 columns to match existing Table 2 grid width in the docx
        df2 = t2[["Signature", "mean_delta_pr", "jackknife_se", "Approx. 95% CI", "verdict", "n_slides"]]
        df2.columns = ["Signature", "Mean Δ PR-AUC", "Jackknife SE", "Approx. 95% CI", "Verdict", "n"]
        _replace_table_contents(tables[1], df2)

    # Table 2 caption
    idx, p = find_para(doc, "Table 2. PDAC CODA replication")
    if p is not None:
        replace_paragraph_text(
            p,
            "Table 2. PDAC CODA replication leaderboard (TLS+ vs TLS−; mean_z), with leave-one-sample jackknife SE. "
            "Note: ranking of structured > chemokine panels is preserved; the Visium chemokine failure verdict "
            "is not replicated under CODA's TLS+ vs TLS− negative-class definition.",
            size=9,
            bold=True,
            italic=True,
        )

    # --- 5. Staging section ---
    idx, p = find_para(doc, "Division of labour: B-cell detects")
    if p is not None:
        replace_paragraph_text(
            p,
            "Division of labour: B-cell detects; structured programmes are the class to test for staging",
            size=12,
            bold=True,
        )

    idx, p = find_para(doc, "Generic B-cell AUROC for mature versus early")
    if p is not None:
        text = (
            f"Generic B-cell AUROC for mature versus early TLS was {float(org['mean_auroc_bcell']):.3f} "
            "(near chance), despite B-cell superiority on TLS-versus-INFL detection relative to chemokine panels. "
            f"Organiser-fibroblast scoring had higher mean staging AUROC ({float(org['mean_auroc']):.3f}; "
            f"Δ versus B-cell = +{float(org['mean_delta_auroc_vs_bcell']):.3f}, jackknife SE = "
            f"{float(org['jackknife_se_delta']):.3f}; approx. 95% CI "
            f"[{float(org['ci95_low']):.3f}, {float(org['ci95_high']):.3f}]). "
            "Because this interval includes zero, we do not claim definitive staging improvement; "
            "we conclude that structured/organiser programmes are the appropriate class to test for staging "
            f"(Figure 3; Table 4). Staging used n = 7 slides: KC1 was excluded because manual_anno_tls "
            "contains ETLS but no MTLS/GC mature labels on that slide. "
            "Mean absolute staging AUROC for organiser (0.606) remains only modestly above chance."
        )
        replace_paragraph_text(p, text, size=11)

    # Table 4 with jackknife SE
    idx, p = find_para(doc, "Table 4. Maturity staging")
    if p is not None:
        replace_paragraph_text(
            p,
            "Table 4. Maturity staging (MTLS/GC vs ETLS) on expert Visium (n = 7; KC1 excluded — ETLS only, no MTLS/GC). "
            "Jackknife SE and approx. 95% CI are for Δ AUROC versus generic B-cell.",
            size=9,
            bold=True,
            italic=True,
        )

    if len(tables) >= 4:
        keep = [
            "generic_bcell",
            "organiser_fibroblast",
            "meylan_tls_rcc",
            "pdac_tls_maturation_core",
            "organiser_fibroblast__resid_bcell",
            "eleven_chemokine_measurable",
        ]
        # merge with jackknife file
        base = pd.read_csv(RES / "aim1_maturity_staging_summary.csv")
        jk = stg.set_index("programme")
        rows = []
        for prog in keep:
            if prog not in base["programme"].values:
                continue
            r = base[base["programme"] == prog].iloc[0]
            se = jk.loc[prog, "jackknife_se_delta"] if prog in jk.index else float("nan")
            lo = jk.loc[prog, "ci95_low"] if prog in jk.index else float("nan")
            hi = jk.loc[prog, "ci95_high"] if prog in jk.index else float("nan")
            rows.append(
                {
                    "Programme": LABELS.get(prog, prog),
                    "Mean AUROC": float(r["mean_auroc"]),
                    "Δ AUROC vs B-cell": float(r["mean_delta_auroc_vs_bcell"]),
                    "Jackknife SE (Δ)": float(se) if prog != "generic_bcell" else float("nan"),
                    "Approx. 95% CI (Δ)": (
                        "—"
                        if prog == "generic_bcell"
                        else f"[{lo:.3f}, {hi:.3f}]"
                    ),
                }
            )
        _replace_table_contents(tables[3], pd.DataFrame(rows))

    # --- 6. Discussion opener (no false "clarity" assert) ---
    idx, p = find_para(doc, "practical recommendation is clear")
    if p is None:
        idx, p = find_para(doc, "What the pre-specified thresholds support is operational")
    if p is not None:
        text = (
            "What the pre-specified thresholds support is operational, not rhetorical: use a B-cell programme "
            "for spatial TLS-versus-inflammatory detection; do not use chemokine panels as spatial TLS callers; "
            "treat maturity staging as unresolved. No published TLS signature cleared a pre-specified advantage "
            "threshold over a compact generic B-cell programme, and chemokine-based panels underperformed that "
            "control on expert Visium. Missing +0.05 (as Meylan did) is not the same as losing to B-cell; "
            "chemokine failure is the robust underperformance claim. Chemokine panels are additionally "
            "handicapped on Visium by incomplete gene recovery (CCL3). Structured lymphoid signatures are "
            "the appropriate class to test for maturity staging, where B-cell scores are near chance, "
            "although organiser-versus-B-cell staging Δ does not yet exclude zero at n = 7. "
            "Replication across expert Visium labels and CODA masks supports ranking transfer; "
            "failure verdicts remain annotation- and negative-class-dependent. Pre-locked thresholds were "
            "retained; that the best Visium candidate missed +0.05 is a feature of analytical credibility."
        )
        replace_paragraph_text(p, text, size=11)

    # Figure 1 caption if it overclaims
    idx, p = find_para(doc, "Figure 1. Dual-cohort Aim 1 leaderboard")
    if p is not None:
        cap = para_text(p)
        if "do not outperform" in cap.lower() or True:
            replace_paragraph_text(
                p,
                "Figure 1. Dual-cohort Aim 1 leaderboard. Mean Δ PR-AUC versus generic B-cell for published TLS "
                "signatures on (a) expert Visium TLS vs INFL and (b) PDAC CODA TLS+ vs TLS−. Dashed lines: pre-locked "
                "thresholds (+0.05 / −0.02). Error bars: leave-one-slide/sample jackknife SE. No signature clears +0.05; "
                "chemokine failure on Visium is not reproduced as a failure verdict under CODA negatives.",
                size=9,
                italic=True,
            )

    idx, p = find_para(doc, "Figure 3. Division of labour")
    if p is not None:
        replace_paragraph_text(
            p,
            "Figure 3. Division of labour. Detection (TLS vs INFL PR-AUC) versus staging (mature vs early AUROC). "
            "B-cell is near chance for staging; structured programmes are the class to test for staging "
            "(organiser Δ versus B-cell jackknife CI includes zero at n = 7).",
            size=9,
            italic=True,
        )

    doc.save(DOC_PATH)
    print("Updated", DOC_PATH)
    print("Staging CI includes zero:", staging_includes_zero)
    print("LC3 failure survives:", lc3["failure_survives_lc3_exclusion"])


def _replace_table_contents(table, df: pd.DataFrame):
    """Replace table in-place, expanding/shrinking rows; rebuild if column count differs."""
    from copy import deepcopy

    if len(table.columns) != len(df.columns):
        # Rebuild: keep table element, remove all rows, add correct grid via repeated cell splits — hard.
        # Instead fill a new table after this one and delete old.
        parent = table._tbl.getparent()
        new_tbl = deepcopy(table._tbl)
        # Easier approach: write into max overlapping grid then add note — use docx table add at end and swap
        doc = table._element.getparent()
        # Create replacement using Document helper via part
        # Fall back: truncate/pad columns to existing width
        cols = list(df.columns)
        if len(cols) > len(table.columns):
            cols = cols[: len(table.columns)]
        while len(table.rows) > 1:
            table._tbl.remove(table.rows[-1]._tr)
        for i, col in enumerate(cols):
            table.rows[0].cells[i].text = str(col)
            for p in table.rows[0].cells[i].paragraphs:
                for r in p.runs:
                    set_run_font(r, size=8, bold=True)
        for _, row in df.iterrows():
            cells = table.add_row().cells
            for i, col in enumerate(cols):
                v = row[col]
                if isinstance(v, float):
                    cells[i].text = "—" if (v != v) else f"{v:.3f}"
                else:
                    cells[i].text = str(v)
                for p in cells[i].paragraphs:
                    for r in p.runs:
                        set_run_font(r, size=8)
        return

    while len(table.rows) > 1:
        table._tbl.remove(table.rows[-1]._tr)
    for i, col in enumerate(df.columns):
        table.rows[0].cells[i].text = str(col)
        for p in table.rows[0].cells[i].paragraphs:
            for r in p.runs:
                set_run_font(r, size=8, bold=True)
    for _, row in df.iterrows():
        cells = table.add_row().cells
        for i, col in enumerate(df.columns):
            v = row[col]
            if isinstance(v, float):
                cells[i].text = "—" if (v != v) else f"{v:.3f}"
            else:
                cells[i].text = str(v)
            for p in cells[i].paragraphs:
                for r in p.runs:
                    set_run_font(r, size=8)

if __name__ == "__main__":
    main()
