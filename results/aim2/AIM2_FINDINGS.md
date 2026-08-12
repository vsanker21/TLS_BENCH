# TLS-BENCH Aim 2 Formal Findings

**Date:** 2026-08-12  
**OSF draft:** `docs/OSF_PREREGISTRATION_DRAFT.md`  
**Scripts:** `aim2_formal_margin.py`, `aim2_imc_pdac_crosscheck.py`

## Confirmatory primary (Zenodo USZ Visium)

**Test:** mature (`MTLS`+`GC`) vs early (`ETLS`) **excluded-margin collars** (R=3); incremental = within-slide OLS residual of organiser mean_z on generic B-cell.

| Endpoint | n slides | Mean Δ | Wilcoxon p | Pre-spec success |
|---|---:|---:|---:|---|
| Organiser residual (primary) | 6 | +0.014 | 1.00 | **No** |
| Trafficking residual | 6 | +0.009 | 0.56 | No |
| Lymph-aggregate residual (neg ctrl) | 6 | +0.058 | 0.56 | — |
| Structure-level organiser residual | 6 | +0.126 | 0.22 | No (sensitivity) |

Radius sensitivity (mean organiser residual): R2 +0.021, R3 +0.014, R4 +0.007.  
Excluding KC2/LC4: mean +0.052, p=0.81 — still not confirmatory.

**Interpretation:** After controlling for B-cell, organiser enrichment at mature vs early **tumour-margin collars is not significant**. Aim 2 should be framed as **hypothesis-generating / null-leaning confirmatory**, not as a positive maturity-programme claim. This pairs cleanly with Aim 1’s signature-failure measurement story.

## PDAC Visium + CODA cross-check (GSE277116)

TLS+ (CODA TLS≥50) vs TLS− (TLS=0), organiser residual vs B-cell:

| Metric | Value |
|---|---|
| Samples | 12/12 joined |
| Mean Δ organiser residual | **+0.085** |
| Samples with Δ>0 | 9/12 |
| Samples p&lt;0.05 (one-sided) | 6/12 |

**Supportive:** organiser programme remains elevated in CODA-defined TLS after B-cell residualization in PDAC — useful external nomination, **not** mature-vs-early proof (CODA lacks ETLS/MTLS).

## IMC cross-check (Zenodo 13764100)

ROI-level asinh means; organiser proxy = mean(PNAd, PDPN, CD21, BCL6, CXCR5, CCR7); residualized on CD20 across ROIs.

| Contrast | Δ | p |
|---|---:|---:|
| TLA vs LN (organiser residual) | −0.014 | 0.62 |
| Peri vs Intra TLA | −0.062 | 0.062 |

**Null for TLA>LN organiser residual.** Protein panel supports feasibility of HEV/FDC proxies (PNAd/CD21 present) but does not validate mature-margin transcriptomic claims.

## Manuscript implication

1. **Aim 1 carries the paper** (TLS signature ≠ expert TLS; 12-chemokine fails vs B-cell).  
2. **Aim 2 confirmatory margin residual does not succeed** — report honestly; keep as cautionary / exploratory with PDAC TLS-vs-nonTLS residual as supportive transfer.  
3. Upload `docs/OSF_PREREGISTRATION_DRAFT.md` now as a **methods lock**; tag Aim 2 results as computed under this plan (date-stamp locally 2026-08-12).

## Artifacts
- `results/aim2/aim2_formal_report.json`
- `results/aim2/aim2_formal_per_slide.csv`
- `results/aim2/aim2_crosscheck_report.json`
- `results/aim2/aim2_pdac_coda_crosscheck.csv`
- `results/aim2/aim2_imc_roi_scores.csv`
