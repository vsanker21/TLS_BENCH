# Aim 3 bulk consequence — single attempt (hard stop)

**Verdict: inconclusive.** Submit the spatial benchmark as it stands. Do not convert the paper into a bulk “TLS scores measure something else” claim on this attempt.

## Pre-specified gates (locked before unblinding FOCUS Cox)

| Gate | Rule | Result |
|------|------|--------|
| Class-changing | FOCUS 11-chemokine strata Cox **p < 0.01** **and** residual\|B-cell **p < 0.05** | **Missed** |
| B-cell-explained secondary | FOCUS 11-chemokine p < 0.01 but residual NS | **Not reached** (chemokine itself missed p < 0.01) |
| Hard stop | Else | **Triggered** |

## What was run

- **Panels:** Visium-measurable 11-chemokine (no CCL3); generic B-cell programme (`MS4A1`, `CD79A/B`, `CD19`, `BANK1`, `CD22`, `PAX5`, `IGKC`, `IGHM`).
- **TCGA:** Toil RSEM gene TPM (UCSC Xena) ∩ Liu et al. OS table; primary tumours; cancer-type strata Cox; FOCUS = SKCM, LUAD, KIRC, BRCA, STAD, HNSC, BLCA, OV (n = 3934; 1349 deaths). Cancer abbreviations remapped from Xena numeric codes via GDC project IDs.
- **ICI:** GSE91061 melanoma anti-PD-1, pre-treatment FPKM; responders (PRCR) vs PD (n = 10 vs 23).

## Key numbers (FOCUS strata Cox, score z-scored)

| Score | HR (95% CI) | p |
|-------|-------------|---|
| 11-chemokine | 0.940 (0.890–0.993) | **0.026** (fails p < 0.01) |
| Generic B-cell | 0.868 (0.817–0.922) | 5.0×10⁻⁶ |
| 11-chemokine residual \| B-cell | 1.044 (0.990–1.102) | 0.11 |

Pancan (n = 9056): 11-chemokine strata Cox **NS** (p = 0.47); B-cell protective (p = 4.9×10⁻⁵). Residual\|B-cell pancan HR > 1 (p = 0.002) is **not** interpreted as class-changing under the FOCUS-gated rule and is directionally opposite to a protective TLS-proxy story.

GSE91061: 11-chemokine higher in responders than PD (Δ = +0.31) but **p = 0.056** (one-sided MWU); residual\|B-cell NS.

Pearson r(11-chemokine, B-cell) in FOCUS ≈ see `tcga_report.json`.

## Interpretation (Hugh-level)

A poor spatial TLS-vs-INFL caller did **not** clear a strict bulk prognostic gate independent of B-cell programmes. The suggestive FOCUS chemokine association (p ≈ 0.026) and ICI trend (p ≈ 0.056) are exactly the kind of near-misses that inflate a second exploratory attempt — hence the hard stop.

B-cell programmes remain the stronger bulk OS associate here, which is **consistent with** (not proof of) the spatial ranking, but does not by itself reclassify what chemokine “TLS” scores measure beyond lymphoid/B-cell-correlated bulk inflammation.

## Artifacts

- `tcga_cox_summary.csv`, `tcga_cox_per_cancer.csv`, `tcga_focus_scores_survival.csv`
- `gse91061_pre_scores_response.csv`, `gse91061_response_association.json`
- `AIM3_CONSEQUENCE_DECISION.json`
- `Fig_aim3_tcga_forest.png` (lab record; not a manuscript claim figure)
