# TLS-BENCH — OSF Amendment A1 (Analysis Extension)

**Amendment ID:** A1  
**Date drafted / deposited:** 2026-08-12  
**Parent registration:** https://osf.io/qpkbf (DOI [10.17605/OSF.IO/QPKBF](https://doi.org/10.17605/OSF.IO/QPKBF))  
**Timestamped amendment record (Zenodo):** [10.5281/zenodo.21907502](https://doi.org/10.5281/zenodo.21907502)  
**OSF project file deposit:** https://osf.io/gmqut/ (Amendment A1 markdown + findings uploaded; Open-Ended registration initiated at https://osf.io/hz9jm/ approved and public; DOI 10.17605/OSF.IO/HZ9JM)  
**Status:** Open amendment to the frozen methods lock. Aim 1 primary thresholds (**Δ PR-AUC vs `generic_bcell` > +0.05 advantage; < −0.02 failure**) remain **unchanged**. This document adds prospectively declared extension analyses motivated by the measurement-vs-method gap identified after Aim 1–3.

## Why amend (not silently extend)

The parent registration locked signature-level benchmarking. Reviewer-facing credibility of “pre-locked” language requires that any class of analysis added after seeing Aim 1 results be **timestamped as an amendment**, not folded into the original plan. Analyses below were specified before their primary figures were generated in this amendment cycle.

## Scientific motivation

Aim 1 answered which **gene lists** discriminate expert TLS vs INFL under a shared scorer. The field’s question is how TLS should be **called from spatial data**. Failures may reflect (i) Visium resolution limits, (ii) spot composition, and/or (iii) method class (signature vs unsupervised domain vs deconvolution vs supervised). Extensions A1.1–A1.4 address those.

---

## A1.1 Resolution-limit analysis (priority 1)

**Hypothesis:** Per-TLS-region detection performance increases with annotated region size (spot count as diameter proxy); below a resolvable size, all signatures collapse toward chance.

**Methods (locked):**
- Define TLS regions as 4-connected components on Visium `x_array`/`y_array` among spots with `manual_anno == TLS` (maturity labels collapsed to TLS for detection).
- Size proxy: `n_spots` per component; approximate diameter ≈ `sqrt(n_spots) × 100 µm` (centre-to-centre pitch) for reporting only.
- For each slide and each locked signature (`mean_z` primary scorer): treat component spots as positives vs slide `INFL` negatives (same hard task as Aim 1). If a component has <3 spots, still score but flag as sub-resolution.
- Primary endpoint: LOESS / logistic relationship of component-level AUROC (or PR-AUC when n_pos≥5 and n_neg≥10) vs `log10(n_spots)`.
- Pre-specified claim threshold: if mean AUROC for components with estimated diameter < 200 µm (≈ n_spots ≤ 4 under 100 µm pitch) is < 0.60 for **all** candidate signatures while mean AUROC for components with n_spots ≥ 16 (≥ ~400 µm) is ≥ 0.70 for ≥1 signature, report a **platform resolution limit** statement.
- Secondary: same curves for `generic_bcell` (control).

**Outputs:** `results/aim_extension_a1/resolution_limit/`

---

## A1.2 Synthetic Visium-spot simulation (priority 2)

**Hypothesis:** Signature recovery of known TLS-like composition fails below a purity threshold independent of tissue biology.

**Methods (locked):**
- Reference: public annotated scRNA-seq with B-lineage, T/Tfh-like, myeloid, and malignant/epithelial compartments (lung and/or kidney cancer atlas; accession recorded at run time).
- Simulate spots as multinomial mixtures of reference cells approximating 55 µm Visium UMI depth (calibrated to empirical Visium total counts).
- Factors (factorial / grid): TLS purity (B+Tfh fraction), B-cell fraction, Tfh fraction, myeloid contaminant fraction; n ≥ 2000 synthetic spots.
- Score locked signatures with `mean_z`; primary metric: AUROC / correlation vs true TLS-purity; report purity at which AUROC falls below 0.70 for each signature.
- Explicit non-claim: simulation isolates composition, not histology morphogenesis.

**Outputs:** `results/aim_extension_a1/synthetic_spots/`

---

## A1.3 Method-class benchmark (priority 3)

**Hypothesis:** At least one non-signature method class (unsupervised spatial domains or deconvolution-based scores) improves TLS-vs-INFL discrimination relative to the best locked signature under the same Aim 1 metrics and thresholds.

**Methods (locked):**
- **Unsupervised:** BayesSpace and/or SpaGCN (or a documented Python substitute if BayesSpace install fails) → domain labels; score = posterior/membership for TLS-enriched domain(s) chosen without using test labels where possible; primary reporting uses held-out slide association.
- **Deconvolution:** RCTD or NNLS / cell2location-style proportions for B-cell ± Tfh programmes as the continuous score.
- **Supervised (optional if time):** spatially blocked nested CV logistic / elastic-net on expert labels; external validation on PDAC CODA TLS≥50 vs TLS=0.
- Metrics: same as Aim 1 (slide-level PR-AUC / AUROC; Δ vs `generic_bcell`; thresholds unchanged).
- Minimum viable delivery: SpaGCN **or** Leiden-spatial domains + NNLS deconvolution if BayesSpace/RCTD blocked by environment.

**Outputs:** `results/aim_extension_a1/method_benchmark/`

---

## A1.4 Calibrated caller (priority 4; only if time after A1.1–A1.3)

**Hypothesis:** A compact regularised model with a fixed operating point and reported calibration transfers to PDAC CODA better than uncalibrated signature scores.

**Methods (locked):**
- Train under nested leave-one-slide-out / spatially blocked CV on Zenodo expert labels.
- Report reliability curves, Brier score, and one pre-chosen operating point (e.g. Youden or precision target 0.7 on training folds only).
- Validate on PDAC CODA as held out.
- Overfit control: optional training on synthetic spots (A1.2) with expert slides as test.

**Outputs:** `results/aim_extension_a1/calibrated_caller/`

---

## Hard stop

If only A1.1 and A1.2 are complete by the internal week-six checkpoint, submit with those two extensions. Do not delay submission for A1.4.

## Relationship to Aim 3

Aim 3 bulk-consequence hard-stop (**inconclusive**) stands. No bulk re-analysis is part of this amendment.
