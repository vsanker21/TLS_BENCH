# TLS-BENCH Aim 1 — Analysis Plan (pre-registration ready)

**Project:** TLS-BENCH  
**Date locked for analysis:** 2026-08-12  
**Ground truth:** Zenodo 14620362 kidney (KC1–3) + lung (LC1–5) Visium; column `manual_anno`  
**Gate 0 branch:** Aim 1 proceeds with signature-failure co-primary for 12-chemokine TLS

## Hypotheses

- **H1 (measurement):** Published TLS gene signatures discriminate expert-annotated TLS spots from inflammatory aggregates (`INFL`) better than negative-control programmes (generic B-cell; generic lymphocyte aggregate).
- **H1-insurance (activated):** If H1 fails for ≥1 widely used signature (esp. 12-chemokine), that failure is a primary scientific result, not a reason to abandon Aim 1.

## Inclusion / exclusion

| Rule | Detail |
|---|---|
| Include | All 8 slides with `manual_anno` containing TLS and INFL |
| Primary labels | `TLS` vs `INFL` |
| Secondary | `TLS` vs all annotated non-TLS (`TUM`/`NOR`/`INFL`/`LN`); exclude `UNASSIGNED` |
| Sensitivity | Repeat primary metrics excluding KC2 and LC4 (prior misalignment flags) |
| Maturity (Aim 2 hook only) | `manual_anno_tls` `TLS` vs `ETLS` — not part of Aim 1 primary |

## Signatures (locked)

**Candidates (`role=candidate_tls`):** `twelve_chemokine_tls`, `meylan_tls_rcc`, `nine_gene_tls`, `pdac_tls_maturation_core`  

**Negative controls:** `generic_bcell` (primary control), `generic_lymphocyte_aggregate` (secondary control)

Gene lists: `data/raw/signatures/tls_signature_panel.json`

## Scorers (locked)

1. **mean_z** — per-gene z-score across spots, then mean over signature genes present  
2. **rank_mean** — per-spot rank of each gene among all genes, mean over signature genes (AUCell-lite / UCell-style)

No learned gene weights in Aim 1 primary analysis.

## Primary endpoint

**Within each slide:** PR-AUC of signature score for TLS vs INFL.  

**Across slides:** mean Δ PR-AUC = mean(PR-AUC_signature − PR-AUC_generic_bcell).  

**Decision thresholds (from Gate 0):**  
- mean Δ > +0.05 → clear signature advantage  
- mean Δ < −0.02 → signature failure  
- otherwise → cautionary / no clear advantage

## Spatial integrity

For each slide, partition spots into a **4×4 grid** on `x_array`/`y_array`. Within each block containing ≥1 TLS and ≥1 INFL, compute PR-AUC; report **mean block PR-AUC** and number of informative blocks. This prevents optimistic pooling of spatially autocorrelated spots into a single AUROC without acknowledging dependence.

## Reporting deliverables

1. Per-slide × signature × scorer metrics (PR-AUC, AUROC, Δ vs B-cell)  
2. Spatial-block mean PR-AUC table  
3. Aggregate mean/median Δ with leave-one-slide jackknife SE  
4. Sensitivity excluding KC2/LC4  
5. Ranked signature leaderboard vs `generic_bcell`

## What is *not* Aim 1

- Survival / TCGA (Aim 3)  
- Mature vs immature programme discovery (Aim 2)  
- Supervised classifiers with free gene selection (exploratory only, post hoc)

## Software

`scripts/aim1_benchmark.py` → `results/aim1/`
