# TLS-BENCH — OSF Pre-registration Text (draft for upload)

**Title:** TLS-BENCH: No published TLS gene signature clears a pre-specified advantage over a generic B-cell programme for spatial TLS versus inflammatory-aggregate detection, and chemokine-based panels underperform it (with staging as the class to test)  
**Date drafted:** 2026-08-12  
**Project folder (local):** `TLS_BENCH/`  
**Status:** Aim 1 analysis plan locked; Aim 1 primary results already computed locally. Aim 2 confirmatory analyses were also executed locally on 2026-08-12 under this draft — upload promptly as a **methods lock / retrospective registration** and clearly label Aim 2 outputs as plan-dated rather than prospectively blinded.

---

## 1. Study overview

Computational-only study for the Nature Portfolio collection *Tumor Microenvironment Crosstalk and Therapeutic Implications*. We benchmark published TLS transcriptomic signatures against expert Visium spot labels and test whether lymphatic/HEV trafficking and organiser-fibroblast programmes separate mature vs early TLS in immune-excluded tumour margins.

**Primary ground truth:** Zenodo 14620362 (kidney KC1–3; lung LC1–5), column `manual_anno` / `manual_anno_tls`.  
**Transfer / cross-check:** GSE277116 PDAC Visium + CODA TLS masks; Zenodo 13764100 PDAC IMC (TLA vs LN; PNAd/PDPN/CD21/BCL6).

## 2. Aim 1 — Locked analysis plan (measurement benchmark)

### Hypotheses
- **H1:** Candidate TLS signatures discriminate expert `TLS` vs `INFL` better than `generic_bcell` (primary) and `generic_lymphocyte_aggregate` (secondary).  
- **H1-insurance:** Failure of widely used signatures (esp. 12-chemokine) is a co-primary scientific result.

### Methods (locked)
- **Labels:** `TLS` vs `INFL` primary; secondary TLS vs annotated rest (exclude `UNASSIGNED`).  
- **Signatures:** `twelve_chemokine_tls`, `meylan_tls_rcc`, `nine_gene_tls`, `pdac_tls_maturation_core` vs controls in `tls_signature_panel.json`.  
- **Scorers:** `mean_z`, `rank_mean` (no learned gene weights).  
- **Primary endpoint:** slide-level PR-AUC; across slides mean Δ PR-AUC vs `generic_bcell`.  
- **Thresholds:** Δ>+0.05 clear advantage; Δ<−0.02 signature failure; else cautionary.  
- **Spatial integrity:** 4×4 array-grid block mean PR-AUC.  
- **Sensitivity:** exclude KC2/LC4.

### Deliverables
`scripts/aim1_benchmark.py` → `results/aim1/`; plan file `docs/AIM1_ANALYSIS_PLAN.md`.

### Note on timing
Gate 0 and Aim 1 primary tables were generated 2026-08-12 *before* this OSF draft’s Aim 2 confirmatory sections. Register Aim 1 as a **methods lock / analysis archive**; treat formal Aim 2 below as the prospectively protected confirmatory analysis if uploading before Aim 2 execution completes.

## 3. Aim 2 — Confirmatory analysis plan (maturity / margin)

### Hypotheses
- **H2a:** Within-slide, mature TLS (`MTLS`+`GC`) neighbourhoods at the **tumour excluded margin** have higher **organiser-fibroblast** programme scores than early TLS (`ETLS`) neighbourhoods, **after residualizing on generic B-cell**.  
- **H2b:** Trafficking LEC/HEV programme shows a similar mature>early residual enrichment (secondary).  
- **H2c (negative control):** Residual generic lymphocyte-aggregate score does not reproduce the organiser residual effect.

### Definitions
- **Mature:** `manual_anno_tls ∈ {MTLS, GC}`  
- **Early:** `manual_anno_tls = ETLS`  
- **Tumour excluded margin:** spots labeled `TUM` with ≥1 non-`TUM` / non-`UNASSIGNED` neighbor within Chebyshev distance 1 on the Visium array.  
- **Associated margin collar:** margin spots within array radius `R=3` of a mature or early TLS connected component (4-connectivity on array).  
- **Incremental organiser score:** within each slide, OLS residual of `organiser_fibroblast` mean_z on `generic_bcell` mean_z (and separately for trafficking vs B-cell).

### Primary endpoint (Aim 2)
Per slide: difference in mean residual organiser score between mature-associated vs early-associated margin collars.  
Across slides: mean paired difference; Wilcoxon signed-rank (two-sided); report effect size (median paired Δ).  
**Success criterion (confirmatory):** mean paired residual Δ > 0 and Wilcoxon p < 0.05 across slides with both classes (minimum n_slides ≥ 5).

### Sensitivity
- Structure-level (connected-component) means instead of margin-spot means  
- Radius R ∈ {2,3,4}  
- Exclude KC2/LC4  
- Scorer `rank_mean` as secondary

### Explicit non-claims
No wet-lab causality; programmes are **nominated**, not proven necessary/sufficient for TLS maturation.

## 4. Cross-checks (pre-specified, supportive)

### 4a PDAC Visium + CODA (GSE277116)
- Join spot barcodes to CODA `TLS` mask (0–100).  
- TLS+ = TLS ≥ 50; TLS− tumour-adjacent = `pdac` high / TLS = 0 within R=3 of TLS+.  
- Test organiser residual (vs B-cell) TLS+ vs TLS− within sample; meta-summarize across samples.

### 4b PDAC IMC (Zenodo 13764100)
- ROI labels: `Tissue_Structure` TLA vs LN; `Location` Intra/Peri.  
- Protein proxies: organiser/HEV-related = z(PNAd), z(PDPN), z(CD21), z(BCL6), z(CXCR5), z(CCR7); B-cell = z(CD20).  
- Residual protein scores after CD20; compare TLA vs LN and Peri vs Intra TLA.

## 5. Aim 3 (exploratory; single attempt; hard stop)

**Scientific question (class-changing if positive):** Does the Visium-measurable 11-chemokine panel — shown not to separate expert TLS from inflammatory aggregate spatially — still predict bulk survival (TCGA OS) and/or accessible ICI response, including after residualizing on the generic B-cell programme?

**Pre-specified interpretation gates (locked before FOCUS Cox unblinding for decision):**
- **Class-changing:** FOCUS cancer-type–stratified Cox for 11-chemokine **p < 0.01** **and** 11-chemokine residual|B-cell **p < 0.05**.
- **Hard stop:** otherwise submit the spatial benchmark manuscript as it stands (no second exploratory attempt).

**Executed outcome (local 2026-08-12):** inconclusive (FOCUS 11-chemokine p ≈ 0.026; residual|B-cell p ≈ 0.11; GSE91061 trend NS). Decision file: `results/aim3_bulk_consequence/AIM3_CONSEQUENCE_DECISION.md`. Aim 3 does **not** reclassify the paper.

## 6. Exclusion of dual-use / restricted data
DAC-restricted FASTQ not used. Only open Zenodo/GEO/10x CDN deposits.

## 7. Code & data pointers
- Signatures: `data/raw/signatures/tls_signature_panel.json`  
- Aim1: `scripts/aim1_benchmark.py` / `scripts/aim1_revision_suite.py`  
- Aim2 formal: `scripts/aim2_formal_margin.py`  
- Cross-check: `scripts/aim2_imc_pdac_crosscheck.py`  
- Aim3: `scripts/aim3_bulk_consequence.py`  
- Code DOI (after mint): `https://doi.org/10.5281/zenodo.21906810`  
- This OSF project (after deposit): `https://osf.io/PENDING`

## 8. OSF upload checklist
1. Create OSF project “TLS-BENCH” (or run `scripts/deposit_osf_preregistration.py` with `OSF_TOKEN`)  
2. Upload this file + `AIM1_ANALYSIS_PLAN.md` + signature JSON + Aim 3 decision MD  
3. Registration type: **retrospective methods lock** / OSF Preregistration or Open-Ended Registration — state clearly that Aim 1 primary tables were computed the same calendar day as this draft  
4. After freeze, copy registration URL into `scripts/replace_availability_placeholders.py --osf-url ... --apply-docx`
