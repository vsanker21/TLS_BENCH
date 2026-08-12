# TLS-BENCH Amendment A1 — Integrated findings

**Parent methods lock:** https://osf.io/qpkbf (DOI 10.17605/OSF.IO/QPKBF)  
**Amendment plan:** `docs/OSF_AMENDMENT_A1.md`  
**Aim 1 thresholds unchanged.**

## Executive diagnosis

The paper’s null is **not** a pure Visium resolution-limit effect. Signature failure on TLS-vs-INFL is better explained by **composition / negative-class overlap**, which synthetic spots isolate: chemokine panels do not track TLS purity, whereas B-cell and structured lymphoid programmes do. Expanding from gene lists to method classes shows unsupervised domains and simple NNLS deconvolution **do not** beat the best curated signature; a compact calibrated elastic-net on the union gene set does (LOSLO AUROC ≈ 0.74).

---

## A1.1 Resolution limit

- Region definition: **8-connected** components on `x_array`/`y_array` (4-connectivity falsely atomised TLS because neighbours often touch only diagonally).
- Pre-specified claim (small AUROC&lt;0.60 for all candidates **and** large AUROC≥0.70 for ≥1): **not supported**.
- Spearman log10(n) vs AUROC: weakly **negative**, NS for all signatures.
- **Interpretation:** Do not claim “TLS &lt;~200 µm are undetectable at 55 µm” from these data. Large annotated TLS are not systematically easier to call than compact ones; redirect to composition and method class (A1.2–A1.4).

Artifacts: `results/aim_extension_a1/resolution_limit/`

## A1.2 Synthetic Visium spots (n=3000)

- Reference: `scanpy.datasets.pbmc3k_processed` (documented limitation: lymphoid composition isolation, not tumour TLS morphogenesis).
- Chemokine 11/12: **anti-correlated** with TLS purity (Pearson ≈ −0.12 / −0.15); never reach AUROC≥0.70 vs purity=0.05.
- `generic_bcell`: Pearson ≈ 0.57; min purity for AUROC≥0.70 vs p=0.05: **0.20**.
- `pdac_tls_maturation_core` / `meylan_tls_rcc`: Pearson ≈ 0.55 / 0.45; breakdown ≈ **0.35**.
- **Interpretation:** A panel that fails spatially can fail because it does not measure TLS-like composition at all (chemokine), not merely because of 55 µm mixing — and the converse holds for B-cell programmes.

Artifacts: `results/aim_extension_a1/synthetic_spots/`

## A1.3 Method-class benchmark

| Method | Mean AUROC | Δ vs B-cell |
|--------|------------|-------------|
| signature:meylan_tls_rcc | 0.696 | +0.057 |
| signature:pdac_tls_maturation_core | 0.677 | +0.038 |
| deconv:nnls_meylan | 0.664 | +0.025 |
| signature:generic_bcell | 0.639 | 0 |
| unsupervised:leiden_spatial_bcell | 0.564 | −0.075 |
| deconv:nnls_chemokine | 0.550 | −0.089 |
| supervised elastic-net on signature scores (LOSLO) | 0.697 | +0.058 |

- SpaGCN / BayesSpace / RCTD not environment-ready; pre-specified substitutes used (Leiden-spatial + NNLS), declared in amendment.
- **Interpretation:** Moving from gene lists to unsupervised domains does **not** rescue TLS-vs-INFL; deconvolution of chemokine programmes remains weak. The actionable gain is not “switch to SpaGCN,” it is **which biology you score** (structured lymphoid / B-cell) plus supervised calibration (A1.4).

Artifacts: `results/aim_extension_a1/method_benchmark/`

## A1.4 Calibrated caller

- Elastic-net on 57 locked-panel genes; leave-one-slide-out.
- Mean AUROC **0.743**; mean PR-AUC **0.834**; mean Brier **0.228**.
- Operating point: median train threshold for precision target 0.70 → realised mean precision ≈ 0.63 / recall ≈ 0.94 (threshold conservative on probability scale; report calibration figure).
- **Interpretation:** A calibrated instrument outperforms uncalibrated signature means under LOSLO, with overfitting risk acknowledged at n=8 slides — synthetic composition results (A1.2) are the mechanistic support.

Artifacts: `results/aim_extension_a1/calibrated_caller/`

## What the paper becomes

Spatial TLS detection on Visium is **composition-limited** more than **size-limited** under expert labels; chemokine “TLS” scores fail composition recovery in simulation; method-class expansion does not overturn curated lymphoid programmes; a calibrated gene-set caller is releasable with stated operating characteristics.


### SpaGCN note
SpaGCN installed; histology mode failed (slice dtype bug on Visium hires). Spatial-only ez_mode hung in TensorFlow on this host. Unsupervised arm therefore reports Leiden-spatial (completed) as the pre-specified substitute; SpaGCN documented as attempted/non-viable here.
