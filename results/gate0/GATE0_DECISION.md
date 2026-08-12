# TLS-BENCH Gate 0 Decision

**Date:** 2026-08-12  
**Primary resource:** Zenodo 14620362 (`TLS_VISIUM_USZ.zip`, 2,086,265,101 bytes, verified)  
**Label schema (authoritative):** `manual_anno` / `ground_truth` with `TLS`, `INFL`, `TUM`, `NOR`, `UNASSIGNED` (+ `LN` on LC3; `ETLS` in tls-suffixed columns)

## Scientific setup (correct for this deposit)

| Canonical class | Source labels | Role in Gate 0 |
|---|---|---|
| TLS | `TLS` (Gate0); `ETLS` = early TLS in `*_tls` columns | Positive class |
| INFL | `INFL` | Hard negative (inflammatory / immune aggregate) |
| TUM / NOR | `TUM`, `NOR` | Context; excluded from primary TLS-vs-INFL |
| UNASSIGNED | `UNASSIGNED` | Excluded from TLS-vs-rest prevalence |

Primary metric: **Δ PR-AUC = PR-AUC(TLS signature) − PR-AUC(generic B-cell)** on **TLS vs INFL**.

## Results (n = 8 slides: KC1–3, LC1–5)

### Pre-registered smoke signature: 12-chemokine TLS

| Statistic | Value |
|---|---|
| Mean Δ PR-AUC | **−0.043** |
| Median Δ PR-AUC | **−0.044** |
| Excluding flagged KC2/LC4 | **−0.049** |
| Slides where B-cell wins | **7 / 8** |
| Genes recovered | 11/12 (`CCL3` absent from this Visium feature table) |

Per-slide Δ (12-chemokine − B-cell):  
KC1 −0.086, KC2 −0.093, KC3 −0.100, LC1 −0.041, LC2 −0.011, LC3 −0.009, LC4 +0.039, LC5 −0.046

### Sensitivity across candidate TLS signatures (same task)

| Signature | Mean Δ vs B-cell | Verdict vs Gate0 thresholds |
|---|---|---|
| `twelve_chemokine_tls` | −0.043 | **Signature failure** (< −0.02) |
| `nine_gene_tls` | −0.021 | Borderline failure |
| `pdac_tls_maturation_core` | +0.028 | Cautionary (not > +0.05) |
| `meylan_tls_rcc` | +0.036 | Cautionary (not > +0.05) |

## Gate 0 branch (project-level)

**Branch: Aim 1 proceeds with an activated H1-insurance / signature-failure co-primary finding.**

Rationale (highest accuracy):

1. The **most widely cited bulk TLS panel (12-chemokine) fails the hard task** of separating expert TLS from inflammatory aggregates relative to a generic B-cell control. That alone is a Collection-relevant measurement claim.
2. More lymphoid-structured panels (Meylan / PDAC maturation core) show **small, unstable gains** that do **not** clear a strong-proceed threshold (+0.05). They do **not** reverse the need for a formal multi-signature benchmark.
3. Absolute PR-AUC values are often high because of class imbalance (TLS ≫ INFL on several slides); **ranking / Δ vs B-cell** is the decision-relevant quantity.
4. KC2/LC4 were previously flagged for possible misalignment; excluding them **strengthens** the 12-chemokine failure (mean Δ −0.049). Do not drop them from Aim 1 reporting — report sensitivity with/without.

**Not chosen:** Perspective-only exit. Labels join expression cleanly on all 8 h5ads; the experiment is runnable.

**Journal framing:** Nat Commun Analysis / methods-critical spatial immuno-oncology paper: “published TLS signatures are not interchangeable with expert spatial TLS, and chemokine panels can underperform generic B-cell scores on TLS-vs-aggregate discrimination.”

## Immediate next steps

1. OSF pre-register Aim 1 analysis plan (signatures, scorers, spatially blocked CV, primary = TLS-vs-INFL PR-AUC).
2. Full Aim 1 panel (all signatures + dual scorers + spatial blocks); keep 12-chemokine failure as planned contrast.
3. Aim 2 uses `manual_anno_tls` (`TLS` vs `ETLS`) + LEC/HEV/CAF programmes on excluded-margin contrasts.
4. Finish remaining open downloads (GSE226997 CRC Visium ~41 GB). Treat GSE280318 (~56 GB) as optional — largely redundant with completed 10x CDN Visium HD CRC.

## Artifacts

- `results/gate0/gate0_report.json`
- `results/gate0/gate0_signature_sensitivity.json`
- `scripts/gate0_smoke_test.py`
- `scripts/gate0_sensitivity.py`
