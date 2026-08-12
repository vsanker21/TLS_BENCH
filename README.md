# TLS-BENCH

Spatial **measurement benchmark** of published tertiary lymphoid structure (TLS) transcriptomic signatures against expert Visium spot labels, with pre-locked advantage / failure thresholds versus a compact generic B-cell programme.

**Paper class (locked after Aim 3 hard stop):** benchmark of spatial measurement properties — *not* a claim that chemokine “TLS” scores measure non-TLS biology in bulk. Exploratory TCGA/ICI consequence analysis was attempted once under pre-specified gates and was **inconclusive** (`results/aim3_bulk_consequence/AIM3_CONSEQUENCE_DECISION.md`).

## Cite / resolve

| Resource | Resolver |
|----------|----------|
| Code + frozen analysis outputs (this repo) | `https://doi.org/10.5281/zenodo.21906810` (GitHub tag `v1.0.0-benchmark`) |
| Methods-lock / OSF registration | `https://osf.io/PENDING` |
| Primary Visium + expert labels | [10.5281/zenodo.14620362](https://doi.org/10.5281/zenodo.14620362) |
| PDAC IMC cross-check | [10.5281/zenodo.13764100](https://doi.org/10.5281/zenodo.13764100) |
| PDAC Visium + CODA | GEO [GSE277116](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277116) |

Until Zenodo/OSF resolvers are minted, placeholders remain literal `{{...}}` tokens; run `scripts/replace_availability_placeholders.py` after deposit.

## Pre-locked Aim 1 rules (verbatim spirit)

- Primary task: expert `TLS` vs `INFL`
- Primary control: `generic_bcell`
- Endpoint: mean Δ PR-AUC (signature − B-cell) across slides
- Thresholds: **>+0.05** clear advantage; **<−0.02** signature failure; else cautionary
- Plan: `docs/AIM1_ANALYSIS_PLAN.md` · OSF text: `docs/OSF_PREREGISTRATION_DRAFT.md`

## Reproduce (code release)

```bash
# Signatures and scripts ship in this deposit. Large matrices stay at upstream DOIs/GEO.
python scripts/aim1_revision_suite.py
python scripts/make_aim1_revision_figures.py
```

Primary data are **not** redistributed here (≈100 GB). Acquisition notes: `DATA_INVENTORY.md`.

## Aim 3 hard stop (one attempt)

Question: does the Visium-measurable **11-chemokine** panel (poor spatial TLS-vs-INFL caller) still predict TCGA OS (and accessible ICI response) independent of B-cell programmes?

| Gate | Result |
|------|--------|
| FOCUS strata Cox 11-chemokine p < 0.01 | **Miss** (p ≈ 0.026) |
| Residual \| B-cell p < 0.05 | Not reached / NS |
| Verdict | **inconclusive → submit benchmark as stands** |

## Layout

- `scripts/` — analysis
- `docs/` — analysis plan + OSF registration text
- `data/raw/signatures/` — locked gene panels
- `results/` — Gate 0, Aim 1–3 tables/figures/decisions
