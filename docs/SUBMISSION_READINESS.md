# TLS-BENCH — submission readiness (post Aim 3 hard stop)

**Date:** 2026-08-12  
**Paper class:** spatial measurement benchmark (Nature Communications–style Analysis).  
**Aim 3 verdict:** inconclusive — **do not** reframe as “TLS scores work through non-TLS biology.”

## Why Aim 3 was the only class-changing attempt

A result that would have changed the paper: the Visium-measurable 11-chemokine panel fails spatial TLS-vs-INFL detection, yet still predicts bulk survival **independent of B-cell programmes**. That would have been a claim about what the field’s TLS biomarker class measures.

Pre-specified FOCUS gate (strata Cox, p < 0.01 for 11-chemokine **and** residual|B-cell p < 0.05) was **not** met (chemokine p ≈ 0.026; residual p ≈ 0.11). Near-misses were not re-tested. Hard stop applied.

Artifacts: `results/aim3_bulk_consequence/`.

## Three submission blockers (no new science)

| # | Task | Status | Resolver |
|---|------|--------|----------|
| 1 | Tag release `v1.0.0-benchmark` → mint Zenodo DOI | in progress via GitHub+Zenodo | `https://doi.org/10.5281/zenodo.21906810` |
| 2 | Replace manuscript/repo placeholders with DOI + OSF URL | script ready | `scripts/replace_availability_placeholders.py` |
| 3 | Deposit OSF methods-lock so “pre-locked” is verifiable | package ready; needs `OSF_TOKEN` or UI | `https://osf.io/PENDING` |

## After DOIs exist

```bash
python scripts/replace_availability_placeholders.py \
  --zenodo-doi 10.5281/zenodo.######## \
  --osf-url https://osf.io/xxxxx \
  --apply-docx
```

## Zenodo from GitHub release (preferred)

1. Connect GitHub at https://zenodo.org/account/settings/github/ (enable **TLS_BENCH**).
2. Ensure release tag `v1.0.0-benchmark` exists (this deposit).
3. If the repo was enabled *after* the release, create a trivial follow-up tag `v1.0.0-benchmark.1` or use Zenodo “resync”.
4. Copy concept/version DOI into the replace script.

## OSF

Upload set (also scripted in `scripts/deposit_osf_preregistration.py`):

- `docs/OSF_PREREGISTRATION_DRAFT.md`
- `docs/AIM1_ANALYSIS_PLAN.md`
- `data/raw/signatures/tls_signature_panel.json`
- `results/aim3_bulk_consequence/AIM3_CONSEQUENCE_DECISION.md`

Label registration honestly as **retrospective methods lock / analysis archive** for Aim 1 timing; Aim 2 plan text is included; Aim 3 is exploratory with hard-stop decision deposited.
