# TLS-BENCH Aim 1 Findings

**Run date:** 2026-08-12  
**Plan:** `docs/AIM1_ANALYSIS_PLAN.md`  
**Artifacts:** `results/aim1/`

## Headline

No candidate TLS signature clears the pre-locked **+0.05 mean Δ PR-AUC** threshold versus generic B-cell on the hard **TLS vs INFL** task. The widely used **12-chemokine** panel remains a clear **signature-failure** contrast under both scorers.

## Leaderboard (TLS vs INFL; Δ PR-AUC vs `generic_bcell`)

### mean_z (primary scorer)

| Signature | Mean Δ | Jackknife SE | Verdict |
|---|---:|---:|---|
| Meylan RCC TLS | +0.036 | 0.016 | cautionary |
| PDAC maturation core | +0.028 | 0.020 | cautionary |
| 9-gene TLS | −0.021 | 0.020 | signature_failure |
| 12-chemokine TLS | −0.043 | 0.017 | signature_failure |

### rank_mean (AUCell-lite)

| Signature | Mean Δ | Verdict |
|---|---:|---|
| PDAC maturation core | +0.015 | cautionary |
| Meylan RCC TLS | +0.013 | cautionary |
| 9-gene TLS | −0.052 | signature_failure |
| 12-chemokine TLS | −0.089 | signature_failure |

Spatial-block mean Δ (4×4 grid) agrees in sign with slide-level Δ for failures and top candidates.

## Sensitivity excluding KC2/LC4

Excluding flagged slides **worsens** 12-chemokine (mean Δ −0.049 → −0.049 already; rank_mean −0.114) and does **not** elevate Meylan/PDAC above +0.05 (best: Meylan mean_z +0.044). Misalignment flags do not rescue chemokine panels.

## Interpretation (paper-ready)

1. **TLS signatures are not interchangeable** with expert spatial TLS when the negative class is inflammatory aggregate.  
2. **Chemokine-only panels underperform** generic B-cell scores on this discrimination — a measurement standard finding suitable for Nat Commun Analysis.  
3. Lymphoid-structured panels (Meylan / PDAC maturation) are directionally better but **unstable and below clear-advantage threshold** — they motivate Aim 2 maturity programmes rather than claiming a finished TLS caller.

## Next

- Aim 2 exploratory maturity contrast (`ETLS` vs `MTLS`/`GC`) using LEC/HEV + organiser CAF scores  
- Formal excluded-margin paired contrasts + IMC cross-check (Zenodo 13764100 / GSE277116)  
- OSF upload of this analysis plan for timestamped pre-registration
