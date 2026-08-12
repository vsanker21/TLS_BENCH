# TLS-BENCH Aim 1 scientific revision — response to five issues

**Date:** 2026-08-12  
**Outputs:** `results/aim1_revision/` · `TLS_BENCH_Aim1_Nature_Draft_Revised.docx`

## Title reframing (actionable, accurate)

**Recommended:** *No published TLS gene signature clears a pre-specified advantage over a generic B-cell programme for spatial TLS versus inflammatory-aggregate detection, and chemokine-based panels underperform it*

Do **not** claim blanket B-cell outperformance: Meylan beats B-cell with jackknife CI excluding zero (+0.036; CI ~+0.005 to +0.068) but still misses the pre-locked +0.05 threshold.

Pre-locked thresholds and jackknife SEs retained exactly.

### Targeted manuscript corrections (2026-08-12)
- Staging organiser Δ AUROC +0.090, jackknife SE 0.051, CI [−0.011, +0.191] **includes zero** → wording = “class to test,” not “improves staging.”
- KC1 excluded from staging: ETLS only (no MTLS/GC).
- LC3 influence: 386/1443 spots (26.7%); chemokine failure survives exclusion (Δ −0.048).
- PDAC: ranking preserved; failure verdict not replicated.
- Table 1: prevalence moved to footnote; Table 2: jackknife SEs added.

---

## Issue 1 — CCL3 / 11-of-12 panel

| Fact | Detail |
|---|---|
| CCL3 on Zenodo USZ Visium | **Absent** |
| CCL3 on GSE277116 Visium | **Absent** |
| Operational panel | `eleven_chemokine_measurable` |
| Bulk TCGA 11 vs 12 | Pearson **r = 0.996**; Spearman **ρ = 0.996** (n = 2500) |

**Framing adopted (immune to the objection):** The 12-chemokine panel cannot be completely measured on the Visium feature tables used here; its measurable 11-gene subset underperforms a B-cell control. Bulk concordance shows this is not an artefact of dropping CCL3 alone.

---

## Issue 2 — B-cell tautology → division of labour

| Task | Generic B-cell | Best structured |
|---|---:|---:|
| Detection TLS vs INFL | Wins vs published TLS signatures | Meylan cautionary only |
| Staging MTLS/GC vs ETLS | Mean AUROC **0.516** (chance) | Organiser AUROC **0.606** (Δ **+0.090**) |

**Division of labour: supported.** Detection ≠ staging.

---

## Issue 3 — Prevalence / PR-AUC

Per-slide TLS prevalence among TLS+INFL: 0.36–0.89 (majority on 6/8 slides).  
Co-reported: prevalence table, Δ AUROC, AP−prevalence. Decision metric remains Δ PR-AUC vs B-cell.

---

## Issue 4 — Meylan home-tissue

| Organ | Meylan mean Δ PR-AUC |
|---|---:|
| Kidney (n=3) | **+0.014** |
| Lung (n=5) | **+0.049** |

Advantage is **not** kidney-driven; lung is stronger. Still below +0.05.

---

## Issue 5 — Aim 2 p = 1.0

At n=6, Wilcoxon floor p = 0.031. Observed **p = 1.0** = exactly balanced signed ranks = **zero directional signal**, not a near-miss.

---

## Highest-value addition: PDAC CODA as Aim 1 replication

| Signature | Visium Δ PR | PDAC CODA Δ PR |
|---|---:|---:|
| Meylan | +0.036 (cautionary) | +0.019 (cautionary) |
| PDAC maturation | +0.028 | +0.012 |
| 11-chemokine | **−0.043 (failure)** | +0.003 (cautionary) |

Ranking of structured > chemokine largely transfers across annotation modalities (expert spots vs CODA masks). No signature clears +0.05 in either cohort.

---

## Figures (600 dpi PDF/PNG)

`results/aim1_revision/figures/Fig1`–`Fig6`
