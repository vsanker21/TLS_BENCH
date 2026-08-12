# A1.1 Resolution-limit findings (honest diagnosis)

## Pre-specified claim
Claim (locked in OSF Amendment A1): mean AUROC for components with n≤4 (~≤200 µm) < 0.60 for **all** candidates **and** mean AUROC for n≥16 (~≥400 µm) ≥ 0.70 for ≥1 candidate.
**Supported: False**

## What the data show instead
With 8-connected TLS regions (Visium TLS spots frequently touch only diagonally; 4-connectivity incorrectly atomised every spot), AUROC **does not increase with region size**. Spearman correlations of log10(n_spots) vs AUROC are weakly **negative** and non-significant for all signatures (see spearman table). Chemokine panels remain near chance across bins; structured programmes (Meylan, nine-gene, PDAC core) and B-cell show modest AUROC that is **highest in the small-bin**, consistent with single-spot / compact annotations being transcriptomically purer than large heterogeneous aggregates — not with a classical sub-resolution detection floor.

## Interpretation for the paper
Signature failure on the hard TLS-vs-INFL task is **not explained** by a simple “TLS below ~200 µm are invisible at 55 µm” mechanism under this region definition. That null is scientifically useful: it redirects explanation toward **composition / negative-class overlap** (inflammatory aggregates) and **method class**, which is why Amendment items A1.2–A1.3 are required — not optional.

## Size-bin means
```
                  signature      size_bin  n_components  mean_auroc  median_auroc  mean_n_spots
eleven_chemokine_measurable large_ge400um            17    0.544004      0.528802     27.235294
eleven_chemokine_measurable           mid            39    0.528676      0.512054      8.076923
eleven_chemokine_measurable small_le200um            87    0.592182      0.559524      1.689655
              generic_bcell large_ge400um            17    0.564879      0.573376     27.235294
              generic_bcell           mid            39    0.585508      0.548544      8.076923
              generic_bcell small_le200um            87    0.631673      0.660194      1.689655
             meylan_tls_rcc large_ge400um            17    0.600368      0.571705     27.235294
             meylan_tls_rcc           mid            39    0.633842      0.705426      8.076923
             meylan_tls_rcc small_le200um            87    0.668841      0.782946      1.689655
              nine_gene_tls large_ge400um            17    0.639964      0.604637     27.235294
              nine_gene_tls           mid            39    0.629156      0.632937      8.076923
              nine_gene_tls small_le200um            87    0.656839      0.683036      1.689655
   pdac_tls_maturation_core large_ge400um            17    0.615424      0.593577     27.235294
   pdac_tls_maturation_core           mid            39    0.605315      0.569264      8.076923
   pdac_tls_maturation_core small_le200um            87    0.666223      0.770833      1.689655
       twelve_chemokine_tls large_ge400um            17    0.544004      0.528802     27.235294
       twelve_chemokine_tls           mid            39    0.528676      0.512054      8.076923
       twelve_chemokine_tls small_le200um            87    0.592182      0.559524      1.689655
```

## Spearman
```
                  signature  spearman_log10n_vs_auroc        p   n
              nine_gene_tls                 -0.086627 0.303596 143
eleven_chemokine_measurable                 -0.092534 0.271682 143
       twelve_chemokine_tls                 -0.092534 0.271682 143
              generic_bcell                 -0.132269 0.115314 143
   pdac_tls_maturation_core                 -0.134030 0.110510 143
             meylan_tls_rcc                 -0.151305 0.071252 143
```