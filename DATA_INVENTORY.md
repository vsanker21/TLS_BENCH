# TLS-BENCH Data Acquisition Inventory

Updated after successful Gate 0 (2026-08-12). Sources used: HTTPS URL, Zenodo API, NCBI GEO FTP→HTTPS mirrors, 10x CDN, GitHub zipball, AWS CLI probes (`--no-sign-request` where `s3://` URI known). No private API keys fabricated; DAC-restricted raw layers logged as blocked.

## Priority 1 — Gate 0 ground truth
| Resource | Source routes | Local path | Status |
|---|---|---|---|
| Zenodo 14620362 kidney/lung Visium + expert TLS labels | Zenodo API content URL; Zenodo download URL | `data/raw/zenodo_14620362/TLS_VISIUM_USZ.zip` | **COMPLETE** (2,086,265,101 B; zip verified) |
| Extracted h5ad (KC1–3, LC1–5) | unzip | `data/processed/zenodo_14620362/.../h5ad_preprocessed/` | **COMPLETE** (8/8) |
| Gate 0 PR-AUC smoke + sensitivity | local compute | `results/gate0/` | **COMPLETE** → branch: Aim1 + signature-failure co-primary |

## Priority 2 — Maturity / protein cross-check
| Resource | Source routes | Local path | Status |
|---|---|---|---|
| GSE277116 PDAC spatial TLS atlas (suppl) | NCBI HTTPS FTP mirror | `data/raw/geo/GSE277116/` | COMPLETE |
| GSE277116 CODA annotations | NCBI HTTPS | same | COMPLETE |
| Zenodo 13764100 PDAC TLS IMC | Zenodo API per-file | `data/raw/zenodo_13764100/` | COMPLETE (26 files) |
| GSE277116 raw FASTQ | SRA / NIH DAC | — | BLOCKED (DAC) — not required |

## Priority 3 — CRC scale tier
| Resource | Source routes | Local path | Status |
|---|---|---|---|
| GSE280313 Visium HD CRC [VisiumV2] | NCBI HTTPS | `data/raw/geo/GSE280313/` | COMPLETE |
| 10x Visium HD Human Colon Cancer CDN | `cf.10xgenomics.com` HTTPS | `data/raw/tenx/` | COMPLETE (~74 GB; 5 samples) |
| GitHub 10XGenomics/HumanColonCancer_VisiumHD | GitHub zipball (`git` not on PATH) | `data/raw/github/` | COMPLETE |
| Zenodo 15042463 code deposit | Zenodo API | `data/raw/github/VisiumHD_code_zenodo15042463.zip` | COMPLETE |
| GSE226997 CRC Visium | NCBI HTTPS (~41.2 GB) | `data/raw/geo/GSE226997/` | **COMPLETE** (44,193,679,360 B exact) |
| GSE280318 parent series RAW | NCBI HTTPS (~56.3 GB) | `data/raw/geo/GSE280318/` | DEFERRED (redundant with 10x CDN + GSE280313) |

## Signatures
| Resource | Path | Status |
|---|---|---|
| TLS signature panel + negative controls | `data/raw/signatures/tls_signature_panel.json` | COMPLETE |

## Label schema note (Zenodo USZ)
Authoritative columns: `manual_anno` / `ground_truth`. Classes: `TLS`, `INFL`, `TUM`, `NOR`, `UNASSIGNED` (LC3 also `LN`). TLS-maturity columns (`manual_anno_tls`) use `ETLS` for early TLS.

## Scripts
- `scripts/download_assets.py` — multi-source acquire with resume + manifest
- `scripts/discover_tenx_urls.py` — scrape 10x CDN candidates
- `scripts/build_signature_panel.py` — curated signatures
- `scripts/gate0_smoke_test.py` — label join + PR-AUC smoke test
- `scripts/gate0_sensitivity.py` — multi-signature Gate0 sensitivity

## Access notes
- AWS CLI installed; public S3 pulls use `--no-sign-request` only when an `s3://` URI is known (guessed buckets returned AccessDenied; CDN/HTTPS used instead).
- `gh` present but `git` not on PATH; GitHub content via zipball URL.
- No NCBI API key / Zenodo token required for these open deposits.
- Do not claim DAC-restricted raw sequencing is in hand.
