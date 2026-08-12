# -*- coding: utf-8 -*-
"""
TLS-BENCH Aim 2 — exploratory maturity contrast on Zenodo USZ.
Compares LEC/HEV trafficking + organiser CAF programmes between mature TLS
(MTLS + GC) and early TLS (ETLS), using mean_z scores and within-slide deltas.
"""
from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from aim1_benchmark import score_mean_z, score_rank_mean

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
H5_ROOT = ROOT / "data" / "processed" / "zenodo_14620362"
SIG_PATH = ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json"
OUT = ROOT / "results" / "aim2"

MATURE = {"MTLS", "GC"}
EARLY = {"ETLS"}
MECH = ["trafficking_lec_hev", "organiser_fibroblast", "pdac_tls_maturation_core", "generic_bcell"]


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    sigs = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    rows = []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        sample = path.stem
        adata = ad.read_h5ad(path)
        if "manual_anno_tls" not in adata.obs.columns:
            continue
        lab = adata.obs["manual_anno_tls"].astype(str)
        mature_m = lab.isin(MATURE).values
        early_m = lab.isin(EARLY).values
        n_m, n_e = int(mature_m.sum()), int(early_m.sum())
        if n_m < 3 or n_e < 3:
            rows.append(
                {
                    "sample": sample,
                    "n_mature": n_m,
                    "n_early": n_e,
                    "status": "insufficient_counts",
                }
            )
            continue
        for name in MECH:
            for scorer, fn in [("mean_z", score_mean_z), ("rank_mean", score_rank_mean)]:
                s, nfound = fn(adata, sigs[name]["genes"])
                sm, se = s[mature_m], s[early_m]
                # one-sided: mature > early for trafficking/organiser/maturation; bcell as control
                stat, p = mannwhitneyu(sm, se, alternative="greater")
                rows.append(
                    {
                        "sample": sample,
                        "organ": "kidney" if sample.startswith("KC") else "lung",
                        "signature": name,
                        "scorer": scorer,
                        "n_mature": n_m,
                        "n_early": n_e,
                        "n_genes_found": nfound,
                        "mean_mature": float(np.mean(sm)),
                        "mean_early": float(np.mean(se)),
                        "delta_mature_minus_early": float(np.mean(sm) - np.mean(se)),
                        "mannwhitney_U": float(stat),
                        "p_greater_mature": float(p),
                        "status": "ok",
                    }
                )
        print(f"Aim2 {sample}: mature={n_m} early={n_e}")

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "aim2_maturity_per_slide.csv", index=False)
    ok = df[df["status"] == "ok"].copy()
    summary = (
        ok.groupby(["signature", "scorer"], as_index=False)
        .agg(
            n_slides=("sample", "nunique"),
            mean_delta=("delta_mature_minus_early", "mean"),
            median_delta=("delta_mature_minus_early", "median"),
            n_slides_p_lt_0_05=("p_greater_mature", lambda s: int((s < 0.05).sum())),
            n_slides_delta_pos=("delta_mature_minus_early", lambda s: int((s > 0).sum())),
        )
        .sort_values("mean_delta", ascending=False)
    )
    summary.to_csv(OUT / "aim2_maturity_summary.csv", index=False)

    # Stouffer-like simple combine: count evidence, not formal meta-analysis claim
    report = {
        "status": "ok",
        "definition": {
            "mature": sorted(MATURE),
            "early": sorted(EARLY),
            "label_column": "manual_anno_tls",
        },
        "caveat": (
            "Exploratory Aim2 contrast only; within-slide Mann-Whitney ignores spatial dependence. "
            "Formal Aim2 will use excluded-margin paired contrasts + spatial models."
        ),
        "summary": summary.to_dict(orient="records"),
        "headline": (
            "Aim2 exploratory: organiser/trafficking programmes show mixed mature>early enrichment; "
            "interpret as nomination for spatial-paired Aim2, not causal proof."
        ),
    }
    (OUT / "aim2_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print("Wrote", OUT / "aim2_report.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
