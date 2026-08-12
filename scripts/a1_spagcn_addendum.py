# -*- coding: utf-8 -*-
"""A1.3 addendum: SpaGCN domain recovery on expert Visium slides."""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
sys.path.insert(0, str(ROOT / "scripts"))
from aim1_benchmark import H5_ROOT, normalize_labels, pick_label_column, to_dense  # noqa: E402

OUT = ROOT / "results" / "aim_extension_a1" / "method_benchmark"


def main():
    warnings.filterwarnings("ignore")
    import SpaGCN as spg
    import scanpy as sc

    rows = []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        sample = path.stem
        print("SpaGCN", sample)
        a = ad.read_h5ad(path)
        lab = normalize_labels(a.obs[pick_label_column(a.obs)])
        mask = lab.isin(["TLS", "INFL"]).to_numpy()
        y = (lab == "TLS").to_numpy()[mask]
        if mask.sum() < 20 or len(np.unique(y)) < 2:
            continue
        # image
        img = None
        try:
            spat = a.uns.get("spatial", {})
            lib = next(iter(spat))
            img = spat[lib]["images"].get("hires")
        except Exception:
            img = None
        x_array = a.obs["x_array"].to_numpy()
        y_array = a.obs["y_array"].to_numpy()
        if "x_pixel" in a.obs.columns:
            x_pixel = a.obs["x_pixel"].to_numpy()
            y_pixel = a.obs["y_pixel"].to_numpy()
        else:
            x_pixel = a.obsm["spatial"][:, 0]
            y_pixel = a.obsm["spatial"][:, 1]
        b = a.copy()
        X = to_dense(b.X)
        if np.nanmax(X) > 50:
            b.X = np.log1p(X)
        try:
            # histology=False if image missing/shape issues
            use_hist = False  # histology path hits dtype slice bug on these h5ads; spatial-only mode
            adata = spg.detect_spatial_domains_ez_mode(
                b,
                None,
                x_array,
                y_array,
                x_pixel,
                y_pixel,
                n_clusters=7,
                histology=False,
            )
            # ez_mode may return adata or modify in place
            if isinstance(adata, ad.AnnData):
                b = adata
            # find domain column
            dom_col = None
            for c in ["refined_pred", "pred", "spagcn_domain", "SpaGCN"]:
                if c in b.obs.columns:
                    dom_col = c
                    break
            if dom_col is None:
                # last categorical-like
                for c in b.obs.columns[::-1]:
                    if b.obs[c].nunique() <= 20 and b.obs[c].nunique() >= 2:
                        dom_col = c
                        break
            if dom_col is None:
                raise RuntimeError(f"no domain column in {list(b.obs.columns)[-10:]}")
            dom = b.obs[dom_col].astype(str).values
            # label-free score: domain mean MS4A1
            g = "MS4A1" if "MS4A1" in b.var_names else None
            if g:
                bx = to_dense(b[:, [g]].X).ravel()
            else:
                bx = np.zeros(b.n_obs)
            score = np.zeros(b.n_obs)
            for d in np.unique(dom):
                m = dom == d
                score[m] = float(bx[m].mean())
            auroc = float(roc_auc_score(y, score[mask]))
            prauc = float(average_precision_score(y, score[mask]))
            rows.append({"sample": sample, "method": "unsupervised:SpaGCN", "auroc": auroc, "pr_auc": prauc})
        except Exception as e:
            rows.append({"sample": sample, "method": "unsupervised:SpaGCN", "auroc": np.nan, "pr_auc": np.nan, "error": str(e)[:200]})
            print(" fail", e)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "spagcn_per_slide.csv", index=False)
    # merge into leaderboard
    lead = pd.read_csv(OUT / "method_leaderboard.csv")
    add = (
        df.dropna(subset=["auroc"])
        .groupby("method", as_index=False)
        .agg(mean_auroc=("auroc", "mean"), mean_pr_auc=("pr_auc", "mean"), n_slides=("sample", "nunique"))
    )
    if len(add):
        bcell = float(lead.loc[lead["method"] == "signature:generic_bcell", "mean_auroc"].iloc[0])
        add["delta_auroc_vs_bcell"] = add["mean_auroc"] - bcell
        lead = pd.concat([lead, add], ignore_index=True).sort_values("mean_auroc", ascending=False)
        lead.to_csv(OUT / "method_leaderboard.csv", index=False)
    print(df.to_string(index=False))
    print(add.to_string(index=False) if len(add) else "no add")


if __name__ == "__main__":
    main()
