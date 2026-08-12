# -*- coding: utf-8 -*-
"""
A1.4 external check: train calibrated elastic-net on all expert Visium TLS/INFL spots;
evaluate on PDAC CODA TLS>=50 vs TLS==0 (held out annotation modality).
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.preprocessing import StandardScaler

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
sys.path.insert(0, str(ROOT / "scripts"))
from aim1_benchmark import H5_ROOT, normalize_labels, pick_label_column, to_dense  # noqa: E402

CODA = ROOT / "data" / "raw" / "geo" / "GSE277116" / "GSE277116_CODA_annotations.txt.gz"
PDAC_PROC = ROOT / "data" / "processed" / "GSE277116"
GENES = json.loads((ROOT / "results" / "aim_extension_a1" / "calibrated_caller" / "caller_genes.json").read_text())["genes"]
OUT = ROOT / "results" / "aim_extension_a1" / "calibrated_caller"
OUT.mkdir(parents=True, exist_ok=True)


def load_visium_xy():
    Xs, ys = [], []
    present = None
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        a = ad.read_h5ad(path)
        lab = normalize_labels(a.obs[pick_label_column(a.obs)])
        mask = lab.isin(["TLS", "INFL"]).to_numpy()
        if mask.sum() < 20:
            continue
        var = pd.Index(a.var_names.astype(str))
        genes = [g for g in GENES if g in var]
        present = genes if present is None else [g for g in present if g in genes]
    Xs, ys = [], []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        a = ad.read_h5ad(path)
        lab = normalize_labels(a.obs[pick_label_column(a.obs)])
        mask = lab.isin(["TLS", "INFL"]).to_numpy()
        if mask.sum() < 20:
            continue
        var = pd.Index(a.var_names.astype(str))
        idxs = [var.get_loc(g) for g in present]
        X = to_dense(a.X[:, idxs])
        if np.nanmax(X) > 50:
            X = np.log1p(X)
        Xs.append(X[mask])
        ys.append((lab.to_numpy()[mask] == "TLS").astype(int))
    return np.vstack(Xs), np.concatenate(ys), present


def score_pdac_matrix(symbols, X, genes):
    sym_index = {g: i for i, g in enumerate(symbols)}
    idxs = [sym_index[g] for g in genes if g in sym_index]
    if len(idxs) < 5:
        return None, 0
    subx = np.asarray(X[:, idxs].todense() if hasattr(X[:, idxs], "todense") else X[:, idxs], dtype=float)
    if np.nanmax(subx) > 50:
        subx = np.log1p(subx)
    return subx, len(idxs)


def main():
    warnings.filterwarnings("ignore")
    Xtr, ytr, genes = load_visium_xy()
    scaler = StandardScaler()
    Xtr_s = scaler.fit_transform(Xtr)
    clf = LogisticRegression(
        penalty="elasticnet",
        solver="saga",
        l1_ratio=0.5,
        C=0.3,
        max_iter=5000,
        class_weight="balanced",
    )
    clf.fit(Xtr_s, ytr)

    coda = pd.read_csv(CODA, sep=None, engine="python", index_col=0).reset_index()
    if "index" in coda.columns:
        coda = coda.rename(columns={"index": "rowname"})
    elif coda.columns[0] not in ("sample", "TLS"):
        coda = coda.rename(columns={coda.columns[0]: "rowname"})
    if "rowname" in coda.columns:
        coda["barcode"] = coda["rowname"].astype(str).str.split("_").str[-1]
    sample_map = {"J1568_C4": "J1568_C4_manual_alignment", "J1568_C7": "J1568_C7_manual_alignment"}

    rows = []
    dirs = sorted({p.parent for p in PDAC_PROC.glob("**/matrix.mtx.gz") if "J1568" in str(p)})
    all_p, all_y = [], []
    for d in dirs:
        sample = d.name
        coda_key = sample_map.get(sample, sample)
        sub = coda[coda["sample"] == coda_key]
        if sub.empty:
            sub = coda[coda["sample"] == sample]
        if sub.empty:
            continue
        X = mmread(d / "matrix.mtx.gz").tocsr().T
        feats = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None)
        symbols = feats.iloc[:, 1].astype(str).values
        barcodes = pd.read_csv(d / "barcodes.tsv.gz", sep="\t", header=None).iloc[:, 0].astype(str).values
        mat, nfound = score_pdac_matrix(symbols, X, genes)
        if mat is None:
            continue
        bc_map = {b: i for i, b in enumerate(barcodes)}
        tls = np.full(len(barcodes), np.nan)
        for _, r in sub.iterrows():
            i = bc_map.get(str(r["barcode"]))
            if i is not None:
                tls[i] = float(r["TLS"])
        valid = ~np.isnan(tls)
        pos = valid & (tls >= 50)
        neg = valid & (tls == 0)
        if "pdac" in sub.columns:
            pdac_frac = np.full(len(barcodes), np.nan)
            for _, r in sub.iterrows():
                i = bc_map.get(str(r["barcode"]))
                if i is not None:
                    pdac_frac[i] = float(r["pdac"])
            tum_neg = neg & (pdac_frac >= np.nanmedian(pdac_frac[valid]))
            if tum_neg.sum() >= 20:
                neg = tum_neg
        if pos.sum() < 20 or neg.sum() < 20:
            continue
        mask = pos | neg
        y = np.zeros(len(barcodes), dtype=int)
        y[pos] = 1
        y = y[mask]
        Xe = scaler.transform(mat[mask])
        proba = clf.predict_proba(Xe)[:, 1]
        rows.append(
            {
                "sample": sample,
                "n_genes_found": nfound,
                "n_pos": int(pos.sum()),
                "n_neg": int(neg.sum()),
                "auroc": float(roc_auc_score(y, proba)),
                "pr_auc": float(average_precision_score(y, proba)),
                "brier": float(brier_score_loss(y, proba)),
                "tls_prevalence": float(y.mean()),
            }
        )
        all_p.append(proba)
        all_y.append(y)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "pdac_holdout_per_sample.csv", index=False)
    pooled = {}
    if all_y:
        yt = np.concatenate(all_y)
        pt = np.concatenate(all_p)
        pooled = {
            "n_samples": int(len(df)),
            "n_spots": int(len(yt)),
            "mean_auroc_per_sample": float(df["auroc"].mean()),
            "mean_pr_auc_per_sample": float(df["pr_auc"].mean()),
            "pooled_auroc": float(roc_auc_score(yt, pt)),
            "pooled_pr_auc": float(average_precision_score(yt, pt)),
            "pooled_brier": float(brier_score_loss(yt, pt)),
            "n_genes": len(genes),
            "train": "all expert Visium TLS/INFL spots",
            "test": "PDAC CODA TLS>=50 vs TLS==0 (tumour-rich negatives when available)",
        }
    (OUT / "PDAC_HOLDOUT_DECISION.json").write_text(json.dumps(pooled, indent=2), encoding="utf-8")
    (OUT / "PDAC_HOLDOUT_FINDINGS.md").write_text(
        "# A1.4 PDAC held-out calibrated caller\n\n"
        + json.dumps(pooled, indent=2)
        + "\n\n"
        + df.to_string(index=False)
        + "\n",
        encoding="utf-8",
    )
    # patch caller decision json
    dec_path = OUT / "CALIBRATED_CALLER_DECISION.json"
    dec = json.loads(dec_path.read_text(encoding="utf-8"))
    dec["pdac_holdout"] = pooled
    dec_path.write_text(json.dumps(dec, indent=2), encoding="utf-8")
    print(json.dumps(pooled, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
