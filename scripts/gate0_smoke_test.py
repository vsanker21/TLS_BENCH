# -*- coding: utf-8 -*-
"""
Gate 0 smoke test for TLS-BENCH.
1) Locate/extract Zenodo Visium h5ad objects
2) Confirm expert TLS/Immune labels join expression
3) Score one TLS signature vs generic B-cell control
4) Report PR-AUC for TLS vs Immune (primary) and TLS vs non-TLS
"""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
RAW = ROOT / "data" / "raw" / "zenodo_14620362"
PROC = ROOT / "data" / "processed" / "zenodo_14620362"
RES = ROOT / "results" / "gate0"
SIG = ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json"
ZIP_PATH = RAW / "TLS_VISIUM_USZ.zip"


def ensure_extracted() -> Path:
    PROC.mkdir(parents=True, exist_ok=True)
    h5ads = list(PROC.rglob("*.h5ad"))
    if h5ads:
        return PROC
    if not ZIP_PATH.exists():
        raise FileNotFoundError(f"Missing zip: {ZIP_PATH}")
    print(f"Extracting {ZIP_PATH} ...")
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        zf.extractall(PROC)
    return PROC


def find_h5ads(root: Path) -> list[Path]:
    return sorted(root.rglob("*.h5ad"))


def to_dense(x):
    if hasattr(x, "A"):
        return np.asarray(x.A)
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray())
    return np.asarray(x)


def gene_mean_z(adata: ad.AnnData, genes: list[str]) -> np.ndarray:
    var_names = pd.Index(adata.var_names.astype(str))
    # handle Ensembl IDs if symbol column exists
    symbol_col = None
    for c in ["gene_symbols", "symbol", "gene_name", "Gene", "gene_symbol"]:
        if c in adata.var.columns:
            symbol_col = c
            break
    if symbol_col is not None:
        symbols = adata.var[symbol_col].astype(str)
        mask = symbols.isin(genes)
        if mask.sum() == 0:
            mask = var_names.isin(genes)
        X = to_dense(adata.X[:, np.where(mask)[0]])
    else:
        present = [g for g in genes if g in var_names]
        if not present:
            # try stripping versions
            stripped = {g.split(".")[0]: i for i, g in enumerate(var_names)}
            idxs = [stripped[g] for g in genes if g in stripped]
            X = to_dense(adata.X[:, idxs]) if idxs else np.zeros((adata.n_obs, 0))
        else:
            X = to_dense(adata.X[:, [var_names.get_loc(g) for g in present]])
    if X.shape[1] == 0:
        return np.zeros(adata.n_obs)
    # log1p if looks raw
    if np.nanmax(X) > 50:
        X = np.log1p(X)
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    z = (X - mu) / sd
    return np.nanmean(z, axis=1)


def pick_label_column(obs: pd.DataFrame) -> str:
    """Prefer Zenodo USZ schema: manual_anno / ground_truth with TLS/INFL/TUM/NOR."""
    preferred = ["manual_anno", "ground_truth", "aestetik_manual_anno", "manual_anno_tls"]
    for c in preferred:
        if c in obs.columns:
            vals = set(map(str, obs[c].dropna().unique()))
            if "TLS" in vals or "ETLS" in vals:
                return c
    raise RuntimeError(f"No TLS annotation column found. Columns={list(obs.columns)}")


def normalize_labels(series: pd.Series) -> pd.Series:
    """Map dataset-specific labels to canonical classes used by TLS-BENCH."""
    mapping = {
        "TLS": "TLS",
        "ETLS": "TLS",  # early TLS counted as TLS for Gate0 detection
        "INFL": "INFL",  # inflammatory/immune aggregate = hard negative
        "Immune": "INFL",
        "TUM": "TUM",
        "Tumor": "TUM",
        "NOR": "NOR",
        "Normal": "NOR",
        "UNASSIGNED": "UNASSIGNED",
        "Unassigned": "UNASSIGNED",
    }
    return series.astype(str).map(lambda x: mapping.get(x, x))


def evaluate_one(adata: ad.AnnData, sample_id: str, signatures: dict) -> dict:
    label_col = pick_label_column(adata.obs)
    labels_raw = adata.obs[label_col].astype(str)
    labels = normalize_labels(labels_raw)
    y_tls = (labels == "TLS").astype(int).values
    # Primary hard task: TLS vs inflammatory aggregate (INFL), not TLS vs tumor.
    mask_ti = labels.isin(["TLS", "INFL"])
    y_ti = (labels[mask_ti] == "TLS").astype(int).values

    tls_score = gene_mean_z(adata, signatures["twelve_chemokine_tls"]["genes"])
    b_score = gene_mean_z(adata, signatures["generic_bcell"]["genes"])

    out = {
        "sample_id": sample_id,
        "n_obs": int(adata.n_obs),
        "n_vars": int(adata.n_vars),
        "label_col": label_col,
        "label_counts_raw": labels_raw.value_counts().to_dict(),
        "label_counts_canonical": labels.value_counts().to_dict(),
        "n_tls": int((labels == "TLS").sum()),
        "n_infl": int((labels == "INFL").sum()),
        "n_genes_12chem_found": int(
            sum(1 for g in signatures["twelve_chemokine_tls"]["genes"] if g in set(map(str, adata.var_names)) or g in set(map(str, adata.var.get("gene_name", []))))
        ),
    }
    # overall TLS vs rest (excluding UNASSIGNED for cleaner prevalence)
    mask_rest = labels != "UNASSIGNED"
    if mask_rest.sum() > 0 and y_tls[mask_rest.values].sum() > 0:
        y = (labels[mask_rest] == "TLS").astype(int).values
        s12 = tls_score[mask_rest.values]
        sb = b_score[mask_rest.values]
        out["tls_vs_rest_pr_auc_12chem"] = float(average_precision_score(y, s12))
        out["tls_vs_rest_pr_auc_bcell"] = float(average_precision_score(y, sb))
        out["tls_vs_rest_auroc_12chem"] = float(roc_auc_score(y, s12))
        out["tls_vs_rest_auroc_bcell"] = float(roc_auc_score(y, sb))
    # TLS vs INFL (hard negative)
    if mask_ti.sum() > 0 and y_ti.sum() > 0 and (1 - y_ti).sum() > 0:
        out["tls_vs_infl_pr_auc_12chem"] = float(average_precision_score(y_ti, tls_score[mask_ti.values]))
        out["tls_vs_infl_pr_auc_bcell"] = float(average_precision_score(y_ti, b_score[mask_ti.values]))
        out["tls_vs_infl_auroc_12chem"] = float(roc_auc_score(y_ti, tls_score[mask_ti.values]))
        out["tls_vs_infl_auroc_bcell"] = float(roc_auc_score(y_ti, b_score[mask_ti.values]))
        out["delta_pr_auc_tls_vs_infl"] = (
            out["tls_vs_infl_pr_auc_12chem"] - out["tls_vs_infl_pr_auc_bcell"]
        )
    return out


def main() -> int:
    RES.mkdir(parents=True, exist_ok=True)
    report = {"status": "pending", "samples": [], "errors": []}
    try:
        root = ensure_extracted()
        h5ads = find_h5ads(root)
        report["n_h5ad"] = len(h5ads)
        report["h5ad_paths"] = [str(p) for p in h5ads]
        if not h5ads:
            # also search Space Ranger folders for annotation tables
            report["status"] = "no_h5ad_found"
            report["tree_sample"] = [str(p.relative_to(root)) for p in list(root.rglob("*"))[:80]]
            (RES / "gate0_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
            print(json.dumps(report, indent=2))
            return 2

        signatures = json.loads(SIG.read_text(encoding="utf-8"))
        for path in h5ads:
            try:
                print("Loading", path)
                adata = ad.read_h5ad(path)
                sample_id = path.stem
                res = evaluate_one(adata, sample_id, signatures)
                report["samples"].append(res)
                print(json.dumps(res, indent=2))
            except Exception as e:
                report["errors"].append({"path": str(path), "error": str(e)})

        # aggregate on primary hard task: TLS vs INFL (inflammatory aggregate)
        deltas = [s["delta_pr_auc_tls_vs_infl"] for s in report["samples"] if "delta_pr_auc_tls_vs_infl" in s]
        report["n_samples_scored"] = len(deltas)
        report["primary_metric"] = "delta_pr_auc_tls_vs_infl (12-chemokine minus generic B-cell)"
        if deltas:
            report["mean_delta_pr_auc_tls_vs_infl"] = float(np.mean(deltas))
            report["median_delta_pr_auc_tls_vs_infl"] = float(np.median(deltas))
            report["per_sample_delta_pr_auc"] = {
                s["sample_id"]: s.get("delta_pr_auc_tls_vs_infl") for s in report["samples"]
            }
            # KC2/LC4 flagged in DeepSpot for possible misalignment — track separately
            flagged = {"KC2", "LC4"}
            flagged_deltas = [
                s["delta_pr_auc_tls_vs_infl"]
                for s in report["samples"]
                if s["sample_id"] in flagged and "delta_pr_auc_tls_vs_infl" in s
            ]
            clean_deltas = [
                s["delta_pr_auc_tls_vs_infl"]
                for s in report["samples"]
                if s["sample_id"] not in flagged and "delta_pr_auc_tls_vs_infl" in s
            ]
            if clean_deltas:
                report["mean_delta_pr_auc_excluding_KC2_LC4"] = float(np.mean(clean_deltas))
            if flagged_deltas:
                report["mean_delta_pr_auc_KC2_LC4_only"] = float(np.mean(flagged_deltas))

            mean_d = report["mean_delta_pr_auc_tls_vs_infl"]
            if mean_d > 0.05:
                report["gate0_interpretation"] = (
                    "TLS signature outperforms B-cell control on TLS-vs-INFL; proceed Aim1 as designed."
                )
                report["gate0_branch"] = "proceed"
            elif mean_d < -0.02:
                report["gate0_interpretation"] = (
                    "TLS signature does NOT outperform B-cell control on TLS-vs-INFL; "
                    "signature-failure headline is scientifically valid and publishable."
                )
                report["gate0_branch"] = "signature_failure_headline"
            else:
                report["gate0_interpretation"] = (
                    "No clear advantage of TLS signature over B-cell control; "
                    "keep Aim1 as cautionary benchmark / Perspective-leaning framing."
                )
                report["gate0_branch"] = "cautionary_benchmark"
            report["status"] = "ok"
        else:
            report["status"] = "labels_or_scoring_failed"

    except Exception as e:
        report["status"] = "failed"
        report["errors"].append(str(e))

    (RES / "gate0_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("Wrote", RES / "gate0_report.json")
    return 0 if report["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
