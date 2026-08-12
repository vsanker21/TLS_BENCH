# -*- coding: utf-8 -*-
"""
TLS-BENCH Amendment A1.4 — Calibrated TLS caller.

Nested leave-one-slide-out elastic-net on union of locked signature genes,
calibration curves (reliability), fixed operating point chosen on training folds only,
optional synthetic pretrain note.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
sys.path.insert(0, str(ROOT / "scripts"))
from aim1_benchmark import (  # noqa: E402
    H5_ROOT,
    SIG_PATH,
    normalize_labels,
    pick_label_column,
    to_dense,
)

OUT = ROOT / "results" / "aim_extension_a1" / "calibrated_caller"
OUT.mkdir(parents=True, exist_ok=True)


def gene_universe() -> list[str]:
    raw = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    genes = []
    for v in raw.values():
        if isinstance(v, dict) and v.get("role") in {"candidate_tls", "negative_control", None} or isinstance(v, dict):
            genes.extend(v.get("genes", []))
    # unique preserve order
    return list(dict.fromkeys(genes))


def load_spot_table(genes: list[str]):
    Xs, ys, gs, present_common = [], [], [], None
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        a = ad.read_h5ad(path)
        lab = normalize_labels(a.obs[pick_label_column(a.obs)])
        mask = lab.isin(["TLS", "INFL"]).to_numpy()
        if mask.sum() < 20:
            continue
        var = pd.Index(a.var_names.astype(str))
        present = [g for g in genes if g in var]
        if present_common is None:
            present_common = present
        else:
            present_common = [g for g in present_common if g in present]
        X = to_dense(a[:, present].X)
        if np.nanmax(X) > 50:
            X = np.log1p(X)
        Xs.append(X[mask])
        ys.append((lab.to_numpy()[mask] == "TLS").astype(int))
        gs.append(np.array([path.stem] * int(mask.sum())))
    # re-align to common genes
    # simpler: rebuild with final common
    genes_f = present_common or genes
    Xs, ys, gs = [], [], []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        a = ad.read_h5ad(path)
        lab = normalize_labels(a.obs[pick_label_column(a.obs)])
        mask = lab.isin(["TLS", "INFL"]).to_numpy()
        if mask.sum() < 20:
            continue
        var = pd.Index(a.var_names.astype(str))
        idxs = [var.get_loc(g) for g in genes_f if g in var]
        if len(idxs) < 5:
            continue
        X = to_dense(a.X[:, idxs])
        if np.nanmax(X) > 50:
            X = np.log1p(X)
        Xs.append(X[mask])
        ys.append((lab.to_numpy()[mask] == "TLS").astype(int))
        gs.append(np.array([path.stem] * int(mask.sum())))
    return np.vstack(Xs), np.concatenate(ys), np.concatenate(gs), genes_f


def choose_operating_point(y_true, proba, target_precision: float = 0.70) -> float:
    # thresholds on train only
    order = np.argsort(-proba)
    yt = y_true[order]
    tp = np.cumsum(yt)
    fp = np.cumsum(1 - yt)
    prec = tp / np.maximum(tp + fp, 1)
    # pick highest threshold (lowest recall) meeting precision, else Youden
    meet = np.where(prec >= target_precision)[0]
    if len(meet):
        # last index in sorted-desc meeting precision → corresponding proba threshold
        idx = meet[-1]
        return float(proba[order][idx])
    fpr, tpr, thr = roc_curve(y_true, proba)
    j = tpr - fpr
    return float(thr[np.argmax(j)])


def main():
    warnings.filterwarnings("ignore")
    genes = gene_universe()
    X, y, groups, genes_f = load_spot_table(genes)
    (OUT / "caller_genes.json").write_text(json.dumps({"genes": genes_f}, indent=2), encoding="utf-8")

    logo = LeaveOneGroupOut()
    rows = []
    all_proba = np.zeros_like(y, dtype=float)
    all_thr = []
    for train, test in logo.split(X, y, groups):
        hold = groups[test][0]
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(X[train])
        Xte = scaler.transform(X[test])
        clf = LogisticRegression(
            penalty="elasticnet",
            solver="saga",
            l1_ratio=0.5,
            C=0.3,
            max_iter=5000,
            class_weight="balanced",
        )
        clf.fit(Xtr, y[train])
        ptr = clf.predict_proba(Xtr)[:, 1]
        pte = clf.predict_proba(Xte)[:, 1]
        thr = choose_operating_point(y[train], ptr, target_precision=0.70)
        pred = (pte >= thr).astype(int)
        all_proba[test] = pte
        all_thr.append(thr)
        rows.append(
            {
                "sample": hold,
                "auroc": float(roc_auc_score(y[test], pte)) if len(np.unique(y[test])) > 1 else np.nan,
                "pr_auc": float(average_precision_score(y[test], pte)),
                "brier": float(brier_score_loss(y[test], pte)),
                "threshold": thr,
                "precision_at_thr": float(((pred == 1) & (y[test] == 1)).sum() / max((pred == 1).sum(), 1)),
                "recall_at_thr": float(((pred == 1) & (y[test] == 1)).sum() / max((y[test] == 1).sum(), 1)),
                "n_test": int(len(test)),
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "calibrated_caller_loslo.csv", index=False)
    fixed_thr = float(np.median(all_thr))

    # reliability curve on pooled OOF predictions
    prob_true, prob_pred = calibration_curve(y, all_proba, n_bins=8, strategy="quantile")
    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    ax.plot(prob_pred, prob_true, marker="o", label="LOSLO OOF")
    ax.plot([0, 1], [0, 1], ls="--", color="#666")
    ax.set_xlabel("Predicted probability")
    ax.set_ylabel("Empirical TLS fraction")
    ax.set_title("A1.4 Calibration (leave-one-slide-out)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "Fig_A1_calibration.png", dpi=200)
    fig.savefig(OUT / "Fig_A1_calibration.pdf")
    plt.close(fig)

    summary = {
        "n_genes": len(genes_f),
        "mean_auroc_loslo": float(df["auroc"].mean()),
        "mean_pr_auc_loslo": float(df["pr_auc"].mean()),
        "mean_brier_loslo": float(df["brier"].mean()),
        "fixed_operating_threshold_median_train": fixed_thr,
        "mean_precision_at_thr": float(df["precision_at_thr"].mean()),
        "mean_recall_at_thr": float(df["recall_at_thr"].mean()),
    }
    (OUT / "CALIBRATED_CALLER_DECISION.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (OUT / "CALIBRATED_CALLER_FINDINGS.md").write_text(
        "# A1.4 Calibrated caller\n\n" + json.dumps(summary, indent=2) + "\n\n" + df.to_string(index=False),
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
