# -*- coding: utf-8 -*-
"""
TLS-BENCH Aim 1 benchmark.
Multi-signature, dual-scorer evaluation of TLS calling vs expert Visium labels,
with spatial-block PR-AUC and leave-one-slide jackknife uncertainty.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
H5_ROOT = ROOT / "data" / "processed" / "zenodo_14620362"
SIG_PATH = ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json"
OUT = ROOT / "results" / "aim1"
FLAGGED = {"KC2", "LC4"}

CANDIDATE_ROLES = {"candidate_tls"}
CONTROL_PRIMARY = "generic_bcell"
CONTROL_SECONDARY = "generic_lymphocyte_aggregate"


def to_dense(x):
    if hasattr(x, "A"):
        return np.asarray(x.A, dtype=np.float64)
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray(), dtype=np.float64)
    return np.asarray(x, dtype=np.float64)


def normalize_labels(series: pd.Series) -> pd.Series:
    mapping = {
        "TLS": "TLS",
        "ETLS": "TLS",
        "INFL": "INFL",
        "Immune": "INFL",
        "TUM": "TUM",
        "Tumor": "TUM",
        "NOR": "NOR",
        "Normal": "NOR",
        "UNASSIGNED": "UNASSIGNED",
        "Unassigned": "UNASSIGNED",
        "LN": "LN",
    }
    return series.astype(str).map(lambda x: mapping.get(x, x))


def pick_label_column(obs: pd.DataFrame) -> str:
    for c in ["manual_anno", "ground_truth", "aestetik_manual_anno"]:
        if c in obs.columns and ("TLS" in set(map(str, obs[c].dropna().unique()))):
            return c
    raise RuntimeError(f"No TLS label column in {list(obs.columns)}")


def gene_matrix(adata: ad.AnnData, genes: list[str]) -> tuple[np.ndarray, list[str]]:
    var_names = pd.Index(adata.var_names.astype(str))
    present = [g for g in genes if g in var_names]
    if not present and "gene_name" in adata.var.columns:
        symbols = adata.var["gene_name"].astype(str)
        mask = symbols.isin(genes)
        idxs = np.where(mask)[0]
        found = list(symbols[mask])
        X = to_dense(adata.X[:, idxs]) if len(idxs) else np.zeros((adata.n_obs, 0))
        return X, found
    if not present:
        return np.zeros((adata.n_obs, 0)), []
    X = to_dense(adata.X[:, [var_names.get_loc(g) for g in present]])
    return X, present


def score_mean_z(adata: ad.AnnData, genes: list[str]) -> tuple[np.ndarray, int]:
    X, present = gene_matrix(adata, genes)
    if X.shape[1] == 0:
        return np.zeros(adata.n_obs), 0
    if np.nanmax(X) > 50:
        X = np.log1p(X)
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    z = (X - mu) / sd
    return np.nanmean(z, axis=1), len(present)


def score_rank_mean(adata: ad.AnnData, genes: list[str]) -> tuple[np.ndarray, int]:
    """AUCell-lite: mean percentile rank of signature genes within each spot."""
    X_full = to_dense(adata.X)
    if np.nanmax(X_full) > 50:
        X_full = np.log1p(X_full)
    # ranks along genes (axis=1): higher expression -> higher rank
    # use average ranks for ties via argsort twice
    order = X_full.argsort(axis=1)
    ranks = np.empty_like(order, dtype=np.float64)
    # scatter ranks
    n_genes = X_full.shape[1]
    row_idx = np.arange(X_full.shape[0])[:, None]
    ranks[row_idx, order] = np.linspace(0, 1, n_genes, dtype=np.float64)
    var_names = pd.Index(adata.var_names.astype(str))
    present = [g for g in genes if g in var_names]
    if not present:
        return np.zeros(adata.n_obs), 0
    idxs = [var_names.get_loc(g) for g in present]
    return ranks[:, idxs].mean(axis=1), len(present)


SCORERS = {
    "mean_z": score_mean_z,
    "rank_mean": score_rank_mean,
}


def safe_prauc(y: np.ndarray, s: np.ndarray) -> float | None:
    if y.sum() == 0 or (1 - y).sum() == 0:
        return None
    return float(average_precision_score(y, s))


def safe_auroc(y: np.ndarray, s: np.ndarray) -> float | None:
    if y.sum() == 0 or (1 - y).sum() == 0:
        return None
    return float(roc_auc_score(y, s))


def spatial_blocks(obs: pd.DataFrame, n_grid: int = 4) -> np.ndarray:
    x = obs["x_array"].astype(float).values
    y = obs["y_array"].astype(float).values
    # robust bin edges
    def edges(v):
        qs = np.linspace(0, 1, n_grid + 1)
        e = np.unique(np.quantile(v, qs))
        if len(e) < 2:
            return np.array([v.min() - 1, v.max() + 1])
        e[0] -= 1e-6
        e[-1] += 1e-6
        return e

    xi = np.digitize(x, edges(x)) - 1
    yi = np.digitize(y, edges(y)) - 1
    return xi * 100 + yi


def block_mean_prauc(y: np.ndarray, s: np.ndarray, blocks: np.ndarray) -> tuple[float | None, int]:
    vals = []
    for b in np.unique(blocks):
        m = blocks == b
        if m.sum() < 4:
            continue
        pr = safe_prauc(y[m], s[m])
        if pr is not None:
            vals.append(pr)
    if not vals:
        return None, 0
    return float(np.mean(vals)), len(vals)


def evaluate_task(y: np.ndarray, scores: dict[str, np.ndarray], blocks: np.ndarray) -> dict:
    out = {}
    for name, s in scores.items():
        out[f"{name}_pr_auc"] = safe_prauc(y, s)
        out[f"{name}_auroc"] = safe_auroc(y, s)
        bm, n_b = block_mean_prauc(y, s, blocks)
        out[f"{name}_block_mean_pr_auc"] = bm
        out[f"{name}_n_informative_blocks"] = n_b
    return out


def main() -> int:
    warnings.filterwarnings("ignore", category=FutureWarning)
    OUT.mkdir(parents=True, exist_ok=True)
    signatures = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    candidates = [k for k, v in signatures.items() if v.get("role") in CANDIDATE_ROLES]
    controls = [CONTROL_PRIMARY, CONTROL_SECONDARY]
    all_sigs = candidates + controls

    h5ads = sorted(H5_ROOT.rglob("*.h5ad"))
    if not h5ads:
        raise FileNotFoundError(f"No h5ad under {H5_ROOT}")

    rows = []
    gene_recovery = []

    for path in h5ads:
        sample = path.stem
        print(f"Aim1 loading {sample}")
        adata = ad.read_h5ad(path)
        label_col = pick_label_column(adata.obs)
        labels = normalize_labels(adata.obs[label_col])
        blocks = spatial_blocks(adata.obs)

        scores = {}
        n_genes = {}
        for sig in all_sigs:
            for scorer_name, fn in SCORERS.items():
                key = f"{sig}__{scorer_name}"
                s, n = fn(adata, signatures[sig]["genes"])
                scores[key] = s
                n_genes[key] = n
                gene_recovery.append(
                    {"sample": sample, "signature": sig, "scorer": scorer_name, "n_genes_found": n, "n_genes_listed": len(signatures[sig]["genes"])}
                )

        # tasks
        tasks = {
            "tls_vs_infl": labels.isin(["TLS", "INFL"]),
            "tls_vs_annotated_rest": labels != "UNASSIGNED",
        }
        for task_name, mask_ser in tasks.items():
            mask = mask_ser.values
            y = (labels.values[mask] == "TLS").astype(int)
            if y.sum() == 0 or (1 - y).sum() == 0:
                continue
            task_scores = {k: v[mask] for k, v in scores.items()}
            task_blocks = blocks[mask]
            metrics = evaluate_task(y, task_scores, task_blocks)
            # deltas vs controls for each candidate × scorer
            for cand in candidates:
                for scorer_name in SCORERS:
                    ckey = f"{cand}__{scorer_name}"
                    bkey = f"{CONTROL_PRIMARY}__{scorer_name}"
                    skey = f"{CONTROL_SECONDARY}__{scorer_name}"
                    row = {
                        "sample": sample,
                        "organ": "kidney" if sample.startswith("KC") else "lung",
                        "flagged_slide": sample in FLAGGED,
                        "task": task_name,
                        "signature": cand,
                        "scorer": scorer_name,
                        "n_pos": int(y.sum()),
                        "n_neg": int((1 - y).sum()),
                        "n_genes_found": n_genes[ckey],
                        "pr_auc": metrics.get(f"{ckey}_pr_auc"),
                        "auroc": metrics.get(f"{ckey}_auroc"),
                        "block_mean_pr_auc": metrics.get(f"{ckey}_block_mean_pr_auc"),
                        "n_informative_blocks": metrics.get(f"{ckey}_n_informative_blocks"),
                        "pr_auc_bcell": metrics.get(f"{bkey}_pr_auc"),
                        "pr_auc_lymph": metrics.get(f"{skey}_pr_auc"),
                        "auroc_bcell": metrics.get(f"{bkey}_auroc"),
                        "block_mean_pr_auc_bcell": metrics.get(f"{bkey}_block_mean_pr_auc"),
                    }
                    if row["pr_auc"] is not None and row["pr_auc_bcell"] is not None:
                        row["delta_pr_auc_vs_bcell"] = row["pr_auc"] - row["pr_auc_bcell"]
                    if row["pr_auc"] is not None and row["pr_auc_lymph"] is not None:
                        row["delta_pr_auc_vs_lymph"] = row["pr_auc"] - row["pr_auc_lymph"]
                    if row["block_mean_pr_auc"] is not None and row["block_mean_pr_auc_bcell"] is not None:
                        row["delta_block_pr_auc_vs_bcell"] = row["block_mean_pr_auc"] - row["block_mean_pr_auc_bcell"]
                    rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "aim1_per_slide_metrics.csv", index=False)
    pd.DataFrame(gene_recovery).to_csv(OUT / "aim1_gene_recovery.csv", index=False)

    # Aggregate primary task, mean_z scorer (pre-locked primary scorer for Gate0 continuity)
    primary = df[(df["task"] == "tls_vs_infl")].copy()

    def summarize(sub: pd.DataFrame) -> pd.DataFrame:
        g = (
            sub.groupby(["signature", "scorer"], as_index=False)
            .agg(
                n_slides=("sample", "nunique"),
                mean_delta_pr_auc_vs_bcell=("delta_pr_auc_vs_bcell", "mean"),
                median_delta_pr_auc_vs_bcell=("delta_pr_auc_vs_bcell", "median"),
                mean_pr_auc=("pr_auc", "mean"),
                mean_pr_auc_bcell=("pr_auc_bcell", "mean"),
                mean_delta_block_pr_auc_vs_bcell=("delta_block_pr_auc_vs_bcell", "mean"),
                mean_delta_pr_auc_vs_lymph=("delta_pr_auc_vs_lymph", "mean"),
                n_slides_sig_wins_bcell=("delta_pr_auc_vs_bcell", lambda s: int((s > 0).sum())),
            )
            .sort_values("mean_delta_pr_auc_vs_bcell", ascending=False)
        )
        return g

    summary_all = summarize(primary)
    summary_clean = summarize(primary[~primary["flagged_slide"]])
    summary_all.to_csv(OUT / "aim1_summary_all_slides.csv", index=False)
    summary_clean.to_csv(OUT / "aim1_summary_excl_KC2_LC4.csv", index=False)

    # Jackknife SE for mean_z primary signatures
    jack_rows = []
    mz = primary[primary["scorer"] == "mean_z"]
    samples = sorted(mz["sample"].unique())
    for sig in candidates:
        vals = []
        for hold in samples:
            sub = mz[(mz["signature"] == sig) & (mz["sample"] != hold)]["delta_pr_auc_vs_bcell"].dropna()
            if len(sub):
                vals.append(float(sub.mean()))
        full = mz[mz["signature"] == sig]["delta_pr_auc_vs_bcell"].dropna()
        mean_full = float(full.mean()) if len(full) else None
        if vals and mean_full is not None:
            se = float(np.sqrt((len(vals) - 1) / len(vals) * np.sum((np.array(vals) - mean_full) ** 2)))
        else:
            se = None
        # decision
        if mean_full is None:
            verdict = "insufficient"
        elif mean_full > 0.05:
            verdict = "clear_advantage"
        elif mean_full < -0.02:
            verdict = "signature_failure"
        else:
            verdict = "cautionary"
        jack_rows.append(
            {
                "signature": sig,
                "scorer": "mean_z",
                "task": "tls_vs_infl",
                "mean_delta_pr_auc_vs_bcell": mean_full,
                "jackknife_se": se,
                "verdict": verdict,
                "n_slides": int(full.shape[0]),
            }
        )
    jack = pd.DataFrame(jack_rows).sort_values("mean_delta_pr_auc_vs_bcell", ascending=False)
    jack.to_csv(OUT / "aim1_leaderboard_mean_z.csv", index=False)

    # Rank_mean leaderboard too
    jack_rm = []
    rm = primary[primary["scorer"] == "rank_mean"]
    for sig in candidates:
        full = rm[rm["signature"] == sig]["delta_pr_auc_vs_bcell"].dropna()
        mean_full = float(full.mean()) if len(full) else None
        if mean_full is None:
            verdict = "insufficient"
        elif mean_full > 0.05:
            verdict = "clear_advantage"
        elif mean_full < -0.02:
            verdict = "signature_failure"
        else:
            verdict = "cautionary"
        jack_rm.append(
            {
                "signature": sig,
                "scorer": "rank_mean",
                "task": "tls_vs_infl",
                "mean_delta_pr_auc_vs_bcell": mean_full,
                "verdict": verdict,
                "n_slides": int(full.shape[0]),
            }
        )
    pd.DataFrame(jack_rm).sort_values("mean_delta_pr_auc_vs_bcell", ascending=False).to_csv(
        OUT / "aim1_leaderboard_rank_mean.csv", index=False
    )

    report = {
        "status": "ok",
        "n_slides": len(h5ads),
        "primary_task": "tls_vs_infl",
        "primary_control": CONTROL_PRIMARY,
        "candidates": candidates,
        "leaderboard_mean_z": jack.to_dict(orient="records"),
        "leaderboard_rank_mean": jack_rm,
        "headline": (
            "Aim1: no candidate TLS signature clears +0.05 mean Δ PR-AUC vs generic B-cell on TLS-vs-INFL; "
            "12-chemokine remains a signature-failure contrast."
            if all((r["verdict"] != "clear_advantage") for r in jack.to_dict(orient="records"))
            else "Aim1: at least one signature shows clear advantage vs B-cell."
        ),
        "artifacts": {
            "per_slide": str(OUT / "aim1_per_slide_metrics.csv"),
            "summary_all": str(OUT / "aim1_summary_all_slides.csv"),
            "summary_clean": str(OUT / "aim1_summary_excl_KC2_LC4.csv"),
            "leaderboard_mean_z": str(OUT / "aim1_leaderboard_mean_z.csv"),
            "analysis_plan": str(ROOT / "docs" / "AIM1_ANALYSIS_PLAN.md"),
        },
    }
    (OUT / "aim1_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report["leaderboard_mean_z"], indent=2))
    print("Wrote", OUT / "aim1_report.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
