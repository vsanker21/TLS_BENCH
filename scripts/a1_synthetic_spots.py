# -*- coding: utf-8 -*-
"""
TLS-BENCH Amendment A1.2 — Synthetic Visium spots from public scRNA-seq.

Builds multinomial cell mixtures approximating 55 µm Visium spots with known
TLS-like purity, B-cell / Tfh / myeloid fractions; scores locked signatures.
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
from scipy import sparse
from sklearn.metrics import roc_auc_score

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
sys.path.insert(0, str(ROOT / "scripts"))
SIG_PATH = ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json"
RAW = ROOT / "data" / "raw" / "synthetic_scrna"
OUT = ROOT / "results" / "aim_extension_a1" / "synthetic_spots"
OUT.mkdir(parents=True, exist_ok=True)
RAW.mkdir(parents=True, exist_ok=True)

RNG = np.random.default_rng(20260812)


def load_signatures() -> dict:
    raw = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    return {
        k: list(v["genes"])
        for k, v in raw.items()
        if isinstance(v, dict) and "genes" in v
    }


def fetch_pbmc3k_reference() -> ad.AnnData:
    """
    Use scanpy PBMC3k as an accessible, reproducible lymphoid reference.
    Map clusters to B / T / myeloid programmes for TLS-composition simulation.
    (Documented limitation: not tumour-infiltrating TLS cells; composition
    isolation is the claim, not histology morphogenesis.)
    """
    import scanpy as sc

    cache = RAW / "pbmc3k_processed.h5ad"
    if cache.exists():
        return ad.read_h5ad(cache)
    adata = sc.datasets.pbmc3k_processed()
    # Ensure counts-like layer: use X (already normalized log in processed);
    # for simulation use expm1 to get linear-ish expression then rescale.
    adata.layers["expr"] = np.expm1(adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X))
    adata.write_h5ad(cache)
    return adata


def map_pbmc_compartments(adata: ad.AnnData) -> pd.Series:
    """Map louvain/cell type annotations to B / T / myeloid / other."""
    # pbmc3k_processed has obs['louvain'] string labels
    col = "louvain" if "louvain" in adata.obs.columns else adata.obs.columns[0]
    lab = adata.obs[col].astype(str).str.lower()
    out = pd.Series("other", index=adata.obs.index)
    out[lab.str.contains("b cell|b-cell|bcell")] = "B"
    out[lab.str.contains("cd4|cd8|t cell|t-cell|tcell|nk")] = "T"
    out[lab.str.contains("mono|dc|dendritic|megakaryocyte|platelet")] = "myeloid"
    # Tfh-like proxy within T: CD4 naive/memory enriched — use all T as T_compartment;
    # designate a Tfh-like subset by CXCR5/BCL6/ICOS if present else random 25% of T
    return out


def designate_tfh(adata: ad.AnnData, compartments: pd.Series) -> pd.Series:
    roles = compartments.copy()
    t_idx = np.where(compartments.values == "T")[0]
    genes = set(map(str, adata.var_names))
    markers = [g for g in ["CXCR5", "BCL6", "ICOS", "PDCD1", "CXCL13"] if g in genes]
    if markers and len(t_idx):
        X = adata.layers["expr"][:, [adata.var_names.get_loc(g) for g in markers]]
        score = np.asarray(X[t_idx].mean(axis=1)).ravel()
        thr = np.quantile(score, 0.75)
        tfh_local = t_idx[score >= thr]
        roles.iloc[tfh_local] = "Tfh"
    else:
        pick = RNG.choice(t_idx, size=max(1, len(t_idx) // 4), replace=False)
        roles.iloc[pick] = "Tfh"
    return roles


def simulate_spots(
    adata: ad.AnnData,
    roles: pd.Series,
    n_spots: int = 3000,
    umi_target: int = 5000,
) -> tuple[np.ndarray, pd.DataFrame]:
    """
    Factorial composition grid → synthetic count spots.
    Returns (spots x genes counts), metadata with true fractions.
    """
    pools = {k: np.where(roles.values == k)[0] for k in ["B", "Tfh", "T", "myeloid", "other"]}
    # PBMC3k may have no residual "other"; use non-Tfh T as filler epithelium/other proxy
    if len(pools["other"]) == 0:
        pools["other"] = pools["T"]
    for k, v in pools.items():
        if len(v) == 0:
            raise RuntimeError(f"Empty compartment pool: {k}")

    purities = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9]
    myeloid_fracs = [0.05, 0.15, 0.3]
    b_within_tls = [0.3, 0.5, 0.7]  # B among lymphoid TLS fraction
    grid = []
    for p in purities:
        for m in myeloid_fracs:
            for bshare in b_within_tls:
                grid.append((p, m, bshare))
    # repeat grid to reach n_spots
    reps = int(np.ceil(n_spots / len(grid)))
    designs = (grid * reps)[:n_spots]

    expr = adata.layers["expr"]
    if sparse.issparse(expr):
        expr = expr.toarray()
    expr = np.asarray(expr, dtype=np.float64)
    n_genes = expr.shape[1]
    spots = np.zeros((len(designs), n_genes), dtype=np.float64)
    meta = []

    n_cells_per_spot = 25  # ~Visium multi-cell mixture

    for i, (purity, myel, bshare) in enumerate(designs):
        myel = min(myel, 1 - purity)
        other_frac = max(0.0, 1.0 - purity - myel)
        tls_frac = purity
        n_tls = int(round(n_cells_per_spot * tls_frac))
        n_my = int(round(n_cells_per_spot * myel))
        n_ot = n_cells_per_spot - n_tls - n_my
        n_b = int(round(n_tls * bshare))
        n_tfh = max(0, n_tls - n_b)
        # sample cells
        chosen = []
        for n, key in [(n_b, "B"), (n_tfh, "Tfh"), (n_my, "myeloid"), (n_ot, "other")]:
            if n <= 0:
                continue
            chosen.append(RNG.choice(pools[key], size=n, replace=True))
        if not chosen:
            chosen = [RNG.choice(pools["other"], size=n_cells_per_spot, replace=True)]
        cells = np.concatenate(chosen)
        # mean expression then multinomial-ish depth
        profile = expr[cells].mean(axis=0)
        profile = np.clip(profile, 0, None)
        if profile.sum() <= 0:
            profile = np.ones_like(profile)
        probs = profile / profile.sum()
        counts = RNG.multinomial(umi_target, probs)
        spots[i] = counts
        meta.append(
            {
                "spot_id": i,
                "tls_purity": purity,
                "b_fraction": n_b / n_cells_per_spot,
                "tfh_fraction": n_tfh / n_cells_per_spot,
                "myeloid_fraction": n_my / n_cells_per_spot,
                "other_fraction": n_ot / n_cells_per_spot,
                "n_cells": n_cells_per_spot,
                "umi_target": umi_target,
            }
        )
    return spots, pd.DataFrame(meta)


def score_matrix(spots: np.ndarray, var_names: pd.Index, genes: list[str]) -> np.ndarray:
    present = [g for g in genes if g in var_names]
    if not present:
        return np.zeros(spots.shape[0])
    idxs = [var_names.get_loc(g) for g in present]
    X = np.log1p(spots[:, idxs])
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    z = (X - mu) / sd
    return np.nanmean(z, axis=1)


def purity_breakdown(meta: pd.DataFrame, scores: dict) -> pd.DataFrame:
    rows = []
    # binary: high purity (>=0.35) vs low (<=0.1)
    y = (meta["tls_purity"] >= 0.35).astype(int).values
    low = meta["tls_purity"] <= 0.1
    high = meta["tls_purity"] >= 0.35
    for name, s in scores.items():
        if len(np.unique(y)) < 2:
            continue
        auroc = float(roc_auc_score(y, s))
        # AUROC within each purity level vs lowest
        for p in sorted(meta["tls_purity"].unique()):
            m = meta["tls_purity"] == p
            # correlate score with purity overall later
            rows.append(
                {
                    "signature": name,
                    "metric": f"mean_score_at_purity_{p}",
                    "value": float(s[m].mean()),
                }
            )
        rows.append({"signature": name, "metric": "auroc_purity_ge0.35_vs_rest", "value": auroc})
        # find minimum purity where mean score exceeds mean(low)+effect
        # AUROC of spots at purity p vs purity 0.05
        base = meta["tls_purity"] == 0.05
        for p in sorted(meta["tls_purity"].unique()):
            if p == 0.05:
                continue
            yy = np.concatenate([np.ones(m.sum() if (m := meta["tls_purity"] == p).any() else 0), np.zeros(base.sum())])
            ss = np.concatenate([s[meta["tls_purity"] == p], s[base]])
            if len(np.unique(yy)) < 2:
                continue
            rows.append(
                {
                    "signature": name,
                    "metric": f"auroc_vs_p0.05_at_{p}",
                    "value": float(roc_auc_score(yy, ss)),
                }
            )
        # breakdown threshold: lowest p where AUROC vs 0.05 >= 0.70
        thr = None
        for p in sorted(meta["tls_purity"].unique()):
            if p == 0.05:
                continue
            val = next(
                (r["value"] for r in rows if r["signature"] == name and r["metric"] == f"auroc_vs_p0.05_at_{p}"),
                None,
            )
            if val is not None and val >= 0.70:
                thr = p
                break
        rows.append({"signature": name, "metric": "min_purity_auroc070_vs_p005", "value": thr if thr is not None else np.nan})
        rows.append(
            {
                "signature": name,
                "metric": "pearson_score_vs_purity",
                "value": float(np.corrcoef(meta["tls_purity"], s)[0, 1]),
            }
        )
    return pd.DataFrame(rows)


def main():
    warnings.filterwarnings("ignore")
    print("Loading PBMC3k reference...")
    adata = fetch_pbmc3k_reference()
    compartments = map_pbmc_compartments(adata)
    print(compartments.value_counts().to_dict())
    roles = designate_tfh(adata, compartments)
    print(roles.value_counts().to_dict())

    print("Simulating spots...")
    spots, meta = simulate_spots(adata, roles, n_spots=3000, umi_target=5000)
    meta.to_csv(OUT / "synthetic_spot_metadata.csv", index=False)

    sigs = load_signatures()
    want = [
        "eleven_chemokine_measurable",
        "twelve_chemokine_tls",
        "meylan_tls_rcc",
        "nine_gene_tls",
        "pdac_tls_maturation_core",
        "generic_bcell",
    ]
    scores = {}
    for name in want:
        if name not in sigs:
            continue
        scores[name] = score_matrix(spots, pd.Index(adata.var_names.astype(str)), sigs[name])

    score_df = meta.copy()
    for k, v in scores.items():
        score_df[f"score_{k}"] = v
    score_df.to_csv(OUT / "synthetic_spot_scores.csv", index=False)

    metrics = purity_breakdown(meta, scores)
    metrics.to_csv(OUT / "synthetic_purity_metrics.csv", index=False)

    # summary table
    summary = metrics[metrics["metric"].isin(["auroc_purity_ge0.35_vs_rest", "min_purity_auroc070_vs_p005", "pearson_score_vs_purity"])]
    summary.to_csv(OUT / "synthetic_summary.csv", index=False)

    # figure
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax = axes[0]
    for name, s in scores.items():
        means = [s[meta["tls_purity"] == p].mean() for p in sorted(meta["tls_purity"].unique())]
        ax.plot(sorted(meta["tls_purity"].unique()), means, marker="o", label=name)
    ax.set_xlabel("True TLS purity (B+Tfh fraction)")
    ax.set_ylabel("Mean signature score")
    ax.set_title("A1.2 Signature vs synthetic TLS purity")
    ax.legend(fontsize=7)

    ax = axes[1]
    for name in scores:
        vals = []
        ps = []
        for p in sorted(meta["tls_purity"].unique()):
            if p == 0.05:
                continue
            row = metrics[(metrics["signature"] == name) & (metrics["metric"] == f"auroc_vs_p0.05_at_{p}")]
            if len(row):
                ps.append(p)
                vals.append(float(row["value"].iloc[0]))
        ax.plot(ps, vals, marker="o", label=name)
    ax.axhline(0.70, color="#666", ls="--", lw=1)
    ax.set_xlabel("TLS purity")
    ax.set_ylabel("AUROC vs purity=0.05 spots")
    ax.set_title("Composition sensitivity")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "Fig_A1_synthetic_purity.png", dpi=200)
    fig.savefig(OUT / "Fig_A1_synthetic_purity.pdf")
    plt.close(fig)

    decision = {
        "reference": "scanpy.datasets.pbmc3k_processed",
        "n_spots": int(len(meta)),
        "limitation": "PBMC lymphoid reference isolates composition, not tumour TLS morphogenesis",
        "summary": summary.to_dict(orient="records"),
    }
    (OUT / "SYNTHETIC_DECISION.json").write_text(json.dumps(decision, indent=2), encoding="utf-8")
    (OUT / "SYNTHETIC_FINDINGS.md").write_text(
        "# A1.2 Synthetic spot findings\n\n"
        f"n_spots={len(meta)}; reference=pbmc3k_processed.\n\n"
        + summary.to_string(index=False)
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"n_spots": len(meta), "out": str(OUT)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
