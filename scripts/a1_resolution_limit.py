# -*- coding: utf-8 -*-
"""
TLS-BENCH Amendment A1.1 — Resolution-limit analysis.

Stratify per-TLS-region (4-connected component) detection performance by region
size (spot count ≈ diameter proxy) for locked signatures vs expert INFL negatives.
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
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
sys.path.insert(0, str(ROOT / "scripts"))
from aim1_benchmark import (  # noqa: E402
    FLAGGED,
    H5_ROOT,
    SIG_PATH,
    normalize_labels,
    pick_label_column,
    score_mean_z,
)
from aim2_formal_margin import connected_components  # noqa: E402

OUT = ROOT / "results" / "aim_extension_a1" / "resolution_limit"
OUT.mkdir(parents=True, exist_ok=True)

# Visium centre-to-centre pitch ≈ 100 µm; compact-region diameter proxy
PITCH_UM = 100.0
# Pre-specified bins (Amendment A1.1)
BIN_SMALL_N = 4  # ~≤200 µm if compact
BIN_LARGE_N = 16  # ~≥400 µm


def connected_components_8(coords: np.ndarray, labels_mask: np.ndarray) -> list[np.ndarray]:
    """8-connected components on integer array coords (Visium TLS often touch diagonally)."""
    from collections import deque

    idx = np.where(labels_mask)[0]
    if len(idx) == 0:
        return []
    pos = {(int(coords[i, 0]), int(coords[i, 1])): i for i in idx}
    seen = set()
    comps = []
    neigh = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if not (dx == 0 and dy == 0)]
    for i in idx:
        key = (int(coords[i, 0]), int(coords[i, 1]))
        if key in seen:
            continue
        q = deque([key])
        seen.add(key)
        members = []
        while q:
            x, y = q.popleft()
            members.append(pos[(x, y)])
            for dx, dy in neigh:
                nk = (x + dx, y + dy)
                if nk in pos and nk not in seen:
                    seen.add(nk)
                    q.append(nk)
        comps.append(np.array(members, dtype=int))
    return comps


def diameter_um(n_spots: int) -> float:
    return float(np.sqrt(max(n_spots, 1)) * PITCH_UM)


def auroc_safe(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y, int)
    s = np.asarray(s, float)
    if len(np.unique(y)) < 2:
        return float("nan")
    try:
        return float(roc_auc_score(y, s))
    except ValueError:
        return float("nan")


def load_signatures() -> dict:
    raw = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    # support either list-of-dicts or dict-of-dicts
    if isinstance(raw, dict) and "signatures" in raw:
        items = raw["signatures"]
    elif isinstance(raw, list):
        items = raw
    else:
        items = [{"name": k, **v} if isinstance(v, dict) else {"name": k, "genes": v} for k, v in raw.items()]
    out = {}
    for it in items:
        if isinstance(it, dict) and "name" in it:
            name = it["name"]
            genes = it.get("genes") or it.get("gene_symbols") or []
            role = it.get("role", "")
        else:
            continue
        out[name] = {"genes": list(genes), "role": role}
    # flat dict form
    if not out and isinstance(raw, dict):
        for k, v in raw.items():
            if isinstance(v, dict) and "genes" in v:
                out[k] = {"genes": list(v["genes"]), "role": v.get("role", "")}
    return out


def run() -> dict:
    warnings.filterwarnings("ignore")
    sigs = load_signatures()
    # candidates + bcell control
    want = [
        "eleven_chemokine_measurable",
        "twelve_chemokine_tls",
        "meylan_tls_rcc",
        "nine_gene_tls",
        "pdac_tls_maturation_core",
        "generic_bcell",
    ]
    want = [w for w in want if w in sigs] or list(sigs.keys())

    rows = []
    h5s = sorted(H5_ROOT.rglob("*.h5ad"))
    for path in h5s:
        sample = path.stem
        adata = ad.read_h5ad(path)
        lab_col = pick_label_column(adata.obs)
        labels = normalize_labels(adata.obs[lab_col])
        coords = adata.obs[["x_array", "y_array"]].to_numpy(dtype=float)
        tls_mask = (labels == "TLS").to_numpy()
        infl_idx = np.where(labels == "INFL")[0]
        if tls_mask.sum() < 1 or len(infl_idx) < 5:
            continue
        comps = connected_components_8(coords, tls_mask)
        # precompute scores
        scores = {}
        for name in want:
            s, _n = score_mean_z(adata, sigs[name]["genes"])
            scores[name] = s

        for ci, members in enumerate(comps):
            n = int(len(members))
            # binary: component spots = 1, INFL = 0 (exclude other TLS spots from negatives)
            y = np.concatenate([np.ones(n, dtype=int), np.zeros(len(infl_idx), dtype=int)])
            for name in want:
                s = np.concatenate([scores[name][members], scores[name][infl_idx]])
                rows.append(
                    {
                        "sample": sample,
                        "organ": "kidney" if sample.startswith("KC") else "lung",
                        "flagged_slide": sample in FLAGGED,
                        "component_id": f"{sample}:C{ci}",
                        "n_spots": n,
                        "diameter_um_proxy": diameter_um(n),
                        "size_bin": (
                            "small_le200um"
                            if n <= BIN_SMALL_N
                            else ("large_ge400um" if n >= BIN_LARGE_N else "mid")
                        ),
                        "n_infl_neg": int(len(infl_idx)),
                        "signature": name,
                        "auroc": auroc_safe(y, s),
                        "mean_score_tls": float(np.mean(scores[name][members])),
                        "mean_score_infl": float(np.mean(scores[name][infl_idx])),
                    }
                )

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "per_component_auroc.csv", index=False)

    # Aggregate by size bin × signature
    agg = (
        df.groupby(["signature", "size_bin"], as_index=False)
        .agg(
            n_components=("component_id", "nunique"),
            mean_auroc=("auroc", "mean"),
            median_auroc=("auroc", "median"),
            mean_n_spots=("n_spots", "mean"),
        )
        .sort_values(["signature", "size_bin"])
    )
    agg.to_csv(OUT / "auroc_by_size_bin.csv", index=False)

    # Spearman size vs AUROC per signature
    spear = []
    for name, g in df.dropna(subset=["auroc"]).groupby("signature"):
        if len(g) < 5:
            continue
        rho, p = spearmanr(np.log10(g["n_spots"]), g["auroc"])
        spear.append({"signature": name, "spearman_log10n_vs_auroc": float(rho), "p": float(p), "n": int(len(g))})
    spear_df = pd.DataFrame(spear).sort_values("spearman_log10n_vs_auroc", ascending=False)
    spear_df.to_csv(OUT / "spearman_size_auroc.csv", index=False)

    # Pre-specified resolution-limit claim check
    claim = {"criterion": "small_mean_auroc<0.60 for all candidates AND large_mean_auroc>=0.70 for >=1 candidate"}
    candidates = [s for s in want if s != "generic_bcell"]
    small = agg[(agg["size_bin"] == "small_le200um") & (agg["signature"].isin(candidates))]
    large = agg[(agg["size_bin"] == "large_ge400um") & (agg["signature"].isin(candidates))]
    small_fail_all = bool(len(small) and (small["mean_auroc"] < 0.60).all())
    large_ok_any = bool(len(large) and (large["mean_auroc"] >= 0.70).any())
    claim["small_fail_all"] = small_fail_all
    claim["large_ok_any"] = large_ok_any
    claim["resolution_limit_supported"] = bool(small_fail_all and large_ok_any)
    claim["small_table"] = small.to_dict(orient="records")
    claim["large_table"] = large.to_dict(orient="records")
    # logistic fit on pooled candidates: P(AUROC>0.7) ~ log10(n)
    pool = df[df["signature"].isin(candidates)].dropna(subset=["auroc"]).copy()
    if len(pool) >= 20:
        y = (pool["auroc"] >= 0.70).astype(int).values
        X = np.log10(pool["n_spots"].values.reshape(-1, 1))
        if y.min() != y.max():
            lr = LogisticRegression(max_iter=1000)
            lr.fit(X, y)
            # find n where predicted P=0.5
            # logit^{-1}(b0+b1 x)=0.5 => b0+b1 x=0 => x=-b0/b1
            b0, b1 = float(lr.intercept_[0]), float(lr.coef_[0, 0])
            if abs(b1) > 1e-8:
                x50 = -b0 / b1
                n50 = float(10**x50)
                claim["logistic_n_spots_at_p070_eq_0.5"] = n50
                claim["logistic_diameter_um_at_p070_eq_0.5"] = diameter_um(max(int(round(n50)), 1))
            claim["logistic_coef_log10n"] = b1
            claim["logistic_intercept"] = b0

    (OUT / "RESOLUTION_LIMIT_DECISION.json").write_text(json.dumps(claim, indent=2), encoding="utf-8")

    # Figure
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax = axes[0]
    for name, g in df.groupby("signature"):
        if name not in candidates + ["generic_bcell"]:
            continue
        gg = g.dropna(subset=["auroc"])
        ax.scatter(gg["n_spots"], gg["auroc"], s=18, alpha=0.55, label=name)
    ax.axvline(BIN_SMALL_N, color="#666", ls="--", lw=1, label=f"n≤{BIN_SMALL_N} (~200 µm)")
    ax.axvline(BIN_LARGE_N, color="#333", ls=":", lw=1, label=f"n≥{BIN_LARGE_N} (~400 µm)")
    ax.axhline(0.6, color="#999", lw=0.8)
    ax.axhline(0.7, color="#999", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("TLS region size (spot count)")
    ax.set_ylabel("AUROC vs INFL (within slide)")
    ax.set_title("A1.1 Per-TLS-region detection vs size")
    ax.legend(fontsize=7, loc="lower right")

    ax = axes[1]
    plot_df = agg[agg["signature"].isin(candidates + ["generic_bcell"])]
    # order bins
    order = ["small_le200um", "mid", "large_ge400um"]
    for name, g in plot_df.groupby("signature"):
        xs, ys = [], []
        for b in order:
            row = g[g["size_bin"] == b]
            if len(row):
                xs.append(b.replace("_", "\n"))
                ys.append(float(row["mean_auroc"].iloc[0]))
        ax.plot(xs, ys, marker="o", label=name)
    ax.set_ylabel("Mean AUROC")
    ax.set_title("Mean AUROC by size bin")
    ax.set_ylim(0.4, 1.02)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "Fig_A1_resolution_limit.png", dpi=200)
    fig.savefig(OUT / "Fig_A1_resolution_limit.pdf")
    plt.close(fig)

    md = [
        "# A1.1 Resolution-limit findings",
        "",
        f"**Components scored:** {df['component_id'].nunique()} across {df['sample'].nunique()} slides.",
        f"**Resolution-limit claim supported (pre-specified):** {claim['resolution_limit_supported']}",
        "",
        "## Spearman log10(n_spots) vs AUROC",
        spear_df.to_markdown(index=False) if hasattr(spear_df, "to_markdown") else spear_df.to_string(index=False),
        "",
        "## Size-bin means",
        agg.to_markdown(index=False) if hasattr(agg, "to_markdown") else agg.to_string(index=False),
        "",
        f"Logistic n50 (AUROC≥0.7): {claim.get('logistic_n_spots_at_p070_eq_0.5')}",
        f"Diameter proxy at n50: {claim.get('logistic_diameter_um_at_p070_eq_0.5')} µm",
    ]
    try:
        (OUT / "RESOLUTION_LIMIT_FINDINGS.md").write_text("\n".join(md), encoding="utf-8")
    except Exception:
        (OUT / "RESOLUTION_LIMIT_FINDINGS.md").write_text(
            f"supported={claim['resolution_limit_supported']}\n" + spear_df.to_string() + "\n" + agg.to_string(),
            encoding="utf-8",
        )

    print(json.dumps({"n_rows": len(df), "claim": claim["resolution_limit_supported"], "out": str(OUT)}, indent=2))
    return claim


if __name__ == "__main__":
    run()
