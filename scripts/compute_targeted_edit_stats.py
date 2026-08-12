# -*- coding: utf-8 -*-
"""Compute stats needed for targeted manuscript edits."""
from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

RES = Path(r"f:\Tumor Microenvironment\TLS_BENCH\results\aim1_revision")

mat = pd.read_csv(RES / "aim1_maturity_staging_per_slide.csv")
piv = mat.pivot_table(index="sample", columns="programme", values="auroc_mature_vs_early")
all_slides = {"KC1", "KC2", "KC3", "LC1", "LC2", "LC3", "LC4", "LC5"}
missing = sorted(all_slides - set(piv.index))
print("Staging slides:", list(piv.index))
print("Excluded from staging:", missing)

b = piv["generic_bcell"]
stg_rows = []
for prog in piv.columns:
    delta = (piv[prog] - b).dropna()
    full = float(delta.mean())
    lo = [float(delta.drop(h).mean()) for h in delta.index]
    se = (
        float(np.sqrt((len(lo) - 1) / len(lo) * np.sum((np.array(lo) - full) ** 2)))
        if len(lo) >= 2
        else np.nan
    )
    stg_rows.append(
        {
            "programme": prog,
            "mean_auroc": float(piv[prog].mean()),
            "mean_auroc_bcell": float(b.mean()),
            "mean_delta_auroc_vs_bcell": full,
            "jackknife_se_delta": se,
            "ci95_low": full - 1.96 * se,
            "ci95_high": full + 1.96 * se,
            "n_slides": int(len(delta)),
            "ci_excludes_zero": bool((full - 1.96 * se > 0) or (full + 1.96 * se < 0)),
        }
    )
stg = pd.DataFrame(stg_rows).sort_values("mean_delta_auroc_vs_bcell", ascending=False)
stg.to_csv(RES / "aim1_maturity_staging_jackknife.csv", index=False)
org = stg[stg["programme"] == "organiser_fibroblast"].iloc[0]
print(
    "Organiser staging delta AUROC:",
    org["mean_delta_auroc_vs_bcell"],
    "SE",
    org["jackknife_se_delta"],
    "CI",
    org["ci95_low"],
    org["ci95_high"],
    "excludes0",
    org["ci_excludes_zero"],
)

vis = pd.read_csv(RES / "aim1_visium_leaderboard.csv")
print("\nVisium CIs:")
for _, r in vis.iterrows():
    m, se = r["mean_delta_pr"], r["jackknife_se"]
    print(f"{r['signature']}: {m:.4f} [{m-1.96*se:.4f}, {m+1.96*se:.4f}] {r['verdict']}")

v = pd.read_csv(RES / "aim1_visium_per_slide_full.csv")
chem = v[v["signature"] == "eleven_chemokine_measurable"]
prev = pd.read_csv(RES / "aim1_tls_infl_prevalence.csv")
prev["n"] = prev["n_tls"] + prev["n_infl"]
lc3_n = int(prev.loc[prev["sample"] == "LC3", "n"].iloc[0])
total_n = int(prev["n"].sum())
lc3 = {
    "mean_delta_all": float(chem["delta_pr_auc_vs_bcell"].mean()),
    "mean_delta_excl_LC3": float(chem.loc[chem["sample"] != "LC3", "delta_pr_auc_vs_bcell"].mean()),
    "mean_delta_excl_KC2_LC4": float(
        chem.loc[~chem["sample"].isin(["KC2", "LC4"]), "delta_pr_auc_vs_bcell"].mean()
    ),
    "mean_delta_excl_LC3_KC2_LC4": float(
        chem.loc[~chem["sample"].isin(["KC2", "LC4", "LC3"]), "delta_pr_auc_vs_bcell"].mean()
    ),
    "lc3_spots": lc3_n,
    "total_spots": total_n,
    "lc3_fraction": lc3_n / total_n,
    "lc3_prevalence": float(prev.loc[prev["sample"] == "LC3", "tls_prevalence"].iloc[0]),
    "failure_survives_lc3_exclusion": bool(
        chem.loc[chem["sample"] != "LC3", "delta_pr_auc_vs_bcell"].mean() < -0.02
    ),
}
(RES / "aim1_lc3_influence.json").write_text(json.dumps(lc3, indent=2), encoding="utf-8")
print("\nLC3 influence:", json.dumps(lc3, indent=2))

pdac = pd.read_csv(RES / "aim1_pdac_coda_per_sample.csv")
rows = []
for sig, g in pdac.groupby("signature"):
    vals = g.set_index("sample")["delta_pr_auc_vs_bcell"]
    full = float(vals.mean())
    lo = [float(vals.drop(h).mean()) for h in vals.index]
    se = float(np.sqrt((len(lo) - 1) / len(lo) * np.sum((np.array(lo) - full) ** 2)))
    rows.append({"signature": sig, "mean_delta_pr": full, "jackknife_se": se})
pd.DataFrame(rows).to_csv(RES / "aim1_pdac_jackknife_se.csv", index=False)
print("PDAC SEs written")

a = ad.read_h5ad(
    r"f:\Tumor Microenvironment\TLS_BENCH\data\processed\zenodo_14620362\TLS_VISIUM_USZ\h5ad_preprocessed\KC1.h5ad",
    backed="r",
)
print("\nKC1 maturity labels:", a.obs["manual_anno_tls"].astype(str).value_counts().to_dict())
