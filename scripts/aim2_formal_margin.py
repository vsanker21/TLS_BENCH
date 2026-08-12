# -*- coding: utf-8 -*-
"""
TLS-BENCH Aim 2 formal analysis:
excluded-margin paired contrasts + incremental organiser (and trafficking)
scores residualized on generic B-cell.
"""
from __future__ import annotations

import json
from collections import defaultdict, deque
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.linear_model import LinearRegression

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from aim1_benchmark import score_mean_z, score_rank_mean

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
H5_ROOT = ROOT / "data" / "processed" / "zenodo_14620362"
SIG_PATH = ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json"
OUT = ROOT / "results" / "aim2"
FLAGGED = {"KC2", "LC4"}

MATURE = {"MTLS", "GC"}
EARLY = {"ETLS"}
RADIUS_DEFAULT = 3


def residualize(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """OLS residual of y on x (with intercept), within-slide."""
    x = np.asarray(x, dtype=float).reshape(-1, 1)
    y = np.asarray(y, dtype=float)
    if np.allclose(x.std(), 0):
        return y - y.mean()
    model = LinearRegression().fit(x, y)
    return y - model.predict(x)


def connected_components(coords: np.ndarray, labels_mask: np.ndarray) -> list[np.ndarray]:
    """4-connected components on integer array coords for True mask spots."""
    idx = np.where(labels_mask)[0]
    if len(idx) == 0:
        return []
    pos = { (int(coords[i, 0]), int(coords[i, 1])): i for i in idx }
    seen = set()
    comps = []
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
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nk = (x + dx, y + dy)
                if nk in pos and nk not in seen:
                    seen.add(nk)
                    q.append(nk)
        comps.append(np.array(members, dtype=int))
    return comps


def chebyshev_dist_to_set(coords: np.ndarray, set_idx: np.ndarray) -> np.ndarray:
    if len(set_idx) == 0:
        return np.full(coords.shape[0], np.inf)
    ref = coords[set_idx]
    # broadcast min chebyshev
    # for Visium sizes ~few thousand, OK
    d = np.max(np.abs(coords[:, None, :] - ref[None, :, :]), axis=2)
    return d.min(axis=1)


def tumor_excluded_margin(labels: np.ndarray, coords: np.ndarray) -> np.ndarray:
    """TUM spots with a non-TUM, non-UNASSIGNED neighbor within Chebyshev 1."""
    n = len(labels)
    is_tum = labels == "TUM"
    pos = {(int(coords[i, 0]), int(coords[i, 1])): i for i in range(n)}
    margin = np.zeros(n, dtype=bool)
    for i in np.where(is_tum)[0]:
        x, y = int(coords[i, 0]), int(coords[i, 1])
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
            j = pos.get((x + dx, y + dy))
            if j is None:
                continue
            if labels[j] not in ("TUM", "UNASSIGNED"):
                margin[i] = True
                break
    return margin


def evaluate_slide(adata: ad.AnnData, signatures: dict, radius: int = RADIUS_DEFAULT) -> dict | None:
    lab = adata.obs["manual_anno_tls"].astype(str).values
    base = adata.obs["manual_anno"].astype(str).values
    coords = adata.obs[["x_array", "y_array"]].astype(float).values

    mature_m = np.isin(lab, list(MATURE))
    early_m = np.isin(lab, list(EARLY))
    if mature_m.sum() < 3 or early_m.sum() < 3:
        return None

    org, _ = score_mean_z(adata, signatures["organiser_fibroblast"]["genes"])
    traf, _ = score_mean_z(adata, signatures["trafficking_lec_hev"]["genes"])
    bcell, _ = score_mean_z(adata, signatures["generic_bcell"]["genes"])
    lymph, _ = score_mean_z(adata, signatures["generic_lymphocyte_aggregate"]["genes"])

    org_r = residualize(org, bcell)
    traf_r = residualize(traf, bcell)
    lymph_r = residualize(lymph, bcell)

    margin = tumor_excluded_margin(base, coords)
    d_mat = chebyshev_dist_to_set(coords, np.where(mature_m)[0])
    d_ear = chebyshev_dist_to_set(coords, np.where(early_m)[0])

    mature_collar = margin & (d_mat <= radius) & (d_mat <= d_ear)
    early_collar = margin & (d_ear <= radius) & (d_ear < d_mat)
    # if equidistant, assigned to mature above; early uses strict < to avoid double count

    if mature_collar.sum() < 3 or early_collar.sum() < 3:
        # fallback: non-margin neighbourhood rings around TLS classes (still paired within slide)
        ring_m = (~np.isin(base, ["UNASSIGNED"])) & (d_mat <= radius) & (d_mat > 0) & mature_m.__invert__()
        # simpler fallback: all spots within radius of class, excluding the TLS spots themselves
        near_m = (d_mat <= radius) & (~mature_m) & (base != "UNASSIGNED")
        near_e = (d_ear <= radius) & (~early_m) & (base != "UNASSIGNED")
        # prefer exclusive assignment
        mature_collar = near_m & (d_mat <= d_ear)
        early_collar = near_e & (d_ear < d_mat)
        mode = "neighbourhood_fallback"
        if mature_collar.sum() < 3 or early_collar.sum() < 3:
            return None
    else:
        mode = "excluded_margin"

    def pack(score, residual, name):
        return {
            f"mean_{name}_mature_collar": float(score[mature_collar].mean()),
            f"mean_{name}_early_collar": float(score[early_collar].mean()),
            f"delta_{name}_raw": float(score[mature_collar].mean() - score[early_collar].mean()),
            f"mean_{name}_resid_mature": float(residual[mature_collar].mean()),
            f"mean_{name}_resid_early": float(residual[early_collar].mean()),
            f"delta_{name}_resid": float(residual[mature_collar].mean() - residual[early_collar].mean()),
        }

    out = {
        "n_mature_spots": int(mature_m.sum()),
        "n_early_spots": int(early_m.sum()),
        "n_margin_spots": int(margin.sum()),
        "n_mature_collar": int(mature_collar.sum()),
        "n_early_collar": int(early_collar.sum()),
        "contrast_mode": mode,
        "radius": radius,
        **pack(org, org_r, "organiser"),
        **pack(traf, traf_r, "trafficking"),
        **pack(lymph, lymph_r, "lymph_ctrl"),
        "delta_bcell_raw": float(bcell[mature_collar].mean() - bcell[early_collar].mean()),
    }

    # structure-level residual means
    mat_comps = connected_components(coords, mature_m)
    ear_comps = connected_components(coords, early_m)
    mat_vals, ear_vals = [], []
    for comp in mat_comps:
        # collar around this component
        d = chebyshev_dist_to_set(coords, comp)
        collar = (d <= radius) & (d > 0) & (base != "UNASSIGNED")
        if collar.sum() >= 2:
            mat_vals.append(float(org_r[collar].mean()))
    for comp in ear_comps:
        d = chebyshev_dist_to_set(coords, comp)
        collar = (d <= radius) & (d > 0) & (base != "UNASSIGNED")
        if collar.sum() >= 2:
            ear_vals.append(float(org_r[collar].mean()))
    out["n_mature_structures"] = len(mat_vals)
    out["n_early_structures"] = len(ear_vals)
    out["structure_delta_organiser_resid"] = (
        float(np.mean(mat_vals) - np.mean(ear_vals)) if mat_vals and ear_vals else None
    )
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    signatures = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    rows = []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        sample = path.stem
        print("Aim2 formal", sample)
        adata = ad.read_h5ad(path)
        if "manual_anno_tls" not in adata.obs.columns:
            continue
        for R in (2, 3, 4):
            res = evaluate_slide(adata, signatures, radius=R)
            if res is None:
                rows.append({"sample": sample, "radius": R, "status": "insufficient"})
                continue
            rows.append(
                {
                    "sample": sample,
                    "organ": "kidney" if sample.startswith("KC") else "lung",
                    "flagged_slide": sample in FLAGGED,
                    "status": "ok",
                    **res,
                }
            )

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "aim2_formal_per_slide.csv", index=False)

    # Confirmatory primary: radius=3, status ok
    prim = df[(df["status"] == "ok") & (df["radius"] == 3)].copy()
    summary = {}
    for col in ["delta_organiser_resid", "delta_trafficking_resid", "delta_lymph_ctrl_resid", "delta_organiser_raw", "delta_bcell_raw", "structure_delta_organiser_resid"]:
        vals = prim[col].dropna().astype(float).values
        entry = {"n_slides": int(len(vals)), "mean": float(np.mean(vals)) if len(vals) else None, "median": float(np.median(vals)) if len(vals) else None}
        if len(vals) >= 5 and np.any(vals != 0):
            try:
                stat, p = wilcoxon(vals)
                entry["wilcoxon_stat"] = float(stat)
                entry["wilcoxon_p"] = float(p)
            except ValueError:
                entry["wilcoxon_p"] = None
        else:
            entry["wilcoxon_p"] = None
        # success criterion for organiser residual
        if col == "delta_organiser_resid" and entry["mean"] is not None:
            entry["confirmatory_success"] = bool(entry["mean"] > 0 and entry.get("wilcoxon_p") is not None and entry["wilcoxon_p"] < 0.05 and entry["n_slides"] >= 5)
        summary[col] = entry

    # sensitivity excl flagged
    if "flagged_slide" in prim.columns and len(prim):
        prim_clean = prim.loc[prim["flagged_slide"].astype(bool) == False]
        vals = prim_clean["delta_organiser_resid"].dropna().astype(float).values
        summary["delta_organiser_resid_excl_flagged"] = {
            "n_slides": int(len(vals)),
            "mean": float(np.mean(vals)) if len(vals) else None,
            "wilcoxon_p": float(wilcoxon(vals).pvalue) if len(vals) >= 5 and np.any(vals != 0) else None,
        }
    else:
        summary["delta_organiser_resid_excl_flagged"] = {"n_slides": 0, "mean": None, "wilcoxon_p": None}

    # radius sensitivity means
    rad_rows = []
    for R in (2, 3, 4):
        sub = df[(df["status"] == "ok") & (df["radius"] == R)]
        v = sub["delta_organiser_resid"].dropna().astype(float)
        rad_rows.append({"radius": R, "n": int(v.shape[0]), "mean_delta_organiser_resid": float(v.mean()) if len(v) else None})
    pd.DataFrame(rad_rows).to_csv(OUT / "aim2_formal_radius_sensitivity.csv", index=False)

    report = {
        "status": "ok",
        "primary_radius": 3,
        "definitions": {
            "mature": sorted(MATURE),
            "early": sorted(EARLY),
            "incremental": "within-slide OLS residual of programme mean_z on generic_bcell mean_z",
            "excluded_margin": "TUM spots with non-TUM/non-UNASSIGNED neighbor (Chebyshev<=1), collars within R of TLS class",
        },
        "n_slides_primary": int((prim["status"] == "ok").sum()) if "status" in prim else len(prim),
        "summary": summary,
        "radius_sensitivity": rad_rows,
        "per_slide_table": str(OUT / "aim2_formal_per_slide.csv"),
        "headline": (
            "Confirmatory Aim2 organiser residual mature>early at excluded margin "
            + ("SUCCEEDED." if summary.get("delta_organiser_resid", {}).get("confirmatory_success") else "did NOT meet pre-specified success (mean>0 & Wilcoxon p<0.05).")
        ),
    }
    (OUT / "aim2_formal_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print(report["headline"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
