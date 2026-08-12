# -*- coding: utf-8 -*-
"""
TLS-BENCH Aim 2 cross-checks:
1) PDAC Visium GSE277116 + CODA TLS masks — organiser residual vs B-cell
2) PDAC IMC Zenodo 13764100 — PNAd/PDPN/CD21/BCL6 residuals vs CD20; TLA vs LN
"""
from __future__ import annotations

import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LinearRegression

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
GEO_TAR = ROOT / "data" / "raw" / "geo" / "GSE277116" / "GSE277116_RAW.tar"
CODA = ROOT / "data" / "raw" / "geo" / "GSE277116" / "GSE277116_CODA_annotations.txt.gz"
IMC_DIR = ROOT / "data" / "raw" / "zenodo_13764100"
SIG = json.loads((ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json").read_text(encoding="utf-8"))
OUT = ROOT / "results" / "aim2"
PROC = ROOT / "data" / "processed" / "GSE277116"

ORG_GENES = SIG["organiser_fibroblast"]["genes"]
BCELL_GENES = SIG["generic_bcell"]["genes"]
TRAF_GENES = SIG["trafficking_lec_hev"]["genes"]


def residualize(y, x):
    x = np.asarray(x, dtype=float).reshape(-1, 1)
    y = np.asarray(y, dtype=float)
    if np.allclose(np.std(x), 0):
        return y - y.mean()
    return y - LinearRegression().fit(x, y).predict(x)


def mean_z_from_matrix(X: np.ndarray, gene_idx: list[int]) -> np.ndarray:
    if not gene_idx:
        return np.zeros(X.shape[0])
    sub = np.asarray(X[:, gene_idx].todense() if hasattr(X[:, gene_idx], "todense") else X[:, gene_idx], dtype=float)
    if sub.ndim == 1:
        sub = sub.reshape(-1, 1)
    if np.nanmax(sub) > 50:
        sub = np.log1p(sub)
    mu = sub.mean(axis=0)
    sd = sub.std(axis=0)
    sd[sd == 0] = 1.0
    return ((sub - mu) / sd).mean(axis=1)


def extract_j1568_samples() -> list[Path]:
    PROC.mkdir(parents=True, exist_ok=True)
    out_dirs = []
    with tarfile.open(GEO_TAR, "r") as tf:
        members = [m for m in tf.getmembers() if "J1568" in m.name and m.name.endswith(".tar.gz")]
        for m in members:
            dest = PROC / Path(m.name).name
            if not dest.exists() or dest.stat().st_size < 1000:
                print("extract", m.name)
                f = tf.extractfile(m)
                dest.write_bytes(f.read())
            # untar sample
            sample_name = Path(m.name).name.replace(".tar.gz", "").split("_", 1)[1]  # J1568_C1
            # GSM8514529_J1568_C1.tar.gz -> J1568_C1
            parts = Path(m.name).name.replace(".tar.gz", "").split("_")
            # GSM..., J1568, C1
            sample_name = "_".join(parts[1:])
            sdir = PROC / sample_name
            if not (sdir / "matrix.mtx.gz").exists() and not (sdir / sample_name / "matrix.mtx.gz").exists():
                with tarfile.open(dest, "r:gz") as sf:
                    sf.extractall(PROC)
            # locate matrix
            candidates = list(PROC.glob(f"**/{sample_name}/matrix.mtx.gz"))
            if not candidates:
                candidates = list(sdir.rglob("matrix.mtx.gz"))
            if candidates:
                out_dirs.append(candidates[0].parent)
                print("ready", candidates[0].parent)
    return sorted(set(out_dirs))


def load_visium_dir(d: Path):
    mat_path = d / "matrix.mtx.gz"
    feat_path = d / "features.tsv.gz"
    bc_path = d / "barcodes.tsv.gz"
    # 10x mtx is genes x barcodes typically
    X = mmread(mat_path).tocsr().T  # spots x genes
    feats = pd.read_csv(feat_path, sep="\t", header=None)
    # columns: ensembl, symbol, type OR ensembl, symbol
    if feats.shape[1] >= 2:
        symbols = feats.iloc[:, 1].astype(str).values
    else:
        symbols = feats.iloc[:, 0].astype(str).values
    barcodes = pd.read_csv(bc_path, sep="\t", header=None).iloc[:, 0].astype(str).values
    return X, symbols, barcodes


def run_pdac_coda() -> pd.DataFrame:
    # First column is a rownames index in the deposit (sample_barcode)
    coda = pd.read_csv(CODA, sep=None, engine="python")
    if "sample" not in coda.columns:
        raise RuntimeError(f"Unexpected CODA columns: {coda.columns.tolist()}")
    # Recover barcode: either dedicated column or from rownames-like first field
    if coda.columns[0].startswith("..."):
        # pandas may have eaten rownames into index on some engines; rebuild from file
        coda = pd.read_csv(CODA, sep=None, engine="python", index_col=0)
        coda = coda.reset_index().rename(columns={"index": "rowname"})
        if "rowname" not in coda.columns:
            coda = coda.rename(columns={coda.columns[0]: "rowname"})
        coda["barcode"] = coda["rowname"].astype(str).str.split("_").str[-1]
    else:
        coda["barcode"] = coda.iloc[:, 1].astype(str)

    # map Visium folder names to CODA sample keys
    sample_map = {
        "J1568_C4": "J1568_C4_manual_alignment",
        "J1568_C7": "J1568_C7_manual_alignment",
    }

    rows = []
    dirs = extract_j1568_samples()
    for d in dirs:
        sample = d.name
        coda_key = sample_map.get(sample, sample)
        sub = coda[coda["sample"] == coda_key].copy()
        if sub.empty:
            sub = coda[coda["sample"] == sample].copy()
        if sub.empty:
            print("no CODA for", sample)
            continue
        X, symbols, barcodes = load_visium_dir(d)
        sym_index = {g: i for i, g in enumerate(symbols)}
        org_idx = [sym_index[g] for g in ORG_GENES if g in sym_index]
        bc_idx = [sym_index[g] for g in BCELL_GENES if g in sym_index]
        tr_idx = [sym_index[g] for g in TRAF_GENES if g in sym_index]
        org = mean_z_from_matrix(X, org_idx)
        bcell = mean_z_from_matrix(X, bc_idx)
        traf = mean_z_from_matrix(X, tr_idx)
        org_r = residualize(org, bcell)
        traf_r = residualize(traf, bcell)
        bc_map = {b: i for i, b in enumerate(barcodes)}
        tls = np.full(len(barcodes), np.nan)
        n_join = 0
        for _, r in sub.iterrows():
            b = str(r["barcode"])
            i = bc_map.get(b)
            if i is not None:
                tls[i] = float(r["TLS"])
                n_join += 1
        valid = ~np.isnan(tls)
        print(f"join {sample}: {n_join}/{len(sub)} CODA rows -> {valid.sum()} spots")
        if valid.sum() < 50:
            print("few joins", sample, valid.sum())
            continue
        pos = valid & (tls >= 50)
        neg = valid & (tls == 0)
        if pos.sum() < 20 or neg.sum() < 20:
            print("class imbalance skip", sample, pos.sum(), neg.sum())
            continue
        rows.append(
            {
                "sample": sample,
                "coda_sample": coda_key,
                "n_tls_pos": int(pos.sum()),
                "n_tls_neg": int(neg.sum()),
                "n_org_genes": len(org_idx),
                "delta_organiser_raw": float(org[pos].mean() - org[neg].mean()),
                "delta_organiser_resid": float(org_r[pos].mean() - org_r[neg].mean()),
                "delta_trafficking_resid": float(traf_r[pos].mean() - traf_r[neg].mean()),
                "delta_bcell": float(bcell[pos].mean() - bcell[neg].mean()),
                "p_organiser_resid": float(mannwhitneyu(org_r[pos], org_r[neg], alternative="greater").pvalue),
            }
        )
        print("PDAC", sample, "pos", pos.sum(), "delta_org_r", rows[-1]["delta_organiser_resid"])
    return pd.DataFrame(rows)


def run_imc() -> pd.DataFrame:
    import fcsparser

    meta = pd.read_excel(IMC_DIR / "IMCCODA_metadata.xlsx")
    markers = ["PNAd", "PDPN", "CD21", "BCL6", "CXCR5", "CCR7", "CD20", "AID", "SMA"]
    rows = []
    for _, m in meta.iterrows():
        fcs = IMC_DIR / m["file_name"]
        if not fcs.exists():
            continue
        _, data = fcsparser.parse(str(fcs), reformat_meta=True)
        present = [c for c in markers if c in data.columns]
        # asinh of raw intensities; ROI-level means (do NOT z-score within ROI —
        # that forces residual means to ~0 and erases between-ROI biology)
        means = {}
        for c in present:
            v = np.asarray(data[c], dtype=float)
            means[c] = float(np.mean(np.arcsinh(v)))
        org_cols = [c for c in ["PNAd", "PDPN", "CD21", "BCL6", "CXCR5", "CCR7"] if c in means]
        if "CD20" not in means or not org_cols:
            continue
        org = float(np.mean([means[c] for c in org_cols]))
        rows.append(
            {
                "file_name": m["file_name"],
                "Tissue_Structure": m["Tissue_Structure"],
                "Location": m["Location"],
                "PatientID": m.get("PatientID"),
                "n_cells": int(data.shape[0]),
                "mean_organiser_proxy": org,
                "mean_CD20": means["CD20"],
                "mean_PNAd": means.get("PNAd"),
                "mean_PDPN": means.get("PDPN"),
                "mean_CD21": means.get("CD21"),
                "mean_BCL6": means.get("BCL6"),
            }
        )
    df = pd.DataFrame(rows)
    if not df.empty:
        df["mean_organiser_resid"] = residualize(df["mean_organiser_proxy"].values, df["mean_CD20"].values)
    return df


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    print("=== PDAC CODA cross-check ===")
    pdac = run_pdac_coda()
    pdac.to_csv(OUT / "aim2_pdac_coda_crosscheck.csv", index=False)

    print("=== IMC cross-check ===")
    imc = run_imc()
    imc.to_csv(OUT / "aim2_imc_roi_scores.csv", index=False)

    # IMC contrasts
    imc_summary = {}
    if not imc.empty:
        tla = imc[imc["Tissue_Structure"] == "TLA"]["mean_organiser_resid"]
        ln = imc[imc["Tissue_Structure"] == "LN"]["mean_organiser_resid"]
        if len(tla) and len(ln):
            imc_summary["TLA_vs_LN_organiser_resid"] = {
                "n_TLA": int(len(tla)),
                "n_LN": int(len(ln)),
                "mean_TLA": float(tla.mean()),
                "mean_LN": float(ln.mean()),
                "delta_TLA_minus_LN": float(tla.mean() - ln.mean()),
                "p_greater_TLA": float(mannwhitneyu(tla, ln, alternative="greater").pvalue),
            }
        peri = imc[(imc["Tissue_Structure"] == "TLA") & (imc["Location"] == "Peri")]["mean_organiser_resid"]
        intra = imc[(imc["Tissue_Structure"] == "TLA") & (imc["Location"] == "Intra")]["mean_organiser_resid"]
        if len(peri) and len(intra):
            imc_summary["Peri_vs_Intra_TLA_organiser_resid"] = {
                "n_Peri": int(len(peri)),
                "n_Intra": int(len(intra)),
                "mean_Peri": float(peri.mean()),
                "mean_Intra": float(intra.mean()),
                "delta_Peri_minus_Intra": float(peri.mean() - intra.mean()),
                "p_two_sided": float(mannwhitneyu(peri, intra, alternative="two-sided").pvalue),
            }

    pdac_summary = {}
    if not pdac.empty:
        v = pdac["delta_organiser_resid"].astype(float)
        pdac_summary = {
            "n_samples": int(len(v)),
            "mean_delta_organiser_resid": float(v.mean()),
            "median_delta_organiser_resid": float(v.median()),
            "n_pos_delta": int((v > 0).sum()),
            "n_p_lt_0_05": int((pdac["p_organiser_resid"] < 0.05).sum()),
        }

    report = {
        "status": "ok",
        "pdac_summary": pdac_summary,
        "imc_summary": imc_summary,
        "artifacts": {
            "pdac": str(OUT / "aim2_pdac_coda_crosscheck.csv"),
            "imc": str(OUT / "aim2_imc_roi_scores.csv"),
        },
    }
    (OUT / "aim2_crosscheck_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
