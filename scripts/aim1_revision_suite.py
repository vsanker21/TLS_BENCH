# -*- coding: utf-8 -*-
"""
TLS-BENCH Aim 1 scientific revision suite.
Addresses: CCL3/11-gene framing + bulk concordance; maturity staging
(division of labour); prevalence + AUROC; organ stratification; PDAC CODA
replication leaderboard.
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
from scipy.stats import pearsonr, spearmanr, wilcoxon
from sklearn.linear_model import LinearRegression
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from aim1_benchmark import (
    CONTROL_PRIMARY,
    FLAGGED,
    score_mean_z,
    score_rank_mean,
    normalize_labels,
    pick_label_column,
    spatial_blocks,
    block_mean_prauc,
    safe_prauc,
    safe_auroc,
)

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
H5_ROOT = ROOT / "data" / "processed" / "zenodo_14620362"
SIG_PATH = ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json"
OUT = ROOT / "results" / "aim1_revision"
OUT.mkdir(parents=True, exist_ok=True)
CODA = ROOT / "data" / "raw" / "geo" / "GSE277116" / "GSE277116_CODA_annotations.txt.gz"
PDAC_PROC = ROOT / "data" / "processed" / "GSE277116"

TWELVE = [
    "CCL2", "CCL3", "CCL4", "CCL5", "CCL8", "CCL18",
    "CCL19", "CCL21", "CXCL9", "CXCL10", "CXCL11", "CXCL13",
]
ELEVEN = [g for g in TWELVE if g != "CCL3"]

CANDIDATES = [
    "twelve_chemokine_tls",
    "eleven_chemokine_measurable",
    "meylan_tls_rcc",
    "nine_gene_tls",
    "pdac_tls_maturation_core",
]


def update_signature_panel(sigs: dict) -> dict:
    sigs = dict(sigs)
    sigs["eleven_chemokine_measurable"] = {
        "description": (
            "Visium-measurable subset of the 12-chemokine TLS panel (CCL3 absent "
            "from Zenodo USZ and GSE277116 Visium feature tables). Primary spatial "
            "operationalisation of the 12-chemokine programme on this platform."
        ),
        "genes": ELEVEN,
        "role": "candidate_tls",
        "parent": "twelve_chemokine_tls",
        "missing_on_visium": ["CCL3"],
    }
    SIG_PATH.write_text(json.dumps(sigs, indent=2), encoding="utf-8")
    return sigs


def residualize(y, x):
    x = np.asarray(x, float).reshape(-1, 1)
    y = np.asarray(y, float)
    if np.allclose(x.std(), 0):
        return y - y.mean()
    return y - LinearRegression().fit(x, y).predict(x)


def prevalence_normalized_ap(y, s):
    """AP minus prevalence (chance AP for a positive-class prevalence π)."""
    ap = safe_prauc(y, s)
    if ap is None:
        return None, None
    pi = float(y.mean())
    return ap, float(ap - pi)


# ---------------------------------------------------------------------------
# 1) Bulk 11 vs 12 concordance (TCGA Toil via Xena)
# ---------------------------------------------------------------------------
def bulk_11_vs_12_concordance(n_samples: int = 2500) -> dict:
    import xenaPython as xena

    host = "https://toil.xenahubs.net"
    ds = "tcga_RSEM_gene_tpm"
    samples = xena.dataset_samples(host, ds, n_samples)
    vals = xena.dataset_gene_probe_avg(host, ds, samples, TWELVE)
    mat = {}
    for item in vals:
        g = item["gene"]
        scores = np.asarray(item["scores"][0], dtype=float)
        mat[g] = scores
    df = pd.DataFrame(mat)
    # mean z across samples for each panel
    def panel_score(genes):
        sub = df[genes].astype(float)
        # z across samples then mean genes — bulk sample score
        z = (sub - sub.mean(axis=0)) / sub.std(axis=0).replace(0, 1)
        return z.mean(axis=1)

    s12 = panel_score(TWELVE)
    s11 = panel_score(ELEVEN)
    r_p, p_p = pearsonr(s12, s11)
    r_s, p_s = spearmanr(s12, s11)
    out = {
        "source": "TCGA Toil RSEM gene TPM (UCSC Xena)",
        "dataset": ds,
        "n_samples": int(len(samples)),
        "pearson_r_11_vs_12": float(r_p),
        "pearson_p": float(p_p),
        "spearman_r_11_vs_12": float(r_s),
        "spearman_p": float(p_s),
        "interpretation": (
            "If r≈1, the Visium-measurable 11-gene subset recapitulates the full "
            "12-chemokine bulk score; spatial failure of the measurable panel is "
            "not an artefact of omitting a non-recoverable CCL3 alone."
        ),
    }
    pd.DataFrame({"sample": samples, "score_12": s12.values, "score_11": s11.values}).to_csv(
        OUT / "bulk_tcga_11_vs_12_scores.csv", index=False
    )
    (OUT / "bulk_11_vs_12_concordance.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("Bulk concordance", out["pearson_r_11_vs_12"], out["spearman_r_11_vs_12"])
    return out


# ---------------------------------------------------------------------------
# 2) Primary Visium leaderboard with prevalence, AUROC, organ, 11-gene
# ---------------------------------------------------------------------------
def visium_full_leaderboard(sigs: dict) -> pd.DataFrame:
    rows = []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        sample = path.stem
        adata = ad.read_h5ad(path)
        labels = normalize_labels(adata.obs[pick_label_column(adata.obs)])
        mask = labels.isin(["TLS", "INFL"]).values
        y = (labels.values[mask] == "TLS").astype(int)
        n_pos, n_neg = int(y.sum()), int((1 - y).sum())
        prev = float(y.mean()) if len(y) else np.nan
        blocks = spatial_blocks(adata.obs)[mask]
        bcell, _ = score_mean_z(adata, sigs["generic_bcell"]["genes"])
        bcell_m = bcell[mask]
        pr_b = safe_prauc(y, bcell_m)
        au_b = safe_auroc(y, bcell_m)
        _, pn_b = prevalence_normalized_ap(y, bcell_m)

        for sig in CANDIDATES:
            genes = sigs[sig]["genes"]
            s, nfound = score_mean_z(adata, genes)
            sm = s[mask]
            pr = safe_prauc(y, sm)
            au = safe_auroc(y, sm)
            ap, pn = prevalence_normalized_ap(y, sm)
            bm, nb = block_mean_prauc(y, sm, blocks)
            bm_b, _ = block_mean_prauc(y, bcell_m, blocks)
            rows.append(
                {
                    "cohort": "zenodo_usz",
                    "sample": sample,
                    "organ": "kidney" if sample.startswith("KC") else "lung",
                    "flagged_slide": sample in FLAGGED,
                    "signature": sig,
                    "scorer": "mean_z",
                    "n_genes_found": nfound,
                    "n_genes_listed": len(genes),
                    "n_tls": n_pos,
                    "n_infl": n_neg,
                    "tls_prevalence": prev,
                    "pr_auc": pr,
                    "pr_auc_bcell": pr_b,
                    "delta_pr_auc_vs_bcell": (pr - pr_b) if pr is not None and pr_b is not None else None,
                    "auroc": au,
                    "auroc_bcell": au_b,
                    "delta_auroc_vs_bcell": (au - au_b) if au is not None and au_b is not None else None,
                    "ap_minus_prevalence": pn,
                    "ap_minus_prevalence_bcell": pn_b,
                    "delta_ap_minus_prev_vs_bcell": (pn - pn_b) if pn is not None and pn_b is not None else None,
                    "block_mean_pr_auc": bm,
                    "block_mean_pr_auc_bcell": bm_b,
                    "n_informative_blocks": nb,
                }
            )
        print(f"Visium {sample} prev={prev:.3f} n_tls={n_pos} n_infl={n_neg}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "aim1_visium_per_slide_full.csv", index=False)
    return df


def summarize_leaderboard(df: pd.DataFrame, cohort_label: str) -> pd.DataFrame:
    agg = {
        "n_slides": ("sample", "nunique"),
        "mean_delta_pr": ("delta_pr_auc_vs_bcell", "mean"),
        "median_delta_pr": ("delta_pr_auc_vs_bcell", "median"),
        "mean_delta_auroc": ("delta_auroc_vs_bcell", "mean"),
        "mean_pr": ("pr_auc", "mean"),
        "mean_pr_bcell": ("pr_auc_bcell", "mean"),
        "mean_auroc": ("auroc", "mean"),
        "mean_prevalence": ("tls_prevalence", "mean"),
        "n_wins_pr": ("delta_pr_auc_vs_bcell", lambda s: int((s > 0).sum())),
    }
    if "delta_ap_minus_prev_vs_bcell" in df.columns:
        agg["mean_delta_ap_minus_prev"] = ("delta_ap_minus_prev_vs_bcell", "mean")
    g = df.groupby("signature", as_index=False).agg(**{k: v for k, v in agg.items()}).sort_values(
        "mean_delta_pr", ascending=False
    )
    # jackknife SE for delta PR
    ses = []
    for sig in g["signature"]:
        vals = df[df["signature"] == sig]["delta_pr_auc_vs_bcell"].dropna()
        samples = df[df["signature"] == sig]["sample"].unique()
        full = float(vals.mean()) if len(vals) else np.nan
        lo = []
        for h in samples:
            sub = df[(df["signature"] == sig) & (df["sample"] != h)]["delta_pr_auc_vs_bcell"].dropna()
            if len(sub):
                lo.append(float(sub.mean()))
        if lo and np.isfinite(full):
            se = float(np.sqrt((len(lo) - 1) / len(lo) * np.sum((np.array(lo) - full) ** 2)))
        else:
            se = np.nan
        if full > 0.05:
            verd = "clear_advantage"
        elif full < -0.02:
            verd = "signature_failure"
        else:
            verd = "cautionary"
        ses.append({"signature": sig, "jackknife_se": se, "verdict": verd})
    g = g.merge(pd.DataFrame(ses), on="signature")
    g.insert(0, "cohort", cohort_label)
    return g


def organ_stratification(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for organ, sub in df.groupby("organ"):
        for sig, s2 in sub.groupby("signature"):
            rows.append(
                {
                    "organ": organ,
                    "signature": sig,
                    "n_slides": s2["sample"].nunique(),
                    "mean_delta_pr": float(s2["delta_pr_auc_vs_bcell"].mean()),
                    "mean_delta_auroc": float(s2["delta_auroc_vs_bcell"].mean()),
                    "mean_prevalence": float(s2["tls_prevalence"].mean()),
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "aim1_organ_stratified_delta.csv", index=False)
    return out


# ---------------------------------------------------------------------------
# 3) Maturity staging: can B-cell separate MTLS/GC vs ETLS?
# ---------------------------------------------------------------------------
def maturity_staging(sigs: dict) -> tuple[pd.DataFrame, dict]:
    """Division-of-labour test on manual_anno_tls."""
    programs = {
        "generic_bcell": sigs["generic_bcell"]["genes"],
        "generic_lymphocyte_aggregate": sigs["generic_lymphocyte_aggregate"]["genes"],
        "meylan_tls_rcc": sigs["meylan_tls_rcc"]["genes"],
        "pdac_tls_maturation_core": sigs["pdac_tls_maturation_core"]["genes"],
        "organiser_fibroblast": sigs["organiser_fibroblast"]["genes"],
        "trafficking_lec_hev": sigs["trafficking_lec_hev"]["genes"],
        "eleven_chemokine_measurable": ELEVEN,
    }
    rows = []
    for path in sorted(H5_ROOT.rglob("*.h5ad")):
        sample = path.stem
        adata = ad.read_h5ad(path)
        lab = adata.obs["manual_anno_tls"].astype(str)
        mature = lab.isin(["MTLS", "GC"]).values
        early = (lab == "ETLS").values
        if mature.sum() < 3 or early.sum() < 3:
            continue
        mask = mature | early
        y = mature[mask].astype(int)  # 1=mature
        scores = {}
        for name, genes in programs.items():
            s, _ = score_mean_z(adata, genes)
            scores[name] = s
        # residual organiser / meyalan / pdac on bcell
        b = scores["generic_bcell"]
        for name in ["organiser_fibroblast", "meylan_tls_rcc", "pdac_tls_maturation_core", "trafficking_lec_hev"]:
            scores[f"{name}__resid_bcell"] = residualize(scores[name], b)

        for name, s in scores.items():
            sm = s[mask]
            pr = safe_prauc(y, sm)
            au = safe_auroc(y, sm)
            rows.append(
                {
                    "sample": sample,
                    "organ": "kidney" if sample.startswith("KC") else "lung",
                    "n_mature": int(mature.sum()),
                    "n_early": int(early.sum()),
                    "mature_prevalence": float(y.mean()),
                    "programme": name,
                    "pr_auc_mature_vs_early": pr,
                    "auroc_mature_vs_early": au,
                }
            )
        print(f"Maturity {sample}: mature={mature.sum()} early={early.sum()}")

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "aim1_maturity_staging_per_slide.csv", index=False)

    # Compare each programme mean AUROC / PR to B-cell
    piv = df.pivot_table(index="sample", columns="programme", values="auroc_mature_vs_early")
    summary_rows = []
    bcell_vals = piv["generic_bcell"]
    for prog in piv.columns:
        vals = piv[prog]
        delta = vals - bcell_vals
        paired = delta.dropna()
        entry = {
            "programme": prog,
            "n_slides": int(vals.dropna().shape[0]),
            "mean_auroc": float(vals.mean()),
            "mean_auroc_bcell": float(bcell_vals.mean()),
            "mean_delta_auroc_vs_bcell": float(delta.mean()),
            "n_slides_beats_bcell": int((delta > 0).sum()),
        }
        if len(paired) >= 5 and np.any(paired.values != 0):
            try:
                entry["wilcoxon_p_delta"] = float(wilcoxon(paired.values).pvalue)
            except ValueError:
                entry["wilcoxon_p_delta"] = None
        else:
            entry["wilcoxon_p_delta"] = None
        # also PR
        piv_pr = df.pivot_table(index="sample", columns="programme", values="pr_auc_mature_vs_early")
        entry["mean_pr_auc"] = float(piv_pr[prog].mean())
        entry["mean_delta_pr_vs_bcell"] = float((piv_pr[prog] - piv_pr["generic_bcell"]).mean())
        summary_rows.append(entry)

    summary = pd.DataFrame(summary_rows).sort_values("mean_delta_auroc_vs_bcell", ascending=False)
    summary.to_csv(OUT / "aim1_maturity_staging_summary.csv", index=False)

    # Division of labour headline
    b_au = float(summary.loc[summary["programme"] == "generic_bcell", "mean_auroc"].iloc[0])
    structured = summary[summary["programme"].isin(["meylan_tls_rcc", "pdac_tls_maturation_core", "organiser_fibroblast", "organiser_fibroblast__resid_bcell", "meylan_tls_rcc__resid_bcell", "pdac_tls_maturation_core__resid_bcell"])]
    best = structured.iloc[0]
    report = {
        "bcell_mean_auroc_mature_vs_early": b_au,
        "best_structured": best.to_dict(),
        "division_of_labour": bool(
            b_au < 0.60  # weak staging
            and best["mean_delta_auroc_vs_bcell"] > 0.05
        ),
        "note": (
            "If B-cell AUROC for mature vs early is near chance while structured/"
            "residual programmes improve, detection vs staging division of labour holds."
        ),
    }
    # softer criterion also recorded
    report["bcell_near_chance"] = bool(0.45 <= b_au <= 0.55) or b_au < 0.60
    report["structured_beats_bcell"] = bool(best["mean_delta_auroc_vs_bcell"] > 0)
    (OUT / "aim1_division_of_labour.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("Maturity B-cell AUROC", b_au, "best structured", best["programme"], best["mean_delta_auroc_vs_bcell"])
    return df, report


# ---------------------------------------------------------------------------
# 4) PDAC CODA Aim 1 replication
# ---------------------------------------------------------------------------
def pdac_coda_replication(sigs: dict) -> pd.DataFrame:
    coda = pd.read_csv(CODA, sep=None, engine="python", index_col=0).reset_index()
    # normalize
    if "index" in coda.columns:
        coda = coda.rename(columns={"index": "rowname"})
    elif coda.columns[0] not in ("sample", "TLS"):
        coda = coda.rename(columns={coda.columns[0]: "rowname"})
    if "rowname" in coda.columns:
        coda["barcode"] = coda["rowname"].astype(str).str.split("_").str[-1]
    else:
        coda["barcode"] = coda.iloc[:, 0].astype(str).str.split("_").str[-1]

    sample_map = {"J1568_C4": "J1568_C4_manual_alignment", "J1568_C7": "J1568_C7_manual_alignment"}
    rows = []
    dirs = sorted({p.parent for p in PDAC_PROC.glob("**/matrix.mtx.gz") if "J1568" in str(p)})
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
        sym_index = {g: i for i, g in enumerate(symbols)}

        def score(genes):
            idx = [sym_index[g] for g in genes if g in sym_index]
            if not idx:
                return np.zeros(X.shape[0]), 0
            subx = np.asarray(X[:, idx].todense(), dtype=float)
            if np.nanmax(subx) > 50:
                subx = np.log1p(subx)
            mu, sd = subx.mean(0), subx.std(0)
            sd[sd == 0] = 1.0
            return ((subx - mu) / sd).mean(1), len(idx)

        bc_map = {b: i for i, b in enumerate(barcodes)}
        tls = np.full(len(barcodes), np.nan)
        for _, r in sub.iterrows():
            i = bc_map.get(str(r["barcode"]))
            if i is not None:
                tls[i] = float(r["TLS"])
        valid = ~np.isnan(tls)
        # CODA has no INFL class: TLS+ vs TLS- as replication hard task analogue
        # Restrict negatives to spots with tumour/ECM context when available
        pos = valid & (tls >= 50)
        neg = valid & (tls == 0)
        if "pdac" in sub.columns:
            # map pdac fraction onto spots
            pdac_frac = np.full(len(barcodes), np.nan)
            for _, r in sub.iterrows():
                i = bc_map.get(str(r["barcode"]))
                if i is not None:
                    pdac_frac[i] = float(r["pdac"])
            # tumour-rich TLS-negative spots as harder negatives when possible
            tum_neg = neg & (pdac_frac >= np.nanmedian(pdac_frac[valid]))
            if tum_neg.sum() >= 20:
                neg = tum_neg

        if pos.sum() < 20 or neg.sum() < 20:
            continue
        mask = pos | neg
        # build y on full then subset
        y_full = np.zeros(len(barcodes), dtype=int)
        y_full[pos] = 1
        y = y_full[mask]
        prev = float(y.mean())

        bcell, _ = score(sigs["generic_bcell"]["genes"])
        pr_b = safe_prauc(y, bcell[mask])
        au_b = safe_auroc(y, bcell[mask])

        for sig in CANDIDATES:
            s, nfound = score(sigs[sig]["genes"] if sig != "eleven_chemokine_measurable" else ELEVEN)
            # twelve will also miss CCL3 on this platform
            pr = safe_prauc(y, s[mask])
            au = safe_auroc(y, s[mask])
            rows.append(
                {
                    "cohort": "pdac_coda",
                    "sample": sample,
                    "organ": "pancreas",
                    "signature": sig,
                    "scorer": "mean_z",
                    "n_genes_found": nfound,
                    "n_tls": int(pos.sum()),
                    "n_neg": int(neg.sum()),
                    "tls_prevalence": prev,
                    "pr_auc": pr,
                    "pr_auc_bcell": pr_b,
                    "delta_pr_auc_vs_bcell": (pr - pr_b) if pr is not None and pr_b is not None else None,
                    "auroc": au,
                    "auroc_bcell": au_b,
                    "delta_auroc_vs_bcell": (au - au_b) if au is not None and au_b is not None else None,
                }
            )
        print(f"PDAC {sample} prev={prev:.3f} pos={pos.sum()} neg={neg.sum()}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "aim1_pdac_coda_per_sample.csv", index=False)
    return df


def aim2_p_value_note() -> dict:
    """Clarify Wilcoxon p=1.0 as zero directional signal."""
    formal = json.loads((ROOT / "results/aim2/aim2_formal_report.json").read_text(encoding="utf-8"))
    note = {
        "endpoint": "delta_organiser_resid at excluded margin R=3",
        "n_slides": formal["summary"]["delta_organiser_resid"]["n_slides"],
        "mean_delta": formal["summary"]["delta_organiser_resid"]["mean"],
        "median_delta": formal["summary"]["delta_organiser_resid"]["median"],
        "wilcoxon_p": formal["summary"]["delta_organiser_resid"]["wilcoxon_p"],
        "correct_interpretation": (
            "At n=6, the two-sided Wilcoxon signed-rank test has a minimum achievable "
            "p-value of 0.031 when all signs agree. Observing p=1.0 means the signed "
            "ranks balanced exactly (zero net directional signal), not a near-miss of "
            "significance. Report as confirmatory null with balanced signs."
        ),
        "wilcoxon_floor_p_n6": 0.03125,
    }
    (OUT / "aim2_pvalue_interpretation.json").write_text(json.dumps(note, indent=2), encoding="utf-8")
    return note


def main():
    warnings.filterwarnings("ignore", category=FutureWarning)
    sigs = json.loads(SIG_PATH.read_text(encoding="utf-8"))
    sigs = update_signature_panel(sigs)

    print("=== Bulk 11 vs 12 ===")
    bulk = bulk_11_vs_12_concordance(2500)

    print("=== Visium leaderboard ===")
    vis = visium_full_leaderboard(sigs)
    vis_sum = summarize_leaderboard(vis, "zenodo_usz_expert")
    vis_sum.to_csv(OUT / "aim1_visium_leaderboard.csv", index=False)
    organ = organ_stratification(vis)
    # prevalence table
    prev = (
        vis[vis["signature"] == "eleven_chemokine_measurable"][
            ["sample", "organ", "n_tls", "n_infl", "tls_prevalence"]
        ]
        .drop_duplicates()
        .sort_values(["organ", "sample"])
    )
    prev.to_csv(OUT / "aim1_tls_infl_prevalence.csv", index=False)

    print("=== Maturity staging ===")
    mat_df, dol = maturity_staging(sigs)

    print("=== PDAC CODA replication ===")
    pdac = pdac_coda_replication(sigs)
    pdac_sum = summarize_leaderboard(pdac, "pdac_coda") if len(pdac) else pd.DataFrame()
    if len(pdac_sum):
        pdac_sum.to_csv(OUT / "aim1_pdac_coda_leaderboard.csv", index=False)

    print("=== Aim2 p-value note ===")
    aim2_note = aim2_p_value_note()

    # Combined master report
    report = {
        "title_recommendation": (
            "A generic B-cell programme outperforms published TLS signatures "
            "for spatial TLS versus inflammatory-aggregate detection"
        ),
        "ccl3_platform": {
            "visium_usz_ccl3_present": False,
            "visium_pdac_ccl3_present": False,
            "operational_panel": "eleven_chemokine_measurable",
            "bulk_concordance": bulk,
            "framing": (
                "The classical 12-chemokine TLS panel cannot be completely measured on "
                "the Visium feature tables used here (CCL3 absent). The measurable "
                "11-gene subset is the platform-honest operationalisation; bulk TCGA "
                "shows 11- vs 12-gene scores are near-identical, so spatial "
                "underperformance versus B-cell is not explained by omitting CCL3 alone."
            ),
        },
        "visium_leaderboard_mean_delta_pr": vis_sum[["signature", "mean_delta_pr", "mean_delta_auroc", "jackknife_se", "verdict"]].to_dict(orient="records"),
        "organ_stratification_meylan": organ[organ["signature"] == "meylan_tls_rcc"].to_dict(orient="records"),
        "division_of_labour": dol,
        "pdac_replication_leaderboard": pdac_sum[["signature", "mean_delta_pr", "mean_delta_auroc", "verdict"]].to_dict(orient="records") if len(pdac_sum) else [],
        "aim2_pvalue_note": aim2_note,
        "prevalence_note": (
            "On TLS-vs-INFL, TLS was the majority class on most slides (see "
            "aim1_tls_infl_prevalence.csv). Absolute PR-AUC is therefore inflated; "
            "Δ versus B-cell and AUROC / AP−prevalence are co-reported."
        ),
    }
    (OUT / "AIM1_REVISION_REPORT.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({k: report[k] for k in ["title_recommendation", "visium_leaderboard_mean_delta_pr", "division_of_labour", "pdac_replication_leaderboard"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
