# -*- coding: utf-8 -*-
"""
TLS-BENCH Aim 3 consequence (single attempt):
Do panels that fail as spatial TLS callers still predict bulk survival / ICI response?

Primary: TCGA OS for 11-chemokine vs generic B-cell (and chemokine residual | B-cell).
Secondary: GSE91061 melanoma anti-PD1 pre-treatment response association.

Hard-stop interpretation rules are written into the JSON report.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
OUT = ROOT / "results" / "aim3_bulk_consequence"
RAW = ROOT / "data" / "raw" / "bulk_consequence"
OUT.mkdir(parents=True, exist_ok=True)
RAW.mkdir(parents=True, exist_ok=True)

ELEVEN = [
    "CCL2", "CCL4", "CCL5", "CCL8", "CCL18", "CCL19", "CCL21",
    "CXCL9", "CXCL10", "CXCL11", "CXCL13",
]
BCELL = ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CD22", "PAX5", "IGKC", "IGHM"]
# Focus cancer types with TLS literature / ICI relevance
FOCUS = ["SKCM", "LUAD", "KIRC", "BRCA", "STAD", "HNSC", "BLCA", "OV"]

# Xena returns numeric codes for "cancer type abbreviation"; map via GDC project IDs
# (verified against one sample per code; code 13 / LAML absent from this survival table).
CANCER_CODE_TO_ABBR = {
    0: "ACC", 1: "BLCA", 2: "BRCA", 3: "CESC", 4: "CHOL", 5: "COAD", 6: "DLBC",
    7: "ESCA", 8: "GBM", 9: "HNSC", 10: "KICH", 11: "KIRC", 12: "KIRP", 14: "LGG",
    15: "LIHC", 16: "LUAD", 17: "LUSC", 18: "MESO", 19: "OV", 20: "PAAD", 21: "PCPG",
    22: "PRAD", 23: "READ", 24: "SARC", 25: "SKCM", 26: "STAD", 27: "TGCT", 28: "THCA",
    29: "THYM", 30: "UCEC", 31: "UCS", 32: "UVM",
}


def normalize_cancer(series: pd.Series) -> pd.Series:
    """Map numeric Xena codes or TCGA-XXXX / XXXX strings to abbreviation."""
    out = []
    for v in series:
        if pd.isna(v):
            out.append(np.nan)
            continue
        if isinstance(v, (int, float, np.integer, np.floating)) and float(v) == int(v):
            out.append(CANCER_CODE_TO_ABBR.get(int(v), np.nan))
            continue
        s = str(v).strip()
        if s.isdigit():
            out.append(CANCER_CODE_TO_ABBR.get(int(s), np.nan))
        elif s.startswith("TCGA-") and len(s) >= 8:
            out.append(s.split("-")[1])
        else:
            out.append(s)
    return pd.Series(out, index=series.index)


def residualize(y, x):
    x = np.asarray(x, float).reshape(-1, 1)
    y = np.asarray(y, float)
    if np.allclose(np.nanstd(x), 0):
        return y - np.nanmean(y)
    mask = np.isfinite(y) & np.isfinite(x[:, 0])
    out = np.full_like(y, np.nan, dtype=float)
    out[mask] = y[mask] - LinearRegression().fit(x[mask], y[mask]).predict(x[mask])
    return out


def zscore_panel(expr: pd.DataFrame, genes: list[str]) -> pd.Series:
    present = [g for g in genes if g in expr.columns]
    if not present:
        raise RuntimeError(f"No genes found for panel among {genes[:3]}...")
    sub = expr[present].astype(float)
    z = (sub - sub.mean(axis=0)) / sub.std(axis=0).replace(0, 1)
    return z.mean(axis=1)


def fetch_tcga() -> pd.DataFrame:
    import xenaPython as xena

    host = "https://toil.xenahubs.net"
    ds = "tcga_RSEM_gene_tpm"
    genes = list(dict.fromkeys(ELEVEN + BCELL))
    print("Fetching TCGA samples...")
    samples = xena.dataset_samples(host, ds, None)
    print("n samples", len(samples))
    # chunk gene fetch
    print("Fetching gene matrix...")
    vals = xena.dataset_gene_probe_avg(host, ds, samples, genes)
    mat = {}
    for item in vals:
        mat[item["gene"]] = np.asarray(item["scores"][0], dtype=float)
    expr = pd.DataFrame(mat, index=samples)

    # phenotype / survival from pancan atlas hub
    pheno_host = "https://pancanatlas.xenahubs.net"
    surv_ds = "Survival_SupplementalTable_S1_20171025_xena_sp"
    probes = ["OS", "OS.time", "cancer type abbreviation"]
    print("Fetching survival table...")
    surv_samples = xena.dataset_samples(pheno_host, surv_ds, None)
    _pos, rows = xena.dataset_probe_values(pheno_host, surv_ds, surv_samples, probes)
    surv = pd.DataFrame({probes[i]: rows[i] for i in range(len(probes))}, index=surv_samples)
    surv["OS"] = pd.to_numeric(surv["OS"], errors="coerce")
    surv["OS.time"] = pd.to_numeric(surv["OS.time"], errors="coerce")
    surv = surv.rename(columns={"cancer type abbreviation": "cancer"})

    df = expr.join(surv, how="inner")
    # Prefer primary tumor aliquots (sample type 01)
    is_primary = df.index.to_series().astype(str).str.match(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01")
    if is_primary.sum() > 1000:
        df = df.loc[is_primary]
    df["cancer"] = normalize_cancer(df["cancer"])
    df = df.dropna(subset=["OS", "OS.time", "cancer"])
    df = df[df["OS.time"] > 0]
    print("Joined survival n=", len(df), "cancers", df["cancer"].nunique(), sorted(df["cancer"].unique())[:8], "...")
    return df


def load_or_fetch_tcga() -> pd.DataFrame:
    """Reuse cached join if present (avoids multi-GB Xena refetch)."""
    cache = OUT / "tcga_joined_raw_scores_input.csv"
    if cache.exists() and cache.stat().st_size > 1_000_000:
        print("Loading cached TCGA join:", cache)
        df = pd.read_csv(cache, index_col=0)
        df["OS"] = pd.to_numeric(df["OS"], errors="coerce")
        df["OS.time"] = pd.to_numeric(df["OS.time"], errors="coerce")
        df["cancer"] = normalize_cancer(df["cancer"])
        df = df.dropna(subset=["OS", "OS.time", "cancer"])
        df = df[df["OS.time"] > 0]
        print("Cached n=", len(df), "FOCUS n=", df["cancer"].isin(FOCUS).sum())
        return df
    return fetch_tcga()


def cox_one(df: pd.DataFrame, score_col: str, label: str, strata_col: str | None = "cancer") -> dict:
    cols = [score_col, "OS.time", "OS"] + ([strata_col] if strata_col else [])
    d = df[cols].dropna().copy()
    d[score_col] = StandardScaler().fit_transform(d[[score_col]])
    cph = CoxPHFitter()
    try:
        if strata_col and d[strata_col].nunique() > 1:
            cph.fit(
                d,
                duration_col="OS.time",
                event_col="OS",
                strata=strata_col,
                formula=score_col,
            )
        else:
            cph.fit(d[[score_col, "OS.time", "OS"]], duration_col="OS.time", event_col="OS")
        s = cph.summary.loc[score_col]
        return {
            "label": label,
            "n": int(len(d)),
            "n_events": int(d["OS"].sum()),
            "HR": float(np.exp(s["coef"])),
            "HR_low95": float(np.exp(s["coef"] - 1.96 * s["se(coef)"])),
            "HR_high95": float(np.exp(s["coef"] + 1.96 * s["se(coef)"])),
            "p": float(s["p"]),
            "concordance": float(cph.concordance_index_),
        }
    except Exception as e:
        return {"label": label, "error": str(e), "n": int(len(d))}


def tertile_logrank(df: pd.DataFrame, score_col: str) -> dict:
    d = df[[score_col, "OS.time", "OS"]].dropna().copy()
    q = d[score_col].quantile([1 / 3, 2 / 3])
    high = d[d[score_col] >= q.iloc[1]]
    low = d[d[score_col] <= q.iloc[0]]
    res = logrank_test(high["OS.time"], low["OS.time"], event_observed_A=high["OS"], event_observed_B=low["OS"])
    return {"n_high": int(len(high)), "n_low": int(len(low)), "logrank_p": float(res.p_value)}


def run_tcga(df: pd.DataFrame) -> dict:
    df = df.copy()
    df["score_11chem"] = zscore_panel(df, ELEVEN)
    df["score_bcell"] = zscore_panel(df, BCELL)
    df["score_11chem_resid_bcell"] = residualize(df["score_11chem"].values, df["score_bcell"].values)

    # pancan stratified by cancer
    rows = []
    rows.append(cox_one(df, "score_11chem", "11-chemokine (strata=cancer)"))
    rows.append(cox_one(df, "score_bcell", "generic B-cell (strata=cancer)"))
    rows.append(cox_one(df, "score_11chem_resid_bcell", "11-chemokine residual|B-cell (strata=cancer)"))

    # focus subset
    focus = df[df["cancer"].isin(FOCUS)].copy()
    rows.append(cox_one(focus, "score_11chem", "11-chemokine FOCUS (strata=cancer)"))
    rows.append(cox_one(focus, "score_bcell", "generic B-cell FOCUS (strata=cancer)"))
    rows.append(cox_one(focus, "score_11chem_resid_bcell", "11-chemokine residual|B-cell FOCUS"))

    # per-cancer for FOCUS
    per_cancer = []
    for ca, g in focus.groupby("cancer"):
        if g["OS"].sum() < 20 or len(g) < 40:
            continue
        for col, lab in [
            ("score_11chem", "11chem"),
            ("score_bcell", "bcell"),
            ("score_11chem_resid_bcell", "11chem_resid"),
        ]:
            r = cox_one(g, col, f"{ca}:{lab}", strata_col=None)
            r["cancer"] = ca
            per_cancer.append(r)

    out = {
        "pancan_and_focus": rows,
        "per_cancer_focus": per_cancer,
        "tertile_logrank_focus_11chem": tertile_logrank(focus, "score_11chem"),
        "tertile_logrank_focus_bcell": tertile_logrank(focus, "score_bcell"),
        "n_pancan": int(len(df)),
        "n_focus": int(len(focus)),
        "pearson_11chem_vs_bcell_focus": float(focus["score_11chem"].corr(focus["score_bcell"])),
    }
    pd.DataFrame(rows).to_csv(OUT / "tcga_cox_summary.csv", index=False)
    pd.DataFrame(per_cancer).to_csv(OUT / "tcga_cox_per_cancer.csv", index=False)
    focus[["score_11chem", "score_bcell", "score_11chem_resid_bcell", "OS", "OS.time", "cancer"]].to_csv(
        OUT / "tcga_focus_scores_survival.csv"
    )
    return out


def download_gse91061():
    import subprocess
    import shutil

    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz"
    dest = RAW / "GSE91061_fpkm.csv.gz"
    soft = RAW / "GSE91061_family.soft.gz"
    soft_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/soft/GSE91061_family.soft.gz"
    curl = shutil.which("curl") or r"C:\Windows\System32\curl.exe"
    if not dest.exists() or dest.stat().st_size < 1000:
        print("Downloading GSE91061 FPKM...")
        subprocess.run([curl, "-L", "--fail", "-o", str(dest), url], check=True)
    if not soft.exists() or soft.stat().st_size < 1000:
        print("Downloading GSE91061 SOFT...")
        subprocess.run([curl, "-L", "--fail", "-o", str(soft), soft_url], check=True)
    return dest, soft


def parse_gse91061_phenotype(soft_path: Path) -> pd.DataFrame:
    import gzip

    rows = []
    cur = {}
    with gzip.open(soft_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("^SAMPLE"):
                if cur.get("geo"):
                    rows.append(cur)
                cur = {"geo": line.split("=")[-1].strip()}
            elif line.startswith("!Sample_title"):
                cur["title"] = line.split("=", 1)[-1].strip()
            elif "response:" in line.lower() and line.startswith("!Sample_characteristics"):
                cur["response"] = line.split(":", 1)[-1].strip()
            elif "visit" in line.lower() and line.startswith("!Sample_characteristics"):
                cur["visit"] = line.split(":", 1)[-1].strip()
        if cur.get("geo"):
            rows.append(cur)
    ph = pd.DataFrame(rows)
    return ph


def entrez_to_symbol_map(entrez_ids: list[str]) -> dict:
    """Minimal map for required genes via mygene if available, else hardcoded Entrez."""
    # Hardcoded Entrez for our panels (stable)
    hard = {
        "6347": "CCL2", "6351": "CCL4", "6352": "CCL5", "6355": "CCL8", "6362": "CCL18",
        "6363": "CCL19", "6366": "CCL21", "4283": "CXCL9", "3627": "CXCL10", "6373": "CXCL11",
        "10563": "CXCL13", "931": "MS4A1", "973": "CD79A", "974": "CD79B", "930": "CD19",
        "55024": "BANK1", "933": "CD22", "5079": "PAX5", "3514": "IGKC", "3507": "IGHM",
    }
    return {e: hard[e] for e in entrez_ids if e in hard}


def run_ici_gse91061() -> dict:
    dest, soft = download_gse91061()
    ph = parse_gse91061_phenotype(soft)
    ph.to_csv(OUT / "gse91061_phenotype_parsed.csv", index=False)
    expr = pd.read_csv(dest, index_col=0)
    # rows are entrez
    expr.index = expr.index.astype(str)
    emap = entrez_to_symbol_map(list(expr.index.astype(str)))
    # build symbol matrix for needed genes
    wanted = ELEVEN + BCELL
    cols = {}
    for entrez, sym in emap.items():
        if sym in wanted and entrez in expr.index:
            cols[sym] = expr.loc[entrez].astype(float)
    mat = pd.DataFrame(cols)
    # samples as columns in GEO file typically — check orientation
    if mat.shape[0] < mat.shape[1]:
        # genes x samples currently if we stacked wrong
        pass
    # expr is genes x samples; mat columns are samples if we used loc rows... 
    # Actually cols[sym] = expr.loc[entrez] is a Series over samples → DataFrame columns=symbols, index=samples
    # Wait: DataFrame(cols) with Series values → columns=gene, index=sample. Good.
    scores = pd.DataFrame({
        "score_11chem": zscore_panel(mat, ELEVEN),
        "score_bcell": zscore_panel(mat, BCELL),
    })
    scores["score_11chem_resid_bcell"] = residualize(scores["score_11chem"].values, scores["score_bcell"].values)

    # Map phenotype: title often matches sample column names
    # FPKM columns look like Pt27_Pre_... 
    ph["key"] = ph["title"].astype(str)
    # keep Pre-treatment
    pre = ph[ph["visit"].astype(str).str.contains("Pre", case=False, na=False)].copy()
    # match sample columns
    sample_map = {}
    for c in scores.index:
        # try exact title match or startswith
        hit = pre[pre["key"] == c]
        if hit.empty:
            hit = pre[pre["key"].str.startswith(str(c).split("_")[0] + "_") & pre["key"].str.contains(str(c), regex=False)]
        if hit.empty:
            # fuzzy: column name contained in title or vice versa
            hit = pre[pre["key"].apply(lambda t: str(c) in str(t) or str(t) in str(c))]
        if len(hit) >= 1:
            sample_map[c] = hit.iloc[0].to_dict()

    merged = scores.copy()
    merged["response"] = [sample_map.get(i, {}).get("response") for i in merged.index]
    merged["visit"] = [sample_map.get(i, {}).get("visit") for i in merged.index]
    merged = merged.dropna(subset=["response"])
    # Pre only
    merged = merged[merged["visit"].astype(str).str.contains("Pre", case=False, na=False)]
    # binary: responder CR/PR/PRCR vs PD
    merged["responder"] = merged["response"].astype(str).str.upper().isin(["CR", "PR", "PRCR", "CRPR"])
    merged["progressor"] = merged["response"].astype(str).str.upper().eq("PD")
    use = merged[merged["responder"] | merged["progressor"]].copy()

    results = {"n_pre_matched": int(len(merged)), "n_R_vs_PD": int(len(use)), "response_counts": merged["response"].value_counts().to_dict()}
    for col, lab in [
        ("score_11chem", "11chem"),
        ("score_bcell", "bcell"),
        ("score_11chem_resid_bcell", "11chem_resid"),
    ]:
        r = use.loc[use["responder"], col]
        p = use.loc[use["progressor"], col]
        if len(r) >= 5 and len(p) >= 5:
            u, pv = mannwhitneyu(r, p, alternative="greater")  # higher score in responders?
            results[lab] = {
                "n_responder": int(len(r)),
                "n_PD": int(len(p)),
                "mean_responder": float(r.mean()),
                "mean_PD": float(p.mean()),
                "delta_R_minus_PD": float(r.mean() - p.mean()),
                "mannwhitney_p_greater_in_R": float(pv),
            }
    use.to_csv(OUT / "gse91061_pre_scores_response.csv")
    (OUT / "gse91061_response_association.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    return results


def interpret(tcga: dict, ici: dict) -> dict:
    """
    Hard-stop rules (single attempt):
    - Class-changing: 11-chemokine prognostic (strata Cox p<0.01) AND residual|B-cell still p<0.05
      → poor spatial TLS caller measures non-TLS (B-cell-independent) bulk biology.
    - B-cell-explained: 11-chemokine prognostic but residual NS → bulk signal largely B-cell-correlated.
    - Inconclusive: neither focus Cox p<0.01 for 11chem, or unstable/conflicting ICI — submit benchmark as stands.
    """
    def find(label_substr):
        for r in tcga["pancan_and_focus"]:
            if label_substr in r.get("label", "") and "error" not in r:
                return r
        return None

    chem_f = find("11-chemokine FOCUS")
    bcell_f = find("generic B-cell FOCUS")
    resid_f = find("11-chemokine residual|B-cell FOCUS")

    verdict = "inconclusive"
    rationale = []
    if chem_f and chem_f.get("p", 1) < 0.01:
        rationale.append(f"11-chemokine FOCUS Cox p={chem_f['p']:.2e}, HR={chem_f['HR']:.3f}")
        if resid_f and resid_f.get("p", 1) < 0.05:
            verdict = "class_changing_bcell_independent"
            rationale.append(f"residual|B-cell still p={resid_f['p']:.2e} — bulk signal not merely B-cell")
        elif resid_f and resid_f.get("p", 1) >= 0.05:
            verdict = "prognostic_but_bcell_explained"
            rationale.append(f"residual|B-cell p={resid_f.get('p')} — bulk chemokine prognosis largely B-cell-correlated")
        else:
            verdict = "prognostic_unadjusted_only"
    else:
        rationale.append("11-chemokine FOCUS did not meet p<0.01 prognostic threshold")
        if chem_f:
            rationale.append(f"observed p={chem_f.get('p')}, HR={chem_f.get('HR')}")

    # ICI supportive note (not alone class-changing)
    ici_note = None
    if "11chem" in ici:
        ici_note = ici["11chem"]
        rationale.append(
            f"ICI GSE91061 pre-Rx 11chem delta R-PD={ici_note.get('delta_R_minus_PD')} p={ici_note.get('mannwhitney_p_greater_in_R')}"
        )

    recommendation = {
        "class_changing_bcell_independent": (
            "Lead with: chemokine TLS signatures predict bulk survival independent of B-cell programmes "
            "despite failing spatial TLS-vs-INFL detection — field scores measure non-TLS biology."
        ),
        "prognostic_but_bcell_explained": (
            "Add as secondary claim: bulk chemokine prognosis is largely collinear with B-cell programmes, "
            "consistent with spatial underperformance vs B-cell. Benchmark remains the carrier."
        ),
        "prognostic_unadjusted_only": (
            "Report unadjusted bulk association cautiously; do not claim class change. Submit benchmark."
        ),
        "inconclusive": (
            "Hard stop: bulk consequence inconclusive. Submit the spatial benchmark paper as it stands."
        ),
    }[verdict]

    return {
        "verdict": verdict,
        "rationale": rationale,
        "recommendation": recommendation,
        "tcga_focus_key": {"chem": chem_f, "bcell": bcell_f, "resid": resid_f},
        "ici_11chem": ici_note,
    }


def main():
    warnings.filterwarnings("ignore")
    print("=== TCGA ===")
    tcga_df = load_or_fetch_tcga()
    # Persist with string cancer abbreviations for auditability
    tcga_df.to_csv(OUT / "tcga_joined_raw_scores_input.csv")
    tcga = run_tcga(tcga_df)
    (OUT / "tcga_report.json").write_text(json.dumps(tcga, indent=2), encoding="utf-8")
    print(json.dumps(tcga["pancan_and_focus"], indent=2))

    print("=== ICI GSE91061 ===")
    try:
        ici = run_ici_gse91061()
        print(json.dumps(ici, indent=2))
    except Exception as e:
        ici = {"error": str(e)}
        print("ICI failed:", e)
        (OUT / "gse91061_response_association.json").write_text(json.dumps(ici, indent=2), encoding="utf-8")

    decision = interpret(tcga, ici if isinstance(ici, dict) else {})
    (OUT / "AIM3_CONSEQUENCE_DECISION.json").write_text(json.dumps(decision, indent=2), encoding="utf-8")
    print("DECISION", json.dumps(decision, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
