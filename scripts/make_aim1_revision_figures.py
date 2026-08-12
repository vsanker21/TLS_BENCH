# -*- coding: utf-8 -*-
"""Nature-standard Aim 1 revision figures."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
RES = ROOT / "results" / "aim1_revision"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="ticks", context="paper")
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 10,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 200,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

LABELS = {
    "meylan_tls_rcc": "Meylan RCC",
    "pdac_tls_maturation_core": "PDAC maturation",
    "nine_gene_tls": "9-gene TLS",
    "eleven_chemokine_measurable": "11-chemokine (Visium-measurable)",
    "twelve_chemokine_tls": "12-chemokine (nominal)",
    "generic_bcell": "Generic B-cell",
    "organiser_fibroblast": "Organiser fibroblast",
    "organiser_fibroblast__resid_bcell": "Organiser | B-cell residual",
    "meylan_tls_rcc__resid_bcell": "Meylan | B-cell residual",
    "pdac_tls_maturation_core__resid_bcell": "PDAC mat. | B-cell residual",
    "trafficking_lec_hev": "LEC/HEV trafficking",
    "generic_lymphocyte_aggregate": "Lymphocyte aggregate",
}
ORDER = [
    "meylan_tls_rcc",
    "pdac_tls_maturation_core",
    "nine_gene_tls",
    "eleven_chemokine_measurable",
]


def save(fig, name):
    fig.savefig(FIG / f"{name}.png")
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)


def fig1_dual_cohort_leaderboard():
    vis = pd.read_csv(RES / "aim1_visium_leaderboard.csv")
    pdac = pd.read_csv(RES / "aim1_pdac_coda_leaderboard.csv")
    vis = vis[vis["signature"].isin(ORDER)].set_index("signature").loc[ORDER].reset_index()
    pdac = pdac[pdac["signature"].isin(ORDER)].set_index("signature").loc[ORDER].reset_index()

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
    for ax, df, title in [
        (axes[0], vis, "a  Expert Visium (kidney+lung, n=8)"),
        (axes[1], pdac, "b  PDAC CODA replication (n=12)"),
    ]:
        y = np.arange(len(df))
        colors = ["#2F5D8A" if v == "cautionary" else "#9B2C2C" if v == "signature_failure" else "#1B6B4A" for v in df["verdict"]]
        se = df["jackknife_se"] if "jackknife_se" in df.columns else None
        ax.barh(y, df["mean_delta_pr"], xerr=se, color=colors, height=0.65, ecolor="#222", capsize=2)
        ax.axvline(0, color="#222", lw=0.7)
        ax.axvline(0.05, color="#1B6B4A", ls="--", lw=0.9)
        ax.axvline(-0.02, color="#9B2C2C", ls="--", lw=0.9)
        ax.set_yticks(y)
        ax.set_yticklabels([LABELS[s] for s in df["signature"]])
        ax.invert_yaxis()
        ax.set_xlabel("Mean Δ PR-AUC vs generic B-cell")
        ax.set_title(title, loc="left", fontweight="bold")
    fig.suptitle("Published TLS signatures do not outperform a generic B-cell programme", fontsize=11, fontweight="bold", y=1.02)
    save(fig, "Fig1_dual_cohort_leaderboard")


def fig2_prevalence_and_auroc():
    prev = pd.read_csv(RES / "aim1_tls_infl_prevalence.csv")
    vis = pd.read_csv(RES / "aim1_visium_per_slide_full.csv")
    sub = vis[vis["signature"] == "eleven_chemokine_measurable"].copy()

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    # prevalence
    ax = axes[0]
    colors = ["#6B4C2A" if o == "kidney" else "#2F5D8A" for o in prev["organ"]]
    ax.bar(prev["sample"], prev["tls_prevalence"], color=colors)
    ax.axhline(0.5, color="#666", ls="--", lw=0.8)
    ax.set_ylabel("TLS prevalence among TLS+INFL")
    ax.set_title("a  Class prevalence (TLS vs INFL)", loc="left", fontweight="bold")
    ax.set_ylim(0, 1)
    ax.tick_params(axis="x", rotation=45)

    # delta PR vs delta AUROC
    ax = axes[1]
    for sig, marker in [("eleven_chemokine_measurable", "o"), ("meylan_tls_rcc", "s"), ("pdac_tls_maturation_core", "^")]:
        g = vis[vis["signature"] == sig]
        ax.scatter(g["delta_pr_auc_vs_bcell"], g["delta_auroc_vs_bcell"], s=35, label=LABELS[sig], alpha=0.85)
    ax.axhline(0, color="#222", lw=0.6)
    ax.axvline(0, color="#222", lw=0.6)
    ax.set_xlabel("Δ PR-AUC vs B-cell")
    ax.set_ylabel("Δ AUROC vs B-cell")
    ax.set_title("b  Prevalence-robust concordance", loc="left", fontweight="bold")
    ax.legend(frameon=False, loc="best")
    save(fig, "Fig2_prevalence_and_auroc")


def fig3_division_of_labour():
    det = pd.read_csv(RES / "aim1_visium_leaderboard.csv")
    stg = pd.read_csv(RES / "aim1_maturity_staging_summary.csv")

    # Detection: PR-AUC absolute for B-cell vs 11-chemokine / Meylan on TLS vs INFL
    vis = pd.read_csv(RES / "aim1_visium_per_slide_full.csv")
    det_plot = []
    for sig in ["generic_bcell_ref", "meylan_tls_rcc", "eleven_chemokine_measurable"]:
        if sig == "generic_bcell_ref":
            g = vis[vis["signature"] == "meylan_tls_rcc"]  # same slides
            for _, r in g.iterrows():
                det_plot.append({"task": "Detection\n(TLS vs INFL)", "programme": "Generic B-cell", "metric": r["pr_auc_bcell"], "sample": r["sample"]})
        else:
            g = vis[vis["signature"] == sig]
            for _, r in g.iterrows():
                det_plot.append({"task": "Detection\n(TLS vs INFL)", "programme": LABELS[sig], "metric": r["pr_auc"], "sample": r["sample"]})

    # Staging AUROC
    for prog in ["generic_bcell", "organiser_fibroblast", "meylan_tls_rcc", "pdac_tls_maturation_core"]:
        g = stg[stg["programme"] == prog].iloc[0]
        # need per-slide for strip — reload
    mat = pd.read_csv(RES / "aim1_maturity_staging_per_slide.csv")
    for prog in ["generic_bcell", "organiser_fibroblast", "meylan_tls_rcc"]:
        for _, r in mat[mat["programme"] == prog].iterrows():
            det_plot.append({"task": "Staging\n(mature vs early)", "programme": LABELS[prog], "metric": r["auroc_mature_vs_early"], "sample": r["sample"]})

    long = pd.DataFrame(det_plot)
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    order_prog = ["Generic B-cell", "Meylan RCC", "11-chemokine (Visium-measurable)", "Organiser fibroblast"]
    long["programme"] = pd.Categorical(long["programme"], categories=order_prog, ordered=True)
    sns.boxplot(data=long, x="task", y="metric", hue="programme", ax=ax,
                palette=["#B0B0B0", "#2F5D8A", "#9B2C2C", "#1B6B4A"], fliersize=0, width=0.7)
    sns.stripplot(data=long, x="task", y="metric", hue="programme", ax=ax, dodge=True,
                  palette=["#222"] * 4, size=2.5, alpha=0.45, legend=False)
    ax.axhline(0.5, color="#888", ls="--", lw=0.8)
    ax.set_ylabel("PR-AUC (detection) or AUROC (staging)")
    ax.set_xlabel("")
    ax.set_title("Division of labour: B-cell programmes detect TLS; structured programmes stage them", fontweight="bold")
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[:4], labels[:4], frameon=False, ncol=2, loc="lower left")
    ax.set_ylim(0.2, 1.05)
    save(fig, "Fig3_division_of_labour")


def fig4_organ_stratification():
    organ = pd.read_csv(RES / "aim1_organ_stratified_delta.csv")
    focus = organ[organ["signature"].isin(ORDER)].copy()
    focus["label"] = focus["signature"].map(LABELS)
    fig, ax = plt.subplots(figsize=(5.8, 3.4))
    sigs = ORDER
    x = np.arange(len(sigs))
    w = 0.35
    kid = focus[focus["organ"] == "kidney"].set_index("signature").loc[sigs]
    lung = focus[focus["organ"] == "lung"].set_index("signature").loc[sigs]
    ax.bar(x - w / 2, kid["mean_delta_pr"], w, label="Kidney (n=3)", color="#6B4C2A")
    ax.bar(x + w / 2, lung["mean_delta_pr"], w, label="Lung (n=5)", color="#2F5D8A")
    ax.axhline(0, color="#222", lw=0.7)
    ax.axhline(0.05, color="#1B6B4A", ls="--", lw=0.8)
    ax.axhline(-0.02, color="#9B2C2C", ls="--", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS[s] for s in sigs], rotation=20, ha="right")
    ax.set_ylabel("Mean Δ PR-AUC vs B-cell")
    ax.set_title("Organ stratification: Meylan advantage is not kidney-restricted", fontweight="bold")
    ax.legend(frameon=False)
    save(fig, "Fig4_organ_stratification")


def fig5_bulk_concordance():
    df = pd.read_csv(RES / "bulk_tcga_11_vs_12_scores.csv")
    # subsample for plotting clarity
    if len(df) > 1500:
        df = df.sample(1500, random_state=0)
    fig, ax = plt.subplots(figsize=(3.6, 3.6))
    ax.scatter(df["score_12"], df["score_11"], s=6, alpha=0.25, c="#2F5D8A", linewidths=0)
    lims = [min(df["score_12"].min(), df["score_11"].min()), max(df["score_12"].max(), df["score_11"].max())]
    ax.plot(lims, lims, color="#9B2C2C", lw=1)
    meta = pd.read_json(RES / "bulk_11_vs_12_concordance.json", typ="series")
    ax.set_xlabel("12-chemokine score (TCGA bulk)")
    ax.set_ylabel("11-gene measurable score (no CCL3)")
    ax.set_title(f"Bulk concordance\nPearson r = {meta['pearson_r_11_vs_12']:.3f}", fontweight="bold")
    save(fig, "Fig5_bulk_11_vs_12_concordance")


def fig6_replication_forest():
    """Forest-style Δ PR for eleven-chemokine and Meylan across cohorts."""
    rows = []
    for cohort, path in [("Expert Visium", "aim1_visium_leaderboard.csv"), ("PDAC CODA", "aim1_pdac_coda_leaderboard.csv")]:
        df = pd.read_csv(RES / path)
        for sig in ["meylan_tls_rcc", "eleven_chemokine_measurable"]:
            r = df[df["signature"] == sig].iloc[0]
            rows.append({"cohort": cohort, "signature": LABELS[sig], "mean": r["mean_delta_pr"],
                         "se": r.get("jackknife_se", np.nan), "verdict": r["verdict"]})
    f = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(5.5, 2.8))
    y = np.arange(len(f))
    ax.errorbar(f["mean"], y, xerr=f["se"].fillna(0), fmt="o", color="#222", ecolor="#222", capsize=3)
    ax.axvline(0, color="#222", lw=0.7)
    ax.axvline(0.05, color="#1B6B4A", ls="--", lw=0.8)
    ax.axvline(-0.02, color="#9B2C2C", ls="--", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{c} · {s}" for c, s in zip(f["cohort"], f["signature"])])
    ax.set_xlabel("Mean Δ PR-AUC vs generic B-cell")
    ax.set_title("Cross-annotation replication of key contrasts", fontweight="bold")
    save(fig, "Fig6_cross_cohort_forest")


def main():
    fig1_dual_cohort_leaderboard()
    fig2_prevalence_and_auroc()
    fig3_division_of_labour()
    fig4_organ_stratification()
    fig5_bulk_concordance()
    fig6_replication_forest()
    print("Figures:", sorted(p.name for p in FIG.glob("Fig*")))


if __name__ == "__main__":
    main()
