# -*- coding: utf-8 -*-
"""Generate Aim 1 publication figures for TLS-BENCH."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
RES = ROOT / "results" / "aim1"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Journal-leaning style: avoid purple/glow defaults
sns.set_theme(style="whitegrid", context="talk")
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)

LABELS = {
    "meylan_tls_rcc": "Meylan RCC",
    "pdac_tls_maturation_core": "PDAC maturation",
    "nine_gene_tls": "9-gene TLS",
    "twelve_chemokine_tls": "12-chemokine",
}
ORDER = ["meylan_tls_rcc", "pdac_tls_maturation_core", "nine_gene_tls", "twelve_chemokine_tls"]
COLORS = {
    "clear_advantage": "#1B6B4A",
    "cautionary": "#C47B2C",
    "signature_failure": "#9B2C2C",
}


def fig1_leaderboard():
    jack = pd.read_csv(RES / "aim1_leaderboard_mean_z.csv")
    jack["label"] = jack["signature"].map(LABELS)
    jack = jack.set_index("signature").loc[ORDER].reset_index()

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    y = np.arange(len(jack))
    colors = [COLORS.get(v, "#444444") for v in jack["verdict"]]
    ax.barh(y, jack["mean_delta_pr_auc_vs_bcell"], xerr=jack["jackknife_se"], color=colors, alpha=0.9, ecolor="#222222", capsize=3)
    ax.axvline(0.05, color="#1B6B4A", ls="--", lw=1.2, label="Clear advantage (+0.05)")
    ax.axvline(-0.02, color="#9B2C2C", ls="--", lw=1.2, label="Failure (−0.02)")
    ax.axvline(0, color="#222222", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(jack["label"])
    ax.invert_yaxis()
    ax.set_xlabel("Mean Δ PR-AUC vs generic B-cell (TLS vs INFL)")
    ax.set_title("Aim 1 primary leaderboard (mean_z scorer)")
    ax.legend(loc="lower right", fontsize=9, frameon=False)
    fig.savefig(FIG / "Fig1_aim1_leaderboard_mean_z.png")
    fig.savefig(FIG / "Fig1_aim1_leaderboard_mean_z.pdf")
    plt.close(fig)


def fig2_per_slide_heatmap():
    df = pd.read_csv(RES / "aim1_per_slide_metrics.csv")
    sub = df[(df["task"] == "tls_vs_infl") & (df["scorer"] == "mean_z")].copy()
    mat = sub.pivot(index="signature", columns="sample", values="delta_pr_auc_vs_bcell")
    mat = mat.loc[ORDER]
    mat.index = [LABELS[i] for i in mat.index]
    # order samples KC then LC
    cols = sorted(mat.columns, key=lambda s: (0 if s.startswith("KC") else 1, s))
    mat = mat[cols]

    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    sns.heatmap(
        mat,
        ax=ax,
        cmap="RdBu_r",
        center=0,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 8},
        linewidths=0.4,
        linecolor="white",
        cbar_kws={"label": "Δ PR-AUC vs B-cell"},
    )
    ax.set_title("Per-slide Δ PR-AUC (TLS vs INFL; mean_z)")
    ax.set_xlabel("")
    ax.set_ylabel("")
    # mark flagged
    for tick_label in ax.get_xticklabels():
        if tick_label.get_text() in {"KC2", "LC4"}:
            tick_label.set_fontweight("bold")
            tick_label.set_color("#9B2C2C")
    fig.savefig(FIG / "Fig2_aim1_per_slide_delta_heatmap.png")
    fig.savefig(FIG / "Fig2_aim1_per_slide_delta_heatmap.pdf")
    plt.close(fig)


def fig3_scorer_concordance():
    df = pd.read_csv(RES / "aim1_per_slide_metrics.csv")
    sub = df[df["task"] == "tls_vs_infl"].copy()
    wide = sub.pivot_table(index=["sample", "signature"], columns="scorer", values="delta_pr_auc_vs_bcell").reset_index()
    wide["label"] = wide["signature"].map(LABELS)

    fig, ax = plt.subplots(figsize=(5.5, 5.2))
    palette = {
        "Meylan RCC": "#2F5D8A",
        "PDAC maturation": "#3D7A5A",
        "9-gene TLS": "#C47B2C",
        "12-chemokine": "#9B2C2C",
    }
    for lab, g in wide.groupby("label"):
        ax.scatter(g["mean_z"], g["rank_mean"], s=55, alpha=0.85, label=lab, c=palette.get(lab, "#444"))
    lims = [
        min(wide["mean_z"].min(), wide["rank_mean"].min()) - 0.05,
        max(wide["mean_z"].max(), wide["rank_mean"].max()) + 0.05,
    ]
    ax.plot(lims, lims, color="#888888", ls="--", lw=1)
    ax.axhline(0, color="#222", lw=0.6)
    ax.axvline(0, color="#222", lw=0.6)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("Δ PR-AUC (mean_z)")
    ax.set_ylabel("Δ PR-AUC (rank_mean)")
    ax.set_title("Scorer concordance across slides")
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(FIG / "Fig3_aim1_scorer_concordance.png")
    fig.savefig(FIG / "Fig3_aim1_scorer_concordance.pdf")
    plt.close(fig)


def fig4_absolute_prauc():
    df = pd.read_csv(RES / "aim1_per_slide_metrics.csv")
    sub = df[(df["task"] == "tls_vs_infl") & (df["scorer"] == "mean_z")].copy()
    # long form: signature vs bcell
    rows = []
    for _, r in sub.iterrows():
        rows.append({"sample": r["sample"], "panel": LABELS[r["signature"]], "PR-AUC": r["pr_auc"], "type": "TLS signature"})
        rows.append({"sample": r["sample"], "panel": LABELS[r["signature"]], "PR-AUC": r["pr_auc_bcell"], "type": "Generic B-cell"})
    long = pd.DataFrame(rows)
    long["panel"] = pd.Categorical(long["panel"], categories=[LABELS[s] for s in ORDER], ordered=True)

    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    sns.boxplot(
        data=long,
        x="panel",
        y="PR-AUC",
        hue="type",
        ax=ax,
        palette={"TLS signature": "#2F5D8A", "Generic B-cell": "#B0B0B0"},
        fliersize=3,
    )
    sns.stripplot(
        data=long,
        x="panel",
        y="PR-AUC",
        hue="type",
        ax=ax,
        dodge=True,
        palette={"TLS signature": "#1A1A1A", "Generic B-cell": "#1A1A1A"},
        size=3,
        alpha=0.35,
        legend=False,
    )
    ax.set_xlabel("")
    ax.set_ylabel("PR-AUC (TLS vs INFL)")
    ax.set_title("Absolute discrimination vs B-cell control")
    ax.legend(title="", frameon=False, loc="lower left")
    ax.set_ylim(0.2, 1.05)
    fig.savefig(FIG / "Fig4_aim1_absolute_prauc_box.png")
    fig.savefig(FIG / "Fig4_aim1_absolute_prauc_box.pdf")
    plt.close(fig)


def fig5_spatial_block():
    df = pd.read_csv(RES / "aim1_per_slide_metrics.csv")
    sub = df[(df["task"] == "tls_vs_infl") & (df["scorer"] == "mean_z")].copy()
    g = (
        sub.groupby("signature", as_index=False)
        .agg(
            mean_slide=("delta_pr_auc_vs_bcell", "mean"),
            mean_block=("delta_block_pr_auc_vs_bcell", "mean"),
        )
        .set_index("signature")
        .loc[ORDER]
        .reset_index()
    )
    g["label"] = g["signature"].map(LABELS)

    fig, ax = plt.subplots(figsize=(6.2, 4.5))
    ax.scatter(g["mean_slide"], g["mean_block"], s=90, c=["#2F5D8A", "#3D7A5A", "#C47B2C", "#9B2C2C"])
    for _, r in g.iterrows():
        ax.annotate(r["label"], (r["mean_slide"], r["mean_block"]), textcoords="offset points", xytext=(6, 4), fontsize=9)
    lim0 = min(g["mean_slide"].min(), g["mean_block"].min()) - 0.02
    lim1 = max(g["mean_slide"].max(), g["mean_block"].max()) + 0.02
    ax.plot([lim0, lim1], [lim0, lim1], ls="--", color="#888")
    ax.axhline(0, color="#222", lw=0.6)
    ax.axvline(0, color="#222", lw=0.6)
    ax.set_xlabel("Slide-level mean Δ PR-AUC")
    ax.set_ylabel("Spatial-block mean Δ PR-AUC")
    ax.set_title("Spatial integrity check (4×4 grid)")
    fig.savefig(FIG / "Fig5_aim1_spatial_block_concordance.png")
    fig.savefig(FIG / "Fig5_aim1_spatial_block_concordance.pdf")
    plt.close(fig)


def main():
    fig1_leaderboard()
    fig2_per_slide_heatmap()
    fig3_scorer_concordance()
    fig4_absolute_prauc()
    fig5_spatial_block()
    manifest = sorted(p.name for p in FIG.glob("Fig*"))
    (FIG / "figure_manifest.txt").write_text("\n".join(manifest) + "\n", encoding="utf-8")
    print("Wrote figures:", *manifest, sep="\n  ")


if __name__ == "__main__":
    main()
