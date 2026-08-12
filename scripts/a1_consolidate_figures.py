# -*- coding: utf-8 -*-
"""Consolidate Amendment A1 figures into a 2x2 submission panel."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from PIL import Image

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
A1 = ROOT / "results" / "aim_extension_a1"
OUT = A1 / "figures"
OUT.mkdir(parents=True, exist_ok=True)

PANELS = [
    (A1 / "resolution_limit" / "Fig_A1_resolution_limit.png", "A. Region size vs AUROC"),
    (A1 / "synthetic_spots" / "Fig_A1_synthetic_purity.png", "B. Synthetic TLS purity"),
    (A1 / "method_benchmark" / "Fig_A1_method_leaderboard.png", "C. Method-class leaderboard"),
    (A1 / "calibrated_caller" / "Fig_A1_calibration.png", "D. Caller calibration"),
]


def main():
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))
    for ax, (path, title) in zip(axes.ravel(), PANELS):
        ax.axis("off")
        if path.exists():
            img = Image.open(path)
            ax.imshow(img)
            ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
        else:
            ax.text(0.5, 0.5, f"Missing\n{path.name}", ha="center", va="center")
            ax.set_title(title, loc="left", fontsize=11)
    fig.suptitle(
        "Figure A1–A4. Amendment A1: composition-limited spatial TLS calling",
        fontsize=13,
        y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT / "Fig_A1_consolidated_panels.png", dpi=220)
    fig.savefig(OUT / "Fig_A1_consolidated_panels.pdf")
    plt.close(fig)
    # also copy individuals with stable names
    mapping = {
        "FigA1_resolution.png": PANELS[0][0],
        "FigA2_synthetic.png": PANELS[1][0],
        "FigA3_methods.png": PANELS[2][0],
        "FigA4_calibration.png": PANELS[3][0],
    }
    for dest, src in mapping.items():
        if src.exists():
            Image.open(src).save(OUT / dest)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
