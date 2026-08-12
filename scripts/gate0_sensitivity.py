# -*- coding: utf-8 -*-
"""Gate0 sensitivity: multiple TLS signatures vs generic B-cell on TLS-vs-INFL."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
from sklearn.metrics import average_precision_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gate0_smoke_test import gene_mean_z, normalize_labels, pick_label_column

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
SIG = json.loads((ROOT / "data/raw/signatures/tls_signature_panel.json").read_text(encoding="utf-8"))
H5 = ROOT / "data/processed/zenodo_14620362"
OUT = ROOT / "results/gate0/gate0_signature_sensitivity.json"

SIG_NAMES = [
    "twelve_chemokine_tls",
    "meylan_tls_rcc",
    "nine_gene_tls",
    "pdac_tls_maturation_core",
]


def main() -> int:
    rows = []
    for path in sorted(H5.rglob("*.h5ad")):
        adata = ad.read_h5ad(path)
        labels = normalize_labels(adata.obs[pick_label_column(adata.obs)].astype(str))
        mask = labels.isin(["TLS", "INFL"])
        y = (labels[mask] == "TLS").astype(int).values
        if y.sum() == 0 or (1 - y).sum() == 0:
            continue
        b = gene_mean_z(adata, SIG["generic_bcell"]["genes"])[mask.values]
        pr_b = float(average_precision_score(y, b))
        for name in SIG_NAMES:
            s = gene_mean_z(adata, SIG[name]["genes"])[mask.values]
            pr = float(average_precision_score(y, s))
            rows.append(
                {
                    "sample": path.stem,
                    "sig": name,
                    "pr_auc": pr,
                    "pr_auc_bcell": pr_b,
                    "delta": pr - pr_b,
                }
            )

    df = pd.DataFrame(rows)
    summary = (
        df.groupby("sig")["delta"]
        .agg(["mean", "median", "min", "max"])
        .round(6)
        .to_dict(orient="index")
    )
    report = {
        "primary_task": "TLS vs INFL PR-AUC delta (signature - generic_bcell)",
        "summary_by_signature": summary,
        "rows": rows,
        "interpretation": (
            "If mean delta < -0.02 across candidate TLS signatures, "
            "Gate0 signature-failure headline is robust to signature choice."
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print("Wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
