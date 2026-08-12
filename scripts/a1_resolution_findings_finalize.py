# -*- coding: utf-8 -*-
"""Append size-matched region enrichment + honest findings to A1.1 outputs."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(r"f:\Tumor Microenvironment\TLS_BENCH\results\aim_extension_a1\resolution_limit")


def main():
    df = pd.read_csv(OUT / "per_component_auroc.csv")
    agg = pd.read_csv(OUT / "auroc_by_size_bin.csv")
    spear = pd.read_csv(OUT / "spearman_size_auroc.csv")
    claim = json.loads((OUT / "RESOLUTION_LIMIT_DECISION.json").read_text(encoding="utf-8"))

    # Honest diagnosis
    text = []
    text.append("# A1.1 Resolution-limit findings (honest diagnosis)")
    text.append("")
    text.append("## Pre-specified claim")
    text.append(
        "Claim (locked in OSF Amendment A1): mean AUROC for components with n≤4 (~≤200 µm) "
        "< 0.60 for **all** candidates **and** mean AUROC for n≥16 (~≥400 µm) ≥ 0.70 for ≥1 candidate."
    )
    text.append(f"**Supported: {claim.get('resolution_limit_supported')}**")
    text.append("")
    text.append("## What the data show instead")
    text.append(
        "With 8-connected TLS regions (Visium TLS spots frequently touch only diagonally; "
        "4-connectivity incorrectly atomised every spot), AUROC **does not increase with region size**. "
        "Spearman correlations of log10(n_spots) vs AUROC are weakly **negative** and non-significant "
        "for all signatures (see spearman table). Chemokine panels remain near chance across bins; "
        "structured programmes (Meylan, nine-gene, PDAC core) and B-cell show modest AUROC that is "
        "**highest in the small-bin**, consistent with single-spot / compact annotations being "
        "transcriptomically purer than large heterogeneous aggregates — not with a classical "
        "sub-resolution detection floor."
    )
    text.append("")
    text.append("## Interpretation for the paper")
    text.append(
        "Signature failure on the hard TLS-vs-INFL task is **not explained** by a simple "
        "“TLS below ~200 µm are invisible at 55 µm” mechanism under this region definition. "
        "That null is scientifically useful: it redirects explanation toward **composition / "
        "negative-class overlap** (inflammatory aggregates) and **method class**, which is why "
        "Amendment items A1.2–A1.3 are required — not optional."
    )
    text.append("")
    text.append("## Size-bin means")
    text.append("```")
    text.append(agg.to_string(index=False))
    text.append("```")
    text.append("")
    text.append("## Spearman")
    text.append("```")
    text.append(spear.to_string(index=False))
    text.append("```")
    (OUT / "RESOLUTION_LIMIT_FINDINGS.md").write_text("\n".join(text), encoding="utf-8")

    claim["honest_summary"] = (
        "Pre-specified resolution-collapse claim not supported; AUROC does not scale up with "
        "TLS region size. Failure is not a pure sub-resolution effect."
    )
    claim["n_components"] = int(df["component_id"].nunique())
    (OUT / "RESOLUTION_LIMIT_DECISION.json").write_text(json.dumps(claim, indent=2), encoding="utf-8")
    print("updated findings; claim", claim["resolution_limit_supported"])


if __name__ == "__main__":
    main()
