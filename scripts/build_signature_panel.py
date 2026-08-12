# -*- coding: utf-8 -*-
"""Curated TLS / control signature gene sets for Gate 0 and Aim 1."""
from __future__ import annotations

import json
from pathlib import Path

OUT = Path(r"f:\Tumor Microenvironment\TLS_BENCH\data\raw\signatures\tls_signature_panel.json")

# Gene symbols as commonly used in human Visium / bulk resources.
# Sources are literature-standard panels used for benchmarking (not rediscovery).
SIGNATURES = {
    "meylan_tls_rcc": {
        "description": "TLS programme used in Meylan et al. RCC TLS literature (core lymphoid / chemokine organisers).",
        "genes": [
            "CCR7", "SELL", "TCF7", "LTB", "CXCL13", "CXCR5", "MS4A1", "CD19",
            "CD79A", "CD79B", "CR2", "FCER2", "AICDA", "BCL6", "CD3D", "CD3E",
            "CD4", "CD8A", "IL7R", "CCL19", "CCL21", "CXCL9", "CXCL10", "CXCL11",
        ],
        "role": "candidate_tls",
    },
    "twelve_chemokine_tls": {
        "description": "Widely used 12-chemokine TLS panel (Coppola / Messina lineage).",
        "genes": [
            "CCL2", "CCL3", "CCL4", "CCL5", "CCL8", "CCL18", "CCL19", "CCL21",
            "CXCL9", "CXCL10", "CXCL11", "CXCL13",
        ],
        "role": "candidate_tls",
    },
    "nine_gene_tls": {
        "description": "Compact 9-gene TLS panel commonly used in bulk/spatial studies.",
        "genes": [
            "CD79B", "CD1D", "CCR6", "LAT", "SKAP1", "CETP", "EIF1AY", "RBP5", "PTGDS",
        ],
        "role": "candidate_tls",
    },
    "pdac_tls_maturation_core": {
        "description": "Core maturation-linked TLS genes emphasized in PDAC spatial TLS atlases (organiser + GC programmes).",
        "genes": [
            "CXCL13", "CCL19", "CCL21", "LTB", "MS4A1", "CD79A", "CR2", "AICDA",
            "BCL6", "CXCR5", "PDCD1", "ICOS", "CD3D", "CD3E", "IL7R", "CCR7",
        ],
        "role": "candidate_tls",
    },
    "trafficking_lec_hev": {
        "description": "Lymphatic / HEV-like trafficking programme (Aim 2 hypothesis genes).",
        "genes": ["CCL21", "CCL19", "ACKR1", "CHST4", "SELE", "PROX1", "PDPN", "LYVE1", "FLT4"],
        "role": "mechanistic",
    },
    "organiser_fibroblast": {
        "description": "Follicular organiser fibroblast programme (Aim 2 hypothesis genes).",
        "genes": ["CXCL13", "LTB", "PDPN", "CCL19", "IL7", "VCAM1", "ICAM1"],
        "role": "mechanistic",
    },
    "generic_bcell": {
        "description": "Negative-control generic B-cell score.",
        "genes": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CD22", "PAX5", "IGKC", "IGHM"],
        "role": "negative_control",
    },
    "generic_lymphocyte_aggregate": {
        "description": "Negative-control generic lymphocyte aggregate score.",
        "genes": ["CD3D", "CD3E", "CD2", "LCK", "TRAC", "MS4A1", "CD79A", "NKG7", "GZMA"],
        "role": "negative_control",
    },
}

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(SIGNATURES, indent=2), encoding="utf-8")
print("wrote", OUT)
for k, v in SIGNATURES.items():
    print(k, len(v["genes"]), v["role"])
