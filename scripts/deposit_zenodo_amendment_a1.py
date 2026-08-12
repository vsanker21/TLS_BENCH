# -*- coding: utf-8 -*-
"""Mint Zenodo DOI for OSF Amendment A1 document + extension analysis outputs (timestamped)."""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import requests

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
WORKSPACE = Path(r"f:\Tumor Microenvironment")
TOKEN = (WORKSPACE / "Zenodo Tumor Microenvironment.txt").read_text(encoding="utf-8").strip().splitlines()[0].strip()
API = "https://zenodo.org/api"
BUNDLE = ROOT / "docs" / "_zenodo_amendment_a1_bundle.zip"
OUT = ROOT / "docs" / "zenodo_amendment_a1_receipt.json"


def main():
    if BUNDLE.exists():
        BUNDLE.unlink()
    files = [
        ROOT / "docs" / "OSF_AMENDMENT_A1.md",
        ROOT / "docs" / "osf_deposit_receipt.json",
    ]
    with zipfile.ZipFile(BUNDLE, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in files:
            if f.exists():
                zf.write(f, arcname=f.name)
        res = ROOT / "results" / "aim_extension_a1"
        if res.exists():
            for p in res.rglob("*"):
                if p.is_file() and p.stat().st_size < 50_000_000:
                    zf.write(p, arcname=str(p.relative_to(ROOT)).replace("\\", "/"))
        for script in [
            "a1_resolution_limit.py",
            "a1_synthetic_spots.py",
            "a1_method_benchmark.py",
            "a1_calibrated_caller.py",
            "deposit_osf_amendment_a1.py",
        ]:
            p = ROOT / "scripts" / script
            if p.exists():
                zf.write(p, arcname=f"scripts/{script}")

    params = {"access_token": TOKEN}
    r = requests.post(f"{API}/deposit/depositions", params=params, json={}, timeout=60)
    r.raise_for_status()
    dep = r.json()
    dep_id = dep["id"]
    bucket = dep["links"]["bucket"]
    with BUNDLE.open("rb") as fh:
        requests.put(
            f"{bucket}/TLS_BENCH_Amendment_A1.zip",
            params=params,
            data=fh,
            timeout=600,
        ).raise_for_status()

    meta = {
        "metadata": {
            "title": "TLS-BENCH Amendment A1: resolution, synthetic spots, method benchmark, calibrated caller (plan + outputs)",
            "upload_type": "publication",
            "publication_type": "other",
            "description": (
                "Open amendment to OSF methods lock https://osf.io/qpkbf (DOI 10.17605/OSF.IO/QPKBF). "
                "Aim 1 thresholds unchanged. Declares and deposits extension analyses A1.1–A1.4. "
                "Project files also on https://osf.io/gmqut/. "
                "This Zenodo record timestamps the amendment text and analysis artifacts."
            ),
            "creators": [{"name": "Sanker, Vivek", "affiliation": "Stanford University"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": ["TLS", "Visium", "preregistration amendment", "spatial transcriptomics"],
            "related_identifiers": [
                {
                    "identifier": "10.17605/OSF.IO/QPKBF",
                    "relation": "isSupplementTo",
                    "resource_type": "publication",
                    "scheme": "doi",
                },
                {
                    "identifier": "10.5281/zenodo.21906810",
                    "relation": "isSupplementTo",
                    "resource_type": "software",
                    "scheme": "doi",
                },
                {
                    "identifier": "https://osf.io/gmqut/",
                    "relation": "isDocumentedBy",
                    "resource_type": "other",
                    "scheme": "url",
                },
            ],
        }
    }
    requests.put(
        f"{API}/deposit/depositions/{dep_id}",
        params=params,
        data=json.dumps(meta),
        headers={"Content-Type": "application/json"},
        timeout=60,
    ).raise_for_status()
    pub = requests.post(f"{API}/deposit/depositions/{dep_id}/actions/publish", params=params, timeout=120)
    pub.raise_for_status()
    body = pub.json()
    receipt = {
        "doi": body.get("doi"),
        "doi_url": body.get("doi_url"),
        "record_html": body.get("links", {}).get("html"),
        "deposition_id": dep_id,
        "parent_osf": "https://osf.io/qpkbf",
        "osf_project": "https://osf.io/gmqut/",
        "osf_registration_initiated": "https://osf.io/hz9jm/",
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
