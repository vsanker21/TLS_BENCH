#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Mint a Zenodo DOI for TLS_BENCH from the local release tree (excludes large data/)."""
from __future__ import annotations

import json
import os
import sys
import zipfile
from pathlib import Path

import requests

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
WORKSPACE = Path(r"f:\Tumor Microenvironment")
OUT = ROOT / "docs" / "zenodo_deposit_receipt.json"
BUNDLE = ROOT / "docs" / "_zenodo_upload_bundle.zip"
API = "https://zenodo.org/api"


def load_token() -> str:
    t = os.environ.get("ZENODO_TOKEN", "").strip()
    if t:
        return t
    for p in [
        WORKSPACE / "Zenodo Tumor Microenvironment.txt",
        ROOT / "docs" / "zenodo_token.txt",
    ]:
        if p.exists():
            return p.read_text(encoding="utf-8").strip().splitlines()[0].strip()
    raise SystemExit("No Zenodo token found")


def build_bundle() -> Path:
    if BUNDLE.exists():
        BUNDLE.unlink()
    include_roots = [
        ROOT / "scripts",
        ROOT / "docs",
        ROOT / "results",
        ROOT / "data" / "raw" / "signatures",
        ROOT / "logs",
    ]
    include_files = [
        ROOT / "README.md",
        ROOT / "LICENSE",
        ROOT / "CITATION.cff",
        ROOT / ".zenodo.json",
        ROOT / ".gitignore",
        ROOT / "DATA_INVENTORY.md",
        ROOT / "TLS_BENCH_Aim1_Nature_Draft_Revised.docx",
        ROOT / "TLS_BENCH_Aim1_Results_Methods_Draft.docx",
    ]
    skip_names = {"_zenodo_upload_bundle.zip", "osf_token.txt", "zenodo_token.txt"}
    with zipfile.ZipFile(BUNDLE, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for f in include_files:
            if f.exists() and f.name not in skip_names:
                zf.write(f, arcname=f"TLS_BENCH/{f.name}")
        for base in include_roots:
            if not base.exists():
                continue
            for path in base.rglob("*"):
                if not path.is_file():
                    continue
                if path.name in skip_names:
                    continue
                if path.suffix.lower() in {".token"}:
                    continue
                # keep zip lean
                if path.stat().st_size > 80_000_000:
                    continue
                arc = path.relative_to(ROOT).as_posix()
                zf.write(path, arcname=f"TLS_BENCH/{arc}")
    print("bundle_bytes", BUNDLE.stat().st_size)
    return BUNDLE


def metadata() -> dict:
    meta_path = ROOT / ".zenodo.json"
    raw = json.loads(meta_path.read_text(encoding="utf-8"))
    # Zenodo deposit metadata schema
    return {
        "metadata": {
            "title": raw["title"],
            "upload_type": raw.get("upload_type", "software"),
            "description": raw["description"],
            "creators": raw.get("creators", [{"name": "TN Omics"}]),
            "access_right": raw.get("access_right", "open"),
            "license": raw.get("license", "mit"),
            "keywords": raw.get("keywords", []),
            "related_identifiers": [
                {
                    "identifier": "https://github.com/vsanker21/TLS_BENCH/releases/tag/v1.0.0-benchmark",
                    "relation": "isIdenticalTo",
                    "resource_type": "software",
                    "scheme": "url",
                },
                {
                    "identifier": "10.5281/zenodo.14620362",
                    "relation": "isSupplementTo",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
                {
                    "identifier": "10.5281/zenodo.13764100",
                    "relation": "references",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
            ],
            "version": "1.0.0-benchmark",
        }
    }


def main():
    token = load_token()
    params = {"access_token": token}
    # sanity
    r = requests.get(f"{API}/deposit/depositions", params={**params, "size": 1}, timeout=60)
    if r.status_code == 401:
        raise SystemExit("Zenodo token rejected (401). Check the key file.")
    r.raise_for_status()

    bundle = build_bundle()
    print("Creating deposition...")
    r = requests.post(f"{API}/deposit/depositions", params=params, json={}, timeout=60)
    r.raise_for_status()
    dep = r.json()
    dep_id = dep["id"]
    bucket = dep["links"]["bucket"]
    print("deposition_id", dep_id)

    print("Uploading bundle...")
    with bundle.open("rb") as fh:
        ur = requests.put(
            f"{bucket}/TLS_BENCH_v1.0.0-benchmark.zip",
            params=params,
            data=fh,
            timeout=600,
        )
    ur.raise_for_status()

    print("Writing metadata...")
    mr = requests.put(
        f"{API}/deposit/depositions/{dep_id}",
        params=params,
        data=json.dumps(metadata()),
        headers={"Content-Type": "application/json"},
        timeout=60,
    )
    if mr.status_code >= 400:
        print(mr.text[:2000])
        mr.raise_for_status()

    print("Publishing...")
    pr = requests.post(
        f"{API}/deposit/depositions/{dep_id}/actions/publish",
        params=params,
        timeout=120,
    )
    if pr.status_code >= 400:
        print(pr.text[:2000])
        pr.raise_for_status()
    pub = pr.json()
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    doi_url = pub.get("doi_url") or (f"https://doi.org/{doi}" if doi else None)
    receipt = {
        "deposition_id": dep_id,
        "doi": doi,
        "doi_url": doi_url,
        "record_html": pub.get("links", {}).get("html"),
        "conceptrecid": pub.get("conceptrecid"),
        "conceptdoi": pub.get("conceptdoi"),
        "version": "1.0.0-benchmark",
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
