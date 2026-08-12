#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Deposit OSF methods-lock package via OSF API.

Requires env OSF_TOKEN (https://osf.io/settings/tokens — scopes: osf.full_write)
or a one-line file docs/osf_token.txt (gitignored pattern *.token / osf_token.txt).

Creates project TLS-BENCH (if needed), uploads registration files, prints public URL.
Full OSF Preregistration freeze is completed in the OSF UI (API creates the project + files).
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import requests

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
OUT = ROOT / "docs" / "osf_deposit_receipt.json"
API = "https://api.osf.io/v2"


def token() -> str:
    t = os.environ.get("OSF_TOKEN", "").strip()
    if not t:
        for p in [
            Path(r"f:\Tumor Microenvironment") / "OSF Tumor Microenvironment.txt",
            ROOT / "docs" / "osf_token.txt",
            ROOT / "osf_token.txt",
        ]:
            if p.exists():
                t = p.read_text(encoding="utf-8").strip().splitlines()[0].strip()
                break
    if not t:
        raise SystemExit(
            "Set OSF_TOKEN or place token in "
            "'F:\\Tumor Microenvironment\\OSF Tumor Microenvironment.txt'."
        )
    return t


def headers(tok: str) -> dict:
    return {"Authorization": f"Bearer {tok}", "Content-Type": "application/vnd.api+json"}


def find_or_create_project(tok: str, title: str) -> dict:
    r = requests.get(
        f"{API}/users/me/nodes/",
        headers=headers(tok),
        params={"filter[title]": title, "page[size]": 20},
        timeout=60,
    )
    r.raise_for_status()
    data = r.json().get("data", [])
    for node in data:
        if node.get("attributes", {}).get("title") == title:
            return node
    body = {
        "data": {
            "type": "nodes",
            "attributes": {
                "title": title,
                "category": "project",
                "description": (
                    "TLS-BENCH methods lock / analysis archive for spatial TLS signature "
                    "benchmark (Aim 1–2). Aim 3 bulk consequence inconclusive (hard stop)."
                ),
                "public": True,
            },
        }
    }
    r = requests.post(f"{API}/nodes/", headers=headers(tok), data=json.dumps(body), timeout=60)
    r.raise_for_status()
    return r.json()["data"]


def upload_file(tok: str, node_id: str, path: Path, folder_path: str = "/") -> dict:
    # OSF waterbutler upload
    wb = f"https://files.osf.io/v1/resources/{node_id}/providers/osfstorage{folder_path}"
    with path.open("rb") as fh:
        r = requests.put(
            wb,
            params={"kind": "file", "name": path.name},
            headers={"Authorization": f"Bearer {tok}"},
            data=fh,
            timeout=300,
        )
    r.raise_for_status()
    return r.json() if r.content else {"ok": True, "name": path.name}


def main():
    tok = token()
    me = requests.get(f"{API}/users/me/", headers=headers(tok), timeout=60)
    me.raise_for_status()
    user = me.json()["data"]["attributes"]["full_name"]
    print("OSF user:", user)

    node = find_or_create_project(tok, "TLS-BENCH")
    nid = node["id"]
    links = node.get("links", {})
    html = links.get("html", f"https://osf.io/{nid}/")
    print("project:", html)

    files = [
        ROOT / "docs" / "OSF_PREREGISTRATION_DRAFT.md",
        ROOT / "docs" / "AIM1_ANALYSIS_PLAN.md",
        ROOT / "data" / "raw" / "signatures" / "tls_signature_panel.json",
        ROOT / "results" / "aim3_bulk_consequence" / "AIM3_CONSEQUENCE_DECISION.md",
        ROOT / "docs" / "SUBMISSION_READINESS.md",
    ]
    uploaded = []
    for f in files:
        if not f.exists():
            print("missing", f)
            continue
        print("upload", f.name)
        uploaded.append({"file": f.name, "resp": upload_file(tok, nid, f)})

    receipt = {
        "project_id": nid,
        "project_url": html,
        "uploaded": [u["file"] for u in uploaded],
        "next_manual_step": (
            "In OSF UI: Registrations → New registration → OSF Preregistration "
            "(or 'Open-Ended Registration' for retrospective methods lock). "
            "Select the uploaded plan files. After freeze, copy the registration URL/DOI "
            "and run: python scripts/replace_availability_placeholders.py "
            "--osf-url <url> --apply-docx"
        ),
    }
    OUT.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt, indent=2))
    # seed resolver
    state_path = ROOT / "docs" / "availability_resolvers.json"
    state = {}
    if state_path.exists():
        state = json.loads(state_path.read_text(encoding="utf-8"))
    state["TLS_BENCH_OSF_URL"] = html.rstrip("/")
    state_path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    print("Wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
