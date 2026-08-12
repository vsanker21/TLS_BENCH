# -*- coding: utf-8 -*-
"""Deposit OSF Amendment A1 as a new Open-Ended Registration linked to project gmqut."""
from __future__ import annotations

import json
import os
from pathlib import Path

import requests

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
WORKSPACE = Path(r"f:\Tumor Microenvironment")
OUT = ROOT / "docs" / "osf_amendment_a1_receipt.json"
API = "https://api.osf.io/v2"
PROJECT = "gmqut"
SCHEMA = "5df83f7dd28338001ac0ab0d"  # Open-Ended Registration
SUBJECTS = [
    "584240da54be81056cecaab0",  # Life Sciences
    "584240d954be81056ceca84c",  # Cell and Developmental Biology
    "584240db54be81056cecaccc",  # Cancer Biology
]


def token() -> str:
    t = os.environ.get("OSF_TOKEN", "").strip()
    if not t:
        p = WORKSPACE / "OSF Tumor Microenvironment.txt"
        t = p.read_text(encoding="utf-8").strip().splitlines()[0].strip()
    return t


def headers(tok: str) -> dict:
    return {"Authorization": f"Bearer {tok}", "Content-Type": "application/vnd.api+json"}


def upload(tok: str, path: Path) -> None:
    wb = f"https://files.osf.io/v1/resources/{PROJECT}/providers/osfstorage/"
    # Prefer unique amendment filename to avoid 409 conflicts with parent uploads
    name = path.name if path.name.startswith("OSF_AMENDMENT") else f"A1_{path.name}"
    with path.open("rb") as fh:
        r = requests.put(
            wb,
            params={"kind": "file", "name": name},
            headers={"Authorization": f"Bearer {tok}"},
            data=fh,
            timeout=300,
        )
    if r.status_code == 409:
        name = f"A1_{path.stem}_{path.suffix.lstrip('.')}_{path.stat().st_size}{path.suffix}"
        with path.open("rb") as fh:
            r = requests.put(
                wb,
                params={"kind": "file", "name": name},
                headers={"Authorization": f"Bearer {tok}"},
                data=fh,
                timeout=300,
            )
    r.raise_for_status()
    print("uploaded", name, "status", r.status_code)


def main():
    tok = token()
    files = [
        ROOT / "docs" / "OSF_AMENDMENT_A1.md",
        ROOT / "docs" / "OSF_PREREGISTRATION_DRAFT.md",
        ROOT / "docs" / "AIM1_ANALYSIS_PLAN.md",
    ]
    for f in files:
        if f.exists():
            upload(tok, f)

    summary = (
        "AMENDMENT A1 to parent registration https://osf.io/qpkbf (DOI 10.17605/OSF.IO/QPKBF). "
        "Aim 1 thresholds unchanged (Delta PR-AUC vs generic_bcell >+0.05 / <-0.02). "
        "Adds declared extensions: (1) Visium resolution-limit analysis stratified by TLS region size; "
        "(2) synthetic 55-um spot simulation from public scRNA; (3) method-class benchmark "
        "(unsupervised domains + deconvolution; supervised optional); (4) calibrated caller if time. "
        "Hard stop: submit with (1)+(2) if week-six checkpoint reached. "
        "This registration is an open amendment, not a silent rewrite of the parent methods lock. "
        "Full text: OSF_AMENDMENT_A1.md on project https://osf.io/gmqut/."
    )

    # draft
    body = {
        "data": {
            "type": "draft_registrations",
            "relationships": {
                "registration_schema": {
                    "data": {"type": "registration-schemas", "id": SCHEMA}
                }
            },
        }
    }
    r = requests.post(
        f"{API}/nodes/{PROJECT}/draft_registrations/",
        headers=headers(tok),
        data=json.dumps(body),
        timeout=60,
    )
    r.raise_for_status()
    draft_id = r.json()["data"]["id"]
    print("draft", draft_id)

    patch = {
        "data": {
            "id": draft_id,
            "type": "draft_registrations",
            "attributes": {"registration_responses": {"summary": summary}},
        }
    }
    r = requests.patch(
        f"{API}/nodes/{PROJECT}/draft_registrations/{draft_id}/",
        headers=headers(tok),
        data=json.dumps(patch),
        timeout=60,
    )
    r.raise_for_status()

    # subjects on draft (try both URL forms used by OSF API versions)
    sub_body = json.dumps({"data": [{"type": "subjects", "id": s} for s in SUBJECTS]})
    ok = False
    for url in [
        f"{API}/draft_registrations/{draft_id}/relationships/subjects/",
        f"{API}/nodes/{PROJECT}/draft_registrations/{draft_id}/relationships/subjects/",
    ]:
        sr = requests.put(url, headers=headers(tok), data=sub_body, timeout=60)
        print("subjects", url, sr.status_code)
        if sr.status_code < 400:
            ok = True
            break
    if not ok:
        # fallback: patch attributes.subjects as list-of-lists path
        path = [SUBJECTS[0], SUBJECTS[1], SUBJECTS[2]]
        requests.patch(
            f"{API}/draft_registrations/{draft_id}/",
            headers=headers(tok),
            data=json.dumps(
                {
                    "data": {
                        "id": draft_id,
                        "type": "draft_registrations",
                        "attributes": {"subjects": [path]},
                    }
                }
            ),
            timeout=60,
        )

    reg_body = {
        "data": {
            "type": "registrations",
            "attributes": {
                "draft_registration": draft_id,
                "registration_choice": "immediate",
            },
        }
    }
    rr = requests.post(
        f"{API}/nodes/{PROJECT}/registrations/",
        headers=headers(tok),
        data=json.dumps(reg_body),
        timeout=120,
    )
    rr.raise_for_status()
    rid = rr.json()["data"]["id"]
    # publicise
    requests.patch(
        f"{API}/registrations/{rid}/",
        headers=headers(tok),
        data=json.dumps({"data": {"id": rid, "type": "registrations", "attributes": {"public": True}}}),
        timeout=60,
    ).raise_for_status()

    # wait briefly for DOI
    import time

    doi = None
    for _ in range(10):
        iden = requests.get(f"{API}/registrations/{rid}/identifiers/", headers=headers(tok), timeout=60)
        for item in iden.json().get("data", []):
            if item["attributes"].get("category") == "doi":
                doi = item["attributes"]["value"]
        if doi:
            break
        time.sleep(2)

    receipt = {
        "parent_registration": "https://osf.io/qpkbf",
        "amendment_registration_id": rid,
        "amendment_registration_url": f"https://osf.io/{rid}/",
        "amendment_doi": doi,
        "amendment_doi_url": f"https://doi.org/{doi}" if doi else None,
        "project_url": f"https://osf.io/{PROJECT}/",
        "document": "docs/OSF_AMENDMENT_A1.md",
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
