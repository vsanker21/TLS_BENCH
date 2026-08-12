#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Replace {{TLS_BENCH_*}} availability placeholders across manuscript sources."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
STATE = ROOT / "docs" / "availability_resolvers.json"

DEFAULTS = {
    "TLS_BENCH_ZENODO_DOI": "10.5281/zenodo.21906810",
    "TLS_BENCH_ZENODO_DOI_URL": "https://doi.org/10.5281/zenodo.21906810",
    "TLS_BENCH_OSF_URL": "https://osf.io/PENDING",
    "TLS_BENCH_OSF_REGISTRATION_DOI": "PENDING",
    "TLS_BENCH_GITHUB_URL": "https://github.com/vsanker21/TLS_BENCH",
    "TLS_BENCH_RELEASE_TAG": "v1.0.0-benchmark",
}

TARGETS = [
    ROOT / "README.md",
    ROOT / "CITATION.cff",
    ROOT / "docs" / "SUBMISSION_READINESS.md",
    ROOT / "docs" / "OSF_PREREGISTRATION_DRAFT.md",
    ROOT / "scripts" / "build_aim1_nature_draft.py",
]


def load_state() -> dict:
    if STATE.exists():
        return {**DEFAULTS, **json.loads(STATE.read_text(encoding="utf-8"))}
    return dict(DEFAULTS)


def save_state(d: dict) -> None:
    STATE.parent.mkdir(parents=True, exist_ok=True)
    STATE.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")


def apply_text(text: str, mapping: dict) -> str:
    out = text
    for k, v in mapping.items():
        out = out.replace("{{" + k + "}}", str(v))
    return out


def patch_docx(path: Path, mapping: dict) -> bool:
    from docx import Document

    if not path.exists():
        return False
    doc = Document(path)
    changed = False
    for p in doc.paragraphs:
        new = apply_text(p.text, mapping)
        if new != p.text:
            # preserve simple single-run paragraphs; else rewrite first run
            if p.runs:
                for r in p.runs:
                    r.text = ""
                p.runs[0].text = new
            else:
                p.text = new
            changed = True
    for table in doc.tables:
        for row in table.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    new = apply_text(p.text, mapping)
                    if new != p.text:
                        if p.runs:
                            for r in p.runs:
                                r.text = ""
                            p.runs[0].text = new
                        else:
                            p.text = new
                        changed = True
    if changed:
        doc.save(path)
    return changed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zenodo-doi", default=None, help="e.g. 10.5281/zenodo.12345678")
    ap.add_argument("--osf-url", default=None, help="e.g. https://osf.io/abcd1")
    ap.add_argument("--osf-registration-doi", default=None)
    ap.add_argument("--github-url", default=None)
    ap.add_argument("--apply-docx", action="store_true", help="Also patch Nature draft docx")
    args = ap.parse_args()

    m = load_state()
    if args.zenodo_doi:
        doi = args.zenodo_doi.replace("https://doi.org/", "").strip()
        m["TLS_BENCH_ZENODO_DOI"] = doi
        m["TLS_BENCH_ZENODO_DOI_URL"] = f"https://doi.org/{doi}"
    if args.osf_url:
        m["TLS_BENCH_OSF_URL"] = args.osf_url.rstrip("/")
    if args.osf_registration_doi:
        m["TLS_BENCH_OSF_REGISTRATION_DOI"] = args.osf_registration_doi
    if args.github_url:
        m["TLS_BENCH_GITHUB_URL"] = args.github_url.rstrip("/")
    save_state(m)

    n = 0
    for path in TARGETS:
        if not path.exists():
            continue
        raw = path.read_text(encoding="utf-8")
        new = apply_text(raw, m)
        if new != raw:
            path.write_text(new, encoding="utf-8")
            n += 1
            print("updated", path.relative_to(ROOT))
    if args.apply_docx:
        for name in [
            "TLS_BENCH_Aim1_Nature_Draft_Revised.docx",
            "TLS_BENCH_Aim1_Results_Methods_Draft.docx",
        ]:
            if patch_docx(ROOT / name, m):
                n += 1
                print("updated", name)
    print("resolvers:", json.dumps(m, indent=2))
    print("files_touched", n)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
