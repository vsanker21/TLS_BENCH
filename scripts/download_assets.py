# -*- coding: utf-8 -*-
"""
TLS-BENCH multi-source data acquisition.
Tries HTTPS URL, Zenodo API, GEO FTP/HTTPS, AWS S3 (if public), curl resume.
Records success/failure per source without inventing credentials.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Optional
from urllib.error import HTTPError, URLError

ROOT = Path(r"f:\Tumor Microenvironment\TLS_BENCH")
RAW = ROOT / "data" / "raw"
LOGS = ROOT / "logs"
MANIFEST = LOGS / "download_manifest.jsonl"
STATUS = LOGS / "download_status.json"

CURL = shutil.which("curl") or r"C:\Windows\System32\curl.exe"
AWS = shutil.which("aws")


@dataclass
class Asset:
    id: str
    dest_dir: str
    filename: str
    urls: list[str]
    expected_size: Optional[int] = None
    notes: str = ""
    required_for_gate0: bool = False
    access: str = "open"  # open | dac | vendor


def log_event(event: dict) -> None:
    LOGS.mkdir(parents=True, exist_ok=True)
    event = {"ts": datetime.now(timezone.utc).isoformat(), **event}
    with MANIFEST.open("a", encoding="utf-8") as f:
        f.write(json.dumps(event) + "\n")


def file_ok(path: Path, expected_size: Optional[int] = None, min_bytes: int = 1024) -> bool:
    if not path.exists():
        return False
    size = path.stat().st_size
    if size < min_bytes:
        return False
    if expected_size is not None and abs(size - expected_size) > max(1_000_000, 0.01 * expected_size):
        # allow incomplete resume files to continue
        if size < expected_size * 0.98:
            return False
    return True


def sha256_file(path: Path, max_bytes: Optional[int] = None) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        read = 0
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
            read += len(chunk)
            if max_bytes and read >= max_bytes:
                break
    return h.hexdigest()


def download_curl(url: str, dest: Path, expected_size: Optional[int] = None) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        CURL,
        "-L",
        "--fail",
        "--retry",
        "5",
        "--retry-delay",
        "5",
        "--retry-all-errors",
        "-C",
        "-",
        "--output",
        str(dest),
        url,
    ]
    log_event({"action": "curl_start", "url": url, "dest": str(dest), "cmd": cmd})
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True)
        ok = proc.returncode == 0 and file_ok(dest, expected_size)
        log_event(
            {
                "action": "curl_end",
                "url": url,
                "dest": str(dest),
                "returncode": proc.returncode,
                "ok": ok,
                "size": dest.stat().st_size if dest.exists() else 0,
                "stderr_tail": (proc.stderr or "")[-500:],
            }
        )
        return ok
    except Exception as e:
        log_event({"action": "curl_error", "url": url, "error": str(e)})
        return False


def download_urllib(url: str, dest: Path, expected_size: Optional[int] = None) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    log_event({"action": "urllib_start", "url": url, "dest": str(dest)})
    try:
        # resume if partial
        headers = {}
        mode = "wb"
        existing = dest.stat().st_size if dest.exists() else 0
        if existing > 0:
            headers["Range"] = f"bytes={existing}-"
            mode = "ab"
        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req, timeout=120) as resp, dest.open(mode) as out:
            while True:
                chunk = resp.read(1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
        ok = file_ok(dest, expected_size)
        log_event({"action": "urllib_end", "url": url, "ok": ok, "size": dest.stat().st_size})
        return ok
    except Exception as e:
        log_event({"action": "urllib_error", "url": url, "error": str(e)})
        return False


def try_aws_s3_uri(s3_uri: str, dest: Path) -> bool:
    if not AWS:
        log_event({"action": "aws_skip", "reason": "aws cli missing", "uri": s3_uri})
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [AWS, "s3", "cp", s3_uri, str(dest), "--no-sign-request"]
    log_event({"action": "aws_start", "uri": s3_uri, "dest": str(dest)})
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True)
        ok = proc.returncode == 0 and dest.exists() and dest.stat().st_size > 1024
        log_event(
            {
                "action": "aws_end",
                "uri": s3_uri,
                "ok": ok,
                "returncode": proc.returncode,
                "stderr_tail": (proc.stderr or "")[-500:],
            }
        )
        return ok
    except Exception as e:
        log_event({"action": "aws_error", "uri": s3_uri, "error": str(e)})
        return False


def acquire(asset: Asset) -> dict:
    dest = RAW / asset.dest_dir / asset.filename
    result = {
        "id": asset.id,
        "dest": str(dest),
        "access": asset.access,
        "required_for_gate0": asset.required_for_gate0,
        "notes": asset.notes,
        "status": "pending",
        "source_used": None,
        "size": 0,
    }
    if asset.access != "open":
        result["status"] = "blocked_access"
        log_event({"action": "blocked", **result})
        return result

    if file_ok(dest, asset.expected_size):
        result["status"] = "already_present"
        result["size"] = dest.stat().st_size
        result["sha256_prefix"] = sha256_file(dest, max_bytes=50 * 1024 * 1024)
        log_event({"action": "skip_existing", **result})
        return result

    # Try each URL with curl then urllib
    for url in asset.urls:
        if url.startswith("s3://"):
            if try_aws_s3_uri(url, dest):
                result["status"] = "downloaded"
                result["source_used"] = f"aws:{url}"
                result["size"] = dest.stat().st_size
                return result
            continue

        # Prefer HTTPS mirror of NCBI FTP
        candidates = [url]
        if url.startswith("ftp://ftp.ncbi.nlm.nih.gov/"):
            candidates.insert(0, url.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/"))

        for candidate in candidates:
            if download_curl(candidate, dest, asset.expected_size):
                result["status"] = "downloaded"
                result["source_used"] = f"curl:{candidate}"
                result["size"] = dest.stat().st_size
                result["sha256_prefix"] = sha256_file(dest, max_bytes=50 * 1024 * 1024)
                return result
            if download_urllib(candidate, dest, asset.expected_size):
                result["status"] = "downloaded"
                result["source_used"] = f"urllib:{candidate}"
                result["size"] = dest.stat().st_size
                result["sha256_prefix"] = sha256_file(dest, max_bytes=50 * 1024 * 1024)
                return result

    result["status"] = "failed"
    log_event({"action": "acquire_failed", **result})
    return result


ASSETS: list[Asset] = [
    Asset(
        id="zenodo_14620362_visium_tls",
        dest_dir="zenodo_14620362",
        filename="TLS_VISIUM_USZ.zip",
        urls=[
            "https://zenodo.org/api/records/14620362/files/TLS_VISIUM_USZ.zip/content",
            "https://zenodo.org/records/14620362/files/TLS_VISIUM_USZ.zip?download=1",
        ],
        expected_size=2086265101,
        notes="PRIMARY Gate0 ground truth: kidney+lung Visium with expert TLS labels",
        required_for_gate0=True,
    ),
    Asset(
        id="geo_GSE277116_RAW",
        dest_dir="geo/GSE277116",
        filename="GSE277116_RAW.tar",
        urls=[
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277116/suppl/GSE277116_RAW.tar",
            "ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277116/suppl/GSE277116_RAW.tar",
        ],
        notes="PDAC TLS spatial processed/suppl counts (maturity validation)",
    ),
    Asset(
        id="geo_GSE277116_CODA",
        dest_dir="geo/GSE277116",
        filename="GSE277116_CODA_annotations.txt.gz",
        urls=[
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277116/suppl/GSE277116_CODA_annotations.txt.gz",
            "ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277116/suppl/GSE277116_CODA_annotations.txt.gz",
        ],
        notes="PDAC CODA annotations",
    ),
    Asset(
        id="geo_GSE280313_RAW",
        dest_dir="geo/GSE280313",
        filename="GSE280313_RAW.tar",
        urls=[
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280313/suppl/GSE280313_RAW.tar",
            "ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280313/suppl/GSE280313_RAW.tar",
        ],
        notes="CRC Visium HD scale tier",
    ),
    Asset(
        id="geo_GSE280313_probes",
        dest_dir="geo/GSE280313",
        filename="GSE280313_probe_set.csv.gz",
        urls=[
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280313/suppl/GSE280313_probe_set.csv.gz",
        ],
        notes="CRC Visium HD probe set",
    ),
    Asset(
        id="geo_GSE226997_RAW",
        dest_dir="geo/GSE226997",
        filename="GSE226997_RAW.tar",
        urls=[
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226997/suppl/GSE226997_RAW.tar",
            "ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226997/suppl/GSE226997_RAW.tar",
        ],
        notes="CRC Visium (standard resolution) scale-tier transfer set",
    ),
    Asset(
        id="geo_GSE280318_RAW",
        dest_dir="geo/GSE280318",
        filename="GSE280318_RAW.tar",
        urls=[
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280318/suppl/GSE280318_RAW.tar",
            "ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280318/suppl/GSE280318_RAW.tar",
        ],
        notes="OPTIONAL parent series of GSE280313; largely redundant with 10x CDN Visium HD CRC",
    ),
    Asset(
        id="github_HumanColonCancer_VisiumHD_zipball",
        dest_dir="github",
        filename="HumanColonCancer_VisiumHD-main.zip",
        urls=[
            "https://codeload.github.com/10XGenomics/HumanColonCancer_VisiumHD/zip/refs/heads/main",
            "https://github.com/10XGenomics/HumanColonCancer_VisiumHD/archive/refs/heads/main.zip",
        ],
        notes="Analysis code + metadata for Visium HD CRC (GitHub zipball; git not required)",
    ),
    Asset(
        id="zenodo_15042463_visiumhd_code",
        dest_dir="github",
        filename="VisiumHD_code_zenodo15042463.zip",
        urls=[
            "https://zenodo.org/api/records/15042463/files/VisiumHD_code.zip/content",
            "https://zenodo.org/records/15042463/files/VisiumHD_code.zip?download=1",
        ],
        notes="Zenodo code deposit companion to Visium HD CRC paper",
    ),
]


def main(selected: Optional[list[str]] = None) -> int:
    LOGS.mkdir(parents=True, exist_ok=True)
    assets = ASSETS
    if selected:
        assets = [a for a in ASSETS if a.id in selected]
    results = []
    for asset in assets:
        print(f"[acquire] {asset.id} ...", flush=True)
        results.append(acquire(asset))
        print(f"  -> {results[-1]['status']} size={results[-1].get('size')}", flush=True)
    STATUS.write_text(json.dumps(results, indent=2), encoding="utf-8")
    failed = [r for r in results if r["status"] in {"failed", "blocked_access"} and r.get("required_for_gate0")]
    return 1 if failed else 0


if __name__ == "__main__":
    sel = sys.argv[1:] or None
    raise SystemExit(main(sel))
