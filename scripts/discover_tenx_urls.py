# -*- coding: utf-8 -*-
import re
from pathlib import Path
import subprocess
import shutil

CURL = shutil.which("curl") or r"C:\Windows\System32\curl.exe"
LOGS = Path(r"f:\Tumor Microenvironment\TLS_BENCH\logs")
OUT = Path(r"f:\Tumor Microenvironment\TLS_BENCH\data\raw\tenx")
OUT.mkdir(parents=True, exist_ok=True)

pages = [
    "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-crc",
    "https://www.10xgenomics.com/products/visium-hd-spatial-gene-expression/dataset-human-crc",
    "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-crc-1-hl",
]

all_html = []
for i, url in enumerate(pages):
    dest = LOGS / f"tenx_page_{i}.html"
    subprocess.run([CURL, "-sL", "-A", "Mozilla/5.0", "-o", str(dest), url], check=False)
    txt = dest.read_text(encoding="utf-8", errors="replace")
    print("page", i, "len", len(txt), url)
    all_html.append(txt)

html = "\n".join(all_html)
# extract likely file links
patterns = [
    r"https://[^\"'\s<>]+?\.(?:tar\.gz|h5|h5ad|csv(?:\.gz)?|json|tiff?|png|parquet|zip|cloupe)",
    r"https://cf-assets[^\"'\s<>]+",
    r"https://[^\"'\s<>]*s3[^\"'\s<>]+",
]
found = set()
for pat in patterns:
    found |= set(re.findall(pat, html, flags=re.I))

# also look for /datasets/ or download endpoints in JSON blobs
found |= set(re.findall(r"https://www\.10xgenomics\.com/[^\"'\s<>]+/download[^\"'\s<>]*", html, flags=re.I))
found |= set(re.findall(r"https://[^\"'\s<>]+/spatial[^\"'\s<>]+", html, flags=re.I))

print("unique candidates", len(found))
out_list = LOGS / "tenx_candidate_urls.txt"
out_list.write_text("\n".join(sorted(found)), encoding="utf-8")
for u in sorted(found)[:80]:
    print(u)

# Try known public Visium HD CRC asset naming patterns used by 10x CDN
guesses = [
    "https://cf-assets.10xgenomics.com/raw/upload/v1721846620/space-ranger-outs/Visium_HD_Human_Colon_Cancer_square_002um_binned_outputs.tar.gz",
]
for g in guesses:
    print("probe", g)
    r = subprocess.run([CURL, "-sI", "-L", "-A", "Mozilla/5.0", g], capture_output=True, text=True)
    print(r.stdout.splitlines()[:8])
