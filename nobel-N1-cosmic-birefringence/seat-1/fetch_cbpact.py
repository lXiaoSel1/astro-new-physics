import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import io
import re
import zipfile
from pathlib import Path
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Download antolonappan/cbpact main.zip & list EVERY file ===")
u = "https://github.com/antolonappan/cbpact/archive/refs/heads/main.zip"
r = requests.get(u, headers=headers, timeout=60)
print(f"cbpact main.zip: HTTP {r.status_code}, {len(r.content)/1e6:.2f} MB")
if r.status_code == 200:
    zf = zipfile.ZipFile(io.BytesIO(r.content))
    infos = zf.infolist()
    print(f"Total files in antolonappan/cbpact: {len(infos)}, unpacked={sum(i.file_size for i in infos)/1e6:.2f} MB")
    for info in infos:
        if not info.is_dir():
            print(f"  [{info.file_size:>10d} B] {info.filename}")
    # save to data/cbpact_lonappan2026 if small (< 200 MB)
    if len(r.content) < 200_000_000:
        out_dir = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data\cbpact_lonappan2026")
        out_dir.mkdir(parents=True, exist_ok=True)
        zip_path = out_dir / "cbpact_main.zip"
        zip_path.write_bytes(r.content)
        zf.extractall(out_dir)
        print("Saved & extracted antolonappan/cbpact to", out_dir)

print("\n=== 2. Check arXiv:2609.09149 (Lonappan/Keating differential calibration) ===")
r2 = requests.get("https://arxiv.org/abs/2609.09149", headers=headers, timeout=20)
print("arXiv:2609.09149 HTTP", r2.status_code)
for pat, label in [
    (r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', "Title"),
    (r'<div class="dateline">(.*?)</div>', "Date"),
    (r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>', "Abstract"),
    (r'<td class="tablecell comments mathjax">(.*?)</td>', "Comments"),
]:
    m = re.search(pat, r2.text, re.S)
    if m:
        txt = re.sub(r'<[^>]+>', ' ', m.group(1)).strip()
        txt = re.sub(r'\s+', ' ', txt)
        print(f"  {label}: {txt[:800]}")

print("\n=== 3. Check arXiv:2612.13768 HTML for data availability / tables / exact URLs ===")
rh = requests.get("https://arxiv.org/html/2612.13768", headers=headers, timeout=20)
if rh.status_code == 200:
    text = re.sub(r'<[^>]+>', ' ', rh.text)
    text = re.sub(r'\s+', ' ', text)
    for kw in ["github", "cbpact", "19 maps", "Eskilt", "Table", "data availability", "spectra", "covariance"]:
        idx = text.lower().find(kw.lower())
        if idx != -1:
            print(f"  [2612.13768 match '{kw}']: ...{text[max(0,idx-120):idx+280]}...")
