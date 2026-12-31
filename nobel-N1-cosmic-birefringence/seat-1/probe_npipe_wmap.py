import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Check HiLLiPoP & LoLLiPoP raw files for download_url ===")
raw_urls = [
    "https://raw.githubusercontent.com/planck-npipe/hillipop/master/hillipop/hillipop.py",
    "https://raw.githubusercontent.com/planck-npipe/hillipop/master/hillipop/TTTEEE.yaml",
    "https://raw.githubusercontent.com/planck-npipe/hillipop/master/hillipop/EE.yaml",
    "https://raw.githubusercontent.com/planck-npipe/lollipop/master/lollipop/lollipop.py",
    "https://raw.githubusercontent.com/planck-npipe/lollipop/master/lollipop/lowlEB.yaml",
    "https://raw.githubusercontent.com/planck-npipe/lollipop/master/lollipop/lowlB.yaml",
    "https://raw.githubusercontent.com/planck-npipe/lollipop/master/lollipop/lowlE.yaml",
]
found_data_urls = []
for u in raw_urls:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"  {u.split('/')[-1]} -> HTTP {r.status_code}")
    if r.status_code == 200:
        for line in r.text.splitlines():
            if any(k in line.lower() for k in ["http", "url", "tar", "gz", "data_folder", "cl_file", "cl_", "eb", "nersc"]):
                print("    ", line.strip()[:140])
        found_data_urls.extend(re.findall(r'https?://[^\s"\'\\<>)]+', r.text))

print("\n=== 2. Probe NERSC planck2020 portal ===")
for u in [
    "https://portal.nersc.gov/cfs/cmb/planck2020/",
    "https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/",
    "https://portal.nersc.gov/project/cmb/planck2020/",
]:
    try:
        r = requests.get(u, headers=headers, timeout=15)
        print(f"  {u} -> HTTP {r.status_code} ({len(r.text)} B)")
        if r.status_code == 200:
            links = re.findall(r'href="([^"]+)"', r.text)
            for lk in links[:30]:
                if not lk.startswith("?"):
                    print("    ", lk)
    except Exception as e:
        print(f"  {u} ERR: {e}")

print("\n=== 3. Probe WMAP 9-yr power spectra & polarization files on LAMBDA ===")
for u in [
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_get.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_9yr_info.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_9yr_table.html",
    "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/wmap_dr5_powspec.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_9yr_prod_table.html",
]:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"  {u} -> HTTP {r.status_code}")

# Extract actual WMAP links from dr5 index
r = requests.get("https://lambda.gsfc.nasa.gov/product/wmap/dr5/", headers=headers, timeout=15)
for lk in sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text))):
    if "dr5" in lk or "pow" in lk or "spec" in lk or "get" in lk or "table" in lk:
        print("   WMAP dr5 link:", lk)

print("\n=== 4. Check Planck 2018 XI dust polarization / PLA / Zenodo Planck community ===")
r = requests.get("https://zenodo.org/api/records", params={"q": "communities:planck-pr", "size": 10}, headers=headers, timeout=15)
if r.status_code == 200:
    for h in r.json().get("hits", {}).get("hits", []):
        md = h.get("metadata", {})
        print(f"  Zenodo Planck: {h.get('doi')} | {md.get('title','')[:90]}")
