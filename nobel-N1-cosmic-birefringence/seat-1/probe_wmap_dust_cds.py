import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. WMAP DR5 pow_*_spec_wget.sh & bandpass_wget.sh ===")
for sh in ["pow_tt_spec_wget.sh", "pow_te_spec_wget.sh", "pow_tb_spec_wget.sh", "pow_ee_spec_wget.sh", "pow_bb_spec_wget.sh", "bandpass_wget.sh"]:
    r = requests.get(f"https://lambda.gsfc.nasa.gov/product/wmap/dr5/{sh}", headers=headers, timeout=15)
    urls = re.findall(r'https?://[^\s"\']+', r.text)
    print(f"  {sh} (HTTP {r.status_code}): {len(urls)} urls")
    for u in urls[:8]:
        print("    ", u)

print("\n=== 2. NERSC planck2020/frequency_maps/Light_maps & misc/PLANCK_RIMO ===")
r = requests.get("https://portal.nersc.gov/cfs/cmb/planck2020/frequency_maps/Light_maps/", headers=headers, timeout=15)
print("Light_maps HTTP", r.status_code)
for lk in re.findall(r'href="([^"]+)"', r.text)[:25]:
    if not lk.startswith("?"):
        print("  ", lk)

h = requests.head("https://portal.nersc.gov/cfs/cmb/planck2020/misc/PLANCK_RIMO_TF_R4.00.tar.gz", headers=headers, timeout=15)
cl = h.headers.get("Content-Length", "?")
print("PLANCK_RIMO_TF_R4.00.tar.gz:", h.status_code, f"{int(cl)/(1024*1024):.2f} MB" if cl.isdigit() else cl)

print("\n=== 3. Check LAMBDA foregrounds & dust polarization products ===")
for u in [
    "https://lambda.gsfc.nasa.gov/product/foreground/fg_diffuse.html",
    "https://lambda.gsfc.nasa.gov/product/foreground/fg_pol_survey.html",
    "https://lambda.gsfc.nasa.gov/product/foreground/fg_models.html",
]:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"\n{u} -> HTTP {r.status_code}")
    for lk in sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text))):
        if any(k in lk.lower() for k in ["dust", "hi", "planck", "gnilc", "pysm", "pol", "353", "filament", "get.html"]):
            print("  ", lk)

print("\n=== 4. Check CDS VizieR / A&A tables for Planck 2018 XI (arXiv:1801.04945, A&A 641, A11) & Eskilt 2022 (A&A 662, A10) ===")
for cat in ["J/A+A/641/A11", "J/A+A/662/A10", "J/A+A/643/A42", "J/ApJ/919/53", "J/ApJ/887/136"]:
    r = requests.get(f"https://cdsarc.cds.unistra.fr/ftp/{cat}/", headers=headers, timeout=15)
    print(f"  CDS {cat} -> HTTP {r.status_code}")
    if r.status_code == 200:
        for lk in re.findall(r'href="([^"]+)"', r.text)[:15]:
            if not lk.startswith("?"):
                print("    ", lk)

print("\n=== 5. Check http://astrophysics.physics.fsu.edu/~chervias/ (DustFilaments 3D filament maps) ===")
try:
    r = requests.get("http://astrophysics.physics.fsu.edu/~chervias/", headers=headers, timeout=10)
    print("  FSU DustFilaments HTTP", r.status_code)
    for lk in re.findall(r'href="([^"]+)"', r.text)[:15]:
        print("    ", lk)
except Exception as e:
    print("  FSU DustFilaments ERR:", type(e).__name__, str(e)[:120])

print("\n=== 6. Check Harvard Dataverse Clark & Hensley 2019 (doi:10.7910/DVN/P41KDE) with browser UA ===")
try:
    r = requests.get(
        "https://dataverse.harvard.edu/api/datasets/:persistentId/versions/:latest-published?persistentId=doi:10.7910/DVN/P41KDE",
        headers={"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36"},
        timeout=15
    )
    print("  Dataverse HTTP", r.status_code)
    if r.status_code == 200:
        files = r.json().get("data", {}).get("files", [])
        print(f"  Files: {len(files)}")
        for f in files[:10]:
            df = f.get("dataFile", {})
            print(f"    id={df.get('id')} | {df.get('filename')} | {df.get('filesize',0)/1e6:.2f} MB")
except Exception as e:
    print("  Dataverse ERR:", e)
