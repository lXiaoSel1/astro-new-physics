import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Check planck-npipe/hillipop & lollipop data download URLs ===")
for repo, branch, paths in [
    ("planck-npipe/hillipop", "master", ["hillipop/hillipop.py", "hillipop/TTTEEE.yaml", "README.md"]),
    ("planck-npipe/lollipop", "master", ["lollipop/lollipop.py", "lollipop/lowlEB.yaml", "lollipop/lowlB.yaml", "README.md"]),
]:
    r_meta = requests.get(f"https://api.github.com/repos/{repo}", headers=headers, timeout=15)
    if r_meta.status_code == 200:
        branch = r_meta.json().get("default_branch", branch)
        tr = requests.get(f"https://api.github.com/repos/{repo}/git/trees/{branch}?recursive=1", headers=headers, timeout=15)
        if tr.status_code == 200:
            print(f"\n{repo} ({branch}) files:")
            for it in tr.json().get("tree", []):
                if it["type"] == "blob":
                    print(f"  {it['path']} ({it.get('size',0)} B)")
    for p in paths:
        u = f"https://raw.githubusercontent.com/{repo}/{branch}/{p}"
        r = requests.get(u, headers=headers, timeout=15)
        if r.status_code == 200:
            urls = re.findall(r'https?://[^\s"\'\\<>]+', r.text)
            if urls:
                print(f"  URLs in {repo}/{p}: {sorted(set(urls))[:10]}")
            for line in r.text.splitlines():
                if any(k in line.lower() for k in ["download", "url", "eb", "zenodo", "nersc", "tar", "fits", "version"]):
                    print(f"    [{p}] {line[:120]}")

print("\n=== 2. Check HI4PI, WMAP DR5 spectra, Planck RIMO/dust on LAMBDA & IRSA ===")
check_urls = [
    "https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/NHI_HPX.fits",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_info.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_prod_table.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_9yr_get.html",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/HFI_RIMO_R3.00.fits",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/LFI_RIMO_R3.31.fits",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-low-ell-BB-full_R3.01.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-binned_R3.02.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-binned_R3.02.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-binned_R3.02.txt",
]
for u in check_urls:
    try:
        r = requests.head(u, headers=headers, timeout=15, allow_redirects=True)
        cl = r.headers.get("Content-Length", "unknown")
        mb = f"{int(cl)/(1024*1024):.2f} MB" if cl.isdigit() else cl
        print(f"  HTTP {r.status_code} | {mb:>10s} | {u}")
    except Exception as e:
        print(f"  ERR | {u} -> {e}")

print("\n=== 3. Check WMAP DR5 page links ===")
r = requests.get("https://lambda.gsfc.nasa.gov/product/wmap/dr5/", headers=headers, timeout=15)
for lk in sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text))):
    if any(k in lk.lower() for k in ["pow", "spec", "pol", "beam", "band", "table"]):
        print("  WMAP:", lk)

print("\n=== 4. Check Planck PR3 polarized dust / HFI ancillary files on IRSA ===")
for u in [
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/HFI_Products.html",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/matrix_front.html",
]:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"  {u} -> HTTP {r.status_code} ({len(r.text)} B)")
    links = sorted(set(re.findall(r'href=["\']([^"\']*(?:RIMO|353|dust|pol|EB|PowerSpect|GNILC)[^"\']*)["\']', r.text, re.I)))
    for lk in links[:20]:
        print("    ", lk)
