import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. NERSC planck2020/likelihoods README & file sizes ===")
r = requests.get("https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/README", headers=headers, timeout=15)
print("README HTTP", r.status_code)
print(r.text[:2500])

for fn in [
    "cl_planck_lolEB_NPIPE_BB.dat",
    "planck_2020_lollipop.tar.gz",
    "planck_2020_hillipop_EE_v4.2.tar.gz",
    "planck_2020_hillipop_TE_v4.2.tar.gz",
    "planck_2020_hillipop_TTTEEE_bin_v4.2.tar.gz",
    "planck_2020_hillipop_TTTEEE_v4.2.tar.gz",
]:
    u = f"https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/{fn}"
    h = requests.head(u, headers=headers, timeout=15)
    cl = h.headers.get("Content-Length", "?")
    mb = f"{int(cl)/(1024*1024):.2f} MB" if cl.isdigit() else cl
    print(f"  HTTP {h.status_code} | {mb:>10s} | {fn}")

print("\n=== 2. NERSC planck2020/misc & frequency_maps ===")
for sub in ["misc/", "frequency_maps/"]:
    u = f"https://portal.nersc.gov/cfs/cmb/planck2020/{sub}"
    r = requests.get(u, headers=headers, timeout=15)
    print(f"\n{u} -> HTTP {r.status_code}")
    links = re.findall(r'href="([^"]+)"', r.text)
    for lk in links[:40]:
        if not lk.startswith("?"):
            print("  ", lk)

print("\n=== 3. WMAP DR5 m_products.html ===")
r = requests.get("https://lambda.gsfc.nasa.gov/product/wmap/dr5/m_products.html", headers=headers, timeout=15)
print("WMAP m_products HTTP", r.status_code)
links = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text)))
for lk in links:
    if any(k in lk.lower() for k in ["powspec", "spec", "pol", "eb", "tb", "cl", "band", "beam", "get.html"]):
        print("  WMAP:", lk)
