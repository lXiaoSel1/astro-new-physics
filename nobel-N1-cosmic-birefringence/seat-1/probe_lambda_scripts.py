import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

scripts = [
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_sacc_wget.sh",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_spectra_cov_wget.sh",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_best_fits_wget.sh",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_binning_files_wget.sh",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_passbands_wget.sh",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_harmonic_beams_profiles_wget.sh",
]

all_urls = []
for s in scripts:
    r = requests.get(s, headers=headers, timeout=20)
    print(f"\n=== {s.split('/')[-1]} (HTTP {r.status_code}) ===")
    print(r.text[:1500])
    urls = re.findall(r'https?://[^\s"\']+', r.text)
    all_urls.extend(urls)

print("\n=== HEAD SIZES FOR ACT DR6 PSPIPE & PASSBAND FILES ===")
for u in sorted(set(all_urls)):
    try:
        r = requests.head(u, headers=headers, timeout=15, allow_redirects=True)
        cl = r.headers.get("Content-Length", "unknown")
        mb = f"{int(cl)/(1024*1024):.2f} MB" if cl.isdigit() else cl
        print(f"  HTTP {r.status_code} | {mb:>10s} | {u}")
    except Exception as e:
        print(f"  ERR | {u} -> {e}")

print("\n=== IRSA PLANCK RELEASE 3 DIRECTORY STRUCTURE ===")
for u in [
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/foregrounds/",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/previews/",
]:
    r = requests.get(u, headers=headers, timeout=20)
    print(f"\n{u} -> HTTP {r.status_code}")
    links = re.findall(r'href="([^"]+)"', r.text)
    for lk in links[:30]:
        if not lk.startswith("?") and lk != "/":
            print("  ", lk)

print("\n=== CHECK LAMBDA WMAP DR5 & PLANCK THIRD PARTY ===")
for u in [
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/wmap_dr5_prod_table.html",
    "https://lambda.gsfc.nasa.gov/product/planck/curr/planck_2018_prod_table.html",
    "https://lambda.gsfc.nasa.gov/product/planck/tpp/",
    "https://lambda.gsfc.nasa.gov/product/foreground/fg_hi4pi_info.html",
    "https://lambda.gsfc.nasa.gov/product/foreground/fg_hi4pi_get.html",
]:
    r = requests.get(u, headers=headers, timeout=20)
    print(f"  {u} -> HTTP {r.status_code} ({len(r.text)} B)")
    if r.status_code == 200:
        links = sorted(set(re.findall(r'href=["\']([^"\']+\.(?:fits|tar\.gz|tgz|txt|sh|html))["\']', r.text)))
        for lk in links[:15]:
            print("     ", lk)
