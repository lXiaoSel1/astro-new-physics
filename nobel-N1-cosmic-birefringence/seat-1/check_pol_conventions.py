import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

for u in [
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_sacc_info.html",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_spectra_cov_info.html",
    "https://lambda.gsfc.nasa.gov/product/about/pol_convention.html",
]:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"\n=== {u.split('/')[-1]} (HTTP {r.status_code}) ===")
    txt = re.sub(r'<[^>]+>', ' ', r.text)
    txt = re.sub(r'\s+', ' ', txt)
    for kw in ["calibrat", "sign", "IAU", "COSMO", "HEALPix", "EB", "TB", "binning", "sacc", "unit", "uK", "cov"]:
        for m in re.finditer(kw, txt, re.I):
            s = max(0, m.start() - 80)
            e = min(len(txt), m.end() + 200)
            print(f"  [{kw}]: ...{txt[s:e]}...")
            break
