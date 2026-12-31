import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

for aid, kws in [
    ("2509.13654", ["f_sky", "sky", "IAU", "COSMO", "HEALPix", "calibrat", "pa4", "pa5", "pa6", "0.215", "ell"]),
    ("2309.10034", ["f_sky", "mask", "100", "143", "217", "percent", "75", "80", "dust"]),
    ("2010.01139", ["f_sky", "mask", "percent", "EB", "BB", "EE"]),
]:
    r = requests.get(f"https://arxiv.org/html/{aid}", headers=headers, timeout=20)
    print(f"\n=== arXiv:{aid} HTML HTTP {r.status_code} ===")
    if r.status_code == 200:
        txt = re.sub(r'<[^>]+>', ' ', r.text)
        txt = re.sub(r'\s+', ' ', txt)
        for kw in kws:
            for m in re.finditer(re.escape(kw), txt, re.I):
                s = max(0, m.start() - 80)
                e = min(len(txt), m.end() + 180)
                snippet = txt[s:e]
                if any(c.isdigit() for c in snippet):
                    print(f"  [{kw}]: ...{snippet}...")
                    break
    else:
        r2 = requests.get(f"https://arxiv.org/abs/{aid}", headers=headers, timeout=20)
        print("  abs HTTP", r2.status_code)
