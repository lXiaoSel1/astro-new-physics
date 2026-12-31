import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

pages = [
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_spectra_get.html",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_likelihood_get.html",
    "https://lambda.gsfc.nasa.gov/product/planck/curr/",
    "https://lambda.gsfc.nasa.gov/product/planck/curr/planck_2018_powspec_get.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/",
]

for u in pages:
    try:
        r = requests.get(u, headers=headers, timeout=20)
        print(f"\n=== {u} -> HTTP {r.status_code} ({len(r.text)} B) ===")
        links = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text)))
        interesting = [l for l in links if any(k in l.lower() for k in ["dr6", "spec", "like", "powspec", "tar", "fits", "txt", "zip", "sacc", "beam", "get.html", "pol", "cmb", "dust"])]
        for lk in interesting[:35]:
            print("  ", lk)
        if len(interesting) > 35:
            print(f"   ... (+{len(interesting)-35} more)")
    except Exception as e:
        print(f"ERR {u}: {e}")

print("\n=== HARVARD DATAVERSE SEARCH (Clark & Hensley / HI / dust polarization) ===")
for q in ["Clark Hensley HI dust polarization", "Clark 2021 dust EB", "HI4PI polarization"]:
    try:
        r = requests.get("https://dataverse.harvard.edu/api/search", params={"q": q, "per_page": 5}, headers=headers, timeout=20)
        if r.status_code == 200:
            items = r.json().get("data", {}).get("items", [])
            print(f"\nDataverse '{q}': {len(items)} items")
            for it in items:
                print(f"  - [{it.get('type')}] {it.get('name')} | {it.get('global_id', it.get('dataset_persistent_id',''))} | {it.get('url')}")
    except Exception as e:
        print(f"Dataverse '{q}' ERR: {e}")
