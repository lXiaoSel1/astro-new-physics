import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

pages = [
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_prod_table.html",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_passbands_prod_table.html",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_harmonic_beams_profiles_prod_table.html",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt",
]

for u in pages:
    try:
        r = requests.get(u, headers=headers, timeout=20)
        print(f"\n=== {u} -> HTTP {r.status_code} ({len(r.text)} B) ===")
        if u.endswith(".txt"):
            print(r.text[:600])
        else:
            links = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', r.text)))
            interesting = [l for l in links if any(k in l.lower() for k in ["dr6", "pspipe", "tar", "fits", "txt", "zip", "sacc", "beam", "get.html", "pol", "cmb", "dust", "powspec", "cl", "cov", "passband", "lambda", "data/"])]
            for lk in interesting[:60]:
                print("  ", lk)
            if len(interesting) > 60:
                print(f"   ... (+{len(interesting)-60} more)")
    except Exception as e:
        print(f"ERR {u}: {e}")

print("\n=== HARVARD DATAVERSE DVN/P41KDE (Clark & Hensley 2019) ===")
try:
    r = requests.get("https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/P41KDE", headers=headers, timeout=20)
    print(f"HTTP {r.status_code}")
    if r.status_code == 200:
        d = r.json()["data"]["latestVersion"]
        files = d.get("files", [])
        print(f"Total files in DVN/P41KDE: {len(files)}")
        for f in files[:25]:
            df = f.get("dataFile", {})
            print(f"  - id={df.get('id')} | {df.get('filename')} | {df.get('filesize',0)/(1024*1024):.2f} MB | md5={df.get('md5')}")
except Exception as e:
    print("DVN ERR:", e)
