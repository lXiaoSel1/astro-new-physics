import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import sys
import json
import importlib
import urllib.request
import urllib.error

print("=== PYTHON ENVIRONMENT ===")
print("Python:", sys.version)
pkgs = [
    "numpy", "scipy", "astropy", "astropy_healpix", "matplotlib",
    "pandas", "requests", "h5py", "fitsio", "healpy", "sacc",
    "camb", "sympy", "numba", "pymaster", "ducc0", "shtns",
    "spherical", "py3nj", "wigner", "emcee", "corner", "yaml", "lxml"
]
for p in pkgs:
    try:
        m = importlib.import_module(p)
        ver = getattr(m, "__version__", "installed")
        print(f"OK: {p} == {ver}")
    except Exception as e:
        print(f"NO: {p} ({type(e).__name__})")

import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

def fetch_json(url):
    try:
        r = requests.get(url, headers=headers, timeout=20)
        return r.status_code, (r.json() if r.status_code == 200 else r.text[:300])
    except Exception as e:
        return -1, str(e)

print("\n=== GITHUB USER REPOS ===")
for user in ["LilleJohs", "pdp79", "YutoMinami", "seclark", "L-Vacher", "ACTCollaboration"]:
    code, data = fetch_json(f"https://api.github.com/users/{user}/repos?per_page=100&sort=updated")
    if code == 200 and isinstance(data, list):
        print(f"\nUser {user}: {len(data)} repos")
        for repo in data:
            name = repo["name"]
            desc = (repo.get("description") or "")[:90]
            upd = repo.get("updated_at", "")
            sz = repo.get("size", 0)
            if user != "ACTCollaboration" or any(k in (name + desc).lower() for k in ["dr6", "biref", "mflike", "lite", "notebook", "eb", "pol"]):
                print(f"  - {user}/{name} | size={sz}KB | updated={upd} | {desc}")
    else:
        print(f"\nUser {user}: HTTP {code} -> {str(data)[:150]}")

print("\n=== ARXIV METADATA & ANCILLARY CHECK ===")
arxiv_ids = ["2608.06480", "2509.13654", "2205.13962", "2201.07682", "2011.11254", "2105.00120"]
for aid in arxiv_ids:
    abs_url = f"https://arxiv.org/abs/{aid}"
    src_url = f"https://arxiv.org/src/{aid}/anc"
    try:
        r = requests.get(abs_url, headers=headers, timeout=20)
        has_anc = ("Ancillary files" in r.text) or ("/src/" + aid + "/anc" in r.text)
        # extract title roughly
        t_start = r.text.find('<h1 class="title mathjax">')
        title = ""
        if t_start != -1:
            t_end = r.text.find("</h1>", t_start)
            title = r.text[t_start:t_end].replace('<h1 class="title mathjax"><span class="descriptor">Title:</span>', '').strip()
        d_start = r.text.find('<div class="dateline">')
        dateline = ""
        if d_start != -1:
            d_end = r.text.find("</div>", d_start)
            dateline = r.text[d_start:d_end].replace('<div class="dateline">', '').strip()
        # look for github/zenodo/lambda links in abstract/comments
        links = []
        for kw in ["github.com", "zenodo.org", "lambda.gsfc", "pla.esac", "dataverse", "osf.io"]:
            if kw in r.text.lower():
                links.append(kw)
        print(f"arXiv:{aid} | HTTP {r.status_code} | anc={has_anc} | links={links} | {dateline} | {title[:100]}")
        if has_anc:
            r2 = requests.get(src_url, headers=headers, timeout=20)
            print(f"   anc page HTTP {r2.status_code}, len={len(r2.text)}")
    except Exception as e:
        print(f"arXiv:{aid} ERROR: {e}")
