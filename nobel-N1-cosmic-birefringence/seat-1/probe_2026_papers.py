import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Check antolonappan GitHub repos & cbpact branches via HTML ===")
for u in [
    "https://github.com/antolonappan?tab=repositories",
    "https://github.com/antolonappan/cbpact/branches",
    "https://github.com/antolonappan/cbpact/tags",
    "https://github.com/LilleJohs/cosmic-birefringence-planck-act/branches",
    "https://github.com/LilleJohs/cosmic-birefringence-planck-act/tags",
]:
    r = requests.get(u, headers=headers, timeout=20)
    print(f"\n{u} -> HTTP {r.status_code}")
    if "repositories" in u:
        repos = sorted(set(re.findall(r'href="(/antolonappan/[^"/?#]+)"', r.text)))
        for rp in repos:
            if not any(x in rp for x in ["followers", "following", "stars", "projects", "packages"]):
                print("  repo:", rp)
    else:
        for pat in [r'"name":"([^"]+)"', r'branch-name[^>]*>([^<]+)<']:
            matches = sorted(set(re.findall(pat, r.text)))
            if matches:
                print("  matches:", matches[:15])

print("\n=== 2. Inspect arXiv:2608.06480 & 2609.09149 & 2612.13768 HTML for ALL URLs and data mentions ===")
for aid in ["2608.06480", "2609.09149", "2612.13768"]:
    r = requests.get(f"https://arxiv.org/html/{aid}", headers=headers, timeout=20)
    print(f"\n--- arXiv:{aid} HTML HTTP {r.status_code} ---")
    if r.status_code == 200:
        urls = sorted(set(re.findall(r'https?://[^\s"\'<>)]+', r.text)))
        urls = [u for u in urls if not any(x in u for x in ["w3.org", "arxiv.org/html_feedback", "LaTeXML", "creativecommons", "schema.org", "doi.org/10.48550"])]
        print("  External URLs:", urls[:30])
        txt = re.sub(r'<[^>]+>', ' ', r.text)
        txt = re.sub(r'\s+', ' ', txt)
        for kw in ["publicly available", "zenodo", "drive.google", "nersc", "npz", "github.com", "likelihood products", "data availability", "Table 1", "Table I"]:
            for m in re.finditer(re.escape(kw), txt, re.I):
                s = max(0, m.start() - 100)
                e = min(len(txt), m.end() + 260)
                print(f"  [{kw}]: ...{txt[s:e]}...")
                break
