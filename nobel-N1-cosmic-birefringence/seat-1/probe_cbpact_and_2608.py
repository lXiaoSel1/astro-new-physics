import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Check arXiv:2612.13768 and arXiv:2608.06480 abs + html ===")
for aid in ["2612.13768", "2608.06480"]:
    r = requests.get(f"https://arxiv.org/abs/{aid}", headers=headers, timeout=20)
    print(f"\n--- arXiv:{aid} (HTTP {r.status_code}) ---")
    # extract title, authors, abstract, comments
    for pat, label in [
        (r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', "Title"),
        (r'<div class="dateline">(.*?)</div>', "Date"),
        (r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>', "Abstract"),
        (r'<td class="tablecell comments mathjax">(.*?)</td>', "Comments"),
    ]:
        m = re.search(pat, r.text, re.S)
        if m:
            txt = re.sub(r'<[^>]+>', ' ', m.group(1)).strip()
            txt = re.sub(r'\s+', ' ', txt)
            print(f"  {label}: {txt[:800]}")
    # check html version for data/zenodo/github links
    rh = requests.get(f"https://arxiv.org/html/{aid}", headers=headers, timeout=20)
    print(f"  arxiv HTML HTTP {rh.status_code}, len={len(rh.text)}")
    if rh.status_code == 200:
        links = sorted(set(re.findall(r'https?://[^\s"\'<>)]+', rh.text)))
        data_links = [l for l in links if any(k in l.lower() for k in ["github", "zenodo", "drive.google", "nersc", "lambda", "osf", "figshare", "dataverse", "dropbox", "huggingface"])]
        print("  HTML data links:", data_links[:25])

print("\n=== 2. Probe GitHub antolonappan/cbpact ===")
# Try raw README & GitHub API (in case rate limit allows)
for br in ["main", "master"]:
    r = requests.get(f"https://raw.githubusercontent.com/antolonappan/cbpact/{br}/README.md", headers=headers, timeout=20)
    if r.status_code == 200:
        print(f"README ({br}, {len(r.text)} B):")
        print(r.text[:3500])
        break
    else:
        print(f"README ({br}) HTTP {r.status_code}")

r_api = requests.get("https://api.github.com/repos/antolonappan/cbpact", headers=headers, timeout=20)
print("GitHub API repo:", r_api.status_code)
if r_api.status_code == 200:
    meta = r_api.json()
    br = meta.get("default_branch", "main")
    print(f"  branch={br} | size={meta.get('size')}KB | pushed={meta.get('pushed_at')} | desc={meta.get('description')}")
    tr = requests.get(f"https://api.github.com/repos/antolonappan/cbpact/git/trees/{br}?recursive=1", headers=headers, timeout=20)
    if tr.status_code == 200:
        tree = tr.json().get("tree", [])
        print(f"  tree entries: {len(tree)}")
        for it in tree[:100]:
            if it["type"] == "blob":
                print(f"    [{it.get('size',0):>9d} B] {it['path']}")
    rel = requests.get("https://api.github.com/repos/antolonappan/cbpact/releases", headers=headers, timeout=20)
    print("  releases:", rel.status_code, rel.text[:500])
else:
    # Scrape GitHub HTML file list if API rate-limited
    rh = requests.get("https://github.com/antolonappan/cbpact", headers=headers, timeout=20)
    print("GitHub HTML HTTP", rh.status_code)
    links = sorted(set(re.findall(r'href="(/antolonappan/cbpact/(?:blob|tree)/[^"]+)"', rh.text)))
    for lk in links[:40]:
        print("  ", lk)

print("\n=== 3. Also check LilleJohs/cosmic-birefringence-planck-act full README tail & Zenodo for Eskilt 2026 / Lonappan 2026 ===")
r = requests.get("https://raw.githubusercontent.com/LilleJohs/cosmic-birefringence-planck-act/main/README.md", headers=headers, timeout=20)
if r.status_code == 200:
    print("Eskilt 2026 README tail:")
    print(r.text[1500:])

for q in ["Lonappan birefringence", "cbpact", "2608.06480", "2612.13768"]:
    rz = requests.get("https://zenodo.org/api/records", params={"q": q, "size": 5}, headers=headers, timeout=15)
    if rz.status_code == 200:
        hits = rz.json().get("hits", {}).get("hits", [])
        print(f"\nZenodo '{q}': {len(hits)} hits")
        for h in hits:
            print("  ", h.get("doi"), "|", h.get("metadata",{}).get("title","")[:90], "| files:", [(f.get("key"), round(f.get("size",0)/1e6, 2)) for f in h.get("files",[])[:5]])
