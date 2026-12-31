import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import io
import zipfile
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Zenodo 22188198 (Lonappan arXiv:2609.09149 archive) ===")
r = requests.get("https://zenodo.org/api/records/22188198", headers=headers, timeout=20)
print("Zenodo 22188198 HTTP", r.status_code)
if r.status_code == 200:
    j = r.json()
    md = j.get("metadata", {})
    print("  title:", md.get("title"))
    print("  date:", md.get("publication_date"))
    for f in j.get("files", []):
        print(f"  file: {f.get('key')} ({f.get('size',0)/1e6:.2f} MB) -> {f.get('links',{}).get('self')}")

print("\n=== 2. Inspect antolonappan/cosmic_birefringence and antolonappan/cbdb zip archives ===")
for repo in ["antolonappan/cosmic_birefringence", "antolonappan/cbdb"]:
    for br in ["main", "master"]:
        u = f"https://github.com/{repo}/archive/refs/heads/{br}.zip"
        resp = requests.get(u, headers=headers, timeout=30)
        if resp.status_code == 200:
            zf = zipfile.ZipFile(io.BytesIO(resp.content))
            infos = [i for i in zf.infolist() if not i.is_dir()]
            print(f"\n{repo} ({br}): zip={len(resp.content)/1e6:.2f} MB, {len(infos)} files, unpacked={sum(i.file_size for i in infos)/1e6:.2f} MB")
            for info in infos[:50]:
                print(f"  [{info.file_size:>9d} B] {info.filename}")
            if len(infos) > 50:
                print(f"  ... (+{len(infos)-50} more)")
            break

print("\n=== 3. Check Zenodo records by Eskilt or Lonappan (creator search) ===")
for q in ["creators.name:Eskilt", "creators.name:Lonappan"]:
    r = requests.get("https://zenodo.org/api/records", params={"q": q, "size": 10}, headers=headers, timeout=20)
    print(f"\nZenodo {q} -> HTTP {r.status_code}")
    if r.status_code == 200:
        for h in r.json().get("hits", {}).get("hits", []):
            md = h.get("metadata", {})
            files = [(f.get("key"), round(f.get("size",0)/1e6, 2)) for f in h.get("files", [])[:5]]
            print(f"  [{md.get('publication_date')}] {h.get('doi')} | {md.get('title','')[:85]} | files={files}")
