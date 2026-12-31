import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== ZENODO SEARCHES ===")
queries = [
    "cosmic birefringence",
    "Eskilt birefringence",
    "Diego-Palazuelos",
    "Clark Hensley HI dust polarization",
    "sphericalrht",
    "ACT DR6 power spectra",
    "Planck NPIPE EB",
]
for q in queries:
    try:
        r = requests.get("https://zenodo.org/api/records", params={"q": q, "size": 5}, headers=headers, timeout=20)
        if r.status_code == 200:
            hits = r.json().get("hits", {}).get("hits", [])
            print(f"\nZenodo query '{q}': {len(hits)} hits")
            for h in hits:
                md = h.get("metadata", {})
                title = md.get("title", "")[:90]
                doi = h.get("doi", "")
                pub = md.get("publication_date", "")
                files = h.get("files", [])
                tot_mb = sum(f.get("size", 0) for f in files) / (1024*1024)
                print(f"  - [{pub}] {doi} ({len(files)} files, {tot_mb:.1f} MB) | {title}")
                for f in files[:6]:
                    print(f"      * {f.get('key')} ({f.get('size',0)/(1024*1024):.2f} MB) -> {f.get('links',{}).get('self')}")
        else:
            print(f"Zenodo '{q}' HTTP {r.status_code}")
    except Exception as e:
        print(f"Zenodo '{q}' ERR: {e}")

print("\n=== LAMBDA ACT DR6 & PLANCK CHECK ===")
urls = [
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_get.html",
    "https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_info.html",
    "https://lambda.gsfc.nasa.gov/data/act/pspipe/sacc_files/",
    "https://lambda.gsfc.nasa.gov/product/planck/curr/planck_2018_get.html",
    "https://lambda.gsfc.nasa.gov/product/wmap/dr5/powspec_get.html",
]
for u in urls:
    try:
        r = requests.get(u, headers=headers, timeout=20)
        print(f"\nURL {u} -> HTTP {r.status_code}, len={len(r.text)}")
        # print matching .tar.gz / .fits / .txt / .dat / .zip / .hdf5 links
        import re
        links = re.findall(r'href=["\']([^"\']+\.(?:tar\.gz|tgz|fits|txt|dat|zip|h5|hdf5|csv|npy|npz))["\']', r.text, re.I)
        for lk in links[:20]:
            print(f"   link: {lk}")
        if len(links) > 20:
            print(f"   ... ({len(links)-20} more links)")
    except Exception as e:
        print(f"URL {u} ERR: {e}")
