import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

repos = [
    "LilleJohs/cosmic-birefringence-planck-act",
    "LilleJohs/Observed-EB-Power-Spectrum",
    "LilleJohs/Cosmic_Birefringence",
    "LilleJohs/isotropic_birefringence_plot",
    "pdp79/act_dr6_analysis",
    "YutoMinami/BirefringenceFitter",
    "ACTCollaboration/act_dr6_mflike",
    "ACTCollaboration/cosmicbirefringence",
    "georgehalal/sphericalrht",
    "chervias/DustFilaments",
]

for repo in repos:
    print("\n" + "="*70)
    print(f"REPO: {repo}")
    r = requests.get(f"https://api.github.com/repos/{repo}", headers=headers, timeout=20)
    if r.status_code != 200:
        print(f"  HTTP {r.status_code}: {r.text[:200]}")
        continue
    meta = r.json()
    branch = meta.get("default_branch", "main")
    print(f"  default_branch={branch} | size={meta.get('size')}KB | pushed_at={meta.get('pushed_at')}")
    tr = requests.get(f"https://api.github.com/repos/{repo}/git/trees/{branch}?recursive=1", headers=headers, timeout=20)
    if tr.status_code == 200:
        tree = tr.json().get("tree", [])
        print(f"  total entries: {len(tree)}")
        for item in tree[:80]:
            if item["type"] == "blob":
                print(f"    [{item.get('size', 0):>9d} B] {item['path']}")
        if len(tree) > 80:
            print(f"    ... ({len(tree)-80} more entries)")
    # fetch README
    rm = requests.get(f"https://api.github.com/repos/{repo}/readme", headers=headers, timeout=20)
    if rm.status_code == 200:
        dl = rm.json().get("download_url")
        if dl:
            txt = requests.get(dl, headers=headers, timeout=20).text
            print("  --- README (first 1800 chars) ---")
            print(txt[:1800])
