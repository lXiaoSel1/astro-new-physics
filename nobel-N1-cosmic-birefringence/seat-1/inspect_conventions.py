import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

def fetch_raw(repo, branch, path):
    r = requests.get(f"https://raw.githubusercontent.com/{repo}/{branch}/{path}", headers=headers, timeout=20)
    return r.status_code, r.text

print("=== 1. LilleJohs/Observed-EB-Power-Spectrum/tutorial.ipynb code cells ===")
c, t = fetch_raw("LilleJohs/Observed-EB-Power-Spectrum", "main", "tutorial.ipynb")
if c == 200:
    nb = json.loads(t)
    for i, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") in ("markdown", "code"):
            src = "".join(cell.get("source", []))
            print(f"\n[Cell {i} ({cell['cell_type']})]:\n{src[:1200]}")

print("\n=== 2. LilleJohs/cosmic-birefringence-planck-act/beta_mcmc/rotation.py ===")
c, t = fetch_raw("LilleJohs/cosmic-birefringence-planck-act", "main", "beta_mcmc/rotation.py")
print(t[:3000])

print("\n=== 3. LilleJohs/cosmic-birefringence-planck-act/likelihood/likelihood_config.py ===")
c, t = fetch_raw("LilleJohs/cosmic-birefringence-planck-act", "main", "likelihood/likelihood_config.py")
print(t[:3000])
