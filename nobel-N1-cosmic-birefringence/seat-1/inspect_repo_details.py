import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

def fetch_raw(repo, branch, path):
    u = f"https://raw.githubusercontent.com/{repo}/{branch}/{path}"
    r = requests.get(u, headers=headers, timeout=20)
    return r.status_code, r.text

print("=== 1. LilleJohs/cosmic-birefringence-planck-act README + data_loading + precomputed_loader + releases ===")
for p in ["README.md", "tools/data_loading.py", "beta_mcmc/precomputed_loader.py", "likelihood/compute_psi_ell.py"]:
    c, t = fetch_raw("LilleJohs/cosmic-birefringence-planck-act", "main", p)
    print(f"\n--- {p} (HTTP {c}, {len(t)} chars) ---")
    print(t[:3500])

rel = requests.get("https://api.github.com/repos/LilleJohs/cosmic-birefringence-planck-act/releases", headers=headers, timeout=20)
print("\nReleases of cosmic-birefringence-planck-act:", rel.status_code, rel.text[:500])

print("\n=== 2. pdp79/act_dr6_analysis README + priors.py + notebook URLs ===")
for p in ["README.md", "priors.py"]:
    c, t = fetch_raw("pdp79/act_dr6_analysis", "main", p)
    print(f"\n--- pdp79/{p} (HTTP {c}, {len(t)} chars) ---")
    print(t[:4000])

c, nb = fetch_raw("pdp79/act_dr6_analysis", "main", "reproduce_results.ipynb")
print(f"\n--- pdp79/reproduce_results.ipynb (HTTP {c}, {len(nb)} chars) ---")
urls_in_nb = sorted(set(re.findall(r'https?://[^\s"\'\\<>]+', nb)))
print("URLs in reproduce_results.ipynb:", urls_in_nb[:30])
# also search for file paths (.txt, .fits, .dat, .npy, .npz, .sacc, .tar)
files_in_nb = sorted(set(re.findall(r'[\w/\-\.]+\.(?:txt|dat|fits|npy|npz|sacc|tar\.gz|csv)', nb)))
print("Data filenames in reproduce_results.ipynb:", files_in_nb[:40])

print("\n=== 3. ACTCollaboration/act_dr6_mflike act_dr6.yaml + act_dr6_mflike.py ===")
for p in ["act_dr6_mflike/act_dr6.yaml", "act_dr6_mflike/act_dr6_mflike.py", "act_dr6_mflike/params_systematics.yaml"]:
    c, t = fetch_raw("ACTCollaboration/act_dr6_mflike", "main", p)
    print(f"\n--- mflike/{p} (HTTP {c}) ---")
    print(t[:2500])

print("\n=== 4. LilleJohs/isotropic_birefringence_plot cb_pvalue.py ===")
c, t = fetch_raw("LilleJohs/isotropic_birefringence_plot", "main", "cb_pvalue.py")
print(f"HTTP {c}, len={len(t)}")
print(t[:3000])

print("\n=== 5. seclark/ClarkHensley2019 & BetterForegrounds ===")
for repo in ["seclark/ClarkHensley2019", "seclark/BetterForegrounds"]:
    r = requests.get(f"https://api.github.com/repos/{repo}", headers=headers, timeout=20)
    if r.status_code == 200:
        br = r.json().get("default_branch", "master")
        c, t = fetch_raw(repo, br, "README.md")
        print(f"\n--- {repo} README (HTTP {c}) ---")
        print(t[:2000])
