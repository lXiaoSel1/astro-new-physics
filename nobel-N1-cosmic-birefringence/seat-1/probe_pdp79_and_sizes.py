import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

def fetch_raw(repo, branch, path):
    u = f"https://raw.githubusercontent.com/{repo}/{branch}/{path}"
    r = requests.get(u, headers=headers, timeout=20)
    return r.status_code, r.text

print("=== pdp79/act_dr6_analysis/__init__.py ===")
c, t = fetch_raw("pdp79/act_dr6_analysis", "main", "__init__.py")
print(t)

print("\n=== LilleJohs/cosmic-birefringence-planck-act/beta_mcmc/config.py ===")
c, t = fetch_raw("LilleJohs/cosmic-birefringence-planck-act", "main", "beta_mcmc/config.py")
print(t)

print("\n=== LilleJohs/cosmic-birefringence-planck-act/beta_mcmc/act_dr6/core.py (first 2500 chars) ===")
c, t = fetch_raw("LilleJohs/cosmic-birefringence-planck-act", "main", "beta_mcmc/act_dr6/core.py")
print(t[:2500])

print("\n=== HEAD check on ACT DR6 tarball & Planck/Eskilt files ===")
check_urls = [
    "https://lambda.gsfc.nasa.gov/data/act/pspipe/sacc_files/dr6_data.tar.gz",
    "https://raw.githubusercontent.com/LilleJohs/Observed-EB-Power-Spectrum/main/HFI_f_sky_092_EB_o.npy",
    "https://raw.githubusercontent.com/LilleJohs/Cosmic_Birefringence/master/generate_observed_power_spectra/masks/f.npy",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-full_R3.01.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-full_R3.01.txt",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-full_R3.01.txt",
]
for u in check_urls:
    try:
        r = requests.head(u, headers=headers, timeout=20, allow_redirects=True)
        cl = r.headers.get("Content-Length", "unknown")
        mb = f"{int(cl)/(1024*1024):.2f} MB" if cl.isdigit() else cl
        print(f"  HTTP {r.status_code} | {mb:>10s} | {u}")
    except Exception as e:
        print(f"  ERR | {u} -> {e}")
