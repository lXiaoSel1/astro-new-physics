import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. CHECK LOLLIPOP SOURCE CODE FOR EXACT 897x897 COV LAYOUT & UNITS ===")
for br in ["master", "main"]:
    for path in ["lollipop/lollipop.py", "planck_2020_lollipop/lollipop.py"]:
        u = f"https://raw.githubusercontent.com/planck-npipe/lollipop/{br}/{path}"
        r = requests.get(u, headers=headers, timeout=15)
        if r.status_code == 200:
            print(f"Found {u} ({len(r.text)} B)")
            for line in r.text.splitlines():
                if any(k in line.lower() for k in ["clcov", "cl_loleb", "reshape", "eb", "299", "lmin", "lmax", "block", "mode", "fiducial"]):
                    print("  ", line.strip()[:140])
            break

print("\n=== 2. CHECK ESKILT 2026 & PDP79 & LONAPPAN 2026 EXACT SIGN & CALIBRATION PRIOR TEXT ===")
for url, label, kws in [
    ("https://raw.githubusercontent.com/LilleJohs/cosmic-birefringence-planck-act/main/beta_mcmc/config.py", "Eskilt2026 config.py", ["PRIOR", "SIGMA", "CORR", "ACT", "HFI", "LFI", "TAU"]),
    ("https://raw.githubusercontent.com/LilleJohs/cosmic-birefringence-planck-act/main/beta_mcmc/rotation.py", "Eskilt2026 rotation.py", ["sin", "cos", "rv_a", "R_vec", "Lambda", "EB", "def "]),
    ("https://raw.githubusercontent.com/pdp79/act_dr6_analysis/main/priors.py", "pdp79 priors.py", ["tag_", "s_pa", "rho_", "deg2rad", "prior_"]),
    ("https://raw.githubusercontent.com/antolonappan/cosmic_birefringence/main/src/cosmic_bire/relcal.py", "Lonappan2026 relcal.py", ["D_", "S_", "BE", "EB", "alpha", "sin", "def "]),
]:
    r = requests.get(url, headers=headers, timeout=15)
    print(f"\n--- {label} (HTTP {r.status_code}) ---")
    if r.status_code == 200:
        for line in r.text.splitlines():
            if any(k in line for k in kws):
                print("  ", line[:140])

print("\n=== 3. EXTRACT EXACT CALIBRATION PRIOR TABLES FROM arXiv:2509.13654, 2608.06480, 2612.13768, 2503.14452 ===")
for aid, kws in [
    ("2509.13654", ["0.09", "0.11", "0.1", "Tau A", "optics", "IAU", "HEALPix", "COSMO", "clockwise", "counterclockwise"]),
    ("2608.06480", ["0.31", "0.09", "0.11", "Tau A", "Crab", "1.0", "IAU", "HEALPix", "sign", "353"]),
    ("2612.13768", ["0.09", "0.11", "0.31", "90", "150", "220", "PA5", "PA6", "PA4", "prior", "calibrat"]),
    ("2503.14452", ["pol angle", "polarization angle", "optics", "PA4", "PA5", "PA6", "IAU", "COSMO", "0.09", "0.11"]),
]:
    r = requests.get(f"https://arxiv.org/html/{aid}", headers=headers, timeout=20)
    print(f"\n--- arXiv:{aid} HTML (HTTP {r.status_code}) ---")
    if r.status_code == 200:
        txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r.text))
        for kw in kws:
            m = re.search(re.escape(kw), txt, re.I)
            if m:
                print(f"  [{kw}]: ...{txt[max(0, m.start()-80):m.end()+200]}...")

print("\n=== 4. CHECK FOR TINY (<50 MB) PUBLIC 353 GHz POLARIZED DUST SPECTRUM OR PYSM2 DUST BETA/TEMP ===")
for u in [
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_beta1_ns512.fits",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_beta2_ns512.fits",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_temp1_ns512.fits",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_temp2_ns512.fits",
    "https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_hillipop_EE_v4.2.tar.gz",
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum_R3.01.txt",
]:
    h = requests.head(u, headers=headers, timeout=15)
    cl = h.headers.get("Content-Length", "?")
    mb = f"{int(cl)/1e6:.2f} MB" if cl.isdigit() else cl
    print(f"  HTTP {h.status_code} | {mb:>10s} | {u.split('/')[-1]}")
