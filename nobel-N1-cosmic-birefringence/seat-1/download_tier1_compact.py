import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import re
import tarfile
from pathlib import Path
import requests

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
DATA_ROOT.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "astro-n1-research-hunter/1.0"}

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download(url: str, rel_path: str):
    out = DATA_ROOT / rel_path
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and out.stat().st_size > 0:
        print(f"EXISTS  [{out.stat().st_size:>10d} B] {rel_path} | sha256={sha256_file(out)[:16]}...")
        return out
    r = requests.get(url, headers=HEADERS, stream=True, timeout=60)
    r.raise_for_status()
    tmp = out.with_suffix(out.suffix + ".part")
    with open(tmp, "wb") as f:
        for chunk in r.iter_content(chunk_size=1 << 18):
            if chunk:
                f.write(chunk)
    tmp.replace(out)
    sz = out.stat().st_size
    print(f"FETCHED [{sz:>10d} B] {rel_path} | sha256={sha256_file(out)[:16]}...")
    return out

TARGETS = [
    # ACT DR6.02 compact ASCII spectra & cov, best fits, binning, passbands
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_50.tar.gz", "act_dr6/act_dr6.02_spectra_and_cov_binning_50.tar.gz"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_20.tar.gz", "act_dr6/act_dr6.02_spectra_and_cov_binning_20.tar.gz"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_xtra.tar.gz", "act_dr6/act_dr6.02_spectra_and_cov_xtra.tar.gz"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/best_fits/act_dr6.02_best_fits_dr6_lcdm.tar.gz", "act_dr6/act_dr6.02_best_fits_dr6_lcdm.tar.gz"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/best_fits/act_dr6.02_best_fits_pact_lcdm.tar.gz", "act_dr6/act_dr6.02_best_fits_pact_lcdm.tar.gz"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/binning/binning_50", "act_dr6/binning/binning_50"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/binning/binning_20", "act_dr6/binning/binning_20"),
    ("https://raw.githubusercontent.com/LilleJohs/cosmic-birefringence-planck-act/main/data/computed/auxiliary/BIN_ACTPOL_50_AMENDED_20_BELOW_576", "act_dr6/binning/BIN_ACTPOL_50_AMENDED_20_BELOW_576"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/AdvACT_Passbands.h5", "act_dr6/passbands/AdvACT_Passbands.h5"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/AdvACT_color_corrections.h5", "act_dr6/passbands/AdvACT_color_corrections.h5"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa4_f150.dat", "act_dr6/passbands/passband_dr6_pa4_f150.dat"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa4_f220.dat", "act_dr6/passbands/passband_dr6_pa4_f220.dat"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa5_f090.dat", "act_dr6/passbands/passband_dr6_pa5_f090.dat"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa5_f150.dat", "act_dr6/passbands/passband_dr6_pa5_f150.dat"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa6_f090.dat", "act_dr6/passbands/passband_dr6_pa6_f090.dat"),
    ("https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa6_f150.dat", "act_dr6/passbands/passband_dr6_pa6_f150.dat"),
    # Planck PR4 (NPIPE) compact low-ell LoLLiPoP + Eskilt HFI stacked EB + masks
    ("https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_lollipop.tar.gz", "planck_pr4/planck_2020_lollipop.tar.gz"),
    ("https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/cl_planck_lolEB_NPIPE_BB.dat", "planck_pr4/cl_planck_lolEB_NPIPE_BB.dat"),
    ("https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_PR4_Lollipop_ns16.fits", "planck_pr4/mask_PR4_Lollipop_ns16.fits"),
    ("https://raw.githubusercontent.com/LilleJohs/Observed-EB-Power-Spectrum/main/HFI_f_sky_092_EB_o.npy", "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy"),
    ("https://raw.githubusercontent.com/LilleJohs/Cosmic_Birefringence/master/generate_observed_power_spectra/masks/f.npy", "planck_pr4/eskilt2022_masks_f_sky.npy"),
    # Planck PR3 (2018) theory, CMB spectra, low-ell EB/BB, and HFI/LFI RIMO bandpasses
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt", "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt", "planck_pr3/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-low-ell-BB-full_R3.01.txt", "planck_pr3/COM_PowerSpect_CMB-low-ell-BB-full_R3.01.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-binned_R3.01.txt", "planck_pr3/COM_PowerSpect_CMB-TT-binned_R3.01.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-binned_R3.02.txt", "planck_pr3/COM_PowerSpect_CMB-TE-binned_R3.02.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-binned_R3.02.txt", "planck_pr3/COM_PowerSpect_CMB-EE-binned_R3.02.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-full_R3.01.txt", "planck_pr3/COM_PowerSpect_CMB-EE-full_R3.01.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-full_R3.01.txt", "planck_pr3/COM_PowerSpect_CMB-TE-full_R3.01.txt"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/HFI_RIMO_R3.00.fits", "planck_pr3/HFI_RIMO_R3.00.fits"),
    ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/LFI_RIMO_R3.31.fits", "planck_pr3/LFI_RIMO_R3.31.fits"),
    # WMAP 9-yr (DR5) TT, TE, TB, EE, BB spectra + bandpasses
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_tt_spectrum_9yr_v5.txt", "wmap_dr5/wmap_binned_tt_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_te_spectrum_9yr_v5.txt", "wmap_dr5/wmap_binned_te_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_tb_spectrum_9yr_v5.txt", "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_ee_spectrum_9yr_v5.txt", "wmap_dr5/wmap_binned_ee_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_bb_spectrum_9yr_v5.txt", "wmap_dr5/wmap_binned_bb_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_tb_spectrum_9yr_v5.txt", "wmap_dr5/wmap_tb_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_ee_spectrum_9yr_v5.txt", "wmap_dr5/wmap_ee_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_bb_spectrum_9yr_v5.txt", "wmap_dr5/wmap_bb_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_te_spectrum_9yr_v5.txt", "wmap_dr5/wmap_te_spectrum_9yr_v5.txt"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/ancillary/response/wmap_bandpass_v5.tar.gz", "wmap_dr5/wmap_bandpass_v5.tar.gz"),
]

print("=== DOWNLOADING COMPACT TIER 1-4 DATASETS ===")
for url, rel in TARGETS:
    try:
        download(url, rel)
    except Exception as e:
        print(f"FAILED  {rel}: {e}")

print("\n=== INSPECTING TARBALL CONTENTS ===")
for tb_rel in [
    "act_dr6/act_dr6.02_spectra_and_cov_binning_50.tar.gz",
    "act_dr6/act_dr6.02_spectra_and_cov_binning_20.tar.gz",
    "act_dr6/act_dr6.02_spectra_and_cov_xtra.tar.gz",
    "act_dr6/act_dr6.02_best_fits_dr6_lcdm.tar.gz",
    "planck_pr4/planck_2020_lollipop.tar.gz",
    "wmap_dr5/wmap_bandpass_v5.tar.gz",
]:
    p = DATA_ROOT / tb_rel
    if p.exists():
        with tarfile.open(p, "r:gz") as tf:
            members = tf.getmembers()
            tot_mb = sum(m.size for m in members) / (1024*1024)
            print(f"\n{tb_rel}: {len(members)} members, unpacked={tot_mb:.2f} MB")
            for m in members[:25]:
                print(f"   {m.name} ({m.size} B)")
            if len(members) > 25:
                print(f"   ... (+{len(members)-25} more)")

print("\n=== CHECK PYSM COMPACT DUST TEMPLATE SIZES ===")
for u in [
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/COM_CompMap_dust-commander_0256_R2.00.fits",
    "https://portal.nersc.gov/project/cmb/pysm-data/mkd_dust/512/",
]:
    if u.endswith("/"):
        r = requests.get(u, headers=HEADERS, timeout=15)
        print(f"\n{u} -> HTTP {r.status_code}")
        for lk in re.findall(r'href="([^"]+)"', r.text)[:20]:
            if not lk.startswith("?"):
                print("  ", lk)
    else:
        h = requests.head(u, headers=HEADERS, timeout=15)
        cl = h.headers.get("Content-Length", "?")
        print(f"{u.split('/')[-1]}: HTTP {h.status_code}, {int(cl)/(1024*1024) if cl.isdigit() else cl:.2f} MB")
