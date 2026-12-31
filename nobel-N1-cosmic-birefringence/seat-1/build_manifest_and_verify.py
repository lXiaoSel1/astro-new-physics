import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import datetime
import hashlib
import json
import re
from pathlib import Path
import numpy as np
from astropy.io import fits
import h5py
import requests

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
SEAT1_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1")

# Grab exact HiLLiPoP v4.2 sky fractions from arXiv:2309.10034 HTML
try:
    r = requests.get("https://arxiv.org/html/2309.10034", timeout=15)
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r.text))
    m = re.search(r'52\s*%', txt)
    if m:
        print("HiLLiPoP sky fractions snippet:", txt[max(0, m.start()-260):m.end()+120])
except Exception as e:
    print("HiLLiPoP snippet fetch err:", e)

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

tarball_audit = {}
audit_path = SEAT1_ROOT / "tarball_audit.json"
if audit_path.exists():
    tarball_audit = json.loads(audit_path.read_text(encoding="utf-8"))

# Map relative path prefixes to exact source URL & dataset group
DIRECT_URLS = {
    "act_dr6/binning/binning_50": "https://lambda.gsfc.nasa.gov/data/act/pspipe/binning/binning_50",
    "act_dr6/binning/binning_20": "https://lambda.gsfc.nasa.gov/data/act/pspipe/binning/binning_20",
    "act_dr6/binning/BIN_ACTPOL_50_AMENDED_20_BELOW_576": "https://raw.githubusercontent.com/LilleJohs/cosmic-birefringence-planck-act/main/data/computed/auxiliary/BIN_ACTPOL_50_AMENDED_20_BELOW_576",
    "act_dr6/passbands/AdvACT_Passbands.h5": "https://lambda.gsfc.nasa.gov/data/act/passbands/AdvACT_Passbands.h5",
    "act_dr6/passbands/AdvACT_color_corrections.h5": "https://lambda.gsfc.nasa.gov/data/act/passbands/AdvACT_color_corrections.h5",
    "act_dr6/passbands/passband_dr6_pa4_f150.dat": "https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa4_f150.dat",
    "act_dr6/passbands/passband_dr6_pa4_f220.dat": "https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa4_f220.dat",
    "act_dr6/passbands/passband_dr6_pa5_f090.dat": "https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa5_f090.dat",
    "act_dr6/passbands/passband_dr6_pa5_f150.dat": "https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa5_f150.dat",
    "act_dr6/passbands/passband_dr6_pa6_f090.dat": "https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa6_f090.dat",
    "act_dr6/passbands/passband_dr6_pa6_f150.dat": "https://lambda.gsfc.nasa.gov/data/act/passbands/processed/passband_dr6_pa6_f150.dat",
    "planck_pr4/cl_planck_lolEB_NPIPE_BB.dat": "https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/cl_planck_lolEB_NPIPE_BB.dat",
    "planck_pr4/mask_PR4_Lollipop_ns16.fits": "https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_PR4_Lollipop_ns16.fits",
    "planck_pr4/mask_PR4_Lollipop_ns512.fits": "https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_PR4_Lollipop_ns512.fits",
    "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy": "https://raw.githubusercontent.com/LilleJohs/Observed-EB-Power-Spectrum/main/HFI_f_sky_092_EB_o.npy",
    "planck_pr4/eskilt2022_masks_f_sky.npy": "https://raw.githubusercontent.com/LilleJohs/Cosmic_Birefringence/master/generate_observed_power_spectra/masks/f.npy",
    "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt",
    "planck_pr3/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt",
    "planck_pr3/COM_PowerSpect_CMB-low-ell-BB-full_R3.01.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-low-ell-BB-full_R3.01.txt",
    "planck_pr3/COM_PowerSpect_CMB-TT-binned_R3.01.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-binned_R3.01.txt",
    "planck_pr3/COM_PowerSpect_CMB-TE-binned_R3.02.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-binned_R3.02.txt",
    "planck_pr3/COM_PowerSpect_CMB-EE-binned_R3.02.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-binned_R3.02.txt",
    "planck_pr3/COM_PowerSpect_CMB-EE-full_R3.01.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-full_R3.01.txt",
    "planck_pr3/COM_PowerSpect_CMB-TE-full_R3.01.txt": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-full_R3.01.txt",
    "planck_pr3/HFI_RIMO_R3.00.fits": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/HFI_RIMO_R3.00.fits",
    "planck_pr3/LFI_RIMO_R3.31.fits": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/LFI_RIMO_R3.31.fits",
    "wmap_dr5/wmap_binned_tt_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_tt_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_binned_te_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_te_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_tb_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_binned_ee_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_ee_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_binned_bb_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_binned_bb_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_tb_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_tb_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_ee_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_ee_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_bb_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_bb_spectrum_9yr_v5.txt",
    "wmap_dr5/wmap_te_spectrum_9yr_v5.txt": "https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_te_spectrum_9yr_v5.txt",
    "dust_templates/COM_CompMap_dust-commander_0256_R2.00.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/COM_CompMap_dust-commander_0256_R2.00.fits",
    "dust_templates/pysm2_dust_q_ns512_353GHz.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_q_new.fits",
    "dust_templates/pysm2_dust_u_ns512_353GHz.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_u_new.fits",
    "dust_templates/pysm2_dust_t_ns512_545GHz.fits": "https://portal.nersc.nasa.gov/project/cmb/pysm-data/pysm_2/dust_t_new.fits",
    "dust_templates/pysm2_dust2comp_Q1_ns512_353.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_Q1_ns512_353.fits",
    "dust_templates/pysm2_dust2comp_Q2_ns512_353.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_Q2_ns512_353.fits",
    "dust_templates/pysm2_dust2comp_U1_ns512_353.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_U1_ns512_353.fits",
    "dust_templates/pysm2_dust2comp_U2_ns512_353.fits": "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_U2_ns512_353.fits",
}
# Fix typo in dust_t_new URL above:
DIRECT_URLS["dust_templates/pysm2_dust_t_ns512_545GHz.fits"] = "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_t_new.fits"

def classify_file(rel: str):
    if rel in DIRECT_URLS:
        grp = rel.split("/")[0]
        return grp, DIRECT_URLS[rel]
    if rel.startswith("act_dr6/sacc/"):
        return "act_dr6_sacc", "https://lambda.gsfc.nasa.gov/data/act/pspipe/sacc_files/dr6_data.tar.gz"
    if rel.startswith("act_dr6/spectra_and_cov/binning_50/"):
        return "act_dr6_spectra_bin50", "https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_50.tar.gz"
    if rel.startswith("act_dr6/spectra_and_cov/binning_20/"):
        return "act_dr6_spectra_bin20", "https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_20.tar.gz"
    if rel.startswith("act_dr6/spectra_and_cov/xtra/"):
        return "act_dr6_spectra_xtra", "https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_xtra.tar.gz"
    if rel.startswith("act_dr6/best_fits/dr6_lcdm_best_fits/"):
        return "act_dr6_best_fits_dr6", "https://lambda.gsfc.nasa.gov/data/act/pspipe/best_fits/act_dr6.02_best_fits_dr6_lcdm.tar.gz"
    if rel.startswith("act_dr6/best_fits/pact_lcdm_best_fits/"):
        return "act_dr6_best_fits_pact", "https://lambda.gsfc.nasa.gov/data/act/pspipe/best_fits/act_dr6.02_best_fits_pact_lcdm.tar.gz"
    if rel.startswith("planck_pr4/planck_2020/lollipop/"):
        return "planck_pr4_lollipop", "https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_lollipop.tar.gz"
    if rel.startswith("planck_pr4/hillipop_v4.2_bin/"):
        return "planck_pr4_hillipop_v42", "https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_hillipop_TTTEEE_bin_v4.2.tar.gz"
    if rel.startswith("wmap_dr5/bandpasses/"):
        return "wmap_dr5_bandpasses", "https://lambda.gsfc.nasa.gov/data/map/dr5/ancillary/response/wmap_bandpass_v5.tar.gz"
    return "other", "unknown"

def verify_load(path: Path) -> tuple[bool, str]:
    suf = path.suffix.lower()
    try:
        if suf == ".npy":
            a = np.load(path, allow_pickle=False)
            return bool(np.all(np.isfinite(a))), f"npy shape={a.shape} dtype={a.dtype}"
        elif suf == ".fits":
            with fits.open(path, memmap=True) as hdul:
                n_hdu = len(hdul)
                # verify first non-empty HDU loads
                info = f"fits hdus={n_hdu}"
                for h in hdul:
                    if h.data is not None:
                        info += f" first_data={h.name}:{h.data.shape}"
                        break
                return True, info
        elif suf == ".h5":
            with h5py.File(path, "r") as hf:
                return True, f"h5 keys={list(hf.keys())}"
        elif suf in (".txt", ".dat", ".cbp") or path.name in ("binning_50", "binning_20", "BIN_ACTPOL_50_AMENDED_20_BELOW_576"):
            a = np.loadtxt(path, comments="#")
            return bool(np.all(np.isfinite(a))), f"ascii shape={a.shape}"
        else:
            return True, f"raw size={path.stat().st_size}"
    except Exception as e:
        return False, f"LOAD_ERROR: {type(e).__name__}: {e}"

files_list = []
group_stats = {}
fail_count = 0
total_bytes = 0

for p in sorted(DATA_ROOT.rglob("*")):
    if not p.is_file() or p.name == "manifest.json":
        continue
    rel = p.relative_to(DATA_ROOT).as_posix()
    sz = p.stat().st_size
    total_bytes += sz
    grp, src_url = classify_file(rel)
    ok, note = verify_load(p)
    if not ok:
        fail_count += 1
        print(f"LOAD FAIL: {rel} -> {note}")
    digest = sha256_file(p)
    files_list.append({
        "path": rel,
        "bytes": sz,
        "sha256": digest,
        "group": grp,
        "source_url": src_url,
        "load_verified": ok,
        "summary": note,
    })
    gs = group_stats.setdefault(grp, {"file_count": 0, "total_bytes": 0, "all_loaded": True, "source_urls": set()})
    gs["file_count"] += 1
    gs["total_bytes"] += sz
    gs["all_loaded"] = gs["all_loaded"] and ok
    gs["source_urls"].add(src_url)

for grp, gs in group_stats.items():
    gs["source_urls"] = sorted(gs["source_urls"])
    gs["total_mb"] = round(gs["total_bytes"] / (1024**2), 3)

manifest = {
    "schema_version": "1.0",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "workspace_data_root": str(DATA_ROOT),
    "total_files": len(files_list),
    "total_bytes": total_bytes,
    "total_mb": round(total_bytes / (1024**2), 3),
    "total_gb": round(total_bytes / (1024**3), 4),
    "disk_cap_gb": 1.5,
    "within_disk_cap": total_bytes < 1.5 * (1024**3),
    "all_files_load_verified": (fail_count == 0),
    "load_failures": fail_count,
    "dataset_metadata": {
        "act_dr6": {
            "primary_papers": ["arXiv:2503.14452 (Louis et al. 2025)", "arXiv:2503.14451 (Naess et al. 2025)", "arXiv:2509.13654 (Diego-Palazuelos & Komatsu 2025)", "arXiv:2608.06480 (Eskilt 2026)"],
            "frequency_bands": ["pa4_f220 (182-277 GHz)", "pa5_f090 (77-112 GHz)", "pa5_f150 (124-172 GHz)", "pa6_f090 (77-112 GHz)", "pa6_f150 (124-172 GHz)"],
            "excluded_band": "pa4_f150 (excluded by ACT Collaboration due to null-test failures)",
            "sky_area_deg2": 10000,
            "f_sky_approx": 0.242,
            "ell_range_sacc": [63.5, 7525.5],
            "ell_cuts_birefringence_table1": {"pa4_f220": 1000.5, "pa5_f090": 1000.5, "pa5_f150": 800.5, "pa6_f090": 1000.5, "pa6_f150": 600.5},
            "units": "D_ell = ell*(ell+1)*C_ell/(2*pi) in uK_CMB^2",
            "polarization_convention": "COSMO/HEALPix sign in released EB/TB spectra (positive beta ~ +0.2 deg gives positive EB ~ +sin(4*beta)/2*(EE-BB))",
            "calibration_note": "v1.0/dr6_data.fits is pre-marginalization SACC input (differs by ~0.19% from calibrated ASCII spectra_and_cov/binning_50/*.dat where best-fit cal & pol_eff are applied)",
        },
        "planck_pr4_hillipop_v42": {
            "primary_papers": ["arXiv:2007.04997 (Planck NPIPE)", "arXiv:2309.10034 (Tristram et al. 2024)"],
            "maps_and_frequencies": ["100A", "100B", "143A", "143B", "217A", "217B"],
            "n_ordered_cross_spectra": 36,
            "hdu_cl_rows": ["0: TT", "1: EE", "2: BB", "3: TE", "4: TB", "5: EB"],
            "ell_range": [2, 2800],
            "units": "D_ell in K_CMB^2 (multiply by 1e12 for uK_CMB^2)",
            "polarization_convention": "COSMO/HEALPix (verified: Row 5 EB gives positive alpha+beta ~ +0.30 deg matching Eskilt 2023)",
            "dust_fg_templates_included": ["DUST_Planck_PR4_model_v4.2_TT/EE/TE/ET.txt (100/143/217 GHz, ell=2..2999)"],
        },
        "planck_pr4_lollipop": {
            "primary_papers": ["arXiv:2010.01139 (Tristram et al. 2021)", "arXiv:2112.07961 (Tristram et al. 2022)"],
            "spectra": ["EE", "BB", "EB"],
            "ell_range": [2, 300],
            "f_sky_mask_ns512": 0.4124,
            "f_sky_mask_ns16": 0.4144,
            "units": "C_ell or D_ell (verify header/fiducial; fiducial_lolEB_planck2018_tensor_lensedCls.dat provided alongside)",
        },
        "planck_pr4_eskilt2023_hfi_eb": {
            "primary_papers": ["arXiv:2303.15369 (Eskilt et al. 2023)", "arXiv:2205.13962 (Eskilt & Komatsu 2022)"],
            "frequency_bands": "Planck PR4 NPIPE HFI stacked (100, 143, 217, 353 GHz detector splits)",
            "ell_range": [51, 1490],
            "delta_ell": 20,
            "n_bins": 72,
            "f_sky": 0.9164,
            "units": "C_ell^{EB} in uK_CMB^2 (beam-deconvolved)",
        },
        "planck_pr3_2018": {
            "primary_papers": ["arXiv:1807.06209 (Planck 2018 VI)", "arXiv:1907.12875 (Planck 2018 V)"],
            "theory_ell_range": [2, 2508],
            "low_ell_eb_bb_range": [2, 29],
            "rimo_bandpasses": ["HFI 100/143/217/353/545/857 GHz", "LFI 30/44/70 GHz"],
            "units": "D_ell in uK_CMB^2",
        },
        "wmap_dr5_9yr": {
            "primary_papers": ["arXiv:1212.5225 (Bennett et al. 2013)", "arXiv:1212.5226 (Hinshaw et al. 2013)"],
            "spectra": ["TT", "TE", "TB", "EE", "BB"],
            "frequency_bands": ["K (23 GHz)", "Ka (33 GHz)", "Q (41 GHz)", "V (61 GHz)", "W (94 GHz)"],
            "units": "D_ell in uK_CMB^2",
        },
        "dust_templates_planck_pysm2": {
            "primary_papers": ["Planck 2015 X (Commander)", "Thorne et al. 2017 (PySM, arXiv:1608.02841)", "Meisner & Finkbeiner 2015 (2-comp dust)"],
            "maps": ["Commander dust I/T/beta (NSIDE=256, NESTED)", "PySM2 353 GHz Q/U & 545 GHz I (NSIDE=512, RING)", "PySM2 2-component decorrelated Q1/Q2/U1/U2 at 353 GHz (NSIDE=512, RING)"],
        },
    },
    "deleted_duplicate_archives_audit": tarball_audit,
    "group_summary": group_stats,
    "files": files_list,
}

manifest_path = DATA_ROOT / "manifest.json"
manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
print(f"\nWrote {manifest_path}")
print(f"Total files: {len(files_list)} | Total size: {manifest['total_mb']:.2f} MB ({manifest['total_gb']:.4f} GB) | Load failures: {fail_count}")
for grp, gs in sorted(group_stats.items()):
    print(f"  {grp:28s}: {gs['file_count']:4d} files | {gs['total_mb']:8.3f} MB | ok={gs['all_loaded']}")
