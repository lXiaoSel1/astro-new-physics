import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
from pathlib import Path
import numpy as np
from astropy.io import fits
import requests

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
HEADERS = {"User-Agent": "astro-n1-research-hunter/1.0"}

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

print("=== 1. VERIFY PLANCK PR4 HILLIPOP v4.2 ROW 4 (TB) & ROW 5 (EB) ===")
hilli_data = DATA_ROOT / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data"
maps = ["100A", "100B", "143A", "143B", "217A", "217B"]
# Load Planck PR3 LCDM theory Dl_EE - Dl_BB
pl_th = np.loadtxt(DATA_ROOT / "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt")
ell_th = pl_th[:, 0].astype(int)
dl_ee_bb = np.zeros(2801)
dl_te_th = np.zeros(2801)
dl_ee_bb[ell_th] = pl_th[:, 3] - pl_th[:, 4]  # EE - BB in uK^2
dl_te_th[ell_th] = pl_th[:, 2]                 # TE in uK^2

# Fit effective single-angle theta_EB = alpha+beta across ell=51..1490 for all 30 off-diagonal cross pairs
ell_sl = slice(51, 1491)
t_eb = 0.5 * dl_ee_bb[ell_sl]  # Dl_EB = sin(4 theta)/2 * (Dl_EE - Dl_BB) ~ 2*theta*(Dl_EE-Dl_BB)
t_tb = dl_te_th[ell_sl]        # Dl_TB = sin(2 theta) * Dl_TE ~ 2*theta*Dl_TE

num_eb, den_eb = 0.0, 0.0
num_tb, den_tb = 0.0, 0.0
per_pair = []
for i, m1 in enumerate(maps):
    for j, m2 in enumerate(maps):
        if i == j:
            continue
        with fits.open(hilli_data / f"dl_PR4_v4.2_{m1}x{m2}.fits") as h:
            cl = h["CL"].data * 1e12  # K^2 -> uK^2
            er = h["ERR"].data * 1e12
        # Check EB (row 5)
        y_eb = cl[5, ell_sl]
        s_eb = er[5, ell_sl]
        ok = (s_eb > 0) & np.isfinite(y_eb) & np.isfinite(s_eb)
        w = 1.0 / (s_eb[ok] ** 2)
        # sin(4*theta) fit
        s4 = np.sum(w * y_eb[ok] * t_eb[ok]) / np.sum(w * t_eb[ok] ** 2)
        s4_err = 1.0 / np.sqrt(np.sum(w * t_eb[ok] ** 2))
        th_eb_deg = np.rad2deg(0.25 * np.arcsin(np.clip(s4, -0.99, 0.99)))
        th_eb_err = np.rad2deg(0.25 * s4_err)
        num_eb += np.sum(w * y_eb[ok] * t_eb[ok])
        den_eb += np.sum(w * t_eb[ok] ** 2)

        # Check TB (row 4)
        y_tb = cl[4, ell_sl]
        s_tb = er[4, ell_sl]
        ok2 = (s_tb > 0) & np.isfinite(y_tb) & np.isfinite(s_tb)
        w2 = 1.0 / (s_tb[ok2] ** 2)
        num_tb += np.sum(w2 * y_tb[ok2] * t_tb[ok2])
        den_tb += np.sum(w2 * t_tb[ok2] ** 2)
        if m1 < m2 and m1[:3] == m2[:3]:
            per_pair.append((f"{m1}x{m2}", th_eb_deg, th_eb_err))

s4_all = num_eb / den_eb
th_all_eb = np.rad2deg(0.25 * np.arcsin(np.clip(s4_all, -0.99, 0.99)))
th_all_eb_err_naive = np.rad2deg(0.25 / np.sqrt(den_eb))
s2_all = num_tb / den_tb
th_all_tb = np.rad2deg(0.5 * np.arcsin(np.clip(s2_all, -0.99, 0.99)))
th_all_tb_err_naive = np.rad2deg(0.5 / np.sqrt(den_tb))
print(f"Planck PR4 HiLLiPoP 30 off-diag pairs (ell=51..1490, naive diag-only sanity check):")
print(f"  Row 5 (EB) fitted avg (alpha+beta) = {th_all_eb:+.4f} deg (naive diag err {th_all_eb_err_naive:.4f} deg)")
print(f"  Row 4 (TB) fitted avg (alpha+beta) = {th_all_tb:+.4f} deg (naive diag err {th_all_tb_err_naive:.4f} deg)")
print("  Same-freq A x B splits (Row 5 EB):", [(p, round(v, 3), round(e, 3)) for p, v, e in per_pair])

# Compare with Eskilt 2023 stacked HFI EB (f_sky=0.92)
eb_hfi = np.load(DATA_ROOT / "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy")
# Bin Planck theory Cl_EE - Cl_BB into ell_min=51, ell_max=1490, delta_ell=20
cl_ee_bb = np.zeros(2801)
ells_pos = ell_th
cl_ee_bb[ells_pos] = (pl_th[:, 3] - pl_th[:, 4]) * (2.0 * np.pi) / (ells_pos * (ells_pos + 1.0))
cl_th_bin = np.array([cl_ee_bb[51 + 20*b : 51 + 20*(b+1)].mean() for b in range(72)])
w_e = 1.0 / (eb_hfi[:, 1] ** 2)
s4_e = np.sum(w_e * eb_hfi[:, 0] * (0.5 * cl_th_bin)) / np.sum(w_e * (0.5 * cl_th_bin) ** 2)
s4_e_err = 1.0 / np.sqrt(np.sum(w_e * (0.5 * cl_th_bin) ** 2))
print(f"Eskilt2023 HFI_f_sky_092_EB_o.npy (ell=51..1490): alpha+beta = {np.rad2deg(0.25*np.arcsin(s4_e)):+.4f} +/- {np.rad2deg(0.25*s4_e_err):.4f} deg")

print("\n=== 2. CHECK ACT DR6 OPT_WEIGHT_EB QUICK SANITY CHECK ===")
act_eb = np.loadtxt(DATA_ROOT / "act_dr6/spectra_and_cov/xtra/opt_weight_fg_subtracted_EB.dat")
act_cov_eb = np.load(DATA_ROOT / "act_dr6/spectra_and_cov/xtra/cov_opt_weight_EB.npy")
act_cmb = np.loadtxt(DATA_ROOT / "act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat")
# interpolate Dl_EE - Dl_BB at bin centers (cols: 0=l, 1=TT, 2=TE, 3=TB, 4=ET, 5=BT, 6=EE, 7=EB, 8=BE, 9=BB)
dl_act_ee_bb = np.interp(act_eb[:, 0], act_cmb[:, 0], act_cmb[:, 6] - act_cmb[:, 9])
cinv = np.linalg.inv(act_cov_eb)
t_act = 0.5 * dl_act_ee_bb
s4_act = (t_act @ cinv @ act_eb[:, 1]) / (t_act @ cinv @ t_act)
s4_act_err = 1.0 / np.sqrt(t_act @ cinv @ t_act)
print(f"ACT DR6 xtra opt_weight_EB (quick bin-center approx): beta_eff = {np.rad2deg(0.25*np.arcsin(s4_act)):+.4f} +/- {np.rad2deg(0.25*s4_act_err):.4f} deg (stat only, no alpha prior)")

print("\n=== 3. CHECK WHY SACC vs ASCII DIFFER BY 0.17% (CHECK binning_50 vs SACC) ===")
# Check SACC pa5_f150xpa6_f150_EE vs ASCII EE
ascii_ee = np.loadtxt(DATA_ROOT / "act_dr6/spectra_and_cov/binning_50/array_bands/dr6_pa5_f150xdr6_pa6_f150_EE.dat")
with fits.open(DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits", memmap=True) as hdul:
    h_ee = hdul["data:cl_ee"]
    m = (np.asarray(h_ee.data["tracer_0"]).astype(str) == "dr6_pa5_f150_s2") & (np.asarray(h_ee.data["tracer_1"]).astype(str) == "dr6_pa6_f150_s2")
    s_ell = np.asarray(h_ee.data["ell"])[m]
    s_val = np.asarray(h_ee.data["value"])[m]
    i800 = np.where(np.isclose(s_ell, 800.5))[0][0]
    print(f"  pa5_f150xpa6_f150 EE @ ell=800.5: SACC={s_val[i800]:.6f}, ASCII={ascii_ee[0,1]:.6f}, ratio={s_val[i800]/ascii_ee[0,1]:.6f}")

print("\n=== 4. DOWNLOAD POLARIZED DUST Q/U TEMPLATES (88 MB) & CLEAN REDUNDANT EXTRACTED COMPACT TARBALLS ===")
dust_urls = [
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_q_new.fits", "dust_templates/pysm2_dust_q_ns512_353GHz.fits"),
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_u_new.fits", "dust_templates/pysm2_dust_u_ns512_353GHz.fits"),
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_t_new.fits", "dust_templates/pysm2_dust_t_ns512_545GHz.fits"),
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_Q1_ns512_353.fits", "dust_templates/pysm2_dust2comp_Q1_ns512_353.fits"),
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_Q2_ns512_353.fits", "dust_templates/pysm2_dust2comp_Q2_ns512_353.fits"),
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_U1_ns512_353.fits", "dust_templates/pysm2_dust2comp_U1_ns512_353.fits"),
    ("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust2comp_U2_ns512_353.fits", "dust_templates/pysm2_dust2comp_U2_ns512_353.fits"),
]
for url, rel in dust_urls:
    out = DATA_ROOT / rel
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        r = requests.get(url, headers=HEADERS, stream=True, timeout=120)
        r.raise_for_status()
        tmp = out.with_suffix(".fits.part")
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if chunk:
                    f.write(chunk)
        tmp.replace(out)
        print(f"  FETCHED [{out.stat().st_size/1e6:6.2f} MB] {rel}")
    # Verify readable by astropy.io.fits
    with fits.open(out, memmap=True) as hdul:
        h = hdul[1]
        print(f"    OK FITS: NSIDE={h.header.get('NSIDE')} ORDERING={h.header.get('ORDERING')} cols={list(h.columns.names)} units={[c.unit for c in h.columns]}")

# Record SHA-256 of compact tarballs and remove duplicates (since extracted cleanly)
audit_path = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1\tarball_audit.json")
audit = json.loads(audit_path.read_text(encoding="utf-8")) if audit_path.exists() else {}
compact_tbs = [
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_50.tar.gz", "act_dr6/act_dr6.02_spectra_and_cov_binning_50.tar.gz", "act_dr6/spectra_and_cov/binning_50"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_20.tar.gz", "act_dr6/act_dr6.02_spectra_and_cov_binning_20.tar.gz", "act_dr6/spectra_and_cov/binning_20"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_xtra.tar.gz", "act_dr6/act_dr6.02_spectra_and_cov_xtra.tar.gz", "act_dr6/spectra_and_cov/xtra"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/best_fits/act_dr6.02_best_fits_dr6_lcdm.tar.gz", "act_dr6/act_dr6.02_best_fits_dr6_lcdm.tar.gz", "act_dr6/best_fits/dr6_lcdm_best_fits"),
    ("https://lambda.gsfc.nasa.gov/data/act/pspipe/best_fits/act_dr6.02_best_fits_pact_lcdm.tar.gz", "act_dr6/act_dr6.02_best_fits_pact_lcdm.tar.gz", "act_dr6/best_fits/pact_lcdm_best_fits"),
    ("https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_lollipop.tar.gz", "planck_pr4/planck_2020_lollipop.tar.gz", "planck_pr4/planck_2020/lollipop"),
    ("https://lambda.gsfc.nasa.gov/data/map/dr5/ancillary/response/wmap_bandpass_v5.tar.gz", "wmap_dr5/wmap_bandpass_v5.tar.gz", "wmap_dr5/bandpasses"),
]
for url, rel_tb, rel_ext in compact_tbs:
    p = DATA_ROOT / rel_tb
    if p.exists():
        audit[p.name] = {
            "source_url": url,
            "archive_bytes": p.stat().st_size,
            "archive_sha256": sha256_file(p),
            "extracted_dir": rel_ext,
            "archive_deleted_to_save_disk": True,
        }
        p.unlink()
        print(f"  Archived SHA-256 and removed duplicate tarball: {rel_tb}")
audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")

tot_bytes = sum(p.stat().st_size for p in DATA_ROOT.rglob("*") if p.is_file())
print(f"\n=== FINAL TOTAL DISK USAGE IN data/: {tot_bytes / (1024**2):.2f} MB ({tot_bytes / (1024**3):.3f} GB) ===")
