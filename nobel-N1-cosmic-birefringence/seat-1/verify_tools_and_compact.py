import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import shutil
from pathlib import Path
import numpy as np
import scipy
import scipy.special as sp
from astropy.io import fits
import h5py
from sympy.physics.wigner import wigner_3j

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")

# Clean up empty cbpact placeholder (only 73B README.md)
cbpact_dir = DATA_ROOT / "cbpact_lonappan2026"
if cbpact_dir.exists():
    shutil.rmtree(cbpact_dir)
    print("Removed empty 73B placeholder data/cbpact_lonappan2026")

print("\n=== 1. TOOLING CAPABILITY CHECK IN .venv-astro ===")
print("numpy:", np.__version__)
print("scipy:", scipy.__version__)
print("has sph_harm:", hasattr(sp, "sph_harm"))
print("has sph_harm_y:", hasattr(sp, "sph_harm_y"))
if hasattr(sp, "sph_harm_y"):
    val = sp.sph_harm_y(2, 1, np.pi/3, np.pi/4)
    print("  sph_harm_y(2, 1, pi/3, pi/4) =", val)
w3j = float(wigner_3j(2, 2, 2, 2, -2, 0).evalf())
print("  sympy wigner_3j(2,2,2; 2,-2,0) =", w3j)

# Test exact Schulten-Gordon 3-term recurrence for Wigner-3j (l1, l2, l3; m1, m2, m3) vectorized check
print("  scipy.linalg.cho_factor / solve:", hasattr(scipy.linalg, "cho_factor"))
print("  scipy.optimize.minimize:", hasattr(scipy.optimize, "minimize"))
print("  scipy.stats.chi2:", hasattr(scipy.stats, "chi2"))

print("\n=== 2. INSPECT COMPACT DOWNLOADED REAL DATASETS ===")

# 2a. Eskilt 2023 Planck PR4 HFI stacked EB
eb_hfi = np.load(DATA_ROOT / "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy")
print(f"\n[Planck PR4 Eskilt2023 HFI EB] shape={eb_hfi.shape}, dtype={eb_hfi.dtype}")
print(f"  first 3 rows (mean, std in uK^2): {eb_hfi[:3].tolist()}")
print(f"  finite={np.all(np.isfinite(eb_hfi))}, ell=51..1490, delta_ell=20 -> n_bins={len(eb_hfi)}")

f_sky_arr = np.load(DATA_ROOT / "planck_pr4/eskilt2022_masks_f_sky.npy")
print(f"\n[Eskilt2022 f_sky] shape={f_sky_arr.shape}, values={f_sky_arr}")

# 2b. Planck PR4 LoLLiPoP
lol_cl = np.loadtxt(DATA_ROOT / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat")
print(f"\n[Planck PR4 LoLLiPoP cl_lolEB_NPIPE.dat] shape={lol_cl.shape}")
with open(DATA_ROOT / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat") as f:
    for _ in range(5):
        print("  ", f.readline().rstrip())
with fits.open(DATA_ROOT / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits") as hdul:
    print("  clcov_lolEB_NPIPE.fits HDUs:", [(h.name, h.data.shape if h.data is not None else None) for h in hdul])

# 2c. ACT DR6 xtra opt_weight EB & TB
for fn in ["opt_weight_fg_subtracted_EB.dat", "opt_weight_fg_subtracted_TB.dat", "combined_BB.dat"]:
    p = DATA_ROOT / "act_dr6/spectra_and_cov/xtra" / fn
    arr = np.loadtxt(p)
    print(f"\n[ACT DR6 xtra/{fn}] shape={arr.shape}, ell_range=[{arr[0,0]:.1f}, {arr[-1,0]:.1f}]")
    print(f"  first 2 rows: {arr[:2].tolist()}")
cov_eb = np.load(DATA_ROOT / "act_dr6/spectra_and_cov/xtra/cov_opt_weight_EB.npy")
cov_tb = np.load(DATA_ROOT / "act_dr6/spectra_and_cov/xtra/cov_opt_weight_TB.npy")
print(f"  cov_opt_weight_EB shape={cov_eb.shape}, diag_min={np.diag(cov_eb).min():.3e}, diag_max={np.diag(cov_eb).max():.3e}")
print(f"  cov_opt_weight_TB shape={cov_tb.shape}")

# 2d. ACT DR6 binning_50 array_bands count and sample
b50_dir = DATA_ROOT / "act_dr6/spectra_and_cov/binning_50/array_bands"
dat_files = sorted(b50_dir.glob("*.dat"))
eb_dats = [f.name for f in dat_files if f.name.endswith(("_EB.dat", "_BE.dat", "_TB.dat", "_BT.dat"))]
print(f"\n[ACT DR6 binning_50/array_bands] total .dat={len(dat_files)}, EB/BE/TB/BT count={len(eb_dats)}")
print("  sample EB/BE/TB/BT:", eb_dats[:10])
sample_eb = np.loadtxt(b50_dir / "dr6_pa5_f150xdr6_pa6_f150_EB.dat")
print(f"  sample dr6_pa5_f150xdr6_pa6_f150_EB.dat shape={sample_eb.shape}, ell=[{sample_eb[0,0]:.1f}, {sample_eb[-1,0]:.1f}]")
with open(b50_dir / "dr6_pa5_f150xdr6_pa6_f150_EB.dat") as f:
    print("  header/line1:", f.readline().rstrip())
    print("  line2:", f.readline().rstrip())

# 2e. ACT DR6 best_fits cmb.dat
cmb_act = np.loadtxt(DATA_ROOT / "act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat")
print(f"\n[ACT DR6 best_fit cmb.dat] shape={cmb_act.shape}, ell=[{cmb_act[0,0]:.0f}, {cmb_act[-1,0]:.0f}]")
with open(DATA_ROOT / "act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat") as f:
    print("  line1:", f.readline().rstrip()[:120])
    print("  line2:", f.readline().rstrip()[:120])

# 2f. ACT DR6 passbands h5 & Planck RIMO fits
with h5py.File(DATA_ROOT / "act_dr6/passbands/AdvACT_Passbands.h5", "r") as hf:
    print("\n[AdvACT_Passbands.h5] keys:", list(hf.keys()))
with fits.open(DATA_ROOT / "planck_pr3/HFI_RIMO_R3.00.fits") as hdul:
    print("[HFI_RIMO_R3.00.fits] HDU names:", [h.name for h in hdul[:12]], f"... (total {len(hdul)})")
with fits.open(DATA_ROOT / "planck_pr3/LFI_RIMO_R3.31.fits") as hdul:
    print("[LFI_RIMO_R3.31.fits] HDU names:", [h.name for h in hdul[:12]], f"... (total {len(hdul)})")

# 2g. Planck PR3 low-ell EB & theory + WMAP TB
pl_eb = np.loadtxt(DATA_ROOT / "planck_pr3/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt")
pl_th = np.loadtxt(DATA_ROOT / "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt")
wmap_tb = np.loadtxt(DATA_ROOT / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt")
print(f"\n[Planck PR3 low-ell EB] shape={pl_eb.shape}, ell=[{pl_eb[0,0]:.0f}, {pl_eb[-1,0]:.0f}]")
print(f"[Planck PR3 LCDM theory] shape={pl_th.shape}, ell=[{pl_th[0,0]:.0f}, {pl_th[-1,0]:.0f}]")
print(f"[WMAP DR5 binned TB] shape={wmap_tb.shape}, ell=[{wmap_tb[0,0]:.1f}, {wmap_tb[-1,0]:.1f}]")
