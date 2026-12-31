import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
from pathlib import Path
import numpy as np
import requests

DATA = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
h = {"User-Agent": "astro-n1-hunter/1.0"}

print("=== 1. VERIFY LOLLIPOP EXACT UNITS (Cl vs Dl) & tools.py ===")
fid = np.loadtxt(DATA / "planck_pr4/planck_2020/lollipop/fiducial_lolEB_planck2018_tensor_lensedCls.dat")
lol = np.loadtxt(DATA / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat")
th = np.loadtxt(DATA / "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt")
for ell in [2, 10, 30, 100, 150]:
    i = ell - 2
    fac = ell * (ell + 1) / (2 * np.pi)
    print(f"  ell={ell:3d}: lol_EE={lol[i,1]:+.4e}, fid_EE={fid[i,1]:+.4e}, th_Dl_EE={th[i,3]:.4e}, th_Cl_EE={th[i,3]/fac:.4e} | ratio fid_EE / th_Cl_EE = {fid[i,1]/(th[i,3]/fac):.4f}")

# Re-compute LoLLiPoP EB angle using TRUE Cl units!
from astropy.io import fits
with fits.open(DATA / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits", memmap=True) as hdul:
    cov = np.asarray(hdul[0].data, dtype=np.float64)
diag = np.diag(cov)
for lhi in (30, 150, 300):
    n = lhi - 1
    ells = lol[:n, 0]
    fac = ells * (ells + 1) / (2 * np.pi)
    cl_ee_bb = (th[:n, 3] - th[:n, 4]) / fac
    eb_v = lol[:n, 3]
    cov_eb = cov[598:598+n, 598:598+n]
    cinv = np.linalg.inv(cov_eb)
    t = 0.5 * cl_ee_bb
    s4 = (t @ cinv @ eb_v) / (t @ cinv @ t)
    s4e = 1.0 / np.sqrt(t @ cinv @ t)
    print(f"  LoLLiPoP EB (TRUE Cl, full EB cov) ell=2..{lhi}: alpha+beta = {np.rad2deg(0.25*np.arcsin(np.clip(s4,-0.99,0.99))):+.3f} +/- {np.rad2deg(0.25*s4e):.3f} deg")

r = requests.get("https://raw.githubusercontent.com/planck-npipe/lollipop/master/planck_2020_lollipop/tools.py", headers=h, timeout=15)
print("\nLoLLiPoP tools.py HTTP", r.status_code)
if r.status_code == 200:
    print(r.text[:2600])

print("\n=== 2. VERIFY WMAP DR5 HEADERS & TRUE TB ANGLE ===")
for fn in ["wmap_binned_tb_spectrum_9yr_v5.txt", "wmap_binned_te_spectrum_9yr_v5.txt", "wmap_binned_ee_spectrum_9yr_v5.txt", "wmap_tb_spectrum_9yr_v5.txt"]:
    print(f"\n--- {fn} ---")
    with open(DATA / "wmap_dr5" / fn) as f:
        for _ in range(30):
            line = f.readline()
            if not line:
                break
            print(" ", line.rstrip())

# Fit WMAP TB properly checking units (l+1)C_l/(2pi) vs l(l+1)C_l/(2pi)!
w_tb = np.loadtxt(DATA / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt")
w_te = np.loadtxt(DATA / "wmap_dr5/wmap_binned_te_spectrum_9yr_v5.txt")
print("\nCompare WMAP TE col3 vs Planck Dl_TE / ell:")
for row in w_te[:8]:
    e = row[0]
    dl_te = np.interp(e, th[:, 0], th[:, 2])
    print(f"  ell={e:6.1f}: WMAP_TE_col3={row[3]:+9.4f} | Planck Dl_TE={dl_te:+9.4f} | Planck Dl_TE/ell={dl_te/e:+9.4f}")

print("\n=== 3. ACT DR6 arXiv:2503.14452 POLARIZATION ANGLES & CONVENTION + TAU A PRIORS ===")
r2 = requests.get("https://arxiv.org/html/2503.14452", headers=h, timeout=20)
txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r2.text))
for m in re.finditer(r'Polarization angles|Table\s+\d+[^.]{0,80}angle|convention', txt, re.I):
    snip = txt[m.start():m.start()+1800]
    if any(k in snip for k in ["PA5", "PA6", "IAU", "HEALPix", "0.20", "0.08"]):
        print("\n[2503.14452 match]:", snip[:1600])
        break

# Extract footnote 23 in 2503.14452
m23 = re.search(r'The analysis in \[ 29 \] used a convention.{0,400}', txt)
if m23:
    print("\n[2503.14452 footnote 23]:", m23.group(0))

# Also check arXiv:2503.14454 (Calabrese) or Murphy et al. / Naess 2503.14451 for optics angle priors!
r3 = requests.get("https://arxiv.org/html/2503.14451", headers=h, timeout=20)
txt3 = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r3.text))
for kw in ["IAU", "COSMO", "polarization angle", "optics", "0.09", "0.11"]:
    m = re.search(re.escape(kw), txt3, re.I)
    if m:
        print(f"  [2503.14451 {kw}]: ...{txt3[max(0,m.start()-60):m.end()+200]}...")

# Check Tau A / Planck 2016 XLIX / Aumont 2020 (1911.02472) & Planck 2018 III (1807.06207)
for aid in ["1605.08633", "1911.02472", "1807.06207"]:
    ra = requests.get(f"https://arxiv.org/abs/{aid}", headers=h, timeout=15)
    m_abs = re.search(r'<blockquote class="abstract mathjax">(.*?)</blockquote>', ra.text, re.S)
    print(f"\n=== arXiv:{aid} ===")
    if m_abs:
        print(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', m_abs.group(1)))[:700])
