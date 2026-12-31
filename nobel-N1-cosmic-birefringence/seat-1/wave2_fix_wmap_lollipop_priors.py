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

print("=== 1. WMAP DR5 TRUE TB ANGLE WITH (l+1)C_l/(2pi) NORMALIZATION ===")
th = np.loadtxt(DATA / "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt")
w_tb = np.loadtxt(DATA / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt")
w_te = np.loadtxt(DATA / "wmap_dr5/wmap_binned_te_spectrum_9yr_v5.txt")
# Note: WMAP TE & TB are (l+1)/(2pi) * C_l = D_l / l !
te_mod = np.interp(w_tb[:, 0], th[:, 0], th[:, 2] / th[:, 0])
m = (w_tb[:, 0] >= 24) & (w_tb[:, 0] <= 800) & (w_tb[:, 4] > 0)
w = 1.0 / w_tb[m, 4]**2
s2 = np.sum(w * w_tb[m, 3] * te_mod[m]) / np.sum(w * te_mod[m]**2)
s2e = 1.0 / np.sqrt(np.sum(w * te_mod[m]**2))
print(f"WMAP 9-yr binned TB (ell=24..800, TRUE (l+1)Cl/2pi): alpha+beta = {np.rad2deg(0.5*np.arcsin(np.clip(s2,-0.99,0.99))):+.2f} +/- {np.rad2deg(0.5*s2e):.2f} deg")
# Also check WMAP binned EE/BB headers
for fn in ["wmap_binned_ee_spectrum_9yr_v5.txt", "wmap_binned_bb_spectrum_9yr_v5.txt"]:
    with open(DATA / "wmap_dr5" / fn) as f:
        lines = [f.readline().rstrip() for _ in range(18)]
    print(f"\n--- {fn} header ---")
    for ln in lines:
        if "Column" in ln or "C_l" in ln or "units" in ln or "l(" in ln:
            print(" ", ln)

print("\n=== 2. CHECK LOLLIPOP lowlEB.yaml AND WHY ell=150..300 EB HAD +1.3 DEG ===")
for y in ["lowlEB.yaml", "lowlE.yaml", "lowlB.yaml"]:
    r = requests.get(f"https://raw.githubusercontent.com/planck-npipe/lollipop/master/planck_2020_lollipop/{y}", headers=h, timeout=15)
    print(f"\n--- lollipop/{y} (HTTP {r.status_code}) ---")
    print(r.text[:600])

lol = np.loadtxt(DATA / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat")
fid = np.loadtxt(DATA / "planck_pr4/planck_2020/lollipop/fiducial_lolEB_planck2018_tensor_lensedCls.dat")
for lo, hi in [(2, 30), (31, 100), (101, 150), (151, 200), (201, 300)]:
    sl = slice(lo - 2, hi - 1)
    print(f"  LoLLiPoP ell={lo:3d}..{hi:3d}: mean(lol_EE/fid_EE)={np.mean(lol[sl,1]/fid[sl,1]):+.3f}, mean(lol_EB)={np.mean(lol[sl,3]):+.3e}, mean(fid_EE)={np.mean(fid[sl,1]):+.3e}")

print("\n=== 3. EXTRACT EXACT ACT DR6 SECTION II.5 (2503.14451) & ANGLE TABLE (2503.14452) ===")
r1 = requests.get("https://arxiv.org/html/2503.14451", headers=h, timeout=20)
t1 = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r1.text))
m = re.search(r'II\.5\s+Polarization angles(.{0,3500})', t1)
if m:
    print("\n--- 2503.14451 Section II.5 Polarization angles ---")
    print(m.group(0)[:2600])

r2 = requests.get("https://arxiv.org/html/2503.14452", headers=h, timeout=20)
t2 = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r2.text))
# Find where psi_PA5 or Table with PA5 f090 polarization angles appears
for m in re.finditer(r'0\.20\s*±\s*0\.08|PA5\s*f090.{0,120}PA5\s*f150', t2):
    print("\n--- 2503.14452 ACT DR6 polarization angle results ---")
    print(t2[max(0, m.start()-400):m.end()+1200][:1800])
    break

# Check Planck XLIX (1605.08633) & Planck 2018 III (1807.06207) HFI ground + Tau A numbers from arXiv HTML/source if available
r_p = requests.get("https://arxiv.org/html/2608.06480", headers=h, timeout=20)
tp = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r_p.text))
for kw in ["0.31", "Tau A", "Crab", "Rosset", "ground", "optics model"]:
    m = re.search(re.escape(kw), tp, re.I)
    if m:
        print(f"\n[2608.06480 '{kw}']: ...{tp[max(0,m.start()-180):m.end()+320]}...")
