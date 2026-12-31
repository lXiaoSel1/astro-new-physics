import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
from pathlib import Path
import numpy as np
import requests
from astropy.io import fits

DATA = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
h = {"User-Agent": "astro-n1-hunter/1.0"}

print("=== 1. LOLLIPOP _lollipop.yaml + WHY ell=101..150 HAS +1.2 DEG IN cl_lolEB_NPIPE.dat ===")
r = requests.get("https://raw.githubusercontent.com/planck-npipe/lollipop/master/planck_2020_lollipop/_lollipop.yaml", headers=h, timeout=15)
print("_lollipop.yaml HTTP", r.status_code)
print(r.text[:1200])

lol = np.loadtxt(DATA / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat")
fid = np.loadtxt(DATA / "planck_pr4/planck_2020/lollipop/fiducial_lolEB_planck2018_tensor_lensedCls.dat")
with fits.open(DATA / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits", memmap=True) as hdul:
    cov = np.asarray(hdul[0].data, dtype=np.float64)
diag = np.diag(cov)

# Check LoLLiPoP EB in bins of delta_ell=30
print("\nLoLLiPoP EB per ell-range (TRUE Cl, diag-only & full EB cov):")
for lo, hi in [(2, 30), (31, 60), (61, 100), (101, 150), (151, 200), (201, 250), (251, 300)]:
    i0, i1 = lo - 2, hi - 1
    t = 0.5 * (fid[i0:i1, 1] - fid[i0:i1, 2])
    y = lol[i0:i1, 3]
    c_eb = cov[598+i0:598+i1, 598+i0:598+i1]
    cinv = np.linalg.inv(c_eb)
    s4 = (t @ cinv @ y) / (t @ cinv @ t)
    s4e = 1.0 / np.sqrt(t @ cinv @ t)
    print(f"  ell={lo:3d}..{hi:3d}: alpha+beta = {np.rad2deg(0.25*np.arcsin(np.clip(s4,-0.99,0.99))):+7.3f} +/- {np.rad2deg(0.25*s4e):6.3f} deg | mean(EB)={y.mean():+.3e}, std(EB)={y.std():.3e}, mean(sqrt(var_EB))={np.sqrt(np.diag(c_eb)).mean():.3e}")

print("\n=== 2. ACT DR6 arXiv:2503.14452 POLARIZATION ANGLE TABLE & arXiv:2503.14451 §II.5 BODY ===")
r2 = requests.get("https://arxiv.org/html/2503.14452", headers=h, timeout=20)
for idx, tb in enumerate(re.findall(r'<table[^>]*>.*?</table>', r2.text, re.S)):
    clean = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', tb))
    if ("PA5" in clean or "f090" in clean) and ("0.20" in clean or "0.08" in clean or "0.24" in clean or "0.14" in clean or "psi" in clean.lower() or "angle" in clean.lower()):
        print(f"\n--- 2503.14452 Table {idx+1} ---")
        for row in re.findall(r'<tr[^>]*>(.*?)</tr>', tb, re.S)[:20]:
            cells = [re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', c)).strip() for c in re.findall(r'<t[hd][^>]*>(.*?)</t[hd]>', row, re.S)]
            if any(cells):
                print(" | ".join(cells))

r1 = requests.get("https://arxiv.org/html/2503.14451", headers=h, timeout=20)
t1 = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r1.text))
# Find second occurrence of II.5 Polarization angles (body, not TOC!)
matches = list(re.finditer(r'II\.5\s+Polarization angles', t1))
if len(matches) >= 2:
    pos = matches[1].start()
    print("\n--- 2503.14451 §II.5 Polarization angles (BODY) ---")
    print(t1[pos:pos+3200])

print("\n=== 3. AUMONT ET AL. (arXiv:1911.03164) TAU A & PLANCK 2016 XLIX / 2018 III / 2022 PRIORS ===")
ra = requests.get("https://arxiv.org/abs/1911.03164", headers=h, timeout=15)
m = re.search(r'<blockquote class="abstract mathjax">(.*?)</blockquote>', ra.text, re.S)
if m:
    print("arXiv:1911.03164 abstract:", re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', m.group(1))))

# Check arXiv:2509.13654 HTML tables (Table I, II, III of Diego-Palazuelos & Komatsu!)
r_dp = requests.get("https://arxiv.org/html/2509.13654", headers=h, timeout=20)
print(f"\n--- arXiv:2509.13654 HTML Tables ---")
for idx, tb in enumerate(re.findall(r'<table[^>]*>.*?</table>', r_dp.text, re.S)):
    rows = re.findall(r'<tr[^>]*>(.*?)</tr>', tb, re.S)
    if len(rows) >= 2:
        print(f"\n  Table {idx+1} ({len(rows)} rows):")
        for row in rows[:15]:
            cells = [re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', c)).strip() for c in re.findall(r'<t[hd][^>]*>(.*?)</t[hd]>', row, re.S)]
            if any(cells):
                print("   |", " | ".join(cells), "|")

# Check arXiv:2608.06480 HTML for Planck HFI ground calibration exact formula & Rosset 2010 numbers
r_e = requests.get("https://arxiv.org/html/2608.06480", headers=h, timeout=20)
te = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r_e.text))
m_pr = re.search(r'prior.{0,1200}0\.31.{0,600}', te, re.I)
if m_pr:
    print("\n--- arXiv:2608.06480 Calibration Priors Text ---")
    print(m_pr.group(0)[:1800])
