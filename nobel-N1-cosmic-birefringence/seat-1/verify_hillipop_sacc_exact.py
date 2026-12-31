import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
from pathlib import Path
import numpy as np
from astropy.io import fits
import requests

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")

print("=== 1. VERIFY PLANCK PR4 HILLIPOP v4.2 6-ROW SPECTRA (TT, EE, BB, TE, TB, EB?) ===")
hilli_data = DATA_ROOT / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data"
all_dl = sorted(hilli_data.glob("dl_PR4_v4.2_*.fits"))
print(f"Total dl_PR4_v4.2 files: {len(all_dl)}")
print("Names:", [f.name.replace("dl_PR4_v4.2_", "").replace(".fits", "") for f in all_dl])

with fits.open(hilli_data / "dl_PR4_v4.2_100Ax143A.fits") as h1, fits.open(hilli_data / "dl_PR4_v4.2_143Ax100A.fits") as h2:
    cl1 = h1["CL"].data  # (6, 2801)
    er1 = h1["ERR"].data
    cl2 = h2["CL"].data
    print("Header of CL HDU:", dict(h1["CL"].header))
    for r in range(6):
        # look at ell=200..400 (first acoustic peak!) and ell=800..1200
        v1 = cl1[r, 200:400] * 1e12  # K^2 -> uK^2
        e1 = er1[r, 200:400] * 1e12
        v2 = cl2[r, 200:400] * 1e12
        diff = np.max(np.abs(v1 - v2))
        print(f"  Row {r}: mean(200..400)*1e12 = {v1.mean():+12.4f} | std={v1.std():10.4f} | err_mean={e1.mean():9.4f} | max|100Ax143A - 143Ax100A|={diff:.4e}")
    # Also check ell=500..1000 for EE vs BB vs EB
    print("  At ell=500..1000 (*1e12 uK^2):")
    for r in range(6):
        v1 = cl1[r, 500:1000] * 1e12
        v2 = cl2[r, 500:1000] * 1e12
        # Check correlation with CMB EE (Planck PR3 theory)
        print(f"    Row {r}: mean={v1.mean():+11.4f} | rms={np.sqrt(np.mean(v1**2)):10.4f} | sym_corr={np.corrcoef(v1, v2)[0,1]:+.4f} | antisym_rms={np.sqrt(np.mean((v1-v2)**2)):9.4f}")

# Check HiLLiPoP source on GitHub for exact mode order!
for url in [
    "https://raw.githubusercontent.com/planck-npipe/hillipop/master/planck_2020_hillipop/hillipop.py",
    "https://raw.githubusercontent.com/planck-npipe/hillipop/main/planck_2020_hillipop/hillipop.py",
]:
    resp = requests.get(url, timeout=15)
    if resp.status_code == 200:
        print(f"\nFound hillipop.py ({len(resp.text)} B) at {url}")
        for line in resp.text.splitlines():
            if any(k in line for k in ["dl_PR4", "['TT'", '["TT"', "mode", "EB", "TB", "BB", "1e12", "xpol"]):
                if len(line.strip()) < 140:
                    print("  ", line.strip())
        break

print("\n=== 2. VERIFY ACT DR6 SACC EXACT DATA-TO-COV INDEXING & UNITS ===")
sacc_path = DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits"
with fits.open(sacc_path, memmap=True) as hdul:
    offset = 0
    for i, h in enumerate(hdul):
        if h.name.startswith("data:"):
            n = len(h.data)
            cols = list(h.columns.names)
            print(f"  HDU {i:3d} {h.name:12s}: rows [{offset:4d}..{offset+n-1:4d}] (n={n:4d}) | cols={cols} | tag_window_sample={h.data['window'][0] if 'window' in cols else None}")
            # check sample value vs ACT DR6 binning_50/array_bands
            if h.name == "data:cl_eb":
                mask = (np.asarray(h.data["tracer_0"]).astype(str) == "dr6_pa5_f150_s2") & (np.asarray(h.data["tracer_1"]).astype(str) == "dr6_pa6_f150_s2")
                ells = np.asarray(h.data["ell"])[mask]
                vals = np.asarray(h.data["value"])[mask]
                print(f"    pa5_f150 x pa6_f150 cl_eb: n={len(ells)}, ell[0..3]={ells[:4]}, vals[0..3]={vals[:4]}")
                # check indices where ell==800.5
                idx800 = np.where(np.isclose(ells, 800.5))[0]
                if len(idx800):
                    gidx = offset + np.where(mask)[0][idx800[0]]
                    print(f"    at ell=800.5: SACC val={vals[idx800[0]]:.6e}, sqrt(cov_diag)={np.sqrt(hdul['covariance'].data[gidx, gidx]):.6e}")
            offset += n
    # Also check one window:Bandpower HDU header
    w3 = hdul[3]
    print("  HDU 3 (window:Bandpower) header:", dict(w3.header))
    print("  HDU 3 data[:3] values, weight shape:", w3.data["values"][:3], w3.data["weight"].shape)

# Compare with ASCII binning_50 file at ell=800.5!
ascii_eb = np.loadtxt(DATA_ROOT / "act_dr6/spectra_and_cov/binning_50/array_bands/dr6_pa5_f150xdr6_pa6_f150_EB.dat")
print(f"  ASCII pa5_f150xpa6_f150_EB.dat row0 (ell={ascii_eb[0,0]}): Dl={ascii_eb[0,1]:.6e}, sigma={ascii_eb[0,2]:.6e}")

print("\n=== 3. CHECK PYSM_2 POLARIZED DUST Q/U FILES ===")
r = requests.get("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/", timeout=15)
links = sorted(set(re.findall(r'href="([^"]+\.fits)"', r.text)))
for lk in links:
    if any(k in lk.lower() for k in ["dust", "pol"]):
        h = requests.head("https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/" + lk, timeout=15)
        cl = h.headers.get("Content-Length", "?")
        mb = f"{int(cl)/1e6:.2f} MB" if cl.isdigit() else cl
        print(f"  {mb:>9s} | {lk}")
