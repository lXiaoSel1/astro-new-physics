import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. Check NERSC Light_maps & masks sizes ===")
for u in [
    "https://portal.nersc.gov/cfs/cmb/planck2020/frequency_maps/Light_maps/HFI_SkyMap_353-field-IQU_2048_R4.00_full.fits",
    "https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_PR4_Lollipop_ns16.fits",
    "https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_PR4_Lollipop_ns512.fits",
    "https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_Hillipop_100GHz_v4.2.fits",
]:
    h = requests.head(u, headers=headers, timeout=15)
    cl = h.headers.get("Content-Length", "?")
    mb = f"{int(cl)/(1024*1024):.2f} MB" if cl.isdigit() else cl
    print(f"  HTTP {h.status_code} | {mb:>10s} | {u.split('/')[-1]}")

print("\n=== 2. Check NERSC pysm-data (GNILC / MKD / Vansyngel / d12 filament dust templates!) ===")
for u in [
    "https://portal.nersc.gov/project/cmb/pysm-data/",
    "https://portal.nersc.gov/project/cmb/pysm-data/dust_gnilc/",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/",
]:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"\n{u} -> HTTP {r.status_code}")
    for lk in re.findall(r'href="([^"]+)"', r.text)[:25]:
        if not lk.startswith("?"):
            print("  ", lk)

print("\n=== 3. Check WMAP 9yr spectra sizes ===")
for fn in [
    "wmap_binned_tt_spectrum_9yr_v5.txt",
    "wmap_binned_te_spectrum_9yr_v5.txt",
    "wmap_binned_tb_spectrum_9yr_v5.txt",
    "wmap_binned_ee_spectrum_9yr_v5.txt",
    "wmap_binned_bb_spectrum_9yr_v5.txt",
    "wmap_tb_spectrum_9yr_v5.txt",
    "wmap_ee_spectrum_9yr_v5.txt",
    "wmap_bb_spectrum_9yr_v5.txt",
    "wmap_te_spectrum_9yr_v5.txt",
]:
    u = f"https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/{fn}"
    h = requests.head(u, headers=headers, timeout=15)
    cl = h.headers.get("Content-Length", "?")
    kb = f"{int(cl)/1024:.1f} KB" if cl.isdigit() else cl
    print(f"  HTTP {h.status_code} | {kb:>10s} | {fn}")
h = requests.head("https://lambda.gsfc.nasa.gov/data/map/dr5/ancillary/response/wmap_bandpass_v5.tar.gz", headers=headers, timeout=15)
cl = h.headers.get("Content-Length", "?")
print(f"  HTTP {h.status_code} | {int(cl)/1024 if cl.isdigit() else cl} KB | wmap_bandpass_v5.tar.gz")

print("\n=== 4. Check LAMBDA HI4PI low/intermediate velocity & Planck PR3 foregrounds ===")
for u in [
    "https://lambda.gsfc.nasa.gov/product/foreground/fg_hi4pi_low_ivhi_get.html",
    "https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/",
    "https://portal.nersc.gov/project/cmb/pysm-data/mkd_dust/",
]:
    r = requests.get(u, headers=headers, timeout=15)
    print(f"  {u} -> HTTP {r.status_code}")
    if r.status_code == 200:
        for lk in re.findall(r'href="([^"]+)"', r.text)[:20]:
            if not lk.startswith("?") and any(k in lk.lower() for k in ["fits", "h5", "tar", "txt", "dat", "dust", "hi", "512", "256", "128", "64"]):
                print("    ", lk)
