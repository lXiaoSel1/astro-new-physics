import os
import re
import urllib.request
import numpy as np
from astropy.io import fits

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
DATA_DIR = os.path.join(BASE_DIR, "data")
UA = {"User-Agent": "Mozilla/5.0"}

# 1. Inspect exact 5-10 keV narrow spikes in H1821+643 Full35 vs Core4 vs Outer12!
with fits.open(os.path.join(DATA_DIR, "xa201030010rsl_p0px1000_cl.evt.gz")) as hdul:
    ev = hdul["EVENTS"].data
    E = np.asarray(ev["PI"], dtype=np.float64) * 0.5e-3
    it = np.asarray(ev["ITYPE"], dtype=np.int32)
    px = np.asarray(ev["PIXEL"], dtype=np.int32)
m = (px != 12) & np.isin(it, [0, 1]) & (E >= 5.0) & (E < 10.0)
E5, px5 = E[m], px[m]
edges = np.arange(5.0, 10.001, 0.05)
em = 0.5 * (edges[:-1] + edges[1:])
c_all, _ = np.histogram(E5, bins=edges)
c_core, _ = np.histogram(E5[np.isin(px5, [0, 17, 18, 35])], bins=edges)
c_out, _ = np.histogram(E5[~np.isin(px5, [0, 17, 18, 35])], bins=edges)
# Find bins where c_all jumps > 25% above local median (window 7 bins)
print("=== H1821+643 5-10 keV NARROW SPIKE AUDIT (50 eV bins) ===")
for i in range(len(em)):
    lo, hi = max(0, i - 4), min(len(em), i + 5)
    med = np.median(c_all[lo:hi])
    if c_all[i] > med * 1.20 or c_all[i] < med * 0.80:
        print(f"  E={em[i]:5.2f} keV | Full35={c_all[i]:4d} (med={med:5.1f}, {(c_all[i]/med-1)*100:+5.1f}%) | Core4={c_core[i]:4d} | Outer31={c_out[i]:4d}")

# 2. Extract exact n_e(r), B(r) from 2109.03261 & Sec V.1 from 2507.22006v2!
for aid, anchor in [("2109.03261", "4\\pi/\\beta"), ("2109.03261", "Fig. 4"), ("2507.22006v2", "V.1"), ("2507.22006v2", "320")]:
    req = urllib.request.Request(f"https://arxiv.org/html/{aid}", headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', html))
    idx = txt.find(anchor)
    if idx < 0:
        # case-insensitive
        mo = re.search(re.escape(anchor), txt, re.I)
        idx = mo.start() if mo else -1
    if idx >= 0:
        print(f"\n=== {aid} around '{anchor}' ===")
        print(txt[max(0, idx - 200):idx + 1200])
