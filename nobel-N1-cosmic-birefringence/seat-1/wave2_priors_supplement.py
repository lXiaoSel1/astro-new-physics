import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

h = {"User-Agent": "astro-n1-hunter/1.0"}

# 1. Aumont et al. 1911.03164 Tau A numbers
r = requests.get("https://arxiv.org/html/1911.03164", headers=h, timeout=20)
txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r.text))
print("=== Aumont et al. 2020 (arXiv:1911.03164) Tau A ===")
for kw in ["-88.26", "143", "353", "Planck", "0.27", "0.3", "Table 1"]:
    m = re.search(re.escape(kw), txt)
    if m:
        print(f"  [{kw}]: ...{txt[max(0, m.start()-120):m.end()+260]}...")
        if kw == "Table 1":
            break

# 2. Check Murphy et al. (arXiv:2403.00763) ACT DR6 optics modeling paper
rm = requests.get("https://arxiv.org/abs/2403.00763", headers=h, timeout=15)
print("\n=== arXiv:2403.00763 (Murphy et al. ACT optics) ===")
for pat in [r'<h1 class="title mathjax">(.*?)</h1>', r'<blockquote class="abstract mathjax">(.*?)</blockquote>']:
    m = re.search(pat, rm.text, re.S)
    if m:
        print(" ", re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', m.group(1)))[:700])

# 3. Check arXiv:2503.14452 Table with PA5 f090, PA5 f150, PA6 f090, PA6 f150 individual angles!
r2 = requests.get("https://arxiv.org/html/2503.14452", headers=h, timeout=20)
t2 = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', r2.text))
m_fig9 = re.search(r'Figure 9[^.]{0,600}', t2)
if m_fig9:
    print("\n=== 2503.14452 Fig 9 caption ===")
    print(" ", m_fig9.group(0))
m_tab = re.search(r'Table \d+[^.]{0,160}angle.{0,600}', t2, re.I)
if m_tab:
    print("\n=== 2503.14452 angle table text ===")
    print(" ", m_tab.group(0))

# 4. Check Planck 2016 XLIX (1605.08633) & 2018 III (1807.06207) Tau A & ground cal from arXiv:2201.07682 / 2011.11254
for aid in ["2201.07682", "2011.11254"]:
    rx = requests.get(f"https://arxiv.org/abs/{aid}", headers=h, timeout=15)
    m = re.search(r'<blockquote class="abstract mathjax">(.*?)</blockquote>', rx.text, re.S)
    print(f"\n=== arXiv:{aid} abs ===")
    if m:
        print(" ", re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', m.group(1)))[:600])

# 5. Check tiny supplementary public files (<5 MB)
for u in [
    "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum_R3.01.txt",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/camb_lenspotentialCls.dat",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_beta.fits",
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/dust_temp.fits",
]:
    hd = requests.head(u, headers=h, timeout=15)
    cl = hd.headers.get("Content-Length", "?")
    mb = f"{int(cl)/1e6:.3f} MB" if cl.isdigit() else cl
    print(f"  HEAD {hd.status_code} | {mb:>10s} | {u.split('/')[-1]}")
