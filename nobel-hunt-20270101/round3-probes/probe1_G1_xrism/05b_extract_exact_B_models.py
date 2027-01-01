import json
import os
import re
import urllib.request

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
UA = {"User-Agent": "Mozilla/5.0"}

# 1. Print exact B(r), n_e(r), r_max, and XRISM assumptions from 2109.03261 & 2507.22006v2!
for aid, terms in [
    ("2109.03261", ["1.8 Mpc", "r_max", "B(r)", "B_0", "coherence", "L_min", "L_max", "beta = 100", "3.5 kpc", "10 kpc", "30 kpc", "Model A", "counts"]),
    ("2507.22006v2", ["B_0", "25", "10", "gate valve", "320 ks", "Perseus", "NGC 1275", "ICM", "thermal", "PSF", "resolution", "energy range", "2.0", "1.8"]),
]:
    req = urllib.request.Request(f"https://arxiv.org/html/{aid}", headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', html))
    print(f"\n================ {aid} EXACT PARAMETERS ================")
    for kw in terms:
        ms = [m.start() for m in re.finditer(re.escape(kw), txt, re.I)]
        for pos in ms[:2]:
            s = max(0, pos - 120)
            print(f"  [{kw}]: ...{txt[s:s+340]}...")
