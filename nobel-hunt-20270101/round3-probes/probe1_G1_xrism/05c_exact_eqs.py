import re
import urllib.request

UA = {"User-Agent": "Mozilla/5.0"}

def dump_context(aid, patterns):
    req = urllib.request.Request(f"https://arxiv.org/html/{aid}", headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', html))
    print(f"\n================ {aid} ================")
    for pat in patterns:
        for m in list(re.finditer(pat, txt, re.I))[:3]:
            s = max(0, m.start() - 100)
            print(f"  /{pat}/: {txt[s:s+420]}\n")

dump_context("2109.03261", [
    r"beta\s*=\s*100",
    r"r_\{?\\?mathrm\{?max\}?\}?|1\.8\s*Mpc|1800|virial",
    r"n_\{?e\}?\s*\(r\)|double-?beta|Russell",
    r"Delta\s*r|3\.5|coherence length",
])

dump_context("2507.22006v2", [
    r"320\s*ks",
    r"B_\{?0\}?\s*=|7\.5|10\s*\\?mu|25\s*\\?mu",
    r"intracluster|thermal|ICM|background|dilution|aperture|PSF",
    r"gate valve.*closed|Au|M-edge|1\.8|2\.0",
])
