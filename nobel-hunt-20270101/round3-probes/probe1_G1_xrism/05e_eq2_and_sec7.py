import re
import urllib.request

UA = {"User-Agent": "Mozilla/5.0"}

def find_all(aid, pat, n=2):
    req = urllib.request.Request(f"https://arxiv.org/html/{aid}", headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', html))
    ms = list(re.finditer(pat, txt, re.I))
    print(f"=== {aid} :: /{pat}/ ({len(ms)} hits) ===")
    for m in ms[:n]:
        print("  ", txt[max(0, m.start()-150):m.start()+650], "\n")

find_all("2109.03261", r"Eq\.?\s*2|Equation\s*2|P_\{?\\?mathrm\{?th\}?\}?\s*\(r\)\s*=", 3)
find_all("2109.03261", r"n_e\s*\(r\)\s*=|electron number density.*10\s*kpc", 2)
find_all("2507.22006v2", r"VII\.1\s+Projected|VI\.2\s+Target Source", 4)
