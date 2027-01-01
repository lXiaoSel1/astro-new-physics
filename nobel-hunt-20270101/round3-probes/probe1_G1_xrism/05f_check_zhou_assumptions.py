import re
import urllib.request

UA = {"User-Agent": "Mozilla/5.0"}
req = urllib.request.Request("https://arxiv.org/html/2507.22006v2", headers=UA)
with urllib.request.urlopen(req, timeout=20) as r:
    html = r.read().decode("utf-8", errors="ignore")
txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', html))

for pat in [r"systematic", r"calibration", r"M-edge|Au ", r"background.*thermal|thermal.*emission|ICM.*emission", r"5\s*\\?times\s*10\^?\{?-13\}?|50\s*ks|320\s*ks"]:
    ms = list(re.finditer(pat, txt, re.I))
    print(f"\n=== 2507.22006v2 :: /{pat}/ ({len(ms)} hits) ===")
    for m in ms[:2]:
        print("  ", txt[max(0, m.start()-120):m.start()+320])
