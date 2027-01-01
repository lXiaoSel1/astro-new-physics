import re
import urllib.request

UA = {"User-Agent": "Mozilla/5.0 AIForMath-Probe1-G1/1.0"}

for aid in ["2507.22006v2", "2109.03261", "1907.05475"]:
    for url in [f"https://arxiv.org/html/{aid}", f"https://ar5iv.labs.arxiv.org/html/{aid}"]:
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=20) as r:
                html = r.read().decode("utf-8", errors="ignore")
            txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', html))
            print(f"\n=== {aid} ({url}, len={len(txt)}) ===")
            for kw in ["gate valve", "320", "beta", "B_0", "1.8", "2 keV", "2.0 keV", "M-edge", "6.3", "kpc", "Mpc", "25", "10"]:
                ms = [m.start() for m in re.finditer(re.escape(kw), txt, re.I)]
                if ms:
                    s = max(0, ms[0] - 90)
                    print(f"  [{kw} x{len(ms)}]: ...{txt[s:s+260]}...")
            break
        except Exception as ex:
            print(f"[{aid}] {url}: {ex}")
