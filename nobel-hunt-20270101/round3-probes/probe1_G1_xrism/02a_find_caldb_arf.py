import json
import os
import re
import urllib.request

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
UA = {"User-Agent": "Mozilla/5.0 AIForMath-Probe1-G1/1.0"}

def list_dir(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    hrefs = [h for h in re.findall(r'href="([^"]+)"', html) if not h.startswith("?") and not h.startswith("/") and h != "../"]
    return r.status, hrefs

def head_mb(url):
    try:
        req = urllib.request.Request(url, method="HEAD", headers=UA)
        with urllib.request.urlopen(req, timeout=15) as r:
            cl = r.headers.get("Content-Length")
            return r.status, round(int(cl)/1e6, 3) if cl and cl.isdigit() else None
    except Exception as ex:
        return "ERR", str(ex)

URLS = [
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/mirror/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/quanteff/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/instmap/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/response/",
    "https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/responses/",
    "https://heasarc.gsfc.nasa.gov/FTP/xrism/response/",
    "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/responses/",
    "https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/",
]

found = {}
for u in URLS:
    try:
        st, items = list_dir(u)
        print(f"\n[{u}] HTTP {st} ({len(items)} items):")
        out_items = []
        for it in items[:20]:
            if any(ext in it.lower() for ext in [".fits", ".arf", ".rmf", ".gz", ".tar", ".tgz", ".rsp"]):
                hs, mb = head_mb(urllib.parse.urljoin(u, it)) if False else head_mb(u + it if not it.startswith("http") else it)
                print(f"   {it:62s} | {mb} MB")
                out_items.append({"name": it, "mb": mb})
            else:
                print(f"   {it}")
                out_items.append({"name": it})
        found[u] = out_items
    except Exception as ex:
        print(f"[{u}] ERR: {ex}")

# Also check NASA XRISM official proposal response links from the proposals HTML!
try:
    req = urllib.request.Request("https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/", headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    rlinks = list(dict.fromkeys(re.findall(r'href="([^"]*(?:arf|rmf|resp|gvc|rsl|resolve)[^"]*)"', html, re.I)))
    print("\n[PROPOSALS PAGE RESPONSE LINKS]:")
    for rl in rlinks[:25]:
        print("  ", rl)
    found["proposals_links"] = rlinks[:30]
except Exception as ex:
    print("[PROPOSALS PAGE] ERR:", ex)

with open(os.path.join(BASE_DIR, "caldb_locator.json"), "w", encoding="utf-8") as f:
    json.dump(found, f, indent=2)
