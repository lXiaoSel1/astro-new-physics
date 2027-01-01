import json
import os
import re
import urllib.request

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
os.makedirs(BASE_DIR, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 AIForMath-Probe1-G1/1.0"}
ROOT = "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/"

def list_dir(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        html = r.read().decode("utf-8", errors="ignore")
    # parse hrefs excluding parent/sort links
    hrefs = [h for h in re.findall(r'href="([^"]+)"', html) if not h.startswith("?") and not h.startswith("/") and h != "../"]
    return r.status, hrefs

def head_bytes(url):
    req = urllib.request.Request(url, method="HEAD", headers=UA)
    with urllib.request.urlopen(req, timeout=20) as r:
        cl = r.headers.get("Content-Length")
        return r.status, int(cl) if cl and cl.isdigit() else None

inv = {}
st, top = list_dir(ROOT)
print(f"[ROOT] HTTP {st}: {top}")
inv["root"] = top

for sub in ["resolve/", "resolve/event_cl/", "resolve/products/", "resolve/hk/", "auxil/"]:
    u = ROOT + sub
    try:
        st, items = list_dir(u)
        print(f"\n[{sub}] HTTP {st} ({len(items)} items):")
        details = []
        for it in items:
            if it.endswith("/"):
                print(f"   DIR  {it}")
                details.append({"name": it, "type": "dir"})
            else:
                hs, b = head_bytes(u + it)
                mb = round(b / 1e6, 3) if b is not None else None
                print(f"   FILE {it:52s} | HTTP {hs} | {mb} MB")
                details.append({"name": it, "url": u + it, "http": hs, "bytes": b, "mb": mb})
        inv[sub] = details
    except Exception as ex:
        print(f"[{sub}] ERR: {ex}")
        inv[sub] = {"error": str(ex)}

# Also check HEASARC XRISM CALDB for Resolve ARF / gate-valve transmission!
for cal_url in [
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/ea/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/gv/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/qe/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/gen/bcf/ea/",
    "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/xma/bcf/ea/",
]:
    try:
        st, items = list_dir(cal_url)
        print(f"\n[CALDB {cal_url}] HTTP {st}: {items[:15]}")
        inv[cal_url] = items[:20]
    except Exception as ex:
        print(f"[CALDB {cal_url}] {ex}")

with open(os.path.join(BASE_DIR, "heasarc_inventory.json"), "w", encoding="utf-8") as f:
    json.dump(inv, f, indent=2)
print("\n[DONE] Saved heasarc_inventory.json")
