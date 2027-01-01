import hashlib
import json
import os
import urllib.request
from datetime import datetime, timezone

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 AIForMath-Probe1-G1/1.0"}

FILES = [
    ("h1821_px1000_evt", "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/event_cl/xa201030010rsl_p0px1000_cl.evt.gz"),
    ("h1821_px5000_evt", "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/event_cl/xa201030010rsl_p0px5000_cl.evt.gz"),
    ("h1821_px1000_pi",  "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/products/xa201030010rsl_p0px1000_src.pi.gz"),
    ("h1821_px5000_pi",  "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/products/xa201030010rsl_p0px5000_src.pi.gz"),
    # Also grab Perseus C1 core .pi.gz (~0.17 MB) for NGC 1275 / Perseus contrast cross-check!
    ("perseus_c1_px1000_pi", "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/0/000156000/resolve/products/xa000156000rsl_p0px1000_src.pi.gz"),
    ("perseus_c0_px1000_pi", "https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/0/000155000/resolve/products/xa000155000rsl_p0px1000_src.pi.gz"),
    ("rsl_pntsrc_GVC_2025_arf", "https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/responses/rsl_pntsrc_GVC_2025.arf"),
    ("rsl_extbeta_GVC_arf",     "https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/responses/rsl_extbeta_GVclosed.arf"),
    ("caldb_gatevalv_v002",     "https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/quanteff/xa_rsl_gatevalv_20190101v002.fits"),
]

receipts = []
total_bytes = 0
for tag, url in FILES:
    fn = os.path.basename(url)
    dest = os.path.join(DATA_DIR, fn)
    req = urllib.request.Request(url, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            st = r.status
            lm = r.headers.get("Last-Modified")
            raw = r.read()
        with open(dest, "wb") as f:
            f.write(raw)
        sha = hashlib.sha256(raw).hexdigest()
        total_bytes += len(raw)
        rec = {
            "tag": tag,
            "filename": fn,
            "url": url,
            "http_status": st,
            "server_last_modified": lm,
            "downloaded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "bytes": len(raw),
            "mb": round(len(raw) / 1e6, 4),
            "sha256": sha,
        }
        receipts.append(rec)
        print(f"[OK] {tag:22s} | HTTP {st} | {rec['mb']:7.3f} MB | sha256={sha[:16]}...")
    except Exception as ex:
        print(f"[ERR] {tag}: {ex}")
        receipts.append({"tag": tag, "url": url, "error": str(ex)})

print(f"\n[TOTAL DOWNLOADED] {total_bytes/1e6:.3f} MB ({total_bytes} bytes)")
with open(os.path.join(BASE_DIR, "download_receipts.json"), "w", encoding="utf-8") as f:
    json.dump({"total_bytes": total_bytes, "total_mb": round(total_bytes/1e6, 4), "files": receipts}, f, indent=2)
