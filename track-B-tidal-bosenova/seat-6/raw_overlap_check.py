import json
import os
import re
import urllib.request
from datetime import datetime, timezone

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"

TARGETS = [
    ("2408.08349", ["bosenova", "tidal", "instability", "binary", "collapse"]),
    ("2612.33216", ["attractive", "collapse", "bosenova", "breathing", "quadrupol", "tidal", "repuls"]),
    ("2610.33549", ["tidal", "external", "periodic", "bosenova", "collapse", "barrier", "breathing"]),
    ("2610.31365", ["20210601A", "106.5", "period", "wait", "magnetar", "axion", "dark matter", "cluster", "sub-burst", "frequency"]),
    ("2604.06312", ["collapse", "bosenova", "disruption", "tidal", "eccentric", "oscillation"]),
]

def check_html(aid, keywords):
    url = f"https://arxiv.org/html/{aid}"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            html = resp.read().decode("utf-8", errors="replace")
        text = re.sub(r'<script.*?</script>', ' ', html, flags=re.S)
        text = re.sub(r'<style.*?</style>', ' ', text, flags=re.S)
        text = re.sub(r'<[^>]+>', ' ', text)
        text = re.sub(r'\s+', ' ', text)
        res = {"status": "ok", "url": url, "text_len": len(text), "matches": {}}
        for kw in keywords:
            hits = []
            for m in re.finditer(re.escape(kw), text, re.I):
                s = max(0, m.start() - 160)
                e = min(len(text), m.end() + 200)
                hits.append(text[s:e])
                if len(hits) >= 4:
                    break
            res["matches"][kw] = {"count": len(re.findall(re.escape(kw), text, re.I)), "snippets": hits}
        return res
    except Exception as e:
        return {"status": "error", "url": url, "error": str(e)}

out = {"fetched_at_utc": datetime.now(timezone.utc).isoformat(), "raw_checks": {}}
for aid, kws in TARGETS:
    print(f"Checking raw HTML of {aid}...", flush=True)
    r = check_html(aid, kws)
    out["raw_checks"][aid] = r
    if r["status"] == "ok":
        summary = {k: v["count"] for k, v in r["matches"].items()}
        print(f"  OK len={r['text_len']} counts={summary}", flush=True)
    else:
        print(f"  ERR: {r['error']}", flush=True)

with open(os.path.join(OUT_DIR, "raw_html_overlap_checks.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)

# Also write readable snippets file
with open(os.path.join(OUT_DIR, "raw_overlap_snippets.txt"), "w", encoding="utf-8") as f:
    for aid, r in out["raw_checks"].items():
        f.write(f"================ arXiv:{aid} ({r['status']}) ================\n")
        if r["status"] != "ok":
            f.write(f"ERROR: {r.get('error')}\n\n")
            continue
        for kw, info in r["matches"].items():
            f.write(f"  [{kw}] count={info['count']}\n")
            for sn in info["snippets"][:2]:
                f.write(f"    -> {sn}\n")
        f.write("\n")
print("Done.", flush=True)
