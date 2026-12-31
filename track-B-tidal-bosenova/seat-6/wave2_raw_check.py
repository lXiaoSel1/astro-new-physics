import json
import os
import re
import urllib.request
from datetime import datetime, timezone

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

EV = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"

AIDS = ["2311.14795", "2505.20450", "2307.11811", "2609.28704", "2007.03700", "2601.00044", "2109.01222", "2302.11645"]
out = {"fetched_at_utc": datetime.now(timezone.utc).isoformat(), "papers": {}, "html_checks": {}}

for aid in AIDS:
    try:
        html = urllib.request.urlopen(f"https://arxiv.org/abs/{aid}", timeout=15).read().decode("utf-8", errors="replace")
        tm = re.search(r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', html, re.S)
        am = re.search(r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>', html, re.S)
        vs = re.findall(r'\[v(\d+)\].*?([A-Z][a-z]{2},\s+\d+\s+[A-Z][a-z]{2}\s+\d{4}\s+\d{2}:\d{2}:\d{2}\s+(?:UTC|GMT))', html, re.S)
        adiv = re.search(r'<div class="authors">.*?</div>', html, re.S)
        auths = re.findall(r'<a [^>]*>(.*?)</a>', adiv.group(0)) if adiv else []
        title = re.sub(r'\s+', ' ', tm.group(1)).strip() if tm else ""
        abst = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', am.group(1))).strip() if am else ""
        out["papers"][aid] = {
            "v1_utc": vs[0][1] if vs else None,
            "authors": auths[:5],
            "title": title,
            "abstract": abst,
        }
        print(f"[ABS] {aid} | v1={vs[0][1] if vs else None} | {title}", flush=True)
    except Exception as e:
        out["papers"][aid] = {"error": str(e)}
        print(f"[ERR] {aid}: {e}", flush=True)

# Raw HTML checks on 2311.14795 (Caputo-Witte-Philippov), 2609.28704, 2612.02768 (Chaika)
for aid, kws in [
    ("2311.14795", ["nonlinear", "relativistic", "transparency", "harmonic", "bifurcation", "charge starvation", "screening", "bosenova", "FRB"]),
    ("2609.28704", ["harmonic", "odd", "parametric", "transparency", "magnetar", "pulsar", "nonlinear", "relativistic"]),
    ("2612.02768", ["critical mass", "collapse", "tidal", "disk", "time-dependent", "Chavanis", "Korshynska", "Davies", "Bar"]),
]:
    try:
        html = urllib.request.urlopen(f"https://arxiv.org/html/{aid}", timeout=20).read().decode("utf-8", errors="replace")
        text = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', re.sub(r'<script.*?</script>|<style.*?</style>', ' ', html, flags=re.S)))
        res = {"len": len(text), "counts": {}, "snippets": {}}
        for kw in kws:
            ms = list(re.finditer(re.escape(kw), text, re.I))
            res["counts"][kw] = len(ms)
            res["snippets"][kw] = [text[max(0, m.start()-120):min(len(text), m.end()+180)] for m in ms[:2]]
        out["html_checks"][aid] = res
        print(f"[HTML] {aid}: counts={res['counts']}", flush=True)
    except Exception as e:
        out["html_checks"][aid] = {"error": str(e)}
        print(f"[HTML-ERR] {aid}: {e}", flush=True)

with open(os.path.join(EV, "wave2_raw_overlap.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print("Saved wave2_raw_overlap.json")
