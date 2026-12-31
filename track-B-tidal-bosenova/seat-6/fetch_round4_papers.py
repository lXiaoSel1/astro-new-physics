import gzip
import io
import json
import os
import re
import tarfile
import time
import urllib.request
from datetime import datetime, timezone

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence\round4_papers"
os.makedirs(OUT_DIR, exist_ok=True)

PAPERS = [
    "1701.01476",
    "1604.00669",
    "physics/0010058",
    "1209.3322",
    "2609.28704",
    "astro-ph/9605095",
    "2205.10336",
    "2612.02768",
    "2311.14795",
]

def safe_name(aid):
    return aid.replace("/", "_")

def fetch_abs(aid):
    url = f"https://arxiv.org/abs/{aid}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-Round4Audit/1.0"})
    html = urllib.request.urlopen(req, timeout=20).read().decode("utf-8", errors="replace")
    tm = re.search(r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', html, re.S)
    am = re.search(r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>', html, re.S)
    vs = re.findall(r'\[v(\d+)\].*?([A-Z][a-z]{2},\s+\d+\s+[A-Z][a-z]{2}\s+\d{4}\s+\d{2}:\d{2}:\d{2}\s+(?:UTC|GMT))', html, re.S)
    jm = re.search(r'<td class="tablecell jref">(.*?)</td>', html, re.S)
    cm = re.search(r'<td class="tablecell comments mathjax">(.*?)</td>', html, re.S)
    adiv = re.search(r'<div class="authors">.*?</div>', html, re.S)
    auths = re.findall(r'<a [^>]*>(.*?)</a>', adiv.group(0)) if adiv else []
    return {
        "id": aid,
        "title": re.sub(r'\s+', ' ', tm.group(1)).strip() if tm else "",
        "authors": auths,
        "versions_utc": {f"v{v}": ts for v, ts in vs},
        "v1_utc": vs[0][1] if vs else None,
        "journal_ref": re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', jm.group(1))).strip() if jm else "",
        "comments": re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', cm.group(1))).strip() if cm else "",
        "abstract": re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', am.group(1))).strip() if am else "",
    }

def fetch_tex_or_html(aid):
    # Try TeX source first (contains exact LaTeX equations!), fallback to HTML
    sname = safe_name(aid)
    tex_out = os.path.join(OUT_DIR, f"{sname}_source.txt")
    if os.path.exists(tex_out) and os.path.getsize(tex_out) > 1000:
        return {"source_type": "cached", "path": tex_out, "size": os.path.getsize(tex_out)}

    # 1. Try e-print TeX
    try:
        url = f"https://arxiv.org/e-print/{aid}"
        req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-Round4Audit/1.0"})
        raw = urllib.request.urlopen(req, timeout=25).read()
        texts = []
        # Could be tar.gz, gz, or plain tex or pdf
        if raw[:4] == b"%PDF":
            pdf_p = os.path.join(OUT_DIR, f"{sname}.pdf")
            with open(pdf_p, "wb") as f:
                f.write(raw)
            return {"source_type": "pdf_only", "path": pdf_p, "size": len(raw)}
        try:
            with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                for m in tf.getmembers():
                    if m.isfile() and (m.name.endswith(".tex") or m.name.endswith(".bbl")):
                        fobj = tf.extractfile(m)
                        if fobj:
                            texts.append(f"\n%%%% FILE: {m.name} %%%%\n" + fobj.read().decode("utf-8", errors="replace"))
        except Exception:
            try:
                dec = gzip.decompress(raw).decode("utf-8", errors="replace")
                if "\\begin{document}" in dec or "\\section" in dec or "\\documentclass" in dec or "\\documentstyle" in dec:
                    texts.append(dec)
            except Exception:
                dec = raw.decode("utf-8", errors="replace")
                if "\\begin{document}" in dec or "\\section" in dec:
                    texts.append(dec)
        if texts:
            full = "\n".join(texts)
            with open(tex_out, "w", encoding="utf-8") as f:
                f.write(full)
            return {"source_type": "tex", "path": tex_out, "size": len(full)}
    except Exception as e:
        print(f"  [e-print err {aid}]: {e}", flush=True)

    # 2. Fallback to HTML
    try:
        url = f"https://arxiv.org/html/{aid}"
        req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-Round4Audit/1.0"})
        html = urllib.request.urlopen(req, timeout=25).read().decode("utf-8", errors="replace")
        txt = re.sub(r'<script.*?</script>|<style.*?</style>', ' ', html, flags=re.S)
        txt = re.sub(r'<[^>]+>', ' ', txt)
        txt = re.sub(r'\s+', ' ', txt)
        with open(tex_out, "w", encoding="utf-8") as f:
            f.write(txt)
        return {"source_type": "html", "path": tex_out, "size": len(txt)}
    except Exception as e:
        return {"source_type": "failed", "error": str(e)}

meta = {"fetched_at_utc": datetime.now(timezone.utc).isoformat(), "papers": {}}
for aid in PAPERS:
    print(f"Fetching {aid}...", flush=True)
    try:
        info = fetch_abs(aid)
        src = fetch_tex_or_html(aid)
        info["source"] = src
        meta["papers"][aid] = info
        print(f"  [OK] v1={info['v1_utc']} | {src.get('source_type')} ({src.get('size',0)} bytes) | {info['title'][:65]}", flush=True)
    except Exception as e:
        meta["papers"][aid] = {"id": aid, "error": str(e)}
        print(f"  [ERR] {aid}: {e}", flush=True)
    time.sleep(0.8)

with open(os.path.join(OUT_DIR, "round4_papers_meta.json"), "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=2, ensure_ascii=False)
print("All done!", flush=True)
