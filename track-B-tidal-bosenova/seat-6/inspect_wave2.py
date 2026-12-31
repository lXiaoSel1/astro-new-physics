import json
import os
import re
import urllib.request

EV = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"
d = json.load(open(os.path.join(EV, "wave2_priority_survey.json"), encoding="utf-8"))

out_lines = []
out_lines.append("================ INSPIRE WAVE 2 ================")
for k, v in d["inspire"].items():
    out_lines.append(f"\n--- {k} (total={v.get('total')}) ---")
    for h in v.get("hits", [])[:15]:
        out_lines.append(f"  [{h['date']}] arXiv:{h['arxiv']} (cit={h['cit']}) | {h['title']} | {', '.join(h['authors'][:3])}")
out_lines.append("\n================ OPENALEX WAVE 2 ================")
for k, v in d["openalex"].items():
    out_lines.append(f"\n--- {k} (total={v.get('total')}) ---")
    for h in v.get("hits", [])[:8]:
        out_lines.append(f"  [{h['date']}] cit={h['cit']} | {h['title']} | {', '.join(h['authors'][:3])} | {h['venue']}")

out_txt = os.path.join(EV, "wave2_priority_summary.txt")
with open(out_txt, "w", encoding="utf-8") as f:
    f.write("\n".join(out_lines))
print(f"Wrote {len(out_lines)} lines to {out_txt}")

# Also fetch exact arXiv abs + UTC timestamps for 2609.28704, 2502.12983, and check raw HTML of 2612.02768!
for aid in ["2609.28704", "2502.12983", "2301.09775", "1908.04790", "2304.01247", "2312.14223"]:
    try:
        html = urllib.request.urlopen(f"https://arxiv.org/abs/{aid}", timeout=15).read().decode("utf-8", errors="replace")
        tm = re.search(r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', html, re.S)
        am = re.search(r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>', html, re.S)
        vs = re.findall(r'\[v(\d+)\].*?([A-Z][a-z]{2},\s+\d+\s+[A-Z][a-z]{2}\s+\d{4}\s+\d{2}:\d{2}:\d{2}\s+(?:UTC|GMT))', html, re.S)
        title = re.sub(r'\s+', ' ', tm.group(1)).strip() if tm else ""
        abst = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', am.group(1))).strip() if am else ""
        print(f"\n*** arXiv:{aid} | v1={vs[0][1] if vs else None}")
        print(f"    Title: {title}")
        print(f"    Abstract: {abst[:700]}")
    except Exception as e:
        print(f"\n*** arXiv:{aid} ERROR: {e}")
