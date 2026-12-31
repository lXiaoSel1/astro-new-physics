import json
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"
os.makedirs(OUT_DIR, exist_ok=True)

QUERIES = {
    "tidal_axion_star": 'all:"axion star" AND all:"tidal"',
    "tidal_boson_star_collapse": '(all:"boson star" OR all:"axion star") AND all:"tidal" AND (all:"collapse" OR all:"disruption" OR all:"heating")',
    "bosenova_axion": 'all:"bosenova" AND (all:"axion" OR all:"boson star" OR all:"soliton")',
    "bosenova_periodic_repeated": 'all:"bosenova" AND (all:"repeated" OR all:"periodic" OR all:"recurrent" OR all:"cyclic" OR all:"episodic")',
    "axion_star_parametric_resonance": '(all:"axion star" OR all:"boson star" OR all:"bose star") AND (all:"parametric resonance" OR all:"Mathieu" OR all:"Faraday" OR all:"breathing mode")',
    "frb_bosenova_axion_star": '(all:"fast radio burst" OR all:"FRB") AND (all:"bosenova" OR all:"axion star")',
    "frb_20210601A_cat2": 'all:"20210601A" OR all:"Catalog 2" AND all:"CHIME"',
    "subcritical_collapse_bec_gpp": '(all:"Gross-Pitaevskii-Poisson" OR all:"Schrodinger-Poisson") AND (all:"tidal" OR all:"parametric" OR all:"collapse" OR all:"bosenova")',
    "tidal_collapse_soliton": '(all:"ultralight dark matter" OR all:"fuzzy dark matter" OR all:"soliton") AND all:"tidal" AND (all:"collapse" OR all:"resonance" OR all:"disruption")',
    "axion_star_binary_eccentric": '(all:"axion star" OR all:"boson star") AND (all:"eccentric" OR all:"binary") AND (all:"tidal" OR all:"collapse" OR all:"burst")',
}

NS = {"atom": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}

def query_arxiv(search_query, max_results=25):
    params = urllib.parse.urlencode({
        "search_query": search_query,
        "start": 0,
        "max_results": max_results,
        "sortBy": "submittedDate",
        "sortOrder": "descending",
    })
    url = f"https://export.arxiv.org/api/query?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        raw = resp.read()
    root = ET.fromstring(raw)
    entries = []
    for entry in root.findall("atom:entry", NS):
        aid_url = entry.findtext("atom:id", "", NS)
        aid = aid_url.split("/abs/")[-1] if "/abs/" in aid_url else aid_url
        title = " ".join(entry.findtext("atom:title", "", NS).split())
        summary = " ".join(entry.findtext("atom:summary", "", NS).split())
        published = entry.findtext("atom:published", "", NS)
        updated = entry.findtext("atom:updated", "", NS)
        authors = [a.findtext("atom:name", "", NS) for a in entry.findall("atom:author", NS)]
        cats = [c.attrib.get("term", "") for c in entry.findall("atom:category", NS)]
        journal = entry.findtext("arxiv:journal_ref", "", NS)
        entries.append({
            "id": aid,
            "published_utc": published,
            "updated_utc": updated,
            "title": title,
            "authors": authors[:5],
            "n_authors": len(authors),
            "categories": cats,
            "journal_ref": journal,
            "summary": summary[:600],
        })
    return entries

all_results = {
    "fetched_at_utc": datetime.now(timezone.utc).isoformat(),
    "queries": {},
}

for name, q in QUERIES.items():
    try:
        hits = query_arxiv(q, max_results=25)
        all_results["queries"][name] = {"query": q, "count": len(hits), "entries": hits}
        print(f"[OK] {name}: {len(hits)} hits")
    except Exception as e:
        all_results["queries"][name] = {"query": q, "error": str(e)}
        print(f"[ERR] {name}: {e}")
    time.sleep(3.2)

out_path = os.path.join(OUT_DIR, "arxiv_survey_wave1.json")
with open(out_path, "w", encoding="utf-8") as f:
    json.dump(all_results, f, indent=2, ensure_ascii=False)
print(f"Saved to {out_path}")
