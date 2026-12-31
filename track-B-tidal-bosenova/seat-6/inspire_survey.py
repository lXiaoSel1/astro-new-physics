import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"
os.makedirs(OUT_DIR, exist_ok=True)

QUERIES = {
    "axion_star_tidal": '"axion star" AND tidal',
    "boson_star_tidal_collapse": '"boson star" AND tidal AND (collapse OR disruption OR resonance OR heating)',
    "bosenova_all": 'bosenova AND (axion OR "boson star" OR soliton OR "fast radio burst" OR tidal)',
    "bosenova_periodic_repeated": 'bosenova AND (repeated OR periodic OR recurrent OR cyclic OR episodic OR multiple OR train)',
    "axion_star_collapse_2022_2026": '"axion star" AND (collapse OR bosenova OR axinova) AND de >= 2022',
    "axion_star_parametric_breathing": '("axion star" OR "boson star" OR "bose star") AND ("parametric resonance" OR "breathing mode" OR "Mathieu" OR "Faraday" OR "subcritical" OR "sub-critical")',
    "axion_star_frb": '("axion star" OR bosenova) AND ("fast radio burst" OR FRB)',
    "frb_20210601A_cat2": '"20210601A" OR ("CHIME/FRB" AND "Catalog 2") OR ("episodic" AND "CHIME" AND FRB)',
    "soliton_tidal_self_interacting": '(soliton OR "fuzzy dark matter" OR "ultralight dark matter") AND tidal AND ("self-interaction" OR "self-interacting" OR "Gross-Pitaevskii" OR collapse)',
    "tidal_collapse_subcritical_bec": '("tidal collapse" OR "tidal compression" OR "tidal resonance" OR "tidal excitation") AND ("boson star" OR "axion star" OR soliton OR condensate OR bosenova)',
    "axion_star_eccentric_binary": '("axion star" OR "boson star") AND eccentric AND (tidal OR collapse OR burst OR resonance)',
    "axinova_all": 'axinova OR "axion star explosion"',
    "bosenova_superradiance_repeated": 'bosenova AND superradiance AND (repeated OR periodic OR collapse OR burst)',
    "axion_star_neutron_star_tidal": '"axion star" AND ("neutron star" OR magnetar OR pulsar) AND (tidal OR disruption OR repeating OR FRB)',
}

def query_inspire(q, size=25):
    params = urllib.parse.urlencode({
        "q": q,
        "size": size,
        "sort": "mostrecent",
    })
    url = f"https://inspirehep.net/api/literature?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    total = data["hits"]["total"]
    hits = []
    for h in data["hits"]["hits"]:
        m = h.get("metadata", {})
        arxivs = [e.get("value") for e in m.get("arxiv_eprints", [])]
        titles = [t.get("title") for t in m.get("titles", [])]
        authors = [a.get("full_name") for a in m.get("authors", [])[:5]]
        pub = m.get("publication_info", [{}])[0] if m.get("publication_info") else {}
        journal = f"{pub.get('journal_title','')} {pub.get('journal_volume','')} ({pub.get('year','')}) {pub.get('artid', pub.get('page_start',''))}".strip()
        abs_list = m.get("abstracts", [])
        abstract = abs_list[0].get("value", "")[:500] if abs_list else ""
        hits.append({
            "inspire_id": h.get("id"),
            "arxiv": arxivs[0] if arxivs else None,
            "earliest_date": m.get("earliest_date"),
            "created_utc": h.get("created"),
            "citation_count": m.get("citation_count", 0),
            "title": titles[0] if titles else "",
            "authors": authors,
            "journal": journal,
            "abstract": abstract,
        })
    return total, hits

results = {
    "fetched_at_utc": datetime.now(timezone.utc).isoformat(),
    "source": "https://inspirehep.net/api/literature",
    "queries": {},
}

for name, q in QUERIES.items():
    try:
        total, hits = query_inspire(q, size=25)
        results["queries"][name] = {"query": q, "total": total, "returned": len(hits), "hits": hits}
        print(f"[OK] {name}: total={total}, returned={len(hits)}", flush=True)
    except Exception as e:
        results["queries"][name] = {"query": q, "error": str(e)}
        print(f"[ERR] {name}: {e}", flush=True)
    time.sleep(0.5)

out_path = os.path.join(OUT_DIR, "inspire_survey_wave1.json")
with open(out_path, "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
print(f"Saved to {out_path}", flush=True)
