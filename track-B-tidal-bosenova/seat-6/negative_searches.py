import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"

INSPIRE_NEG = {
    "exact_tidal_bosenova": '"tidal bosenova"',
    "exact_subcritical_bosenova": '("subcritical" OR "sub-critical") AND bosenova',
    "triaxial_tidal_axion_boson": 'tidal AND triaxial AND (soliton OR "axion star" OR "boson star" OR "bose star")',
    "quadrupole_breathing_coupling_axion": 'quadrupole AND breathing AND ("axion star" OR "boson star" OR "Gross-Pitaevskii-Poisson")',
    "tidal_induced_collapse_axion_star": '("tidal-induced" OR "tidally induced" OR "tidal collapse" OR "tidal compression") AND ("axion star" OR "axion stars" OR "bose star" OR "bosenova")',
    "parametric_resonance_tidal_axion_star": '"parametric resonance" AND tidal AND ("axion star" OR "boson star" OR soliton OR bosenova)',
    "chime_cat2_axion_star": '("Catalog 2" OR "20210601A") AND ("axion star" OR bosenova)',
    "periodic_burst_train_bosenova": '("burst train" OR "burst trains") AND (bosenova OR "axion star" OR "boson star")',
}

OPENALEX_NEG = {
    "oa_exact_tidal_bosenova": '"tidal bosenova"',
    "oa_exact_subcritical_bosenova": '"subcritical bosenova" OR "sub-critical bosenova"',
    "oa_tidal_collapse_axion_star": '"tidal collapse" "axion star"',
    "oa_tidal_resonance_axion_star": '"tidal resonance" "axion star"',
    "oa_frb_20210601A_axion": '"20210601A" axion',
    "oa_frb_20210601A_bosenova": '"20210601A" bosenova',
}

out = {"fetched_at_utc": datetime.now(timezone.utc).isoformat(), "inspire": {}, "openalex": {}}

for k, q in INSPIRE_NEG.items():
    url = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode({"q": q, "size": 5})
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0"})
    try:
        d = json.loads(urllib.request.urlopen(req, timeout=15).read().decode("utf-8"))
        hits = [
            {
                "arxiv": (h["metadata"].get("arxiv_eprints") or [{}])[0].get("value"),
                "date": h["metadata"].get("earliest_date"),
                "title": h["metadata"]["titles"][0]["title"],
            }
            for h in d["hits"]["hits"]
        ]
        out["inspire"][k] = {"query": q, "total": d["hits"]["total"], "hits": hits}
        print(f"[INSPIRE] {k}: total={d['hits']['total']} hits={hits}", flush=True)
    except Exception as e:
        out["inspire"][k] = {"query": q, "error": str(e)}
        print(f"[ERR] {k}: {e}", flush=True)
    time.sleep(0.3)

for k, q in OPENALEX_NEG.items():
    url = "https://api.openalex.org/works?" + urllib.parse.urlencode({"search": q, "per-page": 5, "select": "doi,title,publication_date"})
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0 (mailto:audit@example.org)"})
    try:
        d = json.loads(urllib.request.urlopen(req, timeout=15).read().decode("utf-8"))
        hits = [{"date": w["publication_date"], "title": w["title"], "doi": w["doi"]} for w in d.get("results", [])]
        out["openalex"][k] = {"query": q, "total": d["meta"]["count"], "hits": hits}
        print(f"[OA] {k}: total={d['meta']['count']} hits={hits[:2]}", flush=True)
    except Exception as e:
        out["openalex"][k] = {"query": q, "error": str(e)}
        print(f"[ERR] {k}: {e}", flush=True)
    time.sleep(0.25)

with open(os.path.join(OUT_DIR, "negative_searches_wave1.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print("Saved negative_searches_wave1.json")
