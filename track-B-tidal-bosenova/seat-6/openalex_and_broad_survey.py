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

INSPIRE_BROAD = {
    "axion_stars_tidal_broad": '("axion star" OR "axion stars" OR "bose star" OR "bose stars") AND tidal',
    "boson_stars_tidal_broad": '("boson star" OR "boson stars") AND tidal AND (collapse OR disruption OR heating OR resonance OR eccentric)',
    "bosenova_broad": '(bosenova OR "bose-nova" OR bosenovae OR axinova OR axinovae)',
    "axion_stars_frb_broad": '("axion star" OR "axion stars" OR "axion minicluster" OR "axion clump" OR bosenova) AND ("fast radio burst" OR "fast radio bursts" OR FRB OR FRBs)',
    "axion_star_collapse_classic": '("axion star" OR "axion stars" OR "bose star" OR "bose stars") AND (collapse OR bosenova) AND de < 2022',
    "soliton_tidal_gpp_broad": '(soliton OR solitons OR "boson star" OR "axion star") AND ("tidal disruption" OR "tidal stripping" OR "tidal heating" OR "tidal compression" OR "tidal resonance" OR "tidal collapse")',
    "parametric_resonance_axion_star": '("axion star" OR "axion stars" OR "boson star" OR "boson stars" OR "bose star") AND ("parametric resonance" OR "parametric instability" OR "breathing mode" OR "radial oscillation" OR "radial oscillations")',
    "chime_cat2_episodic": '("CHIME/FRB" AND ("Catalog 2" OR "Second" OR "20210601A")) OR ("FRB 20210601A")',
}

OPENALEX_QUERIES = {
    "oa_tidal_bosenova": "tidal bosenova axion star",
    "oa_bec_parametric_collapse": "Bose-Einstein condensate parametric resonance collapse bosenova",
    "oa_bec_faraday_collapse": "attractive Bose-Einstein condensate Faraday waves collapse",
    "oa_axion_star_tidal_collapse": "axion star tidal collapse disruption",
    "oa_frb_20210601A": "FRB 20210601A",
    "oa_chime_catalog_2": "Second CHIME/FRB Catalog",
    "oa_repeated_bosenova": "repeated bosenova OR periodic bosenova OR recurrent bosenova",
    "oa_axion_star_frb_2024_2026": "axion star fast radio burst",
    "oa_soliton_tidal_disruption": "tidal disruption solitons self-interacting ultralight axion",
    "oa_boson_star_tidal_resonance": "boson star tidal resonance eccentric",
}

def query_inspire(q, size=30, sort="mostcited"):
    params = urllib.parse.urlencode({"q": q, "size": size, "sort": sort})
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
        abstract = abs_list[0].get("value", "")[:450] if abs_list else ""
        hits.append({
            "inspire_id": h.get("id"),
            "arxiv": arxivs[0] if arxivs else None,
            "earliest_date": m.get("earliest_date"),
            "citation_count": m.get("citation_count", 0),
            "title": titles[0] if titles else "",
            "authors": authors,
            "journal": journal,
            "abstract": abstract,
        })
    return total, hits

def query_openalex(search_str, per_page=15):
    params = urllib.parse.urlencode({
        "search": search_str,
        "per-page": per_page,
        "select": "id,doi,title,publication_year,publication_date,cited_by_count,authorships,primary_location",
    })
    url = f"https://api.openalex.org/works?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0 (mailto:audit@example.org)"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    hits = []
    for w in data.get("results", []):
        auths = [a.get("author", {}).get("display_name", "") for a in w.get("authorships", [])[:5]]
        src = (w.get("primary_location") or {}).get("source") or {}
        hits.append({
            "doi": w.get("doi"),
            "pub_date": w.get("publication_date"),
            "year": w.get("publication_year"),
            "cited_by": w.get("cited_by_count"),
            "title": w.get("title"),
            "authors": auths,
            "venue": src.get("display_name"),
        })
    return data.get("meta", {}).get("count", 0), hits

out = {
    "fetched_at_utc": datetime.now(timezone.utc).isoformat(),
    "inspire_broad_recent": {},
    "inspire_broad_cited": {},
    "openalex": {},
}

for name, q in INSPIRE_BROAD.items():
    for sort_mode, bucket in [("mostrecent", "inspire_broad_recent"), ("mostcited", "inspire_broad_cited")]:
        try:
            tot, hits = query_inspire(q, size=20, sort=sort_mode)
            out[bucket][name] = {"query": q, "total": tot, "hits": hits}
            print(f"[INSPIRE-{sort_mode}] {name}: total={tot}", flush=True)
        except Exception as e:
            out[bucket][name] = {"query": q, "error": str(e)}
            print(f"[ERR] {name} {sort_mode}: {e}", flush=True)
        time.sleep(0.35)

for name, q in OPENALEX_QUERIES.items():
    try:
        tot, hits = query_openalex(q, per_page=15)
        out["openalex"][name] = {"query": q, "total": tot, "hits": hits}
        print(f"[OA] {name}: total={tot}", flush=True)
    except Exception as e:
        out["openalex"][name] = {"query": q, "error": str(e)}
        print(f"[ERR-OA] {name}: {e}", flush=True)
    time.sleep(0.25)

out_path = os.path.join(OUT_DIR, "broad_literature_wave1.json")
with open(out_path, "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print(f"Saved {out_path}", flush=True)
