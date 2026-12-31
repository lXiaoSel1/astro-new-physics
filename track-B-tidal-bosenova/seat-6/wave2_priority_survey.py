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

INSPIRE_W2 = {
    # Candidate B-Main specific checks: Vacuum tidal stabilization + Matter-crossing / disk-crossing collapse
    "bmain_tidal_stabilization_bs": '("axion star" OR "boson star" OR "bose star" OR soliton) AND tidal AND (stabilize OR stabilization OR "critical mass" OR "maximum mass" OR "no-go")',
    "bmain_disk_crossing_axion_star": '("axion star" OR "boson star" OR "bose star" OR soliton) AND ("disk crossing" OR "galactic disk" OR "baryonic" OR "accretion disk") AND (collapse OR bosenova OR "critical mass")',
    "bmain_baryon_potential_soliton_collapse": '(soliton OR "axion star" OR "boson star") AND (baryon OR baryonic OR Plummer) AND ("critical mass" OR collapse OR bosenova)',
    "bmain_quintic_pulsation_axion_star": '("axion star" OR "boson star") AND (quintic OR sextic OR "phi^6") AND (pulsation OR oscillation OR bounce OR burst)',
    # Candidate B-Wild (B3) specific checks: Nonlinear / relativistic axion-plasma conversion, RSIT, charge starvation, odd harmonics, dielectric invariance, plasma-mediated axion self-interaction
    "bwild_axion_nonlinear_plasma": 'axion AND plasma AND (nonlinear OR "non-linear" OR relativistic) AND (magnetar OR "neutron star" OR pulsar)',
    "bwild_axion_self_induced_transparency": 'axion AND ("self-induced transparency" OR "charge starvation" OR "charge-starvation" OR "Akhiezer-Polovin" OR "fold bifurcation")',
    "bwild_axion_magnetar_harmonics": 'axion AND (magnetar OR "neutron star" OR pulsar) AND ("odd harmonic" OR "odd harmonics" OR "third harmonic" OR "harmonics" OR "Duffing")',
    "bwild_axion_conversion_witte_millar_noordhuis": '(a Witte OR a Noordhuis OR a Millar OR a Battye OR a Caputo OR a Prabhu OR a McDonald) AND axion AND (magnetosphere OR plasma OR magnetar) AND de >= 2022',
    "bwild_rsit_frb_magnetar": '"self-induced transparency" AND (magnetar OR FRB OR "fast radio burst" OR pulsar)',
    "bwild_axion_stimulated_decay_plasma": 'axion AND ("stimulated decay" OR "parametric resonance") AND plasma AND (dielectric OR "group velocity" OR "refractive index" OR "magnetar")',
    "bwild_plasma_mediated_axion_self_int": 'axion AND plasma AND ("self-interaction" OR "effective potential" OR "quartic") AND (magnetar OR "magnetic field" OR relativistic)',
    "bwild_axion_stream_magnetar_frb": '("axion stream" OR "axion star" OR "tidally disrupted") AND (magnetar OR pulsar) AND (FRB OR "fast radio burst" OR burst)',
}

OPENALEX_W2 = {
    "oa_axion_rsit": 'axion "self-induced transparency"',
    "oa_axion_charge_starvation": 'axion "charge starvation" magnetar OR pulsar',
    "oa_axion_akhiezer_polovin": 'axion "Akhiezer-Polovin" OR "relativistic plasma oscillation"',
    "oa_axion_nonlinear_conversion_ns": 'axion nonlinear conversion magnetar OR "neutron star" plasma',
    "oa_axion_third_harmonic_plasma": 'axion "third harmonic" OR "odd harmonics" plasma magnetar',
    "oa_rsit_frb": '"self-induced transparency" "fast radio burst" OR magnetar',
    "oa_tidal_stabilization_axion_star": 'tidal stabilization "critical mass" "axion star" OR "boson star"',
    "oa_disk_crossing_axion_star_collapse": '"disk crossing" OR "galactic disk" "axion star" collapse bosenova',
}

def q_inspire(q, size=20):
    params = urllib.parse.urlencode({"q": q, "size": size, "sort": "mostrecent"})
    url = f"https://inspirehep.net/api/literature?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-Wave2Audit/1.0"})
    d = json.loads(urllib.request.urlopen(req, timeout=20).read().decode("utf-8"))
    hits = []
    for h in d["hits"]["hits"]:
        m = h.get("metadata", {})
        arxivs = [e.get("value") for e in m.get("arxiv_eprints", [])]
        titles = [t.get("title") for t in m.get("titles", [])]
        authors = [a.get("full_name") for a in m.get("authors", [])[:4]]
        abs_list = m.get("abstracts", [])
        hits.append({
            "arxiv": arxivs[0] if arxivs else None,
            "date": m.get("earliest_date"),
            "cit": m.get("citation_count", 0),
            "title": titles[0] if titles else "",
            "authors": authors,
            "abstract": abs_list[0].get("value", "")[:400] if abs_list else "",
        })
    return d["hits"]["total"], hits

def q_oa(s, per_page=10):
    params = urllib.parse.urlencode({
        "search": s,
        "per-page": per_page,
        "select": "doi,title,publication_date,cited_by_count,authorships,primary_location",
    })
    url = f"https://api.openalex.org/works?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-Wave2Audit/1.0 (mailto:audit@example.org)"})
    d = json.loads(urllib.request.urlopen(req, timeout=20).read().decode("utf-8"))
    hits = []
    for w in d.get("results", []):
        auths = [a.get("author", {}).get("display_name", "") for a in w.get("authorships", [])[:4]]
        src = ((w.get("primary_location") or {}).get("source") or {}).get("display_name")
        hits.append({
            "date": w.get("publication_date"),
            "cit": w.get("cited_by_count"),
            "title": w.get("title"),
            "authors": auths,
            "venue": src,
            "doi": w.get("doi"),
        })
    return d.get("meta", {}).get("count", 0), hits

out = {"fetched_at_utc": datetime.now(timezone.utc).isoformat(), "inspire": {}, "openalex": {}}
for k, q in INSPIRE_W2.items():
    try:
        tot, hits = q_inspire(q)
        out["inspire"][k] = {"query": q, "total": tot, "hits": hits}
        print(f"[INSPIRE] {k}: total={tot}", flush=True)
    except Exception as e:
        out["inspire"][k] = {"query": q, "error": str(e)}
        print(f"[ERR-I] {k}: {e}", flush=True)
    time.sleep(0.35)

for k, q in OPENALEX_W2.items():
    try:
        tot, hits = q_oa(q)
        out["openalex"][k] = {"query": q, "total": tot, "hits": hits}
        print(f"[OA] {k}: total={tot}", flush=True)
    except Exception as e:
        out["openalex"][k] = {"query": q, "error": str(e)}
        print(f"[ERR-OA] {k}: {e}", flush=True)
    time.sleep(0.25)

p = os.path.join(OUT_DIR, "wave2_priority_survey.json")
with open(p, "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print("Saved", p, flush=True)
