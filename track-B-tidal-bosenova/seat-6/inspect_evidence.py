import json
import os

EV_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"

def dump_inspire(fname):
    p = os.path.join(EV_DIR, fname)
    if not os.path.exists(p):
        print(f"MISSING: {fname}")
        return
    d = json.load(open(p, encoding="utf-8"))
    if "queries" in d:
        for k, v in d["queries"].items():
            print(f"\n=== {k} (total={v.get('total')}) ===")
            for h in v.get("hits", []):
                auths = ", ".join(h["authors"][:3])
                print(f"  [{h['earliest_date']}] arXiv:{h['arxiv']} (cit={h['citation_count']}) | {h['title']} | {auths} | {h['journal']}")
    else:
        for bucket in ["inspire_broad_recent", "inspire_broad_cited"]:
            print(f"\n================ {bucket} ================")
            for k, v in d.get(bucket, {}).items():
                print(f"\n--- {k} (total={v.get('total')}) ---")
                for h in v.get("hits", [])[:15]:
                    auths = ", ".join(h["authors"][:3])
                    print(f"  [{h['earliest_date']}] arXiv:{h['arxiv']} (cit={h['citation_count']}) | {h['title']} | {auths} | {h['journal']}")
        print("\n================ OPENALEX ================")
        for k, v in d.get("openalex", {}).items():
            print(f"\n--- {k} (total={v.get('total')}) ---")
            for h in v.get("hits", [])[:10]:
                auths = ", ".join(h["authors"][:3])
                print(f"  [{h['pub_date']}] cit={h['cited_by']} | {h['title']} | {auths} | {h['venue']} | {h['doi']}")

dump_inspire("inspire_survey_wave1.json")
