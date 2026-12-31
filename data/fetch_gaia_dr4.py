import hashlib
import os
import re
import requests

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\data"

def probe_cdn():
    for url in [
        "https://cdn.gea.esac.esa.int/Gaia/gdr4/",
        "https://cdn.gea.esac.esa.int/Gaia/gdr4/variability/",
        "https://cdn.gea.esac.esa.int/Gaia/gdr4/non_single_stars/",
        "https://cdn.gea.esac.esa.int/Gaia/gdr4/performance_verification/",
    ]:
        try:
            r = requests.get(url, timeout=12)
            links = re.findall(r'href="([^"]+)"', r.text)
            print(f"CDN {r.status_code} {url} => {links[:30]}")
        except Exception as e:
            print(f"CDN_ERR {url}: {e}")

def fetch_tap():
    taps = [
        ("ESA", "https://gea.esac.esa.int/tap-server/tap/sync"),
        ("AIP", "https://gaia.aip.de/tap/sync"),
        ("ARI", "https://gaia.ari.uni-heidelberg.de/tap/sync"),
        ("ASI", "https://gaia.ssdc.asi.it/tap/sync"),
        ("CDS", "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"),
    ]
    tables = ["gaiadr4.bh_two_body_orbit", "gaiadr4.vari_microlensing"]
    for name, tap in taps:
        for tbl in tables:
            fn = os.path.join(OUT_DIR, tbl.replace(".", "_") + ".csv")
            if os.path.exists(fn) and os.path.getsize(fn) > 500:
                continue
            try:
                r = requests.post(
                    tap,
                    data={
                        "REQUEST": "doQuery",
                        "LANG": "ADQL",
                        "FORMAT": "csv",
                        "QUERY": f"SELECT * FROM {tbl}",
                    },
                    timeout=18,
                )
                head = r.text[:180].replace("\n", " | ")
                print(f"TAP {name} {tbl}: status={r.status_code} bytes={len(r.content)} head={head}")
                if r.status_code == 200 and len(r.content) > 500 and not r.text.lstrip().startswith("<"):
                    with open(fn, "wb") as f:
                        f.write(r.content)
                    h = hashlib.sha256(r.content).hexdigest()
                    print(f"SAVED {fn} bytes={len(r.content)} sha256={h}")
            except Exception as e:
                print(f"TAP_ERR {name} {tbl}: {e}")

if __name__ == "__main__":
    probe_cdn()
    fetch_tap()
