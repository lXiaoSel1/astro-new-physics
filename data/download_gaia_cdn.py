import hashlib
import json
import os
import xml.etree.ElementTree as ET
import pandas as pd
import requests

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\data"
S3_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
CDN_BASE = "https://cdn.gea.esac.esa.int/"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}


def ls(prefix):
    url = f"{S3_BASE}?prefix={prefix}&delimiter=/"
    r = requests.get(url, timeout=20)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    prefs = [e.text for e in root.findall(".//s3:CommonPrefixes/s3:Prefix", NS)]
    keys = [
        (e.find("s3:Key", NS).text, int(e.find("s3:Size", NS).text))
        for e in root.findall(".//s3:Contents", NS)
    ]
    return prefs, keys


def list_recursive_small(prefix, max_depth=3):
    found = []
    prefs, keys = ls(prefix)
    found.extend(keys)
    if max_depth > 0:
        for p in prefs:
            found.extend(list_recursive_small(p, max_depth - 1))
    return found


def main():
    pv_prefs, pv_keys = ls("Gaia/gdr4/Performance_verification/")
    var_prefs, var_keys = ls("Gaia/gdr4/Variability/")
    nss_prefs, nss_keys = ls("Gaia/gdr4/Non-single_stars/")
    print("PV:", pv_prefs, pv_keys)
    print("VAR:", var_prefs)
    print("NSS:", nss_prefs)

    targets = []
    for p in pv_prefs:
        if "bh" in p.lower() or "black" in p.lower() or "orbit" in p.lower() or "microlens" in p.lower():
            targets.extend(list_recursive_small(p, 2))
    for p in var_prefs:
        if "microlens" in p.lower():
            targets.extend(list_recursive_small(p, 2))

    print("MATCHED_FILES:", targets)

    manifest = []
    for key, size in targets:
        if size == 0 or size > 50_000_000:
            print(f"SKIP {key} size={size}")
            continue
        url = CDN_BASE + key
        fname = os.path.basename(key)
        # Disambiguate generic filenames using parent dir
        parent = os.path.basename(os.path.dirname(key))
        if fname.startswith("part") or fname.startswith("000") or fname.startswith("data"):
            fname = f"{parent}_{fname}"
        out_path = os.path.join(OUT_DIR, fname)
        print(f"DOWNLOADING {url} ({size} bytes) -> {out_path}")
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        with open(out_path, "wb") as f:
            f.write(r.content)
        h = hashlib.sha256(r.content).hexdigest()
        info = {"key": key, "url": url, "local_path": out_path, "bytes": len(r.content), "sha256": h}
        # If parquet or csv.gz, summarize shape & columns and also save CSV if small
        try:
            if out_path.endswith(".parquet"):
                df = pd.read_parquet(out_path)
                info["rows"] = len(df)
                info["cols"] = list(df.columns)
                csv_path = out_path.replace(".parquet", ".csv")
                if len(df) <= 50000:
                    df.to_csv(csv_path, index=False)
                    info["csv_path"] = csv_path
                print(f"  PARQUET OK: shape={df.shape} cols={list(df.columns)[:12]}...")
            elif out_path.endswith(".csv.gz") or out_path.endswith(".csv"):
                df = pd.read_csv(out_path, comment="#", low_memory=False)
                info["rows"] = len(df)
                info["cols"] = list(df.columns)
                print(f"  CSV OK: shape={df.shape} cols={list(df.columns)[:12]}...")
        except Exception as e:
            info["parse_err"] = str(e)
            print(f"  PARSE_WARN: {e}")
        manifest.append(info)

    with open(os.path.join(OUT_DIR, "gaia_dr4_manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print(f"DONE_TOTAL={len(manifest)}")


if __name__ == "__main__":
    main()
