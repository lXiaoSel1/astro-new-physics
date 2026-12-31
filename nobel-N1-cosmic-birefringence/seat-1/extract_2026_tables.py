import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import re
import requests

headers = {"User-Agent": "astro-n1-research-hunter/1.0"}

print("=== 1. antolonappan/cbdb/cbdb.toml ===")
r = requests.get("https://raw.githubusercontent.com/antolonappan/cbdb/main/cbdb.toml", headers=headers, timeout=15)
print(f"HTTP {r.status_code}")
print(r.text[:2500])

print("\n=== 2. Extract tables and key quantitative results from arXiv:2608.06480 & 2612.13768 ===")
for aid in ["2608.06480", "2612.13768"]:
    r = requests.get(f"https://arxiv.org/html/{aid}", headers=headers, timeout=20)
    print(f"\n================ arXiv:{aid} ================")
    if r.status_code == 200:
        # extract <table ...>...</table>
        tables = re.findall(r'<table[^>]*>.*?</table>', r.text, re.S)
        print(f"Found {len(tables)} HTML tables")
        for idx, tb in enumerate(tables):
            # clean rows
            rows = re.findall(r'<tr[^>]*>(.*?)</tr>', tb, re.S)
            print(f"\n  --- Table {idx+1} ({len(rows)} rows) ---")
            for row in rows[:25]:
                cells = re.findall(r'<t[hd][^>]*>(.*?)</t[hd]>', row, re.S)
                clean_cells = [re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', c)).strip() for c in cells]
                if any(clean_cells):
                    print("   |", " | ".join(clean_cells), "|")
        # also check captions
        caps = re.findall(r'<figcaption[^>]*>(.*?)</figcaption>', r.text, re.S)
        print(f"\n  Captions ({len(caps)}):")
        for ci, cp in enumerate(caps[:10]):
            ct = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', cp)).strip()
            print(f"   [{ci+1}] {ct[:240]}")
