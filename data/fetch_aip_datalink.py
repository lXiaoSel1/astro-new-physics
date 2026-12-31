import os
import xml.etree.ElementTree as ET
import requests

OUT = r"d:\AIForMath\projects\astro-new-physics\data\dr4_datalink"
os.makedirs(OUT, exist_ok=True)

TARGETS = [
    "6059400613544951552",
    "2032454944878107008",
    "4050302358026285312",
    "4053164279372999680",
    "4042928139682133120",
    "4055680099471023616",
    "6028496189222706432",
    "4511290951726598656",
    "6907829587034411520",
]

sess = requests.Session()
# First inspect links for target 0
r = sess.get(f"https://gaia.aip.de/datalink/links?ID={TARGETS[0]}", timeout=15)
print("=== SAMPLE VOTABLE ===")
print(r.text)

for sid in TARGETS:
    r = sess.get(f"https://gaia.aip.de/datalink/links?ID={sid}", timeout=15)
    root = ET.fromstring(r.text)
    rows = []
    for tr in root.findall(".//{http://www.ivoa.net/xml/VOTable/v1.3}TR"):
        tds = [td.text or "" for td in tr.findall("{http://www.ivoa.net/xml/VOTable/v1.3}TD")]
        rows.append(tds)
    print(f"SID {sid}: {len(rows)} links")
    for tds in rows:
        access_url = tds[1] if len(tds) > 1 else ""
        desc = tds[4] if len(tds) > 4 else ""
        sem = tds[5] if len(tds) > 5 else ""
        ctype = tds[6] if len(tds) > 6 else ""
        print(f"  url={access_url} | desc={desc} | sem={sem} | type={ctype}")
        if access_url and ("dr4" in access_url.lower() or "epoch" in desc.lower() or "astrom" in desc.lower() or "xp" in desc.lower()):
            try:
                dl = sess.get(access_url, timeout=30)
                if dl.status_code == 200 and len(dl.content) > 100:
                    safe_desc = "".join(c if c.isalnum() else "_" for c in (desc or "item"))[:40]
                    ext = ".xml" if "xml" in ctype or dl.text.lstrip().startswith("<") else ".dat"
                    fn = os.path.join(OUT, f"{sid}_{safe_desc}{ext}")
                    with open(fn, "wb") as f:
                        f.write(dl.content)
                    print(f"    SAVED {fn} ({len(dl.content)} bytes)")
            except Exception as e:
                print(f"    DL_ERR: {e}")
