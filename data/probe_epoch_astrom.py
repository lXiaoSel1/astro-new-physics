import re
import requests

sid = "6059400613544951552"
for fmt in [sid, f"DR4+{sid}", f"gaiadr4_{sid}", f"Gaia+DR4+{sid}"]:
    try:
        r = requests.get("https://gaia.aip.de/datalink/links?ID=" + fmt, timeout=12)
        print("AIP_DL", fmt, r.status_code, "len=", len(r.text), "TR=", r.text.count("<TR>"))
    except Exception as e:
        print("AIP_DL_ERR", fmt, e)

try:
    rv = requests.get(f"https://gaia.aip.de/gaia/viewer/dr4/{sid}", timeout=15)
    print("AIP_VIEWER:", rv.status_code, len(rv.text))
    urls = re.findall(r'https?://[^"\'\s<>]+', rv.text)
    rel = re.findall(r'["\'](/[^"\'\s<>]*(?:datalink|epoch|astrom|phot|download|api|dr4)[^"\'\s<>]*)["\']', rv.text, re.I)
    print("URLS:", sorted(set(urls))[:15])
    print("REL:", sorted(set(rel))[:20])
except Exception as e:
    print("VIEWER_ERR:", e)

# Also check Gaia/gdr4/Astrophysical_parameters and Reference_frame on CDN77 just in case
for pref in ["Gaia/gdr4/Astrophysical_parameters/", "Gaia/gdr4/Reference_frame/", "Gaia/gdr4/Extra-galactic/", "Gaia/gdr4/GaiaSourceWithRv/"]:
    r = requests.get(f"https://gaia-dr4.eu-1.cdn77-storage.com/?prefix={pref}&delimiter=/&max-keys=30", timeout=15)
    prefs = re.findall(r"<Prefix>([^<]+)</Prefix>", r.text)
    print("CDN", pref, "=>", [p for p in prefs if p != pref][:10])
