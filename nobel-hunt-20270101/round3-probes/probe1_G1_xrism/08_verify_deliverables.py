import hashlib
import json
import os

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
md_path = os.path.join(BASE_DIR, "probe1_G1_report.md")
js_path = os.path.join(BASE_DIR, "probe1_G1_receipt.json")

# Enforce pure LF on markdown report
with open(md_path, "rb") as f:
    md_raw = f.read()
if b"\r\n" in md_raw:
    md_raw = md_raw.replace(b"\r\n", b"\n")
    with open(md_path, "wb") as f:
        f.write(md_raw)

with open(js_path, "rb") as f:
    js_raw = f.read()
parsed = json.loads(js_raw.decode("utf-8"))

print(f"REPORT : {md_path}")
print(f"  bytes={len(md_raw)} | pure_LF={b'\\r\\n' not in md_raw} | sha256={hashlib.sha256(md_raw).hexdigest()}")
print(f"RECEIPT: {js_path}")
print(f"  bytes={len(js_raw)} | pure_LF={b'\\r\\n' not in js_raw} | valid_json=True | verdict={parsed['verdict']} | sha256={hashlib.sha256(js_raw).hexdigest()}")
