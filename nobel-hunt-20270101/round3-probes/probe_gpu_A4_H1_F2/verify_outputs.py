import hashlib, os

base = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe_gpu_A4_H1_F2"
for fn in ["probe_gpu_A4_H1_F2_report.md", "probe_gpu_A4_H1_F2_receipt.json"]:
    p = os.path.join(base, fn)
    raw = open(p, "rb").read()
    if b"\r\n" in raw:
        raw = raw.replace(b"\r\n", b"\n")
        open(p, "wb").write(raw)
        print("Normalized LF:", fn)
    raw = open(p, "rb").read()
    print(f"{fn}: {len(raw)} B | CRLF={b'\\r\\n' in raw} | SHA256={hashlib.sha256(raw).hexdigest()}")
