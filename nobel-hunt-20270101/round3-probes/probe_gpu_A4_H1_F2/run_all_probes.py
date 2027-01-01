import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe_gpu_A4_H1_F2"
PY = sys.executable

ENV = os.environ.copy()
ENV["OMP_NUM_THREADS"] = "1"
ENV["MKL_NUM_THREADS"] = "1"
ENV["OPENBLAS_NUM_THREADS"] = "1"
ENV["NUMEXPR_NUM_THREADS"] = "1"

PROBES = [
    ("Probe5_F2", os.path.join(OUT_DIR, "probe5_F2_vlasov.py"), os.path.join(OUT_DIR, "probe5_F2_receipt.json")),
    ("Probe3_A4_E5", os.path.join(OUT_DIR, "probe3_A4_E5_twist_gr.py"), os.path.join(OUT_DIR, "probe3_A4_receipt.json")),
    ("Probe4_H1", os.path.join(OUT_DIR, "probe4_H1_axion_ngkr.py"), os.path.join(OUT_DIR, "probe4_H1_receipt.json")),
]

master = {
    "workflow": "Round3_Serialized_GPU_Probes_F2_A4_H1",
    "started_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "execution_order": [p[0] for p in PROBES],
    "results": {},
}

for name, script, rec_path in PROBES:
    print(f"\n{'='*70}\n>>> STARTING {name} ({script}) <<<\n{'='*70}", flush=True)
    t0 = time.perf_counter()
    p = subprocess.run([PY, script], env=ENV, capture_output=False)
    elapsed = round(time.perf_counter() - t0, 2)
    print(f">>> FINISHED {name}: rc={p.returncode}, elapsed={elapsed}s", flush=True)
    if p.returncode == 0 and os.path.exists(rec_path):
        with open(rec_path, encoding="utf-8") as f:
            data = json.load(f)
        master["results"][name] = {"rc": 0, "wall_s": elapsed, "receipt": data}
    else:
        master["results"][name] = {"rc": p.returncode, "wall_s": elapsed, "error": "failed or missing receipt"}
    time.sleep(1.0)  # brief settle between CUDA contexts

master["finished_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
unified_path = os.path.join(OUT_DIR, "probe_gpu_A4_H1_F2_receipt.json")
with open(unified_path, "w", encoding="utf-8") as f:
    json.dump(master, f, indent=2)
print("\nSaved unified receipt:", unified_path, flush=True)
