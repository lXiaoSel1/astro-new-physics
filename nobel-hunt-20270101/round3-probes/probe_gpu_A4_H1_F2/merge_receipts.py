import json, os, hashlib
from datetime import datetime, timezone

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe_gpu_A4_H1_F2"

with open(os.path.join(OUT_DIR, "probe_gpu_A4_H1_F2_receipt.json"), encoding="utf-8") as f:
    master = json.load(f)
with open(os.path.join(OUT_DIR, "refinement_checks_receipt.json"), encoding="utf-8") as f:
    ref = json.load(f)
with open(os.path.join(OUT_DIR, "probe4_H1_exact_receipt.json"), encoding="utf-8") as f:
    p4_exact = json.load(f)

master["diagnostic_refinements"] = {
    "Probe3_A4_ko020_axis_convergence": ref["probe3_ko020_convergence"],
    "Probe4_H1_canonical_pre_signfix_audit": ref["probe4_canonical_ngkr"],
    "Probe4_H1_exact_energy_conserving_ngkr": p4_exact,
}
master["verdicts"] = {
    "F2_Nonlinear_Bernstein_Landau": "GO (UNCONDITIONAL)",
    "A4_E5_2plus1_Twist_Vacuum_GR": "GO (WITH AMR/STRETCHED-GRID FP64 ARCHITECTURE)",
    "H1_QCD_Axion_Worldsheet_EFT_2612_31357": "CAUTION -> CONDITIONAL GO (EFT PASSES AT 0.10%-0.56%; KINK RECONNECTION NEEDS CHARACTERISTIC/DIAMOND STRING SOLVER)",
}
master["updated_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

out_path = os.path.join(OUT_DIR, "probe_gpu_A4_H1_F2_receipt.json")
with open(out_path, "w", encoding="utf-8", newline="\n") as f:
    json.dump(master, f, indent=2)

raw = open(out_path, "rb").read()
print("Unified receipt updated:", len(raw), "B | SHA256:", hashlib.sha256(raw).hexdigest())
