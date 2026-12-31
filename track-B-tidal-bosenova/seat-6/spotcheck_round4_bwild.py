import json
import math
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")

files = {
    "b3_fdtd": base_b / "seat-3" / "round4_fdtd_results.json",
    "b3_bw26": base_b / "seat-3" / "round4_gates_bw2_bw6.json",
    "b1_reg":  base_b / "seat-1" / "round4_regime_results.json",
    "b1_add":  base_b / "seat-1" / "round4_addendum_results.json",
    "a1_p2":   base_b / "seat-1" / "bwild_verifier" / "phase2_crosscheck.json",
    "a1_p2b":  base_b / "seat-1" / "bwild_verifier" / "phase2b_bw2_bw6_results.json",
}

data = {}
for k, p in files.items():
    exists = p.exists()
    print(f"[FILE] {k}: exists={exists}, size={p.stat().st_size if exists else 0}")
    if exists:
        data[k] = json.loads(p.read_text(encoding="utf-8"))

print("\n=== 1. TOP-LEVEL KEYS ===")
for k, d in data.items():
    print(f"  {k}: {list(d.keys())}")

# Check B3 FDTD JSON details
b3 = data["b3_fdtd"]
print("\n=== 2. B3 UPGRADE 1 (SC-KG Energy & Dipole) ===")
for k in b3:
    if "upgrade1" in k.lower() or "u1" in k.lower() or "energy" in k.lower() or "kg" in k.lower():
        print("  key:", k)
        v = b3[k]
        if isinstance(v, dict):
            print("   subkeys:", list(v.keys()))

# Dump structured summary of all keys in b3_fdtd
def summarize(obj, prefix="", depth=0):
    if depth > 2:
        return
    if isinstance(obj, dict):
        for kk, vv in obj.items():
            if isinstance(vv, (dict, list)):
                ln = len(vv)
                print(f"{prefix}{kk}: {type(vv).__name__}(len={ln})")
                if depth < 2 and ln <= 15:
                    summarize(vv, prefix + "  ", depth + 1)
            else:
                print(f"{prefix}{kk}: {vv}")
    elif isinstance(obj, list):
        if obj and isinstance(obj[0], dict):
            print(f"{prefix}[0] keys: {list(obj[0].keys())}")

print("\n--- b3_fdtd structure ---")
summarize(b3, "  ", 0)

print("\n--- b3_bw26 structure ---")
summarize(data["b3_bw26"], "  ", 0)

print("\n--- a1_p2 structure ---")
summarize(data["a1_p2"], "  ", 0)

print("\n--- a1_p2b structure ---")
summarize(data["a1_p2b"], "  ", 0)

# Independent first-principles physical constants check for B1 invariant
e_SI = 1.602176634e-19
m_e_SI = 9.1093837015e-31
c_SI = 2.99792458e8
B0 = 10.0
W = 0.10
inv_SI = (e_SI * B0 * W) / (2 * math.pi * m_e_SI * c_SI)
# Gaussian check: e_CGS = 4.8032047e-10 statC, B_G = 1e5 G, W_cm = 10 cm, m_g = 9.1093837e-28 g, c_cm = 2.99792458e10
inv_CGS = (4.80320471257e-10 * 1e5 * 10.0) / (2 * math.pi * 9.1093837015e-28 * (2.99792458e10 ** 2))
print(f"\n=== 3. B1 MAGNETIZATION-FRESNEL INVARIANT CHECK ===")
print(f"  SI  e*B0*W/(2*pi*m_e*c)   = {inv_SI:.6f}")
print(f"  CGS e*B0*W/(2*pi*m_e*c^2) = {inv_CGS:.6f}")
print(f"  f_c(10 T) [GHz]           = {e_SI*10.0/(2*math.pi*m_e_SI)/1e9:.4f}")
print(f"  omega_tilde(1 THz, 10 T)  = {(e_SI*10.0/(2*math.pi*m_e_SI))/1e12:.6f}")
print(f"  omega_tilde(604.5 MHz, 1e15 G) = {(e_SI*1e11/(2*math.pi*m_e_SI))/604.5e6:.4e}")
print(f"  omega_tilde(604.5 MHz, 1e12 G) = {(e_SI*1e8/(2*math.pi*m_e_SI))/604.5e6:.4e}")

# Check Wave 2 inner BC vs Round 4 inner BC in B3 code!
w2_py = base_b / "seat-3" / "killtest_B_fdtd.py"
r4_py = base_b / "seat-3" / "round4_selfconsistent_fdtd.py"
print("\n=== 4. INNER BC CHECK (WAVE 2 vs ROUND 4) ===")
for label, fp in [("Wave 2 killtest_B_fdtd.py", w2_py), ("Round 4 round4_selfconsistent_fdtd.py", r4_py)]:
    txt = fp.read_text(encoding="utf-8", errors="replace")
    lines = txt.splitlines()
    hits = [(i+1, l.strip()) for i, l in enumerate(lines) if any(w in l for w in ["sponge", "E[0]", "inner", "absorb", "reflect"])]
    print(f"  {label}: {len(hits)} BC-related lines (first 12):")
    for ln, s in hits[:12]:
        print(f"    L{ln}: {s}")
