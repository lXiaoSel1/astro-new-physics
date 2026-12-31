import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia")
A3_MD = ROOT / "seat-3" / "round5_identifiability_theorem.md"
A3_JSON = ROOT / "seat-3" / "round5_theorem_verify_results.json"
A3_JSON_ALT = ROOT / "seat-3" / "round5_identifiability_results.json"
A3_PY = ROOT / "seat-3" / "round5_theorem_verify.py"
A2_MD = ROOT / "seat-2" / "round5_global_dr4_report.md"
A2_JSON = ROOT / "seat-2" / "round5_global_dr4_results.json"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


print("=" * 78)
print("1. FILE EXISTENCE & SHA-256 INTEGRITY")
print("=" * 78)
for label, p in [
    ("A3_MD", A3_MD),
    ("A3_JSON (actual)", A3_JSON),
    ("A3_JSON (dispatch name)", A3_JSON_ALT),
    ("A2_MD", A2_MD),
    ("A2_JSON", A2_JSON),
]:
    if p.exists():
        print(f"  {label:24s}: EXISTS ({p.stat().st_size:>9,d} B) sha256={sha256_file(p)[:16]}...")
    else:
        print(f"  {label:24s}: MISSING! ({p.name})")

a3 = json.loads(A3_JSON.read_text(encoding="utf-8"))
a2 = json.loads(A2_JSON.read_text(encoding="utf-8"))

print("\n" + "=" * 78)
print("2. PAPER A-I INDEPENDENT MATHEMATICAL & JSON SPOT-CHECKS")
print("=" * 78)

# 2a. Theorem 3B independent roots & uniform grazing values
def g_grazing_linear_ld(rho: float, Gamma: float):
    # Standard microlensing linear LD (Albrow/Yoo/Witt-Mao):
    # I(r) = [1 - Gamma*(1 - 1.5*sqrt(1 - (r/rho)^2))] / (pi*rho^2)
    def I_unnorm(t):
        return 1.0 - Gamma * (1.0 - 1.5 * math.sqrt(max(0.0, 1.0 - t * t)))

    num_transp, _ = quad(lambda th: -2.0 * rho * I_unnorm(math.sin(th)) * math.cos(th) / ((rho * math.sin(th)) ** 2 + 4.0) ** 1.5, 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-13)
    den_I, _ = quad(lambda th: rho * I_unnorm(math.sin(th)) * math.cos(th) * ((rho * math.sin(th)) ** 2 + 2.0) / math.sqrt((rho * math.sin(th)) ** 2 + 4.0), 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-13)
    g_transp = num_transp / den_I
    R_crit = 0.5 * (math.sqrt(4.0 + rho * rho) - rho)
    A_pspl = (rho * rho + 2.0) / (rho * math.sqrt(rho * rho + 4.0))
    I_limb = 1.0 - Gamma
    delta_g = (rho * R_crit * I_limb * (A_pspl - 1.0)) / (8.0 * den_I)
    return g_transp + delta_g, g_transp, delta_g, R_crit


g010, gt010, dg010, _ = g_grazing_linear_ld(0.10, 0.0)
g050, gt050, dg050, _ = g_grazing_linear_ld(0.50, 0.0)
print(f"  Thm 3B Gamma=0 rho=0.10: indep={g010:.12f}, json={a3['test3_grazing']['checks'][0]['g_ana']:.12f}, diff={abs(g010 - a3['test3_grazing']['checks'][0]['g_ana']):.2e}")
print(f"  Thm 3B Gamma=0 rho=0.50: indep={g050:.12f}, json={a3['test3_grazing']['checks'][1]['g_ana']:.12f}, diff={abs(g050 - a3['test3_grazing']['checks'][1]['g_ana']):.2e}")

max_root_diff = 0.0
for g_str, rec in a3["test3_grazing"]["rho_flip_table"].items():
    Gam = float(g_str)
    r_ind = brentq(lambda r: g_grazing_linear_ld(r, Gam)[0], 1e-6, 2.0, xtol=1e-15, rtol=1e-15)
    diff = abs(r_ind - rec["rho_flip"])
    max_root_diff = max(max_root_diff, diff)
    print(f"  rho_flip(Gamma={g_str}): indep={r_ind:.12f}, json={rec['rho_flip']:.12f}, diff={diff:.2e}")
print(f"  MAX Thm 3B root diff = {max_root_diff:.2e}")

# 2b. Check Test 3 convergence ratios (verifying A4 Catch 4A cancellation fix!)
print("  Test 3 convergence ratios (err_1e5 / err_1e9):")
for row in a3["test3_grazing"]["checks"]:
    ratio = row["err_1e5"] / row["err_1e9"]
    print(f"    Gamma={row['Gamma']:.1f}, rho={row['rho']:.2f}: err_1e5={row['err_1e5']:.3e}, err_1e9={row['err_1e9']:.3e}, ratio={ratio:.2f}x")

# 2c. Verify Corollary 1C cusp counterexample m(x) = 1 - exp(-x)
def u_cusp(x):
    if x == 0.0:
        return 0.0
    s = 1.0 if x > 0 else -1.0
    ax = abs(x)
    return s * (ax + math.expm1(-ax) / ax)

def up_cusp(x):
    return 1.0 - math.expm1(-x) / (x * x) - math.exp(-x) / x

res_min = minimize_scalar(up_cusp, bounds=(1e-4, 20.0), method="bounded", options={"xatol": 1e-13})
xp_05 = brentq(lambda x: u_cusp(x) - 0.5, 1e-6, 5.0, xtol=1e-14)
xm_05 = brentq(lambda x: u_cusp(x) - 0.5, -5.0, -1e-9, xtol=1e-14)
xp_1m = brentq(lambda x: u_cusp(x) - (1.0 - 1e-8), 1e-6, 5.0, xtol=1e-14)
xm_1m = brentq(lambda x: u_cusp(x) - (1.0 - 1e-8), -5.0, -1e-12, xtol=1e-14)
xp_1p = brentq(lambda x: u_cusp(x) - (1.0 + 1e-8), 1e-6, 5.0, xtol=1e-14)
mu_p_1m = abs(xp_1m / ((1.0 - 1e-8) * up_cusp(xp_1m)))
mu_m_1m = abs(xm_1m / ((1.0 - 1e-8) * up_cusp(abs(xm_1m))))
A_1m = mu_p_1m + mu_m_1m
A_1p = abs(xp_1p / ((1.0 + 1e-8) * up_cusp(xp_1p)))
cusp_j = a3["test1B"]["cor1C_cusp_sharpness"]
print(f"  Cor 1C cusp min u': indep={res_min.fun:.10f}, json={cusp_j['min_up']:.10f}, diff={abs(res_min.fun - cusp_j['min_up']):.2e}")
print(f"  Cor 1C cusp u=0.5: xp={xp_05:.10f} (json {cusp_j['xp_05']:.10f}), xm={xm_05:.10f} (json {cusp_j['xm_05']:.10f})")
print(f"  Cor 1C cusp continuity at u=1: A(1-)={A_1m:.8f} (mu_m={mu_m_1m:.2e}), A(1+)={A_1p:.8f}, json={cusp_j['A_at_1']:.8f}")

# 2d. Diagnose test4_confusion rho=3.0 anomaly (0.20348 > 0.20186!)
t4 = a3["test4_confusion"]
print(f"  Test 4 rho=3.0 anomaly check:")
print(f"    table['3.00'] min_anchored_u3 = {t4['table']['3.00']['min_anchored_u3']:.8f} at fL={t4['table']['3.00']['fL_at_min_anch']:.8f}")
print(f"    codex_extended['rho=3.0']     = {t4['codex_extended']['rho=3.0']['anchored']:.8f} at fL={t4['codex_extended']['rho=3.0']['fL']:.8f}")
print(f"    DIFF (table_min - codex)      = {t4['table']['3.00']['min_anchored_u3'] - t4['codex_extended']['rho=3.0']['anchored']:+.8f}  <-- POSITIVE! Table 'Min' EXCEEDS Codex value in same cell!")

# Inspect how round5_theorem_verify.py computes test4_confusion
py_txt = A3_PY.read_text(encoding="utf-8")
for idx, ln in enumerate(py_txt.splitlines(), 1):
    if any(k in ln for k in ["test4", "0.538113", "min_anchored", "fL_grid", "fLs =", "linspace("]) and idx > 470 and idx < 660:
        print(f"    [A3 py L{idx:03d}] {ln.strip()}")

# 2e. Check centered ThickHollowShell(x_s=1.5, delta=0.35): r_in = x_s*(1-d/2), r_out = x_s*(1+d/2)
def shell_m_kap_centered(x, xs=1.5, delta=0.35):
    rin = xs * (1.0 - 0.5 * delta)
    rout = xs * (1.0 + 0.5 * delta)
    def mcyl_sph(r, R):
        return 1.0 if r >= R else 1.0 - (1.0 - (r / R) ** 2) ** 1.5
    def kap_sph(r, R):
        return 0.0 if r >= R else 1.5 * math.sqrt(1.0 - (r / R) ** 2) / (R * R)
    V_ratio = (rin / rout) ** 3
    m = (mcyl_sph(x, rout) - V_ratio * mcyl_sph(x, rin)) / (1.0 - V_ratio)
    kap = (kap_sph(x, rout) - V_ratio * kap_sph(x, rin)) / (1.0 - V_ratio)
    return m, kap

def up_shell_c(x):
    m, kap = shell_m_kap_centered(x, 1.5, 0.35)
    return 1.0 + m / (x * x) - 2.0 * kap

rin_c = 1.5 * (1.0 - 0.5 * 0.35)
up_at_rinc = up_shell_c(rin_c)
print(f"  Cross-paper check centered ThickShell(1.5, 0.35) at r_in={rin_c:.4f}:")
print(f"    exact analytic at x=r_in  : {up_at_rinc:.10f}")
print(f"    Paper A-I (L109 / JSON)   : {a3['test2']['min_up_15_035']:.10f} (diff={abs(up_at_rinc - a3['test2']['min_up_15_035']):.2e})")
print(f"    Paper A-II (L036)         : 0.241061     (diff={abs(up_at_rinc - 0.241061):.2e} -> discrete radial grid in A2 startup audit)")


print("\n" + "=" * 78)
print("3. PAPER A-II INDEPENDENT RAW-JSON FORENSIC AUDIT")
print("=" * 78)

PROFILE_KEYS = [
    "ULENS_0826_Regime1_PhotOnly",
    "ULENS_0826_Regime2_Conditional",
    "Anubysia_Regime1_PhotOnly",
    "Anubysia_Regime2_Conditional",
    "ULENS_0323_Regime1_Secondary_ELL",
]

total_pts = 0
nest_viols = 0
pm_nest_viols = 0
missing_vecs = 0
max_A1_0323 = 0.0
max_A2_0323 = 0.0
ell_cap_viols = 0
max_p_decimals_short = 0

print("  Profile counts & raw-array nesting check:")
for pname in PROFILE_KEYS:
    pdata = a2[pname]
    pm_fs1 = pdata["chi2_pointmass_fs1"]
    pm_free = pdata["chi2_pointmass_free"]
    if pm_free > pm_fs1 + 1e-6:
        pm_nest_viols += 1
    p_cnt = 0
    for mname, mdata in pdata["models"].items():
        xis = mdata["xi_grid"]
        c1s = mdata["unblended_fs1"]["chi2"]
        cfs = mdata["free_blend"]["chi2"]
        s1s = mdata["unblended_fs1"]["full_solutions"]
        sfs = mdata["free_blend"]["full_solutions"]
        assert len(xis) == len(c1s) == len(cfs) == len(s1s) == len(sfs)
        p_cnt += len(xis)
        for i in range(len(xis)):
            if cfs[i] > c1s[i] + 1e-6:
                nest_viols += 1
            for sol in (s1s[i], sfs[i]):
                if "p" not in sol or len(sol["p"]) != 5:
                    missing_vecs += 1
                if "ULENS_0323" in pname:
                    a1 = sol.get("A1_src_pct", 0.0)
                    a2p = sol.get("A2_src_pct", 0.0)
                    max_A1_0323 = max(max_A1_0323, a1)
                    max_A2_0323 = max(max_A2_0323, a2p)
                    if a1 > 15.0001 or a2p > 15.0001:
                        ell_cap_viols += 1
    total_pts += p_cnt
    print(f"    {pname:34s}: pts={p_cnt:3d}, PM(fs1/free)=({pm_fs1:.3f}/{pm_free:.3f})")

print(f"  TOTAL grid points = {total_pts} ({2*total_pts} solutions), nested_viols = {nest_viols}, pm_nest_viols = {pm_nest_viols}, missing_vecs = {missing_vecs}")
print(f"  JSON global_nested_audit = {a2['global_nested_audit']}")
print(f"  ULENS-0323 max A1_src_pct = {max_A1_0323:.4f}%, max A2_src_pct = {max_A2_0323:.4f}%, cap_viols = {ell_cap_viols}")

# 3b. Verify 10/10 Codex Round-2 + A4 Round-5 regression table directly from raw profile arrays
reg_targets = [
    ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.3000, 104.405),
    ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.3900, 106.646),
    ("ULENS_0826_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.2200, 103.872),
    ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.3600, 72.990),
    ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.6000, 77.868),
    ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.6250, 79.541),
    ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.2150, 79.511),
    ("ULENS_0323_Regime1_Secondary_ELL", "ThickHollowShell_d0.35", "free_blend", 1.3800, 56.279),
    ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.4000, 80.500),
    ("Anubysia_Regime2_Conditional", "ThinHollowShell_d0.05", "free_blend", 2.4000, 82.030),
]
print("\n  10/10 Regression Verification from Raw JSON Profiles:")
reg_pass = 0
for pname, mname, mode_k, xi_t, ref_c in reg_targets:
    mdata = a2[pname]["models"][mname]
    xis = mdata["xi_grid"]
    idx = min(range(len(xis)), key=lambda i: abs(xis[i] - xi_t))
    c_val = mdata[mode_k]["chi2"][idx]
    ok = (c_val <= ref_c + 0.002) and (abs(xis[idx] - xi_t) < 1e-4)
    if ok:
        reg_pass += 1
    print(f"    {pname[:14]:14s} {mname[:16]:16s} xi={xis[idx]:.4f}: v2={c_val:.3f} vs ref={ref_c:.3f} (diff={c_val-ref_c:+.3f}) {'PASS' if ok else 'FAIL'}")
print(f"  Regression score: {reg_pass} / {len(reg_targets)}")

# 3c. Verify Anubysia R1 DarkFermiBall baseline-shift subtlety (dc=6.0: fs1=1.454 vs free=1.217)
print("\n  Anubysia R1 DarkFermiBall baseline-shift check (xi in [1.35, 1.50]):")
anu_dfb = a2["Anubysia_Regime1_PhotOnly"]["models"]["DarkFermiBall_fw1o3"]
pm1 = a2["Anubysia_Regime1_PhotOnly"]["chi2_pointmass_fs1"]
pmf = a2["Anubysia_Regime1_PhotOnly"]["chi2_pointmass_free"]
for i, xi in enumerate(anu_dfb["xi_grid"]):
    if 1.35 <= xi <= 1.50:
        c1 = anu_dfb["unblended_fs1"]["chi2"][i]
        cf = anu_dfb["free_blend"]["chi2"][i]
        print(f"    xi={xi:.4f}: chi2_fs1={c1:.3f} (dPM={c1-pm1:+.2f}), chi2_free={cf:.3f} (dPM={cf-pmf:+.2f}), free<=fs1? {cf<=c1+1e-6}")

# 3d. Audit ALL 14 x 100 Candidate-Radius FC Calibration arrays
print("\n  14 x 100 Candidate-Radius FC Raw-Array Audit:")
fc_root = a2["candidate_radius_calibration"]
fc_cnt = 0
zero_c95_cnt = 0
r2_prior_ok = 0
r2_cnt = 0
fc_sample_len_ok = True
max_dq95 = 0.0
max_dcov = 0.0
for reg_key, group in fc_root.items():
    for item_key, rec in group.items():
        fc_cnt += 1
        arr = np.array(rec["T_FC_samples"], dtype=float)
        if len(arr) != 100:
            fc_sample_len_ok = False
        q95_re = float(np.percentile(arr, 95))
        cov_re = float(np.mean(arr <= 3.84145882))
        z0_re = float(np.mean(arr < 1e-3))
        if rec["T_FC_q95"] <= 0.0:
            zero_c95_cnt += 1
        if "Regime2" in reg_key:
            r2_cnt += 1
            if rec.get("prior_resampled_per_mc", False):
                r2_prior_ok += 1
        dq95 = abs(q95_re - rec["T_FC_q95"])
        dcov = abs(cov_re - rec["T_FC_cov_at_3p841"])
        max_dq95 = max(max_dq95, dq95)
        max_dcov = max(max_dcov, dcov)
        etype = rec.get("exclusion_type", "N/A")
        print(f"    {reg_key:23s} | {item_key:31s}: N={len(arr)} z0={z0_re*100:3.0f}% q95={rec['T_FC_q95']:5.2f} (d={dq95:.4f}) cov={cov_re*100:3.0f}% obs={rec['real_data_T_FC']:6.2f} [{etype}]")
print(f"  FC Summary: count={fc_cnt}, len==100 all? {fc_sample_len_ok}, zero_c95_rows={zero_c95_cnt}/{fc_cnt}, R2_prior_resampled={r2_prior_ok}/{r2_cnt}, max_dq95={max_dq95:.4f}, max_dcov={max_dcov:.4f}")

# 3e. Startup QCQP A4, Anubysia bit-64 & unclipped-94 check
print("\n  Startup Unit Tests, Bit-64 & Unclipped-94 Summary:")
print(f"    qcqp_counterexample_A4 : {a2['startup_unit_tests']['qcqp_counterexample_A4']}")
print(f"    anubysia_bit64_hygiene : {a2['anubysia_bit64_hygiene']}")
u94 = a2["anubysia_unclipped94_sensitivity"]
print(f"    unclipped94            : n={u94['n_transits']}, floor={u94['sig_floor_pct']}%, PM=({u94['chi2_PM_fs1']}/{u94['chi2_PM_free']}), n_checks={len(u94['checks'])}")


print("\n" + "=" * 78)
print("4. EXHAUSTIVE BANNED-WORD & TONE SCAN (CODEX §2.1)")
print("=" * 78)
PATTERNS = [
    ("bulletproof", r"\bbulletproof\b"),
    ("referee-proof", r"\breferee[- ]proof\b"),
    ("ironclad", r"\bironclad\b"),
    ("irrefutable", r"\birrefutable\b"),
    ("global_first", r"\bglobal\s+first\b|\bworld[- ]first\b"),
    ("game-over", r"\bgame[- ]over\b"),
    ("checkmate", r"\bcheckmate\b"),
    ("slam_dunk", r"\bslam[- ]dunk\b"),
    ("earth-shattering", r"\bearth[- ]shattering\b"),
    ("proven_beyond", r"\bproven\s+beyond\b"),
    ("zero-counterexample", r"\bzero[- ]counterexample\b"),
    ("permanently", r"\bpermanently\b"),
    ("complete/completely", r"\bcomplete(?:ly)?\b"),
    ("immune", r"\bimmune\b"),
    ("kill/kills", r"\bkills?\b"),
    ("5sigma", r"5\s*σ|5\\sigma"),
    ("unconditional", r"\bunconditional(?:ly)?\b"),
]

for label, path in [("Paper A-I (round5_identifiability_theorem.md)", A3_MD), ("Paper A-II (round5_global_dr4_report.md)", A2_MD)]:
    print(f"\n  --- {label} ---")
    lines = path.read_text(encoding="utf-8").splitlines()
    hits = 0
    for idx, ln in enumerate(lines, 1):
        for pname, pat in PATTERNS:
            if re.search(pat, ln, re.I):
                hits += 1
                snip = ln.strip()
                if len(snip) > 130:
                    m = re.search(pat, snip, re.I)
                    s0 = max(0, m.start() - 45)
                    s1 = min(len(snip), m.end() + 65)
                    snip = ("..." if s0 > 0 else "") + snip[s0:s1] + ("..." if s1 < len(snip) else "")
                print(f"    L{idx:03d} [{pname:19s}]: {snip}")
    print(f"  Total flagged hits in {path.name}: {hits}")
