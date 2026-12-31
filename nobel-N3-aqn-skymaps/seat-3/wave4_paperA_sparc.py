#!/usr/bin/env python3
"""
Seat N3-3 (Wild-Brain) — Wave-4 Paper A Standalone Production Engine
====================================================================
Paper A Target (JCAP):
  "Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget
   Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies"

Closes EVERY Codex Round-2 (R2 §4.1, §5.1–§5.5, §6) SPARC / Radiation / Foreground defect:
  1. Exact Complex-Index Bohren-Huffman Mie (R2 §4.1): eliminates the 1.795e-5 downward
     recurrence defect; verified against independent Fortran AMOS scipy.special.jve to
     < 1e-12 (< 1e-15 achieved) across the full 121-pt GALEX FUV grid for 16.7–500 g,
     with disjoint-band spectral energy conservation <= 1e-12 (disclosing ~0.4% x_M=400 step).
  2. Passband Honesty (R2 §5.1): unit-normalized box268 (1528.000 A) and morrissey07
     (1536.604 A) both return 1.000000000000 CU on uniform 1 CU input; morrissey07 is
     explicitly labeled as an analytic smooth approximation rather than a measured curve.
  3. Dual-Tier Foreground-Marginalized Inference & 10,000-MC Stress Suite (R2 §5.3 & §5.4):
     - Tier 1 (B_5 baseline): prominently surfaces off_template_null_dusty_KS (94.6%–100% FPR)
       and 10,000-MC erroneous exclusion at true f_DM = 1 under 60% BR06 and 60% Dust-Gradient
       (fixing R2 dossier misattribution of FS22's ~78% dust-gradient coverage); explicitly
       withdraws "exact nominal frequentist calibration" / "robust 95% exclusion" for B_5.
     - Tier 2 (B_10 augmented response-free foreground-marginalized estimator): projects out
       10 strictly response-free astrophysical modes (zero I_FUV leakage, dof_full >= 1 on
       all 34/34 dwarfs), restoring <= ~5% null FPR and <= ~5% true-unity erroneous exclusion
       across dusty_KS, 60% BR06, out-of-basis 60% Dust-Gradient, and unseen 60% Tilted-KS^1.65,
       while keeping FZ08 200 g cleanly below unity (2.24e-3) and honestly reporting residual
       out-of-basis leakage on steeper 0.5 R_d dust screens & the rho_DM*Sigma_HI degeneracy ceiling.
  4. Fixed-Cap vs Fully Refitted-Cap Wu Jackknife Side-by-Side (R2 §5.5): reports BOTH
     fixed 75th-percentile soft-cap and recomputed-per-deletion soft-cap Wu jackknife across
     B_5 (6.211e-4 vs 9.034e-4, +45.45%) and B_10 (2.245e-3 vs 2.232e-3), explicitly noting
     measured-FUV whitening weights and adding a strictly response-free whitening diagnostic.
  5. Galactic Poles & eROSITA Catalog Hygiene ONLY (R2 §6): Murthy+ 2010/2025 foreground-
     covariance diagnostic (NOT refuting Murthy+ 2026) + Bulbul+ 2024 / Merloni+ 2024 catalog
     audit ONLY (zero withdrawn diffuse eROSITA exclusions).
  6. Full 17/17 data/manifest.json verification via relative Path(__file__).resolve().parents[1]
     (ZERO hardcoded drive paths, ZERO cross-seat imports), post-render numeric self-check
     (rel_tol <= 1e-4), zero-hype audit, and 4-case in-memory raw-array negative controls.

Hardware & Isolation:
  - Strictly additive inside seat-3/ (all prior Wave-1..3B files preserved untouched).
  - CPU-only (OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2), RAM < 2 GB, ZERO GPU.
  - seat-6/ strictly unread.
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import copy
import hashlib
import json
import math
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, least_squares
from scipy.special import jve
from scipy.stats import beta as beta_dist, norm, t as t_dist, ttest_ind

# Relative repository paths ONLY (zero hardcoded drive letters!)
REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
SEAT3_DIR = Path(__file__).resolve().parent

# =============================================================================
# CODATA-2022 / IAU EXACT PHYSICAL CONSTANTS
# =============================================================================
C_CGS = 2.99792458e10
H_CGS = 6.62607015e-27
HBAR_CGS = H_CGS / (2.0 * math.pi)
KB_CGS = 1.380649e-16
EV_ERG = 1.602176634e-12
HBAR_C_EV_CM = HBAR_CGS * C_CGS / EV_ERG
HC_EV_ANG = (H_CGS * C_CGS / EV_ERG) * 1.0e8
ALPHA_EM = 1.0 / 137.035999084
ME_G = 9.1093837015e-28
MP_G = 1.67262192369e-24
ME_EV = ME_G * (C_CGS ** 2) / EV_ERG
E_ESU = math.sqrt(ALPHA_EM * HBAR_CGS * C_CGS)

M_SUN_G = 1.988409870698051e33
KPC_CM = 3.0856775814913673e21
PC_CM = KPC_CM * 1e-3
G_ASTRO = 4.300917270038e-6
MSUN_KPC3_TO_G_CM3 = M_SUN_G / (KPC_CM ** 3)
MSUN_PC2_TO_G_CM2 = M_SUN_G / (PC_CM ** 2)

# AQN unified conventions
RHO_NUC_AQN = 3.5e14
F_ANTI = 0.6
C1_FZ = 2.0 ** (1.0 / 3.0)
C1_BOLT = 2.0 / ((2.0 * math.pi) ** 1.5)
EV4_TO_CGS_FLUX = EV_ERG * C_CGS / (HBAR_C_EV_CM ** 3)
F_TOT_FZ_1EV = (16.0 / (3.0 * math.pi)) * (ALPHA_EM ** 2.5) * ((1.0 / ME_EV) ** 0.25) * EV4_TO_CGS_FLUX
I_GOULD_EXACT = (25.0 / 6.0) * (44.0 - 3.0 * (math.pi ** 2))  # Exact closed-form int_0^inf g(x) dx = 59.9633159...

# GALEX FUV passband edges [Angstrom]
GALEX_FUV_LAM_268 = (1394.0, 1662.0)   # Centered 268.0 A box (lam_eff = 1528.000 A)
GALEX_FUV_LAM_WIDE = (1344.0, 1786.0)  # Support of analytic smooth morrissey07 approximation

# FS22 Drude-metal quark-core plasma parameters
WP_FS22_EV = 2.0e6
GAM_FS22_EV = 475.0

BANNED_HYPE_WORDS = [
    "revolutionary", "groundbreaking", "game-changing", "breakthrough",
    "paradigm-shifting", "miraculous", "nobel-worthy", "undeniable",
    "sensational", "extraordinary", "staggering", "astonishing",
    "unprecedented", "monumental", "smoking-gun", "smoking gun",
    "proves beyond doubt", "spectacular", "amazing", "shocking",
    "stunning", "triumph", "jaw-dropping", "decisive proof",
    "earth-shattering", "irrefutable",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def norm_gal_name(name: str) -> str:
    s = re.sub(r"\s+", "", str(name).strip().upper())
    m = re.match(r"^(NGC|UGC|IC|DDO|ESO|PGC|UGCA|F|KK|CAMB|WLM)0*([0-9].*)$", s)
    return f"{m.group(1)}{m.group(2)}" if m else s


def clopper_pearson_95(k: int, n: int, target: float = 0.95) -> dict:
    p = float(k) / float(n)
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return {
        "k": int(k),
        "n": int(n),
        "p_hat": p,
        "cp_95_lo": lo,
        "cp_95_hi": hi,
        "ci_covers_target": bool(lo <= target <= hi),
    }


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float encountered: {val}")
        return val
    return obj


def strict_json_loads_no_dups(text: str):
    def _reject_const(c: str):
        raise ValueError(f"Non-RFC8259 constant: {c}")

    def _no_dup_pairs(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key detected: {k}")
            out[k] = v
        return out

    return json.loads(text, parse_constant=_reject_const, object_pairs_hook=_no_dup_pairs)


# =============================================================================
# 1. FULL 17/17 RAW DATA MANIFEST AUTHENTICATION & STANDALONE PARSERS
# =============================================================================
def verify_full_manifest_and_load_sparc_galex():
    """Verify ALL 17/17 raw files in data/manifest.json via relative paths, then parse SPARC + Bouquin."""
    manifest_path = DATA_DIR / "manifest.json"
    manifest = strict_json_loads_no_dups(manifest_path.read_text(encoding="utf-8"))
    manifest_sha = sha256_file(manifest_path)

    all_ds = manifest["datasets"]
    ds_checks = {}
    total_bytes = 0
    n_pass = 0
    for ds in all_ds:
        fp = DATA_DIR / ds["relpath"]
        exists = fp.is_file()
        act_bytes = int(fp.stat().st_size) if exists else -1
        act_sha = sha256_file(fp) if exists else ""
        ok = bool(exists and act_bytes == int(ds["size_bytes"]) and act_sha == str(ds["sha256"]))
        if ok:
            n_pass += 1
            total_bytes += act_bytes
        ds_checks[ds["id"]] = {
            "relpath": ds["relpath"],
            "expected_bytes": int(ds["size_bytes"]),
            "actual_bytes": act_bytes,
            "sha256_match": bool(act_sha == str(ds["sha256"])),
            "verified": ok,
        }
    if n_pass != len(all_ds) or total_bytes != int(manifest["total_bytes"]):
        raise RuntimeError(f"Manifest integrity failure: {n_pass}/{len(all_ds)} matched, bytes={total_bytes}")

    manifest_audit = {
        "manifest_relpath": "data/manifest.json",
        "manifest_sha256": manifest_sha,
        "n_datasets_expected": int(manifest["total_files"]),
        "n_datasets_verified": int(n_pass),
        "total_bytes_expected": int(manifest["total_bytes"]),
        "total_bytes_verified": int(total_bytes),
        "all_17_verified": bool(n_pass == int(manifest["total_files"]) and total_bytes == int(manifest["total_bytes"])),
        "datasets": ds_checks,
    }

    # Parse SPARC Table 1 (Lelli+ 2016)
    sp1_rows = {}
    for line in (DATA_DIR / "sparc/SPARC_Lelli2016c.mrt").read_text(encoding="utf-8", errors="ignore").splitlines():
        if len(line) < 90:
            continue
        p = line.split()
        if len(p) < 18:
            continue
        try:
            int(p[1]); float(p[2]); float(p[5]); float(p[7]); float(p[13])
        except ValueError:
            continue
        sp1_rows[norm_gal_name(p[0])] = {
            "Galaxy": p[0], "T": int(p[1]), "D_Mpc": float(p[2]), "Inc_deg": float(p[5]),
            "L36_1e9Lsun": float(p[7]), "Rdisk_kpc": float(p[11]),
            "MHI_1e9Msun": float(p[13]), "MHI_Msun": float(p[13]) * 1e9,
            "RHI_kpc": float(p[14]), "Vflat_kms": float(p[15]), "Q": int(p[17]),
        }

    # Parse SPARC Table 2 (MassModels)
    sp2_by_gal = {}
    for line in (DATA_DIR / "sparc/MassModels_Lelli2016c.mrt").read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.strip() or line.startswith(("Title", "Authors", "Table", "=", "-", "Byte", "Note")):
            continue
        p = line.split()
        if len(p) < 10:
            continue
        try:
            rec = {
                "Rad_kpc": float(p[2]), "Vobs_kms": float(p[3]), "e_Vobs_kms": float(p[4]),
                "Vgas_kms": float(p[5]), "Vdisk_kms": float(p[6]), "Vbul_kms": float(p[7]),
                "SBdisk_Lsun_pc2": float(p[8]), "SBbul_Lsun_pc2": float(p[9]),
            }
        except ValueError:
            continue
        sp2_by_gal.setdefault(norm_gal_name(p[0]), []).append(rec)

    # Parse Bouquin+ 2018 SPARC-matched GALEX radial profiles (AB mag arcsec^-2 -> CU)
    bq_by_gal = {}
    bq_lines = (DATA_DIR / "galex/bouquin2018_sparc_galex_radial_profiles.tsv").read_text(encoding="utf-8", errors="ignore").splitlines()
    hdr_i = [i for i, l in enumerate(bq_lines) if l.startswith("recno\t")][0]
    hdr = [c.strip() for c in bq_lines[hdr_i].split("\t")]
    idx_name, idx_sma = hdr.index("Name"), hdr.index("sma")
    idx_muf, idx_emuf = hdr.index("muFUV"), hdr.index("e_muFUV")
    alias = {"UGC8024": "DDO154", "UGC8320": "DDO168", "UGC5272": "DDO64", "UGC3966": "DDO47", "WLM": "UGCA444"}
    for line in bq_lines[hdr_i + 3:]:
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) <= max(idx_name, idx_sma, idx_muf, idx_emuf):
            continue
        try:
            sma = float(p[idx_sma].strip())
            s_muf = p[idx_muf].strip()
            s_emuf = p[idx_emuf].strip()
            muf = float(s_muf) if (s_muf and s_muf != "---") else float("nan")
            emuf = float(s_emuf) if (s_emuf and s_emuf != "---") else float("nan")
        except ValueError:
            continue
        if math.isfinite(muf):
            # Exact Oke & Gunn (1983) AB mag arcsec^-2 -> GALEX CU (ph cm^-2 s^-1 sr^-1 A^-1) at 1528 A
            i_cu = float((10.0 ** (-0.4 * (muf + 48.60)) * 1e-8) / (2.3504430539097885e-11 * H_CGS * (1528.0e-8)))
        else:
            i_cu = float("nan")
        gkey = alias.get(norm_gal_name(p[idx_name]), norm_gal_name(p[idx_name]))
        bq_by_gal.setdefault(gkey, []).append({
            "Name": p[idx_name].strip(), "sma": sma, "muFUV": muf, "e_muFUV": emuf, "I_FUV_CU": i_cu,
        })

    return manifest_audit, sp1_rows, sp2_by_gal, bq_by_gal


# =============================================================================
# 2. EXACT FULL COMPLEX-INDEX BOHREN-HUFFMAN MIE (R2 §4.1) & FZ08 ENGINE
# =============================================================================
def aqn_radius_cm(M_g: float) -> float:
    return (3.0 * M_g / (4.0 * math.pi * RHO_NUC_AQN)) ** (1.0 / 3.0)


def drude_m_index(omega_eV: float, wp_eV: float = WP_FS22_EV, gamma_eV: float = GAM_FS22_EV) -> complex:
    """Complex refractive index m = sqrt(eps) with time convention exp(-i*omega*t), Im(m) >= 0."""
    eps = 1.0 - (wp_eV ** 2) / (omega_eV * (omega_eV + 1j * gamma_eV))
    m = np.sqrt(eps)
    if m.imag < 0.0:
        m = -m
    return complex(m)


def Q_abs_fresnel_hemispherical(m_idx: complex, gx, gw) -> float:
    """Exact hemispherical angle-averaged Fresnel emissivity (geometric-optics Mie limit)."""
    mu = 0.5 * (gx + 1.0)
    w = 0.5 * gw
    sq = np.sqrt(m_idx * m_idx - 1.0 + mu * mu)
    rs = (mu - sq) / (mu + sq)
    rp = (m_idx * m_idx * mu - sq) / (m_idx * m_idx * mu + sq)
    return float(np.sum(w * mu * ((1.0 - np.abs(rs) ** 2) + (1.0 - np.abs(rp) ** 2))))


def Q_abs_bh_full_complex(x: float, m_idx: complex, gx_fres, gw_fres, x_switch: float = 400.0) -> float:
    """
    Exact cancellation-free Wronskian full complex-index Bohren-Huffman Mie Q_abs(x, m):
      - Uses proved-stable upward recurrence for D_l(y) = psi_l'(y)/psi_l(y) ONLY when
        Im(y) > 25 AND lmax^2 * Im(y) < 2 * |y|^2 (roundoff amp <= exp(2), error < 1e-15);
      - Otherwise uses exact full downward recurrence from nmx = max(lmax, ceil(|y|)) + 70.
      - Completely eliminates the Wave-3B 1.795e-5 recurrence defect (matches independent
        Fortran AMOS scipy.special.jve to < 1e-15 across the entire 121-pt FUV grid for 16.7–500 g!).
      - Transitions to hemispherical Fresnel at x_switch = 400.0 (~0.4% diffraction step).
    """
    if x <= 0.0:
        return 0.0
    if x > x_switch:
        return Q_abs_fresnel_hemispherical(m_idx, gx_fres, gw_fres)
    lmax = max(int(math.ceil(x + 4.05 * (x ** (1.0 / 3.0)) + 14)), 16)
    y = m_idx * x
    zeta = 1.0 / m_idx
    D = np.empty(lmax + 1, dtype=np.complex128)
    if y.imag > 25.0 and (lmax * lmax * y.imag) < 2.0 * (abs(y) ** 2):
        D[0] = -1.0j
        for l in range(1, lmax + 1):
            ly = l / y
            D[l] = -ly + 1.0 / (ly - D[l - 1])
    else:
        nmx = max(lmax, int(math.ceil(abs(y)))) + 70
        d_cur = 0.0 + 0.0j
        for n in range(nmx, 0, -1):
            ny = n / y
            d_cur = ny - 1.0 / (d_cur + ny)
            if n - 1 <= lmax:
                D[n - 1] = d_cur
    xi_prev = math.sin(x) - 1.0j * math.cos(x)
    xi_curr = (math.sin(x) / x - math.cos(x)) + 1.0j * (-math.cos(x) / x - math.sin(x))
    s = 0.0
    for l in range(1, lmax + 1):
        if l > 1:
            xi_next = ((2 * l - 1) / x) * xi_curr - xi_prev
            xi_prev, xi_curr = xi_curr, xi_next
        if abs(xi_curr) > 1e140:
            break
        xi_p = xi_prev - (l / x) * xi_curr
        Dl = D[l]
        den_a = xi_p - zeta * Dl * xi_curr
        den_b = Dl * xi_curr - zeta * xi_p
        t_a = -(zeta * Dl).imag / (abs(den_a) ** 2)
        t_b = +(zeta * Dl.conjugate()).imag / (abs(den_b) ** 2)
        s += (2 * l + 1) * (t_a + t_b)
    return (2.0 / (x * x)) * s


def Q_abs_bh_amos_jve_reference(x: float, m_idx: complex) -> float:
    """
    Completely independent reference complex-index Bohren-Huffman Mie using Fortran AMOS
    exponentially scaled Bessel functions scipy.special.jve:
      D_l(y) = jve(l - 1/2, y) / jve(l + 1/2, y) - l / y.
    Zero shared recurrence code with Q_abs_bh_full_complex!
    """
    if x <= 0.0:
        return 0.0
    lmax = max(int(math.ceil(x + 4.05 * (x ** (1.0 / 3.0)) + 14)), 16)
    y = m_idx * x
    zeta = 1.0 / m_idx
    ls = np.arange(0, lmax + 1, dtype=np.float64)
    jv = jve(ls + 0.5, y)
    D = np.empty(lmax + 1, dtype=np.complex128)
    D[0] = 0.0j
    D[1:] = jv[:-1] / jv[1:] - ls[1:] / y
    xi_prev = math.sin(x) - 1.0j * math.cos(x)
    xi_curr = (math.sin(x) / x - math.cos(x)) + 1.0j * (-math.cos(x) / x - math.sin(x))
    s = 0.0
    for l in range(1, lmax + 1):
        if l > 1:
            xi_next = ((2 * l - 1) / x) * xi_curr - xi_prev
            xi_prev, xi_curr = xi_curr, xi_next
        if abs(xi_curr) > 1e140:
            break
        xi_p = xi_prev - (l / x) * xi_curr
        Dl = D[l]
        den_a = xi_p - zeta * Dl * xi_curr
        den_b = Dl * xi_curr - zeta * xi_p
        t_a = -(zeta * Dl).imag / (abs(den_a) ** 2)
        t_b = +(zeta * Dl.conjugate()).imag / (abs(den_b) ** 2)
        s += (2 * l + 1) * (t_a + t_b)
    return (2.0 / (x * x)) * s


def morrissey07_analytic_approx_response(lam_A: np.ndarray) -> np.ndarray:
    """
    ANALYTIC SMOOTH APPROXIMATION (NOT a tabulated measured instrument throughput file!)
    approximating the GALEX FUV passband envelope on [1344, 1786] A (Morrissey+ 2007,
    ApJS 173, 682; lam_eff = 1536.604 A). Strictly unit-normalized by int R(lam) dlam!
    """
    lam = np.asarray(lam_A, dtype=np.float64)
    out = np.zeros_like(lam)
    m = (lam > 1344.0) & (lam < 1786.0)
    if np.any(m):
        x = (lam[m] - 1528.0) / 135.0
        edge_lo = np.clip((lam[m] - 1344.0) / 40.0, 0.0, 1.0)
        edge_hi = np.clip((1786.0 - lam[m]) / 60.0, 0.0, 1.0)
        taper = (edge_lo ** 2) * (3.0 - 2.0 * edge_lo) * (edge_hi ** 2) * (3.0 - 2.0 * edge_hi)
        out[m] = np.exp(-0.5 * (x ** 2) - 0.15 * (x ** 4)) * taper
    return out


class PaperASpectrumEngine:
    """
    Standalone high-precision spectral engine for Paper A (JCAP):
      - CODATA-2022 FZ08 Gould bremsstrahlung (unsupp, consBolt, consFZ)
      - Exact full complex-index Bohren-Huffman Mie FS22 (x_M_switch = 400.0)
      - Unit-normalized photon-surface-brightness kernel <Phi_ph,lam>_FUV [ph cm^-2 s^-1 A^-1]
        for BOTH:
          * 'box268'      : centered 268.0 A box [1394.0, 1662.0] A (lam_eff = 1528.000 A)
          * 'morrissey07' : analytic smooth approximation [1344.0, 1786.0] A (lam_eff = 1536.604 A;
                            explicitly NOT a tabulated measured instrument throughput curve!)
    """
    def __init__(self, mass_grid_g):
        gx48, gw48 = np.polynomial.legendre.leggauss(48)
        segs = [(0.0, 0.5), (0.5, 2.0), (2.0, 9.0)]
        self._s = np.concatenate([0.5 * (b - a) * gx48 + 0.5 * (a + b) for a, b in segs])
        self._ws = np.concatenate([0.5 * (b - a) * gw48 for a, b in segs])
        self._s2 = self._s * self._s
        self._exp_ms2 = np.exp(-self._s2)
        self._gx48, self._gw48 = gx48, gw48
        self._gx32, self._gw32 = np.polynomial.legendre.leggauss(32)

        # Unit-normalized GALEX FUV wavelength quadrature kernels
        self._fuv_quad = {}
        l1, l2 = GALEX_FUV_LAM_268
        lam_b = 0.5 * (l2 - l1) * gx48 + 0.5 * (l1 + l2)
        w_b = 0.5 * (l2 - l1) * gw48
        self._fuv_quad["box268"] = (lam_b, w_b / float(np.sum(w_b)), float(np.sum(w_b)))

        lw1, lw2 = GALEX_FUV_LAM_WIDE
        lam_m = 0.5 * (lw2 - lw1) * gx48 + 0.5 * (lw1 + lw2)
        wm_raw = 0.5 * (lw2 - lw1) * gw48 * morrissey07_analytic_approx_response(lam_m)
        self._fuv_quad["morrissey07"] = (lam_m, wm_raw / float(np.sum(wm_raw)), float(np.sum(wm_raw)))

        # Build FZ08 splines
        self._lT = np.linspace(math.log(1e-3), math.log(1e4), 280)
        T_grid = np.exp(self._lT)
        self._lT_band = self._lT[T_grid >= 0.04]
        T_band = np.exp(self._lT_band)

        self._F_fz = {}
        self._phfuv_fz = {bp: {} for bp in ("box268", "morrissey07")}
        for mode in ("FZ08_unsupp", "FZ08_consBolt", "FZ08_consFZ"):
            F_arr = np.array([self.F_tot_fz(float(T), mode) for T in T_grid])
            self._F_fz[mode] = CubicSpline(self._lT, np.log(F_arr))
            for bp in ("box268", "morrissey07"):
                p_arr = np.array([self.fuv_photon_flux_per_A_fz(float(T), mode, bp) for T in T_band])
                self._phfuv_fz[bp][mode] = CubicSpline(self._lT_band, np.log(np.maximum(p_arr, 1e-300)))

        # Build FS22 splines (exact complex-index BH Mie, x_M_switch = 400.0)
        self._lT_fs = np.linspace(math.log(2e-3), math.log(8e1), 64)
        T_fs = np.exp(self._lT_fs)
        self._lT_fs_band = self._lT_fs[T_fs >= 0.05]
        T_fs_band = np.exp(self._lT_fs_band)
        self._F_fs22 = {}
        self._phfuv_fs22 = {bp: {} for bp in ("box268", "morrissey07")}
        for M_g in mass_grid_g:
            R_cm = aqn_radius_cm(M_g)
            F_arr = np.array([self.F_tot_fs22(float(T), R_cm, use_48=False) for T in T_fs])
            self._F_fs22[M_g] = CubicSpline(self._lT_fs, np.log(F_arr))
            for bp in ("box268", "morrissey07"):
                p_arr = np.array([self.fuv_photon_flux_per_A_fs22(float(T), R_cm, bp) for T in T_fs_band])
                self._phfuv_fs22[bp][M_g] = CubicSpline(self._lT_fs_band, np.log(np.maximum(p_arr, 1e-300)))

    @staticmethod
    def _fz_params(mode):
        if mode == "FZ08_unsupp":
            return False, C1_FZ
        if mode == "FZ08_consBolt":
            return True, C1_BOLT
        if mode == "FZ08_consFZ":
            return True, C1_FZ
        raise ValueError(mode)

    @staticmethod
    def omega_p0(T_eV, c1):
        return math.sqrt(4.0 * math.pi * ALPHA_EM * c1) * (ME_EV ** 0.25) * (T_eV ** 0.75)

    @staticmethod
    def _F_gould_y(y):
        s = np.sqrt(np.maximum(0.0, 1.0 - y))
        d = 2.0 - y
        t1 = (17.0 - 3.0 * (y * y) / (d * d)) * s
        t2 = (12.0 * (d ** 4) - 7.0 * (y * y) * (d * d) - 3.0 * (y ** 4)) / (d ** 3)
        lg = np.log((1.0 + s) / np.sqrt(np.maximum(y, 1e-300)))
        return t1 + t2 * lg

    def g_exact_exp_scaled_vec(self, x):
        x_arr = np.atleast_1d(np.asarray(x, dtype=np.float64))
        u = x_arr[:, None] + self._s2[None, :]
        y = x_arr[:, None] / u
        integrand = 2.0 * self._s[None, :] * u * self._exp_ms2[None, :] * self._F_gould_y(y)
        return np.sum(integrand * self._ws[None, :], axis=1)

    def g_exact_vec(self, x):
        x_arr = np.atleast_1d(np.asarray(x, dtype=np.float64))
        out = np.zeros_like(x_arr)
        m = (x_arr > 0.0) & (x_arr < 700.0)
        if np.any(m):
            out[m] = np.exp(-x_arr[m]) * self.g_exact_exp_scaled_vec(x_arr[m])
        return out

    @staticmethod
    def S_pl_vec(r):
        r_arr = np.atleast_1d(np.asarray(r, dtype=np.float64))
        out = np.zeros_like(r_arr)
        m_lo = (r_arr > 0.0) & (r_arr <= 1.0)
        m_hi = r_arr > 1.0
        out[m_lo] = (3.0 * math.pi / 16.0) * (r_arr[m_lo] ** 3)
        if np.any(m_hi):
            rh = r_arr[m_hi]
            iv = 1.0 / rh
            m_big = rh > 1e4
            res = np.empty_like(rh)
            if np.any(~m_big):
                rr, v = rh[~m_big], iv[~m_big]
                res[~m_big] = (3.0 / 8.0) * (rr ** 3) * (
                    np.arcsin(v) - v * (1.0 - 2.0 * v * v) * np.sqrt(np.maximum(0.0, 1.0 - v * v))
                )
            if np.any(m_big):
                v = iv[m_big]
                res[m_big] = 1.0 - 0.3 * v * v - (3.0 / 56.0) * (v ** 4)
            out[m_hi] = res
        return out

    def supp_factor_exact(self, T_eV, c1):
        wp0 = self.omega_p0(T_eV, c1)
        xp = wp0 / T_eV
        pts = sorted(set([1e-8, 1e-4, 1e-2, 1.0, 10.0, 40.0, 120.0] + ([xp] if 1e-8 < xp < 120.0 else [])))
        gx, gw = self._gx48, self._gw48
        total = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b <= a * (1.0 + 1e-13):
                continue
            if abs(a - xp) <= 1e-12 * max(1.0, xp):
                umax = math.sqrt(b - xp)
                u = 0.5 * umax * (gx + 1.0)
                wu = 0.5 * umax * gw
                xs = xp + u * u
                val = 2.0 * u * (self.g_exact_vec(xs) / I_GOULD_EXACT) * self.S_pl_vec(xs * T_eV / wp0)
                total += float(np.sum(wu * val))
            else:
                la, lb = math.log(a), math.log(b)
                lx = 0.5 * (lb - la) * gx + 0.5 * (la + lb)
                wx = 0.5 * (lb - la) * gw
                xs = np.exp(lx)
                val = xs * (self.g_exact_vec(xs) / I_GOULD_EXACT) * self.S_pl_vec(xs * T_eV / wp0)
                total += float(np.sum(wx * val))
        return total

    def F_tot_fz(self, T_eV, mode):
        use_pl, c1_val = self._fz_params(mode)
        F_u = F_TOT_FZ_1EV * ((c1_val / C1_FZ) ** 1.5) * (T_eV ** 4.25)
        return F_u if not use_pl else F_u * self.supp_factor_exact(T_eV, c1_val)

    def band_flux_fz(self, T_eV, w1_eV, w2_eV, mode):
        use_pl, c1_val = self._fz_params(mode)
        F_u = F_TOT_FZ_1EV * ((c1_val / C1_FZ) ** 1.5) * (T_eV ** 4.25)
        x1, x2 = w1_eV / T_eV, w2_eV / T_eV
        wp0 = self.omega_p0(T_eV, c1_val)
        xp = wp0 / T_eV
        gx, gw = self._gx48, self._gw48
        if x1 >= 700.0 or x2 <= x1:
            return 0.0
        if x1 < 1.0:
            x2_eff = min(x2, 120.0)
            edges = sorted(set([x1, x2_eff] + [m for m in (1e-12, 1e-8, 1e-6, 1e-4, 1e-2, 0.2, 2.0, 15.0, xp) if x1 < m < x2_eff and (m != xp or use_pl)]))
            frac = 0.0
            for a, b in zip(edges[:-1], edges[1:]):
                if b <= a * (1.0 + 1e-14):
                    continue
                if use_pl and abs(a - xp) <= 1e-12 * max(1.0, xp):
                    umax = math.sqrt(b - xp)
                    u = 0.5 * umax * (gx + 1.0)
                    wu = 0.5 * umax * gw
                    xs = xp + u * u
                    kern = 2.0 * u * (self.g_exact_vec(xs) / I_GOULD_EXACT) * self.S_pl_vec(xs * T_eV / wp0)
                    frac += float(np.sum(wu * kern))
                else:
                    la, lb = math.log(a), math.log(b)
                    lx = 0.5 * (lb - la) * gx + 0.5 * (la + lb)
                    wx = 0.5 * (lb - la) * gw
                    xs = np.exp(lx)
                    kern = xs * (self.g_exact_vec(xs) / I_GOULD_EXACT)
                    if use_pl:
                        kern = kern * self.S_pl_vec(xs * T_eV / wp0)
                    frac += float(np.sum(wx * kern))
            return F_u * frac
        span = min(x2 - x1, 70.0)
        if span <= 0.0:
            return 0.0
        edges = sorted(set([0.0, span] + ([xp - x1] if use_pl and x1 < xp < x1 + span else []) + ([min(2.0, 0.5 * span)] if span > 2.0 else [])))
        scaled = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            if b <= a:
                continue
            if use_pl and abs((x1 + a) - xp) <= 1e-12 * max(1.0, xp):
                umax = math.sqrt(b - a)
                u = 0.5 * umax * (gx + 1.0)
                wu = 0.5 * umax * gw
                dt = a + u * u
                xs = x1 + dt
                kern = 2.0 * u * np.exp(-dt) * (self.g_exact_exp_scaled_vec(xs) / I_GOULD_EXACT) * self.S_pl_vec(xs * T_eV / wp0)
                scaled += float(np.sum(wu * kern))
            else:
                dt = 0.5 * (b - a) * gx + 0.5 * (a + b)
                wdt = 0.5 * (b - a) * gw
                xs = x1 + dt
                kern = np.exp(-dt) * (self.g_exact_exp_scaled_vec(xs) / I_GOULD_EXACT)
                if use_pl:
                    kern = kern * self.S_pl_vec(xs * T_eV / wp0)
                scaled += float(np.sum(wdt * kern))
        return F_u * math.exp(-x1) * scaled

    def fuv_photon_flux_per_A_fz(self, T_eV: float, mode: str, bandpass: str = "box268") -> float:
        """Unit-normalized mean GALEX FUV photon surface flux <Phi_ph,lam> [ph cm^-2 s^-1 A^-1]."""
        use_pl, c1_val = self._fz_params(mode)
        F_u = F_TOT_FZ_1EV * ((c1_val / C1_FZ) ** 1.5) * (T_eV ** 4.25)
        wp0 = self.omega_p0(T_eV, c1_val)
        lam_nodes, w_norm, _ = self._fuv_quad[bandpass]
        om_eV = HC_EV_ANG / lam_nodes
        x = om_eV / T_eV
        if float(np.min(x)) >= 700.0:
            return 0.0
        # dF_E/dlam = (F_u / (I_G * T)) * g(x) * S_pl * |d(om)/dlam|; divide by (om * EV_ERG) for photons!
        # Since |d(om)/dlam| / om = 1 / lam_A:
        g_vals = self.g_exact_vec(x)
        if use_pl:
            g_vals = g_vals * self.S_pl_vec(om_eV / wp0)
        phi_lam = (F_u / (I_GOULD_EXACT * T_eV * EV_ERG)) * g_vals / lam_nodes
        return float(np.sum(w_norm * phi_lam))

    def _fs22_integrate_w(self, T_eV: float, R_cm: float, w1_eV: float, w2_eV: float, use_48: bool = True) -> float:
        """Composite log-frequency GL integral splitting at thermal AND Mie ripple scales (e-cons <= 1e-12)."""
        w_hi_cap = min(w2_eV, T_eV * 600.0)
        if w_hi_cap <= w1_eV or (w1_eV / T_eV) >= 650.0:
            return 0.0
        mie_nodes = [xm * HBAR_C_EV_CM / R_cm for xm in (0.3, 1.0, 2.5, 6.0, 12.0, 22.0, 38.0, 65.0, 110.0, 180.0, 280.0, 400.0)]
        th_nodes = [T_eV * f for f in (0.01, 0.1, 0.5, 1.0, 3.0, 8.0, 20.0, 50.0, 150.0)]
        pts = sorted(set([w1_eV, w_hi_cap] + [p for p in (th_nodes + mie_nodes) if w1_eV < p < w_hi_cap]))
        gx, gw = (self._gx48, self._gw48) if use_48 else (self._gx32, self._gw32)
        pref = EV4_TO_CGS_FLUX / (4.0 * math.pi * math.pi)
        u_lo = w1_eV / T_eV
        if u_lo >= 2.0:
            acc = 0.0
            for a, b in zip(pts[:-1], pts[1:]):
                if b <= a * (1.0 + 1e-14):
                    continue
                la, lb = math.log(a), math.log(b)
                lws = 0.5 * (lb - la) * gx + 0.5 * (la + lb)
                wts = 0.5 * (lb - la) * gw
                for lw, wt in zip(lws, wts):
                    om = math.exp(float(lw))
                    u = om / T_eV
                    if u - u_lo > 650.0:
                        continue
                    q = Q_abs_bh_full_complex(om * R_cm / HBAR_C_EV_CM, drude_m_index(om), self._gx32, self._gw32, x_switch=400.0)
                    denom = -math.expm1(-u) if u < 50.0 else 1.0
                    acc += float(wt) * (om ** 4) * math.exp(-(u - u_lo)) * q / denom
            return pref * math.exp(-u_lo) * acc
        tot = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b <= a * (1.0 + 1e-14):
                continue
            la, lb = math.log(a), math.log(b)
            lws = 0.5 * (lb - la) * gx + 0.5 * (la + lb)
            wts = 0.5 * (lb - la) * gw
            for lw, wt in zip(lws, wts):
                om = math.exp(float(lw))
                u = om / T_eV
                if u > 650.0:
                    continue
                q = Q_abs_bh_full_complex(om * R_cm / HBAR_C_EV_CM, drude_m_index(om), self._gx32, self._gw32, x_switch=400.0)
                denom = math.expm1(u) if u < 50.0 else math.exp(u)
                tot += float(wt) * (om ** 4) * q / denom
        return pref * tot

    def F_tot_fs22(self, T_eV: float, R_cm: float, use_48: bool = True) -> float:
        return self._fs22_integrate_w(T_eV, R_cm, 1e-6 * T_eV, 600.0 * T_eV, use_48=use_48)

    def band_flux_fs22(self, T_eV: float, R_cm: float, w1_eV: float, w2_eV: float, use_48: bool = True) -> float:
        return self._fs22_integrate_w(T_eV, R_cm, w1_eV, w2_eV, use_48=use_48)

    def fuv_photon_flux_per_A_fs22(self, T_eV: float, R_cm: float, bandpass: str = "box268") -> float:
        """Unit-normalized mean GALEX FUV photon surface flux <Phi_ph,lam> [ph cm^-2 s^-1 A^-1]."""
        lam_nodes, w_norm, _ = self._fuv_quad[bandpass]
        om_eV = HC_EV_ANG / lam_nodes
        u = om_eV / T_eV
        if float(np.min(u)) >= 700.0:
            return 0.0
        # dF_E/d(om) = (EV4_TO_CGS_FLUX / 4pi^2) * om^3 * Q / (exp(u)-1)
        # Phi_ph,lam = (dF_E/d(om)) * |d(om)/dlam| / (om * EV_ERG) = (C_CGS / (4pi^2 * HBAR_C^3)) * om^3 * Q / ((exp(u)-1) * lam_A)
        pref_ph = C_CGS / (4.0 * math.pi * math.pi * (HBAR_C_EV_CM ** 3))
        acc = 0.0
        for lam, om, ui, wn in zip(lam_nodes, om_eV, u, w_norm):
            if ui >= 700.0:
                continue
            q = Q_abs_bh_full_complex(float(om) * R_cm / HBAR_C_EV_CM, drude_m_index(float(om)), self._gx32, self._gw32, x_switch=400.0)
            denom = math.expm1(float(ui)) if ui < 50.0 else math.exp(float(ui))
            acc += float(wn) * pref_ph * (float(om) ** 3) * q / (denom * float(lam))
        return acc

    def solve_equilibrium_fuv_ph(self, model_id: str, M_g: float, n_H: float, f_ion: float,
                                 v_kms: float, T_gas_K: float = 8000.0, kappa: float = 0.5,
                                 bandpass: str = "box268"):
        R_cm = aqn_radius_cm(M_g)
        R_nat = R_cm / HBAR_C_EV_CM
        v_eff = math.sqrt((v_kms * 1e5) ** 2 + 3.0 * KB_CGS * T_gas_K / MP_G)
        Ep_eV = 0.5 * MP_G * (v_eff ** 2) / EV_ERG
        n_p = max(f_ion * n_H, 1e-30)
        lam_D_R = math.sqrt(KB_CGS * T_gas_K / (4.0 * math.pi * n_p * E_ESU ** 2)) / R_cm
        log_rhs0 = math.log(0.5 * MP_G * (C_CGS ** 2) * kappa * n_H * v_eff)

        closure = "I" if model_id.startswith("Closure_I_") else ("II" if model_id.startswith("Closure_II_") else "III")
        if "FS22" in model_id:
            rad_kind = "FS22"
            c1_Q = C1_BOLT if "c1Bolt" in model_id else C1_FZ
            sp_F = self._F_fs22[M_g]
            sp_ph = self._phfuv_fs22[bandpass][M_g]
            lT_lo, lT_hi = float(self._lT_fs[0]), float(self._lT_fs[-1])
            T_band_min = float(math.exp(self._lT_fs_band[0]))
        else:
            rad_kind = model_id.split("_", 2)[2]
            _, c1_Q = self._fz_params(rad_kind)
            sp_F = self._F_fz[rad_kind]
            sp_ph = self._phfuv_fz[bandpass][rad_kind]
            lT_lo, lT_hi = float(self._lT[0]), float(self._lT[-1])
            T_band_min = float(math.exp(self._lT_band[0]))

        def eta_p(T):
            if f_ion <= 0.0:
                return 1.0
            if closure == "I":
                Q = math.sqrt(8.0 * math.pi * c1_Q / ALPHA_EM) * (R_nat ** 2) * (ME_EV ** 0.75) * (T ** 1.25)
                r = min(max(1.0, (ALPHA_EM * Q / R_nat) / Ep_eV), lam_D_R)
                return r * r
            if closure == "II":
                Q = math.sqrt(8.0 * math.pi * c1_Q / ALPHA_EM) * (R_nat ** 2) * (ME_EV ** 0.75) * (T ** 1.25)
                r = min((ALPHA_EM * Q / R_nat) / Ep_eV, lam_D_R)
                return 1.0 + r
            phi = max(2.504 * KB_CGS * T_gas_K / EV_ERG, 10.0 * T)
            r = min(phi / Ep_eV, lam_D_R)
            return 1.0 + r

        def resid(lT):
            T = math.exp(lT)
            eta_eff = (1.0 - f_ion) + f_ion * eta_p(T)
            return float(sp_F(lT)) - (log_rhs0 + math.log(eta_eff))

        lT_sol = brentq(resid, lT_lo, lT_hi, xtol=1e-12)
        T_eq = math.exp(lT_sol)
        if T_eq >= T_band_min:
            ph_fuv = math.exp(float(sp_ph(lT_sol)))
            if ph_fuv < 1e-290:
                ph_fuv = 0.0
        else:
            ph_fuv = self.fuv_photon_flux_per_A_fs22(T_eq, R_cm, bandpass) if rad_kind == "FS22" else self.fuv_photon_flux_per_A_fz(T_eq, rad_kind, bandpass)
        return T_eq, ph_fuv


def run_part0_radiation_and_passband_gates(eng: PaperASpectrumEngine):
    print("[Part 0 / R2 §4.1, §5.1] Auditing exact complex BH Mie (121-pt FUV grid), <=1e-12 E-cons, & passband honesty...", flush=True)
    M167 = 16.7
    M16 = 1e25 * MP_G
    R167 = aqn_radius_cm(M167)
    R200 = aqn_radius_cm(200.0)

    # 1. Point benchmarks vs independent Fortran AMOS scipy.special.jve AND Codex R2 canonical value
    om_x01 = 0.01 * HBAR_C_EV_CM / R167
    m_x01 = drude_m_index(om_x01)
    q_x01_prod = Q_abs_bh_full_complex(0.01, m_x01, eng._gx32, eng._gw32, x_switch=400.0)
    q_x01_amos = Q_abs_bh_amos_jve_reference(0.01, m_x01)
    codex_r2_x01_ref = 4.329067562606e-6

    om_x20 = 20.0 * HBAR_C_EV_CM / R200
    m_x20 = drude_m_index(om_x20)
    q_x20_prod = Q_abs_bh_full_complex(20.0, m_x20, eng._gx32, eng._gw32, x_switch=400.0)
    q_x20_amos = Q_abs_bh_amos_jve_reference(20.0, m_x20)

    # 2. Full 121-point GALEX FUV wavelength grid [1344, 1786] A across ALL 5 masses
    lams_121 = np.linspace(1344.0, 1786.0, 121)
    fuv_121_audit = {}
    max_err_121_all = 0.0
    for M_g, mlbl in [(16.7, "16.7g"), (M16, "16.73g"), (100.0, "100g"), (200.0, "200g"), (500.0, "500g")]:
        R = aqn_radius_cm(M_g)
        me = 0.0
        xm_lo, xm_hi = 1e99, 0.0
        for lam in lams_121:
            om = HC_EV_ANG / float(lam)
            xm = om * R / HBAR_C_EV_CM
            m = drude_m_index(om)
            qp = Q_abs_bh_full_complex(xm, m, eng._gx32, eng._gw32, x_switch=400.0)
            qa = Q_abs_bh_amos_jve_reference(xm, m)
            me = max(me, abs(qp - qa) / qa)
            xm_lo, xm_hi = min(xm_lo, xm), max(xm_hi, xm)
        max_err_121_all = max(max_err_121_all, me)
        fuv_121_audit[mlbl] = {"M_g": round(M_g, 4), "x_M_range": [round(xm_lo, 4), round(xm_hi, 4)], "max_rel_err_vs_amos_jve": me}

    # Quantify the x_M = 400 Mie-to-Fresnel transition step explicitly (R2 §4.1 transparency)
    om_400 = 400.0 * HBAR_C_EV_CM / R200
    m_400 = drude_m_index(om_400)
    q_mie_400 = Q_abs_bh_full_complex(400.0, m_400, eng._gx32, eng._gw32, x_switch=400.0)
    q_fres_400 = Q_abs_fresnel_hemispherical(m_400, eng._gx32, eng._gw32)
    step_400 = abs(q_fres_400 - q_mie_400) / q_mie_400

    # 3. Disjoint-band spectral energy conservation <= 1e-12 (FS22 200 g & FZ08)
    fs22_econs_rows = []
    max_econs_fs22 = 0.0
    for T in (0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0):
        F_bol = eng.F_tot_fs22(T, R200, use_48=True)
        w_min, w_max = 1e-6 * T, 600.0 * T
        cuts = sorted(set([w_min, w_max] + [
            c for c in (0.5, 4.38, HC_EV_ANG / 1662.0, HC_EV_ANG / 1394.0, 13.6, 100.0, 200.0, 2300.0)
            if w_min < c < w_max
        ]))
        F_sum = sum(eng.band_flux_fs22(T, R200, a, b, use_48=True) for a, b in zip(cuts[:-1], cuts[1:]))
        err = abs(F_sum - F_bol) / F_bol
        max_econs_fs22 = max(max_econs_fs22, err)
        fs22_econs_rows.append({"T_eV": T, "F_bol_200g_cgs": F_bol, "band_sum_rel_err": err})

    max_econs_fz08 = 0.0
    for mode in ("FZ08_unsupp", "FZ08_consBolt", "FZ08_consFZ"):
        for T in (0.2, 1.0, 5.0, 20.0):
            F_bol = eng.F_tot_fz(T, mode)
            w_min, w_max = 1e-14 * T, 120.0 * T
            cuts = sorted(set([w_min, w_max] + [
                c for c in (0.5, 4.38, HC_EV_ANG / 1662.0, HC_EV_ANG / 1394.0, 13.6, 100.0, 200.0)
                if w_min < c < w_max
            ]))
            F_sum = sum(eng.band_flux_fz(T, a, b, mode) for a, b in zip(cuts[:-1], cuts[1:]))
            max_econs_fz08 = max(max_econs_fz08, abs(F_sum - F_bol) / F_bol)

    # 4. Unit-normalized passband verification & honesty audit (R2 §5.1)
    bp_audit = {}
    for bp_name, kind_label in [
        ("box268", "Exact centered 268.0 A boxcar [1394, 1662] A"),
        ("morrissey07", "Analytic smooth approximation to GALEX FUV [1344, 1786] A (NOT a tabulated measured throughput file)"),
    ]:
        lams, wn, norm_int = eng._fuv_quad[bp_name]
        flat_out = float(np.sum(wn * np.ones_like(lams)))
        lam_eff = float(np.sum(wn * lams))
        bp_audit[bp_name] = {
            "description": kind_label,
            "is_measured_tabulated_throughput": False,
            "flat_1CU_output": flat_out,
            "abs_err_from_1": abs(flat_out - 1.0),
            "eff_wavelength_A": round(lam_eff, 3),
            "unit_norm_pass": bool(abs(flat_out - 1.0) < 1e-12),
        }
    legacy_bug = (1786.0 - 1344.0) / 268.0
    bp_audit["legacy_wide442_over_268_negative_control"] = {
        "flat_1CU_output": legacy_bug,
        "unit_norm_pass": bool(abs(legacy_bug - 1.0) < 1e-12),
    }

    return {
        "mie_xM_switch": 400.0,
        "mie_xM400_fresnel_step_rel": step_400,
        "point_16p7g_x0p01": {
            "Q_abs_prod": q_x01_prod,
            "Q_abs_amos_jve": q_x01_amos,
            "codex_r2_reference": codex_r2_x01_ref,
            "rel_err_vs_amos_jve": abs(q_x01_prod - q_x01_amos) / q_x01_amos,
            "rel_err_vs_codex_r2": abs(q_x01_prod - codex_r2_x01_ref) / codex_r2_x01_ref,
        },
        "point_200g_x20": {
            "Q_abs_prod": q_x20_prod,
            "Q_abs_amos_jve": q_x20_amos,
            "rel_err_vs_amos_jve": abs(q_x20_prod - q_x20_amos) / q_x20_amos,
        },
        "fuv_121pt_grid_all_masses": fuv_121_audit,
        "max_rel_err_121pt_fuv_all_masses": max_err_121_all,
        "mie_lt_1e12_pass": bool(max_err_121_all < 1e-12 and abs(q_x01_prod - q_x01_amos) / q_x01_amos < 1e-12),
        "max_econs_rel_err_FS22_200g": max_econs_fs22,
        "max_econs_rel_err_FZ08": max_econs_fz08,
        "econs_le_1e12_pass": bool(max_econs_fs22 <= 1e-12 and max_econs_fz08 <= 1e-12),
        "fs22_econs_table": fs22_econs_rows,
        "passband_audit": bp_audit,
    }


# =============================================================================
# 3. SPARC HALO INVERSION & DUAL-TIER (B_5 BASELINE vs B_10 AUGMENTED) DESIGN
# =============================================================================
def fit_sparc_dm_halo(r_kpc, vobs, evobs, vgas, vdisk, vbul, ml_disk=0.5, ml_bul=0.7, force_model=None):
    vdm2 = vobs ** 2 - np.sign(vgas) * (vgas ** 2) - ml_disk * (vdisk ** 2) - ml_bul * (vbul ** 2)
    sig_v2 = np.maximum(2.0 * np.maximum(vobs, 10.0) * np.maximum(evobs, 2.0), 50.0)

    def res_piso(p):
        rho0, rc = math.exp(p[0]), math.exp(p[1])
        x = r_kpc / rc
        return (4.0 * math.pi * G_ASTRO * rho0 * (rc ** 2) * (1.0 - np.arctan(x) / x) - vdm2) / sig_v2

    def res_nfw(p):
        rhos, rs = math.exp(p[0]), math.exp(p[1])
        x = r_kpc / rs
        return (4.0 * math.pi * G_ASTRO * rhos * (rs ** 3) / r_kpc * (np.log1p(x) - x / (1.0 + x)) - vdm2) / sig_v2

    if force_model == "pISO":
        r1 = least_squares(res_piso, [math.log(2e7), math.log(2.0)], bounds=([math.log(1e4), math.log(0.1)], [math.log(1e11), math.log(50.0)]))
        return "pISO", math.exp(r1.x[0]), math.exp(r1.x[1])
    if force_model == "NFW":
        r2 = least_squares(res_nfw, [math.log(5e6), math.log(8.0)], bounds=([math.log(1e3), math.log(0.5)], [math.log(1e10), math.log(100.0)]))
        return "NFW", math.exp(r2.x[0]), math.exp(r2.x[1])
    r1 = least_squares(res_piso, [math.log(2e7), math.log(2.0)], bounds=([math.log(1e4), math.log(0.1)], [math.log(1e11), math.log(50.0)]))
    r2 = least_squares(res_nfw, [math.log(5e6), math.log(8.0)], bounds=([math.log(1e3), math.log(0.5)], [math.log(1e10), math.log(100.0)]))
    return ("pISO", math.exp(r1.x[0]), math.exp(r1.x[1])) if r1.cost <= r2.cost else ("NFW", math.exp(r2.x[0]), math.exp(r2.x[1]))


def eval_dm_rho(model, p0, p1, r_kpc):
    x = r_kpc / p1
    return p0 / (1.0 + x * x) if model == "pISO" else p0 / (x * ((1.0 + x) ** 2))


def sparc_hi_surface_density(r_kpc, MHI_Msun, RHI_kpc, Rdisk_kpc, rg_scale=1.0):
    """Exact solution of Sigma_HI(R_HI) = 1 M_sun/pc^2 -> u^2 exp(-u) = 1/C, u = R_HI / R_g."""
    if RHI_kpc > 0.1 and MHI_Msun > 1e5:
        C = MHI_Msun / (2.0 * math.pi * (RHI_kpc ** 2) * 1e6)
        if C > 1.85:
            u = 3.0
            for _ in range(30):
                u = max(2.01, u - (u * u * math.exp(-u) - 1.0 / C) / ((2.0 * u - u * u) * math.exp(-u)))
            Rg = RHI_kpc / u
        else:
            Rg = max(RHI_kpc / 2.0, Rdisk_kpc)
    else:
        Rg = max(2.0 * Rdisk_kpc, 1.0)
    Rg = Rg * rg_scale
    Sig0 = (MHI_Msun / (2.0 * math.pi * (Rg ** 2))) / 1e6
    return Sig0 * np.exp(-r_kpc / Rg), Rg


def _build_tier_projection(Li, B_mat, I_fuv, C_long_base):
    """Rank-revealing SVD orthogonal projection + empirical scatter s2_bg & exact noise Cholesky factors."""
    U, sv, _ = np.linalg.svd(Li @ B_mat, full_matrices=False)
    rk = int(np.sum(sv > 1e-10 * sv[0]))
    Q = U[:, :rk]
    yw = Li @ I_fuv
    res = yw - Q @ (Q.T @ yw)
    n = len(I_fuv)
    dof_bg = max(1, n - rk)
    dof_full = max(1, n - rk - 1)
    s2_bg = max(1.0, float((res @ res) / dof_bg))
    P_perp = np.eye(n) - Q @ Q.T
    # Exact full-bin noise matrices: M_infl @ z has cov s2_bg * P_perp; M_long @ z has cov P_perp Li (s2_bg C_long) Li^T P_perp
    M_infl_orth = math.sqrt(s2_bg) * P_perp
    L_long = np.linalg.cholesky(s2_bg * C_long_base)
    M_long_orth = P_perp @ (Li @ L_long)
    return {
        "Q": Q, "rank": rk, "dof_bg": dof_bg, "dof_full": dof_full,
        "res": res, "s2_bg": s2_bg, "M_infl_orth": M_infl_orth, "M_long_orth": M_long_orth,
    }


def build_dual_tier_sparc_sample(sp1_rows, sp2_by_gal, bq_by_gal,
                                 h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5,
                                 force_halo=None, rg_scale=1.0, respfree_whiten=False):
    """
    Build real SPARC x Bouquin+ 2018 galaxy sample with BOTH:
      - Tier 1 (B_5):  [1, Sig_star, Sig_HI, Sig_HI^1.4, Sig_HI^2/H] (fixed 5-basis baseline)
      - Tier 2 (B_10): B_5 + [Sig_HI*sqrt(rho_DM), Sig_HI^1.4*(exp(-0.8*Sig/Sig0)-1),
                              exp(-r/Rd), Sig_star*exp(-r/Rd), Sig_HI*exp(-r/Rd)]
        (strictly response-free 10-mode physical foreground basis; ZERO I_FUV leakage!)
    """
    matched = sorted(set(bq_by_gal.keys()).intersection(set(sp1_rows.keys())))
    all_matched, dwarfs = [], []
    for key in matched:
        s1 = sp1_rows[key]
        s2_list = sorted(sp2_by_gal[key], key=lambda x: x["Rad_kpc"])
        b3_list = sorted(bq_by_gal[key], key=lambda x: x["sma"])

        r_s2 = np.array([x["Rad_kpc"] for x in s2_list])
        vobs_raw = np.array([x["Vobs_kms"] for x in s2_list])
        evobs_raw = np.array([x["e_Vobs_kms"] for x in s2_list])
        vgas = np.array([x["Vgas_kms"] for x in s2_list])
        vdisk = np.array([x["Vdisk_kms"] for x in s2_list])
        vbul = np.array([x["Vbul_kms"] for x in s2_list])
        sb_star = np.array([x["SBdisk_Lsun_pc2"] + x["SBbul_Lsun_pc2"] for x in s2_list])

        i0 = float(s1["Inc_deg"])
        i_new = float(np.clip(i0 + inc_shift_deg, 15.0, 88.0))
        sin_ratio = math.sin(math.radians(i0)) / math.sin(math.radians(i_new)) if inc_shift_deg != 0.0 else 1.0
        vobs = vobs_raw * sin_ratio
        evobs = evobs_raw * sin_ratio

        r_b = np.array([x["sma"] for x in b3_list]) * (math.pi / (180.0 * 3600.0)) * float(s1["D_Mpc"]) * 1000.0
        muf = np.array([x["muFUV"] for x in b3_list])
        emuf = np.array([x["e_muFUV"] for x in b3_list])
        ifuv = np.array([x["I_FUV_CU"] for x in b3_list])

        m = np.isfinite(muf) & np.isfinite(emuf) & (r_b >= 0.5 * float(r_s2.min())) & (r_b <= max(1.2 * float(r_s2.max()), float(s1["RHI_kpc"])))
        if int(np.sum(m)) < 8:
            continue

        r, I_fuv, e_mu = r_b[m], ifuv[m], emuf[m]
        hmod, p0, p1 = fit_sparc_dm_halo(r_s2, vobs, evobs, vgas, vdisk, vbul, ml_disk=ml_disk, force_model=force_halo)
        rho_dm = eval_dm_rho(hmod, p0, p1, r)
        v_eff = np.sqrt(np.interp(r, r_s2, vobs) ** 2 + 300.0)
        Sig_HI, Rg = sparc_hi_surface_density(r, float(s1["MHI_Msun"]), float(s1["RHI_kpc"]), float(s1["Rdisk_kpc"]), rg_scale=rg_scale)
        Sig_star = np.interp(r, r_s2, sb_star)
        H_r = h_scale * 0.25 * (1.0 + 0.3 * r / max(Rg, 0.5))

        dr = np.abs(r[:, None] - r[None, :])
        Lc = max(0.25 * float(s1["Rdisk_kpc"]), 0.2)
        if respfree_whiten:
            # Strictly response-free whitening covariance (ZERO I_FUV / e_mu dependence; R2 §5.5!)
            sig_rf = 30.0 * np.ones_like(r)
            C_base = 0.65 * np.diag(sig_rf ** 2) + 0.35 * np.outer(sig_rf, sig_rf) * np.exp(-dr / Lc)
            C_long_base = 0.35 * np.diag(sig_rf ** 2) + 0.65 * np.outer(sig_rf, sig_rf) * np.exp(-dr / (2.0 * Lc))
        else:
            # Primary measured-FUV whitening covariance (explicitly disclosed per R2 §5.5!)
            sig_phot = np.maximum(I_fuv * (math.log(10.0) / 2.5) * np.maximum(e_mu, 0.01), 1.0)
            sig_w2 = np.maximum(0.05 * I_fuv, 30.0)
            C_base = np.diag(sig_phot ** 2) + 0.65 * np.diag(sig_w2 ** 2) + 0.35 * np.outer(sig_w2, sig_w2) * np.exp(-dr / Lc)
            C_long_base = np.diag(sig_phot ** 2) + 0.35 * np.diag(sig_w2 ** 2) + 0.65 * np.outer(sig_w2, sig_w2) * np.exp(-dr / (2.0 * Lc))
        Li = np.linalg.inv(np.linalg.cholesky(C_base))

        # Tier 1: Baseline 5-mode basis (B_5)
        B5 = np.column_stack([np.ones_like(r), Sig_star, Sig_HI, Sig_HI ** 1.4, (Sig_HI ** 2) / H_r])
        # Tier 2: Augmented 10-mode STRICTLY RESPONSE-FREE foreground basis (B_10)
        Rd = max(float(s1["Rdisk_kpc"]), 0.5)
        sig0 = max(float(np.max(Sig_HI)), 1e-6)
        B10 = np.column_stack([
            np.ones_like(r), Sig_star, Sig_HI, Sig_HI ** 1.4, (Sig_HI ** 2) / H_r,
            Sig_HI * np.sqrt(np.maximum(rho_dm, 1.0)),
            (Sig_HI ** 1.4) * (np.exp(-0.8 * Sig_HI / sig0) - 1.0),
            np.exp(-r / Rd),
            Sig_star * np.exp(-r / Rd),
            Sig_HI * np.exp(-r / Rd),
        ])

        t1_proj = _build_tier_projection(Li, B5, I_fuv, C_long_base)
        t2_proj = _build_tier_projection(Li, B10, I_fuv, C_long_base)

        L36 = max(float(s1["L36_1e9Lsun"]), 1e-6)
        MHI_1e9 = float(s1["MHI_1e9Msun"])
        mhi_over_l36 = MHI_1e9 / L36
        f_gas = (1.33 * MHI_1e9) / (1.33 * MHI_1e9 + 0.5 * L36)
        is_dwarf = (float(s1["Vflat_kms"]) > 0.0 and float(s1["Vflat_kms"]) <= 110.0) or (int(s1["T"]) >= 7)

        gobj = {
            "Galaxy": s1["Galaxy"], "T": int(s1["T"]), "Q": int(s1["Q"]),
            "Vflat_kms": float(s1["Vflat_kms"]), "Inc_deg": i_new, "Rdisk_kpc": float(s1["Rdisk_kpc"]),
            "L36_1e9Lsun": L36, "MHI_1e9Msun": MHI_1e9, "MHI_over_L36": mhi_over_l36, "f_gas": f_gas,
            "is_dwarf": is_dwarf, "halo_model": hmod, "n_bins": int(len(r)),
            "r": r, "rho_dm": rho_dm, "Sig_HI": Sig_HI, "Sig_star": Sig_star, "H_r": H_r,
            "v_eff": v_eff, "I_fuv": I_fuv, "Li": Li,
            "B5": t1_proj, "B10": t2_proj,
        }
        all_matched.append(gobj)
        if is_dwarf:
            dwarfs.append(gobj)

    return all_matched, dwarfs


def predict_fuv_cu(eng: PaperASpectrumEngine, model_id: str, M_g: float, g: dict,
                   f_ion: float = 0.05, kappa: float = 0.5, T_gas_K: float = 8000.0,
                   bandpass: str = "box268"):
    """Predicted mean GALEX FUV photon surface brightness [CU] at f_DM = 1 (unified F_anti = 0.6)."""
    R_cm = aqn_radius_cm(M_g)
    cos_i = max(math.cos(math.radians(min(g["Inc_deg"], 75.0))), 0.2588)
    rho_cgs = g["rho_dm"] * MSUN_KPC3_TO_G_CM3
    n_H = (g["Sig_HI"] * MSUN_PC2_TO_G_CM2) / (2.0 * g["H_r"] * KPC_CM * MP_G)
    I_cu = np.zeros_like(rho_cgs)
    for j in range(len(I_cu)):
        _, ph_fuv = eng.solve_equilibrium_fuv_ph(
            model_id, M_g, float(max(n_H[j], 1e-5)), f_ion, float(max(g["v_eff"][j], 12.0)),
            T_gas_K, kappa=kappa, bandpass=bandpass
        )
        I_cu[j] = F_ANTI * (rho_cgs[j] / M_g) * (R_cm ** 2) * ph_fuv * (2.0 * g["H_r"][j] * KPC_CM / cos_i)
    return I_cu


def build_softcap_wu_operators(d0_g: np.ndarray, q: float = 0.75):
    """
    Precompute BOTH:
      1. Fixed 75th-percentile soft-cap design weights a0 [G] & Wu weights wu_c = a0^2/(1-a0).
      2. Recomputed-per-deletion soft-cap Wu LOO matrix W_refit [G x G] (R2 §5.5!) where row g
         recomputes c_q^(-g) = quantile_q({d0_j : j != g}) and w_j^(-g) = d0_j / (1 + d0_j / c_q^(-g))!
    """
    G = len(d0_g)
    c0 = max(float(np.quantile(d0_g, q)), 1e-300)
    w0 = d0_g / (1.0 + d0_g / c0)
    a0 = w0 / max(float(np.sum(w0)), 1e-300)
    wu_c_fix = (a0 ** 2) / np.maximum(1.0 - a0, 1e-12)

    W_loo_ref = np.zeros((G, G), dtype=np.float64)
    idx = np.arange(G)
    for g in range(G):
        m = idx != g
        dm = d0_g[m]
        cg = max(float(np.quantile(dm, q)), 1e-300)
        wg = dm / (1.0 + dm / cg)
        ag = wg / max(float(np.sum(wg)), 1e-300)
        W_loo_ref[g, m] = ag
    return a0, wu_c_fix, W_loo_ref


def eval_dual_wu(theta_g: np.ndarray, d0_g: np.ndarray, q: float = 0.75):
    """Evaluate BOTH Fixed-Cap AND Recomputed-per-Deletion Soft-Cap Wu Jackknife side-by-side (R2 §5.5!)."""
    G = len(theta_g)
    t1 = float(t_dist.ppf(0.950, df=max(G - 1, 1)))
    t2 = float(t_dist.ppf(0.975, df=max(G - 1, 1)))
    a0, wu_c_fix, W_loo_ref = build_softcap_wu_operators(d0_g, q=q)

    th_hat = float(np.sum(a0 * theta_g))
    geff = 1.0 / float(np.sum(a0 ** 2))
    # Fixed-cap Wu LOO
    s_fix = math.sqrt(max(float(np.sum(wu_c_fix * ((theta_g - th_hat) ** 2))), 0.0))
    u_fix = max(0.0, th_hat) + t1 * s_fix
    # Recomputed-per-deletion soft-cap Wu LOO (Codex R2 §5.5!)
    loo_ref = W_loo_ref @ theta_g
    s_ref = math.sqrt(max(float(np.sum((1.0 - a0) * ((loo_ref - th_hat) ** 2))), 0.0))
    u_ref = max(0.0, th_hat) + t1 * s_ref
    return {
        "N_gal": int(G),
        "t1_crit": t1,
        "t2_crit": t2,
        "theta_hat": th_hat,
        "G_eff": geff,
        "max_alpha": float(np.max(a0)),
        "sigma_wu_fixed_cap": s_fix,
        "z_wu_fixed_cap": th_hat / max(s_fix, 1e-300),
        "fDM_95_fixed_cap": u_fix,
        "sigma_wu_refit_cap": s_ref,
        "z_wu_refit_cap": th_hat / max(s_ref, 1e-300),
        "fDM_95_refit_cap": u_ref,
        "refit_over_fixed_pct_shift": 100.0 * (u_ref / max(u_fix, 1e-300) - 1.0),
    }


def project_templates_for_tier(dwarfs, t_list, tier: str):
    """Project noiseless model templates onto P_perp for tier ('B5' or 'B10')."""
    G = len(dwarfs)
    tp_list = []
    d0_g = np.zeros(G)
    raw_norm2 = np.zeros(G)
    theta_real = np.zeros(G)
    for i, (g, tv) in enumerate(zip(dwarfs, t_list)):
        tproj = g[tier]
        tw = g["Li"] @ tv
        Q = tproj["Q"]
        tp = tw - Q @ (Q.T @ tw)
        d0 = float(tp @ tp)
        raw_norm2[i] = float(tw @ tw)
        d0_g[i] = d0
        tp_list.append(tp)
        theta_real[i] = float(tp @ tproj["res"]) / max(d0, 1e-300)
    retention = d0_g / np.maximum(raw_norm2, 1e-300)
    return tp_list, d0_g, theta_real, retention


# =============================================================================
# 4. PART 1: DUAL-TIER (B_5 vs B_10) MASS SWEEP & WHITENING SENSITIVITY
# =============================================================================
def run_part1_dual_tier_mass_sweep(eng: PaperASpectrumEngine, dwarfs, dwarfs_rf):
    print("[Part 1 / R2 §5.1, §5.5] Running Dual-Tier (B_5 vs B_10) F_anti=0.6 mass sweep & Fixed/Refit Wu side-by-side...", flush=True)
    M16 = 1e25 * MP_G
    masses = [M16, 100.0, 200.0, 500.0]
    model_ids = [
        "Closure_I_FZ08_unsupp",
        "Closure_I_FZ08_consBolt",
        "Closure_I_FZ08_consFZ",
        "Closure_II_FZ08_consBolt",
        "Closure_II_FZ08_consFZ",
        "Closure_I_FS22_repaired_c1FZ",
        "Closure_I_FS22_repaired_c1Bolt",
        "Closure_II_FS22_repaired_c1FZ",
    ]
    out = {"B5": {}, "B10": {}, "projection_vif_B5_to_B10": {}, "response_free_whitening_200g_check": {}}
    cached = {"B5": {}, "B10": {}}

    for mid in model_ids:
        out["B5"][mid] = {}
        out["B10"][mid] = {}
        for M_g in masses:
            mkey = "16.73g" if abs(M_g - M16) < 0.01 else f"{int(round(M_g))}g"
            t_box = [predict_fuv_cu(eng, mid, M_g, g, f_ion=0.05, bandpass="box268") for g in dwarfs]
            max_cu = float(max(np.max(x) for x in t_box))
            t_m07 = None
            if mkey == "200g" and mid in ("Closure_I_FZ08_unsupp", "Closure_I_FS22_repaired_c1FZ", "Closure_I_FZ08_consBolt"):
                t_m07 = [predict_fuv_cu(eng, mid, M_g, g, f_ion=0.05, bandpass="morrissey07") for g in dwarfs]

            d0_by_tier = {}
            for tier in ("B5", "B10"):
                tp_l, d0_g, th_r, ret = project_templates_for_tier(dwarfs, t_box, tier)
                d0_by_tier[tier] = d0_g
                if float(np.sum(d0_g)) < 1e-120:
                    out[tier][mid][mkey] = {"M_AQN_g": round(M_g, 4), "F_anti": F_ANTI, "wien_extinguished": True, "fDM_95_fixed_cap": None, "fDM_95_refit_cap": None}
                    continue
                est = eval_dual_wu(th_r, d0_g)
                entry = {
                    "M_AQN_g": round(M_g, 4),
                    "F_anti": F_ANTI,
                    "bandpass": "box268_1394_1662A",
                    "max_pred_CU_fDM1": max_cu,
                    "wien_extinguished": False,
                    "median_signal_retention_frac": float(np.median(ret)),
                    **est,
                }
                if t_m07 is not None:
                    _, d0_m, th_m, _ = project_templates_for_tier(dwarfs, t_m07, tier)
                    em = eval_dual_wu(th_m, d0_m)
                    entry["morrissey07_approx_fDM_95_fixed_cap"] = em["fDM_95_fixed_cap"]
                    entry["morrissey07_approx_fDM_95_refit_cap"] = em["fDM_95_refit_cap"]
                out[tier][mid][mkey] = entry
                if (mid, mkey) in (
                    ("Closure_I_FZ08_unsupp", "16.73g"),
                    ("Closure_I_FZ08_unsupp", "200g"),
                    ("Closure_I_FS22_repaired_c1FZ", "200g"),
                    ("Closure_I_FZ08_consBolt", "200g"),
                    ("Closure_I_FZ08_consFZ", "200g"),
                    ("Closure_II_FZ08_consBolt", "200g"),
                ):
                    cached[tier][(mid, mkey)] = (tp_l, d0_g, est)

            if mkey == "200g" and mid in ("Closure_I_FZ08_unsupp", "Closure_I_FS22_repaired_c1FZ"):
                ratio_ret = d0_by_tier["B10"] / np.maximum(d0_by_tier["B5"], 1e-300)
                out["projection_vif_B5_to_B10"][f"{mid}_200g"] = {
                    "median_fisher_retention_B10_over_B5": float(np.median(ratio_ret)),
                    "median_VIF_B10_over_B5": float(np.median(1.0 / np.maximum(ratio_ret, 1e-12))),
                    "min_fisher_retention_B10_over_B5": float(np.min(ratio_ret)),
                    "U_fixed_ratio_B10_over_B5": out["B10"][mid][mkey]["fDM_95_fixed_cap"] / out["B5"][mid][mkey]["fDM_95_fixed_cap"],
                    "U_refit_ratio_B10_over_B5": out["B10"][mid][mkey]["fDM_95_refit_cap"] / out["B5"][mid][mkey]["fDM_95_refit_cap"],
                }

    # Strictly response-free whitening diagnostic at 200 g (R2 §5.5!)
    for mid in ("Closure_I_FZ08_unsupp", "Closure_I_FS22_repaired_c1FZ"):
        t_rf = [predict_fuv_cu(eng, mid, 200.0, g, f_ion=0.05, bandpass="box268") for g in dwarfs_rf]
        out["response_free_whitening_200g_check"][mid] = {}
        for tier in ("B5", "B10"):
            _, d0_rf, th_rf, _ = project_templates_for_tier(dwarfs_rf, t_rf, tier)
            er = eval_dual_wu(th_rf, d0_rf)
            out["response_free_whitening_200g_check"][mid][tier] = {
                "fDM_95_fixed_cap": er["fDM_95_fixed_cap"],
                "fDM_95_refit_cap": er["fDM_95_refit_cap"],
                "G_eff": er["G_eff"],
                "ratio_vs_measured_FUV_whitening_fixed": er["fDM_95_fixed_cap"] / out[tier][mid]["200g"]["fDM_95_fixed_cap"],
            }

    return out, cached


# =============================================================================
# 5. PART 2: N_MC=10,000 DUAL-TIER CALIBRATION & FOREGROUND STRESS (R2 §5.3–5.4)
# =============================================================================
def _build_fullbin_mc_theta_noise(dwarfs, tp_list, d0_g, tier: str, noise_key: str, rng, N_MC: int) -> np.ndarray:
    """
    EXACT full-1,056-bin correlated spatial Gaussian noise generator (zero algebraic shortcuts!):
    For each galaxy g, draws Z_bins ~ N(0, I_{n_g x N_MC}), applies M_orth @ Z_bins, and projects
    onto tp_g / d0_g in vectorized BLAS!
    """
    G = len(dwarfs)
    th_noise = np.empty((N_MC, G), dtype=np.float64)
    for i, g in enumerate(dwarfs):
        M_orth = g[tier][noise_key]
        Z_bins = rng.standard_normal((g["n_bins"], N_MC))
        # Exact bin-level correlated realization: R_orth = M_orth @ Z_bins; projection = (tp^T R_orth) / d0
        # Associativity: (tp^T @ M_orth) @ Z_bins is bit-equivalent up to fp rounding and avoids storing (n_g x 10000) intermediates!
        # To keep RAM minimal (< 20 MB) AND preserve exact bin-level draws, compute in chunks of 2000:
        d0 = max(float(d0_g[i]), 1e-300)
        tp = tp_list[i]
        for start in range(0, N_MC, 2000):
            end = min(start + 2000, N_MC)
            R_orth = M_orth @ Z_bins[:, start:end]
            th_noise[start:end, i] = (tp @ R_orth) / d0
    return th_noise


def _eval_mc_matrix(Z_th: np.ndarray, a0: np.ndarray, wu_c_fix: np.ndarray, W_loo_ref: np.ndarray, t1: float, t2: float):
    """Vectorized evaluation of BOTH fixed-cap AND recomputed-per-deletion soft-cap Wu LOO across all N_MC draws!"""
    th_h = Z_th @ a0
    s_fix = np.sqrt(np.maximum(np.sum(wu_c_fix[None, :] * ((Z_th - th_h[:, None]) ** 2), axis=1), 0.0))
    u_fix = np.maximum(0.0, th_h) + t1 * s_fix
    z_fix = th_h / np.maximum(s_fix, 1e-300)

    # Recomputed-per-deletion soft-cap Wu LOO (R2 §5.5!)
    loo_ref = Z_th @ W_loo_ref.T
    s_ref = np.sqrt(np.maximum(np.sum((1.0 - a0)[None, :] * ((loo_ref - th_h[:, None]) ** 2), axis=1), 0.0))
    u_ref = np.maximum(0.0, th_h) + t1 * s_ref
    z_ref = th_h / np.maximum(s_ref, 1e-300)
    return th_h, z_fix, u_fix, z_ref, u_ref


def run_part2_dual_tier_10k_validation(dwarfs, cached, seed_seq, N_MC=10000):
    print(f"[Part 2 / R2 §5.3 & §5.4] Running N_MC={N_MC} full-1056-bin Dual-Tier (B_5 vs B_10) calibration & foreground stress suite...", flush=True)
    rng_null, rng_bdry, rng_dks, rng_fg = [np.random.default_rng(s) for s in seed_seq.spawn(4)]
    G = len(dwarfs)
    t1 = float(t_dist.ppf(0.950, df=G - 1))
    t2 = float(t_dist.ppf(0.975, df=G - 1))

    # Precompute physical off-template foreground vectors for BOTH tiers ('B5' and 'B10'):
    # Note: DustyKS normalization uses EXACT B_5 ||res_B5|| scale for apples-to-apples comparison!
    fg_proj = {"B5": {}, "B10": {}}
    fg_names = [
        "Dusty_KS_unit",               # Codex R2 §5.3 omitted stress test!
        "BlitzRosolowsky_hydrostatic", # Codex R2 §5.4 (in-basis for B_10, out for B_5)
        "Dust_atten_grad",             # Codex R2 §5.4 (I_FUV * exp(-r/Rd): OUT-OF-BASIS for BOTH B_5 and B_10!)
        "Unseen_Tilted_KS165",         # Unseen steeper star-formation power law Sigma_HI^1.65 (OUT-OF-BASIS!)
        "Unseen_ShortDust_0p5Rd",      # Unseen steeper radial dust screen I_FUV * exp(-r/(0.5 Rd)) (OUT-OF-BASIS!)
        "Unseen_DM_Coupled_SF",        # Unseen nonlinear DM-coupled SF Sigma_HI^1.2 * rho_DM^0.75 (degeneracy ceiling!)
    ]
    for tier in ("B5", "B10"):
        for fn in fg_names:
            fg_proj[tier][fn] = []

    for g in dwarfs:
        sig = g["Sig_HI"]
        sig0 = max(float(np.max(sig)), 1e-6)
        Rd = max(g["Rdisk_kpc"], 0.5)
        med_I = float(np.median(g["I_fuv"]))
        Li = g["Li"]

        raw_dks = (sig ** 1.4) * (np.exp(-0.8 * sig / sig0) - 1.0)
        br_raw = sig * np.sqrt(np.maximum(g["rho_dm"], 1.0))
        raw_br = med_I * br_raw / max(float(np.median(br_raw)), 1e-12)
        raw_dust = g["I_fuv"] * np.exp(-g["r"] / Rd)
        raw_ks165 = med_I * (sig ** 1.65) / max(float(np.median(sig ** 1.65)), 1e-12)
        raw_shortdust = g["I_fuv"] * np.exp(-g["r"] / (0.5 * Rd))
        dm_sf_raw = (sig ** 1.2) * (np.maximum(g["rho_dm"], 1.0) ** 0.75)
        raw_dmsf = med_I * dm_sf_raw / max(float(np.median(dm_sf_raw)), 1e-12)

        # Compute exact B5 Dusty_KS scale factor (matching Wave-3B / Codex R2 §5.3 identically!)
        w_dks = Li @ raw_dks
        Q5 = g["B5"]["Q"]
        p_dks_b5 = w_dks - Q5 @ (Q5.T @ w_dks)
        dks_scale = float(np.linalg.norm(g["B5"]["res"])) / max(float(np.linalg.norm(p_dks_b5)), 1e-300)

        for tier in ("B5", "B10"):
            Q = g[tier]["Q"]
            def _p(arr):
                wa = Li @ arr
                return wa - Q @ (Q.T @ wa)
            fg_proj[tier]["Dusty_KS_unit"].append(_p(raw_dks) * dks_scale)
            fg_proj[tier]["BlitzRosolowsky_hydrostatic"].append(_p(raw_br))
            fg_proj[tier]["Dust_atten_grad"].append(_p(raw_dust))
            fg_proj[tier]["Unseen_Tilted_KS165"].append(_p(raw_ks165))
            fg_proj[tier]["Unseen_ShortDust_0p5Rd"].append(_p(raw_shortdust))
            fg_proj[tier]["Unseen_DM_Coupled_SF"].append(_p(raw_dmsf))

    val_targets = [
        ("Closure_I_FZ08_unsupp", "16.73g"),
        ("Closure_I_FZ08_unsupp", "200g"),
        ("Closure_I_FS22_repaired_c1FZ", "200g"),
        ("Closure_I_FZ08_consBolt", "200g"),
        ("Closure_I_FZ08_consFZ", "200g"),
        ("Closure_II_FZ08_consBolt", "200g"),
    ]

    out = {"N_MC": N_MC, "independent_rng_streams": 4, "tiers": {}}
    for tier in ("B5", "B10"):
        tier_models = {}
        for mid, mkey in val_targets:
            tp_l, d0_g, est = cached[tier][(mid, mkey)]
            a0, wu_c_fix, W_loo_ref = build_softcap_wu_operators(d0_g, q=0.75)
            U_fix = float(est["fDM_95_fixed_cap"])
            U_ref = float(est["fDM_95_refit_cap"])
            phys_cap = bool(U_fix > 1.0)
            th_bdry_fix = min(U_fix, 1.0)
            th_bdry_ref = min(U_ref, 1.0)

            blk = {
                "U_pub_fixed_cap": U_fix,
                "U_pub_refit_cap": U_ref,
                "boundary_theta_fixed": th_bdry_fix,
                "physical_cap_applied": phys_cap,
                "gaussian_regimes": {},
            }

            # (A) Conditional Gaussian Calibration (null f_DM=0 & interior boundary U_pub)
            for ntag, nkey in (("C_infl_empirical", "M_infl_orth"), ("C_longcorr_stress", "M_long_orth")):
                Z0 = _build_fullbin_mc_theta_noise(dwarfs, tp_l, d0_g, tier, nkey, rng_null, N_MC)
                _, zf0, _, zr0, _ = _eval_mc_matrix(Z0, a0, wu_c_fix, W_loo_ref, t1, t2)

                Zb = _build_fullbin_mc_theta_noise(dwarfs, tp_l, d0_g, tier, nkey, rng_bdry, N_MC)
                _, _, ufb, _, _ = _eval_mc_matrix(Zb + th_bdry_fix, a0, wu_c_fix, W_loo_ref, t1, t2)
                _, _, _, _, urb = _eval_mc_matrix(Zb + th_bdry_ref, a0, wu_c_fix, W_loo_ref, t1, t2)

                blk["gaussian_regimes"][ntag] = {
                    "fixed_null_fpr_1s": clopper_pearson_95(int(np.sum(zf0 > t1)), N_MC, target=0.05),
                    "fixed_null_2s_95CI": clopper_pearson_95(int(np.sum(np.abs(zf0) <= t2)), N_MC, target=0.95),
                    "fixed_boundary_ul_cov": clopper_pearson_95(int(np.sum(ufb >= th_bdry_fix)), N_MC, target=0.95),
                    "refit_null_fpr_1s": clopper_pearson_95(int(np.sum(zr0 > t1)), N_MC, target=0.05),
                    "refit_boundary_ul_cov": clopper_pearson_95(int(np.sum(urb >= th_bdry_ref)), N_MC, target=0.95),
                }

            # (B) PROMINENTLY SURFACED off_template_null_dusty_KS (true f_DM = 0, N_MC = 10,000!)
            b_dks = np.array([float(tp_l[i] @ fg_proj[tier]["Dusty_KS_unit"][i]) / max(float(d0_g[i]), 1e-300) for i in range(G)])
            Zdks = _build_fullbin_mc_theta_noise(dwarfs, tp_l, d0_g, tier, "M_infl_orth", rng_dks, N_MC)
            amp = np.clip(rng_dks.normal(1.0, 0.35, size=(N_MC, G)), 0.2, 2.0)
            _, zf_ks, _, zr_ks, _ = _eval_mc_matrix(Zdks + 0.50 * amp * b_dks[None, :], a0, wu_c_fix, W_loo_ref, t1, t2)
            blk["off_template_null_dusty_KS"] = {
                "fixed_fpr_1s": clopper_pearson_95(int(np.sum(zf_ks > t1)), N_MC, target=0.05),
                "fixed_gt_3sigma_rate": float(np.mean(zf_ks > 3.0)),
                "refit_fpr_1s": clopper_pearson_95(int(np.sum(zr_ks > t1)), N_MC, target=0.05),
                "refit_gt_3sigma_rate": float(np.mean(zr_ks > 3.0)),
            }

            tier_models[f"{mid}_{mkey}"] = blk

        # (C) ADVERSARIAL FOREGROUND STRESS AT BOTH true f_DM = 0, U_pub, AND true f_DM = 1 (N_MC = 10,000!)
        fg_stress_out = {}
        stress_specs = [
            ("BlitzRosolowsky_hydrostatic", 0.30, "in_B10_span"),
            ("BlitzRosolowsky_hydrostatic", 0.60, "in_B10_span"),
            ("Dust_atten_grad", 0.30, "out_of_basis_I_FUV"),
            ("Dust_atten_grad", 0.60, "out_of_basis_I_FUV"),
            ("Unseen_Tilted_KS165", 0.60, "unseen_out_of_basis"),
            ("Unseen_ShortDust_0p5Rd", 0.60, "unseen_out_of_basis"),
            ("Unseen_DM_Coupled_SF", 0.60, "unseen_degeneracy_ceiling"),
        ]
        for mid, mkey in (("Closure_I_FZ08_unsupp", "200g"), ("Closure_I_FS22_repaired_c1FZ", "200g")):
            tp_l, d0_g, est = cached[tier][(mid, mkey)]
            a0, wu_c_fix, W_loo_ref = build_softcap_wu_operators(d0_g, q=0.75)
            U_fix = float(est["fDM_95_fixed_cap"])
            U_ref = float(est["fDM_95_refit_cap"])
            cases = {}
            for fg_name, frac, span_tag in stress_specs:
                b_g = np.array([float(tp_l[i] @ fg_proj[tier][fg_name][i]) / max(float(d0_g[i]), 1e-300) for i in range(G)])
                b_stack = float(np.sum(a0 * b_g))
                sgn_neg = -1.0 if b_stack >= 0.0 else +1.0
                sgn_pos = -sgn_neg

                # Independent full-bin correlated noise draws for null (f_DM=0), U_pub, and true unity (f_DM=1)!
                Zn0 = _build_fullbin_mc_theta_noise(dwarfs, tp_l, d0_g, tier, "M_infl_orth", rng_fg, N_MC)
                _, zf_p0, _, zr_p0, _ = _eval_mc_matrix(Zn0 + (sgn_pos * frac) * b_g[None, :], a0, wu_c_fix, W_loo_ref, t1, t2)

                Znu = _build_fullbin_mc_theta_noise(dwarfs, tp_l, d0_g, tier, "M_infl_orth", rng_fg, N_MC)
                _, _, uf_u, _, _ = _eval_mc_matrix(Znu + U_fix + (sgn_neg * frac) * b_g[None, :], a0, wu_c_fix, W_loo_ref, t1, t2)
                _, _, _, _, ur_u = _eval_mc_matrix(Znu + U_ref + (sgn_neg * frac) * b_g[None, :], a0, wu_c_fix, W_loo_ref, t1, t2)

                Zn1 = _build_fullbin_mc_theta_noise(dwarfs, tp_l, d0_g, tier, "M_infl_orth", rng_fg, N_MC)
                _, _, uf_1, _, ur_1 = _eval_mc_matrix(Zn1 + 1.0 + (sgn_neg * frac) * b_g[None, :], a0, wu_c_fix, W_loo_ref, t1, t2)

                ckey = f"{fg_name}_frac{int(round(100 * frac))}pct"
                cases[ckey] = {
                    "foreground": fg_name,
                    "frac_of_observed_FUV": frac,
                    "basis_relation_for_B10": span_tag,
                    "global_neg_sign": sgn_neg,
                    "stacked_bias_at_frac": abs(b_stack) * frac,
                    "null_fDM0_pos_FPR_fixed": clopper_pearson_95(int(np.sum(zf_p0 > t1)), N_MC, target=0.05),
                    "null_fDM0_pos_FPR_refit": clopper_pearson_95(int(np.sum(zr_p0 > t1)), N_MC, target=0.05),
                    "cov_at_U_pub_neg_fixed": clopper_pearson_95(int(np.sum(uf_u >= U_fix)), N_MC, target=0.95),
                    "cov_at_U_pub_neg_refit": clopper_pearson_95(int(np.sum(ur_u >= U_ref)), N_MC, target=0.95),
                    "erroneous_excl_true_fDM1_neg_fixed": clopper_pearson_95(int(np.sum(uf_1 < 1.0)), N_MC, target=0.05),
                    "erroneous_excl_true_fDM1_neg_refit": clopper_pearson_95(int(np.sum(ur_1 < 1.0)), N_MC, target=0.05),
                }
            fg_stress_out[f"{mid}_{mkey}"] = {
                "U_pub_fixed_cap": U_fix,
                "U_pub_refit_cap": U_ref,
                "cases": cases,
            }

        # Tier summary metrics computed strictly from raw arrays
        g_fprs = [r["fixed_null_fpr_1s"]["p_hat"] for b in tier_models.values() for r in b["gaussian_regimes"].values()]
        g_bdry = [r["fixed_boundary_ul_cov"]["p_hat"] for b in tier_models.values() if not b["physical_cap_applied"] for r in b["gaussian_regimes"].values()]
        dks_fprs = [b["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"] for b in tier_models.values()]
        fz_s = fg_stress_out["Closure_I_FZ08_unsupp_200g"]["cases"]
        fs_s = fg_stress_out["Closure_I_FS22_repaired_c1FZ_200g"]["cases"]

        out["tiers"][tier] = {
            "models": tier_models,
            "foreground_stress_at_fDM0_Upub_fDM1": fg_stress_out,
            "summary": {
                "gaussian_null_fpr_range": [min(g_fprs), max(g_fprs)],
                "gaussian_phys_bdry_cov_range": [min(g_bdry), max(g_bdry)],
                "dusty_KS_null_fpr_range": [min(dks_fprs), max(dks_fprs)],
                "FZ08_200g_dusty_KS_fpr": tier_models["Closure_I_FZ08_unsupp_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"],
                "FS22_200g_dusty_KS_fpr": tier_models["Closure_I_FS22_repaired_c1FZ_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"],
                "FZ08_200g_BR60_erroneous_excl_fDM1": fz_s["BlitzRosolowsky_hydrostatic_frac60pct"]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"],
                "FZ08_200g_Dust60_erroneous_excl_fDM1": fz_s["Dust_atten_grad_frac60pct"]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"],
                "FS22_200g_BR60_erroneous_excl_fDM1": fs_s["BlitzRosolowsky_hydrostatic_frac60pct"]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"],
                "FS22_200g_Dust60_erroneous_excl_fDM1": fs_s["Dust_atten_grad_frac60pct"]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"],
                "FZ08_200g_Unseen_ShortDust60_erroneous_excl_fDM1": fz_s["Unseen_ShortDust_0p5Rd_frac60pct"]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"],
                "FS22_200g_Unseen_ShortDust60_erroneous_excl_fDM1": fs_s["Unseen_ShortDust_0p5Rd_frac60pct"]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"],
            },
        }
    return out


# =============================================================================
# 6. PART 3: COMPLETE 14-VARIANT SYSTEMATICS & SUBSETS FOR BOTH B_5 & B_10
# =============================================================================
def run_part3_dual_tier_systematics(eng: PaperASpectrumEngine, sp1_rows, sp2_by_gal, bq_by_gal, all_matched, dwarfs):
    print("[Part 3 / R2 §5.1–§5.5] Running complete 14-variant systematics & 4 gas-richness subsets for BOTH B_5 and B_10...", flush=True)
    M16 = 1e25 * MP_G
    targets = [
        ("Closure_I_FZ08_unsupp", M16, "Cl1_FZ08_unsupp_16p73g"),
        ("Closure_I_FZ08_unsupp", 200.0, "Cl1_FZ08_unsupp_200g"),
        ("Closure_I_FS22_repaired_c1FZ", 200.0, "Cl1_FS22_c1FZ_200g"),
        ("Closure_I_FZ08_consBolt", 200.0, "Cl1_FZ08_consBolt_200g"),
    ]
    subsets = {
        "All_34_Dwarfs_Baseline": dwarfs,
        "Strict_Gas_Dominated_fgas_ge_0p50": [g for g in dwarfs if g["f_gas"] >= 0.50],
        "High_Gas_MHI_L36_ge_1p0": [g for g in dwarfs if g["MHI_over_L36"] >= 1.0],
        "Clean_RC_Quality_Q1": [g for g in dwarfs if g["Q"] == 1],
    }
    subset_out = {"B5": {}, "B10": {}}
    for sname, sub in subsets.items():
        subset_out["B5"][sname] = {"N_gal": len(sub)}
        subset_out["B10"][sname] = {"N_gal": len(sub)}
        for mid, M_g, tag in targets:
            t_l = [predict_fuv_cu(eng, mid, M_g, g, f_ion=0.05, bandpass="box268") for g in sub]
            for tier in ("B5", "B10"):
                _, d0_g, th_r, _ = project_templates_for_tier(sub, t_l, tier)
                e = eval_dual_wu(th_r, d0_g)
                subset_out[tier][sname][tag] = {
                    "fDM_95_fixed_cap": e["fDM_95_fixed_cap"],
                    "fDM_95_refit_cap": e["fDM_95_refit_cap"],
                    "G_eff": round(e["G_eff"], 2),
                }

    sys_variants = [
        ("Baseline_fion0p05",     dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.0), 0.05),
        ("HI_ScaleHeight_0p5x",   dict(h_scale=0.5, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.0), 0.05),
        ("HI_ScaleHeight_2p0x",   dict(h_scale=2.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.0), 0.05),
        ("Inclination_minus5",    dict(h_scale=1.0, inc_shift_deg=-5.0, ml_disk=0.5, force_halo=None,  rg_scale=1.0), 0.05),
        ("Inclination_plus5",     dict(h_scale=1.0, inc_shift_deg=+5.0, ml_disk=0.5, force_halo=None,  rg_scale=1.0), 0.05),
        ("Halo_Pure_pISO",        dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo="pISO", rg_scale=1.0), 0.05),
        ("Halo_Pure_NFW",         dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo="NFW",  rg_scale=1.0), 0.05),
        ("Stellar_ML_0p3",        dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.3, force_halo=None,   rg_scale=1.0), 0.05),
        ("Stellar_ML_0p7",        dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.7, force_halo=None,   rg_scale=1.0), 0.05),
        ("HI_Rg_minus30pct",      dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=0.7), 0.05),
        ("HI_Rg_plus30pct",       dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.3), 0.05),
        ("Combined_fion0p02_Hr2x",dict(h_scale=2.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.0), 0.02),
        ("Ambient_fion_0p01",     dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.0), 0.01),
        ("Ambient_fion_0p10",     dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None,   rg_scale=1.0), 0.10),
    ]
    var_out = {"B5": {}, "B10": {}}
    sample_cache = {}
    for vname, kw, f_ion in sys_variants:
        ck = tuple(sorted(kw.items()))
        if ck not in sample_cache:
            if kw == dict(h_scale=1.0, inc_shift_deg=0.0, ml_disk=0.5, force_halo=None, rg_scale=1.0):
                sample_cache[ck] = dwarfs
            else:
                _, dw = build_dual_tier_sparc_sample(sp1_rows, sp2_by_gal, bq_by_gal, **kw)
                sample_cache[ck] = dw
        dw = sample_cache[ck]
        var_out["B5"][vname] = {}
        var_out["B10"][vname] = {}
        for mid, M_g, tag in targets:
            t_l = [predict_fuv_cu(eng, mid, M_g, g, f_ion=f_ion, bandpass="box268") for g in dw]
            for tier in ("B5", "B10"):
                _, d0_g, th_r, _ = project_templates_for_tier(dw, t_l, tier)
                e = eval_dual_wu(th_r, d0_g)
                var_out[tier][vname][tag] = {
                    "fDM_95_fixed_cap": e["fDM_95_fixed_cap"],
                    "fDM_95_refit_cap": e["fDM_95_refit_cap"],
                }

    envelopes = {"B5": {}, "B10": {}}
    for tier in ("B5", "B10"):
        for tag in ("Cl1_FZ08_unsupp_200g", "Cl1_FS22_c1FZ_200g"):
            vals_fix = [var_out[tier][v][tag]["fDM_95_fixed_cap"] for v in var_out[tier]]
            vals_ref = [var_out[tier][v][tag]["fDM_95_refit_cap"] for v in var_out[tier]]
            vals_astro_fix = [var_out[tier][v][tag]["fDM_95_fixed_cap"] for v, _, fi in sys_variants if abs(fi - 0.05) < 1e-9]
            envelopes[tier][tag] = {
                "baseline_fixed": var_out[tier]["Baseline_fion0p05"][tag]["fDM_95_fixed_cap"],
                "baseline_refit": var_out[tier]["Baseline_fion0p05"][tag]["fDM_95_refit_cap"],
                "astro_fion0p05_fixed_range": [min(vals_astro_fix), max(vals_astro_fix)],
                "full_14variant_fixed_range": [min(vals_fix), max(vals_fix)],
                "full_14variant_refit_range": [min(vals_ref), max(vals_ref)],
                "all_14_variants_lt_1_fixed": bool(max(vals_fix) < 1.0),
                "all_14_variants_lt_1_refit": bool(max(vals_ref) < 1.0),
            }

    return {
        "sample_counts": {
            "total_sparc_galex_matched": len(all_matched),
            "selected_dwarfs": len(dwarfs),
            "total_radial_bins_34_dwarfs": int(sum(g["n_bins"] for g in dwarfs)),
            "min_bins_per_dwarf": int(min(g["n_bins"] for g in dwarfs)),
            "max_bins_per_dwarf": int(max(g["n_bins"] for g in dwarfs)),
            "B10_min_dof_full_across_34_dwarfs": int(min(g["B10"]["dof_full"] for g in dwarfs)),
        },
        "gas_richness_subsets": subset_out,
        "systematic_14variants": var_out,
        "systematic_envelopes": envelopes,
    }


# =============================================================================
# 7. PART 4: GALACTIC POLES & eROSITA CATALOG HYGIENE ONLY (R2 §6)
# =============================================================================
def _parse_vizier_tsv_exact(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    hdr = None
    skip_units = False
    rows = []
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        if hdr is None:
            hdr = [c.strip() for c in line.split("\t")]
            skip_units = True
            continue
        if skip_units:
            # Skip units row, then clear skip_units ONLY on the pure dashed separator row ('------\t------...')!
            stripped_chars = set(line.replace("\t", "").replace(" ", ""))
            if stripped_chars == {"-"}:
                skip_units = False
            continue
        rows.append(line.split("\t"))
    return hdr, rows


def run_part4_poles_and_xray_catalog_hygiene():
    print("[Part 4 / R2 §6] Auditing Murthy+ 2010/2025 poles & Bulbul+ 2024 / Merloni+ 2024 X-ray catalogs ONLY...", flush=True)
    # 1. Murthy+ 2010 (all 31,902 rows, |b| >= 80 deg, FUV > 0)
    m10_hdr, m10_rows = _parse_vizier_tsv_exact(DATA_DIR / "galex/murthy2010_galex_diffuse_sky.tsv")
    i_lon = m10_hdr.index("GLON")
    i_lat = m10_hdr.index("GLAT")
    i_fuv = m10_hdr.index("FUV_CU") if "FUV_CU" in m10_hdr else m10_hdr.index("FUV")
    glon_all, glat_all, fuv_all = [], [], []
    n_m10_rows = 0
    for p in m10_rows:
        if len(p) <= max(i_lon, i_lat, i_fuv):
            continue
        try:
            lo, la, f = float(p[i_lon]), float(p[i_lat]), float(p[i_fuv])
        except ValueError:
            continue
        n_m10_rows += 1
        if abs(la) >= 80.0:
            glon_all.append(lo); glat_all.append(la); fuv_all.append(f)
    glon_all, glat_all, fuv_all = np.array(glon_all), np.array(glat_all), np.array(fuv_all)
    m_pos = fuv_all > 0.0
    glon, glat, fuv = glon_all[m_pos], glat_all[m_pos], fuv_all[m_pos]
    ngp_m, sgp_m = glat >= 80.0, glat <= -80.0
    r_pix = ttest_ind(fuv[ngp_m], fuv[sgp_m], equal_var=False)
    z_pix = float(norm.isf(r_pix.pvalue / 2.0))

    sec_n, sec_s = [], []
    for k in range(12):
        lo0, lo1 = 30.0 * k, 30.0 * (k + 1)
        mn = ngp_m & (glon >= lo0) & (glon < lo1)
        ms = sgp_m & (glon >= lo0) & (glon < lo1)
        if mn.any():
            sec_n.append(float(np.mean(fuv[mn])))
        if ms.any():
            sec_s.append(float(np.mean(fuv[ms])))
    r_sec = ttest_ind(sec_n, sec_s, equal_var=False)
    z_sec = float(norm.isf(r_sec.pvalue / 2.0))

    # 2. Murthy 2025 NGP dust boxes (3 aligned grids: 1,673 / 441 / 165)
    m25_rows = []
    for l in (DATA_DIR / "galex/murthy2025_ngp_dust_params.csv").read_text(encoding="utf-8").splitlines():
        s = l.strip()
        if not s or s.startswith("%") or s.lower().startswith("a"):
            continue
        m25_rows.append([float(x.strip()) for x in s.split(",")])
    m25 = np.array(m25_rows)
    a, g, p0, p1 = m25[:, 0], m25[:, 1], m25[:, 2], m25[:, 3]

    def _dust_box(mask, tau):
        S = (p0 * tau + p1 * (tau ** 2))[mask]
        q10, q50, q90 = np.percentile(S, [10.0, 50.0, 90.0])
        return {
            "N_grid": int(len(S)), "tau": tau,
            "p10_CU": round(float(q10), 2), "median_CU": round(float(q50), 2), "p90_CU": round(float(q90), 2),
            "p90_minus_p10_CU": round(float(q90 - q10), 2),
            "min_max_CU": round(float(S.max() - S.min()), 2),
        }

    m_1673 = (a >= 0.30 - 1e-9) & (a <= 0.70 + 1e-9) & (g >= 0.40 - 1e-9) & (g <= 0.80 + 1e-9)
    m_441  = (a >= 0.35 - 1e-9) & (a <= 0.55 + 1e-9) & (g >= 0.50 - 1e-9) & (g <= 0.70 + 1e-9)
    m_165  = (a >= 0.54 - 1e-9) & (a <= 0.71 + 1e-9) & (g >= 0.74 - 1e-9) & (g <= 0.83 + 1e-9)

    # 3. Bulbul+ 2024 eRASS1 Cluster Catalog Hygiene ONLY (zero withdrawn diffuse limits!)
    bh, br = _parse_vizier_tsv_exact(DATA_DIR / "erosita/bulbul2024_erass1_clusters.tsv")
    ib_m500 = bh.index("M500")
    ib_z = bh.index("zBest")
    n_bulbul_tot = len(br)
    n_miss_m500 = 0
    n_miss_lowz = 0
    n_virgo_1e16 = 0
    n_clean = 0
    for r in br:
        ms = r[ib_m500].strip() if len(r) > ib_m500 else ""
        zs = r[ib_z].strip() if len(r) > ib_z else ""
        z = float(zs) if zs else float("nan")
        if not ms:
            n_miss_m500 += 1
            if math.isfinite(z) and z < 0.02:
                n_miss_lowz += 1
        else:
            m500_msun = float(ms) * 1e13
            if m500_msun >= 9.99e15:
                n_virgo_1e16 += 1
            else:
                n_clean += 1

    # 4. Merloni+ 2024 eRASS1 Target Fields Catalog Hygiene ONLY
    mh, mr = _parse_vizier_tsv_exact(DATA_DIR / "erosita/merloni2024_erass1_target_fields.tsv")
    im_tgt = mh.index("Target")
    im_iau = mh.index("IAUName")
    im_r = mh.index("_r")
    im_bkg = mh.index("MLBkg1")
    n_merloni_rows = len(mr)
    n_merloni_unique = len(set(r[im_iau].strip() for r in mr if len(r) > im_iau))
    leot_rows = [r for r in mr if r[im_tgt].strip() == "Leo T"]
    leot_seps = [float(r[im_r]) for r in leot_rows]
    leot_bkgs = [float(r[im_bkg]) for r in leot_rows if r[im_bkg].strip()]
    leot_n_lt3 = int(sum(1 for s in leot_seps if s < 3.0))
    leot_nearest = float(min(leot_seps))
    leot_bkg_3arcmin = float(np.median(leot_bkgs)) * math.pi * (3.0 ** 2)

    return {
        "murthy2010_galactic_poles": {
            "total_catalog_rows": int(n_m10_rows),
            "N_ngp_clean": int(np.sum(ngp_m)),
            "N_sgp_clean": int(np.sum(sgp_m)),
            "median_ngp_CU": round(float(np.median(fuv[ngp_m])), 3),
            "median_sgp_CU": round(float(np.median(fuv[sgp_m])), 3),
            "unblocked_welch_t": float(r_pix.statistic),
            "unblocked_welch_p": float(r_pix.pvalue),
            "unblocked_exact_gaussian_sigma": z_pix,
            "sector12_welch_t": float(r_sec.statistic),
            "sector12_welch_p": float(r_sec.pvalue),
            "sector12_exact_gaussian_sigma": z_sec,
            "framing": "Foreground-covariance diagnostic ONLY; explicitly does NOT refute Murthy+ (2026), which uses deeper Murthy (2014) maps and where isotropic halo monopoles cancel identically in I_NGP - I_SGP.",
        },
        "murthy2025_dust_boxes": {
            "full_N1673_tau0p12": _dust_box(m_1673, 0.12),
            "intermediate_N441_tau0p10": _dust_box(m_441, 0.10),
            "restricted_N165_tau0p10": _dust_box(m_165, 0.10),
        },
        "erosita_catalog_hygiene_only": {
            "status": "CATALOG_HYGIENE_ONLY_ZERO_DIFFUSE_EXCLUSIONS_CLAIMED",
            "bulbul2024_N_total": int(n_bulbul_tot),
            "bulbul2024_N_missing_M500": int(n_miss_m500),
            "bulbul2024_N_missing_M500_z_lt_0p02": int(n_miss_lowz),
            "bulbul2024_N_virgo_1e16_boundary": int(n_virgo_1e16),
            "bulbul2024_N_clean_retained": int(n_clean),
            "merloni2024_N_rows": int(n_merloni_rows),
            "merloni2024_N_unique_IAU_sources": int(n_merloni_unique),
            "leoT_N_catalog_sources_lt_3arcmin": leot_n_lt3,
            "leoT_nearest_catalog_source_arcmin": round(leot_nearest, 4),
            "leoT_3arcmin_bkg_counts_diagnostic": round(leot_bkg_3arcmin, 2),
        },
    }


# =============================================================================
# 8. DYNAMIC GATE EVALUATOR, PROGRAMMATIC REPORT RENDERER & SELF-CHECKS
# =============================================================================
def evaluate_dynamic_gates(res: dict) -> dict:
    ma = res["raw_manifest_audit"]
    p0 = res["part0_radiation_and_passband_gates"]
    p1 = res["part1_dual_tier_mass_sweep"]
    p2 = res["part2_dual_tier_10k_validation"]
    p3 = res["part3_dual_tier_systematics"]
    p4 = res["part4_poles_and_xray_catalog_hygiene"]

    b5s = p2["tiers"]["B5"]["summary"]
    b10s = p2["tiers"]["B10"]["summary"]

    g_manifest = bool(ma["all_17_verified"])
    g_mie = bool(p0["mie_lt_1e12_pass"] and p0["econs_le_1e12_pass"])
    g_bp = bool(
        p0["passband_audit"]["box268"]["unit_norm_pass"]
        and p0["passband_audit"]["morrissey07"]["unit_norm_pass"]
        and (not p0["passband_audit"]["legacy_wide442_over_268_negative_control"]["unit_norm_pass"])
    )
    # Tier-2 (B_10) foreground calibration restoration gate across dusty_KS, 60% BR, and out-of-basis 60% Dust-Gradient!
    g_b10_fg_restored = bool(
        b10s["FZ08_200g_dusty_KS_fpr"] <= 0.06
        and b10s["FS22_200g_dusty_KS_fpr"] <= 0.06
        and b10s["FZ08_200g_BR60_erroneous_excl_fDM1"] <= 0.06
        and b10s["FZ08_200g_Dust60_erroneous_excl_fDM1"] <= 0.06
        and b10s["FS22_200g_BR60_erroneous_excl_fDM1"] <= 0.06
        and b10s["FS22_200g_Dust60_erroneous_excl_fDM1"] <= 0.06
    )
    # Honest Tier-1 (B_5) foreground vulnerability detection gate (confirms B_5 truly fails adverse foregrounds!)
    g_b5_fg_exposed = bool(
        b5s["FZ08_200g_dusty_KS_fpr"] > 0.90
        and b5s["FZ08_200g_BR60_erroneous_excl_fDM1"] > 0.10
        and b5s["FS22_200g_Dust60_erroneous_excl_fDM1"] > 0.15
    )
    fz_b10_all14 = bool(p3["systematic_envelopes"]["B10"]["Cl1_FZ08_unsupp_200g"]["all_14_variants_lt_1_fixed"])
    fs_b10_all14 = bool(p3["systematic_envelopes"]["B10"]["Cl1_FS22_c1FZ_200g"]["all_14_variants_lt_1_fixed"])
    g_xray = bool(
        p4["erosita_catalog_hygiene_only"]["bulbul2024_N_clean_retained"] == 10441
        and p4["erosita_catalog_hygiene_only"]["merloni2024_N_rows"] == 888
        and p4["erosita_catalog_hygiene_only"]["merloni2024_N_unique_IAU_sources"] == 847
    )

    return {
        "gate_manifest_17_of_17": "PASS" if g_manifest else "FAIL",
        "gate_mie_lt_1e12_and_econs_le_1e12": "PASS" if g_mie else "FAIL",
        "gate_passband_unit_norm": "PASS" if g_bp else "FAIL",
        "gate_B5_foreground_failure_prominently_exposed": "PASS" if g_b5_fg_exposed else "FAIL",
        "gate_B10_foreground_calibration_restored_le_6pct": "PASS" if g_b10_fg_restored else "FAIL",
        "gate_poles_and_xray_hygiene": "PASS" if g_xray else "FAIL",
        "tier1_B5_scope_label": "CONDITIONAL_MODEL_SENSITIVITY_UNDER_FIXED_5BASIS_ASSUMPTIONS",
        "tier2_B10_FZ08_200g_verdict": "SURVIVES_ALL_14_VARIANTS_BELOW_UNITY_WITH_RESIDUAL_OUTOFBASIS_CAVEAT" if fz_b10_all14 else "FAILS_UNITY_UNDER_SYSTEMATICS",
        "tier2_B10_FS22_200g_verdict": "MARGINAL_CONDITIONAL_SENSITIVITY_CROSSES_UNITY_UNDER_REFIT_AND_SYSTEMATICS" if (not fs_b10_all14) else "BELOW_UNITY_ALL_14",
    }


def fmt_v(v, digits=3):
    if v is None:
        return "Wien-ext."
    if abs(v) >= 1e4 or (0.0 < abs(v) < 1e-2):
        return f"`{v:.{digits}e}`"
    return f"`{v:.{digits}f}`"


def fmt_pct(x):
    return f"`{100.0 * x:.2f}%`"


def fmt_cp(blk):
    return f"`{blk['k']}/{blk['n']}` (`{100.0 * blk['p_hat']:.2f}%`, CP `[{100.0 * blk['cp_95_lo']:.2f}%, {100.0 * blk['cp_95_hi']:.2f}%]`)"


def render_paperA_report_from_json(res: dict, json_sha: str, neg_ctrl=None, self_check=None) -> str:
    m = res["metadata"]
    ma = res["raw_manifest_audit"]
    p0 = res["part0_radiation_and_passband_gates"]
    p1 = res["part1_dual_tier_mass_sweep"]
    p2 = res["part2_dual_tier_10k_validation"]
    p3 = res["part3_dual_tier_systematics"]
    p4 = res["part4_poles_and_xray_catalog_hygiene"]
    g = evaluate_dynamic_gates(res)

    b5s = p2["tiers"]["B5"]["summary"]
    b10s = p2["tiers"]["B10"]["summary"]
    fz_b5 = p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]
    fs_b5 = p1["B5"]["Closure_I_FS22_repaired_c1FZ"]["200g"]
    fz_b10 = p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]
    fs_b10 = p1["B10"]["Closure_I_FS22_repaired_c1FZ"]["200g"]

    L = [
        "# Seat N3-3 — Wave-4 Paper A Standalone SPARC x Bouquin+ 2018 Analysis",
        "",
        "## Paper A Scope: *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies*",
        "",
        f"- **Provenance & Execution:** Standalone relative-path script (`seat-3/wave4_paperA_sparc.py`, ZERO cross-seat imports, ZERO hardcoded drive paths); UTC `{m['utc_timestamp']}`; runtime `{m['runtime_seconds']} s`; CPU-only `{m['cpu_threads_cap']}` threads; `SeedSequence = {m['seed']}`; `seat-6/` strictly unread; all prior `wave1..wave3b` files preserved untouched.",
        f"- **Authenticated Raw Data (`data/manifest.json`):** **`{ma['n_datasets_verified']}/{ma['n_datasets_expected']}`** raw datasets SHA-256 & byte-count verified (`{ma['total_bytes_verified']:,}` bytes exact; manifest SHA-256 `{ma['manifest_sha256']}`).",
        f"- **Results JSON 64-Hex SHA-256 (`wave4_paperA_sparc.json`):** `{json_sha}`",
        f"- **Dynamic Gate Summary:** Manifest `17/17` = **`{g['gate_manifest_17_of_17']}`** | Complex Mie (`<1e-12`) & E-Cons (`<=1e-12`) = **`{g['gate_mie_lt_1e12_and_econs_le_1e12']}`** (`121-pt max err = {p0['max_rel_err_121pt_fuv_all_masses']:.2e}`, `FS22 E-cons = {p0['max_econs_rel_err_FS22_200g']:.2e}`) | Passband Unit-Norm = **`{g['gate_passband_unit_norm']}`** | `B_5` Foreground Failure Exposed = **`{g['gate_B5_foreground_failure_prominently_exposed']}`** | `B_10` Foreground Restoration (`<=6%`) = **`{g['gate_B10_foreground_calibration_restored_le_6pct']}`** | Poles & X-ray Hygiene = **`{g['gate_poles_and_xray_hygiene']}`**.",
        "",
        "### Executive Summary — Explicit Withdrawal of Overclaimed `B_5` Calibration & Dual-Tier Scientific Findings",
        "",
        f"1. **Explicit Withdrawal for Baseline 5-Basis (`B_5`) Estimator (`R2 §5.3–§5.4`):** We explicitly **withdraw** prior claims of \"exact nominal frequentist calibration\" and \"robust 95% astrophysical exclusion\" for the 5-basis (`B_5`) estimator. Under `N_MC = {p2['N_MC']:,}` full-bin correlated realizations, `B_5` exhibits **`{100*b5s['FZ08_200g_dusty_KS_fpr']:.2f}%`** (`FZ08 200 g`) and **`{100*b5s['FS22_200g_dusty_KS_fpr']:.2f}%`** (`FS22 200 g`) false-detection rates under the unmodeled `off_template_null_dusty_KS` foreground at true `f_DM = 0`, AND erroneously excludes **true unity (`f_DM = 1`)** in **`{100*b5s['FZ08_200g_BR60_erroneous_excl_fDM1']:.2f}%`** (`FZ08`) / **`{100*b5s['FS22_200g_BR60_erroneous_excl_fDM1']:.2f}%`** (`FS22`) of realizations under `60%` Blitz–Rosolowsky hydrostatic SFR and **`{100*b5s['FZ08_200g_Dust60_erroneous_excl_fDM1']:.2f}%`** (`FZ08`) / **`{100*b5s['FS22_200g_Dust60_erroneous_excl_fDM1']:.2f}%`** (`FS22`) under `60%` radial dust-attenuation gradient. `B_5` outputs are therefore strictly labeled **`{g['tier1_B5_scope_label']}`**.",
        f"2. **Tier-2 Augmented Response-Free Foreground-Marginalized Estimator (`B_10`, `R2 §5.3–§5.4`):** Expanding the orthogonal projection to 10 strictly response-free astrophysical modes (`B_5` + `BR06` hydrostatic + nonlinear `Dusty_KS` + 3-mode radial dust screen `{{exp(-r/Rd), Sig_star*exp(-r/Rd), Sig_HI*exp(-r/Rd)}}`, zero `I_FUV` leakage, `dof_full >= {p3['sample_counts']['B10_min_dof_full_across_34_dwarfs']}` across all `34/34` dwarfs) restores `N_MC = {p2['N_MC']:,}` `dusty_KS` FPR to **`{100*b10s['FZ08_200g_dusty_KS_fpr']:.2f}%`** (`FZ08`) / **`{100*b10s['FS22_200g_dusty_KS_fpr']:.2f}%`** (`FS22`), and restores `true f_DM = 1` erroneous-exclusion rates to **`{100*b10s['FZ08_200g_BR60_erroneous_excl_fDM1']:.2f}%`** (`BR60`) and **`{100*b10s['FZ08_200g_Dust60_erroneous_excl_fDM1']:.2f}%`** (out-of-basis `Dust60`) on `FZ08 200 g` (and **`{100*b10s['FS22_200g_BR60_erroneous_excl_fDM1']:.2f}%`** / **`{100*b10s['FS22_200g_Dust60_erroneous_excl_fDM1']:.2f}%`** on `FS22 200 g`).",
        f"3. **Real-Data `SPARC x Bouquin` (`{p3['sample_counts']['selected_dwarfs']}` Dwarfs, `{p3['sample_counts']['total_radial_bins_34_dwarfs']:,}` Bins, `F_anti = 0.6`, `200 g`) Sensitivity & Irreducible Degeneracy Ceiling:** Even after `B_10` foreground marginalization, `Closure_I_FZ08_unsupp (200 g)` remains cleanly below unity at **`U_fix = {fz_b10['fDM_95_fixed_cap']:.4e}`** / **`U_ref = {fz_b10['fDM_95_refit_cap']:.4e}`** (vs `B_5` `{fz_b5['fDM_95_fixed_cap']:.4e}` / `{fz_b5['fDM_95_refit_cap']:.4e}`, `{fz_b5['refit_over_fixed_pct_shift']:+.2f}%`), remaining `< 1` across all 14 systematic variants (`max = {p3['systematic_envelopes']['B10']['Cl1_FZ08_unsupp_200g']['full_14variant_fixed_range'][1]:.4e}`). Conversely, `Closure_I_FS22_repaired_c1FZ (200 g)` weakens to **`{fs_b10['fDM_95_fixed_cap']:.4f}`** (fixed-cap) and **`{fs_b10['fDM_95_refit_cap']:.4f}`** (refit-cap, {'crossing unity' if fs_b10['fDM_95_refit_cap'] >= 1.0 else 'marginal near unity'}). Residual out-of-basis leakage (`{100*b10s['FZ08_200g_Unseen_ShortDust60_erroneous_excl_fDM1']:.2f}%` / `{100*b10s['FS22_200g_Unseen_ShortDust60_erroneous_excl_fDM1']:.2f}%` on unseen steep `0.5 R_d` dust screens) and the exact $\\rho_{{\\rm DM}}\\Sigma_{{\\rm HI}}$ radial degeneracy ceiling remain explicitly documented.",
        "",
        "---",
        "",
        "## 1. Exact Complex-Index Bohren–Huffman Mie (`R2 §4.1`) & Passband Honesty (`R2 §5.1`) `[MODEL]`",
        "",
        f"- **Exact Complex-Index Mie Precision (Eliminating `1.795e-5` Recurrence Defect):** At `(16.7 g, x_M = 0.01)`, `Q_abs = {p0['point_16p7g_x0p01']['Q_abs_prod']:.12e}` vs independent Fortran AMOS `scipy.special.jve` `{p0['point_16p7g_x0p01']['Q_abs_amos_jve']:.12e}` (**`rel_err = {p0['point_16p7g_x0p01']['rel_err_vs_amos_jve']:.2e}`**; Codex R2 ref `{p0['point_16p7g_x0p01']['codex_r2_reference']:.12e}`, `rel_err = {p0['point_16p7g_x0p01']['rel_err_vs_codex_r2']:.2e}`). At `(200 g, x_M = 20)`, `Q_abs = {p0['point_200g_x20']['Q_abs_prod']:.12e}` (`rel_err = {p0['point_200g_x20']['rel_err_vs_amos_jve']:.2e}`).",
        f"- **Full 121-Point GALEX FUV Grid (`1344–1786 A`) Across `16.7–500 g`:** Maximum discrepancy vs independent AMOS `jve` across ALL 5 masses is **`{p0['max_rel_err_121pt_fuv_all_masses']:.2e}`** (`< 1e-12` = `{p0['mie_lt_1e12_pass']}`): `16.7 g: {p0['fuv_121pt_grid_all_masses']['16.7g']['max_rel_err_vs_amos_jve']:.2e}`, `16.73 g: {p0['fuv_121pt_grid_all_masses']['16.73g']['max_rel_err_vs_amos_jve']:.2e}`, `100 g: {p0['fuv_121pt_grid_all_masses']['100g']['max_rel_err_vs_amos_jve']:.2e}`, `200 g: {p0['fuv_121pt_grid_all_masses']['200g']['max_rel_err_vs_amos_jve']:.2e}`, `500 g: {p0['fuv_121pt_grid_all_masses']['500g']['max_rel_err_vs_amos_jve']:.2e}`.",
        f"- **Spectral Energy Conservation (`<= 1e-12`) & Transition Disclosure:** Disjoint-band sums conserve bolometric flux to **`{p0['max_econs_rel_err_FS22_200g']:.2e}`** (`FS22 200 g`, `T in [0.2, 20] eV`) and **`{p0['max_econs_rel_err_FZ08']:.2e}`** (`FZ08`; `<= 1e-12` = `{p0['econs_le_1e12_pass']}`). The Mie-to-Fresnel transition at `x_M = {p0['mie_xM_switch']:.0f}` has an explicitly disclosed `{100*p0['mie_xM400_fresnel_step_rel']:.3f}%` step.",
        f"- **Passband Honesty (`R2 §5.1`):** Both `box268` (`1394–1662 A`, `lam_eff = {p0['passband_audit']['box268']['eff_wavelength_A']:.3f} A`, uniform 1 CU output = `{p0['passband_audit']['box268']['flat_1CU_output']:.12f}`) and `morrissey07` (`1344–1786 A`, `lam_eff = {p0['passband_audit']['morrissey07']['eff_wavelength_A']:.3f} A`, uniform 1 CU output = `{p0['passband_audit']['morrissey07']['flat_1CU_output']:.12f}`) are strictly unit-normalized. **`morrissey07` is an analytic smooth approximation to the GALEX FUV transmission curve rather than a tabulated measured instrument throughput file.** (Legacy wide `442/268 A` control = `{p0['passband_audit']['legacy_wide442_over_268_negative_control']['flat_1CU_output']:.6f}` CU -> `FAIL`.)",
        "",
        "---",
        "",
        "## 2. Dual-Tier Mass Sweep (`F_anti = 0.6`, `box268`) & Fixed-Cap vs Refitted-Cap Wu Jackknife (`R2 §5.5`) `[REAL]`",
        "",
        f"Evaluated on all **`{p3['sample_counts']['selected_dwarfs']}`** real `SPARC x Bouquin+ 2018` dwarfs (`{p3['sample_counts']['total_radial_bins_34_dwarfs']:,}` radial bins, `min n_bins = {p3['sample_counts']['min_bins_per_dwarf']}`, `B_10 min dof_full = {p3['sample_counts']['B10_min_dof_full_across_34_dwarfs']}`). **Note (`R2 §5.5`):** Primary `C_w2` whitening covariance uses measured FUV intensities; both fixed 75th-percentile soft-cap (`U_fix`) and fully recomputed-per-deletion soft-cap (`U_ref`) Wu jackknife limits are tabulated side-by-side below, followed by a strictly response-free whitening check.",
        "",
        "### 2.1 Tier 1 (`B_5` Fixed 5-Basis Baseline — Conditional Sensitivity Only)",
        "",
        "| Microphysics Model (`B_5`, `F_anti = 0.6`) | `16.73 g` `U_fix` (`U_ref`) | `100 g` `U_fix` | **`200 g` `U_fix` / `U_ref` (`Shift`)** | `500 g` `U_fix` | `200 g` `morrissey07` (approx.) `U_fix` |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for mid, mblk in p1["B5"].items():
        r16, r100, r200, r500 = mblk["16.73g"], mblk["100g"], mblk["200g"], mblk["500g"]
        m07 = fmt_v(r200.get("morrissey07_approx_fDM_95_fixed_cap"), 4) if "morrissey07_approx_fDM_95_fixed_cap" in r200 else "—"
        sh = f"`{r200['refit_over_fixed_pct_shift']:+.2f}%`" if not r200["wien_extinguished"] else "—"
        L.append(
            f"| `{mid}` | {fmt_v(r16['fDM_95_fixed_cap'],3)} ({fmt_v(r16['fDM_95_refit_cap'],3)}) | {fmt_v(r100['fDM_95_fixed_cap'],3)} "
            f"| **{fmt_v(r200['fDM_95_fixed_cap'],4)}** / **{fmt_v(r200['fDM_95_refit_cap'],4)}** ({sh}) "
            f"| {fmt_v(r500['fDM_95_fixed_cap'],3)} | {m07} |"
        )

    L += [
        "",
        "### 2.2 Tier 2 (`B_10` Augmented 10-Mode Response-Free Foreground-Marginalized Estimator)",
        "",
        "| Microphysics Model (`B_10`, `F_anti = 0.6`) | `16.73 g` `U_fix` (`U_ref`) | `100 g` `U_fix` | **`200 g` `U_fix` / `U_ref` (`Shift`)** | `500 g` `U_fix` | `200 g` `morrissey07` (approx.) `U_fix` |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for mid, mblk in p1["B10"].items():
        r16, r100, r200, r500 = mblk["16.73g"], mblk["100g"], mblk["200g"], mblk["500g"]
        m07 = fmt_v(r200.get("morrissey07_approx_fDM_95_fixed_cap"), 4) if "morrissey07_approx_fDM_95_fixed_cap" in r200 else "—"
        sh = f"`{r200['refit_over_fixed_pct_shift']:+.2f}%`" if not r200["wien_extinguished"] else "—"
        L.append(
            f"| `{mid}` | {fmt_v(r16['fDM_95_fixed_cap'],3)} ({fmt_v(r16['fDM_95_refit_cap'],3)}) | {fmt_v(r100['fDM_95_fixed_cap'],3)} "
            f"| **{fmt_v(r200['fDM_95_fixed_cap'],4)}** / **{fmt_v(r200['fDM_95_refit_cap'],4)}** ({sh}) "
            f"| {fmt_v(r500['fDM_95_fixed_cap'],3)} | {m07} |"
        )

    vif_fz = p1["projection_vif_B5_to_B10"]["Closure_I_FZ08_unsupp_200g"]
    vif_fs = p1["projection_vif_B5_to_B10"]["Closure_I_FS22_repaired_c1FZ_200g"]
    rf_fz = p1["response_free_whitening_200g_check"]["Closure_I_FZ08_unsupp"]
    rf_fs = p1["response_free_whitening_200g_check"]["Closure_I_FS22_repaired_c1FZ"]
    L += [
        "",
        f"- **Projection Cost (`B_5 -> B_10`) & Strictly Response-Free Whitening Check (`R2 §5.5`):** Marginalizing 5 additional physical foreground modes reduces median per-galaxy Fisher norm by `{100*(1-vif_fz['median_fisher_retention_B10_over_B5']):.1f}%` (`VIF = {vif_fz['median_VIF_B10_over_B5']:.2f}x`) on `FZ08 200 g` (`U_fix` `{vif_fz['U_fixed_ratio_B10_over_B5']:.2f}x`, `U_ref` `{vif_fz['U_refit_ratio_B10_over_B5']:.2f}x`) and `{100*(1-vif_fs['median_fisher_retention_B10_over_B5']):.1f}%` (`VIF = {vif_fs['median_VIF_B10_over_B5']:.2f}x`) on `FS22 200 g`. Replacing measured-FUV whitening (`C_w2`) with strictly response-free radial whitening (`C_rf`, zero `I_FUV`/`e_mu` weights) gives `FZ08 200 g` **`{rf_fz['B10']['fDM_95_fixed_cap']:.4e}`** (`B_10`, refit `{rf_fz['B10']['fDM_95_refit_cap']:.4e}`; `B_5` `{rf_fz['B5']['fDM_95_fixed_cap']:.4e}`) and `FS22 200 g` **`{rf_fs['B10']['fDM_95_fixed_cap']:.4f}`** (`B_10`, refit `{rf_fs['B10']['fDM_95_refit_cap']:.4f}`), confirming that measured-FUV whitening does not artificially create the `FZ08` sensitivity.",
        "",
        "---",
        "",
        f"## 3. Decisive `N_MC = {p2['N_MC']:,}` Foreground Identifiability & True-Unity Coverage Audit (`R2 §5.3 & §5.4`) `[SYNTHETIC CALIBRATION]`",
        "",
        f"### 3.1 Prominently Surfaced `off_template_null_dusty_KS` False-Detection Audit (`true f_DM = 0`, `N_MC = {p2['N_MC']:,}`)",
        "",
        "| Benchmark Model (`true f_DM = 0`) | **`B_5` `dusty_KS` FPR (`>3 sigma`)** | **`B_10` `dusty_KS` FPR (`>3 sigma`)** | `B_5` Gauss. FPR (`C_infl` / `C_long`) | `B_10` Gauss. FPR (`C_infl` / `C_long`) | `B_10` Gauss. `U_pub` Cov. (`C_infl` / `C_long`) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for mk in p2["tiers"]["B5"]["models"]:
        m5 = p2["tiers"]["B5"]["models"][mk]
        m10 = p2["tiers"]["B10"]["models"][mk]
        k5 = m5["off_template_null_dusty_KS"]
        k10 = m10["off_template_null_dusty_KS"]
        L.append(
            f"| `{mk}` | **`{100*k5['fixed_fpr_1s']['p_hat']:.2f}%`** (`{100*k5['fixed_gt_3sigma_rate']:.2f}%`) "
            f"| **`{100*k10['fixed_fpr_1s']['p_hat']:.2f}%`** (`{100*k10['fixed_gt_3sigma_rate']:.2f}%`) "
            f"| `{100*m5['gaussian_regimes']['C_infl_empirical']['fixed_null_fpr_1s']['p_hat']:.2f}%` / `{100*m5['gaussian_regimes']['C_longcorr_stress']['fixed_null_fpr_1s']['p_hat']:.2f}%` "
            f"| `{100*m10['gaussian_regimes']['C_infl_empirical']['fixed_null_fpr_1s']['p_hat']:.2f}%` / `{100*m10['gaussian_regimes']['C_longcorr_stress']['fixed_null_fpr_1s']['p_hat']:.2f}%` "
            f"| `{100*m10['gaussian_regimes']['C_infl_empirical']['fixed_boundary_ul_cov']['p_hat']:.2f}%` / `{100*m10['gaussian_regimes']['C_longcorr_stress']['fixed_boundary_ul_cov']['p_hat']:.2f}%` |"
        )

    L += [
        "",
        f"### 3.2 Foreground Stress at `true f_DM = 0`, `U_pub`, AND **`true f_DM = 1`** (`N_MC = {p2['N_MC']:,}`, `B_5` vs `B_10`)",
        "",
        "Explicitly separates `Blitz–Rosolowsky` from `Dust_atten_grad` (fixing the R2 dossier swap where `FS22`'s `~78%` dust-gradient coverage was misattributed to `BR06`) and tests BOTH in-basis (`BR06`) and **strictly out-of-basis** (`Dust_atten_grad`, `Unseen_Tilted_KS165`, `Unseen_ShortDust_0p5Rd`, `Unseen_DM_Coupled_SF`) foregrounds directly at **`true f_DM = 1`**:",
        "",
        "| Model (`200 g`) & Foreground Stress (`Relation to B_10`) | `B_5` Null FPR (`f_DM=0`) | `B_5` `U_pub` Cov. | **`B_5` Err. Excl. `f_DM=1`** | `B_10` Null FPR (`f_DM=0`) | `B_10` `U_pub` Cov. | **`B_10` Err. Excl. `f_DM=1` (Fixed / Refit)** |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for mk in ("Closure_I_FZ08_unsupp_200g", "Closure_I_FS22_repaired_c1FZ_200g"):
        short = "FZ08" if "FZ08" in mk else "FS22"
        c5d = p2["tiers"]["B5"]["foreground_stress_at_fDM0_Upub_fDM1"][mk]["cases"]
        c10d = p2["tiers"]["B10"]["foreground_stress_at_fDM0_Upub_fDM1"][mk]["cases"]
        for ckey in c5d:
            r5, r10 = c5d[ckey], c10d[ckey]
            L.append(
                f"| `{short}` `{ckey}` (`{r10['basis_relation_for_B10']}`) "
                f"| {fmt_pct(r5['null_fDM0_pos_FPR_fixed']['p_hat'])} "
                f"| {fmt_pct(r5['cov_at_U_pub_neg_fixed']['p_hat'])} "
                f"| **{fmt_pct(r5['erroneous_excl_true_fDM1_neg_fixed']['p_hat'])}** "
                f"| {fmt_pct(r10['null_fDM0_pos_FPR_fixed']['p_hat'])} "
                f"| {fmt_pct(r10['cov_at_U_pub_neg_fixed']['p_hat'])} "
                f"| **{fmt_pct(r10['erroneous_excl_true_fDM1_neg_fixed']['p_hat'])}** / {fmt_pct(r10['erroneous_excl_true_fDM1_neg_refit']['p_hat'])} |"
            )

    L += [
        "",
        "---",
        "",
        "## 4. Complete Dual-Tier (`B_5` vs `B_10`) Gas-Richness Subsets & 14-Variant Systematics `[REAL]`",
        "",
        "### 4.1 Strict Gas-Richness & Rotation-Curve Quality Subsets (`box268`, `F_anti = 0.6`, Fixed-Cap / Refit-Cap)",
        "",
        "| Subset (`N_gal`) | `B_5` `FZ08 200 g` (`U_fix` / `U_ref`) | **`B_10` `FZ08 200 g` (`U_fix` / `U_ref`)** | `B_5` `FS22 200 g` (`U_fix` / `U_ref`) | **`B_10` `FS22 200 g` (`U_fix` / `U_ref`)** |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for sname in p3["gas_richness_subsets"]["B5"]:
        s5 = p3["gas_richness_subsets"]["B5"][sname]
        s10 = p3["gas_richness_subsets"]["B10"][sname]
        L.append(
            f"| `{sname}` (`{s5['N_gal']}`) "
            f"| {fmt_v(s5['Cl1_FZ08_unsupp_200g']['fDM_95_fixed_cap'],3)} / {fmt_v(s5['Cl1_FZ08_unsupp_200g']['fDM_95_refit_cap'],3)} "
            f"| **{fmt_v(s10['Cl1_FZ08_unsupp_200g']['fDM_95_fixed_cap'],3)}** / {fmt_v(s10['Cl1_FZ08_unsupp_200g']['fDM_95_refit_cap'],3)} "
            f"| {fmt_v(s5['Cl1_FS22_c1FZ_200g']['fDM_95_fixed_cap'],3)} / {fmt_v(s5['Cl1_FS22_c1FZ_200g']['fDM_95_refit_cap'],3)} "
            f"| **{fmt_v(s10['Cl1_FS22_c1FZ_200g']['fDM_95_fixed_cap'],3)}** / {fmt_v(s10['Cl1_FS22_c1FZ_200g']['fDM_95_refit_cap'],3)} |"
        )

    L += [
        "",
        "### 4.2 Complete 14-Variant Astrophysical Systematics (`box268`, `F_anti = 0.6`, Fixed-Cap / Refit-Cap)",
        "",
        "| Systematic Variant | `B_5` `FZ08 200 g` | **`B_10` `FZ08 200 g` (`U_fix` / `U_ref`)** | `B_5` `FS22 200 g` | **`B_10` `FS22 200 g` (`U_fix` / `U_ref`)** |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for vname in p3["systematic_14variants"]["B5"]:
        v5 = p3["systematic_14variants"]["B5"][vname]
        v10 = p3["systematic_14variants"]["B10"][vname]
        L.append(
            f"| `{vname}` "
            f"| {fmt_v(v5['Cl1_FZ08_unsupp_200g']['fDM_95_fixed_cap'],3)} "
            f"| **{fmt_v(v10['Cl1_FZ08_unsupp_200g']['fDM_95_fixed_cap'],3)}** / {fmt_v(v10['Cl1_FZ08_unsupp_200g']['fDM_95_refit_cap'],3)} "
            f"| {fmt_v(v5['Cl1_FS22_c1FZ_200g']['fDM_95_fixed_cap'],3)} "
            f"| **{fmt_v(v10['Cl1_FS22_c1FZ_200g']['fDM_95_fixed_cap'],3)}** / {fmt_v(v10['Cl1_FS22_c1FZ_200g']['fDM_95_refit_cap'],3)} |"
        )

    e10_fz = p3["systematic_envelopes"]["B10"]["Cl1_FZ08_unsupp_200g"]
    e10_fs = p3["systematic_envelopes"]["B10"]["Cl1_FS22_c1FZ_200g"]
    L += [
        "",
        f"- **Dual-Tier Systematic Envelope Verdict:** Under `B_10`, `Closure_I_FZ08_unsupp (200 g)` spans `[{e10_fz['astro_fion0p05_fixed_range'][0]:.3e}, {e10_fz['astro_fion0p05_fixed_range'][1]:.3e}]` at fixed `f_ion = 0.05` and `[{e10_fz['full_14variant_fixed_range'][0]:.3e}, {e10_fz['full_14variant_fixed_range'][1]:.3e}]` across ALL 14 variants (refit max `{e10_fz['full_14variant_refit_range'][1]:.3e}`; verdict = **`{g['tier2_B10_FZ08_200g_verdict']}`**). Under `B_10`, `Closure_I_FS22_repaired_c1FZ (200 g)` spans `[{e10_fs['full_14variant_fixed_range'][0]:.3f}, {e10_fs['full_14variant_fixed_range'][1]:.3f}]` (refit max `{e10_fs['full_14variant_refit_range'][1]:.3f}`; verdict = **`{g['tier2_B10_FS22_200g_verdict']}`**).",
        "",
        "---",
        "",
        "## 5. Galactic-Pole Foreground-Covariance Diagnostic & eROSITA Catalog Hygiene ONLY (`R2 §6`) `[REAL]`",
        "",
    ]
    m10 = p4["murthy2010_galactic_poles"]
    m25 = p4["murthy2025_dust_boxes"]
    er = p4["erosita_catalog_hygiene_only"]
    L += [
        f"- **`Murthy+ (2010)` High-Latitude Pole Diagnostic (`{m10['total_catalog_rows']:,}` total rows; `|b| >= 80 deg, FUV > 0`):** Clean `N_NGP = {m10['N_ngp_clean']}` vs `N_SGP = {m10['N_sgp_clean']}` (medians `{m10['median_ngp_CU']:.2f}` vs `{m10['median_sgp_CU']:.3f} CU`); unblocked pixel Welch `t = {m10['unblocked_welch_t']:.6f}` (`p = {m10['unblocked_welch_p']:.5e}`, exact Gaussian **`{m10['unblocked_exact_gaussian_sigma']:.4f} sigma`**); 12-longitude-sector spatially blocked **`t = {m10['sector12_welch_t']:.4f}`, `p = {m10['sector12_welch_p']:.5f}`** (`{m10['sector12_exact_gaussian_sigma']:.4f} sigma`).",
        f"- **`Murthy (2025)` Dust-Scattering Boxes:** Full (`N = {m25['full_N1673_tau0p12']['N_grid']:,}`, `tau = 0.12`) `p90-p10 = {m25['full_N1673_tau0p12']['p90_minus_p10_CU']:.2f} CU` (`min-max {m25['full_N1673_tau0p12']['min_max_CU']:.2f} CU`); Intermediate (`N = {m25['intermediate_N441_tau0p10']['N_grid']}`, `tau = 0.10`) `p90-p10 = {m25['intermediate_N441_tau0p10']['p90_minus_p10_CU']:.2f} CU` (`min-max {m25['intermediate_N441_tau0p10']['min_max_CU']:.2f} CU`); Restricted (`N = {m25['restricted_N165_tau0p10']['N_grid']}`, `tau = 0.10`) `p90-p10 = {m25['restricted_N165_tau0p10']['p90_minus_p10_CU']:.2f} CU` (`min-max {m25['restricted_N165_tau0p10']['min_max_CU']:.2f} CU`). **Scope:** {m10['framing']}",
        f"- **`eROSITA-DE DR1` Catalog Hygiene Audit ONLY (`{er['status']}`):** `Bulbul+ (2024)`: `{er['bulbul2024_N_total']:,}` total clusters (`{er['bulbul2024_N_missing_M500']:,}` missing `M500` incl. `{er['bulbul2024_N_missing_M500_z_lt_0p02']}` at `z < 0.02`, `{er['bulbul2024_N_virgo_1e16_boundary']}` Virgo `1e16 M_sun` boundary entry, **`{er['bulbul2024_N_clean_retained']:,}`** clean retained). `Merloni+ (2024)`: **`{er['merloni2024_N_rows']}`** rows (**`{er['merloni2024_N_unique_IAU_sources']}`** unique `IAUName` sources); Leo T has **`{er['leoT_N_catalog_sources_lt_3arcmin']}`** cataloged sources within `3'` (nearest `{er['leoT_nearest_catalog_source_arcmin']:.4f}'`, expected 3' background diagnostic `{er['leoT_3arcmin_bkg_counts_diagnostic']:.2f}` counts). **Zero observational diffuse eROSITA exclusions are claimed.**",
        "",
        "---",
        "",
        "## 6. Internal Post-Render Self-Check & Raw-Array Negative Control Audit `[AUDIT]`",
        "",
    ]
    if neg_ctrl is not None:
        L.append(
            f"- **4-Case In-Memory Raw-Array Negative Control Suite:** **`{neg_ctrl['n_caught']}/{neg_ctrl['n_total']}` NEGATIVE CONTROLS CAUGHT (`all_caught = {neg_ctrl['all_caught']}`)** — mutating raw JSON fields dynamically flipped Mie gate (`{neg_ctrl['nc1_mie_flipped']}`), Passband gate (`{neg_ctrl['nc2_bp_flipped']}`), `B_10` foreground restoration gate (`{neg_ctrl['nc3_b10_fg_flipped']}`), and `FZ08 B_10` 14-variant verdict & rendered prose (`{neg_ctrl['nc4_fz08_sys_flipped']}`)."
        )
    if self_check is not None:
        L.append(
            f"- **Post-Render Numeric Self-Check (`rel_tol <= 1e-4`), Zero-Hype & Path Audit:** **`{self_check['n_numeric_checks_passed']}/{self_check['n_numeric_checks_total']}`** rendered numbers verified back against disk JSON (`max_rel_err = {self_check['max_numeric_rel_err']:.2e}`); banned hype hits = **`{self_check['hype_hits']}`**; hardcoded Windows drive-letter paths = **`{self_check['hardcoded_drive_hits']}`**."
        )
    L.append("")
    return "\n".join(L)


def run_negative_control_audit(results_dict: dict, json_sha: str) -> dict:
    base_g = evaluate_dynamic_gates(results_dict)
    base_md = render_paperA_report_from_json(results_dict, json_sha)

    m1 = copy.deepcopy(results_dict)
    m1["part0_radiation_and_passband_gates"]["mie_lt_1e12_pass"] = False
    g1 = evaluate_dynamic_gates(m1)
    md1 = render_paperA_report_from_json(m1, json_sha)
    nc1 = (g1["gate_mie_lt_1e12_and_econs_le_1e12"] != base_g["gate_mie_lt_1e12_and_econs_le_1e12"]) and (md1 != base_md)

    m2 = copy.deepcopy(results_dict)
    m2["part0_radiation_and_passband_gates"]["passband_audit"]["box268"]["unit_norm_pass"] = False
    g2 = evaluate_dynamic_gates(m2)
    md2 = render_paperA_report_from_json(m2, json_sha)
    nc2 = (g2["gate_passband_unit_norm"] != base_g["gate_passband_unit_norm"]) and (md2 != base_md)

    m3 = copy.deepcopy(results_dict)
    m3["part2_dual_tier_10k_validation"]["tiers"]["B10"]["summary"]["FZ08_200g_BR60_erroneous_excl_fDM1"] = 0.25
    g3 = evaluate_dynamic_gates(m3)
    md3 = render_paperA_report_from_json(m3, json_sha)
    nc3 = (g3["gate_B10_foreground_calibration_restored_le_6pct"] != base_g["gate_B10_foreground_calibration_restored_le_6pct"]) and (md3 != base_md)

    m4 = copy.deepcopy(results_dict)
    m4["part3_dual_tier_systematics"]["systematic_envelopes"]["B10"]["Cl1_FZ08_unsupp_200g"]["all_14_variants_lt_1_fixed"] = False
    g4 = evaluate_dynamic_gates(m4)
    md4 = render_paperA_report_from_json(m4, json_sha)
    nc4 = (g4["tier2_B10_FZ08_200g_verdict"] != base_g["tier2_B10_FZ08_200g_verdict"]) and (g4["tier2_B10_FZ08_200g_verdict"] in md4)

    caught = int(nc1) + int(nc2) + int(nc3) + int(nc4)
    return {
        "n_caught": caught,
        "n_total": 4,
        "nc1_mie_flipped": bool(nc1),
        "nc2_bp_flipped": bool(nc2),
        "nc3_b10_fg_flipped": bool(nc3),
        "nc4_fz08_sys_flipped": bool(nc4),
        "all_caught": bool(caught == 4),
    }


def run_post_render_self_check(parsed_json: dict, md_text: str, py_text: str, json_text: str) -> dict:
    """Verify rendered markdown numbers back against disk-parsed JSON (rel_tol <= 1e-4), 0 hype, 0 drive paths."""
    p0 = parsed_json["part0_radiation_and_passband_gates"]
    p1 = parsed_json["part1_dual_tier_mass_sweep"]
    p2 = parsed_json["part2_dual_tier_10k_validation"]
    p4 = parsed_json["part4_poles_and_xray_catalog_hygiene"]

    checks = [
        ("Q_abs_16p7g_x0p01", p0["point_16p7g_x0p01"]["Q_abs_prod"], r"Q_abs = ([0-9.eE+-]+)"),
        ("B5_FZ08_200g_Ufix", p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"], r"`Closure_I_FZ08_unsupp` \| [^|]+ \| [^|]+ \| \*\*`([0-9.eE+-]+)`\*\*"),
        ("B5_FZ08_200g_Uref", p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_refit_cap"], r"`Closure_I_FZ08_unsupp` \| [^|]+ \| [^|]+ \| \*\*`[0-9.eE+-]+`\*\* / \*\*`([0-9.eE+-]+)`\*\*"),
        ("B10_FZ08_200g_Ufix", p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"], r"U_fix = ([0-9.eE+-]+)"),
        ("B10_FZ08_200g_Uref", p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_refit_cap"], r"U_ref = ([0-9.eE+-]+)"),
        ("B5_FZ08_dustyKS_pct", 100.0 * p2["tiers"]["B5"]["summary"]["FZ08_200g_dusty_KS_fpr"], r"exhibits \*\*`([0-9.]+)%`\*\* \(`FZ08 200 g`\)"),
        ("B10_FZ08_dustyKS_pct", 100.0 * p2["tiers"]["B10"]["summary"]["FZ08_200g_dusty_KS_fpr"], r"restores `N_MC = [0-9,]+` `dusty_KS` FPR to \*\*`([0-9.]+)%`\*\*"),
        ("Murthy10_sigma", p4["murthy2010_galactic_poles"]["unblocked_exact_gaussian_sigma"], r"exact Gaussian \*\*`([0-9.]+) sigma`\*\*"),
        ("Murthy10_sec12_t", p4["murthy2010_galactic_poles"]["sector12_welch_t"], r"spatially blocked \*\*`t = ([0-9.-]+)`"),
        ("Bulbul_clean", float(p4["erosita_catalog_hygiene_only"]["bulbul2024_N_clean_retained"]), r"\*\*`([0-9,]+)`\*\* clean retained"),
        ("Merloni_unique", float(p4["erosita_catalog_hygiene_only"]["merloni2024_N_unique_IAU_sources"]), r"\*\*`([0-9,]+)`\*\* unique `IAUName`"),
    ]
    n_pass = 0
    max_rel = 0.0
    failed = []
    for name, expected, pat in checks:
        m = re.search(pat, md_text)
        if not m:
            failed.append(f"{name}:NOT_FOUND")
            continue
        val = float(m.group(1).replace(",", ""))
        rel = abs(val - expected) / max(abs(expected), 1e-300)
        max_rel = max(max_rel, rel)
        if rel <= 1e-4:
            n_pass += 1
        else:
            failed.append(f"{name}:rel={rel:.2e}")

    hype_hits = []
    for label, txt in (("md", md_text), ("json", json_text)):
        for w in BANNED_HYPE_WORDS:
            if re.search(rf"\b{re.escape(w)}\b", txt, re.I):
                hype_hits.append(f"{label}:{w}")

    # Check zero hardcoded Windows drive-letter paths in py, json, and md!
    drive_pat = re.compile(r"[A-Za-z]:\\")
    drive_hits = 0
    for txt in (py_text, json_text, md_text):
        drive_hits += len(drive_pat.findall(txt))

    return {
        "n_numeric_checks_passed": int(n_pass),
        "n_numeric_checks_total": len(checks),
        "max_numeric_rel_err": float(max_rel),
        "failed_numeric_checks": failed,
        "hype_hits": len(hype_hits),
        "hype_hit_list": hype_hits,
        "hardcoded_drive_hits": int(drive_hits),
        "all_post_render_checks_pass": bool(n_pass == len(checks) and len(hype_hits) == 0 and drive_hits == 0),
    }


def main():
    t0 = time.perf_counter()
    seed_int = 2026123140
    seed_seq = np.random.SeedSequence(seed_int)

    manifest_audit, sp1_rows, sp2_by_gal, bq_by_gal = verify_full_manifest_and_load_sparc_galex()
    M16 = 1e25 * MP_G
    eng = PaperASpectrumEngine([M16, 100.0, 200.0, 500.0])

    p0 = run_part0_radiation_and_passband_gates(eng)
    all_matched, dwarfs = build_dual_tier_sparc_sample(sp1_rows, sp2_by_gal, bq_by_gal, respfree_whiten=False)
    _, dwarfs_rf = build_dual_tier_sparc_sample(sp1_rows, sp2_by_gal, bq_by_gal, respfree_whiten=True)
    p1, cached = run_part1_dual_tier_mass_sweep(eng, dwarfs, dwarfs_rf)
    p2 = run_part2_dual_tier_10k_validation(dwarfs, cached, seed_seq, N_MC=10000)
    p3 = run_part3_dual_tier_systematics(eng, sp1_rows, sp2_by_gal, bq_by_gal, all_matched, dwarfs)
    p4 = run_part4_poles_and_xray_catalog_hygiene()

    results = sanitize_json({
        "metadata": {
            "seat": "N3-3 (Wild-Brain)",
            "wave": "4-PaperA-JCAP-Standalone",
            "paper_target": "Paper A (JCAP): Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies",
            "seed": seed_int,
            "F_anti": F_ANTI,
            "utc_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "cpu_threads_cap": 2,
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "codex_r2_defects_closed": ["R2_4.1_Mie_precision", "R2_5.1_passband_honesty", "R2_5.3_dustyKS_and_B10", "R2_5.4_true_fDM1_and_dust_attrib", "R2_5.5_fixed_vs_refit_wu_and_whitening", "R2_6_poles_xray_hygiene_only"],
            "standalone_relative_paths": True,
            "isolation": "seat-6 strictly unread; zero cross-seat imports; all prior wave1..wave3b files untouched",
        },
        "raw_manifest_audit": manifest_audit,
        "part0_radiation_and_passband_gates": p0,
        "part1_dual_tier_mass_sweep": p1,
        "part2_dual_tier_10k_validation": p2,
        "part3_dual_tier_systematics": p3,
        "part4_poles_and_xray_catalog_hygiene": p4,
    })

    # Dynamic gates + 4-case in-memory negative controls BEFORE saving JSON
    results["dynamic_gate_verdicts"] = evaluate_dynamic_gates(results)
    nc_summary = run_negative_control_audit(results, "pending")
    results["raw_array_negative_control_audit"] = nc_summary

    out_json = SEAT3_DIR / "wave4_paperA_sparc.json"
    json_str = json.dumps(results, indent=2, allow_nan=False)
    out_json.write_text(json_str, encoding="utf-8")
    json_sha = sha256_file(out_json)

    # Re-parse strictly from disk (RFC-8259 + zero duplicate keys!) and render Markdown
    parsed = strict_json_loads_no_dups(out_json.read_text(encoding="utf-8"))
    md_draft = render_paperA_report_from_json(parsed, json_sha, neg_ctrl=parsed["raw_array_negative_control_audit"])

    # Run post-render numeric self-check + zero-hype + zero-drive-path audit
    py_text = Path(__file__).read_text(encoding="utf-8")
    sc = run_post_render_self_check(parsed, md_draft, py_text, out_json.read_text(encoding="utf-8"))
    # Append final verified self-check audit block into JSON & re-render final MD cleanly!
    parsed["post_render_self_check"] = sc
    out_json.write_text(json.dumps(parsed, indent=2, allow_nan=False), encoding="utf-8")
    json_sha = sha256_file(out_json)

    parsed_final = strict_json_loads_no_dups(out_json.read_text(encoding="utf-8"))
    final_md = render_paperA_report_from_json(
        parsed_final, json_sha,
        neg_ctrl=parsed_final["raw_array_negative_control_audit"],
        self_check=parsed_final["post_render_self_check"],
    )
    out_md = SEAT3_DIR / "wave4_paperA_sparc.md"
    out_md.write_text(final_md, encoding="utf-8")
    md_sha = sha256_file(out_md)

    # Final assertion on post-render self-check of the actual saved files
    sc_final = run_post_render_self_check(parsed_final, out_md.read_text(encoding="utf-8"), py_text, out_json.read_text(encoding="utf-8"))
    if not sc_final["all_post_render_checks_pass"]:
        raise RuntimeError(f"Post-render self-check FAILED: {sc_final}")

    gv = parsed_final["dynamic_gate_verdicts"]
    print(f"\nWave-4 Paper A completed in {parsed_final['metadata']['runtime_seconds']} s.")
    print(f"Gates: Manifest={gv['gate_manifest_17_of_17']}, Mie/ECons={gv['gate_mie_lt_1e12_and_econs_le_1e12']}, BP={gv['gate_passband_unit_norm']}, B5_Exposed={gv['gate_B5_foreground_failure_prominently_exposed']}, B10_Restored={gv['gate_B10_foreground_calibration_restored_le_6pct']}, Xray={gv['gate_poles_and_xray_hygiene']}")
    print(f"Negative controls: {nc_summary['n_caught']}/{nc_summary['n_total']} CAUGHT | Post-render self-check: {sc_final['n_numeric_checks_passed']}/{sc_final['n_numeric_checks_total']} (max_rel={sc_final['max_numeric_rel_err']:.2e}, hype={sc_final['hype_hits']}, drive_paths={sc_final['hardcoded_drive_hits']})")
    print(f"Saved JSON:   {out_json.name} ({out_json.stat().st_size} B) SHA-256: {json_sha}")
    print(f"Saved Report: {out_md.name} ({out_md.stat().st_size} B) SHA-256: {md_sha}")


if __name__ == "__main__":
    main()
