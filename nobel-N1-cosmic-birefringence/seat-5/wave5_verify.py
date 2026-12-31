#!/usr/bin/env python3
"""
Seat N1-5 (Hardened Independent Verifier) — Wave 5 Clean-Room Verification Suite
Topic N1: Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation
          in Public ACT and Planck Spectra

PURPOSE (Closing Codex Round 3 §4.7, §4.8, §4.9 & §7 Priorities 3, 5, 7 Completely):
  1. PRIORITY 7 (Blocker #9) — Exact Percival et al. (2014) Eqs. 8 & 18 Denominator Fix:
     - Independently computes the FULL Percival (2014) factor
           m_1 = [1 + B(n_b - n_p)] / [1 + A + B(n_p + 1)]
       on real LoLLiPoP [2, 30] (N_s=400, n_b=29, n_p=1), repairing Wave-4 seat-5 lines
       1273-1278 which omitted the denominator and produced 1.984661 deg.
     - Verifies exact sigma_Percival = 1.979274875 deg (< 1e-9 deg match with N1-2, N1-4,
       and Codex R3) alongside full [2, 300] Wishart pivot T = 2.847058, df = 101, p = 0.005346.
  2. PRIORITY 5 (Blocker #7 & §5) — Exact < 1e-12 Cross-Implementation Match on Locked CE-1B
     Spec & Harmonized Raw ACT DR6.02 BIC Crossing:
     - Clean-room re-implementation from scratch of BOTH:
         (A) Part A: Principal 23-bin real 8-field (E, B) Wishart & analytic stacked SNR
             (df_b = int(round((2*ell_b+1)*20*0.93)), analytic SNR = 0.178793844, verified
             via BOTH closed-form AND finite-difference Jacobians + independent Wishart MC),
         (B) Part B: Auxiliary ell=81 6-latent-field 12x12 (T, E, B) dust-only damped-cosine
             twist g_twist(ell) = 1 + 0.40*cos(pi*ell/450)*exp(-ell/900) including BOTH T1 and
             T2, verifying < 1e-12 agreement with N1-4 on g_twist(81) = 1.308663048685,
             psi_TB = -0.433960304 deg, E/B = 1.999288318, twist_increment = 0.001196853 pp,
             all 3 scan rows, and all 6 353 GHz (T, E, B) covariance entries.
     - Independently recomputes ALL THREE ACT DR6.02 (n=1590) conventions directly from raw
       SACC (dr6_data.fits), verifying harmonized raw ACT BIC crossing 0.152592817 (0.152593),
       Seat-2 calibrated crossing 0.138740, and Seat-5 Table-1 sensitivity crossing 0.138368.
  3. INDEPENDENT SCIENTIFIC SPOT-CHECKS OF N1-2 & N1-3 WAVE-5 + RAW-FITS INTEGRITY:
     - N1-2: AST audit confirming UnifiedBoundedProfileEngine.fit_production has ZERO
       multistart/toggle split between certification and MC; independent 0/48 PSD sky audit;
       independent 18/18 noiseless recovery including BOTH H3 5 deg cases (< 1e-8 deg);
       independent verification of Codex's 4-channel H1 Theorem 3.2 nonlinear counterexample
       (a in {0, 0.001, 0.1, 1.0, 2.0} deg, chi2 < 1e-30, rank 4/5, e_beta projection residual);
       0/13,000 MC non-convergences; ALL 246/246 exact Clopper-Pearson 95% CIs via
       scipy.stats.beta.ppf (max_err = 0.0); raw SACC ACT self-ref 1650x1650 max omitted
       |corr| = 0.04720.
     - N1-3: Independent 0.5x circular-complex Gaussian low-band RMS (0.0002937 deg); exact
       per-array raw SACC ACT peak indices (3-10 / 4-10) & odd/even splits; raw HiLLiPoP
       100Ax100B 1 deg uniform injection contrast (+0.055556 deg, 3-param control < 1e-13 deg)
       + 6-pair odd/even + Eskilt 2023 (+0.290434 +/- 0.071366 deg, 12 leaks); explicit check
       confirming removal of obsolete conjugation prose.
     - Re-verifies ZERO-NPZ raw-FITS HiLLiPoP 36-file 48x60x60 integrity rebuild, 584/584
       data/manifest.json SHA-256 (1.2625 GiB) with UTF-8-safe icacls, all 9 pinned Wave-5
       target SHA-256s, and 16/16 untouched frozen wave1..wave4 files in seat-5/.
  4. PRIORITY 3 (Blocker #8) — HARDENED Scientific Verification & 8-Case Codex-Grade
     Adversarial Negative-Control Suite:
     - Validates EVERY raw-table cell & invariant in N1-2, N1-3, and N1-4 Markdown reports
       AND JSONs, enforcing: event-count & feasibility inequalities on ALL HiLLiPoP & ACT
       rows; displayed denominator n_disp == n_true in EVERY k/n fraction token; recomputed
       recovery errors |beta_rec - beta_inj| (catching stale-error corruption); AND both
       N1-4 raw + N1-2 calibrated ACT BIC crossings & exact Percival values.
     - Runs an 8-case in-memory adversarial negative-control suite (zero disk writes!)
       verifying REJECT (FAIL) on ALL 8 Codex-grade attacks (including all 6 Codex R3 §4.8.C
       attacks + k95 < k68 + omitted-denominator Percival 1.984661 deg).
     - Enforces non-zero process exit code if ANY strict binary gate fails.

HARDWARE & SAFETY:
  - Pure CPU ONLY, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, ZERO GPU, ZERO downloads,
    Peak RSS < 2,048 MB.
  - Strictly additive inside seat-5/: writes ONLY wave5_verify.py,
    wave5_verification_results.json, wave5_verification_report.md.
  - ALL 16 existing wave1..wave4 files inside seat-5/ remain 100% byte-identical untouched.
  - `seat-6/` strictly UNREAD; ZERO imports from seat-1, seat-2, seat-3, seat-4, or seat-6.
"""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import ast
import copy
import ctypes
import gc
import hashlib
import json
import locale
import math
import platform
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import astropy
import numpy as np
import scipy
from astropy.io import fits
from scipy import linalg, optimize, stats

# =============================================================================
# PATHS, CONSTANTS & PINNED CRYPTOGRAPHIC REGISTRIES
# =============================================================================
PROJECT_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence")
DATA_ROOT = PROJECT_ROOT / "data"
SEAT5_DIR = PROJECT_ROOT / "seat-5"
PYTHON_EXE = Path(sys.executable)

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
ARCMIN2RAD = math.pi / (180.0 * 60.0)
H_PLANCK = 6.62607015e-34
K_BOLTZ = 1.380649e-23
H_OVER_KB_CODATA = (H_PLANCK * 1e9) / K_BOLTZ  # 0.04799243073366221 K/GHz
H_OVER_KB_CE1B = 0.04799243073  # Locked CE-1B single-spec constant
T_CMB = 2.7255

EXPECTED_MANIFEST_SHA256 = "831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05"

# Exact pinned authoritative Wave-5 targets (9 files across seat-2, seat-3, seat-4)
PINNED_WAVE5_TARGETS: Dict[str, str] = {
    "seat-2/wave5_closeout.py": "28b935b5de7fb1af09d6f86cc1152db9bf82e1133e3bca939d3988786650e49f",
    "seat-2/wave5_closeout_results.json": "0ea6930afc75fa19e41a58f8370fc96590de9e082c4b27a78b4af23615c4e778",
    "seat-2/wave5_closeout_report.md": "d0223262a6b72ddab5b583dcf4081076101dde8c79b742e794075266910b1415",
    "seat-3/wave5_closeout.py": "6d1f8b01e50a50519165d72735f4b9fba48360423b5e6a7398db7cbcdb6a6b8f",
    "seat-3/wave5_closeout.json": "1aaa8827bfa126795be4b15963911b37582f46717fe4a2a5be60ac4939cdf67b",
    "seat-3/wave5_closeout_report.md": "bf161c29c6e1183a96415a94759e09fdc7872fae7e031bd2db36e768d6872a9a",
    "seat-4/wave5_redteam_closeout.py": "6f96e000e662433e9f772b2332194b0d1e2231b5eeaaa907c9a3ffd5498d82a4",
    "seat-4/wave5_redteam_closeout.json": "d7668ebfef7ca7a80f1002eac02239ae1f313fc5c7578c7c1a9ff66ca28284f2",
    "seat-4/wave5_redteam_closeout.md": "bb802fe68540151e6cf2b85009ecb60f0d72a8e175b22620db54bfdbc0d22bfb",
}

# Exact frozen SHA-256 digests of ALL 16 earlier wave1..wave4 files inside seat-5/
FROZEN_SEAT5_WAVE1_TO_WAVE4: Dict[str, str] = {
    "wave1_verifier_harness.py": "1aad1088cfc82c2e71887d4cb19f18913cbced6e14aae4f169e2be65c9da6b77",
    "wave1_verifier_report.md": "c129976440fdbf41e0c99b20a61e9faa1f75246dcc955dfbadd022b2b3a9234b",
    "wave1_verifier_results.json": "fcd7c0d7e85edb7bc0ea48c61b25e940945650cfdfd97b8ee90ab5140810c151",
    "wave2_phase2a_raw_audit.json": "be34f72b1cc2892f45e0a76258cc1b518a5ed3c7f651705fd9dcacfa6d8407c3",
    "wave2_phase2a_raw_audit.md": "48c4ad4497bb0de7ccf6ff2ca602e5ba737d59dd553a1e5350776ab23df9b452",
    "wave2_phase2a_raw_audit.py": "80ce9f760aa3e2257066ef3e7cbb6e4f71a729b58d72ced36465d70863f1207b",
    "wave2_phase2b_verification.json": "fdda24a56fba7fdb3757e440a889309ee20ec0f77c9b739de721b36a8f4e086c",
    "wave2_phase2b_verification_report.md": "ed1b38265c96730ee14af2a4d5b63a7b99fbefef0579eda0b80a6909f3de04f7",
    "wave2_phase2b_verify.py": "7374aa7b9ffccb2c6efe22ba119248a9992fdc29f34bec44ec39b4417ec16fc8",
    "wave3_verification.json": "089ab5a28a5b94bd5f29a884330adc2dd34fce9e5f1100a6ce434ed483921128",
    "wave3_verification_report.md": "9bbbae8c4dfb3059d13931f70a37921b8705ac9aa31a3d21bd445944a786d315",
    "wave3_verification_results.json": "089ab5a28a5b94bd5f29a884330adc2dd34fce9e5f1100a6ce434ed483921128",
    "wave3_verify.py": "6b367f471b2065695010ccee8dda709b21a9bb135ae66e6ed1fe622d7cc020e7",
    "wave4_verification_report.md": "86aa1573b829d403909adbe5eba2da231cb162311ce0d30b21a0f381b1e75614",
    "wave4_verification_results.json": "5f740b600cae44583c01bdcf6961f100159adbde1088e692552bcb722c8a9a92",
    "wave4_verify.py": "9f59ed6b2306ec8783a83c71eb8af775d49948c600df346ab78e2c6317460447",
}

BANNED_HYPE_PATTERNS: Tuple[str, ...] = (
    r"\bbulletproof\b",
    r"\breferee-proof\b",
    r"\birrefutable\b",
    r"\bglobal\s+first\b",
    r"\bnobel\s+discovery\b",
    r"\bunassailable\b",
    r"\bbreakthrough\b",
    r"\bparadigm\s+shift\b",
    r"\brevolutionary\b",
    r"\bsmoking\s+gun\b",
    r"\b100%\s+proven\b",
    r"\bguaranteed\s+acceptance\b",
    r"\b9/9\s+closed\b",
    r"\bzero\s+remaining\b",
    r"\bdefinitive\s+discovery\b",
    r"\bundeniable\b",
    r"\bworld[- ]first\b",
)


# =============================================================================
# LOW-LEVEL UTILITIES: WIN32 RSS, SHA-256, STRICT RFC-8259 JSON, CP, MATH
# =============================================================================
class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.c_ulong),
        ("PageFaultCount", ctypes.c_ulong),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def get_rss_mb() -> Tuple[float, float]:
    pmc = PROCESS_MEMORY_COUNTERS()
    pmc.cb = ctypes.sizeof(PROCESS_MEMORY_COUNTERS)
    k32 = ctypes.windll.kernel32
    psapi = ctypes.windll.psapi
    k32.GetCurrentProcess.restype = ctypes.c_void_p
    psapi.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PROCESS_MEMORY_COUNTERS), ctypes.c_ulong]
    psapi.GetProcessMemoryInfo.restype = ctypes.c_int
    hproc = k32.GetCurrentProcess()
    ok = psapi.GetProcessMemoryInfo(hproc, ctypes.byref(pmc), pmc.cb)
    if not ok:
        return (0.0, 0.0)
    return (pmc.WorkingSetSize / (1024.0 ** 2), pmc.PeakWorkingSetSize / (1024.0 ** 2))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_strict_rfc8259(raw_text: str, source_name: str = "<memory>") -> Any:
    """Strict RFC-8259 JSON parser rejecting duplicate keys AND NaN/Infinity constants."""

    def _no_dup_pairs(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        obj: Dict[str, Any] = {}
        for k, v in pairs:
            if k in obj:
                raise ValueError(f"Duplicate JSON key {k!r} in {source_name}")
            obj[k] = v
        return obj

    def _reject_const(tok: str) -> None:
        raise ValueError(f"Non-RFC8259 JSON constant {tok!r} in {source_name}")

    return json.loads(raw_text, object_pairs_hook=_no_dup_pairs, parse_constant=_reject_const)


def load_strict_json(path: Path) -> Any:
    return parse_strict_rfc8259(path.read_text(encoding="utf-8"), str(path))


def to_native_py(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): to_native_py(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_native_py(v) for v in obj]
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        val = float(obj)
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float encountered: {val}")
        return val
    if isinstance(obj, np.ndarray):
        return to_native_py(obj.tolist())
    if isinstance(obj, float) and not math.isfinite(obj):
        raise ValueError(f"Non-finite float encountered: {obj}")
    return obj


def req(d: Any, *keys: str) -> Any:
    """Strict schema accessor: ZERO silent fallbacks; missing key raises KeyError immediately."""
    cur = d
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            raise KeyError(f"Missing required JSON key {k!r} along path {keys!r}")
        cur = cur[k]
    return cur


def clopper_pearson_95(k: int, n: int) -> Tuple[float, float]:
    if n <= 0 or k < 0 or k > n:
        raise ValueError(f"Invalid binomial parameters k={k}, n={n}")
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    return (lo, hi)


def mbb_sed_cmb(
    nu_ghz: np.ndarray,
    beta_d: float,
    T_d: float,
    nu0_ghz: float,
    h_over_kb: float = H_OVER_KB_CODATA,
) -> np.ndarray:
    nu = np.asarray(nu_ghz, dtype=np.float64)
    xd = h_over_kb * nu / T_d
    xd0 = h_over_kb * nu0_ghz / T_d
    xc = h_over_kb * nu / T_CMB
    xc0 = h_over_kb * nu0_ghz / T_CMB
    mbb = (nu / nu0_ghz) ** (beta_d - 1.0) * (np.expm1(xd0) / np.expm1(xd))
    conv = (np.expm1(xc) ** 2 / np.exp(xc)) / (np.expm1(xc0) ** 2 / np.exp(xc0))
    return mbb * conv


def load_planck_pr3_theory(n_ell: int = 2801) -> Dict[str, np.ndarray]:
    path = DATA_ROOT / "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
    arr = np.loadtxt(path)
    out = {k: np.zeros(n_ell, dtype=np.float64) for k in ("TT", "TE", "EE", "BB")}
    ells = arr[:, 0].astype(int)
    m = ells < n_ell
    out["TT"][ells[m]] = arr[m, 1]
    out["TE"][ells[m]] = arr[m, 2]
    out["EE"][ells[m]] = arr[m, 3]
    out["BB"][ells[m]] = arr[m, 4]
    out["ell_raw"] = arr[:, 0]
    out["EE_raw"] = arr[:, 3]
    out["BB_raw"] = arr[:, 4]
    return out


def load_act_theory() -> Dict[str, np.ndarray]:
    path = DATA_ROOT / "act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat"
    arr = np.loadtxt(path)
    lmax = int(np.max(arr[:, 0]))
    out = {k: np.zeros(lmax + 1, dtype=np.float64) for k in ("TT", "TE", "EE", "BB")}
    ells = arr[:, 0].astype(int)
    out["TT"][ells] = arr[:, 1]
    out["TE"][ells] = arr[:, 2]
    out["EE"][ells] = arr[:, 6]
    out["BB"][ells] = arr[:, 9]
    return out


def run_icacls_safe(tgt: Path) -> Tuple[int, str]:
    """Runs Windows icacls with native codepage fallback so Python -X utf8 never crashes."""
    proc = subprocess.run(["icacls", str(tgt)], capture_output=True, check=False)
    raw = proc.stdout or b""
    enc = locale.getpreferredencoding(False) or "mbcs"
    try:
        txt = raw.decode(enc)
    except Exception:
        txt = raw.decode("utf-8", errors="replace")
    return int(proc.returncode), txt


# =============================================================================
# INDEPENDENT FINITE-ANGLE PROFILE ENGINE (CLEAN-ROOM, ZERO UPSTREAM IMPORTS)
# =============================================================================
class IndependentProfileEngine:
    """100% independent finite-angle S/A back-rotation profile-likelihood & Godambe EIV engine."""

    def __init__(
        self,
        pairs: List[Tuple[int, int]],
        n_channels: int,
        obs_batch: np.ndarray,
        cov_batch: np.ndarray,
        cmb_ee: np.ndarray,
        cmb_bb: np.ndarray,
        sed1: np.ndarray,
        sed2: np.ndarray,
        dust_tmpl: np.ndarray,
        P_prior: Optional[np.ndarray],
        model_name: str,
    ) -> None:
        self.pairs = list(pairs)
        self.n_ch = int(n_channels)
        self.n_pairs = len(self.pairs)
        self.n_bins = int(obs_batch.shape[0])
        self.obs = np.asarray(obs_batch, dtype=np.float64)
        self.cov = np.asarray(cov_batch, dtype=np.float64)
        self.cmb_diff = np.asarray(cmb_ee - cmb_bb, dtype=np.float64)
        self.sed1 = np.asarray(sed1, dtype=np.float64)
        self.sed2 = np.asarray(sed2, dtype=np.float64)
        self.dust_t = np.asarray(dust_tmpl, dtype=np.float64)
        self.P_prior = None if P_prior is None else np.asarray(P_prior, dtype=np.float64)
        self.model_name = model_name
        extra = {"H0": 0, "H1": 1, "H2": 2, "H3": 5}[model_name]
        self.n_p = self.n_ch + extra

        n_sa = 2 * self.n_pairs
        self.s11_vec = np.zeros(n_sa, dtype=np.float64)
        self.s22_vec = np.zeros(n_sa, dtype=np.float64)
        self.s12_vec = np.zeros(n_sa, dtype=np.float64)
        self.a12_vec = np.zeros(n_sa, dtype=np.float64)
        for ip, (i, j) in enumerate(self.pairs):
            self.s11_vec[2 * ip] = self.sed1[i] * self.sed1[j]
            self.s22_vec[2 * ip] = self.sed2[i] * self.sed2[j]
            self.s12_vec[2 * ip] = self.sed1[i] * self.sed2[j] + self.sed2[i] * self.sed1[j]
            self.a12_vec[2 * ip + 1] = self.sed1[i] * self.sed2[j] - self.sed2[i] * self.sed1[j]

    def build_L_dL(self, a: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        n_sa = 2 * self.n_pairs
        n_obs = 4 * self.n_pairs
        L = np.zeros((n_sa, n_obs), dtype=np.float64)
        dL = np.zeros((self.n_ch, n_sa, n_obs), dtype=np.float64)
        for ip, (i, j) in enumerate(self.pairs):
            sp = float(a[i] + a[j])
            dm = float(a[j] - a[i])
            s2p, c2p = math.sin(2.0 * sp), math.cos(2.0 * sp)
            s2m, c2m = math.sin(2.0 * dm), math.cos(2.0 * dm)
            L[2 * ip, 4 * ip:4 * ip + 4] = [-0.5 * s2p, 0.5 * s2p, 0.5 * c2p, 0.5 * c2p]
            dS = [-c2p, c2p, -s2p, -s2p]
            dL[i, 2 * ip, 4 * ip:4 * ip + 4] = dS
            dL[j, 2 * ip, 4 * ip:4 * ip + 4] = dS
            L[2 * ip + 1, 4 * ip:4 * ip + 4] = [-0.5 * s2m, -0.5 * s2m, 0.5 * c2m, -0.5 * c2m]
            dA = [-c2m, -c2m, -s2m, s2m]
            dL[j, 2 * ip + 1, 4 * ip:4 * ip + 4] = dA
            dL[i, 2 * ip + 1, 4 * ip:4 * ip + 4] = [-x for x in dA]
        return L, dL

    def build_rhs_drhs(self, theta: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        n_sa = 2 * self.n_pairs
        rhs = np.zeros((self.n_bins, n_sa), dtype=np.float64)
        drhs = np.zeros((self.n_p, self.n_bins, n_sa), dtype=np.float64)
        if self.model_name == "H0":
            return rhs, drhs
        ib = self.n_ch
        beta = float(theta[ib])
        s4b = 0.5 * math.sin(4.0 * beta)
        c4b = 2.0 * math.cos(4.0 * beta)
        rhs[:, 0::2] += s4b * self.cmb_diff[:, None]
        drhs[ib, :, 0::2] = c4b * self.cmb_diff[:, None]
        if self.model_name in ("H2", "H3"):
            rhs += float(theta[ib + 1]) * self.dust_t[:, None] * self.s11_vec[None, :]
            drhs[ib + 1] = self.dust_t[:, None] * self.s11_vec[None, :]
        if self.model_name == "H3":
            rhs += float(theta[ib + 2]) * self.dust_t[:, None] * self.s22_vec[None, :]
            rhs += float(theta[ib + 3]) * self.dust_t[:, None] * self.s12_vec[None, :]
            rhs += float(theta[ib + 4]) * self.dust_t[:, None] * self.a12_vec[None, :]
            drhs[ib + 2] = self.dust_t[:, None] * self.s22_vec[None, :]
            drhs[ib + 3] = self.dust_t[:, None] * self.s12_vec[None, :]
            drhs[ib + 4] = self.dust_t[:, None] * self.a12_vec[None, :]
        return rhs, drhs

    def eval_all(self, theta: np.ndarray, obs_override: Optional[np.ndarray] = None, full_matrices: bool = True) -> Dict[str, Any]:
        th = np.asarray(theta, dtype=np.float64)
        obs_use = self.obs if obs_override is None else obs_override
        L, dL = self.build_L_dL(th[:self.n_ch])
        rhs, drhs = self.build_rhs_drhs(th)

        V = np.einsum("ij,bjk,lk->bil", L, self.cov, L, optimize=True)
        V = 0.5 * (V + np.swapaxes(V, -1, -2))
        r = obs_use @ L.T - rhs
        Vinv_r = np.linalg.solve(V, r[..., None])[..., 0]
        chi2_data = float(np.sum(r * Vinv_r))

        chi2_prior = 0.0
        if self.P_prior is not None:
            chi2_prior = float(th[:self.n_ch] @ self.P_prior @ th[:self.n_ch])

        n_sa = 2 * self.n_pairs
        dV = np.empty((self.n_ch, self.n_bins, n_sa, n_sa), dtype=np.float64)
        for a in range(self.n_ch):
            tmp = np.einsum("ij,bjk,lk->bil", dL[a], self.cov, L, optimize=True)
            dV[a] = tmp + np.swapaxes(tmp, -1, -2)

        J = np.empty((self.n_p, self.n_bins, n_sa), dtype=np.float64)
        for a in range(self.n_ch):
            J[a] = obs_use @ dL[a].T
        for a in range(self.n_ch, self.n_p):
            J[a] = -drhs[a]

        g_data = np.zeros(self.n_p, dtype=np.float64)
        for a in range(self.n_p):
            term1 = float(np.sum(J[a] * Vinv_r))
            term2 = -0.5 * float(np.einsum("bi,bij,bj->", Vinv_r, dV[a], Vinv_r)) if a < self.n_ch else 0.0
            g_data[a] = term1 + term2

        g_tot = g_data.copy()
        if self.P_prior is not None:
            g_tot[:self.n_ch] += self.P_prior @ th[:self.n_ch]

        if not full_matrices:
            return {"chi2": chi2_data + chi2_prior, "chi2_data": chi2_data, "grad": 2.0 * g_tot, "J": J}

        Vinv_J = np.empty_like(J)
        for a in range(self.n_p):
            Vinv_J[a] = np.linalg.solve(V, J[a, ..., None])[..., 0]
        F_obs_data = np.einsum("abi,cbi->ac", J, Vinv_J)
        F_obs_data = 0.5 * (F_obs_data + F_obs_data.T)

        P_pad = np.zeros((self.n_p, self.n_p), dtype=np.float64)
        if self.P_prior is not None:
            P_pad[:self.n_ch, :self.n_ch] = self.P_prior
        F_pen_obs = F_obs_data + P_pad

        return {
            "chi2": chi2_data + chi2_prior,
            "chi2_data": chi2_data,
            "grad": 2.0 * g_tot,
            "J": J,
            "F_obs_data": F_obs_data,
            "F_pen_obs": F_pen_obs,
        }

    def optimize_bounded_zero_init(
        self,
        obs_override: Optional[np.ndarray] = None,
        angle_bound_deg: float = 22.0,
    ) -> Tuple[np.ndarray, Dict[str, Any], bool]:
        """Independent zero-initialized bounded L-BFGS-B + damped Gauss-Newton polish."""
        x0 = np.zeros(self.n_p, dtype=np.float64)
        bnd_rad = angle_bound_deg * DEG2RAD
        n_ang = self.n_ch if self.model_name == "H0" else (self.n_ch + 1)
        bounds = [(-bnd_rad, bnd_rad) if i < n_ang else (-50.0, 50.0) for i in range(self.n_p)]

        def fun_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            ev = self.eval_all(x, obs_override=obs_override, full_matrices=False)
            return (ev["chi2"], ev["grad"])

        res = optimize.minimize(
            fun_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"ftol": 1e-15, "gtol": 1e-13, "maxiter": 600, "maxfun": 2500},
        )
        th = res.x.copy()
        lo_b = np.array([b[0] for b in bounds])
        hi_b = np.array([b[1] for b in bounds])
        cur = self.eval_all(th, obs_override=obs_override, full_matrices=True)
        for _ in range(20):
            g = 0.5 * cur["grad"]
            if float(np.max(np.abs(g))) < 1e-12:
                break
            H = cur["F_pen_obs"]
            try:
                step = -linalg.solve(H + 1e-12 * np.eye(self.n_p), g, assume_a="pos")
            except linalg.LinAlgError:
                break
            accepted = False
            lam = 1.0
            for _ in range(12):
                cand = np.clip(th + lam * step, lo_b, hi_b)
                ev_c = self.eval_all(cand, obs_override=obs_override, full_matrices=False)
                if ev_c["chi2"] <= cur["chi2"] + 1e-15:
                    th = cand
                    cur = self.eval_all(th, obs_override=obs_override, full_matrices=True)
                    accepted = True
                    break
                lam *= 0.5
            if not accepted:
                break
        sc = np.sqrt(2.0 * np.maximum(np.diag(cur["F_pen_obs"]), 1e-12))
        kkt_scaled = float(np.max(np.abs(cur["grad"]) / sc))
        conv = bool(np.all(np.isfinite(th)) and kkt_scaled < 1e-8)
        cur["kkt_grad_scaled"] = kkt_scaled
        return th, cur, conv


# =============================================================================
# BLOCK 1: PINNED TARGETS (9/9), FROZEN SEAT-5 (16/16), MANIFEST (584/584),
#          AND ZERO-NPZ RAW-FITS HILLIPOP INTEGRITY REBUILD
# =============================================================================
def run_block1_integrity_and_raw_hillipop() -> Tuple[Dict[str, Any], Dict[str, Any]]:
    t0 = time.perf_counter()
    print("[Block 1] Pinned Wave-5 Targets (9/9), Frozen seat-5 (16/16), Manifest (584/584) & Raw-FITS HiLLiPoP Rebuild...")

    # 1. Verify all 9 pinned authoritative Wave-5 targets
    pinned_receipts: Dict[str, Any] = {}
    all_9_pinned_match = True
    for rel, exp_sha in PINNED_WAVE5_TARGETS.items():
        fp = PROJECT_ROOT / rel
        exists = fp.exists()
        got_sha = sha256_file(fp) if exists else ""
        ok = exists and (got_sha == exp_sha)
        if not ok:
            all_9_pinned_match = False
        pinned_receipts[rel] = {
            "bytes": int(fp.stat().st_size) if exists else 0,
            "expected_sha256": exp_sha,
            "actual_sha256": got_sha,
            "matches_pinned": bool(ok),
        }

    # 2. Verify all 16 frozen Wave 1..4 files inside seat-5/
    frozen_receipts: Dict[str, Any] = {}
    all_16_frozen_intact = True
    for fname, exp_sha in FROZEN_SEAT5_WAVE1_TO_WAVE4.items():
        fp = SEAT5_DIR / fname
        exists = fp.exists()
        got_sha = sha256_file(fp) if exists else ""
        ok = exists and (got_sha == exp_sha)
        if not ok:
            all_16_frozen_intact = False
        frozen_receipts[fname] = {
            "bytes": int(fp.stat().st_size) if exists else 0,
            "expected_sha256": exp_sha,
            "actual_sha256": got_sha,
            "intact": bool(ok),
        }

    # 3. Verify data/manifest.json (584/584 files, 1.2625 GiB, 0 PermErr) + UTF-8-safe icacls
    man_path = DATA_ROOT / "manifest.json"
    man_sha = sha256_file(man_path)
    man = load_strict_json(man_path)
    files_list = req(man, "files")
    n_expected = len(files_list)
    n_ok = 0
    total_bytes = 0
    perm_errors: List[str] = []
    sha_mismatches: List[str] = []
    byte_mismatches: List[str] = []
    missing_files: List[str] = []

    for entry in files_list:
        rel = req(entry, "path")
        exp_sha = req(entry, "sha256")
        exp_bytes = int(req(entry, "bytes"))
        fpath = DATA_ROOT / rel
        if not fpath.exists():
            missing_files.append(rel)
            continue
        try:
            sz = fpath.stat().st_size
            got_sha = sha256_file(fpath)
            total_bytes += sz
            if sz != exp_bytes:
                byte_mismatches.append(rel)
            if got_sha != exp_sha:
                sha_mismatches.append(rel)
            else:
                n_ok += 1
        except PermissionError:
            perm_errors.append(rel)

    acl_targets = [
        DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits",
        DATA_ROOT / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data/dl_PR4_v4.2_143Ax143B.fits",
        DATA_ROOT / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits",
        DATA_ROOT / "dust_templates/pysm2_dust_beta_ns512.fits",
        DATA_ROOT / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt",
    ]
    all_acl_ok = True
    acl_checks: Dict[str, Any] = {}
    for tgt in acl_targets:
        rc, out_txt = run_icacls_safe(tgt)
        has_users = ("BUILTIN\\Users:" in out_txt) and any(tok in out_txt for tok in ("(R", "(RX", "(I)(R", "(OI)(CI)(R"))
        has_everyone = ("Everyone:" in out_txt) and any(tok in out_txt for tok in ("(R", "(I)(R", "(OI)(CI)(R"))
        ok = (rc == 0) and has_users and has_everyone
        if not ok:
            all_acl_ok = False
        acl_checks[str(tgt.relative_to(PROJECT_ROOT)).replace("\\", "/")] = {
            "returncode": rc,
            "has_BUILTIN_Users_read": bool(has_users),
            "has_Everyone_read": bool(has_everyone),
            "ok": bool(ok),
        }

    # 4. ZERO-NPZ Raw-FITS 36-file HiLLiPoP 48x60x60 Integrity Rebuild (comparing vs NPZ ONLY at end)
    splits = ["100A", "100B", "143A", "143B", "217A", "217B"]
    freqs = np.array([100.0, 100.0, 143.0, 143.0, 217.0, 217.0], dtype=np.float64)
    fsky = np.array([0.75, 0.75, 0.66, 0.66, 0.56, 0.56], dtype=np.float64)
    pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    edges = np.arange(50, 1491, 30, dtype=np.int64)
    n_bins = 48
    ell_centers = 0.5 * (edges[:-1] + edges[1:] - 1.0)
    dell_bins = (edges[1:] - edges[:-1]).astype(np.float64)

    hp_dir = DATA_ROOT / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data"
    CL: Dict[Tuple[int, int], np.ndarray] = {}
    ERR: Dict[Tuple[int, int], np.ndarray] = {}
    for i, s1 in enumerate(splits):
        for j, s2 in enumerate(splits):
            with fits.open(hp_dir / f"dl_PR4_v4.2_{s1}x{s2}.fits", memmap=False) as h:
                d_cl = np.asarray(h[1].data, dtype=np.float64)
                d_err = np.asarray(h[2].data, dtype=np.float64)
            scale = 1e12 if float(np.max(np.abs(d_cl[1, 50:1000]))) < 1e-6 else 1.0
            CL[(i, j)] = d_cl * scale
            ERR[(i, j)] = d_err * scale

    pr3 = load_planck_pr3_theory(2801)
    dl_ee, dl_bb = pr3["EE"], pr3["BB"]

    mc_vals = []
    for f_idx in (0, 2, 4):
        eb_b = np.array([float(np.mean(CL[(f_idx, f_idx + 1)][5, l0:l1])) for l0, l1 in zip(edges[15:-1], edges[16:])])
        err_b = np.array([math.sqrt(float(np.mean(ERR[(f_idx, f_idx + 1)][5, l0:l1] ** 2)) / 30.0) for l0, l1 in zip(edges[15:-1], edges[16:])])
        diff_b = np.array([float(np.mean(dl_ee[l0:l1] - dl_bb[l0:l1])) for l0, l1 in zip(edges[15:-1], edges[16:])])
        w = diff_b / (err_b ** 2)
        slp = float(np.sum(w * eb_b) / np.sum(w * diff_b))
        mc_vals.append(float(np.mean(((eb_b - slp * diff_b) / err_b) ** 2)))
    c_mc_raw = max(1.0, float(np.median(mc_vals)))

    sed1_raw = mbb_sed_cmb(freqs, beta_d=1.54, T_d=19.6, nu0_ghz=217.0, h_over_kb=H_OVER_KB_CODATA)
    sed2_raw = sed1_raw * np.log(freqs / 217.0)
    dust_tmpl_raw = 2.835 * ((ell_centers / 80.0) ** (-0.42))

    obs_raw = np.zeros((n_bins, 60), dtype=np.float64)
    cov_raw = np.zeros((n_bins, 60, 60), dtype=np.float64)
    cmb_ee_raw = np.zeros(n_bins, dtype=np.float64)
    cmb_bb_raw = np.zeros(n_bins, dtype=np.float64)
    dust217_ee_raw = np.zeros(n_bins, dtype=np.float64)
    dust217_bb_raw = np.zeros(n_bins, dtype=np.float64)

    obs_idx1 = np.array([x for (i, j) in pairs for x in (i, 6 + i, i, 6 + i)], dtype=np.int64)
    obs_idx2 = np.array([x for (i, j) in pairs for x in (j, 6 + j, 6 + j, j)], dtype=np.int64)
    f_sc = np.concatenate([fsky ** (-0.25), fsky ** (-0.25)])

    for b in range(n_bins):
        l0, l1 = int(edges[b]), int(edges[b + 1])
        ls = np.arange(l0, l1, dtype=np.float64)
        modes_full = float(np.sum(2.0 * ls + 1.0))
        w_l = (2.0 * ls + 1.0) / modes_full
        cmb_ee_raw[b] = float(np.dot(w_l, dl_ee[l0:l1]))
        cmb_bb_raw[b] = float(np.dot(w_l, dl_bb[l0:l1]))

        S_ee = np.zeros((6, 6), dtype=np.float64)
        S_bb = np.zeros((6, 6), dtype=np.float64)
        S_eb = np.zeros((6, 6), dtype=np.float64)
        N_ee = np.zeros(6, dtype=np.float64)
        N_bb = np.zeros(6, dtype=np.float64)
        for i in range(6):
            mate = i + 1 if (i % 2 == 0) else i - 1
            lo_m, hi_m = min(i, mate), max(i, mate)
            sig_ee = float(np.dot(w_l, CL[(lo_m, hi_m)][1, l0:l1]))
            sig_bb = float(np.dot(w_l, CL[(lo_m, hi_m)][2, l0:l1]))
            tot_ee = float(np.dot(w_l, CL[(i, i)][1, l0:l1]))
            tot_bb = float(np.dot(w_l, CL[(i, i)][2, l0:l1]))
            S_ee[i, i] = max(sig_ee, cmb_ee_raw[b])
            S_bb[i, i] = max(sig_bb, cmb_bb_raw[b])
            N_ee[i] = max(tot_ee - sig_ee, 1e-4)
            N_bb[i] = max(tot_bb - sig_bb, 1e-4)
        dust217_ee_raw[b] = max(0.5 * (S_ee[4, 4] + S_ee[5, 5]) - cmb_ee_raw[b], 0.0)
        dust217_bb_raw[b] = max(0.5 * (S_bb[4, 4] + S_bb[5, 5]) - cmb_bb_raw[b], 0.0)

        for ip, (i, j) in enumerate(pairs):
            ee_ij = 0.5 * float(np.dot(w_l, CL[(i, j)][1, l0:l1] + CL[(j, i)][1, l0:l1]))
            bb_ij = 0.5 * float(np.dot(w_l, CL[(i, j)][2, l0:l1] + CL[(j, i)][2, l0:l1]))
            eb_ij = float(np.dot(w_l, CL[(i, j)][5, l0:l1]))
            be_ij = float(np.dot(w_l, CL[(j, i)][5, l0:l1]))
            obs_raw[b, 4 * ip:4 * ip + 4] = [ee_ij, bb_ij, eb_ij, be_ij]
            S_ee[i, j] = S_ee[j, i] = ee_ij
            S_bb[i, j] = S_bb[j, i] = bb_ij
            S_eb[i, j] = eb_ij
            S_eb[j, i] = be_ij

        S12 = np.block([[S_ee, S_eb], [S_eb.T, S_bb]])
        S12 = 0.5 * (S12 + S12.T)
        ev, ec = linalg.eigh(S12)
        M_tot = (ec * np.maximum(ev, 0.0)) @ ec.T + np.diag(np.concatenate([N_ee, N_bb]))
        M_sc = (f_sc[:, None] * M_tot) * f_sc[None, :]
        C60 = (
            M_sc[np.ix_(obs_idx1, obs_idx1)] * M_sc[np.ix_(obs_idx2, obs_idx2)]
            + M_sc[np.ix_(obs_idx1, obs_idx2)] * M_sc[np.ix_(obs_idx2, obs_idx1)]
        ) / modes_full
        cov_raw[b] = c_mc_raw * 0.5 * (C60 + C60.T)

    sig_hfi = 0.31 * DEG2RAD
    Sigma_prior_raw = (sig_hfi ** 2) * (0.31 * np.ones((6, 6)) + 0.69 * np.eye(6))
    P_prior_raw = linalg.inv(Sigma_prior_raw)

    # End-only oracle check against wave3_common_spec_arrays.npz
    npz = np.load(PROJECT_ROOT / "seat-2/wave3_common_spec_arrays.npz")
    raw_arrays_map = {
        "ell_edges": edges,
        "ell_centers": ell_centers,
        "dell_bins": dell_bins,
        "c_mc_cal": np.array([c_mc_raw], dtype=np.float64),
        "freqs_ghz": freqs,
        "f_sky_per_map": fsky,
        "sed_dust_1": sed1_raw,
        "sed_dust_2": sed2_raw,
        "cmb_ee": cmb_ee_raw,
        "cmb_bb": cmb_bb_raw,
        "dust_tmpl": dust_tmpl_raw,
        "obs_batch": obs_raw,
        "cov_cal_batch": cov_raw,
        "Sigma_prior_hfi": Sigma_prior_raw,
        "P_prior_hfi": P_prior_raw,
    }
    max_array_rel = 0.0
    cov_rel = 0.0
    for k, arr_mine in raw_arrays_map.items():
        arr_ref = np.asarray(npz[k], dtype=np.float64)
        rel = float(linalg.norm(arr_mine.astype(np.float64) - arr_ref) / max(float(linalg.norm(arr_ref)), 1e-30))
        max_array_rel = max(max_array_rel, rel)
        if k == "cov_cal_batch":
            cov_rel = rel
    npz.close()

    total_gib = total_bytes / (1024.0 ** 3)
    env_info = {
        "python_version": platform.python_version(),
        "python_executable": str(PYTHON_EXE),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "astropy_version": astropy.__version__,
        "platform": platform.platform(),
        "threads_env": {k: os.environ.get(k, "") for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
    }
    raw_bundle = {
        "pairs": pairs,
        "splits": splits,
        "edges": edges,
        "ell_centers": ell_centers,
        "obs_raw": obs_raw,
        "cov_raw": cov_raw,
        "cmb_ee_raw": cmb_ee_raw,
        "cmb_bb_raw": cmb_bb_raw,
        "dust_tmpl_raw": dust_tmpl_raw,
        "dust217_ee_raw": dust217_ee_raw,
        "dust217_bb_raw": dust217_bb_raw,
        "sed1_raw": sed1_raw,
        "sed2_raw": sed2_raw,
        "P_prior_raw": P_prior_raw,
        "CL_fits": CL,
        "ERR_fits": ERR,
        "pr3": pr3,
    }
    _, rss_peak = get_rss_mb()
    print(
        f"  [Block 1] Pinned9={all_9_pinned_match}, Frozen16={all_16_frozen_intact}, "
        f"Manifest={n_ok}/{n_expected} ({total_gib:.4f} GiB), RawFITS 15-arr max_rel={max_array_rel:.3e} "
        f"({time.perf_counter()-t0:.2f}s | Peak={rss_peak:.1f} MB)"
    )
    summary = {
        "runtime_sec": round(time.perf_counter() - t0, 3),
        "pinned_wave5_targets_count": len(PINNED_WAVE5_TARGETS),
        "all_9_pinned_targets_match": bool(all_9_pinned_match),
        "pinned_wave5_targets": pinned_receipts,
        "frozen_seat5_wave1_to_wave4_count": len(FROZEN_SEAT5_WAVE1_TO_WAVE4),
        "all_16_frozen_seat5_intact": bool(all_16_frozen_intact),
        "frozen_seat5_receipts": frozen_receipts,
        "manifest_sha256": man_sha,
        "manifest_sha256_matches_expected": bool(man_sha == EXPECTED_MANIFEST_SHA256),
        "files_in_manifest": int(n_expected),
        "files_sha256_matched": int(n_ok),
        "permission_errors_count": len(perm_errors),
        "sha256_mismatches_count": len(sha_mismatches),
        "byte_mismatches_count": len(byte_mismatches),
        "missing_files_count": len(missing_files),
        "total_bytes": int(total_bytes),
        "total_gib": float(total_gib),
        "all_icacls_readable_users_everyone": bool(all_acl_ok),
        "icacls_spot_checks": acl_checks,
        "raw_fits_hillipop_integrity": {
            "cached_npz_used_as_input": False,
            "n_raw_fits_ingested": 36,
            "n_arrays_rebuilt": len(raw_arrays_map),
            "c_mc_cal_rebuilt": float(c_mc_raw),
            "max_15array_rel_frob_vs_npz_oracle": float(max_array_rel),
            "cov_cal_batch_rel_frob_vs_npz": float(cov_rel),
        },
        "environment": env_info,
    }
    return summary, raw_bundle


# =============================================================================
# BLOCK 2 (PRIORITY 7 / BLOCKER #9): EXACT PERCIVAL ET AL. (2014) EQS. 8 & 18
#         ON REAL LOLLIPOP [2, 30] + WISHART PIVOT T = 2.847058
# =============================================================================
def run_block2_percival_lollipop(j2: Dict[str, Any], j4: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 2 | Priority 7] Exact Percival et al. (2014) Eqs. 8 & 18 Denominator Fix & Raw LoLLiPoP Audit...")

    lol_cl = np.loadtxt(DATA_ROOT / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat")
    lol_fid = np.loadtxt(DATA_ROOT / "planck_pr4/planck_2020/lollipop/fiducial_lolEB_planck2018_tensor_lensedCls.dat")
    with fits.open(DATA_ROOT / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits", memmap=False) as h:
        cov_lol = np.asarray(h[0].data, dtype=np.float64)
    cov_lol = 0.5 * (cov_lol + cov_lol.T)

    ev_full = linalg.eigvalsh(cov_lol)
    rank_full = int(np.sum(ev_full > 1e-12 * float(ev_full[-1])))
    cov_eb = cov_lol[598:897, 598:897]
    ev_eb = linalg.eigvalsh(cov_eb)
    rank_eb = int(np.sum(ev_eb > 1e-12 * float(ev_eb[-1])))
    min_eig_eb = float(ev_eb[0])

    # [2, 300] full EB block
    y_eb299 = lol_cl[:, 3]
    x_299 = 2.0 * (lol_fid[:299, 1] - lol_fid[:299, 2])
    Cinv_y = linalg.solve(cov_eb, y_eb299, assume_a="pos")
    Cinv_x = linalg.solve(cov_eb, x_299, assume_a="pos")
    F_299 = float(x_299 @ Cinv_x)
    g299_rad = float((x_299 @ Cinv_y) / F_299)
    sig299_rad = 1.0 / math.sqrt(F_299)
    z299_naive = g299_rad / sig299_rad
    res299 = y_eb299 - g299_rad * x_299
    Q_min_299 = float(res299 @ linalg.solve(cov_eb, res299, assume_a="pos"))
    nu_lol, p_299 = 399.0, 299.0
    df_299 = int(nu_lol - p_299 + 1)
    T_299 = z299_naive * math.sqrt((nu_lol - p_299 + 1.0) / (nu_lol + Q_min_299))
    p_T_299 = float(2.0 * stats.t.sf(abs(T_299), df=df_299))

    # [2, 30] finite-angle fit (N_s = 400, n_b = 29, n_p = 1)
    cov_29 = cov_eb[:29, :29]
    y_29 = y_eb299[:29]
    diff_29 = lol_fid[:29, 1] - lol_fid[:29, 2]
    Cinv_29 = linalg.inv(cov_29)

    def _fit_lol29_finite(y_vec: np.ndarray) -> Tuple[float, float]:
        def _obj(g: float) -> float:
            r = y_vec - 0.5 * math.sin(4.0 * g) * diff_29
            return float(r @ Cinv_29 @ r)

        res_b = optimize.minimize_scalar(
            _obj, bounds=(-22.0 * DEG2RAD, 22.0 * DEG2RAD), method="bounded", options={"xatol": 1e-13}
        )
        g = float(res_b.x)
        for _ in range(10):
            r = y_vec - 0.5 * math.sin(4.0 * g) * diff_29
            dr = -2.0 * math.cos(4.0 * g) * diff_29
            d2r = 8.0 * math.sin(4.0 * g) * diff_29
            grad = float(dr @ Cinv_29 @ r)
            hess = float(dr @ Cinv_29 @ dr + d2r @ Cinv_29 @ r)
            if abs(hess) < 1e-30:
                break
            step = -grad / hess
            g = float(np.clip(g + step, -22.0 * DEG2RAD, 22.0 * DEG2RAD))
            if abs(step) < 1e-15:
                break
        dr = -2.0 * math.cos(4.0 * g) * diff_29
        sig = 1.0 / math.sqrt(float(dr @ Cinv_29 @ dr))
        return g * RAD2DEG, sig * RAD2DEG

    g29_fa_deg, sig29_raw_deg = _fit_lol29_finite(y_29)

    # EXACT Percival et al. (2014) Eqs. 8 & 18 (arXiv:1312.4841):
    #   h = (N_s - n_b - 2) / (N_s - 1)
    #   A = 2 / ((N_s - n_b - 1) * (N_s - n_b - 4))
    #   B = (N_s - n_b - 2) / ((N_s - n_b - 1) * (N_s - n_b - 4))
    #   m_1 = [1 + B * (n_b - n_p)] / [1 + A + B * (n_p + 1)]
    N_s, n_b, n_p = 400.0, 29.0, 1.0
    h_hartlap = (N_s - n_b - 2.0) / (N_s - 1.0)
    A_perc = 2.0 / ((N_s - n_b - 1.0) * (N_s - n_b - 4.0))
    B_perc = (N_s - n_b - 2.0) / ((N_s - n_b - 1.0) * (N_s - n_b - 4.0))
    m1_num = 1.0 + B_perc * (n_b - n_p)
    m1_den = 1.0 + A_perc + B_perc * (n_p + 1.0)
    m1_full = m1_num / m1_den

    sig_percival_exact_deg = sig29_raw_deg * math.sqrt(m1_full / h_hartlap)
    sig_omitted_denom_w4_deg = sig29_raw_deg * math.sqrt(m1_num / h_hartlap)

    # Cross-check against N1-2, N1-4, and Codex R3 reference (1.979274875 deg)
    n12_perc = float(req(j2, "lollipop_wishart_diagnostic", "ell_2_30_diagnostic_only", "finite_angle_percival_2014_eq18_exact", "sigma_deg"))
    n14_perc = float(req(j4, "W5_3_adversarial_prearm_targets", "Target_3E_Percival2014_Eq8_18_LoLLiPoP", "sigma_percival_full_denominator_deg"))
    diff_vs_n12 = abs(sig_percival_exact_deg - n12_perc)
    diff_vs_n14 = abs(sig_percival_exact_deg - n14_perc)
    diff_vs_codex = abs(sig_percival_exact_deg - 1.979274875)

    # Independent noiseless recoveries for LoLLiPoP [2, 30]
    lol_recoveries = []
    for b_inj in (0.3, 5.0):
        y_inj = 0.5 * math.sin(4.0 * b_inj * DEG2RAD) * diff_29
        b_rec, _ = _fit_lol29_finite(y_inj)
        lol_recoveries.append({
            "estimator": "LoLLiPoP_2_30",
            "sky_variant": "noiseless_CMB",
            "beta_inj_deg": float(b_inj),
            "beta_rec_deg": float(b_rec),
            "abs_err_deg": float(abs(b_rec - b_inj)),
            "branch_flip": bool(abs(b_rec - b_inj) > 1e-8),
        })

    del cov_lol, cov_eb
    gc.collect()

    print(
        f"  [Block 2] Exact Percival Eq.8/18 sigma = {sig_percival_exact_deg:.9f} deg "
        f"(vs N1-2 diff={diff_vs_n12:.2e}, vs N1-4 diff={diff_vs_n14:.2e}, vs W4 bug {sig_omitted_denom_w4_deg:.9f}); "
        f"Wishart pivot T = {T_299:.6f}, p = {p_T_299:.6f} ({time.perf_counter()-t0:.2f}s)"
    )
    return {
        "runtime_sec": round(time.perf_counter() - t0, 3),
        "full_897x897_rank": int(rank_full),
        "eb_299x299_rank": int(rank_eb),
        "eb_299x299_min_eig": float(min_eig_eb),
        "ell_2_300": {
            "gamma_deg": float(g299_rad * RAD2DEG),
            "sigma_raw_deg": float(sig299_rad * RAD2DEG),
            "z_naive": float(z299_naive),
            "Q_min": float(Q_min_299),
            "wishart_pivot_df": int(df_299),
            "wishart_pivot_T": float(T_299),
            "wishart_pivot_p": float(p_T_299),
        },
        "ell_2_30_percival_exact": {
            "N_s": int(N_s),
            "n_b": int(n_b),
            "n_p": int(n_p),
            "gamma_fa_deg": float(g29_fa_deg),
            "sigma_raw_deg": float(sig29_raw_deg),
            "h_hartlap": float(h_hartlap),
            "A_eq8": float(A_perc),
            "B_eq8": float(B_perc),
            "m1_numerator": float(m1_num),
            "m1_denominator": float(m1_den),
            "m1_full": float(m1_full),
            "sigma_percival_exact_deg": float(sig_percival_exact_deg),
            "sigma_wave4_omitted_denominator_deg": float(sig_omitted_denom_w4_deg),
            "delta_exact_minus_omitted_deg": float(sig_percival_exact_deg - sig_omitted_denom_w4_deg),
            "abs_diff_vs_N1_2_deg": float(diff_vs_n12),
            "abs_diff_vs_N1_4_deg": float(diff_vs_n14),
            "abs_diff_vs_CodexR3_deg": float(diff_vs_codex),
            "matches_N1_2_N1_4_Codex_lt_1e9": bool(diff_vs_n12 < 1e-9 and diff_vs_n14 < 1e-9 and diff_vs_codex < 1e-9),
        },
        "noiseless_recoveries": lol_recoveries,
    }


# =============================================================================
# BLOCK 3 (PRIORITY 5 / BLOCKER #7 & §5): EXACT < 1e-12 CE-1B MATCH
#         (PART A + PART B) & RAW SACC ACT HARMONIZATION / SELF-REF / PEAKS
# =============================================================================
def run_block3_ce1b_and_raw_sacc_act(
    raw_bundle: Dict[str, Any],
    j2: Dict[str, Any],
    j3: Dict[str, Any],
    j4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 3 | Priority 5] Clean-Room CE-1B (Part A + Part B < 1e-12 Match) & Raw SACC ACT Audit...")

    # -------------------------------------------------------------------------
    # 3.1 LOCKED CE-1B SINGLE-SPEC RE-IMPLEMENTATION FROM SCRATCH (PART A & B)
    # -------------------------------------------------------------------------
    pr3 = raw_bundle["pr3"]
    freqs4 = np.array([100.0, 143.0, 217.0, 353.0], dtype=np.float64)
    fa = mbb_sed_cmb(freqs4, 1.65, 21.0, 353.0, h_over_kb=H_OVER_KB_CE1B)
    fb = mbb_sed_cmb(freqs4, 1.25, 13.5, 353.0, h_over_kb=H_OVER_KB_CE1B)
    w1b = 0.25
    sqw = math.sqrt(w1b)
    r12 = 0.85
    s_perp = math.sqrt(1.0 - r12 * r12)
    dtheta0_deg = -1.15

    # Compare SEDs vs N1-4
    n14_ce = req(j4, "W5_1_authoritative_CE1B_single_spec")
    n14_fa = np.asarray(req(n14_ce, "canonical_shared_parameters", "cloud_1_MBB", "f_a_exact"), dtype=np.float64)
    n14_fb = np.asarray(req(n14_ce, "canonical_shared_parameters", "cloud_2_MBB", "f_b_exact"), dtype=np.float64)
    sed_max_diff = float(max(np.max(np.abs(fa - n14_fa)), np.max(np.abs(fb - n14_fb))))

    # PART A: 23-Bin Real 8-Field (E, B) Wishart & Analytic Stacked SNR (df_int authoritative)
    ells_w = np.arange(51.0, 501.0, 20.0, dtype=np.float64)
    d_ell = 20.0
    f_sky = 0.93
    fac_w = ells_w * (ells_w + 1.0) / (2.0 * math.pi)
    ells_th = pr3["ell_raw"]
    fac_th = ells_th * (ells_th + 1.0) / (2.0 * math.pi)
    C_EE_c = np.interp(ells_w, ells_th, pr3["EE_raw"] / fac_th)
    C_BB_c = np.interp(ells_w, ells_th, pr3["BB_raw"] / fac_th)
    C_E1_tot = (3200.0 * ((ells_w / 80.0) ** (-0.42))) / fac_w
    C_B1_tot = 0.5 * C_E1_tot

    dth_p = dtheta0_deg * DEG2RAD
    c2_p, s2_p = math.cos(2.0 * dth_p), math.sin(2.0 * dth_p)
    norm_1b = (1.0 + sqw * r12 * c2_p) ** 2 + 0.5 * ((sqw * r12 * s2_p) ** 2) + w1b * (1.0 - r12 ** 2)

    hfi_noise_rad = np.array([118.0, 70.0, 105.0, 439.0], dtype=np.float64) * ARCMIN2RAD
    hfi_sigb_rad = (np.array([9.66, 7.27, 5.01, 4.86], dtype=np.float64) * ARCMIN2RAD) / math.sqrt(8.0 * math.log(2.0))

    def _phi_std_S8(S8: np.ndarray) -> float:
        H = (S8[:4, :4] + S8[4:, 4:]) + 1j * (S8[:4, 4:] - S8[:4, 4:].T)
        return float(np.angle(H[1, 2] * H[2, 3] * H[3, 1]))

    # Independent Wishart seed (completely independent from N1-4's seeds 20261233/20261255)
    rng_w5_1b = np.random.default_rng(202612315)
    n_wishart = 4000
    edges_tri = [(1, 2), (2, 3), (3, 1)]

    phi_true_rad = np.zeros(len(ells_w), dtype=np.float64)
    sig_ana_intdf_rad = np.zeros(len(ells_w), dtype=np.float64)
    sig_ana_floatdf_rad = np.zeros(len(ells_w), dtype=np.float64)
    sig_ana_fd_intdf_rad = np.zeros(len(ells_w), dtype=np.float64)
    sig_mc_ind_rad = np.zeros(len(ells_w), dtype=np.float64)
    min_eig_8x8 = float("inf")
    max_fd_vs_closed_sig_diff = 0.0

    n14_pa = req(n14_ce, "part_A_principal_23bin_real8_wishart")
    n14_bins = req(n14_pa, "per_bin_reference_table")
    max_bin_phi_diff_vs_n14 = 0.0
    max_bin_sig_diff_vs_n14 = 0.0
    df_int_all_match = True

    for b, ell in enumerate(ells_w):
        E1 = float(C_E1_tot[b] / norm_1b)
        B1 = float(C_B1_tot[b] / norm_1b)
        A8 = np.zeros((8, 6), dtype=np.float64)
        A8[:4, 0] = 1.0
        A8[4:, 1] = 1.0
        A8[:4, 2] = fa + fb * (sqw * r12 * c2_p)
        A8[4:, 2] = fb * (sqw * r12 * s2_p)
        A8[:4, 3] = -fb * (sqw * r12 * s2_p)
        A8[4:, 3] = fa + fb * (sqw * r12 * c2_p)
        A8[:4, 4] = fb * (sqw * s_perp)
        A8[4:, 5] = fb * (sqw * s_perp)

        S8_sig = A8 @ np.diag([float(C_EE_c[b]), float(C_BB_c[b]), E1, B1, E1, B1]) @ A8.T
        S8_sig = 0.5 * (S8_sig + S8_sig.T)
        min_eig_8x8 = min(min_eig_8x8, float(np.min(linalg.eigvalsh(S8_sig))))
        N_l = (hfi_noise_rad ** 2) * np.exp(ell * (ell + 1.0) * (hfi_sigb_rad ** 2))
        S8_tot = S8_sig + np.diag(np.concatenate([N_l, N_l]))

        phi0 = _phi_std_S8(S8_sig)
        phi_true_rad[b] = phi0
        df_float = (2.0 * ell + 1.0) * d_ell * f_sky
        df_int = int(round(df_float))

        # Closed-form symmetric derivative matrix M_phi = d(Phi)/d(S8_tot)
        H_b = (S8_sig[:4, :4] + S8_sig[4:, 4:]) + 1j * (S8_sig[:4, 4:] - S8_sig[:4, 4:].T)
        M_cf = np.zeros((8, 8), dtype=np.float64)
        for (i, j) in edges_tri:
            Rij, Iij = float(H_b[i, j].real), float(H_b[i, j].imag)
            den = Rij * Rij + Iij * Iij
            dR, dI = -Iij / den, +Rij / den
            M_cf[i, j] += 0.5 * dR
            M_cf[j, i] += 0.5 * dR
            M_cf[4 + i, 4 + j] += 0.5 * dR
            M_cf[4 + j, 4 + i] += 0.5 * dR
            M_cf[i, 4 + j] += 0.5 * dI
            M_cf[4 + j, i] += 0.5 * dI
            M_cf[j, 4 + i] -= 0.5 * dI
            M_cf[4 + i, j] -= 0.5 * dI
        tr_cf = float(np.trace((M_cf @ S8_tot) @ (M_cf @ S8_tot)))
        sig_ana_intdf_rad[b] = math.sqrt((2.0 / df_int) * tr_cf)
        sig_ana_floatdf_rad[b] = math.sqrt((2.0 / df_float) * tr_cf)

        # Independent finite-difference Jacobian cross-check
        M_fd = np.zeros((8, 8), dtype=np.float64)
        eps_fd = 1e-7 * max(float(np.max(np.abs(S8_tot))), 1e-12)
        for r in range(8):
            for c in range(r, 8):
                dS = np.zeros((8, 8), dtype=np.float64)
                if r == c:
                    dS[r, r] = eps_fd
                    M_fd[r, r] = (_phi_std_S8(S8_tot + dS) - _phi_std_S8(S8_tot - dS)) / (2.0 * eps_fd)
                else:
                    dS[r, c] = dS[c, r] = eps_fd
                    v_fd = 0.5 * (_phi_std_S8(S8_tot + dS) - _phi_std_S8(S8_tot - dS)) / (2.0 * eps_fd)
                    M_fd[r, c] = M_fd[c, r] = v_fd
        tr_fd = float(np.trace((M_fd @ S8_tot) @ (M_fd @ S8_tot)))
        sig_ana_fd_intdf_rad[b] = math.sqrt((2.0 / df_int) * tr_fd)
        max_fd_vs_closed_sig_diff = max(
            max_fd_vs_closed_sig_diff,
            abs(sig_ana_intdf_rad[b] - sig_ana_fd_intdf_rad[b]) * RAD2DEG,
        )

        # Independent scipy.stats.wishart.rvs real 8-field MC
        Ws = stats.wishart.rvs(df=df_int, scale=S8_tot / df_int, size=n_wishart, random_state=rng_w5_1b)
        Hs = (Ws[:, :4, :4] + Ws[:, 4:, 4:]) + 1j * (Ws[:, :4, 4:] - np.swapaxes(Ws[:, :4, 4:], 1, 2))
        ph_mc = np.angle(Hs[:, 1, 2] * Hs[:, 2, 3] * Hs[:, 3, 1])
        sig_mc_ind_rad[b] = float(np.std(ph_mc, ddof=1))

        # Per-bin comparison vs N1-4
        ref_b = n14_bins[b]
        if int(req(ref_b, "df_int")) != df_int:
            df_int_all_match = False
        max_bin_phi_diff_vs_n14 = max(max_bin_phi_diff_vs_n14, abs(phi0 * RAD2DEG - float(req(ref_b, "phi_true_deg"))))
        max_bin_sig_diff_vs_n14 = max(
            max_bin_sig_diff_vs_n14,
            abs(sig_ana_intdf_rad[b] * RAD2DEG - float(req(ref_b, "sigma_analytic_intdf_deg"))),
        )

    snr_ana_intdf = float(math.sqrt(np.sum((phi_true_rad / sig_ana_intdf_rad) ** 2)))
    snr_ana_floatdf = float(math.sqrt(np.sum((phi_true_rad / sig_ana_floatdf_rad) ** 2)))
    snr_ana_fd_intdf = float(math.sqrt(np.sum((phi_true_rad / sig_ana_fd_intdf_rad) ** 2)))
    snr_mc_ind = float(math.sqrt(np.sum((phi_true_rad / sig_mc_ind_rad) ** 2)))
    med_sig_ana_deg = float(np.median(sig_ana_intdf_rad) * RAD2DEG)
    med_sig_mc_deg = float(np.median(sig_mc_ind_rad) * RAD2DEG)

    partA_diffs = {
        "sed_max_diff": sed_max_diff,
        "norm_1b_diff": abs(norm_1b - float(req(n14_pa, "specification", "dust_norm_1b_value"))),
        "stacked_snr_intdf_diff": abs(snr_ana_intdf - float(req(n14_pa, "stacked_SNR_analytic_intdf_authoritative"))),
        "stacked_snr_floatdf_diff": abs(snr_ana_floatdf - float(req(n14_pa, "stacked_SNR_analytic_floatdf_sensitivity"))),
        "median_sigma_analytic_diff": abs(med_sig_ana_deg - float(req(n14_pa, "median_sigma_analytic_deg"))),
        "max_bin_phi_diff_deg": max_bin_phi_diff_vs_n14,
        "max_bin_sigma_ana_diff_deg": max_bin_sig_diff_vs_n14,
    }
    max_partA_diff = float(max(partA_diffs.values()))

    # PART B: Auxiliary ell=81 6-Latent-Field 12x12 (T, E, B) Dust-Only Damped-Cosine Twist (BOTH T1 & T2)
    ell_aux = 81.0
    g_twist_81 = 1.0 + 0.40 * math.cos(math.pi * ell_aux / 450.0) * math.exp(-ell_aux / 900.0)
    e1_u, b1_u, t1_u, r_te0 = 1.0, 0.5, 25.0, 0.36
    te1_u = r_te0 * math.sqrt(t1_u * e1_u)
    Sig3 = np.array([[t1_u, te1_u, 0.0], [te1_u, e1_u, 0.0], [0.0, 0.0, b1_u]], dtype=np.float64)
    Sig6 = linalg.block_diag(Sig3, Sig3)

    def _eval_part_B(dth0_deg: float) -> Dict[str, Any]:
        dth_eff_deg = dth0_deg * g_twist_81
        dth = dth_eff_deg * DEG2RAD
        c2, s2 = math.cos(2.0 * dth), math.sin(2.0 * dth)

        # Latent 12x6 linear map Z = [T1, E1, B1, T_perp, E_perp, B_perp]^T
        # Includes BOTH T1 and T2 = sqrt(w)*(r12*T1 + sqrt(1-r12^2)*T_perp)
        A12 = np.zeros((12, 6), dtype=np.float64)
        A12[0:4, 0] = fa + fb * (sqw * r12)
        A12[0:4, 3] = fb * (sqw * s_perp)
        A12[4:8, 1] = fa + fb * (sqw * r12 * c2)
        A12[4:8, 2] = -fb * (sqw * r12 * s2)
        A12[4:8, 4] = fb * (sqw * s_perp)
        A12[8:12, 1] = fb * (sqw * r12 * s2)
        A12[8:12, 2] = fa + fb * (sqw * r12 * c2)
        A12[8:12, 5] = fb * (sqw * s_perp)

        M12 = A12 @ Sig6 @ A12.T
        M12 = 0.5 * (M12 + M12.T)
        min_eig_12 = float(np.min(linalg.eigvalsh(M12)))

        # Independent closed-form block cross-check against 6-latent-field factorization
        e2_c = w1b * (r12 ** 2 * (c2 ** 2 * e1_u + s2 ** 2 * b1_u) + (1.0 - r12 ** 2) * e1_u)
        b2_c = w1b * (r12 ** 2 * (s2 ** 2 * e1_u + c2 ** 2 * b1_u) + (1.0 - r12 ** 2) * b1_u)
        eb2_c = w1b * (r12 ** 2) * c2 * s2 * (e1_u - b1_u)
        TT_c = (np.outer(fa, fa) + w1b * np.outer(fb, fb) + sqw * r12 * (np.outer(fa, fb) + np.outer(fb, fa))) * t1_u
        TE_c = (
            np.outer(fa, fa)
            + w1b * (r12 ** 2 * c2 + (1.0 - r12 ** 2)) * np.outer(fb, fb)
            + sqw * r12 * c2 * np.outer(fa, fb)
            + sqw * r12 * np.outer(fb, fa)
        ) * te1_u
        TB_c = (w1b * (r12 ** 2) * s2 * np.outer(fb, fb) + sqw * r12 * s2 * np.outer(fa, fb)) * te1_u
        EE_c = np.outer(fa, fa) * e1_u + np.outer(fb, fb) * e2_c + (np.outer(fa, fb) + np.outer(fb, fa)) * (sqw * r12 * c2 * e1_u)
        BB_c = np.outer(fa, fa) * b1_u + np.outer(fb, fb) * b2_c + (np.outer(fa, fb) + np.outer(fb, fa)) * (sqw * r12 * c2 * b1_u)
        EB_c = np.outer(fb, fb) * eb2_c + np.outer(fa, fb) * (sqw * r12 * s2 * e1_u) - np.outer(fb, fa) * (sqw * r12 * s2 * b1_u)
        M12_exp = np.block([[TT_c, TE_c, TB_c], [TE_c.T, EE_c, EB_c], [TB_c.T, EB_c.T, BB_c]])
        lat_vs_exp_diff = float(np.max(np.abs(M12 - M12_exp)))

        TT, TE, TB = M12[0:4, 0:4], M12[0:4, 4:8], M12[0:4, 8:12]
        EE, EB, BB = M12[4:8, 4:8], M12[4:8, 8:12], M12[8:12, 8:12]

        R_BB = float(BB[2, 3] / math.sqrt(BB[2, 2] * BB[3, 3]))
        R_EE = float(EE[2, 3] / math.sqrt(EE[2, 2] * EE[3, 3]))
        R_BB_blocks = float(BB_c[2, 3] / math.sqrt(BB_c[2, 2] * BB_c[3, 3]))
        return {
            "dtheta_0_deg": float(dth0_deg),
            "dtheta_eff_deg": float(dth_eff_deg),
            "E_over_B_353": float(EE[3, 3] / BB[3, 3]),
            "r_TE_353": float(TE[3, 3] / math.sqrt(TT[3, 3] * EE[3, 3])),
            "r_TB_353": float(TB[3, 3] / math.sqrt(TT[3, 3] * BB[3, 3])),
            "psi_TB_353_deg": float(0.5 * math.degrees(math.atan2(TB[3, 3], TE[3, 3]))),
            "psi_EB_353_deg": float(0.25 * math.degrees(math.atan2(2.0 * EB[3, 3], EE[3, 3] - BB[3, 3]))),
            "psi_EB_143_deg": float(0.25 * math.degrees(math.atan2(2.0 * EB[1, 1], EE[1, 1] - BB[1, 1]))),
            "R_BB_217_353": R_BB,
            "R_EE_217_353": R_EE,
            "decorr_BB_217_353_pct": float(100.0 * (1.0 - R_BB)),
            "decorr_BB_217_353_blocks_pct": float(100.0 * (1.0 - R_BB_blocks)),
            "decorr_EE_217_353_pct": float(100.0 * (1.0 - R_EE)),
            "cov_353_TEB_entries": {
                "TT_353": float(TT[3, 3]),
                "TE_353": float(TE[3, 3]),
                "TB_353": float(TB[3, 3]),
                "EE_353": float(EE[3, 3]),
                "EB_353": float(EB[3, 3]),
                "BB_353": float(BB[3, 3]),
            },
            "max_latent_vs_explicit_M12_diff": lat_vs_exp_diff,
            "min_eig_12x12_TEB": min_eig_12,
        }

    aux_rows = [_eval_part_B(t) for t in (0.0, -0.575, -1.15)]
    twist_inc_pp = aux_rows[2]["decorr_BB_217_353_pct"] - aux_rows[0]["decorr_BB_217_353_pct"]
    quad_ratio_latent = twist_inc_pp / (aux_rows[1]["decorr_BB_217_353_pct"] - aux_rows[0]["decorr_BB_217_353_pct"])
    quad_ratio_blocks = (aux_rows[2]["decorr_BB_217_353_blocks_pct"] - aux_rows[0]["decorr_BB_217_353_blocks_pct"]) / (
        aux_rows[1]["decorr_BB_217_353_blocks_pct"] - aux_rows[0]["decorr_BB_217_353_blocks_pct"]
    )
    max_lat_vs_exp_M12 = max(r["max_latent_vs_explicit_M12_diff"] for r in aux_rows)

    n14_pb = req(n14_ce, "part_B_auxiliary_ell81_twist_diagnostic_authoritative")
    n14_pb_rows = req(n14_pb, "twist_scan_rows")
    partB_primary_diffs: Dict[str, float] = {
        "g_twist_81_diff": abs(g_twist_81 - float(req(n14_pb, "specification", "twist_multiplier_at_ell81"))),
        "twist_decorr_increment_pp_diff": abs(twist_inc_pp - float(req(n14_pb, "twist_decorr_increment_pp"))),
    }
    scalar_keys_pb = (
        "dtheta_eff_deg", "E_over_B_353", "r_TE_353", "r_TB_353",
        "psi_TB_353_deg", "psi_EB_353_deg", "psi_EB_143_deg",
        "R_BB_217_353", "R_EE_217_353", "decorr_BB_217_353_pct", "decorr_EE_217_353_pct",
    )
    max_row_diff_pb = 0.0
    for idx_r, (mine_r, ref_r) in enumerate(zip(aux_rows, n14_pb_rows)):
        for sk in scalar_keys_pb:
            d = abs(mine_r[sk] - float(req(ref_r, sk)))
            max_row_diff_pb = max(max_row_diff_pb, d)
            if idx_r == 2 and sk in ("E_over_B_353", "psi_TB_353_deg", "psi_EB_353_deg"):
                partB_primary_diffs[f"m1p15_{sk}_diff"] = d
        for ck in ("TT_353", "TE_353", "TB_353", "EE_353", "EB_353", "BB_353"):
            d = abs(mine_r["cov_353_TEB_entries"][ck] - float(req(ref_r, "cov_353_TEB_entries", ck)))
            max_row_diff_pb = max(max_row_diff_pb, d)
    partB_primary_diffs["max_all_3rows_scalars_and_cov353_diff"] = float(max_row_diff_pb)
    max_partB_primary_diff = float(max(partB_primary_diffs.values()))
    n14_quad = float(req(n14_pb, "quadratic_scaling_ratio_full_over_half"))
    quad_diff_latent_ulp = abs(quad_ratio_latent - n14_quad)
    quad_diff_blocks = abs(quad_ratio_blocks - n14_quad)
    partB_diffs = dict(partB_primary_diffs)
    partB_diffs["quadratic_scaling_ratio_diff_blocks"] = float(quad_diff_blocks)
    partB_diffs["quadratic_scaling_ratio_diff_latent_1ulp_cond"] = float(quad_diff_latent_ulp)
    max_partB_diff = max(max_partB_primary_diff, quad_diff_blocks)

    # -------------------------------------------------------------------------
    # 3.2 RAW SACC ACT DR6.02 SINGLE-PASS AUDIT:
    #     (a) All 3 Joint n=1590 Conventions & Raw BIC Crossing Harmonization (0.152593)
    #     (b) 4 ACT Noiseless Recoveries (act_eb_795, act_joint_1590 x {0.3, 5.0 deg})
    #     (c) ACT Self-Ref [1000.5, 3500.5] 1650x1650 Max Omitted |corr| = 0.04720
    #     (d) Exact Per-Array Raw SACC ACT Peak Indices (3-10 / 4-10) & Odd/Even Splits
    # -------------------------------------------------------------------------
    sacc_path = DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits"
    cmb_act = load_act_theory()
    act_arrays = ["dr6_pa4_f220", "dr6_pa5_f090", "dr6_pa5_f150", "dr6_pa6_f090", "dr6_pa6_f150"]
    lmin_t1 = {
        "dr6_pa4_f220": 1000.5,
        "dr6_pa5_f090": 1000.5,
        "dr6_pa5_f150": 800.5,
        "dr6_pa6_f090": 1000.5,
        "dr6_pa6_f150": 600.5,
    }
    arr_idx = {a: i for i, a in enumerate(act_arrays)}

    def _strip_s(tr: str) -> Tuple[str, str]:
        return (tr[:-3], tr[-2:]) if (tr.endswith("_s0") or tr.endswith("_s2")) else (tr, "")

    with fits.open(sacc_path, memmap=True) as hdul:
        win_th: Dict[int, Dict[str, np.ndarray]] = {}
        for hdu in hdul:
            if hdu.name == "window:Bandpower":
                wid = int(hdu.header["SACCNAME"])
                we = np.asarray(hdu.data["values"], dtype=np.int64)
                W = np.asarray(hdu.data["weight"], dtype=np.float64)
                v = (we >= 0) & (we < cmb_act["EE"].size)
                win_th[wid] = {k: (W[v, :].T @ cmb_act[k][we[v]]) for k in ("EE", "BB", "TE")}
                del we, W

        dp_recs: List[Tuple[int, str, str, str, float, float, float, float, float]] = []
        idx_cursor = 0
        for hi in range(143, 150):
            hdu = hdul[hi]
            dtype = hdu.name.split("data:", 1)[1] if "data:" in hdu.name else hdu.name
            d = hdu.data
            n_r = len(d)
            tr0s = d["tracer_0"]
            tr1s = d["tracer_1"]
            vals = np.asarray(d["value"], dtype=np.float64)
            ells = np.asarray(d["ell"], dtype=np.float64)
            wids = np.asarray(d["window"], dtype=np.int64)
            wis = np.asarray(d["window_ind"], dtype=np.int64)
            for k in range(n_r):
                t0_s = str(tr0s[k]).strip()
                t1_s = str(tr1s[k]).strip()
                wt = win_th[int(wids[k])]
                wi = int(wis[k])
                dp_recs.append((
                    idx_cursor + k, dtype, t0_s, t1_s, float(vals[k]), float(ells[k]),
                    float(wt["EE"][wi]), float(wt["BB"][wi]), float(wt["TE"][wi]),
                ))
            idx_cursor += n_r
        del win_th
    gc.collect()

    ee_rows_s2: Dict[str, List[Tuple[int, float, float]]] = {a: [] for a in act_arrays}
    ee_rows_t1: Dict[str, List[Tuple[int, float, float]]] = {a: [] for a in act_arrays}
    sel_eb795: List[Tuple[int, int, int, str, float, float, float, float]] = []
    sel_j1590: List[Tuple[int, int, int, str, float, float, float, float]] = []
    # For ACT self-ref 1650x1650: map (dtype, a0, a1, ell) -> gidx
    sr_gidx_map: Dict[Tuple[str, str, str, float], int] = {}
    # For ACT per-array odd/even (cl_eb auto-array, lmin <= ell <= 3000.5)
    act_auto_eb_3000: Dict[str, List[Tuple[int, float, float, float]]] = {a: [] for a in act_arrays}

    for gidx, dtype, t0_s, t1_s, val, ell, th_ee, th_bb, th_te in dp_recs:
        a0, s0 = _strip_s(t0_s)
        a1, s1 = _strip_s(t1_s)
        if a0 not in arr_idx or a1 not in arr_idx:
            continue
        i0, i1 = arr_idx[a0], arr_idx[a1]
        if dtype in ("cl_ee", "cl_bb", "cl_eb", "cl_be") and 1000.5 <= ell <= 3500.5:
            sr_gidx_map[(dtype, a0, a1, ell)] = gidx
        if dtype == "cl_ee" and a0 == a1:
            if 1000.5 <= ell <= 3000.5:
                ee_rows_s2[a0].append((gidx, val, th_ee))
            if lmin_t1[a0] <= ell <= 4000.5:
                ee_rows_t1[a0].append((gidx, val, th_ee))
        if dtype == "cl_eb" and a0 == a1 and lmin_t1[a0] <= ell <= 3000.5:
            act_auto_eb_3000[a0].append((gidx, ell, val, 2.0 * (th_ee - th_bb)))
        lmin_pair = max(lmin_t1[a0], lmin_t1[a1])
        if ell < lmin_pair or ell > 4000.5:
            continue
        if dtype == "cl_eb":
            rec = (gidx, i0, i1, "EB", val, th_ee, th_bb, th_te)
            sel_eb795.append(rec)
            sel_j1590.append(rec)
        elif dtype == "cl_be":
            rec = (gidx, i1, i0, "EB", val, th_ee, th_bb, th_te)
            sel_eb795.append(rec)
            sel_j1590.append(rec)
        elif dtype == "cl_0b":
            if s0 == "s0" and s1 == "s2":
                sel_j1590.append((gidx, i0, i1, "TB", val, th_ee, th_bb, th_te))
            elif s0 == "s2" and s1 == "s0":
                sel_j1590.append((gidx, i1, i0, "TB", val, th_ee, th_bb, th_te))

    assert len(sel_eb795) == 795 and len(sel_j1590) == 1590

    # Collect 1650 self-ref indices across 30 bins in [1000.5, 3500.5] x 55 observables/bin
    sr_ells = sorted({ell for (dt, a0, a1, ell) in sr_gidx_map if dt == "cl_ee" and a0 == "dr6_pa4_f220" and a1 == "dr6_pa4_f220"})
    assert len(sr_ells) == 30, f"Expected 30 ACT self-ref bins in [1000.5, 3500.5], got {len(sr_ells)}"
    g_1650: List[int] = []
    bin_1650: List[int] = []
    pairs_5 = [(i, j) for i in range(5) for j in range(i, 5)]
    for loc_b, ell_b in enumerate(sr_ells):
        for i, j in pairs_5:
            a_i, a_j = act_arrays[i], act_arrays[j]
            dts = ("cl_ee", "cl_bb", "cl_eb") if i == j else ("cl_ee", "cl_bb", "cl_eb", "cl_be")
            for dt in dts:
                g_1650.append(sr_gidx_map[(dt, a_i, a_j, ell_b)])
                bin_1650.append(loc_b)
    assert len(g_1650) == 1650
    g_arr_1650 = np.array(g_1650, dtype=np.int64)
    bin_arr_1650 = np.array(bin_1650, dtype=np.int64)

    idx_795 = np.array([r[0] for r in sel_eb795], dtype=np.int64)
    idx_1590 = np.array([r[0] for r in sel_j1590], dtype=np.int64)

    with fits.open(sacc_path, memmap=True) as hdul:
        cov_full = np.array(hdul[150].data, dtype=np.float64)
        n_c = cov_full.shape[0]
        for r0 in range(0, n_c, 512):
            r1 = min(r0 + 512, n_c)
            for c0 in range(r0, n_c, 512):
                c1 = min(c0 + 512, n_c)
                avg = 0.5 * (cov_full[r0:r1, c0:c1] + cov_full[c0:c1, r0:r1].T)
                cov_full[r0:r1, c0:c1] = avg
                if r0 != c0:
                    cov_full[c0:c1, r0:r1] = avg.T

        cov_795 = cov_full[np.ix_(idx_795, idx_795)].copy()
        cov_1590 = cov_full[np.ix_(idx_1590, idx_1590)].copy()
        cov_1650 = cov_full[np.ix_(g_arr_1650, g_arr_1650)].copy()

        def _compute_peff(rows_map: Dict[str, List[Tuple[int, float, float]]]) -> Dict[str, float]:
            out_p: Dict[str, float] = {}
            for a in act_arrays:
                rs = rows_map[a]
                ix = np.array([r[0] for r in rs], dtype=np.int64)
                y_ee = np.array([r[1] for r in rs], dtype=np.float64)
                t_ee = np.array([r[2] for r in rs], dtype=np.float64)
                C_ee = 0.5 * (cov_full[np.ix_(ix, ix)] + cov_full[np.ix_(ix, ix)].T)
                num = float(t_ee @ linalg.solve(C_ee, y_ee, assume_a="pos"))
                den = float(t_ee @ linalg.solve(C_ee, t_ee, assume_a="pos"))
                out_p[a.replace("dr6_", "")] = math.sqrt(num / den)
            return out_p

        peff_s2 = _compute_peff(ee_rows_s2)
        peff_t1 = _compute_peff(ee_rows_t1)

        act_oe_covs: Dict[str, np.ndarray] = {}
        for a in act_arrays:
            ix = np.array([r[0] for r in act_auto_eb_3000[a]], dtype=np.int64)
            C_a = cov_full[np.ix_(ix, ix)].copy()
            act_oe_covs[a] = 0.5 * (C_a + C_a.T)

        del cov_full
    gc.collect()

    # (c) ACT Self-Ref 1650x1650 Inter-Bin Correlation Audit
    cov_1650 = 0.5 * (cov_1650 + cov_1650.T)
    std_1650 = np.sqrt(np.diag(cov_1650))
    corr_1650 = cov_1650 / np.outer(std_1650, std_1650)
    inter_mask = bin_arr_1650[:, None] != bin_arr_1650[None, :]
    abs_inter = np.abs(corr_1650[inter_mask])
    sr_max_corr = float(np.max(abs_inter))
    sr_p99_corr = float(np.quantile(abs_inter, 0.99))
    sr_med_corr = float(np.median(abs_inter))
    n12_sr_max = float(req(j2, "conditional_coverage_unified", "act_dr6_500MC", "act_selfref_block_disclosure", "max_omitted_inter_bin_abs_corr"))
    del cov_1650, corr_1650, abs_inter

    # (a) & (b) ACT 1590 Joint Fit across ALL 3 Conventions + 4 Noiseless Recoveries
    cov_795 = 0.5 * (cov_795 + cov_795.T)
    cov_1590 = 0.5 * (cov_1590 + cov_1590.T)
    L_795 = linalg.cholesky(cov_795, lower=True)
    L_1590 = linalg.cholesky(cov_1590, lower=True)

    def _act_pred_jac(g5: np.ndarray, recs: List[Tuple], peff_v: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        n_r = len(recs)
        pred = np.empty(n_r, dtype=np.float64)
        J = np.zeros((n_r, 5), dtype=np.float64)
        for k, (_, i0, i1, kind, _, th_ee, th_bb, th_te) in enumerate(recs):
            if kind == "EB":
                p_sc = peff_v[i0] * peff_v[i1]
                c0, s0 = math.cos(2.0 * g5[i0]), math.sin(2.0 * g5[i0])
                c1, s1 = math.cos(2.0 * g5[i1]), math.sin(2.0 * g5[i1])
                pred[k] = p_sc * (c0 * s1 * th_ee - s0 * c1 * th_bb)
                J[k, i0] += p_sc * (-2.0 * s0 * s1 * th_ee - 2.0 * c0 * c1 * th_bb)
                J[k, i1] += p_sc * (2.0 * c0 * c1 * th_ee + 2.0 * s0 * s1 * th_bb)
            else:
                p_sc = peff_v[i1]
                c1, s1 = math.cos(2.0 * g5[i1]), math.sin(2.0 * g5[i1])
                pred[k] = p_sc * (s1 * th_te)
                J[k, i1] += p_sc * (2.0 * c1 * th_te)
        return pred, J

    def _fit_act_5arr(y_vec: np.ndarray, L_chol: np.ndarray, recs: List[Tuple], peff_v: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        g5 = np.zeros(5, dtype=np.float64)
        bnd = 22.0 * DEG2RAD
        for _ in range(25):
            pred, J = _act_pred_jac(g5, recs, peff_v)
            rw = linalg.solve_triangular(L_chol, y_vec - pred, lower=True)
            Jw = linalg.solve_triangular(L_chol, J, lower=True)
            step = linalg.solve(Jw.T @ Jw, Jw.T @ rw, assume_a="pos")
            g5 = np.clip(g5 + step, -bnd, bnd)
            if float(np.max(np.abs(step))) < 1e-14:
                break
        _, Jf = _act_pred_jac(g5, recs, peff_v)
        Jw = linalg.solve_triangular(L_chol, Jf, lower=True)
        C5 = linalg.inv(Jw.T @ Jw)
        return g5 * RAD2DEG, C5 * (RAD2DEG ** 2)

    peff_s2_v = np.array([peff_s2[a.replace("dr6_", "")] for a in act_arrays], dtype=np.float64)
    peff_t1_v = np.array([peff_t1[a.replace("dr6_", "")] for a in act_arrays], dtype=np.float64)
    peff_raw_v = np.ones(5, dtype=np.float64)

    act_recoveries = []
    for est_lbl, recs_u, L_u in (("act_eb_795", sel_eb795, L_795), ("act_joint_1590", sel_j1590, L_1590)):
        for b_inj in (0.3, 5.0):
            y_inj, _ = _act_pred_jac(np.full(5, b_inj * DEG2RAD), recs_u, peff_s2_v)
            g5_rec, _ = _fit_act_5arr(y_inj, L_u, recs_u, peff_s2_v)
            err_b = float(np.max(np.abs(g5_rec - b_inj)))
            act_recoveries.append({
                "estimator": est_lbl,
                "sky_variant": "noiseless_CMB",
                "beta_inj_deg": float(b_inj),
                "beta_rec_deg": float(np.mean(g5_rec)),
                "abs_err_deg": err_b,
                "branch_flip": bool(err_b > 1e-8),
            })

    y_1590 = np.array([r[4] for r in sel_j1590], dtype=np.float64)
    murphy_sig = np.array([0.09, 0.09, 0.09, 0.11, 0.11], dtype=np.float64)

    def _eval_act_conv(peff_v: np.ndarray) -> Dict[str, Any]:
        g5, C5 = _fit_act_5arr(y_1590, L_1590, sel_j1590, peff_v)
        ones5 = np.ones(5, dtype=np.float64)

        def _gls(rho_i: float) -> Tuple[float, float, float]:
            R = np.full((5, 5), rho_i, dtype=np.float64)
            np.fill_diagonal(R, 1.0)
            R[1, 2] = R[2, 1] = max(0.90, rho_i)
            R[3, 4] = R[4, 3] = max(0.90, rho_i)
            Ctot = C5 + np.outer(murphy_sig, murphy_sig) * R
            Cinv_1 = linalg.solve(Ctot, ones5, assume_a="pos")
            Cinv_g = linalg.solve(Ctot, g5, assume_a="pos")
            var_b = 1.0 / float(ones5 @ Cinv_1)
            b_hat = float(ones5 @ Cinv_g) * var_b
            s_b = math.sqrt(var_b)
            return b_hat, s_b, b_hat / s_b

        b0, s0, z0 = _gls(0.0)
        b50, s50, z50 = _gls(0.50)
        tau = 0.30
        b10_50 = (1.0 / math.sqrt(1.0 + (tau / s50) ** 2)) * math.exp(0.5 * (z50 ** 2) * (tau ** 2) / (s50 ** 2 + tau ** 2))
        ln1590 = math.log(1590.0)
        rho_exact = float(optimize.brentq(lambda r: ln1590 - (_gls(r)[2] ** 2), 0.0, 0.90, xtol=1e-14))
        rho_round4_bug = float(optimize.brentq(lambda r: round(ln1590 - (_gls(r)[2] ** 2), 4), 0.0, 0.90, xtol=1e-12))
        return {
            "rho0_beta_deg": float(b0),
            "rho0_sigma_deg": float(s0),
            "rho0_Z": float(z0),
            "BIC_crossing_exact": float(rho_exact),
            "BIC_crossing_round4_artifact": float(rho_round4_bug),
            "rho0p50_beta_deg": float(b50),
            "rho0p50_sigma_deg": float(s50),
            "rho0p50_Z": float(z50),
            "B10_tau0p30_rho0p50": float(b10_50),
        }

    act_convs = {
        "raw_peff_eq_1": _eval_act_conv(peff_raw_v),
        "seat2_peff_1000p5_3000p5": _eval_act_conv(peff_s2_v),
        "seat5_table1_sensitivity_4000p5": _eval_act_conv(peff_t1_v),
    }

    # Cross-check raw ACT BIC crossing vs N1-4 and N1-2
    raw_cross_mine = act_convs["raw_peff_eq_1"]["BIC_crossing_exact"]
    raw_cross_n14 = float(req(j4, "W5_2_raw_ACT_BIC_harmonization", "conventions", "raw_peff_eq_1_authoritative", "BIC_crossing_rho_inter_exact"))
    raw_cross_n12 = float(req(j2, "act_calibration_ranges", "raw_uncalibrated_peff_eq_1", "naive_dBIC_zero_crossing_rho_inter"))
    cal_cross_mine = act_convs["seat2_peff_1000p5_3000p5"]["BIC_crossing_exact"]
    cal_cross_n12 = float(req(j2, "act_calibration_ranges", "peff_calibrated_1000p5_3000p5", "naive_dBIC_zero_crossing_rho_inter"))
    cal_cross_n14 = float(req(j4, "W5_2_raw_ACT_BIC_harmonization", "conventions", "seat2_peff_1000p5_3000p5", "BIC_crossing_rho_inter_exact"))

    # (d) Exact Per-Array Raw SACC ACT Peak Indices (3-10 / 4-10) & Odd/Even Splits
    act_peak_audit: Dict[str, Any] = {}
    max_act_oe_diff_vs_n13 = 0.0
    all_act_peaks_match_n13_n14 = True
    n13_act_oe = req(j3, "module4_priority6_act_sacc", "act_odd_even_shared_5mode_sacc")
    n14_act_pk = req(j4, "W5_3_adversarial_prearm_targets", "Target_3D_HiLLiPoP_100Ax100B_1deg_and_ACT_Peaks", "act_dr6_raw_sacc_peak_indices")

    for a in act_arrays:
        rs = sorted(act_auto_eb_3000[a], key=lambda x: x[1])
        es = np.array([r[1] for r in rs], dtype=np.float64)
        ys = np.array([r[2] for r in rs], dtype=np.float64)
        ts = np.array([r[3] for r in rs], dtype=np.float64)
        # Re-align cov if sorting changed order (raw SACC is already sorted, verify explicitly)
        if not np.all(np.diff([r[1] for r in act_auto_eb_3000[a]]) > 0):
            ord_idx = np.argsort([r[1] for r in act_auto_eb_3000[a]])
            Cs = act_oe_covs[a][np.ix_(ord_idx, ord_idx)]
        else:
            Cs = act_oe_covs[a]
        k_phys = np.round((es - 395.0) / 304.5).astype(int) + 2
        m_ev = (k_phys % 2 == 0)
        m_od = (k_phys % 2 == 1)
        all_k = sorted(set(int(k) for k in k_phys))
        ev_k = sorted(set(int(k) for k in k_phys[m_ev]))
        od_k = sorted(set(int(k) for k in k_phys[m_od]))

        L_a = linalg.cholesky(Cs, lower=True)
        yw = linalg.solve_triangular(L_a, ys, lower=True)
        x_a = es / 1500.0
        B5_a = np.column_stack([np.ones_like(x_a), x_a ** (-0.42), x_a ** (-1.0), x_a, (x_a ** (-0.42)) * np.log(x_a)])
        Bw = linalg.solve_triangular(L_a, B5_a, lower=True)
        Qa, _ = linalg.qr(Bw, mode="economic")
        yw_p = yw - Qa @ (Qa.T @ yw)

        te_w = linalg.solve_triangular(L_a, ts * m_ev, lower=True)
        to_w = linalg.solve_triangular(L_a, ts * m_od, lower=True)
        te_p = te_w - Qa @ (Qa.T @ te_w)
        to_p = to_w - Qa @ (Qa.T @ to_w)

        A2 = np.column_stack([te_p, to_p])
        C2 = linalg.inv(A2.T @ A2)
        p2 = C2 @ (A2.T @ yw_p)
        z5 = float((p2[0] - p2[1]) / math.sqrt(C2[0, 0] + C2[1, 1] - 2.0 * C2[0, 1]))

        A2u = np.column_stack([te_w, to_w])
        C2u = linalg.inv(A2u.T @ A2u)
        p2u = C2u @ (A2u.T @ yw)
        zu = float((p2u[0] - p2u[1]) / math.sqrt(C2u[0, 0] + C2u[1, 1] - 2.0 * C2u[0, 1]))

        # 1-deg uniform injection on exhaustive ACT partition
        y1w = linalg.solve_triangular(L_a, ts * (1.0 * DEG2RAD), lower=True)
        y1p = y1w - Qa @ (Qa.T @ y1w)
        p2_1 = (C2 @ (A2.T @ y1p)) * RAD2DEG
        contrast_1deg = float(p2_1[0] - p2_1[1])

        ref3 = req(n13_act_oe, a)
        ref4 = req(n14_act_pk, a.replace("dr6_", ""))
        if (
            ev_k != req(ref3, "even_peak_indices")
            or od_k != req(ref3, "odd_peak_indices")
            or ev_k != req(ref4, "even_peaks")
            or od_k != req(ref4, "odd_peaks")
            or int(len(es)) != int(req(ref3, "n_bins_total"))
        ):
            all_act_peaks_match_n13_n14 = False

        max_act_oe_diff_vs_n13 = max(
            max_act_oe_diff_vs_n13,
            abs(float(p2u[0] * RAD2DEG) - float(req(ref3, "unfilt_even_deg"))),
            abs(float(p2u[1] * RAD2DEG) - float(req(ref3, "unfilt_odd_deg"))),
            abs(zu - float(req(ref3, "unfilt_even_minus_odd_z"))),
            abs(float(p2[0] * RAD2DEG) - float(req(ref3, "even_peaks_deg"))),
            abs(float(p2[1] * RAD2DEG) - float(req(ref3, "odd_peaks_deg"))),
            abs(z5 - float(req(ref3, "even_minus_odd_z"))),
        )
        act_peak_audit[a] = {
            "ell_min_obs": float(es[0]),
            "ell_max_obs": float(es[-1]),
            "n_bins": int(len(es)),
            "n_even": int(np.sum(m_ev)),
            "n_odd": int(np.sum(m_od)),
            "all_peak_indices": all_k,
            "even_peak_indices": ev_k,
            "odd_peak_indices": od_k,
            "peak_range_str": f"{min(all_k)}-{max(all_k)}",
            "unfilt_even_deg": float(p2u[0] * RAD2DEG),
            "unfilt_odd_deg": float(p2u[1] * RAD2DEG),
            "unfilt_z": zu,
            "filt5_even_deg": float(p2[0] * RAD2DEG),
            "filt5_odd_deg": float(p2[1] * RAD2DEG),
            "filt5_z": z5,
            "uniform_1deg_contrast_deg": contrast_1deg,
        }

    del cov_795, cov_1590, L_795, L_1590, act_oe_covs
    gc.collect()

    print(
        f"  [Block 3] CE-1B PartA max_diff={max_partA_diff:.3e} (SNR={snr_ana_intdf:.9f}, MC={snr_mc_ind:.6f}), "
        f"PartB max_diff={max_partB_diff:.3e} (g81={g_twist_81:.12f}, psiTB={aux_rows[2]['psi_TB_353_deg']:.9f}, "
        f"E/B={aux_rows[2]['E_over_B_353']:.9f}, inc={twist_inc_pp:.9f} pp); "
        f"ACT raw cross={raw_cross_mine:.9f}, selfref max|corr|={sr_max_corr:.5f} ({time.perf_counter()-t0:.2f}s)"
    )
    return {
        "runtime_sec": round(time.perf_counter() - t0, 3),
        "ce1b_part_A_clean_room": {
            "norm_1b": float(norm_1b),
            "min_eig_noiseless_8x8": float(min_eig_8x8),
            "df_int_all_23_bins_match_n14": bool(df_int_all_match),
            "stacked_SNR_analytic_intdf": float(snr_ana_intdf),
            "stacked_SNR_analytic_floatdf": float(snr_ana_floatdf),
            "stacked_SNR_analytic_fd_intdf": float(snr_ana_fd_intdf),
            "stacked_SNR_wishart_independent_seed202612315": float(snr_mc_ind),
            "median_sigma_analytic_deg": float(med_sig_ana_deg),
            "median_sigma_wishart_independent_deg": float(med_sig_mc_deg),
            "max_fd_vs_closed_sigma_diff_deg": float(max_fd_vs_closed_sig_diff),
            "diffs_vs_N1_4": partA_diffs,
            "max_deterministic_diff_vs_N1_4": float(max_partA_diff),
            "matches_N1_4_lt_1e12": bool(max_partA_diff < 1e-12 and df_int_all_match),
        },
        "ce1b_part_B_clean_room": {
            "g_twist_81": float(g_twist_81),
            "psi_TB_353_deg": float(aux_rows[2]["psi_TB_353_deg"]),
            "E_over_B_353": float(aux_rows[2]["E_over_B_353"]),
            "twist_decorr_increment_pp": float(twist_inc_pp),
            "quadratic_scaling_ratio_latent": float(quad_ratio_latent),
            "quadratic_scaling_ratio_blocks": float(quad_ratio_blocks),
            "max_latent_vs_explicit_M12_diff": float(max_lat_vs_exp_M12),
            "twist_scan_rows": aux_rows,
            "diffs_vs_N1_4": partB_diffs,
            "max_primary_diagnostics_diff_vs_N1_4": float(max_partB_primary_diff),
            "max_deterministic_diff_vs_N1_4": float(max_partB_diff),
            "matches_N1_4_lt_1e12": bool(
                max_partB_primary_diff < 1e-12
                and max_lat_vs_exp_M12 < 1e-14
                and quad_diff_blocks < 1e-12
                and quad_diff_latent_ulp < 1e-9
            ),
        },
        "raw_sacc_act_harmonization": {
            "conventions": act_convs,
            "raw_crossing_diff_vs_N1_4": float(abs(raw_cross_mine - raw_cross_n14)),
            "raw_crossing_diff_vs_N1_2": float(abs(raw_cross_mine - raw_cross_n12)),
            "cal_crossing_diff_vs_N1_2": float(abs(cal_cross_mine - cal_cross_n12)),
            "cal_crossing_diff_vs_N1_4": float(abs(cal_cross_mine - cal_cross_n14)),
            "raw_crossing_harmonized_0p152593_verified": bool(
                abs(raw_cross_mine - 0.15259281721328624) < 1e-8
                and abs(raw_cross_mine - raw_cross_n14) < 1e-9
                and abs(raw_cross_mine - raw_cross_n12) < 1e-9
            ),
        },
        "raw_sacc_act_selfref_1650": {
            "n_blocks": 30,
            "block_dim": 55,
            "full_submatrix_dim": 1650,
            "max_omitted_inter_bin_abs_corr": float(sr_max_corr),
            "p99_omitted_inter_bin_abs_corr": float(sr_p99_corr),
            "median_omitted_inter_bin_abs_corr": float(sr_med_corr),
            "abs_diff_vs_N1_2": float(abs(sr_max_corr - n12_sr_max)),
            "verified_0p04720": bool(abs(sr_max_corr - 0.047196231341764636) < 1e-7 and abs(sr_max_corr - n12_sr_max) < 1e-12),
        },
        "raw_sacc_act_peaks_and_odd_even": {
            "all_5_arrays_peak_sets_match_N1_3_and_N1_4": bool(all_act_peaks_match_n13_n14),
            "max_odd_even_diff_vs_N1_3": float(max_act_oe_diff_vs_n13),
            "arrays": act_peak_audit,
        },
        "act_noiseless_recoveries": act_recoveries,
    }


# =============================================================================
# BLOCK 4: INDEPENDENT SCIENTIFIC SPOT-CHECKS OF N1-2 & N1-3 WAVE-5
# =============================================================================
def _build_physical_psd_noiseless_sky(
    model: str,
    beta_deg: float,
    alphas_deg: np.ndarray,
    raw_bundle: Dict[str, Any],
) -> Dict[str, Any]:
    n_bins = 48
    ell_c = raw_bundle["ell_centers"]
    T_b = raw_bundle["dust_tmpl_raw"]
    d217_ee = raw_bundle["dust217_ee_raw"]
    d217_bb = raw_bundle["dust217_bb_raw"]
    cmb_ee = raw_bundle["cmb_ee_raw"]
    cmb_bb = raw_bundle["cmb_bb_raw"]
    f1_6 = raw_bundle["sed1_raw"]
    f2_6 = raw_bundle["sed2_raw"]
    f1_3 = np.array([f1_6[0], f1_6[2], f1_6[4]], dtype=np.float64)
    f2_3 = np.array([f2_6[0], f2_6[2], f2_6[4]], dtype=np.float64)
    F3_blk = linalg.block_diag(np.column_stack([f1_3, f2_3]), np.column_stack([f1_3, f2_3]))
    F6_blk = linalg.block_diag(np.column_stack([f1_6, f2_6]), np.column_stack([f1_6, f2_6]))

    beta = beta_deg * DEG2RAD
    c2b, s2b = math.cos(2.0 * beta), math.sin(2.0 * beta)
    Rb = np.array([[c2b, -s2b], [s2b, c2b]], dtype=np.float64)
    a_rad = alphas_deg * DEG2RAD
    R12 = np.block([[np.diag(np.cos(2.0 * a_rad)), -np.diag(np.sin(2.0 * a_rad))],
                    [np.diag(np.sin(2.0 * a_rad)), np.diag(np.cos(2.0 * a_rad))]])

    non_psd_6 = 0
    non_psd_12 = 0
    min_sky6 = float("inf")
    min_sky12 = float("inf")
    obs_noiseless = np.zeros((n_bins, 60), dtype=np.float64)
    pairs = raw_bundle["pairs"]

    for b in range(n_bins):
        E11 = max(float(d217_ee[b]), 0.30 * float(T_b[b]))
        B11 = max(float(d217_bb[b]), 0.165 * float(T_b[b]) * ((float(ell_c[b]) / 80.0) ** (-0.12)))
        if model == "H1":
            E22, B22, S11, S22, S12, A12 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        elif model == "H2":
            E22, B22, S11, S22, S12, A12 = 0.0, 0.0, 0.02785 * float(T_b[b]), 0.0, 0.0, 0.0
        elif model == "H3":
            E22, B22 = 0.10 * E11, 0.10 * B11
            S11, S22, S12, A12 = 0.02785 * float(T_b[b]), 0.002 * float(T_b[b]), 0.005 * float(T_b[b]), 0.003 * float(T_b[b])
        else:
            raise ValueError(model)

        M_lat = np.array([
            [E11, 0.0, S11, S12 + A12],
            [0.0, E22, S12 - A12, S22],
            [S11, S12 - A12, B11, 0.0],
            [S12 + A12, S22, 0.0, B22],
        ], dtype=np.float64)
        M_lat = 0.5 * (M_lat + M_lat.T)
        C_fg6 = 0.5 * (F3_blk @ M_lat @ F3_blk.T + (F3_blk @ M_lat @ F3_blk.T).T)
        C_cmb2 = Rb @ np.diag([float(cmb_ee[b]), float(cmb_bb[b])]) @ Rb.T
        C_cmb6 = np.block([
            [C_cmb2[0, 0] * np.ones((3, 3)), C_cmb2[0, 1] * np.ones((3, 3))],
            [C_cmb2[1, 0] * np.ones((3, 3)), C_cmb2[1, 1] * np.ones((3, 3))],
        ])
        C_sky6 = 0.5 * ((C_fg6 + C_cmb6) + (C_fg6 + C_cmb6).T)
        ev6 = float(np.min(linalg.eigvalsh(C_sky6)))
        min_sky6 = min(min_sky6, ev6)
        if ev6 < -1e-9:
            non_psd_6 += 1

        C_fg12 = F6_blk @ M_lat @ F6_blk.T
        C_cmb12 = np.block([
            [C_cmb2[0, 0] * np.ones((6, 6)), C_cmb2[0, 1] * np.ones((6, 6))],
            [C_cmb2[1, 0] * np.ones((6, 6)), C_cmb2[1, 1] * np.ones((6, 6))],
        ])
        C_sky12 = R12 @ (C_fg12 + C_cmb12) @ R12.T
        C_sky12 = 0.5 * (C_sky12 + C_sky12.T)
        ev12 = float(np.min(linalg.eigvalsh(C_sky12)))
        min_sky12 = min(min_sky12, ev12)
        if ev12 < -1e-9:
            non_psd_12 += 1

        for ip, (i, j) in enumerate(pairs):
            obs_noiseless[b, 4 * ip + 0] = C_sky12[i, j]
            obs_noiseless[b, 4 * ip + 1] = C_sky12[6 + i, 6 + j]
            obs_noiseless[b, 4 * ip + 2] = C_sky12[i, 6 + j]
            obs_noiseless[b, 4 * ip + 3] = C_sky12[6 + i, j]

    return {
        "non_psd_bins_6x6": int(non_psd_6),
        "non_psd_bins_12x12": int(non_psd_12),
        "min_eig_sky_6x6": float(min_sky6),
        "min_eig_sky_12x12": float(min_sky12),
        "obs_noiseless": obs_noiseless,
    }


def audit_seat2_unified_solver_ast() -> Dict[str, Any]:
    """AST-verifies seat-2/wave5_closeout.py has ZERO multistart/toggle split in fit_production."""
    src = (PROJECT_ROOT / "seat-2/wave5_closeout.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    fit_prod_args: List[str] = []
    fit_prod_found = False
    class_has_multistart_arg = False
    fit_prod_calls: List[Dict[str, Any]] = []

    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef) and node.name == "UnifiedBoundedProfileEngine":
            for item in node.body:
                if isinstance(item, ast.FunctionDef):
                    arg_names = [a.arg for a in item.args.args]
                    if any("multistart" in a.lower() for a in arg_names):
                        class_has_multistart_arg = True
                    if item.name == "fit_production":
                        fit_prod_found = True
                        fit_prod_args = arg_names
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Attribute) and node.func.attr == "fit_production":
                fit_prod_calls.append({
                    "lineno": int(node.lineno),
                    "n_pos_args": len(node.args),
                    "kw_args": [k.arg for k in node.keywords],
                })

    all_calls_unified = (
        fit_prod_found
        and fit_prod_args == ["self", "obs_override"]
        and (not class_has_multistart_arg)
        and len(fit_prod_calls) >= 2
        and all(
            c["n_pos_args"] == 0 and set(c["kw_args"]).issubset({"obs_override"})
            for c in fit_prod_calls
        )
    )
    return {
        "fit_production_found": bool(fit_prod_found),
        "fit_production_args": fit_prod_args,
        "class_has_multistart_arg": bool(class_has_multistart_arg),
        "n_fit_production_calls": len(fit_prod_calls),
        "fit_production_calls": fit_prod_calls,
        "zero_multistart_toggle_split_verified": bool(all_calls_unified),
    }


def verify_all_246_clopper_pearson_and_counts_in_j2(j2: Dict[str, Any]) -> Dict[str, Any]:
    """
    HARDENED audit of ALL 246 Clopper-Pearson 95% CIs, ALL event-count & feasibility
    inequalities, AND total non-convergences across all 13,000 MC fits in Seat 2 Wave-5 JSON.
    """
    checked = 0
    cp_errors: List[Dict[str, Any]] = []
    count_invariant_errors: List[str] = []
    max_cp_err = 0.0
    max_cov_err = 0.0
    total_mc_fits = 0
    total_non_converged = 0

    def _check_cp(path: str, k: int, n: int, cov: float, cp: List[float]) -> None:
        nonlocal checked, max_cp_err, max_cov_err
        checked += 1
        if n <= 0 or k < 0 or k > n:
            count_invariant_errors.append(f"{path}: invalid binomial (k={k}, n={n})")
            return
        cov_ex = k / float(n)
        d_cov = abs(cov - cov_ex)
        max_cov_err = max(max_cov_err, d_cov)
        lo_ex, hi_ex = clopper_pearson_95(int(k), int(n))
        d_lo = abs(float(cp[0]) - lo_ex)
        d_hi = abs(float(cp[1]) - hi_ex)
        max_cp_err = max(max_cp_err, d_lo, d_hi)
        if d_cov > 1e-12 or d_lo > 1e-10 or d_hi > 1e-10:
            cp_errors.append({
                "path": path, "k": int(k), "n": int(n),
                "cov_json": float(cov), "cov_exact": cov_ex,
                "cp_json": [float(cp[0]), float(cp[1])], "cp_exact": [lo_ex, hi_ex],
            })

    # 1. HiLLiPoP 16 ensembles (8,000 fits, 16 * 7 * 2 = 224 CP intervals)
    hp_mc = req(j2, "conditional_coverage_unified", "hillipop_repaired_psd_500MC")
    for cfg_name, cfg_d in hp_mc.items():
        for b_key, b_d in cfg_d.items():
            p_base = f"hillipop/{cfg_name}/{b_key}"
            n_mc = int(req(b_d, "n_mc"))
            ev = req(b_d, "event_counts")
            nc = int(req(ev, "num_non_converged"))
            bh = int(req(ev, "num_boundary_hit"))
            npd = int(req(ev, "num_non_pd_Fdeb"))
            ovlp = int(req(ev, "num_overlap_nonpd_with_nonconv_or_bnd"))
            n_ci = int(req(ev, "num_converged_interior"))
            n_pd = int(req(ev, "num_pd_converged_interior"))
            total_mc_fits += n_mc
            total_non_converged += nc

            # Exact event-count & inclusion-exclusion feasibility inequalities
            if not (0 <= nc <= n_mc and 0 <= bh <= n_mc and 0 <= npd <= n_mc):
                count_invariant_errors.append(f"{p_base}: out-of-range event counts nc={nc}, bh={bh}, npd={npd}, n_mc={n_mc}")
            if not (max(0, n_mc - nc - bh) <= n_ci <= n_mc - max(nc, bh)):
                count_invariant_errors.append(f"{p_base}: impossible conv_interior={n_ci} given nc={nc}, bh={bh}, n_mc={n_mc}")
            if not (0 <= ovlp <= min(npd, n_mc - n_ci)):
                count_invariant_errors.append(f"{p_base}: impossible overlap={ovlp} given npd={npd}, n_mc-n_ci={n_mc - n_ci}")
            if n_pd != n_ci - (npd - ovlp) or not (0 <= n_pd <= n_ci <= n_mc - nc):
                count_invariant_errors.append(f"{p_base}: impossible pd_conv_interior={n_pd} given n_ci={n_ci}, npd={npd}, ovlp={ovlp}, nc={nc}")
            if nc + bh + npd < n_mc - n_pd:
                count_invariant_errors.append(f"{p_base}: union bound violated nc+bh+npd={nc+bh+npd} < n_mc-n_pd={n_mc-n_pd}")

            fam_specs = [
                ("naive_Fobs_uncond_500", n_mc, n_ci),
                ("naive_Fdeb_cond_PD", n_pd, n_pd),
                ("godambe_rand_cond_PD", n_pd, n_pd),
                ("godambe_rand_uncond_strict_500", n_mc, n_pd),
                ("godambe_rand_uncond_psd_fallback_500", n_mc, n_ci),
                ("godambe_fixed_cond_PD", n_pd, n_pd),
                ("godambe_fixed_uncond_strict_500", n_mc, n_pd),
            ]
            for fam, exp_den, exp_elig in fam_specs:
                blk = req(b_d, fam)
                n_val = int(req(blk, "n_valid_draws"))
                n_den = int(req(blk, "n_denom"))
                k68 = int(req(blk, "k_cov68"))
                k95 = int(req(blk, "k_cov95"))
                if n_den != exp_den:
                    count_invariant_errors.append(f"{p_base}/{fam}: n_denom={n_den} != expected {exp_den}")
                if n_val != exp_elig or n_val > n_mc - nc:
                    count_invariant_errors.append(f"{p_base}/{fam}: n_valid_draws={n_val} != expected {exp_elig} (max {n_mc - nc})")
                if not (0 <= k68 <= k95 <= n_val <= n_den) or k95 > n_mc - nc:
                    count_invariant_errors.append(
                        f"{p_base}/{fam}: impossible coverage counts k68={k68}, k95={k95}, n_val={n_val}, n_den={n_den}, max_conv={n_mc - nc}"
                    )
                _check_cp(f"{p_base}/{fam}.cov68", k68, n_den, float(req(blk, "cov68")), req(blk, "cov68_cp95"))
                _check_cp(f"{p_base}/{fam}.cov95", k95, n_den, float(req(blk, "cov95")), req(blk, "cov95_cp95"))

    # 2. ACT 10 ensembles (5,000 fits, 10 * 2 = 20 CP intervals)
    act_mc = req(j2, "conditional_coverage_unified", "act_dr6_500MC")
    act_rows_iter: List[Tuple[str, Dict[str, Any]]] = []
    for est_key in ("act_eb_795_murphy", "act_joint_1590_headline_murphy"):
        est_d = req(act_mc, est_key)
        for rho_key, rho_d in est_d.items():
            for b_key, b_d in rho_d.items():
                act_rows_iter.append((f"act/{est_key}/{rho_key}/{b_key}", b_d))
    sr_d = req(act_mc, "act_selfref_1000_3500")
    for b_key, b_d in sr_d.items():
        act_rows_iter.append((f"act/act_selfref_1000_3500/{b_key}", b_d))

    for p_base, b_d in act_rows_iter:
        n_mc = int(req(b_d, "n_mc"))
        ev = req(b_d, "event_counts")
        nc = int(req(ev, "num_non_converged"))
        bh = int(req(ev, "num_boundary_hit"))
        npd = int(req(ev, "num_non_pd_Fdeb"))
        n_ci = int(req(ev, "num_converged_interior"))
        n_val = int(req(b_d, "n_valid_draws"))
        n_den = int(req(b_d, "n_denom"))
        k68 = int(req(b_d, "k_cov68"))
        k95 = int(req(b_d, "k_cov95"))
        total_mc_fits += n_mc
        total_non_converged += nc

        if not (0 <= nc <= n_mc and 0 <= bh <= n_mc and 0 <= npd <= n_mc):
            count_invariant_errors.append(f"{p_base}: out-of-range ACT event counts nc={nc}, bh={bh}, npd={npd}, n_mc={n_mc}")
        if not (max(0, n_mc - nc - bh) <= n_ci <= n_mc - max(nc, bh)):
            count_invariant_errors.append(f"{p_base}: impossible ACT conv_interior={n_ci} given nc={nc}, bh={bh}, n_mc={n_mc}")
        if n_den != n_mc:
            count_invariant_errors.append(f"{p_base}: ACT n_denom={n_den} != n_mc={n_mc}")
        if not (0 <= n_val <= n_ci <= n_mc - nc):
            count_invariant_errors.append(f"{p_base}: impossible ACT n_valid_draws={n_val} vs conv_interior={n_ci}, n_mc-nc={n_mc-nc}")
        if nc + bh + npd < n_mc - n_val:
            count_invariant_errors.append(f"{p_base}: ACT union bound violated nc+bh+npd={nc+bh+npd} < n_mc-n_val={n_mc-n_val}")
        if not (0 <= k68 <= k95 <= n_val <= n_mc - nc):
            count_invariant_errors.append(
                f"{p_base}: impossible ACT coverage counts k68={k68}, k95={k95}, n_val={n_val}, max_conv={n_mc - nc}"
            )
        _check_cp(f"{p_base}.cov68", k68, n_den, float(req(b_d, "cov68")), req(b_d, "cov68_cp95"))
        _check_cp(f"{p_base}.cov95", k95, n_den, float(req(b_d, "cov95")), req(b_d, "cov95_cp95"))

    # 3. LoLLiPoP 1000-MC Wishart (2 CP intervals -> total 224 + 20 + 2 = 246!)
    lol_mc = req(j2, "lollipop_wishart_diagnostic", "controlled_1000MC_wishart")
    n_lol = int(req(lol_mc, "n_mc"))
    n_den_lol = int(req(lol_mc, "pivot_T_n_denom"))
    k68_lol = int(req(lol_mc, "pivot_T_k_cov68"))
    k95_lol = int(req(lol_mc, "pivot_T_k_cov95"))
    if n_den_lol != n_lol or not (0 <= k68_lol <= k95_lol <= n_den_lol):
        count_invariant_errors.append(f"lollipop_1000MC: impossible counts k68={k68_lol}, k95={k95_lol}, n_den={n_den_lol}, n_mc={n_lol}")
    _check_cp("lollipop_1000MC.cov68", k68_lol, n_den_lol, float(req(lol_mc, "pivot_T_cov68")), req(lol_mc, "pivot_T_cov68_cp95"))
    _check_cp("lollipop_1000MC.cov95", k95_lol, n_den_lol, float(req(lol_mc, "pivot_T_cov95")), req(lol_mc, "pivot_T_cov95_cp95"))

    return {
        "total_mc_fits": int(total_mc_fits),
        "total_non_converged": int(total_non_converged),
        "n_cp_intervals_checked": int(checked),
        "n_cp_errors": len(cp_errors),
        "n_count_invariant_errors": len(count_invariant_errors),
        "max_cp_endpoint_err": float(max_cp_err),
        "max_cov_ratio_err": float(max_cov_err),
        "cp_errors": cp_errors[:10],
        "count_invariant_errors": count_invariant_errors[:10],
    }


def run_block4_spotchecks_n1_2_and_n1_3(
    raw_bundle: Dict[str, Any],
    b2_lol_rec: List[Dict[str, Any]],
    b3_act_rec: List[Dict[str, Any]],
    j2: Dict[str, Any],
    md2: str,
    j3: Dict[str, Any],
    md3: str,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 4] Independent Scientific Spot-Checks of N1-2 & N1-3 Wave-5...")

    # =========================================================================
    # A. N1-2 WAVE-5 SPOT-CHECKS
    # =========================================================================
    # A1. AST unified-solver policy audit
    ast_audit = audit_seat2_unified_solver_ast()

    # A2. Independent 0/48 PSD sky check + 18/18 noiseless recovery (including BOTH H3 5 deg cases)
    alphas_h0_deg = np.array(
        [0.1097667677726206, -0.04188349794933985, 0.4415506495112858,
         0.4245512082135084, 0.3337503446425752, 0.32705398921342854],
        dtype=np.float64,
    )
    psd_all_zero = True
    for model in ("H1", "H2", "H3"):
        for b_deg in (0.0, 0.28):
            g_psd = _build_physical_psd_noiseless_sky(model, b_deg, alphas_h0_deg, raw_bundle)
            if g_psd["non_psd_bins_6x6"] != 0 or g_psd["non_psd_bins_12x12"] != 0:
                psd_all_zero = False

    rec_rows: List[Dict[str, Any]] = []
    max_rec_err_deg = 0.0
    max_h3_5deg_err = 0.0
    n_flips = 0
    for model in ("H1", "H2", "H3"):
        eng = IndependentProfileEngine(
            raw_bundle["pairs"], 6, raw_bundle["obs_raw"], raw_bundle["cov_raw"],
            raw_bundle["cmb_ee_raw"], raw_bundle["cmb_bb_raw"],
            raw_bundle["sed1_raw"], raw_bundle["sed2_raw"], raw_bundle["dust_tmpl_raw"],
            None, model,
        )
        for sky_var, sky_model in (("zero_dust_EB", "H1"), ("physical_PSD_dust_EB", model)):
            for b_inj in (0.3, 5.0):
                sky = _build_physical_psd_noiseless_sky(sky_model, b_inj, alphas_h0_deg, raw_bundle)
                th_opt, ev_opt, conv = eng.optimize_bounded_zero_init(obs_override=sky["obs_noiseless"], angle_bound_deg=22.0)
                b_rec = float(th_opt[6] * RAD2DEG)
                err_b = abs(b_rec - b_inj)
                err_a = float(np.max(np.abs(th_opt[:6] * RAD2DEG - alphas_h0_deg)))
                flip = bool(err_b > 1e-8 or not conv)
                if flip:
                    n_flips += 1
                max_rec_err_deg = max(max_rec_err_deg, err_b)
                if model == "H3" and b_inj == 5.0:
                    max_h3_5deg_err = max(max_h3_5deg_err, err_b)
                rec_rows.append({
                    "estimator": f"HiLLiPoP_prior_free_{model}",
                    "sky_variant": sky_var,
                    "beta_inj_deg": float(b_inj),
                    "beta_rec_deg": b_rec,
                    "abs_err_deg": float(err_b),
                    "max_alpha_err_deg": float(err_a),
                    "kkt_grad_scaled": float(ev_opt["kkt_grad_scaled"]),
                    "converged": bool(conv),
                    "branch_flip": flip,
                })
    for r_l in b2_lol_rec:
        max_rec_err_deg = max(max_rec_err_deg, r_l["abs_err_deg"])
        if r_l["branch_flip"]:
            n_flips += 1
        rec_rows.append(r_l)
    for r_a in b3_act_rec:
        max_rec_err_deg = max(max_rec_err_deg, r_a["abs_err_deg"])
        if r_a["branch_flip"]:
            n_flips += 1
        rec_rows.append(r_a)

    # A3. Independent Verification of Codex's 4-Channel H1 Theorem 3.2 Nonlinear Counterexample
    pairs_4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    deg20 = math.radians(20.0)
    c20, s20 = math.cos(deg20), math.sin(deg20)
    S_cmb_ce = np.diag([2.0, 1.0])
    S_fg0_ce = np.diag([1.0, 1.0 + c20])

    def _R_spin2(ang_rad: float) -> np.ndarray:
        c, s = math.cos(2.0 * ang_rad), math.sin(2.0 * ang_rad)
        return np.array([[c, -s], [s, c]], dtype=np.float64)

    Y_ce = _R_spin2(5.0 * DEG2RAD) @ S_cmb_ce @ _R_spin2(5.0 * DEG2RAD).T + S_fg0_ce
    obs_ce = np.zeros(24, dtype=np.float64)
    for ip in range(6):
        obs_ce[4 * ip:4 * ip + 4] = [Y_ce[0, 0], Y_ce[1, 1], Y_ce[0, 1], Y_ce[1, 0]]

    eng_4ch = IndependentProfileEngine(
        pairs_4, 4, obs_ce[None, :], np.eye(24)[None, :, :],
        np.array([2.0]), np.array([1.0]), np.ones(4), np.zeros(4), np.array([1.0]),
        None, "H1",
    )
    e_beta5 = np.array([0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
    thm32_ce_rows: List[Dict[str, Any]] = []
    thm32_all_ok = True
    for a_deg in (0.0, 0.001, 0.1, 1.0, 2.0):
        a_r = a_deg * DEG2RAD
        b_r = 0.25 * math.asin(s20 * math.cos(4.0 * a_r))
        S_fg_a = _R_spin2(a_r).T @ Y_ce @ _R_spin2(a_r) - _R_spin2(b_r) @ S_cmb_ce @ _R_spin2(b_r).T
        th_a = np.array([a_r, a_r, a_r, a_r, b_r], dtype=np.float64)
        ev_a = eng_4ch.eval_all(th_a, full_matrices=True)
        chi2_a = float(ev_a["chi2"])
        F_a = ev_a["F_obs_data"]
        evals_a, evecs_a = linalg.eigh(F_a)
        rk_F = int(np.sum(evals_a > 1e-11 * max(float(evals_a[-1]), 1.0)))
        V_F = evecs_a[:, evals_a > 1e-11 * max(float(evals_a[-1]), 1.0)]
        proj_F = float(linalg.norm(e_beta5 - V_F @ (V_F.T @ e_beta5)))

        # Direct Jacobian SVD (independent of F = J^T J squaring)
        J_a = ev_a["J"][:, 0, :].T  # (12, 5)
        _, sv_J, Vt_J = linalg.svd(J_a, full_matrices=False)
        rk_J = int(np.sum(sv_J > 1e-12 * sv_J[0]))
        V_J = Vt_J[:rk_J, :].T
        proj_J = float(linalg.norm(e_beta5 - V_J @ (V_J.T @ e_beta5)))

        bp_a = -(s20 * math.sin(4.0 * a_r)) / math.cos(4.0 * b_r)
        proj_ana = abs(bp_a) / math.sqrt(4.0 + bp_a * bp_a)
        pd_diag = bool(S_fg_a[0, 0] > 0.0 and S_fg_a[1, 1] > 0.0 and abs(S_fg_a[0, 1]) < 1e-14)
        if not (chi2_a < 1e-30 and rk_F == 4 and rk_J == 4 and pd_diag and abs(proj_J - proj_ana) < 1e-13):
            thm32_all_ok = False
        thm32_ce_rows.append({
            "common_alpha_deg": float(a_deg),
            "beta_deg": float(b_r * RAD2DEG),
            "S_fg_diag": [float(S_fg_a[0, 0]), float(S_fg_a[1, 1])],
            "S_fg_offdiag_abs": float(abs(S_fg_a[0, 1])),
            "S_fg_strictly_pd": pd_diag,
            "profile_chi2": chi2_a,
            "fisher_rank": rk_F,
            "jacobian_rank": rk_J,
            "param_dim": 5,
            "e_beta_proj_res_eigh": proj_F,
            "e_beta_proj_res_svd": proj_J,
            "e_beta_proj_res_analytic": float(proj_ana),
        })

    # Verify 3-bin achromatic F=1 example (det = -4, rank 6/6) & logical wording repair in md2
    C_3 = np.array([1.0, 2.0, 1.0])
    G_3 = np.array([1.0, 1.0, 2.0])
    t_3 = np.array([1.0, 1.0, 1.0])
    det_3bin = float(linalg.det(np.column_stack([2.0 * (C_3 + G_3), 2.0 * C_3, t_3])))
    J3_rows = []
    for b in range(3):
        for i, j in pairs_4:
            rS = np.zeros(6)
            rS[i] = rS[j] = C_3[b] + G_3[b]
            rS[4] = 2.0 * C_3[b]
            rS[5] = t_3[b]
            J3_rows.append(rS)
            rA = np.zeros(6)
            rA[i] = -(C_3[b] + G_3[b])
            rA[j] = +(C_3[b] + G_3[b])
            J3_rows.append(rA)
    F3_mat = np.asarray(J3_rows).T @ np.asarray(J3_rows)
    rk_3bin = int(np.sum(linalg.eigvalsh(F3_mat) > 1e-10))
    wording_3bin_fixed = ("INSUFFICIENT for" in md2) and ("not necessary for beta non-identifiability" not in md2.replace("Retracts Wave 4's inverted phrase '1 in span(F) is not necessary for beta non-identifiability'", ""))

    # A4. 0/13,000 MC non-convergences & ALL 246/246 exact Clopper-Pearson CIs
    cp_and_mc_audit = verify_all_246_clopper_pearson_and_counts_in_j2(j2)

    # =========================================================================
    # B. N1-3 WAVE-5 SPOT-CHECKS
    # =========================================================================
    # B1. Corrected 0.5x Circular-Complex Gaussian Low-Band RMS (0.0002937 deg)
    f_dust_t1 = np.array([0.088, 0.214, 1.000], dtype=np.float64)

    def _sim_t1_rms(var_factor: float, seed: int, n_draws: int = 2000) -> Dict[str, float]:
        rng = np.random.default_rng(seed)
        ls = np.arange(30, 150, dtype=np.float64)
        n_eff = float(0.65 * np.sum(2.0 * ls + 1.0))  # 14040.0
        S_C, S_D = 2.0, 2.5
        tot_var = S_C * S_D / n_eff
        c_std = math.sqrt(var_factor * tot_var)
        cd = rng.normal(0.0, c_std, size=n_draws) + 1j * rng.normal(0.0, c_std, size=n_draws)

        def _phi(br: float) -> np.ndarray:
            em, ep = np.exp(-2j * br), np.exp(+2j * br)
            H01 = S_C + f_dust_t1[0] * f_dust_t1[1] * S_D + em * f_dust_t1[1] * cd + ep * f_dust_t1[0] * np.conj(cd)
            H12 = S_C + f_dust_t1[1] * f_dust_t1[2] * S_D + em * f_dust_t1[2] * cd + ep * f_dust_t1[1] * np.conj(cd)
            H20 = S_C + f_dust_t1[2] * f_dust_t1[0] * S_D + em * f_dust_t1[0] * cd + ep * f_dust_t1[2] * np.conj(cd)
            return np.angle(H01 * H12 * H20) * RAD2DEG

        phi0 = _phi(0.0)
        dphi = _phi(0.28 * DEG2RAD) - phi0
        return {
            "n_eff_modes": n_eff,
            "rms_phi0_deg": float(np.std(phi0)),
            "rms_dphi_deg": float(np.std(dphi)),
            "emp_var_ratio": float(np.mean(np.abs(cd) ** 2) / tot_var),
        }

    t1c_exact_same_seed = _sim_t1_rms(0.5, seed=20261231, n_draws=2000)
    t1c_exact_ind_seed = _sim_t1_rms(0.5, seed=202612399, n_draws=4000)
    t1c_bug_2x = _sim_t1_rms(1.0, seed=20261231, n_draws=2000)
    n13_rms_low = float(req(j3, "module1_priority7_theorem1_repair", "test_1C_finite_sky_chance_correlation_floor", "bands", "dust_band_30_150", "rms_beta_leak_dphi_deg"))
    n14_rms_low = float(req(j3, "module1_priority7_theorem1_repair", "test_1C_finite_sky_chance_correlation_floor", "wave4_bug_audit_contrast", "wave5_corrected_low_band_rms_dphi_deg"))

    # Also verify Theorem 1B (1001 angles)
    max_w1b_err = 0.0
    min_eig_1b = float("inf")
    for br in np.linspace(0.0, math.pi, 1001):
        z = complex(math.cos(2.0 * br), math.sin(2.0 * br))
        M_1b = np.array([[z + 0.5, -1.0, -1.0, 1.0], [z, 1.0, 0.0, 0.0], [z, 0.0, 1.0, 0.0]], dtype=np.complex128)
        H_1b = np.conj(M_1b) @ M_1b.T
        min_eig_1b = min(min_eig_1b, float(np.min(linalg.eigvalsh(H_1b))))
        max_w1b_err = max(max_w1b_err, abs(H_1b[0, 1] * H_1b[1, 2] * H_1b[2, 0] - 0.25))

    # B2. Raw HiLLiPoP 100Ax100B 1 deg Uniform Linear Acoustic Injection (+0.055556 deg) & 6-Pair Odd/Even
    CL = raw_bundle["CL_fits"]
    ERR = raw_bundle["ERR_fits"]
    pr3 = raw_bundle["pr3"]
    ells_hp = np.arange(50, 1491, dtype=np.float64)
    x_hp = ells_hp / 600.0
    t_hp = 2.0 * (pr3["EE"][50:1491] - pr3["BB"][50:1491])
    m_ev = ((ells_hp >= 300) & (ells_hp <= 500)) | ((ells_hp >= 900) & (ells_hp <= 1100))
    m_od = ((ells_hp >= 600) & (ells_hp <= 800)) | ((ells_hp >= 1200) & (ells_hp <= 1400))
    m_out = ~(m_ev | m_od)
    B5_hp = np.column_stack([np.ones_like(x_hp), x_hp ** (-0.42), x_hp ** (-1.0), x_hp, (x_hp ** (-0.42)) * np.log(x_hp)])

    def _pair_eb_sym(plist: List[Tuple[int, int]]) -> Tuple[np.ndarray, np.ndarray]:
        ys = [0.5 * (CL[(i, j)][5, 50:1491] + CL[(j, i)][5, 50:1491]) for i, j in plist]
        vs = [0.25 * (ERR[(i, j)][5, 50:1491] ** 2 + ERR[(j, i)][5, 50:1491] ** 2) for i, j in plist]
        return np.mean(ys, axis=0), np.sqrt(np.sum(vs, axis=0)) / float(len(plist))

    pair_defs_6 = [
        ("100Ax100B", [(0, 1)]),
        ("143Ax143B", [(2, 3)]),
        ("217Ax217B", [(4, 5)]),
        ("100x143_coadd", [(0, 2), (0, 3), (1, 2), (1, 3)]),
        ("143x217_coadd", [(2, 4), (2, 5), (3, 4), (3, 5)]),
        ("100x217_coadd", [(0, 4), (0, 5), (1, 4), (1, 5)]),
    ]
    hp_1deg_audit: Dict[str, Any] = {}
    hp_oe_max_diff_vs_n13 = 0.0
    n13_oe_map = {req(r, "pair"): r for r in req(j3, "module5_priority6_hillipop_odd_even", "real_data_reconciled", "pairs_6_table")}
    n13_inj_map = req(j3, "module5_priority6_hillipop_odd_even", "real_data_reconciled", "uniform_1deg_linear_acoustic_injection_audit", "hillipop_pairs")

    y_1deg_full = t_hp * (1.0 * DEG2RAD)
    for pname, plist in pair_defs_6:
        y_p, e_p = _pair_eb_sym(plist)
        inv_e = 1.0 / e_p
        Q_oe, _ = linalg.qr(B5_hp * inv_e[:, None], mode="economic")
        P_oe = np.eye(len(ells_hp)) - Q_oe @ Q_oe.T
        tw_ev = P_oe @ ((t_hp * m_ev) * inv_e)
        tw_od = P_oe @ ((t_hp * m_od) * inv_e)
        tw_out = P_oe @ ((t_hp * m_out) * inv_e)

        # 2-param real data + 1-deg injection
        A2 = np.column_stack([tw_ev, tw_od])
        C2 = linalg.inv(A2.T @ A2)
        b2_real = C2 @ (A2.T @ (P_oe @ (y_p * inv_e)))
        g5_ev, g5_od = float(b2_real[0] * RAD2DEG), float(b2_real[1] * RAD2DEG)
        z5_real = (g5_ev - g5_od) / (math.sqrt(float(C2[0, 0] + C2[1, 1] - 2.0 * C2[0, 1])) * RAD2DEG)

        b2_1 = (C2 @ (A2.T @ (P_oe @ (y_1deg_full * inv_e)))) * RAD2DEG
        c2_1_contrast = float(b2_1[0] - b2_1[1])

        # 3-param complement-window control on 1-deg injection
        A3 = np.column_stack([tw_ev, tw_od, tw_out])
        C3 = linalg.inv(A3.T @ A3)
        b3_1 = (C3 @ (A3.T @ (P_oe @ (y_1deg_full * inv_e)))) * RAD2DEG
        c3_1_contrast = float(b3_1[0] - b3_1[1])

        # Unfiltered real data
        w_p = inv_e ** 2
        gu_ev = float(np.sum(w_p[m_ev] * t_hp[m_ev] * y_p[m_ev]) / np.sum(w_p[m_ev] * t_hp[m_ev] ** 2)) * RAD2DEG
        gu_od = float(np.sum(w_p[m_od] * t_hp[m_od] * y_p[m_od]) / np.sum(w_p[m_od] * t_hp[m_od] ** 2)) * RAD2DEG

        ref_oe = n13_oe_map[pname]
        ref_inj = req(n13_inj_map, pname)
        hp_oe_max_diff_vs_n13 = max(
            hp_oe_max_diff_vs_n13,
            abs(gu_ev - float(req(ref_oe, "unfiltered_even24_deg"))),
            abs(gu_od - float(req(ref_oe, "unfiltered_odd35_deg"))),
            abs(g5_ev - float(req(ref_oe, "filt5_even24_deg"))),
            abs(g5_od - float(req(ref_oe, "filt5_odd35_deg"))),
            abs(z5_real - float(req(ref_oe, "filt5_z_nom"))),
            abs(float(b2_1[0]) - float(req(ref_inj, "filt5_even_deg"))),
            abs(float(b2_1[1]) - float(req(ref_inj, "filt5_odd_deg"))),
            abs(c2_1_contrast - float(req(ref_inj, "filt5_contrast_deg"))),
        )
        hp_1deg_audit[pname] = {
            "filt5_1deg_even_deg": float(b2_1[0]),
            "filt5_1deg_odd_deg": float(b2_1[1]),
            "filt5_1deg_contrast_deg": c2_1_contrast,
            "ctrl3_1deg_even_deg": float(b3_1[0]),
            "ctrl3_1deg_odd_deg": float(b3_1[1]),
            "ctrl3_1deg_contrast_deg": c3_1_contrast,
        }

    # B3. Raw Eskilt 2023 S_5 check (+0.290434 +/- 0.071366 deg, Z = +4.06962)
    esk = np.load(DATA_ROOT / "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy")
    eb_esk_cl = np.asarray(esk[0] if esk.shape[0] == 2 else esk[:, 0], dtype=np.float64)
    err_esk_cl = np.asarray(esk[1] if esk.shape[0] == 2 else esk[:, 1], dtype=np.float64)
    ell_c_esk = np.arange(51, 1490, 20, dtype=np.float64) + 9.5
    fac_esk = ell_c_esk * (ell_c_esk + 1.0) / (2.0 * math.pi)
    y_esk, sig_esk = eb_esk_cl * fac_esk, err_esk_cl * fac_esk
    t_esk = 2.0 * np.array([
        float(np.mean(pr3["EE"][51 + 20 * k:71 + 20 * k] - pr3["BB"][51 + 20 * k:71 + 20 * k]))
        for k in range(72)
    ], dtype=np.float64)
    x_esk = ell_c_esk / 600.0
    B5_esk = np.column_stack([np.ones_like(x_esk), x_esk ** (-0.42), x_esk ** (-1.0), x_esk, (x_esk ** (-0.42)) * np.log(x_esk)])
    inv_s = 1.0 / sig_esk
    Q_e, _ = linalg.qr(B5_esk * inv_s[:, None], mode="economic")
    P_e = np.eye(72) - Q_e @ Q_e.T
    tw_e = P_e @ (t_esk * inv_s)
    den_e = float(tw_e @ tw_e)
    w_ac_e = (P_e @ tw_e) * inv_s / den_e
    esk_g_deg = float(w_ac_e @ y_esk) * RAD2DEG
    esk_s_deg = (1.0 / math.sqrt(den_e)) * RAD2DEG
    esk_z = esk_g_deg / esk_s_deg

    # B4. Removal of obsolete conjugation prose & Erler attribution in seat-3/wave5_closeout_report.md
    obsolete_conj_hits = [
        pat for pat in ("conjugate convention", "P_i P_j^*", "uses the conjugate")
        if pat.lower() in md3.lower()
    ]
    unified_orient_present = ("H_ij = E[P_i^* P_j]" in md3) and ("Seats N1-3, N1-4, and N1-5" in md3)
    erler_ok = ("Erler et al." in md3) and ("1809.06446" in md3) and ("Remazeilles" not in md3)

    print(
        f"  [Block 4] N1-2 AST unified={ast_audit['zero_multistart_toggle_split_verified']}, "
        f"18/18 rec max_err={max_rec_err_deg:.3e} (H3 5deg={max_h3_5deg_err:.3e}), "
        f"4ch H1 CE={thm32_all_ok}, MC nonConv={cp_and_mc_audit['total_non_converged']}/{cp_and_mc_audit['total_mc_fits']}, "
        f"CP={cp_and_mc_audit['n_cp_intervals_checked']} (max_err={cp_and_mc_audit['max_cp_endpoint_err']:.1e}); "
        f"N1-3 0.5x RMS={t1c_exact_same_seed['rms_dphi_deg']:.7f}, 100AB 1deg={hp_1deg_audit['100Ax100B']['filt5_1deg_contrast_deg']:+.6f}, "
        f"obsolete_conj={len(obsolete_conj_hits)} ({time.perf_counter()-t0:.2f}s)"
    )
    return {
        "runtime_sec": round(time.perf_counter() - t0, 3),
        "n1_2_spotchecks": {
            "unified_solver_ast_audit": ast_audit,
            "psd_0_of_48_all_6_cases": bool(psd_all_zero),
            "noiseless_recovery_18": {
                "n_cases": len(rec_rows),
                "branch_flips": int(n_flips),
                "max_abs_err_all18_deg": float(max_rec_err_deg),
                "max_abs_err_h3_5deg": float(max_h3_5deg_err),
                "rows": rec_rows,
            },
            "theorem_3_2_codex_4ch_h1_ce": {
                "all_5_points_verified": bool(thm32_all_ok),
                "analytic_d2beta_da2_at_0_rad_inv": float(-4.0 * math.tan(deg20)),
                "rows": thm32_ce_rows,
                "three_bin_achromatic_det": float(det_3bin),
                "three_bin_achromatic_rank": int(rk_3bin),
                "logical_wording_repaired": bool(wording_3bin_fixed),
            },
            "mc_and_clopper_pearson_audit": cp_and_mc_audit,
        },
        "n1_3_spotchecks": {
            "theorem1_circular_complex_0p5x": {
                "same_seed_20261231": t1c_exact_same_seed,
                "independent_seed_202612399": t1c_exact_ind_seed,
                "wave4_doubled_bug_contrast": t1c_bug_2x,
                "ratio_exact_over_bug": float(t1c_exact_same_seed["rms_dphi_deg"] / t1c_bug_2x["rms_dphi_deg"]),
                "abs_diff_vs_N1_3_same_seed": float(abs(t1c_exact_same_seed["rms_dphi_deg"] - n13_rms_low)),
                "abs_diff_vs_N1_3_contrast_field": float(abs(t1c_exact_same_seed["rms_dphi_deg"] - n14_rms_low)),
                "thm1B_1001angles_max_abs_W_minus_quarter": float(max_w1b_err),
                "thm1B_1001angles_min_eig_H": float(min_eig_1b),
            },
            "hillipop_1deg_injection_and_oddeven": {
                "max_abs_diff_vs_N1_3_all_6_pairs": float(hp_oe_max_diff_vs_n13),
                "100Ax100B_2param_even_deg": float(hp_1deg_audit["100Ax100B"]["filt5_1deg_even_deg"]),
                "100Ax100B_2param_odd_deg": float(hp_1deg_audit["100Ax100B"]["filt5_1deg_odd_deg"]),
                "100Ax100B_2param_contrast_deg": float(hp_1deg_audit["100Ax100B"]["filt5_1deg_contrast_deg"]),
                "100Ax100B_3param_contrast_deg": float(hp_1deg_audit["100Ax100B"]["ctrl3_1deg_contrast_deg"]),
                "all_6_pairs": hp_1deg_audit,
            },
            "eskilt_2023_S5_independent": {
                "gamma_ac_deg": float(esk_g_deg),
                "sigma_ac_deg": float(esk_s_deg),
                "z_ac": float(esk_z),
            },
            "obsolete_conjugation_prose_removed": bool(len(obsolete_conj_hits) == 0 and unified_orient_present),
            "obsolete_conjugation_hits": obsolete_conj_hits,
            "erler_2019_attribution_ok": bool(erler_ok),
        },
    }


# =============================================================================
# BLOCK 5 (PRIORITY 3 / BLOCKER #8): HARDENED STATELESS SCIENTIFIC VERIFIER
#         + 8-CASE CODEX-GRADE IN-MEMORY ADVERSARIAL NEGATIVE-CONTROL SUITE
# =============================================================================
_NUM_RE = re.compile(r"[+-]?(?:\d+\.\d+|\d+)(?:[eE][+-]?\d+)?")
_FRAC_RE = re.compile(r"(\d+)\s*/\s*(\d+)")


def _split_md_row(line: str) -> List[str]:
    """Splits a Markdown pipe row while respecting BOTH inline `$...$` LaTeX AND `` `...` `` code."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells: List[str] = []
    buf: List[str] = []
    in_math = False
    in_code = False
    for ch in s:
        if ch == "`" and not in_math:
            in_code = not in_code
            buf.append(ch)
        elif ch == "$" and not in_code:
            in_math = not in_math
            buf.append(ch)
        elif ch == "|" and not in_math and not in_code:
            cells.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    cells.append("".join(buf).strip())
    return cells


def _parse_markdown_tables(md_text: str) -> List[Dict[str, Any]]:
    lines = md_text.splitlines()
    tables: List[Dict[str, Any]] = []
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith("|") and ln.endswith("|") and (i + 1 < len(lines)):
            sep = lines[i + 1].strip()
            if sep.startswith("|") and set(sep.replace("|", "").replace(":", "").replace("-", "").strip()) == set():
                headers = _split_md_row(ln)
                rows: List[List[str]] = []
                j = i + 2
                while j < len(lines):
                    rln = lines[j].strip()
                    if not (rln.startswith("|") and rln.endswith("|")):
                        break
                    rows.append(_split_md_row(rln))
                    j += 1
                tables.append({"headers": headers, "rows": rows})
                i = j
                continue
        i += 1
    return tables


def _clean_cell(cell: str) -> str:
    return cell.replace("`", "").replace("**", "").replace("*", "").replace("$", "").strip()


def _extract_floats(cell: str) -> List[float]:
    return [float(m.group(0)) for m in _NUM_RE.finditer(_clean_cell(cell))]


def _extract_fracs(cell: str) -> List[Tuple[int, int]]:
    return [(int(m.group(1)), int(m.group(2))) for m in _FRAC_RE.finditer(_clean_cell(cell))]


def _assert_close_cell(
    mismatches: List[Dict[str, Any]],
    checked_counter: List[int],
    label: str,
    parsed: float,
    expected: float,
    atol: float = 1e-4,
    rtol: float = 0.0,
) -> None:
    checked_counter[0] += 1
    tol = max(atol, rtol * abs(expected))
    if abs(parsed - expected) > tol:
        mismatches.append({
            "cell": label,
            "parsed_report_val": float(parsed),
            "json_val": float(expected),
            "abs_diff": float(abs(parsed - expected)),
            "tol": float(tol),
        })


def _find_table(tables: List[Dict[str, Any]], header_substring: str) -> Dict[str, Any]:
    for t in tables:
        joined = " | ".join(t["headers"])
        if header_substring in joined:
            return t
    raise KeyError(f"Markdown table with header containing {header_substring!r} not found")


def _find_row(table: Dict[str, Any], pred_desc: str, pred_fn) -> List[str]:
    matches = [r for r in table["rows"] if pred_fn(r)]
    if len(matches) != 1:
        raise KeyError(f"Expected exactly 1 row matching {pred_desc!r}, found {len(matches)}")
    return matches[0]


def evaluate_wave5_hardened(
    j2: Dict[str, Any],
    md2: str,
    j3: Dict[str, Any],
    md3: str,
    j4: Dict[str, Any],
    md4: str,
    raw_ref: Dict[str, Any],
) -> Dict[str, Any]:
    """
    HARDENED, pure, stateless, schema-strict scientific verification evaluator for Wave 5.
    Used identically on live Wave-5 artifacts AND on all 8 Codex-grade adversarial negative
    controls (NC1..NC8). Checks EVERY table cell, EVERY k/n displayed denominator token,
    EVERY event-count & feasibility inequality, EVERY recomputed recovery error |beta_rec - beta_inj|,
    ALL 246 Clopper-Pearson intervals, exact CE-1B (<1e-12), exact Percival (<1e-9), AND
    BOTH raw (N1-4 & N1-2) and calibrated (N1-2 & N1-4) ACT BIC crossings!
    """
    mismatches: List[Dict[str, Any]] = []
    physics_failures: List[str] = []
    schema_errors: List[str] = []
    checked = [0]

    try:
        # =====================================================================
        # PART A: SEAT N1-2 WAVE-5 COMPLETE JSON + MARKDOWN HARDENED AUDIT
        # =====================================================================
        t2 = _parse_markdown_tables(md2)

        # A1. Exact 246/246 CP CIs + Event-Count & Feasibility Inequalities + 0/13,000 nonConv
        cp_mc = verify_all_246_clopper_pearson_and_counts_in_j2(j2)
        if cp_mc["n_cp_intervals_checked"] != 246:
            physics_failures.append(f"Seat2 expected 246 CP intervals, got {cp_mc['n_cp_intervals_checked']}")
        if cp_mc["n_cp_errors"] > 0:
            physics_failures.append(f"Seat2 Clopper-Pearson mismatch: {cp_mc['cp_errors'][0]}")
        if cp_mc["n_count_invariant_errors"] > 0:
            physics_failures.append(f"Seat2 event-count/feasibility violation: {cp_mc['count_invariant_errors'][0]}")
        if cp_mc["total_non_converged"] != 0 or cp_mc["total_mc_fits"] != 13000:
            physics_failures.append(f"Seat2 MC convergence invariant failed: nonConv={cp_mc['total_non_converged']}/{cp_mc['total_mc_fits']}")

        # A2. Table S2-T1: 18/18 Noiseless Recovery + RECOMPUTED |beta_rec - beta_inj| Guard!
        tab_rec = _find_table(t2, "Converged / Branch Flip")
        p1_j = req(j2, "priority_1_unified_noiseless_recovery")
        if not bool(req(p1_j, "policy_unified_across_certification_and_mc")):
            physics_failures.append("Seat2 policy_unified_across_certification_and_mc is False")

        def _audit_rec_entry(label: str, dj: Dict[str, Any], row: List[str], check_alpha: bool) -> None:
            b_inj = float(req(dj, "beta_inj_deg"))
            b_rec = float(req(dj, "beta_rec_deg"))
            a_err_stored = float(req(dj, "abs_err_deg"))
            recomp_err = abs(b_rec - b_inj)
            kkt_v = float(req(dj, "kkt_grad_scaled"))
            conv_v = bool(req(dj, "converged"))
            flip_v = bool(req(dj, "branch_flip"))
            # Catch sneaky stale-error corruption (beta_rec mutated while stored abs_err left stale!)
            if abs(recomp_err - a_err_stored) > 1e-10:
                physics_failures.append(
                    f"Seat2 stale recovery abs_err at {label}: |beta_rec - beta_inj|={recomp_err:.6e} != stored {a_err_stored:.6e}"
                )
            if recomp_err > 1e-8 or a_err_stored > 1e-8 or (not conv_v) or flip_v or kkt_v >= 1e-8 or abs(b_rec) > 22.0:
                physics_failures.append(
                    f"Seat2 noiseless recovery failure at {label}: b_rec={b_rec}, recomp_err={recomp_err:.3e}, conv={conv_v}, kkt={kkt_v:.3e}"
                )
            _assert_close_cell(mismatches, checked, f"{label}.inj", _extract_floats(row[2])[0], b_inj, 1e-9)
            _assert_close_cell(mismatches, checked, f"{label}.rec", _extract_floats(row[3])[0], b_rec, 1e-11)
            _assert_close_cell(mismatches, checked, f"{label}.err", _extract_floats(row[4])[0], a_err_stored, 1e-16, 2e-2)
            if check_alpha:
                al_err = float(req(dj, "max_alpha_err_deg"))
                if al_err > 1e-8:
                    physics_failures.append(f"Seat2 alpha recovery error > 1e-8 at {label}: {al_err}")
                _assert_close_cell(mismatches, checked, f"{label}.aerr", _extract_floats(row[5])[0], al_err, 1e-16, 2e-2)
            _assert_close_cell(mismatches, checked, f"{label}.kkt", _extract_floats(row[6])[0], kkt_v, 1e-16, 2e-2)
            if _clean_cell(row[7]) != f"{conv_v} / {flip_v}":
                mismatches.append({"cell": f"{label}.conv_flip", "parsed_report_val": row[7], "json_val": f"{conv_v} / {flip_v}"})
            checked[0] += 1

        hp_rec_j = req(p1_j, "hillipop_prior_free")
        for m in ("H1", "H2", "H3"):
            for sky_lbl, sky_k in (("zero dust EB", "zero_dust_EB"), ("physical PSD dust EB", "physical_PSD_dust_EB")):
                for b_str in ("0.3", "5.0"):
                    dj = req(hp_rec_j, m, f"beta_{b_str}deg_{sky_k}")
                    row = _find_row(
                        tab_rec, f"S2-Rec {m} {sky_lbl} {b_str}",
                        lambda r, m=m, sky_lbl=sky_lbl, b_str=b_str: (
                            _clean_cell(r[0]) == f"HiLLiPoP prior-free {m}"
                            and _clean_cell(r[1]) == sky_lbl
                            and _clean_cell(r[2]) == b_str
                        ),
                    )
                    _audit_rec_entry(f"S2.Rec.{m}.{sky_k}.{b_str}", dj, row, check_alpha=True)
        for b_str in ("0.3", "5.0"):
            dj = req(p1_j, "lollipop_2_30", f"beta_{b_str}deg")
            row = _find_row(tab_rec, f"S2-Rec LoL {b_str}", lambda r, b_str=b_str: ("LoLLiPoP" in _clean_cell(r[0]) and _clean_cell(r[2]) == b_str))
            _audit_rec_entry(f"S2.Rec.LoL.{b_str}", dj, row, check_alpha=False)
        for est in ("act_eb_795", "act_joint_1590"):
            for b_str in ("0.3", "5.0"):
                dj = req(p1_j, "act_dr6", est, f"beta_{b_str}deg")
                row = _find_row(tab_rec, f"S2-Rec {est} {b_str}", lambda r, est=est, b_str=b_str: (_clean_cell(r[0]) == est and _clean_cell(r[2]) == b_str))
                _audit_rec_entry(f"S2.Rec.{est}.{b_str}", dj, row, check_alpha=False)

        # A3. Table S2-T2: Codex 4-Channel H1 Theorem 3.2 Counterexample (5 rows)
        tab_t32 = _find_table(t2, "Off-Diag $|S_{\\rm fg, EB}|$")
        ce_rows_j2 = req(j2, "priority_2_theorem_3_2_repair", "codex_4channel_h1_nonlinear_counterexample", "curve_evaluations")
        for dj in ce_rows_j2:
            a_v = float(req(dj, "common_alpha_deg"))
            row = _find_row(tab_t32, f"S2-Thm32 a={a_v}", lambda r, a_v=a_v: abs(_extract_floats(r[0])[0] - a_v) < 1e-6)
            chi2_v = float(req(dj, "profile_chi2"))
            rk_v = int(req(dj, "jacobian_rank"))
            pr_svd = float(req(dj, "e_beta_proj_res_jacobian_svd"))
            pr_ana = float(req(dj, "e_beta_proj_res_analytic"))
            if chi2_v > 1e-25 or rk_v != 4 or (not bool(req(dj, "S_fg_is_strictly_pd"))) or abs(pr_svd - pr_ana) > 1e-12:
                physics_failures.append(f"Seat2 Thm3.2 4ch H1 CE violation at a={a_v}: chi2={chi2_v}, rk={rk_v}, pr={pr_svd}")
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.beta", _extract_floats(row[1])[0], float(req(dj, "beta_deg")), 1e-8)
            c2 = _extract_floats(row[2])
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.fg0", c2[0], float(req(dj, "S_fg_diag")[0]), 1e-5)
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.fg1", c2[1], float(req(dj, "S_fg_diag")[1]), 1e-5)
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.chi2", _extract_floats(row[4])[0], chi2_v, 1e-30, 5e-2)
            rk_fr = _extract_fracs(row[5])[0]
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.rk_num", rk_fr[0], rk_v, 1e-9)
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.rk_den", rk_fr[1], 5, 1e-9)
            c6 = _extract_floats(row[6])
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.pr_svd", c6[0], pr_svd, 1e-14, 2e-2)
            _assert_close_cell(mismatches, checked, f"S2.T32.{a_v}.pr_ana", c6[1], pr_ana, 1e-14, 2e-2)

        # A4. Table S2-T3: PSD Sky Audit (6 rows)
        tab_psd = _find_table(t2, "Non-PSD `3-freq 6×6`")
        psd_j = req(j2, "psd_sky_audit")
        for m in ("H1", "H2", "H3"):
            for bk in ("beta_0.00deg", "beta_0.28deg"):
                row = _find_row(tab_psd, f"S2-PSD {m} {bk}", lambda r, m=m, bk=bk: (m in _clean_cell(r[0]) and bk in _clean_cell(r[0])))
                dj = req(psd_j, m, bk)
                np6 = int(req(dj, "non_psd_bins_3freq_6x6"))
                np12 = int(req(dj, "non_psd_bins_6map_12x12"))
                e6 = float(req(dj, "min_eig_sky_3freq_6x6_all_48_bins"))
                e12 = float(req(dj, "min_eig_sky_6map_12x12_all_48_bins"))
                if np6 != 0 or np12 != 0 or e6 < -1e-9 or e12 < -1e-9:
                    physics_failures.append(f"Seat2 PSD violation at {m}.{bk}: np6={np6}, np12={np12}, e6={e6}, e12={e12}")
                f1 = _extract_fracs(row[1])[0]
                f2 = _extract_fracs(row[2])[0]
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.np6", f1[0], np6, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.nb6", f1[1], 48, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.np12", f2[0], np12, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.nb12", f2[1], 48, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.e6", _extract_floats(row[3])[0], e6, 1e-16, 2e-3)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.e12", _extract_floats(row[4])[0], e12, 1e-16, 2e-3)

        # A5. Table S2-T4: HiLLiPoP 16-Row Coverage (EVERY cell + EVERY displayed denominator token!)
        tab_hp = _find_table(t2, "Godambe Rand Cond-PD")
        hp_mc = req(j2, "conditional_coverage_unified", "hillipop_repaired_psd_500MC")
        for cfg in (
            "prior_H1_wellspec", "prior_H2_wellspec", "prior_H3_wellspec",
            "prior_H1_misspec_with_PSD_H2_dustEB", "prior_H2_fixed_alpha_ensemble",
            "prior_free_H1_wellspec", "prior_free_H2_wellspec", "prior_free_H3_wellspec",
        ):
            for b_lbl, b_key in (("0.00°", "beta_0.00deg"), ("0.28°", "beta_0.28deg")):
                row = _find_row(tab_hp, f"S2-HP {cfg} {b_lbl}", lambda r, cfg=cfg, b_lbl=b_lbl: (_clean_cell(r[0]) == cfg and _clean_cell(r[1]) == b_lbl))
                dj = req(hp_mc, cfg, b_key)
                ev = req(dj, "event_counts")
                c2 = _extract_floats(row[2])
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.nc", c2[0], int(req(ev, "num_non_converged")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.bh", c2[1], int(req(ev, "num_boundary_hit")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.npd", c2[2], int(req(ev, "num_non_pd_Fdeb")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.ovlp", c2[3], int(req(ev, "num_overlap_nonpd_with_nonconv_or_bnd")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.elig", c2[4], int(req(ev, "num_pd_converged_interior")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.bias", _extract_floats(row[3])[0], float(req(dj, "bias_interior_deg")), 1e-4)

                # Explicit fraction denominator parsing on row[4], row[5], row[6]!
                nv = req(dj, "naive_Fobs_uncond_500")
                fn4 = _extract_fracs(row[4])[0]
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.nv95", _extract_floats(row[4])[0], 100.0 * float(req(nv, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.nvk", fn4[0], int(req(nv, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.nvn_disp", fn4[1], int(req(nv, "n_denom")), 1e-9)

                grc = req(dj, "godambe_rand_cond_PD")
                c5 = _extract_floats(row[5])
                fn5 = _extract_fracs(row[5])[0]
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.c68", c5[0], 100.0 * float(req(grc, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.c95", c5[1], 100.0 * float(req(grc, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.ck95", fn5[0], int(req(grc, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.cn_disp", fn5[1], int(req(grc, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.ccp_lo", c5[4], 100.0 * float(req(grc, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.ccp_hi", c5[5], 100.0 * float(req(grc, "cov95_cp95")[1]), 0.015)

                gru = req(dj, "godambe_rand_uncond_strict_500")
                c6 = _extract_floats(row[6])
                fn6 = _extract_fracs(row[6])[0]
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.u68", c6[0], 100.0 * float(req(gru, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.u95", c6[1], 100.0 * float(req(gru, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uk95", fn6[0], int(req(gru, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.un_disp", fn6[1], int(req(gru, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.ucp_lo", c6[4], 100.0 * float(req(gru, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.ucp_hi", c6[5], 100.0 * float(req(gru, "cov95_cp95")[1]), 0.015)

                c7 = _extract_floats(row[7])
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.pstd", c7[0], float(req(grc, "pull_std")), 1e-3)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.pmad", c7[1], float(req(grc, "pull_mad_sigma")), 1e-3)

        # A6. Table S2-T6: Fixed-vs-Random Sandwich Contrast (4 rows, INCLUDING displayed denominators!)
        tab_fix = _find_table(t2, "Emp. $\\sigma$ vs Med. $\\hat{\\sigma}$")
        fix_mc = req(hp_mc, "prior_H2_fixed_alpha_ensemble")
        for b_key in ("beta_0.00deg", "beta_0.28deg"):
            for lbl, subk in (("Random-cal sandwich", "godambe_rand_uncond_strict_500"), ("Fixed-cal sandwich", "godambe_fixed_uncond_strict_500")):
                row = _find_row(tab_fix, f"S2-Fix {b_key} {lbl}", lambda r, b_key=b_key, lbl=lbl: (b_key in _clean_cell(r[0]) and lbl in _clean_cell(r[0])))
                dj = req(fix_mc, b_key)
                sb = req(dj, subk)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.bias", _extract_floats(row[1])[0], float(req(dj, "bias_interior_deg")), 1e-4)
                c3, f3 = _extract_floats(row[3]), _extract_fracs(row[3])[0]
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.c68", c3[0], 100.0 * float(req(sb, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.k68", f3[0], int(req(sb, "k_cov68")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.n68_disp", f3[1], int(req(sb, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp68_lo", c3[3], 100.0 * float(req(sb, "cov68_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp68_hi", c3[4], 100.0 * float(req(sb, "cov68_cp95")[1]), 0.015)
                c4, f4 = _extract_floats(row[4]), _extract_fracs(row[4])[0]
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.c95", c4[0], 100.0 * float(req(sb, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.k95", f4[0], int(req(sb, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.n95_disp", f4[1], int(req(sb, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp95_lo", c4[3], 100.0 * float(req(sb, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp95_hi", c4[4], 100.0 * float(req(sb, "cov95_cp95")[1]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.pull", _extract_floats(row[5])[0], float(req(sb, "pull_std")), 1e-4)

        # A7. Table S2-T7: ACT 10-Row Coverage — HARDENED! Checks row[2] event counts AND displayed denominators in row[5], row[6]!
        tab_act = _find_table(t2, "ACT DR6 Estimator")
        act_mc = req(j2, "conditional_coverage_unified", "act_dr6_500MC")
        act_row_specs = [
            ("ACT EB+BE n=795", "0.0", "act_eb_795_murphy", "murphy_rho_cross_0.0"),
            ("ACT EB+BE n=795", "0.7", "act_eb_795_murphy", "murphy_rho_cross_0.7"),
            ("ACT Joint Headline n=1590", "0.0", "act_joint_1590_headline_murphy", "murphy_rho_cross_0.0"),
            ("ACT Joint Headline n=1590", "0.7", "act_joint_1590_headline_murphy", "murphy_rho_cross_0.7"),
            ("ACT Self-Ref [1000.5, 3500.5]", None, "act_selfref_1000_3500", None),
        ]
        for lbl, rstr, k1, k2 in act_row_specs:
            for b_lbl, b_key in (("0.00°", "beta_0.00deg"), ("0.28°", "beta_0.28deg")):
                row = _find_row(
                    tab_act, f"S2-ACT {lbl} {rstr} {b_lbl}",
                    lambda r, lbl=lbl, rstr=rstr, b_lbl=b_lbl: (
                        lbl in _clean_cell(r[0])
                        and (rstr is None or f"={rstr})" in _clean_cell(r[0]) or f"={rstr}" in _clean_cell(r[0]))
                        and _clean_cell(r[1]) == b_lbl
                    ),
                )
                dj = req(act_mc, k1, b_key) if k2 is None else req(act_mc, k1, k2, b_key)
                ev = req(dj, "event_counts")
                # Check row[2] event-count column (CLOSES Wave-4 omission noted in Codex R3 §4.8.C!)
                c2 = _extract_floats(row[2])
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.nc", c2[0], int(req(ev, "num_non_converged")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.bh", c2[1], int(req(ev, "num_boundary_hit")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.npd", c2[2], int(req(ev, "num_non_pd_Fdeb")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.bias", _extract_floats(row[3])[0], float(req(dj, "bias_deg")), 1e-4)
                c4 = _extract_floats(row[4])
                emp_k = "emp_std_deg"
                med_k = "median_sigma_godambe_deg" if k2 is None else "median_sigma_deg"
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.emp_s", c4[0], float(req(dj, emp_k)), 1e-4)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.med_s", c4[1], float(req(dj, med_k)), 1e-4)

                # Explicit fraction denominator parsing on row[5] & row[6] (CLOSES Codex R3 §4.8.C Attack #3: 476/500 -> 476/999!)
                c5, f5 = _extract_floats(row[5]), _extract_fracs(row[5])[0]
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.c68", c5[0], 100.0 * float(req(dj, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.k68", f5[0], int(req(dj, "k_cov68")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.n68_disp", f5[1], int(req(dj, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp68_lo", c5[3], 100.0 * float(req(dj, "cov68_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp68_hi", c5[4], 100.0 * float(req(dj, "cov68_cp95")[1]), 0.015)

                c6, f6 = _extract_floats(row[6]), _extract_fracs(row[6])[0]
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.c95", c6[0], 100.0 * float(req(dj, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.k95", f6[0], int(req(dj, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.n95_disp", f6[1], int(req(dj, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp95_lo", c6[3], 100.0 * float(req(dj, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp95_hi", c6[4], 100.0 * float(req(dj, "cov95_cp95")[1]), 0.015)
                pull_k = "pull_std_godambe" if k2 is None else "pull_std"
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.pull", _extract_floats(row[7])[0], float(req(dj, pull_k)), 1e-3)

        # A8. Seat-2 ACT Calibration Crossings (Calibrated 0.138740 + Raw 0.152593) & LoLLiPoP Percival (1.979275)
        cal_j2 = req(j2, "act_calibration_ranges")
        s2_cal_cross = float(req(cal_j2, "peff_calibrated_1000p5_3000p5", "naive_dBIC_zero_crossing_rho_inter"))
        s2_raw_cross = float(req(cal_j2, "raw_uncalibrated_peff_eq_1", "naive_dBIC_zero_crossing_rho_inter"))
        raw_cal_ref = float(req(raw_ref, "act_cal_crossing"))
        raw_unc_ref = float(req(raw_ref, "act_raw_crossing"))
        if abs(s2_cal_cross - raw_cal_ref) > 1e-6:
            physics_failures.append(f"Seat2 calibrated ACT BIC crossing={s2_cal_cross} != raw_ref {raw_cal_ref}")
        if abs(s2_raw_cross - raw_unc_ref) > 1e-6:
            physics_failures.append(f"Seat2 raw ACT BIC crossing={s2_raw_cross} != raw_ref {raw_unc_ref}")

        m_s2_cal = re.search(r"crossing `([+-]?\d+\.\d+)`.*Raw \(\$p_\{\\rm eff\}\\equiv 1\$\):.*crossing `([+-]?\d+\.\d+)`", md2)
        if not m_s2_cal:
            raise KeyError("Could not parse ACT calibrated & raw BIC crossings in seat-2/wave5_closeout_report.md §3.6")
        _assert_close_cell(mismatches, checked, "S2.ACTCal.md_cal_cross", float(m_s2_cal.group(1)), s2_cal_cross, 1e-5)
        _assert_close_cell(mismatches, checked, "S2.ACTCal.md_raw_cross", float(m_s2_cal.group(2)), s2_raw_cross, 1e-5)

        # Seat-2 ACT self-ref disclosure check
        sr_j2 = req(act_mc, "act_selfref_block_disclosure")
        sr_max_j2 = float(req(sr_j2, "max_omitted_inter_bin_abs_corr"))
        if abs(sr_max_j2 - float(req(raw_ref, "act_selfref_max_corr"))) > 1e-6:
            physics_failures.append(f"Seat2 ACT self-ref max|corr|={sr_max_j2} != raw_ref {raw_ref['act_selfref_max_corr']}")
        m_sr2 = re.search(r"maximum omitted inter-bin correlation magnitude is ([+-]?\d+\.\d+)", md2)
        if not m_sr2:
            raise KeyError("Could not parse ACT self-ref max omitted |corr| in seat-2/wave5_closeout_report.md §3.5")
        _assert_close_cell(mismatches, checked, "S2.ACT.selfref_max_corr", float(m_sr2.group(1)), sr_max_j2, 1e-5)

        # Seat-2 LoLLiPoP Wishart T & Exact Percival Eq. 18 check (CATCHES Attack #8: omitted-denom 1.984661!)
        lol_j2 = req(j2, "lollipop_wishart_diagnostic")
        T_j2 = float(req(lol_j2, "ell_2_300_full_eb_block", "wishart_pivot_T"))
        perc_j2 = float(req(lol_j2, "ell_2_30_diagnostic_only", "finite_angle_percival_2014_eq18_exact", "sigma_deg"))
        if abs(T_j2 - float(req(raw_ref, "lollipop_T"))) > 1e-5:
            physics_failures.append(f"Seat2 LoLLiPoP T={T_j2} != raw_ref {raw_ref['lollipop_T']}")
        if abs(perc_j2 - float(req(raw_ref, "percival_sigma_deg"))) > 1e-6:
            physics_failures.append(f"Seat2 Percival sigma={perc_j2} != exact full-denominator {raw_ref['percival_sigma_deg']}")
        m_lol2 = re.search(r"Wishart pivot \$T = ([+-]?\d+\.\d+)\$.*exact Percival \(2014\) Eq\. 18 \(with denominator\) `± ([+-]?\d+\.\d+)°`", md2)
        if not m_lol2:
            raise KeyError("Could not parse LoLLiPoP T & exact Percival Eq. 18 in seat-2/wave5_closeout_report.md §3.6")
        _assert_close_cell(mismatches, checked, "S2.LoL.T", float(m_lol2.group(1)), T_j2, 1e-5)
        _assert_close_cell(mismatches, checked, "S2.LoL.percival_sigma", float(m_lol2.group(2)), perc_j2, 1e-5)

        # =====================================================================
        # PART B: SEAT N1-3 WAVE-5 COMPLETE JSON + MARKDOWN HARDENED AUDIT
        # =====================================================================
        t3 = _parse_markdown_tables(md3)

        # B1. Theorem 1 0.5x Circular-Complex Gaussian Low-Band RMS + Obsolete Conjugation Check
        t1c_j3 = req(j3, "module1_priority7_theorem1_repair", "test_1C_finite_sky_chance_correlation_floor")
        vf_j3 = float(req(t1c_j3, "circular_complex_component_variance_factor"))
        rms_low_j3 = float(req(t1c_j3, "bands", "dust_band_30_150", "rms_beta_leak_dphi_deg"))
        var_rat_j3 = float(req(t1c_j3, "bands", "dust_band_30_150", "empirical_complex_var_ratio"))
        if abs(vf_j3 - 0.5) > 1e-12 or not (0.85 <= var_rat_j3 <= 1.15) or abs(rms_low_j3 - float(req(raw_ref, "thm1_low_rms_deg"))) > 1e-6:
            physics_failures.append(f"Seat3 Theorem 1 0.5x variance violation: vf={vf_j3}, ratio={var_rat_j3}, rms={rms_low_j3}")
        if any(pat in md3.lower() for pat in ("conjugate convention", "p_i p_j^*", "uses the conjugate")):
            physics_failures.append("Seat3 report still contains obsolete conjugation prose!")
        tab_t1 = _find_table(t3, "Metric / Standardized")
        r_1c = _find_row(tab_t1, "S3-T1 1C [30,150)", lambda r: ("1C" in r[0] and "[30,150)" in r[0]))
        _assert_close_cell(mismatches, checked, "S3.T1.1C.low_rms", _extract_floats(r_1c[2])[0], rms_low_j3, 1e-6)

        # B2. Table S3-T1: 12-Row Out-of-Span Leakage Table
        tab_lk = _find_table(t3, "Contaminant $g(x)$")
        lk_j3 = req(j3, "module2_theorem2a_eskilt", "out_of_span_leakage_tests")
        for lk_k, dj in lk_j3.items():
            lbl = str(req(dj, "label"))
            row = _find_row(tab_lk, f"S3-Leak {lk_k}", lambda r, lbl=lbl: (_clean_cell(r[0]) == _clean_cell(lbl)))
            v5, v6 = float(req(dj, "S5_delta_gamma_deg_per_unit_Dl")), float(req(dj, "S6_with_x2_delta_gamma_deg_per_unit_Dl"))
            _assert_close_cell(mismatches, checked, f"S3.Leak.{lk_k}.S5", _extract_floats(row[1])[0], v5, max(1e-6, 5e-3 * abs(v5)) if abs(v5) < 1e-6 else 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Leak.{lk_k}.S6", _extract_floats(row[2])[0], v6, max(1e-6, 5e-3 * abs(v6)) if abs(v6) < 1e-6 else 1e-5)

        # B3. Table S3-T2: Eskilt 2023 Sensitivity Suite
        tab_esk = _find_table(t3, "Protocol / Sensitivity Variant")
        m2_j3 = req(j3, "module2_theorem2a_eskilt")
        esk_orig = req(m2_j3, "eskilt_original_S5_51_1490")
        if abs(float(req(esk_orig, "gamma_ac_deg")) - float(req(raw_ref, "eskilt_gamma_ac_deg"))) > 1e-6:
            physics_failures.append(f"Seat3 Eskilt gamma_ac disagrees with raw_ref")
        for pref, jk, gk, sk, zk in (
            ("Original Wave-2", "eskilt_original_S5_51_1490", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Broadband (unprojected", "eskilt_original_S5_51_1490", "gamma_bb_deg", "sigma_bb_deg", "z_bb"),
            ("Average theory in", "eskilt_cl_avg_theory", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Restrict bin centers to Wave-1", "eskilt_centers_200_1350_S5", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Strict bins entirely inside", "eskilt_strict_200_1350_S5", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Wave-1 basis", "eskilt_centers_200_1350_S4_wave1", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Extended", "eskilt_extended_S6_with_x2", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
        ):
            row = _find_row(tab_esk, f"S3-Esk {pref}", lambda r, pref=pref: (pref in _clean_cell(r[0])))
            dj = req(m2_j3, jk)
            _assert_close_cell(mismatches, checked, f"S3.Esk.{jk}.{gk}", _extract_floats(row[1])[0], float(req(dj, gk)), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Esk.{jk}.{sk}", _extract_floats(row[2])[0], float(req(dj, sk)), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Esk.{jk}.{zk}", _extract_floats(row[3])[0], float(req(dj, zk)), 2e-4)

        # B4. Table S3-T4: Exact 36/72/126/252 Family Diagnostics (including displayed k / N denominators!)
        tab_fam = _find_table(t3, "Enumerated Family (Exact Test Count)")
        wl_mc_j3 = req(j3, "module3_priority6_hillipop_wilson_loop", "correlated_mc_calibration")
        for pfx, wt, mk, fk in (
            ("W1:", "Matched", "matched_common_weights", "W1_36_seat3_splitnull"),
            ("W1:", "Per-edge", "per_edge_weights_seat5", "W1_36_seat3_splitnull"),
            ("W2:", "Matched", "matched_common_weights", "W2_72_all12_splitnull"),
            ("W2:", "Per-edge", "per_edge_weights_seat5", "W2_72_all12_splitnull"),
            ("W3:", "Matched", "matched_common_weights", "W3_126_all21_triangles"),
            ("W3:", "Per-edge", "per_edge_weights_seat5", "W3_126_all21_triangles"),
            ("W4:", "Matched + Per-edge", None, "combined_252_both_weightings"),
        ):
            row = _find_row(tab_fam, f"S3-Fam {pfx} {wt}", lambda r, pfx=pfx, wt=wt: (_clean_cell(r[0]).startswith(pfx) and _clean_cell(r[1]) == wt))
            dj = req(wl_mc_j3, fk) if mk is None else req(wl_mc_j3, mk, fk)
            fr3 = _extract_fracs(row[3])[0]
            k_ex, n_dr = int(req(dj, "mc_exceed_count")), int(req(dj, "mc_n_draws"))
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.obs", _extract_floats(row[2])[0], float(req(dj, "obs_max_abs_z_jk")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.k", fr3[0], k_ex, 1e-9)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.n_disp", fr3[1], n_dr, 1e-9)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.p", _extract_floats(row[4])[0], float(req(dj, "correlated_empirical_p_global")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.Z", _extract_floats(row[5])[0], float(req(dj, "correlated_global_z_equiv")), 1e-2)

        # B5. Table S3-T6: Planck/Eskilt Odd/Even Table (7 rows)
        tab_oe = _find_table(t3, "Planck / Eskilt Pair (REAL PUBLIC DATA)")
        oe_list = req(j3, "module5_priority6_hillipop_odd_even", "real_data_reconciled", "pairs_6_table")
        for dj in oe_list:
            pname = str(req(dj, "pair"))
            row = _find_row(tab_oe, f"S3-OE {pname}", lambda r, pname=pname: (_clean_cell(r[0]) == pname))
            c2, c3, c4, c5, c6, c7 = [_extract_floats(row[idx]) for idx in (2, 3, 4, 5, 6, 7)]
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uev", c2[0], float(req(dj, "unfiltered_even24_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uod", c3[0], float(req(dj, "unfiltered_odd35_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uz", c4[0], float(req(dj, "unfiltered_z_nom")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.f5ev", c5[0], float(req(dj, "filt5_even24_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.f5od", c6[0], float(req(dj, "filt5_odd35_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.f5z", c7[0], float(req(dj, "filt5_z_nom")), 1e-3)

        # B6. Table S3-T7: ACT Per-Array Exact Peak Index & Parity Table (5 rows)
        tab_act_pk = _find_table(t3, "ACT DR6 Array (Exact SACC Cov)")
        act_oe_j3 = req(j3, "module4_priority6_act_sacc", "act_odd_even_shared_5mode_sacc")
        raw_act_pks = req(raw_ref, "act_peaks")
        for arr_k in ("dr6_pa4_f220", "dr6_pa5_f090", "dr6_pa5_f150", "dr6_pa6_f090", "dr6_pa6_f150"):
            dj = req(act_oe_j3, arr_k)
            rp = req(raw_act_pks, arr_k)
            row = _find_row(tab_act_pk, f"S3-ACTPk {arr_k}", lambda r, arr_k=arr_k: (arr_k in _clean_cell(r[0])))
            if "{2,4}" in row[3] or "{3,5}" in row[4]:
                physics_failures.append(f"Seat3 ACT peak row {arr_k} contains mislabeled Planck {{2,4}}/{{3,5}} set!")
            if req(dj, "even_peak_indices") != rp["even_peak_indices"] or req(dj, "odd_peak_indices") != rp["odd_peak_indices"]:
                physics_failures.append(f"Seat3 ACT peak set mismatch at {arr_k}")
            if int(req(dj, "n_bins_even")) + int(req(dj, "n_bins_odd")) != int(req(dj, "n_bins_total")):
                physics_failures.append(f"Seat3 ACT bin count sum violation at {arr_k}")
            _assert_close_cell(mismatches, checked, f"S3.ACTPk.{arr_k}.n", _extract_floats(row[1])[2], int(req(dj, "n_bins_total")), 1e-9)
            _assert_close_cell(mismatches, checked, f"S3.ACTPk.{arr_k}.uev", _extract_floats(row[5])[0], float(req(dj, "unfilt_even_deg")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.ACTPk.{arr_k}.uod", _extract_floats(row[6])[0], float(req(dj, "unfilt_odd_deg")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.ACTPk.{arr_k}.uz", _extract_floats(row[7])[0], float(req(dj, "unfilt_even_minus_odd_z")), 2e-3)
            _assert_close_cell(mismatches, checked, f"S3.ACTPk.{arr_k}.f5z", _extract_floats(row[10])[0], float(req(dj, "even_minus_odd_z")), 2e-3)

        # B7. Table S3-T8: HiLLiPoP 1-deg Uniform Injection Table (100Ax100B +0.055556 deg!)
        tab_inj = _find_table(t3, "2-Param 5-Mode Contrast")
        inj_j3 = req(j3, "module5_priority6_hillipop_odd_even", "real_data_reconciled", "uniform_1deg_linear_acoustic_injection_audit", "hillipop_pairs")
        for pname in ("100Ax100B", "143Ax143B", "217Ax217B", "100x143_coadd", "143x217_coadd", "100x217_coadd"):
            dj = req(inj_j3, pname)
            row = _find_row(tab_inj, f"S3-Inj {pname}", lambda r, pname=pname: (_clean_cell(r[0]) == pname))
            _assert_close_cell(mismatches, checked, f"S3.Inj.{pname}.ev", _extract_floats(row[2])[0], float(req(dj, "filt5_even_deg")), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Inj.{pname}.od", _extract_floats(row[3])[0], float(req(dj, "filt5_odd_deg")), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Inj.{pname}.diff", _extract_floats(row[4])[0], float(req(dj, "filt5_contrast_deg")), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Inj.{pname}.c3", _extract_floats(row[6])[0], float(req(dj, "filt5_3param_nuisance_treated_contrast_deg")), 1e-12)
        c100_j3 = float(req(inj_j3, "100Ax100B", "filt5_contrast_deg"))
        if abs(c100_j3 - float(req(raw_ref, "hp_100AB_1deg_contrast"))) > 1e-6:
            physics_failures.append(f"Seat3 100Ax100B 1-deg contrast={c100_j3} != raw_ref {raw_ref['hp_100AB_1deg_contrast']}")

        # =====================================================================
        # PART C: SEAT N1-4 WAVE-5 COMPLETE JSON + MARKDOWN HARDENED AUDIT
        # =====================================================================
        t4 = _parse_markdown_tables(md4)

        # C1. Blocker #7 governance check
        if "passes_Planck2018XI_bounds" in json.dumps(j4) or "passes_Planck2018XI_bounds" in md4:
            physics_failures.append("Seat4 contains forbidden passes_Planck2018XI_bounds!")

        # C2. CE-1B Part A & Part B exact < 1e-12 cross-check + Table S4-T2 & S4-T3
        w51 = req(j4, "W5_1_authoritative_CE1B_single_spec")
        pa4 = req(w51, "part_A_principal_23bin_real8_wishart")
        pb4 = req(w51, "part_B_auxiliary_ell81_twist_diagnostic_authoritative")

        snr_a4 = float(req(pa4, "stacked_SNR_analytic_intdf_authoritative"))
        g81_4 = float(req(pb4, "specification", "twist_multiplier_at_ell81"))
        hl4 = req(pb4, "headline_at_m1p15deg")
        psi_tb4 = float(req(hl4, "psi_TB_353_deg"))
        eb4 = float(req(hl4, "E_over_B_353"))
        inc4 = float(req(pb4, "twist_decorr_increment_pp"))

        if abs(snr_a4 - float(req(raw_ref, "ce1b_snr_ana_intdf"))) > 1e-12:
            physics_failures.append(f"Seat4 CE-1B Part A SNR={snr_a4} disagrees > 1e-12 with clean-room {raw_ref['ce1b_snr_ana_intdf']}")
        if (
            abs(g81_4 - float(req(raw_ref, "ce1b_g_twist_81"))) > 1e-12
            or abs(psi_tb4 - float(req(raw_ref, "ce1b_psi_tb_deg"))) > 1e-12
            or abs(eb4 - float(req(raw_ref, "ce1b_e_over_b"))) > 1e-12
            or abs(inc4 - float(req(raw_ref, "ce1b_twist_inc_pp"))) > 1e-12
        ):
            physics_failures.append("Seat4 CE-1B Part B auxiliary diagnostic disagrees > 1e-12 with clean-room spec!")

        tab_s4_pa = _find_table(t4, "Principal `CE-1B` Stacked SNR Metric")
        r_snr = _find_row(tab_s4_pa, "S4-CE1B ana intdf", lambda r: "df_int" in r[0])
        _assert_close_cell(mismatches, checked, "S4.CE1B.snr_ana", _extract_floats(r_snr[1])[0], snr_a4, 1e-8)

        tab_s4_pb = _find_table(t4, "$\\Delta\\theta_{\\rm eff}(81)$")
        for idx_r, dj in enumerate(req(pb4, "twist_scan_rows")):
            d0 = float(req(dj, "dtheta_0_deg"))
            row = _find_row(tab_s4_pb, f"S4-CE1B-Aux {d0}", lambda r, d0=d0: abs(_extract_floats(r[0])[0] - d0) < 1e-4)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.deff", _extract_floats(row[1])[0], float(req(dj, "dtheta_eff_deg")), 1e-8)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.EB", _extract_floats(row[2])[0], float(req(dj, "E_over_B_353")), 1e-8)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.rTE", _extract_floats(row[3])[0], float(req(dj, "r_TE_353")), 1e-8)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.rTB", _extract_floats(row[4])[0], float(req(dj, "r_TB_353")), 1e-8)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.psiTB", _extract_floats(row[5])[0], float(req(dj, "psi_TB_353_deg")), 1e-8)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.psiEB", _extract_floats(row[6])[0], float(req(dj, "psi_EB_353_deg")), 1e-8)
            _assert_close_cell(mismatches, checked, f"S4.CE1B.Aux{idx_r}.dec", _extract_floats(row[7])[0], float(req(dj, "decorr_BB_217_353_pct")), 1e-8)

        # C3. Table S4-T5: ACT DR6.02 Joint n=1590 Harmonization — CLOSES Codex R3 §4.8.C Attack #4!
        w52 = req(j4, "W5_2_raw_ACT_BIC_harmonization")
        s4_raw_sum = float(req(w52, "harmonization_summary", "harmonized_exact_raw_BIC_crossing"))
        s4_raw_conv = float(req(w52, "conventions", "raw_peff_eq_1_authoritative", "BIC_crossing_rho_inter_exact"))
        s4_cal_conv = float(req(w52, "conventions", "seat2_peff_1000p5_3000p5", "BIC_crossing_rho_inter_exact"))
        s4_s5_conv = float(req(w52, "conventions", "seat5_table1_sensitivity_4000p5", "BIC_crossing_rho_inter_exact"))

        if abs(s4_raw_sum - raw_unc_ref) > 1e-6 or abs(s4_raw_conv - raw_unc_ref) > 1e-6:
            physics_failures.append(f"Seat4 raw ACT BIC crossing ({s4_raw_sum}, {s4_raw_conv}) != clean-room raw_ref {raw_unc_ref}")
        if abs(s4_cal_conv - raw_cal_ref) > 1e-6:
            physics_failures.append(f"Seat4 calibrated ACT BIC crossing ({s4_cal_conv}) != clean-room raw_ref {raw_cal_ref}")
        if abs(s4_s5_conv - float(req(raw_ref, "act_s5_crossing"))) > 1e-6:
            physics_failures.append(f"Seat4 Seat-5-sens ACT BIC crossing ({s4_s5_conv}) != clean-room raw_ref {raw_ref['act_s5_crossing']}")

        tab_s4_act = _find_table(t4, "ACT DR6.02 Joint `n=1590` Convention")
        for lbl, ckey in (
            ("Seat 2", "seat2_peff_1000p5_3000p5"),
            ("Raw uncalibrated", "raw_peff_eq_1_authoritative"),
            ("Seat 5 Table-1", "seat5_table1_sensitivity_4000p5"),
        ):
            row = _find_row(tab_s4_act, f"S4-ACT {lbl}", lambda r, lbl=lbl: (lbl in r[0]))
            dj = req(w52, "conventions", ckey)
            c1 = _extract_floats(row[1])
            _assert_close_cell(mismatches, checked, f"S4.ACT.{ckey}.b0", c1[0], float(req(dj, "rho0_beta_deg")), 1e-5)
            _assert_close_cell(mismatches, checked, f"S4.ACT.{ckey}.s0", c1[1], float(req(dj, "rho0_sigma_deg")), 1e-5)
            _assert_close_cell(mismatches, checked, f"S4.ACT.{ckey}.cross", _extract_floats(row[2])[0], float(req(dj, "BIC_crossing_rho_inter_exact")), 1e-5)
            _assert_close_cell(mismatches, checked, f"S4.ACT.{ckey}.B10", _extract_floats(row[3])[0], float(req(dj, "B10_tau0p30_rho0p50")), 1e-5)

        # C4. Seat-4 Target 3E Exact Percival Eq. 8 & 18 check (CATCHES Attack #8 in Seat 4 too!)
        t3e_j4 = req(j4, "W5_3_adversarial_prearm_targets", "Target_3E_Percival2014_Eq8_18_LoLLiPoP")
        perc_j4 = float(req(t3e_j4, "sigma_percival_full_denominator_deg"))
        if abs(perc_j4 - float(req(raw_ref, "percival_sigma_deg"))) > 1e-6:
            physics_failures.append(f"Seat4 Percival sigma={perc_j4} != exact full-denominator {raw_ref['percival_sigma_deg']}")
        m_p4 = re.search(r"Exact Percival \(2014\) \$\\sigma\$ \(Full Denominator\):\*\*\s*\*\*`([+-]?\d+\.\d+)°`\*\*", md4)
        if not m_p4:
            raise KeyError("Could not parse exact Percival sigma in seat-4/wave5_redteam_closeout.md §4.5")
        _assert_close_cell(mismatches, checked, "S4.T3E.percival_sigma", float(m_p4.group(1)), perc_j4, 1e-8)

        # C5. Seat-4 Table T6 (Target 3A 4ch H1 CE), T8 (Target 3C RMS), T9 (Target 3D ACT Peaks)
        tab_s4_t6 = _find_table(t4, "Profile $\\chi^2$ (Batched / W1)")
        for dj in req(j4, "W5_3_adversarial_prearm_targets", "Target_3A_Codex_H1_Theorem32_CE", "curve_evaluations"):
            a_v = float(req(dj, "common_alpha_deg"))
            row = _find_row(tab_s4_t6, f"S4-T3A a={a_v}", lambda r, a_v=a_v: abs(_extract_floats(r[0])[0] - a_v) < 1e-6)
            _assert_close_cell(mismatches, checked, f"S4.T3A.{a_v}.beta", _extract_floats(row[1])[0], float(req(dj, "beta_deg")), 1e-8)
            rk_f = _extract_fracs(row[4])[0]
            _assert_close_cell(mismatches, checked, f"S4.T3A.{a_v}.rk", rk_f[0], int(req(dj, "fisher_rank")), 1e-9)
            _assert_close_cell(mismatches, checked, f"S4.T3A.{a_v}.dim", rk_f[1], int(req(dj, "fisher_dim")), 1e-9)

        tab_s4_t8 = _find_table(t4, "Wave-4 Doubled")
        r_d8 = _find_row(tab_s4_t8, "S4-T3C dust_band", lambda r: "dust_band_30_150" in _clean_cell(r[0]))
        s4_rms_low = float(req(j4, "W5_3_adversarial_prearm_targets", "Target_3C_Theorem1_CircularComplex_RMS", "bands", "dust_band_30_150", "exact_circular_complex_half_var", "rms_dphi_deg"))
        _assert_close_cell(mismatches, checked, "S4.T3C.low_rms", _extract_floats(r_d8[2])[0], s4_rms_low, 1e-6)

        tab_s4_t9 = _find_table(t4, "Peak Index Range $k_{\\rm phys}$")
        for arr_s in ("pa4_f220", "pa5_f090", "pa5_f150", "pa6_f090", "pa6_f150"):
            row = _find_row(tab_s4_t9, f"S4-T3D {arr_s}", lambda r, arr_s=arr_s: (_clean_cell(r[0]) == arr_s))
            dj = req(j4, "W5_3_adversarial_prearm_targets", "Target_3D_HiLLiPoP_100Ax100B_1deg_and_ACT_Peaks", "act_dr6_raw_sacc_peak_indices", arr_s)
            p_rng = _extract_floats(row[2])
            _assert_close_cell(mismatches, checked, f"S4.T3D.{arr_s}.kmin", p_rng[0], int(req(dj, "k_phys_min")), 1e-9)
            _assert_close_cell(mismatches, checked, f"S4.T3D.{arr_s}.kmax", p_rng[1], int(req(dj, "k_phys_max")), 1e-9)

    except (KeyError, IndexError, ValueError) as exc:
        schema_errors.append(f"{type(exc).__name__}: {exc}")

    verdict_pass = (len(mismatches) == 0) and (len(physics_failures) == 0) and (len(schema_errors) == 0)
    return {
        "verdict": "PASS" if verdict_pass else "FAIL",
        "passed": bool(verdict_pass),
        "n_cells_verified": int(checked[0]),
        "n_transcription_mismatches": len(mismatches),
        "n_physics_failures": len(physics_failures),
        "n_schema_errors": len(schema_errors),
        "mismatches": mismatches[:15],
        "physics_failures": physics_failures[:15],
        "schema_errors": schema_errors[:15],
    }


def run_block5_eight_adversarial_negative_controls(
    j2: Dict[str, Any],
    md2: str,
    j3: Dict[str, Any],
    md3: str,
    j4: Dict[str, Any],
    md4: str,
    raw_ref: Dict[str, Any],
) -> Dict[str, Any]:
    """
    8-case Codex-grade in-memory adversarial negative-control suite (ZERO disk writes!).
    Verifies that evaluate_wave5_hardened REJECTS (verdict == 'FAIL') ALL 8 corruptions,
    including ALL 6 Codex R3 §4.8.C attacks + self-consistent k95 < k68 + omitted-denom Percival!
    """
    t0 = time.perf_counter()
    print("[Block 5 | Priority 3] Running 8-Case Codex-Grade In-Memory Adversarial Negative Controls (Zero Disk Writes)...")

    cases: Dict[str, Any] = {}

    def _mutate_act_headline_md_line(md_text: str, old_sub: str, new_sub: str) -> str:
        """Mutates ONLY the ACT Joint Headline n=1590 (rho=0, 0.00 deg) Markdown row."""
        lines = md_text.splitlines(keepends=True)
        hit = 0
        for idx, ln in enumerate(lines):
            if ln.startswith("| ACT Joint Headline `n=1590` ($\\rho_{\\rm cross}=$0.0) | `0.00°` |"):
                assert old_sub in ln, f"Substring {old_sub!r} not found in ACT headline row: {ln!r}"
                lines[idx] = ln.replace(old_sub, new_sub, 1)
                hit += 1
        assert hit == 1, f"Expected exactly 1 ACT headline row, matched {hit}"
        return "".join(lines)

    # NC-1: ACT 400 nonconverged with 476/500 covered (tested BOTH raw nc=400 AND sneaky conv_int=100, n_val=100!)
    j2_1a = copy.deepcopy(j2)
    act1a = j2_1a["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
    act1a["event_counts"]["num_non_converged"] = 400
    r1_json = evaluate_wave5_hardened(j2_1a, md2, j3, md3, j4, md4, raw_ref)
    j2_1b = copy.deepcopy(j2_1a)
    act1b = j2_1b["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
    act1b["event_counts"]["num_converged_interior"] = 100
    act1b["n_valid_draws"] = 100
    md2_1 = _mutate_act_headline_md_line(md2, "| `0 / 0 / 0` |", "| `400 / 0 / 0` |")
    r1_sync = evaluate_wave5_hardened(j2_1b, md2_1, j3, md3, j4, md4, raw_ref)
    cases["NC1_ACT_400_nonconv_476_of_500_covered"] = {
        "attack": "ACT n=1590 (rho=0, b=0): num_non_converged=400 (even with conv_int=n_val=100) while preserving k_cov95=476/500 (Codex R3 §4.8.C #1)",
        "json_only_verdict": r1_json["verdict"],
        "sync_json_md_verdict": r1_sync["verdict"],
        "first_trigger": (r1_sync["physics_failures"] or r1_sync["mismatches"] or r1_sync["schema_errors"])[0],
        "rejected": bool(r1_json["verdict"] == "FAIL" and r1_sync["verdict"] == "FAIL"),
    }

    # NC-2: Prior-free H3 beta_rec changed to 40 deg with STALE abs_err (JSON-only AND synced MD!)
    j2_2 = copy.deepcopy(j2)
    h3_blk = j2_2["priority_1_unified_noiseless_recovery"]["hillipop_prior_free"]["H3"]["beta_5.0deg_physical_PSD_dust_EB"]
    orig_h3_rec = f"`{h3_blk['beta_rec_deg']:.12f}`"
    h3_blk["beta_rec_deg"] = 40.0
    r2_json = evaluate_wave5_hardened(j2_2, md2, j3, md3, j4, md4, raw_ref)
    md2_2 = md2.replace(orig_h3_rec, "`40.000000000000`", 1)
    assert md2_2 != md2
    r2_sync = evaluate_wave5_hardened(j2_2, md2_2, j3, md3, j4, md4, raw_ref)
    cases["NC2_H3_beta_rec_40deg_stale_abs_err"] = {
        "attack": "Prior-free H3 5 deg physical-PSD beta_rec=40.0 deg with stale abs_err unchanged (Codex R3 §4.8.C #2)",
        "json_only_verdict": r2_json["verdict"],
        "sync_json_md_verdict": r2_sync["verdict"],
        "first_trigger": (r2_sync["physics_failures"] or r2_sync["mismatches"] or r2_sync["schema_errors"])[0],
        "rejected": bool(r2_json["verdict"] == "FAIL" and r2_sync["verdict"] == "FAIL"),
    }

    # NC-3: ACT Markdown displayed fraction mutated 476/500 -> 476/999 strictly on the ACT row (JSON untouched!)
    md2_3 = _mutate_act_headline_md_line(md2, "`95.2%` (`476/500`, `[92.94, 96.90]%`)", "`95.2%` (`476/999`, `[92.94, 96.90]%`)")
    r3 = evaluate_wave5_hardened(j2, md2_3, j3, md3, j4, md4, raw_ref)
    cases["NC3_ACT_MD_displayed_fraction_476_of_999"] = {
        "attack": "ACT Markdown row displayed fraction mutated 476/500 -> 476/999 with JSON untouched (Codex R3 §4.8.C #3)",
        "verdict": r3["verdict"],
        "first_trigger": (r3["mismatches"] or r3["physics_failures"] or r3["schema_errors"])[0],
        "rejected": bool(
            r3["verdict"] == "FAIL"
            and r3["n_transcription_mismatches"] > 0
            and "S2.ACT.act_joint_1590_headline_murphy" in str(r3["mismatches"][0]["cell"])
        ),
    }

    # NC-4: N1-4 raw ACT BIC crossing changed to 888 (both JSON-only AND synced MD!)
    j4_4 = copy.deepcopy(j4)
    j4_4["W5_2_raw_ACT_BIC_harmonization"]["harmonization_summary"]["harmonized_exact_raw_BIC_crossing"] = 888.0
    j4_4["W5_2_raw_ACT_BIC_harmonization"]["conventions"]["raw_peff_eq_1_authoritative"]["BIC_crossing_rho_inter_exact"] = 888.0
    r4_json = evaluate_wave5_hardened(j2, md2, j3, md3, j4_4, md4, raw_ref)
    md4_4 = md4.replace("**`0.152593`**", "**`888.000000`**")
    r4_sync = evaluate_wave5_hardened(j2, md2, j3, md3, j4_4, md4_4, raw_ref)
    cases["NC4_N1_4_raw_ACT_BIC_crossing_888"] = {
        "attack": "N1-4 raw ACT BIC crossing mutated to 888.0 (tested both JSON-only and synced JSON+MD; Codex R3 §4.8.C #4)",
        "json_only_verdict": r4_json["verdict"],
        "sync_json_md_verdict": r4_sync["verdict"],
        "first_trigger": (r4_sync["physics_failures"] or r4_sync["mismatches"] or r4_sync["schema_errors"])[0],
        "rejected": bool(r4_json["verdict"] == "FAIL" and r4_sync["verdict"] == "FAIL"),
    }

    # NC-5: ACT CP upper endpoint +0.001 strictly on the ACT row (both JSON-only AND synced MD!)
    j2_5 = copy.deepcopy(j2)
    act_b0 = j2_5["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
    act_b0["cov95_cp95"][1] = float(act_b0["cov95_cp95"][1]) + 0.001
    r5_json = evaluate_wave5_hardened(j2_5, md2, j3, md3, j4, md4, raw_ref)
    md2_5 = _mutate_act_headline_md_line(md2, "[92.94, 96.90]%", "[92.94, 97.00]%")
    r5_sync = evaluate_wave5_hardened(j2_5, md2_5, j3, md3, j4, md4, raw_ref)
    cases["NC5_ACT_CP_upper_endpoint_plus_0p001"] = {
        "attack": "ACT n=1590 95% Clopper-Pearson upper endpoint perturbed by +0.001 (Codex R3 §4.8.C #5)",
        "json_only_verdict": r5_json["verdict"],
        "sync_json_md_verdict": r5_sync["verdict"],
        "first_trigger": (r5_sync["physics_failures"] or r5_sync["mismatches"] or r5_sync["schema_errors"])[0],
        "rejected": bool(r5_json["verdict"] == "FAIL" and r5_sync["verdict"] == "FAIL"),
    }

    # NC-6: N1-2 calibrated ACT BIC crossing changed to 888 (both JSON-only AND synced MD!)
    j2_6 = copy.deepcopy(j2)
    j2_6["act_calibration_ranges"]["peff_calibrated_1000p5_3000p5"]["naive_dBIC_zero_crossing_rho_inter"] = 888.0
    r6_json = evaluate_wave5_hardened(j2_6, md2, j3, md3, j4, md4, raw_ref)
    md2_6 = md2.replace("crossing `0.138740`", "crossing `888.000000`")
    r6_sync = evaluate_wave5_hardened(j2_6, md2_6, j3, md3, j4, md4, raw_ref)
    cases["NC6_N1_2_calibrated_ACT_BIC_crossing_888"] = {
        "attack": "N1-2 calibrated ACT BIC crossing mutated to 888.0 (tested both JSON-only and synced JSON+MD; Codex R3 §4.8.C #6)",
        "json_only_verdict": r6_json["verdict"],
        "sync_json_md_verdict": r6_sync["verdict"],
        "first_trigger": (r6_sync["physics_failures"] or r6_sync["mismatches"] or r6_sync["schema_errors"])[0],
        "rejected": bool(r6_json["verdict"] == "FAIL" and r6_sync["verdict"] == "FAIL"),
    }

    # NC-7: Self-consistent CP CI with k_cov95 < k_cov68 strictly on the ACT row (both JSON-only AND synced MD!)
    j2_7 = copy.deepcopy(j2)
    act7 = j2_7["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
    k95_bad = int(act7["k_cov68"]) - 10  # 329 < 339
    lo_b, hi_b = clopper_pearson_95(k95_bad, 500)
    act7["k_cov95"] = k95_bad
    act7["cov95"] = k95_bad / 500.0
    act7["cov95_cp95"] = [lo_b, hi_b]
    r7_json = evaluate_wave5_hardened(j2_7, md2, j3, md3, j4, md4, raw_ref)
    md2_7 = _mutate_act_headline_md_line(
        md2,
        "`95.2%` (`476/500`, `[92.94, 96.90]%`)",
        f"`{100.0*k95_bad/500.0:.1f}%` (`{k95_bad}/500`, `[{100.0*lo_b:.2f}, {100.0*hi_b:.2f}]%`)",
    )
    r7_sync = evaluate_wave5_hardened(j2_7, md2_7, j3, md3, j4, md4, raw_ref)
    cases["NC7_self_consistent_CP_CI_with_k95_lt_k68"] = {
        "attack": "Self-consistent exact CP CI with k_cov95=329 < k_cov68=339 on ACT row (both JSON-only and synced JSON+MD)",
        "json_only_verdict": r7_json["verdict"],
        "sync_json_md_verdict": r7_sync["verdict"],
        "first_trigger": (r7_sync["physics_failures"] or r7_sync["mismatches"] or r7_sync["schema_errors"])[0],
        "rejected": bool(r7_json["verdict"] == "FAIL" and r7_sync["verdict"] == "FAIL"),
    }

    # NC-8: Omitted-denominator Percival value 1.984661 deg (tested on BOTH N1-2 AND N1-4, synced MD!)
    j2_8 = copy.deepcopy(j2)
    j2_8["lollipop_wishart_diagnostic"]["ell_2_30_diagnostic_only"]["finite_angle_percival_2014_eq18_exact"]["sigma_deg"] = 1.9846606666370672
    md2_8 = md2.replace("`± 1.979275°`", "`± 1.984661°`")
    r8_s2 = evaluate_wave5_hardened(j2_8, md2_8, j3, md3, j4, md4, raw_ref)

    j4_8 = copy.deepcopy(j4)
    j4_8["W5_3_adversarial_prearm_targets"]["Target_3E_Percival2014_Eq8_18_LoLLiPoP"]["sigma_percival_full_denominator_deg"] = 1.9846606666370672
    md4_8 = md4.replace("**`1.979274875°`**", "**`1.984660667°`**")
    r8_s4 = evaluate_wave5_hardened(j2, md2, j3, md3, j4_8, md4_8, raw_ref)
    cases["NC8_omitted_denominator_Percival_1p984661"] = {
        "attack": "Omitted-denominator Wave-4 Percival value 1.984661 deg substituted in N1-2 and N1-4 (synced JSON+MD)",
        "n1_2_mutated_verdict": r8_s2["verdict"],
        "n1_4_mutated_verdict": r8_s4["verdict"],
        "first_trigger": (r8_s2["physics_failures"] or r8_s4["physics_failures"])[0],
        "rejected": bool(r8_s2["verdict"] == "FAIL" and r8_s4["verdict"] == "FAIL"),
    }

    n_rejected = sum(1 for v in cases.values() if v["rejected"])
    print(f"  [Block 5] Adversarial Negative Controls Rejected: {n_rejected}/8 ({time.perf_counter()-t0:.2f}s)")
    return {
        "runtime_sec": round(time.perf_counter() - t0, 3),
        "n_controls": 8,
        "n_rejected": int(n_rejected),
        "all_8_rejected": bool(n_rejected == 8),
        "controls": cases,
    }


# =============================================================================
# BLOCK 6: HYPE/RETIRED SCAN, 100% PROGRAMMATIC MD RENDERER & SELF-AUDIT
# =============================================================================
def scan_banned_hype_and_retired(report_map: Dict[str, str]) -> Dict[str, Any]:
    hype_hits: Dict[str, List[str]] = {}
    retired_hits: Dict[str, List[str]] = {}
    for name, txt in report_map.items():
        hh = [pat for pat in BANNED_HYPE_PATTERNS if re.search(pat, txt, flags=re.IGNORECASE)]
        if hh:
            hype_hits[name] = hh
        rh = []
        low = txt.lower()
        if "passes_planck2018xi_bounds" in low:
            rh.append("passes_Planck2018XI_bounds")
        if "remazeilles" in low and "1809.06446" in low:
            rh.append("Remazeilles_1809.06446_misattribution")
        if rh:
            retired_hits[name] = rh
    return {
        "n_hype_hits": sum(len(v) for v in hype_hits.values()),
        "n_retired_hits": sum(len(v) for v in retired_hits.values()),
        "hype_hits": hype_hits,
        "retired_hits": retired_hits,
    }


def render_wave5_report_markdown(res: Dict[str, Any]) -> str:
    """Renders seat-5/wave5_verification_report.md 100% programmatically from parsed JSON."""
    b1 = res["block1_integrity_and_raw_hillipop"]
    b2 = res["block2_priority7_percival_lollipop"]
    b3 = res["block3_priority5_ce1b_and_raw_act"]
    b4 = res["block4_spotchecks_n1_2_and_n1_3"]
    b5a = res["block5_hardened_audit_live"]
    b5b = res["block5_eight_adversarial_negative_controls"]
    b6 = res["block6_hype_and_retired_scan"]
    gates = res["strict_binary_gates"]
    env = b1["environment"]

    L: List[str] = []
    L.append("# Seat N1-5 (Hardened Independent Verifier) — Wave 5 Clean-Room Verification Report")
    L.append("## Closing Codex Round 3 Priorities 3, 5 & 7 (`§4.7`, `§4.8`, `§4.9`, `§7`)")
    L.append("")
    L.append(f"- **Overall Strict Binary Verdict:** **`{res['overall_verdict']}`** (`{res['gates_passed']}/{res['gates_total']}` Strict Binary Gates Passed)")
    L.append(f"- **UTC Timestamp:** `{res['utc_timestamp']}` | **Total Runtime:** `{res['total_runtime_sec']:.2f} s` | **Peak RSS:** `{res['peak_rss_mb']:.1f} MB` (`< 2,048 MB` cap)")
    L.append(f"- **Hardware & Thread Caps:** Pure CPU ONLY, ZERO GPU (`OMP={env['threads_env']['OMP_NUM_THREADS']}, MKL={env['threads_env']['MKL_NUM_THREADS']}, OPENBLAS={env['threads_env']['OPENBLAS_NUM_THREADS']}, NUMEXPR={env['threads_env']['NUMEXPR_NUM_THREADS']}`), `seat-6/` strictly unread.")
    L.append(f"- **Environment:** Python `{env['python_version']}`, NumPy `{env['numpy_version']}`, SciPy `{env['scipy_version']}`, Astropy `{env['astropy_version']}`, OS `{env['platform']}`.")
    L.append(f"- **Zero-Drift Generation:** Rendered **100% programmatically** from parsed `seat-5/wave5_verification_results.json` (strict RFC-8259, `allow_nan=False`, duplicate-key rejection), followed by automated self-audit (`0` drift, `0` banned hype).")
    L.append(f"- **Immutability Guarantee:** ALL `{b1['frozen_seat5_wave1_to_wave4_count']}/{b1['frozen_seat5_wave1_to_wave4_count']}` earlier `wave1..wave4` files inside `seat-5/` verified 100% byte-identical untouched (`all_intact = {b1['all_16_frozen_seat5_intact']}`).")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 1. Strict Binary Gate Summary (`10 / 10` — Non-Zero Exit on Any Failure)")
    L.append("")
    L.append("| Gate ID | Codex R3 Requirement Verified | Quantitative Evidence | Verdict |")
    L.append("| :--- | :--- | :--- | :---: |")
    for gk, gv in gates.items():
        L.append(f"| `{gk}` | {gv['description']} | {gv['evidence']} | **`{'PASS' if gv['pass'] else 'FAIL'}`** |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 2. Priority 7 (`Blocker #9`) — Exact Percival et al. (2014) Eqs. 8 & 18 Denominator Fix on Real LoLLiPoP")
    L.append("")
    p = b2["ell_2_30_percival_exact"]
    l300 = b2["ell_2_300"]
    L.append(f"- **Full `897×897` / EB `299×299` Matrix Ranks:** `{b2['full_897x897_rank']}/897` and `{b2['eb_299x299_rank']}/299` (`min_eig = {b2['eb_299x299_min_eig']:.6e}`).")
    L.append(f"- **`[2, 300]` Wishart Pivot:** $\\hat\\gamma = {l300['gamma_deg']:+.6f}^\\circ \\pm {l300['sigma_raw_deg']:.6f}^\\circ$, $Q_{{\\min}} = {l300['Q_min']:.6f}$, **`T = {l300['wishart_pivot_T']:.6f}`** (`df = {l300['wishart_pivot_df']}`, **`p = {l300['wishart_pivot_p']:.6f}`**).")
    L.append(f"- **Exact Percival (2014) Eqs. 8 & 18 on LoLLiPoP `[2, 30]` ($N_s={p['N_s']}, n_b={p['n_b']}, n_p={p['n_p']}$):**")
    L.append("  $$m_1 = \\frac{1 + B(n_b - n_p)}{1 + A + B(n_p + 1)}$$")
    L.append("")
    L.append("| LoLLiPoP `[2, 30]` Percival (2014) Quantity | Exact Clean-Room Value |")
    L.append("| :--- | :---: |")
    L.append(f"| Finite-angle $\\hat\\gamma_{{\\rm fa}} \\pm \\sigma_{{\\rm raw}}$ | `{p['gamma_fa_deg']:+.9f}° ± {p['sigma_raw_deg']:.9f}°` |")
    L.append(f"| Hartlap factor $h = (N_s - n_b - 2)/(N_s - 1)$ | `{p['h_hartlap']:.12f}` |")
    L.append(f"| Percival Eq. 8 $A$ / $B$ | `{p['A_eq8']:.12e}` / `{p['B_eq8']:.12e}` |")
    L.append(f"| Numerator $1 + B(n_b - n_p)$ | `{p['m1_numerator']:.12f}` |")
    L.append(f"| Denominator $1 + A + B(n_p + 1)$ *(restored from Wave-4 omission)* | `{p['m1_denominator']:.12f}` |")
    L.append(f"| Full $m_1 = \\text{{num}} / \\text{{den}}$ | `{p['m1_full']:.12f}` |")
    L.append(f"| **Exact $\\sigma_{{\\rm Percival}}$ (Full Denominator)** | **`{p['sigma_percival_exact_deg']:.9f}°`** |")
    L.append(f"| Retired Wave-4 Omitted-Denominator Value ($\\Delta$) | `{p['sigma_wave4_omitted_denominator_deg']:.9f}°` (`{p['delta_exact_minus_omitted_deg']:+.9f}°`) |")
    L.append(f"| Max Discrepancy vs `N1-2` / `N1-4` / Codex R3 | `{p['abs_diff_vs_N1_2_deg']:.3e}°` / `{p['abs_diff_vs_N1_4_deg']:.3e}°` / `{p['abs_diff_vs_CodexR3_deg']:.3e}°` |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 3. Priority 5 (`Blocker #7` & `§5`) — Exact `< 1e-12` `CE-1B` Cross-Implementation Match & Raw ACT Harmonization")
    L.append("")
    pa = b3["ce1b_part_A_clean_room"]
    pb = b3["ce1b_part_B_clean_room"]
    L.append(f"- **Part A (23-Bin Real 8-Field Wishart & Analytic Stacked SNR, `df_int` locked):**")
    L.append(f"  - Clean-room analytic stacked SNR (`df_int`): **`{pa['stacked_SNR_analytic_intdf']:.9f}`** (vs `N1-4` diff = **`{pa['diffs_vs_N1_4']['stacked_snr_intdf_diff']:.3e}`**; independent FD Jacobian SNR = `{pa['stacked_SNR_analytic_fd_intdf']:.9f}`; `df_float` sensitivity = `{pa['stacked_SNR_analytic_floatdf']:.9f}`).")
    L.append(f"  - Independent `scipy.stats.wishart.rvs` real 8-field SNR (`seed=202612315`, `23×4,000` draws): **`{pa['stacked_SNR_wishart_independent_seed202612315']:.6f}`** (`median sigma = {pa['median_sigma_wishart_independent_deg']:.6f}°` vs analytic `{pa['median_sigma_analytic_deg']:.6f}°`).")
    L.append(f"  - Max deterministic discrepancy across SEDs, `norm_1b`, all 23 bins, and stacked SNR vs `N1-4`: **`{pa['max_deterministic_diff_vs_N1_4']:.3e}`** (`< 1e-12` = **`{pa['matches_N1_4_lt_1e12']}`**).")
    L.append(f"- **Part B (`ell = 81` 6-Latent-Field `12×12` `(T, E, B)` Dust-Only Damped-Cosine Twist with BOTH `T1` and `T2`):**")
    L.append("")
    L.append("| Auxiliary `ell=81` `CE-1B` Diagnostic | Clean-Room Seat-5 Value | `|Seat 5 - Seat 4|` |")
    L.append("| :--- | :---: | :---: |")
    L.append(f"| Damped-cosine twist multiplier `g_twist(81)` | **`{pb['g_twist_81']:.12f}`** | `{pb['diffs_vs_N1_4']['g_twist_81_diff']:.3e}` |")
    L.append(f"| `psi_TB` (353 GHz, $\\Delta\\theta_0=-1.15^\\circ$) | **`{pb['psi_TB_353_deg']:+.9f}°`** | `{pb['diffs_vs_N1_4']['m1p15_psi_TB_353_deg_diff']:.3e}` |")
    L.append(f"| `E/B` (353 GHz, $\\Delta\\theta_0=-1.15^\\circ$) | **`{pb['E_over_B_353']:.9f}`** | `{pb['diffs_vs_N1_4']['m1p15_E_over_B_353_diff']:.3e}` |")
    L.append(f"| Twist decorrelation increment (`pp`) | **`{pb['twist_decorr_increment_pp']:.9f} pp`** | `{pb['diffs_vs_N1_4']['twist_decorr_increment_pp_diff']:.3e}` |")
    L.append(f"| Max diff across ALL primary Part B scalars & ALL 6 `cov_353` entries | **`< 1e-12` (`{pb['matches_N1_4_lt_1e12']}`)** | **`{pb['max_primary_diagnostics_diff_vs_N1_4']:.3e}`** |")
    L.append(f"| `M12` latent-vs-explicit max diff / Quad ratio diff (blocks / latent 1-ULP) | `{pb['max_latent_vs_explicit_M12_diff']:.3e}` | `{pb['diffs_vs_N1_4']['quadratic_scaling_ratio_diff_blocks']:.3e}` / `{pb['diffs_vs_N1_4']['quadratic_scaling_ratio_diff_latent_1ulp_cond']:.3e}` |")
    L.append("")
    L.append("### 3.1 Harmonized Raw ACT DR6.02 (`n = 1590`) Conventions & Self-Ref `1650×1650` SACC Audit")
    L.append("")
    ac = b3["raw_sacc_act_harmonization"]["conventions"]
    sr = b3["raw_sacc_act_selfref_1650"]
    L.append("| ACT DR6.02 Joint `n=1590` Convention | $\\hat\\beta(\\rho=0) \\pm \\sigma$ [deg] | Exact $\\Delta\\text{BIC}=0$ Crossing | $B_{10}(\\tau=0.30^\\circ, \\rho=0.50)$ |")
    L.append("| :--- | :---: | :---: | :---: |")
    for lbl, ck in (
        ("Seat 2 $p_{\\rm eff}$-calibrated (`[1000.5, 3000.5]`)", "seat2_peff_1000p5_3000p5"),
        ("**Raw uncalibrated ($p_{\\rm eff}\\equiv 1$, harmonized)**", "raw_peff_eq_1"),
        ("Seat 5 Table-1 sensitivity (`[lmin, 4000.5]`)", "seat5_table1_sensitivity_4000p5"),
    ):
        c = ac[ck]
        L.append(f"| {lbl} | `{c['rho0_beta_deg']:+.6f}° ± {c['rho0_sigma_deg']:.6f}°` | **`{c['BIC_crossing_exact']:.9f}`** (`{c['BIC_crossing_exact']:.6f}`) | `{c['B10_tau0p30_rho0p50']:.6f}` |")
    L.append("")
    L.append(f"- **Raw ACT Crossing Cross-Checks:** Clean-room **`{ac['raw_peff_eq_1']['BIC_crossing_exact']:.9f}`** (`0.152593`; Wave-3 `round(dbic,4)` bug reproduced at `{ac['raw_peff_eq_1']['BIC_crossing_round4_artifact']:.9f}`); `|diff vs N1-4| = {b3['raw_sacc_act_harmonization']['raw_crossing_diff_vs_N1_4']:.3e}`, `|diff vs N1-2| = {b3['raw_sacc_act_harmonization']['raw_crossing_diff_vs_N1_2']:.3e}`.")
    L.append(f"- **Raw SACC ACT Self-Ref (`30 × 55 = 1650`):** `max omitted inter-bin |corr| =` **`{sr['max_omitted_inter_bin_abs_corr']:.5f}`** (`{sr['max_omitted_inter_bin_abs_corr']:.12f}`, `p99 = {sr['p99_omitted_inter_bin_abs_corr']:.5f}`, `median = {sr['median_omitted_inter_bin_abs_corr']:.5f}`, `|diff vs N1-2| = {sr['abs_diff_vs_N1_2']:.3e}`).")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 4. Independent Scientific Spot-Checks of `N1-2` & `N1-3` Wave-5 + Raw-FITS Integrity")
    L.append("")
    s2 = b4["n1_2_spotchecks"]
    s3 = b4["n1_3_spotchecks"]
    ast2 = s2["unified_solver_ast_audit"]
    rec2 = s2["noiseless_recovery_18"]
    t32 = s2["theorem_3_2_codex_4ch_h1_ce"]
    cp2 = s2["mc_and_clopper_pearson_audit"]
    L.append(f"- **`N1-2` Unified Production Solver AST Audit:** `UnifiedBoundedProfileEngine.fit_production` signature = `{ast2['fit_production_args']}`, `class_has_multistart_arg = {ast2['class_has_multistart_arg']}`, `{ast2['n_fit_production_calls']}` unified call sites -> **`zero_multistart_toggle_split_verified = {ast2['zero_multistart_toggle_split_verified']}`**.")
    L.append(f"- **`N1-2` Independent `18/18` Noiseless Recovery & `0/48` PSD Audit:** `psd_all_zero = {s2['psd_0_of_48_all_6_cases']}`, `18/18` recovered with **`{rec2['branch_flips']}` flips**, `max |err| all 18 = {rec2['max_abs_err_all18_deg']:.3e}°`, **BOTH `H3` `5°` recoveries `max |err| = {rec2['max_abs_err_h3_5deg']:.3e}° < 1e-8°`**.")
    L.append(f"- **`N1-2` Codex 4-Channel `H1` Theorem 3.2 Nonlinear Counterexample:** `all_5_points_verified = {t32['all_5_points_verified']}` (`a = 0, 0.001, 0.1, 1.0, 2.0 deg`: all `chi2 < 1e-30`, `rank = 4/5`, strictly PD diagonal `S_fg`, `beta''(0) = {t32['analytic_d2beta_da2_at_0_rad_inv']:.6f}`); 3-bin achromatic `det = {t32['three_bin_achromatic_det']:.1f}`, `rank = {t32['three_bin_achromatic_rank']}/6`, logical wording repaired = `{t32['logical_wording_repaired']}`.")
    L.append(f"- **`N1-2` MC Non-Convergences & `246/246` Clopper–Pearson CIs:** **`{cp2['total_non_converged']}/{cp2['total_mc_fits']}`** MC non-convergences; **`{cp2['n_cp_intervals_checked']}`** Clopper–Pearson 95% CIs verified via `scipy.stats.beta.ppf` with **`{cp2['n_cp_errors']}` errors**, **`max_err = {cp2['max_cp_endpoint_err']:.1f}`**, **`{cp2['n_count_invariant_errors']}` count-feasibility violations**.")
    L.append(f"- **`N1-3` Corrected `0.5x` Circular-Complex Low-Band RMS:** Clean-room **`{s3['theorem1_circular_complex_0p5x']['same_seed_20261231']['rms_dphi_deg']:.7f}°`** (`|diff vs N1-3| = {s3['theorem1_circular_complex_0p5x']['abs_diff_vs_N1_3_same_seed']:.3e}`; independent seed `202612399` = `{s3['theorem1_circular_complex_0p5x']['independent_seed_202612399']['rms_dphi_deg']:.7f}°`; Wave-4 `1.0x` bug = `{s3['theorem1_circular_complex_0p5x']['wave4_doubled_bug_contrast']['rms_dphi_deg']:.7f}°`, ratio `{s3['theorem1_circular_complex_0p5x']['ratio_exact_over_bug']:.5f}`).")
    L.append(f"- **`N1-3` Raw SACC Per-Array ACT Peaks (`3–10` / `4–10`):** `all_5_arrays_match = {b3['raw_sacc_act_peaks_and_odd_even']['all_5_arrays_peak_sets_match_N1_3_and_N1_4']}`, max odd/even diff vs `N1-3` = `{b3['raw_sacc_act_peaks_and_odd_even']['max_odd_even_diff_vs_N1_3']:.3e}`.")
    L.append(f"- **`N1-3` Raw HiLLiPoP `100Ax100B` `1°` Uniform Injection:** 2-param `even = {s3['hillipop_1deg_injection_and_oddeven']['100Ax100B_2param_even_deg']:.6f}°`, `odd = {s3['hillipop_1deg_injection_and_oddeven']['100Ax100B_2param_odd_deg']:.6f}°`, contrast = **`{s3['hillipop_1deg_injection_and_oddeven']['100Ax100B_2param_contrast_deg']:+.6f}°`**; 3-param complement-window contrast = `{s3['hillipop_1deg_injection_and_oddeven']['100Ax100B_3param_contrast_deg']:+.3e}°`; max diff across all 6 pairs vs `N1-3` = `{s3['hillipop_1deg_injection_and_oddeven']['max_abs_diff_vs_N1_3_all_6_pairs']:.3e}`.")
    L.append(f"- **`N1-3` Prose & Attribution Hygiene:** Obsolete conjugation prose removed = **`{s3['obsolete_conjugation_prose_removed']}`** (`hits = {len(s3['obsolete_conjugation_hits'])}`), `Erler et al. (2019, arXiv:1809.06446)` = `{s3['erler_2019_attribution_ok']}`.")
    rf = b1["raw_fits_hillipop_integrity"]
    L.append(f"- **Raw-FITS HiLLiPoP & Manifest Integrity:** `data/manifest.json` `{b1['files_sha256_matched']}/{b1['files_in_manifest']}` matched (`{b1['total_gib']:.4f} GiB`, `PermErr = {b1['permission_errors_count']}`, UTF-8-safe `icacls = {b1['all_icacls_readable_users_everyone']}`); ZERO-NPZ `{rf['n_raw_fits_ingested']}`-FITS rebuild of `{rf['n_arrays_rebuilt']}` arrays (`c_mc = {rf['c_mc_cal_rebuilt']:.12f}`, max rel diff vs NPZ oracle = `{rf['max_15array_rel_frob_vs_npz_oracle']:.3e}`).")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 5. Priority 3 (`Blocker #8`) — Hardened Verification & 8-Case Codex-Grade Adversarial Negative Controls")
    L.append("")
    L.append(f"- **Hardened Live Audit (`N1-2`, `N1-3`, `N1-4` Wave-5 Markdown + JSON):** **`{b5a['n_cells_verified']}`** individual table/labeled numeric cells & displayed denominator tokens verified: **`{b5a['n_transcription_mismatches']}`** transcription mismatches, **`{b5a['n_physics_failures']}`** physics/invariant failures, **`{b5a['n_schema_errors']}`** schema errors -> **`{b5a['verdict']}`**.")
    L.append(f"- **Banned Hype & Retired Claims Scan:** **`{b6['n_hype_hits']}`** banned hype hits, **`{b6['n_retired_hits']}`** retired claim hits.")
    L.append(f"- **8-Case Codex-Grade In-Memory Adversarial Negative-Control Suite (Zero Disk Writes):** **`{b5b['n_rejected']}/{b5b['n_controls']}` REJECTED (`all_8_rejected = {b5b['all_8_rejected']}`)**.")
    L.append("")
    L.append("| Negative Control ID | Adversarial In-Memory Corruption | Outcome | Rejected? |")
    L.append("| :--- | :--- | :---: | :---: |")
    for nck, ncv in b5b["controls"].items():
        if "json_only_verdict" in ncv:
            out_s = f"JSON=`{ncv['json_only_verdict']}`, Sync=`{ncv['sync_json_md_verdict']}`"
        elif "n1_2_mutated_verdict" in ncv:
            out_s = f"N1-2=`{ncv['n1_2_mutated_verdict']}`, N1-4=`{ncv['n1_4_mutated_verdict']}`"
        else:
            out_s = f"`{ncv['verdict']}`"
        L.append(f"| `{nck}` | {ncv['attack']} | {out_s} | **`{ncv['rejected']}`** |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 6. Full 64-Hex SHA-256 Cryptographic Receipts")
    L.append("")
    L.append("### 6.1 All `9/9` Pinned Authoritative Wave-5 Targets Verified")
    L.append("")
    L.append("| Target Artifact | Bytes | Full 64-Hex SHA-256 | Matches Pinned? |")
    L.append("| :--- | ---: | :--- | :---: |")
    for rel, info in b1["pinned_wave5_targets"].items():
        L.append(f"| `{rel}` | `{info['bytes']}` | `{info['actual_sha256']}` | **`{info['matches_pinned']}`** |")
    L.append("")
    L.append("### 6.2 All `16/16` Earlier `wave1..wave4` Files in `seat-5/` Preserved Byte-Identical Untouched")
    L.append("")
    L.append("| Frozen File (`seat-5/`) | Bytes | Full 64-Hex SHA-256 | Intact? |")
    L.append("| :--- | ---: | :--- | :---: |")
    for fname, info in b1["frozen_seat5_receipts"].items():
        L.append(f"| `{fname}` | `{info['bytes']}` | `{info['actual_sha256']}` | **`{info['intact']}`** |")
    L.append("")
    return "\n".join(L) + "\n"


def self_audit_wave5_report(res: Dict[str, Any], md5: str) -> Dict[str, Any]:
    errs: List[str] = []
    # 1. Verify all 9 pinned target full 64-hex hashes + all 16 frozen seat-5 full 64-hex hashes appear verbatim
    for rel, info in res["block1_integrity_and_raw_hillipop"]["pinned_wave5_targets"].items():
        if info["actual_sha256"] not in md5:
            errs.append(f"Missing full 64-hex SHA-256 for pinned target {rel}")
    for fname, info in res["block1_integrity_and_raw_hillipop"]["frozen_seat5_receipts"].items():
        if info["actual_sha256"] not in md5:
            errs.append(f"Missing full 64-hex SHA-256 for frozen seat-5 file {fname}")
    # 2. Verify key benchmark strings appear verbatim in rendered report
    must_contain = [
        "1.979274875°",
        "2.847058",
        "0.005346",
        "0.178793844",
        "1.308663048685",
        "-0.433960304°",
        "1.999288318",
        "0.001196853 pp",
        "0.152592817",
        "0.04720",
        "0.0002937°",
        "+0.055556°",
        "8/8",
    ]
    for tok in must_contain:
        if tok not in md5:
            errs.append(f"Missing expected verified benchmark token {tok!r} in wave5_verification_report.md")
    # 3. Scan generated report for zero banned hype & retired claims
    hype_self = scan_banned_hype_and_retired({"seat-5/wave5_verification_report.md": md5})
    if hype_self["n_hype_hits"] != 0 or hype_self["n_retired_hits"] != 0:
        errs.append(f"Self report hype/retired hit: {hype_self}")
    return {
        "n_checks": len(res["block1_integrity_and_raw_hillipop"]["pinned_wave5_targets"])
        + len(res["block1_integrity_and_raw_hillipop"]["frozen_seat5_receipts"])
        + len(must_contain)
        + 1,
        "n_errors": len(errs),
        "errors": errs,
        "passed": len(errs) == 0,
    }


# =============================================================================
# MAIN ENTRY POINT (ENFORCES STRICT NON-ZERO EXIT CODE ON ANY FAILURE!)
# =============================================================================
def main() -> int:
    t_start = time.perf_counter()
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print("=" * 84)
    print("SEAT N1-5 WAVE 5 HARDENED CLEAN-ROOM VERIFICATION (CODEX R3 PRIORITIES 3, 5, 7)")
    print("=" * 84)

    # Load all 3 authoritative Wave-5 JSONs & Reports with strict RFC-8259 parsing
    j2 = load_strict_json(PROJECT_ROOT / "seat-2/wave5_closeout_results.json")
    md2 = (PROJECT_ROOT / "seat-2/wave5_closeout_report.md").read_text(encoding="utf-8")
    j3 = load_strict_json(PROJECT_ROOT / "seat-3/wave5_closeout.json")
    md3 = (PROJECT_ROOT / "seat-3/wave5_closeout_report.md").read_text(encoding="utf-8")
    j4 = load_strict_json(PROJECT_ROOT / "seat-4/wave5_redteam_closeout.json")
    md4 = (PROJECT_ROOT / "seat-4/wave5_redteam_closeout.md").read_text(encoding="utf-8")

    # Execute clean-room independent verification blocks
    b1, raw_bundle = run_block1_integrity_and_raw_hillipop()
    b2 = run_block2_percival_lollipop(j2, j4)
    b3 = run_block3_ce1b_and_raw_sacc_act(raw_bundle, j2, j3, j4)
    b4 = run_block4_spotchecks_n1_2_and_n1_3(
        raw_bundle,
        b2["noiseless_recoveries"],
        b3["act_noiseless_recoveries"],
        j2,
        md2,
        j3,
        md3,
    )

    del raw_bundle
    gc.collect()

    raw_ref = {
        "percival_sigma_deg": b2["ell_2_30_percival_exact"]["sigma_percival_exact_deg"],
        "lollipop_T": b2["ell_2_300"]["wishart_pivot_T"],
        "ce1b_snr_ana_intdf": b3["ce1b_part_A_clean_room"]["stacked_SNR_analytic_intdf"],
        "ce1b_g_twist_81": b3["ce1b_part_B_clean_room"]["g_twist_81"],
        "ce1b_psi_tb_deg": b3["ce1b_part_B_clean_room"]["psi_TB_353_deg"],
        "ce1b_e_over_b": b3["ce1b_part_B_clean_room"]["E_over_B_353"],
        "ce1b_twist_inc_pp": b3["ce1b_part_B_clean_room"]["twist_decorr_increment_pp"],
        "act_raw_crossing": b3["raw_sacc_act_harmonization"]["conventions"]["raw_peff_eq_1"]["BIC_crossing_exact"],
        "act_cal_crossing": b3["raw_sacc_act_harmonization"]["conventions"]["seat2_peff_1000p5_3000p5"]["BIC_crossing_exact"],
        "act_s5_crossing": b3["raw_sacc_act_harmonization"]["conventions"]["seat5_table1_sensitivity_4000p5"]["BIC_crossing_exact"],
        "act_selfref_max_corr": b3["raw_sacc_act_selfref_1650"]["max_omitted_inter_bin_abs_corr"],
        "act_peaks": b3["raw_sacc_act_peaks_and_odd_even"]["arrays"],
        "thm1_low_rms_deg": b4["n1_3_spotchecks"]["theorem1_circular_complex_0p5x"]["same_seed_20261231"]["rms_dphi_deg"],
        "hp_100AB_1deg_contrast": b4["n1_3_spotchecks"]["hillipop_1deg_injection_and_oddeven"]["100Ax100B_2param_contrast_deg"],
        "eskilt_gamma_ac_deg": b4["n1_3_spotchecks"]["eskilt_2023_S5_independent"]["gamma_ac_deg"],
    }

    # Block 5: Hardened Live Scientific Verification + 8-Case Adversarial Negative-Control Suite
    t5 = time.perf_counter()
    print("[Block 5 | Priority 3] Running Hardened Live Audit across N1-2, N1-3, N1-4 Markdown & JSON...")
    b5_live = evaluate_wave5_hardened(j2, md2, j3, md3, j4, md4, raw_ref)
    b5_live["runtime_sec"] = round(time.perf_counter() - t5, 3)
    print(
        f"  [Block 5 Live] {b5_live['n_cells_verified']} cells verified, mismatches={b5_live['n_transcription_mismatches']}, "
        f"phys_fail={b5_live['n_physics_failures']}, schema_err={b5_live['n_schema_errors']} -> {b5_live['verdict']}"
    )
    b5_nc = run_block5_eight_adversarial_negative_controls(j2, md2, j3, md3, j4, md4, raw_ref)

    # Block 6: Banned Hype & Retired Claims Audit
    b6_hype = scan_banned_hype_and_retired({
        "seat-2/wave5_closeout_report.md": md2,
        "seat-3/wave5_closeout_report.md": md3,
        "seat-4/wave5_redteam_closeout.md": md4,
    })

    _, peak_rss = get_rss_mb()
    total_sec = round(time.perf_counter() - t_start, 3)

    # Assemble 10 Strict Binary Gates (G1..G9 now; G10 after programmatic rendering & self-audit)
    g1_ok = (
        b1["all_9_pinned_targets_match"]
        and b1["all_16_frozen_seat5_intact"]
        and b1["manifest_sha256_matches_expected"]
        and b1["files_sha256_matched"] == 584
        and b1["files_in_manifest"] == 584
        and b1["permission_errors_count"] == 0
        and b1["sha256_mismatches_count"] == 0
        and b1["byte_mismatches_count"] == 0
        and b1["total_bytes"] == 1355626386
        and b1["all_icacls_readable_users_everyone"]
        and (not b1["raw_fits_hillipop_integrity"]["cached_npz_used_as_input"])
        and b1["raw_fits_hillipop_integrity"]["max_15array_rel_frob_vs_npz_oracle"] < 1e-11
    )
    p2 = b2["ell_2_30_percival_exact"]
    g2_ok = (
        p2["matches_N1_2_N1_4_Codex_lt_1e9"]
        and abs(b2["ell_2_300"]["wishart_pivot_T"] - 2.8470577348989603) < 1e-6
        and abs(b2["ell_2_300"]["wishart_pivot_p"] - 0.005345621523361125) < 1e-6
        and b2["full_897x897_rank"] == 399
        and b2["eb_299x299_rank"] == 299
    )
    g3_ok = (
        b3["ce1b_part_A_clean_room"]["matches_N1_4_lt_1e12"]
        and b3["ce1b_part_B_clean_room"]["matches_N1_4_lt_1e12"]
        and abs(b3["ce1b_part_A_clean_room"]["stacked_SNR_wishart_independent_seed202612315"] - b3["ce1b_part_A_clean_room"]["stacked_SNR_analytic_intdf"]) < 0.005
    )
    g4_ok = (
        b3["raw_sacc_act_harmonization"]["raw_crossing_harmonized_0p152593_verified"]
        and b3["raw_sacc_act_harmonization"]["cal_crossing_diff_vs_N1_2"] < 1e-8
        and b3["raw_sacc_act_selfref_1650"]["verified_0p04720"]
    )
    s2c = b4["n1_2_spotchecks"]
    g5_ok = (
        s2c["unified_solver_ast_audit"]["zero_multistart_toggle_split_verified"]
        and s2c["psd_0_of_48_all_6_cases"]
        and s2c["noiseless_recovery_18"]["n_cases"] == 18
        and s2c["noiseless_recovery_18"]["branch_flips"] == 0
        and s2c["noiseless_recovery_18"]["max_abs_err_all18_deg"] < 1e-8
        and s2c["noiseless_recovery_18"]["max_abs_err_h3_5deg"] < 1e-8
        and s2c["theorem_3_2_codex_4ch_h1_ce"]["all_5_points_verified"]
        and s2c["theorem_3_2_codex_4ch_h1_ce"]["three_bin_achromatic_rank"] == 6
        and s2c["theorem_3_2_codex_4ch_h1_ce"]["logical_wording_repaired"]
        and s2c["mc_and_clopper_pearson_audit"]["total_mc_fits"] == 13000
        and s2c["mc_and_clopper_pearson_audit"]["total_non_converged"] == 0
        and s2c["mc_and_clopper_pearson_audit"]["n_cp_intervals_checked"] == 246
        and s2c["mc_and_clopper_pearson_audit"]["n_cp_errors"] == 0
        and s2c["mc_and_clopper_pearson_audit"]["n_count_invariant_errors"] == 0
        and s2c["mc_and_clopper_pearson_audit"]["max_cp_endpoint_err"] == 0.0
    )
    s3c = b4["n1_3_spotchecks"]
    g6_ok = (
        s3c["theorem1_circular_complex_0p5x"]["abs_diff_vs_N1_3_same_seed"] < 1e-12
        and abs(s3c["theorem1_circular_complex_0p5x"]["same_seed_20261231"]["rms_dphi_deg"] - 0.00029367368901547797) < 1e-9
        and b3["raw_sacc_act_peaks_and_odd_even"]["all_5_arrays_peak_sets_match_N1_3_and_N1_4"]
        and b3["raw_sacc_act_peaks_and_odd_even"]["max_odd_even_diff_vs_N1_3"] < 1e-9
        and s3c["hillipop_1deg_injection_and_oddeven"]["max_abs_diff_vs_N1_3_all_6_pairs"] < 1e-9
        and abs(s3c["hillipop_1deg_injection_and_oddeven"]["100Ax100B_2param_contrast_deg"] - 0.05555583136057596) < 1e-8
        and abs(s3c["hillipop_1deg_injection_and_oddeven"]["100Ax100B_3param_contrast_deg"]) < 1e-12
        and s3c["obsolete_conjugation_prose_removed"]
        and s3c["erler_2019_attribution_ok"]
    )
    g7_ok = bool(b5_live["passed"])
    g8_ok = bool(b5_nc["all_8_rejected"])
    g9_ok = (
        b6_hype["n_hype_hits"] == 0
        and b6_hype["n_retired_hits"] == 0
        and peak_rss < 2048.0
        and all(b1["environment"]["threads_env"][k] == "2" for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"))
    )

    gates: Dict[str, Any] = {
        "G1_Pinned9_Frozen16_Manifest584_RawFITS": {
            "description": "9/9 pinned Wave-5 SHA-256, 16/16 frozen seat-5 intact, 584/584 manifest (1.2625 GiB), ZERO-NPZ 36-FITS rebuild",
            "evidence": f"Pinned9={b1['all_9_pinned_targets_match']}, Frozen16={b1['all_16_frozen_seat5_intact']}, Data={b1['files_sha256_matched']}/584, RawFITS rel={b1['raw_fits_hillipop_integrity']['max_15array_rel_frob_vs_npz_oracle']:.2e}",
            "pass": bool(g1_ok),
        },
        "G2_Priority7_Percival_Eq8_18_Exact_LoLLiPoP": {
            "description": "Exact Percival (2014) Eqs. 8 & 18 full denominator on LoLLiPoP [2,30] (<1e-9 vs N1-2/N1-4/Codex) + Wishart T",
            "evidence": f"sigma_Percival={p2['sigma_percival_exact_deg']:.9f} deg (diffs {p2['abs_diff_vs_N1_2_deg']:.1e}/{p2['abs_diff_vs_N1_4_deg']:.1e}), T={b2['ell_2_300']['wishart_pivot_T']:.6f}, p={b2['ell_2_300']['wishart_pivot_p']:.6f}",
            "pass": bool(g2_ok),
        },
        "G3_Priority5_CE1B_PartA_And_PartB_Lt_1e12": {
            "description": "Clean-room CE-1B Part A (23-bin df_int SNR) & Part B (ell=81 damped-cosine 6-latent T1+T2) < 1e-12 vs N1-4",
            "evidence": f"PartA max_diff={b3['ce1b_part_A_clean_room']['max_deterministic_diff_vs_N1_4']:.2e} (SNR={b3['ce1b_part_A_clean_room']['stacked_SNR_analytic_intdf']:.9f}), PartB max_diff={b3['ce1b_part_B_clean_room']['max_deterministic_diff_vs_N1_4']:.2e}",
            "pass": bool(g3_ok),
        },
        "G4_Priority5_Raw_ACT_BIC_And_SelfRef_SACC": {
            "description": "Raw SACC ACT BIC crossing harmonized (0.152593), calibrated (0.138740), & self-ref 1650x1650 max|corr| = 0.04720",
            "evidence": f"raw_cross={b3['raw_sacc_act_harmonization']['conventions']['raw_peff_eq_1']['BIC_crossing_exact']:.9f}, cal_cross={b3['raw_sacc_act_harmonization']['conventions']['seat2_peff_1000p5_3000p5']['BIC_crossing_exact']:.6f}, selfref={b3['raw_sacc_act_selfref_1650']['max_omitted_inter_bin_abs_corr']:.5f}",
            "pass": bool(g4_ok),
        },
        "G5_N1_2_UnifiedSolver_H3_5deg_Thm32_MC_246CP": {
            "description": "AST zero multistart split, 0/48 PSD, 18/18 recovery (H3 5 deg <1e-8), 4ch H1 CE, 0/13,000 nonConv, 246/246 CP (max_err=0)",
            "evidence": f"AST={s2c['unified_solver_ast_audit']['zero_multistart_toggle_split_verified']}, H3_5deg={s2c['noiseless_recovery_18']['max_abs_err_h3_5deg']:.2e}, 4chCE={s2c['theorem_3_2_codex_4ch_h1_ce']['all_5_points_verified']}, MC={s2c['mc_and_clopper_pearson_audit']['total_non_converged']}/13000, CP=246/246 (err=0.0)",
            "pass": bool(g5_ok),
        },
        "G6_N1_3_Circular0p5x_ACTPeaks_1deg_ProseClean": {
            "description": "0.5x circular RMS (0.0002937 deg), raw SACC ACT peaks (3-10/4-10), 100Ax100B 1 deg (+0.055556 deg), obsolete prose removed",
            "evidence": f"RMS={s3c['theorem1_circular_complex_0p5x']['same_seed_20261231']['rms_dphi_deg']:.7f}, ACT_pks=5/5, 100AB={s3c['hillipop_1deg_injection_and_oddeven']['100Ax100B_2param_contrast_deg']:+.6f}, ConjRemoved={s3c['obsolete_conjugation_prose_removed']}",
            "pass": bool(g6_ok),
        },
        "G7_Priority3_Hardened_Live_MD_JSON_Audit": {
            "description": "Hardened raw-table, displayed-denominator, event-feasibility, recomputed-error, & BIC/Percival audit across N1-2/3/4",
            "evidence": f"{b5_live['n_cells_verified']} cells checked, mism={b5_live['n_transcription_mismatches']}, phys_fail={b5_live['n_physics_failures']}, schema_err={b5_live['n_schema_errors']}",
            "pass": bool(g7_ok),
        },
        "G8_Priority3_Eight_Codex_Adversarial_Controls": {
            "description": "8-case in-memory Codex-grade adversarial negative-control suite (NC1..NC8) rejects ALL 8 corruptions",
            "evidence": f"{b5_nc['n_rejected']}/{b5_nc['n_controls']} adversarial corruptions strictly REJECTED (FAIL)",
            "pass": bool(g8_ok),
        },
        "G9_ZeroHype_CPUOnly_RFC8259_RAM": {
            "description": "Zero banned hype / retired claims, CPU-only OMP/MKL/OPENBLAS/NUMEXPR=2, Peak RSS < 2,048 MB, strict RFC-8259",
            "evidence": f"hype={b6_hype['n_hype_hits']}, retired={b6_hype['n_retired_hits']}, PeakRSS={peak_rss:.1f} MB, threads=2/2/2/2",
            "pass": bool(g9_ok),
        },
        "G10_Programmatic_Report_SelfAudit_And_Frozen16": {
            "description": "100% programmatic Markdown rendered from parsed RFC-8259 JSON, self-audited 0 drift, & 16/16 frozen seat-5 preserved",
            "evidence": "pending_render",
            "pass": False,
        },
    }

    res: Dict[str, Any] = {
        "seat": "N1-5 (Hardened Independent Verifier)",
        "wave": "Wave 5 Clean-Room Verification (Closing Codex Round 3 Priorities 3, 5, 7)",
        "utc_timestamp": utc_now,
        "total_runtime_sec": total_sec,
        "peak_rss_mb": round(float(peak_rss), 2),
        "seat6_accessed": False,
        "overall_verdict": "PENDING",
        "gates_passed": 0,
        "gates_total": 10,
        "strict_binary_gates": gates,
        "block1_integrity_and_raw_hillipop": b1,
        "block2_priority7_percival_lollipop": b2,
        "block3_priority5_ce1b_and_raw_act": b3,
        "block4_spotchecks_n1_2_and_n1_3": b4,
        "block5_hardened_audit_live": b5_live,
        "block5_eight_adversarial_negative_controls": b5_nc,
        "block6_hype_and_retired_scan": b6_hype,
        "block6_self_audit": {},
    }

    # First serialize cleanly, check G10 via programmatic render + self-audit + re-verify 16/16 frozen files
    res_clean = to_native_py(res)
    # Tentatively set G10 to test exact rendered text
    res_clean["strict_binary_gates"]["G10_Programmatic_Report_SelfAudit_And_Frozen16"]["pass"] = True
    pre_pass_count = sum(1 for v in res_clean["strict_binary_gates"].values() if v["pass"])
    res_clean["gates_passed"] = int(pre_pass_count)
    res_clean["overall_verdict"] = "PASS" if pre_pass_count == 10 else "FAIL"

    md_preview = render_wave5_report_markdown(res_clean)
    self_aud = self_audit_wave5_report(res_clean, md_preview)
    post_frozen_ok = all(sha256_file(SEAT5_DIR / fn) == eh for fn, eh in FROZEN_SEAT5_WAVE1_TO_WAVE4.items())
    g10_ok = bool(self_aud["passed"] and post_frozen_ok)

    res_clean["block6_self_audit"] = self_aud
    res_clean["strict_binary_gates"]["G10_Programmatic_Report_SelfAudit_And_Frozen16"]["pass"] = g10_ok
    res_clean["strict_binary_gates"]["G10_Programmatic_Report_SelfAudit_And_Frozen16"]["evidence"] = (
        f"self_checks={self_aud['n_checks']}, errors={self_aud['n_errors']}, post_frozen16={post_frozen_ok}"
    )
    final_pass_count = sum(1 for v in res_clean["strict_binary_gates"].values() if v["pass"])
    res_clean["gates_passed"] = int(final_pass_count)
    res_clean["overall_verdict"] = "PASS" if final_pass_count == 10 else "FAIL"

    # Write strict RFC-8259 JSON, parse back strictly (rejecting dup keys & non-finite constants),
    # then render final Markdown strictly from the PARSED JSON object!
    json_out = SEAT5_DIR / "wave5_verification_results.json"
    json_text = json.dumps(res_clean, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    json_out.write_text(json_text, encoding="utf-8")
    parsed_back = parse_strict_rfc8259(json_out.read_text(encoding="utf-8"), str(json_out))

    md_out = SEAT5_DIR / "wave5_verification_report.md"
    md_final = render_wave5_report_markdown(parsed_back)
    md_out.write_text(md_final, encoding="utf-8")

    # Final self-audit on actual disk markdown & final post-write check on all 16 frozen seat-5 files
    final_self = self_audit_wave5_report(parsed_back, md_out.read_text(encoding="utf-8"))
    final_frozen16 = all(sha256_file(SEAT5_DIR / fn) == eh for fn, eh in FROZEN_SEAT5_WAVE1_TO_WAVE4.items())

    print("=" * 84)
    print(f"OVERALL WAVE-5 VERDICT: {parsed_back['overall_verdict']} ({parsed_back['gates_passed']}/10 gates passed)")
    print(f"  JSON:   {json_out} (SHA-256 = {sha256_file(json_out)})")
    print(f"  Report: {md_out} (SHA-256 = {sha256_file(md_out)})")
    print(f"  Script: {Path(__file__)} (SHA-256 = {sha256_file(Path(__file__))})")
    print(f"  Self-Audit Passed: {final_self['passed']} (errors={final_self['n_errors']}) | Post-Write Frozen 16/16: {final_frozen16}")
    print("=" * 84)

    if parsed_back["overall_verdict"] != "PASS" or (not final_self["passed"]) or (not final_frozen16):
        for gk, gv in parsed_back["strict_binary_gates"].items():
            if not gv["pass"]:
                print(f"  FAILED GATE: {gk} -> {gv['evidence']}", file=sys.stderr)
        if not final_self["passed"]:
            print(f"  SELF-AUDIT ERRORS: {final_self['errors']}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
