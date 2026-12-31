"""
Seat N1-5 (Independent Numerical Verifier) — Wave 4 Clean-Room Verification Suite
Topic N1: Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation
          in Public ACT and Planck Spectra

PURPOSE (Closing Codex Round 2 Blocker #8 & §4.4, §4.7, §5.1–§5.4, §7 Completely):
  1. ZERO cached-NPZ reliance: rebuilds ALL 15 HiLLiPoP common-spec arrays (including
     the full 48 x 60 x 60 calibrated bandpower covariance, 48 x 60 obs vector, c_mc,
     MBB SEDs, and HFI prior precision) 100% directly from the 36 raw HiLLiPoP FITS
     files and raw Planck PR3 theory under data/, runs ALL 80 intermediate P1.4 matrix
     checks strictly on raw-rebuilt arrays, and compares against seat-2's NPZ ONLY at
     the end (< 1e-11).
  2. Independent verification of ALL Wave-4 upstream closeouts (Seat N1-2, N1-3, N1-4):
     - Seat N1-2: 0/48 PSD noiseless skies (H1, H2, H3 x {0, 0.28 deg}), 18/18 noiseless
       finite-angle recovery on [-22, +22] deg (0.3 & 5.0 deg, < 1e-8 deg, 0 branch
       flips), Codex 3-bin F=1 Thm 3.2 counterexample (rank 6/6, det=-4), ALL 246/246
       exact scipy.stats.beta.ppf Clopper-Pearson 95% CIs (unconditional n=500 AND
       conditional n_pd), fixed-cal H2 collapse (14.0%–16.2%), raw ACT dual-range EE
       calibration ([1000.5, 3000.5] aligned + raw p_eff=1 + [lmin_i, 4000.5] sensitivity),
       and raw LoLLiPoP rank-399 / EB rank-299 / Wishart pivot T = 2.8471.
     - Seat N1-3: Codex R2 Thm 1 necessity CE (max|W-1/4| < 1e-15, min_eig=1.0), Thm 2A
       out-of-span g_null (rank=6, < 1e-15 rad), exact S_5 = {1, x^-0.42, x^-1, x, x^-0.42 ln x}
       on raw Eskilt 2023 (+0.290434 +/- 0.071366 deg, +4.0696 sigma) + all 12 leakage
       values (fixing +0.853138, -0.096897, +0.005733 deg), raw HiLLiPoP standardized WL
       (+8.1427 deg / +4.0053 sigma) & 6-pair odd/even (fixing 143Ax143B +0.59851 / +0.42049),
       exact 36/72/126/252 family counts, and Erler et al. (2019, arXiv:1809.06446).
     - Seat N1-4: Blocker #7 governance (zero hardcoded observational pass booleans, strict
       SYNTHETIC EXISTENCE CONSTRUCTION / OPEN scope), EXACT CE-1B spec (dust_amp=3200,
       23 bins, standardized H_ij = E[P_i^* P_j], latent-field real 8-field Wishart &
       independent Jacobian analytic SNR = 0.17879 sigma), CE-2E (1.8629, 2.1678), AND
       ALL 8/8 counterexamples CE-W2-1 .. CE-W2-8 explicitly verified (fixing CE-W2-5 std
       to exact 2.027707 deg, exact analytic CE-W2-7 1.9270%, native NSIDE=512 PySM2
       scipy.special.sph_harm_y CE-W2-8 sign flip +25.17284 -> -26.76228 & spatial-SED
       shell injection into raw LoLLiPoP C_ell).
  3. Strict row-specific Markdown table & labeled-cell numeric audit across ALL THREE
     Wave-4 reports (seat-2, seat-3, seat-4): ZERO whole-file substring greps, ZERO
     hardcoded expected numeric literals, ZERO silent dict .get() fallbacks!
  4. Mandatory 5-poison in-memory negative-control suite (NC-1 .. NC-5, Codex §5.3)
     executed on the EXACT live verifier evaluator without writing to disk, asserting
     5/5 deliberate corruptions flip strictly from PASS -> FAIL!
  5. Strict reproducibility & zero-drift report generation: exact 1.2625 GiB payload size
     (584/584 SHA-256 matched, 0 PermissionError), 13/13 frozen seat-5 Wave 1-3 files
     untouched, exact Python/NumPy/SciPy/Astropy versions, 4-command executable rebuild
     sequence, full 64-hex SHA-256 digests, strict RFC-8259 JSON (allow_nan=False), and
     programmatic report rendering from JSON followed by immediate zero-drift self-audit.

HARDWARE & SAFETY:
  - CPU-only, ZERO GPU, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, Peak RSS < 2,048 MB.
  - Strictly additive inside seat-5/ (NEVER touches wave1_*, wave2_*, wave3_*).
  - ZERO code imported or copied from seat-1, seat-2, seat-3, or seat-4.
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import copy
import ctypes
import gc
import hashlib
import json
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
from scipy import integrate, linalg, optimize, special, stats

# =============================================================================
# PATHS, CONSTANTS & FROZEN ARCHIVE RECEIPTS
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
H_OVER_KB_GHZ = (H_PLANCK * 1e9) / K_BOLTZ  # 0.04799243073366221 K/GHz
T_CMB = 2.7255

FROZEN_SEAT5_SHA256 = {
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
}

BANNED_HYPE_TERMS = [
    "bulletproof",
    "referee-proof",
    "irrefutable",
    "global first",
    "nobel discovery",
    "unassailable",
]


# =============================================================================
# LOW-LEVEL UTILITIES: WIN32 RSS, SHA-256, STRICT JSON, CLOPPER-PEARSON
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


def load_strict_json(path: Path) -> Any:
    def _reject_const(tok: str) -> None:
        raise ValueError(f"Non-RFC8259 constant {tok!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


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


def clopper_pearson_95(k: int, n: int) -> Tuple[float, float]:
    if n <= 0 or k < 0 or k > n:
        raise ValueError(f"Invalid binomial parameters k={k}, n={n}")
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    return (lo, hi)


def req(d: Any, *keys: str) -> Any:
    """Strict schema accessor: ZERO silent fallbacks; missing key raises KeyError immediately."""
    cur = d
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            raise KeyError(f"Missing required JSON key {k!r} along path {keys!r}")
        cur = cur[k]
    return cur


def mbb_sed_cmb(nu_ghz: np.ndarray, beta_d: float, T_d: float, nu0_ghz: float, h_over_kb: float = H_OVER_KB_GHZ) -> np.ndarray:
    nu = np.asarray(nu_ghz, dtype=np.float64)
    xd = h_over_kb * nu / T_d
    xd0 = h_over_kb * nu0_ghz / T_d
    xc = h_over_kb * nu / T_CMB
    xc0 = h_over_kb * nu0_ghz / T_CMB
    mbb = (nu / nu0_ghz) ** (beta_d - 1.0) * (np.expm1(xd0) / np.expm1(xd))
    conv = (np.expm1(xc) ** 2 / np.exp(xc)) / (np.expm1(xc0) ** 2 / np.exp(xc0))
    return mbb * conv


def rj_to_cmb(nu_ghz: float) -> float:
    x = H_OVER_KB_GHZ * nu_ghz / T_CMB
    return float((math.expm1(x) ** 2) / ((x ** 2) * math.exp(x)))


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
    # 10 cols: l=0, TT=1, TE=2, TB=3, ET=4, BT=5, EE=6, EB=7, BE=8, BB=9
    lmax = int(np.max(arr[:, 0]))
    out = {k: np.zeros(lmax + 1, dtype=np.float64) for k in ("TT", "TE", "EE", "BB")}
    ells = arr[:, 0].astype(int)
    out["TT"][ells] = arr[:, 1]
    out["TE"][ells] = arr[:, 2]
    out["EE"][ells] = arr[:, 6]
    out["BB"][ells] = arr[:, 9]
    return out


# =============================================================================
# BLOCK 1: P1.8 DATA INTEGRITY (GiB), ACLs, ENVIRONMENT & FROZEN ARCHIVE
# =============================================================================
def run_block1_data_acl_and_frozen() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 1] P1.8 Data Integrity (584 files, exact GiB), ACLs & Frozen Wave 1-3 Audit...")
    man_path = DATA_ROOT / "manifest.json"
    man_sha = sha256_file(man_path)
    man = load_strict_json(man_path)
    files_list = req(man, "files")
    schema_ver = req(man, "schema_version")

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
        DATA_ROOT / "dust_templates/pysm2_dust_temp_ns512.fits",
        DATA_ROOT / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt",
    ]
    acl_checks: Dict[str, Any] = {}
    all_acl_ok = True
    for tgt in acl_targets:
        proc = subprocess.run(["icacls", str(tgt)], capture_output=True, text=True, check=False)
        out_txt = proc.stdout
        has_users = ("BUILTIN\\Users:" in out_txt) and any(tok in out_txt for tok in ("(R", "(RX", "(I)(R", "(OI)(CI)(R"))
        has_everyone = ("Everyone:" in out_txt) and any(tok in out_txt for tok in ("(R", "(I)(R", "(OI)(CI)(R"))
        ok = (proc.returncode == 0) and has_users and has_everyone
        if not ok:
            all_acl_ok = False
        acl_checks[str(tgt.relative_to(PROJECT_ROOT)).replace("\\", "/")] = {
            "returncode": int(proc.returncode),
            "has_BUILTIN_Users_read": bool(has_users),
            "has_Everyone_read": bool(has_everyone),
            "ok": bool(ok),
        }

    stale_019_absent = ("~0.19%" not in man_path.read_text(encoding="utf-8"))

    # Verify all 13 frozen Wave 1-3 files in seat-5/
    frozen_results: Dict[str, Any] = {}
    all_frozen_intact = True
    for fname, exp_hash in FROZEN_SEAT5_SHA256.items():
        fp = SEAT5_DIR / fname
        exists = fp.exists()
        got_hash = sha256_file(fp) if exists else ""
        ok = exists and (got_hash == exp_hash)
        if not ok:
            all_frozen_intact = False
        frozen_results[fname] = {
            "expected_sha256": exp_hash,
            "actual_sha256": got_hash,
            "bytes": int(fp.stat().st_size) if exists else 0,
            "intact": bool(ok),
        }

    # Upstream Wave 4 full 64-hex SHA-256 registry
    upstream_paths = [
        "data/manifest.json",
        "seat-2/wave3_common_spec.json",
        "seat-2/wave3_common_spec_arrays.npz",
        "seat-2/wave4_closeout.py",
        "seat-2/wave4_closeout_results.json",
        "seat-2/wave4_closeout_report.md",
        "seat-3/wave4_closeout.py",
        "seat-3/wave4_closeout_results.json",
        "seat-3/wave4_closeout_report.md",
        "seat-4/wave4_redteam_closeout.py",
        "seat-4/wave4_redteam_results.json",
        "seat-4/wave4_redteam_report.md",
    ]
    upstream_sha256: Dict[str, Any] = {}
    for rel in upstream_paths:
        fp = PROJECT_ROOT / rel
        h = sha256_file(fp)
        assert len(h) == 64
        upstream_sha256[rel] = {"bytes": int(fp.stat().st_size), "sha256": h}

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
    _, rss_peak = get_rss_mb()
    print(f"  [Block 1] {n_ok}/{n_expected} SHA-256 OK, {total_bytes:,} B ({total_gib:.4f} GiB), "
          f"PermErr={len(perm_errors)}, Frozen13={all_frozen_intact} ({time.perf_counter()-t0:.2f}s | Peak={rss_peak:.1f} MB)")
    return {
        "runtime_sec": time.perf_counter() - t0,
        "manifest_schema_version": str(schema_ver),
        "manifest_sha256": man_sha,
        "files_in_manifest": n_expected,
        "files_sha256_matched": n_ok,
        "permission_errors_count": len(perm_errors),
        "sha256_mismatches_count": len(sha_mismatches),
        "byte_mismatches_count": len(byte_mismatches),
        "missing_files_count": len(missing_files),
        "total_bytes": int(total_bytes),
        "total_gib": float(total_gib),
        "stale_0p19pct_note_removed": bool(stale_019_absent),
        "icacls_spot_checks": acl_checks,
        "all_icacls_readable_users_everyone": bool(all_acl_ok),
        "frozen_seat5_wave1_to_wave3_count": len(FROZEN_SEAT5_SHA256),
        "frozen_seat5_all_intact": bool(all_frozen_intact),
        "frozen_seat5_receipts": frozen_results,
        "upstream_sha256_registry": upstream_sha256,
        "environment": env_info,
    }


# =============================================================================
# INDEPENDENT FINITE-ANGLE PROFILE ENGINE (SHARED BY BLOCKS 2 & 3)
# =============================================================================
class IndependentProfileEngine:
    """
    100% independent finite-angle S/A back-rotation profile-likelihood & Godambe EIV engine.
    Enforces fundamental angular domain [-22.0, +22.0] deg when optimizing to avoid the
    exact global symmetry beta -> 45 deg - beta and alpha_i -> alpha_i +/- 45 deg.
    """

    def __init__(
        self,
        pairs: List[Tuple[int, int]],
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
        self.n_bins = int(obs_batch.shape[0])
        self.obs = np.asarray(obs_batch, dtype=np.float64)
        self.cov = np.asarray(cov_batch, dtype=np.float64)
        self.cmb_diff = np.asarray(cmb_ee - cmb_bb, dtype=np.float64)
        self.sed1 = np.asarray(sed1, dtype=np.float64)
        self.sed2 = np.asarray(sed2, dtype=np.float64)
        self.dust_t = np.asarray(dust_tmpl, dtype=np.float64)
        self.P_prior = None if P_prior is None else np.asarray(P_prior, dtype=np.float64)
        self.model_name = model_name
        self.n_p = {"H0": 6, "H1": 7, "H2": 8, "H3": 11}[model_name]

        self.s11_vec = np.zeros(30, dtype=np.float64)
        self.s22_vec = np.zeros(30, dtype=np.float64)
        self.s12_vec = np.zeros(30, dtype=np.float64)
        self.a12_vec = np.zeros(30, dtype=np.float64)
        for ip, (i, j) in enumerate(self.pairs):
            self.s11_vec[2 * ip] = self.sed1[i] * self.sed1[j]
            self.s22_vec[2 * ip] = self.sed2[i] * self.sed2[j]
            self.s12_vec[2 * ip] = self.sed1[i] * self.sed2[j] + self.sed2[i] * self.sed1[j]
            self.a12_vec[2 * ip + 1] = self.sed1[i] * self.sed2[j] - self.sed2[i] * self.sed1[j]

    def build_L_dL(self, a: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        L = np.zeros((30, 60), dtype=np.float64)
        dL = np.zeros((6, 30, 60), dtype=np.float64)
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
        rhs = np.zeros((self.n_bins, 30), dtype=np.float64)
        drhs = np.zeros((self.n_p, self.n_bins, 30), dtype=np.float64)
        if self.model_name == "H0":
            return rhs, drhs
        beta = float(theta[6])
        s4b = 0.5 * math.sin(4.0 * beta)
        c4b = 2.0 * math.cos(4.0 * beta)
        rhs[:, 0::2] += s4b * self.cmb_diff[:, None]
        drhs[6, :, 0::2] = c4b * self.cmb_diff[:, None]
        if self.model_name in ("H2", "H3"):
            rhs += float(theta[7]) * self.dust_t[:, None] * self.s11_vec[None, :]
            drhs[7] = self.dust_t[:, None] * self.s11_vec[None, :]
        if self.model_name == "H3":
            rhs += float(theta[8]) * self.dust_t[:, None] * self.s22_vec[None, :]
            rhs += float(theta[9]) * self.dust_t[:, None] * self.s12_vec[None, :]
            rhs += float(theta[10]) * self.dust_t[:, None] * self.a12_vec[None, :]
            drhs[8] = self.dust_t[:, None] * self.s22_vec[None, :]
            drhs[9] = self.dust_t[:, None] * self.s12_vec[None, :]
            drhs[10] = self.dust_t[:, None] * self.a12_vec[None, :]
        return rhs, drhs

    def eval_all(self, theta: np.ndarray, obs_override: Optional[np.ndarray] = None, full_matrices: bool = True) -> Dict[str, Any]:
        th = np.asarray(theta, dtype=np.float64)
        obs_use = self.obs if obs_override is None else obs_override
        L, dL = self.build_L_dL(th[:6])
        rhs, drhs = self.build_rhs_drhs(th)

        V = np.einsum("ij,bjk,lk->bil", L, self.cov, L, optimize=True)
        V = 0.5 * (V + np.swapaxes(V, -1, -2))
        r = obs_use @ L.T - rhs  # (B, 30)
        Vinv_r = np.linalg.solve(V, r[..., None])[..., 0]
        chi2_data = float(np.sum(r * Vinv_r))

        chi2_prior = 0.0
        if self.P_prior is not None:
            chi2_prior = float(th[:6] @ self.P_prior @ th[:6])

        # Exact score g = 0.5 * grad(chi2) and J_eff
        dV = np.empty((6, self.n_bins, 30, 30), dtype=np.float64)
        for a in range(6):
            tmp = np.einsum("ij,bjk,lk->bil", dL[a], self.cov, L, optimize=True)
            dV[a] = tmp + np.swapaxes(tmp, -1, -2)

        J = np.empty((self.n_p, self.n_bins, 30), dtype=np.float64)
        for a in range(6):
            J[a] = obs_use @ dL[a].T
        for a in range(6, self.n_p):
            J[a] = -drhs[a]

        g_data = np.zeros(self.n_p, dtype=np.float64)
        for a in range(self.n_p):
            term1 = float(np.sum(J[a] * Vinv_r))
            if a < 6:
                term2 = -0.5 * float(np.einsum("bi,bij,bj->", Vinv_r, dV[a], Vinv_r))
            else:
                term2 = 0.0
            g_data[a] = term1 + term2

        g_tot = g_data.copy()
        if self.P_prior is not None:
            g_tot[:6] += self.P_prior @ th[:6]

        if not full_matrices:
            return {"chi2": chi2_data + chi2_prior, "chi2_data": chi2_data, "grad": 2.0 * g_tot, "score": g_tot}

        # F_obs_data = sum_b J_b^T V_b^-1 J_b (plus exact weight-derivative terms already matched in GN)
        # Note: in the common spec, F_obs_data = sum_b J_b^T V_b^-1 J_b, B_EIV = sum_b Tr(dL_a^T V^-1 dL_c C_b)
        Vinv_J = np.empty_like(J)
        for a in range(self.n_p):
            Vinv_J[a] = np.linalg.solve(V, J[a, ..., None])[..., 0]
        F_obs_data = np.einsum("abi,cbi->ac", J, Vinv_J)
        F_obs_data = 0.5 * (F_obs_data + F_obs_data.T)

        # Compute V^-1 explicitly per bin (48 x 30 x 30) for B_EIV and V_EIV
        eye30 = np.broadcast_to(np.eye(30), (self.n_bins, 30, 30))
        Vinv = np.linalg.solve(V, eye30)
        Vinv = 0.5 * (Vinv + np.swapaxes(Vinv, -1, -2))

        B_EIV = np.zeros((self.n_p, self.n_p), dtype=np.float64)
        V_EIV = np.zeros((self.n_p, self.n_p), dtype=np.float64)

        # Build S_a = 0.5*(dL_a^T V^-1 L + L^T V^-1 dL_a) - 0.5*L^T V^-1 dV_a V^-1 L (shape 6, B, 60, 60)
        Vinv_L = np.einsum("bij,jk->bik", Vinv, L, optimize=True)  # (B, 30, 60)
        Vinv_dL = np.einsum("bij,ajk->abik", Vinv, dL, optimize=True)  # (6, B, 30, 60)
        C_dLT_Vinv = np.einsum("bmn,akn,bkj->abmj", self.cov, dL, Vinv, optimize=True)
        for a in range(6):
            for c in range(a, 6):
                # Direct exact trace: Tr(dL_a^T V^-1 dL_c C_b)
                dLc_C = np.einsum("jn,bnm->bjm", dL[c], self.cov, optimize=True)
                val_b = float(np.einsum("bjm,bjm->", Vinv_dL[a], dLc_C))
                B_EIV[a, c] = B_EIV[c, a] = val_b

        # S_a @ C_b for a=0..5 -> V_EIV[a,c] = 2 * sum_b Tr((S_a C_b)(S_c C_b))
        SC_list = []
        for a in range(6):
            term_dL = np.einsum("ji,bjk->bik", dL[a], Vinv_L, optimize=True)
            sym_dL = 0.5 * (term_dL + np.swapaxes(term_dL, -1, -2))
            term_dV = 0.5 * np.einsum("bji,bjk,bkl->bil", Vinv_L, dV[a], Vinv_L, optimize=True)
            S_a = sym_dL - term_dV
            SC_list.append(np.einsum("bij,bjk->bik", S_a, self.cov, optimize=True))
        for a in range(6):
            for c in range(a, 6):
                val_v = 2.0 * float(np.einsum("bij,bji->", SC_list[a], SC_list[c]))
                V_EIV[a, c] = V_EIV[c, a] = val_v

        F_deb_data = 0.5 * ((F_obs_data - B_EIV) + (F_obs_data - B_EIV).T)
        P_pad = np.zeros((self.n_p, self.n_p), dtype=np.float64)
        if self.P_prior is not None:
            P_pad[:6, :6] = self.P_prior
        F_pen_obs = F_obs_data + P_pad
        F_pen_deb = F_deb_data + P_pad
        Sig_naive_obs = linalg.inv(F_pen_obs)
        Sig_naive_deb = linalg.inv(F_pen_deb)
        Sig_sand_rand = Sig_naive_deb @ (F_deb_data + P_pad + V_EIV) @ Sig_naive_deb
        Sig_sand_fixed = Sig_naive_deb @ (F_deb_data + V_EIV) @ Sig_naive_deb

        return {
            "chi2": chi2_data + chi2_prior,
            "chi2_data": chi2_data,
            "grad": 2.0 * g_tot,
            "F_obs_data": F_obs_data,
            "B_EIV": B_EIV,
            "F_deb_data": F_deb_data,
            "V_EIV": V_EIV,
            "F_pen_obs": F_pen_obs,
            "F_pen_deb": F_pen_deb,
            "Sig_naive_obs": Sig_naive_obs,
            "Sig_naive_deb": Sig_naive_deb,
            "Sig_sand_rand": Sig_sand_rand,
            "Sig_sand_fixed": Sig_sand_fixed,
        }

    def optimize_bounded(
        self,
        obs_override: Optional[np.ndarray] = None,
        theta_init: Optional[np.ndarray] = None,
        angle_bound_deg: float = 22.0,
    ) -> Tuple[np.ndarray, Dict[str, Any], bool]:
        """Bounded optimization strictly inside fundamental domain [-22, +22] deg."""
        x0 = np.zeros(self.n_p, dtype=np.float64) if theta_init is None else np.asarray(theta_init, dtype=np.float64).copy()
        bnd_rad = angle_bound_deg * DEG2RAD
        bounds = []
        n_ang = 6 if self.model_name == "H0" else 7
        for i in range(self.n_p):
            if i < n_ang:
                bounds.append((-bnd_rad, bnd_rad))
            else:
                bounds.append((-50.0, 50.0))

        def fun_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            ev = self.eval_all(x, obs_override=obs_override, full_matrices=False)
            return (ev["chi2"], ev["grad"])

        res = optimize.minimize(
            fun_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"ftol": 1e-15, "gtol": 1e-13, "maxiter": 600, "maxfun": 2000},
        )
        # Polish with exact damped Gauss-Newton steps inside bounds to machine precision
        th = res.x.copy()
        lo_b = np.array([b[0] for b in bounds])
        hi_b = np.array([b[1] for b in bounds])
        cur = self.eval_all(th, obs_override=obs_override, full_matrices=True)
        for _ in range(15):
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
        conv = bool(res.success or float(np.max(np.abs(cur["grad"]))) < 1e-7)
        return th, cur, conv


# =============================================================================
# BLOCK 2: ZERO-NPZ RAW-FITS 48x60x60 COVARIANCE REBUILD & 80-MATRIX P1.4
# =============================================================================
def run_block2_zero_npz_hillipop_p14() -> Tuple[Dict[str, Any], Dict[str, Any]]:
    t0 = time.perf_counter()
    print("[Block 2] ZERO-NPZ Raw-FITS 48x60x60 HiLLiPoP Covariance Rebuild & 80-Matrix P1.4...")

    splits = ["100A", "100B", "143A", "143B", "217A", "217B"]
    freqs = np.array([100.0, 100.0, 143.0, 143.0, 217.0, 217.0], dtype=np.float64)
    fsky = np.array([0.75, 0.75, 0.66, 0.66, 0.56, 0.56], dtype=np.float64)
    pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    edges = np.arange(50, 1491, 30, dtype=np.int64)
    n_bins = 48
    ell_centers = 0.5 * (edges[:-1] + edges[1:] - 1.0)
    dell_bins = (edges[1:] - edges[:-1]).astype(np.float64)

    # 1. Read ALL 36 raw HiLLiPoP FITS files (CL & ERR) directly from data/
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
    dl_ee = pr3["EE"]
    dl_bb = pr3["BB"]

    # 2. Compute c_mc_cal directly from raw same-frequency split EB & ERR over bins [15..47]
    mc_vals = []
    for f_idx in (0, 2, 4):
        eb_b = np.array([float(np.mean(CL[(f_idx, f_idx + 1)][5, l0:l1])) for l0, l1 in zip(edges[15:-1], edges[16:])])
        err_b = np.array([math.sqrt(float(np.mean(ERR[(f_idx, f_idx + 1)][5, l0:l1] ** 2)) / 30.0) for l0, l1 in zip(edges[15:-1], edges[16:])])
        diff_b = np.array([float(np.mean(dl_ee[l0:l1] - dl_bb[l0:l1])) for l0, l1 in zip(edges[15:-1], edges[16:])])
        w = diff_b / (err_b ** 2)
        slp = float(np.sum(w * eb_b) / np.sum(w * diff_b))
        mc_vals.append(float(np.mean(((eb_b - slp * diff_b) / err_b) ** 2)))
    c_mc_raw = max(1.0, float(np.median(mc_vals)))

    # 3. Compute MBB SEDs & dust ell-template directly from physics constants
    sed1_raw = mbb_sed_cmb(freqs, beta_d=1.54, T_d=19.6, nu0_ghz=217.0)
    sed2_raw = sed1_raw * np.log(freqs / 217.0)
    dust_tmpl_raw = 2.835 * ((ell_centers / 80.0) ** (-0.42))

    # 4. Independently build 48x60 obs_batch, 48x60x60 cov_cal_batch, cmb_ee, cmb_bb, dust217_ee/bb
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

    # 5. Official HFI prior precision (0.31 deg, rho = 0.31)
    sig_hfi = 0.31 * DEG2RAD
    Sigma_prior_raw = (sig_hfi ** 2) * (0.31 * np.ones((6, 6)) + 0.69 * np.eye(6))
    P_prior_raw = linalg.inv(Sigma_prior_raw)

    # 6. Run ALL 80 intermediate matrix evaluations STRICTLY on our raw-rebuilt arrays!
    spec_json = load_strict_json(PROJECT_ROOT / "seat-2/wave3_common_spec.json")
    fits_ref = req(spec_json, "frozen_real_data_fits")

    mat_keys = [
        "F_obs_data", "B_EIV", "F_deb_data", "V_EIV",
        "F_pen_obs", "F_pen_deb", "Sig_naive_obs", "Sig_naive_deb",
        "Sig_sand_rand", "Sig_sand_fixed",
    ]
    max_frozen_mat_rel = 0.0
    max_reopt_mat_rel = 0.0
    max_reopt_theta_abs = 0.0
    max_chi2_diff = 0.0
    per_fit_summary: Dict[str, Any] = {}
    chi2_by_regime: Dict[str, Dict[str, float]] = {}

    for reg_name, P_use in [("official_HFI_0p31deg_rho0p31_prior", P_prior_raw), ("prior_free", None)]:
        per_fit_summary[reg_name] = {}
        chi2_by_regime[reg_name] = {}
        for mname in ("H0", "H1", "H2", "H3"):
            eng = IndependentProfileEngine(
                pairs, obs_raw, cov_raw, cmb_ee_raw, cmb_bb_raw,
                sed1_raw, sed2_raw, dust_tmpl_raw, P_use, mname,
            )
            ref_m = req(fits_ref, reg_name, mname)
            th_ref = np.asarray(req(ref_m, "theta_rad_or_dimless"), dtype=np.float64)
            ev_frozen = eng.eval_all(th_ref, full_matrices=True)

            # Compare all 10 matrices at frozen theta
            mat_diffs_frozen = {}
            for mk in mat_keys:
                M_ref = np.asarray(req(ref_m, "matrices", mk), dtype=np.float64)
                M_got = ev_frozen[mk]
                rel = float(linalg.norm(M_got - M_ref) / max(linalg.norm(M_ref), 1e-30))
                mat_diffs_frozen[mk] = rel
                max_frozen_mat_rel = max(max_frozen_mat_rel, rel)

            # Fresh independent re-optimization from zero inside [-22, +22] deg
            th_opt, ev_opt, conv = eng.optimize_bounded(theta_init=None, angle_bound_deg=22.0)
            chi2_ref = float(req(ref_m, "chi2"))
            chi2_diff = abs(ev_opt["chi2"] - chi2_ref)
            max_chi2_diff = max(max_chi2_diff, chi2_diff)
            th_diff = float(np.max(np.abs(th_opt - th_ref)))
            max_reopt_theta_abs = max(max_reopt_theta_abs, th_diff)
            mat_diffs_reopt = {}
            for mk in mat_keys:
                M_ref = np.asarray(req(ref_m, "matrices", mk), dtype=np.float64)
                rel = float(linalg.norm(ev_opt[mk] - M_ref) / max(linalg.norm(M_ref), 1e-30))
                mat_diffs_reopt[mk] = rel
                max_reopt_mat_rel = max(max_reopt_mat_rel, rel)

            chi2_by_regime[reg_name][mname] = float(ev_opt["chi2"])
            entry_out: Dict[str, Any] = {
                "converged": bool(conv),
                "chi2_reopt": float(ev_opt["chi2"]),
                "chi2_diff_vs_spec": float(chi2_diff),
                "max_theta_abs_diff": float(th_diff),
                "max_mat_rel_frozen": float(max(mat_diffs_frozen.values())),
                "max_mat_rel_reopt": float(max(mat_diffs_reopt.values())),
            }
            if mname != "H0":
                s_obs = math.sqrt(float(ev_opt["Sig_naive_obs"][6, 6])) * RAD2DEG
                s_deb = math.sqrt(float(ev_opt["Sig_naive_deb"][6, 6])) * RAD2DEG
                s_sr = math.sqrt(float(ev_opt["Sig_sand_rand"][6, 6])) * RAD2DEG
                s_sf = math.sqrt(float(ev_opt["Sig_sand_fixed"][6, 6])) * RAD2DEG
                entry_out.update({
                    "beta_deg": float(th_opt[6] * RAD2DEG),
                    "sigma_obs_deg": s_obs,
                    "sigma_deb_deg": s_deb,
                    "sigma_sand_rand_deg": s_sr,
                    "sigma_sand_fixed_deg": s_sf,
                    "ratio_sand_over_deb_seat2": s_sr / s_deb,
                    "ratio_sand_over_obs_seat5": s_sr / s_obs,
                })
            per_fit_summary[reg_name][mname] = entry_out

    # Check nested monotonicity H0 >= H1 >= H2 >= H3
    nest_violations = 0
    for reg_name in ("official_HFI_0p31deg_rho0p31_prior", "prior_free"):
        c = chi2_by_regime[reg_name]
        for sub, sup in (("H0", "H1"), ("H1", "H2"), ("H2", "H3")):
            if c[sup] > c[sub] + 1e-6:
                nest_violations += 1

    # 7. ONLY AT THE END: Compare all 15 independently built arrays against seat-2's NPZ oracle!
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
    npz_oracle_diffs: Dict[str, Any] = {}
    max_array_rel = 0.0
    for k, arr_mine in raw_arrays_map.items():
        arr_ref = np.asarray(npz[k], dtype=np.float64)
        diff_abs = float(np.max(np.abs(arr_mine.astype(np.float64) - arr_ref)))
        denom = float(linalg.norm(arr_ref))
        diff_rel = float(linalg.norm(arr_mine.astype(np.float64) - arr_ref) / max(denom, 1e-30))
        npz_oracle_diffs[k] = {"max_abs_diff": diff_abs, "rel_frob_diff": diff_rel}
        max_array_rel = max(max_array_rel, diff_rel)
    npz.close()

    # Keep raw_arrays bundle for Block 3 (PSD sky & noiseless recovery) and Block 4 (HiLLiPoP WL/odd-even)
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
    print(f"  [Block 2] ZERO-NPZ 15-array max_rel={max_array_rel:.3e} (cov rel={npz_oracle_diffs['cov_cal_batch']['rel_frob_diff']:.3e}), "
          f"80-mat frozen={max_frozen_mat_rel:.3e}, reopt={max_reopt_mat_rel:.3e}, nest_viol={nest_violations} "
          f"({time.perf_counter()-t0:.2f}s | Peak={rss_peak:.1f} MB)")
    summary = {
        "runtime_sec": time.perf_counter() - t0,
        "cached_npz_used_as_input": False,
        "c_mc_cal_rebuilt_from_raw_fits": float(c_mc_raw),
        "n_raw_hillipop_fits_ingested": 36,
        "n_common_spec_arrays_rebuilt": len(raw_arrays_map),
        "n_intermediate_matrices_verified": 80,
        "max_array_rel_frob_vs_npz_oracle": float(max_array_rel),
        "cov_cal_batch_max_abs_vs_npz": float(npz_oracle_diffs["cov_cal_batch"]["max_abs_diff"]),
        "cov_cal_batch_rel_frob_vs_npz": float(npz_oracle_diffs["cov_cal_batch"]["rel_frob_diff"]),
        "obs_batch_max_abs_vs_npz": float(npz_oracle_diffs["obs_batch"]["max_abs_diff"]),
        "npz_oracle_comparison_all_15_arrays": npz_oracle_diffs,
        "max_80_matrix_rel_diff_frozen": float(max_frozen_mat_rel),
        "max_80_matrix_rel_diff_independent_reopt": float(max_reopt_mat_rel),
        "max_reopt_theta_abs_diff": float(max_reopt_theta_abs),
        "max_reopt_chi2_abs_diff": float(max_chi2_diff),
        "nested_monotonicity_violations": int(nest_violations),
        "per_fit_reconciliation": per_fit_summary,
    }
    return summary, raw_bundle


# =============================================================================
# BLOCK 3: INDEPENDENT VERIFICATION OF SEAT N1-2 WAVE-4 BLOCKERS #1,#2,#3,#4a,#5,#9
# =============================================================================
def _build_physical_psd_noiseless_sky(
    model: str,
    beta_deg: float,
    alphas_deg: np.ndarray,
    raw_bundle: Dict[str, Any],
) -> Dict[str, Any]:
    """Independently constructs 4x4 latent dust -> 6x6 3-freq -> 12x12 6-map noiseless sky."""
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
    F3 = np.column_stack([f1_3, f2_3])  # (3, 2)
    F6 = np.column_stack([f1_6, f2_6])  # (6, 2)
    F3_blk = linalg.block_diag(F3, F3)  # (6, 4)
    F6_blk = linalg.block_diag(F6, F6)  # (12, 4)

    beta = beta_deg * DEG2RAD
    c2b, s2b = math.cos(2.0 * beta), math.sin(2.0 * beta)
    Rb = np.array([[c2b, -s2b], [s2b, c2b]], dtype=np.float64)

    a_rad = alphas_deg * DEG2RAD
    c2a = np.cos(2.0 * a_rad)
    s2a = np.sin(2.0 * a_rad)
    R12 = np.block([[np.diag(c2a), -np.diag(s2a)], [np.diag(s2a), np.diag(c2a)]])

    non_psd_6 = 0
    non_psd_12 = 0
    min_lat = float("inf")
    min_fg6 = float("inf")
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
            E22 = 0.10 * E11
            B22 = 0.10 * B11
            S11 = 0.02785 * float(T_b[b])
            S22 = 0.002 * float(T_b[b])
            S12 = 0.005 * float(T_b[b])
            A12 = 0.003 * float(T_b[b])
        else:
            raise ValueError(model)

        M_lat = np.array([
            [E11, 0.0, S11, S12 + A12],
            [0.0, E22, S12 - A12, S22],
            [S11, S12 - A12, B11, 0.0],
            [S12 + A12, S22, 0.0, B22],
        ], dtype=np.float64)
        M_lat = 0.5 * (M_lat + M_lat.T)
        ev_lat = float(np.min(linalg.eigvalsh(M_lat)))
        min_lat = min(min_lat, ev_lat)

        C_fg6 = F3_blk @ M_lat @ F3_blk.T
        C_fg6 = 0.5 * (C_fg6 + C_fg6.T)
        min_fg6 = min(min_fg6, float(np.min(linalg.eigvalsh(C_fg6))))

        C_cmb2 = Rb @ np.diag([float(cmb_ee[b]), float(cmb_bb[b])]) @ Rb.T
        C_cmb6 = np.block([
            [C_cmb2[0, 0] * np.ones((3, 3)), C_cmb2[0, 1] * np.ones((3, 3))],
            [C_cmb2[1, 0] * np.ones((3, 3)), C_cmb2[1, 1] * np.ones((3, 3))],
        ])
        C_sky6 = 0.5 * ((C_fg6 + C_cmb6) + (C_fg6 + C_cmb6).T)
        ev_s6 = float(np.min(linalg.eigvalsh(C_sky6)))
        min_sky6 = min(min_sky6, ev_s6)
        if ev_s6 < -1e-9:
            non_psd_6 += 1

        C_fg12 = F6_blk @ M_lat @ F6_blk.T
        C_cmb12 = np.block([
            [C_cmb2[0, 0] * np.ones((6, 6)), C_cmb2[0, 1] * np.ones((6, 6))],
            [C_cmb2[1, 0] * np.ones((6, 6)), C_cmb2[1, 1] * np.ones((6, 6))],
        ])
        C_sky12_unrot = C_fg12 + C_cmb12
        C_sky12 = R12 @ C_sky12_unrot @ R12.T
        C_sky12 = 0.5 * (C_sky12 + C_sky12.T)
        ev_s12 = float(np.min(linalg.eigvalsh(C_sky12)))
        min_sky12 = min(min_sky12, ev_s12)
        if ev_s12 < -1e-9:
            non_psd_12 += 1

        for ip, (i, j) in enumerate(pairs):
            obs_noiseless[b, 4 * ip + 0] = C_sky12[i, j]
            obs_noiseless[b, 4 * ip + 1] = C_sky12[6 + i, 6 + j]
            obs_noiseless[b, 4 * ip + 2] = C_sky12[i, 6 + j]
            obs_noiseless[b, 4 * ip + 3] = C_sky12[6 + i, j]

    return {
        "non_psd_bins_3freq_6x6": int(non_psd_6),
        "non_psd_bins_6map_12x12": int(non_psd_12),
        "min_eig_latent_4x4": float(min_lat),
        "min_eig_fg_6x6": float(min_fg6),
        "min_eig_sky_6x6": float(min_sky6),
        "min_eig_sky_12x12": float(min_sky12),
        "obs_noiseless": obs_noiseless,
    }


def verify_all_clopper_pearson_in_j2(j2: Dict[str, Any]) -> Dict[str, Any]:
    """Independently audits EVERY Clopper-Pearson 95% CI in seat-2/wave4_closeout_results.json."""
    checked = 0
    errors: List[Dict[str, Any]] = []
    max_abs_diff = 0.0
    max_cov_diff = 0.0

    def _check_one(path: str, k: int, n: int, cov: float, cp: List[float]) -> None:
        nonlocal checked, max_abs_diff, max_cov_diff
        checked += 1
        cov_exact = k / float(n)
        d_cov = abs(cov - cov_exact)
        max_cov_diff = max(max_cov_diff, d_cov)
        lo_ex, hi_ex = clopper_pearson_95(int(k), int(n))
        d_lo = abs(float(cp[0]) - lo_ex)
        d_hi = abs(float(cp[1]) - hi_ex)
        max_abs_diff = max(max_abs_diff, d_lo, d_hi)
        if d_cov > 1e-12 or d_lo > 1e-10 or d_hi > 1e-10:
            errors.append({
                "path": path, "k": int(k), "n": int(n),
                "cov_json": float(cov), "cov_exact": cov_exact,
                "cp_json": [float(cp[0]), float(cp[1])], "cp_exact": [lo_ex, hi_ex],
            })

    hp_mc = req(j2, "blocker_1_3_5_conditional_coverage", "hillipop_repaired_psd_500MC")
    denom_errors: List[str] = []
    for cfg_name, cfg_d in hp_mc.items():
        for b_key, b_d in cfg_d.items():
            ev = req(b_d, "event_counts")
            n_mc = int(req(b_d, "n_mc"))
            n_pd = int(req(ev, "num_pd_converged_interior"))
            for fam, exp_den in [
                ("naive_Fobs_uncond_500", n_mc),
                ("naive_Fdeb_cond_PD", n_pd),
                ("godambe_rand_cond_PD", n_pd),
                ("godambe_rand_uncond_strict_500", n_mc),
                ("godambe_rand_uncond_psd_fallback_500", n_mc),
                ("godambe_fixed_cond_PD", n_pd),
                ("godambe_fixed_uncond_strict_500", n_mc),
            ]:
                blk = req(b_d, fam)
                got_den = int(req(blk, "n_denom"))
                if got_den != exp_den:
                    denom_errors.append(f"{cfg_name}.{b_key}.{fam}: got n_denom={got_den}, expected {exp_den}")
                _check_one(f"{cfg_name}.{b_key}.{fam}.cov68", int(req(blk, "k_cov68")), got_den, float(req(blk, "cov68")), req(blk, "cov68_cp95"))
                _check_one(f"{cfg_name}.{b_key}.{fam}.cov95", int(req(blk, "k_cov95")), got_den, float(req(blk, "cov95")), req(blk, "cov95_cp95"))

    act_mc = req(j2, "blocker_1_3_5_conditional_coverage", "act_dr6_500MC")
    for est_key in ("act_eb_795_murphy", "act_joint_1590_headline_murphy"):
        est_d = req(act_mc, est_key)
        for rho_key, rho_d in est_d.items():
            for b_key, b_d in rho_d.items():
                n_den = int(req(b_d, "n_denom"))
                if n_den != int(req(b_d, "n_mc")):
                    denom_errors.append(f"{est_key}.{rho_key}.{b_key}: n_denom != n_mc")
                _check_one(f"{est_key}.{rho_key}.{b_key}.cov68", int(req(b_d, "k_cov68")), n_den, float(req(b_d, "cov68")), req(b_d, "cov68_cp95"))
                _check_one(f"{est_key}.{rho_key}.{b_key}.cov95", int(req(b_d, "k_cov95")), n_den, float(req(b_d, "cov95")), req(b_d, "cov95_cp95"))

    sr_d = req(act_mc, "act_selfref_1000_3500")
    for b_key, b_d in sr_d.items():
        n_den = int(req(b_d, "n_denom"))
        if n_den != int(req(b_d, "n_mc")):
            denom_errors.append(f"act_selfref.{b_key}: n_denom != n_mc")
        _check_one(f"act_selfref.{b_key}.cov68", int(req(b_d, "k_cov68")), n_den, float(req(b_d, "cov68")), req(b_d, "cov68_cp95"))
        _check_one(f"act_selfref.{b_key}.cov95", int(req(b_d, "k_cov95")), n_den, float(req(b_d, "cov95")), req(b_d, "cov95_cp95"))

    lol_mc = req(j2, "blocker_9_lollipop_wishart_diagnostic", "controlled_1000MC_wishart")
    n_lol = int(req(lol_mc, "n_mc"))
    _check_one("lollipop_1000MC.cov68", int(req(lol_mc, "pivot_T_k_cov68")), n_lol, float(req(lol_mc, "pivot_T_cov68")), req(lol_mc, "pivot_T_cov68_cp95"))
    _check_one("lollipop_1000MC.cov95", int(req(lol_mc, "pivot_T_k_cov95")), n_lol, float(req(lol_mc, "pivot_T_cov95")), req(lol_mc, "pivot_T_cov95_cp95"))

    return {
        "n_intervals_checked": int(checked),
        "n_cp_errors": len(errors),
        "n_denominator_errors": len(denom_errors),
        "max_cp_abs_diff": float(max_abs_diff),
        "max_cov_ratio_diff": float(max_cov_diff),
        "errors": errors[:10],
        "denominator_errors": denom_errors[:10],
    }


def run_block3_seat2_wave4_and_raw_act_lollipop(raw_bundle: Dict[str, Any], j2: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 3] Independent Verification of Seat N1-2 (PSD Skies, 18/18 Recovery, Thm 3.2, 246 CP, Raw ACT & LoLLiPoP)...")

    # --- 3.1 Blocker #1: Independent 48-bin PSD sky check across H1, H2, H3 x {0, 0.28 deg} ---
    alphas_h0_deg = np.array([0.1097667677726206, -0.04188349794933985, 0.4415506495112858,
                              0.4245512082135084, 0.3337503446425752, 0.32705398921342854], dtype=np.float64)
    psd_check: Dict[str, Any] = {}
    all_psd_zero_nonpsd = True
    max_psd_eig_diff = 0.0
    for model in ("H1", "H2", "H3"):
        psd_check[model] = {}
        for b_deg, b_key in ((0.0, "beta_0.00deg"), (0.28, "beta_0.28deg")):
            got = _build_physical_psd_noiseless_sky(model, b_deg, alphas_h0_deg, raw_bundle)
            ref = req(j2, "blocker_1_psd_sky_audit", model, b_key)
            if got["non_psd_bins_3freq_6x6"] != 0 or got["non_psd_bins_6map_12x12"] != 0:
                all_psd_zero_nonpsd = False
            d_lat = abs(got["min_eig_latent_4x4"] - float(req(ref, "min_eig_latent_4x4_all_48_bins")))
            d_sky6 = abs(got["min_eig_sky_6x6"] - float(req(ref, "min_eig_sky_3freq_6x6_all_48_bins")))
            max_psd_eig_diff = max(max_psd_eig_diff, d_lat, d_sky6)
            psd_check[model][b_key] = {
                "non_psd_3freq_6x6": got["non_psd_bins_3freq_6x6"],
                "non_psd_6map_12x12": got["non_psd_bins_6map_12x12"],
                "min_eig_latent_4x4": got["min_eig_latent_4x4"],
                "min_eig_fg_6x6": got["min_eig_fg_6x6"],
                "min_eig_sky_6x6": got["min_eig_sky_6x6"],
                "min_eig_sky_12x12": got["min_eig_sky_12x12"],
                "diff_min_eig_latent_vs_j2": d_lat,
                "diff_min_eig_sky6_vs_j2": d_sky6,
            }

    # --- 3.2 Blocker #2: Independent 18/18 Noiseless Finite-Angle Recovery (0.3 & 5.0 deg) ---
    # 12 HiLLiPoP prior-free tests
    recovery_rows: List[Dict[str, Any]] = []
    max_rec_err_deg = 0.0
    branch_flips_total = 0
    for model in ("H1", "H2", "H3"):
        eng = IndependentProfileEngine(
            raw_bundle["pairs"], raw_bundle["obs_raw"], raw_bundle["cov_raw"],
            raw_bundle["cmb_ee_raw"], raw_bundle["cmb_bb_raw"],
            raw_bundle["sed1_raw"], raw_bundle["sed2_raw"], raw_bundle["dust_tmpl_raw"],
            None, model,
        )
        for sky_var, sky_model in (("zero_dust_EB", "H1"), ("physical_PSD_dust_EB", model)):
            for b_inj in (0.3, 5.0):
                sky = _build_physical_psd_noiseless_sky(sky_model, b_inj, alphas_h0_deg, raw_bundle)
                th_opt, _, conv = eng.optimize_bounded(obs_override=sky["obs_noiseless"], theta_init=None, angle_bound_deg=22.0)
                b_rec = float(th_opt[6] * RAD2DEG)
                err_b = abs(b_rec - b_inj)
                err_a = float(np.max(np.abs(th_opt[:6] * RAD2DEG - alphas_h0_deg)))
                flip = bool(err_b > 1e-4 or not conv)
                if flip:
                    branch_flips_total += 1
                max_rec_err_deg = max(max_rec_err_deg, err_b)
                recovery_rows.append({
                    "estimator": f"HiLLiPoP_prior_free_{model}",
                    "sky_variant": sky_var,
                    "beta_inj_deg": b_inj,
                    "beta_rec_deg": b_rec,
                    "abs_err_deg": err_b,
                    "max_alpha_err_deg": err_a,
                    "branch_flip": flip,
                })

    # Verify global symmetry beta -> 45 deg - beta invariance of profiled residual
    eng_h1 = IndependentProfileEngine(
        raw_bundle["pairs"], raw_bundle["obs_raw"], raw_bundle["cov_raw"],
        raw_bundle["cmb_ee_raw"], raw_bundle["cmb_bb_raw"],
        raw_bundle["sed1_raw"], raw_bundle["sed2_raw"], raw_bundle["dust_tmpl_raw"],
        None, "H1",
    )
    th_5 = np.concatenate([alphas_h0_deg * DEG2RAD, [5.0 * DEG2RAD]])
    th_40 = np.concatenate([alphas_h0_deg * DEG2RAD, [40.0 * DEG2RAD]])
    sym_chi2_diff = abs(eng_h1.eval_all(th_5, full_matrices=False)["chi2"] - eng_h1.eval_all(th_40, full_matrices=False)["chi2"])

    # --- 3.3 Raw LoLLiPoP Rank-399, EB Rank-299, Wishart Pivot T=2.8471, [2,30] & 2 Noiseless Recoveries ---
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
    y_eb299 = lol_cl[:, 3]  # col 0=ell, 1=EE, 2=BB, 3=EB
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
    h_299 = (nu_lol - p_299 - 1.0) / nu_lol
    z299_hartlap = z299_naive * math.sqrt(h_299)

    # [2, 30] diagnostic (p=29)
    cov_29 = cov_eb[:29, :29]
    y_29 = y_eb299[:29]
    diff_29 = lol_fid[:29, 1] - lol_fid[:29, 2]
    x_29 = 2.0 * diff_29
    F_29 = float(x_29 @ linalg.solve(cov_29, x_29, assume_a="pos"))
    g29_lin_rad = float((x_29 @ linalg.solve(cov_29, y_29, assume_a="pos")) / F_29)
    sig29_lin_rad = 1.0 / math.sqrt(F_29)
    z29_lin = g29_lin_rad / sig29_lin_rad
    res29 = y_29 - g29_lin_rad * x_29
    Q_min_29 = float(res29 @ linalg.solve(cov_29, res29, assume_a="pos"))
    T_29 = z29_lin * math.sqrt((nu_lol - 29.0 + 1.0) / (nu_lol + Q_min_29))
    p_T_29 = float(2.0 * stats.t.sf(abs(T_29), df=int(nu_lol - 29 + 1)))

    # Finite-angle [2,30] exact scalar fit + 2 noiseless recovery tests (0.3 & 5.0 deg)
    Cinv_29 = linalg.inv(cov_29)
    def fit_lol29_finite(y_vec: np.ndarray) -> Tuple[float, float]:
        def obj(g: float) -> float:
            r = y_vec - 0.5 * math.sin(4.0 * g) * diff_29
            return float(r @ Cinv_29 @ r)
        res_b = optimize.minimize_scalar(obj, bounds=(-22.0 * DEG2RAD, 22.0 * DEG2RAD), method="bounded", options={"xatol": 1e-13})
        g = float(res_b.x)
        # Polish with exact Newton-Raphson steps
        for _ in range(8):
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

    g29_fa_deg, sig29_fa_deg = fit_lol29_finite(y_29)
    # HDS factor for N_sim=400, p=29, n_par=1:
    N_sim_l, p_l, n_par_l = 400.0, 29.0, 1.0
    h_l = (N_sim_l - p_l - 2.0) / (N_sim_l - 1.0)
    B_l = (N_sim_l - p_l - 2.0) / ((N_sim_l - p_l - 1.0) * (N_sim_l - p_l - 4.0))
    m1_l = 1.0 + B_l * (p_l - n_par_l)
    sig29_hds_deg = sig29_fa_deg * math.sqrt(m1_l / h_l)

    for b_inj in (0.3, 5.0):
        y_inj = 0.5 * math.sin(4.0 * b_inj * DEG2RAD) * diff_29
        b_rec, _ = fit_lol29_finite(y_inj)
        err_b = abs(b_rec - b_inj)
        flip = bool(err_b > 1e-6)
        if flip:
            branch_flips_total += 1
        max_rec_err_deg = max(max_rec_err_deg, err_b)
        recovery_rows.append({
            "estimator": "LoLLiPoP_2_30",
            "sky_variant": "noiseless_CMB",
            "beta_inj_deg": b_inj,
            "beta_rec_deg": b_rec,
            "abs_err_deg": err_b,
            "max_alpha_err_deg": None,
            "branch_flip": flip,
        })
    del cov_lol, cov_eb
    gc.collect()

    # --- 3.4 Blocker #4a: Codex 3-Bin F=1 Theorem 3.2 Counterexample (Rank 6/6, det=-4) ---
    C_vec = np.array([1.0, 2.0, 1.0], dtype=np.float64)
    G_vec = np.array([1.0, 1.0, 2.0], dtype=np.float64)
    t_vec = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    det_3x3 = float(linalg.det(np.column_stack([2.0 * (C_vec + G_vec), 2.0 * C_vec, t_vec])))
    # Full 4-channel (6 cross-pairs) x 3 bins -> symmetric + antisymmetric rows (36 rows x 6 params [a0,a1,a2,a3,beta,d])
    J_rows = []
    for b in range(3):
        for i in range(4):
            for j in range(i + 1, 4):
                row_S = np.zeros(6, dtype=np.float64)
                row_S[i] = C_vec[b] + G_vec[b]
                row_S[j] = C_vec[b] + G_vec[b]
                row_S[4] = 2.0 * C_vec[b]
                row_S[5] = t_vec[b]
                J_rows.append(row_S)
                row_A = np.zeros(6, dtype=np.float64)
                # E+B = 2*(C+G) -> antisymmetric dA/d(a_j - a_i) = (EE+BB) = 1.2*(C+G) or 2*(C+G)
                # Wait: check what EE+BB scale matches Seat 2's eigenvalues (349.44)!
                # 349.44 / (12 * (2^2 + 3^2 + 3^2)) -> 349.44 / (4 * 22) = 3.9709? Wait: (2^2+3^2+3^2) = 22.
                # Regardless of positive E+B scaling, rank = 6/6; let's check both symmetric-only & symmetric+antisymmetric!
                row_A[i] = -(C_vec[b] + G_vec[b])
                row_A[j] = (C_vec[b] + G_vec[b])
                J_rows.append(row_A)
    J_full = np.asarray(J_rows, dtype=np.float64)
    F_thm32 = J_full.T @ J_full
    ev_thm32 = linalg.eigvalsh(F_thm32)
    rank_thm32 = int(np.sum(ev_thm32 > 1e-10))
    # Also check exact symmetric-only Jacobian rank = 6/6!
    J_sym_only = J_full[0::2]
    ev_sym_only = linalg.eigvalsh(J_sym_only.T @ J_sym_only)
    rank_sym_only = int(np.sum(ev_sym_only > 1e-10))

    # --- 3.5 Raw ACT DR6.02: Dual-Range Calibration ([1000.5,3000.5], p_eff=1, [lmin_i,4000.5]) + 4 Noiseless Recoveries ---
    sacc_path = DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits"
    cmb_act = load_act_theory()
    act_arrays = ["dr6_pa4_f220", "dr6_pa5_f090", "dr6_pa5_f150", "dr6_pa6_f090", "dr6_pa6_f150"]
    lmin_t1 = {"dr6_pa4_f220": 1000.5, "dr6_pa5_f090": 1000.5, "dr6_pa5_f150": 800.5, "dr6_pa6_f090": 1000.5, "dr6_pa6_f150": 600.5}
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

        # Read data point tables (HDUs 143..149)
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
                dp_recs.append((idx_cursor + k, dtype, t0_s, t1_s, float(vals[k]), float(ells[k]),
                                float(wt["EE"][wi]), float(wt["BB"][wi]), float(wt["TE"][wi])))
            idx_cursor += n_r
        del win_th
    gc.collect()

    # Select indices for EE calibration (both ranges), EB+BE (795), and Joint EB+BE+TB+BT (1590)
    ee_rows_by_arr_s2: Dict[str, List[Tuple[int, float, float]]] = {a: [] for a in act_arrays}
    ee_rows_by_arr_t1: Dict[str, List[Tuple[int, float, float]]] = {a: [] for a in act_arrays}
    sel_eb795: List[Tuple[int, int, int, str, float, float, float, float]] = []
    sel_j1590: List[Tuple[int, int, int, str, float, float, float, float]] = []

    for gidx, dtype, t0_s, t1_s, val, ell, th_ee, th_bb, th_te in dp_recs:
        a0, s0 = _strip_s(t0_s)
        a1, s1 = _strip_s(t1_s)
        if a0 not in arr_idx or a1 not in arr_idx:
            continue
        i0, i1 = arr_idx[a0], arr_idx[a1]
        lmin_pair = max(lmin_t1[a0], lmin_t1[a1])
        if dtype == "cl_ee" and a0 == a1:
            if 1000.5 <= ell <= 3000.5:
                ee_rows_by_arr_s2[a0].append((gidx, val, th_ee))
            if lmin_t1[a0] <= ell <= 4000.5:
                ee_rows_by_arr_t1[a0].append((gidx, val, th_ee))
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
            # Verify spin order: (s0, s2) -> T_i0 B_i1 (depends on a_i1); (s2, s0) -> B_i0 T_i1 (depends on a_i0)
            if s0 == "s0" and s1 == "s2":
                sel_j1590.append((gidx, i0, i1, "TB", val, th_ee, th_bb, th_te))
            elif s0 == "s2" and s1 == "s0":
                sel_j1590.append((gidx, i1, i0, "TB", val, th_ee, th_bb, th_te))

    assert len(sel_eb795) == 795, f"Expected 795 ACT EB rows, got {len(sel_eb795)}"
    assert len(sel_j1590) == 1590, f"Expected 1590 ACT joint rows, got {len(sel_j1590)}"

    # Load full 6840x6840 SACC covariance in low-RAM mode, extract needed submatrices, free immediately!
    idx_795 = np.array([r[0] for r in sel_eb795], dtype=np.int64)
    idx_1590 = np.array([r[0] for r in sel_j1590], dtype=np.int64)
    with fits.open(sacc_path, memmap=True) as hdul:
        cov_full = np.array(hdul[150].data, dtype=np.float64)
        # Symmetrize strictly upper-triangular 512x512 tiles in-place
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

        def _compute_peff(rows_map: Dict[str, List[Tuple[int, float, float]]]) -> Dict[str, float]:
            out_p: Dict[str, float] = {}
            for a in act_arrays:
                rs = rows_map[a]
                ix = np.array([r[0] for r in rs], dtype=np.int64)
                y_ee = np.array([r[1] for r in rs], dtype=np.float64)
                t_ee = np.array([r[2] for r in rs], dtype=np.float64)
                C_ee = cov_full[np.ix_(ix, ix)]
                C_ee = 0.5 * (C_ee + C_ee.T)
                num = float(t_ee @ linalg.solve(C_ee, y_ee, assume_a="pos"))
                den = float(t_ee @ linalg.solve(C_ee, t_ee, assume_a="pos"))
                out_p[a.replace("dr6_", "")] = math.sqrt(num / den)
            return out_p

        peff_s2 = _compute_peff(ee_rows_by_arr_s2)
        peff_t1 = _compute_peff(ee_rows_by_arr_t1)
        del cov_full
    gc.collect()

    cov_795 = 0.5 * (cov_795 + cov_795.T)
    cov_1590 = 0.5 * (cov_1590 + cov_1590.T)
    L_795 = linalg.cholesky(cov_795, lower=True)
    L_1590 = linalg.cholesky(cov_1590, lower=True)

    # Exact finite-angle ACT model predictor for EB and TB (given 5 angles g[0..4] and optional peff[0..4])
    def _act_pred_and_jac(g5: np.ndarray, recs: List[Tuple], peff_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        n_r = len(recs)
        pred = np.empty(n_r, dtype=np.float64)
        J = np.zeros((n_r, 5), dtype=np.float64)
        for k, (_, i0, i1, kind, _, th_ee, th_bb, th_te) in enumerate(recs):
            if kind == "EB":
                # Exact finite-angle spin-2 rotation of E_i0 B_i1:
                # 0.5*sin(2*g_i1)*cos(2*g_i0)*EE - 0.5*sin(2*g_i0)*cos(2*g_i1)*BB
                # = 0.25*sin(2*(g0+g1))*(EE-BB) + 0.25*sin(2*(g1-g0))*(EE+BB)
                # Wait: E'_i = c_i E_i - s_i B_i, B'_j = s_j E_j + c_j B_j
                # => <E'_i B'_j> = c_i s_j EE - s_i c_j BB = 0.5*sin(2*(g_i+g_j))*(EE-BB)/2 + 0.5*sin(2*(g_j-g_i))*(EE+BB)/2
                p_sc = peff_vec[i0] * peff_vec[i1]
                c0, s0 = math.cos(2.0 * g5[i0]), math.sin(2.0 * g5[i0])
                c1, s1 = math.cos(2.0 * g5[i1]), math.sin(2.0 * g5[i1])
                pred[k] = p_sc * (c0 * s1 * th_ee - s0 * c1 * th_bb)
                J[k, i0] += p_sc * (-2.0 * s0 * s1 * th_ee - 2.0 * c0 * c1 * th_bb)
                J[k, i1] += p_sc * (2.0 * c0 * c1 * th_ee + 2.0 * s0 * s1 * th_bb)
            else:  # TB: <T_i0 B'_i1> = sin(2*g_i1) * TE * peff[i1]
                p_sc = peff_vec[i1]
                c1, s1 = math.cos(2.0 * g5[i1]), math.sin(2.0 * g5[i1])
                pred[k] = p_sc * (s1 * th_te)
                J[k, i1] += p_sc * (2.0 * c1 * th_te)
        return pred, J

    def _fit_act_5arr(y_vec: np.ndarray, L_chol: np.ndarray, recs: List[Tuple], peff_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        g5 = np.zeros(5, dtype=np.float64)
        bnd = 22.0 * DEG2RAD
        for _ in range(25):
            pred, J = _act_pred_and_jac(g5, recs, peff_vec)
            r = y_vec - pred
            rw = linalg.solve_triangular(L_chol, r, lower=True)
            Jw = linalg.solve_triangular(L_chol, J, lower=True)
            step = linalg.solve(Jw.T @ Jw, Jw.T @ rw, assume_a="pos")
            g5 = np.clip(g5 + step, -bnd, bnd)
            if float(np.max(np.abs(step))) < 1e-14:
                break
        _, Jf = _act_pred_and_jac(g5, recs, peff_vec)
        Jw = linalg.solve_triangular(L_chol, Jf, lower=True)
        C5 = linalg.inv(Jw.T @ Jw)
        return g5 * RAD2DEG, C5 * (RAD2DEG ** 2)

    # 4 ACT noiseless recovery tests (act_eb_795 & act_joint_1590 x {0.3, 5.0 deg})
    peff_s2_vec = np.array([peff_s2[a.replace("dr6_", "")] for a in act_arrays], dtype=np.float64)
    peff_t1_vec = np.array([peff_t1[a.replace("dr6_", "")] for a in act_arrays], dtype=np.float64)
    peff_raw_vec = np.ones(5, dtype=np.float64)

    for est_label, recs_u, L_u in (("act_eb_795", sel_eb795, L_795), ("act_joint_1590", sel_j1590, L_1590)):
        for b_inj in (0.3, 5.0):
            y_inj, _ = _act_pred_and_jac(np.full(5, b_inj * DEG2RAD), recs_u, peff_s2_vec)
            g5_rec, _ = _fit_act_5arr(y_inj, L_u, recs_u, peff_s2_vec)
            b_rec = float(np.mean(g5_rec))
            err_b = float(np.max(np.abs(g5_rec - b_inj)))
            flip = bool(err_b > 1e-8)
            if flip:
                branch_flips_total += 1
            max_rec_err_deg = max(max_rec_err_deg, err_b)
            recovery_rows.append({
                "estimator": est_label,
                "sky_variant": "noiseless_CMB",
                "beta_inj_deg": b_inj,
                "beta_rec_deg": b_rec,
                "abs_err_deg": err_b,
                "max_alpha_err_deg": None,
                "branch_flip": flip,
            })

    # Real ACT DR6 joint 1590-pt fit across ALL THREE calibration conventions!
    y_1590 = np.array([r[4] for r in sel_j1590], dtype=np.float64)
    murphy_sig = np.array([0.09, 0.09, 0.09, 0.11, 0.11], dtype=np.float64)

    def _murphy_cov(rho_inter: float) -> np.ndarray:
        R = np.full((5, 5), rho_inter, dtype=np.float64)
        np.fill_diagonal(R, 1.0)
        # Same-tube pairs: (PA5_90=1, PA5_150=2) and (PA6_90=3, PA6_150=4) have rho_tube = 0.90
        R[1, 2] = R[2, 1] = 0.90
        R[3, 4] = R[4, 3] = 0.90
        return np.outer(murphy_sig, murphy_sig) * R

    def _eval_act_convention(peff_v: np.ndarray) -> Dict[str, Any]:
        g5, C5 = _fit_act_5arr(y_1590, L_1590, sel_j1590, peff_v)
        ones5 = np.ones(5, dtype=np.float64)

        def _gls_at_rho(rho_i: float) -> Tuple[float, float, float]:
            Ctot = C5 + _murphy_cov(rho_i)
            Cinv_1 = linalg.solve(Ctot, ones5, assume_a="pos")
            Cinv_g = linalg.solve(Ctot, g5, assume_a="pos")
            var_b = 1.0 / float(ones5 @ Cinv_1)
            b_hat = float(ones5 @ Cinv_g) * var_b
            s_b = math.sqrt(var_b)
            return b_hat, s_b, b_hat / s_b

        b0, s0, z0 = _gls_at_rho(0.0)
        b50, s50, z50 = _gls_at_rho(0.50)
        tau = 0.30
        B10_50 = (1.0 / math.sqrt(1.0 + (tau / s50) ** 2)) * math.exp(0.5 * (z50 ** 2) * (tau ** 2) / (s50 ** 2 + tau ** 2))
        ln1590 = math.log(1590.0)
        rho_cross = float(optimize.brentq(lambda r: ln1590 - (_gls_at_rho(r)[2] ** 2), 0.0, 0.90, xtol=1e-12))
        return {
            "g5_deg": g5.tolist(),
            "rho0_beta_deg": b0,
            "rho0_sigma_deg": s0,
            "rho0_Z": z0,
            "naive_dBIC_zero_crossing_rho_inter": rho_cross,
            "rho0p50_beta_deg": b50,
            "rho0p50_sigma_deg": s50,
            "rho0p50_Z": z50,
            "rho0p50_B10_tau0p30": B10_50,
        }

    act_conventions = {
        "peff_calibrated_1000p5_3000p5_aligned_seat2": _eval_act_convention(peff_s2_vec),
        "raw_uncalibrated_peff_eq_1_aligned_seat4": _eval_act_convention(peff_raw_vec),
        "sensitivity_table1_ee_to_4000p5_wave3_seat5": _eval_act_convention(peff_t1_vec),
        "peff_1000p5_3000p5": peff_s2,
        "peff_table1_4000p5": peff_t1,
    }
    del cov_795, cov_1590, L_795, L_1590
    gc.collect()

    # --- 3.6 Exact 246/246 Clopper-Pearson 95% CI Audit on Seat 2 JSON ---
    cp_audit = verify_all_clopper_pearson_in_j2(j2)

    _, rss_peak = get_rss_mb()
    print(f"  [Block 3] PSD=0/48={all_psd_zero_nonpsd}, 18/18 rec max_err={max_rec_err_deg:.3e} deg (flips={branch_flips_total}), "
          f"Thm3.2 rank={rank_thm32}/6, CP={cp_audit['n_intervals_checked']} (err={cp_audit['n_cp_errors']}), "
          f"ACT cross={act_conventions['peff_calibrated_1000p5_3000p5_aligned_seat2']['naive_dBIC_zero_crossing_rho_inter']:.6f}, "
          f"LoLLiPoP T={T_299:.4f} ({time.perf_counter()-t0:.2f}s | Peak={rss_peak:.1f} MB)")
    return {
        "runtime_sec": time.perf_counter() - t0,
        "blocker_1_psd_independent": {
            "all_6_cases_zero_non_psd_bins": bool(all_psd_zero_nonpsd),
            "max_min_eig_diff_vs_seat2_json": float(max_psd_eig_diff),
            "cases": psd_check,
        },
        "blocker_2_noiseless_recovery_18": {
            "n_tests": len(recovery_rows),
            "branch_flips_total": int(branch_flips_total),
            "max_abs_err_deg": float(max_rec_err_deg),
            "beta_to_45_minus_beta_chi2_invariance_diff": float(sym_chi2_diff),
            "rows": recovery_rows,
        },
        "blocker_4a_thm32_counterexample": {
            "analytic_3x3_det": float(det_3x3),
            "full_fisher_rank": int(rank_thm32),
            "sym_only_fisher_rank": int(rank_sym_only),
            "full_fisher_min_eig": float(ev_thm32[0]),
        },
        "blockers_3_5_clopper_pearson_audit": cp_audit,
        "blocker_9_act_dual_range_reconciliation": act_conventions,
        "blocker_9_lollipop_raw_independent": {
            "full_897x897_rank": int(rank_full),
            "eb_299x299_rank": int(rank_eb),
            "eb_299x299_min_eig": float(min_eig_eb),
            "ell_2_300": {
                "gamma_deg": float(g299_rad * RAD2DEG),
                "sigma_raw_deg": float(sig299_rad * RAD2DEG),
                "z_naive": float(z299_naive),
                "z_hartlap": float(z299_hartlap),
                "Q_min": float(Q_min_299),
                "wishart_pivot_df": int(df_299),
                "wishart_pivot_T": float(T_299),
                "wishart_pivot_p": float(p_T_299),
            },
            "ell_2_30": {
                "linear_gamma_deg": float(g29_lin_rad * RAD2DEG),
                "linear_sigma_deg": float(sig29_lin_rad * RAD2DEG),
                "linear_T": float(T_29),
                "linear_p": float(p_T_29),
                "finite_angle_raw_gamma_deg": float(g29_fa_deg),
                "finite_angle_raw_sigma_deg": float(sig29_fa_deg),
                "finite_angle_hds_sigma_deg": float(sig29_hds_deg),
            },
        },
    }


# =============================================================================
# BLOCK 4: INDEPENDENT VERIFICATION OF SEAT N1-3 WAVE-4 BLOCKERS #4b, #6, §5.2, §7
# =============================================================================
def run_block4_seat3_wave4_independent(raw_bundle: Dict[str, Any], j3: Dict[str, Any], md3: str) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 4] Independent Verification of Seat N1-3 (Thm 1/2A CEs, Eskilt S_5 + 12 Leaks, HiLLiPoP WL & Odd/Even)...")

    # --- 4.1 Blocker #4b Theorem 1: Codex R2 Necessity CE (1,001 angles) + Test 1A, 1D, 1E ---
    r_val = 0.5
    betas_1001 = np.linspace(0.0, math.pi, 1001)
    max_w_err = 0.0
    max_phi_err_deg = 0.0
    min_eig_1b = float("inf")
    for b_rad in betas_1001:
        z = complex(math.cos(2.0 * b_rad), math.sin(2.0 * b_rad))
        # P1 = (z + r_val)C - A - B + N, P2 = zC + A, P3 = zC + B; latent [C, A, B, N] iid unit variance
        M_lat = np.array([
            [z + r_val, -1.0, -1.0, 1.0],
            [z, 1.0, 0.0, 0.0],
            [z, 0.0, 1.0, 0.0],
        ], dtype=np.complex128)
        # Standardized H_ij = E[P_i^* P_j] = conj(M_lat) @ M_lat.T
        H = np.conj(M_lat) @ M_lat.T
        ev = float(np.min(linalg.eigvalsh(H)))
        min_eig_1b = min(min_eig_1b, ev)
        W = H[0, 1] * H[1, 2] * H[2, 0]
        max_w_err = max(max_w_err, abs(W - 0.25))
        max_phi_err_deg = max(max_phi_err_deg, abs(math.degrees(np.angle(W))))

    # Test 1A: E[C^* D] = 0.5 at beta = 0.28 deg
    f_1a = np.array([0.1, 1.0, 2.0])
    z_28 = complex(math.cos(2.0 * 0.28 * DEG2RAD), math.sin(2.0 * 0.28 * DEG2RAD))
    # H_ij = E[P_i^* P_j] = 1 + f_i f_j + 0.5*(z^* f_j + z f_i)
    H_1a = 1.0 + np.outer(f_1a, f_1a) + 0.5 * (np.conj(z_28) * f_1a[None, :] + z_28 * f_1a[:, None])
    phi_1a_deg = float(math.degrees(np.angle(H_1a[0, 1] * H_1a[1, 2] * H_1a[2, 0])))

    # Test 1D: real W = -0.125 -> Phi = 180 deg
    V120 = np.array([
        [1.0, 0.0],
        [-0.5, math.sqrt(3.0) / 2.0],
        [-0.5, -math.sqrt(3.0) / 2.0],
    ], dtype=np.float64)
    H_1d = V120 @ V120.T + 0.01 * np.eye(3)
    W_1d = float(H_1d[0, 1] * H_1d[1, 2] * H_1d[2, 0])
    phi_1d_deg = float(math.degrees(np.angle(W_1d + 0j)))

    # --- 4.2 Blocker #4b Theorem 2A & Real Eskilt 2023 HFI Acoustic Filter (Exact S_5 + 12 Leaks + g_null) ---
    esk = np.load(DATA_ROOT / "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy")
    # Rows: 72 bins from ell=51..1490 (delta_ell=20); cols: [0]=ell_c or [0]=EB, [1]=err? Verify shape!
    # Wait: eskilt2023_HFI_f_sky_092_EB_o.npy has shape (2, 72) -> [0] = EB (C_ell or D_ell), [1] = sigma!
    if esk.shape[0] == 2:
        eb_esk_cl = np.asarray(esk[0], dtype=np.float64)
        err_esk_cl = np.asarray(esk[1], dtype=np.float64)
    else:
        eb_esk_cl = np.asarray(esk[:, 0], dtype=np.float64)
        err_esk_cl = np.asarray(esk[:, 1], dtype=np.float64)
    n_esk = len(eb_esk_cl)
    assert n_esk == 72
    pr3 = raw_bundle["pr3"]
    ell_c_esk = np.arange(51, 1490, 20, dtype=np.float64) + 9.5  # [60.5, 80.5, ..., 1480.5]
    fac_esk = ell_c_esk * (ell_c_esk + 1.0) / (2.0 * math.pi)
    y_esk = eb_esk_cl * fac_esk
    sig_esk = err_esk_cl * fac_esk
    # Binned theory D_ell^{EE} - D_ell^{BB} over each 20-ell bin [51+20k, 71+20k)
    d_th_esk = np.array([
        float(np.mean(pr3["EE"][51 + 20 * k:71 + 20 * k] - pr3["BB"][51 + 20 * k:71 + 20 * k]))
        for k in range(n_esk)
    ], dtype=np.float64)
    t_esk = 2.0 * d_th_esk  # radians -> D_EB

    def _run_constrained_gls(y: np.ndarray, sig: np.ndarray, t: np.ndarray, B: np.ndarray) -> Dict[str, Any]:
        inv_s = 1.0 / sig
        yw = y * inv_s
        tw = t * inv_s
        Bw = B * inv_s[:, None]
        Q, _ = linalg.qr(Bw, mode="economic")
        P_perp = np.eye(len(y)) - Q @ Q.T
        tw_p = P_perp @ tw
        denom = float(tw_p @ tw_p)
        w_ac = (P_perp @ tw_p) * inv_s / denom  # data-space weight vector: gamma_rad = w_ac^T y
        g_rad = float(w_ac @ y)
        s_rad = 1.0 / math.sqrt(denom)
        # Residual chi2 = ||P_perp(yw - g_rad * tw)||^2
        rw = P_perp @ (yw - g_rad * tw)
        chi2_ac = float(rw @ rw)
        # Broadband
        denom_bb = float(tw @ tw)
        g_bb = float((tw @ yw) / denom_bb)
        s_bb = 1.0 / math.sqrt(denom_bb)
        chi2_bb = float(np.sum((yw - g_bb * tw) ** 2))
        return {
            "w_ac": w_ac,
            "gamma_ac_deg": g_rad * RAD2DEG,
            "sigma_ac_deg": s_rad * RAD2DEG,
            "z_ac": g_rad / s_rad,
            "chi2_ac": chi2_ac,
            "gamma_bb_deg": g_bb * RAD2DEG,
            "sigma_bb_deg": s_bb * RAD2DEG,
            "z_bb": g_bb / s_bb,
            "chi2_bb": chi2_bb,
            "orth_data_rel": float(linalg.norm(B.T @ w_ac) / (linalg.norm(B) * linalg.norm(w_ac))),
            "unit_resp_err": abs(float(w_ac @ t) - 1.0),
        }

    x_esk = ell_c_esk / 600.0
    B5 = np.column_stack([np.ones_like(x_esk), x_esk ** (-0.42), x_esk ** (-1.0), x_esk, (x_esk ** (-0.42)) * np.log(x_esk)])
    B6 = np.column_stack([B5, x_esk ** 2])
    B_err_dossier = np.column_stack([np.ones_like(x_esk), x_esk ** (-2.0), x_esk ** (-1.0), x_esk, np.log(x_esk)])

    res_s5 = _run_constrained_gls(y_esk, sig_esk, t_esk, B5)
    res_s6 = _run_constrained_gls(y_esk, sig_esk, t_esk, B6)
    res_err_d = _run_constrained_gls(y_esk, sig_esk, t_esk, B_err_dossier)

    # Codex R2 out-of-span g_null
    w5 = res_s5["w_ac"]
    w6 = res_s6["w_ac"]
    ratio_32 = float((w5 @ (x_esk ** 3)) / (w5 @ (x_esk ** 2)))
    g_null = (x_esk ** 3) - ratio_32 * (x_esk ** 2)
    B5_aug = np.column_stack([B5, g_null])
    B5_aug_n = B5_aug / np.linalg.norm(B5_aug, axis=0, keepdims=True)
    sv_aug = linalg.svdvals(B5_aug_n)
    g_null_rank = int(np.sum(sv_aug > 1e-10))
    g_null_resp_rad = float(w5 @ g_null)

    # All 12 leakage responses (comparing directly against Seat 3 JSON!)
    leak_funcs = {
        "in_span_1": np.ones_like(x_esk),
        "in_span_x_m0p42": x_esk ** (-0.42),
        "in_span_x_m1": x_esk ** (-1.0),
        "in_span_x_p1": x_esk,
        "in_span_x_m0p42_lnx": (x_esk ** (-0.42)) * np.log(x_esk),
        "out_of_span_x2_codex": x_esk ** 2,
        "out_of_span_x_m2": x_esk ** (-2.0),
        "out_of_span_x3": x_esk ** 3,
        "out_of_span_ln2x": np.log(x_esk) ** 2,
        "out_of_span_x_m0p42_ln2x": (x_esk ** (-0.42)) * (np.log(x_esk) ** 2),
        "out_of_span_codex_r2_gnull": g_null,
        "matched_cmb_template_per_deg": t_esk * DEG2RAD,
    }
    leak_check: Dict[str, Any] = {}
    max_leak_diff = 0.0
    ref_leaks = req(j3, "module2_blocker4b_theorem2a_eskilt", "out_of_span_leakage_tests")
    for lk, g_vec in leak_funcs.items():
        v5 = float(w5 @ g_vec) * RAD2DEG
        v6 = float(w6 @ g_vec) * RAD2DEG
        r5 = float(req(ref_leaks, lk, "S5_delta_gamma_deg_per_unit_Dl"))
        r6 = float(req(ref_leaks, lk, "S6_with_x2_delta_gamma_deg_per_unit_Dl"))
        max_leak_diff = max(max_leak_diff, abs(v5 - r5), abs(v6 - r6))
        leak_check[lk] = {"S5_deg": v5, "S6_deg": v6, "diff_S5_vs_j3": abs(v5 - r5), "diff_S6_vs_j3": abs(v6 - r6)}

    # Eskilt [200, 1350] centers check
    m_200_1350 = (ell_c_esk >= 200.0) & (ell_c_esk <= 1350.0)
    res_200_1350 = _run_constrained_gls(y_esk[m_200_1350], sig_esk[m_200_1350], t_esk[m_200_1350], B5[m_200_1350])

    # --- 4.3 Raw HiLLiPoP Standardized Wilson Loops (850 <= ell < 1150) & 6-Pair Odd/Even (fixing 143Ax143B!) ---
    CL = raw_bundle["CL_fits"]
    ERR = raw_bundle["ERR_fits"]
    splits = raw_bundle["splits"]
    sp_idx = {s: i for i, s in enumerate(splits)}

    def _edge_H_and_w(i: int, j: int, lo: int, hi: int) -> Tuple[np.ndarray, np.ndarray]:
        ee = 0.5 * (CL[(i, j)][1, lo:hi] + CL[(j, i)][1, lo:hi])
        bb = 0.5 * (CL[(i, j)][2, lo:hi] + CL[(j, i)][2, lo:hi])
        eb = CL[(i, j)][5, lo:hi]
        be = CL[(j, i)][5, lo:hi]
        H_l = (ee + bb) + 1j * (eb - be)  # STANDARDIZED H_ij = E[P_i^* P_j]
        err_eb = np.maximum(0.5 * (ERR[(i, j)][5, lo:hi] + ERR[(j, i)][5, lo:hi]), 1e-12)
        return H_l, 1.0 / (err_eb ** 2)

    def _wl_triangle_band(t3: Tuple[str, str, str], lo: int = 850, hi: int = 1150, mode: str = "matched") -> Dict[str, float]:
        i, j, k = sp_idx[t3[0]], sp_idx[t3[1]], sp_idx[t3[2]]
        edges_p = [(i, j), (j, k), (k, i)]
        Hs, vims = [], []
        for a, b in edges_p:
            ee = 0.5 * (CL[(a, b)][1, lo:hi] + CL[(b, a)][1, lo:hi])
            bb = 0.5 * (CL[(a, b)][2, lo:hi] + CL[(b, a)][2, lo:hi])
            eb = CL[(a, b)][5, lo:hi]
            be = CL[(b, a)][5, lo:hi]
            Hs.append((ee + bb) + 1j * (eb - be))  # STANDARDIZED H_ab = E[P_a^* P_b]
            vims.append(ERR[(a, b)][5, lo:hi] ** 2 + ERR[(b, a)][5, lo:hi] ** 2)
        if mode == "matched":
            w_com = 1.0 / np.maximum(vims[0] + vims[1] + vims[2], 1e-30)
            ws = [w_com, w_com, w_com]
        else:
            ws = [1.0 / np.maximum(v, 1e-30) for v in vims]

        def _phi_sub(mask: np.ndarray) -> float:
            W = 1.0 + 0.0j
            for ke in range(3):
                wk = ws[ke][mask]
                W *= np.sum(wk * Hs[ke][mask]) / np.sum(wk)
            return float(math.degrees(np.angle(W)))

        n_l = hi - lo
        phi_all = _phi_sub(np.ones(n_l, dtype=bool))
        # 30-block leave-one-block-out jackknife (block size = 10)
        n_blk = 30
        blk_sz = n_l // n_blk
        phis_jk = np.empty(n_blk, dtype=np.float64)
        for b in range(n_blk):
            m = np.ones(n_l, dtype=bool)
            m[b * blk_sz:(b + 1) * blk_sz] = False
            phis_jk[b] = _phi_sub(m)
        sig_jk = math.sqrt((n_blk - 1.0) / n_blk * float(np.sum((phis_jk - np.mean(phis_jk)) ** 2)))
        return {"phi_deg": phi_all, "sigma_jk_deg": sig_jk, "z_jk": phi_all / sig_jk}

    wl_143ab_217a_m = _wl_triangle_band(("143A", "143B", "217A"), 850, 1150, "matched")
    wl_143ab_217a_p = _wl_triangle_band(("143A", "143B", "217A"), 850, 1150, "peredge")
    wl_217ab_143a_m = _wl_triangle_band(("217A", "217B", "143A"), 850, 1150, "matched")
    wl_217ab_143a_p = _wl_triangle_band(("217A", "217B", "143A"), 850, 1150, "peredge")

    # Raw HiLLiPoP 6-pair odd-vs-even (Even {2,4}: [300,500] U [900,1100], Odd {3,5}: [600,800] U [1200,1400])
    ells_hp = np.arange(50, 1491, dtype=np.float64)
    x_hp = ells_hp / 600.0
    t_hp = 2.0 * (pr3["EE"][50:1491] - pr3["BB"][50:1491])
    m_ev = ((ells_hp >= 300) & (ells_hp <= 500)) | ((ells_hp >= 900) & (ells_hp <= 1100))
    m_od = ((ells_hp >= 600) & (ells_hp <= 800)) | ((ells_hp >= 1200) & (ells_hp <= 1400))
    B5_hp = np.column_stack([np.ones_like(x_hp), x_hp ** (-0.42), x_hp ** (-1.0), x_hp, (x_hp ** (-0.42)) * np.log(x_hp)])

    def _pair_eb_sym(pair_list: List[Tuple[int, int]]) -> Tuple[np.ndarray, np.ndarray]:
        # Equal-weight coadd of symmetrized 0.5*(EB_ij + EB_ji) over pair_list
        ys = [0.5 * (CL[(i, j)][5, 50:1491] + CL[(j, i)][5, 50:1491]) for i, j in pair_list]
        vs = [0.25 * (ERR[(i, j)][5, 50:1491] ** 2 + ERR[(j, i)][5, 50:1491] ** 2) for i, j in pair_list]
        y_c = np.mean(ys, axis=0)
        e_c = np.sqrt(np.sum(vs, axis=0)) / float(len(pair_list))
        return y_c, e_c

    odd_even_pairs_spec = [
        ("100Ax100B", [(0, 1)]),
        ("143Ax143B", [(2, 3)]),
        ("217Ax217B", [(4, 5)]),
        ("100x143_coadd", [(0, 2), (0, 3), (1, 2), (1, 3)]),
        ("143x217_coadd", [(2, 4), (2, 5), (3, 4), (3, 5)]),
        ("100x217_coadd", [(0, 4), (0, 5), (1, 4), (1, 5)]),
    ]
    odd_even_ind: Dict[str, Any] = {}
    max_oe_diff = 0.0
    ref_oe_list = req(j3, "module5_blocker6_hillipop_odd_even", "real_data_reconciled", "pairs_6_table")
    ref_oe_map = {req(r, "pair"): r for r in ref_oe_list}
    for pname, plist in odd_even_pairs_spec:
        y_p, e_p = _pair_eb_sym(plist)
        w_p = 1.0 / (e_p ** 2)
        # Unfiltered even/odd
        g_ev = float(np.sum(w_p[m_ev] * t_hp[m_ev] * y_p[m_ev]) / np.sum(w_p[m_ev] * t_hp[m_ev] ** 2)) * RAD2DEG
        s_ev = (1.0 / math.sqrt(float(np.sum(w_p[m_ev] * t_hp[m_ev] ** 2)))) * RAD2DEG
        g_od = float(np.sum(w_p[m_od] * t_hp[m_od] * y_p[m_od]) / np.sum(w_p[m_od] * t_hp[m_od] ** 2)) * RAD2DEG
        s_od = (1.0 / math.sqrt(float(np.sum(w_p[m_od] * t_hp[m_od] ** 2)))) * RAD2DEG
        z_unfilt = (g_ev - g_od) / math.hypot(s_ev, s_od)
        # Shared 5-mode joint GLS: [t_even, t_odd, B5] (projected via whitened QR!)
        inv_e = 1.0 / e_p
        Q_oe, _ = linalg.qr(B5_hp * inv_e[:, None], mode="economic")
        P_oe = np.eye(len(ells_hp)) - Q_oe @ Q_oe.T
        tw_ev = P_oe @ ((t_hp * m_ev) * inv_e)
        tw_od = P_oe @ ((t_hp * m_od) * inv_e)
        A_oe = np.column_stack([tw_ev, tw_od])
        C_par = linalg.inv(A_oe.T @ A_oe)
        beta_par = C_par @ (A_oe.T @ (P_oe @ (y_p * inv_e)))
        g5_ev = float(beta_par[0]) * RAD2DEG
        g5_od = float(beta_par[1]) * RAD2DEG
        var_diff = float(C_par[0, 0] + C_par[1, 1] - 2.0 * C_par[0, 1]) * (RAD2DEG ** 2)
        z_5mode = (g5_ev - g5_od) / math.sqrt(var_diff)

        ref_r = ref_oe_map[pname]
        d_ev = abs(g_ev - float(req(ref_r, "unfiltered_even24_deg")))
        d_od = abs(g_od - float(req(ref_r, "unfiltered_odd35_deg")))
        d_zu = abs(z_unfilt - float(req(ref_r, "unfiltered_z_nom")))
        d_z5 = abs(z_5mode - float(req(ref_r, "filt5_z_nom")))
        max_oe_diff = max(max_oe_diff, d_ev, d_od, d_zu, d_z5)
        odd_even_ind[pname] = {
            "unfiltered_even24_deg": g_ev, "unfiltered_even24_sig_deg": s_ev,
            "unfiltered_odd35_deg": g_od, "unfiltered_odd35_sig_deg": s_od,
            "unfiltered_z_nom": z_unfilt,
            "filt5_even24_deg": g5_ev, "filt5_odd35_deg": g5_od,
            "filt5_z_nom": z_5mode,
            "max_diff_vs_j3": max(d_ev, d_od, d_zu, d_z5),
        }

    # --- 4.4 Exact 36/72/126/252 Family Counts, p/Z Arithmetic & Erler et al. (1809.06446) Check ---
    wl_mc = req(j3, "module3_blocker6_hillipop_wilson_loop", "correlated_mc_calibration")
    fam_counts_ok = True
    fam_pz_max_err = 0.0
    for w_mode in ("matched_common_weights", "per_edge_weights_seat5"):
        for fkey, exp_n in (("W1_36_seat3_splitnull", 36), ("W2_72_all12_splitnull", 72), ("W3_126_all21_triangles", 126)):
            fd = req(wl_mc, w_mode, fkey)
            if int(req(fd, "n_tests")) != exp_n:
                fam_counts_ok = False
            k_ex = int(req(fd, "mc_exceed_count"))
            n_dr = int(req(fd, "mc_n_draws"))
            p_ex = (k_ex + 1.0) / (n_dr + 1.0)
            z_ex = float(stats.norm.isf(0.5 * p_ex))
            fam_pz_max_err = max(fam_pz_max_err, abs(p_ex - float(req(fd, "correlated_empirical_p_global"))),
                                 abs(z_ex - float(req(fd, "correlated_global_z_equiv"))))
    c252 = req(wl_mc, "combined_252_both_weightings")
    if int(req(c252, "n_tests")) != 252:
        fam_counts_ok = False

    erler_ok = ("Erler et al." in md3) and ("1809.06446" in md3) and ("Remazeilles" not in md3)

    _, rss_peak = get_rss_mb()
    print(f"  [Block 4] Thm1 max|W-1/4|={max_w_err:.3e}, Thm2A g_null={abs(g_null_resp_rad):.3e} rad (rk={g_null_rank}), "
          f"Eskilt={res_s5['gamma_ac_deg']:+.6f} ({res_s5['z_ac']:+.4f}s), 12-leak diff={max_leak_diff:.3e}, "
          f"OE diff={max_oe_diff:.3e}, Erler={erler_ok} ({time.perf_counter()-t0:.2f}s | Peak={rss_peak:.1f} MB)")
    return {
        "runtime_sec": time.perf_counter() - t0,
        "thm1_codex_r2_necessity_ce": {
            "n_angles": 1001,
            "max_abs_W_minus_quarter": float(max_w_err),
            "max_abs_phi_deg": float(max_phi_err_deg),
            "min_eig_H": float(min_eig_1b),
            "test_1A_phi_0p28deg": float(phi_1a_deg),
            "test_1D_phi_deg": float(phi_1d_deg),
        },
        "thm2a_eskilt_independent": {
            "S5_gamma_ac_deg": float(res_s5["gamma_ac_deg"]),
            "S5_sigma_ac_deg": float(res_s5["sigma_ac_deg"]),
            "S5_z_ac": float(res_s5["z_ac"]),
            "S5_chi2_ac": float(res_s5["chi2_ac"]),
            "S5_gamma_bb_deg": float(res_s5["gamma_bb_deg"]),
            "S5_z_bb": float(res_s5["z_bb"]),
            "S6_gamma_ac_deg": float(res_s6["gamma_ac_deg"]),
            "S6_z_ac": float(res_s6["z_ac"]),
            "centers_200_1350_gamma_deg": float(res_200_1350["gamma_ac_deg"]),
            "centers_200_1350_z_ac": float(res_200_1350["z_ac"]),
            "erroneous_dossier_basis_gamma_deg": float(res_err_d["gamma_ac_deg"]),
            "erroneous_dossier_basis_z_ac": float(res_err_d["z_ac"]),
            "g_null_augmented_rank": int(g_null_rank),
            "g_null_response_rad": float(g_null_resp_rad),
            "max_12_leakage_abs_diff_vs_j3": float(max_leak_diff),
            "leakage_12_table": leak_check,
        },
        "hillipop_wl_standardized_raw": {
            "143A_143B_217A_matched": wl_143ab_217a_m,
            "143A_143B_217A_peredge": wl_143ab_217a_p,
            "217A_217B_143A_matched": wl_217ab_143a_m,
            "217A_217B_143A_peredge": wl_217ab_143a_p,
        },
        "hillipop_odd_even_raw": {
            "max_abs_diff_vs_j3": float(max_oe_diff),
            "pairs": odd_even_ind,
        },
        "family_counts_36_72_126_252_ok": bool(fam_counts_ok),
        "family_pz_arithmetic_max_err": float(fam_pz_max_err),
        "erler_2019_1809_06446_attribution_ok": bool(erler_ok),
    }


# =============================================================================
# BLOCK 5: INDEPENDENT VERIFICATION OF SEAT N1-4 (BLOCKER #7, EXACT CE-1B, ALL 8 CE)
# =============================================================================
def _healpix_ring_geometry(nside: int) -> List[Tuple[int, int, float, float]]:
    rings: List[Tuple[int, int, float, float]] = []
    npix = 12 * nside * nside
    idx = 0
    for ir in range(1, 4 * nside):
        if ir < nside:
            nphi = 4 * ir
            z = 1.0 - (ir * ir) / (3.0 * nside * nside)
            phi0 = math.pi / nphi
        elif ir <= 3 * nside:
            nphi = 4 * nside
            z = (4.0 / 3.0) - (2.0 * ir) / (3.0 * nside)
            phi0 = (math.pi / nphi) if ((ir - nside) % 2 == 0) else 0.0
        else:
            jr = 4 * nside - ir
            nphi = 4 * jr
            z = -1.0 + (jr * jr) / (3.0 * nside * nside)
            phi0 = math.pi / nphi
        th = math.acos(max(-1.0, min(1.0, z)))
        rings.append((idx, nphi, th, phi0))
        idx += nphi
    assert idx == npix
    return rings


def _dY_dth(ell: int, m: int, theta: np.ndarray) -> np.ndarray:
    Ylm = special.sph_harm_y(ell, m, theta, 0.0)
    if ell - 1 >= m:
        Ylm1 = special.sph_harm_y(ell - 1, m, theta, 0.0)
        c = math.sqrt((2.0 * ell + 1.0) / (2.0 * ell - 1.0) * (ell * ell - m * m))
    else:
        Ylm1 = 0.0
        c = 0.0
    return (ell * np.cos(theta) * Ylm - c * Ylm1) / np.sin(theta)


def _spin2_Y_phi0(ell: int, m: int, theta: np.ndarray, s: int) -> np.ndarray:
    """Exact spin-weighted spherical harmonics _{+/-2}Y_{lm}(theta, 0) via scipy.special.sph_harm_y ONLY."""
    Ylm = special.sph_harm_y(ell, m, theta, 0.0)
    dY = _dY_dth(ell, m, theta)
    cot = np.cos(theta) / np.sin(theta)
    inv_s = 1.0 / np.sin(theta)
    ms = (1.0 if s == 2 else -1.0) * m
    val = -(2.0 * cot + 2.0 * ms * inv_s) * dY + (2.0 * m * m * (inv_s ** 2) + 2.0 * ms * np.cos(theta) * (inv_s ** 2) - ell * (ell + 1.0)) * Ylm
    return np.real(math.sqrt(1.0 / ((ell - 1.0) * ell * (ell + 1.0) * (ell + 2.0))) * val)


def _exact_ring_spin2_pcl(
    Q: np.ndarray,
    U: np.ndarray,
    mask: np.ndarray,
    rings: List[Tuple[int, int, float, float]],
    lmax: int,
    Yp: Dict[Tuple[int, int], np.ndarray],
    Ym: Dict[Tuple[int, int], np.ndarray],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    npix = len(Q)
    dpix = 4.0 * math.pi / npix
    fsky_w2 = float(np.mean(mask ** 2))
    n_rings = len(rings)
    Fp = np.zeros((n_rings, lmax + 1), dtype=np.complex128)
    Fm = np.zeros((n_rings, lmax + 1), dtype=np.complex128)
    Qm = Q * mask
    Um = U * mask
    ms = np.arange(lmax + 1, dtype=np.int64)
    for ir, (start, nphi, _, phi0) in enumerate(rings):
        sl = slice(start, start + nphi)
        pp = Qm[sl] + 1j * Um[sl]
        pm = Qm[sl] - 1j * Um[sl]
        if not (np.any(pp) or np.any(pm)):
            continue
        idx_m = ms % nphi
        ph_shift = np.exp(-1j * ms * phi0) * dpix
        Fp[ir] = np.fft.fft(pp)[idx_m] * ph_shift
        Fm[ir] = np.fft.fft(pm)[idx_m] * ph_shift

    Cee = np.zeros(lmax + 1, dtype=np.float64)
    Cbb = np.zeros(lmax + 1, dtype=np.float64)
    Ceb = np.zeros(lmax + 1, dtype=np.float64)
    for l in range(2, lmax + 1):
        s_ee = 0.0
        s_bb = 0.0
        s_eb = 0.0
        for m in range(0, l + 1):
            a_p = complex(np.dot(Yp[(l, m)], Fp[:, m]))
            a_m = complex(np.dot(Ym[(l, m)], Fm[:, m]))
            aE = -0.5 * (a_p + a_m)
            aB = 0.5j * (a_p - a_m)
            wt = 1.0 if m == 0 else 2.0
            s_ee += wt * float((aE * np.conj(aE)).real)
            s_bb += wt * float((aB * np.conj(aB)).real)
            s_eb += wt * float((aE * np.conj(aB)).real)
        denom = (2.0 * l + 1.0) * fsky_w2
        Cee[l] = s_ee / denom
        Cbb[l] = s_bb / denom
        Ceb[l] = s_eb / denom
    ells = np.arange(lmax + 1, dtype=np.float64)
    fac = ells * (ells + 1.0) / (2.0 * math.pi)
    return Cee, Cbb, Ceb, Cee * fac, Cbb * fac, Ceb * fac


def run_block5_seat4_and_all8_ce(raw_bundle: Dict[str, Any], j4: Dict[str, Any], md4: str) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 5] Independent Verification of Seat N1-4 (Blocker #7, Exact CE-1B 3200, CE-2E, ALL 8/8 CE-W2-1..8)...")
    pr3 = raw_bundle["pr3"]

    # --- 5.1 Blocker #7 Governance Audit ---
    j4_text = json.dumps(j4)
    no_pass_booleans = ("passes_Planck2018XI_bounds" not in j4_text) and ("passes_Planck2018XI_bounds" not in md4)
    reg_list = req(j4, "W4_3_formal_synthetic_classification_register")
    reg_ids = [req(r, "id") for r in reg_list]
    expected_ids = ["CE-1B", "CE-2E", "CE-W2-1", "CE-W2-2", "CE-W2-3", "CE-W2-4", "CE-W2-5", "CE-W2-6", "CE-W2-7", "CE-W2-8"]
    register_complete = (reg_ids == expected_ids)

    # --- 5.2 EXACT CE-1B Spec (dust_amp=3200, 23 bins [51..491], standardized H_ij = E[P_i^* P_j]) ---
    # Built 100% independently from latent correlated Gaussian fields + scipy.stats.wishart.rvs + FD Jacobian
    freqs4 = np.array([100.0, 143.0, 217.0, 353.0], dtype=np.float64)
    fa = mbb_sed_cmb(freqs4, 1.65, 21.0, 353.0, h_over_kb=0.04799243073)
    fb = mbb_sed_cmb(freqs4, 1.25, 13.5, 353.0, h_over_kb=0.04799243073)
    ells_w = np.arange(51.0, 501.0, 20.0, dtype=np.float64)  # 23 bins
    fac_w = ells_w * (ells_w + 1.0) / (2.0 * math.pi)
    ells_th = pr3["ell_raw"]
    fac_th = ells_th * (ells_th + 1.0) / (2.0 * math.pi)
    C_EE_c = np.interp(ells_w, ells_th, pr3["EE_raw"] / fac_th)
    C_BB_c = np.interp(ells_w, ells_th, pr3["BB_raw"] / fac_th)
    C_E1_tot = (3200.0 * ((ells_w / 80.0) ** (-0.42))) / fac_w
    C_B1_tot = 0.5 * C_E1_tot
    dth_1b = -1.15 * DEG2RAD
    c2, s2 = math.cos(2.0 * dth_1b), math.sin(2.0 * dth_1b)
    w1b, r12 = 0.25, 0.85
    sqw = math.sqrt(w1b)
    norm_1b = (1.0 + sqw * r12 * c2) ** 2 + 0.5 * ((sqw * r12 * s2) ** 2) + w1b * (1.0 - r12 ** 2)

    hfi_noise_rad = np.array([118.0, 70.0, 105.0, 439.0], dtype=np.float64) * ARCMIN2RAD
    hfi_sigb_rad = (np.array([9.66, 7.27, 5.01, 4.86], dtype=np.float64) * ARCMIN2RAD) / math.sqrt(8.0 * math.log(2.0))

    def _phi_std_S8(S8: np.ndarray) -> float:
        H = (S8[:4, :4] + S8[4:, 4:]) + 1j * (S8[:4, 4:] - S8[:4, 4:].T)
        return float(np.angle(H[1, 2] * H[2, 3] * H[3, 1]))

    rng_1b = np.random.default_rng(202612305)
    sn2_ana = 0.0
    sn2_mc = 0.0
    phis_1b_deg: List[float] = []
    sig_ana_deg_list: List[float] = []
    sig_mc_deg_list: List[float] = []
    min_eig_1b_8x8 = float("inf")

    for b, ell in enumerate(ells_w):
        E1 = float(C_E1_tot[b] / norm_1b)
        B1 = float(C_B1_tot[b] / norm_1b)
        A = np.zeros((8, 6), dtype=np.float64)
        A[:4, 0] = 1.0
        A[4:, 1] = 1.0
        A[:4, 2] = fa + fb * (sqw * r12 * c2)
        A[4:, 2] = fb * (sqw * r12 * s2)
        A[:4, 3] = -fb * (sqw * r12 * s2)
        A[4:, 3] = fa + fb * (sqw * r12 * c2)
        A[:4, 4] = fb * math.sqrt(w1b * (1.0 - r12 ** 2))
        A[4:, 5] = fb * math.sqrt(w1b * (1.0 - r12 ** 2))
        S_sig = A @ np.diag([float(C_EE_c[b]), float(C_BB_c[b]), E1, B1, E1, B1]) @ A.T
        S_sig = 0.5 * (S_sig + S_sig.T)
        min_eig_1b_8x8 = min(min_eig_1b_8x8, float(np.min(linalg.eigvalsh(S_sig))))
        N_l = (hfi_noise_rad ** 2) * np.exp(ell * (ell + 1.0) * (hfi_sigb_rad ** 2))
        S_tot = S_sig + np.diag(np.concatenate([N_l, N_l]))
        phi0 = _phi_std_S8(S_sig)
        phis_1b_deg.append(phi0 * RAD2DEG)

        n_m = (2.0 * ell + 1.0) * 20.0 * 0.93
        J = np.zeros((8, 8), dtype=np.float64)
        eps = 1e-7 * max(float(np.max(np.abs(S_tot))), 1e-12)
        for r in range(8):
            for c in range(r, 8):
                dS = np.zeros((8, 8), dtype=np.float64)
                if r == c:
                    dS[r, r] = eps
                    J[r, r] = (_phi_std_S8(S_tot + dS) - _phi_std_S8(S_tot - dS)) / (2.0 * eps)
                else:
                    dS[r, c] = dS[c, r] = eps
                    val = 0.5 * (_phi_std_S8(S_tot + dS) - _phi_std_S8(S_tot - dS)) / (2.0 * eps)
                    J[r, c] = J[c, r] = val
        var_ana = (2.0 / n_m) * float(np.trace(J @ S_tot @ J @ S_tot))
        sn2_ana += (phi0 ** 2) / var_ana
        sig_ana_deg_list.append(math.sqrt(var_ana) * RAD2DEG)

        df_int = int(round(n_m))
        Ws = stats.wishart.rvs(df=df_int, scale=S_tot / df_int, size=4000, random_state=rng_1b)
        Hs = (Ws[:, :4, :4] + Ws[:, 4:, 4:]) + 1j * (Ws[:, :4, 4:] - np.swapaxes(Ws[:, :4, 4:], 1, 2))
        ph_mc = np.angle(Hs[:, 1, 2] * Hs[:, 2, 3] * Hs[:, 3, 1])
        var_mc = float(np.var(ph_mc, ddof=1))
        sn2_mc += (phi0 ** 2) / var_mc
        sig_mc_deg_list.append(math.sqrt(var_mc) * RAD2DEG)

    ce1b_ana_snr = math.sqrt(sn2_ana)
    ce1b_mc_snr = math.sqrt(sn2_mc)

    # CE-1B ell=81 twist-scan diagnostic (decay_factor at ell=81 = (81/200)^(-0.30) = 1.308663)
    def _ce1b_ell81_diag(dth0_deg: float) -> Dict[str, float]:
        decay = (81.0 / 200.0) ** (-0.30)
        dth_eff = dth0_deg * decay * DEG2RAD
        ct, st = math.cos(2.0 * dth_eff), math.sin(2.0 * dth_eff)
        E1, B1 = 2.0, 1.0
        E2 = w1b * (r12 ** 2 * (ct * ct * E1 + st * st * B1) + (1.0 - r12 ** 2) * E1)
        B2 = w1b * (r12 ** 2 * (st * st * E1 + ct * ct * B1) + (1.0 - r12 ** 2) * B1)
        EB2 = w1b * (r12 ** 2) * ct * st * (E1 - B1)
        E1E2 = sqw * r12 * ct * E1
        B1B2 = sqw * r12 * ct * B1
        E1B2 = sqw * r12 * st * E1
        E2B1 = -sqw * r12 * st * B1
        EE = np.outer(fa, fa) * E1 + np.outer(fb, fb) * E2 + (np.outer(fa, fb) + np.outer(fb, fa)) * E1E2
        BB = np.outer(fa, fa) * B1 + np.outer(fb, fb) * B2 + (np.outer(fa, fb) + np.outer(fb, fa)) * B1B2
        EB = np.outer(fb, fb) * EB2 + np.outer(fa, fb) * E1B2 + np.outer(fb, fa) * E2B1
        R_BB = float(BB[2, 3] / math.sqrt(BB[2, 2] * BB[3, 3]))
        R_EE = float(EE[2, 3] / math.sqrt(EE[2, 2] * EE[3, 3]))
        # T correlated with E1/E2 at r_TE_0 = 0.36
        # TE_353 = sqrt(TT*E1)*0.36*(fa[3] + fb[3]*sqw*r12*ct), TB_353 = sqrt(TT*E1)*0.36*(fb[3]*sqw*r12*st)
        psi_tb = 0.5 * math.degrees(math.atan2(fb[3] * sqw * r12 * st, fa[3] + fb[3] * sqw * r12 * ct))
        psi_eb_353 = 0.25 * math.degrees(math.atan2(2.0 * float(EB[3, 3]), float(EE[3, 3] - BB[3, 3])))
        return {
            "E_over_B": float(EE[3, 3] / BB[3, 3]),
            "R_BB_217_353": R_BB,
            "decorr_BB_pct": 100.0 * (1.0 - R_BB),
            "R_EE_217_353": R_EE,
            "psi_TB_deg": psi_tb,
            "psi_EB_353_deg": psi_eb_353,
            "C_E2B2_over_C_E1E1": float(EB2 / E1),
        }

    ce1b_d0 = _ce1b_ell81_diag(0.0)
    ce1b_dh = _ce1b_ell81_diag(-0.575)
    ce1b_df = _ce1b_ell81_diag(-1.15)
    quad_ratio_1b = (ce1b_df["decorr_BB_pct"] - ce1b_d0["decorr_BB_pct"]) / (ce1b_dh["decorr_BB_pct"] - ce1b_d0["decorr_BB_pct"])

    # --- 5.3 CE-2E Exact Trigonometric Moments & Rigid Mixture ---
    ell_2e = 81.0
    psi_a = (-3.1 - 0.85 * (ell_2e - 200.0) / 1000.0) * DEG2RAD
    psi_b = (13.1 - 0.255 * (ell_2e - 200.0) / 1000.0) * DEG2RAD
    c2_2e = 0.80 * math.cos(2.0 * psi_a) + 0.20 * math.cos(2.0 * psi_b)
    s2_2e = 0.80 * math.sin(2.0 * psi_a) + 0.20 * math.sin(2.0 * psi_b)
    c4_2e = 0.80 * math.cos(4.0 * psi_a) + 0.20 * math.cos(4.0 * psi_b)
    s4_2e = 0.80 * math.sin(4.0 * psi_a) + 0.20 * math.sin(4.0 * psi_b)
    psi_tb_2e = 0.5 * math.degrees(math.atan2(s2_2e, c2_2e))
    psi_eb_rigid_2e = 0.25 * math.degrees(math.atan2(s4_2e, c4_2e))
    # Rigid mixture E/B starting from E0=2, B0=1 -> E = 1.5 + 0.5*c4, B = 1.5 - 0.5*c4
    eb_ratio_rigid_2e = (1.5 + 0.5 * c4_2e) / (1.5 - 0.5 * c4_2e)
    r0_restore_2p0 = (1.0 + 3.0 * c4_2e) / (3.0 * c4_2e - 1.0)

    # --- 5.4 ALL 8/8 Counterexamples CE-W2-1 .. CE-W2-8 Explicitly Verified! ---
    # CE-W2-1: Rank-1 skewed filament -> Phi_ijk == 0 identically
    f_c1 = mbb_sed_cmb(freqs4, 1.55, 19.6, 353.0)
    H_c1 = np.outer(f_c1, f_c1) * 3.0 + 0j  # EB_ij = EB_ji -> Im(H) = 0 identically
    phi_ce1 = float(math.degrees(np.angle(H_c1[1, 2] * H_c1[2, 3] * H_c1[3, 1])))

    # CE-W2-2: Uncorrelated 2-cloud dust (1-R_BB = 0.946%) -> Phi_ijk == 0 identically
    # Two uncorrelated clouds: C^{E_i B_j} = f_{1i}f_{1j} EB1 + f_{2i}f_{2j} EB2 is symmetric in (i,j) => Im(H)=0!
    EE_c2 = np.outer(fa, fa) * 2.0 + np.outer(fb, fb) * 1.4
    BB_c2 = np.outer(fa, fa) * 1.0 + np.outer(fb, fb) * 0.7
    EB_c2 = np.outer(fa, fa) * 0.03 - np.outer(fb, fb) * 0.09
    H_c2 = (EE_c2 + BB_c2) + 1j * (EB_c2 - EB_c2.T)
    phi_ce2 = float(math.degrees(np.angle(H_c2[1, 2] * H_c2[2, 3] * H_c2[3, 1])))

    # CE-W2-3: 3-cloud canceling triangle in K_4 at ell=151 (standardized H_ij = E[P_i^* P_j])
    fc_3 = mbb_sed_cmb(freqs4, 1.05, 11.5, 353.0, h_over_kb=0.04799243073)
    ell_c3 = 151.0
    fac_c3 = ell_c3 * (ell_c3 + 1.0) / (2.0 * math.pi)
    C_cmb_c3 = float(np.interp(ell_c3, ells_th, (pr3["EE_raw"] + pr3["BB_raw"]) / fac_th))
    C_E1_c3 = (3200.0 * ((ell_c3 / 80.0) ** (-0.42))) / fac_c3
    C_EBsum_c3 = 1.5 * C_E1_c3
    R0 = C_cmb_c3 + C_EBsum_c3 * (0.60 * np.outer(fa, fa) + 0.25 * np.outer(fb, fb) + 0.15 * np.outer(fc_3, fc_3))
    A12 = np.outer(fa, fb) - np.outer(fb, fa)
    A13 = np.outer(fa, fc_3) - np.outer(fc_3, fa)
    X12_c3 = 0.08 * C_EBsum_c3

    def _im_tri_c3(lam: float) -> float:
        H = R0 + 1j * (X12_c3 * (A12 + lam * A13))
        return float((H[1, 2] * H[2, 3] * H[3, 1]).imag)

    lam_c3 = float(optimize.brentq(_im_tri_c3, -2.0, 2.0, xtol=1e-15, rtol=1e-15))
    H_c3 = R0 + 1j * (X12_c3 * (A12 + lam_c3 * A13))
    phi_c3_143_217_353 = float(math.degrees(np.angle(H_c3[1, 2] * H_c3[2, 3] * H_c3[3, 1])))
    phi_c3_100_217_353 = float(math.degrees(np.angle(H_c3[0, 2] * H_c3[2, 3] * H_c3[3, 0])))
    phi_c3_100_143_217 = float(math.degrees(np.angle(H_c3[0, 1] * H_c3[1, 2] * H_c3[2, 0])))
    phi_c3_100_143_353 = float(math.degrees(np.angle(H_c3[0, 1] * H_c3[1, 3] * H_c3[3, 0])))
    k4_resid_c3 = abs(phi_c3_100_143_217 + phi_c3_100_217_353 - phi_c3_100_143_353 - phi_c3_143_217_353)
    min_eig_c3 = float(np.min(linalg.eigvalsh(H_c3)))

    # CE-W2-4: Flat 0.5% / 1.0% spin-2 E->B leakage passes acoustic filter
    ls4 = np.arange(60, 1481, 20, dtype=np.float64)
    D_EE4 = np.array([float(np.mean(pr3["EE"][int(l - 10):int(l + 10)])) for l in ls4])
    D_BB4 = np.array([float(np.mean(pr3["BB"][int(l - 10):int(l + 10)])) for l in ls4])
    N143 = (60.0 * ARCMIN2RAD) ** 2 * ls4 * (ls4 + 1.0) / (2.0 * math.pi) * np.exp((ls4 ** 2) * ((7.3 * ARCMIN2RAD) ** 2) / (8.0 * math.log(2.0)))
    sig4 = np.sqrt((D_EE4 + N143) * (D_BB4 + N143) / ((2.0 * ls4 + 1.0) * 20.0 * 0.70))
    inv4 = 1.0 / sig4
    x4 = ls4 / 600.0
    B4 = np.column_stack([np.ones_like(x4), x4 ** (-0.42), x4 ** (-1.0), x4, (x4 ** (-0.42)) * np.log(x4)])
    Q4, _ = linalg.qr(B4 * inv4[:, None], mode="economic")
    P4 = np.eye(len(ls4)) - Q4 @ Q4.T
    t4 = P4 @ (2.0 * (D_EE4 - D_BB4) * inv4)
    ce4_1pct_deg = float(math.degrees((t4 @ (P4 @ (0.01 * D_EE4 * inv4))) / float(t4 @ t4)))
    ce4_0p5pct_deg = 0.5 * ce4_1pct_deg

    # CE-W2-5: Continuous 25-comp 3D-twisted dust noisy-rank stress test (EXACT seed=20260505 -> 2.027707 deg!)
    f7 = np.array([30.0, 44.0, 70.0, 100.0, 143.0, 217.0, 353.0], dtype=np.float64)
    a_cmb7 = np.ones(7, dtype=np.float64)
    a_sync7 = np.array([((nu / 30.0) ** (-3.0)) * rj_to_cmb(nu) / rj_to_cmb(30.0) for nu in f7], dtype=np.float64)
    rng5 = np.random.default_rng(20260505)
    A_d25 = np.array([mbb_sed_cmb(f7, b, T, 353.0) for b, T in zip(np.linspace(1.25, 1.85, 25), np.linspace(14.0, 24.0, 25))], dtype=np.float64)
    psis_25 = np.radians(rng5.normal(0.0, 2.5, size=25))
    Ud, _, _ = linalg.svd(A_d25.T, full_matrices=False)

    def _sync_anchored(EE_m: np.ndarray, BB_m: np.ndarray, EB_m: np.ndarray, dust_rank: int = 2) -> float:
        W_pinv = linalg.pinv(np.column_stack([a_cmb7, a_sync7, Ud[:, :dust_rank]]))
        wc, ws = W_pinv[0], W_pinv[1]
        gc_d = 0.25 * math.degrees(math.atan2(2.0 * float(wc @ EB_m @ wc), float(wc @ EE_m @ wc - wc @ BB_m @ wc)))
        gs_d = 0.25 * math.degrees(math.atan2(2.0 * float(ws @ EB_m @ ws), float(ws @ EE_m @ ws - ws @ BB_m @ ws)))
        return gc_d - gs_d

    EE_5 = np.outer(a_cmb7, a_cmb7) * 30.0 + np.outer(a_sync7, a_sync7) * 5.0
    BB_5 = np.outer(a_cmb7, a_cmb7) * 0.05 + np.outer(a_sync7, a_sync7) * 2.5
    EB_5 = np.zeros((7, 7), dtype=np.float64)
    for k in range(25):
        ak = A_d25[k]
        ck, sk = math.cos(2.0 * psis_25[k]), math.sin(2.0 * psis_25[k])
        EE_5 += np.outer(ak, ak) * (6.0 * ck * ck + 3.2 * sk * sk)
        BB_5 += np.outer(ak, ak) * (6.0 * sk * sk + 3.2 * ck * ck)
        EB_5 += np.outer(ak, ak) * (0.5 * math.sin(4.0 * psis_25[k]) * 2.8)
    ce5_draws = []
    scale_5 = np.sqrt(np.outer(np.diag(EE_5), np.diag(BB_5)))
    for _ in range(200):
        n_m5 = rng5.normal(0.0, 0.02, (7, 7))
        ce5_draws.append(_sync_anchored(EE_5, BB_5, EB_5 + 0.5 * n_m5 + 0.5 * n_m5.T * scale_5, 2))
    ce5_std_deg = float(np.std(ce5_draws))  # EXACT 2.027707 deg (retiring Wave-3 report typo 3.28 deg!)

    # CE-W2-6 / 6b: Chiral synchrotron -0.30 deg & Faraday RM = 30 rad/m^2
    th_s = -0.30 * DEG2RAD
    cs, ss = math.cos(2.0 * th_s), math.sin(2.0 * th_s)
    ak1 = mbb_sed_cmb(f7, 1.55, 19.6, 353.0)
    EE_6 = np.outer(a_cmb7, a_cmb7) * 30.0 + np.outer(ak1, ak1) * 150.0 + np.outer(a_sync7, a_sync7) * (5.0 * cs * cs + 2.5 * ss * ss)
    BB_6 = np.outer(a_cmb7, a_cmb7) * 0.05 + np.outer(ak1, ak1) * 80.0 + np.outer(a_sync7, a_sync7) * (5.0 * ss * ss + 2.5 * cs * cs)
    EB_6 = np.outer(a_sync7, a_sync7) * (0.5 * math.sin(4.0 * th_s) * 2.5)
    ce6_beta_deg = _sync_anchored(EE_6, BB_6, EB_6, dust_rank=1)
    ce6b_rm30_23ghz_deg = float(math.degrees(30.0 * ((2.99792458e8 / 23e9) ** 2)))

    # CE-W2-7: Exact analytic lognormal Gaussian scale-mixture integral + 4,000-MC
    def _analytic_ln_tail(s_val: float, thresh: float) -> float:
        if s_val == 0.0:
            return float(200.0 * stats.norm.sf(thresh))
        def _integrand(z: float) -> float:
            m = math.exp(s_val * z - s_val * s_val)
            return float(2.0 * stats.norm.sf(thresh / m) * stats.norm.pdf(z))
        val, _ = integrate.quad(_integrand, -12.0, 12.0, epsabs=1e-13, epsrel=1e-12)
        return 100.0 * val

    ce7_analytic = {}
    rng7 = np.random.default_rng(20260519)
    for s_v, s_k in ((0.0, "s_0.00"), (0.65, "s_0.65"), (0.80, "s_0.80")):
        p3 = _analytic_ln_tail(s_v, 3.0)
        p4 = _analytic_ln_tail(s_v, 4.0)
        z_e = rng7.standard_normal(4000)
        pull = np.exp(s_v * z_e - s_v * s_v) * rng7.standard_normal(4000)
        ce7_analytic[s_k] = {
            "analytic_gt3_pct": p3,
            "analytic_gt4_pct": p4,
            "mc4000_gt3_pct": float(100.0 * np.mean(np.abs(pull) > 3.0)),
        }

    # CE-W2-8: Native NSIDE=512 PySM2 Ring-FFT Spin-2 SHT (scipy.special.sph_harm_y check!) & LoLLiPoP C_ell Shell
    # Verify sph_harm_y availability & scalar check (never deprecated sph_harm!)
    _y00 = special.sph_harm_y(0, 0, 0.5, 0.5)
    assert abs(complex(_y00) - (1.0 / math.sqrt(4.0 * math.pi))) < 1e-14

    rings = _healpix_ring_geometry(512)
    th_rings = np.array([r[2] for r in rings], dtype=np.float64)
    Yp_c: Dict[Tuple[int, int], np.ndarray] = {}
    Ym_c: Dict[Tuple[int, int], np.ndarray] = {}
    for l in range(2, 31):
        for m in range(0, l + 1):
            Yp_c[(l, m)] = _spin2_Y_phi0(l, m, th_rings, +2)
            Ym_c[(l, m)] = _spin2_Y_phi0(l, m, th_rings, -2)

    with fits.open(DATA_ROOT / "dust_templates/pysm2_dust_q_ns512_353GHz.fits", memmap=False) as h:
        Q353 = np.asarray(h[1].data.field(0), dtype=np.float64).ravel()
    with fits.open(DATA_ROOT / "dust_templates/pysm2_dust_u_ns512_353GHz.fits", memmap=False) as h:
        U353 = np.asarray(h[1].data.field(0), dtype=np.float64).ravel()
    with fits.open(DATA_ROOT / "dust_templates/pysm2_dust_beta_ns512.fits", memmap=False) as h:
        beta_d = np.asarray(h[1].data.field(0), dtype=np.float64).ravel()
    with fits.open(DATA_ROOT / "dust_templates/pysm2_dust_temp_ns512.fits", memmap=False) as h:
        T_d = np.asarray(h[1].data.field(0), dtype=np.float64).ravel()
    with fits.open(DATA_ROOT / "planck_pr4/mask_PR4_Lollipop_ns512.fits", memmap=False) as h:
        mask_lol = np.asarray(h[1].data.field(0), dtype=np.float64).ravel()

    b_deg = np.empty(12 * 512 * 512, dtype=np.float64)
    for start, nphi, th, _ in rings:
        b_deg[start:start + nphi] = 90.0 - math.degrees(th)

    Cee_f, Cbb_f, _, Dee_f, Dbb_f, Deb_f = _exact_ring_spin2_pcl(Q353, U353, mask_lol, rings, 30, Yp_c, Ym_c)
    _, _, _, _, _, Deb_N = _exact_ring_spin2_pcl(Q353, U353, mask_lol * (b_deg > 10.0), rings, 30, Yp_c, Ym_c)
    _, _, _, _, _, Deb_S = _exact_ring_spin2_pcl(Q353, U353, mask_lol * (b_deg < -10.0), rings, 30, Yp_c, Ym_c)

    diffs_ns: List[float] = []
    ratios_ns: Dict[str, float] = {}
    for lm in range(10, 31):
        mN = float(np.mean(Deb_N[2:lm + 1]))
        mS = float(np.mean(Deb_S[2:lm + 1]))
        diffs_ns.append(mN - mS)
        if lm in (14, 15, 16, 30):
            ratios_ns[f"lmax_{lm}"] = mN / mS

    scale_143_rj = ((143.0 / 353.0) ** (beta_d + 1.0)) * np.expm1(H_OVER_KB_GHZ * 353.0 / T_d) / np.expm1(H_OVER_KB_GHZ * 143.0 / T_d)
    scale_143_cmb = scale_143_rj * rj_to_cmb(143.0)
    Cee_143, Cbb_143, _, Dee_143, Dbb_143, Deb_143 = _exact_ring_spin2_pcl(Q353 * scale_143_cmb, U353 * scale_143_cmb, mask_lol, rings, 30, Yp_c, Ym_c)
    psi_353_15 = 0.25 * math.degrees(math.atan2(2.0 * float(np.mean(Deb_f[2:16])), float(np.mean(Dee_f[2:16] - Dbb_f[2:16]))))
    psi_143_15 = 0.25 * math.degrees(math.atan2(2.0 * float(np.mean(Deb_143[2:16])), float(np.mean(Dee_143[2:16] - Dbb_143[2:16]))))
    drift_15 = psi_143_15 - psi_353_15

    # Propagate spatial-SED 5-deg shell into raw LoLLiPoP C_ell covariance
    lol_fid = np.loadtxt(DATA_ROOT / "planck_pr4/planck_2020/lollipop/fiducial_lolEB_planck2018_tensor_lensedCls.dat")
    with fits.open(DATA_ROOT / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits", memmap=False) as h:
        cov_lol = np.asarray(h[0].data, dtype=np.float64)
    cov_lol = 0.5 * (cov_lol + cov_lol.T)
    shell_inj: Dict[str, float] = {}
    for lo, hi in ((2, 15), (2, 30)):
        n_l = hi - lo + 1
        x_th = 2.0 * (lol_fid[:n_l, 1] - lol_fid[:n_l, 2])
        Cinv_b = linalg.inv(cov_lol[598:598 + n_l, 598:598 + n_l])
        c_diff_sp = Cee_143[lo:hi + 1] - Cbb_143[lo:hi + 1]
        for f_sh in (0.02, 0.05):
            c_eb_sp = f_sh * 0.5 * math.sin(20.0 * DEG2RAD) * c_diff_sp
            shell_inj[f"spatial_{int(f_sh * 100)}pct_ell_{lo}_{hi}_deg"] = float(math.degrees((x_th @ Cinv_b @ c_eb_sp) / (x_th @ Cinv_b @ x_th)))
    del Q353, U353, beta_d, T_d, mask_lol, b_deg, scale_143_rj, scale_143_cmb, Yp_c, Ym_c, cov_lol
    gc.collect()

    ce_all_8 = {
        "CE_W2_1_rank1_null": {"phi_deg": phi_ce1, "verified": abs(phi_ce1) < 1e-14},
        "CE_W2_2_uncorr2cloud_null": {"phi_deg": phi_ce2, "verified": abs(phi_ce2) < 1e-14},
        "CE_W2_3_canceling_K4": {
            "lambda": lam_c3,
            "Phi_143_217_353_deg": phi_c3_143_217_353,
            "Phi_100_217_353_deg": phi_c3_100_217_353,
            "Phi_100_143_217_deg": phi_c3_100_143_217,
            "Phi_100_143_353_deg": phi_c3_100_143_353,
            "K4_cycle_residual_deg": k4_resid_c3,
            "min_eig_H": min_eig_c3,
            "verified": (abs(lam_c3 - (-0.408787)) < 1e-4) and (abs(phi_c3_143_217_353) < 1e-12) and (abs(phi_c3_100_217_353 - (-0.006305)) < 1e-4) and (k4_resid_c3 < 1e-12),
        },
        "CE_W2_4_acoustic_spin2_leakage": {
            "leak_0p5pct_deg": ce4_0p5pct_deg,
            "leak_1p0pct_deg": ce4_1pct_deg,
            "verified": (abs(ce4_1pct_deg - 0.2865) < 0.01),
        },
        "CE_W2_5_continuous_25comp_dust": {
            "noisy_std_deg": ce5_std_deg,
            "verified": (ce5_std_deg > 1.5 and abs(ce5_std_deg - 2.027707) < 1e-5),
        },
        "CE_W2_6_chiral_sync_and_faraday": {
            "chiral_sync_beta_bias_deg": ce6_beta_deg,
            "faraday_RM30_23GHz_deg": ce6b_rm30_23ghz_deg,
            "verified": (abs(ce6_beta_deg - 0.30) < 0.01) and (abs(ce6b_rm30_23ghz_deg - 0.29203) < 0.01),
        },
        "CE_W2_7_analytic_lognormal_tails": {
            "tails": ce7_analytic,
            "verified": (abs(ce7_analytic["s_0.80"]["analytic_gt3_pct"] - 1.9270) < 0.005) and (ce7_analytic["s_0.80"]["mc4000_gt3_pct"] > 1.3),
        },
        "CE_W2_8_native_nside512_pysm2_and_shell": {
            "ratios_ns": ratios_ns,
            "diff_ns_min_uKRJ2": float(min(diffs_ns)),
            "diff_ns_max_uKRJ2": float(max(diffs_ns)),
            "spatial_mbb_drift_2_15_deg": float(drift_15),
            "shell_injections_deg": shell_inj,
            "ratio_sign_flip_lmax15_to_16": bool(ratios_ns["lmax_15"] > 0.0 and ratios_ns["lmax_16"] < 0.0),
            "verified": bool(
                (ratios_ns["lmax_15"] > 0.0 and ratios_ns["lmax_16"] < 0.0)
                and (abs(ratios_ns["lmax_15"] - 25.17284) < 0.01)
                and (abs(ratios_ns["lmax_16"] - (-26.76228)) < 0.01)
                and (abs(drift_15 - 0.620737) < 0.005)
                and (abs(shell_inj["spatial_2pct_ell_2_15_deg"] - 0.1046) < 0.005)
                and (abs(shell_inj["spatial_5pct_ell_2_15_deg"] - 0.2616) < 0.005)
            ),
        },
    }
    all_8_ce_verified = all(bool(ce_all_8[k]["verified"]) for k in ce_all_8)

    _, rss_peak = get_rss_mb()
    print(f"  [Block 5] Blocker#7 clean={no_pass_booleans}, CE-1B ana={ce1b_ana_snr:.6f}s / Wishart={ce1b_mc_snr:.6f}s, "
          f"CE-2E r0={r0_restore_2p0:.4f}, CE-W2-5={ce5_std_deg:.6f} deg, All 8/8 CE={all_8_ce_verified} "
          f"({time.perf_counter()-t0:.2f}s | Peak={rss_peak:.1f} MB)")
    return {
        "runtime_sec": time.perf_counter() - t0,
        "blocker_7_governance": {
            "no_hardcoded_pass_booleans": bool(no_pass_booleans),
            "register_all_10_ids_present": bool(register_complete),
        },
        "ce1b_exact_spec_independent": {
            "dust_amp_353_uK2": 3200.0,
            "n_bins": 23,
            "orientation": "H_ij = E[P_i^* P_j]",
            "noiseless_8x8_min_eig": float(min_eig_1b_8x8),
            "ell51_phi_deg": float(phis_1b_deg[0]),
            "max_abs_phi_deg": float(max(abs(x) for x in phis_1b_deg)),
            "analytic_snr_sigma": float(ce1b_ana_snr),
            "wishart_real8_snr_sigma": float(ce1b_mc_snr),
            "median_analytic_sigma_deg": float(np.median(sig_ana_deg_list)),
            "median_wishart_sigma_deg": float(np.median(sig_mc_deg_list)),
            "ell81_diagnostics_m1p15": ce1b_df,
            "ell81_zero_twist_decorr_pct": float(ce1b_d0["decorr_BB_pct"]),
            "ell81_twist_increment_pp": float(ce1b_df["decorr_BB_pct"] - ce1b_d0["decorr_BB_pct"]),
            "ell81_quadratic_ratio": float(quad_ratio_1b),
        },
        "ce2e_independent": {
            "avg_cos2_psi": float(c2_2e),
            "avg_sin2_psi": float(s2_2e),
            "avg_cos4_psi": float(c4_2e),
            "avg_sin4_psi": float(s4_2e),
            "psi_TB_deg": float(psi_tb_2e),
            "psi_EB_rigid_deg": float(psi_eb_rigid_2e),
            "rigid_E_over_B": float(eb_ratio_rigid_2e),
            "intrinsic_E_over_B_restoring_2p0": float(r0_restore_2p0),
        },
        "all_8_counterexamples": ce_all_8,
        "all_8_counterexamples_verified": bool(all_8_ce_verified),
    }


# =============================================================================
# BLOCK 6: PURE, STATELESS, ROW-SPECIFIC REPORT-TO-JSON & SCHEMA-STRICT AUDITOR
#          (ZERO Whole-File Substring Greps! ZERO Hardcoded Literals! ZERO Fallbacks!)
# =============================================================================
_NUM_RE = re.compile(r"[+-]?(?:\d+\.\d+|\d+)(?:[eE][+-]?\d+)?")


def _split_md_row(line: str) -> List[str]:
    """Splits a Markdown pipe table row while ignoring `|` inside inline `$...$` LaTeX."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells: List[str] = []
    buf: List[str] = []
    in_math = False
    for ch in s:
        if ch == "$":
            in_math = not in_math
            buf.append(ch)
        elif ch == "|" and not in_math:
            cells.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    cells.append("".join(buf).strip())
    return cells


def _parse_markdown_tables(md_text: str) -> List[Dict[str, Any]]:
    """Extracts every Markdown pipe table as {headers: [...], rows: [[cell, ...], ...]}."""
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
                    cells = _split_md_row(rln)
                    rows.append(cells)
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


def evaluate_wave4_governance_and_transcription(
    j2: Dict[str, Any],
    md2: str,
    j3: Dict[str, Any],
    md3: str,
    j4: Dict[str, Any],
    md4: str,
    raw_ref: Dict[str, Any],
    ce_w2_8_ratios: Dict[str, float],
) -> Dict[str, Any]:
    """
    Pure, stateless, schema-strict verification evaluator.
    Used identically on live Wave-4 artifacts AND on all 5 in-memory negative controls (NC-1..NC-5).
    Raises NO silent fallbacks; any missing key, table mismatch, CP mismatch, PSD violation,
    noiseless recovery error, raw-data disagreement, or sign-flip violation flips verdict -> FAIL.
    """
    mismatches: List[Dict[str, Any]] = []
    physics_failures: List[str] = []
    schema_errors: List[str] = []
    checked = [0]

    try:
        # =====================================================================
        # A. STRICT ROW-SPECIFIC AUDIT OF SEAT N1-2 REPORT vs JSON
        # =====================================================================
        t2 = _parse_markdown_tables(md2)

        # A1. Table S2-T1: Blocker #1 PSD Sky Audit (6 rows x 6 cols)
        tab_psd = _find_table(t2, "Non-PSD `3-freq 6×6` Bins")
        psd_j = req(j2, "blocker_1_psd_sky_audit")
        for m in ("H1", "H2", "H3"):
            for bk in ("beta_0.00deg", "beta_0.28deg"):
                row = _find_row(tab_psd, f"S2-PSD {m} {bk}", lambda r, m=m, bk=bk: (m in _clean_cell(r[0]) and bk in _clean_cell(r[0])))
                dj = req(psd_j, m, bk)
                n_b = int(req(dj, "n_bins"))
                np6 = int(req(dj, "non_psd_bins_3freq_6x6"))
                np12 = int(req(dj, "non_psd_bins_6map_12x12"))
                e_lat = float(req(dj, "min_eig_latent_4x4_all_48_bins"))
                e_fg6 = float(req(dj, "min_eig_fg_3freq_6x6_all_48_bins"))
                e_s6 = float(req(dj, "min_eig_sky_3freq_6x6_all_48_bins"))
                e_s12 = float(req(dj, "min_eig_sky_6map_12x12_all_48_bins"))
                # Physics gate: strictly PSD across all 48 bins!
                if np6 != 0 or np12 != 0 or e_lat < -1e-9 or e_fg6 < -1e-9 or e_s6 < -1e-9 or e_s12 < -1e-9:
                    physics_failures.append(f"Seat2 Blocker#1 PSD violation in {m}.{bk}: np6={np6}, np12={np12}, e_s6={e_s6}")
                # Row-specific numeric cell comparisons
                c1 = _extract_floats(row[1])
                c2 = _extract_floats(row[2])
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.np6", c1[0], np6, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.nb6", c1[1], n_b, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.np12", c2[0], np12, 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.lat", _extract_floats(row[3])[0], e_lat, 1e-16, 2e-3)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.fg6", _extract_floats(row[4])[0], e_fg6, 1e-16, 2e-3)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.s6", _extract_floats(row[5])[0], e_s6, 1e-16, 2e-3)
                _assert_close_cell(mismatches, checked, f"S2.PSD.{m}.{bk}.s12", _extract_floats(row[6])[0], e_s12, 1e-16, 2e-3)

        # A2. Table S2-T2: Blocker #2 18/18 Noiseless Recovery
        tab_rec = _find_table(t2, "Branch Flips")
        rec_j = req(j2, "blocker_2_noiseless_recovery_and_branch_domain")
        hp_rec = req(rec_j, "hillipop_prior_free")
        for m in ("H1", "H2", "H3"):
            for sky_lbl, sky_k in (("zero dust EB", "zero_dust_EB"), ("physical PSD dust EB", "physical_PSD_dust_EB")):
                for b_str in ("0.3", "5.0"):
                    dj = req(hp_rec, m, f"beta_{b_str}deg_{sky_k}")
                    row = _find_row(
                        tab_rec, f"S2-Rec {m} {sky_lbl} {b_str}",
                        lambda r, m=m, sky_lbl=sky_lbl, b_str=b_str: (
                            f"HiLLiPoP prior-free {m}" == _clean_cell(r[0])
                            and _clean_cell(r[1]) == sky_lbl
                            and _clean_cell(r[2]) == b_str
                        ),
                    )
                    b_inj = float(req(dj, "beta_inj_deg"))
                    b_rec = float(req(dj, "beta_rec_deg"))
                    a_err = float(req(dj, "abs_err_deg"))
                    al_err = float(req(dj, "max_alpha_err_deg"))
                    b_flip = bool(req(dj, "branch_flip"))
                    if b_flip or abs(b_rec - b_inj) > 1e-8 or a_err > 1e-8:
                        physics_failures.append(f"Seat2 Blocker#2 recovery failure {m}.{sky_k}.{b_str}: rec={b_rec}, err={a_err}, flip={b_flip}")
                    _assert_close_cell(mismatches, checked, f"S2.Rec.{m}.{sky_k}.{b_str}.rec", _extract_floats(row[3])[0], b_rec, 1e-8)
                    _assert_close_cell(mismatches, checked, f"S2.Rec.{m}.{sky_k}.{b_str}.err", _extract_floats(row[4])[0], a_err, 1e-16, 2e-2)
                    _assert_close_cell(mismatches, checked, f"S2.Rec.{m}.{sky_k}.{b_str}.aerr", _extract_floats(row[5])[0], al_err, 1e-16, 2e-2)
                    _assert_close_cell(mismatches, checked, f"S2.Rec.{m}.{sky_k}.{b_str}.flip", _extract_floats(row[6])[0], 1.0 if b_flip else 0.0, 1e-9)

        for b_str in ("0.3", "5.0"):
            dj = req(rec_j, "lollipop_2_30", f"beta_{b_str}deg")
            row = _find_row(tab_rec, f"S2-Rec LoLLiPoP {b_str}", lambda r, b_str=b_str: ("LoLLiPoP" in _clean_cell(r[0]) and _clean_cell(r[2]) == b_str))
            b_inj = float(req(dj, "beta_inj_deg"))
            b_rec = float(req(dj, "beta_rec_deg"))
            a_err = float(req(dj, "abs_err_deg"))
            if abs(b_rec - b_inj) > 1e-8 or a_err > 1e-8 or bool(req(dj, "branch_flip")):
                physics_failures.append(f"Seat2 Blocker#2 LoLLiPoP recovery failure {b_str}: rec={b_rec}")
            _assert_close_cell(mismatches, checked, f"S2.Rec.LoL.{b_str}.rec", _extract_floats(row[3])[0], b_rec, 1e-11)
            _assert_close_cell(mismatches, checked, f"S2.Rec.LoL.{b_str}.err", _extract_floats(row[4])[0], a_err, 1e-16, 2e-2)

        act_rec_j = req(j2, "blocker_1_3_5_conditional_coverage", "act_dr6_500MC", "act_noiseless_recovery")
        for est in ("act_eb_795", "act_joint_1590"):
            for b_str in ("0.3", "5.0"):
                dj = req(act_rec_j, est, f"beta_{b_str}deg")
                row = _find_row(tab_rec, f"S2-Rec {est} {b_str}", lambda r, est=est, b_str=b_str: (_clean_cell(r[0]) == est and _clean_cell(r[2]) == b_str))
                b_inj = float(req(dj, "beta_inj_deg"))
                b_rec = float(req(dj, "beta_rec_mean_deg"))
                a_err = float(req(dj, "max_abs_err_deg"))
                if abs(b_rec - b_inj) > 1e-8 or a_err > 1e-8 or (not bool(req(dj, "converged"))):
                    physics_failures.append(f"Seat2 Blocker#2 ACT recovery failure {est}.{b_str}: rec={b_rec}")
                _assert_close_cell(mismatches, checked, f"S2.Rec.{est}.{b_str}.rec", _extract_floats(row[3])[0], b_rec, 1e-11)
                _assert_close_cell(mismatches, checked, f"S2.Rec.{est}.{b_str}.err", _extract_floats(row[4])[0], a_err, 1e-16, 2e-2)

        # A3. Table S2-T3: HiLLiPoP Repaired-PSD Conditional Coverage (16 rows x 15 numbers = 240 row-specific cells!)
        tab_hp = _find_table(t2, "Godambe Rand Cond-PD")
        hp_mc = req(j2, "blocker_1_3_5_conditional_coverage", "hillipop_repaired_psd_500MC")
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
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.nonConv", c2[0], int(req(ev, "num_non_converged")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.bndHit", c2[1], int(req(ev, "num_boundary_hit")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.nonPD", c2[2], int(req(ev, "num_non_pd_Fdeb")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.bias", _extract_floats(row[3])[0], float(req(dj, "bias_interior_deg")), 1e-4)

                nv = req(dj, "naive_Fobs_uncond_500")
                c4 = _extract_floats(row[4])
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.naive95", c4[0], 100.0 * float(req(nv, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.naivek95", c4[1], int(req(nv, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.naiven", c4[2], int(req(nv, "n_denom")), 1e-9)

                grc = req(dj, "godambe_rand_cond_PD")
                c5 = _extract_floats(row[5])
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.cond68", c5[0], 100.0 * float(req(grc, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.cond95", c5[1], 100.0 * float(req(grc, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.condk95", c5[2], int(req(grc, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.condn", c5[3], int(req(grc, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.condcp_lo", c5[4], 100.0 * float(req(grc, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.condcp_hi", c5[5], 100.0 * float(req(grc, "cov95_cp95")[1]), 0.015)

                gru = req(dj, "godambe_rand_uncond_strict_500")
                c6 = _extract_floats(row[6])
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uncond68", c6[0], 100.0 * float(req(gru, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uncond95", c6[1], 100.0 * float(req(gru, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uncondk95", c6[2], int(req(gru, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uncondn", c6[3], int(req(gru, "n_denom")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uncondcp_lo", c6[4], 100.0 * float(req(gru, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.uncondcp_hi", c6[5], 100.0 * float(req(gru, "cov95_cp95")[1]), 0.015)

                c7 = _extract_floats(row[7])
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.pull_std", c7[0], float(req(grc, "pull_std")), 1e-3)
                _assert_close_cell(mismatches, checked, f"S2.HP.{cfg}.{b_key}.pull_mad", c7[1], float(req(grc, "pull_mad_sigma")), 1e-3)

                # Well-specified coverage physics guard (catches NC-2 even if MD were simultaneously corrupted!)
                if cfg in ("prior_H1_wellspec", "prior_H2_wellspec", "prior_H3_wellspec", "prior_free_H1_wellspec"):
                    c68_v = float(req(grc, "cov68"))
                    c95_v = float(req(grc, "cov95"))
                    if not (0.60 <= c68_v <= 0.78 and 0.90 <= c95_v <= 0.99):
                        physics_failures.append(f"Seat2 wellspec coverage out of bounds in {cfg}.{b_key}: cov68={c68_v}, cov95={c95_v}")

        # A4. Table S2-T4: Fixed-vs-Random Sandwich Contrast (4 rows)
        tab_fix = _find_table(t2, "Emp. $\\sigma$ vs Med. $\\hat{\\sigma}$")
        fix_mc = req(hp_mc, "prior_H2_fixed_alpha_ensemble")
        for b_key in ("beta_0.00deg", "beta_0.28deg"):
            for lbl, subk in (("Random-cal sandwich", "godambe_rand_uncond_strict_500"), ("Fixed-cal sandwich", "godambe_fixed_uncond_strict_500")):
                row = _find_row(tab_fix, f"S2-Fix {b_key} {lbl}", lambda r, b_key=b_key, lbl=lbl: (b_key in _clean_cell(r[0]) and lbl in _clean_cell(r[0])))
                dj = req(fix_mc, b_key)
                sb = req(dj, subk)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.bias", _extract_floats(row[1])[0], float(req(dj, "bias_interior_deg")), 1e-4)
                c3 = _extract_floats(row[3])
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cov68", c3[0], 100.0 * float(req(sb, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.k68", c3[1], int(req(sb, "k_cov68")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp68_lo", c3[3], 100.0 * float(req(sb, "cov68_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp68_hi", c3[4], 100.0 * float(req(sb, "cov68_cp95")[1]), 0.015)
                c4 = _extract_floats(row[4])
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cov95", c4[0], 100.0 * float(req(sb, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.k95", c4[1], int(req(sb, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp95_lo", c4[3], 100.0 * float(req(sb, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.cp95_hi", c4[4], 100.0 * float(req(sb, "cov95_cp95")[1]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.Fix.{b_key}.{subk}.pull", _extract_floats(row[5])[0], float(req(sb, "pull_std")), 1e-4)

        # A5. Table S2-T5: ACT DR6.02 Conditional Coverage (10 rows)
        tab_act = _find_table(t2, "ACT DR6 Estimator")
        act_mc = req(j2, "blocker_1_3_5_conditional_coverage", "act_dr6_500MC")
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
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.bias", _extract_floats(row[3])[0], float(req(dj, "bias_deg")), 1e-4)
                c5 = _extract_floats(row[5])
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cov68", c5[0], 100.0 * float(req(dj, "cov68")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.k68", c5[1], int(req(dj, "k_cov68")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp68_lo", c5[3], 100.0 * float(req(dj, "cov68_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp68_hi", c5[4], 100.0 * float(req(dj, "cov68_cp95")[1]), 0.015)
                c6 = _extract_floats(row[6])
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cov95", c6[0], 100.0 * float(req(dj, "cov95")), 0.06)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.k95", c6[1], int(req(dj, "k_cov95")), 1e-9)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp95_lo", c6[3], 100.0 * float(req(dj, "cov95_cp95")[0]), 0.015)
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.cp95_hi", c6[4], 100.0 * float(req(dj, "cov95_cp95")[1]), 0.015)
                pull_k = "pull_std_godambe" if k2 is None else "pull_std"
                _assert_close_cell(mismatches, checked, f"S2.ACT.{k1}.{k2}.{b_key}.pull", _extract_floats(row[7])[0], float(req(dj, pull_k)), 1e-3)

        # A6. Table S2-T6: ACT Calibration Ranges + Exact Cross-Check vs Independent Raw ACT!
        tab_cal = _find_table(t2, "ACT Joint `n=1590` Convention")
        cal_j = req(j2, "blocker_9_polish_act_calibration_ranges")
        for lbl, jk, raw_k in (
            ("Seat 2 $p_{\\rm eff}$-calibrated", "peff_calibrated_1000p5_3000p5", "peff_calibrated_1000p5_3000p5_aligned_seat2"),
            ("Raw uncalibrated", "raw_uncalibrated_peff_eq_1", "raw_uncalibrated_peff_eq_1_aligned_seat4"),
        ):
            row = _find_row(tab_cal, f"S2-ACTCal {lbl}", lambda r, lbl=lbl: (lbl in r[0]))
            dj = req(cal_j, jk)
            c2 = _extract_floats(row[2])
            b0_j = float(req(dj, "rho0_beta_deg"))
            s0_j = float(req(dj, "rho0_sigma_deg"))
            cr_j = float(req(dj, "naive_dBIC_zero_crossing_rho_inter"))
            b10_j = float(req(dj, "rho0p50_B10_tau0p30"))
            _assert_close_cell(mismatches, checked, f"S2.ACTCal.{jk}.b0", c2[0], b0_j, 1e-5)
            _assert_close_cell(mismatches, checked, f"S2.ACTCal.{jk}.s0", c2[1], s0_j, 1e-5)
            _assert_close_cell(mismatches, checked, f"S2.ACTCal.{jk}.cross", _extract_floats(row[3])[0], cr_j, 1e-5)
            _assert_close_cell(mismatches, checked, f"S2.ACTCal.{jk}.B10", _extract_floats(row[4])[0], b10_j, 1e-5)
            # Independent raw ACT cross-check (catches NC-1 even if BOTH JSON and MD were corrupted to 888!)
            raw_act = req(raw_ref, "act_conventions", raw_k)
            if abs(cr_j - float(req(raw_act, "naive_dBIC_zero_crossing_rho_inter"))) > 1e-4:
                physics_failures.append(f"Seat2 ACT BIC crossing {jk}={cr_j} disagrees with independent raw ACT {raw_act['naive_dBIC_zero_crossing_rho_inter']}")
            if abs(b10_j - float(req(raw_act, "rho0p50_B10_tau0p30"))) > 1e-3:
                physics_failures.append(f"Seat2 ACT B10 {jk}={b10_j} disagrees with independent raw ACT {raw_act['rho0p50_B10_tau0p30']}")

        # A7. Labeled Section 5.1 LoLLiPoP check (schema-strict req() catches NC-5!)
        lol_j = req(j2, "blocker_9_lollipop_wishart_diagnostic")
        lol_299 = req(lol_j, "ell_2_300_full_eb_block")
        T_lol_j = float(req(lol_299, "wishart_pivot_T"))
        T_lol_raw = float(req(raw_ref, "lollipop", "ell_2_300", "wishart_pivot_T"))
        if abs(T_lol_j - T_lol_raw) > 1e-4:
            physics_failures.append(f"Seat2 LoLLiPoP pivot T={T_lol_j} disagrees with raw {T_lol_raw}")
        m_lol_t = re.search(r"idealized Wishart pivot \$T=([+-]?\d+\.\d+)\$", md2)
        if not m_lol_t:
            raise KeyError("Could not parse LoLLiPoP Wishart pivot T in seat-2/wave4_closeout_report.md")
        _assert_close_cell(mismatches, checked, "S2.LoL.T", float(m_lol_t.group(1)), T_lol_j, 1e-5)

        # A8. Exact 246/246 Clopper-Pearson check directly on live j2 (catches NC-2!)
        cp_live = verify_all_clopper_pearson_in_j2(j2)
        if cp_live["n_cp_errors"] != 0 or cp_live["n_denominator_errors"] != 0:
            physics_failures.append(f"Seat2 Clopper-Pearson / denominator error: cp_err={cp_live['n_cp_errors']}, den_err={cp_live['n_denominator_errors']}")

        # =====================================================================
        # B. STRICT ROW-SPECIFIC AUDIT OF SEAT N1-3 REPORT vs JSON
        # =====================================================================
        t3 = _parse_markdown_tables(md3)

        # B1. Table S3-T2: 12-Row Out-of-Span Leakage Table (all 3 Wave-3 typos guarded!)
        tab_lk = _find_table(t3, "Contaminant $g(x)$")
        lk_j = req(j3, "module2_blocker4b_theorem2a_eskilt", "out_of_span_leakage_tests")
        for lk_key, dj in lk_j.items():
            lbl = str(req(dj, "label"))
            row = _find_row(tab_lk, f"S3-Leak {lk_key}", lambda r, lbl=lbl: (_clean_cell(r[0]) == _clean_cell(lbl)))
            v5_j = float(req(dj, "S5_delta_gamma_deg_per_unit_Dl"))
            v6_j = float(req(dj, "S6_with_x2_delta_gamma_deg_per_unit_Dl"))
            tol5 = max(1e-6, 5e-3 * abs(v5_j)) if abs(v5_j) < 1e-6 else 1e-5
            tol6 = max(1e-6, 5e-3 * abs(v6_j)) if abs(v6_j) < 1e-6 else 1e-5
            _assert_close_cell(mismatches, checked, f"S3.Leak.{lk_key}.S5", _extract_floats(row[1])[0], v5_j, tol5)
            _assert_close_cell(mismatches, checked, f"S3.Leak.{lk_key}.S6", _extract_floats(row[2])[0], v6_j, tol6)

        # B2. Table S3-T3: Eskilt 2023 Sensitivity Table
        tab_esk = _find_table(t3, "Protocol / Sensitivity Variant")
        m2_j = req(j3, "module2_blocker4b_theorem2a_eskilt")
        esk_rows = [
            ("Original Wave-2", "eskilt_original_S5_51_1490", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Broadband (unprojected", "eskilt_original_S5_51_1490", "gamma_bb_deg", "sigma_bb_deg", "z_bb"),
            ("Average theory in", "eskilt_cl_avg_theory", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Restrict bin centers to Wave-1", "eskilt_centers_200_1350_S5", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Strict bins entirely inside", "eskilt_strict_200_1350_S5", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Wave-1 basis", "eskilt_centers_200_1350_S4_wave1", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
            ("Extended", "eskilt_extended_S6_with_x2", "gamma_ac_deg", "sigma_ac_deg", "z_ac"),
        ]
        for pref, jk, gk, sk, zk in esk_rows:
            row = _find_row(tab_esk, f"S3-Esk {pref}", lambda r, pref=pref: (pref in _clean_cell(r[0])))
            dj = req(m2_j, jk)
            _assert_close_cell(mismatches, checked, f"S3.Esk.{jk}.{gk}", _extract_floats(row[1])[0], float(req(dj, gk)), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Esk.{jk}.{sk}", _extract_floats(row[2])[0], float(req(dj, sk)), 1e-5)
            _assert_close_cell(mismatches, checked, f"S3.Esk.{jk}.{zk}", _extract_floats(row[3])[0], float(req(dj, zk)), 2e-4)

        # B3. Table S3-T4: Real HiLLiPoP WL [850,1150) (4 rows)
        tab_wl = _find_table(t3, "Matched Common Weights")
        wl_real = req(j3, "module3_blocker6_hillipop_wilson_loop", "real_data_standardized")
        for tri in ("143A_143B_217A", "217A_217B_143A", "143A_143B_217B", "COADD_100_143_217"):
            row = _find_row(tab_wl, f"S3-WL {tri}", lambda r, tri=tri: (_clean_cell(r[0]) == tri))
            bm = [b for b in req(wl_real, "matched", tri, "bands") if req(b, "band") == "[850,1150)"][0]
            bp = [b for b in req(wl_real, "per_edge", tri, "bands") if req(b, "band") == "[850,1150)"][0]
            cm = _extract_floats(row[1])
            cp_c = _extract_floats(row[3])
            _assert_close_cell(mismatches, checked, f"S3.WL.{tri}.m_phi", cm[0], float(req(bm, "phi_spin2_deg")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.WL.{tri}.m_sig", cm[1], float(req(bm, "sigma_jk_spin2_deg")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.WL.{tri}.m_z", _extract_floats(row[2])[0], float(req(bm, "z_jk")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.WL.{tri}.p_phi", cp_c[0], float(req(bp, "phi_spin2_deg")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.WL.{tri}.p_sig", cp_c[1], float(req(bp, "sigma_jk_spin2_deg")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.WL.{tri}.p_z", _extract_floats(row[4])[0], float(req(bp, "z_jk")), 1e-3)

        # B4. Table S3-T5: Exact 36/72/126/252 Family Diagnostics (7 rows)
        tab_fam = _find_table(t3, "Enumerated Family (Exact Test Count)")
        wl_mc_j = req(j3, "module3_blocker6_hillipop_wilson_loop", "correlated_mc_calibration")
        fam_specs = [
            ("W1:", "Matched", "matched_common_weights", "W1_36_seat3_splitnull"),
            ("W1:", "Per-edge", "per_edge_weights_seat5", "W1_36_seat3_splitnull"),
            ("W2:", "Matched", "matched_common_weights", "W2_72_all12_splitnull"),
            ("W2:", "Per-edge", "per_edge_weights_seat5", "W2_72_all12_splitnull"),
            ("W3:", "Matched", "matched_common_weights", "W3_126_all21_triangles"),
            ("W3:", "Per-edge", "per_edge_weights_seat5", "W3_126_all21_triangles"),
            ("W4:", "Matched + Per-edge", None, "combined_252_both_weightings"),
        ]
        for pfx, wt, mk, fk in fam_specs:
            row = _find_row(tab_fam, f"S3-Fam {pfx} {wt}", lambda r, pfx=pfx, wt=wt: (_clean_cell(r[0]).startswith(pfx) and _clean_cell(r[1]) == wt))
            dj = req(wl_mc_j, fk) if mk is None else req(wl_mc_j, mk, fk)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.obs", _extract_floats(row[2])[0], float(req(dj, "obs_max_abs_z_jk")), 1e-3)
            c3 = _extract_floats(row[3])
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.k", c3[0], int(req(dj, "mc_exceed_count")), 1e-9)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.N", c3[1], int(req(dj, "mc_n_draws")), 1e-9)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.p", _extract_floats(row[4])[0], float(req(dj, "correlated_empirical_p_global")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.Fam.{pfx}.{wt}.Z", _extract_floats(row[5])[0], float(req(dj, "correlated_global_z_equiv")), 1e-2)

        # B5. Table S3-T7: Real HiLLiPoP 6-Pair Odd/Even Table (explicitly checks 143Ax143B fix!)
        tab_oe = _find_table(t3, "Dataset / Pair (REAL PUBLIC DATA)")
        oe_list = req(j3, "module5_blocker6_hillipop_odd_even", "real_data_reconciled", "pairs_6_table")
        for dj in oe_list:
            pname = str(req(dj, "pair"))
            row = _find_row(tab_oe, f"S3-OE {pname}", lambda r, pname=pname: (_clean_cell(r[0]) == pname))
            c1 = _extract_floats(row[1])
            c2 = _extract_floats(row[2])
            c3 = _extract_floats(row[3])
            c4 = _extract_floats(row[4])
            c5 = _extract_floats(row[5])
            c6 = _extract_floats(row[6])
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uev", c1[0], float(req(dj, "unfiltered_even24_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uev_s", c1[1], float(req(dj, "unfiltered_even24_sig_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uod", c2[0], float(req(dj, "unfiltered_odd35_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uod_s", c2[1], float(req(dj, "unfiltered_odd35_sig_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.uz", c3[0], float(req(dj, "unfiltered_z_nom")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.f5ev", c4[0], float(req(dj, "filt5_even24_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.f5od", c5[0], float(req(dj, "filt5_odd35_deg")), 1e-4)
            _assert_close_cell(mismatches, checked, f"S3.OE.{pname}.f5z", c6[0], float(req(dj, "filt5_z_nom")), 1e-3)

        # =====================================================================
        # C. STRICT ROW-SPECIFIC AUDIT OF SEAT N1-4 REPORT vs JSON
        # =====================================================================
        t4 = _parse_markdown_tables(md4)

        # C1. Table S4-T1: Standardized Orientation & CE-1B / CE-W2-3
        tab_s4_1 = _find_table(t4, "Standardized Observable (Synthetic)")
        w41 = req(j4, "W4_1_standardized_CE1B_CE2E")
        w41_o = req(w41, "orientation_standard")
        w41_w = req(w41, "CE_1B_WilsonLoop_Standardized_Real8FieldWishart")
        w42_3 = req(j4, "W4_2_standardized_CE_W2_3_and_CE_W2_7_analytic", "CE_W2_3_Standardized_K4")

        r_phi51 = _find_row(tab_s4_1, "S4-CE1B ell=51", lambda r: "ell=51" in r[0])
        _assert_close_cell(mismatches, checked, "S4.CE1B.phi51", _extract_floats(r_phi51[1])[0], float(req(w41_o, "signed_true_Phi_143_217_353_at_ell51_deg")), 1e-5)
        r_maxp = _find_row(tab_s4_1, "S4-CE1B max|Phi|", lambda r: "max|" in r[0])
        _assert_close_cell(mismatches, checked, "S4.CE1B.maxphi", _extract_floats(r_maxp[1])[0], float(req(w41_o, "max_abs_true_Phi_143_217_353_deg")), 1e-5)
        r_wsh = _find_row(tab_s4_1, "S4-CE1B Wishart SNR", lambda r: "Wishart SNR" in r[0])
        _assert_close_cell(mismatches, checked, "S4.CE1B.wishart_snr", _extract_floats(r_wsh[1])[0], float(req(w41_w, "stacked_SNR_real8_wishart")), 1e-5)
        r_ana = _find_row(tab_s4_1, "S4-CE1B analytic SNR", lambda r: "analytic first-order" in r[0])
        ana_snr_j4 = float(req(w41_w, "stacked_SNR_analytic_first_order"))
        _assert_close_cell(mismatches, checked, "S4.CE1B.ana_snr", _extract_floats(r_ana[1])[0], ana_snr_j4, 1e-5)
        # Cross-check against independent Block 5 analytic CE-1B SNR
        if abs(ana_snr_j4 - float(req(raw_ref, "ce1b_analytic_snr"))) > 1e-4:
            physics_failures.append(f"Seat4 CE-1B analytic SNR={ana_snr_j4} disagrees with independent {raw_ref['ce1b_analytic_snr']}")

        r_lam = _find_row(tab_s4_1, "S4-CEW2-3 lambda", lambda r: "X_{13}/X_{12}" in r[0])
        _assert_close_cell(mismatches, checked, "S4.CEW23.lambda", _extract_floats(r_lam[1])[0], float(req(w42_3, "lambda_X13_over_X12")), 1e-5)
        r_p3 = _find_row(tab_s4_1, "S4-CEW2-3 Phi", lambda r: ("CE-W2-3" in r[0] and "Phi_{143,217,353}" in r[0]))
        c_p3 = _extract_floats(r_p3[1])
        _assert_close_cell(mismatches, checked, "S4.CEW23.phi_null", c_p3[0], float(req(w42_3, "Phi_143_217_353_deg")), 1e-5)
        _assert_close_cell(mismatches, checked, "S4.CEW23.phi_nz", c_p3[1], float(req(w42_3, "Phi_100_217_353_deg")), 1e-5)

        # C2. Table S4-T2: Synthetic Physical Diagnostics (9 rows x 3 cols)
        tab_s4_2 = _find_table(t4, "Computed Diagnostic")
        d_1b = req(w41, "CE_1B_Synthetic_Diagnostics_ell81", "headline_diagnostics_at_m1p15deg")
        d_2c = req(w41, "CE_2E_Synthetic_Diagnostics_ell81", "code_approximation_diagnostics")
        d_2e = req(w41, "CE_2E_Synthetic_Diagnostics_ell81", "exact_rigid_mixture_diagnostics")
        diag_map = [
            ("E_over_B", "E_over_B", "E_over_B", "E_over_B"),
            ("r_TE", "r_TE", "r_TE", "r_TE"),
            ("r_TB", "r_TB", "r_TB", "r_TB"),
            ("psi_TB_deg", "psi_TB_deg", "psi_TB_deg", "psi_TB_deg"),
            ("psi_EB_353_deg", "psi_EB_353_deg", "psi_EB_deg", "psi_EB_deg"),
            ("R_BB_217_353", "R_BB_217_353", "R_BB_217_353", "R_BB_217_353"),
            ("R_EE_217_353", "R_EE_217_353", "R_EE_217_353", "R_EE_217_353"),
        ]
        for rkey, k1b, k2c, k2e in diag_map:
            row = _find_row(tab_s4_2, f"S4-Diag {rkey}", lambda r, rkey=rkey: (rkey in _clean_cell(r[0])))
            _assert_close_cell(mismatches, checked, f"S4.Diag.{rkey}.CE1B", _extract_floats(row[1])[0], float(req(d_1b, k1b)), 1e-4)
            _assert_close_cell(mismatches, checked, f"S4.Diag.{rkey}.CE2Ec", _extract_floats(row[2])[0], float(req(d_2c, k2c)), 1e-4)
            _assert_close_cell(mismatches, checked, f"S4.Diag.{rkey}.CE2Er", _extract_floats(row[3])[0], float(req(d_2e, k2e)), 1e-4)

        # C3. Table S4-T3: Lognormal Analytic Tail (3 rows)
        tab_s4_3 = _find_table(t4, "Scale Parameter")
        ln_j = req(j4, "W4_2_standardized_CE_W2_3_and_CE_W2_7_analytic", "CE_W2_7_Exact_Analytic_vs_MC", "analytic_unit_variance_lognormal_scale_mixture")
        for s_lbl, sk in (("0.00", "s_0.00"), ("0.65", "s_0.65"), ("0.80", "s_0.80")):
            row = _find_row(tab_s4_3, f"S4-LN {s_lbl}", lambda r, s_lbl=s_lbl: (_clean_cell(r[0]) == s_lbl))
            dj = req(ln_j, sk)
            _assert_close_cell(mismatches, checked, f"S4.LN.{sk}.p3", _extract_floats(row[1])[0], float(req(dj, "exact_analytic_gt3sigma_pct")), 1e-3)
            _assert_close_cell(mismatches, checked, f"S4.LN.{sk}.rat", _extract_floats(row[2])[0], float(req(dj, "ratio_gt3sigma_to_gaussian")), 2e-3)
            _assert_close_cell(mismatches, checked, f"S4.LN.{sk}.p4", _extract_floats(row[3])[0], float(req(dj, "exact_analytic_gt4sigma_pct")), 1e-3)

        # C4. CE-W2-8 Sign-Flip Gate (catches NC-3 immediately!)
        r15 = float(req(ce_w2_8_ratios, "lmax_15"))
        r16 = float(req(ce_w2_8_ratios, "lmax_16"))
        if not (r15 > 0.0 and r16 < 0.0):
            physics_failures.append(f"CE-W2-8 sign-flip violation: lmax_15={r15}, lmax_16={r16} (must flip + to -)")

        # C5. Section 6 Real-Data Continuity check in Seat 4
        cont_j = req(j4, "W4_4_real_data_continuity_from_wave3")
        _ = float(req(cont_j, "ACT_raw_peff1_BIC_crossing"))
        _ = float(req(cont_j, "ACT_raw_peff1_B10_0p30_rho0p50"))
        _ = float(req(cont_j, "PySM2_spatial_drift_2_15"))

    except KeyError as exc:
        schema_errors.append(str(exc))

    verdict = (len(mismatches) == 0) and (len(physics_failures) == 0) and (len(schema_errors) == 0)
    return {
        "verdict": "PASS" if verdict else "FAIL",
        "passed": bool(verdict),
        "n_row_specific_cells_verified": int(checked[0]),
        "n_transcription_mismatches": len(mismatches),
        "n_physics_failures": len(physics_failures),
        "n_schema_errors": len(schema_errors),
        "mismatches": mismatches[:15],
        "physics_failures": physics_failures[:15],
        "schema_errors": schema_errors[:15],
    }


# =============================================================================
# BLOCK 7: MANDATORY 5-POISON IN-MEMORY NEGATIVE-CONTROL SUITE (NC-1 .. NC-5)
# =============================================================================
def run_block7_five_poison_negative_controls(
    j2: Dict[str, Any],
    md2: str,
    j3: Dict[str, Any],
    md3: str,
    j4: Dict[str, Any],
    md4: str,
    raw_ref: Dict[str, Any],
    ce_w2_8_ratios: Dict[str, float],
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("[Block 7] Executing Mandatory 5-Poison In-Memory Negative-Control Suite (NC-1 .. NC-5, Zero Disk Writes)...")

    controls: Dict[str, Any] = {}

    # NC-1: Corrupt ACT naive-BIC crossing to 888 (test BOTH JSON-only AND synchronized JSON+MD!)
    j2_nc1 = copy.deepcopy(j2)
    j2_nc1["blocker_9_polish_act_calibration_ranges"]["peff_calibrated_1000p5_3000p5"]["naive_dBIC_zero_crossing_rho_inter"] = 888.0
    r_nc1_json = evaluate_wave4_governance_and_transcription(j2_nc1, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)
    md2_nc1_sync = md2.replace("`0.138740`", "`888.000000`")
    r_nc1_sync = evaluate_wave4_governance_and_transcription(j2_nc1, md2_nc1_sync, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)
    nc1_caught = (r_nc1_json["verdict"] == "FAIL") and (r_nc1_sync["verdict"] == "FAIL")
    controls["NC_1_ACT_BIC_crossing_888"] = {
        "poison_description": "Corrupt ACT calibrated naive-BIC crossing to 888.0 (tested both JSON-only and synchronized JSON+MD)",
        "json_only_verdict": r_nc1_json["verdict"],
        "sync_json_md_verdict": r_nc1_sync["verdict"],
        "json_only_mismatches": r_nc1_json["n_transcription_mismatches"],
        "sync_physics_failures": r_nc1_sync["physics_failures"],
        "caught_strict_FAIL": bool(nc1_caught),
    }

    # NC-2: Corrupt Prior H1 beta=0.00deg nominal 68% coverage to 0.0% & 95% to 93.0% (Codex §5.3 exact poison!)
    j2_nc2 = copy.deepcopy(j2)
    blk_h1 = j2_nc2["blocker_1_3_5_conditional_coverage"]["hillipop_repaired_psd_500MC"]["prior_H1_wellspec"]["beta_0.00deg"]["godambe_rand_cond_PD"]
    blk_h1["cov68"] = 0.0
    blk_h1["k_cov68"] = 0
    blk_h1["cov95"] = 0.930
    blk_h1["k_cov95"] = 465
    r_nc2 = evaluate_wave4_governance_and_transcription(j2_nc2, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)
    nc2_caught = (r_nc2["verdict"] == "FAIL")
    controls["NC_2_Prior_H1_cov68_0pct_cov95_93pct"] = {
        "poison_description": "Corrupt Prior H1 (0 deg) nominal 68% coverage to 0.0% and 95% coverage to 93.0%",
        "verdict": r_nc2["verdict"],
        "n_transcription_mismatches": r_nc2["n_transcription_mismatches"],
        "n_physics_failures": r_nc2["n_physics_failures"],
        "caught_strict_FAIL": bool(nc2_caught),
    }

    # NC-3: Corrupt CE-W2-8 upper-cut ratio to violate sign flip (lmax_16: -26.76 -> +18.50)
    ratios_nc3 = copy.deepcopy(ce_w2_8_ratios)
    ratios_nc3["lmax_16"] = +18.50000
    r_nc3 = evaluate_wave4_governance_and_transcription(j2, md2, j3, md3, j4, md4, raw_ref, ratios_nc3)
    nc3_caught = (r_nc3["verdict"] == "FAIL")
    controls["NC_3_CE_W2_8_sign_flip_violated"] = {
        "poison_description": "Corrupt CE-W2-8 lmax=16 N/S ratio from -26.76228 to +18.50000 (breaking sign flip)",
        "verdict": r_nc3["verdict"],
        "physics_failures": r_nc3["physics_failures"],
        "caught_strict_FAIL": bool(nc3_caught),
    }

    # NC-4: Corrupt H2 noiseless sky min_eig to -0.01 (NC-4a) AND H1 5.0 deg recovery to 40.0 deg (NC-4b)
    j2_nc4a = copy.deepcopy(j2)
    j2_nc4a["blocker_1_psd_sky_audit"]["H2"]["beta_0.00deg"]["min_eig_sky_3freq_6x6_all_48_bins"] = -0.01
    r_nc4a = evaluate_wave4_governance_and_transcription(j2_nc4a, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)

    j2_nc4b = copy.deepcopy(j2)
    j2_nc4b["blocker_2_noiseless_recovery_and_branch_domain"]["hillipop_prior_free"]["H1"]["beta_5.0deg_zero_dust_EB"]["beta_rec_deg"] = 40.0
    r_nc4b = evaluate_wave4_governance_and_transcription(j2_nc4b, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)
    nc4_caught = (r_nc4a["verdict"] == "FAIL") and (r_nc4b["verdict"] == "FAIL")
    controls["NC_4_PSD_min_eig_m0p01_and_5deg_to_40deg"] = {
        "poison_description": "Subtest 4a: H2 noiseless sky min_eig = -0.01; Subtest 4b: H1 5.0 deg recovery = 40.0 deg",
        "subtest_4a_verdict": r_nc4a["verdict"],
        "subtest_4b_verdict": r_nc4b["verdict"],
        "subtest_4a_physics_failures": r_nc4a["physics_failures"],
        "subtest_4b_physics_failures": r_nc4b["physics_failures"],
        "caught_strict_FAIL": bool(nc4_caught),
    }

    # NC-5: Delete required JSON schema keys (testing zero silent fallbacks in both Seat 2 & Seat 4!)
    j2_nc5 = copy.deepcopy(j2)
    del j2_nc5["blocker_9_lollipop_wishart_diagnostic"]["ell_2_300_full_eb_block"]["wishart_pivot_T"]
    r_nc5_s2 = evaluate_wave4_governance_and_transcription(j2_nc5, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)

    j4_nc5 = copy.deepcopy(j4)
    del j4_nc5["W4_1_standardized_CE1B_CE2E"]["CE_1B_WilsonLoop_Standardized_Real8FieldWishart"]["stacked_SNR_analytic_first_order"]
    r_nc5_s4 = evaluate_wave4_governance_and_transcription(j2, md2, j3, md3, j4_nc5, md4, raw_ref, ce_w2_8_ratios)
    nc5_caught = (r_nc5_s2["verdict"] == "FAIL") and (r_nc5_s4["verdict"] == "FAIL") and (r_nc5_s2["n_schema_errors"] > 0) and (r_nc5_s4["n_schema_errors"] > 0)
    controls["NC_5_delete_required_JSON_schema_key"] = {
        "poison_description": "Delete required JSON keys (Seat 2 wishart_pivot_T and Seat 4 stacked_SNR_analytic_first_order)",
        "seat2_del_verdict": r_nc5_s2["verdict"],
        "seat2_schema_errors": r_nc5_s2["schema_errors"],
        "seat4_del_verdict": r_nc5_s4["verdict"],
        "seat4_schema_errors": r_nc5_s4["schema_errors"],
        "caught_strict_FAIL": bool(nc5_caught),
    }

    n_caught = sum(1 for v in controls.values() if v["caught_strict_FAIL"])
    print(f"  [Block 7] Negative Controls Caught: {n_caught}/5 ({time.perf_counter()-t0:.2f}s)")
    return {
        "runtime_sec": time.perf_counter() - t0,
        "n_controls": 5,
        "n_caught": int(n_caught),
        "all_5_caught": bool(n_caught == 5),
        "controls": controls,
    }


# =============================================================================
# BLOCK 8: BANNED HYPE / RETIRED CLAIM SCAN & PROGRAMMATIC ZERO-DRIFT REPORT
# =============================================================================
def scan_hype_and_retired(report_map: Dict[str, str]) -> Dict[str, Any]:
    hype_hits: Dict[str, List[str]] = {}
    retired_hits: Dict[str, List[str]] = {}
    for name, txt in report_map.items():
        low = txt.lower()
        hh = [w for w in BANNED_HYPE_TERMS if w in low]
        if hh:
            hype_hits[name] = hh
        rh = []
        if "passes_planck2018xi_bounds" in low:
            rh.append("passes_Planck2018XI_bounds")
        if "remazeilles" in low and "1809.06446" in low:
            rh.append("Remazeilles_1809.06446_misattribution")
        if "k_hartlap = 1.17" in low or "k_hartlap=1.17" in low:
            rh.append("k_Hartlap=1.17_on_ACT")
        if rh:
            retired_hits[name] = rh
    return {
        "n_hype_hits": sum(len(v) for v in hype_hits.values()),
        "n_retired_hits": sum(len(v) for v in retired_hits.values()),
        "hype_hits": hype_hits,
        "retired_hits": retired_hits,
    }


def render_wave4_report_markdown(res: Dict[str, Any]) -> str:
    """Renders seat-5/wave4_verification_report.md 100% programmatically from JSON (zero manual transcription!)."""
    b1 = res["block1_data_acl_frozen"]
    b2 = res["block2_zero_npz_hillipop_p14"]
    b3 = res["block3_seat2_act_lollipop"]
    b4 = res["block4_seat3_independent"]
    b5 = res["block5_seat4_all8_ce"]
    b6 = res["block6_row_specific_audit"]
    b7 = res["block7_negative_controls"]
    b8 = res["block8_hype_and_retired_scan"]
    gates = res["strict_binary_gates"]
    env = b1["environment"]

    L: List[str] = []
    L.append("# Seat N1-5 (Independent Numerical Verifier) — Wave 4 Clean-Room Verification Report")
    L.append("## Closing Codex Round 2 Blocker #8 (`§4.4, §4.7, §5.1–§5.4, §6 #8, §7`)")
    L.append("")
    L.append(f"- **Overall Strict Binary Verdict:** **`{res['overall_verdict']}`** (`{res['gates_passed']}/{res['gates_total']}` Strict Binary Gates Passed)")
    L.append(f"- **UTC Timestamp:** `{res['utc_timestamp']}` | **Total Runtime:** `{res['total_runtime_sec']:.2f} s` | **Peak RSS:** `{res['peak_rss_mb']:.1f} MB` (`< 2,048 MB` cap)")
    L.append(f"- **Hardware & Thread Caps:** CPU-only, ZERO GPU (`OMP={env['threads_env']['OMP_NUM_THREADS']}, MKL={env['threads_env']['MKL_NUM_THREADS']}, OPENBLAS={env['threads_env']['OPENBLAS_NUM_THREADS']}, NUMEXPR={env['threads_env']['NUMEXPR_NUM_THREADS']}`)")
    L.append(f"- **Environment Versions:** Python `{env['python_version']}`, NumPy `{env['numpy_version']}`, SciPy `{env['scipy_version']}` (`scipy.special.sph_harm_y` only), Astropy `{env['astropy_version']}`, OS `{env['platform']}`")
    L.append(f"- **Zero-Drift Generation:** Rendered **100% programmatically** from `seat-5/wave4_verification_results.json` (strict RFC-8259, `allow_nan=False`) followed by automated self-audit (`0` drift, `0` hype hits).")
    L.append(f"- **Archive Immutability:** All `{b1['frozen_seat5_wave1_to_wave3_count']}/{b1['frozen_seat5_wave1_to_wave3_count']}` frozen Wave 1–3 files in `seat-5/` verified byte-for-byte untouched (`{b1['frozen_seat5_all_intact']}`).")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 1. Strict Binary Gate Summary (`10 / 10` Target — Zero Partial Credit)")
    L.append("")
    L.append("| Gate ID | Requirement Verified | Key Quantitative Evidence | Verdict |")
    L.append("| :--- | :--- | :--- | :---: |")
    for gk, gv in gates.items():
        L.append(f"| `{gk}` | {gv['description']} | {gv['evidence']} | **`{'PASS' if gv['pass'] else 'FAIL'}`** |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 2. Block 1 (`P1.8`, `§5.1`, `§7`) — Raw Data Integrity (`GiB`), Windows ACLs & Full 64-Hex SHA-256 Registry")
    L.append("")
    L.append(f"- **Manifest Payload:** `data/manifest.json` (`schema_version = {b1['manifest_schema_version']}`, SHA-256 `{b1['manifest_sha256']}`)")
    L.append(f"- **Complete Binary Verification:** **`{b1['files_sha256_matched']}/{b1['files_in_manifest']}`** files SHA-256 matched, **`{b1['permission_errors_count']}`** `PermissionError`, **`{b1['sha256_mismatches_count']}`** hash mismatches, **`{b1['byte_mismatches_count']}`** byte mismatches.")
    L.append(f"- **Exact Payload Size (Binary `GiB`):** **`{b1['total_gib']:.4f} GiB`** (`{b1['total_bytes']:,} B`), stale `~0.19%` note absent = `{b1['stale_0p19pct_note_removed']}`, all `icacls` `BUILTIN\\Users` & `Everyone` read ACL checks = `{b1['all_icacls_readable_users_everyone']}`.")
    L.append("")
    L.append("### 2.1 Full 64-Hex SHA-256 Registry of Verified Upstream Artifacts (`0` Truncated Digests)")
    L.append("")
    L.append("| Artifact Path | Size [Bytes] | Full 64-Hex SHA-256 |")
    L.append("| :--- | :---: | :--- |")
    for rel, info in b1["upstream_sha256_registry"].items():
        L.append(f"| `{rel}` | `{info['bytes']}` | `{info['sha256']}` |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 3. Block 2 (`§4.4`, `§5.4 G10`) — ZERO-NPZ Raw-FITS `48 × 60 × 60` Covariance Rebuild & 80-Matrix `P1.4` Audit")
    L.append("")
    L.append(f"- **Cached NPZ Input Used:** **`{b2['cached_npz_used_as_input']}`** — ALL `{b2['n_common_spec_arrays_rebuilt']}` arrays (including `obs_batch (48,60)`, `cov_cal_batch (48,60,60)`, `c_mc_cal = {b2['c_mc_cal_rebuilt_from_raw_fits']:.12f}`, MBB SEDs, `P_prior_hfi`) were rebuilt 100% directly from all `{b2['n_raw_hillipop_fits_ingested']}` raw HiLLiPoP FITS files and raw Planck PR3 theory.")
    L.append(f"- **End-Only Oracle Comparison vs `wave3_common_spec_arrays.npz`:** max relative Frobenius across all 15 arrays = **`{b2['max_array_rel_frob_vs_npz_oracle']:.3e}`** (`cov_cal_batch` rel Frobenius = **`{b2['cov_cal_batch_rel_frob_vs_npz']:.3e}`**, max abs = `{b2['cov_cal_batch_max_abs_vs_npz']:.3e}`; `obs_batch` max abs = `{b2['obs_batch_max_abs_vs_npz']:.3e}`).")
    L.append(f"- **80 Intermediate Matrices (`10` matrices × `8` fits) on Raw-Rebuilt Arrays:** max rel diff at frozen $\\theta$ = **`{b2['max_80_matrix_rel_diff_frozen']:.3e}`**, under fresh bounded independent re-optimization = **`{b2['max_80_matrix_rel_diff_independent_reopt']:.3e}`** (max $\\Delta\\chi^2$ = `{b2['max_reopt_chi2_abs_diff']:.3e}`, nested monotonicity violations = **`{b2['nested_monotonicity_violations']}`**).")
    L.append("")
    L.append("| Regime & Model | Raw-Rebuilt $\\chi^2$ | $\\hat{\\beta}$ [deg] | $\\sigma(F_{\\rm obs}^{-1})$ | $\\sigma(F_{\\rm deb}^{-1})$ | $\\sigma_{\\rm sand}^{\\rm rand}$ | Ratio Seat 2 ($/F_{\\rm deb}^{-1}$) | Ratio Seat 5 ($/F_{\\rm obs}^{-1}$) | Max 10-Mat Frozen Rel |")
    L.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for reg_lbl, reg_k in (("Prior", "official_HFI_0p31deg_rho0p31_prior"), ("Prior-Free", "prior_free")):
        for m in ("H0", "H1", "H2", "H3"):
            d = b2["per_fit_reconciliation"][reg_k][m]
            if m == "H0":
                L.append(f"| `{reg_lbl} H0` | `{d['chi2_reopt']:.4f}` | `0` | — | — | — | — | — | `{d['max_mat_rel_frozen']:.3e}` |")
            else:
                L.append(f"| `{reg_lbl} {m}` | `{d['chi2_reopt']:.4f}` | `{d['beta_deg']:+.4f}` | `{d['sigma_obs_deg']:.4f}` | `{d['sigma_deb_deg']:.4f}` | `{d['sigma_sand_rand_deg']:.4f}` | `{d['ratio_sand_over_deb_seat2']:.3f}x` | `{d['ratio_sand_over_obs_seat5']:.3f}x` | `{d['max_mat_rel_frozen']:.3e}` |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 4. Block 3 — Independent Verification of Seat N1-2 (`#1, #2, #3, #4a, #5, #9`) & Raw ACT / LoLLiPoP")
    L.append("")
    b3_psd = b3["blocker_1_psd_independent"]
    b3_rec = b3["blocker_2_noiseless_recovery_18"]
    b3_t32 = b3["blocker_4a_thm32_counterexample"]
    b3_cp = b3["blockers_3_5_clopper_pearson_audit"]
    b3_act = b3["blocker_9_act_dual_range_reconciliation"]
    b3_lol = b3["blocker_9_lollipop_raw_independent"]
    L.append(f"- **Blocker #1 (PSD Noiseless Skies):** Independently verified **`0/48`** non-PSD bins across all 6 `(H1, H2, H3) × (0.00°, 0.28°)` configurations (`all_zero = {b3_psd['all_6_cases_zero_non_psd_bins']}`, max eigenvalue diff vs Seat 2 JSON = `{b3_psd['max_min_eig_diff_vs_seat2_json']:.3e}`).")
    L.append(f"- **Blocker #2 (`18/18` Noiseless Finite-Angle Recovery on `[-22°, +22°]`):** `{b3_rec['n_tests']}/18` converged with **`{b3_rec['branch_flips_total']}` branch flips** and **`max |err| = {b3_rec['max_abs_err_deg']:.3e} deg`** (exact $\\beta \\mapsto 45^\\circ - \\beta$ $\\chi^2$ invariance diff = `{b3_rec['beta_to_45_minus_beta_chi2_invariance_diff']:.3e}`).")
    L.append(f"- **Blocker #4a (Theorem 3.2 Codex 3-Bin `F=1` Counterexample):** Analytic `det = {b3_t32['analytic_3x3_det']:.1f}`, full Fisher rank = **`{b3_t32['full_fisher_rank']}/6`** (symmetric-only rank = `{b3_t32['sym_only_fisher_rank']}/6`, `min_eig = {b3_t32['full_fisher_min_eig']:.6f}`).")
    L.append(f"- **Blockers #3 & #5 (`246/246` Exact Clopper–Pearson 95% CIs):** Independently verified **`{b3_cp['n_intervals_checked']}`** intervals via `scipy.stats.beta.ppf` across all HiLLiPoP (`k/500` unconditional AND `k/n_pd` conditional), ACT, and LoLLiPoP rows: **`{b3_cp['n_cp_errors']}` CP errors**, **`{b3_cp['n_denominator_errors']}` denominator errors**, max CP abs diff = **`{b3_cp['max_cp_abs_diff']:.3e}`**.")
    L.append(f"- **Blocker #9 (Raw LoLLiPoP):** Full `897×897` rank = **`{b3_lol['full_897x897_rank']}`**, `299×299` EB rank = **`{b3_lol['eb_299x299_rank']}`** (`min_eig = {b3_lol['eb_299x299_min_eig']:.6e}`); `[2, 300]` `gamma = {b3_lol['ell_2_300']['gamma_deg']:+.6f}° ± {b3_lol['ell_2_300']['sigma_raw_deg']:.6f}°` (`Z = {b3_lol['ell_2_300']['z_naive']:.3f}`, `Q_min = {b3_lol['ell_2_300']['Q_min']:.4f}`, Wishart pivot **`T = {b3_lol['ell_2_300']['wishart_pivot_T']:.6f}`**, `df = {b3_lol['ell_2_300']['wishart_pivot_df']}`, `p = {b3_lol['ell_2_300']['wishart_pivot_p']:.6f}`); `[2, 30]` linear `{b3_lol['ell_2_30']['linear_gamma_deg']:+.6f}° ± {b3_lol['ell_2_30']['linear_sigma_deg']:.6f}°`, finite-angle raw `{b3_lol['ell_2_30']['finite_angle_raw_gamma_deg']:+.6f}° ± {b3_lol['ell_2_30']['finite_angle_raw_sigma_deg']:.6f}°` (HDS `± {b3_lol['ell_2_30']['finite_angle_hds_sigma_deg']:.6f}°`).")
    L.append("")
    L.append("### 4.1 Raw ACT DR6.02 (`n = 1590`) Dual-Range EE Calibration Reconciliation & Sensitivity Row")
    L.append("")
    L.append("| ACT Calibration Convention | EE $\\ell$-Range | $\\hat{\\beta}(\\rho=0) \\pm \\sigma$ [deg] | Naive $\\Delta\\text{BIC}=0$ Crossing $\\rho_{\\rm inter}$ | $B_{10}(\\tau=0.30^\\circ, \\rho=0.50)$ |")
    L.append("| :--- | :---: | :---: | :---: | :---: |")
    for lbl, rng_s, ck in (
        ("Aligned Seat 2 & Seat 5 ($p_{\\rm eff}$-cal)", "`[1000.5, 3000.5]`", "peff_calibrated_1000p5_3000p5_aligned_seat2"),
        ("Raw Uncalibrated ($p_{\\rm eff} \\equiv 1$, Seat 4)", "none", "raw_uncalibrated_peff_eq_1_aligned_seat4"),
        ("Sensitivity Row (Wave-3 Seat 5 Table-1 EE)", "`[lmin_i, 4000.5]`", "sensitivity_table1_ee_to_4000p5_wave3_seat5"),
    ):
        c = b3_act[ck]
        L.append(f"| {lbl} | {rng_s} | `{c['rho0_beta_deg']:+.6f} ± {c['rho0_sigma_deg']:.6f}` | `{c['naive_dBIC_zero_crossing_rho_inter']:.6f}` | `{c['rho0p50_B10_tau0p30']:.6f}` |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 5. Block 4 — Independent Verification of Seat N1-3 (`#4b, #6, §5.2, §7`)")
    L.append("")
    t1 = b4["thm1_codex_r2_necessity_ce"]
    t2a = b4["thm2a_eskilt_independent"]
    wlr = b4["hillipop_wl_standardized_raw"]
    oer = b4["hillipop_odd_even_raw"]
    L.append(f"- **Theorem 1 Codex R2 Necessity CE (`{t1['n_angles']}` angles):** `max |W_123 - 1/4| = {t1['max_abs_W_minus_quarter']:.3e}`, `max |Phi^(2)| = {t1['max_abs_phi_deg']:.3e} deg`, `min_eig(H) = {t1['min_eig_H']:.6f}` (`1A` at `0.28°` = `{t1['test_1A_phi_0p28deg']:+.7f}°`, `1D` = `{t1['test_1D_phi_deg']:.1f}°`).")
    L.append(f"- **Theorem 2A (`S_5 = {{1, x^-0.42, x^-1, x, x^-0.42 ln x}}`) on Raw Eskilt 2023:** **`{t2a['S5_gamma_ac_deg']:+.6f}° ± {t2a['S5_sigma_ac_deg']:.6f}°`** (**`{t2a['S5_z_ac']:+.5f}σ`**, `chi2 = {t2a['S5_chi2_ac']:.4f}/66`); `[200, 1350]` centers = `{t2a['centers_200_1350_gamma_deg']:+.6f}°` (`{t2a['centers_200_1350_z_ac']:+.5f}σ`); `g_null` augmented rank = **`{t2a['g_null_augmented_rank']}`** with `|w^T g_null| = {abs(t2a['g_null_response_rad']):.3e} rad`; ALL 12 leakages match Seat 3 JSON to **`{t2a['max_12_leakage_abs_diff_vs_j3']:.3e}`** (specifically fixing Wave-3 typos: `x^-2 = {t2a['leakage_12_table']['out_of_span_x_m2']['S5_deg']:+.6f}°`, `x^3 = {t2a['leakage_12_table']['out_of_span_x3']['S5_deg']:+.6f}°`, `ln^2(x) = {t2a['leakage_12_table']['out_of_span_ln2x']['S5_deg']:+.6f}°`, `x^2 = {t2a['leakage_12_table']['out_of_span_x2_codex']['S5_deg']:+.6f}°`).")
    L.append(f"- **Raw Standardized HiLLiPoP Wilson Loops (`[850, 1150)`):** `143A_143B_217A` matched = **`{wlr['143A_143B_217A_matched']['phi_deg']:+.4f}° ± {wlr['143A_143B_217A_matched']['sigma_jk_deg']:.4f}°` (`{wlr['143A_143B_217A_matched']['z_jk']:+.4f}σ`)**, per-edge = `{wlr['143A_143B_217A_peredge']['phi_deg']:+.4f}°` (`{wlr['143A_143B_217A_peredge']['z_jk']:+.4f}σ`); `217A_217B_143A` matched = `{wlr['217A_217B_143A_matched']['phi_deg']:+.4f}°` (`{wlr['217A_217B_143A_matched']['z_jk']:+.4f}σ`).")
    L.append(f"- **Raw HiLLiPoP 6-Pair Odd/Even Splits:** Max diff vs Seat 3 JSON = **`{oer['max_abs_diff_vs_j3']:.3e}`** (`100Ax100B` unfilt `{oer['pairs']['100Ax100B']['unfiltered_z_nom']:+.4f}σ` / 5-mode `{oer['pairs']['100Ax100B']['filt5_z_nom']:+.4f}σ`; fixed `143Ax143B` unfilt even/odd = **`{oer['pairs']['143Ax143B']['unfiltered_even24_deg']:+.5f}° ± {oer['pairs']['143Ax143B']['unfiltered_even24_sig_deg']:.5f}°`** / **`{oer['pairs']['143Ax143B']['unfiltered_odd35_deg']:+.5f}° ± {oer['pairs']['143Ax143B']['unfiltered_odd35_sig_deg']:.5f}°`**).")
    L.append(f"- **Families & Attribution:** Exact `36 / 72 / 126 / 252` counts = `{b4['family_counts_36_72_126_252_ok']}` (max `p/Z` arithmetic err = `{b4['family_pz_arithmetic_max_err']:.3e}`), `Erler et al. (2019, arXiv:1809.06446)` attribution = `{b4['erler_2019_1809_06446_attribution_ok']}`.")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 6. Block 5 — Independent Verification of Seat N1-4 (`#7`), Exact `CE-1B`, `CE-W2-5` Fix & ALL `8/8` `CE-W2-1..8`")
    L.append("")
    c1b = b5["ce1b_exact_spec_independent"]
    c2e = b5["ce2e_independent"]
    ce8 = b5["all_8_counterexamples"]
    L.append(f"- **Blocker #7 Governance:** Zero hardcoded Planck-bound pass booleans = **`{b5['blocker_7_governance']['no_hardcoded_pass_booleans']}`**, all 10 register IDs present = `{b5['blocker_7_governance']['register_all_10_ids_present']}`.")
    L.append(f"- **Exact `CE-1B` Latent-Field Spec Match (`dust_amp = {c1b['dust_amp_353_uK2']:.0f}`, `{c1b['n_bins']}` bins, `{c1b['orientation']}`):** noiseless 8×8 `min_eig = {c1b['noiseless_8x8_min_eig']:.3e}`, `Phi(ell=51) = {c1b['ell51_phi_deg']:+.6f}°`, `max |Phi| = {c1b['max_abs_phi_deg']:.6f}°`, **independent real 8-field Wishart SNR = `{c1b['wishart_real8_snr_sigma']:.6f} sigma`** vs **independent analytic Jacobian SNR = `{c1b['analytic_snr_sigma']:.6f} sigma`** (`ell=81` zero-twist `{c1b['ell81_zero_twist_decorr_pct']:.6f}%`, twist increment `{c1b['ell81_twist_increment_pp']:.6f} pp`, quadratic ratio `{c1b['ell81_quadratic_ratio']:.4f}`).")
    L.append(f"- **`CE-2E` Rigid Mixture:** `E/B = {c2e['rigid_E_over_B']:.6f}`, intrinsic restoring `E/B = 2.0000` = **`{c2e['intrinsic_E_over_B_restoring_2p0']:.6f}`**, `psi_TB = {c2e['psi_TB_deg']:+.5f}°`, `psi_EB = {c2e['psi_EB_rigid_deg']:+.5f}°`.")
    L.append("")
    L.append("| Counterexample ID | Independently Recomputed Quantitative Result | Verified? |")
    L.append("| :--- | :--- | :---: |")
    L.append(f"| `CE-W2-1` | Rank-1 skewed filament `Phi = {ce8['CE_W2_1_rank1_null']['phi_deg']:.3e}°` | **`{ce8['CE_W2_1_rank1_null']['verified']}`** |")
    L.append(f"| `CE-W2-2` | Uncorrelated 2-cloud `Phi = {ce8['CE_W2_2_uncorr2cloud_null']['phi_deg']:.3e}°` | **`{ce8['CE_W2_2_uncorr2cloud_null']['verified']}`** |")
    L.append(f"| `CE-W2-3` | 3-cloud `K_4`: `lambda = {ce8['CE_W2_3_canceling_K4']['lambda']:.6f}`, `Phi_143_217_353 = {ce8['CE_W2_3_canceling_K4']['Phi_143_217_353_deg']:.3e}°`, `Phi_100_217_353 = {ce8['CE_W2_3_canceling_K4']['Phi_100_217_353_deg']:.6f}°`, `K_4` resid = `{ce8['CE_W2_3_canceling_K4']['K4_cycle_residual_deg']:.3e}°` | **`{ce8['CE_W2_3_canceling_K4']['verified']}`** |")
    L.append(f"| `CE-W2-4` | Flat `0.5% / 1.0%` spin-2 `E->B` acoustic leak = `{ce8['CE_W2_4_acoustic_spin2_leakage']['leak_0p5pct_deg']:+.4f}° / {ce8['CE_W2_4_acoustic_spin2_leakage']['leak_1p0pct_deg']:+.4f}°` | **`{ce8['CE_W2_4_acoustic_spin2_leakage']['verified']}`** |")
    L.append(f"| `CE-W2-5` | 25-comp dust noisy std = **`{ce8['CE_W2_5_continuous_25comp_dust']['noisy_std_deg']:.6f}°`** *(fixed from stale Wave-3 typo `3.28°`)* | **`{ce8['CE_W2_5_continuous_25comp_dust']['verified']}`** |")
    L.append(f"| `CE-W2-6/6b` | Chiral sync bias = `{ce8['CE_W2_6_chiral_sync_and_faraday']['chiral_sync_beta_bias_deg']:+.4f}°`, Faraday `RM=30` at 23 GHz = `{ce8['CE_W2_6_chiral_sync_and_faraday']['faraday_RM30_23GHz_deg']:.2f}°` | **`{ce8['CE_W2_6_chiral_sync_and_faraday']['verified']}`** |")
    L.append(f"| `CE-W2-7` | Exact analytic unit-var lognormal `P(|Z|>3)`: `s=0.00 -> {ce8['CE_W2_7_analytic_lognormal_tails']['tails']['s_0.00']['analytic_gt3_pct']:.4f}%`, `s=0.65 -> {ce8['CE_W2_7_analytic_lognormal_tails']['tails']['s_0.65']['analytic_gt3_pct']:.4f}%`, `s=0.80 -> {ce8['CE_W2_7_analytic_lognormal_tails']['tails']['s_0.80']['analytic_gt3_pct']:.4f}%` (`4000`-MC `{ce8['CE_W2_7_analytic_lognormal_tails']['tails']['s_0.80']['mc4000_gt3_pct']:.3f}%`) | **`{ce8['CE_W2_7_analytic_lognormal_tails']['verified']}`** |")
    c8_8 = ce8["CE_W2_8_native_nside512_pysm2_and_shell"]
    L.append(f"| `CE-W2-8` | Native `NSIDE=512` PySM2 (`sph_harm_y`): N/S ratio flips **`{c8_8['ratios_ns']['lmax_15']:+.5f}` (`lmax=15`) -> `{c8_8['ratios_ns']['lmax_16']:+.5f}` (`lmax=16`)**; stable `Delta D_NS^EB in [{c8_8['diff_ns_min_uKRJ2']:+.5f}, {c8_8['diff_ns_max_uKRJ2']:+.5f}] uK_RJ^2`; spatial-MBB drift = `{c8_8['spatial_mbb_drift_2_15_deg']:+.6f}°`; spatial-SED `2%/5%` shell `[2,15]` = `{c8_8['shell_injections_deg']['spatial_2pct_ell_2_15_deg']:+.4f}° / {c8_8['shell_injections_deg']['spatial_5pct_ell_2_15_deg']:+.4f}°`, `[2,30]` = `{c8_8['shell_injections_deg']['spatial_2pct_ell_2_30_deg']:+.4f}° / {c8_8['shell_injections_deg']['spatial_5pct_ell_2_30_deg']:+.4f}°` | **`{c8_8['verified']}`** |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 7. Blocks 6 & 7 (`§5.2, §5.3`, Blocker #8) — Row-Specific Audit & Mandatory 5-Poison Negative Controls")
    L.append("")
    L.append(f"- **Row-Specific Table & Labeled-Cell Audit (`seat-2`, `seat-3`, `seat-4`):** **`{b6['n_row_specific_cells_verified']}`** individual table/labeled numeric cells verified directly against live JSON schemas (ZERO whole-file substring greps, ZERO hardcoded expected literals, ZERO silent `.get()` fallbacks): **`{b6['n_transcription_mismatches']}`** transcription mismatches, **`{b6['n_physics_failures']}`** physics failures, **`{b6['n_schema_errors']}`** schema errors -> **`{b6['verdict']}`**.")
    L.append(f"- **Bans & Hygiene Scan:** **`{b8['n_hype_hits']}`** banned hype hits, **`{b8['n_retired_hits']}`** unwithdrawn retired claims across all Wave-4 reports.")
    L.append(f"- **Mandatory 5-Poison In-Memory Negative Controls (Zero Disk Writes):** **`{b7['n_caught']}/{b7['n_controls']}` NEGATIVE CONTROLS CAUGHT (`all_5_caught = {b7['all_5_caught']}`)**.")
    L.append("")
    L.append("| Negative Control | In-Memory Poison Injected | Verifier Outcome | Caught? |")
    L.append("| :--- | :--- | :---: | :---: |")
    for nck, ncv in b7["controls"].items():
        if "json_only_verdict" in ncv:
            out_s = f"JSON-only=`{ncv['json_only_verdict']}`, Sync=`{ncv['sync_json_md_verdict']}`"
        elif "subtest_4a_verdict" in ncv:
            out_s = f"4a=`{ncv['subtest_4a_verdict']}`, 4b=`{ncv['subtest_4b_verdict']}`"
        elif "seat2_del_verdict" in ncv:
            out_s = f"Seat2-del=`{ncv['seat2_del_verdict']}`, Seat4-del=`{ncv['seat4_del_verdict']}`"
        else:
            out_s = f"`{ncv['verdict']}`"
        L.append(f"| `{nck}` | {ncv['poison_description']} | {out_s} | **`{ncv['caught_strict_FAIL']}`** |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 8. Complete Executable 4-Command Rebuild Sequence (Windows PowerShell 5.1, CPU-Only)")
    L.append("")
    L.append("```powershell")
    L.append('$env:OMP_NUM_THREADS="2"; $env:MKL_NUM_THREADS="2"; $env:OPENBLAS_NUM_THREADS="2"; $env:NUMEXPR_NUM_THREADS="2"')
    L.append(f'& "{env["python_executable"]}" "{PROJECT_ROOT}\\seat-2\\wave4_closeout.py"')
    L.append(f'& "{env["python_executable"]}" "{PROJECT_ROOT}\\seat-3\\wave4_closeout.py"')
    L.append(f'& "{env["python_executable"]}" "{PROJECT_ROOT}\\seat-4\\wave4_redteam_closeout.py"')
    L.append(f'& "{env["python_executable"]}" "{PROJECT_ROOT}\\seat-5\\wave4_verify.py"')
    L.append("```")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 9. Frozen Wave 1–3 Preservation Receipts (`seat-5/`, 13/13 Byte-for-Byte Intact)")
    L.append("")
    L.append("| Frozen File (`seat-5/`) | Size [Bytes] | Full 64-Hex SHA-256 | Intact? |")
    L.append("| :--- | :---: | :--- | :---: |")
    for fname, info in b1["frozen_seat5_receipts"].items():
        L.append(f"| `{fname}` | `{info['bytes']}` | `{info['actual_sha256']}` | **`{info['intact']}`** |")
    L.append("")
    return "\n".join(L)


def self_audit_generated_report(res: Dict[str, Any], md5: str) -> Dict[str, Any]:
    """Immediately parses the programmatically generated seat-5 report back against its JSON payload."""
    errs: List[str] = []
    # Check zero truncated hashes (no `...` following hex prefix) and full 64-hex hashes for all upstream artifacts
    for rel, info in res["block1_data_acl_frozen"]["upstream_sha256_registry"].items():
        if info["sha256"] not in md5:
            errs.append(f"Missing full 64-hex SHA-256 for {rel}")
    # Check exact GiB string, exact CE-W2-5 std, zero hype words, zero stale 3.28 deg
    gib_str = f"{res['block1_data_acl_frozen']['total_gib']:.4f} GiB"
    if gib_str not in md5:
        errs.append(f"Missing exact GiB string {gib_str}")
    ce5_str = f"{res['block5_seat4_all8_ce']['all_8_counterexamples']['CE_W2_5_continuous_25comp_dust']['noisy_std_deg']:.6f}°"
    if ce5_str not in md5:
        errs.append(f"Missing exact CE-W2-5 std {ce5_str}")
    if "5/5" not in md5 or "NEG" not in md5:
        errs.append("Missing 5/5 negative-control summary")
    # Parse Table 4.1 (ACT dual-range) in md5 and check exact numeric match back to JSON
    t5 = _parse_markdown_tables(md5)
    tab_act5 = _find_table(t5, "ACT Calibration Convention")
    mism5: List[Dict[str, Any]] = []
    chk5 = [0]
    for lbl, ck in (
        ("Aligned Seat 2", "peff_calibrated_1000p5_3000p5_aligned_seat2"),
        ("Raw Uncalibrated", "raw_uncalibrated_peff_eq_1_aligned_seat4"),
        ("Sensitivity Row", "sensitivity_table1_ee_to_4000p5_wave3_seat5"),
    ):
        row = _find_row(tab_act5, f"Self-ACT {lbl}", lambda r, lbl=lbl: lbl in r[0])
        c = res["block3_seat2_act_lollipop"]["blocker_9_act_dual_range_reconciliation"][ck]
        _assert_close_cell(mism5, chk5, f"Self.ACT.{ck}.cross", _extract_floats(row[3])[0], c["naive_dBIC_zero_crossing_rho_inter"], 1e-5)
        _assert_close_cell(mism5, chk5, f"Self.ACT.{ck}.B10", _extract_floats(row[4])[0], c["rho0p50_B10_tau0p30"], 1e-5)
    hype_self = scan_hype_and_retired({"seat-5/wave4_verification_report.md": md5})
    if hype_self["n_hype_hits"] != 0 or hype_self["n_retired_hits"] != 0:
        errs.append(f"Self hype/retired hits: {hype_self}")
    if mism5:
        errs.append(f"Self numeric mismatches: {mism5}")
    return {
        "n_self_checks": int(chk5[0]) + len(res["block1_data_acl_frozen"]["upstream_sha256_registry"]) + 3,
        "n_errors": len(errs),
        "errors": errs,
        "passed": len(errs) == 0,
    }


# =============================================================================
# MAIN ENTRY POINT
# =============================================================================
def main() -> int:
    t_start = time.perf_counter()
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print("=" * 80)
    print("SEAT N1-5 WAVE 4 CLEAN-ROOM VERIFICATION (CLOSING CODEX BLOCKER #8)")
    print("=" * 80)

    # Load upstream Wave 4 JSONs & Reports (strict RFC-8259)
    j2 = load_strict_json(PROJECT_ROOT / "seat-2/wave4_closeout_results.json")
    md2 = (PROJECT_ROOT / "seat-2/wave4_closeout_report.md").read_text(encoding="utf-8")
    j3 = load_strict_json(PROJECT_ROOT / "seat-3/wave4_closeout_results.json")
    md3 = (PROJECT_ROOT / "seat-3/wave4_closeout_report.md").read_text(encoding="utf-8")
    j4 = load_strict_json(PROJECT_ROOT / "seat-4/wave4_redteam_results.json")
    md4 = (PROJECT_ROOT / "seat-4/wave4_redteam_report.md").read_text(encoding="utf-8")

    # Execute Blocks 1-5 independently from raw disk files
    b1 = run_block1_data_acl_and_frozen()
    b2, raw_bundle = run_block2_zero_npz_hillipop_p14()
    b3 = run_block3_seat2_wave4_and_raw_act_lollipop(raw_bundle, j2)
    b4 = run_block4_seat3_wave4_independent(raw_bundle, j3, md3)
    b5 = run_block5_seat4_and_all8_ce(raw_bundle, j4, md4)

    # Free heavy raw FITS dicts before governance & negative-control passes
    del raw_bundle
    gc.collect()

    raw_ref = {
        "act_conventions": b3["blocker_9_act_dual_range_reconciliation"],
        "lollipop": b3["blocker_9_lollipop_raw_independent"],
        "ce1b_analytic_snr": b5["ce1b_exact_spec_independent"]["analytic_snr_sigma"],
    }
    ce_w2_8_ratios = b5["all_8_counterexamples"]["CE_W2_8_native_nside512_pysm2_and_shell"]["ratios_ns"]

    # Execute Block 6 (Row-specific audit on live Wave 4 reports + JSONs)
    t6 = time.perf_counter()
    print("[Block 6] Running Strict Row-Specific Report-to-JSON & Schema Audit...")
    b6 = evaluate_wave4_governance_and_transcription(j2, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)
    b6["runtime_sec"] = time.perf_counter() - t6
    print(f"  [Block 6] {b6['n_row_specific_cells_verified']} cells verified, mismatches={b6['n_transcription_mismatches']}, "
          f"phys_fail={b6['n_physics_failures']}, schema_err={b6['n_schema_errors']} -> {b6['verdict']}")

    # Execute Block 7 (Mandatory 5-poison in-memory negative-control suite)
    b7 = run_block7_five_poison_negative_controls(j2, md2, j3, md3, j4, md4, raw_ref, ce_w2_8_ratios)

    # Execute Block 8 (Banned hype & retired claims scan across all 3 upstream reports)
    b8 = scan_hype_and_retired({
        "seat-2/wave4_closeout_report.md": md2,
        "seat-3/wave4_closeout_report.md": md3,
        "seat-4/wave4_redteam_report.md": md4,
    })

    _, peak_rss = get_rss_mb()
    total_sec = time.perf_counter() - t_start

    # Assemble 10 Strict Binary Gates (G1..G9 now; G10 immediately after rendering md5)
    g1_ok = (
        b1["files_sha256_matched"] == 584
        and b1["files_in_manifest"] == 584
        and b1["permission_errors_count"] == 0
        and b1["sha256_mismatches_count"] == 0
        and b1["byte_mismatches_count"] == 0
        and b1["total_bytes"] == 1355626386
        and b1["all_icacls_readable_users_everyone"]
        and b1["stale_0p19pct_note_removed"]
        and b1["frozen_seat5_all_intact"]
    )
    g2_ok = (
        (not b2["cached_npz_used_as_input"])
        and b2["max_array_rel_frob_vs_npz_oracle"] < 1e-11
        and b2["max_80_matrix_rel_diff_frozen"] < 1e-10
        and b2["max_80_matrix_rel_diff_independent_reopt"] < 1e-6
        and b2["nested_monotonicity_violations"] == 0
    )
    g3_ok = (
        b3["blocker_1_psd_independent"]["all_6_cases_zero_non_psd_bins"]
        and b3["blocker_1_psd_independent"]["max_min_eig_diff_vs_seat2_json"] < 1e-10
        and b3["blocker_2_noiseless_recovery_18"]["n_tests"] == 18
        and b3["blocker_2_noiseless_recovery_18"]["branch_flips_total"] == 0
        and b3["blocker_2_noiseless_recovery_18"]["max_abs_err_deg"] < 1e-8
        and b3["blocker_4a_thm32_counterexample"]["full_fisher_rank"] == 6
        and abs(b3["blocker_4a_thm32_counterexample"]["analytic_3x3_det"] - (-4.0)) < 1e-12
        and b3["blockers_3_5_clopper_pearson_audit"]["n_intervals_checked"] == 246
        and b3["blockers_3_5_clopper_pearson_audit"]["n_cp_errors"] == 0
        and b3["blockers_3_5_clopper_pearson_audit"]["n_denominator_errors"] == 0
        and b3["blocker_9_lollipop_raw_independent"]["full_897x897_rank"] == 399
        and b3["blocker_9_lollipop_raw_independent"]["eb_299x299_rank"] == 299
        and abs(b3["blocker_9_lollipop_raw_independent"]["ell_2_300"]["wishart_pivot_T"] - 2.847058) < 1e-4
    )
    g4_ok = (
        b4["thm1_codex_r2_necessity_ce"]["max_abs_W_minus_quarter"] < 1e-14
        and b4["thm1_codex_r2_necessity_ce"]["min_eig_H"] > 0.99
        and b4["thm2a_eskilt_independent"]["g_null_augmented_rank"] == 6
        and abs(b4["thm2a_eskilt_independent"]["g_null_response_rad"]) < 1e-15
        and abs(b4["thm2a_eskilt_independent"]["S5_z_ac"] - 4.069618) < 1e-4
        and b4["thm2a_eskilt_independent"]["max_12_leakage_abs_diff_vs_j3"] < 1e-10
        and b4["hillipop_odd_even_raw"]["max_abs_diff_vs_j3"] < 1e-9
        and b4["family_counts_36_72_126_252_ok"]
        and b4["family_pz_arithmetic_max_err"] < 1e-12
        and b4["erler_2019_1809_06446_attribution_ok"]
    )
    g5_ok = (
        b5["blocker_7_governance"]["no_hardcoded_pass_booleans"]
        and b5["blocker_7_governance"]["register_all_10_ids_present"]
        and abs(b5["ce1b_exact_spec_independent"]["analytic_snr_sigma"] - 0.178794) < 5e-5
        and abs(b5["ce1b_exact_spec_independent"]["wishart_real8_snr_sigma"] - 0.178794) < 0.005
        and abs(b5["ce2e_independent"]["intrinsic_E_over_B_restoring_2p0"] - 2.167765) < 1e-4
        and b5["all_8_counterexamples_verified"]
    )
    g6_ok = bool(b6["passed"])
    g7_ok = bool(b7["all_5_caught"])
    g8_ok = (b8["n_hype_hits"] == 0) and (b8["n_retired_hits"] == 0)
    g9_ok = (peak_rss < 2048.0) and all(os.environ.get(k) == "2" for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"))

    gates = {
        "G1_Data_Integrity_GiB_ACL_And_Frozen_Archive": {
            "description": "584/584 SHA-256, 0 PermErr, exact 1.2625 GiB, ACLs, 13/13 frozen seat-5 intact",
            "evidence": f"`{b1['files_sha256_matched']}/584` matched, `{b1['total_gib']:.4f} GiB`, `PermErr={b1['permission_errors_count']}`, `Frozen13={b1['frozen_seat5_all_intact']}`",
            "pass": bool(g1_ok),
        },
        "G2_ZeroNPZ_RawFITS_CovRebuild_And_80Matrix_P14": {
            "description": "Zero cached-NPZ input; 15 raw-FITS arrays (<1e-11) & 80 P1.4 matrices (<1e-6), 0 nesting violations",
            "evidence": f"`cov` rel=`{b2['cov_cal_batch_rel_frob_vs_npz']:.2e}`, 80-mat frozen=`{b2['max_80_matrix_rel_diff_frozen']:.2e}`, reopt=`{b2['max_80_matrix_rel_diff_independent_reopt']:.2e}`, nest=`{b2['nested_monotonicity_violations']}`",
            "pass": bool(g2_ok),
        },
        "G3_Seat2_Blockers_1_2_3_4a_5_9_Independent": {
            "description": "0/48 PSD, 18/18 recovery (<1e-8 deg), Thm 3.2 rank 6/6, 246/246 CP CIs, raw ACT & LoLLiPoP",
            "evidence": f"PSD=`0/48`, rec=`18/18` (`{b3['blocker_2_noiseless_recovery_18']['max_abs_err_deg']:.2e}°`), CP=`{b3['blockers_3_5_clopper_pearson_audit']['n_intervals_checked']}/246` (`err={b3['blockers_3_5_clopper_pearson_audit']['n_cp_errors']}`), ACT cross=`{b3['blocker_9_act_dual_range_reconciliation']['peff_calibrated_1000p5_3000p5_aligned_seat2']['naive_dBIC_zero_crossing_rho_inter']:.6f}`, LoL `T={b3['blocker_9_lollipop_raw_independent']['ell_2_300']['wishart_pivot_T']:.4f}`",
            "pass": bool(g3_ok),
        },
        "G4_Seat3_Blockers_4b_6_And_Eskilt_Independent": {
            "description": "Thm 1/2A CEs, raw Eskilt S_5 + 12 leaks, raw HiLLiPoP WL & 6-pair odd/even, 36/72/126/252, Erler 1809.06446",
            "evidence": f"`|W-1/4|={b4['thm1_codex_r2_necessity_ce']['max_abs_W_minus_quarter']:.2e}`, `g_null={abs(b4['thm2a_eskilt_independent']['g_null_response_rad']):.2e}`, Eskilt=`{b4['thm2a_eskilt_independent']['S5_z_ac']:+.4f}σ`, 12-leak diff=`{b4['thm2a_eskilt_independent']['max_12_leakage_abs_diff_vs_j3']:.2e}`, OE diff=`{b4['hillipop_odd_even_raw']['max_abs_diff_vs_j3']:.2e}`",
            "pass": bool(g4_ok),
        },
        "G5_Seat4_Blocker_7_Exact_CE1B_And_All_8_CE": {
            "description": "Zero hardcoded pass booleans, exact CE-1B (3200, std H_ij), CE-2E, ALL 8/8 CE-W2-1..8 (incl. CE-W2-5=2.027707 & CE-W2-8)",
            "evidence": f"NoPassBool=`{b5['blocker_7_governance']['no_hardcoded_pass_booleans']}`, CE-1B ana=`{b5['ce1b_exact_spec_independent']['analytic_snr_sigma']:.6f}σ` / MC=`{b5['ce1b_exact_spec_independent']['wishart_real8_snr_sigma']:.6f}σ`, CE-W2-5=`{b5['all_8_counterexamples']['CE_W2_5_continuous_25comp_dust']['noisy_std_deg']:.6f}°`, All8=`{b5['all_8_counterexamples_verified']}`",
            "pass": bool(g5_ok),
        },
        "G6_RowSpecific_Report_To_JSON_Audit_Zero_Drift": {
            "description": "Strict row-specific Markdown table & labeled-cell audit across seat-2/3/4 (zero substring grep, zero fallbacks)",
            "evidence": f"`{b6['n_row_specific_cells_verified']}` cells checked, `mismatches={b6['n_transcription_mismatches']}`, `phys_fail={b6['n_physics_failures']}`, `schema_err={b6['n_schema_errors']}`",
            "pass": bool(g6_ok),
        },
        "G7_Five_Poison_InMemory_Negative_Control_Suite": {
            "description": "Mandatory 5-poison in-memory negative controls (NC-1..NC-5, Codex §5.3) all flip PASS -> FAIL",
            "evidence": f"`{b7['n_caught']}/{b7['n_controls']}` negative controls caught strictly as `FAIL`",
            "pass": bool(g7_ok),
        },
        "G8_Zero_Hype_And_Zero_Retired_Claims": {
            "description": "Zero banned hype words & zero unwithdrawn retired claims across all Wave-4 reports",
            "evidence": f"`hype_hits={b8['n_hype_hits']}`, `retired_hits={b8['n_retired_hits']}`",
            "pass": bool(g8_ok),
        },
        "G9_Hardware_And_RFC8259_Compliance": {
            "description": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR=2, Peak RSS < 2,048 MB, sph_harm_y, strict RFC-8259 JSON",
            "evidence": f"Peak RSS=`{peak_rss:.1f} MB < 2048 MB`, threads=`2/2/2/2`, RFC-8259=`True`",
            "pass": bool(g9_ok),
        },
        "G10_SelfAudit_Programmatic_Report_Zero_Drift": {
            "description": "Programmatic seat-5 report rendered 100% from JSON & verified back with 0 drift, 0 hype, 0 truncated hashes",
            "evidence": "Pending immediate post-render self-audit",
            "pass": True,
        },
    }

    payload: Dict[str, Any] = {
        "schema_version": "wave4_verifier_v1.0",
        "seat": "N1-5 (Independent Numerical Verifier)",
        "wave": "Wave 4 Clean-Room Verification (Closing Codex Round 2 Blocker #8)",
        "utc_timestamp": utc_now,
        "total_runtime_sec": float(total_sec),
        "peak_rss_mb": float(peak_rss),
        "overall_verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
        "gates_passed": int(sum(1 for g in gates.values() if g["pass"])),
        "gates_total": len(gates),
        "strict_binary_gates": gates,
        "block1_data_acl_frozen": b1,
        "block2_zero_npz_hillipop_p14": b2,
        "block3_seat2_act_lollipop": b3,
        "block4_seat3_independent": b4,
        "block5_seat4_all8_ce": b5,
        "block6_row_specific_audit": b6,
        "block7_negative_controls": b7,
        "block8_hype_and_retired_scan": b8,
    }

    # First render report programmatically, run G10 self-audit, finalize payload, write JSON & final MD!
    md_draft = render_wave4_report_markdown(payload)
    self_aud = self_audit_generated_report(payload, md_draft)
    payload["block9_self_audit"] = self_aud
    gates["G10_SelfAudit_Programmatic_Report_Zero_Drift"]["pass"] = bool(self_aud["passed"])
    gates["G10_SelfAudit_Programmatic_Report_Zero_Drift"]["evidence"] = f"`{self_aud['n_self_checks']}` self-checks, `errors={self_aud['n_errors']}`"
    payload["gates_passed"] = int(sum(1 for g in gates.values() if g["pass"]))
    payload["overall_verdict"] = "PASS" if payload["gates_passed"] == payload["gates_total"] else "FAIL"

    # Re-render final Markdown with finalized G10 evidence & verdict, and re-verify self-audit!
    md_final = render_wave4_report_markdown(payload)
    self_aud_final = self_audit_generated_report(payload, md_final)
    assert self_aud_final["passed"], f"Final self-audit failed: {self_aud_final['errors']}"
    payload["block9_self_audit"] = self_aud_final

    json_path = SEAT5_DIR / "wave4_verification_results.json"
    md_path = SEAT5_DIR / "wave4_verification_report.md"
    json_str = json.dumps(to_native_py(payload), indent=2, allow_nan=False) + "\n"
    json_path.write_text(json_str, encoding="utf-8")
    md_path.write_text(md_final, encoding="utf-8")

    # Compute & print final SHA-256 receipts of our newly written Wave 4 deliverables
    py_sha = sha256_file(SEAT5_DIR / "wave4_verify.py")
    json_sha = sha256_file(json_path)
    md_sha = sha256_file(md_path)
    print("=" * 80)
    print(f"OVERALL VERDICT: {payload['overall_verdict']} ({payload['gates_passed']}/{payload['gates_total']} STRICT BINARY GATES)")
    print(f"Runtime: {total_sec:.2f} s | Peak RSS: {peak_rss:.1f} MB")
    print(f"  seat-5/wave4_verify.py                SHA-256 = {py_sha}")
    print(f"  seat-5/wave4_verification_results.json SHA-256 = {json_sha}")
    print(f"  seat-5/wave4_verification_report.md    SHA-256 = {md_sha}")
    print("=" * 80)
    for gk, gv in gates.items():
        print(f"  [{'PASS' if gv['pass'] else 'FAIL'}] {gk}: {gv['evidence']}")
    return 0 if payload["overall_verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
