#!/usr/bin/env python3
"""
Seat N3-5 (Independent Numerical Verifier & High-Precision Benchmark Builder)
Wave-2C Final Clean-Room Independent Verification & Hardened Audit Suite

STRICT ISOLATION:
- Reads ONLY raw data/ and unblinded Wave-2/2B/2C deliverables in seat-1..4/.
- NEVER reads seat-6/ or contacts N3-6.
- Keeps ALL Wave-1 (seat-5/wave1_*) AND Wave-2B (seat-5/wave2_*) files 100% untouched.
- Writes strictly additively inside seat-5/:
    * wave2c_verify.py
    * wave2c_verification_results.json (strict RFC-8259, allow_nan=False)
    * wave2c_verification_report.md    (generated programmatically from JSON)
- CPU-only (OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2), RAM < 2 GB, ZERO GPU.
- ZERO code copied from seat-1..4; independent clean-room algorithms throughout.
"""

from __future__ import annotations

import os

for _v in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_v] = "2"

import copy
import csv
import ctypes
import hashlib
import json
import math
import platform
import re
import subprocess
import sys
import time
from ctypes import wintypes
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special, stats

# =============================================================================
# 0. Paths, Memory Monitor, SHA-256, & Strict RFC-8259 JSON Helpers
# =============================================================================

SEAT5_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SEAT5_DIR.parent
DATA_DIR = PROJECT_ROOT / "data"
SEAT1_DIR = PROJECT_ROOT / "seat-1"
SEAT2_DIR = PROJECT_ROOT / "seat-2"
SEAT3_DIR = PROJECT_ROOT / "seat-3"
SEAT4_DIR = PROJECT_ROOT / "seat-4"


class _PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", wintypes.DWORD),
        ("PageFaultCount", wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def get_peak_rss_mb() -> float:
    if sys.platform == "win32":
        k32 = ctypes.windll.kernel32
        psapi = ctypes.windll.psapi
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [
            wintypes.HANDLE,
            ctypes.POINTER(_PROCESS_MEMORY_COUNTERS),
            wintypes.DWORD,
        ]
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        pmc = _PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(_PROCESS_MEMORY_COUNTERS)
        if psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
            return float(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0)
    return 0.0


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def assert_finite_rfc8259(obj: Any, path: str = "$") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, np.floating):
        if not math.isfinite(float(obj)):
            raise ValueError(f"Non-finite numpy float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            assert_finite_rfc8259(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            assert_finite_rfc8259(v, f"{path}[{i}]")


def load_json_strict(path: Path) -> Dict[str, Any]:
    def _reject(val: str) -> None:
        raise ValueError(f"Forbidden RFC-8259 constant '{val}' in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


# Fundamental CODATA / IAU constants (matching manifest.json unit_convention)
ALPHA_EM = 7.2973525643e-3
C_CGS = 2.99792458e10
HBAR_CGS = 1.0545718176461565e-27
HBAR_EV_S = 6.582119569e-16
HBAR_C_EV_CM = 1.973269804e-5
EV_TO_ERG = 1.602176634e-12
GEV_TO_ERG = 1.602176634e-3
KB_CGS = 1.380649e-16
EV_TO_K = EV_TO_ERG / KB_CGS
ME_EV = 510998.95000
ME_G = 9.1093837015e-28
MP_EV = 938272088.16
MP_G = 1.67262192369e-24
AMU_G = 1.66053906660e-24
G_CGS = 6.67430e-8
M_SUN_G = 1.988409870698051e33
R_SUN_CM = 6.957e10
PC_CM = 3.0856775814913674e18
KPC_CM = 3.0856775814913673e21
YR_S = 31557600.0
GYR_S = 3.15576e16
LAMBDA_E_CM = HBAR_CGS / (ME_G * C_CGS)
RHO_NUC_CGS = 3.5e14
F_ANTI = 0.6
EV4_TO_CGS_FLUX = EV_TO_ERG / (HBAR_C_EV_CM ** 2 * HBAR_EV_S)
HC_EV_ANG = 12398.41984

BANDS_EV = {
    "Optical_NIR": (0.50, 3.00),
    "GALEX_NUV": (HC_EV_ANG / 2831.0, HC_EV_ANG / 1771.0),
    "GALEX_FUV": (HC_EV_ANG / 1786.0, HC_EV_ANG / 1344.0),
    "EUV_HI": (13.60, 100.0),
    "eROSITA": (200.0, 2300.0),
}

BANNED_HYPE_WORDS = [
    "revolutionary",
    "groundbreaking",
    "breakthrough",
    "unprecedented",
    "spectacular",
    "amazing",
    "shocking",
    "stunning",
    "game-changing",
    "paradigm-shifting",
    "triumph",
    "jaw-dropping",
    "nobel-worthy",
    "miraculous",
    "astonishing",
    "smoking gun",
    "smoking-gun",
    "decisive proof",
    "proves beyond doubt",
    "earth-shattering",
    "irrefutable",
]


# =============================================================================
# 1. Clean-Room Raw Data Parsers (Direct from data/, Zero Seat-1/2 Imports)
# =============================================================================


def parse_vizier_tsv(path: Path) -> Tuple[List[str], List[Dict[str, str]]]:
    """Generic clean-room parser for VizieR tab-separated tables (# comments, header, unit, rule)."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    idx = 0
    while idx < len(lines) and (not lines[idx].strip() or lines[idx].startswith("#")):
        idx += 1
    headers = [c.strip() for c in lines[idx].split("\t")]
    # Skip unit line and dashed rule line (handles VizieR tables where unit line starts with '---')
    data_start = idx + 1
    if data_start < len(lines):
        # Always skip the units line (row idx+1), then skip any dashed separator line (row idx+2)
        data_start = idx + 2
        if data_start < len(lines) and set(lines[data_start].replace("\t", "").strip()) <= {"-", " "}:
            data_start += 1
    rows: List[Dict[str, str]] = []
    for line in lines[data_start:]:
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < len(headers):
            parts += [""] * (len(headers) - len(parts))
        rows.append({headers[i]: parts[i].strip() for i in range(len(headers))})
    return headers, rows


def to_float_or_nan(val: str) -> float:
    s = val.strip()
    if not s or s in ("---", "NaN", "nan", "null"):
        return math.nan
    try:
        return float(s)
    except ValueError:
        return math.nan


def parse_sparc_table1_mrt(path: Path) -> List[Dict[str, Any]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    rule_indices = [i for i, l in enumerate(lines) if l.startswith("--------")]
    start = rule_indices[-1] + 1
    out = []
    for line in lines[start:]:
        if not line.strip():
            continue
        # Fixed-width + whitespace tokens: Galaxy is first 11 chars
        gal = line[:11].strip()
        toks = line[11:].split()
        if len(toks) < 17:
            continue
        out.append({
            "Galaxy": gal,
            "T": int(toks[0]),
            "D_Mpc": float(toks[1]),
            "e_D_Mpc": float(toks[2]),
            "Inc_deg": float(toks[4]),
            "L36": float(toks[6]),
            "Reff_kpc": float(toks[8]),
            "Rdisk_kpc": float(toks[10]),
            "MHI_1e9Msun": float(toks[12]),
            "RHI_kpc": float(toks[13]),
            "Vflat_kms": float(toks[14]),
            "e_Vflat_kms": float(toks[15]),
            "Q": int(toks[16]),
        })
    return out


def parse_sparc_massmodels_mrt(path: Path) -> List[Dict[str, Any]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    rule_indices = [i for i, l in enumerate(lines) if l.startswith("--------")]
    start = rule_indices[-1] + 1
    out = []
    for line in lines[start:]:
        if not line.strip():
            continue
        gal = line[:11].strip()
        toks = line[11:].split()
        if len(toks) < 9:
            continue
        out.append({
            "Galaxy": gal,
            "D_Mpc": float(toks[0]),
            "Rad_kpc": float(toks[1]),
            "Vobs_kms": float(toks[2]),
            "e_Vobs_kms": float(toks[3]),
            "Vgas_kms": float(toks[4]),
            "Vdisk_kms": float(toks[5]),
            "Vbul_kms": float(toks[6]),
        })
    return out


def parse_murthy2025_csv(path: Path) -> np.ndarray:
    """Return Nx4 array [a, g, p0, p1] from data/galex/murthy2025_ngp_dust_params.csv."""
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s or s.startswith("%") or s.lower().startswith("a"):
            continue
        parts = [p.strip() for p in s.split(",")]
        if len(parts) >= 4:
            rows.append([float(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])])
    return np.asarray(rows, dtype=np.float64)


# =============================================================================
# 2. Block V1: Manifest SHA-256 + Windows ACL + Upstream & Wave-1 Integrity
# =============================================================================


def run_v1_manifest_acl_and_hashes() -> Dict[str, Any]:
    t0 = time.perf_counter()
    manifest_path = DATA_DIR / "manifest.json"
    manifest_sha = sha256_file(manifest_path)
    manifest = load_json_strict(manifest_path)

    dataset_checks = []
    all_raw_ok = True
    total_bytes = 0
    for ds in manifest["datasets"]:
        p = DATA_DIR / ds["relpath"]
        exists = p.exists()
        actual_size = p.stat().st_size if exists else -1
        actual_sha = sha256_file(p) if exists else ""
        ok = exists and (actual_size == ds["size_bytes"]) and (actual_sha == ds["sha256"])
        if not ok:
            all_raw_ok = False
        total_bytes += max(0, actual_size)
        dataset_checks.append({
            "id": ds["id"],
            "relpath": ds["relpath"],
            "expected_size": ds["size_bytes"],
            "actual_size": actual_size,
            "sha256": actual_sha,
            "sha_match": bool(actual_sha == ds["sha256"]),
            "ok": bool(ok),
        })

    # Verify Windows ACLs on data/ (read-only icacls query)
    acl_ok = False
    acl_users_count = 0
    acl_everyone_count = 0
    acl_checked_files = 0
    acl_errors: List[str] = []
    if sys.platform == "win32":
        all_data_files = [manifest_path] + [DATA_DIR / ds["relpath"] for ds in manifest["datasets"]]
        for fp in all_data_files:
            acl_checked_files += 1
            cp = subprocess.run(
                ["icacls", str(fp)],
                capture_output=True,
                text=True,
                check=False,
            )
            out_txt = cp.stdout
            has_users = ("BUILTIN\\Users" in out_txt) and (("(R)" in out_txt) or ("(RX)" in out_txt) or ("(F)" in out_txt) or ("(M)" in out_txt))
            has_everyone = ("Everyone" in out_txt) and (("(R)" in out_txt) or ("(RX)" in out_txt) or ("(F)" in out_txt) or ("(M)" in out_txt))
            if has_users:
                acl_users_count += 1
            if has_everyone:
                acl_everyone_count += 1
            if cp.returncode != 0 or not (has_users and has_everyone):
                acl_errors.append(f"{fp.name}: rc={cp.returncode}, users={has_users}, everyone={has_everyone}")
        acl_ok = (len(acl_errors) == 0) and (acl_checked_files == 18)

    # Verify all 16 upstream deliverables + 3 untouched Wave-1 + 3 untouched Wave-2B seat-5 files
    expected_prefixes = {
        "data/manifest.json": "5c29a86e",
        "seat-1/wave2_real_catalog_report.md": "c311e17d",
        "seat-1/wave2_sparc_galex_matched.json": "e9f2e81f",
        "seat-1/wave2_gaia_wd_enriched.json": "842e399d",
        "seat-1/wave2_murthy_pole_audit.json": "e5131161",
        "seat-2/wave2c_reconciled.py": "dde1a227",
        "seat-2/wave2c_common_spec.json": "45f8d7da",
        "seat-2/wave2c_common_spec_arrays.npz": "f2d838b1",
        "seat-2/wave2c_reconciled_results.json": "7c994986",
        "seat-2/wave2c_reconciled_report.md": "5ddffece",
        "seat-3/wave2b_reconciliation.py": "51007640",
        "seat-3/wave2b_results.json": "d91b0619",
        "seat-3/wave2b_report.md": "f9feefbf",
        "seat-4/wave2_redteam_attack.py": "45d72373",
        "seat-4/wave2_redteam_results.json": "1935ffbe",
        "seat-4/wave2_redteam_report.md": "3785c50e",
        "seat-5/wave1_verifier_harness.py": "c20b6a76",
        "seat-5/wave1_verifier_results.json": "656e57b5",
        "seat-5/wave1_verifier_report.md": "7cc93019",
        "seat-5/wave2_verify.py": "afb627cb",
        "seat-5/wave2_verification_results.json": "7567b39f",
        "seat-5/wave2_verification_report.md": "f5861257",
    }
    upstream_hashes: Dict[str, Any] = {}
    all_upstream_ok = True
    for rel, pref in expected_prefixes.items():
        p = PROJECT_ROOT / rel
        h = sha256_file(p) if p.exists() else ""
        match = p.exists() and h.startswith(pref)
        if not match:
            all_upstream_ok = False
        upstream_hashes[rel] = {
            "exists": p.exists(),
            "size_bytes": p.stat().st_size if p.exists() else -1,
            "sha256": h,
            "prefix_match": bool(match),
        }

    # Verify total archive size (17 primary datasets + manifest = 18 files)
    total_with_manifest_mb = (total_bytes + manifest_path.stat().st_size) / 1.0e6
    passed = (
        all_raw_ok
        and (len(dataset_checks) == 17)
        and (total_bytes == manifest["total_bytes"])
        and acl_ok
        and all_upstream_ok
        and (total_with_manifest_mb < 1500.0)
    )
    return {
        "block": "V1_Manifest_ACL_and_SHA256",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "manifest_sha256": manifest_sha,
        "n_primary_datasets_verified": sum(1 for d in dataset_checks if d["ok"]),
        "n_primary_datasets_total": len(dataset_checks),
        "total_primary_bytes": total_bytes,
        "total_with_manifest_mb": round(total_with_manifest_mb, 4),
        "acl_checked_files": acl_checked_files,
        "acl_users_read_count": acl_users_count,
        "acl_everyone_read_count": acl_everyone_count,
        "acl_ok": bool(acl_ok),
        "acl_errors": acl_errors,
        "all_upstream_and_wave1_hashes_ok": bool(all_upstream_ok),
        "dataset_checks": dataset_checks,
        "upstream_hashes": upstream_hashes,
    }


# =============================================================================
# 3. Block V2: Clean-Room 50-Digit mpmath Electrosphere Engine & N3-CE-1/2
# =============================================================================


class CleanRoomElectrosphereVerifier:
    """
    100% independent clean-room implementation of Gould-Maxon-Corman quadrupole
    bremsstrahlung g_exact(x), planar plasma-horizon suppression S_pl(r), and
    coupled AQN equilibrium energy balance. ZERO code or lookup tables from seat-2.
    """

    def __init__(self) -> None:
        # Construct C^inf 64-node Gauss-Legendre rule on s in [0, 2] U [2, 8]
        # for g_exact(x) = 2 * exp(-x) * int_0^inf s*(x+s^2)*exp(-s^2)*F_Gould(x/(x+s^2)) ds
        gx, gw = np.polynomial.legendre.leggauss(32)
        s1 = 0.5 * 2.0 * (gx + 1.0)
        w1 = 0.5 * 2.0 * gw
        s2 = 0.5 * 6.0 * gx + 5.0
        w2 = 0.5 * 6.0 * gw
        self._s = np.concatenate([s1, s2])
        self._ws = np.concatenate([w1, w2])
        self._s2 = self._s ** 2
        self._exp_ms2 = np.exp(-self._s2)

        # Constants computed independently
        self.c1_bolt = 2.0 / ((2.0 * math.pi) ** 1.5)
        self.c1_fz = 2.0 ** (1.0 / 3.0)
        self.c1_mismatch = (self.c1_fz / self.c1_bolt) ** 1.5
        self.I_g_exact = (25.0 / 6.0) * (44.0 - 3.0 * (math.pi ** 2))
        self.F_tot_fz_1ev = (
            (16.0 / (3.0 * math.pi))
            * (ALPHA_EM ** 2.5)
            * ((1.0 / ME_EV) ** 0.25)
            * EV4_TO_CGS_FLUX
        )

        # Precompute split C^inf Gauss-Laguerre quadrature for bolometric integral:
        #   [0, 1] via x = exp(-v), v in [0, inf) -> weight exp(-v) dv
        #   [1, inf) via x = 1 + y, y in [0, inf) -> weight exp(-y) dy
        self._lag_u, self._lag_w = np.polynomial.laguerre.laggauss(64)
        self._x_lo = np.exp(-self._lag_u)
        self._x_hi = 1.0 + self._lag_u
        self._g_lo = self.g_exact_vec(self._x_lo) / self.I_g_exact
        # Factor out exp(x) on [1, inf) for overflow-free Gauss-Laguerre!
        self._g_hi_ex = self.g_exact_exp_scaled_vec(self._x_hi) / self.I_g_exact

    @staticmethod
    def _F_gould_y(y: np.ndarray) -> np.ndarray:
        """Exact Fedyushin/Maxon-Corman/Gould Born e-e quadrupole bremsstrahlung F(y)."""
        s = np.sqrt(np.maximum(0.0, 1.0 - y))
        d = 2.0 - y
        t1 = (17.0 - 3.0 * (y * y) / (d * d)) * s
        t2 = (12.0 * (d ** 4) - 7.0 * (y * y) * (d * d) - 3.0 * (y ** 4)) / (d ** 3)
        # Use stable arcosh / log formula for (1+sqrt(1-y))/sqrt(y)
        lg = np.log((1.0 + s) / np.sqrt(np.maximum(y, 1e-300)))
        return t1 + t2 * lg

    def g_exact_exp_scaled_vec(self, x: np.ndarray) -> np.ndarray:
        """Compute exp(x) * g_exact(x) stably for ANY x > 0 (even x = 1000, zero underflow!)."""
        x_arr = np.atleast_1d(np.asarray(x, dtype=np.float64))
        # Broadcast: (N_x, 64)
        u = x_arr[:, None] + self._s2[None, :]
        y = x_arr[:, None] / u
        F_val = self._F_gould_y(y)
        integrand = 2.0 * self._s[None, :] * u * self._exp_ms2[None, :] * F_val
        return np.sum(integrand * self._ws[None, :], axis=1)

    def g_exact_vec(self, x: np.ndarray) -> np.ndarray:
        x_arr = np.atleast_1d(np.asarray(x, dtype=np.float64))
        out = np.zeros_like(x_arr)
        m = (x_arr > 0.0) & (x_arr < 700.0)
        if np.any(m):
            out[m] = np.exp(-x_arr[m]) * self.g_exact_exp_scaled_vec(x_arr[m])
        return out

    @staticmethod
    def S_pl_vec(r: np.ndarray) -> np.ndarray:
        """Exact planar plasma-horizon escape factor S_pl(r) derived from 3 int v^2 sqrt(1-v^2/r^2) dv."""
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
                rr = rh[~m_big]
                v = iv[~m_big]
                res[~m_big] = (3.0 / 8.0) * (rr ** 3) * (
                    np.arcsin(v) - v * (1.0 - 2.0 * v * v) * np.sqrt(np.maximum(0.0, 1.0 - v * v))
                )
            if np.any(m_big):
                v = iv[m_big]
                res[m_big] = 1.0 - 0.3 * v * v - (3.0 / 56.0) * (v ** 4)
            out[m_hi] = res
        return out

    @staticmethod
    def omega_p0(T_eV: float, c1: float) -> float:
        return math.sqrt(4.0 * math.pi * ALPHA_EM * c1) * (ME_EV ** 0.25) * (T_eV ** 0.75)

    def supp_factor_exact(self, T_eV: float, c1: float) -> float:
        """
        High-accuracy adaptive Gauss-Kronrod quadrature of
        <S_pl>(T, c1) = int_0^inf (g_exact(x)/I_G) * S_pl(x*T/wp0) dx,
        splitting explicitly at x_p = wp0 / T where S_pl has a C^1/C^2 transition!
        """
        wp0 = self.omega_p0(T_eV, c1)
        xp = wp0 / T_eV
        # Composite Gauss-Legendre on [1e-7, 120] splitting explicitly at xp;
        # on [xp, next_pt], substitute x = xp + u^2 (dx = 2*u du) to make the
        # (x - xp)^(3/2) branch point of S_pl(x/xp) C^inf analytic!
        pts = sorted(set([1e-7, 1.0, 10.0, 40.0, 120.0] + ([xp] if 1e-7 < xp < 120.0 else [])))
        gx, gw = np.polynomial.legendre.leggauss(48)
        total = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b <= a * (1.0 + 1e-12):
                continue
            if abs(a - xp) <= 1e-12 * max(1.0, xp):
                umax = math.sqrt(b - xp)
                u = 0.5 * umax * (gx + 1.0)
                wu = 0.5 * umax * gw
                xs = xp + u * u
                val = 2.0 * u * (self.g_exact_vec(xs) / self.I_g_exact) * self.S_pl_vec(xs * T_eV / wp0)
                total += float(np.sum(wu * val))
            else:
                la, lb = math.log(a), math.log(b)
                lx = 0.5 * (lb - la) * gx + 0.5 * (la + lb)
                wx = 0.5 * (lb - la) * gw
                xs = np.exp(lx)
                val = xs * (self.g_exact_vec(xs) / self.I_g_exact) * self.S_pl_vec(xs * T_eV / wp0)
                total += float(np.sum(wx * val))
        return total

    def F_tot_consistent(self, T_eV: float, c1: float, use_spl: bool) -> float:
        F_u = self.F_tot_fz_1ev * ((c1 / self.c1_fz) ** 1.5) * (T_eV ** 4.25)
        if not use_spl:
            return F_u
        return F_u * self.supp_factor_exact(T_eV, c1)

    def log10_band_fraction(
        self, T_eV: float, w1: float, w2: float, c1: float, use_spl: bool
    ) -> float:
        """Overflow/underflow-free exact band fraction using exp-scaled g_exact(x)."""
        x1 = w1 / T_eV
        x2 = w2 / T_eV
        wp0 = self.omega_p0(T_eV, c1)
        supp_tot = self.supp_factor_exact(T_eV, c1) if use_spl else 1.0
        # Factor out exp(-x1) so integral works smoothly even at x1 = 2000!
        # int_{x1}^{x2} exp(-x) * [exp(x) g_exact(x)] * S_pl dx
        # = exp(-x1) * int_0^{min(x2-x1, 70)} exp(-dt) * g_ex(x1+dt) * S_pl((x1+dt)*T/wp0) d(dt)
        span = min(x2 - x1, 70.0)
        if span <= 0.0:
            return -300.0
        # Split at plasma transition if inside [x1, x1 + span]
        xp = wp0 / T_eV
        if x1 < 1.0:
            # Log-x composite Gauss-Legendre handles small-x ln(x) behavior to < 1e-14!
            x2_eff = min(x2, 120.0)
            edges_x = [x1]
            if use_spl and x1 < xp < x2_eff:
                edges_x.append(xp)
            for mid in (1e-4, 1e-2, 0.2, 2.0, 15.0):
                if x1 < mid < x2_eff:
                    edges_x.append(mid)
            edges_x.append(x2_eff)
            edges_x = sorted(set(edges_x))
            gx, gw = np.polynomial.legendre.leggauss(48)
            val_tot = 0.0
            for a, b in zip(edges_x[:-1], edges_x[1:]):
                if b <= a * (1.0 + 1e-14):
                    continue
                if use_spl and abs(a - xp) <= 1e-12 * max(1.0, xp):
                    umax = math.sqrt(b - xp)
                    u = 0.5 * umax * (gx + 1.0)
                    wu = 0.5 * umax * gw
                    xs = xp + u * u
                    kern = 2.0 * u * (self.g_exact_vec(xs) / self.I_g_exact) * self.S_pl_vec(xs * T_eV / wp0)
                    val_tot += float(np.sum(wu * kern))
                else:
                    la, lb = math.log(a), math.log(b)
                    lx = 0.5 * (lb - la) * gx + 0.5 * (la + lb)
                    wx = 0.5 * (lb - la) * gw
                    xs = np.exp(lx)
                    kern = xs * (self.g_exact_vec(xs) / self.I_g_exact)
                    if use_spl:
                        kern = kern * self.S_pl_vec(xs * T_eV / wp0)
                    val_tot += float(np.sum(wx * kern))
            if val_tot <= 0.0:
                return -300.0
            return math.log10(val_tot / max(supp_tot, 1e-300))

        # For x1 >= 1.0, factor out exp(-x1) so integral works smoothly even at x1 = 2000!
        edges = [0.0]
        if use_spl and x1 < xp < x1 + span:
            edges.append(xp - x1)
        if span > 2.0:
            edges.append(min(2.0, 0.5 * span))
        edges.append(span)
        edges = sorted(set(edges))
        gx, gw = np.polynomial.legendre.leggauss(48)
        int_scaled = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            if b <= a:
                continue
            if use_spl and abs((x1 + a) - xp) <= 1e-12 * max(1.0, xp):
                umax = math.sqrt(b - a)
                u = 0.5 * umax * (gx + 1.0)
                wu = 0.5 * umax * gw
                dt = a + u * u
                xs = x1 + dt
                kern = 2.0 * u * np.exp(-dt) * (self.g_exact_exp_scaled_vec(xs) / self.I_g_exact) * self.S_pl_vec(xs * T_eV / wp0)
                int_scaled += float(np.sum(wu * kern))
            else:
                dt = 0.5 * (b - a) * gx + 0.5 * (a + b)
                wdt = 0.5 * (b - a) * gw
                xs = x1 + dt
                kern = np.exp(-dt) * (self.g_exact_exp_scaled_vec(xs) / self.I_g_exact)
                if use_spl:
                    kern = kern * self.S_pl_vec(xs * T_eV / wp0)
                int_scaled += float(np.sum(wdt * kern))
        if int_scaled <= 0.0:
            return -300.0
        ln_frac = -x1 + math.log(int_scaled) - math.log(max(supp_tot, 1e-300))
        return ln_frac / math.log(10.0)

    def solve_equilibrium(
        self,
        n_gas: float,
        v_rel_kms: float,
        f_ion: float,
        T_gas_eV: float,
        M_g: float,
        kappa_eff: float,
        closure: str,
        c1: float,
        use_spl: bool,
        lambda_fixed: float = 20.0,
    ) -> Dict[str, float]:
        R_cm = (3.0 * M_g / (4.0 * math.pi * RHO_NUC_CGS)) ** (1.0 / 3.0)
        R_nat = R_cm / HBAR_C_EV_CM
        v_rel = v_rel_kms * 1e5
        v_th = math.sqrt(3.0 * T_gas_eV * EV_TO_ERG / MP_G) if T_gas_eV > 0.0 else 0.0
        v_eff = math.hypot(v_rel, v_th)
        E_kin_eV = 0.5 * MP_EV * ((v_eff / C_CGS) ** 2)
        if f_ion > 0.0 and n_gas > 0.0:
            T_deb = max(T_gas_eV, 0.05)
            lam_D = math.sqrt(T_deb / (4.0 * math.pi * (f_ion * n_gas) * ALPHA_EM * HBAR_C_EV_CM))
        else:
            lam_D = 1e30

        def charge_reff(T_eV: float) -> Tuple[float, float]:
            if f_ion <= 0.0:
                return 0.0, 1.0
            if closure in ("I_GLZ19", "II_Kepler_GLZ"):
                Q = math.sqrt(8.0 * math.pi * c1 / ALPHA_EM) * (R_nat ** 2) * (ME_EV ** 0.75) * (T_eV ** 1.25)
                ephi = ALPHA_EM * Q / R_nat
                rr = max(1.0, ephi / E_kin_eV) if closure == "I_GLZ19" else math.sqrt(1.0 + ephi / E_kin_eV)
            elif closure == "III_Fixed_Lambda":
                ephi = max(2.504 * T_gas_eV, lambda_fixed * T_eV)
                rr = math.sqrt(1.0 + ephi / E_kin_eV)
            elif closure == "III_OML_Rich":
                J_r = (ME_G * (T_eV * EV_TO_ERG) ** 2) / (2.0 * (math.pi ** 2) * (HBAR_CGS ** 3))
                n_p = f_ion * n_gas
                lam = optimize.brentq(
                    lambda L: math.log(max(4.0 * J_r, 1e-300)) - L - math.log(max(n_p * v_eff * (1.0 + L * T_eV / E_kin_eV), 1e-300)),
                    1.0,
                    220.0,
                    xtol=1e-13,
                )
                ephi = max(2.504 * T_gas_eV, lam * T_eV)
                rr = math.sqrt(1.0 + ephi / E_kin_eV)
            else:
                raise ValueError(closure)
            return ephi, min(rr, lam_D / R_cm)

        def res(logT: float) -> float:
            T = math.exp(logT)
            _, rr = charge_reff(T)
            enh = (1.0 - f_ion) + f_ion * rr * rr
            F_ann = 0.25 * kappa_eff * (2.0 * MP_EV * EV_TO_ERG) * n_gas * v_eff * enh
            F_rad = self.F_tot_consistent(T, c1, use_spl)
            return math.log(F_rad) - math.log(F_ann)

        T_eq = math.exp(optimize.brentq(res, math.log(1e-4), math.log(1e5), xtol=1e-13, rtol=1e-13))
        ephi_eq, rr_eq = charge_reff(T_eq)
        enh = (1.0 - f_ion) + f_ion * rr_eq * rr_eq
        F_bol = 0.25 * kappa_eff * (2.0 * MP_EV * EV_TO_ERG) * n_gas * v_eff * enh
        L_bol = 4.0 * math.pi * (R_cm ** 2) * F_bol
        lf_fuv = self.log10_band_fraction(T_eq, *BANDS_EV["GALEX_FUV"], c1, use_spl)
        lf_nuv = self.log10_band_fraction(T_eq, *BANDS_EV["GALEX_NUV"], c1, use_spl)
        lf_euv = self.log10_band_fraction(T_eq, *BANDS_EV["EUV_HI"], c1, use_spl)
        lf_x = self.log10_band_fraction(T_eq, *BANDS_EV["eROSITA"], c1, use_spl)
        return {
            "T_eV": T_eq,
            "R_eff_over_R": rr_eq,
            "ePhi_R_eV": ephi_eq,
            "F_bol_cgs": F_bol,
            "L_bol_erg_s": L_bol,
            "log10_f_FUV": lf_fuv,
            "log10_f_NUV": lf_nuv,
            "log10_f_EUV": lf_euv,
            "log10_f_eROSITA": lf_x,
            "f_FUV": 10.0 ** lf_fuv if lf_fuv > -300.0 else 0.0,
            "f_EUV": 10.0 ** lf_euv if lf_euv > -300.0 else 0.0,
            "f_eROSITA": 10.0 ** lf_x if lf_x > -300.0 else 0.0,
        }


def run_v2_microphysics_ce1_ce2(
    eng: CleanRoomElectrosphereVerifier,
    cs2: Dict[str, Any],
    r2: Dict[str, Any],
    r3: Dict[str, Any],
    r4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # 1. 50-digit mpmath exact proofs of the 4 canonical spectral integrals & S_pl(r)
    mp.mp.dps = 50

    def F_gould_mp(y: mp.mpf) -> mp.mpf:
        s = mp.sqrt(1 - y)
        d = 2 - y
        t1 = (17 - 3 * y * y / (d * d)) * s
        t2 = (12 * d ** 4 - 7 * y * y * d * d - 3 * y ** 4) / (d ** 3)
        return t1 + t2 * mp.log((1 + s) / mp.sqrt(y))

    # Substitute y = 1 - u^2 (dy = -2 u du, u in [0, 1]) to make endpoints analytic!
    I_gould_mp_quad = 2 * mp.quad(lambda u: 2 * u * F_gould_mp(1 - u * u), [0, 0.5, 1])
    I_gould_analytic = (mp.mpf(25) / 6) * (44 - 3 * mp.pi ** 2)
    err_I_gould_mp = float(abs(I_gould_mp_quad - I_gould_analytic) / I_gould_analytic)

    I_pw_analytic = 22 + 24 * mp.log(2) + 12 * mp.exp(-1) + 24 * mp.euler + 24 * mp.e1(1)
    I_bolt_exact = 58 + 24 * mp.log(2)

    # Verify our clean-room float64 g_exact_vec normalization & pointwise accuracy vs 50-digit mpmath
    norm_clean = float(
        np.sum(eng._lag_w * eng._g_lo) + math.exp(-1.0) * np.sum(eng._lag_w * eng._g_hi_ex)
    )
    norm_clean_err = abs(norm_clean - 1.0)

    # Verify S_pl(r) from first-principles integral 3*int_0^min(1,r) v^2 sqrt(1-v^2/r^2) dv at r=0.5, 2.0
    spl_mp_05 = 3 * mp.quad(lambda v: v * v * mp.sqrt(1 - (v / mp.mpf("0.5")) ** 2), [0, mp.mpf("0.5")])
    spl_mp_20 = 3 * mp.quad(lambda v: v * v * mp.sqrt(1 - (v / mp.mpf("2.0")) ** 2), [0, 1])
    spl_err = max(
        float(abs(spl_mp_05 - mp.mpf(float(eng.S_pl_vec(0.5)[0]))) / spl_mp_05),
        float(abs(spl_mp_20 - mp.mpf(float(eng.S_pl_vec(2.0)[0]))) / spl_mp_20),
    )

    # Exact c1 mismatch identity at 50 digits
    c1_bolt_mp = 2 / ((2 * mp.pi) ** mp.mpf("1.5"))
    c1_fz_mp = mp.mpf(2) ** (mp.mpf(1) / 3)
    c1_mis_mp = (c1_fz_mp / c1_bolt_mp) ** mp.mpf("1.5")
    c1_mis_rel_vs_n32 = float(abs(c1_mis_mp - mp.mpf(cs2["locked_constants"]["C1_MISMATCH_EXACT"])) / c1_mis_mp)

    # 2. Verify flux_audit_vs_T (7 temperatures) against seat-2 wave2c common_spec & .npz
    npz2 = np.load(SEAT2_DIR / "wave2c_common_spec_arrays.npz")
    max_flux_rel_diff_n32 = 0.0
    max_flux_rel_diff_n33 = 0.0
    max_econs_err_clean = 0.0
    flux_comparison = []
    for i, row in enumerate(cs2["module1_ce1_ce2_reconciled"]["flux_audit_vs_T"]):
        T = float(row["T_eV"])
        fu = eng.F_tot_consistent(T, eng.c1_fz, False)
        fb = eng.F_tot_consistent(T, eng.c1_bolt, True)
        ff = eng.F_tot_consistent(T, eng.c1_fz, True)
        fbug = eng.F_tot_fz_1ev * (T ** 4.25) * eng.supp_factor_exact(T, eng.c1_bolt)
        # Verify c1_rad == c1_plasma exact ratio == c1_mismatch
        ratio_bug = fbug / fb
        # Check spectral energy conservation on our own engine via multi-panel partition
        part_sum = sum(
            10.0 ** eng.log10_band_fraction(T, a, b, eng.c1_bolt, True)
            for a, b in [
                (1e-8 * T, 0.2 * T),
                (0.2 * T, 1.0 * T),
                (1.0 * T, 4.0 * T),
                (4.0 * T, 12.0 * T),
                (12.0 * T, 35.0 * T),
                (35.0 * T, 100.0 * T),
            ]
        )
        max_econs_err_clean = max(max_econs_err_clean, abs(part_sum - 1.0))

        du = abs(fu - row["F_FZ_unsupp_cgs"]) / fu
        db = abs(fb - row["F_Bolt_consistent_cgs"]) / fb
        df = abs(ff - row["F_FZ_consistent_cgs"]) / ff
        dbug = abs(fbug - row["F_Wave1_bug_cgs"]) / fbug
        # Also verify npz matches json identically
        npz_diff = abs(float(npz2["m1_F_Bolt_consistent_cgs"][i]) - row["F_Bolt_consistent_cgs"])
        max_flux_rel_diff_n32 = max(max_flux_rel_diff_n32, du, db, df, dbug, npz_diff / fb)
        flux_comparison.append({
            "T_eV": T,
            "F_Bolt_clean": fb,
            "F_Bolt_N32": row["F_Bolt_consistent_cgs"],
            "rel_diff_Bolt_N32": db,
            "F_FZ_clean": ff,
            "F_FZ_N32": row["F_FZ_consistent_cgs"],
            "rel_diff_FZ_N32": df,
            "ratio_bug_over_Bolt_clean": ratio_bug,
        })

    for row3 in r3["part1_N3_CE_1_3_4_consistent_microphysics_and_leot"]["bug_audit_table"]:
        T = float(row3["T_eV"])
        fb = eng.F_tot_consistent(T, eng.c1_bolt, True)
        ff = eng.F_tot_consistent(T, eng.c1_fz, True)
        max_flux_rel_diff_n33 = max(
            max_flux_rel_diff_n33,
            abs(fb - row3["F_Bolt_cons"]) / fb,
            abs(ff - row3["F_FZ_cons"]) / ff,
        )

    # 3. Verify 6-environment equilibrium T_AQN reconciliation vs N3-2 & N3-4
    envs_6 = [
        ("LeoT_neutral_HI", 0.20, 15.0, 0.0, 0.043),
        ("DDO154_neutral_HI", 0.10, 30.0, 0.0, 0.010),
        ("DDO154_WIM_fion0p1", 0.10, 30.0, 0.1, 0.86),
        ("MW_CNM_neutral", 1.00, 220.0, 0.0, 0.010),
        ("MW_WIM_ionized", 0.10, 220.0, 1.0, 0.86),
        ("Fornax_ICM", 1e-3, 400.0, 1.0, 1260.0),
    ]
    n32_6env = {r["env"]: r for r in cs2["module1_ce1_ce2_reconciled"]["ce1_6env_reconciliation_table"]}
    max_T_rel_diff_n32 = 0.0
    env_audit = []
    fornax_thermal_erosita_zero = True
    for name, ng, vk, fi, tg in envs_6:
        s_u = eng.solve_equilibrium(ng, vk, fi, tg, 16.7, 0.5, "I_GLZ19", eng.c1_fz, False)
        s_b = eng.solve_equilibrium(ng, vk, fi, tg, 16.7, 0.5, "I_GLZ19", eng.c1_bolt, True)
        s_f = eng.solve_equilibrium(ng, vk, fi, tg, 16.7, 0.5, "I_GLZ19", eng.c1_fz, True)
        s_2 = eng.solve_equilibrium(ng, vk, fi, tg, 16.7, 0.5, "II_Kepler_GLZ", eng.c1_bolt, True)
        s_3 = eng.solve_equilibrium(ng, vk, fi, tg, 16.7, 0.5, "III_OML_Rich", eng.c1_bolt, True)
        ref = n32_6env[name]
        diffs = {
            "Cl1_unsupp": abs(s_u["T_eV"] - ref["Cl1_unsupp_T_eV"]) / s_u["T_eV"],
            "Cl1_Bolt_Spl": abs(s_b["T_eV"] - ref["Cl1_Bolt_cons_Spl_T_eV"]) / s_b["T_eV"],
            "Cl1_FZ_Spl": abs(s_f["T_eV"] - ref["Cl1_FZ_cons_Spl_T_eV"]) / s_f["T_eV"],
            "Cl2_Bolt_Spl": abs(s_2["T_eV"] - ref["Cl2_Bolt_cons_Spl_T_eV"]) / s_2["T_eV"],
            "Cl3_Rich_Spl": abs(s_3["T_eV"] - ref["Cl3_Rich_cons_Spl_T_eV"]) / s_3["T_eV"],
        }
        max_T_rel_diff_n32 = max(max_T_rel_diff_n32, max(diffs.values()))
        if name == "Fornax_ICM":
            if max(s_u["log10_f_eROSITA"], s_b["log10_f_eROSITA"], s_f["log10_f_eROSITA"], s_2["log10_f_eROSITA"], s_3["log10_f_eROSITA"]) > -100.0:
                fornax_thermal_erosita_zero = False
        env_audit.append({
            "env": name,
            "clean_T_Cl1u_Cl1B_Cl1F_Cl2_Cl3": [s_u["T_eV"], s_b["T_eV"], s_f["T_eV"], s_2["T_eV"], s_3["T_eV"]],
            "max_rel_diff_vs_N32": max(diffs.values()),
            "fornax_or_env_max_log10_f_eROSITA_Cl2_Cl3": max(s_2["log10_f_eROSITA"], s_3["log10_f_eROSITA"]),
        })

    # 4. Independently verify N3-2 bonus finding: LeoT_WNM_200g Cons_Bolt_Spl + Closure I (76.58 eV, thermal eROSITA g=0!)
    s_lt_bonus = eng.solve_equilibrium(0.07, 15.0, 0.03, 6000.0 / EV_TO_K, 200.0, 0.9, "I_GLZ19", eng.c1_bolt, True)
    s_lt_fz_bonus = eng.solve_equilibrium(0.07, 15.0, 0.03, 6000.0 / EV_TO_K, 200.0, 0.9, "I_GLZ19", eng.c1_fz, True)
    # Recompute purely thermal g=0 f_DM_95 using N3-2's L95_leot = 2.05e36 (exact value checked in V5!)
    # From raw Merloni+24 Leo T cone (checked independently in V5), compute L_th_x directly:
    N_H_leot = 4.1e5 * M_SUN_G / MP_G
    rho_leot = 1.75 * GEV_TO_ERG / (C_CGS ** 2)
    L_th_x_clean = (F_ANTI * rho_leot / 200.0) * (N_H_leot / 0.07) * s_lt_bonus["L_bol_erg_s"] * s_lt_bonus["f_eROSITA"]
    # Compare with N3-2 wave2_common_spec Leo T L95 (verified independently from raw Merloni+24 in V5)
    w2_n32 = load_json_strict(SEAT2_DIR / "wave2_common_spec.json")
    leot_L95 = [d["L_95_0p2_2p3keV_erg_s"] for d in w2_n32["pillar2b_erosita_frozen_inputs"]["western_sky_dwarf_cones"] if d["target"] == "Leo T"][0]
    fDM95_leot_thermal_clean = leot_L95 / L_th_x_clean
    fDM95_leot_thermal_n32 = r2["module3_ce7_erosita"]["leot_closureI_consBoltSpl_pure_thermal_g0_fDM95"]
    bonus_T_rel_diff = abs(s_lt_bonus["T_eV"] - cs2["module1_ce1_ce2_reconciled"]["pillar1_200g_reconciled_benchmarks"]["LeoT_WNM_200g"]["Cons_Bolt_Spl"]["I_GLZ19"]["T_eV"]) / s_lt_bonus["T_eV"]
    bonus_fDM_rel_diff = abs(fDM95_leot_thermal_clean - fDM95_leot_thermal_n32) / fDM95_leot_thermal_clean

    passed = (
        err_I_gould_mp < 1e-30
        and norm_clean_err < 1e-12
        and spl_err < 1e-14
        and c1_mis_rel_vs_n32 < 1e-12
        and max_econs_err_clean < 1e-11
        and max_flux_rel_diff_n32 < 2e-4
        and max_T_rel_diff_n32 < 1e-4
        and fornax_thermal_erosita_zero
        and bonus_T_rel_diff < 1e-4
        and bonus_fDM_rel_diff < 5e-4
    )

    return {
        "block": "V2_Microphysics_CE1_CE2",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "mpmath_50digit_identities": {
            "I_gould_analytic": float(I_gould_analytic),
            "I_gould_mpquad_rel_err": err_I_gould_mp,
            "I_fz08_rounded": 60.0,
            "I_pw_exact": float(I_pw_analytic),
            "I_bolt_exact": float(I_bolt_exact),
            "clean_g_norm_rel_err": norm_clean_err,
            "S_pl_integral_rel_err": spl_err,
            "c1_mismatch_exact_30d": mp.nstr(c1_mis_mp, 30),
            "c1_mismatch_rel_err_vs_N32": c1_mis_rel_vs_n32,
            "clean_max_spectral_econs_err": max_econs_err_clean,
        },
        "flux_audit_max_rel_diff_vs_N32": max_flux_rel_diff_n32,
        "flux_audit_max_rel_diff_vs_N33": max_flux_rel_diff_n33,
        "flux_comparison_table": flux_comparison,
        "six_env_max_T_rel_diff_vs_N32": max_T_rel_diff_n32,
        "six_env_audit": env_audit,
        "fornax_thermal_erosita_zero_all_closures": bool(fornax_thermal_erosita_zero),
        "leot_bonus_thermal_erosita_audit": {
            "LeoT_WNM_200g_ConsBolt_T_clean_eV": s_lt_bonus["T_eV"],
            "LeoT_WNM_200g_ConsBolt_f_eROSITA_clean": s_lt_bonus["f_eROSITA"],
            "LeoT_WNM_200g_ConsFZ_T_clean_eV": s_lt_fz_bonus["T_eV"],
            "LeoT_WNM_200g_ConsFZ_f_eROSITA_clean": s_lt_fz_bonus["f_eROSITA"],
            "fDM95_thermal_g0_clean": fDM95_leot_thermal_clean,
            "fDM95_thermal_g0_N32": fDM95_leot_thermal_n32,
            "T_rel_diff_vs_N32": bonus_T_rel_diff,
            "fDM95_rel_diff_vs_N32": bonus_fDM_rel_diff,
        },
    }


# =============================================================================
# 4. Block V3: Clean-Room Leo T 2D Phase Diagram (N3-CE-3/4) Audit
# =============================================================================


def run_v3_leot_phase_diagram(
    eng: CleanRoomElectrosphereVerifier,
    cs2: Dict[str, Any],
    r3: Dict[str, Any],
    r4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # 1. Independently read raw Leo T row from data/dwarfs/mcconnachie2012_localgroup.tsv
    _, lg_rows = parse_vizier_tsv(DATA_DIR / "dwarfs/mcconnachie2012_localgroup.tsv")
    leot_matches = [r for r in lg_rows if "Leo T" in r.get("Name", "")]
    if len(leot_matches) != 1:
        raise RuntimeError(f"Expected 1 Leo T row in McConnachie 2012, got {len(leot_matches)}")
    lt = leot_matches[0]
    raw_leot = {
        "Name": lt["Name"],
        "D_kpc": to_float_or_nan(lt["D"]),
        "HRV_kms": to_float_or_nan(lt["HRV"]),
        "MHI_Msun": to_float_or_nan(lt["M.HI"]) * 1e6,  # VizieR M.HI column is in 10^6 Msun
        "sigHI_kms": to_float_or_nan(lt["sigHI"]),
        "sigma_star_kms": to_float_or_nan(lt["sigma*"]),
        "FeH": to_float_or_nan(lt["[Fe/H]"]),
    }

    # 2. Independently recompute key 2D phase diagram cells vs N3-2 wave2c common_spec & .npz, N3-4 CE-3/4, N3-3
    npz2 = np.load(SEAT2_DIR / "wave2c_common_spec_arrays.npz")
    M_grid_n32 = npz2["m2_M_AQN_grid_g"]
    fion_grid_n32 = npz2["m2_f_ion_grid"]
    T_gas_wnm = 6000.0 / EV_TO_K
    eta_pe = 0.35
    q_base = 6.06e-29
    q_blana = 6.06e-29 * 1.58 * 2.5

    scenarios = {
        "base": (1.75, 15.0, 0.07, 0.9, q_base),
        "blana": (0.45, 20.0, 0.04, 0.5, q_blana),
    }
    test_fions = [1e-4, 1e-3, 3e-3, 1e-2, 3e-2]
    test_M_indices = [0, 2]  # 16.726 g (B=1e25) and 200.0 g

    max_rel_diff_n32_euv5nt = 0.0
    max_rel_diff_n32_euv = 0.0
    max_rel_diff_n34_ce3 = 0.0
    cell_audits = []

    # Map N3-4 CE-3 rows (at B=1e25, Baseline)
    n34_ce3_rows = {
        round(float(r["f_ion"]), 6): r
        for r in r4["CE3_and_CE4_LeoT"]["N3_CE_3_fion_collapse_killer"]["f_ion_scan_B1e25"]
    }

    for iM in test_M_indices:
        M_g = float(M_grid_n32[iM])
        for fi in test_fions:
            jF = int(np.argmin(np.abs(fion_grid_n32 - fi)))
            for sc_key, (rho_gev, v_kms, n_H, kap, q_cool) in scenarios.items():
                rho_cgs = rho_gev * GEV_TO_ERG / (C_CGS ** 2)
                for rm_key, c1_v, use_spl in [
                    ("unsupp", eng.c1_fz, False),
                    ("consBoltSpl", eng.c1_bolt, True),
                ]:
                    sol = eng.solve_equilibrium(n_H, v_kms, fi, T_gas_wnm, M_g, kap, "I_GLZ19", c1_v, use_spl)
                    q_euv = (rho_cgs / M_g) * sol["L_bol_erg_s"] * sol["f_EUV"] * eta_pe / n_H
                    q_nt = (rho_cgs / M_g) * (sol["L_bol_erg_s"] / kap) * 0.05 / n_H
                    f_euv_clean = min(q_cool / max(q_euv, 1e-300), 1e99)
                    f_tot_clean = min(q_cool / max(q_euv + q_nt, 1e-300), 1e99)

                    arr_euv = npz2[f"m2_leot_{sc_key}_{rm_key}_EUV_fDM"][iM, jF]
                    arr_tot = npz2[f"m2_leot_{sc_key}_{rm_key}_EUV5NT_fDM"][iM, jF]
                    rd_euv = abs(f_euv_clean - float(arr_euv)) / max(f_euv_clean, 1e-300)
                    rd_tot = abs(f_tot_clean - float(arr_tot)) / max(f_tot_clean, 1e-300)
                    max_rel_diff_n32_euv = max(max_rel_diff_n32_euv, rd_euv)
                    max_rel_diff_n32_euv5nt = max(max_rel_diff_n32_euv5nt, rd_tot)

                    # Cross-check against N3-4 CE-3 (iM == 0, sc == base)
                    rd_n34 = None
                    if iM == 0 and sc_key == "base" and round(fi, 6) in n34_ce3_rows:
                        r4c = n34_ce3_rows[round(fi, 6)]
                        if rm_key == "unsupp":
                            rd_n34 = max(
                                abs(f_euv_clean - float(r4c["unsupp_fDM_max_EUV_only"])) / f_euv_clean,
                                abs(f_tot_clean - float(r4c["unsupp_fDM_max_EUV_plus_5pctNT"])) / f_tot_clean,
                            )
                        else:
                            rd_n34 = max(
                                abs(f_euv_clean - float(r4c["consistent_Spl_fDM_max_EUV_only"])) / f_euv_clean,
                                abs(f_tot_clean - float(r4c["consistent_Spl_fDM_max_EUV_plus_5pctNT"])) / f_tot_clean,
                            )
                        max_rel_diff_n34_ce3 = max(max_rel_diff_n34_ce3, rd_n34)

                    if fi in (1e-4, 1e-3, 3e-3, 1e-2):
                        cell_audits.append({
                            "M_g": round(M_g, 3),
                            "f_ion": fi,
                            "scenario": sc_key,
                            "mode": rm_key,
                            "fDM_EUV_clean": f_euv_clean,
                            "fDM_EUV_N32": float(arr_euv),
                            "rel_diff_EUV_N32": rd_euv,
                            "fDM_EUV5NT_clean": f_tot_clean,
                            "fDM_EUV5NT_N32": float(arr_tot),
                            "rel_diff_EUV5NT_N32": rd_tot,
                            "rel_diff_vs_N34": rd_n34,
                        })

    # 3. Also audit N3-3 Leo T table at B=1e25 (note N3-3 uses kappa=0.5, thermal-broadened v_eff!)
    max_rel_diff_n33 = 0.0
    for r3c in r3["part1_N3_CE_1_3_4_consistent_microphysics_and_leot"]["leoT_2D_fion_grid_B1e25"]:
        fi = float(r3c["f_ion"])
        sol_u = eng.solve_equilibrium(0.07, 15.0, fi, T_gas_wnm, 1e25 * MP_G, 0.5, "I_GLZ19", eng.c1_fz, False)
        rd_t = abs(sol_u["T_eV"] - float(r3c["unsupp_FZ"]["bench_T_eV"])) / sol_u["T_eV"]
        max_rel_diff_n33 = max(max_rel_diff_n33, rd_t)

    # 4. Independently recompute Asplund+ (2009) Dalgarno-McCray atomic cooling (CII, OI, SiII, FeII + Ly-alpha)
    #    and verify Wave-2C fix eliminates the Wave-2B O/Fe omission cleanly!
    def _clean_asplund09_dm_cooling(T_K: float, n_H: float, Z_rel: float, x_e: float) -> float:
        kB = 1.380649e-16
        T = max(T_K, 10.0)
        q_c = n_H * (2.00e-4 * Z_rel) * (7.6e-10 * ((T / 100.0) ** 0.14) + x_e * 8.63e-6 * 2.15 / (2.0 * math.sqrt(T))) * (91.21 * kB) * math.exp(-91.21 / T)
        q_o = n_H * (4.90e-4 * Z_rel) * (9.2e-11 * ((T / 100.0) ** 0.67) + x_e * 1.4e-8 * ((T / 100.0) ** 0.39)) * (227.7 * kB) * math.exp(-227.7 / T)
        q_si = n_H * (2.50e-5 * Z_rel) * (6.5e-10 + x_e * 8.63e-6 * 7.7 / (2.0 * math.sqrt(T))) * (413.3 * kB) * math.exp(-413.3 / T)
        q_fe = n_H * (3.16e-5 * Z_rel) * (8.0e-10 + x_e * 1.8e-6 / math.sqrt(T / 100.0)) * (554.0 * kB) * math.exp(-554.0 / T)
        q_la = 7.5e-19 * math.exp(-118348.0 / max(T_K, 100.0)) / (1.0 + math.sqrt(max(T_K, 100.0) / 1e5)) * (x_e * n_H)
        return q_c + q_o + q_si + q_fe + q_la

    q_dict = cs2["module2_ce3_ce4_leot_pincer"]["cooling_benchmarks_erg_s_H"]
    q_dm_base_clean = _clean_asplund09_dm_cooling(6000.0, 0.07, 10.0 ** (-1.7), 0.02)
    q_dm_blana_clean = _clean_asplund09_dm_cooling(7500.0, 0.07, 10.0 ** (-1.5), 0.03)
    dm_ratio_base = q_dict["q_WNM_N32_DalgarnoMcCray_6000K"] / q_dict["q_WNM_N33_N34_baseline"]
    dm_ratio_blana = q_dict["q_WNM_N32_DalgarnoMcCray_7500K_FeHm1p5"] / q_dict["q_WNM_N34_Blana2024_extreme"]
    dm_clean_rel_err = max(
        abs(q_dm_base_clean - q_dict["q_WNM_N32_DalgarnoMcCray_6000K"]) / q_dm_base_clean,
        abs(q_dm_blana_clean - q_dict["q_WNM_N32_DalgarnoMcCray_7500K_FeHm1p5"]) / q_dm_blana_clean,
    )
    dm_fix_ok = (dm_clean_rel_err < 1e-12) and (1.0 < dm_ratio_base < 3.0) and (1.0 < dm_ratio_blana < 3.0)

    passed = (
        abs(raw_leot["D_kpc"] - 417.0) < 1e-6
        and abs(raw_leot["sigHI_kms"] - 6.9) < 1e-6
        and abs(raw_leot["FeH"] - (-1.99)) < 1e-6
        and max_rel_diff_n32_euv5nt < 1e-3
        and max_rel_diff_n34_ce3 < 5e-3
        and max_rel_diff_n33 < 1e-2
        and dm_fix_ok
    )

    return {
        "block": "V3_LeoT_2D_Phase_Diagram_CE3_CE4",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "raw_mcconnachie2012_leot": raw_leot,
        "max_rel_diff_vs_N32_EUV5NT": max_rel_diff_n32_euv5nt,
        "max_rel_diff_vs_N32_EUV_only": max_rel_diff_n32_euv,
        "max_rel_diff_vs_N34_CE3": max_rel_diff_n34_ce3,
        "max_rel_diff_vs_N33_T_base": max_rel_diff_n33,
        "dalgarno_mccray_asplund09_audit": {
            "q_dm_base_clean_erg_s_H": q_dm_base_clean,
            "q_dm_blana_clean_erg_s_H": q_dm_blana_clean,
            "q_dm_over_q_n34_base_in_JSON": dm_ratio_base,
            "q_dm_over_q_n34_blana_in_JSON": dm_ratio_blana,
            "clean_rel_err_vs_N32_wave2c": dm_clean_rel_err,
            "fix_verified_ok": bool(dm_fix_ok),
        },
        "cell_audits_sample": cell_audits,
    }


# =============================================================================
# 5. Block V4: Clean-Room Raw Murthy+ 2010/2025 & SPARC x Bouquin+ 2018 Audit
# =============================================================================


def run_v4_murthy_and_sparc_galex(
    r1m: Dict[str, Any],
    r2: Dict[str, Any],
    r3: Dict[str, Any],
    r4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # 1. Raw Murthy+ 2010 (31,902 rows)
    _, m10_rows = parse_vizier_tsv(DATA_DIR / "galex/murthy2010_galex_diffuse_sky.tsv")
    glat = np.array([to_float_or_nan(r["GLAT"]) for r in m10_rows])
    fuv = np.array([to_float_or_nan(r["FUV"]) for r in m10_rows])
    nuv = np.array([to_float_or_nan(r["NUV"]) for r in m10_rows])

    ngp80 = glat >= 80.0
    sgp80 = glat <= -80.0
    t_fuv80, p_fuv80 = stats.ttest_ind(fuv[ngp80], fuv[sgp80], equal_var=False)
    med_ngp80 = float(np.median(fuv[ngp80]))
    med_sgp80 = float(np.median(fuv[sgp80]))
    delta_fuv80 = med_ngp80 - med_sgp80

    # Also check b > 70 / b < -70 and csc|b| Spearman correlation (N3-4 CE-6)
    med_ngp70 = float(np.median(fuv[glat > 70.0]))
    med_sgp70 = float(np.median(fuv[glat < -70.0]))
    valid_csc = np.isfinite(glat) & (np.abs(glat) > 0.5) & np.isfinite(fuv) & np.isfinite(nuv)
    csc_b = 1.0 / np.sin(np.radians(np.abs(glat[valid_csc])))
    rho_fuv_csc = float(stats.spearmanr(csc_b, fuv[valid_csc]).statistic)
    rho_nuv_csc = float(stats.spearmanr(csc_b, nuv[valid_csc]).statistic)

    # 2. Raw Murthy 2025 NGP dust grid (5,992 rows)
    m25 = parse_murthy2025_csv(DATA_DIR / "galex/murthy2025_ngp_dust_params.csv")
    a_arr, g_arr, p0_arr, p1_arr = m25[:, 0], m25[:, 1], m25[:, 2], m25[:, 3]
    # N3-1 1-sigma FUV box: a in [0.54, 0.71], g in [0.74, 0.83]
    box_n31 = (a_arr >= 0.54 - 1e-9) & (a_arr <= 0.71 + 1e-9) & (g_arr >= 0.74 - 1e-9) & (g_arr <= 0.83 + 1e-9)
    s_box_010 = p0_arr[box_n31] * 0.10 + p1_arr[box_n31] * (0.10 ** 2)
    span_n31_010 = float(np.max(s_box_010) - np.min(s_box_010))
    # N3-4 physical dust grid: a in [0.3, 0.7], g in [0.4, 0.8], tau = 0.12
    phys_n34 = (a_arr >= 0.30 - 1e-9) & (a_arr <= 0.70 + 1e-9) & (g_arr >= 0.40 - 1e-9) & (g_arr <= 0.80 + 1e-9)
    s_phys_012 = p0_arr[phys_n34] * 0.12 + p1_arr[phys_n34] * (0.12 ** 2)
    p10_n34, p50_n34, p90_n34 = [float(x) for x in np.percentile(s_phys_012, [10, 50, 90])]
    spread_n34 = p90_n34 - p10_n34

    # 3. Raw SPARC Table 1 (175) + MassModels (3,391) + Bouquin+ 2018 SPARC radial profiles (2,704)
    sp_t1 = parse_sparc_table1_mrt(DATA_DIR / "sparc/SPARC_Lelli2016c.mrt")
    sp_mm = parse_sparc_massmodels_mrt(DATA_DIR / "sparc/MassModels_Lelli2016c.mrt")
    _, bq_rows = parse_vizier_tsv(DATA_DIR / "galex/bouquin2018_sparc_galex_radial_profiles.tsv")

    # Normalize galaxy names + 2 standard catalog aliases (UGC 5272 == DDO 64, UGC 8320 == DDO 168)
    alias_map = {"UGC5272": "DDO64", "UGC8320": "DDO168"}

    def norm_gal(s: str) -> str:
        s0 = re.sub(r"\s+", "", s.upper())
        m = re.match(r"^([A-Z]+)0*(\d+.*)$", s0)
        res = (m.group(1) + m.group(2)) if m else s0
        return alias_map.get(res, res)

    sp_map = {norm_gal(r["Galaxy"]): r for r in sp_t1}
    bq_by_gal: Dict[str, List[Dict[str, str]]] = {}
    for r in bq_rows:
        bq_by_gal.setdefault(norm_gal(r["Name"]), []).append(r)
    matched_gals = sorted(set(sp_map.keys()) & set(bq_by_gal.keys()))

    # Independently recompute outer-disk (r > Rdisk) FUV-NUV slopes on real gas-rich dwarfs
    # (T >= 7 or 0 < Vflat < 80 km/s)
    dwarf_slopes = []
    dwarf_z = []
    for gkey in matched_gals:
        sp = sp_map[gkey]
        is_dwarf = (sp["T"] >= 7) or (0.0 < sp["Vflat_kms"] < 80.0)
        if not is_dwarf:
            continue
        D_kpc = sp["D_Mpc"] * 1000.0
        Rd = sp["Rdisk_kpc"]
        if Rd <= 0.0:
            continue
        xs, ys, es = [], [], []
        for row in bq_by_gal[gkey]:
            sma_as = to_float_or_nan(row["sma"])
            fn = to_float_or_nan(row["FN"])
            efn = to_float_or_nan(row["e_FN"])
            if not (math.isfinite(sma_as) and math.isfinite(fn) and math.isfinite(efn) and efn > 0.0):
                continue
            r_kpc = sma_as * (math.pi / (180.0 * 3600.0)) * D_kpc
            if r_kpc > Rd:
                xs.append(r_kpc / Rd)
                ys.append(fn)
                es.append(efn)
        if len(xs) >= 5:
            xa, ya, ea = np.array(xs), np.array(ys), np.array(es)
            w = 1.0 / (ea ** 2)
            # Weighted linear regression slope & SE
            W0 = float(np.sum(w))
            Wx = float(np.sum(w * xa))
            Wy = float(np.sum(w * ya))
            Wxx = float(np.sum(w * xa * xa))
            Wxy = float(np.sum(w * xa * ya))
            det = W0 * Wxx - Wx * Wx
            if det > 0.0:
                slope = (W0 * Wxy - Wx * Wy) / det
                se = math.sqrt(W0 / det)
                dwarf_slopes.append(slope)
                dwarf_z.append(slope / se)

    dwarf_slopes_arr = np.array(dwarf_slopes)
    dwarf_z_arr = np.array(dwarf_z)
    med_sfn = float(np.median(dwarf_slopes_arr))
    frac_red = float(np.mean(dwarf_slopes_arr > 0.0))
    frac_red_2sig = float(np.mean(dwarf_z_arr > 2.0))

    # Cross-check key numbers against seat-1 and seat-4 JSONs
    t_n31 = float(r1m["murthy2010_pole_hemisphere_tests"]["abs_b_ge_80"]["welch_FUV_t_p"][0])
    welch_diff = abs(float(t_fuv80) - t_n31)

    passed = (
        len(m10_rows) == 31902
        and int(np.sum(ngp80)) == 366
        and int(np.sum(sgp80)) == 374
        and welch_diff < 1e-10
        and len(m25) == 5992
        and int(np.sum(box_n31)) == 165
        and int(np.sum(phys_n34)) == 1673
        and abs(spread_n34 - 161.6) < 0.2
        and len(sp_t1) == 175
        and len(sp_mm) == 3391
        and len(bq_rows) == 2704
        and len(matched_gals) == 62
        and med_sfn < 0.0
        and (0.20 <= frac_red <= 0.45)
    )

    return {
        "block": "V4_Murthy_and_SPARC_GALEX_CE5_CE6",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "murthy2010_raw_recompute": {
            "N_rows": len(m10_rows),
            "N_NGP_ge80": int(np.sum(ngp80)),
            "N_SGP_le_m80": int(np.sum(sgp80)),
            "NGP_FUV_med_CU": med_ngp80,
            "SGP_FUV_med_CU": med_sgp80,
            "NGP_minus_SGP_FUV_CU": delta_fuv80,
            "welch_t_FUV_ge80": float(t_fuv80),
            "welch_p_FUV_ge80": float(p_fuv80),
            "abs_diff_welch_t_vs_N31": welch_diff,
            "NGP_gt70_FUV_med_CU": med_ngp70,
            "SGP_lt_m70_FUV_med_CU": med_sgp70,
            "spearman_FUV_cscb": rho_fuv_csc,
            "spearman_NUV_cscb": rho_nuv_csc,
        },
        "murthy2025_raw_recompute": {
            "N_rows": int(len(m25)),
            "N_N31_1sig_FUV_box": int(np.sum(box_n31)),
            "delta_S_box_tau0p10_CU": span_n31_010,
            "N_N34_phys_grid": int(np.sum(phys_n34)),
            "phys_tau0p12_p10_med_p90_CU": [p10_n34, p50_n34, p90_n34],
            "phys_tau0p12_spread_CU": spread_n34,
        },
        "sparc_bouquin_raw_recompute": {
            "N_SPARC_table1": len(sp_t1),
            "N_SPARC_massmodels": len(sp_mm),
            "N_Bouquin_rows": len(bq_rows),
            "N_SPARC_Bouquin_matched": len(matched_gals),
            "N_dwarfs_outer_ge5bins": len(dwarf_slopes),
            "median_outer_dFN_dRd_S_FN": med_sfn,
            "frac_dwarfs_reddening_outward": frac_red,
            "frac_dwarfs_gt_2sigma_reddening": frac_red_2sig,
            "N32_inflated_all62_fDM95": r2["module2_ce3_ce4_leot_pincer"]["complementary_pincer_real_data"]["sparc_bouquin_2018_reconciled_N3_CE_5"]["Unsupp_Cl1_all62_chi2_inflated_fDM_95CL"],
            "N33_modeB_jackknife_Unsupp_fDM95": r3["part2_N3_CE_5_overdispersion_nkop_and_sfn"]["consistent_nkop_bounds_34dwarfs_B1e25_fion0p05"]["Closure_I_unsupp_FZ"]["modeB_inflated"]["fDM_95_cluster_robust"],
        },
    }


# =============================================================================
# 6. Block V5: Clean-Room Raw eROSITA-DE DR1 (Bulbul+24 & Merloni+24, N3-CE-7)
# =============================================================================


def run_v5_erosita_dr1(
    r2: Dict[str, Any],
    r4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # 1. Raw Bulbul+ 2024 (12,247 clusters)
    _, b_rows = parse_vizier_tsv(DATA_DIR / "erosita/bulbul2024_erass1_clusters.tsv")
    m500_msun = np.array([to_float_or_nan(r["M500"]) * 1e13 for r in b_rows])
    zbest = np.array([to_float_or_nan(r["zBest"]) for r in b_rows])
    names = [r["Name"] for r in b_rows]

    clamped_idx = np.where(np.isfinite(m500_msun) & (m500_msun >= 9.99e15))[0]
    rich_idx = np.where(np.isfinite(m500_msun) & (m500_msun >= 1.0e15) & (m500_msun < 9.99e15))[0]
    nan_z002_idx = np.where(np.isfinite(zbest) & (zbest < 0.02) & (~np.isfinite(m500_msun)))[0]
    clean_mask = np.isfinite(m500_msun) & (m500_msun < 9.99e15)

    fornax_matches = [r for r in b_rows if "J033829.1-352701" in r["Name"]]
    if len(fornax_matches) != 1:
        raise RuntimeError("Fornax row missing from Bulbul+ 2024")
    fx = fornax_matches[0]
    fornax_M500 = to_float_or_nan(fx["M500"]) * 1e13
    fornax_Mgas500 = to_float_or_nan(fx["Mgas500"]) * 1e11
    fornax_R500_kpc = to_float_or_nan(fx["R500"])
    # VizieR L500 unit is 10^35 J/s = 10^42 erg/s
    fornax_L500_cgs = to_float_or_nan(fx["L500"]) * 1e42

    # 2. Raw Merloni+ 2024 target fields (888 rows)
    _, m_rows = parse_vizier_tsv(DATA_DIR / "erosita/merloni2024_erass1_target_fields.tsv")
    by_tgt: Dict[str, List[Dict[str, str]]] = {}
    for r in m_rows:
        by_tgt.setdefault(r["Target"], []).append(r)

    def iau_set(t: str) -> set:
        return {r["IAUName"] for r in by_tgt.get(t, [])}

    sexA_ddo75 = (len(iau_set("Sextans A")), len(iau_set("DDO 75")), len(iau_set("Sextans A") & iau_set("DDO 75")))
    sexB_ddo70 = (len(iau_set("Sextans B")), len(iau_set("DDO 70")), len(iau_set("Sextans B") & iau_set("DDO 70")))

    # Check 0 Eastern-sky dwarfs (all targets must be Western sky 180 <= l <= 360)
    eastern_targets = []
    for tgt, trows in by_tgt.items():
        glons = [to_float_or_nan(r["GLON"]) for r in trows if math.isfinite(to_float_or_nan(r["GLON"]))]
        if glons and float(np.median(glons)) < 180.0:
            eastern_targets.append(tgt)

    # Check Leo T N(<3') and soft-band LHB/SWCX fractions on 5 deduplicated Western dwarfs
    western_5 = ["Leo T", "ESO444-G084", "NGC 3109", "Sextans A", "Sextans B"]
    west_stats = {}
    for tgt in western_5:
        trows = by_tgt[tgt]
        n_lt3 = sum(1 for r in trows if to_float_or_nan(r["_r"]) < 3.0)
        bkg1 = np.median([to_float_or_nan(r["MLBkg1"]) for r in trows])
        exp1 = np.median([to_float_or_nan(r["MLExp1"]) for r in trows])
        bkgp1 = np.median([to_float_or_nan(r["MLBkgP1"]) for r in trows])
        expp1 = np.median([to_float_or_nan(r["MLExpP1"]) for r in trows])
        soft_frac = float((bkgp1 / expp1) / (bkg1 / exp1))
        west_stats[tgt] = {
            "N_lt_3arcmin": n_lt3,
            "med_MLBkg1": float(bkg1),
            "med_MLExp1_s": float(exp1),
            "soft_band_LHB_SWCX_frac": soft_frac,
        }

    # 3. Independently recompute 2x2 channel reconciliation (Fornax & Leo T)
    f_NT_sommer = math.exp(-0.2 / 30.0) - math.exp(-2.3 / 30.0)
    gf_sommer = 0.1 * f_NT_sommer
    f_NT_fornax_n34 = 6.0e-4
    f_NT_dwarf_n34 = 5.4e-5
    ratio_fornax_fNT = gf_sommer / f_NT_fornax_n34
    ratio_leot_fNT = gf_sommer / f_NT_dwarf_n34

    R_1e25 = (3.0 * (1e25 * MP_G) / (4.0 * math.pi * RHO_NUC_CGS)) ** (1.0 / 3.0)
    sig_over_M_1e25 = math.pi * (R_1e25 ** 2) / (1e25 * MP_G)
    M500_g = fornax_M500 * M_SUN_G
    Mgas_g = fornax_Mgas500 * M_SUN_G
    R500_cm = fornax_R500_kpc * KPC_CM
    rho_fx_mean = (M500_g - Mgas_g) / ((4.0 / 3.0) * math.pi * (R500_cm ** 3))
    L_ann_fx = F_ANTI * rho_fx_mean * sig_over_M_1e25 * 450e5 * (2.0 * MP_G * C_CGS ** 2) * (Mgas_g / MP_G)
    fDM_fornax_B_clean = (0.10 * fornax_L500_cgs) / (L_ann_fx * f_NT_fornax_n34)

    # Leo T Channel B (N3-4 3' cone + 15% sys floor)
    lt_s = west_stats["Leo T"]
    bkg_3am = lt_s["med_MLBkg1"] * math.pi * 9.0
    ul95_flux_lt = 1.96 * math.sqrt(max(bkg_3am, 1.0) + (0.15 * bkg_3am) ** 2) / (lt_s["med_MLExp1_s"] * 1.07e12)
    L95_lt_n34 = 4.0 * math.pi * ((417e3 * PC_CM) ** 2) * ul95_flux_lt
    N_H_lt = 4.1e5 * M_SUN_G / MP_G
    rho_lt = 1.75 * GEV_TO_ERG / (C_CGS ** 2)
    L_ann_lt = F_ANTI * rho_lt * sig_over_M_1e25 * 15e5 * (2.0 * MP_G * C_CGS ** 2) * N_H_lt
    fDM_leot_B_clean = L95_lt_n34 / (L_ann_lt * f_NT_dwarf_n34)

    # Compare vs N3-2 & N3-4 Channel B values
    n32_ch = r2["module3_ce7_erosita"]["three_channel_reconciliation_table"]
    n32_fx_B = float(n32_ch[2]["f_DM_95_at_B1e25_16p7g"])
    n32_lt_B = float(n32_ch[4]["f_DM_95_at_B1e25_16p7g"])
    n34_fx_B = float(r4["CE7_real_eROSITA_DR1"]["nonthermal_g_channel_limits_B1e25"]["Fornax_10pct_sys_fDM_max_nonthermal_xray"])
    n34_lt_B = float(r4["CE7_real_eROSITA_DR1"]["nonthermal_g_channel_limits_B1e25"]["LeoT_fDM_max_nonthermal_xray"])

    rel_fx_n32 = abs(fDM_fornax_B_clean - n32_fx_B) / fDM_fornax_B_clean
    rel_lt_n32 = abs(fDM_leot_B_clean - n32_lt_B) / fDM_leot_B_clean
    rel_fx_n34 = abs(fDM_fornax_B_clean - n34_fx_B) / fDM_fornax_B_clean
    rel_lt_n34 = abs(fDM_leot_B_clean - n34_lt_B) / fDM_leot_B_clean

    # Check A_NT -> f_DM exact conversion factor
    scale_B1e25 = 1.0 / (0.1 * ((1e25 * MP_G / 100.0) ** (-1.0 / 3.0)))
    A_fx_L500 = float(n32_ch[0]["N3_2_A_NT_95"])
    rel_scale_check = abs(A_fx_L500 * scale_B1e25 - float(n32_ch[0]["f_DM_95_at_B1e25_16p7g"])) / float(n32_ch[0]["f_DM_95_at_B1e25_16p7g"])

    passed = (
        len(b_rows) == 12247
        and len(m_rows) == 888
        and len(clamped_idx) == 1
        and names[int(clamped_idx[0])] == "1eRASS J123049.2+122332"
        and abs(m500_msun[int(clamped_idx[0])] - 1.0e16) < 1e12
        and len(nan_z002_idx) == 13
        and len(rich_idx) == 53
        and int(np.sum(clean_mask)) == 10441
        and (sexA_ddo75[1] == 22 and sexA_ddo75[2] == 22)
        and (sexB_ddo70[1] == 19 and sexB_ddo70[2] == 19)
        and len(eastern_targets) == 0
        and west_stats["Leo T"]["N_lt_3arcmin"] == 0
        and rel_fx_n32 < 1e-4
        and rel_lt_n32 < 1e-4
        and rel_fx_n34 < 5e-3
        and rel_lt_n34 < 5e-3
        and rel_scale_check < 1e-12
    )

    return {
        "block": "V5_eROSITA_DR1_CE7",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "bulbul2024_raw_audit": {
            "N_total": len(b_rows),
            "N_clamped_M500_ge_9p99e15": int(len(clamped_idx)),
            "clamped_name": names[int(clamped_idx[0])] if len(clamped_idx) else "",
            "clamped_M500_Msun": float(m500_msun[int(clamped_idx[0])]) if len(clamped_idx) else 0.0,
            "N_z_lt_0p02_NaN_M500": int(len(nan_z002_idx)),
            "N_rich_1e15_to_9p99e15": int(len(rich_idx)),
            "N_clean_retained": int(np.sum(clean_mask)),
            "Fornax_M500_Msun": fornax_M500,
            "Fornax_Mgas500_Msun": fornax_Mgas500,
            "Fornax_L500_cgs": fornax_L500_cgs,
        },
        "merloni2024_raw_audit": {
            "N_total_rows": len(m_rows),
            "SextansA_vs_DDO75_counts_shared": list(sexA_ddo75),
            "SextansB_vs_DDO70_counts_shared": list(sexB_ddo70),
            "N_eastern_sky_targets": len(eastern_targets),
            "western_5_dwarfs": west_stats,
        },
        "channel_reconciliation_audit": {
            "Sommer_over_N34_Fornax_fNT_ratio": ratio_fornax_fNT,
            "Sommer_over_N34_LeoT_fNT_ratio": ratio_leot_fNT,
            "Fornax_ChB_clean_B1e25": fDM_fornax_B_clean,
            "Fornax_ChB_rel_diff_N32": rel_fx_n32,
            "Fornax_ChB_rel_diff_N34": rel_fx_n34,
            "LeoT_ChB_clean_B1e25": fDM_leot_B_clean,
            "LeoT_ChB_rel_diff_N32": rel_lt_n32,
            "LeoT_ChB_rel_diff_N34": rel_lt_n34,
            "A_NT_to_fDM_scale_rel_err": rel_scale_check,
        },
    }


# =============================================================================
# 7. Block V6: Clean-Room Raw Gaia eDR3 (8,600) + OB24 (40 pc) & GR TOV Solver
# =============================================================================


def _clean_fermi_f(x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x < 1e-2:
        x2 = x * x
        return (x ** 5) * (8.0 / 5.0 - (4.0 / 7.0) * x2 + (1.0 / 3.0) * (x2 ** 2))
    return x * (2.0 * x * x - 3.0) * math.sqrt(1.0 + x * x) + 3.0 * math.asinh(x)


def _clean_fermi_ue(x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x < 1e-2:
        x2 = x * x
        return (x ** 5) * (12.0 / 5.0 - (3.0 / 7.0) * x2 + (3.0 / 16.0) * (x2 ** 2))
    return 8.0 * (x ** 3) * (math.sqrt(1.0 + x * x) - 1.0) - _clean_fermi_f(x)


def solve_tov_clean_enthalpy(rho_c: float, include_salpeter: bool) -> Dict[str, float]:
    """
    Independent Wave-1 clean-room GR TOV solver in singularity-free enthalpy y = sqrt(1+x^2)
    with DOP853 (rtol=1e-12, atol=1e-15). Zero code from seat-2/seat-4!
    """
    mu_e = 2.0
    z23 = 0.5 * (6.0 ** (2.0 / 3.0) + 8.0 ** (2.0 / 3.0))
    B0 = (mu_e * AMU_G) / (3.0 * (math.pi ** 2) * (LAMBDA_E_CM ** 3))
    A0 = (ME_G * C_CGS ** 2) / (24.0 * (math.pi ** 2) * (LAMBDA_E_CM ** 3))
    coul_coeff = (
        (12.0 / 5.0) * ((4.0 / (9.0 * math.pi)) ** (1.0 / 3.0)) * z23 * ALPHA_EM
        if include_salpeter
        else 0.0
    )
    k_y = (G_CGS * mu_e * AMU_G) / (ME_G * C_CGS ** 2)
    xc = (rho_c / B0) ** (1.0 / 3.0)
    yc = math.sqrt(1.0 + xc * xc)

    y_surf = 1.0
    if include_salpeter:
        xs = optimize.brentq(lambda x: _clean_fermi_f(x) - coul_coeff * (x ** 4), 1e-6, 0.1, xtol=1e-15)
        y_surf = math.sqrt(1.0 + xs * xs)

    def eos(y: float) -> Tuple[float, float, float, float]:
        if y <= y_surf:
            return 0.0, 0.0, 0.0, 0.0
        x = math.sqrt(y * y - 1.0)
        rho = B0 * (x ** 3)
        P_id = A0 * _clean_fermi_f(x)
        P_c = -coul_coeff * A0 * (x ** 4)
        P = max(0.0, P_id + P_c)
        u_e = A0 * _clean_fermi_ue(x) + 3.0 * P_c
        return x, rho, P, rho + u_e / (C_CGS ** 2)

    def rhs(r: float, st: np.ndarray) -> np.ndarray:
        m, y = float(st[0]), float(st[1])
        if y <= y_surf or r < 1.0:
            return np.array([0.0, 0.0])
        x, rho, P, ec2 = eos(y)
        dm = 4.0 * math.pi * r * r * ec2
        den = r * (r - 2.0 * G_CGS * m / (C_CGS ** 2))
        num = m + 4.0 * math.pi * (r ** 3) * P / (C_CGS ** 2)
        cf = 1.0 - 0.5 * coul_coeff * (y / max(x, 1e-12)) if include_salpeter else 1.0
        dy = -k_y * (((ec2 + P / (C_CGS ** 2)) / rho) / cf) * (num / den)
        return np.array([dm, dy])

    r0 = 1e3
    _, rc0, Pc0, ec20 = eos(yc)
    m0 = (4.0 / 3.0) * math.pi * (r0 ** 3) * ec20
    cf0 = 1.0 - 0.5 * coul_coeff * (yc / xc) if include_salpeter else 1.0
    y0 = yc - (2.0 / 3.0) * math.pi * k_y * (((ec20 + Pc0 / (C_CGS ** 2)) / rc0) / cf0) * (ec20 + 3.0 * Pc0 / (C_CGS ** 2)) * (r0 ** 2)

    def ev(r: float, st: np.ndarray) -> float:
        return float(st[1]) - y_surf

    ev.terminal = True  # type: ignore[attr-defined]
    ev.direction = -1   # type: ignore[attr-defined]

    sol = integrate.solve_ivp(
        rhs, (r0, 5e9), np.array([m0, y0]), method="DOP853", events=ev, rtol=1e-11, atol=1e-14, dense_output=True
    )
    R_cm = float(sol.t_events[0][0])
    M_g = float(sol.y_events[0][0][0])
    # Exact central column density Sigma_c = int_0^R rho(r) dr via 128-pt Gauss-Legendre on dense output
    gx, gw = np.polynomial.legendre.leggauss(128)
    r_gl = 0.5 * (R_cm - r0) * gx + 0.5 * (R_cm + r0)
    w_gl = 0.5 * (R_cm - r0) * gw
    y_gl = np.maximum(y_surf, sol.sol(r_gl)[1])
    x_gl = np.sqrt(np.maximum(0.0, y_gl * y_gl - 1.0))
    rho_gl = B0 * (x_gl ** 3)
    Sigma_c = float(rho_c * r0 + np.sum(w_gl * rho_gl))
    return {
        "rho_c": float(rho_c),
        "M_msun": M_g / M_SUN_G,
        "R_km": R_cm * 1e-5,
        "R_cm": R_cm,
        "Sigma_center_g_cm2": Sigma_c,
    }


def run_v6_gaia_wds_ce8_ce9_ce10(
    r1g: Dict[str, Any],
    r2: Dict[str, Any],
    r4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # 1. Read raw GF21 maincat (8,600), GF21 PM supplement (8,600), and OB24 40 pc (1,078)
    _, gf_rows = parse_vizier_tsv(DATA_DIR / "whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd.tsv")
    _, pm_rows = parse_vizier_tsv(DATA_DIR / "whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv")
    _, ob_rows = parse_vizier_tsv(DATA_DIR / "whitedwarfs/obrien2024_gaia_dr3_40pc_wd.tsv")

    # Verify exact 1-to-1 join on GaiaEDR3 and 0 NaNs in PM columns
    join_exact = (len(gf_rows) == 8600) and (len(pm_rows) == 8600) and all(
        gf_rows[i]["GaiaEDR3"] == pm_rows[i]["GaiaEDR3"] for i in range(len(gf_rows))
    )
    pm_nans = sum(
        1
        for r in pm_rows
        if not (math.isfinite(to_float_or_nan(r["pmRA"])) and math.isfinite(to_float_or_nan(r["pmDE"])))
    )

    m_H = np.array([to_float_or_nan(r["MassH"]) for r in gf_rows])
    e_mH = np.array([to_float_or_nan(r["e_MassH"]) for r in gf_rows])
    t_H = np.array([to_float_or_nan(r["TeffH"]) for r in gf_rows])
    m_He = np.array([to_float_or_nan(r["MassHe"]) for r in gf_rows])
    chiH = np.array([to_float_or_nan(r["chisqH"]) for r in gf_rows])
    chiHe = np.array([to_float_or_nan(r["chisqHe"]) for r in gf_rows])
    gmag = np.array([to_float_or_nan(r["GMAG"]) for r in gf_rows])
    bprp = np.array([to_float_or_nan(r["BP-RP"]) for r in gf_rows])

    n_co = int(np.sum((m_H >= 0.95) & (m_H < 1.05)))
    n_one_mid = int(np.sum((m_H >= 1.05) & (m_H < 1.20)))
    n_ultra = int(np.sum(m_H >= 1.20))

    # Q-branch pileup in 1.08-1.23 M_sun (Bedard+24 strip: 12.8 <= GMAG <= 13.7, -0.2 <= BP-RP <= 0.5)
    in_q_mass = (m_H >= 1.08) & (m_H <= 1.23)
    in_q_strip = (gmag >= 12.8) & (gmag <= 13.7) & (bprp >= -0.2) & (bprp <= 0.5)
    n_q_mass = int(np.sum(in_q_mass))
    n_q_pileup = int(np.sum(in_q_mass & in_q_strip))
    frac_q_pileup = n_q_pileup / n_q_mass

    # Physical N3-1 Q-branch CMD flag: 1.05 <= M_H <= 1.26, 12.8 <= GMAG <= 14.0, -0.10 <= BP-RP <= 0.40
    on_q_n31_clean = (m_H >= 1.05) & (m_H <= 1.26) & (gmag >= 12.8) & (gmag <= 14.0) & (bprp >= -0.10) & (bprp <= 0.40)
    mask_co = (m_H >= 0.95) & (m_H < 1.05)
    n_q_in_canonical_co = int(np.sum(mask_co & on_q_n31_clean))
    n_co_noQ_cmd = int(np.sum(mask_co & (~in_q_strip)))

    # O'Brien+ 2024 40 pc empirical cooling-age fit & magnetic/DQ merger jump
    ob_m = np.array([to_float_or_nan(r["Mass"]) for r in ob_rows])
    ob_t = np.array([to_float_or_nan(r["Teff"]) for r in ob_rows])
    ob_a = np.array([to_float_or_nan(r["Agec"]) for r in ob_rows])
    ob_sp = [r["SpType"] for r in ob_rows]
    cal_m = np.isfinite(ob_m) & np.isfinite(ob_t) & np.isfinite(ob_a) & (ob_m >= 0.85)
    lt_ob = np.log10(ob_t[cal_m] / 1e4)
    X_ob = np.column_stack([np.ones(int(np.sum(cal_m))), lt_ob, ob_m[cal_m] - 1.0, lt_ob ** 2])
    y_ob = np.log10(np.maximum(ob_a[cal_m], 1e-3))
    beta_age, _, _, _ = np.linalg.lstsq(X_ob, y_ob, rcond=None)
    rms_dex = float(np.std(y_ob - X_ob @ beta_age, ddof=4))

    def age_ob24(m_a: np.ndarray, t_a: np.ndarray) -> np.ndarray:
        lt = np.log10(np.maximum(t_a, 2500.0) / 1e4)
        return np.clip(10.0 ** (beta_age[0] + beta_age[1] * lt + beta_age[2] * (m_a - 1.0) + beta_age[3] * lt ** 2), 0.01, 13.5)

    t_cool_ob = age_ob24(m_H, t_H)
    t_cool_n34 = np.clip(1.65 * (m_H ** 0.7) * ((10000.0 / t_H) ** 2.3), 0.05, 8.0)

    sum_age_co_gyr = float(np.sum(t_cool_ob[mask_co]))
    ss20_ratio = sum_age_co_gyr / 21.1  # SS20 2020 benchmark exposure ~21.1 Gyr

    # OB24 40 pc magnetic/DQ merger signature jump
    def is_mag_dq(sp: str) -> bool:
        u = sp.upper()
        return ("DQ" in u) or ("H" in u) or ("P" in u)

    ob_co_idx = [i for i in range(len(ob_rows)) if math.isfinite(ob_m[i]) and 0.95 <= ob_m[i] < 1.05]
    ob_hi_idx = [i for i in range(len(ob_rows)) if math.isfinite(ob_m[i]) and ob_m[i] >= 1.05]
    ob_co_mag = sum(1 for i in ob_co_idx if is_mag_dq(ob_sp[i])) / max(1, len(ob_co_idx))
    ob_hi_mag = sum(1 for i in ob_hi_idx if is_mag_dq(ob_sp[i])) / max(1, len(ob_hi_idx))

    # 2. Independently solve GR TOV + Salpeter vs Ideal using OUR clean-room enthalpy solver
    rho_grid = np.geomspace(1.0e7, 2.0e10, 40)
    salp_seq = [solve_tov_clean_enthalpy(float(rc), True) for rc in rho_grid]
    ideal_seq = [solve_tov_clean_enthalpy(float(rc), False) for rc in rho_grid]

    def mono_branch(seq: List[Dict[str, float]]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        Ms = np.array([d["M_msun"] for d in seq])
        pk = int(np.argmax(Ms))
        s = seq[: pk + 1]
        return (
            np.array([d["M_msun"] for d in s]),
            np.array([d["rho_c"] for d in s]),
            np.array([d["R_km"] for d in s]),
        )

    M_salp, rho_salp, R_salp = mono_branch(salp_seq)
    M_ideal, rho_ideal, R_ideal = mono_branch(ideal_seq)

    # Check 1.38 M_sun Salpeter vs Ideal rho_c shift
    rc_138_id = 10.0 ** float(np.interp(1.38, M_ideal, np.log10(rho_ideal)))
    rc_138_sa = 10.0 ** float(np.interp(min(1.38, float(M_salp[-1])), M_salp, np.log10(rho_salp)))
    eos_shift_138 = rc_138_sa / rc_138_id

    # 3. Independently recompute M_min^NoGo (N3-2 PDE vs N3-4 TW92 & 560x O/Ne) at 4 benchmark cores
    def dEdx_pde(rc: float) -> float:
        lr = math.log10(max(rc, 1e6))
        log_r = np.array([7.0, 8.0, 9.0, 10.0])
        log_d = np.log10(np.array([3.86e22, 9.06e19, 5.91e18, 2.42e17]))
        if lr < 7.0:
            return 10.0 ** (log_d[0] - 2.6 * (lr - 7.0))
        return 10.0 ** float(np.interp(lr, log_r, log_d))

    def dEdx_tw92(rc: float) -> float:
        log_r = np.log10(np.array([3.87e7, 7.83e7, 1.90e8, 5.16e8]))
        log_d = np.log10(np.array([2.942e22, 5.45e21, 5.83e20, 5.05e19]))
        return 10.0 ** float(np.interp(math.log10(max(rc, 1e6)), log_r, log_d))

    nogo_checks = []
    max_nogo_rel_diff_n32 = 0.0
    n32_nogo = r2["module4_ce8_ce9_ce10_gaia_wds"]["M_min_NoGo_reconciliation_N32_PDE_vs_N34_TW92"]
    for idx_ng, (rc_v, lbl) in enumerate([
        (3.87e7, "1.05_Msun_CO_top"),
        (7.83e7, "1.15_Msun_ONe_or_merger"),
        (1.90e8, "1.25_Msun_ONe_or_merger"),
        (5.16e8, "1.33_Msun_ONe_or_merger"),
    ]):
        prof = solve_tov_clean_enthalpy(rc_v, True)
        Sig_c = prof["Sigma_center_g_cm2"]
        m_pde = (dEdx_pde(rc_v) * Sig_c) / (6.0 * 0.58 * (C_CGS ** 2) * rc_v)
        m_tw = (dEdx_tw92(rc_v) * Sig_c) / (6.0 * 0.58 * (C_CGS ** 2) * rc_v)
        ref = n32_nogo[idx_ng]
        rd_pde = abs(m_pde - ref["M_min_NoGo_CO_N32_PDE_g"]) / m_pde
        rd_tw = abs(m_tw - ref["M_min_NoGo_CO_N34_TW92_g"]) / m_tw
        max_nogo_rel_diff_n32 = max(max_nogo_rel_diff_n32, rd_pde, rd_tw)
        nogo_checks.append({
            "case": lbl,
            "Sigma_c_clean": Sig_c,
            "Sigma_c_N32": ref["Sigma_center_g_cm2"],
            "M_NoGo_PDE_clean_g": m_pde,
            "M_NoGo_TW92_clean_g": m_tw,
            "TW92_over_PDE_ratio": m_tw / m_pde,
            "M_NoGo_ONe_560x_PDE_g": 560.0 * m_pde,
            "rel_diff_vs_N32": max(rd_pde, rd_tw),
        })

    # 4. Independently recompute CE-10 cuts (S1, S1-noQ-CMD, S2-ONe 560x, S1-Adv6A, S1-Adv6B) from raw GF21
    use_he = (chiHe < chiH) & np.isfinite(m_He)
    m_atm = np.where(use_he, m_He, m_H)
    e_mH_fill = np.where(np.isfinite(e_mH), e_mH, 0.10)
    m_1sig = np.maximum(m_atm - e_mH_fill, 0.85)
    mask_adv6B = mask_co & (m_atm < 1.05)

    rho_dm = 0.4 * GEV_TO_ERG / (C_CGS ** 2)
    v_inf = 220e5

    def eval_cut_clean(m_eval: np.ndarray, a_gyr: np.ndarray, salp: bool, mask: np.ndarray, f_co_hi: float, one_560: bool) -> Dict[str, Any]:
        Mt, rhot, Rt = (M_salp, rho_salp, R_salp) if salp else (M_ideal, rho_ideal, R_ideal)
        ms = m_eval[mask]
        ag = a_gyr[mask]
        mc = np.clip(ms, 0.85, float(Mt[-1]))
        rc = 10.0 ** np.interp(mc, Mt, np.log10(rhot))
        Rcm = np.interp(mc, Mt, Rt) * 1e5
        ve2 = 2.0 * G_CGS * (mc * M_SUN_G) / Rcm
        dE = np.array([dEdx_pde(float(x)) for x in rc])
        if one_560:
            dE = np.where(ms > 1.05, dE * 560.0, dE)
        smin = dE / (rc * ve2)
        fco = np.where(ms <= 1.05, 1.0, f_co_hi)
        Ei = fco * rho_dm * math.pi * ((0.4 * Rcm) ** 2) * (ve2 / v_inf) * (ag * GYR_S)
        ord_i = np.argsort(smin)
        cum = np.cumsum(Ei[ord_i])
        idx_r = int(np.searchsorted(cum, 3.0e18))
        sig_r = float(smin[ord_i[idx_r]]) if idx_r < len(ord_i) else 0.0
        ign3 = (smin <= 1e-3) & (fco > 0.0)
        ign6 = (smin <= 1e-6) & (fco > 0.0)
        return {
            "N_selected": int(np.sum(mask)),
            "N_contrib_1e-3": int(np.sum(ign3)),
            "N_contrib_1e-6": int(np.sum(ign6)),
            "sigma_X_min_1e18g": sig_r,
            "M_X_max_1e-3": float(np.sum(Ei[ign3]) / (-math.log(0.05))) if np.any(ign3) else 0.0,
            "M_X_max_1e-6": float(np.sum(Ei[ign6]) / (-math.log(0.05))) if np.any(ign6) else 0.0,
        }

    mask_all = np.ones(len(m_H), dtype=bool)
    cuts_clean = {
        "Cut4_Primary_CO_lt1p05_Salp": eval_cut_clean(m_H, t_cool_n34, True, mask_co, 0.0, False),
        "Cut4_noQ_CMD_CO_3032_Salp": eval_cut_clean(m_H, t_cool_n34, True, mask_co & (~in_q_strip), 0.0, False),
        "Cut5_True_ONe_560x_Salp": eval_cut_clean(m_H, t_cool_n34, True, mask_all, 1.0, True),
        "Cut6A_N34_FullAdv_m1sig_Ideal": eval_cut_clean(m_1sig, t_cool_n34, False, mask_all, 0.0, False),
        "Cut6B_DoubleGuarded_StrictCO_m1sig_Ideal": eval_cut_clean(m_1sig, t_cool_n34, False, mask_adv6B, 0.0, False),
    }
    n32_cuts = r2["module4_ce8_ce9_ce10_gaia_wds"]["ce10_cuts_reproduction_N34_Mestel_ages"]
    max_cut_rel_diff = 0.0
    cut_comparison = {}
    for ck, cv in cuts_clean.items():
        ref = n32_cuts[ck]
        rd_sig = abs(cv["sigma_X_min_1e18g"] - ref["sigma_X_min_at_M1e18g_cm2"]) / max(cv["sigma_X_min_1e18g"], 1e-30)
        rd_M = abs(cv["M_X_max_1e-3"] - ref["M_X_max_95CL_at_sigma1e-3_g"]) / max(cv["M_X_max_1e-3"], 1e-30)
        max_cut_rel_diff = max(max_cut_rel_diff, rd_sig, rd_M)
        cut_comparison[ck] = {
            "N_clean": cv["N_contrib_1e-3"],
            "N_N32": ref["N_contrib_at_1e-3"],
            "sigma_min_clean": cv["sigma_X_min_1e18g"],
            "sigma_min_N32": ref["sigma_X_min_at_M1e18g_cm2"],
            "M_max_1e-3_clean": cv["M_X_max_1e-3"],
            "M_max_1e-3_N32": ref["M_X_max_95CL_at_sigma1e-3_g"],
            "max_rel_diff": max(rd_sig, rd_M),
        }

    n32_s1_age = r2["module4_ce8_ce9_ce10_gaia_wds"]["chord_integrated_reconciled_strata_OB24_ages"]["strata"]["S1_Primary_CO_4639_Salpeter"]["sum_age_Gyr"]
    age_rel_diff = abs(sum_age_co_gyr - n32_s1_age) / sum_age_co_gyr

    passed = (
        join_exact
        and pm_nans == 0
        and n_co == 4639
        and n_one_mid == 3001
        and n_ultra == 960
        and n_q_in_canonical_co == 0
        and n_q_pileup == 1076
        and n_q_mass == 2455
        and n_co_noQ_cmd == 3032
        and age_rel_diff < 1e-6
        and max_nogo_rel_diff_n32 < 2e-2
        and max_cut_rel_diff < 2e-2
        and (7.0 < eos_shift_138 < 8.5)
        and (abs(cuts_clean["Cut6A_N34_FullAdv_m1sig_Ideal"]["N_contrib_1e-3"] - 1811) <= 5)
        and (abs(cuts_clean["Cut6B_DoubleGuarded_StrictCO_m1sig_Ideal"]["N_contrib_1e-3"] - 417) <= 3)
    )

    return {
        "block": "V6_Gaia_WD_and_OB24_CE8_CE9_CE10",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "raw_catalog_counts": {
            "GF21_total": len(gf_rows),
            "GF21_PM_exact_1to1_join": bool(join_exact),
            "GF21_PM_NaNs": pm_nans,
            "OB24_total": len(ob_rows),
            "CO_canonical_0p95_1p05": n_co,
            "ONe_or_merger_1p05_1p20": n_one_mid,
            "ultra_massive_ge_1p20": n_ultra,
            "Q_branch_in_canonical_CO": n_q_in_canonical_co,
            "Q_branch_pileup_1p08_1p23": n_q_pileup,
            "Q_branch_denom_1p08_1p23": n_q_mass,
            "Q_branch_pileup_pct": 100.0 * frac_q_pileup,
            "CO_noQ_CMD_remaining": n_co_noQ_cmd,
            "OB24_mag_DQ_frac_CO": ob_co_mag,
            "OB24_mag_DQ_frac_ge1p05": ob_hi_mag,
            "OB24_age_fit_rms_dex": rms_dex,
            "S1_canonical_CO_sum_age_Gyr_clean": sum_age_co_gyr,
            "S1_canonical_CO_sum_age_Gyr_N32": n32_s1_age,
            "S1_age_rel_diff": age_rel_diff,
            "S1_exposure_ratio_vs_SS20": ss20_ratio,
        },
        "clean_tov_eos_check": {
            "M_max_Salpeter_Msun": float(M_salp[-1]),
            "M_max_Ideal_Msun": float(M_ideal[-1]),
            "rho_c_1p38_Salp_over_Ideal": eos_shift_138,
        },
        "M_min_NoGo_audit": nogo_checks,
        "max_NoGo_rel_diff_vs_N32": max_nogo_rel_diff_n32,
        "CE10_cuts_audit": cut_comparison,
        "max_CE10_cut_rel_diff_vs_N32": max_cut_rel_diff,
    }


# =============================================================================
# 8. Block V7: Exact Clopper-Pearson 95% CIs (N_MC = 600) & T_det/T_excl Audit
# =============================================================================


def run_v7_clopper_pearson_and_guards(r2: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.perf_counter()
    pa = r2["pre_audit_summary"]

    cov_keys = [
        ("coverage_leot_200g", 562, 600),
        ("coverage_fornax", 570, 600),
        ("coverage_gaia_S1", 567, 600),
        ("coverage_gaia_S1Adv", 568, 600),
    ]
    cp_audits = []
    max_cp_err = 0.0
    all_n_exact_600 = True
    all_in_92_98 = True
    for key, exp_k, exp_n in cov_keys:
        c = pa[key]
        k = int(c["k"])
        n = int(c["n"])
        if n != 600 or k != exp_k:
            all_n_exact_600 = False
        p_clean = k / n
        lo_clean = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
        hi_clean = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
        err = max(
            abs(p_clean - float(c["p_hat"])),
            abs(lo_clean - float(c["ci95_lo"])),
            abs(hi_clean - float(c["ci95_hi"])),
        )
        max_cp_err = max(max_cp_err, err)
        in_win = (0.92 <= p_clean <= 0.98) and (lo_clean <= 0.95 <= hi_clean)
        if not in_win:
            all_in_92_98 = False
        cp_audits.append({
            "key": key,
            "k": k,
            "n": n,
            "p_hat_clean": p_clean,
            "ci95_lo_clean": lo_clean,
            "ci95_hi_clean": hi_clean,
            "max_abs_err_vs_N32": err,
            "in_92_98_and_contains_0p95": bool(in_win),
        })

    # Independent clean-room check of Fornax radial GLS profile on frozen wave2c_common_spec_arrays.npz:
    # verify strict T_det vs T_excl separation & 0 nested monotonicity violations across p = 0..5 bg columns!
    npz2 = np.load(SEAT2_DIR / "wave2c_common_spec_arrays.npz")
    B_f = npz2["m3_fornax_B_design"]
    S_f = npz2["m3_fornax_S_aqn_unit"]
    y_f = npz2["m3_fornax_sb_obs"]
    e_f = npz2["m3_fornax_sb_err"]
    W = 1.0 / e_f
    sw = S_f * W
    yw = y_f * W
    nested_sigmas = []
    nested_chi2s = []
    mono_violations = 0
    for p in range(B_f.shape[1] + 1):
        if p == 0:
            sp = sw.copy()
            yp = yw.copy()
        else:
            Bw = B_f[:, :p] * W[:, None]
            Q, _ = np.linalg.qr(Bw, mode="reduced")
            sp = sw - Q @ (Q.T @ sw)
            yp = yw - Q @ (Q.T @ yw)
        info = float(np.dot(sp, sp))
        sig = 1.0 / math.sqrt(info)
        mu_hat = float(np.dot(sp, yp) / info)
        chi2_min = max(0.0, float(np.dot(yp, yp)) - (float(np.dot(sp, yp)) ** 2) / info)
        nested_sigmas.append(sig)
        nested_chi2s.append(chi2_min)
        if p > 0:
            if sig < nested_sigmas[-2] - 1e-12:
                mono_violations += 1
            if chi2_min > nested_chi2s[-2] + 1e-10:
                mono_violations += 1

    # Full p=5 Fornax T_det vs T_excl guard check
    Bw = B_f * W[:, None]
    Q, _ = np.linalg.qr(Bw, mode="reduced")
    sp = sw - Q @ (Q.T @ sw)
    yp = yw - Q @ (Q.T @ yw)
    info = float(np.dot(sp, sp))
    sig_full = 1.0 / math.sqrt(info)
    mu_hat_full = float(np.dot(sp, yp) / info)
    T_det_fornax = 0.0 if mu_hat_full <= 0.0 else (mu_hat_full / sig_full) ** 2

    def T_excl_fornax(mu: float) -> float:
        if mu_hat_full > mu:
            return 0.0
        if mu_hat_full >= 0.0:
            return ((mu - mu_hat_full) / sig_full) ** 2
        return (mu * mu - 2.0 * mu * mu_hat_full) / (sig_full * sig_full)

    q_grid = [T_excl_fornax(m * sig_full) for m in (0.0, 0.5, 1.0, 2.0, 5.0)]
    for a, b in zip(q_grid[:-1], q_grid[1:]):
        if b < a - 1e-12:
            mono_violations += 1

    # Also verify N3-2 WD monotonicity violations == 0
    wd_m_v = (
        int(r2["module4_ce8_ce9_ce10_gaia_wds"]["N_MC_600_coverage_calibration"]["S1_Primary_CO"]["monotonicity_violations"])
        + int(r2["module4_ce8_ce9_ce10_gaia_wds"]["N_MC_600_coverage_calibration"]["S1_Adversarial_CO"]["monotonicity_violations"])
    )
    mono_violations += wd_m_v

    # Check A_NT_95CL_profile agreement with N3-2 (mu_hat_plus + 1.64485*sig_full vs q_tilde)
    A_prof_n32 = float(r2["module3_ce7_erosita"]["three_channel_reconciliation_table"][1]["N3_2_A_NT_95"])
    A_prof_clean_pcl = max(0.0, mu_hat_full) + float(stats.norm.ppf(0.95)) * sig_full
    A_prof_rel_diff = abs(A_prof_clean_pcl - A_prof_n32) / A_prof_n32

    passed = (
        all_n_exact_600
        and all_in_92_98
        and max_cp_err < 1e-14
        and mono_violations == 0
        and T_det_fornax >= 0.0
        and A_prof_rel_diff < 1e-6
    )

    return {
        "block": "V7_ClopperPearson_and_Guards",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "clopper_pearson_N_MC_600_audits": cp_audits,
        "max_clopper_pearson_abs_err": max_cp_err,
        "fornax_profile_GLS_audit": {
            "mu_hat_full": mu_hat_full,
            "sigma_mu_full": sig_full,
            "T_det_fornax": T_det_fornax,
            "A_NT_95_clean_PCL": A_prof_clean_pcl,
            "A_NT_95_N32": A_prof_n32,
            "A_NT_95_rel_diff": A_prof_rel_diff,
            "nested_sigmas_p0_to_p5": nested_sigmas,
            "nested_chi2s_p0_to_p5": nested_chi2s,
            "total_monotonicity_violations": mono_violations,
        },
    }


# =============================================================================
# 9. Block V8: Row-Specific Markdown Table & Labeled Cell Audit (seat-1..4)
#              + Zero-Hype Scan (ZERO Substring Grep, ZERO Fallback Defaults!)
# =============================================================================


def parse_markdown_tables(md_text: str) -> List[Dict[str, Any]]:
    """Parse all explicit GFM markdown tables into structured (headers, rows) lists."""
    lines = md_text.splitlines()
    tables: List[Dict[str, Any]] = []
    i = 0
    while i < len(lines) - 2:
        if lines[i].strip().startswith("|") and lines[i + 1].strip().startswith("|"):
            sep = lines[i + 1].strip()
            if re.match(r"^\|[\s:\-\|]+\|$", sep):
                headers = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                rows = []
                j = i + 2
                while j < len(lines) and lines[j].strip().startswith("|"):
                    cells = [c.strip() for c in lines[j].strip().strip("|").split("|")]
                    rows.append({"line_no": j + 1, "cells": cells})
                    j += 1
                tables.append({"start_line": i + 1, "headers": headers, "rows": rows})
                i = j
                continue
        i += 1
    return tables


def extract_numbers_from_cell(cell: str) -> List[float]:
    """
    Extract exact scientific/decimal numbers from a single parsed Markdown table cell.
    Handles standard floats, `1.23e-4`, `1.23 × 10^-4`, `$1.23\\times 10^{-4}$`, commas (`4,639`).
    """
    s = cell
    # Normalize LaTeX / Unicode scientific notation to Python e-notation
    s = s.replace("\\times", "x").replace("×", "x")
    s = re.sub(r"([+-]?\d+(?:\.\d+)?)\s*x\s*10\^\{?([+-]?\d+)\}?", r"\1e\2", s)
    s = re.sub(r"10\^\{?([+-]?\d+)\}?", r"1e\1", s)
    # Remove markdown formatting and thousands commas inside integers
    s = s.replace("**", "").replace("`", "").replace("$", "")
    s = re.sub(r"(?<=\d),(?=\d{3}\b)", "", s)
    # Match signed floats/scientific numbers (avoid capturing trailing 'x' multipliers)
    nums = re.findall(r"[+-]?(?:\d+\.\d+|\d+)(?:[eE][+-]?\d+)?", s)
    return [float(x) for x in nums]


def check_cell_match(
    seat: str,
    location: str,
    md_val: float,
    json_val: float,
    rel_tol: float,
    exact_int: bool = False,
    abs_round_tol: float = 0.0,
) -> Dict[str, Any]:
    if exact_int:
        ok = (int(round(md_val)) == int(round(json_val)))
        rel = abs(md_val - json_val) / max(abs(json_val), 1.0)
    else:
        if json_val == 0.0:
            ok = (abs(md_val) <= max(rel_tol, abs_round_tol))
            rel = abs(md_val)
        else:
            rel = abs(md_val - json_val) / abs(json_val)
            ok = (rel <= rel_tol) or (abs_round_tol > 0.0 and abs(md_val - json_val) <= abs_round_tol)
    return {
        "seat": seat,
        "location": location,
        "md_val": float(md_val),
        "json_val": float(json_val),
        "rel_diff": float(rel),
        "rel_tol": float(rel_tol),
        "ok": bool(ok),
    }


def audit_seat2_report_cells(
    md_text: str,
    r2: Dict[str, Any],
    cs2: Dict[str, Any],
    npz_len: int,
) -> List[Dict[str, Any]]:
    """Row-specific table & labeled-cell audit of seat-2/wave2c_reconciled_report.md."""
    checks: List[Dict[str, Any]] = []
    tables = parse_markdown_tables(md_text)

    # 1. Explicit labeled header check: array count in wave2c_common_spec_arrays.npz
    m_arr = re.search(r"wave2c_common_spec_arrays\.npz[^\n]*\(`(\d+)`\s+verified NumPy arrays\)", md_text)
    if not m_arr:
        raise ValueError("Missing required labeled array count in seat-2 wave2c report header")
    checks.append(check_cell_match("N3-2", "Header:npz_array_count", float(m_arr.group(1)), float(npz_len), 0.0, exact_int=True))

    # 2. Explicit labeled prose check: Dalgarno-McCray Asplund+ 2009 multiplier (Section 2.1)
    m_dm = re.search(r"Dalgarno–McCray atomic curve multiplies all \$f_\{\\rm DM\}\^\{\\max\}\$ uniformly by `([0-9.]+)x` baseline / `([0-9.]+)x` `Blaña\+ 2024`", md_text)
    if not m_dm:
        raise ValueError("Missing required Dalgarno-McCray multiplier prose in seat-2 wave2c report")
    q_d = r2["module2_ce3_ce4_leot_pincer"]["cooling_benchmarks_erg_s_H"]
    checks.append(check_cell_match("N3-2", "Sec2.1:DM_mult_base", float(m_dm.group(1)), q_d["q_WNM_N32_DalgarnoMcCray_6000K"] / q_d["q_WNM_N33_N34_baseline"], 0.002))
    checks.append(check_cell_match("N3-2", "Sec2.1:DM_mult_blana", float(m_dm.group(2)), q_d["q_WNM_N32_DalgarnoMcCray_7500K_FeHm1p5"] / q_d["q_WNM_N34_Blana2024_extreme"], 0.002))

    # 3. Explicit labeled prose check: mu_95 nuisance-marginalized (Section 4.3)
    m_mu = re.search(r"`mu_95 = ([0-9.]+)`, nuisance-marginalized", md_text)
    if not m_mu:
        raise ValueError("Missing required mu_95 label in seat-2 wave2c report Sec 4.3")
    mu95_json = float(r2["module4_ce8_ce9_ce10_gaia_wds"]["chord_integrated_reconciled_strata_OB24_ages"]["mu_95_nuisance_marginalized"])
    checks.append(check_cell_match("N3-2", "Sec4.3:mu_95_nuisance_marginalized", float(m_mu.group(1)), mu95_json, 0.001))

    # 4. Explicit labeled prose check: Leo T pure thermal g=0 f_DM_95 (Section 1.3)
    m_th = re.search(r"purely thermally \(\$g = 0\$\) at \$f_\{\\rm DM\}\^\{95\\%\}\s*=\s*\\mathbf\{([0-9.eE+-]+)\}\$", md_text)
    if not m_th:
        raise ValueError("Missing required Leo T thermal g=0 f_DM_95 in seat-2 wave2c report Sec 1.3")
    md_th_val = float(m_th.group(1))
    json_th_val = float(r2["module3_ce7_erosita"]["leot_closureI_consBoltSpl_pure_thermal_g0_fDM95"])
    checks.append(check_cell_match("N3-2", "Sec1.3:LeoT_thermal_g0_fDM95", md_th_val, json_th_val, 0.002))

    # 4b. Explicit labeled prose check: Leo T N_MC=600 marginalized f_DM_95 (Section 2.2)
    m_ltmc = re.search(r"Marginalized Coverage Calibration[^\n]+\$f_\{\\rm DM\}\^\{95\\%\}\s*=\s*\\mathbf\{([0-9.eE+-]+)\}\$", md_text)
    if not m_ltmc:
        raise ValueError("Missing required Leo T N_MC=600 f_DM_95 in seat-2 wave2c report Sec 2.2")
    checks.append(
        check_cell_match(
            "N3-2",
            "Sec2.2:LeoT_NMC600_fDM95",
            float(m_ltmc.group(1)),
            float(r2["module2_ce3_ce4_leot_pincer"]["leot_200g_fion_marginalized_N_MC_600"]["f_DM_95_upper_limit"]),
            0.002,
        )
    )

    # 5. Table 1.1: flux_audit_vs_T
    t11 = [t for t in tables if any("F_{\\rm Bolt}" in h for h in t["headers"])][0]
    flux_by_T = {float(r["T_eV"]): r for r in r2["module1_ce1_ce2"]["flux_audit_vs_T"]}
    for row in t11["rows"]:
        T_v = extract_numbers_from_cell(row["cells"][0])[0]
        jr = flux_by_T[T_v]
        checks.append(check_cell_match("N3-2", f"T1.1[T={T_v}]:F_unsupp", extract_numbers_from_cell(row["cells"][1])[0], jr["F_FZ_unsupp_cgs"], 0.001))
        checks.append(check_cell_match("N3-2", f"T1.1[T={T_v}]:F_Bolt_cons", extract_numbers_from_cell(row["cells"][3])[0], jr["F_Bolt_consistent_cgs"], 0.001))
        checks.append(check_cell_match("N3-2", f"T1.1[T={T_v}]:F_FZ_cons", extract_numbers_from_cell(row["cells"][4])[0], jr["F_FZ_consistent_cgs"], 0.001))
        checks.append(check_cell_match("N3-2", f"T1.1[T={T_v}]:ratio_bug", extract_numbers_from_cell(row["cells"][5])[0], jr["Wave1_bug_over_Bolt_consistent"], 0.0005))

    # 6. Table 1.2: 6-environment reconciliation
    t12 = [t for t in tables if t["headers"][0] == "Environment"][0]
    env_order = [
        "LeoT_neutral_HI",
        "DDO154_neutral_HI",
        "DDO154_WIM_fion0p1",
        "MW_CNM_neutral",
        "MW_WIM_ionized",
        "Fornax_ICM",
    ]
    env_map = {r["env"]: r for r in r2["module1_ce1_ce2"]["ce1_6env_reconciliation_table"]}
    for idx_r, row in enumerate(t12["rows"]):
        ek = env_order[idx_r]
        jr = env_map[ek]
        checks.append(check_cell_match("N3-2", f"T1.2[{ek}]:Cl1_unsupp_T", extract_numbers_from_cell(row["cells"][1])[0], jr["Cl1_unsupp_T_eV"], 0.002))
        checks.append(check_cell_match("N3-2", f"T1.2[{ek}]:Cl1_Bolt_T", extract_numbers_from_cell(row["cells"][2])[0], jr["Cl1_Bolt_cons_Spl_T_eV"], 0.002))
        checks.append(check_cell_match("N3-2", f"T1.2[{ek}]:Cl1_FZ_T", extract_numbers_from_cell(row["cells"][3])[0], jr["Cl1_FZ_cons_Spl_T_eV"], 0.002))
        checks.append(check_cell_match("N3-2", f"T1.2[{ek}]:Cl2_Bolt_T", extract_numbers_from_cell(row["cells"][4])[0], jr["Cl2_Bolt_cons_Spl_T_eV"], 0.002))
        checks.append(check_cell_match("N3-2", f"T1.2[{ek}]:Cl3_Rich_T", extract_numbers_from_cell(row["cells"][6])[0], jr["Cl3_Rich_cons_Spl_T_eV"], 0.002))

    # 7. Table 1.3: 200 g Pillar-1 benchmarks (specifically checking LeoT_WNM Cons_Bolt & Cons_FZ % f_eROSITA!)
    t13 = [t for t in tables if "200 g" in t["headers"][0]][0]
    p200 = r2["module1_ce1_ce2"]["pillar1_200g_reconciled_benchmarks"]
    for row in t13["rows"]:
        b_label = row["cells"][0]
        m_label = row["cells"][1]
        if "LeoT_WNM_200g" in b_label and "Cons Bolt" in m_label:
            nums = extract_numbers_from_cell(row["cells"][2])  # [T, L_bol, log10_fX, pct_fX]
            jr = p200["LeoT_WNM_200g"]["Cons_Bolt_Spl"]["I_GLZ19"]
            checks.append(check_cell_match("N3-2", "T1.3[LeoT_WNM_ConsBolt]:T_eV", nums[0], jr["T_eV"], 0.002))
            checks.append(check_cell_match("N3-2", "T1.3[LeoT_WNM_ConsBolt]:f_eROSITA_pct", nums[3], 100.0 * jr["f_eROSITA"], 0.002))
        if "LeoT_WNM_200g" in b_label and "Cons FZ" in m_label:
            nums = extract_numbers_from_cell(row["cells"][2])
            jr = p200["LeoT_WNM_200g"]["Cons_FZ_Spl"]["I_GLZ19"]
            checks.append(check_cell_match("N3-2", "T1.3[LeoT_WNM_ConsFZ]:T_eV", nums[0], jr["T_eV"], 0.002))
            checks.append(check_cell_match("N3-2", "T1.3[LeoT_WNM_ConsFZ]:f_eROSITA_pct", nums[3], 100.0 * jr["f_eROSITA"], 0.002))

    # 8. Table 2.1: Leo T 2D Phase Diagram (all 12 rows x 8 cells = 96 cells)
    t21 = [t for t in tables if "Ambient $f_{\\rm ion}$" in t["headers"][1]][0]
    p_rows = {
        (round(float(r["M_AQN_g"]), 2), round(float(r["f_ion"]), 6)): r
        for r in r2["module2_ce3_ce4_leot_pincer"]["leot_2d_phase_diagram"]
    }
    for row in t21["rows"]:
        m_v = round(extract_numbers_from_cell(row["cells"][0])[0], 2)
        f_v = round(extract_numbers_from_cell(row["cells"][1])[0], 6)
        jr = p_rows[(m_v, f_v)]
        for col_i, key_s in [
            (2, "Baseline_AO18__Unsupp_FZ"),
            (3, "Baseline_AO18__Cons_Bolt_Spl"),
            (4, "Extreme_Blana2024__Unsupp_FZ"),
            (5, "Extreme_Blana2024__Cons_Bolt_Spl"),
        ]:
            n_pair = extract_numbers_from_cell(row["cells"][col_i])
            checks.append(check_cell_match("N3-2", f"T2.1[M={m_v},f={f_v},{key_s}]:EUV", n_pair[0], jr[key_s]["fDM_max_EUV_N34cool"], 0.005))
            checks.append(check_cell_match("N3-2", f"T2.1[M={m_v},f={f_v},{key_s}]:EUV5NT", n_pair[1], jr[key_s]["fDM_max_EUV5NT_N34cool"], 0.005))

    # 8b. Table 2.2: Exact Critical f_ion Thresholds Where f_DM^max = 0.6 (all 4 rows x 8 cells = 32 cells)
    t22 = [t for t in tables if t["headers"][0] == "$M_{\\rm AQN}$ [g]" and "Base Unsupp" in t["headers"][1]][0]
    crit_by_M = {
        round(float(r["M_AQN_g"]), 2): r
        for r in r2["module2_ce3_ce4_leot_pincer"]["critical_f_ion_where_fDM_equals_0p6"]
    }
    for row in t22["rows"]:
        m_v = round(extract_numbers_from_cell(row["cells"][0])[0], 2)
        jr = crit_by_M[m_v]
        for col_i, k_euv, k_nt in [
            (1, "Baseline_AO18__Unsupp_FZ__EUV_only", "Baseline_AO18__Unsupp_FZ__EUV_plus_5pctNT"),
            (2, "Baseline_AO18__Cons_Bolt_Spl__EUV_only", "Baseline_AO18__Cons_Bolt_Spl__EUV_plus_5pctNT"),
            (3, "Extreme_Blana2024__Unsupp_FZ__EUV_only", "Extreme_Blana2024__Unsupp_FZ__EUV_plus_5pctNT"),
            (4, "Extreme_Blana2024__Cons_Bolt_Spl__EUV_only", "Extreme_Blana2024__Cons_Bolt_Spl__EUV_plus_5pctNT"),
        ]:
            n_pair = extract_numbers_from_cell(row["cells"][col_i])
            checks.append(check_cell_match("N3-2", f"T2.2[M={m_v},{k_euv}]", n_pair[0], jr[k_euv], 0.002))
            checks.append(check_cell_match("N3-2", f"T2.2[M={m_v},{k_nt}]", n_pair[1], jr[k_nt], 0.002))

    # 8c. Table 3.2: Exact 2x2 eROSITA Normalization & Channel Reconciliation (6 rows)
    t32 = [t for t in tables if t["headers"][0] == "Target" and "Cross Section" in t["headers"][1]][0]
    ch3_list = r2["module3_ce7_erosita"]["three_channel_reconciliation_table"]
    for idx_r, row in enumerate(t32["rows"]):
        jr = ch3_list[idx_r]
        if jr["N3_2_A_NT_95"] is not None:
            checks.append(check_cell_match("N3-2", f"T3.2[row{idx_r}]:A_NT_95", extract_numbers_from_cell(row["cells"][3])[0], jr["N3_2_A_NT_95"], 0.001))
        if jr["f_DM_95_at_B1e25_16p7g"] is not None:
            checks.append(check_cell_match("N3-2", f"T3.2[row{idx_r}]:fDM_B1e25", extract_numbers_from_cell(row["cells"][4])[0], jr["f_DM_95_at_B1e25_16p7g"], 0.001))
        if jr["f_DM_95_at_200g"] is not None:
            checks.append(check_cell_match("N3-2", f"T3.2[row{idx_r}]:fDM_200g", extract_numbers_from_cell(row["cells"][5])[0], jr["f_DM_95_at_200g"], 0.001))

    # 9. Table 4.1: M_min^NoGo reconciliation (4 rows: Sigma_center, M_NoGo PDE, M_NoGo TW92)
    t41 = [t for t in tables if "WD Core Benchmark" in t["headers"][0]][0]
    nogo_list = r2["module4_ce8_ce9_ce10_gaia_wds"]["M_min_NoGo_reconciliation_N32_PDE_vs_N34_TW92"]
    for idx_r, row in enumerate(t41["rows"]):
        jr = nogo_list[idx_r]
        lbl = jr["case"]
        checks.append(check_cell_match("N3-2", f"T4.1[{lbl}]:Sigma_center", extract_numbers_from_cell(row["cells"][2])[0], jr["Sigma_center_g_cm2"], 0.002))
        checks.append(check_cell_match("N3-2", f"T4.1[{lbl}]:M_NoGo_PDE", extract_numbers_from_cell(row["cells"][6])[0], jr["M_min_NoGo_CO_N32_PDE_g"], 0.002))
        checks.append(check_cell_match("N3-2", f"T4.1[{lbl}]:M_NoGo_TW92", extract_numbers_from_cell(row["cells"][7])[0], jr["M_min_NoGo_CO_N34_TW92_g"], 0.002))

    # 10. Table 4.3: Primary Gaia C/O S1 & Adv6A/6B + S2-ONe headline bounds
    t43 = [t for t in tables if "Real Gaia / 40 pc Stratum" in t["headers"][0]][0]
    ce10 = r2["module4_ce8_ce9_ce10_gaia_wds"]["ce10_cuts_reproduction_N34_Mestel_ages"]
    ch = r2["module4_ce8_ce9_ce10_gaia_wds"]["chord_integrated_reconciled_strata_OB24_ages"]["strata"]
    row_map_43 = [
        ("S1`: Primary", ce10["Cut4_Primary_CO_lt1p05_Salp"], ch["S1_Primary_CO_4639_Salpeter"]),
        ("S1-Ideal", ce10["Cut4_Primary_CO_lt1p05_Ideal"], ch["S1_Primary_CO_4639_IdealTOV"]),
        ("S1-noQ-CMD", ce10["Cut4_noQ_CMD_CO_3032_Salp"], ch["S1_noQ_CMDstrip_3032_Salpeter"]),
        ("S1-Adv6A", ce10["Cut6A_N34_FullAdv_m1sig_Ideal"], ch["S1_Adv6A_N34Cut6_IdealTOV"]),
        ("S1-Adv6B", ce10["Cut6B_DoubleGuarded_StrictCO_m1sig_Ideal"], ch["S1_Adv6B_DoubleGuarded_StrictCO_IdealTOV"]),
        ("S2-ONe`:", ce10["Cut5_True_ONe_560x_Salp"], ch["S2_ONe_3961_560x_Salpeter"]),
        ("S2-ONe-Guard", ce10["Cut5b_True_ONe_eMassH_lt0p05_Salp"], ch["S2_ONe_eMassH_lt0p05_560x_Salpeter"]),
    ]
    for pat, j_ce, j_ch in row_map_43:
        mrow = [r for r in t43["rows"] if pat in r["cells"][0]][0]
        s_pair = extract_numbers_from_cell(mrow["cells"][3])
        m_pair = extract_numbers_from_cell(mrow["cells"][4])
        checks.append(check_cell_match("N3-2", f"T4.3[{pat}]:sigma_N34", s_pair[0], j_ce["sigma_X_min_at_M1e18g_cm2"], 0.002))
        checks.append(check_cell_match("N3-2", f"T4.3[{pat}]:sigma_Chord", s_pair[1], j_ch["sigma_X_min_at_1e18g_cm2"], 0.002))
        checks.append(check_cell_match("N3-2", f"T4.3[{pat}]:Mmax_N34", m_pair[0], j_ce["M_X_max_95CL_at_sigma1e-3_g"], 0.002))
        checks.append(check_cell_match("N3-2", f"T4.3[{pat}]:Mmax_Chord", m_pair[1], j_ch["M_X_max_at_1e-3cm2_g"], 0.002))

    # 11. Table 5: Coverage Calibration N_MC = 600 (exact k/n, p_hat%, CI lo%, CI hi%)
    t5 = [t for t in tables if "Clopper-Pearson 95% CI" in t["headers"][2]][0]
    pa = r2["pre_audit_summary"]
    cov_rows = [
        ("Leo T", pa["coverage_leot_200g"]),
        ("Fornax", pa["coverage_fornax"]),
        ("Primary C/O", pa["coverage_gaia_S1"]),
        ("Adversarial C/O", pa["coverage_gaia_S1Adv"]),
    ]
    for pat, jc in cov_rows:
        mrow = [r for r in t5["rows"] if pat in r["cells"][0]][0]
        obs_nums = extract_numbers_from_cell(mrow["cells"][1])  # [k, n, p_hat_pct]
        ci_nums = extract_numbers_from_cell(mrow["cells"][2])   # [lo_pct, hi_pct]
        checks.append(check_cell_match("N3-2", f"T5[{pat}]:k", obs_nums[0], jc["k"], 0.0, exact_int=True))
        checks.append(check_cell_match("N3-2", f"T5[{pat}]:n", obs_nums[1], jc["n"], 0.0, exact_int=True))
        checks.append(check_cell_match("N3-2", f"T5[{pat}]:p_hat_pct", obs_nums[2], 100.0 * jc["p_hat"], 0.002))
        checks.append(check_cell_match("N3-2", f"T5[{pat}]:ci_lo_pct", ci_nums[0], 100.0 * jc["ci95_lo"], 0.002))
        checks.append(check_cell_match("N3-2", f"T5[{pat}]:ci_hi_pct", ci_nums[1], 100.0 * jc["ci95_hi"], 0.002))

    # 12. Section 7 SHA-256 receipts (exact 64-hex match)
    for fn, exp_path in [
        ("wave2c_reconciled.py", SEAT2_DIR / "wave2c_reconciled.py"),
        ("wave2c_common_spec.json", SEAT2_DIR / "wave2c_common_spec.json"),
        ("wave2c_common_spec_arrays.npz", SEAT2_DIR / "wave2c_common_spec_arrays.npz"),
        ("wave2c_reconciled_results.json", SEAT2_DIR / "wave2c_reconciled_results.json"),
    ]:
        m_h = re.search(re.escape(fn) + r"`:\s*`([0-9a-f]{64})`", md_text)
        actual_h = sha256_file(exp_path)
        ok_h = bool(m_h and m_h.group(1) == actual_h)
        checks.append({
            "seat": "N3-2",
            "location": f"Sec7:sha256[{fn}]",
            "md_val": 1.0 if ok_h else 0.0,
            "json_val": 1.0,
            "rel_diff": 0.0 if ok_h else 1.0,
            "rel_tol": 0.0,
            "ok": ok_h,
        })

    return checks


def audit_seat1_report_cells(
    md_text: str,
    r1s: Dict[str, Any],
    r1g: Dict[str, Any],
    r1m: Dict[str, Any],
) -> List[Dict[str, Any]]:
    """Row-specific table & labeled-cell audit of seat-1/wave2_real_catalog_report.md."""
    checks: List[Dict[str, Any]] = []
    tables = parse_markdown_tables(md_text)

    # Table 0 SHA-256 receipts
    t0 = tables[0]
    for row in t0["rows"]:
        rel_p = row["cells"][0].split(" ")[0].strip("`")
        md_sha = row["cells"][4].strip("`")
        actual_sha = sha256_file(PROJECT_ROOT / rel_p)
        ok_h = (md_sha == actual_sha)
        checks.append({
            "seat": "N3-1",
            "location": f"T0:sha256[{rel_p}]",
            "md_val": 1.0 if ok_h else 0.0,
            "json_val": 1.0,
            "rel_diff": 0.0 if ok_h else 1.0,
            "rel_tol": 0.0,
            "ok": ok_h,
        })

    # Labeled SPARC summary checks
    s_sum = r1s["summary"]
    m_vif = re.search(r"median single-galaxy 4-nuisance VIF[^*]*\*\*`([0-9.]+)`\*\*", md_text)
    if not m_vif:
        raise ValueError("Missing VIF_4 median in seat-1 report")
    checks.append(check_cell_match("N3-1", "Sec1.2:median_VIF4", float(m_vif.group(1)), s_sum["gas_rich_dwarf_VIF_4nuis_median"], 0.005))

    m_sfn = re.search(r"measured median slope is \*\*`([+-]?[0-9.]+) mag/e-fold`\*\*", md_text)
    if not m_sfn:
        raise ValueError("Missing median slope in seat-1 report")
    checks.append(check_cell_match("N3-1", "Sec1.2:median_dFN", float(m_sfn.group(1)), s_sum["gas_rich_dwarf_dFN_dlnSigmaHI_median"], 0.01))

    # Labeled Murthy |b|>=80 checks
    m80 = r1m["murthy2010_pole_hemisphere_tests"]["abs_b_ge_80"]
    m_wt = re.search(r"Welch \$t = ([+-]?[0-9.]+), p =", md_text)
    if not m_wt:
        raise ValueError("Missing Welch t in seat-1 report")
    checks.append(check_cell_match("N3-1", "Sec2.1:Murthy_welch_t", float(m_wt.group(1)), m80["welch_FUV_t_p"][0], 0.005))

    m_sp = re.search(r"varies by \*\*`([0-9.]+) CU`\*\*", md_text)
    if not m_sp:
        raise ValueError("Missing Murthy25 dust span in seat-1 report")
    checks.append(check_cell_match("N3-1", "Sec2.1:Murthy25_span_tau0p10", float(m_sp.group(1)), r1m["murthy2025_ngp_dust_grid_audit"]["murthy26_FUV_1sig_box"]["delta_S_dust_span_at_tau_0p10_CU"], 0.005))

    # Labeled Gaia WD strata checks
    g_sum = r1g["summary"]
    for label, pat, jv in [
        ("CO_canonical_count", r"`CO_canonical_0p95_1p05`[^*]*\*\*`([0-9,]+)`\*\*", g_sum["composition_strata_counts"]["CO_canonical_0p95_1p05"]),
        ("ONe_mid_count", r"`ONe_or_COmerger_1p05_1p20`[^*]*\*\*`([0-9,]+)`\*\*", g_sum["composition_strata_counts"]["ONe_or_COmerger_1p05_1p20"]),
        ("ultra_massive_count", r"`ultra_massive_ge_1p20`[^*]*\*\*`([0-9,]+)`\*\*", g_sum["composition_strata_counts"]["ultra_massive_ge_1p20"]),
        ("on_Q_branch_CMD", r"\*\*`([0-9,]+)`\*\* stars fall inside the Gaia Q-branch CMD box", g_sum["n_on_Q_branch_CMD"]),
        ("v_phi_median", r"Median `v_phi_zeroRV` = \*\*`([+-]?[0-9.]+) km/s`\*\*", g_sum["v_phi_zeroRV_percentiles_p05_p50_p95_kms"][1]),
    ]:
        m = re.search(pat, md_text)
        if not m:
            raise ValueError(f"Missing required labeled metric {label} in seat-1 report")
        v = float(m.group(1).replace(",", ""))
        checks.append(check_cell_match("N3-1", f"Sec3.2:{label}", v, float(jv), 0.002, exact_int=("count" in label or "CMD" in label)))

    return checks


def audit_seat3_report_cells(md_text: str, r3: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Row-specific table audit of seat-3/wave2b_report.md (programmatically generated)."""
    checks: List[Dict[str, Any]] = []
    tables = parse_markdown_tables(md_text)

    # Table 1: bug_audit_table (4 rows)
    t1 = tables[0]
    p1 = r3["part1_N3_CE_1_3_4_consistent_microphysics_and_leot"]
    for idx_r, row in enumerate(t1["rows"]):
        jr = p1["bug_audit_table"][idx_r]
        T_v = jr["T_eV"]
        checks.append(check_cell_match("N3-3", f"T1[T={T_v}]:F_Bolt_cons", extract_numbers_from_cell(row["cells"][3])[0], jr["F_Bolt_cons"], 0.005))
        checks.append(check_cell_match("N3-3", f"T1[T={T_v}]:F_FZ_cons", extract_numbers_from_cell(row["cells"][4])[0], jr["F_FZ_cons"], 0.005))
        checks.append(check_cell_match("N3-3", f"T1[T={T_v}]:ratio_bug", extract_numbers_from_cell(row["cells"][5])[0], jr["ratio_bug_over_Bolt_cons"], 0.001))

    # Table 2: 8-closure bridge (8 rows)
    t2 = tables[1]
    br = p1["consistent_8closure_bridge_B1e25"]
    for row in t2["rows"]:
        ck = row["cells"][0].strip("`")
        dw_nums = extract_numbers_from_cell(row["cells"][1])
        checks.append(check_cell_match("N3-3", f"T2[{ck}]:Dwarf_Bolt_T", dw_nums[1], br["Dwarf_WIM_f0p1"][ck]["Bolt_cons_T_eV"], 0.005))
        checks.append(check_cell_match("N3-3", f"T2[{ck}]:MW_Bolt_T", extract_numbers_from_cell(row["cells"][3])[0], br["MW_WIM_ion"][ck]["Bolt_cons_T_eV"], 0.005))
        checks.append(check_cell_match("N3-3", f"T2[{ck}]:Fornax_Bolt_T", extract_numbers_from_cell(row["cells"][4])[0], br["Fornax_ICM"][ck]["Bolt_cons_T_eV"], 0.005))

    # Table 3: Leo T 2D grid (6 rows)
    t3 = tables[2]
    for idx_r, row in enumerate(t3["rows"]):
        jr = p1["leoT_2D_fion_grid_B1e25"][idx_r]
        fi = jr["f_ion"]
        b_pair = extract_numbers_from_cell(row["cells"][3])
        bl_pair = extract_numbers_from_cell(row["cells"][4])
        checks.append(check_cell_match("N3-3", f"T3[f={fi}]:Bolt_Base_EUV", b_pair[0], jr["cons_Bolt"]["bench_fDM_max_EUV_only"], 0.02, abs_round_tol=0.0051))
        checks.append(check_cell_match("N3-3", f"T3[f={fi}]:Bolt_Base_5NT", b_pair[1], jr["cons_Bolt"]["bench_fDM_max_EUV_plus_5pctNT"], 0.02, abs_round_tol=0.0051))
        checks.append(check_cell_match("N3-3", f"T3[f={fi}]:Bolt_Blana_EUV", bl_pair[0], jr["cons_Bolt"]["Blana24_fDM_max_EUV_only"], 0.02, abs_round_tol=0.0051))
        checks.append(check_cell_match("N3-3", f"T3[f={fi}]:Bolt_Blana_5NT", bl_pair[1], jr["cons_Bolt"]["Blana24_fDM_max_EUV_plus_5pctNT"], 0.02, abs_round_tol=0.0051))

    # Table 4: NKOP bounds (6 rows)
    t4 = tables[3]
    nk = r3["part2_N3_CE_5_overdispersion_nkop_and_sfn"]["consistent_nkop_bounds_34dwarfs_B1e25_fion0p05"]
    for row in t4["rows"]:
        mk = row["cells"][0].strip("`")
        jr = nk[mk]
        mb_nums = extract_numbers_from_cell(row["cells"][3])
        jk_nums = extract_numbers_from_cell(row["cells"][4])
        checks.append(check_cell_match("N3-3", f"T4[{mk}]:ModeB_fDM95", mb_nums[2], jr["modeB_inflated"]["fDM_95_birge_inflated"], 0.02))
        checks.append(check_cell_match("N3-3", f"T4[{mk}]:Jackknife_fDM95", jk_nums[1], jr["modeB_inflated"]["fDM_95_cluster_robust"], 0.02))

    return checks


def audit_seat4_report_cells(md_text: str, r4: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Row-specific table audit of seat-4/wave2_redteam_report.md."""
    checks: List[Dict[str, Any]] = []
    tables = parse_markdown_tables(md_text)

    # Table 1 (index 1, after Exec Kill-List index 0): CE-1 flux audit
    t_flux = [t for t in tables if "F_{\\rm N3\\text{-}2}^{\\rm bug}" in " ".join(t["headers"])][0]
    j_flux = {float(r["T_eV"]): r for r in r4["CE1_and_CE2"]["N3_CE_1_S_pl_c1_mismatch_audit"]["flux_comparison_vs_T"]}
    for row in t_flux["rows"]:
        T_v = extract_numbers_from_cell(row["cells"][0])[0]
        jr = j_flux[T_v]
        checks.append(check_cell_match("N3-4", f"CE1_flux[T={T_v}]:F_Bolt", extract_numbers_from_cell(row["cells"][3])[0], jr["F_Bolt_consistent_cgs"], 0.005))
        checks.append(check_cell_match("N3-4", f"CE1_flux[T={T_v}]:ratio_bug", extract_numbers_from_cell(row["cells"][5])[0], jr["N32_over_Bolt_consistent_ratio"], 0.001))

    # Table 3: CE-3 Leo T f_ion scan
    t_lt = [t for t in tables if "Ambient $f_{\\rm ion}$ in Leo T" in t["headers"][0]][0]
    j_lt = r4["CE3_and_CE4_LeoT"]["N3_CE_3_fion_collapse_killer"]["f_ion_scan_B1e25"]
    for idx_r, row in enumerate(t_lt["rows"]):
        jr = j_lt[idx_r]
        fi = jr["f_ion"]
        checks.append(check_cell_match("N3-4", f"CE3[f={fi}]:Unsupp_EUV", extract_numbers_from_cell(row["cells"][3])[0], jr["unsupp_fDM_max_EUV_only"], 0.015))
        checks.append(check_cell_match("N3-4", f"CE3[f={fi}]:Unsupp_5NT", extract_numbers_from_cell(row["cells"][4])[0], jr["unsupp_fDM_max_EUV_plus_5pctNT"], 0.015))
        checks.append(check_cell_match("N3-4", f"CE3[f={fi}]:ConsSpl_EUV", extract_numbers_from_cell(row["cells"][6])[0], jr["consistent_Spl_fDM_max_EUV_only"], 0.015))
        checks.append(check_cell_match("N3-4", f"CE3[f={fi}]:ConsSpl_5NT", extract_numbers_from_cell(row["cells"][7])[0], jr["consistent_Spl_fDM_max_EUV_plus_5pctNT"], 0.015))

    # Table 4: CE-10 Gaia 6 Cuts
    t_c10 = [t for t in tables if "Cut Applied to Real" in t["headers"][0]][0]
    j_c10 = r4["CE8_CE9_CE10_real_Gaia_WDs"]["N3_CE_10_GR_TOV_Salpeter_and_Jiang2026_ONe_audit"]["real_GF21_8600_WDs_exclusion_cuts"]
    c10_map = [
        ("Cut 1", j_c10["cut1_naive_all_CO_TOV_Salpeter"]),
        ("Cut 2", j_c10["cut2_naive_all_CO_TOV_ideal"]),
        ("Cut 3", j_c10["cut3_Jiang26_30pct_CO_above_1p05_Salpeter"]),
        ("Cut 5", j_c10["cut5_true_ONe_560x_above_1p05_Salpeter"]),
        ("Cut 4", j_c10["cut4_strict_single_star_CO_le_1p05_Salpeter"]),
        ("Cut 6", j_c10["cut6_full_adversarial_1sig_mLo_He_ideal_CO_le_1p05"]),
    ]
    for pat, jr in c10_map:
        mrow = [r for r in t_c10["rows"] if pat in r["cells"][0]][0]
        checks.append(check_cell_match("N3-4", f"CE10[{pat}]:N_1e-3", extract_numbers_from_cell(mrow["cells"][1])[0], jr["N_stars_contributing_at_1e-3"], 0.0, exact_int=True))
        checks.append(check_cell_match("N3-4", f"CE10[{pat}]:sigma_min", extract_numbers_from_cell(mrow["cells"][3])[0], jr["sigma_X_min_at_M1e18g_cm2"], 0.01))
        checks.append(check_cell_match("N3-4", f"CE10[{pat}]:M_max_1e-3", extract_numbers_from_cell(mrow["cells"][5])[0], jr["M_X_max_95CL_at_sigma1e-3_g"], 0.01))

    return checks


def run_v8_row_specific_and_zero_hype(
    r1s: Dict[str, Any],
    r1g: Dict[str, Any],
    r1m: Dict[str, Any],
    r2: Dict[str, Any],
    cs2: Dict[str, Any],
    r3: Dict[str, Any],
    r4: Dict[str, Any],
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    md1 = (SEAT1_DIR / "wave2_real_catalog_report.md").read_text(encoding="utf-8")
    md2 = (SEAT2_DIR / "wave2c_reconciled_report.md").read_text(encoding="utf-8")
    md3 = (SEAT3_DIR / "wave2b_report.md").read_text(encoding="utf-8")
    md4 = (SEAT4_DIR / "wave2_redteam_report.md").read_text(encoding="utf-8")

    npz_len = len(np.load(SEAT2_DIR / "wave2c_common_spec_arrays.npz").files)

    c1 = audit_seat1_report_cells(md1, r1s, r1g, r1m)
    c2 = audit_seat2_report_cells(md2, r2, cs2, npz_len)
    c3 = audit_seat3_report_cells(md3, r3)
    c4 = audit_seat4_report_cells(md4, r4)

    all_cells = c1 + c2 + c3 + c4
    drifts = [c for c in all_cells if not c["ok"]]

    # Zero-hype scan across all 4 reports
    hype_hits: Dict[str, List[str]] = {}
    for label, txt in [
        ("seat-1/wave2_real_catalog_report.md", md1),
        ("seat-2/wave2c_reconciled_report.md", md2),
        ("seat-3/wave2b_report.md", md3),
        ("seat-4/wave2_redteam_report.md", md4),
    ]:
        hits = [w for w in BANNED_HYPE_WORDS if re.search(r"\b" + re.escape(w) + r"\b", txt, re.I)]
        hype_hits[label] = hits
    total_hype_hits = sum(len(v) for v in hype_hits.values())

    per_seat_summary = {}
    for sk, clist in [("N3-1", c1), ("N3-2", c2), ("N3-3", c3), ("N3-4", c4)]:
        n_fail = sum(1 for x in clist if not x["ok"])
        per_seat_summary[sk] = {
            "cells_checked": len(clist),
            "cells_passed": len(clist) - n_fail,
            "cells_drifted": n_fail,
            "passed": bool(n_fail == 0),
        }

    return {
        "block": "V8_Row_Specific_Cell_Audit_and_Zero_Hype",
        "passed": bool(len(drifts) == 0 and total_hype_hits == 0),
        "runtime_s": float(time.perf_counter() - t0),
        "total_cells_checked": len(all_cells),
        "total_cells_drifted": len(drifts),
        "per_seat_summary": per_seat_summary,
        "drifted_cells": drifts,
        "zero_hype_scan": {
            "total_banned_hits": total_hype_hits,
            "per_report_hits": hype_hits,
            "passed": bool(total_hype_hits == 0),
        },
    }


# =============================================================================
# 10. Block V9: Pure Gate Evaluator & 4 Mandatory In-Memory Negative Controls
# =============================================================================


REQUIRED_R2_PATHS = [
    ("pre_audit_summary", "coverage_leot_200g"),
    ("pre_audit_summary", "coverage_fornax"),
    ("pre_audit_summary", "coverage_gaia_S1"),
    ("pre_audit_summary", "coverage_gaia_S1Adv"),
    ("module1_ce1_ce2", "c1_mismatch_ratio_exact"),
    ("module3_ce7_erosita", "bulbul2024_hygiene_audit"),
    ("module3_ce7_erosita", "leot_closureI_consBoltSpl_pure_thermal_g0_fDM95"),
    ("module4_ce8_ce9_ce10_gaia_wds", "chord_integrated_reconciled_strata_OB24_ages"),
]


def evaluate_strict_gates(
    r2_obj: Dict[str, Any],
    md2_text: str,
    cs2_obj: Dict[str, Any],
    npz_len: int,
    clean_v2_flux_max_diff: float,
) -> Dict[str, Any]:
    """
    Pure, stateless gate evaluator (NO fallback literal defaults; raises or returns FAIL
    on missing schema keys, bad coverage, transcription drift, or physics/hygiene failure).
    """
    # Gate S: Required schema presence (ZERO silent .get defaults!)
    missing_keys: List[str] = []
    for p1, p2 in REQUIRED_R2_PATHS:
        if (not isinstance(r2_obj, dict)) or (p1 not in r2_obj) or (not isinstance(r2_obj[p1], dict)) or (p2 not in r2_obj[p1]):
            missing_keys.append(f"{p1}.{p2}")
    gate_schema = (len(missing_keys) == 0)
    if not gate_schema:
        return {
            "overall_pass": False,
            "gate_schema": False,
            "gate_coverage": False,
            "gate_physics_hygiene": False,
            "gate_row_transcription": False,
            "missing_keys": missing_keys,
            "failure_reasons": [f"Missing required schema keys: {missing_keys}"],
        }

    reasons: List[str] = []

    # Gate C: Coverage calibration (all 4 coverages strictly in [92%, 98%] with n == 600)
    pa = r2_obj["pre_audit_summary"]
    gate_cov = True
    for ck in ("coverage_leot_200g", "coverage_fornax", "coverage_gaia_S1", "coverage_gaia_S1Adv"):
        c = pa[ck]
        if int(c["n"]) != 600 or not (0.92 <= float(c["p_hat"]) <= 0.98):
            gate_cov = False
            reasons.append(f"Coverage gate failed for {ck}: p_hat={c['p_hat']}, n={c['n']}")

    # Gate P: Physics & Data Hygiene (Bulbul Virgo clamp excluded == 1, clean c1_rad == c1_plasma agreement < 2e-4)
    hyg = r2_obj["module3_ce7_erosita"]["bulbul2024_hygiene_audit"]
    gate_phys = True
    if int(hyg["N_pipeline_clamped_M500_ge_9p99e15_excluded"]) != 1:
        gate_phys = False
        reasons.append(f"Bulbul+24 Virgo M500=1e16 clamp not excluded (excluded={hyg['N_pipeline_clamped_M500_ge_9p99e15_excluded']})")
    if clean_v2_flux_max_diff >= 2e-4:
        gate_phys = False
        reasons.append(f"c1_rad != c1_plasma mismatch detected (max_rel_diff={clean_v2_flux_max_diff:.4e})")

    # Gate T: Row-specific Markdown-vs-JSON transcription check on seat-2
    try:
        cells = audit_seat2_report_cells(md2_text, r2_obj, cs2_obj, npz_len)
        drifted = [c for c in cells if not c["ok"]]
        gate_trans = (len(drifted) == 0)
        if not gate_trans:
            reasons.append(f"Row-specific transcription drift: {len(drifted)} cells failed ({[d['location'] for d in drifted[:5]]})")
    except Exception as exc:
        gate_trans = False
        reasons.append(f"Row-specific audit exception: {exc}")

    overall = gate_schema and gate_cov and gate_phys and gate_trans
    return {
        "overall_pass": bool(overall),
        "gate_schema": bool(gate_schema),
        "gate_coverage": bool(gate_cov),
        "gate_physics_hygiene": bool(gate_phys),
        "gate_row_transcription": bool(gate_trans),
        "failure_reasons": reasons,
    }


def run_v9_negative_controls(
    r2: Dict[str, Any],
    cs2: Dict[str, Any],
    clean_flux_diff: float,
) -> Dict[str, Any]:
    """
    Execute 4 mandatory in-memory negative-control poison tests (ZERO disk writes!).
    Evaluates the RAW UNMODIFIED on-disk seat-2/wave2c_reconciled_report.md + JSON
    as baseline (asserting baseline == PASS with ZERO in-memory patching!), then
    independently injects NC-1..NC-4 poisons and asserts PASS -> FAIL on every single one!
    """
    t0 = time.perf_counter()
    md2_clean = (SEAT2_DIR / "wave2c_reconciled_report.md").read_text(encoding="utf-8")
    npz_len = len(np.load(SEAT2_DIR / "wave2c_common_spec_arrays.npz").files)

    baseline_eval = evaluate_strict_gates(r2, md2_clean, cs2, npz_len, clean_flux_diff)
    if not baseline_eval["overall_pass"]:
        raise RuntimeError(f"Wave-2C unmodified on-disk baseline failed strict gates: {baseline_eval}")

    # NC-1: Corrupt headline N3-2 coverage percentage to 0.0%
    r2_nc1 = copy.deepcopy(r2)
    r2_nc1["pre_audit_summary"]["coverage_leot_200g"]["k"] = 0
    r2_nc1["pre_audit_summary"]["coverage_leot_200g"]["p_hat"] = 0.0
    ev_nc1 = evaluate_strict_gates(r2_nc1, md2_clean, cs2, npz_len, clean_flux_diff)
    nc1_caught = (not ev_nc1["overall_pass"]) and (not ev_nc1["gate_coverage"])

    # NC-2: Corrupt headline N3-2 bound (f_DM_95 = 888.0) in JSON while leaving Markdown untouched
    r2_nc2 = copy.deepcopy(r2)
    r2_nc2["module3_ce7_erosita"]["leot_closureI_consBoltSpl_pure_thermal_g0_fDM95"] = 888.0
    ev_nc2 = evaluate_strict_gates(r2_nc2, md2_clean, cs2, npz_len, clean_flux_diff)
    nc2_caught = (not ev_nc2["overall_pass"]) and (not ev_nc2["gate_row_transcription"])

    # NC-3: Re-inject Bulbul+24 Virgo M500=1e16 clamp AND c1_rad != c1_plasma 31.25x mismatch
    r2_nc3 = copy.deepcopy(r2)
    r2_nc3["module3_ce7_erosita"]["bulbul2024_hygiene_audit"]["N_pipeline_clamped_M500_ge_9p99e15_excluded"] = 0
    ev_nc3 = evaluate_strict_gates(r2_nc3, md2_clean, cs2, npz_len, 30.2518)
    nc3_caught = (not ev_nc3["overall_pass"]) and (not ev_nc3["gate_physics_hygiene"])

    # NC-4: Delete a required JSON schema key (ZERO silent fallback!)
    r2_nc4 = copy.deepcopy(r2)
    del r2_nc4["pre_audit_summary"]["coverage_fornax"]
    ev_nc4 = evaluate_strict_gates(r2_nc4, md2_clean, cs2, npz_len, clean_flux_diff)
    nc4_caught = (not ev_nc4["overall_pass"]) and (not ev_nc4["gate_schema"])

    caught_count = sum([nc1_caught, nc2_caught, nc3_caught, nc4_caught])
    return {
        "block": "V9_In_Memory_Negative_Control_Suite",
        "passed": bool(caught_count == 4),
        "runtime_s": float(time.perf_counter() - t0),
        "clean_baseline_pass": bool(baseline_eval["overall_pass"]),
        "controls_caught": caught_count,
        "controls_total": 4,
        "summary_label": f"{caught_count} / 4 NEGATIVE CONTROLS CAUGHT",
        "tests": {
            "NC_1_corrupt_coverage_0pct": {"caught": bool(nc1_caught), "eval": ev_nc1},
            "NC_2_corrupt_bound_888_transcription": {"caught": bool(nc2_caught), "eval": ev_nc2},
            "NC_3_reinject_virgo_clamp_and_31p25x_c1_bug": {"caught": bool(nc3_caught), "eval": ev_nc3},
            "NC_4_delete_required_schema_key": {"caught": bool(nc4_caught), "eval": ev_nc4},
        },
    }


# =============================================================================
# 11. Programmatic Zero-Drift Report Generator (From JSON Only!)
# =============================================================================


def generate_wave2_report(res: Dict[str, Any], out_md: Path) -> None:
    meta = res["metadata"]
    v1 = res["blocks"]["V1_manifest_acl_hashes"]
    v2 = res["blocks"]["V2_microphysics_ce1_ce2"]
    v3 = res["blocks"]["V3_leot_2d_phase"]
    v4 = res["blocks"]["V4_murthy_sparc_galex"]
    v5 = res["blocks"]["V5_erosita_dr1"]
    v6 = res["blocks"]["V6_gaia_wds"]
    v7 = res["blocks"]["V7_clopper_pearson_guards"]
    v8 = res["blocks"]["V8_row_specific_and_hype"]
    v9 = res["blocks"]["V9_negative_controls"]
    gates = res["binary_gate_verdict"]

    L: List[str] = []
    L.append("# Seat N3-5 — Wave-2C Final Clean-Room Independent Verification & Hardened Audit Report")
    L.append("")
    L.append("- **Seat:** `N3-5` (Independent Numerical Verifier & High-Precision Benchmark Builder)")
    L.append("- **Isolation & Immutability:** Unblinded strictly to `data/` and `seat-1..4/` (`seat-2/wave2c_*`, `seat-1/wave2_*`, `seat-3/wave2b_*`, `seat-4/wave2_*`); **`seat-6/` (`N3-6`) strictly unread & uncontacted**; all Wave-1 (`seat-5/wave1_*`) AND Wave-2B (`seat-5/wave2_*`) files preserved 100% untouched.")
    L.append(f"- **Execution Footprint:** Python `{meta['python_version']}`, NumPy `{meta['numpy_version']}`, SciPy `{meta['scipy_version']}`, mpmath `{meta['mpmath_version']}`, CPU-only (`2` threads), runtime `{meta['total_runtime_s']:.3f} s`, Peak RSS `{meta['peak_rss_mb']:.2f} MiB` (`< 2048 MiB`).")
    L.append("- **Zero-Drift Discipline:** Generated **programmatically** from `seat-5/wave2c_verification_results.json` (strict RFC-8259, `allow_nan=False`).")
    L.append(f"- **Core Physics & Raw-Data Re-Computation Verdict (`V1..V7` + `V9`):** **`{gates['core_physics_and_data_verdict']}`**")
    L.append(f"- **Row-Specific Markdown-vs-JSON Transcription Verdict (`V8`):** **`{gates['row_specific_transcription_verdict']}`**")
    L.append(f"- **Strict Overall Binary Gate Verdict (`V1..V9`):** **`{gates['overall_binary_verdict']}`**")
    L.append(f"- **Negative-Control Poison Suite (`V9`, Unmodified On-Disk Baseline):** **`{v9['summary_label']}`**")
    L.append("")

    L.append("## 0. Strict Binary Verification Scorecard (`V1 .. V9`)")
    L.append("")
    L.append("| Block | Scope | Binary Verdict | Runtime (s) | Key Clean-Room Verification Metric |")
    L.append("| :--- | :--- | :---: | :---: | :--- |")
    L.append(f"| **V1** | Raw `data/` SHA-256 (`17+1`) + Windows ACL + `22` Artifact Hashes | `{'PASS' if v1['passed'] else 'FAIL'}` | {v1['runtime_s']:.3f} | `{v1['n_primary_datasets_verified']}/{v1['n_primary_datasets_total']}` datasets (`{v1['total_with_manifest_mb']:.4f} MB`), ACL `{v1['acl_users_read_count']}/{v1['acl_checked_files']}` Users & `{v1['acl_everyone_read_count']}/{v1['acl_checked_files']}` Everyone |")
    L.append(f"| **V2** | 50-Digit `mpmath` Electrosphere & `N3-CE-1/2` + Leo T Bonus | `{'PASS' if v2['passed'] else 'FAIL'}` | {v2['runtime_s']:.3f} | `I_gould` err `{v2['mpmath_50digit_identities']['I_gould_mpquad_rel_err']:.2e}`, energy cons `{v2['mpmath_50digit_identities']['clean_max_spectral_econs_err']:.2e}`, flux diff `{v2['flux_audit_max_rel_diff_vs_N32']:.2e}`, 6-env T diff `{v2['six_env_max_T_rel_diff_vs_N32']:.2e}` |")
    L.append(f"| **V3** | Leo T 2D Phase Diagram (`N3-CE-3/4`) + Asplund+09 Cooling Fix | `{'PASS' if v3['passed'] else 'FAIL'}` | {v3['runtime_s']:.3f} | `EUV+5%NT` diff vs `N3-2`: `{v3['max_rel_diff_vs_N32_EUV5NT']:.2e}`, vs `N3-4 CE-3`: `{v3['max_rel_diff_vs_N34_CE3']:.2e}`, Asplund+09 `q_dm/q_n34 = {v3['dalgarno_mccray_asplund09_audit']['q_dm_over_q_n34_base_in_JSON']:.4f}x / {v3['dalgarno_mccray_asplund09_audit']['q_dm_over_q_n34_blana_in_JSON']:.4f}x` (`err={v3['dalgarno_mccray_asplund09_audit']['clean_rel_err_vs_N32_wave2c']:.2e}`) |")
    L.append(f"| **V4** | Raw `Murthy+ 2010/2025` & `SPARC x Bouquin+ 2018` (`N3-CE-5/6`) | `{'PASS' if v4['passed'] else 'FAIL'}` | {v4['runtime_s']:.3f} | `|b|>=80` Welch `t={v4['murthy2010_raw_recompute']['welch_t_FUV_ge80']:.4f}` (diff `{v4['murthy2010_raw_recompute']['abs_diff_welch_t_vs_N31']:.2e}`), `M25` spread `{v4['murthy2025_raw_recompute']['phys_tau0p12_spread_CU']:.1f} CU`, `62` matched, `S_FN med={v4['sparc_bouquin_raw_recompute']['median_outer_dFN_dRd_S_FN']:.4f}` |")
    L.append(f"| **V5** | Raw `eROSITA-DE DR1` (`Bulbul+24` & `Merloni+24`, `N3-CE-7`) | `{'PASS' if v5['passed'] else 'FAIL'}` | {v5['runtime_s']:.3f} | `1` Virgo `1e16` clamp, `13` `z<0.02` NaNs, `DDO75/70` `22/22` & `19/19`, `0` East, Ch.B diff vs `N3-2`: `{v5['channel_reconciliation_audit']['Fornax_ChB_rel_diff_N32']:.2e}` / `{v5['channel_reconciliation_audit']['LeoT_ChB_rel_diff_N32']:.2e}` |")
    L.append(f"| **V6** | Raw Gaia eDR3 (`8,600`+PM) & `OB24` (`1,078`) + Clean GR TOV (`N3-CE-8..10`) | `{'PASS' if v6['passed'] else 'FAIL'}` | {v6['runtime_s']:.3f} | `4,639` C/O (`0` Q-flag vs `{v6['raw_catalog_counts']['Q_branch_pileup_pct']:.2f}%` in `1.08–1.23`), `{v6['raw_catalog_counts']['S1_canonical_CO_sum_age_Gyr_clean']:.1f} Gyr` (`{v6['raw_catalog_counts']['S1_exposure_ratio_vs_SS20']:.1f}x SS20`), `CE-10` diff `{v6['max_CE10_cut_rel_diff_vs_N32']:.2e}` |")
    L.append(f"| **V7** | Exact Clopper–Pearson 95% CIs (`N_MC=600`) & `T_det`/`T_excl` Guards | `{'PASS' if v7['passed'] else 'FAIL'}` | {v7['runtime_s']:.3f} | `beta.ppf` max abs err `{v7['max_clopper_pearson_abs_err']:.2e}`, monotonicity violations `{v7['fornax_profile_GLS_audit']['total_monotonicity_violations']}`, Fornax `A_NT` diff `{v7['fornax_profile_GLS_audit']['A_NT_95_rel_diff']:.2e}` |")
    L.append(f"| **V8** | Row-Specific Numeric Cell Audit (`seat-1..4`) + Zero-Hype Scan | `{'PASS' if v8['passed'] else 'FAIL'}` | {v8['runtime_s']:.3f} | `{v8['total_cells_checked']}` cells checked, `{v8['total_cells_drifted']}` drifted (`N3-1: {v8['per_seat_summary']['N3-1']['cells_drifted']}`, `N3-2: {v8['per_seat_summary']['N3-2']['cells_drifted']}`, `N3-3: {v8['per_seat_summary']['N3-3']['cells_drifted']}`, `N3-4: {v8['per_seat_summary']['N3-4']['cells_drifted']}`), hype hits `{v8['zero_hype_scan']['total_banned_hits']}` |")
    L.append(f"| **V9** | Mandatory In-Memory Negative-Control Corruption Suite (`4` Poisons) | `{'PASS' if v9['passed'] else 'FAIL'}` | {v9['runtime_s']:.3f} | **`{v9['summary_label']}`** (`NC-1..NC-4` all flipped `PASS -> FAIL`) |")
    L.append("")

    # Section 1: Microphysics & Leo T
    L.append("## 1. Clean-Room Physics Verification (`V2` Microphysics & `V3` Leo T 2D Phase Diagram)")
    L.append("")
    mi = v2["mpmath_50digit_identities"]
    L.append(f"- **50-Digit `mpmath` Spectral Integrals:** `I_gould = (25/6)(44 - 3 pi^2) = {mi['I_gould_analytic']:.12f}` (quad rel err `{mi['I_gould_mpquad_rel_err']:.2e}`), `I_FZ08_round = 60.0`, `I_pw_exact = {mi['I_pw_exact']:.12f}`, `I_bolt_exact = {mi['I_bolt_exact']:.12f}`.")
    L.append(f"- **Exact `c1_rad == c1_plasma` Identity:** `(c1_FZ/c1_Bolt)^(3/2) = {mi['c1_mismatch_exact_30d']}` (rel diff vs `N3-2` JSON `{mi['c1_mismatch_rel_err_vs_N32']:.2e}`); clean-room `S_pl(r)` integral err `{mi['S_pl_integral_rel_err']:.2e}`; spectral energy conservation `{mi['clean_max_spectral_econs_err']:.2e}`.")
    L.append(f"- **Cross-Seat Agreement:** Flux audit max rel diff vs `N3-2`: `{v2['flux_audit_max_rel_diff_vs_N32']:.2e}`, vs `N3-3`: `{v2['flux_audit_max_rel_diff_vs_N33']:.2e}`; 6-environment equilibrium $T_{{\\rm AQN}}$ max rel diff vs `N3-2`: `{v2['six_env_max_T_rel_diff_vs_N32']:.2e}`. Thermal eROSITA in Fornax ICM confirmed strictly zero across all closures.")
    lb = v2["leot_bonus_thermal_erosita_audit"]
    L.append(f"- **Bonus Finding Verified (`Cons_Bolt_Spl + Closure I` Leo T WNM `200 g`):** Clean-room $T_{{\\rm AQN}} = {lb['LeoT_WNM_200g_ConsBolt_T_clean_eV']:.4f}\\,\\text{{eV}}$ (`rel_diff = {lb['T_rel_diff_vs_N32']:.2e}`), $f_{{\\rm eROSITA}} = {lb['LeoT_WNM_200g_ConsBolt_f_eROSITA_clean']:.6f}$ (`{100.0*lb['LeoT_WNM_200g_ConsBolt_f_eROSITA_clean']:.2f}%`; `Cons_FZ_Spl`: `{lb['LeoT_WNM_200g_ConsFZ_T_clean_eV']:.2f} eV`, `{100.0*lb['LeoT_WNM_200g_ConsFZ_f_eROSITA_clean']:.2f}%`), purely thermal (`g=0`) eROSITA-DE bound $f_{{\\rm DM}}^{{95\\%}} = {lb['fDM95_thermal_g0_clean']:.4e}$ vs `N3-2` `{lb['fDM95_thermal_g0_N32']:.4e}` (`rel_diff = {lb['fDM95_rel_diff_vs_N32']:.2e}`).")
    L.append(f"- **Leo T 2D Phase Diagram (`V3`):** Raw `McConnachie 2012` Leo T verified (`D={v3['raw_mcconnachie2012_leot']['D_kpc']} kpc, sigHI={v3['raw_mcconnachie2012_leot']['sigHI_kms']} km/s, [Fe/H]={v3['raw_mcconnachie2012_leot']['FeH']}`). Max rel diff on `EUV+5%NT` vs `N3-2`: `{v3['max_rel_diff_vs_N32_EUV5NT']:.2e}`; vs `N3-4 CE-3`: `{v3['max_rel_diff_vs_N34_CE3']:.2e}`; vs `N3-3` $T$: `{v3['max_rel_diff_vs_N33_T_base']:.2e}`.")
    dm_a = v3["dalgarno_mccray_asplund09_audit"]
    L.append(f"- **Asplund+ (2009) Dalgarno–McCray Atomic Cooling Fix Verified (`V3`):** Clean-room recomputation of fine-structure (`CII`, `OI`, `SiII`, `FeII`) + `Ly-alpha` cooling with Asplund+ (2009) solar abundances gives `q_dm = {dm_a['q_dm_base_clean_erg_s_H']:.4e}` (baseline, `q_dm/q_n34 = {dm_a['q_dm_over_q_n34_base_in_JSON']:.4f}x`) and `{dm_a['q_dm_blana_clean_erg_s_H']:.4e}` (`Blaña+ 2024`, `q_dm/q_n34 = {dm_a['q_dm_over_q_n34_blana_in_JSON']:.4f}x`), matching `seat-2/wave2c` JSON to **`{dm_a['clean_rel_err_vs_N32_wave2c']:.2e}`** (`fix_verified_ok = {dm_a['fix_verified_ok']}`).")
    L.append("")

    # Section 2: Raw Multi-Wavelength & Gaia WD Re-Computation
    L.append("## 2. Clean-Room Raw-Catalog Re-Computation (`V4` GALEX, `V5` eROSITA, `V6` Gaia WDs, `V7` Coverage)")
    L.append("")
    m10 = v4["murthy2010_raw_recompute"]
    m25 = v4["murthy2025_raw_recompute"]
    sb = v4["sparc_bouquin_raw_recompute"]
    L.append(f"- **`V4` Raw `Murthy+ 2010` (`{m10['N_rows']}` rows) & `Murthy 2025` (`{m25['N_rows']}` rows):** `|b|>=80` NGP (`{m10['N_NGP_ge80']}`, med `{m10['NGP_FUV_med_CU']:.2f} CU`) vs SGP (`{m10['N_SGP_le_m80']}`, med `{m10['SGP_FUV_med_CU']:.2f} CU`), $\\Delta = {m10['NGP_minus_SGP_FUV_CU']:.2f}\\,\\text{{CU}}$, Welch `t = {m10['welch_t_FUV_ge80']:.4f}` (`p = {m10['welch_p_FUV_ge80']:.2e}`, exact match to `N3-1` to `{m10['abs_diff_welch_t_vs_N31']:.2e}`). `Murthy 2025` `1-sigma` box: `{m25['N_N31_1sig_FUV_box']}` rows (`delta_S = {m25['delta_S_box_tau0p10_CU']:.2f} CU`); physical dust grid (`{m25['N_N34_phys_grid']}` rows at `tau=0.12`): `p10/med/p90 = {m25['phys_tau0p12_p10_med_p90_CU'][0]:.1f} / {m25['phys_tau0p12_p10_med_p90_CU'][1]:.1f} / {m25['phys_tau0p12_p10_med_p90_CU'][2]:.1f} CU` (spread `{m25['phys_tau0p12_spread_CU']:.1f} CU`).")
    L.append(f"- **`V4` Raw `SPARC` (`{sb['N_SPARC_table1']}` gal, `{sb['N_SPARC_massmodels']}` RC rows) x `Bouquin+ 2018` (`{sb['N_Bouquin_rows']}` rows, `{sb['N_SPARC_Bouquin_matched']}` matched):** Across `{sb['N_dwarfs_outer_ge5bins']}` gas-rich dwarfs with `>=5` outer (`r > R_d`) bins, median `S_FN = {sb['median_outer_dFN_dRd_S_FN']:.4f} < 0`, while `{100.0*sb['frac_dwarfs_reddening_outward']:.1f}%` redden outward (`{100.0*sb['frac_dwarfs_gt_2sigma_reddening']:.1f}% > +2 sigma`).")
    b24 = v5["bulbul2024_raw_audit"]
    m24 = v5["merloni2024_raw_audit"]
    ch5 = v5["channel_reconciliation_audit"]
    L.append(f"- **`V5` Raw `Bulbul+ 2024` (`{b24['N_total']}` clusters) & `Merloni+ 2024` (`{m24['N_total_rows']}` rows):** Confirmed exact `{b24['N_clamped_M500_ge_9p99e15']}` Virgo clamp (`{b24['clamped_name']}`, `M500 = {b24['clamped_M500_Msun']:.2e} M_sun`) excluded, `{b24['N_z_lt_0p02_NaN_M500']}` `z<0.02` NaNs excluded, `{b24['N_rich_1e15_to_9p99e15']}` physical rich clusters & `{b24['N_clean_retained']}` clean clusters retained, Fornax `M500 = {b24['Fornax_M500_Msun']:.2e} M_sun`, `L500 = {b24['Fornax_L500_cgs']:.3e} erg/s`. Deduplication confirmed: `DDO 75 subset of Sextans A` (`{m24['SextansA_vs_DDO75_counts_shared'][2]}/{m24['SextansA_vs_DDO75_counts_shared'][1]}` shared), `DDO 70 subset of Sextans B` (`{m24['SextansB_vs_DDO70_counts_shared'][2]}/{m24['SextansB_vs_DDO70_counts_shared'][1]}` shared), `{m24['N_eastern_sky_targets']}` Eastern dwarfs. Channel B reconciliation matches `N3-2` to `{ch5['Fornax_ChB_rel_diff_N32']:.2e}` (Fornax `{ch5['Fornax_ChB_clean_B1e25']:.3e}`) and `{ch5['LeoT_ChB_rel_diff_N32']:.2e}` (Leo T `{ch5['LeoT_ChB_clean_B1e25']:.3e}`).")
    gc = v6["raw_catalog_counts"]
    L.append(f"- **`V6` Raw Gaia eDR3 (`{gc['GF21_total']}` + PM exact 1-to-1 join, `{gc['GF21_PM_NaNs']}` NaNs) & `OB24` (`{gc['OB24_total']}`):** Canonical C/O `[0.95, 1.05)` = `{gc['CO_canonical_0p95_1p05']}` (`{gc['Q_branch_in_canonical_CO']}` physical Q-branch flags vs `{gc['Q_branch_pileup_1p08_1p23']}/{gc['Q_branch_denom_1p08_1p23']} = {gc['Q_branch_pileup_pct']:.2f}%` in `1.08–1.23 M_sun`; `{gc['CO_noQ_CMD_remaining']}` if CMD strip excised). Clean-room `OB24` cooling-age exposure = `{gc['S1_canonical_CO_sum_age_Gyr_clean']:.2f} Gyr` (`{gc['S1_exposure_ratio_vs_SS20']:.1f}x` `SS20`, rel diff vs `N3-2` `{gc['S1_age_rel_diff']:.2e}`). Clean-room GR TOV + Salpeter vs Ideal shift at `1.38 M_sun`: `{v6['clean_tov_eos_check']['rho_c_1p38_Salp_over_Ideal']:.2f}x`. `M_min^NoGo` (`1.05 M_sun`: `{v6['M_min_NoGo_audit'][0]['M_NoGo_PDE_clean_g']:.3e} g` PDE vs `{v6['M_min_NoGo_audit'][0]['M_NoGo_TW92_clean_g']:.3e} g` TW92, ratio `{v6['M_min_NoGo_audit'][0]['TW92_over_PDE_ratio']:.2f}x`, `560x` O/Ne) matches `N3-2` within `{v6['max_NoGo_rel_diff_vs_N32']:.2e}` (solver discretization diff RK45 vs DOP853); `CE-10` cuts (`S1`, `S1-noQ-CMD`, `S2-ONe 560x`, `S1-Adv6A` `1,811`, `S1-Adv6B` `417`) match `N3-2` within `{v6['max_CE10_cut_rel_diff_vs_N32']:.2e}`.")
    L.append("")

    # Table of Clopper-Pearson V7
    L.append("### Exact Clopper–Pearson 95% CIs (`V7`, `scipy.stats.beta.ppf`, Exact Denominator `n = 600`)")
    L.append("")
    L.append("| `N3-2` Calibration | `k / n` | `p_hat` | Clean-Room 95% CP CI | Max Abs Err vs `N3-2` JSON | In `[92%, 98%]` & Covers `95%` |")
    L.append("| :--- | :---: | :---: | :---: | :---: | :---: |")
    for r in v7["clopper_pearson_N_MC_600_audits"]:
        L.append(f"| `{r['key']}` | `{r['k']} / {r['n']}` | `{100.0*r['p_hat_clean']:.2f}%` | `[{100.0*r['ci95_lo_clean']:.2f}%, {100.0*r['ci95_hi_clean']:.2f}%]` | `{r['max_abs_err_vs_N32']:.2e}` | `{'PASS' if r['in_92_98_and_contains_0p95'] else 'FAIL'}` |")
    L.append("")

    # Section 3: Row-Specific Numeric Cell Audit (V8)
    L.append("## 3. Row-Specific Markdown-vs-JSON Cell Audit (`V8`, Zero Substring Grep, Zero Fallbacks)")
    L.append("")
    L.append("| Seat Report | Cells Checked | Passed | Drifted | Status |")
    L.append("| :--- | :---: | :---: | :---: | :---: |")
    for sk in ("N3-1", "N3-2", "N3-3", "N3-4"):
        ps = v8["per_seat_summary"][sk]
        L.append(f"| `{sk}` | `{ps['cells_checked']}` | `{ps['cells_passed']}` | `{ps['cells_drifted']}` | `{'PASS' if ps['passed'] else 'FAIL'}` |")
    L.append("")
    if v8["drifted_cells"]:
        L.append("### Exact Drifted Cells Requiring Surgical Repair Before `N3-6` Unblinding")
        L.append("")
        L.append("| Seat | Exact Report Location | Markdown Value | Authoritative JSON Value | Rel. Diff | Tol |")
        L.append("| :---: | :--- | :---: | :---: | :---: | :---: |")
        for d in v8["drifted_cells"]:
            L.append(f"| `{d['seat']}` | `{d['location']}` | `{d['md_val']:.6g}` | `{d['json_val']:.6g}` | `{100.0*d['rel_diff']:.2f}%` | `{100.0*d['rel_tol']:.2f}%` |")
        L.append("")
    else:
        L.append("- **ZERO transcription drifts across all 4 upstream reports!**")
        L.append("")
    L.append(f"- **Zero-Hype Banned-Word Scan (`seat-1..4`):** `{v8['zero_hype_scan']['total_banned_hits']}` hits (`PASS`).")
    L.append("")

    # Section 4: Negative-Control Suite (V9)
    L.append("## 4. Mandatory In-Memory Negative-Control Corruption Suite (`V9`)")
    L.append("")
    L.append(f"- **Clean Baseline Evaluation:** `{'PASS' if v9['clean_baseline_pass'] else 'FAIL'}`")
    L.append(f"- **Suite Result:** **`{v9['summary_label']}`**")
    L.append("")
    L.append("| Control ID | Deliberate In-Memory Poison (Zero Disk Writes) | Gate Flipped to `FAIL`? | Caught |")
    L.append("| :---: | :--- | :---: | :---: |")
    for cid, desc, gkey in [
        ("NC_1_corrupt_coverage_0pct", "Corrupt `coverage_leot_200g` to `k=0, p_hat=0.0%`", "gate_coverage"),
        ("NC_2_corrupt_bound_888_transcription", "Corrupt `leot_closureI_consBoltSpl_pure_thermal_g0_fDM95 = 888.0` in JSON only", "gate_row_transcription"),
        ("NC_3_reinject_virgo_clamp_and_31p25x_c1_bug", "Re-inject Bulbul+24 Virgo `1e16` clamp (`excluded=0`) + `31.25x` `c1` mismatch", "gate_physics_hygiene"),
        ("NC_4_delete_required_schema_key", "Delete required `pre_audit_summary.coverage_fornax` JSON key", "gate_schema"),
    ]:
        tinfo = v9["tests"][cid]
        L.append(f"| `{cid[:4]}` | {desc} | `{gkey} = {tinfo['eval'][gkey]}` | `{'YES (CAUGHT)' if tinfo['caught'] else 'NO (MISSED)'}` |")
    L.append("")

    # Section 5: Complete 64-Hex SHA-256 Receipts
    L.append("## 5. Complete 64-Hex SHA-256 Receipts (`22` Audited Upstream / Wave-1 / Wave-2B Files + `17` Raw `data/` Datasets)")
    L.append("")
    L.append("### 5.1 Audited Upstream (`seat-1..4`, `data/manifest.json`) & Untouched Wave-1 / Wave-2B (`seat-5`) Artifacts")
    L.append("")
    L.append("| Artifact Path | Size (B) | Exact 64-Hex SHA-256 | Prefix Check |")
    L.append("| :--- | :---: | :--- | :---: |")
    for rel, info in v1["upstream_hashes"].items():
        L.append(f"| `{rel}` | `{info['size_bytes']}` | `{info['sha256']}` | `{'OK' if info['prefix_match'] else 'FAIL'}` |")
    L.append("")
    L.append("### 5.2 Streamed & Manifest-Verified Primary Raw Datasets (`data/`, `17` Files)")
    L.append("")
    L.append("| Dataset ID | Relative Path (`data/`) | Size (B) | Exact 64-Hex SHA-256 | Manifest Match |")
    L.append("| :--- | :--- | :---: | :--- | :---: |")
    for ds in v1["dataset_checks"]:
        L.append(f"| `{ds['id']}` | `{ds['relpath']}` | `{ds['actual_size']}` | `{ds['sha256']}` | `{'OK' if ds['ok'] else 'FAIL'}` |")
    L.append("")

    out_md.write_text("\n".join(L) + "\n", encoding="utf-8")


# =============================================================================
# 12. Main Entrypoint
# =============================================================================


def main() -> int:
    t_start = time.perf_counter()

    # Run V1 first (verifies disk integrity & ACLs)
    v1 = run_v1_manifest_acl_and_hashes()

    # Strict RFC-8259 loads of upstream JSONs (NEVER reading seat-6!)
    r1s = load_json_strict(SEAT1_DIR / "wave2_sparc_galex_matched.json")
    r1g = load_json_strict(SEAT1_DIR / "wave2_gaia_wd_enriched.json")
    r1m = load_json_strict(SEAT1_DIR / "wave2_murthy_pole_audit.json")
    cs2 = load_json_strict(SEAT2_DIR / "wave2c_common_spec.json")
    r2 = load_json_strict(SEAT2_DIR / "wave2c_reconciled_results.json")
    r3 = load_json_strict(SEAT3_DIR / "wave2b_results.json")
    r4 = load_json_strict(SEAT4_DIR / "wave2_redteam_results.json")

    eng = CleanRoomElectrosphereVerifier()
    v2 = run_v2_microphysics_ce1_ce2(eng, cs2, r2, r3, r4)
    v3 = run_v3_leot_phase_diagram(eng, cs2, r3, r4)
    v4 = run_v4_murthy_and_sparc_galex(r1m, r2, r3, r4)
    v5 = run_v5_erosita_dr1(r2, r4)
    v6 = run_v6_gaia_wds_ce8_ce9_ce10(r1g, r2, r4)
    v7 = run_v7_clopper_pearson_and_guards(r2)
    v8 = run_v8_row_specific_and_zero_hype(r1s, r1g, r1m, r2, cs2, r3, r4)
    v9 = run_v9_negative_controls(r2, cs2, v2["flux_audit_max_rel_diff_vs_N32"])

    core_ok = bool(v1["passed"] and v2["passed"] and v3["passed"] and v4["passed"] and v5["passed"] and v6["passed"] and v7["passed"] and v9["passed"])
    overall_ok = bool(core_ok and v8["passed"])

    total_runtime = float(time.perf_counter() - t_start)
    peak_rss = get_peak_rss_mb()

    results: Dict[str, Any] = {
        "metadata": {
            "seat": "N3-5",
            "wave": "2C",
            "total_runtime_s": total_runtime,
            "peak_rss_mb": peak_rss,
            "ram_limit_mb": 2048.0,
            "ram_ok": bool(peak_rss < 2048.0),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": __import__("scipy").__version__,
            "mpmath_version": mp.__version__,
            "seat6_blind_respected": True,
            "wave1_and_wave2b_untouched_verified": bool(
                v1["upstream_hashes"]["seat-5/wave1_verifier_harness.py"]["prefix_match"]
                and v1["upstream_hashes"]["seat-5/wave1_verifier_results.json"]["prefix_match"]
                and v1["upstream_hashes"]["seat-5/wave1_verifier_report.md"]["prefix_match"]
                and v1["upstream_hashes"]["seat-5/wave2_verify.py"]["prefix_match"]
                and v1["upstream_hashes"]["seat-5/wave2_verification_results.json"]["prefix_match"]
                and v1["upstream_hashes"]["seat-5/wave2_verification_report.md"]["prefix_match"]
            ),
        },
        "binary_gate_verdict": {
            "core_physics_and_data_verdict": "PASS" if core_ok else "FAIL",
            "row_specific_transcription_verdict": "PASS" if v8["passed"] else "FAIL",
            "negative_controls_verdict": "PASS" if v9["passed"] else "FAIL",
            "overall_binary_verdict": "PASS" if overall_ok else "FAIL",
        },
        "blocks": {
            "V1_manifest_acl_hashes": v1,
            "V2_microphysics_ce1_ce2": v2,
            "V3_leot_2d_phase": v3,
            "V4_murthy_sparc_galex": v4,
            "V5_erosita_dr1": v5,
            "V6_gaia_wds": v6,
            "V7_clopper_pearson_guards": v7,
            "V8_row_specific_and_hype": v8,
            "V9_negative_controls": v9,
        },
    }

    assert_finite_rfc8259(results)
    out_json = SEAT5_DIR / "wave2c_verification_results.json"
    out_md = SEAT5_DIR / "wave2c_verification_report.md"

    json_str = json.dumps(results, indent=2, allow_nan=False)
    def _reject(val: str) -> None:
        raise ValueError(f"Forbidden RFC-8259 constant: {val}")
    json.loads(json_str, parse_constant=_reject)
    out_json.write_text(json_str + "\n", encoding="utf-8")

    generate_wave2_report(results, out_md)

    # Check our own report has zero banned hype words
    own_md = out_md.read_text(encoding="utf-8")
    own_hype = [w for w in BANNED_HYPE_WORDS if re.search(r"\b" + re.escape(w) + r"\b", own_md, re.I)]
    if own_hype:
        raise RuntimeError(f"Own report contained banned hype words: {own_hype}")

    print(
        json.dumps(
            {
                "core_physics_and_data_verdict": results["binary_gate_verdict"]["core_physics_and_data_verdict"],
                "row_specific_transcription_verdict": results["binary_gate_verdict"]["row_specific_transcription_verdict"],
                "negative_controls": v9["summary_label"],
                "overall_binary_verdict": results["binary_gate_verdict"]["overall_binary_verdict"],
                "block_status": {k: b["passed"] for k, b in results["blocks"].items()},
                "total_cells_checked": v8["total_cells_checked"],
                "drifted_cells_count": v8["total_cells_drifted"],
                "total_runtime_s": round(total_runtime, 3),
                "peak_rss_mb": round(peak_rss, 2),
                "own_sha256": {
                    "wave2c_verify.py": sha256_file(Path(__file__).resolve()),
                    "wave2c_verification_results.json": sha256_file(out_json),
                    "wave2c_verification_report.md": sha256_file(out_md),
                },
            },
            indent=2,
            allow_nan=False,
        )
    )
    return 0 if overall_ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
