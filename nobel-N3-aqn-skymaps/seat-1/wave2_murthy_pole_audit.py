#!/usr/bin/env python3
"""
Seat N3-1 Wave 2 Script 3: Direct Real-Data Audit of Murthy, Overduin et al. (2608.22231v2, Nov 2026)
using Murthy+ 2010 (31,902 all-sky GALEX CU bins) & Murthy 2025 (5,992 NGP dust-scatter rows),
cross-checked against exact Gould-Maxon-Corman + plasma-horizon AQN spectra and Flambaum+ (2405.17775v2).

Outputs: seat-1/wave2_murthy_pole_audit.json (strict RFC-8259 JSON, zero NaN/Inf)
Hardware: CPU-only, 2 threads max, RAM < 2 GB, ZERO GPU.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import integrate, optimize, stats

SEAT1_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SEAT1_DIR.parent
sys.path.insert(0, str(SEAT1_DIR))

import aqn_data_loader as dl  # noqa: E402

# Exact physical constants (CODATA 2018/2022)
HC_EV_A = 12398.419843320026
ME_EV = 510998.95
ALPHA_EM = 1.0 / 137.035999084
C1_BOLT = 2.0 / ((2.0 * math.pi) ** 1.5)

# Murthy, Overduin+ (arXiv:2608.22231v2, Nov 2026) exact published Galactic-pole benchmarks
MURTHY26_FUV_LAM_A = 1530.0
MURTHY26_NUV_LAM_A = 2360.0
MURTHY26_OMEGA_FUV_EV = HC_EV_A / MURTHY26_FUV_LAM_A  # 8.10354 eV
MURTHY26_OMEGA_NUV_EV = HC_EV_A / MURTHY26_NUV_LAM_A  # 5.25357 eV
MURTHY26_FUV_EXCESS = 165.0
MURTHY26_FUV_EXCESS_ERR = 18.0
MURTHY26_NUV_EXCESS = 346.0
MURTHY26_NUV_EXCESS_ERR = 34.0
MURTHY26_RATIO_NUV_FUV = MURTHY26_NUV_EXCESS / MURTHY26_FUV_EXCESS  # 2.0970
MURTHY26_RATIO_ERR_STAT = MURTHY26_RATIO_NUV_FUV * math.hypot(
    MURTHY26_NUV_EXCESS_ERR / MURTHY26_NUV_EXCESS,
    MURTHY26_FUV_EXCESS_ERR / MURTHY26_FUV_EXCESS,
)  # 0.3075

# Flambaum, Samsonov & Vong (arXiv:2405.17775v2, Jan 2025) verified bounds:
# 2e24 < A < 8e25, 0.1 <= kappa < 0.25
FLAMBAUM24_B_MIN = 2.0e24
FLAMBAUM24_B_MAX = 8.0e25
FLAMBAUM24_M_MIN_G = float(dl.aqn_mass_from_B(FLAMBAUM24_B_MIN))  # 3.345 g
FLAMBAUM24_M_MAX_G = float(dl.aqn_mass_from_B(FLAMBAUM24_B_MAX))  # 133.81 g


def clean_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


def assert_strict_rfc8259(path: Path) -> None:
    def _bad(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant in {path}: {c}")

    with open(path, "r", encoding="utf-8") as f:
        json.loads(f.read(), parse_constant=_bad)


# ---------------------------------------------------------------------------
# Exact Gould-Maxon-Corman e+e+ Quadrupole & Plasma-Horizon Spectral Ratio
# ---------------------------------------------------------------------------
def f_gould(y: float) -> float:
    if y <= 0.0 or y >= 1.0:
        return 0.0
    s = math.sqrt(1.0 - y)
    t1 = (17.0 - 3.0 * (y ** 2) / ((2.0 - y) ** 2)) * s
    t2 = (12.0 * ((2.0 - y) ** 4) - 7.0 * (y ** 2) * ((2.0 - y) ** 2) - 3.0 * (y ** 4)) / ((2.0 - y) ** 3)
    return t1 + t2 * math.log((1.0 + s) / math.sqrt(y))


def g_exact_ee(x: float) -> float:
    """Exact thermally averaged e+e+ quadrupole function g_exact(x) = int_x^inf u e^-u F_Gould(x/u) du."""
    if x <= 0.0:
        return 0.0
    # Change variable y = x/u -> u = x/y, du = -x/y^2 dy, y in (0, 1)
    def integrand(y: float) -> float:
        u = x / y
        if u > 700.0:
            return 0.0
        return (x ** 2 / (y ** 3)) * math.exp(-u) * f_gould(y)

    val, _ = integrate.quad(integrand, 1e-6, 1.0 - 1e-9, epsabs=1e-12, epsrel=1e-9, limit=120)
    return float(val)


def h_fz08(x: float) -> float:
    H = (17.0 - 12.0 * math.log(x / 2.0)) if x < 1.0 else (17.0 + 12.0 * math.log(2.0))
    return (1.0 + x) * math.exp(-x) * H


def s_plasma(r: float) -> float:
    """Exact C^1 plasma-horizon transmission factor S_pl(omega / omega_p0) (Seat N3-2 Eq. 1.3)."""
    if r <= 0.0:
        return 0.0
    if r <= 1.0:
        return (3.0 * math.pi / 16.0) * (r ** 3)
    inv_r = 1.0 / r
    return (3.0 / 8.0) * (r ** 3) * (
        math.asin(inv_r) - inv_r * (1.0 - 2.0 * inv_r ** 2) * math.sqrt(max(0.0, 1.0 - inv_r ** 2))
    )


def omega_p0_eV(T_eV: float, c1: float = C1_BOLT) -> float:
    return math.sqrt(4.0 * math.pi * ALPHA_EM * c1) * (ME_EV ** 0.25) * (T_eV ** 0.75)


def aqn_cu_ratio_nuv_fuv(T_eV: float, model: str = "gould_exact") -> float:
    """
    Exact photon-unit ratio I_CU(2360 A) / I_CU(1530 A).
    Since I_lambda = (dF/domega) * |domega/dlambda| ~ omega^2 (dF/domega)
    and I_CU = I_lambda / E_gamma ~ omega * (dF/domega):
      I_CU(NUV) / I_CU(FUV) = [omega_NUV * spec(omega_NUV, T)] / [omega_FUV * spec(omega_FUV, T)].
    """
    x_n = MURTHY26_OMEGA_NUV_EV / T_eV
    x_f = MURTHY26_OMEGA_FUV_EV / T_eV
    if model == "gould_exact":
        sn, sf = g_exact_ee(x_n), g_exact_ee(x_f)
    elif model == "gould_plasma":
        wp = omega_p0_eV(T_eV, C1_BOLT)
        sn = g_exact_ee(x_n) * s_plasma(MURTHY26_OMEGA_NUV_EV / wp)
        sf = g_exact_ee(x_f) * s_plasma(MURTHY26_OMEGA_FUV_EV / wp)
    elif model == "fz08":
        sn, sf = h_fz08(x_n), h_fz08(x_f)
    else:
        raise ValueError(model)
    if sf <= 0.0:
        return float("inf")
    return float((MURTHY26_OMEGA_NUV_EV * sn) / (MURTHY26_OMEGA_FUV_EV * sf))


def solve_T_for_ratio(target_ratio: float, model: str) -> float:
    def f(T: float) -> float:
        return math.log(aqn_cu_ratio_nuv_fuv(T, model)) - math.log(target_ratio)

    return float(optimize.brentq(f, 0.35, 30.0))


def fit_cosecant(df_sub: pd.DataFrame, col: str) -> Dict[str, Any]:
    """Fit I(|b|) = I0 + m * csc(|b|) via OLS and Huber-like trimmed check (5-95%)."""
    m = df_sub[col].notna() & df_sub["GLAT"].notna() & (df_sub["GLAT"].abs() > 5.0)
    sub = df_sub[m]
    x = 1.0 / np.sin(np.deg2rad(np.abs(sub["GLAT"].to_numpy(dtype=float))))
    y = sub[col].to_numpy(dtype=float)
    # Trim extreme 2% stellar/nebula spikes for robust diffuse estimate alongside full OLS
    p02, p98 = np.percentile(y, [2.0, 98.0])
    mt = (y >= p02) & (y <= p98)
    slope_all, inter_all, r_all, _, se_slope_all = stats.linregress(x, y)
    slope_tr, inter_tr, r_tr, _, se_slope_tr = stats.linregress(x[mt], y[mt])
    return {
        "n_bins": int(len(y)),
        "ols_intercept_CU": float(inter_all),
        "ols_slope_cscb_CU": float(slope_all),
        "ols_se_slope_CU": float(se_slope_all),
        "ols_pearson_r": float(r_all),
        "trimmed_2_98_intercept_CU": float(inter_tr),
        "trimmed_2_98_slope_cscb_CU": float(slope_tr),
        "trimmed_2_98_se_slope_CU": float(se_slope_tr),
        "trimmed_2_98_pearson_r": float(r_tr),
        "at_pole_csc1_trimmed_CU": float(inter_tr + slope_tr),
    }


def main() -> None:
    m10 = dl.load_murthy2010_diffuse_sky()
    m25 = dl.load_murthy2025_ngp_dust_params()

    # Keep positive finite physical FUV/NUV bins for ratio analysis
    m10 = m10.copy()
    m10["abs_b"] = m10["GLAT"].abs()
    m10["csc_b"] = 1.0 / np.sin(np.deg2rad(np.maximum(m10["abs_b"], 1.0)))
    valid_ratio = (m10["FUV_CU"] > 50.0) & (m10["NUV_CU"] > 50.0)
    m10["NUV_over_FUV"] = np.where(valid_ratio, m10["NUV_CU"] / m10["FUV_CU"], np.nan)
    m10["TNUV_over_TFUV"] = np.where((m10["TFUV_CU"] > 50.0) & (m10["TNUV_CU"] > 50.0), m10["TNUV_CU"] / m10["TFUV_CU"], np.nan)

    # 1. Latitude profile of Murthy+2010 across |b| bands + NGP vs SGP hemispheric comparison
    lat_bins = [
        ("15_30", 15.0, 30.0),
        ("30_45", 30.0, 45.0),
        ("45_60", 45.0, 60.0),
        ("60_70", 60.0, 70.0),
        ("70_80", 70.0, 80.0),
        ("80_90_poles", 80.0, 90.0),
    ]
    lat_table: List[Dict[str, Any]] = []
    for name, b0, b1 in lat_bins:
        sub = m10[(m10["abs_b"] >= b0) & (m10["abs_b"] <= b1)]
        sub_n = sub[sub["GLAT"] > 0]
        sub_s = sub[sub["GLAT"] < 0]
        r_med = float(sub["NUV_over_FUV"].median())
        r_iqr = [float(sub["NUV_over_FUV"].quantile(0.25)), float(sub["NUV_over_FUV"].quantile(0.75))]
        lat_table.append(
            {
                "band": name,
                "b_min_deg": b0,
                "b_max_deg": b1,
                "n_bins": int(len(sub)),
                "n_NGP": int(len(sub_n)),
                "n_SGP": int(len(sub_s)),
                "FUV_CU_p10_p50_p90": [float(sub["FUV_CU"].quantile(q)) for q in (0.10, 0.50, 0.90)],
                "NUV_CU_p10_p50_p90": [float(sub["NUV_CU"].quantile(q)) for q in (0.10, 0.50, 0.90)],
                "TFUV_CU_median": float(sub["TFUV_CU"].median()),
                "TNUV_CU_median": float(sub["TNUV_CU"].median()),
                "NUV_over_FUV_median": r_med,
                "NUV_over_FUV_IQR": r_iqr,
                "NGP_FUV_median_CU": float(sub_n["FUV_CU"].median()) if len(sub_n) else None,
                "SGP_FUV_median_CU": float(sub_s["FUV_CU"].median()) if len(sub_s) else None,
                "NGP_NUV_median_CU": float(sub_n["NUV_CU"].median()) if len(sub_n) else None,
                "SGP_NUV_median_CU": float(sub_s["NUV_CU"].median()) if len(sub_s) else None,
                "NGP_NUV_over_FUV_median": float(sub_n["NUV_over_FUV"].median()) if len(sub_n) else None,
                "SGP_NUV_over_FUV_median": float(sub_s["NUV_over_FUV"].median()) if len(sub_s) else None,
            }
        )

    # 2. Direct NGP vs SGP Galactic-pole asymmetry test (|b| > 80 and |b| > 75)
    pole_tests: Dict[str, Any] = {}
    for bcut in (75.0, 80.0):
        ngp = m10[m10["GLAT"] >= bcut]
        sgp = m10[m10["GLAT"] <= -bcut]
        t_fuv, p_fuv = stats.ttest_ind(ngp["FUV_CU"], sgp["FUV_CU"], equal_var=False)
        t_nuv, p_nuv = stats.ttest_ind(ngp["NUV_CU"], sgp["NUV_CU"], equal_var=False)
        t_rat, p_rat = stats.ttest_ind(ngp["NUV_over_FUV"].dropna(), sgp["NUV_over_FUV"].dropna(), equal_var=False)
        pole_tests[f"abs_b_ge_{int(bcut)}"] = {
            "n_NGP": int(len(ngp)),
            "n_SGP": int(len(sgp)),
            "NGP_FUV_med_mean_p10_CU": [float(ngp["FUV_CU"].median()), float(ngp["FUV_CU"].mean()), float(ngp["FUV_CU"].quantile(0.10))],
            "SGP_FUV_med_mean_p10_CU": [float(sgp["FUV_CU"].median()), float(sgp["FUV_CU"].mean()), float(sgp["FUV_CU"].quantile(0.10))],
            "NGP_minus_SGP_FUV_med_CU": float(ngp["FUV_CU"].median() - sgp["FUV_CU"].median()),
            "welch_FUV_t_p": [float(t_fuv), float(p_fuv)],
            "NGP_NUV_med_mean_p10_CU": [float(ngp["NUV_CU"].median()), float(ngp["NUV_CU"].mean()), float(ngp["NUV_CU"].quantile(0.10))],
            "SGP_NUV_med_mean_p10_CU": [float(sgp["NUV_CU"].median()), float(sgp["NUV_CU"].mean()), float(sgp["NUV_CU"].quantile(0.10))],
            "NGP_minus_SGP_NUV_med_CU": float(ngp["NUV_CU"].median() - sgp["NUV_CU"].median()),
            "welch_NUV_t_p": [float(t_nuv), float(p_nuv)],
            "NGP_NUV_over_FUV_med": float(ngp["NUV_over_FUV"].median()),
            "SGP_NUV_over_FUV_med": float(sgp["NUV_over_FUV"].median()),
            "welch_ratio_t_p": [float(t_rat), float(p_rat)],
        }

    # 3. Cosecant-law DGL + gas-disk latitude correlation slopes (|b| >= 30 and |b| >= 60)
    csc_fits = {
        "all_abs_b_ge_30": {
            "FUV_CU": fit_cosecant(m10[m10["abs_b"] >= 30.0], "FUV_CU"),
            "NUV_CU": fit_cosecant(m10[m10["abs_b"] >= 30.0], "NUV_CU"),
            "NUV_over_FUV": fit_cosecant(m10[m10["abs_b"] >= 30.0], "NUV_over_FUV"),
        },
        "high_lat_abs_b_ge_60": {
            "FUV_CU": fit_cosecant(m10[m10["abs_b"] >= 60.0], "FUV_CU"),
            "NUV_CU": fit_cosecant(m10[m10["abs_b"] >= 60.0], "NUV_CU"),
            "NUV_over_FUV": fit_cosecant(m10[m10["abs_b"] >= 60.0], "NUV_over_FUV"),
        },
        "NGP_b_ge_60": {
            "FUV_CU": fit_cosecant(m10[m10["GLAT"] >= 60.0], "FUV_CU"),
            "NUV_CU": fit_cosecant(m10[m10["GLAT"] >= 60.0], "NUV_CU"),
        },
        "SGP_b_le_m60": {
            "FUV_CU": fit_cosecant(m10[m10["GLAT"] <= -60.0], "FUV_CU"),
            "NUV_CU": fit_cosecant(m10[m10["GLAT"] <= -60.0], "NUV_CU"),
        },
    }

    # 4. Murthy 2025 NGP dust-scatter grid (5,992 rows) audit inside Murthy+ (Nov 2026) 1-sigma (a, g) boxes!
    # S_dust(tau) = p0(a,g)*tau + p1(a,g)*tau^2 [CU]
    box_fuv = m25[(m25["a"] >= 0.54) & (m25["a"] <= 0.71) & (m25["g"] >= 0.74) & (m25["g"] <= 0.83)]
    box_nuv = m25[(m25["a"] >= 0.66) & (m25["a"] <= 0.73) & (m25["g"] >= 0.71) & (m25["g"] <= 0.77)]
    dust_grid_audit: Dict[str, Any] = {
        "n_total_grid_rows": int(len(m25)),
        "a_range": [float(m25["a"].min()), float(m25["a"].max())],
        "g_range": [float(m25["g"].min()), float(m25["g"].max())],
        "murthy26_FUV_1sig_box": {
            "a_range": [0.54, 0.71],
            "g_range": [0.74, 0.83],
            "n_grid_pts": int(len(box_fuv)),
            "p0_min_med_max_CU_per_tau": [float(box_fuv["p0"].min()), float(box_fuv["p0"].median()), float(box_fuv["p0"].max())],
            "p1_min_med_max_CU_per_tau2": [float(box_fuv["p1"].min()), float(box_fuv["p1"].median()), float(box_fuv["p1"].max())],
            "S_dust_at_tau_0p10_min_med_max_CU": [
                float((box_fuv["p0"] * 0.10 + box_fuv["p1"] * 0.01).min()),
                float((box_fuv["p0"] * 0.10 + box_fuv["p1"] * 0.01).median()),
                float((box_fuv["p0"] * 0.10 + box_fuv["p1"] * 0.01).max()),
            ],
            "S_dust_at_tau_0p15_min_med_max_CU": [
                float((box_fuv["p0"] * 0.15 + box_fuv["p1"] * 0.0225).min()),
                float((box_fuv["p0"] * 0.15 + box_fuv["p1"] * 0.0225).median()),
                float((box_fuv["p0"] * 0.15 + box_fuv["p1"] * 0.0225).max()),
            ],
            "delta_S_dust_span_at_tau_0p10_CU": float((box_fuv["p0"] * 0.10 + box_fuv["p1"] * 0.01).max() - (box_fuv["p0"] * 0.10 + box_fuv["p1"] * 0.01).min()),
            "delta_S_dust_span_at_tau_0p15_CU": float((box_fuv["p0"] * 0.15 + box_fuv["p1"] * 0.0225).max() - (box_fuv["p0"] * 0.15 + box_fuv["p1"] * 0.0225).min()),
        },
        "murthy26_NUV_1sig_box": {
            "a_range": [0.66, 0.73],
            "g_range": [0.71, 0.77],
            "n_grid_pts": int(len(box_nuv)),
            "p0_min_med_max_CU_per_tau": [float(box_nuv["p0"].min()), float(box_nuv["p0"].median()), float(box_nuv["p0"].max())],
            "S_dust_at_tau_0p10_min_med_max_CU": [
                float((box_nuv["p0"] * 0.10 + box_nuv["p1"] * 0.01).min()),
                float((box_nuv["p0"] * 0.10 + box_nuv["p1"] * 0.01).median()),
                float((box_nuv["p0"] * 0.10 + box_nuv["p1"] * 0.01).max()),
            ],
            "delta_S_dust_span_at_tau_0p10_CU": float((box_nuv["p0"] * 0.10 + box_nuv["p1"] * 0.01).max() - (box_nuv["p0"] * 0.10 + box_nuv["p1"] * 0.01).min()),
        },
        "full_grid_forward_scattering_g_ge_0p5_p0_range_CU_per_tau": [
            float(m25[m25["g"] >= 0.5]["p0"].min()),
            float(m25[m25["g"] >= 0.5]["p0"].max()),
        ],
    }

    # 5. Exact AQN Electrosphere Spectral Test of Murthy+ (Nov 2026) NUV/FUV = 2.097 +/- 0.308 (and +/- 0.50)
    T_grid = [0.5, 0.87, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 10.0]
    spec_table = []
    for T in T_grid:
        spec_table.append(
            {
                "T_AQN_eV": T,
                "NUV_over_FUV_CU_gould_exact": aqn_cu_ratio_nuv_fuv(T, "gould_exact"),
                "NUV_over_FUV_CU_gould_plasma": aqn_cu_ratio_nuv_fuv(T, "gould_plasma"),
                "NUV_over_FUV_CU_fz08": aqn_cu_ratio_nuv_fuv(T, "fz08"),
            }
        )

    T_req_summary = {}
    for mod in ("gould_exact", "gould_plasma", "fz08"):
        T_cent = solve_T_for_ratio(MURTHY26_RATIO_NUV_FUV, mod)
        T_lo = solve_T_for_ratio(MURTHY26_RATIO_NUV_FUV + MURTHY26_RATIO_ERR_STAT, mod)
        T_hi = solve_T_for_ratio(MURTHY26_RATIO_NUV_FUV - MURTHY26_RATIO_ERR_STAT, mod)
        T_lo_sys = solve_T_for_ratio(2.60, mod)
        T_hi_sys = solve_T_for_ratio(1.60, mod)
        T_req_summary[mod] = {
            "T_AQN_required_central_eV": T_cent,
            "T_AQN_1sig_stat_interval_eV": [T_lo, T_hi],
            "T_AQN_1sig_sys_2p1pm0p5_interval_eV": [T_lo_sys, T_hi_sys],
            "ratio_at_MW_WIM_ClosureI_0p87eV": aqn_cu_ratio_nuv_fuv(0.87, mod),
            "ratio_at_MW_WIM_ClosureII_0p28eV": aqn_cu_ratio_nuv_fuv(0.28, mod) if mod != "gould_exact" else None,
        }

    # 6. Exact Mass-Window Collision: Murthy+ (Nov 2026) [100, 500] g vs Flambaum+ (2405.17775v2) [3.35, 133.8] g
    m_murthy_lo, m_murthy_hi = 100.0, 500.0
    overlap_lo = max(m_murthy_lo, FLAMBAUM24_M_MIN_G)
    overlap_hi = min(m_murthy_hi, FLAMBAUM24_M_MAX_G)
    collision = {
        "murthy26_claimed_M_AQN_g": [m_murthy_lo, m_murthy_hi],
        "murthy26_claimed_B": [float(dl.aqn_B_from_mass(m_murthy_lo)), float(dl.aqn_B_from_mass(m_murthy_hi))],
        "flambaum24_allowed_B": [FLAMBAUM24_B_MIN, FLAMBAUM24_B_MAX],
        "flambaum24_allowed_M_AQN_g": [FLAMBAUM24_M_MIN_G, FLAMBAUM24_M_MAX_G],
        "flambaum24_allowed_kappa": [0.10, 0.25],
        "surviving_mass_overlap_g": [overlap_lo, overlap_hi] if overlap_hi > overlap_lo else [],
        "fraction_of_murthy26_log_window_excluded_by_flambaum24": float(
            1.0 - math.log(overlap_hi / overlap_lo) / math.log(m_murthy_hi / m_murthy_lo)
        ),
        "fraction_of_murthy26_linear_window_excluded_by_flambaum24": float(
            1.0 - (overlap_hi - overlap_lo) / (m_murthy_hi - m_murthy_lo)
        ),
        "verdict": (
            "81.9% of Murthy+ (Nov 2026)'s log-mass window [100, 500] g (91.5% linear) is EXCLUDED by "
            "Flambaum, Samsonov & Vong (2405.17775v2) solar/terrestrial neutrino + seismic ceiling (<133.8 g), "
            "leaving only a narrow [100, 133.8] g sliver (which also requires kappa < 0.25, reducing AQN emissivity "
            "by 2-4x, AND is simultaneously excluded by >10^6x under Leo T CNM/WNM calorimetry if Closure I is invoked)."
        ),
    }

    payload = {
        "schema_version": "2.0",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "provenance": {
            "real_catalogs": [
                {"id": "murthy2010_galex_diffuse_sky", "sha256": dl.sha256_file(dl.DATA_DIR / "galex" / "murthy2010_galex_diffuse_sky.tsv")},
                {"id": "murthy2025_ngp_dust_params", "sha256": dl.sha256_file(dl.DATA_DIR / "galex" / "murthy2025_ngp_dust_params.csv")},
            ],
            "literature_benchmarks_verified_via_arxiv_api": {
                "murthy2026": "arXiv:2608.22231v2 (pub 2026-08-23, upd 2026-11-10): FUV offset 277-284 CU (excess 165+/-18 CU at 1530 A), NUV offset 513-520 CU (excess 346+/-34 CU at 2360 A), NUV/FUV = 2.097+/-0.308 stat (2.1+/-0.5 tot)",
                "flambaum2024": "arXiv:2405.17775v2 (pub 2024-05-28, upd 2025-01-10): 2e24 < A < 8e25 (3.35 - 133.8 g), 0.1 <= kappa < 0.25",
                "sekatchev2025": "arXiv:2504.15382v2 (pub 2025-04-21, upd 2025-11-25): FIRE-2 MW 1 kpc AQN FUV glow",
            },
        },
        "murthy2010_latitude_profile": lat_table,
        "murthy2010_pole_hemisphere_tests": pole_tests,
        "murthy2010_cosecant_fits": csc_fits,
        "murthy2025_ngp_dust_grid_audit": dust_grid_audit,
        "aqn_spectral_ratio_audit": {
            "observed_murthy26_excess_NUV_over_FUV_CU": MURTHY26_RATIO_NUV_FUV,
            "observed_stat_err": MURTHY26_RATIO_ERR_STAT,
            "T_AQN_requirements": T_req_summary,
            "ratio_vs_T_table": spec_table,
        },
        "flambaum24_mass_window_collision": collision,
    }

    out_path = SEAT1_DIR / "wave2_murthy_pole_audit.json"
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(clean_json(payload), f, indent=2, allow_nan=False)
    assert_strict_rfc8259(out_path)
    out_sha = dl.sha256_file(out_path)
    print(f"[PASS] Wrote {out_path} ({out_path.stat().st_size/1e3:.1f} KB) | sha256={out_sha}", flush=True)
    print("\n=== Murthy+2010 Latitude Profile (31,902 real bins) ===")
    for row in lat_table:
        print(
            f"  {row['band']:12s} N={row['n_bins']:5d} | FUV_p50={row['FUV_CU_p10_p50_p90'][1]:6.1f} (p10={row['FUV_CU_p10_p50_p90'][0]:5.1f}) "
            f"| NUV_p50={row['NUV_CU_p10_p50_p90'][1]:6.1f} | NUV/FUV={row['NUV_over_FUV_median']:.3f} "
            f"| NGP/SGP FUV={row['NGP_FUV_median_CU']:.1f}/{row['SGP_FUV_median_CU']:.1f} NUV/FUV={row['NGP_NUV_over_FUV_median']:.3f}/{row['SGP_NUV_over_FUV_median']:.3f}"
        )
    print("\n=== Pole Hemisphere Tests ===")
    print(json.dumps(clean_json(pole_tests), indent=2))
    print("\n=== Cosecant Fits (|b| >= 30 and >= 60) ===")
    print(json.dumps(clean_json(csc_fits), indent=2))
    print("\n=== Murthy 2025 Dust Grid Audit ===")
    print(json.dumps(clean_json(dust_grid_audit), indent=2))
    print("\n=== AQN Spectral T_AQN Requirement for NUV/FUV = 2.097 +/- 0.308 ===")
    print(json.dumps(clean_json(T_req_summary), indent=2))
    print("\n=== Flambaum+24 Mass Collision ===")
    print(json.dumps(clean_json(collision), indent=2))


if __name__ == "__main__":
    main()
