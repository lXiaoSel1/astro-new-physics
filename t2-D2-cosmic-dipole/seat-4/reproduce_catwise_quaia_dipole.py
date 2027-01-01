#!/usr/bin/env python3
"""
Self-contained public reproduction script for:
"Shared-Source Covariance, Selection-Release Dependence, and Dipole Transfer in CatWISE2020 and Quaia"

Dependencies: Python 3.10+, NumPy, SciPy, Astropy (zero external project imports, zero healpy).
Produces two strictly RFC-8259 LF-normalized JSON outputs:
  1. Deterministic scientific supplement (byte-identical across runs; no timing/path metadata)
  2. Separate execution receipt (runtime, software versions, verified script & input SHA-256 digests)
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import argparse
import hashlib
import io
import json
import math
import platform
import time
import zipfile
from pathlib import Path

import astropy
import numpy as np
import scipy
from astropy.io import fits
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.stats import chi2 as chi2_dist, norm as norm_dist

# Physical and cosmological constants (Planck Collaboration I 2020, Table 3)
C_KMS = 299792.458
V_CMB = 369.82
BETA_CMB = V_CMB / C_KMS
L_CMB_DEG = 264.021
B_CMB_DEG = 48.253

D_EXP_CAT = 0.0072
D_EXP_QUAIA = 0.0053
R_FIDUCIAL = D_EXP_CAT / D_EXP_QUAIA  # 72 / 53

# Pinned SHA-256 manifest for the six public Zenodo input files
EXPECTED_INPUT_SHA256 = {
    "catwise_agns_masked_final_w1lt16p5_alpha.fits": "1fc8bcfc19da3602037dc7bdaa1a044a1d0c13cc76816b21c9e97e68f014605d",
    "MASKS_exclude_master_final.fits": "fcacb23a6805c2c0cc2fdd64c55d546fb56343555580c100f99fca80ebab6131",
    "quaia_G20.0.fits": "efeda9ae727bf2cd75569f52460a0492827c8a3fcd8ce29dc692b559fca2acb0",
    "selection_function_NSIDE64_G20.0_v1.0.0.fits": "f66684999b0fdab1cdc3f8fc3ac8ef16956cb037785dbac2dc395dae3ffedd7d",
    "selection_function_NSIDE64_G20.0_v0.1.0.fits": "f51b40b4ec42bec91f0e8972515247ea6cb06c0c77b6d9af4b97beddb71aa887",
    "selection_function_template_maps.zip": "7e5987925120b40d59ce1b89a49866d471be8d1f025b5b9636ea1c47d867dc5e",
}


# =============================================================================
# Inlined Pure-NumPy HEALPix RING (Gorski et al. 2005) & Spherical Geometry
# =============================================================================
def healpix_pix2ang_ring(nside, ipix):
    """Exact Gorski et al. (2005) RING pix2ang returning (theta, phi) in radians."""
    ipix = np.asarray(ipix, dtype=np.int64)
    npix = 12 * nside * nside
    ncap = 2 * nside * (nside - 1)
    theta = np.empty(ipix.shape, dtype=np.float64)
    phi = np.empty(ipix.shape, dtype=np.float64)

    m_n = ipix < ncap
    if np.any(m_n):
        p = ipix[m_n]
        ph = 0.5 * (p + 1)
        iring = (np.floor(np.sqrt(ph - np.sqrt(np.floor(ph)))) + 1).astype(np.int64)
        iphi = p + 1 - 2 * iring * (iring - 1)
        z = 1.0 - (iring * iring) / (3.0 * nside * nside)
        theta[m_n] = np.arccos(np.clip(z, -1.0, 1.0))
        phi[m_n] = (iphi - 0.5) * (np.pi / (2.0 * iring))

    m_e = (~m_n) & (ipix < npix - ncap)
    if np.any(m_e):
        p = ipix[m_e] - ncap
        iring = p // (4 * nside) + nside
        iphi = p % (4 * nside) + 1
        fodd = 0.5 * (1 + ((iring + nside) & 1))
        z = (2 * nside - iring) / (1.5 * nside)
        theta[m_e] = np.arccos(np.clip(z, -1.0, 1.0))
        phi[m_e] = (iphi - fodd) * (np.pi / (2.0 * nside))

    m_s = ipix >= npix - ncap
    if np.any(m_s):
        p = npix - ipix[m_s]
        ph = 0.5 * p
        iring = (np.floor(np.sqrt(ph - np.sqrt(np.floor(ph)))) + 1).astype(np.int64)
        iphi = 4 * iring + 1 - (p - 2 * iring * (iring - 1))
        z = -1.0 + (iring * iring) / (3.0 * nside * nside)
        theta[m_s] = np.arccos(np.clip(z, -1.0, 1.0))
        phi[m_s] = (iphi - 0.5) * (np.pi / (2.0 * iring))

    return theta, phi


def healpix_ang2pix_ring(nside, theta, phi):
    """Exact Gorski et al. (2005) RING ang2pix from (theta, phi) in radians."""
    theta = np.asarray(theta, dtype=np.float64)
    phi = np.mod(np.asarray(phi, dtype=np.float64), 2.0 * np.pi)
    z = np.cos(theta)
    za = np.abs(z)
    tt = phi / (0.5 * np.pi)
    npix = 12 * nside * nside
    ipix = np.empty(theta.shape, dtype=np.int64)

    m_eq = za <= (2.0 / 3.0)
    if np.any(m_eq):
        t = tt[m_eq]
        temp1 = nside * (0.5 + t)
        temp2 = nside * z[m_eq] * 0.75
        jp = np.floor(temp1 - temp2).astype(np.int64)
        jm = np.floor(temp1 + temp2).astype(np.int64)
        ir = nside + 1 + jp - jm
        kshift = 1 - (ir & 1)
        ip = (jp + jm - nside + kshift + 1) // 2
        ip = np.mod(ip, 4 * nside)
        ipix[m_eq] = 2 * nside * (nside - 1) + (ir - 1) * 4 * nside + ip

    m_pol = ~m_eq
    if np.any(m_pol):
        tp = tt[m_pol] - np.floor(tt[m_pol])
        tmp = nside * np.sqrt(3.0 * np.maximum(0.0, 1.0 - za[m_pol]))
        jp = np.floor(tp * tmp).astype(np.int64)
        jm = np.floor((1.0 - tp) * tmp).astype(np.int64)
        ir = jp + jm + 1
        ip = np.floor(tt[m_pol] * ir).astype(np.int64)
        ip = np.mod(ip, 4 * ir)
        z_p = z[m_pol]
        ipix[m_pol] = np.where(z_p > 0, 2 * ir * (ir - 1) + ip, npix - 2 * ir * (ir + 1) + ip)

    return ipix


def healpix_pix2vec_ring(nside, ipix):
    th, ph = healpix_pix2ang_ring(nside, ipix)
    st = np.sin(th)
    return np.column_stack([st * np.cos(ph), st * np.sin(ph), np.cos(th)])


def self_test_healpix(nside=64):
    npix = 12 * nside * nside
    all_p = np.arange(npix, dtype=np.int64)
    th, ph = healpix_pix2ang_ring(nside, all_p)
    p_back = healpix_ang2pix_ring(nside, th, ph)
    if not np.array_equal(all_p, p_back):
        raise RuntimeError(f"HEALPix RING self-test failed at NSIDE={nside}")
    return th, ph


def lonlat_to_unitvec(lon_deg, lat_deg):
    lon = np.deg2rad(lon_deg)
    lat = np.deg2rad(lat_deg)
    cl = np.cos(lat)
    return np.column_stack([cl * np.cos(lon), cl * np.sin(lon), np.sin(lat)])


def vec_to_lonlat_deg_array(vecs):
    x, y, z = vecs[:, 0], vecs[:, 1], vecs[:, 2]
    lon = np.rad2deg(np.arctan2(y, x)) % 360.0
    lat = np.rad2deg(np.arcsin(np.clip(z, -1.0, 1.0)))
    return lon, lat


def eq_to_gal_matrix():
    """Hipparcos / IAU J2000 ICRS -> Galactic rotation matrix."""
    return np.array([
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669],
    ], dtype=np.float64)


def icrs_to_gal_matrix_from_poles():
    """IAU J2000 pole-constructed ICRS -> Galactic matrix used for alternative Galactic-frame check."""
    aG = math.radians(192.85948)
    dG = math.radians(27.12825)
    lNCP = math.radians(122.93192)
    e_z = np.array([math.cos(dG) * math.cos(aG), math.cos(dG) * math.sin(aG), math.sin(dG)])
    ncp = np.array([0.0, 0.0, 1.0])
    u_ncp = ncp - np.dot(ncp, e_z) * e_z
    u_ncp /= np.linalg.norm(u_ncp)
    v_ncp = np.cross(e_z, u_ncp)
    e_x = math.cos(lNCP) * u_ncp - math.sin(lNCP) * v_ncp
    e_y = math.sin(lNCP) * u_ncp + math.cos(lNCP) * v_ncp
    return np.vstack([e_x, e_y, e_z])


def gal_to_ecl_sinlat(nhat_gal, obliquity_deg=23.4392911):
    R_ge = eq_to_gal_matrix().T
    neq = nhat_gal @ R_ge.T
    eps = np.deg2rad(obliquity_deg)
    nep_eq = np.array([0.0, -np.sin(eps), np.cos(eps)])
    return neq @ nep_eq


def vec_to_lb(v):
    n = float(np.linalg.norm(v))
    u = v / max(n, 1e-15)
    l = float(np.rad2deg(np.arctan2(u[1], u[0])) % 360.0)
    b = float(np.rad2deg(np.arcsin(np.clip(u[2], -1.0, 1.0))))
    return n, l, b


def ang_sep_deg(v1, v2):
    return float(np.rad2deg(np.arccos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1.0, 1.0))))


E_CMB = lonlat_to_unitvec(np.array([L_CMB_DEG]), np.array([B_CMB_DEG]))[0]


# =============================================================================
# Statistical Utilities & Safeguarded Newton-Raphson Poisson MLE
# =============================================================================
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def chi2_to_z(stat, df):
    p = float(chi2_dist.sf(stat, df=df))
    if p <= 0.0:
        return 0.0, float(np.inf)
    return p, float(norm_dist.isf(p / 2.0))


def bmin_ellipsoid_lower_bound(delta_vec, V_mat, r_val, conf=0.95):
    c_crit = float(chi2_dist.ppf(conf, df=3))
    V_sym = 0.5 * (V_mat + V_mat.T)
    eigvals, Q = np.linalg.eigh(V_sym)
    u = Q.T @ delta_vec
    T = float(np.sum((u ** 2) / eigvals))
    if T <= c_crit:
        return 0.0, 0.0, c_crit

    def secular(mu):
        return float(np.sum(((mu * u) ** 2) * eigvals / ((1.0 + mu * eigvals) ** 2))) - c_crit

    mu_hi = 1.0 / np.min(eigvals)
    while secular(mu_hi) <= 0.0:
        mu_hi *= 4.0
    mu_star = brentq(secular, 0.0, mu_hi, xtol=1e-14, rtol=1e-14, maxiter=200)
    z_star = u / (1.0 + mu_star * eigvals)
    norm_min = float(np.linalg.norm(z_star))
    quad_check = float(np.sum(((z_star - u) ** 2) / eigvals))
    if abs(quad_check - c_crit) >= 1e-10:
        raise RuntimeError(f"KKT ellipsoid residual exceeded tolerance: {abs(quad_check - c_crit)}")
    return norm_min / (1.0 + r_val), norm_min, c_crit


def find_zero_b95_threshold(delta_vec, V_base, r_val):
    c95 = float(chi2_dist.ppf(0.95, df=3))
    V0 = 0.5 * (V_base + V_base.T)
    T0 = float(delta_vec @ np.linalg.solve(V0, delta_vec))
    if T0 <= c95:
        return 0.0

    def f(s):
        Vs = V0 + (1.0 + r_val ** 2) * (s ** 2) * np.eye(3)
        return float(delta_vec @ np.linalg.solve(Vs, delta_vec)) - c95

    s_hi = 0.005
    while f(s_hi) > 0.0:
        s_hi *= 2.0
    return float(brentq(f, 0.0, s_hi, xtol=1e-14, rtol=1e-14))


def sym_eigs_1e6_full(M):
    S = 0.5 * (M + M.T)
    return [float(x * 1e6) for x in np.sort(np.linalg.eigvalsh(S))]


def mat_full(M):
    return [[float(x) for x in row] for row in M]


def mat_1e6(M):
    return [[round(float(x * 1e6), 5) for x in row] for row in M]


def solve_poisson_mle_strict(counts, base_scale, X_design, p0, max_iter=30, tol=1e-9, label=""):
    """
    Safeguarded damped analytic Newton-Raphson Poisson MLE maximizing
      sum_p [N_p ln(lam_p) - lam_p],  lam_p = base_scale_p * (X_design @ p)_p.
    Raises RuntimeError if backtracking or gradient convergence fails.
    """
    total_counts = float(np.sum(counts))
    p = np.array(p0, dtype=np.float64, copy=True)

    def eval_ll(pv):
        eta = X_design @ pv
        if np.any(eta <= 1e-8):
            return -np.inf, None
        lam = base_scale * eta
        return float(np.sum(counts * np.log(lam) - lam)), eta

    ll, eta = eval_ll(p)
    if not np.isfinite(ll):
        p = np.zeros(X_design.shape[1], dtype=np.float64)
        p[0] = 1.0
        ll, eta = eval_ll(p)
        if not np.isfinite(ll):
            raise RuntimeError(f"Poisson MLE fallback initialization invalid for {label}")

    converged = False
    n_iter = 0
    grad_inf = float("inf")
    for it in range(1, max_iter + 1):
        n_iter = it
        grad = X_design.T @ (counts / eta - base_scale)
        grad_inf = float(np.max(np.abs(grad)))
        if grad_inf < tol:
            converged = True
            break
        w_h = counts / (eta * eta)
        H = (X_design * w_h[:, None]).T @ X_design
        step = np.linalg.solve(H, grad)
        alpha = 1.0
        accepted = False
        while alpha > 1e-12:
            p_try = p + alpha * step
            ll_try, eta_try = eval_ll(p_try)
            if np.isfinite(ll_try) and ll_try >= ll - 1e-12 * abs(ll):
                p, ll, eta = p_try, ll_try, eta_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            raise RuntimeError(f"Poisson MLE backtracking failed at iter {it} for {label} (grad_inf={grad_inf:.3e})")

    if not converged:
        grad = X_design.T @ (counts / eta - base_scale)
        grad_inf = float(np.max(np.abs(grad)))
        if grad_inf < tol:
            converged = True
        else:
            raise RuntimeError(f"Poisson MLE did not converge within {max_iter} iterations for {label} (grad_inf={grad_inf:.3e})")

    lam_hat = base_scale * eta
    return {
        "p": p,
        "lam": lam_hat,
        "ll": float(ll),
        "converged": bool(converged),
        "n_iter": int(n_iter),
        "final_grad_norm": float(grad_inf),
        "final_rel_grad_norm": float(grad_inf / max(total_counts, 1.0)),
        "min_fitted_lambda": float(np.min(lam_hat)),
    }


def build_mask_on_icrs_grid(n_eq, n_gal, sf_raw, cnt_c, mask_tbl, pad_deg=0.50, sf_min=0.05):
    keep = (np.abs(n_gal[:, 2]) > np.sin(np.deg2rad(30.0 + pad_deg))) & (sf_raw > sf_min) & (cnt_c > 0)
    m_vecs = lonlat_to_unitvec(np.asarray(mask_tbl["ra"], float), np.asarray(mask_tbl["dec"], float))
    cos_r = np.cos(np.deg2rad(np.asarray(mask_tbl["radius"], float) + pad_deg))
    in_hole = np.any((n_eq @ m_vecs.T) >= cos_r[None, :], axis=1)
    keep &= (~in_hole)
    return keep


def fit_gls_and_nested_poisson(counts, completeness, n_gal, d_exp, extra_templates=None, template_names=None, label="", run_nested=False):
    """
    Fits weighted GLS and safeguarded nonlinear Poisson MLE (optionally all three nested models
    H_free, H_1, H_0 for exact Table 2 deviance columns), constructing all five 3 x N_pix dipole
    influence operators (fixed GLS, sample-mean raw GLS IF, monopole-norm GLS IF, expected-Fisher
    Poisson MLE IF, and observed-Hessian Poisson MLE IF).
    """
    N_pix = len(counts)
    n_corr = counts / completeness
    nbar = float(np.mean(n_corr))
    y = n_corr / nbar - 1.0
    iv = nbar * completeness

    cols = [np.ones(N_pix), n_gal[:, 0], n_gal[:, 1], n_gal[:, 2]]
    T_norms = []
    used_names = []
    if extra_templates is not None:
        t_names = template_names if template_names is not None else [f"T{i}" for i in range(len(extra_templates))]
        for T, nm in zip(extra_templates, t_names):
            t0 = T - np.average(T, weights=iv)
            s = float(np.sqrt(np.average(t0 ** 2, weights=iv)))
            if s > 1e-12:
                tn = t0 / s
                cols.append(tn)
                T_norms.append(tn)
                used_names.append(nm)
    A = np.column_stack(cols)
    F = (A * iv[:, None]).T @ A
    Cov_full = np.linalg.inv(F)
    theta = Cov_full @ ((A * iv[:, None]).T @ y)

    L_all = Cov_full @ A.T
    L_fixed_gls = L_all[1:4, :]

    h_vec = 1.0 / (N_pix * completeness)
    d_raw = theta[1:4]
    L_raw_if = L_fixed_gls - np.outer(d_raw, h_vec) / nbar

    K_all = nbar * L_all
    d_raw_check = (K_all[1:4, :] @ counts) / float(h_vec @ counts)
    if float(np.max(np.abs(d_raw_check - d_raw))) >= 1e-13:
        raise RuntimeError(f"Raw GLS ratio identity failed for {label}")

    a0 = float(1.0 + theta[0])
    d_norm = d_raw / a0
    J_norm = np.zeros((3, 4), dtype=np.float64)
    J_norm[:, 0] = -d_raw / (a0 ** 2)
    J_norm[:, 1:4] = np.eye(3) / a0
    L_norm_if = J_norm @ L_all[0:4, :]
    L_norm_if_direct = (K_all[1:4, :] - np.outer(d_norm, K_all[0, :])) / float(K_all[0, :] @ counts)
    norm_if_id_err = float(np.max(np.abs(L_norm_if - L_norm_if_direct)))
    if norm_if_id_err >= 1e-14:
        raise RuntimeError(f"Monopole-norm h-cancellation identity failed for {label}")

    pred_over = A @ theta
    mu_gls = iv * (1.0 + pred_over)
    resid_gls = counts - mu_gls
    dof = N_pix - A.shape[1]
    rchi2_gls = float(np.sum(iv * (y - pred_over) ** 2) / dof)

    # Standalone GLS diagnostics
    S_fixed_pois = (L_fixed_gls * iv[None, :]) @ L_fixed_gls.T
    D_raw, l_raw, b_raw = vec_to_lb(d_raw)
    u_raw = d_raw / max(D_raw, 1e-15)
    sig_D = float(np.sqrt(u_raw @ S_fixed_pois @ u_raw))
    F_d = np.linalg.inv(S_fixed_pois)
    F_par = float(E_CMB @ F_d @ E_CMB)
    sig_par = float(1.0 / np.sqrt(F_par))
    D_par = float((E_CMB @ F_d @ d_raw) / F_par)
    r_perp = d_raw - D_par * E_CMB
    dchi2_par = float(((D_par - d_exp) ** 2) * F_par)
    dchi2_perp = float(r_perp @ F_d @ r_perp)
    dchi2_full = dchi2_par + dchi2_perp
    sep_cmb = ang_sep_deg(d_raw, E_CMB)
    c_th = math.cos(math.radians(sep_cmb))
    dchi2_perp_cs = float(((D_raw - D_par * c_th) ** 2) / (sig_D ** 2 - (sig_par ** 2) * (c_th ** 2)))

    # Safeguarded Poisson MLE: H_free
    p_init = theta.copy()
    p_init[0] += 1.0
    mle_free = solve_poisson_mle_strict(counts, iv, A, p_init, label=f"{label} [H_free]")
    p_mle = mle_free["p"]
    lam_mle = mle_free["lam"]
    d_mle = p_mle[1:4] / p_mle[0]
    resid_mle = counts - lam_mle

    nested_summary = None
    if run_nested:
        proj_cmb = n_gal @ E_CMB
        X_h1 = np.column_stack([np.ones(N_pix), proj_cmb] + T_norms)
        p_h1_init = np.zeros(X_h1.shape[1], dtype=np.float64)
        p_h1_init[0] = 1.0
        p_h1_init[1] = D_par
        mle_h1 = solve_poisson_mle_strict(counts, iv, X_h1, p_h1_init, label=f"{label} [H_1]")

        X_h0 = np.column_stack([1.0 + d_exp * proj_cmb] + T_norms)
        p_h0_init = np.zeros(X_h0.shape[1], dtype=np.float64)
        p_h0_init[0] = 1.0
        mle_h0 = solve_poisson_mle_strict(counts, iv, X_h0, p_h0_init, label=f"{label} [H_0]")

        dev_par = float(2.0 * (mle_h1["ll"] - mle_h0["ll"]))
        dev_perp = float(2.0 * (mle_free["ll"] - mle_h1["ll"]))
        dev_full = float(2.0 * (mle_free["ll"] - mle_h0["ll"]))
        nested_summary = {
            "label": label,
            "N_pix": int(N_pix),
            "N_sources": int(np.sum(counts)),
            "D_free_gls": float(D_raw),
            "sig_D_gls": float(sig_D),
            "l_deg_gls": float(l_raw),
            "b_deg_gls": float(b_raw),
            "D_par_gls": float(D_par),
            "sig_par_gls": float(sig_par),
            "sep_cmb_deg": float(sep_cmb),
            "dchi2_par_gls": float(dchi2_par),
            "dev_par_poisson": dev_par,
            "abs_diff_par": float(abs(dev_par - dchi2_par)),
            "dchi2_perp_gls": float(dchi2_perp),
            "dev_perp_poisson": dev_perp,
            "abs_diff_perp": float(abs(dev_perp - dchi2_perp)),
            "dchi2_full_gls": float(dchi2_full),
            "dev_full_poisson": dev_full,
            "dchi2_perp_CS": float(dchi2_perp_cs),
            "rchi2_gls": float(rchi2_gls),
            "dchi2_perp_over_rchi2": float(dchi2_perp / rchi2_gls),
            "poisson_convergence": {
                "H_free": {k: mle_free[k] for k in ("converged", "n_iter", "final_grad_norm", "final_rel_grad_norm", "min_fitted_lambda", "ll")},
                "H_1": {k: mle_h1[k] for k in ("converged", "n_iter", "final_grad_norm", "final_rel_grad_norm", "min_fitted_lambda", "ll")},
                "H_0": {k: mle_h0[k] for k in ("converged", "n_iter", "final_grad_norm", "final_rel_grad_norm", "min_fitted_lambda", "ll")},
            },
        }

    # Expected-Fisher and Observed-Hessian Poisson MLE influence operators
    J_mle = np.zeros((3, 4), dtype=np.float64)
    J_mle[:, 0] = -p_mle[1:4] / (p_mle[0] ** 2)
    J_mle[:, 1:4] = np.eye(3) / p_mle[0]

    w_f = (iv ** 2) / lam_mle
    F_mle = (A * w_f[:, None]).T @ A
    L_p_fisher = (np.linalg.inv(F_mle) @ A.T) * (iv / lam_mle)[None, :]
    L_mle_fisher_if = J_mle @ L_p_fisher[0:4, :]

    w_obs = counts * (iv ** 2) / (lam_mle ** 2)
    H_obs = (A * w_obs[:, None]).T @ A
    L_p_obs = (np.linalg.inv(H_obs) @ A.T) * (iv / lam_mle)[None, :]
    L_mle_obs_if = J_mle @ L_p_obs[0:4, :]

    S_raw_if_pois = (L_raw_if * iv[None, :]) @ L_raw_if.T
    S_norm_if_pois = (L_norm_if * iv[None, :]) @ L_norm_if.T
    S_mle_fisher_pois = (L_mle_fisher_if * lam_mle[None, :]) @ L_mle_fisher_if.T
    S_mle_obs_pois = (L_mle_obs_if * lam_mle[None, :]) @ L_mle_obs_if.T

    S_fixed_hc0 = (L_fixed_gls * (resid_gls ** 2)[None, :]) @ L_fixed_gls.T
    S_mle_fisher_hc0 = (L_mle_fisher_if * (resid_mle ** 2)[None, :]) @ L_mle_fisher_if.T
    S_mle_obs_hc0 = (L_mle_obs_if * (resid_mle ** 2)[None, :]) @ L_mle_obs_if.T

    return dict(
        label=label, nbar=nbar, c=completeness, iv=iv, A=A, used_names=used_names,
        a0=a0, d_raw=d_raw, d_norm=d_norm, d_mle=d_mle, lam_mle=lam_mle,
        resid_gls=resid_gls, resid_mle=resid_mle, rchi2_gls=rchi2_gls,
        mle_free_diag={k: mle_free[k] for k in ("converged", "n_iter", "final_grad_norm", "min_fitted_lambda", "ll")},
        L_fixed_gls=L_fixed_gls, L_raw_if=L_raw_if, L_norm_if=L_norm_if,
        L_mle_fisher_if=L_mle_fisher_if, L_mle_obs_if=L_mle_obs_if,
        S_fixed_pois=S_fixed_pois, S_raw_if_pois=S_raw_if_pois, S_norm_if_pois=S_norm_if_pois,
        S_mle_fisher_pois=S_mle_fisher_pois, S_mle_obs_pois=S_mle_obs_pois,
        S_fixed_hc0=S_fixed_hc0, S_mle_fisher_hc0=S_mle_fisher_hc0, S_mle_obs_hc0=S_mle_obs_hc0,
        norm_if_id_err=norm_if_id_err,
        nested_summary=nested_summary,
        standalone_gls={
            "D_free": float(D_raw), "sig_D": float(sig_D),
            "l_deg": float(l_raw), "b_deg": float(b_raw),
            "dchi2_par": float(dchi2_par), "dchi2_perp": float(dchi2_perp),
            "rchi2_gls": float(rchi2_gls), "perp_over_rchi2": float(dchi2_perp / rchi2_gls),
        },
    )


def eval_contrast_complete(dC, dQ, sCC, sQQ, sCQ, r_val=R_FIDUCIAL, label="", include_full_precision=False):
    diff = dC - r_val * dQ
    bmin_det = float(np.linalg.norm(diff) / (1.0 + r_val))
    mut_deg = float(ang_sep_deg(dC, dQ))

    V_no = 0.5 * ((sCC + (r_val ** 2) * sQQ) + (sCC + (r_val ** 2) * sQQ).T)
    V_ov = 0.5 * ((V_no - r_val * (sCQ + sCQ.T)) + (V_no - r_val * (sCQ + sCQ.T)).T)

    T_no = float(diff @ np.linalg.solve(V_no, diff))
    T_ov = float(diff @ np.linalg.solve(V_ov, diff))
    p_no, z_no = chi2_to_z(T_no, 3)
    p_ov, z_ov = chi2_to_z(T_ov, 3)

    b68, _, _ = bmin_ellipsoid_lower_bound(diff, V_ov, r_val, 0.68)
    b95, d95, _ = bmin_ellipsoid_lower_bound(diff, V_ov, r_val, 0.95)
    b99, _, _ = bmin_ellipsoid_lower_bound(diff, V_ov, r_val, 0.99)
    b95_no, _, _ = bmin_ellipsoid_lower_bound(diff, V_no, r_val, 0.95)

    S6 = np.block([[sCC, sCQ], [sCQ.T, sQQ]])
    S6 = 0.5 * (S6 + S6.T)
    min_eig_6x6 = float(np.min(np.linalg.eigvalsh(S6)))

    out = {
        "label": label,
        "r_ratio": float(r_val),
        "dC_gal": [float(x) for x in dC],
        "dQ_gal": [float(x) for x in dQ],
        "mutual_angle_deg": mut_deg,
        "B_min_deterministic": bmin_det,
        "B_min_68pct_ellipsoid_lb": float(b68),
        "B_min_95pct_ellipsoid_lb": float(b95),
        "B_min_99pct_ellipsoid_lb": float(b99),
        "B_min_95pct_ellipsoid_lb_no_ov": float(b95_no),
        "Delta_norm_95pct_lb": float(d95),
        "T_no_overlap": T_no,
        "Z3_no_overlap": z_no,
        "p3_no_overlap": p_no,
        "T_with_overlap": T_ov,
        "Z3_with_overlap": z_ov,
        "p3_with_overlap": p_ov,
        "sym_Sigma_CQ_eigs_1e6": sym_eigs_1e6_full(sCQ),
        "joint_6x6_min_eig_1e6": float(min_eig_6x6 * 1e6),
        "Sigma_CC_1e6_rounded5": mat_1e6(sCC),
        "Sigma_QQ_1e6_rounded5": mat_1e6(sQQ),
        "Sigma_CQ_1e6_rounded5": mat_1e6(sCQ),
        "V_with_overlap_1e6_rounded5": mat_1e6(V_ov),
    }
    if include_full_precision:
        out["full_precision"] = {
            "dC_gal": [float(x) for x in dC],
            "dQ_gal": [float(x) for x in dQ],
            "Sigma_CC": mat_full(sCC),
            "Sigma_QQ": mat_full(sQQ),
            "Sigma_CQ": mat_full(sCQ),
            "V_with_overlap": mat_full(V_ov),
        }
    return out


# =============================================================================
# Self-Contained Alternative Galactic-Frame Mask (23,417 pixels) & HC1 Sandwich
# =============================================================================
def compute_alternative_galactic_mask_hc(cat, quaia, sf_v1, mask_tbl):
    """
    Constructs Galactic NSIDE=64 RING unmasked pixel fraction f_pix_cw via NSIDE=256 Galactic
    RING sub-pixels (16 sub-pixels/parent; |b| > 30 deg + all 292 exclusion regions in
    MASKS_exclude_master_final.fits including 3 gnomonic rotated ellipses for M31, NGC253, M33),
    intersects f_pix_cw == 1.0 with nearest-pixel ICRS lookup SF_v1.0.0 > 0, and computes the
    alternative-mask CatWISE (W1 < 16.4, linear |beta_ecl|-subtracted OLS) and Quaia (SF-weighted
    WLS) dipoles and HC1 (N/(N-4)) empirical ratio-delta sandwich covariance.
    """
    R_alt = icrs_to_gal_matrix_from_poles()
    vecs_sub_gal = healpix_pix2vec_ring(256, np.arange(12 * 256 * 256, dtype=np.int64))
    vecs_sub_icrs = vecs_sub_gal @ R_alt
    l_sub, b_sub = vec_to_lonlat_deg_array(vecs_sub_gal)
    keep_sub = np.abs(b_sub) > 30.0

    idx_live = np.flatnonzero(keep_sub)
    v_live = vecs_sub_icrs[idx_live]
    m_ra = np.asarray(mask_tbl["ra"], dtype=np.float64)
    m_dec = np.asarray(mask_tbl["dec"], dtype=np.float64)
    m_rad = np.asarray(mask_tbl["radius"], dtype=np.float64)
    m_ba = np.asarray(mask_tbl["ba"], dtype=np.float64)
    m_pa = np.asarray(mask_tbl["pa"], dtype=np.float64)
    m_vecs = lonlat_to_unitvec(m_ra, m_dec)
    alive = np.ones(idx_live.size, dtype=bool)

    for k in range(m_vecs.shape[0]):
        cos_r = math.cos(math.radians(m_rad[k]))
        dots = v_live @ m_vecs[k]
        if m_ba[k] >= 0.999:
            alive &= dots < cos_r
        else:
            cand = alive & (dots >= cos_r)
            if np.any(cand):
                vc = v_live[cand]
                ra0 = math.radians(m_ra[k])
                dec0 = math.radians(m_dec[k])
                e_E = np.array([-math.sin(ra0), math.cos(ra0), 0.0])
                e_N = np.array([-math.sin(dec0) * math.cos(ra0), -math.sin(dec0) * math.sin(ra0), math.cos(dec0)])
                d_E = np.rad2deg(vc @ e_E)
                d_N = np.rad2deg(vc @ e_N)
                pa_r = math.radians(m_pa[k])
                u_maj = d_N * math.cos(pa_r) + d_E * math.sin(pa_r)
                u_min = -d_N * math.sin(pa_r) + d_E * math.cos(pa_r)
                a_maj = m_rad[k]
                b_min = a_maj * m_ba[k]
                in_ell = ((u_maj / a_maj) ** 2 + (u_min / b_min) ** 2) <= 1.0
                alive[np.flatnonzero(cand)[in_ell]] = False

    keep_sub[idx_live] = alive
    parent64 = healpix_ang2pix_ring(64, np.deg2rad(90.0 - b_sub), np.deg2rad(l_sub))
    npix64 = 12 * 64 * 64
    f_pix_cw = np.bincount(parent64, weights=keep_sub.astype(np.float64), minlength=npix64) / np.bincount(parent64, minlength=npix64)

    vecs64_gal = healpix_pix2vec_ring(64, np.arange(npix64, dtype=np.int64))
    vecs64_icrs = vecs64_gal @ R_alt
    ra64, dec64 = vec_to_lonlat_deg_array(vecs64_icrs)
    icrs_pix_of_gal = healpix_ang2pix_ring(64, np.deg2rad(90.0 - dec64), np.deg2rad(ra64))
    sel_q_on_gal = sf_v1[icrs_pix_of_gal]

    eps_ecl = math.radians(23.4392811)
    z_ecl = -math.sin(eps_ecl) * vecs64_icrs[:, 1] + math.cos(eps_ecl) * vecs64_icrs[:, 2]
    abs_elat_deg = np.rad2deg(np.arcsin(np.clip(np.abs(z_ecl), 0.0, 1.0)))

    mk_com = (f_pix_cw == 1.0) & (sel_q_on_gal > 0.0)
    alt_mask_sha256 = hashlib.sha256(mk_com.tobytes()).hexdigest()
    n_com = int(mk_com.sum())

    m_lt164 = np.asarray(cat["w1"], dtype=np.float64) < 16.4
    cw_l = np.asarray(cat["l"][m_lt164], dtype=np.float64)
    cw_b = np.asarray(cat["b"][m_lt164], dtype=np.float64)
    N_C_map = np.bincount(healpix_ang2pix_ring(64, np.deg2rad(90.0 - cw_b), np.deg2rad(cw_l)), minlength=npix64).astype(np.float64)

    q_l = np.asarray(quaia["l"], dtype=np.float64)
    q_b = np.asarray(quaia["b"], dtype=np.float64)
    N_Q_map = np.bincount(healpix_ang2pix_ring(64, np.deg2rad(90.0 - q_b), np.deg2rad(q_l)), minlength=npix64).astype(np.float64)

    nv = vecs64_gal[mk_com]
    nc = N_C_map[mk_com]
    nq = N_Q_map[mk_com]
    sq = sel_q_on_gal[mk_com]
    el = abs_elat_deg[mk_com]

    el_c = el - np.mean(el)
    slope_el = float(np.dot(el_c, nc - np.mean(nc)) / np.dot(el_c, el_c))
    nc_corr = nc - slope_el * el_c
    X_dip = np.column_stack([np.ones(n_com), nv])
    XtX_inv = np.linalg.inv(X_dip.T @ X_dip)
    th_C = XtX_inv @ (X_dip.T @ nc_corr)
    m0_C = float(th_C[0])
    dC_com = th_C[1:] / m0_C
    res_C = nc_corr - X_dip @ th_C

    A_Q = (X_dip * sq[:, None]).T @ X_dip
    A_Q_inv = np.linalg.inv(A_Q)
    th_Q = A_Q_inv @ (X_dip.T @ nq)
    m0_Q = float(th_Q[0])
    dQ_com = th_Q[1:] / m0_Q
    res_Q = nq - (X_dip @ th_Q) * sq

    G_C = (XtX_inv @ X_dip.T) * res_C[None, :]
    G_Q = (A_Q_inv @ X_dip.T) * res_Q[None, :]
    psi_C = (G_C[1:, :] - np.outer(dC_com, G_C[0, :])) / m0_C
    psi_Q = (G_Q[1:, :] - np.outer(dQ_com, G_Q[0, :])) / m0_Q

    dof_scale = n_com / (n_com - 4.0)  # HC1 finite-sample DoF factor
    sCC = dof_scale * (psi_C @ psi_C.T)
    sQQ = dof_scale * (psi_Q @ psi_Q.T)
    sCQ = dof_scale * (psi_C @ psi_Q.T)

    emp_pix_corr = float(np.corrcoef(res_C, res_Q)[0, 1])
    overdisp_C = float(np.mean(res_C ** 2 / np.maximum(X_dip @ th_C, 1.0)))
    overdisp_Q = float(np.mean(res_Q ** 2 / np.maximum((X_dip @ th_Q) * sq, 1e-6)))

    res = eval_contrast_complete(dC_com, dQ_com, sCC, sQQ, sCQ, R_FIDUCIAL, f"Alternative Galactic mask HC1 ({n_com} pixels)", True)
    res["alternative_mask_metadata"] = {
        "n_common_pixels": n_com,
        "alt_mask_bool_array_sha256": alt_mask_sha256,
        "subpixel_nside": 256,
        "n_catwise_w1_lt_16p4_in_mask": int(np.sum(nc)),
        "n_quaia_in_mask": int(np.sum(nq)),
        "s21_unweighted_slope_per_deg": slope_el,
        "hc1_dof_factor": float(dof_scale),
        "empirical_pixel_residual_corr": emp_pix_corr,
        "overdispersion_catwise": overdisp_C,
        "overdispersion_quaia": overdisp_Q,
    }
    return res


def parse_args():
    default_dir = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description="Reproduce all CatWISE2020 and Quaia dipole statistics and simulations.")
    p.add_argument("--data-dir", type=Path, default=default_dir.parent / "data", help="Directory containing public Zenodo subfolders.")
    p.add_argument("--v010-sf", type=Path, default=None, help="Path to Quaia v0.1.0 selection_function_NSIDE64_G20.0.fits.")
    p.add_argument("--out-supplement", type=Path, default=default_dir / "catwise_quaia_dipole_supplement.json", help="Deterministic scientific JSON output path.")
    p.add_argument("--out-exec-receipt", type=Path, default=default_dir / "catwise_quaia_dipole_exec_receipt.json", help="Volatile execution receipt JSON output path.")
    p.add_argument("--skip-hash-check", action="store_true", help="Skip strict SHA-256 verification against pinned Zenodo digests.")
    return p.parse_args()


def main():
    t0 = time.time()
    args = parse_args()
    data_dir = args.data_dir.resolve()

    cat_path = data_dir / "catwise_zenodo_8303800" / "catwise_agns_masked_final_w1lt16p5_alpha.fits"
    mask_path = data_dir / "catwise_zenodo_8303800" / "MASKS_exclude_master_final.fits"
    quaia_path = data_dir / "quaia_zenodo_10403370" / "quaia_G20.0.fits"
    sf_v1_path = data_dir / "quaia_zenodo_10403370" / "selection_function_NSIDE64_G20.0.fits"
    tzip_path = data_dir / "quaia_zenodo_10403370" / "selection_function_template_maps.zip"
    sf_v0_path = args.v010_sf.resolve() if args.v010_sf is not None else (data_dir / "quaia_zenodo_8060755" / "selection_function_NSIDE64_G20.0.fits")

    input_paths = {
        "catwise_agns_masked_final_w1lt16p5_alpha.fits": cat_path,
        "MASKS_exclude_master_final.fits": mask_path,
        "quaia_G20.0.fits": quaia_path,
        "selection_function_NSIDE64_G20.0_v1.0.0.fits": sf_v1_path,
        "selection_function_NSIDE64_G20.0_v0.1.0.fits": sf_v0_path,
        "selection_function_template_maps.zip": tzip_path,
    }
    verified_hashes = {}
    for key, pth in input_paths.items():
        if not pth.is_file():
            raise FileNotFoundError(f"Missing required public input file: {pth}")
        digest = sha256_file(pth)
        verified_hashes[key] = digest
        if not args.skip_hash_check and digest != EXPECTED_INPUT_SHA256[key]:
            raise ValueError(f"SHA-256 mismatch for {key}: got {digest}, expected {EXPECTED_INPUT_SHA256[key]}")

    # Self-test HEALPix RING at NSIDE=64 and NSIDE=256
    nside = 64
    npix = 12 * nside * nside
    th_p, ph_p = self_test_healpix(nside)
    self_test_healpix(256)
    n_eq = np.column_stack([np.sin(th_p) * np.cos(ph_p), np.sin(th_p) * np.sin(ph_p), np.cos(th_p)])
    R_eg = eq_to_gal_matrix()
    n_gal = n_eq @ R_eg.T

    cat = fits.getdata(cat_path, ext=1)
    quaia = fits.getdata(quaia_path, ext=1)
    sf_v1 = fits.getdata(sf_v1_path, ext=1)["T"].ravel().astype(np.float64)
    sf_v0 = fits.getdata(sf_v0_path, ext=1)["T"].ravel().astype(np.float64)
    mask_tbl = fits.getdata(mask_path, ext=1)

    tmaps = {}
    with zipfile.ZipFile(tzip_path) as zf:
        for nm in zf.namelist():
            if nm.endswith(".npy"):
                k = os.path.basename(nm).replace("map_", "").replace("_NSIDE64.npy", "")
                tmaps[k] = np.load(io.BytesIO(zf.read(nm))).astype(np.float64)

    # 1. Exact W1 < 16.4 vs W1 <= 16.4 boundary count & Ellis-Baldwin parameters
    w1_all = np.asarray(cat["w1"], dtype=np.float64)
    n_w1_eq_16p4 = int(np.sum(w1_all == 16.4))
    n_w1_lt_16p4 = int(np.sum(w1_all < 16.4))
    n_w1_le_16p4 = int(np.sum(w1_all <= 16.4))

    x_cat_emp = float((np.log(np.sum(w1_all <= 16.45)) - np.log(np.sum(w1_all <= 16.35))) / 0.10 / (0.4 * np.log(10.0)))
    alpha_cat_emp = float(-np.mean(np.asarray(cat["alpha_W1"][(w1_all >= 15.9) & (w1_all <= 16.4)], dtype=np.float64)))
    A_cat_emp = 2.0 + x_cat_emp * (1.0 + alpha_cat_emp)
    g_b30 = np.asarray(quaia["phot_g_mean_mag"][np.abs(quaia["b"]) > 30.0], dtype=np.float64)
    x_q_emp = float((np.log(np.sum(g_b30 <= 20.0)) - np.log(np.sum(g_b30 <= 19.9))) / 0.10 / (0.4 * np.log(10.0)))
    A_C_fid = D_EXP_CAT / BETA_CMB
    A_Q_fid = D_EXP_QUAIA / BETA_CMB

    eb_params = {
        "beta_CMB": float(BETA_CMB),
        "CatWISE_w1_lt_16p4_count": n_w1_lt_16p4,
        "CatWISE_w1_le_16p4_count": n_w1_le_16p4,
        "CatWISE_w1_eq_16p4_boundary_count": n_w1_eq_16p4,
        "CatWISE_empirical_x": float(x_cat_emp),
        "CatWISE_empirical_alpha_EB": float(alpha_cat_emp),
        "CatWISE_empirical_A_C": float(A_cat_emp),
        "CatWISE_Williams_text_A_C": 5.8280,
        "CatWISE_Williams_Table1_rounded_A_C": 5.8368,
        "CatWISE_fiducial_Dexp_over_beta": float(A_C_fid),
        "Quaia_empirical_x": float(x_q_emp),
        "Quaia_Williams_Table1_A_Q": 4.31739,
        "Quaia_fiducial_Dexp_over_beta": float(A_Q_fid),
        "r_Williams_text_based": float(5.8280 / 4.31739),
        "r_fiducial_72_over_53": float(R_FIDUCIAL),
        "illustrative_sensitivity_AQ_4p222": 4.222,
        "illustrative_sensitivity_r": float(A_C_fid / 4.222),
        "illustrative_sensitivity_AQ_reduction_vs_fiducial_pct": float(100.0 * (1.0 - 4.222 / A_Q_fid)),
        "illustrative_sensitivity_AQ_reduction_vs_Williams_pct": float(100.0 * (1.0 - 4.222 / 4.31739)),
    }
    print(f"[1] W1 boundary check: W1<16.4 = {n_w1_lt_16p4:,d}, W1<=16.4 = {n_w1_le_16p4:,d}, W1==16.4 = {n_w1_eq_16p4}")

    # 2. Canonical & alternative ICRS masks + exact cross-match decomposition
    m_s21 = w1_all <= 16.4
    ra_c = np.asarray(cat["ra"][m_s21], dtype=np.float64)
    dec_c = np.asarray(cat["dec"][m_s21], dtype=np.float64)
    pix_c_src = healpix_ang2pix_ring(nside, np.deg2rad(90.0 - dec_c), np.deg2rad(ra_c))
    cnt_c_all = np.bincount(pix_c_src, minlength=npix).astype(np.float64)

    ra_q = np.asarray(quaia["ra"], dtype=np.float64)
    dec_q = np.asarray(quaia["dec"], dtype=np.float64)
    pix_q_src = healpix_ang2pix_ring(nside, np.deg2rad(90.0 - dec_q), np.deg2rad(ra_q))
    cnt_q_all = np.bincount(pix_q_src, minlength=npix).astype(np.float64)

    mask_canon = build_mask_on_icrs_grid(n_eq, n_gal, sf_v1, cnt_c_all, mask_tbl, pad_deg=0.50, sf_min=0.05)
    mask_pad65 = build_mask_on_icrs_grid(n_eq, n_gal, sf_v1, cnt_c_all, mask_tbl, pad_deg=0.65, sf_min=0.05)
    mask_pad00 = build_mask_on_icrs_grid(n_eq, n_gal, sf_v1, cnt_c_all, mask_tbl, pad_deg=0.00, sf_min=0.05)
    mask_canon_sha256 = hashlib.sha256(mask_canon.tobytes()).hexdigest()
    canon_idx = np.nonzero(mask_canon)[0]
    pix_to_canon = np.full(npix, -1, dtype=np.int32)
    pix_to_canon[canon_idx] = np.arange(len(canon_idx))

    # Full-sky |b|>30 & canonical-mask 2D spherical cross-match (r <= 2")
    v_c = lonlat_to_unitvec(ra_c, dec_c)
    v_q = lonlat_to_unitvec(ra_q, dec_q)
    tree_c = cKDTree(v_c)
    d_q2c, idx_q2c = tree_c.query(v_q, k=1)
    ang_q2c = np.rad2deg(2.0 * np.arcsin(np.clip(0.5 * d_q2c, 0.0, 1.0))) * 3600.0
    m2 = ang_q2c <= 2.0

    q_b30 = np.abs(np.asarray(quaia["b"], dtype=np.float64)) > 30.0
    m_b30 = m2 & q_b30
    n_ov_b30 = int(np.sum(m_b30))
    n_q_b30 = int(np.sum(q_b30))
    n_dup_q2c_b30 = int(n_ov_b30 - len(np.unique(idx_q2c[m_b30])))

    q_in_c = mask_canon[pix_q_src]
    c_in_c = mask_canon[pix_c_src]
    m_q_in = m2 & q_in_c
    m_both_in = m_q_in & mask_canon[pix_c_src[idx_q2c]]
    n_outer_mask_loss = int(np.sum(m_q_in & (~mask_canon[pix_c_src[idx_q2c]])))

    # Strict 1-to-1 deduplication strictly inside m_both_in (separating duplicates from outer-mask losses!)
    matched_q_ids = np.nonzero(m_both_in)[0]
    matched_c_ids = idx_q2c[matched_q_ids]
    order_sep = np.argsort(ang_q2c[matched_q_ids], kind="mergesort")
    seen_c = set()
    uniq_q_ids = []
    for pos in order_sep:
        cid = int(matched_c_ids[pos])
        if cid not in seen_c:
            seen_c.add(cid)
            uniq_q_ids.append(int(matched_q_ids[pos]))
    uniq_q_ids = np.array(uniq_q_ids, dtype=np.int64)
    uniq_c_ids = idx_q2c[uniq_q_ids]
    n_dup_q2c_in_mask = int(len(matched_q_ids) - len(uniq_q_ids))

    p_q_pair = pix_to_canon[pix_q_src[uniq_q_ids]]
    p_c_pair = pix_to_canon[pix_c_src[uniq_c_ids]]
    diff_pix_mask = p_q_pair != p_c_pair
    max_sep_diff_pix_arcsec = float(np.max(ang_q2c[uniq_q_ids[diff_pix_mask]])) if np.any(diff_pix_mask) else 0.0

    # Clean 3-way disjoint-control decomposition on canonical-mask CatWISE:
    chord_2as = 2.0 * np.sin(0.5 * np.deg2rad(2.0 / 3600.0))
    c_in_ids = np.nonzero(c_in_c)[0]
    v_c_in = v_c[c_in_ids]
    tree_q_inmask = cKDTree(v_q[q_in_c])
    d_c2q_in, _ = tree_q_inmask.query(v_c_in, k=1)
    n_c_allnbr_inmask_q = int(np.sum(d_c2q_in <= chord_2as))

    tree_q_full = cKDTree(v_q)
    d_c2q_full, _ = tree_q_full.query(v_c_in, k=1)
    n_c_allnbr_full_q = int(np.sum(d_c2q_full <= chord_2as))

    # Reverse multiplicity count in full |b|>30
    d_c2q_b30, idx_c2q_b30 = cKDTree(v_q[q_b30]).query(v_c, k=1)
    m_c2q_b30 = d_c2q_b30 <= chord_2as
    n_dup_c2q_b30 = int(np.sum(m_c2q_b30) - len(np.unique(idx_c2q_b30[m_c2q_b30])))

    n_c_canon = int(c_in_c.sum())
    n_q_canon = int(q_in_c.sum())
    n_uniq = int(len(uniq_q_ids))
    extra_inmask_rev = n_c_allnbr_inmask_q - n_uniq
    extra_outmask_q = n_c_allnbr_full_q - n_c_allnbr_inmask_q
    print(f"[2] Disjoint-control breakdown: 1-to-1 nearest={n_uniq:,d} | +in-mask reverse mult={extra_inmask_rev} -> {n_c_allnbr_inmask_q:,d} | +out-of-mask Quaia={extra_outmask_q} -> {n_c_allnbr_full_q:,d}")

    # Shifted-RA chance-match null (+2 deg, +5 deg on |b|>30 Quaia)
    chance_null = {}
    for shift_deg in (2.0, 5.0):
        v_q_sh = lonlat_to_unitvec((ra_q[q_b30] + shift_deg) % 360.0, dec_q[q_b30])
        d_sh, _ = tree_c.query(v_q_sh, k=1)
        n_sh = int(np.sum(d_sh <= chord_2as))
        chance_null[f"ra_plus_{int(shift_deg)}deg"] = {"count": n_sh, "pct_of_quaia_b30": 100.0 * n_sh / n_q_b30}

    # 3. Quaia v0.1.0 vs v1.0.0 direct pixel-level release comparison
    m_b30_pix = (np.abs(n_gal[:, 2]) > np.sin(np.deg2rad(30.0))) & (sf_v1 > 0.05)
    pos_both = (sf_v1 > 0.0) & (sf_v0 > 0.0)
    ratio_all = sf_v1[pos_both] / sf_v0[pos_both]
    log_ratio_b30 = np.log(sf_v1[m_b30_pix] / sf_v0[m_b30_pix])
    ratio_b30_norm = (sf_v1[m_b30_pix] / sf_v0[m_b30_pix]) / np.mean(sf_v1[m_b30_pix] / sf_v0[m_b30_pix])
    X_b30 = np.column_stack([np.ones(int(m_b30_pix.sum())), n_gal[m_b30_pix]])
    dip_log_sf = np.linalg.lstsq(X_b30, log_ratio_b30, rcond=None)[0][1:4]
    amp_lsf, l_lsf, b_lsf = vec_to_lb(dip_log_sf)
    quaia_release_map_diff = {
        "v0p1p0_min_max_mean": [float(np.min(sf_v0)), float(np.max(sf_v0)), float(np.mean(sf_v0))],
        "v1p0p0_min_max_mean": [float(np.min(sf_v1)), float(np.max(sf_v1)), float(np.mean(sf_v1))],
        "ratio_median_p05_p95": [float(np.median(ratio_all)), float(np.percentile(ratio_all, 5)), float(np.percentile(ratio_all, 95))],
        "zero_pixels_v0": int(np.sum(sf_v0 == 0.0)),
        "zero_pixels_v1": int(np.sum(sf_v1 == 0.0)),
        "zero_pixels_xor": int(np.sum((sf_v0 == 0.0) ^ (sf_v1 == 0.0))),
        "sf_ge_0p5_v0": int(np.sum(sf_v0 >= 0.5)),
        "sf_ge_0p5_v1": int(np.sum(sf_v1 >= 0.5)),
        "sf_0p5_crossing_all_sky": int(np.sum((sf_v0 >= 0.5) ^ (sf_v1 >= 0.5))),
        "b30_ratio_rms_pct": float(100.0 * np.std(ratio_b30_norm)),
        "b30_ln_ratio_dipole_gal": [float(x) for x in dip_log_sf],
        "b30_ln_ratio_dipole_amp_lb": [amp_lsf, l_lsf, b_lsf],
    }

    # 4. Canonical maps, S21 ecliptic trend & ALL 15 Table 2 Paired GLS + Nested Poisson MLE Fits
    cnt_ov_diag = np.bincount(pix_q_src[m_q_in], minlength=npix).astype(np.float64)[mask_canon]
    n_u = n_gal[mask_canon]
    cnt_c_u = cnt_c_all[mask_canon]
    cnt_q_u = cnt_q_all[mask_canon]
    sf_v1_u = sf_v1[mask_canon]
    sf_v0_u = sf_v0[mask_canon]
    sin_el = gal_to_ecl_sinlat(n_u, obliquity_deg=23.4392911)
    abs_el = np.rad2deg(np.arcsin(np.clip(np.abs(sin_el), 0.0, 1.0)))
    ebv_c_u = np.bincount(pix_c_src, weights=np.asarray(cat["ebv"][m_s21], float), minlength=npix)[mask_canon] / cnt_c_u
    w1cov_c_u = np.bincount(pix_c_src, weights=np.asarray(cat["w1cov"][m_s21], float), minlength=npix)[mask_canon] / cnt_c_u

    p_ecl = np.polyfit(abs_el, cnt_c_u, 1)
    mean_cnt_c_u = float(np.mean(cnt_c_u))
    c_s21_u = np.polyval(p_ecl, abs_el) / mean_cnt_c_u
    s21_trend_spec = {
        "estimation_scope": "re-estimated on the 23,223-pixel canonical mask via unweighted ordinary least squares",
        "obliquity_deg": 23.4392911,
        "domain_abs_elat_deg": [float(np.min(abs_el)), float(np.max(abs_el))],
        "raw_count_slope_per_deg": float(p_ecl[0]),
        "raw_count_intercept": float(p_ecl[1]),
        "mean_pixel_count": mean_cnt_c_u,
        "normalized_slope_per_deg": float(p_ecl[0] / mean_cnt_c_u),
        "normalized_intercept": float(p_ecl[1] / mean_cnt_c_u),
        "c_s21_min_max_mean": [float(np.min(c_s21_u)), float(np.max(c_s21_u)), float(np.mean(c_s21_u))],
    }

    print("[3] Running ALL 15 Table 2 paired GLS + safeguarded nested Poisson MLE fits (45 optimizations)...")
    dust_u = tmaps["dust"][mask_canon]
    stars_u = tmaps["stars"][mask_canon]
    scan_u = tmaps["unwisescan"][mask_canon]
    m_q_own_05 = (np.abs(n_gal[:, 2]) > np.sin(np.deg2rad(30.0))) & (sf_v1 > 0.05)
    m_q_v1_50 = (np.abs(n_gal[:, 2]) > np.sin(np.deg2rad(30.0))) & (sf_v1 > 0.50)
    m_q_v0_50 = (np.abs(n_gal[:, 2]) > np.sin(np.deg2rad(30.0))) & (sf_v0 > 0.50)

    fit_C = fit_gls_and_nested_poisson(cnt_c_u, c_s21_u, n_u, D_EXP_CAT, None, None, "CatWISE S21 (canonical pad=0.50)", True)
    fit_C_raw = fit_gls_and_nested_poisson(cnt_c_u, np.ones_like(cnt_c_u), n_u, D_EXP_CAT, None, None, "CatWISE raw (no ecliptic)", True)
    fit_C_jecl = fit_gls_and_nested_poisson(cnt_c_u, np.ones_like(cnt_c_u), n_u, D_EXP_CAT, [abs_el], ["|beta_ecl|"], "CatWISE joint + |beta_ecl|", True)
    fit_C_2t = fit_gls_and_nested_poisson(cnt_c_u, np.ones_like(cnt_c_u), n_u, D_EXP_CAT, [np.log(w1cov_c_u), ebv_c_u], ["ln(w1cov)", "E(B-V)"], "CatWISE joint + ln(w1cov) + E(B-V)", True)
    fit_Qv1 = fit_gls_and_nested_poisson(cnt_q_u, sf_v1_u, n_u, D_EXP_QUAIA, None, None, "Quaia v1.0.0 (canonical pad=0.50)", True)
    fit_Qv0 = fit_gls_and_nested_poisson(cnt_q_u, sf_v0_u, n_u, D_EXP_QUAIA, None, None, "Quaia v0.1.0 (canonical pad=0.50)", True)
    fit_Q_r1 = fit_gls_and_nested_poisson(cnt_q_u, sf_v1_u, n_u, D_EXP_QUAIA, [dust_u, stars_u], ["dust", "stars"], "Quaia v1.0.0 + dust + stars", True)
    fit_Qv0_ds = fit_gls_and_nested_poisson(cnt_q_u, sf_v0_u, n_u, D_EXP_QUAIA, [dust_u, stars_u], ["dust", "stars"], "Quaia v0.1.0 + dust + stars", True)
    fit_Qv1_dss = fit_gls_and_nested_poisson(cnt_q_u, sf_v1_u, n_u, D_EXP_QUAIA, [dust_u, stars_u, scan_u], ["dust", "stars", "unwisescan"], "Quaia v1.0.0 + dust + stars + scan", True)
    fit_Q_pad65 = fit_gls_and_nested_poisson(cnt_q_all[mask_pad65], sf_v1[mask_pad65], n_gal[mask_pad65], D_EXP_QUAIA, None, None, "Quaia v1.0.0 (pad=0.65)", True)
    fit_Q_pad00 = fit_gls_and_nested_poisson(cnt_q_all[mask_pad00], sf_v1[mask_pad00], n_gal[mask_pad00], D_EXP_QUAIA, None, None, "Quaia v1.0.0 (pad=0.00)", True)
    fit_Q_own_v1 = fit_gls_and_nested_poisson(cnt_q_all[m_q_own_05], sf_v1[m_q_own_05], n_gal[m_q_own_05], D_EXP_QUAIA, None, None, "Quaia v1.0.0 own |b|>30 SF>0.05", True)
    fit_Q_own_v0 = fit_gls_and_nested_poisson(cnt_q_all[m_q_own_05], sf_v0[m_q_own_05], n_gal[m_q_own_05], D_EXP_QUAIA, None, None, "Quaia v0.1.0 own |b|>30 SF>0.05", True)
    fit_Q_sf50_v1 = fit_gls_and_nested_poisson(cnt_q_all[m_q_v1_50], sf_v1[m_q_v1_50], n_gal[m_q_v1_50], D_EXP_QUAIA, None, None, "Quaia v1.0.0 |b|>30 SF>0.50", True)
    fit_Q_sf50_v0 = fit_gls_and_nested_poisson(cnt_q_all[m_q_v0_50], sf_v0[m_q_v0_50], n_gal[m_q_v0_50], D_EXP_QUAIA, None, None, "Quaia v0.1.0 |b|>30 SF>0.50", True)

    table2_fits = [
        fit_C, fit_C_raw, fit_C_jecl, fit_C_2t,
        fit_Qv1, fit_Qv0, fit_Q_r1, fit_Qv0_ds, fit_Qv1_dss,
        fit_Q_pad65, fit_Q_pad00, fit_Q_own_v1, fit_Q_own_v0, fit_Q_sf50_v1, fit_Q_sf50_v0,
    ]
    table2_records = [f["nested_summary"] for f in table2_fits]
    max_grad_all45 = max(
        rec["poisson_convergence"][m]["final_grad_norm"]
        for rec in table2_records for m in ("H_free", "H_1", "H_0")
    )
    min_lam_all45 = min(
        rec["poisson_convergence"][m]["min_fitted_lambda"]
        for rec in table2_records for m in ("H_free", "H_1", "H_0")
    )
    all_conv_45 = all(
        rec["poisson_convergence"][m]["converged"]
        for rec in table2_records for m in ("H_free", "H_1", "H_0")
    )
    print(f"    All 45 nested Poisson fits converged={all_conv_45} | max ||grad||_inf = {max_grad_all45:.3e} | min lambda = {min_lam_all45:.4f}")

    # 5. Operational Influence-Function Comparison (Table 3) & Alternative Galactic Mask (Table 4 block 4)
    print("[4] Computing operational influence covariances & self-contained 23,417-pixel alternative Galactic mask...")
    sCQ_fixed = (fit_C["L_fixed_gls"] * cnt_ov_diag[None, :]) @ fit_Qv1["L_fixed_gls"].T
    sCQ_pair = fit_C["L_fixed_gls"][:, p_c_pair] @ fit_Qv1["L_fixed_gls"][:, p_q_pair].T
    f_ov_q = float(np.sum(cnt_ov_diag) / np.sum(cnt_q_u))
    lam_ov_smooth = f_ov_q * fit_Qv1["iv"]
    sCQ_smooth = (fit_C["L_fixed_gls"] * lam_ov_smooth[None, :]) @ fit_Qv1["L_fixed_gls"].T
    smooth_max_rel_pct = 100.0 * float(np.max(np.abs(sCQ_smooth - sCQ_fixed)) / np.max(np.abs(sCQ_fixed)))

    sCQ_raw_if = (fit_C["L_raw_if"] * cnt_ov_diag[None, :]) @ fit_Qv1["L_raw_if"].T
    sCQ_norm_if = (fit_C["L_norm_if"] * cnt_ov_diag[None, :]) @ fit_Qv1["L_norm_if"].T
    sCQ_mle_fisher_pois = (fit_C["L_mle_fisher_if"] * cnt_ov_diag[None, :]) @ fit_Qv1["L_mle_fisher_if"].T
    sCQ_mle_obs_pois = (fit_C["L_mle_obs_if"] * cnt_ov_diag[None, :]) @ fit_Qv1["L_mle_obs_if"].T
    sCQ_mle_fisher_hc0 = (fit_C["L_mle_fisher_if"] * (fit_C["resid_mle"] * fit_Qv1["resid_mle"])[None, :]) @ fit_Qv1["L_mle_fisher_if"].T
    sCQ_mle_obs_hc0 = (fit_C["L_mle_obs_if"] * (fit_C["resid_mle"] * fit_Qv1["resid_mle"])[None, :]) @ fit_Qv1["L_mle_obs_if"].T
    sCQ_v1_hc0 = (fit_C["L_fixed_gls"] * (fit_C["resid_gls"] * fit_Qv1["resid_gls"])[None, :]) @ fit_Qv1["L_fixed_gls"].T
    sCQ_v0_pois = (fit_C["L_fixed_gls"] * cnt_ov_diag[None, :]) @ fit_Qv0["L_fixed_gls"].T

    dS_pair = sCQ_pair - sCQ_fixed
    cb_max_rel_pct = 100.0 * float(np.max(np.abs(dS_pair)) / np.max(np.abs(sCQ_fixed)))
    cb_frob_rel_pct = 100.0 * float(np.linalg.norm(dS_pair, "fro") / np.linalg.norm(sCQ_fixed, "fro"))

    res_fixed = eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, R_FIDUCIAL, "Fixed-norm linear GLS (Poisson, diagonal)", True)
    res_pair = eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_pair, R_FIDUCIAL, "Fixed-norm linear GLS (Poisson, exact pairs)", True)
    res_raw_if = eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_raw_if_pois"], fit_Qv1["S_raw_if_pois"], sCQ_raw_if, R_FIDUCIAL, "Sample-mean-norm raw GLS IF (Poisson)", True)
    res_norm_if = eval_contrast_complete(fit_C["d_norm"], fit_Qv1["d_norm"], fit_C["S_norm_if_pois"], fit_Qv1["S_norm_if_pois"], sCQ_norm_if, R_FIDUCIAL, "Monopole-norm GLS d/a0 IF (Poisson)", True)
    res_mle_fisher_pois = eval_contrast_complete(fit_C["d_mle"], fit_Qv1["d_mle"], fit_C["S_mle_fisher_pois"], fit_Qv1["S_mle_fisher_pois"], sCQ_mle_fisher_pois, R_FIDUCIAL, "Poisson MLE expected-Fisher IF (Poisson)", True)
    res_mle_obs_pois = eval_contrast_complete(fit_C["d_mle"], fit_Qv1["d_mle"], fit_C["S_mle_obs_pois"], fit_Qv1["S_mle_obs_pois"], sCQ_mle_obs_pois, R_FIDUCIAL, "Poisson MLE observed-Hessian IF (Poisson)", True)
    res_mle_fisher_hc0 = eval_contrast_complete(fit_C["d_mle"], fit_Qv1["d_mle"], fit_C["S_mle_fisher_hc0"], fit_Qv1["S_mle_fisher_hc0"], sCQ_mle_fisher_hc0, R_FIDUCIAL, "Poisson MLE expected-Fisher IF (HC0)", True)
    res_mle_obs_hc0 = eval_contrast_complete(fit_C["d_mle"], fit_Qv1["d_mle"], fit_C["S_mle_obs_hc0"], fit_Qv1["S_mle_obs_hc0"], sCQ_mle_obs_hc0, R_FIDUCIAL, "Poisson MLE observed-Hessian IF (HC0)", True)
    res_hc0_23223 = eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_hc0"], fit_Qv1["S_fixed_hc0"], sCQ_v1_hc0, R_FIDUCIAL, "Canonical v1.0.0 HC0 (23,223 pixels)", True)
    res_v0_pois = eval_contrast_complete(fit_C["d_raw"], fit_Qv0["d_raw"], fit_C["S_fixed_pois"], fit_Qv0["S_fixed_pois"], sCQ_v0_pois, R_FIDUCIAL, "Canonical v0.1.0 Poisson (23,223 pixels)", True)
    res_alt_23417 = compute_alternative_galactic_mask_hc(cat, quaia, sf_v1, mask_tbl)

    T_fix = res_fixed["T_with_overlap"]
    Z_fix = res_fixed["Z3_with_overlap"]
    V_fix = np.array(res_fixed["full_precision"]["V_with_overlap"])

    def rel_vs_fixed(res_obj):
        V_o = np.array(res_obj["full_precision"]["V_with_overlap"])
        entry_rel = 100.0 * np.abs(V_o - V_fix) / np.abs(V_fix)
        return {
            "rel_diff_V_maxnorm_pct": 100.0 * float(np.max(np.abs(V_o - V_fix)) / np.max(np.abs(V_fix))),
            "rel_diff_V_frob_pct": 100.0 * float(np.linalg.norm(V_o - V_fix, "fro") / np.linalg.norm(V_fix, "fro")),
            "rel_diff_V_yz_entry_pct": float(entry_rel[1, 2]),
            "rel_diff_V_xz_entry_pct": float(entry_rel[0, 2]),
            "max_entrywise_rel_diff_V_pct": float(np.max(entry_rel)),
            "rel_diff_T_pct": 100.0 * abs(res_obj["T_with_overlap"] - T_fix) / T_fix,
            "rel_diff_Z_pct": 100.0 * abs(res_obj["Z3_with_overlap"] - Z_fix) / Z_fix,
            "abs_diff_Z_sigma": abs(res_obj["Z3_with_overlap"] - Z_fix),
        }

    op_deltas = {
        "exact_pair_vs_fixed": rel_vs_fixed(res_pair),
        "raw_GLS_IF_vs_fixed": rel_vs_fixed(res_raw_if),
        "monopole_norm_GLS_IF_vs_fixed": rel_vs_fixed(res_norm_if),
        "MLE_expected_Fisher_IF_Pois_vs_fixed": rel_vs_fixed(res_mle_fisher_pois),
        "MLE_observed_Hessian_IF_Pois_vs_fixed": rel_vs_fixed(res_mle_obs_pois),
        "MLE_obs_vs_Fisher_HC0_abs_Z_diff": abs(res_mle_obs_hc0["Z3_with_overlap"] - res_mle_fisher_hc0["Z3_with_overlap"]),
        "MLE_obs_vs_Fisher_Pois_abs_Z_diff": abs(res_mle_obs_pois["Z3_with_overlap"] - res_mle_fisher_pois["Z3_with_overlap"]),
    }

    norm_shifts = {}
    for nm_f, fobj in [("CatWISE_S21", fit_C), ("Quaia_v1.0.0", fit_Qv1), ("Quaia_v0.1.0", fit_Qv0)]:
        norm_shifts[nm_f] = {
            "a0": float(fobj["a0"]),
            "vec_diff_norm_vs_raw": float(np.linalg.norm(fobj["d_norm"] - fobj["d_raw"])),
            "vec_diff_mle_vs_norm": float(np.linalg.norm(fobj["d_mle"] - fobj["d_norm"])),
            "D_raw": float(np.linalg.norm(fobj["d_raw"])),
            "D_norm": float(np.linalg.norm(fobj["d_norm"])),
            "D_mle": float(np.linalg.norm(fobj["d_mle"])),
            "final_grad_norm": float(fobj["mle_free_diag"]["final_grad_norm"]),
            "n_iter_mle": int(fobj["mle_free_diag"]["n_iter"]),
        }

    # 6. Six Joint Template Refits (R1-R4), R2 Decomposition & Complete Table 9 + Table 10 Sensitivity Grids
    print("[5] Computing R1-R4 joint refits, Table 9/10 sensitivity grids, and Appendix A tables...")
    t5_names = ["dust", "stars", "m10", "unwise", "unwisescan"]
    T5_list = [tmaps[k][mask_canon] for k in t5_names]
    zodi_proxy = 1.0 / np.sqrt(sin_el ** 2 + 0.05 ** 2)
    T6_names = t5_names + ["zodi_proxy"]
    T6_list = T5_list + [zodi_proxy]
    T10_names = T6_names + ["dust^2", "stars^2", "unwisescan^2", "zodi_proxy^2"]
    T10_list = T6_list + [dust_u ** 2, stars_u ** 2, scan_u ** 2, zodi_proxy ** 2]

    fit_C_r1 = fit_gls_and_nested_poisson(cnt_c_u, np.ones_like(cnt_c_u), n_u, D_EXP_CAT,
                                          [abs_el, np.log(w1cov_c_u), ebv_c_u], ["|beta_ecl|", "ln(w1cov)", "E(B-V)"], "CatWISE R1 (3 templates)")
    fit_C_r2 = fit_gls_and_nested_poisson(cnt_c_u, c_s21_u, n_u, D_EXP_CAT, T5_list, t5_names, "CatWISE R2 (5 public)")
    fit_Q_r2 = fit_gls_and_nested_poisson(cnt_q_u, sf_v1_u, n_u, D_EXP_QUAIA, T5_list, t5_names, "Quaia R2 (5 public)")
    fit_C_r3 = fit_gls_and_nested_poisson(cnt_c_u, c_s21_u, n_u, D_EXP_CAT, T6_list, T6_names, "CatWISE R3 (5+zodi)")
    fit_Q_r3 = fit_gls_and_nested_poisson(cnt_q_u, sf_v1_u, n_u, D_EXP_QUAIA, T6_list, T6_names, "Quaia R3 (5+zodi)")
    fit_C_r4 = fit_gls_and_nested_poisson(cnt_c_u, c_s21_u, n_u, D_EXP_CAT, T10_list, T10_names, "CatWISE R4 (6 linear + 4 squared)")
    fit_Q_r4 = fit_gls_and_nested_poisson(cnt_q_u, sf_v1_u, n_u, D_EXP_QUAIA, T10_list, T10_names, "Quaia R4 (6 linear + 4 squared)")

    def build_refit_record(fC, fQ, mode, label, cC_desc, cQ_desc):
        if mode == "Poisson":
            sCC, sQQ = fC["S_fixed_pois"], fQ["S_fixed_pois"]
            sCQ = (fC["L_fixed_gls"] * cnt_ov_diag[None, :]) @ fQ["L_fixed_gls"].T
        else:
            sCC, sQQ = fC["S_fixed_hc0"], fQ["S_fixed_hc0"]
            sCQ = (fC["L_fixed_gls"] * (fC["resid_gls"] * fQ["resid_gls"])[None, :]) @ fQ["L_fixed_gls"].T
        rec = eval_contrast_complete(fC["d_raw"], fQ["d_raw"], sCC, sQQ, sCQ, R_FIDUCIAL, label, include_full_precision=True)
        rec["specification"] = {
            "covariance_estimator": mode,
            "nuisance_fitting_mode": "separate nuisance coefficients fitted inside each catalog with joint cross-covariance propagation",
            "CatWISE_baseline_completeness": cC_desc,
            "CatWISE_nuisance_columns": fC["used_names"],
            "CatWISE_standalone_gls": fC["standalone_gls"],
            "Quaia_baseline_completeness": cQ_desc,
            "Quaia_nuisance_columns": fQ["used_names"],
            "Quaia_standalone_gls": fQ["standalone_gls"],
        }
        return rec

    refits = {
        "R1_Poisson": build_refit_record(fit_C_r1, fit_Q_r1, "Poisson", "R1 Survey-specific (Poisson)", "uniform (c_C = 1; |beta_ecl| fitted jointly)", "Quaia v1.0.0"),
        "R1_HC0": build_refit_record(fit_C_r1, fit_Q_r1, "HC0", "R1 Survey-specific (HC0)", "uniform (c_C = 1; |beta_ecl| fitted jointly)", "Quaia v1.0.0"),
        "R2_Poisson": build_refit_record(fit_C_r2, fit_Q_r2, "Poisson", "R2 Shared 5 active public templates (Poisson)", "S21 linear |beta_ecl| trend", "Quaia v1.0.0"),
        "R2_HC0": build_refit_record(fit_C_r2, fit_Q_r2, "HC0", "R2 Shared 5 active public templates (HC0)", "S21 linear |beta_ecl| trend", "Quaia v1.0.0"),
        "R3_HC0": build_refit_record(fit_C_r3, fit_Q_r3, "HC0", "R3 Shared 5 templates + zodiacal proxy (HC0)", "S21 linear |beta_ecl| trend", "Quaia v1.0.0"),
        "R4_HC0": build_refit_record(fit_C_r4, fit_Q_r4, "HC0", "R4 Shared 6 linear + 4 squared templates (HC0)", "S21 linear |beta_ecl| trend", "Quaia v1.0.0"),
    }

    d_base = fit_C["d_raw"] - R_FIDUCIAL * fit_Qv1["d_raw"]
    V_base_hc0 = np.array(res_hc0_23223["full_precision"]["V_with_overlap"])
    d_r2 = fit_C_r2["d_raw"] - R_FIDUCIAL * fit_Q_r2["d_raw"]
    V_r2_hc0 = np.array(refits["R2_HC0"]["full_precision"]["V_with_overlap"])
    T_b_b = float(d_base @ np.linalg.solve(V_base_hc0, d_base))
    T_b_r2 = float(d_base @ np.linalg.solve(V_r2_hc0, d_base))
    T_r2_b = float(d_r2 @ np.linalg.solve(V_base_hc0, d_r2))
    T_r2_r2 = float(d_r2 @ np.linalg.solve(V_r2_hc0, d_r2))
    dT_r2 = T_b_b - T_r2_r2
    r2_decomp = {
        "T_origVec_origCov": T_b_b, "T_origVec_R2Cov": T_b_r2,
        "T_R2Vec_origCov": T_r2_b, "T_R2Vec_R2Cov": T_r2_r2, "total_drop": dT_r2,
        "cov_first_pct": 100.0 * (T_b_b - T_b_r2) / dT_r2,
        "vec_first_cov_pct": 100.0 * (T_r2_b - T_r2_r2) / dT_r2,
        "symmetric_mean_cov_pct": 50.0 * ((T_b_b - T_b_r2) + (T_r2_b - T_r2_r2)) / dT_r2,
        "symmetric_mean_vec_pct": 50.0 * ((T_b_r2 - T_r2_r2) + (T_b_b - T_r2_b)) / dT_r2,
    }

    # Complete Table 9 sensitivity grid + Table 10 R2 systematic floor grid
    phi_C, phi_Q = fit_C["rchi2_gls"], fit_Qv1["rchi2_gls"]
    V_odA = phi_C * fit_C["S_fixed_pois"] + (R_FIDUCIAL ** 2) * phi_Q * fit_Qv1["S_fixed_pois"] - R_FIDUCIAL * np.sqrt(phi_C * phi_Q) * (sCQ_fixed + sCQ_fixed.T)
    V_odB = phi_C * fit_C["S_fixed_pois"] + (R_FIDUCIAL ** 2) * phi_Q * fit_Qv1["S_fixed_pois"] - R_FIDUCIAL * (sCQ_fixed + sCQ_fixed.T)

    s_zero_r2 = find_zero_b95_threshold(d_r2, V_r2_hc0, R_FIDUCIAL)
    s_zero_odA = find_zero_b95_threshold(d_base, V_odA, R_FIDUCIAL)
    s_zero_odB = find_zero_b95_threshold(d_base, V_odB, R_FIDUCIAL)
    s_zero_hc0 = find_zero_b95_threshold(d_base, V_base_hc0, R_FIDUCIAL)

    def eval_V_row(diff_v, V_m, r_v):
        T_v = float(diff_v @ np.linalg.solve(V_m, diff_v))
        p_v, z_v = chi2_to_z(T_v, 3)
        b95_v, _, _ = bmin_ellipsoid_lower_bound(diff_v, V_m, r_v, 0.95)
        return {"T": T_v, "Z3": z_v, "p3": p_v, "B_min_95pct_lb": float(b95_v)}

    table9_sensitivity = {
        "r_perturbations": {
            "Williams_text_based_1p349890": eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, 5.8280 / 4.31739),
            "r_minus_10pct": eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, 0.90 * R_FIDUCIAL),
            "r_minus_5pct": eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, 0.95 * R_FIDUCIAL),
            "r_plus_5pct": eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, 1.05 * R_FIDUCIAL),
            "r_plus_10pct": eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, 1.10 * R_FIDUCIAL),
            "illustrative_AQ_4p222": eval_contrast_complete(fit_C["d_raw"], fit_Qv1["d_raw"], fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, A_C_fid / 4.222),
        },
        "illustrative_lss_scenarios": {
            f"rho_{rho:.1f}": eval_V_row(
                d_base,
                V_fix + ((1.2e-3) ** 2 + (R_FIDUCIAL * 1.0e-3) ** 2 - 2.0 * R_FIDUCIAL * rho * 1.2e-3 * 1.0e-3) * np.eye(3),
                R_FIDUCIAL,
            )
            for rho in (0.0, 0.7, 1.0)
        },
        "overdispersion_and_sys_floor_grid": {
            f"sigma_sys_{s_v:.3f}": {
                "OD_A": eval_V_row(d_base, V_odA + (1.0 + R_FIDUCIAL ** 2) * (s_v ** 2) * np.eye(3), R_FIDUCIAL),
                "OD_B": eval_V_row(d_base, V_odB + (1.0 + R_FIDUCIAL ** 2) * (s_v ** 2) * np.eye(3), R_FIDUCIAL),
                "HC0": eval_V_row(d_base, V_base_hc0 + (1.0 + R_FIDUCIAL ** 2) * (s_v ** 2) * np.eye(3), R_FIDUCIAL),
            }
            for s_v in (0.0, 0.001, 0.002, 0.003, 0.004)
        },
    }

    r2_sys_grid = []
    for s_val in (0.0, 0.0010, 0.0015, s_zero_r2, 0.0020, 0.0030, 0.0040):
        row = eval_V_row(d_r2, V_r2_hc0 + (1.0 + R_FIDUCIAL ** 2) * (s_val ** 2) * np.eye(3), R_FIDUCIAL)
        row["sigma_sys_additional"] = float(s_val)
        r2_sys_grid.append(row)

    # Appendix A.1 (M1-M4 gauge retention), A.2 (correlated LOTO), A.3 (Williams Table 2 borrowed covariance)
    def ret_frac(A_vec, T_mat):
        Q, _ = np.linalg.qr(T_mat)
        resid = A_vec - Q @ (Q.T @ A_vec)
        return float(np.dot(resid, resid) / np.dot(A_vec, A_vec))

    x_bins = np.array([1.3, 1.5, 1.7, 1.9])
    ones4 = np.ones(4)
    T_1x = np.column_stack([ones4, x_bins])
    appendix_a1 = {
        "M1a": ret_frac(np.array([A_C_fid, A_Q_fid]), np.ones((2, 1))),
        "M1b": ret_frac(2.0 + 2.0 * x_bins, ones4[:, None]),
        "M2": ret_frac(2.0 + (1.0 + np.array([0.75, 0.95, 1.15, 1.35])) * x_bins, T_1x),
        "M3": ret_frac(2.0 + 2.0 * x_bins, T_1x),
        "M4": ret_frac(2.0 + (1.0 + np.array([1.00, 1.01, 1.02, 1.03])) * x_bins, T_1x),
    }

    vC = (C_KMS / A_C_fid) * fit_C["d_raw"]
    vQ = (C_KMS / A_Q_fid) * fit_Qv1["d_raw"]
    Sv_CC = (C_KMS / A_C_fid) ** 2 * fit_C["S_fixed_pois"]
    Sv_QQ = (C_KMS / A_Q_fid) ** 2 * fit_Qv1["S_fixed_pois"]
    Sv_CQ = (C_KMS / A_C_fid) * (C_KMS / A_Q_fid) * sCQ_fixed
    S_tot = np.block([[Sv_CC, Sv_CQ], [Sv_CQ.T, Sv_QQ]])
    S_tot = 0.5 * (S_tot + S_tot.T)
    B_loto = np.vstack([np.eye(3), np.eye(3)])
    S_tot_inv_B = np.linalg.solve(S_tot, B_loto)
    Sv_full = np.linalg.inv(B_loto.T @ S_tot_inv_B)
    W_joint = Sv_full @ S_tot_inv_B.T
    v_full = W_joint @ np.concatenate([vC, vQ])
    dv_loto = v_full - vC
    D_mat = W_joint - np.hstack([np.eye(3), np.zeros((3, 3))])
    C_delta = D_mat @ S_tot @ D_mat.T
    loto_id_err = float(np.max(np.abs(C_delta - (Sv_CC - Sv_full))))
    T_loto = float(dv_loto @ np.linalg.solve(C_delta, dv_loto))
    appendix_a2 = {
        "vC_kms": [float(x) for x in vC],
        "vQ_kms": [float(x) for x in vQ],
        "v_full_kms": [float(x) for x in v_full],
        "C_delta_eigs_kms2": [float(x) for x in np.sort(np.linalg.eigvalsh(0.5 * (C_delta + C_delta.T)))],
        "C_delta_identity_max_err_kms2": loto_id_err,
        "T_loto": T_loto,
    }

    dC_W = 0.0124 * lonlat_to_unitvec(np.array([191.4]), np.array([34.7]))[0]
    dQ_W = 0.0145 * lonlat_to_unitvec(np.array([309.7]), np.array([23.7]))[0]
    diff_W = dC_W - R_FIDUCIAL * dQ_W
    appendix_a3 = {
        "baseline_borrowed_poisson": eval_contrast_complete(dC_W, dQ_W, fit_C["S_fixed_pois"], fit_Qv1["S_fixed_pois"], sCQ_fixed, R_FIDUCIAL),
        "borrowed_OD_grid": {
            f"sigma_sys_{s_v:.3f}": {
                "OD_A": eval_V_row(diff_W, V_odA + (1.0 + R_FIDUCIAL ** 2) * (s_v ** 2) * np.eye(3), R_FIDUCIAL),
                "OD_B": eval_V_row(diff_W, V_odB + (1.0 + R_FIDUCIAL ** 2) * (s_v ** 2) * np.eye(3), R_FIDUCIAL),
            }
            for s_v in (0.0, 0.002, 0.004)
        },
    }
    print(f"    Appendix A.3 exact OD-A (sigma_sys=0): T={appendix_a3['borrowed_OD_grid']['sigma_sys_0.000']['OD_A']['T']:.6f}, p3={appendix_a3['borrowed_OD_grid']['sigma_sys_0.000']['OD_A']['p3']:.6e}")

    # 7. Template Transfer Matrices & Dual 100-Block Jackknife Calibration (with ALL 3 §8.7 Safeguards!)
    print("[6] Running 7 transfer calibrations (49,000 maps, seed 202704) + dual 100-block jackknifes...")
    rng_transfer = np.random.default_rng(202704)
    t7_names = ["dust", "stars", "m10", "mcs", "unwise", "mcsunwise", "unwisescan"]
    T7_common = np.column_stack([tmaps[k][mask_canon] for k in t7_names])
    T7z_common = np.column_stack([T7_common, zodi_proxy])
    Tquad_common = np.column_stack([T7z_common, dust_u ** 2, stars_u ** 2, scan_u ** 2, zodi_proxy ** 2])

    T7_qown = np.column_stack([tmaps[k][m_q_own_05] for k in t7_names])
    n_qown = n_gal[m_q_own_05]
    c_qown = sf_v1[m_q_own_05]
    nbar_qown = float(np.mean(cnt_q_all[m_q_own_05] / c_qown))

    def run_transfer_safeguarded(nbar, c_arr, T_raw, n_vec, col_names, label, n_mocks=1000):
        w = nbar * c_arr
        sw = float(np.sum(w))
        sw_sqrt = np.sqrt(w)
        # Document BOTH unweighted and weighted SD column screening explicitly
        stds_unw = np.std(T_raw, axis=0)
        keep_unw = stds_unw > 1e-12
        stds_w = np.array([float(np.sqrt(np.average((T_raw[:, k] - np.average(T_raw[:, k], weights=w)) ** 2, weights=w))) for k in range(T_raw.shape[1])])
        keep_w = stds_w > 1e-12
        if not np.array_equal(keep_unw, keep_w):
            raise RuntimeError(f"Unweighted vs weighted zero-variance screening disagreed for {label}")
        dropped = [nm for nm, ok in zip(col_names, keep_unw) if not ok]
        T_nz = T_raw[:, keep_unw]

        Xc = n_vec - np.average(n_vec, axis=0, weights=w)
        Tc = T_nz - np.average(T_nz, axis=0, weights=w)
        U_T, s_T, _ = np.linalg.svd(Tc * sw_sqrt[:, None], full_matrices=False)
        Q_T = U_T[:, s_T > 1e-10 * s_T[0]]

        Xw = Xc * sw_sqrt[:, None]
        A = Xw.T @ Xw
        A_inv = np.linalg.inv(A)
        eA, vA = np.linalg.eigh(A)
        A_inv_sqrt = (vA * (1.0 / np.sqrt(eA))) @ vA.T
        X_perp_w = Xw - Q_T @ (Q_T.T @ Xw)
        M_eff = X_perp_w.T @ X_perp_w
        M_eff_inv = np.linalg.inv(M_eff)
        R_seq = A_inv @ M_eff
        G = A_inv_sqrt @ M_eff @ A_inv_sqrt
        L_seq = A_inv @ X_perp_w.T

        eigs_G = np.sort(np.linalg.eigvalsh(G))
        svals_R = np.sort(np.linalg.svd(R_seq, compute_uv=False))
        dir_norms = [float(np.linalg.norm(R_seq[:, j])) for j in range(3)]

        theo_worst_sd = float(1.0 / np.sqrt(eigs_G[0]))
        theo_worst_var = float(1.0 / eigs_G[0])
        theo_galx_var = float(M_eff_inv[0, 0] / A_inv[0, 0])
        theo_galx_sd = float(np.sqrt(theo_galx_var))

        # Direct analytic FD identity check at BOTH h = 0.01 AND h = 0.02!
        nbar_w = np.average(n_vec, axis=0, weights=w)
        sum_c = float(np.sum(c_arr))

        def noiseless_fd_R(h_step):
            R_fd = np.empty((3, 3), dtype=np.float64)
            for j in range(3):
                ej = np.zeros(3); ej[j] = h_step
                lam_p = w * (1.0 + n_vec @ ej)
                lam_m = w * (1.0 - n_vec @ ej)
                yp = (lam_p / ((np.sum(lam_p) / sum_c) * c_arr)) - 1.0
                ym = (lam_m / ((np.sum(lam_m) / sum_c) * c_arr)) - 1.0
                ywp = yp * sw_sqrt; ywp -= (np.sum(ywp * sw_sqrt) / sw) * sw_sqrt
                ywm = ym * sw_sqrt; ywm -= (np.sum(ywm * sw_sqrt) / sw) * sw_sqrt
                R_fd[:, j] = (L_seq @ (ywp - ywm)) / (2.0 * h_step)
            return R_fd

        R_fd_01 = noiseless_fd_R(0.01)
        R_fd_02 = noiseless_fd_R(0.02)
        formula_err_01 = float(np.max(np.abs(R_fd_01 - R_seq / (1.0 - (0.01 * nbar_w) ** 2)[None, :])))
        formula_err_02 = float(np.max(np.abs(R_fd_02 - R_seq / (1.0 - (0.02 * nbar_w) ** 2)[None, :])))
        if max(formula_err_01, formula_err_02) >= 1e-13:
            raise RuntimeError(f"Closed-form FD identity failed for {label}")
        fd_err_01 = float(np.max(np.abs(R_fd_01 - R_seq)))
        fd_err_02 = float(np.max(np.abs(R_fd_02 - R_seq)))
        fd_quad_ratio = fd_err_02 / max(fd_err_01, 1e-30)

        d_amp = 0.02

        def sim_dhat(d_vec):
            out_d = np.empty((n_mocks, 3), dtype=np.float64)
            lam = np.maximum(w * (1.0 + n_vec @ d_vec), 1e-6)
            for b0 in range(0, n_mocks, 200):
                bs = min(200, n_mocks - b0)
                N_sim = rng_transfer.poisson(lam[None, :], size=(bs, len(w)))
                nbar_sim = np.sum(N_sim, axis=1, keepdims=True) / sum_c
                y_sim = (N_sim / (nbar_sim * c_arr[None, :])) - 1.0
                yw = y_sim * sw_sqrt[None, :]
                yw_c = yw - (np.sum(yw * sw_sqrt[None, :], axis=1, keepdims=True) / sw) * sw_sqrt[None, :]
                out_d[b0:b0 + bs] = (L_seq @ yw_c.T).T
            return out_d

        d_null = sim_dhat(np.zeros(3))
        R_mc = np.empty((n_mocks, 3, 3), dtype=np.float64)
        for j in range(3):
            ej = np.zeros(3); ej[j] = d_amp
            R_mc[:, :, j] = (sim_dhat(+ej) - sim_dhat(-ej)) / (2.0 * d_amp)
        R_hat = np.mean(R_mc, axis=0)

        # Safeguard: verify selected minimum eigenvalue is strictly real across R_hat and all 100 LOO blocks
        def real_min_eig_checked(mat):
            ev = np.linalg.eigvals(mat)
            idx_min = int(np.argmin(np.real(ev)))
            if abs(float(np.imag(ev[idx_min]))) > 1e-12:
                raise RuntimeError(f"Non-real minimum eigenvalue detected in {label}: {ev[idx_min]}")
            return float(np.real(ev[idx_min])), float(np.max(np.abs(np.imag(ev))))

        lmin_hat, max_imag_all = real_min_eig_checked(R_hat)

        K_jk = 100
        blk = n_mocks // K_jk
        R_sum = np.sum(R_mc, axis=0)
        jk_lmin = np.empty(K_jk)
        d_null_deb = (np.linalg.inv(R_seq) @ d_null.T).T
        sig_nom_x = float(np.sqrt(A_inv[0, 0]))
        emp_galx_sd = float(np.std(d_null_deb[:, 0], ddof=1) / sig_nom_x)
        jk_sd_x = np.empty(K_jk)
        for ch in range(K_jk):
            R_loo = (R_sum - np.sum(R_mc[ch * blk:(ch + 1) * blk], axis=0)) / (n_mocks - blk)
            jk_lmin[ch], im_b = real_min_eig_checked(R_loo)
            max_imag_all = max(max_imag_all, im_b)
            keep_mask = np.ones(n_mocks, dtype=bool)
            keep_mask[ch * blk:(ch + 1) * blk] = False
            jk_sd_x[ch] = float(np.std(d_null_deb[keep_mask, 0], ddof=1) / sig_nom_x)

        se_lmin = float(np.sqrt((K_jk - 1.0) / K_jk * np.sum((jk_lmin - np.mean(jk_lmin)) ** 2)))
        se_emp_sd_x = float(np.sqrt((K_jk - 1.0) / K_jk * np.sum((jk_sd_x - np.mean(jk_sd_x)) ** 2)))
        z_lmin = (lmin_hat - float(eigs_G[0])) / se_lmin
        z_sd_x = (emp_galx_sd - theo_galx_sd) / se_emp_sd_x
        return {
            "label": label,
            "active_rank": int(Q_T.shape[1]),
            "input_cols": int(T_raw.shape[1]),
            "dropped_zero_cols": dropped,
            "unweighted_and_weighted_screening_identical": True,
            "A_nominal_info": mat_full(A),
            "M_eff_info": mat_full(M_eff),
            "R_seq_analytic": mat_full(R_seq),
            "G_normalized_info": mat_full(G),
            "lambda_min_G_eq_R": float(eigs_G[0]),
            "sigma_min_R": float(svals_R[0]),
            "sigma_min_minus_lambda_min": float(svals_R[0] - eigs_G[0]),
            "amp_loss_pct": float(100.0 * (1.0 - float(eigs_G[0]))),
            "power_loss_pct": float(100.0 * (1.0 - float(eigs_G[0] ** 2))),
            "directional_norm_Re_xyz": dir_norms,
            "analytic_worst_sd_ratio_lmin_inv_sqrt": theo_worst_sd,
            "analytic_worst_var_ratio_lmin_inv": theo_worst_var,
            "analytic_galx_sd_ratio": theo_galx_sd,
            "analytic_galx_var_ratio": theo_galx_var,
            "mc_lambda_min_hat": lmin_hat,
            "mc_lambda_min_SE_jk100": se_lmin,
            "mc_lambda_min_z": z_lmin,
            "mc_all_eigenvalues_max_abs_imag": max_imag_all,
            "null_mock_galx_estimator_definition": "sample standard deviation (ddof=1) of debiased null mock x-component (R_seq^{-1} d_seq)_x divided by analytic nominal SD sqrt((A^{-1})_xx)",
            "null_mock_galx_summary": {
                "n_null_mocks": int(n_mocks),
                "analytic_nominal_sigma_x": sig_nom_x,
                "debiased_null_x_mean": float(np.mean(d_null_deb[:, 0])),
                "debiased_null_x_sd_ddof1": float(np.std(d_null_deb[:, 0], ddof=1)),
                "mc_null_galx_sd_ratio": emp_galx_sd,
                "mc_null_galx_sd_SE_jk100": se_emp_sd_x,
                "mc_null_galx_var_ratio": emp_galx_sd ** 2,
                "mc_null_galx_sd_z_vs_theo": z_sd_x,
            },
            "nbar_w_gal": [float(x) for x in nbar_w],
            "noiseless_fd_err_h0p01": fd_err_01,
            "noiseless_fd_err_h0p02": fd_err_02,
            "noiseless_fd_ratio_0p02_over_0p01": fd_quad_ratio,
            "closed_form_identity_err_h0p01": formula_err_01,
            "closed_form_identity_err_h0p02": formula_err_02,
            "jk100_loo_lambda_min_blocks": [float(x) for x in jk_lmin],
            "jk100_loo_galx_sd_ratio_blocks": [float(x) for x in jk_sd_x],
        }

    t7z_names = t7_names + ["zodi_proxy"]
    tquad_names = t7z_names + ["dust^2", "stars^2", "unwisescan^2", "zodi_proxy^2"]
    transfers = {
        "CatWISE_7template_common": run_transfer_safeguarded(fit_C["nbar"], c_s21_u, T7_common, n_u, t7_names, "CatWISE 7t (common)"),
        "CatWISE_7template_zodi_common": run_transfer_safeguarded(fit_C["nbar"], c_s21_u, T7z_common, n_u, t7z_names, "CatWISE 7t+zodi (common)"),
        "CatWISE_quadratic_common": run_transfer_safeguarded(fit_C["nbar"], c_s21_u, Tquad_common, n_u, tquad_names, "CatWISE quad (common)"),
        "Quaia_7template_common": run_transfer_safeguarded(fit_Qv1["nbar"], sf_v1_u, T7_common, n_u, t7_names, "Quaia 7t (common)"),
        "Quaia_7template_zodi_common": run_transfer_safeguarded(fit_Qv1["nbar"], sf_v1_u, T7z_common, n_u, t7z_names, "Quaia 7t+zodi (common)"),
        "Quaia_quadratic_common": run_transfer_safeguarded(fit_Qv1["nbar"], sf_v1_u, Tquad_common, n_u, tquad_names, "Quaia quad (common)"),
        "Quaia_7template_own_b30": run_transfer_safeguarded(nbar_qown, c_qown, T7_qown, n_qown, t7_names, "Quaia 7t (own |b|>30)"),
    }
    max_im_global = max(v["mc_all_eigenvalues_max_abs_imag"] for v in transfers.values())
    max_fd01_err = max(v["closed_form_identity_err_h0p01"] for v in transfers.values())
    max_fd02_err = max(v["closed_form_identity_err_h0p02"] for v in transfers.values())
    print(f"    Transfer safeguards OK: max |Im(eig)| = {max_im_global:.3e}, max FD id err(0.01)={max_fd01_err:.3e}, (0.02)={max_fd02_err:.3e}")

    # 8. Standalone Quaia dust + stars Plug-In Null Experiment (Seed 202705)
    print("[7] Running Quaia dust+stars plug-in null test (4,000 maps, seed 202705)...")
    rng_null = np.random.default_rng(202705)
    w_q = fit_Qv1["iv"]
    d0, d1 = fit_Qv1["d_raw"], fit_Q_r1["d_raw"]
    F0, F1 = np.linalg.inv(fit_Qv1["S_fixed_pois"]), np.linalg.inv(fit_Q_r1["S_fixed_pois"])
    M0, M1 = fit_Qv1["L_fixed_gls"] * w_q[None, :], fit_Q_r1["L_fixed_gls"] * w_q[None, :]
    fpar0_s, fpar1_s = float(E_CMB @ F0 @ E_CMB), float(E_CMB @ F1 @ E_CMB)

    def eval_perp(d_v, F_m, fp):
        rp = d_v - ((E_CMB @ F_m @ d_v) / fp) * E_CMB
        return float(rp @ F_m @ rp)

    T0_q, T1_q = eval_perp(d0, F0, fpar0_s), eval_perp(d1, F1, fpar1_s)
    T_d0_F1, T_d1_F0 = eval_perp(d0, F1, fpar1_s), eval_perp(d1, F0, fpar0_s)
    obs_drop, obs_ratio = T0_q - T1_q, T1_q / T0_q

    R_joint_cosmo = M1 @ n_u
    T_ds_mat = np.column_stack([dust_u, stars_u])
    T_ds_std = T_ds_mat - np.average(T_ds_mat, axis=0, weights=w_q)
    T_ds_std /= np.sqrt(np.average(T_ds_std ** 2, axis=0, weights=w_q))
    R_joint_nuis = M1 @ T_ds_std

    n_null = 2000

    def run_plugin_stream(d_true):
        lam = np.maximum(w_q * (1.0 + n_u @ d_true), 1e-6)
        dc0 = np.empty(n_null, dtype=np.float64)
        dc1 = np.empty(n_null, dtype=np.float64)
        for b0 in range(0, n_null, 200):
            bs = min(200, n_null - b0)
            Ns = rng_null.poisson(lam[None, :], size=(bs, len(w_q)))
            nc = Ns / sf_v1_u[None, :]
            ys = nc / np.mean(nc, axis=1, keepdims=True) - 1.0
            d0_s = (M0 @ ys.T).T
            d1_s = (M1 @ ys.T).T
            r0s = d0_s - (((d0_s @ F0) @ E_CMB) / fpar0_s)[:, None] * E_CMB[None, :]
            r1s = d1_s - (((d1_s @ F1) @ E_CMB) / fpar1_s)[:, None] * E_CMB[None, :]
            dc0[b0:b0 + bs] = np.einsum("ij,jk,ik->i", r0s, F0, r0s)
            dc1[b0:b0 + bs] = np.einsum("ij,jk,ik->i", r1s, F1, r1s)
        drops = dc0 - dc1
        ratios = dc1 / np.maximum(dc0, 1e-12)
        k_r, k_d = int(np.sum(ratios <= obs_ratio)), int(np.sum(drops >= obs_drop))
        p_r, p_d = k_r / n_null, k_d / n_null
        return {
            "n_realizations": n_null,
            "mean_T0": float(np.mean(dc0)), "mean_T1": float(np.mean(dc1)),
            "ratio_median": float(np.median(ratios)),
            "ratio_p05_p95": [float(np.percentile(ratios, 5)), float(np.percentile(ratios, 95))],
            "drop_mean": float(np.mean(drops)), "drop_p95": float(np.percentile(drops, 95)),
            "count_ratio_le_obs": k_r, "p_ratio": p_r,
            "p_ratio_mc_se": float(np.sqrt(p_r * (1.0 - p_r) / n_null)),
            "p_ratio_plus_one": (k_r + 1.0) / (n_null + 1.0),
            "count_drop_ge_obs": k_d, "p_drop": p_d,
            "p_drop_mc_se": float(np.sqrt(p_d * (1.0 - p_d) / n_null)),
            "p_drop_plus_one": (k_d + 1.0) / (n_null + 1.0),
        }

    quaia_ds_section = {
        "T0_baseline": T0_q, "T1_after_dust_stars": T1_q,
        "T_cov_first_intermediate": T_d0_F1, "T_vec_first_intermediate": T_d1_F0,
        "observed_drop": obs_drop, "observed_ratio": obs_ratio,
        "cov_first_pct": 100.0 * (T0_q - T_d0_F1) / obs_drop,
        "vec_first_cov_pct": 100.0 * (T_d1_F0 - T1_q) / obs_drop,
        "symmetric_mean_cov_pct": 50.0 * ((T0_q - T_d0_F1) + (T_d1_F0 - T1_q)) / obs_drop,
        "fixed_norm_unit_signal_response_max_err": float(np.max(np.abs(R_joint_cosmo - np.eye(3)))),
        "fixed_norm_nuisance_annihilation_max_abs_std_basis": float(np.max(np.abs(R_joint_nuis))),
        "rng_seed_pcg64": 202705,
        "plugin_null_at_d0": run_plugin_stream(d0),
        "pure_cmb_null": run_plugin_stream(D_EXP_QUAIA * E_CMB),
    }

    # Assemble DETERMINISTIC scientific supplement (ZERO runtime, ZERO local paths!)
    supplement = {
        "metadata": {
            "title": "Shared-Source Covariance, Selection-Release Dependence, and Dipole Transfer in CatWISE2020 and Quaia",
            "generator_script": "reproduce_catwise_quaia_dipole.py",
            "input_data_archives": {
                "CatWISE2020_S21": "Zenodo 8303800",
                "Quaia_v0.1.0": "Zenodo 8060755",
                "Quaia_v1.0.0": "Zenodo 10403370",
            },
            "expected_input_files_sha256": EXPECTED_INPUT_SHA256,
            "canonical_mask_icrs_nside64_ring_n_pixels": int(mask_canon.sum()),
            "canonical_mask_bool_array_sha256": mask_canon_sha256,
            "s21_ecliptic_trend_fit": s21_trend_spec,
            "rng_streams": {
                "transfer_calibration": "NumPy default_rng(202704) PCG64; 7 pipelines sequentially, 7,000 independent Poisson maps/pipeline (1,000 null + 1,000 per +-0.02 e_j, j=x,y,z)",
                "quaia_dust_stars_plugin_null": "NumPy default_rng(202705) PCG64; 2,000 maps at d0 followed by 2,000 maps at 0.0053*e_CMB",
            },
        },
        "ellis_baldwin_parameters": eb_params,
        "crossmatch_and_disjoint_control": {
            "full_b30_N_Quaia": n_q_b30,
            "full_b30_N_matched_2arcsec": n_ov_b30,
            "full_b30_dup_Q_to_same_C": n_dup_q2c_b30,
            "full_b30_dup_C_to_same_Q": n_dup_c2q_b30,
            "shifted_RA_chance_null": chance_null,
            "N_CatWISE_canonical": n_c_canon,
            "N_Quaia_canonical": n_q_canon,
            "N_Quaia_in_mask_matched_2arcsec": int(m_q_in.sum()),
            "N_outer_mask_boundary_losses": n_outer_mask_loss,
            "N_both_in_mask_before_dedup": int(len(matched_q_ids)),
            "N_duplicate_Q_to_same_C_in_mask": n_dup_q2c_in_mask,
            "N_unique_1to1_nearest_pairs": n_uniq,
            "N_same_pixel_1to1": int(np.sum(~diff_pix_mask)),
            "N_different_pixel_1to1": int(np.sum(diff_pix_mask)),
            "max_angular_sep_different_pixel_arcsec": max_sep_diff_pix_arcsec,
            "crossborder_Sigma_CQ_max_norm_rel_diff_pct": cb_max_rel_pct,
            "crossborder_Sigma_CQ_frobenius_rel_diff_pct": cb_frob_rel_pct,
            "smooth_overlap_Sigma_CQ_max_norm_rel_diff_pct": smooth_max_rel_pct,
            "disjoint_control_1to1_nearest_removed": n_uniq,
            "disjoint_control_1to1_nearest_remaining": n_c_canon - n_uniq,
            "disjoint_control_1to1_nearest_remaining_pct": 100.0 * (n_c_canon - n_uniq) / n_c_canon,
            "disjoint_control_allnbr_inmask_quaia_removed": n_c_allnbr_inmask_q,
            "disjoint_control_allnbr_inmask_extra_from_reverse_mult": extra_inmask_rev,
            "disjoint_control_allnbr_inmask_remaining": n_c_canon - n_c_allnbr_inmask_q,
            "disjoint_control_allnbr_full_quaia_removed": n_c_allnbr_full_q,
            "disjoint_control_allnbr_extra_from_outmask_quaia": extra_outmask_q,
            "disjoint_control_allnbr_full_remaining": n_c_canon - n_c_allnbr_full_q,
            "disjoint_control_allnbr_full_remaining_pct": 100.0 * (n_c_canon - n_c_allnbr_full_q) / n_c_canon,
        },
        "quaia_release_map_comparison": quaia_release_map_diff,
        "table2_paired_gls_and_nested_poisson_mle": {
            "all_45_optimizations_converged": all_conv_45,
            "stopping_grad_inf_tol": 1e-9,
            "max_achieved_grad_inf_across_all_45": max_grad_all45,
            "max_achieved_rel_grad_inf_across_all_45": max(
                rec["poisson_convergence"][m]["final_rel_grad_norm"]
                for rec in table2_records for m in ("H_free", "H_1", "H_0")
            ),
            "min_fitted_lambda_across_all_45": min_lam_all45,
            "configurations": table2_records,
        },
        "monopole_normalization_comparison": norm_shifts,
        "catwise_rotation_verification": {
            "S21_baseline_lb_deg": [fit_C["standalone_gls"]["l_deg"], fit_C["standalone_gls"]["b_deg"]],
            "raw_CatWISE_lb_deg": [fit_C_raw["standalone_gls"]["l_deg"], fit_C_raw["standalone_gls"]["b_deg"]],
            "two_template_lnw1cov_EBV_lb_deg": [fit_C_2t["standalone_gls"]["l_deg"], fit_C_2t["standalone_gls"]["b_deg"]],
            "three_template_R1_lb_deg": [fit_C_r1["standalone_gls"]["l_deg"], fit_C_r1["standalone_gls"]["b_deg"]],
            "angle_S21_to_2template_deg": float(ang_sep_deg(fit_C["d_raw"], fit_C_2t["d_raw"])),
            "angle_raw_to_2template_deg": float(ang_sep_deg(fit_C_raw["d_raw"], fit_C_2t["d_raw"])),
        },
        "operational_estimator_influence_comparison": {
            "fixed_norm_linear_GLS_Poisson": res_fixed,
            "fixed_norm_linear_GLS_exact_pair": res_pair,
            "sample_mean_norm_raw_GLS_IF_Poisson": res_raw_if,
            "monopole_norm_GLS_IF_Poisson": res_norm_if,
            "Poisson_MLE_expected_Fisher_IF_Poisson": res_mle_fisher_pois,
            "Poisson_MLE_observed_Hessian_IF_Poisson": res_mle_obs_pois,
            "Poisson_MLE_expected_Fisher_IF_HC0": res_mle_fisher_hc0,
            "Poisson_MLE_observed_Hessian_IF_HC0": res_mle_obs_hc0,
            "canonical_v1p0p0_HC0_23223pix": res_hc0_23223,
            "canonical_v0p1p0_Poisson_23223pix": res_v0_pois,
            "alternative_galactic_mask_HC1_23417pix": res_alt_23417,
            "relative_shifts_vs_fixed_norm_GLS": op_deltas,
            "monopole_norm_h_cancellation_identity_err": {
                "CatWISE": float(fit_C["norm_if_id_err"]),
                "Quaia_v1": float(fit_Qv1["norm_if_id_err"]),
            },
        },
        "joint_template_refits": {
            "CatWISE_2template_standalone": fit_C_2t["standalone_gls"],
            "CatWISE_3template_R1_standalone": fit_C_r1["standalone_gls"],
            "configurations": refits,
            "V_xx_1e6_range_all_six": [
                min(r["full_precision"]["V_with_overlap"][0][0] * 1e6 for r in refits.values()),
                max(r["full_precision"]["V_with_overlap"][0][0] * 1e6 for r in refits.values()),
            ],
            "V_xx_1e6_range_four_HC0": [
                min(r["full_precision"]["V_with_overlap"][0][0] * 1e6 for k, r in refits.items() if "HC0" in k),
                max(r["full_precision"]["V_with_overlap"][0][0] * 1e6 for k, r in refits.items() if "HC0" in k),
            ],
            "R2_HC0_order_dependent_decomposition": r2_decomp,
            "R2_HC0_additional_systematic_floor_grid": r2_sys_grid,
            "unrounded_zero_B95_thresholds": {
                "R2_HC0": s_zero_r2,
                "fixed_map_OD_A": s_zero_odA,
                "fixed_map_OD_B": s_zero_odB,
                "fixed_map_HC0_23223pix": s_zero_hc0,
            },
        },
        "table9_sensitivity_grid": table9_sensitivity,
        "appendix_a_extensions": {
            "A1_linear_gauge_retention": appendix_a1,
            "A2_correlated_loto": appendix_a2,
            "A3_Williams_Table2_borrowed_covariance": appendix_a3,
        },
        "template_transfer_and_jackknife_calibration": transfers,
        "quaia_dust_stars_decomposition_and_plugin_null": quaia_ds_section,
    }

    supp_bytes = (json.dumps(supplement, indent=2, allow_nan=False) + "\n").encode("utf-8")
    args.out_supplement.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_supplement, "wb") as f:
        f.write(supp_bytes)
    supp_sha256 = hashlib.sha256(supp_bytes).hexdigest()

    exec_receipt = {
        "script_filename": Path(__file__).name,
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "supplement_filename": args.out_supplement.name,
        "supplement_bytes": len(supp_bytes),
        "supplement_sha256": supp_sha256,
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "astropy_version": astropy.__version__,
        "hash_verification_enforced": not args.skip_hash_check,
        "verified_input_files_sha256": verified_hashes,
        "runtime_sec": round(time.time() - t0, 2),
    }
    rec_bytes = (json.dumps(exec_receipt, indent=2, allow_nan=False) + "\n").encode("utf-8")
    args.out_exec_receipt.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_exec_receipt, "wb") as f:
        f.write(rec_bytes)
    rec_sha256 = hashlib.sha256(rec_bytes).hexdigest()

    print(f"\nDONE in {exec_receipt['runtime_sec']}s")
    print(f"  Deterministic supplement : {args.out_supplement.name} ({len(supp_bytes):,d} bytes) | SHA-256 = {supp_sha256}")
    print(f"  Execution receipt        : {args.out_exec_receipt.name} ({len(rec_bytes):,d} bytes) | SHA-256 = {rec_sha256}")


if __name__ == "__main__":
    main()
