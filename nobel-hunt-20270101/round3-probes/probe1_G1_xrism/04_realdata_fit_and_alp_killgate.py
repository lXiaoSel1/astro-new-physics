import json
import os
import time
import numpy as np
from astropy.io import fits
from scipy.interpolate import interp1d
from scipy.optimize import minimize

t0 = time.time()
BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
DATA_DIR = os.path.join(BASE_DIR, "data")

# =========================================================================
# 1. LOAD REAL H1821+643 (ObsID 201030010, px1000) & OFFICIAL NASA GVC ARF
# =========================================================================
evt_path = os.path.join(DATA_DIR, "xa201030010rsl_p0px1000_cl.evt.gz")
arf_path = os.path.join(DATA_DIR, "rsl_pntsrc_GVC_2025.arf")
gv_path  = os.path.join(DATA_DIR, "xa_rsl_gatevalv_20190101v002.fits")

with fits.open(evt_path) as hdul:
    hdr = hdul["EVENTS"].header
    ev = hdul["EVENTS"].data
    EXPOSURE = float(hdr["EXPOSURE"])  # 283716.4 s
    pi = np.asarray(ev["PI"], dtype=np.float64)
    itype = np.asarray(ev["ITYPE"], dtype=np.int32)
    pixel = np.asarray(ev["PIXEL"], dtype=np.int32)

E_ev = pi * 0.5e-3
mask_hpmp = (pixel != 12) & np.isin(itype, [0, 1]) & (pi >= 0)
E_hpmp = E_ev[mask_hpmp]
pix_hpmp = pixel[mask_hpmp]

core4 = np.isin(pix_hpmp, [0, 17, 18, 35])
pix_cts_2_10 = {p: int(np.sum((pix_hpmp == p) & (E_hpmp >= 2.0) & (E_hpmp < 10.0))) for p in range(36) if p != 12}
sorted_pix = sorted(pix_cts_2_10.items(), key=lambda x: x[1])
outer12 = np.isin(pix_hpmp, [p for p, _ in sorted_pix[:12]])
c_core4 = int(np.sum(core4 & (E_hpmp >= 2.0) & (E_hpmp < 10.0)))
c_outer12 = int(np.sum(outer12 & (E_hpmp >= 2.0) & (E_hpmp < 10.0)))
c_full = int(np.sum((E_hpmp >= 2.0) & (E_hpmp < 10.0)))
print(f"[H1821+643 SPATIAL] Exp={EXPOSURE/1e3:.2f} ks | Full35={c_full} | Core4={c_core4} ({100*c_core4/c_full:.1f}%) | Outer12={c_outer12} (core/outer per-pix={((c_core4/4)/(c_outer12/12)):.1f}x)", flush=True)

with fits.open(arf_path) as hdul:
    ad = hdul["SPECRESP"].data
    e_arf = 0.5 * (np.asarray(ad["ENERG_LO"], dtype=np.float64) + np.asarray(ad["ENERG_HI"], dtype=np.float64))
    a_arf = np.asarray(ad["SPECRESP"], dtype=np.float64)
arf_interp = interp1d(e_arf, a_arf, bounds_error=False, fill_value=0.0)

with fits.open(gv_path) as hdul:
    gd2 = hdul[2].data
    en_gv = np.asarray(gd2["ENERGY"], dtype=np.float64)
    if np.max(en_gv) > 100:
        en_gv = en_gv / 1e3
    tr_gv = np.asarray(gd2["TRANSMISSION"], dtype=np.float64)
    if tr_gv.ndim > 1:
        tr_gv = tr_gv[:, 0]
gv_pts = {str(ep): round(float(tr_gv[np.argmin(np.abs(en_gv - ep))]), 5) for ep in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 3.5, 5.0, 7.0, 10.0]}
print("[CALDB GV HDU2 SURFACETRANSMISSION]:", gv_pts, flush=True)

# =========================================================================
# 2. REAL SPECTRAL FIT TO H1821+643 (2.0-10.0 keV) & RESIDUAL FLOOR
# =========================================================================
def tbabs_approx(E_keV, nh22=0.038):
    return np.exp(-nh22 * 2.4 * (E_keV ** (-2.6)))

def fit_h1821_spectrum(E_photons, bin_width_keV=0.05, e_lo=2.0, e_hi=10.0, use_broken_pl=False):
    edges = np.arange(e_lo, e_hi + 1e-9, bin_width_keV)
    cts, _ = np.histogram(E_photons, bins=edges)
    emid = 0.5 * (edges[:-1] + edges[1:])
    dE = edges[1:] - edges[:-1]
    A_bin = np.array([np.mean(arf_interp(np.linspace(edges[j], edges[j+1], 21))) for j in range(len(emid))])
    abs_bin = tbabs_approx(emid, 0.038)

    def model_counts(theta):
        if not use_broken_pl:
            logN, gamma, c_curv, a_nxb, f_ka, sig_ka, f_25, f_26 = theta
            flux = np.exp(logN) * ((emid / 5.0) ** (-gamma - c_curv * np.log(emid / 5.0)))
        else:
            logN, gamma, a_icm, kT_icm, a_nxb, f_ka, sig_ka, f_25, f_26 = theta
            flux = np.exp(logN) * ((emid / 5.0) ** (-gamma)) + np.exp(a_icm) * (emid ** (-1.4)) * np.exp(-emid / np.clip(kT_icm, 2.0, 20.0))
        s_ka = np.clip(sig_ka, 0.015, 0.35)
        lines = (
            np.exp(f_ka) * np.exp(-0.5 * ((emid - 4.927) / s_ka) ** 2) / (np.sqrt(2*np.pi) * s_ka)
            + np.exp(f_25) * np.exp(-0.5 * ((emid - 5.158) / 0.03) ** 2) / (np.sqrt(2*np.pi) * 0.03)
            + np.exp(f_26) * np.exp(-0.5 * ((emid - 5.366) / 0.03) ** 2) / (np.sqrt(2*np.pi) * 0.03)
        )
        src = (flux + lines) * abs_bin * A_bin * EXPOSURE * dE
        nxb = np.exp(a_nxb) * EXPOSURE * dE
        return np.maximum(src + nxb, 1e-9)

    def cstat(theta):
        mu = model_counts(theta)
        n = cts.astype(np.float64)
        return 2.0 * float(np.sum(np.where(n > 0, mu - n + n * np.log(n / mu), mu)))

    if not use_broken_pl:
        x0 = np.array([-8.0, 1.85, 0.0, -6.5, -10.0, 0.08, -11.0, -11.5])
        bounds = [(-15, 0), (1.0, 3.0), (-0.5, 0.5), (-14, -2), (-20, -4), (0.015, 0.35), (-20, -5), (-20, -5)]
    else:
        x0 = np.array([-8.1, 1.80, -7.5, 8.0, -6.5, -10.0, 0.08, -11.0, -11.5])
        bounds = [(-15, 0), (1.2, 2.6), (-18, -2), (3.0, 15.0), (-14, -2), (-20, -4), (0.015, 0.35), (-20, -5), (-20, -5)]

    res = minimize(cstat, x0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 2000, "ftol": 1e-12})
    mu_best = model_counts(res.x)
    dof = len(cts) - len(x0)
    chi2 = float(np.sum((cts - mu_best) ** 2 / mu_best))
    return {
        "edges": edges, "emid": emid, "dE": dE, "A_bin": A_bin, "abs_bin": abs_bin,
        "cts": cts, "mu": mu_best, "theta": res.x, "cstat": float(res.fun),
        "chi2": chi2, "dof": dof, "cstat_red": float(res.fun) / dof, "chi2_red": chi2 / dof,
    }

print("\n=== REAL H1821+643 SPECTRAL FITS (2.0-10.0 keV, Official NASA rsl_pntsrc_GVC_2025.arf) ===", flush=True)
fit_results = {}
for bw_mev, bw in [("50eV", 0.05), ("100eV", 0.10), ("200eV", 0.20)]:
    f_lp = fit_h1821_spectrum(E_hpmp, bin_width_keV=bw, use_broken_pl=False)
    f_pl_icm = fit_h1821_spectrum(E_hpmp, bin_width_keV=bw, use_broken_pl=True)
    f = f_pl_icm if f_pl_icm["cstat"] < f_lp["cstat"] else f_lp
    model_name = "AGN_PL+ICM_brem+Fe" if f_pl_icm["cstat"] < f_lp["cstat"] else "LogParabola+Fe"
    emid, cts, mu = f["emid"], f["cts"], f["mu"]
    frac = (cts - mu) / mu
    pois = 1.0 / np.sqrt(mu)

    band_stats = {}
    for bname, elo, ehi in [("2.0-2.2", 2.0, 2.2), ("2.2-3.5_AuM", 2.2, 3.5), ("3.5-5.0", 3.5, 5.0), ("5.0-10.0", 5.0, 10.0), ("3.5-10.0_clean", 3.5, 10.0), ("2.0-10.0_all", 2.0, 10.0)]:
        m = (emid >= elo) & (emid < ehi)
        if np.sum(m) == 0:
            continue
        rms_obs = float(np.sqrt(np.mean(frac[m] ** 2)))
        rms_pois = float(np.sqrt(np.mean(pois[m] ** 2)))
        chi2_b = float(np.sum((cts[m] - mu[m]) ** 2 / mu[m]))
        nb = int(np.sum(m))
        sig_sys = float(np.sqrt(max(0.0, rms_obs ** 2 - rms_pois ** 2)))
        def neg_ll_sys(s):
            var = mu[m] + (s * mu[m]) ** 2
            return 0.5 * float(np.sum(np.log(var) + (cts[m] - mu[m]) ** 2 / var))
        opt_s = minimize(lambda x: neg_ll_sys(x[0]), [0.01], bounds=[(0.0, 0.5)], method="L-BFGS-B")
        sig_sys_mle = float(opt_s.x[0])
        band_stats[bname] = {
            "n_bins": nb, "chi2": round(chi2_b, 2), "chi2_per_bin": round(chi2_b / nb, 3),
            "rms_obs_pct": round(100 * rms_obs, 3), "rms_pois_pct": round(100 * rms_pois, 3),
            "excess_sys_rms_pct": round(100 * sig_sys, 3), "excess_sys_mle_pct": round(100 * sig_sys_mle, 3),
            "max_abs_resid_pct": round(100 * float(np.max(np.abs(frac[m]))), 2),
            "mean_resid_pct": round(100 * float(np.mean(frac[m])), 3),
        }
    fit_results[bw_mev] = {
        "best_model": model_name, "cstat": round(f["cstat"], 2), "dof": f["dof"],
        "cstat_red": round(f["cstat_red"], 4), "chi2": round(f["chi2"], 2), "chi2_red": round(f["chi2_red"], 4),
        "logparabola_cstat": round(f_lp["cstat"], 2), "pl_icm_cstat": round(f_pl_icm["cstat"], 2),
        "bands": band_stats,
    }
    print(f"  [Bin={bw_mev}] Best={model_name} | C-stat/dof={f['cstat']:.1f}/{f['dof']} ({f['cstat_red']:.3f}) | chi2/dof={f['chi2']:.1f}/{f['dof']} ({f['chi2_red']:.3f})", flush=True)
    for bn, bs in band_stats.items():
        print(f"    {bn:15s}: n={bs['n_bins']:3d} | chi2/n={bs['chi2_per_bin']:.3f} | RMS={bs['rms_obs_pct']:5.2f}% vs Pois={bs['rms_pois_pct']:5.2f}% | sys_MLE={bs['excess_sys_mle_pct']:5.2f}% | max|r|={bs['max_abs_resid_pct']:5.2f}% | mean={bs['mean_resid_pct']:+5.2f}%", flush=True)

f100 = fit_h1821_spectrum(E_hpmp, bin_width_keV=0.10, use_broken_pl=True)
print("\n[BIN-BY-BIN REAL RESIDUALS ACROSS Au M-EDGE (2.0-3.8 keV, 100 eV bins)]:", flush=True)
au_bins = []
for e, c, m in zip(f100["emid"], f100["cts"], f100["mu"]):
    if 2.0 <= e <= 3.8:
        r_pct = 100.0 * (c - m) / m
        z_sig = (c - m) / np.sqrt(m)
        au_bins.append({"E_keV": round(float(e), 2), "cts": int(c), "model": round(float(m), 1), "resid_pct": round(float(r_pct), 2), "z_sigma": round(float(z_sig), 2)})
        print(f"  E={e:4.2f} keV | cts={int(c):5d} | mod={m:7.1f} | resid={r_pct:+6.2f}% ({z_sig:+5.2f} sigma)", flush=True)

f100_core4 = fit_h1821_spectrum(E_hpmp[core4], bin_width_keV=0.10, use_broken_pl=True)
em_c, ct_c, mu_c = f100_core4["emid"], f100_core4["cts"], f100_core4["mu"]
m_au_c, m_hi_c = (em_c >= 2.2) & (em_c < 3.5), (em_c >= 3.5) & (em_c < 10.0)
print(f"\n[CORE-4 PIXELS ONLY (100 eV)] C-stat/dof={f100_core4['cstat']:.1f}/{f100_core4['dof']} ({f100_core4['cstat_red']:.3f}) | AuM chi2/n={np.sum((ct_c[m_au_c]-mu_c[m_au_c])**2/mu_c[m_au_c])/np.sum(m_au_c):.3f} | 3.5-10 chi2/n={np.sum((ct_c[m_hi_c]-mu_c[m_hi_c])**2/mu_c[m_hi_c])/np.sum(m_hi_c):.3f}", flush=True)

# =========================================================================
# 3. VECTORIZED EXACT 3-STATE PHOTON-ALP PROPAGATOR (N_real=300 SIMULTANEOUS!)
# =========================================================================
def generate_cluster_domains_vectorized(rng, N_real=300, cluster="H1821+643", B0_uG=7.5):
    """
    Generate N_real independent cluster B-field realizations padded to common N_dom (with L=0 padding).
    Exact Sisk-Reynes+ (2021) H1821+643 & Reynolds+ (2020) Perseus domain distributions:
    P(L) ~ L^-1.2 on [3.5, 10.0] kpc, r_max = 500 kpc, B(r) = B0 * (n_e(r)/n_e0)^0.5.
    """
    L_min, L_max, r_max = 3.5, 10.0, 500.0
    if cluster == "H1821+643":
        def ne_func(r):
            return 0.035 * (1.0 + (r / 18.0) ** 2) ** (-1.0) + 0.005 * (1.0 + (r / 120.0) ** 2) ** (-0.75)
        ne0 = ne_func(0.0)
        eta = 0.5
    elif cluster == "Perseus":
        def ne_func(r):
            return 0.039 * (1.0 + (r / 80.0) ** 2) ** (-1.8) + 0.00405 * (1.0 + (r / 280.0) ** 2) ** (-0.87)
        ne0 = ne_func(0.0)
        eta = 0.5
    else:
        raise ValueError(cluster)

    a1 = -0.2
    c0, c1 = L_min ** a1, L_max ** a1
    # Max possible domains = ceil(500 / 3.5) = 143
    max_dom = 145
    ne_arr  = np.zeros((N_real, max_dom), dtype=np.float64)
    B_arr   = np.zeros((N_real, max_dom), dtype=np.float64)
    L_arr   = np.zeros((N_real, max_dom), dtype=np.float64)
    phi_arr = np.zeros((N_real, max_dom), dtype=np.float64)
    max_used = 0
    for ir in range(N_real):
        r = 0.0
        k = 0
        while r < r_max and k < max_dom:
            L = (c0 + rng.random() * (c1 - c0)) ** (1.0 / a1)
            if r + L > r_max:
                L = r_max - r
            rmid = r + 0.5 * L
            ne = ne_func(rmid)
            B_tot = B0_uG * ((ne / ne0) ** eta)
            cos_th = 2.0 * rng.random() - 1.0
            B_perp = B_tot * np.sqrt(max(0.0, 1.0 - cos_th * cos_th))
            ne_arr[ir, k] = ne
            B_arr[ir, k] = B_perp
            L_arr[ir, k] = L
            phi_arr[ir, k] = 2.0 * np.pi * rng.random()
            r += L
            k += 1
        if k > max_used:
            max_used = k
    return ne_arr[:, :max_used], B_arr[:, :max_used], L_arr[:, :max_used], phi_arr[:, :max_used]

def exact_alp_survival_vec(E_rest_keV, g12, ma_12, ne_arr, B_arr, L_arr, phi_arr):
    """
    Exact unitary 3x3 transfer-matrix propagator vectorized over (N_real, N_E)!
    Returns P_gg of shape (N_real, N_E).
    """
    N_real, N_dom = ne_arr.shape
    N_E = len(E_rest_keV)
    inv_E = (1.0 / E_rest_keV)[None, :]  # (1, N_E)
    Delta_a = -0.07819 * (ma_12 ** 2) * inv_E  # (1, N_E)

    # Track U entries directly as (N_real, N_E) arrays -> pure C-level BLAS/NumPy speed!
    u00 = np.ones((N_real, N_E), dtype=np.complex128)
    u01 = np.zeros((N_real, N_E), dtype=np.complex128)
    u02 = np.zeros((N_real, N_E), dtype=np.complex128)
    u10 = np.zeros((N_real, N_E), dtype=np.complex128)
    u11 = np.ones((N_real, N_E), dtype=np.complex128)
    u12 = np.zeros((N_real, N_E), dtype=np.complex128)
    u20 = np.zeros((N_real, N_E), dtype=np.complex128)
    u21 = np.zeros((N_real, N_E), dtype=np.complex128)
    u22 = np.ones((N_real, N_E), dtype=np.complex128)

    for k in range(N_dom):
        L = L_arr[:, k:k+1]
        if not np.any(L > 0):
            continue
        ne = ne_arr[:, k:k+1]
        B  = B_arr[:, k:k+1]
        phi = phi_arr[:, k:k+1]

        Delta_pl = -0.1078 * (ne / 1e-3) * inv_E
        Delta_ag = 1.527e-3 * g12 * B
        avg = 0.5 * (Delta_pl + Delta_a)
        diff = 0.5 * (Delta_pl - Delta_a)
        w = np.sqrt(diff * diff + Delta_ag * Delta_ag)
        wL = w * L
        phase_avg = np.exp(1j * avg * L)
        cw = np.cos(wL)
        sw = np.where(w > 0, np.sin(wL) / np.where(w > 0, w, 1.0), L)

        t_pp = phase_avg * (cw + 1j * diff * sw)
        t_pa = phase_avg * (1j * Delta_ag * sw)
        t_aa = phase_avg * (cw - 1j * diff * sw)
        t_oo = np.exp(1j * Delta_pl * L)

        c = np.cos(phi)
        s = np.sin(phi)
        c2, s2, cs = c * c, s * s, c * s
        T00 = c2 * t_pp + s2 * t_oo
        T01 = cs * (t_pp - t_oo)
        T11 = s2 * t_pp + c2 * t_oo
        T02 = c * t_pa
        T12 = s * t_pa

        nu00 = T00 * u00 + T01 * u10 + T02 * u20
        nu01 = T00 * u01 + T01 * u11 + T02 * u21
        nu02 = T00 * u02 + T01 * u12 + T02 * u22

        nu10 = T01 * u00 + T11 * u10 + T12 * u20
        nu11 = T01 * u01 + T11 * u11 + T12 * u21
        nu12 = T01 * u02 + T11 * u12 + T12 * u22

        nu20 = T02 * u00 + T12 * u10 + t_aa * u20
        nu21 = T02 * u01 + T12 * u11 + t_aa * u21
        nu22 = T02 * u02 + T12 * u12 + t_aa * u22

        u00, u01, u02 = nu00, nu01, nu02
        u10, u11, u12 = nu10, nu11, nu12
        u20, u21, u22 = nu20, nu21, nu22

    P_gg = 1.0 - 0.5 * (np.abs(u20) ** 2 + np.abs(u21) ** 2)
    return np.clip(P_gg, 0.0, 1.0)

def profile_dchi2_vec(P_mat, em, mu, sig_sys_vec, band_mask, n_poly=3):
    """
    Vectorized exact profile Delta chi^2 over N_real survival curves P_mat (N_real, N_E)!
    Projects out (n_poly+1) smooth ln(E) continuum modes + 3 Fe-K lines in weighted least squares.
    Returns dchi2 array of shape (N_real,).
    """
    m = band_mask
    e = em[m]
    w = 1.0 / ((1.0 / mu[m]) + (sig_sys_vec[m] ** 2))
    x = np.log(e / 5.0)
    cols = [x ** k for k in range(n_poly + 1)]
    for ec, sig in [(4.927, 0.08), (5.158, 0.03), (5.366, 0.03)]:
        if ec >= e[0] and ec <= e[-1]:
            cols.append(np.exp(-0.5 * ((e - ec) / sig) ** 2))
    X = np.column_stack(cols)  # (N_m, p)
    # Precompute weighted projection matrix: P_proj = X (X^T W X)^-1 X^T W
    XtW = X.T * w
    H_inv = np.linalg.pinv(XtW @ X)
    Y = P_mat[:, m] - 1.0  # (N_real, N_m)
    beta = (Y @ XtW.T) @ H_inv.T  # (N_real, p)
    resid = Y - beta @ X.T
    return np.sum(resid * resid * w[None, :], axis=1)

def summarize_curve(g_grid, eff_arr, med_arr):
    def cross(arr, thr):
        arr = np.asarray(arr)
        if np.max(arr) < thr:
            return f">{g_grid[-1]:.2f}"
        if arr[0] >= thr:
            return f"<{g_grid[0]:.2f}"
        idx = int(np.argmax(arr >= thr))
        g0, g1 = g_grid[idx - 1], g_grid[idx]
        y0, y1 = arr[idx - 1], arr[idx]
        return round(float(g0 + (g1 - g0) * (thr - y0) / max(y1 - y0, 1e-12)), 3)
    return {
        "g95_B_marginalized_1e-12": cross(eff_arr, 3.84),
        "g95_median_real_1e-12": cross(med_arr, 3.84),
        "eff_dchi2_at_0.63": round(float(np.interp(0.63, g_grid, eff_arr)), 3),
        "med_dchi2_at_0.63": round(float(np.interp(0.63, g_grid, med_arr)), 3),
    }

def lme_eff_dchi2(dcs):
    min_dc = np.min(dcs)
    lme = -0.5 * min_dc + np.log(np.mean(np.exp(-0.5 * (dcs - min_dc))))
    return float(-2.0 * lme), float(np.median(dcs))

# =========================================================================
# 4. RUN ALL BENCHMARKS + KILL-GATE CONFIGS (N_real = 300!)
# =========================================================================
Z_H1821 = 0.299
f50 = fit_h1821_spectrum(E_hpmp, bin_width_keV=0.05, use_broken_pl=True)
em50, cts50, mu50 = f50["emid"], f50["cts"], f50["mu"]

sys_aum_100 = fit_results["100eV"]["bands"]["2.2-3.5_AuM"]["excess_sys_mle_pct"] / 100.0
sys_hi_100  = fit_results["100eV"]["bands"]["3.5-10.0_clean"]["excess_sys_mle_pct"] / 100.0
sys_aum_200 = fit_results["200eV"]["bands"]["2.2-3.5_AuM"]["excess_sys_mle_pct"] / 100.0
sys_hi_200  = fit_results["200eV"]["bands"]["3.5-10.0_clean"]["excess_sys_mle_pct"] / 100.0
SYS_AUM = max(sys_aum_100, sys_aum_200, 0.005)
SYS_HI  = max(sys_hi_100, sys_hi_200)
print(f"\n[MEASURED EMPIRICAL SYSTEMATIC FLOORS] 100eV: AuM={100*sys_aum_100:.2f}%, Clean={100*sys_hi_100:.2f}% | 200eV: AuM={100*sys_aum_200:.2f}%, Clean={100*sys_hi_200:.2f}% -> Used AuM={100*SYS_AUM:.2f}%, Clean={100*SYS_HI:.2f}%", flush=True)

N_REAL = 300
g_grid = np.array([0.2, 0.3, 0.4, 0.5, 0.63, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0])
ma_list = [0.1, 1.0, 3.0, 10.0]  # 1e-13, 1e-12, 3e-12, 1e-11 eV

rng = np.random.default_rng(20270101)
doms_h1821_75 = generate_cluster_domains_vectorized(rng, N_REAL, "H1821+643", B0_uG=7.5)
doms_h1821_50 = generate_cluster_domains_vectorized(rng, N_REAL, "H1821+643", B0_uG=5.0)
doms_h1821_10 = generate_cluster_domains_vectorized(rng, N_REAL, "H1821+643", B0_uG=10.0)
doms_pers_10  = generate_cluster_domains_vectorized(rng, N_REAL, "Perseus",   B0_uG=10.0)
doms_pers_25  = generate_cluster_domains_vectorized(rng, N_REAL, "Perseus",   B0_uG=25.0)  # Taylor+ 2006 RM upper range!

# Sanity Check 0: Wiggle RMS in 0.6-2.2 vs 2.2-3.5 vs 3.5-10 keV for H1821+643 B0=7.5 uG!
E_obs_scan = np.linspace(0.6, 10.0, 471)
print("\n[PHYSICS DIAGNOSTIC: H1821+643 (B0=7.5 uG, z=0.299) MEDIAN ALP WIGGLE RMS AFTER QUAD-CONTINUUM FIT]:", flush=True)
wiggle_diag = {}
for g_t in [0.4, 0.63, 1.0, 1.5, 2.0]:
    P_sc = exact_alp_survival_vec(E_obs_scan * (1.0 + Z_H1821), g_t, 0.1, *doms_h1821_75)
    row_w = {}
    for bnm, elo, ehi in [("0.6-2.2_ChandraSoft", 0.6, 2.2), ("2.2-3.5_XRISM_AuM", 2.2, 3.5), ("3.5-10.0_XRISM_Clean", 3.5, 10.0)]:
        m = (E_obs_scan >= elo) & (E_obs_scan <= ehi)
        x = np.log(E_obs_scan[m] / np.sqrt(elo * ehi))
        X = np.column_stack([np.ones_like(x), x, x*x])
        H = X @ np.linalg.pinv(X)
        Y = P_sc[:, m] - 1.0
        res = Y - Y @ H.T
        rms = np.sqrt(np.mean(res * res, axis=1))
        row_w[bnm] = round(100 * float(np.median(rms)), 3)
    m_hi = (E_obs_scan >= 3.5) & (E_obs_scan <= 10.0)
    row_w["mean_dip_3.5_10_pct"] = round(100 * float(np.median(1.0 - np.mean(P_sc[:, m_hi], axis=1))), 3)
    wiggle_diag[f"g_{g_t}e-12"] = row_w
    print(f"  g={g_t:4.2f}e-12 | [0.6-2.2 keV]={row_w['0.6-2.2_ChandraSoft']:5.2f}% | [2.2-3.5 keV]={row_w['2.2-3.5_XRISM_AuM']:5.2f}% | [3.5-10 keV]={row_w['3.5-10.0_XRISM_Clean']:5.2f}% (mean dip={row_w['mean_dip_3.5_10_pct']:5.2f}%)", flush=True)

# Pre-compute P_gg caches on em50 for H1821+643 (B=7.5, 5, 10) and Perseus (B=10, 25) + Chandra LETG benchmark!
print(f"\n[COMPUTING EXACT 3x3 TRANSFER-MATRIX GRIDS FOR N_REAL={N_REAL}...] (t={time.time()-t0:.1f}s)", flush=True)
e_rest_h1821 = em50 * (1.0 + Z_H1821)
e_rest_pers  = em50 * (1.0 + 0.0176)

# Chandra LETG benchmark (0.5-7 keV, 470 ks, 45k cts matching Sisk-Reynes+ 2021)
em_ch = np.arange(0.525, 7.0, 0.05)
mu_ch = 1100.0 * (em_ch / 1.0) ** (-1.8) * np.exp(-0.35 / em_ch)
mu_ch *= 45000.0 / np.sum(mu_ch)
e_rest_ch = em_ch * (1.0 + Z_H1821)

cache_h75, cache_h50, cache_h10 = {}, {}, {}
cache_p10, cache_p25, cache_ch  = {}, {}, {}
for ma12 in ma_list:
    for g12 in g_grid:
        cache_h75[(ma12, g12)] = exact_alp_survival_vec(e_rest_h1821, g12, ma12, *doms_h1821_75)
        cache_p10[(ma12, g12)] = exact_alp_survival_vec(e_rest_pers,  g12, ma12, *doms_pers_10)
        if ma12 in [0.1, 1.0]:
            cache_h50[(ma12, g12)] = exact_alp_survival_vec(e_rest_h1821, g12, ma12, *doms_h1821_50)
            cache_h10[(ma12, g12)] = exact_alp_survival_vec(e_rest_h1821, g12, ma12, *doms_h1821_10)
            cache_p25[(ma12, g12)] = exact_alp_survival_vec(e_rest_pers,  g12, ma12, *doms_pers_25)
            cache_ch[(ma12, g12)]  = exact_alp_survival_vec(e_rest_ch,    g12, ma12, *doms_h1821_75)
print(f"[GRIDS COMPLETE in {time.time()-t0:.1f}s! Evaluating ALL Kill-Gate configs...]", flush=True)

# Load real Perseus CAL2 spectrum scaled to 300 ks core exposure (and 1.31 Ms total Perseus)
with fits.open(os.path.join(DATA_DIR, "xa000155000rsl_p0px1000_src.pi.gz")) as hp:
    p_exp = float(hp["SPECTRUM"].header["EXPOSURE"])
    p_ch = np.asarray(hp["SPECTRUM"].data["CHANNEL"], dtype=np.float64) * 0.5e-3
    p_cts = np.asarray(hp["SPECTRUM"].data["COUNTS"], dtype=np.float64)
p_50, _ = np.histogram(p_ch, bins=f50["edges"], weights=p_cts)
mu_pers_300ks = np.maximum(p_50 * (300e3 / p_exp), 10.0)

sig_zero  = np.zeros_like(em50)
sig_meas  = np.where((em50 >= 2.2) & (em50 < 3.5), SYS_AUM, SYS_HI)
sig_3pct  = np.where((em50 >= 2.2) & (em50 < 3.5), 0.03, 0.005)
mask_full = (em50 >= 2.0) & (em50 < 10.0)
mask_hi   = (em50 >= 3.5) & (em50 < 10.0)

def eval_cached(cache, em, mu, sig, mask, ma_sub, n_poly=3, f_agn=1.0):
    res = {}
    raw_eff = {}
    raw_med = {}
    for ma12 in ma_sub:
        effs, meds = [], []
        for g12 in g_grid:
            P = cache[(ma12, g12)]
            P_obs = 1.0 - f_agn * (1.0 - P) if f_agn < 1.0 else P
            dcs = profile_dchi2_vec(P_obs, em, mu, sig, mask, n_poly=n_poly)
            ef, md = lme_eff_dchi2(dcs)
            effs.append(ef)
            meds.append(md)
        res[f"ma_{ma12}e-12eV"] = summarize_curve(g_grid, effs, meds)
        raw_eff[ma12] = np.array(effs)
        raw_med[ma12] = np.array(meds)
    return res, raw_eff, raw_med

kg = {}
kg["0_Chandra_LETG_SanityCheck_B7.5"], _, _ = eval_cached(cache_ch, em_ch, mu_ch, np.zeros_like(em_ch), (em_ch >= 0.5) & (em_ch < 7.0), [0.1, 1.0], n_poly=3)
kg["A1_H1821_Full2_10_ZeroSys_nPoly3_B7.5"], ef_A1, md_A1 = eval_cached(cache_h75, em50, mu50, sig_zero, mask_full, ma_list, n_poly=3)
kg["A2_H1821_Full2_10_ZeroSys_NuSTAR_nPoly1_B7.5"], ef_A2, md_A2 = eval_cached(cache_h75, em50, mu50, sig_zero, mask_full, ma_list, n_poly=1)
kg["B1_H1821_Full2_10_MeasSys_nPoly3_B7.5"], ef_B1, md_B1 = eval_cached(cache_h75, em50, mu50, sig_meas, mask_full, ma_list, n_poly=3)
kg["B2_H1821_Full2_10_MeasSys_NuSTAR_nPoly1_B7.5"], ef_B2, md_B2 = eval_cached(cache_h75, em50, mu50, sig_meas, mask_full, ma_list, n_poly=1)
kg["B3_H1821_Full2_10_Stress3pctAuM_nPoly3_B7.5"], _, _ = eval_cached(cache_h75, em50, mu50, sig_3pct, mask_full, [0.1, 1.0], n_poly=3)
kg["C1_H1821_Masked3.5_10_MeasSys_nPoly3_B7.5"], ef_C1, md_C1 = eval_cached(cache_h75, em50, mu50, sig_meas, mask_hi, ma_list, n_poly=3)
kg["C2_H1821_Masked3.5_10_MeasSys_NuSTAR_nPoly1_B7.5"], ef_C2, md_C2 = eval_cached(cache_h75, em50, mu50, sig_meas, mask_hi, ma_list, n_poly=1)
kg["F1_H1821_B5uG_MeasSys_nPoly3"], _, _ = eval_cached(cache_h50, em50, mu50, sig_meas, mask_full, [0.1, 1.0], n_poly=3)
kg["F2_H1821_B10uG_MeasSys_nPoly3"], _, _ = eval_cached(cache_h10, em50, mu50, sig_meas, mask_full, [0.1, 1.0], n_poly=3)

# Perseus NGC 1275 (300 ks core): test BOTH realistic f_AGN=0.20 (B0=10 uG) AND optimistic f_AGN=0.35 (B0=25 uG, Taylor+2006 RM)!
kg["D1_Perseus_300ks_fAGN20pct_B10_Full2_10_MeasSys"], ef_P1, md_P1 = eval_cached(cache_p10, em50, mu_pers_300ks, sig_meas, mask_full, ma_list, n_poly=3, f_agn=0.20)
kg["D2_Perseus_300ks_fAGN20pct_B10_NuSTAR_nPoly1"], ef_P2, md_P2 = eval_cached(cache_p10, em50, mu_pers_300ks, sig_meas, mask_full, ma_list, n_poly=1, f_agn=0.20)
kg["D3_Perseus_300ks_fAGN25pct_B10_Masked3.5_10_NuSTAR"], ef_P3, md_P3 = eval_cached(cache_p10, em50, mu_pers_300ks, sig_meas, mask_hi, ma_list, n_poly=1, f_agn=0.25)
kg["D4_Perseus_300ks_fAGN30pct_B25_Full2_10_MeasSys"], ef_P4, md_P4 = eval_cached(cache_p25, em50, mu_pers_300ks, sig_meas, mask_full, [0.1, 1.0], n_poly=3, f_agn=0.30)

# Hydra A (125 ks central, ~0.35x H1821 flux, f_AGN=0.15) & M87 (122 ks core, ~0.8x H1821 flux, f_AGN=0.15)
_, ef_Hyd, md_Hyd = eval_cached(cache_p10, em50, mu50 * 0.35, sig_meas, mask_full, ma_list, n_poly=3, f_agn=0.15)
_, ef_M87, md_M87 = eval_cached(cache_p10, em50, mu50 * 0.80, sig_meas, mask_full, ma_list, n_poly=3, f_agn=0.15)
_, ef_Hyd_nu, md_Hyd_nu = eval_cached(cache_p10, em50, mu50 * 0.35, sig_meas, mask_full, ma_list, n_poly=1, f_agn=0.15)
_, ef_M87_nu, md_M87_nu = eval_cached(cache_p10, em50, mu50 * 0.80, sig_meas, mask_full, ma_list, n_poly=1, f_agn=0.15)
_, ef_Hyd_hi, md_Hyd_hi = eval_cached(cache_p10, em50, mu50 * 0.35, sig_meas, mask_hi, ma_list, n_poly=1, f_agn=0.15)
_, ef_M87_hi, md_M87_hi = eval_cached(cache_p10, em50, mu50 * 0.80, sig_meas, mask_hi, ma_list, n_poly=1, f_agn=0.15)

# Joint Multi-Cluster Independent B-field Sums (exact product of marginalized likelihoods -> sum of effective dchi2!)
kg["E1_Joint4Cluster_Realistic_Full2_10_MeasSys_nPoly3"] = {
    f"ma_{m}e-12eV": summarize_curve(g_grid, ef_B1[m] + ef_P1[m] + ef_Hyd[m] + ef_M87[m], md_B1[m] + md_P1[m] + md_Hyd[m] + md_M87[m])
    for m in ma_list
}
kg["E2_Joint4Cluster_Realistic_Full2_10_MeasSys_NuSTAR_nPoly1"] = {
    f"ma_{m}e-12eV": summarize_curve(g_grid, ef_B2[m] + ef_P2[m] + ef_Hyd_nu[m] + ef_M87_nu[m], md_B2[m] + md_P2[m] + md_Hyd_nu[m] + md_M87_nu[m])
    for m in ma_list
}
kg["E3_Joint4Cluster_Masked3.5_10_NuSTAR_nPoly1"] = {
    f"ma_{m}e-12eV": summarize_curve(g_grid, ef_C2[m] + ef_P3[m] + ef_Hyd_hi[m] + ef_M87_hi[m], md_C2[m] + md_P3[m] + md_Hyd_hi[m] + md_M87_hi[m])
    for m in ma_list
}
kg["E4_Joint_H1821_B7.5_plus_Perseus_B25_fAGN30pct_Full2_10"] = {
    f"ma_{m}e-12eV": summarize_curve(g_grid, ef_B1[m] + ef_P4[m], md_B1[m] + md_P4[m])
    for m in [0.1, 1.0]
}

# Print summary table cleanly!
print("\n================ EXACT KILL-GATE RESULTS (g_95 in units of 10^-12 GeV^-1; Chandra HETG = 0.63) ================", flush=True)
for cname, cdict in kg.items():
    r01 = cdict.get("ma_0.1e-12eV", {})
    r10 = cdict.get("ma_1.0e-12eV", {})
    print(f"  {cname:55s} | m=1e-13: B-marg={str(r01.get('g95_B_marginalized_1e-12')):6s} (med={str(r01.get('g95_median_real_1e-12')):6s}) | m=1e-12: B-marg={str(r10.get('g95_B_marginalized_1e-12')):6s}", flush=True)

# =========================================================================
# 5. DIRECT ACTUAL REAL-DATA ALP EXCLUSION ON REAL H1821+643 RESIDUALS!
# =========================================================================
def real_data_limit(bmask, sig_vec, n_poly=3):
    m = bmask
    e = em50[m]
    y_data = (cts50[m] - mu50[m]) / mu50[m]
    w = 1.0 / ((1.0 / mu50[m]) + (sig_vec[m] ** 2))
    x = np.log(e / 5.0)
    cols = [x ** k for k in range(n_poly + 1)]
    for ec, sig in [(4.927, 0.08), (5.158, 0.03), (5.366, 0.03)]:
        if ec >= e[0] and ec <= e[-1]:
            cols.append(np.exp(-0.5 * ((e - ec) / sig) ** 2))
    X = np.column_stack(cols)
    XtW = X.T * w
    H_inv = np.linalg.pinv(XtW @ X)
    beta0 = (y_data @ XtW.T) @ H_inv.T
    chi2_0 = float(np.sum(w * (y_data - beta0 @ X.T) ** 2))
    out_r = {}
    for ma12 in [0.1, 1.0]:
        effs, meds = [], []
        for g12 in g_grid:
            P = cache_h75[(ma12, g12)]
            Y_res = y_data[None, :] - (P[:, m] - 1.0)
            beta = (Y_res @ XtW.T) @ H_inv.T
            resid = Y_res - beta @ X.T
            chi2_g = np.sum(resid * resid * w[None, :], axis=1)
            dcs = chi2_g - chi2_0
            ef, md = lme_eff_dchi2(dcs)
            effs.append(ef)
            meds.append(md)
        out_r[f"ma_{ma12}e-12eV"] = {**summarize_curve(g_grid, effs, meds), "chi2_0": round(chi2_0, 2), "min_eff_dchi2": round(float(np.min(effs)), 3)}
    return out_r

real_lim = {
    "H1821_RealData_2_10_MeasSys_nPoly3_B7.5": real_data_limit(mask_full, sig_meas, n_poly=3),
    "H1821_RealData_2_10_MeasSys_NuSTAR_nPoly1_B7.5": real_data_limit(mask_full, sig_meas, n_poly=1),
    "H1821_RealData_3.5_10_MeasSys_nPoly3_B7.5": real_data_limit(mask_hi, sig_meas, n_poly=3),
}
print("\n=== DIRECT REAL-DATA ALP EXCLUSION ON ACTUAL H1821+643 PHOTONS (B0=7.5 uG) ===", flush=True)
for k, v in real_lim.items():
    print(f"  {k}: {v}", flush=True)

final_out = {
    "elapsed_s": round(time.time() - t0, 2),
    "n_realizations": N_REAL,
    "exposure_ks": round(EXPOSURE / 1e3, 3),
    "spatial_counts": {"full35": c_full, "core4": c_core4, "outer12": c_outer12},
    "caldb_gv_hdu2": gv_pts,
    "spectral_fits": fit_results,
    "au_m_edge_100eV_bins": au_bins,
    "measured_sys_floors_pct": {"AuM_2.2_3.5": round(100*SYS_AUM, 3), "Clean_3.5_10": round(100*SYS_HI, 3)},
    "wiggle_physics_diagnostic": wiggle_diag,
    "killgate_simulations": kg,
    "direct_real_data_h1821_limit": real_lim,
}

with open(os.path.join(BASE_DIR, "alp_killgate_analysis.json"), "w", encoding="utf-8") as f:
    json.dump(final_out, f, indent=2)
print(f"\n[DONE in {time.time()-t0:.2f}s] Saved alp_killgate_analysis.json", flush=True)
