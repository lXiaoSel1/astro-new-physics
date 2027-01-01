import datetime
import hashlib
import json
import os
import numpy as np
from astropy.io import fits
from scipy.interpolate import interp1d
from scipy.optimize import minimize

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
DATA_DIR = os.path.join(BASE_DIR, "data")

with open(os.path.join(BASE_DIR, "download_receipts.json"), "r", encoding="utf-8") as f:
    dl = json.load(f)
with open(os.path.join(BASE_DIR, "fits_counts_summary.json"), "r", encoding="utf-8") as f:
    fc = json.load(f)
with open(os.path.join(BASE_DIR, "au_edges_and_perseus_check.json"), "r", encoding="utf-8") as f:
    au = json.load(f)
with open(os.path.join(BASE_DIR, "definitive_killgate_results.json"), "r", encoding="utf-8") as f:
    kg_res = json.load(f)

# 1. Exact HDU 2 gate-valve transmission from official NASA CALDB xa_rsl_gatevalv_20190101v002.fits
gv_path = os.path.join(DATA_DIR, "xa_rsl_gatevalv_20190101v002.fits")
with fits.open(gv_path) as hdul:
    gv_hdu2_name = hdul[2].name
    gv_data = hdul[2].data
    gv_e = np.asarray(gv_data["ENERGY"], dtype=np.float64)
    if np.max(gv_e) > 500.0:
        gv_e = gv_e / 1000.0  # eV -> keV
    gv_t = np.asarray(gv_data["TRANSMISSION"], dtype=np.float64)
gv_interp = interp1d(gv_e, gv_t, bounds_error=False, fill_value=(0.0, float(gv_t[-1])))
gv_table = {f"{e:.1f}": round(float(gv_interp(e)), 5) for e in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 3.5, 5.0, 7.0, 10.0]}

# 2. Exact spatial profile & worst 2.2-3.5 keV residual bins in H1821+643 (px1000, Hp+Mp)
evt_path = os.path.join(DATA_DIR, "xa201030010rsl_p0px1000_cl.evt.gz")
arf_path = os.path.join(DATA_DIR, "rsl_pntsrc_GVC_2025.arf")
with fits.open(evt_path) as hdul:
    EXPOSURE = float(hdul["EVENTS"].header["EXPOSURE"])
    ev = hdul["EVENTS"].data
    pi = np.asarray(ev["PI"], dtype=np.float64)
    itype = np.asarray(ev["ITYPE"], dtype=np.int32)
    pixel = np.asarray(ev["PIXEL"], dtype=np.int32)

E_ev = pi * 0.5e-3
mask_hpmp = (pixel != 12) & np.isin(itype, [0, 1]) & (pi >= 0)
E_hpmp = E_ev[mask_hpmp]
pix_hpmp = pixel[mask_hpmp]
m_2_10 = (E_hpmp >= 2.0) & (E_hpmp < 10.0)
core4_ids = [0, 17, 18, 35]
core12_ids = [0, 17, 18, 35, 10, 2, 25, 33, 7, 15, 19, 34]
# Outer 12 pixels by lowest count in 2-10 keV (excluding pix 12)
pix_counts = {}
for p in range(36):
    if p == 12:
        continue
    pix_counts[p] = int(np.sum((pix_hpmp == p) & m_2_10))
sorted_pix = sorted(pix_counts.items(), key=lambda kv: kv[1], reverse=True)
n_core4 = sum(pix_counts[p] for p in core4_ids)
n_core12 = sum(pix_counts[p] for p in core12_ids)
n_outer12 = sum(c for _, c in sorted_pix[-12:])
n_full35 = int(np.sum(m_2_10))
core4_to_outer12_per_pix = round((n_core4 / 4.0) / (n_outer12 / 12.0), 2)

# Re-run exact 100 eV fit to extract top outlier bins in 2.2-3.5 keV for Full35 and Core4
with fits.open(arf_path) as hdul:
    ad = hdul["SPECRESP"].data
    e_arf = 0.5 * (np.asarray(ad["ENERG_LO"], dtype=np.float64) + np.asarray(ad["ENERG_HI"], dtype=np.float64))
    a_arf = np.asarray(ad["SPECRESP"], dtype=np.float64)
arf_interp = interp1d(e_arf, a_arf, bounds_error=False, fill_value=0.0)

def tbabs_approx(E_keV, nh22=0.038):
    return np.exp(-nh22 * 2.4 * (E_keV ** (-2.6)))

def top_aum_residuals(E_arr):
    edges = np.arange(2.0, 10.0 + 1e-9, 0.10)
    cts, _ = np.histogram(E_arr, bins=edges)
    emid = 0.5 * (edges[:-1] + edges[1:])
    dE = edges[1:] - edges[:-1]
    A_bin = np.array([np.mean(arf_interp(np.linspace(edges[j], edges[j+1], 21))) for j in range(len(emid))])
    abs_bin = tbabs_approx(emid, 0.038)
    def model_counts(theta):
        logN, gamma, c_curv, a_nxb, f_ka, f_25a, f_25b, f_26, f_au, f_mn = theta
        flux = np.exp(logN) * ((emid / 5.0) ** (-gamma - c_curv * np.log(emid / 5.0)))
        astro_lines = (
            np.exp(f_ka)  * np.exp(-0.5 * ((emid - 4.927) / 0.06) ** 2) / (np.sqrt(2*np.pi) * 0.06)
            + np.exp(f_25a) * np.exp(-0.5 * ((emid - 5.118) / 0.025) ** 2) / (np.sqrt(2*np.pi) * 0.025)
            + np.exp(f_25b) * np.exp(-0.5 * ((emid - 5.162) / 0.025) ** 2) / (np.sqrt(2*np.pi) * 0.025)
            + np.exp(f_26)  * np.exp(-0.5 * ((emid - 5.366) / 0.025) ** 2) / (np.sqrt(2*np.pi) * 0.025)
        )
        src = (flux + astro_lines) * abs_bin * A_bin * EXPOSURE * dE
        nxb_lines = (
            np.exp(f_au) * np.exp(-0.5 * ((emid - 9.713) / 0.025) ** 2) / (np.sqrt(2*np.pi) * 0.025)
            + np.exp(f_mn) * np.exp(-0.5 * ((emid - 5.899) / 0.025) ** 2) / (np.sqrt(2*np.pi) * 0.025)
        )
        nxb = (np.exp(a_nxb) + nxb_lines) * EXPOSURE * dE
        return np.maximum(src + nxb, 1e-9)
    def cstat(theta):
        mu = model_counts(theta)
        n = cts.astype(np.float64)
        return 2.0 * float(np.sum(np.where(n > 0, mu - n + n * np.log(n / mu), mu)))
    x0 = np.array([-8.0, 1.85, 0.0, -7.0, -11.0, -10.5, -10.5, -11.0, -10.5, -12.0])
    bounds = [(-15, 0), (1.0, 3.0), (-0.5, 0.5), (-15, -2), (-20, -4), (-20, -4), (-20, -4), (-20, -4), (-20, -4), (-20, -4)]
    res = minimize(cstat, x0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 2500, "ftol": 1e-13})
    mu = model_counts(res.x)
    m_aum = (emid >= 2.2) & (emid < 3.5)
    rows = []
    for e_val, c_val, m_val in zip(emid[m_aum], cts[m_aum], mu[m_aum]):
        frac_pct = 100.0 * (c_val - m_val) / m_val
        z_sig = (c_val - m_val) / np.sqrt(m_val)
        rows.append({
            "E_mid_keV": round(float(e_val), 2),
            "counts": int(c_val),
            "model": round(float(m_val), 1),
            "frac_resid_pct": round(float(frac_pct), 2),
            "z_sigma": round(float(z_sig), 2),
        })
    rows_sorted = sorted(rows, key=lambda r: abs(r["z_sigma"]), reverse=True)
    return rows, rows_sorted[:5]

full_aum_bins, full_aum_top5 = top_aum_residuals(E_hpmp)
core4_aum_bins, core4_aum_top5 = top_aum_residuals(E_hpmp[np.isin(pix_hpmp, core4_ids)])

# 3. Exact same-exposure (300 ks) vs 320 ks Perseus NGC 1275 AGN fraction check
with fits.open(os.path.join(DATA_DIR, "xa000155000rsl_p0px1000_src.pi.gz")) as hp:
    p_exp = float(hp["SPECTRUM"].header["EXPOSURE"])
    p_ch = np.asarray(hp["SPECTRUM"].data["CHANNEL"], dtype=np.float64) * 0.5e-3
    p_cts = np.asarray(hp["SPECTRUM"].data["COUNTS"], dtype=np.float64)
edges100 = np.arange(2.0, 10.0 + 1e-9, 0.10)
em100 = 0.5 * (edges100[:-1] + edges100[1:])
p_100, _ = np.histogram(p_ch, bins=edges100, weights=p_cts)
pers_300ks_cts = float(np.sum(p_100 * (300e3 / p_exp)))
pers_320ks_cts = float(np.sum(p_100 * (320e3 / p_exp)))
A100 = np.array([np.mean(arf_interp(np.linspace(edges100[j], edges100[j+1], 21))) for j in range(len(em100))])
ngc1275_300ks_cts = float(np.sum(8.34e-3 * (em100 ** (-1.88)) * tbabs_approx(em100, 0.132) * A100 * 300e3 * 0.10))
ngc1275_320ks_cts = float(np.sum(8.34e-3 * (em100 ** (-1.88)) * tbabs_approx(em100, 0.132) * A100 * 320e3 * 0.10))
f_agn_same_exp = ngc1275_300ks_cts / pers_300ks_cts

# 4. Exact CL1821+643 Eq.2/4 radial profile check
cl1821_profile = []
for r_t in [10, 50, 100, 300, 500, 1000, 1500]:
    P_th = 1.85e-9 * (r_t ** (-0.47)) / (1.0 + (r_t / 511.0) ** 2.07)
    B4 = np.sqrt(P_th * 4 * np.pi / 100.0) * 1e6
    B8 = np.sqrt(P_th * 8 * np.pi / 100.0) * 1e6
    ne = 2.63 * (r_t ** (-1.16))
    cl1821_profile.append({
        "r_kpc": r_t,
        "n_e_cm3": round(float(ne), 5),
        "B_4pi_beta100_uG": round(float(B4), 2),
        "B_8pi_beta100_uG": round(float(B8), 2),
    })

print("CALDB HDU2 name:", gv_hdu2_name)
print("Gate-valve transmission:", gv_table)
print(f"H1821 spatial: Full35={n_full35}, Core4={n_core4} ({100*n_core4/n_full35:.1f}%), Core12={n_core12} ({100*n_core12/n_full35:.1f}%), Outer12={n_outer12}, Core4/Outer12 per-pix={core4_to_outer12_per_pix}x")
print("Full35 Au-M top 5 outlier bins:", full_aum_top5)
print("Core4  Au-M top 5 outlier bins:", core4_aum_top5)
print(f"Perseus exact same-exposure (300 ks): total={pers_300ks_cts:.0f}, NGC1275_pure={ngc1275_300ks_cts:.0f}, f_AGN_same_exp={100*f_agn_same_exp:.2f}% (320ks/300ks used in 06_definitive_killgate.py = {100*ngc1275_320ks_cts/pers_300ks_cts:.2f}%)")

# 5. Consolidate final machine-readable receipt: probe1_G1_receipt.json
final_receipt = {
    "probe_id": "R3-Probe1-G1-XRISM-ALP-KillGate",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "verdict": "KILLED_BY_GATEVALVE_AUMEDGE",
    "verdict_tier_impact": "Collapses from candidate T2 (PRL/Nature Astronomy) to T3 (PRD/ApJ): cannot beat Chandra HETG/LETG (6.3e-13 GeV^-1 at 99.7% CL) on an apples-to-apples B-field & CL basis; beats CAST (6.6e-11 GeV^-1) by ~70-110x but trails Chandra by 17%-38% with measured Au M-edge residuals or 3.5-10 keV masking.",
    "environment": {
        "python": r"d:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe",
        "single_threaded_env": {
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1"
        },
        "compute_mode": "CPU-only"
    },
    "downloads": {
        "limit_mb": 35.0,
        "total_bytes": dl["total_bytes"],
        "total_mb": dl["total_mb"],
        "all_http_200": all(f["http_status"] == 200 for f in dl["files"]),
        "files": dl["files"]
    },
    "h1821_obs201030010_real_data": {
        "object": fc["px1000"]["object"],
        "obsid": "201030010",
        "science_file": "xa201030010rsl_p0px1000_cl.evt.gz",
        "excluded_mxs_cal_file": "xa201030010rsl_p0px5000_cl.evt.gz",
        "excluded_mxs_exposure_s": fc["px5000"]["exposure_s"],
        "excluded_mxs_counts_5_10keV_Hp": fc["px5000"]["bands"]["Hp_only"]["5.0-10.0"],
        "net_science_exposure_s": fc["px1000"]["exposure_s"],
        "net_science_exposure_ks": round(fc["px1000"]["exposure_s"] / 1000.0, 3),
        "date_obs": fc["px1000"]["date_obs"],
        "date_end": fc["px1000"]["date_end"],
        "cal_pixel_12_events": fc["px1000"]["n_pix12"],
        "grade_counts_all_energies": fc["px1000"]["grade_counts"],
        "band_counts": fc["px1000"]["bands"],
        "spatial_purity_2_10keV_HpMp": {
            "full35_counts": n_full35,
            "core4_pixels": core4_ids,
            "core4_counts": n_core4,
            "core4_fraction_pct": round(100.0 * n_core4 / n_full35, 2),
            "core12_counts": n_core12,
            "core12_fraction_pct": round(100.0 * n_core12 / n_full35, 2),
            "outer12_counts": n_outer12,
            "core4_to_outer12_per_pixel_ratio": core4_to_outer12_per_pix,
            "top_10_pixels": fc["px1000"]["top_pixels_2_10"]
        },
        "measured_equivalent_widths_eV": au["h1821_ew"]
    },
    "closed_gate_valve_response": {
        "caldb_file": "xa_rsl_gatevalv_20190101v002.fits",
        "caldb_hdu_used": f"HDU 2 ({gv_hdu2_name}); note HDU 1 (TRANSMISSION) is unity placeholder",
        "transmission_vs_keV": gv_table,
        "official_arf_file": "rsl_pntsrc_GVC_2025.arf",
        "effective_area_cm2_vs_keV": fc["arf_pntsrc_GVC_2025"]["points_cm2"],
        "peak_effective_area_cm2": fc["arf_pntsrc_GVC_2025"]["peak_cm2"],
        "peak_effective_area_keV": fc["arf_pntsrc_GVC_2025"]["peak_keV"],
        "au_m_edge_arf_steps": au["au_arf_jumps"],
        "au_m_edge_h1821_local_100eV_steps": au["au_h1821_data_steps"]
    },
    "empirical_residual_floors": {
        "model": "TBabs(N_H=3.8e20 cm^-2) * [log-parabola continuum + z=0.299 Fe Ka(4.927), Fe XXV(5.118, 5.162), Fe XXVI(5.366)] * ARF + flat NXB + instrumental Au La(9.713) & Mn Ka(5.899)",
        "primary_floors_Full35_100eV_pct": kg_res["measured_clean_sys_floors_pct"],
        "all_fits": kg_res["spectral_fits"],
        "full35_aum_top5_outlier_bins_100eV": full_aum_top5,
        "core4_aum_top5_outlier_bins_100eV": core4_aum_top5
    },
    "perseus_real_psf_dilution_audit": {
        "real_nasa_perseus_files": {
            "Perseus_CAL2_000155000": fc["perseus_c0_pi"],
            "Perseus_C1_000156000": fc["perseus_c1_pi"]
        },
        "fe_xxv_icm_ew_check": au["perseus_icm_check"],
        "zhou25_pure_ngc1275_flux_comparison": {
            "reference": "Zhou et al. arXiv:2507.22006v2 (29 Oct 2026), NGC 1275 F_2-10 = 3.18e-11 erg/cm^2/s, Gamma = 1.88, N_H = 1.32e21 cm^-2",
            "perseus_real_total_counts_300ks": round(pers_300ks_cts, 1),
            "ngc1275_pure_agn_counts_300ks": round(ngc1275_300ks_cts, 1),
            "ngc1275_pure_agn_counts_320ks": round(ngc1275_320ks_cts, 1),
            "true_same_exposure_f_AGN_2_10keV": round(f_agn_same_exp, 4),
            "conservative_upper_f_AGN_used_in_killgate": kg_res["perseus_empirical_f_AGN_2_10keV"],
            "note": "Kill-gate used f_AGN = 0.1621 (320ks/300ks ratio, +6.6% generous toward XRISM); exact same-exposure ratio is even lower (0.1520, i.e., 84.8% thermal ICM dilution inside Resolve's 1.3' PSF)."
        }
    },
    "cluster_B_field_models": {
        "H1821_SR22_reference": "Sisk-Reynes et al. (2022, MNRAS 510, 1264, arXiv:2109.03261 Eqs. 2 & 4): r = 10..1500 kpc, beta = 100, L ~ L^-1.2 on [3.5, 10.0] kpc",
        "H1821_radial_profile_check": cl1821_profile,
        "Perseus_references": "Reynolds et al. (2020, ApJ 890, 59) Model B (B(25 kpc)=10 uG, eta=0.5) & Model A (B(25 kpc)=25 uG, eta=0.7); Zhou et al. (2507.22006v2 Eq. 6, B(25 kpc)=7.5 uG, eta=0.5)"
    },
    "benchmarks_1e-12_GeV_inv": {
        "Chandra_H1821_LETG_HETG_997CL_published": 0.63,
        "CAST_2017_2024_95CL_published": 66.0,
        "CAST_2024_PRL133_221001_95CL_published": 58.0
    },
    "alp_killgate_3x3_transfer_matrix": {
        "n_realizations": kg_res["n_realizations"],
        "elapsed_s": kg_res["elapsed_s"],
        "thresholds": {"CL_95_dchi2": 3.84, "CL_997_dchi2": 9.00},
        "projected_configurations_1e-12_GeV_inv": kg_res["killgate_results"],
        "direct_real_data_h1821_exclusions_1e-12_GeV_inv": kg_res["real_data_h1821_limits"]
    }
}

out_json = os.path.join(BASE_DIR, "probe1_G1_receipt.json")
with open(out_json, "w", encoding="utf-8", newline="\n") as f:
    json.dump(final_receipt, f, indent=2)
    f.write("\n")

with open(out_json, "rb") as f:
    raw = f.read()
print(f"Wrote {out_json} ({len(raw)} bytes, CRLF={b'\\r\\n' in raw}, SHA256={hashlib.sha256(raw).hexdigest()})")
