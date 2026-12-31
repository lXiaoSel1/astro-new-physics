"""
Seat B4 (Blind Red Team Adversary) - Track B
Script 3: CHIME/FRB Catalog 2 Forensic Audit of FRB 20210601A & Extreme Episodic Repeaters
          + Quantitative Magnetar Mimic Confrontation.

Strict hardware caps: CPU only, max 4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
import pandas as pd
from scipy import stats
import json

DATA_PATH = r"d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv"

def rayleigh_periodogram(t_arr, P_min=0.2, P_max=50.0, n_grid=20000):
    """Exact Rayleigh Z_1^2 periodogram on arrival times t_arr (seconds)."""
    freqs = np.linspace(1.0 / P_max, 1.0 / P_min, n_grid)
    N = len(t_arr)
    # Vectorized chunked computation
    best_Z = -1.0
    best_f = None
    best_P = None
    t0 = t_arr - t_arr[0]
    chunk = 2000
    for i in range(0, n_grid, chunk):
        f_c = freqs[i:i+chunk, None]
        phases = 2.0 * np.pi * f_c * t0[None, :]
        C = np.sum(np.cos(phases), axis=1)
        S = np.sum(np.sin(phases), axis=1)
        Z = (2.0 / N) * (C*C + S*S)
        idx = int(np.argmax(Z))
        if Z[idx] > best_Z:
            best_Z = float(Z[idx])
            best_f = float(freqs[i + idx])
            best_P = 1.0 / best_f
    # Single-trial p-value for Z_1^2 is exp(-Z/2) (asymptotic chi2_2); exact Monte Carlo for small N!
    rng = np.random.default_rng(42)
    T_span = float(t0[-1])
    n_mc = 500
    max_Z_mc = np.zeros(n_mc)
    # Evaluate on coarser independent frequency grid df ~ 1/(3*T_span)
    n_indep = max(1, int((1.0/P_min - 1.0/P_max) * T_span))
    f_mc = np.linspace(1.0/P_max, 1.0/P_min, min(4000, 3*n_indep))
    for k in range(n_mc):
        # Uniform random arrival times on [0, T_span] (homogeneous Poisson conditioned on N events, with endpoints at 0 and T_span or N uniform)
        tu = np.sort(rng.uniform(0.0, T_span, size=N))
        tu[0] = 0.0
        tu[-1] = T_span
        ph = 2.0 * np.pi * f_mc[:, None] * tu[None, :]
        Zm = (2.0 / N) * (np.sum(np.cos(ph), axis=1)**2 + np.sum(np.sin(ph), axis=1)**2)
        max_Z_mc[k] = np.max(Zm)
    p_mc = float(np.mean(max_Z_mc >= best_Z))
    p_single = float(np.exp(-0.5 * best_Z))
    return {
        "N": N,
        "T_span_s": T_span,
        "best_P_s": best_P,
        "best_Z1_2": best_Z,
        "p_single_trial": p_single,
        "n_indep_trials_est": n_indep,
        "p_look_elsewhere_mc": p_mc,
        "mc_median_max_Z": float(np.median(max_Z_mc)),
        "mc_95_max_Z": float(np.percentile(max_Z_mc, 95)),
    }

def main():
    df = pd.read_csv(DATA_PATH, low_memory=False)
    print(f"Loaded CHIME Cat 2: {len(df)} rows, {df['tns_name'].nunique()} unique bursts.")

    # Separate unique bursts (sub_num == 0)
    b0 = df[df["sub_num"] == 0].copy()
    rep = b0[b0["repeater_name"].notna() & (b0["repeater_name"].astype(str) != "-9999") & (b0["repeater_name"].astype(str) != "")].copy()
    print(f"Unique repeater bursts: {len(rep)}, unique repeater sources: {rep['repeater_name'].nunique()}")

    # 1. FORENSIC AUDIT OF FRB 20210601A
    sub_all = df[df["repeater_name"] == "FRB20210601A"].copy()
    sub = rep[rep["repeater_name"] == "FRB20210601A"].sort_values("mjd_inf").copy()
    t0 = sub["mjd_inf"].iloc[0]
    sub["dt_s"] = (sub["mjd_inf"] - t0) * 86400.0
    sub["wait_s"] = sub["dt_s"].diff()

    print("\n=== 1. FORENSIC AUDIT OF FRB 20210601A ===")
    print(sub[["tns_name", "event_id", "dt_s", "wait_s", "mjd_400", "mjd_inf", "dm_fitb", "dm_fitb_err",
               "fluence", "flux", "width_fitb", "peak_freq", "low_freq", "high_freq", "ra", "ra_err", "dec", "dec_err"]].to_string(index=False))

    # Check H vs I split-trigger signature
    h_row = sub[sub["tns_name"] == "FRB20210601H"].iloc[0]
    i_row = sub[sub["tns_name"] == "FRB20210601I"].iloc[0]
    dt_HI_ms = (i_row["mjd_inf"] - h_row["mjd_inf"]) * 86400.0 * 1000.0
    dt_HI_400_ms = (i_row["mjd_400"] - h_row["mjd_400"]) * 86400.0 * 1000.0
    dDM_HI = i_row["dm_fitb"] - h_row["dm_fitb"]
    # Dispersion delay of dDM = -0.509 pc/cm^3 at 400 MHz: 4.1488e3 * dDM / (400^2) s = 4148.8 * (-0.509) / 160000 = -13.2 ms!
    print(f"\n[H vs I FORENSIC CHECK]")
    print(f"  event_id H={h_row['event_id']} vs I={i_row['event_id']}")
    print(f"  dt_inf(I - H) = {dt_HI_ms:+.3f} ms | dt_400(I - H) = {dt_HI_400_ms:+.3f} ms")
    print(f"  DM(H) = {h_row['dm_fitb']:.3f} +/- {h_row['dm_fitb_err']:.3f} | DM(I) = {i_row['dm_fitb']:.3f} +/- {i_row['dm_fitb_err']:.3f} (dDM = {dDM_HI:+.3f})")
    print(f"  width(H) = {h_row['width_fitb']*1e3:.3f} ms vs width(I) = {i_row['width_fitb']*1e3:.3f} ms")
    print(f"  peak_freq(H) = {h_row['peak_freq']:.2f} MHz vs peak_freq(I) = {i_row['peak_freq']:.2f} MHz")
    print(f"  RA/Dec(H) = ({h_row['ra']:.3f}, {h_row['dec']:.3f}) vs (I) = ({i_row['ra']:.3f}, {i_row['dec']:.3f})")

    # Periodicity test on BOTH all 9 triggers AND deduplicated 8 bursts (merging H/I)!
    t9 = sub["dt_s"].values
    t8 = sub[sub["tns_name"] != "FRB20210601I"]["dt_s"].values
    per9 = rayleigh_periodogram(t9, P_min=0.5, P_max=40.0)
    per8 = rayleigh_periodogram(t8, P_min=0.5, P_max=40.0)
    # Also test short periods P in [1, 35] s specifically
    per8_short = rayleigh_periodogram(t8, P_min=2.0, P_max=35.0)
    print("\n[PERIODICITY TESTS FOR FRB 20210601A]")
    print("  All 9 triggers (P in [0.5, 40]s):", json.dumps(per9, indent=2))
    print("  8 bursts excl I (P in [0.5, 40]s):", json.dumps(per8, indent=2))
    print("  8 bursts excl I (P in [2.0, 35]s):", json.dumps(per8_short, indent=2))

    # Wait-time distribution tests (8 distinct bursts => 7 wait times)
    w8 = np.diff(t8)
    ks_exp = stats.kstest(w8, "expon", args=(0.0, np.mean(w8)))
    # Weibull MLE fit
    wb_k, wb_loc, wb_scale = stats.weibull_min.fit(w8, floc=0.0)
    # Coefficient of variation CV = std / mean (for periodic CV=0, Poisson CV=1, clustered CV>1)
    cv8 = np.std(w8, ddof=1) / np.mean(w8)
    print(f"\n[WAIT-TIME STATS (8 bursts, 7 intervals)]")
    print(f"  Intervals (s): {np.round(w8, 3).tolist()}")
    print(f"  Mean = {np.mean(w8):.2f} s, Std = {np.std(w8, ddof=1):.2f} s, CV = {cv8:.3f} (Poisson=1.0, Periodic=0.0)")
    print(f"  KS vs Exponential(Poisson): stat={ks_exp.statistic:.3f}, p={ks_exp.pvalue:.3f}")
    print(f"  Weibull shape k = {wb_k:.3f} (k=1 Poisson, k<1 clustered, k>>1 periodic), scale = {wb_scale:.2f} s")

    # Spectral hopping & sad-trombone analysis
    pfs = sub_all["peak_freq"].dropna().values
    bw = (sub["high_freq"] - sub["low_freq"]).values
    frac_bw = bw / sub["peak_freq"].values
    print(f"\n[SPECTRAL HOPPING & NARROWBAND MORPHOLOGY]")
    print(f"  Peak freq range across 13 sub-bursts: [{np.min(pfs):.1f}, {np.max(pfs):.1f}] MHz (ratio = {np.max(pfs)/np.min(pfs):.3f}, span/mid = {(np.max(pfs)-np.min(pfs))/(0.5*(np.max(pfs)+np.min(pfs))):.3f})")
    print(f"  Individual burst fractional BW (high-low)/peak: median = {np.median(frac_bw):.3f}, range = [{np.min(frac_bw):.3f}, {np.max(frac_bw):.3f}]")
    # Sub-burst drifts
    for name in ["FRB20210601A", "FRB20210601F", "FRB20210601H"]:
        s = sub_all[sub_all["tns_name"] == name].sort_values("sub_num")
        print(f"  Sub-bursts of {name}: peak_freq = {np.round(s['peak_freq'].values, 1).tolist()} MHz, widths_ms = {np.round(s['width_fitb'].values*1e3, 2).tolist()}")

    # Isotropic radio energy budget of FRB 20210601A
    dm_exc = float(sub["dm_exc_ne2001"].median())
    # Macquart relation: DM_IGM ~ 850 * z; test z = 0.25 (host DM ~ 170) and z = 0.35 (host DM ~ 85)
    # Luminosity distance (Planck18 H0=67.4, Om=0.315): D_L(0.25) = 1.30 Gpc, D_L(0.35) = 1.92 Gpc
    F_sum_8 = float(sub[sub["tns_name"] != "FRB20210601I"]["fluence"].dropna().sum())
    F_sum_9 = float(sub["fluence"].dropna().sum())
    F_max = float(sub["fluence"].max())
    # Note fluence in CHIME Cat 2 is band-averaged Jy*ms over 400 MHz!
    # E_iso = 4*pi*D_L^2 / (1+z) * F[Jy*ms] * 1e-26 [erg/cm^2/Hz] * BW[4e8 Hz]
    print(f"\n[ENERGY BUDGET FROM DM_exc = {dm_exc:.1f} pc/cm^3]")
    for z, DL_Gpc in [(0.20, 1.01), (0.30, 1.60), (0.40, 2.24)]:
        DL_cm = DL_Gpc * 3.08567758e27
        fac = 4.0 * np.pi * DL_cm**2 / (1.0 + z) * 1e-26 * 4.0e8
        print(f"  z={z:.2f} (D_L={DL_Gpc:.2f} Gpc): peak burst E_iso={F_max*fac:.2e} erg | 8-burst sum (excl A,I)={F_sum_8*fac:.2e} erg | 9-trigger sum={F_sum_9*fac:.2e} erg")

    # 2. CATALOG-WIDE SEARCH FOR SINGLE-TRANSIT BURST STORMS IN CHIME CAT 2
    print("\n=== 2. ALL SINGLE-TRANSIT BURST STORMS (< 600 s) IN CHIME CAT 2 ===")
    storms = []
    for rname, grp in rep.groupby("repeater_name"):
        g = grp.sort_values("mjd_inf")
        times_s = (g["mjd_inf"].values - g["mjd_inf"].values[0]) * 86400.0
        # Cluster bursts separated by < 600 s (same CHIME transit)
        clusters = []
        cur = [0]
        for idx in range(1, len(times_s)):
            if times_s[idx] - times_s[idx-1] < 600.0:
                cur.append(idx)
            else:
                if len(cur) >= 3:
                    clusters.append(cur)
                cur = [idx]
        if len(cur) >= 3:
            clusters.append(cur)
        for cl in clusters:
            sub_cl = g.iloc[cl]
            dt_span = float(times_s[cl[-1]] - times_s[cl[0]])
            waits = np.diff(times_s[cl])
            pf_min, pf_max = float(sub_cl["peak_freq"].min()), float(sub_cl["peak_freq"].max())
            # Count distinct bursts separated by > 50 ms
            n_distinct = 1 + int(np.sum(waits > 0.05))
            storms.append({
                "repeater": rname,
                "n_triggers": len(cl),
                "n_distinct_gt50ms": n_distinct,
                "total_bursts_in_cat2": len(g),
                "span_s": round(dt_span, 2),
                "median_wait_s": round(float(np.median(waits)), 3),
                "min_wait_s": round(float(np.min(waits)), 4),
                "max_wait_s": round(float(np.max(waits)), 2),
                "pf_min_MHz": round(pf_min, 1),
                "pf_max_MHz": round(pf_max, 1),
                "pf_ratio": round(pf_max / max(pf_min, 1.0), 2),
                "dm": round(float(sub_cl["dm_fitb"].median()), 1),
                "exp_up_hr": round(float(sub_cl["exp_up"].median()), 1),
            })
    storms_df = pd.DataFrame(storms).sort_values(["n_triggers", "span_s"], ascending=[False, True])
    print(f"Total single-transit storms with >=3 bursts in CHIME Cat 2: {len(storms_df)}")
    print(storms_df.head(20).to_string(index=False))

    # Count how many repeaters are "one-episode" stormers (ALL their bursts in a single transit)
    one_ep = storms_df[storms_df["n_triggers"] == storms_df["total_bursts_in_cat2"]]
    print(f"\nRepeaters whose ENTIRE Cat 2 activity (>=3 bursts) occurred in ONE transit: {len(one_ep)}")
    print(one_ep.to_string(index=False))

    # Summary JSON
    out = {
        "frb20210601A_HI_dt_ms": dt_HI_ms,
        "frb20210601A_per9": per9,
        "frb20210601A_per8": per8,
        "frb20210601A_per8_short": per8_short,
        "frb20210601A_waits_8": w8.tolist(),
        "frb20210601A_cv8": float(cv8),
        "frb20210601A_ks_exp_p": float(ks_exp.pvalue),
        "frb20210601A_weibull_k": float(wb_k),
        "frb20210601A_pf_min": float(np.min(pfs)),
        "frb20210601A_pf_max": float(np.max(pfs)),
        "storms_top20": storms_df.head(20).to_dict(orient="records"),
    }
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\chime_cat2_audit.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved CHIME Cat 2 audit to {out_path}")

if __name__ == "__main__":
    main()
