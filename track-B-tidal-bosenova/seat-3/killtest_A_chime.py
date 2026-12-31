import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import csv
import json
import numpy as np

CSV_PATH = r"d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv"
OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\killtest_A_raw.json"

def safe_float(s):
    if s is None or s == "" or s.lower() == "nan":
        return np.nan
    return float(s)

def safe_int(s):
    if s is None or s == "" or s.lower() == "nan":
        return -1
    return int(float(s))

# 1. Load catalog
rows = []
with open(CSV_PATH, "r", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    for r in reader:
        rows.append({
            "tns_name": r["tns_name"].strip(),
            "repeater_name": r["repeater_name"].strip(),
            "sub_num": safe_int(r["sub_num"]),
            "mjd_inf": safe_float(r["mjd_inf"]),
            "mjd_400": safe_float(r["mjd_400"]),
            "peak_freq": safe_float(r["peak_freq"]),
            "low_freq": safe_float(r["low_freq"]),
            "high_freq": safe_float(r["high_freq"]),
            "width_fitb": safe_float(r["width_fitb"]),
            "fluence": safe_float(r["fluence"]),
            "flux": safe_float(r["flux"]),
            "dm_fitb": safe_float(r["dm_fitb"]),
            "exp_up": safe_float(r["exp_up"]),
            "excluded_flag": safe_int(r["excluded_flag"]),
            "sidelobe_flag": safe_int(r["sidelobe_flag"]),
        })

print(f"Total rows loaded from CHIME/FRB Cat 2: {len(rows)}")

# Inspect FRB20210601A specifically (all rows, regardless of flags/sub_num)
r_210601 = [r for r in rows if "20210601A" in r["repeater_name"] or "20210601A" in r["tns_name"]]
r_210601.sort(key=lambda x: (x["mjd_inf"], x["sub_num"]))
print(f"\n=== Raw inspection of FRB 20210601A ({len(r_210601)} rows including sub-bursts) ===")
t0_210601 = min(r["mjd_inf"] for r in r_210601 if np.isfinite(r["mjd_inf"])) if r_210601 else 0.0
for r in r_210601:
    dt_s = (r["mjd_inf"] - t0_210601) * 86400.0
    print(f"  {r['tns_name']} sub={r['sub_num']} dt={dt_s:8.3f}s f_pk={r['peak_freq']:6.1f} [{r['low_freq']:5.1f}-{r['high_freq']:5.1f}] "
          f"w={r['width_fitb']*1e3:6.2f}ms F={r['fluence']:6.2f} excl={r['excluded_flag']} side={r['sidelobe_flag']}")

# Check clean repeater selection (pre-registered: excluded_flag==0, sidelobe_flag==0, repeater_name!='', sub_num==0)
clean_rep = [
    r for r in rows
    if r["repeater_name"] != ""
    and r["excluded_flag"] == 0
    and r["sidelobe_flag"] == 0
    and r["sub_num"] == 0
    and np.isfinite(r["mjd_inf"])
    and np.isfinite(r["peak_freq"])
]
print(f"\nClean repeater unique events (excl=0, side=0, sub_num=0): {len(clean_rep)}")

# Also check if any repeater clusters exist when including excluded_flag==1 (e.g. commissioning/exposure)
all_rep_sub0 = [
    r for r in rows
    if r["repeater_name"] != ""
    and r["sidelobe_flag"] == 0
    and r["sub_num"] == 0
    and np.isfinite(r["mjd_inf"])
    and np.isfinite(r["peak_freq"])
]
print(f"All non-sidelobe repeater unique events (incl excl=1, sub_num=0): {len(all_rep_sub0)}")

def find_clusters(event_list, max_gap_s=300.0, max_span_s=1000.0, min_n=5):
    by_rep = {}
    for r in event_list:
        by_rep.setdefault(r["repeater_name"], []).append(r)
    clusters = []
    clustered_ids = set()
    for rep, evs in sorted(by_rep.items()):
        evs.sort(key=lambda x: x["mjd_inf"])
        cur = [evs[0]]
        for e in evs[1:]:
            gap_s = (e["mjd_inf"] - cur[-1]["mjd_inf"]) * 86400.0
            if gap_s <= max_gap_s:
                cur.append(e)
            else:
                span_s = (cur[-1]["mjd_inf"] - cur[0]["mjd_inf"]) * 86400.0
                if len(cur) >= min_n and span_s <= max_span_s:
                    clusters.append((rep, cur, span_s))
                    for c in cur:
                        clustered_ids.add((c["tns_name"], c["sub_num"]))
                cur = [e]
        span_s = (cur[-1]["mjd_inf"] - cur[0]["mjd_inf"]) * 86400.0
        if len(cur) >= min_n and span_s <= max_span_s:
            clusters.append((rep, cur, span_s))
            for c in cur:
                clustered_ids.add((c["tns_name"], c["sub_num"]))
    return clusters, clustered_ids

clusters_clean, clustered_ids_clean = find_clusters(clean_rep, max_gap_s=300.0, max_span_s=1000.0, min_n=5)
# Also check with max_gap_s=1000.0, max_span_s=1000.0 (any 5+ bursts within 1000 s total span)
clusters_span1000, _ = find_clusters(clean_rep, max_gap_s=1000.0, max_span_s=1000.0, min_n=5)
clusters_all, _ = find_clusters(all_rep_sub0, max_gap_s=1000.0, max_span_s=1000.0, min_n=5)

print(f"\nEpisodic clusters (clean, gap<=300s, span<=1000s, N>=5): {len(clusters_clean)}")
for rep, cur, span in clusters_clean:
    print(f"  {rep}: N={len(cur)}, span={span:.2f} s, MJD0={cur[0]['mjd_inf']:.5f}")

print(f"\nEpisodic clusters (clean, gap<=1000s, span<=1000s, N>=5): {len(clusters_span1000)}")
for rep, cur, span in clusters_span1000:
    print(f"  {rep}: N={len(cur)}, span={span:.2f} s, MJD0={cur[0]['mjd_inf']:.5f}")

if len(clusters_all) != len(clusters_span1000):
    print(f"\nAdditional clusters if excluded_flag==1 included: {len(clusters_all)}")
    for rep, cur, span in clusters_all:
        print(f"  {rep}: N={len(cur)}, span={span:.2f} s, excl_count={sum(c['excluded_flag'] for c in cur)}")

# Also list any N>=3 clusters with span<=1000s just to see the landscape
clusters_n3, _ = find_clusters(clean_rep, max_gap_s=1000.0, max_span_s=1000.0, min_n=3)
print(f"\nContext: total clean clusters with N>=3 and span<=1000s: {len(clusters_n3)}")

# Non-clustered repeater pool for Monte Carlo null
non_cl_pool = [r for r in clean_rep if (r["tns_name"], r["sub_num"]) not in clustered_ids_clean]
pool_freqs = np.array([r["peak_freq"] for r in non_cl_pool], dtype=float)
all_rep_freqs = np.array([r["peak_freq"] for r in clean_rep], dtype=float)
print(f"\nNon-clustered active-repeater null pool: N={len(pool_freqs)}, mean_f={np.mean(pool_freqs):.1f} MHz, std/mean={np.std(pool_freqs, ddof=1)/np.mean(pool_freqs):.4f}")

# Helper functions for Tests A1, A2, A3
def kendall_tau(x, y):
    n = len(x)
    conc = 0
    disc = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx = x[j] - x[i]
            dy = y[j] - y[i]
            prod = dx * dy
            if prod > 0:
                conc += 1
            elif prod < 0:
                disc += 1
    denom = 0.5 * n * (n - 1)
    return (conc - disc) / denom if denom > 0 else 0.0

def z2_periodogram_max(times_s, freqs):
    """Compute max Z1^2 and Z2^2 over frequency grid `freqs` for 1D times array."""
    n = len(times_s)
    # phases: (N_f, N)
    ph = 2.0 * np.pi * np.outer(freqs, times_s)
    c1 = np.sum(np.cos(ph), axis=1)
    s1 = np.sum(np.sin(ph), axis=1)
    z1 = (2.0 / n) * (c1 * c1 + s1 * s1)
    c2 = np.sum(np.cos(2.0 * ph), axis=1)
    s2 = np.sum(np.sin(2.0 * ph), axis=1)
    z2 = z1 + (2.0 / n) * (c2 * c2 + s2 * s2)
    i1 = int(np.argmax(z1))
    i2 = int(np.argmax(z2))
    return float(z1[i1]), float(1.0 / freqs[i1]), float(z2[i2]), float(1.0 / freqs[i2])

def z2_mc_pvals(n_ev, span_s, freqs, z1_obs, z2_obs, n_mc=5000, seed=42):
    """Exact trial-corrected Monte Carlo p-values for Z1^2 and Z2^2 on uniform [0, span_s]
    using exact complex-phasor recurrence (zero trig calls inside frequency loop!).
    """
    rng = np.random.default_rng(seed)
    c1_hit = 0
    c2_hit = 0
    batch = 250
    f0 = float(freqs[0])
    df = float(freqs[1] - freqs[0]) if len(freqs) > 1 else 0.0
    n_f = len(freqs)
    inv_n2 = 2.0 / n_ev
    for start_mc in range(0, n_mc, batch):
        b = min(batch, n_mc - start_mc)
        t_mc = rng.uniform(0.0, span_s, size=(b, n_ev))
        ph0 = np.exp(1j * (2.0 * np.pi * f0) * t_mc)
        step = np.exp(1j * (2.0 * np.pi * df) * t_mc)
        ph = ph0.copy()
        z1_max = np.zeros(b)
        z2_max = np.zeros(b)
        for _ in range(n_f):
            s1 = np.sum(ph, axis=1)
            z1 = inv_n2 * (s1.real * s1.real + s1.imag * s1.imag)
            s2 = np.sum(ph * ph, axis=1)
            z2 = z1 + inv_n2 * (s2.real * s2.real + s2.imag * s2.imag)
            np.maximum(z1_max, z1, out=z1_max)
            np.maximum(z2_max, z2, out=z2_max)
            ph *= step
        c1_hit += int(np.sum(z1_max >= z1_obs))
        c2_hit += int(np.sum(z2_max >= z2_obs))
    return (c1_hit + 1) / (n_mc + 1), (c2_hit + 1) / (n_mc + 1)

def evaluate_cluster(rep, evs, span_s, pool_f, n_mc=10000, seed_offset=0):
    rng = np.random.default_rng(100 + seed_offset)
    n = len(evs)
    times = np.array([(e["mjd_inf"] - evs[0]["mjd_inf"]) * 86400.0 for e in evs], dtype=float)
    freqs = np.array([e["peak_freq"] for e in evs], dtype=float)
    bw_frac = np.array([(e["high_freq"] - e["low_freq"]) / e["peak_freq"] for e in evs], dtype=float)
    fluences = np.array([e["fluence"] for e in evs], dtype=float)
    widths_ms = np.array([e["width_fitb"] * 1e3 for e in evs], dtype=float)

    # --- Test A1: Spectral locking + secular drift ---
    mean_f = float(np.mean(freqs))
    std_f_ddof1 = float(np.std(freqs, ddof=1))
    std_f_ddof0 = float(np.std(freqs, ddof=0))
    frac_scatter = std_f_ddof1 / mean_f
    frac_scatter_pop = std_f_ddof0 / mean_f

    # MC null draws from non-clustered repeaters
    mc_scatters = np.empty(n_mc)
    for k in range(n_mc):
        draw = rng.choice(pool_f, size=n, replace=False)
        mc_scatters[k] = np.std(draw, ddof=1) / np.mean(draw)
    p_lock = float((np.sum(mc_scatters <= frac_scatter) + 1) / (n_mc + 1))

    tau_k = float(kendall_tau(times, freqs))
    # Exact/MC permutation test for |tau_k|
    tau_hits = 0
    for k in range(n_mc):
        perm = rng.permutation(freqs)
        if abs(kendall_tau(times, perm)) >= abs(tau_k):
            tau_hits += 1
    p_drift = float((tau_hits + 1) / (n_mc + 1))

    # --- Test A2: 5:3 odd-harmonic pair ratio ---
    ratios = []
    pair_flu_ratios = []  # F_hi / F_lo for pairs in [1.60, 1.73]
    for i in range(n):
        for j in range(i + 1, n):
            if freqs[i] >= freqs[j]:
                r = freqs[i] / freqs[j]
                fr = fluences[i] / fluences[j] if (np.isfinite(fluences[i]) and np.isfinite(fluences[j]) and fluences[j] > 0) else np.nan
            else:
                r = freqs[j] / freqs[i]
                fr = fluences[j] / fluences[i] if (np.isfinite(fluences[i]) and np.isfinite(fluences[j]) and fluences[i] > 0) else np.nan
            ratios.append(r)
            if 1.60 <= r <= 1.73:
                pair_flu_ratios.append(fr)
    ratios = np.array(ratios)
    n_pairs = len(ratios)
    f_53 = float(np.mean((ratios >= 1.60) & (ratios <= 1.73)))
    f_43 = float(np.mean((ratios >= 1.28) & (ratios <= 1.40)))
    f_21 = float(np.mean((ratios >= 1.90) & (ratios <= 2.00)))

    # MC null for f_53
    mc_f53 = np.empty(n_mc)
    for k in range(n_mc):
        draw = np.sort(rng.choice(pool_f, size=n, replace=False))
        # All pairwise ratios hi/lo
        mat = draw[:, None] / draw[None, :]
        tri = mat[np.tril_indices(n, k=-1)]  # wait: draw is ascending so draw[i]/draw[j] >= 1 for i > j!
        mc_f53[k] = np.mean((tri >= 1.60) & (tri <= 1.73))
    p_53 = float((np.sum(mc_f53 >= f_53) + 1) / (n_mc + 1))

    valid_pfr = [x for x in pair_flu_ratios if np.isfinite(x)]
    med_F5_F3 = float(np.median(valid_pfr)) if valid_pfr else None

    # --- Test A3: Rotational phase gating Z1^2 & Z2^2 ---
    # Pre-registered band P in [1.0, 30.0] s AND extended [0.5, 30.0] s
    df = 1.0 / (10.0 * max(span_s, 10.0))
    f_grid_1_30 = np.arange(1.0 / 30.0, 1.0 / 1.0 + 0.5 * df, df)
    f_grid_05_30 = np.arange(1.0 / 30.0, 1.0 / 0.5 + 0.5 * df, df)

    z1_1_30, P1_1_30, z2_1_30, P2_1_30 = z2_periodogram_max(times, f_grid_1_30)
    p_z1_1_30, p_z2_1_30 = z2_mc_pvals(n, span_s, f_grid_1_30, z1_1_30, z2_1_30, n_mc=n_mc, seed=200 + seed_offset)

    z1_05_30, P1_05_30, z2_05_30, P2_05_30 = z2_periodogram_max(times, f_grid_05_30)
    p_z1_05_30, p_z2_05_30 = z2_mc_pvals(n, span_s, f_grid_05_30, z1_05_30, z2_05_30, n_mc=n_mc, seed=300 + seed_offset)

    # Pre-registered decision flags
    pass_A1 = (frac_scatter < 0.12) and (p_lock < 0.01)
    pass_A1_with_drift = pass_A1 and (abs(tau_k) > 0.5) and (p_drift < 0.05)
    pass_A2 = (p_53 < 0.01) and (f_53 > f_43) and (f_53 > f_21) and (med_F5_F3 is not None and med_F5_F3 <= 0.36)
    pass_A3 = (min(p_z1_1_30, p_z2_1_30) < 0.05)
    pass_overall = (pass_A1 or pass_A2) and pass_A3

    return {
        "repeater_name": rep,
        "N_bursts": n,
        "span_s": round(span_s, 3),
        "mjd_start": float(evs[0]["mjd_inf"]),
        "times_s": [round(float(x), 3) for x in times],
        "peak_freqs_MHz": [round(float(x), 2) for x in freqs],
        "fluences_Jy_ms": [round(float(x), 3) if np.isfinite(x) else None for x in fluences],
        "widths_ms": [round(float(x), 3) if np.isfinite(x) else None for x in widths_ms],
        "A1_spectral_locking": {
            "mean_peak_freq_MHz": round(mean_f, 2),
            "std_ddof1_MHz": round(std_f_ddof1, 2),
            "frac_scatter_ddof1": round(frac_scatter, 4),
            "frac_scatter_ddof0": round(frac_scatter_pop, 4),
            "null_median_frac_scatter": round(float(np.median(mc_scatters)), 4),
            "p_lock_mc": round(p_lock, 5),
            "mean_frac_bw": round(float(np.nanmean(bw_frac)), 4),
            "kendall_tau": round(tau_k, 4),
            "p_drift_2sided": round(p_drift, 5),
            "PASS_A1_strict": bool(pass_A1),
            "PASS_A1_with_drift": bool(pass_A1_with_drift),
        },
        "A2_odd_harmonic_5_3": {
            "n_pairs": n_pairs,
            "frac_5_3_window_1.60_1.73": round(f_53, 4),
            "frac_4_3_control_1.28_1.40": round(f_43, 4),
            "frac_2_1_forbidden_1.90_2.00": round(f_21, 4),
            "null_mean_frac_5_3": round(float(np.mean(mc_f53)), 4),
            "p_5_3_mc": round(p_53, 5),
            "n_pairs_in_5_3": len(pair_flu_ratios),
            "median_F5_over_F3": round(med_F5_F3, 4) if med_F5_F3 is not None else None,
            "PASS_A2_strict": bool(pass_A2),
        },
        "A3_rotational_phase_gating": {
            "df_Hz": df,
            "n_freqs_1_30s": len(f_grid_1_30),
            "P_1_30s": {
                "Z1_max": round(z1_1_30, 3),
                "P1_best_s": round(P1_1_30, 4),
                "p_Z1_corr": round(p_z1_1_30, 5),
                "Z2_max": round(z2_1_30, 3),
                "P2_best_s": round(P2_1_30, 4),
                "p_Z2_corr": round(p_z2_1_30, 5),
            },
            "P_0.5_30s": {
                "Z1_max": round(z1_05_30, 3),
                "P1_best_s": round(P1_05_30, 4),
                "p_Z1_corr": round(p_z1_05_30, 5),
                "Z2_max": round(z2_05_30, 3),
                "P2_best_s": round(P2_05_30, 4),
                "p_Z2_corr": round(p_z2_05_30, 5),
            },
            "PASS_A3_strict": bool(pass_A3),
        },
        "PASS_OVERALL_PRE_REGISTERED": bool(pass_overall),
    }

# Evaluate all clusters with gap<=1000s, span<=1000s, N>=5 (note: includes all gap<=300s clusters!)
results = []
print("\n=== RUNNING PRE-REGISTERED KILL-TEST A ON ALL EPISODIC CLUSTERS (N>=5, span<=1000s) ===")
for idx, (rep, evs, span_s) in enumerate(clusters_span1000):
    res = evaluate_cluster(rep, evs, span_s, pool_freqs, n_mc=10000, seed_offset=idx)
    results.append(res)
    a1 = res["A1_spectral_locking"]
    a2 = res["A2_odd_harmonic_5_3"]
    a3 = res["A3_rotational_phase_gating"]["P_1_30s"]
    print(f"\n[{rep}] N={res['N_bursts']}, span={res['span_s']} s:")
    print(f"  peak_freqs (MHz): {res['peak_freqs_MHz']}")
    print(f"  A1: std/mean={a1['frac_scatter_ddof1']:.4f} (null med={a1['null_median_frac_scatter']:.4f}, p={a1['p_lock_mc']:.5f}), "
          f"mean_bw/f={a1['mean_frac_bw']:.3f}, tau_K={a1['kendall_tau']:+.3f} (p={a1['p_drift_2sided']:.4f}) -> PASS_A1={a1['PASS_A1_strict']}")
    print(f"  A2: f(5:3)={a2['frac_5_3_window_1.60_1.73']:.4f} (null={a2['null_mean_frac_5_3']:.4f}, p={a2['p_5_3_mc']:.5f}), "
          f"f(4:3)={a2['frac_4_3_control_1.28_1.40']:.4f}, f(2:1)={a2['frac_2_1_forbidden_1.90_2.00']:.4f}, med F5/F3={a2['median_F5_over_F3']} -> PASS_A2={a2['PASS_A2_strict']}")
    print(f"  A3 [1-30s]: Z1={a3['Z1_max']:.2f} @ P={a3['P1_best_s']:.3f}s (p_corr={a3['p_Z1_corr']:.4f}), "
          f"Z2={a3['Z2_max']:.2f} @ P={a3['P2_best_s']:.3f}s (p_corr={a3['p_Z2_corr']:.4f}) -> PASS_A3={res['A3_rotational_phase_gating']['PASS_A3_strict']}")
    print(f"  ==> OVERALL PRE-REGISTERED VERDICT: {'PASS' if res['PASS_OVERALL_PRE_REGISTERED'] else 'FAIL (FALSIFIED)'}")

# Also check intra-burst sub-burst drift for FRB 20210601A if any event has multiple sub_num!
sub_groups_210601 = {}
for r in r_210601:
    sub_groups_210601.setdefault(r["tns_name"], []).append(r)
sub_drift_210601 = []
for tns, srows in sorted(sub_groups_210601.items()):
    if len(srows) > 1:
        srows.sort(key=lambda x: x["mjd_inf"])
        df_sub = [srows[k+1]["peak_freq"] - srows[k]["peak_freq"] for k in range(len(srows)-1)]
        dt_sub_ms = [(srows[k+1]["mjd_inf"] - srows[k]["mjd_inf"]) * 86400e3 for k in range(len(srows)-1)]
        sub_drift_210601.append({
            "tns_name": tns,
            "n_sub": len(srows),
            "sub_freqs_MHz": [round(x["peak_freq"], 1) for x in srows],
            "dt_ms": [round(x, 2) for x in dt_sub_ms],
            "df_MHz": [round(x, 1) for x in df_sub],
        })
print(f"\nFRB 20210601A multi-component sub-burst drift events: {len(sub_drift_210601)}")
for sd in sub_drift_210601:
    print(f"  {sd}")

summary = {
    "total_catalog_rows": len(rows),
    "clean_repeater_events": len(clean_rep),
    "null_pool_size": len(pool_freqs),
    "null_pool_frac_scatter": round(float(np.std(pool_freqs, ddof=1) / np.mean(pool_freqs)), 4),
    "n_clusters_gap300_span1000_N5": len(clusters_clean),
    "n_clusters_gap1000_span1000_N5": len(clusters_span1000),
    "clusters": results,
    "frb20210601a_subburst_drifts": sub_drift_210601,
    "n_clusters_passed_overall": sum(1 for r in results if r["PASS_OVERALL_PRE_REGISTERED"]),
}
with open(OUT_JSON, "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)
print(f"\nSaved Kill-Test A raw results to {OUT_JSON}")
