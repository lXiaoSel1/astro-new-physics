import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

df = pd.read_csv(r"d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv")
# Unique bursts (sub_num == 0) of repeaters
rep = df[(df["repeater_name"].notna()) & (df["repeater_name"].astype(str) != "-9999") & (df["repeater_name"].astype(str) != "") & (df["sub_num"] == 0)].copy()

# Find ALL episodic clusters with gap <= 300 s and N_cl >= 5 (both with and without sidelobe/excluded filters!)
for label, sub in [
    ("ALL_REP_SUB0 (incl sidelobe/excl)", rep),
    ("CLEAN_REP_SUB0 (excl=0, sidelobe=0)", rep[(rep["excluded_flag"] == 0) & (rep["sidelobe_flag"] == 0)]),
]:
    print(f"\n=== {label} (rows={len(sub)}) ===")
    clusters = []
    for rname, grp in sub.groupby("repeater_name"):
        g = grp.sort_values("mjd_inf").reset_index(drop=True)
        ts = g["mjd_inf"].values * 86400.0
        start = 0
        for i in range(1, len(ts) + 1):
            if i == len(ts) or (ts[i] - ts[i - 1]) > 300.0:
                if i - start >= 5:
                    cl = g.iloc[start:i]
                    clusters.append((rname, cl))
                start = i
    print(f"Found {len(clusters)} clusters with N_cl >= 5 and gap <= 300s:")
    for rname, cl in clusters:
        t_s = (cl["mjd_inf"].values - cl["mjd_inf"].values[0]) * 86400.0
        f = cl["peak_freq"].values
        fl = cl["fluence"].values
        bw = (cl["high_freq"].values - cl["low_freq"].values) / f
        sigma_rel = np.std(f, ddof=1) / np.mean(f)
        tau, p_tau = kendalltau(t_s, f)
        # Pairwise ratios > 1
        ratios = []
        for a in range(len(f)):
            for b in range(a + 1, len(f)):
                r = max(f[a], f[b]) / min(f[a], f[b])
                ratios.append(r)
        ratios = np.array(ratios)
        in_5_3 = np.mean((ratios >= 1.60) & (ratios <= 1.73))
        in_4_3 = np.mean((ratios >= 1.28) & (ratios <= 1.40))
        in_2_1 = np.mean((ratios >= 1.90) & (ratios <= 2.00))
        # High vs low band fluence ratio (split at median freq)
        med_f = np.median(f)
        fl_hi = np.nanmean(fl[f > med_f])
        fl_lo = np.nanmean(fl[f <= med_f])
        # Rayleigh Z1^2 and Z2^2 over P in [1.0, 30.0] s
        dt_span = t_s[-1] - t_s[0]
        freqs = np.arange(1.0 / 30.0, 1.0, 1.0 / (10.0 * max(dt_span, 10.0)))
        phases = 2.0 * np.pi * np.outer(freqs, t_s)
        z1 = (2.0 / len(t_s)) * (np.sum(np.cos(phases), axis=1)**2 + np.sum(np.sin(phases), axis=1)**2)
        z2 = z1 + (2.0 / len(t_s)) * (np.sum(np.cos(2 * phases), axis=1)**2 + np.sum(np.sin(2 * phases), axis=1)**2)
        best_p1 = 1.0 / freqs[np.argmax(z1)]
        best_p2 = 1.0 / freqs[np.argmax(z2)]
        # Monte Carlo p-val (2000 trials)
        rng = np.random.default_rng(42)
        z1_max = np.max(z1)
        z2_max = np.max(z2)
        c1 = c2 = 0
        for _ in range(1000):
            tr = rng.uniform(0.0, dt_span, size=len(t_s))
            ph = 2.0 * np.pi * np.outer(freqs, tr)
            zz1 = (2.0 / len(t_s)) * (np.sum(np.cos(ph), axis=1)**2 + np.sum(np.sin(ph), axis=1)**2)
            zz2 = zz1 + (2.0 / len(t_s)) * (np.sum(np.cos(2 * ph), axis=1)**2 + np.sum(np.sin(2 * ph), axis=1)**2)
            if np.max(zz1) >= z1_max: c1 += 1
            if np.max(zz2) >= z2_max: c2 += 1
        print(f"  {rname} (N={len(cl)}, span={dt_span:.1f}s): sig/mean={sigma_rel:.3f}, med_bw={np.median(bw):.3f}, tau_K={tau:+.3f} (p={p_tau:.3f}) | frac(5/3)={in_5_3:.2f}, frac(4/3)={in_4_3:.2f}, frac(2/1)={in_2_1:.2f} | fl_hi/fl_lo={fl_hi/fl_lo:.2f} | maxZ1={z1_max:.2f}@P={best_p1:.2f}s (p={c1/1000:.3f}), maxZ2={z2_max:.2f}@P={best_p2:.2f}s (p={c2/1000:.3f})")

# Baseline random draws of N=9 from non-clustered repeaters
rng = np.random.default_rng(123)
all_f = rep["peak_freq"].values
all_f = all_f[np.isfinite(all_f)]
mc_sig = [np.std(rng.choice(all_f, 9, replace=False), ddof=1) / np.mean(rng.choice(all_f, 9, replace=False)) for _ in range(5000)]
print(f"\nRandom N=9 repeater baseline sigma/mean: median={np.median(mc_sig):.3f}, 5th-95th=[{np.percentile(mc_sig,5):.3f}, {np.percentile(mc_sig,95):.3f}]")
