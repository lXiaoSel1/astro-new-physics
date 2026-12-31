import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import sys
from pathlib import Path
import numpy as np
from astropy.io import fits

SEAT1 = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1")
DATA = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
sys.path.insert(0, str(SEAT1))
from cmb_data_loader import (
    ACTDR6SaccReader,
    load_planck_pr4_hillipop_pair,
    load_eskilt2023_hfi_eb,
    load_planck_pr4_lollipop,
    load_planck_pr3_theory,
    load_act_dr6_bestfit_cmb,
    HILLIPOP_MAPS,
    ACT_DR6_BANDS,
    ACT_DR6_ELL_MIN,
)

print("=================================================================")
print("1. EMPIRICAL SIGN & ORDERING AUDIT: PLANCK PR4 HILLIPOP v4.2")
print("=================================================================")
pl_th = load_planck_pr3_theory()
dl_ee_bb = np.zeros(2801)
dl_te_th = np.zeros(2801)
dl_ee_bb[pl_th["ell"]] = pl_th["EE"] - pl_th["BB"]
dl_te_th[pl_th["ell"]] = pl_th["TE"]

# Fit effective angle theta_EB(m1, m2) assuming Dl_EB(m1, m2) = 0.5*sin(2*(theta_a+theta_b))? No!
# For small angles: C^{E_i B_j} ~ sin(2*theta_j)*C^EE - sin(2*theta_i)*C^BB ~ 2*theta_j*C^EE (since C^EE >> C^BB!)
# AND C^{T_i B_j} ~ sin(2*theta_j)*C^TE ~ 2*theta_j*C^TE!
# Therefore: if file m1xm2 has E from m1 and B from m2, then BOTH EB(m1xm2) and TB(m1xm2) depend primarily on theta_{m2}!!
ell_sl = slice(100, 1200)
ee_ref = dl_ee_bb[ell_sl]
te_ref = dl_te_th[ell_sl]

print("\nPer-pair effective angle (deg) from Row 5 (EB) via C_EB ≈ sin(2*theta_B)*C_EE (since C_EE >> C_BB)")
print("and from Row 4 (TB) via C_TB ≈ sin(2*theta_B)*C_TE, for 100A/B, 143A/B, 217A/B:")
eb_mat = np.zeros((6, 6))
eb_err = np.zeros((6, 6))
tb_mat = np.zeros((6, 6))
tb_err = np.zeros((6, 6))

for i, m1 in enumerate(HILLIPOP_MAPS):
    for j, m2 in enumerate(HILLIPOP_MAPS):
        d = load_planck_pr4_hillipop_pair(m1, m2, to_uK2=True)
        # EB
        y = d["DL"]["EB"][ell_sl]
        s = d["ERR"]["EB"][ell_sl]
        ok = (s > 0) & np.isfinite(y)
        w = 1.0 / s[ok]**2
        # Using 0.5*sin(4*theta) vs sin(2*theta_B): note for E_1 B_2 with EE >> BB,
        # C^{E1 B2} = c1*s2*EE - s1*c2*BB ≈ sin(2*theta_2)*EE !
        # Wait: when theta1=theta2=theta, sin(2*theta)*cos(2*theta)*(EE-BB) = 0.5*sin(4*theta)*(EE-BB) ≈ 2*theta*(EE-BB)
        # Note that sin(2*theta_2) ≈ 2*theta_2 ALSO has factor 2!
        # So fitting y / (2 * EE) gives theta_B in radians directly!
        num = np.sum(w * y[ok] * (2.0 * ee_ref[ok]))
        den = np.sum(w * (2.0 * ee_ref[ok])**2)
        eb_mat[i, j] = np.rad2deg(num / den)
        eb_err[i, j] = np.rad2deg(1.0 / np.sqrt(den))
        # TB: y ≈ 2 * theta_B * TE
        yt = d["DL"]["TB"][ell_sl]
        st = d["ERR"]["TB"][ell_sl]
        okt = (st > 0) & np.isfinite(yt)
        wt = 1.0 / st[okt]**2
        numt = np.sum(wt * yt[okt] * (2.0 * te_ref[okt]))
        dent = np.sum(wt * (2.0 * te_ref[okt])**2)
        tb_mat[i, j] = np.rad2deg(numt / dent)
        tb_err[i, j] = np.rad2deg(1.0 / np.sqrt(dent))

print("\nMatrix theta_EB(row=m1, col=m2) [deg] (diag = auto-split):")
hdr = "       " + " ".join(f"{m:>8s}" for m in HILLIPOP_MAPS)
print(hdr)
for i, m1 in enumerate(HILLIPOP_MAPS):
    row_s = " ".join(f"{eb_mat[i,j]:+8.3f}" for j in range(6))
    print(f"{m1:>6s} {row_s}")

print("\nColumn means (off-diag, fixed m2) vs Row means (off-diag, fixed m1) for EB [deg]:")
for k, m in enumerate(HILLIPOP_MAPS):
    row_vals = [eb_mat[k, j] for j in range(6) if j != k]
    col_vals = [eb_mat[i, k] for i in range(6) if i != k]
    print(f"  {m}: mean_over_m2(fixed m1={m}) = {np.mean(row_vals):+.3f} (std {np.std(row_vals):.3f}) | mean_over_m1(fixed m2={m}) = {np.mean(col_vals):+.3f} (std {np.std(col_vals):.3f})")

print("\nMatrix theta_TB(row=m1, col=m2) [deg]:")
print(hdr)
for i, m1 in enumerate(HILLIPOP_MAPS):
    row_s = " ".join(f"{tb_mat[i,j]:+8.3f}" for j in range(6))
    print(f"{m1:>6s} {row_s}")

print("\nColumn means (off-diag, fixed m2) vs Row means (off-diag, fixed m1) for TB [deg]:")
for k, m in enumerate(HILLIPOP_MAPS):
    row_vals = [tb_mat[k, j] for j in range(6) if j != k]
    col_vals = [tb_mat[i, k] for i in range(6) if i != k]
    print(f"  {m}: mean_over_m2(fixed m1={m}) = {np.mean(row_vals):+.3f} (std {np.std(row_vals):.3f}) | mean_over_m1(fixed m2={m}) = {np.mean(col_vals):+.3f} (std {np.std(col_vals):.3f})")

# Also check TE dust asymmetry between 100A x 217A and 217A x 100A at ell=30..100!
d12 = load_planck_pr4_hillipop_pair("100A", "217A", to_uK2=True)
d21 = load_planck_pr4_hillipop_pair("217A", "100A", to_uK2=True)
dust_te = np.loadtxt(DATA / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/foregrounds/DUST_Planck_PR4_model_v4.2_TE.txt")
dust_et = np.loadtxt(DATA / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/foregrounds/DUST_Planck_PR4_model_v4.2_ET.txt")
print(f"\nDust TE check (ell=30..80): 100Ax217A TE mean={d12['DL']['TE'][30:80].mean():+.3f}, 217Ax100A TE mean={d21['DL']['TE'][30:80].mean():+.3f}")
print(f"  DUST model col 100x217 (ell=30..80): TE.txt mean={dust_te[28:78, 3].mean():.3f}, ET.txt mean={dust_et[28:78, 3].mean():.3f}")

print("\n=================================================================")
print("2. EMPIRICAL SIGN, ORDERING & CALIBRATION RATIO: ACT DR6 SACC vs ASCII")
print("=================================================================")
reader = ACTDR6SaccReader()
cmb_act = load_act_dr6_bestfit_cmb()
dl_act_ee_bb = np.zeros(8502)
dl_act_te = np.zeros(8502)
dl_act_ee_bb[cmb_act["ell"][:8500]] = cmb_act["EE"][:8500] - cmb_act["BB"][:8500]
dl_act_te[cmb_act["ell"][:8500]] = cmb_act["TE"][:8500]

# Check all 25 ordered EB/BE pairs in SACC:
# For upper+diag (i<=j): cl_eb(t_i, t_j)
# For off-diag (i<j): cl_be(t_i, t_j) -> verify whether cl_be(i,j) is B_i E_j (= E_j B_i)!
act_eb_mat = np.zeros((5, 5))
act_eb_err = np.zeros((5, 5))
act_tb_mat = np.zeros((5, 5))
act_tb_err = np.zeros((5, 5))

b_idx = {b: i for i, b in enumerate(ACT_DR6_BANDS)}

def fit_act_pair(dtype, t0, t1, b0, b1, theory_vec):
    bp = reader.get_bandpowers(dtype, t0, t1, return_window=True)
    lmin = max(ACT_DR6_ELL_MIN[b0], ACT_DR6_ELL_MIN[b1])
    m = bp["ell"] >= lmin
    y = bp["value"][m]
    idx = bp["global_idx"][m]
    cov = reader.get_covariance_submatrix(idx)
    th = (bp["window_weight"].T @ theory_vec[bp["window_ell"]])[m]
    tvec = 2.0 * th
    cinv = np.linalg.inv(cov)
    th_rad = (tvec @ cinv @ y) / (tvec @ cinv @ tvec)
    th_sig = 1.0 / np.sqrt(tvec @ cinv @ tvec)
    return np.rad2deg(th_rad), np.rad2deg(th_sig)

for i, bi in enumerate(ACT_DR6_BANDS):
    for j, bj in enumerate(ACT_DR6_BANDS):
        ti = f"dr6_{bi}_s2"
        tj = f"dr6_{bj}_s2"
        ti0 = f"dr6_{bi}_s0"
        # TB: cl_0b(i_s0, j_s2) = T_i B_j
        val_tb, sig_tb = fit_act_pair("cl_0b", ti0, tj, bi, bj, dl_act_te)
        act_tb_mat[i, j] = val_tb
        act_tb_err[i, j] = sig_tb
        if i <= j:
            val_eb, sig_eb = fit_act_pair("cl_eb", ti, tj, bi, bj, dl_act_ee_bb)
            act_eb_mat[i, j] = val_eb
            act_eb_err[i, j] = sig_eb
        else:
            # SACC stores cl_be(j, i) for j < i -> if cl_be(j,i) = B_j E_i = E_i B_j, put at [i, j]!
            val_be, sig_be = fit_act_pair("cl_be", tj, ti, bj, bi, dl_act_ee_bb)
            act_eb_mat[i, j] = val_be
            act_eb_err[i, j] = sig_be

print("\nACT DR6 SACC Matrix theta(E_row B_col) [deg] (upper+diag=cl_eb(r,c), lower=cl_be(c,r)):")
ahdr = "          " + " ".join(f"{b:>9s}" for b in ACT_DR6_BANDS)
print(ahdr)
for i, bi in enumerate(ACT_DR6_BANDS):
    print(f"{bi:>9s} " + " ".join(f"{act_eb_mat[i,j]:+9.3f}" for j in range(5)))
print("Errors [deg]:")
for i, bi in enumerate(ACT_DR6_BANDS):
    print(f"{bi:>9s} " + " ".join(f"{act_eb_err[i,j]:9.3f}" for j in range(5)))

print("\nACT DR6 SACC Matrix theta(T_row B_col) from cl_0b(row_s0, col_s2) [deg]:")
print(ahdr)
for i, bi in enumerate(ACT_DR6_BANDS):
    print(f"{bi:>9s} " + " ".join(f"{act_tb_mat[i,j]:+9.3f}" for j in range(5)))

print("\nACT DR6 SACC vs Calibrated ASCII binning_50 exact ratio (SACC / ASCII):")
b50_dir = DATA / "act_dr6/spectra_and_cov/binning_50/array_bands"
for spec_sacc, spec_asc, s0, s1 in [
    ("cl_00", "TT", "s0", "s0"),
    ("cl_ee", "EE", "s2", "s2"),
    ("cl_eb", "EB", "s2", "s2"),
]:
    ratios = []
    for i, bi in enumerate(ACT_DR6_BANDS):
        for j in range(i, len(ACT_DR6_BANDS)):
            bj = ACT_DR6_BANDS[j]
            asc_p = b50_dir / f"dr6_{bi}xdr6_{bj}_{spec_asc}.dat"
            if not asc_p.exists():
                continue
            asc = np.loadtxt(asc_p)
            bp = reader.get_bandpowers(spec_sacc, f"dr6_{bi}_{s0}", f"dr6_{bj}_{s1}")
            # match common ells where |asc| is large (avoid divide by near-zero in EB)
            l_to_v = dict(zip(np.round(bp["ell"], 1), bp["value"]))
            rs = []
            for ell_a, val_a in zip(asc[:, 0], asc[:, 1]):
                ell_k = round(ell_a, 1)
                if ell_k in l_to_v and abs(val_a) > (5.0 if spec_asc != "EB" else 0.5):
                    rs.append(l_to_v[ell_k] / val_a)
            if rs:
                med = float(np.median(rs))
                span = float(np.max(rs) - np.min(rs))
                ratios.append((f"{bi}x{bj}", med, span))
    print(f"  {spec_asc} ({len(ratios)} pairs):")
    for name, med, span in ratios:
        print(f"    {name:20s}: median SACC/ASCII = {med:.6f} (span across ell = {span:.2e})")

print("\n=================================================================")
print("3. PLANCK PR4 LOLLIPOP 897x897 COVARIANCE BLOCK LAYOUT AUDIT")
print("=================================================================")
lol = load_planck_pr4_lollipop()
cov_lol = lol["cov"]
diag = np.diag(cov_lol)
print(f"cl_lolEB_NPIPE.dat: n_ell={len(lol['ell'])}, ell=[{lol['ell'][0]}..{lol['ell'][-1]}], cov shape={cov_lol.shape}")
print("Check if cov is 3x(299) block [EE, BB, EB] vs interleaved [EE, BB, EB per ell]:")
print(f"  diag[0:5]       = {diag[0:5]}")
print(f"  diag[299:304]   = {diag[299:304]}")
print(f"  diag[598:603]   = {diag[598:603]}")
print(f"  diag[295:299]   = {diag[295:299]}")
print(f"  diag[594:598]   = {diag[594:598]}")
print(f"  diag[893:897]   = {diag[893:897]}")
# Check off-diagonal block norms
b01 = np.max(np.abs(cov_lol[:299, 299:598]))
b02 = np.max(np.abs(cov_lol[:299, 598:]))
b12 = np.max(np.abs(cov_lol[299:598, 598:]))
print(f"  max |cov(block0, block1)|={b01:.3e}, |cov(block0, block2)|={b02:.3e}, |cov(block1, block2)|={b12:.3e}")
# Check low-ell (ell=2..30) EB rotation fit on LoLLiPoP!
for lhi in (30, 150, 299):
    sl = slice(0, lhi - 1)  # ell=2..lhi
    eb_v = lol["EB"][sl]
    # Check both block interpretations
    var_eb_blk = diag[598 : 598 + (lhi - 1)]
    th_ee = pl_th["EE"][: lhi - 1] - pl_th["BB"][: lhi - 1]
    w = 1.0 / var_eb_blk
    s4 = np.sum(w * eb_v * (0.5 * th_ee)) / np.sum(w * (0.5 * th_ee)**2)
    s4e = 1.0 / np.sqrt(np.sum(w * (0.5 * th_ee)**2))
    print(f"  LoLLiPoP EB ell=2..{lhi} (assuming blk2=EB): alpha+beta = {np.rad2deg(0.25*np.arcsin(np.clip(s4,-0.99,0.99))):+.2f} +/- {np.rad2deg(0.25*s4e):.2f} deg")

print("\n=================================================================")
print("4. WMAP DR5 & PLANCK PR3 LOW-ELL EB/BB & PYSM2 DUST AUDIT")
print("=================================================================")
for fn in [
    "wmap_binned_tt_spectrum_9yr_v5.txt",
    "wmap_binned_te_spectrum_9yr_v5.txt",
    "wmap_binned_tb_spectrum_9yr_v5.txt",
    "wmap_binned_ee_spectrum_9yr_v5.txt",
    "wmap_binned_bb_spectrum_9yr_v5.txt",
]:
    p = DATA / "wmap_dr5" / fn
    with open(p) as f:
        hdr_lines = [line.rstrip() for line in f if line.startswith("#")]
    arr = np.loadtxt(p)
    print(f"  WMAP {fn}: shape={arr.shape}, ell=[{arr[0,0]:.1f}, {arr[-1,0]:.1f}] | last hdr: {hdr_lines[-1] if hdr_lines else 'none'}")

# Quick WMAP TB effective angle check (ell=24..800)
w_tb = np.loadtxt(DATA / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt")
# interpolate Planck TE theory
te_at_w = np.interp(w_tb[:, 0], pl_th["ell"], pl_th["TE"])
m_w = (w_tb[:, 0] >= 24) & (w_tb[:, 0] <= 800) & (w_tb[:, 4] > 0)
ww = 1.0 / w_tb[m_w, 4]**2
s2_w = np.sum(ww * w_tb[m_w, 3] * te_at_w[m_w]) / np.sum(ww * te_at_w[m_w]**2)
s2_we = 1.0 / np.sqrt(np.sum(ww * te_at_w[m_w]**2))
print(f"  WMAP 9-yr binned TB (ell=24..800): alpha+beta = {np.rad2deg(0.5*np.arcsin(np.clip(s2_w,-0.99,0.99))):+.2f} +/- {np.rad2deg(0.5*s2_we):.2f} deg")

# Check Planck PR3 low-ell EB header & values
with open(DATA / "planck_pr3/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt") as f:
    print("  Planck PR3 low-ell EB hdr:", f.readline().rstrip(), "| row1:", f.readline().rstrip())

# Check all 8 dust_templates/*.fits stats
for p in sorted((DATA / "dust_templates").glob("*.fits")):
    with fits.open(p, memmap=True) as hdul:
        h = hdul[1]
        cols = list(h.columns.names)
        d0 = np.asarray(h.data.field(0), dtype=np.float64).ravel()
        print(f"  DUST {p.name}: NSIDE={h.header.get('NSIDE')} ORD={h.header.get('ORDERING')} COORD={h.header.get('COORDSYS')} cols={cols} units={[c.unit for c in h.columns]} col0[min={d0.min():.3e}, max={d0.max():.3e}, rms={np.sqrt(np.mean(d0**2)):.3e}]")
