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
    load_planck_pr4_lollipop,
    load_planck_pr3_theory,
    load_act_dr6_bestfit_cmb,
    ACT_DR6_BANDS,
    ACT_DR6_ELL_MIN,
)

reader = ACTDR6SaccReader()
print("=== EXACT PAIR LISTS IN ACT DR6 SACC (dr6_data.fits) ===")
for dt in reader.list_data_types():
    ps = reader.list_pairs(dt)
    print(f"\n{dt} ({len(ps)} pairs):")
    for p in ps:
        print(f"  {p}")

cmb_act = load_act_dr6_bestfit_cmb()
pl_th = load_planck_pr3_theory()
dl_act_ee_bb = np.zeros(8502)
dl_act_te = np.zeros(8502)
dl_act_ee_bb[cmb_act["ell"][:8500]] = cmb_act["EE"][:8500] - cmb_act["BB"][:8500]
dl_act_te[cmb_act["ell"][:8500]] = cmb_act["TE"][:8500]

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

print("\n=== ACT DR6 SACC EMPIRICAL ORDERING AUDIT: EB / BE AND TB / BT ===")
act_eb_mat = np.zeros((5, 5))
act_eb_err = np.zeros((5, 5))
for i, bi in enumerate(ACT_DR6_BANDS):
    for j, bj in enumerate(ACT_DR6_BANDS):
        ti = f"dr6_{bi}_s2"
        tj = f"dr6_{bj}_s2"
        if i <= j:
            v, e = fit_act_pair("cl_eb", ti, tj, bi, bj, dl_act_ee_bb)
            act_eb_mat[i, j], act_eb_err[i, j] = v, e
        else:
            # SACC stores cl_be(t_j, t_i) for j < i
            v, e = fit_act_pair("cl_be", tj, ti, bj, bi, dl_act_ee_bb)
            act_eb_mat[i, j], act_eb_err[i, j] = v, e

ahdr = "          " + " ".join(f"{b:>9s}" for b in ACT_DR6_BANDS)
print("\nMatrix theta(E_row B_col) [deg] (upper+diag=cl_eb(row,col), lower=cl_be(col,row)):")
print(ahdr)
for i, bi in enumerate(ACT_DR6_BANDS):
    print(f"{bi:>9s} " + " ".join(f"{act_eb_mat[i,j]:+9.3f}" for j in range(5)))
print("1-sigma errors [deg]:")
for i, bi in enumerate(ACT_DR6_BANDS):
    print(f"{bi:>9s} " + " ".join(f"{act_eb_err[i,j]:9.3f}" for j in range(5)))

# Also check cl_0b pairs directly (using actual stored tracer order!)
print("\nAll cl_0b pairs fitted via C_0b ≈ 2*theta*C_TE:")
for t0, t1 in reader.list_pairs("cl_0b"):
    b0 = t0.replace("dr6_", "").rsplit("_", 1)[0]
    b1 = t1.replace("dr6_", "").rsplit("_", 1)[0]
    v, e = fit_act_pair("cl_0b", t0, t1, b0, b1, dl_act_te)
    print(f"  cl_0b({t0:16s}, {t1:16s}): theta = {v:+7.3f} +/- {e:5.3f} deg")

# Check cl_eb vs cl_be against ASCII EB vs BE for one cross pair (pa5_f090 x pa5_f150)!
print("\nDirect comparison SACC vs ASCII EB & BE for pa5_f090 x pa5_f150 (ell=1000.5..1200.5):")
b50_dir = DATA / "act_dr6/spectra_and_cov/binning_50/array_bands"
asc_eb = np.loadtxt(b50_dir / "dr6_pa5_f090xdr6_pa5_f150_EB.dat")
asc_be = np.loadtxt(b50_dir / "dr6_pa5_f090xdr6_pa5_f150_BE.dat")
bp_eb = reader.get_bandpowers("cl_eb", "dr6_pa5_f090_s2", "dr6_pa5_f150_s2")
bp_be = reader.get_bandpowers("cl_be", "dr6_pa5_f090_s2", "dr6_pa5_f150_s2")
for k in range(3):
    ell_k = asc_eb[k, 0]
    ie = np.where(np.isclose(bp_eb["ell"], ell_k))[0][0]
    ib = np.where(np.isclose(bp_be["ell"], ell_k))[0][0]
    print(f"  ell={ell_k:6.1f} | SACC cl_eb={bp_eb['value'][ie]:+.5f} ASCII EB={asc_eb[k,1]:+.5f} | SACC cl_be={bp_be['value'][ib]:+.5f} ASCII BE={asc_be[k,1]:+.5f}")

print("\nACT DR6 SACC vs Calibrated ASCII binning_50 exact ratio (SACC / ASCII) across all 15 pairs:")
for spec_sacc, spec_asc, s0, s1 in [("cl_00", "TT", "s0", "s0"), ("cl_ee", "EE", "s2", "s2")]:
    print(f"  {spec_asc}:")
    for i, bi in enumerate(ACT_DR6_BANDS):
        for j in range(i, len(ACT_DR6_BANDS)):
            bj = ACT_DR6_BANDS[j]
            asc_p = b50_dir / f"dr6_{bi}xdr6_{bj}_{spec_asc}.dat"
            if not asc_p.exists():
                continue
            asc = np.loadtxt(asc_p)
            bp = reader.get_bandpowers(spec_sacc, f"dr6_{bi}_{s0}", f"dr6_{bj}_{s1}")
            l_to_v = dict(zip(np.round(bp["ell"], 1), bp["value"]))
            rs = [l_to_v[round(e, 1)] / v for e, v in zip(asc[:, 0], asc[:, 1]) if round(e, 1) in l_to_v and abs(v) > 5.0]
            if rs:
                print(f"    {bi}x{bj:9s}: median={np.median(rs):.6f}, min={np.min(rs):.6f}, max={np.max(rs):.6f}")

print("\n=== 3. PLANCK PR4 LOLLIPOP 897x897 COVARIANCE BLOCK LAYOUT AUDIT ===")
lol = load_planck_pr4_lollipop()
cov_lol = lol["cov"]
diag = np.diag(cov_lol)
print(f"cl_lolEB_NPIPE.dat: n_ell={len(lol['ell'])}, ell=[{lol['ell'][0]}..{lol['ell'][-1]}], cov shape={cov_lol.shape}")
print(f"  diag[0:6]     = {diag[0:6]}")
print(f"  diag[299:305] = {diag[299:305]}")
print(f"  diag[598:604] = {diag[598:604]}")
print(f"  diag[892:897] = {diag[892:897]}")
print(f"  max|cov(0:299, 299:598)|={np.max(np.abs(cov_lol[:299, 299:598])):.3e}")
print(f"  max|cov(0:299, 598:897)|={np.max(np.abs(cov_lol[:299, 598:])):.3e}")
print(f"  max|cov(299:598, 598:897)|={np.max(np.abs(cov_lol[299:598, 598:])):.3e}")
# Compare sqrt(diag) at ell=2..5 vs typical scatter of EE, BB, EB in cl_lolEB_NPIPE.dat!
for lbl, sl in [("blk0 (0:299)", slice(0, 299)), ("blk1 (299:598)", slice(299, 598)), ("blk2 (598:897)", slice(598, 897))]:
    print(f"  {lbl}: sqrt(diag[ell=2])={np.sqrt(diag[sl][0]):.4e}, sqrt(diag[ell=10])={np.sqrt(diag[sl][8]):.4e}, sqrt(diag[ell=30])={np.sqrt(diag[sl][28]):.4e}, sqrt(diag[ell=150])={np.sqrt(diag[sl][148]):.4e}")
for lhi in (30, 150, 300):
    n = lhi - 1
    eb_v = lol["EB"][:n]
    var_eb = diag[598 : 598 + n]
    th_ee = pl_th["EE"][:n] - pl_th["BB"][:n]
    w = 1.0 / var_eb
    s4 = np.sum(w * eb_v * (0.5 * th_ee)) / np.sum(w * (0.5 * th_ee)**2)
    s4e = 1.0 / np.sqrt(np.sum(w * (0.5 * th_ee)**2))
    print(f"  LoLLiPoP EB ell=2..{lhi} (blk2=EB): alpha+beta = {np.rad2deg(0.25*np.arcsin(np.clip(s4,-0.99,0.99))):+.2f} +/- {np.rad2deg(0.25*s4e):.2f} deg")

print("\n=== 4. WMAP DR5 & PLANCK PR3 LOW-ELL EB/BB & PYSM2 DUST AUDIT ===")
for fn in ["wmap_binned_tt_spectrum_9yr_v5.txt", "wmap_binned_te_spectrum_9yr_v5.txt", "wmap_binned_tb_spectrum_9yr_v5.txt", "wmap_binned_ee_spectrum_9yr_v5.txt", "wmap_binned_bb_spectrum_9yr_v5.txt"]:
    p = DATA / "wmap_dr5" / fn
    with open(p) as f:
        hdr_lines = [line.rstrip() for line in f if line.startswith("#")]
    arr = np.loadtxt(p)
    print(f"  WMAP {fn}: shape={arr.shape}, ell=[{arr[0,0]:.1f}, {arr[-1,0]:.1f}] | cols: {hdr_lines[-1] if hdr_lines else ''}")

w_tb = np.loadtxt(DATA / "wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt")
te_at_w = np.interp(w_tb[:, 0], pl_th["ell"], pl_th["TE"])
m_w = (w_tb[:, 0] >= 24) & (w_tb[:, 0] <= 800) & (w_tb[:, 4] > 0)
ww = 1.0 / w_tb[m_w, 4]**2
s2_w = np.sum(ww * w_tb[m_w, 3] * te_at_w[m_w]) / np.sum(ww * te_at_w[m_w]**2)
s2_we = 1.0 / np.sqrt(np.sum(ww * te_at_w[m_w]**2))
print(f"  WMAP 9-yr binned TB (ell=24..800): alpha+beta = {np.rad2deg(0.5*np.arcsin(np.clip(s2_w,-0.99,0.99))):+.2f} +/- {np.rad2deg(0.5*s2_we):.2f} deg")

with open(DATA / "planck_pr3/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt") as f:
    print("  Planck PR3 low-ell EB:", f.readline().rstrip(), "|", f.readline().rstrip())
with open(DATA / "planck_pr3/COM_PowerSpect_CMB-low-ell-BB-full_R3.01.txt") as f:
    print("  Planck PR3 low-ell BB:", f.readline().rstrip(), "|", f.readline().rstrip())

for p in sorted((DATA / "dust_templates").glob("*.fits")):
    with fits.open(p, memmap=True) as hdul:
        h = hdul[1]
        cols = list(h.columns.names)
        d0 = np.asarray(h.data.field(0), dtype=np.float64).ravel()
        print(f"  DUST {p.name}: NSIDE={h.header.get('NSIDE')} ORD={h.header.get('ORDERING')} COORD={h.header.get('COORDSYS')} cols={cols} units={[c.unit for c in h.columns]} col0[min={d0.min():.3e}, max={d0.max():.3e}, rms={np.sqrt(np.mean(d0**2)):.3e}]")
