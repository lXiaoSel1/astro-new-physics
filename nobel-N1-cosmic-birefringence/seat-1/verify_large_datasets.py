import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

from pathlib import Path
import numpy as np
from astropy.io import fits

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")

print("=== 1. INSPECT ACT DR6 SACC FITS (v1.0/dr6_data.fits) WITH ASTROPY MEMMAP ===")
sacc_path = DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits"
with fits.open(sacc_path, memmap=True) as hdul:
    print(f"Total HDUs: {len(hdul)}")
    for i, h in enumerate(hdul):
        shape = h.data.shape if h.data is not None else None
        cols = list(h.columns.names) if hasattr(h, "columns") and h.columns is not None else None
        print(f"  HDU {i:2d}: name={h.name!r:30s} type={type(h).__name__:15s} shape={shape} cols={cols[:8] if cols else None}")
    # Inspect data:* HDUs
    data_hdus = [h for h in hdul if h.name.startswith("data:")]
    print(f"\nFound {len(data_hdus)} data:* HDUs:")
    for h in data_hdus:
        t1 = set(np.asarray(h.data["tracer_0"]).astype(str))
        t2 = set(np.asarray(h.data["tracer_1"]).astype(str))
        pairs = sorted(set(zip(np.asarray(h.data["tracer_0"]).astype(str), np.asarray(h.data["tracer_1"]).astype(str))))
        ells = np.asarray(h.data["ell"])
        vals = np.asarray(h.data["value"])
        print(f"  {h.name:15s}: n_pts={len(vals):5d} | n_pairs={len(pairs):2d} | ell=[{ells.min():.1f}, {ells.max():.1f}] | finite={np.all(np.isfinite(vals))} | sample_pairs={pairs[:3]}")
    # Inspect covariance HDU
    cov_hdu = hdul["covariance"]
    print(f"\nCovariance HDU: shape={cov_hdu.data.shape}, dtype={cov_hdu.data.dtype}, header keys={list(cov_hdu.header.keys())[:10]}")
    # Check diagonal of covariance without loading full 890MB matrix into RAM unnecessarily (slice diag row-by-row or chunks)
    n_cov = cov_hdu.data.shape[0]
    diag_cov = np.array([cov_hdu.data[k, k] for k in range(n_cov)], dtype=np.float64)
    print(f"  cov diag len={n_cov}, min={diag_cov.min():.3e}, max={diag_cov.max():.3e}, all_pos={np.all(diag_cov > 0)}, all_finite={np.all(np.isfinite(diag_cov))}")
    # Check total data points across data:* HDUs
    tot_pts = sum(len(h.data) for h in data_hdus)
    print(f"  Sum of data:* rows = {tot_pts} (matches cov dim {n_cov}: {tot_pts == n_cov})")
    # Check bandpower window HDUs
    win_hdus = [h for h in hdul if h.name.startswith("window:")]
    print(f"  Found {len(win_hdus)} window:* HDUs: {[h.name for h in win_hdus[:6]]}")
    if win_hdus:
        w0 = win_hdus[0]
        print(f"    sample {w0.name}: shape={w0.data.shape}, dtype={w0.data.dtype}, header={dict(list(w0.header.items())[:8])}")

print("\n=== 2. INSPECT PLANCK PR4 HILLIPOP v4.2 BINNED DATA ===")
hilli_data = DATA_ROOT / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data"
hilli_files = sorted(hilli_data.glob("*"))
print(f"HiLLiPoP data files ({len(hilli_files)}):")
for f in hilli_files[:10]:
    print(f"  {f.name} ({f.stat().st_size/1e6:.2f} MB)")
sample_dl = hilli_data / "dl_PR4_v4.2_100Ax143A.fits"
with fits.open(sample_dl, memmap=True) as hdul:
    print(f"\nSample {sample_dl.name} HDUs:")
    for i, h in enumerate(hdul):
        print(f"  HDU {i}: name={h.name!r} shape={h.data.shape if h.data is not None else None} header_keys={list(h.header.keys())[:10]}")
        if h.data is not None and h.data.ndim == 2:
            print(f"    row0[:5]={h.data[0, :5]}, finite={np.all(np.isfinite(h.data))}")
            # check header for field names
            for k, v in h.header.items():
                if any(w in str(k).upper() or w in str(v).upper() for w in ["TT", "TE", "EE", "BB", "EB", "TB", "LMIN", "LMAX", "MODE", "SPEC", "COL"]):
                    print(f"    hdr {k} = {v}")

hilli_fg = DATA_ROOT / "planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/foregrounds"
for f in sorted(hilli_fg.glob("DUST*.txt")):
    with open(f) as fh:
        l1 = fh.readline().rstrip()
        l2 = fh.readline().rstrip()
    arr = np.loadtxt(f)
    print(f"  FG {f.name}: shape={arr.shape} | l1={l1[:80]} | l2={l2[:80]}")

print("\n=== 3. INSPECT PLANCK COMMANDER NSIDE=256 DUST TEMPLATE ===")
dust_path = DATA_ROOT / "dust_templates/COM_CompMap_dust-commander_0256_R2.00.fits"
with fits.open(dust_path, memmap=True) as hdul:
    print(f"Commander dust HDUs: {len(hdul)}")
    for i, h in enumerate(hdul):
        cols = list(h.columns.names) if hasattr(h, "columns") and h.columns is not None else None
        units = [c.unit for c in h.columns] if hasattr(h, "columns") and h.columns is not None else None
        print(f"  HDU {i}: name={h.name!r} NSIDE={h.header.get('NSIDE')} ORDERING={h.header.get('ORDERING')} COORDSYS={h.header.get('COORDSYS')} cols={cols} units={units}")

print("\n=== 4. INSPECT PLANCK PR4 LOLLIPOP MASKS ===")
for fn in ["mask_PR4_Lollipop_ns16.fits", "mask_PR4_Lollipop_ns512.fits"]:
    with fits.open(DATA_ROOT / "planck_pr4" / fn, memmap=True) as hdul:
        m = np.asarray(hdul[1].data.field(0), dtype=np.float64).ravel()
        print(f"  {fn}: NSIDE={hdul[1].header.get('NSIDE')} ORDERING={hdul[1].header.get('ORDERING')} len={len(m)} f_sky_mean={m.mean():.4f} f_sky_w2={(m**2).mean():.4f}")
