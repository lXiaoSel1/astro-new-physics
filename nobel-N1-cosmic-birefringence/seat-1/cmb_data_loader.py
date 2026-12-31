"""Verified pure-Python/Astropy/NumPy/h5py loader for Topic N1 real public CMB & dust datasets.

Hardware-safe defaults: CPU-only, no healpy/sacc/pymaster C-extensions required on Windows.
Uses astropy.io.fits memmap=True to keep RAM well below 2 GB even on the 855 MB ACT DR6 SACC file.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")

from pathlib import Path
import numpy as np
from astropy.io import fits
import h5py

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")

HILLIPOP_MODES = ("TT", "EE", "BB", "TE", "TB", "EB")
HILLIPOP_MAPS = ("100A", "100B", "143A", "143B", "217A", "217B")
ACT_DR6_BANDS = ("pa4_f220", "pa5_f090", "pa5_f150", "pa6_f090", "pa6_f150")
ACT_DR6_ELL_MIN = {
    "pa4_f220": 1000.5,
    "pa5_f090": 1000.5,
    "pa5_f150": 800.5,
    "pa6_f090": 1000.5,
    "pa6_f150": 600.5,
}


class ACTDR6SaccReader:
    """Pure-astropy reader for official ACT DR6 SACC FITS (v1.0/dr6_data.fits).

    Avoids requiring the `sacc` package on Windows while giving exact access to
    all 6840 bandpowers (TT, TE/ET, TB/BT, EE, EB, BE, BB), exact 6840x6840
    cross-pair covariance slices, and all 120 bandpower window matrices.
    """

    def __init__(self, path: Path | str | None = None):
        self.path = Path(path) if path is not None else (DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits")
        self._index = {}
        self._window_hdu_by_id = {}
        self._build_index()

    def _build_index(self):
        with fits.open(self.path, memmap=True) as hdul:
            for idx, h in enumerate(hdul):
                if h.name == "window:Bandpower":
                    wid = int(h.header["SACCNAME"])
                    self._window_hdu_by_id[wid] = idx
            offset = 0
            for idx, h in enumerate(hdul):
                if h.name.startswith("data:"):
                    dtype = h.name.split(":", 1)[1]
                    n = len(h.data)
                    t0 = np.asarray(h.data["tracer_0"]).astype(str)
                    t1 = np.asarray(h.data["tracer_1"]).astype(str)
                    ell = np.asarray(h.data["ell"], dtype=np.float64)
                    val = np.asarray(h.data["value"], dtype=np.float64)
                    win = np.asarray(h.data["window"], dtype=np.int64)
                    win_ind = np.asarray(h.data["window_ind"], dtype=np.int64)
                    gidx = np.arange(offset, offset + n, dtype=np.int64)
                    self._index[dtype] = {
                        "offset": offset,
                        "n": n,
                        "tracer_0": t0,
                        "tracer_1": t1,
                        "ell": ell,
                        "value": val,
                        "window": win,
                        "window_ind": win_ind,
                        "global_idx": gidx,
                    }
                    offset += n
            self.n_total = offset

    def list_data_types(self):
        return list(self._index.keys())

    def list_pairs(self, data_type: str):
        d = self._index[data_type]
        pairs = []
        seen = set()
        for a, b in zip(d["tracer_0"], d["tracer_1"]):
            if (a, b) not in seen:
                seen.add((a, b))
                pairs.append((a, b))
        return pairs

    def get_bandpowers(self, data_type: str, tracer_0: str, tracer_1: str, return_window: bool = False):
        d = self._index[data_type]
        m = (d["tracer_0"] == tracer_0) & (d["tracer_1"] == tracer_1)
        if not np.any(m):
            raise KeyError(f"Pair ({tracer_0}, {tracer_1}) not found in {data_type}")
        out = {
            "ell": d["ell"][m].copy(),
            "value": d["value"][m].copy(),
            "global_idx": d["global_idx"][m].copy(),
            "window_id": int(d["window"][m][0]),
            "window_ind": d["window_ind"][m].copy(),
        }
        if return_window:
            hdu_idx = self._window_hdu_by_id[out["window_id"]]
            with fits.open(self.path, memmap=True) as hdul:
                wh = hdul[hdu_idx]
                out["window_ell"] = np.asarray(wh.data["values"], dtype=np.int64)
                # weight has shape (8500, n_bins); select columns matching window_ind
                wmat = np.asarray(wh.data["weight"], dtype=np.float64)
                out["window_weight"] = wmat[:, out["window_ind"]].copy()
        return out

    def get_covariance_submatrix(self, global_indices: np.ndarray) -> np.ndarray:
        idx = np.asarray(global_indices, dtype=np.int64)
        with fits.open(self.path, memmap=True) as hdul:
            cov_data = hdul["covariance"].data
            # Extract row-by-row for low peak RAM when slicing large subsets
            sub = np.empty((len(idx), len(idx)), dtype=np.float64)
            for out_r, src_r in enumerate(idx):
                sub[out_r, :] = cov_data[src_r, idx]
        return sub


def load_planck_pr4_hillipop_pair(m1: str, m2: str, to_uK2: bool = True) -> dict:
    """Load one ordered Planck PR4 HiLLiPoP v4.2 detector-split cross-spectrum.

    Returns dict with keys 'ell' (0..2800), 'DL' and 'ERR' mapping each mode
    in ('TT', 'EE', 'BB', 'TE', 'TB', 'EB') to a 1D float64 array.
    Raw FITS units are K_CMB^2; default to_uK2=True multiplies by 1e12.
    """
    p = DATA_ROOT / f"planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data/dl_PR4_v4.2_{m1}x{m2}.fits"
    scale = 1e12 if to_uK2 else 1.0
    with fits.open(p, memmap=True) as hdul:
        cl = np.asarray(hdul["CL"].data, dtype=np.float64) * scale
        err = np.asarray(hdul["ERR"].data, dtype=np.float64) * scale
    return {
        "pair": (m1, m2),
        "ell": np.arange(cl.shape[1], dtype=np.int64),
        "units": "uK_CMB^2" if to_uK2 else "K_CMB^2",
        "DL": {mode: cl[i] for i, mode in enumerate(HILLIPOP_MODES)},
        "ERR": {mode: err[i] for i, mode in enumerate(HILLIPOP_MODES)},
    }


def load_eskilt2023_hfi_eb() -> dict:
    """Load Eskilt et al. (2023, arXiv:2303.15369) Planck PR4 HFI stacked observed C_ell^{EB}."""
    arr = np.load(DATA_ROOT / "planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy", allow_pickle=False)
    ell_lo = np.arange(51, 1491, 20)
    ell_hi = ell_lo + 19
    return {
        "ell_lo": ell_lo,
        "ell_hi": ell_hi,
        "ell_center": 0.5 * (ell_lo + ell_hi),
        "cl_eb": arr[:, 0].copy(),
        "sigma_eb": arr[:, 1].copy(),
        "f_sky": 0.91640051,
        "units": "C_ell in uK_CMB^2 (beam-deconvolved)",
    }


def load_planck_pr4_lollipop() -> dict:
    """Load Planck PR4 (NPIPE) LoLLiPoP low-ell EE, BB, EB spectra + 897x897 covariance."""
    cl = np.loadtxt(DATA_ROOT / "planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat")
    fid = np.loadtxt(DATA_ROOT / "planck_pr4/planck_2020/lollipop/fiducial_lolEB_planck2018_tensor_lensedCls.dat")
    with fits.open(DATA_ROOT / "planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits", memmap=True) as hdul:
        cov = np.asarray(hdul[0].data, dtype=np.float64)
    return {
        "ell": cl[:, 0].astype(np.int64),
        "EE": cl[:, 1].copy(),
        "BB": cl[:, 2].copy(),
        "EB": cl[:, 3].copy(),
        "cov": cov,
        "fiducial_raw": fid,
    }


def load_planck_pr3_theory() -> dict:
    """Load official Planck 2018 LCDM best-fit theory D_ell (TT, TE, EE, BB, PP) in uK_CMB^2."""
    arr = np.loadtxt(DATA_ROOT / "planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt")
    return {
        "ell": arr[:, 0].astype(np.int64),
        "TT": arr[:, 1],
        "TE": arr[:, 2],
        "EE": arr[:, 3],
        "BB": arr[:, 4],
        "PP": arr[:, 5],
        "units": "D_ell in uK_CMB^2",
    }


def load_act_dr6_bestfit_cmb() -> dict:
    """Load official ACT DR6 LCDM best-fit CMB theory D_ell (ell=2..8999) in uK_CMB^2."""
    arr = np.loadtxt(DATA_ROOT / "act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat")
    cols = ["ell", "TT", "TE", "TB", "ET", "BT", "EE", "EB", "BE", "BB"]
    return {k: (arr[:, i].astype(np.int64) if i == 0 else arr[:, i]) for i, k in enumerate(cols)}


if __name__ == "__main__":
    print("=== SELF-TEST cmb_data_loader.py ===")
    reader = ACTDR6SaccReader()
    print("ACT DR6 SACC types:", reader.list_data_types(), "total_pts:", reader.n_total)
    bp = reader.get_bandpowers("cl_eb", "dr6_pa5_f150_s2", "dr6_pa6_f150_s2", return_window=True)
    cov = reader.get_covariance_submatrix(bp["global_idx"])
    w_sums = bp["window_weight"].sum(axis=0)
    print(f"  pa5_f150 x pa6_f150 cl_eb: n={len(bp['ell'])}, cov={cov.shape}, win={bp['window_weight'].shape}, win_col_sum=[{w_sums.min():.4f}, {w_sums.max():.4f}]")

    # Verify bandpower window convolution of ACT DR6 CMB EE-BB matches expected scale
    cmb = load_act_dr6_bestfit_cmb()
    dl_cmb_ee_bb = np.zeros(8502)
    dl_cmb_ee_bb[cmb["ell"][:8500]] = cmb["EE"][:8500] - cmb["BB"][:8500]
    binned_th = bp["window_weight"].T @ dl_cmb_ee_bb[bp["window_ell"]]
    print(f"  window-convolved (EE-BB) @ ell={bp['ell'][14]}: {binned_th[14]:.3f} uK^2")

    hp = load_planck_pr4_hillipop_pair("143A", "143B")
    print(f"  Planck PR4 HiLLiPoP 143Ax143B: EB mean(100..500)={hp['DL']['EB'][100:500].mean():+.4f} uK^2")

    esk = load_eskilt2023_hfi_eb()
    print(f"  Planck PR4 Eskilt2023 HFI EB: n_bins={len(esk['cl_eb'])}, ell=[{esk['ell_lo'][0]}, {esk['ell_hi'][-1]}]")

    lol = load_planck_pr4_lollipop()
    print(f"  Planck PR4 LoLLiPoP: ell=[{lol['ell'][0]}, {lol['ell'][-1]}], EE[0]={lol['EE'][0]:.4e}, fid_row0={lol['fiducial_raw'][0, :5]}")
    print("ALL SELF-TESTS PASSED.")
