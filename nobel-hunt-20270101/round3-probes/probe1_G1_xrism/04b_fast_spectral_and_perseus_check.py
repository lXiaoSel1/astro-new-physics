import json
import os
import numpy as np
from astropy.io import fits
from scipy.interpolate import interp1d

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
DATA_DIR = os.path.join(BASE_DIR, "data")

# 1. Inspect exact fine structure of official NASA rsl_pntsrc_GVC_2025.arf across Au M-edges!
with fits.open(os.path.join(DATA_DIR, "rsl_pntsrc_GVC_2025.arf")) as hdul:
    ad = hdul["SPECRESP"].data
    e_lo = np.asarray(ad["ENERG_LO"], dtype=np.float64)
    e_hi = np.asarray(ad["ENERG_HI"], dtype=np.float64)
    em = 0.5 * (e_lo + e_hi)
    area = np.asarray(ad["SPECRESP"], dtype=np.float64)

AU_EDGES = [("Au_M5", 2.206), ("Au_M4", 2.291), ("Au_M3", 2.743), ("Au_M2", 3.148), ("Au_M1", 3.425)]
print("=== OFFICIAL NASA rsl_pntsrc_GVC_2025.arf JUMP AT GOLD M-EDGES ===")
au_jumps = {}
for name, E0 in AU_EDGES:
    a_bef = float(np.mean(area[(em >= E0 - 0.04) & (em < E0 - 0.005)]))
    a_aft = float(np.mean(area[(em > E0 + 0.005) & (em <= E0 + 0.04)]))
    drop_pct = 100.0 * (a_aft - a_bef) / a_bef
    au_jumps[name] = {"E_keV": E0, "A_before_cm2": round(a_bef, 2), "A_after_cm2": round(a_aft, 2), "step_pct": round(drop_pct, 2)}
    print(f"  {name} ({E0:.3f} keV): {a_bef:6.2f} -> {a_aft:6.2f} cm^2 (step = {drop_pct:+6.2f}%)")

# 2. Check REAL H1821+643 photon counts right across each Au M-edge (+-100 eV)!
with fits.open(os.path.join(DATA_DIR, "xa201030010rsl_p0px1000_cl.evt.gz")) as hdul:
    ev = hdul["EVENTS"].data
    pi = np.asarray(ev["PI"], dtype=np.float64)
    itype = np.asarray(ev["ITYPE"], dtype=np.int32)
    pixel = np.asarray(ev["PIXEL"], dtype=np.int32)
    EXP = float(hdul["EVENTS"].header["EXPOSURE"])
E_ev = pi * 0.5e-3
m_sci = (pixel != 12) & np.isin(itype, [0, 1]) & (pi >= 0)
E_sci = E_ev[m_sci]

arf_fn = interp1d(em, area, bounds_error=False, fill_value=0.0)
print("\n=== REAL H1821+643 FLUX RATIO ACROSS EACH Au M-EDGE (Data / ARF-normalized PL) ===")
au_data_check = {}
for name, E0 in AU_EDGES:
    c_bef = int(np.sum((E_sci >= E0 - 0.10) & (E_sci < E0)))
    c_aft = int(np.sum((E_sci >= E0) & (E_sci < E0 + 0.10)))
    # Expected ratio from ARF * E^-1.85
    eb = np.linspace(E0 - 0.10, E0, 50)
    ea = np.linspace(E0, E0 + 0.10, 50)
    exp_bef = float(np.mean(arf_fn(eb) * eb ** (-1.85)))
    exp_aft = float(np.mean(arf_fn(ea) * ea ** (-1.85)))
    obs_ratio = c_aft / max(c_bef, 1)
    mod_ratio = exp_aft / max(exp_bef, 1e-9)
    discrep_pct = 100.0 * (obs_ratio / mod_ratio - 1.0)
    err_pct = 100.0 * np.sqrt(1.0 / max(c_bef, 1) + 1.0 / max(c_aft, 1))
    au_data_check[name] = {
        "E_keV": E0, "cts_before_100eV": c_bef, "cts_after_100eV": c_aft,
        "obs_ratio": round(obs_ratio, 4), "arf_model_ratio": round(mod_ratio, 4),
        "discrepancy_pct": round(discrep_pct, 2), "poisson_err_pct": round(err_pct, 2),
        "z_sigma": round(discrep_pct / err_pct, 2),
    }
    print(f"  {name} ({E0:.3f} keV): cts {c_bef:4d} -> {c_aft:4d} | obs_rat={obs_ratio:.3f} vs ARF_mod={mod_ratio:.3f} | diff={discrep_pct:+6.2f}% +/- {err_pct:.2f}% ({discrep_pct/err_pct:+.2f} sig)")

# 3. Inspect REAL Perseus (000155000 CAL2 & 000156000 C1) line-to-continuum & continuum hardness (quantifying ICM dilution!)
print("\n=== REAL PERSEUS SPECTRA: ICM THERMAL LINE FOREST vs CONTINUUM ===")
pers_out = {}
for tag, fn in [("Perseus_000155000", "xa000155000rsl_p0px1000_src.pi.gz"), ("Perseus_000156000", "xa000156000rsl_p0px1000_src.pi.gz")]:
    with fits.open(os.path.join(DATA_DIR, fn)) as hdul:
        hdr = hdul["SPECTRUM"].header
        d = hdul["SPECTRUM"].data
        E = np.asarray(d["CHANNEL"], dtype=np.float64) * 0.5e-3
        cts = np.asarray(d["COUNTS"], dtype=np.float64)
        exp = float(hdr["EXPOSURE"])
    # Measure Fe XXV He-a complex at 6.55-6.64 keV (z=0.0176 -> 6.70/1.0176 = 6.584 keV) vs nearby continuum 6.0-6.4 keV
    c_fe25 = float(np.sum(cts[(E >= 6.52) & (E < 6.64)]))
    c_cont = float(np.sum(cts[(E >= 6.00) & (E < 6.40)]))  # 400 eV continuum
    # Expected continuum inside 120 eV Fe XXV band
    cont_120 = c_cont * (0.12 / 0.40)
    ew_fe25_eV = 120.0 * max(0.0, c_fe25 - cont_120) / max(cont_120, 1.0)
    # Pure ~4 keV thermal ICM (0.5 solar) has Fe XXV EW ~ 700-900 eV! If EW is reduced by dilution, f_AGN ~ 1 - EW_obs/EW_pure_ICM
    f_agn_est = max(0.0, 1.0 - ew_fe25_eV / 800.0)
    # Also check H1821+643 Fe XXV EW at 5.10-5.22 keV for direct contrast!
    pers_out[tag] = {
        "object": hdr.get("OBJECT", ""), "exp_ks": round(exp/1e3, 2),
        "c_fe25_120eV": int(c_fe25), "c_cont_400eV": int(c_cont),
        "EW_FeXXV_eV": round(ew_fe25_eV, 1),
        "implied_max_AGN_frac_at_6.5keV": round(f_agn_est, 3),
    }
    print(f"  {tag} ({hdr.get('OBJECT','')}, {exp/1e3:.1f} ks): FeXXV={int(c_fe25)} cts vs cont(120eV)={cont_120:.0f} -> EW={ew_fe25_eV:.0f} eV (pure 4keV ICM ~800 eV => AGN continuum frac <= {100*f_agn_est:.1f}%)")

# Direct contrast: H1821+643 Fe Ka (4.85-5.00) & Fe XXV (5.10-5.22) EW!
c_h_fe25 = int(np.sum((E_sci >= 5.10) & (E_sci < 5.22)))
c_h_feka = int(np.sum((E_sci >= 4.85) & (E_sci < 5.01)))
c_h_cont = int(np.sum((E_sci >= 4.40) & (E_sci < 4.80)))
ew_h_fe25 = 120.0 * max(0.0, c_h_fe25 - c_h_cont * (0.12 / 0.40)) / max(c_h_cont * (0.12 / 0.40), 1.0)
ew_h_feka = 160.0 * max(0.0, c_h_feka - c_h_cont * (0.16 / 0.40)) / max(c_h_cont * (0.16 / 0.40), 1.0)
print(f"  H1821+643 (283.7 ks): FeKa(4.93 keV) EW={ew_h_feka:.0f} eV | Cluster FeXXV(5.16 keV) EW={ew_h_fe25:.0f} eV => AGN continuum frac ~ {100*(1 - ew_h_fe25/800.0):.1f}%!")

with open(os.path.join(BASE_DIR, "au_edges_and_perseus_check.json"), "w", encoding="utf-8") as f:
    json.dump({"au_arf_jumps": au_jumps, "au_h1821_data_steps": au_data_check, "perseus_icm_check": pers_out, "h1821_ew": {"EW_FeKa_eV": round(ew_h_feka, 1), "EW_FeXXV_eV": round(ew_h_fe25, 1)}}, f, indent=2)
