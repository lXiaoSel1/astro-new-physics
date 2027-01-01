import json
import os
import numpy as np
from astropy.io import fits

BASE_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism"
DATA_DIR = os.path.join(BASE_DIR, "data")

out = {}

# 1. Inspect both H1821+643 cleaned event files (px1000 & px5000)
for tag, fn in [
    ("px1000", "xa201030010rsl_p0px1000_cl.evt.gz"),
    ("px5000", "xa201030010rsl_p0px5000_cl.evt.gz"),
]:
    path = os.path.join(DATA_DIR, fn)
    with fits.open(path) as hdul:
        print(f"\n=== EVENT FILE {tag}: {fn} ===")
        for i, h in enumerate(hdul):
            print(f"  HDU {i}: {h.name} | shape={h.data.shape if h.data is not None else None}")
        hdr = hdul["EVENTS"].header
        data = hdul["EVENTS"].data
        exp = float(hdr.get("EXPOSURE", np.nan))
        ontime = float(hdr.get("ONTIME", np.nan))
        obj = hdr.get("OBJECT", "")
        ra_obj = hdr.get("RA_OBJ", np.nan)
        dec_obj = hdr.get("DEC_OBJ", np.nan)
        date_obs = hdr.get("DATE-OBS", "")
        date_end = hdr.get("DATE-END", "")
        tlm = hdr.get("DATAMODE", "")
        print(f"  OBJECT={obj} | EXPOSURE={exp:.1f} s ({exp/1e3:.2f} ks) | ONTIME={ontime:.1f} s | {date_obs} -> {date_end}")
        print(f"  Columns: {data.columns.names[:25]}")
        pi = np.asarray(data["PI"], dtype=np.float64)
        itype = np.asarray(data["ITYPE"], dtype=np.int32)
        pixel = np.asarray(data["PIXEL"], dtype=np.int32)
        # XRISM Resolve PI: 0.5 eV per channel (PI=0..59999 -> 0..30 keV)
        E_keV = pi * 0.5e-3
        # Check pixel 12 presence
        n_pix12 = int(np.sum(pixel == 12))
        sci = (pixel != 12) & (pi >= 0)
        # Check ITYPE distribution (0=Hp, 1=Mp, 2=Ms, 3=Lp, 4=Ls)
        grade_counts = {int(g): int(np.sum(sci & (itype == g))) for g in range(6)}
        print(f"  Total rows={len(pi)} | pix12={n_pix12} | science_by_ITYPE(0=Hp,1=Mp,2=Ms,3=Lp,4=Ls)={grade_counts}")

        bands = [
            ("1.5-1.8", 1.5, 1.8),
            ("1.8-2.2", 1.8, 2.2),
            ("2.2-3.5_AuM", 2.2, 3.5),
            ("3.5-5.0", 3.5, 5.0),
            ("5.0-10.0", 5.0, 10.0),
            ("2.0-10.0", 2.0, 10.0),
            ("3.5-10.0", 3.5, 10.0),
            ("10.0-12.0", 10.0, 12.0),
        ]
        res_bands = {}
        for gname, gmask in [
            ("Hp_only", sci & (itype == 0)),
            ("Hp+Mp", sci & np.isin(itype, [0, 1])),
            ("Hp+Mp+Ms", sci & np.isin(itype, [0, 1, 2])),
            ("All_grades", sci),
        ]:
            bc = {}
            for bname, elo, ehi in bands:
                bc[bname] = int(np.sum(gmask & (E_keV >= elo) & (E_keV < ehi)))
            res_bands[gname] = bc
            print(f"  [{gname:10s}] " + " | ".join(f"{k}:{v}" for k, v in bc.items()))

        # Check spatial distribution across pixels (which pixels contain the point source H1821+643!)
        in2_10 = sci & np.isin(itype, [0, 1]) & (E_keV >= 2.0) & (E_keV < 10.0)
        pix_hist = {int(p): int(np.sum(in2_10 & (pixel == p))) for p in range(36)}
        top_pix = sorted(pix_hist.items(), key=lambda x: x[1], reverse=True)[:10]
        print(f"  Top 10 pixels (Hp+Mp 2-10 keV): {top_pix}")

        out[tag] = {
            "object": obj,
            "exposure_s": exp,
            "ontime_s": ontime,
            "date_obs": date_obs,
            "date_end": date_end,
            "total_rows": len(pi),
            "n_pix12": n_pix12,
            "grade_counts": grade_counts,
            "bands": res_bands,
            "top_pixels_2_10": top_pix,
        }

# 2. Inspect official .pi.gz files (H1821+643 & Perseus C0/C1)
for tag, fn in [
    ("h1821_px1000_pi", "xa201030010rsl_p0px1000_src.pi.gz"),
    ("h1821_px5000_pi", "xa201030010rsl_p0px5000_src.pi.gz"),
    ("perseus_c1_pi",   "xa000156000rsl_p0px1000_src.pi.gz"),
    ("perseus_c0_pi",   "xa000155000rsl_p0px1000_src.pi.gz"),
]:
    path = os.path.join(DATA_DIR, fn)
    with fits.open(path) as hdul:
        hdr = hdul["SPECTRUM"].header
        d = hdul["SPECTRUM"].data
        ch = np.asarray(d["CHANNEL"], dtype=np.float64)
        cts = np.asarray(d["COUNTS"], dtype=np.float64)
        E = ch * 0.5e-3
        exp = float(hdr.get("EXPOSURE", np.nan))
        obj = hdr.get("OBJECT", "")
        c_18_22 = int(np.sum(cts[(E >= 1.8) & (E < 2.2)]))
        c_22_35 = int(np.sum(cts[(E >= 2.2) & (E < 3.5)]))
        c_35_50 = int(np.sum(cts[(E >= 3.5) & (E < 5.0)]))
        c_50_10 = int(np.sum(cts[(E >= 5.0) & (E < 10.0)]))
        c_20_10 = int(np.sum(cts[(E >= 2.0) & (E < 10.0)]))
        print(f"\n[PI {tag}] {obj} | EXP={exp/1e3:.2f} ks | 1.8-2.2:{c_18_22} | 2.2-3.5(AuM):{c_22_35} | 3.5-5.0:{c_35_50} | 5-10:{c_50_10} | TOTAL(2-10):{c_20_10}")
        out[tag] = {
            "object": obj, "exposure_ks": round(exp/1e3, 3),
            "c_18_22": c_18_22, "c_22_35": c_22_35, "c_35_50": c_35_50, "c_50_10": c_50_10, "c_20_10": c_20_10,
            "rate_2_10_cps": round(c_20_10 / exp, 4) if exp > 0 else None,
        }

# 3. Inspect official NASA XRISM GVC ARF & Gate Valve transmission!
arf_path = os.path.join(DATA_DIR, "rsl_pntsrc_GVC_2025.arf")
with fits.open(arf_path) as hdul:
    ad = hdul["SPECRESP"].data
    e_mid = 0.5 * (np.asarray(ad["ENERG_LO"], dtype=np.float64) + np.asarray(ad["ENERG_HI"], dtype=np.float64))
    area = np.asarray(ad["SPECRESP"], dtype=np.float64)
    print("\n=== OFFICIAL NASA rsl_pntsrc_GVC_2025.arf EFFECTIVE AREA (cm^2) ===")
    probes = [1.5, 1.8, 2.0, 2.2, 2.21, 2.5, 2.75, 3.0, 3.2, 3.4, 3.5, 4.0, 5.0, 6.0, 6.4, 7.0, 8.0, 9.0, 10.0, 12.0]
    arf_pts = {}
    for ep in probes:
        idx = int(np.argmin(np.abs(e_mid - ep)))
        arf_pts[str(ep)] = round(float(area[idx]), 2)
        print(f"  E={ep:5.2f} keV -> A_eff = {area[idx]:7.2f} cm^2")
    # Also find peak effective area & Au M-edge fractional drop
    a_215 = float(area[np.argmin(np.abs(e_mid - 2.15))])
    a_225 = float(area[np.argmin(np.abs(e_mid - 2.25))])
    a_max = float(np.max(area))
    e_max = float(e_mid[np.argmax(area)])
    print(f"  Peak A_eff = {a_max:.2f} cm^2 at E = {e_max:.3f} keV | Au M5 jump (2.15->2.25 keV): {a_215:.2f} -> {a_225:.2f} cm^2")
    out["arf_pntsrc_GVC_2025"] = {"points_cm2": arf_pts, "peak_cm2": round(a_max, 2), "peak_keV": round(e_max, 3)}

# Inspect CALDB gate valve transmission
gv_path = os.path.join(DATA_DIR, "xa_rsl_gatevalv_20190101v002.fits")
with fits.open(gv_path) as hdul:
    print("\n=== CALDB GATE VALVE FITS ===")
    for i, h in enumerate(hdul):
        print(f"  HDU {i}: {h.name} | cols={h.data.columns.names if h.data is not None and hasattr(h.data, 'columns') else None}")
    gd = hdul[1].data
    en = np.asarray(gd["ENERGY"], dtype=np.float64)
    # Check if energy in eV or keV
    if np.max(en) > 100:
        en_keV = en / 1e3
    else:
        en_keV = en
    tcol = [c for c in gd.columns.names if "TRAN" in c.upper()][0]
    tr = np.asarray(gd[tcol], dtype=np.float64)
    if tr.ndim > 1:
        tr = tr.mean(axis=1)
    gv_pts = {}
    for ep in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 3.5, 5.0, 7.0, 10.0]:
        idx = int(np.argmin(np.abs(en_keV - ep)))
        gv_pts[str(ep)] = round(float(tr[idx]), 4)
        print(f"  E={ep:4.1f} keV -> Be GV Transmission = {tr[idx]:.4f}")
    out["gate_valve_transmission"] = gv_pts

with open(os.path.join(BASE_DIR, "fits_counts_summary.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2)
print("\n[DONE] Saved fits_counts_summary.json")
