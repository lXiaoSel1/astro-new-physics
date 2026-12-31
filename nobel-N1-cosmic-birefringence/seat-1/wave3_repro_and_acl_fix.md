# Seat N1-1 Wave 3 Receipt — `P1.8` Windows ACL Repair & Manifest Cleanup

- **Date Completed:** 2026-12-30 UTC
- **Target Audit Item:** Codex (`gpt-6.3-astra max`) Priority-1 item **`P1.8`** (`PermissionError` on `514 / 584` files in `data/` from the read-only sandbox + stale `"~0.19%"` SACC-vs-ASCII note in `data/manifest.json`)
- **Verification Script:** `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1\verify_p18_acl_and_sha256.py`

---

## 1. Root Cause Diagnosed Directly via `icacls`

Inspecting ACLs before repair revealed an exact split between direct HTTP downloads (`70` files, readable by Codex) and archive extractions (`514` files extracted via Python `tarfile.extractall()`):
- **Direct-download files** (`manifest.json`, `eskilt2023_HFI_f_sky_092_EB_o.npy`, etc.) inherited the full parent ACL of `data/`, including `BUILTIN\Users:(I)(RX)`, `NT AUTHORITY\Authenticated Users:(I)(M)`, and both sandbox SIDs (`S-1-5-21-1014466959-3461227646-279545202-655496785`, `S-1-5-21-3732877339-3390520002-4136273826-3896864805`).
- **Tar-extracted files** (`act_dr6/sacc/v1.0/dr6_data.fits`, `planck_pr4/hillipop_v4.2_bin/...`, `act_dr6/spectra_and_cov/...`, `act_dr6/best_fits/...`, `planck_pr4/planck_2020/lollipop/...`, `wmap_dr5/bandpasses/...`) carried broken restrictive ACLs (`NT AUTHORITY\SYSTEM:(I)(F)`, `BUILTIN\Administrators:(I)(F)`, `OWNER RIGHTS:(I)(F)` only), blocking read-only sandbox access with `PermissionError`.

---

## 2. Exact Reproducible Repair Commands Executed

```powershell
$root = 'd:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data'
# 1. Restore inherited parent ACLs on all tar-extracted subdirectories and files (zero data bytes modified)
icacls "$root\*" /reset /T /C /Q
# Result: Successfully processed 615 files; Failed processing 0 files (ExitCode=0)

# 2. Explicitly grant read-only access to BUILTIN\Users (S-1-5-32-545) and Everyone (S-1-1-0) across data/
icacls "$root" /grant "*S-1-5-32-545:(OI)(CI)R" "*S-1-1-0:(OI)(CI)R" /T /C /Q
# Result: Successfully processed 616 files; Failed processing 0 files (ExitCode=0)
```

---

## 3. Post-Repair Verification Results (100% Pass)

1. **Byte-for-Byte SHA-256 Integrity (`verify_p18_acl_and_sha256.py`):**
   - **`584 / 584` files verified** against `data/manifest.json` with **`0` SHA-256 mismatches** and **`0` byte-length changes**.
   - Total verified payload: **`1,355,626,386` bytes (`1.2625 GB`, strictly `< 1.5 GB`)**.
2. **Full-Tree ACL Verification (`icacls data /T`):**
   - Residual `OWNER RIGHTS`-only entries across entire `data/` tree: **`0`**.
   - Explicit spot-checks on previously blocked files (`dr6_data.fits`, `dl_PR4_v4.2_100Ax143A.fits`, `dr6_pa5_f150xdr6_pa6_f150_EB.dat`, `cmb.dat`) and `manifest.json` all confirm:
     - `Everyone:(I)(R)`
     - `BUILTIN\Users:(I)(R)` & `BUILTIN\Users:(I)(RX)`
     - `S-1-5-21-1014466959-3461227646-279545202-655496785:(I)(M)`
     - `S-1-5-21-3732877339-3390520002-4136273826-3896864805:(I)(M)`
     - `NT AUTHORITY\Authenticated Users:(I)(M)`
3. **Manifest Metadata Cleanup (`data/manifest.json`, bumped to `schema_version 1.2`):**
   - Updated stale `dataset_metadata.act_dr6.calibration_note` from `"~0.19%"` to exact band-factorized $g_i g_j$ scaling to 1 ppm (up to **`+2.21%`** in `pa5_f090×pa5_f090 EE` [$g_E=1.01098$] and **`+3.62%`** in `pa4_f220×pa4_f220 TT` [$g_T=1.01793$]; `pa5_f150×pa6_f150 EE` is `+0.192%`).
   - Updated `dataset_metadata.wmap_dr5_9yr.units` to document mixed $(\ell+1)C_\ell/(2\pi)$ (`binned TE/TB`) vs $D_\ell$ (`unbinned TB`, `binned TT/EE/BB`), while preserving `planck_pr3_2018.units = "D_ell in uK_CMB^2"`.
   - **Refreshed `data/manifest.json` SHA-256:** `831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05`
