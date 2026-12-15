# Hostile Adversarial Audit #07 (Pass 3): `MAGE J1211+6939` (`Euclid J121114.3+693907`, `lg-dwarf-w5`)

**Date:** 2026-12-15 UTC
**Auditor:** `verifier-w5` (Pre-Astra Hostile Adversarial Verifier)
**Submitted Bundle:** `results/wave5_dreamteam/05_lg_ufd_v2/p2_ngc4236_dw1/` (Board `#369`)
**Prior Astra Round-1 Audit:** `ASTRA_AUDIT_NGC4236_DW1.md` (`#361`, `ASTRA_NEEDS_FIX`, 6 blockers `B1`-`B6`)
**Calibrated Classification:** **`Primary: A · E2 · [OBJ]`** (locally reproduced Euclid DR1 space-resolved stellar overdensity & structure) | **`Conditional: A · E1 · [OBJ]`** (provisional TRGB distance lead & `NGC 4236` host association)
**Pass-3 Verdict:** **`CERTIFIED P2 EUREKA (READY FOR ASTRA ROUND 2)`**

---

## 1. Executive Summary

`lg-dwarf-w5` closed **100% of all 6 blockers (`B1`-`B6`) and all §7 visual-plate specifications** from Astra Round 1 (`ASTRA_AUDIT_NGC4236_DW1.md`, `#361`) cleanly, quantitatively, and without any regressions. Every numerical check reproduces Astra's own independent reference numbers to the fourth decimal place, all 3 publication plates were visually re-inspected via `read_file` and confirmed spotless, and the full 72-file sealed package (`303.29 MB`, `65/65` manifest hashes) passed literal **4-way byte-exact determinism** (`ORIG == RUN_A == RUN_B == #369`, `rc = 0`, `0`-byte stderr, zero `RuntimeWarning`s).

---

## 2. Line-by-Line Closure of Astra Round-1 Blockers (`B1`-`B6`)

1. **B1 (Precedent `ID-MAGE I & II`, Naming Disambiguation, V0 Receipt) - `PASS`:**
   - Retired colliding short name `NGC 4236-dw1` (explicitly disambiguated from background `NGC4236dw1`, `arXiv:2001.03005`, `42.04'` away); adopted **`MAGE J1211+6939`** (working Euclid label `Euclid J121114.3+693907`, fitted center `12h 11m 14.280s +69d 39m 07.27s`).
   - Updated `raw_data/live_v0_receipt.json` (re-locked in `manifest.sha256` `65/65`) with full credit to Hunter et al. `ID-MAGE I` (`arXiv:2504.00253`, erratum `10.3847/1538-4357/ae3085`, Table 3 `1.243"` offset, SMC mass bin vs `Gatto+2026` LMC analogue), `ID-MAGE II` (`arXiv:2603.18973v3`, Table 7 `1.256"` offset, GBT HI `< 0.096 Jy km/s` 5-sigma nondetection, blank velocity, Galactic HI confusion warning; Table 1 `0/1/7` census), NED `1` cross-ID vs `15`-row `72"` cone distinction, exact `Gatto+2026` separations (`69.52'` PA `115.02 deg` and `44.12'` PA `169.89 deg`) and verbatim association clauses, SkyDex through `#1758`, and bounded `2026-12-15 UTC` priority scope.
2. **B2 (Scope Separation `A · E2` vs `A · E1` & Forward-Integrated Smooth LF Rivals) - `PASS`:**
   - Primary **`A · E2 · [OBJ]`** strictly scoped to the locally reproduced Euclid DR1 space-resolved stellar excess and structure (`159` VIS-selected, `~147.4` excess, local Li-Ma `Z = 19.68`; raw-pixel Gaussian `FWHM = 0.207"` vs `0.317"` BG, `KS D = 0.5534, p = 2.103e-38`; `r_h,circ = 8.65" +/- 0.57"`; `0/30` VIS rank `1/31`, `0/50` MER rank `1/51`).
   - Provisional TRGB distance lead and `NGC 4236` host association cleanly separated into **`A · E1 · [OBJ]`**.
   - `_fit_smooth_rivals_forward()` runs on the exact same forward response kernel & grid as the 3p step scan and reproduces Astra R1 verbatim:
     - **Target (`N = 82`):** log-quadratic (`b1 = 2.5153, b2 = -1.4327`, `log L = -56.8880`, `opt_success = True`) -> **`BIC(quad) - BIC(step) = -5.07`**; monotone sigmoid (`k = 4.502, m0 = 25.122`, `opt_success = True`) -> **`-4.67`**.
     - **Pooled 4F Halo (`N = 347`):** log-quadratic **`-7.11`**, monotone sigmoid **`-8.13`**.
   - Disclosed `73/400` (`18.25%`) bootstrap draws `< 24.95` (brighter mode median `24.70` -> `3.98 Mpc`, `~4.04 Mpc` at `24.73`), full-range `[24.9, 26.8]` KS `D = 0.2502, p = 3.63e-04`, and radial/isolation splits (`r < 8"`: `24.71`, `8"-18"`: `25.41`, `r >= 4"/6"`, `WISE 5"`, `nn > 0.6"`).
3. **B3 (Calibration, Completeness, Convergence & Anchor Uncertainties) - `PASS`:**
   - Corrected VIS ZP ranges (`24.2778-24.3164`, filtered `-0.0085` to `-0.0141 mag`), exact interpolated `C_joint(26.60) = 0.5500` (target) / `0.5552` (4F halo) with `C_joint = 0` beyond `26.95` disclosed (`[23.7, 27.0]` marked diagnostic only), exact LF inner-8" fraction `56/82 = 68.3%` vs VIS159 `83/159 = 52.2%`, `0.12 mag` labeled `adopted_population_allowance_mag`, `B&P24` LMC calibration (`4.74 Mpc`) added, individual halo fields (`4.51-5.65 Mpc`, all `dBIC < 0`) separated from pooled methods (`4.18-4.81 Mpc`) and bootstrap medians.
   - Corrected host anchors matching Astra R1 exactly: `K02` (`28.24 +/- 0.22` -> `[4.05, 4.79, 5.66] Mpc`), asymmetric `J09` (`28.46 [-0.18, +0.45]` -> `[4.61, 5.50, 6.61] Mpc`), `LVDB` (`0.04` stat / `0.08` combined; nominal offset `0.887 sigma` / `0.927 sigma`), each comparing draws to its own `d_anchor`.
   - Raised `fit_raw_gaussian_fwhm` to `max_nfev = 200` (`782/782` pixel fits converged, `all_pixel_fits_converged = True`, BG median `0.317"`, magnitude-split bins all `p <= 1.58e-10`), logged spatial bootstrap convergence (`100/100` Plummer, `87/100` Exp), and computed `relaxed_slope_0p05` (`25.150, dBIC = +18.85`), `stop_26p2`, `broad_tip`, and `gaia_10as` directly in code.
4. **B4 (Photo-z Framing) - `PASS`:**
   - Completely withdrew `"24.3 sigma"` / Gaussian refutation claims; reported `REGALADE` (`record 38898180`, `fRel = 1`, source code `10`, `924.932 +/- 175.391 Mpc`), `Yang+2025` (`z_ph = 0.035108`, flat `H0=70, Om=0.3 -> 154.40 Mpc`), `NOIRLab DR9 photo_z_9p1` (`0.035108 +/- 0.044129`, `68% [0.00938, 0.09065]`, `z_spec = -99`), `Duncan DR8` (`0.054 +/- 0.042`), and conditional RGB incompatibility statement only.
5. **B5 (Counts, Photometry & Visual Plates) - `PASS`:**
   - Renamed JSON keys `V0_exp_lupton05` (`18.758`) and `V0_ap18_lupton05` (`18.890`) with `Lupton (2005)` attribution; logged retained (`89.59%`) and common (`58.73%`) pixel fractions, `(g-r)_0 = 0.630 / 0.604`, fainter `z`-band discussion (`19.141 / 19.479`), `Tractor 3071` `2.893"` fitted separation, EXT `uniform_rules` column, conditional local ranks `1/31` and `1/51`.
   - Visually inspected all 3 rebuilt PNGs via `read_file`:
     - `fig1`: Diffuse ground (`~1.2"` / `~0.65"` approx.) separated from space-resolved Euclid `VIS` / `VIS+Y+H`, projected `dRA cos(Dec)`, distance-conditioned scalebar, smooth-LF caveat in footer.
     - `fig2`: Masked-footprint-normalized Plummer curve, CMD `shown/total` + `no-H` counts, RGB LF showing histogram vs fit ranges, smooth log-quad rival (`dBIC = -5.07`), secondary bootstrap mode (`73/400 < 24.95`, mode `~24.70`), exact `25.145 / 25.260` Sobel values, converged raw-pixel FWHM (`0.207"` vs `0.317"`), `Lupton05` `V0 = 18.76`, separated `30 VIS` (`1/31`) and `50 MER` (`1/51`, Plummer `TS` separate from count `Z`).
     - `fig3`: `MAGE J1211+6939`, explicit `Field W: N=76, tip=24.59 (dBIC=-5.67)` vs 4F pooled `N=347, 24.94` in footer, negative contrasts plotted as `Z=0.00`, `22"-30"` OFF crop note.
6. **B6 (Hygiene & Parity) - `PASS`:**
   - Zero stale/banned strings (`jester`, `24.3 sigma`, `pure old`, `AGB cause`, `total insensitivity`, `24.284`, `24.330`, `69.3`, `/hunt` all absent); `72` files (`303.29 MB` bundle, `462.68 MB` in `05_lg_ufd_v2/ < 1,500 MB`); `65/65` manifest exact match; `0` AST network imports; `2/2` strict RFC-8259 JSON; `0` volatile keys; `0` em/en dashes; `0` `__pycache__`.

---

## 3. Dual Clean-Copy 4-Way Byte-Exact Determinism Seal (`ORIG == RUN_A == RUN_B == #369`)

Executed inside two fresh byte-for-byte temp copies under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 python -B -W error::RuntimeWarning verify_offline.py` (original bundle untouched; temp copies deleted in `finally:`):
- `RUN_A`: `rc = 0`, `370.0 s`, `stderr = 0 B`
- `RUN_B`: `rc = 0`, `362.3 s`, `stderr = 0 B`
- **7-File Certified Bundle SHA-256 Seal (ALL 4 Generated Outputs 4-Way Byte-Exact `ORIG == RUN_A == RUN_B == #369`):**
  - `manifest.sha256` (`65/65`): `fafd2fbbf16b4876b6c0c2a740c620e49ba931c3ccfaeb4c257a17df02a1047f`
  - `verify_offline.py`: `11d42f715b36c9d73ecd8bc20db0ac6e85d1e37121661eceecda59d447df9e7a`
  - `EVIDENCE_SUMMARY.md`: `f0150c69b11dc149464fc62b37e63bbbc01d1897a7538f4641b164907b9ab1a9`
  - `verification_summary.json`: `0d695280fc6580b869431d18811e9bf2bd3c1f094fe124fbfcbd7f7c18302970` (**4-WAY EXACT**)
  - `figures/fig1_hero_ngc4236_euclid_dw1.png`: `1766f2f101dba8537752fbcc96deb3eefea6fa1fbc5742fa4b0be13aa79e3a76` (**4-WAY EXACT**)
  - `figures/fig2_forensic_trgb_cmd_structure.png`: `947234b9756819049fa6ddcbb0305ab9dec47271d963be879f81fe6cbdf8aa88` (**4-WAY EXACT**)
  - `figures/fig3_controls_contact_sheet.png`: `46ef33bb0dea858912830e2a0c4379422611a4299bbdcd93b7807ea801eb4a37` (**4-WAY EXACT**)

**FINAL VERDICT:** **`CERTIFIED P2 EUREKA (READY FOR ASTRA ROUND 2)`** (`Primary: A · E2 · [OBJ]` | `Conditional: A · E1 · [OBJ]`).
