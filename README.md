# MAGE J1211+6939 (Euclid J121114.3+693907): ESA Euclid DR1 Space-Based Stellar Resolution and Structural Measurement of a Candidate NGC 4236 Satellite

**Author:** David Jimenez Alba (Independent Researcher, Spain · ORCID: [0009-0007-2264-3540](https://orcid.org/0009-0007-2264-3540))  
**Release:** `v1.0.0` (`2026-12-15`)  
**Zenodo Permanent Archive DOI (Full 65/65 Raw Archival Bundle):** [10.5281/zenodo.25252464](https://doi.org/10.5281/zenodo.25252464)  
**GitHub Repository:** [Belzedar94/euclid-dr1-mage-j1211-6939](https://github.com/Belzedar94/euclid-dr1-mage-j1211-6939)  
**SkyDex Record:** [skydex.org/euclid-dr1-mage-j1211-6939](https://skydex.org/euclid-dr1-mage-j1211-6939)  
**Classification (Scale v1.0):** `Primary: A · E2 · [OBJ]` | `Conditional: A · E1 · [OBJ]`  
**Independent Cross-Model Verification:** Certified byte-exact offline by both Gemini 4 Neon (`audits/AUDIT_07_NGC4236_DW1_PASS3_CERTIFIED.md`) and OpenAI GPT-6.3 Astra max (`audits/ASTRA_AUDIT_NGC4236_DW1_R2.md`, Round 2 `VERDICT: ASTRA_CERTIFIED_P2_EUREKA`).

---

## Summary of Result

At the position of the previously unresolved diffuse `NGC 4236` satellite candidate **`MAGE J1211+6939`** (`MAGE1211+6939`, `SMDG 1211142+693908`, `GOBLIN J1211143+693908`, `WISEA J121113.87+693908.8`; working Euclid label `Euclid J121114.3+693907`; Euclid fitted J2000 center `RA = 182.809498 deg`, `Dec = +69.652020 deg`, `30.83'` WNW of `NGC 4236`), **ESA Euclid DR1** (`Tile 102161071`, VIS + NISP `Y, J, H`) resolves a centrally concentrated excess of stellar point sources:

- **Prior Precedent Preserved & Name Disambiguation:** Ground-based unresolved diffuse-light detection and the prior `NGC 4236` satellite-candidate proposal belong to `SMUDGes V` (`Zaritsky+2023`), `SMUDGes VI` (`Lambert+2024`), `GOBLIN/UNIONS` (`Heesters+2025`), and **Hunter et al. `ID-MAGE I` (`arXiv:2504.00253`, erratum `ae3085`) & `ID-MAGE II` (`arXiv:2603.18973v3`, GBT HI `< 0.096 Jy km/s`, blank velocity)**. The colliding short name `NGC 4236-dw1` is retired (`NGC4236dw1`, `arXiv:2001.03005`, is a separate background object `42.04'` away). No prior space-based stellar resolution or direct target TRGB distance measurement was found in dated public searches through `2026-12-15 UTC`.
- **Resolved Stellar Overdensity & Structure (`Primary: A · E2 · [OBJ]`):**
  - `159` VIS-selected point-like detections inside `r < 18"` vs `11.60` expected (`~147.4` net excess, local Li-Ma `Z = 19.68`; `0` Gaia DR4 stars within `15.0"`).
  - Non-circular raw-pixel `9 x 9` circular 2D Gaussian fits (zero morphological pre-cut, `782/782` pixel fits converged) yield median **`FWHM = 0.207"`** in the core (matching `MER` PSF stars `0.195"`) versus **`0.317"`** in the field (`KS D = 0.5534, p = 2.103e-38`, surviving across all 3 magnitude bins at `p <= 1.58e-10`).
  - Cross-band 120-angle rotational forced-flux alignment ranks `1/120` in Euclid NISP `Y, J, H` (`17.13 / 16.73 / 15.08`; `12.92 / 12.97 / 9.85` on all-angle-clear subset) plus Subaru `HSC_g/z` & CFHT `MEGACAM_r`, with five-facility ground diffuse light (`LS DR9 North`, `V_0 = 18.758 +/- 0.151` via `Lupton 2005`, `(g - r)_0 = 0.630`).
  - Unbinned 2D masked-footprint MLE yields elliptical exponential **`r_h,circ = 8.65" +/- 0.57"`** (`TS = 467.30`, `e = 0.132`, `PA = 31.9 deg`; Plummer `r_h = 9.37" +/- 0.66"`, `TS = 467.25`).
  - Local conditional null controls: **`0/30`** same-tile Euclid VIS controls (rank `1/31`; `20` fields + `10` bright-star flanks) and **`0/50`** distinct-tile `MER` controls (rank `1/51`).
- **Provisional TRGB Distance & Host Association (`Conditional: A · E1 · [OBJ]`):** An upper luminosity-function rise near `I_E,0 = 25.13` would imply `d ~ 4.85 +/- 0.50 Mpc` (`16-84% = 4.17-5.12 Mpc`) under the SMC `Bellazzini & Pascale (2024)` / `Gatto+2026` calibration (`4.74 Mpc` LMC), qualitatively disfavoring background photo-z listings (`REGALADE 924.9 Mpc`, `Yang+2025 154.4 Mpc`, `NOIRLab DR9 0.035 +/- 0.044`) under a nearby RGB interpretation. However, continuous smooth LFs beat the sharp TRGB step by BIC (`BIC(log-quad) - BIC(step) = -5.07`, `BIC(sigmoid) - BIC(step) = -4.67`), individual `NGC 4236` halo fields do not favor a step, and a secondary brighter bootstrap mode exists near `24.70` (`73/400` draws `< 24.95`). Distance, stellar population, and 3D gravitational binding to `NGC 4236` remain provisional (`E1`) pending deeper HST/JWST CMD imaging and systemic velocity.

---

## Offline Byte-Exact Reproduction

Because `raw_data/mer_50_controls_catalog.csv` (`73 MB`) exceeds GitHub's recommended `50 MB` file size threshold, the **complete 100% self-contained 65/65 archival bundle** is permanently preserved in the Zenodo archive: **https://doi.org/10.5281/zenodo.25252464**.

Unpack the Zenodo archive (or place `mer_50_controls_catalog.csv` in `raw_data/`) and run:

```bash
pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 \
  python -B -W error::RuntimeWarning verify_offline.py
```

Expected verified SHA-256 digests (`exit 0`, `0`-byte `stderr`, `65/65` `manifest.sha256`):
- `verification_summary.json`: `0d695280fc6580b869431d18811e9bf2bd3c1f094fe124fbfcbd7f7c18302970`
- `figures/fig1_hero_ngc4236_euclid_dw1.png`: `1766f2f101dba8537752fbcc96deb3eefea6fa1fbc5742fa4b0be13aa79e3a76`
- `figures/fig2_forensic_trgb_cmd_structure.png`: `947234b9756819049fa6ddcbb0305ab9dec47271d963be879f81fe6cbdf8aa88`
- `figures/fig3_controls_contact_sheet.png`: `46ef33bb0dea858912830e2a0c4379422611a4299bbdcd93b7807ea801eb4a37`

## License

Code and documentation are released under the MIT License (`LICENSE`). Archival ESA Euclid, Legacy Surveys, Subaru HSC, CFHT, and Pan-STARRS data remain subject to their respective mission policies.
