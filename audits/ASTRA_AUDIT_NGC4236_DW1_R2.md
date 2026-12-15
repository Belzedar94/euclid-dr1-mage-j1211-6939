# MAGE J1211+6939 | Round 2 independent hostile referee audit

**Primary: A · E2 · [OBJ] | Conditional: A · E1 · [OBJ]**

**Decision on 2026-12-15 UTC.** I certify the revised P2 claim. At the position of a previously catalogued satellite candidate, Euclid DR1 resolves a centrally concentrated excess of stellar point sources. I recover **159 selected detections, 147.4 estimated excess and an exponential circularized half-number radius of 8.65″ ± 0.57″**. That is a useful new measurement of one known object. The data do not establish the membership of each detection, a unique TRGB, a secure distance or binding to NGC 4236.

**All six Round 1 blockers close for this narrower claim.** The strongest counterexample to the old distance claim survives. Two continuous luminosity functions outperform the step by BIC in both samples. A step at 25.13 mag would imply about 4.85 Mpc given the adopted calibration. Identifying that step remains an E1 hypothesis. The malformed digest in the Round 2 request is documented below.

| Round 1 issue | Decision | Decisive test |
|---|---|---|
| B1. Credit and priority | Closed | Corrected ID-MAGE tables identify the same object and report no systemic velocity. The two Gatto objects are distinct. |
| B2. Edge identification | Closed by scope | The continuous alternatives, brighter mode and radial dependence are disclosed. The distance has moved to E1. |
| B3. Calibration, errors and optimization | Closed for E2 | Independent injections and refits recover the revised numbers. Completing all stopped spatial fits leaves the quoted radius uncertainty unchanged at two decimals. |
| B4. Catalog distances | Closed | The new comparison is conditional on the stellar interpretation. No formal Gaussian rejection survives. |
| B5. Counts, photometry and plates | Closed | The two OFF regions, selection layers, Lupton calculation, masks, conditional ranks and three images agree at the precision relevant to the claim. |
| B6. Association and impact | Closed by scope | A projected companion at the assumed distance is plausible. Membership and binding remain A · E1. |

[Scale v1.0](../../../../DISCOVERY_CLASSIFICATION_SCALE.md) · [Round 1](ASTRA_AUDIT_NGC4236_DW1.md) · [Pass 3](../AUDIT_07_NGC4236_DW1_PASS3_CERTIFIED.md) · [Submitted bundle](../../05_lg_ufd_v2/p2_ngc4236_dw1/) · [Methods and reproducibility](ngc4236_dw1_review/round2/REPRODUCE.md) · [SHA-256 index](ngc4236_dw1_review/round2/review2.sha256)

## 1. Custody and literal replay

I read the scale first. The [active client configuration](ngc4236_dw1_review/round2/reviewer.json) records `gpt-6.3-astra` at `max` for this independent second filter. This is the local client selection. The scientific review is internal to the project. It confers no external replication, publication or priority reservation. No researcher was contacted.

I hashed all 72 submitted files before and after the replay and rechecked the source at the end. No source bytes changed during review. All 366 entries of the historical [Round 1 index](ngc4236_dw1_review/review.sha256) verified individually. Relative to that source inventory, 64 of 65 raw files are unchanged. The revised V0 receipt, manifest, verifier, summary JSON, evidence text and three PNGs account for the eight changed files. All seven Pass 3 file digests match. The [preflight](ngc4236_dw1_review/round2/preflight.json) also pins the scale, prior audit and Pass 3 report.

I staged only 65 raw files, `manifest.sha256` and `verify_offline.py` in the fresh [cold directory](ngc4236_dw1_review/round2/cold_mp6nunts/). The [initial inventory](ngc4236_dw1_review/round2/staged.json) has 67 files and no outputs. On Windows with project Python 3.12.0 I ran `OPENBLAS_NUM_THREADS=1 python -B -W error::RuntimeWarning verify_offline.py`, fixing OMP, MKL and NumExpr to one thread and PYTHONHASHSEED to zero. The [run record](ngc4236_dw1_review/round2/replay2.json) gives the environment and all comparisons.

- **65/65** unique raw paths and hashes verified independently and [at runtime](ngc4236_dw1_review/round2/stdout.bin). All staged input hashes survived. Exactly four files were generated. Exit **0**, [stderr](ngc4236_dw1_review/round2/stderr.bin) **0 bytes**, elapsed 384.93 s including staging and checks.
- Both submitted JSON files and their cold counterparts passed strict UTF-8 parsing, duplicate-key checks and finite-number checks. Zero NaN or Infinity tokens. Zero U+2013/U+2014 in all 21 source text files, zero bytecode caches and zero network imports among the 16 distinct modules identified by syntax-tree inspection. This checks the verifier source and local execution. No OS-level network isolation is claimed.
- **4/4 direct binary comparisons and 4/4 Pass 3 hashes pass. Only 3/4 request strings match literally.** The JSON string supplied in the request is `0d695280fc6580b869431d8811e9bf2bd3c1f094fe124fbfcbd7f7c18302970`. It has 63 hex characters. Inserting `1` at position 23, after `...9431d`, produces the independently measured digest below. The source, [evidence summary](../../05_lg_ufd_v2/p2_ngc4236_dw1/EVIDENCE_SUMMARY.md), Pass 3 and new output agree. I classify the mismatch as a transcription error in the request.

| Generated file | SHA-256 from the cold copy |
|---|---|
| `verification_summary.json` | `0d695280fc6580b869431d18811e9bf2bd3c1f094fe124fbfcbd7f7c18302970` |
| `figures/fig1_hero_ngc4236_euclid_dw1.png` | `1766f2f101dba8537752fbcc96deb3eefea6fa1fbc5742fa4b0be13aa79e3a76` |
| `figures/fig2_forensic_trgb_cmd_structure.png` | `947234b9756819049fa6ddcbb0305ab9dec47271d963be879f81fe6cbdf8aa88` |
| `figures/fig3_controls_contact_sheet.png` | `46ef33bb0dea858912830e2a0c4379422611a4299bbdcd93b7807ea801eb4a37` |

The science scripts reuse my independent Round 1 methods and read raw data. None imports the supplied verifier. A separate [reconciliation script](ngc4236_dw1_review/round2/crosscheck.py) compares results with the submitted JSON, archived tables and rendered plates. The [584 scalar comparisons](ngc4236_dw1_review/round2/crosscheck.json) passed their recorded tolerances. They include related quantities and rounding checks.

## 2. B1 | Identity, credit and the limit of priority

The fitted position (182.809498°, +69.652020°) gives 12h11m14.280s, +69°39′07.27″. **MAGE J1211+6939** is the established identifier. **Euclid J121114.3+693907** is an appropriate rounded working label. The initial SMDG center lies 0.762″ away. [NGC4236dw1](https://arxiv.org/pdf/2001.03005) at 12h16m14.3s +69°06′25″ is 42.038′ away. The colliding name is retired in the science text. Historical path names are harmless.

I checked the [revised receipt](../../05_lg_ufd_v2/p2_ngc4236_dw1/raw_data/live_v0_receipt.json) against the hash-verified [same-day archive responses](ngc4236_dw1_review/live/), re-parsed the printed rows and recomputed great-circle offsets. I also revisited the primary literature and refreshed the SkyDex PR search in Round 2. These checks distinguish the original catalog searches from the refresh.

- [Hunter et al., ID-MAGE I](https://arxiv.org/abs/2504.00253), [erratum](https://doi.org/10.3847/1538-4357/ae3085) and [corrected Table 3](https://content.cld.iop.org/journals/0004-637X/997/2/369/revision1/apjae3085t3_mrt.txt) give 12h11m14.14s +69°39′08.28″, offset **1.243″**, flag F, presumed host NGC 4236, g/r 19.1/18.5, b/a 0.94, Rₑ 6.5″, n 0.65 and assumed M_V −9.4 ± 0.3. The [corrected host table](https://content.cld.iop.org/journals/0004-637X/997/2/369/revision1/apjae3085t1_mrt.txt) uses the SMC bin. Gatto uses an LMC analogue convention.
- [ID-MAGE II v3, Table 7](https://arxiv.org/html/2603.18973v3#A2.T7) gives 182.8089°, +69.6523°, offset **1.256″**, category E, GBT H I 5σ upper limit 0.096 Jy km/s and a blank velocity. The row uses 4.31 Mpc for the host. Galactic H I confusion near zero velocity limits inference. [Table 1](https://arxiv.org/html/2603.18973v3#S2.T1) gives 0 confirmed, 1 high-likelihood and 7 extended candidates. Candidate status predates this work.
- [SMUDGes V](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/267/27), [VI](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/167/61) and [GOBLIN](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/699/A232) establish prior diffuse photometry. GOBLIN has Train 1 and SMUDGES provenance. These three, the two Hunter records and the three catalog entries in section 5 account for eight listings. They include reused imaging.
- [SIMBAD response](ngc4236_dw1_review/live/simbad.csv) identifies SMDG J1211142+693908, LSB, no redshift. The [72″ NED cone](ngc4236_dw1_review/live/nedall.csv) has 15 rows, one G-type cross-ID (WISEA J121113.87+693908.8, 2.635″), 14 untyped and zero redshifts. The WISE association is positional. [MAST](ngc4236_dw1_review/live/mast2.json) returned 18 records within 1′ with no HST/JWST observation in that result.

I matched [Gatto et al., Table 1](https://arxiv.org/html/2611.16025v1#S4.T1), [Table 2](https://arxiv.org/html/2611.16025v1#S4.T2) and the two exact clauses in [section 5.5](https://arxiv.org/html/2611.16025v1#S5.SS5). Angles below originate at MAGE J1211+6939, measured east of north.

| Euclid LVDw DR1 | Position in degrees | Separation, PA | From host | Published tip distance in Mpc | Verbatim clause |
|---|---|---|---|---|---|
| 10, MAGE1223+6908 | 185.7589, +69.1367 | 69.523′, 115.02° | 38.856′ | 4.49 (−0.32, +0.34) | “a candidate satellite of this galaxy” |
| 11, LEDA 166124 | 183.1684, +68.9277 | 44.121′, 169.89° | 38.813′ | 4.742 (−0.065, +0.088) | “its association with NGC 4236 is less secure” |

The same-day [arXiv records](ngc4236_dw1_review/live/arx_euclid.xml) include 63 Euclid dwarf/LSB results in the original query. The host, [ID-MAGE](ngc4236_dw1_review/live/arx_mage.xml) and [Carlin/Carlsten](ngc4236_dw1_review/live/arx_carlin.xml) queries returned 5, 3 and 33. Alias searches and relevant papers, Zenodo and DataCite yielded no matching prior space resolution or direct target TRGB. A zero here refers to relevant target results. The DataCite host query alone had five records. The [Round 2 PR-specific search](ngc4236_dw1_review/round2/github_prs.json) returned 25 recent [SkyDex PRs](https://github.com/macrogrants/skydex/pulls?q=is%3Apr+sort%3Acreated-desc) up to #1774, beyond the receipt's #1758. Nine alias, host and coordinate-fragment searches returned zero. I excluded a generic search that missed a positive control.

**Priority finding through 2026-12-15 UTC.** I found no pre-emption of the specific space-resolved observable or direct target tip measurement in the checked material. Earlier diffuse detection and satellite candidacy are firmly established. Unindexed work, different aliases and later submissions remain possible. No blanket “first” assurance follows.

## 3. B3 and B5 | Try to destroy the resolved excess

### Counts, morphology and contaminating sources

[Raw extraction](ngc4236_dw1_review/round2/pixels.py) starts from FITS pixels, WCS and MER calibration stars. I redetected local maxima on filtered VIS, measured aperture flux, concentration and ellipticity, and applied the survey mask and cuts independently. The [count layers](ngc4236_dw1_review/round2/counts.json) keep the 18″ aperture separate from the 32″ to 58″ background annulus.

| Selection | ON | Expected | Local Li-Ma Z |
|---|---:|---:|---:|
| All shape-selected | 167 | 13.00 | 19.89 |
| Baseline 24.8 to 27.6 mag, 6″ foreground mask | 159 | 11.60 | 19.68 |
| Baseline plus 0.20 ≤ (I_E − H_E)₀ ≤ 1.40 | 94 | 6.50 | 15.30 |
| Color-selected, 23.7 to 27.0 | 90 | 4.72 | 15.75 |
| Actual LF fit, 23.7 to 26.6 | 82 | 2.93 | 15.89 |

For the baseline, 91 OFF × 0.12745976 gives 11.5988 expected and 147.4012 excess. For the LF sample I recover 23 OFF. The bright SW Gaia source lies 15.628″ from the centroid. Removing the mask gives 166 candidates. Widening it to 10″ leaves 143 (Z 18.98). Excluding 3″ around Tractor 3071, whose **offset is 2.893″**, leaves 145 (18.62). Cutting the inner WISE location by 5″ gives 122 (16.74). Excluding both WISE positions by 6″ gives 109 (15.64). The two bright peaks at 22.81 and 23.99 mag merit separate scrutiny. Neither counts toward the 159.

I fit robust circular Gaussians to **raw 9×9 stamps before concentration or ellipticity cuts** in the comparison sample. The four reported groups have 254 central peaks, 285 background peaks, 6 MER stars and 237 MER galaxies. The 782 successful grouped fits represent **647 distinct detections** with overlapping reference sets. The [independent fits](ngc4236_dw1_review/round2/widths.csv) converged on all 647 at max_nfev 200. [Medians](ngc4236_dw1_review/round2/morph.json) in that order are 0.20660″, 0.31720″, 0.19543″ and 0.33577″. The old 0.314″ background value is superseded.

KS D = 0.55342, p = 2.103 × 10⁻³⁸. Splitting at 25.8 and 26.6 mag gives p = 3.75 × 10⁻¹⁴, 3.65 × 10⁻¹⁸ and 1.583 × 10⁻¹⁰. Median concentration is 0.629 versus 0.452, with about 79% of the background-subtracted excess meeting the concentration proxy. Ellipticity alone has p = 0.296. Noise, redetection, crowding and the small PSF reference limit individual classifications. An ordinary excess of extended galaxies gives a poor account of these compact profiles.

### Complementary bands and local controls

I recover 127/133/115 nominal Y/J/H detections above S/N 3, 100 in all three. The [120-angle tests](ngc4236_dw1_review/round2/rotation.json) use 128 positions and 39 always clear of masks. NISP full/clear contrasts are Y 17.13/12.92, J 16.73/12.97 and H 15.08/9.85, each rank 1/120. Re-masking at each angle gives HSC g 5.10, HSC z 4.69 and CFHT r 6.67, each rank 1. Clear-only values are 3.39, 2.42 and 5.65, ranks 1, **2** and 1. The shallower native LS g/r/z clear-only ranks are 10/4/21. Ground diffuse light is stronger evidence here than a claim of resolved stars in every band. Rotations reuse pixels. These contrasts have no independent Gaussian-tail interpretation.

| Local test | Target | Control result |
|---|---|---|
| [Same-tile VIS](ngc4236_dw1_review/round2/controls_vis.csv), 18″ ON, **22″ to 30″ OFF** | 159/24, expected 17.2073, Z 12.7058 | Maximum 1.316 among 10 bright-star flanks and 1.596 among 20 comparison fields. 0/30 equal or higher, rank 1/31. |
| [Distinct-tile MER](ngc4236_dw1_review/round2/controls_mer.csv), 4.2′ field, 0.4′ count aperture | 502 retained, 16/431, Z 4.1700, Plummer TS 15.6900 | Max Z 2.6670, max TS 10.7886. 0/50 reach the target on either metric, rank 1/51. |

I checked 376,090 unique MER rows, 50 distinct control tiles, b = 42.60° to 51.63°, no bit-512 rows and agreement with the flag counts. Recentring on the pre-fit SMDG position gives VIS 158/24, Z 12.618 and MER TS 15.912, Z 4.183. The high rank survives. Selecting the target, fitting its center, reusing one tile and the absence of a full parent-search replay limit any false-alarm statement to these local comparisons. The two ranks cannot be multiplied.

The stellar profiles, multiband positional agreement, mask tests and diffuse counterpart jointly disfavor a bright-star halo, cirrus structure, random foreground or an ordinary distant cluster as the whole explanation. Unresolved galaxies, foreground objects, blends and line-of-sight superposition remain possible contributors. No individual spectrum or purity fraction follows.

### Profile fits and stopped resamples

I fit 280 unbinned positions within 54″ against a uniform field. The [independent exponential fit](ngc4236_dw1_review/round2/structure.json) gives (182.80949833°, +69.65202003°), TS 467.302, major radius 9.2815″, q 0.86776, PA 31.88° and Rₑ√q = 8.6461″. Masking 3071 yields 8.4826″, TS 415.15. The circular Plummer fit gives 9.374″, TS 467.246 and 179.1 fitted sources versus 168.2 for the exponential. These are model amplitudes over a larger footprint. The two TS values establish very little preference between profiles. The radius is a projected tracer statistic, with radial completeness and profile systematics outside its bootstrap error.

Two adversarial numerical checks matter here.

1. The evidence heading calls the integration exact. The verifier samples every twelfth 0.1″ pixel, 6,285 nodes representing 9,050.4 arcsec². Summing **all 904,789 accepted pixel centers** gives 9,047.89 arcsec², TS 466.890 and 8.64956″. The change is 0.00348″. Describe this as numerical integration on a masked grid.
2. The [bootstrap rerun](ngc4236_dw1_review/round2/bootstrap_status.json) recovers 100/100 Plummer and 87/100 exponential convergences at the published limit, 91/100 exponential with the knot masked. The verifier includes stopped estimates in its scatter. The baseline SD is 0.57243″ across all runs and 0.55452″ among the 87 successes. I reran the same draws with a 4,000-iteration ceiling. **100/100 converged for each mask**, at most 680 and 986 iterations. SD became 0.57392″ and 0.61738″, still 0.57″ and 0.62″. A separate 160-draw resample gives about 0.64″. Use fully converged draws in a future release.

## 4. B2 and B3 | What the luminosity function can measure

### Calibration, response and crowding

The raw VIS zero points from 6/5/8/11/10 stars for target/W/E/SE/SW are 24.2884/24.3007/24.3164/24.2778/24.3036. The high-pass shifts span −0.0141 to −0.0085 mag. Target E(B−V) = 0.0115 and R_VIS = 2.15 give **A_IE = 0.024725 mag**. The map dispersion 0.0005 is only one part of the extinction uncertainty.

I repeated [2,400 paired VIS+H injections](ngc4236_dw1_review/round2/inject.py) in five fields at eight magnitudes, 60 trials per cell. I recover the following values from the [target trial rows](ngc4236_dw1_review/round2/injections_area_T.csv) and the four count-weighted halo fields.

| Input I_E,0 | Target joint | Halo joint | Target recovered minus input, mag | Target robust scatter, mag |
|---|---:|---:|---:|---:|
| 25.00 | 0.8833 | 0.9845 | +0.0138 | 0.0560 |
| 25.35 | 0.8167 | 0.9547 | +0.0041 | 0.0627 |
| 26.55 | 0.5833 | 0.5759 | −0.0055 | 0.1920 |
| 26.95 | 0.3167 | 0.4105 | −0.0209 | 0.1521 |

Linear interpolation of the tabulated response at 26.60 gives 0.549975 and 0.555227, reported correctly as 0.5500 and 0.5552. The assigned zero beyond true magnitude 26.95 truncates the scattering tail, including near the fit limit. The extension to observed 27.0 is diagnostic. The inner 8″ contain **56/82 = 68.3%** of fitted objects, **83/159 = 52.2%** of the wider VIS set and about 20% of the area-uniform design.

I reanalyzed the [7,200 independent Round 1 stress trials](ngc4236_dw1_review/round2/alternatives.json) through 27.55, requiring a joint match within 1.5 pixels and |Δm| < 0.5. At 26.55, strict recovery was 0.400 uniform, 0.317 exponential positions and 0.304 with broader colors and alternative flux normalization. The fitted steps remained 25.14, 25.12 and 25.14. Log-quadratic minus step BIC stayed negative at −2.60, −1.15 and −1.85. Spatial weighting, blends and the faint tail affect the response. None of these trials singles out a physical edge.

### Common-kernel rival test

I convolved trial LFs with the measured joint selection, median magnitude biases and Gaussian scatter, normalized on 23.7 to 26.6 and scanned the likelihood independently. [Forward scans and simulations](ngc4236_dw1_review/round2/lf.json) and [continuous fits](ngc4236_dw1_review/round2/rivals2.json) use the same observed grid for each comparison. With u = m − 25, the alternatives are exp(b₁u + b₂u²) and a monotone logistic function. The target log-quadratic coefficients are 2.51534 and −1.43276. I compared BIC = k ln N − 2 ln L.

| Sample | N | Best step, mag | Jump | TS vs one exponential | BIC(exp) − BIC(step) | BIC(quad) − BIC(step) | BIC(sigmoid) − BIC(step) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Target | 82 | 25.130 | 8.94 | 25.259 | +16.446 | **−5.070** | **−4.667** |
| Pooled halo | 347 | 24.940 | 2.45 | 12.661 | +0.962 | **−7.114** | **−8.128** |

Target log likelihoods are −69.8491 for one exponential, −57.2195 for the step, −56.8880 for the quadratic and −57.0896 for the sigmoid. The step slope hits 0.35. Relaxing to 0.05 returns 25.15 and +18.85 against one exponential, again on the boundary. The exact-grid sigmoid result supersedes the approximate Round 1 comparison. A jump has an unidentified location under zero amplitude, so I would not interpret these scores as Gaussian significances. In two 500-catalog simulations with the same scan, **0/500** single-exponential draws and **143/500** fitted smooth-quadratic draws reached the observed step TS. This conditional experiment identifies the importance of the null model.

| Change, using the original response unless specified | I_E,0 | BIC(exp) − BIC(step) |
|---|---:|---:|
| Search 24.0 to 26.4 / stop LF at 26.2 | 25.13 / 25.15 | +16.45 / +7.44 |
| Gaia 10″ / mask Tractor 3071 | 25.14 / 25.11 | +14.49 / +9.43 |
| Local field / high-pass zero points / narrower color | 25.13 / 25.13 / 25.15 | +16.64 / +17.86 / +13.78 |
| Inner 8″ / outer 8″ to 18″ (56 / 26) | 24.71 / 25.41 | +14.46 / +2.42 |
| Exclude inner 4″ / 6″ (62 / 44) | 25.27 / 25.39 | +8.69 / +0.68 |
| WISE 5″ / nearest neighbor >0.6″ (54 / 48) | 25.26 / 25.07 | +3.92 / +1.12 |

Even tripling the assumed field leaves a fitted rise near 25.12. Foreground alone appears insufficient. The radial changes, unknown AGB fraction, crowding, small numbers and smooth alternatives still undermine identification. Target/halo median colors change from 0.479/0.691 before the cut to 0.556/0.779 after it. The two-sample KS result is D 0.1802, p 0.0726 on 24.9 to 26.2 and D 0.2502, **p 0.000363** on 24.9 to 26.8. Different selection functions can contribute to this discrepancy.

### Absolute distance, differential estimates and host anchors

[Bellazzini & Pascale 2024, Table 2](https://arxiv.org/html/2406.04781#S3.T2) gives SMC −3.300 ± 0.052 and LMC −3.247 ± 0.050 mag. Using the rounded SMC value in [Gatto section 4.1](https://arxiv.org/html/2611.16025v1#S4.SS1) gives μ = 28.430, d = 4.8529 Mpc. LMC gives 4.7359 Mpc. I reproduced the [400 global rescans](ngc4236_dw1_review/round2/boot.csv). Tip SD 0.18114 mag and the rounded 0.05 calibration term give 0.188 mag in quadrature. Adding the bundle's **assumed** population allowance of 0.12 mag gives 0.22296 mag and a linearized 0.498 Mpc. The JSON key `adopted_population_allowance_mag` is appropriate.

Tip percentiles 16/50/84 are 24.72/25.13/25.19. **73/400 = 18.25%** of draws fall below 24.95, with median 24.70, or **3.981 Mpc**. The conditional distance percentiles 2.5/16/50/84/97.5 are 3.72/4.17/4.76/5.12/5.48 Mpc. The 4.85 Mpc optimum differs from the 4.76 Mpc median. The quoted uncertainty assumes the chosen population, transfer function and estimator. It excludes the uncertainty over whether a tip exists at this location.

At the [LVDB](https://github.com/apace7/local_volume_database/blob/main/data/dwarf_all.csv) anchor μ = 28.22, I recover the following **individual** halo checks in W/E/SE/SW order. Each uses the same target tip.

| Field | N | Tip | BIC(exp) − BIC(step) | Implied target Mpc |
|---|---:|---:|---:|---:|
| W | 76 | 24.59 | −5.67 | 5.65 |
| E | 75 | 25.08 | −3.40 | 4.51 |
| SE | 109 | 24.76 | −4.44 | 5.22 |
| SW | 87 | 24.96 | −1.06 | 4.76 |

The 0.217 mag field scatter and four negative scores make a weak empirical anchor. The **pooled** 347-star comparison yields the following distinct estimands. I recomputed the [additional bootstraps](ngc4236_dw1_review/round2/bootstrap_other.csv) using cumulative counts and magnitude sums for the sharp models and direct KDE gradients for Sobel.

| Method | Target / pooled tip | Direct Mpc at LVDB | 16 / median / 84, Mpc |
|---|---|---:|---|
| Weighted Sobel, bandwidth 0.10 | 25.145 / 25.260 | 4.178 | 3.91 / 4.35 / 5.49 |
| Sharp 4-parameter | 25.166 / 25.243 | 4.252 | 3.85 / 4.31 / 5.05 |
| Sharp 2-parameter | 24.734 / 24.784 | 4.305 | 3.96 / 4.55 / 5.23 |
| Forward 3-parameter | 25.130 / 24.940 | 4.808 | 4.11 / 4.78 / 5.46 |
| Fixed-slope forward, a = 0.6908 | 25.110 / 24.950 | 4.742 | Sensitivity only |

These values reproduce **4.18 to 4.81 Mpc** for pooled methods versus **4.51 to 5.65 Mpc** for individual fields. Direct sharp distances use tips rounded to 0.001 mag as in the bundle. Unrounded fits give 4.251 and 4.304 Mpc. The two sharp target scores are +17.93 and +11.56. A separately profiled 4-parameter jump gives amplitude 3.30 versus 3.27 with negligible change to tip or BIC. Unweighted Sobel gives 25.190/25.270. The fixed-slope target score is +17.54.

Reapplying the anchor distributions to the same differential draws gives the following [sensitivity results](ngc4236_dw1_review/round2/crosscheck.json).

| Anchor and adopted error, mag | 16 / median / 84, Mpc | Fraction within 500 kpc of that anchor |
|---|---|---:|
| LVDB 28.22 ± 0.08 combined | 4.11 / 4.78 / 5.46 | 48.75% |
| [Karachentsev 2002, Table 1](https://www.aanda.org/articles/aa/pdf/2002/07/aa1940.pdf#page=3), 28.24 ± 0.22 | 4.05 / 4.79 / 5.66 | 43.75% |
| [Jacobs 2009, row 76](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/138/332), 28.46 (−0.18, +0.45) | 4.61 / 5.50 / 6.61 | 35.75% |

K02's 0.22 is the published tip error used as a proxy. J09's [28.28, 28.91 bounds](ngc4236_dw1_review/live/jacobs_host.tsv) are approximated by scaling negative and positive normal deviates separately. The absolute-modulus difference from LVDB gives 0.887σ with combined 0.08 and 0.927σ with statistical 0.04. A ±0.12 mag differential shift gives medians 4.52 and 5.05 Mpc. These are descriptive checks. No binding probability follows.

## 5. B4 | Conditional catalog comparison

I read the source columns and recomputed the distances independently.

- [REGALADE record 38898180](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/706/A284) has z = 0.191809 ± 0.036372, fRel 1, source 10 and Dist 924.931763 Mpc. In the [returned row](ngc4236_dw1_review/live/regalade2.tsv), 175.391 Mpc is **e_DistInput**, while e_Dist is blank. The low-reliability photometric input cannot support a 24.3σ rejection.
- [Yang et al.](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/696/A130) report z_ph = 0.035108 without an individual error. Flat ΛCDM with H₀ = 70 and Ωₘ = 0.3 gives D_L = 154.399 Mpc. For DR9 object 3065, [NOIRLab photo_z_9p1](ngc4236_dw1_review/live/retry_photo_z_9p1.csv) has median 0.035108, SD 0.044129, central interval [0.00938, 0.09065] and z_spec = −99. [Duncan DR8 North](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=VII/292/north) row 289 gives 0.054 ± 0.042 with both quality flags zero. Shared imaging, deblending, and a compact neighbor limit independence.

If the stars belong to the diffuse source and trace ordinary RGB stars, μ = 35.943 and 39.831 imply apparent tips near **32.64 and 36.53 mag** before bandpass corrections. The mismatch with a rise near 25.1 is large. Using D_A = D_L/(1+z)², 8.65″ corresponds to **6.04 and 27.31 kpc**. The bundle's approximate 5.9 kpc for Yang is slightly low. That correction has no bearing on the conditional incompatibility. A projected background component is still allowed. The formal significance claim has been removed.

## 6. B5 | Diffuse photometry and prose parity

I remeasured the [LS DR9 North images](ngc4236_dw1_review/round2/lsphot.json) with 24 control apertures, minimum spacing 47.946″. Positive inverse variance covers 100% in all three bands within 18″. The science mask retains **89.5908%**. The intersection across target and 24 controls retains **58.7272%**.

| Band | Aperture m₀ | Exponential m₀ | Full / common contrast |
|---|---:|---:|---:|
| BASS g | 19.243 | 19.126 | 21.73 / 24.03 |
| BASS r | 18.639 | 18.496 | 15.28 / 17.80 |
| MzLS z | 19.479 | 19.141 | 5.36 / 5.87 |

The exponential/aperture colors are 0.630/0.604. The [Lupton 2005 transformation](https://classic.sdss.org/dr6/algorithms/sdssUBVRITransform.php#Lupton2005), V = g − 0.5784(g − r) − 0.0038, gives `V0_exp_lupton05` **18.758** and `V0_ap18_lupton05` **18.890**. It is an approximate stellar conversion applied to integrated colors. Control correlation 0.479 gives 0.0544 mag random error. Adding the 0.1320 aperture difference and 0.05 floor in quadrature gives 0.1513 mag. The z discrepancy against SMUDGes 18.26 and Tractor about 18.65 survives. Its sign is consistent with sky, mask or profile sensitivity. The positive z contrast alone cannot establish unbiased total flux.

Conditional M_V is −9.46 ± 0.15 at fixed 4.406 Mpc, −9.46 ± 0.17 with LVDB error, −9.65 ± 0.33 differentially and −9.67 ± 0.27 under the SMC absolute calibration. The fixed-host luminosity is about 5.21 × 10⁵ L☉, hence 9.38 × 10⁵ M☉ only for the assumed stellar M/L = 1.8.

| [EXT band](ngc4236_dw1_review/round2/ext.json) | 12″ baseline | Transferred mask | Uniform rules | 16″ baseline |
|---|---:|---:|---:|---:|
| Subaru HSC g | 27.80 | 59.21 | 47.45 | 17.90 |
| Subaru HSC z | 11.17 | 10.39 | 9.17 | 10.80 |
| CFHT MegaCam r | 26.73 | 26.06 | 23.16 | 19.60 |
| CFHT MegaCam u | 2.41 | 2.18 | 2.34 | 1.18 |
| Pan-STARRS i | 4.05 | 4.09 | 4.00 | 2.72 |

I recovered all three implementations at both radii. The published uniform-rules variant transfers target holes and applies the control thresholds. An additional common 4σ masking test gives 58.21/10.31/25.93/2.44/4.18 in table order at 12″. The large g variation illustrates sensitivity to the control scatter. Eight nearby controls share sky. Evidence is strongest in g, r and z, weaker in i and marginal in u. BASS and MzLS count separately alongside Subaru, CFHT and Pan-STARRS. Stellar resolution is credited to Euclid. Weak u and the H I limit cannot diagnose quenching.

## 7. Round 1 plate corrections | Visual and numerical inspection

I inspected all three full PNGs and compared their contents with the images, independently extracted catalogs, fitted profiles and control rows. [Plate measurements](ngc4236_dw1_review/round2/plates.json) include sizes, margins, registration scores, counts and decoded marks. All three are opaque with positive margins. I found no material clipping, orientation reversal, swapped panel or unresolved Round 1 display issue.

1. **[Figure 1](../../05_lg_ufd_v2/p2_ngc4236_dw1/figures/fig1_hero_ngc4236_euclid_dw1.png), 2376 × 2340.** The four 60″ panels show the diffuse ground counterpart and the Euclid concentration at the same position. The revised title credits Euclid. Approximate seeing, projected RA scale, foreground star SW, WISE location, mask, candidate status, 159 selected, about 147 excess and 94 color-selected are consistent. The 10″ scale is about 214 pc at 4.41 Mpc. Physical quantities carry assumptions and the footer flags the competing smooth LF. All ten channel registration correlations are 0.922 to 0.986 versus 0.090 to 0.412 under reflection.
2. **[Figure 2](../../05_lg_ufd_v2/p2_ngc4236_dw1/figures/fig2_forensic_trgb_cmd_structure.png), 3024 × 1944.** Radial counts 25/58/44/21/25/24/32/68 agree. The Plummer curve now uses the fitted masked normalization 258.75 arcsec² and field 40.13 arcmin⁻². Target/field/halo CMD shown over total are 133/167, 88/102 and 926/1,169 with 18/2/97 lacking H. Other omissions follow axis cuts. LF stairs over 23.60 to 27.35 have 98/54/590 objects, separately from the 82/23/347 fit. Scaling is 81/377 over 24.9 to 26.8 and 0.1275 for the field. The three LF lines decode to 25.133/24.940/24.704 and the CMD lines to 25.131/24.943/24.696. The brighter mode, 73/400 split, weighted Sobel 25.145/25.260 and smooth curve are visible. The rendered smooth curve differs from the independent prediction by 0.061 counts/bin at median and 0.161 at the 95th percentile. Folded low/high width tails are 1/3 central and 1/29 field. Lupton V₀ 18.76 and the diffuse measurements agree. The flank and comparison labels are distinct. Separate VIS and MER panels decode to Z 12.70 and TS 15.688, consistent within pixel precision.
3. **[Figure 3](../../05_lg_ufd_v2/p2_ngc4236_dw1/figures/fig3_controls_contact_sheet.png), 2790 × 1458.** All ten 54″ stamps register better than their reflections, with correlations 0.744 to 0.981. The common asinh stretch, 18″ aperture, target label and four illustrative controls per class are clear. I recover the first four flank N/Z pairs 25/1.03, 19/1.32, 13/0.01 and 18/0.00 and field pairs 12/0, 18/0, 14/0.32 and 15/0.86. Negative contrasts plot at zero. The 22″ to 30″ OFF extends beyond the crop. W alone is labeled 76 stars, 24.59, −5.67, separately from pooled 347, 24.94, +0.96.

## 8. B6 | Final claim boundary and remaining qualifications

The [machine-readable claims](../../05_lg_ufd_v2/p2_ngc4236_dw1/verification_summary.json), prose and plates preserve the scope split. Searches of the submitted text, verifier and JSON found no stale Jester attribution, former 24.3σ wording, pure-old claim, total-insensitivity claim or hunt assertion. The [SkyDex hunts](https://skydex.org/hunts) reviewed in Round 1 supply no demonstrated match. The inferred radius is about 0.19 to 0.20 kpc at the provisional distances, there is no dynamical mass and the brighter bootstrap mode alone cannot establish a sub-4 Mpc distance.

**A · E2 · [OBJ]** is justified by a quantified new observable at a known object, complementary measurements, adversarial alternatives, matched local controls, independent extraction and reproducible files. A remeasurement on independent reductions that loses the compact excess or ties it to a mask, foreground PSF or exposure artifact would reopen this grade. External recovery of the same excess and geometry with matched controls could support E3. Multiple scripts here remain one investigation.

**A · E1 · [OBJ]** covers the provisional TRGB interpretation and possible association separately. NGC 4236 is 30.828′ away, **39.51 kpc projected** at 4.406 Mpc. Typical conditional absolute distance error is about **500 kpc**. A deeper independent CMD outside the crowded center should recover a consistent RGB tip with spatial and color-dependent recovery, explicit AGB, blend and field models, and discrimination against smooth LFs. Membership needs a differential distance and systemic velocity. Binding additionally needs a host-potential analysis allowing tangential motion and M81 interlopers. Even a compatible velocity would leave alternatives. A reference-level S claim would require a demonstrated change to a selection-corrected census or a discriminating satellite-occupation test.

**Nonblocking corrections for the next text revision.** Use “masked numerical integration” in place of “exact,” explicitly describe the inclusion of stopped fits or use the completed refits, and count the 782 fit uses as overlapping groups. Object 11 is 10.11° east of south, so “due south” is imprecise. Use about 6.0 kpc at Yang's redshift. The measured 303,291,726 bytes round to 303.29 decimal MB versus 303.28 in the prose. Correct the missing digit in the Round 2 request wherever that digest was copied. None changes the measured excess, radius at quoted precision, file identity or grade.

**All B1 to B6 and section 7 items are closed for the revised unit.** The original direct-distance, catalog-rejection and bound-satellite formulations remain outside the certificate.

Primary: A · E2 · [OBJ] | Conditional: A · E1 · [OBJ]

VERDICT: ASTRA_CERTIFIED_P2_EUREKA
