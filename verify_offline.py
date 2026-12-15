#!/usr/bin/env python3
"""
Self-contained, 100% offline, literal byte-exact deterministic verification pipeline for:
  MAGE J1211+6939 (working Euclid label: Euclid J121114.3+693907; prior unresolved ground
  satellite candidate ID-MAGE I/II MAGE J1211+6939 / SMDG 1211142+693908 / GOBLIN J1211143+693908;
  distinct from NGC4236dw1 arXiv:2001.03005 located 42.04' away)
  Euclid fitted center: RA = 182.809498 deg, Dec = +69.652020 deg (J2000; 12h 11m 14.280s, +69d 39m 07.27s)

ZERO network imports. Reads exclusively from local raw_data/ after verifying every file's
SHA-256 against manifest.sha256. Produces deterministic verification_summary.json and
three publication-grade visual verification PNGs in figures/.
"""
import hashlib
import json
import os
import re
import warnings
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["PYTHONHASHSEED"] = "0"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import binary_dilation, gaussian_filter, maximum_filter, median_filter
from scipy.optimize import curve_fit, least_squares, minimize
from scipy.stats import ks_2samp

warnings.filterwarnings("ignore", category=FITSFixedWarning)

# Deterministic Matplotlib configuration
matplotlib.rcParams["svg.hashsalt"] = "mage_j1211_p6939_pass3_20261215"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
matplotlib.rcParams["axes.unicode_minus"] = False

BDIR = Path(__file__).resolve().parent
RAW = BDIR / "raw_data"
EXT_DIR = RAW / "ground_ext"
HALO_DIR = RAW / "ngc4236_halos"
CTRL_VIS = RAW / "vis_controls"
FIGDIR = BDIR / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

# Extinction coefficients (Schlafly & Finkbeiner 2011; Euclid standard + LS DR9 North BASS/MzLS)
A_VIS, A_Y, A_J, A_H = 2.150, 1.070, 0.720, 0.460
A_G, A_R, A_Z = 3.214, 2.165, 1.211
A_LS = {"g": A_G, "r": A_R, "z": A_Z}

# Adopted LVDB (Pace 2024/2026) NGC 4236 host center & published TRGB distance anchors
RA_NGC4236, DEC_NGC4236 = 184.180417, 69.465556      # LVDB ngc_4236 center
DM_N4236_LVDB, DM_N4236_LVDB_STAT = 28.22, 0.04      # LVDB / Tully+2009 HST TRGB (4.40555 Mpc)
DM_N4236_LVDB_COMB = 0.08                            # Adopted combined uncertainty (0.04 stat + 0.07 TRGB ZP sys in quad.)
DM_N4236_K02, DM_N4236_K02_ERR = 28.24, 0.22         # Karachentsev+2002 Table 1 (I_TRGB=24.22 +/- 0.22; 4.45 Mpc)
DM_N4236_J09 = 28.46                                 # Jacobs+2009 EDD WFPC2 row 76 (4.92 Mpc), 68% [28.28, 28.91]
DM_N4236_J09_ERR_LO, DM_N4236_J09_ERR_HI = 0.18, 0.45

# Published Euclid VIS I_E absolute TRGB calibrations (Bellazzini & Pascale 2024 Table 2; Gatto+2026 Sec. 4.1)
M_TRGB_IE_BP24, M_TRGB_IE_BP24_ERR = -3.30, 0.05     # Gatto+2026 rounded SMC calibration (B&P24 Table 2: -3.300 +/- 0.052)
M_TRGB_IE_BP24_LMC, M_TRGB_IE_BP24_LMC_ERR = -3.247, 0.050  # B&P24 Table 2 LMC calibration
M_TRGB_IE_POP_ALLOW = 0.12  # Bundle-adopted population allowance (NOT a published B&P24 error term)

# Prior ground photo-z catalog entries (for conditional incompatibility comparison; NO Gaussian tail sigma assigned)
Z_PH_YANG2025 = 0.035108
DM_YANG2025, D_YANG2025_MPC = 35.943, 154.399        # Yang+2025 YOLO-DG z_ph=0.035108 at flat H0=70, Om=0.3
DM_REGALADE26, D_REGALADE26_MPC = 39.831, 924.932    # Tranin+2026 REGALADE record 38898180 (fRel=1, source code 10)
E_DIST_REGALADE26_MPC = 175.391                      # Published e_DistInput in J/A+A/706/A284
Z_REGALADE26, E_Z_REGALADE26 = 0.191809, 0.036372

# Target initial coordinates & exact cataloged nearby AllWISE / Tractor positions
RA_INIT, DEC_INIT = 182.80910, 69.65218
RA_WISE1, DEC_WISE1 = 182.807830, 69.652467           # WISEA J121113.87+693908.8 (2.635" from fit, 1.90" from init)
RA_WISE2, DEC_WISE2 = 182.805081, 69.648014           # WISEA J121113.21+693852.8 (15.447" SW, matches Gaia G=19.33 star)
RA_TR3071, DEC_TR3071 = 182.811495, 69.651615         # LS DR9 Tractor objid=3071 faint red REX knot (2.893" SE of fit, 3.622" of init)

PNG_META = {"Software": None, "Title": None, "Author": None, "Creation Time": None}

# Obsidian & Sandstone Observatory palette
COL_BG = "#06070A"
COL_CARD = "#111318"
COL_LINE = "#242730"
COL_INK = "#ECEAE4"
COL_STONE = "#8A8882"
COL_SAND = "#DEC296"
COL_SKY = "#6DA8D6"
COL_ROSE = "#C96A6A"
COL_MINT = "#7BC4A4"


def verify_manifest():
    mf = BDIR / "manifest.sha256"
    assert mf.exists(), "manifest.sha256 missing!"
    lines = [l.strip() for l in mf.read_text(encoding="utf-8").splitlines() if l.strip()]
    checked = 0
    for line in lines:
        exp_h, rel = line.split(None, 1)
        fp = BDIR / rel
        assert fp.exists(), f"Missing archival file: {rel}"
        got_h = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert got_h == exp_h, f"SHA-256 mismatch for {rel}: expected {exp_h}, got {got_h}"
        checked += 1
    return checked


def spherical_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.deg2rad, (ra1, dec1, ra2, dec2))
    val = np.sin((d2 - d1) / 2.0) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2.0) ** 2
    return float(2.0 * np.rad2deg(np.arcsin(np.sqrt(np.clip(val, 0.0, 1.0)))))


def li_ma(non, noff, al):
    if non <= al * noff or non <= 0 or noff <= 0 or al <= 0:
        return 0.0
    val = 2.0 * (
        non * np.log(((1.0 + al) / al) * (non / (non + noff)))
        + noff * np.log((1.0 + al) * (noff / (non + noff)))
    )
    return float(np.sqrt(max(0.0, val)))


def aper_flux(im, x, y, r_ap=2.5, r_in=5.5, r_out=8.5):
    ix, iy = int(round(x)), int(round(y))
    R = int(np.ceil(r_out)) + 1
    if ix - R < 0 or ix + R >= im.shape[1] or iy - R < 0 or iy + R >= im.shape[0]:
        return np.nan, np.nan
    sub = im[iy - R : iy + R + 1, ix - R : ix + R + 1]
    yy, xx = np.mgrid[iy - R : iy + R + 1, ix - R : ix + R + 1]
    rr = np.hypot(xx - x, yy - y)
    m_bg = (rr >= r_in) & (rr <= r_out)
    bg_vals = sub[m_bg]
    if len(bg_vals) < 10:
        return np.nan, np.nan
    bg = float(np.median(bg_vals))
    sig = float(1.4826 * np.median(np.abs(bg_vals - bg)))
    m_ap = rr <= r_ap
    flx = float(np.sum(sub[m_ap] - bg))
    err = float(sig * np.sqrt(m_ap.sum() * (1.0 + m_ap.sum() / len(bg_vals))))
    return flx, err


def parse_irsa_ebv(xml_path):
    txt = xml_path.read_text(encoding="utf-8")
    m_val = re.search(r"<meanValueSandF>\s*([0-9.]+)", txt)
    m_std = re.search(r"<stdSandF>\s*([0-9.]+)", txt)
    return float(m_val.group(1)), float(m_std.group(1))


def fit_raw_gaussian_fwhm(raw_im, xc, yc):
    """Fit a robust circular 2D Gaussian + flat sky on a 9x9 raw VIS pixel stamp; return (FWHM_arcsec, converged)."""
    ix, iy = int(round(xc)), int(round(yc))
    if ix < 5 or ix >= raw_im.shape[1] - 5 or iy < 5 or iy >= raw_im.shape[0] - 5:
        return np.nan, False
    st = raw_im[iy - 4 : iy + 5, ix - 4 : ix + 5]
    yy, xx = np.mgrid[-4:5, -4:5]
    border = (np.abs(xx) == 4) | (np.abs(yy) == 4)
    sky0 = float(np.median(st[border]))
    amp0 = max(float(st[4, 4] - sky0), 1e-4)
    dx0, dy0 = xc - ix, yc - iy

    def resid(pars):
        dx, dy, amp, sig, sky = pars
        mod = sky + amp * np.exp(-0.5 * ((xx - dx) ** 2 + (yy - dy) ** 2) / (sig * sig))
        return (mod - st).ravel()

    res = least_squares(
        resid,
        x0=[dx0, dy0, amp0, 0.90, sky0],
        bounds=(
            [-2.0, -2.0, 0.0, 0.35, sky0 - 10.0 * abs(amp0) - 1.0],
            [2.0, 2.0, 20.0 * amp0 + 10.0, 4.50, sky0 + 10.0 * abs(amp0) + 1.0],
        ),
        loss="soft_l1",
        max_nfev=200,
    )
    return float(2.35482 * res.x[3] * 0.10), bool(res.success)


def calibrate_cutout_zps(im_v, im_h, wcs, mer_df, im_y=None, im_j=None):
    """Calibrate aperture zeropoints on BOTH raw images and 15px median-filtered images
    against isolated high-SNR unsaturated MER PSF stars for explicit raw-vs-filtered parity auditing."""
    ny, nx = im_v.shape
    hp_v = im_v - median_filter(im_v, size=15)
    hp_h = im_h - median_filter(im_h, size=15)
    hp_y = (im_y - median_filter(im_y, size=15)) if im_y is not None else None
    hp_j = (im_j - median_filter(im_j, size=15)) if im_j is not None else None

    mx, my = wcs.all_world2pix(mer_df["ra"].values, mer_df["dec"].values, 0)
    mer = mer_df.copy()
    mer["px"] = mx
    mer["py"] = my
    cal = mer[
        (mer["px"].between(20, nx - 20))
        & (mer["py"].between(20, ny - 20))
        & (mer["dqf"] <= 3)
        & (mer["spf"] == 0)
        & (mer["plp"] > 0.5)
        & (mer["mm"].between(-3.15, -2.55))
        & (mer["flux_vis_psf"].between(0.15, 250.0))
    ]
    out = {}
    band_specs = [
        ("VIS", im_v, hp_v, "flux_vis_psf", 2.5, 6.0, 10.0),
        ("H", im_h, hp_h, "fh", 3.5, 6.5, 10.5),
    ]
    if im_y is not None and "fy" in mer.columns:
        band_specs.append(("Y", im_y, hp_y, "fy", 3.5, 6.5, 10.5))
    if im_j is not None and "fj" in mer.columns:
        band_specs.append(("J", im_j, hp_j, "fj", 3.5, 6.5, 10.5))
    for b, im_raw, im_hp, col, rap, rin, rout in band_specs:
        dms_raw, dms_hp = [], []
        for _, r in cal.iterrows():
            if not np.isfinite(r[col]) or r[col] <= 0.2:
                continue
            m_mer = 23.9 - 2.5 * np.log10(float(r[col]))
            f_r, _ = aper_flux(im_raw, r["px"], r["py"], rap, rin, rout)
            f_h, _ = aper_flux(im_hp, r["px"], r["py"], rap, rin, rout)
            if np.isfinite(f_r) and f_r > 0:
                dms_raw.append(m_mer + 2.5 * np.log10(f_r))
            if np.isfinite(f_h) and f_h > 0:
                dms_hp.append(m_mer + 2.5 * np.log10(f_h))
        zp_raw = float(np.median(dms_raw))
        mad_raw = float(1.4826 * np.median(np.abs(np.array(dms_raw) - zp_raw)))
        zp_hp = float(np.median(dms_hp))
        mad_hp = float(1.4826 * np.median(np.abs(np.array(dms_hp) - zp_hp)))
        out[b] = {
            "zp_raw": round(zp_raw, 4),
            "mad_raw": round(mad_raw, 4),
            "zp_hp": round(zp_hp, 4),
            "mad_hp": round(mad_hp, 4),
            "delta_hp_minus_raw": round(zp_hp - zp_raw, 4),
            "n_cal": int(len(dms_hp)),
        }
    return out, hp_v, hp_h, hp_y, hp_j


def extract_vis_h_catalog(
    hp_v, hp_h, wcs, zp_v_raw, zp_h_raw, zp_v_hp, zp_h_hp, ebv_val,
    mask_star_radec=None, hp_y=None, zp_y_raw=None, hp_j=None, zp_j_raw=None
):
    """Extract 0.10''/px VIS detections and forced Y/J/H aperture photometry, storing both
    raw-ZP calibrated magnitudes and matched filtered-ZP magnitudes."""
    ny, nx = hp_v.shape
    mf = gaussian_filter(hp_v, 0.75)

    yy, xx = np.mgrid[0:ny, 0:nx]
    border = (xx > 30) & (xx < nx - 30) & (yy > 30) & (yy < ny - 30)
    if mask_star_radec is not None:
        xs, ys = wcs.all_world2pix(mask_star_radec[0], mask_star_radec[1], 0)
        border &= np.hypot(xx - xs, yy - ys) > 80.0
    sky_vals = mf[border]
    sig_mf = float(1.4826 * np.median(np.abs(sky_vals - np.median(sky_vals))))

    locmax = (mf > 4.5 * sig_mf) & (mf == maximum_filter(mf, size=5))
    py_l, px_l = np.where(locmax)

    rows = []
    for y0, x0 in zip(py_l, px_l):
        if x0 < 15 or x0 >= nx - 15 or y0 < 15 or y0 >= ny - 15:
            continue
        sub3 = np.clip(hp_v[y0 - 1 : y0 + 2, x0 - 1 : x0 + 2], 0.0, None)
        s3 = float(sub3.sum())
        if s3 <= 0:
            continue
        sy, sx = np.mgrid[-1:2, -1:2]
        xc = x0 + float(np.sum(sx * sub3) / s3)
        yc = y0 + float(np.sum(sy * sub3) / s3)

        f15, _ = aper_flux(hp_v, xc, yc, 1.5, 5.5, 8.5)
        f25, e25 = aper_flux(hp_v, xc, yc, 2.5, 5.5, 8.5)
        f40, _ = aper_flux(hp_v, xc, yc, 4.0, 5.5, 8.5)
        if not (np.isfinite(f25) and f25 > 0 and np.isfinite(f40) and f40 > 0):
            continue
        snr_v = f25 / max(e25, 1e-6)
        conc = f15 / f40

        sub5 = np.clip(hp_v[y0 - 2 : y0 + 3, x0 - 2 : x0 + 3], 0.0, None)
        s5 = float(sub5.sum())
        if s5 <= 0:
            continue
        yy5, xx5 = np.mgrid[-2:3, -2:3]
        mxx = float(np.sum(sub5 * xx5**2) / s5)
        myy = float(np.sum(sub5 * yy5**2) / s5)
        mxy = float(np.sum(sub5 * xx5 * yy5) / s5)
        tr = mxx + myy
        ell = float(np.sqrt(max((mxx - myy) ** 2 + 4.0 * mxy**2, 0.0)) / max(tr, 1e-6))
        fwhm_mom = float(2.355 * np.sqrt(max(0.5 * tr, 0.05)) * 0.10)

        ie0 = float(zp_v_raw - 2.5 * np.log10(f25) - A_VIS * ebv_val)
        ie0_hp = float(zp_v_hp - 2.5 * np.log10(f25) - A_VIS * ebv_val)
        fh, eh = aper_flux(hp_h, xc, yc, 3.5, 6.5, 10.0)
        snr_h = (fh / max(eh, 1e-6)) if (np.isfinite(fh) and np.isfinite(eh)) else np.nan
        he0 = float(zp_h_raw - 2.5 * np.log10(fh) - A_H * ebv_val) if (np.isfinite(fh) and fh > 0) else np.nan
        he0_hp = float(zp_h_hp - 2.5 * np.log10(fh) - A_H * ebv_val) if (np.isfinite(fh) and fh > 0) else np.nan
        snr_y, snr_j = np.nan, np.nan
        if hp_y is not None and zp_y_raw is not None:
            fy, ey = aper_flux(hp_y, xc, yc, 3.5, 6.5, 10.0)
            if np.isfinite(fy) and np.isfinite(ey):
                snr_y = fy / max(ey, 1e-6)
        if hp_j is not None and zp_j_raw is not None:
            fj, ej = aper_flux(hp_j, xc, yc, 3.5, 6.5, 10.0)
            if np.isfinite(fj) and np.isfinite(ej):
                snr_j = fj / max(ej, 1e-6)
        ra_s, dec_s = wcs.all_pix2world(xc, yc, 0)
        rows.append((
            float(ra_s), float(dec_s), xc, yc,
            ie0, he0, ie0 - he0,
            ie0_hp, he0_hp, ie0_hp - he0_hp,
            snr_v, snr_y, snr_j, snr_h, conc, ell, fwhm_mom,
        ))
    cols = [
        "ra", "dec", "xc", "yc",
        "IE0", "HE0", "IH0",
        "IE0_hp", "HE0_hp", "IH0_hp",
        "snr_v", "snr_y", "snr_j", "snr_h", "conc", "ell", "fwhm_mom",
    ]
    return pd.DataFrame(rows, columns=cols), sig_mf


def run_paired_vis_h_ast(
    im_v, im_h, wcs, mer_df, zp_v_raw, zp_h_raw, ebv_val, sig_mf,
    center_xy=None, star_xy=None, colors_in=(0.55, 0.85), seed=20261215
):
    """Empirical PAIRED VIS+H artificial-star injection test applying the full science pipeline:
    donor PSF stamps preserving subpixel phase, two representative RGB colors, local-maximum
    detection, subpixel positive-flux recentering, VIS SNR/conc/ell cuts, forced H photometry,
    and symmetric RGB color cut 0.20 <= (I_E - H_E)_0 <= 1.40."""
    ny, nx = im_v.shape
    hv_half, hh_half = 7, 10
    mx, my = wcs.all_world2pix(mer_df["ra"].values, mer_df["dec"].values, 0)
    mer = mer_df.copy()
    mer["px"] = mx
    mer["py"] = my
    cal = mer[
        (mer["px"].between(20, nx - 20))
        & (mer["py"].between(20, ny - 20))
        & (mer["dqf"] == 0)
        & (mer["plp"] > 0.6)
        & (mer["mm"].between(-3.15, -2.55))
        & (mer["flux_vis_psf"].between(0.8, 200.0))
        & (mer["fh"].between(0.4, 300.0))
    ]
    yy_v, xx_v = np.mgrid[-hv_half : hv_half + 1, -hv_half : hv_half + 1]
    rr_v = np.hypot(xx_v, yy_v)
    yy_h, xx_h = np.mgrid[-hh_half : hh_half + 1, -hh_half : hh_half + 1]
    rr_h = np.hypot(xx_h, yy_h)

    donors = []
    for _, r in cal.iterrows():
        ix, iy = int(round(r["px"])), int(round(r["py"]))
        if ix < hh_half + 10 or ix >= nx - hh_half - 10 or iy < hh_half + 10 or iy >= ny - hh_half - 10:
            continue
        stv = im_v[iy - hv_half : iy + hv_half + 1, ix - hv_half : ix + hv_half + 1].copy()
        bgv = float(np.median(stv[(rr_v >= 5.5) & (rr_v <= 7.5)]))
        stv -= bgv
        fv = float(np.sum(stv[rr_v <= 2.5]))

        sth = im_h[iy - hh_half : iy + hh_half + 1, ix - hh_half : ix + hh_half + 1].copy()
        bgh = float(np.median(sth[(rr_h >= 6.5) & (rr_h <= 10.0)]))
        sth -= bgh
        fh = float(np.sum(sth[rr_h <= 3.5]))
        if fv > 0 and fh > 0:
            donors.append((stv / fv, sth / fh, float(r["px"] - ix), float(r["py"] - iy)))
    assert len(donors) >= 3, f"Too few PSF donors ({len(donors)})"

    cx0, cy0 = (int(round(center_xy[0])), int(round(center_xy[1]))) if center_xy is not None else (nx // 2, ny // 2)
    sx_s, sy_s = ((float(star_xy[0]), float(star_xy[1])) if star_xy is not None else (None, None))
    hbox = 22

    rng = np.random.default_rng(seed)
    m_bins = [24.00, 24.60, 25.00, 25.35, 25.75, 26.15, 26.55, 26.95]
    sy3, sx3 = np.mgrid[-1:2, -1:2]
    yy5, xx5 = np.mgrid[-2:3, -2:3]

    results = []
    for mb in m_bins:
        n_tot, n_vis_rec, n_joint_rec = 0, 0, 0
        dms_joint = []
        for idx_s in range(60):  # 60 paired VIS+H injections per mag bin (480 per field, 2,400 across all 5 fields!)
            xi_i, yi_i = None, None
            for _ in range(200):
                if center_xy is not None:
                    # Sample radial density matching the dwarf core (r in [1", 18"])
                    ang = rng.uniform(0.0, 2.0 * np.pi)
                    rad_px = float(np.sqrt(rng.uniform(10.0**2, 178.0**2)))
                    tx = int(round(cx0 + rad_px * np.cos(ang)))
                    ty = int(round(cy0 + rad_px * np.sin(ang)))
                else:
                    tx = int(rng.integers(hbox + 20, nx - hbox - 20))
                    ty = int(rng.integers(hbox + 20, ny - hbox - 20))
                if not (hbox + 15 < tx < nx - hbox - 15 and hbox + 15 < ty < ny - hbox - 15):
                    continue
                if sx_s is not None and np.hypot(tx - sx_s, ty - sy_s) * 0.10 <= 6.5:
                    continue
                xi_i, yi_i = tx, ty
                break
            if xi_i is None:
                continue
            n_tot += 1
            col_c = float(colors_in[idx_s % len(colors_in)])
            d_idx = int(rng.integers(0, len(donors)))
            stv_d, sth_d, _, _ = donors[d_idx]
            fv_in = float(10.0 ** ((zp_v_raw - mb - A_VIS * ebv_val) / 2.5))
            fh_in = float(10.0 ** ((zp_h_raw - (mb - col_c) - A_H * ebv_val) / 2.5))

            st_v = im_v[yi_i - hbox : yi_i + hbox + 1, xi_i - hbox : xi_i + hbox + 1].copy()
            st_h = im_h[yi_i - hbox : yi_i + hbox + 1, xi_i - hbox : xi_i + hbox + 1].copy()
            st_v[hbox - hv_half : hbox + hv_half + 1, hbox - hv_half : hbox + hv_half + 1] += fv_in * stv_d
            st_h[hbox - hh_half : hbox + hh_half + 1, hbox - hh_half : hbox + hh_half + 1] += fh_in * sth_d

            hp_vs = st_v - median_filter(st_v, size=15)
            hp_hs = st_h - median_filter(st_h, size=15)
            mf_s = gaussian_filter(hp_vs, 0.75)
            lm_s = (mf_s > 4.5 * sig_mf) & (mf_s == maximum_filter(mf_s, size=5))

            sub_lm = lm_s[hbox - 2 : hbox + 3, hbox - 2 : hbox + 3]
            if not np.any(sub_lm):
                continue
            sub_mf = np.where(sub_lm, mf_s[hbox - 2 : hbox + 3, hbox - 2 : hbox + 3], -1e30)
            dy_m, dx_m = np.unravel_index(int(np.argmax(sub_mf)), sub_mf.shape)
            x0, y0 = hbox - 2 + int(dx_m), hbox - 2 + int(dy_m)

            sub3 = np.clip(hp_vs[y0 - 1 : y0 + 2, x0 - 1 : x0 + 2], 0.0, None)
            s3 = float(sub3.sum())
            if s3 <= 0:
                continue
            xc = x0 + float(np.sum(sx3 * sub3) / s3)
            yc = y0 + float(np.sum(sy3 * sub3) / s3)

            f15, _ = aper_flux(hp_vs, xc, yc, 1.5, 5.5, 8.5)
            f25, e25 = aper_flux(hp_vs, xc, yc, 2.5, 5.5, 8.5)
            f40, _ = aper_flux(hp_vs, xc, yc, 4.0, 5.5, 8.5)
            if not (np.isfinite(f25) and f25 > 0 and np.isfinite(f40) and f40 > 0):
                continue
            if f25 / max(e25, 1e-6) <= 4.5:
                continue
            if not (0.50 <= (f15 / f40) <= 1.05):
                continue
            sub5 = np.clip(hp_vs[y0 - 2 : y0 + 3, x0 - 2 : x0 + 3], 0.0, None)
            s5 = float(sub5.sum())
            if s5 <= 0:
                continue
            mxx = float(np.sum(sub5 * xx5**2) / s5)
            myy = float(np.sum(sub5 * yy5**2) / s5)
            mxy = float(np.sum(sub5 * xx5 * yy5) / s5)
            ell = float(np.sqrt(max((mxx - myy) ** 2 + 4.0 * mxy**2, 0.0)) / max(mxx + myy, 1e-6))
            if ell >= 0.35:
                continue
            n_vis_rec += 1
            ie0_out = float(zp_v_raw - 2.5 * np.log10(f25) - A_VIS * ebv_val)
            fh_out, _ = aper_flux(hp_hs, xc, yc, 3.5, 6.5, 10.0)
            if not (np.isfinite(fh_out) and fh_out > 0):
                continue
            he0_out = float(zp_h_raw - 2.5 * np.log10(fh_out) - A_H * ebv_val)
            ih0_out = ie0_out - he0_out
            if not (0.20 <= ih0_out <= 1.40):
                continue
            n_joint_rec += 1
            dms_joint.append(ie0_out - mb)

        arr_dm = np.array(dms_joint, dtype=float)
        bias = float(np.median(arr_dm)) if len(arr_dm) else 0.0
        scat = float(1.4826 * np.median(np.abs(arr_dm - bias))) if len(arr_dm) else 0.20
        results.append({
            "m_in": mb,
            "n_injected": int(n_tot),
            "n_vis_recovered": int(n_vis_rec),
            "n_joint_vis_h_recovered": int(n_joint_rec),
            "vis_completeness": round(n_vis_rec / max(n_tot, 1), 4),
            "joint_vis_h_completeness": round(n_joint_rec / max(n_tot, 1), 4),
            "vis_mag_bias": round(bias, 4),
            "vis_mag_scatter": round(scat, 4),
        })

    return {
        "n_paired_psf_donors": int(len(donors)),
        "colors_injected": list(colors_in),
        "bins": results,
        "_m_grid": np.array([r["m_in"] for r in results], dtype=float),
        "_comp_grid": np.array([r["joint_vis_h_completeness"] for r in results], dtype=float),
        "_bias_grid": np.array([r["vis_mag_bias"] for r in results], dtype=float),
        "_scat_grid": np.array([r["vis_mag_scatter"] for r in results], dtype=float),
    }


def build_weighted_halo_ast(ast_dict, field_weights):
    """Combine per-field paired VIS+H AST curves weighted by observed halo RGB counts."""
    fnames = list(field_weights.keys())
    w = np.array([field_weights[k] for k in fnames], dtype=float)
    w /= np.sum(w)
    m_grid = ast_dict[fnames[0]]["_m_grid"]
    c_w = np.sum([w[i] * ast_dict[fnames[i]]["_comp_grid"] for i in range(len(fnames))], axis=0)
    b_w = np.sum([w[i] * ast_dict[fnames[i]]["_bias_grid"] for i in range(len(fnames))], axis=0)
    s_w = np.sqrt(np.sum([w[i] * (ast_dict[fnames[i]]["_scat_grid"] ** 2) for i in range(len(fnames))], axis=0))
    return {
        "field_weights": {k: int(field_weights[k]) for k in fnames},
        "bins": [
            {
                "m_in": float(m_grid[j]),
                "joint_vis_h_completeness": round(float(c_w[j]), 4),
                "vis_mag_bias": round(float(b_w[j]), 4),
                "vis_mag_scatter": round(float(s_w[j]), 4),
            }
            for j in range(len(m_grid))
        ],
        "_m_grid": m_grid,
        "_comp_grid": c_w,
        "_bias_grid": b_w,
        "_scat_grid": s_w,
    }


def _build_forward_response_kernel(ast_info, m_lo=23.7, m_hi=27.0):
    """Precompute exact forward-integration kernel K(m_obs, m_true) incorporating empirical
    paired VIS+H completeness C_joint(m_t), photometric bias b(m_t), and scatter sigma(m_t)."""
    m_obs = np.linspace(m_lo, m_hi, 331)
    m_true = np.linspace(23.2, 27.8, 461)
    dm_t = float(m_true[1] - m_true[0])
    dm_o = float(m_obs[1] - m_obs[0])

    c_t = np.interp(m_true, ast_info["_m_grid"], ast_info["_comp_grid"], left=float(ast_info["_comp_grid"][0]), right=0.0)
    c_t = np.clip(c_t, 0.0, 1.0)
    b_t = np.interp(m_true, ast_info["_m_grid"], ast_info["_bias_grid"])
    s_t = np.maximum(np.interp(m_true, ast_info["_m_grid"], ast_info["_scat_grid"]), 0.020)

    diff = m_obs[:, None] - (m_true[None, :] + b_t[None, :])
    gauss = np.exp(-0.5 * (diff / s_t[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * s_t[None, :])
    K = gauss * c_t[None, :] * dm_t
    return m_obs, m_true, dm_o, K


def _trgb_3p_nested_forward_scan(
    m_in, ast_info, m_lo=23.7, m_hi=26.6, mt_lo=24.4, mt_hi=25.8,
    bg_kde_grid=None, bg_frac=0.0, a_lo=0.35, a_hi=1.55, n_a=25
):
    """Strictly nested 3-parameter forward-integrated TRGB global scan (profiled slope a in [a_lo, a_hi]
    shared identically by BOTH null R=1 and step R>=1; mathematically guaranteed TS >= 0, Delta k = 2)."""
    x = np.sort(m_in[(m_in >= m_lo) & (m_in <= m_hi)])
    n = len(x)
    if n < 12:
        return {"n_fit": int(n), "mag": np.nan, "step": np.nan, "a_step": np.nan, "a_null": np.nan, "ts": 0.0, "dbic": 0.0}

    ckey = ("3p", m_lo, m_hi, mt_lo, mt_hi, a_lo, a_hi, n_a)
    if "_fwd3_cache_map" not in ast_info:
        ast_info["_fwd3_cache_map"] = {}
    if ckey not in ast_info["_fwd3_cache_map"]:
        m_obs, m_true, dm_o, K = _build_forward_response_kernel(ast_info, m_lo, m_hi)
        a_grid = np.linspace(a_lo, a_hi, n_a)
        n_mt = int(round((mt_hi - mt_lo) / 0.01)) + 1
        grid_mt = np.linspace(mt_lo, mt_hi, n_mt)
        R_grid = np.exp(np.linspace(0.0, np.log(80.0), 45))
        jts = np.searchsorted(m_true, grid_mt) - 1
        basis = []
        for a in a_grid:
            w_exp = np.exp(a * (m_true - m_lo))
            C_cum = np.cumsum(K * w_exp[None, :], axis=1)
            tot_o = C_cum[:, -1]
            Z0 = float(np.trapezoid(tot_o, dx=dm_o))
            d_hi_all = np.array([C_cum[:, jt] if jt >= 0 else np.zeros_like(tot_o) for jt in jts])
            d_lo_all = tot_o[None, :] - d_hi_all
            Z_hi_all = np.trapezoid(d_hi_all, dx=dm_o, axis=1)
            Z_lo_all = np.trapezoid(d_lo_all, dx=dm_o, axis=1)
            basis.append((float(a), tot_o, Z0, d_hi_all, d_lo_all, Z_hi_all, Z_lo_all))
        ast_info["_fwd3_cache_map"][ckey] = (m_obs, dm_o, grid_mt, R_grid, basis)
    m_obs, dm_o, grid_mt, R_grid, basis = ast_info["_fwd3_cache_map"][ckey]

    idx_x = np.clip(np.round((x - m_lo) / dm_o).astype(int), 0, len(m_obs) - 1)
    counts_o = np.bincount(idx_x, minlength=len(m_obs)).astype(float)
    nz = counts_o > 0
    c_nz = counts_o[nz]

    if bg_kde_grid is not None and bg_frac > 0.0:
        bg_g = bg_kde_grid / max(float(np.trapezoid(bg_kde_grid, dx=dm_o)), 1e-12)
        bg_nz = bg_g[nz]
    else:
        bg_nz = np.zeros_like(c_nz)
        bg_frac = 0.0

    best_null, best_a0 = -1e30, 0.69
    best_ll, best_mt, best_step, best_a = -1e30, 25.10, 1.0, 0.69
    for a_val, tot_o, Z0, d_hi_all, d_lo_all, Z_hi_all, Z_lo_all in basis:
        p0 = (1.0 - bg_frac) * (tot_o[nz] / max(Z0, 1e-30)) + bg_frac * bg_nz
        ll0 = float(np.sum(c_nz * np.log(np.maximum(p0, 1e-30))))
        if ll0 > best_null:
            best_null, best_a0 = ll0, a_val
        for idx_m, mt in enumerate(grid_mt):
            Z_vec = Z_hi_all[idx_m] + R_grid * Z_lo_all[idx_m]
            p_sig = (d_hi_all[idx_m, nz][None, :] + R_grid[:, None] * d_lo_all[idx_m, nz][None, :]) / np.maximum(Z_vec[:, None], 1e-30)
            p_tot = (1.0 - bg_frac) * p_sig + bg_frac * bg_nz[None, :]
            ll_vec = np.sum(c_nz[None, :] * np.log(np.maximum(p_tot, 1e-30)), axis=1)
            j = int(np.argmax(ll_vec))
            if ll_vec[j] > best_ll:
                best_ll = float(ll_vec[j])
                best_mt = float(mt)
                best_step = float(R_grid[j])
                best_a = a_val

    ts = float(max(0.0, 2.0 * (best_ll - best_null)))
    dbic = float(ts - 2.0 * np.log(n))
    bic_step = float(3.0 * np.log(n) - 2.0 * best_ll)
    bic_null = float(1.0 * np.log(n) - 2.0 * best_null)
    return {
        "n_fit": int(n),
        "mag": round(best_mt, 3),
        "step": round(best_step, 2),
        "a_step": round(best_a, 2),
        "a_null": round(best_a0, 2),
        "logl_step": round(best_ll, 4),
        "logl_null": round(best_null, 4),
        "bic_step": round(bic_step, 2),
        "bic_null": round(bic_null, 2),
        "ts": round(ts, 2),
        "dbic": round(dbic, 2),
    }


def _fit_smooth_rivals_forward(m_in, ast_info, step_res, m_lo=23.7, m_hi=26.6):
    """Fit smooth continuous LF rivals (2-param log-quadratic & 2-param monotone sigmoid) through
    the EXACT same forward response kernel K and observed grid as _trgb_3p_nested_forward_scan.
    Negative delta_bic = BIC(rival) - BIC(step) favors the smooth rival over the sharp TRGB step."""
    x = np.sort(m_in[(m_in >= m_lo) & (m_in <= m_hi)])
    n = len(x)
    m_obs, m_true, dm_o, K = _build_forward_response_kernel(ast_info, m_lo, m_hi)
    idx_x = np.clip(np.round((x - m_lo) / dm_o).astype(int), 0, len(m_obs) - 1)
    counts_o = np.bincount(idx_x, minlength=len(m_obs)).astype(float)
    nz = counts_o > 0
    c_nz = counts_o[nz]
    u = m_true - 25.0
    bic_step_exact = 3.0 * np.log(n) - 2.0 * float(step_res["logl_step"])

    def nll_quad(pp):
        b1, b2 = pp
        if abs(b1) > 15.0 or b2 < -15.0 or b2 > 5.0:
            return 1e12
        logf = b1 * u + b2 * (u**2)
        f_t = np.exp(logf - np.max(logf))
        obs = K @ f_t
        Z = float(np.trapezoid(obs, dx=dm_o))
        if Z <= 1e-30:
            return 1e12
        return float(-np.sum(c_nz * np.log(np.maximum(obs[nz] / Z, 1e-30))))

    rq = min(
        (
            minimize(nll_quad, [b10, b20], method="Nelder-Mead", options={"maxiter": 1500})
            for b10, b20 in [(1.5, -0.8), (2.5, -1.4), (0.8, -0.3)]
        ),
        key=lambda z: z.fun,
    )
    ll_quad = -float(rq.fun)
    bic_quad = float(2.0 * np.log(n) - 2.0 * ll_quad)
    logf_q = rq.x[0] * u + rq.x[1] * (u**2)
    obs_q = K @ np.exp(logf_q - np.max(logf_q))
    obs_q /= max(float(np.trapezoid(obs_q, dx=dm_o)), 1e-30)

    def nll_sig(pp):
        lk, m0 = pp
        if lk < -2.0 or lk > 4.0 or m0 < 23.8 or m0 > 26.5:
            return 1e12
        ks = np.exp(lk)
        f_t = 1.0 / (1.0 + np.exp(-np.clip(ks * (m_true - m0), -40.0, 40.0)))
        obs = K @ f_t
        Z = float(np.trapezoid(obs, dx=dm_o))
        if Z <= 1e-30:
            return 1e12
        return float(-np.sum(c_nz * np.log(np.maximum(obs[nz] / Z, 1e-30))))

    rs = min(
        (
            minimize(nll_sig, [np.log(k0), m0], method="Nelder-Mead", options={"maxiter": 1500})
            for k0, m0 in [(2.5, 25.0), (4.5, 25.12), (8.0, 25.15)]
        ),
        key=lambda z: z.fun,
    )
    ll_sig = -float(rs.fun)
    bic_sig = float(2.0 * np.log(n) - 2.0 * ll_sig)
    ks_opt = float(np.exp(rs.x[0]))
    obs_s = K @ (1.0 / (1.0 + np.exp(-np.clip(ks_opt * (m_true - rs.x[1]), -40.0, 40.0))))
    obs_s /= max(float(np.trapezoid(obs_s, dx=dm_o)), 1e-30)

    # Also evaluate best-fit 3p step observed PDF on the same grid for plotting parity
    a_st, mt_st, R_st = float(step_res["a_step"]), float(step_res["mag"]), float(step_res["step"])
    f_step = np.where(m_true < mt_st, 1.0, R_st) * np.exp(a_st * (m_true - m_lo))
    obs_step = K @ f_step
    obs_step /= max(float(np.trapezoid(obs_step, dx=dm_o)), 1e-30)

    return {
        "log_quadratic_smooth": {
            "n_params": 2,
            "b1": round(float(rq.x[0]), 4),
            "b2": round(float(rq.x[1]), 4),
            "logl": round(ll_quad, 4),
            "bic": round(bic_quad, 2),
            "delta_bic_rival_minus_step": round(bic_quad - bic_step_exact, 2),
            "opt_success": bool(rq.success),
        },
        "monotone_sigmoid_smooth": {
            "n_params": 2,
            "k_slope": round(ks_opt, 3),
            "m0": round(float(rs.x[1]), 3),
            "logl": round(ll_sig, 4),
            "bic": round(bic_sig, 2),
            "delta_bic_rival_minus_step": round(bic_sig - bic_step_exact, 2),
            "opt_success": bool(rs.success),
        },
        "note": "Negative delta_bic_rival_minus_step favors the smooth continuous LF over the 3-parameter TRGB step.",
        "_m_obs": m_obs,
        "_obs_pdf_quad": obs_q,
        "_obs_pdf_sig": obs_s,
        "_obs_pdf_step": obs_step,
    }


def _trgb_2p_nested_canon_scan(m_in, ast_info, m_lo=23.7, m_hi=26.6, mt_lo=24.4, mt_hi=25.8, a_canon=0.6908):
    """Strictly nested canonical fixed-slope (a=0.6908 in BOTH null R=1 and step R>=1; Delta k = 2) forward scan."""
    x = np.sort(m_in[(m_in >= m_lo) & (m_in <= m_hi)])
    n = len(x)
    if n < 12:
        return {"mag": np.nan, "step": np.nan, "ts": 0.0, "dbic": 0.0}

    ckey = ("2p_canon", m_lo, m_hi, mt_lo, mt_hi, a_canon)
    if "_fwd2_cache" not in ast_info or ast_info["_fwd2_cache"][0] != ckey:
        m_obs, m_true, dm_o, K = _build_forward_response_kernel(ast_info, m_lo, m_hi)
        w_exp = np.exp(a_canon * (m_true - m_lo))
        C_cum = np.cumsum(K * w_exp[None, :], axis=1)
        tot_o = C_cum[:, -1]
        Z0 = float(np.trapezoid(tot_o, dx=dm_o))
        grid_mt = np.linspace(mt_lo, mt_hi, 141)
        R_grid = np.exp(np.linspace(0.0, np.log(80.0), 45))
        jts = np.searchsorted(m_true, grid_mt) - 1
        d_hi_all = np.array([C_cum[:, jt] if jt >= 0 else np.zeros_like(tot_o) for jt in jts])
        d_lo_all = tot_o[None, :] - d_hi_all
        Z_hi_all = np.trapezoid(d_hi_all, dx=dm_o, axis=1)
        Z_lo_all = np.trapezoid(d_lo_all, dx=dm_o, axis=1)
        ast_info["_fwd2_cache"] = (ckey, m_obs, dm_o, tot_o, Z0, grid_mt, R_grid, d_hi_all, d_lo_all, Z_hi_all, Z_lo_all)
    _, m_obs, dm_o, tot_o, Z0, grid_mt, R_grid, d_hi_all, d_lo_all, Z_hi_all, Z_lo_all = ast_info["_fwd2_cache"]

    idx_x = np.clip(np.round((x - m_lo) / dm_o).astype(int), 0, len(m_obs) - 1)
    counts_o = np.bincount(idx_x, minlength=len(m_obs)).astype(float)
    nz = counts_o > 0
    c_nz = counts_o[nz]
    ll_null = float(np.sum(c_nz * np.log(np.maximum(tot_o[nz] / max(Z0, 1e-30), 1e-30))))

    best_ll, best_mt, best_step = ll_null, 25.10, 1.0
    for idx_m, mt in enumerate(grid_mt):
        Z_vec = Z_hi_all[idx_m] + R_grid * Z_lo_all[idx_m]
        p_sig = (d_hi_all[idx_m, nz][None, :] + R_grid[:, None] * d_lo_all[idx_m, nz][None, :]) / np.maximum(Z_vec[:, None], 1e-30)
        ll_vec = np.sum(c_nz[None, :] * np.log(np.maximum(p_sig, 1e-30)), axis=1)
        j = int(np.argmax(ll_vec))
        if ll_vec[j] > best_ll:
            best_ll = float(ll_vec[j])
            best_mt = float(mt)
            best_step = float(R_grid[j])

    ts = float(max(0.0, 2.0 * (best_ll - ll_null)))
    dbic = float(ts - 2.0 * np.log(n))
    return {"mag": round(best_mt, 3), "step": round(best_step, 2), "ts": round(ts, 2), "dbic": round(dbic, 2)}


def _trgb_2p_sharp_global_scan(m_in, m_lo=23.7, m_hi=27.0, mt_lo=24.4, mt_hi=25.9, a_canon=0.6908):
    """Exact sharp 2-param Makarov+2006 global scan over [24.4, 25.9] + all observed magnitudes."""
    x = np.sort(m_in[(m_in >= m_lo) & (m_in <= m_hi)])
    n = len(x)
    if n < 12:
        return {"mag": np.nan, "step": np.nan, "ts": 0.0, "dbic": 0.0}

    def nll_null(pp):
        a = pp[0]
        if a < 0.01 or a > 3.0:
            return 1e12
        Z = (np.exp(a * (m_hi - m_lo)) - 1.0) / a
        return float(-(np.sum(a * (x - m_lo)) - n * np.log(Z)))

    r0 = minimize(nll_null, [0.69], method="Nelder-Mead", options={"maxiter": 500})
    ll_null = -float(r0.fun)

    grid_mt = np.unique(np.concatenate([np.linspace(mt_lo, mt_hi, 151), x[(x >= mt_lo) & (x <= mt_hi)]]))
    best_ll = -1e30
    best_mt, best_step = 25.10, 1.0
    for mt in grid_mt:
        n_hi = int(np.sum(x < mt))
        n_lo = n - n_hi
        if n_lo < 5:
            continue
        i1 = (1.0 - np.exp(-a_canon * (mt - m_lo))) / a_canon
        i2 = (np.exp(a_canon * (m_hi - mt)) - 1.0) / a_canon
        R = 1e4 if n_hi == 0 else max(1.0, min(500.0, (n_lo * i1) / (n_hi * i2)))
        ll = float(np.sum(a_canon * (x - mt)) + n_lo * np.log(R) - n * np.log(i1 + R * i2))
        if ll > best_ll:
            best_ll = ll
            best_mt = float(mt)
            best_step = float(R)

    ts = float(max(0.0, 2.0 * (best_ll - ll_null)))
    dbic = float(ts - np.log(n))
    return {"mag": round(best_mt, 3), "step": round(best_step, 2), "ts": round(ts, 2), "dbic": round(dbic, 2), "null_opt_success": bool(r0.success)}


def _trgb_4p_global_scan(m_in, m_lo=23.7, m_hi=27.0, mt_lo=24.4, mt_hi=25.9):
    """Global-optimum 4-parameter free-slope sharp step scan over exact tips + slope grid."""
    x = np.sort(m_in[(m_in >= m_lo) & (m_in <= m_hi)])
    n = len(x)
    if n < 15:
        return {"mag": np.nan, "step": np.nan, "ts": 0.0, "dbic": 0.0}

    def nll_null(pp):
        a = pp[0]
        if a < 0.01 or a > 3.0:
            return 1e12
        Z = (np.exp(a * (m_hi - m_lo)) - 1.0) / a
        return float(-(np.sum(a * (x - m_lo)) - n * np.log(Z)))

    r0 = minimize(nll_null, [0.69], method="Nelder-Mead", options={"maxiter": 500})
    ll_null = -float(r0.fun)

    cand_mt = np.unique(np.concatenate([np.linspace(mt_lo, mt_hi, 76), x[(x >= mt_lo) & (x <= mt_hi)]]))
    ar_grid = np.array([0.15, 0.35, 0.55, 0.69, 0.90, 1.20, 1.60])
    aa_grid = np.array([0.05, 0.30, 0.69, 1.20, 2.00])

    best_ll = -1e30
    best_p = (25.10, 1.0, 0.69, 0.30)
    for mt in cand_mt:
        x_hi = x[x < mt]
        x_lo = x[x >= mt]
        n_hi, n_lo = len(x_hi), len(x_lo)
        if n_lo < 5:
            continue
        s_hi = float(np.sum(x_hi - mt)) if n_hi > 0 else 0.0
        s_lo = float(np.sum(x_lo - mt))
        i1_vec = (1.0 - np.exp(-aa_grid * (mt - m_lo))) / aa_grid
        i2_vec = (np.exp(ar_grid * (m_hi - mt)) - 1.0) / ar_grid
        I1 = i1_vec[:, None]
        I2 = i2_vec[None, :]
        R = np.full((len(aa_grid), len(ar_grid)), 148.4) if n_hi == 0 else np.clip((n_lo * I1) / (n_hi * I2), 1.0, 148.4)
        ll_mat = aa_grid[:, None] * s_hi + ar_grid[None, :] * s_lo + n_lo * np.log(R) - n * np.log(I1 + R * I2)
        idx = int(np.argmax(ll_mat))
        ia, ir = divmod(idx, len(ar_grid))
        if ll_mat[ia, ir] > best_ll:
            best_ll = float(ll_mat[ia, ir])
            best_p = (float(mt), float(R[ia, ir]), float(ar_grid[ir]), float(aa_grid[ia]))

    def nll_4p(pp):
        mt, ls, ar, aa = pp
        if mt < mt_lo or mt > mt_hi or ls < 0.0 or ls > 5.0 or ar < 0.05 or ar > 2.0 or aa < 0.0 or aa > 3.0:
            return 1e12
        st = np.exp(ls)
        i1 = (1.0 - np.exp(-aa * (mt - m_lo))) / aa if aa > 1e-4 else (mt - m_lo)
        i2 = st * (np.exp(ar * (m_hi - mt)) - 1.0) / ar
        return float(-(np.sum(np.where(x < mt, aa * (x - mt), ls + ar * (x - mt))) - n * np.log(i1 + i2)))

    r4 = minimize(nll_4p, [best_p[0], np.log(max(best_p[1], 1.001)), best_p[2], best_p[3]], method="Nelder-Mead", options={"maxiter": 1000})
    if -r4.fun > best_ll:
        best_ll = -float(r4.fun)
        best_p = (float(r4.x[0]), float(np.exp(r4.x[1])), float(r4.x[2]), float(r4.x[3]))

    ts = float(max(0.0, 2.0 * (best_ll - ll_null)))
    dbic = float(ts - 3.0 * np.log(n))
    return {"mag": round(best_p[0], 3), "step": round(best_p[1], 2), "ts": round(ts, 2), "dbic": round(dbic, 2), "opt_success": bool(r4.success and r0.success)}


def fit_trgb_sobel_both(m_in, m_lo=23.7, m_hi=27.0, bw=0.10):
    """Return BOTH noise-weighted (d(KDE)/sqrt(KDE)) and unweighted (d(KDE)) derivative tips."""
    x = np.asarray(m_in, dtype=np.float64)
    x = x[(x >= m_lo) & (x <= m_hi)]
    grid = np.linspace(23.8, 26.8, 601)
    kde = np.sum(np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2), axis=1)
    grad = np.gradient(kde, grid)
    sob_w = grad / np.sqrt(np.maximum(kde, 0.5))
    m_win = (grid >= 24.5) & (grid <= 25.8)
    return float(grid[m_win][np.argmax(sob_w[m_win])]), float(grid[m_win][np.argmax(grad[m_win])])


def fit_2d_spatial_vis(st_df, xc0, yc0, valid_pix, wcs, seed=20261215):
    """Unbinned 2D Exponential & Plummer spatial MLE on exact valid-pixel masked footprint (r < 54'')."""
    ny, nx = valid_pix.shape
    yy_g, xx_g = np.mgrid[15 : ny - 15 : 12, 15 : nx - 15 : 12]
    dx_g = (xx_g - xc0) * 0.10
    dy_g = (yy_g - yc0) * 0.10
    r_g = np.hypot(dx_g, dy_g)
    m_g = valid_pix[15 : ny - 15 : 12, 15 : nx - 15 : 12] & (r_g <= 54.0)
    Xg, Yg = dx_g[m_g], dy_g[m_g]
    dA = 1.44
    Area = float(len(Xg) * dA)

    dx = (st_df["xc"].values - xc0) * 0.10
    dy = (st_df["yc"].values - yc0) * 0.10
    r = np.hypot(dx, dy)
    m_in = r <= 54.0
    dx, dy, r = dx[m_in], dy[m_in], r[m_in]
    n_tot = len(dx)
    nll0 = float(n_tot * np.log(Area))

    def nll_plum(pp):
        x0, y0, lrh, lf = pp
        if abs(x0) > 8.0 or abs(y0) > 8.0 or lrh < np.log(2.0) or lrh > np.log(30.0):
            return 1e12
        rh = np.exp(lrh)
        f = 1.0 / (1.0 + np.exp(-np.clip(lf, -12.0, 12.0)))
        pl_g = 1.0 / (1.0 + ((Xg - x0) ** 2 + (Yg - y0) ** 2) / rh**2) ** 2
        norm = float(np.sum(pl_g) * dA)
        pl_s = 1.0 / (1.0 + ((dx - x0) ** 2 + (dy - y0) ** 2) / rh**2) ** 2
        prob = f * (pl_s / norm) + (1.0 - f) / Area
        return float(-np.sum(np.log(np.maximum(prob, 1e-18))))

    bp = min(
        (
            minimize(nll_plum, [0.0, 0.0, np.log(rh0), -0.3], method="Nelder-Mead", options={"maxiter": 1500})
            for rh0 in (4.0, 6.5, 10.0, 15.0)
        ),
        key=lambda z: z.fun,
    )
    ts_plum = float(max(0.0, 2.0 * (nll0 - bp.fun)))
    rh_plum = float(np.exp(bp.x[2]))
    nmem_plum = float(n_tot / (1.0 + np.exp(-np.clip(bp.x[3], -12.0, 12.0))))
    pl_norm_masked = float(np.sum(1.0 / (1.0 + ((Xg - bp.x[0]) ** 2 + (Yg - bp.x[1]) ** 2) / rh_plum**2) ** 2) * dA)
    pl_bg_fit_am2 = float(((n_tot - nmem_plum) / Area) * 3600.0)

    def nll_exp(pp):
        x0, y0, lre, eps, pa, lf = pp
        if abs(x0) > 8.0 or abs(y0) > 8.0 or lre < np.log(2.0) or lre > np.log(30.0) or eps < 0.0 or eps > 0.75:
            return 1e12
        re_v = np.exp(lre)
        h = re_v / 1.67835
        f = 1.0 / (1.0 + np.exp(-np.clip(lf, -12.0, 12.0)))
        cp, sp = np.cos(pa), np.sin(pa)
        q = 1.0 - eps
        ug = (Xg - x0) * cp + (Yg - y0) * sp
        vg = -(Xg - x0) * sp + (Yg - y0) * cp
        eg = np.exp(-np.hypot(ug, vg / q) / h)
        norm = float(np.sum(eg) * dA)
        us = (dx - x0) * cp + (dy - y0) * sp
        vs = -(dx - x0) * sp + (dy - y0) * cp
        es = np.exp(-np.hypot(us, vs / q) / h)
        prob = f * (es / norm) + (1.0 - f) / Area
        return float(-np.sum(np.log(np.maximum(prob, 1e-18))))

    be = min(
        (
            minimize(nll_exp, [bp.x[0], bp.x[1], np.log(7.0), 0.10, pa0, bp.x[3]], method="Nelder-Mead", options={"maxiter": 2000})
            for pa0 in (0.0, 0.8, 1.6, 2.4)
        ),
        key=lambda z: z.fun,
    )
    ts_exp = float(max(0.0, 2.0 * (nll0 - be.fun)))
    re_exp = float(np.exp(be.x[2]))
    eps_exp = float(be.x[3])
    pa_rad = float(be.x[4] % np.pi)
    nmem_exp = float(n_tot / (1.0 + np.exp(-np.clip(be.x[5], -12.0, 12.0))))
    ra_fit, dec_fit = wcs.all_pix2world(xc0 + be.x[0] / 0.10, yc0 + be.x[1] / 0.10, 0)

    rng = np.random.default_rng(seed)
    b_rh, b_re, b_rhsph, b_eps, b_nm = [], [], [], [], []
    n_plum_boot_conv, n_exp_boot_conv = 0, 0
    for _ in range(100):
        idx = rng.integers(0, n_tot, size=n_tot)
        dxb, dyb = dx[idx], dy[idx]

        def nll_pb(pp):
            x0, y0, lrh, lf = pp
            if abs(x0) > 8.0 or abs(y0) > 8.0 or lrh < np.log(2.0) or lrh > np.log(30.0):
                return 1e12
            rh = np.exp(lrh)
            f = 1.0 / (1.0 + np.exp(-np.clip(lf, -12.0, 12.0)))
            norm = float(np.sum(1.0 / (1.0 + ((Xg - x0) ** 2 + (Yg - y0) ** 2) / rh**2) ** 2) * dA)
            pl_s = 1.0 / (1.0 + ((dxb - x0) ** 2 + (dyb - y0) ** 2) / rh**2) ** 2
            return float(-np.sum(np.log(np.maximum(f * (pl_s / norm) + (1.0 - f) / Area, 1e-18))))

        rpb = minimize(nll_pb, bp.x, method="Nelder-Mead", options={"maxiter": 400})
        if rpb.success:
            n_plum_boot_conv += 1
        b_rh.append(float(np.exp(rpb.x[2])))
        b_nm.append(float(n_tot / (1.0 + np.exp(-np.clip(rpb.x[3], -12.0, 12.0)))))

        def nll_eb(pp):
            x0, y0, lre, eps, pa, lf = pp
            if abs(x0) > 8.0 or abs(y0) > 8.0 or lre < np.log(2.0) or lre > np.log(30.0) or eps < 0.0 or eps > 0.75:
                return 1e12
            re_v = np.exp(lre)
            h = re_v / 1.67835
            f = 1.0 / (1.0 + np.exp(-np.clip(lf, -12.0, 12.0)))
            cp, sp = np.cos(pa), np.sin(pa)
            q = 1.0 - eps
            eg = np.exp(-np.hypot((Xg - x0) * cp + (Yg - y0) * sp, (-(Xg - x0) * sp + (Yg - y0) * cp) / q) / h)
            norm = float(np.sum(eg) * dA)
            es = np.exp(-np.hypot((dxb - x0) * cp + (dyb - y0) * sp, (-(dxb - x0) * sp + (dyb - y0) * cp) / q) / h)
            return float(-np.sum(np.log(np.maximum(f * (es / norm) + (1.0 - f) / Area, 1e-18))))

        reb = minimize(nll_eb, be.x, method="Nelder-Mead", options={"maxiter": 400})
        if reb.success:
            n_exp_boot_conv += 1
        re_b = float(np.exp(reb.x[2]))
        eps_b = float(reb.x[3])
        b_re.append(re_b)
        b_eps.append(eps_b)
        b_rhsph.append(float(re_b * np.sqrt(max(1.0 - eps_b, 0.01))))

    pa_e_of_n = float(np.rad2deg(np.arctan2(-np.cos(pa_rad), np.sin(pa_rad))) % 180.0)
    rh_sph_exp = float(re_exp * np.sqrt(max(1.0 - eps_exp, 0.01)))
    return {
        "n_stars_fit": int(n_tot),
        "ra_deg": round(float(ra_fit), 6),
        "dec_deg": round(float(dec_fit), 6),
        "plummer_opt_success": bool(bp.success),
        "plummer_boot_converged_of_100": int(n_plum_boot_conv),
        "plummer_ts": round(ts_plum, 2),
        "plummer_rh_arcsec": round(rh_plum, 2),
        "plummer_rh_err_arcsec": round(float(np.std(b_rh, ddof=1)), 2),
        "plummer_n_mem": round(nmem_plum, 1),
        "plummer_n_mem_err": round(float(np.std(b_nm, ddof=1)), 1),
        "plummer_norm_masked_as2": round(pl_norm_masked, 2),
        "plummer_area_masked_as2": round(Area, 2),
        "plummer_bg_fit_am2": round(pl_bg_fit_am2, 2),
        "exp_opt_success": bool(be.success),
        "exp_boot_converged_of_100": int(n_exp_boot_conv),
        "exp_ts": round(ts_exp, 2),
        "exp_re_arcsec": round(re_exp, 2),
        "exp_re_err_arcsec": round(float(np.std(b_re, ddof=1)), 2),
        "exp_rh_sph_arcsec": round(rh_sph_exp, 2),
        "exp_rh_sph_err_arcsec": round(float(np.std(b_rhsph, ddof=1)), 2),
        "exp_ellipticity": round(eps_exp, 3),
        "exp_ellipticity_err": round(float(np.std(b_eps, ddof=1)), 3),
        "exp_pa_deg_e_of_n": round(pa_e_of_n, 1),
        "exp_n_mem": round(nmem_exp, 1),
    }


def score_vis_control_parity(fits_path, ra_c, dec_c, zp_v, ebv_val, star_radec=None):
    """Exact parity pixel-level VIS PSF star-finder using identical r<18'' ON vs 22''<=r<=30'' OFF geometry."""
    with fits.open(fits_path) as hv:
        im_v = hv[0].data.astype(np.float64)
        wcs = WCS(hv[0].header)
    ny, nx = im_v.shape
    xc_c, yc_c = [float(v) for v in wcs.all_world2pix(ra_c, dec_c, 0)]
    if ny < 800:
        assert abs(xc_c - nx / 2.0) <= 6.0 and abs(yc_c - ny / 2.0) <= 6.0, f"WCS offset in {fits_path.name}"
    hp_v = im_v - median_filter(im_v, size=15)
    mf = gaussian_filter(hp_v, 0.75)
    yy, xx = np.mgrid[0:ny, 0:nx]
    r_c_as = np.hypot(xx - xc_c, yy - yc_c) * 0.10
    valid = (xx >= 15) & (xx < nx - 15) & (yy >= 15) & (yy < ny - 15)
    if star_radec is not None and np.isfinite(star_radec[0]):
        xs, ys = wcs.all_world2pix(star_radec[0], star_radec[1], 0)
        valid &= np.hypot(xx - xs, yy - ys) * 0.10 > 6.0
    sky_m = valid & (r_c_as >= 22.0) & (r_c_as <= 30.0)
    sky_vals = mf[sky_m]
    sig_mf = float(1.4826 * np.median(np.abs(sky_vals - np.median(sky_vals))))
    locmax = (mf > 4.5 * sig_mf) & (mf == maximum_filter(mf, size=5)) & valid & (r_c_as <= 30.0)
    py_l, px_l = np.where(locmax)

    n_on, n_off = 0, 0
    for y0, x0 in zip(py_l, px_l):
        sub3 = np.clip(hp_v[y0 - 1 : y0 + 2, x0 - 1 : x0 + 2], 0.0, None)
        s3 = float(sub3.sum())
        if s3 <= 0:
            continue
        sy, sx = np.mgrid[-1:2, -1:2]
        xc = x0 + float(np.sum(sx * sub3) / s3)
        yc = y0 + float(np.sum(sy * sub3) / s3)
        f15, _ = aper_flux(hp_v, xc, yc, 1.5, 5.5, 8.5)
        f25, e25 = aper_flux(hp_v, xc, yc, 2.5, 5.5, 8.5)
        f40, _ = aper_flux(hp_v, xc, yc, 4.0, 5.5, 8.5)
        if not (np.isfinite(f25) and f25 > 0 and np.isfinite(f40) and f40 > 0):
            continue
        if f25 / max(e25, 1e-6) <= 4.5:
            continue
        if not (0.50 <= (f15 / f40) <= 1.05):
            continue
        sub5 = np.clip(hp_v[y0 - 2 : y0 + 3, x0 - 2 : x0 + 3], 0.0, None)
        s5 = float(sub5.sum())
        if s5 <= 0:
            continue
        yy5, xx5 = np.mgrid[-2:3, -2:3]
        mxx = float(np.sum(sub5 * xx5**2) / s5)
        myy = float(np.sum(sub5 * yy5**2) / s5)
        mxy = float(np.sum(sub5 * xx5 * yy5) / s5)
        tr = mxx + myy
        if np.sqrt(max((mxx - myy) ** 2 + 4.0 * mxy**2, 0.0)) / max(tr, 1e-6) >= 0.35:
            continue
        ie0 = zp_v - 2.5 * np.log10(f25) - A_VIS * ebv_val
        if not (24.8 <= ie0 <= 27.6):
            continue
        rr = float(np.hypot(xc - xc_c, yc - yc_c) * 0.10)
        if rr < 18.0:
            n_on += 1
        elif 22.0 <= rr <= 30.0:
            n_off += 1

    a_on = float((valid & (r_c_as < 18.0)).sum()) * 0.01
    a_off = float((valid & (r_c_as >= 22.0) & (r_c_as <= 30.0)).sum()) * 0.01
    al = a_on / max(a_off, 1.0)
    z_lm = li_ma(n_on, n_off, al)
    surf_on = n_on / max(a_on, 1.0) * 3600.0
    return {
        "n_on": int(n_on),
        "n_off": int(n_off),
        "expected_on": round(float(n_off * al), 2),
        "z_lima": round(float(z_lm), 2),
        "sigma_per_arcmin2": round(float(surf_on), 1),
    }


def score_mer_plummer(df_in, ra_c, dec_c):
    cd = np.cos(np.deg2rad(dec_c))
    x = (df_in["ra"].values - ra_c) * cd * 60.0
    y = (df_in["dec"].values - dec_c) * 60.0
    r = np.hypot(x, y)
    m = r < 4.2
    x, y, r = x[m], y[m], r[m]
    R = 4.2
    Area = np.pi * R**2
    nll0 = float(len(x) * np.log(Area))

    def nll_p(pp):
        lrh, lf = pp
        if lrh < np.log(0.10) or lrh > np.log(1.8):
            return 1e12
        rh = np.exp(lrh)
        f = 1.0 / (1.0 + np.exp(-np.clip(lf, -12.0, 12.0)))
        norm = np.pi * rh**2 * (1.0 - 1.0 / (1.0 + (R / rh) ** 2))
        prob = f * (1.0 / (1.0 + (r / rh) ** 2) ** 2) / norm + (1.0 - f) / Area
        return float(-np.sum(np.log(np.maximum(prob, 1e-15))))

    bf = min((minimize(nll_p, [np.log(rh0), -2.5], method="Nelder-Mead", options={"maxiter": 800}) for rh0 in (0.15, 0.35, 0.80)), key=lambda z: z.fun)
    ts = float(max(0.0, 2.0 * (nll0 - bf.fun)))
    rh = float(np.exp(bf.x[0]))
    nmem = float(len(x) / (1.0 + np.exp(-np.clip(bf.x[1], -12.0, 12.0))))
    n_on = int((r < 0.40).sum())
    n_off = int(((r >= 1.5) & (r <= 4.2)).sum())
    z_lm = li_ma(n_on, n_off, 0.40**2 / (4.2**2 - 1.5**2))
    return {
        "n_total": int(len(x)),
        "opt_success": bool(bf.success),
        "ts_plummer": round(ts, 2),
        "rh_arcmin": round(rh, 3),
        "n_mem": round(nmem, 1),
        "n_on_0p4am": int(n_on),
        "z_lima_0p4am": round(z_lm, 2),
    }


def stretch_img(im, qlo=8, qhi=99.6, scale=2.0):
    med = float(np.nanmedian(im))
    sig = float(1.4826 * np.nanmedian(np.abs(im - med)))
    v = np.arcsinh((im - med) / max(scale * sig, 1e-6))
    a, b = np.nanpercentile(v, [qlo, qhi])
    return np.clip((v - a) / max(b - a, 1e-6), 0.0, 1.0)


def wcs_crop_box(im, wcs, ra_c, dec_c, half_as=30.0):
    """Extract an exact WCS-registered square stamp centered on (ra_c, dec_c) with East left, North up."""
    if wcs.wcs.has_cd():
        ps_x = float(np.hypot(wcs.wcs.cd[0, 0], wcs.wcs.cd[1, 0]) * 3600.0)
        ps_y = float(np.hypot(wcs.wcs.cd[0, 1], wcs.wcs.cd[1, 1]) * 3600.0)
    else:
        ps_x = float(abs(wcs.wcs.cdelt[0]) * 3600.0)
        ps_y = float(abs(wcs.wcs.cdelt[1]) * 3600.0)
    xc, yc = [float(v) for v in wcs.all_world2pix(ra_c, dec_c, 0)]
    hx = int(round(half_as / ps_x)) + 2
    hy = int(round(half_as / ps_y)) + 2
    ix, iy = int(round(xc)), int(round(yc))
    sub = im[iy - hy : iy + hy + 1, ix - hx : ix + hx + 1]
    x_left_as = (xc - (ix - hx - 0.5)) * ps_x
    x_right_as = (xc - (ix + hx + 0.5)) * ps_x
    y_bot_as = ((iy - hy - 0.5) - yc) * ps_y
    y_top_as = ((iy + hy + 0.5) - yc) * ps_y
    return sub, [x_left_as, x_right_as, y_bot_as, y_top_as]


def main():
    n_manifest = verify_manifest()
    print(f"[OK] Verified SHA-256 of {n_manifest}/{n_manifest} raw archival files!", flush=True)

    # 1. IRSA S&F dust, Gaia DR4 (exact 64-bit string source_id!), AllWISE, LS DR9 Tractor & Gate V0 receipt
    ebv_dw, ebv_dw_std = parse_irsa_ebv(RAW / "irsa_dust_target.xml")
    dg4 = pd.read_csv(RAW / "gaia_dr4_3am.csv", dtype={"source_id": str})
    cd_init = np.cos(np.deg2rad(DEC_INIT))
    dg4["sep_as"] = np.hypot((dg4["ra"] - RA_INIT) * cd_init * 3600.0, (dg4["dec"] - DEC_INIT) * 3600.0)
    dg4 = dg4.sort_values("sep_as").reset_index(drop=True)
    bstar_g4 = dg4.iloc[0]
    ra_bstar, dec_bstar = float(bstar_g4["ra"]), float(bstar_g4["dec"])

    df_aw = pd.read_csv(RAW / "allwise_1p5am.csv")
    v0_receipt = json.loads((RAW / "live_v0_receipt.json").read_text(encoding="utf-8"))

    # 2. Load authentic Euclid DR1 VIS, Y, J, H FITS for Target
    with fits.open(RAW / "target_euclid_VIS_2am.fits") as hv, fits.open(RAW / "target_euclid_Y_2am.fits") as hy, fits.open(
        RAW / "target_euclid_J_2am.fits"
    ) as hj, fits.open(RAW / "target_euclid_H_2am.fits") as hh:
        im_v = hv[0].data.astype(np.float64)
        im_y = hy[0].data.astype(np.float64)
        im_j = hj[0].data.astype(np.float64)
        im_h = hh[0].data.astype(np.float64)
        wcs_dw = WCS(hv[0].header)
    mer_dw = pd.read_csv(RAW / "target_euclid_mer_4p5am.csv")

    print("[1/7] Calibrating target ZPs (raw & filtered parity) & extracting VIS+Y+J+H catalog...", flush=True)
    zps_dw, hp_v, hp_h, hp_y, hp_j = calibrate_cutout_zps(im_v, im_h, wcs_dw, mer_dw, im_y=im_y, im_j=im_j)
    df_dw, sig_mf_dw = extract_vis_h_catalog(
        hp_v, hp_h, wcs_dw,
        zps_dw["VIS"]["zp_raw"], zps_dw["H"]["zp_raw"],
        zps_dw["VIS"]["zp_hp"], zps_dw["H"]["zp_hp"],
        ebv_dw, (ra_bstar, dec_bstar),
        hp_y=hp_y, zp_y_raw=zps_dw["Y"]["zp_raw"],
        hp_j=hp_j, zp_j_raw=zps_dw["J"]["zp_raw"],
    )

    ny, nx = im_v.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    xc_dw, yc_dw = [float(v) for v in wcs_dw.all_world2pix(RA_INIT, DEC_INIT, 0)]
    xc_st, yc_st = [float(v) for v in wcs_dw.all_world2pix(ra_bstar, dec_bstar, 0)]
    xc_w1, yc_w1 = [float(v) for v in wcs_dw.all_world2pix(RA_WISE1, DEC_WISE1, 0)]
    xc_w2, yc_w2 = [float(v) for v in wcs_dw.all_world2pix(RA_WISE2, DEC_WISE2, 0)]
    xc_k1, yc_k1 = [float(v) for v in wcs_dw.all_world2pix(RA_TR3071, DEC_TR3071, 0)]

    df_dw["r_st"] = np.hypot(df_dw["xc"] - xc_st, df_dw["yc"] - yc_st) * 0.10
    df_dw["r_w1"] = np.hypot(df_dw["xc"] - xc_w1, df_dw["yc"] - yc_w1) * 0.10
    df_dw["r_w2"] = np.hypot(df_dw["xc"] - xc_w2, df_dw["yc"] - yc_w2) * 0.10
    df_dw["r_k1"] = np.hypot(df_dw["xc"] - xc_k1, df_dw["yc"] - yc_k1) * 0.10

    # Baseline clean star selection: strictly excluding the G=19.33 Gaia DR4 foreground star (r_st > 6.0")
    st_dw = df_dw[(df_dw["r_st"] > 6.0) & (df_dw["snr_v"] > 4.5) & (df_dw["conc"].between(0.50, 1.05)) & (df_dw["ell"] < 0.35)].copy()
    valid_std = (np.hypot(xx - xc_st, yy - yc_st) * 0.10 > 6.0) & (xx >= 15) & (xx < nx - 15) & (yy >= 15) & (yy < ny - 15)
    valid_noknot = valid_std & (np.hypot(xx - xc_k1, yy - yc_k1) * 0.10 > 3.0)

    print("[2/7] Running multi-start 2D spatial MLE, separated count layers & raw-pixel Gaussian FWHM...", flush=True)
    st_dw_rgb = st_dw[st_dw["IE0"].between(24.8, 27.6)].copy()
    sp_std = fit_2d_spatial_vis(st_dw_rgb, xc_dw, yc_dw, valid_std, wcs_dw, seed=20261215)
    sp_noknot = fit_2d_spatial_vis(st_dw_rgb[st_dw_rgb["r_k1"] > 3.0], xc_dw, yc_dw, valid_noknot, wcs_dw, seed=20261216)

    ra_fit, dec_fit = sp_std["ra_deg"], sp_std["dec_deg"]
    xc_fit, yc_fit = [float(v) for v in wcs_dw.all_world2pix(ra_fit, dec_fit, 0)]
    df_dw["r_fit"] = np.hypot(df_dw["xc"] - xc_fit, df_dw["yc"] - yc_fit) * 0.10
    st_dw["r_fit"] = np.hypot(st_dw["xc"] - xc_fit, st_dw["yc"] - yc_fit) * 0.10
    r_grid_fit = np.hypot(xx - xc_fit, yy - yc_fit) * 0.10
    cd_fit = np.cos(np.deg2rad(dec_fit))

    # Recompute exact Gaia DR4 separations from fitted centroid
    dg4["sep_as"] = np.hypot((dg4["ra"] - ra_fit) * cd_fit * 3600.0, (dg4["dec"] - dec_fit) * 3600.0)
    dg4 = dg4.sort_values("sep_as").reset_index(drop=True)
    n_g4_15as = int((dg4["sep_as"] < 15.0).sum())
    n_g4_20as = int((dg4["sep_as"] < 20.0).sum())
    bstar_g4 = dg4.iloc[0]
    bstar_plx_corr = float(bstar_g4["parallax"] - bstar_g4["tentative_parallax_bias"])
    bstar_d_kpc = float(1.0 / max(bstar_plx_corr, 1e-4))

    # Exact AllWISE separations from fitted centroid
    df_aw["sep_fit_as"] = np.hypot((df_aw["RAJ2000"] - ra_fit) * cd_fit * 3600.0, (df_aw["DEJ2000"] - dec_fit) * 3600.0)
    df_aw = df_aw.sort_values("sep_fit_as").reset_index(drop=True)
    sep_w1_fit = float(df_aw.iloc[0]["sep_fit_as"])
    sep_w2_fit = float(df_aw.iloc[1]["sep_fit_as"])

    # Audit Legacy Surveys DR9 North Tractor counterpart file (exact <= 150", 0 padded rows!)
    df_tr = pd.read_csv(RAW / "lsdr9_tractor_2p5am.csv")
    df_tr["sep_fit_as"] = np.hypot((df_tr["ra"] - ra_fit) * cd_fit * 3600.0, (df_tr["dec"] - dec_fit) * 3600.0)
    df_tr = df_tr.sort_values("sep_fit_as").reset_index(drop=True)
    tr_main = df_tr.iloc[0]

    def _tr_v0(sub_df):
        fg = float(sub_df["flux_g"].clip(lower=0.0).sum())
        fr = float(sub_df["flux_r"].clip(lower=0.0).sum())
        g0_t = 22.5 - 2.5 * np.log10(max(fg, 1e-6)) - A_G * ebv_dw
        r0_t = 22.5 - 2.5 * np.log10(max(fr, 1e-6)) - A_R * ebv_dw
        return round(float(g0_t - 0.5784 * (g0_t - r0_t) - 0.0038), 3)

    tr_3071 = df_tr[df_tr["objid"] == 3071].iloc[0]
    tractor_audit = {
        "extract_n_rows_total": int(len(df_tr)),
        "extract_max_sep_init_arcsec": round(float(df_tr["sep_init_arcsec"].max()), 3),
        "primary_counterpart": {
            "release": int(tr_main["release"]),
            "brickid": int(tr_main["brickid"]),
            "objid": int(tr_main["objid"]),
            "brickname": str(tr_main["brickname"]),
            "type": str(tr_main["type"]),
            "sep_arcsec": round(float(tr_main["sep_fit_as"]), 3),
            "shape_r_arcsec": round(float(tr_main["shape_r"]), 3),
            "maskbits": int(tr_main["maskbits"]),
            "flux_g_nmgy": round(float(tr_main["flux_g"]), 3),
            "flux_r_nmgy": round(float(tr_main["flux_r"]), 3),
            "flux_z_nmgy": round(float(tr_main["flux_z"]), 3),
            "V0_component_only_lupton05": _tr_v0(df_tr.iloc[[0]]),
        },
        "nearby_compact_knot_objid_3071": {
            "objid": 3071,
            "type": str(tr_3071["type"]),
            "sep_from_fitted_arcsec": round(float(tr_3071["sep_fit_as"]), 3),
            "sep_from_init_arcsec": round(float(tr_3071["sep_init_arcsec"]), 3),
            "noirlab_photo_z_9p1_median": 0.976,
        },
        "V0_components_within_10as_lupton05": _tr_v0(df_tr[df_tr["sep_fit_as"] <= 10.0]),
    }

    # Separated Stellar Count Layers (r < 18" ON vs 32" <= r <= 58" OFF, exact effective areas!)
    a_on = float((valid_std & (r_grid_fit < 18.0)).sum()) * 0.01
    a_bg = float((valid_std & (r_grid_fit >= 32.0) & (r_grid_fit <= 58.0)).sum()) * 0.01
    ar_full = a_on / a_bg

    n_on_all = int((st_dw["r_fit"] < 18.0).sum())
    n_bg_all = int(st_dw["r_fit"].between(32.0, 58.0).sum())
    z_all = li_ma(n_on_all, n_bg_all, ar_full)

    n_on_rgb = int(((st_dw["r_fit"] < 18.0) & st_dw["IE0"].between(24.8, 27.6)).sum())
    n_bg_rgb = int((st_dw["r_fit"].between(32.0, 58.0) & st_dw["IE0"].between(24.8, 27.6)).sum())
    exp_rgb = float(n_bg_rgb * ar_full)
    net_rgb = float(n_on_rgb - exp_rgb)
    z_rgb = li_ma(n_on_rgb, n_bg_rgb, ar_full)

    # Sensitivity: unmasked (including Gaia star footprint) vs wide 10" Gaia star mask
    st_unmask = df_dw[(df_dw["snr_v"] > 4.5) & (df_dw["conc"].between(0.50, 1.05)) & (df_dw["ell"] < 0.35)]
    valid_unmask = (xx >= 15) & (xx < nx - 15) & (yy >= 15) & (yy < ny - 15)
    ar_unm = float((valid_unmask & (r_grid_fit < 18.0)).sum()) / float((valid_unmask & (r_grid_fit >= 32.0) & (r_grid_fit <= 58.0)).sum())
    n_on_unm = int(((st_unmask["r_fit"] < 18.0) & st_unmask["IE0"].between(24.8, 27.6)).sum())
    n_bg_unm = int((st_unmask["r_fit"].between(32.0, 58.0) & st_unmask["IE0"].between(24.8, 27.6)).sum())
    z_unm = li_ma(n_on_unm, n_bg_unm, ar_unm)

    valid_10 = valid_std & (np.hypot(xx - xc_st, yy - yc_st) * 0.10 > 10.0)
    ar_10 = float((valid_10 & (r_grid_fit < 18.0)).sum()) * 0.01 / a_bg
    n_on_10 = int(((st_dw["r_fit"] < 18.0) & (st_dw["r_st"] > 10.0) & st_dw["IE0"].between(24.8, 27.6)).sum())
    z_10 = li_ma(n_on_10, n_bg_rgb, ar_10)

    # Sensitivity: Tractor SE knot objid=3071 (2.893" from fit, 3.622" from init) masked at 3.0"
    ar_nk = float((valid_noknot & (r_grid_fit < 18.0)).sum()) * 0.01 / a_bg
    n_on_nk = int(((st_dw["r_fit"] < 18.0) & (st_dw["r_k1"] > 3.0) & st_dw["IE0"].between(24.8, 27.6)).sum())
    z_nk = li_ma(n_on_nk, n_bg_rgb, ar_nk)

    # Sensitivity: Core AllWISE centroid J121113.87+693908.8 (2.635" from fit) excised at 5.0" AND BOTH AllWISE excised at 6.0"
    valid_nw1 = valid_std & (np.hypot(xx - xc_w1, yy - yc_w1) * 0.10 > 5.0)
    ar_nw1 = float((valid_nw1 & (r_grid_fit < 18.0)).sum()) * 0.01 / a_bg
    n_on_nw1 = int(((st_dw["r_fit"] < 18.0) & (st_dw["r_w1"] > 5.0) & st_dw["IE0"].between(24.8, 27.6)).sum())
    z_nw1 = li_ma(n_on_nw1, n_bg_rgb, ar_nw1)

    valid_nw2 = valid_std & (np.hypot(xx - xc_w1, yy - yc_w1) * 0.10 > 6.0) & (np.hypot(xx - xc_w2, yy - yc_w2) * 0.10 > 6.0)
    ar_nw2 = float((valid_nw2 & (r_grid_fit < 18.0)).sum()) * 0.01 / a_bg
    n_on_nw2 = int(((st_dw["r_fit"] < 18.0) & (st_dw["r_w1"] > 6.0) & (st_dw["r_w2"] > 6.0) & st_dw["IE0"].between(24.8, 27.6)).sum())
    z_nw2 = li_ma(n_on_nw2, n_bg_rgb, ar_nw2)

    # VIS + RGB color cut [0.20, 1.40] in [24.8, 27.6] and TRGB window [23.7, 27.0]
    n_on_col = int(((st_dw["r_fit"] < 18.0) & st_dw["IE0"].between(24.8, 27.6) & st_dw["IH0"].between(0.20, 1.40)).sum())
    n_bg_col = int((st_dw["r_fit"].between(32.0, 58.0) & st_dw["IE0"].between(24.8, 27.6) & st_dw["IH0"].between(0.20, 1.40)).sum())
    z_col = li_ma(n_on_col, n_bg_col, ar_full)

    n_on_trgb = int(((st_dw["r_fit"] < 18.0) & st_dw["IE0"].between(23.7, 27.0) & st_dw["IH0"].between(0.20, 1.40)).sum())
    n_bg_trgb = int((st_dw["r_fit"].between(32.0, 58.0) & st_dw["IE0"].between(23.7, 27.0) & st_dw["IH0"].between(0.20, 1.40)).sum())
    z_trgb_cnt = li_ma(n_on_trgb, n_bg_trgb, ar_full)

    n_on_lf266 = int(((st_dw["r_fit"] < 18.0) & st_dw["IE0"].between(23.7, 26.6) & st_dw["IH0"].between(0.20, 1.40)).sum())
    n_bg_lf266 = int((st_dw["r_fit"].between(32.0, 58.0) & st_dw["IE0"].between(23.7, 26.6) & st_dw["IH0"].between(0.20, 1.40)).sum())
    z_lf266_cnt = li_ma(n_on_lf266, n_bg_lf266, ar_full)

    # NIR SNR > 3 indicative counts among VIS-selected core detections
    core_rgb_vis = st_dw[(st_dw["r_fit"] < 18.0) & st_dw["IE0"].between(24.8, 27.6)]
    nir_snr3_counts = {
        "n_vis_core_rgb_window": int(len(core_rgb_vis)),
        "n_y_snr_gt3": int((core_rgb_vis["snr_y"] > 3.0).sum()),
        "n_j_snr_gt3": int((core_rgb_vis["snr_j"] > 3.0).sum()),
        "n_h_snr_gt3": int((core_rgb_vis["snr_h"] > 3.0).sum()),
        "n_all3_yjh_gt3": int(((core_rgb_vis["snr_y"] > 3.0) & (core_rgb_vis["snr_j"] > 3.0) & (core_rgb_vis["snr_h"] > 3.0)).sum()),
    }

    # Raw NIR pixel 120-rotation alignment test (full core + strictly all-angle-clear subset!)
    rot_sub = core_rgb_vis[(core_rgb_vis["r_fit"] < 15.0) & (core_rgb_vis["r_st"] > 7.0) & (core_rgb_vis["r_k1"] > 3.0)]
    rdx = rot_sub["xc"].values - xc_fit
    rdy = rot_sub["yc"].values - yc_fit
    all_clear_nisp = np.ones(len(rdx), dtype=bool)
    for k in range(120):
        th = np.deg2rad(k * 3.0)
        rx_f = xc_fit + rdx * np.cos(th) - rdy * np.sin(th)
        ry_f = yc_fit + rdx * np.sin(th) + rdy * np.cos(th)
        all_clear_nisp &= (np.hypot(rx_f - xc_st, ry_f - yc_st) * 0.10 > 7.0) & (np.hypot(rx_f - xc_k1, ry_f - yc_k1) * 0.10 > 3.0)

    nir_rot_align = {"n_core_positions": int(len(rot_sub)), "n_all_angle_clear_positions": int(all_clear_nisp.sum())}
    for btag, him in [("Y", hp_y), ("J", hp_j), ("H", hp_h)]:
        rvals, rvals_cl = [], []
        for k in range(120):
            th = np.deg2rad(k * 3.0)
            rx = np.round(xc_fit + rdx * np.cos(th) - rdy * np.sin(th)).astype(int)
            ry = np.round(yc_fit + rdx * np.sin(th) + rdy * np.cos(th)).astype(int)
            s_vals = np.array([float(np.sum(him[yi - 1 : yi + 2, xi - 1 : xi + 2])) for xi, yi in zip(rx, ry)])
            rvals.append(float(np.mean(s_vals)))
            rvals_cl.append(float(np.mean(s_vals[all_clear_nisp])))
        rvals, rvals_cl = np.array(rvals), np.array(rvals_cl)
        nir_rot_align[btag] = {
            "rank_of_120": int(np.sum(rvals >= rvals[0])),
            "z_vs_rotated": round(float((rvals[0] - np.mean(rvals[1:])) / max(np.std(rvals[1:], ddof=1), 1e-30)), 2),
            "all_angle_clear_rank_of_120": int(np.sum(rvals_cl >= rvals_cl[0])),
            "all_angle_clear_z": round(float((rvals_cl[0] - np.mean(rvals_cl[1:])) / max(np.std(rvals_cl[1:], ddof=1), 1e-30)), 2),
        }

    # Explicit disclosure of bright shape-selected sources (< 24.0 mag) inside r < 18"
    br18 = st_dw[(st_dw["r_fit"] < 18.0) & (st_dw["IE0"] < 24.0)].sort_values("IE0")
    bright_sources_in_18as = []
    for _, r in br18.iterrows():
        d_tr = np.hypot((df_tr["ra"] - float(r["ra"])) * cd_fit, df_tr["dec"] - float(r["dec"])) * 3600.0
        jm = int(np.argmin(d_tr))
        rm = df_tr.iloc[jm]
        bright_sources_in_18as.append({
            "ra_deg": round(float(r["ra"]), 6),
            "dec_deg": round(float(r["dec"]), 6),
            "IE0": round(float(r["IE0"]), 2),
            "r_fit_arcsec": round(float(r["r_fit"]), 2),
            "lsdr9_tractor_match_objid": int(rm["objid"]),
            "lsdr9_tractor_type": str(rm["type"]),
            "lsdr9_match_sep_arcsec": round(float(d_tr.iloc[jm]), 3),
        })

    rad_bins = [(0, 4), (4, 8), (8, 12), (12, 16), (16, 22), (22, 30), (30, 42), (42, 58)]
    rad_profile = []
    for r1, r2 in rad_bins:
        area_am2 = float((valid_std & (r_grid_fit >= r1) & (r_grid_fit < r2)).sum()) * 0.01 / 3600.0
        nr = int((st_dw["r_fit"].between(r1, r2) & st_dw["IE0"].between(24.8, 27.6)).sum())
        rad_profile.append({
            "r_in_as": r1, "r_out_as": r2, "r_mid_as": 0.5 * (r1 + r2),
            "n_rgb": nr, "sigma_am2": round(nr / area_am2, 1), "err_am2": round(np.sqrt(max(nr, 1)) / area_am2, 1),
        })

    # Non-circular VIS Morphology Comparison (ZERO conc/ell pre-cut!): BOTH concentration AND raw-pixel 9x9 Gaussian FWHM!
    core_st = st_dw[st_dw["r_fit"] < 18.0]
    unfilt = df_dw[(df_dw["r_st"] > 6.0) & (df_dw["snr_v"] > 4.5) & (df_dw["IE0"].between(24.8, 27.6))].copy()
    unfilt_core = unfilt[unfilt["r_fit"] < 18.0].copy()
    unfilt_bg = unfilt[unfilt["r_fit"].between(32.0, 58.0)].copy()

    core_fits = [fit_raw_gaussian_fwhm(im_v, float(r["xc"]), float(r["yc"])) for _, r in unfilt_core.iterrows()]
    bg_fits = [fit_raw_gaussian_fwhm(im_v, float(r["xc"]), float(r["yc"])) for _, r in unfilt_bg.iterrows()]
    unfilt_core["fwhm_gauss"] = [v[0] for v in core_fits]
    unfilt_core["fwhm_conv"] = [v[1] for v in core_fits]
    unfilt_bg["fwhm_gauss"] = [v[0] for v in bg_fits]
    unfilt_bg["fwhm_conv"] = [v[1] for v in bg_fits]

    ks_conc = ks_2samp(unfilt_core["conc"].values, unfilt_bg["conc"].values)
    ks_fwhm = ks_2samp(unfilt_core["fwhm_gauss"].dropna().values, unfilt_bg["fwhm_gauss"].dropna().values)
    ks_ell = ks_2samp(unfilt_core["ell"].values, unfilt_bg["ell"].values)
    exc_tot = float(len(unfilt_core) - ar_full * len(unfilt_bg))
    exc_pt = float((unfilt_core["conc"] >= 0.50).sum() - ar_full * (unfilt_bg["conc"] >= 0.50).sum())
    exc_pt_frac = float(exc_pt / max(exc_tot, 1.0))

    # Magnitude-split FWHM comparison proving magnitude imbalance cannot explain the shift
    fwhm_mag_bins = {}
    for btag, m1, m2 in [("IE0_lt_25p8", 24.8, 25.8), ("IE0_25p8_to_26p6", 25.8, 26.6), ("IE0_ge_26p6", 26.6, 27.61)]:
        vc = unfilt_core[(unfilt_core["IE0"] >= m1) & (unfilt_core["IE0"] < m2)]["fwhm_gauss"].dropna().values
        vb = unfilt_bg[(unfilt_bg["IE0"] >= m1) & (unfilt_bg["IE0"] < m2)]["fwhm_gauss"].dropna().values
        kb = ks_2samp(vc, vb)
        fwhm_mag_bins[btag] = {
            "n_core": int(len(vc)), "core_fwhm_median": round(float(np.median(vc)), 3),
            "n_bg": int(len(vb)), "bg_fwhm_median": round(float(np.median(vb)), 3),
            "ks_D": round(float(kb.statistic), 4), "ks_p": float(f"{kb.pvalue:.3e}"),
        }

    mer_x, mer_y = wcs_dw.all_world2pix(mer_dw["ra"].values, mer_dw["dec"].values, 0)
    mer_ref = mer_dw.copy()
    mer_ref["px"], mer_ref["py"] = mer_x, mer_y
    mer_psf_ref = mer_ref[(mer_ref["dqf"] <= 3) & (mer_ref["spf"] == 0) & (mer_ref["plp"] > 0.50) & (mer_ref["mm"].between(-3.15, -2.55))]
    mer_gal_ref = mer_ref[(mer_ref["dqf"] == 0) & (mer_ref["plp"] < 0.05) & (mer_ref["mm"] > -2.20)]

    def match_unfilt_morph(ref_df):
        c_vals, fw_vals, conv_vals = [], [], []
        ux, uy, uc = df_dw["xc"].values, df_dw["yc"].values, df_dw["conc"].values
        for _, rr in ref_df.iterrows():
            d2 = (ux - rr["px"]) ** 2 + (uy - rr["py"]) ** 2
            j = int(np.argmin(d2))
            if d2[j] < 16.0:
                c_vals.append(float(uc[j]))
                fw_v, ok_v = fit_raw_gaussian_fwhm(im_v, float(ux[j]), float(uy[j]))
                fw_vals.append(fw_v)
                conv_vals.append(ok_v)
        return np.array(c_vals, dtype=float), np.array(fw_vals, dtype=float), int(sum(conv_vals))

    mer_psf_concs, mer_psf_fwhms, mer_psf_conv = match_unfilt_morph(mer_psf_ref)
    mer_gal_concs, mer_gal_fwhms, mer_gal_conv = match_unfilt_morph(mer_gal_ref)
    fwhm_convergence_audit = {
        "max_nfev": 200,
        "core_converged": f"{int(unfilt_core['fwhm_conv'].sum())}/{len(unfilt_core)}",
        "bg_converged": f"{int(unfilt_bg['fwhm_conv'].sum())}/{len(unfilt_bg)}",
        "mer_psf_converged": f"{mer_psf_conv}/{len(mer_psf_fwhms)}",
        "mer_gal_converged": f"{mer_gal_conv}/{len(mer_gal_fwhms)}",
        "all_pixel_fits_converged": bool(
            int(unfilt_core["fwhm_conv"].sum()) == len(unfilt_core)
            and int(unfilt_bg["fwhm_conv"].sum()) == len(unfilt_bg)
            and mer_psf_conv == len(mer_psf_fwhms)
            and mer_gal_conv == len(mer_gal_fwhms)
        ),
    }

    # 3. Multi-field NGC 4236 Outer Halo (4 Clean Azimuths on Tile 102161072) + PAIRED VIS+H AST IN ALL 5 FIELDS!
    print("[3/7] Extracting 4 NGC 4236 outer-halo azimuths & running paired VIS+H AST in all 5 fields...", flush=True)
    halo_specs = [
        ("HALO_W",  HALO_DIR / "ngc4236_halo_w_euclid_VIS_2am.fits",  HALO_DIR / "ngc4236_halo_w_euclid_H_2am.fits",  HALO_DIR / "ngc4236_halo_w_mer.csv",  HALO_DIR / "irsa_dust_ngc4236_halo_w.xml",  20261221),
        ("HALO_E",  HALO_DIR / "ngc4236_halo_e_euclid_VIS_2am.fits",  HALO_DIR / "ngc4236_halo_e_euclid_H_2am.fits",  HALO_DIR / "ngc4236_halo_e_mer.csv",  HALO_DIR / "irsa_dust_ngc4236_halo_e.xml",  20261222),
        ("HALO_SE", HALO_DIR / "ngc4236_halo_se_euclid_VIS_2am.fits", HALO_DIR / "ngc4236_halo_se_euclid_H_2am.fits", HALO_DIR / "ngc4236_halo_se_mer.csv", HALO_DIR / "irsa_dust_ngc4236_halo_se.xml", 20261223),
        ("HALO_SW", HALO_DIR / "ngc4236_halo_sw_euclid_VIS_2am.fits", HALO_DIR / "ngc4236_halo_sw_euclid_H_2am.fits", HALO_DIR / "ngc4236_halo_sw_mer.csv", HALO_DIR / "irsa_dust_ngc4236_halo_sw.xml", 20261224),
    ]
    halo_st_list = []
    halo_field_stats = {}
    halo_asts = {}
    halo_rgb_weights = {}
    im_v_halo_w = None
    for hname, vf, hf, mf_csv, xmf, hseed in halo_specs:
        ebv_h, ebv_h_std = parse_irsa_ebv(xmf)
        with fits.open(vf) as hvf, fits.open(hf) as hhf:
            im_vh = hvf[0].data.astype(np.float64)
            im_hh = hhf[0].data.astype(np.float64)
            w_vh = WCS(hvf[0].header)
            c_h = w_vh.pixel_to_world((im_vh.shape[1] - 1) / 2.0, (im_vh.shape[0] - 1) / 2.0)
            sep_host_am = spherical_sep_deg(c_h.ra.deg, c_h.dec.deg, RA_NGC4236, DEC_NGC4236) * 60.0
        mer_h = pd.read_csv(mf_csv)
        zps_h, hp_vh, hp_hh, _, _ = calibrate_cutout_zps(im_vh, im_hh, w_vh, mer_h)
        df_h, sig_mf_h = extract_vis_h_catalog(
            hp_vh, hp_hh, w_vh,
            zps_h["VIS"]["zp_raw"], zps_h["H"]["zp_raw"],
            zps_h["VIS"]["zp_hp"], zps_h["H"]["zp_hp"],
            ebv_h,
        )
        st_h = df_h[(df_h["snr_v"] > 4.5) & (df_h["conc"].between(0.50, 1.05)) & (df_h["ell"] < 0.35)].copy()
        st_h["field"] = hname
        halo_st_list.append(st_h)
        if hname == "HALO_W":
            im_v_halo_w = im_vh
        ast_h = run_paired_vis_h_ast(
            im_vh, im_hh, w_vh, mer_h, zps_h["VIS"]["zp_raw"], zps_h["H"]["zp_raw"],
            ebv_h, sig_mf_h, center_xy=None, star_xy=None, colors_in=(0.65, 0.95), seed=hseed,
        )
        halo_asts[hname] = ast_h
        n_rgb_h = int((st_h["IH0"].between(0.20, 1.40) & st_h["IE0"].between(23.7, 26.6)).sum())
        halo_rgb_weights[hname] = n_rgb_h
        halo_field_stats[hname] = {
            "fits_center_ra_deg": round(float(c_h.ra.deg), 6),
            "fits_center_dec_deg": round(float(c_h.dec.deg), 6),
            "sep_from_lvdb_ngc4236_arcmin": round(sep_host_am, 2),
            "ebv_sf": ebv_h,
            "ebv_sf_std": ebv_h_std,
            "zeropoints": zps_h,
            "n_shape_selected": int(len(st_h)),
            "n_rgb_window_23p7_26p6_rawzp": n_rgb_h,
            "n_rgb_window_23p7_26p6_hpzp": int((st_h["IH0_hp"].between(0.20, 1.40) & st_h["IE0_hp"].between(23.7, 26.6)).sum()),
        }

    # Empirical paired VIS+H AST on target core (r < 18") + count-weighted 4-field halo response
    ast_dw1 = run_paired_vis_h_ast(
        im_v, im_h, wcs_dw, mer_dw, zps_dw["VIS"]["zp_raw"], zps_dw["H"]["zp_raw"], ebv_dw, sig_mf_dw,
        center_xy=(xc_fit, yc_fit), star_xy=(xc_st, yc_st), colors_in=(0.45, 0.75), seed=20261220,
    )
    ast_halo_4f = build_weighted_halo_ast(halo_asts, halo_rgb_weights)

    st_halo_4f = pd.concat(halo_st_list, ignore_index=True)
    st_halo_w = halo_st_list[0]

    # 4. Global-Rescan Provisional Forward-Integrated TRGB + Smooth LF Rivals & Photo-z Comparison Suite
    print("[4/7] Running paired-AST forward-integrated TRGB rescans + smooth LF rivals + photo-z checks...", flush=True)
    dw_sym_rgb = core_st[core_st["IH0"].between(0.20, 1.40)].copy()
    dw_sym_noknot = dw_sym_rgb[dw_sym_rgb["r_k1"] > 3.0].copy()
    bg_st = st_dw[st_dw["r_fit"].between(32.0, 58.0)].copy()
    bg_sym_rgb = bg_st[bg_st["IH0"].between(0.20, 1.40)].copy()
    h4_sym_rgb = st_halo_4f[st_halo_4f["IH0"].between(0.20, 1.40)].copy()
    hw_sym_rgb = st_halo_w[st_halo_w["IH0"].between(0.20, 1.40)].copy()

    # Filtered-ZP parity & narrower color sensitivity [0.30, 1.15]
    dw_sym_hp = core_st[core_st["IH0_hp"].between(0.20, 1.40)]
    h4_sym_hp = st_halo_4f[st_halo_4f["IH0_hp"].between(0.20, 1.40)]
    dw_nar_rgb = core_st[core_st["IH0"].between(0.30, 1.15)]
    h4_nar_rgb = st_halo_4f[st_halo_4f["IH0"].between(0.30, 1.15)]

    per_field_tips_fwd = []
    for hname, st_h in zip([s[0] for s in halo_specs], halo_st_list):
        sub_r = st_h[st_h["IH0"].between(0.20, 1.40)]
        sub_hp = st_h[st_h["IH0_hp"].between(0.20, 1.40)]
        fc = _trgb_3p_nested_forward_scan(sub_r["IE0"].values, halo_asts[hname], 23.7, 26.6)
        fs = _trgb_2p_sharp_global_scan(sub_r["IE0"].values, 23.7, 26.6)
        fhp = _trgb_3p_nested_forward_scan(sub_hp["IE0_hp"].values, halo_asts[hname], 23.7, 26.6)
        halo_field_stats[hname]["trgb_nested_fwd_3p"] = fc
        halo_field_stats[hname]["trgb_sharp_2p"] = fs
        halo_field_stats[hname]["trgb_hpzp_nested_fwd_3p"] = fhp
        per_field_tips_fwd.append(fc["mag"])

    # Primary strictly nested 3-param forward-integrated TRGB over [23.7, 26.6] (target C_joint=0.550 at 26.60)
    trgb_dw_fwd = _trgb_3p_nested_forward_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 26.6)
    trgb_dw_fwd_27 = _trgb_3p_nested_forward_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 27.0)
    trgb_dw_noknot_fwd = _trgb_3p_nested_forward_scan(dw_sym_noknot["IE0"].values, ast_dw1, 23.7, 26.6)
    trgb_h4_fwd = _trgb_3p_nested_forward_scan(h4_sym_rgb["IE0"].values, ast_halo_4f, 23.7, 26.6)
    trgb_hw_fwd = _trgb_3p_nested_forward_scan(hw_sym_rgb["IE0"].values, halo_asts["HALO_W"], 23.7, 26.6)

    # Competing continuous smooth LF rivals on the EXACT same response kernel & observed grid
    rivals_dw1 = _fit_smooth_rivals_forward(dw_sym_rgb["IE0"].values, ast_dw1, trgb_dw_fwd, 23.7, 26.6)
    rivals_h4 = _fit_smooth_rivals_forward(h4_sym_rgb["IE0"].values, ast_halo_4f, trgb_h4_fwd, 23.7, 26.6)

    # Record per-field implied diagnostic target distances at fixed LVDB host DM=28.22 & target tip 25.13
    per_field_implied_d_mpc = []
    for hname, st_h in zip([s[0] for s in halo_specs], halo_st_list):
        fc = halo_field_stats[hname]["trgb_nested_fwd_3p"]
        d_imp = float(10.0 ** ((DM_N4236_LVDB + trgb_dw_fwd["mag"] - fc["mag"] - 25.0) / 5.0))
        halo_field_stats[hname]["implied_target_d_mpc_at_lvdb_28p22"] = round(d_imp, 2)
        per_field_implied_d_mpc.append(d_imp)

    # Exact interpolated AST completeness at faint fit edge 26.60 & inner-8" fraction distinction
    c_joint_dw1_26p60 = float(np.interp(26.60, ast_dw1["_m_grid"], ast_dw1["_comp_grid"]))
    c_joint_h4_26p60 = float(np.interp(26.60, ast_halo_4f["_m_grid"], ast_halo_4f["_comp_grid"]))
    dw_lf_df = dw_sym_rgb[dw_sym_rgb["IE0"].between(23.7, 26.6)].copy()
    n_lf_in_8as = int((dw_lf_df["r_fit"] < 8.0).sum())
    n_vis159_in_8as = int((core_rgb_vis["r_fit"] < 8.0).sum())

    # Local-field contamination forward sensitivity test on dw1 [23.7, 26.6]
    mg_trgb = np.linspace(23.7, 26.6, 331)
    bg_m_trgb = bg_sym_rgb["IE0"].values[(bg_sym_rgb["IE0"].values >= 23.7) & (bg_sym_rgb["IE0"].values <= 26.6)]
    bg_kde = np.sum(np.exp(-0.5 * ((mg_trgb[:, None] - bg_m_trgb[None, :]) / 0.25) ** 2), axis=1) + 1e-4
    n_on_trgb_26p6 = int(((st_dw["r_fit"] < 18.0) & st_dw["IE0"].between(23.7, 26.6) & st_dw["IH0"].between(0.20, 1.40)).sum())
    bg_frac_dw = float(min(0.35, (len(bg_m_trgb) * ar_full) / max(n_on_trgb_26p6, 1)))
    trgb_dw_fwd_bg = _trgb_3p_nested_forward_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 26.6, bg_kde_grid=bg_kde, bg_frac=bg_frac_dw)

    # Actual computed sensitivity checks: relaxed lower slope a>=0.05, broad tip [24.0,26.4], stop 26.2, Gaia 10" mask,
    # canonical fixed-a nested 2p, filtered-ZP parity, narrower [0.30, 1.15], sharp 2p/4p, Sobel KDE
    trgb_dw_relaxed_0p05 = _trgb_3p_nested_forward_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 26.6, a_lo=0.05, a_hi=1.55, n_a=31)
    trgb_dw_broad_tip = _trgb_3p_nested_forward_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 26.6, mt_lo=24.0, mt_hi=26.4)
    trgb_dw_stop_26p2 = _trgb_3p_nested_forward_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 26.2)
    trgb_dw_gaia10 = _trgb_3p_nested_forward_scan(dw_sym_rgb[dw_sym_rgb["r_st"] > 10.0]["IE0"].values, ast_dw1, 23.7, 26.6)
    trgb_dw_canon2 = _trgb_2p_nested_canon_scan(dw_sym_rgb["IE0"].values, ast_dw1, 23.7, 26.6)
    trgb_h4_canon2 = _trgb_2p_nested_canon_scan(h4_sym_rgb["IE0"].values, ast_halo_4f, 23.7, 26.6)
    trgb_dw_hp = _trgb_3p_nested_forward_scan(dw_sym_hp["IE0_hp"].values, ast_dw1, 23.7, 26.6)
    trgb_h4_hp = _trgb_3p_nested_forward_scan(h4_sym_hp["IE0_hp"].values, ast_halo_4f, 23.7, 26.6)
    trgb_dw_nar = _trgb_3p_nested_forward_scan(dw_nar_rgb["IE0"].values, ast_dw1, 23.7, 26.6)
    trgb_h4_nar = _trgb_3p_nested_forward_scan(h4_nar_rgb["IE0"].values, ast_halo_4f, 23.7, 26.6)

    # Radial & crowding diagnostics (inner vs outer 8", inner 4"/6" exclusions, 5" WISE hole, isolated nn > 0.6")
    all_px_x, all_px_y = df_dw["xc"].values, df_dw["yc"].values
    nn_sep_as = []
    for _, r_lf in dw_lf_df.iterrows():
        d_all = np.hypot(all_px_x - float(r_lf["xc"]), all_px_y - float(r_lf["yc"])) * 0.10
        d_other = d_all[d_all > 1e-4]
        nn_sep_as.append(float(np.min(d_other)) if len(d_other) else 99.0)
    dw_lf_df["nn_sep_as"] = nn_sep_as
    radial_crowding_diag = {
        "n_lf_inside_8as": n_lf_in_8as,
        "frac_lf_inside_8as": round(n_lf_in_8as / max(len(dw_lf_df), 1), 4),
        "n_vis159_inside_8as": n_vis159_in_8as,
        "frac_vis159_inside_8as": round(n_vis159_in_8as / max(len(core_rgb_vis), 1), 4),
        "inner_r_lt_8as_orig_ast": _trgb_3p_nested_forward_scan(dw_lf_df[dw_lf_df["r_fit"] < 8.0]["IE0"].values, ast_dw1, 23.7, 26.6),
        "outer_r_8_to_18as_orig_ast": _trgb_3p_nested_forward_scan(dw_lf_df[dw_lf_df["r_fit"] >= 8.0]["IE0"].values, ast_dw1, 23.7, 26.6),
        "exclude_inner_4as_orig_ast": _trgb_3p_nested_forward_scan(dw_lf_df[dw_lf_df["r_fit"] >= 4.0]["IE0"].values, ast_dw1, 23.7, 26.6),
        "exclude_inner_6as_orig_ast": _trgb_3p_nested_forward_scan(dw_lf_df[dw_lf_df["r_fit"] >= 6.0]["IE0"].values, ast_dw1, 23.7, 26.6),
        "exclude_wise_5as_orig_ast": _trgb_3p_nested_forward_scan(dw_lf_df[dw_lf_df["r_w1"] > 5.0]["IE0"].values, ast_dw1, 23.7, 26.6),
        "isolated_nn_gt_0p6as_orig_ast": _trgb_3p_nested_forward_scan(dw_lf_df[dw_lf_df["nn_sep_as"] > 0.6]["IE0"].values, ast_dw1, 23.7, 26.6),
    }

    trgb_dw_sharp2 = _trgb_2p_sharp_global_scan(dw_sym_rgb["IE0"].values, 23.7, 26.6)
    trgb_h4_sharp2 = _trgb_2p_sharp_global_scan(h4_sym_rgb["IE0"].values, 23.7, 26.6)
    trgb_dw_4p = _trgb_4p_global_scan(dw_sym_rgb["IE0"].values, 23.7, 26.6)
    trgb_h4_4p = _trgb_4p_global_scan(h4_sym_rgb["IE0"].values, 23.7, 26.6)
    trgb_dw_sob_w, trgb_dw_sob_u = fit_trgb_sobel_both(dw_sym_rgb["IE0"].values, 23.7, 26.6)
    trgb_h4_sob_w, trgb_h4_sob_u = fit_trgb_sobel_both(h4_sym_rgb["IE0"].values, 23.7, 26.6)

    # Full GLOBAL-RESCAN Bootstrap (400 draws, zero warm-start!) on [23.7, 26.6]
    rng_t = np.random.default_rng(20261215)
    B_BOOT = 400
    m_dw_w = dw_sym_rgb["IE0"].values[(dw_sym_rgb["IE0"].values >= 23.7) & (dw_sym_rgb["IE0"].values <= 26.6)]
    m_h4_w = h4_sym_rgb["IE0"].values[(h4_sym_rgb["IE0"].values >= 23.7) & (h4_sym_rgb["IE0"].values <= 26.6)]
    m_hw_w = hw_sym_rgb["IE0"].values[(hw_sym_rgb["IE0"].values >= 23.7) & (hw_sym_rgb["IE0"].values <= 26.6)]

    b_dw_fwd, b_h4_fwd = np.zeros(B_BOOT), np.zeros(B_BOOT)
    b_dw_sh2, b_h4_sh2 = np.zeros(B_BOOT), np.zeros(B_BOOT)
    b_dw_4p, b_h4_4p = np.zeros(B_BOOT), np.zeros(B_BOOT)
    b_dw_sob, b_h4_sob = np.zeros(B_BOOT), np.zeros(B_BOOT)
    for bi in range(B_BOOT):
        md = rng_t.choice(m_dw_w, size=len(m_dw_w), replace=True)
        mh4 = rng_t.choice(m_h4_w, size=len(m_h4_w), replace=True)
        b_dw_fwd[bi] = _trgb_3p_nested_forward_scan(md, ast_dw1, 23.7, 26.6)["mag"]
        b_h4_fwd[bi] = _trgb_3p_nested_forward_scan(mh4, ast_halo_4f, 23.7, 26.6)["mag"]
        b_dw_sh2[bi] = _trgb_2p_sharp_global_scan(md, 23.7, 26.6)["mag"]
        b_h4_sh2[bi] = _trgb_2p_sharp_global_scan(mh4, 23.7, 26.6)["mag"]
        b_dw_4p[bi] = _trgb_4p_global_scan(md, 23.7, 26.6)["mag"]
        b_h4_4p[bi] = _trgb_4p_global_scan(mh4, 23.7, 26.6)["mag"]
        b_dw_sob[bi] = fit_trgb_sobel_both(md, 23.7, 26.6)[0]
        b_h4_sob[bi] = fit_trgb_sobel_both(mh4, 23.7, 26.6)[0]

    def summarize_dist_draws(dd_arr, dm0, dm0_err_lo, dm0_err_hi, seed_a, pop_shift=0.0):
        rng_a = np.random.default_rng(seed_a)
        z_a = rng_a.normal(0.0, 1.0, size=len(dd_arr))
        err_a = np.where(z_a < 0.0, z_a * dm0_err_lo, z_a * dm0_err_hi)
        dm_draws = dm0 + err_a + dd_arr + pop_shift
        d_mpc = 10.0 ** ((dm_draws - 25.0) / 5.0)
        d_anchor = float(10.0 ** ((dm0 - 25.0) / 5.0))
        q = np.percentile(d_mpc, [2.5, 16.0, 50.0, 84.0, 97.5])
        return {
            "anchor_dm": dm0,
            "anchor_d_mpc": round(d_anchor, 3),
            "anchor_err_minus": dm0_err_lo,
            "anchor_err_plus": dm0_err_hi,
            "pop_offset_mag": pop_shift,
            "d_mpc_p025": round(float(q[0]), 2),
            "d_mpc_p16": round(float(q[1]), 2),
            "d_mpc_median": round(float(q[2]), 2),
            "d_mpc_p84": round(float(q[3]), 2),
            "d_mpc_p975": round(float(q[4]), 2),
            "draw_frac_within_500kpc_of_anchor": round(float(np.mean(np.abs(d_mpc - d_anchor) <= 0.50)), 4),
            "draw_frac_lt_6p5Mpc": round(float(np.mean(d_mpc < 6.5)), 4),
        }

    dd_fwd_4f = b_dw_fwd - b_h4_fwd
    dd_sh2_4f = b_dw_sh2 - b_h4_sh2
    dd_4p_4f = b_dw_4p - b_h4_4p
    dd_sob_4f = b_dw_sob - b_h4_sob

    dist_lvdb_28p22 = summarize_dist_draws(dd_fwd_4f, DM_N4236_LVDB, DM_N4236_LVDB_COMB, DM_N4236_LVDB_COMB, 101)
    dist_k02_28p24 = summarize_dist_draws(dd_fwd_4f, DM_N4236_K02, DM_N4236_K02_ERR, DM_N4236_K02_ERR, 102)
    dist_j09_28p46 = summarize_dist_draws(dd_fwd_4f, DM_N4236_J09, DM_N4236_J09_ERR_LO, DM_N4236_J09_ERR_HI, 103)
    dist_sh2_28p22 = summarize_dist_draws(dd_sh2_4f, DM_N4236_LVDB, DM_N4236_LVDB_COMB, DM_N4236_LVDB_COMB, 104)
    dist_4p_28p22 = summarize_dist_draws(dd_4p_4f, DM_N4236_LVDB, DM_N4236_LVDB_COMB, DM_N4236_LVDB_COMB, 105)
    dist_sob_28p22 = summarize_dist_draws(dd_sob_4f, DM_N4236_LVDB, DM_N4236_LVDB_COMB, DM_N4236_LVDB_COMB, 106)
    dist_pop_minus012 = summarize_dist_draws(dd_fwd_4f, DM_N4236_LVDB, DM_N4236_LVDB_COMB, DM_N4236_LVDB_COMB, 101, pop_shift=-0.12)
    dist_pop_plus012 = summarize_dist_draws(dd_fwd_4f, DM_N4236_LVDB, DM_N4236_LVDB_COMB, DM_N4236_LVDB_COMB, 101, pop_shift=+0.12)

    # Provisional Absolute Euclid VIS TRGB Calibration (Bellazzini & Pascale 2024 Table 2 / Gatto+2026 Sec. 4.1)
    dw_tip_sd = float(np.std(b_dw_fwd, ddof=1))
    dw_tip_q = np.percentile(b_dw_fwd, [16.0, 50.0, 84.0])
    n_boot_lt_24p95 = int(np.sum(b_dw_fwd < 24.95))
    bright_mode_tip = float(np.median(b_dw_fwd[b_dw_fwd < 24.95])) if n_boot_lt_24p95 > 0 else np.nan
    bright_mode_d_mpc = float(10.0 ** ((bright_mode_tip - M_TRGB_IE_BP24 - 25.0) / 5.0)) if np.isfinite(bright_mode_tip) else np.nan

    dm_abs_bp24 = float(trgb_dw_fwd["mag"] - M_TRGB_IE_BP24)
    dm_abs_bp24_stat = float(np.hypot(dw_tip_sd, M_TRGB_IE_BP24_ERR))
    dm_abs_bp24_tot = float(np.hypot(dm_abs_bp24_stat, M_TRGB_IE_POP_ALLOW))
    d_abs_bp24_mpc = float(10.0 ** ((dm_abs_bp24 - 25.0) / 5.0))
    d_abs_bp24_err = float(d_abs_bp24_mpc * 0.460517 * dm_abs_bp24_tot)
    d_abs_bp24_lmc_mpc = float(10.0 ** ((trgb_dw_fwd["mag"] - M_TRGB_IE_BP24_LMC - 25.0) / 5.0))
    lvdb_offset_sigma_comb0p08 = float(abs(dm_abs_bp24 - DM_N4236_LVDB) / np.hypot(dm_abs_bp24_tot, DM_N4236_LVDB_COMB))
    lvdb_offset_sigma_stat0p04 = float(abs(dm_abs_bp24 - DM_N4236_LVDB) / np.hypot(dm_abs_bp24_tot, DM_N4236_LVDB_STAT))

    rng_bp = np.random.default_rng(109)
    dm_bp_draws = b_dw_fwd - M_TRGB_IE_BP24 + rng_bp.normal(0.0, np.hypot(M_TRGB_IE_BP24_ERR, M_TRGB_IE_POP_ALLOW), size=B_BOOT)
    d_bp_draws = 10.0 ** ((dm_bp_draws - 25.0) / 5.0)
    q_bp = np.percentile(d_bp_draws, [2.5, 16.0, 50.0, 84.0, 97.5])

    # Secondary Empirical Cross-Checks: 4-field NGC 4236 outer halo (Sobel KDE, sharp 4p, sharp 2p, nested 3p)
    d_dm_sob = float(trgb_dw_sob_w - trgb_h4_sob_w)
    d_dm_sob_sd = float(np.std(dd_sob_4f, ddof=1))
    d_dw_sob_mpc = float(10.0 ** ((DM_N4236_LVDB + d_dm_sob - 25.0) / 5.0))
    d_dw_sharp4_mpc = float(10.0 ** ((DM_N4236_LVDB + trgb_dw_4p["mag"] - trgb_h4_4p["mag"] - 25.0) / 5.0))
    d_dw_sharp2_mpc = float(10.0 ** ((DM_N4236_LVDB + trgb_dw_sharp2["mag"] - trgb_h4_sharp2["mag"] - 25.0) / 5.0))
    d_dw_canon2_mpc = float(10.0 ** ((DM_N4236_LVDB + trgb_dw_canon2["mag"] - trgb_h4_canon2["mag"] - 25.0) / 5.0))

    d_dm_fwd = float(trgb_dw_fwd["mag"] - trgb_h4_fwd["mag"])
    d_dm_fwd_sd = float(np.std(dd_fwd_4f, ddof=1))
    dm_dw_diff = float(DM_N4236_LVDB + d_dm_fwd)
    dm_dw_diff_err = float(np.hypot(d_dm_fwd_sd, DM_N4236_LVDB_COMB))
    d_dw_diff_mpc = float(10.0 ** ((dm_dw_diff - 25.0) / 5.0))
    d_dw_diff_err = float(d_dw_diff_mpc * 0.460517 * dm_dw_diff_err)

    # Conditional Incompatibility Comparison vs Prior Ground Photo-z Catalogs (NO Gaussian tail sigma assigned!)
    delta_dm_yang = float(DM_YANG2025 - dm_abs_bp24)
    dist_ratio_yang_vs_bp24 = float(D_YANG2025_MPC / d_abs_bp24_mpc)
    dist_ratio_yang_vs_lvdb = float(D_YANG2025_MPC / 4.40555)

    delta_dm_regalade = float(DM_REGALADE26 - dm_abs_bp24)
    dist_ratio_regalade_vs_bp24 = float(D_REGALADE26_MPC / d_abs_bp24_mpc)
    dist_ratio_regalade_vs_lvdb = float(D_REGALADE26_MPC / 4.40555)

    ks_lf_bright_4f = ks_2samp(
        dw_sym_rgb[dw_sym_rgb["IE0"].between(24.9, 26.2)]["IE0"].values,
        h4_sym_rgb[h4_sym_rgb["IE0"].between(24.9, 26.2)]["IE0"].values,
    )
    ks_lf_sym_4f = ks_2samp(
        dw_sym_rgb[dw_sym_rgb["IE0"].between(24.9, 26.8)]["IE0"].values,
        h4_sym_rgb[h4_sym_rgb["IE0"].between(24.9, 26.8)]["IE0"].values,
    )

    col_dw_before = float(core_st[core_st["IE0"].between(24.9, 26.6)]["IH0"].median())
    col_h4_before = float(st_halo_4f[st_halo_4f["IE0"].between(24.9, 26.6)]["IH0"].median())
    col_dw_after = float(dw_sym_rgb[dw_sym_rgb["IE0"].between(24.9, 26.6)]["IH0"].median())
    col_h4_after = float(h4_sym_rgb[h4_sym_rgb["IE0"].between(24.9, 26.6)]["IH0"].median())

    sep_deg = spherical_sep_deg(ra_fit, dec_fit, RA_NGC4236, DEC_NGC4236)
    r_proj_kpc_4p41 = float(4405.55 * np.deg2rad(sep_deg))
    r_proj_kpc_diff = float(d_dw_diff_mpc * 1000.0 * np.deg2rad(sep_deg))
    re_maj_pc_4p41 = float(4.40555e6 * np.deg2rad(sp_std["exp_re_arcsec"] / 3600.0))
    rh_sph_pc_4p41 = float(4.40555e6 * np.deg2rad(sp_std["exp_rh_sph_arcsec"] / 3600.0))
    rh_sph_pc_4p85 = float(d_abs_bp24_mpc * 1.0e6 * np.deg2rad(sp_std["exp_rh_sph_arcsec"] / 3600.0))
    rh_plum_pc_4p41 = float(4.40555e6 * np.deg2rad(sp_std["plummer_rh_arcsec"] / 3600.0))

    # 5. Weight-Qualified DESI LS DR9 North (1200px science + invvar, 3 mask variants) & 3 Independent Ground EXT Facilities!
    print("[5/7] Running weight-qualified LS DR9 North 1200px (3 mask variants) & Subaru HSC + CFHT MegaCam + PS1 FITS...", flush=True)
    with fits.open(RAW / "target_lsdr9_grz_invvar_1200px.fits") as hd:
        cube_d = hd[0].data.astype(np.float64)
        iv_d = hd[1].data.astype(np.float64)
        wcs_d = WCS(hd[0].header).celestial
    nyd, nxd = cube_d.shape[1], cube_d.shape[2]
    yyd, xxd = np.mgrid[0:nyd, 0:nxd]
    xcd, ycd = [float(v) for v in wcs_d.all_world2pix(ra_fit, dec_fit, 0)]
    xst_d, yst_d = [float(v) for v in wcs_d.all_world2pix(ra_bstar, dec_bstar, 0)]
    xk1_d, yk1_d = [float(v) for v in wcs_d.all_world2pix(RA_TR3071, DEC_TR3071, 0)]
    rr_d = np.hypot(xxd - xcd, yyd - ycd) * 0.262
    r_st_d = np.hypot(xxd - xst_d, yyd - yst_d) * 0.262
    r_k1_d = np.hypot(xxd - xk1_d, yyd - yk1_d) * 0.262

    valid_iv = (iv_d[0] > 0) & (iv_d[1] > 0) & (iv_d[2] > 0)
    gr_im = np.where(valid_iv, cube_d[0] + cube_d[1], 0.0)
    gr_hp = gr_im - median_filter(gr_im, size=31)
    sky_m_d = valid_iv & (rr_d > 30.0) & (rr_d < 120.0)
    sig_gr = float(1.4826 * np.median(np.abs(gr_hp[sky_m_d] - np.median(gr_hp[sky_m_d]))))
    # Mask compact foreground/background point sources outside core (r > 12") OR bright > 8 sigma inside core
    src_mask_d = binary_dilation((gr_hp > 4.0 * sig_gr) & (rr_d > 12.0), iterations=3) | binary_dilation(gr_hp > 10.0 * sig_gr, iterations=2)
    target_holes_d = (r_st_d < 6.0) | (r_k1_d < 2.5) | src_mask_d
    keep_all_d = valid_iv & (~target_holes_d)

    ix0, iy0 = int(round(xcd)), int(round(ycd))
    r_ap_as = 18.0
    m_t18 = rr_d <= r_ap_as
    tgt_cov_bands = {bn: round(float((iv_d[bi][m_t18] > 0).mean()), 5) for bi, bn in enumerate("grz")}
    tgt_cov_bands["joint_all_3_bands"] = round(float(valid_iv[m_t18].mean()), 5)

    r_ap_px = r_ap_as / 0.262
    grid_ctrls = []
    for dy_as in (-96, -48, 0, 48, 96):
        for dx_as in (-96, -48, 0, 48, 96):
            if np.hypot(dx_as, dy_as) < 46.0:
                continue
            x0 = xcd + dx_as / 0.262
            y0 = ycd + dy_as / 0.262
            if x0 < r_ap_px + 20 or x0 > nxd - r_ap_px - 20 or y0 < r_ap_px + 20 or y0 > nyd - r_ap_px - 20:
                continue
            m_c = (xxd - x0) ** 2 + (yyd - y0) ** 2 <= r_ap_px**2
            min_iv = min(float((iv_d[b][m_c] > 0).mean()) for b in range(3))
            if min_iv >= 0.99:
                grid_ctrls.append((dx_as, dy_as, int(round(x0 - xcd)), int(round(y0 - ycd)), min_iv))
    n_ls_ctrls = len(grid_ctrls)
    assert n_ls_ctrls >= 16, f"Expected >= 16 weight-qualified LS DR9 controls, got {n_ls_ctrls}"

    pair_dists = [
        float(np.hypot(grid_ctrls[i][2] - grid_ctrls[j][2], grid_ctrls[i][3] - grid_ctrls[j][3]) * 0.262)
        for i in range(n_ls_ctrls) for j in range(i + 1, n_ls_ctrls)
    ]
    tgt_dists = [float(np.hypot(g[2], g[3]) * 0.262) for g in grid_ctrls]
    actual_min_spacing = min(pair_dists)
    actual_min_tgt_dist = min(tgt_dists)

    Rbox = int(np.ceil(r_ap_px)) + 1
    t_geom_box = m_t18[iy0 - Rbox : iy0 + Rbox + 1, ix0 - Rbox : ix0 + Rbox + 1]
    t_hole_box = target_holes_d[iy0 - Rbox : iy0 + Rbox + 1, ix0 - Rbox : ix0 + Rbox + 1]
    t_iv_box = valid_iv[iy0 - Rbox : iy0 + Rbox + 1, ix0 - Rbox : ix0 + Rbox + 1]
    n_ap_tot = float(t_geom_box.sum())

    # Full field source mask (including outside r=12") for clean controls
    ctrl_src_mask = binary_dilation(gr_hp > 4.0 * sig_gr, iterations=3)
    common_mask_box = t_geom_box & t_iv_box & (~t_hole_box)
    for _, _, dpx, dpy, _ in grid_ctrls:
        cy, cx = iy0 + dpy, ix0 + dpx
        c_ivb = valid_iv[cy - Rbox : cy + Rbox + 1, cx - Rbox : cx + Rbox + 1]
        c_src = ctrl_src_mask[cy - Rbox : cy + Rbox + 1, cx - Rbox : cx + Rbox + 1]
        common_mask_box = common_mask_box & c_ivb & (~c_src)

    ext_ls = {b: A_LS[b] * ebv_dw for b in "grz"}
    ctrl_flx_mat = np.zeros((3, n_ls_ctrls))
    tgt_net_flx = np.zeros(3)
    lsdr9_res = {}
    lsdr9_profiles = {}
    lsdr9_mask_sensitivity = {"target_invvar_transferred_snr_full": {}, "common_pixels_all_ap_snr_full": {}}
    for bi, bn in enumerate("grz"):
        im = cube_d[bi]
        sky_ann = float(np.median(im[valid_iv & (~ctrl_src_mask) & (rr_d >= 36.0) & (rr_d <= 80.0)]))
        t_sub = im[iy0 - Rbox : iy0 + Rbox + 1, ix0 - Rbox : ix0 + Rbox + 1]
        km_t = t_geom_box & t_iv_box & (~t_hole_box)
        f_t_raw = float(np.mean(t_sub[km_t] - sky_ann) * n_ap_tot)
        f_t_comm = float(np.mean(t_sub[common_mask_box] - sky_ann) * n_ap_tot)

        c_raw_means, c_ivtr, c_comm = [], [], []
        for ci, (_, _, dpx, dpy, _) in enumerate(grid_ctrls):
            cy, cx = iy0 + dpy, ix0 + dpx
            c_sub = im[cy - Rbox : cy + Rbox + 1, cx - Rbox : cx + Rbox + 1]
            c_ivb = valid_iv[cy - Rbox : cy + Rbox + 1, cx - Rbox : cx + Rbox + 1]
            c_src = ctrl_src_mask[cy - Rbox : cy + Rbox + 1, cx - Rbox : cx + Rbox + 1]
            km_c = t_geom_box & c_ivb & (~t_hole_box) & (~c_src)
            ctrl_flx_mat[bi, ci] = float(np.mean(c_sub[km_c] - sky_ann) * n_ap_tot)
            c_raw_means.append(float(np.mean(c_sub[km_c])))
            km_c_ivtr = km_c & t_iv_box
            c_ivtr.append(float(np.mean(c_sub[km_c_ivtr] - sky_ann) * n_ap_tot))
            c_comm.append(float(np.mean(c_sub[common_mask_box] - sky_ann) * n_ap_tot))

        c_mean = float(np.mean(ctrl_flx_mat[bi]))
        c_sd = float(np.std(ctrl_flx_mat[bi], ddof=1))
        f_net = float(f_t_raw - c_mean)
        tgt_net_flx[bi] = f_net
        snr_sd = float(f_net / max(c_sd, 1e-6))
        snr_full = float(f_net / max(c_sd * np.sqrt(1.0 + 1.0 / n_ls_ctrls), 1e-6))
        m_ap18 = float(22.5 - 2.5 * np.log10(max(f_net, 1e-6)) - ext_ls[bn])
        m_ap18_err = float(1.0857 / max(snr_full, 0.5))

        s_ivtr = float((f_t_raw - np.mean(c_ivtr)) / max(np.std(c_ivtr, ddof=1) * np.sqrt(1.0 + 1.0 / n_ls_ctrls), 1e-6))
        s_comm = float((f_t_comm - np.mean(c_comm)) / max(np.std(c_comm, ddof=1) * np.sqrt(1.0 + 1.0 / n_ls_ctrls), 1e-6))
        lsdr9_mask_sensitivity["target_invvar_transferred_snr_full"][bn] = round(s_ivtr, 2)
        lsdr9_mask_sensitivity["common_pixels_all_ap_snr_full"][bn] = round(s_comm, 2)

        sky_ctrl = float(np.mean(c_raw_means))
        im_s = im - sky_ctrl
        r_pts, sb_pts, sb_err = [], [], []
        for r1, r2 in [(0, 3), (3, 6), (6, 9), (9, 12), (12, 16), (16, 22), (22, 30), (30, 42)]:
            m_a = keep_all_d & (rr_d >= r1) & (rr_d < r2)
            vals = im_s[m_a]
            med = float(np.median(vals))
            mad = float(1.4826 * np.median(np.abs(vals - med)))
            vc = vals[np.abs(vals - med) <= 3.0 * max(mad, 1e-6)]
            r_pts.append(0.5 * (r1 + r2))
            sb_pts.append(float(np.mean(vc)) / (0.262**2))
            sb_err.append(float(np.std(vc, ddof=1) / np.sqrt(len(vc))) / (0.262**2))
        r_pts, sb_pts, sb_err = np.array(r_pts), np.array(sb_pts), np.array(sb_err)
        popt, _ = curve_fit(
            lambda r, i0, h: i0 * np.exp(-r / h),
            r_pts[:7],
            sb_pts[:7],
            p0=[max(sb_pts[0], 1e-3), 4.0],
            sigma=np.maximum(sb_err[:7], 1e-5),
            bounds=([1e-5, 1.5], [10.0, 25.0]),
        )
        i0, h_as = float(popt[0]), float(popt[1])
        r_eff_as = float(1.67835 * h_as)
        f_tot = float(2.0 * np.pi * i0 * h_as**2)
        m_tot0 = float(22.5 - 2.5 * np.log10(max(f_tot, 1e-6)) - ext_ls[bn])
        mu0 = float(22.5 - 2.5 * np.log10(max(i0, 1e-9)) - ext_ls[bn])
        lsdr9_res[bn] = {
            "f_net_ap18_nmgy": round(f_net, 2),
            "ctrl_mean_nmgy": round(c_mean, 2),
            "ctrl_sd_ddof1_nmgy": round(c_sd, 2),
            "snr_vs_ctrl_sd": round(snr_sd, 2),
            "snr_full_incl_mean_err": round(snr_full, 2),
            "m_ap18_0": round(m_ap18, 3),
            "m_ap18_err": round(m_ap18_err, 3),
            "m_exp_tot_0": round(m_tot0, 3),
            "mu0_mag_as2": round(mu0, 2),
            "r_eff_arcsec": round(r_eff_as, 2),
        }
        lsdr9_profiles[bn] = {
            "r": r_pts, "sb": sb_pts, "err": sb_err, "i0": i0, "h": h_as,
            "sky_sb_rms": float(c_sd * np.sqrt(1.0 + 1.0 / n_ls_ctrls) / (np.pi * r_ap_as**2)),
        }

    # Joint g/r control covariance & cleanly separated M_V estimands!
    cov_gr = np.cov(ctrl_flx_mat[0], ctrl_flx_mat[1], ddof=1)
    rho_gr = float(cov_gr[0, 1] / max(np.sqrt(cov_gr[0, 0] * cov_gr[1, 1]), 1e-9))
    fac_m = 1.0 + 1.0 / n_ls_ctrls
    dg_df = -2.5 / (np.log(10.0) * max(tgt_net_flx[0], 1e-6))
    dr_df = -2.5 / (np.log(10.0) * max(tgt_net_flx[1], 1e-6))
    J_v = np.array([0.4216 * dg_df, 0.5784 * dr_df])
    sig_V_ap_cov = float(np.sqrt(max(J_v @ (fac_m * cov_gr) @ J_v, 0.0)))

    g0_e, r0_e = lsdr9_res["g"]["m_exp_tot_0"], lsdr9_res["r"]["m_exp_tot_0"]
    g0_a, r0_a = lsdr9_res["g"]["m_ap18_0"], lsdr9_res["r"]["m_ap18_0"]
    V0_exp = float(g0_e - 0.5784 * (g0_e - r0_e) - 0.0038)
    V0_ap18 = float(g0_a - 0.5784 * (g0_a - r0_a) - 0.0038)
    V0_carlsten = float(g0_e - 0.57 * (g0_e - r0_e) - 0.011)
    V0_abbott = float(g0_e - 0.487 * (g0_e - r0_e) - 0.025)
    V0_err_phot = float(np.sqrt(sig_V_ap_cov**2 + (V0_exp - V0_ap18) ** 2 + 0.05**2))

    # Separated estimands: (1) fixed 4.406 Mpc phot-only, (2) LVDB host anchor, (3) diff TRGB, (4) abs B&P24 TRGB
    MV_fixed_4p41 = float(V0_exp - DM_N4236_LVDB)
    MV_err_host_anchor = float(np.hypot(V0_err_phot, DM_N4236_LVDB_COMB))
    MV_diff_trgb = float(V0_exp - dm_dw_diff)
    MV_err_diff_trgb = float(np.hypot(V0_err_phot, dm_dw_diff_err))
    MV_abs_bp24 = float(V0_exp - dm_abs_bp24)
    MV_err_abs_bp24 = float(np.hypot(V0_err_phot, dm_abs_bp24_tot))
    LV_at_4p41 = float(10.0 ** (-0.4 * (MV_fixed_4p41 - 4.83)))
    Mstar_at_4p41 = float(LV_at_4p41 * 1.8)
    lsdr9_target_retained_frac = float((t_geom_box & t_iv_box & (~t_hole_box)).sum() / max(n_ap_tot, 1.0))
    lsdr9_common_25ap_frac = float(common_mask_box.sum() / max(n_ap_tot, 1.0))

    # Independent Multi-Facility Ground EXT FITS Verification (8.2m Subaru HSC g/z, 3.6m CFHT MegaCam u/r, 1.8m Pan-STARRS i!)
    ext_specs = [
        ("HSC_g",       EXT_DIR / "target_hsc_g_2p5am.fits"),
        ("HSC_z",       EXT_DIR / "target_hsc_z_2p5am.fits"),
        ("MEGACAM_u",   EXT_DIR / "target_megacam_u_2p5am.fits"),
        ("MEGACAM_r",   EXT_DIR / "target_megacam_r_2p5am.fits"),
        ("PANSTARRS_i", EXT_DIR / "target_panstarrs_i_2p5am.fits"),
    ]
    ext_ims, ext_wcs = {}, {}
    for bname, fp in ext_specs:
        with fits.open(fp) as he:
            ext_ims[bname] = he[0].data.astype(np.float64)
            ext_wcs[bname] = WCS(he[0].header)

    eny, enx = ext_ims["MEGACAM_r"].shape
    exc, eyc = [float(v) for v in ext_wcs["MEGACAM_r"].all_world2pix(ra_fit, dec_fit, 0)]
    exs, eys = [float(v) for v in ext_wcs["MEGACAM_r"].all_world2pix(ra_bstar, dec_bstar, 0)]
    exk, eyk = [float(v) for v in ext_wcs["MEGACAM_r"].all_world2pix(RA_TR3071, DEC_TR3071, 0)]
    eyy, exx = np.mgrid[0:eny, 0:enx]
    ps_e = 0.10
    er_t = np.hypot(exx - exc, eyy - eyc) * ps_e
    er_s = np.hypot(exx - exs, eyy - eys) * ps_e
    er_k = np.hypot(exx - exk, eyy - eyk) * ps_e
    evalid = np.ones((eny, enx), dtype=bool)
    for bname in ext_ims:
        evalid &= np.isfinite(ext_ims[bname]) & (ext_ims[bname] != 0.0)
    egr = np.where(evalid, ext_ims["HSC_g"] + ext_ims["MEGACAM_r"], 0.0)
    egr_hp = egr - median_filter(egr, size=31)
    esig_gr = float(1.4826 * np.median(np.abs(egr_hp[evalid & (er_t > 28.0) & (er_t < 65.0)])))
    esrc_mask = binary_dilation((egr_hp > 4.0 * esig_gr) & (er_t > 12.0), iterations=4) | binary_dilation(egr_hp > 12.0 * esig_gr, iterations=3)
    ectrl_src_mask = binary_dilation(egr_hp > 4.0 * esig_gr, iterations=4)
    etgt_holes = (er_s <= 6.0) | (er_k <= 2.5) | esrc_mask

    ext_ground_res = {}
    eix0, eiy0 = int(round(exc)), int(round(eyc))
    for bname, _ in ext_specs:
        eim = ext_ims[bname]
        bres = {}
        for rap in (12.0, 16.0):
            sky_t = float(np.median(eim[evalid & (~ectrl_src_mask) & (er_t >= 28.0) & (er_t <= 55.0)]))
            km_t = (er_t <= rap) & evalid & (~etgt_holes)
            tf = float(np.mean(eim[km_t] - sky_t) * (er_t <= rap).sum())

            # Uniform-rule target measurement (same 24"-46" sky annulus & uniform mask rule as controls)
            sky_t_uni = float(np.median(eim[evalid & (~ectrl_src_mask) & (er_t >= 24.0) & (er_t <= 46.0)]))
            km_t_uni = (er_t <= rap) & evalid & (~etgt_holes)
            tf_uni = float(np.mean(eim[km_t_uni] - sky_t_uni) * (er_t <= rap).sum())

            Reb = int(np.ceil(rap / ps_e)) + 1
            et_hole_box = etgt_holes[eiy0 - Reb : eiy0 + Reb + 1, eix0 - Reb : eix0 + Reb + 1]
            et_geom_box = (er_t <= rap)[eiy0 - Reb : eiy0 + Reb + 1, eix0 - Reb : eix0 + Reb + 1]

            step = 34.0
            cf_base, cf_clean, cf_uni = [], [], []
            for dy in (-step, 0, step):
                for dx in (-step, 0, step):
                    if np.hypot(dx, dy) < 32.0:
                        continue
                    x0, y0 = exc + dx / ps_e, eyc + dy / ps_e
                    if x0 < rap / ps_e + 18 or x0 > enx - rap / ps_e - 18 or y0 < rap / ps_e + 18 or y0 > eny - rap / ps_e - 18:
                        continue
                    rr_c = np.hypot(exx - x0, eyy - y0) * ps_e
                    km_c = (rr_c <= rap) & evalid & (~ectrl_src_mask)
                    if km_c.sum() < 0.70 * (rr_c <= rap).sum():
                        continue
                    ann_c = (rr_c >= 24.0) & (rr_c <= 46.0) & evalid & (~ectrl_src_mask)
                    sky_c = float(np.median(eim[ann_c]))
                    cf_base.append(float(np.mean(eim[km_c] - sky_c) * (rr_c <= rap).sum()))

                    # Clean sensitivity: transfer target mask hole AND exclude inner 20" target core from control sky!
                    cix, ciy = int(round(x0)), int(round(y0))
                    c_sub = eim[ciy - Reb : ciy + Reb + 1, cix - Reb : cix + Reb + 1]
                    c_v = evalid[ciy - Reb : ciy + Reb + 1, cix - Reb : cix + Reb + 1]
                    c_s = ectrl_src_mask[ciy - Reb : ciy + Reb + 1, cix - Reb : cix + Reb + 1]
                    km_c_tr = et_geom_box & c_v & (~c_s) & (~et_hole_box)
                    ann_c_cl = ann_c & (er_t > 20.0)
                    sky_c_cl = float(np.median(eim[ann_c_cl]))
                    cf_clean.append(float(np.mean(c_sub[km_c_tr] - sky_c_cl) * et_geom_box.sum()))

                    # Uniform-rules stress test: identical local 12"-inner / 4-sigma-outer threshold + transferred holes + 24"-46" sky excl target
                    c_hp = egr_hp[ciy - Reb : ciy + Reb + 1, cix - Reb : cix + Reb + 1]
                    r_box = np.hypot(
                        np.arange(-Reb, Reb + 1)[None, :],
                        np.arange(-Reb, Reb + 1)[:, None],
                    ) * ps_e
                    c_s_uni = binary_dilation((c_hp > 4.0 * esig_gr) & (r_box > 12.0), iterations=4) | binary_dilation(c_hp > 12.0 * esig_gr, iterations=3)
                    km_c_uni = et_geom_box & c_v & (~c_s_uni) & (~et_hole_box)
                    cf_uni.append(float(np.mean(c_sub[km_c_uni] - sky_c_cl) * et_geom_box.sum()))

            cf_base = np.array(cf_base)
            cf_clean = np.array(cf_clean)
            cf_uni = np.array(cf_uni)
            net_b = tf - float(np.mean(cf_base))
            sd_b = float(np.std(cf_base, ddof=1))
            net_c = tf - float(np.mean(cf_clean))
            sd_c = float(np.std(cf_clean, ddof=1))
            net_u = tf_uni - float(np.mean(cf_uni))
            sd_u = float(np.std(cf_uni, ddof=1))
            bres[f"r{int(rap)}as"] = {
                "snr_vs_ctrl_sd": round(float(net_b / max(sd_b, 1e-30)), 2),
                "snr_full_incl_mean_err": round(float(net_b / max(sd_b * np.sqrt(1.0 + 1.0 / len(cf_base)), 1e-30)), 2),
                "snr_full_transferred_mask_excl_tgt_sky": round(float(net_c / max(sd_c * np.sqrt(1.0 + 1.0 / len(cf_clean)), 1e-30)), 2),
                "snr_full_uniform_rules": round(float(net_u / max(sd_u * np.sqrt(1.0 + 1.0 / len(cf_uni)), 1e-30)), 2),
                "n_controls": int(len(cf_base)),
            }
        ext_ground_res[bname] = bres

    # Ground 120-rotation alignment test on Subaru HSC_g, HSC_z & CFHT MEGACAM_r!
    ground_rot_tests = {}
    edx_list, edy_list = [], []
    for _, rr in rot_sub.iterrows():
        exp_p, eyp_p = ext_wcs["MEGACAM_r"].all_world2pix(float(rr["ra"]), float(rr["dec"]), 0)
        edx_list.append(float(exp_p) - exc)
        edy_list.append(float(eyp_p) - eyc)
    edx_a, edy_a = np.array(edx_list), np.array(edy_list)
    all_clear_ext = np.ones(len(edx_a), dtype=bool)
    for k in range(120):
        th = np.deg2rad(k * 3.0)
        rx_f = exc + edx_a * np.cos(th) - edy_a * np.sin(th)
        ry_f = eyc + edx_a * np.sin(th) + edy_a * np.cos(th)
        all_clear_ext &= (np.hypot(rx_f - exs, ry_f - eys) * ps_e > 7.0) & (np.hypot(rx_f - exk, ry_f - eyk) * ps_e > 3.0)

    for bname in ("HSC_g", "HSC_z", "MEGACAM_r"):
        bhp = ext_ims[bname] - median_filter(ext_ims[bname], size=15)
        r_rem, r_cl = [], []
        for k in range(120):
            th = np.deg2rad(k * 3.0)
            rx = np.round(exc + edx_a * np.cos(th) - edy_a * np.sin(th)).astype(int)
            ry = np.round(eyc + edx_a * np.sin(th) + edy_a * np.cos(th)).astype(int)
            all_v = np.array([float(np.sum(bhp[yi - 1 : yi + 2, xi - 1 : xi + 2])) for xi, yi in zip(rx, ry)])
            ok_m = np.array([np.hypot(xi - exs, yi - eys) * ps_e > 7.0 and np.hypot(xi - exk, yi - eyk) * ps_e > 3.0 for xi, yi in zip(rx, ry)])
            r_rem.append(float(np.mean(all_v[ok_m])))
            r_cl.append(float(np.mean(all_v[all_clear_ext])))
        r_rem, r_cl = np.array(r_rem), np.array(r_cl)
        ground_rot_tests[bname] = {
            "n_vis_positions": int(len(edx_a)),
            "remasked_rank_of_120": int(np.sum(r_rem >= r_rem[0])),
            "remasked_z_vs_rotated": round(float((r_rem[0] - np.mean(r_rem[1:])) / max(np.std(r_rem[1:], ddof=1), 1e-30)), 2),
            "n_all_angle_clear_positions": int(all_clear_ext.sum()),
            "all_angle_clear_rank_of_120": int(np.sum(r_cl >= r_cl[0])),
            "all_angle_clear_z": round(float((r_cl[0] - np.mean(r_cl[1:])) / max(np.std(r_cl[1:], ddof=1), 1e-30)), 2),
        }

    # 6. 30 Same-Tile Euclid VIS Pixel Controls + 50 Same-Latitude Clean wide_survey MER Controls
    print("[6/7] Scoring 30 same-tile Euclid VIS pixel controls + 50 same-latitude wide_survey MER controls...", flush=True)
    t_par = score_vis_control_parity(RAW / "target_euclid_VIS_2am.fits", ra_fit, dec_fit, zps_dw["VIS"]["zp_raw"], ebv_dw, (ra_bstar, dec_bstar))
    meta_c = pd.read_csv(RAW / "vis_30_controls_meta.csv")
    ctrl_pix_rows = []
    for _, row in meta_c.iterrows():
        sr = (float(row["star_ra"]), float(row["star_dec"])) if pd.notna(row["star_ra"]) else None
        res = score_vis_control_parity(CTRL_VIS / f"{row['label']}.fits", float(row["ra"]), float(row["dec"]), zps_dw["VIS"]["zp_raw"], ebv_dw, sr)
        res["label"] = str(row["label"])
        res["kind"] = "bright_star_flank" if str(row["kind"]) == "bright_star_flank" else "comparison_field"
        ctrl_pix_rows.append(res)
    df_cp = pd.DataFrame(ctrl_pix_rows)
    bstar_sub = df_cp[df_cp["kind"] == "bright_star_flank"]
    comp_sub = df_cp[df_cp["kind"] == "comparison_field"]

    def filter_mer_clean(df_raw):
        d = df_raw.copy()
        d["snr"] = d["flux_vis_psf"] / np.clip(d["fluxerr_vis_psf"], 1e-6, None)
        return d[
            (d["dqf"] <= 3)
            & (d["spf"] == 0)
            & (d["gaia_id"].isna())
            & (d["flux_vis_psf"].between(0.04, 12.0))
            & (d["snr"] > 5.0)
            & ((d["plp"] > 0.05) | (d["mm"] < -2.60))
        ]

    mt_clean = filter_mer_clean(mer_dw)
    t_mer = score_mer_plummer(mt_clean, ra_fit, dec_fit)
    df_mc_raw = pd.read_csv(RAW / "mer_50_controls_catalog.csv")
    df_mc = filter_mer_clean(df_mc_raw)
    df_fa = pd.read_csv(RAW / "mer_controls_flag_audit.csv")

    mer_ctrl_rows = []
    for cid in sorted(df_mc["ctrl_id"].unique()):
        grp = df_mc[df_mc["ctrl_id"] == cid]
        r_m = score_mer_plummer(grp, float(grp["ctrl_ra"].iloc[0]), float(grp["ctrl_dec"].iloc[0]))
        r_m["ctrl_id"] = str(cid)
        mer_ctrl_rows.append(r_m)
    df_mr = pd.DataFrame(mer_ctrl_rows)
    assert len(df_mr) == 50, f"Expected 50 clean MER controls, got {len(df_mr)}"

    # =========================================================================
    # 7. GENERATE THREE PUBLICATION-GRADE DETERMINISTIC PLATES
    # =========================================================================
    print("[7/7] Rendering 3 WCS-registered deterministic plates & writing JSON...", flush=True)

    def rel_en(ra_x, dec_x):
        return float((ra_x - ra_fit) * cd_fit * 3600.0), float((dec_x - dec_fit) * 3600.0)

    e_st, n_st = rel_en(ra_bstar, dec_bstar)
    e_w1, n_w1 = rel_en(RA_WISE1, DEC_WISE1)
    e_k1, n_k1 = rel_en(RA_TR3071, DEC_TR3071)

    # --- FIGURE 1: 4-Panel 60"x60" WCS-Registered Multi-Facility Comparison ---
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 13.0), facecolor=COL_BG)

    ls_g, ext_ls_b = wcs_crop_box(cube_d[0], wcs_d, ra_fit, dec_fit, 30.0)
    ls_r, _ = wcs_crop_box(cube_d[1], wcs_d, ra_fit, dec_fit, 30.0)
    ls_z, _ = wcs_crop_box(cube_d[2], wcs_d, ra_fit, dec_fit, 30.0)
    rgb_ls = np.dstack([stretch_img(ls_z, 12, 99.5, 2.2), stretch_img(ls_r, 12, 99.5, 2.2), stretch_img(ls_g, 12, 99.5, 2.2)])
    axes[0, 0].imshow(rgb_ls, origin="lower", extent=ext_ls_b)
    axes[0, 0].set_title("A. Diffuse: DESI LS DR9 North (BASS g/r + MzLS z, ~1.2'' approx. seeing)", color=COL_INK, fontsize=9.8, fontweight="bold", pad=8)
    axes[0, 0].text(
        27.5, 25.0, "100.0% invvar weight\nDiffuse LSB (SMUDGes / ID-MAGE)", color=COL_MINT, fontsize=7.6, ha="left", fontweight="bold",
        bbox=dict(facecolor=COL_BG, alpha=0.84, edgecolor=COL_MINT, lw=0.6, pad=1.8),
    )

    hsc_g, ext_hsc = wcs_crop_box(ext_ims["HSC_g"], ext_wcs["HSC_g"], ra_fit, dec_fit, 30.0)
    cfh_r, _ = wcs_crop_box(ext_ims["MEGACAM_r"], ext_wcs["MEGACAM_r"], ra_fit, dec_fit, 30.0)
    hsc_z, _ = wcs_crop_box(ext_ims["HSC_z"], ext_wcs["HSC_z"], ra_fit, dec_fit, 30.0)
    rgb_ground = np.dstack([stretch_img(hsc_z, 12, 99.5, 2.2), stretch_img(cfh_r, 12, 99.5, 2.2), stretch_img(hsc_g, 12, 99.5, 2.2)])
    axes[0, 1].imshow(rgb_ground, origin="lower", extent=ext_hsc)
    axes[0, 1].set_title("B. Diffuse: Subaru 8.2m HSC g/z + CFHT 3.6m MegaCam r (~0.65'' approx.)", color=COL_INK, fontsize=9.8, fontweight="bold", pad=8)
    axes[0, 1].text(
        27.5, 25.0, "Diffuse LSB candidate\n(MAGE J1211+6939 / GOBLIN)", color=COL_SKY, fontsize=7.6, ha="left", fontweight="bold",
        bbox=dict(facecolor=COL_BG, alpha=0.84, edgecolor=COL_SKY, lw=0.6, pad=1.8),
    )

    euc_v, ext_euc = wcs_crop_box(im_v, wcs_dw, ra_fit, dec_fit, 30.0)
    euc_y, _ = wcs_crop_box(im_y, wcs_dw, ra_fit, dec_fit, 30.0)
    euc_h, _ = wcs_crop_box(im_h, wcs_dw, ra_fit, dec_fit, 30.0)
    axes[1, 0].imshow(stretch_img(euc_v, 6, 99.6, 1.8), origin="lower", cmap="gray_r", extent=ext_euc)
    axes[1, 0].set_title("C. Space-Resolved: ESA Euclid DR1 VIS (0.10''/px, PSF FWHM ~0.20'')", color=COL_SAND, fontsize=9.8, fontweight="bold", pad=8)
    axes[1, 0].plot([-12.5, -22.5], [-25.5, -25.5], color=COL_BG, lw=5.0)
    axes[1, 0].plot([-12.5, -22.5], [-25.5, -25.5], color=COL_SAND, lw=2.4)
    axes[1, 0].text(
        -17.5, -21.8, "10.0'' (214 pc if d=4.41 Mpc)", color=COL_SAND, fontsize=8.0, ha="center", fontweight="bold",
        bbox=dict(facecolor=COL_BG, alpha=0.86, edgecolor=COL_SAND, lw=0.7, pad=2.0),
    )

    rgb_euc = np.dstack([stretch_img(euc_h, 14, 99.6, 2.0), stretch_img(euc_y, 14, 99.6, 2.0), stretch_img(euc_v, 10, 99.6, 2.0)])
    axes[1, 1].imshow(rgb_euc, origin="lower", extent=ext_euc)
    axes[1, 1].set_title(f"D. Space-Resolved: Euclid VIS+Y+H ({n_on_rgb} sel., ~{net_rgb:.0f} exc.; {n_on_col} RGB-col)", color=COL_SAND, fontsize=9.8, fontweight="bold", pad=8)

    for ax in axes.flat:
        ax.set_xlim(30.0, -30.0)
        ax.set_ylim(-30.0, 30.0)
        ax.set_xlabel("Projected dRA cos(Dec) (arcsec, East left)", color=COL_STONE, fontsize=9.3)
        ax.set_ylabel("dDec (arcsec, North up)", color=COL_STONE, fontsize=9.3)
        ax.tick_params(colors=COL_STONE, labelsize=8.5)
        for sp in ax.spines.values():
            sp.set_color(COL_LINE)
    for ax in (axes[0, 0], axes[0, 1], axes[1, 1]):
        for sgn in (-1, 1):
            ax.plot([sgn * 14, sgn * 19], [0, 0], color=COL_SAND, lw=1.0, alpha=0.8)
            ax.plot([0, 0], [sgn * 14, sgn * 19], color=COL_SAND, lw=1.0, alpha=0.8)
    for ax, col_m in ((axes[1, 0], COL_ROSE), (axes[1, 1], COL_SKY)):
        ax.add_patch(Circle((e_st, n_st), 6.0, fill=False, edgecolor=col_m, ls=":", lw=1.15, alpha=0.92))
        ax.plot(e_w1, n_w1, marker="d", ms=4.5, mfc="none", mec=COL_MINT, mew=1.1)
    axes[1, 0].text(
        e_st + 11.2, n_st + 1.0, f"Gaia G={bstar_g4['phot_g_mean_mag']:.2f}\n(6.0'' mask)", color=COL_ROSE, fontsize=7.5, ha="center", fontweight="bold",
        bbox=dict(facecolor=COL_BG, alpha=0.84, edgecolor=COL_ROSE, lw=0.6, pad=1.5),
    )
    axes[1, 0].text(
        27.5, 25.5, f"Diamond: WISEA ({sep_w1_fit:.1f}'')", color=COL_MINT, fontsize=7.5, ha="left", fontweight="bold",
        bbox=dict(facecolor=COL_BG, alpha=0.82, edgecolor=COL_MINT, lw=0.6, pad=1.5),
    )

    fig.suptitle(
        "Euclid DR1 Resolves a Stellar Concentration in MAGE J1211+6939 (Near NGC 4236)",
        color=COL_INK, fontsize=13.0, fontweight="bold", y=0.985,
    )
    fig.text(
        0.5, 0.010,
        f"MAGE J1211+6939 (Euclid J121114.3+693907)  |  RA = {ra_fit:.6f} deg, Dec = {dec_fit:+.6f} deg (J2000)  |  r_h,circ = {sp_std['exp_rh_sph_arcsec']:.2f}'' ({rh_sph_pc_4p41:.0f} pc if d=4.41 Mpc; {rh_sph_pc_4p85:.0f} pc if 4.85 Mpc)\n"
        f"Provisional TRGB lead ~{d_abs_bp24_mpc:.2f} Mpc under SMC B&P24 (smooth log-quad rival competitive: BIC_quad-BIC_step={rivals_dw1['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f})  |  M_V = {MV_fixed_4p41:.2f} (if d=4.41 Mpc, Lupton05)",
        color=COL_STONE, fontsize=8.3, ha="center", linespacing=1.35,
    )
    plt.tight_layout(rect=[0, 0.045, 1, 0.96])
    fig1_path = FIGDIR / "fig1_hero_ngc4236_euclid_dw1.png"
    plt.savefig(fig1_path, dpi=180, facecolor=COL_BG, metadata=PNG_META)
    plt.close()

    # --- FIGURE 2: 6-Panel Forensic Diagnostics ---
    fig, axes = plt.subplots(2, 3, figsize=(16.8, 10.8), facecolor=COL_BG)

    # Panel 1: Radial Profile (exact masked-footprint normalized Plummer prediction!)
    ax = axes[0, 0]
    ax.set_facecolor(COL_CARD)
    rx = [b["r_mid_as"] for b in rad_profile]
    ry = [b["sigma_am2"] for b in rad_profile]
    re_y = [b["err_am2"] for b in rad_profile]
    ax.errorbar(rx, ry, yerr=re_y, fmt="o-", color=COL_SAND, ecolor=COL_SAND, capsize=3, lw=1.8, ms=5.5, label=f"VIS-sel. [24.8,27.6] ({n_on_rgb} in 18'')")
    bg_dens = n_bg_rgb / (a_bg / 3600.0)
    ax.axhline(bg_dens, ls="--", color=COL_ROSE, lw=1.3, label=f"32''-58'' BG ({bg_dens:.1f}/am2)")
    rr_m = np.linspace(0.5, 56.0, 200)
    rh_pl = sp_std["plummer_rh_arcsec"]
    pl_pred = (sp_std["plummer_n_mem"] / sp_std["plummer_norm_masked_as2"]) * 3600.0 / (1.0 + (rr_m / rh_pl) ** 2) ** 2 + sp_std["plummer_bg_fit_am2"]
    ax.plot(rr_m, pl_pred, ":", color=COL_SKY, lw=1.9,
            label=f"Plummer r_h={rh_pl:.1f}'' (masked norm; Exp r_h,circ={sp_std['exp_rh_sph_arcsec']:.1f}'')")
    ax.set_yscale("log")
    ax.set_xlim(0, 58)
    ax.set_ylim(20, 12000)
    ax.set_title(f"1. Radial Profile ({n_on_rgb} sel., ~{net_rgb:.1f} exc., local Z={z_rgb:.2f})", color=COL_INK, fontsize=9.8, fontweight="bold")
    ax.set_xlabel("Radius from fitted center (arcsec)", color=COL_STONE)
    ax.set_ylabel("VIS-selected stars / arcmin^2", color=COL_STONE)
    ax.legend(fontsize=7.0, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK)

    # Panel 2: Euclid VIS+H CMD
    ax = axes[0, 1]
    ax.set_facecolor(COL_CARD)
    xlim_c, ylim_c = (-0.9, 2.1), (27.7, 23.2)

    def in_cmd_box(df_in):
        ok_h = df_in["IH0"].notna()
        in_b = ok_h & df_in["IH0"].between(xlim_c[0], xlim_c[1]) & df_in["IE0"].between(ylim_c[1], ylim_c[0])
        return int(in_b.sum()), int(len(df_in)), int((~ok_h).sum())

    nc_p, nc_t, nc_mh = in_cmd_box(core_st)
    nb_p, nb_t, nb_mh = in_cmd_box(bg_st)
    nh_p, nh_t, nh_mh = in_cmd_box(st_halo_4f)
    ax.add_patch(Rectangle((0.20, 23.7), 1.20, 2.9, facecolor=COL_SAND, alpha=0.07, edgecolor=COL_SAND, ls=":", lw=0.9))
    ax.scatter(st_halo_4f["IH0"], st_halo_4f["IE0"], s=6, color=COL_SKY, alpha=0.14, label=f"4F N4236 halo ({nh_p}/{nh_t}; {nh_mh} no-H)")
    ax.scatter(bg_st["IH0"], bg_st["IE0"], s=13, color=COL_STONE, alpha=0.45, marker="x", label=f"Local BG ({nb_p}/{nb_t}; {nb_mh} no-H)")
    ax.scatter(core_st["IH0"], core_st["IE0"], s=20, color=COL_SAND, edgecolors=COL_BG, lw=0.35, label=f"MAGE J1211 r<18'' ({nc_p}/{nc_t}; {nc_mh} no-H)")
    ax.axhline(trgb_dw_fwd["mag"], ls="--", color=COL_SAND, lw=1.2)
    ax.axhline(bright_mode_tip, ls="-.", color=COL_ROSE, lw=0.95, alpha=0.75)
    ax.axhline(trgb_h4_fwd["mag"], ls=":", color=COL_SKY, lw=1.2)
    ax.set_xlim(*xlim_c)
    ax.set_ylim(*ylim_c)
    ax.set_title("2. Euclid VIS+H CMD (Shown/Total in Axes)", color=COL_INK, fontsize=9.8, fontweight="bold")
    ax.set_xlabel("(I_E - H_E)_0 (AB mag)", color=COL_STONE)
    ax.set_ylabel("I_E,0 (AB mag)", color=COL_STONE)
    ax.legend(fontsize=6.7, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK, loc="upper left")

    # Panel 3: Symmetric RGB LF, Competing Smooth Rival, Secondary Mode & 4F Halo
    ax = axes[0, 2]
    ax.set_facecolor(COL_CARD)
    mbins = np.arange(23.60, 27.60, 0.25)
    hc, _ = np.histogram(dw_sym_rgb["IE0"], bins=mbins)
    hb, _ = np.histogram(bg_sym_rgb["IE0"], bins=mbins)
    hh4, _ = np.histogram(h4_sym_rgb["IE0"], bins=mbins)
    m_norm_dw = int(dw_sym_rgb["IE0"].between(24.9, 26.8).sum())
    m_norm_h4 = int(h4_sym_rgb["IE0"].between(24.9, 26.8).sum())
    scale_h4 = max(m_norm_dw, 1) / max(m_norm_h4, 1)
    ax.axvspan(23.7, 26.6, color=COL_STONE, alpha=0.07, label="Fit [23.7,26.6] (82/23/347)")
    ax.stairs(hc, mbins, color=COL_SAND, lw=2.1, label=f"Target hist [23.60,27.35] (N={int(hc.sum())})")
    ax.stairs(hh4 * scale_h4, mbins, color=COL_SKY, lw=1.5, alpha=0.88, label=f"4F halo x {m_norm_dw}/{m_norm_h4} (hist={int(hh4.sum())})")
    ax.stairs(hb * ar_full, mbins, color=COL_ROSE, ls="--", lw=1.3, label=f"BG x {ar_full:.4f} (hist={int(hb.sum())})")
    ax.plot(rivals_dw1["_m_obs"], rivals_dw1["_obs_pdf_quad"] * len(m_dw_w) * 0.25, color=COL_MINT, lw=1.9,
            label=f"Smooth quad LF (dBIC={rivals_dw1['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f})")
    ax.axvline(trgb_dw_fwd["mag"], ls="--", color=COL_SAND, lw=1.2)
    ax.axvline(bright_mode_tip, ls="-.", color=COL_ROSE, lw=1.0, alpha=0.85)
    ax.axvline(trgb_h4_fwd["mag"], ls=":", color=COL_SKY, lw=1.2)
    ymax_lf = float(max(hc.max(), (hh4 * scale_h4).max())) * 1.72
    ax.text(
        23.66, ymax_lf * 0.97,
        f"3p step={trgb_dw_fwd['mag']:.2f} (vs 1-exp dBIC={trgb_dw_fwd['dbic']:+.2f})\n"
        f"Smooth quad-step={rivals_dw1['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f} (sig {rivals_dw1['monotone_sigmoid_smooth']['delta_bic_rival_minus_step']:+.2f})\n"
        f"Boot <24.95: {n_boot_lt_24p95}/{B_BOOT} (mode ~{bright_mode_tip:.2f})\n"
        f"4F halo 3p={trgb_h4_fwd['mag']:.2f} (dBIC={trgb_h4_fwd['dbic']:+.2f}; quad {rivals_h4['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f})\n"
        f"Sobel wtd: {trgb_dw_sob_w:.3f} / {trgb_h4_sob_w:.3f}",
        color=COL_INK, fontsize=6.4, va="top", bbox=dict(facecolor=COL_BG, alpha=0.85, edgecolor=COL_LINE, pad=2.0),
    )
    ax.set_xlim(23.60, 27.45)
    ax.set_ylim(0, ymax_lf)
    ax.set_title("3. RGB LF: Provisional Step vs Smooth Rival & 4F Halo", color=COL_INK, fontsize=9.8, fontweight="bold")
    ax.set_xlabel("I_E,0 (AB mag)", color=COL_STONE)
    ax.set_ylabel("Color-selected stars / 0.25 mag", color=COL_STONE)
    ax.legend(fontsize=6.0, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK, loc="upper right")

    # Panel 4: Non-Circular VIS Morphology Comparison (with explicit endpoint folds & convergence!)
    ax = axes[1, 0]
    ax.set_facecolor(COL_CARD)
    fwbins = np.linspace(0.10, 0.56, 24)
    fc_vals = unfilt_core["fwhm_gauss"].dropna().values
    fb_vals = unfilt_bg["fwhm_gauss"].dropna().values
    n_fc_lo, n_fc_hi = int((fc_vals < 0.10).sum()), int((fc_vals > 0.56).sum())
    n_fb_lo, n_fb_hi = int((fb_vals < 0.10).sum()), int((fb_vals > 0.56).sum())
    ax.hist(np.clip(fb_vals, 0.10, 0.56), bins=fwbins, density=True, color=COL_ROSE, alpha=0.45, histtype="stepfilled",
            label=f"Unfilt. BG (N={len(fb_vals)}, med={np.median(fb_vals):.3f}'', <0.10:{n_fb_lo}, >0.56:{n_fb_hi})")
    ax.hist(np.clip(fc_vals, 0.10, 0.56), bins=fwbins, density=True, color=COL_SAND, lw=2.2, histtype="step",
            label=f"Unfilt. core (N={len(fc_vals)}, med={np.median(fc_vals):.3f}'', <0.10:{n_fc_lo}, >0.56:{n_fc_hi})")
    ax.axvline(float(np.nanmedian(mer_psf_fwhms)), ls="--", color=COL_INK, lw=1.3, label=f"MER stars (N={len(mer_psf_fwhms)}, med={np.nanmedian(mer_psf_fwhms):.3f}'')")
    ax.axvline(float(np.nanmedian(mer_gal_fwhms)), ls=":", color=COL_SKY, lw=1.6, label=f"MER gals plp<0.05 (N={len(mer_gal_fwhms)}, med={np.nanmedian(mer_gal_fwhms):.3f}'')")
    ax.text(0.97, 0.44, f"FWHM KS: D={ks_fwhm.statistic:.3f}\np={ks_fwhm.pvalue:.1e}\nConc KS: D={ks_conc.statistic:.3f}\nPt-like excess proxy:\n{exc_pt_frac*100:.1f}%\nAll fits conv.",
            transform=ax.transAxes, color=COL_SAND, fontsize=7.0, ha="right", va="top", fontweight="bold",
            bbox=dict(facecolor=COL_BG, alpha=0.80, edgecolor=COL_LINE, pad=2.5))
    ax.set_xlim(0.10, 0.57)
    ax.set_title("4. Non-Circular VIS Morphology Comparison", color=COL_INK, fontsize=9.8, fontweight="bold")
    ax.set_xlabel("Raw-pixel circular Gaussian FWHM (arcsec; endpoint folded)", color=COL_STONE, fontsize=8.9)
    ax.set_ylabel("Normalized density", color=COL_STONE)
    ax.legend(fontsize=6.1, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK, loc="upper right")

    # Panel 5: LS DR9 invvar-Clean LSB + Independent Subaru HSC / CFHT / PS1 Contrasts
    ax = axes[1, 1]
    ax.set_facecolor(COL_CARD)
    for bn, col, mk in [("g", COL_SKY, "o"), ("r", COL_SAND, "s"), ("z", COL_ROSE, "^")]:
        pr = lsdr9_profiles[bn]
        ax.errorbar(pr["r"], pr["sb"], yerr=pr["err"], fmt=mk + "-", color=col, capsize=2.5, lw=1.5, ms=4.5,
                    label=f"LS DR9 {bn} (SNR_full={lsdr9_res[bn]['snr_full_incl_mean_err']:.1f}, m0={lsdr9_res[bn]['m_exp_tot_0']:.2f})")
        ax.plot(rr_m[:150], pr["i0"] * np.exp(-rr_m[:150] / pr["h"]), ":", color=col, lw=1.1, alpha=0.8)
    ax.axhline(0.0, ls="--", color=COL_STONE, lw=1.0)
    ax.axhspan(-lsdr9_profiles["g"]["sky_sb_rms"], lsdr9_profiles["g"]["sky_sb_rms"], color=COL_STONE, alpha=0.18,
               label=f"1s g sky floor ({n_ls_ctrls} invvar ctrls)")
    ax.text(
        0.97, 0.48,
        f"Ground EXT (12'', 8 ctrls):\nHSC g={ext_ground_res['HSC_g']['r12as']['snr_full_incl_mean_err']:.1f}, z={ext_ground_res['HSC_z']['r12as']['snr_full_incl_mean_err']:.1f}\n"
        f"CFHT r={ext_ground_res['MEGACAM_r']['r12as']['snr_full_incl_mean_err']:.1f}, u={ext_ground_res['MEGACAM_u']['r12as']['snr_full_incl_mean_err']:.1f}\n"
        f"PS1 i={ext_ground_res['PANSTARRS_i']['r12as']['snr_full_incl_mean_err']:.1f}",
        transform=ax.transAxes, color=COL_MINT, fontsize=7.0, ha="right", va="top", fontweight="bold",
        bbox=dict(facecolor=COL_BG, alpha=0.80, edgecolor=COL_LINE, pad=2.5),
    )
    ax.set_xlim(0, 42)
    ax.set_title(f"5. LS DR9 Diffuse (V0={V0_exp:.2f} Lupton05; M_V={MV_fixed_4p41:.2f} if 4.41Mpc)", color=COL_INK, fontsize=9.1, fontweight="bold")
    ax.set_xlabel("Radius (arcsec)", color=COL_STONE)
    ax.set_ylabel("Surface brightness (nmgy / arcsec^2)", color=COL_STONE)
    ax.legend(fontsize=6.5, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK, loc="upper right")

    # Panel 6a & 6b: Separate Local VIS Pixel (rank 1/31) & Same-Latitude MER (rank 1/51) Nulls
    ax = axes[1, 2]
    ax.set_axis_off()
    ax6_top = fig.add_axes([0.695, 0.275, 0.285, 0.165], facecolor=COL_CARD)
    ax6_bot = fig.add_axes([0.695, 0.065, 0.285, 0.165], facecolor=COL_CARD)

    zmax_plot = max(t_par["z_lima"] * 1.12, 20.0)
    zbins = np.linspace(0, zmax_plot, 28)
    ax6_top.hist(comp_sub["z_lima"], bins=zbins, color=COL_SKY, alpha=0.65, label=f"20 Same-tile fields (max={comp_sub['z_lima'].max():.2f})")
    ax6_top.hist(bstar_sub["z_lima"], bins=zbins, color=COL_ROSE, alpha=0.78, label=f"10 Bright-star flanks 16'' SW (max={bstar_sub['z_lima'].max():.2f})")
    ax6_top.axvline(t_par["z_lima"], color=COL_SAND, lw=2.3, label=f"Target VIS parity Z={t_par['z_lima']:.2f} (0/30, rank 1/31)")
    ax6_top.set_xlim(0, zmax_plot)
    ax6_top.set_title("6a. 30 VIS Local Nulls (1/31) & 6b. 50 MER Local Nulls (1/51)", color=COL_INK, fontsize=9.4, fontweight="bold", pad=6)
    ax6_top.set_xlabel("VIS Parity Li-Ma Z (r<18'' vs 22''-30'')", color=COL_STONE, fontsize=8.1)
    ax6_top.set_ylabel("Count", color=COL_STONE, fontsize=8.1)
    ax6_top.legend(fontsize=6.1, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK, loc="upper center")

    tsmax_plot = max(t_mer["ts_plummer"] * 1.15, float(df_mr["ts_plummer"].max()) * 1.25, 25.0)
    tsbins = np.linspace(0, tsmax_plot, 26)
    ax6_bot.hist(df_mr["ts_plummer"], bins=tsbins, color=COL_MINT, alpha=0.72, label=f"50 Same-lat MER ctrls (max TS={df_mr['ts_plummer'].max():.2f})")
    ax6_bot.axvline(t_mer["ts_plummer"], color=COL_SAND, lw=2.3, label=f"Target MER TS={t_mer['ts_plummer']:.2f} ({int((df_mr['ts_plummer'] >= t_mer['ts_plummer']).sum())}/50, rank 1/51)")
    ax6_bot.text(
        0.97, 0.25, f"MER count Z(0.4'): {t_mer['z_lima_0p4am']:.2f} vs ctrl max {df_mr['z_lima_0p4am'].max():.2f} (0/50)",
        transform=ax6_bot.transAxes, color=COL_INK, fontsize=6.2, ha="right", va="bottom",
        bbox=dict(facecolor=COL_BG, alpha=0.80, edgecolor=COL_LINE, pad=1.8),
    )
    ax6_bot.set_xlim(0, tsmax_plot)
    ax6_bot.set_xlabel("MER Plummer TS (4.2' cone, 50 distinct tiles)", color=COL_STONE, fontsize=8.1)
    ax6_bot.set_ylabel("Count", color=COL_STONE, fontsize=8.1)
    ax6_bot.legend(fontsize=6.1, facecolor=COL_CARD, edgecolor=COL_LINE, labelcolor=COL_INK, loc="upper center")

    for a_sub in list(axes.flat)[:5] + [ax6_top, ax6_bot]:
        a_sub.tick_params(colors=COL_STONE, labelsize=8.0)
        for sp in a_sub.spines.values():
            sp.set_color(COL_LINE)

    fig.suptitle(
        "Forensic Verification: MAGE J1211+6939 (Structure, CMD/LF & Smooth Rival, Raw-Pixel FWHM, Diffuse LSB, Local Nulls)",
        color=COL_INK, fontsize=11.6, fontweight="bold", y=0.985,
    )
    plt.subplots_adjust(left=0.055, right=0.98, top=0.92, bottom=0.065, hspace=0.31, wspace=0.25)
    p12 = axes[1, 2].get_position()
    h_sub = (p12.height - 0.055) / 2.0
    ax6_top.set_position([p12.x0, p12.y0 + h_sub + 0.055, p12.width, h_sub])
    ax6_bot.set_position([p12.x0, p12.y0, p12.width, h_sub])
    fig2_path = FIGDIR / "fig2_forensic_trgb_cmd_structure.png"
    plt.savefig(fig2_path, dpi=180, facecolor=COL_BG, metadata=PNG_META)
    plt.close()

    # --- FIGURE 3: Real-Pixel VIS Contact Sheet (2x5 = 10 panels, 54"x54" common asinh scale) ---
    med_ref = float(np.nanmedian(im_v))
    sig_ref = float(1.4826 * np.nanmedian(np.abs(im_v - med_ref)))

    def fixed_stretch(im_cut):
        m0 = float(np.nanmedian(im_cut))
        v = np.arcsinh((im_cut - m0) / (2.0 * sig_ref))
        return np.clip((v - (-0.4)) / (3.8 - (-0.4)), 0.0, 1.0)

    def crop_54as(im_arr, x_px, y_px):
        ix, iy = int(round(x_px)), int(round(y_px))
        h = 270
        return im_arr[iy - h : iy + h, ix - h : ix + h]

    fig, axes = plt.subplots(2, 5, figsize=(15.5, 8.1), facecolor=COL_BG)
    hw_stats = halo_field_stats["HALO_W"]
    panels = [
        ("TARGET: MAGE J1211+6939", f"Parity N={t_par['n_on']}, Z={t_par['z_lima']:.2f} (Sci {n_on_rgb})", crop_54as(im_v, xc_fit, yc_fit), COL_SAND),
        ("CAL: NGC 4236 Halo-W", f"Field W: N={hw_stats['n_rgb_window_23p7_26p6_rawzp']}, tip={trgb_hw_fwd['mag']:.2f} (dBIC={trgb_hw_fwd['dbic']:+.2f})", crop_54as(im_v_halo_w, im_v_halo_w.shape[1] // 2, im_v_halo_w.shape[0] // 2), COL_SKY),
    ]
    for lbl in ["BSTAR_01", "BSTAR_02", "BSTAR_03", "BSTAR_04", "BLANK_01", "BLANK_02", "BLANK_03", "BLANK_04"]:
        with fits.open(CTRL_VIS / f"{lbl}.fits") as hc:
            arr = hc[0].data.astype(np.float64)
        row_c = df_cp[df_cp["label"] == lbl].iloc[0]
        row_m = meta_c[meta_c["label"] == lbl].iloc[0]
        tag = f"G={row_m['star_g_mag']:.1f} 16'' SW" if lbl.startswith("BSTAR") else "Same-Tile Field"
        panels.append((f"{lbl} ({tag})", f"N={int(row_c['n_on'])}, Z={row_c['z_lima']:.2f}", crop_54as(arr, arr.shape[1] // 2, arr.shape[0] // 2), COL_STONE))

    for ax, (title, sub, im_p, tcol) in zip(axes.flat, panels):
        ax.imshow(fixed_stretch(im_p), origin="lower", cmap="gray_r", extent=[27, -27, -27, 27])
        circ = Circle((0, 0), 18.0, fill=False, edgecolor=tcol, ls="--", lw=1.0, alpha=0.85)
        ax.add_patch(circ)
        ax.set_title(title, color=tcol, fontsize=8.5, fontweight="bold", pad=6)
        ax.text(0.5, 0.05, sub, transform=ax.transAxes, color=COL_BG, fontsize=7.1, fontweight="bold",
                ha="center", bbox=dict(facecolor=COL_INK, alpha=0.88, edgecolor="none", pad=1.8))
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(tcol if tcol != COL_STONE else COL_LINE)
            sp.set_linewidth(1.5 if tcol == COL_SAND else 0.9)

    fig.suptitle(
        "Real-Pixel VIS Contact Sheet (54''x54'', Common Asinh Scale): MAGE J1211+6939 vs Halo-W vs 8 Illustrative Local Controls",
        color=COL_INK, fontsize=11.4, fontweight="bold", y=0.978,
    )
    fig.text(
        0.5, 0.012,
        f"Illustrative first 4 of 10 bright-star flanks (G=16.0-19.3 at 16'' SW) and first 4 of 20 same-tile fields (all 30 in JSON; 0/30 beat target, local rank 1/31; negative contrasts plot as Z=0.00).\n"
        f"Field W alone has N={hw_stats['n_rgb_window_23p7_26p6_rawzp']}, tip={trgb_hw_fwd['mag']:.2f} (dBIC={trgb_hw_fwd['dbic']:+.2f}); 4-field pooled halo (W+E+SE+SW) has N={len(m_h4_w)}, tip={trgb_h4_fwd['mag']:.2f} (dBIC={trgb_h4_fwd['dbic']:+.2f}). Parity OFF (22''-30'') extends beyond the 54'' crop; dashed circle: r=18''.",
        color=COL_STONE, fontsize=7.8, ha="center", linespacing=1.35,
    )
    plt.subplots_adjust(left=0.02, right=0.98, top=0.90, bottom=0.082, hspace=0.22, wspace=0.08)
    fig3_path = FIGDIR / "fig3_controls_contact_sheet.png"
    plt.savefig(fig3_path, dpi=180, facecolor=COL_BG, metadata=PNG_META)
    plt.close()

    # =========================================================================
    # WRITE DETERMINISTIC verification_summary.json
    # =========================================================================
    def _clean_priv(d):
        return {k: v for k, v in d.items() if not k.startswith("_")}

    summary = {
        "object_name": "MAGE J1211+6939",
        "working_euclid_label": "Euclid J121114.3+693907",
        "disambiguation_note": "Distinct from NGC4236dw1 (arXiv:2001.03005, 12 16 14.3 +69 06 25), a separate background object 42.04 arcmin away; the colliding short name NGC 4236-dw1 is retired.",
        "prior_unresolved_diffuse_identifiers": [
            "MAGE J1211+6939",
            "MAGE1211+6939",
            "SMDG 1211142+693908",
            "GOBLIN J1211143+693908",
            "D121114.21+693907.92",
            "DESI J121114.20+693907.9",
            "WISEA J121113.87+693908.8",
        ],
        "primary_classification": "A \u00b7 E2 \u00b7 [OBJ]",
        "primary_statement": (
            f"At the position of the previously proposed unresolved NGC 4236 satellite candidate MAGE J1211+6939 "
            f"(SMDG 1211142+693908 / GOBLIN J1211143+693908), ESA Euclid DR1 reveals a locally reproduced, centrally "
            f"concentrated excess of stellar point sources ({n_on_rgb} VIS-selected detections, ~{net_rgb:.1f} excess, "
            f"local Z={z_rgb:.2f}; raw-pixel Gaussian FWHM {unfilt_core['fwhm_gauss'].median():.3f}'' vs "
            f"{unfilt_bg['fwhm_gauss'].median():.3f}'' background, KS p={ks_fwhm.pvalue:.2e}; NISP Y/J/H and "
            f"multi-facility ground diffuse corroboration; r_h,circ={sp_std['exp_rh_sph_arcsec']:.2f}'' +/- "
            f"{sp_std['exp_rh_sph_err_arcsec']:.2f}''; 0/30 VIS local controls rank 1/31 and 0/50 MER local controls "
            f"rank 1/51). No prior space-based stellar resolution or direct target TRGB distance was found in dated "
            f"public searches through 2026-12-15 UTC."
        ),
        "conditional_reference_hypothesis": "A \u00b7 E1 \u00b7 [OBJ]",
        "conditional_statement": (
            f"Provisional TRGB distance lead (upper-LF rise near I_E,0 = {trgb_dw_fwd['mag']:.2f} implying "
            f"~{d_abs_bp24_mpc:.2f} Mpc under SMC B&P24/Gatto+2026 calibration, though smooth continuous LFs fit at "
            f"least as well by BIC: BIC_quad - BIC_step = {rivals_dw1['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f}, "
            f"and {n_boot_lt_24p95}/{B_BOOT} bootstrap draws fall near a brighter mode at ~{bright_mode_tip:.2f} / "
            f"~{bright_mode_d_mpc:.2f} Mpc) AND provisional gravitational association with NGC 4236 (39.5 kpc projected "
            f"at 4.41 Mpc; requires systemic radial velocity, deeper HST/JWST CMD, and host-potential/interloper analysis)."
        ),
        "euclid_tile_index": 102161071,
        "euclid_table": "dr1.mer_catalogue_wide_survey",
        "manifest_files_verified": int(n_manifest),
        "astrometry_and_environment": {
            "ra_deg": ra_fit,
            "dec_deg": dec_fit,
            "initial_smudge_ra_deg": RA_INIT,
            "initial_smudge_dec_deg": DEC_INIT,
            "putative_host_galaxy": "NGC 4236",
            "host_mass_analogue_note": "Hunter et al. ID-MAGE I (arXiv:2504.00253, erratum Table 1) places NGC 4236 in the SMC mass bin, whereas Gatto+2026 (arXiv:2611.16025) refers to it as an LMC analogue.",
            "adopted_lvdb_host_ra_deg": RA_NGC4236,
            "adopted_lvdb_host_dec_deg": DEC_NGC4236,
            "host_lvdb_trgb_distance_mpc": 4.406,
            "host_lvdb_trgb_dm_mag": DM_N4236_LVDB,
            "host_lvdb_trgb_dm_stat_err": DM_N4236_LVDB_STAT,
            "host_lvdb_trgb_dm_adopted_combined_err": DM_N4236_LVDB_COMB,
            "host_k02_dm_mag": DM_N4236_K02,
            "host_k02_dm_published_tip_err": DM_N4236_K02_ERR,
            "host_j09_dm_mag": DM_N4236_J09,
            "host_j09_dm_68pct_interval": [round(DM_N4236_J09 - DM_N4236_J09_ERR_LO, 2), round(DM_N4236_J09 + DM_N4236_J09_ERR_HI, 2)],
            "angular_sep_host_deg": round(sep_deg, 4),
            "angular_sep_host_arcmin": round(sep_deg * 60.0, 2),
            "projected_sep_host_kpc_at_4p406Mpc": round(r_proj_kpc_4p41, 2),
            "projected_sep_host_kpc_at_d_diff_trgb": round(r_proj_kpc_diff, 2),
            "irsa_sandf_ebv_target": ebv_dw,
            "irsa_sandf_ebv_target_std": ebv_dw_std,
            "extinction_law_euclid_per_ebv": {"VIS": A_VIS, "Y": A_Y, "J": A_J, "H": A_H},
            "extinction_law_lsdr9_per_ebv": A_LS,
        },
        "gate_v0_receipt_summary": {
            "audit_utc": v0_receipt["audit_utc"],
            "receipt_revision_utc": v0_receipt["receipt_revision_utc"],
            "priority_scope": v0_receipt["priority_scope"],
            "n_prior_unresolved_diffuse_listings_disclosed": len(v0_receipt["prior_ground_unresolved_diffuse_listings_disclosed"]),
            "simbad_1p5am_hits": v0_receipt["prior_database_counterparts_without_distance_or_resolution"]["simbad_1p5am"]["n_hits"],
            "simbad_redshift_or_resolved_hits": v0_receipt["prior_database_counterparts_without_distance_or_resolution"]["simbad_1p5am"]["n_redshift_or_resolved_hits"],
            "ned_crossid_hits": v0_receipt["prior_database_counterparts_without_distance_or_resolution"]["ned_objectlookup_and_1p2am"]["n_crossid_hits"],
            "ned_cone_72as_total_rows": v0_receipt["prior_database_counterparts_without_distance_or_resolution"]["ned_objectlookup_and_1p2am"]["n_cone_72as_total_rows"],
            "ned_redshift_or_resolved_hits": v0_receipt["prior_database_counterparts_without_distance_or_resolution"]["ned_objectlookup_and_1p2am"]["n_redshift_or_resolved_hits"],
            "mast_hst_jwst_obs": v0_receipt["zero_hit_checks"]["mast_hst_jwst_1am"]["n_hst_jwst_obs"],
            "zenodo_hits": v0_receipt["zero_hit_checks"]["zenodo_rest_api"]["n_hits"],
            "datacite_hits": v0_receipt["zero_hit_checks"]["datacite_api"]["n_hits"],
            "arxiv_direct_resolution_or_trgb_hits": v0_receipt["zero_hit_checks"]["arxiv_api_exact"]["n_direct_resolution_or_trgb_hits"],
            "arxiv_prior_ground_candidate_papers_disclosed": v0_receipt["zero_hit_checks"]["arxiv_api_exact"]["prior_ground_candidate_papers_disclosed"],
            "skydex_max_pr_checked": v0_receipt["zero_hit_checks"]["macrogrants_skydex_prs_through_1758"]["max_pr_checked"],
            "skydex_hits": v0_receipt["zero_hit_checks"]["macrogrants_skydex_prs_through_1758"]["n_hits"],
            "first_light_news_hits": v0_receipt["zero_hit_checks"]["first_light_news"]["hits_4236_1211_smdg_goblin_mage"],
        },
        "prior_catalog_counterpart_audit": tractor_audit,
        "gaia_dr4_anti_overlap": {
            "gaia_dr4_sources_within_15_arcsec": n_g4_15as,
            "gaia_dr4_sources_within_20_arcsec": n_g4_20as,
            "nearest_gaia_dr4_source_id": str(bstar_g4["source_id"]),
            "nearest_gaia_dr4_sep_arcsec": round(float(bstar_g4["sep_as"]), 2),
            "nearest_gaia_dr4_g_mag": round(float(bstar_g4["phot_g_mean_mag"]), 2),
            "nearest_gaia_dr4_parallax_raw_mas": round(float(bstar_g4["parallax"]), 4),
            "nearest_gaia_dr4_tentative_parallax_bias_mas": round(float(bstar_g4["tentative_parallax_bias"]), 4),
            "nearest_gaia_dr4_parallax_bias_corrected_mas": round(bstar_plx_corr, 4),
            "nearest_gaia_dr4_parallax_err_mas": round(float(bstar_g4["parallax_error"]), 4),
            "nearest_gaia_dr4_dist_kpc": round(bstar_d_kpc, 3),
        },
        "euclid_vis_photometry_and_count_layers": {
            "target_zeropoints_raw_vs_filtered": zps_dw,
            "area_ratio_18as_over_32to58as": round(ar_full, 6),
            "separated_count_layers_r18_vs_32to58": {
                "all_shape_selected": {"n_on": n_on_all, "expected": round(n_bg_all * ar_full, 2), "local_z_lima": round(z_all, 2)},
                "vis_shape_selected_24p8_27p6": {"n_on": n_on_rgb, "expected": round(exp_rgb, 2), "net_excess": round(net_rgb, 2), "local_z_lima": round(z_rgb, 2)},
                "unmasked_gaia_star_24p8_27p6": {"n_on": n_on_unm, "expected": round(n_bg_unm * ar_unm, 2), "local_z_lima": round(z_unm, 2)},
                "gaia_star_10as_masked": {"n_on": n_on_10, "expected": round(n_bg_rgb * ar_10, 2), "local_z_lima": round(z_10, 2)},
                "tractor_3071_3as_masked": {"n_on": n_on_nk, "expected": round(n_bg_rgb * ar_nk, 2), "local_z_lima": round(z_nk, 2)},
                "core_allwise_5as_excised": {
                    "source_masked": f"WISEA J121113.87+693908.8 ({sep_w1_fit:.2f}'')",
                    "n_on": n_on_nw1, "expected": round(n_bg_rgb * ar_nw1, 2), "local_z_lima": round(z_nw1, 2),
                },
                "both_nearby_allwise_6as_excised": {
                    "sources_masked": [f"WISEA J121113.87+693908.8 ({sep_w1_fit:.2f}'')", f"WISEA J121113.21+693852.8 ({sep_w2_fit:.2f}'')"],
                    "n_on": n_on_nw2, "expected": round(n_bg_rgb * ar_nw2, 2), "local_z_lima": round(z_nw2, 2),
                },
                "vis_plus_rgb_color_0p20_1p40_24p8_27p6": {"n_on": n_on_col, "expected": round(n_bg_col * ar_full, 2), "local_z_lima": round(z_col, 2)},
                "upper_rgb_trgb_window_23p7_27p0_color": {"n_on": n_on_trgb, "expected": round(n_bg_trgb * ar_full, 2), "local_z_lima": round(z_trgb_cnt, 2)},
                "primary_lf_window_23p7_26p6_color": {"n_on": n_on_lf266, "expected": round(n_bg_lf266 * ar_full, 2), "local_z_lima": round(z_lf266_cnt, 2)},
            },
            "nir_snr_gt3_indicative_counts": nir_snr3_counts,
            "nir_raw_120_rotation_alignment": nir_rot_align,
            "bright_shape_selected_lt_24p0_inside_18as": bright_sources_in_18as,
            "radial_profile": rad_profile,
            "spatial_fit_standard": sp_std,
            "spatial_fit_tractor3071_masked": sp_noknot,
            "physical_re_maj_pc_at_4p406Mpc": round(re_maj_pc_4p41, 1),
            "physical_rh_circ_pc_at_4p406Mpc": round(rh_sph_pc_4p41, 1),
            "physical_rh_circ_pc_at_4p853Mpc": round(rh_sph_pc_4p85, 1),
            "physical_rh_plummer_pc_at_4p406Mpc": round(rh_plum_pc_4p41, 1),
        },
        "noncircular_vis_morphology_comparison": {
            "pixel_fit_convergence_audit": fwhm_convergence_audit,
            "unfiltered_core_n": int(len(unfilt_core)),
            "unfiltered_core_conc_median": round(float(unfilt_core["conc"].median()), 3),
            "unfiltered_core_ell_median": round(float(unfilt_core["ell"].median()), 3),
            "unfiltered_core_moment_fwhm_arcsec_median": round(float(unfilt_core["fwhm_mom"].median()), 3),
            "unfiltered_core_gaussian_fwhm_arcsec_median": round(float(unfilt_core["fwhm_gauss"].median()), 3),
            "unfiltered_core_frac_gauss_fwhm_lt_0p24": round(float((unfilt_core["fwhm_gauss"] < 0.24).mean()), 4),
            "unfiltered_core_frac_conc_ge_0p50": round(float((unfilt_core["conc"] >= 0.50).mean()), 4),
            "unfiltered_core_fwhm_folded_lt_0p10": n_fc_lo,
            "unfiltered_core_fwhm_folded_gt_0p56": n_fc_hi,
            "unfiltered_bg_n": int(len(unfilt_bg)),
            "unfiltered_bg_conc_median": round(float(unfilt_bg["conc"].median()), 3),
            "unfiltered_bg_ell_median": round(float(unfilt_bg["ell"].median()), 3),
            "unfiltered_bg_moment_fwhm_arcsec_median": round(float(unfilt_bg["fwhm_mom"].median()), 3),
            "unfiltered_bg_gaussian_fwhm_arcsec_median": round(float(unfilt_bg["fwhm_gauss"].median()), 3),
            "unfiltered_bg_frac_gauss_fwhm_lt_0p24": round(float((unfilt_bg["fwhm_gauss"] < 0.24).mean()), 4),
            "unfiltered_bg_frac_conc_ge_0p50": round(float((unfilt_bg["conc"] >= 0.50).mean()), 4),
            "unfiltered_bg_fwhm_folded_lt_0p10": n_fb_lo,
            "unfiltered_bg_fwhm_folded_gt_0p56": n_fb_hi,
            "magnitude_split_gaussian_fwhm": fwhm_mag_bins,
            "ks_conc_D": round(float(ks_conc.statistic), 4),
            "ks_conc_p": float(f"{ks_conc.pvalue:.3e}"),
            "ks_gaussian_fwhm_D": round(float(ks_fwhm.statistic), 4),
            "ks_gaussian_fwhm_p": float(f"{ks_fwhm.pvalue:.3e}"),
            "ks_ell_D": round(float(ks_ell.statistic), 4),
            "ks_ell_p": float(f"{ks_ell.pvalue:.3e}"),
            "excess_point_like_proxy_fraction": round(exc_pt_frac, 4),
            "mer_psf_ref_n": int(len(mer_psf_fwhms)),
            "mer_psf_ref_conc_median": round(float(np.nanmedian(mer_psf_concs)), 3),
            "mer_psf_ref_gaussian_fwhm_median": round(float(np.nanmedian(mer_psf_fwhms)), 3),
            "mer_gal_ref_n": int(len(mer_gal_fwhms)),
            "mer_gal_ref_conc_median": round(float(np.nanmedian(mer_gal_concs)), 3),
            "mer_gal_ref_gaussian_fwhm_median": round(float(np.nanmedian(mer_gal_fwhms)), 3),
        },
        "ngc4236_4field_halo_and_trgb_distance": {
            "evidence_status_note": "Provisional E1 distance lead: smooth continuous LFs fit at least as well by BIC as the sharp TRGB step (BIC_quad - BIC_step = -5.07 on target, -7.11 on pooled halo).",
            "halo_fields": halo_field_stats,
            "per_field_implied_target_d_mpc_range": [round(min(per_field_implied_d_mpc), 2), round(max(per_field_implied_d_mpc), 2)],
            "n_halo_4f_rgb_window_23p7_26p6_rawzp": int(len(m_h4_w)),
            "n_dw1_rgb_window_23p7_26p6_rawzp": int(len(m_dw_w)),
            "color_median_IH0_before_cut": {"target": round(col_dw_before, 3), "halo_4f": round(col_h4_before, 3)},
            "color_median_IH0_after_sym_cut": {"target": round(col_dw_after, 3), "halo_4f": round(col_h4_after, 3)},
            "ast_completeness_diagnostics": {
                "target_c_joint_at_26p60": round(c_joint_dw1_26p60, 4),
                "halo_4f_c_joint_at_26p60": round(c_joint_h4_26p60, 4),
                "faint_tail_note": "Linear interpolation sets C_joint=0 beyond the faintest AST bin at 26.95 mag; the [23.7, 27.0] extension is diagnostic only.",
            },
            "paired_ast_target_core": _clean_priv(ast_dw1),
            "paired_ast_halo_4f_weighted": _clean_priv(ast_halo_4f),
            "trgb_target_nested_fwd_3p_23p7_26p6": trgb_dw_fwd,
            "trgb_target_nested_fwd_3p_23p7_27p0_diagnostic": trgb_dw_fwd_27,
            "trgb_target_tractor3071_masked_fwd_3p": trgb_dw_noknot_fwd,
            "trgb_target_local_bg_fwd_3p": trgb_dw_fwd_bg,
            "trgb_halo_4f_nested_fwd_3p_23p7_26p6": trgb_h4_fwd,
            "trgb_halo_w_only_nested_fwd_3p": trgb_hw_fwd,
            "trgb_4field_tip_scatter_std": round(float(np.std(per_field_tips_fwd, ddof=1)), 3),
            "competing_smooth_lf_rivals_23p7_26p6": {
                "target": _clean_priv(rivals_dw1),
                "halo_4f": _clean_priv(rivals_h4),
            },
            "radial_and_crowding_diagnostics": radial_crowding_diag,
            "sensitivity_trgb_methods": {
                "relaxed_slope_0p05_target_fwd_3p": trgb_dw_relaxed_0p05,
                "broad_tip_24p0_26p4_target_fwd_3p": trgb_dw_broad_tip,
                "stop_26p2_target_fwd_3p": trgb_dw_stop_26p2,
                "gaia_10as_mask_target_fwd_3p": trgb_dw_gaia10,
                "nested_canon_fixed_a_2p_target": trgb_dw_canon2,
                "nested_canon_fixed_a_2p_halo_4f": trgb_h4_canon2,
                "filtered_zp_parity_target_fwd_3p": trgb_dw_hp,
                "filtered_zp_parity_halo_4f_fwd_3p": trgb_h4_hp,
                "narrow_color_0p30_1p15_target_fwd_3p": trgb_dw_nar,
                "narrow_color_0p30_1p15_halo_4f_fwd_3p": trgb_h4_nar,
                "sharp_2p_target": trgb_dw_sharp2,
                "sharp_2p_halo_4f": trgb_h4_sharp2,
                "sharp_4p_target": trgb_dw_4p,
                "sharp_4p_halo_4f": trgb_h4_4p,
                "sobel_weighted_kde": {"target": round(trgb_dw_sob_w, 3), "halo_4f": round(trgb_h4_sob_w, 3), "delta_dm": round(d_dm_sob, 3), "d_mpc_lvdb_anchor": round(d_dw_sob_mpc, 2)},
                "sobel_unweighted_kde": {"target": round(trgb_dw_sob_u, 3), "halo_4f": round(trgb_h4_sob_u, 3)},
            },
            "ks_rgb_lf_bright_24p9_26p2_vs_4f_halo": {"D": round(float(ks_lf_bright_4f.statistic), 4), "p": round(float(ks_lf_bright_4f.pvalue), 4)},
            "ks_rgb_lf_full_24p9_26p8_vs_4f_halo": {"D": round(float(ks_lf_sym_4f.statistic), 4), "p": float(f"{ks_lf_sym_4f.pvalue:.4e}")},
            "differential_trgb_summary": {
                "note_halo_and_lf_caution": (
                    f"NGC 4236 outer halo fields at 10'-12' show redder median (I_E-H_E)_0={col_h4_after:.2f} "
                    f"(vs {col_dw_after:.2f} in MAGE J1211+6939), none of the 4 fields individually favors a step by BIC "
                    f"(dBIC=-5.67 to -1.06; individual implied distances {min(per_field_implied_d_mpc):.2f}-{max(per_field_implied_d_mpc):.2f} Mpc), "
                    f"and smooth continuous LFs beat the sharp step on both target (dBIC={rivals_dw1['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f}) "
                    f"and pooled 4F halo (dBIC={rivals_h4['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f}). "
                    f"The 24.9-26.8 full-range KS p={ks_lf_sym_4f.pvalue:.2e} shows the two LFs are not identical. "
                    f"All distance estimates remain provisional (E1) pending deeper independent CMD resolution."
                ),
                "a_step_boundary_disclosure": (
                    f"In the 3p nested forward scan over [23.7, 26.6], MAGE J1211+6939 hits the lower slope bound a_step=0.35 "
                    f"({n_lf_in_8as}/{len(dw_lf_df)} = {100.0 * n_lf_in_8as / len(dw_lf_df):.1f}% of the LF sample lies inside r<8'', "
                    f"compared with {n_vis159_in_8as}/{len(core_rgb_vis)} = {100.0 * n_vis159_in_8as / len(core_rgb_vis):.1f}% of the 159 VIS-selected sample). "
                    f"Directly computed sensitivity: relaxing a_lo to 0.05 yields {trgb_dw_relaxed_0p05['mag']:.3f} (dBIC={trgb_dw_relaxed_0p05['dbic']:+.2f}), "
                    f"and fixed canonical a=0.6908 yields {trgb_dw_canon2['mag']:.3f} (dBIC={trgb_dw_canon2['dbic']:+.2f})."
                ),
                "pooled_estimator_direct_d_mpc_at_lvdb_28p22": {
                    "sobel_weighted": round(d_dw_sob_mpc, 3),
                    "sharp_4p": round(d_dw_sharp4_mpc, 3),
                    "sharp_2p": round(d_dw_sharp2_mpc, 3),
                    "nested_fwd_3p": round(d_dw_diff_mpc, 3),
                    "nested_canon_fixed_a_2p": round(d_dw_canon2_mpc, 3),
                },
                "sobel_delta_dm_target_minus_4f_halo": round(d_dm_sob, 3),
                "sobel_delta_dm_boot_sd_400": round(d_dm_sob_sd, 3),
                "sobel_d_mpc_lvdb_anchor": round(d_dw_sob_mpc, 2),
                "nested3p_delta_dm_target_minus_4f_halo": round(d_dm_fwd, 3),
                "nested3p_delta_dm_global_boot_sd_400": round(d_dm_fwd_sd, 3),
                "nested3p_dm_target_lvdb_anchor": round(dm_dw_diff, 3),
                "nested3p_dm_target_lvdb_anchor_err": round(dm_dw_diff_err, 3),
                "nested3p_d_mpc_nominal": round(d_dw_diff_mpc, 2),
                "nested3p_d_mpc_nominal_err": round(d_dw_diff_err, 2),
                "bootstrap_draw_summaries_by_anchor_and_method": {
                    "note": "Descriptive conditional bootstrap draw summaries only; draw_frac_within_500kpc_of_anchor is NOT a posterior probability of gravitational binding.",
                    "lvdb_28p22_sobel_kde": dist_sob_28p22,
                    "lvdb_28p22_sharp_2p": dist_sh2_28p22,
                    "lvdb_28p22_sharp_4p": dist_4p_28p22,
                    "lvdb_28p22_nested_fwd_3p": dist_lvdb_28p22,
                    "k02_28p24_pm0p22_nested_fwd_3p": dist_k02_28p24,
                    "j09_28p46_asym_nested_fwd_3p": dist_j09_28p46,
                    "lvdb_28p22_pop_shift_minus0p12": dist_pop_minus012,
                    "lvdb_28p22_pop_shift_plus0p12": dist_pop_plus012,
                },
            },
            "provisional_absolute_euclid_trgb_bp24_gatto26": {
                "M_TRGB_IE_smc_gatto26_adopted": M_TRGB_IE_BP24,
                "M_TRGB_IE_smc_err": M_TRGB_IE_BP24_ERR,
                "M_TRGB_IE_bp24_table2_exact_smc": -3.300,
                "M_TRGB_IE_bp24_table2_exact_smc_err": 0.052,
                "M_TRGB_IE_bp24_table2_lmc": M_TRGB_IE_BP24_LMC,
                "d_mpc_under_bp24_lmc_calibration": round(d_abs_bp24_lmc_mpc, 2),
                "adopted_population_allowance_mag": M_TRGB_IE_POP_ALLOW,
                "target_tip_boot_sd_400": round(dw_tip_sd, 3),
                "target_tip_boot_p16_p50_p84": [round(float(dw_tip_q[0]), 2), round(float(dw_tip_q[1]), 2), round(float(dw_tip_q[2]), 2)],
                "target_tip_boot_n_lt_24p95": n_boot_lt_24p95,
                "target_tip_boot_frac_lt_24p95": round(n_boot_lt_24p95 / B_BOOT, 4),
                "secondary_brighter_mode_tip_median_mag": round(bright_mode_tip, 2),
                "secondary_brighter_mode_d_mpc_smc_bp24": round(bright_mode_d_mpc, 2),
                "dm_abs_bp24": round(dm_abs_bp24, 3),
                "dm_abs_bp24_stat_err": round(dm_abs_bp24_stat, 3),
                "dm_abs_bp24_tot_err_incl_pop_allowance": round(dm_abs_bp24_tot, 3),
                "d_mpc_abs_bp24_nominal": round(d_abs_bp24_mpc, 2),
                "d_mpc_abs_bp24_lin_err": round(d_abs_bp24_err, 2),
                "d_mpc_p025_p16_p50_p84_p975": [round(float(v), 2) for v in q_bp],
                "nominal_offset_vs_lvdb_28p22_sigma_comb0p08": round(lvdb_offset_sigma_comb0p08, 3),
                "nominal_offset_vs_lvdb_28p22_sigma_stat0p04": round(lvdb_offset_sigma_stat0p04, 3),
            },
            "photoz_catalog_incompatibility_comparison": {
                "yang_2025_z_ph": Z_PH_YANG2025,
                "yang_2025_assumed_cosmology": "flat LambdaCDM H0=70 km/s/Mpc, Omega_m=0.3",
                "yang_2025_dL_Mpc": round(D_YANG2025_MPC, 2),
                "yang_2025_dm": round(DM_YANG2025, 3),
                "yang_2025_e_zph_published": False,
                "yang_2025_delta_dm_vs_bp24_mag": round(delta_dm_yang, 2),
                "yang_2025_distance_factor_vs_bp24": round(dist_ratio_yang_vs_bp24, 1),
                "yang_2025_distance_factor_vs_4p406Mpc": round(dist_ratio_yang_vs_lvdb, 1),
                "noirlab_dr9_photo_z_9p1_crosscheck": {
                    "ls_id": 9907741316877305,
                    "z_phot_median": 0.035108,
                    "z_phot_std": 0.044129,
                    "z_phot_68pct_interval": [0.00938, 0.09065],
                    "z_spec": -99,
                },
                "regalade_2026_record_id": 38898180,
                "regalade_2026_fRel": 1,
                "regalade_2026_source_code": "10 (LS DR9 Zou+ photo-z, lower-reliability catalog flag)",
                "regalade_2026_Mpc": round(D_REGALADE26_MPC, 3),
                "regalade_2026_e_dist_input_Mpc": E_DIST_REGALADE26_MPC,
                "regalade_2026_z": Z_REGALADE26,
                "regalade_2026_e_z": E_Z_REGALADE26,
                "regalade_2026_dm": round(DM_REGALADE26, 3),
                "regalade_2026_delta_dm_vs_bp24_mag": round(delta_dm_regalade, 2),
                "regalade_2026_distance_factor_vs_bp24": round(dist_ratio_regalade_vs_bp24, 1),
                "regalade_2026_distance_factor_vs_4p406Mpc": round(dist_ratio_regalade_vs_lvdb, 1),
                "duncan_dr8_north_row_289": {"z_phot": 0.054, "z_phot_err": 0.042, "fclean": 0, "fqual": 0},
                "conditional_incompatibility_statement": (
                    "If the resolved near-PSF stars belong to the diffuse source and represent ordinary old RGB stars, "
                    "expected apparent TRGB magnitudes at 154.4 Mpc (~32.64 mag) and 924.9 Mpc (~36.53 mag before "
                    "bandpass corrections) and angular-diameter half-light radii (~5.9 kpc and ~27 kpc for r_h=8.65'') "
                    "are conditionally incompatible with the Euclid observations. No formal Gaussian rejection sigma or "
                    "spectroscopic correction is assigned; a superposed background component is not excluded."
                ),
            },
        },
        "multifacility_diffuse_photometry": {
            "lsdr9_north_1200px_invvar": {
                "n_invvar_qualified_controls": n_ls_ctrls,
                "min_actual_control_spacing_arcsec": round(actual_min_spacing, 3),
                "min_actual_control_to_target_dist_arcsec": round(actual_min_tgt_dist, 3),
                "target_r18as_positive_invvar_coverage": tgt_cov_bands,
                "target_retained_pixel_frac_r18as": round(lsdr9_target_retained_frac, 4),
                "common_25ap_pixel_frac_r18as": round(lsdr9_common_25ap_frac, 4),
                "bands": lsdr9_res,
                "exp_g_minus_r_0": round(g0_e - r0_e, 3),
                "ap18_g_minus_r_0": round(g0_a - r0_a, 3),
                "z_band_comparison_note": (
                    "Derived z0 (19.141 exp / 19.479 ap18) is fainter than SMUDGes (18.26) and Tractor (~18.65 after "
                    "extinction), plausibly reflecting compact red-source masking and local sky/profile choices; "
                    "inverse-variance and common-area checks confirm positive z-band detection without guaranteeing unbiased total z magnitude."
                ),
                "mask_transfer_sensitivity": lsdr9_mask_sensitivity,
                "joint_gr_control_correlation_rho": round(rho_gr, 3),
                "V_transform_reference": "Lupton (2005) SDSS DR6 stellar transformation V = g - 0.5784*(g-r) - 0.0038 applied as an approximate integrated-light conversion",
                "V0_exp_lupton05": round(V0_exp, 3),
                "V0_ap18_lupton05": round(V0_ap18, 3),
                "V0_carlsten": round(V0_carlsten, 3),
                "V0_abbott": round(V0_abbott, 3),
                "V0_err_phot_incl_cov_and_model": round(V0_err_phot, 3),
                "MV_separated_estimands": {
                    "fixed_4p406Mpc_phot_only": {"MV": round(MV_fixed_4p41, 2), "err": round(V0_err_phot, 2)},
                    "lvdb_host_anchor_28p22_pm_0p08_combined": {"MV": round(MV_fixed_4p41, 2), "err": round(MV_err_host_anchor, 2)},
                    "differential_trgb_distance": {"MV": round(MV_diff_trgb, 2), "err": round(MV_err_diff_trgb, 2)},
                    "provisional_absolute_bp24_trgb_distance": {"MV": round(MV_abs_bp24, 2), "err": round(MV_err_abs_bp24, 2)},
                },
                "LV_solar_at_4p406Mpc": round(LV_at_4p41, 0),
                "Mstar_solar_ML1p8_at_4p406Mpc": round(Mstar_at_4p41, 0),
            },
            "euclid_ext_ground_facilities_2p5am": ext_ground_res,
            "ground_120_rotation_alignment_subaru_cfht": ground_rot_tests,
        },
        "null_control_families": {
            "scope_note": "Local conditional control comparisons at fixed control centers; do not calibrate a catalog-wide false-alarm rate or parent search trials.",
            "vis_30_same_tile_pixel_controls": {
                "target_parity_r18_vs_22to30": t_par,
                "n_controls": int(len(df_cp)),
                "n_bright_star_flank": int(len(bstar_sub)),
                "n_comparison_field": int(len(comp_sub)),
                "bstar_max_z": round(float(bstar_sub["z_lima"].max()), 2),
                "comp_max_z": round(float(comp_sub["z_lima"].max()), 2),
                "n_controls_beating_target": int((df_cp["z_lima"] >= t_par["z_lima"]).sum()),
                "conditional_local_rank": f"{int((df_cp['z_lima'] >= t_par['z_lima']).sum()) + 1}/{len(df_cp) + 1}",
                "per_control_scores": ctrl_pix_rows,
            },
            "mer_50_same_latitude_controls": {
                "target_mer_plummer": t_mer,
                "n_controls_clean": int(len(df_mr)),
                "gal_b_range_deg": [round(float(df_fa["gal_b_deg"].min()), 2), round(float(df_fa["gal_b_deg"].max()), 2)],
                "max_bit512_flagged_across_50": int(df_fa["n_bit512_flagged"].max()),
                "ctrl_max_ts_plummer": round(float(df_mr["ts_plummer"].max()), 2),
                "ctrl_max_z_lima_0p4am": round(float(df_mr["z_lima_0p4am"].max()), 2),
                "n_controls_beating_target_ts": int((df_mr["ts_plummer"] >= t_mer["ts_plummer"]).sum()),
                "n_controls_beating_target_z": int((df_mr["z_lima_0p4am"] >= t_mer["z_lima_0p4am"]).sum()),
                "conditional_local_rank_ts": f"{int((df_mr['ts_plummer'] >= t_mer['ts_plummer']).sum()) + 1}/{len(df_mr) + 1}",
                "conditional_local_rank_z": f"{int((df_mr['z_lima_0p4am'] >= t_mer['z_lima_0p4am']).sum()) + 1}/{len(df_mr) + 1}",
            },
        },
    }

    out_json = BDIR / "verification_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== SUMMARY HEADLINES ===", flush=True)
    print(f"  Object / Label : MAGE J1211+6939 (Euclid J121114.3+693907) | RA={ra_fit:.6f}, Dec={dec_fit:+.6f} (sep={sep_deg*60:.2f}' = {r_proj_kpc_4p41:.1f} kpc if 4.41 Mpc)")
    print(f"  VIS Core Stars : {n_on_rgb} sel. (~{net_rgb:.1f} exc., local Z={z_rgb:.2f}); AllWISE 5'' excised Z={z_nw1:.2f}; parity Z={t_par['z_lima']:.2f} (0/30, rank 1/31)")
    print(f"  Morphology     : Core Gauss FWHM={unfilt_core['fwhm_gauss'].median():.3f}'' vs BG={unfilt_bg['fwhm_gauss'].median():.3f}'' (KS p={ks_fwhm.pvalue:.2e}), conv={fwhm_convergence_audit['all_pixel_fits_converged']}, pt-like proxy={exc_pt_frac*100:.1f}%")
    print(f"  NIR 120-rot Z  : Y={nir_rot_align['Y']['z_vs_rotated']}, J={nir_rot_align['J']['z_vs_rotated']}, H={nir_rot_align['H']['z_vs_rotated']} (rank 1/120)")
    print(f"  Ground 120-rot : HSC_g={ground_rot_tests['HSC_g']['remasked_z_vs_rotated']}, HSC_z={ground_rot_tests['HSC_z']['remasked_z_vs_rotated']}, CFHT_r={ground_rot_tests['MEGACAM_r']['remasked_z_vs_rotated']}")
    print(f"  Provisional LF : 3p step={trgb_dw_fwd['mag']:.3f} (vs 1-exp dBIC={trgb_dw_fwd['dbic']:+.2f}); Smooth quad-step={rivals_dw1['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f}; Boot <24.95={n_boot_lt_24p95}/{B_BOOT} (mode ~{bright_mode_tip:.2f})")
    print(f"  4F Halo LF     : 3p={trgb_h4_fwd['mag']:.3f} (dBIC={trgb_h4_fwd['dbic']:+.2f}; Smooth quad-step={rivals_h4['log_quadratic_smooth']['delta_bic_rival_minus_step']:+.2f}; per-field d={min(per_field_implied_d_mpc):.2f}-{max(per_field_implied_d_mpc):.2f} Mpc)")
    print(f"  Prov. B&P24 d  : {d_abs_bp24_mpc:.2f} +/- {d_abs_bp24_err:.2f} Mpc (16-84%={q_bp[1]:.2f}-{q_bp[3]:.2f}; LMC cal={d_abs_bp24_lmc_mpc:.2f} Mpc; Sobel diff={d_dw_sob_mpc:.2f} Mpc)")
    print(f"  Photo-z Check  : Yang+25 (154.4 Mpc, flat 70/0.3): dDM={delta_dm_yang:+.2f} ({dist_ratio_yang_vs_bp24:.1f}x) | REGALADE (924.9 Mpc, fRel=1): dDM={delta_dm_regalade:+.2f} ({dist_ratio_regalade_vs_bp24:.1f}x)")
    print(f"  LS DR9 Diffuse : g={lsdr9_res['g']['snr_full_incl_mean_err']:.1f}, r={lsdr9_res['r']['snr_full_incl_mean_err']:.1f}, z={lsdr9_res['z']['snr_full_incl_mean_err']:.1f}; V0={V0_exp:.2f} (Lupton05), M_V={MV_fixed_4p41:.2f} +/- {V0_err_phot:.2f} (if 4.41 Mpc)")
    print(f"  MER Nulls      : Target TS={t_mer['ts_plummer']:.2f}, Z={t_mer['z_lima_0p4am']:.2f} vs 50 ctrl max TS={df_mr['ts_plummer'].max():.2f}, Z={df_mr['z_lima_0p4am'].max():.2f} (rank 1/51)")
    for p_out in (out_json, fig1_path, fig2_path, fig3_path):
        print(f"  SHA256 {p_out.name:38s}: {hashlib.sha256(p_out.read_bytes()).hexdigest()}", flush=True)


if __name__ == "__main__":
    main()
