"""Pure-Python I/O and coordinate remapping for 2014 solar synoptic FITS, PSI MAS/CHD HDF4, and OMNI2 data.

Standardized spherical coordinate convention used throughout this codebase:
- Colatitude theta in [0, pi], with theta=0 at North Pole (+90 deg lat) and theta=pi at South Pole (-90 deg lat).
- Carrington longitude phi in [0, 2*pi), increasing eastward in Carrington longitude (0 to 360 deg).
- All 2D arrays on the standard analysis grid have shape (N_theta, N_phi) with axis 0 = theta (N->S), axis 1 = phi (0->2*pi).
"""

import csv
import gzip
import re
import struct
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from datetime import datetime

R_SUN_CM = 6.957e10
R_SUN_M = 6.957e8
AU_M = 1.495978707e11
MAS_B0_GAUSS = 2.2068908  # PSI MAS code magnetic-field unit in Gauss (4*pi*... -> 2.2068908 G)
WB_PER_G_RSUN2 = (R_SUN_CM ** 2) * 1e-8  # 1 G * R_sun^2 in Weber (= 4.83998e13 Wb)


def read_fits_primary(path, gz=False):
    """Read uncompressed primary HDU image from a FITS (or .fts.gz) file."""
    with open(path, "rb") as f:
        raw = f.read()
    if gz or path.endswith(".gz"):
        raw = gzip.decompress(raw)
    pos = 0
    meta = {}
    while pos < len(raw):
        block = raw[pos : pos + 2880]
        pos += 2880
        end_found = False
        for i in range(0, 2880, 80):
            card = block[i : i + 80].decode("ascii", errors="replace")
            if "=" in card[:10]:
                k = card[:8].strip()
                v = card[10:].split("/")[0].strip().strip("'")
                meta[k] = v
            if card.startswith("END") and (len(card) == 3 or card[3] == " "):
                end_found = True
                break
        if end_found:
            break
    naxis = int(meta["NAXIS"])
    bitpix = int(meta["BITPIX"])
    dims = [int(meta[f"NAXIS{k}"]) for k in range(1, naxis + 1)]
    dtype_map = {8: ">u1", 16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}
    dt = dtype_map[bitpix]
    n = int(np.prod(dims))
    nbytes = n * (abs(bitpix) // 8)
    arr = np.frombuffer(raw[pos : pos + nbytes], dtype=dt).reshape(dims[::-1]).astype(np.float64)
    bscale = float(meta.get("BSCALE", 1.0))
    bzero = float(meta.get("BZERO", 0.0))
    return arr * bscale + bzero, meta


def read_hdf4_sds(path):
    """Pure-Python reader for uncompressed HDF4 Scientific Data Set (PSI MAS / CHD format).

    Returns (data_array, list_of_1d_coordinate_scales).
    """
    with open(path, "rb") as f:
        buf = f.read()
    if buf[:4] != b"\x0e\x03\x13\x01":
        raise ValueError(f"Not an HDF4 file: {path}")
    dds = []
    pos = 4
    while pos != 0 and pos < len(buf):
        ndd, next_off = struct.unpack(">HI", buf[pos : pos + 6])
        pos += 6
        for _ in range(ndd):
            tag, ref, off, length = struct.unpack(">HHII", buf[pos : pos + 12])
            pos += 12
            if tag != 1:
                dds.append((tag, ref, off, length))
        pos = next_off
    by_tag = {}
    for t, r, o, l in dds:
        by_tag.setdefault(t, []).append((r, o, l))
    _, off_d_dim, len_d_dim = by_tag[701][0]
    chunk = buf[off_d_dim : off_d_dim + len_d_dim]
    rank = struct.unpack(">H", chunk[:2])[0]
    dims = struct.unpack(f">{rank}I", chunk[2 : 2 + 4 * rank])
    _, off_d, len_d = by_tag[702][0]
    n = int(np.prod(dims))
    if len_d == 4 * n:
        dtype = ">f4"
    elif len_d == 8 * n:
        dtype = ">f8"
    elif len_d == n:
        dtype = ">u1"
    elif len_d == 2 * n:
        dtype = ">i2"
    else:
        raise ValueError(f"Unexpected HDF4 data length {len_d} for dims {dims} in {path}")
    arr = np.frombuffer(buf[off_d : off_d + len_d], dtype=dtype).reshape(dims).astype(np.float64)
    scales = []
    if 703 in by_tag:
        _, off_s, len_s = by_tag[703][0]
        sb = buf[off_s : off_s + len_s]
        if len_s == rank + 4 * sum(dims):
            sdtype, sitem = ">f4", 4
        elif len_s == rank + 8 * sum(dims):
            sdtype, sitem = ">f8", 8
        else:
            sdtype, sitem = None, 0
        if sdtype is not None:
            p = rank
            for d in dims:
                scales.append(np.frombuffer(sb[p : p + sitem * d], dtype=sdtype).astype(np.float64))
                p += sitem * d
    return arr, scales


def make_uniform_grid(n_theta, n_phi):
    """Cell-centered uniform (theta, phi) grid and exact spherical cell solid-angle weights (sum = 4*pi)."""
    dth = np.pi / n_theta
    dph = 2.0 * np.pi / n_phi
    th = (np.arange(n_theta) + 0.5) * dth
    ph = (np.arange(n_phi) + 0.5) * dph
    th_edges = np.linspace(0.0, np.pi, n_theta + 1)
    dmu = np.cos(th_edges[:-1]) - np.cos(th_edges[1:])  # exact integral of sin(th) dth
    weights = dmu[:, None] * np.full((1, n_phi), dph)
    return th, ph, weights


def fill_polar_nans(arr2d):
    """Fill polar missing values (NaN) by nearest valid latitudinal ring mean (as in Iijima 2025)."""
    out = arr2d.copy()
    ny, nx = out.shape
    for j in range(ny):
        row = out[j]
        bad = ~np.isfinite(row)
        if bad.all():
            continue
        if bad.any():
            out[j, bad] = np.nanmean(row)
    # Fill completely NaN polar rows from nearest valid latitude ring
    valid_rows = [j for j in range(ny) if np.isfinite(out[j]).all()]
    if not valid_rows:
        return np.zeros_like(out)
    first_v, last_v = valid_rows[0], valid_rows[-1]
    for j in range(0, first_v):
        out[j, :] = np.mean(out[first_v, :])
    for j in range(last_v + 1, ny):
        out[j, :] = np.mean(out[last_v, :])
    return out


def area_rebin_to_grid(src, y_src, x_src, th_dst, ph_dst, is_sinlat=True, periodic_x=True):
    """Flux-preserving bilinear/block remapping from synoptic map (y_src ascending South->North, x_src 0->2pi)
    onto target (th_dst N->S, ph_dst 0->2pi).

    If source resolution is much finer than destination, performs cell-averaged downsampling in (y, x)
    before interpolation to preserve magnetic flux and avoid aliasing.
    """
    a = fill_polar_nans(src)
    ny_s, nx_s = a.shape
    ny_d, nx_d = len(th_dst), len(ph_dst)

    # Box-average downsampling if integer factor >= 2 to conserve flux cleanly
    fy = max(1, ny_s // (2 * ny_d))
    fx = max(1, nx_s // (2 * nx_d))
    if fy > 1 or fx > 1:
        ny_trim = (ny_s // fy) * fy
        nx_trim = (nx_s // fx) * fx
        a = a[:ny_trim, :nx_trim].reshape(ny_trim // fy, fy, nx_trim // fx, fx).mean(axis=(1, 3))
        y_src = y_src[:ny_trim].reshape(ny_trim // fy, fy).mean(axis=1)
        x_src = x_src[:nx_trim].reshape(nx_trim // fx, fx).mean(axis=1)

    if periodic_x:
        # Pad x periodically for exact wraparound interpolation at phi=0/2pi
        x_pad = np.concatenate([[x_src[-1] - 2.0 * np.pi], x_src, [x_src[0] + 2.0 * np.pi]])
        a_pad = np.concatenate([a[:, -1:], a, a[:, :1]], axis=1)
    else:
        x_pad, a_pad = x_src, a

    lat_dst = 0.5 * np.pi - th_dst  # +pi/2 (N) to -pi/2 (S)
    y_q = np.sin(lat_dst) if is_sinlat else lat_dst
    y_q = np.clip(y_q, y_src[0], y_src[-1])
    Y, X = np.meshgrid(y_q, ph_dst, indexing="ij")
    itp = RegularGridInterpolator((y_src, x_pad), a_pad, method="linear", bounds_error=False, fill_value=None)
    return itp(np.stack([Y, X], axis=-1))


def load_mas_br_r0(path, th_dst, ph_dst):
    """Load PSI MAS br_r0.hdf (Gauss) onto target (th_dst, ph_dst) grid."""
    arr, sc = read_hdf4_sds(path)  # shape (nphi, ntheta), sc[0]=phi, sc[1]=theta
    TH, PH = np.meshgrid(th_dst, ph_dst, indexing="ij")
    itp = RegularGridInterpolator((sc[0], sc[1]), arr, method="linear", bounds_error=False, fill_value=None)
    return itp(np.stack([PH, TH], axis=-1))


def load_hmi_synoptic(path, th_dst, ph_dst):
    """Load JSOC HMI synoptic FITS (hmi.Synoptic_Mr_720s or hmi.B_synoptic_Br_small) onto (th_dst, ph_dst).
    Both use CEA sin(lat) from -1 (S) to +1 (N) and Carrington longitude 0 to 360 deg.
    """
    arr, meta = read_fits_primary(path)
    ny, nx = arr.shape
    y_src = np.linspace(-1.0 + 1.0 / ny, 1.0 - 1.0 / ny, ny)
    x_src = np.linspace(np.pi / nx, 2.0 * np.pi - np.pi / nx, nx)
    return area_rebin_to_grid(arr, y_src, x_src, th_dst, ph_dst, is_sinlat=True), meta


def load_adapt_gong(path, th_dst, ph_dst):
    """Load ADAPT-GONG 12-realization synoptic map onto (th_dst, ph_dst).
    Returns (maps_12, fluxscal, meta) where maps_12 has shape (12, N_theta, N_phi) in raw file Gauss.
    """
    arr, meta = read_fits_primary(path, gz=True)  # (12, 180, 360)
    arr = np.where(arr < -9000.0, np.nan, arr)
    nreal, ny, nx = arr.shape
    y_src = np.linspace(-0.5 * np.pi + 0.5 * np.pi / ny, 0.5 * np.pi - 0.5 * np.pi / ny, ny)
    x_src = np.linspace(np.pi / nx, 2.0 * np.pi - np.pi / nx, nx)
    out = np.zeros((nreal, len(th_dst), len(ph_dst)), dtype=np.float64)
    for k in range(nreal):
        out[k] = area_rebin_to_grid(arr[k], y_src, x_src, th_dst, ph_dst, is_sinlat=False)
    fluxscal = float(meta.get("FLUXSCAL", 1.8))
    return out, fluxscal, meta


def load_aia193_synoptic(path, th_dst, ph_dst):
    """Load SDO/AIA 193 A synoptic FITS (uniform latitude -90..+90, Carrington lon 0..360) onto (th_dst, ph_dst)."""
    arr, meta = read_fits_primary(path)
    arr = np.where((~np.isfinite(arr)) | (arr <= 0.0), np.nan, arr)
    ny, nx = arr.shape
    y_src = np.linspace(-0.5 * np.pi + 0.5 * np.pi / ny, 0.5 * np.pi - 0.5 * np.pi / ny, ny)
    x_src = np.linspace(np.pi / nx, 2.0 * np.pi - np.pi / nx, nx)
    return area_rebin_to_grid(arr, y_src, x_src, th_dst, ph_dst, is_sinlat=False), meta


def balance_monopole(br, weights, method="additive"):
    """Enforce exact zero net radial flux int B_r dOmega = 0.
    Returns (br_balanced, raw_monopole_ratio) where raw_monopole_ratio = |int B_r dOmega| / int |B_r| dOmega.
    """
    net = np.sum(br * weights)
    uns = np.sum(np.abs(br) * weights)
    ratio = abs(net) / (uns + 1e-30)
    if method == "additive":
        br_bal = br - net / np.sum(weights)
    elif method == "multiplicative":
        pos = np.sum(np.where(br > 0, br, 0.0) * weights)
        neg = np.sum(np.where(br < 0, -br, 0.0) * weights)
        avg = 0.5 * (pos + neg)
        br_bal = np.where(br > 0, br * (avg / (pos + 1e-30)), br * (avg / (neg + 1e-30)))
    else:
        raise ValueError(f"Unknown balance method {method}")
    return br_bal, ratio


def parse_richardson_cane_icmes(icme_path, ref_epoch=datetime(2014, 1, 1, 0, 0, 0)):
    """Parse Richardson & Cane Near-Earth ICME catalog HTML (icmetable2.htm).

    Returns list of dicts with times in continuous days relative to ref_epoch:
      - t_dist: disturbance / shock arrival time (start of CME sheath, col (a))
      - t_start, t_end: ICME Plasma/Field Start and End (magnetic flux-rope / ejecta interval, col (b))
    """
    with open(icme_path, "r", encoding="utf-8", errors="replace") as f:
        html = f.read()

    def _parse_t(s):
        m = re.search(r"(\d{4}/\d{2}/\d{2})\s+(\d{2})(\d{2})", s)
        if not m:
            return None
        dt = datetime.strptime(f"{m.group(1)} {m.group(2)}:{m.group(3)}", "%Y/%m/%d %H:%M")
        return (dt - ref_epoch).total_seconds() / 86400.0

    icmes = []
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", html, re.S | re.I):
        cols = [
            re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", c)).strip()
            for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S | re.I)
        ]
        if len(cols) < 15:
            continue
        t_dist = _parse_t(cols[0])
        t_st = _parse_t(cols[1])
        t_en = _parse_t(cols[2])
        if t_st is None or t_en is None:
            continue
        icmes.append({
            "t_dist": t_dist if t_dist is not None else t_st,
            "t_start": t_st,
            "t_end": t_en,
            "dist_str": cols[0],
            "start_str": cols[1],
            "end_str": cols[2],
            "mc_flag": cols[14],
        })
    return icmes


def compute_omni_omf(omni_paths, cr_meta, transit_lag_days=4.0, icme_path=None, min_valid_hours=10):
    """Compute 1 AU in-situ heliospheric OMF (in 10^14 Wb) per Carrington rotation from OMNI2 hourly ASCII files.

    Uses 20-hour signed block averaging of Bx_GSE (Owens et al. 2017 foldback-removal proxy) with a 4-day
    Sun-to-1 AU transit lag. When icme_path (Richardson & Cane icmetable2.htm) is supplied, ICME magnetic
    flux-rope / ejecta intervals [ICME Plasma/Field Start, End] are masked as NaN prior to 20-hour block
    averaging (keeping CME sheaths as piled-up solar wind, following Heinemann et al. 2024) and blocks with
    at least min_valid_hours non-ICME hours are retained (equivalent to replacing removed ICME intervals with
    the rotation's ambient 20-hour mean). Both ICME-removed (primary) and unfiltered (including ICME) values,
    plus a sheath-also-removed sensitivity check, are returned.

    Methodological note: Unlike Heinemann et al. (2024), who use Frost et al. (2022) ACE/Wind 292 eV
    suprathermal electron-strahl pitch angles to exclude locally inverted flux, this routine uses the
    Owens et al. (2017) 20-hour signed block averaging proxy on OMNI2 Bx_GSE.
    """
    ref_epoch = datetime(2014, 1, 1, 0, 0, 0)
    rows = []
    for p in omni_paths:
        with open(p, "r") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 15:
                    continue
                yr = int(parts[0])
                doy = int(parts[1])
                hr = int(parts[2])
                bx = float(parts[12])
                if bx > 900.0:
                    bx = np.nan
                # Continuous day count relative to 2014-01-01 00:00
                t_day = (yr - 2014) * 365.0 + (doy - 1) + hr / 24.0
                rows.append((t_day, bx))
    arr = np.array(rows, dtype=np.float64)
    t_hr = arr[:, 0]
    bx_hr = arr[:, 1]

    in_ejecta = np.zeros(len(t_hr), dtype=bool)
    in_sheath = np.zeros(len(t_hr), dtype=bool)
    icme_removed = False
    if icme_path is not None:
        icmes = parse_richardson_cane_icmes(icme_path, ref_epoch=ref_epoch)
        for ev in icmes:
            if ev["t_end"] < t_hr[0] - 5.0 or ev["t_dist"] > t_hr[-1] + 5.0:
                continue
            in_ejecta |= (t_hr >= ev["t_start"]) & (t_hr <= ev["t_end"])
            in_sheath |= (t_hr >= ev["t_dist"]) & (t_hr < ev["t_start"])
        icme_removed = True
    in_full_icme = in_ejecta | in_sheath

    n_blk = len(bx_hr) // 20
    t_20h = np.mean(t_hr[: n_blk * 20].reshape(n_blk, 20), axis=1)

    def _block20(bx_masked, min_h):
        b = bx_masked[: n_blk * 20].reshape(n_blk, 20)
        valid = np.isfinite(b)
        cnt = np.sum(valid, axis=1)
        s = np.sum(np.where(valid, b, 0.0), axis=1)
        return np.where(cnt >= min_h, s / np.maximum(cnt, 1), np.nan)

    bx_20h_all = _block20(bx_hr, 1)
    bx_20h_no_ej = _block20(np.where(in_ejecta, np.nan, bx_hr), min_valid_hours) if icme_removed else bx_20h_all
    bx_20h_no_full = _block20(np.where(in_full_icme, np.nan, bx_hr), min_valid_hours) if icme_removed else bx_20h_all

    # 4 * pi * (1 AU)^2 * 1 nT in 10^14 Wb
    wb14_per_nT = 4.0 * np.pi * (AU_M ** 2) * 1e-9 / 1e14

    out = {}
    for cr_str, info in cr_meta.items():
        cr = int(cr_str)
        d0 = datetime.strptime(info["t_start"][:19], "%Y.%m.%d_%H:%M:%S")
        d1 = datetime.strptime(info["t_stop"][:19], "%Y.%m.%d_%H:%M:%S")
        s0 = (d0 - ref_epoch).total_seconds() / 86400.0 + transit_lag_days
        s1 = (d1 - ref_epoch).total_seconds() / 86400.0 + transit_lag_days

        m_all = (t_20h >= s0) & (t_20h <= s1) & np.isfinite(bx_20h_all)
        m_no_ej = (t_20h >= s0) & (t_20h <= s1) & np.isfinite(bx_20h_no_ej)
        m_no_full = (t_20h >= s0) & (t_20h <= s1) & np.isfinite(bx_20h_no_full)
        m1 = (t_hr >= s0) & (t_hr <= s1)
        m1_valid = m1 & np.isfinite(bx_hr)

        vals_all = np.abs(bx_20h_all[m_all]) * wb14_per_nT
        vals_no_ej = np.abs(bx_20h_no_ej[m_no_ej]) * wb14_per_nT
        vals_no_full = np.abs(bx_20h_no_full[m_no_full]) * wb14_per_nT

        out[cr] = {
            "omf_20h_1e14Wb": float(np.mean(vals_no_ej)) if len(vals_no_ej) else np.nan,
            "omf_20h_se_1e14Wb": float(np.std(vals_no_ej, ddof=1) / np.sqrt(len(vals_no_ej))) if len(vals_no_ej) > 1 else np.nan,
            "n_20h_blocks": int(len(vals_no_ej)),
            "omf_20h_with_icme_1e14Wb": float(np.mean(vals_all)) if len(vals_all) else np.nan,
            "omf_20h_with_icme_se_1e14Wb": float(np.std(vals_all, ddof=1) / np.sqrt(len(vals_all))) if len(vals_all) > 1 else np.nan,
            "n_20h_blocks_with_icme": int(len(vals_all)),
            "omf_20h_no_icme_sheath_1e14Wb": float(np.mean(vals_no_full)) if len(vals_no_full) else np.nan,
            "omf_1h_1e14Wb": float(np.mean(np.abs(bx_hr[m1_valid])) * wb14_per_nT) if np.any(m1_valid) else np.nan,
            "icme_ejecta_hour_frac": float(np.mean(in_ejecta[m1])) if np.any(m1) else 0.0,
            "icme_sheath_hour_frac": float(np.mean(in_sheath[m1])) if np.any(m1) else 0.0,
            "icme_removed": icme_removed,
        }
    return out


def compute_omni_sensitivity(omni_paths, cr_meta, rc_icme_path, helio4cast_csv_path=None):
    """Cross-check 1 AU OMNI2 OMF sensitivity across:
    (1) ICME catalog: Richardson & Cane (2010) vs independent HELIO4CAST ICMECAT v23 (Wind MO / full ICME),
    (2) Sun-to-1 AU transit lag: fixed 4.0 days vs per-CR dynamic 1 AU / <V_sw>,
    (3) Foldback-filtering averaging window: 1h, 6h, 12h, 20h, 24h, 36h.
    """
    ref_epoch = datetime(2014, 1, 1, 0, 0, 0)
    rows = []
    for p in omni_paths:
        with open(p, "r") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 26:
                    continue
                yr, doy, hr = int(parts[0]), int(parts[1]), int(parts[2])
                bx = float(parts[12])
                vsw = float(parts[24])
                if bx > 900.0:
                    bx = np.nan
                if vsw > 9000.0:
                    vsw = np.nan
                t_day = (yr - 2014) * 365.0 + (doy - 1) + hr / 24.0
                rows.append((t_day, bx, vsw))
    arr = np.array(rows, dtype=np.float64)
    t_hr, bx_hr, vsw_hr = arr[:, 0], arr[:, 1], arr[:, 2]
    wb14_per_nT = 4.0 * np.pi * (AU_M ** 2) * 1e-9 / 1e14

    in_rc = np.zeros(len(t_hr), dtype=bool)
    for ev in parse_richardson_cane_icmes(rc_icme_path, ref_epoch=ref_epoch):
        if ev["t_end"] < t_hr[0] - 5.0 or ev["t_dist"] > t_hr[-1] + 5.0:
            continue
        in_rc |= (t_hr >= ev["t_start"]) & (t_hr <= ev["t_end"])

    in_h4_mo = np.zeros(len(t_hr), dtype=bool)
    in_h4_full = np.zeros(len(t_hr), dtype=bool)
    has_h4 = False
    if helio4cast_csv_path is not None:
        with open(helio4cast_csv_path, "r", encoding="utf-8", errors="replace") as f:
            for row in csv.DictReader(f):
                if row.get("sc_insitu") != "Wind":
                    continue
                s_ic, s_mo, e_mo = row.get("icme_start_time", ""), row.get("mo_start_time", ""), row.get("mo_end_time", "")
                if not (s_mo.startswith("2014-") or s_mo.startswith("2015-01")):
                    continue
                t_ic = (datetime.strptime(s_ic[:16], "%Y-%m-%dT%H:%M") - ref_epoch).total_seconds() / 86400.0
                t_s = (datetime.strptime(s_mo[:16], "%Y-%m-%dT%H:%M") - ref_epoch).total_seconds() / 86400.0
                t_e = (datetime.strptime(e_mo[:16], "%Y-%m-%dT%H:%M") - ref_epoch).total_seconds() / 86400.0
                in_h4_mo |= (t_hr >= t_s) & (t_hr <= t_e)
                in_h4_full |= (t_hr >= t_ic) & (t_hr <= t_e)
        has_h4 = True

    def _eval(mask_hr, block_h=20, min_frac=0.5, dynamic_lag=False):
        nb = len(bx_hr) // block_h
        t_b = np.mean(t_hr[: nb * block_h].reshape(nb, block_h), axis=1)
        b_m = np.where(mask_hr, np.nan, bx_hr)[: nb * block_h].reshape(nb, block_h)
        valid = np.isfinite(b_m)
        cnt = np.sum(valid, axis=1)
        s = np.sum(np.where(valid, b_m, 0.0), axis=1)
        min_h = max(1, int(np.ceil(block_h * min_frac)))
        b_avg = np.where(cnt >= min_h, s / np.maximum(cnt, 1), np.nan)
        by_cr = {}
        for cr in sorted(int(k) for k in cr_meta.keys()):
            info = cr_meta[str(cr)]
            d0 = datetime.strptime(info["t_start"][:19], "%Y.%m.%d_%H:%M:%S")
            d1 = datetime.strptime(info["t_stop"][:19], "%Y.%m.%d_%H:%M:%S")
            s0_raw = (d0 - ref_epoch).total_seconds() / 86400.0
            s1_raw = (d1 - ref_epoch).total_seconds() / 86400.0
            if dynamic_lag:
                m_v = (t_hr >= s0_raw + 3.0) & (t_hr <= s1_raw + 5.0) & np.isfinite(vsw_hr)
                v_mean = float(np.nanmean(vsw_hr[m_v]))
                lag = (AU_M / (v_mean * 1000.0)) / 86400.0
            else:
                lag = 4.0
            m = (t_b >= s0_raw + lag) & (t_b <= s1_raw + lag) & np.isfinite(b_avg)
            by_cr[str(cr)] = float(np.mean(np.abs(b_avg[m]) * wb14_per_nT))
        vals = list(by_cr.values())
        return {"mean_1e14Wb": float(np.mean(vals)), "by_cr": by_cr}

    out = {
        "unfiltered_20h_4d": _eval(np.zeros_like(in_rc), 20, 0.01, False),
        "rc_no_ejecta_20h_4d": _eval(in_rc, 20, 0.5, False),
        "rc_no_ejecta_20h_dyn_vsw": _eval(in_rc, 20, 0.5, True),
        "rc_window_sweep": {
            f"{h}h": _eval(in_rc, h, 0.5, False) for h in [1, 6, 12, 20, 24, 36]
        },
    }
    if has_h4:
        out["helio4cast_wind_mo_20h_4d"] = _eval(in_h4_mo, 20, 0.5, False)
        out["helio4cast_wind_full_20h_4d"] = _eval(in_h4_full, 20, 0.5, False)
    return out
