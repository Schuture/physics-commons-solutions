"""Pure-Python I/O and coordinate remapping for 2014 solar synoptic FITS, PSI MAS/CHD HDF4, and OMNI2 data.

Standardized spherical coordinate convention used throughout this codebase:
- Colatitude theta in [0, pi], with theta=0 at North Pole (+90 deg lat) and theta=pi at South Pole (-90 deg lat).
- Carrington longitude phi in [0, 2*pi), increasing eastward in Carrington longitude (0 to 360 deg).
- All 2D arrays on the standard analysis grid have shape (N_theta, N_phi) with axis 0 = theta (N->S), axis 1 = phi (0->2*pi).
"""

import gzip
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


def compute_omni_omf(omni_paths, cr_meta, transit_lag_days=4.0):
    """Compute 1 AU in-situ heliospheric OMF (in 10^14 Wb) per Carrington rotation from OMNI2 hourly ASCII files.

    Uses both 20-hour signed block averages (Owens et al. 2017 / Heinemann et al. 2024 Eq. 2, removing
    kinematic foldbacks/switchbacks) and raw 1-hour |Bx_GSE| for reference.
    """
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
    n_blk = len(bx_hr) // 20
    bx_20h = np.nanmean(bx_hr[: n_blk * 20].reshape(n_blk, 20), axis=1)
    t_20h = np.mean(t_hr[: n_blk * 20].reshape(n_blk, 20), axis=1)
    # 4 * pi * (1 AU)^2 * 1 nT in 10^14 Wb
    wb14_per_nT = 4.0 * np.pi * (AU_M ** 2) * 1e-9 / 1e14

    out = {}
    ref_epoch = datetime(2014, 1, 1, 0, 0, 0)
    for cr_str, info in cr_meta.items():
        cr = int(cr_str)
        d0 = datetime.strptime(info["t_start"][:19], "%Y.%m.%d_%H:%M:%S")
        d1 = datetime.strptime(info["t_stop"][:19], "%Y.%m.%d_%H:%M:%S")
        s0 = (d0 - ref_epoch).total_seconds() / 86400.0 + transit_lag_days
        s1 = (d1 - ref_epoch).total_seconds() / 86400.0 + transit_lag_days
        m20 = (t_20h >= s0) & (t_20h <= s1) & np.isfinite(bx_20h)
        m1 = (t_hr >= s0) & (t_hr <= s1) & np.isfinite(bx_hr)
        vals20 = np.abs(bx_20h[m20]) * wb14_per_nT
        out[cr] = {
            "omf_20h_1e14Wb": float(np.mean(vals20)) if len(vals20) else np.nan,
            "omf_20h_se_1e14Wb": float(np.std(vals20, ddof=1) / np.sqrt(len(vals20))) if len(vals20) > 1 else np.nan,
            "omf_1h_1e14Wb": float(np.mean(np.abs(bx_hr[m1])) * wb14_per_nT) if np.any(m1) else np.nan,
            "n_20h_blocks": int(len(vals20)),
        }
    return out
