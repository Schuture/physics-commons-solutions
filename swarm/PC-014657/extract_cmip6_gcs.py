#!/usr/bin/env python3
"""
Stream monthly CMIP6 gridded fields directly from Google Cloud Public CMIP6 Zarr
(gs://cmip6 -> https://storage.googleapis.com/cmip6/) using pure Blosc-LZ4 decoding
(no bulky raw downloads retained on disk) and compute:

1. Base-state cloud & warm-rain diagnostics from piControl (plus fallback to
   piClim-control/historical 1850-1900 where a single piControl var is missing)
   across 4 convergence averaging windows (10, 20, 30, 50 yr) and 5 domains:
   - Global (90S-90N)
   - Tropics (30S-30N)
   - NH Midlatitudes (30N-60N)
   - Southern Ocean (40S-70S)
   - Extratropics (30-70 deg both hemispheres)
   Includes explicit per-model CMIP6 `clwvi` ice-inclusion audit!

2. Regional & hemispheric piClim-aer minus piClim-control aerosol radiative
   forcing diagnostics (Delta SW CRE, Delta LW CRE, Delta SW clear-sky, Net ERF)
   across 14 RFMIP models on GCS, with 10/20/30-yr window convergence check.

3. Historical 1850-2014 global/NH/SH surface temperature (tas) & historical
   cloud radiative response (Delta SW_CRE, Delta LW_CRE) to reproduce and audit
   Wang et al. (2021)-style residual Delta R_c^aer on the exact same models.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
  <path> submission/PC-014657/extract_cmip6_gcs.py
"""
import os
import sys
import json
import time
import struct
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
import lz4.block

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)
CACHE_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".tmp", "clouds"))
CATALOG_PATH = os.path.join(CACHE_DIR, "cmip6_gcs.csv")

# ---------------------------------------------------------------------------
# Pure Blosc1-LZ4 / zlib / raw Zarr chunk decoder
# ---------------------------------------------------------------------------
import zlib

def decode_blosc(buf):
    ver, verlz, flags, typesize, nbytes, blocksize, cbytes = struct.unpack("<BBBBIII", buf[:16])
    memcpyed = bool(flags & 0x02)
    shuffle = bool(flags & 0x01)
    bitshuffle = bool(flags & 0x04)
    codec_bits = (flags >> 5) & 0x07
    if memcpyed:
        return buf[16:16 + nbytes]
    if bitshuffle:
        raise NotImplementedError("bitshuffle not expected in CMIP6 GCS stores")
    nblocks = (nbytes + blocksize - 1) // blocksize
    bstarts = struct.unpack(f"<{nblocks}i", buf[16:16 + 4 * nblocks])
    out = bytearray()

    def decomp(data, usize):
        if codec_bits in (1, 2):  # LZ4 / LZ4HC
            return lz4.block.decompress(data, uncompressed_size=usize)
        elif codec_bits == 4:     # ZLIB
            return zlib.decompress(data)
        else:
            raise NotImplementedError(f"Unsupported Blosc codec_bits={codec_bits}")

    for i, bs in enumerate(bstarts):
        blen = min(blocksize, nbytes - i * blocksize)
        b_end = bstarts[i + 1] if i + 1 < nblocks else cbytes
        pos = bs
        first_csize = struct.unpack("<i", buf[pos:pos + 4])[0]
        # Exact Blosc1 split detection: if the first stream's csize fills the entire
        # block [bs, b_end), the block is unsplit; otherwise it is split into typesize streams.
        is_unsplit = (pos + 4 + first_csize == b_end) and (0 <= first_csize <= blen)
        is_split = (not is_unsplit) and shuffle and (typesize > 1) and (blen % typesize == 0)
        if is_split:
            neblock = blen // typesize
            streams = []
            for _ in range(typesize):
                csize = struct.unpack("<i", buf[pos:pos + 4])[0]
                pos += 4
                if csize == neblock:
                    streams.append(buf[pos:pos + csize])
                elif csize == 0:
                    streams.append(b"\x00" * neblock)
                else:
                    streams.append(decomp(buf[pos:pos + csize], neblock))
                pos += csize
            out.extend(np.vstack([np.frombuffer(st, dtype=np.uint8) for st in streams]).T.tobytes())
        else:
            csize = first_csize
            pos += 4
            if csize == blen:
                rawb = buf[pos:pos + csize]
            elif csize == 0:
                rawb = b"\x00" * blen
            else:
                rawb = decomp(buf[pos:pos + csize], blen)
            if shuffle and typesize > 1:
                rem = blen % typesize
                rawb = np.frombuffer(rawb[:blen - rem], dtype=np.uint8).reshape(typesize, -1).T.tobytes() + rawb[blen - rem:]
            out.extend(rawb)
    return bytes(out)


def fetch_bytes(url, retries=3, timeout=30):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PC-014657-research/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.0 * (attempt + 1))


def decode_chunk(buf, zarr_meta):
    comp = zarr_meta.get("compressor")
    if comp is None:
        return buf
    cid = comp.get("id", "")
    if cid == "blosc":
        return decode_blosc(buf)
    elif cid == "zlib":
        return zlib.decompress(buf)
    else:
        raise NotImplementedError(f"Unsupported Zarr compressor {comp}")


def gs_to_https(zstore):
    return zstore.replace("gs://", "https://storage.googleapis.com/").rstrip("/")


def read_zarr_1d(base_url, meta, varname):
    zarr = meta[f"{varname}/.zarray"]
    shape = tuple(zarr["shape"])
    chunks = tuple(zarr["chunks"])
    dtype = np.dtype(zarr["dtype"])
    nchunks = (shape[0] + chunks[0] - 1) // chunks[0]
    parts = []
    for c in range(nchunks):
        buf = fetch_bytes(f"{base_url}/{varname}/{c}")
        raw = decode_chunk(buf, zarr)
        arr = np.frombuffer(raw, dtype=dtype)
        need = min(chunks[0], shape[0] - c * chunks[0])
        parts.append(arr[:need])
    return np.concatenate(parts)


def read_zarr_monthly_3d(base_url, varname, max_months=600, from_end=False, month_ranges=None):
    """
    Read selected months of a monthly (time, lat, lon) CMIP6 variable from GCS Zarr.
    If month_ranges=[(t0, t1), ...] is provided, fetches ONLY the chunks intersecting
    those ranges and returns (lat, dict_of_range_means, nt_total, attrs_dict) to avoid
    downloading unused intermediate decades.
    Otherwise returns (lat, data[T, nlat, nlon], attrs_dict).
    """
    meta = json.loads(fetch_bytes(f"{base_url}/.zmetadata"))["metadata"]
    zarr = meta[f"{varname}/.zarray"]
    attrs = meta.get(f"{varname}/.zattrs", {})
    shape = tuple(zarr["shape"])
    chunks = tuple(zarr["chunks"])
    dtype = np.dtype(zarr["dtype"])
    fill = zarr.get("fill_value", None)
    if len(shape) != 3:
        raise ValueError(f"Expected 3D array, got {shape}")

    lat_name = "lat" if "lat/.zarray" in meta else "latitude"
    lat = read_zarr_1d(base_url, meta, lat_name).astype(np.float64)

    nt_total, nlat, nlon = shape
    ct, clat, clon = chunks
    n_lat_c = (nlat + clat - 1) // clat
    n_lon_c = (nlon + clon - 1) // clon

    def fetch_tchunk(tc):
        t_chunk_len = min(ct, nt_total - tc * ct)
        block = np.empty((t_chunk_len, nlat, nlon), dtype=np.float32)
        for lc in range(n_lat_c):
            l0 = lc * clat
            l1 = min(nlat, l0 + clat)
            for oc in range(n_lon_c):
                o0 = oc * clon
                o1 = min(nlon, o0 + clon)
                buf = fetch_bytes(f"{base_url}/{varname}/{tc}.{lc}.{oc}")
                raw = decode_chunk(buf, zarr)
                arr = np.frombuffer(raw, dtype=dtype).reshape((ct, clat, clon))
                block[:, l0:l1, o0:o1] = arr[:t_chunk_len, :l1 - l0, :o1 - o0].astype(np.float32)
        if fill is not None and isinstance(fill, (int, float)) and not np.isnan(fill) and abs(fill) > 1e10:
            block[np.abs(block) >= 1e19] = np.nan
        return block

    if month_ranges is not None:
        # Determine minimal set of time chunks needed
        needed_chunks = set()
        for t0, t1 in month_ranges:
            t1c = min(t1, nt_total)
            if t0 >= t1c:
                continue
            for tc in range(t0 // ct, (t1c - 1) // ct + 1):
                needed_chunks.add(tc)
        chunk_cache = {tc: fetch_tchunk(tc) for tc in sorted(needed_chunks)}
        out_means = {}
        for t0, t1 in month_ranges:
            t1c = min(t1, nt_total)
            if t0 >= t1c:
                out_means[(t0, t1)] = None
                continue
            acc = np.zeros((nlat, nlon), dtype=np.float64)
            cnt = np.zeros((nlat, nlon), dtype=np.int32)
            for tc in range(t0 // ct, (t1c - 1) // ct + 1):
                blk = chunk_cache[tc]
                lo = max(0, t0 - tc * ct)
                hi = min(blk.shape[0], t1c - tc * ct)
                sub = blk[lo:hi]
                fin = np.isfinite(sub)
                acc += np.where(fin, sub, 0.0).sum(axis=0)
                cnt += fin.sum(axis=0)
            out_means[(t0, t1)] = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)
        return lat, out_means, nt_total, attrs

    if from_end:
        t_start_want = max(0, nt_total - max_months)
        t_end_want = nt_total
    else:
        t_start_want = 0
        t_end_want = min(nt_total, max_months)

    c0 = t_start_want // ct
    c1 = (t_end_want - 1) // ct
    t_blocks = [fetch_tchunk(tc) for tc in range(c0, c1 + 1)]
    data = np.concatenate(t_blocks, axis=0)
    offset = t_start_want - c0 * ct
    data = data[offset:offset + (t_end_want - t_start_want)]
    return lat, data, attrs


def domain_means(field_2d, lat):
    """Area-weighted means over Global, NH, SH, Tropics, NH Midlat, Southern Ocean, Extratropics."""
    w_lat = np.cos(np.deg2rad(lat))
    w_lat = np.maximum(w_lat, 0.0)
    # Zonal mean first (handling NaNs safely)
    zmean = np.nanmean(field_2d, axis=1)
    valid = np.isfinite(zmean)
    domains = {
        "glb":   np.ones_like(lat, dtype=bool),
        "nh":    lat >= 0.0,
        "sh":    lat < 0.0,
        "trop":  np.abs(lat) <= 30.0,
        "nhmid": (lat >= 30.0) & (lat <= 60.0),
        "so":    (lat >= -70.0) & (lat <= -40.0),
        "ext":   (np.abs(lat) >= 30.0) & (np.abs(lat) <= 70.0),
    }
    out = {}
    for name, mask in domains.items():
        m = mask & valid
        if m.sum() == 0 or w_lat[m].sum() == 0:
            out[name] = np.nan
        else:
            out[name] = float(np.average(zmean[m], weights=w_lat[m]))
    return out


def pick_store(df_cat, source_id, experiment_id, variable_id, pref_member=None):
    sub = df_cat[
        (df_cat["source_id"] == source_id)
        & (df_cat["experiment_id"] == experiment_id)
        & (df_cat["table_id"] == "Amon")
        & (df_cat["variable_id"] == variable_id)
    ]
    if len(sub) == 0:
        return None
    if pref_member is not None:
        s2 = sub[sub["member_id"] == pref_member]
        if len(s2) > 0:
            sub = s2
    # Prefer r1i1p1f1 / r1i1p1f2 / r1i1p1f3, and gn over gr, latest version
    sub = sub.copy()
    sub["m_rank"] = sub["member_id"].apply(
        lambda x: 0 if x == "r1i1p1f1" else (1 if x.startswith("r1i1p1") else (2 if x.startswith("r1i1") else 3))
    )
    sub["g_rank"] = sub["grid_label"].apply(lambda x: 0 if x == "gn" else 1)
    sub = sub.sort_values(["m_rank", "member_id", "g_rank", "version"], ascending=[True, True, True, False])
    return sub.iloc[0]


# ---------------------------------------------------------------------------
# Task 1: Base-state cloud & warm-rain diagnostics (piControl + fallback)
# ---------------------------------------------------------------------------
def process_basestate_model(model, df_cat, pref_member=None, max_months=360):
    vars_core = ["clwvi", "clivi", "pr", "prc", "clt", "rsut", "rsutcs", "rlut", "rlutcs"]
    row = {"model": model, "member_pref": pref_member or "auto"}
    win_list = [10, 20, 30, 50] if max_months >= 600 else [10, 20, 30]
    fields_by_win = {w: {} for w in [10, 20, 30, 50]}
    lat_ref = None
    src_exp = {}

    for v in vars_core:
        # Primary: piControl; fallback: piClim-control, then historical (first 30-50 yr = 1850-1900)
        rec = pick_store(df_cat, model, "piControl", v, pref_member=pref_member)
        used_exp = "piControl"
        if rec is None:
            rec = pick_store(df_cat, model, "piClim-control", v, pref_member=pref_member)
            used_exp = "piClim-control"
        if rec is None:
            rec = pick_store(df_cat, model, "historical", v, pref_member=pref_member)
            used_exp = "historical_1850_1900"
        if rec is None:
            continue
        src_exp[v] = used_exp
        url = gs_to_https(rec["zstore"])
        try:
            lat, arr, attrs = read_zarr_monthly_3d(url, v, max_months=max_months, from_end=False)
        except Exception as e:
            row[f"err_{v}"] = str(e)[:80]
            continue

        if lat_ref is None:
            lat_ref = lat
        nt = arr.shape[0]
        row[f"nmonths_{v}"] = nt
        row[f"exp_{v}"] = used_exp
        if v == "clwvi":
            row["clwvi_long_name"] = str(attrs.get("long_name", ""))[:80]
            row["clwvi_comment"] = str(attrs.get("comment", ""))[:120]
            row["clwvi_member"] = rec["member_id"]
        elif v == "clivi":
            row["clivi_long_name"] = str(attrs.get("long_name", ""))[:80]

        for w_yr in win_list:
            nm = min(nt, w_yr * 12)
            nm = (nm // 12) * 12
            if nm == 0:
                continue
            fields_by_win[w_yr][v] = np.nanmean(arr[:nm], axis=0)

    if lat_ref is None:
        return row

    # ---- Explicit CMIP6 clwvi ice-inclusion audit (using 30-yr window, fallback to largest) ----
    w_audit = 30 if ("clwvi" in fields_by_win[30] and "clivi" in fields_by_win[30]) else 10
    f_aud = fields_by_win[w_audit]
    if "clwvi" in f_aud and "clivi" in f_aud:
        clw = f_aud["clwvi"]
        cli = f_aud["clivi"]
        if clw.shape == cli.shape:
            diff = clw - cli
            valid = np.isfinite(clw) & np.isfinite(cli) & ((clw + cli) > 1e-6)
            frac_lt = float(np.mean(diff[valid] < -1e-6)) if valid.sum() > 0 else np.nan
            # Also check high-latitude (|lat| > 60) where ice dominates over liquid!
            hl = np.abs(lat_ref) >= 60.0
            frac_lt_hl = float(np.mean((diff[hl, :] < -1e-6))) if hl.sum() > 0 else np.nan
            g_clw = domain_means(clw, lat_ref)["glb"] * 1000.0
            g_cli = domain_means(cli, lat_ref)["glb"] * 1000.0
            # Classification rule:
            # If clwvi truly includes ice (LWP + IWP), then clwvi >= clivi almost everywhere
            # (frac_lt < 0.05 and frac_lt_hl < 0.10). If clwvi is liquid-only (famous CMIP6 erratum
            # in CESM2, NorESM2, GISS, E3SM, etc.), clwvi < clivi frequently, especially at high
            # latitudes and over tropical convective ice anvils (frac_lt > 0.10 or frac_lt_hl > 0.25).
            is_liq_only = bool((frac_lt > 0.08) or (frac_lt_hl > 0.20) or ("liquid" in row.get("clwvi_long_name", "").lower() and "ice" not in row.get("clwvi_long_name", "").lower()))
            row["clwvi_lt_clivi_frac"] = round(frac_lt, 4)
            row["clwvi_lt_clivi_hl_frac"] = round(frac_lt_hl, 4)
            row["clwvi_is_liquid_only"] = is_liq_only
            row["clwvi_raw_glb_gm2"] = round(g_clw, 3)
            row["clivi_glb_gm2"] = round(g_cli, 3)
        else:
            row["clwvi_is_liquid_only"] = np.nan
    else:
        row["clwvi_is_liquid_only"] = np.nan

    # ---- Compute all base-state cloud & warm-rain metrics across windows 10, 20, 30, 50 yr ----
    for w_yr in [10, 20, 30, 50]:
        F = fields_by_win[w_yr]
        suf = f"_{w_yr}y"
        is_liq_only = row.get("clwvi_is_liquid_only", False)

        # LWP (g/m^2) and IWP (g/m^2)
        lwp_2d = None
        iwp_2d = F["clivi"] * 1000.0 if "clivi" in F else None
        if "clwvi" in F:
            if is_liq_only is True or "clivi" not in F:
                lwp_2d = np.maximum(F["clwvi"] * 1000.0, 0.0)
            else:
                if F["clwvi"].shape == F["clivi"].shape:
                    lwp_2d = np.maximum((F["clwvi"] - F["clivi"]) * 1000.0, 0.0)
                else:
                    lwp_2d = np.maximum(F["clwvi"] * 1000.0, 0.0)

        # Precipitation (mm/day = kg/m2/s * 86400; also keep kg/m2/s for residence time)
        pr_2d = F.get("pr")
        prc_2d = F.get("prc")
        prl_2d = None
        if pr_2d is not None and prc_2d is not None and pr_2d.shape == prc_2d.shape:
            prl_2d = np.maximum(pr_2d - prc_2d, 0.0)

        # Radiative CRE (W/m^2): SWCRE = rsutcs - rsut (<0), LWCRE = rlutcs - rlut (>0)
        swcre_2d = None
        if "rsut" in F and "rsutcs" in F and F["rsut"].shape == F["rsutcs"].shape:
            swcre_2d = F["rsutcs"] - F["rsut"]
        lwcre_2d = None
        if "rlut" in F and "rlutcs" in F and F["rlut"].shape == F["rlutcs"].shape:
            lwcre_2d = F["rlutcs"] - F["rlut"]

        # Store global means for ALL 4 windows (convergence table!), and all 5 domains for 30y (primary)
        doms_to_save = ["glb", "trop", "nhmid", "so", "ext", "nh", "sh"] if w_yr == 30 else ["glb"]

        def save_dm(prefix, field):
            if field is None:
                return None
            dm = domain_means(field, lat_ref)
            for d in doms_to_save:
                key = f"{prefix}_{d}" if w_yr == 30 else f"{prefix}_{d}{suf}"
                row[key] = dm[d]
            return dm

        dm_lwp = save_dm("LWP", lwp_2d)
        dm_iwp = save_dm("IWP", iwp_2d)
        dm_pr  = save_dm("pr_mmday", pr_2d * 86400.0 if pr_2d is not None else None)
        dm_prc = save_dm("prc_mmday", prc_2d * 86400.0 if prc_2d is not None else None)
        dm_prl = save_dm("prl_mmday", prl_2d * 86400.0 if prl_2d is not None else None)
        dm_sw  = save_dm("SWCRE", swcre_2d)
        dm_lw  = save_dm("LWCRE", lwcre_2d)
        dm_clt = save_dm("clt", F.get("clt"))

        # Derived warm-rain & phase metrics in each domain:
        # 1. Liquid condensate fraction f_liq = LWP / (LWP + IWP)
        # 2. Stratiform/warm-rain condensate residence time tau_LWP_prl = LWP [kg/m2] / pr_l [kg/m2/s] / 3600 [hours]
        # 3. Total-precip condensate residence time tau_LWP_pr = LWP [kg/m2] / pr [kg/m2/s] / 3600 [hours]
        # 4. Precipitation efficiency proxy PE_l = pr_l / LWP [h^-1] = 1 / tau_LWP_prl
        # 5. Convective rain fraction f_conv = prc / pr
        for d in doms_to_save:
            tag = f"_{d}" if w_yr == 30 else f"_{d}{suf}"
            if dm_lwp and dm_iwp and np.isfinite(dm_lwp[d]) and np.isfinite(dm_iwp[d]) and (dm_lwp[d] + dm_iwp[d]) > 0:
                row[f"fliq{tag}"] = dm_lwp[d] / (dm_lwp[d] + dm_iwp[d])
            if dm_lwp and dm_prl and np.isfinite(dm_lwp[d]) and np.isfinite(dm_prl[d]) and dm_prl[d] > 0:
                # LWP in g/m2 = 1e-3 kg/m2; prl_mmday in mm/day = kg/m2/day -> LWP[g/m2] / (prl[mm/day]*1000) * 24 h
                tau_h = (dm_lwp[d] / (dm_prl[d] * 1000.0)) * 24.0
                row[f"tau_LWP_prl_h{tag}"] = tau_h
                row[f"PE_prl_LWP_inv_h{tag}"] = 1.0 / tau_h if tau_h > 0 else np.nan
            if dm_lwp and dm_pr and np.isfinite(dm_lwp[d]) and np.isfinite(dm_pr[d]) and dm_pr[d] > 0:
                tau_tot_h = (dm_lwp[d] / (dm_pr[d] * 1000.0)) * 24.0
                row[f"tau_LWP_pr_h{tag}"] = tau_tot_h
                row[f"PE_pr_LWP_inv_h{tag}"] = 1.0 / tau_tot_h if tau_tot_h > 0 else np.nan
            if dm_prc and dm_pr and np.isfinite(dm_prc[d]) and np.isfinite(dm_pr[d]) and dm_pr[d] > 0:
                row[f"fconv{tag}"] = dm_prc[d] / dm_pr[d]
            if dm_sw and dm_lw and np.isfinite(dm_sw[d]) and np.isfinite(dm_lw[d]):
                row[f"NetCRE{tag}"] = dm_sw[d] + dm_lw[d]

    return row


# ---------------------------------------------------------------------------
# Task 2: Regional piClim-aer minus piClim-control forcing (14 models on GCS)
# ---------------------------------------------------------------------------
def process_piclim_aer_model(model, df_cat):
    vars_rad = ["rsdt", "rsut", "rsutcs", "rlut", "rlutcs"]
    row = {"model": model}
    aer_f = {w: {} for w in [10, 20, 30]}
    ctl_f = {w: {} for w in [10, 20, 30]}
    lat_ref = None

    # Find matching member_id between piClim-aer and piClim-control if possible
    sub_a = df_cat[(df_cat["source_id"] == model) & (df_cat["experiment_id"] == "piClim-aer") & (df_cat["table_id"] == "Amon") & (df_cat["variable_id"] == "rsut")]
    sub_c = df_cat[(df_cat["source_id"] == model) & (df_cat["experiment_id"] == "piClim-control") & (df_cat["table_id"] == "Amon") & (df_cat["variable_id"] == "rsut")]
    common_m = sorted(set(sub_a["member_id"]).intersection(set(sub_c["member_id"])))
    pref_m = common_m[0] if common_m else None
    row["member"] = pref_m or (sub_a["member_id"].iloc[0] if len(sub_a) else "")

    for v in vars_rad:
        ra = pick_store(df_cat, model, "piClim-aer", v, pref_member=pref_m)
        rc = pick_store(df_cat, model, "piClim-control", v, pref_member=pref_m)
        if ra is None or rc is None:
            continue
        try:
            la, aa, _ = read_zarr_monthly_3d(gs_to_https(ra["zstore"]), v, max_months=360, from_end=False)
            lc, ac, _ = read_zarr_monthly_3d(gs_to_https(rc["zstore"]), v, max_months=360, from_end=False)
        except Exception as e:
            row[f"err_{v}"] = str(e)[:80]
            continue
        if lat_ref is None:
            lat_ref = la
        nt = min(aa.shape[0], ac.shape[0])
        row[f"nmonths_{v}"] = nt
        for w_yr in [10, 20, 30]:
            nm = (min(nt, w_yr * 12) // 12) * 12
            if nm == 0:
                continue
            aer_f[w_yr][v] = np.nanmean(aa[:nm], axis=0)
            ctl_f[w_yr][v] = np.nanmean(ac[:nm], axis=0)

    if lat_ref is None:
        return row

    for w_yr in [10, 20, 30]:
        A, C = aer_f[w_yr], ctl_f[w_yr]
        if not all(k in A and k in C for k in vars_rad):
            continue
        # Net TOA ERF = Delta(rsdt - rsut - rlut)
        dNet = (A["rsdt"] - A["rsut"] - A["rlut"]) - (C["rsdt"] - C["rsut"] - C["rlut"])
        dSW_all = (A["rsdt"] - A["rsut"]) - (C["rsdt"] - C["rsut"])
        dSW_clr = (A["rsdt"] - A["rsutcs"]) - (C["rsdt"] - C["rsutcs"])
        dSW_CRE = dSW_all - dSW_clr  # = (rsutcs - rsut)_aer - (rsutcs - rsut)_ctl
        dLW_all = -(A["rlut"] - C["rlut"])
        dLW_clr = -(A["rlutcs"] - C["rlutcs"])
        dLW_CRE = dLW_all - dLW_clr
        dNet_CRE = dSW_CRE + dLW_CRE

        doms = ["glb", "nh", "sh", "trop", "nhmid", "so", "ext"] if w_yr == 30 else ["glb"]
        suf = "" if w_yr == 30 else f"_{w_yr}y"
        for name, fld in [
            ("ERF_aer", dNet), ("dSW_all", dSW_all), ("dSW_clr", dSW_clr),
            ("dSW_CRE", dSW_CRE), ("dLW_CRE", dLW_CRE), ("dNet_CRE", dNet_CRE)
        ]:
            dm = domain_means(fld, lat_ref)
            for d in doms:
                row[f"{name}_{d}{suf}"] = dm[d]
    return row


# ---------------------------------------------------------------------------
# Task 3: Historical NH-SH asymmetry & Wang-2021-style cloud radiative response
# ---------------------------------------------------------------------------
def process_historical_wang_model(model, df_cat):
    """
    Compute 1850-2014 historical tas (glb, nh, sh -> NH-SH asymmetry) and
    historical cloud radiative effect anomaly (1950-2000 minus 1850-1900)
    directly from GCS CMIP6 historical runs using minimal-chunk range reads.
    """
    row = {"model": model}
    # Month ranges (0 = Jan 1850):
    # (0, 612) = 1850-1900; (360, 720) = 1880-1909; (1200, 1812) = 1950-2000;
    # (1440, 1812) = 1970-2000; (1680, 1980) = 1990-2014
    rec_t = pick_store(df_cat, model, "historical", "tas")
    if rec_t is not None:
        try:
            r_tas = [(0, 612), (360, 720), (1200, 1812), (1440, 1812), (1680, 1980)]
            lat, means_t, nt, _ = read_zarr_monthly_3d(gs_to_https(rec_t["zstore"]), "tas", month_ranges=r_tas)
            if nt >= 1900 and means_t[(1680, 1980)] is not None:
                dm0 = domain_means(means_t[(0, 612)], lat)
                dm80 = domain_means(means_t[(360, 720)], lat)
                dm50 = domain_means(means_t[(1200, 1812)], lat)
                dm70 = domain_means(means_t[(1440, 1812)], lat)
                dm90 = domain_means(means_t[(1680, 1980)], lat)
                row["dT_glb_1990_2014_m_1880_1909"] = dm90["glb"] - dm80["glb"]
                row["dT_glb_1950_2000_m_1850_1900"] = dm50["glb"] - dm0["glb"]
                row["dT_nh_1950_2000_m_1850_1900"]  = dm50["nh"] - dm0["nh"]
                row["dT_sh_1950_2000_m_1850_1900"]  = dm50["sh"] - dm0["sh"]
                row["dT_NHmSH_1950_2000"] = (dm50["nh"] - dm0["nh"]) - (dm50["sh"] - dm0["sh"])
                row["dT_NHmSH_1970_2000"] = (dm70["nh"] - dm0["nh"]) - (dm70["sh"] - dm0["sh"])
                row["hist_member"] = rec_t["member_id"]
        except Exception as e:
            row["err_tas"] = str(e)[:80]

    # Historical CRE change (1950-2000 minus 1850-1900) using only 2 ranges
    pref_m = row.get("hist_member")
    cre_vars = {}
    lat_c = None
    for v in ["rsut", "rsutcs", "rlut", "rlutcs"]:
        rec = pick_store(df_cat, model, "historical", v, pref_member=pref_m)
        if rec is None:
            continue
        try:
            lat_v, means_v, nt, _ = read_zarr_monthly_3d(gs_to_https(rec["zstore"]), v, month_ranges=[(0, 612), (1200, 1812)])
            if nt >= 1812 and means_v[(1200, 1812)] is not None:
                if lat_c is None:
                    lat_c = lat_v
                cre_vars[v] = means_v[(1200, 1812)] - means_v[(0, 612)]
        except Exception as e:
            row[f"err_{v}"] = str(e)[:80]

    if all(k in cre_vars for k in ["rsut", "rsutcs", "rlut", "rlutcs"]) and lat_c is not None:
        dSW_CRE = cre_vars["rsutcs"] - cre_vars["rsut"]
        dLW_CRE = cre_vars["rlutcs"] - cre_vars["rlut"]
        dNet_CRE = dSW_CRE + dLW_CRE
        for nm, fld in [("hist_dSWCRE_50_00", dSW_CRE), ("hist_dLWCRE_50_00", dLW_CRE), ("hist_dNetCRE_50_00", dNet_CRE)]:
            dm = domain_means(fld, lat_c)
            for d in ["glb", "nh", "sh", "nhmid", "so"]:
                row[f"{nm}_{d}"] = dm[d]
    return row


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    print(f"Loading CMIP6 GCS catalog from {CATALOG_PATH} (mode={mode})...")
    df_cat = pd.read_csv(CATALOG_PATH)

    fbk = pd.read_csv(os.path.join(OUT_DIR, "cmip56_feedbacks_ecs.csv"))
    z23_6 = pd.read_csv(os.path.join(OUT_DIR, "zelinka2023_erf_cmip6.csv"))
    s20 = pd.read_csv(os.path.join(OUT_DIR, "smith2020_erf_cmip6.csv"))

    rfmip_models = sorted(set(z23_6["model"]).union(set(s20["model"])))
    all_cmip6_fbk = sorted(set(fbk[fbk["mip"] == "CMIP6"]["model"]))
    # Put RFMIP models first, then remaining Zelinka 2020 CMIP6 models
    ordered_models = rfmip_models + [m for m in all_cmip6_fbk if m not in rfmip_models]

    if mode == "test":
        ordered_models = ["CESM2", "GFDL-CM4", "HadGEM3-GC31-LL"]
        aer_models = ["CESM2", "GFDL-CM4"]
        hist_models = ["CESM2", "GFDL-CM4"]
    else:
        aer_models = sorted(df_cat[(df_cat["experiment_id"] == "piClim-aer") & (df_cat["table_id"] == "Amon") & (df_cat["variable_id"] == "rsut")]["source_id"].unique())
        # Historical Wang audit on all RFMIP models + top non-RFMIP models in Zelinka 2020 with rsutcs
        hist_avail = set(df_cat[(df_cat["experiment_id"] == "historical") & (df_cat["table_id"] == "Amon") & (df_cat["variable_id"] == "rsutcs")]["source_id"].unique())
        hist_models = [m for m in ordered_models if m in hist_avail]

    # --- 1. Base-state cloud & warm-rain diagnostics (2 workers max!) ---
    # 50-yr (600-mo) full convergence window for all RFMIP models; 30-yr (360-mo) for non-RFMIP models
    rfmip_set = set(rfmip_models)
    print(f"\n[1/3] Extracting base-state cloud & warm-rain diagnostics for {len(ordered_models)} CMIP6 models (2 workers)...", flush=True)
    base_rows = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(process_basestate_model, m, df_cat, None, 600 if m in rfmip_set else 360): m for m in ordered_models}
        for i, fut in enumerate(as_completed(futs), 1):
            m = futs[fut]
            try:
                r = fut.result()
                base_rows.append(r)
                lwp = r.get("LWP_glb", np.nan)
                tau = r.get("tau_LWP_prl_h_glb", np.nan)
                liq = r.get("clwvi_is_liquid_only", "?")
                print(f"  ({i:2d}/{len(ordered_models)}) {m:20s} LWP={lwp:6.1f} g/m2  tau_l={tau:5.2f} h  liq_only={liq}  lt_frac={r.get('clwvi_lt_clivi_frac', np.nan)}", flush=True)
            except Exception as e:
                print(f"  ({i:2d}/{len(ordered_models)}) {m:20s} FAILED: {e}", flush=True)
    df_base = pd.DataFrame(base_rows).sort_values("model")
    if mode != "test":
        df_base.to_csv(os.path.join(OUT_DIR, "cmip6_picontrol_basestate.csv"), index=False)
    print(f"  -> Done base-state in {time.time() - t0:.1f}s ({len(df_base)} models)", flush=True)

    # --- 2. Regional piClim-aer minus piClim-control ---
    t1 = time.time()
    print(f"\n[2/3] Extracting regional piClim-aer forcing for {len(aer_models)} CMIP6 models (2 workers)...")
    aer_rows = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(process_piclim_aer_model, m, df_cat): m for m in aer_models}
        for i, fut in enumerate(as_completed(futs), 1):
            m = futs[fut]
            try:
                r = fut.result()
                aer_rows.append(r)
                print(f"  ({i:2d}/{len(aer_models)}) {m:20s} ERF_aer={r.get('ERF_aer_glb', np.nan):6.2f}  dSW_CRE_glb={r.get('dSW_CRE_glb', np.nan):6.2f}  nhmid={r.get('dSW_CRE_nhmid', np.nan):6.2f}  so={r.get('dSW_CRE_so', np.nan):6.2f}")
            except Exception as e:
                print(f"  ({i:2d}/{len(aer_models)}) {m:20s} FAILED: {e}")
    df_aer = pd.DataFrame(aer_rows).sort_values("model")
    if mode != "test":
        df_aer.to_csv(os.path.join(OUT_DIR, "cmip6_piclim_aer_regional.csv"), index=False)
    print(f"  -> Done piClim-aer in {time.time() - t1:.1f}s ({len(df_aer)} models)")

    # --- 3. Historical NH-SH warming & CRE change (Wang 2021 cross-audit) ---
    t2 = time.time()
    print(f"\n[3/3] Extracting historical NH-SH warming & CRE change for {len(hist_models)} CMIP6 models (2 workers)...")
    hist_rows = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(process_historical_wang_model, m, df_cat): m for m in hist_models}
        for i, fut in enumerate(as_completed(futs), 1):
            m = futs[fut]
            try:
                r = fut.result()
                hist_rows.append(r)
                print(f"  ({i:2d}/{len(hist_models)}) {m:20s} dT_wang={r.get('dT_glb_1990_2014_m_1880_1909', np.nan):5.2f}K  NH-SH={r.get('dT_NHmSH_1950_2000', np.nan):5.2f}K  dNetCRE_50_00={r.get('hist_dNetCRE_50_00_glb', np.nan):5.2f}")
            except Exception as e:
                print(f"  ({i:2d}/{len(hist_models)}) {m:20s} FAILED: {e}")
    df_hw = pd.DataFrame(hist_rows).sort_values("model")
    if mode != "test":
        df_hw.to_csv(os.path.join(OUT_DIR, "cmip6_historical_wang_decomp.csv"), index=False)
    print(f"  -> Done historical Wang audit in {time.time() - t2:.1f}s ({len(df_hw)} models)")
    print(f"\nALL DONE in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
