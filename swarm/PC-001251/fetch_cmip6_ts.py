#!/usr/bin/env python3
"""Minimal standalone Pangeo CMIP6 GCS Zarr-v2 HTTP reader (stdlib + numpy).

Reads consolidated `.zmetadata` and compressed Zarr v2 chunks directly from
public Google Cloud Storage (`gs://cmip6/...` -> `https://storage.googleapis.com/...`)
without requiring `zarr`, `gcsfs`, or `numcodecs`. Supports uncompressed,
zlib/gzip, and Blosc v1 chunks (LZ4 via `blosc`/`numcodecs`, system `liblz4`,
or a built-in pure-Python LZ4 block decompressor; plus zlib and zstd).
"""
import ctypes
import ctypes.util
import gzip
import itertools
import json
import struct
import time
import urllib.request
import zlib
import numpy as np

PANGEO_CMIP6_CSV_URL = "https://storage.googleapis.com/cmip6/pangeo-cmip6.csv"

# Optional fast native codecs
try:
    import blosc as _blosc_mod
except Exception:
    _blosc_mod = None

try:
    import numcodecs as _numcodecs_mod
except Exception:
    _numcodecs_mod = None

try:
    import lz4.block as _lz4_block_mod
except Exception:
    _lz4_block_mod = None

_LIBLZ4 = None
try:
    _lz4_path = ctypes.util.find_library("lz4")
    if _lz4_path:
        _LIBLZ4 = ctypes.CDLL(_lz4_path)
        _LIBLZ4.LZ4_decompress_safe.argtypes = [
            ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int,
        ]
        _LIBLZ4.LZ4_decompress_safe.restype = ctypes.c_int
except Exception:
    _LIBLZ4 = None

_LIBZSTD = None
try:
    _zstd_path = ctypes.util.find_library("zstd")
    if _zstd_path:
        _LIBZSTD = ctypes.CDLL(_zstd_path)
        _LIBZSTD.ZSTD_decompress.argtypes = [
            ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_size_t,
        ]
        _LIBZSTD.ZSTD_decompress.restype = ctypes.c_size_t
except Exception:
    _LIBZSTD = None


def gs_to_https(gs_url):
    """Convert a `gs://bucket/path` URL to public HTTPS."""
    url = gs_url.rstrip("/")
    if url.startswith("gs://"):
        return "https://storage.googleapis.com/" + url[5:]
    return url


def http_get_bytes(url, retries=4, timeout=60):
    """Fetch raw bytes over HTTPS with simple exponential backoff."""
    last_err = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (2 ** attempt))
    raise last_err


def _lz4_decompress_block_py(src, expected_size):
    """Pure-Python LZ4 raw block decompressor (fallback when liblz4 is absent)."""
    out = bytearray()
    i = 0
    n = len(src)
    while i < n:
        token = src[i]
        i += 1
        lit_len = token >> 4
        if lit_len == 15:
            while i < n:
                b = src[i]
                i += 1
                lit_len += b
                if b != 255:
                    break
        if lit_len:
            out.extend(src[i : i + lit_len])
            i += lit_len
        if i >= n:
            break
        offset = src[i] | (src[i + 1] << 8)
        i += 2
        if offset == 0:
            raise ValueError("Invalid LZ4 offset 0")
        match_len = (token & 0x0F) + 4
        if (token & 0x0F) == 15:
            while i < n:
                b = src[i]
                i += 1
                match_len += b
                if b != 255:
                    break
        start = len(out) - offset
        if start < 0:
            raise ValueError("LZ4 match offset out of range")
        if offset >= match_len:
            out.extend(out[start : start + match_len])
        else:
            for k in range(match_len):
                out.append(out[start + k])
    if len(out) != expected_size:
        raise ValueError(f"LZ4 decoded {len(out)} bytes, expected {expected_size}")
    return bytes(out)


def _decompress_subblock(src, expected_size, comp_id):
    src_b = bytes(src)
    if comp_id == 1:  # LZ4 / LZ4HC
        if _lz4_block_mod is not None:
            dec = _lz4_block_mod.decompress(src_b, uncompressed_size=expected_size)
            if len(dec) != expected_size:
                raise ValueError(f"lz4.block returned {len(dec)}, expected {expected_size}")
            return dec
        if _LIBLZ4 is not None:
            dst = ctypes.create_string_buffer(expected_size)
            res = _LIBLZ4.LZ4_decompress_safe(src_b, dst, len(src_b), expected_size)
            if res != expected_size:
                raise ValueError(f"liblz4 returned {res}, expected {expected_size}")
            return dst.raw
        return _lz4_decompress_block_py(src_b, expected_size)
    if comp_id == 3:  # zlib
        dec = zlib.decompress(src_b)
        if len(dec) != expected_size:
            raise ValueError(f"zlib decoded {len(dec)} bytes, expected {expected_size}")
        return dec
    if comp_id == 4:  # zstd
        if _LIBZSTD is not None:
            dst = ctypes.create_string_buffer(expected_size)
            res = _LIBZSTD.ZSTD_decompress(dst, expected_size, src_b, len(src_b))
            if res != expected_size:
                raise ValueError(f"libzstd returned {res}, expected {expected_size}")
            return dst.raw
        raise RuntimeError("zstd Blosc block requires libzstd or python-blosc/numcodecs")
    raise RuntimeError(f"Unsupported Blosc compressor id={comp_id} (install blosc or numcodecs)")


def decompress_blosc(buf):
    """Decompress a Blosc v1 buffer into raw bytes."""
    if _blosc_mod is not None:
        return _blosc_mod.decompress(buf)
    if _numcodecs_mod is not None:
        return bytes(_numcodecs_mod.Blosc().decode(buf))

    ver, _verlz, flags, typesize, nbytes, blocksize, _cbytes = struct.unpack_from("<BBBBIII", buf, 0)
    if ver < 2:
        raise ValueError(f"Unsupported Blosc format version {ver}")
    if flags & 0x02:  # BLOSC_MEMCPYED
        return buf[16 : 16 + nbytes]

    comp_id = (flags >> 5) & 0x07
    do_shuffle = bool(flags & 0x01)
    do_bitshuffle = bool(flags & 0x04)
    do_delta = bool(flags & 0x08)
    no_split = bool(flags & 0x10)
    if do_bitshuffle:
        raise RuntimeError("Blosc bitshuffle requires python-blosc or numcodecs")
    if do_delta:
        raise RuntimeError("Blosc delta filter requires python-blosc or numcodecs")

    nblocks = (nbytes + blocksize - 1) // blocksize
    bstarts = struct.unpack_from(f"<{nblocks}I", buf, 16)
    out = bytearray(nbytes)

    for bi in range(nblocks):
        bsize = min(blocksize, nbytes - bi * blocksize)
        pos = bstarts[bi]
        # In c-blosc 1.x, bit 4 (0x10) marks non-split blocks; full byte-shuffled
        # blocks without 0x10 are split into `typesize` independent streams, while
        # leftover tail blocks (bsize < blocksize) are never split.
        is_split = (
            (not no_split)
            and do_shuffle
            and (typesize > 1)
            and (bsize == blocksize)
            and (bsize % typesize == 0)
        )
        if is_split:
            ssize = bsize // typesize
            block_buf = bytearray(bsize)
            spos = pos
            out_s = 0
            for _ in range(typesize):
                cs = struct.unpack_from("<i", buf, spos)[0]
                spos += 4
                if cs == 0:
                    pass  # all-zero stream
                elif cs == ssize:
                    block_buf[out_s : out_s + ssize] = buf[spos : spos + ssize]
                    spos += cs
                else:
                    block_buf[out_s : out_s + ssize] = _decompress_subblock(
                        buf[spos : spos + cs], ssize, comp_id
                    )
                    spos += cs
                out_s += ssize
            raw_blk = bytes(block_buf)
        else:
            cs = struct.unpack_from("<i", buf, pos)[0]
            pos += 4
            if cs == 0:
                raw_blk = bytes(bsize)
            elif cs == bsize:
                raw_blk = buf[pos : pos + bsize]
            else:
                raw_blk = _decompress_subblock(buf[pos : pos + cs], bsize, comp_id)

        if do_shuffle and typesize > 1:
            ne = bsize // typesize
            rem = bsize % typesize
            unshuf = np.frombuffer(raw_blk[: ne * typesize], dtype=np.uint8).reshape(typesize, ne).T.tobytes()
            raw_blk = (unshuf + raw_blk[ne * typesize :]) if rem else unshuf

        out[bi * blocksize : bi * blocksize + bsize] = raw_blk

    return bytes(out)


def decode_zarr_chunk(raw, meta):
    """Decode one Zarr v2 chunk according to its `.zarray` metadata."""
    comp = meta.get("compressor")
    if comp is None:
        buf = raw
    else:
        cid = comp.get("id")
        if cid == "blosc":
            buf = decompress_blosc(raw)
        elif cid == "zlib":
            buf = zlib.decompress(raw)
        elif cid == "gzip":
            buf = gzip.decompress(raw)
        else:
            raise RuntimeError(f"Unsupported Zarr compressor: {comp}")
    arr = np.frombuffer(buf, dtype=np.dtype(meta["dtype"]))
    return arr.reshape(meta["chunks"], order=meta.get("order", "C"))


def get_zmeta(gs_url):
    """Download and return the `.zmetadata['metadata']` dict for a Zarr store."""
    url = gs_to_https(gs_url) + "/.zmetadata"
    return json.loads(http_get_bytes(url).decode("utf-8"))["metadata"]


def read_chunk(gs_url, var, chunk_key, meta):
    """Download and decode a single Zarr chunk (e.g. `chunk_key='0.0.0'`)."""
    url = f"{gs_to_https(gs_url)}/{var}/{chunk_key}"
    raw = http_get_bytes(url)
    return decode_zarr_chunk(raw, meta)


def fetch_var_nd(gs_url, zm, var):
    """Fetch and assemble a full N-dimensional variable from a Zarr store."""
    meta = zm[f"{var}/.zarray"]
    shape = tuple(meta["shape"])
    chunks = tuple(meta["chunks"])
    dtype = np.dtype(meta["dtype"])
    out = np.empty(shape, dtype=dtype)
    sep = meta.get("dimension_separator", ".")
    nchunks = [(s + c - 1) // c for s, c in zip(shape, chunks)]
    for idx in itertools.product(*(range(n) for n in nchunks)):
        key = sep.join(str(i) for i in idx) if idx else "0"
        chunk = read_chunk(gs_url, var, key, meta)
        slices = tuple(slice(i * c, min(s, (i + 1) * c)) for i, c, s in zip(idx, chunks, shape))
        sub_slices = tuple(slice(0, sl.stop - sl.start) for sl in slices)
        out[slices] = chunk[sub_slices]
    fv = meta.get("fill_value", None)
    if np.issubdtype(dtype, np.floating):
        out = out.astype(np.float64, copy=False)
        if fv is not None and not (isinstance(fv, str) and fv == "NaN"):
            out[out == float(fv)] = np.nan
        out[np.abs(out) > 1e15] = np.nan
    return out


def annual_mean(monthly_series, cal=""):
    """Compute annual means from a 1D monthly series using calendar month weights."""
    arr = np.asarray(monthly_series, dtype=np.float64)
    ny = len(arr) // 12
    a = arr[: ny * 12].reshape(ny, 12)
    cal_l = (cal or "").lower()
    if cal_l in ("equal", "360_day"):
        w = np.full(12, 1.0 / 12.0, dtype=np.float64)
    elif cal_l in ("365_day", "noleap"):
        w = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
        w /= w.sum()
    else:
        # Gregorian / standard / proleptic_gregorian mean month lengths (365.2425 days/yr)
        w = np.array([31, 28.2425, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
        w /= w.sum()
    return (a * w[None, :]).sum(axis=1)
