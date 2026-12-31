#!/usr/bin/env python3
"""
Download public Planck PR3 & PR4 (NPIPE) CMB temperature maps, the PR3 common
temperature mask, and Planck 2018 fiducial theory & observed TT spectra from
ESA PLA / NASA-IPAC IRSA, and package compact multi-scale smoothed maps
(N_side = 16, 32, 64, 128; FWHM = 640', 320', 160', 80') and masks into
data/planck_multiscale_bundle.npz for offline reproducibility.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  python3 prepare_data.py [--cache-dir .planck_cache] [--keep-raw]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gc
import json
import os
import shutil
import sys
import urllib.request

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
local_sp = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(local_sp) and local_sp not in sys.path:
    sys.path.insert(0, local_sp)

import numpy as np
import healpy as hp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(SCRIPT_DIR, "data")

PLA_BASE = "https://pla.esac.esa.int/pla/aio/product-action?MAP.MAP_ID="
IRSA_CMB_BASE = "https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb/"
IRSA_MASK_BASE = "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/masks/"
IRSA_COSMO_BASE = "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/"

MASK_FILENAME = "COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits"
MASK_URLS = [
    PLA_BASE + MASK_FILENAME,
    IRSA_MASK_BASE + MASK_FILENAME,
]

# (bundle_prefix, fits_filename, preferred_urls)
MAP_SPECS = [
    ("pr3_smica", "COM_CMB_IQU-smica_2048_R3.00_full.fits", [
        PLA_BASE + "COM_CMB_IQU-smica_2048_R3.00_full.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-smica_2048_R3.00_full.fits",
    ]),
    ("pr3_smica_nosz", "COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits", [
        PLA_BASE + "COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-smica-nosz_2048_R3.00_full.fits",
    ]),
    ("pr3_commander", "COM_CMB_IQU-commander_2048_R3.00_full.fits", [
        PLA_BASE + "COM_CMB_IQU-commander_2048_R3.00_full.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-commander_2048_R3.00_full.fits",
    ]),
    ("pr3_nilc", "COM_CMB_IQU-nilc_2048_R3.00_full.fits", [
        PLA_BASE + "COM_CMB_IQU-nilc_2048_R3.00_full.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    ]),
    ("pr3_sevem", "COM_CMB_IQU-sevem_2048_R3.00_full.fits", [
        IRSA_CMB_BASE + "COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    ]),
    ("pr3_smica_hm1", "COM_CMB_IQU-smica_2048_R3.00_hm1.fits", [
        PLA_BASE + "COM_CMB_IQU-smica_2048_R3.00_hm1.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-smica_2048_R3.00_hm1.fits",
    ]),
    ("pr3_smica_hm2", "COM_CMB_IQU-smica_2048_R3.00_hm2.fits", [
        PLA_BASE + "COM_CMB_IQU-smica_2048_R3.00_hm2.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-smica_2048_R3.00_hm2.fits",
    ]),
    ("pr3_sevem_070", "COM_CMB_IQU-070-fgsub-sevem_1024_R3.00_full.fits", [
        PLA_BASE + "COM_CMB_IQU-070-fgsub-sevem_1024_R3.00_full.fits",
        IRSA_CMB_BASE + "COM_CMB_IQU-070-fgsub-sevem_1024_R3.00_full.fits",
    ]),
    ("pr4_sevem", "COM_CMB_IQU-sevem_2048_R4.00.fits", [
        PLA_BASE + "COM_CMB_IQU-sevem_2048_R4.00.fits",
    ]),
]

SPECTRA_SPECS = [
    (
        "planck_theory_cl.txt",
        IRSA_COSMO_BASE + "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt",
    ),
    (
        "planck_tt_full.txt",
        IRSA_COSMO_BASE + "COM_PowerSpect_CMB-TT-full_R3.01.txt",
    ),
]

SCALES = [(16, 640), (32, 320), (64, 160), (128, 80)]
LMAX_EXTRACT = 512


def _download_ranged(url, dest_path, total_size, n_workers=8, chunk_size=16 * 1024 * 1024):
    """Parallel HTTP Range download for large files on servers supporting Accept-Ranges."""
    tmp_path = dest_path + ".part"
    ranges = []
    for start in range(0, total_size, chunk_size):
        end = min(start + chunk_size - 1, total_size - 1)
        ranges.append((start, end))

    # Pre-allocate output file
    with open(tmp_path, "wb") as f:
        f.truncate(total_size)

    def fetch_and_write(rng):
        start, end = rng
        for attempt in range(4):
            try:
                req = urllib.request.Request(
                    url,
                    headers={"Range": f"bytes={start}-{end}", "User-Agent": "Mozilla/5.0"},
                )
                with urllib.request.urlopen(req, timeout=180) as resp:
                    buf = resp.read()
                if len(buf) != (end - start + 1):
                    raise IOError(f"Short read {len(buf)} != {end - start + 1}")
                with open(tmp_path, "r+b") as f:
                    f.seek(start)
                    f.write(buf)
                return len(buf)
            except Exception:
                if attempt == 3:
                    raise

    try:
        with ThreadPoolExecutor(max_workers=n_workers) as ex:
            for _ in ex.map(fetch_and_write, ranges):
                pass
        os.replace(tmp_path, dest_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def download_file(urls, dest_path):
    """Download from the first working URL into dest_path (uses ranged parallel fetch when supported)."""
    if os.path.isfile(dest_path) and os.path.getsize(dest_path) > 0:
        print(f"  Using cached {os.path.basename(dest_path)} ({os.path.getsize(dest_path)/1e6:.1f} MB)", flush=True)
        return
    os.makedirs(os.path.dirname(os.path.abspath(dest_path)), exist_ok=True)
    tmp_path = dest_path + ".part"
    last_err = None
    for url in urls:
        try:
            # For IRSA direct files, probe Content-Length & Accept-Ranges for fast parallel fetch
            if "irsa.ipac.caltech.edu" in url and dest_path.endswith(".fits"):
                head_req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(head_req, timeout=30) as hresp:
                    clen = int(hresp.headers.get("Content-Length", "0"))
                    arng = hresp.headers.get("Accept-Ranges", "")
                if clen > 50_000_000 and "bytes" in arng.lower():
                    print(f"  Downloading (8-stream ranged, {clen/1e6:.1f} MB) {url}", flush=True)
                    _download_ranged(url, dest_path, clen, n_workers=8)
                    print(f"  Saved {os.path.basename(dest_path)} ({os.path.getsize(dest_path)/1e6:.1f} MB)", flush=True)
                    return

            print(f"  Downloading {url}", flush=True)
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=600) as resp, open(tmp_path, "wb") as out_f:
                shutil.copyfileobj(resp, out_f, length=4 * 1024 * 1024)
            os.replace(tmp_path, dest_path)
            print(f"  Saved {os.path.basename(dest_path)} ({os.path.getsize(dest_path)/1e6:.1f} MB)", flush=True)
            return
        except Exception as exc:
            last_err = exc
            if os.path.exists(tmp_path):
                os.remove(tmp_path)
            print(f"  Warning: failed from {url}: {exc}", flush=True)
    raise RuntimeError(f"Failed to download {os.path.basename(dest_path)}: {last_err}")


def process_mask(mask_fits_path, bundle):
    """Build smooth-then-degrade, degrade-then-smooth (Pranav 2022 App. A.2), and unsmoothed ud_grade masks."""
    print("=== Processing PR3 common temperature mask ===", flush=True)
    m2048 = hp.read_map(mask_fits_path, field=0, dtype=np.float64)
    alm_mask = hp.map2alm(m2048, lmax=LMAX_EXTRACT)
    mk256 = hp.ud_grade(m2048, 256)
    del m2048
    gc.collect()

    for nside, fwhm in SCALES:
        fwhm_rad = np.radians(fwhm / 60.0)
        # (1) Smooth at N_side=2048 then degrade (smooth_then_deg)
        alm_sm = hp.smoothalm(alm_mask.copy(), fwhm=fwhm_rad, inplace=False)
        ms2048 = hp.alm2map(alm_sm, 2048)
        bundle[f"mask_common_sm{fwhm}_ns{nside}"] = hp.ud_grade(ms2048, nside).astype(np.float32)
        del ms2048

        # (2) Degrade first then smooth (deg_then_smooth: Pranav 2022 Appendix A.2 / B.1 convention)
        mk_deg = hp.ud_grade(mk256, nside)
        mk_deg_sm = hp.smoothing(mk_deg, fwhm=fwhm_rad, lmax=min(3 * nside - 1, 383))
        bundle[f"mask_common_degfirst_sm{fwhm}_ns{nside}"] = mk_deg_sm.astype(np.float32)

        # (3) Unsmoothed ud_grade mask (ablation)
        bundle[f"mask_common_ud_ns{nside}"] = mk_deg.astype(np.float32)

    del alm_mask, mk256
    gc.collect()


def process_map(map_name, fits_path, bundle):
    """Read temperature Stokes I, convert K_CMB -> uK_CMB, smooth in harmonic space, sample to all 4 scales."""
    m_raw = hp.read_map(fits_path, field=0, dtype=np.float64)
    bad = (~np.isfinite(m_raw)) | (m_raw < -1e20)
    if np.any(bad):
        print(f"  Note: {map_name} has {int(bad.sum())} unseen/non-finite pixels (set to 0 before alm)", flush=True)
        m_raw[bad] = 0.0
    raw_std = float(m_raw.std())
    if raw_std < 1e-2:
        m_uk = m_raw * 1.0e6
        unit_note = "K_CMB -> uK_CMB"
    else:
        m_uk = m_raw
        unit_note = "uK_CMB"
    del m_raw
    gc.collect()

    alm = hp.map2alm(m_uk, lmax=LMAX_EXTRACT)
    del m_uk
    gc.collect()

    for nside, fwhm in SCALES:
        alm_sm = hp.smoothalm(alm.copy(), fwhm=np.radians(fwhm / 60.0), inplace=False)
        ms = hp.alm2map(alm_sm, nside).astype(np.float32)
        bundle[f"{map_name}_sm{fwhm}_ns{nside}"] = ms

    del alm
    gc.collect()
    print(f"  Packed {map_name} ({unit_note}, raw_std={raw_std:.3e})", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Download public Planck maps/masks and build planck_multiscale_bundle.npz.")
    parser.add_argument("--cache-dir", default=os.path.join(SCRIPT_DIR, ".planck_cache"),
                        help="Directory for temporary raw FITS downloads and per-map staging.")
    parser.add_argument("--keep-raw", action="store_true",
                        help="Keep downloaded raw FITS files instead of deleting each file after processing.")
    args = parser.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(args.cache_dir, exist_ok=True)
    stage_dir = os.path.join(args.cache_dir, "staged")
    os.makedirs(stage_dir, exist_ok=True)

    print("=== Ensuring Planck 2018 theory & observed TT spectra ===", flush=True)
    for local_name, url in SPECTRA_SPECS:
        dest = os.path.join(OUT_DIR, local_name)
        download_file([url], dest)

    bundle = {}

    mask_stage = os.path.join(stage_dir, "masks.npz")
    if os.path.isfile(mask_stage):
        print("=== Loading staged masks ===", flush=True)
        with np.load(mask_stage) as zf:
            for k in zf.files:
                bundle[k] = zf[k]
    else:
        mask_path = os.path.join(args.cache_dir, MASK_FILENAME)
        download_file(MASK_URLS, mask_path)
        mask_dict = {}
        process_mask(mask_path, mask_dict)
        np.savez_compressed(mask_stage, **mask_dict)
        bundle.update(mask_dict)
        if not args.keep_raw and os.path.exists(mask_path):
            os.remove(mask_path)

    available_maps = []
    print("=== Downloading and processing 9 Planck PR3/PR4 CMB maps ===", flush=True)
    for map_name, fits_name, urls in MAP_SPECS:
        m_stage = os.path.join(stage_dir, f"{map_name}.npz")
        if os.path.isfile(m_stage):
            print(f"  Loading staged {map_name}", flush=True)
            with np.load(m_stage) as zf:
                for k in zf.files:
                    bundle[k] = zf[k]
        else:
            fits_path = os.path.join(args.cache_dir, fits_name)
            download_file(urls, fits_path)
            m_dict = {}
            process_map(map_name, fits_path, m_dict)
            np.savez_compressed(m_stage, **m_dict)
            bundle.update(m_dict)
            if not args.keep_raw and os.path.exists(fits_path):
                os.remove(fits_path)
        available_maps.append(map_name)

    meta = {
        "maps": available_maps,
        "scales": [{"nside": ns, "fwhm_arcmin": fw} for ns, fw in SCALES],
        "units": "uK_CMB",
        "mask_recipes": {
            "mask_common_degfirst_sm{fwhm}_ns{nside}": "Degrade binary mask via healpy.ud_grade to N_side, then Gaussian smooth via healpy.smoothing(lmax=min(3*N_side-1, 383)); rebinarize at 0.9 (Pranav 2022 Appendix A.2 / B.1 convention).",
            "mask_common_sm{fwhm}_ns{nside}": "Harmonic smooth binary mask at N_side=2048 (lmax=512), synthesize at N_side=2048, then healpy.ud_grade to N_side; rebinarize at 0.9 (smooth-then-degrade ablation).",
            "mask_common_ud_ns{nside}": "Unsmoothed healpy.ud_grade of binary mask to N_side (ablation).",
        },
        "provenance": {
            "ESA_PLA_endpoint": PLA_BASE,
            "PR3_maps_IRSA": IRSA_CMB_BASE,
            "PR3_common_mask_IRSA": IRSA_MASK_BASE + MASK_FILENAME,
            "PR4_sevem_PLA": PLA_BASE + "COM_CMB_IQU-sevem_2048_R4.00.fits",
            "theory_and_QML_Cl_IRSA": IRSA_COSMO_BASE,
            "files": {name: fname for name, fname, _ in MAP_SPECS},
            "mask_file": MASK_FILENAME,
        },
    }

    out_npz = os.path.join(OUT_DIR, "planck_multiscale_bundle.npz")
    np.savez_compressed(out_npz, **bundle)
    with open(os.path.join(OUT_DIR, "metadata.json"), "w") as f:
        json.dump(meta, f, indent=2)
    sz = os.path.getsize(out_npz) / 1e6
    print(f"Wrote {out_npz} ({sz:.2f} MB) with {len(available_maps)} maps across 4 scales.", flush=True)


if __name__ == "__main__":
    main()
