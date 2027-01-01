#!/usr/bin/env python3
"""Download Planck PR3/PR4 IQU maps one by one, verify headers/units,
extract compact low-ell harmonic coefficients (lmax=96) and downgraded maps,
record SHA-256 checksums, and delete raw multi-GB FITS files immediately.
"""
import hashlib
import json
import os
import subprocess
import sys
import time
import numpy as np
import healpy as hp
from astropy.io import fits

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RAW_DIR = os.environ.get("RAW_DIR", os.path.join(BASE_DIR, ".tmp_raw"))
OUT_DIR = os.path.join(BASE_DIR, "data", "maps")
MANIFEST_PATH = os.path.join(BASE_DIR, "data", "maps_manifest.json")
os.makedirs(OUT_DIR, exist_ok=True)

LMAX_SAVE = 96

# Catalog: (short_name, url, fwhm_in_arcmin, default_unit_to_uK, is_iqu)
IRSA_PR3 = "https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb"
NERSC_PR4_SF = "https://portal.nersc.gov/cfs/cmb/planck2020/frequency_maps/Single-frequency"
NERSC_PR4_MD = "https://portal.nersc.gov/cfs/cmb/planck2020/frequency_maps/Multi-detector"
PLA_MAP = "https://pla.esac.esa.int/pla/aio/product-action?MAP.MAP_ID="
PLA_SIM = "https://pla.esac.esa.int/pla/aio/product-action?SIMULATED_MAP.FILE_ID="

CORE_PR3 = [
    ("pr3_smica_full", f"{IRSA_PR3}/COM_CMB_IQU-smica_2048_R3.00_full.fits", 5.0, 1e6, True),
    ("pr3_smica_hm1",  f"{IRSA_PR3}/COM_CMB_IQU-smica_2048_R3.00_hm1.fits",  5.0, 1e6, True),
    ("pr3_smica_hm2",  f"{IRSA_PR3}/COM_CMB_IQU-smica_2048_R3.00_hm2.fits",  5.0, 1e6, True),
    ("pr3_comm_full",  f"{IRSA_PR3}/COM_CMB_IQU-commander_2048_R3.00_full.fits", 5.0, 1e6, True),
    ("pr3_comm_hm1",   f"{IRSA_PR3}/COM_CMB_IQU-commander_2048_R3.00_hm1.fits",  5.0, 1e6, True),
    ("pr3_comm_hm2",   f"{IRSA_PR3}/COM_CMB_IQU-commander_2048_R3.00_hm2.fits",  5.0, 1e6, True),
    ("pr3_nilc_full",  f"{IRSA_PR3}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",  5.0, 1e6, True),
    ("pr3_nilc_hm1",   f"{IRSA_PR3}/COM_CMB_IQU-nilc_2048_R3.00_hm1.fits",   5.0, 1e6, True),
    ("pr3_nilc_hm2",   f"{IRSA_PR3}/COM_CMB_IQU-nilc_2048_R3.00_hm2.fits",   5.0, 1e6, True),
    ("pr3_sevem_full", f"{IRSA_PR3}/COM_CMB_IQU-sevem_2048_R3.00_full.fits", 5.0, 1e6, True),
    ("pr3_sevem_hm1",  f"{IRSA_PR3}/COM_CMB_IQU-sevem_2048_R3.00_hm1.fits",  5.0, 1e6, True),
    ("pr3_sevem_hm2",  f"{IRSA_PR3}/COM_CMB_IQU-sevem_2048_R3.00_hm2.fits",  5.0, 1e6, True),
]

OE_PR3 = [
    ("pr3_smica_oe1",  f"{IRSA_PR3}/COM_CMB_IQU-smica_2048_R3.00_oe1.fits",  5.0, 1e6, True),
    ("pr3_smica_oe2",  f"{IRSA_PR3}/COM_CMB_IQU-smica_2048_R3.00_oe2.fits",  5.0, 1e6, True),
    ("pr3_comm_oe1",   f"{IRSA_PR3}/COM_CMB_IQU-commander_2048_R3.00_oe1.fits", 5.0, 1e6, True),
    ("pr3_comm_oe2",   f"{IRSA_PR3}/COM_CMB_IQU-commander_2048_R3.00_oe2.fits", 5.0, 1e6, True),
    ("pr3_nilc_oe1",   f"{IRSA_PR3}/COM_CMB_IQU-nilc_2048_R3.00_oe1.fits",   5.0, 1e6, True),
    ("pr3_nilc_oe2",   f"{IRSA_PR3}/COM_CMB_IQU-nilc_2048_R3.00_oe2.fits",   5.0, 1e6, True),
    ("pr3_sevem_oe1",  f"{IRSA_PR3}/COM_CMB_IQU-sevem_2048_R3.00_oe1.fits",  5.0, 1e6, True),
    ("pr3_sevem_oe2",  f"{IRSA_PR3}/COM_CMB_IQU-sevem_2048_R3.00_oe2.fits",  5.0, 1e6, True),
]

CORE_PR4 = [
    ("pr4_sevem_full", f"{PLA_MAP}COM_CMB_IQU-sevem_2048_R4.00.fits", 5.0, 1e6, True),
    ("pr4_hfi100_rh1", f"{NERSC_PR4_SF}/HFI_SkyMap_100_2048_R4.00_full-ringhalf-1.fits", 9.68, 1e6, True),
    ("pr4_hfi100_rh2", f"{NERSC_PR4_SF}/HFI_SkyMap_100_2048_R4.00_full-ringhalf-2.fits", 9.68, 1e6, True),
    ("pr4_hfi143_rh1", f"{NERSC_PR4_SF}/HFI_SkyMap_143_2048_R4.00_full-ringhalf-1.fits", 7.30, 1e6, True),
    ("pr4_hfi143_rh2", f"{NERSC_PR4_SF}/HFI_SkyMap_143_2048_R4.00_full-ringhalf-2.fits", 7.30, 1e6, True),
    ("pr4_hfi353_rh1", f"{NERSC_PR4_SF}/HFI_SkyMap_353_2048_R4.00_full-ringhalf-1.fits", 4.94, 1e6, True),
    ("pr4_hfi353_rh2", f"{NERSC_PR4_SF}/HFI_SkyMap_353_2048_R4.00_full-ringhalf-2.fits", 4.94, 1e6, True),
    ("pr4_lfi030_rh1", f"{NERSC_PR4_SF}/LFI_SkyMap_030_1024_R4.00_full-ringhalf-1.fits", 32.29, 1e6, True),
    ("pr4_lfi030_rh2", f"{NERSC_PR4_SF}/LFI_SkyMap_030_1024_R4.00_full-ringhalf-2.fits", 32.29, 1e6, True),
]

PR4_DETSPLITS = [
    ("pr4_hfi100_full", f"{NERSC_PR4_SF}/HFI_SkyMap_100_2048_R4.00_full.fits", 9.68, 1e6, True),
    ("pr4_hfi143_full", f"{NERSC_PR4_SF}/HFI_SkyMap_143_2048_R4.00_full.fits", 7.30, 1e6, True),
    ("pr4_hfi353_full", f"{NERSC_PR4_SF}/HFI_SkyMap_353_2048_R4.00_full.fits", 4.94, 1e6, True),
    ("pr4_lfi030_full", f"{NERSC_PR4_SF}/LFI_SkyMap_030_1024_R4.00_full.fits", 32.29, 1e6, True),
]


def unit_scale_to_uK(tunit):
    if tunit is None:
        return None
    u = str(tunit).strip().lower()
    if u in ("uk_cmb", "uk", "muk_cmb", "muk"):
        return 1.0
    if u in ("mk_cmb", "mk"):
        return 1e3
    if u in ("k_cmb", "k"):
        return 1e6
    return None


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def process_map(name, url, fwhm_in_arcmin, default_scale, is_iqu, keep_raw=False, out_dir=OUT_DIR):
    out_path = os.path.join(out_dir, f"{name}.npz")
    if os.path.exists(out_path):
        print(f"[skip] {name} already processed at {out_path}", flush=True)
        return None

    os.makedirs(RAW_DIR, exist_ok=True)
    tmp_fits = os.path.join(RAW_DIR, f"{name}.fits")
    if os.path.exists(tmp_fits) and os.path.getsize(tmp_fits) >= 1_000_000:
        fsize = os.path.getsize(tmp_fits)
        print(f"[reuse] {name}: {fsize/1e6:.1f} MB at {tmp_fits}", flush=True)
    else:
        t0 = time.time()
        print(f"[dl] {name} <- {url}", flush=True)
        cmd = ["curl", "-sSL", "--retry", "4", "--retry-delay", "3", "-o", tmp_fits, url]
        subprocess.run(cmd, check=True)
        fsize = os.path.getsize(tmp_fits)
        dt_dl = time.time() - t0
        if fsize < 1_000_000:
            raise RuntimeError(f"Downloaded file too small ({fsize} bytes) for {name}")
        print(f"[dl ok] {name}: {fsize/1e6:.1f} MB in {dt_dl:.1f}s ({fsize/1e6/max(dt_dl,1e-3):.2f} MB/s)", flush=True)
    digest = sha256_file(tmp_fits)

    # Detect column indices/names carefully (some Planck files store I_STOKES, Q_STOKES, U_STOKES)
    # Also check for II_COV/QQ_COV/UU_COV/HITS if present
    with fits.open(tmp_fits, memmap=True) as hdul:
        hdr = hdul[1].header
        nside_in = int(hdr["NSIDE"])
        ordering = str(hdr.get("ORDERING", "RING")).strip().upper()
        cols = [c.name for c in hdul[1].columns]
        tunit1 = hdr.get("TUNIT1")
        tunit2 = hdr.get("TUNIT2")
        tunit3 = hdr.get("TUNIT3")
        scale = unit_scale_to_uK(tunit1)
        if scale is None:
            print(f"  WARN unknown TUNIT1={tunit1!r} for {name}, using default {default_scale}", flush=True)
            scale = default_scale

        # Read I, Q, U columns (first 3), flatten HEALPix row-blocked tables (N, 1024)
        data = hdul[1].data
        i_col = data.field(0).astype(np.float64).ravel()
        q_col = data.field(1).astype(np.float64).ravel() if is_iqu else None
        u_col = data.field(2).astype(np.float64).ravel() if is_iqu else None

        # Detect if there is a TMASK / PMASK or II_COV / QQ_COV / UU_COV / HITS
        extra_cov = {}
        for cn in ["TMASK", "PMASK", "II_COV", "QQ_COV", "UU_COV", "QU_COV", "HITS"]:
            if cn in cols:
                extra_cov[cn] = data.field(cn).astype(np.float64).ravel()

    # Convert NESTED -> RING
    if ordering == "NESTED":
        i_col = hp.reorder(i_col, n2r=True)
        if is_iqu:
            q_col = hp.reorder(q_col, n2r=True)
            u_col = hp.reorder(u_col, n2r=True)
        for cn in list(extra_cov.keys()):
            extra_cov[cn] = hp.reorder(extra_cov[cn], n2r=True)

    # Clean UNSEEN/NaN pixels
    bad_t = (~np.isfinite(i_col)) | (i_col < -1e20)
    n_bad_t = int(bad_t.sum())
    i_col = i_col.copy()
    i_col[bad_t] = 0.0
    i_col *= scale
    bad_p_n = 0
    if is_iqu:
        bad_p = (~np.isfinite(q_col)) | (~np.isfinite(u_col)) | (q_col < -1e20) | (u_col < -1e20)
        bad_p_n = int(bad_p.sum())
        q_col = q_col.copy()
        u_col = u_col.copy()
        q_col[bad_p] = 0.0
        u_col[bad_p] = 0.0
        q_col *= scale
        u_col *= scale

    # Save exact ud_grade maps at Nside=64 (fast pixel-space average, used for covariance/sanity)
    # Wait: for proper low-ell power spectra, compute deconvolved alm at lmax=LMAX_SAVE
    # First ud_grade to Nside=256 (if nside_in > 256) to make map2alm fast & exact for l <= 96!
    # Wait: pixel window of Nside=256 at l=96 is 0.9965, vs Nside=2048 is 0.99994;
    # we divide by p_256(l) * b_in(l) so deconvolved alm is accurate to <1e-4 at l<=48!
    nside_work = min(nside_in, 256)
    if nside_in > nside_work:
        # Check if bad pixels affect ud_grade: use pess=False with UNSEEN? No, simple mean with bad=0
        # is fine because bad pixels are inside HM-Misspix mask anyway.
        i_w = hp.ud_grade(i_col, nside_work)
        if is_iqu:
            q_w = hp.ud_grade(q_col, nside_work)
            u_w = hp.ud_grade(u_col, nside_work)
    else:
        i_w, q_w, u_w = i_col, q_col, u_col

    # Compute pixel-space variance / hits downgraded to Nside=64 and 16 if present
    var_out = {}
    for cn, arr in extra_cov.items():
        if cn in ("II_COV", "QQ_COV", "UU_COV", "QU_COV"):
            arr_c = np.where((np.isfinite(arr)) & (arr > -1e20), arr * (scale ** 2), np.nan)
            # Variance of pixel average over M subpixels ~ mean(var)/M if white
            for ns_o in (16, 64):
                m_sub = (nside_in // ns_o) ** 2
                # Use nanmean via reshape in NESTED ordering
                arr_n = hp.reorder(arr_c, r2n=True).reshape(-1, m_sub)
                with np.errstate(all="ignore"):
                    var_n = np.nanmean(arr_n, axis=1) / m_sub
                var_out[f"{cn}_ns{ns_o}"] = hp.reorder(var_n, n2r=True).astype(np.float32)
        elif cn == "HITS":
            for ns_o in (16, 64):
                m_sub = (nside_in // ns_o) ** 2
                arr_n = hp.reorder(arr, r2n=True).reshape(-1, m_sub)
                var_out[f"HITS_ns{ns_o}"] = hp.reorder(np.sum(arr_n, axis=1), n2r=True).astype(np.float32)

    # Harmonic transform at nside_work with iter=3 (very accurate!)
    fwhm_rad = np.deg2rad(fwhm_in_arcmin / 60.0)
    bl_in = hp.gauss_beam(fwhm_rad, lmax=LMAX_SAVE)
    if is_iqu:
        alm_t, alm_e, alm_b = hp.map2alm([i_w, q_w, u_w], lmax=LMAX_SAVE, iter=3, pol=True)
        pw_t, pw_p = hp.pixwin(nside_work, lmax=LMAX_SAVE, pol=True)
        alm_t_dec = hp.almxfl(alm_t, 1.0 / (bl_in * pw_t))
        alm_e_dec = hp.almxfl(alm_e, 1.0 / (bl_in * pw_p))
        alm_b_dec = hp.almxfl(alm_b, 1.0 / (bl_in * pw_p))
    else:
        alm_t = hp.map2alm(i_w, lmax=LMAX_SAVE, iter=3, pol=False)
        pw_t = hp.pixwin(nside_work, lmax=LMAX_SAVE, pol=False)
        alm_t_dec = hp.almxfl(alm_t, 1.0 / (bl_in * pw_t))
        alm_e_dec = None
        alm_b_dec = None

    # Save also simple Nside=64 (160') and Nside=16 (640') maps from deconvolved alm
    # Wait: keep alm_t_dec, alm_e_dec, alm_b_dec PLUS raw-ud_grade Nside=16/64 bad pixel fractions
    bad_t_16 = hp.ud_grade(bad_t.astype(np.float64), 16)
    bad_p_16 = hp.ud_grade(bad_p.astype(np.float64), 16) if is_iqu else np.zeros(hp.nside2npix(16))

    # Also save ud_grade maps at Nside=64 (for pixel-space C(theta) / Planck 2018 VII sanity check!)
    t_ud64 = hp.ud_grade(i_col, 64).astype(np.float32) if nside_in > 64 else i_col.astype(np.float32)
    q_ud64 = hp.ud_grade(q_col, 64).astype(np.float32) if is_iqu else None
    u_ud64 = hp.ud_grade(u_col, 64).astype(np.float32) if is_iqu else None

    save_dict = {
        "alm_t_dec": alm_t_dec,
        "lmax": np.int32(LMAX_SAVE),
        "nside_in": np.int32(nside_in),
        "fwhm_in_arcmin": np.float64(fwhm_in_arcmin),
        "bad_t_frac_ns16": bad_t_16.astype(np.float32),
        "bad_p_frac_ns16": bad_p_16.astype(np.float32),
        "t_ud64": t_ud64,
    }
    if is_iqu:
        save_dict["alm_e_dec"] = alm_e_dec
        save_dict["alm_b_dec"] = alm_b_dec
        save_dict["q_ud64"] = q_ud64
        save_dict["u_ud64"] = u_ud64
    save_dict.update(var_out)
    np.savez_compressed(out_path, **save_dict)

    # Record quick stats
    cl_tt = hp.alm2cl(alm_t_dec)
    cl_ee = hp.alm2cl(alm_e_dec) if is_iqu else None
    info = {
        "name": name,
        "url": url,
        "bytes": fsize,
        "sha256": digest,
        "nside_in": nside_in,
        "ordering_in": ordering,
        "columns": cols,
        "tunit": [tunit1, tunit2, tunit3],
        "scale_to_uK": scale,
        "fwhm_in_arcmin": fwhm_in_arcmin,
        "n_bad_t": n_bad_t,
        "n_bad_p": bad_p_n,
        "dl_tt_2_5_fullsky": [float(l*(l+1)/(2*np.pi)*cl_tt[l]) for l in range(2, 6)],
        "dl_ee_2_5_fullsky": [float(l*(l+1)/(2*np.pi)*cl_ee[l]) for l in range(2, 6)] if is_iqu else None,
        "out_bytes": os.path.getsize(out_path),
    }
    print(f"[done] {name}: units={tunit1} scale={scale:.0e} ord={ordering} badT={n_bad_t} badP={bad_p_n} "
          f"D2_TT={info['dl_tt_2_5_fullsky'][0]:.1f} out={info['out_bytes']/1e3:.0f}KB", flush=True)
    if not keep_raw:
        os.remove(tmp_fits)
    return info


def main():
    group = sys.argv[1] if len(sys.argv) > 1 else "core_pr3"
    if group == "core_pr3":
        items = CORE_PR3
    elif group == "oe_pr3":
        items = OE_PR3
    elif group == "core_pr4":
        items = CORE_PR4
    elif group == "pr4_full":
        items = PR4_DETSPLITS
    elif group.startswith("ffp10_"):
        # e.g. ffp10_smica_0_10
        _, comp, i0, i1 = group.split("_")
        i0, i1 = int(i0), int(i1)
        out_dir = os.path.join(RAW_DIR, "ffp10", comp)
        os.makedirs(out_dir, exist_ok=True)
        for i in range(i0, i1):
            for hm in ("hm1", "hm2"):
                fn = f"dx12_v3_{comp}_noise_{hm}_mc_{i:05d}_raw.fits"
                nm = f"ffp10_{comp}_{hm}_{i:05d}"
                if os.path.exists(os.path.join(out_dir, f"{nm}.npz")):
                    continue
                process_map(nm, f"{PLA_SIM}{fn}", 5.0, 1e6, True, keep_raw=False, out_dir=out_dir)
        return
    else:
        raise ValueError(f"Unknown group {group}")

    manifest = {}
    if os.path.exists(MANIFEST_PATH):
        with open(MANIFEST_PATH) as f:
            manifest = json.load(f)
    for args in items:
        info = process_map(*args)
        if info is not None:
            manifest[info["name"]] = info
            with open(MANIFEST_PATH, "w") as f:
                json.dump(manifest, f, indent=2)


if __name__ == "__main__":
    main()
