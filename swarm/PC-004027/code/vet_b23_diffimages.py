#!/usr/bin/env python3
"""
Difference-image vetting of the three Bruch+23 (J/ApJ/952/119) W90/W365
pre-explosion candidates (SN 2019mge, SN 2019ewb, SN 2020ykb) using public
IRSA ZTF Image Archive (IBE) science (sciimg.fits) and difference-image
cutouts (scimrefdiffimg.fits.fz).

By default, loads the bundled compact coadded stamps (data/b23_diffimg_stamps.npz)
and pre-to-post-EED photometry table (data/sn2020ykb_diffimg_lc.csv) for fast,
bit-exact offline reproducibility. Pass --refetch to re-download all raw FITS
cutouts directly from IRSA IBE and rebuild the coadds from scratch.
"""

import argparse
import io
import json
import os
import time
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize


TARGETS = [
    {
        "key": "SN2019mge_r",
        "iau_name": "SN2019mge",
        "ztf_short": "19abjioie",
        "subtype": "II_flash",
        "ra_deg": 259.203094,
        "dec_deg": 39.148068,
        "t0_jd": 2458691.398,
        "fields": [724],
        "filtercode": "zr",
        "q_jd": (2458560.0, 2458640.0),
        "pre_jd": (2458654.0, 2458682.0),
        "sn_jd": (2458694.0, 2458720.0),
        "max_n": (15, 25, 8),
        "verdict": "confirmed_real_transient_nuclear_caveat",
        "summary": (
            "Clean monopolar point source in 25 coadded ZTF r-band difference images "
            "(and 25 g-band images) with flat quiescent baseline and zero subtraction dipole, "
            "coincident with SN peak to 0.15 arcsec; remains subject to 0.14-0.17 arcsec "
            "host-nucleus proximity caveat."
        ),
    },
    {
        "key": "SN2019mge_g",
        "iau_name": "SN2019mge",
        "ztf_short": "19abjioie",
        "subtype": "II_flash",
        "ra_deg": 259.203094,
        "dec_deg": 39.148068,
        "t0_jd": 2458691.398,
        "fields": [724],
        "filtercode": "zg",
        "q_jd": (2458560.0, 2458640.0),
        "pre_jd": (2458654.0, 2458682.0),
        "sn_jd": (2458694.0, 2458720.0),
        "max_n": (15, 25, 8),
        "verdict": "confirmed_real_transient_nuclear_caveat",
        "summary": "Independent g-band confirmation of SN 2019mge red (g-r ~ +1.3) pre-SN transient.",
    },
    {
        "key": "SN2019ewb_r",
        "iau_name": "SN2019ewb",
        "ztf_short": "19aatqzrb",
        "subtype": "II_nonflash",
        "ra_deg": 221.652383,
        "dec_deg": 56.234220,
        "t0_jd": 2458606.787,
        "fields": [793],
        "filtercode": "zr",
        "q_jd": (2458480.0, 2458580.0),
        "pre_jd": (2458219.0, 2458272.0),
        "sn_jd": (2458609.0, 2458640.0),
        "max_n": (15, 25, 8),
        "verdict": "rejected_host_subtraction_dipole",
        "summary": (
            "Definitively rejected: 25 coadded r-band difference images show a strong positive-negative "
            "subtraction dipole across the bright inclined host galaxy core offset 1.92 arcsec north "
            "of the SN (matching the 1.73 arcsec host core offset, vs 0.21 arcsec for the SN peak)."
        ),
    },
    {
        "key": "SN2020ykb_g",
        "iau_name": "SN2020ykb",
        "ztf_short": "20acocohy",
        "subtype": "II_nonflash",
        "ra_deg": 64.038240,
        "dec_deg": -25.474303,
        "t0_jd": 2459149.954,
        "fields": [253, 254],
        "filtercode": "zg",
        "q_jd": (2459124.0, 2459138.5),
        "pre_jd": (2459141.5, 2459146.5),
        "sn_jd": (2459152.0, 2459158.0),
        "max_n": (15, 10, 8),
        "verdict": "confirmed_real_flux_ambiguous_early_rise",
        "summary": (
            "Real faint point-source emission confirmed in fields 253 and 254 across both zg and zr "
            "(host-free background, 0.11 arcsec from SN peak) from -8.1 to -4.1 d (following flat zero "
            "baseline through -10.1 d) and continuing through -0.01 d directly into the +1 d SN rise; "
            "ambiguous between a short ~8 d precursor shelf and an early slow SN rise (late Bruch+23 EED)."
        ),
    },
    {
        "key": "SN2020ykb_r",
        "iau_name": "SN2020ykb",
        "ztf_short": "20acocohy",
        "subtype": "II_nonflash",
        "ra_deg": 64.038240,
        "dec_deg": -25.474303,
        "t0_jd": 2459149.954,
        "fields": [253, 254],
        "filtercode": "zr",
        "q_jd": (2459124.0, 2459138.5),
        "pre_jd": (2459141.5, 2459146.5),
        "sn_jd": (2459152.0, 2459158.0),
        "max_n": (15, 10, 8),
        "verdict": "confirmed_real_flux_ambiguous_early_rise",
        "summary": "Independent r-band confirmation of SN 2020ykb -8 to -4 d emission in fields 253 and 254.",
    },
]


def measure_stamp_stats(img: np.ndarray, half: int = 20, dx_wcs: float = 0.0, dy_wcs: float = 0.0) -> dict:
    """Measure aperture SNR, peak/min SNR, wide dipole extrema, and centroid offset on a 41x41 stamp."""
    yy, xx = np.ogrid[-half:half + 1, -half:half + 1]
    r = np.hypot(xx, yy)
    ann = (r >= 9.0) & (r <= 17.0)
    bg = float(np.median(img[ann]))
    c = img - bg
    rms = float(1.4826 * np.median(np.abs(c[ann])))
    if rms <= 0 or not np.isfinite(rms):
        return dict(ap_snr=np.nan, pk_snr=np.nan, min_snr=np.nan, wide_min=np.nan, wide_pk=np.nan,
                    cx=np.nan, cy=np.nan, off_arcsec=np.nan, rms=np.nan)
    ap = r <= 2.5
    near = r <= 3.5
    wide = r <= 6.0
    ap_snr = float(np.sum(c[ap]) / (rms * np.sqrt(np.sum(ap))))
    pk_snr = float(np.max(c[near]) / rms)
    min_snr = float(np.min(c[near]) / rms)
    wide_pk = float(np.max(c[wide]) / rms)
    wide_min = float(np.min(c[wide]) / rms)
    sub_mask = near & (c > max(2.0 * rms, 0.35 * np.max(c[near])))
    if np.sum(sub_mask) >= 2 and pk_snr > 2.5:
        vals = c[sub_mask]
        ys, xs = np.where(sub_mask)
        cx = float(np.sum(vals * (xs - half)) / np.sum(vals)) - dx_wcs
        cy = float(np.sum(vals * (ys - half)) / np.sum(vals)) - dy_wcs
        off_arcsec = float(np.hypot(cx, cy) * 1.012)
    else:
        cx, cy, off_arcsec = np.nan, np.nan, np.nan
    return dict(
        ap_snr=round(ap_snr, 2),
        pk_snr=round(pk_snr, 2),
        min_snr=round(min_snr, 2),
        wide_min=round(wide_min, 2),
        wide_pk=round(wide_pk, 2),
        cx=round(cx, 3) if np.isfinite(cx) else np.nan,
        cy=round(cy, 3) if np.isfinite(cy) else np.nan,
        off_arcsec=round(off_arcsec, 2) if np.isfinite(off_arcsec) else np.nan,
        rms=rms,
    )


def fetch_cutout(row: pd.Series, ra: float, dec: float, suffix: str, outpath: str):
    """Fetch one 45 arcsec ZTF cutout from IRSA IBE (with local cache)."""
    if os.path.exists(outpath) and os.path.getsize(outpath) > 1000:
        return outpath
    ffd = str(int(row["filefracday"]))
    yr, md, fd = ffd[:4], ffd[4:8], ffd[8:]
    fld = f"{int(row['field']):06d}"
    ccd = f"{int(row['ccdid']):02d}"
    qid = int(row["qid"])
    fc = str(row["filtercode"])
    url = (
        f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{yr}/{md}/{fd}/"
        f"ztf_{ffd}_{fld}_{fc}_c{ccd}_o_q{qid}_{suffix}?center={ra:.6f},{dec:.6f}&size=45arcsec"
    )
    for _ in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            b = urllib.request.urlopen(req, timeout=25).read()
            if len(b) > 1000:
                with open(outpath, "wb") as f:
                    f.write(b)
                return outpath
            return None
        except Exception as e:
            if "404" in str(e) or "403" in str(e):
                return None
            time.sleep(0.5)
    return None


def align_and_coadd_fits(paths: list, ra: float, dec: float, half: int = 20):
    """Align cutouts to nearest pixel around (ra, dec) and compute inverse-variance coadd."""
    from astropy.io import fits
    from astropy.wcs import WCS

    stamps = []
    for p in paths:
        if not p or not os.path.exists(p):
            continue
        try:
            with fits.open(p) as hdul:
                hdu = hdul[1] if (len(hdul) > 1 and hdul[1].data is not None) else hdul[0]
                data = np.array(hdu.data, dtype=np.float64)
                hdr = hdu.header
                wcs = WCS(hdr)
                x, y = wcs.world_to_pixel_values(ra, dec)
                ix, iy = int(round(float(x))), int(round(float(y)))
                if ix - half < 0 or iy - half < 0 or ix + half + 1 > data.shape[1] or iy + half + 1 > data.shape[0]:
                    continue
                cut = data[iy - half:iy + half + 1, ix - half:ix + half + 1].copy()
                if np.mean(np.isfinite(cut)) < 0.85:
                    continue
                cut = np.where(np.isfinite(cut), cut, np.nanmedian(cut))
                yy, xx = np.ogrid[-half:half + 1, -half:half + 1]
                ann = (xx ** 2 + yy ** 2 >= 10 ** 2) & (xx ** 2 + yy ** 2 <= 18 ** 2)
                bg = np.median(cut[ann])
                rms = 1.4826 * np.median(np.abs(cut[ann] - bg))
                if rms <= 0 or not np.isfinite(rms):
                    continue
                cut -= bg
                zp = hdr.get("MAGZP", np.nan)
                scale = 10.0 ** (-0.4 * (zp - 26.0)) if np.isfinite(zp) else 1.0
                stamps.append((cut * scale, rms * scale, float(x) - ix, float(y) - iy))
        except Exception:
            continue
    if not stamps:
        return None, None, 0, 0.0, 0.0
    arr = np.array([s[0] for s in stamps])
    sigs = np.array([s[1] for s in stamps])
    w = 1.0 / (sigs ** 2)
    w /= np.sum(w)
    coadd = np.sum(arr * w[:, None, None], axis=0)
    med_coadd = np.median(arr, axis=0)
    dx_wcs = float(np.mean([s[2] for s in stamps]))
    dy_wcs = float(np.mean([s[3] for s in stamps]))
    return coadd.astype(np.float32), med_coadd.astype(np.float32), len(stamps), dx_wcs, dy_wcs


def rebuild_from_irsa(cache_dir: str, stamps_npz: str, ykb_lc_csv: str,
                      mge_lc_csv: str = None, ewb_ep_csv: str = None):
    """Fetch public ZTF cutouts from IRSA IBE (reusing cache_dir if present) and save compact stamps + epoch tables."""
    from astropy.io import fits
    from astropy.wcs import WCS

    os.makedirs(os.path.join(cache_dir, "fits2"), exist_ok=True)
    npz_payload = {}

    for t in TARGETS:
        base = t["iau_name"]
        ibe_csv = os.path.join(cache_dir, f"{base}_ibe.csv")
        if not os.path.exists(ibe_csv):
            # Query each narrow time range with a single B-tree-indexed BETWEEN clause (avoids IRSA full-table OR scan)
            wins = [
                (t["q_jd"][0] - 2.0, t["q_jd"][1] + 2.0),
                (t["pre_jd"][0] - 2.0, t["pre_jd"][1] + 2.0),
                (t["sn_jd"][0] - 2.0, t["sn_jd"][1] + 2.0),
            ]
            if base == "SN2019mge":
                wins.append((t["t0_jd"] - 44.0, t["t0_jd"] + 6.0))
            elif base == "SN2020ykb":
                wins.append((t["t0_jd"] - 17.0, t["t0_jd"] + 3.0))
            dfs_w = []
            for jlo, jhi in wins:
                where = urllib.parse.quote(f"obsjd between {jlo:.2f} and {jhi:.2f}")
                url = f"https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS={t['ra_deg']:.6f},{t['dec_deg']:.6f}&WHERE={where}&ct=csv"
                data = None
                for attempt in range(4):
                    try:
                        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
                        data = urllib.request.urlopen(req, timeout=90).read().decode("utf-8")
                        break
                    except Exception:
                        time.sleep(2.0 * (attempt + 1))
                if data is None:
                    raise RuntimeError(f"IRSA IBE search timed out for {base} ({jlo:.1f}..{jhi:.1f})")
                if len(data.strip().splitlines()) > 1:
                    dfs_w.append(pd.read_csv(io.StringIO(data)))
            df_cat = pd.concat(dfs_w, ignore_index=True).drop_duplicates(
                subset=["filefracday", "field", "ccdid", "qid", "filtercode"]
            )
            df_cat.to_csv(ibe_csv, index=False)
        df = pd.read_csv(ibe_csv)
        sub = df[(df["filtercode"] == t["filtercode"]) & (df["field"].isin(t["fields"])) & (df["infobits"] == 0)].copy()

        nq, np_, ns = t["max_n"]
        q_df = sub[(sub["obsjd"] >= t["q_jd"][0]) & (sub["obsjd"] <= t["q_jd"][1])].sort_values("obsjd").head(nq)
        p_df = sub[(sub["obsjd"] >= t["pre_jd"][0]) & (sub["obsjd"] <= t["pre_jd"][1])].sort_values("obsjd").head(np_)
        s_df = sub[(sub["obsjd"] >= t["sn_jd"][0]) & (sub["obsjd"] <= t["sn_jd"][1])].sort_values("obsjd").head(ns)

        # Prefix matching existing cached filenames in .tmp/vetting/fits2/ when present
        cache_key = t["iau_name"] if t["key"] in ("SN2019mge_r", "SN2019ewb_r", "SN2020ykb_g") else t["key"]
        for tag, dsub, suf in [
            ("sci", q_df.head(4), "sciimg.fits"),
            ("q", q_df, "scimrefdiffimg.fits.fz"),
            ("pre", p_df, "scimrefdiffimg.fits.fz"),
            ("sn", s_df, "scimrefdiffimg.fits.fz"),
        ]:
            paths = []
            for _, r in dsub.iterrows():
                ext = "fits" if suf == "sciimg.fits" else "diff.fits.fz"
                fn = os.path.join(cache_dir, "fits2", f"{cache_key}_{tag}_{int(r['filefracday'])}_{int(r['field'])}_{t['filtercode']}.{ext}")
                p = fetch_cutout(r, t["ra_deg"], t["dec_deg"], suf, fn)
                if p:
                    paths.append(p)
            coadd, med_coadd, n_img, dx_wcs, dy_wcs = align_and_coadd_fits(paths, t["ra_deg"], t["dec_deg"])
            if coadd is not None:
                npz_payload[f"{t['key']}_{tag}_img"] = coadd
                npz_payload[f"{t['key']}_{tag}_meta"] = np.array([n_img, dx_wcs, dy_wcs], dtype=np.float64)
                if tag == "pre" and t["key"] in ("SN2019mge_r", "SN2019ewb_r"):
                    npz_payload[f"{t['key']}_{tag}_med_img"] = med_coadd
                    npz_payload[f"{t['key']}_{tag}_med_meta"] = np.array([n_img, dx_wcs, dy_wcs], dtype=np.float64)

    np.savez_compressed(stamps_npz, **npz_payload)

    def extract_epoch_phot(dsub, target, prefix, out_csv, half=20, ann_lo=10, ann_hi=18):
        rows = []
        for _, r in dsub.iterrows():
            ffd = str(int(r["filefracday"]))
            fc = str(r["filtercode"])
            fn = os.path.join(cache_dir, "fits2", f"{prefix}_{ffd}_{int(r['field'])}_{fc}.diff.fits.fz")
            p = fetch_cutout(r, target["ra_deg"], target["dec_deg"], "scimrefdiffimg.fits.fz", fn)
            if not p:
                continue
            with fits.open(p) as hdul:
                hdu = hdul[1] if (len(hdul) > 1 and hdul[1].data is not None) else hdul[0]
                data = np.array(hdu.data, dtype=np.float64)
                hdr = hdu.header
                x, y = WCS(hdr).world_to_pixel_values(target["ra_deg"], target["dec_deg"])
                ix, iy = int(round(float(x))), int(round(float(y)))
                if ix - half < 0 or iy - half < 0 or ix + half + 1 > data.shape[1] or iy + half + 1 > data.shape[0]:
                    continue
                cut = data[iy - half:iy + half + 1, ix - half:ix + half + 1]
                yy, xx = np.ogrid[-half:half + 1, -half:half + 1]
                ap = (xx ** 2 + yy ** 2 <= 2.5 ** 2)
                ann = (xx ** 2 + yy ** 2 >= ann_lo ** 2) & (xx ** 2 + yy ** 2 <= ann_hi ** 2)
                bg = float(np.nanmedian(cut[ann]))
                rms = float(1.4826 * np.nanmedian(np.abs(cut[ann] - bg)))
                ap_sum = float(np.nansum(cut[ap] - bg))
                ap_err = float(rms * np.sqrt(np.sum(np.isfinite(cut[ap]))))
                zp = hdr.get("MAGZP", np.nan)
                f_n = ap_sum * 10.0 ** (-0.4 * zp) * 1e9 if np.isfinite(zp) else np.nan
                ef_n = ap_err * 10.0 ** (-0.4 * zp) * 1e9 if np.isfinite(zp) else np.nan
                rec = {
                    "dt_d": round(float(r["obsjd"] - target["t0_jd"]), 3),
                    "jd": round(float(r["obsjd"]), 4),
                    "filter": fc,
                    "field": int(r["field"]),
                }
                if "seeing" in r and np.isfinite(r["seeing"]):
                    rec["seeing"] = round(float(r["seeing"]), 2)
                if "infobits" in r and out_csv == ykb_lc_csv:
                    rec["infobits"] = int(r["infobits"])
                rec.update({"ap_snr": round(ap_sum / ap_err, 2), "flux_nMgy": round(f_n, 3), "eflux_nMgy": round(ef_n, 3)})
                rows.append(rec)
        pd.DataFrame(rows).to_csv(out_csv, index=False)

    # SN 2020ykb epoch-by-epoch diff-image photometry across [-16, +2.5] d (fields 253 & 254)
    t_ykb = [t for t in TARGETS if t["key"] == "SN2020ykb_g"][0]
    df_y = pd.read_csv(os.path.join(cache_dir, "SN2020ykb_ibe.csv"))
    sub_y = df_y[(df_y["obsjd"] - t_ykb["t0_jd"] >= -16.0) & (df_y["obsjd"] - t_ykb["t0_jd"] <= 2.5) & (df_y["field"].isin([253, 254]))].sort_values("obsjd")
    extract_epoch_phot(sub_y, t_ykb, "SN2020ykb_all", ykb_lc_csv, half=15, ann_lo=8, ann_hi=14)

    # SN 2019mge [-42, +5] d zr epoch photometry & SN 2019ewb 25 pre_jd seeing/dipole epochs
    if mge_lc_csv:
        t_mge = [t for t in TARGETS if t["key"] == "SN2019mge_r"][0]
        df_m = pd.read_csv(os.path.join(cache_dir, "SN2019mge_ibe.csv"))
        sub_m = df_m[(df_m["filtercode"] == "zr") & (df_m["field"].isin(t_mge["fields"])) & (df_m["infobits"] == 0) &
                     (df_m["obsjd"] >= t_mge["t0_jd"] - 42.0) & (df_m["obsjd"] <= t_mge["t0_jd"] + 5.0)].sort_values("obsjd")
        extract_epoch_phot(sub_m, t_mge, "SN2019mge_ep", mge_lc_csv, half=20, ann_lo=10, ann_hi=18)
    if ewb_ep_csv:
        t_ewb = [t for t in TARGETS if t["key"] == "SN2019ewb_r"][0]
        df_e = pd.read_csv(os.path.join(cache_dir, "SN2019ewb_ibe.csv"))
        sub_e = df_e[(df_e["filtercode"] == "zr") & (df_e["field"].isin(t_ewb["fields"])) & (df_e["infobits"] == 0) &
                     (df_e["obsjd"] >= t_ewb["pre_jd"][0]) & (df_e["obsjd"] <= t_ewb["pre_jd"][1])].sort_values("obsjd").head(25)
        extract_epoch_phot(sub_e, t_ewb, "SN2019ewb_ep", ewb_ep_csv, half=20, ann_lo=10, ann_hi=18)


def fit_sn2020ykb_lc_models(df_ykb: pd.DataFrame) -> dict:
    """Quantitative model comparison on SN 2020ykb clean [-15, +2] d diff-img photometry."""
    cl = df_ykb[df_ykb["infobits"] == 0].copy()
    t = cl["dt_d"].values.astype(float)
    f = cl["flux_nMgy"].values.astype(float)
    ef = cl["eflux_nMgy"].values.astype(float)
    is_r = (cl["filter"].values == "zr").astype(float)
    n_pts = len(t)

    def loss_fb(p):
        A, t0, cr = p
        if A <= 0 or not (-16.0 < t0 < 0.8) or not (0.5 <= cr <= 2.5):
            return 1e12
        mod = A * (np.maximum(0.0, t - t0) ** 2) * np.where(is_r > 0.5, cr, 1.0)
        return float(np.sum(((f - mod) / ef) ** 2))

    def loss_pl(p):
        A, t0, n, cr = p
        if A <= 0 or not (-16.0 < t0 < 0.8) or not (0.5 <= n <= 4.0) or not (0.5 <= cr <= 2.5):
            return 1e12
        mod = A * (np.maximum(0.0, t - t0) ** n) * np.where(is_r > 0.5, cr, 1.0)
        return float(np.sum(((f - mod) / ef) ** 2))

    def loss_sh(p, n_pow=2.0):
        Fs, ts, A, tsn, cr = p
        if Fs < 0 or A <= 0 or not (-12.0 < ts < -4.0) or not (-2.0 < tsn < 0.9) or not (0.5 <= cr <= 2.5):
            return 1e12
        base = np.where(t >= ts, Fs, 0.0) + A * (np.maximum(0.0, t - tsn) ** n_pow)
        mod = base * np.where(is_r > 0.5, cr, 1.0)
        return float(np.sum(((f - mod) / ef) ** 2))

    b_fb = min((minimize(loss_fb, [0.5, t0i, 1.15], method="Nelder-Mead", options={"maxiter": 5000})
                for t0i in np.linspace(-13.0, -1.0, 15)), key=lambda r: r.fun)
    b_pl = min((minimize(loss_pl, [1.0, t0i, ni, 1.15], method="Nelder-Mead", options={"maxiter": 6000})
                for t0i in np.linspace(-13.0, -2.0, 12) for ni in [1.0, 2.0, 3.0]), key=lambda r: r.fun)
    b_sh2 = min((minimize(lambda p: loss_sh(p, 2.0), [2.2, tsi, 1.5, tsni, 1.15], method="Nelder-Mead", options={"maxiter": 8000})
                 for tsi in [-9.5, -8.5] for tsni in [-1.5, -0.5, 0.0]), key=lambda r: r.fun)
    b_sh1 = min((minimize(lambda p: loss_sh(p, 1.0), [2.2, tsi, 6.0, tsni, 1.15], method="Nelder-Mead", options={"maxiter": 8000})
                 for tsi in [-9.5, -8.5] for tsni in [-1.0, -0.2, 0.2]), key=lambda r: r.fun)

    def rec(res, k):
        c2 = float(res.fun)
        dof = int(n_pts - k)
        return {"chi2": round(c2, 2), "dof": dof, "chi2_red": round(c2 / dof, 2),
                "bic": round(c2 + k * float(np.log(n_pts)), 2),
                "params": [round(float(x), 3) for x in res.x]}

    # Also zg-only check (N=14, zero bandpass color systematics)
    mg = cl["filter"].values == "zg"
    tg, fg, efg = t[mg], f[mg], ef[mg]
    def l_pl_g(p):
        A, t0, n = p
        if A <= 0 or not (-16.0 < t0 < 0.8) or not (0.5 <= n <= 4.0): return 1e12
        return float(np.sum(((fg - A * np.maximum(0.0, tg - t0) ** n) / efg) ** 2))
    def l_sh_g(p):
        Fs, ts, A, tsn = p
        if Fs < 0 or A <= 0 or not (-12.0 < ts < -4.0) or not (-2.0 < tsn < 0.9): return 1e12
        return float(np.sum(((fg - (np.where(tg >= ts, Fs, 0.0) + A * np.maximum(0.0, tg - tsn) ** 2)) / efg) ** 2))
    gp = min((minimize(l_pl_g, [1.0, t0i, ni], method="Nelder-Mead") for t0i in np.linspace(-13, -2, 12) for ni in [1.5, 2.5, 3.5]), key=lambda r: r.fun)
    gs = min((minimize(l_sh_g, [2.2, -9.0, 2.0, tsni], method="Nelder-Mead") for tsni in [-1.5, -0.5, 0.0]), key=lambda r: r.fun)
    bic_pl_g = round(float(gp.fun) + 3 * float(np.log(len(tg))), 2)
    bic_sh_g = round(float(gs.fun) + 4 * float(np.log(len(tg))), 2)

    r_fb, r_pl, r_sh2, r_sh1 = rec(b_fb, 3), rec(b_pl, 4), rec(b_sh2, 5), rec(b_sh1, 5)
    return {
        "n_epochs_gr": n_pts,
        "single_fireball_n2_band_scaled": r_fb,
        "single_free_powerlaw_band_scaled": r_pl,
        "shelf_plus_n2_rise_band_scaled": r_sh2,
        "shelf_plus_n1_rise_band_scaled": r_sh1,
        "delta_bic_shelf_n2_vs_free_pl": round(r_sh2["bic"] - r_pl["bic"], 2),
        "delta_bic_shelf_n1_vs_free_pl": round(r_sh1["bic"] - r_pl["bic"], 2),
        "zg_only_n_epochs": int(len(tg)),
        "zg_only_free_pl_chi2": round(float(gp.fun), 2),
        "zg_only_free_pl_bic": bic_pl_g,
        "zg_only_shelf_n2_chi2": round(float(gs.fun), 2),
        "zg_only_shelf_n2_bic": bic_sh_g,
        "zg_only_delta_bic": round(bic_sh_g - bic_pl_g, 2),
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_base = os.path.dirname(script_dir)

    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default=default_base, help="Submission root directory containing code/, data/, results/")
    ap.add_argument("--cache-dir", default=os.path.join(os.path.dirname(default_base), ".tmp", "vetting"), help="Local FITS cache directory")
    ap.add_argument("--refetch", action="store_true", help="Rebuild stamps from IRSA IBE FITS cutouts")
    args = ap.parse_args()

    data_dir = os.path.join(args.base_dir, "data")
    res_dir = os.path.join(args.base_dir, "results")
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(res_dir, exist_ok=True)

    stamps_npz = os.path.join(data_dir, "b23_diffimg_stamps.npz")
    ykb_lc_csv = os.path.join(data_dir, "sn2020ykb_diffimg_lc.csv")
    mge_lc_csv = os.path.join(data_dir, "sn2019mge_diffimg_lc.csv")
    ewb_ep_csv = os.path.join(data_dir, "sn2019ewb_diffimg_epochs.csv")

    if args.refetch or not os.path.exists(stamps_npz) or not os.path.exists(ykb_lc_csv):
        print(f"[Vetting] Building coadded ZTF difference-image stamps from IRSA IBE / cache ({args.cache_dir})...")
        rebuild_from_irsa(args.cache_dir, stamps_npz, ykb_lc_csv, mge_lc_csv=mge_lc_csv, ewb_ep_csv=ewb_ep_csv)

    npz = np.load(stamps_npz)
    rows = []
    summary_dict = {}

    for t in TARGETS:
        k = t["key"]
        rec = {
            "key": k,
            "iau_name": t["iau_name"],
            "ztf_short": t["ztf_short"],
            "subtype": t["subtype"],
            "filter": t["filtercode"],
            "fields": "+".join(str(x) for x in t["fields"]),
            "verdict": t["verdict"],
        }
        panel_stats = {}
        for tag in ("sci", "q", "pre", "sn"):
            img_k = f"{k}_{tag}_img"
            meta_k = f"{k}_{tag}_meta"
            if img_k in npz:
                img = npz[img_k].astype(np.float64)
                n_img, dx_wcs, dy_wcs = npz[meta_k]
                st = measure_stamp_stats(img, half=20, dx_wcs=float(dx_wcs), dy_wcs=float(dy_wcs))
                st["n_img"] = int(round(n_img))
                panel_stats[tag] = st
                rec[f"{tag}_n"] = st["n_img"]
                rec[f"{tag}_ap_snr"] = st["ap_snr"]
                rec[f"{tag}_pk_snr"] = st["pk_snr"]
                rec[f"{tag}_wide_min"] = st["wide_min"]
                rec[f"{tag}_wide_pk"] = st["wide_pk"]
                rec[f"{tag}_off_arcsec"] = st["off_arcsec"]
        # Relative offset between pre-bump centroid and SN peak centroid
        if "pre" in panel_stats and "sn" in panel_stats:
            p, s = panel_stats["pre"], panel_stats["sn"]
            if np.isfinite(p["cx"]) and np.isfinite(s["cx"]):
                rel = float(np.hypot(p["cx"] - s["cx"], p["cy"] - s["cy"]) * 1.012)
                rec["pre_to_sn_arcsec"] = round(rel, 2)
            else:
                rec["pre_to_sn_arcsec"] = np.nan
        rows.append(rec)
        summary_dict[k] = {
            **rec,
            "summary": t["summary"],
        }

    df_out = pd.DataFrame(rows)
    out_csv = os.path.join(res_dir, "b23_diffimg_vetting.csv")
    out_json = os.path.join(res_dir, "b23_diffimg_vetting.json")
    df_out.to_csv(out_csv, index=False)

    # Also summarize SN 2020ykb pre-vs-post-EED photometry
    df_ykb = pd.read_csv(ykb_lc_csv)
    clean_y = df_ykb[df_ykb["infobits"] == 0]
    def ivw_mean(d):
        w = 1.0 / (d["eflux_nMgy"].values ** 2)
        m = float(np.sum(w * d["flux_nMgy"].values) / np.sum(w))
        s = float(np.sqrt(1.0 / np.sum(w)))
        return {"n_exp": int(len(d)), "flux_nMgy": round(m, 2), "err_nMgy": round(s, 2), "snr": round(m / s, 2)}

    ykb_g = ivw_mean(clean_y[(clean_y["dt_d"] >= -8.5) & (clean_y["dt_d"] <= -3.5) & (clean_y["filter"] == "zg")])
    ykb_r = ivw_mean(clean_y[(clean_y["dt_d"] >= -8.5) & (clean_y["dt_d"] <= -3.5) & (clean_y["filter"] == "zr")])
    dm_ykb, ebv_ykb = 38.142, 0.0291
    master_csv = os.path.join(data_dir, "master_sn_catalog.csv")
    if os.path.exists(master_csv):
        mcat = pd.read_csv(master_csv)
        my = mcat[mcat["iau_name"] == "SN2020ykb"]
        if len(my) > 0:
            dm_ykb = float(my.iloc[0]["dm_planck18"])
            ebv_ykb = float(my.iloc[0]["ebv_sf11"])
    fg0 = ykb_g["flux_nMgy"] * (10.0 ** (0.4 * 3.793 * ebv_ykb))
    fr0 = ykb_r["flux_nMgy"] * (10.0 ** (0.4 * 2.585 * ebv_ykb))
    Mg0 = float(22.5 - 2.5 * np.log10(fg0) - dm_ykb)
    Mr0 = float(22.5 - 2.5 * np.log10(fr0) - dm_ykb)
    eMg = float(1.0857 * ykb_g["err_nMgy"] / ykb_g["flux_nMgy"])
    eMr = float(1.0857 * ykb_r["err_nMgy"] / ykb_r["flux_nMgy"])
    gr0 = Mg0 - Mr0
    egr0 = float(np.hypot(eMg, eMr))

    ykb_epochs = {
        "baseline_m15_to_m10d": ivw_mean(clean_y[(clean_y["dt_d"] >= -15.5) & (clean_y["dt_d"] <= -9.5)]),
        "pre_shelf_m8_to_m4d_all": ivw_mean(clean_y[(clean_y["dt_d"] >= -8.5) & (clean_y["dt_d"] <= -3.5)]),
        "pre_shelf_m8_to_m4d_g": ykb_g,
        "pre_shelf_m8_to_m4d_r": ykb_r,
        "pre_shelf_m8_to_m4d_phot": {
            "M_g_extcorr": round(Mg0, 2), "err_M_g": round(eMg, 2),
            "M_r_extcorr": round(Mr0, 2), "err_M_r": round(eMr, 2),
            "g_minus_r_0": round(gr0, 2), "err_g_minus_r_0": round(egr0, 2),
        },
        "at_eed_m0p1_to_0d": ivw_mean(clean_y[(clean_y["dt_d"] >= -0.5) & (clean_y["dt_d"] <= 0.2)]),
        "post_eed_p0p9_to_p2d": ivw_mean(clean_y[(clean_y["dt_d"] >= 0.5) & (clean_y["dt_d"] <= 2.2)]),
    }

    ykb_lc_models = fit_sn2020ykb_lc_models(df_ykb)

    # Extra epoch-level & median-coadd diagnostics for SN 2019mge and SN 2019ewb
    mge_robust = {}
    mge_lc_csv = os.path.join(data_dir, "sn2019mge_diffimg_lc.csv")
    if os.path.exists(mge_lc_csv):
        dm = pd.read_csv(mge_lc_csv)
        t_mge_cfg = [t for t in TARGETS if t["key"] == "SN2019mge_r"][0]
        mb = dm[(dm["jd"] >= t_mge_cfg["pre_jd"][0]) & (dm["jd"] <= t_mge_cfg["pre_jd"][1])].head(25)
        r_see, p_see = stats.pearsonr(mb["seeing"].values, mb["ap_snr"].values)
        mge_robust = {
            "bump_25img_n_positive": int((mb["ap_snr"] > 0).sum()),
            "bump_25img_n_ge_2sigma": int((mb["ap_snr"] >= 2.0).sum()),
            "bump_seeing_range_arcsec": [round(float(mb["seeing"].min()), 2), round(float(mb["seeing"].max()), 2)],
            "bump_seeing_pearson_r": round(float(r_see), 3),
            "bump_seeing_pearson_p": round(float(p_see), 4),
            "epoch_bins": {},
        }
        for lbl, lo, hi in [("m42_to_m30d", -42, -30), ("m30_to_m20d", -30, -20),
                            ("m20_to_m10d", -20, -10), ("m10_to_m1d", -10, -1),
                            ("m5p6_to_m4p5d_dip", -5.8, -4.4), ("p0_to_p5d", -0.5, 5)]:
            sub = dm[(dm["dt_d"] >= lo) & (dm["dt_d"] < hi)]
            if len(sub) > 0:
                mge_robust["epoch_bins"][lbl] = ivw_mean(sub)
        if "SN2019mge_r_pre_med_img" in npz:
            ms = measure_stamp_stats(npz["SN2019mge_r_pre_med_img"].astype(np.float64), half=20)
            mge_robust["median_coadd_25img"] = {
                "ap_snr": ms["ap_snr"], "pk_snr": ms["pk_snr"],
                "wide_min": ms["wide_min"], "wide_pk": ms["wide_pk"],
            }

    ewb_seeing = {}
    ewb_ep_csv = os.path.join(data_dir, "sn2019ewb_diffimg_epochs.csv")
    if os.path.exists(ewb_ep_csv):
        de = pd.read_csv(ewb_ep_csv)
        rp, pp = stats.pearsonr(de["seeing"].values, de["ap_snr"].values)
        rs, ps = stats.spearmanr(de["seeing"].values, de["ap_snr"].values)
        ewb_seeing = {
            "n_epochs": int(len(de)),
            "seeing_range_arcsec": [round(float(de["seeing"].min()), 2), round(float(de["seeing"].max()), 2)],
            "seeing_median_arcsec": round(float(de["seeing"].median()), 2),
            "seeing_pearson_r": round(float(rp), 3),
            "seeing_pearson_p": round(float(pp), 4),
            "seeing_spearman_rho": round(float(rs), 3),
            "seeing_spearman_p": round(float(ps), 4),
            "good_seeing_lt2p5_n": int((de["seeing"] < 2.5).sum()),
            "good_seeing_lt2p5_mean_ap_snr": round(float(de[de["seeing"] < 2.5]["ap_snr"].mean()), 2),
            "poor_seeing_ge2p5_n": int((de["seeing"] >= 2.5).sum()),
            "poor_seeing_ge2p5_mean_ap_snr": round(float(de[de["seeing"] >= 2.5]["ap_snr"].mean()), 2),
        }
        if "SN2019ewb_r_pre_med_img" in npz:
            es = measure_stamp_stats(npz["SN2019ewb_r_pre_med_img"].astype(np.float64), half=20)
            ewb_seeing["median_coadd_25img"] = {
                "ap_snr": es["ap_snr"], "pk_snr": es["pk_snr"],
                "wide_min": es["wide_min"], "wide_pk": es["wide_pk"],
            }

    with open(out_json, "w") as f:
        json.dump({
            "targets": summary_dict,
            "sn2019mge_robustness": mge_robust,
            "sn2019ewb_seeing_dipole_test": ewb_seeing,
            "sn2020ykb_diffimg_lc_summary": ykb_epochs,
            "sn2020ykb_lc_model_comparison": ykb_lc_models,
        }, f, indent=2)

    print("=== B23 ZTF DIFFERENCE-IMAGE VETTING SUMMARY ===")
    print(df_out[["key", "fields", "q_n", "q_ap_snr", "pre_n", "pre_ap_snr", "pre_pk_snr",
                  "pre_wide_min", "pre_wide_pk", "pre_off_arcsec", "sn_off_arcsec",
                  "pre_to_sn_arcsec", "verdict"]].to_string(index=False))
    print("\n=== SN 2019mge ROBUSTNESS & SN 2019ewb SEEING TEST ===")
    print("SN 2019mge:", json.dumps(mge_robust, indent=2))
    print("SN 2019ewb:", json.dumps(ewb_seeing, indent=2))
    print("\n=== SN 2020ykb DIFF-IMAGE LIGHT CURVE & MODEL COMPARISON ===")
    print(json.dumps({"phot": ykb_epochs, "models": ykb_lc_models}, indent=2))


if __name__ == "__main__":
    main()
