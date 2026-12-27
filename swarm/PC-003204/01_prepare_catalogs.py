#!/usr/bin/env python3
"""
Step 1: Build verified, differential-reddening-corrected, proper-motion-cleaned,
verticalized spectroscopic + photometric catalogs for NGC 1866 and NGC 1856.

Data sources:
  - Spectroscopy: Kamann et al. (2025, MNRAS 542, 2768; VizieR J/MNRAS/542/2768)
  - Photometry & astrometry: Niederhofer et al. (2024, A&A 689, A162; VizieR J/A+A/689/A162)
  - Isochrones & WFC3 BCs: MIST v1.2 (Choi et al. 2016; Dotter 2016)

CRITICAL CATALOG FIX VERIFIED EMPIRICALLY:
  In J/MNRAS/542/2768, column N24Id is 0-indexed (0..N-1), whereas VizieR
  J/A+A/689/A162 column Id is 1-indexed (1..N), so exact matching requires
  Id == N24Id + 1 (verified via Teff-F438W, RGB cool-star colours, and Be MSTO positions).
"""

import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.interpolate import interp1d

RAW_DIR = "./.tmp/PC-003204/data"
MIST_DIR = "./.tmp/PC-003204/mist/extracted"
OUT_DIR = "./submission/PC-003204/data"
os.makedirs(OUT_DIR, exist_ok=True)


def read_vizier_tsv(path):
    df = pd.read_csv(path, sep="\t", comment="#", skip_blank_lines=True, low_memory=False)
    df = df.iloc[2:].reset_index(drop=True)
    str_cols = {"sp", "FileName", "Success", "origin", "Be", "shell"}
    for c in df.columns:
        if c not in str_cols:
            df[c] = pd.to_numeric(df[c].astype(str).str.strip(), errors="coerce")
        else:
            df[c] = df[c].astype(str).str.strip()
    return df


def compute_mist_extinction_coeffs():
    """Derive exact HST/WFC3 extinction ratios A_lambda / A_V at Teff=10000 K, logg=4.0, [Fe/H]=-0.375 from MIST BC tables."""
    ratios = {}
    for feh_file in ["fehm025.HST_WFC3", "fehm050.HST_WFC3"]:
        path = os.path.join(MIST_DIR, "bc", feh_file)
        with open(path) as f:
            header = None
            rows = []
            for line in f:
                if line.startswith("#") and "WFC3_UVIS_F336W" in line:
                    header = line.lstrip("#").split()
                elif not line.startswith("#") and line.strip():
                    parts = line.split()
                    teff = float(parts[0])
                    logg = float(parts[1])
                    av = float(parts[3])
                    if abs(teff - 10000.0) < 1e-3 and abs(logg - 4.0) < 1e-3 and av in (0.0, 0.5, 1.0):
                        rows.append((av, parts))
        idx = {k: header.index(k) for k in ["WFC3_UVIS_F336W", "WFC3_UVIS_F438W", "WFC3_UVIS_F555W", "WFC3_UVIS_F814W"]}
        by_av = {av: p for av, p in rows}
        # Note: BC(Av) = BC(0) - A_lambda, so A_lambda / A_V = -(BC(Av) - BC(0)) / Av
        for b, col_i in idx.items():
            short = b.split("_")[-1]
            a_over_av = -(float(by_av[1.0][col_i]) - float(by_av[0.0][col_i])) / 1.0
            ratios.setdefault(short, []).append(a_over_av)
    a_over_av = {k: float(np.mean(v)) for k, v in ratios.items()}
    a_over_ebv = {k: 3.1 * v for k, v in a_over_av.items()}
    return a_over_av, a_over_ebv


def load_mist_isochrone_mass_map(log_age, dm, av, a_over_av):
    """Interpolate MIST v1.2 vvcrit=0.0 & 0.4 isochrones at [Fe/H]=-0.375 (mean of -0.25 and -0.50) to map F438W -> M_init, R, Teff, V_crit."""
    iso_dfs = {}
    for vv in ["0.0", "0.4"]:
        parts_feh = []
        for feh_str in ["m0.25", "m0.50"]:
            fn = os.path.join(
                MIST_DIR, f"iso_{vv}", f"MIST_v1.2_vvcrit{vv}_HST_WFC3",
                f"MIST_v1.2_feh_{feh_str}_afe_p0.0_vvcrit{vv}_HST_WFC3.iso.cmd"
            )
            with open(fn) as f:
                cols = None
                data = []
                for line in f:
                    if line.startswith("# EEP"):
                        cols = line.lstrip("#").split()
                    elif not line.startswith("#") and line.strip():
                        vals = line.split()
                        if abs(float(vals[1]) - log_age) < 1e-4:
                            data.append([float(x) for x in vals])
            df = pd.DataFrame(data, columns=cols)
            # Restrict to MS (phase == 0.0)
            ms = df[df["phase"] == 0.0].copy()
            ms["F336W_app"] = ms["WFC3_UVIS_F336W"] + dm + av * a_over_av["F336W"]
            ms["F438W_app"] = ms["WFC3_UVIS_F438W"] + dm + av * a_over_av["F438W"]
            ms["F814W_app"] = ms["WFC3_UVIS_F814W"] + dm + av * a_over_av["F814W"]
            # Compute R / Rsun from log_L and log_Teff: L = 4pi R^2 sigma T^4 -> logR = 0.5*logL - 2*(logT - logT_sun)
            logT_sun = np.log10(5772.0)
            ms["R_rsun"] = 10.0 ** (0.5 * ms["log_L"] - 2.0 * (ms["log_Teff"] - logT_sun))
            # Roche critical equatorial velocity: V_crit = sqrt(2/3 * G M / R_pol) = 436.7 * sqrt(2/3 * M / R) km/s
            ms["V_crit_roche"] = 436.73 * np.sqrt((2.0 / 3.0) * ms["star_mass"] / ms["R_rsun"])
            parts_feh.append(ms)
        # Average the -0.25 and -0.50 tracks on a common initial_mass grid
        m_min = max(parts_feh[0]["initial_mass"].min(), parts_feh[1]["initial_mass"].min())
        m_max = min(parts_feh[0]["initial_mass"].max(), parts_feh[1]["initial_mass"].max())
        m_grid = np.linspace(max(0.8, m_min), m_max, 400)
        out = pd.DataFrame({"initial_mass": m_grid})
        for col in ["star_mass", "F336W_app", "F438W_app", "F814W_app", "log_Teff", "log_g", "log_L", "R_rsun", "V_crit_roche"]:
            v0 = np.interp(m_grid, parts_feh[0]["initial_mass"], parts_feh[0][col])
            v1 = np.interp(m_grid, parts_feh[1]["initial_mass"], parts_feh[1][col])
            out[col] = 0.5 * (v0 + v1)
        iso_dfs[vv] = out
    return iso_dfs


def sigma_clip_median(arr, sigma=2.5, niter=5):
    x = arr[np.isfinite(arr)]
    if len(x) == 0:
        return np.nan
    for _ in range(niter):
        med = np.median(x)
        mad = 1.4826 * np.median(np.abs(x - med))
        if mad < 1e-6:
            break
        keep = np.abs(x - med) <= sigma * mad
        if keep.sum() == len(x) or keep.sum() < 3:
            break
        x = x[keep]
    return float(np.median(x))


def process_cluster(cl, pre, log_age, dm, av, a_over_av, a_over_ebv, sig_pm_int=0.01):
    spec = read_vizier_tsv(os.path.join(RAW_DIR, f"kamann25_{cl}.tsv"))
    pm = read_vizier_tsv(os.path.join(RAW_DIR, f"n24_{pre}_pm.tsv"))
    wu = read_vizier_tsv(os.path.join(RAW_DIR, f"n24_{pre}wu1.tsv"))
    wb = read_vizier_tsv(os.path.join(RAW_DIR, f"n24_{pre}wb1.tsv"))
    wv = read_vizier_tsv(os.path.join(RAW_DIR, f"n24_{pre}wv1.tsv"))
    wi = read_vizier_tsv(os.path.join(RAW_DIR, f"n24_{pre}wi1.tsv"))

    phot = pm.merge(wu[["Id", "F336W", "rms", "qfit"]].rename(columns={"rms": "e_F336W", "qfit": "q_F336W"}), on="Id", how="outer")
    phot = phot.merge(wb[["Id", "F438W", "rms", "qfit"]].rename(columns={"rms": "e_F438W", "qfit": "q_F438W"}), on="Id", how="outer")
    phot = phot.merge(wv[["Id", "F555W", "rms", "qfit"]].rename(columns={"rms": "e_F555W", "qfit": "q_F555W"}), on="Id", how="outer")
    phot = phot.merge(wi[["Id", "F814W", "rms", "qfit"]].rename(columns={"rms": "e_F814W", "qfit": "q_F814W"}), on="Id", how="outer")

    # Proper motion membership (Kamann+2025 Sec 2.3)
    phot["pm_r"] = np.hypot(phot["pmRAc"], phot["pmDEc"])
    phot["pm_e_star"] = 0.5 * (phot["e_pmRAc"] + phot["e_pmDEc"])
    valid_pm = phot["pm_r"].notna() & phot["pm_e_star"].notna() & phot["F814W"].notna()
    bins_i = np.arange(16.0, 24.5, 0.5)
    mids, meds = [], []
    for lo, hi in zip(bins_i[:-1], bins_i[1:]):
        s = phot.loc[valid_pm & (phot["F814W"] >= lo) & (phot["F814W"] < hi), "pm_e_star"]
        if len(s) >= 20:
            mids.append(0.5 * (lo + hi))
            meds.append(np.median(s))
    pm_err_fn = interp1d(mids, meds, bounds_error=False, fill_value=(meds[0], meds[-1]))
    sig_err_bin = pm_err_fn(phot["F814W"].fillna(20.0))
    phot["pm_sig_tot"] = np.hypot(sig_pm_int, sig_err_bin)
    phot["pm_member"] = valid_pm & (phot["pm_r"] <= 2.5 * phot["pm_sig_tot"])

    # Cluster center from bright PM members
    bright_mem = phot[phot["pm_member"] & (phot["F814W"] < 20.5) & phot["RA_ICRS"].notna()]
    ra0 = float(np.median(bright_mem["RA_ICRS"]))
    de0 = float(np.median(bright_mem["DE_ICRS"]))
    cosd = np.cos(np.deg2rad(de0))
    phot["dx_arcsec"] = (phot["RA_ICRS"] - ra0) * cosd * 3600.0
    phot["dy_arcsec"] = (phot["DE_ICRS"] - de0) * 3600.0
    phot["r_arcsec"] = np.hypot(phot["dx_arcsec"], phot["dy_arcsec"])

    # Multi-band differential reddening correction (Milone+2023b / Kamann+2025 Sec 2.3)
    f814_lo, f814_hi = (19.6, 22.3) if cl == "ngc1866" else (20.2, 22.6)
    ref_mask = (
        phot["pm_member"]
        & phot["F336W"].notna() & phot["F438W"].notna() & phot["F555W"].notna() & phot["F814W"].notna()
        & (phot["F814W"] >= f814_lo) & (phot["F814W"] <= f814_hi)
        & (phot["q_F336W"] > 0.9) & (phot["q_F438W"] > 0.9) & (phot["q_F814W"] > 0.9)
        & ((phot["F438W"] - phot["F814W"]) < 1.2) & ((phot["F438W"] - phot["F814W"]) > -0.2)
    )
    f336 = phot["F336W"].values.copy()
    f438 = phot["F438W"].values.copy()
    f555 = phot["F555W"].values.copy()
    f814 = phot["F814W"].values.copy()
    dEBV_cum = np.zeros(len(phot))
    for _it in range(2):
        ref_idx = np.where(ref_mask.values)[0]
        bands = [("F336W", f336), ("F438W", f438), ("F555W", f555)]
        ridgelines = {}
        ref_y = f814[ref_idx]
        ebins = np.arange(f814_lo, f814_hi + 0.01, 0.2)
        for bname, barr in bands:
            col = barr[ref_idx] - ref_y
            xm, ym = [], []
            for lo, hi in zip(ebins[:-1], ebins[1:]):
                sel = (ref_y >= lo) & (ref_y < hi)
                if sel.sum() >= 15:
                    csub = col[sel]
                    med = sigma_clip_median(csub, sigma=2.0)
                    csub2 = csub[csub < med + 0.15]
                    if len(csub2) >= 10:
                        xm.append(0.5 * (lo + hi))
                        ym.append(sigma_clip_median(csub2, sigma=2.0))
            ridgelines[bname] = interp1d(xm, ym, kind="cubic", bounds_error=False, fill_value="extrapolate")
        num = np.zeros(len(ref_idx))
        den = np.zeros(len(ref_idx))
        eps = 0.05
        for bname, barr in bands:
            col_obs = barr[ref_idx] - ref_y
            col_r = ridgelines[bname](ref_y)
            slope = (ridgelines[bname](ref_y + eps) - ridgelines[bname](ref_y - eps)) / (2 * eps)
            k_b = (a_over_ebv[bname] - a_over_ebv["F814W"]) - slope * a_over_ebv["F814W"]
            num += k_b * (col_obs - col_r)
            den += k_b**2
        debv_ref = np.clip(num / np.maximum(den, 1e-6), -0.3, 0.3)

        xy_ref = np.column_stack([phot["dx_arcsec"].values[ref_idx], phot["dy_arcsec"].values[ref_idx]])
        xy_all = np.column_stack([phot["dx_arcsec"].values, phot["dy_arcsec"].values])
        tree = cKDTree(xy_ref)
        valid_xy = np.isfinite(xy_all[:, 0]) & np.isfinite(xy_all[:, 1])
        dists, idxs = tree.query(xy_all[valid_xy], k=76)
        debv_loc = np.zeros(len(phot))
        valid_idx = np.where(valid_xy)[0]
        is_self = dists[:, 0] < 1e-6
        nb_mat = np.where(is_self[:, None], idxs[:, 1:76], idxs[:, :75])
        vals = debv_ref[nb_mat]
        for _ in range(2):
            med = np.nanmedian(vals, axis=1, keepdims=True)
            mad = 1.4826 * np.nanmedian(np.abs(vals - med), axis=1, keepdims=True)
            mad = np.where(mad < 1e-6, 1.0, mad)
            vals = np.where(np.abs(vals - med) <= 2.5 * mad, vals, np.nan)
        debv_loc[valid_idx] = np.nanmedian(vals, axis=1)
        debv_loc -= np.nanmedian(debv_loc[ref_idx])
        dEBV_cum += debv_loc
        f336 -= a_over_ebv["F336W"] * debv_loc
        f438 -= a_over_ebv["F438W"] * debv_loc
        f555 -= a_over_ebv["F555W"] * debv_loc
        f814 -= a_over_ebv["F814W"] * debv_loc

    phot["dEBV"] = dEBV_cum
    phot["F336W_corr"] = f336
    phot["F438W_corr"] = f438
    phot["F555W_corr"] = f555
    phot["F814W_corr"] = f814
    phot["col_UB_raw"] = phot["F336W"] - phot["F438W"]
    phot["col_UB"] = phot["F336W_corr"] - phot["F438W_corr"]

    # Verticalize MS (Kamann+2025 Sec 2.3): 5th and 85th percentiles in half-overlapping 0.5 mag F438W bins
    ms_sel = (
        phot["pm_member"]
        & phot["F336W_corr"].notna() & phot["F438W_corr"].notna()
        & (phot["col_UB"] < 0.4) & (phot["col_UB"] > -1.5)
        & (phot["q_F336W"] > 0.85) & (phot["q_F438W"] > 0.85)
    )
    centers = np.arange(17.5, 22.51, 0.25)
    b_m, b_c5, b_c85 = [], [], []
    for mc in centers:
        s = phot.loc[ms_sel & (phot["F438W_corr"] >= mc - 0.25) & (phot["F438W_corr"] < mc + 0.25), "col_UB"].values
        if len(s) < 30:
            continue
        med = np.median(s)
        s = s[np.abs(s - med) <= 0.3]
        for _ in range(3):
            med = np.median(s)
            sd = np.std(s)
            if sd < 1e-5:
                break
            s = s[np.abs(s - med) <= 3.0 * sd]
        if len(s) >= 25:
            b_m.append(mc)
            b_c5.append(np.percentile(s, 5))
            b_c85.append(np.percentile(s, 85))
    c_blue_fn = interp1d(b_m, b_c5, kind="linear", bounds_error=False, fill_value="extrapolate")
    c_red_fn = interp1d(b_m, b_c85, kind="linear", bounds_error=False, fill_value="extrapolate")
    cb = c_blue_fn(phot["F438W_corr"])
    cr = c_red_fn(phot["F438W_corr"])
    phot["col_blue_fid"] = cb
    phot["col_red_fid"] = cr
    phot["Delta_UB"] = (phot["col_UB"] - cb) / np.maximum(cr - cb, 0.02)

    # Map F438W_corr -> MIST initial mass & V_crit (using vvcrit=0.0 MS sequence; store both v0 and v0.4)
    iso_dfs = load_mist_isochrone_mass_map(log_age, dm, av, a_over_av)
    for tag, vv in [("v0", "0.0"), ("v4", "0.4")]:
        iso = iso_dfs[vv].sort_values("F438W_app")
        # Keep monotonic main sequence below turnoff (find brightest F438W_app and take fainter branch)
        imin = iso["F438W_app"].idxmin()
        # In mass-sorted order, take masses up to turnoff mass
        iso_m = iso_dfs[vv].sort_values("initial_mass")
        m_to = iso_m.loc[iso_m["F438W_app"].idxmin(), "initial_mass"]
        ms_br = iso_m[iso_m["initial_mass"] <= m_to].sort_values("F438W_app")
        phot[f"M_mist_{tag}"] = np.interp(phot["F438W_corr"], ms_br["F438W_app"], ms_br["initial_mass"])
        phot[f"Vcrit_mist_{tag}"] = np.interp(phot["F438W_corr"], ms_br["F438W_app"], ms_br["V_crit_roche"])
        phot[f"R_mist_{tag}"] = np.interp(phot["F438W_corr"], ms_br["F438W_app"], ms_br["R_rsun"])

    # Join spec x phot via verified Id == N24Id + 1
    phot["N24Id_0"] = phot["Id"] - 1
    m = spec.merge(phot, left_on="N24Id", right_on="N24Id_0", how="inner")

    # Radial velocity membership (do NOT drop NaN e_Vel — use |Vel - v_med| <= 45 km/s fallback!)
    v_med = float(np.nanmedian(m.loc[m["pm_member"] & (m["Success"] == "True"), "Vel"]))
    e_vel_safe = m["e_Vel"].fillna(12.0).clip(lower=5.0, upper=20.0)
    m["rv_member"] = np.abs(m["Vel"] - v_med) <= np.maximum(35.0, 3.0 * np.hypot(5.0, e_vel_safe))

    # Clean MS spectroscopic flag: PM+RV member, Success==True, valid vsini, valid UB phot, -0.2<Delta_UB<1.2,
    # non-Be, non-shell, unbiased S/N proxy e_Teff < 500 K (verified NOT to bias against vsini<30!)
    m["is_clean_ms"] = (
        m["pm_member"] & m["rv_member"]
        & (m["Success"] == "True")
        & m["vsini"].notna()
        & m["F336W_corr"].notna() & m["F438W_corr"].notna()
        & (m["Delta_UB"] > -0.2) & (m["Delta_UB"] < 1.2)
        & (m["Be"] == "False") & (m["shell"] == "False")
        & (m["e_Teff"].notna()) & (m["e_Teff"] < 500.0)
    )
    m["is_ms_incl_be"] = (
        m["pm_member"] & m["rv_member"]
        & (m["Success"] == "True")
        & m["vsini"].notna()
        & m["F336W_corr"].notna() & m["F438W_corr"].notna()
        & (m["Delta_UB"] > -0.2) & (m["Delta_UB"] < 1.2)
        & (m["shell"] == "False")
        & (m["e_Teff"].notna()) & (m["e_Teff"] < 500.0)
    )

    # Save compact joined spectroscopic catalog and photometric MS catalog to submission/PC-003204/data/
    keep_spec_cols = [
        "N24Id", "Id", "RA_ICRS", "DE_ICRS", "r_arcsec",
        "Vel", "e_Vel", "vsini", "e_vsini", "Teff", "e_Teff", "logg", "rchi2",
        "Success", "origin", "Be", "shell",
        "pmRAc", "pmDEc", "pm_member", "rv_member", "is_clean_ms", "is_ms_incl_be",
        "F336W", "F438W", "F555W", "F814W", "dEBV",
        "F336W_corr", "F438W_corr", "F555W_corr", "F814W_corr",
        "e_F336W", "e_F438W", "col_UB", "col_blue_fid", "col_red_fid", "Delta_UB",
        "M_mist_v0", "M_mist_v4", "Vcrit_mist_v0", "R_mist_v0"
    ]
    m[keep_spec_cols].to_csv(os.path.join(OUT_DIR, f"{cl}_spec_phot_joined.csv"), index=False)

    phot_ms = phot[
        phot["pm_member"] & (phot["F438W_corr"] >= 17.0) & (phot["F438W_corr"] <= 22.0)
        & (phot["Delta_UB"] > -0.4) & (phot["Delta_UB"] < 1.6)
        & (phot["q_F336W"] > 0.85) & (phot["q_F438W"] > 0.85)
    ]
    phot_ms[[
        "Id", "r_arcsec", "F336W_corr", "F438W_corr", "F814W_corr", "col_UB",
        "col_blue_fid", "col_red_fid", "Delta_UB", "dEBV", "e_F336W", "e_F438W",
        "M_mist_v0", "Vcrit_mist_v0"
    ]].to_csv(os.path.join(OUT_DIR, f"{cl}_phot_ms.csv"), index=False)

    pd.DataFrame({"F438W": b_m, "col_blue_p5": b_c5, "col_red_p85": b_c85}).to_csv(
        os.path.join(OUT_DIR, f"{cl}_fiducials.csv"), index=False
    )

    # Print comprehensive verification summary
    cms = m[m["is_clean_ms"]]
    print(f"\n=== {cl.upper()} (logAge={log_age}, m-M={dm}, Av={av}) ===")
    print(f"  Matched spec x phot: {len(m)} / {len(spec)} | RV_med={v_med:.2f} km/s | dEBV std={cms['dEBV'].std():.4f}, p5-p95=[{cms['dEBV'].quantile(0.05):+.4f}, {cms['dEBV'].quantile(0.95):+.4f}]")
    print(f"  Clean MS (no Be/shell, e_Teff<500): N={len(cms)} | incl Be: N={m['is_ms_incl_be'].sum()} | Phot MS [17-22]: N={len(phot_ms)}")
    for mlo, mhi in [(18.0, 19.0), (19.0, 20.0), (20.0, 21.0), (21.0, 22.0)]:
        sub = cms[(cms["F438W_corr"] >= mlo) & (cms["F438W_corr"] < mhi)]
        sub_be = m[m["is_ms_incl_be"] & (m["F438W_corr"] >= mlo) & (m["F438W_corr"] < mhi)]
        n_be = (sub_be["Be"] == "True").sum()
        print(f"    F438W [{mlo:.1f},{mhi:.1f}): M~{sub['M_mist_v0'].median():.2f} Msun (Vcrit~{sub['Vcrit_mist_v0'].median():.0f}), N_clean={len(sub):3d} (N_Be={n_be:2d}), med_vsini={sub['vsini'].median():5.1f}, frac(<30)={(sub['vsini']<30).mean():.2f}, med_e_vsini(>50)={sub.loc[sub['vsini']>50,'e_vsini'].median():4.1f}")


if __name__ == "__main__":
    a_over_av, a_over_ebv = compute_mist_extinction_coeffs()
    print("MIST WFC3 A_lambda/A_V (Teff=10000 K, logg=4.0, [Fe/H]=-0.375):", {k: round(v, 4) for k, v in a_over_av.items()})
    print("MIST WFC3 A_lambda/E(B-V) (R_V=3.1):", {k: round(v, 4) for k, v in a_over_ebv.items()})
    # Parameters from Kamann+2025 Sec 2.5 (Milone+2018): m-M=18.3, Av=0.37 (NGC 1866, logAge=8.30), Av=0.59 (NGC 1856, logAge=8.50)
    process_cluster("ngc1866", "n1866", log_age=8.30, dm=18.30, av=0.37, a_over_av=a_over_av, a_over_ebv=a_over_ebv)
    process_cluster("ngc1856", "n1856", log_age=8.50, dm=18.30, av=0.59, a_over_av=a_over_av, a_over_ebv=a_over_ebv)
