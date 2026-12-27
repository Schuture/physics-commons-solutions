#!/usr/bin/env python3
"""
Build the synchronized 2022-2023 Solar Orbiter (1-hr windows + coherent streams)
and ACE 1 AU (2-hr windows + coherent streams) catalogues combining plasma moments,
magnetic field, outward Elsasser Alfvenicity diagnostics, heavy-ion charge states
& FIP abundances, and exact JPL Horizons Carrington ephemeris.
"""
import datetime
import json
import os
import numpy as np
import pandas as pd

TMP_DIR = os.path.abspath(".tmp/PC-004221")
SUB_DIR = os.path.abspath("submission/PC-004221")
os.makedirs(SUB_DIR, exist_ok=True)

# Physical constants
VA_COEFF = 21.812133  # km/s per (nT / sqrt(cm^-3)) for pure proton plasma
OMEGA_SUN = 2.0 * np.pi / (25.38 * 86400.0)  # rad/s sidereal Carrington rate
AU_KM = 1.495978707e8
# Asplund et al. (2021, A&A 653, A141) photospheric number abundance ratios
PHOT_FE_O = 10.0 ** (7.46 - 8.69)  # 0.058884
PHOT_MG_O = 10.0 ** (7.55 - 8.69)  # 0.072444
PHOT_SI_O = 10.0 ** (7.51 - 8.69)  # 0.066069


def load_horizons_ephem(path):
    """Parse JPL Horizons hourly ObsSub-LON, ObsSub-LAT, delta(AU) file."""
    ts, lons, lats, rs = [], [], [], []
    with open(path, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 5:
                continue
            try:
                dt = datetime.datetime.strptime(parts[0] + " " + parts[1], "%Y-%b-%d %H:%M")
                dt = dt.replace(tzinfo=datetime.timezone.utc)
                ts.append(dt.timestamp())
                lons.append(float(parts[2]))
                lats.append(float(parts[3]))
                rs.append(float(parts[4]))
            except ValueError:
                continue
    ts = np.array(ts, dtype=np.float64)
    lons_unwrapped = np.rad2deg(np.unwrap(np.deg2rad(np.array(lons, dtype=np.float64))))
    lats = np.array(lats, dtype=np.float64)
    rs = np.array(rs, dtype=np.float64)
    return ts, lons_unwrapped, lats, rs


def interp_ephem(t_query, ephem):
    ts, lons_u, lats, rs = ephem
    lon = np.mod(np.interp(t_query, ts, lons_u), 360.0)
    lat = np.interp(t_query, ts, lats)
    r_au = np.interp(t_query, ts, rs)
    return r_au, lat, lon


def compute_window_mhd(B_rtn, V_rtn, Np, Tp, r_au, lat_deg):
    """Compute outward-rectified Elsasser cross helicity, residual energy, C_vB,
    Parker-spiral polarity check, and compressibility for a single window."""
    ok = (
        np.all(np.isfinite(B_rtn), axis=1)
        & np.all(np.isfinite(V_rtn), axis=1)
        & np.isfinite(Np) & (Np > 0.0)
    )
    n_ok = int(np.sum(ok))
    if n_ok < 15:
        return None

    B = B_rtn[ok].astype(np.float64)
    V = V_rtn[ok].astype(np.float64)
    N = Np[ok].astype(np.float64)
    T = Tp[ok].astype(np.float64) if Tp is not None else np.full(n_ok, np.nan)

    B_mean = np.mean(B, axis=0)
    V_mean = np.mean(V, axis=0)
    N_mean = float(np.mean(N))
    T_med = float(np.nanmedian(T)) if np.any(np.isfinite(T)) else np.nan
    B_mag = np.linalg.norm(B, axis=1)
    V_mag = np.linalg.norm(V, axis=1)
    B_mag_mean = float(np.mean(B_mag))
    vr_mean = float(V_mean[0])
    vp_mean = float(np.mean(V_mag))

    # Parker spiral unit vector in RTN (outward polarity)
    v_park = max(vr_mean, 150.0)
    phi_p = np.arctan2(-OMEGA_SUN * (r_au * AU_KM) * np.cos(np.deg2rad(lat_deg)), v_park)
    p_hat = np.array([np.cos(phi_p), np.sin(phi_p), 0.0])
    B_park = float(np.dot(B_mean, p_hat))
    B_vec_mag = float(np.linalg.norm(B_mean))
    cos_theta_p = B_park / max(B_vec_mag, 1e-12)
    pol_parker = 1 if B_park >= 0.0 else -1
    pol_br = 1 if B_mean[0] >= 0.0 else -1
    br_steadiness = float(abs(np.mean(np.where(B[:, 0] >= 0.0, 1.0, -1.0))))
    bp_inst = B[:, 0] * p_hat[0] + B[:, 1] * p_hat[1]
    bp_steadiness = float(abs(np.mean(np.where(bp_inst >= 0.0, 1.0, -1.0))))

    # Fluctuations and Alfven units
    b_alf = VA_COEFF * B / np.sqrt(N_mean)
    dv = V - V_mean[None, :]
    db = b_alf - np.mean(b_alf, axis=0)[None, :]

    dv2 = float(np.mean(np.sum(dv * dv, axis=1)))
    db2 = float(np.mean(np.sum(db * db, axis=1)))
    dv_db = float(np.mean(np.sum(dv * db, axis=1)))

    # Outward-rectified using Parker polarity s_P (and also radial s_R)
    denom = max(dv2 + db2, 1e-12)
    sigma_c = (-2.0 * pol_parker * dv_db) / denom
    sigma_c_br = (-2.0 * pol_br * dv_db) / denom
    sigma_r = (dv2 - db2) / denom
    c_vb = (-pol_parker * dv_db) / max(np.sqrt(dv2 * db2), 1e-12)

    # Transverse vs radial check + compressibility
    cn = float(np.std(N) / max(N_mean, 1e-12))
    cb = float(np.std(B_mag) / max(B_mag_mean, 1e-12))
    dB_over_B = float(np.sqrt(np.mean(np.sum((B - B_mean[None, :]) ** 2, axis=1))) / max(B_mag_mean, 1e-12))
    va_mean = VA_COEFF * B_mag_mean / np.sqrt(N_mean)

    # Sub-window (first half & second half) sigma_c for scale sensitivity (30-min for SolO)
    sc_half = np.nan
    if n_ok >= 36:
        mid = n_ok // 2
        scs = []
        for sl in (slice(0, mid), slice(mid, n_ok)):
            dvs = V[sl] - np.mean(V[sl], axis=0)
            dbs = b_alf[sl] - np.mean(b_alf[sl], axis=0)
            e1 = float(np.mean(np.sum(dvs * dvs, axis=1)))
            e2 = float(np.mean(np.sum(dbs * dbs, axis=1)))
            cr = float(np.mean(np.sum(dvs * dbs, axis=1)))
            scs.append((-2.0 * pol_parker * cr) / max(e1 + e2, 1e-12))
        sc_half = float(np.mean(scs))

    return {
        "n_1m": n_ok,
        "vr": vr_mean,
        "vp": vp_mean,
        "np": N_mean,
        "np_r2": N_mean * (r_au ** 2),
        "tp": T_med,
        "br": float(B_mean[0]),
        "bt": float(B_mean[1]),
        "bn": float(B_mean[2]),
        "bmag": B_mag_mean,
        "br_r2": float(B_mean[0]) * (r_au ** 2),
        "bmag_r2": B_mag_mean * (r_au ** 2),
        "va": va_mean,
        "ma": vr_mean / max(va_mean, 1e-6),
        "pol_parker": pol_parker,
        "pol_br": pol_br,
        "cos_theta_p": cos_theta_p,
        "br_steadiness": br_steadiness,
        "bp_steadiness": bp_steadiness,
        "sigma_c": sigma_c,
        "sigma_c_br": sigma_c_br,
        "sigma_c_half": sc_half,
        "sigma_r": sigma_r,
        "c_vb": c_vb,
        "cn": cn,
        "cb": cb,
        "dB_over_B": dB_over_B,
    }


def build_solo_catalogue():
    print("=== Building Solar Orbiter 2022-2023 1-hr Catalogue ===")
    d = np.load(os.path.join(TMP_DIR, "solo_2022_2023_merged.npz"))
    ephem = load_horizons_ephem(os.path.join(TMP_DIR, "ephem_solo_2022_2023.txt"))

    t_1m = d["t_1m"]
    B_RTN = d["B_RTN"]
    B_qf = d["B_qf"]
    V_RTN = d["V_RTN"]
    N = d["N"]
    T_eV = d["T_eV"]
    # Mask bad MAG quality flag (< 2)
    bad_mag = B_qf < 2
    B_clean = np.where(bad_mag[:, None], np.nan, B_RTN)

    # Sort HIS records by timestamp
    t_his = d["t_his"]
    order_h = np.argsort(t_his)
    t_his = t_his[order_h]
    his_data = {k: d[k][order_h] for k in d.files if k.startswith("his_")}

    # Group 1-min data into exact UT hours (each day has 24 contiguous 60-min blocks)
    n_hours = len(t_1m) // 60
    rows = []
    for h_i in range(n_hours):
        i0 = h_i * 60
        i1 = i0 + 60
        t_start = float(t_1m[i0] - 30)
        t_end = t_start + 3600.0
        t_mid = t_start + 1800.0
        # Verify contiguous hour
        if t_1m[i1 - 1] - t_1m[i0] != 59 * 60:
            continue

        r_au, lat_deg, lon_deg = interp_ephem(t_mid, ephem)
        mhd = compute_window_mhd(
            B_clean[i0:i1], V_RTN[i0:i1], N[i0:i1], T_eV[i0:i1] * 11604.518, r_au, lat_deg
        )
        if mhd is None or mhd["n_1m"] < 40:
            continue

        # Match HIS 10-min bins inside [t_start, t_end)
        j0 = int(np.searchsorted(t_his, t_start, side="left"))
        j1 = int(np.searchsorted(t_his, t_end, side="left"))
        if j1 <= j0:
            continue

        rec = {
            "t_mid": t_mid,
            "utc": datetime.datetime.utcfromtimestamp(t_mid).strftime("%Y-%m-%dT%H:%M:%S"),
            "r_au": float(r_au),
            "sc_lat_deg": float(lat_deg),
            "sc_lon_deg": float(lon_deg),
            **mhd,
        }

        # Aggregate HIS ratios (strict QF == 0, plus relaxed QF <= 1 for O7/O6 and Fe/O)
        his_specs = [
            ("o7_o6", "his_O7_O6_RATIO", "his_O7_O6_RATIO_QF"),
            ("c6_c5", "his_C6_C5_RATIO", "his_C6_C5_RATIO_QF"),
            ("c6_c4", "his_C6_C4_RATIO", "his_C6_C4_RATIO_QF"),
            ("fe_o", "his_FE_O_ABUN", "his_FE_O_ABUN_QF"),
            ("mg_o", "his_MG_O_ABUN", "his_MG_O_ABUN_QF"),
            ("si_o", "his_SI_O_ABUN", "his_SI_O_ABUN_QF"),
            ("c_o", "his_C_O_ABUN", "his_C_O_ABUN_QF"),
            ("q_o", "his_O_AVE_CHARGE", "his_O_AVE_CHARGE_QF"),
            ("q_c", "his_C_AVE_CHARGE", "his_C_AVE_CHARGE_QF"),
            ("q_fe", "his_FE_AVE_CHARGE", "his_FE_AVE_CHARGE_QF"),
            ("v_he2", "his_HE2_SPEED", "his_HE2_SPEED_QF"),
            ("v_o6", "his_O6_SPEED", "his_O6_SPEED_QF"),
        ]
        for out_k, vk, qk in his_specs:
            vals = his_data[vk][j0:j1]
            qfs = his_data[qk][j0:j1]
            g0 = np.isfinite(vals) & (vals > 0.0) & (qfs == 0)
            rec[out_k] = float(np.median(vals[g0])) if np.sum(g0) >= 2 else np.nan
            rec["n_" + out_k] = int(np.sum(g0))
            if out_k in ("o7_o6", "fe_o", "c6_c5"):
                g1 = np.isfinite(vals) & (vals > 0.0) & (qfs <= 1)
                rec[out_k + "_qf1"] = float(np.median(vals[g1])) if np.sum(g1) >= 2 else np.nan

        # Keep window if at least O7/O6 or C6/C5 or Fe/O is valid at QF==0
        if np.isnan(rec["o7_o6"]) and np.isnan(rec["c6_c5"]) and np.isnan(rec["fe_o"]):
            continue

        # Photosphere-normalized FIP biases (Asplund et al. 2021)
        rec["fip_fe_o"] = rec["fe_o"] / PHOT_FE_O if np.isfinite(rec["fe_o"]) else np.nan
        rec["fip_mg_o"] = rec["mg_o"] / PHOT_MG_O if np.isfinite(rec["mg_o"]) else np.nan
        rec["fip_si_o"] = rec["si_o"] / PHOT_SI_O if np.isfinite(rec["si_o"]) else np.nan

        # Candidate ICME flag (Lepri+2001 Q_Fe > 12 OR Richardson&Cane O7/O6 > 6.008*exp(-0.00578*v))
        icme_qfe = np.isfinite(rec["q_fe"]) and (rec["q_fe"] > 12.0)
        icme_o7 = np.isfinite(rec["o7_o6"]) and (rec["o7_o6"] > 6.008 * np.exp(-0.00578 * rec["vr"]))
        rec["icme_flag"] = bool(icme_qfe or icme_o7)

        rows.append(rec)

    df = pd.DataFrame(rows)
    print(f"SolO valid 1-hr HIS+PAS+MAG intervals: N={len(df)} (r_AU: {df['r_au'].min():.3f}..{df['r_au'].max():.3f})")

    # Empirical radial speed distribution to determine distance-adapted slow/fast cutoff
    # Match the 1 AU 500 km/s quantile (measured directly in our 0.85-1.05 AU bin and ACE 1 AU)
    bins = [(0.28, 0.45), (0.45, 0.65), (0.65, 0.85), (0.85, 1.05)]
    near_1au = df[df["r_au"] >= 0.80]["vr"].values
    q_fast = float(np.mean(near_1au < 500.0)) if len(near_1au) > 100 else 0.78
    print(f"SolO near-1AU (r>=0.80 AU, N={len(near_1au)}) fraction < 500 km/s: {q_fast:.4f}")
    rad_stats = []
    for r0, r1 in bins:
        sub = df[(df["r_au"] >= r0) & (df["r_au"] < r1)]["vr"].values
        v_q = float(np.quantile(sub, q_fast)) if len(sub) > 20 else 500.0
        rad_stats.append({
            "r_min": r0, "r_max": r1, "r_mid": 0.5 * (r0 + r1), "n": int(len(sub)),
            "v_med": float(np.median(sub)), "v_p80": float(np.quantile(sub, 0.80)),
            "v_match_1au_500": v_q,
        })
        print(f"  r in [{r0:.2f}, {r1:.2f}) AU: N={len(sub)}, med={np.median(sub):.1f}, p80={np.quantile(sub,0.80):.1f}, v(q_1AU)={v_q:.1f}")

    # Smooth linear distance-adapted cutoff anchored to physical inner-heliosphere acceleration:
    # From Ervin+2024a (374 km/s at 0.18 AU) to 500 km/s at 1.0 AU -> v_cut(r) = 374 + (500-374)*(r-0.18)/(1.0-0.18)
    # Wait: let's compare both smooth physical ramp (430 km/s at 0.30 AU -> 500 km/s at 1.0 AU) and fixed 450/500 km/s!
    # Smooth physical ramp: v_cut(r) = 400 + 100 * r_au (gives 430 km/s at 0.30 AU, 450 at 0.50 AU, 500 at 1.00 AU)
    df["v_cut_rad"] = 400.0 + 100.0 * df["r_au"]

    # Primary wind classification (strict outward Alfvenicity: sigma_c >= 0.7, pol_clean)
    def classify_wind(frame, v_cut_col_or_val, sc_hi=0.7, sc_lo=0.4, require_outward=True):
        vcut = frame[v_cut_col_or_val] if isinstance(v_cut_col_or_val, str) else v_cut_col_or_val
        is_fast = frame["vr"] >= vcut
        if require_outward:
            is_alf = (frame["sigma_c"] >= sc_hi) & (frame["c_vb"] >= sc_hi)
            is_nonalf = (np.abs(frame["sigma_c"]) < sc_lo)
        else:
            is_alf = np.abs(frame["sigma_c"]) >= sc_hi
            is_nonalf = np.abs(frame["sigma_c"]) < sc_lo
        cls = np.full(len(frame), "SW_int", dtype=object)
        cls[is_fast] = "FSW"
        cls[(~is_fast) & is_alf] = "SASW"
        cls[(~is_fast) & is_nonalf] = "SSW"
        return cls

    df["wind_class"] = classify_wind(df, "v_cut_rad", sc_hi=0.7, sc_lo=0.4, require_outward=True)
    # Also store sensitivity classifications
    df["wind_class_sc06"] = classify_wind(df, "v_cut_rad", sc_hi=0.6, sc_lo=0.4, require_outward=True)
    df["wind_class_sc08"] = classify_wind(df, "v_cut_rad", sc_hi=0.8, sc_lo=0.4, require_outward=True)
    df["wind_class_v450"] = classify_wind(df, 450.0, sc_hi=0.7, sc_lo=0.4, require_outward=True)
    df["wind_class_v500"] = classify_wind(df, 500.0, sc_hi=0.7, sc_lo=0.4, require_outward=True)
    df["pol_clean"] = (df["pol_parker"] == df["pol_br"]) & (np.abs(df["cos_theta_p"]) >= 0.3) & (df["bp_steadiness"] >= 0.6)

    print("SolO class counts (all valid HIS+PAS+MAG 1-hr):")
    print(df["wind_class"].value_counts().to_dict())
    print("SolO class counts (non-ICME, pol_clean):")
    print(df[(~df["icme_flag"]) & df["pol_clean"]]["wind_class"].value_counts().to_dict())

    out_csv = os.path.join(TMP_DIR, "solo_1hr_catalogue.csv")
    df.to_csv(out_csv, index=False)
    print(f"Saved {out_csv}")
    return df, rad_stats


def build_ace_catalogue():
    print("\n=== Building ACE 1 AU 2022-2023 2-hr Catalogue ===")
    d = np.load(os.path.join(TMP_DIR, "ace_2022_2023_merged.npz"))
    ephem = load_horizons_ephem(os.path.join(TMP_DIR, "ephem_ace_2022_2023.txt"))

    t_1m = d["t_1m"]
    # Convert ACE GSE -> approximate RTN: R=-X, T=-Y, N=+Z (verified on SWEPAM V_GSE vs V_RTN!)
    B_gse = d["B_GSE"]
    V_gse = d["V_GSE"]
    B_rtn = np.column_stack([-B_gse[:, 0], -B_gse[:, 1], B_gse[:, 2]])
    V_rtn = np.column_stack([-V_gse[:, 0], -V_gse[:, 1], V_gse[:, 2]])
    Np = d["Np"]
    Tp = d["Tp_K"]
    A_He = d["A_He"]

    t_sw2 = d["t_sw2"]
    order = np.argsort(t_sw2)
    t_sw2 = t_sw2[order]
    sw = {k: d[k][order] for k in d.files if k.startswith("sw_")}

    rows = []
    n_sw = len(t_sw2)
    for k in range(n_sw):
        t0 = float(t_sw2[k])
        dt_bin = float(t_sw2[k + 1] - t0) if (k + 1 < n_sw and 3600 < (t_sw2[k + 1] - t0) < 10800) else 7200.0
        t1 = t0 + dt_bin
        t_mid = 0.5 * (t0 + t1)

        # Must have at least one valid SWICS composition metric (qual == 0)
        o7 = float(sw["sw_O7to6"][k]) if sw["sw_O7to6_qual"][k] == 0 else np.nan
        c65 = float(sw["sw_C6to5"][k]) if sw["sw_C6to5_qual"][k] == 0 else np.nan
        feo = float(sw["sw_FetoO"][k]) if sw["sw_FetoO_qual"][k] == 0 else np.nan
        qfe = float(sw["sw_avqFe"][k]) if sw["sw_avqFe_qual"][k] == 0 else np.nan
        if np.isnan(o7) and np.isnan(c65) and np.isnan(feo):
            continue

        i0 = int(np.searchsorted(t_1m, t0, side="left"))
        i1 = int(np.searchsorted(t_1m, t1, side="left"))
        if i1 - i0 < 60:
            continue

        r_au, lat_deg, lon_deg = interp_ephem(t_mid, ephem)
        mhd = compute_window_mhd(B_rtn[i0:i1], V_rtn[i0:i1], Np[i0:i1], Tp[i0:i1], r_au, lat_deg)
        if mhd is None or mhd["n_1m"] < 60:
            continue

        ahe_sub = A_He[i0:i1]
        ahe_med = float(np.nanmedian(ahe_sub)) if np.any(np.isfinite(ahe_sub)) else np.nan
        icme_qfe = np.isfinite(qfe) and (qfe > 12.0)
        icme_o7 = np.isfinite(o7) and (o7 > 6.008 * np.exp(-0.00578 * mhd["vr"]))

        rows.append({
            "t_mid": t_mid,
            "utc": datetime.datetime.utcfromtimestamp(t_mid).strftime("%Y-%m-%dT%H:%M:%S"),
            "r_au": float(r_au),
            "sc_lat_deg": float(lat_deg),
            "sc_lon_deg": float(lon_deg),
            **mhd,
            "o7_o6": o7,
            "o7_o6_err": float(sw["sw_O7to6_err"][k]),
            "c6_c5": c65,
            "fe_o": feo,
            "fip_fe_o": feo / PHOT_FE_O if np.isfinite(feo) else np.nan,
            "q_fe": qfe,
            "a_he": ahe_med,
            "icme_flag": bool(icme_qfe or icme_o7),
        })

    df = pd.DataFrame(rows)
    df["pol_clean"] = (df["pol_parker"] == df["pol_br"]) & (np.abs(df["cos_theta_p"]) >= 0.3) & (df["bp_steadiness"] >= 0.6)

    # At 1 AU, Alfvenicity decays somewhat vs 0.3 AU, so classify with both 0.7 and 0.6 cutoffs!
    def cls_ace(frame, vcut=500.0, sc_hi=0.6, sc_lo=0.4):
        is_fast = frame["vr"] >= vcut
        is_alf = (frame["sigma_c"] >= sc_hi) & (frame["c_vb"] >= sc_hi)
        is_nonalf = np.abs(frame["sigma_c"]) < sc_lo
        c = np.full(len(frame), "SW_int", dtype=object)
        c[is_fast] = "FSW"
        c[(~is_fast) & is_alf] = "SASW"
        c[(~is_fast) & is_nonalf] = "SSW"
        return c

    df["wind_class"] = cls_ace(df, vcut=500.0, sc_hi=0.6, sc_lo=0.4)
    df["wind_class_sc07"] = cls_ace(df, vcut=500.0, sc_hi=0.7, sc_lo=0.4)
    df["wind_class_v450"] = cls_ace(df, vcut=450.0, sc_hi=0.6, sc_lo=0.4)

    print(f"ACE valid 2-hr SW2+MFI+SWE intervals: N={len(df)}")
    print("ACE class counts (sc>=0.6, v<500):", df["wind_class"].value_counts().to_dict())
    print("ACE class counts (sc>=0.7, v<500):", df["wind_class_sc07"].value_counts().to_dict())

    out_csv = os.path.join(TMP_DIR, "ace_2hr_catalogue.csv")
    df.to_csv(out_csv, index=False)
    print(f"Saved {out_csv}")
    return df


if __name__ == "__main__":
    df_s, rstats = build_solo_catalogue()
    df_a = build_ace_catalogue()
    with open(os.path.join(TMP_DIR, "radial_speed_stats.json"), "w") as f:
        json.dump(rstats, f, indent=2)
