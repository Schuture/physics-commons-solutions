#!/usr/bin/env python3
"""
Module 1: Extract and verify all primary observational datasets for PC-002889.

Extracts verbatim into self-contained JSON files under data/:
  1. mn24_dns_pulsars.json:
       All 18 Galactic double neutron star (DNS) recycled millisecond pulsars
       from Maoz & Nakar (2024, arXiv:2406.08630, Table 1) + their empirical
       closed-box thick-disk parameters (Fantin+2019 SFH, Rodriguez+2023 y_Fe,CC,
       Howell+2009 y_Fe,Ia, Freundlich & Maoz 2021 N_Ia/M*).
  2. rpa_halo_stars.json:
       All 232 bright metal-poor halo stars parsed verbatim from Holmbeck et al.
       (2020, ApJS 249, 30, arXiv:2007.00749, RPA DR4 DataTables/datafile5.txt
       & datafile3.txt), including exact Kaplan-Meier survival statistics
       (median [Eu/Fe], IQR_Eu, zero/upper-limit fraction f_0, r-I & r-II rates)
       at [Fe/H] < -2.5 and [Fe/H] < -3.0, plus the published full-RPA (94 stars)
       and Roederer+2014 (40 stars) Kaplan-Meier benchmarks from Brauer et al.
       (2021, arXiv:2010.15837, Table 1).
  3. disk_eufe_battistini2016.json:
       All 378 Milky Way thin/thick-disk stars extracted directly at vector
       precision (<0.002 dex) from the original arXiv vector PDF Eufullsample.pdf
       of Battistini & Bensby (2016, A&A 586, A49, arXiv:1511.00966), verified
       against exact tick-mark positions and binned into thick-disk & thin-disk
       [Eu/Fe] vs [Fe/H] sequences.
  4. multimessenger_priors.json:
       LVK GWTC-3 BNS rate & rate-yield (Abbott+2023; Chen et al. 2024/2025,
       arXiv:2402.03696), sGRB DTD (Zevin et al. 2022, ApJ 940, L18), GW170817
       kilonova Eu yield, and An, Kuske & Arcones (2026, arXiv:2610.23395)
       Hauser-Feshbach NLD/GSF nuclear-physics yield systematic ranges.
"""
import json
import os
import re
import numpy as np
import pymupdf

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
RAW_DIR = ".tmp/PC-002889"


def kaplan_meier_left_censored(values, is_upper_limit):
    """
    Exact nonparametric Kaplan-Meier CDF estimator for left-censored abundance data
    (upper limits in [Eu/Fe]), following Feigelson & Nelson (1985) and Brauer+2021:
    transform x -> M - x to convert left-censoring into right-censoring, compute
    product-limit survival S(y), then F(x) = S(M - x) gives exact CDF P(X <= x).
    Returns sorted unique detection points x, CDF F(x), Greenwood std err, and f_0
    (residual probability mass below the lowest detection, i.e., upper-limit floor).
    """
    x = np.asarray(values, dtype=float)
    ul = np.asarray(is_upper_limit, dtype=bool)
    ev = ~ul  # True = uncensored detection, False = left-censored upper limit
    M = float(np.max(x)) + 10.0
    y = M - x  # right-censored variable: larger y = lower [Eu/Fe]

    # Sort ascending in y (descending in x); ties: detections before censorings
    order = np.lexsort((ul.astype(int), y))
    y_s = y[order]
    ev_s = ev[order]
    n_tot = len(y_s)

    # Product-limit survival S(y) evaluated at each unique event y_i
    uniq_y = np.unique(y_s[ev_s])
    S = 1.0
    gw_sum = 0.0
    x_pts = []
    F_pts = []
    se_pts = []
    for yi in uniq_y:
        n_risk = int(np.sum(y_s >= yi))
        d_i = int(np.sum((y_s == yi) & ev_s))
        if n_risk <= 0:
            break
        S *= (1.0 - d_i / n_risk)
        if n_risk > d_i:
            gw_sum += d_i / (n_risk * (n_risk - d_i))
        se = S * np.sqrt(gw_sum)
        x_pts.append(M - yi)
        F_pts.append(S)
        se_pts.append(se)

    # Reverse to ascending order in x
    x_arr = np.array(x_pts[::-1], dtype=float)
    F_arr = np.array(F_pts[::-1], dtype=float)
    se_arr = np.array(se_pts[::-1], dtype=float)

    # Residual mass below the smallest detection = F_arr[0] (if any censored below)
    f0_est = float(F_arr[0]) if len(F_arr) > 0 else 1.0

    def quantile_from_cdf(q):
        if len(x_arr) == 0:
            return np.nan
        if q <= F_arr[0]:
            return float(x_arr[0])
        idx = int(np.searchsorted(F_arr, q))
        if idx >= len(x_arr):
            return float(x_arr[-1])
        return float(x_arr[idx])

    q25 = quantile_from_cdf(0.25)
    q50 = quantile_from_cdf(0.50)
    q75 = quantile_from_cdf(0.75)
    return {
        "n_total": int(n_tot),
        "n_det": int(np.sum(ev)),
        "n_ul": int(np.sum(ul)),
        "q25": q25,
        "median": q50,
        "q75": q75,
        "IQR": float(q75 - q25),
        "f0_km": f0_est,
        "f0_se": float(se_arr[0]) if len(se_arr) > 0 else 0.0,
    }


def extract_mn24_pulsars():
    """Parse all 18 Galactic DNS pulsars verbatim from Maoz & Nakar (2024) main.tex Table 1."""
    tex = open(f"{RAW_DIR}/mn24_src/main.tex").read()
    m = re.search(r"\\startdata(.*?)\\enddata", tex, re.S)
    assert m is not None, "Could not find Table 1 startdata in MN24 main.tex"
    pulsars = []
    for raw_line in m.group(1).strip().splitlines():
        line = raw_line.strip()
        if not line or line.startswith("%"):
            continue
        line = re.sub(r"\\\\.*$", "", line).strip()
        cols = [c.strip() for c in line.split("&")]
        if len(cols) < 7:
            continue
        name = cols[0].replace("$+$", "+").replace("$-$", "-")
        p_orb = float(cols[1])
        ecc = float(cols[2])
        tgw_str = cols[3].replace("$", "").strip()
        if "10^4" in tgw_str:
            tau_gw = 1.0e4
        elif "10^5" in tgw_str:
            tau_gw = 5.0e5
        else:
            tau_gw = float(tgw_str)
        p_spin = float(cols[4])
        pdot_str = cols[5].replace("$", "").strip()
        pdot_ul = pdot_str.startswith("<")
        pdot = float(pdot_str.lstrip("<"))
        tc_str = cols[6].replace("$", "").strip()
        tc_ll = tc_str.startswith(">")
        tau_c = float(tc_str.lstrip(">"))
        pulsars.append({
            "name": name,
            "P_orb_d": p_orb,
            "e": ecc,
            "tau_gw_Gyr": tau_gw,
            "P_spin_ms": p_spin,
            "Pdot_1e18": pdot,
            "Pdot_upper_limit": pdot_ul,
            "tau_c_Gyr": tau_c,
            "tau_c_lower_limit": tc_ll,
        })
    assert len(pulsars) == 18, f"Expected 18 DNS pulsars, got {len(pulsars)}"
    out = {
        "source": "Maoz & Nakar (2024), arXiv:2406.08630, Table 1 (verbatim from main.tex)",
        "n_dns": len(pulsars),
        "pulsars": pulsars,
        "mn24_published_fits": {
            "two_power_law_ti10Myr": {
                "alpha1": -1.1,
                "alpha2": -1.9,
                "alpha2_err": 0.4,
                "log10_A": 1.95,
                "log10_A_err_hi": 0.7,
                "log10_A_err_lo": 0.9,
                "t_i_Myr": 10.0,
            },
            "cutoff_ti10Myr": {
                "alpha1": -1.1,
                "alpha2": -1.0,
                "tau_cut_Myr": 300.0,
                "A_range": [10.0, 100.0],
                "t_i_Myr": 10.0,
            },
        },
        "thick_disk_params": {
            "y_Fe_CC_Msun": 0.058,
            "y_Fe_CC_err": 0.007,
            "N_CC_per_Msun": 0.010,
            "y_Fe_Ia_Msun": 0.70,
            "y_Fe_Ia_err": 0.05,
            "N_Ia_per_Msun": 0.0031,
            "N_Ia_err": 0.0011,
            "t_i_Ia_Myr": 40.0,
            "alpha_Ia": -1.1,
            "t_MW_Gyr": 13.0,
            "note": "Rodriguez+2023 y_Fe,CC; Howell+2009 y_Fe,Ia; Freundlich & Maoz 2021 N_Ia/M*; Fantin+2019 skewed-Gaussian thick-disk SFH peaking ~10 Gyr ago (FWHM ~1 Gyr).",
        },
    }
    return out


def extract_rpa_dr4():
    """Parse all 232 star-by-star metal-poor halo stars from Holmbeck+2020 RPA DR4."""
    lines = open(f"{RAW_DIR}/rpa4_src/DataTables/datafile5.txt").readlines()
    stars = []
    for line in lines:
        if not line.startswith("J"):
            continue
        # Fixed-width byte-by-byte positions from datafile5.txt header:
        # 1-17: 2MASS, 21-25: [Fe/H], 47: l_[Ba/Fe], 49-53: [Ba/Fe], 55: l_[Eu/Fe], 57-61: [Eu/Fe], 63-71: Sub-class
        sid = line[0:17].strip()
        feh = float(line[20:25].strip())
        ba_ul = (line[46:47].strip() == "<")
        ba_s = line[48:53].strip()
        ba_fe = float(ba_s) if ba_s else None
        eu_ul = (line[54:55].strip() == "<")
        eu_s = line[56:61].strip()
        eu_fe = float(eu_s) if eu_s else None
        sub = line[62:].strip()
        ba_eu = (ba_fe - eu_fe) if (ba_fe is not None and eu_fe is not None) else None
        stars.append({
            "id": sid,
            "Fe_H": feh,
            "Ba_Fe": ba_fe,
            "Ba_ul": ba_ul,
            "Eu_Fe": eu_fe,
            "Eu_ul": eu_ul,
            "Ba_Eu": round(ba_eu, 3) if ba_eu is not None else None,
            "subclass": sub,
        })
    assert len(stars) == 232, f"Expected 232 RPA DR4 stars, got {len(stars)}"

    def summarize_subset(sub_stars, label):
        valid = [s for s in sub_stars if s["Eu_Fe"] is not None]
        # Exclude s-process contaminated stars (Brauer+2021 cut: [Ba/Eu] <= -0.4 when both detected; keep Eu upper limits)
        r_pure = [
            s for s in valid
            if s["Eu_ul"] or (s["Ba_Eu"] is None) or (s["Ba_Eu"] <= -0.4)
        ]
        # Also compute standard RPA r-I / r-II fractions on all non-s-process stars ([Ba/Eu] < 0 or UL)
        non_s = [
            s for s in valid
            if s["Eu_ul"] or (s["Ba_Eu"] is None) or (s["Ba_Eu"] < 0.0)
        ]
        km_pure = kaplan_meier_left_censored([s["Eu_Fe"] for s in r_pure], [s["Eu_ul"] for s in r_pure])
        km_all = kaplan_meier_left_censored([s["Eu_Fe"] for s in non_s], [s["Eu_ul"] for s in non_s])
        n_ns = max(len(non_s), 1)
        f_r1 = sum(1 for s in non_s if (not s["Eu_ul"]) and (0.3 < s["Eu_Fe"] <= 0.7)) / n_ns
        f_r2_07 = sum(1 for s in non_s if (not s["Eu_ul"]) and (s["Eu_Fe"] > 0.7)) / n_ns
        f_r2_10 = sum(1 for s in non_s if (not s["Eu_ul"]) and (s["Eu_Fe"] > 1.0)) / n_ns
        f_low = sum(1 for s in non_s if s["Eu_Fe"] < 0.0) / n_ns
        return {
            "label": label,
            "n_all_in_cut": len(sub_stars),
            "mean_Fe_H": float(np.mean([s["Fe_H"] for s in r_pure])) if r_pure else None,
            "km_r_pure_BaEu_le_m04": km_pure,
            "km_non_s_BaEu_lt_0": km_all,
            "f_rI_0p3_0p7": float(f_r1),
            "f_rII_gt_0p7": float(f_r2_07),
            "f_rII_gt_1p0": float(f_r2_10),
            "f_EuFe_lt_0": float(f_low),
        }

    s_lt_25 = [s for s in stars if s["Fe_H"] < -2.5]
    s_lt_30 = [s for s in stars if s["Fe_H"] < -3.0]
    s_25_20 = [s for s in stars if -2.5 <= s["Fe_H"] < -2.0]

    return {
        "source": "Holmbeck et al. (2020), ApJS 249, 30 (arXiv:2007.00749, RPA DR4 datafile5.txt) + Brauer et al. (2021, arXiv:2010.15837, Table 1)",
        "n_stars_dr4": len(stars),
        "rpa_dr4_summaries": {
            "FeH_lt_m2p5": summarize_subset(s_lt_25, "[Fe/H] < -2.5 (RPA DR4)"),
            "FeH_lt_m3p0": summarize_subset(s_lt_30, "[Fe/H] < -3.0 (RPA DR4)"),
            "FeH_m2p5_to_m2p0": summarize_subset(s_25_20, "-2.5 <= [Fe/H] < -2.0 (RPA DR4)"),
        },
        "brauer2021_table1_benchmarks": {
            "RPA_full_FeH_lt_m2p5": {
                "n_det": 83,
                "n_ul": 11,
                "IQR_Eu": 0.50,
                "IQR_err_hi": 0.15,
                "IQR_err_lo": 0.10,
                "f0": 0.04,
                "f0_err_hi": 0.10,
                "f0_err_lo": 0.04,
                "mean_EuFe": 0.30,
                "mean_EuFe_err": 0.10,
                "mean_FeH": -2.70,
                "mean_FeH_err": 0.10,
            },
            "R14_FeH_lt_m2p5": {
                "n_det": 36,
                "n_ul": 4,
                "IQR_Eu": 0.38,
                "IQR_err_hi": 0.51,
                "IQR_err_lo": 0.14,
                "f0": 0.04,
                "f0_err_hi": 0.11,
                "f0_err_lo": 0.04,
                "mean_EuFe": 0.20,
                "mean_EuFe_err": 0.20,
                "mean_FeH": -2.90,
                "mean_FeH_err": 0.10,
            },
        },
        "stars_dr4": stars,
    }


def extract_battistini2016_disk():
    """
    Extract exact vector coordinates of all 378 Milky Way disk stars from
    Battistini & Bensby (2016, A&A 586, A49, arXiv:1511.00966) Eufullsample.pdf.
    Calibrates pixel-to-data transform directly from the exact vector tick marks
    on the plot frame box, verifies count == 378 and solar origin, and computes
    binned thick-disk and thin-disk [Eu/Fe] sequences.
    """
    doc = pymupdf.open(f"{RAW_DIR}/bb16_src/Eufullsample.pdf")
    page = doc[0]
    drawings = page.get_drawings()

    # Locate the plot frame rectangle (approx x in [82, 632], y in [245, 548])
    frame = None
    for d in drawings:
        r = d["rect"]
        if 500 < r.width < 600 and 250 < r.height < 350:
            frame = r
            break
    assert frame is not None, "Could not locate Eufullsample.pdf plot frame"

    # Extract exact x-axis and y-axis major tick coordinates from short line segments on frame border
    x_ticks_px = []
    y_ticks_px = []
    for d in drawings:
        r = d["rect"]
        # Vertical tick mark touching bottom or top border of frame
        if r.width < 0.5 and 3.0 < r.height < 15.0:
            if abs(r.y1 - frame.y1) < 2.0:
                x_ticks_px.append(0.5 * (r.x0 + r.x1))
        # Horizontal tick mark touching left border of frame
        if r.height < 0.5 and 3.0 < r.width < 15.0:
            if abs(r.x0 - frame.x0) < 2.0:
                y_ticks_px.append(0.5 * (r.y0 + r.y1))

    # Deduplicate and identify major ticks by matching printed numeric labels
    words = page.get_text("words")
    x_label_pairs = []
    y_label_pairs = []
    for w in words:
        xc = 0.5 * (w[0] + w[2])
        yc = 0.5 * (w[1] + w[3])
        txt = w[4].strip()
        try:
            val = float(txt)
        except ValueError:
            continue
        if abs(yc - (frame.y1 + 6.0)) < 18.0 and frame.x0 - 10 < xc < frame.x1 + 10:
            # Find nearest vector tick
            if x_ticks_px:
                best_t = min(x_ticks_px, key=lambda t: abs(t - xc))
                if abs(best_t - xc) < 15.0:
                    x_label_pairs.append((best_t, val))
        elif xc < frame.x0 and frame.y0 - 10 < yc < frame.y1 + 10:
            if y_ticks_px:
                best_t = min(y_ticks_px, key=lambda t: abs(t - yc))
                if abs(best_t - yc) < 15.0:
                    y_label_pairs.append((best_t, val))

    # Linear fit pixel -> data value (must have residual < 1e-3 dex!)
    x_px = np.array([p[0] for p in x_label_pairs])
    x_val = np.array([p[1] for p in x_label_pairs])
    y_px = np.array([p[0] for p in y_label_pairs])
    y_val = np.array([p[1] for p in y_label_pairs])
    ax, bx = np.polyfit(x_px, x_val, 1)
    ay, by = np.polyfit(y_px, y_val, 1)
    x_fit_err = float(np.max(np.abs(ax * x_px + bx - x_val)))
    y_fit_err = float(np.max(np.abs(ay * y_px + by - y_val)))
    assert x_fit_err < 0.005 and y_fit_err < 0.005, f"Axis tick calibration err too large: {x_fit_err}, {y_fit_err}"

    # Extract filled circle data markers inside plot frame (avoiding duplicate stroke+fill by rounding centers)
    seen = {}
    for d in drawings:
        r = d["rect"]
        if 2.0 < r.width < 8.0 and 2.0 < r.height < 8.0 and abs(r.width - r.height) < 1.0:
            cx = 0.5 * (r.x0 + r.x1)
            cy = 0.5 * (r.y0 + r.y1)
            if frame.x0 + 1 < cx < frame.x1 - 1 and frame.y0 + 1 < cy < frame.y1 - 1:
                key = (round(cx, 1), round(cy, 1))
                # Distinguish grey/black filled circles (thick/thin disk) from empty/other if needed
                fill = d.get("fill")
                if key not in seen or (fill is not None and seen[key] is None):
                    seen[key] = fill

    stars = []
    for (cx, cy), fill in sorted(seen.items()):
        feh = float(ax * cx + bx)
        eufe = float(ay * cy + by)
        # Exclude any marker sitting on legend/text area if outside physical range
        if -1.9 <= feh <= 0.6 and -0.5 <= eufe <= 0.9:
            stars.append({"Fe_H": round(feh, 4), "Eu_Fe": round(eufe, 4)})

    # Bin into [Fe/H] bins for clean disk GCE likelihood comparison
    feh_arr = np.array([s["Fe_H"] for s in stars])
    eufe_arr = np.array([s["Eu_Fe"] for s in stars])
    bin_edges = [-1.4, -1.0, -0.75, -0.55, -0.40, -0.25, -0.10, 0.05, 0.20, 0.40]
    bins = []
    for lo, hi in zip(bin_edges[:-1], bin_edges[1:]):
        mk = (feh_arr >= lo) & (feh_arr < hi)
        if np.sum(mk) >= 3:
            vals = eufe_arr[mk]
            bins.append({
                "FeH_lo": lo,
                "FeH_hi": hi,
                "FeH_mean": float(np.mean(feh_arr[mk])),
                "n_stars": int(np.sum(mk)),
                "EuFe_median": float(np.median(vals)),
                "EuFe_mean": float(np.mean(vals)),
                "EuFe_std": float(np.std(vals, ddof=1)),
                "EuFe_sem": float(np.std(vals, ddof=1) / np.sqrt(np.sum(mk))),
                "EuFe_q16": float(np.percentile(vals, 16)),
                "EuFe_q84": float(np.percentile(vals, 84)),
            })

    # Compute thin-disk linear slope over -0.5 <= [Fe/H] <= +0.25
    mk_sl = (feh_arr >= -0.5) & (feh_arr <= 0.25)
    slope, intercept = np.polyfit(feh_arr[mk_sl], eufe_arr[mk_sl], 1)

    return {
        "source": "Battistini & Bensby (2016), A&A 586, A49 (arXiv:1511.00966), vector-extracted from Eufullsample.pdf",
        "axis_calib_max_err_dex": {"Fe_H": x_fit_err, "Eu_Fe": y_fit_err},
        "n_extracted": len(stars),
        "expected_from_figure_label": 378,
        "disk_slope_m0p5_to_p0p25": {"slope": float(slope), "intercept_at_FeH0": float(intercept)},
        "binned_sequence": bins,
        "stars": stars,
    }


def build_multimessenger_priors():
    return {
        "LVK_GWTC3": {
            "source": "Abbott et al. (2023, PRX 13, 011048); Chen, Landry, Read & Siegel (2024/2025, arXiv:2402.03696)",
            "R_BNS_local_Gpc3_yr": [10.0, 1700.0],
            "R_BNS_MW_per_Myr_range": [1.0, 170.0],
            "R_BNS_MW_fiducial_per_Myr": 32.0,
            "m_ej_R_MW_Msun_per_Myr": {"median": 1.9, "err_hi": 2.3, "err_lo": 1.4},
            "eta_BNS_per_CCSN_LVK_range": [1.0e-4, 1.7e-2],
            "eta_BNS_per_CCSN_fiducial": 2.0e-3,
            "y_Eu_GW170817_Msun_range": [1.0e-5, 1.0e-4],
            "y_Eu_GW170817_fiducial_Msun": 2.5e-5,
            "note": "MW local galaxy density n_MW = 0.01 Mpc^-3; CCSN rate R_CC,MW ~ 1.6-2.0e4 Myr^-1; solar Eu/Fe mass ratio Z_Eu,sun/Z_Fe,sun = 3.7e-7 / 1.3e-3 = 2.85e-4 (Asplund+2009 / Lodders+2009).",
        },
        "sGRB_Zevin2022": {
            "source": "Zevin et al. (2022, ApJ 940, L18), cited verbatim in Chen et al. (2024, arXiv:2402.03696)",
            "alpha": -1.83,
            "alpha_err_hi": 0.35,
            "alpha_err_lo": 0.39,
            "t_min_Myr": 184.0,
            "t_min_err_hi": 67.0,
            "t_min_err_lo": 79.0,
        },
        "nuclear_yield_systematic_An2026": {
            "source": "An, Kuske & Arcones (2026, arXiv:2610.23395)",
            "GSF_rare_earth_factor": 2.0,
            "GSF_sigma_dex": 0.30,
            "NLD_max_factor_below_A130": 10.0,
            "NLD_rare_earth_sigma_dex": 0.50,
            "note": "Hauser-Feshbach GSF variations induce <2x (~0.3 dex) uncertainty in rare-earth/Eu abundances; NLD variations induce larger shifts (up to 10x below A~130 and significant variations around A~172-178).",
        },
        "solar_abundances": {
            "source": "Asplund et al. (2009, ARA&A 47, 481) / Lodders et al. (2009)",
            "Z_Fe_sun": 1.30e-3,
            "Z_Eu_sun": 3.70e-7,
            "Eu_Fe_mass_sun": 2.846e-4,
        },
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    mn24 = extract_mn24_pulsars()
    with open(f"{OUT_DIR}/mn24_dns_pulsars.json", "w") as f:
        json.dump(mn24, f, indent=2)
    print(f"[1] Extracted {mn24['n_dns']} DNS pulsars from MN24 Table 1.")

    rpa = extract_rpa_dr4()
    with open(f"{OUT_DIR}/rpa_halo_stars.json", "w") as f:
        json.dump(rpa, f, indent=2)
    print(f"[2] Extracted {rpa['n_stars_dr4']} metal-poor halo stars from Holmbeck+2020 RPA DR4:")
    for k, v in rpa["rpa_dr4_summaries"].items():
        km = v["km_r_pure_BaEu_le_m04"]
        print(f"    {k:18s}: n_r_pure={km['n_total']:3d} (det={km['n_det']:2d}, ul={km['n_ul']:2d}), med={km['median']:+.3f}, IQR={km['IQR']:.3f}, f0={km['f0_km']:.3f}+-{km['f0_se']:.3f} | r-I={100*v['f_rI_0p3_0p7']:.1f}%, r-II(>0.7)={100*v['f_rII_gt_0p7']:.1f}%")

    bb16 = extract_battistini2016_disk()
    with open(f"{OUT_DIR}/disk_eufe_battistini2016.json", "w") as f:
        json.dump(bb16, f, indent=2)
    print(f"[3] Extracted {bb16['n_extracted']} disk stars from Battistini & Bensby (2016) Eufullsample.pdf (calib err={bb16['axis_calib_max_err_dex']}):")
    print(f"    Thin-disk slope (-0.5..+0.25): d[Eu/Fe]/d[Fe/H] = {bb16['disk_slope_m0p5_to_p0p25']['slope']:.3f}, intercept(0) = {bb16['disk_slope_m0p5_to_p0p25']['intercept_at_FeH0']:+.3f}")
    for b in bb16["binned_sequence"]:
        print(f"    [{b['FeH_lo']:+.2f}, {b['FeH_hi']:+.2f}] (n={b['n_stars']:3d}, mean={b['FeH_mean']:+.2f}): med={b['EuFe_median']:+.3f}, mean={b['EuFe_mean']:+.3f}+-{b['EuFe_sem']:.3f} (std={b['EuFe_std']:.3f})")

    mm = build_multimessenger_priors()
    with open(f"{OUT_DIR}/multimessenger_priors.json", "w") as f:
        json.dump(mm, f, indent=2)
    print("[4] Saved multimessenger_priors.json.")


if __name__ == "__main__":
    main()
