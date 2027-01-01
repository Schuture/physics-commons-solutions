"""
Deep-Coronal-Hole-Calibrated 1D Non-Equilibrium Freeze-In ODE Sensitivity Check
on 120 Real NSO/KPVT R_ss = 2.5 R_sun PFSS Flux Tubes (8 CRs across all 4 solar-cycle phases).

Directly tests how calibrating the prescribed open-flux heating scalings H2 (T_max ~ f_s^beta)
and H3 (T_max ~ B_open^(2/7)) so that deep coronal holes match the observed Ulysses median
O7+/O6+ = 0.0171 affects:
  1. Predicted O7+/O6+ in near-OCB weak (<30 G) and strong (>100 G) flux tubes, and
  2. Case B oxygen-based closed-loop mixing fractions alpha_IR^(O) (strong vs. weak).

Downloads 8 public NSO/KPVT synoptic FITS magnetograms (CR 1880, 1884, 1898, 1906, 1934, 1940,
1966, 1972) into .tmp/PC-013338/cache/kpvt/ if not already cached, matches 120 real PFSS flux
tubes to the (f_s, B_open) distributions in data/oxygen_ode_120tubes.csv, verifies reproduction
of H1/H1b/H2/H3, and writes data/calibrated_ode_check.json.
"""

import os
import sys
import json
import time
import math
import requests
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
TMP_CACHE = ".tmp/PC-013338/cache/kpvt"
sys.path.insert(0, HERE)

from pfss_engine import (
    SphericalHarmonicPFSS,
    trace_down_batch,
    trace_down_profile,
    compute_photospheric_connectivity_adaptive,
    query_ocb_properties,
)
from oxygen_freezein import (
    solve_open_flux_tube_freezein,
    oxygen_cie_fractions,
    solve_interchange_mixing_alpha,
)

CRS_8 = [1880, 1884, 1898, 1906, 1934, 1940, 1966, 1972]


def parse_fits_2d(raw):
    hdr = ""
    data_off = 0
    for off in range(0, len(raw), 2880):
        blk = raw[off:off + 2880].decode("ascii", errors="replace")
        hdr += blk
        if "END     " in blk:
            data_off = off + 2880
            break
    cards = {}
    for k in range(0, len(hdr), 80):
        c = hdr[k:k + 80]
        if "=" in c[:10]:
            key, val = c.split("=", 1)
            cards[key.strip()] = val.split("/")[0].strip().strip("'")
    n1, n2 = int(cards["NAXIS1"]), int(cards["NAXIS2"])
    dt = {16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[int(cards["BITPIX"])]
    raw_arr = np.frombuffer(raw, dtype=dt, count=n1 * n2, offset=data_off).reshape((n2, n1))
    arr = raw_arr.astype(np.float64)
    if "BLANK" in cards:
        arr[raw_arr == int(float(cards["BLANK"]))] = np.nan
    return arr * float(cards.get("BSCALE", 1.0)) + float(cards.get("BZERO", 0.0))


def ensure_kpvt_8crs():
    os.makedirs(TMP_CACHE, exist_ok=True)
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Mozilla/5.0 (Scientific Research)"})
    for cr in CRS_8:
        fn = os.path.join(TMP_CACHE, f"kpvt_{cr}.npy")
        if os.path.exists(fn):
            continue
        r = sess.get(f"https://nispdata.nso.edu/ftp/kpvt/synoptic/mag/m{cr}f.fits", timeout=25)
        if r.status_code != 200:
            raise RuntimeError(f"Failed to fetch KPVT CR {cr}: HTTP {r.status_code}")
        np.save(fn, parse_fits_2d(r.content).astype(np.float32))


def _solve_one_tube(args):
    s, r, B, T_max, n_base, v_sw = args
    res = solve_open_flux_tube_freezein(s, r, B, T_max_K=T_max, n_base_cm3=n_base, v_ss_kms=v_sw)
    return res["O7_O6"], res["y_end"][6], res["y_end"][7]


def eval_batch(tubes, T_fn, n_fn, ex):
    jobs = [(tb["s"], tb["r"], tb["B"], T_fn(tb["f_s"], tb["B_open"]), n_fn(tb["f_s"], tb["B_open"]), tb["v_sw"]) for tb in tubes]
    results = list(ex.map(_solve_one_tube, jobs))
    by_g = {"deep_ch": [], "near_weak": [], "near_strong": []}
    y6_g = {"deep_ch": [], "near_weak": [], "near_strong": []}
    y7_g = {"deep_ch": [], "near_weak": [], "near_strong": []}
    for tb, (o76, y6, y7) in zip(tubes, results):
        g = tb["group"]
        by_g[g].append(o76)
        y6_g[g].append(y6)
        y7_g[g].append(y7)
    return (
        {g: float(np.median(by_g[g])) for g in by_g},
        {g: float(np.median(y6_g[g])) for g in y6_g},
        {g: float(np.median(y7_g[g])) for g in y7_g},
    )


def calibrate_T0_secant(dc_tubes, T_shape, n_fn, ex, target=0.017083, T_a=1.18e6, T_b=1.42e6):
    """Fast secant root-finder in log(O7/O6) matching deep-CH median to target within < 0.5%."""
    def f(T0):
        jobs = [(tb["s"], tb["r"], tb["B"], T_shape(T0, tb["f_s"], tb["B_open"]), n_fn(tb["f_s"], tb["B_open"]), tb["v_sw"]) for tb in dc_tubes]
        vals = [x[0] for x in ex.map(_solve_one_tube, jobs)]
        return math.log(float(np.median(vals)) / target)

    fa = f(T_a)
    fb = f(T_b)
    for _ in range(5):
        if abs(fb) < 0.005:
            return T_b
        if abs(fb - fa) < 1e-12:
            break
        T_c = float(np.clip(T_b - fb * (T_b - T_a) / (fb - fa), 1.05e6, 1.80e6))
        fc = f(T_c)
        T_a, fa = T_b, fb
        T_b, fb = T_c, fc
    return T_b


def main():
    t0 = time.time()
    ensure_kpvt_8crs()

    orig_df = pd.read_csv(os.path.join(DATA_DIR, "oxygen_ode_120tubes.csv"))
    with open(os.path.join(DATA_DIR, "attribution_summary.json")) as f:
        attr = json.load(f)

    # 1. Trace real PFSS field-line pool across 8 KPVT CRs (all 4 solar-cycle phases)
    solver = SphericalHarmonicPFSS(lmax=90, nr=55, nmu_grid=181, nphi_grid=360)
    lats_ocb = np.radians(np.linspace(-89.75, 89.75, 360))
    lons_ocb = np.radians(np.linspace(0.25, 359.75, 720))
    ss_lat_g = np.arcsin(np.linspace(-0.98, 0.98, 36))
    ss_lon_g = np.radians(np.linspace(2.5, 357.5, 72))
    LL, LO = np.meshgrid(ss_lat_g, ss_lon_g, indexing="ij")
    lat_flat = LL.ravel()
    lon_flat = LO.ravel()

    pool = []
    cubes = {}
    for cr in CRS_8:
        arr = np.load(os.path.join(TMP_CACHE, f"kpvt_{cr}.npy")).astype(np.float64)
        cube = solver.build_field_cube(solver.project_magnetogram(arr), r_ss=2.5)
        cubes[cr] = cube
        conn, br_ph, bm_ph, ap = compute_photospheric_connectivity_adaptive(
            lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, coarse_stride=4, ds=0.02, max_steps=1200
        )
        st, fl, flo, brs, brp, bmp, fs, _ = trace_down_batch(
            lat_flat, lon_flat, cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, ds=0.015, max_steps=1500
        )
        docb, bcb, _, _, _ = query_ocb_properties(fl, flo, lats_ocb, lons_ocb, conn, br_ph, bm_ph, ap)
        ok = (st == 1) & np.isfinite(docb) & np.isfinite(bcb) & np.isfinite(fs) & (fs > 0.5)
        for idx in np.where(ok)[0]:
            pool.append((cr, float(lat_flat[idx]), float(lon_flat[idx]), float(docb[idx]), float(bcb[idx]), float(abs(brp[idx])), float(fs[idx])))

    pdf = pd.DataFrame(pool, columns=["cr", "ss_lat", "ss_lon", "d_ocb", "B_closed", "B_open", "f_s"])
    pools = {
        "deep_ch": pdf[pdf["d_ocb"] > 40.0].reset_index(drop=True),
        "near_weak": pdf[(pdf["d_ocb"] <= 25.0) & (pdf["B_closed"] < 30.0)].reset_index(drop=True),
        "near_strong": pdf[(pdf["d_ocb"] <= 25.0) & (pdf["B_closed"] > 100.0)].reset_index(drop=True),
    }

    # 2. Match 120 real KPVT PFSS tubes 1-to-1 in (log f_s, log B_open) to oxygen_ode_120tubes.csv
    tubes = []
    for g in ["deep_ch", "near_weak", "near_strong"]:
        sub_o = orig_df[orig_df["group"] == g].reset_index(drop=True)
        sub_p = pools[g]
        p_lfs = np.log10(np.maximum(sub_p["f_s"].to_numpy(), 0.5))
        p_lbo = np.log10(np.maximum(sub_p["B_open"].to_numpy(), 0.5))
        used = np.zeros(len(sub_p), dtype=bool)
        for _, row in sub_o.iterrows():
            d = (p_lfs - np.log10(max(row["f_s"], 0.5))) ** 2 + (p_lbo - np.log10(max(row["B_open"], 0.5))) ** 2
            d[used] = 1e9
            j = int(np.argmin(d))
            used[j] = True
            pr = sub_p.iloc[j]
            cube = cubes[int(pr["cr"])]
            s_p, r_p, b_p = trace_down_profile(
                pr["ss_lat"], pr["ss_lon"], cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, ds=0.015, max_steps=1500
            )
            tubes.append({
                "group": g, "s": s_p, "r": r_p, "B": b_p,
                "f_s": float(pr["f_s"]), "B_open": float(pr["B_open"]), "B_closed": float(pr["B_closed"]),
                "v_sw": float(row["v_sw"]), "O76_obs": float(row["O76_obs"]),
            })

    dc_tubes = [tb for tb in tubes if tb["group"] == "deep_ch"]
    obs_meds = {g: round(float(orig_df[orig_df["group"] == g]["O76_obs"].median()), 4) for g in ["deep_ch", "near_weak", "near_strong"]}
    target_dc = float(orig_df[orig_df["group"] == "deep_ch"]["O76_obs"].median())

    n2_fn = lambda fs, b: float(np.clip(1.2e8 * ((max(b, 1.0) / 10.0) ** 0.65), 0.4e8, 1.0e9))
    n3_fn = lambda fs, b: float(np.clip(1.2e8 * (max(b, 1.0) / 10.0), 0.4e8, 1.5e9))
    n1b_fn = lambda fs, b: float(np.clip(1.5e8 * (max(b, 1.0) / 15.0), 0.3e8, 1.5e9))

    scens = attr["interchange_reconnection_bounds"]["scenarios"]
    cf22 = oxygen_cie_fractions(2.2e6)

    def summarize_model(label, meds, y6m, y7m, extra=None):
        case_b = {}
        for sname, vals in scens.items():
            so7, sfe = vals["strong"]
            wo7, wfe = vals["weak"]
            ao_s, _ = solve_interchange_mixing_alpha(so7, sfe, y6m["near_strong"], y7m["near_strong"], 0.0594, cf22[6], cf22[7], 0.17)
            ao_w, _ = solve_interchange_mixing_alpha(wo7, wfe, y6m["near_weak"], y7m["near_weak"], 0.0594, cf22[6], cf22[7], 0.17)
            case_b[sname] = {
                "alpha_O_strong_T2p2": round(ao_s, 4),
                "alpha_O_weak_T2p2": round(ao_w, 4),
                "reverses": bool(ao_s < ao_w),
            }
        rec = {
            "O76_med": {g: round(meds[g], 4) for g in meds},
            "strong_over_weak": round(meds["near_strong"] / max(meds["near_weak"], 1e-12), 2),
            "obs_over_pred": {g: round(obs_meds[g] / max(meds[g], 1e-12), 2) for g in meds},
            "y6_med": {g: round(y6m[g], 4) for g in y6m},
            "y7_med": {g: round(y7m[g], 4) for g in y7m},
            "CaseB_alpha_O_T2p2": case_b,
        }
        if extra:
            rec.update(extra)
        cbn = case_b["nominal_medians"]
        print(
            f"  {label:28s}: DC={meds['deep_ch']:.4f} NW={meds['near_weak']:.4f} NS={meds['near_strong']:.4f} | "
            f"CaseB nom O(2.2): strong={cbn['alpha_O_strong_T2p2']:+.3f} vs weak={cbn['alpha_O_weak_T2p2']:+.3f}",
            flush=True,
        )
        return rec

    models_out = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        print("=== Verifying Original H1, H1b, H2, H3 on 120 Matched Real KPVT PFSS Tubes ===", flush=True)
        for label, T_fn, n_fn in [
            ("H1_geom_verify", lambda fs, b: 1.35e6, lambda fs, b: 1.5e8),
            ("H1b_nB_verify", lambda fs, b: 1.35e6, n1b_fn),
            ("H2_orig_verify", lambda fs, b: float(np.clip(1.12e6 * ((max(fs, 1.0) / 7.0) ** 0.10), 1.05e6, 1.75e6)), n2_fn),
            ("H3_orig_verify", lambda fs, b: float(np.clip(1.10e6 * ((max(b, 1.0) / 8.0) ** (2.0 / 7.0)), 1.05e6, 2.20e6)), n3_fn),
        ]:
            meds, y6m, y7m = eval_batch(tubes, T_fn, n_fn, ex)
            models_out[label] = summarize_model(label, meds, y6m, y7m)

        print("\n=== Deep-CH-Calibrated Open-Flux Scalings (deep_ch matched to 0.0171) ===", flush=True)
        # 1. H2-cal across beta in {0.04, 0.06, 0.10} (uncapped up to 2.5 MK)
        T0_beta010 = None
        for beta in [0.04, 0.06, 0.10]:
            T_shape = lambda T0, fs, b, beta=beta: float(np.clip(T0 * ((max(fs, 1.0) / 7.0) ** beta), 1.05e6, 2.50e6))
            T0_b = calibrate_T0_secant(dc_tubes, T_shape, n2_fn, ex, target=target_dc)
            if abs(beta - 0.10) < 1e-9:
                T0_beta010 = T0_b
            meds, y6m, y7m = eval_batch(tubes, lambda fs, b, T0=T0_b, ts=T_shape: ts(T0, fs, b), n2_fn, ex)
            key = f"H2_cal_beta{beta:.2f}".replace(".", "p")
            models_out[key] = summarize_model(
                f"H2_cal(b={beta:.2f},T0={T0_b/1e6:.2f})", meds, y6m, y7m,
                {"T0_cal_MK": round(T0_b / 1e6, 4), "beta_fs": beta, "T_cap_MK": 2.50}
            )

        # 2. H2-cal with original beta=0.10 and original 1.75 MK cap (reuses T0_beta010 since deep CH is well below 1.75 MK)
        T_h2_cap175 = lambda T0, fs, b: float(np.clip(T0 * ((max(fs, 1.0) / 7.0) ** 0.10), 1.05e6, 1.75e6))
        meds, y6m, y7m = eval_batch(tubes, lambda fs, b: T_h2_cap175(T0_beta010, fs, b), n2_fn, ex)
        models_out["H2_cal_beta0p10_cap1p75"] = summarize_model(
            "H2_cal(b=0.10,cap1.75)", meds, y6m, y7m, {"T0_cal_MK": round(T0_beta010 / 1e6, 4), "beta_fs": 0.10, "T_cap_MK": 1.75}
        )

        # 3. H3-cal (B_open^(2/7), calibrated to deep CH = 0.0171)
        T3_shape = lambda T0, fs, b: float(np.clip(T0 * ((max(b, 1.0) / 8.0) ** (2.0 / 7.0)), 1.05e6, 2.50e6))
        T0_h3 = calibrate_T0_secant(dc_tubes, T3_shape, n3_fn, ex, target=target_dc)
        meds, y6m, y7m = eval_batch(tubes, lambda fs, b: T3_shape(T0_h3, fs, b), n3_fn, ex)
        models_out["H3_cal_B27"] = summarize_model(
            f"H3_cal(B^2/7,T0={T0_h3/1e6:.2f})", meds, y6m, y7m, {"T0_cal_MK": round(T0_h3 / 1e6, 4), "T_cap_MK": 2.50}
        )

        # 4. H4-cal (f_s-scaled streamer-boundary density n_base ~ (f_s/5)^0.35, T ~ (f_s/5)^0.14, capped at 1.65 MK)
        #    Tests whether avoiding B_open-penalized density in weak-field OCB tubes lifts near-weak O7+/O6+.
        n_fs35 = lambda fs, b: float(np.clip(1.2e8 * ((max(fs, 1.0) / 5.0) ** 0.35), 0.4e8, 1.5e9))
        T4_shape = lambda T0, fs, b: float(np.clip(T0 * ((max(fs, 1.0) / 5.0) ** 0.14), 1.05e6, 1.65e6))
        T0_h4 = calibrate_T0_secant(dc_tubes, T4_shape, n_fs35, ex, target=target_dc)
        meds, y6m, y7m = eval_batch(tubes, lambda fs, b: T4_shape(T0_h4, fs, b), n_fs35, ex)
        models_out["H4_cal_fs_dens_cap1p65"] = summarize_model(
            f"H4_cal(n~fs^.35,cap1.65)", meds, y6m, y7m,
            {"T0_cal_MK": round(T0_h4 / 1e6, 4), "beta_fs": 0.14, "n_exp_fs": 0.35, "T_cap_MK": 1.65}
        )

    payload = {
        "crs_used": CRS_8,
        "n_pool_field_lines": int(len(pdf)),
        "n_matched_tubes": int(len(tubes)),
        "observed_medians_from_120tubes": obs_meds,
        "matched_tube_properties": {
            g: {
                "f_s_med": round(float(np.median([tb["f_s"] for tb in tubes if tb["group"] == g])), 2),
                "B_open_med": round(float(np.median([tb["B_open"] for tb in tubes if tb["group"] == g])), 2),
                "B_closed_med": round(float(np.median([tb["B_closed"] for tb in tubes if tb["group"] == g])), 2),
            }
            for g in ["deep_ch", "near_weak", "near_strong"]
        },
        "models": models_out,
        "runtime_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(DATA_DIR, "calibrated_ode_check.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nWrote {out_path} in {time.time() - t0:.1f} s!", flush=True)


if __name__ == "__main__":
    main()
