"""
Full-mission (all 137 CRs, N=3,452 days) KPVT R_ss=2.5 spherical-harmonic convergence test:
l_max in {30, 60, 90, 120} (120 is ONE SIZE BEYOND production 90) on the exact production dataset.
Also checks full-mission matched-f_s Fe/O & O7+/O6+ at l_max = 120!
"""
import os, sys, json, time
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfss_engine import SphericalHarmonicPFSS, trace_down_batch, compute_photospheric_connectivity_adaptive, query_ocb_properties
from ulysses_data import build_daily_ulysses_dataset, ballistic_backmap
from run_attribution import matched_fs_analysis

TMP_BASE = ".tmp/PC-013338"
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def run_full_lmax(lmax, daily, ss_lat, ss_lon, cr_num):
    t0 = time.time()
    nmu_g = max(181, lmax + 61)
    nphi_g = max(360, 2 * lmax + 60)
    if nphi_g % 2 == 1:
        nphi_g += 1
    solver = SphericalHarmonicPFSS(lmax=lmax, nr=55, nmu_grid=nmu_g, nphi_grid=nphi_g)
    lats_ocb = np.radians(np.linspace(-89.75, 89.75, 360))
    lons_ocb = np.radians(np.linspace(0.25, 359.75, 720))

    n = len(daily)
    fp_lat = np.full(n, np.nan); fp_lon = np.full(n, np.nan)
    br_ss = np.full(n, np.nan); br_open = np.full(n, np.nan)
    fs_arr = np.full(n, np.nan); d_ocb = np.full(n, np.nan); b_cl = np.full(n, np.nan)

    for cr in sorted(np.unique(cr_num)):
        idxs = np.where(cr_num == cr)[0]
        arr = np.load(f"{TMP_BASE}/cache/kpvt/kpvt_{cr}.npy").astype(np.float64)
        cube = solver.build_field_cube(solver.project_magnetogram(arr), r_ss=2.5)
        st, fl, flo, brs, brp, _, fs, _ = trace_down_batch(
            np.radians(ss_lat[idxs]), np.radians(ss_lon[idxs]),
            cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, ds=0.015, max_steps=1500
        )
        conn, br_ph, bm_ph, ap = compute_photospheric_connectivity_adaptive(
            lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, coarse_stride=4, ds=0.02, max_steps=1200
        )
        docb, bcb, _, _, _ = query_ocb_properties(fl, flo, lats_ocb, lons_ocb, conn, br_ph, bm_ph, ap)
        ok = (st == 1)
        fp_lat[idxs[ok]] = np.degrees(fl[ok])
        fp_lon[idxs[ok]] = np.degrees(flo[ok])
        br_ss[idxs[ok]] = brs[ok]
        br_open[idxs[ok]] = np.abs(brp[ok])
        fs_arr[idxs[ok]] = fs[ok]
        d_ocb[idxs[ok]] = docb[ok]
        b_cl[idxs[ok]] = bcb[ok]

    df = daily.copy()
    df["fp_lat"] = fp_lat; df["fp_lon"] = fp_lon; df["br_ss"] = br_ss
    df["B_open_cal"] = br_open; df["f_s"] = fs_arr; df["d_ocb"] = d_ocb; df["B_closed_cal"] = b_cl

    ok = np.isfinite(d_ocb) & np.isfinite(b_cl)
    near = ok & (d_ocb <= 25.0)
    ms = near & (b_cl > 100.0); mw = near & (b_cl < 30.0)
    o76 = daily["O7_O6"].to_numpy(); feo = daily["Fe_O"].to_numpy(); br_obs = daily["Br_med"].to_numpy()
    pol_m = ok & np.isfinite(br_obs) & (np.abs(br_obs) > 0.05)
    pol_hit = float(np.mean((br_ss[pol_m] * br_obs[pol_m]) > 0))

    u1, p1 = mannwhitneyu(o76[ms], o76[mw])
    u2, p2 = mannwhitneyu(feo[ms], feo[mw])
    cd1 = float(2.0 * u1 / (np.sum(ms) * np.sum(mw)) - 1.0)
    cd2 = float(2.0 * u2 / (np.sum(ms) * np.sum(mw)) - 1.0)

    # Also compute matched-f_s check at lmax=90 and 120
    mfs = None
    if lmax in (90, 120):
        mres = matched_fs_analysis(df, b_col="B_closed_cal")
        mfs = {
            "caliper_n_pairs": mres["caliper_matched_fs"]["n_pairs"],
            "caliper_O76_ratio": mres["caliper_matched_fs"]["O7_O6"]["ratio"],
            "caliper_O76_p": mres["caliper_matched_fs"]["O7_O6"]["p_mwu"],
            "caliper_FeO_ratio": mres["caliper_matched_fs"]["Fe_O"]["ratio"],
            "caliper_FeO_p": mres["caliper_matched_fs"]["Fe_O"]["p_mwu"],
            "cmh_O76_d": mres["cmh_stratified_fs"]["weighted_O76_cliff_d"],
            "cmh_FeO_d": mres["cmh_stratified_fs"]["weighted_FeO_cliff_d"],
        }

    rec = {
        "lmax": lmax,
        "n_valid": int(np.sum(ok)),
        "n_near": int(np.sum(near)),
        "n_strong": int(np.sum(ms)),
        "n_weak": int(np.sum(mw)),
        "pol_hit": round(pol_hit, 4),
        "O76_strong_med": round(float(np.median(o76[ms])), 5),
        "O76_weak_med": round(float(np.median(o76[mw])), 5),
        "O76_ratio": round(float(np.median(o76[ms]) / np.median(o76[mw])), 4),
        "O76_cliff_d": round(cd1, 4),
        "O76_p": float(p1),
        "FeO_strong_med": round(float(np.median(feo[ms])), 5),
        "FeO_weak_med": round(float(np.median(feo[mw])), 5),
        "FeO_ratio": round(float(np.median(feo[ms]) / np.median(feo[mw])), 4),
        "FeO_cliff_d": round(cd2, 4),
        "FeO_p": float(p2),
        "matched_fs": mfs,
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"  FULL KPVT R_ss=2.5 lmax={lmax:3d}: near={rec['n_near']}, Ns={rec['n_strong']}, Nw={rec['n_weak']}, pol={rec['pol_hit']*100:.2f}%, O76={rec['O76_ratio']:.3f}x(d={rec['O76_cliff_d']:+.3f}), FeO={rec['FeO_ratio']:.3f}x(d={rec['FeO_cliff_d']:+.3f}), t={rec['runtime_s']}s", flush=True)
    return rec, d_ocb, fp_lat, fp_lon


def main():
    daily = build_daily_ulysses_dataset()
    ss_lat, ss_lon, cr_num, _, _ = ballistic_backmap(daily, r_ss=2.5)
    out = {}
    arrays = {}
    for lm in [30, 60, 90, 120]:
        rec, docb, flat, flon = run_full_lmax(lm, daily, ss_lat, ss_lon, cr_num)
        out[str(lm)] = rec
        arrays[lm] = (docb, flat, flon)

    ref_d, ref_la, ref_lo = arrays[120]
    for lm in [30, 60, 90, 120]:
        d, la, lo = arrays[lm]
        ok = np.isfinite(d) & np.isfinite(ref_d)
        out[str(lm)]["med_abs_docb_diff_vs_120_Mm"] = round(float(np.median(np.abs(d[ok] - ref_d[ok]))), 3)
        out[str(lm)]["med_abs_fp_diff_vs_120_deg"] = round(float(np.median(np.hypot(la[ok] - ref_la[ok], (lo[ok] - ref_lo[ok] + 180) % 360 - 180))), 3)

    with open(os.path.join(OUT_DIR, "full_mission_lmax_convergence.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {os.path.join(OUT_DIR, 'full_mission_lmax_convergence.json')}!", flush=True)

if __name__ == "__main__":
    main()
