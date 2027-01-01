"""
Convergence & Limiting-Case Verification Suite for PC-013338.

Verifies:
  1. Analytic PFSS multipoles (dipole l=1, quadrupole l=2, octupole l=3, tilted dipole) at R_ss=1.5, 2.5, 3.5.
  2. Oxygen ionization CIE equilibrium limit & mass conservation (Voronov 1997 + Badnell 2006/2023).
  3. Spherical-harmonic truncation convergence: l_max in {30, 60, 90, 120} (120 = one size beyond production 90)
     on BOTH KPVT (24-CR balanced 4-phase subset) and SOHO/MDI (12-CR subset, 360x720 native).
  4. RK4 step-size convergence: ds in {0.04, 0.02, 0.01, 0.005} (0.005 = one step finer than production).
  5. Photospheric OCB grid convergence: 180x360, 360x720 (adaptive & exact brute-force), 540x1080 (one size beyond).
  6. Monte Carlo ballistic ensemble size convergence: N_mc in {10, 25, 50, 100, 200} (100 & 200 beyond production 50).

Outputs compact JSON table to data/convergence_summary.json.
"""

import os
import sys
import json
import time
import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfss_engine import (
    SphericalHarmonicPFSS,
    trace_down_batch,
    compute_photospheric_connectivity,
    compute_photospheric_connectivity_adaptive,
    query_ocb_properties,
    verify_analytic_multipoles,
)
from ulysses_data import build_daily_ulysses_dataset, ballistic_backmap
from oxygen_freezein import verify_oxygen_cie_and_ode

TMP_BASE = ".tmp/PC-013338"
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)

# Balanced 24-CR subset spanning all 4 solar-cycle phases (6 CRs per phase):
#   Descending: 1880-1885 (1994)
#   Minimum:    1896-1901 (1995)
#   Ascending:  1932-1937 (1998, also in MDI!)
#   Maximum:    1965-1970 (2000, also in MDI!)
CRS_24 = list(range(1880, 1886)) + list(range(1896, 1902)) + list(range(1932, 1938)) + list(range(1965, 1971))
CRS_MDI_12 = list(range(1932, 1938)) + list(range(1965, 1971))


def eval_subset(daily_sub, ss_lat, ss_lon, cr_num, obs, lmax, r_ss=2.5,
                nr=55, ds_down=0.015, ds_ocb=0.02, ocb_shape=(360, 720),
                adaptive=True, coarse_stride=4, b_scale=1.0):
    """Run PFSS mapping on subset and return footpoints, d_ocb, B_closed, f_s, and contrast stats."""
    t0 = time.time()
    nmu_g = max(181, lmax + 61)
    nphi_g = max(360, 2 * lmax + 60)
    # Keep nphi_g even
    if nphi_g % 2 == 1:
        nphi_g += 1
    solver = SphericalHarmonicPFSS(lmax=lmax, nr=nr, nmu_grid=nmu_g, nphi_grid=nphi_g)

    nlat_o, nlon_o = ocb_shape
    lats_ocb = np.radians(np.linspace(-90.0 + 90.0 / nlat_o, 90.0 - 90.0 / nlat_o, nlat_o))
    lons_ocb = np.radians(np.linspace(180.0 / nlon_o, 360.0 - 180.0 / nlon_o, nlon_o))

    n = len(daily_sub)
    fp_lat = np.full(n, np.nan); fp_lon = np.full(n, np.nan)
    br_ss = np.full(n, np.nan); fs_arr = np.full(n, np.nan)
    d_ocb = np.full(n, np.nan); b_cl = np.full(n, np.nan)

    for cr in sorted(np.unique(cr_num)):
        fn = f"{TMP_BASE}/cache/{obs}/{obs}_{cr}.npy"
        if not os.path.exists(fn):
            continue
        idxs = np.where(cr_num == cr)[0]
        arr = np.load(fn).astype(np.float64)
        c_lm = solver.project_magnetogram(arr)
        cube = solver.build_field_cube(c_lm, r_ss=r_ss)
        st, fl, flo, brs, brp, bmp, fs, _ = trace_down_batch(
            np.radians(ss_lat[idxs]), np.radians(ss_lon[idxs]),
            cube["Br"], cube["Btheta"], cube["Bphi"], r_ss, ds=ds_down, max_steps=int(30.0 / ds_down)
        )
        if adaptive:
            conn, br_ph, bm_ph, ap = compute_photospheric_connectivity_adaptive(
                lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"],
                r_ss, coarse_stride=coarse_stride, ds=ds_ocb, max_steps=int(25.0 / ds_ocb)
            )
        else:
            conn, br_ph, bm_ph, ap = compute_photospheric_connectivity(
                lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"],
                r_ss, ds=ds_ocb, max_steps=int(25.0 / ds_ocb)
            )
        docb, bcb, _, _, _ = query_ocb_properties(fl, flo, lats_ocb, lons_ocb, conn, br_ph, bm_ph, ap)
        ok = (st == 1)
        fp_lat[idxs[ok]] = np.degrees(fl[ok])
        fp_lon[idxs[ok]] = np.degrees(flo[ok])
        br_ss[idxs[ok]] = brs[ok]
        fs_arr[idxs[ok]] = fs[ok]
        d_ocb[idxs[ok]] = docb[ok]
        b_cl[idxs[ok]] = bcb[ok] * b_scale

    o76 = daily_sub["O7_O6"].to_numpy()
    feo = daily_sub["Fe_O"].to_numpy()
    br_obs = daily_sub["Br_med"].to_numpy()
    ok_all = np.isfinite(d_ocb) & np.isfinite(b_cl)
    near = ok_all & (d_ocb <= 25.0)
    ms = near & (b_cl > 100.0)
    mw = near & (b_cl < 30.0)
    pol_m = ok_all & np.isfinite(br_obs) & (np.abs(br_obs) > 0.05)
    pol_hit = float(np.mean((br_ss[pol_m] * br_obs[pol_m]) > 0))

    if np.sum(ms) >= 5 and np.sum(mw) >= 5:
        o7_rat = float(np.median(o76[ms]) / np.median(o76[mw]))
        fe_rat = float(np.median(feo[ms]) / np.median(feo[mw]))
        u1, _ = mannwhitneyu(o76[ms], o76[mw])
        u2, _ = mannwhitneyu(feo[ms], feo[mw])
        cd1 = float(2.0 * u1 / (np.sum(ms) * np.sum(mw)) - 1.0)
        cd2 = float(2.0 * u2 / (np.sum(ms) * np.sum(mw)) - 1.0)
    else:
        o7_rat = fe_rat = cd1 = cd2 = np.nan

    return {
        "fp_lat": fp_lat, "fp_lon": fp_lon, "d_ocb": d_ocb, "b_cl": b_cl, "f_s": fs_arr,
        "summary": {
            "n_valid": int(np.sum(ok_all)),
            "n_near": int(np.sum(near)),
            "n_strong": int(np.sum(ms)),
            "n_weak": int(np.sum(mw)),
            "pol_hit": round(pol_hit, 4),
            "O76_ratio": round(o7_rat, 4),
            "O76_cliff_d": round(cd1, 4),
            "FeO_ratio": round(fe_rat, 4),
            "FeO_cliff_d": round(cd2, 4),
            "runtime_s": round(time.time() - t0, 2),
        }
    }


def main():
    t_start = time.time()
    print("=== 1. Analytic Multipoles & Oxygen CIE Limiting Checks ===", flush=True)
    analytic_pfss = verify_analytic_multipoles()
    analytic_oxy = verify_oxygen_cie_and_ode()
    print("  Dipole R_ss=2.5 OCB err:", round(analytic_pfss[2.5]["dipole_ocb_err_deg"], 4),
          "deg; Oxy eq rel err:", analytic_oxy["eq_limit_rel_err"], flush=True)

    daily = build_daily_ulysses_dataset()
    ss_lat_all, ss_lon_all, cr_all, dt_all, _ = ballistic_backmap(daily, r_ss=2.5)

    m24 = np.isin(cr_all, CRS_24)
    d24 = daily[m24].reset_index(drop=True)
    sl24, slo24, cr24, dt24 = ss_lat_all[m24], ss_lon_all[m24], cr_all[m24], dt_all[m24]

    m12 = np.isin(cr_all, CRS_MDI_12)
    d12 = daily[m12].reset_index(drop=True)
    sl12, slo12, cr12 = ss_lat_all[m12], ss_lon_all[m12], cr_all[m12]

    print(f"\nSubset sizes: KPVT 24-CR = {len(d24)} days; MDI 12-CR = {len(d12)} days", flush=True)

    # 2. l_max convergence (30, 60, 90, 120 -- 120 is ONE SIZE BEYOND production 90)
    print("\n=== 2. Spherical Harmonic l_max Convergence (KPVT 24-CR & MDI 12-CR) ===", flush=True)
    lmax_kpvt = {}
    res_kpvt_objs = {}
    for lm in [30, 60, 90, 120]:
        r = eval_subset(d24, sl24, slo24, cr24, "kpvt", lmax=lm, b_scale=1.0)
        res_kpvt_objs[lm] = r
        lmax_kpvt[str(lm)] = r["summary"]
        print(f"  KPVT lmax={lm:3d}: {r['summary']}", flush=True)
    # Add pairwise drift vs lmax=120 reference
    ref = res_kpvt_objs[120]
    for lm in [30, 60, 90, 120]:
        r = res_kpvt_objs[lm]
        ok = np.isfinite(r["d_ocb"]) & np.isfinite(ref["d_ocb"])
        lmax_kpvt[str(lm)]["med_abs_docb_diff_vs_120_Mm"] = round(float(np.median(np.abs(r["d_ocb"][ok] - ref["d_ocb"][ok]))), 3)
        lmax_kpvt[str(lm)]["med_abs_fp_diff_vs_120_deg"] = round(float(np.median(np.hypot(r["fp_lat"][ok] - ref["fp_lat"][ok], (r["fp_lon"][ok] - ref["fp_lon"][ok] + 180) % 360 - 180))), 3)

    lmax_mdi = {}
    res_mdi_objs = {}
    for lm in [30, 60, 90, 120]:
        r = eval_subset(d12, sl12, slo12, cr12, "mdi", lmax=lm, b_scale=1.0 / 1.673)
        res_mdi_objs[lm] = r
        lmax_mdi[str(lm)] = r["summary"]
        print(f"  MDI  lmax={lm:3d}: {r['summary']}", flush=True)
    refm = res_mdi_objs[120]
    for lm in [30, 60, 90, 120]:
        r = res_mdi_objs[lm]
        ok = np.isfinite(r["d_ocb"]) & np.isfinite(refm["d_ocb"])
        lmax_mdi[str(lm)]["med_abs_docb_diff_vs_120_Mm"] = round(float(np.median(np.abs(r["d_ocb"][ok] - refm["d_ocb"][ok]))), 3)

    # 3. RK4 step-size ds convergence (0.04, 0.02, 0.01, 0.005 -- 0.005 is one size beyond)
    print("\n=== 3. RK4 Step-Size ds Convergence (KPVT 24-CR, lmax=90) ===", flush=True)
    ds_conv = {}
    ds_objs = {}
    for ds in [0.04, 0.02, 0.01, 0.005]:
        r = eval_subset(d24, sl24, slo24, cr24, "kpvt", lmax=90, ds_down=ds, ds_ocb=max(0.01, ds))
        ds_objs[ds] = r
        ds_conv[str(ds)] = r["summary"]
        print(f"  ds={ds:5.3f}: {r['summary']}", flush=True)
    ref_ds = ds_objs[0.005]
    for ds in [0.04, 0.02, 0.01, 0.005]:
        r = ds_objs[ds]
        ok = np.isfinite(r["d_ocb"]) & np.isfinite(ref_ds["d_ocb"])
        ds_conv[str(ds)]["med_abs_docb_diff_vs_0005_Mm"] = round(float(np.median(np.abs(r["d_ocb"][ok] - ref_ds["d_ocb"][ok]))), 4)
        ds_conv[str(ds)]["p95_abs_docb_diff_vs_0005_Mm"] = round(float(np.percentile(np.abs(r["d_ocb"][ok] - ref_ds["d_ocb"][ok]), 95)), 4)

    # 4. Photospheric OCB grid resolution + adaptive vs brute-force (180x360, 360x720 adapt, 360x720 exact, 540x1080)
    print("\n=== 4. Photospheric OCB Grid Resolution & Adaptive Exactness (KPVT 24-CR) ===", flush=True)
    ocb_conv = {}
    ocb_objs = {}
    for label, shape, adapt in [
        ("180x360_adapt", (180, 360), True),
        ("360x720_adapt", (360, 720), True),
        ("360x720_exact", (360, 720), False),
        ("540x1080_adapt", (540, 1080), True),
    ]:
        r = eval_subset(d24, sl24, slo24, cr24, "kpvt", lmax=90, ocb_shape=shape, adaptive=adapt)
        ocb_objs[label] = r
        ocb_conv[label] = r["summary"]
        print(f"  OCB {label:15s}: {r['summary']}", flush=True)
    ref_ocb = ocb_objs["540x1080_adapt"]
    for label in ocb_objs:
        r = ocb_objs[label]
        ok = np.isfinite(r["d_ocb"]) & np.isfinite(ref_ocb["d_ocb"])
        ocb_conv[label]["med_abs_docb_diff_vs_540x1080_Mm"] = round(float(np.median(np.abs(r["d_ocb"][ok] - ref_ocb["d_ocb"][ok]))), 4)
    # Exact adaptive vs brute force at 360x720
    ok_ab = np.isfinite(ocb_objs["360x720_adapt"]["d_ocb"]) & np.isfinite(ocb_objs["360x720_exact"]["d_ocb"])
    ocb_conv["360x720_adapt_vs_exact_max_d_err_Mm"] = round(float(np.max(np.abs(ocb_objs["360x720_adapt"]["d_ocb"][ok_ab] - ocb_objs["360x720_exact"]["d_ocb"][ok_ab]))), 4)
    ocb_conv["360x720_adapt_vs_exact_b_match_frac"] = round(float(np.mean(np.abs(ocb_objs["360x720_adapt"]["b_cl"][ok_ab] - ocb_objs["360x720_exact"]["b_cl"][ok_ab]) < 1e-6)), 5)

    # 5. Monte Carlo ensemble size convergence N_mc in {10, 25, 50, 100, 200} (200 beyond production 50)
    print("\n=== 5. Monte Carlo Ensemble Size Convergence (N_mc = 10..200, KPVT 24-CR) ===", flush=True)
    solver90 = SphericalHarmonicPFSS(lmax=90, nr=55, nmu_grid=181, nphi_grid=360)
    lats_ocb = np.radians(np.linspace(-89.75, 89.75, 360))
    lons_ocb = np.radians(np.linspace(0.25, 359.75, 720))
    n_max_mc = 200
    rng = np.random.default_rng(2026)
    n24 = len(d24)
    dl = rng.normal(0.0, 7.5, size=(n_max_mc, n24))
    vs = np.clip(rng.normal(1.0, 0.10, size=(n_max_mc, n24)), 0.6, 1.5)
    dla = rng.normal(0.0, 2.5, size=(n_max_mc, n24))
    mc_lon = np.mod(slo24[None, :] + (360.0 / 25.38) * dt24[None, :] * (1.0 / vs - 1.0) + dl, 360.0)
    mc_lat = np.clip(sl24[None, :] + dla, -89.5, 89.5)
    mc_docb = np.full((n_max_mc, n24), np.nan, dtype=np.float32)
    mc_bcal = np.full((n_max_mc, n24), np.nan, dtype=np.float32)

    for cr in sorted(np.unique(cr24)):
        idxs = np.where(cr24 == cr)[0]
        arr = np.load(f"{TMP_BASE}/cache/kpvt/kpvt_{cr}.npy").astype(np.float64)
        cube = solver90.build_field_cube(solver90.project_magnetogram(arr), r_ss=2.5)
        conn, br_ph, bm_ph, ap = compute_photospheric_connectivity_adaptive(
            lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, coarse_stride=4, ds=0.02, max_steps=1200
        )
        st, fl, flo, _, _, _, _, _ = trace_down_batch(
            np.radians(mc_lat[:, idxs].ravel()), np.radians(mc_lon[:, idxs].ravel()),
            cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, ds=0.015, max_steps=1500
        )
        docb, bcb, _, _, _ = query_ocb_properties(fl, flo, lats_ocb, lons_ocb, conn, br_ph, bm_ph, ap)
        m_cr = len(idxs)
        stk = (st == 1).reshape((n_max_mc, m_cr))
        mc_docb[:, idxs] = np.where(stk, docb.reshape((n_max_mc, m_cr)), np.nan)
        mc_bcal[:, idxs] = np.where(stk, bcb.reshape((n_max_mc, m_cr)), np.nan)

    o76_24 = d24["O7_O6"].to_numpy()
    feo_24 = d24["Fe_O"].to_numpy()
    o7_all, fe_all, cd1_all, cd2_all = [], [], [], []
    for k in range(n_max_mc):
        dk = mc_docb[k]; bk = mc_bcal[k]
        ok = np.isfinite(dk) & np.isfinite(bk) & (dk <= 25.0)
        ms = ok & (bk > 100.0); mw = ok & (bk < 30.0)
        if np.sum(ms) >= 5 and np.sum(mw) >= 5:
            o7_all.append(float(np.median(o76_24[ms]) / np.median(o76_24[mw])))
            fe_all.append(float(np.median(feo_24[ms]) / np.median(feo_24[mw])))
            u1, _ = mannwhitneyu(o76_24[ms], o76_24[mw])
            u2, _ = mannwhitneyu(feo_24[ms], feo_24[mw])
            cd1_all.append(float(2.0 * u1 / (np.sum(ms) * np.sum(mw)) - 1.0))
            cd2_all.append(float(2.0 * u2 / (np.sum(ms) * np.sum(mw)) - 1.0))

    mc_conv = {}
    for nmc in [10, 25, 50, 100, 200]:
        mc_conv[str(nmc)] = {
            "O76_ratio_med": round(float(np.median(o7_all[:nmc])), 4),
            "O76_ratio_se": round(float(np.std(o7_all[:nmc]) / np.sqrt(nmc)), 4),
            "O76_cliff_d_med": round(float(np.median(cd1_all[:nmc])), 4),
            "FeO_ratio_med": round(float(np.median(fe_all[:nmc])), 4),
            "FeO_ratio_se": round(float(np.std(fe_all[:nmc]) / np.sqrt(nmc)), 4),
            "FeO_cliff_d_med": round(float(np.median(cd2_all[:nmc])), 4),
        }
        print(f"  N_mc={nmc:3d}: {mc_conv[str(nmc)]}", flush=True)

    payload = {
        "analytic_pfss_multipoles": {str(k): v for k, v in analytic_pfss.items()},
        "analytic_oxygen_cie_and_ode": analytic_oxy,
        "lmax_convergence_kpvt_24cr": lmax_kpvt,
        "lmax_convergence_mdi_12cr": lmax_mdi,
        "rk4_ds_convergence_kpvt_24cr": ds_conv,
        "ocb_grid_convergence_kpvt_24cr": ocb_conv,
        "mc_ensemble_size_convergence_24cr": mc_conv,
        "total_runtime_s": round(time.time() - t_start, 2),
    }
    with open(os.path.join(OUT_DIR, "convergence_summary.json"), "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nConvergence suite complete in {time.time() - t_start:.1f} s!", flush=True)


if __name__ == "__main__":
    main()
