#!/usr/bin/env python3
"""
PC-002792 Companion Analysis: Pranav (2022, Appendix A.2) Degrade-Then-Smooth
Mask Null Ensembles (N_side = 16, 32, 64, 128 + Joint 56-bin LEE), Paired
Mask-Order Sensitivity Audit, Cold-Spot & Hemispherical Tests at N_side = 32,
and Persistence-Level Diagnostic of the PR3 NILC Southern Loop Excess.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  PYTHONUSERBASE=$PWD/.local python3 run_degfirst_mask_analysis.py
"""
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
local_sp = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(local_sp) and local_sp not in sys.path:
    sys.path.insert(0, local_sp)

import numpy as np
import healpy as hp
import gudhi
from scipy.spatial import cKDTree
from scipy.stats import skew

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import run_analysis as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "degfirst_mask_results.json")

NUS = ra.NUS
IDX_B0 = ra.IDX_B0
IDX_B1 = ra.IDX_B1
IDX_EC = ra.IDX_EC
CS_VEC = ra.CS_VEC

PRIMARY_MAPS = [
    "pr3_smica",
    "pr3_smica_nosz",
    "pr3_commander",
    "pr3_nilc",
    "pr3_sevem",
    "pr4_sevem",
    "pr3_sevem_070",
]


def min_p_across_bins(sim_sub):
    N, M = sim_sub.shape
    min_p = np.ones(N, dtype=np.float64)
    for j in range(M):
        col = sim_sub[:, j]
        vals_u, counts_u = np.unique(col, return_counts=True)
        cdf_le = np.cumsum(counts_u) / N
        cdf_ge = np.cumsum(counts_u[::-1])[::-1] / N
        p2_u = np.minimum(1.0, 2.0 * np.minimum(cdf_le, cdf_ge))
        idx_map = np.searchsorted(vals_u, col)
        np.minimum(min_p, p2_u[idx_map], out=min_p)
    return min_p


def extract_active_loops_with_locations(z_map, mask_bool, tris, nside, nu=-2.5):
    """Use GUDHI persistence pairs to list every interior loop (H_1 finite pair)
    and relative loop (H_0 -inf->finite pair) alive at threshold nu, with
    exact Galactic coordinates (l, b) of the birth/death simplex and distance to mask."""
    INF_G = -1e9
    EPS_INF = INF_G + 1e3
    t_cut = -nu
    g = -z_map.astype(np.float64).copy()
    g[mask_bool] = INF_G

    st = gudhi.SimplexTree()
    st.insert_batch(tris.T, np.full(len(tris), -1e10))
    for v in range(len(g)):
        st.assign_filtration([v], g[v])
    st.make_filtration_non_decreasing()
    st.compute_persistence(homology_coeff_field=2, min_persistence=-1.0)
    pairs = st.persistence_pairs()

    npix = hp.nside2npix(nside)
    vecs = np.vstack(hp.pix2vec(nside, np.arange(npix))).T
    tree_m = cKDTree(vecs[mask_bool])

    int_loops = []
    rel_loops = []
    for b_simp, d_simp in pairs:
        if len(d_simp) == 0:
            continue
        dim = len(b_simp) - 1
        b_val = st.filtration(b_simp)
        d_val = st.filtration(d_simp)
        if dim == 1 and (b_val >= EPS_INF) and (b_val <= t_cut) and (d_val > t_cut):
            # Interior cold-spot loop: death triangle d_simp contains the cold-spot local minimum vertex
            # (the vertex with largest g = -z, i.e., coldest z in the enclosed basin)
            v_cold = max(d_simp, key=lambda v: g[v])
            th, ph = hp.pix2ang(nside, v_cold)
            l_deg = float(np.degrees(ph))
            b_deg = float(90.0 - np.degrees(th))
            d_chord, _ = tree_m.query(vecs[v_cold])
            dist_mask_deg = float(np.degrees(2.0 * np.arcsin(np.clip(0.5 * d_chord, 0.0, 1.0))))
            int_loops.append({
                "nu_birth_saddle": float(-b_val),
                "nu_death_min": float(-d_val),
                "cold_pix": int(v_cold),
                "l_deg": l_deg,
                "b_deg": b_deg,
                "z_at_cold_pix": float(z_map[v_cold]),
                "dist_to_mask_deg": dist_mask_deg,
            })
        elif dim == 0 and (b_val < EPS_INF) and (d_val > EPS_INF) and (d_val <= t_cut):
            # Relative mask-bridging loop
            rel_loops.append({
                "nu_bridge": float(-d_val),
                "edge": [int(x) for x in d_simp],
            })

    int_loops.sort(key=lambda x: x["nu_death_min"])
    return int_loops, rel_loops


def eval_ensemble_against_maps(b0_s, b1_s, b1i_s, b1r_s, ec_s, rms_s, real_maps_scale, include_hm=False):
    N_S = b0_s.shape[0]
    min_p_b0 = min_p_across_bins(b0_s[:, IDX_B0])
    min_p_b1 = min_p_across_bins(b1_s[:, IDX_B1])
    min_p_both = np.minimum(min_p_b0, min_p_b1)

    ens_out = {
        "N_sim": N_S,
        "rms_mean": float(rms_s.mean()),
        "rms_std": float(rms_s.std()),
        "b0_mean": b0_s.mean(axis=0).tolist(),
        "b0_std": b0_s.std(axis=0).tolist(),
        "b1_mean": b1_s.mean(axis=0).tolist(),
        "b1_std": b1_s.std(axis=0).tolist(),
        "b1_int_mean": b1i_s.mean(axis=0).tolist(),
        "b1_int_std": b1i_s.std(axis=0).tolist(),
        "b1_rel_mean": b1r_s.mean(axis=0).tolist(),
        "b1_rel_std": b1r_s.std(axis=0).tolist(),
        "b1_skew": [float(skew(b1_s[:, j])) for j in range(len(NUS))],
        "b1_int_var_over_mean": [float(b1i_s[:, j].var() / max(b1i_s[:, j].mean(), 1e-9)) for j in range(len(NUS))],
        "ec_mean": ec_s.mean(axis=0).tolist(),
        "ec_std": ec_s.std(axis=0).tolist(),
        "maps_eval": {},
    }

    for mname, mdat in real_maps_scale.items():
        if (not include_hm) and mname in ("pr3_smica_hm1", "pr3_smica_hm2"):
            continue
        b0_o = np.array(mdat["b0"], dtype=np.int32)
        b1_o = np.array(mdat["b1"], dtype=np.int32)
        ec_o = np.array(mdat["ec"], dtype=np.int32)

        z_b0 = [(float(b0_o[j] - b0_s[:, j].mean()) / max(float(b0_s[:, j].std()), 1e-9)) for j in IDX_B0]
        z_b1 = [(float(b1_o[j] - b1_s[:, j].mean()) / max(float(b1_s[:, j].std()), 1e-9)) for j in IDX_B1]
        p2_b0 = [ra.two_sided_emp_p(b0_o[j], b0_s[:, j])["p_twosided"] for j in IDX_B0]
        p2_b1 = [ra.two_sided_emp_p(b1_o[j], b1_s[:, j])["p_twosided"] for j in IDX_B1]
        min_p0_o = float(min(p2_b0))
        best_nu0 = float(NUS[IDX_B0[int(np.argmin(p2_b0))]])
        min_p1_o = float(min(p2_b1))
        best_nu1 = float(NUS[IDX_B1[int(np.argmin(p2_b1))]])

        ens_out["maps_eval"][mname] = {
            "b0_z_max_abs": float(max(z_b0, key=abs)),
            "b0_best_nu": best_nu0,
            "b0_p2_min": min_p0_o,
            "b0_p_LEE_scale": float(np.mean(min_p_b0 <= min_p0_o)),
            "b1_z_max_abs": float(max(z_b1, key=abs)),
            "b1_best_nu": best_nu1,
            "b1_p2_min": min_p1_o,
            "b1_p_LEE_scale": float(np.mean(min_p_b1 <= min_p1_o)),
            "both_p_LEE_scale": float(np.mean(min_p_both <= min(min_p0_o, min_p1_o))),
            "chi2_b0": ra.mahalanobis_stats(b0_o[IDX_B0], b0_s[:, IDX_B0]),
            "chi2_b1": ra.mahalanobis_stats(b1_o[IDX_B1], b1_s[:, IDX_B1]),
            "chi2_ec": ra.mahalanobis_stats(ec_o[IDX_EC], ec_s[:, IDX_EC]),
            "nu_m3p0_b1": {"obs": int(b1_o[0]), "z": float(z_b1[0]), **ra.two_sided_emp_p(b1_o[0], b1_s[:, 0])},
            "nu_m2p5_b1": {"obs": int(b1_o[1]), "z": float(z_b1[1]), **ra.two_sided_emp_p(b1_o[1], b1_s[:, 1])},
            "nu_m2p0_b1": {"obs": int(b1_o[2]), "z": float(z_b1[2]), **ra.two_sided_emp_p(b1_o[2], b1_s[:, 2])},
            "nu_p0p5_b0": {"obs": int(b0_o[7]), "z": float(z_b0[1]), **ra.two_sided_emp_p(b0_o[7], b0_s[:, 7])},
        }

    return ens_out


def main():
    t0 = time.time()
    bundle = np.load(os.path.join(DATA_DIR, "planck_multiscale_bundle.npz"))
    with open(os.path.join(DATA_DIR, "metadata.json")) as f:
        meta = json.load(f)
    th = np.loadtxt(os.path.join(DATA_DIR, "planck_theory_cl.txt"))
    obs_tt = np.loadtxt(os.path.join(DATA_DIR, "planck_tt_full.txt"))

    LMAX_MAX = 512
    Cl_th = np.zeros(LMAX_MAX + 1)
    ells_th = th[:LMAX_MAX - 1, 0].astype(int)
    Cl_th[ells_th] = th[:LMAX_MAX - 1, 1] * (2.0 * np.pi) / (ells_th * (ells_th + 1))

    Cl_obs = np.zeros(LMAX_MAX + 1)
    ells_o = obs_tt[:LMAX_MAX - 1, 0].astype(int)
    Cl_obs[ells_o] = obs_tt[:LMAX_MAX - 1, 1] * (2.0 * np.pi) / (ells_o * (ells_o + 1))

    SCALES = [(16, 640), (32, 320), (64, 160), (128, 80)]
    tri_cache = {}
    mk_df_cache = {}
    mk_sm_cache = {}
    for nside, fwhm in SCALES:
        tri_cache[nside] = ra.build_triangulation_with_dual(nside)
        mk_df_cache[nside] = bundle[f"mask_common_degfirst_sm{fwhm}_ns{nside}"] < 0.9
        mk_sm_cache[nside] = bundle[f"mask_common_sm{fwhm}_ns{nside}"] < 0.9

    results = {
        "mask_comparison_all_scales": {},
        "verification_gudhi_euler_degfirst": {},
        "real_maps_degfirst_all_scales": {},
        "degfirst_ensembles": {},
        "paired_mask_order_sensitivity_ns32": {},
        "independent_seed_check_ns32_degfirst": {},
        "convergence_tables_degfirst": {},
        "coldspot_ablation_ns32_degfirst": {},
        "hemisphere_ns32_degfirst": {},
        "nilc_southern_diagnostic_ns32": {},
        "ns128_north_real_map_mask_comparison": {},
        "joint_multiscale_lee_degfirst": {},
    }

    # =========================================================================
    # 0. EXACT VERIFICATION & REAL-MAP COUNTS ON deg_then_smooth (ALL 4 SCALES)
    # =========================================================================
    print("=== [0] Verifying deg_then_smooth Masks vs GUDHI/Euler & Real Maps ===", flush=True)
    for nside, fwhm in SCALES:
        tris, edges, dedges = tri_cache[nside]
        mk_df = mk_df_cache[nside]
        mk_sm = mk_sm_cache[nside]
        unm_df = ~mk_df
        nc_df = int(ra.count_mask_components(mk_df, edges))
        nc_sm = int(ra.count_mask_components(mk_sm, edges))
        diff_pix = int(np.sum(mk_df != mk_sm))
        results["mask_comparison_all_scales"][f"ns{nside}"] = {
            "fwhm_arcmin": fwhm,
            "npix": int(len(mk_df)),
            "degfirst_f_unm_pct": float(100.0 * unm_df.mean()),
            "degfirst_n_mask_comp": nc_df,
            "degfirst_b1_rel_floor": nc_df - 1,
            "smoothfirst_f_unm_pct": float(100.0 * (~mk_sm).mean()),
            "smoothfirst_n_mask_comp": nc_sm,
            "smoothfirst_b1_rel_floor": nc_sm - 1,
            "n_diff_pixels": diff_pix,
            "pct_diff_pixels": float(100.0 * diff_pix / len(mk_df)),
        }

        if nside in (16, 32, 64):
            m = bundle[f"pr3_smica_sm{fwhm}_ns{nside}"].astype(np.float64)
            z = (m - m[unm_df].mean()) / m[unm_df].std()
            b0, b1, b2, b1i, b1r = ra.fast_relative_betti_s2(z, mk_df, tris, edges, dedges, NUS)
            g0, g1, g2, g1i, g1r = ra.gudhi_relative_betti_verify(z, mk_df, tris, NUS)
            ec_dir = ra.direct_relative_euler(z, mk_df, tris, edges, NUS)
            assert np.array_equal(b0, g0) and np.array_equal(b1, g1) and np.array_equal(b2, g2)
            assert np.array_equal(b1i, g1i) and np.array_equal(b1r, g1r)
            assert np.array_equal(b0 - b1 + b2, ec_dir)
            results["verification_gudhi_euler_degfirst"][f"ns{nside}"] = True

        scale_maps = {}
        for mname in meta["maps"]:
            m = bundle[f"{mname}_sm{fwhm}_ns{nside}"].astype(np.float64)
            mu, sd = float(m[unm_df].mean()), float(m[unm_df].std())
            z = (m - mu) / sd
            b0, b1, b2, b1i, b1r = ra.fast_relative_betti_s2(z, mk_df, tris, edges, dedges, NUS)
            scale_maps[mname] = {
                "rms_uK": sd,
                "b0": b0.tolist(),
                "b1": b1.tolist(),
                "b2": b2.tolist(),
                "b1_int": b1i.tolist(),
                "b1_rel": b1r.tolist(),
                "ec": (b0 - b1 + b2).tolist(),
            }
        results["real_maps_degfirst_all_scales"][f"ns{nside}"] = scale_maps
        print(
            f"  ns{nside:3d}: degfirst floor={nc_df-1:3d} vs smoothfirst {nc_sm-1:3d} "
            f"(diff={diff_pix} pix, {100*diff_pix/len(mk_df):.2f}%) | "
            f"SMICA b1(-2.5)={scale_maps['pr3_smica']['b1'][1]} ({scale_maps['pr3_smica']['b1_int'][1]}+{scale_maps['pr3_smica']['b1_rel'][1]}), "
            f"b0(0.5)={scale_maps['pr3_smica']['b0'][7]}",
            flush=True,
        )

    # =========================================================================
    # 1. CONVERGED deg_then_smooth ENSEMBLES AT ALL 4 SCALES
    #    (N_side=16,32: 20,000 LCDM + 10,000 PhaseRand; N_side=64: 5,000+2,000; N_side=128: 2,000+1,000)
    # =========================================================================
    print("\n=== [1] Converged deg_then_smooth Ensembles (ns16, ns32, ns64, ns128) ===", flush=True)
    SIM_COUNTS = {
        16: (20_000, 10_000),
        32: (20_000, 10_000),
        64: (5_000, 2_000),
        128: (2_000, 1_000),
    }

    for nside, fwhm in SCALES:
        t_s = time.time()
        tris, edges, dedges = tri_cache[nside]
        mk_df = mk_df_cache[nside]
        unm_df = ~mk_df
        mk_sm = mk_sm_cache[nside]
        unm_sm = ~mk_sm
        n_lcdm, n_pr = SIM_COUNTS[nside]
        lmax_g = min(3 * nside * 2, LMAX_MAX)
        bl = hp.gauss_beam(np.radians(fwhm / 60.0), lmax=lmax_g)
        scale_res = {}

        for ens_name, Cl_src, N_S, seed in [
            ("LCDM_Gaussian", Cl_th, n_lcdm, 20260600 + nside),
            ("PhaseRand_PlanckCl", Cl_obs, n_pr, 20260700 + nside),
        ]:
            np.random.seed(seed)
            Cl_sm = Cl_src[:lmax_g + 1] * (bl**2)
            b0_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            b1_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            b1i_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            b1r_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            ec_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            rms_s = np.empty(N_S, dtype=np.float64)

            # On ns32 LCDM, also evaluate paired smooth_then_deg on the exact same 20,000 skies!
            do_paired = (nside == 32 and ens_name == "LCDM_Gaussian")
            if do_paired:
                b1_sm_m25 = np.empty(N_S, dtype=np.int32)
                b1i_sm_m25 = np.empty(N_S, dtype=np.int32)
                rms_sm = np.empty(N_S, dtype=np.float64)

            for k in range(N_S):
                ms = hp.synfast(Cl_sm, nside, lmax=lmax_g, pixwin=False, new=True)
                mu, sd = float(ms[unm_df].mean()), float(ms[unm_df].std())
                rms_s[k] = sd
                z = (ms - mu) / sd
                a0, a1, a2, a1i, a1r = ra.fast_relative_betti_s2(z, mk_df, tris, edges, dedges, NUS)
                b0_s[k] = a0
                b1_s[k] = a1
                b1i_s[k] = a1i
                b1r_s[k] = a1r
                ec_s[k] = a0 - a1 + a2

                if do_paired:
                    sd_p = float(ms[unm_sm].std())
                    rms_sm[k] = sd_p
                    z_p = (ms - float(ms[unm_sm].mean())) / sd_p
                    _, p1, _, p1i, _ = ra.fast_relative_betti_s2(z_p, mk_sm, tris, edges, dedges, NUS[1:2])
                    b1_sm_m25[k] = p1[0]
                    b1i_sm_m25[k] = p1i[0]

            ens_out = eval_ensemble_against_maps(
                b0_s, b1_s, b1i_s, b1r_s, ec_s, rms_s,
                results["real_maps_degfirst_all_scales"][f"ns{nside}"],
                include_hm=(ens_name == "LCDM_Gaussian"),
            )

            if nside == 32:
                v_tot = b1_s[:, 1]
                v_int = b1i_s[:, 1]
                ens_out["nu_m2p5_fano_total_b1"] = float(v_tot.var() / v_tot.mean())
                ens_out["nu_m2p5_fano_interior_b1"] = float(v_int.var() / v_int.mean())
                ens_out["nu_m2p5_b1_min"] = int(v_tot.min())
                ens_out["nu_m2p5_b1_rel_eq_floor_frac"] = float(np.mean(b1r_s[:, 1] == 18))
                ens_out["nu_m2p5_b1_int_pmf"] = {str(c): float(np.mean(v_int == c)) for c in range(0, 16)}

            if do_paired:
                diff_int = b1i_s[:, 1] - b1i_sm_m25
                diff_tot = b1_s[:, 1] - b1_sm_m25
                results["paired_mask_order_sensitivity_ns32"] = {
                    "N_sim": N_S,
                    "degfirst_b1_m2p5_mean": float(b1_s[:, 1].mean()),
                    "degfirst_b1_m2p5_std": float(b1_s[:, 1].std()),
                    "smoothfirst_b1_m2p5_mean": float(b1_sm_m25.mean()),
                    "smoothfirst_b1_m2p5_std": float(b1_sm_m25.std()),
                    "corr_b1_int_deg_vs_sm": float(np.corrcoef(b1i_s[:, 1], b1i_sm_m25)[0, 1]),
                    "delta_b1_int_mean": float(diff_int.mean()),
                    "delta_b1_int_std": float(diff_int.std()),
                    "frac_delta_b1_int_eq_0": float(np.mean(diff_int == 0)),
                    "frac_abs_delta_b1_int_ge_1": float(np.mean(np.abs(diff_int) >= 1)),
                    "frac_delta_b1_int_ge_plus1": float(np.mean(diff_int >= 1)),
                    "frac_delta_b1_int_le_minus1": float(np.mean(diff_int <= -1)),
                    "delta_b1_tot_mean": float(diff_tot.mean()),
                    "delta_b1_tot_std": float(diff_tot.std()),
                }

            if ens_name == "LCDM_Gaussian" and nside in (16, 32):
                rms_obs = results["real_maps_degfirst_all_scales"][f"ns{nside}"]["pr3_smica"]["rms_uK"]
                in_band = np.abs(rms_s - rms_obs) / rms_obs <= 0.08
                le_obs = rms_s <= rms_obs
                low10 = rms_s <= np.quantile(rms_s, 0.10)
                hi10 = rms_s >= np.quantile(rms_s, 0.90)
                b1_sm_m25_obs = results["real_maps_degfirst_all_scales"][f"ns{nside}"]["pr3_smica"]["b1"][1]
                b1_p4_m25_obs = results["real_maps_degfirst_all_scales"][f"ns{nside}"]["pr4_sevem"]["b1"][1]
                ens_out["variance_conditioning"] = {
                    "obs_rms_uK": rms_obs,
                    "obs_rms_p_lower": float(np.mean(rms_s <= rms_obs)),
                    "corr_rms_vs_b1_m2p5": float(np.corrcoef(rms_s, b1_s[:, 1])[0, 1]),
                    "corr_rms_vs_b1_m2p0": float(np.corrcoef(rms_s, b1_s[:, 2])[0, 1]),
                    "band_N": int(in_band.sum()),
                    "band_b1_m2p5_mean": float(b1_s[in_band, 1].mean()),
                    "band_b1_m2p5_std": float(b1_s[in_band, 1].std()),
                    "band_p_upper_smica_m2p5": float(np.mean(b1_s[in_band, 1] >= b1_sm_m25_obs)),
                    "band_p_upper_pr4_sevem_m2p5": float(np.mean(b1_s[in_band, 1] >= b1_p4_m25_obs)),
                    "le_obs_N": int(le_obs.sum()),
                    "le_obs_b1_m2p5_mean": float(b1_s[le_obs, 1].mean()),
                    "le_obs_p_upper_smica_m2p5": float(np.mean(b1_s[le_obs, 1] >= b1_sm_m25_obs)),
                    "low10_rms_b1_m2p5_mean": float(b1_s[low10, 1].mean()),
                    "low10_p_upper_smica_m2p5": float(np.mean(b1_s[low10, 1] >= b1_sm_m25_obs)),
                    "hi10_rms_b1_m2p5_mean": float(b1_s[hi10, 1].mean()),
                }

                conv_rows = []
                b1_sm_vec = np.array(results["real_maps_degfirst_all_scales"][f"ns{nside}"]["pr3_smica"]["b1"], dtype=np.int32)
                b1_p4_vec = np.array(results["real_maps_degfirst_all_scales"][f"ns{nside}"]["pr4_sevem"]["b1"], dtype=np.int32)
                for ns_c in [300, 600, 2000, 5000, 10000, 20000]:
                    sub = b1_s[:ns_c]
                    c_chi2_sm = ra.mahalanobis_stats(b1_sm_vec[IDX_B1], sub[:, IDX_B1])
                    c_chi2_p4 = ra.mahalanobis_stats(b1_p4_vec[IDX_B1], sub[:, IDX_B1])
                    conv_rows.append({
                        "N_sim": ns_c,
                        "b1_m2p5_mean": float(sub[:, 1].mean()),
                        "b1_m2p5_std": float(sub[:, 1].std()),
                        "smica_z_m2p5": float((b1_sm_vec[1] - sub[:, 1].mean()) / sub[:, 1].std()),
                        "smica_p_upper_m2p5": float(np.mean(sub[:, 1] >= b1_sm_vec[1])),
                        "smica_z_m3p0": float((b1_sm_vec[0] - sub[:, 0].mean()) / sub[:, 0].std()),
                        "smica_p_upper_m3p0": float(np.mean(sub[:, 0] >= b1_sm_vec[0])),
                        "smica_chi2_b1_p_theo": c_chi2_sm["p_theo"],
                        "smica_chi2_b1_p_emp": c_chi2_sm["p_emp"],
                        "pr4_sevem_z_m2p5": float((b1_p4_vec[1] - sub[:, 1].mean()) / sub[:, 1].std()),
                        "pr4_sevem_p_upper_m2p5": float(np.mean(sub[:, 1] >= b1_p4_vec[1])),
                        "pr4_sevem_chi2_b1_p_emp": c_chi2_p4["p_emp"],
                    })
                results["convergence_tables_degfirst"][f"ns{nside}_LCDM"] = conv_rows

            scale_res[ens_name] = ens_out
            sm_ev = ens_out["maps_eval"]["pr3_smica"]
            p4_ev = ens_out["maps_eval"]["pr4_sevem"]
            print(
                f"  [degfirst ns={nside:3d} {ens_name:18s} N={N_S:5d}] "
                f"SMICA b1(-2.5)={sm_ev['nu_m2p5_b1']['obs']} (z={sm_ev['nu_m2p5_b1']['z']:+.2f}, p_up={sm_ev['nu_m2p5_b1']['p_upper']:.4f}), "
                f"chi2_b1 p_emp={sm_ev['chi2_b1']['p_emp']:.4f}, b0(0.5)={sm_ev['nu_p0p5_b0']['obs']} (z={sm_ev['nu_p0p5_b0']['z']:+.2f}), "
                f"LEE={sm_ev['both_p_LEE_scale']:.4f} | "
                f"PR4 b1(-2.5)={p4_ev['nu_m2p5_b1']['obs']} (z={p4_ev['nu_m2p5_b1']['z']:+.2f}, p_up={p4_ev['nu_m2p5_b1']['p_upper']:.4f}), "
                f"chi2_b1 p_emp={p4_ev['chi2_b1']['p_emp']:.4f}",
                flush=True,
            )
            if "variance_conditioning" in ens_out:
                vc = ens_out["variance_conditioning"]
                print(
                    f"    Low-RMS cond: band(+-8%, N={vc['band_N']}): mean={vc['band_b1_m2p5_mean']:.3f}, "
                    f"p_up(SMICA)={vc['band_p_upper_smica_m2p5']:.4f} | "
                    f"rms<=obs(N={vc['le_obs_N']}): p_up={vc['le_obs_p_upper_smica_m2p5']:.4f} | "
                    f"low10%: p_up={vc['low10_p_upper_smica_m2p5']:.4f}",
                    flush=True,
                )

        results["degfirst_ensembles"][f"ns{nside}"] = scale_res
        print(f"  Finished degfirst ns={nside} in {time.time()-t_s:.1f}s", flush=True)

    # =========================================================================
    # 2. INDEPENDENT SEED CHECK AT N_side=32 deg_then_smooth (N_sim=20,000)
    # =========================================================================
    print("\n=== [2] Independent Seed Check at N_side=32 deg_then_smooth (N_sim=20,000) ===", flush=True)
    t_ind = time.time()
    nside, fwhm = 32, 320
    tris32, edges32, dedges32 = tri_cache[32]
    mk_df32 = mk_df_cache[32]
    unm_df32 = ~mk_df32
    lmax32 = 3 * 32 * 2
    Cl_sm32 = Cl_th[:lmax32 + 1] * (hp.gauss_beam(np.radians(fwhm / 60.0), lmax=lmax32)**2)
    np.random.seed(20262632)
    N_IND = 20_000
    b1_ind = np.empty(N_IND, dtype=np.int32)
    rms_ind = np.empty(N_IND, dtype=np.float64)
    for k in range(N_IND):
        ms = hp.synfast(Cl_sm32, 32, lmax=lmax32, pixwin=False, new=True)
        sd = float(ms[unm_df32].std())
        rms_ind[k] = sd
        z = (ms - float(ms[unm_df32].mean())) / sd
        _, a1, _, _, _ = ra.fast_relative_betti_s2(z, mk_df32, tris32, edges32, dedges32, NUS[1:2])
        b1_ind[k] = a1[0]
    rms_obs32 = results["real_maps_degfirst_all_scales"]["ns32"]["pr3_smica"]["rms_uK"]
    in_b_ind = np.abs(rms_ind - rms_obs32) / rms_obs32 <= 0.08
    results["independent_seed_check_ns32_degfirst"] = {
        "seed": 20262632,
        "N_sim": N_IND,
        "b1_m2p5_mean": float(b1_ind.mean()),
        "b1_m2p5_std": float(b1_ind.std()),
        "smica_27_z": float((27 - b1_ind.mean()) / b1_ind.std()),
        "smica_27_p_upper": float(np.mean(b1_ind >= 27)),
        "band_N": int(in_b_ind.sum()),
        "band_b1_m2p5_mean": float(b1_ind[in_b_ind].mean()),
        "band_p_upper_27": float(np.mean(b1_ind[in_b_ind] >= 27)),
    }
    print(
        f"  Indep seed 20262632 (N=20k): mean={b1_ind.mean():.4f}+/-{b1_ind.std():.4f}, "
        f"z(27)={(27-b1_ind.mean())/b1_ind.std():+.3f}, p_up={np.mean(b1_ind>=27):.4f}, "
        f"band_p_up={np.mean(b1_ind[in_b_ind]>=27):.4f} ({time.time()-t_ind:.1f}s)",
        flush=True,
    )

    # =========================================================================
    # 3. COLD SPOT ABLATION AT N_side=32 ON deg_then_smooth (N_sim=3,000)
    # =========================================================================
    print("\n=== [3] Cold Spot Ablation at N_side=32 on deg_then_smooth (N_sim=3,000) ===", flush=True)
    vecs32 = np.vstack(hp.pix2vec(32, np.arange(hp.nside2npix(32)))).T
    ang_cs32 = np.degrees(np.arccos(np.clip(vecs32 @ CS_VEC, -1.0, 1.0)))
    for rad_deg in [0.0, 10.0, 15.0]:
        mk_cs = mk_df32 | (ang_cs32 <= rad_deg) if rad_deg > 0 else mk_df32
        unm_cs = ~mk_cs
        obs_dict = {}
        for mn in ["pr3_smica", "pr3_sevem", "pr4_sevem"]:
            m = bundle[f"{mn}_sm320_ns32"].astype(np.float64)
            z = (m - m[unm_cs].mean()) / m[unm_cs].std()
            _, b1, _, b1i, b1r = ra.fast_relative_betti_s2(z, mk_cs, tris32, edges32, dedges32, NUS[:2])
            obs_dict[mn] = {
                "b1_m3p0": int(b1[0]), "b1i_m3p0": int(b1i[0]),
                "b1_m2p5": int(b1[1]), "b1i_m2p5": int(b1i[1]), "b1r_m2p5": int(b1r[1]),
            }
        np.random.seed(20263900 + int(rad_deg))
        N_CS = 3_000
        b1_cs = np.empty((N_CS, 2), dtype=np.int32)
        for k in range(N_CS):
            ms = hp.synfast(Cl_sm32, 32, lmax=lmax32, pixwin=False, new=True)
            z = (ms - ms[unm_cs].mean()) / ms[unm_cs].std()
            _, a1, _, _, _ = ra.fast_relative_betti_s2(z, mk_cs, tris32, edges32, dedges32, NUS[:2])
            b1_cs[k] = a1
        sm_d = obs_dict["pr3_smica"]
        p4_d = obs_dict["pr4_sevem"]
        results["coldspot_ablation_ns32_degfirst"][f"R_{int(rad_deg)}deg"] = {
            "f_unm_pct": float(100.0 * unm_cs.mean()),
            "n_mask_comp": int(ra.count_mask_components(mk_cs, edges32)),
            "sim_b1_m3p0_mean": float(b1_cs[:, 0].mean()),
            "sim_b1_m3p0_std": float(b1_cs[:, 0].std()),
            "sim_b1_m2p5_mean": float(b1_cs[:, 1].mean()),
            "sim_b1_m2p5_std": float(b1_cs[:, 1].std()),
            "smica_p_up_m3p0": float(np.mean(b1_cs[:, 0] >= sm_d["b1_m3p0"])),
            "smica_p_up_m2p5": float(np.mean(b1_cs[:, 1] >= sm_d["b1_m2p5"])),
            "smica_z_m2p5": float((sm_d["b1_m2p5"] - b1_cs[:, 1].mean()) / max(b1_cs[:, 1].std(), 1e-9)),
            "pr4_p_up_m2p5": float(np.mean(b1_cs[:, 1] >= p4_d["b1_m2p5"])),
            "pr4_z_m2p5": float((p4_d["b1_m2p5"] - b1_cs[:, 1].mean()) / max(b1_cs[:, 1].std(), 1e-9)),
            "obs": obs_dict,
        }
        print(
            f"  [ColdSpot degfirst R={rad_deg:4.1f}deg] SMICA b1(-2.5)={sm_d['b1_m2p5']}({sm_d['b1i_m2p5']}+{sm_d['b1r_m2p5']}), "
            f"z={(sm_d['b1_m2p5']-b1_cs[:,1].mean())/b1_cs[:,1].std():+.2f}, p_up={np.mean(b1_cs[:,1]>=sm_d['b1_m2p5']):.4f} | "
            f"PR4={p4_d['b1_m2p5']}({p4_d['b1i_m2p5']}+{p4_d['b1r_m2p5']}), p_up={np.mean(b1_cs[:,1]>=p4_d['b1_m2p5']):.4f}",
            flush=True,
        )

    # =========================================================================
    # 4. HEMISPHERICAL TEST AT N_side=32 ON deg_then_smooth (N_sim=5,000)
    # =========================================================================
    print("\n=== [4] Galactic Hemisphere Local-vs-Global Test at N_side=32 (deg_then_smooth, N_sim=5,000) ===", flush=True)
    theta32, _ = hp.pix2ang(32, np.arange(hp.nside2npix(32)))
    is_north32 = theta32 < (0.5 * np.pi)
    mk_N_df = mk_df32 | (~is_north32)
    mk_S_df = mk_df32 | is_north32
    unm_N_df = ~mk_N_df
    unm_S_df = ~mk_S_df

    real_h = {}
    for mn in PRIMARY_MAPS:
        m = bundle[f"{mn}_sm320_ns32"].astype(np.float64)
        mu_f, sd_f = float(m[unm_df32].mean()), float(m[unm_df32].std())
        mu_N, sd_N = float(m[unm_N_df].mean()), float(m[unm_N_df].std())
        mu_S, sd_S = float(m[unm_S_df].mean()), float(m[unm_S_df].std())
        z_g = (m - mu_f) / sd_f
        z_Nl = (m - mu_N) / sd_N
        z_Sl = (m - mu_S) / sd_S
        N_loc = ra.fast_relative_betti_s2(z_Nl, mk_N_df, tris32, edges32, dedges32, NUS)
        N_glo = ra.fast_relative_betti_s2(z_g, mk_N_df, tris32, edges32, dedges32, NUS)
        S_loc = ra.fast_relative_betti_s2(z_Sl, mk_S_df, tris32, edges32, dedges32, NUS)
        S_glo = ra.fast_relative_betti_s2(z_g, mk_S_df, tris32, edges32, dedges32, NUS)
        real_h[mn] = {
            "sd_full": sd_f, "sd_N": sd_N, "sd_S": sd_S, "ratio_sdN_sdS": float(sd_N / sd_S),
            "N_local": {"b0": N_loc[0].tolist(), "b1": N_loc[1].tolist(), "b1_int": N_loc[3].tolist(), "b1_rel": N_loc[4].tolist()},
            "N_global": {"b0": N_glo[0].tolist(), "b1": N_glo[1].tolist(), "b1_int": N_glo[3].tolist(), "b1_rel": N_glo[4].tolist()},
            "S_local": {"b0": S_loc[0].tolist(), "b1": S_loc[1].tolist(), "b1_int": S_loc[3].tolist(), "b1_rel": S_loc[4].tolist()},
            "S_global": {"b0": S_glo[0].tolist(), "b1": S_glo[1].tolist(), "b1_int": S_glo[3].tolist(), "b1_rel": S_glo[4].tolist()},
        }

    N_H = 5_000
    np.random.seed(20261132)
    sim_h = {
        k: np.empty((N_H, len(NUS)), dtype=np.int32)
        for k in ["N_loc_b0", "N_glo_b0", "S_loc_b0", "S_glo_b0", "N_loc_b1", "N_glo_b1", "S_loc_b1", "S_glo_b1"]
    }
    sd_rat_sim = np.empty(N_H)
    for k in range(N_H):
        ms = hp.synfast(Cl_sm32, 32, lmax=lmax32, pixwin=False, new=True)
        mf, sf = float(ms[unm_df32].mean()), float(ms[unm_df32].std())
        mN, sN = float(ms[unm_N_df].mean()), float(ms[unm_N_df].std())
        mS, sS = float(ms[unm_S_df].mean()), float(ms[unm_S_df].std())
        sd_rat_sim[k] = sN / sS
        zg = (ms - mf) / sf
        a0, a1, _, _, _ = ra.fast_relative_betti_s2((ms - mN) / sN, mk_N_df, tris32, edges32, dedges32, NUS)
        sim_h["N_loc_b0"][k] = a0; sim_h["N_loc_b1"][k] = a1
        a0, a1, _, _, _ = ra.fast_relative_betti_s2(zg, mk_N_df, tris32, edges32, dedges32, NUS)
        sim_h["N_glo_b0"][k] = a0; sim_h["N_glo_b1"][k] = a1
        a0, a1, _, _, _ = ra.fast_relative_betti_s2((ms - mS) / sS, mk_S_df, tris32, edges32, dedges32, NUS)
        sim_h["S_loc_b0"][k] = a0; sim_h["S_loc_b1"][k] = a1
        a0, a1, _, _, _ = ra.fast_relative_betti_s2(zg, mk_S_df, tris32, edges32, dedges32, NUS)
        sim_h["S_glo_b0"][k] = a0; sim_h["S_glo_b1"][k] = a1

    eval_h = {}
    for mn, md in real_h.items():
        e_m = {"ratio_sdN_sdS": md["ratio_sdN_sdS"], "p_ratio_sdN_sdS": float(np.mean(sd_rat_sim <= md["ratio_sdN_sdS"]))}
        for hem in ["N", "S"]:
            for mode in ["loc", "glo"]:
                mk_lbl = "local" if mode == "loc" else "global"
                b0_o = np.array(md[f"{hem}_{mk_lbl}"]["b0"])
                b1_o = np.array(md[f"{hem}_{mk_lbl}"]["b1"])
                b1i_o = np.array(md[f"{hem}_{mk_lbl}"]["b1_int"])
                b1r_o = np.array(md[f"{hem}_{mk_lbl}"]["b1_rel"])
                s0 = sim_h[f"{hem}_{mode}_b0"]
                s1 = sim_h[f"{hem}_{mode}_b1"]
                z0 = [(float(b0_o[j] - s0[:, j].mean()) / max(float(s0[:, j].std()), 1e-9)) for j in IDX_B0]
                z1 = [(float(b1_o[j] - s1[:, j].mean()) / max(float(s1[:, j].std()), 1e-9)) for j in IDX_B1]
                p0 = [ra.two_sided_emp_p(b0_o[j], s0[:, j])["p_twosided"] for j in IDX_B0]
                p1 = [ra.two_sided_emp_p(b1_o[j], s1[:, j])["p_twosided"] for j in IDX_B1]
                e_m[f"{hem}_{mode}"] = {
                    "b0_max_abs_z": float(max(z0, key=abs)),
                    "b0_min_p2": float(min(p0)),
                    "b1_max_abs_z": float(max(z1, key=abs)),
                    "b1_min_p2": float(min(p1)),
                    "b1_m2p5_obs": int(b1_o[1]),
                    "b1_int_m2p5_obs": int(b1i_o[1]),
                    "b1_rel_m2p5_obs": int(b1r_o[1]),
                    "b1_m2p5_z": float(z1[1]),
                    "b1_m2p5_p_up": float(np.mean(s1[:, 1] >= b1_o[1])),
                }
        eval_h[mn] = e_m
        print(
            f"  [Hemi degfirst ns32 {mn:15s}] S_loc={e_m['S_loc']['b1_m2p5_obs']}({e_m['S_loc']['b1_int_m2p5_obs']}+{e_m['S_loc']['b1_rel_m2p5_obs']}) "
            f"z={e_m['S_loc']['b1_m2p5_z']:+.2f} p={e_m['S_loc']['b1_m2p5_p_up']:.4f} -> "
            f"S_glo={e_m['S_glo']['b1_m2p5_obs']}({e_m['S_glo']['b1_int_m2p5_obs']}+{e_m['S_glo']['b1_rel_m2p5_obs']}) "
            f"z={e_m['S_glo']['b1_m2p5_z']:+.2f} p={e_m['S_glo']['b1_m2p5_p_up']:.4f}",
            flush=True,
        )

    sm_rat = real_h["pr3_smica"]["ratio_sdN_sdS"]
    low_rat = sd_rat_sim <= sm_rat
    results["hemisphere_ns32_degfirst"] = {
        "N_sim": N_H,
        "S_mask_comp": int(ra.count_mask_components(mk_S_df, edges32)),
        "N_mask_comp": int(ra.count_mask_components(mk_N_df, edges32)),
        "corr_sdN_over_sdS_vs_S_glo_b1_m2p5": float(np.corrcoef(sd_rat_sim, sim_h["S_glo_b1"][:, 1])[0, 1]),
        "corr_sdN_over_sdS_vs_S_loc_b1_m2p5": float(np.corrcoef(sd_rat_sim, sim_h["S_loc_b1"][:, 1])[0, 1]),
        "uncond_S_loc_b1_m2p5_mean": float(sim_h["S_loc_b1"][:, 1].mean()),
        "uncond_S_loc_b1_m2p5_std": float(sim_h["S_loc_b1"][:, 1].std()),
        "uncond_S_glo_b1_m2p5_mean": float(sim_h["S_glo_b1"][:, 1].mean()),
        "uncond_S_glo_b1_m2p5_std": float(sim_h["S_glo_b1"][:, 1].std()),
        "cond_asym_N": int(low_rat.sum()),
        "cond_asym_S_glo_b1_m2p5_mean": float(sim_h["S_glo_b1"][low_rat, 1].mean()),
        "cond_asym_p_up_smica_S_glo_b1_m2p5": float(np.mean(sim_h["S_glo_b1"][low_rat, 1] >= real_h["pr3_smica"]["S_global"]["b1"][1])),
        "maps_eval": eval_h,
    }

    # =========================================================================
    # 5. PERSISTENCE-LEVEL DIAGNOSTIC OF PR3 NILC SOUTHERN LOOP EXCESS (ns32)
    # =========================================================================
    print("\n=== [5] Persistence-Level Diagnostic of PR3 NILC Southern Loop Excess (ns32) ===", flush=True)
    nilc_diag = {}
    for mk_label, mk_base in [("smooth_then_deg", mk_sm_cache[32]), ("deg_then_smooth", mk_df32)]:
        mk_S = mk_base | is_north32
        unm_S = ~mk_S
        mk_N = mk_base | (~is_north32)
        unm_N = ~mk_N
        diag_m = {
            "S_mask_comp": int(ra.count_mask_components(mk_S, edges32)),
            "S_b1_rel_floor": int(ra.count_mask_components(mk_S, edges32) - 1),
            "maps_S_loc": {},
            "nilc_N_loc_b0_7bins": None,
        }
        for mn in PRIMARY_MAPS:
            m = bundle[f"{mn}_sm320_ns32"].astype(np.float64)
            z_Sl = (m - m[unm_S].mean()) / m[unm_S].std()
            int_l, rel_l = extract_active_loops_with_locations(z_Sl, mk_S, tris32, 32, nu=-2.5)
            diag_m["maps_S_loc"][mn] = {
                "sd_S_uK": float(m[unm_S].std()),
                "b1_total": len(int_l) + len(rel_l),
                "b1_int": len(int_l),
                "b1_rel": len(rel_l),
                "interior_loops": int_l,
            }
            if mn == "pr3_nilc":
                z_Nl = (m - m[unm_N].mean()) / m[unm_N].std()
                nb0, _, _, _, _ = ra.fast_relative_betti_s2(z_Nl, mk_N, tris32, edges32, dedges32, NUS)
                diag_m["nilc_N_loc_b0_7bins"] = nb0[IDX_B0].tolist()

        # Compare NILC's extra interior loops against SMICA z_Sl at the exact same pixels!
        m_sm = bundle["pr3_smica_sm320_ns32"].astype(np.float64)
        z_Sl_sm = (m_sm - m_sm[unm_S].mean()) / m_sm[unm_S].std()
        m_nl = bundle["pr3_nilc_sm320_ns32"].astype(np.float64)
        z_Sl_nl = (m_nl - m_nl[unm_S].mean()) / m_nl[unm_S].std()
        sm_pix_set = {x["cold_pix"] for x in diag_m["maps_S_loc"]["pr3_smica"]["interior_loops"]}
        extra_in_nilc = []
        for lp in diag_m["maps_S_loc"]["pr3_nilc"]["interior_loops"]:
            cp = lp["cold_pix"]
            # Check if within 8 degrees of any SMICA loop
            v_cp = vecs32[cp]
            min_ang = min(
                float(np.degrees(np.arccos(np.clip(v_cp @ vecs32[sp], -1.0, 1.0))))
                for sp in sm_pix_set
            ) if sm_pix_set else 180.0
            if min_ang > 8.0:
                extra_in_nilc.append({
                    **lp,
                    "smica_z_at_same_pix": float(z_Sl_sm[cp]),
                    "delta_T_nilc_minus_smica_uK": float(m_nl[cp] - m_sm[cp]),
                    "min_ang_to_smica_loop_deg": min_ang,
                })
        diag_m["extra_interior_loops_in_nilc_vs_smica"] = extra_in_nilc
        nilc_diag[mk_label] = diag_m
        print(
            f"  [NILC diag {mk_label}] S_floor={diag_m['S_b1_rel_floor']} | "
            f"SMICA S_loc={diag_m['maps_S_loc']['pr3_smica']['b1_total']} ({diag_m['maps_S_loc']['pr3_smica']['b1_int']}+{diag_m['maps_S_loc']['pr3_smica']['b1_rel']}) vs "
            f"NILC S_loc={diag_m['maps_S_loc']['pr3_nilc']['b1_total']} ({diag_m['maps_S_loc']['pr3_nilc']['b1_int']}+{diag_m['maps_S_loc']['pr3_nilc']['b1_rel']})",
            flush=True,
        )
        for ex in extra_in_nilc:
            print(
                f"    Extra NILC loop: (l={ex['l_deg']:.1f}, b={ex['b_deg']:.1f}), "
                f"z_NILC={ex['z_at_cold_pix']:.3f} vs z_SMICA={ex['smica_z_at_same_pix']:.3f} "
                f"(dT={ex['delta_T_nilc_minus_smica_uK']:+.2f} uK), dist_mask={ex['dist_to_mask_deg']:.1f} deg, "
                f"saddle={ex['nu_birth_saddle']:.3f}",
                flush=True,
            )

    results["nilc_southern_diagnostic_ns32"] = nilc_diag

    # =========================================================================
    # 6. N_side=128 NORTHERN REAL-MAP MASK-ORDER COMPARISON
    # =========================================================================
    tris128, edges128, dedges128 = tri_cache[128]
    theta128, _ = hp.pix2ang(128, np.arange(hp.nside2npix(128)))
    is_north128 = theta128 < (0.5 * np.pi)
    mk_N_sm128 = mk_sm_cache[128] | (~is_north128)
    mk_N_df128 = mk_df_cache[128] | (~is_north128)
    for mn in PRIMARY_MAPS:
        m = bundle[f"{mn}_sm80_ns128"].astype(np.float64)
        z_sm = (m - m[~mk_N_sm128].mean()) / m[~mk_N_sm128].std()
        z_df = (m - m[~mk_N_df128].mean()) / m[~mk_N_df128].std()
        b0_sm, _, _, _, _ = ra.fast_relative_betti_s2(z_sm, mk_N_sm128, tris128, edges128, dedges128, NUS[7:9])
        b0_df, _, _, _, _ = ra.fast_relative_betti_s2(z_df, mk_N_df128, tris128, edges128, dedges128, NUS[7:9])
        results["ns128_north_real_map_mask_comparison"][mn] = {
            "smoothfirst_N_loc_b0_p0p5": int(b0_sm[0]),
            "degfirst_N_loc_b0_p0p5": int(b0_df[0]),
            "smoothfirst_N_loc_b0_p1p0": int(b0_sm[1]),
            "degfirst_N_loc_b0_p1p0": int(b0_df[1]),
        }

    # =========================================================================
    # 7. JOINT 56-BIN MULTI-SCALE CORRELATED LEE ON deg_then_smooth (N_sim=2,000)
    # =========================================================================
    print("\n=== [7] Joint 56-Bin Multi-Scale Correlated LEE on deg_then_smooth (N_sim=2,000) ===", flush=True)
    t_j = time.time()
    N_JOINT = 2_000
    np.random.seed(20260800)
    lmax_j = 384
    bls_j = {ns: hp.gauss_beam(np.radians(fw / 60.0), lmax=lmax_j) for ns, fw in SCALES}
    feat_sims = np.empty((N_JOINT, 56), dtype=np.int32)
    for k in range(N_JOINT):
        alm = hp.synalm(Cl_th[:lmax_j + 1], lmax=lmax_j, new=True)
        for s_idx, (nside, fwhm) in enumerate(SCALES):
            tris, edges, dedges = tri_cache[nside]
            mk = mk_df_cache[nside]
            unm = ~mk
            ms = hp.alm2map(hp.almxfl(alm, bls_j[nside]), nside)
            z = (ms - ms[unm].mean()) / ms[unm].std()
            a0, a1, _, _, _ = ra.fast_relative_betti_s2(z, mk, tris, edges, dedges, NUS)
            feat_sims[k, s_idx * 14:s_idx * 14 + 7] = a0[IDX_B0]
            feat_sims[k, s_idx * 14 + 7:s_idx * 14 + 14] = a1[IDX_B1]

    min_p_joint_sim = min_p_across_bins(feat_sims)
    joint_maps = {}
    for mname in PRIMARY_MAPS:
        obs_56 = np.empty(56, dtype=np.int32)
        for s_idx, (nside, _) in enumerate(SCALES):
            md = results["real_maps_degfirst_all_scales"][f"ns{nside}"][mname]
            obs_56[s_idx * 14:s_idx * 14 + 7] = np.array(md["b0"])[IDX_B0]
            obs_56[s_idx * 14 + 7:s_idx * 14 + 14] = np.array(md["b1"])[IDX_B1]
        p2_obs = np.array([ra.two_sided_emp_p(obs_56[j], feat_sims[:, j])["p_twosided"] for j in range(56)])
        jbest = int(np.argmin(p2_obs))
        s_best, b_best = divmod(jbest, 14)
        ns_best = SCALES[s_best][0]
        kind_best = "b0" if b_best < 7 else "b1"
        nu_best = float(NUS[IDX_B0[b_best]] if b_best < 7 else NUS[IDX_B1[b_best - 7]])
        pmin_o = float(p2_obs[jbest])
        plee_global = float(np.mean(min_p_joint_sim <= pmin_o))
        joint_maps[mname] = {
            "best_nside": ns_best,
            "best_kind": kind_best,
            "best_nu": nu_best,
            "p2_local_min": pmin_o,
            "p_LEE_global_56bins": plee_global,
            "N_eff_56bins": float(plee_global / max(pmin_o, 1e-6)),
        }
        print(
            f"  [Joint 56-bin LEE degfirst {mname:15s}] best=ns{ns_best} {kind_best}(nu={nu_best:+.1f}) "
            f"p2_loc={pmin_o:.4f} -> p_LEE_global={plee_global:.4f}",
            flush=True,
        )
    results["joint_multiscale_lee_degfirst"] = {"N_sim": N_JOINT, "n_bins": 56, "maps": joint_maps}
    print(f"  Finished joint 56-bin LEE in {time.time()-t_j:.1f}s", flush=True)

    results["runtime_seconds"] = float(time.time() - t0)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL DONE in {results['runtime_seconds']:.1f}s -> saved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
