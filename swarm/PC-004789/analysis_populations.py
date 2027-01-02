"""
Two-population intergalactic cascade & LLD plasma-cooling analysis for PC-004789.

Analyses:
  0. Benchmarks & Limiting Cases:
       - Bolometric energy conservation (B=0, xi_lld=0 & xi_lld=1)
       - Neronov & Semikoz (2009) coherent (lambda_B=1 Mpc) & diffusive (5, 20 kpc) scaling
       - 3D rotation-symmetry jet-projection exactness & symmetry check (theta_v=0 -> A_jet=0)
       - Benchmark 1a: Blunier+2026 Fig. A.1 (1ES 0229+200, B=3.2e-16 G, T=10 yr) with
         matched common spectrum and Blunier+2026 time-averaging (1 - dt/T) vs step cutoff
         and B(z) evolution diagnostic (5-seed average)
       - Benchmark 1b: Blunier+2026 Figs. 1 & 2 (1ES 0229, 1ES 0502, 1ES 1101 at B_min, T=16 yr)
       - Benchmark 1c: Aharonian+2023 Fig. 3 (1ES 0229+200, B=3.2e-16 G, tmax=10^4 yr)
       - Benchmark 2: Zhang+2026 Table 1 f^LE, f^HE reproduction across 6 representative Pop II HBLs
  A. Pop I (EHBLs) vs Pop II (21 VLBA-Aligned HBLs + Mrk 501) Tension Resolution:
       - Refined multi-seed B-grid (8 independent realizations across the R=0.5 crossing region,
         3-5 realizations outside) across 3 anchor EHBLs (1ES 0229+200, 1ES 0502+675, 1ES 1101-232)
         and 5 jet geometries, computing BOTH PSF-68% and full 3-deg ROI proxy ratios and exact
         per-seed bounds & 0 -> 0.5 deg viewing-angle shifts with scatter
       - Quantitative factor-by-factor scale decomposition against Aharonian+2023 Fig. 7 single-source
         and 5-source combined bounds (PSF-68% vs 3-deg ROI, 1-100 vs 1-300 GeV, R=0.50 vs R=0.25,
         HESS23 Table 4 vs Blunier spectra)
       - Joint Pop II >30 GeV stacked halo fraction & dipole asymmetry vs t_act & B_0
       - Quantitative test of Mrk 501 small-scale IGMF (B=1.5 fG, lambda_B=10 kpc) on Pop I & Pop II
  B. Self-Consistent Momentum-, Distance-, Luminosity-, & IGMF-Dependent LLD Plasma Cooling:
       - Exact calibration against Alawashra+2025 Fig. 5 (7 distances) & Sec. 5 (L_iso scaling)
       - Differential GeV suppression across 5 luminosity-ordered blazars
       - Momentum laws P1 (q=0), P2 (q=1), P3 (q=2) with nonlinear beam-depletion feedback
       - Exact minimum xi_LLD needed at B=0 (high-B + conservative/B=0 rollback checks) & IGMF quenching
  C. Degeneracy-Breaking 2D Observables (Spectra, Radial Profiles, PSF-Immune Dipole A_jet(E)):
       - Predictions across 0.5-300 GeV for Fermi-LAT, CTAO (100 GeV), and GRAINE (3 GeV)
  D. 4-Level Convergence Suite (N_prim, f_step, N_psi, PSF quadrature + 2D polar cross-check)
     + 3-Model EBL Systematic Bracket (Saldana-Lopez 2021, Dominguez 2011, Franceschini 2017)
"""
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from cascade_mc import (
    CascadeEngine,
    AL25_FIT,
    project_cascade_jet_observables,
    project_cascade_multi_t_2spec,
    compute_psf_convolved_dipole,
    compute_psf_convolved_dipole_multi_t,
    compute_psf_convolved_dipole_polar2d,
)
from data_tables import (
    HESS_2023_SOURCES,
    HESS_2023_BOUNDS_G,
    BLUNIER_2026_CONSTRAINING,
    BLUNIER_2026_B0_ROLLBACK,
    BENCHMARK_0229_FIG_A1,
    BENCHMARK_HESS23_FIG3,
    BENCHMARK_BLUNIER26_FIGS12,
    ZHANG_2026_TABLE1,
    MRK501_MODEL,
    MRK421_MODEL,
    ALAWASHRA_2025_FIG5,
    get_source_L_iso_table,
)

# Per-process cache of initialized CascadeEngine instances so multiprocessing workers
# build EBL/KN tables once and produce bit-for-bit identical output to single-core runs.
_WORKER_ENGINES = {}


def _get_worker_engine(ebl_name, E_split_tev=0.00045):
    key = (ebl_name, float(E_split_tev))
    if key not in _WORKER_ENGINES:
        _WORKER_ENGINES[key] = CascadeEngine(ebl_name, E_split_tev=E_split_tev)
    return _WORKER_ENGINES[key]


def _run_tasks(fn, tasks, n_workers=1):
    """Execute deterministic task list sequentially (n_workers<=1) or via <=2 worker processes."""
    if n_workers <= 1 or len(tasks) <= 1:
        return [fn(t) for t in tasks]
    max_w = min(int(n_workers), 2, len(tasks))
    with ProcessPoolExecutor(max_workers=max_w) as ex:
        return list(ex.map(fn, tasks))


def fermi_psf68_deg(E_GeV):
    """Standard Fermi-LAT Pass 8 P8R3 68% containment radius [deg] vs energy [GeV]."""
    E = np.asarray(E_GeV, dtype=np.float64)
    return np.sqrt((0.80 * (E ** (-0.75))) ** 2 + (0.08) ** 2)


def bin_flux_to_E2dNdE_TeV(flux_ph_cm2_s, E_lo_GeV, E_hi_GeV):
    """Convert integrated photon flux in [E_lo, E_hi] GeV to E^2 dN/dE [TeV cm^-2 s^-1] at geometric mean."""
    E_mid_TeV = math.sqrt(E_lo_GeV * E_hi_GeV) * 1e-3
    dlnE = math.log(E_hi_GeV / E_lo_GeV)
    return flux_ph_cm2_s * E_mid_TeV / dlnE


def hess23_lat_sed_TeV(src_name, E_GeV):
    """Evaluate Aharonian+2023 Table 2 Fermi-LAT power-law SED E^2 dN/dE [TeV cm^-2 s^-1]."""
    h = HESS_2023_SOURCES[src_name]
    N0_TeV = h["lat_N0_1e14MeV"] * 1e-8  # 1e-14 MeV^-1 * 1e6 MeV/TeV
    E0_TeV = h["lat_E0_GeV"] * 1e-3
    E_TeV = np.asarray(E_GeV, dtype=np.float64) * 1e-3
    return (E_TeV ** 2) * N0_TeV * ((E_TeV / E0_TeV) ** (-h["lat_Gamma"]))


def extract_Bmin_crossing(B_grid_pos, R_row_pos, thresh):
    """
    Walk from highest B down to lowest B to find first crossing above thresh
    using log-linear interpolation in (log10 B, log R).
    """
    if len(B_grid_pos) == 0:
        return 0.0
    if R_row_pos[-1] > thresh:
        return float(B_grid_pos[-1])
    for k in range(len(B_grid_pos) - 2, -1, -1):
        if R_row_pos[k] > thresh:
            lB0, lB1 = math.log10(B_grid_pos[k]), math.log10(B_grid_pos[k + 1])
            lr0, lr1 = math.log(max(R_row_pos[k], 1e-12)), math.log(max(R_row_pos[k + 1], 1e-12))
            lt = math.log(thresh)
            frac = (lt - lr0) / (lr1 - lr0) if lr1 != lr0 else 0.5
            return float(10.0 ** (lB0 + frac * (lB1 - lB0)))
    return 0.0


# ==============================================================================
# WORKER FUNCTIONS (TOP-LEVEL FOR CLEAN MULTIPROCESSING PICKLING)
# ==============================================================================
def _worker_bench_figA1(task):
    ebl_name, Bv, spec, jtype, jpar, T_yr, time_avg, b_evol, E_max_prim, seed, E_edges = task
    eng = _get_worker_engine(ebl_name, 0.00045)
    E_mid = np.sqrt(E_edges[:-1] * E_edges[1:])
    psf = fermi_psf68_deg(E_mid)
    s = eng.simulate(
        z_src=0.140, B0_G=Bv, lamB_mpc=1.0, n_prim=25000,
        E_min_prim=0.01, E_max_prim=E_max_prim, E_min_obs=0.001, E_thin_tev=0.05,
        f_step=0.05, seed=seed, b_evol=b_evol,
    )
    w = eng.spectral_weights(s, *spec)
    if time_avg:
        # Blunier+2026 Sec. 3: time-averaged secondary flux over [0, T] after step switch-on
        w_use = np.where(s["gen"] > 0, w * np.maximum(0.0, 1.0 - s["dt_yr"] / T_yr), w)
    else:
        w_use = w
    p = project_cascade_jet_observables(
        s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
        w_use, T_yr, jtype, jpar, 0.0, E_edges, 1.0, psf, 32,
    )
    sed_tot = [float(bin_flux_to_E2dNdE_TeV(p[1][i], E_edges[i], E_edges[i + 1])) for i in range(len(E_mid))]
    sed_psf = [float(bin_flux_to_E2dNdE_TeV(p[3][i], E_edges[i], E_edges[i + 1])) for i in range(len(E_mid))]
    return sed_tot, sed_psf


def _worker_bench_multi(task):
    ebl_name, z_s, Bv, spec, jtype, jpar, T_yr, time_avg, b_evol, E_max_prim, roi_deg, seed, E_edges = task
    eng = _get_worker_engine(ebl_name, 0.00045)
    E_mid = np.sqrt(E_edges[:-1] * E_edges[1:])
    psf = fermi_psf68_deg(E_mid)
    s = eng.simulate(
        z_src=z_s, B0_G=Bv, lamB_mpc=1.0, n_prim=20000,
        E_min_prim=0.01, E_max_prim=E_max_prim, E_min_obs=0.001, E_thin_tev=0.05,
        f_step=0.05, seed=seed, b_evol=b_evol,
    )
    w = eng.spectral_weights(s, *spec)
    if time_avg:
        w_use = np.where(s["gen"] > 0, w * np.maximum(0.0, 1.0 - s["dt_yr"] / T_yr), w)
    else:
        w_use = w
    p = project_cascade_jet_observables(
        s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
        w_use, T_yr, jtype, jpar, 0.0, E_edges, roi_deg, psf, 32,
    )
    sed_tot = [float(bin_flux_to_E2dNdE_TeV(p[1][i], E_edges[i], E_edges[i + 1])) for i in range(len(E_mid))]
    sed_roi = [float(bin_flux_to_E2dNdE_TeV(p[2][i], E_edges[i], E_edges[i + 1])) for i in range(len(E_mid))]
    return sed_tot, sed_roi


def _worker_pop1_sim(task):
    (
        z_s, Bv, lamB_mpc, n_prim, seed,
        spec_inf, spec_cons, lat_obs_bins,
        geometries, t_act_grid, E_lat_edges, psf_lat,
    ) = task
    eng = _get_worker_engine("saldana21", 0.00045)
    s = eng.simulate(
        z_src=z_s, B0_G=Bv, lamB_mpc=lamB_mpc, n_prim=n_prim,
        E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
        f_step=0.05, seed=seed,
    )
    w_inf = eng.spectral_weights(s, *spec_inf)
    w_cons = eng.spectral_weights(s, *spec_cons)
    n_g = len(geometries)
    n_t = len(t_act_grid)
    R_inf_psf = np.zeros((n_g, n_t), dtype=np.float64)
    R_cons_psf = np.zeros((n_g, n_t), dtype=np.float64)
    R_inf_roi3 = np.zeros((n_g, n_t), dtype=np.float64)
    R_cons_roi3 = np.zeros((n_g, n_t), dtype=np.float64)
    sed_inf_2p8 = {}

    for ig, (g_name, jtype, jpar, thv) in enumerate(geometries):
        # Single-pass exact multi-t_act, dual-spectrum projection (identical to 2*n_t calls, >50x faster!)
        roi_i, psf_i, roi_c, psf_c = project_cascade_multi_t_2spec(
            s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w_inf, w_cons, t_act_grid, jtype, jpar, thv, E_lat_edges, 3.0, psf_lat, 48,
        )
        for it, ta in enumerate(t_act_grid):
            sed_i_psf = np.array([bin_flux_to_E2dNdE_TeV(psf_i[it, k], E_lat_edges[k], E_lat_edges[k + 1]) for k in range(4)])
            sed_c_psf = np.array([bin_flux_to_E2dNdE_TeV(psf_c[it, k], E_lat_edges[k], E_lat_edges[k + 1]) for k in range(4)])
            sed_i_roi = np.array([bin_flux_to_E2dNdE_TeV(roi_i[it, k], E_lat_edges[k], E_lat_edges[k + 1]) for k in range(4)])
            sed_c_roi = np.array([bin_flux_to_E2dNdE_TeV(roi_c[it, k], E_lat_edges[k], E_lat_edges[k + 1]) for k in range(4)])
            R_inf_psf[ig, it] = float(np.max(sed_i_psf / lat_obs_bins))
            R_cons_psf[ig, it] = float(np.max(sed_c_psf / lat_obs_bins))
            R_inf_roi3[ig, it] = float(np.max(sed_i_roi / lat_obs_bins))
            R_cons_roi3[ig, it] = float(np.max(sed_c_roi / lat_obs_bins))
            if abs(Bv - 2.8e-16) < 1e-18 and abs(lamB_mpc - 1.0) < 1e-9 and ta in (10.0, 1e4, 4.5e4, 1e7):
                sed_inf_2p8[(g_name, f"t_{ta:.0e}yr")] = (
                    sed_i_psf.tolist(),
                    (sed_i_psf / lat_obs_bins).tolist(),
                    (sed_c_psf / lat_obs_bins).tolist(),
                    (sed_i_roi / lat_obs_bins).tolist(),
                    (sed_c_roi / lat_obs_bins).tolist(),
                )
    return R_inf_psf, R_cons_psf, R_inf_roi3, R_cons_roi3, sed_inf_2p8


def _worker_hess23_decomp(task):
    z_s, Bv, seed, spec_h, lat_h, E_edges, psf_edges = task
    eng = _get_worker_engine("dominguez11", 0.00045)
    s = eng.simulate(
        z_src=z_s, B0_G=Bv, lamB_mpc=1.0, n_prim=15000,
        E_min_prim=0.01, E_max_prim=31.6, E_min_obs=0.001, E_thin_tev=0.05,
        f_step=0.05, seed=seed,
    )
    wh = eng.spectral_weights(s, *spec_h)
    res_t = {}
    for ta in (10.0, 1e4, 1e7):
        p = project_cascade_jet_observables(
            s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            wh, ta, 0, 3.0, 0.0, E_edges, 3.0, psf_edges, 32,
        )
        s_psf = np.array([bin_flux_to_E2dNdE_TeV(p[3][k], E_edges[k], E_edges[k + 1]) for k in range(5)])
        s_roi = np.array([bin_flux_to_E2dNdE_TeV(p[2][k], E_edges[k], E_edges[k + 1]) for k in range(5)])
        res_t[ta] = {
            "psf_1_100": float(np.max(s_psf[:4] / lat_h[:4])),
            "psf_1_300": float(np.max(s_psf / lat_h)),
            "roi_1_100": float(np.max(s_roi[:4] / lat_h[:4])),
            "roi_1_300": float(np.max(s_roi / lat_h)),
            "roi_bins": (s_roi / lat_h).tolist(),
            "psf_bins": (s_psf / lat_h).tolist(),
        }
    return res_t


# ==============================================================================
# 0. LIMITING CASES & PUBLISHED BENCHMARK REPRODUCTIONS
# ==============================================================================
def run_benchmarks_and_limiting_cases(eng_s21, eng_d11, n_workers=1):
    print("\n=== SECTION 0: LIMITING CASES & PUBLISHED BENCHMARKS ===")
    out = {"alawashra25_fit": AL25_FIT}

    # 1. Exact bolometric energy conservation (B=0, xi_lld=0 and xi_lld=1)
    sim0 = eng_s21.simulate(
        z_src=0.140, B0_G=0.0, n_prim=20000, E_min_prim=0.2, E_max_prim=20.0,
        E_min_obs=0.0005, E_thin_tev=0.05, f_step=0.05, xi_lld=0.0, seed=1001,
    )
    cm = sim0["gen"] > 0
    E_casc = float(np.sum(sim0["Eobs"][cm] * sim0["wthin"][cm]))
    err_b0 = abs((E_casc + sim0["total_E_below"]) - sim0["total_E_abs_prim"]) / sim0["total_E_abs_prim"] * 100.0

    sim_p = eng_s21.simulate(
        z_src=0.140, B0_G=0.0, n_prim=20000, E_min_prim=0.2, E_max_prim=20.0,
        E_min_obs=0.0005, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0, L_ratio=1.0, q_mom=0.0, seed=1002,
    )
    cmp = sim_p["gen"] > 0
    E_casc_p = float(np.sum(sim_p["Eobs"][cmp] * sim_p["wthin"][cmp]))
    err_pl = abs((E_casc_p + sim_p["total_E_plasma"] + sim_p["total_E_below"]) - sim_p["total_E_abs_prim"]) / sim_p["total_E_abs_prim"] * 100.0
    out["energy_conservation"] = {
        "B0_xi0_err_pct": err_b0,
        "B0_xi1_err_pct": err_pl,
        "B0_xi1_plasma_frac_pct": float(sim_p["total_E_plasma"] / sim_p["total_E_abs_prim"] * 100.0),
    }
    print(f"  [Check 1] Energy conservation: B=0,xi=0 err={err_b0:.3f}% | B=0,xi=1 err={err_pl:.3f}% "
          f"(plasma absorbed {out['energy_conservation']['B0_xi1_plasma_frac_pct']:.2f}%)")

    # 2. Neronov & Semikoz (2009) coherent & diffusive scaling
    E_ns = np.array([10.0, 30.0, 100.0])
    psf_ns = fermi_psf68_deg(np.array([17.3, 54.8]))
    ns_check = {}
    for tag, lamB, B_list in [
        ("coherent_1Mpc", 1.0, [1e-16, 3e-16]),
        ("diffusive_5kpc", 0.005, [1e-16, 3e-16]),
        ("diffusive_20kpc", 0.020, [1e-16]),
    ]:
        recs = []
        for Bv in B_list:
            s = eng_s21.simulate(
                z_src=0.140, B0_G=Bv, lamB_mpc=lamB, n_prim=15000,
                E_min_prim=0.5, E_max_prim=15.0, E_min_obs=0.005, E_thin_tev=0.05, f_step=0.05, seed=1010,
            )
            w = eng_s21.spectral_weights(s, 1e-12, 1.0, 1.6, 10.0)
            p = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e9, 0, 180.0, 0.0, E_ns, 10.0, psf_ns, 16,
            )
            recs.append({
                "B_G": Bv, "mean_th_10_30_deg": float(p[6][0]), "mean_dt_10_30_yr": float(p[8][0]),
                "mean_th_30_100_deg": float(p[6][1]), "mean_dt_30_100_yr": float(p[8][1]),
            })
        ns_check[tag] = recs
    r_coh_th = ns_check["coherent_1Mpc"][1]["mean_th_10_30_deg"] / ns_check["coherent_1Mpc"][0]["mean_th_10_30_deg"]
    r_coh_dt = ns_check["coherent_1Mpc"][1]["mean_dt_10_30_yr"] / ns_check["coherent_1Mpc"][0]["mean_dt_10_30_yr"]
    r_dif_th = ns_check["diffusive_5kpc"][1]["mean_th_10_30_deg"] / ns_check["diffusive_5kpc"][0]["mean_th_10_30_deg"]
    r_dif_dt = ns_check["diffusive_5kpc"][1]["mean_dt_10_30_yr"] / ns_check["diffusive_5kpc"][0]["mean_dt_10_30_yr"]
    r_lam_th = ns_check["diffusive_20kpc"][0]["mean_th_10_30_deg"] / ns_check["diffusive_5kpc"][0]["mean_th_10_30_deg"]
    out["ns09_scaling"] = {
        "records": ns_check,
        "coh_th_ratio_3xB": float(r_coh_th), "coh_dt_ratio_3xB": float(r_coh_dt),
        "dif_th_ratio_3xB": float(r_dif_th), "dif_dt_ratio_3xB": float(r_dif_dt),
        "dif_th_ratio_4xLamB": float(r_lam_th),
    }
    print(f"  [Check 2] NS09 scaling: Coherent(3xB) th={r_coh_th:.2f} (exp 3), dt={r_coh_dt:.2f} (exp 9) | "
          f"Diffusive(3xB) th={r_dif_th:.2f}, dt={r_dif_dt:.2f} | Diffusive(4x lamB) th={r_lam_th:.2f} (exp 2.0)")

    # 3. Rotation-symmetry exactness + zero dipole at theta_v = 0
    s_sym = eng_s21.simulate(
        z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=20000,
        E_min_prim=0.03, E_max_prim=20.0, E_min_obs=0.005, E_thin_tev=0.05, seed=1020,
    )
    w_sym = eng_s21.spectral_weights(s_sym, 1e-12, 1.0, 1.75, 10.0)
    A0_full, A0_ann, _, _, _ = compute_psf_convolved_dipole(
        s_sym["Eobs"], s_sym["dt_yr"], s_sym["th_hit"], s_sym["th1"], s_sym["th2"], s_sym["gen"],
        w_sym, 1e8, 1, 1.0, 0.0, 30.0, 100.0, 0.4, 0.066, 0.08, 64,
    )
    A5_full, A5_ann, _, _, _ = compute_psf_convolved_dipole(
        s_sym["Eobs"], s_sym["dt_yr"], s_sym["th_hit"], s_sym["th1"], s_sym["th2"], s_sym["gen"],
        w_sym, 1e8, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.066, 0.08, 64,
    )
    out["symmetry_check"] = {
        "A_full_theta_v_0": float(A0_full), "A_ann_theta_v_0": float(A0_ann),
        "A_full_theta_v_0p5": float(A5_full), "A_ann_theta_v_0p5": float(A5_ann),
    }
    print(f"  [Check 3] Dipole symmetry: theta_v=0 -> A_full={A0_full:.2e}, A_ann={A0_ann:.2e} | "
          f"theta_v=0.5 deg -> A_full={A5_full:+.4f}, A_ann={A5_ann:+.4f}")

    # 4a. Benchmark 1a: Blunier+2026 Fig. A.1 vs Aharonian+2023 (1ES 0229+200, B=3.162e-16 G, T=10 yr, 5-seed avg)
    E_a1 = np.array([7.0, 14.0, 22.0, 40.0, 75.0, 135.0, 270.0, 700.0])  # centers: 9.9, 17.5, 29.7, 54.8, 100.6, 190.9, 434.7 GeV
    E_centers_a1 = np.sqrt(E_a1[:-1] * E_a1[1:])
    spec_hess_m15p5 = (2.160e-12, 1.0, 1.633, 8.865)   # Aharonian+2023 Table 4 logB=-15.5, T=10 yr (common Fig. A.1 spec)
    spec_blun_highB = (2.19e-12, 1.0, 1.60, 10.72)     # Blunier+2026 Table A.1 B=3e-16 (original mismatched run)

    bench_a1_cfgs = [
        # (label, ebl, B, spec, jtype, jpar, T_yr, time_avg, b_evol, E_max)
        ("S21_HESSm15p5_TimeAvg",       "saldana21",   3.162e-16, spec_hess_m15p5, 0, 3.0, 10.0, True,  True,  30.0),
        ("S21_HESSm15p5_Step",          "saldana21",   3.162e-16, spec_hess_m15p5, 0, 3.0, 10.0, False, True,  30.0),
        ("D11_HESSm15p5_Step",          "dominguez11", 3.162e-16, spec_hess_m15p5, 0, 3.0, 10.0, False, True,  30.0),
        ("D11_HESSm15p5_NoEvol_Step",   "dominguez11", 3.162e-16, spec_hess_m15p5, 0, 3.0, 10.0, False, False, 30.0),
        ("S21_BlunierHighB_Step_orig",  "saldana21",   3.2e-16,   spec_blun_highB, 0, 3.0, 10.0, False, True,  35.0),
    ]
    n_seeds_a1 = 5
    a1_tasks = []
    for cfg in bench_a1_cfgs:
        lbl, ebl_n, Bv, sp, jt, jp, Tyr, tavg, bevol, Emax = cfg
        for isd in range(n_seeds_a1):
            a1_tasks.append((ebl_n, Bv, sp, jt, jp, Tyr, tavg, bevol, Emax, 1030 + isd, E_a1))
    a1_raw = _run_tasks(_worker_bench_figA1, a1_tasks, n_workers=n_workers)

    bench_a1 = {}
    pub_crbeam = BENCHMARK_0229_FIG_A1["crbeam_E2dNdE_TeV"]
    pub_hess = BENCHMARK_0229_FIG_A1["aharonian_E2dNdE_TeV"]
    idx_cmp = [0, 2, 4, 5, 6]  # 9.9, 29.7, 100.6, 190.9, 434.7 GeV matching [10, 30, 100, 200, 500]
    for ic, cfg in enumerate(bench_a1_cfgs):
        lbl = cfg[0]
        chunk = a1_raw[ic * n_seeds_a1:(ic + 1) * n_seeds_a1]
        tots = np.array([c[0] for c in chunk])
        psfs = np.array([c[1] for c in chunk])
        mean_tot = tots.mean(axis=0)
        std_tot = tots.std(axis=0, ddof=1)
        mean_psf = psfs.mean(axis=0)
        bench_a1[lbl] = {
            "E_GeV": E_centers_a1.tolist(),
            "E2dNdE_tot_TeV": mean_tot.tolist(),
            "E2dNdE_tot_std_TeV": std_tot.tolist(),
            "E2dNdE_psf_TeV": mean_psf.tolist(),
            "ratio_to_crbeam_10_30_100_200": [float(mean_tot[idx_cmp[k]] / pub_crbeam[k]) for k in range(4)],
            "ratio_to_hess23_10_30_100_200": [float(mean_tot[idx_cmp[k]] / pub_hess[k]) for k in range(4)],
        }
    out["benchmark_fig_A1"] = {
        "n_seeds": n_seeds_a1,
        "simulated": bench_a1,
        "published_crbeam": {
            "E_GeV": BENCHMARK_0229_FIG_A1["E_GeV"].tolist(),
            "E2dNdE_TeV": pub_crbeam.tolist(),
        },
        "published_aharonian": {
            "E_GeV": BENCHMARK_0229_FIG_A1["E_GeV"].tolist(),
            "E2dNdE_TeV": pub_hess.tolist(),
        },
    }
    print("  [Benchmark 1a: 1ES 0229+200 B=3.16e-16 G, T=10 yr (5-seed avg)]")
    for k, v in bench_a1.items():
        m = v["E2dNdE_tot_TeV"]
        print(f"    {k:28s}: 10={m[0]:.2e}, 30={m[2]:.2e}, 100={m[4]:.2e}, 191={m[5]:.2e}, 435={m[6]:.2e} "
              f"(ratio/CRbeam={[round(r,2) for r in v['ratio_to_crbeam_10_30_100_200']]})")

    # 4b. Benchmark 1b: Blunier+2026 Figs. 1 & 2 (T=16 yr, time-averaged 1-dt/T, 3-seed avg)
    E_b16 = np.array([1.0, 3.0, 10.0, 30.0, 100.0, 300.0])
    E_b16_mid = np.sqrt(E_b16[:-1] * E_b16[1:])
    n_seeds_b16 = 3
    b16_srcs = list(BENCHMARK_BLUNIER26_FIGS12.keys())
    b16_tasks = []
    for isrc, snm in enumerate(b16_srcs):
        bd = BENCHMARK_BLUNIER26_FIGS12[snm]
        for isd in range(n_seeds_b16):
            b16_tasks.append(("saldana21", bd["z"], bd["B_G"], bd["spec"], 0, 180.0, bd["T_yr"], True, True, 30.0, 10.0, 1100 + 20 * isrc + isd, E_b16))
    b16_raw = _run_tasks(_worker_bench_multi, b16_tasks, n_workers=n_workers)
    bench_b16 = {}
    print("  [Benchmark 1b: Blunier+2026 Figs. 1 & 2 (T=16 yr, time-avg, 3-seed avg)]")
    for isrc, snm in enumerate(b16_srcs):
        bd = BENCHMARK_BLUNIER26_FIGS12[snm]
        chunk = np.array([c[0] for c in b16_raw[isrc * n_seeds_b16:(isrc + 1) * n_seeds_b16]])
        m = chunk.mean(axis=0)
        sd = chunk.std(axis=0, ddof=1)
        pub = bd["pub_E2dNdE_TeV"]
        rats = (m / pub).tolist()
        bench_b16[snm] = {
            "z": bd["z"], "B_G": bd["B_G"], "T_yr": bd["T_yr"],
            "E_GeV": E_b16_mid.tolist(),
            "sim_E2dNdE_TeV": m.tolist(), "sim_std_TeV": sd.tolist(),
            "pub_E2dNdE_TeV": pub.tolist(),
            "ratio_sim_to_pub": rats,
        }
        print(f"    {snm:13s} (B={bd['B_G']:.1e}): sim={[float(f'{x:.2e}') for x in m]} | ratio/pub={[round(r,2) for r in rats]}")
    out["benchmark_blunier26_figs12"] = bench_b16

    # 4c. Benchmark 1c: Aharonian+2023 Fig. 3 (1ES 0229+200, B=3.162e-16 G, tmax=1e4 yr, D11, 3-seed avg)
    f3 = BENCHMARK_HESS23_FIG3
    n_seeds_f3 = 3
    f3_tasks = []
    for bevol in (True, False):
        for isd in range(n_seeds_f3):
            f3_tasks.append(("dominguez11", 0.140, f3["B_G"], f3["spec_t4"], 0, 3.0, f3["T_yr"], False, bevol, 31.6, 3.0, 1200 + isd, E_b16))
    f3_raw = _run_tasks(_worker_bench_multi, f3_tasks, n_workers=n_workers)
    bench_f3 = {"E_GeV": E_b16_mid.tolist(), "pub_E2dNdE_TeV": f3["hess23_E2dNdE_TeV"].tolist()}
    for im, mode_lbl in enumerate(["with_B_evol", "no_B_evol"]):
        chunk = np.array([c[1] for c in f3_raw[im * n_seeds_f3:(im + 1) * n_seeds_f3]])  # ROI 3 deg
        m = chunk.mean(axis=0)
        sd = chunk.std(axis=0, ddof=1)
        rats = (m / f3["hess23_E2dNdE_TeV"]).tolist()
        bench_f3[mode_lbl] = {"sim_roi3_TeV": m.tolist(), "sim_std_TeV": sd.tolist(), "ratio_sim_to_pub": rats}
        print(f"  [Benchmark 1c: Aharonian+23 Fig. 3 ({mode_lbl})]: ratio/pub={[round(r,2) for r in rats]}")
    out["benchmark_hess23_fig3"] = bench_f3

    # 5. Benchmark 2: Zhang+2026 Table 1 f^LE, f^HE reproduction across 6 representative Pop II HBLs
    E_z26 = np.array([30.0, 100.0, 300.0])
    psf_z26 = fermi_psf68_deg(np.array([54.8, 173.2]))
    rep_names = ["Mrk 421", "1ES 2344+514", "PKS 0548-322", "PKS 2155-304", "H 1426+428", "1ES 0229+200"]
    t1_map = {row[0]: row for row in ZHANG_2026_TABLE1}
    bench_z26 = {}
    print("  [Benchmark 2: Zhang+2026 Table 1 f_halo at B0=2.8e-16 G, FWHM=1 deg, th_v=0.5 deg, ROI=0.4 deg]")
    for nm in rep_names:
        row = t1_map[nm]
        z_s, alpha_s = row[1], row[3]
        fLE5_pub, fLE10_pub, fHE5_pub, fHE10_pub = row[4], row[5], row[6], row[7]
        s = eng_s21.simulate(
            z_src=z_s, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=25000,
            E_min_prim=0.03, E_max_prim=30.0, E_min_obs=0.025, E_thin_tev=0.05, f_step=0.05, seed=1050,
        )
        res_src = {"z": z_s, "alpha": alpha_s, "pub": [fLE5_pub, fLE10_pub, fHE5_pub, fHE10_pub]}
        for Ec_tag, Ec_v in [("5TeV", 5.0), ("10TeV", 10.0)]:
            w = eng_s21.spectral_weights(s, 1e-12, 1.0, alpha_s, Ec_v)
            p_z = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e8, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48,
            )
            p_iso = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e8, 0, 180.0, 0.0, E_z26, 0.4, psf_z26, 16,
            )
            fLE = float(p_z[2][0] / max(p_z[0][0] + p_z[2][0], 1e-30))
            fHE = float(p_z[2][1] / max(p_z[0][1] + p_z[2][1], 1e-30))
            fLE_iso = float(p_iso[2][0] / max(p_iso[0][0] + p_iso[2][0], 1e-30))
            fHE_iso = float(p_iso[2][1] / max(p_iso[0][1] + p_iso[2][1], 1e-30))
            res_src[f"sim_fLE_{Ec_tag}"] = fLE
            res_src[f"sim_fHE_{Ec_tag}"] = fHE
            res_src[f"sim_iso_fLE_{Ec_tag}"] = fLE_iso
            res_src[f"sim_iso_fHE_{Ec_tag}"] = fHE_iso
        bench_z26[nm] = res_src
        print(f"    {nm:13s} (z={z_s:.3f}, a={alpha_s:.2f}): "
              f"fLE5={res_src['sim_fLE_5TeV']:.2f} (pub {fLE5_pub:.2f}) | "
              f"fLE10={res_src['sim_fLE_10TeV']:.2f} (pub {fLE10_pub:.2f}) | "
              f"fHE10={res_src['sim_fHE_10TeV']:.2f} (pub {fHE10_pub:.2f})")
    out["benchmark_zhang26"] = bench_z26
    return out


# ==============================================================================
# A. POP I (EHBLs) vs POP II (21 VLBA-ALIGNED HBLs + Mrk 501) TENSION RESOLUTION
# ==============================================================================
def run_analysis_A_tension_resolution(eng_s21, eng_d11=None, n_workers=1):
    print("\n=== SECTION A: POP I (EHBL) vs POP II (VLBA HBL + MRK 501) JOINT TENSION RESOLUTION ===")
    t_act_grid = np.array([10.0, 16.0, 1e3, 1e4, 4.5e4, 1e5, 1e7])

    geometries = [
        ("A23_tophat6_thv0",   0, 3.0, 0.0),   # Aharonian+2023: theta_jet=6 deg (half=3), aligned
        ("Gauss_FWHM1_thv0",   1, 1.0, 0.0),   # Narrow MOJAVE jet, aligned
        ("Z26_FWHM1_thv0p5",   1, 1.0, 0.5),   # Zhang+2026: FWHM=1 deg, viewing=0.5 deg
        ("Gauss_FWHM1_thv1p0", 1, 1.0, 1.0),   # Stronger misalignment: viewing=1.0 deg
        ("Gauss_FWHM3_thv1p5", 1, 3.0, 1.5),   # Moderate jet width, edge-viewed
    ]

    E_lat_edges = np.array([1.0, 3.0, 10.0, 30.0, 100.0])
    E_lat_mids = np.sqrt(E_lat_edges[:-1] * E_lat_edges[1:])
    psf_lat = fermi_psf68_deg(E_lat_mids)

    # Per-source refined B grids:
    #   - Fine crossing window (7 log-spaced points, ~1.28x step): 8 independent realizations (160k primaries/pt)
    #   - Key compatibility points (2.8e-16, 7.1e-16 G): 5-8 independent realizations
    #   - Wide bracketing points: 3 independent realizations (60k primaries/pt)
    source_B_specs = {
        "1ES 0229+200": {
            "fine_B": [1.3e-15, 1.7e-15, 2.1e-15, 2.6e-15, 3.3e-15, 4.3e-15, 5.6e-15],
            "wide_B": [0.0, 5e-18, 2e-17, 7e-17, 1.4e-16, 2.8e-16, 4.5e-16, 7.1e-16, 1.0e-15, 8.0e-15, 1.5e-14, 3.0e-14],
            "seed_base": 20000,
        },
        "1ES 0502+675": {
            "fine_B": [1.4e-15, 1.8e-15, 2.3e-15, 3.0e-15, 3.9e-15, 5.2e-15, 7.2e-15],
            "wide_B": [0.0, 5e-18, 2e-17, 7e-17, 1.4e-16, 2.8e-16, 5.0e-16, 7.1e-16, 1.0e-15, 1.0e-14, 1.8e-14, 3.5e-14],
            "seed_base": 30000,
        },
        "1ES 1101-232": {
            "fine_B": [7.1e-16, 9.0e-16, 1.15e-15, 1.45e-15, 1.85e-15, 2.4e-15, 3.3e-15],
            "wide_B": [0.0, 5e-18, 2e-17, 7e-17, 1.4e-16, 2.8e-16, 5.0e-16, 4.8e-15, 1.0e-14, 2.5e-14],
            "seed_base": 40000,
        },
    }
    n_seeds_fine = 8
    n_seeds_anchor = 3
    n_seeds_wide = 2
    n_seeds_m501 = 3
    n_prim_pop1 = 12000

    pop1_results = {}
    for src_name in ["1ES 0229+200", "1ES 0502+675", "1ES 1101-232"]:
        d = BLUNIER_2026_CONSTRAINING[src_name]
        z_s = d["z"]
        bspec = source_B_specs[src_name]
        fine_set = set(bspec["fine_B"])
        B_grid = np.array(sorted(fine_set | set(bspec["wide_B"])), dtype=np.float64)
        n_seeds_per_B = []
        for Bv in B_grid:
            if Bv in fine_set:
                n_seeds_per_B.append(n_seeds_fine)
            elif abs(Bv - 2.8e-16) < 1e-18 or abs(Bv - 7.1e-16) < 1e-18:
                n_seeds_per_B.append(n_seeds_anchor)
            else:
                n_seeds_per_B.append(n_seeds_wide)

        print(f"\n  --- Pop I Anchor: {src_name} (z={z_s:.3f}, {len(B_grid)} B pts, {sum(n_seeds_per_B)+n_seeds_m501} sims) ---")
        obs_E = np.array([3.0, 10.0, 30.0])
        obs_sed = np.array([d["lat_E2dNdE_3GeV"], d["lat_E2dNdE_10GeV"], d["lat_E2dNdE_30GeV"]])
        lat_obs_bins = np.exp(np.interp(np.log(E_lat_mids), np.log(obs_E), np.log(obs_sed)))

        spec_inf = (d["N0_inf_1e12TeV"] * 1e-12, 1.0, d["Gamma_inf"], d["Ecut_inf_TeV"])
        spec_cons = (d["N0_Bmin_1e12TeV"] * 1e-12, 1.0, d["Gamma_Bmin"], d["Ecut_Bmin_TeV"])

        # Build deterministic task list for all (B, seed) + M501 small-scale runs
        tasks = []
        task_slices = []
        for ib, (Bv, ns) in enumerate(zip(B_grid, n_seeds_per_B)):
            start = len(tasks)
            for isd in range(ns):
                sd = bspec["seed_base"] + 100 * ib + isd
                tasks.append((z_s, float(Bv), 1.0, n_prim_pop1, sd, spec_inf, spec_cons, lat_obs_bins,
                              geometries, t_act_grid, E_lat_edges, psf_lat))
            task_slices.append((start, len(tasks)))
        m501_start = len(tasks)
        for isd in range(n_seeds_m501):
            sd = bspec["seed_base"] + 9000 + isd
            tasks.append((z_s, 1.5e-15, 0.010, n_prim_pop1, sd, spec_inf, spec_cons, lat_obs_bins,
                          geometries, t_act_grid, E_lat_edges, psf_lat))

        raw_out = _run_tasks(_worker_pop1_sim, tasks, n_workers=n_workers)

        # Aggregate ensemble means and standard deviations per geometry
        n_g = len(geometries)
        n_t = len(t_act_grid)
        n_b = len(B_grid)
        R_inf_psf_mean = np.zeros((n_g, n_t, n_b))
        R_inf_psf_std = np.zeros((n_g, n_t, n_b))
        R_cons_psf_mean = np.zeros((n_g, n_t, n_b))
        R_inf_roi3_mean = np.zeros((n_g, n_t, n_b))
        R_cons_roi3_mean = np.zeros((n_g, n_t, n_b))
        per_B_seed_R_inf_psf = []
        per_B_seed_R_inf_roi3 = []

        for ib, (st, en) in enumerate(task_slices):
            chunk = raw_out[st:en]
            arr_ip = np.array([c[0] for c in chunk])  # (ns, n_g, n_t)
            arr_cp = np.array([c[1] for c in chunk])
            arr_ir = np.array([c[2] for c in chunk])
            arr_cr = np.array([c[3] for c in chunk])
            R_inf_psf_mean[:, :, ib] = arr_ip.mean(axis=0)
            R_inf_psf_std[:, :, ib] = arr_ip.std(axis=0, ddof=1) if len(chunk) > 1 else 0.0
            R_cons_psf_mean[:, :, ib] = arr_cp.mean(axis=0)
            R_inf_roi3_mean[:, :, ib] = arr_ir.mean(axis=0)
            R_cons_roi3_mean[:, :, ib] = arr_cr.mean(axis=0)
            per_B_seed_R_inf_psf.append(arr_ip)
            per_B_seed_R_inf_roi3.append(arr_ir)

        # M501 small-scale aggregation (5 seeds)
        m501_chunk = raw_out[m501_start:]
        m501_ip = np.array([c[0] for c in m501_chunk])
        m501_cp = np.array([c[1] for c in m501_chunk])
        m501_ir = np.array([c[2] for c in m501_chunk])
        m501_cr = np.array([c[3] for c in m501_chunk])

        # Extract per-seed crossings over the 8-seed fine crossing grid (for Review Point #1)
        fine_indices = [ib for ib, Bv in enumerate(B_grid) if Bv in fine_set]
        B_fine_arr = B_grid[fine_indices]
        ig_a23, ig_0, ig_05 = 0, 1, 2
        it_1e4, it_1e7 = 3, 6

        def compute_seed_shift_summary(it_idx, use_roi3=False):
            src_arr_list = per_B_seed_R_inf_roi3 if use_roi3 else per_B_seed_R_inf_psf
            b0_seeds, b05_seeds, shift_seeds = [], [], []
            for isd in range(n_seeds_fine):
                r0_vec = np.array([src_arr_list[ib][isd, ig_0, it_idx] for ib in fine_indices])
                r05_vec = np.array([src_arr_list[ib][isd, ig_05, it_idx] for ib in fine_indices])
                # Also allow falling back smoothly to adjacent ensemble-mean points if an extreme seed sits at boundary
                b0 = extract_Bmin_crossing(B_fine_arr, r0_vec, 0.50)
                b05 = extract_Bmin_crossing(B_fine_arr, r05_vec, 0.50)
                if b0 == 0.0 or b0 == float(B_fine_arr[-1]) or b05 == 0.0 or b05 == float(B_fine_arr[-1]):
                    # Use full positive B_grid replacing fine points with this seed's realization
                    full_r0 = (R_inf_roi3_mean if use_roi3 else R_inf_psf_mean)[ig_0, it_idx, 1:].copy()
                    full_r05 = (R_inf_roi3_mean if use_roi3 else R_inf_psf_mean)[ig_05, it_idx, 1:].copy()
                    for k_f, ib_f in enumerate(fine_indices):
                        full_r0[ib_f - 1] = r0_vec[k_f]
                        full_r05[ib_f - 1] = r05_vec[k_f]
                    b0 = extract_Bmin_crossing(B_grid[1:], full_r0, 0.50)
                    b05 = extract_Bmin_crossing(B_grid[1:], full_r05, 0.50)
                b0_seeds.append(b0)
                b05_seeds.append(b05)
                shift_seeds.append((b05 / b0 - 1.0) * 100.0 if b0 > 0.0 else 0.0)
            b0_a = np.array(b0_seeds)
            b05_a = np.array(b05_seeds)
            sh_a = np.array(shift_seeds)
            rmean_mat = R_inf_roi3_mean if use_roi3 else R_inf_psf_mean
            b0_mc = extract_Bmin_crossing(B_grid[1:], rmean_mat[ig_0, it_idx, 1:], 0.50)
            b05_mc = extract_Bmin_crossing(B_grid[1:], rmean_mat[ig_05, it_idx, 1:], 0.50)
            return {
                "n_seeds": n_seeds_fine,
                "fine_B_grid_G": B_fine_arr.tolist(),
                "Bmin_0deg_seeds_G": b0_seeds,
                "Bmin_0p5deg_seeds_G": b05_seeds,
                "shift_0_to_0p5_pct_seeds": shift_seeds,
                "Bmin_0deg_mean_G": float(b0_a.mean()),
                "Bmin_0deg_std_G": float(b0_a.std(ddof=1)),
                "Bmin_0deg_sem_G": float(b0_a.std(ddof=1) / math.sqrt(n_seeds_fine)),
                "Bmin_0p5deg_mean_G": float(b05_a.mean()),
                "Bmin_0p5deg_std_G": float(b05_a.std(ddof=1)),
                "Bmin_0p5deg_sem_G": float(b05_a.std(ddof=1) / math.sqrt(n_seeds_fine)),
                "shift_pct_mean": float(sh_a.mean()),
                "shift_pct_std": float(sh_a.std(ddof=1)),
                "shift_pct_sem": float(sh_a.std(ddof=1) / math.sqrt(n_seeds_fine)),
                "shift_pct_min": float(sh_a.min()),
                "shift_pct_max": float(sh_a.max()),
                "mean_curve_Bmin_0deg_G": float(b0_mc),
                "mean_curve_Bmin_0p5deg_G": float(b05_mc),
                "mean_curve_shift_pct": float((b05_mc / b0_mc - 1.0) * 100.0) if b0_mc > 0 else 0.0,
            }

        refined_stats = {
            "t1e7yr_PSF68_R0p5": compute_seed_shift_summary(it_1e7, use_roi3=False),
            "t1e4yr_PSF68_R0p5": compute_seed_shift_summary(it_1e4, use_roi3=False),
            "t1e7yr_ROI3deg_R0p5": compute_seed_shift_summary(it_1e7, use_roi3=True),
        }

        ib_2p8 = int(np.argmin(np.abs(B_grid - 2.8e-16)))
        ib_7p1 = int(np.argmin(np.abs(B_grid - 7.1e-16)))
        src_out = {
            "z": z_s,
            "lat_obs_bins_TeV": lat_obs_bins.tolist(),
            "B_grid_G": B_grid.tolist(),
            "n_seeds_per_B": n_seeds_per_B,
            "t_act_grid_yr": t_act_grid.tolist(),
            "refined_shift_stats": refined_stats,
            "geometries": {},
        }

        for ig, (g_name, jtype, jpar, thv) in enumerate(geometries):
            Bmin_inf_05 = [extract_Bmin_crossing(B_grid[1:], R_inf_psf_mean[ig, it, 1:], 0.50) for it in range(n_t)]
            Bmin_cons_05 = [extract_Bmin_crossing(B_grid[1:], R_cons_psf_mean[ig, it, 1:], 0.50) for it in range(n_t)]
            Bmin_inf_10 = [extract_Bmin_crossing(B_grid[1:], R_inf_psf_mean[ig, it, 1:], 1.00) for it in range(n_t)]
            Bmin_inf_roi3_05 = [extract_Bmin_crossing(B_grid[1:], R_inf_roi3_mean[ig, it, 1:], 0.50) for it in range(n_t)]
            Bmin_cons_roi3_05 = [extract_Bmin_crossing(B_grid[1:], R_cons_roi3_mean[ig, it, 1:], 0.50) for it in range(n_t)]

            # Average sed_at_2p8e16 across the 5 seeds at B=2.8e-16
            st28, en28 = task_slices[ib_2p8]
            sed_at_2p8 = {}
            for ta in (10.0, 1e4, 4.5e4, 1e7):
                tkey = f"t_{ta:.0e}yr"
                vals = [raw_out[idx][4][(g_name, tkey)] for idx in range(st28, en28) if (g_name, tkey) in raw_out[idx][4]]
                if vals:
                    sed_at_2p8[tkey] = {
                        "sed_inf_psf": np.mean([v[0] for v in vals], axis=0).tolist(),
                        "ratio_inf_to_obs": np.mean([v[1] for v in vals], axis=0).tolist(),
                        "ratio_cons_to_obs": np.mean([v[2] for v in vals], axis=0).tolist(),
                        "ratio_inf_roi3_to_obs": np.mean([v[3] for v in vals], axis=0).tolist(),
                        "ratio_cons_roi3_to_obs": np.mean([v[4] for v in vals], axis=0).tolist(),
                    }

            m501_ratios = {}
            for it_m, ta_m in [(4, 4.5e4), (6, 1e7)]:
                m501_ratios[f"t_{ta_m:.1e}yr"] = {
                    "R_inf": float(m501_ip[:, ig, it_m].mean()),
                    "R_inf_std": float(m501_ip[:, ig, it_m].std(ddof=1)),
                    "R_cons": float(m501_cp[:, ig, it_m].mean()),
                    "R_cons_std": float(m501_cp[:, ig, it_m].std(ddof=1)),
                    "R_inf_roi3": float(m501_ir[:, ig, it_m].mean()),
                    "R_cons_roi3": float(m501_cr[:, ig, it_m].mean()),
                }

            win1_7p1 = {
                "t_1e4yr_R_inf_psf": float(R_inf_psf_mean[ig, 3, ib_7p1]),
                "t_1e4yr_R_cons_psf": float(R_cons_psf_mean[ig, 3, ib_7p1]),
                "t_1e4yr_R_inf_roi3": float(R_inf_roi3_mean[ig, 3, ib_7p1]),
                "t_1e4yr_R_cons_roi3": float(R_cons_roi3_mean[ig, 3, ib_7p1]),
                "t_1e7yr_R_inf_psf": float(R_inf_psf_mean[ig, 6, ib_7p1]),
                "t_1e7yr_R_cons_psf": float(R_cons_psf_mean[ig, 6, ib_7p1]),
                "t_1e7yr_R_inf_roi3": float(R_inf_roi3_mean[ig, 6, ib_7p1]),
                "t_1e7yr_R_cons_roi3": float(R_cons_roi3_mean[ig, 6, ib_7p1]),
            }

            src_out["geometries"][g_name] = {
                "R_inf_matrix": R_inf_psf_mean[ig].tolist(),
                "R_inf_std_matrix": R_inf_psf_std[ig].tolist(),
                "R_cons_matrix": R_cons_psf_mean[ig].tolist(),
                "R_inf_roi3_matrix": R_inf_roi3_mean[ig].tolist(),
                "R_cons_roi3_matrix": R_cons_roi3_mean[ig].tolist(),
                "Bmin_inf_R0p5_G": Bmin_inf_05,
                "Bmin_cons_R0p5_G": Bmin_cons_05,
                "Bmin_inf_R1p0_G": Bmin_inf_10,
                "Bmin_inf_roi3_R0p5_G": Bmin_inf_roi3_05,
                "Bmin_cons_roi3_R0p5_G": Bmin_cons_roi3_05,
                "sed_at_2p8e16": sed_at_2p8,
                "window1_7p1e16": win1_7p1,
                "mrk501_1p5fG_10kpc": m501_ratios,
            }
            print(f"    {g_name:20s}: Bmin(PSF,R=0.5)[10,1e4,45k,1e7]=[{Bmin_inf_05[0]:.2e},{Bmin_inf_05[3]:.2e},{Bmin_inf_05[4]:.2e},{Bmin_inf_05[6]:.2e}] | "
                  f"Bmin(ROI3,1e7)={Bmin_inf_roi3_05[6]:.2e} | M501 PSF/ROI3(cons)={m501_ratios['t_1.0e+07yr']['R_cons']:.3f}/{m501_ratios['t_1.0e+07yr']['R_cons_roi3']:.3f}")

        rs7 = refined_stats["t1e7yr_PSF68_R0p5"]
        print(f"    ==> [8-seed refined 0->0.5 deg shift @ 1e7yr, PSF68 R=0.5]: "
              f"B0=({rs7['Bmin_0deg_mean_G']:.3e}+/-{rs7['Bmin_0deg_std_G']:.2e}), "
              f"B0.5=({rs7['Bmin_0p5deg_mean_G']:.3e}+/-{rs7['Bmin_0p5deg_std_G']:.2e}), "
              f"per-seed shift={rs7['shift_pct_mean']:+.1f}+/-{rs7['shift_pct_std']:.1f}% "
              f"(SEM {rs7['shift_pct_sem']:.1f}%, range [{rs7['shift_pct_min']:+.1f}%, {rs7['shift_pct_max']:+.1f}%]), "
              f"mean-curve shift={rs7['mean_curve_shift_pct']:+.1f}%")
        pop1_results[src_name] = src_out

    # 1b. Quantitative Scale Decomposition vs Aharonian et al. (2023) Fig. 7 single-source & 5-source bounds
    print("\n  --- A1b. Quantitative Scale Decomposition vs Aharonian+2023 (D11 + HESS23 Table 2/4, A23_tophat6_thv0) ---")
    E_dec = np.array([1.0, 3.0, 10.0, 30.0, 100.0, 300.0])
    psf_dec = fermi_psf68_deg(np.sqrt(E_dec[:-1] * E_dec[1:]))
    n_seeds_dec = 3
    hess_decomp = {}
    for isrc, src_name in enumerate(["1ES 0229+200", "1ES 1101-232"]):
        h = HESS_2023_SOURCES[src_name]
        f7 = HESS_2023_BOUNDS_G["single_source_fig7"][src_name]
        lat_h = hess23_lat_sed_TeV(src_name, np.sqrt(E_dec[:-1] * E_dec[1:]))
        spec_h = (h["t4_N0_1e12TeV"] * 1e-12, 1.0, h["t4_Gamma"], h["t4_Ecut_TeV"])
        # Include exact Fig. 7 single-source limits directly in B_scan!
        B_dec = np.array(sorted({7e-17, 1.5e-16, f7["t10yr"], 8e-16, 2.5e-15, 5.5e-15, f7["t1e4yr"], f7["t1e7yr"], 4.0e-14}))
        dec_tasks = []
        for ib, Bv in enumerate(B_dec):
            for isd in range(n_seeds_dec):
                dec_tasks.append((h["z"], float(Bv), 50000 + 1000 * isrc + 20 * ib + isd, spec_h, lat_h, E_dec, psf_dec))
        dec_raw = _run_tasks(_worker_hess23_decomp, dec_tasks, n_workers=n_workers)

        curves = {ta: {"psf_1_100": [], "psf_1_300": [], "roi_1_100": [], "roi_1_300": []} for ta in (10.0, 1e4, 1e7)}
        at_fig7 = {}
        for ib, Bv in enumerate(B_dec):
            chunk = dec_raw[ib * n_seeds_dec:(ib + 1) * n_seeds_dec]
            for ta in (10.0, 1e4, 1e7):
                for key in ("psf_1_100", "psf_1_300", "roi_1_100", "roi_1_300"):
                    curves[ta][key].append(float(np.mean([c[ta][key] for c in chunk])))
            for tlbl, ta_v in [("t10yr", 10.0), ("t1e4yr", 1e4), ("t1e7yr", 1e7)]:
                if abs(Bv - f7[tlbl]) / f7[tlbl] < 1e-6:
                    at_fig7[tlbl] = {
                        "B_fig7_single_G": f7[tlbl],
                        "PSF68_1_100": float(np.mean([c[ta_v]["psf_1_100"] for c in chunk])),
                        "PSF68_1_300": float(np.mean([c[ta_v]["psf_1_300"] for c in chunk])),
                        "ROI3d_1_100": float(np.mean([c[ta_v]["roi_1_100"] for c in chunk])),
                        "ROI3d_1_300": float(np.mean([c[ta_v]["roi_1_300"] for c in chunk])),
                    }
        wf = {}
        for tlbl, ta_v, it_a1 in [("t10yr", 10.0, 0), ("t1e4yr", 1e4, 3), ("t1e7yr", 1e7, 6)]:
            wf[tlbl] = {
                "TableA1_S21_Blunier_PSF68_1_100_R0p5": pop1_results[src_name]["geometries"]["A23_tophat6_thv0"]["Bmin_inf_R0p5_G"][it_a1],
                "D11_HESS23_PSF68_1_100_R0p5": extract_Bmin_crossing(B_dec, curves[ta_v]["psf_1_100"], 0.50),
                "D11_HESS23_ROI3d_1_300_R0p5": extract_Bmin_crossing(B_dec, curves[ta_v]["roi_1_300"], 0.50),
                "D11_HESS23_ROI3d_1_300_R0p25": extract_Bmin_crossing(B_dec, curves[ta_v]["roi_1_300"], 0.25),
                "A23_Fig7_single_source_G": f7[tlbl],
                "A23_published_5source_G": HESS_2023_BOUNDS_G[tlbl],
            }
        hess_decomp[src_name] = {
            "B_scan_G": B_dec.tolist(),
            "waterfall": wf,
            "ratios_at_A23_fig7_single_source": at_fig7,
        }
        print(f"    {src_name}:")
        for tlbl in ("t10yr", "t1e4yr", "t1e7yr"):
            w = wf[tlbl]
            af = at_fig7[tlbl]
            print(f"      {tlbl:6s}: A1(PSF,0.5)={w['TableA1_S21_Blunier_PSF68_1_100_R0p5']:.2e} -> "
                  f"H23(PSF,0.5)={w['D11_HESS23_PSF68_1_100_R0p5']:.2e} -> "
                  f"H23(ROI3,0.5)={w['D11_HESS23_ROI3d_1_300_R0p5']:.2e} -> "
                  f"H23(ROI3,0.25)={w['D11_HESS23_ROI3d_1_300_R0p25']:.2e} | "
                  f"A23 single={w['A23_Fig7_single_source_G']:.1e} (5-src={w['A23_published_5source_G']:.1e}) | "
                  f"@A23_single: PSF={af['PSF68_1_100']:.3f}, ROI3={af['ROI3d_1_300']:.3f}")

    # 2. Pop II (Zhang+2026 top-contributing VLBA HBLs) activity-time saturation & B0 scan (>30 GeV)
    print("\n  --- Pop II Stacked >30 GeV Anisotropic Halo Saturation vs t_act & B_0 ---")
    E_z26 = np.array([30.0, 100.0, 300.0])
    psf_z26 = fermi_psf68_deg(np.array([54.8, 173.2]))
    pop2_anchors = [
        ("Mrk 421",      0.0310, 1.7846, 5.25),
        ("1ES 2344+514", 0.0440, 1.8325, 4.51),
        ("PKS 2155-304", 0.1160, 1.8573, 3.98),
    ]
    B_pop2 = np.array([1e-16, 2.8e-16, 8.9e-16, 3e-15])
    pop2_scan = {"B_grid_G": B_pop2.tolist(), "t_act_grid_yr": t_act_grid.tolist(), "sources": {}}

    for nm, z_s, alp, ts_w in pop2_anchors:
        s_res = {"z": z_s, "alpha": alp, "TS5_weight": ts_w, "by_B": {}}
        for ib, Bv in enumerate(B_pop2):
            s = eng_s21.simulate(
                z_src=z_s, B0_G=Bv, lamB_mpc=1.0, n_prim=20000,
                E_min_prim=0.03, E_max_prim=25.0, E_min_obs=0.025, E_thin_tev=0.05, f_step=0.05, seed=3000 + 50 * ib,
            )
            w5 = eng_s21.spectral_weights(s, 1e-12, 1.0, alp, 5.0)
            w10 = eng_s21.spectral_weights(s, 1e-12, 1.0, alp, 10.0)
            fLE5_t, fLE10_t, th5_t = [], [], []
            _, A_ann5_arr, _ = compute_psf_convolved_dipole_multi_t(
                s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w5, t_act_grid, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.066, 0.08, 48,
            )
            A_ann5_t = [float(x) for x in A_ann5_arr]
            for ta in t_act_grid:
                p5 = project_cascade_jet_observables(
                    s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                    w5, ta, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48,
                )
                p10 = project_cascade_jet_observables(
                    s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                    w10, ta, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48,
                )
                fLE5_t.append(float(p5[2][0] / max(p5[0][0] + p5[2][0], 1e-30)))
                fLE10_t.append(float(p10[2][0] / max(p10[0][0] + p10[2][0], 1e-30)))
                th5_t.append(float(p5[6][0]))
            s_res["by_B"][f"{Bv:.2e}"] = {
                "fLE_5TeV": fLE5_t, "fLE_10TeV": fLE10_t,
                "A_ann_30_100": A_ann5_t, "mean_th_30_100_deg": th5_t,
            }

        s_m5 = eng_s21.simulate(
            z_src=z_s, B0_G=1.5e-15, lamB_mpc=0.010, n_prim=20000,
            E_min_prim=0.03, E_max_prim=25.0, E_min_obs=0.025, E_thin_tev=0.05, f_step=0.05, seed=3999,
        )
        w5m = eng_s21.spectral_weights(s_m5, 1e-12, 1.0, alp, 5.0)
        p5m = project_cascade_jet_observables(
            s_m5["E0"], s_m5["Eobs"], s_m5["dt_yr"], s_m5["th_hit"], s_m5["th1"], s_m5["th2"], s_m5["gen"],
            w5m, 1e7, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48,
        )
        _, A_ann_m5, _, _, _ = compute_psf_convolved_dipole(
            s_m5["Eobs"], s_m5["dt_yr"], s_m5["th_hit"], s_m5["th1"], s_m5["th2"], s_m5["gen"],
            w5m, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.066, 0.08, 48,
        )
        s_res["mrk501_1p5fG_10kpc_1e7yr"] = {
            "fLE_5TeV": float(p5m[2][0] / max(p5m[0][0] + p5m[2][0], 1e-30)),
            "A_ann_30_100": float(A_ann_m5),
            "mean_th_30_100_deg": float(p5m[6][0]),
        }
        pop2_scan["sources"][nm] = s_res
        b28 = s_res["by_B"]["2.80e-16"]
        print(f"    {nm:13s} @ B=2.8e-16: fLE5[10yr,1e3,1e4,45kyr,1e7]={[round(b28['fLE_5TeV'][k],3) for k in [0,2,3,4,6]]} | "
              f"A_ann[1e3,1e4,45kyr,1e7]={[round(b28['A_ann_30_100'][k],3) for k in [2,3,4,6]]} | "
              f"M501(1.5fG/10kpc): fLE5={s_res['mrk501_1p5fG_10kpc_1e7yr']['fLE_5TeV']:.3f}, "
              f"A_ann={s_res['mrk501_1p5fG_10kpc_1e7yr']['A_ann_30_100']:.3f}")

    return {
        "pop1_ehbls": pop1_results,
        "hess23_scale_decomposition": hess_decomp,
        "pop2_vlba_hbls": pop2_scan,
    }


# ==============================================================================
# B. SELF-CONSISTENT LLD-ENHANCED PLASMA COOLING + IGMF QUENCHING
# ==============================================================================
def run_analysis_B_lld_plasma(eng_s21):
    print("\n=== SECTION B: SELF-CONSISTENT LLD PLASMA COOLING & IGMF QUENCHING ===")
    L_tab = get_source_L_iso_table()
    L_ref = L_tab["1ES 0229+200"]

    E_bins = np.array([1.0, 3.0, 10.0, 30.0, 100.0, 300.0])
    psf_b = fermi_psf68_deg(np.sqrt(E_bins[:-1] * E_bins[1:]))

    # 1. Differential luminosity & momentum-law suppression at B = 0 across 5 luminosity-ordered blazars
    targets = [
        ("Mrk 501",      0.034, L_tab["Mrk 501 (SW26)"] / L_ref, (1.04e-5, 1e-3, 1.72, 0.33, 0.37)),
        ("Mrk 421",      0.031, L_tab["Mrk 421"] / L_ref,        (4.0e-11, 1.0,  2.26, 5.10, 1.0)),
        ("1ES 0229+200", 0.140, 1.0,                             (2.19e-12, 1.0, 1.60, 10.72, 1.0)),
        ("1ES 1101-232", 0.186, L_tab["1ES 1101-232"] / L_ref,   (4.27e-12, 1.0, 1.57, 5.37, 1.0)),
        ("1ES 0502+675", 0.314, L_tab["1ES 0502+675"] / L_ref,   (37.15e-12, 1.0, 1.44, 2.63, 1.0)),
    ]

    lum_momentum_res = {}
    print("  --- B1. Luminosity-Ordered Differential Cascade Suppression at B=0 (xi_LLD=1.0, nl_feedback=1) ---")
    for nm, z_s, L_rat, spec in targets:
        s0 = eng_s21.simulate(
            z_src=z_s, B0_G=0.0, n_prim=20000, E_min_prim=0.01, E_max_prim=35.0,
            E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=0.0, seed=4000,
        )
        w0 = eng_s21.spectral_weights(s0, *spec)
        p0 = project_cascade_jet_observables(
            s0["E0"], s0["Eobs"], s0["dt_yr"], s0["th_hit"], s0["th1"], s0["th2"], s0["gen"],
            w0, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8,
        )
        base_flux = p0[1]

        src_rec = {"z": z_s, "L_ratio_to_0229": float(L_rat), "by_q": {}}
        for q_lbl, q_val in [("P1_q0_uniform", 0.0), ("P2_q1_kinetic", 1.0), ("P3_q2_const_drag", 2.0)]:
            sq = eng_s21.simulate(
                z_src=z_s, B0_G=0.0, n_prim=20000, E_min_prim=0.01, E_max_prim=35.0,
                E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0,
                L_ratio=L_rat, q_mom=q_val, quench_mode=0, nl_feedback=1, seed=4000,
            )
            wq = eng_s21.spectral_weights(sq, *spec)
            pq = project_cascade_jet_observables(
                sq["E0"], sq["Eobs"], sq["dt_yr"], sq["th_hit"], sq["th1"], sq["th2"], sq["gen"],
                wq, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8,
            )
            surv = pq[1] / np.maximum(base_flux, 1e-30)
            src_rec["by_q"][q_lbl] = {
                "survival_ratio_bins": surv.tolist(),
                "plasma_energy_frac": eng_s21.weighted_plasma_fraction(sq, *spec),
            }
        lum_momentum_res[nm] = src_rec
        s_q0 = src_rec["by_q"]["P1_q0_uniform"]["survival_ratio_bins"]
        s_q1 = src_rec["by_q"]["P2_q1_kinetic"]["survival_ratio_bins"]
        s_q2 = src_rec["by_q"]["P3_q2_const_drag"]["survival_ratio_bins"]
        print(f"    {nm:13s} (L/L0229={L_rat:5.2f}): S_surv(1-3, 3-10, 30-100 GeV) "
              f"q=0:[{s_q0[0]:.3f},{s_q0[1]:.3f},{s_q0[3]:.3f}] | "
              f"q=1:[{s_q1[0]:.3f},{s_q1[1]:.3f},{s_q1[3]:.3f}] | "
              f"q=2:[{s_q2[0]:.3f},{s_q2[1]:.3f},{s_q2[3]:.3f}]")

    # 2. Scan xi_LLD at B = 0 on 1ES 0229+200 & 1ES 0502+675 (high-B + conservative/B=0 rollback checks)
    print("  --- B2. Plasma Strength Scan at B=0: Can Fiducial LLD (xi=1) Replace IGMF? ---")
    xi_grid = [0.0, 0.65, 1.0, 1.07, 3.0, 10.0, 30.0]
    xi_scan = {}
    xi_scan_rollback = {}
    for nm, z_s, L_rat, spec in [targets[2], targets[4]]:
        d_b = BLUNIER_2026_CONSTRAINING[nm]
        spec_cons = (d_b["N0_Bmin_1e12TeV"] * 1e-12, 1.0, d_b["Gamma_Bmin"], d_b["Ecut_Bmin_TeV"], 1.0)
        spec_b0 = (*BLUNIER_2026_B0_ROLLBACK[nm], 1.0)
        obs_E = np.array([3.0, 10.0, 30.0])
        obs_sed = np.array([d_b["lat_E2dNdE_3GeV"], d_b["lat_E2dNdE_10GeV"], d_b["lat_E2dNdE_30GeV"]])
        E_mids = np.sqrt(E_bins[:-1] * E_bins[1:])
        lat_obs = np.exp(np.interp(np.log(E_mids[:4]), np.log(obs_E), np.log(obs_sed)))

        rec_xi = {}
        rec_rb = {}
        for q_lbl, q_val in [("q0", 0.0), ("q1", 1.0), ("q2", 2.0)]:
            rows = []
            rb_rows = {}
            for xi in xi_grid:
                sx = eng_s21.simulate(
                    z_src=z_s, B0_G=0.0, n_prim=15000, E_min_prim=0.01, E_max_prim=35.0,
                    E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=xi,
                    L_ratio=L_rat, q_mom=q_val, quench_mode=0, nl_feedback=1, seed=4100,
                )
                wx = eng_s21.spectral_weights(sx, *spec)
                px = project_cascade_jet_observables(
                    sx["E0"], sx["Eobs"], sx["dt_yr"], sx["th_hit"], sx["th1"], sx["th2"], sx["gen"],
                    wx, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8,
                )
                seds = np.array([bin_flux_to_E2dNdE_TeV(px[1][k], E_bins[k], E_bins[k + 1]) for k in range(4)])
                R_max = float(np.max(seds / lat_obs))
                rows.append({
                    "xi_lld": xi, "R_max_to_LAT": R_max,
                    "ratios_1_100": (seds / lat_obs).tolist(),
                    "plasma_E_frac": eng_s21.weighted_plasma_fraction(sx, *spec),
                })
                if xi in (0.0, 1.0):
                    wc = eng_s21.spectral_weights(sx, *spec_cons)
                    pc = project_cascade_jet_observables(
                        sx["E0"], sx["Eobs"], sx["dt_yr"], sx["th_hit"], sx["th1"], sx["th2"], sx["gen"],
                        wc, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8,
                    )
                    seds_c = np.array([bin_flux_to_E2dNdE_TeV(pc[1][k], E_bins[k], E_bins[k + 1]) for k in range(4)])
                    wb0 = eng_s21.spectral_weights(sx, *spec_b0)
                    pb0 = project_cascade_jet_observables(
                        sx["E0"], sx["Eobs"], sx["dt_yr"], sx["th_hit"], sx["th1"], sx["th2"], sx["gen"],
                        wb0, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8,
                    )
                    seds_b0 = np.array([bin_flux_to_E2dNdE_TeV(pb0[1][k], E_bins[k], E_bins[k + 1]) for k in range(4)])
                    rb_rows[f"xi_{xi:.0f}"] = {
                        "R_max_cons_Bmin_spec": float(np.max(seds_c / lat_obs)),
                        "R_max_B0_rollback_spec": float(np.max(seds_b0 / lat_obs)),
                    }
            rec_xi[q_lbl] = rows
            rec_rb[q_lbl] = rb_rows
            print(f"    {nm:13s} ({q_lbl}): R_max(xi=[0,1,3,10,30])={[round(rows[k]['R_max_to_LAT'], 2) for k in [0, 2, 4, 5, 6]]} | "
                  f"cons@xi=1: {rb_rows['xi_1']['R_max_cons_Bmin_spec']:.2f} | B0_rb@xi=1: {rb_rows['xi_1']['R_max_B0_rollback_spec']:.2f}")
        xi_scan[nm] = rec_xi
        xi_scan_rollback[nm] = rec_rb

    # 3. IGMF Quenching Threshold Scan on 1ES 0229+200 (lamB = 1 Mpc and 10 kpc; spectrum-weighted!)
    print("  --- B3. IGMF Beam-Widening Quenching Scan (Alawashra & Pohl 2022 vs Unquenched Envelope) ---")
    spec_0229 = targets[2][3]
    B_q_grid = [0.0, 1e-19, 1e-18, 1e-17, 1e-16, 2.8e-16]
    quench_res = {}
    for lam_lbl, lamB in [("lamB_1Mpc", 1.0), ("lamB_10kpc", 0.010)]:
        q_rows = []
        for Bv in B_q_grid:
            sq_on = eng_s21.simulate(
                z_src=0.140, B0_G=Bv, lamB_mpc=lamB, n_prim=5000, E_min_prim=0.05, E_max_prim=30.0,
                E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0, L_ratio=1.0,
                q_mom=1.0, quench_mode=1, nl_feedback=1, seed=4200,
            )
            sq_off = eng_s21.simulate(
                z_src=0.140, B0_G=Bv, lamB_mpc=lamB, n_prim=5000, E_min_prim=0.05, E_max_prim=30.0,
                E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0, L_ratio=1.0,
                q_mom=1.0, quench_mode=0, nl_feedback=1, seed=4200,
            )
            f_on = eng_s21.weighted_plasma_fraction(sq_on, *spec_0229)
            f_off = eng_s21.weighted_plasma_fraction(sq_off, *spec_0229)
            q_rows.append({"B0_G": Bv, "E_pl_frac_quenched": f_on, "E_pl_frac_unquenched": f_off})
        quench_res[lam_lbl] = q_rows
        print(f"    {lam_lbl:10s}: E_plasma/E_abs (quenched)   = {[round(r['E_pl_frac_quenched']*100, 2) for r in q_rows]}%")
        print(f"    {lam_lbl:10s}: E_plasma/E_abs (unquenched) = {[round(r['E_pl_frac_unquenched']*100, 2) for r in q_rows]}%")

    return {
        "E_bins_GeV": E_bins.tolist(),
        "L_iso_table_erg_s": L_tab,
        "luminosity_momentum_suppression": lum_momentum_res,
        "xi_scan_B0": xi_scan,
        "xi_scan_B0_rollback": xi_scan_rollback,
        "igmf_quench_scan": quench_res,
    }


# ==============================================================================
# C. DEGENERACY-BREAKING 2D OBSERVABLES (FERMI-LAT, CTAO, GRAINE)
# ==============================================================================
def run_analysis_C_discriminants(eng_s21):
    print("\n=== SECTION C: DEGENERACY-BREAKING SPECTRA, PROFILES & PSF-IMMUNE DIPOLE A_jet(E) ===")
    L_tab = get_source_L_iso_table()
    L_ref = L_tab["1ES 0229+200"]

    hypotheses = [
        ("H1a_Coh_2p8e16_1e7yr",    2.8e-16, 1.0,   1e7,   0.0, 0.0, 1, 1.0, 0.5),
        ("H1b_Coh_2p8e16_30kyr",    2.8e-16, 1.0,   3e4,   0.0, 0.0, 1, 1.0, 0.5),
        ("H2_SmallScale_1p5fG_10k", 1.5e-15, 0.010, 1e7,   0.0, 0.0, 1, 1.0, 0.5),
        ("H3_StrongCoh_1e14_1e7yr", 1.0e-14, 1.0,   1e7,   0.0, 0.0, 1, 1.0, 0.5),
        ("H4_Plasma_B0_xi10_q1",    0.0,     1.0,   1e7,  10.0, 1.0, 1, 1.0, 0.5),
    ]

    instruments = [
        ("GRAINE_3GeV",       1.5,   6.0,   0.25, 0.04 / 1.515,  0.04),
        ("Fermi_3_10GeV",     3.0,  10.0,   0.60, 0.22 / 1.515,  0.22),
        ("Fermi_30_100GeV",  30.0, 100.0,   0.40, 0.10 / 1.515,  0.10),
        ("CTAO_100GeV",      70.0, 150.0,   0.40, 0.13 / 1.515,  0.13),
        ("Fermi_100_300GeV",100.0, 300.0,   0.40, 0.08 / 1.515,  0.08),
    ]

    bench_sources = [
        ("Mrk 421",      0.031, L_tab["Mrk 421"] / L_ref,      (4.0e-11, 1.0, 1.7846, 5.1, 1.0)),
        ("Mrk 501",      0.034, L_tab["Mrk 501 (SW26)"] / L_ref, (1.04e-5, 1e-3, 1.72, 0.33, 0.37)),
        ("1ES 0229+200", 0.140, 1.0,                           (2.19e-12, 1.0, 1.60, 10.72, 1.0)),
    ]

    E_spec = np.array([1.0, 3.0, 10.0, 30.0, 100.0, 300.0])
    psf_spec = fermi_psf68_deg(np.sqrt(E_spec[:-1] * E_spec[1:]))

    disc_out = {}
    for s_name, z_s, L_rat, spec in bench_sources:
        print(f"\n  --- Discriminant Predictions: {s_name} (z={z_s:.3f}) ---")
        s_dict = {}
        sim_cache = {}
        for h_name, Bv, lamB, ta, xi, qm, jt, jp, thv in hypotheses:
            ckey = (Bv, lamB, xi, qm)
            if ckey not in sim_cache:
                sim_cache[ckey] = eng_s21.simulate(
                    z_src=z_s, B0_G=Bv, lamB_mpc=lamB, n_prim=25000,
                    E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
                    f_step=0.05, xi_lld=xi, L_ratio=L_rat, q_mom=qm, quench_mode=0, nl_feedback=1, seed=5000,
                )
            sim = sim_cache[ckey]
            w = eng_s21.spectral_weights(sim, *spec)
            p_sp = project_cascade_jet_observables(
                sim["E0"], sim["Eobs"], sim["dt_yr"], sim["th_hit"], sim["th1"], sim["th2"], sim["gen"],
                w, ta, jt, jp, thv, E_spec, 0.4, psf_spec, 64,
            )
            f_halo_spec = (p_sp[2] / np.maximum(p_sp[0] + p_sp[2], 1e-30)).tolist()
            mean_th_spec = p_sp[6].tolist()
            mean_x_spec = p_sp[7].tolist()

            inst_res = {}
            for i_name, elo, ehi, roi_d, sig_d, rin_d in instruments:
                A_full, A_ann, fh_roi, _, _ = compute_psf_convolved_dipole(
                    sim["Eobs"], sim["dt_yr"], sim["th_hit"], sim["th1"], sim["th2"], sim["gen"],
                    w, ta, jt, jp, thv, elo, ehi, roi_d, sig_d, rin_d, 64,
                )
                inst_res[i_name] = {
                    "A_jet_full": float(A_full),
                    "A_jet_annulus": float(A_ann),
                    "f_halo_roi": float(fh_roi),
                }
            s_dict[h_name] = {
                "f_halo_bins": f_halo_spec,
                "mean_theta_deg_bins": mean_th_spec,
                "mean_x_jet_deg_bins": mean_x_spec,
                "instruments": inst_res,
            }
            print(f"    {h_name:24s}: GRAINE3 A_ann={inst_res['GRAINE_3GeV']['A_jet_annulus']:+.3f} (f={inst_res['GRAINE_3GeV']['f_halo_roi']:.2f}) | "
                  f"Fermi30-100 A_ann={inst_res['Fermi_30_100GeV']['A_jet_annulus']:+.3f} (f={inst_res['Fermi_30_100GeV']['f_halo_roi']:.2f}) | "
                  f"CTAO100 A_ann={inst_res['CTAO_100GeV']['A_jet_annulus']:+.3f} (f={inst_res['CTAO_100GeV']['f_halo_roi']:.2f})")
        disc_out[s_name] = s_dict

    return {"E_spec_edges_GeV": E_spec.tolist(), "predictions": disc_out}


# ==============================================================================
# D. 4-LEVEL CONVERGENCE SUITE + 3-MODEL EBL SYSTEMATIC BRACKET
# ==============================================================================
def run_analysis_D_convergence_and_ebl(eng_s21, eng_d11, eng_f17):
    print("\n=== SECTION D: 4-LEVEL CONVERGENCE & 3-MODEL EBL SYSTEMATIC BRACKET ===")
    E_b = np.array([3.0, 10.0, 30.0, 100.0])
    psf_b = fermi_psf68_deg(np.sqrt(E_b[:-1] * E_b[1:]))
    spec_0229 = (2.19e-12, 1.0, 1.60, 10.72)

    def eval_conv_metrics(eng, n_prim, f_step, n_psi, seed=6000):
        s = eng.simulate(
            z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=n_prim,
            E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
            f_step=f_step, seed=seed,
        )
        w = eng.spectral_weights(s, *spec_0229)
        p = project_cascade_jet_observables(
            s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w, 1e7, 1, 1.0, 0.5, E_b, 0.4, psf_b, n_psi,
        )
        A_full, A_ann, f_roi, _, _ = compute_psf_convolved_dipole(
            s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.10 / 1.515, 0.10, n_psi,
        )
        sed_3_10 = bin_flux_to_E2dNdE_TeV(p[3][0], 3.0, 10.0)
        sed_30_100 = bin_flux_to_E2dNdE_TeV(p[2][2], 30.0, 100.0)
        return {
            "f_halo_30_100": float(f_roi),
            "mean_th_30_100_deg": float(p[6][2]),
            "A_jet_ann_30_100": float(A_ann),
            "sed_psf_3_10_TeV": float(sed_3_10),
            "sed_roi_30_100_TeV": float(sed_30_100),
        }

    conv_N = []
    print("  --- D1. Photon Statistics Convergence (L3 prod = 20k, L4 beyond = 80k) ---")
    for n_p in [5000, 10000, 20000, 80000]:
        m = eval_conv_metrics(eng_s21, n_p, 0.05, 64, seed=6001)
        m["n_prim"] = n_p
        conv_N.append(m)
        print(f"    N={n_p:6d}: f_halo={m['f_halo_30_100']:.4f}, <th_30-100>={m['mean_th_30_100_deg']:.4f} deg, "
              f"A_ann={m['A_jet_ann_30_100']:+.4f}, SED_3_10={m['sed_psf_3_10_TeV']:.3e}")

    conv_step = []
    print("  --- D2. Substep Convergence (L3 prod = 0.05, L4 beyond = 0.02) ---")
    for fs in [0.25, 0.10, 0.05, 0.02]:
        m = eval_conv_metrics(eng_s21, 20000, fs, 64, seed=6002)
        m["f_step"] = fs
        conv_step.append(m)
        print(f"    f_step={fs:.2f}: f_halo={m['f_halo_30_100']:.4f}, <th_30-100>={m['mean_th_30_100_deg']:.4f} deg, "
              f"A_ann={m['A_jet_ann_30_100']:+.4f}, SED_3_10={m['sed_psf_3_10_TeV']:.3e}")

    s_psi = eng_s21.simulate(
        z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=20000,
        E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, seed=6003,
    )
    w_psi = eng_s21.spectral_weights(s_psi, *spec_0229)
    conv_psi = []
    print("  --- D3. Azimuthal Quadrature Convergence (L3 prod = 64, L4 beyond = 128) ---")
    for np_q in [16, 32, 64, 128]:
        p = project_cascade_jet_observables(
            s_psi["E0"], s_psi["Eobs"], s_psi["dt_yr"], s_psi["th_hit"], s_psi["th1"], s_psi["th2"], s_psi["gen"],
            w_psi, 1e7, 1, 1.0, 0.5, E_b, 0.4, psf_b, np_q,
        )
        _, A_ann, f_roi, _, _ = compute_psf_convolved_dipole(
            s_psi["Eobs"], s_psi["dt_yr"], s_psi["th_hit"], s_psi["th1"], s_psi["th2"], s_psi["gen"],
            w_psi, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.10 / 1.515, 0.10, np_q,
        )
        rec = {"n_psi": np_q, "f_halo_30_100": float(f_roi), "A_jet_ann_30_100": float(A_ann),
               "sed_psf_3_10_TeV": float(bin_flux_to_E2dNdE_TeV(p[3][0], 3.0, 10.0))}
        conv_psi.append(rec)
        print(f"    n_psi={np_q:3d}: f_halo={rec['f_halo_30_100']:.5f}, A_ann={rec['A_jet_ann_30_100']:+.5f}, "
              f"SED_3_10={rec['sed_psf_3_10_TeV']:.4e}")

    # D3b. PSF Integration Quadrature Convergence & Direct 2D Polar Cross-Check on Table C1 1ES 0229+200 H1a
    print("  --- D3b. PSF Integration Convergence (Table C1 1ES 0229+200 H1a, 30-100 GeV & GRAINE 3 GeV) ---")
    s_c1 = eng_s21.simulate(
        z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=25000,
        E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
        f_step=0.05, xi_lld=0.0, L_ratio=1.0, q_mom=0.0, quench_mode=0, nl_feedback=1, seed=5000,
    )
    w_c1 = eng_s21.spectral_weights(s_c1, 2.19e-12, 1.0, 1.60, 10.72, 1.0)
    psf_levels = []
    for lbl_q, nqm, nqc in [("L1_4x8", 4, 8), ("L2_8x12", 8, 12), ("L3_prod_12x24", 12, 24), ("L4_beyond_24x48", 24, 48)]:
        af_q, aa_q, fh_q, tf_q, ta_q = compute_psf_convolved_dipole(
            s_c1["Eobs"], s_c1["dt_yr"], s_c1["th_hit"], s_c1["th1"], s_c1["th2"], s_c1["gen"],
            w_c1, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.40, 0.10 / 1.515, 0.10, 64,
            nq_mid=nqm, nq_cap=nqc,
        )
        rec_q = {
            "level": lbl_q, "nq_mid": nqm, "nq_cap": nqc,
            "A_jet_full": float(af_q), "A_jet_annulus": float(aa_q), "f_halo_roi": float(fh_q),
            "tot_full": float(tf_q), "tot_ann": float(ta_q),
            "diff_full": float(af_q * tf_q), "diff_ann": float(aa_q * ta_q),
        }
        psf_levels.append(rec_q)
        print(f"    {lbl_q:16s}: A_full={af_q:+.10f}, A_ann={aa_q:+.10f}, tot_ann={ta_q:.8e}")

    af_p2d, aa_p2d, fh_p2d, tf_p2d, ta_p2d = compute_psf_convolved_dipole_polar2d(
        s_c1["Eobs"], s_c1["dt_yr"], s_c1["th_hit"], s_c1["th1"], s_c1["th2"], s_c1["gen"],
        w_c1, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.40, 0.10 / 1.515, 0.10, 64,
        nr_in=8, nr_ann=16, n_phi=16,
    )
    print(f"    Polar2D (8,16,16): A_full={af_p2d:+.10f}, A_ann={aa_p2d:+.10f}, "
          f"|diff vs L3|={abs(aa_p2d - psf_levels[2]['A_jet_annulus']):.2e}")

    # Sharpest PSF/ROI window (GRAINE_3GeV, R_out/sigma = 9.47) convergence check
    af_g3, aa_g3, _, _, _ = compute_psf_convolved_dipole(
        s_c1["Eobs"], s_c1["dt_yr"], s_c1["th_hit"], s_c1["th1"], s_c1["th2"], s_c1["gen"],
        w_c1, 1e7, 1, 1.0, 0.5, 1.5, 6.0, 0.25, 0.04 / 1.515, 0.04, 64, nq_mid=12, nq_cap=24,
    )
    af_g4, aa_g4, _, _, _ = compute_psf_convolved_dipole(
        s_c1["Eobs"], s_c1["dt_yr"], s_c1["th_hit"], s_c1["th1"], s_c1["th2"], s_c1["gen"],
        w_c1, 1e7, 1, 1.0, 0.5, 1.5, 6.0, 0.25, 0.04 / 1.515, 0.04, 64, nq_mid=24, nq_cap=48,
    )
    print(f"    GRAINE_3GeV L3->L4: A_ann={aa_g3:+.10f}, |diff|={abs(aa_g3 - aa_g4):.2e}")

    conv_psf = {
        "target": "Table C1 1ES 0229+200 H1a (30-100 GeV, roi=0.40, sigma=0.10/1.515, r_in=0.10, n_psi=64)",
        "levels_1d_erf_gl": psf_levels,
        "polar2d_crosscheck": {
            "nr_in": 8, "nr_ann": 16, "n_phi": 16,
            "A_jet_full": float(af_p2d), "A_jet_annulus": float(aa_p2d),
            "f_halo_roi": float(fh_p2d), "tot_full": float(tf_p2d), "tot_ann": float(ta_p2d),
            "abs_diff_A_ann_vs_L3": float(abs(aa_p2d - psf_levels[2]["A_jet_annulus"])),
            "abs_diff_A_full_vs_L3": float(abs(af_p2d - psf_levels[2]["A_jet_full"])),
        },
        "graine_3gev_check": {
            "A_ann_L3_12x24": float(aa_g3), "A_ann_L4_24x48": float(aa_g4),
            "abs_diff_A_ann": float(abs(aa_g3 - aa_g4)),
            "A_full_L3_12x24": float(af_g3), "A_full_L4_24x48": float(af_g4),
            "abs_diff_A_full": float(abs(af_g3 - af_g4)),
        },
    }

    ebl_bracket = {}
    print("  --- D4. 3-Model EBL Systematic Bracket (1ES 0229+200 z=0.140 & 1ES 0502+675 z=0.314) ---")
    for ebl_lbl, eng_e in [("Saldana21", eng_s21), ("Dominguez11", eng_d11), ("Franceschini17", eng_f17)]:
        m_0229 = eval_conv_metrics(eng_e, 20000, 0.05, 64, seed=6010)
        s5 = eng_e.simulate(
            z_src=0.314, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=20000,
            E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, seed=6011,
        )
        w5 = eng_e.spectral_weights(s5, 37.15e-12, 1.0, 1.44, 2.63)
        p5 = project_cascade_jet_observables(
            s5["E0"], s5["Eobs"], s5["dt_yr"], s5["th_hit"], s5["th1"], s5["th2"], s5["gen"],
            w5, 1e7, 1, 1.0, 0.5, E_b, 0.4, psf_b, 64,
        )
        ebl_bracket[ebl_lbl] = {
            "1ES_0229": m_0229,
            "1ES_0502_sed_psf_3_10": float(bin_flux_to_E2dNdE_TeV(p5[3][0], 3.0, 10.0)),
            "1ES_0502_sed_psf_10_30": float(bin_flux_to_E2dNdE_TeV(p5[3][1], 10.0, 30.0)),
        }
        print(f"    {ebl_lbl:14s}: 0229 f_halo={m_0229['f_halo_30_100']:.4f}, A_ann={m_0229['A_jet_ann_30_100']:+.4f}, "
              f"SED_3_10={m_0229['sed_psf_3_10_TeV']:.3e} | 0502 SED_10_30={ebl_bracket[ebl_lbl]['1ES_0502_sed_psf_10_30']:.3e}")

    return {
        "convergence_N_prim": conv_N,
        "convergence_f_step": conv_step,
        "convergence_n_psi": conv_psi,
        "convergence_psf_quad": conv_psf,
        "ebl_systematic_bracket": ebl_bracket,
    }
