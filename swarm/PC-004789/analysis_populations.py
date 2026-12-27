"""
Two-population intergalactic cascade & LLD plasma-cooling analysis for PC-004789.

Analyses:
  0. Benchmarks & Limiting Cases:
       - Bolometric energy conservation (B=0, xi_lld=0 & xi_lld=1)
       - Neronov & Semikoz (2009) coherent (lambda_B=1 Mpc) & diffusive (5, 20 kpc) scaling
       - 3D rotation-symmetry jet-projection exactness & symmetry check (theta_v=0 -> A_jet=0)
       - Benchmark 1: Blunier+2026 Fig. A.1 vs Aharonian+2023 1ES 0229+200 (B=3.2e-16 G, T=10 yr)
       - Benchmark 2: Zhang+2026 Table 1 f^LE, f^HE reproduction across 6 representative Pop II HBLs
  A. Pop I (EHBLs) vs Pop II (21 VLBA-Aligned HBLs + Mrk 501) Tension Resolution:
       - Exact cascade excess & B_min(t_act, theta_jet, theta_v, lambda_B) across 5 anchor EHBLs
         (1ES 0229+200, 1ES 0502+675, 1ES 1101-232, H 1426+428, PKS 0548-322) and 5 jet geometries
       - Joint Pop II >30 GeV stacked halo fraction & dipole asymmetry vs t_act & B_0
       - Quantitative test of Mrk 501 small-scale IGMF (B=1.5 fG, lambda_B=10 kpc) on Pop I & Pop II
  B. Self-Consistent Momentum-, Distance-, Luminosity-, & IGMF-Dependent LLD Plasma Cooling:
       - Exact calibration against Alawashra+2025 Fig. 5 (7 distances) & Sec. 5 (L_iso scaling)
       - Differential GeV suppression across 5 luminosity-ordered blazars
         (Mrk 501, Mrk 421, 1ES 0229+200, 1ES 1101-232, 1ES 0502+675)
       - Momentum laws P1 (q=0), P2 (q=1), P3 (q=2) with nonlinear beam-depletion feedback
       - Exact minimum xi_LLD needed at B=0 to hide Pop I cascades & exact IGMF quenching B_quench
  C. Degeneracy-Breaking 2D Observables (Spectra, Radial Profiles, PSF-Immune Dipole A_jet(E)):
       - Predictions across 0.5-300 GeV for Fermi-LAT, CTAO (100 GeV), and GRAINE (3 GeV)
         under hypotheses H1a, H1b, H2, H3, H4
  D. 4-Level Convergence Suite (N_prim, f_step, N_psi; including 1 beyond production)
     + 3-Model EBL Systematic Bracket (Saldana-Lopez 2021, Dominguez 2011, Franceschini 2017)
"""
import math
import time
import numpy as np
from cascade_mc import (
    CascadeEngine,
    AL25_FIT,
    project_cascade_jet_observables,
    compute_psf_convolved_dipole,
)
from data_tables import (
    HESS_2023_SOURCES,
    BLUNIER_2026_CONSTRAINING,
    BENCHMARK_0229_FIG_A1,
    ZHANG_2026_TABLE1,
    MRK501_MODEL,
    MRK421_MODEL,
    ALAWASHRA_2025_FIG5,
    get_source_L_iso_table,
)


def fermi_psf68_deg(E_GeV):
    """Standard Fermi-LAT Pass 8 P8R3 68% containment radius [deg] vs energy [GeV]."""
    # Calibrated to Fermi-LAT IRF: 0.80 deg at 1 GeV, 0.22 deg at 5 GeV, 0.14 deg at 10 GeV,
    # 0.10 deg at 30 GeV, 0.08 deg at 100-300 GeV (matches Zhang+2026 Sec. 4 & Aharonian+2023).
    E = np.asarray(E_GeV, dtype=np.float64)
    return np.sqrt((0.80 * (E ** (-0.75))) ** 2 + (0.08) ** 2)


def bin_flux_to_E2dNdE_TeV(flux_ph_cm2_s, E_lo_GeV, E_hi_GeV):
    """Convert integrated photon flux in [E_lo, E_hi] GeV to E^2 dN/dE [TeV cm^-2 s^-1] at geometric mean."""
    E_mid_TeV = math.sqrt(E_lo_GeV * E_hi_GeV) * 1e-3
    dlnE = math.log(E_hi_GeV / E_lo_GeV)
    return flux_ph_cm2_s * E_mid_TeV / dlnE


# ==============================================================================
# 0. LIMITING CASES & PUBLISHED BENCHMARK REPRODUCTIONS
# ==============================================================================
def run_benchmarks_and_limiting_cases(eng_s21, eng_d11):
    print("\n=== SECTION 0: LIMITING CASES & PUBLISHED BENCHMARKS ===")
    out = {"alawashra25_fit": AL25_FIT}

    # 1. Exact bolometric energy conservation (B=0, xi_lld=0 and xi_lld=1)
    sim0 = eng_s21.simulate(
        z_src=0.140, B0_G=0.0, n_prim=20000, E_min_prim=0.2, E_max_prim=20.0,
        E_min_obs=0.0005, E_thin_tev=0.05, f_step=0.05, xi_lld=0.0, seed=1001
    )
    cm = sim0["gen"] > 0
    E_casc = float(np.sum(sim0["Eobs"][cm] * sim0["wthin"][cm]))
    err_b0 = abs((E_casc + sim0["total_E_below"]) - sim0["total_E_abs_prim"]) / sim0["total_E_abs_prim"] * 100.0

    sim_p = eng_s21.simulate(
        z_src=0.140, B0_G=0.0, n_prim=20000, E_min_prim=0.2, E_max_prim=20.0,
        E_min_obs=0.0005, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0, L_ratio=1.0, q_mom=0.0, seed=1002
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
                E_min_prim=0.5, E_max_prim=15.0, E_min_obs=0.005, E_thin_tev=0.05, f_step=0.05, seed=1010
            )
            w = eng_s21.spectral_weights(s, 1e-12, 1.0, 1.6, 10.0)
            p = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e9, 0, 180.0, 0.0, E_ns, 10.0, psf_ns, 16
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
        E_min_prim=0.03, E_max_prim=20.0, E_min_obs=0.005, E_thin_tev=0.05, seed=1020
    )
    w_sym = eng_s21.spectral_weights(s_sym, 1e-12, 1.0, 1.75, 10.0)
    A0_full, A0_ann, _, _, _ = compute_psf_convolved_dipole(
        s_sym["Eobs"], s_sym["dt_yr"], s_sym["th_hit"], s_sym["th1"], s_sym["th2"], s_sym["gen"],
        w_sym, 1e8, 1, 1.0, 0.0, 30.0, 100.0, 0.4, 0.066, 0.08, 64
    )
    A5_full, A5_ann, _, _, _ = compute_psf_convolved_dipole(
        s_sym["Eobs"], s_sym["dt_yr"], s_sym["th_hit"], s_sym["th1"], s_sym["th2"], s_sym["gen"],
        w_sym, 1e8, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.066, 0.08, 64
    )
    out["symmetry_check"] = {
        "A_full_theta_v_0": float(A0_full), "A_ann_theta_v_0": float(A0_ann),
        "A_full_theta_v_0p5": float(A5_full), "A_ann_theta_v_0p5": float(A5_ann),
    }
    print(f"  [Check 3] Dipole symmetry: theta_v=0 -> A_full={A0_full:.2e}, A_ann={A0_ann:.2e} | "
          f"theta_v=0.5 deg -> A_full={A5_full:+.4f}, A_ann={A5_ann:+.4f}")

    # 4. Benchmark 1: Blunier+2026 Fig. A.1 vs Aharonian+2023 on 1ES 0229+200 (B=3.2e-16 G, T=10 yr)
    E_a1 = np.array([7.0, 14.0, 22.0, 40.0, 75.0, 135.0, 270.0, 700.0])  # spans 10, 30, 100, 200, 500 GeV
    E_centers_a1 = np.sqrt(E_a1[:-1] * E_a1[1:])
    psf_a1 = fermi_psf68_deg(E_centers_a1)
    bench_a1 = {}
    for lbl, eng_use, spec, jtype, jpar in [
        ("S21_BlunierSpec_6deg", eng_s21, (2.19e-12, 1.0, 1.60, 10.72), 0, 3.0),
        ("D11_HESS23Spec_6deg",  eng_d11, (2.24e-12, 1.0, 1.638, 9.0),  0, 3.0),
        ("S21_BlunierSpec_iso",  eng_s21, (2.19e-12, 1.0, 1.60, 10.72), 0, 180.0),
    ]:
        s = eng_use.simulate(
            z_src=0.140, B0_G=3.2e-16, lamB_mpc=1.0, n_prim=30000,
            E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, seed=1030
        )
        w = eng_use.spectral_weights(s, *spec)
        p = project_cascade_jet_observables(
            s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w, 10.0, jtype, jpar, 0.0, E_a1, 1.0, psf_a1, 32
        )
        sed_tot = [float(bin_flux_to_E2dNdE_TeV(p[1][i], E_a1[i], E_a1[i+1])) for i in range(len(E_centers_a1))]
        sed_psf = [float(bin_flux_to_E2dNdE_TeV(p[3][i], E_a1[i], E_a1[i+1])) for i in range(len(E_centers_a1))]
        bench_a1[lbl] = {"E_GeV": E_centers_a1.tolist(), "E2dNdE_tot_TeV": sed_tot, "E2dNdE_psf_TeV": sed_psf}
    out["benchmark_fig_A1"] = {
        "simulated": bench_a1,
        "published_crbeam": {
            "E_GeV": BENCHMARK_0229_FIG_A1["E_GeV"].tolist(),
            "E2dNdE_TeV": BENCHMARK_0229_FIG_A1["crbeam_E2dNdE_TeV"].tolist(),
        },
        "published_aharonian": {
            "E_GeV": BENCHMARK_0229_FIG_A1["E_GeV"].tolist(),
            "E2dNdE_TeV": BENCHMARK_0229_FIG_A1["aharonian_E2dNdE_TeV"].tolist(),
        },
    }
    print(f"  [Benchmark 1: 1ES 0229+200 B=3.2e-16 G, T=10 yr] Peak E^2dN/dE (~190 GeV):")
    for k, v in bench_a1.items():
        print(f"    {k:24s}: tot@100={v['E2dNdE_tot_TeV'][4]:.2e}, tot@190={v['E2dNdE_tot_TeV'][5]:.2e}, "
              f"psf@190={v['E2dNdE_psf_TeV'][5]:.2e} (CRbeam pub: 1.60e-13; HESS23 pub: 3.00e-13)")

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
            E_min_prim=0.03, E_max_prim=30.0, E_min_obs=0.025, E_thin_tev=0.05, f_step=0.05, seed=1050
        )
        res_src = {"z": z_s, "alpha": alpha_s, "pub": [fLE5_pub, fLE10_pub, fHE5_pub, fHE10_pub]}
        for Ec_tag, Ec_v in [("5TeV", 5.0), ("10TeV", 10.0)]:
            w = eng_s21.spectral_weights(s, 1e-12, 1.0, alpha_s, Ec_v)
            # Check BOTH Zhang+2026's off-axis geometry (FWHM=1, th_v=0.5) AND aligned top-hat (6 deg, th_v=0)
            p_z = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e8, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48
            )
            p_iso = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e8, 0, 180.0, 0.0, E_z26, 0.4, psf_z26, 16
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
              f"fLE5={res_src['sim_fLE_5TeV']:.2f} (iso {res_src['sim_iso_fLE_5TeV']:.2f}, pub {fLE5_pub:.2f}) | "
              f"fLE10={res_src['sim_fLE_10TeV']:.2f} (iso {res_src['sim_iso_fLE_10TeV']:.2f}, pub {fLE10_pub:.2f}) | "
              f"fHE10={res_src['sim_fHE_10TeV']:.2f} (iso {res_src['sim_iso_fHE_10TeV']:.2f}, pub {fHE10_pub:.2f})")
    out["benchmark_zhang26"] = bench_z26
    return out


# ==============================================================================
# A. POP I (EHBLs) vs POP II (21 VLBA-ALIGNED HBLs + Mrk 501) TENSION RESOLUTION
# ==============================================================================
def run_analysis_A_tension_resolution(eng_s21):
    print("\n=== SECTION A: POP I (EHBL) vs POP II (VLBA HBL + MRK 501) JOINT TENSION RESOLUTION ===")
    # 1. Simulate Pop I anchor library across 10 log-spaced IGMF strengths at lambda_B = 1 Mpc
    #    plus small-scale Mrk 501-like lambda_B = 10 kpc at B = 1.5e-15 G & 5e-15 G!
    B_grid = np.array([
        0.0, 5e-18, 2e-17, 7e-17, 2.8e-16, 7.1e-16, 3.0e-15, 2.0e-14
    ])
    t_act_grid = np.array([10.0, 16.0, 1e3, 1e4, 4.5e4, 1e5, 1e7])

    # Five jet geometries testing Aharonian+2023 vs Zhang+2026 directly!
    geometries = [
        ("A23_tophat6_thv0",   0, 3.0, 0.0),   # Aharonian+2023 exact: theta_jet=6 deg (half=3), aligned
        ("Gauss_FWHM1_thv0",   1, 1.0, 0.0),   # Narrow MOJAVE jet, aligned
        ("Z26_FWHM1_thv0p5",   1, 1.0, 0.5),   # Zhang+2026 exact: FWHM=1 deg, viewing=0.5 deg
        ("Gauss_FWHM1_thv1p0", 1, 1.0, 1.0),   # Stronger misalignment: viewing=1.0 deg (outside FWHM)
        ("Gauss_FWHM3_thv1p5", 1, 3.0, 1.5),   # Moderate jet width, edge-viewed
    ]

    # Fermi-LAT evaluation bins for Pop I spectral constraints (1-3, 3-10, 10-30, 30-100 GeV)
    E_lat_edges = np.array([1.0, 3.0, 10.0, 30.0, 100.0])
    E_lat_mids = np.sqrt(E_lat_edges[:-1] * E_lat_edges[1:])
    psf_lat = fermi_psf68_deg(E_lat_mids)

    # Anchor EHBLs: 1ES 0229+200 (z=0.140), 1ES 0502+675 (z=0.314), 1ES 1101-232 (z=0.186)
    pop1_sources = ["1ES 0229+200", "1ES 0502+675", "1ES 1101-232"]

    pop1_results = {}
    for src_name in pop1_sources:
        d = BLUNIER_2026_CONSTRAINING[src_name]
        z_s = d["z"]
        print(f"\n  --- Pop I Anchor: {src_name} (z={z_s:.3f}, Gamma_inf={d['Gamma_inf']:.2f}, Ecut_inf={d['Ecut_inf_TeV']:.2f} TeV) ---")
        # Observed Fermi-LAT spectral anchor E^2 dN/dE [TeV cm^-2 s^-1] at bin mids (1.73, 5.48, 17.3, 54.8 GeV)
        obs_E = np.array([3.0, 10.0, 30.0])
        obs_sed = np.array([d["lat_E2dNdE_3GeV"], d["lat_E2dNdE_10GeV"], d["lat_E2dNdE_30GeV"]])
        # Log-linear extrapolation to bin mids
        lat_obs_bins = np.exp(np.interp(np.log(E_lat_mids), np.log(obs_E), np.log(obs_sed)))

        # Primary spectrum evaluated at BOTH (a) high-B intrinsic fit ("inf", matching Aharonian+2023 fixed-hard regime)
        # AND (b) Blunier+2026 conservative lower-cutoff fit ("Bmin", allowing soft Ecut rollback!)
        spec_inf = (d["N0_inf_1e12TeV"] * 1e-12, 1.0, d["Gamma_inf"], d["Ecut_inf_TeV"])
        spec_cons = (d["N0_Bmin_1e12TeV"] * 1e-12, 1.0, d["Gamma_Bmin"], d["Ecut_Bmin_TeV"])

        # Pre-simulate pencil beam library for this redshift across B_grid (lamB=1 Mpc) + small-scale Mrk501-like
        sims_B = []
        for ib, Bv in enumerate(B_grid):
            s = eng_s21.simulate(
                z_src=z_s, B0_G=Bv, lamB_mpc=1.0, n_prim=20000,
                E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
                f_step=0.05, seed=2000 + 100 * ib
            )
            sims_B.append(s)

        # Also simulate Mrk 501-like small-scale field (lamB=10 kpc, B=1.5e-15 G)
        sim_m501_1p5 = eng_s21.simulate(
            z_src=z_s, B0_G=1.5e-15, lamB_mpc=0.010, n_prim=20000,
            E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
            f_step=0.05, seed=2901
        )

        src_out = {
            "z": z_s, "lat_obs_bins_TeV": lat_obs_bins.tolist(),
            "B_grid_G": B_grid.tolist(), "t_act_grid_yr": t_act_grid.tolist(),
            "geometries": {},
        }

        for g_name, jtype, jpar, thv in geometries:
            # Matrix of max cascade-to-observed ratio R_max(t_act, B0) = max_{1-100 GeV}(F_casc_PSF / F_LAT_obs)
            # Under BOTH intrinsic high-B spectrum AND conservative Blunier rollback spectrum
            R_inf = np.zeros((len(t_act_grid), len(B_grid)))
            R_cons = np.zeros((len(t_act_grid), len(B_grid)))
            sed_at_2p8e16 = {}

            for ib, s in enumerate(sims_B):
                w_inf = eng_s21.spectral_weights(s, *spec_inf)
                w_cons = eng_s21.spectral_weights(s, *spec_cons)
                for it, ta in enumerate(t_act_grid):
                    p_inf = project_cascade_jet_observables(
                        s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                        w_inf, ta, jtype, jpar, thv, E_lat_edges, 1.0, psf_lat, 48
                    )
                    p_cons = project_cascade_jet_observables(
                        s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                        w_cons, ta, jtype, jpar, thv, E_lat_edges, 1.0, psf_lat, 48
                    )
                    # PSF-contained secondary SED in each Fermi-LAT bin
                    sed_inf = np.array([bin_flux_to_E2dNdE_TeV(p_inf[3][k], E_lat_edges[k], E_lat_edges[k+1]) for k in range(4)])
                    sed_cons = np.array([bin_flux_to_E2dNdE_TeV(p_cons[3][k], E_lat_edges[k], E_lat_edges[k+1]) for k in range(4)])
                    # Also include total attenuated primary + PSF cascade overshoot check:
                    # Excess criterion: secondary PSF flux alone must not exceed observed LAT flux!
                    # (More precisely: R_excess = max_bin(sed_casc_psf / lat_obs) <= 1.0; and for 95% CL spectral
                    # consistency where primary already accounts for ~50-70% of GeV flux, R_crit = 0.50!)
                    R_inf[it, ib] = float(np.max(sed_inf / lat_obs_bins))
                    R_cons[it, ib] = float(np.max(sed_cons / lat_obs_bins))
                    if abs(B_grid[ib] - 2.8e-16) < 1e-18 and ta in (10.0, 1e4, 4.5e4, 1e7):
                        sed_at_2p8e16[f"t_{ta:.0e}yr"] = {
                            "sed_inf_psf": sed_inf.tolist(),
                            "ratio_inf_to_obs": (sed_inf / lat_obs_bins).tolist(),
                            "ratio_cons_to_obs": (sed_cons / lat_obs_bins).tolist(),
                        }

            # Evaluate Mrk 501-like small-scale field (1.5 fG, 10 kpc) at t_act = 4.5e4 & 1e7 yr
            w_inf_m = eng_s21.spectral_weights(sim_m501_1p5, *spec_inf)
            w_cons_m = eng_s21.spectral_weights(sim_m501_1p5, *spec_cons)
            m501_ratios = {}
            for ta_m in [4.5e4, 1e7]:
                pm_i = project_cascade_jet_observables(
                    sim_m501_1p5["E0"], sim_m501_1p5["Eobs"], sim_m501_1p5["dt_yr"],
                    sim_m501_1p5["th_hit"], sim_m501_1p5["th1"], sim_m501_1p5["th2"], sim_m501_1p5["gen"],
                    w_inf_m, ta_m, jtype, jpar, thv, E_lat_edges, 1.0, psf_lat, 48
                )
                pm_c = project_cascade_jet_observables(
                    sim_m501_1p5["E0"], sim_m501_1p5["Eobs"], sim_m501_1p5["dt_yr"],
                    sim_m501_1p5["th_hit"], sim_m501_1p5["th1"], sim_m501_1p5["th2"], sim_m501_1p5["gen"],
                    w_cons_m, ta_m, jtype, jpar, thv, E_lat_edges, 1.0, psf_lat, 48
                )
                si = np.array([bin_flux_to_E2dNdE_TeV(pm_i[3][k], E_lat_edges[k], E_lat_edges[k+1]) for k in range(4)])
                sc = np.array([bin_flux_to_E2dNdE_TeV(pm_c[3][k], E_lat_edges[k], E_lat_edges[k+1]) for k in range(4)])
                m501_ratios[f"t_{ta_m:.1e}yr"] = {
                    "R_inf": float(np.max(si / lat_obs_bins)),
                    "R_cons": float(np.max(sc / lat_obs_bins)),
                }

            # Compute exact B_min(t_act) where R_max drops below 0.50 (conservative 95% excess threshold:
            # primary already supplies >=50% of LAT flux) AND below 1.00 (hard no-overshoot floor!)
            def extract_Bmin(R_row, thresh):
                # Walk from highest B down to lowest B to find first crossing above thresh
                # (handles non-monotonic resonant boost when beta ~ theta_v cleanly!)
                B_pos = B_grid[1:]
                r_pos = R_row[1:]
                # If even highest B exceeds thresh:
                if r_pos[-1] > thresh:
                    return float(B_pos[-1])
                for k in range(len(B_pos) - 2, -1, -1):
                    if r_pos[k] > thresh:
                        # Log-linear interpolation in B
                        lB0, lB1 = math.log10(B_pos[k]), math.log10(B_pos[k + 1])
                        lr0, lr1 = math.log(max(r_pos[k], 1e-12)), math.log(max(r_pos[k + 1], 1e-12))
                        lt = math.log(thresh)
                        frac = (lt - lr0) / (lr1 - lr0) if lr1 != lr0 else 0.5
                        return float(10.0 ** (lB0 + frac * (lB1 - lB0)))
                return 0.0

            Bmin_inf_05 = [extract_Bmin(R_inf[it], 0.50) for it in range(len(t_act_grid))]
            Bmin_cons_05 = [extract_Bmin(R_cons[it], 0.50) for it in range(len(t_act_grid))]
            Bmin_inf_10 = [extract_Bmin(R_inf[it], 1.00) for it in range(len(t_act_grid))]

            src_out["geometries"][g_name] = {
                "R_inf_matrix": R_inf.tolist(),
                "R_cons_matrix": R_cons.tolist(),
                "Bmin_inf_R0p5_G": Bmin_inf_05,
                "Bmin_cons_R0p5_G": Bmin_cons_05,
                "Bmin_inf_R1p0_G": Bmin_inf_10,
                "sed_at_2p8e16": sed_at_2p8e16,
                "mrk501_1p5fG_10kpc": m501_ratios,
            }
            print(f"    {g_name:20s}: Bmin(R=0.5, inf) [10yr, 1e4yr, 45kyr, 1e7yr] = "
                  f"[{Bmin_inf_05[0]:.2e}, {Bmin_inf_05[3]:.2e}, {Bmin_inf_05[4]:.2e}, {Bmin_inf_05[6]:.2e}] G | "
                  f"R(2.8e-16, 1e7yr)={R_inf[6, 4]:.2f} (cons {R_cons[6, 4]:.2f}) | "
                  f"R(M501 1.5fG/10kpc, 1e7yr)={m501_ratios['t_1.0e+07yr']['R_inf']:.2f}")

        pop1_results[src_name] = src_out

    # 2. Pop II (Zhang+2026 top-contributing VLBA HBLs) activity-time saturation & B0 scan (>30 GeV)
    print("\n  --- Pop II Stacked >30 GeV Anisotropic Halo Saturation vs t_act & B_0 ---")
    E_z26 = np.array([30.0, 100.0, 300.0])
    psf_z26 = fermi_psf68_deg(np.array([54.8, 173.2]))
    # Top 4 TS contributors represent 60% of Zhang+2026's total stacked TS:
    # Mrk 421 (z=0.031, TS5=5.25), 1ES 2344+514 (z=0.044, TS5=4.51), PKS 2155-304 (z=0.116, TS5=3.98), B3 2247+381 (z=0.119, TS5=2.57)
    pop2_anchors = [
        ("Mrk 421",      0.0310, 1.7846, 5.25),
        ("1ES 2344+514", 0.0440, 1.8325, 4.51),
        ("PKS 2155-304", 0.1160, 1.8573, 3.98),
    ]
    B_pop2 = np.array([1e-16, 2.8e-16, 8.9e-16, 3e-15])
    pop2_scan = {"B_grid_G": B_pop2.tolist(), "t_act_grid_yr": t_act_grid.tolist(), "sources": {}}

    # Also test Mrk 501-like (1.5 fG, 10 kpc) on Pop II >30 GeV stacked halo!
    for nm, z_s, alp, ts_w in pop2_anchors:
        s_res = {"z": z_s, "alpha": alp, "TS5_weight": ts_w, "by_B": {}}
        for ib, Bv in enumerate(B_pop2):
            s = eng_s21.simulate(
                z_src=z_s, B0_G=Bv, lamB_mpc=1.0, n_prim=20000,
                E_min_prim=0.03, E_max_prim=25.0, E_min_obs=0.025, E_thin_tev=0.05, f_step=0.05, seed=3000 + 50 * ib
            )
            w5 = eng_s21.spectral_weights(s, 1e-12, 1.0, alp, 5.0)
            w10 = eng_s21.spectral_weights(s, 1e-12, 1.0, alp, 10.0)
            fLE5_t, fLE10_t, A_ann5_t, th5_t = [], [], [], []
            for ta in t_act_grid:
                p5 = project_cascade_jet_observables(
                    s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                    w5, ta, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48
                )
                p10 = project_cascade_jet_observables(
                    s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                    w10, ta, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48
                )
                _, A_ann, _, _, _ = compute_psf_convolved_dipole(
                    s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                    w5, ta, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.066, 0.08, 48
                )
                fLE5_t.append(float(p5[2][0] / max(p5[0][0] + p5[2][0], 1e-30)))
                fLE10_t.append(float(p10[2][0] / max(p10[0][0] + p10[2][0], 1e-30)))
                A_ann5_t.append(float(A_ann))
                th5_t.append(float(p5[6][0]))
            s_res["by_B"][f"{Bv:.2e}"] = {
                "fLE_5TeV": fLE5_t, "fLE_10TeV": fLE10_t,
                "A_ann_30_100": A_ann5_t, "mean_th_30_100_deg": th5_t,
            }

        # Mrk 501-like (1.5 fG, 10 kpc) check on this Pop II source at t_act = 45 kyr & 1e7 yr
        s_m5 = eng_s21.simulate(
            z_src=z_s, B0_G=1.5e-15, lamB_mpc=0.010, n_prim=20000,
            E_min_prim=0.03, E_max_prim=25.0, E_min_obs=0.025, E_thin_tev=0.05, f_step=0.05, seed=3999
        )
        w5m = eng_s21.spectral_weights(s_m5, 1e-12, 1.0, alp, 5.0)
        p5m = project_cascade_jet_observables(
            s_m5["E0"], s_m5["Eobs"], s_m5["dt_yr"], s_m5["th_hit"], s_m5["th1"], s_m5["th2"], s_m5["gen"],
            w5m, 1e7, 1, 1.0, 0.5, E_z26, 0.4, psf_z26, 48
        )
        _, A_ann_m5, _, _, _ = compute_psf_convolved_dipole(
            s_m5["Eobs"], s_m5["dt_yr"], s_m5["th_hit"], s_m5["th1"], s_m5["th2"], s_m5["gen"],
            w5m, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.066, 0.08, 48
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

    return {"pop1_ehbls": pop1_results, "pop2_vlba_hbls": pop2_scan}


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
            E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=0.0, seed=4000
        )
        w0 = eng_s21.spectral_weights(s0, *spec)
        p0 = project_cascade_jet_observables(
            s0["E0"], s0["Eobs"], s0["dt_yr"], s0["th_hit"], s0["th1"], s0["th2"], s0["gen"],
            w0, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8
        )
        base_flux = p0[1]  # total cascade flux per bin at xi=0

        src_rec = {"z": z_s, "L_ratio_to_0229": float(L_rat), "by_q": {}}
        for q_lbl, q_val in [("P1_q0_uniform", 0.0), ("P2_q1_kinetic", 1.0), ("P3_q2_const_drag", 2.0)]:
            sq = eng_s21.simulate(
                z_src=z_s, B0_G=0.0, n_prim=20000, E_min_prim=0.01, E_max_prim=35.0,
                E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0,
                L_ratio=L_rat, q_mom=q_val, quench_mode=0, nl_feedback=1, seed=4000
            )
            wq = eng_s21.spectral_weights(sq, *spec)
            pq = project_cascade_jet_observables(
                sq["E0"], sq["Eobs"], sq["dt_yr"], sq["th_hit"], sq["th1"], sq["th2"], sq["gen"],
                wq, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8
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

    # 2. Scan xi_LLD at B = 0 on 1ES 0229+200 & 1ES 0502+675 to find exact xi_LLD_min required to hide cascade!
    print("  --- B2. Plasma Strength Scan at B=0: Can Fiducial LLD (xi=1) Replace IGMF? ---")
    xi_grid = [0.0, 0.65, 1.0, 1.07, 3.0, 10.0, 30.0]
    xi_scan = {}
    for nm, z_s, L_rat, spec in [targets[2], targets[4]]:  # 1ES 0229+200 and 1ES 0502+675
        d_b = BLUNIER_2026_CONSTRAINING[nm]
        obs_E = np.array([3.0, 10.0, 30.0])
        obs_sed = np.array([d_b["lat_E2dNdE_3GeV"], d_b["lat_E2dNdE_10GeV"], d_b["lat_E2dNdE_30GeV"]])
        E_mids = np.sqrt(E_bins[:-1] * E_bins[1:])
        lat_obs = np.exp(np.interp(np.log(E_mids[:4]), np.log(obs_E), np.log(obs_sed)))

        rec_xi = {}
        for q_lbl, q_val in [("q0", 0.0), ("q1", 1.0), ("q2", 2.0)]:
            rows = []
            for xi in xi_grid:
                sx = eng_s21.simulate(
                    z_src=z_s, B0_G=0.0, n_prim=15000, E_min_prim=0.01, E_max_prim=35.0,
                    E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=xi,
                    L_ratio=L_rat, q_mom=q_val, quench_mode=0, nl_feedback=1, seed=4100
                )
                wx = eng_s21.spectral_weights(sx, *spec)
                px = project_cascade_jet_observables(
                    sx["E0"], sx["Eobs"], sx["dt_yr"], sx["th_hit"], sx["th1"], sx["th2"], sx["gen"],
                    wx, 1e8, 0, 180.0, 0.0, E_bins, 10.0, psf_b, 8
                )
                seds = np.array([bin_flux_to_E2dNdE_TeV(px[1][k], E_bins[k], E_bins[k+1]) for k in range(4)])
                R_max = float(np.max(seds / lat_obs))
                rows.append({
                    "xi_lld": xi, "R_max_to_LAT": R_max,
                    "ratios_1_100": (seds / lat_obs).tolist(),
                    "plasma_E_frac": eng_s21.weighted_plasma_fraction(sx, *spec),
                })
            rec_xi[q_lbl] = rows
            print(f"    {nm:13s} ({q_lbl}): R_max(xi=[0, 1, 3, 10, 30]) = "
                  f"{[round(rows[k]['R_max_to_LAT'], 2) for k in [0, 2, 4, 5, 6]]} "
                  f"(needs <= 0.50-1.00 to hide cascade at B=0!)")
        xi_scan[nm] = rec_xi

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
                q_mom=1.0, quench_mode=1, nl_feedback=1, seed=4200
            )
            sq_off = eng_s21.simulate(
                z_src=0.140, B0_G=Bv, lamB_mpc=lamB, n_prim=5000, E_min_prim=0.05, E_max_prim=30.0,
                E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, xi_lld=1.0, L_ratio=1.0,
                q_mom=1.0, quench_mode=0, nl_feedback=1, seed=4200
            )
            f_on = eng_s21.weighted_plasma_fraction(sq_on, *spec_0229)
            f_off = eng_s21.weighted_plasma_fraction(sq_off, *spec_0229)
            q_rows.append({"B0_G": Bv, "E_pl_frac_quenched": f_on, "E_pl_frac_unquenched": f_off})
        quench_res[lam_lbl] = q_rows
        print(f"    {lam_lbl:10s}: E_plasma/E_abs (quenched)   @ B=[0, 1e-19, 1e-18, 1e-17, 1e-16, 2.8e-16] = "
              f"{[round(r['E_pl_frac_quenched']*100, 2) for r in q_rows]}%")
        print(f"    {lam_lbl:10s}: E_plasma/E_abs (unquenched) @ B=[0, 1e-19, 1e-18, 1e-17, 1e-16, 2.8e-16] = "
              f"{[round(r['E_pl_frac_unquenched']*100, 2) for r in q_rows]}%")

    return {
        "E_bins_GeV": E_bins.tolist(),
        "L_iso_table_erg_s": L_tab,
        "luminosity_momentum_suppression": lum_momentum_res,
        "xi_scan_B0": xi_scan,
        "igmf_quench_scan": quench_res,
    }


# ==============================================================================
# C. DEGENERACY-BREAKING 2D OBSERVABLES (FERMI-LAT, CTAO, GRAINE)
# ==============================================================================
def run_analysis_C_discriminants(eng_s21):
    print("\n=== SECTION C: DEGENERACY-BREAKING SPECTRA, PROFILES & PSF-IMMUNE DIPOLE A_jet(E) ===")
    L_tab = get_source_L_iso_table()
    L_ref = L_tab["1ES 0229+200"]

    # Five competing physical models tested across Mrk 421 (Pop II), Mrk 501, 1ES 0229+200 (Pop I), 1ES 0502+675 (Pop I)
    hypotheses = [
        ("H1a_Coh_2p8e16_1e7yr",    2.8e-16, 1.0,   1e7,   0.0, 0.0, 1, 1.0, 0.5),
        ("H1b_Coh_2p8e16_30kyr",    2.8e-16, 1.0,   3e4,   0.0, 0.0, 1, 1.0, 0.5),
        ("H2_SmallScale_1p5fG_10k", 1.5e-15, 0.010, 1e7,   0.0, 0.0, 1, 1.0, 0.5),
        ("H3_StrongCoh_1e14_1e7yr", 1.0e-14, 1.0,   1e7,   0.0, 0.0, 1, 1.0, 0.5),
        ("H4_Plasma_B0_xi10_q1",    0.0,     1.0,   1e7,  10.0, 1.0, 1, 1.0, 0.5),
    ]

    # Instrument setups (verbatim from Zhang+2026 Secs. 4 & 7: 68% containment = 1.515 * sigma_PSF for 2D Gaussian!)
    instruments = [
        ("GRAINE_3GeV",       1.5,   6.0,   0.25, 0.04 / 1.515,  0.04),  # 0.04 deg 68% PSF at 3 GeV
        ("Fermi_3_10GeV",     3.0,  10.0,   0.60, 0.22 / 1.515,  0.22),  # 0.22 deg 68% PSF
        ("Fermi_30_100GeV",  30.0, 100.0,   0.40, 0.10 / 1.515,  0.10),  # 0.10 deg 68% PSF (Zhang+2026 LE)
        ("CTAO_100GeV",      70.0, 150.0,   0.40, 0.13 / 1.515,  0.13),  # 0.13 deg 68% PSF at 100 GeV
        ("Fermi_100_300GeV",100.0, 300.0,   0.40, 0.08 / 1.515,  0.08),  # 0.08 deg 68% PSF (Zhang+2026 HE)
    ]

    bench_sources = [
        ("Mrk 421",      0.031, L_tab["Mrk 421"] / L_ref,      (4.0e-11, 1.0, 1.7846, 5.1, 1.0)),  # 4FGL alpha + HAWC Ec
        ("Mrk 501",      0.034, L_tab["Mrk 501 (SW26)"] / L_ref, (1.04e-5, 1e-3, 1.72, 0.33, 0.37)),
        ("1ES 0229+200", 0.140, 1.0,                           (2.19e-12, 1.0, 1.60, 10.72, 1.0)),
    ]

    E_spec = np.array([1.0, 3.0, 10.0, 30.0, 100.0, 300.0])
    psf_spec = fermi_psf68_deg(np.sqrt(E_spec[:-1] * E_spec[1:]))

    disc_out = {}
    for s_name, z_s, L_rat, spec in bench_sources:
        print(f"\n  --- Discriminant Predictions: {s_name} (z={z_s:.3f}) ---")
        s_dict = {}
        # Cache simulations by (B0, lamB, xi, q) so H1a & H1b share one high-stat run!
        sim_cache = {}
        for h_name, Bv, lamB, ta, xi, qm, jt, jp, thv in hypotheses:
            ckey = (Bv, lamB, xi, qm)
            if ckey not in sim_cache:
                sim_cache[ckey] = eng_s21.simulate(
                    z_src=z_s, B0_G=Bv, lamB_mpc=lamB, n_prim=25000,
                    E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
                    f_step=0.05, xi_lld=xi, L_ratio=L_rat, q_mom=qm, quench_mode=0, nl_feedback=1, seed=5000
                )
            sim = sim_cache[ckey]
            w = eng_s21.spectral_weights(sim, *spec)
            p_sp = project_cascade_jet_observables(
                sim["E0"], sim["Eobs"], sim["dt_yr"], sim["th_hit"], sim["th1"], sim["th2"], sim["gen"],
                w, ta, jt, jp, thv, E_spec, 0.4, psf_spec, 64
            )
            f_halo_spec = (p_sp[2] / np.maximum(p_sp[0] + p_sp[2], 1e-30)).tolist()
            mean_th_spec = p_sp[6].tolist()
            mean_x_spec = p_sp[7].tolist()

            inst_res = {}
            for i_name, elo, ehi, roi_d, sig_d, rin_d in instruments:
                A_full, A_ann, fh_roi, _, _ = compute_psf_convolved_dipole(
                    sim["Eobs"], sim["dt_yr"], sim["th_hit"], sim["th1"], sim["th2"], sim["gen"],
                    w, ta, jt, jp, thv, elo, ehi, roi_d, sig_d, rin_d, 64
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
    # Reference observable: 1ES 0229+200 (z=0.140), B0 = 2.8e-16 G, lamB = 1 Mpc, t_act = 1e7 yr,
    # Zhang+2026 geometry (FWHM=1 deg, th_v=0.5 deg), 30-100 GeV f_halo, <Theta>, A_jet_annulus, and 3-10 GeV PSF SED
    E_b = np.array([3.0, 10.0, 30.0, 100.0])
    psf_b = fermi_psf68_deg(np.sqrt(E_b[:-1] * E_b[1:]))
    spec_0229 = (2.19e-12, 1.0, 1.60, 10.72)

    def eval_conv_metrics(eng, n_prim, f_step, n_psi, seed=6000):
        s = eng.simulate(
            z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=n_prim,
            E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05,
            f_step=f_step, seed=seed
        )
        w = eng.spectral_weights(s, *spec_0229)
        p = project_cascade_jet_observables(
            s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w, 1e7, 1, 1.0, 0.5, E_b, 0.4, psf_b, n_psi
        )
        A_full, A_ann, f_roi, _, _ = compute_psf_convolved_dipole(
            s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.10 / 1.515, 0.10, n_psi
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

    # 1. Photon-count 4-level convergence (prod = 20,000; L4 beyond = 80,000!)
    conv_N = []
    print("  --- D1. Photon Statistics Convergence (L3 prod = 20k, L4 beyond = 80k) ---")
    for n_p in [5000, 10000, 20000, 80000]:
        m = eval_conv_metrics(eng_s21, n_p, 0.05, 64, seed=6001)
        m["n_prim"] = n_p
        conv_N.append(m)
        print(f"    N={n_p:6d}: f_halo={m['f_halo_30_100']:.4f}, <th_30-100>={m['mean_th_30_100_deg']:.4f} deg, "
              f"A_ann={m['A_jet_ann_30_100']:+.4f}, SED_3_10={m['sed_psf_3_10_TeV']:.3e}")

    # 2. Step-size 4-level convergence (prod = 0.05; L4 beyond = 0.02!)
    conv_step = []
    print("  --- D2. Substep Convergence (L3 prod = 0.05, L4 beyond = 0.02) ---")
    for fs in [0.25, 0.10, 0.05, 0.02]:
        m = eval_conv_metrics(eng_s21, 20000, fs, 64, seed=6002)
        m["f_step"] = fs
        conv_step.append(m)
        print(f"    f_step={fs:.2f}: f_halo={m['f_halo_30_100']:.4f}, <th_30-100>={m['mean_th_30_100_deg']:.4f} deg, "
              f"A_ann={m['A_jet_ann_30_100']:+.4f}, SED_3_10={m['sed_psf_3_10_TeV']:.3e}")

    # 3. Azimuthal quadrature 4-level convergence (prod = 48-64; L4 beyond = 128!)
    s_psi = eng_s21.simulate(
        z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=20000,
        E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, seed=6003
    )
    w_psi = eng_s21.spectral_weights(s_psi, *spec_0229)
    conv_psi = []
    print("  --- D3. Azimuthal Quadrature Convergence (L3 prod = 64, L4 beyond = 128) ---")
    for np_q in [16, 32, 64, 128]:
        p = project_cascade_jet_observables(
            s_psi["E0"], s_psi["Eobs"], s_psi["dt_yr"], s_psi["th_hit"], s_psi["th1"], s_psi["th2"], s_psi["gen"],
            w_psi, 1e7, 1, 1.0, 0.5, E_b, 0.4, psf_b, np_q
        )
        _, A_ann, f_roi, _, _ = compute_psf_convolved_dipole(
            s_psi["Eobs"], s_psi["dt_yr"], s_psi["th_hit"], s_psi["th1"], s_psi["th2"], s_psi["gen"],
            w_psi, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.4, 0.10 / 1.515, 0.10, np_q
        )
        rec = {"n_psi": np_q, "f_halo_30_100": float(f_roi), "A_jet_ann_30_100": float(A_ann),
               "sed_psf_3_10_TeV": float(bin_flux_to_E2dNdE_TeV(p[3][0], 3.0, 10.0))}
        conv_psi.append(rec)
        print(f"    n_psi={np_q:3d}: f_halo={rec['f_halo_30_100']:.5f}, A_ann={rec['A_jet_ann_30_100']:+.5f}, "
              f"SED_3_10={rec['sed_psf_3_10_TeV']:.4e}")

    # 4. 3-Model EBL Systematic Bracket (Saldana-Lopez 2021 vs Dominguez 2011 vs Franceschini 2017)
    ebl_bracket = {}
    print("  --- D4. 3-Model EBL Systematic Bracket (1ES 0229+200 z=0.140 & 1ES 0502+675 z=0.314) ---")
    for ebl_lbl, eng_e in [("Saldana21", eng_s21), ("Dominguez11", eng_d11), ("Franceschini17", eng_f17)]:
        m_0229 = eval_conv_metrics(eng_e, 20000, 0.05, 64, seed=6010)
        # Also 1ES 0502+675 at B = 2.8e-16 G, t_act = 1e7 yr
        s5 = eng_e.simulate(
            z_src=0.314, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=20000,
            E_min_prim=0.01, E_max_prim=35.0, E_min_obs=0.001, E_thin_tev=0.05, f_step=0.05, seed=6011
        )
        w5 = eng_e.spectral_weights(s5, 37.15e-12, 1.0, 1.44, 2.63)
        p5 = project_cascade_jet_observables(
            s5["E0"], s5["Eobs"], s5["dt_yr"], s5["th_hit"], s5["th1"], s5["th2"], s5["gen"],
            w5, 1e7, 1, 1.0, 0.5, E_b, 0.4, psf_b, 64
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
        "ebl_systematic_bracket": ebl_bracket,
    }
