"""
benchmarks.py
Mechanistically calibrated quantitative validation (without fitting fracture-mode transitions)
of the coupled Discrete-Pileup + 2D Drift-Diffusion + Three-Mode Competition Model using
ONE unified Ni GB cohesive law (sigma_c0_GB = 15.5 GPa, chi_HEDE = 0.50) and ONE unified
HESIV vacancy-coalescence law across:
  1. Alloy 725 4-level H dataset (PMC466962 Liu, Jiang & Demkowicz 2024;
     PMC6107512 Hanson et al. 2018; PMC7524752 Zhang et al. 2020)
     + Lu & Wang (D < 5 um) micropillar zero-crack cutoff.
  2. Pure Ni 4-14.5 wppm H dataset (arXiv:2512.02979 Quan et al. 2025).
  3. Conditional transgranular Alloy 718 vs Intergranular Alloy 725 contrast
     (PMC466962, PMC11117190 Sec. 2.3.3.2, Zhang et al. Acta Mater. 2016; noting that
     Alloy 945X in PMC7524752 reports twin-boundary-related rather than intragranular cracking).

Directly consumes the PDE-computed normalized drift-enrichment progress f_eq from
h_transport_2d.py (no decoupled hardcoded constants!).
"""
import numpy as np
from dataclasses import replace
from scipy.stats import binom, qmc, spearmanr
from competition_model import (
    R_GAS,
    get_alloy725_params,
    get_pure_ni_params,
    get_alloy718_params,
    solve_oriani_lattice_H,
    h_elastic_shielding_factor,
    gb_coverage_mclean,
    gb_cohesive_strength,
    flow_stress,
    critical_tg_slip_strain,
    simulate_strain_race,
)


def sample_3d_plane_orientations(rng, N):
    """
    Sample N isotropic 3D grain-boundary planes with unit normal n = (sin a cos b, sin a sin b, cos a),
    tensile axis z, SEM observation surface xz (normal y).
    Returns:
      sin_phi_3d : cos(a) ~ Uniform(0, 1), normal traction sigma_nn = sigma_app * sin_phi_3d^2.
      phi_2d_deg : Exact SEM/EBSD surface-trace inclination relative to tensile axis z (deg),
                   tan(phi_2d) = cos(a) / |sin(a) * cos(b)| (90 deg = perpendicular to tension).
    """
    cos_a = rng.uniform(0.0, 1.0, N)
    sin_a = np.sqrt(np.maximum(0.0, 1.0 - cos_a * cos_a))
    beta = rng.uniform(0.0, 2.0 * np.pi, N)
    phi_2d_deg = np.degrees(np.arctan2(cos_a, np.abs(sin_a * np.cos(beta)) + 1e-15))
    return cos_a, phi_2d_deg


def sample_3d_slip_plane_schmid_and_trace(rng, N, m_min=0.32):
    """
    Geometrically consistent sampling of active 3D slip planes (normal n, in-plane slip
    direction s perpendicular to n) conditioned on Schmid factor m = |n_z * s_z| >= m_min,
    returning BOTH the exact Schmid factor m AND the exact 2D SEM surface trace inclination
    angle phi_slip_2d_deg of the active slip plane on the xz observation plane!
    Eliminates any ad-hoc Normal distribution for slip-crack angles.
    """
    m_out = np.empty(N)
    phi_out = np.empty(N)
    filled = 0
    while filled < N:
        batch = max(4096, 3 * (N - filled))
        # Uniform unit normal n on hemisphere n_z >= 0
        nz = rng.uniform(0.0, 1.0, batch)
        sin_a = np.sqrt(np.maximum(0.0, 1.0 - nz * nz))
        beta = rng.uniform(0.0, 2.0 * np.pi, batch)
        nx = sin_a * np.cos(beta)
        # Random slip direction s in the plane perpendicular to n:
        # s_z = sin(a) * cos(gamma) where gamma ~ Uniform(0, 2*pi)
        gamma = rng.uniform(0.0, 2.0 * np.pi, batch)
        sz = sin_a * np.cos(gamma)
        m = np.abs(nz * sz)
        keep = m >= m_min
        n_keep = int(np.sum(keep))
        if n_keep > 0:
            take = min(n_keep, N - filled)
            idx = np.where(keep)[0][:take]
            m_out[filled:filled + take] = m[idx]
            # Exact SEM trace on xz plane: tan(phi_2d) = |n_z / n_x|
            phi_out[filled:filled + take] = np.degrees(np.arctan2(nz[idx], np.abs(nx[idx]) + 1e-15))
            filled += take
    return m_out, phi_out


def run_alloy725_mc_ensemble(
    c_tot_appm,
    N_MC=40000,
    seed=42,
    mat=None,
    L_cap=None,
    f_eq=0.441,
    eps_cap_fail=0.14,
    f_crack_fail=0.08,
    n_eps=240,
    shielding_override=None,
    f_slip_obs=0.30,
    a_flaw_med=2.5e-6,
    triaxiality=1.0 / 3.0,
    L_med=40e-6,
    L_max=125e-6,
):
    """
    Vectorized polycrystalline Monte Carlo ensemble for Alloy 725 at total near-surface
    H concentration c_tot_appm, consuming the PDE-computed normalized enrichment f_eq directly.
    """
    if mat is None:
        mat = get_alloy725_params()
    rng = np.random.default_rng(seed)

    c_tot = c_tot_appm * 1e-6
    c_L = float(solve_oriani_lattice_H(c_tot, mat.N_T_precip, mat.E_b_precip_kJ))
    if shielding_override is None:
        eta_sh = float(h_elastic_shielding_factor(c_L, mat))
    else:
        eta_sh = float(shielding_override)
    mu_eff = mat.mu * (1.0 - eta_sh)

    # 1. Slipping GB population (PMC466962 Table 2)
    has_H_pdz = c_L > 2e-6
    is_slip_site = rng.random(N_MC) < f_slip_obs
    is_ctb_pdz = is_slip_site & (rng.random(N_MC) < 0.70) & has_H_pdz

    # Obstacle potency along slipping GBs (PMC466962: 38-50% thin twin lamellae <4 um)
    u_obs = rng.random(N_MC)
    tau_trans = np.where(
        u_obs < 0.44,
        mat.tau_trans_twin * rng.uniform(0.85, 1.15, N_MC),
        np.where(
            u_obs < 0.80,
            mat.tau_trans_HAGB * rng.uniform(0.80, 1.15, N_MC),
            2.2e9 * rng.uniform(0.7, 1.2, N_MC),
        ),
    )
    obs_was_twin = (u_obs < 0.44)
    obs_unobstructed = (u_obs >= 0.80)

    L_band = np.clip(np.exp(np.log(L_med) + 0.35 * rng.standard_normal(N_MC)), 8e-6, L_max)
    if L_cap is not None:
        L_band = np.minimum(L_band, L_cap)

    # Exact 3D isotropic GB orientations (for no-slip GB/flaw sites)
    sin_phi, phi_gb_2d_deg = sample_3d_plane_orientations(rng, N_MC)
    sin2_phi = sin_phi * sin_phi

    # Geometrically consistent 3D slip-plane Schmid factor & exact 2D SEM surface trace angle!
    m_schmid, phi_slip_2d_deg = sample_3d_slip_plane_schmid_and_trace(rng, N_MC, m_min=0.32)
    tau_f = np.where(is_ctb_pdz, mat.tau_f_pdz, mat.tau_f_int)

    # Unified clean GB cohesion (15.5 GPa +- 10%) and segregation energy (0.210 +- 0.020 eV)
    sigma_c0 = mat.sigma_c0_GB * np.clip(1.0 + 0.10 * rng.standard_normal(N_MC), 0.78, 1.25)
    E_seg = np.clip(mat.E_b_GB_eV + 0.020 * rng.standard_normal(N_MC), 0.14, 0.28)

    # Preexisting microflaw/inclusion/triple-junction distribution (default median 2.5 um, tail up to 9 um)
    a_flaw = np.clip(np.exp(np.log(a_flaw_med) + 0.48 * rng.standard_normal(N_MC)), 0.4e-6, 9.0e-6)
    if L_cap is not None:
        a_flaw = np.minimum(a_flaw, 0.04 * L_cap)
    K_t_flaw = 1.0 + 2.0 * np.sqrt(a_flaw / mat.rho_flaw_eff)

    eps_grid = np.linspace(1e-4, eps_cap_fail, n_eps)
    sig_grid, eps_p_grid = flow_stress(eps_grid, mat)

    eps_IGS = np.full(N_MC, np.inf)
    eps_TGS = np.full(N_MC, np.inf)
    eps_NS = np.full(N_MC, np.inf)
    dt_at_IGS = np.full(N_MC, np.nan)

    for k in range(n_eps):
        sig = sig_grid[k]
        ep = eps_p_grid[k]
        eps_k = eps_grid[k]

        # Mode IG-NoSlip (uses exact PDE f_eq directly, no undocumented multiplier!)
        need_ns = np.isinf(eps_NS)
        if np.any(need_ns):
            s_loc = K_t_flaw[need_ns] * sig * sin2_phi[need_ns]
            sh_flaw = np.minimum(2.5e9, 1.8 * sig * sin_phi[need_ns])
            th_flaw = gb_coverage_mclean(
                c_L, E_seg[need_ns], sigma_h=sh_flaw, V_H=mat.V_H, f_eq=f_eq
            )
            sc_flaw = gb_cohesive_strength(th_flaw, sigma_c0[need_ns], mat.chi_HEDE)
            hit = s_loc >= sc_flaw
            if np.any(hit):
                eps_NS[np.where(need_ns)[0][hit]] = eps_k

        # Mode IG-Slip & TG-Slip
        if ep > 0.0:
            need_s = is_slip_site & (np.isinf(eps_IGS) | np.isinf(eps_TGS))
            if np.any(need_s):
                idx_s = np.where(need_s)[0]
                tau_app = m_schmid[idx_s] * sig
                tau_eff = np.maximum(0.0, tau_app - tau_f[idx_s])
                dt_eq = np.pi * (1.0 - mat.nu) * tau_eff * L_band[idx_s] / mu_eff
                dt_kin = mat.slip_conc_factor * L_band[idx_s] * ep
                dt_now = np.minimum(dt_eq, dt_kin)

                sub_ig = np.isinf(eps_IGS[idx_s])
                if np.any(sub_ig):
                    ii = idx_s[sub_ig]
                    te = tau_eff[sub_ig]
                    dt_i = dt_now[sub_ig]
                    scale_h = np.sqrt(np.maximum(0.0, mu_eff * te * dt_i / (np.pi * (1.0 - mat.nu) * mat.h_SB)))
                    s1_p = np.minimum(mat.C_s1_band * scale_h, mat.C_s1_band * tau_trans[ii])
                    sh_p = np.minimum(5.0e9, mat.C_sh_band * scale_h)
                    th_tip = gb_coverage_mclean(
                        c_L, E_seg[ii], sigma_h=sh_p + sig / 3.0, V_H=mat.V_H, f_eq=f_eq
                    )
                    sc_tip = gb_cohesive_strength(th_tip, sigma_c0[ii], mat.chi_HEDE)
                    hit_ig = (s1_p + sig * sin2_phi[ii]) >= sc_tip
                    if np.any(hit_ig):
                        win_ii = ii[hit_ig]
                        eps_IGS[win_ii] = eps_k
                        dt_at_IGS[win_ii] = dt_i[hit_ig]

                sub_tg = np.isinf(eps_TGS[idx_s])
                if np.any(sub_tg):
                    ii = idx_s[sub_tg]
                    gp_crit, _, _ = critical_tg_slip_strain(
                        c_L, np.maximum(tau_f[ii], tau_app[sub_tg]), mat, triaxiality=triaxiality
                    )
                    gp_now = dt_now[sub_tg] / mat.h_SB
                    hit_tg = gp_now >= gp_crit
                    if np.any(hit_tg):
                        eps_TGS[ii[hit_tg]] = eps_k

    eps_min = np.minimum(np.minimum(eps_IGS, eps_TGS), eps_NS)
    cum_cracked = np.array([np.mean(eps_min <= e) for e in eps_grid])
    hits_term = np.where(cum_cracked >= f_crack_fail)[0]
    eps_end = float(eps_grid[hits_term[0]]) if len(hits_term) > 0 else float(eps_cap_fail)

    cracked = eps_min <= eps_end
    n_cracked = int(np.sum(cracked))

    win_IGS = cracked & (eps_IGS <= eps_TGS) & (eps_IGS <= eps_NS)
    win_TGS = cracked & (eps_TGS < eps_IGS) & (eps_TGS <= eps_NS)
    win_NS = cracked & (eps_NS < eps_IGS) & (eps_NS < eps_TGS)

    # Exact 3D->2D projected trace angles: GB plane for NoSlip, active slip plane for Slip modes
    crack_angle = np.where(win_NS, phi_gb_2d_deg, phi_slip_2d_deg)

    if n_cracked > 0:
        frac_IGS = float(np.sum(win_IGS) / n_cracked)
        frac_TGS = float(np.sum(win_TGS) / n_cracked)
        frac_NS = float(np.sum(win_NS) / n_cracked)
        frac_angle_gt60 = float(np.mean(crack_angle[cracked] > 60.0))
        mean_eps_init = float(np.mean(eps_min[cracked]))
    else:
        frac_IGS = frac_TGS = frac_NS = frac_angle_gt60 = 0.0
        mean_eps_init = np.nan

    if np.sum(win_IGS) > 0:
        mean_dt_IGS = float(np.nanmean(dt_at_IGS[win_IGS]) * 1e6)
        p25_dt_IGS = float(np.nanpercentile(dt_at_IGS[win_IGS], 25) * 1e6)
        p75_dt_IGS = float(np.nanpercentile(dt_at_IGS[win_IGS], 75) * 1e6)
        frac_IGS_at_twin = float(np.mean(obs_was_twin[win_IGS]))
        frac_IGS_unobstructed = float(np.mean(obs_unobstructed[win_IGS]))
    else:
        mean_dt_IGS = p25_dt_IGS = p75_dt_IGS = frac_IGS_at_twin = frac_IGS_unobstructed = 0.0

    n_obs = 10
    k_exp = int(round(n_obs * frac_IGS))
    p_val_equiv = float(1.0 - binom.cdf(k_exp - 1, n_obs, f_slip_obs)) if k_exp > 0 else 1.0

    return {
        "c_tot_appm": float(c_tot_appm),
        "c_L_appm": float(c_L * 1e6),
        "eta_sh": eta_sh,
        "f_eq_used": float(f_eq),
        "N_MC": int(N_MC),
        "eps_end": eps_end,
        "crack_prob_per_site": float(n_cracked / N_MC),
        "frac_IG_slip": frac_IGS,
        "frac_TG_slip": frac_TGS,
        "frac_IG_noslip": frac_NS,
        "frac_angle_gt60": frac_angle_gt60,
        "mean_eps_init": mean_eps_init,
        "mean_dt_IGS_um": mean_dt_IGS,
        "iqr_dt_IGS_um": [p25_dt_IGS, p75_dt_IGS],
        "frac_IGS_at_twin_lamella": frac_IGS_at_twin,
        "frac_IGS_unobstructed": frac_IGS_unobstructed,
        "equiv_binomial_P_n10": p_val_equiv,
    }


def run_pure_ni_mc_ensemble(
    c_wppm,
    N_MC=40000,
    seed=123,
    mat=None,
    f_eq=0.77,
    eps_max=0.60,
    n_eps=220,
):
    """
    Vectorized polycrystalline Monte Carlo ensemble for 99.9 wt% Pure Ni
    (arXiv:2512.02979 Quan et al. 2025: 4-14.5 wppm H, d_g = 101 um).
    Uses the EXACT UNIFIED clean cohesive strength mat.sigma_c0_GB = 15.5 +- 1.5 GPa
    across ALL non-coherent GBs (Sigma-3 ITB, Sigma-5/7/9, Sigma-23/29, and General HAGBs)
    — NO circular per-Sigma cohesion fitting! Only DFT-verified Sigma-3 coherent TBs use
    sigma_c0_S3 = 21.6 GPa and E_seg = 0.020 eV (arXiv:2512.02979 Fig. 12b).
    """
    if mat is None:
        mat = get_pure_ni_params()
    rng = np.random.default_rng(seed)

    c_L = max(0.0, c_wppm) * 58.23e-6
    eta_sh = float(h_elastic_shielding_factor(c_L, mat))
    mu_eff = mat.mu * (1.0 - eta_sh)

    # H-induced slip planarization in high-SFE pure Ni (PMC11117190 Sec. 2.3.2.4)
    K_pl = np.exp(20000.0 / (R_GAS * 300.0))
    f_planar = (K_pl * c_L) / (1.0 + K_pl * c_L)
    h_SB_eff = 200e-9 - (200e-9 - mat.h_SB) * f_planar

    # Baseline GB distribution from Quan et al. Sec. 3.3 (46% S3 [92% CTB / 8% ITB], 3% S-low, 51% General)
    u_gb = rng.random(N_MC)
    # 0 = S3 CTB, 1 = S3 ITB, 2 = S-low (5/7/9), 3 = S-low (23/29), 4 = General
    gb_type = np.where(
        u_gb < 0.423, 0,
        np.where(u_gb < 0.460, 1,
                 np.where(u_gb < 0.476, 2,
                          np.where(u_gb < 0.490, 3, 4)))
    )

    E_seg = np.empty(N_MC)
    sigma_c0 = np.empty(N_MC)
    # Unified 15.5 +- 1.5 GPa clean cohesion for ALL non-CTB boundaries!
    # E_seg values directly from Quan et al. Fig. 12b (Sigma3: 0.02 eV, Sigma5-9: 0.23 eV, General/higher-Sigma: 0.215 eV)
    for t_id, (e_mu, e_sd, e_lo, e_hi, s_mu, s_sd, s_lo, s_hi) in {
        0: (0.020, 0.010, 0.005, 0.045, mat.sigma_c0_S3, 1.4e9, 18.0e9, 25.0e9),
        1: (0.105, 0.020, 0.060, 0.150, mat.sigma_c0_GB, 1.5e9, 11.5e9, 19.5e9),
        2: (0.230, 0.020, 0.170, 0.270, mat.sigma_c0_GB, 1.5e9, 11.5e9, 19.5e9),
        3: (0.220, 0.020, 0.170, 0.270, mat.sigma_c0_GB, 1.5e9, 11.5e9, 19.5e9),
        4: (0.215, 0.025, 0.150, 0.275, mat.sigma_c0_GB, 1.5e9, 11.5e9, 19.5e9),
    }.items():
        m = gb_type == t_id
        cnt = int(np.sum(m))
        E_seg[m] = np.clip(e_mu + e_sd * rng.standard_normal(cnt), e_lo, e_hi)
        sigma_c0[m] = np.clip(s_mu + s_sd * rng.standard_normal(cnt), s_lo, s_hi)

    L_band = np.clip(np.exp(np.log(95e-6) + 0.30 * rng.standard_normal(N_MC)), 25e-6, 220e-6)
    sin_phi, phi_2d_deg = sample_3d_plane_orientations(rng, N_MC)
    sin2_phi = sin_phi * sin_phi
    m_schmid, _ = sample_3d_slip_plane_schmid_and_trace(rng, N_MC, m_min=0.32)

    f_geom_orient = 0.18 + 1.05 * sin2_phi

    eps_grid = np.linspace(0.005, eps_max, n_eps)
    sig_grid, eps_p_grid = flow_stress(eps_grid, mat)

    eps_IG = np.full(N_MC, np.inf)
    for k in range(n_eps):
        sig = sig_grid[k]
        ep = eps_p_grid[k]
        eps_k = eps_grid[k]
        sig_loc_base = sig * (1.0 + 0.55 * ep)
        need = np.isinf(eps_IG)
        if not np.any(need):
            break
        ii = np.where(need)[0]
        tau_eff = np.maximum(0.0, m_schmid[ii] * sig_loc_base - mat.tau_f_int)
        dt_eq = np.pi * (1.0 - mat.nu) * tau_eff * L_band[ii] / mu_eff
        dt_kin = mat.slip_conc_factor * L_band[ii] * ep
        dt_now = np.minimum(dt_eq, dt_kin)

        scale_h = np.sqrt(np.maximum(0.0, mu_eff * tau_eff * dt_now / (np.pi * (1.0 - mat.nu) * h_SB_eff)))
        s_open = mat.C_s1_band * scale_h * f_geom_orient[ii] + sig_loc_base * sin2_phi[ii]
        sh_p = np.minimum(3.2 * sig_loc_base, mat.C_sh_band * scale_h * f_geom_orient[ii] + sig_loc_base / 3.0)

        th_gb = gb_coverage_mclean(c_L, E_seg[ii], sigma_h=sh_p, V_H=mat.V_H, f_eq=f_eq)
        sc_gb = gb_cohesive_strength(th_gb, sigma_c0[ii], mat.chi_HEDE)
        hit = s_open >= sc_gb
        if np.any(hit):
            eps_IG[ii[hit]] = eps_k

    f_ig_curve = np.array([np.mean(eps_IG <= e) for e in eps_grid])
    damage = (eps_grid / 0.60) ** 2 + (f_ig_curve / 0.14)
    hits_f = np.where(damage >= 1.0)[0]
    i_fail = int(hits_f[0]) if len(hits_f) > 0 else n_eps - 1
    eps_fail = float(eps_grid[i_fail])

    cracked_by_fail = eps_IG <= eps_fail
    n_cr = int(np.sum(cracked_by_fail))
    D_ig = float(f_ig_curve[i_fail] / 0.14)
    D_tg = float((eps_fail / 0.60) ** 2)
    A_IG_pred = D_ig / max(1e-12, D_ig + D_tg)

    if n_cr > 0:
        cr_types = gb_type[cracked_by_fail]
        frac_S3 = float(np.mean((cr_types == 0) | (cr_types == 1)))
        frac_Slow = float(np.mean((cr_types == 2) | (cr_types == 3)))
        frac_Slow_579 = float(np.mean(cr_types == 2))
        frac_Slow_2329 = float(np.mean(cr_types == 3))
        frac_Gen = float(np.mean(cr_types == 4))
        frac_angle_gt70 = float(np.mean(phi_2d_deg[cracked_by_fail] >= 70.0))
        mean_angle = float(np.mean(phi_2d_deg[cracked_by_fail]))
    else:
        frac_S3 = frac_Slow = frac_Slow_579 = frac_Slow_2329 = frac_Gen = 0.0
        frac_angle_gt70 = mean_angle = 0.0

    return {
        "c_wppm": float(c_wppm),
        "c_appm": float(c_L * 1e6),
        "f_eq_used": float(f_eq),
        "N_MC": int(N_MC),
        "eps_fail_pred": eps_fail,
        "A_IG_pred": float(A_IG_pred),
        "cracked_GB_fraction": float(n_cr / N_MC),
        "frac_Sigma3": frac_S3,
        "frac_Sigma_low": frac_Slow,
        "frac_Sigma_5_7_9": frac_Slow_579,
        "frac_Sigma_23_29": frac_Slow_2329,
        "frac_General": frac_Gen,
        "frac_angle_ge70_2D": frac_angle_gt70,
        "mean_angle_2D_deg": mean_angle,
    }


def run_alloy718_vs_725_contrast(f_eq_725=0.441):
    """
    Deterministic contrast of Alloy 725 vs delta-free peak-aged Alloy 718 using the EXACT SAME
    unified Ni GB cohesive law (15.5 GPa, chi=0.50) AND unified HESIV vacancy law
    (g_nuc_v0=3.0e-6, f_c_H=0.035), explicitly mapping dependence on the assumed local stress
    triaxiality T and flaw half-size a_flaw (neither T=0.85 nor a_flaw=3.5 um is taken from
    PMC466962 or PMC11117190). Alloy 945X is NOT labeled intragranular here because PMC7524752
    reports twin-boundary-related hydrogen cracking along gamma''-denuded CTB channels.
    """
    a725 = get_alloy725_params()
    a718 = get_alloy718_params()
    cases = []

    # --- Alloy 725 baseline (T = 1/3, a_flaw = 4.5 um) ---
    for label, c_appm in [
        ("Alloy 725 (H-free, 5 appm, T=1/3, a=4.5 um)", 5.0),
        ("Alloy 725 (Low-H, 1451 appm, T=1/3, a=4.5 um)", 1451.0),
        ("Alloy 725 (Med-H, 2824 appm, T=1/3, a=4.5 um)", 2824.0),
        ("Alloy 725 (High-H, 3972 appm, T=1/3, a=4.5 um)", 3972.0),
    ]:
        r = simulate_strain_race(a725, c_appm * 1e-6, 45e-6, triaxiality=1.0 / 3.0, f_eq=f_eq_725, eps_max=0.18)
        cases.append({"case": label, "triaxiality": 1.0 / 3.0, "a_flaw_um": 4.5, **r})

    # Matched-T control on Alloy 725 (showing T=0.85 also flips Alloy 725 Low-H to TG-Slip)
    r_725_hiT = simulate_strain_race(a725, 1451e-6, 45e-6, triaxiality=0.85, f_eq=f_eq_725, a_flaw=4.5e-6, eps_max=0.18)
    cases.append({
        "case": "Alloy 725 control (Low-H, 1451 appm, T=0.85, a=4.5 um)",
        "triaxiality": 0.85, "a_flaw_um": 4.5, **r_725_hiT,
    })

    # --- Alloy 718 baseline at uniaxial T = 1/3 (same T as Alloy 725) ---
    for label, c_appm, a_um in [
        ("Alloy 718 (1500 appm, T=1/3, a=3.5 um)", 1500.0, 3.5),
        ("Alloy 718 (3000 appm, T=1/3, a=3.5 um)", 3000.0, 3.5),
        ("Alloy 718 (1500 appm, T=1/3, a=4.5 um)", 1500.0, 4.5),
        ("Alloy 718 (3000 appm, T=1/3, a=4.5 um)", 3000.0, 4.5),
    ]:
        r = simulate_strain_race(a718, c_appm * 1e-6, 45e-6, triaxiality=1.0 / 3.0, f_eq=f_eq_725, a_flaw=a_um * 1e-6, eps_max=0.18)
        cases.append({"case": label, "triaxiality": 1.0 / 3.0, "a_flaw_um": a_um, **r})

    # --- Alloy 718 triaxiality & flaw-size sweep (T = 0.70, 0.80, 0.85) ---
    for T_val in [0.70, 0.80, 0.85]:
        for c_appm in [1500.0, 3000.0]:
            r = simulate_strain_race(a718, c_appm * 1e-6, 45e-6, triaxiality=T_val, f_eq=f_eq_725, a_flaw=3.5e-6, eps_max=0.18)
            cases.append({
                "case": f"Alloy 718 ({int(c_appm)} appm, T={T_val:.2f}, a=3.5 um)",
                "triaxiality": T_val, "a_flaw_um": 3.5, **r,
            })

    # Alloy 718 at T = 0.85 with Alloy 725's flaw size (a_flaw = 4.5 um)
    for c_appm in [1500.0, 3000.0]:
        r = simulate_strain_race(a718, c_appm * 1e-6, 45e-6, triaxiality=0.85, f_eq=f_eq_725, a_flaw=4.5e-6, eps_max=0.18)
        cases.append({
            "case": f"Alloy 718 ({int(c_appm)} appm, T=0.85, a=4.5 um)",
            "triaxiality": 0.85, "a_flaw_um": 4.5, **r,
        })

    # Alloy 718 + GB delta-phase (weakened GB/delta interface sigma_c0=10.5 GPa, PMC11117190 Fig. 24b)
    r_delta = simulate_strain_race(
        a718, 2500e-6, 45e-6, triaxiality=0.85, f_eq=f_eq_725, a_flaw=3.5e-6, sigma_c0_override=10.5e9, eps_max=0.18
    )
    cases.append({
        "case": "Alloy 718 + GB delta-phase (2500 appm, T=0.85, a=3.5 um)",
        "triaxiality": 0.85, "a_flaw_um": 3.5, **r_delta,
    })

    # Alloy 945X parallel-CTB-channel check (PMC7524752: sigma_y=1178 MPa, h_SB=40 nm,
    # parallel gamma''-denuded CTB channels => uniaxial T=1/3, ~70 wppm ~ 4076 appm H).
    # Predicts boundary/interface initiation (IG-Slip or IG-NoSlip, NEVER TG-Slip, Pi_IG/TG=3.03),
    # consistent with Zhang et al. (Nat. Commun. 2020) twin-boundary-related cracking (~2% elongation).
    for a_um in [2.5, 3.5, 4.5]:
        r_945 = simulate_strain_race(a718, 4076e-6, 45e-6, triaxiality=1.0 / 3.0, f_eq=f_eq_725, a_flaw=a_um * 1e-6, eps_max=0.18)
        cases.append({
            "case": f"Alloy 945X parallel-CTB check (4076 appm ~70 wppm, T=1/3, a={a_um:.1f} um)",
            "triaxiality": 1.0 / 3.0, "a_flaw_um": a_um, **r_945,
        })

    # Sensitivity rows: 10x jog-intersection vacancy boost (g_nuc_v0 = 3e-5) at T=1/3 and T=0.85
    a718_jog = replace(a718, g_nuc_v0=3.0e-5)
    for T_val in [1.0 / 3.0, 0.85]:
        r_jog = simulate_strain_race(a718_jog, 1500e-6, 45e-6, triaxiality=T_val, f_eq=f_eq_725, a_flaw=3.5e-6, eps_max=0.18)
        t_lbl = "1/3" if abs(T_val - 1.0 / 3.0) < 1e-3 else f"{T_val:.2f}"
        cases.append({
            "case": f"Alloy 718 sensitivity (10x jog vacancy, 1500 appm, T={t_lbl}, a=3.5 um)",
            "triaxiality": T_val, "a_flaw_um": 3.5, **r_jog,
        })
    return cases


def compute_alloy718_conditional_thresholds(f_eq_725=0.441):
    """
    Compute exact transition thresholds T_crit (Pi_IG/TG = 1, IG-Slip -> TG-Slip) and
    a_flaw_crit (Pi_slip/HEDE = 1, Slip -> IG-NoSlip) for Alloy 718 (and Alloy 725 control)
    at L = 45 um so all conditional boundaries reported in solution.md are reproducible.
    """
    a718 = get_alloy718_params()
    a725 = get_alloy725_params()
    a718_jog = replace(a718, g_nuc_v0=3.0e-5)

    def find_T_crit(mat, c_appm, a_um):
        Ts = np.linspace(0.33, 1.40, 1071)
        for T_val in Ts:
            r = simulate_strain_race(mat, c_appm * 1e-6, 45e-6, triaxiality=float(T_val), f_eq=f_eq_725, a_flaw=a_um * 1e-6, eps_max=0.18)
            if r["Pi_IG_TG"] < 1.0:
                return float(T_val), r["winner"], float(r["Pi_slip_HEDE"])
        return None, None, None

    def find_a_crit(mat, c_appm, T_val):
        as_um = np.linspace(2.5, 8.0, 551)
        for a_um in as_um:
            r = simulate_strain_race(mat, c_appm * 1e-6, 45e-6, triaxiality=T_val, f_eq=f_eq_725, a_flaw=float(a_um) * 1e-6, eps_max=0.18)
            if r["winner"] == "IG-NoSlip":
                return float(a_um), r["winner"], float(r["Pi_slip_HEDE"])
        return None, None, None

    thresholds = []
    for desc, mat, c_appm, a_um in [
        ("Alloy 718 (1500 appm, unified HESIV, a=3.5 um)", a718, 1500.0, 3.5),
        ("Alloy 718 (3000 appm, unified HESIV, a=3.5 um)", a718, 3000.0, 3.5),
        ("Alloy 718 (1500 appm, 10x jog vacancy, a=3.5 um)", a718_jog, 1500.0, 3.5),
        ("Alloy 718 (3000 appm, 10x jog vacancy, a=3.5 um)", a718_jog, 3000.0, 3.5),
        ("Alloy 725 control (1451 appm, unified HESIV, a=4.5 um)", a725, 1451.0, 4.5),
    ]:
        tc, win_tc, psh_tc = find_T_crit(mat, c_appm, a_um)
        thresholds.append({
            "case": desc,
            "T_crit_IG_to_TG": round(tc, 3) if tc is not None else None,
            "winner_at_T_crit": win_tc,
            "Pi_slip_HEDE_at_T_crit": round(psh_tc, 4) if psh_tc is not None else None,
        })

    flaw_thresholds = []
    for desc, c_appm, T_val in [
        ("Alloy 718 (1500 appm, T=1/3)", 1500.0, 1.0 / 3.0),
        ("Alloy 718 (1500 appm, T=0.85)", 1500.0, 0.85),
        ("Alloy 718 (3000 appm, T=1/3)", 3000.0, 1.0 / 3.0),
        ("Alloy 718 (3000 appm, T=0.85)", 3000.0, 0.85),
    ]:
        ac, win_ac, psh_ac = find_a_crit(a718, c_appm, T_val)
        flaw_thresholds.append({
            "case": desc,
            "a_flaw_crit_um": round(ac, 2) if ac is not None else None,
            "winner_at_or_above_a_crit": win_ac,
            "Pi_slip_HEDE_at_a_crit": round(psh_ac, 4) if psh_ac is not None else None,
        })

    return {
        "triaxiality_thresholds": thresholds,
        "flaw_size_thresholds": flaw_thresholds,
    }


def run_alloy718_945x_polycrystal_mc(f_eq_725=0.4409, N_MC=20000):
    """
    Polycrystal Monte Carlo ensembles (N_MC=20,000) for Alloy 718 (1500 & 3000 appm across
    T in {1/3, 0.60, 0.70, 0.85}), Alloy 945X (~70 wppm / 4076 appm, parallel CTB T=1/3),
    and a matched-T Alloy 725 Low-H control, all sharing Alloy 725's EXACT lognormal flaw
    distribution (a_flaw_med=2.5 um, rho_eff=260 nm) and unified GB + HESIV laws.
    """
    a718 = get_alloy718_params()
    a725 = get_alloy725_params()
    rows = []
    for c_appm in [1500.0, 3000.0]:
        for T_val in [1.0 / 3.0, 0.60, 0.70, 0.85]:
            t_lbl = "1/3" if abs(T_val - 1.0 / 3.0) < 1e-3 else f"{T_val:.2f}"
            r = run_alloy725_mc_ensemble(
                c_appm, N_MC=N_MC, seed=718, mat=a718, f_eq=f_eq_725,
                f_slip_obs=0.35, a_flaw_med=2.5e-6, triaxiality=T_val,
                L_med=35e-6, L_max=100e-6,
            )
            rows.append({
                "case": f"Alloy 718 polycrystal ({int(c_appm)} appm, T={t_lbl})",
                "triaxiality": float(T_val),
                "eps_end": r["eps_end"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
            })

    r945 = run_alloy725_mc_ensemble(
        4076.0, N_MC=N_MC, seed=718, mat=a718, f_eq=f_eq_725,
        f_slip_obs=0.35, a_flaw_med=2.5e-6, triaxiality=1.0 / 3.0,
        L_med=35e-6, L_max=100e-6,
    )
    rows.append({
        "case": "Alloy 945X polycrystal (4076 appm ~70 wppm, T=1/3)",
        "triaxiality": 1.0 / 3.0,
        "eps_end": r945["eps_end"],
        "frac_IG_slip": r945["frac_IG_slip"],
        "frac_TG_slip": r945["frac_TG_slip"],
        "frac_IG_noslip": r945["frac_IG_noslip"],
    })

    for T_val in [1.0 / 3.0, 0.60, 0.70, 0.85]:
        t_lbl = "1/3" if abs(T_val - 1.0 / 3.0) < 1e-3 else f"{T_val:.2f}"
        r725 = run_alloy725_mc_ensemble(
            1451.0, N_MC=N_MC, seed=42, mat=a725, f_eq=f_eq_725,
            f_slip_obs=0.25, a_flaw_med=2.5e-6, triaxiality=T_val,
            L_med=40e-6, L_max=125e-6,
        )
        rows.append({
            "case": f"Alloy 725 control polycrystal (1451 appm, T={t_lbl})",
            "triaxiality": float(T_val),
            "eps_end": r725["eps_end"],
            "frac_IG_slip": r725["frac_IG_slip"],
            "frac_TG_slip": r725["frac_TG_slip"],
            "frac_IG_noslip": r725["frac_IG_noslip"],
        })
    return rows


def run_alloy725_lhs_global_sensitivity(f_eq_uniform=0.4409, f_eq_pdz=0.5654, M_lhs=128, N_MC=5000, seed=2026):
    """
    10-dimensional Latin-Hypercube Sampling (LHS) global sensitivity and standardized
    linear variance decomposition for Alloy 725 Low-H (1451 appm) vs High-H (3972 appm)
    no-slip initiation fraction across all 10 uncertain physical & mesoscale parameters
    varied simultaneously.
    """
    base = get_alloy725_params()
    param_specs = [
        ("rho_eff_nm",     "Flaw root radius rho_eff (200-350 nm)",     200.0,  350.0),
        ("a_flaw_med_um",  "Median flaw size a_flaw,med (2.0-3.0 um)",  2.0,    3.0),
        ("sigma_c0_GPa",   "Clean GB strength sigma_c0 (14-17 GPa)",    14.0,   17.0),
        ("chi_HEDE",       "HEDE slope chi_HEDE (0.45-0.55)",           0.45,   0.55),
        ("N_T_precip_appm","gamma'' trap density N_T (2000-4000 appm)", 2000.0, 4000.0),
        ("E_b_GB_eV",      "GB seg. energy E_b^GB (0.19-0.23 eV)",      0.19,   0.23),
        ("h_SB_nm",        "Slip-band width h_SB (40-80 nm)",           40.0,   80.0),
        ("lambda_SB",      "Shear conc. lambda_SB (0.10-0.18)",         0.10,   0.18),
        ("eta_sh",         "Elastic shielding eta_sh (0.00-0.35)",      0.00,   0.35),
        ("f_eq",           "PDE enrichment f_eq (0.4409-0.5654)",       float(f_eq_uniform), float(f_eq_pdz)),
    ]
    d = len(param_specs)
    sampler = qmc.LatinHypercube(d=d, seed=seed)
    U = sampler.random(n=M_lhs)
    X = np.empty_like(U)
    for j, (_, _, lo, hi) in enumerate(param_specs):
        X[:, j] = lo + (hi - lo) * U[:, j]

    low_ns = np.empty(M_lhs)
    high_ns = np.empty(M_lhs)
    high_phi = np.empty(M_lhs)
    for i in range(M_lhs):
        rho, amed, sc0, chi, nt, ebgb, hsb, lsb, eta, feq_i = X[i]
        m_i = replace(
            base,
            rho_flaw_eff=rho * 1e-9,
            sigma_c0_GB=sc0 * 1e9,
            chi_HEDE=chi,
            N_T_precip=nt * 1e-6,
            E_b_GB_eV=ebgb,
            h_SB=hsb * 1e-9,
            slip_conc_factor=lsb,
        )
        r_lo = run_alloy725_mc_ensemble(
            1451.0, N_MC=N_MC, seed=42 + i, mat=m_i, f_eq=feq_i,
            shielding_override=eta, f_slip_obs=0.25, a_flaw_med=amed * 1e-6,
        )
        r_hi = run_alloy725_mc_ensemble(
            3972.0, N_MC=N_MC, seed=42 + i, mat=m_i, f_eq=feq_i,
            shielding_override=eta, f_slip_obs=0.276, a_flaw_med=amed * 1e-6,
        )
        low_ns[i] = r_lo["frac_IG_noslip"]
        high_ns[i] = r_hi["frac_IG_noslip"]
        high_phi[i] = r_hi["frac_angle_gt60"]

    # Standardized linear regression variance decomposition & Spearman rank correlation
    Xz = (X - X.mean(axis=0)) / X.std(axis=0)
    yz = (high_ns - high_ns.mean()) / high_ns.std()
    beta, _, _, _ = np.linalg.lstsq(Xz, yz, rcond=None)
    r2_linear = float(1.0 - np.sum((yz - Xz @ beta) ** 2) / np.sum(yz ** 2))
    beta2_sum = float(np.sum(beta ** 2))

    decomp = []
    for j, (key, label, lo, hi) in enumerate(param_specs):
        rho_s, _ = spearmanr(X[:, j], high_ns)
        decomp.append({
            "param": key,
            "label": label,
            "bounds": [lo, hi],
            "variance_share_pct": float((beta[j] ** 2) / beta2_sum * 100.0),
            "std_beta": float(beta[j]),
            "spearman_rho": float(rho_s),
        })
    decomp.sort(key=lambda d_item: d_item["variance_share_pct"], reverse=True)

    delta_ns = high_ns - low_ns
    return {
        "M_lhs": int(M_lhs),
        "N_MC_per_draw": int(N_MC),
        "seed": int(seed),
        "linear_R2": r2_linear,
        "low_H_NoSlip_summary": {
            "median": float(np.median(low_ns)),
            "iqr": [float(np.percentile(low_ns, 25)), float(np.percentile(low_ns, 75))],
            "p05_p95": [float(np.percentile(low_ns, 5)), float(np.percentile(low_ns, 95))],
            "min_max": [float(np.min(low_ns)), float(np.max(low_ns))],
        },
        "high_H_NoSlip_summary": {
            "median": float(np.median(high_ns)),
            "iqr": [float(np.percentile(high_ns, 25)), float(np.percentile(high_ns, 75))],
            "p05_p95": [float(np.percentile(high_ns, 5)), float(np.percentile(high_ns, 95))],
            "min_max": [float(np.min(high_ns)), float(np.max(high_ns))],
        },
        "monotonic_rise_count": int(np.sum(high_ns > low_ns)),
        "monotonic_rise_fraction": float(np.mean(high_ns > low_ns)),
        "delta_High_minus_Low_summary": {
            "median": float(np.median(delta_ns)),
            "min_max": [float(np.min(delta_ns)), float(np.max(delta_ns))],
        },
        "variance_decomposition": decomp,
        "flaw_plus_sigma_c0_variance_share_pct": float(
            sum(d_item["variance_share_pct"] for d_item in decomp if d_item["param"] in ("rho_eff_nm", "a_flaw_med_um", "sigma_c0_GPa"))
        ),
        "samples_low_H_NoSlip": [round(float(v), 5) for v in low_ns],
        "samples_high_H_NoSlip": [round(float(v), 5) for v in high_ns],
    }


def run_alloy725_cutoff_sweep(f_eq=0.4409, N_MC=40000, seed=42):
    """
    Quantify how Alloy 725 cumulative mode shares depend on the cracked-boundary cutoff
    f_crack_fail (from earliest 0.5% cracks through Liu et al.'s measured per-H-level FOV
    cracked-GB fractions up to 24% damage), plus fixed-strain termination checks.
    Measured PMC466962 counts (Fig. 4A-E, Table 2):
      - H-free: 0 cracks
      - Low-H:  5 total (5 slip GB, 0 no-slip); n_GB5=100 (5.00%), n_GB=123 (4.07%)
      - Med-H:  9 total (8 slip GB, 1 interior no-slip); n_GB5=102 (7.84% GB / 8.82% tot), n_GB=169 (4.73% / 5.33%)
      - High-H: 9 total (4 slip GB, 5 no-slip [4 GB + 1 interior]); n_GB5=76 (10.53% GB / 11.84% tot), n_GB=111 (7.21% / 8.11%)
    """
    base = get_alloy725_params()
    cutoff_grid = [0.005, 0.01, 0.02, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.24]
    sweep_rows = []
    for fcf in cutoff_grid:
        row = {"f_crack_fail": float(fcf)}
        for key, c_appm, fs in [
            ("Low", 1451.0, 0.25),
            ("Med", 2824.0, 0.392),
            ("High", 3972.0, 0.276),
        ]:
            r = run_alloy725_mc_ensemble(
                c_appm, N_MC=N_MC, seed=seed, mat=base, f_eq=f_eq,
                f_slip_obs=fs, f_crack_fail=fcf,
            )
            row[key] = {
                "actual_crack_prob": r["crack_prob_per_site"],
                "eps_end": r["eps_end"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
                "mean_dt_IGS_um": r["mean_dt_IGS_um"],
                "frac_angle_gt60": r["frac_angle_gt60"],
            }
        sweep_rows.append(row)

    # Exact measured per-H-level FOV cutoffs from PMC466962 Fig. 4A-E & Table 2
    measured_schemes = [
        ("Fixed baseline (8.00 / 8.00 / 8.00%)", (0.08, 0.08, 0.08)),
        ("Measured GB cracks / n_GB5 (5.00 / 7.84 / 10.53%)", (5.0 / 100.0, 8.0 / 102.0, 8.0 / 76.0)),
        ("Measured total cracks / n_GB5 (5.00 / 8.82 / 11.84%)", (5.0 / 100.0, 9.0 / 102.0, 9.0 / 76.0)),
        ("Measured GB cracks / n_GB (4.07 / 4.73 / 7.21%)", (5.0 / 123.0, 8.0 / 169.0, 8.0 / 111.0)),
        ("Measured total cracks / n_GB (4.07 / 5.33 / 8.11%)", (5.0 / 123.0, 9.0 / 169.0, 9.0 / 111.0)),
    ]
    measured_per_level = []
    for scheme_name, (fc_lo, fc_md, fc_hi) in measured_schemes:
        entry = {"scheme": scheme_name, "levels": []}
        for lbl, c_appm, fs, fc in [
            ("Low", 1451.0, 0.25, fc_lo),
            ("Medium", 2824.0, 0.392, fc_md),
            ("High", 3972.0, 0.276, fc_hi),
        ]:
            r = run_alloy725_mc_ensemble(
                c_appm, N_MC=N_MC, seed=seed, mat=base, f_eq=f_eq,
                f_slip_obs=fs, f_crack_fail=fc,
            )
            entry["levels"].append({
                "label": lbl,
                "f_crack_target": round(float(fc), 5),
                "actual_crack_prob": r["crack_prob_per_site"],
                "eps_end": r["eps_end"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
                "mean_dt_IGS_um": r["mean_dt_IGS_um"],
                "frac_angle_gt60": r["frac_angle_gt60"],
            })
        measured_per_level.append(entry)

    # Fixed-strain termination check (no imposed f_crack_fail cap)
    fixed_strain = []
    for eps_fix in [0.06, 0.08, 0.10, 0.14]:
        item = {"eps_fixed": float(eps_fix), "levels": []}
        for lbl, c_appm, fs in [
            ("H-free", 5.0, 0.25),
            ("Low", 1451.0, 0.25),
            ("Medium", 2824.0, 0.392),
            ("High", 3972.0, 0.276),
        ]:
            r = run_alloy725_mc_ensemble(
                c_appm, N_MC=N_MC, seed=seed, mat=base, f_eq=f_eq,
                f_slip_obs=fs, f_crack_fail=1.0, eps_cap_fail=eps_fix,
            )
            item["levels"].append({
                "label": lbl,
                "crack_prob": r["crack_prob_per_site"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
            })
        fixed_strain.append(item)

    return {
        "N_MC": int(N_MC),
        "f_eq_used": float(f_eq),
        "cutoff_sweep": sweep_rows,
        "measured_per_level_cutoffs": measured_per_level,
        "fixed_strain_check": fixed_strain,
    }


def run_alloy725_friction_drop_analysis(f_eq=0.4409, N_MC=40000, seed=42):
    """
    Quantify the effect of the assumed H-induced channel friction stress drop
    (tau_f_pdz: 310 -> 110 MPa) in Alloy 725 (and Alloy 718 cross-check).
    Liu et al. (PMC466962) report no tendency for H to enhance localized slip and treat
    Argon-East cross-slip-hardening suppression in gamma''-denuded CTB channels only as a
    qualitative Discussion hypothesis; this function exposes the exact impact of varying
    or removing the drop (tau_f_pdz = tau_f_int = 310 MPa).
    """
    base = get_alloy725_params()
    sweep_tau = []
    for tau_MPa in [110.0, 160.0, 210.0, 260.0, 310.0]:
        m_var = replace(base, tau_f_pdz=tau_MPa * 1e6)
        row = {"tau_f_pdz_MPa": float(tau_MPa)}
        for key, c_appm, fs in [
            ("Low", 1451.0, 0.25),
            ("Med", 2824.0, 0.392),
            ("High", 3972.0, 0.276),
        ]:
            r = run_alloy725_mc_ensemble(
                c_appm, N_MC=N_MC, seed=seed, mat=m_var, f_eq=f_eq,
                f_slip_obs=fs, f_crack_fail=0.08, eps_cap_fail=0.14,
            )
            row[key] = {
                "crack_prob": r["crack_prob_per_site"],
                "eps_end": r["eps_end"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
                "mean_dt_IGS_um": r["mean_dt_IGS_um"],
                "frac_angle_gt60": r["frac_angle_gt60"],
            }
        sweep_tau.append(row)

    # Removing the drop completely (tau_f_pdz = 310 MPa) at measured n_GB5 cutoffs & extended eps_cap=0.25
    m_nodrop = replace(base, tau_f_pdz=base.tau_f_int)
    nodrop_checks = []
    for eps_cap in [0.14, 0.25]:
        for lbl, c_appm, fs, fc in [
            ("Low (8.0% cutoff)", 1451.0, 0.25, 0.08),
            ("Low (measured 5.0% n_GB5)", 1451.0, 0.25, 5.0 / 100.0),
            ("Med (measured 7.84% n_GB5)", 2824.0, 0.392, 8.0 / 102.0),
            ("High (8.0% cutoff)", 3972.0, 0.276, 0.08),
            ("High (measured 10.53% n_GB5)", 3972.0, 0.276, 8.0 / 76.0),
        ]:
            r = run_alloy725_mc_ensemble(
                c_appm, N_MC=N_MC, seed=seed, mat=m_nodrop, f_eq=f_eq,
                f_slip_obs=fs, f_crack_fail=fc, eps_cap_fail=eps_cap,
            )
            nodrop_checks.append({
                "eps_cap": float(eps_cap),
                "case": lbl,
                "f_crack_target": round(float(fc), 5),
                "crack_prob": r["crack_prob_per_site"],
                "eps_end": r["eps_end"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
                "mean_dt_IGS_um": r["mean_dt_IGS_um"],
                "frac_angle_gt60": r["frac_angle_gt60"],
            })

    # H-free check: why the drop was H-gated (if tau_f_pdz=110 MPa is ON at near-zero H, c_L=2.01 appm)
    r_hf_off = run_alloy725_mc_ensemble(5.0, N_MC=N_MC, seed=seed, mat=base, f_eq=f_eq, f_slip_obs=0.25)
    r_hf_on = run_alloy725_mc_ensemble(
        2.01, N_MC=N_MC, seed=seed, mat=replace(base, N_T_precip=0.0), f_eq=f_eq, f_slip_obs=0.25
    )

    # Alloy 718 cross-check with friction drop removed (tau_f_pdz = tau_f_int = 385 MPa)
    a718_nd = replace(get_alloy718_params(), tau_f_pdz=385e6)
    a718_nodrop = []
    for c_appm in [1500.0, 3000.0]:
        r_u = simulate_strain_race(a718_nd, c_appm * 1e-6, 45e-6, triaxiality=1.0 / 3.0, f_eq=f_eq, a_flaw=3.5e-6, eps_max=0.18)
        r_hi = simulate_strain_race(a718_nd, c_appm * 1e-6, 45e-6, triaxiality=0.85, f_eq=f_eq, a_flaw=3.5e-6, eps_max=0.18)
        tc = None
        for t_val in np.linspace(0.33, 1.0, 671):
            rr = simulate_strain_race(a718_nd, c_appm * 1e-6, 45e-6, triaxiality=float(t_val), f_eq=f_eq, a_flaw=3.5e-6, eps_max=0.18)
            if rr["Pi_IG_TG"] < 1.0:
                tc = float(t_val)
                break
        a718_nodrop.append({
            "c_appm": float(c_appm),
            "T_crit_nodrop": round(tc, 3) if tc is not None else None,
            "winner_T_1_3": r_u["winner"],
            "Pi_IG_TG_T_1_3": r_u["Pi_IG_TG"],
            "eps_init_T_1_3": r_u["eps_init"],
            "winner_T_0p85": r_hi["winner"],
            "Pi_IG_TG_T_0p85": r_hi["Pi_IG_TG"],
            "eps_init_T_0p85": r_hi["eps_init"],
        })

    return {
        "N_MC": int(N_MC),
        "f_eq_used": float(f_eq),
        "tau_f_pdz_sweep": sweep_tau,
        "nodrop_measured_and_epscap_checks": nodrop_checks,
        "hfree_pdz_gate_check": {
            "Hfree_PDZ_OFF_crack_prob": r_hf_off["crack_prob_per_site"],
            "NearHfree_cL_2p01appm_PDZ_ON_crack_prob": r_hf_on["crack_prob_per_site"],
            "NearHfree_cL_2p01appm_PDZ_ON_shares": {
                "IG_slip": r_hf_on["frac_IG_slip"],
                "TG_slip": r_hf_on["frac_TG_slip"],
                "IG_noslip": r_hf_on["frac_IG_noslip"],
            },
        },
        "alloy718_nodrop_crosscheck": a718_nodrop,
    }


def run_alloy725_lhs_12d_global_sensitivity(
    f_eq_uniform=0.4409,
    f_eq_pdz=0.5654,
    f_crack_bounds=(0.04, 0.12),
    M_lhs=128,
    N_MC=5000,
    seed=2026,
):
    """
    12-dimensional Latin-Hypercube Sampling (LHS) global sensitivity extending the 10D
    physical/flaw ensemble by simultaneously varying the cumulative cracked-boundary cutoff
    f_crack_fail and the CTB channel friction stress tau_f_pdz (110-310 MPa).
    """
    base = get_alloy725_params()
    fc_lo, fc_hi = float(f_crack_bounds[0]), float(f_crack_bounds[1])
    param_specs = [
        ("rho_eff_nm",      "Flaw root radius rho_eff (200-350 nm)",                200.0,  350.0),
        ("a_flaw_med_um",   "Median flaw size a_flaw,med (2.0-3.0 um)",             2.0,    3.0),
        ("sigma_c0_GPa",    "Clean GB strength sigma_c0 (14-17 GPa)",               14.0,   17.0),
        ("chi_HEDE",        "HEDE slope chi_HEDE (0.45-0.55)",                      0.45,   0.55),
        ("N_T_precip_appm", "gamma'' trap density N_T (2000-4000 appm)",            2000.0, 4000.0),
        ("E_b_GB_eV",       "GB seg. energy E_b^GB (0.19-0.23 eV)",                 0.19,   0.23),
        ("h_SB_nm",         "Slip-band width h_SB (40-80 nm)",                      40.0,   80.0),
        ("lambda_SB",       "Shear conc. lambda_SB (0.10-0.18)",                    0.10,   0.18),
        ("eta_sh",          "Elastic shielding eta_sh (0.00-0.35)",                 0.00,   0.35),
        ("f_eq",            "PDE enrichment f_eq (0.4409-0.5654)",                  float(f_eq_uniform), float(f_eq_pdz)),
        ("f_crack_fail",    f"Cracked-GB cutoff f_crack ({fc_lo*100:.1f}-{fc_hi*100:.0f}%)", fc_lo, fc_hi),
        ("tau_f_pdz_MPa",   "Channel friction tau_f^PDZ (110-310 MPa)",             110.0,  310.0),
    ]
    d = len(param_specs)
    sampler = qmc.LatinHypercube(d=d, seed=seed)
    U = sampler.random(n=M_lhs)
    X = np.empty_like(U)
    for j, (_, _, lo, hi) in enumerate(param_specs):
        X[:, j] = lo + (hi - lo) * U[:, j]

    low_ns = np.empty(M_lhs)
    high_ns = np.empty(M_lhs)
    for i in range(M_lhs):
        rho, amed, sc0, chi, nt, ebgb, hsb, lsb, eta, feq_i, fcf_i, tfp_i = X[i]
        m_i = replace(
            base,
            rho_flaw_eff=rho * 1e-9,
            sigma_c0_GB=sc0 * 1e9,
            chi_HEDE=chi,
            N_T_precip=nt * 1e-6,
            E_b_GB_eV=ebgb,
            h_SB=hsb * 1e-9,
            slip_conc_factor=lsb,
            tau_f_pdz=tfp_i * 1e6,
        )
        r_lo = run_alloy725_mc_ensemble(
            1451.0, N_MC=N_MC, seed=42 + i, mat=m_i, f_eq=feq_i,
            shielding_override=eta, f_slip_obs=0.25, a_flaw_med=amed * 1e-6,
            f_crack_fail=fcf_i,
        )
        r_hi = run_alloy725_mc_ensemble(
            3972.0, N_MC=N_MC, seed=42 + i, mat=m_i, f_eq=feq_i,
            shielding_override=eta, f_slip_obs=0.276, a_flaw_med=amed * 1e-6,
            f_crack_fail=fcf_i,
        )
        low_ns[i] = r_lo["frac_IG_noslip"]
        high_ns[i] = r_hi["frac_IG_noslip"]

    Xz = (X - X.mean(axis=0)) / X.std(axis=0)
    yz = (high_ns - high_ns.mean()) / high_ns.std()
    beta, _, _, _ = np.linalg.lstsq(Xz, yz, rcond=None)
    r2_linear = float(1.0 - np.sum((yz - Xz @ beta) ** 2) / np.sum(yz ** 2))
    beta2_sum = float(np.sum(beta ** 2))

    decomp = []
    for j, (key, label, lo, hi) in enumerate(param_specs):
        rho_s, _ = spearmanr(X[:, j], high_ns)
        decomp.append({
            "param": key,
            "label": label,
            "bounds": [lo, hi],
            "variance_share_pct": float((beta[j] ** 2) / beta2_sum * 100.0),
            "std_beta": float(beta[j]),
            "spearman_rho": float(rho_s),
        })
    decomp.sort(key=lambda d_item: d_item["variance_share_pct"], reverse=True)

    delta_ns = high_ns - low_ns
    return {
        "M_lhs": int(M_lhs),
        "N_MC_per_draw": int(N_MC),
        "seed": int(seed),
        "f_crack_bounds": [fc_lo, fc_hi],
        "linear_R2": r2_linear,
        "low_H_NoSlip_summary": {
            "median": float(np.median(low_ns)),
            "iqr": [float(np.percentile(low_ns, 25)), float(np.percentile(low_ns, 75))],
            "p05_p95": [float(np.percentile(low_ns, 5)), float(np.percentile(low_ns, 95))],
            "min_max": [float(np.min(low_ns)), float(np.max(low_ns))],
        },
        "high_H_NoSlip_summary": {
            "median": float(np.median(high_ns)),
            "iqr": [float(np.percentile(high_ns, 25)), float(np.percentile(high_ns, 75))],
            "p05_p95": [float(np.percentile(high_ns, 5)), float(np.percentile(high_ns, 95))],
            "min_max": [float(np.min(high_ns)), float(np.max(high_ns))],
        },
        "monotonic_rise_count": int(np.sum(high_ns > low_ns)),
        "monotonic_rise_fraction": float(np.mean(high_ns > low_ns)),
        "delta_High_minus_Low_summary": {
            "median": float(np.median(delta_ns)),
            "min_max": [float(np.min(delta_ns)), float(np.max(delta_ns))],
        },
        "variance_decomposition": decomp,
        "flaw_plus_sigma_c0_variance_share_pct": float(
            sum(d_item["variance_share_pct"] for d_item in decomp if d_item["param"] in ("rho_eff_nm", "a_flaw_med_um", "sigma_c0_GPa"))
        ),
        "samples_low_H_NoSlip": [round(float(v), 5) for v in low_ns],
        "samples_high_H_NoSlip": [round(float(v), 5) for v in high_ns],
    }


def run_alloy725_round2_diagnostics(sr_curve, f_eq_static=0.4409, f_eq_ni=0.8608, seed=42):
    """
    Three targeted physical and statistical self-consistency diagnostics directly sharpening
    the Alloy 725 cumulative-cutoff and channel-friction-drop analyses:
      1. Time-dependent kinetic f_eq(t = eps / eps_dot) from the 2D PDE strain-rate curve
         (plus flaw-lobe r^2 diffusion scaling and f_eq = 0 control) at f_crack = 0.5-10.5%.
      2. Finite-FOV order statistics (M_fov = 2,000 synthetic FOVs matching PMC466962's exact
         n_GB5 = 100, 102, 76 and GB crack counts k = 5, 8, 8), including exact first-crack
         (k = 1) probabilities and 5-95% finite-FOV sampling intervals.
      3. Slip-band displacement discontinuity Delta_dt(eps = 10.67%, PMC466962 Fig. 3) across
         H-free -> Low -> Med -> High H comparing baseline (110 MPa), no-drop (310 MPa), and
         no-drop + no-shielding, plus the zero-softening h_SB = 40 nm scaling check and
         Lu & Wang micropillar cutoff check without the friction drop.
    """
    base = get_alloy725_params()
    t_pts = np.array([r["t_load_s"] for r in sr_curve][::-1], dtype=float)
    feq_pts = np.array([r["f_eq_enrichment"] for r in sr_curve][::-1], dtype=float)

    def eval_feq_t(t_s, scale_time=1.0):
        t_eff = max(float(t_pts[0]), float(t_s) / scale_time)
        return float(np.interp(np.log10(t_eff), np.log10(t_pts), feq_pts))

    def _sim_pool(c_tot_appm, f_slip_obs, N_pool, s_seed, mat_use, feq_mode="static", shielding_ov=None):
        rng = np.random.default_rng(s_seed)
        c_tot = c_tot_appm * 1e-6
        c_L = float(solve_oriani_lattice_H(c_tot, mat_use.N_T_precip, mat_use.E_b_precip_kJ))
        eta_sh = float(h_elastic_shielding_factor(c_L, mat_use)) if shielding_ov is None else float(shielding_ov)
        mu_eff = mat_use.mu * (1.0 - eta_sh)
        has_H_pdz = c_L > 2e-6
        is_slip = rng.random(N_pool) < f_slip_obs
        is_pdz = is_slip & (rng.random(N_pool) < 0.70) & has_H_pdz
        u_obs = rng.random(N_pool)
        tau_trans = np.where(
            u_obs < 0.44, mat_use.tau_trans_twin * rng.uniform(0.85, 1.15, N_pool),
            np.where(u_obs < 0.80, mat_use.tau_trans_HAGB * rng.uniform(0.80, 1.15, N_pool),
                     2.2e9 * rng.uniform(0.7, 1.2, N_pool))
        )
        L_band = np.clip(np.exp(np.log(40e-6) + 0.35 * rng.standard_normal(N_pool)), 8e-6, 125e-6)
        sin_phi, _ = sample_3d_plane_orientations(rng, N_pool)
        sin2_phi = sin_phi * sin_phi
        m_schmid, _ = sample_3d_slip_plane_schmid_and_trace(rng, N_pool, m_min=0.32)
        tau_f = np.where(is_pdz, mat_use.tau_f_pdz, mat_use.tau_f_int)
        sigma_c0 = mat_use.sigma_c0_GB * np.clip(1.0 + 0.10 * rng.standard_normal(N_pool), 0.78, 1.25)
        E_seg = np.clip(mat_use.E_b_GB_eV + 0.020 * rng.standard_normal(N_pool), 0.14, 0.28)
        a_flaw = np.clip(np.exp(np.log(2.5e-6) + 0.48 * rng.standard_normal(N_pool)), 0.4e-6, 9.0e-6)
        K_t = 1.0 + 2.0 * np.sqrt(a_flaw / mat_use.rho_flaw_eff)

        eps_grid = np.linspace(1e-4, 0.14, 240)
        sig_grid, eps_p_grid = flow_stress(eps_grid, mat_use)
        eps_IGS = np.full(N_pool, np.inf)
        eps_TGS = np.full(N_pool, np.inf)
        eps_NS = np.full(N_pool, np.inf)
        k_fig3 = int(np.argmin(np.abs(eps_grid - 0.1067)))
        dt_fig3 = None

        for k in range(240):
            sig, ep, eps_k = sig_grid[k], eps_p_grid[k], eps_grid[k]
            t_k = eps_k / 4e-5
            if feq_mode == "static":
                feq_s = feq_f = f_eq_static
            elif feq_mode == "td_same":
                feq_s = feq_f = eval_feq_t(t_k, 1.0)
            elif feq_mode == "td_flaw_r2":
                feq_s = eval_feq_t(t_k, 1.0)
                feq_f = eval_feq_t(t_k, (260.0 / 120.0) ** 2)
            elif feq_mode == "zero_drift":
                feq_s = feq_f = 0.0
            else:
                raise ValueError(feq_mode)

            need_ns = np.isinf(eps_NS)
            if np.any(need_ns):
                s_loc = K_t[need_ns] * sig * sin2_phi[need_ns]
                sh_f = np.minimum(2.5e9, 1.8 * sig * sin_phi[need_ns])
                th_f = gb_coverage_mclean(c_L, E_seg[need_ns], sigma_h=sh_f, V_H=mat_use.V_H, f_eq=feq_f)
                sc_f = gb_cohesive_strength(th_f, sigma_c0[need_ns], mat_use.chi_HEDE)
                hit = s_loc >= sc_f
                if np.any(hit):
                    eps_NS[np.where(need_ns)[0][hit]] = eps_k

            if ep > 0.0:
                if k == k_fig3:
                    tau_app_a = m_schmid[is_slip] * sig
                    tau_eff_a = np.maximum(0.0, tau_app_a - tau_f[is_slip])
                    dt_eq_a = np.pi * (1.0 - mat_use.nu) * tau_eff_a * L_band[is_slip] / mu_eff
                    dt_kin_a = mat_use.slip_conc_factor * L_band[is_slip] * ep
                    dt_fig3 = np.minimum(dt_eq_a, dt_kin_a) * 1e6
                need_s = is_slip & (np.isinf(eps_IGS) | np.isinf(eps_TGS))
                if np.any(need_s):
                    idx_s = np.where(need_s)[0]
                    tau_app = m_schmid[idx_s] * sig
                    tau_eff = np.maximum(0.0, tau_app - tau_f[idx_s])
                    dt_now = np.minimum(
                        np.pi * (1.0 - mat_use.nu) * tau_eff * L_band[idx_s] / mu_eff,
                        mat_use.slip_conc_factor * L_band[idx_s] * ep,
                    )
                    sub_ig = np.isinf(eps_IGS[idx_s])
                    if np.any(sub_ig):
                        ii = idx_s[sub_ig]
                        sc_h = np.sqrt(np.maximum(0.0, mu_eff * tau_eff[sub_ig] * dt_now[sub_ig] / (np.pi * (1.0 - mat_use.nu) * mat_use.h_SB)))
                        s1_p = np.minimum(mat_use.C_s1_band * sc_h, mat_use.C_s1_band * tau_trans[ii])
                        sh_p = np.minimum(5.0e9, mat_use.C_sh_band * sc_h)
                        th_t = gb_coverage_mclean(c_L, E_seg[ii], sigma_h=sh_p + sig / 3.0, V_H=mat_use.V_H, f_eq=feq_s)
                        sc_t = gb_cohesive_strength(th_t, sigma_c0[ii], mat_use.chi_HEDE)
                        hit_ig = (s1_p + sig * sin2_phi[ii]) >= sc_t
                        if np.any(hit_ig):
                            eps_IGS[ii[hit_ig]] = eps_k
                    sub_tg = np.isinf(eps_TGS[idx_s])
                    if np.any(sub_tg):
                        ii = idx_s[sub_tg]
                        gp_c, _, _ = critical_tg_slip_strain(c_L, np.maximum(tau_f[ii], tau_app[sub_tg]), mat_use)
                        hit_tg = (dt_now[sub_tg] / mat_use.h_SB) >= gp_c
                        if np.any(hit_tg):
                            eps_TGS[ii[hit_tg]] = eps_k

        eps_min = np.minimum(np.minimum(eps_IGS, eps_TGS), eps_NS)
        mode = np.where(
            ~np.isfinite(eps_min), 3,
            np.where((eps_NS < eps_IGS) & (eps_NS < eps_TGS), 2,
                     np.where(eps_TGS < eps_IGS, 1, 0))
        )
        return eps_grid, eps_min, mode, dt_fig3

    # 1. Time-dependent kinetic f_eq(t) vs static & zero-drift (N_MC = 40,000)
    td_feq_rows = []
    for fmode in ["static", "td_same", "td_flaw_r2", "zero_drift"]:
        entry = {"mode": fmode, "levels": {}}
        for lbl, c_a, fs in [("Low", 1451.0, 0.25), ("Med", 2824.0, 0.392), ("High", 3972.0, 0.276)]:
            eg, emin, m_arr, _ = _sim_pool(c_a, fs, 40000, seed, base, feq_mode=fmode)
            cum = np.array([np.mean(emin <= e) for e in eg])
            cuts = {}
            for fc in [0.005, 0.02, 0.05, 0.08, 0.105]:
                h = np.where(cum >= fc)[0]
                ee = float(eg[h[0]]) if len(h) else float(eg[-1])
                cr = emin <= ee
                n_cr = int(np.sum(cr))
                cuts[f"{fc*100:.1f}%"] = {
                    "eps_end": ee,
                    "frac_IG_slip": float(np.sum(cr & (m_arr == 0)) / max(1, n_cr)),
                    "frac_TG_slip": float(np.sum(cr & (m_arr == 1)) / max(1, n_cr)),
                    "frac_IG_noslip": float(np.sum(cr & (m_arr == 2)) / max(1, n_cr)),
                }
            entry["levels"][lbl] = cuts
        td_feq_rows.append(entry)

    # 2. Finite-FOV order statistics (M_fov = 2,000 exact PMC466962 FOV sizes)
    M_fov = 2000
    fov_rows = []
    for lbl, c_a, fs, n_gb5, k_obs in [
        ("Low", 1451.0, 0.25, 100, 5),
        ("Medium", 2824.0, 0.392, 102, 8),
        ("High", 3972.0, 0.276, 76, 8),
    ]:
        _, emin, m_arr, _ = _sim_pool(c_a, fs, M_fov * n_gb5, 100, base, feq_mode="static")
        emin_2d = emin.reshape(M_fov, n_gb5)
        mode_2d = m_arr.reshape(M_fov, n_gb5)
        order = np.argsort(emin_2d, axis=1)
        first_m = mode_2d[np.arange(M_fov), order[:, 0]]
        topk_m = np.take_along_axis(mode_2d, order[:, :k_obs], axis=1)
        topk_e = np.take_along_axis(emin_2d, order[:, :k_obs], axis=1)
        valid = np.all(np.isfinite(topk_e), axis=1)
        ns_k = np.mean(topk_m[valid] == 2, axis=1)
        igs_k = np.mean(topk_m[valid] == 0, axis=1)
        tgs_k = np.mean(topk_m[valid] == 1, axis=1)
        fov_rows.append({
            "label": lbl,
            "n_GB5": n_gb5,
            "k_obs_GB_cracks": k_obs,
            "M_fov": M_fov,
            "valid_fov_fraction": float(np.mean(valid)),
            "first_crack_k1_probs": {
                "IG_slip": float(np.mean(first_m == 0)),
                "TG_slip": float(np.mean(first_m == 1)),
                "IG_noslip": float(np.mean(first_m == 2)),
            },
            "first_k_mean_shares": {
                "IG_slip": float(np.mean(igs_k)),
                "TG_slip": float(np.mean(tgs_k)),
                "IG_noslip": float(np.mean(ns_k)),
            },
            "first_k_NoSlip_p05_p95": [float(np.percentile(ns_k, 5)), float(np.percentile(ns_k, 95))],
            "P_zero_NoSlip_in_k": float(np.mean(np.sum(topk_m[valid] == 2, axis=1) == 0)),
            "P_zero_TG_in_k": float(np.mean(np.sum(topk_m[valid] == 1, axis=1) == 0)),
            "P_ge4_NoSlip_in_k": float(np.mean(np.sum(topk_m[valid] == 2, axis=1) >= 4)),
        })

    # 3. Slip-band Delta_dt(eps=10.67%, Fig. 3) consistency, h_SB=40 nm no-drop & micropillar no-drop
    m_nodrop = replace(base, tau_f_pdz=base.tau_f_int)
    dt_fig3_rows = []
    for variant_name, mat_v, sh_ov in [
        ("Baseline (tau_f_pdz=110 MPa + shielding)", base, None),
        ("No friction drop (tau_f_pdz=310 MPa + shielding)", m_nodrop, None),
        ("No friction drop & no shielding (tau_f=310, eta=0)", m_nodrop, 0.0),
    ]:
        lvls = {}
        for lbl, c_a, fs in [("H-free", 5.0, 0.25), ("Low", 1451.0, 0.25), ("Med", 2824.0, 0.392), ("High", 3972.0, 0.276)]:
            _, _, _, dt3 = _sim_pool(c_a, fs, 40000, seed, mat_v, feq_mode="static", shielding_ov=sh_ov)
            lvls[lbl] = {"mean_dt_um": float(np.mean(dt3)), "median_dt_um": float(np.median(dt3))}
        dt_fig3_rows.append({"variant": variant_name, "levels": lvls})

    nodrop_hsb_check = []
    for h_nm in [60.0, 40.0, 30.0]:
        m_h = replace(m_nodrop, h_SB=h_nm * 1e-9)
        r_lo = run_alloy725_mc_ensemble(1451.0, N_MC=40000, seed=seed, mat=m_h, f_eq=f_eq_static, f_slip_obs=0.25)
        r_hi = run_alloy725_mc_ensemble(3972.0, N_MC=40000, seed=seed, mat=m_h, f_eq=f_eq_static, f_slip_obs=0.276)
        nodrop_hsb_check.append({
            "h_SB_nm": h_nm,
            "Low": {"crack_prob": r_lo["crack_prob_per_site"], "eps_end": r_lo["eps_end"],
                    "IG_slip": r_lo["frac_IG_slip"], "TG_slip": r_lo["frac_TG_slip"], "IG_noslip": r_lo["frac_IG_noslip"]},
            "High": {"crack_prob": r_hi["crack_prob_per_site"], "eps_end": r_hi["eps_end"],
                     "IG_slip": r_hi["frac_IG_slip"], "TG_slip": r_hi["frac_TG_slip"], "IG_noslip": r_hi["frac_IG_noslip"]},
        })

    pillar_nodrop = []
    for D_um in [3.0, 5.0, 7.5, 10.0, 15.0, 30.0, 80.0]:
        r_p = run_alloy725_mc_ensemble(3972.0, N_MC=20000, seed=seed, mat=m_nodrop, f_eq=f_eq_static, L_cap=D_um * 1e-6)
        pillar_nodrop.append({
            "D_um": D_um,
            "crack_prob": r_p["crack_prob_per_site"],
            "frac_IG_slip": r_p["frac_IG_slip"],
            "frac_IG_noslip": r_p["frac_IG_noslip"],
        })

    # 4. Multi-seed MC uncertainty at f_crack = 0.5% and 8.0% (5 independent seeds, N_MC=40,000)
    multiseed_mc = []
    for fc in [0.005, 0.08]:
        lo_vals, hi_vals = [], []
        for sd in [42, 101, 202, 303, 404]:
            r_l = run_alloy725_mc_ensemble(1451.0, N_MC=40000, seed=sd, mat=base, f_eq=f_eq_static, f_slip_obs=0.25, f_crack_fail=fc)
            r_h = run_alloy725_mc_ensemble(3972.0, N_MC=40000, seed=sd, mat=base, f_eq=f_eq_static, f_slip_obs=0.276, f_crack_fail=fc)
            lo_vals.append(r_l["frac_IG_noslip"])
            hi_vals.append(r_h["frac_IG_noslip"])
        multiseed_mc.append({
            "f_crack_fail": float(fc),
            "seeds": [42, 101, 202, 303, 404],
            "Low_NoSlip_mean": float(np.mean(lo_vals)),
            "Low_NoSlip_sd": float(np.std(lo_vals, ddof=1)),
            "Low_NoSlip_min_max": [float(min(lo_vals)), float(max(lo_vals))],
            "High_NoSlip_mean": float(np.mean(hi_vals)),
            "High_NoSlip_sd": float(np.std(hi_vals, ddof=1)),
            "High_NoSlip_min_max": [float(min(hi_vals)), float(max(hi_vals))],
        })

    # 5. Alloy 718/945X polycrystal MC cross-check without channel friction drop (tau_f_pdz=385 MPa)
    a718_nd = replace(get_alloy718_params(), tau_f_pdz=385e6)
    poly_718_nodrop = []
    for c_a in [1500.0, 3000.0]:
        for Tv in [1.0 / 3.0, 0.70, 0.85]:
            r = run_alloy725_mc_ensemble(
                c_a, N_MC=20000, seed=718, mat=a718_nd, f_eq=f_eq_static,
                f_slip_obs=0.35, a_flaw_med=2.5e-6, triaxiality=Tv,
                L_med=35e-6, L_max=100e-6, f_crack_fail=0.08,
            )
            poly_718_nodrop.append({
                "case": f"Alloy 718 no-drop ({int(c_a)} appm, T={Tv:.2f})",
                "crack_prob": r["crack_prob_per_site"],
                "eps_end": r["eps_end"],
                "frac_IG_slip": r["frac_IG_slip"],
                "frac_TG_slip": r["frac_TG_slip"],
                "frac_IG_noslip": r["frac_IG_noslip"],
            })
    r945_nd = run_alloy725_mc_ensemble(
        4076.0, N_MC=20000, seed=718, mat=a718_nd, f_eq=f_eq_static,
        f_slip_obs=0.35, a_flaw_med=2.5e-6, triaxiality=1.0 / 3.0,
        L_med=35e-6, L_max=100e-6, f_crack_fail=0.08,
    )
    poly_718_nodrop.append({
        "case": "Alloy 945X no-drop (4076 appm, T=1/3)",
        "crack_prob": r945_nd["crack_prob_per_site"],
        "eps_end": r945_nd["eps_end"],
        "frac_IG_slip": r945_nd["frac_IG_slip"],
        "frac_TG_slip": r945_nd["frac_TG_slip"],
        "frac_IG_noslip": r945_nd["frac_IG_noslip"],
    })

    # 6. Strain-grid discretization convergence check (n_eps = 240 -> 600 -> 1200)
    strain_grid_conv = []
    for n_e in [240, 600, 1200]:
        entry_e = {"n_eps": int(n_e), "cutoffs": {}}
        for fc in [0.005, 0.02, 0.08, 0.24]:
            r_l = run_alloy725_mc_ensemble(1451.0, N_MC=40000, seed=seed, mat=base, f_eq=f_eq_static, f_slip_obs=0.25, f_crack_fail=fc, n_eps=n_e)
            r_h = run_alloy725_mc_ensemble(3972.0, N_MC=40000, seed=seed, mat=base, f_eq=f_eq_static, f_slip_obs=0.276, f_crack_fail=fc, n_eps=n_e)
            entry_e["cutoffs"][f"{fc*100:.1f}%"] = {
                "Low_actual_p": r_l["crack_prob_per_site"],
                "Low_NoSlip": r_l["frac_IG_noslip"],
                "High_actual_p": r_h["crack_prob_per_site"],
                "High_NoSlip": r_h["frac_IG_noslip"],
            }
        strain_grid_conv.append(entry_e)

    # 7. Sparse-flaw occupancy (f_flaw) & upper flaw-tail truncation (a_max) check
    def _sparse_flaw_eval(c_tot_appm, f_slip_obs, f_flaw, a_max_um):
        rng_s = np.random.default_rng(seed)
        N_s = 40000
        c_L = float(solve_oriani_lattice_H(c_tot_appm * 1e-6, base.N_T_precip, base.E_b_precip_kJ))
        eta_sh = float(h_elastic_shielding_factor(c_L, base))
        mu_eff = base.mu * (1.0 - eta_sh)
        is_slip = rng_s.random(N_s) < f_slip_obs
        is_pdz = is_slip & (rng_s.random(N_s) < 0.70) & (c_L > 2e-6)
        u_obs = rng_s.random(N_s)
        tau_trans = np.where(
            u_obs < 0.44, base.tau_trans_twin * rng_s.uniform(0.85, 1.15, N_s),
            np.where(u_obs < 0.80, base.tau_trans_HAGB * rng_s.uniform(0.80, 1.15, N_s),
                     2.2e9 * rng_s.uniform(0.7, 1.2, N_s))
        )
        L_band = np.clip(np.exp(np.log(40e-6) + 0.35 * rng_s.standard_normal(N_s)), 8e-6, 125e-6)
        sin_phi, _ = sample_3d_plane_orientations(rng_s, N_s)
        sin2_phi = sin_phi * sin_phi
        m_schmid, _ = sample_3d_slip_plane_schmid_and_trace(rng_s, N_s, m_min=0.32)
        tau_f = np.where(is_pdz, base.tau_f_pdz, base.tau_f_int)
        sigma_c0 = base.sigma_c0_GB * np.clip(1.0 + 0.10 * rng_s.standard_normal(N_s), 0.78, 1.25)
        E_seg = np.clip(base.E_b_GB_eV + 0.020 * rng_s.standard_normal(N_s), 0.14, 0.28)
        has_flaw = rng_s.random(N_s) < f_flaw
        a_flaw = np.clip(np.exp(np.log(2.5e-6) + 0.48 * rng_s.standard_normal(N_s)), 0.4e-6, a_max_um * 1e-6)
        K_t = np.where(has_flaw, 1.0 + 2.0 * np.sqrt(a_flaw / base.rho_flaw_eff), 1.0)
        eg = np.linspace(1e-4, 0.14, 240)
        sg, epg = flow_stress(eg, base)
        eI, eT, eN = np.full(N_s, np.inf), np.full(N_s, np.inf), np.full(N_s, np.inf)
        for k in range(240):
            sig, ep, ek = sg[k], epg[k], eg[k]
            need_ns = has_flaw & np.isinf(eN)
            if np.any(need_ns):
                s_loc = K_t[need_ns] * sig * sin2_phi[need_ns]
                sh_f = np.minimum(2.5e9, 1.8 * sig * sin_phi[need_ns])
                th_f = gb_coverage_mclean(c_L, E_seg[need_ns], sigma_h=sh_f, V_H=base.V_H, f_eq=f_eq_static)
                sc_f = gb_cohesive_strength(th_f, sigma_c0[need_ns], base.chi_HEDE)
                hit = s_loc >= sc_f
                if np.any(hit):
                    eN[np.where(need_ns)[0][hit]] = ek
            if ep > 0.0:
                need_s = is_slip & (np.isinf(eI) | np.isinf(eT))
                if np.any(need_s):
                    idx_s = np.where(need_s)[0]
                    tau_app = m_schmid[idx_s] * sig
                    tau_eff = np.maximum(0.0, tau_app - tau_f[idx_s])
                    dt_now = np.minimum(np.pi * (1.0 - base.nu) * tau_eff * L_band[idx_s] / mu_eff,
                                        base.slip_conc_factor * L_band[idx_s] * ep)
                    sub_ig = np.isinf(eI[idx_s])
                    if np.any(sub_ig):
                        ii = idx_s[sub_ig]
                        sc_h = np.sqrt(np.maximum(0.0, mu_eff * tau_eff[sub_ig] * dt_now[sub_ig] / (np.pi * (1.0 - base.nu) * base.h_SB)))
                        s1_p = np.minimum(base.C_s1_band * sc_h, base.C_s1_band * tau_trans[ii])
                        sh_p = np.minimum(5.0e9, base.C_sh_band * sc_h)
                        th_t = gb_coverage_mclean(c_L, E_seg[ii], sigma_h=sh_p + sig / 3.0, V_H=base.V_H, f_eq=f_eq_static)
                        sc_t = gb_cohesive_strength(th_t, sigma_c0[ii], base.chi_HEDE)
                        hit_ig = (s1_p + sig * sin2_phi[ii]) >= sc_t
                        if np.any(hit_ig):
                            eI[ii[hit_ig]] = ek
                    sub_tg = np.isinf(eT[idx_s])
                    if np.any(sub_tg):
                        ii = idx_s[sub_tg]
                        gp_c, _, _ = critical_tg_slip_strain(c_L, np.maximum(tau_f[ii], tau_app[sub_tg]), base)
                        hit_tg = (dt_now[sub_tg] / base.h_SB) >= gp_c
                        if np.any(hit_tg):
                            eT[ii[hit_tg]] = ek
        emin = np.minimum(np.minimum(eI, eT), eN)
        cum = np.array([np.mean(emin <= e) for e in eg])
        res_out = {}
        for fc in [0.005, 0.08]:
            h = np.where(cum >= fc)[0]
            ee = eg[h[0]] if len(h) else eg[-1]
            cr = emin <= ee
            n_cr = max(1, int(np.sum(cr)))
            res_out[f"{fc*100:.1f}%"] = float(np.sum(cr & (eN < eI) & (eN < eT)) / n_cr)
        return res_out

    sparse_flaw_check = []
    for desc_f, ff, amax in [
        ("Capped flaw tail (f_flaw=1.00, a_max=5 um)", 1.00, 5.0),
        ("Sparse flaws (f_flaw=0.50, a_max=9 um)", 0.50, 9.0),
        ("Sparse + capped (f_flaw=0.50, a_max=5 um)", 0.50, 5.0),
        ("Sparse flaws (f_flaw=0.25, a_max=9 um)", 0.25, 9.0),
    ]:
        sparse_flaw_check.append({
            "case": desc_f,
            "Low_NoSlip": _sparse_flaw_eval(1451.0, 0.25, ff, amax),
            "High_NoSlip": _sparse_flaw_eval(3972.0, 0.276, ff, amax),
        })

    # 8. Alloy 725 4-hour vacuum outgassing profile sensitivity (PMC466962 Fig. 1)
    outgassing_check = []
    for stage, (c_lo, c_md, c_hi) in [
        ("As-charged peaks (t=0h)", (1870.0, 3627.0, 5120.0)),
        ("Mid-test mean (baseline)", (1451.0, 2824.0, 3972.0)),
        ("Post-4h-test peaks (t=4h)", (1033.0, 2022.0, 2823.0)),
    ]:
        lvls_og = {}
        for lbl, c_a, fs in [("Low", c_lo, 0.25), ("Med", c_md, 0.392), ("High", c_hi, 0.276)]:
            r_o = run_alloy725_mc_ensemble(c_a, N_MC=40000, seed=seed, mat=base, f_eq=f_eq_static, f_slip_obs=fs)
            lvls_og[lbl] = {
                "c_tot_appm": c_a,
                "c_L_appm": r_o["c_L_appm"],
                "eps_end": r_o["eps_end"],
                "frac_IG_slip": r_o["frac_IG_slip"],
                "frac_TG_slip": r_o["frac_TG_slip"],
                "frac_IG_noslip": r_o["frac_IG_noslip"],
            }
        outgassing_check.append({"stage": stage, "levels": lvls_og})

    # 9. Pure Ni sensitivity check (sigma_c0_GB, chi_HEDE, f_eq; N_MC=20,000)
    ni_base = get_pure_ni_params()
    pure_ni_sens = []
    for desc_ni, m_ni, feq_n in [
        ("Baseline (sc0=15.5, chi=0.50, f_eq=0.861)", ni_base, f_eq_ni),
        ("sigma_c0_GB = 14.0 GPa", replace(ni_base, sigma_c0_GB=14.0e9), f_eq_ni),
        ("sigma_c0_GB = 17.0 GPa", replace(ni_base, sigma_c0_GB=17.0e9), f_eq_ni),
        ("chi_HEDE = 0.45", replace(ni_base, chi_HEDE=0.45), f_eq_ni),
        ("chi_HEDE = 0.55", replace(ni_base, chi_HEDE=0.55), f_eq_ni),
        ("f_eq = 0.441 (slow-diffusion test)", ni_base, f_eq_static),
        ("f_eq = 1.000 (full Boltzmann)", ni_base, 1.0),
    ]:
        r39 = run_pure_ni_mc_ensemble(3.91, N_MC=20000, seed=123, mat=m_ni, f_eq=feq_n)
        r82 = run_pure_ni_mc_ensemble(8.18, N_MC=20000, seed=123, mat=m_ni, f_eq=feq_n)
        r14 = run_pure_ni_mc_ensemble(14.47, N_MC=20000, seed=123, mat=m_ni, f_eq=feq_n)
        pure_ni_sens.append({
            "case": desc_ni,
            "A_IG_3p91": r39["A_IG_pred"],
            "A_IG_8p18": r82["A_IG_pred"],
            "A_IG_14p47": r14["A_IG_pred"],
            "frac_Sigma3_8p18": r82["frac_Sigma3"],
            "frac_Sigma_low_8p18": r82["frac_Sigma_low"],
        })

    return {
        "time_dependent_feq_check": td_feq_rows,
        "finite_fov_order_statistics": fov_rows,
        "slip_dt_fig3_consistency": dt_fig3_rows,
        "nodrop_hsb_scaling_check": nodrop_hsb_check,
        "micropillar_nodrop_check": pillar_nodrop,
        "multiseed_mc_uncertainty": multiseed_mc,
        "alloy718_945x_polycrystal_nodrop_check": poly_718_nodrop,
        "strain_grid_convergence_check": strain_grid_conv,
        "sparse_flaw_and_tail_check": sparse_flaw_check,
        "alloy725_outgassing_profile_check": outgassing_check,
        "pure_ni_sensitivity_check": pure_ni_sens,
    }
