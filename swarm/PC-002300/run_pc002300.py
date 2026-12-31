"""Master reproducible analysis script for PC-002300:
Origin of the >10 keV Hard X-Ray Spectral Excess in Non-Pulsating Supercritical ULXs.

Couples:
  1. Exact Becker & Wolff (2007) thermal + bulk Comptonization accretion-column Fokker-Planck solver
     (verified against Whittaker M/W Green's function, Sunyaev-Titarchuk, cold bulk, & photon conservation).
  2. Exact 3D Relativistic Klein-Nishina Monte-Carlo radiative transfer through an axisymmetric
     supercritical outflow funnel for BOTH Model A (supercritical inner-flow / funnel Comptonization)
     and Model B (unseen magnetically channeled NS accretion column reprocessed by the wind funnel),
     plus exact Woodcock score-function differential radiative transfer for causal coronal optical-depth
     impulse-response lags and signed covariance spectra.
  3. Direct confrontation against verbatim published broadband NuSTAR ULX observables:
     Walton+18 (1803.04424 Table 4), NGC 1313 X-1 (Walton+20 1911.09622), Holmberg IX X-1 including
     the 2024 >15 keV collapse (Walton+25 2409.12241), NGC 4190 ULX-1 covariance (Combi+24 2403.12300;
     Earnshaw+24 2403.13973), and NGC 5055 ULX X-1 (Cruz-Sanchez+25 2511.13686).

Usage (~2.5-3 min on <=2 CPU cores):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 run_pc002300.py
"""

import json
import os
import time
import numpy as np

from accretion_column import (
    solve_bw_fokker_planck,
    fit_cutoffpl_params,
    verify_accretion_column_module,
)
from funnel_mc import (
    verify_static_sphere_mc,
    run_funnel_mc,
    run_corona_tau_irf_mc,
    verify_corona_tau_irf_direct_pulse,
    compute_pulsed_fraction_with_se,
    _kn_total_ratio,
    _sample_lab_electron,
    _scatter_given_electron,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def jackknife_se(nb, fn):
    """Exact leave-one-batch-out jackknife standard error over nb independent batches."""
    vals = np.array([fn(np.delete(np.arange(nb), b)) for b in range(nb)], dtype=np.float64)
    return float(np.sqrt((nb - 1.0) / nb * np.sum((vals - np.mean(vals)) ** 2)))


def find_pivot_energy_kev(em, signed_spec):
    """Find zero-crossing pivot energy E_piv (in keV) where signed_spec crosses from negative to positive."""
    for i in range(len(em) - 1):
        if em[i] >= 0.5 and signed_spec[i] < 0.0 and signed_spec[i + 1] > 0.0:
            frac = -signed_spec[i] / max(signed_spec[i + 1] - signed_spec[i], 1e-30)
            return float(np.exp(np.log(em[i]) + frac * (np.log(em[i + 1]) - np.log(em[i]))))
    return float("nan")


def make_diskpbb_cdf(E_grid, T_in, p=0.75):
    """Multi-temperature diskbb (p=0.75) / slim diskpbb (p=0.5-0.75) photon spectrum CDF on E_grid."""
    T_out = max(0.02, 0.05 * T_in)
    N_E = np.zeros_like(E_grid)
    u_q = np.geomspace(1e-3, 1.0, 48)
    for i, E in enumerate(E_grid):
        u_lo = E / T_in
        u_hi = min(80.0, E / T_out)
        if u_lo >= 75.0:
            N_E[i] = 0.0
            continue
        uu = u_lo + (u_hi - u_lo) * (u_q ** 2)
        integrand = (uu ** (2.0 / p - 1.0)) / np.expm1(np.clip(uu, 1e-8, 80.0))
        N_E[i] = (E ** (2.0 - 2.0 / p)) * np.trapezoid(integrand, uu)
    dE = np.gradient(E_grid)
    cdf = np.cumsum(np.maximum(N_E, 0.0) * dE)
    cdf /= max(cdf[-1], 1e-30)
    return N_E / max(np.sum(N_E * dE), 1e-30), cdf


def make_bw_column_cdf(E_grid, T_e=3.5, y_th=1.35, beta_bulk=1.0, x_seed=0.25, f_bb=0.30):
    """Exact Becker-Wolff Fokker-Planck accretion-column photon spectrum & CDF interpolated onto E_grid."""
    sol = solve_bw_fokker_planck(
        x_min=E_grid[0] / T_e, x_max=E_grid[-1] / T_e, n_x=400,
        y_th=y_th, beta_bulk=beta_bulk, source_type="brem_bb", x_seed=x_seed, f_bb=f_bb
    )
    N_E = np.interp(E_grid, sol["x"] * T_e, sol["N_x"] / T_e, left=0.0, right=0.0)
    dE = np.gradient(E_grid)
    cdf = np.cumsum(np.maximum(N_E, 0.0) * dE)
    cdf /= max(cdf[-1], 1e-30)
    return N_E / max(np.sum(N_E * dE), 1e-30), cdf


def summarize_funnel_run(e_edges, spec_inc, band_spin, mdel, mnsc, d_omega, batch_delay_sum, band_spin_cnt=None):
    """Extract inclination-resolved spectra, hard-excess fractions, spectral fits, multi-band PF with
    jackknife SEs (0.3-10, 2-10, 3-25, 10-25 keV; both energy-weighted and photon-count-weighted),
    and scattering delays with jackknife SEs."""
    em = np.sqrt(e_edges[:-1] * e_edges[1:])
    dE = np.diff(e_edges)
    inc_names = ["face_on", "grazing", "high_inc"]
    nb = spec_inc.shape[0]
    out = {"E_mid_keV": em.tolist(), "dE_keV": dE.tolist(), "d_omega": d_omega.tolist(), "inclinations": {}}

    for ii, iname in enumerate(inc_names):
        om = max(float(d_omega[ii]), 1e-12)
        counts_b = spec_inc[:, ii, :, :].sum(axis=1) / om  # (n_batch, n_eb)
        counts_tot = counts_b.sum(axis=0)
        N_E = counts_tot / dE
        F_E = em * N_E

        def band_flux_se(elo, ehi):
            m = (em >= elo) & (em < ehi)
            fb = np.sum(counts_b[:, m] * em[None, m], axis=1)
            ft = float(np.sum(fb))
            se = float(np.sqrt(nb * np.var(fb, ddof=1)))
            return ft, se

        f_03_25, _ = band_flux_se(0.3, 25.0)
        f_2_10, se_2_10 = band_flux_se(2.0, 10.0)
        f_10_25, se_10_25 = band_flux_se(10.0, 25.0)
        f_15_30, se_15_30 = band_flux_se(15.0, 30.0)
        f_03_40, _ = band_flux_se(0.3, 40.0)

        m10 = (em >= 10.0) & (em < 25.0)
        m_all = (em >= 0.3) & (em < 25.0)
        tot_e_b = np.sum(counts_b[:, m_all] * em[None, m_all], axis=1)
        h10_b = np.sum(counts_b[:, m10] * em[None, m10], axis=1)
        f10_all = float(np.sum(h10_b) / max(np.sum(tot_e_b), 1e-30))
        se_f10 = jackknife_se(nb, lambda idx: float(np.sum(h10_b[idx]) / max(np.sum(tot_e_b[idx]), 1e-30)))

        m_hi = (em >= 10.0) & (em <= 25.0) & (N_E > 0)
        gam_hi = -float(np.polyfit(np.log(em[m_hi]), np.log(N_E[m_hi]), 1)[0]) if np.sum(m_hi) >= 3 else np.nan
        fit_3_25 = fit_cutoffpl_params(em, N_E, 3.0, 25.0)

        # Energy-weighted pulsed fractions across all observational bands:
        # 0.3-10 (NICER/XMM), 2-10 (absorbed soft/medium), 3-25 (NuSTAR), 10-25 (hard excess)
        pf_03_10 = compute_pulsed_fraction_with_se(band_spin[:, ii, 0, :] + band_spin[:, ii, 1, :])
        pf_2_10 = compute_pulsed_fraction_with_se(band_spin[:, ii, 1, :])
        pf_3_25 = compute_pulsed_fraction_with_se(band_spin[:, ii, 4, :])
        pf_10_25 = compute_pulsed_fraction_with_se(band_spin[:, ii, 2, :])
        if band_spin_cnt is not None:
            pfc_03_10 = compute_pulsed_fraction_with_se(band_spin_cnt[:, ii, 0, :] + band_spin_cnt[:, ii, 1, :])
            pfc_2_10 = compute_pulsed_fraction_with_se(band_spin_cnt[:, ii, 1, :])
            pfc_3_25 = compute_pulsed_fraction_with_se(band_spin_cnt[:, ii, 4, :])
            pfc_10_25 = compute_pulsed_fraction_with_se(band_spin_cnt[:, ii, 2, :])
        else:
            pfc_03_10 = pfc_2_10 = pfc_3_25 = pfc_10_25 = {"pf": 0.0, "se_pf": 0.0}

        orig_fracs_all = []
        orig_fracs_hi = []
        for io in range(3):
            co = spec_inc[:, ii, io, :].sum(axis=0) / om
            orig_fracs_all.append(float(np.sum(co * em) / max(f_03_40, 1e-30)))
            orig_fracs_hi.append(float(np.sum(co[m10] * em[m10]) / max(f_10_25, 1e-30)))

        m210 = (em >= 2.0) & (em < 10.0)
        cnt_by_o = spec_inc[:, ii, :, :].sum(axis=0)  # (n_orig, n_eb)
        mn_ii = mnsc[ii]
        bdel_ii = batch_delay_sum[:, ii, :, :]  # (n_batch, n_orig, n_eb)
        bcnt_ii = spec_inc[:, ii, :, :]         # (n_batch, n_orig, n_eb)

        nsc_2_10 = float(np.sum(cnt_by_o[:, m210] * mn_ii[:, m210]) / max(np.sum(cnt_by_o[:, m210]), 1e-30))
        nsc_10_25 = float(np.sum(cnt_by_o[:, m10] * mn_ii[:, m10]) / max(np.sum(cnt_by_o[:, m10]), 1e-30))

        def _mean_del_all(idx, mask):
            return float(bdel_ii[idx][:, :, mask].sum() / max(bcnt_ii[idx][:, :, mask].sum(), 1e-30))

        def _mean_del_orig(idx, io, mask):
            return float(bdel_ii[idx, io, :][:, mask].sum() / max(bcnt_ii[idx, io, :][:, mask].sum(), 1e-30))

        all_idx = np.arange(nb)
        del_2_10 = _mean_del_all(all_idx, m210)
        del_10_25 = _mean_del_all(all_idx, m10)
        lag_all = del_10_25 - del_2_10
        se_lag_all = jackknife_se(nb, lambda idx: _mean_del_all(idx, m10) - _mean_del_all(idx, m210))

        del_orig_2_10 = [_mean_del_orig(all_idx, io, m210) for io in range(3)]
        del_orig_10_25 = [_mean_del_orig(all_idx, io, m10) for io in range(3)]
        lag_orig = [del_orig_10_25[io] - del_orig_2_10[io] for io in range(3)]
        se_lag_orig = [
            jackknife_se(nb, lambda idx, io=io: _mean_del_orig(idx, io, m10) - _mean_del_orig(idx, io, m210))
            if bcnt_ii[:, io, m10].sum() > 0 and bcnt_ii[:, io, m210].sum() > 0 else 0.0
            for io in range(3)
        ]

        out["inclinations"][iname] = {
            "F_03_25": f_03_25, "F_2_10": f_2_10, "se_F_2_10": se_2_10,
            "F_10_25": f_10_25, "se_F_10_25": se_10_25,
            "F_15_30": f_15_30, "se_F_15_30": se_15_30,
            "f_10_25_frac": f10_all, "se_f_10_25_frac": se_f10,
            "Gamma_10_25": gam_hi,
            "Gamma_3_25": fit_3_25["Gamma"], "E_cut_3_25": fit_3_25["E_cut_keV"],
            "PF_03_10": pf_03_10["pf"], "se_PF_03_10": pf_03_10["se_pf"],
            "PF_2_10": pf_2_10["pf"], "se_PF_2_10": pf_2_10["se_pf"],
            "PF_3_25": pf_3_25["pf"], "se_PF_3_25": pf_3_25["se_pf"],
            "PF_10_25": pf_10_25["pf"], "se_PF_10_25": pf_10_25["se_pf"],
            "PF_cnt_03_10": pfc_03_10["pf"], "se_PF_cnt_03_10": pfc_03_10["se_pf"],
            "PF_cnt_2_10": pfc_2_10["pf"], "se_PF_cnt_2_10": pfc_2_10["se_pf"],
            "PF_cnt_3_25": pfc_3_25["pf"], "se_PF_cnt_3_25": pfc_3_25["se_pf"],
            "PF_cnt_10_25": pfc_10_25["pf"], "se_PF_cnt_10_25": pfc_10_25["se_pf"],
            "orig_frac_all": orig_fracs_all, "orig_frac_10_25": orig_fracs_hi,
            "mean_nsc_2_10": nsc_2_10, "mean_nsc_10_25": nsc_10_25,
            "mean_delay_2_10": del_2_10, "mean_delay_10_25": del_10_25,
            "lag_all_10_25_minus_2_10": lag_all, "se_lag_all_10_25_minus_2_10": se_lag_all,
            "mean_delay_orig_2_10": del_orig_2_10, "mean_delay_orig_10_25": del_orig_10_25,
            "lag_orig_10_25_minus_2_10": lag_orig, "se_lag_orig_10_25_minus_2_10": se_lag_orig,
            "E2N_E": (em * F_E / max(f_03_25, 1e-30)).tolist(),
            "N_E_norm": (N_E / max(np.sum(counts_tot), 1e-30)).tolist(),
        }
    return out


def analyze_covariance_component(em, dE, dN_batch, Ntot_batch, lag_fn, lag_4_10_fn=None):
    """Compute signed covariance fits over 2-22, 3-22, 4-22 keV, RMS ratio, soft/hard signed ratio
    (0.5-1.5 keV vs 10-22 keV), pivot energy, and lags with exact 8-batch jackknife SEs."""
    nb = dN_batch.shape[0]
    all_idx = np.arange(nb)
    dN_tot = dN_batch.sum(axis=0)
    Ntot = Ntot_batch.sum(axis=0)
    m_2_10 = (em >= 2.0) & (em < 10.0)
    m_10_20 = (em >= 10.0) & (em <= 20.0)
    m_soft = (em >= 0.5) & (em < 1.5)
    m_hard = (em >= 10.0) & (em < 22.0)

    def _fit(idx, elo, ehi):
        vec = np.maximum(dN_batch[idx].sum(axis=0), 0.0) / dE
        return fit_cutoffpl_params(em, vec, elo, ehi)

    fits = {}
    for tag, elo, ehi in [("2_22", 2.0, 22.0), ("3_22", 3.0, 22.0), ("4_22", 4.0, 22.0)]:
        f0 = _fit(all_idx, elo, ehi)
        se_g = jackknife_se(nb, lambda idx, lo=elo, hi=ehi: _fit(idx, lo, hi)["Gamma"])
        se_ec = jackknife_se(nb, lambda idx, lo=elo, hi=ehi: _fit(idx, lo, hi)["E_cut_keV"])
        fits[tag] = {
            "Gamma": f0["Gamma"], "se_Gamma": se_g,
            "E_cut_keV": f0["E_cut_keV"], "se_E_cut_keV": se_ec,
            "rel_rms_fit": f0["rel_rms_fit"],
        }

    def _rms_ratio(idx):
        dn = dN_batch[idx].sum(axis=0)
        nt = Ntot_batch[idx].sum(axis=0)
        r2 = np.sum(dn[m_2_10] * em[m_2_10]) / max(np.sum(nt[m_2_10] * em[m_2_10]), 1e-30)
        r10 = np.sum(dn[m_10_20] * em[m_10_20]) / max(np.sum(nt[m_10_20] * em[m_10_20]), 1e-30)
        return float(r10 / max(abs(r2), 1e-12))

    rms_r = _rms_ratio(all_idx)
    se_rms_r = jackknife_se(nb, _rms_ratio)

    def _soft_hard_ratio(idx):
        dn = dN_batch[idx].sum(axis=0)
        return float(np.sum(dn[m_soft] * em[m_soft]) / max(abs(np.sum(dn[m_hard] * em[m_hard])), 1e-30))

    sh_ratio = _soft_hard_ratio(all_idx)
    se_sh_ratio = jackknife_se(nb, _soft_hard_ratio)

    e_piv = find_pivot_energy_kev(em, dN_tot)
    if np.isfinite(e_piv):
        pivs = [find_pivot_energy_kev(em, dN_batch[np.delete(all_idx, b)].sum(axis=0)) for b in range(nb)]
        se_piv = float(np.sqrt((nb - 1.0) / nb * np.sum((np.array(pivs) - np.mean(pivs)) ** 2))) if all(np.isfinite(pivs)) else float("nan")
    else:
        se_piv = float("nan")

    lag_val = float(lag_fn(all_idx))
    se_lag = jackknife_se(nb, lag_fn)

    # Net signed photon-count change in broad 0.3-10 keV vs hard 3-25 keV reference bands (normalized by |dN|_{2-25})
    m_03_10 = (em >= 0.3) & (em < 10.0)
    m_3_25 = (em >= 3.0) & (em < 25.0)
    m_norm = (em >= 2.0) & (em <= 25.0)
    dn_abs_norm = max(float(np.sum(np.abs(dN_tot[m_norm]))), 1e-30)
    ref_cnt_03_10 = float(np.sum(dN_tot[m_03_10]) / dn_abs_norm)
    ref_cnt_3_25 = float(np.sum(dN_tot[m_3_25]) / dn_abs_norm)

    # Normalize signed E^2 C(E) by positive-band integral over [2, 25] keV for clean visual overlay
    norm_fac = max(float(np.sum(np.maximum(dN_tot[m_norm], 0.0) * em[m_norm])), 1e-30)
    e2c_signed = (em * em * (dN_tot / dE)) / norm_fac
    # Batch jackknife SE per energy bin for signed E^2 C(E)
    e2c_b = np.zeros((nb, len(em)))
    for b in range(nb):
        idx = np.delete(all_idx, b)
        dn_j = dN_batch[idx].sum(axis=0)
        nf_j = max(float(np.sum(np.maximum(dn_j[m_norm], 0.0) * em[m_norm])), 1e-30)
        e2c_b[b] = (em * em * (dn_j / dE)) / nf_j
    se_e2c = np.sqrt((nb - 1.0) / nb * np.sum((e2c_b - np.mean(e2c_b, axis=0, keepdims=True)) ** 2, axis=0))

    res = {
        "Gamma_cov_2_22": fits["2_22"]["Gamma"], "se_Gamma_cov_2_22": fits["2_22"]["se_Gamma"],
        "E_cut_cov_2_22_keV": fits["2_22"]["E_cut_keV"], "se_E_cut_cov_2_22_keV": fits["2_22"]["se_E_cut_keV"],
        "rel_rms_fit_2_22": fits["2_22"]["rel_rms_fit"],
        "Gamma_cov_3_22": fits["3_22"]["Gamma"], "se_Gamma_cov_3_22": fits["3_22"]["se_Gamma"],
        "E_cut_cov_3_22_keV": fits["3_22"]["E_cut_keV"], "se_E_cut_cov_3_22_keV": fits["3_22"]["se_E_cut_keV"],
        "rel_rms_fit_3_22": fits["3_22"]["rel_rms_fit"],
        "Gamma_cov_4_22": fits["4_22"]["Gamma"], "se_Gamma_cov_4_22": fits["4_22"]["se_Gamma"],
        "E_cut_cov_4_22_keV": fits["4_22"]["E_cut_keV"], "se_E_cut_cov_4_22_keV": fits["4_22"]["se_E_cut_keV"],
        "rel_rms_fit_4_22": fits["4_22"]["rel_rms_fit"],
        "RMS_ratio_10_20_over_2_10": rms_r, "se_RMS_ratio": se_rms_r,
        "signed_soft_0p5_1p5_to_hard_10_22": sh_ratio, "se_signed_soft_to_hard": se_sh_ratio,
        "ref_band_0p3_10_count_sign_norm": ref_cnt_03_10,
        "ref_band_3_25_count_sign_norm": ref_cnt_3_25,
        "pivot_energy_keV": None if not np.isfinite(e_piv) else e_piv,
        "se_pivot_energy_keV": None if not np.isfinite(se_piv) else se_piv,
        "hard_minus_soft_delay_rin_c": lag_val, "se_hard_minus_soft_delay_rin_c": se_lag,
        "E2Cov_signed_norm": e2c_signed.tolist(),
        "se_E2Cov_signed_norm": se_e2c.tolist(),
    }
    if lag_4_10_fn is not None:
        res["hard_minus_4_10_delay_rin_c"] = float(lag_4_10_fn(all_idx))
        res["se_hard_minus_4_10_delay_rin_c"] = jackknife_se(nb, lag_4_10_fn)
    return res


def run_all():
    t_start = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    E_seed = np.geomspace(0.3, 40.0, 240)

    print("================ PART 0: LIMITING-CASE VERIFICATION & CONVERGENCE (+1 BEYOND) ================")
    v_col = verify_accretion_column_module()
    print(f"Module 1 (Becker-Wolff): ST err={v_col['sunyaev_titarchuk_rel_err']:.2e}, Whittaker med/max err={v_col['whittaker_med_rel_err']:.2e}/{v_col['whittaker_max_rel_err']:.2e}, ColdBulk err={v_col['cold_bulk_rel_err']:.2e}, PhotonCons={v_col['photon_cons_err_max']:.2e}")
    for r in v_col["grid_convergence"]:
        print(f"  BW Grid N_x={r['n_x']:3d}: Gamma={r['Gamma']:.4f}, E_cut={r['E_cut_keV']:.3f} keV, f_10_30={r['f_10_30_frac']:.5f}")

    # Module 2 Limiting Case 1: Static isothermal sphere (tau=5.0, Te=10 keV)
    e_sp, h_sp, nsc_sp = verify_static_sphere_mc(300000, tau_s=5.0, Te_keV=10.0, E0_keV=0.05, seed=42)
    em_sp = np.sqrt(e_sp[:-1] * e_sp[1:]); N_sp = h_sp / np.diff(e_sp)
    m_sp = (em_sp > 0.35) & (em_sp < 4.5) & (N_sp > 0)
    gam_sp_mc = -float(np.polyfit(np.log(em_sp[m_sp]), np.log(N_sp[m_sp]), 1)[0])
    beta_sph = (np.pi ** 2) / (3.0 * ((5.0 + 2.0 / 3.0) ** 2))
    gam_sp_exact = float(np.sqrt(2.25 + beta_sph * (510.99895 / 10.0)) - 0.5)
    print(f"Module 2 Test 1 (Static Sphere tau=5, Te=10 keV): <N_sc>={nsc_sp:.2f}, MC Gamma={gam_sp_mc:.4f} vs ST-Sphere={gam_sp_exact:.4f} (rel diff {abs(gam_sp_mc-gam_sp_exact)/gam_sp_exact:.3f})")

    # Module 2 Limiting Case 2: Cold wind Compton recoil (tau=4.0, Te=0.01 keV, E0=10 keV)
    e_rc, h_rc, nsc_rc = verify_static_sphere_mc(150000, tau_s=4.0, Te_keV=0.01, E0_keV=10.0, seed=43)
    em_rc = np.sqrt(e_rc[:-1] * e_rc[1:])
    invE_mc = float(np.sum(h_rc / em_rc) / max(np.sum(h_rc), 1e-30))
    invE_ana = 1.0 / 10.0 + nsc_rc / 510.99895
    print(f"Module 2 Test 2 (Cold Recoil tau=4, E0=10 keV): <N_sc>={nsc_rc:.2f}, <1/E_out>={invE_mc:.5f} vs analytic {invE_ana:.5f} keV^-1 (rel diff {abs(invE_mc-invE_ana)/invE_ana:.3f})")

    # Build calibrated seed spectra for Model A & Model B
    N_soft, cdf_soft = make_diskpbb_cdf(E_seed, T_in=0.35, p=0.75)
    N_hot, cdf_hot = make_diskpbb_cdf(E_seed, T_in=1.65, p=0.60)
    N_col, cdf_col = make_bw_column_cdf(E_seed, T_e=3.5, y_th=1.35, beta_bulk=1.0, x_seed=0.25, f_bb=0.30)
    col_fit = fit_cutoffpl_params(E_seed, N_col, 3.0, 25.0)
    print(f"Calibrated Becker-Wolff PULX Column: Gamma={col_fit['Gamma']:.3f}, E_cut={col_fit['E_cut_keV']:.2f} keV (Walton+18 target: 0.50, 8.1 keV)")

    # Module 2 Limiting Case 3: Zero-wind unocculted column (exact 0 scatters, 0 delay)
    ee0, sp0, bsp0, _, mdel0, mnsc0, dw0, bdel0, bspc0 = run_funnel_mc(
        400000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.0, 0.0, 1.0,
        theta_f_deg=25.0, tau_wall=0.0, tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.0, seed=10
    )
    sm0 = summarize_funnel_run(ee0, sp0, bsp0, mdel0, mnsc0, dw0, bdel0, bspc0)
    print(f"Module 2 Test 3 (Zero-wind column): face/graz/edge PF_3-25 = {100*sm0['inclinations']['face_on']['PF_3_25']:.2f}/{100*sm0['inclinations']['grazing']['PF_3_25']:.2f}/{100*sm0['inclinations']['high_inc']['PF_3_25']:.2f}%, nsc={sm0['inclinations']['grazing']['mean_nsc_10_25']:.4f}, delay={sm0['inclinations']['grazing']['mean_delay_10_25']:.4f}")

    # Module 2 MC Convergence Table (+1 size beyond 1.2e6: test 1e5, 4e5, 1.2e6, 2.4e6)
    print("\n--- Module 2 MC Convergence (Model B non-PULX: w_col=0.10, tau_wall=2.5, grazing) ---")
    mc_conv = []
    for nph in [100000, 400000, 1200000, 2400000]:
        tc = time.time()
        ee, sp, bsp, _, mdel, mnsc, dw, bdel, bspc = run_funnel_mc(
            nph, E_seed, cdf_soft, cdf_hot, cdf_col, 0.48, 0.42, 0.10,
            theta_f_deg=25.0, tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
            tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.02, seed=20
        )
        sm = summarize_funnel_run(ee, sp, bsp, mdel, mnsc, dw, bdel, bspc)
        gr = sm["inclinations"]["grazing"]
        row = {
            "n_photons": nph,
            "f_10_25": gr["f_10_25_frac"], "se_f_10_25": gr["se_f_10_25_frac"],
            "PF_3_25": gr["PF_3_25"], "se_PF_3_25": gr["se_PF_3_25"],
            "PF_03_10": gr["PF_03_10"], "se_PF_03_10": gr["se_PF_03_10"],
            "Gamma_10_25": gr["Gamma_10_25"], "mean_nsc_10_25": gr["mean_nsc_10_25"],
            "time_s": round(time.time() - tc, 2),
        }
        mc_conv.append(row)
        print(f"  N={nph:7d}: f_10_25={100*row['f_10_25']:.3f}+/-{100*row['se_f_10_25']:.3f}%, PF_3_25={100*row['PF_3_25']:.2f}+/-{100*row['se_PF_3_25']:.2f}%, Gamma_hi={row['Gamma_10_25']:.3f} ({row['time_s']}s)")

    # ================= PART 2 (RUN FIRST TO REUSE HIGH-STAT MODEL B RUNS AT tau_w=0, 2.5, 6.0) =================
    print("\n================ PART 2: HIDDEN-PULSAR WINDOW (MULTI-BAND PF) & >15 keV COLLAPSE ================")
    tau_grid = [0.0, 1.0, 2.5, 4.0, 6.0, 9.0, 12.0]
    hidden_window = []
    F15_ref = {}
    saved_B = {}
    for tau_w in tau_grid:
        ee, sp, bsp, _, md, mn, dw, bdel, bspc = run_funnel_mc(
            2400000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.48, 0.42, 0.10,
            theta_f_deg=25.0, tau_wall=tau_w, T_wall_keV=0.5, beta_wall=0.20,
            tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.02, seed=200 + int(tau_w * 10)
        )
        sm = summarize_funnel_run(ee, sp, bsp, md, mn, dw, bdel, bspc)
        if tau_w in (0.0, 2.5, 6.0):
            saved_B[tau_w] = (ee, sp, bdel, sm)
        row = {"tau_wall": tau_w, "inclinations": {}}
        for iname in ["face_on", "grazing", "high_inc"]:
            d = sm["inclinations"][iname]
            if tau_w == 0.0:
                F15_ref[iname] = max(d["F_15_30"], 1e-30)
            surv_15 = d["F_15_30"] / F15_ref[iname]
            row["inclinations"][iname] = {
                "PF_03_10": d["PF_03_10"], "se_PF_03_10": d["se_PF_03_10"],
                "PF_2_10": d["PF_2_10"], "se_PF_2_10": d["se_PF_2_10"],
                "PF_3_25": d["PF_3_25"], "se_PF_3_25": d["se_PF_3_25"],
                "PF_10_25": d["PF_10_25"], "se_PF_10_25": d["se_PF_10_25"],
                "PF_cnt_03_10": d["PF_cnt_03_10"], "se_PF_cnt_03_10": d["se_PF_cnt_03_10"],
                "PF_cnt_2_10": d["PF_cnt_2_10"], "se_PF_cnt_2_10": d["se_PF_cnt_2_10"],
                "PF_cnt_3_25": d["PF_cnt_3_25"], "se_PF_cnt_3_25": d["se_PF_cnt_3_25"],
                "PF_cnt_10_25": d["PF_cnt_10_25"], "se_PF_cnt_10_25": d["se_PF_cnt_10_25"],
                "f_10_25": d["f_10_25_frac"], "se_f_10_25": d["se_f_10_25_frac"],
                "Fcol_over_Ftot": d["orig_frac_all"][2],
                "F15_survival": surv_15, "Gamma_10_25": d["Gamma_10_25"],
                "E_cut_3_25": d["E_cut_3_25"], "mean_nsc_10_25": d["mean_nsc_10_25"],
                "F_2_10": d["F_2_10"], "F_10_25": d["F_10_25"], "F_15_30": d["F_15_30"],
            }
        hidden_window.append(row)
        f = row["inclinations"]["face_on"]; g = row["inclinations"]["grazing"]; e = row["inclinations"]["high_inc"]
        print(f"  tau_w={tau_w:4.1f} | face: E-PF={100*f['PF_03_10']:4.1f}/{100*f['PF_2_10']:4.1f}/{100*f['PF_3_25']:4.1f}% (Cnt={100*f['PF_cnt_03_10']:3.1f}/{100*f['PF_cnt_3_25']:4.1f}%) S15={f['F15_survival']:.2f} | graz: E-PF={100*g['PF_03_10']:4.1f}/{100*g['PF_2_10']:4.1f}/{100*g['PF_3_25']:4.1f}% (Cnt={100*g['PF_cnt_03_10']:3.1f}/{100*g['PF_cnt_3_25']:4.1f}%) S15={g['F15_survival']:.2f} | high: {100*e['PF_3_25']:4.1f}% S15={e['F15_survival']:.3f}")

    # Magnetic obliquity sensitivity at tau_wall = 6.0 and 9.0 (alpha_mag = 30 and 75 deg vs fiducial 55 deg)
    obliquity_sens = []
    for tw_o in [6.0, 9.0]:
        for alp_o in [30.0, 75.0]:
            ee_o, sp_o, bsp_o, _, md_o, mn_o, dw_o, bdel_o, bspc_o = run_funnel_mc(
                2400000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.48, 0.42, 0.10,
                theta_f_deg=25.0, tau_wall=tw_o, T_wall_keV=0.5, beta_wall=0.20,
                tau_cor=0.0, alpha_mag_deg=alp_o, beam_aniso=0.85, omega_rin_over_c=0.02, seed=600 + int(tw_o * 10) + int(alp_o)
            )
            sm_o = summarize_funnel_run(ee_o, sp_o, bsp_o, md_o, mn_o, dw_o, bdel_o, bspc_o)
            row_o = {"tau_wall": tw_o, "alpha_mag_deg": alp_o, "inclinations": {}}
            for iname in ["face_on", "grazing"]:
                d = sm_o["inclinations"][iname]
                row_o["inclinations"][iname] = {
                    "PF_03_10": d["PF_03_10"], "se_PF_03_10": d["se_PF_03_10"],
                    "PF_2_10": d["PF_2_10"], "se_PF_2_10": d["se_PF_2_10"],
                    "PF_3_25": d["PF_3_25"], "se_PF_3_25": d["se_PF_3_25"],
                    "PF_cnt_03_10": d["PF_cnt_03_10"], "PF_cnt_3_25": d["PF_cnt_3_25"],
                }
            obliquity_sens.append(row_o)
            fo = row_o["inclinations"]["face_on"]; go = row_o["inclinations"]["grazing"]
            print(f"  Obliquity alpha={alp_o:2.0f} deg, tau_w={tw_o:.1f}: face PF(0.3-10/2-10/3-25)={100*fo['PF_03_10']:.1f}/{100*fo['PF_2_10']:.1f}/{100*fo['PF_3_25']:.1f}% | graz={100*go['PF_03_10']:.1f}/{100*go['PF_2_10']:.1f}/{100*go['PF_3_25']:.1f}%")

    # Zero-spin-smearing check (omega * r_in / c = 0.0 at tau_w = 6.0, 9.0 -> pure angular isotropization + disk dilution!)
    zero_spin_check = []
    for tw_z in [6.0, 9.0]:
        ee_z, sp_z, bsp_z, _, md_z, mn_z, dw_z, bdel_z, bspc_z = run_funnel_mc(
            2400000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.48, 0.42, 0.10,
            theta_f_deg=25.0, tau_wall=tw_z, T_wall_keV=0.5, beta_wall=0.20,
            tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.0, seed=800 + int(tw_z * 10)
        )
        sm_z = summarize_funnel_run(ee_z, sp_z, bsp_z, md_z, mn_z, dw_z, bdel_z, bspc_z)
        row_z = {"tau_wall": tw_z, "omega_rin_over_c": 0.0, "inclinations": {}}
        for iname in ["face_on", "grazing"]:
            d = sm_z["inclinations"][iname]
            row_z["inclinations"][iname] = {
                "PF_03_10": d["PF_03_10"], "se_PF_03_10": d["se_PF_03_10"],
                "PF_2_10": d["PF_2_10"], "se_PF_2_10": d["se_PF_2_10"],
                "PF_3_25": d["PF_3_25"], "se_PF_3_25": d["se_PF_3_25"],
            }
        zero_spin_check.append(row_z)
        fz = row_z["inclinations"]["face_on"]; gz = row_z["inclinations"]["grazing"]
        print(f"  Zero-spin-smearing check (omega=0, tau_w={tw_z:.1f}): face PF={100*fz['PF_03_10']:.1f}/{100*fz['PF_2_10']:.1f}/{100*fz['PF_3_25']:.1f}% | graz={100*gz['PF_03_10']:.1f}/{100*gz['PF_2_10']:.1f}/{100*gz['PF_3_25']:.1f}%")

    # PULX-like high-column-fraction comparison (w_col=0.35 -> F_col/F_tot ~ 0.76-0.80)
    pulx_comp = []
    for tw_p in [0.0, 2.5, 6.0]:
        ee_p, sp_p, bsp_p, _, md_p, mn_p, dw_p, bdel_p, bspc_p = run_funnel_mc(
            1200000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.35, 0.30, 0.35,
            theta_f_deg=25.0, tau_wall=tw_p, T_wall_keV=0.5, beta_wall=0.20,
            tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.02, seed=260 + int(tw_p * 10)
        )
        sm_p = summarize_funnel_run(ee_p, sp_p, bsp_p, md_p, mn_p, dw_p, bdel_p, bspc_p)
        gp = sm_p["inclinations"]["grazing"]
        pulx_comp.append({
            "tau_wall": tw_p,
            "graz_PF_03_10": gp["PF_03_10"], "se_graz_PF_03_10": gp["se_PF_03_10"],
            "graz_PF_2_10": gp["PF_2_10"], "se_graz_PF_2_10": gp["se_PF_2_10"],
            "graz_PF_3_25": gp["PF_3_25"], "se_graz_PF_3_25": gp["se_PF_3_25"],
            "graz_PF_cnt_3_25": gp["PF_cnt_3_25"],
            "graz_Fcol_Ftot": gp["orig_frac_all"][2], "graz_f10": gp["f_10_25_frac"],
        })
    print("  PULX high-column comparison (grazing PF_3-25 / PF_0.3-10 / Fcol/Ftot):", [(r["tau_wall"], round(100*r["graz_PF_3_25"],1), round(100*r["graz_PF_03_10"],1), round(r["graz_Fcol_Ftot"],2)) for r in pulx_comp])

    ee_warm, sp_warm, bsp_warm, _, md_w, mn_w, dw_w, bdel_w, bspc_w = run_funnel_mc(
        2400000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.48, 0.42, 0.10,
        theta_f_deg=25.0, tau_wall=6.0, T_wall_keV=1.2, beta_wall=0.20,
        tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.02, seed=299
    )
    sm_warm = summarize_funnel_run(ee_warm, sp_warm, bsp_warm, md_w, mn_w, dw_w, bdel_w, bspc_w)
    warm_sens = {
        iname: {
            "PF_03_10": sm_warm["inclinations"][iname]["PF_03_10"],
            "PF_2_10": sm_warm["inclinations"][iname]["PF_2_10"],
            "PF_3_25": sm_warm["inclinations"][iname]["PF_3_25"],
            "se_PF_3_25": sm_warm["inclinations"][iname]["se_PF_3_25"],
            "f_10_25": sm_warm["inclinations"][iname]["f_10_25_frac"],
            "F15_survival": sm_warm["inclinations"][iname]["F_15_30"] / F15_ref[iname],
        } for iname in ["face_on", "grazing", "high_inc"]
    }
    print(f"  Warm-wall check (tau_w=6, T_wall=1.2 keV): high-inc PF_3-25={100*warm_sens['high_inc']['PF_3_25']:.2f}%, f10={100*warm_sens['high_inc']['f_10_25']:.2f}%, S15={warm_sens['high_inc']['F15_survival']:.3f}")

    # ================= PART 1: EXACT STATIC SPECTRAL DEGENERACY (MODEL A vs MODEL B vs WALTON+18) =================
    print("\n================ PART 1: STATIC SPECTRAL DEGENERACY (Model A vs Model B) ================")
    # Model A baseline (tau_cor=3.8): 9.6M photons (8 independent batches of 1.2M photons each!)
    eeA, spA, bspA, tmA, mdA, mnA, dwA, bdelA, bspcA = run_funnel_mc(
        9600000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.45, 0.55, 0.0,
        theta_f_deg=25.0, tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
        r_cor=6.0, tau_cor=3.8, T_cor_keV=14.0, beta_cor=0.22, seed=101
    )
    smA = summarize_funnel_run(eeA, spA, bspA, mdA, mnA, dwA, bdelA, bspcA)

    # Reuse high-statistics (2.4M) Model B at tau_wall=2.5 for exact cross-section consistency
    eeB, spB, bdelB, smB = saved_B[2.5]
    eeB6, spB6, bdelB6, smB6 = saved_B[6.0]
    eeB0, spB0, bdelB0, smB0 = saved_B[0.0]

    em_st = np.array(smA["E_mid_keV"])
    m_nu = (em_st >= 3.0) & (em_st <= 25.0)
    specA_g = np.array(smA["inclinations"]["grazing"]["E2N_E"])
    specB_g = np.array(smB["inclinations"]["grazing"]["E2N_E"])
    sc_AB = float(np.dot(specA_g[m_nu], specB_g[m_nu]) / np.dot(specB_g[m_nu], specB_g[m_nu]))
    rms_AB = float(np.sqrt(np.mean(((specA_g[m_nu] - sc_AB * specB_g[m_nu]) / (specA_g[m_nu] + 1e-30)) ** 2)))
    print(f"  Model A (grazing, 9.6M): f_10_25={100*smA['inclinations']['grazing']['f_10_25_frac']:.2f}%, Gamma_hi={smA['inclinations']['grazing']['Gamma_10_25']:.2f}, E_cut={smA['inclinations']['grazing']['E_cut_3_25']:.2f} keV")
    print(f"  Model B (grazing, 2.4M): f_10_25={100*smB['inclinations']['grazing']['f_10_25_frac']:.2f}%, Fcol/Ftot={smB['inclinations']['grazing']['orig_frac_all'][2]:.2f}, Gamma_hi={smB['inclinations']['grazing']['Gamma_10_25']:.2f}, E_cut={smB['inclinations']['grazing']['E_cut_3_25']:.2f} keV, PF_3_25={100*smB['inclinations']['grazing']['PF_3_25']:.2f}%")
    print(f"  3-25 keV static degeneracy RMS fractional residual (Model A vs Model B): {100*rms_AB:.2f}%")

    # ================= PART 3: MULTI-EPOCH VARIABILITY TRACKS (FIXED LAB OBSERVER i in [20, 32] deg) =================
    print("\n================ PART 3: MULTI-EPOCH VARIABILITY TRACKS (NGC 1313 X-1 & HOLMBERG IX X-1) ================")
    mdot_steps = [1.0, 1.5, 2.2, 3.2, 4.5]
    tracks = {"A1_mdot_cooling_funnel": [], "A2_precession_funnel": [], "B1_mdot_wind_occult_col": [], "B2_mdot_unocculted_col": []}

    for k, md_r in enumerate(mdot_steps):
        th_f = max(14.0, 34.0 * (md_r ** -0.45))
        tw = 1.5 * (md_r ** 1.05)
        Tc = 16.0 * (md_r ** -0.40)
        tauc = 3.8 * (md_r ** -0.05)
        L_scale = 1.0 + 1.30 * np.log(md_r)
        _, cs = make_diskpbb_cdf(E_seed, T_in=0.38 * (md_r ** -0.12), p=0.75)
        _, ch = make_diskpbb_cdf(E_seed, T_in=1.75 * (md_r ** -0.12), p=0.60)
        ee, sp, bsp, _, md, mn, dw, bdel, bspc = run_funnel_mc(
            600000, E_seed, cs, ch, cdf_col, 0.45, 0.55, 0.0,
            theta_f_deg=th_f, tau_wall=tw, T_wall_keV=0.5, beta_wall=0.20,
            r_cor=6.0, tau_cor=tauc, T_cor_keV=Tc, beta_cor=0.22,
            inc_deg_1=20.0, inc_deg_2=32.0, seed=310 + k
        )
        sm = summarize_funnel_run(ee, sp, bsp, md, mn, dw, bdel, bspc)
        d = sm["inclinations"]["grazing"]
        tracks["A1_mdot_cooling_funnel"].append({
            "mdot_rel": md_r, "theta_f_deg": th_f, "tau_wall": tw, "T_cor_keV": Tc,
            "F_2_10": L_scale * d["F_2_10"], "F_10_25": L_scale * d["F_10_25"], "F_15_30": L_scale * d["F_15_30"],
            "f_10_25": d["f_10_25_frac"], "Gamma_10_25": d["Gamma_10_25"],
        })

    for iname, i_deg in [("face_on", 12.0), ("grazing", 25.0), ("high_inc", 45.0)]:
        d = smA["inclinations"][iname]
        tracks["A2_precession_funnel"].append({
            "inc_label": iname, "inc_deg": i_deg,
            "F_2_10": d["F_2_10"], "F_10_25": d["F_10_25"], "F_15_30": d["F_15_30"],
            "f_10_25": d["f_10_25_frac"], "Gamma_10_25": d["Gamma_10_25"],
        })

    for k, md_r in enumerate(mdot_steps):
        th_f = max(14.0, 34.0 * (md_r ** -0.45))
        tw = 1.2 * (md_r ** 1.35)
        L_disk = 0.90 * (md_r ** 0.95)
        L_col = 0.10
        L_tot = L_disk + L_col
        w_c = L_col / L_tot
        w_s = 0.53 * (1.0 - w_c); w_h = 0.47 * (1.0 - w_c)
        _, cs = make_diskpbb_cdf(E_seed, T_in=0.35, p=0.75)
        _, ch = make_diskpbb_cdf(E_seed, T_in=1.65 * (md_r ** -0.08), p=0.65)
        ee, sp, bsp, _, md, mn, dw, bdel, bspc = run_funnel_mc(
            600000, E_seed, cs, ch, cdf_col, w_s, w_h, w_c,
            theta_f_deg=th_f, tau_wall=tw, T_wall_keV=0.5, beta_wall=0.20,
            tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.02,
            inc_deg_1=20.0, inc_deg_2=32.0, seed=330 + k
        )
        sm = summarize_funnel_run(ee, sp, bsp, md, mn, dw, bdel, bspc)
        d = sm["inclinations"]["grazing"]
        tracks["B1_mdot_wind_occult_col"].append({
            "mdot_rel": md_r, "theta_f_deg": th_f, "tau_wall": tw,
            "F_2_10": L_tot * d["F_2_10"], "F_10_25": L_tot * d["F_10_25"], "F_15_30": L_tot * d["F_15_30"],
            "f_10_25": d["f_10_25_frac"], "PF_3_25": d["PF_3_25"], "Gamma_10_25": d["Gamma_10_25"],
        })

    for k, md_r in enumerate([1.0, 2.0, 3.5]):
        L_tot = md_r
        ee, sp, bsp, _, md, mn, dw, bdel, bspc = run_funnel_mc(
            500000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.35, 0.30, 0.35,
            theta_f_deg=35.0, tau_wall=1.0, T_wall_keV=0.5, beta_wall=0.20,
            tau_cor=0.0, alpha_mag_deg=55.0, beam_aniso=0.85, omega_rin_over_c=0.02,
            inc_deg_1=20.0, inc_deg_2=35.0, seed=350 + k
        )
        sm = summarize_funnel_run(ee, sp, bsp, md, mn, dw, bdel, bspc)
        d = sm["inclinations"]["face_on"]
        tracks["B2_mdot_unocculted_col"].append({
            "mdot_rel": md_r, "F_2_10": L_tot * d["F_2_10"], "F_10_25": L_tot * d["F_10_25"],
            "F_15_30": L_tot * d["F_15_30"], "f_10_25": d["f_10_25_frac"], "PF_3_25": d["PF_3_25"],
        })

    track_stats = {}
    for tk, pts in tracks.items():
        f2 = np.array([p["F_2_10"] for p in pts])
        f10 = np.array([p["F_10_25"] for p in pts])
        f15 = np.array([p["F_15_30"] for p in pts])
        slope = float(np.polyfit(np.log(f2), np.log(f10), 1)[0])
        slope_pre = float(np.polyfit(np.log(f2[:3]), np.log(f10[:3]), 1)[0]) if len(pts) >= 4 else slope
        drop_15 = float(f15[-1] / f15[0])
        swing_2_10 = float(np.max(f2) / np.min(f2))
        swing_10_25 = float(np.max(f10) / np.min(f10))
        track_stats[tk] = {
            "alpha_hard_all": slope, "alpha_hard_pre_occult": slope_pre,
            "swing_2_10": swing_2_10, "swing_10_25": swing_10_25, "F15_end_over_start": drop_15,
        }
        print(f"  Track [{tk:25s}]: alpha_hard(pre/all)={slope_pre:+.2f}/{slope:+.2f} | swing 2-10={swing_2_10:.2f}x, 10-25={swing_10_25:.2f}x | F15(end/start)={drop_15:.3f}")

    # ================= PART 4: SHORT-TIMESCALE COVARIANCE SPECTRUM & LAG DISCRIMINANT =================
    print("\n================ PART 4: SHORT-TIMESCALE COVARIANCE SPECTRUM & LAG DISCRIMINANT ================")
    # Perturbed Model A run (tau_cor = 4.8): 9.6M photons (8 independent batches of 1.2M photons each!)
    eeA2, spA2, bspA2, _, mdA2, mnA2, dwA2, bdelA2, bspcA2 = run_funnel_mc(
        9600000, E_seed, cdf_soft, cdf_hot, cdf_col, 0.45, 0.55, 0.0,
        theta_f_deg=25.0, tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
        r_cor=6.0, tau_cor=4.8, T_cor_keV=14.0, beta_cor=0.22, seed=105
    )
    smA2 = summarize_funnel_run(eeA2, spA2, bspA2, mdA2, mnA2, dwA2, bdelA2, bspcA2)

    # Exact Woodcock score-function differential MC at tau_cor = 3.8 (12.0M photons, 16 batches) for exact causal IRF lag & dN/d(ln tau_c)!
    ee_irf, N0_irf, D0_irf, M0_irf, M1_irf, dD_irf, psi_irf = run_corona_tau_irf_mc(
        12000000, E_seed, cdf_soft, cdf_hot, 0.45, 0.55,
        theta_f_deg=25.0, tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
        r_cor=6.0, tau_cor=3.8, T_cor_keV=14.0, beta_cor=0.22, seed=109
    )

    em_c = np.array(smA["E_mid_keV"])
    dE_c = np.array(smA["dE_keV"])
    m_2_10 = (em_c >= 2.0) & (em_c < 10.0)
    m_4_10 = (em_c >= 4.0) & (em_c < 10.0)
    m_10_25 = (em_c >= 10.0) & (em_c < 25.0)
    nb = 8

    # First: explicitly quantify single-pair (N=1.2e6 per state) seed-to-seed scatter across the 8 independent 1.2M batches!
    cA1_b = spA[:, 1, :, :].sum(axis=1)   # (8, 32), each batch = 1.2e6 photons
    cA2_b = spA2[:, 1, :, :].sum(axis=1)  # (8, 32), each batch = 1.2e6 photons
    dA1_b = bdelA[:, 1, :, :].sum(axis=1) # (8, 32)
    dA2_b = bdelA2[:, 1, :, :].sum(axis=1)
    single_1p2M_gam_abs = []
    single_1p2M_gam_pos = []
    single_1p2M_lag_dN = []
    for b in range(nb):
        diff_b = cA2_b[b] - cA1_b[b]
        single_1p2M_gam_abs.append(fit_cutoffpl_params(em_c, np.abs(diff_b) / dE_c, 2.0, 22.0)["Gamma"])
        single_1p2M_gam_pos.append(fit_cutoffpl_params(em_c, np.maximum(diff_b, 0.0) / dE_c, 2.0, 22.0)["Gamma"])
        dD_b = dA2_b[b] - dA1_b[b]
        single_1p2M_lag_dN.append(float(dD_b[m_10_25].sum() / diff_b[m_10_25].sum() - dD_b[m_2_10].sum() / diff_b[m_2_10].sum()))
    batch_1p2M_diag = {
        "n_photons_per_batch": 1200000,
        "n_independent_pairs": nb,
        "Gamma_2_22_abs_per_pair": single_1p2M_gam_abs,
        "Gamma_2_22_abs_min": float(np.min(single_1p2M_gam_abs)),
        "Gamma_2_22_abs_max": float(np.max(single_1p2M_gam_abs)),
        "Gamma_2_22_abs_mean": float(np.mean(single_1p2M_gam_abs)),
        "Gamma_2_22_abs_std": float(np.std(single_1p2M_gam_abs, ddof=1)),
        "Gamma_2_22_signed_pos_min": float(np.min(single_1p2M_gam_pos)),
        "Gamma_2_22_signed_pos_max": float(np.max(single_1p2M_gam_pos)),
        "Gamma_2_22_signed_pos_std": float(np.std(single_1p2M_gam_pos, ddof=1)),
        "lag_dD_dN_per_pair": single_1p2M_lag_dN,
    }
    print(f"  Single-pair (N=1.2M) scatter check (8 independent pairs): Gamma_abs in [{batch_1p2M_diag['Gamma_2_22_abs_min']:+.2f}, {batch_1p2M_diag['Gamma_2_22_abs_max']:+.2f}] (SD={batch_1p2M_diag['Gamma_2_22_abs_std']:.2f}); Gamma_pos in [{batch_1p2M_diag['Gamma_2_22_signed_pos_min']:+.2f}, {batch_1p2M_diag['Gamma_2_22_signed_pos_max']:+.2f}] (SD={batch_1p2M_diag['Gamma_2_22_signed_pos_std']:.2f})")

    cov_results = {}

    # 1. Model A: Hot-disk seed fluctuations (orig=1, additive positive IRF -> lag = <t_ex>_10-25 - <t_ex>_2-10)
    cov_results["ModelA_seed_fluct"] = analyze_covariance_component(
        em_c, dE_c, spA[:, 1, 1, :], cA1_b,
        lag_fn=lambda idx: (
            bdelA[idx, 1, 1, :][:, m_10_25].sum() / spA[idx, 1, 1, :][:, m_10_25].sum()
            - bdelA[idx, 1, 1, :][:, m_2_10].sum() / spA[idx, 1, 1, :][:, m_2_10].sum()
        ),
        lag_4_10_fn=lambda idx: (
            bdelA[idx, 1, 1, :][:, m_10_25].sum() / spA[idx, 1, 1, :][:, m_10_25].sum()
            - bdelA[idx, 1, 1, :][:, m_4_10].sum() / spA[idx, 1, 1, :][:, m_4_10].sum()
        ),
    )

    # 2. Model A: Coronal optical-depth finite-difference (tau_cor: 3.8 -> 4.8, 9.6M photons per state)
    dN_tau_b = cA2_b - cA1_b
    dD_tau_b = dA2_b - dA1_b
    cov_tau_fd = analyze_covariance_component(
        em_c, dE_c, dN_tau_b, cA1_b,
        lag_fn=lambda idx: (
            dD_tau_b[idx][:, m_10_25].sum() / dN_tau_b[idx][:, m_10_25].sum()
            - dD_tau_b[idx][:, m_2_10].sum() / dN_tau_b[idx][:, m_2_10].sum()
        ),
        lag_4_10_fn=lambda idx: (
            dD_tau_b[idx][:, m_10_25].sum() / dN_tau_b[idx][:, m_10_25].sum()
            - dD_tau_b[idx][:, m_4_10].sum() / dN_tau_b[idx][:, m_4_10].sum()
        ),
    )
    # Also attach the perturbed-run static mean delay differences explicitly (so all lag definitions are documented!)
    cov_tau_fd["lag_definition"] = "count_change_weighted_DeltaD_over_DeltaN"
    cov_tau_fd["lag_perturbed_run_mean_all_rin_c"] = smA2["inclinations"]["grazing"]["lag_all_10_25_minus_2_10"]
    cov_tau_fd["se_lag_perturbed_run_mean_all_rin_c"] = smA2["inclinations"]["grazing"]["se_lag_all_10_25_minus_2_10"]
    cov_tau_fd["lag_perturbed_run_mean_hot_rin_c"] = smA2["inclinations"]["grazing"]["lag_orig_10_25_minus_2_10"][1]
    cov_tau_fd["se_lag_perturbed_run_mean_hot_rin_c"] = smA2["inclinations"]["grazing"]["se_lag_orig_10_25_minus_2_10"][1]
    cov_tau_fd["lag_unperturbed_run_mean_all_rin_c"] = smA["inclinations"]["grazing"]["lag_all_10_25_minus_2_10"]
    cov_tau_fd["se_lag_unperturbed_run_mean_all_rin_c"] = smA["inclinations"]["grazing"]["se_lag_all_10_25_minus_2_10"]
    # Explicit 4-level N_gamma convergence table (1.2M, 2.4M, 4.8M, 9.6M/state) from cumulative subsets of the 8 independent batches!
    fd_n_conv = []
    for k_grp in [1, 2, 4, 8]:
        n_grp = nb // k_grp
        g2_vals = []
        g4_vals = []
        lag_vals = []
        for g in range(n_grp):
            sl = slice(g * k_grp, (g + 1) * k_grp)
            dn_g = dN_tau_b[sl].sum(axis=0)
            dd_g = dD_tau_b[sl].sum(axis=0)
            g2_vals.append(fit_cutoffpl_params(em_c, np.maximum(dn_g, 0.0) / dE_c, 2.0, 22.0)["Gamma"])
            g4_vals.append(fit_cutoffpl_params(em_c, np.maximum(dn_g, 0.0) / dE_c, 4.0, 22.0)["Gamma"])
            lag_vals.append(float(dd_g[m_10_25].sum() / dn_g[m_10_25].sum() - dd_g[m_2_10].sum() / dn_g[m_2_10].sum()))
        if k_grp < nb:
            se_g2_k = float(np.std(g2_vals, ddof=1))
            se_g4_k = float(np.std(g4_vals, ddof=1))
            se_lag_k = float(np.std(lag_vals, ddof=1))
            val_g2_k = float(np.mean(g2_vals))
            val_g4_k = float(np.mean(g4_vals))
            val_lag_k = float(np.mean(lag_vals))
        else:
            val_g2_k = cov_tau_fd["Gamma_cov_2_22"]; se_g2_k = cov_tau_fd["se_Gamma_cov_2_22"]
            val_g4_k = cov_tau_fd["Gamma_cov_4_22"]; se_g4_k = cov_tau_fd["se_Gamma_cov_4_22"]
            val_lag_k = cov_tau_fd["hard_minus_soft_delay_rin_c"]; se_lag_k = cov_tau_fd["se_hard_minus_soft_delay_rin_c"]
        fd_n_conv.append({
            "n_photons_per_state": k_grp * 1200000, "n_groups": n_grp,
            "Gamma_2_22": val_g2_k, "se_or_sd_Gamma_2_22": se_g2_k,
            "Gamma_4_22": val_g4_k, "se_or_sd_Gamma_4_22": se_g4_k,
            "lag_dD_dN": val_lag_k, "se_or_sd_lag_dD_dN": se_lag_k,
        })
    cov_tau_fd["n_photon_convergence"] = fd_n_conv
    cov_tau_fd["single_pair_1p2M_scatter"] = batch_1p2M_diag
    cov_results["ModelA_corona_tau_fluct"] = cov_tau_fd

    # 3. Model A: Exact infinitesimal coronal optical-depth causal impulse response (Woodcock score function, tau_c=3.8, 12M, 16 batches)
    nb_irf = M0_irf.shape[0]
    M0_g = M0_irf[:, 1, :]
    M1_g = M1_irf[:, 1, :]
    dD_g = dD_irf[:, 1, :]
    N0_g = N0_irf[:, 1, :]
    cov_tau_irf = analyze_covariance_component(
        em_c, dE_c, M0_g, N0_g,
        lag_fn=lambda idx: (
            M1_g[idx][:, m_10_25].sum() / M0_g[idx][:, m_10_25].sum()
            - M1_g[idx][:, m_2_10].sum() / M0_g[idx][:, m_2_10].sum()
        ),
        lag_4_10_fn=lambda idx: (
            M1_g[idx][:, m_10_25].sum() / M0_g[idx][:, m_10_25].sum()
            - M1_g[idx][:, m_4_10].sum() / M0_g[idx][:, m_4_10].sum()
        ),
    )
    cov_tau_irf["lag_definition"] = "exact_causal_IRF_centroid_M1_over_M0"
    cov_tau_irf["n_batches"] = nb_irf
    cov_tau_irf["tau_irf_2_10_rin_c"] = float(M1_g[:, m_2_10].sum() / M0_g[:, m_2_10].sum())
    cov_tau_irf["tau_irf_10_25_rin_c"] = float(M1_g[:, m_10_25].sum() / M0_g[:, m_10_25].sum())
    cov_tau_irf["lag_infinitesimal_dD_dN_rin_c"] = float(
        dD_g[:, m_10_25].sum() / M0_g[:, m_10_25].sum() - dD_g[:, m_2_10].sum() / M0_g[:, m_2_10].sum()
    )
    cov_tau_irf["se_lag_infinitesimal_dD_dN_rin_c"] = jackknife_se(
        nb_irf, lambda idx: dD_g[idx][:, m_10_25].sum() / M0_g[idx][:, m_10_25].sum() - dD_g[idx][:, m_2_10].sum() / M0_g[idx][:, m_2_10].sum()
    )
    # Save coarse 5-unit binned time-resolved IRF Psi(t_arr), Fourier cross-spectrum lags, & inclination IRF lags
    psi_binned = []
    for b in range(24):
        t_lo = -10 + 5 * b
        psi_binned.append({
            "t_lo": t_lo, "t_hi": t_lo + 5,
            "psi_0p3_1p5": float(psi_irf[1, 0, 5*b:5*b+5].sum()),
            "psi_2_10": float(psi_irf[1, 1, 5*b:5*b+5].sum()),
            "psi_10_25": float(psi_irf[1, 2, 5*b:5*b+5].sum()),
        })
    cov_tau_irf["causal_irf_time_profile"] = psi_binned
    t_fine = np.arange(120, dtype=np.float64) - 9.5
    psi_s_fine = psi_irf[1, 1, :]
    psi_h_fine = psi_irf[1, 2, :]
    cov_tau_irf["fourier_lag_vs_omega"] = [
        {
            "omega_c_over_rin": float(w),
            "lag_rin_c": float(-np.angle(np.sum(psi_h_fine * np.exp(-1j * w * t_fine)) * np.conj(np.sum(psi_s_fine * np.exp(-1j * w * t_fine)))) / w),
        }
        for w in [0.001, 0.005, 0.01, 0.02, 0.05, 0.10]
    ]
    inc_irf_lags = {}
    for ii, iname in enumerate(["face_on", "grazing", "high_inc"]):
        M0_i = M0_irf[:, ii, :]; M1_i = M1_irf[:, ii, :]
        l_i = float(M1_i[:, m_10_25].sum() / M0_i[:, m_10_25].sum() - M1_i[:, m_2_10].sum() / M0_i[:, m_2_10].sum())
        se_i = jackknife_se(nb_irf, lambda idx, m0=M0_i, m1=M1_i: m1[idx][:, m_10_25].sum() / m0[idx][:, m_10_25].sum() - m1[idx][:, m_2_10].sum() / m0[idx][:, m_2_10].sum())
        inc_irf_lags[iname] = {"lag_rin_c": l_i, "se_lag_rin_c": se_i}
    cov_tau_irf["inclination_irf_lags"] = inc_irf_lags

    # Physical decomposition of causal IRF lag & soft-band pivot across bare corona, thick wall, higher tau_c, & cooler T_c (3M photons each, 16 batches)
    irf_param_decomp = [
        {
            "label": "Fiducial (tau_w=2.5, Tc=14, tauc=3.8)", "tau_wall": 2.5, "T_cor_keV": 14.0, "tau_cor": 3.8, "n_photons": 12000000,
            "Gamma_2_22": cov_tau_irf["Gamma_cov_2_22"], "se_Gamma_2_22": cov_tau_irf["se_Gamma_cov_2_22"],
            "Gamma_4_22": cov_tau_irf["Gamma_cov_4_22"], "se_Gamma_4_22": cov_tau_irf["se_Gamma_cov_4_22"],
            "pivot_energy_keV": cov_tau_irf["pivot_energy_keV"],
            "signed_soft_to_hard": cov_tau_irf["signed_soft_0p5_1p5_to_hard_10_22"], "se_signed_soft_to_hard": cov_tau_irf["se_signed_soft_to_hard"],
            "lag_2_10": cov_tau_irf["hard_minus_soft_delay_rin_c"], "se_lag_2_10": cov_tau_irf["se_hard_minus_soft_delay_rin_c"],
            "lag_4_10": cov_tau_irf["hard_minus_4_10_delay_rin_c"], "se_lag_4_10": cov_tau_irf["se_hard_minus_4_10_delay_rin_c"],
        }
    ]
    for idx_d, (lbl_d, tw_d, Tc_d, tc_d) in enumerate([
        ("Bare corona (tau_w=0, Tc=14, tauc=3.8)",   0.0, 14.0, 3.8),
        ("Thick wall (tau_w=6.0, Tc=14, tauc=3.8)",  6.0, 14.0, 3.8),
        ("Higher tauc (tau_w=2.5, Tc=14, tauc=5.0)", 2.5, 14.0, 5.0),
        ("Cooler cor (tau_w=2.5, Tc=10, tauc=3.8)",  2.5, 10.0, 3.8),
    ]):
        _, N0_d, _, M0_d, M1_d, _, _ = run_corona_tau_irf_mc(
            3000000, E_seed, cdf_soft, cdf_hot, 0.45, 0.55,
            theta_f_deg=25.0, tau_wall=tw_d, T_wall_keV=0.5, beta_wall=0.20,
            r_cor=6.0, tau_cor=tc_d, T_cor_keV=Tc_d, beta_cor=0.22, seed=410 + idx_d
        )
        cv_d = analyze_covariance_component(
            em_c, dE_c, M0_d[:, 1, :], N0_d[:, 1, :],
            lag_fn=lambda idx, m0=M0_d[:, 1, :], m1=M1_d[:, 1, :]: m1[idx][:, m_10_25].sum() / m0[idx][:, m_10_25].sum() - m1[idx][:, m_2_10].sum() / m0[idx][:, m_2_10].sum(),
            lag_4_10_fn=lambda idx, m0=M0_d[:, 1, :], m1=M1_d[:, 1, :]: m1[idx][:, m_10_25].sum() / m0[idx][:, m_10_25].sum() - m1[idx][:, m_4_10].sum() / m0[idx][:, m_4_10].sum(),
        )
        irf_param_decomp.append({
            "label": lbl_d, "tau_wall": tw_d, "T_cor_keV": Tc_d, "tau_cor": tc_d, "n_photons": 3000000,
            "Gamma_2_22": cv_d["Gamma_cov_2_22"], "se_Gamma_2_22": cv_d["se_Gamma_cov_2_22"],
            "Gamma_4_22": cv_d["Gamma_cov_4_22"], "se_Gamma_4_22": cv_d["se_Gamma_cov_4_22"],
            "pivot_energy_keV": cv_d["pivot_energy_keV"],
            "signed_soft_to_hard": cv_d["signed_soft_0p5_1p5_to_hard_10_22"], "se_signed_soft_to_hard": cv_d["se_signed_soft_to_hard"],
            "lag_2_10": cv_d["hard_minus_soft_delay_rin_c"], "se_lag_2_10": cv_d["se_hard_minus_soft_delay_rin_c"],
            "lag_4_10": cv_d["hard_minus_4_10_delay_rin_c"], "se_lag_4_10": cv_d["se_hard_minus_4_10_delay_rin_c"],
        })
        print(f"    (IRF decomp [{lbl_d:40s}]: Gam2={cv_d['Gamma_cov_2_22']:+.2f}+/-{cv_d['se_Gamma_cov_2_22']:.2f}, Gam4={cv_d['Gamma_cov_4_22']:+.2f}+/-{cv_d['se_Gamma_cov_4_22']:.2f}, Epiv={cv_d['pivot_energy_keV']:.2f}, sh={cv_d['signed_soft_0p5_1p5_to_hard_10_22']:+.3f}, lag={cv_d['hard_minus_soft_delay_rin_c']:+.2f}+/-{cv_d['se_hard_minus_soft_delay_rin_c']:.2f})")
    cov_tau_irf["parameter_decomposition"] = irf_param_decomp

    # Independent direct coupled-branching time-dependent pulse verification (dt=2.0, dtau=0.8, 4M photons)
    M0_dp, M1_dp = verify_corona_tau_irf_direct_pulse(
        4000000, E_seed, cdf_soft, cdf_hot, 0.45,
        theta_f_deg=25.0, tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
        r_cor=6.0, tau0=3.8, dtau=0.8, dt_pulse=2.0, T_cor_keV=14.0, beta_cor=0.22, seed=777
    )
    m0_dp = M0_dp.sum(axis=0); m1_dp = M1_dp.sum(axis=0)
    dp_lag = float(m1_dp[2] / m0_dp[2] - m1_dp[1] / m0_dp[1])
    dp_se = jackknife_se(nb, lambda idx: M1_dp[idx, 2].sum() / M0_dp[idx, 2].sum() - M1_dp[idx, 1].sum() / M0_dp[idx, 1].sum())
    cov_tau_irf["direct_pulse_verification"] = {
        "tau0": 3.8, "dtau": 0.8, "dt_pulse": 2.0, "n_photons": 4000000,
        "M0_bands_0p3_1p5_2_10_10_25": m0_dp.tolist(),
        "tau_2_10_rin_c": float(m1_dp[1] / m0_dp[1]),
        "tau_10_25_rin_c": float(m1_dp[2] / m0_dp[2]),
        "lag_rin_c": dp_lag, "se_lag_rin_c": dp_se,
    }
    print(f"    (Direct pulse verification dt=2, dtau=0.8: M0={m0_dp.tolist()}, tau_2-10={m1_dp[1]/m0_dp[1]:+.2f}, tau_10-25={m1_dp[2]/m0_dp[2]:+.2f}, lag={dp_lag:+.2f}+/-{dp_se:.2f})")
    print(f"    (IRF lags across inclinations: face={inc_irf_lags['face_on']['lag_rin_c']:+.2f}+/-{inc_irf_lags['face_on']['se_lag_rin_c']:.2f}, graz={inc_irf_lags['grazing']['lag_rin_c']:+.2f}+/-{inc_irf_lags['grazing']['se_lag_rin_c']:.2f}, high={inc_irf_lags['high_inc']['lag_rin_c']:+.2f}+/-{inc_irf_lags['high_inc']['se_lag_rin_c']:.2f})")
    cov_results["ModelA_corona_tau_irf"] = cov_tau_irf

    # 4. Model B: Wind-scattered & unocculted NS accretion column fluctuations (orig=2, 2.4M photons each!)
    for label, sp_use, bdel_use in [
        ("ModelB_col_fluct_tau2p5", spB, bdelB),
        ("ModelB_col_fluct_tau6", spB6, bdelB6),
        ("ModelB_col_fluct_tau0", spB0, bdelB0),
    ]:
        cov_results[label] = analyze_covariance_component(
            em_c, dE_c, sp_use[:, 1, 2, :], sp_use[:, 1, :, :].sum(axis=1),
            lag_fn=lambda idx, bd=bdel_use, spu=sp_use: (
                bd[idx, 1, 2, :][:, m_10_25].sum() / spu[idx, 1, 2, :][:, m_10_25].sum()
                - bd[idx, 1, 2, :][:, m_2_10].sum() / spu[idx, 1, 2, :][:, m_2_10].sum()
            ),
            lag_4_10_fn=lambda idx, bd=bdel_use, spu=sp_use: (
                bd[idx, 1, 2, :][:, m_10_25].sum() / spu[idx, 1, 2, :][:, m_10_25].sum()
                - bd[idx, 1, 2, :][:, m_4_10].sum() / spu[idx, 1, 2, :][:, m_4_10].sum()
            ),
        )

    for label, cv in cov_results.items():
        piv_str = f"E_piv={cv['pivot_energy_keV']:.2f}+/-{cv['se_pivot_energy_keV']:.2f}" if cv["pivot_energy_keV"] is not None else "no pivot"
        print(f"  [{label:25s}]: Gam(2-22)={cv['Gamma_cov_2_22']:+.2f}+/-{cv['se_Gamma_cov_2_22']:.2f} (Ec={cv['E_cut_cov_2_22_keV']:.2f}), Gam(4-22)={cv['Gamma_cov_4_22']:+.2f}+/-{cv['se_Gamma_cov_4_22']:.2f} (Ec={cv['E_cut_cov_4_22_keV']:.2f}) | RMS_r={cv['RMS_ratio_10_20_over_2_10']:.2f} | soft/hard={cv['signed_soft_0p5_1p5_to_hard_10_22']:+.3f} ({piv_str}) | lag={cv['hard_minus_soft_delay_rin_c']:+.2f}+/-{cv['se_hard_minus_soft_delay_rin_c']:.2f}")
    print(f"    (Perturbed tau_c=4.8 static mean delay: all={cov_tau_fd['lag_perturbed_run_mean_all_rin_c']:+.2f}+/-{cov_tau_fd['se_lag_perturbed_run_mean_all_rin_c']:.2f}, hot={cov_tau_fd['lag_perturbed_run_mean_hot_rin_c']:+.2f}+/-{cov_tau_fd['se_lag_perturbed_run_mean_hot_rin_c']:.2f} r_in/c)")

    # ================= PART 5: VERBATIM PUBLISHED BROADBAND NUSTAR ULX BENCHMARK TABLE =================
    obs_benchmarks = [
        {"source": "NGC 5907 ULX1 (H)*", "ref": "Walton+18 (1803.04424 T4)", "pulsating": True, "Fcol_over_Ftot": 0.82, "PF_lim_or_obs": "Pulsating (PF~20%)", "var_behavior": "F_col rises 5.2x (L->H: 4.1->21.2)", "favored_mechanism": "Unocculted NS Accretion Column (Model B2, face-on, R_M ~ R_sp)"},
        {"source": "NGC 7793 P13*", "ref": "Walton+18 (1803.04424 T4)", "pulsating": True, "Fcol_over_Ftot": 0.59, "PF_lim_or_obs": "Pulsating (PF~20-40%)", "var_behavior": "Hard pulsed column dominates >10 keV", "favored_mechanism": "Unocculted NS Accretion Column (Model B2, face-on)"},
        {"source": "IC 342 X-2", "ref": "Walton+18 (1803.04424 T4)", "pulsating": False, "Fcol_over_Ftot": 0.76, "PF_lim_or_obs": "No pulsations yet", "var_behavior": "Only non-PULX with PULX-like Fcol/Ftot=0.76 & narrow inner disk (p>0.75)", "favored_mechanism": "Strongest Hidden-Column Candidate (Model B, requiring low magnetic obliquity or tau_w >= 6)"},
        {"source": "NGC 4190 ULX-1", "ref": "Combi+24 (2403.12300); Earnshaw+24 (2403.13973)", "pulsating": False, "Fcol_over_Ftot": 0.35, "PF_lim_or_obs": "<7% NICER (0.3-12 keV) / <18% NuSTAR (3-79 keV) (90% CL); 16%/35% (3sigma)", "var_behavior": "Hard covariance spectrum Gamma=0.4+/-0.5, E_cut=6+4/-2 keV", "favored_mechanism": "Open between Model B (hidden NS column in face-on tau_w>=6-12 or grazing tau_w>=9-12 band-matched window) and Model A coronal delta_tau_c fluctuations (both match hard covariance and predict negative linear-response lags; pure Model A seed fluctuations disfavored); testable via signed <1.6 keV covariance pivot"},
        {"source": "Holmberg IX X-1 (Archival L/M/H)", "ref": "Walton+18 (1803.04424 T4)", "pulsating": False, "Fcol_over_Ftot": 0.22, "PF_lim_or_obs": "No pulsations", "var_behavior": "F_col invariant (44.3, 43.4, 43.9) while F_tot doubles (91.6->199.5; alpha_hard ~ 0)", "favored_mechanism": "Saturated Hidden Column (Model B1 pre-occultation, alpha_pre=+0.02) favored over pure cooling funnel (Model A1, alpha_pre=-0.68); rules out precession (A2) & linear column (B2)"},
        {"source": "Holmberg IX X-1 (2024 Soft Collapse)", "ref": "Walton+25 (2409.12241)", "pulsating": False, "Fcol_over_Ftot": 0.05, "PF_lim_or_obs": "No pulsations", "var_behavior": "Bright soft state (T_in2=1.44-1.56 keV) + near-total collapse of >15 keV, then recovery", "favored_mechanism": "Wind-Wall Occultation + Compton Recoil Collapse (tau_w >= 6-12 suppresses >15 keV by 3.9-9.5x in Model B1, or 3.8x in cooling funnel Model A1) OR Propeller Shutdown (Model B)"},
        {"source": "NGC 1313 X-1", "ref": "Walton+18 (1803.04424); Walton+20 (1911.09622)", "pulsating": False, "Fcol_over_Ftot": 0.25, "PF_lim_or_obs": "No pulsations", "var_behavior": "10-40 keV varies <=1.5x (Gamma=3.2+/-0.1) despite >3x swings at 3 keV (|alpha_hard|<=0.37)", "favored_mechanism": "Saturated Wind-Scattered Column (Model B1, alpha_pre=+0.02) or weaker cooling funnel (Model A1); rules out pure precession (A2) & unocculted linear column (B2)"},
        {"source": "NGC 5055 ULX X-1", "ref": "Cruz-Sanchez+25 (2511.13686)", "pulsating": False, "Fcol_over_Ftot": 0.08, "PF_lim_or_obs": "<10% XMM (0.3-10 keV) / <32% NuSTAR", "var_behavior": "HUL state (L~2e40 erg/s), weak >10 keV tail requiring no extra nonthermal component", "favored_mechanism": "Supercritical Thermal/Warm Funnel (Model A, low T_c/tau_c) OR Optically Thick Wind-Occulted/Diluted Column (Model B at tau_w >= 9-12 or low F_col/F_tot)"},
        {"source": "Ho II X-1 / Circ ULX5 / N5204 X-1", "ref": "Walton+18 (1803.04424 T4)", "pulsating": False, "Fcol_over_Ftot": 0.20, "PF_lim_or_obs": "No pulsations", "var_behavior": "Moderate excess (Fcol/Ftot = 0.17-0.22); disk-dominated below 10 keV", "favored_mechanism": "Statically degenerate between Model A (supercritical funnel) and Model B (R_M << R_sp disk-diluted + wind-scattered column)"},
    ]

    # Kernel mathematical invariants check (KN continuity, MJ envelope slack, Lorentz unit-norm)
    kn_jump = abs(float(_kn_total_ratio(1e-3 + 1e-9) - _kn_total_ratio(1e-3 - 1e-9)))
    ts_mj = np.geomspace(1e-6, 1e3, 50000)
    mj_min_slack = float(np.min((1.0 + 1.25 * ts_mj + 0.25 * ts_mj * ts_mj) - (1.0 + ts_mj) * np.sqrt(1.0 + 0.5 * ts_mj)))
    max_knorm_err = 0.0
    for _ in range(2000):
        ex, ey, ez, g = _sample_lab_electron(14.0, 0.1, -0.1, 0.15)
        eo, kxo, kyo, kzo = _scatter_given_electron(10.0, 0.0, 0.0, 1.0, ex, ey, ez, g)
        max_knorm_err = max(max_knorm_err, abs(kxo * kxo + kyo * kyo + kzo * kzo - 1.0))

    results = {
        "limiting_cases": {
            "becker_wolff_module1": v_col,
            "kernel_invariants": {"kn_continuity_jump_1e3": kn_jump, "mj_envelope_min_slack": mj_min_slack, "max_k_norm_err": max_knorm_err},
            "static_sphere_tau5_Te10": {"mean_nsc": float(nsc_sp), "Gamma_mc": gam_sp_mc, "Gamma_ST_sphere": gam_sp_exact, "rel_diff": abs(gam_sp_mc - gam_sp_exact) / gam_sp_exact},
            "cold_recoil_tau4_E10": {"mean_nsc": float(nsc_rc), "invE_mc": invE_mc, "invE_analytic": invE_ana, "rel_diff": abs(invE_mc - invE_ana) / invE_ana},
            "zero_wind_column": {k: {"PF_3_25": sm0["inclinations"][k]["PF_3_25"], "se_PF_3_25": sm0["inclinations"][k]["se_PF_3_25"], "mean_nsc": sm0["inclinations"][k]["mean_nsc_10_25"], "mean_delay": sm0["inclinations"][k]["mean_delay_10_25"]} for k in ["face_on", "grazing", "high_inc"]},
            "calibrated_pulx_column": col_fit,
        },
        "mc_convergence": mc_conv,
        "part1_static_degeneracy": {
            "model_A": smA, "model_B": smB,
            "rms_frac_diff_3_25_grazing": rms_AB,
        },
        "part2_hidden_pulsar_window": hidden_window,
        "part2_obliquity_sensitivity": obliquity_sens,
        "part2_zero_spin_smearing_check": zero_spin_check,
        "part2_pulx_high_col_comparison": pulx_comp,
        "part2_warm_wall_sensitivity": warm_sens,
        "part3_variability_tracks": tracks,
        "part3_variability_stats": track_stats,
        "part4_covariance_discriminant": cov_results,
        "part5_observational_classification": obs_benchmarks,
    }
    out_json = os.path.join(OUT_DIR, "results_pc002300.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL PC-002300 COMPUTATIONS COMPLETED in {time.time() - t_start:.1f}s -> {out_json}")


if __name__ == "__main__":
    run_all()
