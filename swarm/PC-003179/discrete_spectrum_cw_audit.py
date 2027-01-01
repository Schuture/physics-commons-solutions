#!/usr/bin/env python3
"""
Exact Compound-Poisson Discrete-Source Free-Spectrum Likelihood + CNM 2026 +
Continuous-Wave (CW) Non-Detection + Soltan Joint Audit across Local BHMFs.
"""

import json
import math
from pathlib import Path
import numpy as np

from bhmf_catalog_and_benchmarks import (
    G_SI, C_SI, MSUN_SI, MPC_SI, F_YEAR_HZ, LN10,
    build_all_bhmfs, compute_bhmf_moments, pz_pq_moments,
    solve_lm24_phi1_phi2, gsmf_double_schechter_per_dex, convolve_to_bhmf,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"

H0_KM_S_MPC = 67.4
H0_SI = H0_KM_S_MPC * 1_000.0 / MPC_SI
OMEGA_M = 0.3
OMEGA_L = 0.7


def comoving_distance_mpc(z_arr):
    z_arr = np.asarray(z_arr, dtype=float)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    t = 0.5 * (nodes[None, :] + 1.0) * z_arr[:, None]
    Ez = np.sqrt(OMEGA_M * (1.0 + t)**3 + OMEGA_L)
    integral = 0.5 * z_arr * np.sum(weights[None, :] / Ez, axis=1)
    return (C_SI / H0_SI / MPC_SI) * integral


def compute_chirp_mass_function(log10_M_grid, phi_M_per_dex, q_kernel="LM24", n_q=64):
    if q_kernel == "eq":
        # Exact equal-mass q = 1 (eta = 1/4) chirp-mass function for self-consistent K-generation dry trees
        shift = -0.6 * math.log10(0.25)
        return log10_M_grid.copy(), np.interp(log10_M_grid + shift, log10_M_grid, phi_M_per_dex, left=0.0, right=0.0)
    q_nodes, q_w = np.polynomial.legendre.leggauss(n_q)
    q = 0.1 + 0.9 * 0.5 * (q_nodes + 1.0)
    wq = 0.9 * 0.5 * q_w
    pq = (q**2) if q_kernel == "LM24" else (1.0 / q)
    pq = pq / np.sum(wq * pq)
    eta = q / (1.0 + q)**2
    shift = -0.6 * np.log10(eta)
    log10_Mc = log10_M_grid.copy()
    phi_Mc = np.zeros_like(log10_Mc)
    for wi, sh in zip(wq * pq, shift):
        phi_Mc += wi * np.interp(log10_Mc + sh, log10_M_grid, phi_M_per_dex, left=0.0, right=0.0)
    return log10_Mc, phi_Mc


def build_redshift_grid(z_kernel="LM24", n_z=120, z_max=5.0):
    n1 = n_z // 2
    n2 = n_z - n1
    u1, w1 = np.polynomial.legendre.leggauss(n1)
    z1, wz1 = 0.25 * (u1 + 1.0), 0.25 * w1
    u2, w2 = np.polynomial.legendre.leggauss(n2)
    z2, wz2 = 0.5 + 0.5 * (z_max - 0.5) * (u2 + 1.0), 0.5 * (z_max - 0.5) * w2
    z = np.concatenate([z1, z2])
    wz = np.concatenate([wz1, wz2])
    pz = (z * np.exp(-((z / 0.5)**2))) if z_kernel == "LM24" else ((z**0.5) * np.exp(-z / 0.3))
    pz = pz / np.sum(wz * pz)
    return z, wz, pz, comoving_distance_mpc(z)


def compute_luminosity_function_dNdlog10h2(
    f_hz, T_obs_s, log10_Mc_grid, phi_Mc_per_dex,
    z_grid, wz, pz, chi_mpc, log10_h2_grid,
    tree_generations=1, eps_gw_eq=0.0, f_post=0.0, kappa=1.0,
):
    df = 1.0 / T_obs_s
    chi_m = chi_mpc * MPC_SI
    one_p_z = 1.0 + z_grid
    C_h = (32.0 / 5.0) * ((G_SI * MSUN_SI / C_SI**2)**(10.0 / 3.0)) * ((math.pi * f_hz / C_SI)**(4.0 / 3.0)) * (f_hz / df)
    log10_hs2_1Msun = np.log10(C_h) + (4.0 / 3.0) * np.log10(one_p_z) - 2.0 * np.log10(chi_m)
    C_vol = (df / f_hz) * 0.3 * (5.0 / (96.0 * math.pi**(8.0 / 3.0))) * ((G_SI * MSUN_SI / C_SI**3)**(-5.0 / 3.0)) * (f_hz**(-8.0 / 3.0)) * (4.0 * math.pi * C_SI / MPC_SI)
    vol_z_1Msun = C_vol * (one_p_z**(-5.0 / 3.0)) * (chi_mpc**2)

    log10_Mc_req = 0.3 * (log10_h2_grid[:, None] - log10_hs2_1Msun[None, :])
    Mc_m53 = 10.0**((-5.0 / 3.0) * log10_Mc_req)
    phi_eff = np.zeros_like(log10_Mc_req)
    base_scale = (1.0 - f_post) / (1.0 - eps_gw_eq)
    step_scale = kappa / (2.0 * (1.0 - eps_gw_eq))
    for k in range(tree_generations):
        mult = 2.0**k
        scale_k = base_scale * (step_scale**k)
        phi_eff += mult * np.interp(log10_Mc_req - math.log10(scale_k), log10_Mc_grid, phi_Mc_per_dex, left=0.0, right=0.0)
    return np.sum(phi_eff * Mc_m53 * (vol_z_1Msun * pz * wz)[None, :], axis=1)


def invert_compound_poisson_fft(log10_h2_grid, dNdlog10h2, n_fft=65536, max_x_factor=60.0, exact_direct=False):
    h2 = 10.0**log10_h2_grid
    h2_mean = float(np.trapezoid(h2 * dNdlog10h2, log10_h2_grid))
    h2_var = float(np.trapezoid((h2**2) * dNdlog10h2, log10_h2_grid))
    s = h2 / h2_mean
    dl = np.diff(log10_h2_grid)
    w_trap = np.zeros_like(log10_h2_grid)
    w_trap[0], w_trap[-1] = 0.5 * dl[0], 0.5 * dl[-1]
    w_trap[1:-1] = 0.5 * (dl[:-1] + dl[1:])
    nu_w = w_trap * dNdlog10h2
    keep = nu_w > 1e-18 * np.max(nu_w)
    s_k, nu_k = s[keep], nu_w[keep]

    Y_max = float(max_x_factor)
    dy = Y_max / n_fft
    omega = np.arange(n_fft // 2 + 1, dtype=float) * (2.0 * math.pi / Y_max)

    if exact_direct:
        re_u = np.zeros_like(omega)
        im_u = np.zeros_like(omega)
        for i0 in range(0, len(s_k), 256):
            sc, nc = s_k[i0:i0 + 256], nu_k[i0:i0 + 256]
            phase = omega[:, None] * sc[None, :]
            re_u += np.sum((-2.0 * (np.sin(0.5 * phase)**2)) * nc[None, :], axis=1)
            im_u += np.sum((-np.sin(phase)) * nc[None, :], axis=1)
        u_omega = re_u + 1j * im_u
    else:
        faint = s_k < 0.5 * dy
        in_grid = (s_k >= 0.5 * dy) & (s_k < Y_max - dy)
        above = s_k >= Y_max - dy
        mu_f = float(np.sum(nu_k[faint] * s_k[faint]))
        var_f = float(np.sum(nu_k[faint] * (s_k[faint]**2)))
        p_above = float(np.sum(nu_k[above]))
        grid_nu = np.zeros(n_fft, dtype=float)
        sg, ng = s_k[in_grid], nu_k[in_grid]
        pos = sg / dy
        idx0 = np.floor(pos).astype(np.int64)
        frac = pos - idx0
        np.add.at(grid_nu, idx0, ng * (1.0 - frac))
        np.add.at(grid_nu, idx0 + 1, ng * frac)
        u_omega = (np.fft.rfft(grid_nu) - float(np.sum(ng))) - 1j * omega * mu_f - 0.5 * (omega**2) * var_f - p_above

    pdf_y_pos = np.maximum((n_fft / Y_max) * np.fft.irfft(np.exp(u_omega), n=n_fft), 0.0)
    y_grid = np.arange(n_fft, dtype=float) * dy
    norm_area = float(np.trapezoid(pdf_y_pos, y_grid))
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pdf_y_pos[:-1] + pdf_y_pos[1:]) * dy)])
    q05, q16, q50, q84, q95 = np.interp([0.05, 0.16, 0.50, 0.84, 0.95], cdf, y_grid, right=Y_max)
    return {
        "y_grid": y_grid, "pdf_y": pdf_y_pos, "norm_area_raw": norm_area,
        "h2_mean": h2_mean, "h2_var": h2_var,
        "y_q05": float(q05), "y_q16": float(q16), "y_med": float(q50),
        "y_q84": float(q84), "y_q95": float(q95),
        "hc_mean": math.sqrt(h2_mean), "hc_med": math.sqrt(h2_mean * q50),
    }


def load_ng15_kde_dataset(subdir):
    base = DATA_DIR / subdir
    freqs = np.load(base / "freqs.npy")
    log10_rho = np.load(base / "log10rhogrid.npy")
    log_dens = np.load(base / "density.npy")[0]
    T_obs_s = 1.0 / freqs[0]
    pdfs = np.zeros_like(log_dens)
    for k in range(len(freqs)):
        pk = np.exp(log_dens[k] - np.max(log_dens[k]))
        pdfs[k] = pk / np.trapezoid(pk, log10_rho)
    return freqs, T_obs_s, log10_rho, pdfs


def eval_free_spectrum_likelihood(freqs, T_obs_s, log10_rho_grid, pdfs_rho, bin_pdfs_y, n_bins=14):
    logL_disc = 0.0
    logL_det = 0.0
    bin_logL = []
    for k in range(n_bins):
        fk = freqs[k]
        res = bin_pdfs_y[k]
        h2_mean = res["h2_mean"]
        conv = 12.0 * (math.pi**2) * (fk**3) * T_obs_s
        y_at_grid = ((10.0**(2.0 * log10_rho_grid)) * conv) / h2_mean
        Py = np.interp(y_at_grid, res["y_grid"], res["pdf_y"], left=0.0, right=0.0)
        p_model_log10rho = (2.0 * LN10) * y_at_grid * Py
        Lk = max(float(np.trapezoid(pdfs_rho[k] * p_model_log10rho, log10_rho_grid)), 1e-300)
        logL_disc += math.log(Lk)
        bin_logL.append(math.log(Lk))
        log10_rho_mean = 0.5 * math.log10(h2_mean / conv)
        Lk_det = max(float(np.interp(log10_rho_mean, log10_rho_grid, pdfs_rho[k], left=1e-300, right=1e-300)), 1e-300)
        logL_det += math.log(Lk_det)
    return {"logL_disc": logL_disc, "logL_det": logL_det, "delta_logL_disc_minus_det": logL_disc - logL_det, "bin_logL": bin_logL}


def compute_cw_expected_detections(
    log10_Mc_grid, phi_Mc_per_dex, z_grid, wz, pz, chi_mpc,
    f_cw_grid, h_ul_grid, tree_generations=1, eps_gw_eq=0.0, f_post=0.0, kappa=1.0,
):
    chi_m = chi_mpc * MPC_SI
    one_p_z = 1.0 + z_grid
    phi_tot = np.zeros_like(phi_Mc_per_dex)
    base_scale = (1.0 - f_post) / (1.0 - eps_gw_eq)
    step_scale = kappa / (2.0 * (1.0 - eps_gw_eq))
    for k in range(tree_generations):
        phi_tot += (2.0**k) * np.interp(log10_Mc_grid - math.log10(base_scale * (step_scale**k)), log10_Mc_grid, phi_Mc_per_dex, left=0.0, right=0.0)

    integrand_Mc = phi_tot * (10.0**((-5.0 / 3.0) * log10_Mc_grid))
    seg = 0.5 * (integrand_Mc[:-1] + integrand_Mc[1:]) * np.diff(log10_Mc_grid)
    I_tail = np.zeros_like(log10_Mc_grid)
    I_tail[:-1] = np.cumsum(seg[::-1])[::-1]

    C_h_cw = (8.0 / math.sqrt(10.0)) * ((G_SI * MSUN_SI / C_SI**2)**(5.0 / 3.0)) * ((math.pi / C_SI)**(2.0 / 3.0))
    C_h_cw_ng15 = 2.0 * ((G_SI * MSUN_SI / C_SI**2)**(5.0 / 3.0)) * ((math.pi / C_SI)**(2.0 / 3.0))
    C_vt = (5.0 / (96.0 * math.pi**(8.0 / 3.0))) * ((G_SI * MSUN_SI / C_SI**3)**(-5.0 / 3.0)) * (4.0 * math.pi * C_SI / MPC_SI)

    f_eval = np.geomspace(2.0e-9, 1.0e-7, 250)
    h_ul_eval = np.interp(np.log10(f_eval), np.log10(f_cw_grid), h_ul_grid)
    dNdlnf = np.zeros_like(f_eval)
    dNdlnf_ng15 = np.zeros_like(f_eval)
    z_single = np.geomspace(0.005, 3.0, 120)
    chi_s_mpc = comoving_distance_mpc(z_single)
    chi_s_m = chi_s_mpc * MPC_SI
    dNdlnf_zsingle = np.zeros((len(z_single), len(f_eval)))

    for jf, (fk, huk) in enumerate(zip(f_eval, h_ul_eval)):
        log10_Mc_min = 0.6 * np.log10(huk * chi_m / (C_h_cw * (one_p_z**(2.0 / 3.0)) * (fk**(2.0 / 3.0))))
        tail_z = np.interp(log10_Mc_min, log10_Mc_grid, I_tail, left=I_tail[0], right=0.0)
        dNdlnf[jf] = float(np.sum(wz * pz * C_vt * (fk**(-8.0 / 3.0)) * (one_p_z**(-5.0 / 3.0)) * (chi_mpc**2) * tail_z))

        log10_Mc_min_ng = 0.6 * np.log10(huk * chi_m / (C_h_cw_ng15 * (one_p_z**(2.0 / 3.0)) * (fk**(2.0 / 3.0))))
        tail_z_ng = np.interp(log10_Mc_min_ng, log10_Mc_grid, I_tail, left=I_tail[0], right=0.0)
        dNdlnf_ng15[jf] = float(np.sum(wz * pz * C_vt * (fk**(-8.0 / 3.0)) * (one_p_z**(-5.0 / 3.0)) * (chi_mpc**2) * tail_z_ng))

        log10_Mc_min_s = 0.6 * np.log10(huk * chi_s_m / (C_h_cw * ((1.0 + z_single)**(2.0 / 3.0)) * (fk**(2.0 / 3.0))))
        tail_s = np.interp(log10_Mc_min_s, log10_Mc_grid, I_tail, left=I_tail[0], right=0.0)
        dNdlnf_zsingle[:, jf] = C_vt * (fk**(-8.0 / 3.0)) * ((1.0 + z_single)**(-5.0 / 3.0)) * (chi_s_mpc**2) * tail_s

    N_det_fid = float(np.trapezoid(dNdlnf, np.log(f_eval)))
    N_det_ng15_conv = float(np.trapezoid(dNdlnf_ng15, np.log(f_eval)))
    N_tot_zsingle = np.trapezoid(dNdlnf_zsingle, np.log(f_eval), axis=1)
    imax_z = int(np.argmax(N_tot_zsingle))
    return {
        "N_det_fid": N_det_fid, "P_zero_fid": math.exp(-N_det_fid),
        "N_det_NG15_pref2": N_det_ng15_conv,
        "N_det_zmax": float(N_tot_zsingle[imax_z]), "z_opt_cw": float(z_single[imax_z]),
        "P_zero_zmax": math.exp(-float(N_tot_zsingle[imax_z])),
        "peak_f_nHz": float(f_eval[int(np.argmax(dNdlnf))] * 1e9),
    }


def validate_fft_against_mc(log10_h2, dNdlog10h2, fft_res, n_mc=100_000, seed=12345):
    rng = np.random.default_rng(seed)
    dl = np.diff(log10_h2)
    h2_mid = 10.0**(0.5 * (log10_h2[:-1] + log10_h2[1:]))
    lam_bin = 0.5 * (dNdlog10h2[:-1] + dNdlog10h2[1:]) * dl
    mask = lam_bin > 1e-12
    h2_m, lam_m = h2_mid[mask], lam_bin[mask]
    hi = lam_m > 5000.0
    lo = ~hi
    h2_draws = np.zeros(n_mc, dtype=float)
    if np.any(hi):
        h2_draws += rng.normal(float(np.sum(lam_m[hi] * h2_m[hi])), math.sqrt(float(np.sum(lam_m[hi] * (h2_m[hi]**2)))), size=n_mc)
    lo_idx = np.where(lo)[0]
    for i0 in range(0, len(lo_idx), 64):
        idx = lo_idx[i0:i0 + 64]
        counts = rng.poisson(lam_m[idx][:, None], size=(len(idx), n_mc))
        h2_draws += np.sum(counts * h2_m[idx][:, None], axis=0)
    y_mc = h2_draws / fft_res["h2_mean"]
    q05, q16, q50, q84, q95 = np.quantile(y_mc, [0.05, 0.16, 0.50, 0.84, 0.95])
    return {
        "mc_y_q05": float(q05), "fft_y_q05": fft_res["y_q05"],
        "mc_y_med": float(q50), "fft_y_med": fft_res["y_med"],
        "mc_y_q95": float(q95), "fft_y_q95": fft_res["y_q95"],
        "rel_err_med": abs(float(q50) - fft_res["y_med"]) / fft_res["y_med"],
    }


def run():
    f_pure, Tobs, rho_pure, pdf_pure = load_ng15_kde_dataset("ng15_hd_pure")
    f_hd, _, rho_hd, pdf_hd = load_ng15_kde_dataset("ng15_hd")
    f_dmgp, _, rho_dmgp, pdf_dmgp = load_ng15_kde_dataset("ng15_hd_dmgp")

    cw_data = np.load(DATA_DIR / "ng15_cw_curves.npz")
    f_cw, h_ul_dmx = cw_data["f_cw_hz"], cw_data["h_ul_dmx"]
    f_vol, vol_ratio = cw_data["f_vol_hz"], cw_data["vol_ratio_cnm_dmx"]
    vr_at_fcw = np.interp(np.log10(f_cw), np.log10(f_vol), vol_ratio, left=vol_ratio[0], right=vol_ratio[-1])
    h_ul_cnm = h_ul_dmx * (vr_at_fcw**(-1.0 / 3.0))

    log10_M, bhmfs = build_all_bhmfs(n_M=1800, log10_M_min=5.0, log10_M_max=12.5)
    z_lm, wz_lm, pz_lm, chi_lm = build_redshift_grid("LM24", n_z=120)
    z_sz, wz_sz, pz_sz, chi_sz = build_redshift_grid("SZQ24", n_z=120)
    log10_h2_grid = np.linspace(-46.0, -22.0, 1200)

    print("=== COMPOUND-POISSON FFT VALIDATION & CONVERGENCE ===")
    lMc_lm, phiMc_lm = compute_chirp_mass_function(log10_M, bhmfs["LM24_Comb+MM13"], q_kernel="LM24")
    moms = pz_pq_moments()
    st_lm = compute_bhmf_moments(log10_M, bhmfs["LM24_Comb+MM13"], moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
    for bidx in [1, 7]:
        fk = f_pure[bidx]
        dN = compute_luminosity_function_dNdlog10h2(fk, Tobs, lMc_lm, phiMc_lm, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid)
        hc_phinney = st_lm["A1_1yr"] * ((fk / F_YEAR_HZ)**(-2.0 / 3.0))
        for nfft in [16384, 32768, 65536, 131072]:
            res = invert_compound_poisson_fft(log10_h2_grid, dN, n_fft=nfft, max_x_factor=60.0)
            if nfft == 65536:
                mc_chk = validate_fft_against_mc(log10_h2_grid, dN, res, n_mc=100_000)
                dir_chk = invert_compound_poisson_fft(log10_h2_grid, dN, n_fft=32768, max_x_factor=60.0, exact_direct=True)
            print(f"  bin {bidx+1} ({fk*1e9:5.2f} nHz) N_FFT={nfft:6d}: hc_mean={res['hc_mean']:.5e} (Phinney={hc_phinney:.5e}, rel={abs(res['hc_mean']-hc_phinney)/hc_phinney:.2e}), y_med={res['y_med']:.5f}, y_q05={res['y_q05']:.5f}, y_q95={res['y_q95']:.5f}")
        print(f"    Direct-trig vs RFFT: rel={abs(dir_chk['y_med']-res['y_med'])/dir_chk['y_med']:.2e} | MC (100k): rel={mc_chk['rel_err_med']:.4f}")

    print("\n=== BENCHMARK: FIXED-GAMMA=13/3 AMPLITUDE ON REAL NG15 KDE FREE SPECTRA ===")
    A_scan = np.geomspace(1e-16, 1e-14, 1200)
    ref_pl = {}
    for dname, f_d, rho_d, pdf_d in [("NG15_HD_pure", f_pure, rho_pure, pdf_pure), ("NG15_HD_MPDP", f_hd, rho_hd, pdf_hd), ("NG15_HD_DMGP", f_dmgp, rho_dmgp, pdf_dmgp)]:
        for nb in [5, 14]:
            logL = np.zeros_like(A_scan)
            for k in range(nb):
                conv = 12.0 * (math.pi**2) * (f_d[k]**3) * Tobs
                lrho = 0.5 * np.log10((A_scan**2) * ((f_d[k] / F_YEAR_HZ)**(-4.0 / 3.0)) / conv)
                logL += np.log(np.maximum(np.interp(lrho, rho_d, pdf_d[k], left=1e-300, right=1e-300), 1e-300))
            post = np.exp(logL - np.max(logL))
            lA = np.log10(A_scan)
            post /= np.trapezoid(post, lA)
            cdf = np.concatenate([[0.0], np.cumsum(0.5 * (post[:-1] + post[1:]) * np.diff(lA))])
            q05, q50, q95 = 10.0**np.interp([0.05, 0.50, 0.95], cdf, lA)
            ref_pl[f"{dname}_{nb}f"] = {"A_med": float(q50), "A_q05": float(q05), "A_q95": float(q95), "max_logL": float(np.max(logL))}
            print(f"  {dname:14s} ({nb:2d}f): A_1yr = {q50*1e15:.2f} [{q05*1e15:.2f}, {q95*1e15:.2f}] x 10^-15, max_logL={np.max(logL):.3f}")

    print("\n=== FULL JOINT AUDIT ACROSS ALL LOCAL BHMFs ===")
    # Tuple: (label, base_name, q_kernel, z_kernel, K_gen, eps_gw, f_post, log10_M_cut)
    # log10_M_cut=None means uniform across all masses; float means mergers only for M >= 10^{log10_M_cut} (R=1 below)
    models_to_audit = [
        ("LM24_Comb+MM13", "LM24_Comb+MM13", "LM24", "LM24", 1, 0.0, 0.0, None),
        ("LM24_Comb+MM13_chi0_K1", "LM24_Comb+MM13", "LM24", "LM24", 1, 0.04827, 0.0, None),
        ("LM24_Comb+MM13_K10_eq_LM24pz", "LM24_Comb+MM13", "eq", "LM24", 10, 0.0, 0.0, None),
        ("LM24_Dyn+MM13", "LM24_Dyn+MM13", "LM24", "LM24", 1, 0.0, 0.0, None),
        ("LM24_SPS+MM13", "LM24_SPS+MM13", "LM24", "LM24", 1, 0.0, 0.0, None),
        ("B13+MM13", "B13+MM13", "LM24", "LM24", 1, 0.0, 0.0, None),
        ("DS15+MM13", "DS15+MM13", "LM24", "LM24", 1, 0.0, 0.0, None),
        ("Leja20+MM13", "Leja20+MM13", "LM24", "LM24", 1, 0.0, 0.0, None),
        ("B10+MM13_sig", "B10+MM13_sig", "SZQ24", "SZQ24", 1, 0.0, 0.0, None),
        ("B10+MM13_sig_K10_eq_chi0", "B10+MM13_sig", "eq", "SZQ24", 10, 0.04827, 0.0, None),
        ("B10+MM13_sig_K10_md_chi05", "B10+MM13_sig", "eq", "SZQ24", 10, 0.0696075, 0.0, 9.14),
        ("B10+KH13_sig", "B10+KH13_sig", "SZQ24", "SZQ24", 1, 0.0, 0.0, None),
        ("B10+KH13_sig_K10_eq_chi0", "B10+KH13_sig", "eq", "SZQ24", 10, 0.04827, 0.0, None),
        ("B10+KH13_sig_K10_md_chi0", "B10+KH13_sig", "eq", "SZQ24", 10, 0.04827, 0.0, 8.16),
        ("SZ25_sig_Re", "SZ25_sig_Re", "SZQ24", "SZQ24", 1, 0.0, 0.0, None),
        ("SZ25_sig_Re_K10_eq_chi05", "SZ25_sig_Re", "eq", "SZQ24", 10, 0.0696075, 0.0, None),
        ("B10+Shankar16_sig", "B10+Shankar16_sig", "SZQ24", "SZQ24", 1, 0.0, 0.0, None),
        ("LM24+Shankar16_Mstar", "LM24+Shankar16_Mstar", "LM24", "LM24", 1, 0.0, 0.0, None),
    ]
    audit_results = {}
    hdr = f"{'Model':29s} | {'A_mean':>6s} | {'med/mn@4':>8s} | {'med/mn@16':>9s} | {'dLL_HD5':>7s} | {'dLL_MP14':>8s} | {'dLL_DM14':>8s} | {'Ncw_DMX':>7s} | {'Ncw_CNM':>7s} | {'Ncw_NG15':>8s}"
    print(hdr)
    print("-" * len(hdr))
    for label, base_name, q_kern, z_kern, K_gen, egw, fpost, lM_cut in models_to_audit:
        phi_use = bhmfs[base_name] if lM_cut is None else np.where(log10_M >= lM_cut, bhmfs[base_name], 0.0)
        lMc, phiMc = compute_chirp_mass_function(log10_M, phi_use, q_kernel=q_kern)
        zg, wz, pz, chig = (z_lm, wz_lm, pz_lm, chi_lm) if z_kern == "LM24" else (z_sz, wz_sz, pz_sz, chi_sz)
        bin_pdfs = [
            invert_compound_poisson_fft(
                log10_h2_grid,
                compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc, phiMc, zg, wz, pz, chig, log10_h2_grid,
                                                       tree_generations=K_gen, eps_gw_eq=egw, f_post=fpost),
                n_fft=65536, max_x_factor=60.0
            )
            for k in range(14)
        ]
        A_mean = bin_pdfs[0]["hc_mean"] * ((f_pure[0] / F_YEAR_HZ)**(2.0 / 3.0))
        ll_hd5 = eval_free_spectrum_likelihood(f_pure, Tobs, rho_pure, pdf_pure, bin_pdfs, n_bins=5)
        ll_hd14 = eval_free_spectrum_likelihood(f_pure, Tobs, rho_pure, pdf_pure, bin_pdfs, n_bins=14)
        ll_mp14 = eval_free_spectrum_likelihood(f_hd, Tobs, rho_hd, pdf_hd, bin_pdfs, n_bins=14)
        ll_dm5 = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bin_pdfs, n_bins=5)
        ll_dm14 = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bin_pdfs, n_bins=14)
        dLL_hd5 = ll_hd5["logL_disc"] - ref_pl["NG15_HD_pure_5f"]["max_logL"]
        dLL_mp14 = ll_mp14["logL_disc"] - ref_pl["NG15_HD_MPDP_14f"]["max_logL"]
        dLL_dm14 = ll_dm14["logL_disc"] - ref_pl["NG15_HD_DMGP_14f"]["max_logL"]
        cw_dmx = compute_cw_expected_detections(lMc, phiMc, zg, wz, pz, chig, f_cw, h_ul_dmx, tree_generations=K_gen, eps_gw_eq=egw, f_post=fpost)
        cw_cnm = compute_cw_expected_detections(lMc, phiMc, zg, wz, pz, chig, f_cw, h_ul_cnm, tree_generations=K_gen, eps_gw_eq=egw, f_post=fpost)
        audit_results[label] = {
            "base_model": base_name, "q_kernel": q_kern, "z_kernel": z_kern, "K_gen": K_gen, "eps_gw": egw,
            "log10_M_cut": lM_cut,
            "A_mean_1yr": A_mean,
            "hc_med_over_mean_3.95nHz": math.sqrt(bin_pdfs[1]["y_med"]),
            "hc_med_over_mean_15.8nHz": math.sqrt(bin_pdfs[7]["y_med"]),
            "dLL_vs_PL": {"HD5": dLL_hd5, "HD14": ll_hd14["logL_disc"] - ref_pl["NG15_HD_pure_14f"]["max_logL"],
                          "MPDP14": dLL_mp14, "DMGP5": ll_dm5["logL_disc"] - ref_pl["NG15_HD_DMGP_5f"]["max_logL"], "DMGP14": dLL_dm14},
            "CW_DMX": cw_dmx, "CW_CNM": cw_cnm,
        }
        print(f"{label:29s} | {A_mean*1e15:6.3f} | {math.sqrt(bin_pdfs[1]['y_med']):8.4f} | {math.sqrt(bin_pdfs[7]['y_med']):9.4f} | {dLL_hd5:7.2f} | {dLL_mp14:8.2f} | {dLL_dm14:8.2f} | {cw_dmx['N_det_fid']:7.4f} | {cw_cnm['N_det_fid']:7.4f} | {cw_cnm['N_det_NG15_pref2']:8.4f}")

    print("\n=== LM24 TABLE B1 POSTERIOR PROPAGATION (400 draws) ===")
    rng = np.random.default_rng(20261226)
    n_draws = 400
    log10_Ms = np.linspace(8.5, 12.0, 400)
    lM_co = np.linspace(6.0, 12.5, 500)
    A1_d, rho_d, Nd_d, Nc_d, m2_d, m8_d, er_d = [], [], [], [], [], [], []
    u_agn_c2 = 4.81e5 / 9.0
    for j in range(n_draws):
        means, sigs = ([-2.01, -4.45, 1.08, -1.38, 11.34], [0.03, 0.09, 0.77, 0.04, 0.06]) if j % 2 == 0 else ([-2.01, -4.59, 0.84, -1.37, 11.31], [0.03, 0.11, 0.96, 0.04, 0.06])
        p = rng.normal(means, sigs)
        p1, p2 = solve_lm24_phi1_phi2(*p)
        gsmf = gsmf_double_schechter_per_dex(log10_Ms, p1, p2, p[2], p[3], p[4])
        a_sc, b_sc = rng.normal(8.46, 0.08), rng.normal(1.05, 0.11)
        phi_M = convolve_to_bhmf(lM_co, log10_Ms, gsmf, lambda x: a_sc + b_sc * (x - 11.0), 0.34)
        st = compute_bhmf_moments(lM_co, phi_M, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        lMc_j, phiMc_j = compute_chirp_mass_function(lM_co, phi_M, q_kernel="LM24", n_q=32)
        Nd_d.append(compute_cw_expected_detections(lMc_j, phiMc_j, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_dmx)["N_det_fid"])
        Nc_d.append(compute_cw_expected_detections(lMc_j, phiMc_j, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_cnm)["N_det_fid"])
        r2 = invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(f_pure[1], Tobs, lMc_j, phiMc_j, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid), n_fft=16384, max_x_factor=60.0)
        r8 = invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(f_pure[7], Tobs, lMc_j, phiMc_j, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid), n_fft=16384, max_x_factor=60.0)
        A1_d.append(st["A1_1yr"]); rho_d.append(st["rho_BH"])
        m2_d.append(math.sqrt(r2["y_med"])); m8_d.append(math.sqrt(r8["y_med"]))
        er_d.append(u_agn_c2 / (st["rho_BH"] + u_agn_c2))

    def qstat(arr):
        q05, q16, q50, q84, q95 = np.quantile(arr, [0.05, 0.16, 0.50, 0.84, 0.95])
        return {"q05": float(q05), "q16": float(q16), "med": float(q50), "q84": float(q84), "q95": float(q95)}

    lm24_post = {
        "n_draws": n_draws, "A1_1yr": qstat(A1_d), "rho_BH": qstat(rho_d),
        "Ncw_DMX": qstat(Nd_d), "Ncw_CNM": qstat(Nc_d),
        "frac_Ncw_CNM_gt_1": float(np.mean(np.array(Nc_d) >= 1.0)),
        "med_over_mean_3.95nHz": qstat(m2_d), "med_over_mean_15.8nHz": qstat(m8_d), "eps_r_req_K0": qstat(er_d),
    }
    print(f"  LM24 A1={lm24_post['A1_1yr']['med']*1e15:.3f} [{lm24_post['A1_1yr']['q05']*1e15:.3f},{lm24_post['A1_1yr']['q95']*1e15:.3f}]e-15, "
          f"rho={lm24_post['rho_BH']['med']/1e6:.3f}e6, Ncw_CNM={lm24_post['Ncw_CNM']['med']:.4f} [{lm24_post['Ncw_CNM']['q05']:.4f},{lm24_post['Ncw_CNM']['q95']:.4f}], eps_r={lm24_post['eps_r_req_K0']['med']:.4f}")

    print("\n=== 2D JOINT COMPATIBILITY MAP IN (rho_BH, log10 M_peak^GW) ===")
    base_phi = bhmfs["B10+MM13_sig"]
    base_st = compute_bhmf_moments(log10_M, base_phi, moms["SZQ24"]["z_mom"], moms["SZQ24"]["eta_mom"])
    base_rho, base_lMpk = base_st["rho_BH"], base_st["log10_Mpeak_GW"]

    log10_Rrho_grid = np.linspace(-0.4, 1.4, 25)
    log10_Mpk_grid = np.linspace(8.7, 11.1, 25)
    grid_ll_hd5 = np.zeros((25, 25))
    grid_ll_mp14 = np.zeros((25, 25))
    grid_ll_dm14 = np.zeros((25, 25))
    grid_Ncw_dmx = np.zeros((25, 25))
    grid_Ncw_cnm = np.zeros((25, 25))
    grid_A_mean = np.zeros((25, 25))

    for jM, lMpk in enumerate(log10_Mpk_grid):
        phi_shift = np.interp(log10_M - (lMpk - base_lMpk), log10_M, base_phi, left=0.0, right=0.0)
        rho_shift = float(np.trapezoid(phi_shift * (10.0**log10_M), log10_M))
        phi_unit = phi_shift * (base_rho / rho_shift)
        lMc_u, phiMc_u = compute_chirp_mass_function(log10_M, phi_unit, q_kernel="LM24", n_q=32)
        dN_unit_bins = [compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc_u, phiMc_u, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid) for k in range(14)]
        cw_dmx_u = compute_cw_expected_detections(lMc_u, phiMc_u, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_dmx)["N_det_fid"]
        cw_cnm_u = compute_cw_expected_detections(lMc_u, phiMc_u, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_cnm)["N_det_fid"]
        for iR, lR in enumerate(log10_Rrho_grid):
            R_rho = 10.0**lR
            bin_pdfs_ij = [invert_compound_poisson_fft(log10_h2_grid, R_rho * dN_unit_bins[k], n_fft=16384, max_x_factor=60.0) for k in range(14)]
            grid_A_mean[iR, jM] = bin_pdfs_ij[0]["hc_mean"] * ((f_pure[0] / F_YEAR_HZ)**(2.0 / 3.0))
            grid_ll_hd5[iR, jM] = eval_free_spectrum_likelihood(f_pure, Tobs, rho_pure, pdf_pure, bin_pdfs_ij, n_bins=5)["logL_disc"]
            grid_ll_mp14[iR, jM] = eval_free_spectrum_likelihood(f_hd, Tobs, rho_hd, pdf_hd, bin_pdfs_ij, n_bins=14)["logL_disc"]
            grid_ll_dm14[iR, jM] = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bin_pdfs_ij, n_bins=14)["logL_disc"]
            grid_Ncw_dmx[iR, jM] = R_rho * cw_dmx_u
            grid_Ncw_cnm[iR, jM] = R_rho * cw_cnm_u

    np.savez(
        BASE_DIR / "joint_2d_map.npz",
        log10_Rrho_grid=log10_Rrho_grid, log10_Mpk_grid=log10_Mpk_grid,
        grid_ll_hd5=grid_ll_hd5, grid_ll_mp14=grid_ll_mp14, grid_ll_dm14=grid_ll_dm14,
        grid_Ncw_dmx=grid_Ncw_dmx, grid_Ncw_cnm=grid_Ncw_cnm, grid_A_mean=grid_A_mean,
    )
    out = {"ref_power_law": ref_pl, "audit_models": audit_results, "lm24_posterior": lm24_post}
    with open(BASE_DIR / "discrete_cw_audit_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
