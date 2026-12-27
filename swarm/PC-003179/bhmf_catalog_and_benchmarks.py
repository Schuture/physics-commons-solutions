#!/usr/bin/env python3
"""
Unified Local SMBH Census Suite (12 Published / Reconstructed Local BHMFs)
& Direct Literature Benchmarks against SZQ24 (2312.06756), LM24 (2407.14595 + 2026 erratum),
SZ25 (2509.08041), and Mingarelli (2601.18859v2).
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.special import gamma as gamma_fn
from theorem1_variational_bounds import eps_gw_bmr12, r_isco_kerr

BASE_DIR = Path(__file__).resolve().parent

G_SI = 6.67430e-11
C_SI = 299_792_458.0
MSUN_SI = 1.98847e30
MPC_SI = 3.0856775814913673e22
YEAR_SI = 365.25 * 86_400.0
F_YEAR_HZ = 1.0 / YEAR_SI
LN10 = math.log(10.0)

PHINNEY_PREF_SI = (4.0 * math.pi / (3.0 * C_SI**2)) * (math.pi * F_YEAR_HZ)**(-4.0 / 3.0)
I53_TO_HC2_1YR = PHINNEY_PREF_SI * ((G_SI * MSUN_SI)**(5.0 / 3.0)) / (MPC_SI**3)


def pz_pq_moments():
    z_nodes, z_w = np.polynomial.legendre.leggauss(128)
    z1 = 0.5 * 8.0 * (z_nodes + 1.0)
    w1 = 0.5 * 8.0 * z_w
    pz_szq = (z1**0.5) * np.exp(-z1 / 0.3)
    z_mom_szq = float(np.sum(w1 * pz_szq * (1.0 + z1)**(-1.0 / 3.0)) / np.sum(w1 * pz_szq))

    q_nodes, q_w = np.polynomial.legendre.leggauss(64)
    q = 0.1 + 0.9 * 0.5 * (q_nodes + 1.0)
    wq = 0.9 * 0.5 * q_w
    eta_q = q / (1.0 + q)**2
    pq_szq = 1.0 / q
    eta_mom_szq = float(np.sum(wq * pq_szq * eta_q) / np.sum(wq * pq_szq))

    pz_lm = z1 * np.exp(-((z1 / 0.5)**2))
    z_mom_lm = float(np.sum(w1 * pz_lm * (1.0 + z1)**(-1.0 / 3.0)) / np.sum(w1 * pz_lm))
    pq_lm = q**2
    eta_mom_lm = float(np.sum(wq * pq_lm * eta_q) / np.sum(wq * pq_lm))
    return {"SZQ24": {"z_mom": z_mom_szq, "eta_mom": eta_mom_szq}, "LM24": {"z_mom": z_mom_lm, "eta_mom": eta_mom_lm}}


def vdf_b10_per_dex(log10_sigma, phi_star=2.61e-2, sigma_star=159.6, alpha=0.41, beta=2.59):
    sig = 10.0**log10_sigma
    return LN10 * phi_star * ((sig / sigma_star)**alpha) * np.exp(-((sig / sigma_star)**beta)) * (beta / gamma_fn(alpha / beta))


def solve_lm24_phi1_phi2(log10_phiL, log10_phiH, alpha1, alpha2, log10_Ms, logML=10.0, logMH=12.0):
    phiL = 10.0**log10_phiL
    phiH = 10.0**log10_phiH
    tL = 10.0**(logML - log10_Ms)
    tH = 10.0**(logMH - log10_Ms)
    l1L = np.exp(-tL) * (tL**(alpha1 + 1.0))
    l1H = np.exp(-tH) * (tH**(alpha1 + 1.0))
    l2L = np.exp(-tL) * (tL**(alpha2 + 1.0))
    l2H = np.exp(-tH) * (tH**(alpha2 + 1.0))
    denom = LN10 * (l1L * l2H - l1H * l2L)
    phi1 = np.maximum((l2H * phiL - l2L * phiH) / denom, 1e-10)
    phi2 = np.maximum((l1L * phiH - l1H * phiL) / denom, 1e-10)
    return phi1, phi2


def gsmf_double_schechter_per_dex(log10_Mstar, phi1, phi2, alpha1, alpha2, log10_Ms1, log10_Ms2=None, h=1.0):
    if log10_Ms2 is None:
        log10_Ms2 = log10_Ms1
    m1 = log10_Ms1 - 2.0 * np.log10(h)
    m2 = log10_Ms2 - 2.0 * np.log10(h)
    x1 = 10.0**(log10_Mstar - m1)
    x2 = 10.0**(log10_Mstar - m2)
    return (h**3) * LN10 * (phi1 * (x1**(alpha1 + 1.0)) * np.exp(-x1) + phi2 * (x2**(alpha2 + 1.0)) * np.exp(-x2))


def gsmf_b13_serexp_per_dex(log10_Mstar):
    M = 10.0**log10_Mstar
    t1 = 0.892e-2 * ((M / 1.4e6)**2.330) * np.exp(-((M / 1.4e6)**0.239)) * (0.239 / gamma_fn(2.330 / 0.239))
    t2 = 0.738e-2 * ((M / 3.2324e9)**0.305) * np.exp(-(M / 3.2324e9))
    return LN10 * (t1 + t2)


def gsmf_ds15_per_dex(log10_Mstar):
    return gsmf_double_schechter_per_dex(log10_Mstar, 0.008579, 0.000355, -1.082, -1.120, 10.615, 10.995, h=0.7)


def gsmf_leja20_z02_per_dex(log10_Mstar):
    return gsmf_double_schechter_per_dex(log10_Mstar, 10.0**(-2.44), 10.0**(-2.89), -0.28, -1.48, 10.79, 10.79, h=1.0)


def convolve_to_bhmf(log10_Mbh_grid, log10_X_grid, phi_X_per_dex, mean_log10_Mbh_fn, eps_dex):
    mu = mean_log10_Mbh_fn(log10_X_grid)
    diff = log10_Mbh_grid[:, None] - mu[None, :]
    kernel = np.exp(-0.5 * (diff / eps_dex)**2) / (math.sqrt(2.0 * math.pi) * eps_dex)
    return np.trapezoid(kernel * phi_X_per_dex[None, :], log10_X_grid, axis=1)


def compute_bhmf_moments(log10_Mbh, phi_per_dex, z_mom, eta_mom, f_hz=F_YEAR_HZ, spin_isco=None, M_max_cut=None):
    M = 10.0**log10_Mbh
    mask = np.ones_like(M, dtype=bool)
    if M_max_cut is not None:
        mask &= (M <= M_max_cut)
    if spin_isco is not None:
        r_is = float(r_isco_kerr(spin_isco))
        M_isco = (C_SI**3) / (math.pi * G_SI * f_hz * (r_is**1.5)) / MSUN_SI
        mask &= (M <= M_isco)

    lM = log10_Mbh[mask]
    Mm = M[mask]
    ph = phi_per_dex[mask]
    d_rho = ph * Mm
    d_i53 = ph * (Mm**(5.0 / 3.0))

    rho_tot = float(np.trapezoid(d_rho, lM))
    i53_tot = float(np.trapezoid(d_i53, lM))
    m9 = lM >= 9.0
    m10 = lM >= 10.0
    m2e10 = lM >= math.log10(2.0e10)
    rho_gt9 = float(np.trapezoid(d_rho[m9], lM[m9])) if np.sum(m9) > 1 else 0.0
    rho_gt10 = float(np.trapezoid(d_rho[m10], lM[m10])) if np.sum(m10) > 1 else 0.0
    i53_gt9 = float(np.trapezoid(d_i53[m9], lM[m9])) if np.sum(m9) > 1 else 0.0
    i53_gt10 = float(np.trapezoid(d_i53[m10], lM[m10])) if np.sum(m10) > 1 else 0.0
    n_gt9 = float(np.trapezoid(ph[m9], lM[m9])) if np.sum(m9) > 1 else 0.0
    n_gt10 = float(np.trapezoid(ph[m10], lM[m10])) if np.sum(m10) > 1 else 0.0
    n_gt2e10 = float(np.trapezoid(ph[m2e10], lM[m2e10])) if np.sum(m2e10) > 1 else 0.0

    hc2_1yr = I53_TO_HC2_1YR * z_mom * eta_mom * i53_tot
    A1_1yr = math.sqrt(max(hc2_1yr, 0.0))
    u_agn_c2 = 4.81e5 / 9.0
    V_108_full = (4.0 / 3.0) * math.pi * (108.0**3)

    return {
        "rho_BH": rho_tot,
        "I53": i53_tot,
        "frac_rho_gt9": rho_gt9 / rho_tot if rho_tot > 0 else 0.0,
        "frac_rho_gt10": rho_gt10 / rho_tot if rho_tot > 0 else 0.0,
        "frac_hc2_gt9": i53_gt9 / i53_tot if i53_tot > 0 else 0.0,
        "frac_hc2_gt10": i53_gt10 / i53_tot if i53_tot > 0 else 0.0,
        "n_gt9_Mpc3": n_gt9,
        "n_gt10_Mpc3": n_gt10,
        "n_gt2e10_Mpc3": n_gt2e10,
        "N_gt10_D108_full": n_gt10 * V_108_full,
        "N_gt2e10_D108_full": n_gt2e10 * V_108_full,
        "log10_Mpeak_rho": float(lM[int(np.argmax(d_rho))]),
        "log10_Mpeak_GW": float(lM[int(np.argmax(d_i53))]),
        "A1_1yr": A1_1yr,
        "A1_1yr_chi0_GR": A1_1yr * (1.0 - float(eps_gw_bmr12(0.5, 0.0, 0.0)))**(-5.0 / 6.0),
        "A1_1yr_chi07_GR": A1_1yr * (1.0 - float(eps_gw_bmr12(0.5, 0.7, 0.7)))**(-5.0 / 6.0),
        "eps_r_req_K0": u_agn_c2 / (rho_tot + u_agn_c2),
        "eps_r_req_K1_chi0": u_agn_c2 / (rho_tot / (1.0 - float(eps_gw_bmr12(0.5, 0.0, 0.0))) + u_agn_c2),
        "eps_r_req_K1_chi07": u_agn_c2 / (rho_tot / (1.0 - float(eps_gw_bmr12(0.5, 0.7, 0.7))) + u_agn_c2),
    }


def build_all_bhmfs(n_M=1600, log10_M_min=6.0, log10_M_max=12.5):
    log10_M = np.linspace(log10_M_min, log10_M_max, n_M)
    log10_Ms_grid = np.linspace(8.5, 12.6, 1200)
    log10_sig_grid = np.linspace(1.6, 2.8, 1200)

    mm13_mbulge = lambda lMs: 8.46 + 1.05 * (lMs - 11.0)
    mm13_sig = lambda lsig: 8.32 + 5.64 * (lsig - math.log10(200.0))
    kh13_sig = lambda lsig: 8.49 + 4.38 * (lsig - math.log10(200.0))
    def shankar16_mstar(lMs):
        u = lMs - 11.0
        return 7.574 + 1.946 * u - 0.306 * u**2 - 0.011 * u**3
    shankar16_sig = lambda lsig: 7.80 + 5.70 * (lsig - math.log10(200.0))

    p1_d, p2_d = solve_lm24_phi1_phi2(-2.01, -4.45, 1.08, -1.38, 11.34)
    p1_s, p2_s = solve_lm24_phi1_phi2(-2.01, -4.59, 0.84, -1.37, 11.31)
    gsmf_lm24_dyn = gsmf_double_schechter_per_dex(log10_Ms_grid, p1_d, p2_d, 1.08, -1.38, 11.34)
    gsmf_lm24_sps = gsmf_double_schechter_per_dex(log10_Ms_grid, p1_s, p2_s, 0.84, -1.37, 11.31)
    mask_12 = log10_Ms_grid <= 12.0

    vdf_b10 = vdf_b10_per_dex(log10_sig_grid)
    delta_ap = -0.04 * math.log10(8.0)
    mm13_sig_Re = lambda lsig: 8.32 + 5.64 * (lsig + delta_ap - math.log10(200.0))

    bhmfs = {
        "LM24_Dyn+MM13": convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_lm24_dyn[mask_12], mm13_mbulge, 0.34),
        "LM24_SPS+MM13": convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_lm24_sps[mask_12], mm13_mbulge, 0.34),
    }
    bhmfs["LM24_Comb+MM13"] = 0.5 * (bhmfs["LM24_Dyn+MM13"] + bhmfs["LM24_SPS+MM13"])
    bhmfs["LM24_Comb+MM13_ext12.6"] = 0.5 * (
        convolve_to_bhmf(log10_M, log10_Ms_grid, gsmf_lm24_dyn, mm13_mbulge, 0.34)
        + convolve_to_bhmf(log10_M, log10_Ms_grid, gsmf_lm24_sps, mm13_mbulge, 0.34)
    )
    bhmfs["B13+MM13"] = convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_b13_serexp_per_dex(log10_Ms_grid[mask_12]), mm13_mbulge, 0.34)
    bhmfs["DS15+MM13"] = convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_ds15_per_dex(log10_Ms_grid[mask_12]), mm13_mbulge, 0.34)
    bhmfs["Leja20+MM13"] = convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_leja20_z02_per_dex(log10_Ms_grid[mask_12]), mm13_mbulge, 0.34)
    bhmfs["B10+MM13_sig"] = convolve_to_bhmf(log10_M, log10_sig_grid, vdf_b10, mm13_sig, 0.38)
    bhmfs["B10+KH13_sig"] = convolve_to_bhmf(log10_M, log10_sig_grid, vdf_b10, kh13_sig, 0.29)
    bhmfs["SZ25_sig_Re"] = convolve_to_bhmf(log10_M, log10_sig_grid, vdf_b10, mm13_sig_Re, 0.38)
    bhmfs["B10+Shankar16_sig"] = convolve_to_bhmf(log10_M, log10_sig_grid, vdf_b10, shankar16_sig, 0.25)
    bhmfs["LM24+Shankar16_Mstar"] = 0.5 * (
        convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_lm24_dyn[mask_12], shankar16_mstar, 0.25)
        + convolve_to_bhmf(log10_M, log10_Ms_grid[mask_12], gsmf_lm24_sps[mask_12], shankar16_mstar, 0.25)
    )
    return log10_M, bhmfs


def run():
    moms = pz_pq_moments()
    print("=== KERNEL MOMENTS BENCHMARK ===")
    print(f"  SZQ24: <(1+z)^-1/3>={moms['SZQ24']['z_mom']:.6f}, <eta>={moms['SZQ24']['eta_mom']:.6f}")
    print(f"  LM24 : <(1+z)^-1/3>={moms['LM24']['z_mom']:.6f}, <eta>={moms['LM24']['eta_mom']:.6f}")

    print("\n=== BHMF INTEGRATION CONVERGENCE (LM24_Comb+MM13) ===")
    for n_M in [400, 800, 1600, 3200]:
        lM, bs = build_all_bhmfs(n_M=n_M, log10_M_max=12.5)
        st = compute_bhmf_moments(lM, bs["LM24_Comb+MM13"], moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        print(f"  N_M={n_M:4d}: rho={st['rho_BH']:.6e}, I53={st['I53']:.6e}, A1={st['A1_1yr']:.6e}")

    lM, bhmfs = build_all_bhmfs(n_M=1600, log10_M_max=12.5)
    summary = {}
    print(f"\n{'Model':22s} | {'rho_BH':>8s} | {'f_hc2>9':>7s} | {'f_hc2>10':>8s} | {'lgM_GW':>6s} | {'N>1e10':>6s} | {'A1(LM)':>7s} | {'A1(SZQ)':>7s} | {'eps_r(K1)':>9s}")
    print("-" * 105)
    for name, phi in bhmfs.items():
        st_lm = compute_bhmf_moments(lM, phi, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        st_sz = compute_bhmf_moments(lM, phi, moms["SZQ24"]["z_mom"], moms["SZQ24"]["eta_mom"])
        summary[name] = {"LM24_kernel": st_lm, "SZQ24_kernel": st_sz}
        print(f"{name:22s} | {st_lm['rho_BH']/1e5:6.2f}e5 | {st_lm['frac_hc2_gt9']:7.3f} | {st_lm['frac_hc2_gt10']:8.3f} | {st_lm['log10_Mpeak_GW']:6.2f} | {st_lm['N_gt10_D108_full']:6.1f} | {st_lm['A1_1yr']*1e15:7.3f} | {st_sz['A1_1yr']*1e15:7.3f} | {st_lm['eps_r_req_K1_chi0']:9.4f}")

    with open(BASE_DIR / "bhmf_audit_results.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary


if __name__ == "__main__":
    run()
