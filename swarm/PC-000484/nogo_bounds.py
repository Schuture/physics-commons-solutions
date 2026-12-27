#!/usr/bin/env python3
"""
Module 1 (PC-000484): Exact Analytical No-Go and Failure Bounds (Theorems 1-5)
for single-mechanism 1/f magnetic flux noise models against verified experimental benchmarks:
  - Koch et al., PRL 98, 267003 (2007) [cond-mat/0702025]
  - Faoro & Ioffe, PRL 100, 227005 (2008) [arXiv:0712.2834]
  - Sendelbach et al., PRL 100, 227006 (2008) [arXiv:0802.1518]
  - LaForest & de Sousa, PRB 92, 054502 (2015) [arXiv:1501.03776]
  - Quintana et al., PRL 118, 057702 (2017) [arXiv:1608.08752]
  - Lanting et al., PRB 102, 064501 (2020) [arXiv:2003.14244]
  - Rower et al., PRL 130, 220602 (2023) [arXiv:2301.07804]
  - Gunzler et al., Nat. Commun. 16, 9564 (2025) [arXiv:2501.03661]
"""
import os, json
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np

# CODATA 2018 SI constants
H_SI = 6.62607015e-34
HBAR_SI = H_SI / (2.0 * np.pi)
KB_SI = 1.380649e-23
MUB_SI = 9.2740100783e-24
MU0_SI = 4.0e-7 * np.pi
E_SI = 1.602176634e-19
PHI0_SI = H_SI / (2.0 * E_SI)

def brillouin_variances(B_T, T_K, S=0.5, g=2.0):
    """Exact quantum equilibrium variances f_par/f0, f_perp/f0, polarization <s_par>/S (LaForest Eq. 14)."""
    x = g * MUB_SI * B_T / (2.0 * KB_SI * T_K)
    f0 = S * (S + 1.0) / 3.0
    if x < 1e-10:
        return 1.0, 1.0, 0.0
    a = 2.0 * S + 1.0
    f_par = 0.25 * (1.0 / np.sinh(x)**2 - a**2 / np.sinh(a * x)**2)
    f_perp = 0.25 * (1.0 / np.tanh(x)) * (a / np.tanh(a * x) - 1.0 / np.tanh(x))
    m_avg = 0.5 * (a / np.tanh(a * x) - 1.0 / np.tanh(x))
    return float(f_par / f0), float(f_perp / f0), float(m_avg / S)

def verify_c6_zero_inplane_dipolar_anisotropy(r_cut=25.0):
    """Verify that bulk in-plane magnetic dipole-dipole anisotropy vanishes identically on a C6 triangular lattice."""
    xs, ys = [], []
    lim = int(np.ceil(r_cut * 1.2))
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            if m == 0 and n == 0:
                continue
            x = m + 0.5 * n
            y = (np.sqrt(3.0) / 2.0) * n
            r = np.hypot(x, y)
            if r <= r_cut:
                xs.append(x); ys.append(y)
    xs = np.array(xs); ys = np.array(ys)
    r2 = xs * xs + ys * ys
    r3 = r2 * np.sqrt(r2)
    r5 = r3 * r2
    phis = np.linspace(0.0, 0.5 * np.pi, 37)
    vals = []
    for phi in phis:
        c, s = np.cos(phi), np.sin(phi)
        rdotm = xs * c + ys * s
        vals.append(float(np.sum(1.0 / r3 - 3.0 * (rdotm * rdotm) / r5)))
    return float(np.max(np.abs(np.array(vals) - vals[0])))

def verify_theorem5_uncoupled_fm(tau=187.0 / 91.0, K_an_K=0.0225, T_K=0.040,
                                 Gamma0=1.5e9, freq_Hz=0.1, N_max=400.0):
    """
    Direct 2D numerical integration over (N_c, psi) for uncoupled fixed-size random-axis
    uniaxial FM clusters with exact Stoner-Wohlfarth barrier U(psi, h) = K_an N_c (1 - h/h_SW(psi))^2,
    confirming both:
      (a) monotonic weak-field suppression at finite N_max = 400 (B = 0..100 G), and
      (b) exact asymptotic scaling S(h) ~ (1/h) * (1 - h)^(2*tau - 4) for large N_max = 1e9.
    """
    mu0_K_per_T = 2.0 * MUB_SI / KB_SI
    B_K_T = 2.0 * K_an_K / mu0_K_per_T
    omega = 2.0 * np.pi * freq_Hz

    def eval_2d_integral(B_T, nmax_val, n_N=3000, n_psi=240, transverse_sw_only=False):
        lnN = np.linspace(np.log(2.0), np.log(max(5.0 * nmax_val, 300.0) if nmax_val < 1e4 else 5000.0), n_N)
        N = np.exp(lnN)
        dlnN = lnN[1] - lnN[0]
        # P(N) dN = N^(-tau) exp(-N/N_max) * N d(ln N) = N^(1-tau) exp(-N/N_max) d(ln N)
        wN = (N**(1.0 - tau)) * np.exp(-N / nmax_val) * dlnN
        psi = (np.arange(n_psi) + 0.5) * (0.5 * np.pi / n_psi)
        dpsi_w = 1.0 / n_psi
        h_red = B_T / B_K_T
        total = 0.0
        for p in psi:
            c23 = abs(np.cos(p))**(2.0 / 3.0)
            s23 = abs(np.sin(p))**(2.0 / 3.0)
            h_sw = 1.0 if transverse_sw_only else (c23 + s23)**(-1.5)
            if h_red >= 0.999 * h_sw:
                continue
            U_fac = K_an_K * ((1.0 - h_red / h_sw)**2) / T_K
            arg = U_fac * N
            mask = arg < 500.0
            if not np.any(mask):
                continue
            Nm = N[mask]
            lam = Gamma0 * np.exp(-arg[mask])
            x_z = (Nm * mu0_K_per_T * B_T * np.cos(p)) / T_K
            sech2 = np.where(x_z < 200.0, 1.0 / (np.cosh(np.minimum(x_z, 200.0))**2), 0.0)
            # Random easy axis projection <cos^2(psi - phi_F)> = 1/2 absorbed in overall constant
            lor = (4.0 * lam) / (omega * omega + lam * lam)
            total += dpsi_w * float(np.sum(wN[mask] * (Nm * Nm) * sech2 * lor))
        return total

    # (a) Physical finite-N_max = 400 Stoner-Wohlfarth field sweep at B = 0, 20, 50, 80, 100 G
    S0 = eval_2d_integral(0.0, N_max, n_N=2400, n_psi=200, transverse_sw_only=False)
    sweep = {}
    for B_G in [0, 20, 50, 80, 100]:
        SB = eval_2d_integral(B_G * 1e-4, N_max, n_N=2400, n_psi=200, transverse_sw_only=False)
        sweep[f"{B_G}G"] = float(SB / S0)

    # (b) Exact asymptotic formula check at N_max = 1e9 comparing h1 = 0.2 vs h2 = 0.6
    # Exact scaling: S(h) ~ (1/h) * (1 - h)^(2*tau - 4)
    S_h02 = eval_2d_integral(0.2 * B_K_T, 1e9, n_N=3500, n_psi=600, transverse_sw_only=True)
    S_h06 = eval_2d_integral(0.6 * B_K_T, 1e9, n_N=3500, n_psi=600, transverse_sw_only=True)
    ratio_num = float(S_h06 / S_h02)
    ratio_exact_formula = float((0.2 / 0.6) * ((1.0 - 0.6) / (1.0 - 0.2))**(2.0 * tau - 4.0))
    return {
        "tau": float(tau),
        "exponent_2tau_minus_4": float(2.0 * tau - 4.0),
        "B_K_G": float(B_K_T * 1e4),
        "h_validity_threshold": float(1.0 / (2.0 * np.log(Gamma0 / omega))),
        "S_ratio_vs_0G_Nmax400": sweep,
        "asymptotic_check_h06_over_h02_Nmax1e9": {
            "numerical_2D_quad": ratio_num,
            "exact_analytic_formula": ratio_exact_formula,
            "rel_err_pct": float(100.0 * abs(ratio_num - ratio_exact_formula) / ratio_exact_formula),
        },
    }

def run_nogo_bounds(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    res = {}

    # Theorem 1: Non-interacting paramagnetic spins / Kramers traps at T = 40 mK (Rower 2023)
    # Integrated longitudinal noise power satisfies d/dB [int S_par(f,B) df] <= 0 for ANY Gamma(B),
    # and pointwise dS/dB <= 0 for field-independent switching rates Gamma.
    T_rower = 0.040
    t1 = {}
    for label, S_val in [("S_half_g2", 0.5), ("S_one_O2_g2", 1.0)]:
        t1[label] = {}
        for B_G in [10, 20, 30, 50, 80, 100]:
            B_T = B_G * 1e-4
            fp, ftr, pol = brillouin_variances(B_T, T_rower, S=S_val, g=2.0)
            t1[label][f"{B_G}G"] = {
                "x": float(2.0 * MUB_SI * B_T / (2.0 * KB_SI * T_rower)),
                "f_par_over_f0": fp,
                "f_perp_over_f0": ftr,
                "max_integrated_suppression_pct": float((1.0 - fp) * 100.0),
                "polarization": pol,
            }
    # Rower Table S2 experimental low-f enhancement (0 G -> 80 G):
    S0_0p1 = 1.650 / (0.1**0.987)
    S80_0p1 = 309.0 / (1.0 + (2.0 * 0.1 / 1.301)**2)
    S0_1 = 1.650
    S80_1 = 309.0 / (1.0 + (2.0 * 1.0 / 1.301)**2)
    t1["rower_exp_lowf_factor_0_to_80G"] = {
        "at_0p1Hz": float(S80_0p1 / S0_0p1),
        "at_1Hz": float(S80_1 / S0_1),
    }
    res["theorem1_noninteracting"] = t1

    # Theorem 2: Pure magnetic dipole-dipole 2D spins (consistent triangular spacing a_tri = sqrt(2/(sqrt(3)*sigma_s)))
    S6_tri = sum((m*m + m*n + n*n)**(-3) for m in range(-25, 26) for n in range(-25, 26) if (m != 0 or n != 0))
    S4_sq = sum((m*m + n*n)**(-3) for m in range(-25, 26) for n in range(-25, 26) if (m != 0 or n != 0))
    sigma_s = 5.0e17
    a_tri = np.sqrt(2.0 / (np.sqrt(3.0) * sigma_s))  # Exact 2D triangular spacing at sigma_s = 5e17 m^-2 (1.5197 nm)
    a_sq = sigma_s**(-0.5)                           # Exact 2D square spacing at sigma_s = 5e17 m^-2 (1.4142 nm)
    a_O2_ML = 4.8e-10                                # Exact (0001) Al2O3 O2 monolayer spacing (0.480 nm)
    c6_aniso_err = verify_c6_zero_inplane_dipolar_anisotropy(r_cut=25.0)
    t2 = {
        "S6_triangular_lattice_sum": float(S6_tri),
        "S4_square_lattice_sum": float(S4_sq),
        "c6_bulk_inplane_anisotropy_max_diff": c6_aniso_err,
        "cases": {},
    }
    for key, a_val, S_val, S_lat in [
        ("S_half_tri_sigma_5e17", a_tri, 0.5, S6_tri),
        ("S_one_tri_sigma_5e17", a_tri, 1.0, S6_tri),
        ("S_half_sq_sigma_5e17", a_sq, 0.5, S4_sq),
        ("S_one_O2_ML_a_0p48nm", a_O2_ML, 1.0, S6_tri),
    ]:
        mu_val = 2.0 * MUB_SI * S_val
        E_dip = (MU0_SI / (4.0 * np.pi)) * mu_val**2 / a_val**3
        E_dip_unit = (MU0_SI / (4.0 * np.pi)) * (2.0 * MUB_SI)**2 / a_val**3
        E_rms_ip = E_dip_unit * np.sqrt((S_val * (S_val + 1.0) / 3.0) * 2.5 * S_lat)
        D_dip = 0.25 * a_val**2 * (E_rms_ip / HBAR_SI)
        t2["cases"][key] = {
            "a_nm": float(a_val * 1e9),
            "E_dip_mK": float(E_dip / KB_SI * 1e3),
            "f_dip_MHz": float(E_dip / H_SI * 1e-6),
            "E_rms_inplane_mK": float(E_rms_ip / KB_SI * 1e3),
            "f_rms_inplane_MHz": float(E_rms_ip / H_SI * 1e-6),
            "D_dip_m2_s": float(D_dip),
        }
    res["theorem2_pure_dipolar"] = t2

    # Theorem 3: Pure spin diffusion frequency-span bound (f_u / f_l <= (W / a)^2 even when Gamma_0 = 0)
    t3 = {"a_tri_nm": float(a_tri * 1e9), "a_sq_nm": float(a_sq * 1e9), "triangular": {}, "square": {}}
    for W_um in [1.0, 2.0, 10.0]:
        W = W_um * 1e-6
        t3["triangular"][f"W_{W_um}um"] = {
            "max_decades_Gamma0_zero": float(2.0 * np.log10(W / a_tri)),
            "f_l_min_Hz_if_fu_1GHz": float(1e9 * (a_tri / W)**2),
            "D_req_for_1GHz_m2_s": float(1e9 * 2.0 * np.pi / (np.pi / a_tri)**2),
        }
        t3["square"][f"W_{W_um}um"] = {
            "max_decades_Gamma0_zero": float(2.0 * np.log10(W / a_sq)),
            "f_l_min_Hz_if_fu_1GHz": float(1e9 * (a_sq / W)**2),
            "D_req_for_1GHz_m2_s": float(1e9 * 2.0 * np.pi / (np.pi / a_sq)**2),
        }
    res["theorem3_pure_diffusion"] = t3

    # Theorem 4: Cluster moment amplification FM (mu ~ N_c) vs Spin Glass (mu ~ sqrt(N_c)) at B=50 G, T=40 mK
    t4 = {}
    for key, S_val in [("S_half", 0.5), ("S_one_O2", 1.0)]:
        N_FM = (KB_SI * 0.040) / (2.0 * MUB_SI * S_val * 50e-4)
        t4[key] = {
            "single_spin_muB_over_kBT": float(1.0 / N_FM),
            "N_c_FM_for_kBT": float(N_FM),
            "N_c_SG_for_kBT": float(N_FM**2),
        }
    res["theorem4_cluster_amplification"] = t4

    # Theorem 5: Uncoupled fixed-size random-axis FM clusters (exact 2D quadrature & (1-h)^(2*tau - 4) check)
    t5 = verify_theorem5_uncoupled_fm()
    res["theorem5_uncoupled_fm_nogo"] = t5

    # Exact verification assertions
    assert abs(t1["S_half_g2"]["100G"]["max_integrated_suppression_pct"] - 2.768) < 0.02
    assert c6_aniso_err < 1e-13
    assert abs(t2["cases"]["S_half_tri_sigma_5e17"]["E_dip_mK"] - 0.1775) < 0.002
    assert abs(t2["cases"]["S_one_O2_ML_a_0p48nm"]["E_dip_mK"] - 22.53) < 0.05
    assert abs(t3["triangular"]["W_1.0um"]["f_l_min_Hz_if_fu_1GHz"] - 2309.4) < 1.0
    assert abs(t3["square"]["W_1.0um"]["f_l_min_Hz_if_fu_1GHz"] - 2000.0) < 1.0
    assert t5["S_ratio_vs_0G_Nmax400"]["80G"] < 0.10
    assert t5["asymptotic_check_h06_over_h02_Nmax1e9"]["rel_err_pct"] < 2.0

    path = os.path.join(out_dir, "nogo_bounds.json")
    with open(path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"[Module 1] Exact no-go bounds (Theorems 1-5) verified and saved to {path}")
    return res

if __name__ == "__main__":
    run_nogo_bounds(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
