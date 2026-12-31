#!/usr/bin/env python3
"""
Pillar 0 (Analytical Theory) for PC-002662:
Exact Symbolic (SymPy) & Quadrature Verification of:
  1. Theorem 1: Exact Ideal-MHD Convective Poynting Identity, Isotropic Random-Vector Null,
     and KAW Dispersion Necessary Condition
       - Proves S_conv . b_hat == 0 identically for ideal frozen-in flow E_conv = -v x B,
         so any net field-aligned Poynting transport S_|| requires non-convective/fluctuation fields.
       - Proves exact isotropic 3D random-vector baselines E[|cos theta|] = 1/2 and
         E[cos^2 theta] = 1/3 (demonstrating why |S_par|/|S| ~ 0.45-0.62 does not by itself
         establish field-aligned wave radiation).
       - Verifies theoretical KAW dispersion impedance limit R_KAW -> 1 as k_perp rho_i -> 0,
         noting that R = |dE_perp|/(|dB_perp| v_A) > 1 is only a necessary condition for KAWs
         and is NOT sufficient by itself to distinguish KAWs from electrostatic fluctuations,
         Hall/whistler waves, or super-Alfvenic Doppler-shifted convective structures.
  2. Theorem 2: Relativistic Adiabatic Betatron Ceiling vs. Non-Adiabatic Braking mu-Diffusion
       - Exact relativistic betatron mapping E_ad(E_0; C = B_L/B_0) and Liouville invariance.
       - Exact Fokker-Planck PDE d_t f = d_mu (D_{mu,mu} d_mu f) <-> exact Ito log-mu SDE
         equivalence including exact detailed-balance drift correction for energy-dependent R(E).
       - Exact analytical tail amplification law A_tail(sigma_mu^2) = exp(0.5 * q*(q-1) * sigma_mu^2)
         and exact numerical convolution for realistic 3D kappa plasma-sheet electron distributions.
       - First-principles quasi-linear scaling of nu_0 = D_{mu,mu}/mu^2 from braking dE_perp.
  3. Theorem 3: Dipole Outer Radiation-Belt Flux-Tube Volume & 30-300 keV Seed Energy Inventory
       - Exact symbolic dipole shell volume V_full(L_1, L_2) = (64*pi/105) * R_E^3 * (L_2^3 - L_1^3).
       - Computes exact outer radiation-belt (L in [4.5, 6.5]) 30-300 keV seed electron energy
         inventory (TJ) for empirical quiet vs stormtime seed populations to benchmark Pillar 3.

Outputs (written into the directory containing this script):
  - analytical_results.json
"""
import json
import os
import numpy as np
from scipy import integrate
import sympy as sp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

E_CHG = 1.602176634e-19
M_E = 9.1093837015e-31
C_LIG = 2.99792458e8
MC2_J = M_E * C_LIG**2
MC2_KEV = MC2_J / (1e3 * E_CHG)
R_E = 6.3712e6
B_E = 3.12e-5
KEV_J = 1e3 * E_CHG


def verify_theorem1_poynting_and_nulls():
    """Symbolic verification of S_conv . b_hat == 0, isotropic 3D null baselines, and KAW MHD limit."""
    vx, vy, vz, Bx, By, Bz, mu0 = sp.symbols("vx vy vz Bx By Bz mu0", real=True)
    v = sp.Matrix([vx, vy, vz])
    B = sp.Matrix([Bx, By, Bz])
    E_conv = -v.cross(B)
    S_conv = E_conv.cross(B) / mu0
    S_conv_dot_B = sp.simplify(S_conv.dot(B))
    assert S_conv_dot_B == 0, f"Expected 0, got {S_conv_dot_B}"

    # Verify vector triple-product expansion: S_conv = (B^2 v - (v.B) B)/mu0 = (B^2/mu0) v_perp
    B2 = B.dot(B)
    S_expected = (B2 * v - v.dot(B) * B) / mu0
    diff_vec = sp.simplify(S_conv - S_expected)
    assert diff_vec == sp.Matrix([0, 0, 0])

    # Exact 3D isotropic random-vector null for |S_par|/|S| = |cos(theta)| (u = cos(theta) ~ U[-1, 1])
    u = sp.Symbol("u", real=True)
    iso_mean_abs_cos = sp.Rational(1, 2) * sp.integrate(sp.Abs(u), (u, -1, 1))
    iso_mean_cos2 = sp.Rational(1, 2) * sp.integrate(u**2, (u, -1, 1))
    assert iso_mean_abs_cos == sp.Rational(1, 2)
    assert iso_mean_cos2 == sp.Rational(1, 3)

    # KAW theoretical impedance law R_KAW = sqrt((1 + (1 + Te/Ti)*k_perp^2 rho_i^2) / (1 + k_perp^2 d_e^2))
    # (necessary property of KAWs at k_perp rho_i >= 1; NOT sufficient alone for mode identification)
    kr, tau, kde = sp.symbols("kr tau kde", positive=True)
    R_kaw = sp.sqrt((1 + (1 + tau) * kr**2) / (1 + kde**2))
    mhd_lim = sp.limit(R_kaw.subs(kde, 0), kr, 0)
    assert mhd_lim == 1

    kaw_samples = []
    for k_rho in [0.0, 0.5, 1.0, 2.0, 3.0, 5.0]:
        k_de = k_rho * 0.0233
        r_val = float(np.sqrt((1.0 + 1.25 * k_rho**2) / (1.0 + k_de**2)))
        kaw_samples.append({"k_perp_rho_i": k_rho, "Te_over_Ti": 0.25, "R_KAW": round(r_val, 4)})

    # Exact quadrature bias identity for power-law spectra f(E) = E^{-p} over bin ratio r = E2/E1:
    # Linear trapezoid / exact integral = 0.5*(1 + r^{-p})*(r - 1) * (p - 1) / (1 - r^{1-p})
    r_sym, p_sym = sp.symbols("r p", positive=True)
    trap_over_exact = sp.simplify(sp.Rational(1, 2) * (1 + r_sym**(-p_sym)) * (r_sym - 1) * (p_sym - 1) / (1 - r_sym**(1 - p_sym)))
    bias_sst = float(trap_over_exact.subs({r_sym: 1.5, p_sym: 3.5})) - 1.0
    bias_feeps = float(trap_over_exact.subs({r_sym: 1.15, p_sym: 3.5})) - 1.0

    return {
        "S_conv_dot_B_symbolic": str(S_conv_dot_B),
        "S_conv_equals_B2_vperp_over_mu0": True,
        "isotropic_3D_null_mean_abs_cos": str(iso_mean_abs_cos),
        "isotropic_3D_null_mean_cos2": str(iso_mean_cos2),
        "KAW_MHD_limit": int(mhd_lim),
        "KAW_impedance_sufficient_alone": False,
        "KAW_impedance_curve": kaw_samples,
        "powerlaw_trapezoid_bias_p3p5_r1p5_SST": round(bias_sst, 4),
        "powerlaw_trapezoid_bias_p3p5_r1p15_FEEPS": round(bias_feeps, 4),
    }


def verify_theorem2_betatron_and_fp_diffusion():
    """
    Symbolic verification of Fokker-Planck <-> Ito log-mu SDE with exact detailed balance,
    exact analytical tail amplification exp(0.5*q*(q-1)*sigma^2), and numerical kappa
    adiabatic vs turbulent seed-fraction tables.
    """
    mu, nu, q, E_star, B, mc2 = sp.symbols("mu nu q E_star B mc2", positive=True)
    f_pow = mu**(-q)
    fp_rhs = sp.simplify(sp.diff(nu * mu**2 * sp.diff(f_pow, mu), mu) / f_pow)
    assert sp.simplify(fp_rhs - nu * q * (q - 1)) == 0

    gam = sp.sqrt(1 + 2 * mu * B / mc2)
    E_rel = (gam - 1) * mc2
    R_res = 1 / (1 + E_rel / E_star)
    D_mu = nu * R_res * mu**2
    ito_lnmu_drift = sp.simplify((sp.diff(D_mu, mu) / mu - D_mu / mu**2) / (nu * R_res))
    expected_drift = sp.simplify(1 - (E_rel / E_star) / (1 + E_rel / E_star) * (gam + 1) / (2 * gam))
    drift_diff = sp.simplify(ito_lnmu_drift - expected_drift)
    assert drift_diff == 0, f"Detailed balance drift mismatch: {drift_diff}"

    def kappa_pdf(E_keV, Te_keV, kap):
        from scipy.special import beta as beta_fn
        E_k = (kap - 1.5) * Te_keV
        norm = (E_k**1.5) * beta_fn(1.5, kap - 0.5)
        return np.sqrt(E_keV) * (1.0 + E_keV / E_k)**(-(kap + 1.0)) / norm

    def E_betatron(E0_keV, C_comp):
        g0 = 1.0 + E0_keV / MC2_KEV
        return MC2_KEV * (np.sqrt(1.0 + C_comp * (g0**2 - 1.0)) - 1.0)

    def E0_from_Ef(Ef_keV, C_comp):
        gf = 1.0 + Ef_keV / MC2_KEV
        return MC2_KEV * (np.sqrt(1.0 + (gf**2 - 1.0) / C_comp) - 1.0)

    Te_ps = 1.0
    kap = 5.0
    mean_E_check, _ = integrate.quad(lambda e: e * kappa_pdf(e, Te_ps, kap), 0.0, np.inf, limit=200)
    assert abs(mean_E_check - 1.5 * Te_ps) < 1e-6, f"Kappa mean energy mismatch: {mean_E_check}"
    adiabatic_vs_turb = []
    for C_comp in [8.0, 12.0, 18.0, 25.0]:
        E0_lo = E0_from_Ef(30.0, C_comp)
        E0_hi = E0_from_Ef(300.0, C_comp)
        E0_100 = E0_from_Ef(100.0, C_comp)
        frac_ad, _ = integrate.quad(lambda e: kappa_pdf(e, Te_ps, kap), E0_lo, E0_hi, limit=200)
        frac100_ad, _ = integrate.quad(lambda e: kappa_pdf(e, Te_ps, kap), E0_100, E0_hi, limit=200)
        mean_E_ad_num, _ = integrate.quad(lambda e: E_betatron(e, C_comp) * kappa_pdf(e, Te_ps, kap), E0_lo, E0_hi, limit=200)

        row = {
            "compression_C": C_comp,
            "E0_for_30keV_keV": round(E0_lo, 4),
            "E0_for_100keV_keV": round(E0_100, 3),
            "E0_for_300keV_keV": round(E0_hi, 3),
            "adiabatic_seed_frac_30_300": round(frac_ad, 6),
            "adiabatic_seed_frac_100_300": round(frac100_ad, 6),
            "adiabatic_seed_E_per_electron_keV": round(mean_E_ad_num, 5),
            "turb_boost_by_sigma_mu": {},
        }
        for sig in [0.5, 0.8, 1.0, 1.2]:
            def integrand_z(z, elo_e=30.0):
                M = np.exp(0.5 * sig**2 + sig * z)
                C_eff = C_comp * M
                elo = E0_from_Ef(elo_e, C_eff)
                ehi = E0_from_Ef(300.0, C_eff)
                f_seed, _ = integrate.quad(lambda e: kappa_pdf(e, Te_ps, kap), elo, ehi, limit=100)
                return f_seed * np.exp(-0.5 * z**2) / np.sqrt(2.0 * np.pi)

            def integrand_E_z(z):
                M = np.exp(0.5 * sig**2 + sig * z)
                C_eff = C_comp * M
                elo = E0_from_Ef(30.0, C_eff)
                ehi = E0_from_Ef(300.0, C_eff)
                e_seed, _ = integrate.quad(lambda e: E_betatron(e, C_eff) * kappa_pdf(e, Te_ps, kap), elo, ehi, limit=100)
                return e_seed * np.exp(-0.5 * z**2) / np.sqrt(2.0 * np.pi)

            f_turb, _ = integrate.quad(lambda z: integrand_z(z, 30.0), -5.5, 5.5, limit=80)
            f100_turb, _ = integrate.quad(lambda z: integrand_z(z, 100.0), -5.5, 5.5, limit=80)
            e_turb, _ = integrate.quad(integrand_E_z, -5.5, 5.5, limit=80)
            row["turb_boost_by_sigma_mu"][f"sigma_{sig:.1f}"] = {
                "seed_frac_30_300": round(f_turb, 6),
                "seed_frac_100_300": round(f100_turb, 6),
                "seed_E_per_electron_keV": round(e_turb, 5),
                "frac_boost_30_300_vs_ad": round(f_turb / max(frac_ad, 1e-12), 3),
                "frac_boost_100_300_vs_ad": round(f100_turb / max(frac100_ad, 1e-12), 3),
                "energy_boost_vs_ad": round(e_turb / max(mean_E_ad_num, 1e-12), 3),
                "exact_powerlaw_tail_boost_q6": round(float(np.exp(0.5 * 6.0 * 5.0 * sig**2)), 2),
            }
        adiabatic_vs_turb.append(row)

    ql_cal = []
    for dE_mVm in [2.0, 4.0, 6.0, 8.0]:
        for B_nT in [15.0, 25.0]:
            Om_e = E_CHG * (B_nT * 1e-9) / M_E
            E_p_J = 5.0 * KEV_J
            nu_raw = (E_CHG**2 * (dE_mVm * 1e-3)**2) / (M_E * E_p_J * Om_e)
            ql_cal.append({
                "dE_perp_mVm": dE_mVm, "B_nT": B_nT, "E_perp_keV": 5.0,
                "nu_raw_s_inv": round(nu_raw, 5),
                "nu0_eta0p03_s_inv": round(0.03 * nu_raw, 5),
                "nu0_eta0p05_s_inv": round(0.05 * nu_raw, 5),
            })

    return {
        "FP_powerlaw_eigenvalue_symbolic": str(fp_rhs),
        "detailed_balance_Ito_lnmu_drift_symbolic": str(expected_drift),
        "detailed_balance_identity_residual": str(drift_diff),
        "kappa_params": {"Te_ps_keV": Te_ps, "kappa": kap, "mean_E_check_keV": round(mean_E_check, 6)},
        "adiabatic_vs_turbulent_seeding": adiabatic_vs_turb,
        "quasilinear_nu0_calibration": ql_cal,
    }


def verify_theorem3_dipole_belt_inventory():
    """
    Exact symbolic dipole shell volume V(L1, L2) bounded by dipole field lines
    r = L * R_E * cos^2(lambda) and exact 30-300 keV outer radiation-belt seed energy inventory.
    """
    lam = sp.symbols("lam", positive=True)
    I_lam = sp.integrate(sp.cos(lam)**7, (lam, -sp.pi / 2, sp.pi / 2))
    coeff_exact = sp.Rational(2, 3) * I_lam
    assert I_lam == sp.Rational(32, 35), f"Unexpected I_lam={I_lam}"
    assert coeff_exact == sp.Rational(64, 105)

    def shell_vol_exact_m3(L1, L2):
        def dVdL(Lv):
            lam_max = np.arccos(1.0 / np.sqrt(Lv))
            val, _ = integrate.quad(lambda x: np.cos(x)**7, -lam_max, lam_max)
            return 2.0 * np.pi * (R_E**3) * (Lv**2) * val
        v, _ = integrate.quad(dVdL, L1, L2)
        return v

    V_45_65_full = float(coeff_exact) * np.pi * (R_E**3) * (6.5**3 - 4.5**3)
    V_45_65_exact = shell_vol_exact_m3(4.5, 6.5)
    V_45_75_exact = shell_vol_exact_m3(4.5, 7.5)
    f_eq_35 = float(integrate.quad(lambda x: np.cos(x)**7, -np.deg2rad(35), np.deg2rad(35))[0] / (32.0 / 35.0))

    inventory = []
    for label, U_nPa in [("quiet_low", 0.01), ("quiet_typical", 0.03), ("moderate_substorm", 0.10), ("strong_storm_seed", 0.30)]:
        E_full_TJ = (U_nPa * 1e-9) * V_45_65_exact * 1e-12
        E_eq_TJ = E_full_TJ * f_eq_35
        inventory.append({
            "regime": label,
            "U_seed_30_300_nPa": U_nPa,
            "E_inventory_full_L4p5_6p5_TJ": round(E_full_TJ, 3),
            "E_inventory_eq35deg_L4p5_6p5_TJ": round(E_eq_TJ, 3),
        })

    return {
        "integral_cos7_lam_symbolic": str(I_lam),
        "V_full_coeff_times_pi_RE3_dL3": str(coeff_exact),
        "V_L4p5_6p5_full_m3": round(V_45_65_full, 4),
        "V_L4p5_6p5_above_Earth_m3": round(V_45_65_exact, 4),
        "V_L4p5_7p5_above_Earth_m3": round(V_45_75_exact, 4),
        "equatorial_35deg_volume_fraction": round(f_eq_35, 4),
        "outer_belt_30_300keV_inventory_TJ": inventory,
    }


def main():
    res = {
        "theorem1_poynting_and_nulls": verify_theorem1_poynting_and_nulls(),
        "theorem2_betatron_fp_diffusion": verify_theorem2_betatron_and_fp_diffusion(),
        "theorem3_dipole_belt_inventory": verify_theorem3_dipole_belt_inventory(),
    }
    out_path = os.path.join(SCRIPT_DIR, "analytical_results.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Analytical theorems verified and saved -> {out_path}")
    t1 = res["theorem1_poynting_and_nulls"]
    print(f"  Theorem 1: S_conv.B = {t1['S_conv_dot_B_symbolic']} | Isotropic null <|cos|> = {t1['isotropic_3D_null_mean_abs_cos']}, <cos^2> = {t1['isotropic_3D_null_mean_cos2']} | KAW MHD limit = {t1['KAW_MHD_limit']} (sufficient_alone={t1['KAW_impedance_sufficient_alone']})")
    print("  Theorem 2: FP eigenvalue =", res["theorem2_betatron_fp_diffusion"]["FP_powerlaw_eigenvalue_symbolic"],
          "| Detailed-balance residual =", res["theorem2_betatron_fp_diffusion"]["detailed_balance_identity_residual"])
    print("  Theorem 3: V(4.5..6.5) =", f"{res['theorem3_dipole_belt_inventory']['V_L4p5_6p5_above_Earth_m3']:.3e} m^3")


if __name__ == "__main__":
    main()
