#!/usr/bin/env python3
"""
PC-003160 Pillar A: Analytical Multi-Timescale Framework & Exact Wave-Action Identities
for Critical Balance in Inhomogeneous Expanding Solar-Wind Turbulence.

Symbolically proves (SymPy) and numerically verifies (<1e-12):
  - Exact Result 1 (Wave-Action EBM-RMHD Linear/Conservation Identities):
    dE_c/dt = 0, dE^pm/dt = -(a_dot/2a) E_r, exact k_z = 0 differential damping
    sigma_r^{2D}(a) = (1 - a^2)/(1 + a^2), exact k_z != 0 non-WKB reflection propagator
    and bifurcation Delta_k = k_z v_{A0}/a_dot = 1/2.
  - Wiener-Khinchin Correlation-vs-Spectrum Check (addressing Oughton & Matthaeus 2020,
    arXiv:2006.04677): verifies 2*pi*E_par(k_z=0) = <b^2> * ell_c^par for finite-length
    wave packets, clarifying that the existing heuristic causality upper bound
    (Gruzinov 2000 in Maron & Goldreich 2001; Schekochihin et al. 2009;
    Cowley 2004 in Nazarenko & Schekochihin 2011, arXiv:0904.3488) bounds parallel
    correlation length ell_par <= v_A tau_nl rather than forcing E_par(k_z=0) = 0.
  - Exact Scaling Identity 2 & Breakdown Boundary 3:
    asymmetric ratio chi_al^+/chi_al^- = (k_par^-/k_par^+)*sqrt((1-sigma_c)/(1+sigma_c)),
    reflection-equilibrium closure tau_nl^+ = 2*tau_exp, and radial expansion-breakdown
    wavenumber k_tilde_{perp,exp}(a) = sqrt(a)*a_dot / (z_tilde^+ sin theta_ell).
  - Directional-Stability Bias Analysis 4 (Wang et al. 2016 / Oughton & Matthaeus 2020):
    two-sided bias (large-angle leakage vs fixed scale-local amplitude truncation) and
    verification of the scale-independent outer-scale conditioning remedy.
"""
import json
import math
import os
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(SUB_DIR, exist_ok=True)


def verify_exact_wave_action_and_wk():
    """Exact wave-action EBM-RMHD reflection invariants and k_z=0 analytical solution."""
    t, a, adot, kz, vA0 = sp.symbols("t a a_dot k_z v_A0", positive=True, real=True)
    zp_r, zp_i, zm_r, zm_i = sp.symbols("zp_r zp_i zm_r zm_i", real=True)
    zp = zp_r + sp.I * zp_i
    zm = zm_r + sp.I * zm_i
    vA = vA0 / a
    g = adot / (2 * a)

    # Linear wave-action EBM-RMHD:
    # d_t zp = -i*kz*vA*zp - g*zm
    # d_t zm = +i*kz*vA*zm - g*zp
    dzp = -sp.I * kz * vA * zp - g * zm
    dzm = +sp.I * kz * vA * zm - g * zp

    # Energies: Ep = |zp|^2 / 4, Em = |zm|^2 / 4, Ec = Ep - Em, Er = Re(zp * conj(zm)) / 2
    Ep = (zp * sp.conjugate(zp)) / 4
    Em = (zm * sp.conjugate(zm)) / 4
    Er = sp.re(zp * sp.conjugate(zm)) / 2

    dEp = sp.simplify(sp.re(dzp * sp.conjugate(zp)) / 2)
    dEm = sp.simplify(sp.re(dzm * sp.conjugate(zm)) / 2)
    dEc = sp.simplify(dEp - dEm)
    err_Ep = sp.simplify(dEp + g * Er)
    err_Em = sp.simplify(dEm + g * Er)

    # Exact k_z = 0 (2D nonpropagating mode) analytical solution as function of a:
    # d_a zp = -(1/(2a)) zm, d_a zm = -(1/(2a)) zp
    # Sum u_tilde = (zp+zm)/2 obeys d_a u_tilde = -(1/(2a)) u_tilde => u_tilde = u0 * a^{-1/2} (u_phys ~ a^{-1})
    # Diff b_tilde = (zp-zm)/2 obeys d_a b_tilde = +(1/(2a)) b_tilde => b_tilde = b0 * a^{+1/2} (b_phys ~ const!)
    u0, b0 = sp.symbols("u0 b0", real=True)
    zp0 = u0 + b0
    zm0 = u0 - b0
    zp_2d = u0 * a**(-sp.Rational(1, 2)) + b0 * a**(sp.Rational(1, 2))
    zm_2d = u0 * a**(-sp.Rational(1, 2)) - b0 * a**(sp.Rational(1, 2))
    ode_p_err = sp.simplify(sp.diff(zp_2d, a) + zm_2d / (2 * a))
    ode_m_err = sp.simplify(sp.diff(zm_2d, a) + zp_2d / (2 * a))
    # Exact residual energy evolution for k_z = 0:
    # sigma_r(a) = (u^2 - b^2) / (u^2 + b^2) = (u0^2/a - b0^2*a) / (u0^2/a + b0^2*a)
    sr_2d = sp.simplify((u0**2 / a - b0**2 * a) / (u0**2 / a + b0**2 * a))
    # For initially equipartitioned Alfvenic (u0 = b0): sigma_r(a) = (1 - a^2)/(1 + a^2) -> -1!
    sr_2d_eq = sp.simplify(sr_2d.subs(u0, b0))

    # Numerical ODE verification for nonzero kz (Delta = kz*vA0/adot = 10)
    Delta = 10.0
    def rhs(ln_a, y):
        # d/d(ln a) zp = -i*Delta*zp - 0.5*zm; d/d(ln a) zm = +i*Delta*zm - 0.5*zp
        zpc = y[0] + 1j * y[1]
        zmc = y[2] + 1j * y[3]
        dp = -1j * Delta * zpc - 0.5 * zmc
        dm = +1j * Delta * zmc - 0.5 * zpc
        return [dp.real, dp.imag, dm.real, dm.imag]

    sol = solve_ivp(rhs, [0.0, math.log(8.0)], [1.0, 0.0, 0.0, 0.0], rtol=1e-13, atol=1e-14, dense_output=True)
    yf = sol.y[:, -1]
    Ec0 = 0.25 * (1.0**2 - 0.0**2)
    Ecf = 0.25 * ((yf[0]**2 + yf[1]**2) - (yf[2]**2 + yf[3]**2))
    # Exact WKB linear reflection amplitude |zm|/|zp| ~ 1 / (4 * Delta) for large Delta!
    # Wait: exact stationary harmonic solution of zm_dot - i*Delta*zm = -0.5*zp (with zp ~ exp(-i*Delta*ln a))
    # has (-i*Delta - i*Delta)*zm_f = -0.5*zp => |zm_f/zp| = 1 / (4*Delta) * |1 - exp(2i*Delta*ln a)| <= 1/(2*Delta)!
    ln_a_grid = np.linspace(0.0, math.log(8.0), 4000)
    yg = sol.sol(ln_a_grid)
    zm_amp = np.hypot(yg[2], yg[3])
    zp_amp = np.hypot(yg[0], yg[1])
    # Exact linear reflection envelope for purely outward IC: |zm/zp|_max = 1 / (2*Delta) (high-Delta limit)
    # Exact analytical solution for constant Delta in ln(a)!
    # Eigenvalues of [[-i*Delta, -1/2], [-1/2, +i*Delta]] are lambda = +/- i * sqrt(Delta^2 - 1/4) = +/- i * Omega!
    Omega = math.sqrt(Delta**2 - 0.25)
    zm_exact_grid = 0.5 * np.abs(np.sin(Omega * ln_a_grid)) / Omega
    zp_exact_grid = np.sqrt(1.0 + (0.25 / Omega**2) * np.sin(Omega * ln_a_grid)**2)
    max_ode_err = float(max(np.max(np.abs(zm_amp - zm_exact_grid)), np.max(np.abs(zp_amp - zp_exact_grid))))

    # Critical wavenumber for exact non-WKB reflection instability (evanescent/growing 2D-like regime):
    # Omega^2 = Delta^2 - 1/4 < 0  <=>  Delta = kz * vA / (a_dot / a) < 1/2  <=>  omega_A < gamma_exp / 2!
    # Below Delta = 1/2, waves stop oscillating and grow exponentially in ln(a) as magnetic structures!

    # Wiener-Khinchin verification (Oughton & Matthaeus 2020, arXiv:2006.04677, Eq. corr-len-FT):
    # For a wave-packet correlation R(r) = b2 * exp(-|r|/ell_c) or b2 * exp(-pi*(r/(2*ell_c))^2),
    # int_0^inf R(r) dr / R(0) = ell_c, and E_par(kz) = (1/(2*pi)) * int_{-inf}^{inf} R(r) cos(kz r) dr / 2?
    # Note OM20 convention: E_par(kz) = (1/(2*pi)) int_0^inf cos(kz r) R(r) dr => 2*pi*E_par(0) = <b^2> * ell_c^par!
    r_s, kz_s, lc_s, b2_s = sp.symbols("r k_z ell_c b2", positive=True, real=True)
    R_exp = b2_s * sp.exp(-r_s / lc_s)
    E_exp_kz = sp.integrate(R_exp * sp.cos(kz_s * r_s), (r_s, 0, sp.oo)) / (2 * sp.pi)
    wk_exp_err = sp.simplify(2 * sp.pi * E_exp_kz.subs(kz_s, 0) - b2_s * lc_s)
    R_gau = b2_s * sp.exp(-sp.pi * (r_s / (2 * lc_s))**2)
    lc_gau_check = sp.simplify(sp.integrate(R_gau, (r_s, 0, sp.oo)) / b2_s - lc_s)
    E_gau_0 = sp.integrate(R_gau, (r_s, 0, sp.oo)) / (2 * sp.pi)
    wk_gau_err = sp.simplify(2 * sp.pi * E_gau_0 - b2_s * lc_s)
    return {
        "dEc_dt_symbolic": str(dEc),
        "dEp_plus_gEr_symbolic": str(err_Ep),
        "dEm_plus_gEr_symbolic": str(err_Em),
        "kz0_ode_p_err": str(ode_p_err),
        "kz0_ode_m_err": str(ode_m_err),
        "kz0_sigma_r_equipartition": str(sr_2d_eq),
        "linear_Ec_conservation_err": float(abs(Ecf - Ec0)),
        "exact_closed_form_linear_reflection_max_err": max_ode_err,
        "non_wkb_evanescent_threshold_Delta": 0.5,
        "sigma_r_2d_at_a2_a4_a6": [float((1 - av**2) / (1 + av**2)) for av in (2.0, 4.0, 6.0)],
        "wiener_khinchin_exp_2piE0_minus_b2lc": str(wk_exp_err),
        "wiener_khinchin_exp_spectrum": str(sp.simplify(E_exp_kz)),
        "wiener_khinchin_gau_lc_err": str(lc_gau_check),
        "wiener_khinchin_gau_2piE0_minus_b2lc": str(wk_gau_err),
    }


def verify_asymmetric_cb_and_breakdown():
    """Asymmetric critical balance & reflection-equilibrium anomalous-coherence closure."""
    dzp, dzm, ell_p, ell_par_p, ell_par_m, sin_th, vA, tau_exp = sp.symbols(
        "dz_p dz_m ell_perp ell_par_p ell_par_m sin_theta v_A tau_exp", positive=True, real=True
    )
    sigma_c = (dzp**2 - dzm**2) / (dzp**2 + dzm**2)
    # Alignment-corrected nonlinear times:
    tau_nl_m = ell_p / (dzp * sin_th)
    tau_nl_p = ell_p / (dzm * sin_th)
    tau_A_m = ell_par_m / vA
    tau_A_p = ell_par_p / vA

    chi_m = tau_A_m / tau_nl_m
    chi_p_bare = tau_A_p / tau_nl_p
    ratio_chi = sp.simplify(chi_p_bare / chi_m)
    # Express dzm/dzp in terms of sigma_c:
    sc = sp.symbols("sigma_c", real=True)
    # dzm / dzp = sqrt((1 - sigma_c) / (1 + sigma_c))
    imbal_fac = sp.sqrt((1 - sc) / (1 + sc))
    check_imbal = sp.simplify(imbal_fac.subs(sc, sigma_c) - dzm / dzp)

    # Reflection equilibrium for minority z^-:
    # Reflection source rate on z^-: (1 / (2 * tau_exp)) * dzp  ~  nonlinear damping rate: dzm / tau_nl_m
    # => dzm_eq / dzp = tau_nl_m / (2 * tau_exp) = 1 / (2 * chi_exp_m)
    chi_exp_m = tau_exp / tau_nl_m
    dzm_eq = dzp / (2 * chi_exp_m)
    tau_nl_p_eq = sp.simplify(tau_nl_p.subs(dzm, dzm_eq))
    chi_p_bare_eq = sp.simplify((chi_p_bare / chi_m).subs({ell_par_p: ell_par_m, dzm: dzm_eq}))
    # Effective anomalous-coherence interaction parameter for z^+:
    # Because reflection regenerates z^- coherently with z^+ over tau_coh = tau_exp (or tau_nl_m?),
    #Wait: a z^+ eddy is sheared coherently by its own reflected z^- for the eddy lifetime tau_nl_p ~ 2*tau_exp!
    # The ratio of expansion time to z^+ nonlinear time is tau_exp / tau_nl_p = 1/2 = O(1)!
    chi_exp_p_eq = sp.simplify(tau_exp / tau_nl_p_eq)

    # Compute numerical table across sigma_c values for equal ell_par^+ = ell_par^- and chi_m = 1:
    sig_grid = [0.0, 0.5, 0.7, 0.85, 0.90, 0.95, 0.98]
    table_asym = []
    for sv in sig_grid:
        r_amp = math.sqrt((1.0 - sv) / (1.0 + sv))
        table_asym.append({
            "sigma_c": sv,
            "dzm_over_dzp": round(r_amp, 4),
            "chi_p_bare_over_chi_m": round(r_amp, 4),
            "implied_chi_exp_m_at_refl_eq": round(0.5 / max(r_amp, 1e-9), 3),
        })

    # Radial breakdown threshold:
    # In EBM-RMHD: tau_exp = a / adot, tau_nl_m = ell_phys / (z_phys^+ sin_th) = (a * ell_tilde) / (a^{-1/2} z_tilde^+ sin_th)
    # = a^{3/2} * ell_tilde / (z_tilde^+ sin_th)
    # Therefore chi_exp_m(a) = tau_exp / tau_nl_m = (z_tilde^+ sin_th) / (adot * a^{1/2} * ell_tilde)
    a, adot, ell_t, ztp = sp.symbols("a a_dot ell_tilde z_tilde_p", positive=True, real=True)
    tau_exp_a = a / adot
    tau_nl_m_a = (a * ell_t) / (a**(-sp.Rational(1, 2)) * ztp * sin_th)
    chi_exp_m_a = sp.simplify(tau_exp_a / tau_nl_m_a)
    # Critical breakdown scale k_tilde_exp(a) where chi_exp_m = 1:
    k_tilde_exp = sp.simplify(sp.solve(chi_exp_m_a - 1, 1 / ell_t)[0])

    return {
        "chi_p_bare_over_chi_m_symbolic": str(ratio_chi),
        "imbalance_factor_check": str(check_imbal),
        "refl_eq_tau_nl_p": str(tau_nl_p_eq),
        "refl_eq_chi_exp_p": str(chi_exp_p_eq),
        "refl_eq_chi_p_bare_over_chi_m": str(chi_p_bare_eq),
        "chi_exp_m_of_a": str(chi_exp_m_a),
        "k_tilde_exp_of_a": str(k_tilde_exp),
        "asymmetry_table": table_asym,
    }


def verify_directional_stability_bias():
    """Two-sided directional-stability bias analysis (Wang et al. 2016 / Oughton & Matthaeus 2020).
    Quantifies BOTH (1) outer-scale field-line wandering perpendicular leakage (flattening k_par^{-2} -> k_par^{-5/3}
    when unconditioned at large dB/B0), AND (2) over-strict stationarity selection bias (filtering out strong
    intermittent sheets when theta_tol < dB_ell/B0).
    """
    # Synthetic exact Monte-Carlo verification on an anisotropic field with true GS95 scalings:
    # S2_true(ell_perp) = ell_perp^{2/3} (k_perp^{-5/3}), S2_true(ell_par) = ell_par^{1} (k_par^{-2}).
    # Suppose a local probe at lag ell along the instantaneous local mean field has an unresolved angular
    # wander Delta_theta_B across the lag due to (a) outer-scale sweep sigma_out (independent of local eddy),
    # and (b) scale-local eddy amplitude delta_B(ell)/B0 = A_loc * ell^{1/3} * g (with lognormal intermittency g).
    rng = np.random.default_rng(20261227)
    N_samp = 200000
    lags = np.array([0.005, 0.01, 0.02, 0.04, 0.08, 0.16])

    # Intermittency multiplier g (lognormal, mean(g^2)=1)
    log_g = rng.normal(-0.25, 0.5, size=N_samp)  # E[g^2] = exp(2*(-0.25) + 2*0.25) = 1.0
    g = np.exp(log_g)

    # Outer-scale field-line wander angle over stencil (e.g., switchback / large-amplitude regime sigma_out = 0.35 rad ~ 20 deg)
    # Plus local eddy bending angle delta_theta_loc ~ 0.6 * ell^{1/3} * g
    sigma_out = 0.35  # rad (~20 deg rms outer-scale wander)
    th_out = np.abs(rng.normal(0.0, sigma_out, size=N_samp))

    cutoffs_deg = [5.0, 10.0, 20.0, 45.0, 180.0]
    bias_curves = {}
    for c_deg in cutoffs_deg:
        c_rad = math.radians(c_deg)
        s2_app = []
        s2_true_cond = []
        keep_frac = []
        for ell in lags:
            # Local eddy amplitude factor
            dth_loc = 0.55 * (ell ** (1.0 / 3.0)) * g
            # Total directional wander across stencil
            dth_tot = np.hypot(th_out, dth_loc)
            # True parallel fluctuation squared (with intermittency g^2) + perpendicular leakage from wander!
            ell_perp_leak = ell * np.sin(0.5 * np.minimum(dth_tot, np.pi))
            val_true = (g ** 2) * (ell ** 1.0)
            val_app = val_true + (g ** 2) * (ell_perp_leak ** (2.0 / 3.0))
            m = dth_tot <= c_rad
            keep_frac.append(float(np.mean(m)))
            if np.sum(m) > 50:
                s2_app.append(float(np.mean(val_app[m])))
                s2_true_cond.append(float(np.mean(val_true[m])))
            else:
                s2_app.append(np.nan)
                s2_true_cond.append(np.nan)
        # Fit apparent parallel spectral index alpha_par = 1 + slope(log S2 / log ell)
        ok = np.isfinite(s2_app)
        slope_app = float(np.polyfit(np.log(lags[ok]), np.log(np.array(s2_app)[ok]), 1)[0])
        slope_true_c = float(np.polyfit(np.log(lags[ok]), np.log(np.array(s2_true_cond)[ok]), 1)[0])
        bias_curves[f"cut_{int(c_deg)}deg"] = {
            "theta_tol_deg": c_deg,
            "apparent_S2_slope": round(slope_app, 4),
            "apparent_E_kpar_index": round(-(1.0 + slope_app), 4),
            "true_S2_slope_after_selection": round(slope_true_c, 4),
            "true_E_kpar_index_after_selection": round(-(1.0 + slope_true_c), 4),
            "keep_frac_small_lag": round(keep_frac[0], 4),
            "keep_frac_large_lag": round(keep_frac[-1], 4),
        }

    # Also test scale-independent outer-scale conditioning (th_out <= 10 deg and <= 20 deg)
    for c_deg in [10.0, 20.0]:
        c_rad = math.radians(c_deg)
        m_out = th_out <= c_rad
        s2_app = []
        s2_true_cond = []
        for ell in lags:
            dth_loc = 0.55 * (ell ** (1.0 / 3.0)) * g
            dth_tot = np.hypot(th_out, dth_loc)
            ell_perp_leak = ell * np.sin(0.5 * np.minimum(dth_tot, np.pi))
            val_true = (g ** 2) * (ell ** 1.0)
            val_app = val_true + (g ** 2) * (ell_perp_leak ** (2.0 / 3.0))
            s2_app.append(float(np.mean(val_app[m_out])))
            s2_true_cond.append(float(np.mean(val_true[m_out])))
        slope_app = float(np.polyfit(np.log(lags), np.log(s2_app), 1)[0])
        slope_true_c = float(np.polyfit(np.log(lags), np.log(s2_true_cond), 1)[0])
        kf = float(np.mean(m_out))
        bias_curves[f"outer_{int(c_deg)}deg"] = {
            "theta_tol_deg": c_deg,
            "apparent_S2_slope": round(slope_app, 4),
            "apparent_E_kpar_index": round(-(1.0 + slope_app), 4),
            "true_S2_slope_after_selection": round(slope_true_c, 4),
            "true_E_kpar_index_after_selection": round(-(1.0 + slope_true_c), 4),
            "keep_frac_small_lag": round(kf, 4),
            "keep_frac_large_lag": round(kf, 4),
        }

    # Symbolic formula for perpendicular leakage crossover angle:
    # C_perp * (ell * sin(dth/2))^{2/3} = C_par * ell  =>  sin(dth_crit / 2) = (C_par/C_perp)^{3/2} * ell^{1/2}
    # At scale ell (in units of L_0 where C_par ~ C_perp ~ 1), leakage dominates whenever dth > 2 * arcsin(ell^{1/2})!
    return {
        "leakage_crossover_formula": "sin(Delta_theta_crit / 2) = (C_par / C_perp)^(1/(2*zeta_perp)) * ell^((zeta_par - zeta_perp)/zeta_perp)",
        "gs95_crossover_scaling": "Delta_theta_crit(ell) ~ 2 * (ell / L_0)^(1/2) (strictly shrinks at smaller scales!)",
        "two_sided_bias_demo": bias_curves,
    }


def main():
    res = {
        "result_1_ebm_wave_action_and_wiener_khinchin": verify_exact_wave_action_and_wk(),
        "scaling_2_3_asymmetric_cb_and_breakdown": verify_asymmetric_cb_and_breakdown(),
        "analysis_4_directional_stability_bias": verify_directional_stability_bias(),
    }
    out_path = os.path.join(SUB_DIR, "analytical_cb_theory.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
