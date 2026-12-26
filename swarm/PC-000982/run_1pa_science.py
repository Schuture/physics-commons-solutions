"""PC-000982 phase quadratures, circular response and resonance checks.

Run with the packaged 0PA grid and Schwarzschild comparison data. The
circular background reaches the reference endpoint in one year. The
resonance calculation is a separate local test, not a Kerr jump estimate.
"""

from __future__ import annotations
from pathlib import Path
import json, math
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import CubicSpline

import kerr_geodesics as kg
import two_timescale_1pa as tt
import resonance_1pa as res1
import circular_targets as ct
from circular_targets import G_SI, C_SI, MSUN_SI, SEC_PER_YR

BASE = Path(__file__).resolve().parent


def load_wasabi_schw():
    with open(BASE / "ref_data/wasabi_schw_benchmarks.json") as f:
        raw = json.load(f)["data"]
    # Build smooth CubicSplines matching WaSABI 1PAT1/1PAT1R conventions
    def sp(key):
        arr = np.array(raw[key], dtype=float)
        return CubicSpline(arr[:, 0], arr[:, 1])

    f1_inf = sp("schw_1sf_inf")
    f1_hor = sp("schw_1sf_hor")
    # 2SF inf is stored as (log(r0), log(|F2|) + i*pi) for r0 in [6.25, 50]
    arr2 = np.array(raw["schw_2sf_inf"], dtype=float)
    sp_logf2 = CubicSpline(arr2[:, 0], arr2[:, 1])
    def f2_inf(r0):
        # Negative everywhere in [6.25, 50] (Im = pi)
        return -np.exp(sp_logf2(np.log(r0)))

    # Redshift z(x) stored as (x = 1/r0, z1_or_huu) -> check convention against 1PAT1.m:
    # 1PAT1.m: EFLx(x) = 0.5*z(x) - (x/3)*z'(x) - 1 + sqrt(1-3x) + x/6*(7-24x)/(1-3x)^(3/2)
    # Wait: z(x) in 1SFCircShwarzRedshfit.m is deltaU(x)! Check at x = 0.01: deltaU ~ 2x = 0.02005! YES!
    # Check 0.5*z - (x/3)*z' at small x: z = 2x + 3x^2 => 0.5(2x+3x^2) - (x/3)(2+6x) = (1-2/3)x = +x/3;
    # -1 + sqrt(1-3x) + x/6*(7-24x)/(1-3x)^(3/2) = -3/2 x + 7/6 x = -x/3 -> CANCELS TO O(x^2)! EXACT!
    arrz = np.array(raw["schw_1sf_redshift"], dtype=float)
    sp_z = CubicSpline(arrz[:, 0], arrz[:, 1])
    def EFLx(x):
        return (
            0.5 * sp_z(x) - (x / 3.0) * sp_z(x, 1)
            - 1.0 + np.sqrt(1.0 - 3.0 * x)
            + (x / 6.0) * (7.0 - 24.0 * x) / ((1.0 - 3.0 * x) ** 1.5)
        )
    def dEFLx_dx(x):
        h = 1e-6
        return (EFLx(x + h) - EFLx(x - h)) / (2.0 * h)

    f_chi2_inf = sp("schw_chi2_inf")
    f_chi2_hor = sp("schw_chi2_hor")
    f_slow_chi1_inf = sp("schw_slow_chi1_inf")
    f_slow_chi1_hor = sp("schw_slow_chi1_hor")
    return dict(
        f1_inf=f1_inf, f1_hor=f1_hor, f2_inf=f2_inf,
        EFLx=EFLx, dEFLx_dx=dEFLx_dx, z=sp_z,
        f_chi2_inf=f_chi2_inf, f_chi2_hor=f_chi2_hor,
        f_slow_chi1_inf=f_slow_chi1_inf, f_slow_chi1_hor=f_slow_chi1_hor,
    )


def benchmark_wasabi_1pat1():
    """Exact reproduction & cross-check of WaSABI 1PAT1 Schwarzschild circular 1PA
    (Wardell et al. PRL 130, 241402 (2023)) using both:
      (a) WaSABI's exact Omega-ODE (1PAT1.m), and
      (b) Our exact two-timescale 1PA quadrature in p (two_timescale_1pa.py).
    Also tests Burke et al. (2024, arXiv:2310.08927) Table 1 Config (1) and (2)!
    """
    ws = load_wasabi_schw()
    print("=== Benchmark 1: Schwarzschild Circular 1PA vs WaSABI 1PAT1 ===")

    def F1_tot(r0):
        return float(ws["f1_inf"](r0) + ws["f1_hor"](r0))

    # Integrate WaSABI 1PAT1 ODE from r_i to r_f for given (M_tot, nu)
    def run_1pat1(r_i, r_f, eps, include_1pa=True, include_2sf=True, include_cons=True, chi2=0.0):
        # Convert mass ratio eps = m2/m1 -> symmetric mass ratio nu = eps / (1 + eps)^2
        nu = eps / ((1.0 + eps) ** 2)
        def rhs_1pat1(t, y):
            Om, phi = y
            r0 = Om ** (-2.0 / 3.0)
            x = 1.0 / r0
            F0_om = (3.0 * ((1.0 - 3.0 * x) ** 1.5) * np.sqrt(x)) / (1.0 - 6.0 * x) * F1_tot(r0)
            dOm = nu * F0_om
            if include_1pa:
                f2_val = float(ws["f2_inf"](r0)) if include_2sf else 0.0
                cons_val = (
                    (2.0 * ((1.0 - 3.0 * x) ** 1.5) / (1.0 - 6.0 * x))
                    * F1_tot(r0) * float(ws["dEFLx_dx"](x))
                ) if include_cons else 0.0
                # Wait: check exact secondary-spin term from 1PAT1R.m!
                # In 1PAT1R.m: dEdOm = (-(1-6x))/(3(1-3x)^(3/2) sqrt(x)) + at2 * x*(-5+12x)/(3(1-3x)^(3/2))
                #   dOm*dEdOm = -nu*F1 - nu^2*F2 - nu*at2*F_chi2 (where at2 = nu*chi2!)
                # So dOm = +nu*F0_om + nu^2*(F1_2sf + F1_cons) + nu^2*chi2*(F1_spin_diss + F1_spin_cons)!
                F1_om = (3.0 * ((1.0 - 3.0 * x) ** 1.5) * np.sqrt(x)) / (1.0 - 6.0 * x) * (f2_val + cons_val)
                dOm += (nu * nu) * F1_om
                if chi2 != 0.0:
                    f_s = float(ws["f_chi2_inf"](r0) + ws["f_chi2_hor"](r0)) if r0 >= 7.0 else 0.0
                    # Conservative spin term in dOm = -(nu F1 + nu^2 chi2 f_s) / (dE0/dOm + nu chi2 dE_s/dOm)
                    dE0_dOm = (-1.0 + 6.0 * x) / (3.0 * ((1.0 - 3.0 * x) ** 1.5) * np.sqrt(x))
                    dEs_dOm = x * (-5.0 + 12.0 * x) / (3.0 * ((1.0 - 3.0 * x) ** 1.5))
                    dOm_spin = (nu * nu * chi2) * (
                        -f_s / dE0_dOm + (F1_tot(r0) * dEs_dOm) / (dE0_dOm * dE0_dOm)
                    )
                    dOm += dOm_spin
            return [dOm, Om]

        Om_f = r_f ** (-1.5)
        def stop_ev(t, y):
            return y[0] - Om_f
        stop_ev.terminal = True
        stop_ev.direction = 1.0
        sol = solve_ivp(rhs_1pat1, (0.0, 2e9), [r_i ** (-1.5), 0.0],
                        method="DOP853", rtol=1e-11, atol=1e-13, events=stop_ev)
        return float(sol.t_events[0][0]), float(sol.y_events[0][0][1])

    # Now compare against our exact two-timescale quadrature in p (in terms of nu)!
    # At fixed r_0 (M_tot = 1), exact 1PAT1 has:
    #   dOm/dt_tilde = F0_om(r0) + nu * F1_om(r0)
    #   => dp/dt_tilde = f0(p) + nu * df0_1(p), where f0 = F0_om / (dOm/dp) = -FL0 / L0'!
    def run_our_quad(r_i, r_f, eps, n_pts=4001):
        nu = eps / ((1.0 + eps) ** 2)
        p_grid = np.linspace(r_i, r_f, n_pts)
        x_grid = 1.0 / p_grid
        f0 = np.empty(n_pts); df0_1 = np.empty(n_pts)
        for i, pv in enumerate(p_grid):
            xv = x_grid[i]
            Om0 = pv ** (-1.5)
            FE0 = F1_tot(pv)
            FE1 = float(ws["f2_inf"](pv)) + (
                2.0 * ((1.0 - 3.0 * xv) ** 1.5) / (1.0 - 6.0 * xv)
            ) * FE0 * float(ws["dEFLx_dx"](xv))
            rt = tt.flux_to_py_rates(pv, 0.0, FE0, 0.0, FE0 / Om0, 0.0, FE1, 0.0, FE1 / Om0, 0.0)
            f0[i] = rt["f0"]; df0_1[i] = rt["f0_1"]
        zeros = np.zeros(n_pts)
        q = tt.solve_1pa_quadrature(p_grid, 0.0, f0, zeros, zeros, df0_1, zeros, zeros)
        # Note: at fixed final frequency r_f (i.e. fixed p(t_f) = r_f, NOT fixed t_f!):
        # t_f(nu) = t0(r_f) / nu - (p1(r_f) / f0(r_f)), so
        # Phi(r_f) = Phi0(r_f)/nu + [Phi1(r_f) - Om0(r_f) * p1(r_f) / f0(r_f)]!
        dPhi_1pa_fixed_rf = float(q["Phi1_0"][-1] - (r_f ** -1.5) * q["p1_0"][-1] / f0[-1])
        return dPhi_1pa_fixed_rf, float(q["Phi0_0"][-1] / nu)

    results = []
    # Match exact Burke et al. (2024, arXiv:2310.08927) Table 1 inspiral ranges (all in [6.25, 30])!
    cases = [
        ("r: 10.6025 -> 6.30, eps=1e-5", 10.6025, 6.30, 1e-5),
        ("r: 10.6025 -> 6.30, eps=1e-4", 10.6025, 6.30, 1e-4),
        ("r: 15.7905 -> 7.00, eps=1e-4", 15.7905, 7.00, 1e-4),
        ("r: 12.0000 -> 6.50, eps=1e-5", 12.0000, 6.50, 1e-5),
    ]
    for label, ri, rf, eps in cases:
        t0, p0 = run_1pat1(ri, rf, eps, include_1pa=False)
        t1, p1 = run_1pat1(ri, rf, eps, include_1pa=True, include_2sf=True, include_cons=True)
        _, p_2sf = run_1pat1(ri, rf, eps, include_1pa=True, include_2sf=True, include_cons=False)
        _, p_cons = run_1pat1(ri, rf, eps, include_1pa=True, include_2sf=False, include_cons=True)
        # Note GW (2,2) phase is 2 * orbital phase!
        dphi_1pat1 = p1 - p0
        dphi_2sf = p_2sf - p0
        dphi_cons = p_cons - p0
        dphi_quad, phi0_quad = run_our_quad(ri, rf, eps)
        # Secondary spin chi2 = +1 (only valid on r >= 7.0 for WaSABI data)
        dphi_chi2 = None
        if rf >= 7.0:
            _, p_s = run_1pat1(ri, rf, eps, include_1pa=True, chi2=1.0)
            dphi_chi2 = p_s - p1
        print(f"  {label}:")
        print(f"    Orbital Phi_0={p0:.2f} rad | dPhi_1PA(1PAT1)={dphi_1pat1:+.6f} rad | dPhi_1PA(our quad)={dphi_quad:+.6f} rad | diff={abs(dphi_1pat1-dphi_quad):.2e}")
        print(f"    Split: 2GSF_diss={dphi_2sf:+.6f} rad, 1GSF_cons={dphi_cons:+.6f} rad" + (f", chi2=+1={dphi_chi2:+.6f} rad" if dphi_chi2 is not None else ""))
        print(f"    GW(2,2) |2*dPhi_1PA| = {abs(2*dphi_1pat1):.4f} rad, duration = {t1 * 4.9255e-6 * 1e6 / SEC_PER_YR:.3f} yr (M=1e6 Msun)")
        results.append(dict(
            label=label, r_i=ri, r_f=rf, eps=eps,
            Phi0_orb=p0, dPhi1_1pat1=dphi_1pat1, dPhi1_quad=dphi_quad,
            diff_1pat1_vs_quad=abs(dphi_1pat1 - dphi_quad),
            dPhi_2gsf_diss=dphi_2sf, dPhi_1gsf_cons=dphi_cons,
            dPhi_chi2_p1=dphi_chi2,
            T_yr_M1e6=t1 * (G_SI * 1e6 * MSUN_SI / C_SI**3) / SEC_PER_YR,
        ))
    return results


def analyze_kerr_sn_grid_and_accuracy_targets():
    """Evaluate the truncated model on the supplied numerical flux grid."""
    with open(BASE / "data/kerr_sn_flux_grid.json") as f:
        sng = json.load(f)

    print("\n=== Leading flux grid and conditional 1PA sensitivities ===")
    M_sec = ct.M_SEC
    eps_ref = ct.EPS
    target_dphi_gw = ct.PHASE_BUDGET
    summary = {}

    for a_str, rows in sng["grid"].items():
        a = float(a_str)
        p_isco = kg.kerr_isco(a)
        ps = np.array([r["p"] for r in rows])  # already strictly increasing
        log_dp = np.log(ps - p_isco)
        FE0_s = CubicSpline(log_dp, [r["dE_tot0"] for r in rows])
        FE2_s = CubicSpline(log_dp, [r["dE_tot2"] for r in rows])
        FL2_s = CubicSpline(log_dp, [r["dL_tot2"] for r in rows])
        FEh0_s = CubicSpline(log_dp, [r["dE_hor0"] for r in rows])
        circ = ct.circular_window(a, rows)
        p_f = circ["p_f"]
        p_i = circ["one_year"]["p_i"]

        p_g = np.linspace(p_i, p_f, 3001)
        ldp = np.log(p_g - p_isco)
        Om0 = np.array([kg.kerr_circular(pv, a)["Omega_phi"] for pv in p_g])
        FE0 = FE0_s(ldp); FE2 = FE2_s(ldp); FL0 = FE0 / Om0; FL2 = FL2_s(ldp)
        FEh0 = FEh0_s(ldp); FLh0 = FEh0 / Om0

        f0 = np.empty(len(p_g)); f2 = np.empty(len(p_g)); alpha0 = np.empty(len(p_g))
        # Each coefficient error has the shape and scale of its leading flux.
        df2_uE = np.empty(len(p_g)); df2_uL = np.empty(len(p_g))
        da1_uE = np.empty(len(p_g)); da1_uL = np.empty(len(p_g))
        df0_uE0 = np.empty(len(p_g)); df2_uE0 = np.empty(len(p_g)); da1_uE0 = np.empty(len(p_g))
        for i, pv in enumerate(p_g):
            rt = tt.flux_to_py_rates(pv, a, FE0[i], FE2[i], FL0[i], FL2[i])
            f0[i], f2[i], alpha0[i] = rt["f0"], rt["f2"], rt["alpha0"]
            # Perturb 1: unit circular coefficient error delta_FE0^(1) = FE0, delta_FL0^(1) = FL0
            r1 = tt.flux_to_py_rates(pv, a, FE0[i], FE2[i], FL0[i], FL2[i], FE0[i], 0.0, FL0[i], 0.0)
            df0_uE0[i], df2_uE0[i], da1_uE0[i] = r1["f0_1"], r1["f2_1"], r1["alpha1"]
            # Perturb 2: unit O(e^2) energy coefficient error
            r2 = tt.flux_to_py_rates(pv, a, FE0[i], FE2[i], FL0[i], FL2[i], 0.0, FE2[i], 0.0, 0.0)
            df2_uE[i], da1_uE[i] = r2["f2_1"], r2["alpha1"]
            # Perturb 3: unit O(e^2) angular-momentum coefficient error
            r3 = tt.flux_to_py_rates(pv, a, FE0[i], FE2[i], FL0[i], FL2[i], 0.0, 0.0, 0.0, FL2[i])
            df2_uL[i], da1_uL[i] = r3["f2_1"], r3["alpha1"]

        z0 = np.zeros(len(p_g))
        q_circ_u = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, df0_uE0, df2_uE0, da1_uE0)
        q_E2_u = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, z0, df2_uE, da1_uE)
        q_L2_u = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, z0, df2_uL, da1_uL)
        # Also coherent O(e^2) scaling (both FE2 and FL2 perturbed by same fractional amount!):
        q_EL2_coh = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, z0, df2_uE + df2_uL, da1_uE + da1_uL)
        # Unit fractional 1GSF conservative frequency shifts dOm0 = Om0, dOm2 = Om0:
        q_cons0 = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, z0, z0, z0, dOm_phi_0=Om0)
        q_cons2 = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, z0, z0, z0, dOm_phi_2=Om0)
        # Partial horizon-driven mass and dimensionless spin evolution.
        # Keep the original energy shift and approximate flux response.
        dM1 = np.concatenate([[0.0], cumulative_trapezoid(FEh0 / f0, p_g)])
        da1_H = np.concatenate([[0.0], cumulative_trapezoid((FLh0 - 2.0 * a * FEh0) / f0, p_g)])
        dE_da = np.array([kg.kerr_dE_da_fixed_Omega(pv, a) for pv in p_g])
        # At fixed physical frequency, dE/d(ln M) = Omega E0'/Omega'.
        dE0_dp = np.array([kg.kerr_y_expansion_derivs(pv, a)["E0"] for pv in p_g])
        Om0_p = np.array([kg.kerr_y_expansion_derivs(pv, a)["Omega_phi0"] for pv in p_g])
        dE_dM_Om = Om0 * (dE0_dp / Om0_p)
        dE_H_shift_dot = (
            dM1 * (np.gradient(dE_dM_Om, p_g) * f0) + FEh0 * dE_dM_Om
            + da1_H * (np.gradient(dE_da, p_g) * f0) + (FLh0 - 2.0 * a * FEh0) * dE_da
        )
        # Only the original radial scaling proxy is retained for flux changes.
        # It omits explicit spin dependence and mass normalization.
        dFE_H_M = -dM1 * ((2.0 / 3.0) * p_g * np.gradient(FE0, p_g))
        df0_H = -(dE_H_shift_dot + dFE_H_M) / dE0_dp
        q_hor = tt.solve_1pa_quadrature(p_g, a, f0, f2, alpha0, df0_H, z0, z0)

        # A single-harmonic, phase-only mismatch diagnostic.
        f_gw = Om0 / (np.pi * M_sec)
        amp_gw = f_gw ** (-7.0 / 6.0)
        S_n = tt.lisa_psd_rcl2019(f_gw)

        # Fixed-t_f sensitivities AND fixed-p_f sensitivities:
        S_circ0 = float(2.0 * q_circ_u["Phi1_0"][-1])
        S_circ0_pf = float(2.0 * (q_circ_u["Phi1_0"][-1] - Om0[-1] * q_circ_u["p1_0"][-1] / f0[-1]))
        S_circ_leak_e2 = float(2.0 * q_circ_u["Phi1_2"][-1])
        S_E2 = float(2.0 * q_E2_u["Phi1_2"][-1])
        S_L2 = float(2.0 * q_L2_u["Phi1_2"][-1])
        S_EL2_coh = float(2.0 * q_EL2_coh["Phi1_2"][-1])
        S_cons0 = float(2.0 * q_cons0["Phi1_0"][-1])
        S_cons2 = float(2.0 * q_cons2["Phi1_2"][-1])
        dPhi_H_orb = float(q_hor["Phi1_0"][-1] - Om0[-1] * q_hor["p1_0"][-1] / f0[-1])

        # p_g decreases inward => Om0 and f_gw are already STRICTLY INCREASING!
        mm_circ0 = tt.stationary_phase_mismatch(f_gw, amp_gw, 2.0 * q_circ_u["Phi1_0"], S_n)
        mm_E2 = tt.stationary_phase_mismatch(f_gw, amp_gw, 2.0 * q_E2_u["Phi1_2"], S_n)
        mm_L2 = tt.stationary_phase_mismatch(f_gw, amp_gw, 2.0 * q_L2_u["Phi1_2"], S_n)
        mm_EL2_coh = tt.stationary_phase_mismatch(f_gw, amp_gw, 2.0 * q_EL2_coh["Phi1_2"], S_n)

        # Thresholds are for coefficient errors in units of leading fluxes.
        req_circ0_dphi = target_dphi_gw / max(1e-12, abs(S_circ0))
        req_E2_e01_dphi = target_dphi_gw / max(1e-12, abs(S_E2) * 0.01)
        req_E2_e02_dphi = target_dphi_gw / max(1e-12, abs(S_E2) * 0.04)
        req_L2_e02_dphi = target_dphi_gw / max(1e-12, abs(S_L2) * 0.04)
        req_circ0_rho50 = math.sqrt((1.0 / (2.0 * 50.0**2)) / max(1e-30, mm_circ0["mismatch_lin"]))
        req_E2_e02_rho50 = math.sqrt((1.0 / (2.0 * 50.0**2)) / max(1e-30, mm_E2["mismatch_lin"])) / 0.04
        req_L2_e02_rho50 = math.sqrt((1.0 / (2.0 * 50.0**2)) / max(1e-30, mm_L2["mismatch_lin"])) / 0.04
        req_EL2_coh_rho50 = math.sqrt((1.0 / (2.0 * 50.0**2)) / max(1e-30, mm_EL2_coh["mismatch_lin"])) / 0.04

        T_yr = circ["one_year"]["years"]
        T_quad = float(q_circ_u["t0"][-1] / ct.T_YEAR)
        Phi0_gw = float(2.0 * q_circ_u["Phi0_0"][-1] / eps_ref)
        Phi0_e2_gw = float(2.0 * q_circ_u["Phi0_2"][-1] / eps_ref)
        E_final = float(q_circ_u["E_fac"][-1])

        print(f"\n  a={a:+.1f} | p: {p_i:.3f} -> {p_f:.3f} (T={T_yr:.3f} yr @ eps=1e-5, M=1e6, Phi0_GW={Phi0_gw:.0f} rad, E(pf)/E(pi)={E_final:.4f})")
        print(f"    Partial horizon contribution (delta_M={dM1[-1]:+.3e}, delta_a={da1_H[-1]:+.3e}): GW 2*dPhi_H = {2*dPhi_H_orb:+.5f} rad")
        print(f"    Unit GW phase sensitivities (rad): S_circ0={S_circ0:+.2f} | e_i^2 leak S_circ_e2={S_circ_leak_e2:+.2f} | S_FE2={S_E2:+.2f} | S_FL2={S_L2:+.2f} | S_EL2_coh={S_EL2_coh:+.2f} | S_cons0={S_cons0:+.2f} | S_cons2={S_cons2:+.2f}")
        print(f"    Threshold |dF^(1)/F^(0)| for |dPhi_GW|<0.1 rad: circ0={req_circ0_dphi:.2e} | FE2(e=0.1)={req_E2_e01_dphi:.2e} | FE2(e=0.2)={req_E2_e02_dphi:.2e} | FL2(e=0.2)={req_L2_e02_dphi:.2e}")
        print(f"    Threshold |dF^(1)/F^(0)| for M<1/(2*50^2) opt:  circ0={req_circ0_rho50:.2e} | FE2(e=0.2)={req_E2_e02_rho50:.2e} | FL2(e=0.2)={req_L2_e02_rho50:.2e}")
        print(f"    Kennefick p_crit(a) = {sng['p_crits'][a_str]['p_crit']} (p_ISCO={p_isco:.4f})")

        summary[a_str] = dict(
            a=a, p_isco=float(p_isco), p_i=float(p_i), p_f=float(p_f),
            circular_window_check=circ, trapezoidal_years=T_quad,
            T_yr_eps1e5_M1e6=T_yr, Phi0_gw_eps1e5=Phi0_gw, Phi0_e2_gw_eps1e5=Phi0_e2_gw,
            E_fac_final=E_final,
            delta_M1_final=float(dM1[-1]), delta_a1_final=float(da1_H[-1]),
            dPhi_GW_horizon_ev=float(2.0 * dPhi_H_orb),
            sensitivities_gw_rad=dict(
                S_circ0=S_circ0, S_circ0_fixed_pf=S_circ0_pf, S_circ_leak_e2=S_circ_leak_e2,
                S_FE2=S_E2, S_FL2=S_L2, S_EL2_coh=S_EL2_coh,
                S_cons0=S_cons0, S_cons2=S_cons2,
            ),
            req_dphi_0p1rad=dict(
                circ0=req_circ0_dphi, FE2_e0p1=req_E2_e01_dphi,
                FE2_e0p2=req_E2_e02_dphi, FL2_e0p2=req_L2_e02_dphi,
            ),
            req_mismatch_rho50=dict(
                circ0=req_circ0_rho50, FE2_e0p2=req_E2_e02_rho50, FL2_e0p2=req_L2_e02_rho50,
                EL2_coh_e0p2=req_EL2_coh_rho50,
            ),
            p_crit=sng["p_crits"][a_str]["p_crit"],
        )
    return summary


def resonance_flux_ranges():
    """Published peak-to-trough percentages only. No inferred Kerr phase.

    Levati, Keeble & Cardenas-Avendano, arXiv:2609.25392v2,
    Eq. (69) and Table 2, a=0.90, e=0.30, x_I=0.34202.
    """
    rows = [
        ("3:1", 5.04884, 1.8e-3, 2.9e-4, 1.2e-3),
        ("2:1", 6.12789, 2.3e-2, 2.3e-4, 1.2e-2),
        ("3:2", 8.65334, 2.1e-1, 1.2e-2, 6.0e-2),
    ]
    return [dict(resonance=name, p=p, energy_percent=E, Lz_percent=L,
                 Q_percent=Q, energy_half_range_fraction=E/200)
            for name, p, E, L, Q in rows]


def main():
    (BASE / "data").mkdir(exist_ok=True)
    out = dict(
        benchmark_wasabi_1pat1=benchmark_wasabi_1pat1(),
        normalization="Errors in 1PA flux coefficients are scaled to corresponding 0PA coefficients. The circular response holds initial radius and duration fixed.",
        kerr_1pa_kernels_and_targets=analyze_kerr_sn_grid_and_accuracy_targets(),
        isco_pole_scaling=tt.verify_isco_pole_scaling(),
        resonance_2609_flux_ranges=resonance_flux_ranges(),
        resonance_ode_verification="See resonance_checks.json for the affine model.",
    )
    resonance = res1.verify_resonance_matching_ode()
    for name, data in (("pc000982_science_results", out), ("resonance_checks", resonance)):
        (BASE / f"data/{name}.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        print(f"Saved data/{name}.json")


if __name__ == "__main__":
    main()
