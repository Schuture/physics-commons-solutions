#!/usr/bin/env python3
"""
PC-005782: Common or Distinct Launch Physics for Young-Star and Relativistic Black Hole Jets
============================================================================================
Self-contained analytical + numerical Kerr GRMHD pure-disk solver, cross-class empirical
discriminant test on real published catalogs (N=350 objects across YSOs, TDEs, BH XRBs,
cavity-power AGN/M87*, and Fermi-LAT blazars), full Monte Carlo uncertainty propagation,
and explicit numerical convergence & limiting-case benchmark suite.

Reproduce all tables, numbers, JSON summary, and figures from workspace root:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-005782/kerr_jet_analysis.py
"""
import os, json, math, time
import numpy as np
import pandas as pd
import mpmath as mp
from scipy import optimize
from scipy.special import roots_legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# =====================================================================
# CONSTANTS (CODATA / IAU 2015, CGS)
# =====================================================================
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
M_P = 1.67262192369e-24
SIGMA_T = 6.6524587321e-25
YR_S = 365.25 * 86400.0
L_EDD_PER_MSUN = 4.0 * math.pi * G_CGS * M_SUN * M_P * C_CGS / SIGMA_T  # 1.25707e38 erg/s
MSUN_YR_C2 = (M_SUN / YR_S) * C_CGS**2                                  # 5.66730e46 erg/s

DATA_DIR = "submission/PC-005782/data"
OUT_DIR = "submission/PC-005782"
os.makedirs(OUT_DIR, exist_ok=True)

# =====================================================================
# MODULE 1: EXACT KERR EQUATORIAL ORBITS, ALFVEN SURFACE & PURE-DISK MHD
# =====================================================================
def r_isco(a_star):
    """Exact Bardeen-Press-Teukolsky (1972) prograde/retrograde ISCO radius in r_g."""
    a = np.asarray(a_star, dtype=float)
    one_m_a2 = np.maximum(0.0, 1.0 - a**2)
    z1 = 1.0 + np.cbrt(one_m_a2) * (np.cbrt(1.0 + a) + np.cbrt(1.0 - a))
    z2 = np.sqrt(3.0 * a**2 + z1**2)
    sgn = np.where(a >= 0.0, 1.0, -1.0)
    return 3.0 + z2 - sgn * np.sqrt(np.maximum(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2)))

def kerr_circular_orbit(r, a_star):
    """
    Exact Kerr equatorial prograde circular orbit quantities at r >= r_ISCO(a*) (G=c=M=1):
      E_circ   = -u_t
      L_circ   =  u_phi
      Omega_K  = 1 / (r^{3/2} + a*)
      W        = 1 / u^t = E_circ - Omega_K * L_circ
      eps_bind = 1 - E_circ
    """
    r = np.asarray(r, dtype=float)
    a = np.asarray(a_star, dtype=float)
    r12 = np.sqrt(r)
    r32 = r * r12
    arg = r32 - 3.0 * r12 + 2.0 * a
    denom = r**0.75 * np.sqrt(arg)
    E_c = (r32 - 2.0 * r12 + a) / denom
    L_c = (r**2 - 2.0 * a * r12 + a**2) / denom
    Om_K = 1.0 / (r32 + a)
    W = denom / (r32 + a)
    eps_bind = 1.0 - E_c
    return E_c, L_c, Om_K, W, eps_bind

def kerr_metric_components(r, theta, a_star):
    """Exact Boyer-Lindquist metric components (g_tt, g_tphi, g_phiphi)."""
    st = math.sin(theta); ct = math.cos(theta)
    Sigma = r**2 + a_star**2 * ct**2
    Delta = r**2 - 2.0 * r + a_star**2
    A = (r**2 + a_star**2)**2 - a_star**2 * Delta * st**2
    g_tt = -(1.0 - 2.0 * r / Sigma)
    g_tphi = -2.0 * a_star * r * st**2 / Sigma
    g_phiphi = A * st**2 / Sigma
    return g_tt, g_tphi, g_phiphi

def solve_kerr_alfven_and_light_surface(r0, a_star, lam_gr, theta_A=math.pi/4.0, mu0=1.0, tol=1e-13):
    """
    Solve the EXACT Kerr-metric outer light surface r_L(theta_A) and Alfvén surface r_A(theta_A)
    along a field line anchored at r0 >= r_ISCO(a*) with Omega_F = Omega_K(r0; a*) and
    exact Killing invariants E = mu0*W + lam_gr*Om_K*L_c, L = lam_gr*L_c, L_tilde = L/E.

    In stationary axisymmetric ideal GRMHD (Takahashi+1990 Eq. 14):
      Outer light surface: k_0(r_L, theta_A) = -(g_tt + 2*Om_F*g_tphi + Om_F^2*g_phiphi) = 0
      Alfvén regularity:   (g_tphi + Om_F*g_phiphi) + L_tilde*(g_tt + Om_F*g_tphi) = 0
                           <=> L_tilde = -(g_tphi + Om_F*g_phiphi) / (g_tt + Om_F*g_tphi)
    Notice the exact Newtonian limit (r >> 1): g_tt=-1, g_tphi=0, g_phiphi=R^2 => L_tilde = R_A^2 Om_F
    and E -> 1 => (R_A / r0)^2 = lam_gr, while in GR R_A < R_L strictly!
    """
    _, L_c, Om_F, W, _ = kerr_circular_orbit(r0, a_star)
    E_tot = float(mu0 * W + lam_gr * Om_F * L_c)
    L_tot = float(lam_gr * L_c)
    L_tilde = L_tot / E_tot

    def k0_func(r):
        g_tt, g_tphi, g_pp = kerr_metric_components(r, theta_A, a_star)
        return -(g_tt + 2.0 * Om_F * g_tphi + Om_F**2 * g_pp)

    def alfven_func(r):
        g_tt, g_tphi, g_pp = kerr_metric_components(r, theta_A, a_star)
        return (g_tphi + Om_F * g_pp) + L_tilde * (g_tt + Om_F * g_tphi)

    r_H = 1.0 + math.sqrt(max(0.0, 1.0 - a_star**2))
    r_L_guess = 1.0 / (Om_F * math.sin(theta_A))
    # Scan grid from just outside horizon to beyond light cylinder to bracket outer light surface & outer Alfvén surface
    r_grid = np.geomspace(r_H + 1e-4, max(r_L_guess * 4.0, r0 * 4.0), 400)
    k0_vals = np.array([k0_func(rv) for rv in r_grid])
    # Outer light surface: last sign change from k0 > 0 to k0 < 0
    idx_k0 = np.where((k0_vals[:-1] > 0.0) & (k0_vals[1:] <= 0.0))[0]
    r_L = optimize.brentq(k0_func, r_grid[idx_k0[-1]], r_grid[idx_k0[-1] + 1], xtol=tol, rtol=tol)

    # Outer Alfvén surface: lies inside (r_peak_k0, r_L) where alfven_func crosses from <0 to >0
    sub_grid = np.geomspace(r_H + 1e-4, r_L, 400)
    af_vals = np.array([alfven_func(rv) for rv in sub_grid])
    idx_af = np.where((af_vals[:-1] < 0.0) & (af_vals[1:] >= 0.0))[0]
    r_A = optimize.brentq(alfven_func, sub_grid[idx_af[-1]], sub_grid[idx_af[-1] + 1], xtol=tol, rtol=tol)
    R_A = r_A * math.sin(theta_A)
    R_L = r_L * math.sin(theta_A)
    # Exact proper axial Killing radius varpi = sqrt(g_phiphi) at (r_A, theta_A), (r_L, theta_A), and (r0, pi/2)
    _, _, gpp_A = kerr_metric_components(r_A, theta_A, a_star)
    _, _, gpp_L = kerr_metric_components(r_L, theta_A, a_star)
    _, _, gpp_0 = kerr_metric_components(r0, math.pi / 2.0, a_star)
    varpi_A = math.sqrt(gpp_A)
    varpi_L = math.sqrt(gpp_L)
    varpi_0 = math.sqrt(gpp_0)
    # Angle-independent upper bound on (varpi_A / varpi_0)^2 across all theta_A in (0, pi/2]:
    # Since k_0(r_L) = 0 => Om_F^2 g_phiphi <= -g_tt - 2 Om_F g_tphi < 1 + O(2r/Sigma) and
    # strictly in Boyer-Lindquist for prograde equatorial anchor at r_ISCO: varpi_L <= 1/Om_F
    # (for a* >= 0, g_tphi <= 0 and -g_tt <= 1, giving exact upper ceiling varpi_L <= 1/Om_F as r_L -> inf or polar limit;
    # at finite r_L, exact max over theta_A is attained at theta_A -> 0 where varpi_L -> 1/Om_F).
    varpi_bound_sq = (1.0 / (Om_F * varpi_0))**2
    return {
        'r_A': float(r_A), 'r_L': float(r_L), 'R_A': float(R_A), 'R_L': float(R_L),
        'R_A_over_R_L': float(R_A / R_L), 'R_A_over_r0_sq': float((R_A / r0)**2),
        'varpi_A': float(varpi_A), 'varpi_L': float(varpi_L), 'varpi_0': float(varpi_0),
        'varpi_A_over_varpi0_sq': float((varpi_A / varpi_0)**2),
        'varpi_L_over_varpi0_sq': float((varpi_L / varpi_0)**2),
        'varpi_bound_sq': float(varpi_bound_sq),
        'L_tilde_OmF': float(L_tilde * Om_F), 'E_tot': E_tot
    }

def kerr_bp_gamma_inf(r0, a_star, lam_gr, mu0=1.0, sigma_inf=0.0):
    _, L_c, Om_K, W, _ = kerr_circular_orbit(r0, a_star)
    return (mu0 * W + lam_gr * Om_K * L_c) / (1.0 + sigma_inf)

def kerr_bp_required_lambda(r0, a_star, gamma_inf, mu0=1.0, sigma_inf=0.0):
    _, L_c, Om_K, W, _ = kerr_circular_orbit(r0, a_star)
    return ((1.0 + sigma_inf) * gamma_inf - mu0 * W) / (Om_K * L_c)

def find_max_omega_L():
    """Find exact global maximum C_max = max_{a* in [-1,1), r0 >= r_ISCO} Omega_K(r0)*L_circ(r0) to 50-digit precision."""
    mp.mp.dps = 50
    def r_isco_mp(a):
        z1 = 1 + mp.cbrt(1 - a**2) * (mp.cbrt(1 + a) + mp.cbrt(1 - a))
        z2 = mp.sqrt(3 * a**2 + z1**2)
        return 3 + z2 - mp.sqrt((3 - z1) * (3 + z1 + 2 * z2))
    def omL_isco_mp(a):
        r = r_isco_mp(a)
        r12 = mp.sqrt(r); r32 = r * r12
        L_c = (r**2 - 2 * a * r12 + a**2) / (r**mp.mpf('0.75') * mp.sqrt(r32 - 3 * r12 + 2 * a))
        Om_K = 1 / (r32 + a)
        return Om_K * L_c
    # Solve d(omL_isco)/da = 0 via high-precision bisection/secant on derivative
    def domL_da(a):
        h = mp.mpf('1e-18')
        return (omL_isco_mp(a + h) - omL_isco_mp(a - h)) / (2 * h)
    a_lo, a_hi = mp.mpf('0.998'), mp.mpf('0.9999')
    for _ in range(120):
        a_mid = mp.mpf('0.5') * (a_lo + a_hi)
        if domL_da(a_mid) > 0:
            a_lo = a_mid
        else:
            a_hi = a_mid
    a_peak = float(mp.mpf('0.5') * (a_lo + a_hi))
    ri_peak = float(r_isco_mp(mp.mpf('0.5') * (a_lo + a_hi)))
    c_max = float(omL_isco_mp(mp.mpf('0.5') * (a_lo + a_hi)))
    mono_ok = True
    for a_chk in [-0.9, 0.0, 0.5, 0.9, a_peak, 0.9999]:
        ri = float(r_isco(a_chk))
        rr = ri * np.geomspace(1.0, 100.0, 500)
        _, lc, om, _, _ = kerr_circular_orbit(rr, a_chk)
        if np.any(np.diff(om * lc) > 1e-12):
            mono_ok = False
    return a_peak, ri_peak, c_max, mono_ok

def kerr_jed_annulus_exact(a_star, r_in, r_out, lam_gr, f_J=1.0, mu0=1.0, sigma_inf=0.0, n_quad=64):
    """
    Exact integrated Kerr Jet-Emitting Disk (JED) over launch annulus [r_in, r_out]
    satisfying stationary axisymmetric Kerr Killing energy and angular-momentum conservation:
      d(Mdot * L_circ - G)/dr = L_wind * dMdot/dr   with dG/dr = (1 - f_J) * Mdot * dL_circ/dr, G(r_in)=0
      d(Mdot * E_circ - Om_K * G)/dr = E_wind * dMdot/dr + dL_disk_true/dr
    Using the exact Kerr orbit identity dE_circ/dr = Om_K * dL_circ/dr, the true local Page-Thorne+JED
    radiative emission (reproducing Shakura-Sunyaev 3GM*Mdot/(2r^2)*(1-sqrt(r_in/r)) at f_J=0) is:
      dL_disk_true/dr = c^2 * [ -G(r) * dOm_K/dr - (mu0 - 1) * W * dMdot/dr ]
    where G(r)/(Mdot_in) = (1 - f_J) * L_in / (p + 1) * [ (L_circ/L_in)^{p+1} - 1 ], p = f_J/(lam_gr - 1).
    Integrated over [r_in, r_out], exact global energy conservation is:
      eta_jet + eta_rad_true + eta_visc_out = (E_out - E_in) - f_m * (1 - E_out)
    where eta_visc_out = Om_K(r_out) * G(r_out) / (Mdot_in * c^2) is the outward viscous energy flux
    across r_out (which vanishes as r_out -> inf, where eta_rad_net = eta_rad_true + eta_visc_out).
    """
    E_in, L_in, _, _, eps_in = kerr_circular_orbit(r_in, a_star)
    E_out, L_out, Om_out, _, eps_out = kerr_circular_orbit(r_out, a_star)
    p_exp = f_J / (lam_gr - 1.0)
    f_m_exact = (L_out / L_in)**p_exp - 1.0

    nodes, weights = roots_legendre(n_quad)
    u_a, u_b = math.log(r_in), math.log(r_out)
    u = 0.5 * (u_b - u_a) * nodes + 0.5 * (u_b + u_a)
    du_w = 0.5 * (u_b - u_a) * weights
    r = np.exp(u)
    E_c, L_c, Om_K, W, _ = kerr_circular_orbit(r, a_star)

    r12 = np.sqrt(r); r32 = r * r12
    dLc_dr = (r**2 - 6.0*r + 8.0*a_star*r12 - 3.0*a_star**2) * (r32 + a_star) / (
        2.0 * r**1.75 * (r32 - 3.0*r12 + 2.0*a_star)**1.5
    )
    dOmK_dr = -1.5 * r12 / (r32 + a_star)**2
    dLc_du = r * dLc_dr
    dOmK_du = r * dOmK_dr

    mdot_ratio = (L_c / L_in)**p_exp
    dmdot_du = mdot_ratio * (p_exp / L_c) * dLc_du
    # Exact dimensionless viscous torque G(r) / Mdot_in with zero torque at r_in
    G_over_Mdot_in = (1.0 - f_J) * (L_in / (p_exp + 1.0)) * ((L_c / L_in)**(p_exp + 1.0) - 1.0)
    G_out_over_Mdot_in = (1.0 - f_J) * (L_in / (p_exp + 1.0)) * ((L_out / L_in)**(p_exp + 1.0) - 1.0)
    eta_visc_out = float(Om_out * G_out_over_Mdot_in)

    E_wind = mu0 * W + lam_gr * Om_K * L_c
    eta_jet = float(np.sum(du_w * (E_wind - 1.0) * dmdot_du))
    # True local Page-Thorne+JED radiative emission integrated over [r_in, r_out]
    eta_rad_true = float(np.sum(du_w * (-G_over_Mdot_in * dOmK_du - (mu0 - 1.0) * W * dmdot_du)))
    # Net dissipative energy release (local radiation + outward viscous energy flux across r_out)
    eta_rad_net = eta_rad_true + eta_visc_out
    f_m_num = float(np.sum(du_w * dmdot_du))

    avail_energy = (E_out - E_in) - f_m_exact * (1.0 - E_out)
    cons_residual = abs((eta_jet + eta_rad_true + eta_visc_out) - avail_energy)
    gamma_avg = (1.0 + eta_jet / f_m_exact) / (1.0 + sigma_inf) if f_m_exact > 0 else 1.0
    return {
        'f_m_exact': float(f_m_exact), 'f_m_num': f_m_num,
        'eta_jet': eta_jet, 'eta_rad': eta_rad_true, 'eta_visc_out': eta_visc_out,
        'eta_rad_net': eta_rad_net, 'avail_energy': float(avail_energy),
        'cons_residual': float(cons_residual),
        'eta_pot': float(eta_jet / eps_in), 'eta_rad_over_eps': float(eta_rad_true / eps_in),
        'gamma_avg': float(gamma_avg),
        'K_avg': float((gamma_avg - 1.0) / eps_in), 'eps_in': float(eps_in)
    }

def solve_relativistic_nozzle(sigma_M, f_col=1.0, tol=1e-13):
    """
    Exact cold relativistic magnetized nozzle acceleration (Michel 1969; Begelman & Li 1994;
    Komissarov+2007/2009) parameterized cleanly by the physical asymptotic poloidal flux-bunching
    factor f_col = (B_p R^2)_L / (B_p R^2)_inf >= 1:
      - f_col = 1: exact Michel (1969) split-monopole: mu = (1 + sigma_M^{2/3})^{3/2},
                   u_inf = sigma_M^{1/3}, Gamma_inf = sqrt(1 + sigma_M^{2/3}), sigma_inf = sigma_M^{2/3}.
      - f_col > 1: collimated magnetic nozzle (differential poloidal field-line bunching):
                   exact super-fast root of sqrt(1 + u^2) * (1 + sigma_M / (f_col * u)) = mu.
    """
    u_fast = sigma_M**(1.0 / 3.0)
    mu_tot = (1.0 + sigma_M**(2.0 / 3.0))**1.5
    if f_col <= 1.0:
        u_inf = u_fast
    else:
        def eq_u(u):
            return math.sqrt(1.0 + u**2) * (1.0 + sigma_M / (f_col * u)) - mu_tot
        u_lo = max(u_fast, (sigma_M / f_col)**(1.0 / 3.0))
        u_inf = u_lo if eq_u(u_lo) >= 0 else optimize.brentq(eq_u, u_lo, mu_tot, xtol=tol, rtol=tol)
    gamma_inf = math.sqrt(1.0 + u_inf**2)
    sigma_inf = (mu_tot / gamma_inf) - 1.0
    return {
        'sigma_M': float(sigma_M), 'f_col': float(f_col), 'mu_tot': float(mu_tot),
        'gamma_inf': float(gamma_inf), 'sigma_inf': float(sigma_inf),
        'conv_eff': float((gamma_inf - 1.0) / (mu_tot - 1.0))
    }

# =====================================================================
# MODULE 2: BENCHMARKS & CONVERGENCE SUITE
# =====================================================================
def run_benchmarks_and_convergence():
    print("\n=== MODULE 1 & 2: EXACT KERR GRMHD BENCHMARKS & CONVERGENCE ===")
    a_peak, ri_peak, c_max, mono_ok = find_max_omega_L()
    print(f"Exact global max of Omega_K*L_circ: C_max = {c_max:.10f} at a* = {a_peak:.8f}, r_ISCO = {ri_peak:.8f} r_g (monotone in r0: {mono_ok})")

    # Benchmark 1: Newtonian BP82 limit at r0 = 1e5 r_g
    lam_test = 5.0
    _, _, _, _, eps_b = kerr_circular_orbit(1e5, 0.0)
    g_inf = kerr_bp_gamma_inf(1e5, 0.0, lam_test, mu0=1.0, sigma_inf=0.0)
    K_num = (g_inf - 1.0) / eps_b
    bp_rel_err = abs(K_num - (2.0 * lam_test - 3.0)) / (2.0 * lam_test - 3.0)
    # Also check Kerr Alfvén surface Newtonian limit: (R_A / r0)^2 -> lam_test!
    alf_newt = solve_kerr_alfven_and_light_surface(1e5, 0.0, lam_test, theta_A=math.pi/2.0)
    alf_newt_err = abs(alf_newt['R_A_over_r0_sq'] - lam_test) / lam_test
    print(f"Benchmark [Newtonian BP82, r0=1e5 r_g, lam=5]: K_GR={K_num:.8f} (err={bp_rel_err:.2e}), (R_A/r0)^2={alf_newt['R_A_over_r0_sq']:.6f} (err={alf_newt_err:.2e})")

    # Benchmark 2: Exact Kerr Alfvén-surface confinement inside light cylinder R_A < R_L
    alf_kerr_table = []
    for a_v in [0.0, 0.7, 0.998]:
        ri = float(r_isco(a_v))
        for lv in [3.0, 10.0, 30.0]:
            af = solve_kerr_alfven_and_light_surface(ri, a_v, lv, theta_A=math.pi/4.0)
            alf_kerr_table.append({'a_star': a_v, 'r0': ri, 'lam_GR': lv, **af})

    # Benchmark 3: Exact Michel (1969) split-monopole limit
    m_res = solve_relativistic_nozzle(1e6, f_col=1.0)
    michel_ratio = m_res['gamma_inf'] / (1e6**(1.0/3.0))
    print(f"Benchmark [Michel 1969, sigma_M=1e6, f_col=1]: Gamma_inf={m_res['gamma_inf']:.6f}, ratio={michel_ratio:.8f}")

    # Convergence Table 1: Kerr JED Quadrature (N_q = 8..256; we rely on N_q=64 and run through 256)
    ri_998 = float(r_isco(0.998))
    quad_conv = []
    for nq in [8, 16, 32, 64, 128, 256]:
        res = kerr_jed_annulus_exact(0.998, ri_998, 100.0, lam_gr=15.0, f_J=0.5, n_quad=nq)
        quad_conv.append({
            'n_quad': nq, 'f_m_err': abs(res['f_m_num'] - res['f_m_exact']),
            'eta_jet': res['eta_jet'], 'eta_rad': res['eta_rad'],
            'eta_visc_out': res['eta_visc_out'], 'eta_rad_net': res['eta_rad_net'],
            'energy_cons_residual': res['cons_residual'], 'gamma_avg': res['gamma_avg']
        })

    # Verify exact Shakura-Sunyaev / Page-Thorne limit at f_J=0 and strict eta_rad_tilde > 1 - f_J at f_J in (0,1), p > 0
    jed_ss = kerr_jed_annulus_exact(0.0, float(r_isco(0.0)), 1e5, lam_gr=15.0, f_J=0.0, n_quad=128)
    jed_rad_excess = kerr_jed_annulus_exact(0.998, ri_998, 1000.0 * ri_998, lam_gr=3.0, f_J=0.5, n_quad=128)
    alf_polar = solve_kerr_alfven_and_light_surface(ri_998, 0.998, 30.0, theta_A=math.radians(1.0))
    print(f"Benchmark [Page-Thorne f_J=0, a*=0, r_out=1e5]: eta_rad={jed_ss['eta_rad']:.8f}, eps_bind={jed_ss['eps_in']:.8f}, res={jed_ss['cons_residual']:.2e}")
    print(f"Benchmark [Kerr JED radiation excess, a*=0.998, f_J=0.5, lam=3, r_out=1000 r_ISCO]: eta_rad/eps={jed_rad_excess['eta_rad_over_eps']:.5f} (> 1-f_J=0.5), eta_pot={jed_rad_excess['eta_pot']:.5f} (< f_J=0.5)")
    print(f"Benchmark [Polar Alfvén, a*=0.998, lam=30, theta_A=1 deg]: (R_A/r0)^2={alf_polar['R_A_over_r0_sq']:.3f}, (varpi_A/varpi0)^2={alf_polar['varpi_A_over_varpi0_sq']:.4f} <= bound {alf_polar['varpi_bound_sq']:.4f}")

    # Convergence Table 2: Relativistic Nozzle & Kerr Alfvén Root-Finder tolerance (1e-4..1e-14)
    wind_conv = []
    ref_w = solve_relativistic_nozzle(50.0, f_col=10.0, tol=1e-15)
    ref_a = solve_kerr_alfven_and_light_surface(ri_998, 0.998, 25.0, theta_A=math.pi/4.0, tol=1e-15)
    for tol in [1e-4, 1e-6, 1e-9, 1e-12, 1e-14]:
        w = solve_relativistic_nozzle(50.0, f_col=10.0, tol=tol)
        af = solve_kerr_alfven_and_light_surface(ri_998, 0.998, 25.0, theta_A=math.pi/4.0, tol=tol)
        wind_conv.append({
            'tol': tol, 'gamma_inf': w['gamma_inf'], 'err_gamma': abs(w['gamma_inf'] - ref_w['gamma_inf']),
            'R_A_over_R_L': af['R_A_over_R_L'], 'err_RA': abs(af['R_A_over_R_L'] - ref_a['R_A_over_R_L'])
        })

    # Spin table across a* in [-1, 0.998]
    spin_table = []
    for a in [-1.0, 0.0, 0.5, 0.7, 0.9, 0.95, 0.99, 0.998]:
        ri = float(r_isco(a))
        _, L_c, Om_K, W, eps_b = kerr_circular_orbit(ri, a)
        spin_table.append({
            'a_star': a, 'r_ISCO': float(ri), 'eps_bind': float(eps_b),
            'W_ISCO': float(W), 'OmL_ISCO': float(Om_K * L_c),
            'lam_min': float((1.0 - W) / (Om_K * L_c)),
            'lam_G2': float((2.0 - W) / (Om_K * L_c)),
            'lam_G8': float((8.0 - W) / (Om_K * L_c)),
            'lam_G13': float((13.0 - W) / (Om_K * L_c)),
            'Gmax_YSO_fm0121_frad0': float(1.0 + eps_b / 0.121),
            'Gmax_YSO_fm0121_frad05': float(1.0 + 0.5 * eps_b / 0.121),
            'fm_max_G8_frad0': float(eps_b / 7.0), 'fm_max_G13_frad0': float(eps_b / 12.0),
        })
    return {
        'a_peak_OmL': a_peak, 'r_ISCO_peak_OmL': ri_peak, 'C_max_OmL': c_max, 'monotone_OmL': mono_ok,
        'bp82_rel_err': float(bp_rel_err), 'alfven_newt_rel_err': float(alf_newt_err),
        'michel_ratio_1e6': float(michel_ratio),
        'kerr_alfven_table': alf_kerr_table,
        'quad_convergence': quad_conv, 'wind_convergence': wind_conv, 'spin_table': spin_table
    }

# =====================================================================
# MODULE 3: EMPIRICAL CROSS-CLASS DISCRIMINANT & COMPOSITION SQUEEZE
# =====================================================================
def analyze_blazars_composition_squeeze(df_blz):
    Prad = 10.0**df_blz['log_Prad'].values
    Pe = 10.0**df_blz['log_Pe'].values
    PB = 10.0**df_blz['log_PB'].values
    Pp = 10.0**df_blz['log_Pp'].values
    Ldisk = 10.0**df_blz['log_Ldisk'].values
    Gamma = df_blz['Gamma'].values
    has_M = df_blz['log_MBH'].notna().values
    Ledd = np.where(has_M, 10.0**df_blz['log_MBH'].values * L_EDD_PER_MSUN, np.nan)

    Pjet_ep = Prad + Pe + PB + Pp
    Pjet_ep_cons = np.maximum(Prad, Pe + PB + Pp)
    Pjet_pair = Prad + Pe + PB
    Pjet_rad_only = Prad

    # Two explicit physical lower bounds on proton fraction f_p = n_p / n_e:
    # (1) Survival floor: jet cannot radiate >50% of total power (P_e + P_B + f_p P_p >= P_rad)
    fp_surv = np.clip((Prad - Pe - PB) / Pp, 0.0, 1.0)
    # (2) Compton-rocket braking cap (Sikora & Madejski 2000; Ghisellini & Tavecchio 2010):
    #     n_pm / n_p <= 20 <=> f_p = 1 / (1 + 2 n_pm/n_p) >= 1/41 = 0.0244, combined with survival floor
    fp_CR20 = np.maximum(fp_surv, 1.0 / 41.0)

    R_ep = Pjet_ep / Ldisk
    R_ep_cons = Pjet_ep_cons / Ldisk
    R_pair = Pjet_pair / Ldisk
    R_rad = Pjet_rad_only / Ldisk

    det_results = {}
    for label, a_val, eta_rad in [
        ('a0_frad05', 0.0, 0.5 * float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])),
        ('a07_eta01', 0.7, 0.10),
        ('a09_eta01', 0.9, 0.10),
        ('a0998_eta01', 0.998, 0.10),
        ('a0998_eta03_NT', 0.998, 0.30),
        ('a0998_JED_frad02', 0.998, 0.2 * float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])),
    ]:
        eps_b = float(kerr_circular_orbit(r_isco(a_val), a_val)[4])
        R_ceil = max(0.0, eps_b / eta_rad - 1.0)
        fp_disk_max = (R_ceil * Ldisk - (Prad + Pe + PB)) / Pp
        viol_mask = fp_disk_max < 1.0
        pos_fp = fp_disk_max[viol_mask & (fp_disk_max > 0)]
        med_npm_np = float(np.median((1.0 - pos_fp) / (2.0 * pos_fp))) if len(pos_fp) > 0 else float('inf')
        det_results[label] = {
            'a_star': a_val, 'eps_bind': eps_b, 'eta_rad': eta_rad, 'R_JL_ceil': R_ceil,
            'frac_viol_ep': float(np.mean(R_ep > R_ceil)),
            'frac_viol_ep_cons': float(np.mean(R_ep_cons > R_ceil)),
            'frac_viol_pair_floor': float(np.mean(R_pair > R_ceil)),
            'frac_viol_rad_only': float(np.mean(R_rad > R_ceil)),
            'frac_strict_BZ_surv': float(np.mean(fp_disk_max < fp_surv)),
            'frac_strict_BZ_CR20': float(np.mean(fp_disk_max < fp_CR20)),
            'median_req_pairs_per_proton_if_viable': med_npm_np
        }

    # Spin-independent sub-Eddington pure-disk bound on VERIFIED Nature VizieR M_BH (N=191)
    sub_Ld = Ldisk[has_M]; sub_Ledd = Ledd[has_M]
    sub_Pep = Pjet_ep[has_M]; sub_Pep_c = Pjet_ep_cons[has_M]
    sub_Ppair = Pjet_pair[has_M]; sub_Prad = Pjet_rad_only[has_M]
    lam_Edd_disk = sub_Ld / sub_Ledd
    mdot_req_ep = (sub_Ld + sub_Pep) / sub_Ledd
    mdot_req_ep_cons = (sub_Ld + sub_Pep_c) / sub_Ledd
    mdot_req_pair = (sub_Ld + sub_Ppair) / sub_Ledd
    mdot_req_rad = (sub_Ld + sub_Prad) / sub_Ledd

    # Exact Kerr lever arm & kinetic boost
    lam_998_s0 = kerr_bp_required_lambda(r_isco(0.998), 0.998, Gamma, sigma_inf=0.0)
    lam_998_s1 = kerr_bp_required_lambda(r_isco(0.998), 0.998, Gamma, sigma_inf=1.0)
    lam_070_s0 = kerr_bp_required_lambda(r_isco(0.7), 0.7, Gamma, sigma_inf=0.0)
    lam_000_s0 = kerr_bp_required_lambda(r_isco(0.0), 0.0, Gamma, sigma_inf=0.0)
    K_998 = (Gamma - 1.0) / float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])
    K_070 = (Gamma - 1.0) / float(kerr_circular_orbit(r_isco(0.7), 0.7)[4])
    K_000 = (Gamma - 1.0) / float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])

    # Hierarchical MC uncertainty propagation + explicit convergence table (N_MC = 1k..100k; rely on 50k, verify at 100k)
    N = len(df_blz)
    mc_conv = []
    mc_50k = {}
    for nmc in [1000, 5000, 20000, 50000, 100000]:
        rng_c = np.random.default_rng(42)
        idx = rng_c.integers(0, N, size=nmc)
        a_draw = rng_c.uniform(0.5, 0.998, size=nmc)
        _, _, _, _, eps_draw = kerr_circular_orbit(r_isco(a_draw), a_draw)
        frad_draw = rng_c.uniform(0.3, 0.9, size=nmc)
        dL = rng_c.normal(0.0, 0.30, size=nmc)  # factor 2 uncertainty on L_disk (G14)
        dP = rng_c.normal(0.0, 0.30, size=nmc)  # factor 2 uncertainty on P_jet
        dM = rng_c.normal(0.0, 0.40, size=nmc)  # virial M_BH dispersion ~0.4-0.5 dex

        Ld_mc = Ldisk[idx] * 10.0**dL
        Pr_mc = Prad[idx] * 10.0**dP
        Pe_mc = Pe[idx] * 10.0**dP
        PB_mc = PB[idx] * 10.0**dP
        Pp_mc = Pp[idx] * 10.0**dP
        P_ep_mc = Pr_mc + Pe_mc + PB_mc + Pp_mc
        P_pair_mc = Pr_mc + Pe_mc + PB_mc

        R_ceil_mc = (1.0 - frad_draw) / frad_draw
        fp_surv_mc = np.clip((Pr_mc - Pe_mc - PB_mc) / Pp_mc, 0.0, 1.0)
        fp_cr20_mc = np.maximum(fp_surv_mc, 1.0 / 41.0)
        fp_max_mc = (R_ceil_mc * Ld_mc - (Pr_mc + Pe_mc + PB_mc)) / Pp_mc

        idx_m = rng_c.integers(0, len(sub_Ld), size=nmc)
        mdot_ep_mc = (sub_Ld[idx_m]*10.0**dL + sub_Pep[idx_m]*10.0**dP) / (sub_Ledd[idx_m]*10.0**dM)
        mdot_pair_mc = (sub_Ld[idx_m]*10.0**dL + sub_Ppair[idx_m]*10.0**dP) / (sub_Ledd[idx_m]*10.0**dM)
        rec = {
            'n_mc': nmc,
            'p_viol_ep': float(np.mean((P_ep_mc / Ld_mc) > R_ceil_mc)),
            'p_viol_pair': float(np.mean((P_pair_mc / Ld_mc) > R_ceil_mc)),
            'p_viol_rad': float(np.mean((Pr_mc / Ld_mc) > R_ceil_mc)),
            'p_strict_bz_surv': float(np.mean(fp_max_mc < fp_surv_mc)),
            'p_strict_bz_CR20': float(np.mean(fp_max_mc < fp_cr20_mc)),
            'p_superEdd_ep': float(np.mean(mdot_ep_mc > 1.0)),
            'p_superEdd_pair': float(np.mean(mdot_pair_mc > 1.0)),
            'med_eta_pot_ep': float(np.median(frad_draw * (P_ep_mc / Ld_mc))),
            'med_K': float(np.median((Gamma[idx] - 1.0) / eps_draw)),
        }
        mc_conv.append(rec)
        if nmc == 50000:
            mc_50k = rec

    return {
        'N_total': int(N), 'N_with_MBH': int(np.sum(has_M)),
        'median_log_MBH_verified': float(np.nanmedian(df_blz['log_MBH'])),
        'median_R_JL_ep': float(np.median(R_ep)), 'iqr_R_JL_ep': [float(np.percentile(R_ep, 25)), float(np.percentile(R_ep, 75))],
        'median_R_JL_ep_cons': float(np.median(R_ep_cons)),
        'median_R_JL_pair': float(np.median(R_pair)), 'iqr_R_JL_pair': [float(np.percentile(R_pair, 25)), float(np.percentile(R_pair, 75))],
        'median_R_JL_rad': float(np.median(R_rad)), 'iqr_R_JL_rad': [float(np.percentile(R_rad, 25)), float(np.percentile(R_rad, 75))],
        'median_lambda_Edd_disk': float(np.median(lam_Edd_disk)),
        'iqr_lambda_Edd_disk': [float(np.percentile(lam_Edd_disk, 25)), float(np.percentile(lam_Edd_disk, 75))],
        'median_mdot_req_ep_EddNT': float(np.median(mdot_req_ep)),
        'iqr_mdot_req_ep_EddNT': [float(np.percentile(mdot_req_ep, 25)), float(np.percentile(mdot_req_ep, 75))],
        'frac_superEdd_ep': float(np.mean(mdot_req_ep > 1.0)),
        'frac_superEdd_ep_cons': float(np.mean(mdot_req_ep_cons > 1.0)),
        'frac_superEdd_pair': float(np.mean(mdot_req_pair > 1.0)),
        'frac_superEdd_rad': float(np.mean(mdot_req_rad > 1.0)),
        'median_Gamma': float(np.median(Gamma)),
        'median_K_a0998': float(np.median(K_998)), 'median_K_a070': float(np.median(K_070)), 'median_K_a000': float(np.median(K_000)),
        'median_lam_GR_a0998_s0': float(np.median(lam_998_s0)), 'median_lam_GR_a0998_s1': float(np.median(lam_998_s1)),
        'median_lam_GR_a070_s0': float(np.median(lam_070_s0)), 'median_lam_GR_a000_s0': float(np.median(lam_000_s0)),
        'median_fm_max_a0998': float(np.median(1.0 / K_998)),
        'deterministic_scenarios': det_results,
        'mc_50k_summary': mc_50k, 'mc_convergence': mc_conv
    }

def analyze_cavity_agn(df_cav):
    eps_0 = float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])
    eps_07 = float(kerr_circular_orbit(r_isco(0.7), 0.7)[4])
    eps_09 = float(kerr_circular_orbit(r_isco(0.9), 0.9)[4])
    eps_998 = float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])

    eta_raw = 10.0**(df_cav['log_Pjet'].values - df_cav['log_Mdot_c2'].values)
    df_out = df_cav.copy()
    df_out['eta_jet_raw'] = eta_raw

    rng = np.random.default_rng(123)
    nmc = 50000
    m87_row = df_cav[df_cav['dataset'] == 'EHT_M87'].iloc[0]
    logP_m87 = rng.normal(m87_row['log_Pjet'], m87_row['log_Pjet_err_hi'], size=nmc)
    logM_m87 = rng.uniform(math.log10(3e-4 * MSUN_YR_C2), math.log10(20e-4 * MSUN_YR_C2), size=nmc)
    eta_m87 = 10.0**(logP_m87 - logM_m87)
    m87_stats = {
        'median_eta_jet': float(np.median(eta_m87)),
        'ci68_eta_jet': [float(np.percentile(eta_m87, 16)), float(np.percentile(eta_m87, 84))],
        'p_viol_a0': float(np.mean(eta_m87 > eps_0)),
        'p_viol_a07': float(np.mean(eta_m87 > eps_07)),
        'p_viol_a09': float(np.mean(eta_m87 > eps_09)),
        'p_viol_a0998': float(np.mean(eta_m87 > eps_998)),
        'p_viol_absolute_eta1': float(np.mean(eta_m87 > 1.0)),
    }

    bondi_stats = {}
    for dset in ['Merloni+2007', 'Russell+2013']:
        sub = df_out[df_out['dataset'] == dset]
        e_arr = sub['eta_jet_raw'].values
        res_d = {'N': int(len(sub)), 'median_eta_Bondi': float(np.median(e_arr)),
                 'max_eta_Bondi': float(np.max(e_arr)), 'max_object': str(sub.loc[sub['eta_jet_raw'].idxmax(), 'name'])}
        for fB in [1.0, 0.3, 0.1, 0.01]:
            res_d[f'frac_viol_a0_fB{fB}'] = float(np.mean((e_arr / fB) > eps_0))
            res_d[f'frac_viol_a0998_fB{fB}'] = float(np.mean((e_arr / fB) > eps_998))
            res_d[f'frac_viol_eta1_fB{fB}'] = float(np.mean((e_arr / fB) > 1.0))
        bondi_stats[dset] = res_d
    return {'m87_eht_horizon': m87_stats, 'bondi_samples': bondi_stats}

def analyze_yso_xrb_tde(df_yso, df_xrb, df_tde):
    yso_summary = {}
    for cls, grp in df_yso.groupby('yso_class'):
        lam_bp = 0.5 * (grp['K_boost'].values + 3.0)
        yso_summary[cls] = {
            'N': int(len(grp)),
            'median_f_m': float(np.median(grp['f_m'])),
            'iqr_f_m': [float(np.percentile(grp['f_m'], 25)), float(np.percentile(grp['f_m'], 75))],
            'median_K': float(np.median(grp['K_boost'])),
            'iqr_K': [float(np.percentile(grp['K_boost'], 25)), float(np.percentile(grp['K_boost'], 75))],
            'p95_K': float(np.percentile(grp['K_boost'], 95)),
            'median_eta_pot': float(np.median(grp['eta_pot'])),
            'median_eta_surf': float(np.median(grp['eta_surf'])),
            'max_eta_surf': float(np.max(grp['eta_surf'])),
            'median_lam_BP': float(np.median(lam_bp)),
            'p95_lam_BP': float(np.percentile(lam_bp, 95)),
        }
    lam_all = 0.5 * (df_yso['K_boost'].values + 3.0)
    # Explicit sensitivity to inner truncation radius R_in/R_* in {1.5, 3.0, 5.0} across ALL 79 YSOs
    rin_sens = {}
    for rin_mult in [1.5, 3.0, 5.0]:
        # K_boost scales linearly with R_in/R_* (since Phi_in = GM/(2 R_in)); eta_pot also scales linearly with R_in/R_*
        scale = rin_mult / df_yso['R_in_Rstar'].values
        K_s = df_yso['K_boost'].values * scale
        eta_s = df_yso['eta_pot'].values * scale
        rin_sens[f'Rin_{rin_mult}Rstar'] = {
            'median_K': float(np.median(K_s)), 'p95_K': float(np.percentile(K_s, 95)),
            'median_eta_pot': float(np.median(eta_s)), 'frac_eta_gt1': float(np.mean(eta_s > 1.0))
        }
    yso_summary['ALL_YSO'] = {
        'N': int(len(df_yso)),
        'median_f_m': float(np.median(df_yso['f_m'])),
        'iqr_f_m': [float(np.percentile(df_yso['f_m'], 25)), float(np.percentile(df_yso['f_m'], 75))],
        'p10_f_m': float(np.percentile(df_yso['f_m'], 10)),
        'median_K': float(np.median(df_yso['K_boost'])),
        'iqr_K': [float(np.percentile(df_yso['K_boost'], 25)), float(np.percentile(df_yso['K_boost'], 75))],
        'p95_K': float(np.percentile(df_yso['K_boost'], 95)),
        'median_eta_pot': float(np.median(df_yso['eta_pot'])),
        'iqr_eta_pot': [float(np.percentile(df_yso['eta_pot'], 25)), float(np.percentile(df_yso['eta_pot'], 75))],
        'frac_eta_pot_gt1': float(np.mean(df_yso['eta_pot'] > 1.0)),
        'median_eta_surf': float(np.median(df_yso['eta_surf'])),
        'max_eta_surf': float(np.max(df_yso['eta_surf'])),
        'frac_eta_surf_gt1': float(np.mean(df_yso['eta_surf'] > 1.0)),
        'median_lam_BP': float(np.median(lam_all)),
        'p95_lam_BP': float(np.percentile(lam_all, 95)),
        'R_in_sensitivity': rin_sens
    }

    xrb_records = []
    for _, row in df_xrb.iterrows():
        if not np.isfinite(row['Gamma']): continue
        a_mid = 0.5 * (row['a_star_lo'] + row['a_star_hi'])
        eps_lo = float(kerr_circular_orbit(r_isco(row['a_star_lo']), row['a_star_lo'])[4])
        eps_hi = float(kerr_circular_orbit(r_isco(row['a_star_hi']), row['a_star_hi'])[4])
        eps_mid = float(kerr_circular_orbit(r_isco(a_mid), a_mid)[4])
        K_mid = (row['Gamma'] - 1.0) / eps_mid
        K_min = (row['Gamma_lo'] - 1.0) / eps_hi
        K_max = (row['Gamma_hi'] - 1.0) / eps_lo
        lam_min_s0 = float(kerr_bp_required_lambda(r_isco(row['a_star_hi']), row['a_star_hi'], row['Gamma_lo'], sigma_inf=0.0))
        lam_mid_s0 = float(kerr_bp_required_lambda(r_isco(a_mid), a_mid, row['Gamma'], sigma_inf=0.0))
        lam_mid_s1 = float(kerr_bp_required_lambda(r_isco(a_mid), a_mid, row['Gamma'], sigma_inf=1.0))
        eta_pot_est = None
        if np.isfinite(row['log_Pjet']) and np.isfinite(row['log_Ldisk']):
            eta_rad_x = 0.05 if row['xrb_state'] == 'Steady_Hard' or '1348' in row['name'] else 0.10
            Mdot_c2 = 10.0**row['log_Ldisk'] / eta_rad_x
            eta_pot_est = float(10.0**row['log_Pjet'] / (eps_mid * Mdot_c2))
        xrb_records.append({
            'name': row['name'], 'state': row['xrb_state'], 'Gamma': float(row['Gamma']),
            'Gamma_ci': [float(row['Gamma_lo']), float(row['Gamma_hi'])],
            'a_range': [float(row['a_star_lo']), float(row['a_star_hi'])],
            'K_mid': float(K_mid), 'K_min_conservative': float(K_min), 'K_max': float(K_max),
            'lam_GR_min_s0': lam_min_s0, 'lam_GR_mid_s0': lam_mid_s0, 'lam_GR_mid_s1': lam_mid_s1,
            'fm_max_mid': float(eps_mid / max(row['Gamma'] - 1.0, 1e-9)),
            'fm_max_conservative': float(eps_hi / max(row['Gamma_lo'] - 1.0, 1e-9)),
            'eta_pot_est': eta_pot_est
        })

    # 4U 1543-47 dedicated MC (Zhang+2025: exact split-lognormal matching 5th=4.6, 50th=8.0, 95th=20.4; a* ~ U(0.67, 0.98))
    rng_u = np.random.default_rng(77)
    nmc_u = 50000
    z_u = rng_u.standard_normal(nmc_u)
    sig_lo = math.log(8.0 / 4.6) / 1.64485
    sig_hi = math.log(20.4 / 8.0) / 1.64485
    gam_4u = 8.0 * np.exp(np.where(z_u < 0, sig_lo * z_u, sig_hi * z_u))
    a_4u = rng_u.uniform(0.67, 0.98, size=nmc_u)
    ri_4u = r_isco(a_4u)
    _, _, _, _, eps_4u = kerr_circular_orbit(ri_4u, a_4u)
    K_4u = (gam_4u - 1.0) / eps_4u
    lam_4u_s0 = kerr_bp_required_lambda(ri_4u, a_4u, gam_4u, sigma_inf=0.0)
    lam_4u_s1 = kerr_bp_required_lambda(ri_4u, a_4u, gam_4u, sigma_inf=1.0)
    fm_max_4u = eps_4u / (gam_4u - 1.0)
    u1543_mc = {
        'median_K': float(np.median(K_4u)),
        'ci90_K': [float(np.percentile(K_4u, 5)), float(np.percentile(K_4u, 95))],
        'median_lam_s0': float(np.median(lam_4u_s0)),
        'ci90_lam_s0': [float(np.percentile(lam_4u_s0, 5)), float(np.percentile(lam_4u_s0, 95))],
        'median_lam_s1': float(np.median(lam_4u_s1)),
        'median_fm_max': float(np.median(fm_max_4u)),
        'p95_fm_max': float(np.percentile(fm_max_4u, 95)),
        'prob_K_exceeds_YSO_p95': float(np.mean(K_4u > float(np.percentile(df_yso['K_boost'], 95)))),
        'prob_fm_below_YSO_median': float(np.mean(fm_max_4u < float(np.median(df_yso['f_m'])))),
        'prob_fm_below_YSO_p10': float(np.mean(fm_max_4u < float(np.percentile(df_yso['f_m'], 10)))),
    }

    tde_valid = df_tde[df_tde['beta'].notna()].copy()
    tde_det = tde_valid[~tde_valid['is_limit']].copy()
    tde_lim = tde_valid[tde_valid['is_limit']].copy()
    eps_0 = float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])
    eps_998 = float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])
    tde_K_a0 = (tde_valid['Gamma'].values - 1.0) / eps_0
    tde_K_a998 = (tde_valid['Gamma'].values - 1.0) / eps_998
    tde_K_det_a0 = (tde_det['Gamma'].values - 1.0) / eps_0
    Mdot_c2_tde_fid = (tde_valid['mdot_launch_Edd'].values * (10**6.5 * L_EDD_PER_MSUN)) / 0.10
    eta_pot_tde_a0 = (10.0**tde_valid['log_Pjet_est'].values) / (eps_0 * Mdot_c2_tde_fid)
    Mdot_c2_det_fid = (tde_det['mdot_launch_Edd'].values * (10**6.5 * L_EDD_PER_MSUN)) / 0.10
    eta_pot_det_a0 = (10.0**tde_det['log_Pjet_est'].values) / (eps_0 * Mdot_c2_det_fid)
    tde_summary = {
        'N_with_beta': int(len(tde_valid)),
        'N_detections': int(len(tde_det)),
        'N_lower_limits': int(len(tde_lim)),
        'beta_range_all': [float(tde_valid['beta'].min()), float(tde_valid['beta'].max())],
        'beta_range_detections': [float(tde_det['beta'].min()), float(tde_det['beta'].max())],
        'beta_peak_max_detections': float(tde_det['beta_peak'].max()) if 'beta_peak' in tde_det.columns else float(tde_det['beta'].max()),
        'beta_range_limits': [float(tde_lim['beta'].min()), float(tde_lim['beta'].max())],
        'Gamma_range': [float(tde_valid['Gamma'].min()), float(tde_valid['Gamma'].max())],
        'K_range_a0': [float(np.min(tde_K_a0)), float(np.max(tde_K_a0))],
        'K_range_det_a0': [float(np.min(tde_K_det_a0)), float(np.max(tde_K_det_a0))],
        'K_range_a0998': [float(np.min(tde_K_a998)), float(np.max(tde_K_a998))],
        'median_eta_pot_a0_fidM65': float(np.nanmedian(eta_pot_tde_a0)),
        'max_eta_pot_a0_fidM65': float(np.nanmax(eta_pot_tde_a0)),
        'max_eta_pot_det_a0_fidM65': float(np.nanmax(eta_pot_det_a0)),
        'all_within_pure_disk': bool(np.nanmax(eta_pot_tde_a0) < 1.0 and np.max(tde_K_a0) < 1.0)
    }
    return {'yso': yso_summary, 'xrb': xrb_records, 'xrb_4U1543_mc': u1543_mc, 'tde': tde_summary}

# =====================================================================
# MODULE 4: CLEAN PUBLICATION-GRADE FIGURES
# =====================================================================
def make_figures(df_yso, df_xrb, df_tde, df_blz, df_cav, results):
    plt.rcParams.update({'font.size': 10, 'axes.labelsize': 10.5, 'axes.titlesize': 11, 'legend.fontsize': 7.8})

    # --- FIGURE 1: Unified Dimensionless Plane (K vs eta_pot) ---
    fig, ax = plt.subplots(figsize=(8.8, 6.0), dpi=180)
    K_grid = np.geomspace(1e-4, 5e3, 400)
    ax.axhspan(1.0, 1e3, color='#ffd6d6', alpha=0.36, zorder=0, label=r'Pure-disk energy forbidden ($\tilde{\eta}_{\rm pot}>1$, BZ required)')
    ax.axhline(1.0, color='#b30000', lw=2.0, zorder=3)
    yso_fm_med = results['cross_class']['yso']['ALL_YSO']['median_f_m']
    yso_fm_p10 = results['cross_class']['yso']['ALL_YSO']['p10_f_m']
    ax.axvline(1.0 / yso_fm_med, color='#1b7837', lw=1.6, ls='--', zorder=3,
               label=fr'YSO median $f_m$ ceiling $\mathcal{{K}}=1/f_{{m,\rm med}}={1/yso_fm_med:.1f}$')
    ax.axvspan(1.0 / yso_fm_p10, 5e3, color='#fff2cc', alpha=0.35, zorder=0,
               label=fr'Baryon-starved regime ($\mathcal{{K}}>1/f_{{m,\rm p10}}={1/yso_fm_p10:.1f}$)')
    for fm_g, lx in [(0.1, 0.25), (0.01, 1.5), (1e-3, 18.0)]:
        ax.plot(K_grid, fm_g * K_grid, color='gray', lw=0.7, ls=':', alpha=0.7, zorder=1)
        ax.text(lx, fm_g * lx * 1.32, fr'$f_m={fm_g:g}$', fontsize=7.5, color='#555555', rotation=28)

    yso_styles = {
        'Class_0_Protostar': ('o', '#1f77b4', 'YSO: Class 0 (Podio+21, N=11)'),
        'Class_II_CTTS': ('s', '#2ca02c', 'YSO: Class II CTTS (Nisini+18, N=37)'),
        'Herbig_AeBe': ('D', '#17becf', 'YSO: Herbig Ae/Be (Ellerbroek+13/14, N=2)'),
        'Massive_YSO': ('^', '#006d2c', 'YSO: Massive YSOs (Purser+21, N=29)'),
    }
    for cls, (mk, col, lbl) in yso_styles.items():
        sub = df_yso[df_yso['yso_class'] == cls]
        ax.scatter(sub['K_boost'], sub['eta_pot'], marker=mk, c=col, s=26, alpha=0.82, edgecolors='k', lw=0.3, label=lbl, zorder=4)

    eps_07 = float(kerr_circular_orbit(r_isco(0.7), 0.7)[4])
    eps_998 = float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])
    tde_v = df_tde[df_tde['beta'].notna()]
    tde_det = tde_v[~tde_v['is_limit']]
    tde_lim = tde_v[tde_v['is_limit']]
    for sub_t, filled, lbl_t in [
        (tde_det, True, f'TDE outflows: measured (Cendes+24, N={len(tde_det)})'),
        (tde_lim, False, f'TDE outflows: lower limits (Cendes+24, N={len(tde_lim)})'),
    ]:
        tK = (sub_t['Gamma'].values - 1.0) / eps_07
        Md = (sub_t['mdot_launch_Edd'].values * (10**6.5 * L_EDD_PER_MSUN)) / 0.10
        te = (10.0**sub_t['log_Pjet_est'].values) / (eps_07 * Md)
        if filled:
            ax.scatter(tK, te, marker='v', c='#ff7f0e', s=52, alpha=0.95, edgecolors='k', lw=0.6, label=lbl_t, zorder=5)
        else:
            ax.scatter(tK, te, marker='v', facecolors='none', edgecolors='#ff7f0e', s=52, alpha=0.95, lw=1.2, label=lbl_t, zorder=5)
            for xv, yv in zip(tK, te):
                ax.annotate('', xy=(xv * 1.9, yv * 1.9), xytext=(xv, yv),
                            arrowprops=dict(arrowstyle='->', color='#ff7f0e', lw=0.8, alpha=0.8), zorder=4)

    xrb_offsets = {'Cygnus X-1': (8, -12), 'MAXI J1348-630': (-86, 4), 'GRS 1915+105': (-62, -20)}
    for rec in results['cross_class']['xrb']:
        if rec['eta_pot_est'] is not None:
            mk = 'P' if rec['state'] == 'Steady_Hard' else '*'
            col = '#9467bd' if rec['state'] == 'Steady_Hard' else '#d62728'
            short = rec['name'].split(' (')[0]
            ax.scatter(rec['K_mid'], rec['eta_pot_est'], marker=mk, c=col, s=115 if mk=='*' else 90,
                       edgecolors='k', lw=0.6, zorder=6)
            dx, dy = xrb_offsets.get(short, (6, 4))
            ax.annotate(short, (rec['K_mid'], rec['eta_pot_est']), xytext=(dx, dy),
                        textcoords='offset points', fontsize=7.8, fontweight='bold', color=col,
                        bbox=dict(facecolor='white', alpha=0.78, edgecolor='none', pad=0.8), zorder=9)

    u4_ci = results['cross_class']['xrb_4U1543_mc']['ci90_K']
    u4_med = results['cross_class']['xrb_4U1543_mc']['median_K']
    ax.errorbar([u4_med], [0.55], xerr=[[u4_med - u4_ci[0]], [u4_ci[1] - u4_med]],
                fmt='*', color='#e31a1c', ms=13, elinewidth=2.0, capsize=4, zorder=7,
                label=r'4U 1543-47 XRB (Zhang+25, $\Gamma\approx 8$, $K$ 90% CI; $y$ arb.)')
    ax.annotate('4U 1543-47\n(K only; y arb.)', (u4_med, 0.55), xytext=(12, -28),
                textcoords='offset points', fontsize=7.5, fontweight='bold', color='#e31a1c',
                bbox=dict(facecolor='#fff2cc', alpha=0.85, edgecolor='none', pad=0.8), zorder=9)

    m87_eta = results['cavity_agn']['m87_eht_horizon']['median_eta_jet'] / eps_07
    m87_K = (3.0 - 1.0) / eps_07
    ax.scatter([m87_K], [m87_eta], marker='X', c='#000000', s=125, edgecolors='white', lw=0.8,
               label=r'M87* EHT horizon $\dot{M}$ (EHT VIII, $a_*=0.7$)', zorder=8)
    ax.annotate('M87* (EHT)', (m87_K, m87_eta), xytext=(-46, 8), textcoords='offset points', fontsize=8, fontweight='bold')

    Prad = 10.0**df_blz['log_Prad'].values
    Pe = 10.0**df_blz['log_Pe'].values
    PB = 10.0**df_blz['log_PB'].values
    Pp = 10.0**df_blz['log_Pp'].values
    Ldisk = 10.0**df_blz['log_Ldisk'].values
    blz_K = (df_blz['Gamma'].values - 1.0) / eps_998
    blz_eta_ep = (0.10 / eps_998) * ((Prad + Pe + PB + Pp) / Ldisk)
    blz_eta_pair = (0.10 / eps_998) * ((Prad + Pe + PB) / Ldisk)
    ax.scatter(blz_K, blz_eta_ep, marker='o', c='#e41a1c', s=18, alpha=0.65, edgecolors='none',
               label=r'Fermi blazars ($e^-p$, $f_p=1$, $a_*=0.998$, N=217)', zorder=5)
    ax.scatter(blz_K, blz_eta_pair, marker='o', facecolors='none', edgecolors='#377eb8', s=20, alpha=0.72, lw=0.8,
               label=r'Fermi blazars (pure $e^\pm$, $f_p=0$, $a_*=0.998$)', zorder=5)

    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(5e-4, 3e2); ax.set_ylim(2e-4, 3e2)
    ax.set_xlabel(r'Dimensionless Kinetic Boost $\mathcal{K} \equiv (\Gamma_\infty - 1)c^2 / \Phi_{\rm in}$  [YSO: $(v_{\rm jet}/v_K)^2$]')
    ax.set_ylabel(r'Potential-Normalized Jet Efficiency $\tilde{\eta}_{\rm pot} \equiv P_{\rm jet} / (\dot{M}_{\rm acc}\Phi_{\rm in})$')
    ax.set_title('Unified Cross-Class Jet Launch Diagnostic: YSOs vs. TDEs vs. BH XRBs vs. AGN')
    ax.legend(loc='upper left', ncol=1, framealpha=0.94, fontsize=7.0)
    ax.grid(True, which='major', alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig1_dimensionless_plane.png'))
    plt.close(fig)

    # --- FIGURE 2: Composition-Energetics Squeeze + Exact Kerr Lever Arm ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.9), dpi=180)
    fp_grid = np.geomspace(1e-4, 1.0, 220)
    n_pair_per_p = (1.0 - fp_grid) / (2.0 * fp_grid)
    for a_val, eta_r, col, ls, lbl in [
        (0.0, 0.5*float(kerr_circular_orbit(r_isco(0.0), 0.0)[4]), '#000000', ':', r'$a_*=0,\ f_{\rm rad}=0.5$ ($R_{\rm ceil}=1.0$)'),
        (0.9, 0.10, '#377eb8', '--', r'$a_*=0.9,\ \eta_{\rm rad}=0.10$ ($R_{\rm ceil}=0.56$)'),
        (0.998, 0.10, '#e41a1c', '-', r'$a_*=0.998,\ \eta_{\rm rad}=0.10$ ($R_{\rm ceil}=2.21$)'),
        (0.998, 0.30, '#984ea3', '-.', r'$a_*=0.998,\ \eta_{\rm rad}=0.30$ (NT, $R_{\rm ceil}=0.07$)'),
    ]:
        eps_b = float(kerr_circular_orbit(r_isco(a_val), a_val)[4])
        R_ceil = max(0.0, eps_b / eta_r - 1.0)
        vfrac = [np.mean(((Prad + Pe + PB + fp * Pp) / Ldisk) > R_ceil) for fp in fp_grid]
        ax1.plot(n_pair_per_p, vfrac, color=col, ls=ls, lw=2.0, label=lbl)
    ax1.axvline(20.0, color='#ff7f00', lw=1.8, ls='--', label=r'Compton-rocket cap ($n_\pm/n_p \lesssim 20$)')
    ax1.axvspan(20.0, 1e4, color='#ff7f00', alpha=0.14)
    ax1.set_xscale('log'); ax1.set_xlim(1e-2, 2e3); ax1.set_ylim(0, 1.04)
    ax1.set_xlabel(r'Pair-to-Proton Ratio $n_\pm / n_p = (1 - f_p)/(2 f_p)$')
    ax1.set_ylabel('Fraction of 217 Blazars Violating Pure-Disk Bound')
    ax1.set_title('Composition–Energetics Squeeze on Fermi Blazars')
    ax1.legend(loc='lower left', fontsize=7.6)
    ax1.grid(True, alpha=0.25)

    a_grid = np.linspace(-0.99, 0.998, 300)
    ri_g = r_isco(a_grid)
    ax2.axhspan(1.8, 3.51, color='#2ca02c', alpha=0.28, label=r'YSO empirical $\lambda_{\rm BP}$ (IQR–95th pct: 1.8–3.5)')
    for gam, s_inf, col, ls, lbl in [
        (1.5, 0.0, '#9467bd', ':', r'Steady hard XRB ($\Gamma=1.5,\ \sigma_\infty=0$)'),
        (4.6, 0.0, '#ff7f00', '--', r'4U 1543-47 95% min ($\Gamma=4.6,\ \sigma_\infty=0$)'),
        (8.0, 0.0, '#e31a1c', '-', r'4U 1543-47 median ($\Gamma=8.0,\ \sigma_\infty=0$)'),
        (13.0, 0.0, '#b30000', '-', r'Blazar median ($\Gamma=13,\ \sigma_\infty=0$)'),
        (13.0, 1.0, '#67000d', '-.', r'Blazar median ($\Gamma=13,\ \sigma_\infty=1$)'),
    ]:
        ax2.plot(a_grid, kerr_bp_required_lambda(ri_g, a_grid, gam, sigma_inf=s_inf), color=col, ls=ls, lw=1.9, label=lbl)
    ax2.set_yscale('log'); ax2.set_xlim(-1.0, 1.0); ax2.set_ylim(1.0, 260.0)
    ax2.set_xlabel(r'Black Hole Dimensionless Spin $a_*$')
    ax2.set_ylabel(r'Minimum Kerr Disk Lever Arm $\lambda_{\rm GR} = L/L_{\rm circ}(r_{\rm ISCO})$')
    ax2.set_title(r'Exact Kerr Lever-Arm Lower Bound vs. YSO Empirical Band')
    ax2.legend(loc='upper right', fontsize=7.5)
    ax2.grid(True, which='both', alpha=0.22)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig2_composition_squeeze.png'))
    plt.close(fig)

    # --- FIGURE 3: Cavity AGN & M87* + Kerr JED Launch-Zone Integration ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7), dpi=180)
    eps_0 = float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])
    eps_998 = float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])
    x_line = np.geomspace(1e42, 1e47, 100)
    ax1.plot(x_line, x_line, 'k-', lw=1.8, label=r'$\eta_{\rm jet}=1$ (no-ergosphere ceiling)')
    ax1.plot(x_line, eps_998 * x_line, 'r--', lw=1.6, label=r'$\eta_{\rm jet}=\varepsilon_{\rm bind}(0.998)=0.321$')
    ax1.plot(x_line, eps_0 * x_line, 'b:', lw=1.6, label=r'$\eta_{\rm jet}=\varepsilon_{\rm bind}(0)=0.057$')
    ax1.plot(x_line, 0.1 * eps_998 * x_line, color='#e41a1c', ls='-.', lw=1.1, alpha=0.75,
             label=r'RIAF wind $f_B=0.1,\ a_*=0.998$ ($\eta_B=0.032$)')
    for dset, mk, col, lbl in [
        ('Merloni+2007', 'o', '#1f77b4', 'Merloni & Heinz (2007) Bondi (N=15)'),
        ('Russell+2013', 's', '#2ca02c', 'Russell+2013 Chandra BCGs (N=13)'),
        ('EHT_M87', 'X', '#d62728', r'M87* EHT direct horizon $\dot{M}$'),
    ]:
        sub = df_cav[df_cav['dataset'] == dset]
        xv = 10.0**sub['log_Mdot_c2'].values
        yv = 10.0**sub['log_Pjet'].values
        xlo = xv * (1.0 - 10.0**(-sub['log_Mdot_c2_err'].values))
        xhi = xv * (10.0**(sub['log_Mdot_c2_err'].values) - 1.0)
        ylo = yv * (1.0 - 10.0**(-sub['log_Pjet_err_lo'].values))
        yhi = yv * (10.0**(sub['log_Pjet_err_hi'].values) - 1.0)
        ax1.errorbar(xv, yv, xerr=[xlo, xhi], yerr=[ylo, yhi],
                     fmt=mk, color=col, ms=6.5 if dset!='EHT_M87' else 11, alpha=0.88, capsize=2, label=lbl)
    ax1.set_xscale('log'); ax1.set_yscale('log')
    ax1.set_xlim(5e42, 5e46); ax1.set_ylim(1e41, 2e46)
    ax1.set_xlabel(r'Accretion Rest-Mass Power $\dot{M}_{\rm acc} c^2$ [erg s$^{-1}$] (Bondi UL or EHT Horizon)')
    ax1.set_ylabel(r'Calorimetric Jet Kinetic Power $P_{\rm cav}$ [erg s$^{-1}$]')
    ax1.set_title('Composition-Independent Calorimetric Test (Cavity AGN & M87*)')
    ax1.legend(loc='lower right', fontsize=7.3)
    ax1.grid(True, alpha=0.25)

    lam_scan = np.geomspace(1.8, 120.0, 120)
    for a_v, fJ_v, col, ls, lbl in [
        (0.0, 1.0, '#377eb8', '--', r'Kerr JED $a_*=0,\ f_J=1\ (L_{\rm disk}=0)$'),
        (0.998, 1.0, '#e41a1c', '-', r'Kerr JED $a_*=0.998,\ f_J=1\ (L_{\rm disk}=0)$'),
        (0.998, 0.5, '#984ea3', '-.', r'Kerr JED $a_*=0.998,\ f_J=0.5\ (1-f_J=0.5)$'),
        (0.998, 0.2, '#4daf4a', ':', r'Kerr JED $a_*=0.998,\ f_J=0.2\ (1-f_J=0.8)$'),
    ]:
        ri = float(r_isco(a_v))
        fms, gams = [], []
        for lv in lam_scan:
            res = kerr_jed_annulus_exact(a_v, ri, 10.0 * ri, lam_gr=lv, f_J=fJ_v, sigma_inf=0.0, n_quad=64)
            fms.append(res['f_m_exact']); gams.append(res['gamma_avg'])
        ax2.plot(fms, gams, color=col, ls=ls, lw=2.0, label=lbl)
    ax2.axvspan(float(np.percentile(df_yso['f_m'], 25)), float(np.percentile(df_yso['f_m'], 75)),
                color='#2ca02c', alpha=0.22, label='YSO empirical $f_m$ IQR [0.054, 0.317]')
    ax2.axhline(8.0, color='#ff7f00', ls='--', lw=1.4, label=r'4U 1543-47 ($\Gamma=8$)')
    ax2.axhline(13.0, color='#b30000', ls=':', lw=1.4, label=r'Blazar median ($\Gamma=13$)')
    ax2.set_xscale('log'); ax2.set_yscale('log')
    ax2.set_xlim(5e-3, 1.5); ax2.set_ylim(1.0, 30.0)
    ax2.set_xlabel(r'Disk-to-Jet Mass-Loading Fraction $f_m = \dot{M}_{\rm jet}/\dot{M}_{\rm in}$')
    ax2.set_ylabel(r'Mass-Weighted Asymptotic Lorentz Factor $\langle \Gamma_\infty \rangle$ ($\sigma_\infty=0$)')
    ax2.set_title(r'Exact Kerr JED Launch-Zone Integration ($r_{\rm out}=10\,r_{\rm ISCO}$)')
    ax2.legend(loc='upper right', fontsize=7.2)
    ax2.grid(True, which='both', alpha=0.22)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig3_cavity_and_jed.png'))
    plt.close(fig)

def main():
    t0 = time.time()
    df_blz = pd.read_csv(os.path.join(DATA_DIR, 'agn_blazars_ghisellini2014.csv'))
    df_cav = pd.read_csv(os.path.join(DATA_DIR, 'agn_cavity_jets.csv'))
    df_yso = pd.read_csv(os.path.join(DATA_DIR, 'yso_jets.csv'))
    df_tde = pd.read_csv(os.path.join(DATA_DIR, 'tde_jets.csv'))
    df_xrb = pd.read_csv(os.path.join(DATA_DIR, 'xrb_jets.csv'))

    bench = run_benchmarks_and_convergence()
    blz_res = analyze_blazars_composition_squeeze(df_blz)
    cav_res = analyze_cavity_agn(df_cav)
    cc_res = analyze_yso_xrb_tde(df_yso, df_xrb, df_tde)

    # Relativistic nozzle acceleration table over explicit flux-bunching f_col in {1, 2, 5, 10, 30}
    nozzle_table = []
    for sigM in [1.0, 5.0, 10.0, 30.0, 100.0]:
        row = {'sigma_M': sigM, 'mu_tot': solve_relativistic_nozzle(sigM, f_col=1.0)['mu_tot']}
        for fc in [1.0, 2.0, 5.0, 10.0, 30.0]:
            w = solve_relativistic_nozzle(sigM, f_col=fc)
            row[f'Gamma_fcol{int(fc)}'] = w['gamma_inf']
            row[f'sigInf_fcol{int(fc)}'] = w['sigma_inf']
        nozzle_table.append(row)

    results = {
        'catalog_counts': {
            'yso': int(len(df_yso)), 'tde': int(len(df_tde)), 'xrb': int(len(df_xrb)),
            'agn_cavity': int(len(df_cav)), 'agn_blazars': int(len(df_blz)),
            'total': int(len(df_yso) + len(df_tde) + len(df_xrb) + len(df_cav) + len(df_blz))
        },
        'theory_benchmarks_and_convergence': bench,
        'relativistic_nozzle_table': nozzle_table,
        'blazar_composition_squeeze': blz_res,
        'cavity_agn': cav_res,
        'cross_class': cc_res,
        'runtime_s': round(time.time() - t0, 2)
    }
    make_figures(df_yso, df_xrb, df_tde, df_blz, df_cav, results)
    with open(os.path.join(OUT_DIR, 'results_summary.json'), 'w') as f:
        json.dump(results, f, indent=2)

    print("\n================ UPDATED FINAL RESULTS (VERIFIED NATURE VIZIER MBH) ================")
    print(f"Total verified real objects: N = {results['catalog_counts']['total']}")
    print(f"Kerr Alfvén confinement examples (theta_A=45 deg):")
    for af in bench['kerr_alfven_table']:
        print(f"  a*={af['a_star']:5.3f}, lam={af['lam_GR']:4.1f}: R_A/R_L={af['R_A_over_R_L']:.5f}, (R_A/r0)^2={af['R_A_over_r0_sq']:6.2f}, E={af['E_tot']:6.2f}")
    print(f"\nBlazars (N={blz_res['N_total']}, N_MBH={blz_res['N_with_MBH']}, verified med log_MBH={blz_res['median_log_MBH_verified']:.2f}):")
    print(f"  med L_disk/L_Edd = {blz_res['median_lambda_Edd_disk']:.3f} (IQR {blz_res['iqr_lambda_Edd_disk'][0]:.3f}..{blz_res['iqr_lambda_Edd_disk'][1]:.3f})")
    print(f"  med (L_disk+P_ep)/L_Edd = {blz_res['median_mdot_req_ep_EddNT']:.2f} (IQR {blz_res['iqr_mdot_req_ep_EddNT'][0]:.2f}..{blz_res['iqr_mdot_req_ep_EddNT'][1]:.2f})")
    print(f"  Spin-indep sub-Eddington violation: e-p = {blz_res['frac_superEdd_ep']:.3f} (cons {blz_res['frac_superEdd_ep_cons']:.3f}), pure pairs = {blz_res['frac_superEdd_pair']:.3f}, Prad only = {blz_res['frac_superEdd_rad']:.3f}")
    for k, d in blz_res['deterministic_scenarios'].items():
        print(f"  {k:18s} (R_ceil={d['R_JL_ceil']:4.2f}): viol_ep={d['frac_viol_ep']:.3f}, viol_pair={d['frac_viol_pair_floor']:.3f}, viol_Prad={d['frac_viol_rad_only']:.3f}, strict_BZ(surv)={d['frac_strict_BZ_surv']:.3f}, strict_BZ(CR20)={d['frac_strict_BZ_CR20']:.3f}")
    print("  MC Convergence:")
    for row in blz_res['mc_convergence']:
        print(f"    N_MC={row['n_mc']:6d}: P(viol_ep)={row['p_viol_ep']:.4f}, P(viol_pair)={row['p_viol_pair']:.4f}, P(strict_BZ_CR20)={row['p_strict_bz_CR20']:.4f}, P(superEdd_ep)={row['p_superEdd_ep']:.4f}")
    print("\nCavity AGN (Russell+13 P_B = 0.1 Mdot_B c^2):")
    for ds, st in cav_res['bondi_samples'].items():
        print(f"  {ds} (N={st['N']}): med eta_Bondi={st['median_eta_Bondi']:.4f}, max={st['max_eta_Bondi']:.3f} ({st['max_object']}); viol a*=0 (fB=1/0.1): {st['frac_viol_a0_fB1.0']:.2f}/{st['frac_viol_a0_fB0.1']:.2f}; viol a*=0.998 (fB=0.1/0.01): {st['frac_viol_a0998_fB0.1']:.2f}/{st['frac_viol_a0998_fB0.01']:.2f}")
    print("\nYSO R_in Sensitivity:")
    for k, v in cc_res['yso']['ALL_YSO']['R_in_sensitivity'].items():
        print(f"  {k}: med K={v['median_K']:.2f} (p95={v['p95_K']:.2f}), med eta_pot={v['median_eta_pot']:.3f} (frac>1={v['frac_eta_gt1']:.3f})")
    print(f"\nDone in {results['runtime_s']} s.")

if __name__ == '__main__':
    main()
