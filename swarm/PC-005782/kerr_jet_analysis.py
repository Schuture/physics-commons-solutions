#!/usr/bin/env python3
"""
PC-005782: Common or Distinct Launch Physics for Young-Star and Relativistic Black Hole Jets
============================================================================================
Self-contained analytical + numerical Kerr GRMHD pure-disk solver, cross-class empirical
discriminant test on real published catalogs (N=354 entries across YSOs, TDEs, BH XRBs,
cavity-power AGN/M87*, and Fermi-LAT blazars), full Monte Carlo uncertainty propagation
with explicit f_rad and M87* jet-power/model sensitivity analyses, and numerical
convergence & limiting-case benchmark suite.

Reproduce all tables, numbers, JSON summary, and figures from this directory:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 kerr_jet_analysis.py
"""
import os, json, math, time
import numpy as np
import pandas as pd
import mpmath as mp
from scipy import optimize
from scipy.special import roots_legendre, erf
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
M_E = 9.1093837015e-28
ME_OVER_MP = M_E / M_P                                                   # 5.44617e-4
SIGMA_T = 6.6524587321e-25
SIGMA_SB = 5.670374419e-5
K_B = 1.380649e-16
H_PLANCK = 6.62607015e-27
EV_ERG = 1.602176634e-12
YR_S = 365.25 * 86400.0
L_EDD_PER_MSUN = 4.0 * math.pi * G_CGS * M_SUN * M_P * C_CGS / SIGMA_T  # 1.25707e38 erg/s
MSUN_YR_C2 = (M_SUN / YR_S) * C_CGS**2                                  # 5.66313e46 erg/s

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = BASE_DIR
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
    # From k_0(r_L) = 0, Om_F^2 g_phiphi = -g_tt - 2 Om_F g_tphi = 1 - (2r/Sigma)*(1 - 2*a_star*Om_F*sin^2(theta)).
    # Because 2*a_star*Om_K(r_ISCO) = 2*a_star/(r_ISCO^{3/2} + a_star) < 1 strictly for all |a_star| < 1
    # (and <= 0 for a_star <= 0), 1 - 2*a_star*Om_F*sin^2(theta) > 0 everywhere, giving the exact strict
    # ceiling Om_F^2 varpi_A^2 < Om_F^2 varpi_L^2 < 1 => (varpi_A / varpi_0)^2 < (1 / (Om_F * varpi_0))^2
    # (attained asymptotically as theta_A -> 0, r_L -> inf).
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
    Exact Killing-energy Kerr Jet-Emitting Disk (JED) integration over launch annulus [r_in, r_out]
    (neglecting the O(v^2/c^2) angular-momentum back-reaction of radiated photons):
      d(Mdot * L_circ - G)/dr = L_wind * dMdot/dr   with dG/dr = (1 - f_J) * Mdot * dL_circ/dr, G(r_in)=0
      d(Mdot * E_circ - Om_K * G)/dr = E_wind * dMdot/dr + dL_disk_true/dr
    Using the exact Kerr orbit identity dE_circ/dr = Om_K * dL_circ/dr, the Killing-energy-consistent
    local radiative emission (reproducing the local Newtonian Shakura-Sunyaev flux 3GM*Mdot/(2r^2)*(1-sqrt(r_in/r))
    and the global integrated Page-Thorne efficiency eps_bind identically at f_J=0; note compute_kerr_jed_sad_truncation
    below uses the full local Page-Thorne 1974 flux including photon angular-momentum transport) is:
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
    # Killing-energy-consistent local JED radiative emission integrated over [r_in, r_out]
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

def compute_kerr_jed_sad_truncation(M_bh_msun=10**8.49, lam_edd=0.122, n_grid=1500):
    """
    Exact Kerr Page-Thorne (1974) radiative flux, local peak temperature T_max, and
    face-on (theta_v ~ 0 deg) gravitationally redshifted multi-color disk spectrum
    (using exact transverse/gravitational redshift g = 1/u^t = W(r; a*) for both
    f_col = 1.0 blackbody and f_col = 1.7 color-corrected atmospheres) for a radially
    stratified Kerr JED-SAD (non-radiative inner JED with f_J=1 on [r_ISCO, r_tr],
    surrounded by a zero-torque Page-Thorne SAD on [r_tr, inf)) at FIXED observed L_disk.
    """
    r_g = G_CGS * M_bh_msun * M_SUN / C_CGS**2
    L_disk_cgs = lam_edd * M_bh_msun * L_EDD_PER_MSUN
    E_grid_eV = np.geomspace(0.01, 500.0, 1000)
    nu_grid = E_grid_eV * EV_ERG / H_PLANCK
    ion_mask = E_grid_eV >= 13.6

    def _pt_spec(a, r_in):
        _, _, _, _, eps_in = kerr_circular_orbit(r_in, a)
        Mdot_cgs = L_disk_cgs / (eps_in * C_CGS**2)
        u = np.linspace(math.log(r_in), math.log(max(500.0 * r_in, 5e4)), n_grid)
        r = np.exp(u)
        Ec, Lc, Om, W, _ = kerr_circular_orbit(r, a)
        r12 = np.sqrt(r); r32 = r * r12
        dLc_dr = (r**2 - 6.0*r + 8.0*a*r12 - 3.0*a**2) * (r32 + a) / (
            2.0 * r**1.75 * (r32 - 3.0*r12 + 2.0*a)**1.5
        )
        dOm_dr = -1.5 * r12 / (r32 + a)**2
        integrand = W * dLc_dr * r
        du = np.diff(u)
        I_r = np.zeros_like(r)
        I_r[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * du)
        f_pt = (-dOm_dr / (r * W**2)) * I_r
        norm_check = float(np.trapezoid(r**2 * Ec * f_pt, u) / eps_in)
        F_phys = (Mdot_cgs * C_CGS**2 / (4.0 * math.pi * r_g**2)) * f_pt
        T_loc = (F_phys / SIGMA_SB)**0.25
        imax = int(np.argmax(T_loc))
        T_max = float(T_loc[imax])

        def _face_on(f_col):
            # Exact relativistic specific-intensity transformation for face-on (k_phi=0):
            # g^3 * B_nu(nu/g; f_col*T_loc) = B_nu(nu; g*f_col*T_loc) with g = W(r; a*).
            T_obs = f_col * W * T_loc
            msk = T_obs > 10.0
            T_m = T_obs[msk][:, None]; r_m = r[msk][:, None]
            x = np.clip(H_PLANCK * nu_grid[None, :] / (K_B * T_m), 1e-6, 500.0)
            B_nu = (2.0 * H_PLANCK * nu_grid[None, :]**3 / C_CGS**2) / np.expm1(x)
            L_nu = np.trapezoid(r_m**2 * B_nu, u[msk], axis=0)
            e_pk = float(E_grid_eV[int(np.argmax(nu_grid * L_nu))])
            f_ion = float(np.trapezoid(L_nu[ion_mask], nu_grid[ion_mask]) / np.trapezoid(L_nu, nu_grid))
            return e_pk, f_ion

        epk_10, fion_10 = _face_on(1.0)
        epk_17, fion_17 = _face_on(1.7)
        return T_max, float(r[imax]), epk_10, fion_10, epk_17, fion_17, norm_check, (r, u, Om, W, T_loc)

    def _inclined_fion(geom_pack, inc_deg, f_col, n_phi=8):
        r, u, Om, W, T_loc = geom_pack
        sini = math.sin(math.radians(inc_deg))
        cphis = np.cos(math.pi * (np.arange(n_phi) + 0.5) / n_phi)
        L_nu = np.zeros_like(nu_grid)
        for cph in cphis:
            g = W / (1.0 - Om * r * sini * cph)
            T_obs = f_col * g * T_loc
            msk = T_obs > 10.0
            T_m = T_obs[msk][:, None]; r_m = r[msk][:, None]
            x = np.clip(H_PLANCK * nu_grid[None, :] / (K_B * T_m), 1e-6, 500.0)
            B_nu = (2.0 * H_PLANCK * nu_grid[None, :]**3 / C_CGS**2) / np.expm1(x)
            L_nu += np.trapezoid(r_m**2 * B_nu, u[msk], axis=0) / n_phi
        return float(np.trapezoid(L_nu[ion_mask], nu_grid[ion_mask]) / np.trapezoid(L_nu, nu_grid))

    out = {'M_BH_Msun': float(M_bh_msun), 'lambda_Edd': float(lam_edd), 'L_disk_cgs': float(L_disk_cgs), 'by_spin': {}, 'inclined_blr_60deg_a0998': {}}
    for a in [0.0, 0.7, 0.9, 0.998]:
        ri = float(r_isco(a))
        eps0 = float(kerr_circular_orbit(ri, a)[4])
        T0, rpk0, e10_0, fi10_0, e17_0, fi17_0, norm0, _ = _pt_spec(a, ri)
        rows = []
        for fr in [0.50, 0.30, 0.20, 0.10, 0.05, 0.01]:
            r_tr = float(optimize.brentq(lambda rv: float(kerr_circular_orbit(rv, a)[4]) / eps0 - fr, ri, 5000.0, xtol=1e-12))
            T_tr, rpk, e10, fi10, e17, fi17, _, gpack = _pt_spec(a, r_tr)
            if abs(a - 0.998) < 1e-9 and fr in (0.05, 0.01):
                out['inclined_blr_60deg_a0998'][f'frad_{fr:.2f}'] = {
                    'r_tr_rg': r_tr,
                    'face_on_f_ion_fcol1': fi10,
                    'inc60_f_ion_fcol1': _inclined_fion(gpack, 60.0, 1.0),
                    'face_on_f_ion_fcol17': fi17,
                    'inc60_f_ion_fcol17': _inclined_fion(gpack, 60.0, 1.7),
                }
            rows.append({
                'f_rad_min': fr, 'r_tr_rg': r_tr, 'r_tr_over_rISCO': r_tr / ri,
                'T_max_local_K': T_tr, 'T_ratio': T_tr / T0,
                'face_on_peak_eV_fcol1': e10, 'face_on_f_ion_fcol1': fi10,
                'face_on_peak_eV_fcol17': e17, 'face_on_f_ion_fcol17': fi17,
                'r_peak_rg': rpk
            })
        out['by_spin'][f'a_{a}'] = {
            'a_star': a, 'r_ISCO': ri, 'eps_bind': eps0,
            'T_max_untruncated_K': T0, 'face_on_peak_untruncated_eV_fcol1': e10_0,
            'face_on_f_ion_untruncated_fcol1': fi10_0,
            'face_on_peak_untruncated_eV_fcol17': e17_0,
            'face_on_f_ion_untruncated_fcol17': fi17_0,
            'r_peak_untruncated_rg': rpk0, 'pt_energy_norm_check': norm0,
            'truncation_table': rows
        }
    return out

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

    # Spin table across a* in [-1, 0.998] (including Tchekhovskoy+2010/2011 MAD phi_BH=50 BZ benchmark)
    spin_table = []
    for a in [-1.0, 0.0, 0.5, 0.7, 0.9, 0.95, 0.99, 0.998]:
        ri = float(r_isco(a))
        _, L_c, Om_K, W, eps_b = kerr_circular_orbit(ri, a)
        r_H = 1.0 + math.sqrt(max(0.0, 1.0 - a**2))
        Om_H = abs(a) / (2.0 * r_H)
        eta_bz_mad50 = (0.044 / (4.0 * math.pi)) * (50.0**2) * (Om_H**2) * (1.0 + 1.38 * Om_H**2 - 9.2 * Om_H**4)
        spin_table.append({
            'a_star': a, 'r_ISCO': float(ri), 'eps_bind': float(eps_b),
            'W_ISCO': float(W), 'OmL_ISCO': float(Om_K * L_c),
            'eta_BZ_MAD_phi50': float(eta_bz_mad50),
            'lam_min': float((1.0 - W) / (Om_K * L_c)),
            'lam_G2': float((2.0 - W) / (Om_K * L_c)),
            'lam_G8': float((8.0 - W) / (Om_K * L_c)),
            'lam_G13': float((13.0 - W) / (Om_K * L_c)),
            'Gmax_YSO_fm0121_frad0': float(1.0 + eps_b / 0.121),
            'Gmax_YSO_fm0121_frad05': float(1.0 + 0.5 * eps_b / 0.121),
            'fm_max_G8_frad0': float(eps_b / 7.0), 'fm_max_G13_frad0': float(eps_b / 12.0),
        })
    # Warm-wind / finite thermal-enthalpy (mu0 > 1) invariance check for Theorem 2
    warm_wind_checks = []
    for a_w in [0.0, 0.7, 0.9, 0.998]:
        ri_w = float(r_isco(a_w))
        _, _, _, W_w, eps_w = kerr_circular_orbit(ri_w, a_w)
        mu_vir = 1.0 + (5.0 / 6.0) * eps_w
        l13_cold = float(kerr_bp_required_lambda(ri_w, a_w, 13.0, mu0=1.0, sigma_inf=0.0))
        l13_vir = float(kerr_bp_required_lambda(ri_w, a_w, 13.0, mu0=mu_vir, sigma_inf=0.0))
        l13_mu2 = float(kerr_bp_required_lambda(ri_w, a_w, 13.0, mu0=2.0, sigma_inf=0.0))
        l8_cold = float(kerr_bp_required_lambda(ri_w, a_w, 8.0, mu0=1.0, sigma_inf=0.0))
        l8_mu2 = float(kerr_bp_required_lambda(ri_w, a_w, 8.0, mu0=2.0, sigma_inf=0.0))
        warm_wind_checks.append({
            'a_star': a_w, 'W_ISCO': float(W_w), 'mu_vir': float(mu_vir),
            'lam_G13_cold': l13_cold, 'lam_G13_vir': l13_vir, 'lam_G13_mu2': l13_mu2,
            'rel_diff_G13_vir': float((l13_vir - l13_cold) / l13_cold),
            'rel_diff_G13_mu2': float((l13_mu2 - l13_cold) / l13_cold),
            'lam_G8_cold': l8_cold, 'lam_G8_mu2': l8_mu2,
            'rel_diff_G8_mu2': float((l8_mu2 - l8_cold) / l8_cold),
        })
    return {
        'a_peak_OmL': a_peak, 'r_ISCO_peak_OmL': ri_peak, 'C_max_OmL': c_max, 'monotone_OmL': mono_ok,
        'bp82_rel_err': float(bp_rel_err), 'alfven_newt_rel_err': float(alf_newt_err),
        'michel_ratio_1e6': float(michel_ratio),
        'kerr_alfven_table': alf_kerr_table,
        'quad_convergence': quad_conv, 'wind_convergence': wind_conv, 'spin_table': spin_table,
        'warm_wind_enthalpy_checks': warm_wind_checks,
    }

# =====================================================================
# MODULE 3: EMPIRICAL CROSS-CLASS DISCRIMINANT & COMPOSITION SQUEEZE
# =====================================================================
def analyze_blazars_composition_squeeze(df_blz):
    Prad = 10.0**df_blz['log_Prad'].values
    Pe = 10.0**df_blz['log_Pe'].values
    PB = 10.0**df_blz['log_PB'].values
    Pp_cat = 10.0**df_blz['log_Pp'].values
    Ldisk = 10.0**df_blz['log_Ldisk'].values
    Gamma = df_blz['Gamma'].values
    beta = np.sqrt(1.0 - 1.0 / Gamma**2)
    has_M = df_blz['log_MBH'].notna().values
    Ledd = np.where(has_M, 10.0**df_blz['log_MBH'].values * L_EDD_PER_MSUN, np.nan)

    # Put Ghisellini+2014 catalog powers on the exact Theorem 1 net (rest-mass-subtracted) Killing energy basis:
    #   - P_rad: angle-integrated two-sided lab-frame radiative power (zero rest mass) -> unchanged.
    #   - P_p: catalog cold-proton energy flux P_p = 2 pi R^2 Gamma^2 (beta) c n'_p m_p c^2 includes the
    #     advected rest-mass energy flux Mdot_p c^2 = P_p / Gamma of disk-supplied protons; their charge-neutralizing
    #     disk electrons carry advected rest-mass flux (m_e/m_p) * P_p / Gamma. Newly created e+- pairs
    #     (fraction 1 - f_p of leptons) are created from engine energy, so their rest mass is NOT subtracted.
    #     Hence the net (rest-mass-subtracted) disk-plasma contribution per proton fraction f_p = n_p/n_e is:
    #       f_p * P_p_net,   where P_p_net = [1 - (1 + m_e/m_p) / Gamma] * P_p_cat.
    #   - P_e and P_B: kept at catalog values as strictly conservative lower bounds on relativistic enthalpy /
    #     Poynting flux (omitting positive comoving pressure terms +p'_e ~ +(1/3)U'_e and +p'_{B,perp} in [1/3,1]U'_B).
    #   Alternative bases (with explicit beta factor, and full ideal-RMHD 4/3 tangled / 2 toroidal enthalpy/Poynting
    #   fluxes) are evaluated explicitly in energy_basis_sensitivity below.
    Pp_net = Pp_cat * (1.0 - (1.0 + ME_OVER_MP) / Gamma)
    Pjet_ep = Prad + Pe + PB + Pp_net
    Pjet_ep_cons = np.maximum(Prad, Pe + PB + Pp_net)
    Pjet_pair = Prad + Pe + PB
    Pjet_rad_only = Prad
    # Pair cap alone: Compton-rocket braking cap n_pm / n_p <= 20 <=> f_p = 1/(1 + 2 n_pm/n_p) >= 1/41 (all N=217)
    fp_cap20_val = 1.0 / 41.0
    Pjet_cap20 = Prad + Pe + PB + fp_cap20_val * Pp_net

    # Additional jet-survival cut (evaluated separately without clipping):
    # Downstream surviving non-rest-mass power must match or exceed emitted radiation:
    #   P_e + P_B + f_p * P_p_net >= P_rad  <=>  f_p >= f_p_surv_raw = (P_rad - P_e - P_B) / P_p_net.
    # Sources with f_p_surv_raw > 1 are INFEASIBLE under this cut within f_p in [0, 1] and are flagged explicitly!
    fp_surv_raw = (Prad - Pe - PB) / Pp_net
    fp_surv_raw_cat = (Prad - Pe - PB) / Pp_cat
    surv_infeas_mask = fp_surv_raw > 1.0
    surv_feas_mask = ~surv_infeas_mask
    infeas_records = []
    for idx_inf in np.where(surv_infeas_mask)[0]:
        row_inf = df_blz.iloc[idx_inf]
        infeas_records.append({
            'name': str(row_inf['name']),
            'Gamma': float(Gamma[idx_inf]),
            'log_Prad': float(row_inf['log_Prad']),
            'log_Pe': float(row_inf['log_Pe']),
            'log_PB': float(row_inf['log_PB']),
            'log_Pp': float(row_inf['log_Pp']),
            'fp_surv_required_net': float(fp_surv_raw[idx_inf]),
            'fp_surv_required_raw_catalog': float(fp_surv_raw_cat[idx_inf]),
            'R_ep_net': float(Pjet_ep[idx_inf] / Ldisk[idx_inf]),
            'has_MBH': bool(has_M[idx_inf]),
            'Ldisk_plus_Pep_over_Ledd': float((Ldisk[idx_inf] + Pjet_ep[idx_inf]) / Ledd[idx_inf]) if has_M[idx_inf] else None,
        })

    # Survival-feasible subset (N=215 overall; N=190 with verified M_BH)
    fp_surv_feas = np.maximum(0.0, fp_surv_raw[surv_feas_mask])
    fp_both_feas = np.maximum(fp_surv_feas, fp_cap20_val)
    Ldisk_feas = Ldisk[surv_feas_mask]
    Pjet_surv_feas = Prad[surv_feas_mask] + Pe[surv_feas_mask] + PB[surv_feas_mask] + fp_surv_feas * Pp_net[surv_feas_mask]
    Pjet_both_feas = Prad[surv_feas_mask] + Pe[surv_feas_mask] + PB[surv_feas_mask] + fp_both_feas * Pp_net[surv_feas_mask]

    R_ep = Pjet_ep / Ldisk
    R_ep_cons = Pjet_ep_cons / Ldisk
    R_pair = Pjet_pair / Ldisk
    R_rad = Pjet_rad_only / Ldisk
    R_cap20 = Pjet_cap20 / Ldisk
    R_surv_feas = Pjet_surv_feas / Ldisk_feas
    R_both_feas = Pjet_both_feas / Ldisk_feas

    # Exact 50%-exceedance critical f_rad thresholds f_rad,50 = 1 / (1 + median(R))
    frad_50_thresholds = {
        'ep': float(1.0 / (1.0 + np.median(R_ep))),
        'cap20_alone': float(1.0 / (1.0 + np.median(R_cap20))),
        'surv_alone_feas': float(1.0 / (1.0 + np.median(R_surv_feas))),
        'cap20_plus_surv_feas': float(1.0 / (1.0 + np.median(R_both_feas))),
        'pair': float(1.0 / (1.0 + np.median(R_pair))),
        'rad': float(1.0 / (1.0 + np.median(R_rad))),
    }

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
        fp_disk_max = (R_ceil * Ldisk - (Prad + Pe + PB)) / Pp_net
        viol_mask = fp_disk_max < 1.0
        pos_fp = fp_disk_max[viol_mask & (fp_disk_max > 0)]
        med_npm_np = float(np.median((1.0 - pos_fp) / (2.0 * pos_fp))) if len(pos_fp) > 0 else None
        det_results[label] = {
            'a_star': a_val, 'eps_bind': eps_b, 'eta_rad': eta_rad, 'R_JL_ceil': R_ceil,
            'frac_viol_ep': float(np.mean(R_ep > R_ceil)),
            'frac_viol_ep_cons': float(np.mean(R_ep_cons > R_ceil)),
            'frac_viol_pair_floor': float(np.mean(R_pair > R_ceil)),
            'frac_viol_rad_only': float(np.mean(R_rad > R_ceil)),
            'frac_exceeds_cap20_alone': float(np.mean(R_cap20 > R_ceil)),
            'frac_exceeds_surv_alone_feas': float(np.mean(R_surv_feas > R_ceil)),
            'frac_exceeds_cap20_and_surv_feas': float(np.mean(R_both_feas > R_ceil)),
            'n_surv_infeasible': int(np.sum(surv_infeas_mask)),
            'median_req_pairs_per_proton_if_viable': med_npm_np
        }

    # Spin- & f_rad-independent sub-Eddington pure-disk bound on VERIFIED Nature VizieR M_BH (N=191; N=190 surv-feasible)
    # (L_disk + P_jet^net) / L_Edd <= 1 is independent of BOTH black-hole spin a* AND f_rad!
    sub_Ld = Ldisk[has_M]; sub_Ledd = Ledd[has_M]
    sub_Pep = Pjet_ep[has_M]; sub_Pep_c = Pjet_ep_cons[has_M]
    sub_Pcap20 = Pjet_cap20[has_M]
    sub_Ppair = Pjet_pair[has_M]; sub_Prad = Pjet_rad_only[has_M]
    has_M_feas = has_M & surv_feas_mask
    sub_Ld_feas = Ldisk[has_M_feas]; sub_Ledd_feas = Ledd[has_M_feas]
    fp_surv_mf = np.maximum(0.0, fp_surv_raw[has_M_feas])
    fp_both_mf = np.maximum(fp_surv_mf, fp_cap20_val)
    sub_Psurv_feas = Prad[has_M_feas] + Pe[has_M_feas] + PB[has_M_feas] + fp_surv_mf * Pp_net[has_M_feas]
    sub_Pboth_feas = Prad[has_M_feas] + Pe[has_M_feas] + PB[has_M_feas] + fp_both_mf * Pp_net[has_M_feas]

    lam_Edd_disk = sub_Ld / sub_Ledd
    lam_Edd_disk_feas = sub_Ld_feas / sub_Ledd_feas
    mdot_req_ep = (sub_Ld + sub_Pep) / sub_Ledd
    mdot_req_ep_cons = (sub_Ld + sub_Pep_c) / sub_Ledd
    mdot_req_cap20 = (sub_Ld + sub_Pcap20) / sub_Ledd
    mdot_req_pair = (sub_Ld + sub_Ppair) / sub_Ledd
    mdot_req_rad = (sub_Ld + sub_Prad) / sub_Ledd
    mdot_req_surv_feas = (sub_Ld_feas + sub_Psurv_feas) / sub_Ledd_feas
    mdot_req_both_feas = (sub_Ld_feas + sub_Pboth_feas) / sub_Ledd_feas

    # Two-sided feasible f_rad window for sub-Eddington pure-disk viability: lambda_Edd <= f_rad <= L_disk / (L_disk + P_jet^net)
    frad_max_ep_sub = sub_Ld / (sub_Ld + sub_Pep)
    frad_max_cap20_sub = sub_Ld / (sub_Ld + sub_Pcap20)
    frad_max_pair_sub = sub_Ld / (sub_Ld + sub_Ppair)
    frad_max_surv_sub_feas = sub_Ld_feas / (sub_Ld_feas + sub_Psurv_feas)
    frad_max_both_sub_feas = sub_Ld_feas / (sub_Ld_feas + sub_Pboth_feas)
    three_region_partition = {}
    for p_lbl, fm_arr, lam_arr in [
        ('ep', frad_max_ep_sub, lam_Edd_disk),
        ('cap20_alone', frad_max_cap20_sub, lam_Edd_disk),
        ('surv_alone_feas', frad_max_surv_sub_feas, lam_Edd_disk_feas),
        ('cap20_plus_surv_feas', frad_max_both_sub_feas, lam_Edd_disk_feas),
        ('pair', frad_max_pair_sub, lam_Edd_disk),
    ]:
        three_region_partition[p_lbl] = {
            'N': int(len(fm_arr)),
            'frac_thin_disk_subEdd_viable_frad_ge03': float(np.mean((fm_arr >= lam_arr) & (fm_arr >= 0.30))),
            'frac_suppressed_frad_lt03_subEdd_only': float(np.mean((fm_arr >= lam_arr) & (fm_arr < 0.30))),
            'frac_no_subEdd_pure_disk_any_spin_frad': float(np.mean(fm_arr < lam_arr)),
        }

    # Explicit spin-independent deterministic scan over disk radiative fraction f_rad in [0.01, 0.90]
    # Because R_ceil = (1 - f_rad) / f_rad depends ONLY on f_rad, black-hole spin does not enter this ceiling.
    det_frad_grid = []
    for fr_val in [0.90, 0.50, 0.30, 0.20, 0.10, 0.05, 0.02, 0.01]:
        R_ceil_f = (1.0 - fr_val) / fr_val
        fp_disk_max_f = (R_ceil_f * Ldisk - (Prad + Pe + PB)) / Pp_net
        viol_mask_f = fp_disk_max_f < 1.0
        pos_fp_f = fp_disk_max_f[viol_mask_f & (fp_disk_max_f > 0)]
        med_npm_f = float(np.median((1.0 - pos_fp_f) / (2.0 * pos_fp_f))) if len(pos_fp_f) > 0 else None
        mdot_disk_f = lam_Edd_disk / fr_val
        det_frad_grid.append({
            'f_rad': fr_val, 'R_JL_ceil': float(R_ceil_f),
            'frac_viol_ep': float(np.mean(R_ep > R_ceil_f)),
            'frac_viol_ep_cons': float(np.mean(R_ep_cons > R_ceil_f)),
            'frac_viol_pair_floor': float(np.mean(R_pair > R_ceil_f)),
            'frac_viol_rad_only': float(np.mean(R_rad > R_ceil_f)),
            'frac_exceeds_cap20_alone': float(np.mean(R_cap20 > R_ceil_f)),
            'frac_exceeds_surv_alone_feas': float(np.mean(R_surv_feas > R_ceil_f)),
            'frac_exceeds_cap20_and_surv_feas': float(np.mean(R_both_feas > R_ceil_f)),
            'n_exceeds_cap20_alone': int(np.sum(R_cap20 > R_ceil_f)),
            'n_exceeds_surv_alone_feas': int(np.sum(R_surv_feas > R_ceil_f)),
            'n_exceeds_cap20_and_surv_feas': int(np.sum(R_both_feas > R_ceil_f)),
            'median_req_pairs_per_proton_if_viable': med_npm_f,
            'median_Mdot_disk_over_EddNT': float(np.median(mdot_disk_f)),
            'frac_Mdot_disk_superEdd': float(np.mean(mdot_disk_f > 1.0)),
        })

    # Explicit energy-basis conversion sensitivity audit (raw catalog vs conservative net vs beta vs full RMHD enthalpy/Poynting)
    energy_basis_sensitivity = {}
    for b_lbl, Pe_b, PB_b, Pp_b in [
        ('raw_catalog_no_rest_sub', Pe, PB, Pp_cat),
        ('net_conservative_nobeta_baseline', Pe, PB, Pp_net),
        ('net_conservative_with_beta', beta * Pe, beta * PB, beta * Pp_net),
        ('net_rmhd_tangled_B', beta * ((4.0 / 3.0) * Pe - (1.0 / 3.0) * ME_OVER_MP * Pp_cat), (4.0 / 3.0) * beta * PB, beta * Pp_net),
        ('net_rmhd_toroidal_B', beta * ((4.0 / 3.0) * Pe - (1.0 / 3.0) * ME_OVER_MP * Pp_cat), 2.0 * beta * PB, beta * Pp_net),
    ]:
        Pep_b = Prad + Pe_b + PB_b + Pp_b
        Ppair_b = Prad + Pe_b + PB_b
        Pcap20_b = Prad + Pe_b + PB_b + fp_cap20_val * Pp_b
        fps_b = (Prad - Pe_b - PB_b) / Pp_b
        inf_b = fps_b > 1.0
        feas_b = ~inf_b
        Pboth_b = Prad[feas_b] + Pe_b[feas_b] + PB_b[feas_b] + np.maximum(np.maximum(0.0, fps_b[feas_b]), fp_cap20_val) * Pp_b[feas_b]
        energy_basis_sensitivity[b_lbl] = {
            'n_subEdd_ep_of_191': int(np.sum((Ldisk[has_M] + Pep_b[has_M]) > Ledd[has_M])),
            'frac_subEdd_ep': float(np.mean((Ldisk[has_M] + Pep_b[has_M]) > Ledd[has_M])),
            'n_subEdd_cap20_of_191': int(np.sum((Ldisk[has_M] + Pcap20_b[has_M]) > Ledd[has_M])),
            'frac_subEdd_cap20': float(np.mean((Ldisk[has_M] + Pcap20_b[has_M]) > Ledd[has_M])),
            'n_surv_infeasible': int(np.sum(inf_b)),
            'surv_infeasible_names': [str(nm) for nm in df_blz.loc[inf_b, 'name'].tolist()],
            'frad050_ep': float(np.mean(Pep_b / Ldisk > 1.0)),
            'frad050_pair': float(np.mean(Ppair_b / Ldisk > 1.0)),
            'frad050_cap20': float(np.mean(Pcap20_b / Ldisk > 1.0)),
            'frad020_ep': float(np.mean(Pep_b / Ldisk > 4.0)),
            'frad020_cap20': float(np.mean(Pcap20_b / Ldisk > 4.0)),
            'frad020_both_feas': float(np.mean(Pboth_b / Ldisk[feas_b] > 4.0)),
            'frad010_ep': float(np.mean(Pep_b / Ldisk > 9.0)),
            'frad010_cap20': float(np.mean(Pcap20_b / Ldisk > 9.0)),
        }

    # Exact Kerr lever arm & kinetic boost
    lam_998_s0 = kerr_bp_required_lambda(r_isco(0.998), 0.998, Gamma, sigma_inf=0.0)
    lam_998_s1 = kerr_bp_required_lambda(r_isco(0.998), 0.998, Gamma, sigma_inf=1.0)
    lam_070_s0 = kerr_bp_required_lambda(r_isco(0.7), 0.7, Gamma, sigma_inf=0.0)
    lam_000_s0 = kerr_bp_required_lambda(r_isco(0.0), 0.0, Gamma, sigma_inf=0.0)
    K_998 = (Gamma - 1.0) / float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])
    K_070 = (Gamma - 1.0) / float(kerr_circular_orbit(r_isco(0.7), 0.7)[4])
    K_000 = (Gamma - 1.0) / float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])

    # Hierarchical MC uncertainty propagation + explicit convergence table (N_MC = 1k..100k; rely on 50k, verify at 100k)
    # Note: In the baseline U(0.3, 0.9) run, R_ceil = (1 - f_rad) / f_rad depends solely on f_rad;
    # spin a* ~ U(0.5, 0.998) enters med_K (and fixed-eta_rad scenarios below) but does NOT enter R_ceil.
    # Pair cap alone is evaluated over all N=217 (N=191 with M_BH); survival cut alone and combined pair-cap + survival
    # are evaluated on the survival-feasible subset (N=215; N=190 with M_BH) with the 2 infeasible sources flagged.
    N = len(df_blz)
    N_feas = int(np.sum(surv_feas_mask))
    N_m_feas = int(np.sum(has_M_feas))

    def _run_blazar_mc(prior_name, nmc, seed=42):
        rng_c = np.random.default_rng(seed)
        idx = rng_c.integers(0, N, size=nmc)
        if prior_name == 'eta01_spin_0.7_0.998':
            a_draw = rng_c.uniform(0.7, 0.998, size=nmc)
        else:
            a_draw = rng_c.uniform(0.5, 0.998, size=nmc)
        _, _, _, _, eps_draw = kerr_circular_orbit(r_isco(a_draw), a_draw)
        spin_enters_ceil = False
        if prior_name == 'frad_U_0.3_0.9':
            frad_draw = rng_c.uniform(0.3, 0.9, size=nmc)
        elif prior_name == 'frad_U_0.1_0.3':
            frad_draw = rng_c.uniform(0.1, 0.3, size=nmc)
        elif prior_name == 'frad_U_0.01_0.1':
            frad_draw = rng_c.uniform(0.01, 0.1, size=nmc)
        elif prior_name == 'frad_logU_0.01_0.9':
            frad_draw = 10.0**rng_c.uniform(-2.0, math.log10(0.9), size=nmc)
        elif prior_name in ('eta01_spin_0.5_0.998', 'eta01_spin_0.7_0.998'):
            frad_draw = np.minimum(1.0, 0.10 / eps_draw)
            spin_enters_ceil = True
        else:
            raise ValueError(f"Unknown prior_name: {prior_name}")

        dL = rng_c.normal(0.0, 0.30, size=nmc)  # factor 2 uncertainty on L_disk (G14)
        dP = rng_c.normal(0.0, 0.30, size=nmc)  # factor 2 uncertainty on P_jet
        dM = rng_c.normal(0.0, 0.40, size=nmc)  # virial M_BH dispersion ~0.4-0.5 dex

        fL = 10.0**dL
        fP = 10.0**dP
        fM = 10.0**dM
        R_ceil_mc = (1.0 - frad_draw) / frad_draw

        # All N=217: e-p, pure pair, P_rad only, and pair cap alone (n_pm/n_p <= 20)
        p_viol_ep = float(np.mean((R_ep[idx] * fP / fL) > R_ceil_mc))
        p_viol_pair = float(np.mean((R_pair[idx] * fP / fL) > R_ceil_mc))
        p_viol_rad = float(np.mean((R_rad[idx] * fP / fL) > R_ceil_mc))
        p_exceeds_cap20 = float(np.mean((R_cap20[idx] * fP / fL) > R_ceil_mc))

        # Spin- and f_rad-independent sub-Eddington check (N=191; N=190 survival-feasible)
        idx_m = rng_c.integers(0, len(sub_Ld), size=nmc)
        mdot_ep_mc = (sub_Ld[idx_m] * fL + sub_Pep[idx_m] * fP) / (sub_Ledd[idx_m] * fM)
        mdot_cap20_mc = (sub_Ld[idx_m] * fL + sub_Pcap20[idx_m] * fP) / (sub_Ledd[idx_m] * fM)
        mdot_pair_mc = (sub_Ld[idx_m] * fL + sub_Ppair[idx_m] * fP) / (sub_Ledd[idx_m] * fM)
        mdot_disk_mc = (sub_Ld[idx_m] * fL) / (frad_draw * sub_Ledd[idx_m] * fM)

        # Survival-feasible N=215 (and N=190 with verified M_BH): drawn after original streams for invariance
        idx_f = rng_c.integers(0, N_feas, size=nmc)
        idx_mf = rng_c.integers(0, N_m_feas, size=nmc)
        p_exceeds_surv_feas = float(np.mean((R_surv_feas[idx_f] * fP / fL) > R_ceil_mc))
        p_exceeds_both_feas = float(np.mean((R_both_feas[idx_f] * fP / fL) > R_ceil_mc))
        mdot_surv_mc = (sub_Ld_feas[idx_mf] * fL + sub_Psurv_feas[idx_mf] * fP) / (sub_Ledd_feas[idx_mf] * fM)
        mdot_both_mc = (sub_Ld_feas[idx_mf] * fL + sub_Pboth_feas[idx_mf] * fP) / (sub_Ledd_feas[idx_mf] * fM)
        return {
            'prior': prior_name, 'n_mc': nmc, 'spin_enters_R_ceil': spin_enters_ceil,
            'p_viol_ep': p_viol_ep,
            'p_viol_pair': p_viol_pair,
            'p_viol_rad': p_viol_rad,
            'p_exceeds_cap20_alone': p_exceeds_cap20,
            'p_exceeds_surv_alone_feas': p_exceeds_surv_feas,
            'p_exceeds_cap20_and_surv_feas': p_exceeds_both_feas,
            'p_superEdd_ep': float(np.mean(mdot_ep_mc > 1.0)),
            'p_superEdd_cap20_alone': float(np.mean(mdot_cap20_mc > 1.0)),
            'p_superEdd_surv_alone_feas': float(np.mean(mdot_surv_mc > 1.0)),
            'p_superEdd_cap20_and_surv_feas': float(np.mean(mdot_both_mc > 1.0)),
            'p_superEdd_pair': float(np.mean(mdot_pair_mc > 1.0)),
            'med_Mdot_disk_over_EddNT': float(np.median(mdot_disk_mc)),
            'p_Mdot_disk_superEdd': float(np.mean(mdot_disk_mc > 1.0)),
            'med_eta_pot_ep': float(np.median(frad_draw * (R_ep[idx] * fP / fL))),
            'med_K': float(np.median((Gamma[idx] - 1.0) / eps_draw)),
        }

    mc_conv = []
    mc_50k = {}
    for nmc in [1000, 5000, 20000, 50000, 100000]:
        rec = _run_blazar_mc('frad_U_0.3_0.9', nmc, seed=42)
        mc_conv.append(rec)
        if nmc == 50000:
            mc_50k = rec

    # Convergence check for low-f_rad prior U(0.01, 0.1) as well (1k..100k)
    mc_conv_low_frad = [_run_blazar_mc('frad_U_0.01_0.1', nmc, seed=42) for nmc in [1000, 5000, 20000, 50000, 100000]]

    # Full MC sensitivity across f_rad priors at N_MC = 50,000
    mc_frad_sensitivity = {}
    for pname in ['frad_U_0.3_0.9', 'frad_U_0.1_0.3', 'frad_U_0.01_0.1', 'frad_logU_0.01_0.9',
                  'eta01_spin_0.7_0.998', 'eta01_spin_0.5_0.998']:
        mc_frad_sensitivity[pname] = _run_blazar_mc(pname, 50000, seed=42)

    # Error-correlation (rho in {0, 0.5}) and error-scale (sigma in {0.0, 0.2, 0.3, 0.4} dex) robustness checks
    mc_error_robustness = {}
    for pname, lo_f, hi_f in [('frad_U_0.3_0.9', 0.3, 0.9), ('frad_U_0.01_0.1', 0.01, 0.1)]:
        sub_r = []
        for sig, rho in [(0.30, 0.0), (0.30, 0.5), (0.20, 0.0), (0.40, 0.0), (0.0, 0.0)]:
            rng_e = np.random.default_rng(142)
            nmc_e = 50000
            idx_e = rng_e.integers(0, N, size=nmc_e)
            idx_ef = rng_e.integers(0, N_feas, size=nmc_e)
            fr_e = rng_e.uniform(lo_f, hi_f, size=nmc_e)
            z1 = rng_e.standard_normal(nmc_e); z2 = rng_e.standard_normal(nmc_e)
            dL_e = sig * z1
            dP_e = sig * (rho * z1 + math.sqrt(1.0 - rho**2) * z2)
            Rc_e = (1.0 - fr_e) / fr_e
            rat_e = 10.0**(dP_e - dL_e)
            sub_r.append({
                'sigma_dex': sig, 'rho_LP': rho,
                'p_viol_ep': float(np.mean(R_ep[idx_e] * rat_e > Rc_e)),
                'p_exceeds_cap20_alone': float(np.mean(R_cap20[idx_e] * rat_e > Rc_e)),
                'p_exceeds_cap20_and_surv_feas': float(np.mean(R_both_feas[idx_ef] * rat_e > Rc_e)),
            })
        mc_error_robustness[pname] = sub_r

    # Sub-sample split: verified-M_BH FSRQs (N=191; N=190 surv-feasible) vs no-M_BH blazars (N=26; N=25 surv-feasible)
    subsample_split = {}
    for lbl_s, mask_s in [('with_MBH_N191', has_M), ('no_MBH_N26', ~has_M)]:
        mask_sf = mask_s & surv_feas_mask
        fps_sf = np.maximum(0.0, fp_surv_raw[mask_sf])
        fpb_sf = np.maximum(fps_sf, fp_cap20_val)
        R_both_sf = (Prad[mask_sf] + Pe[mask_sf] + PB[mask_sf] + fpb_sf * Pp_net[mask_sf]) / Ldisk[mask_sf]
        s_rows = []
        for fr_s in [0.50, 0.30, 0.20, 0.10]:
            Rc_s = (1.0 - fr_s) / fr_s
            s_rows.append({
                'f_rad': fr_s,
                'frac_viol_ep': float(np.mean(R_ep[mask_s] > Rc_s)),
                'frac_exceeds_cap20_alone': float(np.mean(R_cap20[mask_s] > Rc_s)),
                'frac_exceeds_cap20_and_surv_feas': float(np.mean(R_both_sf > Rc_s)),
            })
        subsample_split[lbl_s] = {
            'N': int(np.sum(mask_s)),
            'N_surv_feas': int(np.sum(mask_sf)),
            'median_R_ep': float(np.median(R_ep[mask_s])),
            'median_R_cap20': float(np.median(R_cap20[mask_s])),
            'median_R_both_feas': float(np.median(R_both_sf)),
            'median_Gamma': float(np.median(Gamma[mask_s])),
            'by_frad': s_rows,
        }

    # Compton-rocket pair-cap sensitivity (n_pm/n_p <= {5, 10, 15, 20, 50}), reporting pair cap alone (N=217) and + survival (N=215)
    pair_cap_sensitivity = {}
    for fr_c in [0.50, 0.30, 0.20, 0.10]:
        Rc_c = (1.0 - fr_c) / fr_c
        fp_max_c = (Rc_c * Ldisk - Pjet_pair) / Pp_net
        fp_max_cf = fp_max_c[surv_feas_mask]
        pair_cap_sensitivity[f'frad_{fr_c:.2f}'] = {
            'pair_cap_alone': {
                f'cap_{cap}': float(np.mean(fp_max_c < (1.0 / (1.0 + 2.0 * cap))))
                for cap in [5, 10, 15, 20, 50]
            },
            'pair_cap_plus_surv_feas': {
                f'cap_{cap}': float(np.mean(fp_max_cf < np.maximum(fp_surv_feas, 1.0 / (1.0 + 2.0 * cap))))
                for cap in [5, 10, 15, 20, 50]
            },
        }

    # Finite-sample bootstrap 95% CIs (B=2,000) on sub-Eddington (N=191; N=190 surv-feasible)
    rng_bs = np.random.default_rng(2026)
    B_bs = 2000
    s_ep_ind = (mdot_req_ep > 1.0).astype(float)
    s_cap_ind = (mdot_req_cap20 > 1.0).astype(float)
    s_both_ind = (mdot_req_both_feas > 1.0).astype(float)
    bs_ep = [float(np.mean(s_ep_ind[rng_bs.integers(0, len(s_ep_ind), len(s_ep_ind))])) for _ in range(B_bs)]
    bs_cap = [float(np.mean(s_cap_ind[rng_bs.integers(0, len(s_cap_ind), len(s_cap_ind))])) for _ in range(B_bs)]
    bs_both = [float(np.mean(s_both_ind[rng_bs.integers(0, len(s_both_ind), len(s_both_ind))])) for _ in range(B_bs)]
    bootstrap_ci95 = {
        'subEdd_ep_N191': [float(np.percentile(bs_ep, 2.5)), float(np.percentile(bs_ep, 97.5))],
        'subEdd_cap20_alone_N191': [float(np.percentile(bs_cap, 2.5)), float(np.percentile(bs_cap, 97.5))],
        'subEdd_cap20_and_surv_N190': [float(np.percentile(bs_both, 2.5)), float(np.percentile(bs_both, 97.5))],
    }

    # Cross-check L_disk_line vs L_disk_fit (all 217 objects have both in Ghisellini+14)
    L_line = 10.0**df_blz['log_Ldisk_line'].values
    ldisk_line_check = {
        'median_log_fit_minus_line_dex': float(np.median(df_blz['log_Ldisk_fit'].values - df_blz['log_Ldisk_line'].values)),
        'std_log_fit_minus_line_dex': float(np.std(df_blz['log_Ldisk_fit'].values - df_blz['log_Ldisk_line'].values)),
        'by_frad': [
            {
                'f_rad': fr_l,
                'frac_viol_ep': float(np.mean(Pjet_ep / L_line > (1.0 - fr_l) / fr_l)),
                'frac_exceeds_cap20_alone': float(np.mean(Pjet_cap20 / L_line > (1.0 - fr_l) / fr_l)),
                'frac_exceeds_cap20_and_surv_feas': float(np.mean(Pjet_both_feas / L_line[surv_feas_mask] > (1.0 - fr_l) / fr_l)),
            }
            for fr_l in [0.50, 0.30, 0.20, 0.10]
        ]
    }

    # Exact Kerr JED-SAD spectral-truncation check for median verified blazar
    jed_sad_trunc = compute_kerr_jed_sad_truncation(
        M_bh_msun=10.0**float(np.nanmedian(df_blz['log_MBH'])),
        lam_edd=float(np.median(lam_Edd_disk))
    )

    # Explicit gamma_min scan for e-p plasma (P_p_net scales as 1/gamma_min at fixed f_p=1)
    gamma_min_scan = []
    for gm in [1.0, 2.0, 5.0, 10.0]:
        P_gm = Prad + Pe + PB + Pp_net / gm
        gamma_min_scan.append({
            'gamma_min': gm,
            'frac_viol_frad050': float(np.mean(P_gm / Ldisk > 1.0)),
            'frac_viol_frad030': float(np.mean(P_gm / Ldisk > 7.0 / 3.0)),
            'frac_viol_frad020': float(np.mean(P_gm / Ldisk > 4.0)),
            'frac_viol_frad010': float(np.mean(P_gm / Ldisk > 9.0)),
            'frac_superEdd_N191': float(np.mean((Ldisk[has_M] + P_gm[has_M]) / sub_Ledd > 1.0)),
        })

    # Independent (uncorrelated) 0.3 dex log-errors on P_rad, P_e, P_B, P_p_net vs coherent dP baseline
    rng_ind = np.random.default_rng(777)
    mc_indep_comp = {}
    for pname_i, lo_i, hi_i in [('frad_U_0.3_0.9', 0.3, 0.9), ('frad_U_0.1_0.3', 0.1, 0.3), ('frad_U_0.01_0.1', 0.01, 0.1)]:
        nmc_i = 50000
        idx_i = rng_ind.integers(0, N, size=nmc_i)
        fr_i = rng_ind.uniform(lo_i, hi_i, size=nmc_i)
        Rc_i = (1.0 - fr_i) / fr_i
        Ld_i = Ldisk[idx_i] * 10.0**rng_ind.normal(0.0, 0.30, size=nmc_i)
        Pr_i = Prad[idx_i] * 10.0**rng_ind.normal(0.0, 0.30, size=nmc_i)
        Pe_i = Pe[idx_i] * 10.0**rng_ind.normal(0.0, 0.30, size=nmc_i)
        PB_i = PB[idx_i] * 10.0**rng_ind.normal(0.0, 0.30, size=nmc_i)
        Pp_i = Pp_net[idx_i] * 10.0**rng_ind.normal(0.0, 0.30, size=nmc_i)
        fp_s_raw_i = (Pr_i - Pe_i - PB_i) / Pp_i
        feas_i = fp_s_raw_i <= 1.0
        fp_b_i = np.maximum(np.maximum(0.0, fp_s_raw_i[feas_i]), fp_cap20_val)
        mc_indep_comp[pname_i] = {
            'p_viol_ep': float(np.mean((Pr_i + Pe_i + PB_i + Pp_i) / Ld_i > Rc_i)),
            'p_exceeds_cap20_alone': float(np.mean((Pr_i + Pe_i + PB_i + fp_cap20_val * Pp_i) / Ld_i > Rc_i)),
            'p_surv_infeasible_draws': float(np.mean(~feas_i)),
            'p_exceeds_cap20_and_surv_given_feas': float(np.mean((Pr_i[feas_i] + Pe_i[feas_i] + PB_i[feas_i] + fp_b_i * Pp_i[feas_i]) / Ld_i[feas_i] > Rc_i[feas_i])),
        }

    # Composition- and gamma_min-independent radiative-efficiency proxy: P_jet >= P_rad / eps_rad_jet
    prad_eff_proxy = []
    for eps_j in [0.10, 0.20, 0.30]:
        P_px = Prad / eps_j
        prad_eff_proxy.append({
            'eps_rad_jet': eps_j,
            'frac_viol_frad050': float(np.mean(P_px / Ldisk > 1.0)),
            'frac_viol_frad030': float(np.mean(P_px / Ldisk > 7.0 / 3.0)),
            'frac_viol_frad020': float(np.mean(P_px / Ldisk > 4.0)),
            'frac_viol_frad010': float(np.mean(P_px / Ldisk > 9.0)),
            'frac_superEdd_N191': float(np.mean((Ldisk[has_M] + P_px[has_M]) / sub_Ledd > 1.0)),
        })

    # Deduplication check for the 3 transitional objects appearing in both FSRQ and BL Lac blocks of VizieR table1
    df_u = df_blz.drop_duplicates(subset=['name'], keep='first')
    max_dedup_diff = 0.0
    Pr_u, Pe_u, PB_u, Pp_uc, Ld_u = [10.0**df_u[c].values for c in ['log_Prad', 'log_Pe', 'log_PB', 'log_Pp', 'log_Ldisk']]
    Pp_un = Pp_uc * (1.0 - (1.0 + ME_OVER_MP) / df_u['Gamma'].values)
    fps_u = (Pr_u - Pe_u - PB_u) / Pp_un
    feas_u = fps_u <= 1.0
    fpb_u = np.maximum(np.maximum(0.0, fps_u[feas_u]), fp_cap20_val)
    for fr_u in [0.50, 0.30, 0.20, 0.10, 0.05]:
        Rc_u = (1.0 - fr_u) / fr_u
        ep_u = float(np.mean((Pr_u + Pe_u + PB_u + Pp_un) / Ld_u > Rc_u))
        cap_u = float(np.mean((Pr_u + Pe_u + PB_u + fp_cap20_val * Pp_un) / Ld_u > Rc_u))
        both_u = float(np.mean((Pr_u[feas_u] + Pe_u[feas_u] + PB_u[feas_u] + fpb_u * Pp_un[feas_u]) / Ld_u[feas_u] > Rc_u))
        ref_row = [r for r in det_frad_grid if abs(r['f_rad'] - fr_u) < 1e-9][0]
        max_dedup_diff = max(
            max_dedup_diff,
            abs(ep_u - ref_row['frac_viol_ep']),
            abs(cap_u - ref_row['frac_exceeds_cap20_alone']),
            abs(both_u - ref_row['frac_exceeds_cap20_and_surv_feas']),
        )
    dedup_check = {'N_unique_names': int(len(df_u)), 'n_transitional_both_blocks': int(N - len(df_u)), 'max_abs_diff_frad_005_050': max_dedup_diff}

    return {
        'N_total': int(N), 'N_with_MBH': int(np.sum(has_M)),
        'N_surv_feasible': int(N_feas), 'N_surv_feasible_with_MBH': int(N_m_feas),
        'energy_basis_note': (
            'Theorem 1 net (rest-mass-subtracted) Killing energy basis: P_p_net = [1 - (1 + m_e/m_p)/Gamma] * P_p_cat '
            '(removing advected rest energy of disk-supplied protons and neutralizing disk electrons; newly created e+- pairs '
            'retain full energy), with P_e and P_B conservatively kept at catalog values (omitting positive +p\' enthalpy/Poynting '
            'factors 4/3 to 2) and P_rad unchanged (zero rest mass).'
        ),
        'survival_infeasible_objects': infeas_records,
        'median_log_MBH_verified': float(np.nanmedian(df_blz['log_MBH'])),
        'median_R_JL_ep': float(np.median(R_ep)), 'iqr_R_JL_ep': [float(np.percentile(R_ep, 25)), float(np.percentile(R_ep, 75))],
        'median_R_JL_ep_cons': float(np.median(R_ep_cons)),
        'median_R_JL_cap20_alone': float(np.median(R_cap20)), 'iqr_R_JL_cap20_alone': [float(np.percentile(R_cap20, 25)), float(np.percentile(R_cap20, 75))],
        'median_R_JL_pair': float(np.median(R_pair)), 'iqr_R_JL_pair': [float(np.percentile(R_pair, 25)), float(np.percentile(R_pair, 75))],
        'median_R_JL_rad': float(np.median(R_rad)), 'iqr_R_JL_rad': [float(np.percentile(R_rad, 25)), float(np.percentile(R_rad, 75))],
        'frad_50_thresholds': frad_50_thresholds,
        'median_lambda_Edd_disk': float(np.median(lam_Edd_disk)),
        'iqr_lambda_Edd_disk': [float(np.percentile(lam_Edd_disk, 25)), float(np.percentile(lam_Edd_disk, 75))],
        'median_mdot_req_ep_EddNT': float(np.median(mdot_req_ep)),
        'iqr_mdot_req_ep_EddNT': [float(np.percentile(mdot_req_ep, 25)), float(np.percentile(mdot_req_ep, 75))],
        'median_mdot_req_cap20_alone_EddNT': float(np.median(mdot_req_cap20)),
        'iqr_mdot_req_cap20_alone_EddNT': [float(np.percentile(mdot_req_cap20, 25)), float(np.percentile(mdot_req_cap20, 75))],
        'median_mdot_req_surv_alone_feas_EddNT': float(np.median(mdot_req_surv_feas)),
        'iqr_mdot_req_surv_alone_feas_EddNT': [float(np.percentile(mdot_req_surv_feas, 25)), float(np.percentile(mdot_req_surv_feas, 75))],
        'median_mdot_req_cap20_and_surv_feas_EddNT': float(np.median(mdot_req_both_feas)),
        'iqr_mdot_req_cap20_and_surv_feas_EddNT': [float(np.percentile(mdot_req_both_feas, 25)), float(np.percentile(mdot_req_both_feas, 75))],
        'n_superEdd_ep': int(np.sum(mdot_req_ep > 1.0)),
        'n_superEdd_ep_cons': int(np.sum(mdot_req_ep_cons > 1.0)),
        'n_superEdd_cap20_alone': int(np.sum(mdot_req_cap20 > 1.0)),
        'n_superEdd_surv_alone_feas': int(np.sum(mdot_req_surv_feas > 1.0)),
        'n_superEdd_cap20_and_surv_feas': int(np.sum(mdot_req_both_feas > 1.0)),
        'n_superEdd_pair': int(np.sum(mdot_req_pair > 1.0)),
        'n_superEdd_rad': int(np.sum(mdot_req_rad > 1.0)),
        'frac_superEdd_ep': float(np.mean(mdot_req_ep > 1.0)),
        'frac_superEdd_ep_cons': float(np.mean(mdot_req_ep_cons > 1.0)),
        'frac_superEdd_cap20_alone': float(np.mean(mdot_req_cap20 > 1.0)),
        'frac_superEdd_surv_alone_feas': float(np.mean(mdot_req_surv_feas > 1.0)),
        'frac_superEdd_cap20_and_surv_feas': float(np.mean(mdot_req_both_feas > 1.0)),
        'frac_superEdd_pair': float(np.mean(mdot_req_pair > 1.0)),
        'frac_superEdd_rad': float(np.mean(mdot_req_rad > 1.0)),
        'median_frad_max_ep_with_MBH': float(np.median(frad_max_ep_sub)),
        'iqr_frad_max_ep_with_MBH': [float(np.percentile(frad_max_ep_sub, 25)), float(np.percentile(frad_max_ep_sub, 75))],
        'median_frad_max_cap20_alone_with_MBH': float(np.median(frad_max_cap20_sub)),
        'iqr_frad_max_cap20_alone_with_MBH': [float(np.percentile(frad_max_cap20_sub, 25)), float(np.percentile(frad_max_cap20_sub, 75))],
        'median_frad_max_cap20_and_surv_feas_with_MBH': float(np.median(frad_max_both_sub_feas)),
        'iqr_frad_max_cap20_and_surv_feas_with_MBH': [float(np.percentile(frad_max_both_sub_feas, 25)), float(np.percentile(frad_max_both_sub_feas, 75))],
        'three_region_subEdd_partition_N191': three_region_partition,
        'median_Gamma': float(np.median(Gamma)),
        'median_K_a0998': float(np.median(K_998)), 'median_K_a070': float(np.median(K_070)), 'median_K_a000': float(np.median(K_000)),
        'median_lam_GR_a0998_s0': float(np.median(lam_998_s0)), 'median_lam_GR_a0998_s1': float(np.median(lam_998_s1)),
        'median_lam_GR_a070_s0': float(np.median(lam_070_s0)), 'median_lam_GR_a000_s0': float(np.median(lam_000_s0)),
        'median_fm_max_a0998': float(np.median(1.0 / K_998)),
        'deterministic_scenarios': det_results,
        'deterministic_frad_grid': det_frad_grid,
        'energy_basis_sensitivity': energy_basis_sensitivity,
        'mc_50k_summary': mc_50k, 'mc_convergence': mc_conv,
        'mc_convergence_low_frad': mc_conv_low_frad,
        'mc_frad_sensitivity': mc_frad_sensitivity,
        'mc_error_robustness': mc_error_robustness,
        'subsample_split': subsample_split,
        'pair_cap_sensitivity': pair_cap_sensitivity,
        'bootstrap_ci95': bootstrap_ci95,
        'ldisk_line_crosscheck': ldisk_line_check,
        'kerr_jed_sad_truncation': jed_sad_trunc,
        'gamma_min_scan': gamma_min_scan,
        'mc_indep_component_errors': mc_indep_comp,
        'prad_efficiency_proxy': prad_eff_proxy,
        'dedup_unique_check': dedup_check,
    }

def analyze_cavity_agn(df_cav):
    eps_0 = float(kerr_circular_orbit(r_isco(0.0), 0.0)[4])
    eps_07 = float(kerr_circular_orbit(r_isco(0.7), 0.7)[4])
    eps_09 = float(kerr_circular_orbit(r_isco(0.9), 0.9)[4])
    eps_998 = float(kerr_circular_orbit(r_isco(0.998), 0.998)[4])

    eta_raw = 10.0**(df_cav['log_Pjet'].values - df_cav['log_Mdot_c2'].values)
    df_out = df_cav.copy()
    df_out['eta_jet_raw'] = eta_raw

    def _m87_mc(logP, err_lo, err_hi, mdot_lo_msunyr, mdot_hi_msunyr, nmc=50000, seed=123):
        rng = np.random.default_rng(seed)
        if err_lo == 0.0 and err_hi == 0.0:
            logP_mc = np.full(nmc, float(logP))
        elif err_lo == err_hi:
            logP_mc = rng.normal(float(logP), float(err_hi), size=nmc)
        else:
            z = rng.standard_normal(nmc)
            logP_mc = float(logP) + np.where(z < 0.0, float(err_lo) * z, float(err_hi) * z)
        logM_mc = rng.uniform(math.log10(mdot_lo_msunyr * MSUN_YR_C2),
                              math.log10(mdot_hi_msunyr * MSUN_YR_C2), size=nmc)
        eta_mc = 10.0**(logP_mc - logM_mc)
        return {
            'n_mc': nmc,
            'log_Pjet': float(logP), 'err_lo_dex': float(err_lo), 'err_hi_dex': float(err_hi),
            'mdot_range_Msun_yr': [float(mdot_lo_msunyr), float(mdot_hi_msunyr)],
            'median_eta_jet': float(np.median(eta_mc)),
            'ci68_eta_jet': [float(np.percentile(eta_mc, 16)), float(np.percentile(eta_mc, 84))],
            'p_viol_a0': float(np.mean(eta_mc > eps_0)),
            'p_viol_a07': float(np.mean(eta_mc > eps_07)),
            'p_viol_a09': float(np.mean(eta_mc > eps_09)),
            'p_viol_a0998': float(np.mean(eta_mc > eps_998)),
            'p_viol_absolute_eta1': float(np.mean(eta_mc > 1.0)),
        }

    m87_row = df_cav[df_cav['dataset'] == 'EHT_M87'].iloc[0]
    r13_m87 = df_cav[df_cav['name'] == 'M87 (R13)'].iloc[0]

    # Conditioned on EHT Paper VIII MAD-GRMHD-inferred accretion rate Mdot in [3e-4, 20e-4] Msun/yr
    # (all 15 passing models in EHT Paper VIII are magnetically arrested spinning-BH GRMHD simulations).
    m87_mh07 = _m87_mc(m87_row['log_Pjet'], m87_row['log_Pjet_err_lo'], m87_row['log_Pjet_err_hi'], 3e-4, 20e-4, nmc=50000, seed=123)
    m87_r13_sym = _m87_mc(r13_m87['log_Pjet'], r13_m87['log_Pjet_err_hi'], r13_m87['log_Pjet_err_hi'], 3e-4, 20e-4, nmc=50000, seed=123)
    m87_r13_asym = _m87_mc(r13_m87['log_Pjet'], r13_m87['log_Pjet_err_lo'], r13_m87['log_Pjet_err_hi'], 3e-4, 20e-4, nmc=50000, seed=123)
    # Russell+2013 Sec. 5.2 explicitly notes an additional 2.4e43 erg/s shock power (Forman+2005/2007),
    # bringing total mechanical power to P_cav + P_shock = (0.8 + 2.4)e43 = 3.2e43 erg/s (log P = 43.505).
    m87_r13_shock = _m87_mc(math.log10(3.2e43), 0.30, 0.30, 3e-4, 20e-4, nmc=50000, seed=123)
    # Forman et al. (2017, ApJ 844:122, arXiv:1705.01104): 5e57 erg outburst over 12 Myr cycle -> 1.32e43 erg/s
    m87_forman17_avg = _m87_mc(math.log10(5e57 / (12e6 * YR_S)), 0.30, 0.30, 3e-4, 20e-4, nmc=50000, seed=123)
    # Broader literature bracket cited in EHT Papers V & VIII: conservative lower cut 1e42 erg/s to HST-1/LOFAR 1e44 erg/s
    m87_ehtv_min = _m87_mc(42.0, 0.0, 0.0, 3e-4, 20e-4, nmc=50000, seed=123)
    m87_hst1_lofar = _m87_mc(44.0, 0.30, 0.30, 3e-4, 20e-4, nmc=50000, seed=123)

    # Model-dependence illustration: polarimetry-passing SANE a*=0 models in EHT Paper VIII Table 3
    # (R_low=1, R_high=80-160; rejected only after applying the P_jet > 1e42 erg/s cut) have Mdot = (4.11-4.89)e-2 Msun/yr.
    m87_sane_mh07 = _m87_mc(m87_row['log_Pjet'], m87_row['log_Pjet_err_lo'], m87_row['log_Pjet_err_hi'], 4.11e-2, 4.89e-2, nmc=50000, seed=123)
    m87_sane_r13 = _m87_mc(r13_m87['log_Pjet'], r13_m87['log_Pjet_err_lo'], r13_m87['log_Pjet_err_hi'], 4.11e-2, 4.89e-2, nmc=50000, seed=123)

    # Exact discrete spin-matched test across all 15 passing MAD models in EHT Paper VIII Table 3
    # (each tuple: a_star, Mdot in 1e-3 Msun/yr, simulated P_jet in 1e42 erg/s)
    eht_viii_15 = [
        (-0.94, 2.12, 27.45), (-0.50, 0.38, 1.63), (-0.50, 0.52, 2.26), (-0.50, 0.27, 1.15),
        (-0.50, 0.52, 2.25),  (-0.50, 0.71, 3.08), (-0.50, 0.99, 4.28), (-0.50, 1.40, 6.06),
        (-0.50, 2.05, 8.87),  ( 0.50, 0.45, 4.49), ( 0.50, 0.67, 6.74), ( 0.50, 1.02, 10.20),
        ( 0.50, 1.57, 15.72), ( 0.94, 0.45, 21.18),( 0.94, 0.72, 33.45),
    ]
    a_15 = np.array([x[0] for x in eht_viii_15])
    m_15 = np.array([x[1] * 1e-3 for x in eht_viii_15])
    psim_15 = np.array([x[2] * 1e42 for x in eht_viii_15])
    eps_15 = kerr_circular_orbit(r_isco(a_15), a_15)[4]
    eta_sim_15 = psim_15 / (m_15 * MSUN_YR_C2)

    m87_alt_mdot_priors = {}
    for p_key, logP, elo, ehi in [
        ('MH07_43.44_pm0.50', m87_row['log_Pjet'], m87_row['log_Pjet_err_lo'], m87_row['log_Pjet_err_hi']),
        ('R13_cavity_only_sym027', r13_m87['log_Pjet'], r13_m87['log_Pjet_err_hi'], r13_m87['log_Pjet_err_hi']),
        ('R13_cavity_only_asym', r13_m87['log_Pjet'], r13_m87['log_Pjet_err_lo'], r13_m87['log_Pjet_err_hi']),
        ('Forman17_12Myr_avg', math.log10(5e57 / (12e6 * YR_S)), 0.30, 0.30),
        ('R13_cavity_plus_Forman_shock', math.log10(3.2e43), 0.30, 0.30),
    ]:
        rng_a = np.random.default_rng(321)
        nmc_a = 50000
        z_a = rng_a.standard_normal(nmc_a)
        lP_a = float(logP) + np.where(z_a < 0.0, float(elo) * z_a, float(ehi) * z_a)
        # (1) Discrete 15-model spin-matched check (comparing each model's eta_jet against its own eps_bind(a_star))
        midx = rng_a.integers(0, len(eht_viii_15), size=nmc_a)
        eta_15_mc = 10.0**lP_a / (m_15[midx] * MSUN_YR_C2)
        # (2) Linear-uniform Mdot on [3e-4, 20e-4] Msun/yr
        m_lin = rng_a.uniform(3e-4, 20e-4, size=nmc_a)
        eta_lin_mc = 10.0**lP_a / (m_lin * MSUN_YR_C2)
        # (3) Kuo+2014 (arXiv:1402.5238) SMA Faraday-rotation upper limit Mdot <= 9.2e-4 Msun/yr (lower bound on eta_jet)
        eta_kuo_mc = 10.0**lP_a / (9.2e-4 * MSUN_YR_C2)
        # Exact analytic spin-matched probabilities for ALL 15, PROGRADE 6 (a* > 0), and RETROGRADE 9 (a* < 0)
        def _exact_subset_p(mask):
            ps = []
            for m_val, eps_val in zip(m_15[mask], eps_15[mask]):
                req_lP = math.log10(m_val * MSUN_YR_C2 * eps_val)
                z_r = (req_lP - float(logP)) / (float(ehi) if req_lP >= float(logP) else float(elo))
                ps.append(0.5 * (1.0 - float(erf(z_r / math.sqrt(2.0)))))
            return float(np.mean(ps))

        m87_alt_mdot_priors[p_key] = {
            'eht15_spin_matched_p_viol': float(np.mean(eta_15_mc > eps_15[midx])),
            'eht15_exact_spin_matched_p_viol': _exact_subset_p(np.ones(len(a_15), dtype=bool)),
            'eht15_prograde6_spin_matched_p_viol': _exact_subset_p(a_15 > 0.0),
            'eht15_retrograde9_spin_matched_p_viol': _exact_subset_p(a_15 < 0.0),
            'eht15_median_eta': float(np.median(eta_15_mc)),
            'eht15_p_viol_a0998': float(np.mean(eta_15_mc > eps_998)),
            'linear_uniform_median_eta': float(np.median(eta_lin_mc)),
            'linear_uniform_p_viol_a0': float(np.mean(eta_lin_mc > eps_0)),
            'linear_uniform_p_viol_a0998': float(np.mean(eta_lin_mc > eps_998)),
            'kuo2014_UL_median_eta_min': float(np.median(eta_kuo_mc)),
            'kuo2014_UL_p_viol_a0': float(np.mean(eta_kuo_mc > eps_0)),
            'kuo2014_UL_p_viol_a0998': float(np.mean(eta_kuo_mc > eps_998)),
        }

    # M87* MC convergence check (5k..200k) for both MH07 and R13 cavity-only
    m87_mc_conv = []
    for nmc_m in [5000, 20000, 50000, 200000]:
        c_mh = _m87_mc(m87_row['log_Pjet'], m87_row['log_Pjet_err_lo'], m87_row['log_Pjet_err_hi'], 3e-4, 20e-4, nmc=nmc_m, seed=123)
        c_r13 = _m87_mc(r13_m87['log_Pjet'], r13_m87['log_Pjet_err_hi'], r13_m87['log_Pjet_err_hi'], 3e-4, 20e-4, nmc=nmc_m, seed=123)
        m87_mc_conv.append({
            'n_mc': nmc_m,
            'mh07_p_viol_a0': c_mh['p_viol_a0'], 'mh07_p_viol_a0998': c_mh['p_viol_a0998'],
            'r13_sym_p_viol_a0': c_r13['p_viol_a0'], 'r13_sym_p_viol_a0998': c_r13['p_viol_a0998'],
        })

    m87_stats = {
        'model_dependence_note': (
            'EHT Paper VIII (arXiv:2105.01173) infers Mdot = (3-20)e-4 Msun/yr solely from '
            '15 passing MAD spinning-BH GRMHD models (all SANE and a*=0 models are eliminated by '
            'polarimetry + P_jet > 1e42 erg/s); results below are conditioned on this MAD GRMHD model inference.'
        ),
        'median_eta_jet': m87_mh07['median_eta_jet'],
        'ci68_eta_jet': m87_mh07['ci68_eta_jet'],
        'p_viol_a0': m87_mh07['p_viol_a0'],
        'p_viol_a07': m87_mh07['p_viol_a07'],
        'p_viol_a09': m87_mh07['p_viol_a09'],
        'p_viol_a0998': m87_mh07['p_viol_a0998'],
        'p_viol_absolute_eta1': m87_mh07['p_viol_absolute_eta1'],
        'pjet_sensitivity_MAD_Mdot': {
            'MH07_43.44_pm0.50': m87_mh07,
            'R13_cavity_only_sym027': m87_r13_sym,
            'R13_cavity_only_asym': m87_r13_asym,
            'Forman17_12Myr_avg': m87_forman17_avg,
            'R13_cavity_plus_Forman_shock': m87_r13_shock,
            'EHT_V_lower_limit_42.0': m87_ehtv_min,
            'HST1_LOFAR_44.0_pm0.30': m87_hst1_lofar,
        },
        'eht_viii_15model_meta': {
            'n_models': len(eht_viii_15),
            'all_MAD': True,
            'mdot_range_Msun_yr': [float(m_15.min()), float(m_15.max())],
            'median_mdot_Msun_yr': float(np.median(m_15)),
            'sim_eta_jet_range': [float(eta_sim_15.min()), float(eta_sim_15.max())],
            'frac_sim_exceeds_own_eps_bind': float(np.mean(eta_sim_15 > eps_15)),
        },
        'alternative_Mdot_priors': m87_alt_mdot_priors,
        'sane_a0_Mdot_comparison': {
            'MH07_43.44_pm0.50': m87_sane_mh07,
            'R13_cavity_only_asym': m87_sane_r13,
        },
        'mc_convergence': m87_mc_conv,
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

    # Pair-by-pair audit of the 8 cavity AGN shared between Merloni & Heinz (2007) and Russell+2013
    overlap_pairs = [
        ('NGC 507', 'NGC507 (R13)'), ('NGC 4374 (M84)', 'M84 (R13)'),
        ('NGC 4472', 'NGC4472 (R13)'), ('NGC 4486 (M87)', 'M87 (R13)'),
        ('NGC 4552 (M89)', 'M89 (R13)'), ('NGC 4636', 'NGC4636 (R13)'),
        ('NGC 4696', 'Centaurus (R13)'), ('NGC 5846', 'NGC5846 (R13)'),
    ]
    mh_sub = df_out[df_out['dataset'] == 'Merloni+2007']
    r13_sub = df_out[df_out['dataset'] == 'Russell+2013']
    dP_ov, dM_ov, ratio_ov = [], [], []
    ov_rows = []
    for n1, n2 in overlap_pairs:
        a = mh_sub[mh_sub['name'] == n1].iloc[0]; b = r13_sub[r13_sub['name'] == n2].iloc[0]
        dP = float(a['log_Pjet'] - b['log_Pjet'])
        dM = float(a['log_Mdot_c2'] - b['log_Mdot_c2'])
        rat = float(a['eta_jet_raw'] / b['eta_jet_raw'])
        dP_ov.append(dP); dM_ov.append(dM); ratio_ov.append(rat)
        ov_rows.append({'mh07_name': n1, 'r13_name': n2, 'dLogP_dex': dP, 'dLogMdotB_dex': dM,
                        'etaB_MH07': float(a['eta_jet_raw']), 'etaB_R13': float(b['eta_jet_raw']), 'etaB_ratio': rat})
    overlap_summary = {
        'N_shared': len(ov_rows),
        'median_dLogP_dex': float(np.median(dP_ov)),
        'median_dLogMdotB_dex': float(np.median(dM_ov)),
        'median_etaB_ratio_MH07_over_R13': float(np.median(ratio_ov)),
        'pairs': ov_rows,
    }
    return {'m87_eht_mad_grmhd': m87_stats, 'bondi_samples': bondi_stats, 'overlap_mh07_vs_r13': overlap_summary}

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
        lam_s = 0.5 * (K_s + 3.0)
        rin_sens[f'Rin_{rin_mult}Rstar'] = {
            'median_K': float(np.median(K_s)), 'p95_K': float(np.percentile(K_s, 95)),
            'median_lam_BP': float(np.median(lam_s)), 'p95_lam_BP': float(np.percentile(lam_s, 95)),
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
        eta_pot_a05 = None
        eta_pot_a0998 = None
        if np.isfinite(row['log_Pjet']) and np.isfinite(row['log_Ldisk']):
            eta_rad_x = 0.05 if row['xrb_state'] == 'Steady_Hard' or '1348' in row['name'] else 0.10
            Mdot_c2 = 10.0**row['log_Ldisk'] / eta_rad_x
            eta_pot_est = float(10.0**row['log_Pjet'] / (eps_mid * Mdot_c2))
            eta_pot_a05 = float(10.0**row['log_Pjet'] / (float(kerr_circular_orbit(r_isco(0.5), 0.5)[4]) * Mdot_c2))
            eta_pot_a0998 = float(10.0**row['log_Pjet'] / (float(kerr_circular_orbit(r_isco(0.998), 0.998)[4]) * Mdot_c2))
        xrb_records.append({
            'name': row['name'], 'state': row['xrb_state'], 'Gamma': float(row['Gamma']),
            'Gamma_ci': [float(row['Gamma_lo']), float(row['Gamma_hi'])],
            'a_range': [float(row['a_star_lo']), float(row['a_star_hi'])],
            'K_mid': float(K_mid), 'K_min_conservative': float(K_min), 'K_max': float(K_max),
            'lam_GR_min_s0': lam_min_s0, 'lam_GR_mid_s0': lam_mid_s0, 'lam_GR_mid_s1': lam_mid_s1,
            'fm_max_mid': float(eps_mid / max(row['Gamma'] - 1.0, 1e-9)),
            'fm_max_conservative': float(eps_hi / max(row['Gamma_lo'] - 1.0, 1e-9)),
            'eta_pot_est': eta_pot_est, 'eta_pot_a05': eta_pot_a05, 'eta_pot_a0998': eta_pot_a0998,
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
    # Exact comparison ratios against YSO medians & exact Sec. 2.3 cold magnetic-nozzle thresholds for Gamma = 8
    yso_med_K = float(np.median(df_yso['K_boost']))
    yso_med_lam = float(np.median(lam_all))
    yso_med_fm = float(np.median(df_yso['f_m']))
    u8 = math.sqrt(8.0**2 - 1.0)
    def _nozzle_fcol_for_gamma(g_tgt, sigM):
        mu = (1.0 + sigM**(2.0 / 3.0))**1.5
        if mu <= g_tgt:
            return None
        return float(sigM / (math.sqrt(g_tgt**2 - 1.0) * (mu / g_tgt - 1.0)))

    u1543_mc = {
        'median_K': float(np.median(K_4u)),
        'ci90_K': [float(np.percentile(K_4u, 5)), float(np.percentile(K_4u, 95))],
        'median_lam_s0': float(np.median(lam_4u_s0)),
        'ci90_lam_s0': [float(np.percentile(lam_4u_s0, 5)), float(np.percentile(lam_4u_s0, 95))],
        'median_lam_s1': float(np.median(lam_4u_s1)),
        'median_fm_max': float(np.median(fm_max_4u)),
        'p95_fm_max': float(np.percentile(fm_max_4u, 95)),
        'ratio_K_vs_YSO_median': float(np.median(K_4u) / yso_med_K),
        'ratio_lam_s0_vs_YSO_median': float(np.median(lam_4u_s0) / yso_med_lam),
        'ratio_lam_s1_vs_YSO_median': float(np.median(lam_4u_s1) / yso_med_lam),
        'ratio_YSO_fm_median_vs_fm_max': float(yso_med_fm / np.median(fm_max_4u)),
        'ratio_K_vs_YSO_Rin5_median': float(np.median(K_4u) / rin_sens['Rin_5.0Rstar']['median_K']),
        'ratio_lam_s0_vs_YSO_Rin5_median': float(np.median(lam_4u_s0) / rin_sens['Rin_5.0Rstar']['median_lam_BP']),
        'nozzle_Gamma8_thresholds': {
            'sigma_M_min_full_conversion': float((8.0**(2.0 / 3.0) - 1.0)**1.5),
            'sigma_M_uncollimated_Michel': float(u8**3),
            'f_col_at_sigmaM_6': _nozzle_fcol_for_gamma(8.0, 6.0),
            'f_col_at_sigmaM_10': _nozzle_fcol_for_gamma(8.0, 10.0),
            'f_col_at_sigmaM_30': _nozzle_fcol_for_gamma(8.0, 30.0),
        },
        'prob_K_exceeds_YSO_p95': float(np.mean(K_4u > float(np.percentile(df_yso['K_boost'], 95)))),
        'prob_fm_below_YSO_median': float(np.mean(fm_max_4u < yso_med_fm)),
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
    # Cygnus X-1 cross-check with Miller-Jones et al. (2021, Science 371:1046): M=21.2 Msun, a*=0.9985, Lx~0.015 Ledd
    eps_mj = float(kerr_circular_orbit(r_isco(0.9985), 0.9985)[4])
    cygx1_mj21 = {
        'M_BH_Msun': 21.2, 'a_star': 0.9985, 'Gamma': 1.5,
        'K': float((1.5 - 1.0) / eps_mj),
        'lam_GR_s0': float(kerr_bp_required_lambda(r_isco(0.9985), 0.9985, 1.5, sigma_inf=0.0)),
        'eta_pot_est': float((10.0**36.48) / (eps_mj * (0.015 * 21.2 * L_EDD_PER_MSUN / 0.05))),
    }
    return {'yso': yso_summary, 'xrb': xrb_records, 'xrb_4U1543_mc': u1543_mc, 'xrb_cygx1_mj21': cygx1_mj21, 'tde': tde_summary}

# =====================================================================
# MODULE 4: CLEAN PUBLICATION-GRADE FIGURES
# =====================================================================
def make_figures(df_yso, df_xrb, df_tde, df_blz, df_cav, results):
    plt.rcParams.update({'font.size': 10, 'axes.labelsize': 10.5, 'axes.titlesize': 11, 'legend.fontsize': 7.8})

    # --- FIGURE 1: Unified Dimensionless Plane (K vs eta_pot) ---
    fig, ax = plt.subplots(figsize=(8.8, 6.0), dpi=180)
    K_grid = np.geomspace(1e-4, 5e3, 400)
    ax.axhspan(1.0, 1e3, color='#ffd6d6', alpha=0.36, zorder=0, label=r'Exceeds stationary pure-disk bound ($\tilde{\eta}_{\rm pot}>1$)')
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
    x_lo_f1, y_lo_f1 = 5e-4, 2e-4
    for sub_t, filled, tag_t in [
        (tde_det, True, 'measured'),
        (tde_lim, False, 'lower limits'),
    ]:
        tK = (sub_t['Gamma'].values - 1.0) / eps_07
        Md = (sub_t['mdot_launch_Edd'].values * (10**6.5 * L_EDD_PER_MSUN)) / 0.10
        te = (10.0**sub_t['log_Pjet_est'].values) / (eps_07 * Md)
        in_view = (tK >= x_lo_f1) & (te >= y_lo_f1)
        n_in = int(np.sum(in_view))
        n_tot = len(sub_t)
        lbl_t = f'TDE outflows: {tag_t} (Cendes+24, {n_in}/{n_tot} in view)'
        if filled:
            ax.scatter(tK[in_view], te[in_view], marker='v', c='#ff7f0e', s=52, alpha=0.95, edgecolors='k', lw=0.6, label=lbl_t, zorder=5)
        else:
            ax.scatter(tK[in_view], te[in_view], marker='v', facecolors='none', edgecolors='#ff7f0e', s=52, alpha=0.95, lw=1.2, label=lbl_t, zorder=5)
            for xv, yv in zip(tK[in_view], te[in_view]):
                ax.annotate('', xy=(xv * 1.9, yv * 1.9), xytext=(xv, yv),
                            arrowprops=dict(arrowstyle='->', color='#ff7f0e', lw=0.8, alpha=0.8), zorder=4)

    xrb_offsets = {'Cygnus X-1': (8, -12), 'MAXI J1348-630': (-86, 4), 'GRS 1915+105': (-16, -22)}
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
                label=r'4U 1543-47 XRB (Zhang+25, $\Gamma\approx 8$, $\mathcal{K}$ 90% CI; $y$ arb.)')
    ax.annotate('4U 1543-47\n($\\mathcal{K}$ only; y arb.)', (u4_med, 0.55), xytext=(-2, -30),
                textcoords='offset points', fontsize=7.5, fontweight='bold', color='#e31a1c',
                bbox=dict(facecolor='#fff2cc', alpha=0.85, edgecolor='none', pad=0.8), zorder=9)

    m87_eta = results['cavity_agn']['m87_eht_mad_grmhd']['median_eta_jet'] / eps_07
    m87_eta_r13 = results['cavity_agn']['m87_eht_mad_grmhd']['pjet_sensitivity_MAD_Mdot']['R13_cavity_only_asym']['median_eta_jet'] / eps_07
    m87_K = (3.0 - 1.0) / eps_07
    ax.plot([m87_K, m87_K], [m87_eta_r13, m87_eta], color='#000000', ls=':', lw=1.4, zorder=7)
    ax.scatter([m87_K], [m87_eta], marker='X', c='#000000', s=125, edgecolors='white', lw=0.8,
               label=r'M87* EHT MAD-GRMHD $\dot{M}$ (MH07 $P_{\rm jet}$, $a_*=0.7$)', zorder=8)
    ax.scatter([m87_K], [m87_eta_r13], marker='X', facecolors='white', edgecolors='#000000', s=95, lw=1.3,
               label=r'M87* EHT MAD-GRMHD $\dot{M}$ (R13 cavity only, $a_*=0.7$)', zorder=8)
    ax.annotate('M87* (MAD)\nMH07 / R13', (m87_K, m87_eta), xytext=(-68, 8), textcoords='offset points', fontsize=7.5, fontweight='bold')

    Prad = 10.0**df_blz['log_Prad'].values
    Pe = 10.0**df_blz['log_Pe'].values
    PB = 10.0**df_blz['log_PB'].values
    Pp_cat = 10.0**df_blz['log_Pp'].values
    Gam_blz = df_blz['Gamma'].values
    Pp_net = Pp_cat * (1.0 - (1.0 + ME_OVER_MP) / Gam_blz)
    Ldisk = 10.0**df_blz['log_Ldisk'].values
    blz_K = (Gam_blz - 1.0) / eps_998
    blz_eta_ep = (0.10 / eps_998) * ((Prad + Pe + PB + Pp_net) / Ldisk)
    blz_eta_pair = (0.10 / eps_998) * ((Prad + Pe + PB) / Ldisk)
    ax.scatter(blz_K, blz_eta_ep, marker='o', c='#e41a1c', s=18, alpha=0.65, edgecolors='none',
               label=r'Fermi blazars ($e^-p$ net, $f_p=1$, $a_*=0.998$, $\eta_{\rm rad}=0.10$, N=217)', zorder=5)
    ax.scatter(blz_K, blz_eta_pair, marker='o', facecolors='none', edgecolors='#377eb8', s=20, alpha=0.72, lw=0.8,
               label=r'Fermi blazars (pure $e^\pm$, $f_p=0$, $a_*=0.998$, $\eta_{\rm rad}=0.10$)', zorder=5)

    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(5e-4, 3e2); ax.set_ylim(2e-4, 3e2)
    ax.set_xlabel(r'Dimensionless Kinetic Boost $\mathcal{K} \equiv (\Gamma_\infty - 1)c^2 / \Phi_{\rm in}$  [YSO: $(v_{\rm jet}/v_K)^2$]')
    ax.set_ylabel(r'Potential-Normalized Jet Efficiency $\tilde{\eta}_{\rm pot} \equiv P_{\rm jet}^{\rm net} / (\dot{M}_{\rm in}\Phi_{\rm in})$')
    ax.set_title('Unified Cross-Class Jet Launch Diagnostic: YSOs vs. TDEs vs. BH XRBs vs. AGN')
    ax.legend(loc='upper left', ncol=1, framealpha=0.94, fontsize=7.0)
    ax.grid(True, which='major', alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig1_dimensionless_plane.png'))
    plt.close(fig)

    # --- FIGURE 2: Composition-Energetics Squeeze (with f_rad sensitivity) + Exact Kerr Lever Arm ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 5.0), dpi=180)
    fp_grid = np.geomspace(1e-4, 1.0, 220)
    n_pair_per_p = (1.0 - fp_grid) / (2.0 * fp_grid)
    fp_surv_raw_fig = (Prad - Pe - PB) / Pp_net
    feas_fig = fp_surv_raw_fig <= 1.0
    fp_both_fig = np.maximum(np.maximum(0.0, fp_surv_raw_fig[feas_fig]), 1.0 / 41.0)
    for R_ceil, col, ls, lbl in [
        (float(kerr_circular_orbit(r_isco(0.998), 0.998)[4]) / 0.30 - 1.0, '#984ea3', '-.',
         r'$f_{\rm rad}=0.93\ (R_{\rm c}=0.07)$'),
        (1.00, '#000000', ':', r'$f_{\rm rad}=0.50\ (R_{\rm c}=1.0)$'),
        (float(kerr_circular_orbit(r_isco(0.998), 0.998)[4]) / 0.10 - 1.0, '#e41a1c', '-',
         r'$f_{\rm rad}=0.31\ (R_{\rm c}=2.21)$'),
        (4.00, '#377eb8', '--', r'$f_{\rm rad}=0.20\ (R_{\rm c}=4.0)$'),
        (9.00, '#2ca02c', '-', r'$f_{\rm rad}=0.10\ (R_{\rm c}=9.0)$'),
        (19.00, '#a65628', ':', r'$f_{\rm rad}=0.05\ (R_{\rm c}=19.0)$'),
    ]:
        vfrac = [np.mean(((Prad + Pe + PB + fp * Pp_net) / Ldisk) > R_ceil) for fp in fp_grid]
        ax1.plot(n_pair_per_p, vfrac, color=col, ls=ls, lw=2.0, label=lbl)
        both_val = float(np.mean(((Prad[feas_fig] + Pe[feas_fig] + PB[feas_fig] + fp_both_fig * Pp_net[feas_fig]) / Ldisk[feas_fig]) > R_ceil))
        ax1.scatter([20.0], [both_val], marker='D', c=col, edgecolors='k', s=34, lw=0.6, zorder=6)
    ax1.scatter([], [], marker='D', c='white', edgecolors='k', s=34, lw=0.8,
                label=r'Diamonds: + surv. cut ($N=215$ feas.)')
    ax1.axvline(20.0, color='#ff7f00', lw=1.8, ls='--', label=r'Pair cap alone ($n_\pm/n_p \leq 20$, $N=217$)')
    ax1.axvspan(20.0, 1e4, color='#ff7f00', alpha=0.14)
    ax1.set_xscale('log'); ax1.set_xlim(1e-2, 2e3); ax1.set_ylim(0, 1.06)
    ax1.set_xlabel(r'Pair-to-Proton Ratio $n_\pm / n_p = (1 - f_p)/(2 f_p)$')
    ax1.set_ylabel('Fraction Exceeding Specified Pure-Disk Bound')
    ax1.set_title(r'Composition & $f_{\rm rad}$ Squeeze (Net Energy Basis)')
    ax1.legend(loc='upper right', bbox_to_anchor=(0.995, 0.955), fontsize=6.0, framealpha=0.95)
    ax1.grid(True, alpha=0.25)

    a_grid = np.linspace(-0.99, 0.998, 300)
    ri_g = r_isco(a_grid)
    ax2.axhspan(1.82, 3.51, color='#2ca02c', alpha=0.28, label=r'YSO empirical $\lambda_{\rm BP}$ (5th–95th pct: 1.8–3.5)')
    for gam, s_inf, col, ls, lbl in [
        (1.5, 0.0, '#9467bd', ':', r'Steady hard XRB ($\Gamma=1.5,\ \sigma_\infty=0$)'),
        (4.6, 0.0, '#ff7f00', '--', r'4U 1543-47 90% CI low ($\Gamma=4.6,\ \sigma_\infty=0$)'),
        (8.0, 0.0, '#e31a1c', '-', r'4U 1543-47 median ($\Gamma=8.0,\ \sigma_\infty=0$)'),
        (13.0, 0.0, '#b30000', '-', r'Blazar median ($\Gamma=13,\ \sigma_\infty=0$)'),
        (13.0, 1.0, '#67000d', '-.', r'Blazar median ($\Gamma=13,\ \sigma_\infty=1$)'),
    ]:
        ax2.plot(a_grid, kerr_bp_required_lambda(ri_g, a_grid, gam, sigma_inf=s_inf), color=col, ls=ls, lw=1.9, label=lbl)
    ax2.set_yscale('log'); ax2.set_xlim(-1.0, 1.0); ax2.set_ylim(1.0, 550.0)
    ax2.set_xlabel(r'Black Hole Dimensionless Spin $a_*$')
    ax2.set_ylabel(r'Minimum Kerr Disk Lever Arm $\lambda_{\rm GR} = L/L_{\rm circ}(r_{\rm ISCO})$')
    ax2.set_title(r'Exact Kerr Lever-Arm Lower Bound vs. YSO Empirical Band')
    ax2.legend(loc='upper right', fontsize=7.1, framealpha=0.95)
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
        ('EHT_M87', 'X', '#d62728', r'M87* EHT MAD-GRMHD $\dot{M}$ (MH07 $P_{\rm jet}$)'),
    ]:
        sub = df_cav[df_cav['dataset'] == dset]
        xv = 10.0**sub['log_Mdot_c2'].values
        yv = 10.0**sub['log_Pjet'].values
        xlo = xv * (1.0 - 10.0**(-sub['log_Mdot_c2_err'].values))
        xhi = xv * (10.0**(sub['log_Mdot_c2_err'].values) - 1.0)
        ylo = yv * (1.0 - 10.0**(-sub['log_Pjet_err_lo'].values))
        yhi = yv * (10.0**(sub['log_Pjet_err_hi'].values) - 1.0)
        ax1.errorbar(xv, yv, xerr=[xlo, xhi], yerr=[ylo, yhi],
                     fmt=mk, color=col, ms=6.5 if dset!='EHT_M87' else 10, alpha=0.88, capsize=2, label=lbl)
    # Also show M87* at the same EHT MAD-GRMHD Mdot using Russell+2013 cavity-only P_cav = 10^42.90 erg/s
    m87_eht = df_cav[df_cav['dataset'] == 'EHT_M87'].iloc[0]
    m87_r13 = df_cav[df_cav['name'] == 'M87 (R13)'].iloc[0]
    xm87 = 10.0**m87_eht['log_Mdot_c2']
    ym87_mh = 10.0**m87_eht['log_Pjet']
    ym87_r13 = 10.0**m87_r13['log_Pjet']
    ax1.plot([xm87, xm87], [ym87_r13, ym87_mh], color='#d62728', ls=':', lw=1.4, zorder=4)
    ax1.errorbar([xm87], [ym87_r13],
                 yerr=[[ym87_r13 * (1.0 - 10.0**(-m87_r13['log_Pjet_err_lo']))],
                       [ym87_r13 * (10.0**(m87_r13['log_Pjet_err_hi']) - 1.0)]],
                 fmt='X', color='#d62728', mfc='white', mec='#d62728', ms=9.5, mew=1.5, capsize=2, zorder=5,
                 label=r'M87* EHT MAD $\dot{M}$ (R13 cavity only)')
    # And polarimetry-passing SANE a*=0 Mdot comparison (4.5e-2 Msun/yr) with MH07 P_jet
    x_sane = 4.48e-2 * MSUN_YR_C2
    ax1.scatter([x_sane], [ym87_mh], marker='D', facecolors='none', edgecolors='#d62728', s=60, lw=1.3, zorder=5,
                label=r'M87* SANE $a_*=0$ $\dot{M}$ (pol.-only, MH07)')
    ax1.set_xscale('log'); ax1.set_yscale('log')
    ax1.set_xlim(5e42, 5e46); ax1.set_ylim(1e41, 6e46)
    ax1.set_xlabel(r'Accretion Rest-Mass Power $\dot{M}_{\rm acc} c^2$ [erg s$^{-1}$] (Bondi UL or EHT GRMHD)')
    ax1.set_ylabel(r'Calorimetric Jet Kinetic Power $P_{\rm jet}$ [erg s$^{-1}$]')
    ax1.set_title('Composition-Independent Calorimetric Test (Cavity AGN & M87*)')
    ax1.legend(loc='upper left', fontsize=6.3, framealpha=0.94)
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
    ax2.legend(loc='upper right', fontsize=7.2, framealpha=0.95)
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
        json.dump(results, f, indent=2, allow_nan=False)

    print("\n================ UPDATED FINAL RESULTS (VERIFIED NATURE VIZIER MBH) ================")
    print(f"Total verified real objects: N = {results['catalog_counts']['total']}")
    print(f"Kerr Alfvén confinement examples (theta_A=45 deg):")
    for af in bench['kerr_alfven_table']:
        print(f"  a*={af['a_star']:5.3f}, lam={af['lam_GR']:4.1f}: R_A/R_L={af['R_A_over_R_L']:.5f}, (R_A/r0)^2={af['R_A_over_r0_sq']:6.2f}, E={af['E_tot']:6.2f}")
    print(f"\nBlazars (N={blz_res['N_total']}, N_MBH={blz_res['N_with_MBH']}, N_surv_feas={blz_res['N_surv_feasible']}, verified med log_MBH={blz_res['median_log_MBH_verified']:.2f}):")
    print(f"  Survival-infeasible objects (fp_surv > 1): {[(r['name'], round(r['fp_surv_required_net'], 3)) for r in blz_res['survival_infeasible_objects']]}")
    print(f"  med L_disk/L_Edd = {blz_res['median_lambda_Edd_disk']:.3f} (IQR {blz_res['iqr_lambda_Edd_disk'][0]:.3f}..{blz_res['iqr_lambda_Edd_disk'][1]:.3f})")
    print(f"  med (L_disk+P_ep^net)/L_Edd = {blz_res['median_mdot_req_ep_EddNT']:.2f} (IQR {blz_res['iqr_mdot_req_ep_EddNT'][0]:.2f}..{blz_res['iqr_mdot_req_ep_EddNT'][1]:.2f})")
    print(f"  Spin- & f_rad-indep sub-Eddington violation (net basis): e-p = {blz_res['n_superEdd_ep']}/191 ({blz_res['frac_superEdd_ep']:.3f}, cons {blz_res['frac_superEdd_ep_cons']:.3f}), pair cap alone = {blz_res['n_superEdd_cap20_alone']}/191 ({blz_res['frac_superEdd_cap20_alone']:.3f}), surv alone (N=190) = {blz_res['n_superEdd_surv_alone_feas']}/190 ({blz_res['frac_superEdd_surv_alone_feas']:.3f}), pair cap+surv (N=190) = {blz_res['n_superEdd_cap20_and_surv_feas']}/190 ({blz_res['frac_superEdd_cap20_and_surv_feas']:.3f}), pure pairs = {blz_res['n_superEdd_pair']}/191 ({blz_res['frac_superEdd_pair']:.3f}), Prad only = {blz_res['n_superEdd_rad']}/191 ({blz_res['frac_superEdd_rad']:.3f})")
    print("  Deterministic f_rad grid (spin-independent R_ceil, net energy basis):")
    for row in blz_res['deterministic_frad_grid']:
        print(f"    f_rad={row['f_rad']:4.2f} (R_ceil={row['R_JL_ceil']:5.2f}): ep={row['frac_viol_ep']:.3f}, pair={row['frac_viol_pair_floor']:.3f}, Prad={row['frac_viol_rad_only']:.3f}, cap20={row['frac_exceeds_cap20_alone']:.3f}, surv(215)={row['frac_exceeds_surv_alone_feas']:.3f}, both(215)={row['frac_exceeds_cap20_and_surv_feas']:.3f} | med Mdot/Mdot_Edd={row['median_Mdot_disk_over_EddNT']:5.2f} (frac>1={row['frac_Mdot_disk_superEdd']:.3f})")
    print("  MC f_rad prior sensitivity (N_MC=50,000, net energy basis):")
    for pname, rec in blz_res['mc_frad_sensitivity'].items():
        print(f"    {pname:22s} (spin_in_ceil={str(rec['spin_enters_R_ceil']):5s}): ep={rec['p_viol_ep']:.4f}, pair={rec['p_viol_pair']:.4f}, Prad={rec['p_viol_rad']:.4f}, cap20={rec['p_exceeds_cap20_alone']:.4f}, surv(215)={rec['p_exceeds_surv_alone_feas']:.4f}, both(215)={rec['p_exceeds_cap20_and_surv_feas']:.4f} | P(Mdot_disk>Edd)={rec['p_Mdot_disk_superEdd']:.4f}")
    for k, d in blz_res['deterministic_scenarios'].items():
        print(f"  {k:18s} (R_ceil={d['R_JL_ceil']:4.2f}): viol_ep={d['frac_viol_ep']:.3f}, viol_pair={d['frac_viol_pair_floor']:.3f}, viol_Prad={d['frac_viol_rad_only']:.3f}, cap20={d['frac_exceeds_cap20_alone']:.3f}, surv(215)={d['frac_exceeds_surv_alone_feas']:.3f}, both(215)={d['frac_exceeds_cap20_and_surv_feas']:.3f}")
    print("  MC Convergence (f_rad ~ U[0.3, 0.9], net energy basis):")
    for row in blz_res['mc_convergence']:
        print(f"    N_MC={row['n_mc']:6d}: ep={row['p_viol_ep']:.4f}, cap20={row['p_exceeds_cap20_alone']:.4f}, surv(215)={row['p_exceeds_surv_alone_feas']:.4f}, both(215)={row['p_exceeds_cap20_and_surv_feas']:.4f}, subEdd_ep={row['p_superEdd_ep']:.4f}, subEdd_cap20={row['p_superEdd_cap20_alone']:.4f}, subEdd_both={row['p_superEdd_cap20_and_surv_feas']:.4f}")
    print("\nM87* EHT Paper VIII MAD-GRMHD Sensitivity (Mdot in [3,20]e-4 Msun/yr):")
    for label, st in cav_res['m87_eht_mad_grmhd']['pjet_sensitivity_MAD_Mdot'].items():
        print(f"  {label:30s}: med_eta={st['median_eta_jet']:.3f} [{st['ci68_eta_jet'][0]:.3f},{st['ci68_eta_jet'][1]:.3f}] | P(a=0)={st['p_viol_a0']:.3f}, P(0.7)={st['p_viol_a07']:.3f}, P(0.9)={st['p_viol_a09']:.3f}, P(0.998)={st['p_viol_a0998']:.3f}, P(>1)={st['p_viol_absolute_eta1']:.3f}")
    print("  SANE a*=0 pol.-only comparison (Mdot in [4.11,4.89]e-2 Msun/yr):")
    for label, st in cav_res['m87_eht_mad_grmhd']['sane_a0_Mdot_comparison'].items():
        print(f"    {label:28s}: med_eta={st['median_eta_jet']:.4f} | P(a=0)={st['p_viol_a0']:.3f}, P(0.998)={st['p_viol_a0998']:.3f}")
    print("\nCavity AGN (Russell+13 P_B = 0.1 Mdot_B c^2):")
    for ds, st in cav_res['bondi_samples'].items():
        print(f"  {ds} (N={st['N']}): med eta_Bondi={st['median_eta_Bondi']:.4f}, max={st['max_eta_Bondi']:.3f} ({st['max_object']}); viol a*=0 (fB=1/0.1): {st['frac_viol_a0_fB1.0']:.2f}/{st['frac_viol_a0_fB0.1']:.2f}; viol a*=0.998 (fB=0.1/0.01): {st['frac_viol_a0998_fB0.1']:.2f}/{st['frac_viol_a0998_fB0.01']:.2f}")
    print("\nYSO R_in Sensitivity:")
    for k, v in cc_res['yso']['ALL_YSO']['R_in_sensitivity'].items():
        print(f"  {k}: med K={v['median_K']:.2f} (p95={v['p95_K']:.2f}), med eta_pot={v['median_eta_pot']:.3f} (frac>1={v['frac_eta_gt1']:.3f})")
    print(f"\nDone in {results['runtime_s']} s.")

if __name__ == '__main__':
    main()
