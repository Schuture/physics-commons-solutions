"""Thermal photon-pair emission and a two-channel escape test.

All energies in eV internally. The contact term is -phi^2 F^2/(4 M_gamma^2).
See solution.md, sections 5 and 6. This is an optically thin, fixed-background
estimate, conditional on negligible additional opacities and dilution of the
emitted population. A failed escape test never gives a cooling exclusion.
"""

from functools import lru_cache

import numpy as np
from scipy.special import roots_legendre, zeta

import chameleon_bounds as cb

PI = np.pi
M_N = cb.M_P
M_PL = cb.M_PL
HB = dict(rho_g_cm3=1.0e4, T_eV=8.6e3, wp_eV=2.04e3,
          R_cm=3.0e9, eps_max_erg_g_s=10.)
SN = dict(rho_g_cm3=3.0e14, T_eV=30.0e6, wp_eV=9.0e6,
          R_cm=1.0e6, eps_max_erg_g_s=1.0e19)
RG_DIAG = dict(rho_g_cm3=1.0e6, T_eV=8.6e3, eps_max_erg_g_s=10.)
STARS = ("sun", "hb", "sn")
# The scattering estimate uses a relativistic scalar. Omit massive cases
# rather than extrapolate the massless opacity or declare kinematic trapping.
MASS_RATIO_MAX = 0.01
N_SUN = 161
N_P = 64
N_C = 12
PMAX = 50.


def sym_rho_star(mu_eV, beta_m):
    return (mu_eV * M_PL)**2 / beta_m


def sym_profile(rho, mu_eV, beta_m):
    """Local minimum times sqrt(lambda), fluctuation mass squared, broken phase."""
    x = np.asarray(rho, dtype=float) / sym_rho_star(mu_eV, beta_m)
    return (mu_eV * np.sqrt(np.maximum(1 - x, 0.)),
            mu_eV**2 * np.where(x < 1., 2. * (1. - x), x - 1.), x < 1.)


@lru_cache(maxsize=32)
def nodes(n, end):
    """Gauss-Legendre nodes on [0,end]."""
    x, w = roots_legendre(n)
    return .5 * end * (1 + x), .5 * end * w


def pair_prod_Q_M4(T_eV, wp_eV=0., ms_eV=0., use_bose=True, n_gl=N_P,
                   n_cos=N_C, pmax=PMAX, prescription="cm"):
    """Q times M_gamma^4 [eV^9] for two transverse photons into real scalars.

    Integrate independent photon momenta p/T and the angle in the fluid frame.
    cm = original CM transverse polarization approximation for massive photons.
    fluid = transverse projectors defined with the two fluid-frame momenta.
    Both use the simplified dispersion E^2=p^2+wp^2, with unit pole residue.
    1/(1024 pi^5) = (1/2!)(1/2!)/(32 pi^4)/(8 pi) multiplies the
    polarization SUM, including both photon modes. No extra degeneracy factor.
    """
    if T_eV <= 0. or wp_eV < 0. or ms_eV < 0.:
        raise ValueError("Require T>0, wp>=0, ms>=0")
    if prescription not in ("cm", "fluid"):
        raise ValueError(prescription)
    a, b = wp_eV / T_eV, ms_eV / T_eV
    p, wp = nodes(n_gl, pmax)
    e = np.hypot(p, a)
    f = 1. / np.expm1(e) if use_bose else np.exp(-e)
    h = wp * p**2 * f / e
    A = e[:, None] * e[None, :]
    B = p[:, None] * p[None, :]
    weight = h[:, None] * h[None, :] * (e[:, None] + e[None, :])
    # s/T^2 = 2(a^2 + A - B cos(theta)). Integrate only above threshold.
    # c=cmax-(1+cmax)t^2 removes a square-root cusp at an angular endpoint.
    t, wt = nodes(n_cos, 1.)
    cmax = np.clip((a*a + A - 2*b*b) / B, -1., 1.)
    integ = np.zeros_like(A)
    for v, w in zip(t, wt):
        c = cmax - (1 + cmax) * v*v
        d = A - B*c
        ps = np.sqrt(np.maximum(1 - 2*b*b / (a*a + d), 0.))
        if prescription == "cm":
            amp = 8. * d**2
        else:
            amp = 4. * (d**2 + (A*c - B)**2)
        integ += w * 2. * v * (1 + cmax) * ps * amp
    return float(np.sum(integ * weight) * T_eV**9 / (1024. * PI**5))


def core_cut(env):
    """Convert the specific energy-loss cut to Q in eV^5."""
    return env["rho_g_cm3"] * cb.G_CM3_TO_EV4 * env["eps_max_erg_g_s"] * cb.HBAR / cb.C_CM**2


def core_upper(env, ms_eV, **kw):
    q = pair_prod_Q_M4(env["T_eV"], env["wp_eV"], ms_eV, **kw)
    return float(1e-9 * (q / core_cut(env))**.25)


def solar_profile(grid, n=N_SUN):
    """Linear radii, central bin held constant inward, last tabulated shell outward."""
    r = grid["r"] if n is None else np.linspace(0., grid["r"][-1], n)
    if r[0] != 0.:
        r = np.r_[0., r]
    return dict(r=r, **{k: np.interp(r, grid["r"], grid[k]) for k in ("rho", "wp", "T")})


def solar_L4(profile, mu_eV=None, beta_m=None, **kw):
    """L M_gamma^4 for the listed shells. None means a massless final state."""
    if mu_eV is None:
        ms2 = np.zeros_like(profile["rho"])
    else:
        _, ms2, _ = sym_profile(profile["rho"], mu_eV, beta_m)
    q = np.array([pair_prod_Q_M4(T, wp, ms, **kw)
                  for T, wp, ms in zip(profile["T"], profile["wp"], np.sqrt(ms2))])
    r = profile["r"]
    return float(np.trapezoid(4 * PI * r**2 * q, r))


def solar_scan_profile(grid):
    """Integrate the massless term on the entire table just once per scan.

    Only the small difference L(m)-L(0) is evaluated on 161 shells at each
    point. Direct, all-shell nonzero-mass checks are given by convergence().
    """
    profile = solar_profile(grid)
    profile["L4_zero_raw"] = solar_L4(solar_profile(grid, None))
    profile["L4_zero_coarse"] = solar_L4(profile)
    return profile


def solar_upper(profile, mu_eV, beta_m, **kw):
    """Single-channel luminosity scale before applying the transparency cut."""
    l4 = solar_L4(profile, mu_eV, beta_m, **kw)
    if "L4_zero_raw" in profile:
        if kw:
            raise ValueError("Scan subtraction requires the same default momentum grid")
        l4 = profile["L4_zero_raw"] + (l4 - profile["L4_zero_coarse"])
    return float(1.e-9 * (l4 / (.03 * cb.L_SUN_EV2))**.25)


def gamma_tau_M4(T, E_phi):
    """n_gamma sigma M_gamma^4 [eV^5] at s_typ = 2 E_phi (2.7 T)."""
    return 2. * zeta(3.) * T**3 / PI**2 * (2. * E_phi * 2.7 * T) / (48. * PI)


def mean_opacity_ratio():
    """Angle- and energy-averaged massless scattering opacity / typical estimate.

    Emitted mean scalar energy for photon fusion = 4 zeta(5)/zeta(4) times T.
    Target mean photon energy = 3 zeta(4)/zeta(3) times T. The factor 4/3
    averages (1-c)^2 from the flux times the cross section.
    """
    return float((4. / 3.) * (4 * zeta(5.) / zeta(4.)) * (3 * zeta(4.) / zeta(3.)) / 2.7**2)


def opacity_inputs(grid):
    """Reference path from the center through each source.

    Free targets n_N=rho/m_N, sigma_N=beta_m^2 m_N^2/(4 pi M_Pl^4).
    Photons use the characteristic-energy prescription of the original SN
    calculation. For the Sun the scalar keeps its central reference energy.
    """
    out = {}
    for name in STARS:
        if name == "sun":
            p = solar_profile(grid, None)
            col = np.trapezoid(p["rho"], p["r"])           # eV^3
            T = p["T"][0]
            g4 = np.trapezoid(gamma_tau_M4(p["T"], 2.7*T), p["r"])
        else:
            env = HB if name == "hb" else SN
            T = env["T_eV"]
            L = env["R_cm"] / cb.HBARC_CM
            col = env["rho_g_cm3"] * cb.G_CM3_TO_EV4 * L
            g4 = gamma_tau_M4(T, 2.7*T) * L
        beta_N = np.sqrt(4. * PI * M_PL**4 / (M_N * col))
        mg = g4**.25 * 1e-9
        out[name] = {
            "column_g_cm2": float(col * cb.HBARC_CM / cb.G_CM3_TO_EV4),
            "beta_m_tauN1": float(beta_N),
            "Mg_tauGamma1_GeV": float(mg),
            "Mg_tauGamma1_thermal_test_GeV": float(mg * mean_opacity_ratio()**.25),
            "E_phi_typ_eV": float(2.7 * T),
        }
    return out


def tau_nucleon(beta_m, op):
    return float((beta_m / op["beta_m_tauN1"])**2)


def escape_window(tau_n, gamma_edge, upper):
    """Open interval with tau_N + tau_gamma < 1 and excess emissivity."""
    if tau_n >= 1.:
        return None, "opaque_N"
    if upper is None:
        return None, "outside_light_range"
    lower = float(gamma_edge * (1. - tau_n)**(-.25))
    if lower >= upper:
        return None, "no_overlap"
    return [lower, float(upper)], "thin_window"


def pair_prod_bounds(grid, mu_eV, beta_m, *, opacities=None, profile=None):
    """Conditional windows. Report null for every untested or opaque case."""
    if opacities is None:
        opacities = opacity_inputs(grid)
    if profile is None:
        profile = solar_scan_profile(grid)
    out = {}
    for name in STARS:
        if name == "sun":
            rho, T = grid["rho"][0], grid["T"][0]
        else:
            env = HB if name == "hb" else SN
            rho, T = env["rho_g_cm3"] * cb.G_CM3_TO_EV4, env["T_eV"]
        _, ms2, broken = sym_profile(rho, mu_eV, beta_m)
        m_core = float(np.sqrt(ms2))
        ratio = max(m_core, np.sqrt(2.) * mu_eV) / T
        op = opacities[name]
        tau = tau_nucleon(beta_m, op)
        upper = None
        if tau < 1. and ratio <= MASS_RATIO_MAX:
            upper = (solar_upper(profile, mu_eV, beta_m) if name == "sun"
                     else core_upper(env, m_core))
        window, status = escape_window(tau, op["Mg_tauGamma1_GeV"], upper)
        out[name] = {
            "tau_N": tau,
            "ms_core_eV": m_core,
            "broken_core": bool(broken),
            "max_core_vac_mass_over_Tcore": float(ratio),
            "status": status,
            "window_GeV": window,
        }
    return out


def normalization_checks():
    """OP = Olive & Pospelov, 0709.3825 (2.2)-(2.3), (3.9)-(3.12).

    C=M_*/sqrt(xi_F), M_gamma=sqrt(2) C. Coefficients multiply T^9 divided
    by the stated scale to the fourth power. Compare like statistics first.
    """
    mb = 6. / PI**5
    be = mb * zeta(4.) * zeta(5.)
    op = PI * zeta(3.) / 63.
    # Independent kinetic expression using two uncorrelated photon energies.
    # For blackbody photons at T=1, <E^n> = (n+2)! zeta(n+3)/(2 zeta(3)).
    n = 2*zeta(3.)/PI**2
    m1, m2, m3 = 3*zeta(4.)/zeta(3.), 12*zeta(5.)/zeta(3.), 60*zeta(6.)/zeta(3.)
    c_kinetic = n**2 * m1 * m2 / (96.*PI)
    c_single = n**2 * m3 / (16.*PI)
    def edge(c):
        return float(1.e-9 * (c * SN["T_eV"]**9 / core_cut(SN))**.25)
    grid = []
    for np_, nc, cutoff in [(32, 8, 40.), (N_P, N_C, PMAX), (96, 20, 60.), (128, 24, 70.)]:
        kw = dict(n_gl=np_, n_cos=nc, pmax=cutoff)
        qmb = pair_prod_Q_M4(1., use_bose=False, **kw)
        qbe = pair_prod_Q_M4(1., **kw)
        qsn = pair_prod_Q_M4(1., .3, **kw)
        qsn_fluid = pair_prod_Q_M4(1., .3, prescription="fluid", **kw)
        grid.append(dict(N_p=np_, N_cos=nc, pmax_over_T=cutoff, MB=qmb, BE=qbe,
                         MB_rel_error=abs(qmb / mb - 1), BE_rel_error=abs(qbe / be - 1),
                         BE_SN_cm=qsn, BE_SN_fluid=qsn_fluid,
                         Mg_SN_cm_GeV=edge(qsn), Mg_SN_fluid_GeV=edge(qsn_fluid)))
    return {
        "M_gamma_over_C": float(np.sqrt(2.)),
        "coefficient_Mgamma_MB": mb, "coefficient_Mgamma_BE": be,
        "coefficient_C_MB": mb / 4., "coefficient_C_BE": be / 4.,
        "coefficient_C_OP_eq3.10": op, "coefficient_Mgamma_OP_eq3.10": 4*op,
        "two_energy_kinetic_C": c_kinetic, "single_moment_C": c_single,
        "ratio_OP_to_BE": op * 4. / be,
        "SN_Q_cut_MeV5": core_cut(SN) * 1e-30,
        "Mg_SN_OP_quoted_GeV": float(3000. * np.sqrt(2.)),
        "Mg_SN_OP_coefficient_same_cgs_GeV": edge(4 * op),
        "Mg_SN_MB_massless_GeV": edge(mb),
        "Mg_SN_BE_massless_GeV": edge(be),
        "quadrature": grid,
    }


def rg_degenerate_plasma():
    """Relativistic T=0 pure-He plasma frequency and self-consistent 0.45 M_sun RG core diagnostics.

    At rho_c = 1e6 g/cm^3, T = 8.6 keV (Gan et al. 2504.11522 App. F), electron
    degeneracy gives omega_p = sqrt(4 pi alpha n_e / E_F) ~ 18.0 keV > 2 T.
    Compares two self-consistent 0.45 M_sun He core profiles at rho_c = 1e6 g/cm^3:
    a uniform sphere (R = 5.98e8 cm) and an n=3/2 Lane-Emden degenerate polytrope
    (R = 1.09e9 cm). Used only as a diagnostic; longitudinal plasmons are omitted.
    """
    from scipy.integrate import solve_ivp

    rho = RG_DIAG["rho_g_cm3"] * cb.G_CM3_TO_EV4
    n_e = rho / (2.0 * cb.M_U)
    p_F = (3.0 * PI**2 * n_e) ** (1.0 / 3.0)
    E_F = float(np.hypot(p_F, cb.M_E))
    wp = float(np.sqrt(4.0 * PI * cb.ALPHA * n_e / E_F))
    T = RG_DIAG["T_eV"]
    x_wp = wp / T
    p_gl, w_gl = nodes(N_P, PMAX)
    e_gl = np.hypot(p_gl, x_wp)
    f_gl = 1.0 / np.expm1(e_gl)
    i0 = float(np.sum(w_gl * p_gl**2 * f_gl))
    i1 = float(np.sum(w_gl * p_gl**2 * e_gl * f_gl))
    n_gamma_ratio = float(i0 / (2.0 * zeta(3.0)))
    mean_E_over_T = float(i1 / i0)
    g_wp_comp_factor = float((n_gamma_ratio * (mean_E_over_T / 2.7) ** 2) ** 0.25)

    # Self-consistent 0.45 M_sun core at rho_c = 1e6 g/cm^3
    M_core_g = 0.45 * 1.98847e33
    rho_c = RG_DIAG["rho_g_cm3"]
    R_unif = float((3.0 * M_core_g / (4.0 * PI * rho_c)) ** (1.0 / 3.0))
    col_unif = float(rho_c * R_unif)

    # Exact n=3/2 Lane-Emden polytrope: theta'' + (2/xi) theta' + theta^(3/2) = 0
    xi0 = 1.0e-6
    def le_rhs(xi, y):
        th, dth = y
        return [dth, -2.0 * dth / xi - (th**1.5 if th > 0.0 else 0.0)]
    def zero_ev(xi, y):
        return y[0]
    zero_ev.terminal = True
    zero_ev.direction = -1
    sol = solve_ivp(le_rhs, [xi0, 10.0], [1.0 - xi0**2 / 6.0, -xi0 / 3.0],
                    events=zero_ev, rtol=1.e-11, atol=1.e-13, max_step=2.e-3)
    xi1 = float(sol.t_events[0][0])
    omega_le = float(-xi1**2 * sol.y_events[0][0][1])
    alpha_le = float((M_core_g / (4.0 * PI * rho_c * omega_le)) ** (1.0 / 3.0))
    R_poly = float(alpha_le * xi1)
    xis = np.r_[0.0, sol.t]
    ths = np.maximum(np.r_[1.0, sol.y[0]], 0.0)
    col_poly = float(rho_c * alpha_le * np.trapezoid(ths**1.5, xis))

    opacity_diag = {}
    for key, R_cm, col_g in [
        ("uniform_0p45Msun", R_unif, col_unif),
        ("polytrope_n3_2_0p45Msun", R_poly, col_poly),
    ]:
        L = R_cm / cb.HBARC_CM
        col_ev3 = col_g * cb.G_CM3_TO_EV4 / cb.HBARC_CM
        beta_N = float(np.sqrt(4.0 * PI * M_PL**4 / (M_N * col_ev3)))
        g_massless = float((gamma_tau_M4(T, 2.7 * T) * L) ** 0.25 * 1.e-9)
        opacity_diag[key] = {
            "M_core_Msun": 0.45,
            "R_cm": R_cm,
            "column_g_cm2": col_g,
            "beta_m_tauN1": beta_N,
            "G_massless_GeV": g_massless,
        }
    return {
        "rho_g_cm3": rho_c,
        "T_keV": T * 1.e-3,
        "p_F_keV": float(p_F * 1.e-3),
        "E_F_keV": float(E_F * 1.e-3),
        "wp_keV": float(wp * 1.e-3),
        "wp_over_T": float(x_wp),
        "n_gamma_wp_over_massless": n_gamma_ratio,
        "mean_E_gamma_over_T": mean_E_over_T,
        "G_wp_energy_compensated_factor": g_wp_comp_factor,
        "opacity_diagnostic": opacity_diag,
    }


def prior_pair_comparisons(grid):
    """Compare prior gamma gamma -> phi phi cooling bounds in our M_gamma convention.

    Precedents:
    - Olive & Pospelov (0709.3825, Eqs. 2.2-2.3, 3.9-3.12): M_gamma = sqrt(2) C.
    - Cox, Dolan & Hiskens (2412.17308, Sec. IV.B): M_gamma = sqrt(2 pi / alpha) Lambda_s.
    - Gan et al. (2504.11522, Eq. 3 & App. F Eq. F4 / HTML Eq. 197):
      M_gamma = sqrt(2) Lambda_gamma.
    """
    s2 = float(np.sqrt(2.0))
    cox_fac = float(np.sqrt(2.0 * PI / cb.ALPHA))
    op_coeff = 4.0 * PI * zeta(3.0) / 63.0
    sn_op_recomp = float(1.e-9 * (op_coeff * SN["T_eV"]**9 / core_cut(SN))**0.25)

    rg_info = rg_degenerate_plasma()
    rg_env = dict(RG_DIAG, wp_eV=rg_info["wp_keV"] * 1.e3)

    def one_zone_breakdown(env):
        zero_env = dict(env, wp_eV=0.0)
        mb = core_upper(zero_env, 0.0, use_bose=False)
        be = core_upper(zero_env, 0.0, use_bose=True)
        cm = core_upper(env, 0.0, use_bose=True, prescription="cm")
        fl = core_upper(env, 0.0, use_bose=True, prescription="fluid")
        return {
            "MB_massless_GeV": mb,
            "BE_massless_GeV": be,
            "BE_wp_cm_GeV": cm,
            "BE_wp_fluid_GeV": fl,
            "shift_wp_vs_BE_pct": float(100.0 * (cm / be - 1.0)),
            "shift_cm_vs_MB_pct": float(100.0 * (cm / mb - 1.0)),
            "shift_fluid_vs_cm_pct": float(100.0 * (fl / cm - 1.0)),
        }

    prof_raw = solar_profile(grid, None)
    prof_zero = dict(prof_raw, wp=np.zeros_like(prof_raw["wp"]))
    sun_mb = float(1.e-9 * (solar_L4(prof_zero, None, None, use_bose=False) / (0.03 * cb.L_SUN_EV2))**0.25)
    sun_be = float(1.e-9 * (solar_L4(prof_zero, None, None, use_bose=True) / (0.03 * cb.L_SUN_EV2))**0.25)
    sun_cm = float(1.e-9 * (solar_L4(prof_raw, None, None, use_bose=True, prescription="cm") / (0.03 * cb.L_SUN_EV2))**0.25)
    sun_fl = float(1.e-9 * (solar_L4(prof_raw, None, None, use_bose=True, prescription="fluid") / (0.03 * cb.L_SUN_EV2))**0.25)
    sun_bd = {
        "MB_massless_GeV": sun_mb,
        "BE_massless_GeV": sun_be,
        "BE_wp_cm_GeV": sun_cm,
        "BE_wp_fluid_GeV": sun_fl,
        "shift_wp_vs_BE_pct": float(100.0 * (sun_cm / sun_be - 1.0)),
        "shift_cm_vs_MB_pct": float(100.0 * (sun_cm / sun_mb - 1.0)),
        "shift_fluid_vs_cm_pct": float(100.0 * (sun_fl / sun_cm - 1.0)),
    }

    return {
        "conventions": {
            "M_gamma_over_C_OP": s2,
            "M_gamma_over_Lambda_gamma_Gan": s2,
            "M_gamma_over_Lambda_s_Cox": cox_fac,
            "BE_over_MB_Mg_factor": float((zeta(4.0) * zeta(5.0)) ** 0.25),
        },
        "published_in_Mgamma_GeV": {
            "OP_SN_quoted": float(3000.0 * s2),
            "OP_SN_eq3.10_recomputed": sn_op_recomp,
            "Cox_SN": float(86.1 * cox_fac),
            "Cox_HB": float(12.1 * cox_fac),
            "Gan_SN": float(1800.0 * s2),
            "Gan_HB": float(250.0 * s2),
            "Gan_RG": float(80.0 * s2),
        },
        "RG_degenerate_diagnostic": rg_info,
        "breakdown": {
            "sn": one_zone_breakdown(SN),
            "hb": one_zone_breakdown(HB),
            "rg_diagnostic": one_zone_breakdown(rg_env),
            "sun": sun_bd,
        },
    }


def convergence(grid, mu=1e-3, bm=1e15):
    """Vary radial and momentum quadrature separately. Fixed background."""
    tests = []
    for nr, np_, nc in [(41, N_P, N_C), (81, N_P, N_C), (N_SUN, N_P, N_C),
                        (321, N_P, N_C), (641, N_P, N_C), (None, N_P, N_C),
                        (N_SUN, 96, 20)]:
        p = solar_profile(grid, nr)
        kw = dict(n_gl=np_, n_cos=nc)
        tests.append(dict(N_r=len(p["r"]), N_p=np_, N_cos=nc, Mg_sun_GeV=solar_upper(p, mu, bm, **kw),
                          Mg_hb_GeV=core_upper(HB, float(np.sqrt(sym_profile(
                              HB["rho_g_cm3"] * cb.G_CM3_TO_EV4, mu, bm)[1])), **kw)))
    return tests
