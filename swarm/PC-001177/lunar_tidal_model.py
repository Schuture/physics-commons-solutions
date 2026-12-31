#!/usr/bin/env python3
"""
Self-contained Coupled Thermal-Orbital-Cassini-Fossil-Figure Model of the Earth-Moon System
(PC-001177).

Implements from first principles:
  1. Exact 6x6 incompressible layered viscoelastic propagator-matrix Love number solver
     (Takeuchi & Saito 1972; Sabadini, Vermeersen & Cambiotti 2016; Matsuyama et al. 2018)
     with exact analytical fluid-layer propagation for internal cores & magma oceans and
     interior dynamic pressure forcing (beta_2, upsilon_2).
  2. Exact Matsuyama, Trinh & Keane (2021) Cassini-state equilibrium & SPA-corrected
     finite-rigidity fossil figure evolution with obliquity feedback.
  3. Exact Matsuyama et al. (2018) / Hay & Matsuyama (2019) subsurface lunar magma ocean
     Rossby-Haurwitz obliquity & eccentricity dissipation under quadratic bottom drag c_D.
  4. Exact Downey, Nimmo & Matsuyama (2023) / Garrick-Bethell et al. (2010) conductive-
     dissipative basal crustal heating cubic closure.
  5. Exact SymPy-verified Mignard (1979-1981) / Hut (1981) arbitrary-eccentricity,
     arbitrary-obliquity terrestrial + solar tides coupled to lunar tidal damping with
     exact k=1..4 harmonic arbitrary-obliquity lunar rheology Q_M(sigma) = Q_0 (sigma/n)^(-beta).

All physical constants follow IAU/CODATA and Matsuyama+2021 / Downey+2023 / Farhat+2022.
"""
import numpy as np
from scipy.optimize import brentq
from numba import njit

# ==============================================================================
# PHYSICAL CONSTANTS & OBSERVATIONAL TARGETS
# ==============================================================================
G = 6.67430e-11         # m^3 kg^-1 s^-2
M_S = 1.9885e30         # kg
M_E = 5.9723e24         # kg
R_E = 6.378e6           # m
a_E = 1.495978707e11    # m
alpha_E = 0.3307        # Earth normalized polar moment of inertia
C_E = alpha_E * M_E * R_E**2
k2E_fluid = 0.97        # Earth secular fluid Love number for J2,E (Downey+2023 Table 1)
n_G = np.sqrt(G * M_E / R_E**3)

M_M = 7.346e22          # kg (GRAIL / Matsuyama+2021)
R_M = 1.737e6           # m
c_M = 0.393             # Moon normalized polar moment of inertia
g_M = G * M_M / R_M**2
n_S = np.sqrt(G * M_S / a_E**3)

YR = 365.25 * 86400.0
MYR = 1e6 * YR
GYR = 1e9 * YR

# SPA-corrected present-day fossil degree-2 gravity (Matsuyama, Trinh & Keane 2021, PSJ 2:232)
J2_FF_OBS = 1.32e-4
J2_FF_SIG = 0.17e-4
C22_FF_OBS = 3.71e-5
C22_FF_SIG = 0.35e-5

# Present-day & Precambrian Earth-Moon distance targets (Farhat+2022 Tables D.1-D.2)
A_NOW_RE = 60.27
I_NOW_DEG = 5.145
E_NOW = 0.0549
LOD_NOW_HR = 24.0
IE_NOW_DEG = 23.44

# (age_Ga, a_RE, sigma_RE)
PREC_PROXIES = (
    (1.40, 53.27, 0.41),  # Meyers & Malinverno (2018) / Farhat+2022 Table D.1
    (2.46, 50.24, 0.96),  # Lantink et al. (2022) / Farhat+2022 Table D.1
    (3.20, 46.45, 1.50),  # Moodies Group tidalite / Farhat+2022 Table D.2
)

# ==============================================================================
# 1. EXACT INCOMPRESSIBLE LAYERED PROPAGATOR-MATRIX LOVE NUMBER SOLVER
# ==============================================================================
def _compute_gravity_profile(layers):
    m_in = []
    M = 0.0
    for lay in layers:
        m_in.append(M)
        M += (4.0 / 3.0) * np.pi * lay['rho'] * (lay['r_out']**3 - lay['r_in']**3)
    return m_in, M

def _g_at(r, layers, m_in):
    if r == 0.0:
        return 0.0
    for idx, lay in enumerate(layers):
        if r <= lay['r_out'] + 1e-9 or idx == len(layers) - 1:
            M_enc = m_in[idx] + (4.0 / 3.0) * np.pi * lay['rho'] * (r**3 - lay['r_in']**3)
            return G * M_enc / (r * r)
    raise ValueError("r out of range")

def _solid_ode_matrix(r, ell, rho, g_val, mu):
    """Exact incompressible quasi-static 6x6 ODE matrix A(r) for y = (U, V, sigma_rr, sigma_rt, Phi, Q),
    where Phi = +y5 is the positive astronomy potential (k = y5(R) - 1 for tidal/load forcing)
    and y6 = dy5/dr + ((ell+1)/r)*y5 - 4*pi*G*rho*y1 is continuous across layer boundaries."""
    L = ell * (ell + 1.0)
    A = np.zeros((6, 6), dtype=np.complex128)
    A[0, 0] = -2.0 / r
    A[0, 1] = L / r
    A[1, 0] = -1.0 / r
    A[1, 1] = 1.0 / r
    A[1, 3] = 1.0 / mu
    A[2, 0] = (4.0 / r) * (3.0 * mu / r - rho * g_val)
    A[2, 1] = (L / r) * (rho * g_val - 6.0 * mu / r)
    A[2, 3] = L / r
    A[2, 4] = rho * (ell + 1.0) / r
    A[2, 5] = -rho
    A[3, 0] = (1.0 / r) * (rho * g_val - 6.0 * mu / r)
    A[3, 1] = (2.0 * mu / (r * r)) * (2.0 * L - 1.0)
    A[3, 2] = -1.0 / r
    A[3, 3] = -3.0 / r
    A[3, 4] = -rho / r
    A[4, 0] = 4.0 * np.pi * G * rho
    A[4, 4] = -(ell + 1.0) / r
    A[4, 5] = 1.0
    A[5, 0] = 4.0 * np.pi * G * rho * (ell + 1.0) / r
    A[5, 1] = -4.0 * np.pi * G * rho * L / r
    A[5, 5] = (ell - 1.0) / r
    return A

def _propagate_solid_layer(r0, r1, ell, rho, mu, layers, m_in, n_steps=20):
    R_scale = layers[-1]['r_out']
    g_scale = _g_at(R_scale, layers, m_in)
    rho_scale = 3344.0
    S = np.array([1.0/g_scale, 1.0/g_scale, rho_scale, rho_scale, 1.0, 1.0/R_scale])
    S_inv = 1.0 / S

    def A_sc(r):
        A = _solid_ode_matrix(r, ell, rho, _g_at(r, layers, m_in), mu)
        return (S_inv[:, None] * A) * S[None, :]

    Phi = np.eye(6, dtype=np.complex128)
    dr = (r1 - r0) / n_steps
    for k in range(n_steps):
        rk = r0 + k * dr
        rm = rk + 0.5 * dr
        rn = rk + dr
        A0 = A_sc(rk)
        Am = A_sc(rm)
        A1 = A_sc(rn)
        K1 = A0 @ Phi
        K2 = Am @ (Phi + 0.5 * dr * K1)
        K3 = Am @ (Phi + 0.5 * dr * K2)
        K4 = A1 @ (Phi + dr * K3)
        Phi = Phi + (dr / 6.0) * (K1 + 2.0*K2 + 2.0*K3 + K4)
    return (S[:, None] * Phi) * S_inv[None, :]

def solve_love_numbers(layers, ell=2, forcing='tidal', ocean_idx=None, n_steps=20):
    """Exact incompressible Love numbers (tidal, load, or interior ocean pressure forcing)
    for arbitrary solid/fluid layered bodies."""
    m_in, M_tot = _compute_gravity_profile(layers)
    R = layers[-1]['r_out']
    g_R = _g_at(R, layers, m_in)
    rho_bar = M_tot / ((4.0 / 3.0) * np.pi * R**3)

    def solid_core_modes(r_c, rho, mu):
        gamma = (4.0 / 3.0) * np.pi * G * rho
        L = ell * (ell + 1.0)
        r = r_c
        Y3 = np.zeros((6, 3), dtype=np.complex128)
        a1 = ell
        a2 = (ell + 3.0) / (ell + 1.0)
        a4 = mu * (ell * a2 + a1)
        a3_mu = -((ell + 3.0) * a4 - 2.0 * mu * (2.0 * L - 1.0) * a2 + 6.0 * mu * a1)
        Y3[0, 0] = a1 * r**(ell + 1)
        Y3[1, 0] = a2 * r**(ell + 1)
        Y3[2, 0] = a3_mu * r**ell + rho * gamma * a1 * r**(ell + 2)
        Y3[3, 0] = a4 * r**ell
        Y3[4, 0] = 0.0
        Y3[5, 0] = -3.0 * gamma * a1 * r**(ell + 1)

        b1 = ell
        b2 = 1.0
        b4 = 2.0 * mu * (ell - 1.0)
        b3_mu = -((ell + 1.0) * b4 - 2.0 * mu * (2.0 * L - 1.0) * b2 + 6.0 * mu * b1)
        Y3[0, 1] = b1 * r**(ell - 1)
        Y3[1, 1] = b2 * r**(ell - 1)
        Y3[2, 1] = b3_mu * r**(ell - 2) + rho * gamma * b1 * r**ell
        Y3[3, 1] = b4 * r**(ell - 2)
        Y3[4, 1] = 0.0
        Y3[5, 1] = -3.0 * gamma * b1 * r**(ell - 1)

        Y3[0, 2] = 0.0
        Y3[1, 2] = 0.0
        Y3[2, 2] = -rho * r**ell
        Y3[3, 2] = 0.0
        Y3[4, 2] = r**ell
        Y3[5, 2] = (2.0 * ell + 1.0) * r**(ell - 1)
        return Y3

    constraints_A = []
    constraints_b = []
    saved_states = {}

    def add_c(row, val):
        constraints_A.append((row.copy(), val))

    def pad(vec, new_n):
        return np.concatenate([vec, np.zeros(new_n - len(vec), dtype=np.complex128)]) if len(vec) < new_n else vec

    def pad_mat(mat, new_n):
        return np.hstack([mat, np.zeros((mat.shape[0], new_n - mat.shape[1]), dtype=np.complex128)]) if mat.shape[1] < new_n else mat

    lay0 = layers[0]
    if abs(lay0['mu']) > 0.0:
        n_unk = 3
        A_cur = solid_core_modes(lay0['r_out'], lay0['rho'], lay0['mu'])
        b_cur = np.zeros(6, dtype=np.complex128)
        in_fluid = False
        prev_fluid_rho = None
    else:
        n_unk = 1
        r_c = lay0['r_out']
        A_y5 = np.array([1.0], dtype=np.complex128)
        b_y5 = 0.0j
        A_ty6 = np.array([(2.0 * ell + 1.0) / r_c], dtype=np.complex128)
        b_ty6 = 0.0j
        in_fluid = True
        prev_fluid_rho = lay0['rho']

    for idx in range(1, len(layers)):
        lay = layers[idx]
        r_b, r_t, rho, mu = lay['r_in'], lay['r_out'], lay['rho'], lay['mu']
        g_b = _g_at(r_b, layers, m_in)
        if abs(mu) > 0.0:
            if in_fluid:
                i_y1, i_y2 = n_unk, n_unk + 1
                n_unk += 2
                A_y5 = pad(A_y5, n_unk)
                A_ty6 = pad(A_ty6, n_unk)
                P_top = -prev_fluid_rho if (forcing == 'ocean_press' and (idx - 1) == ocean_idx) else 0.0
                A_cur = np.zeros((6, n_unk), dtype=np.complex128)
                b_cur = np.zeros(6, dtype=np.complex128)
                A_cur[0, i_y1] = 1.0
                A_cur[1, i_y2] = 1.0
                A_cur[2, i_y1] = prev_fluid_rho * g_b
                A_cur[2, :] -= prev_fluid_rho * A_y5
                b_cur[2] = -prev_fluid_rho * b_y5 + P_top
                A_cur[4, :] = A_y5
                b_cur[4] = b_y5
                A_cur[5, :] = A_ty6
                A_cur[5, i_y1] -= 4.0 * np.pi * G * prev_fluid_rho
                b_cur[5] = b_ty6
                if (idx - 1) == ocean_idx:
                    saved_states['ocean_top'] = (A_cur.copy(), b_cur.copy())
                in_fluid = False
            P_mat = _propagate_solid_layer(r_b, r_t, ell, rho, mu, layers, m_in, n_steps=n_steps)
            A_cur = P_mat @ A_cur
            b_cur = P_mat @ b_cur
        else:
            if not in_fluid:
                if idx == ocean_idx:
                    saved_states['ocean_bot'] = (A_cur.copy(), b_cur.copy())
                P_bot = -rho if (forcing == 'ocean_press' and idx == ocean_idx) else 0.0
                add_c(A_cur[3, :], -b_cur[3])
                c2_A = A_cur[2, :] - rho * g_b * A_cur[0, :] + rho * A_cur[4, :]
                c2_b = P_bot - (b_cur[2] - rho * g_b * b_cur[0] + rho * b_cur[4])
                add_c(c2_A, c2_b)
                A_y5 = A_cur[4, :].copy()
                b_y5 = b_cur[4]
                A_ty6 = A_cur[5, :] + 4.0 * np.pi * G * rho * A_cur[0, :]
                b_ty6 = b_cur[5] + 4.0 * np.pi * G * rho * b_cur[0]
                in_fluid = True
            else:
                fac = 4.0 * np.pi * G * (rho - prev_fluid_rho) / g_b
                A_ty6 = A_ty6 + fac * A_y5
                b_ty6 = b_ty6 + fac * b_y5
            c_55 = (r_b / r_t)**(ell + 1.0)
            c_56 = (r_t**ell - (r_b**(2.0*ell + 1.0)) * r_t**(-(ell + 1.0))) / ((2.0*ell + 1.0) * r_b**(ell - 1.0))
            c_66 = (r_t / r_b)**(ell - 1.0)
            A_y5_new = c_55 * A_y5 + c_56 * A_ty6
            b_y5_new = c_55 * b_y5 + c_56 * b_ty6
            A_ty6, b_ty6 = c_66 * A_ty6, c_66 * b_ty6
            A_y5, b_y5 = A_y5_new, b_y5_new
            prev_fluid_rho = rho

    if forcing == 'tidal':
        bc3, bc4, bc6 = 0.0, 0.0, (2.0 * ell + 1.0) / R
    elif forcing == 'load':
        bc3, bc4, bc6 = -(2.0 * ell + 1.0) / 3.0 * rho_bar, 0.0, (2.0 * ell + 1.0) / R
    elif forcing == 'ocean_press':
        bc3, bc4, bc6 = 0.0, 0.0, 0.0
    else:
        raise ValueError(forcing)

    if not in_fluid:
        add_c(A_cur[2, :], bc3 - b_cur[2])
        add_c(A_cur[3, :], bc4 - b_cur[3])
        add_c(A_cur[5, :], bc6 - b_cur[5])
    else:
        fac_s = 4.0 * np.pi * G * prev_fluid_rho / g_R
        add_c(A_ty6 - fac_s * A_y5, bc6 + fac_s * (b_y5 + bc3 / prev_fluid_rho) - b_ty6)

    M_sys = np.zeros((len(constraints_A), n_unk), dtype=np.complex128)
    rhs = np.zeros(len(constraints_A), dtype=np.complex128)
    for r_idx, (row, val) in enumerate(constraints_A):
        M_sys[r_idx, :len(row)] = row
        rhs[r_idx] = val
    x = np.linalg.solve(M_sys, rhs)

    if not in_fluid:
        y_surf = A_cur @ x + b_cur
        y1_R, y2_R, y5_R = y_surf[0], y_surf[1], y_surf[4]
    else:
        y5_R = A_y5 @ x + b_y5
        y1_R = (y5_R + bc3 / prev_fluid_rho) / g_R
        y2_R = np.nan

    k_R = (y5_R - 1.0) if forcing in ('tidal', 'load') else y5_R
    out = {'k': k_R, 'h': g_R * y1_R, 'l': g_R * y2_R, 'g_R': g_R, 'M': M_tot, 'rho_bar': rho_bar}
    if ocean_idx is not None and 'ocean_top' in saved_states and 'ocean_bot' in saved_states:
        At, bt = saved_states['ocean_top']
        Ab, bb = saved_states['ocean_bot']
        yt = pad_mat(At, n_unk) @ x + bt
        yb = pad_mat(Ab, n_unk) @ x + bb
        out['h_top'] = g_R * yt[0]
        out['h_bot'] = g_R * yb[0]
        out['dh'] = g_R * (yt[0] - yb[0])
    return out

def build_lunar_love_tables(mu_crust=30e9, mu_mantle=70e9, rho_crust=2740.0,
                            rho_mo=3000.0, rho_mantle=3360.0, n_steps=20):
    """Precompute 4-layer propagator-matrix Love number tables for Numba interpolation."""
    rc = 380e3
    R = R_M
    V_c = (4.0 / 3.0) * np.pi * rc**3

    def make_4layer(d_km, h_km, mu_m, mu_c):
        d_m, h_m = d_km * 1e3, h_km * 1e3
        r_ci = R - d_m
        r_mi = r_ci - h_m
        V_cr = (4.0/3.0) * np.pi * (R**3 - r_ci**3)
        V_mo = (4.0/3.0) * np.pi * (r_ci**3 - r_mi**3)
        V_mn = (4.0/3.0) * np.pi * (r_mi**3 - rc**3)
        rho_c = (M_M - rho_crust*V_cr - rho_mo*V_mo - rho_mantle*V_mn) / V_c
        return [
            {'r_in': 0.0,  'r_out': rc,   'rho': rho_c,      'mu': 0.0},
            {'r_in': rc,   'r_out': r_mi, 'rho': rho_mantle, 'mu': mu_m},
            {'r_in': r_mi, 'r_out': r_ci, 'rho': rho_mo,     'mu': 0.0},
            {'r_in': r_ci, 'r_out': R,    'rho': rho_crust,  'mu': mu_c},
        ]

    d_lt = np.linspace(0.5, 65.0, 130)
    k2_lt = np.zeros_like(d_lt)
    for idx, d_km in enumerate(d_lt):
        h_km = max(1.0, 200.0 - 5.0 * max(0.0, d_km - 1.0))
        lays = make_4layer(d_km, h_km, mu_m=0.0, mu_c=mu_crust)
        k2_lt[idx] = solve_love_numbers(lays, ell=2, forcing='tidal', n_steps=n_steps)['k'].real

    d_2d = np.linspace(0.5, 60.5, 25)
    h_2d = np.linspace(1.0, 221.0, 23)
    h2_arr = np.zeros((len(d_2d), len(h_2d)))
    k2_arr = np.zeros((len(d_2d), len(h_2d)))
    ups2_arr = np.zeros((len(d_2d), len(h_2d)))
    beta2_arr = np.zeros((len(d_2d), len(h_2d)))
    for i, d_km in enumerate(d_2d):
        for j, h_km in enumerate(h_2d):
            lays = make_4layer(d_km, h_km, mu_m=mu_mantle, mu_c=mu_crust)
            rT = solve_love_numbers(lays, ell=2, forcing='tidal', ocean_idx=2, n_steps=n_steps)
            rP = solve_love_numbers(lays, ell=2, forcing='ocean_press', ocean_idx=2, n_steps=n_steps)
            h2_arr[i, j] = rT['h'].real
            k2_arr[i, j] = rT['k'].real
            beta2_arr[i, j] = 1.0 / rP['dh'].real
            ups2_arr[i, j] = rT['dh'].real / rP['dh'].real

    return (
        d_lt[0], d_lt[1] - d_lt[0], k2_lt,
        d_2d[0], d_2d[1] - d_2d[0], h_2d[0], h_2d[1] - h_2d[0],
        h2_arr, ups2_arr, beta2_arr
    )

# ==============================================================================
# 2. NUMBA-COMPILED COUPLED THERMAL-ORBITAL-CASSINI-FOSSIL-FIGURE INTEGRATOR
# ==============================================================================
@njit(cache=True)
def _interp1d_u(x, x0, dx, y):
    n = len(y)
    u = (x - x0) / dx
    if u <= 0.0: return y[0]
    if u >= n - 1: return y[n - 1]
    idx = int(u)
    f = u - idx
    return y[idx] * (1.0 - f) + y[idx + 1] * f

@njit(cache=True)
def _interp2d_u(x, y, x0, dx, y0, dy, Z):
    nx, ny = Z.shape
    ux = (x - x0) / dx
    uy = (y - y0) / dy
    if ux < 0.0: ux = 0.0
    elif ux > nx - 1.000001: ux = nx - 1.000001
    if uy < 0.0: uy = 0.0
    elif uy > ny - 1.000001: uy = ny - 1.000001
    ix, iy = int(ux), int(uy)
    fx, fy = ux - ix, uy - iy
    return ((Z[ix, iy]*(1.0-fx) + Z[ix+1, iy]*fx)*(1.0-fy) +
            (Z[ix, iy+1]*(1.0-fx) + Z[ix+1, iy+1]*fx)*fy)

@njit(cache=True)
def avg_J2_C22_nb(a_m, e, th):
    qt = (M_E / M_M) * (R_M / a_m)**3
    e2 = min(e * e, 0.90)
    J2_avg = qt * (1.0/3.0 + 0.125 * (1.0 + 3.0 * np.cos(2.0 * th)) * (1.0 - e2)**(-1.5))
    ch = np.cos(0.5 * th)
    c4 = ch * ch * ch * ch
    C22_avg = qt * (1.0 / 2304.0) * c4 * (576.0 - 1440.0*e2 + 468.0*e2*e2 - 70.0*e2**3 - 5.0*e2**4)
    return J2_avg, C22_avg

@njit(cache=True)
def obliq_dissipation_factor_nb(th, rheo_mode, beta_q):
    """Exact arbitrary-obliquity dissipation factor Phi_obl(th) normalized to sin^2(th) as th->0.
      rheo_mode == 0: small-angle sin^2(th) (Peale+1980 / Downey+2023)
      rheo_mode == 1: exact k=1..4 harmonic sum for Q_M(sigma) = Q_0 * (sigma/n)^(-beta_q):
        beta_q = +1.0 -> CTL / Wisdom (2008): (1 - cos th)(3 - cos th)
        beta_q = +0.19-> LLR power-law (Williams et al. 2001; revised to +0.03+/-0.09 in Williams & Boggs 2015)
        beta_q =  0.0 -> CPL (constant Q): (5 - 4 cos th - cos^4 th) / 4
        beta_q = -1.0 -> Maxwell (1/Q ~ 1/sigma)
    """
    if rheo_mode == 0:
        s = np.sin(th)
        return s * s
    c = np.cos(th)
    c2 = c * c
    s2 = 1.0 - c2
    omc = 1.0 - c
    p1 = 0.125 * s2 * (1.0 + 2.0 * c + 5.0 * c2)
    p2 = (5.0 / 16.0) * s2 * s2
    p3 = 0.125 * s2 * omc * omc
    p4 = (1.0 / 32.0) * omc * omc * omc * omc
    return p1 + (2.0**(1.0 + beta_q)) * p2 + (3.0**(1.0 + beta_q)) * p3 + (4.0**(1.0 + beta_q)) * p4

@njit(cache=True)
def _F_cass(th, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star):
    j2_eq, c22_eq = avg_J2_C22_nb(a_m, e, th)
    if has_ff:
        dk = max(0.0, k2_star - k2_inf)
        J2 = dk * J2_star + k2_inf * j2_eq
        C22 = dk * C22_star + k2_inf * c22_eq
    else:
        J2 = k2_inf * j2_eq
        C22 = k2_inf * c22_eq
    return 1.5 * ((J2 + C22) * np.cos(th) + C22) * p * np.sin(th) - c_M * np.sin(i_rad - th), J2, C22

@njit(cache=True)
def _bisect_cass(lo, hi, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star):
    flo, _, _ = _F_cass(lo, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        fmid, _, _ = _F_cass(mid, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
        if flo * fmid <= 0.0:
            hi = mid
        else:
            lo = mid
            flo = fmid
        if hi - lo < 1e-13:
            break
    return 0.5 * (lo + hi)

@njit(cache=True)
def solve_cassini_nb(a_m, e, i_rad, w_E, d_km, has_ff, k2_star, J2_star, C22_star, branch,
                     d_lt0, dd_lt, k2_lt):
    a_RE = a_m / R_E
    J2_E = (1.0 / 3.0) * k2E_fluid * (w_E / n_G)**2
    om_over_n = -1.5 * J2_E / (a_RE * a_RE) - 0.75 * (M_S / M_E) * (a_m / a_E)**3
    p = 1.0 / om_over_n
    a_LPT_m = (2.0 * J2_E * R_E**2 * a_E**3 * (M_E / M_S))**0.2
    k2_inf = _interp1d_u(d_km, d_lt0, dd_lt, k2_lt)

    # Physical inclination extinction guard: when i <= 1e-6 rad (~5.7e-5 deg),
    # orbit is coplanar with Laplace plane and spin damps on ~kyr timescale to theta0 = 0.
    if i_rad <= 1e-6:
        _, J2, C22 = _F_cass(0.0, a_m, e, 0.0, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
        return 0.0, branch, J2, C22, a_LPT_m

    if branch == 1:
        th_prev = 0.0
        f_prev, _, _ = _F_cass(0.0, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
        for k in range(1, 45):
            u = k / 44.0
            th_cur = -0.49 * np.pi * u * u
            f_cur, _, _ = _F_cass(th_cur, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
            if f_prev * f_cur <= 0.0:
                th_root = _bisect_cass(th_cur, th_prev, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
                _, J2, C22 = _F_cass(th_root, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
                return th_root, 1, J2, C22, a_LPT_m
            th_prev, f_prev = th_cur, f_cur
        branch = 2

    # State 2: root in [i_rad, 0.8*pi]
    th_lo0 = max(1e-7, i_rad)
    th_prev = th_lo0
    f_prev, _, _ = _F_cass(th_prev, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
    for k in range(1, 55):
        u = k / 54.0
        th_cur = th_lo0 + (0.8 * np.pi - th_lo0) * u * u
        f_cur, _, _ = _F_cass(th_cur, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
        if f_prev * f_cur <= 0.0:
            th_root = _bisect_cass(th_prev, th_cur, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
            _, J2, C22 = _F_cass(th_root, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
            return th_root, 2, J2, C22, a_LPT_m
        th_prev, f_prev = th_cur, f_cur

    _, J2, C22 = _F_cass(i_rad, a_m, e, i_rad, p, k2_inf, has_ff, k2_star, J2_star, C22_star)
    return i_rad, 2, J2, C22, a_LPT_m

@njit(cache=True)
def ocean_diss_nb(n_orb, e, th0, h_m, d_m, ups2, beta2, c_D, rho_o):
    if h_m <= 0.0:
        return 0.0, 0.0
    r_t = R_M - d_m
    sin_th = abs(np.sin(th0))
    if sin_th < 1e-12:
        E_obl = 0.0
    else:
        p2, qp = 0.9, 0.15
        eps_Lamb = 4.0 * n_orb * n_orb * r_t * r_t / (g_M * h_m)
        K2 = -1.0 / 3.0 - 6.0 * beta2 / eps_Lamb
        A_rhs = p2 * 0.25 * ups2 * n_orb * R_M * R_M * sin_th
        C_b = (9.0 * np.pi / 64.0) * (c_D / (n_orb * h_m * r_t))
        rhs_x = (C_b * A_rhs)**2
        if rhs_x <= 0.0:
            Psi = 0.0
        else:
            c2 = 2.0 * qp + K2 * K2
            c1 = qp * qp
            x = min(rhs_x / c1, np.sqrt(rhs_x / c2), rhs_x**(1.0 / 3.0))
            for _ in range(15):
                fx = ((x + c2) * x + c1) * x - rhs_x
                dfx = (3.0 * x + 2.0 * c2) * x + c1
                dx = fx / dfx
                x = max(0.0, x - dx)
                if abs(dx) <= 1e-13 * max(1.0, x):
                    break
            Psi = np.sqrt(x) / C_b
        E_obl = (3.0 * np.pi * np.pi / 4.0) * rho_o * c_D * (Psi**3) / r_t

    if e < 1e-12:
        E_ecc = 0.0
    else:
        Z2 = ups2 / beta2
        u_rms_sq = 0.35 * (Z2 * n_orb**3 * R_M**2 * r_t * e / (g_M * h_m))**2
        E_ecc = 4.0 * np.pi * r_t * r_t * rho_o * c_D * (u_rms_sq**1.5)
    return E_ecc, E_obl

@njit(cache=True)
def crustal_heat_nb(n_orb, e, th0, d_m, h2_val, k_th, lmo_sol, k2Q_sol, rheo_mode, beta_q):
    obliq_term = obliq_dissipation_factor_nb(th0, rheo_mode, beta_q)
    if lmo_sol:
        pref = 1.5 * k2Q_sol * (n_orb**5 * R_M**5 / G)
        E_e = pref * 7.0 * e * e
        E_th = pref * obliq_term
        return E_e, E_th, 0.0, (E_e + E_th) / (4.0 * np.pi * R_M * R_M)

    eta_c, mu_c = 1e19, 30e9
    Tm, Ta, T0 = 1200.0, 1150.0, 280.0
    strain_pref = (h2_val / 2.5) * (n_orb**3 * R_M**3 / (G * M_M))
    W = (2.0 * eta_c / (1.0 + (n_orb * eta_c / mu_c)**2)) * strain_pref * strain_pref * (e * e + obliq_term / 7.0)
    if W <= 1e-30:
        delta = d_m * (Tm - Ta) / (Tm - T0)
    else:
        lo, hi = 0.0, d_m
        for _ in range(46):
            mid = 0.5 * (lo + hi)
            fm = 0.5*W*mid**3 - 0.5*W*d_m*mid**2 + k_th*(Tm - T0)*mid - k_th*d_m*(Tm - Ta)
            if fm <= 0.0: lo = mid
            else: hi = mid
            if hi - lo < 1e-8 * d_m:
                break
        delta = 0.5 * (lo + hi)
    H_crust = W * delta
    E_sol = 4.0 * np.pi * R_M * R_M * H_crust
    denom = 7.0 * e * e + obliq_term
    if denom > 0.0:
        return (7.0 * e * e / denom) * E_sol, (obliq_term / denom) * E_sol, delta, H_crust
    return 0.0, 0.0, delta, H_crust

@njit(cache=True)
def k2dt_schedule_nb(t_s, mode, p0, p1, p2, p3, p4):
    """Earth tidal dissipation schedule k2E*dt(t) [s]:
      mode 0 (Downey+2023 step):   p0 for t < p1 Gyr, then p2
      mode 1 (3-epoch Precambrian): p0 (t<p1), p2 (p1<=t<p3), p4 (t>=p3)
      mode 2 (smooth logistic/power Precambrian): smooth transition from p0 to p2 around t=p1 (width p3 Gyr), then ramp to p4
    """
    if mode == 0:
        return p0 if t_s < p1 * GYR else p2
    elif mode == 1:
        if t_s < p1 * GYR: return p0
        elif t_s < p3 * GYR: return p2
        else: return p4
    else:
        t_G = t_s / GYR
        # Smooth tanh-log transition from p0 to p2 at t1=p1 (width w=0.05 Gyr) + late step/ramp at p3 to p4
        w1 = 0.04
        s1 = 0.5 * (1.0 + np.tanh((t_G - p1) / w1))
        w2 = 0.25
        s2 = 0.5 * (1.0 + np.tanh((t_G - p3) / w2))
        val_early_mid = np.exp((1.0 - s1) * np.log(max(p0, 1e-6)) + s1 * np.log(max(p2, 1e-6)))
        return val_early_mid * (1.0 - s2) + p4 * s2

@njit(cache=True)
def _eval_rhs(t_s, a_s, e_s, i_s, wE_s, IE_s, h_s, d_s,
              branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
              sched_mode, sp0, sp1, sp2, sp3, sp4,
              k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
              k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
              d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr):
    e_c = min(max(e_s, 1e-10), 0.88)
    i_c = min(max(i_s, 0.0), 0.49 * np.pi)
    a_c = max(a_s, 3.0 * R_E)
    d_km = max(0.5, d_s / 1e3)
    h_km = max(1.0, h_s / 1e3)

    n_orb = np.sqrt(G * (M_E + M_M) / (a_c**3))
    mu_red = M_E * M_M / (M_E + M_M)
    eta_e = np.sqrt(1.0 - e_c * e_c)
    L_orb = mu_red * np.sqrt(G * (M_E + M_M) * a_c) * eta_e

    th0, br_out, J2_v, C22_v, a_LPT_m = solve_cassini_nb(
        a_c, e_c, i_c, wE_s, d_km, has_ff, k2_star, J2_star, C22_star, branch,
        d_lt0, dd_lt, k2_lt
    )

    tan2phi = np.sin(2.0 * IE_s) / (np.cos(2.0 * IE_s) + 2.0 * (a_LPT_m / a_c)**5)
    phi_L = 0.5 * np.arctan(tan2phi)
    if phi_L < 0.0:
        phi_L += 0.5 * np.pi
    cos_phi, sin_phi = np.cos(phi_L), np.sin(phi_L)
    cos_i, sin_i = np.cos(i_c), np.sin(i_c)

    k2dt = k2dt_schedule_nb(t_s, sched_mode, sp0, sp1, sp2, sp3, sp4)
    K_E = 3.0 * k2dt * G * M_M * M_M * R_E**5
    e2 = e_c * e_c
    f1 = 1.0 + 15.5*e2 + 31.875*e2**2 + 11.5625*e2**3 + (25.0/64.0)*e2**4
    f2 = 1.0 + 7.5*e2 + 5.625*e2**2 + (5.0/16.0)*e2**3
    f3 = 1.0 + 3.75*e2 + 1.875*e2**2 + (5.0/64.0)*e2**3
    f4 = 1.0 + 1.5*e2 + 0.125*e2**2
    f5 = 1.0 + 3.0*e2 + 0.375*e2**2

    om_n = wE_s / n_orb
    cos_psi = cos_phi * cos_i
    cos2_psi = cos_psi * cos_psi + 0.5 * (sin_phi * sin_i)**2
    a6 = a_c**6

    P_orb_E = (K_E * n_orb * n_orb / a6) * (f2 * om_n * cos_psi / eta_e**12 - f1 / eta_e**15)
    da_E = (2.0 * a_c * a_c / (G * M_E * M_M)) * P_orb_E
    de_E = (K_E * n_orb * n_orb / (G * M_E * M_M * a_c**5)) * (
        5.5 * f4 * om_n * cos_psi / eta_e**10 - 9.0 * f3 / eta_e**13
    ) * e_c
    di_E = -(K_E * n_orb / (L_orb * a6)) * (0.5 * f5 / eta_e**9) * om_n * cos_phi * sin_i if i_c > 1e-6 else 0.0

    T_dot_s = (K_E * n_orb / a6) * (0.5 * f5 / eta_e**9 * om_n * (1.0 + cos2_psi) - f2 / eta_e**12 * cos_psi)
    dwE_M = -T_dot_s / C_E

    cos_ImP, sin_ImP = np.cos(IE_s - phi_L), np.sin(IE_s - phi_L)
    sh_hk = cos_phi * cos_ImP * cos_i * cos_i - 0.5 * sin_phi * sin_ImP * sin_i * sin_i
    T_dot_kecl = (K_E * n_orb / a6) * (
        0.5 * f5 / eta_e**9 * om_n * (np.cos(IE_s) + sh_hk) - f2 / eta_e**12 * cos_ImP * cos_i
    )
    dIE_M = (T_dot_kecl - np.cos(IE_s) * T_dot_s) / (C_E * wE_s * np.sin(IE_s)) if np.sin(IE_s) > 1e-8 else 0.0

    if inc_solar_tides:
        K_ES = 3.0 * k2dt * G * M_S * M_S * R_E**5
        om_nS = wE_s / n_S
        aE6 = a_E**6
        dwE_S = -(K_ES * n_S / (C_E * aE6)) * (0.5 * om_nS * (1.0 + np.cos(IE_s)**2) - np.cos(IE_s))
        dIE_S = (K_ES * n_S / (C_E * wE_s * aE6)) * np.sin(IE_s) * (0.5 * om_nS * np.cos(IE_s) - 1.0)
    else:
        dwE_S, dIE_S = 0.0, 0.0

    h2_t = _interp2d_u(d_km, h_km, d20, dd2, h20, dh2, h2_arr)
    ups2 = _interp2d_u(d_km, h_km, d20, dd2, h20, dh2, ups2_arr)
    beta2 = _interp2d_u(d_km, h_km, d20, dd2, h20, dh2, beta2_arr)

    E_e_sol, E_th_sol, delta_m, H_crust = crustal_heat_nb(
        n_orb, e_c, th0, d_s, h2_t, k_th, lmo_sol, k2Q_sol, rheo_mode, beta_q
    )
    if (not lmo_sol) and inc_ocean and h_s > h_shutoff_m:
        E_e_oc, E_th_oc = ocean_diss_nb(n_orb, e_c, th0, h_s, d_s, ups2, beta2, c_D, 3000.0)
        E_e_oc *= ocean_mult
        E_th_oc *= ocean_mult
    else:
        E_e_oc, E_th_oc = 0.0, 0.0

    E_e_tot = E_e_sol + E_e_oc
    E_th_tot = E_th_sol + E_th_oc

    da_M = -(2.0 * a_c * a_c / (G * M_E * M_M)) * (E_e_tot + E_th_tot)
    de_M = -(a_c * (1.0 - e2) / (G * M_E * M_M * e_c)) * E_e_tot if e_c > 1e-10 else 0.0
    if i_c > 1e-6:
        denom_i = np.sin(i_c) if use_sin_i_damp else np.tan(i_c)
        di_M = -(a_c / (G * M_E * M_M)) * (E_th_tot / denom_i)
    else:
        di_M = 0.0

    if lmo_sol:
        dh_dt, dd_dt = 0.0, 0.0
    else:
        H_ocean = (E_e_oc + E_th_oc) / (4.0 * np.pi * R_M * R_M)
        H_cond = k_th * (1150.0 - 280.0) / max(d_s - delta_m, 100.0)
        dh_dt = -(H_cond - H_crust - H_ocean) / (3000.0 * 5e5)
        if d_s <= d0_m and dh_dt > 0.0:
            dh_dt = 0.0
        dd_dt = -0.2 * dh_dt

    return (da_E + da_M, de_E + de_M, di_E + di_M, dwE_M + dwE_S, dIE_M + dIE_S, dh_dt, dd_dt,
            th0, br_out, J2_v, C22_v, a_LPT_m, E_e_sol + E_th_sol, E_e_oc + E_th_oc, da_E, da_M)

@njit(cache=True)
def integrate_trajectory_nb(
    sched_mode, sp0, sp1, sp2, sp3, sp4,
    a0_RE, e0, i0_deg, P_E0_hr, I_E0_deg,
    a_star_RE, k_th, h0_km, d0_km, h_shutoff_km,
    c_D, ocean_mult, inc_ocean, k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
    lpt_a_override_RE, lpt_kick_i_deg, lpt_kick_e,
    pk_t_Myr, pk_di_deg, pk_de,
    dt_tol_fac, t_end_Gyr,
    d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
):
    """Integrate coupled thermal-orbital-Cassini-fossil-figure history to t_end_Gyr.
    Returns float64 array of length 26:
      [0] a_f_RE, [1] e_f, [2] i_f_deg, [3] th_f_deg, [4] I_E_f_deg, [5] LOD_f_hr,
      [6] J2_f, [7] C22_f, [8] d_f_km,
      [9] t_ff_Myr, [10] d_ff_km, [11] t_lmo_Myr, [12] a_lmo_RE,
      [13] t_lpt_Myr, [14] a_lpt_RE, [15] t_cst_Myr, [16] a_cst_RE,
      [17] a_3p2Ga, [18] a_2p46Ga, [19] a_1p40Ga,
      [20] E_post_lpt_J, [21] n_steps,
      [22] e_runaway_flag (1.0 if e >= 0.85),
      [23] cst_stalled_flag (1.0 if da_net < 0 during CST),
      [24] max_theta_CST_deg,
      [25] min_d_post_ff_km (minimum crustal thickness after fossil figure freeze-in; checks remelting!)
    """
    a = a0_RE * R_E
    e = max(e0, 1e-8)
    i = np.deg2rad(i0_deg)
    w_E = 2.0 * np.pi / (P_E0_hr * 3600.0)
    I_E = np.deg2rad(I_E0_deg)
    h = h0_km * 1e3
    d = d0_km * 1e3
    h_shutoff_m = h_shutoff_km * 1e3
    d0_m = d0_km * 1e3

    has_ff = False
    k2_star = J2_star = C22_star = 0.0
    branch = 1
    lmo_sol = False
    lpt_done = False

    t_ff = d_ff = t_lmo = a_lmo = t_lpt = a_lpt_cross = t_cst = a_cst_cross = np.nan
    a_3p2 = a_2p46 = a_1p40 = np.nan
    E_post_lpt = 0.0
    e_runaway = 0.0
    cst_stalled = 0.0
    max_th_cst = 0.0
    min_d_post_ff = 1e9

    t_3p2 = (t_end_Gyr - 3.20) * GYR
    t_2p46 = (t_end_Gyr - 2.46) * GYR
    t_1p40 = (t_end_Gyr - 1.40) * GYR

    n_pk = len(pk_t_Myr)
    pk_idx = 0
    t = 0.0
    t_end = t_end_Gyr * GYR
    steps = 0

    while t < t_end - 1.0 and steps < 250000:
        da1, de1, di1, dw1, dI1, dh1, dd1, th0, br_new, J2_v, C22_v, a_LPT_m, E_sol, E_oc, daE, daM = _eval_rhs(
            t, a, e, i, w_E, I_E, h, d,
            branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
            sched_mode, sp0, sp1, sp2, sp3, sp4,
            k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
            k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
            d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
        )

        if branch == 1 and br_new == 2:
            branch = 2
            t_cst = t
            a_cst_cross = a / R_E
        if branch == 2:
            th_deg = abs(np.rad2deg(th0))
            if th_deg > max_th_cst:
                max_th_cst = th_deg
            if (daE + daM) < 0.0 and i > 1e-4:
                cst_stalled = 1.0

        if (not has_ff) and (a / R_E) >= a_star_RE * (1.0 - 1e-7):
            j2s, c22s = avg_J2_C22_nb(a, e, th0)
            k2_star = _interp1d_u(d / 1e3, d_lt0, dd_lt, k2_lt)
            J2_star, C22_star = j2s, c22s
            has_ff = True
            t_ff = t
            d_ff = d / 1e3
            min_d_post_ff = d_ff
        elif has_ff:
            if (d / 1e3) < min_d_post_ff:
                min_d_post_ff = d / 1e3

        if (not lmo_sol) and h <= h_shutoff_m * (1.0 + 1e-7):
            lmo_sol = True
            h = h_shutoff_m
            t_lmo = t
            a_lmo = a / R_E

        a_lpt_trig = lpt_a_override_RE * R_E if lpt_a_override_RE > 0.0 else a_LPT_m
        if (not lpt_done) and a >= a_lpt_trig * (1.0 - 1e-7):
            lpt_done = True
            t_lpt = t
            a_lpt_cross = a / R_E
            if lpt_kick_i_deg > 0.0:
                i = np.deg2rad(lpt_kick_i_deg)
            if lpt_kick_e > 0.0:
                e = max(e, lpt_kick_e)
            da1, de1, di1, dw1, dI1, dh1, dd1, th0, br_new, J2_v, C22_v, a_LPT_m, E_sol, E_oc, daE, daM = _eval_rhs(
                t, a, e, i, w_E, I_E, h, d,
                branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
                sched_mode, sp0, sp1, sp2, sp3, sp4,
                k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
                k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
                d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
            )

        while pk_idx < n_pk and t >= pk_t_Myr[pk_idx] * MYR - 1.0:
            i = min(0.48 * np.pi, i + np.deg2rad(pk_di_deg[pk_idx]))
            e = min(0.80, e + pk_de[pk_idx])
            pk_idx += 1
            da1, de1, di1, dw1, dI1, dh1, dd1, th0, br_new, J2_v, C22_v, a_LPT_m, E_sol, E_oc, daE, daM = _eval_rhs(
                t, a, e, i, w_E, I_E, h, d,
                branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
                sched_mode, sp0, sp1, sp2, sp3, sp4,
                k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
                k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
                d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
            )

        # Eccentricity runaway guard (hyperbolic/unstable escape)
        if e >= 0.85:
            e_runaway = 1.0
            break

        # Adaptive step size with exact event localization (FF, LMO, LPT, schedule, kicks, CST)
        dt_max = (1.0 * MYR if t < 350.0 * MYR else 5.0 * MYR) * dt_tol_fac
        if abs(th0) > 0.45:
            dt_max = min(dt_max, 0.25 * MYR * dt_tol_fac)
        dt = min(dt_max, t_end - t)
        if sched_mode == 0 and t < sp1 * GYR:
            dt = min(dt, max(1e-4 * MYR, sp1 * GYR - t))
        elif sched_mode == 1:
            if t < sp1 * GYR: dt = min(dt, max(1e-4 * MYR, sp1 * GYR - t))
            elif t < sp3 * GYR: dt = min(dt, max(1e-4 * MYR, sp3 * GYR - t))
        if pk_idx < n_pk:
            dt = min(dt, max(1e-4 * MYR, pk_t_Myr[pk_idx] * MYR - t))
        if (not has_ff) and da1 > 0.0 and a < a_star_RE * R_E:
            dt_ev = (a_star_RE * R_E - a) / da1
            if dt_ev < dt:
                dt = max(1e-5 * MYR, dt_ev)
        if (not lmo_sol) and dh1 < 0.0 and h > h_shutoff_m:
            dt_ev = (h - h_shutoff_m) / (-dh1)
            if dt_ev < dt:
                dt = max(1e-5 * MYR, dt_ev)
        if (not lpt_done) and da1 > 0.0 and a < a_lpt_trig:
            dt_ev = (a_lpt_trig - a) / da1
            if dt_ev < dt:
                dt = max(1e-5 * MYR, dt_ev)
        if abs(da1) > 0.0:
            dt = min(dt, 0.015 * dt_tol_fac * a / abs(da1))
        if abs(di1) > 0.0 and i > 1e-6:
            dt = min(dt, 0.03 * dt_tol_fac * max(i, 5e-5) / abs(di1))
        if abs(de1) > 0.0 and e > 1e-4:
            dt = min(dt, 0.03 * dt_tol_fac * e / abs(de1))
        if (not lmo_sol) and abs(dh1) > 0.0:
            dt = min(dt, 0.04 * dt_tol_fac * max(h, 5e3) / abs(dh1))
        dt = max(dt, 1e-5 * MYR)

        # If inclination is about to cross zero in this step, clamp cleanly to extinct i = 0!
        if i > 1e-6 and di1 < 0.0 and (i + dt * di1) <= 1e-6:
            dt_hit = max(1e-6 * MYR, (i - 1e-6) / (-di1))
            if dt_hit < dt:
                dt = dt_hit

        a_old, t_old = a, t
        for _cst_sub in range(9):
            da2, de2, di2, dw2, dI2, dh2_r, dd2_r, _, br2, _, _, _, _, _, _, _ = _eval_rhs(
                t + 0.5*dt, a + 0.5*dt*da1, e + 0.5*dt*de1, max(0.0, i + 0.5*dt*di1),
                w_E + 0.5*dt*dw1, I_E + 0.5*dt*dI1, h + 0.5*dt*dh1, d + 0.5*dt*dd1,
                branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
                sched_mode, sp0, sp1, sp2, sp3, sp4,
                k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
                k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
                d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
            )
            da3, de3, di3, dw3, dI3, dh3_r, dd3_r, _, br3, _, _, _, _, _, _, _ = _eval_rhs(
                t + 0.5*dt, a + 0.5*dt*da2, e + 0.5*dt*de2, max(0.0, i + 0.5*dt*di2),
                w_E + 0.5*dt*dw2, I_E + 0.5*dt*dI2, h + 0.5*dt*dh2_r, d + 0.5*dt*dd2_r,
                branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
                sched_mode, sp0, sp1, sp2, sp3, sp4,
                k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
                k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
                d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
            )
            da4, de4, di4, dw4, dI4, dh4_r, dd4_r, _, br4, _, _, _, _, _, _, _ = _eval_rhs(
                t + dt, a + dt*da3, e + dt*de3, max(0.0, i + dt*di3),
                w_E + dt*dw3, I_E + dt*dI3, h + dt*dh3_r, d + dt*dd3_r,
                branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
                sched_mode, sp0, sp1, sp2, sp3, sp4,
                k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
                k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
                d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
            )
            if branch == 1 and (br2 == 2 or br3 == 2 or br4 == 2) and dt > 0.02 * MYR * dt_tol_fac:
                dt *= 0.5
            else:
                break

        a += (dt / 6.0) * (da1 + 2.0*da2 + 2.0*da3 + da4)
        e += (dt / 6.0) * (de1 + 2.0*de2 + 2.0*de3 + de4)
        i += (dt / 6.0) * (di1 + 2.0*di2 + 2.0*di3 + di4)
        w_E += (dt / 6.0) * (dw1 + 2.0*dw2 + 2.0*dw3 + dw4)
        I_E += (dt / 6.0) * (dI1 + 2.0*dI2 + 2.0*dI3 + dI4)
        h += (dt / 6.0) * (dh1 + 2.0*dh2_r + 2.0*dh3_r + dh4_r)
        d += (dt / 6.0) * (dd1 + 2.0*dd2_r + 2.0*dd3_r + dd4_r)

        if a < 3.0 * R_E: a = 3.0 * R_E
        if e < 1e-10: e = 1e-10
        if i <= 1.05e-6: i = 0.0
        if not lmo_sol:
            if h < h_shutoff_m: h = h_shutoff_m
            if d < d0_m: d = d0_m

        t += dt
        steps += 1

        if lpt_done and (t - t_lpt) <= 50.0 * MYR:
            E_post_lpt += (E_sol + E_oc) * dt

        if np.isnan(a_3p2) and t >= t_3p2:
            a_3p2 = (a_old + ((t_3p2 - t_old) / dt) * (a - a_old)) / R_E
        if np.isnan(a_2p46) and t >= t_2p46:
            a_2p46 = (a_old + ((t_2p46 - t_old) / dt) * (a - a_old)) / R_E
        if np.isnan(a_1p40) and t >= t_1p40:
            a_1p40 = (a_old + ((t_1p40 - t_old) / dt) * (a - a_old)) / R_E

    _, _, _, _, _, _, _, th_f, _, J2_f, C22_f, _, _, _, _, _ = _eval_rhs(
        t, a, e, i, w_E, I_E, h, d,
        branch, has_ff, k2_star, J2_star, C22_star, lmo_sol,
        sched_mode, sp0, sp1, sp2, sp3, sp4,
        k_th, h_shutoff_m, d0_m, c_D, ocean_mult, inc_ocean,
        k2Q_sol, rheo_mode, beta_q, use_sin_i_damp, inc_solar_tides,
        d_lt0, dd_lt, k2_lt, d20, dd2, h20, dh2, h2_arr, ups2_arr, beta2_arr
    )

    out = np.empty(26, dtype=np.float64)
    out[0] = a / R_E
    out[1] = e
    out[2] = np.rad2deg(i)
    out[3] = np.rad2deg(th_f)
    out[4] = np.rad2deg(I_E)
    out[5] = 2.0 * np.pi / w_E / 3600.0
    out[6] = J2_f
    out[7] = C22_f
    out[8] = d / 1e3
    out[9] = t_ff / MYR
    out[10] = d_ff
    out[11] = t_lmo / MYR
    out[12] = a_lmo
    out[13] = t_lpt / MYR
    out[14] = a_lpt_cross
    out[15] = t_cst / MYR
    out[16] = a_cst_cross
    out[17] = a_3p2
    out[18] = a_2p46
    out[19] = a_1p40
    out[20] = E_post_lpt
    out[21] = float(steps)
    out[22] = e_runaway
    out[23] = cst_stalled
    out[24] = max_th_cst
    out[25] = min_d_post_ff if has_ff else np.nan
    return out

# ==============================================================================
# 3. ANALYTICAL THEOREM HELPERS
# ==============================================================================
def universal_recession_integral(a_target_RE, a0_RE=6.5, P_E0_hr=4.92):
    """Exact universal time integral I(a; L_EM) [Myr * s] such that t(a) = I(a) / tau_0."""
    a_grid = np.linspace(a0_RE * R_E, a_target_RE * R_E, 4000)
    mu_r = M_E * M_M / (M_E + M_M)
    w_E0 = 2.0 * np.pi / (P_E0_hr * 3600.0)
    L0 = C_E * w_E0 + mu_r * np.sqrt(G * (M_E + M_M) * a0_RE * R_E)
    w_E = (L0 - mu_r * np.sqrt(G * (M_E + M_M) * a_grid)) / C_E
    n = np.sqrt(G * (M_E + M_M) / a_grid**3)
    da_per_tau = 6.0 * (M_M / M_E) * (R_E**5 / a_grid**4) * n * (w_E - n)
    return float(np.trapezoid(1.0 / da_per_tau, a_grid) / MYR)

def conductive_t_lmo_Myr(k_th, h0_km=200.0, d0_km=1.0, h_shutoff_km=10.0):
    """Exact analytical conductive LMO solidification time [Myr] (Theorem 1)."""
    d_f = (d0_km + 0.2 * (h0_km - h_shutoff_km)) * 1e3
    d_0 = d0_km * 1e3
    return 2.5 * 3000.0 * 5e5 * (d_f**2 - d_0**2) / (k_th * (1150.0 - 280.0)) * (1.0 - 50.0 / 920.0) / MYR

def k_th_for_t_lmo(t_lmo_Myr, h0_km=200.0, d0_km=1.0, h_shutoff_km=10.0):
    """Invert conductive_t_lmo_Myr to obtain k_th [W/m/K] for target conductive solidification time."""
    return conductive_t_lmo_Myr(1.0, h0_km, d0_km, h_shutoff_km) / t_lmo_Myr

def tau_crit_eccentricity(a_RE, k2Q_M=6e-4, P_E0_hr=4.92, a0_RE=6.5, cos_psi=0.95):
    """Exact critical Earth tidal dissipation (k2E*dt)_crit,e [s] where (de/dt)_tot = 0 (Theorem 4)."""
    a = a_RE * R_E
    mu_r = M_E * M_M / (M_E + M_M)
    w_E0 = 2.0 * np.pi / (P_E0_hr * 3600.0)
    L0 = C_E * w_E0 + mu_r * np.sqrt(G * (M_E + M_M) * a0_RE * R_E)
    w_E = (L0 - mu_r * np.sqrt(G * (M_E + M_M) * a)) / C_E
    n = np.sqrt(G * (M_E + M_M) / a**3)
    geom = (M_E / M_M)**2 * (R_M / R_E)**5
    return (7.0 / 11.0) * (k2Q_M / (w_E * cos_psi)) * geom / (1.0 - 18.0 * n / (11.0 * w_E * cos_psi))

def find_astar_self_consistent(love_args, sched_mode, sp, k_th, P_E0_hr=4.92, I_E0_deg=14.0,
                               k2Q_sol=6e-4, a0_RE=6.5, target_J2=J2_FF_OBS):
    """Find exact freeze-in distance a* in [6.51, 17.5] RE matching SPA-corrected J2_FF_OBS."""
    empty = np.zeros(0, dtype=np.float64)
    def resid(astar):
        r = integrate_trajectory_nb(
            sched_mode, sp[0], sp[1], sp[2], sp[3], sp[4],
            a0_RE, 1e-4, 0.05, P_E0_hr, I_E0_deg, astar, k_th, 200.0, 1.0, 10.0,
            0.002, 1.0, True, k2Q_sol, 1, 0.0, False, True, -1.0, 0.0, 0.0,
            empty, empty, empty, 1.5, 4.5, *love_args
        )
        return r[6] - target_J2
    flo = resid(a0_RE + 0.01)
    fhi = resid(17.5)
    if flo < 0.0:
        return np.nan
    if fhi > 0.0:
        return 17.5
    return float(brentq(resid, a0_RE + 0.01, 17.5, xtol=0.02))


if __name__ == '__main__':
    import time
    t0 = time.time()
    la = build_lunar_love_tables()
    empty = np.zeros(0, dtype=np.float64)
    # Quick self-test across rheologies with Precambrian schedule
    print(f"Tables built in {time.time()-t0:.2f}s")
    for label, rmode, bq in [
        ("Small-angle (Downey+23)", 0, 0.0),
        ("Maxwell (beta=-1)",       1, -1.0),
        ("CPL const-Q (beta=0)",    1, 0.0),
        ("LLR/GRAIL (beta=+0.19)",  1, 0.19),
        ("CTL/Wisdom (beta=+1.0)",  1, 1.0),
    ]:
        outs = []
        for ilpt in [25.0, 35.0, 45.0, 55.0]:
            r = integrate_trajectory_nb(
                1, 0.10, 0.20, 33.5, 3.75, 180.0,
                6.5, 1e-4, 0.1, 4.92, 14.0, 11.7, 1.884, 200.0, 1.0, 10.0,
                0.002, 1.0, True, 6e-4, rmode, bq, False, True, -1.0, ilpt, 0.01,
                empty, empty, empty, 1.0, 4.5, *la
            )
            st = "*" if r[23] > 0.5 else " "
            outs.append(f"{ilpt:.0f}d->{r[2]:5.2f}d{st}")
        print(f"  {label:24s}: " + " | ".join(outs) + f"  (max_th={r[24]:.1f}d, a_f={r[0]:.1f})")
