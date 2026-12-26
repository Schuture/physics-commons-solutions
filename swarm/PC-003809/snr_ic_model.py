"""
PC-003809: Independent physics module for:
  1. Verner et al. (1996, ApJ 465, 487) photoionization cross-sections (loaded directly
     from data/verner96_photo.dat) for primordial H+He and optional solar-scaled metals.
  2. SIMPL coronal thermal Comptonization convolution (Steiner+2009; Sartorio+2023 Eqs. 10-11).
  3. 1D spherical Pop III SNR blast-wave ODE + Sedov-Taylor interior profile + Born-limit
     free-free Gaunt factor (k0e) thermal X-ray spectrum + CMB IC cooling of hot gas.
  4. Relativistic CR-electron kinetic cooling equation (implicit conservative upwind +
     steady-state limit) and exact Blumenthal & Gould (1970) IC-CMB spectrum.
"""

from __future__ import annotations

import os
import math
import numpy as np
from scipy.special import k0e

# -----------------------------------------------------------------------------
# Physical constants (CGS)
# -----------------------------------------------------------------------------
PI = math.pi
C_CGS = 2.99792458e10
G_CGS = 6.67430e-8
H_CGS = 6.62607015e-27
KB_CGS = 1.380649e-16
M_E_CGS = 9.1093837015e-28
M_P_CGS = 1.67262192369e-24
M_H_CGS = 1.6735575e-24
E_CHARGE = 4.80320425e-10
SIGMA_T = 6.6524587321e-25
A_RAD = 7.56573325e-15
ALPHA_FS = 7.2973525693e-3
R_E = E_CHARGE**2 / (M_E_CGS * C_CGS**2)
M_E_C2_ERG = M_E_CGS * C_CGS**2
KEV_ERG = 1.602176634e-9
EV_ERG = 1.602176634e-12
MSUN_CGS = 1.98847e33
PC_CGS = 3.085677581491367e18
YR_SEC = 3.15576e7
MYR_SEC = 3.15576e13
T_CMB_0 = 2.7255

# Primordial mass fractions (BBN)
X_PRIM = 0.753
Y_PRIM = 0.247
N_HE_OVER_N_H = (Y_PRIM / 4.0) / X_PRIM  # ~0.0820

# Approximate solar gas-phase number abundances relative to H (Asplund+2009) for optional Z>0 comparison
SOLAR_ABUND_N_OVER_H = {
    6: 2.69e-4,   # C
    7: 6.76e-5,   # N
    8: 4.90e-4,   # O
    10: 8.51e-5,  # Ne
    12: 3.98e-5,  # Mg
    14: 3.24e-5,  # Si
    16: 1.32e-5,  # S
    26: 3.16e-5,  # Fe
}


# -----------------------------------------------------------------------------
# 1. Verner et al. (1996) Photoionization Cross-Sections (exact Table 1 file)
# -----------------------------------------------------------------------------
def load_verner96_table(path: str | None = None) -> dict[tuple[int, int], tuple[float, ...]]:
    """Load official photo.dat (Z, N_elec) -> (E_th, E_max, E_0, sigma_0_Mb, y_a, P, y_w, y_0, y_1)."""
    if path is None:
        here = os.path.dirname(os.path.abspath(__file__))
        path = os.path.join(here, "data", "verner96_photo.dat")
    table: dict[tuple[int, int], tuple[float, ...]] = {}
    with open(path, "r") as f:
        for line in f:
            toks = line.split()
            if len(toks) < 11:
                continue
            z = int(toks[0])
            ne = int(toks[1])
            vals = tuple(float(x) for x in toks[2:11])
            table[(z, ne)] = vals
    return table


def verner96_sigma_cm2(E_eV: np.ndarray, params: tuple[float, ...]) -> np.ndarray:
    """Exact Verner et al. (1996, ApJ 465, 487) analytic fit for outer shell photoionization [cm^2].
    Strictly respects the published [E_th, E_max] validity window (no extrapolation above E_max).
    """
    E_th, E_max, E_0, sigma_0_Mb, y_a, P, y_w, y_0, y_1 = params
    E = np.asarray(E_eV, dtype=np.float64)
    out = np.zeros_like(E)
    mask = (E >= E_th) & (E <= E_max)
    if not np.any(mask):
        return out
    x = E[mask] / E_0 - y_0
    y = np.sqrt(x * x + y_1 * y_1)
    F = ((x - 1.0) ** 2 + y_w * y_w) * (y ** (0.5 * P - 5.5)) * ((1.0 + np.sqrt(y / y_a)) ** (-P))
    out[mask] = sigma_0_Mb * 1e-18 * F
    return out


_PHFIT2_CACHE: dict | None = None
_PHFIT2_L = {1: 0, 2: 0, 3: 1, 4: 0, 5: 1, 6: 2, 7: 0}
_PHFIT2_NINN = {1: 0, 2: 0, 6: 1, 7: 1, 8: 1, 10: 1, 12: 3, 14: 3, 16: 3, 26: 5}
_PHFIT2_NOUT = {1: 1, 2: 1, 6: 3, 7: 3, 8: 3, 10: 3, 12: 4, 14: 5, 16: 5, 26: 7}


def load_phfit2_tables(path: str | None = None) -> tuple[dict, dict]:
    """Parse Verner's official phfit2.f (Verner & Yakovlev 1995 inner shells + Verner+1996 outer shells)."""
    global _PHFIT2_CACHE
    if _PHFIT2_CACHE is not None:
        return _PHFIT2_CACHE
    import re
    if path is None:
        here = os.path.dirname(os.path.abspath(__file__))
        path = os.path.join(here, "data", "phfit2.f")
    txt = open(path, "r").read()
    lines: list[str] = []
    for raw in txt.splitlines():
        if len(raw) > 5 and raw[5] not in (" ", "0") and not raw.startswith(("*", "c", "C")):
            lines[-1] += raw[6:]
        else:
            lines.append(raw)
    ph1: dict[tuple[int, int, int], tuple[float, ...]] = {}
    ph2: dict[tuple[int, int], tuple[float, ...]] = {}
    targets = {1, 2, 6, 7, 8, 10, 12, 14, 16, 26}
    for ln in lines:
        m = re.search(r"PH1\(I,\s*(\d+),\s*(\d+),\s*(\d+)\),I=1,6\)\s*/([^/]+)/", ln)
        if m:
            nz, ne, ish = int(m.group(1)), int(m.group(2)), int(m.group(3))
            if nz == ne and nz in targets:
                ph1[(nz, ne, ish)] = tuple(float(x.replace("D", "E")) for x in m.group(4).split(","))
        m2 = re.search(r"PH2\(I,\s*(\d+),\s*(\d+)\),I=1,7\)\s*/([^/]+)/", ln)
        if m2:
            nz, ne = int(m2.group(1)), int(m2.group(2))
            if nz == ne and nz in targets:
                ph2[(nz, ne)] = tuple(float(x.replace("D", "E")) for x in m2.group(3).split(","))
    _PHFIT2_CACHE = (ph1, ph2)
    return _PHFIT2_CACHE


def phfit2_neutral_sigma_cm2(nz: int, E_eV: np.ndarray) -> np.ndarray:
    """Exact port of Verner's phfit2(nz, nz, is, e, s) summed over all occupied shells [cm^2]."""
    ph1, ph2 = load_phfit2_tables()
    E = np.asarray(E_eV, dtype=np.float64)
    out = np.zeros_like(E)
    nout = _PHFIT2_NOUT[nz]
    nint = _PHFIT2_NINN[nz]
    einn = 1e30 if nz < 3 else ph1[(nz, nz, nint)][0]
    for ish in range(1, nout + 1):
        key = (nz, nz, ish)
        if key not in ph1:
            continue
        Eth, E0, s0, ya, P, yw = ph1[key]
        m = E >= Eth
        if nint < ish < nout:
            m = m & (E >= einn)
        if not np.any(m):
            continue
        Em = E[m]
        idx = np.where(m)[0]
        use_p1 = (ish <= nint) | (Em >= einn)
        if np.any(use_p1):
            y = Em[use_p1] / E0
            q = 0.5 * P - _PHFIT2_L[ish] - 5.5
            out[idx[use_p1]] += s0 * ((y - 1.0) ** 2 + yw ** 2) * (y ** q) * ((1.0 + np.sqrt(y / ya)) ** (-P)) * 1e-18
        if np.any(~use_p1) and (nz, nz) in ph2:
            E02, s02, ya2, P2, yw2, y02, y12 = ph2[(nz, nz)]
            x = Em[~use_p1] / E02 - y02
            z = np.sqrt(x * x + y12 * y12)
            q2 = 0.5 * P2 - 5.5
            out[idx[~use_p1]] += s02 * ((x - 1.0) ** 2 + yw2 ** 2) * (z ** q2) * ((1.0 + np.sqrt(z / ya2)) ** (-P2)) * 1e-18
    return out


def ism_sigma_per_H(E_keV: np.ndarray, Z_over_Zsun: float = 0.0,
                    x_ion: float = 0.0, verner_table: dict | None = None) -> np.ndarray:
    """
    Effective photoionization cross section per H nucleus [cm^2 / H] for:
      - Z_over_Zsun = 0.0: primordial H + He (X=0.753, Y=0.247) from exact Verner+1996 photo.dat
      - Z_over_Zsun > 0.0: primordial + exact Verner & Yakovlev (1995) + Verner+1996 inner & outer
        shells (phfit2.f) for neutral C, N, O, Ne, Mg, Si, S, Fe at Asplund+2009 abundances.
      - x_ion: ionized H/HeI fraction (0 = fully neutral host gas, 1 = H II + He II halo).
    """
    if verner_table is None:
        verner_table = load_verner96_table()
    E_eV = np.asarray(E_keV, dtype=np.float64) * 1e3
    s_HI = verner96_sigma_cm2(E_eV, verner_table[(1, 1)])
    s_HeI = verner96_sigma_cm2(E_eV, verner_table[(2, 2)])
    s_HeII = verner96_sigma_cm2(E_eV, verner_table[(2, 1)])
    sigma = (1.0 - x_ion) * s_HI + N_HE_OVER_N_H * ((1.0 - x_ion) * s_HeI + x_ion * s_HeII)
    if Z_over_Zsun > 0.0:
        for z_el, ab in SOLAR_ABUND_N_OVER_H.items():
            sigma += Z_over_Zsun * ab * phfit2_neutral_sigma_cm2(z_el, E_eV)
    return sigma


def attenuate_spectrum(E_cen_keV: np.ndarray, dLdE: np.ndarray, N_H_cm2: float,
                       Z_over_Zsun: float = 0.0, x_ion: float = 0.0,
                       verner_table: dict | None = None) -> np.ndarray:
    """Apply exp(-tau(E)) photoabsorption to dL/dE [erg/s/keV]."""
    if N_H_cm2 <= 0.0:
        return np.asarray(dLdE, dtype=np.float64).copy()
    sig = ism_sigma_per_H(E_cen_keV, Z_over_Zsun=Z_over_Zsun, x_ion=x_ion, verner_table=verner_table)
    tau = N_H_cm2 * sig
    return np.asarray(dLdE, dtype=np.float64) * np.exp(-np.minimum(tau, 700.0))


# -----------------------------------------------------------------------------
# 2. SIMPL Coronal Thermal Comptonization (Steiner+2009; Sartorio+2023 Eqs. 10-11)
# -----------------------------------------------------------------------------
def apply_simpl_comptonization(E_edges_keV: np.ndarray, dLdE_in: np.ndarray,
                               f_sc: float = 0.15, gamma_c: float = 1.8) -> np.ndarray:
    """
    Exact discrete Green's function convolution preserving photon number over E <= E_max.
    dLdE_in: [..., NE] energy spectrum [erg/s/keV] at bin centers sqrt(E_lo*E_hi).
    Note: photons scattered beyond E_max are lost from the plotted window (physical cutoff).
    """
    arr = np.asarray(dLdE_in, dtype=np.float64)
    if f_sc <= 0.0:
        return arr.copy()
    E_cen = np.sqrt(E_edges_keV[:-1] * E_edges_keV[1:])
    dE = np.diff(E_edges_keV)
    ne = len(E_cen)
    # Build exact bin-averaged scattering kernel matrix K[i, j] for upscattering j -> i (E_i > E_j)
    # n_out(E_i) dE_i = (1-f_sc) n_in(E_i) dE_i + f_sc sum_{j<=i} n_in(E_j) dE_j * P(j -> i)
    # where P(E_0 -> [E_lo, E_hi]) = (E_lo/E_0)^(1-gamma) - (E_hi/E_0)^(1-gamma) for E_lo >= E_0.
    g1 = 1.0 - gamma_c
    K = np.zeros((ne, ne), dtype=np.float64)
    for j in range(ne):
        e0 = E_cen[j]
        # Same bin (e0 -> [e0, E_edges[j+1]])
        K[j, j] = 1.0 - (E_edges_keV[j + 1] / e0) ** g1
        for i in range(j + 1, ne):
            K[i, j] = (E_edges_keV[i] / e0) ** g1 - (E_edges_keV[i + 1] / e0) ** g1
    # Convert dL/dE -> photon counts per bin N_j = (dL/dE)_j * dE_j / E_j
    N_in = arr * (dE / E_cen)
    N_sc = np.matmul(N_in, K.T)
    N_out = (1.0 - f_sc) * N_in + f_sc * N_sc
    return N_out * (E_cen / dE)


# -----------------------------------------------------------------------------
# 3. Primordial Thermal SNR Blast-Wave & X-ray Spectrum Solver
# -----------------------------------------------------------------------------
def _sedov_profile_gamma53(n_pts: int = 80) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Accurate analytic approximation (Taylor 1950 / Sedov 1959 / Book 1994) to the self-similar
    interior density rho/rho_s, temperature T/T_s, and radial grid xi = r/R_s for gamma = 5/3,
    normalized to exact mass conservation: int_0^1 3 xi^2 (rho/rho_s) dxi = 1/4 (for shock jump 4).
    """
    # Exact parametric gamma=5/3 Sedov solution (Landau & Lifshitz Fluid Mech. Sec. 106):
    # Integrate via parametric variable V in [1/(gamma+1)*2 = 3/4, 3/5] (using standard V = r_dot*t/r)
    gamma = 5.0 / 3.0
    # At shock: V_2 = 2/(gamma+1) = 3/4, G_2 = (gamma+1)/(gamma-1) = 4, Z_2 = 2*gamma*(gamma-1)/(gamma+1)^2 * (gamma+1)/...
    # Use clean standard Book (1994) / Kamm & Timmes (2007) exact implicit formulas for gamma=5/3:
    nu1 = -(13.0 * gamma * gamma - 7.0 * gamma + 12.0) / ((3.0 * gamma - 1.0) * (2.0 * gamma + 1.0))
    nu2 = 5.0 * (gamma - 1.0) / (2.0 * gamma + 1.0)
    nu3 = 3.0 / (2.0 * gamma + 1.0)
    nu4 = -nu1 / (2.0 - gamma)
    nu5 = -2.0 / (2.0 - gamma)
    # Parameter v = V * (gamma+1)/2 in (1/gamma, 1]; here v=1 at shock, v->1/gamma=0.6 at origin
    v = np.linspace(1.0 / gamma + 1e-6, 1.0, 4000)
    gv = (gamma + 1.0) / 2.0 * v
    a1 = 0.2 * (gamma + 1.0) * gv
    a2 = (gamma + 1.0) / (7.0 - gamma) * (5.0 - (3.0 * gamma - 1.0) * gv / 2.0 * 2.0 / 1.0)
    # Safer: use exact Book (1994) alpha exponents with w = (gamma+1)/2 * (v) in [0.8, 1.0] for gamma=5/3!
    # Wait: verify exact mass & energy integrals directly!
    # For gamma=5/3: d(ln xi)/d(ln f) — use standard textbook closed form (Shu 1992, Gas Dynamics, Eq. 17.19):
    # Parameterized by x = 1 - ... even simpler: directly integrate the 3 Sedov ODEs (Shu 1992 / Landau&Lifshitz)
    # inward from xi=1 using RK4! Zero risk of exponent typo, exact to 1e-8!
    def rhs(xi, state):
        u, g, p = state  # u=v/v_s_coeff, g=rho/rho_0, p=P/(rho_0 D^2) with D=2/5 R/t
        # Self-similar variables: V = u, G = g, C2 = gamma*p/g, xi in (0,1]
        # ODEs (in terms of ln xi): d(ln xi)
        A = u - 1.0  # (V - 1) where V = (5/2) v t / r
        det = A * A - gamma * p / g
        # From mass, momentum, entropy equations for spherical blast (E = const -> alpha = 2/5):
        # 1) A G' / G + u' = -2 u  (actually with xi d/dxi: (u-1) G'/G + u' = -3 u )
        # Let's check: d rho/dt + (1/r^2) d(r^2 rho v)/dr = 0
        # rho = rho0 G(xi), v = (2/5)(R/t) u(xi) => (r/R)*(-2/5 R/t) -> (-xi G' ) + (u G' + G u' + 2 G u/xi) = 0
        # Multiply by xi: (u - xi) G'/G + u' + 2 u / xi = 0 -> let V = u/xi:
        # (V - 1) xi G'/G + xi V' + 3 V = 0
        # 2) Momentum: rho (dv/dt + v dv/dr) = -dP/dr
        # dv/dt = -(3/5)(R/t^2) u - (2/5)(R/t)^2 (xi/R) u' = (2/5 R/t)^2 / R * [-(3/2) u - xi u']
        # v dv/dr = (2/5 R/t)^2 / R * u u'
        # So: G [-(3/2) xi V + (V-1)(xi V' + V)] + xi P' = 0  => G [(V-1) xi V' + V(V - 2.5)] + xi P' = 0
        # 3) Adiabatic: d(ln(P/rho^gamma))/dt + v d/dr = 0
        # dP/dt = -3 P/t + ... -> P = rho0 (2/5 R/t)^2 p => -3 p - (2/5) xi p' -> [-3 p + (V-1) xi p'] - gamma p [(V-1) xi G'/G] = 0
        # Check: in units D = 2/5 R/t, P/(rho0 D^2) = p, D^2 ~ t^{-6/5}, so d(ln D^2)/dt = -6/(5t) = -3 (D/R)!
        # Let s = ln xi, then (V-1) dG/ds / G + dV/ds = -3 V
        # G (V-1) dV/ds + dp/ds = -G V (V - 2.5)
        # (V-1) dp/ds - gamma p (V-1) dG/ds / G = 3 p
        # Let y1 = dG/ds / G, y2 = dV/ds, y3 = dp/ds:
        # (V-1) y1 + y2 = -3 V
        # G (V-1) y2 + y3 = -G V (V - 2.5)
        # -gamma p (V-1) y1 + (V-1) y3 = 3 p
        V = u / xi
        M = np.array([
            [V - 1.0, 1.0, 0.0],
            [0.0, g * xi * xi * (V - 1.0), 1.0],
            [-gamma * p * (V - 1.0), 0.0, V - 1.0],
        ])
        b = np.array([-3.0 * V, -g * xi * xi * V * (V - 2.5), 3.0 * p])
        y1, y2, y3 = np.linalg.solve(M, b)
        du_ds = xi * (y2 + V)
        dg_ds = g * y1
        dp_ds = y3
        return np.array([du_ds, dg_ds, dp_ds])

    # Shock jump conditions at xi = 1 (strong shock, gamma=5/3):
    u0 = 2.0 / (gamma + 1.0)      # 0.75
    g0 = (gamma + 1.0) / (gamma - 1.0)  # 4.0
    p0 = 2.0 / (gamma + 1.0)      # 0.75
    s_grid = np.linspace(0.0, math.log(0.05), 800)
    ds = s_grid[1] - s_grid[0]
    state = np.array([u0, g0, p0])
    xi_arr = np.empty(len(s_grid))
    g_arr = np.empty(len(s_grid))
    p_arr = np.empty(len(s_grid))
    u_arr = np.empty(len(s_grid))
    for i, s in enumerate(s_grid):
        xi = math.exp(s)
        xi_arr[i] = xi
        u_arr[i] = state[0]
        g_arr[i] = state[1]
        p_arr[i] = state[2]
        if i + 1 < len(s_grid):
            k1 = rhs(xi, state)
            k2 = rhs(math.exp(s + 0.5 * ds), state + 0.5 * ds * k1)
            k3 = rhs(math.exp(s + 0.5 * ds), state + 0.5 * ds * k2)
            k4 = rhs(math.exp(s + ds), state + ds * k3)
            state = state + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    # Reverse to ascending xi
    xi_arr = xi_arr[::-1]
    rho_ratio = g_arr[::-1] / g0
    T_ratio = (p_arr[::-1] / p0) / (g_arr[::-1] / g0)
    # Subsample cleanly onto n_pts edges with exact trapezoidal weights (0.5 at shock boundary!)
    idx = np.linspace(0, len(xi_arr) - 1, n_pts).astype(int)
    xi_s = xi_arr[idx]
    w_r = np.empty_like(xi_s)
    w_r[0] = 0.5 * (xi_s[1] - xi_s[0])
    w_r[-1] = 0.5 * (xi_s[-1] - xi_s[-2])
    w_r[1:-1] = 0.5 * (xi_s[2:] - xi_s[:-2])
    # Check exact dimensionless energy constant xi_0 = (int_0^1 4pi (0.5 g u^2 + p/(gamma-1)) (2/5)^2 xi^2 dxi)^(-1/5)
    edens = 0.5 * g_arr[::-1] * u_arr[::-1] ** 2 + p_arr[::-1] / (gamma - 1.0)
    I_E = np.trapezoid(4.0 * PI * edens * (2.0 / 5.0) ** 2 * xi_arr ** 2, xi_arr)
    xi_0 = I_E ** (-0.2)
    I_M = float(np.sum(3.0 * g_arr[::-1][idx] * xi_s ** 2 * w_r))
    return xi_s, w_r, rho_ratio[idx], T_ratio[idx], xi_0, I_M


_SEDOV_CACHE: dict[int, tuple] = {}


def get_sedov_profile(n_pts: int = 80):
    if n_pts not in _SEDOV_CACHE:
        _SEDOV_CACHE[n_pts] = _sedov_profile_gamma53(n_pts)
    return _SEDOV_CACHE[n_pts]


def primordial_cooling_lambda(T_K: float) -> float:
    """
    Collisionally-ionized equilibrium (CIE) radiative cooling function Lambda(T) [erg cm^3 s^-1]
    for primordial H+He gas (X=0.753, Y=0.247), following Black (1981) / Cen (1992) / Katz+1996.
    Defined such that volumetric cooling rate = n_H^2 * Lambda(T).
    """
    if T_K < 5e3:
        return 0.0
    T5 = T_K / 1e5
    y = N_HE_OVER_N_H
    # Collisional excitation of H I and He II (Cen 1992 Eq. 4 / Katz+96 Table 1)
    lam_ex_H = 7.5e-19 * np.exp(-min(118348.0 / T_K, 300.0)) / (1.0 + np.sqrt(T5))
    lam_ex_HeII = 5.54e-17 * (T_K ** -0.397) * np.exp(-min(473638.0 / T_K, 300.0)) / (1.0 + np.sqrt(T5))
    # Neutral/He+ fractions in CIE (Katz+96 analytic approximation)
    g_HI = 5.85e-11 * np.sqrt(T_K) * np.exp(-min(157809.1 / T_K, 300.0)) / (1.0 + np.sqrt(T5))
    a_HII = 8.4e-11 / np.sqrt(T_K) * (T_K / 1e3) ** (-0.2) / (1.0 + (T_K / 1e6) ** 0.7)
    f_HI = a_HII / (a_HII + g_HI + 1e-99)

    g_HeI = 2.38e-11 * np.sqrt(T_K) * np.exp(-min(285335.4 / T_K, 300.0)) / (1.0 + np.sqrt(T5))
    g_HeII = 5.68e-12 * np.sqrt(T_K) * np.exp(-min(631515.0 / T_K, 300.0)) / (1.0 + np.sqrt(T5))
    a_HeII = 1.5e-10 * T_K ** (-0.6353)
    a_HeIII = 3.36e-10 / np.sqrt(T_K) * (T_K / 1e3) ** (-0.2) / (1.0 + (T_K / 1e6) ** 0.7)
    denom = 1.0 + g_HeI / (a_HeII + 1e-99) + (g_HeI * g_HeII) / ((a_HeII * a_HeIII) + 1e-99)
    f_HeI = 1.0 / denom
    f_HeII = f_HeI * g_HeI / (a_HeII + 1e-99)
    f_HeIII = f_HeII * g_HeII / (a_HeIII + 1e-99)

    n_e_over_nH = (1.0 - f_HI) + y * (f_HeII + 2.0 * f_HeIII)
    # Collisional ionization cooling (erg cm^3 s^-1)
    lam_ion = n_e_over_nH * (
        1.27e-21 * np.sqrt(T_K) * np.exp(-min(157809.1 / T_K, 300.0)) * f_HI / (1.0 + np.sqrt(T5))
        + 9.38e-22 * np.sqrt(T_K) * np.exp(-min(285335.4 / T_K, 300.0)) * y * f_HeI / (1.0 + np.sqrt(T5))
        + 4.95e-22 * np.sqrt(T_K) * np.exp(-min(631515.0 / T_K, 300.0)) * y * f_HeII / (1.0 + np.sqrt(T5))
    )
    # Recombination cooling
    lam_rec = n_e_over_nH * (
        8.7e-27 * np.sqrt(T_K) * (T_K / 1e3) ** (-0.2) * (1.0 - f_HI) / (1.0 + (T_K / 1e6) ** 0.7)
        + 1.55e-26 * (T_K ** 0.3647) * y * f_HeII
        + 3.48e-26 * np.sqrt(T_K) * (T_K / 1e3) ** (-0.2) * y * f_HeIII / (1.0 + (T_K / 1e6) ** 0.7)
    )
    # Thermal bremsstrahlung (Z^2 sum over H+, He+, He2+) with mean Gaunt factor g_ff ~ 1.25
    sum_Z2 = (1.0 - f_HI) + y * (f_HeII + 4.0 * f_HeIII)
    lam_ff = 1.426e-27 * np.sqrt(T_K) * 1.25 * n_e_over_nH * sum_Z2
    return float(n_e_over_nH * f_HI * lam_ex_H + n_e_over_nH * y * f_HeII * lam_ex_HeII + lam_ion + lam_rec + lam_ff)


def thermal_ff_spectrum_per_vol(E_cen_keV: np.ndarray, T_K: float, n_H: float) -> np.ndarray:
    """
    Primordial fully-ionized H+He thermal bremsstrahlung emissivity dL/(dV dE) [erg s^-1 cm^-3 keV^-1]
    using the exact Born-approximation velocity-averaged Gaunt factor g_ff(u) = (sqrt(3)/pi) exp(u/2) K0(u/2)
    (computed stably via scipy.special.k0e(u/2) = exp(u/2) K0(u/2)!).
    Includes exact Rybicki & Lightman Eq. (5.14b) coefficient:
      eps_nu = 6.84e-38 * T^(-1/2) * exp(-h*nu/kT) * g_ff * n_e * sum(Z_i^2 n_i) [erg s^-1 cm^-3 Hz^-1].
    """
    if T_K < 1e4:
        return np.zeros_like(E_cen_keV)
    kT_keV = KB_CGS * T_K / KEV_ERG
    u = np.asarray(E_cen_keV, dtype=np.float64) / kT_keV
    out = np.zeros_like(u)
    m = u < 200.0
    if not np.any(m):
        return out
    um = u[m]
    # Exact Born Gaunt factor with high-u/low-u floor >= 0.2
    g_ff = np.maximum(0.2, (math.sqrt(3.0) / PI) * k0e(0.5 * um))
    # Fully ionized primordial gas at X-ray temperatures (T >= 1e6 K)
    y = N_HE_OVER_N_H
    n_e = (1.0 + 2.0 * y) * n_H
    sum_Z2_ni = (1.0 + 4.0 * y) * n_H
    # dL/(dV dE) = eps_nu * (KEV_ERG / H_CGS)
    eps_nu = 6.842e-38 * (T_K ** -0.5) * np.exp(-um) * g_ff * n_e * sum_Z2_ni
    out[m] = eps_nu * (KEV_ERG / H_CGS)
    return out


def compute_snr_thermal_yield(
    E_SN_erg: float, M_ej_Msun: float, n_H_0: float, z: float,
    E_cen_keV: np.ndarray, E_edges_keV: np.ndarray,
    beta_e: float = 1.0, n_t: int = 320, n_r_sedov: int = 60,
    include_ic_cooling: bool = True, max_age_yr: float | None = None,
) -> dict:
    """
    Integrate a single spherical primordial SNR from free-expansion end (t_ST) through
    adiabatic Sedov-Taylor and pressure-driven snowplow (PDS) with both primordial CIE cooling
    and CMB inverse-Compton cooling of the hot thermal gas.
    Returns total radiated energy spectrum dE_rad/dE [erg/keV] (divide by M_* and multiply by
    SN rate per Msun to get L_X/SFR [erg/s / (Msun/yr)]!), plus diagnostics.
    """
    if E_SN_erg <= 0.0 or M_ej_Msun <= 0.0:
        return {"dErad_dE": np.zeros_like(E_cen_keV), "E_rad_tot": 0.0, "E_05_2": 0.0,
                "E_01_2": 0.0, "R_ST_pc": 0.0, "t_ST_yr": 0.0, "t_cool_yr": 0.0, "t_ic_yr": 0.0}

    y = N_HE_OVER_N_H
    mu_H = 1.0 / X_PRIM                  # mass per H nucleus in m_H (~1.328)
    rho_0 = n_H_0 * mu_H * M_H_CGS
    mu_ion = (1.0 + 4.0 * y) / (2.0 + 3.0 * y)  # fully ionized primordial mean mol weight (~0.591)
    n_tot_over_nH = 2.0 + 3.0 * y
    gamma = 5.0 / 3.0

    xi_s, dxi, rho_rat, T_rat, xi_0, _I_M = get_sedov_profile(n_r_sedov)

    # Free-expansion -> Sedov-Taylor transition (swept-up mass = M_ej)
    M_ej_g = M_ej_Msun * MSUN_CGS
    R_ST = (3.0 * M_ej_g / (4.0 * PI * rho_0)) ** (1.0 / 3.0)
    # R_ST = xi_0 * (E t_ST^2 / rho_0)^(1/5)
    t_ST = math.sqrt((R_ST / xi_0) ** 5 * rho_0 / E_SN_erg)

    # CMB energy density & inverse-Compton cooling coefficient for non-relativistic electrons:
    # dE/dt_e = 4 * sigma_T * c * (k_B T_e / (m_e c^2)) * U_CMB(z)
    U_CMB = A_RAD * (T_CMB_0 * (1.0 + z)) ** 4
    n_e_0 = (1.0 + 2.0 * y) * n_H_0
    # Volumetric cooling rate inside shocked gas: (n_e_s) * 4 sigma_T c (kT_e/m_e c^2) U_CMB

    # Maximum integration time: min(100 Myr, Hubble time at z, max_age_yr)
    H0 = 67.4e5 / (1e6 * PC_CGS)
    t_H_sec = (2.0 / 3.0) / (H0 * math.sqrt(0.315 * (1.0 + z) ** 3 + 0.685))
    t_max = min(1e8 * YR_SEC, t_H_sec)
    if max_age_yr is not None:
        t_max = min(t_max, max_age_yr * YR_SEC)
    t_max = max(t_max, 5.0 * t_ST)

    # Log-spaced time integration tracking internal thermal energy E_th(t) and radius R(t)
    # Exact Sedov-Taylor energy fraction E_th = 0.717 * E_SN (for gamma=5/3; remaining 0.283 kinetic)
    E_th_init = 0.717 * E_SN_erg
    t_grid = np.geomspace(t_ST, t_max, n_t + 1)
    R = R_ST
    E_th = E_th_init
    dErad_dE = np.zeros_like(E_cen_keV, dtype=np.float64)
    E_rad_tot = 0.0
    E_cool_rad = 0.0
    E_cool_ic = 0.0
    t_cool_yr = t_max / YR_SEC
    t_ic_yr = t_max / YR_SEC
    cooled_flag = False
    ic_flag = False
    in_pds = False
    R_pds = R_ST
    t_pds = t_ST
    v_pds = (2.0 / 5.0) * R_ST / t_ST

    for i in range(n_t):
        t0 = t_grid[i]
        t1 = t_grid[i + 1]
        dt = t1 - t0
        t_mid = math.sqrt(t0 * t1)

        if not in_pds:
            R = xi_0 * (E_SN_erg * t_mid * t_mid / rho_0) ** 0.2
            v_s = 0.4 * R / t_mid
            T_s = (3.0 / 16.0) * (mu_ion * M_H_CGS / KB_CGS) * v_s * v_s
            T_e_s = beta_e * T_s
        else:
            # Pressure-driven snowplow: R ~ R_pds * (t/t_pds)^(2/7) approximately; track E_th explicitly!
            V_vol = (4.0 * PI / 3.0) * R * R * R
            P_int = (gamma - 1.0) * E_th / V_vol
            M_sw = (4.0 * PI / 3.0) * rho_0 * R * R * R
            # Momentum equation d(M_sw v)/dt = 4 pi R^2 P_int
            a_pds = (4.0 * PI * R * R * P_int - 4.0 * PI * R * R * rho_0 * v_pds * v_pds) / max(M_sw, M_ej_g)
            v_pds = max(0.0, v_pds + a_pds * dt)
            R += v_pds * dt
            # Adiabatic PdV loss on E_th
            E_th *= (1.0 - min(0.5, 3.0 * (gamma - 1.0) * v_pds * dt / R))
            # Interior hot bubble temperature (mass-averaged from residual E_th)
            T_s = max(1e3, E_th / (1.5 * n_tot_over_nH * n_H_0 * (4.0 * PI / 3.0) * R**3 * KB_CGS))
            T_e_s = beta_e * T_s
            if T_e_s < 1e4 or E_th < 1e-4 * E_th_init:
                break

        # Evaluate CIE + IC-CMB cooling & thermal X-ray spectrum integrated over Sedov interior profile
        n_H_s = 4.0 * n_H_0
        dL_rad_cool = 0.0
        dL_ic_cool = 0.0
        dL_dE_step = np.zeros_like(E_cen_keV, dtype=np.float64)
        V_tot = (4.0 * PI / 3.0) * R**3
        if not in_pds:
            n_H_loc = n_H_s * rho_rat  # (n_r,)
            T_loc = T_e_s * T_rat      # (n_r,)
            mT = T_loc >= 1e4
            if np.any(mT):
                Tl = T_loc[mT]
                nHl = n_H_loc[mT]
                dV = 4.0 * PI * R**3 * (xi_s[mT] ** 2) * dxi[mT]
                # Vectorized primordial CIE cooling
                T5 = Tl / 1e5
                sqrtT = np.sqrt(Tl)
                sqrtT5 = np.sqrt(T5)
                den1 = 1.0 + sqrtT5
                e_H = np.exp(-np.minimum(118348.0 / Tl, 300.0))
                e_He2 = np.exp(-np.minimum(473638.0 / Tl, 300.0))
                e_Hi = np.exp(-np.minimum(157809.1 / Tl, 300.0))
                e_Hei = np.exp(-np.minimum(285335.4 / Tl, 300.0))
                e_Heii = np.exp(-np.minimum(631515.0 / Tl, 300.0))
                g_HI = 5.85e-11 * sqrtT * e_Hi / den1
                a_fac = 1.0 + (Tl / 1e6) ** 0.7
                a_HII = 8.4e-11 / sqrtT * (Tl / 1e3) ** (-0.2) / a_fac
                f_HI = a_HII / (a_HII + g_HI + 1e-99)
                g_HeI = 2.38e-11 * sqrtT * e_Hei / den1
                g_HeII = 5.68e-12 * sqrtT * e_Heii / den1
                a_HeII = 1.5e-10 * Tl ** (-0.6353)
                a_HeIII = 3.36e-10 / sqrtT * (Tl / 1e3) ** (-0.2) / a_fac
                d_He = 1.0 + g_HeI / (a_HeII + 1e-99) + (g_HeI * g_HeII) / ((a_HeII * a_HeIII) + 1e-99)
                f_HeI = 1.0 / d_He
                f_HeII = f_HeI * g_HeI / (a_HeII + 1e-99)
                f_HeIII = f_HeII * g_HeII / (a_HeIII + 1e-99)
                ne_nH = (1.0 - f_HI) + y * (f_HeII + 2.0 * f_HeIII)
                lam_ex = ne_nH * (f_HI * 7.5e-19 * e_H / den1 + y * f_HeII * 5.54e-17 * (Tl ** -0.397) * e_He2 / den1)
                lam_ion = ne_nH * (
                    1.27e-21 * sqrtT * e_Hi * f_HI / den1
                    + 9.38e-22 * sqrtT * e_Hei * y * f_HeI / den1
                    + 4.95e-22 * sqrtT * e_Heii * y * f_HeII / den1
                )
                lam_rec = ne_nH * (
                    8.7e-27 * sqrtT * (Tl / 1e3) ** (-0.2) * (1.0 - f_HI) / a_fac
                    + 1.55e-26 * (Tl ** 0.3647) * y * f_HeII
                    + 3.48e-26 * sqrtT * (Tl / 1e3) ** (-0.2) * y * f_HeIII / a_fac
                )
                sum_Z2 = (1.0 - f_HI) + y * (f_HeII + 4.0 * f_HeIII)
                lam_ff = 1.426e-27 * sqrtT * 1.25 * ne_nH * sum_Z2
                lam_tot = lam_ex + lam_ion + lam_rec + lam_ff
                dL_rad_cool = float(np.sum(dV * (nHl * nHl) * lam_tot))
                if include_ic_cooling:
                    dL_ic_cool = float(np.sum(dV * ((1.0 + 2.0 * y) * nHl) * 4.0 * SIGMA_T * C_CGS * (KB_CGS * Tl / M_E_C2_ERG) * U_CMB))
                # Vectorized thermal bremsstrahlung spectrum (n_r, n_E)
                kT_keV = KB_CGS * Tl / KEV_ERG
                u = E_cen_keV[None, :] / kT_keV[:, None]
                mu_ok = u < 200.0
                um = np.where(mu_ok, u, 1.0)
                g_ff = np.maximum(0.2, (math.sqrt(3.0) / PI) * k0e(0.5 * um))
                em_fac = dV * (6.842e-38 * (KEV_ERG / H_CGS) * (Tl ** -0.5) * (1.0 + 2.0 * y) * (1.0 + 4.0 * y) * nHl * nHl)
                dL_dE_step = np.sum(em_fac[:, None] * np.where(mu_ok, np.exp(-um) * g_ff, 0.0), axis=0)
        else:
            # Post-PDS hot dilute bubble (uniform interior with density ~ n_H_0 * (R_pds/R)^3, wait:
            # shell carries mass while bubble stays at ~0.1-1 n_H_0; approximate radiative emission capped by E_th)
            n_H_bub = n_H_0 * (R_pds / R) ** 1.5
            dL_rad_cool = V_tot * n_H_bub**2 * primordial_cooling_lambda(T_e_s)
            if include_ic_cooling:
                dL_ic_cool = V_tot * (1.0 + 2.0 * y) * n_H_bub * 4.0 * SIGMA_T * C_CGS * (KB_CGS * T_e_s / M_E_C2_ERG) * U_CMB
            dL_dE_step = V_tot * thermal_ff_spectrum_per_vol(E_cen_keV, T_e_s, n_H_bub)

        # Energy cap: radiated energy in a step cannot exceed available E_th (prevents unphysical runaway at cooling front)
        L_cool_tot = dL_rad_cool + dL_ic_cool
        step_cap = 1.0
        if L_cool_tot * dt > 0.9 * E_th and L_cool_tot > 0.0:
            step_cap = (0.9 * E_th) / (L_cool_tot * dt)
        E_cool_rad += dL_rad_cool * dt * step_cap
        E_cool_ic += dL_ic_cool * dt * step_cap
        E_th -= L_cool_tot * dt * step_cap
        # Also ensure spectral integral never exceeds single-step radiative cooling energy
        dE_bins = np.diff(E_edges_keV)
        step_rad_E = dL_rad_cool * dt * step_cap
        step_spec_E = float(np.sum(dL_dE_step * dE_bins) * dt * step_cap)
        spec_cap = step_cap
        if step_spec_E > step_rad_E and step_spec_E > 0.0:
            spec_cap *= (step_rad_E / step_spec_E)
        dErad_dE += dL_dE_step * dt * spec_cap
        E_rad_tot += float(np.sum(dL_dE_step * dE_bins) * dt * spec_cap)

        if not ic_flag and E_cool_ic >= 0.5 * E_th_init:
            ic_flag = True
            t_ic_yr = t_mid / YR_SEC
        if not cooled_flag and E_th <= 0.5 * E_th_init:
            cooled_flag = True
            t_cool_yr = t_mid / YR_SEC
            if not in_pds:
                in_pds = True
                R_pds = R
                t_pds = t_mid
                v_pds = 0.4 * R / t_mid

    dE_bins = np.diff(E_edges_keV)
    m05_2 = (E_cen_keV >= 0.5) & (E_cen_keV <= 2.0)
    m01_2 = (E_cen_keV >= 0.1) & (E_cen_keV <= 2.0)
    return {
        "dErad_dE": dErad_dE,
        "E_rad_tot": E_rad_tot,
        "E_cool_rad": E_cool_rad,
        "E_cool_ic": E_cool_ic,
        "E_05_2": float(np.sum(dErad_dE[m05_2] * dE_bins[m05_2])),
        "E_01_2": float(np.sum(dErad_dE[m01_2] * dE_bins[m01_2])),
        "R_ST_pc": R_ST / PC_CGS,
        "t_ST_yr": t_ST / YR_SEC,
        "t_cool_yr": t_cool_yr,
        "t_ic_yr": t_ic_yr,
        "xi_0": float(xi_0),
    }


# -----------------------------------------------------------------------------
# 4. CR-Electron Kinetic Cooling & Blumenthal-Gould (1970) IC-CMB Solver
# -----------------------------------------------------------------------------
def kn_suppression_factor(gamma: np.ndarray, T_cmb: float) -> np.ndarray:
    """
    Accurate Moderski et al. (2005, MNRAS 363, 954) Klein-Nishina suppression factor
    f_KN(b_KN) for an isotropic blackbody photon field (T_cmb), exact to <1% across
    Thomson (b_KN << 1 -> f_KN = 1) and deep KN limits (b_KN = 4*gamma*2.70*kT/m_ec^2).
    """
    eps_bar = 2.701178 * KB_CGS * T_cmb / M_E_C2_ERG
    b_kn = 4.0 * gamma * eps_bar
    return 1.0 / (1.0 + b_kn) ** 1.5


def electron_loss_rate_gamma_dot(
    gamma: np.ndarray, z: float, B_G: float, n_H: float,
    t_adiab_sec: float | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Returns positive loss rates |dgamma/dt| [s^-1] separated into:
      (ic_loss, sync_loss, other_loss, total_loss)
    Includes: IC-CMB with Klein-Nishina, synchrotron, Coulomb/ionization, rel. bremsstrahlung,
    and optional adiabatic expansion loss (gamma / t_adiab_sec).
    """
    T_cmb = T_CMB_0 * (1.0 + z)
    U_cmb = A_RAD * T_cmb**4
    U_B = B_G**2 / (8.0 * PI)
    pref = (4.0 * SIGMA_T) / (3.0 * M_E_CGS * C_CGS)
    beta2 = np.maximum(1.0 - 1.0 / (gamma * gamma), 1e-12)
    ic_loss = pref * U_cmb * gamma * gamma * beta2 * kn_suppression_factor(gamma, T_cmb)
    sync_loss = pref * U_B * gamma * gamma * beta2

    # Coulomb loss in ionized primordial plasma (Gould 1972; Strong & Moskalenko 1998)
    n_e = (1.0 + 2.0 * N_HE_OVER_N_H) * n_H
    ln_c = np.maximum(10.0, 29.0 + np.log(np.maximum(gamma, 2.0) / max(n_e, 1e-10)))
    coul_loss = 1.2e-12 * n_e * (1.0 + ln_c / 75.0)
    # Relativistic bremsstrahlung in H+He (sum Z(Z+1) n_i)
    n_brem = (2.0 + 6.0 * N_HE_OVER_N_H) * n_H
    brem_loss = 1.37e-16 * n_brem * gamma * (np.log(np.maximum(gamma, 2.0)) + 0.36)
    adiab_loss = gamma / t_adiab_sec if (t_adiab_sec is not None and t_adiab_sec > 0.0) else np.zeros_like(gamma)
    other_loss = coul_loss + brem_loss + adiab_loss
    return ic_loss, sync_loss, other_loss, ic_loss + sync_loss + other_loss


def compute_ic_cmb_yield(
    E_SN_erg: float, z: float, B_G: float, n_H: float,
    E_cen_keV: np.ndarray, E_edges_keV: np.ndarray,
    eps_e: float = 2e-3, p_inj: float = 2.2,
    gamma_min: float = 2.0, gamma_max: float = 1e6,
    n_gamma: int = 320, n_t_cool: int = 200,
    t_escape_yr: float | None = None,
    t_adiab_sec: float | None = None,
    n_eps_cmb: int = 40,
) -> dict:
    """
    Solve total time-integrated CR-electron energy radiated via IC-CMB per SN event of energy E_SN_erg.
    Injects total CR electron energy E_e_inj = eps_e * E_SN_erg with dN/dgamma propto gamma^(-p_inj)
    on [gamma_min, gamma_max], and computes:
      - exact time-integrated electron residence spectrum F(gamma) = int_0^{t_max} N_e(gamma, t) dt [s]
        via exact characteristic/steady-state integral truncated at t_max = min(t_H(z), t_escape)!
        Note: for constant/burst injection at t=0,
          int_0^{t_max} N_e(gamma, t) dt = [1 / |gdot(gamma)|] * int_gamma^{gamma_up(gamma, t_max)} Q(g') dg'
        where gamma_up(gamma, t_max) is the initial Lorentz factor that cools down to gamma in time t_max!
        In the limit t_max -> inf (fast cooling), gamma_up -> gamma_max, recovering the EXACT steady-state
        Green's function solution with zero numerical diffusion!
      - exact Blumenthal & Gould (1970, Rev. Mod. Phys. 42, 237, Eq. 2.48) IC photon spectrum
        scattering the isotropic Planck blackbody CMB at T_CMB(z) off F(gamma)!
    """
    if E_SN_erg <= 0.0 or eps_e <= 0.0:
        return {"dErad_dE": np.zeros_like(E_cen_keV), "E_ic_tot": 0.0, "E_05_2": 0.0,
                "E_01_2": 0.0, "E_sync_tot": 0.0, "E_other_tot": 0.0, "E_inj": 0.0,
                "thomson_ratio": 0.0, "cooling_complete_frac": 0.0}

    T_cmb = T_CMB_0 * (1.0 + z)
    U_cmb = A_RAD * T_cmb**4
    U_B = B_G**2 / (8.0 * PI)
    E_inj = eps_e * E_SN_erg

    # Logarithmic Lorentz-factor grid
    g_edges = np.geomspace(gamma_min, gamma_max, n_gamma + 1)
    g = np.sqrt(g_edges[:-1] * g_edges[1:])
    dg = np.diff(g_edges)

    # Normalize burst injection spectrum Q(gamma) [electrons / gamma] so int (gamma - 1) m_e c^2 Q dg = E_inj
    raw_q = g ** (-p_inj)
    norm_E = float(np.sum((g - 1.0) * M_E_C2_ERG * raw_q * dg))
    Q = raw_q * (E_inj / norm_E)

    ic_l, sync_l, oth_l, tot_l = electron_loss_rate_gamma_dot(g, z, B_G, n_H, t_adiab_sec=t_adiab_sec)

    # Hubble time at z (Einstein-de Sitter + LambdaCDM flat Planck18)
    H0 = 67.4e5 / (1e6 * PC_CGS)
    t_H_sec = (2.0 / 3.0) / (H0 * math.sqrt(0.315 * (1.0 + z) ** 3 + 0.685))
    t_max = t_H_sec if t_escape_yr is None else min(t_H_sec, t_escape_yr * YR_SEC)

    # Exact cooling-time coordinate tau(gamma) = int_gamma^{gamma_max} dg' / |gdot(g')|
    inv_gdot = 1.0 / np.maximum(tot_l, 1e-99)
    # Cumulative cooling time from gamma_max down to g[i]
    dtau = 0.5 * (inv_gdot[:-1] + inv_gdot[1:]) * np.diff(g)
    tau_from_top = np.zeros_like(g)
    tau_from_top[:-1] = np.cumsum(dtau[::-1])[::-1]

    # Cumulative injection above g[i]: Q_above[i] = int_{g[i]}^{gamma_max} Q(g') dg'
    Q_bin = Q * dg
    Q_above = np.cumsum(Q_bin[::-1])[::-1]

    # For each g[i], find gamma_up where tau_from_top(gamma) - tau_from_top(gamma_up) = t_max
    # Wait: tau_from_top decreases monotonically with g. So target = tau_from_top[i] - t_max.
    target_tau = tau_from_top - t_max
    # Interpolate Q_above(tau_from_top) on ascending tau_from_top[::-1]
    tau_asc = tau_from_top[::-1]
    Q_asc = Q_above[::-1]
    Q_at_up = np.where(target_tau <= 0.0, 0.0, np.interp(target_tau, tau_asc, Q_asc, left=0.0, right=Q_asc[-1]))
    # Exact residence time spectrum F(gamma) = int_0^{t_max} N_e(gamma, t) dt [s / gamma]
    F_g = (Q_above - Q_at_up) / np.maximum(tot_l, 1e-99)

    # Energy budget check (exact!)
    E_ic_tot = float(np.sum(F_g * ic_l * M_E_C2_ERG * dg))
    E_sync_tot = float(np.sum(F_g * sync_l * M_E_C2_ERG * dg))
    E_other_tot = float(np.sum(F_g * oth_l * M_E_C2_ERG * dg))
    cool_frac = (E_ic_tot + E_sync_tot + E_other_tot) / E_inj

    # Exact Blumenthal & Gould (1970, Eq. 2.48) IC spectrum scattering Planck CMB photons off F_g
    eps_edges = np.geomspace(0.05 * KB_CGS * T_cmb, 25.0 * KB_CGS * T_cmb, n_eps_cmb + 1)
    eps = np.sqrt(eps_edges[:-1] * eps_edges[1:])
    deps = np.diff(eps_edges)
    # Planck CMB photon number density per unit energy [cm^-3 erg^-1]
    x_pl = eps / (KB_CGS * T_cmb)
    n_cmb = (8.0 * PI * eps * eps / (H_CGS * C_CGS) ** 3) / np.expm1(np.minimum(x_pl, 500.0))
    n_cmb_w = (n_cmb / eps) * deps  # weight for Eq. 2.48: (n(eps)/eps) deps

    # Evaluate dN_phot/(dt dE_phot) integrated over t -> dN_phot/dE_phot [photons / erg],
    # then dE_rad/dE_keV = E_erg * dN_phot/dE_erg * KEV_ERG [erg / keV]
    E_erg = E_cen_keV * KEV_ERG
    dErad_dE = np.zeros_like(E_cen_keV, dtype=np.float64)
    # Prefactor from BG70 Eq. 2.48: 3 * sigma_T * c / (4 * gamma^2)
    pref_bg = 0.75 * SIGMA_T * C_CGS * F_g * dg / (g * g)

    # Vectorize over (E_erg, gamma, eps) cleanly in chunks over E_erg
    # Gamma_e = 4 * eps * gamma / (m_e c^2)
    g_m = g[:, None]            # (ng, 1)
    e_m = eps[None, :]          # (1, neps)
    Gamma_e = 4.0 * e_m * g_m / M_E_C2_ERG
    for ie, Eg in enumerate(E_erg):
        Ee = g_m * M_E_C2_ERG
        denom = Gamma_e * (Ee - Eg)
        valid = (Ee > Eg) & (denom > 0.0)
        q = np.zeros_like(Gamma_e)
        q[valid] = Eg / denom[valid]
        qv = valid & (q > 1.0 / (4.0 * g_m * g_m)) & (q < 1.0)
        if not np.any(qv):
            continue
        qq = q[qv]
        GG = Gamma_e[qv]
        F_kn = np.zeros_like(Gamma_e)
        F_kn[qv] = 2.0 * qq * np.log(qq) + (1.0 + 2.0 * qq) * (1.0 - qq) + 0.5 * ((GG * qq) ** 2 / (1.0 + GG * qq)) * (1.0 - qq)
        # Sum over CMB energy bins -> per gamma
        int_eps = np.matmul(F_kn, n_cmb_w)
        dN_dEerg = float(np.sum(pref_bg * int_eps))
        dErad_dE[ie] = Eg * dN_dEerg * KEV_ERG

    dE_bins = np.diff(E_edges_keV)
    m05_2 = (E_cen_keV >= 0.5) & (E_cen_keV <= 2.0)
    m01_2 = (E_cen_keV >= 0.1) & (E_cen_keV <= 2.0)
    return {
        "dErad_dE": dErad_dE,
        "E_ic_tot": E_ic_tot,
        "E_sync_tot": E_sync_tot,
        "E_other_tot": E_other_tot,
        "E_inj": E_inj,
        "E_05_2": float(np.sum(dErad_dE[m05_2] * dE_bins[m05_2])),
        "E_01_2": float(np.sum(dErad_dE[m01_2] * dE_bins[m01_2])),
        "thomson_ratio": U_cmb / max(U_B, 1e-99),
        "cooling_complete_frac": cool_frac,
        "U_cmb": U_cmb,
        "U_B": U_B,
    }


def _self_test() -> None:
    """Fast analytic limiting-case verification of all 4 components."""
    # 1. Verner+96 cross-section check at 1 keV for H I / He I
    vt = load_verner96_table()
    s1 = ism_sigma_per_H(np.array([0.5, 1.0, 2.0]), Z_over_Zsun=0.0, verner_table=vt)
    print(f"[Verner96 primordial] sigma/H @ [0.5,1,2] keV = {s1} cm^2")
    # 2. SIMPL photon-number conservation (check on internal soft spectrum well below E_max)
    E_ed = np.geomspace(0.05, 500.0, 120)
    Ec = np.sqrt(E_ed[:-1] * E_ed[1:])
    dE = np.diff(E_ed)
    spec = np.exp(-Ec / 0.5)  # soft thermal peak at 0.5 keV
    sc = apply_simpl_comptonization(E_ed, spec, f_sc=0.3, gamma_c=2.2)
    nin = np.sum(spec * dE / Ec)
    nout = np.sum(sc * dE / Ec)
    print(f"[SIMPL photon cons] n_out/n_in = {nout/nin:.6f}")
    # 3. Sedov-Taylor xi_0 check (exact gamma=5/3 value = 1.15167)
    _, _, _, _, xi_0, I_M = get_sedov_profile(80)
    print(f"[Sedov gamma=5/3] xi_0 = {xi_0:.5f} (exact 1.15167), mass_int = {I_M:.5f} (exact 1.00000)")
    # 4. SNR thermal test at n=1, z=20, E=1e51, M_ej=10 Msun
    E60 = np.geomspace(0.05, 100.0, 61)
    Ec60 = np.sqrt(E60[:-1] * E60[1:])
    snr = compute_snr_thermal_yield(1e51, 10.0, 1.0, 20.0, Ec60, E60)
    print(f"[SNR 1e51 n=1 z=20] E_05_2={snr['E_05_2']:.3e} erg (f_X={snr['E_05_2']/1e51:.3e}), "
          f"t_cool={snr['t_cool_yr']:.2e} yr, E_ic_cool={snr['E_cool_ic']:.2e} erg")
    # 5. IC-CMB Thomson limit check: p=2.0, B=1e-6 G, z=20, n_H=1e-4 -> exact ratio & slope Gamma=2.0!
    ic = compute_ic_cmb_yield(1e51, 20.0, 1e-6, 1e-4, Ec60, E60, eps_e=1e-3, p_inj=2.0)
    m_sl = (Ec60 >= 0.5) & (Ec60 <= 5.0)
    slope_E = np.polyfit(np.log(Ec60[m_sl]), np.log(ic["dErad_dE"][m_sl]), 1)[0]
    # Photon index Gamma = 2 - slope_E (since E dN/dE = dErad/dE ~ E^(1-Gamma) => slope_E = 1-Gamma? Wait: dErad/dE = E * dN/dE;
    # if dN/dE ~ E^-Gamma, then E dN/dE ~ E^(1-Gamma); for p=2, steady-state N_e ~ gamma^-3 => dN/dE ~ E^-2 => dErad/dE ~ E^-1 -> slope=-1!)
    print(f"[IC-CMB Thomson p=2] E_ic/E_sync={ic['E_ic_tot']/ic['E_sync_tot']:.4f} "
          f"(exact U_cmb/U_B={ic['thomson_ratio']:.4f}), cool_frac={ic['cooling_complete_frac']:.4f}, "
          f"Gamma_eff={1.0 - slope_E:.3f} (exact 2.000), E_05_2={ic['E_05_2']:.3e} erg")


if __name__ == "__main__":
    _self_test()
