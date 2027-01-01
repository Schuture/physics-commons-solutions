"""
Verified cloud-droplet collision-coalescence kernels for PC-005904.

Primary sources implemented and verified:
- Hall (1980), J. Atmos. Sci. 37, 2486-2507 (exact lookup table via libcloudphxx).
- Pinsky, Khain & Shapiro (2001, 2008) Hall-Pinsky 1000 mb gravitational, stratocumulus,
  and cumulonimbus lookup tables (via libcloudphxx).
- Ayala, Rosa & Wang (2008), New J. Phys. 10, 075016, pp. 37-39 & Table 2 (exact turbulent
  geometric kernel: radial relative velocity <|w_r|> and RDF g_12).
- Wang & Grabowski (2009), Atmos. Sci. Lett. 10, 1-8, Table 1, with Seifert et al. (2010) /
  Wyszogrodzki, Grabowski, Wang & Ayala (2013), Atmos. Chem. Phys. 13, 8471-8487, p. 8473
  dissipation-rate interpolation for turbulent collision-efficiency enhancement eta_E.
- Mifsud, Barr, Wood et al. (2026), Atmos. Chem. Phys. 26, 14881-14903 &
  github.com/jbarr444/SDM_GCCN (exact reproduction of Barr's K_Ayala.py and K_Ayala_Hall
  for code-audit comparison).
"""

import os
import math
import numpy as np
import numba as nb

# Physical constants (SI, matching Mifsud et al. ACP 2026 / Barr SDM_GCCN)
RHO_W = 1000.0
RHO_A = 1.2
MU_A = 1.80e-5
NU_A = MU_A / RHO_A  # 1.5e-5 m^2/s
GRAV = 9.81

# Load pre-parsed exact triangular lookup tables (201x202/2 = 20301 entries)
_DIR = os.path.dirname(os.path.abspath(__file__))
_TABLES = np.load(os.path.join(_DIR, "efficiency_tables.npz"))
HALL_TAB = np.ascontiguousarray(_TABLES["hall"], dtype=np.float64)
PINSKY_GRAV_TAB = np.ascontiguousarray(_TABLES["pinsky_grav"], dtype=np.float64)
PINSKY_SC_TAB = np.ascontiguousarray(_TABLES["pinsky_sc"], dtype=np.float64)
PINSKY_CB_TAB = np.ascontiguousarray(_TABLES["pinsky_cb"], dtype=np.float64)

# Wang & Grabowski (2009) Table 1 / Wyszogrodzki et al. (2013) ACP p. 8473 Table 1
# Dimensions: [11 ratios: 0.0..1.0, 2 eps: (100, 400) cm^2/s^3, 7 radii: (10,20,30,40,50,60,100) um]
WG_R0 = np.array([10e-6, 20e-6, 30e-6, 40e-6, 50e-6, 60e-6, 100e-6], dtype=np.float64)
WG_RAT = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0], dtype=np.float64)
WG_ETA_100 = np.ascontiguousarray([
    [1.740, 1.740, 1.773, 1.490, 1.207, 1.207, 1.000],
    [1.460, 1.460, 1.421, 1.245, 1.069, 1.069, 1.000],
    [1.320, 1.320, 1.245, 1.123, 1.000, 1.000, 1.000],
    [1.250, 1.250, 1.148, 1.087, 1.025, 1.025, 1.000],
    [1.186, 1.186, 1.066, 1.060, 1.056, 1.056, 1.000],
    [1.045, 1.045, 1.000, 1.014, 1.028, 1.028, 1.000],
    [1.070, 1.070, 1.030, 1.038, 1.046, 1.046, 1.000],
    [1.000, 1.000, 1.054, 1.042, 1.029, 1.029, 1.000],
    [1.223, 1.223, 1.117, 1.069, 1.021, 1.021, 1.000],
    [1.570, 1.570, 1.244, 1.166, 1.088, 1.088, 1.000],
    [20.30, 20.30, 14.60, 8.610, 2.600, 2.600, 1.000],
], dtype=np.float64)
WG_ETA_400 = np.ascontiguousarray([
    [4.976, 4.976, 3.593, 2.519, 1.445, 1.445, 1.000],
    [2.984, 2.984, 2.181, 1.691, 1.201, 1.201, 1.000],
    [1.988, 1.988, 1.475, 1.313, 1.150, 1.150, 1.000],
    [1.490, 1.490, 1.187, 1.156, 1.126, 1.126, 1.000],
    [1.249, 1.249, 1.088, 1.090, 1.092, 1.092, 1.000],
    [1.139, 1.139, 1.130, 1.091, 1.051, 1.051, 1.000],
    [1.220, 1.220, 1.190, 1.138, 1.086, 1.086, 1.000],
    [1.325, 1.325, 1.267, 1.165, 1.063, 1.063, 1.000],
    [1.716, 1.716, 1.345, 1.223, 1.100, 1.100, 1.000],
    [3.788, 3.788, 1.501, 1.311, 1.120, 1.120, 1.000],
    [36.52, 36.52, 19.16, 22.80, 26.00, 26.00, 1.000],
], dtype=np.float64)

# Kernel mode integer codes for Numba dispatch
MODE_GRAV_HALL = 0
MODE_GRAV_BARR = 1
MODE_TURB_BARR = 2            # Barr's published K_Ayala.py + E_Barr + (10<r<60um) cutoff
MODE_TURB_AYALA_HALL = 3      # Corrected Ayala (2008) geometric * exact Hall (1980)
MODE_TURB_FULL_WG = 4         # Corrected Ayala (2008) * exact Hall (1980) * WG09 eta_E (linear eps)
MODE_TURB_FULL_WG_SQRT = 5    # Corrected Ayala (2008) * exact Hall (1980) * WG09 eta_E (sqrt eps)
MODE_TURB_AYALA_BARR_FIT = 6  # Corrected Ayala (2008) * E_Barr (no 10um cutoff) - audit step
MODE_TURB_PINSKY_SC = 7       # Corrected Ayala (2008) * Hall-Pinsky Stratocumulus E_c
MODE_TURB_PINSKY_CB = 8       # Corrected Ayala (2008) * Hall-Pinsky Cumulonimbus E_c
MODE_GRAV_PINSKY = 9          # Gravitational * Hall-Pinsky 1000mb grav E_c
# Equal-size (a2/a1 in (0.9, 1.0]) sensitivity modes for WG09 Table 1
MODE_TURB_WG_CAP09 = 10       # WG09 with a2/a1=1.0 row replaced by a2/a1=0.9 row (linear eps)
MODE_TURB_WG_SQRT_CAP09 = 11  # WG09 with a2/a1=1.0 row replaced by a2/a1=0.9 row (sqrt eps)
MODE_TURB_WG_LOG_09_10 = 12   # WG09 with log-linear (geometric) interp on a2/a1 in [0.9, 1.0]
MODE_TURB_WG_NARROW95 = 13    # WG09 holding 0.9 row flat to 0.95, ramping linearly over [0.95, 1.0]
MODE_TURB_WG_NARROW98 = 14    # WG09 holding 0.9 row flat to 0.98, ramping linearly over [0.98, 1.0]
# Native libcloudphxx gravitational-sweep Pinsky modes & continuous equal-size blend modes
MODE_GRAV_PINSKY_SC = 15      # Gravitational sweep * Hall-Pinsky Stratocumulus E_c (native libcloudphxx)
MODE_GRAV_PINSKY_CB = 16      # Gravitational sweep * Hall-Pinsky Cumulonimbus E_c (native libcloudphxx)
MODE_TURB_WG_BLEND10 = 17     # WG09 with a2/a1=1.0 row blended 10% from 0.9 row to 1.0 row
MODE_TURB_WG_BLEND25 = 18     # WG09 with a2/a1=1.0 row blended 25% from 0.9 row to 1.0 row
MODE_TURB_WG_BLEND50 = 19     # WG09 with a2/a1=1.0 row blended 50% from 0.9 row to 1.0 row
MODE_TURB_WG_BLEND75 = 20     # WG09 with a2/a1=1.0 row blended 75% from 0.9 row to 1.0 row


@nb.njit(cache=True)
def v_terminal(r):
    """Khvorostyanov-Curry / Beard terminal fall speed (m/s), matching Barr SDM_GCCN."""
    if r <= 0.0:
        return 0.0
    c1 = 0.0902
    d0 = 9.06
    D = 2.0 * r
    X = 4.0 * RHO_W * GRAV * D**3 / (3.0 * RHO_A * NU_A**2)
    if X <= 0.0:
        return 0.0
    sqrt_X = math.sqrt(X)
    term1 = 1.0 + c1 * sqrt_X
    sqrt_term1 = math.sqrt(term1)
    b = 0.5 * c1 * sqrt_X / (sqrt_term1 - 1.0) / sqrt_term1
    a = (d0**2 / 4.0) * (sqrt_term1 - 1.0)**2 / (X**b)
    return a * NU_A**(1.0 - 2.0 * b) * (4.0 / 3.0 * GRAV * (RHO_W / RHO_A - 1.0))**b * D**(3.0 * b - 1.0)


@nb.njit(cache=True)
def tau_ayala_sn(r):
    """Converged Schiller-Naumann relaxation time tau_p (s), Ayala et al. (2008) Table 2."""
    if r <= 0.0:
        return 0.0
    t_st = 2.0 / 9.0 * (RHO_W / RHO_A) * r * r / NU_A
    t = t_st
    for _ in range(25):
        Rep = 2.0 * r * (t * GRAV) / NU_A
        t_new = t_st / (1.0 + 0.15 * Rep**0.687)
        if abs(t_new - t) <= 1e-13 * t:
            return t_new
        t = t_new
    return t


@nb.njit(cache=True)
def _kidx(x):
    if x <= 100:
        return x
    return 100 + (x - 100) // 10


@nb.njit(cache=True)
def _kvec(i, j):
    if i >= j:
        return (i * (i + 1)) // 2 + j
    return (j * (j + 1)) // 2 + i


@nb.njit(cache=True)
def interp_eff_table(r1_m, r2_m, tab):
    """Bilinear interpolation on exact libcloudphxx Hall / Hall-Pinsky table."""
    r1 = r1_m * 1e6
    r2 = r2_m * 1e6
    if r1 >= 1100.0:
        r1 = 1099.999
    if r2 >= 1100.0:
        r2 = 1099.999
    if r1 < 0.0:
        r1 = 0.0
    if r2 < 0.0:
        r2 = 0.0

    if r1 >= 100.0:
        x0 = int(math.floor(r1 / 10.0)) * 10
        dx = 10
    else:
        x0 = int(math.floor(r1))
        dx = 1
    if r2 >= 100.0:
        y0 = int(math.floor(r2 / 10.0)) * 10
        dy = 10
    else:
        y0 = int(math.floor(r2))
        dy = 1

    x1 = x0 + dx
    y1 = y0 + dy
    ix0 = _kidx(x0)
    ix1 = _kidx(x1)
    iy0 = _kidx(y0)
    iy1 = _kidx(y1)

    w0 = r1 - x0
    w1 = x1 - r1
    w2 = r2 - y0
    w3 = y1 - r2

    e00 = tab[_kvec(ix0, iy0)]
    e10 = tab[_kvec(ix1, iy0)]
    e01 = tab[_kvec(ix0, iy1)]
    e11 = tab[_kvec(ix1, iy1)]
    return (e00 * w1 * w3 + e10 * w0 * w3 + e01 * w1 * w2 + e11 * w0 * w2) / (dx * dy)


@nb.njit(cache=True)
def eff_barr_fit(r1, r2):
    """Barr (2026) smooth analytical Hall approximation from SDM_GCCN.py."""
    R = r1 if r1 >= r2 else r2
    r = r2 if r1 >= r2 else r1
    R_eff = R if R > 1e-9 else 1e-9
    r_eff = r if r > 1e-9 else 1e-9
    return 1.0 / ((1.0 + (30.6e-6 / R_eff)**5) * (1.0 + (6.27e-6 / r_eff)**4))


@nb.njit(cache=True)
def _bilinear_wg(R, ratio, eta_mat, eq_variant=0, eq_blend=1.0):
    """
    Bilinear interpolation in (R, r/R) on Wang & Grabowski (2009) Table 1.
    eq_variant controls treatment of the jump between a2/a1 = 0.9 and 1.0:
      0: standard linear interpolation across [0.9, 1.0] (with row 1.0 blended by eq_blend in [0, 1])
      1: cap09 — replace a2/a1 = 1.0 row with a2/a1 = 0.9 row (clamp ratio <= 0.9)
      2: log_09_10 — geometric (log-linear) interpolation across [0.9, 1.0], linear elsewhere
      3: narrow95 — hold 0.9 row flat across [0.9, 0.95], ramp linearly over [0.95, 1.0]
      4: narrow98 — hold 0.9 row flat across [0.9, 0.98], ramp linearly over [0.98, 1.0]
    """
    if R >= 100e-6:
        return 1.0
    if ratio < 0.0:
        ratio = 0.0
    elif ratio > 1.0:
        ratio = 1.0

    if eq_variant == 1 and ratio > 0.9:
        ratio = 0.9
    elif eq_variant == 3 and ratio > 0.9:
        if ratio <= 0.95:
            ratio = 0.9
        else:
            ratio = 0.9 + 0.1 * (ratio - 0.95) / 0.05
    elif eq_variant == 4 and ratio > 0.9:
        if ratio <= 0.98:
            ratio = 0.9
        else:
            ratio = 0.9 + 0.1 * (ratio - 0.98) / 0.02

    # Ratio index in [0..10]
    rf = ratio * 10.0
    ir = int(math.floor(rf))
    if ir >= 10:
        ir = 9
    fr = rf - ir

    use_log = (eq_variant == 2 and ir == 9)

    if R <= 10e-6:
        v0 = eta_mat[ir, 0]
        v1 = eta_mat[ir + 1, 0]
        if ir == 9 and eq_blend < 1.0:
            v1 = v0 + eq_blend * (v1 - v0)
        if use_log:
            return math.exp(math.log(v0) * (1.0 - fr) + math.log(v1) * fr)
        return v0 * (1.0 - fr) + v1 * fr

    # Radius index in WG_R0
    iR = 0
    for k in range(6):
        if R >= WG_R0[k]:
            iR = k
    fR = (R - WG_R0[iR]) / (WG_R0[iR + 1] - WG_R0[iR])

    v00 = eta_mat[ir, iR]
    v10 = eta_mat[ir + 1, iR]
    v01 = eta_mat[ir, iR + 1]
    v11 = eta_mat[ir + 1, iR + 1]
    if ir == 9 and eq_blend < 1.0:
        v10 = v00 + eq_blend * (v10 - v00)
        v11 = v01 + eq_blend * (v11 - v01)
    if use_log:
        r0 = math.exp(math.log(v00) * (1.0 - fr) + math.log(v10) * fr)
        r1 = math.exp(math.log(v01) * (1.0 - fr) + math.log(v11) * fr)
        return r0 * (1.0 - fR) + r1 * fR
    return (v00 * (1.0 - fr) + v10 * fr) * (1.0 - fR) + (v01 * (1.0 - fr) + v11 * fr) * fR


@nb.njit(cache=True)
def eta_E_wg(r1, r2, eps, sqrt_scaling=False, eq_variant=0, eq_blend=1.0):
    """
    Turbulent collision-efficiency enhancement factor eta_E(r1, r2, eps) from
    Wang & Grabowski (2009) Table 1 & Wyszogrodzki et al. (2013) ACP p. 8473.
    eps is in SI units (m^2/s^3): 100 cm^2/s^3 = 0.01 m^2/s^3, 400 cm^2/s^3 = 0.04 m^2/s^3.
    If sqrt_scaling=True, interpolates for 0 <= eps <= 0.01 as (eps/0.01)^0.5 (shear-rate scaling).
    """
    if eps <= 0.0:
        return 1.0
    R = r1 if r1 >= r2 else r2
    r = r2 if r1 >= r2 else r1
    if R <= 0.0 or R >= 100e-6:
        return 1.0
    ratio = r / R

    e100 = _bilinear_wg(R, ratio, WG_ETA_100, eq_variant, eq_blend)
    if eps <= 0.01:
        frac = math.sqrt(eps / 0.01) if sqrt_scaling else (eps / 0.01)
        return 1.0 + (e100 - 1.0) * frac

    e400 = _bilinear_wg(R, ratio, WG_ETA_400, eq_variant, eq_blend)
    eps_cap = eps if eps <= 0.06 else 0.06
    return e100 + (e400 - e100) * (eps_cap - 0.01) / (0.04 - 0.01)


@nb.njit(cache=True)
def _phi_raw(tau_R, tau_r, c, e):
    vr = tau_r * GRAV
    vR = tau_R * GRAV
    a_r = 1.0 / tau_r + 1.0 / c
    a_R = 1.0 / tau_R + 1.0 / c
    x_r = vr / e
    x_R = vR / e
    eps_pole = x_r - a_r
    D = (vR - vr) / e + 1.0 / tau_R + 1.0 / tau_r
    t1 = (1.0 / eps_pole - 1.0 / (x_R + a_R)) * (vR - vr) / (2.0 * e * D * D)
    denom2 = 1.0 / tau_R - 1.0 / c + a_r * (vR / vr)
    t2 = (4.0 / (x_r * x_r - a_r * a_r) - 1.0 / ((x_r + a_r)**2) - 1.0 / (eps_pole * eps_pole)) * vr / (2.0 * e * denom2)
    t3 = (2.0 * e / (x_R + a_R) - 2.0 * e / eps_pole - vR / ((x_R + a_R)**2) + vr / (eps_pole * eps_pole)) / (2.0 * e * D)
    return t1 + t2 + t3


@nb.njit(cache=True)
def _phi_safe(tau_R, tau_r, c, e):
    """Exact Ayala (2008) p.38 Phi(c, e) with removable-pole regularization."""
    vr = tau_r * GRAV
    a_r = 1.0 / tau_r + 1.0 / c
    x_r = vr / e
    if abs(x_r - a_r) < 1e-4 * (x_r + a_r):
        return 0.5 * (_phi_raw(tau_R, tau_r, c, e * 1.001) + _phi_raw(tau_R, tau_r, c, e * 0.999))
    return _phi_raw(tau_R, tau_r, c, e)


@nb.njit(cache=True)
def _psi_exact(tau_r, c, e):
    s = 1.0 / tau_r + 1.0 / c + tau_r * GRAV / e
    return 1.0 / s - tau_r * GRAV / (2.0 * e * s * s)


@nb.njit(cache=True)
def ayala_geom_exact(r1, r2, eps, R_l=75.0):
    """
    Exact Ayala, Rosa & Wang (2008) NJP 10, 075016 (pp. 37-39 & Table 2)
    turbulent geometric collision kernel K^tg = 2*pi*(r1+r2)^2 * <|w_r|> * g_12.
    Uses tau_p = v_terminal(r)/g so that K^tg(eps -> 0) == pi*(r1+r2)^2*|v_t(r1)-v_t(r2)|
    exactly for all droplet sizes without artificial radius cutoffs.
    """
    R = r1 if r1 >= r2 else r2
    r = r2 if r1 >= r2 else r1
    Rsum = R + r
    if r <= 0.0:
        return 0.0
    vR = v_terminal(R)
    vr = v_terminal(r)
    dv = abs(vR - vr)
    if eps <= 0.0:
        return math.pi * Rsum * Rsum * dv

    tau_R = vR / GRAV
    tau_r = vr / GRAV
    if tau_r <= 0.0:
        return math.pi * Rsum * Rsum * dv

    v_k = (NU_A * eps)**0.25
    tau_k = math.sqrt(NU_A / eps)
    eta = (NU_A**3 / eps)**0.25
    up = math.sqrt(R_l) / (15.0**0.25) * v_k
    T_L = up * up / eps
    L_e = 0.5 * up**3 / eps
    a_o = (11.0 + 7.0 * R_l) / (205.0 + R_l)
    tau_T = math.sqrt(2.0 * R_l / (math.sqrt(15.0) * a_o)) * tau_k
    lam = up * math.sqrt(15.0 * NU_A / eps)

    z = tau_T / T_L
    beta = math.sqrt(2.0) * lam / L_e
    tz = math.sqrt(max(1e-12, 1.0 - 2.0 * z * z))
    b1 = (1.0 + tz) / (2.0 * tz)
    b2 = (1.0 - tz) / (2.0 * tz)
    c1 = (1.0 + tz) * T_L * 0.5
    c2 = (1.0 - tz) * T_L * 0.5

    tb = math.sqrt(max(1e-12, 1.0 - 2.0 * beta * beta))
    d1 = (1.0 + tb) / (2.0 * tb)
    d2 = (1.0 - tb) / (2.0 * tb)
    e1 = (1.0 + tb) * L_e * 0.5
    e2 = (1.0 - tb) * L_e * 0.5

    t1 = (up * up / tau_r) * (
        b1 * d1 * _psi_exact(tau_r, c1, e1) - b1 * d2 * _psi_exact(tau_r, c1, e2)
        - b2 * d1 * _psi_exact(tau_r, c2, e1) + b2 * d2 * _psi_exact(tau_r, c2, e2)
    )
    t2 = (up * up / tau_R) * (
        b1 * d1 * _psi_exact(tau_R, c1, e1) - b1 * d2 * _psi_exact(tau_R, c1, e2)
        - b2 * d1 * _psi_exact(tau_R, c2, e1) + b2 * d2 * _psi_exact(tau_R, c2, e2)
    )
    f2 = (0.5 / tb) * (
        (1.0 + tb) * math.exp(-2.0 * Rsum / ((1.0 + tb) * L_e))
        - (1.0 - tb) * math.exp(-2.0 * Rsum / ((1.0 - tb) * L_e))
    )
    t3 = (up * up * f2 / (tau_r * tau_R)) * (
        b1 * d1 * _phi_safe(tau_R, tau_r, c1, e1) - b1 * d2 * _phi_safe(tau_R, tau_r, c1, e2)
        - b2 * d1 * _phi_safe(tau_R, tau_r, c2, e1) + b2 * d2 * _phi_safe(tau_R, tau_r, c2, e2)
    )
    sig2 = t1 + t2 - 2.0 * t3
    if sig2 < 0.0:
        sig2 = 0.0
    # Add Saffman-Turner shear contribution for nearly identical droplets (Ayala 2008 Eq. 6)
    # Note: Ayala's sigma^2 is the accelerative+differential-inertia term; for very small identical
    # droplets (St << 1), Saffman-Turner shear variance is (1/15)*(eps/nu)*Rsum^2.
    # For consistency with Ayala (2008) p.37 & Wang et al. (2008), include (1/15)*(eps/nu)*Rsum^2?
    # Wait: Ayala (2008) Eq. 20 already includes f2(Rsum) which gives shear variance for St->0!
    sig = math.sqrt(sig2)
    if sig < 1e-15:
        wr = 0.5 * dv
    else:
        b = dv / (sig * math.sqrt(2.0))
        if b < 1e-6:
            fb = 1.0 + b * b / 3.0
        elif b > 20.0:
            fb = 0.5 * math.sqrt(math.pi) * (b + 0.5 / b)
        else:
            fb = 0.5 * math.sqrt(math.pi) * (b + 0.5 / b) * math.erf(b) + 0.5 * math.exp(-b * b)
        wr = math.sqrt(2.0 / math.pi) * sig * fb

    # RDF g_12 at contact (Ayala et al. 2008 pp. 38-39)
    a_og = a_o + (math.pi / 8.0) * (GRAV * tau_k / v_k)**2
    F = 20.115 * math.sqrt(a_og / R_l)
    St_R = tau_R / tau_k
    St_r = tau_r / tau_k
    St = St_R if St_R >= St_r else St_r
    y_St = -0.1988 * St**4 + 1.5275 * St**3 - 4.2942 * St**2 + 5.3406 * St
    if y_St < 0.0:
        y_St = 0.0
    f3 = 0.1886 * math.exp(20.306 / R_l)
    C1 = y_St / ((GRAV * tau_k / v_k)**f3)
    rc2 = (eta * eta) * abs(St_R - St_r) * F
    g12 = ((eta * eta + rc2) / (Rsum * Rsum + rc2))**(0.5 * C1)
    return 2.0 * math.pi * Rsum * Rsum * wr * g12


@nb.njit(cache=True)
def _barr_tau(r):
    """Exact reproduction of Barr's K_Ayala.py tau(r) including spurious *g in tau_stokes."""
    t = 2.0 / 9.0 * RHO_W / RHO_A * r * r * GRAV / NU_A
    for _ in range(4):
        Rep = 2.0 * r * t * GRAV / NU_A
        t = 2.0 / 9.0 * RHO_W / RHO_A * r * r / NU_A / (1.0 + 0.15 * Rep**0.687)
    return t


@nb.njit(cache=True)
def ayala_geom_barr(r1, r2, eps, R_l=75.0):
    """Exact reproduction of Barr's published K_Ayala.py (for ACP 2026 audit)."""
    R = r1 if r1 >= r2 else r2
    r = r2 if r1 >= r2 else r1
    Rsum = R + r
    if eps <= 0.0:
        return math.pi * Rsum * Rsum * abs(v_terminal(R) - v_terminal(r))
    tau_R = _barr_tau(R)
    tau_r = _barr_tau(r)

    v_k = (NU_A * eps)**0.25
    tau_k = math.sqrt(NU_A / eps)
    eta = (NU_A**3 / eps)**0.25
    up = math.sqrt(R_l) / (15.0**0.25) * v_k
    T_L = up * up / eps
    L_e = 0.5 * up**3 / eps
    a_o = (11.0 + 7.0 * R_l) / (205.0 + R_l)
    tau_T = math.sqrt(2.0 * R_l / (math.sqrt(15.0) * a_o)) * v_k  # Barr Bug 1: v_k instead of tau_k
    lam = up * math.sqrt(15.0 * NU_A / eps)

    z = tau_T / T_L
    beta = math.sqrt(2.0) * lam / L_e
    tz = math.sqrt(max(1e-12, 1.0 - 2.0 * z * z))
    b1 = (1.0 + tz) / (2.0 * tz)
    b2 = (1.0 - tz) / (2.0 * tz)
    c1 = (1.0 + tz) * T_L * 0.5
    c2 = (1.0 - tz) * T_L * 0.5
    tb = math.sqrt(max(1e-12, 1.0 - 2.0 * beta * beta))
    d1 = (1.0 + tb) / (2.0 * tb)
    d2 = (1.0 - tb) / (2.0 * tb)
    e1 = (1.0 + tb) * L_e * 0.5
    e2 = (1.0 - tb) * L_e * 0.5

    t1 = (up * up / tau_r) * (
        b1 * d1 * _psi_exact(tau_r, c1, e1) - b1 * d2 * _psi_exact(tau_r, c1, e2)
        - b2 * d1 * _psi_exact(tau_r, c2, e1) + b2 * d2 * _psi_exact(tau_r, c2, e2)
    )
    t2 = (up * up / tau_R) * (
        b1 * d1 * _psi_exact(tau_R, c1, e1) - b1 * d2 * _psi_exact(tau_R, c1, e2)
        - b2 * d1 * _psi_exact(tau_R, c2, e1) + b2 * d2 * _psi_exact(tau_R, c2, e2)
    )
    f2 = (0.5 / tb) * (
        (1.0 + tb) * math.exp(-2.0 * Rsum / ((1.0 + tb) * L_e))
        - (1.0 - tb) * math.exp(-2.0 * Rsum / ((1.0 - tb) * L_e))
    )
    t3 = (up * up * f2 / (tau_r * tau_R)) * (
        b1 * d1 * _phi_safe(tau_R, tau_r, c1, e1) - b1 * d2 * _phi_safe(tau_R, tau_r, c1, e2)
        - b2 * d1 * _phi_safe(tau_R, tau_r, c2, e1) + b2 * d2 * _phi_safe(tau_R, tau_r, c2, e2)
    )
    sig2 = max(0.0, t1 + t2 - 2.0 * t3)
    wr = math.sqrt(2.0 / math.pi) * math.sqrt(sig2 + (math.pi / 8.0) * ((tau_R - tau_r) * GRAV)**2)

    a_og = a_o + (math.pi / 8.0) * (GRAV * tau_k / v_k)**2
    F = 20.115 * math.sqrt(a_og / R_l)
    St_R = tau_R / tau_k
    St_r = tau_r / tau_k
    St = St_R if St_R >= St_r else St_r
    # Barr Bug 2: missing parens on y(St) & missing max(0, ...) clamp
    C1 = -0.1988 * St**4 + 1.5275 * St**3 - 4.2942 * St**2 + 5.3406 * St / ((GRAV * tau_k / v_k)**(0.1886 * math.exp(20.306 / R_l)))
    # Barr Bug 3: eta inside sqrt
    rc = math.sqrt(eta * abs(St_R - St_r) * F)
    g12 = ((eta * eta + rc * rc) / (Rsum * Rsum + rc * rc))**(0.5 * C1)
    return 2.0 * math.pi * Rsum * Rsum * wr * g12


@nb.njit(cache=True)
def collection_kernel(r1, r2, mode, eps, R_l, hall_tab, pg_tab, psc_tab, pcb_tab):
    """Unified verified collection kernel K(r1, r2) in m^3/s."""
    if r1 <= 0.0 or r2 <= 0.0:
        return 0.0
    if mode == MODE_GRAV_HALL:
        E = interp_eff_table(r1, r2, hall_tab)
        return math.pi * E * (r1 + r2)**2 * abs(v_terminal(r1) - v_terminal(r2))
    elif mode == MODE_GRAV_BARR:
        E = eff_barr_fit(r1, r2)
        return math.pi * E * (r1 + r2)**2 * abs(v_terminal(r1) - v_terminal(r2))
    elif mode == MODE_TURB_BARR:
        E = eff_barr_fit(r1, r2)
        if eps > 0.0 and r1 > 1e-5 and r2 > 1e-5 and r1 < 6e-5 and r2 < 6e-5:
            return E * ayala_geom_barr(r1, r2, eps, R_l)
        return math.pi * E * (r1 + r2)**2 * abs(v_terminal(r1) - v_terminal(r2))
    elif mode == MODE_TURB_AYALA_BARR_FIT:
        E = eff_barr_fit(r1, r2)
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_AYALA_HALL:
        E = interp_eff_table(r1, r2, hall_tab)
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_FULL_WG:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, False, 0)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_FULL_WG_SQRT:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, True, 0)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_WG_CAP09:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, False, 1)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_WG_SQRT_CAP09:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, True, 1)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_WG_LOG_09_10:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, False, 2)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_WG_NARROW95:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, False, 3)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_WG_NARROW98:
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, False, 4)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_PINSKY_SC:
        E = interp_eff_table(r1, r2, psc_tab)
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_TURB_PINSKY_CB:
        E = interp_eff_table(r1, r2, pcb_tab)
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    elif mode == MODE_GRAV_PINSKY:
        E = interp_eff_table(r1, r2, pg_tab)
        return math.pi * E * (r1 + r2)**2 * abs(v_terminal(r1) - v_terminal(r2))
    elif mode == MODE_GRAV_PINSKY_SC:
        E = interp_eff_table(r1, r2, psc_tab)
        return math.pi * E * (r1 + r2)**2 * abs(v_terminal(r1) - v_terminal(r2))
    elif mode == MODE_GRAV_PINSKY_CB:
        E = interp_eff_table(r1, r2, pcb_tab)
        return math.pi * E * (r1 + r2)**2 * abs(v_terminal(r1) - v_terminal(r2))
    elif mode >= MODE_TURB_WG_BLEND10 and mode <= MODE_TURB_WG_BLEND75:
        if mode == MODE_TURB_WG_BLEND10:
            bl = 0.10
        elif mode == MODE_TURB_WG_BLEND25:
            bl = 0.25
        elif mode == MODE_TURB_WG_BLEND50:
            bl = 0.50
        else:
            bl = 0.75
        Eg = interp_eff_table(r1, r2, hall_tab)
        if Eg >= 1.0:
            E = Eg
        else:
            E = Eg * eta_E_wg(r1, r2, eps, False, 0, bl)
            if E > 1.0:
                E = 1.0
        return E * ayala_geom_exact(r1, r2, eps, R_l)
    return 0.0


def build_kernel_matrix(radii_m, mode, eps, R_l=75.0):
    """Precompute symmetric N x N collision kernel matrix (m^3/s) for Bin-SCE."""
    n = len(radii_m)
    K = np.zeros((n, n), dtype=np.float64)
    _fill_kernel_matrix(radii_m, K, mode, eps, R_l, HALL_TAB, PINSKY_GRAV_TAB, PINSKY_SC_TAB, PINSKY_CB_TAB)
    return K


@nb.njit(cache=True)
def _fill_kernel_matrix(radii_m, K, mode, eps, R_l, hall_tab, pg_tab, psc_tab, pcb_tab):
    n = len(radii_m)
    for i in range(n):
        for j in range(i, n):
            val = collection_kernel(radii_m[i], radii_m[j], mode, eps, R_l, hall_tab, pg_tab, psc_tab, pcb_tab)
            K[i, j] = val
            K[j, i] = val


def build_kernel_lut(mode, eps, R_l=75.0, n_lut=256, r_min_m=0.3e-6, r_max_m=2000e-6):
    """Build 2D log-radius lookup table for O(1) bilinear kernel evaluation in SDM."""
    ln_r = np.linspace(math.log(r_min_m), math.log(r_max_m), n_lut)
    radii_m = np.exp(ln_r)
    lut = build_kernel_matrix(radii_m, mode, eps, R_l)
    return lut, float(ln_r[0]), float(1.0 / (ln_r[1] - ln_r[0]))


@nb.njit(cache=True)
def lookup_kernel_lut(r1, r2, lut, ln_r0, inv_dln):
    """Fast bilinear lookup in precomputed symmetric log-radius kernel table."""
    n = lut.shape[0]
    if r1 <= 0.0 or r2 <= 0.0:
        return 0.0
    p1 = (math.log(r1) - ln_r0) * inv_dln
    p2 = (math.log(r2) - ln_r0) * inv_dln
    if p1 < 0.0:
        p1 = 0.0
    elif p1 >= n - 1.0:
        p1 = n - 1.000001
    if p2 < 0.0:
        p2 = 0.0
    elif p2 >= n - 1.0:
        p2 = n - 1.000001
    i = int(math.floor(p1))
    j = int(math.floor(p2))
    f1 = p1 - i
    f2 = p2 - j
    return (
        lut[i, j] * (1.0 - f1) * (1.0 - f2)
        + lut[i + 1, j] * f1 * (1.0 - f2)
        + lut[i, j + 1] * (1.0 - f1) * f2
        + lut[i + 1, j + 1] * f1 * f2
    )
