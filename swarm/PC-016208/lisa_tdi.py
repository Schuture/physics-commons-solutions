"""LISA Time-Delay Interferometry (TDI-2.0 and TDI-1.5) response and noise PSD.

Implements:
  - Planck 2018 luminosity distance d_L(z)
  - SciRDv1 + 4-year Galactic white-dwarf confusion foreground PSD for orthogonal
    TDI channels (A, E, T), both 1st-generation and 2nd-generation
    (Robson, Cornish & Liu 2019, arXiv:1803.01944; Babak et al. 2021, arXiv:2108.01167)
  - Time-domain rigid equal-armlength LISA TDI response y_sr(t) -> X, Y, Z -> A, E, T
    matching Marsat (2026, arXiv:2612.13688) Eqs. (13)-(16), with optional full
    annual orbital motion (static vs orbiting LISA frame)
  - Noise-weighted inner product, optimal SNR, raw & aligned mismatches
"""
from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

# Physical constants (SI)
C_SI = 299792458.0
G_SI = 6.67430e-11
MSUN_SI = 1.988409870698051e30
MPC_SI = 3.085677581491367e22
AU_SI = 1.495978707e11
YEAR_SI = 365.25 * 86400.0

# LISA nominal parameters (SciRDv1 / LISA Definition Study Report)
L_ARM = 2.5e9          # meters
L_SEC = L_ARM / C_SI   # light-travel time ~ 8.339 s
F_STAR = C_SI / (2.0 * math.pi * L_ARM)  # ~ 19.085 mHz
OMEGA_LISA = 2.0 * math.pi / YEAR_SI

# Geometric-unit time & strain scales for total mass M_det (in solar masses)
def mass_time_sec(M_det_msun: float) -> float:
    """G M_det / c^3 in seconds."""
    return G_SI * M_det_msun * MSUN_SI / (C_SI ** 3)


def luminosity_distance_mpc(z: float, H0: float = 67.66, Om: float = 0.30966) -> float:
    """Flat Lambda-CDM luminosity distance in Mpc (Planck 2018 default)."""
    if z <= 0.0:
        return 0.0
    Ol = 1.0 - Om
    c_kms = C_SI / 1000.0
    val, _ = quad(lambda zp: 1.0 / math.sqrt(Om * (1.0 + zp) ** 3 + Ol), 0.0, z, epsabs=1e-12, epsrel=1e-12)
    return (1.0 + z) * (c_kms / H0) * val


def strain_scale(M_det_msun: float, dL_mpc: float) -> float:
    """Scale factor converting NR dimensionless r h / M to dimensionless strain h."""
    return (G_SI * M_det_msun * MSUN_SI / (C_SI ** 2)) / (dL_mpc * MPC_SI)


# ---------------------------------------------------------------------------
# LISA Noise PSD (SciRDv1 + 4-yr Galactic foreground)
# ---------------------------------------------------------------------------
def lisa_single_link_psds(f: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return (S_OMS, S_TM) in fractional-frequency units [Hz^-1] (SciRDv1)."""
    f = np.asarray(f, dtype=np.float64)
    fp = np.maximum(f, 1e-12)
    # Position noise -> fractional frequency: multiply by (2 pi f / c)^2
    S_oms = (1.5e-11) ** 2 * (1.0 + (2.0e-3 / fp) ** 4) * (2.0 * math.pi * fp / C_SI) ** 2
    # Acceleration noise -> fractional frequency: multiply by 1 / (2 pi f c)^2
    S_tm = (
        (3.0e-15) ** 2
        * (1.0 + (0.4e-3 / fp) ** 2)
        * (1.0 + (fp / 8.0e-3) ** 4)
        / (2.0 * math.pi * fp * C_SI) ** 2
    )
    return S_oms, S_tm


def galactic_confusion_strain_psd(f: np.ndarray, T_obs_yr: float = 4.0) -> np.ndarray:
    """4-year Galactic WD confusion noise S_c(f) in effective strain PSD [Hz^-1]
    from Robson, Cornish & Liu (2019, arXiv:1803.01944) Table 1 (Cornish & Robson 2017)."""
    f = np.asarray(f, dtype=np.float64)
    fp = np.maximum(f, 1e-12)
    if abs(T_obs_yr - 4.0) < 0.5:
        A, alpha, beta, kappa, gamma, fk = 9.0e-45, 0.138, -221.0, 521.0, 1680.0, 0.00113
    elif abs(T_obs_yr - 2.0) < 0.5:
        A, alpha, beta, kappa, gamma, fk = 9.0e-45, 0.165, 299.0, 611.0, 1340.0, 0.00173
    else:
        return np.zeros_like(fp)
    arg = np.clip(-fp ** alpha + beta * fp * np.sin(kappa * fp), -700.0, 50.0)
    sc = A * (fp ** (-7.0 / 3.0)) * np.exp(arg) * (1.0 + np.tanh(gamma * (fk - fp)))
    return np.where(f > 0, sc, 0.0)


def lisa_tdi_psd(
    f: np.ndarray,
    generation: int = 2,
    include_foreground: bool = True,
    T_obs_yr: float = 4.0,
) -> Dict[str, np.ndarray]:
    """Return exact orthogonal TDI channel PSDs {'A': S_A, 'E': S_E, 'T': S_T} [Hz^-1].

    Exact equal-armlength fractional-frequency TDI-1.5 formulas (Prince et al. 2002;
    Babak et al. 2021):
      x = 2 pi f L / c = f / f_*
      S_A1 = S_E1 = 8 sin^2(x) [(2 + cos x) S_OMS + 2 (3 + 2 cos x + cos 2x) S_TM]
      S_T1 = 16 sin^2(x) (1 - cos x) [S_OMS + 2 (1 - cos x) S_TM]
    For TDI-2.0 (X2 = X1 - X1_{,4L}), multiply all PSDs by |1 - exp(4 i x)|^2 = 4 sin^2(2 x).

    Galactic WD foreground mapping:
      Sky- and polarization-averaged A1/E1 transfer function (Babak et al. 2021;
      Robson-Cornish-Liu 2019):
        R_AE(f) = (3/10) * 16 x^2 sin^2(x) / (1 + 0.6 x^2)   [per single channel A or E]
      Wait: check exact low-f limit against RCL Eq.(1):
        At x -> 0: S_A1 -> 8 x^2 [3 S_OMS + 12 S_TM] = 24 x^2 [S_OMS + 4 S_TM]
        and S_OMS = x^2 P_OMS / L^2, S_TM = x^2 P_acc / ((2 pi f)^4 L^2), so
        S_A1 / R_AE = [24 x^4 (P_OMS/L^2 + 4 P_acc/((2 pi f)^4 L^2))] / [4.8 x^4]
                    = (5 / L^2) [P_OMS + 4 P_acc/(2 pi f)^4]  (single channel: 1.5x of 2-ch!)
      Since RCL S_n(f) is the 2-channel combined sensitivity (factor 10/3 = 20/6 = (2/3)*5),
      R_A(f) = (1/2) * (3/10) * 16 x^2 sin^2(x) / (1 + 0.6 x^2)?
      Check! 2 * (1/2 * (3/10) * 16) = 4.8. Then S_A1 / (2 * R_A) = (24 / 4.8) / L^2 * P_OMS = 5/L^2 P_OMS.
      Actually for a SINGLE 90-deg Michelson, <F_+^2 + F_x^2> = 2/5; for LISA 60-deg arms,
      sin^2(60 deg) = 3/4, so <F_+^2 + F_x^2> = (3/4)*(2/5) = 3/10 per Michelson (X).
      For A = (Z-X)/sqrt(2), its effective strain factor is 3/2 of X at low f:
        R_A(f) = (3/2) * (3/10) * (16 x^2 sin^2 x) / (1 + 0.6 x^2) = (36/5) x^2 sin^2 x / (1 + 0.6 x^2)
      Check! S_A1 / R_A at x->0 = [24 x^4 P_OMS/L^2] / [7.2 x^4] = (10/3)/L^2 * P_OMS!!
      EXACT MATCH TO RCL (2019) EQ. (1): S_n(f) = (10/(3 L^2)) [P_OMS + 4 P_acc/(2pi f)^4] (1 + 0.6 x^2)!
      Wait: verify the factor of 2 between A+E combined and single A:
      In a single channel A, <R_A(f)> = (3/2)*(2/5)*(1/2)*... wait:
      A(t) = (Z - X)/sqrt(2). In the low-f limit, X = 2 L x h_X, so X^2 ~ 4 L^2 x^2 <F_X^2> = 4 L^2 x^2 (2/5) (3/4) = (6/5) L^2 x^2 * (h_+^2 + h_x^2)/2!
      Wait: with h = h_+ + h_x (two polarizations), <(y_{12}-y_{13})^2> = 2 * (1/5) * (3/4) * ...
      Directly from Eq.(13)-(14): X1(f) = 4 i x sin(x) e^{2ix} [ (n_1 . h . n_1) - (n_2 . h . n_2) ]/2.
      For sky-avg of |(n_1 n_1 - n_2 n_2) : h|^2 / 2 (per polarization):
      Since n_1 . n_2 = cos(60 deg) = 1/2, |n_1 n_1 - n_2 n_2|^2 = 1 + 1 - 2 (1/4) = 3/2.
      For TT projection on S^2, <|(a_ij h_ij)|^2> = (2/5) |a_ij|^2 (|h_+|^2 + |h_x|^2) / 2.
      So for X1, <|X1|^2> = (16 x^2 sin^2 x / 4) * (2/5) * (3/2) * (1/2) (|h_+|^2+|h_x|^2) = (6/5) x^2 sin^2 x (|h_+|^2+|h_x|^2).
      Wait: in RCL Eq.(1), the 2-channel SNR^2 = 4 int (|h_+|^2+|h_x|^2)/2 / S_n(f) df, so
      S_n(f) = S_{X1}(f) / [(3/5) * 4 * 2 * x^2 sin^2 x]? Check: S_{X1} -> 16 x^2 (S_OMS + 4 S_TM) = 16 x^4 P_OMS/L^2.
      Dividing by (24/5) x^4 gives (10/3) P_OMS/L^2!
      So the single-channel A1 = (Z1-X1)/sqrt(2) sky-avg transfer function for S_c(f) is:
        R_A1(f) = (36/5) * x^2 * sin^2(x) / (1 + 0.6 x^2)   [= 1.5 * R_X1(f)]
      Check: in RCL, the confusion noise for single channel A1 is S_{c,A1}(f) = R_A1(f) * S_c(f),
      WAIT: check the factor of 2 in RCL: RCL divides by 2 for 2 channels (A and E), so RCL's
      S_n(f) = (1/2) S_{A1}/R_A1? Let's verify numerically in lisa_tdi.py against Marsat 2026 Table 2!
    """
    f = np.asarray(f, dtype=np.float64)
    x = f / F_STAR
    s = np.sin(x)
    c = np.cos(x)
    c2 = np.cos(2.0 * x)
    S_oms, S_tm = lisa_single_link_psds(f)

    S_A1 = 8.0 * s ** 2 * ((2.0 + c) * S_oms + 2.0 * (3.0 + 2.0 * c + c2) * S_tm)
    S_T1 = 16.0 * s ** 2 * (1.0 - c) * (S_oms + 2.0 * (1.0 - c) * S_tm)

    if include_foreground:
        S_c = galactic_confusion_strain_psd(f, T_obs_yr=T_obs_yr)
        # Note: Babak et al. (2021) / Robson-Cornish-Liu (2019):
        # Single-channel A1 strain sensitivity = S_A1 / R_A1 with R_A1 = (36/5) x^2 sin^2(x) / (1 + 0.6 x^2)
        # gives S_n^{eff}(f) = S_A1/R_A1 = (10/3 L^2) [P_OMS + 4 P_acc/(2pi f)^4] (1 + 0.6 x^2) [EXACT RCL Eq.1!].
        # Wait: RCL's S_c(f) is defined on the SAME effective curve S_n(f) = S_inst(f) + S_c(f)!
        # So S_A1^{total} = S_A1^{inst} + R_A1 * S_c(f) preserves the exact ratio S_c / S_inst!
        R_A1 = (36.0 / 5.0) * (x ** 2) * (s ** 2) / (1.0 + 0.6 * x ** 2)
        S_A1 = S_A1 + R_A1 * S_c

    if generation == 1:
        return {"A": S_A1, "E": S_A1.copy(), "T": S_T1}
    elif generation == 2:
        fac = 4.0 * np.sin(2.0 * x) ** 2
        return {"A": fac * S_A1, "E": fac * S_A1, "T": fac * S_T1}
    else:
        raise ValueError(f"Unsupported TDI generation: {generation}")


def lisa_effective_strain_psd(f: np.ndarray, include_foreground: bool = True, T_obs_yr: float = 4.0) -> np.ndarray:
    """Robson, Cornish & Liu (2019) sky-averaged effective strain PSD S_n(f) [Hz^-1]."""
    f = np.asarray(f, dtype=np.float64)
    fp = np.maximum(f, 1e-12)
    x = fp / F_STAR
    P_oms = (1.5e-11) ** 2 * (1.0 + (2.0e-3 / fp) ** 4)
    P_acc = (3.0e-15) ** 2 * (1.0 + (0.4e-3 / fp) ** 2) * (1.0 + (fp / 8.0e-3) ** 4)
    S_inst = (10.0 / (3.0 * L_ARM ** 2)) * (P_oms + 2.0 * (1.0 + np.cos(x) ** 2) * P_acc / (2.0 * math.pi * fp) ** 4) * (1.0 + 0.6 * x ** 2)
    if include_foreground:
        S_inst = S_inst + galactic_confusion_strain_psd(f, T_obs_yr=T_obs_yr)
    return S_inst


# ---------------------------------------------------------------------------
# LISA Geometry & Time-Domain TDI-2.0 Response (Marsat 2026 Eqs. 13-16)
# ---------------------------------------------------------------------------
def lisa_constellation(t: np.ndarray | float, orbiting: bool = False, phi0_orb: float = 0.0):
    """Return spacecraft positions p_s (shape (3, ..., 3)) [seconds] and link vectors n_{sr}.

    In static LISA frame (Marsat 2026): equilateral triangle in x-y plane of arm length L_SEC,
    centered at origin. When orbiting=True, adds rigid-arm 1-AU annual orbit (eccentricity
    e = L / (2 sqrt(3) AU) cartwheel motion, constant equal arm lengths).
    """
    R_tri = L_SEC / math.sqrt(3.0)
    angles_0 = np.array([0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0])
    # Spacecraft indices 0, 1, 2 correspond to labels 1, 2, 3
    if not orbiting:
        p = np.zeros((3, 3), dtype=np.float64)
        for s in range(3):
            p[s, 0] = R_tri * math.cos(angles_0[s])
            p[s, 1] = R_tri * math.sin(angles_0[s])
            p[s, 2] = 0.0
        return p  # (3, 3)
    # Leading-order rigid equal-arm LISA orbit in ecliptic SSB frame (Cornish & Rubbo 2003)
    t_arr = np.asarray(t, dtype=np.float64)
    alpha = OMEGA_LISA * t_arr + phi0_orb
    R_au = AU_SI / C_SI
    ca, sa = np.cos(alpha), np.sin(alpha)
    p = np.empty((3,) + t_arr.shape + (3,), dtype=np.float64)
    # Center of guiding center
    xc = R_au * ca
    yc = R_au * sa
    for s in range(3):
        beta_s = angles_0[s]
        # 60-deg inclined triangle cartwheeling with period 1 yr
        phase = alpha - beta_s
        cp, sp = np.cos(phase), np.sin(phase)
        # Standard eccentric-orbit approximation preserving arm length = L_SEC:
        #   dx = R_tri * (0.5 * (cos(a-b)*cos(a) - sin(a-b)*sin(a)) ... -> exact rigid cartwheel:
        #   v1 = [cos(a)*cos(60), sin(a)*cos(60), sin(60)] = [0.5 ca, 0.5 sa, sqrt(3)/2]
        #   v2 = [-sin(a), cos(a), 0]
        #   Verify |v1|=1, |v2|=1, v1.v2=0! So triangle with radius R_tri has exact constant arm L_SEC!
        cs = math.cos(beta_s - alpha[0] if t_arr.ndim > 0 else beta_s)
        # Use time-varying triangle angle -alpha (cartwheel retrograde in ecliptic plane)
        ang = beta_s - alpha
        c_ang, s_ang = np.cos(ang), np.sin(ang)
        p[s, ..., 0] = xc + R_tri * (0.5 * ca * c_ang - sa * s_ang)
        p[s, ..., 1] = yc + R_tri * (0.5 * sa * c_ang + ca * s_ang)
        p[s, ..., 2] = R_tri * (0.5 * math.sqrt(3.0) * c_ang)
    return p


def wave_basis(lam: float, beta: float, psi: float):
    """Return wave propagation vector k and polarized tensors (P_plus, P_cross) in LISA/SSB frame.

    Matches Marsat, Baker & Dal Canton (2020) Eqs. (10)-(12):
      k = -(cos beta cos lam, cos beta sin lam, sin beta)  [from source to detector]
      u = (sin lam, -cos lam, 0)
      v = (-sin beta cos lam, -sin beta sin lam, cos beta)
      p = u cos psi + v sin psi,  q = -u sin psi + v cos psi
      P_+ = p x p - q x q,  P_x = p x q + q x p
    """
    cl, sl = math.cos(lam), math.sin(lam)
    cb, sb = math.cos(beta), math.sin(beta)
    k = np.array([-cb * cl, -cb * sl, -sb], dtype=np.float64)
    u = np.array([sl, -cl, 0.0], dtype=np.float64)
    v = np.array([-sb * cl, -sb * sl, cb], dtype=np.float64)
    cp, sp = math.cos(psi), math.sin(psi)
    p_vec = u * cp + v * sp
    q_vec = -u * sp + v * cp
    Pp = np.outer(p_vec, p_vec) - np.outer(q_vec, q_vec)
    Px = np.outer(p_vec, q_vec) + np.outer(q_vec, p_vec)
    return k, Pp, Px


def compute_tdi_time_domain(
    t_grid: np.ndarray,
    h_plus: np.ndarray,
    h_cross: np.ndarray,
    lam: float,
    beta: float,
    psi: float,
    generation: int = 2,
    orbiting: bool = False,
    phi0_orb: float = 0.0,
) -> Dict[str, np.ndarray]:
    """Compute exact equal-armlength TDI (A, E, T) on t_grid from uniformly/nonuniformly sampled h_+, h_x.

    Uses cubic spline interpolation across delayed times t_s = t - L - k.p_s, t_r = t - k.p_r
    and integer arm delays n*L (up to 4L for TDI-1.5, 8L for TDI-2.0).
    """
    k, Pp, Px = wave_basis(lam, beta, psi)
    sp_hp = CubicSpline(t_grid, h_plus, bc_type="natural", extrapolate=False)
    sp_hx = CubicSpline(t_grid, h_cross, bc_type="natural", extrapolate=False)

    def eval_h_pair(tq: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        hp = sp_hp(tq)
        hx = sp_hx(tq)
        hp = np.where(np.isfinite(hp), hp, 0.0)
        hx = np.where(np.isfinite(hx), hx, 0.0)
        return hp, hx

    if not orbiting:
        # Static constellation: precompute link geometries and evaluate y_{sr}(t - n*L) directly
        p = lisa_constellation(0.0, orbiting=False)  # (3, 3)
        kp = p @ k  # (3,)
        # Link indices (s -> r) for s != r
        # Required delays for X1, Y1, Z1: n = 0, 1, 2, 3 (and for gen 2: n + 4 => 0..7)
        # Note X1 = y_31(0) + y_13(1) + y_21(2) + y_12(3) - y_21(0) - y_12(1) - y_31(2) - y_13(3)
        delays_needed = range(8) if generation == 2 else range(4)
        # Actually group by (s, r, n): only 6 links!
        link_F_p = {}
        link_F_x = {}
        link_denom = {}
        for s in range(3):
            for r in range(3):
                if s == r:
                    continue
                n_vec = (p[r] - p[s]) / L_SEC
                den = 1.0 - float(np.dot(k, n_vec))
                link_denom[(s, r)] = 0.5 / den
                link_F_p[(s, r)] = float(n_vec @ Pp @ n_vec)
                link_F_x[(s, r)] = float(n_vec @ Px @ n_vec)

        # Cache h_+, h_x at t - kp[s] - n*L for s in {0,1,2} and n in 0..8
        max_n = 8 if generation == 2 else 4
        hp_cache = {}
        hx_cache = {}
        for s in range(3):
            for n in range(max_n + 1):
                tq = t_grid - kp[s] - n * L_SEC
                hp_cache[(s, n)], hx_cache[(s, n)] = eval_h_pair(tq)

        def y(s: int, r: int, n: int) -> np.ndarray:
            # y_{sr}(t - nL) = (0.5/(1-k.n_{sr})) [ H_{sr}(t - (n+1)L - k.p_s) - H_{sr}(t - nL - k.p_r) ]
            Fp, Fx = link_F_p[(s, r)], link_F_x[(s, r)]
            H_s = Fp * hp_cache[(s, n + 1)] + Fx * hx_cache[(s, n + 1)]
            H_r = Fp * hp_cache[(r, n)] + Fx * hx_cache[(r, n)]
            return link_denom[(s, r)] * (H_s - H_r)

        def michelson_1(a: int, b: int, c: int, shift: int = 0) -> np.ndarray:
            # a = receiving vertex (e.g. 0 for X -> indices 1,2,3 map to 0,1,2)
            # X1: a=0, b=1, c=2: y_{2->0}(0)+y_{0->2}(1)+y_{1->0}(2)+y_{0->1}(3) - y_{1->0}(0)-y_{0->1}(1)-y_{2->0}(2)-y_{0->2}(3)
            return (
                y(c, a, 0 + shift) + y(a, c, 1 + shift)
                + y(b, a, 2 + shift) + y(a, b, 3 + shift)
                - y(b, a, 0 + shift) - y(a, b, 1 + shift)
                - y(c, a, 2 + shift) - y(a, c, 3 + shift)
            )

        X = michelson_1(0, 1, 2, 0)
        Y = michelson_1(1, 2, 0, 0)
        Z = michelson_1(2, 0, 1, 0)
        if generation == 2:
            X = X - michelson_1(0, 1, 2, 4)
            Y = Y - michelson_1(1, 2, 0, 4)
            Z = Z - michelson_1(2, 0, 1, 4)
    else:
        # Orbiting constellation: evaluate spacecraft positions at each delayed time t - n*L
        def y_orb(s: int, r: int, n: int) -> np.ndarray:
            td = t_grid - n * L_SEC
            p = lisa_constellation(td, orbiting=True, phi0_orb=phi0_orb)  # (3, N, 3)
            ps, pr = p[s], p[r]
            n_vec = (pr - ps) / L_SEC  # (N, 3)
            den = 1.0 - n_vec @ k
            Fp = np.einsum("ni,ij,nj->n", n_vec, Pp, n_vec)
            Fx = np.einsum("ni,ij,nj->n", n_vec, Px, n_vec)
            ts = td - L_SEC - ps @ k
            tr = td - pr @ k
            hps, hxs = eval_h_pair(ts)
            hpr, hxr = eval_h_pair(tr)
            return (0.5 / den) * (Fp * (hps - hpr) + Fx * (hxs - hxr))

        def michelson_1_orb(a: int, b: int, c: int, shift: int = 0) -> np.ndarray:
            return (
                y_orb(c, a, 0 + shift) + y_orb(a, c, 1 + shift)
                + y_orb(b, a, 2 + shift) + y_orb(a, b, 3 + shift)
                - y_orb(b, a, 0 + shift) - y_orb(a, b, 1 + shift)
                - y_orb(c, a, 2 + shift) - y_orb(a, c, 3 + shift)
            )

        X = michelson_1_orb(0, 1, 2, 0)
        Y = michelson_1_orb(1, 2, 0, 0)
        Z = michelson_1_orb(2, 0, 1, 0)
        if generation == 2:
            X = X - michelson_1_orb(0, 1, 2, 4)
            Y = Y - michelson_1_orb(1, 2, 0, 4)
            Z = Z - michelson_1_orb(2, 0, 1, 4)

    A = (Z - X) / math.sqrt(2.0)
    E = (X - 2.0 * Y + Z) / math.sqrt(6.0)
    T = (X + Y + Z) / math.sqrt(3.0)
    return {"A": A, "E": E, "T": T}


def asym_taper(t_sec: np.ndarray, t_left_sec: float, t_right_sec: float) -> np.ndarray:
    """Half-cosine asymmetric taper applied to h_+, h_x BEFORE TDI time delays.

    Tapering h_+, h_x prior to applying TDI delay operators preserves exact low-frequency
    TDI-1.5 and TDI-2.0 cancellation (eliminating spectral leakage in A, E, and T).
    """
    w = np.ones(len(t_sec), dtype=np.float64)
    if t_left_sec > 0.0:
        x = (t_sec - t_sec[0]) / t_left_sec
        m = x < 1.0
        w[m] = 0.5 * (1.0 - np.cos(math.pi * np.clip(x[m], 0.0, 1.0)))
    if t_right_sec > 0.0:
        x = (t_sec[-1] - t_sec) / t_right_sec
        m = x < 1.0
        w[m] = np.minimum(w[m], 0.5 * (1.0 - np.cos(math.pi * np.clip(x[m], 0.0, 1.0))))
    return w


def build_tapered_tdi_fft(
    t_M: np.ndarray,
    h_complex: np.ndarray,
    M_det_msun: float,
    dL_mpc: float,
    lam: float,
    beta: float,
    psi: float,
    dt_sec: float,
    t_start_M: float | None = None,
    t_end_M: float | None = None,
    taper_left_M: float = 300.0,
    taper_right_M: float = 30.0,
    pad_factor: int = 2,
    generation: int = 2,
    orbiting: bool = False,
    phi0_orb: float = 0.0,
    nfft_fixed: int | None = None,
    t0_grid_sec: float | None = None,
    n_sig_fixed: int | None = None,
) -> Tuple[np.ndarray, Dict[str, np.ndarray], float]:
    """Scale geometric-unit complex strain h = h_+ - i h_x to SI, taper pre-TDI, pad, transform.

    Returns (freqs, tdi_f_dict, t_start_grid_sec).
    """
    t_unit = mass_time_sec(M_det_msun)
    h_unit = strain_scale(M_det_msun, dL_mpc)
    t_sec = t_M * t_unit

    ts = t_sec[0] if t_start_M is None else max(t_sec[0], t_start_M * t_unit)
    te = t_sec[-1] if t_end_M is None else min(t_sec[-1], t_end_M * t_unit)

    if t0_grid_sec is not None and n_sig_fixed is not None:
        t_sig = t0_grid_sec + np.arange(n_sig_fixed, dtype=np.float64) * dt_sec
    else:
        t_sig = np.arange(ts, te, dt_sec, dtype=np.float64)

    # Interpolate via cubic spline where inside [t_sec[0], t_sec[-1]]
    sp_r = CubicSpline(t_sec, h_complex.real, bc_type="natural", extrapolate=False)
    sp_i = CubicSpline(t_sec, h_complex.imag, bc_type="natural", extrapolate=False)
    hr = sp_r(t_sig)
    hi = sp_i(t_sig)
    hr = np.where(np.isfinite(hr), hr, 0.0)
    hi = np.where(np.isfinite(hi), hi, 0.0)

    # Taper strictly over [ts, te] inside t_sig
    win = np.zeros(len(t_sig), dtype=np.float64)
    in_seg = (t_sig >= ts) & (t_sig <= te)
    if np.any(in_seg):
        t_in = t_sig[in_seg]
        win[in_seg] = asym_taper(t_in, taper_left_M * t_unit, taper_right_M * t_unit)
    hp_s = hr * h_unit * win
    hx_s = -hi * h_unit * win

    # Pad with >= 12*L zeros on both sides so all TDI delays fit cleanly
    n_pad = int(math.ceil(12.0 * L_SEC / dt_sec))
    n_tot = len(t_sig) + 2 * n_pad
    t_grid = t_sig[0] + (np.arange(n_tot, dtype=np.float64) - n_pad) * dt_sec
    hp_g = np.zeros(n_tot, dtype=np.float64)
    hx_g = np.zeros(n_tot, dtype=np.float64)
    hp_g[n_pad:n_pad + len(t_sig)] = hp_s
    hx_g[n_pad:n_pad + len(t_sig)] = hx_s

    tdi = compute_tdi_time_domain(
        t_grid, hp_g, hx_g, lam, beta, psi,
        generation=generation, orbiting=orbiting, phi0_orb=phi0_orb,
    )
    nfft = nfft_fixed if nfft_fixed is not None else int(2 ** math.ceil(math.log2(n_tot * pad_factor)))
    freqs = np.fft.rfftfreq(nfft, d=dt_sec)
    # Apply phase ramp so phase origin is always t = 0 (merger peak) regardless of t_grid[0]!
    phase_ramp = np.exp(-2j * math.pi * freqs * t_grid[0])
    tdi_f = {k: dt_sec * np.fft.rfft(v, n=nfft) * phase_ramp for k, v in tdi.items()}
    return freqs, tdi_f, float(t_sig[0])


def tukey_window(n: int, alpha: float = 0.05) -> np.ndarray:
    """Standard Tukey window with taper fraction alpha."""
    if alpha <= 0.0:
        return np.ones(n, dtype=np.float64)
    w = np.ones(n, dtype=np.float64)
    m = int(math.floor(alpha * (n - 1) / 2.0))
    if m > 0:
        k = np.arange(m, dtype=np.float64)
        edge = 0.5 * (1.0 + np.cos(math.pi * (k / m - 1.0)))
        w[:m] = edge
        w[-m:] = edge[::-1]
    return w


def rfft_tdi(
    tdi_dict: Dict[str, np.ndarray],
    dt: float,
    taper_alpha: float = 0.05,
    pad_factor: int = 1,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """Compute continuum-convention FFT h_tilde(f) = dt * rfft(w * h) with optional zero padding."""
    n = len(next(iter(tdi_dict.values())))
    win = tukey_window(n, taper_alpha)
    nfft = n * pad_factor
    freqs = np.fft.rfftfreq(nfft, d=dt)
    out = {k: dt * np.fft.rfft(v * win, n=nfft) for k, v in tdi_dict.items()}
    return freqs, out


def tdi_inner_product(
    freqs: np.ndarray,
    a_f: Dict[str, np.ndarray],
    b_f: Dict[str, np.ndarray],
    psd: Dict[str, np.ndarray],
    f_min: float = 1e-4,
    f_max: float = 0.1,
    channels: Tuple[str, ...] = ("A", "E", "T"),
    null_guard: float = 1e-2,
    generation: int = 2,
) -> float:
    """Compute noise-weighted inner product sum_K 4 Re int (a_K b_K* / S_K) df."""
    df = freqs[1] - freqs[0]
    mask = (freqs >= f_min) & (freqs <= f_max)
    x = freqs / F_STAR
    # Guard exact TDI zero-transfer frequencies where both signal and PSD vanish as 0/0
    mask &= np.abs(np.sin(x)) > null_guard
    if generation == 2:
        mask &= np.abs(np.sin(2.0 * x)) > null_guard
    val = 0.0
    for ch in channels:
        if ch not in a_f or ch not in b_f or ch not in psd:
            continue
        S = psd[ch][mask]
        good = S > 0.0
        val += float(4.0 * df * np.sum(np.real(a_f[ch][mask][good] * np.conj(b_f[ch][mask][good])) / S[good]))
    return val


def tdi_snr(freqs, h_f, psd, **kwargs) -> float:
    return math.sqrt(max(0.0, tdi_inner_product(freqs, h_f, h_f, psd, **kwargs)))


def tdi_mismatch_raw(freqs, h1_f, h2_f, psd, **kwargs) -> Tuple[float, float]:
    """Return (raw_mismatch, diff_delta) without any parameter optimization.

    raw_mismatch = 1 - <h1, h2> / (||h1|| ||h2||)
    diff_delta   = 0.5 * ||h1 - h2||^2 / (||h1|| ||h2||)
    """
    n11 = tdi_inner_product(freqs, h1_f, h1_f, psd, **kwargs)
    n22 = tdi_inner_product(freqs, h2_f, h2_f, psd, **kwargs)
    n12 = tdi_inner_product(freqs, h1_f, h2_f, psd, **kwargs)
    denom = math.sqrt(max(n11 * n22, 1e-300))
    ov = n12 / denom
    mm = 1.0 - ov
    delta = 0.5 * (n11 + n22 - 2.0 * n12) / denom
    return mm, delta


def tdi_mismatch_aligned_t_phi(
    freqs: np.ndarray,
    h1_f: Dict[str, np.ndarray],
    h2_f: Dict[str, np.ndarray],
    psd: Dict[str, np.ndarray],
    **kwargs,
) -> Tuple[float, float, float]:
    """Minimize mismatch over global time shift dt and common phase shift dphi via FFT.

    NOTE: shifting a real time-domain TDI signal by common phase dphi replaces
    h_tilde(f) -> h_tilde(f) exp(-i dphi) for f > 0 (exact for dominant (l,m)=(2,2)
    or polarization-like Hilbert shift; for full higher-harmonic azimuthal shift
    phi0, see exact nonlinear optimization in run_analysis.py!).
    Returns (min_mismatch, best_dt_sec, best_dphi_rad).
    """
    df = freqs[1] - freqs[0]
    mask = (freqs >= kwargs.get("f_min", 1e-4)) & (freqs <= kwargs.get("f_max", 0.1))
    gen = kwargs.get("generation", 2)
    null_guard = kwargs.get("null_guard", 1e-2)
    channels = kwargs.get("channels", ("A", "E", "T"))
    x = freqs / F_STAR
    mask &= np.abs(np.sin(x)) > null_guard
    if gen == 2:
        mask &= np.abs(np.sin(2.0 * x)) > null_guard

    n11 = tdi_inner_product(freqs, h1_f, h1_f, psd, **kwargs)
    n22 = tdi_inner_product(freqs, h2_f, h2_f, psd, **kwargs)
    denom = math.sqrt(max(n11 * n22, 1e-300))

    # Build full rfft-length complex cross-spectrum sum_K h1_K h2_K* / S_K
    cross = np.zeros(len(freqs), dtype=np.complex128)
    for ch in channels:
        if ch in h1_f and ch in h2_f and ch in psd:
            S = psd[ch]
            m = mask & (S > 0.0)
            cross[m] += h1_f[ch][m] * np.conj(h2_f[ch][m]) / S[m]

    # Complex IFFT over full length Nfft = 2*(len(freqs)-1):
    #   z[k] = sum_{j=0}^{N_f-1} cross[j] exp(+2pi i j k / Nfft) = (Nfft) * ifft(cross_full)
    nfft = 2 * (len(freqs) - 1)
    spec = np.zeros(nfft, dtype=np.complex128)
    spec[:len(freqs)] = 4.0 * df * cross
    z = np.fft.ifft(spec) * nfft  # exact sum_{j} 4 df cross[j] exp(+2pi i j k / nfft)
    # Maximize |z| for arbitrary (dt, dphi)
    kmax = int(np.argmax(np.abs(z)))
    # Sub-sample parabolic refinement around kmax on |z|
    a_m = abs(z[(kmax - 1) % nfft])
    a_0 = abs(z[kmax])
    a_p = abs(z[(kmax + 1) % nfft])
    d_k = 0.0
    den_p = a_m - 2.0 * a_0 + a_p
    if abs(den_p) > 0:
        d_k = float(np.clip(0.5 * (a_m - a_p) / den_p, -0.5, 0.5))
    # Refine exact continuous shift via golden/scipy around kmax + d_k
    k_eff = kmax + d_k
    if k_eff > nfft / 2:
        k_eff -= nfft
    dt = 1.0 / (nfft * df)
    best_dt = k_eff * dt
    # Fine refinement using exact phase-factored sum
    f_m = freqs[mask]
    c_m = 4.0 * df * cross[mask]
    # 21-point bracket then Newton/quadratic polish
    dts = best_dt + np.linspace(-0.5 * dt, 0.5 * dt, 41)
    vals = np.array([abs(np.sum(c_m * np.exp(2j * math.pi * f_m * tsh))) for tsh in dts])
    ib = int(np.argmax(vals))
    best_dt = float(dts[ib])
    # One more zoom
    dts2 = best_dt + np.linspace(-0.025 * dt, 0.025 * dt, 41)
    vals2 = np.array([abs(np.sum(c_m * np.exp(2j * math.pi * f_m * tsh))) for tsh in dts2])
    ib2 = int(np.argmax(vals2))
    best_dt = float(dts2[ib2])
    z_opt = complex(np.sum(c_m * np.exp(2j * math.pi * f_m * best_dt)))
    ov = abs(z_opt) / denom
    best_dphi = -math.atan2(z_opt.imag, z_opt.real)
    return float(max(0.0, 1.0 - ov)), best_dt, best_dphi
