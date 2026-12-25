"""Coupled-channel O(p^2) unitarized ChPT T-matrix for D^{(*)} - Goldstone boson scattering.

Exact implementation of:
- Liu, Orginos, Guo, Hanhart, Meissner, PRD 87, 014508 (2013) [arXiv:1208.4535]
  Tables III (C_i coefficients), VI (fit parameters), VII & VIII (scattering lengths).
- Albaladejo, Fernandez-Soler, Guo, Nieves, PLB 767, 465 (2017) [arXiv:1610.06727]
  Table I (two-pole structure D_0*(2105), D_0*(2451) and couplings).
- Du et al., PRD 98, 094018 (2018) [arXiv:1712.07957]
  Tables I & II (HQSS 1+ partners D_s1(2456), D_1(2247), D_1(2555)).
- Note on normalization:
  In Liu et al. (2012), Im G(s) = -q/(8 pi sqrt(s)) above threshold (with +i*eps),
  T(s) = V(s) [1 - G(s) V(s)]^{-1} = [V^{-1}(s) - G(s)]^{-1},
  and scattering length a = -T(s_thr) / (8 pi (M + m)) in the repulsive-negative convention!
  (Check sign: WT D pi(I=1/2) has C_LO = -2 < 0 -> V < 0 (attractive),
  at threshold 1 - G V > 0 -> T < 0 -> a = -T/(8 pi sqrt(s_thr)) > 0, matching Table VIII +0.37 fm!)
"""

import numpy as np
from scipy.optimize import root
import constants as C


# Liu et al. (2012) Table VI best-fit parameters at lambda = 1 GeV, F = 92.21 MeV
LIU2012_MU = 1.0  # GeV
LIU2012_F = 0.09221  # GeV
LIU2012_H0 = 0.014
LIU2012_H1 = 0.42
LIU2012_M_D_BAR = 0.5 * (C.M_D_AVG + C.M_DS)  # average of physical D and D_s

LIU2012_PARAMS = {
    "a_tilde": -1.88,    # +0.07 / -0.09
    "h24": -0.10,        # +0.05 / -0.06
    "h4p": -0.32,        # +0.35 / -0.34
    "h35": 0.25,         # +- 0.13
    "h5p": -1.88,        # +0.63 / -0.61
    "h0": LIU2012_H0,
    "h1": LIU2012_H1,
}

# Symmetric 1-sigma widths for Monte Carlo propagation (uncorrelated approx.;
# note we also test correlation sensitivity directly and compare with Liu2012/Albaladejo2016 errors)
LIU2012_ERRS = {
    "a_tilde": 0.08,
    "h24": 0.055,
    "h4p": 0.345,
    "h35": 0.13,
    "h5p": 0.62,
}


def kallen(x, y, z):
    return x * x + y * y + z * z - 2.0 * (x * y + y * z + z * x)


def cm_momentum(s, m1, m2):
    """Complex CM momentum q(s) with branch cut for s >= (m1+m2)^2 (Im q >= 0 on RS0)."""
    s = np.asarray(s, dtype=np.complex128)
    sp = (m1 + m2) ** 2
    sm = (m1 - m2) ** 2
    # Evaluate on physical sheet: sqrt(s - sp) * sqrt(s - sm) / (2 sqrt(s))
    # For real s + i*0+ with s > sp, q is real positive.
    q = np.sqrt(s - sp) * np.sqrt(s - sm) / (2.0 * np.sqrt(s))
    return q


def loop_G(s, m_heavy, m_light, a_tilde=-1.88, mu=1.0, sheet=0):
    """Scalar two-meson loop function G(s) from Liu et al. (2012) [arXiv:1208.4535].

    sheet=0: physical Riemann sheet (Im G = -q/(8 pi sqrt(s)) for real s + i0+ > s_thr).
    sheet=1: second Riemann sheet obtained by G_II(s) = G_I(s) + i * q(s) / (4 pi sqrt(s))
             with Im q > 0 (Albaladejo et al. 2016 Eq. (2)).
    """
    m1 = m_heavy
    m2 = m_light
    s_c = np.complex128(s)
    # Add tiny positive imaginary part if strictly real so branch cuts evaluate on upper edge
    if s_c.imag == 0.0:
        s_c = s_c + 1e-18j
    sp = (m1 + m2) ** 2
    sm = (m1 - m2) ** 2
    sigma = np.sqrt(s_c - sp) * np.sqrt(s_c - sm)

    term = (
        a_tilde
        + np.log(m2 * m2 / (mu * mu))
        + (m1 * m1 - m2 * m2 + s_c) / (2.0 * s_c) * np.log(m1 * m1 / (m2 * m2))
        + (sigma / (2.0 * s_c))
        * (
            np.log(s_c - m1 * m1 + m2 * m2 + sigma)
            - np.log(-s_c + m1 * m1 - m2 * m2 + sigma)
            + np.log(s_c + m1 * m1 - m2 * m2 + sigma)
            - np.log(-s_c - m1 * m1 + m2 * m2 + sigma)
        )
    )
    G = term / (16.0 * np.pi * np.pi)
    if sheet == 1:
        # Analytic continuation across right-hand cut [sp, +inf):
        # q_R(s) = i sqrt(sp - s) sqrt(s - sm) / (2 sqrt(s)) has branch cut along [sp, +inf)
        # with q_R(x + i0+) = +|q| and q_R(x - i0+) = -|q|, so G_II = G_I + i q_R/(4 pi sqrt(s))
        # satisfies G_II(x +- i0+) = G_I(x -+ i0+) everywhere along [sp, +inf)!
        q_r = 1j * np.sqrt(sp - s_c) * np.sqrt(s_c - sm) / (2.0 * np.sqrt(s_c))
        G = G + 1j * q_r / (4.0 * np.pi * np.sqrt(s_c))
    return G


def loop_G_vec(s_arr, m_heavy, m_light, a_tilde=-1.88, mu=1.0, sheet=0):
    return np.array([loop_G(s, m_heavy, m_light, a_tilde, mu, sheet) for s in s_arr], dtype=np.complex128)


def V_swave_element(s, M1, m2, M3, m4, coeffs, params=None, M_bar=None):
    """Exact S-wave projection of O(p^2) chiral potential V_{ij}(s,t,u) from Liu et al. (2012).

    coeffs = (C_LO, C_0, C_1, C_24, C_35) from Table III of arXiv:1208.4535.
    Kinematics: (M1, m2) -> (M3, m4), with heavy mesons 1,3 and Goldstone bosons 2,4.
    """
    if params is None:
        params = LIU2012_PARAMS
    if M_bar is None:
        M_bar = LIU2012_M_D_BAR
    C_LO, C_0, C_1, C_24, C_35 = coeffs
    F = LIU2012_F
    h0 = params["h0"]
    h1 = params["h1"]
    h24 = params["h24"]
    h4 = params["h4p"] / (M_bar * M_bar)
    h35 = params["h35"]
    h5 = params["h5p"] / (M_bar * M_bar)

    s_c = np.complex128(s)
    # CM energies
    E1 = (s_c + M1 * M1 - m2 * m2) / (2.0 * np.sqrt(s_c))
    E2 = (s_c + m2 * m2 - M1 * M1) / (2.0 * np.sqrt(s_c))
    E3 = (s_c + M3 * M3 - m4 * m4) / (2.0 * np.sqrt(s_c))
    E4 = (s_c + m4 * m4 - M3 * M3) / (2.0 * np.sqrt(s_c))

    # p_i . p_j averages over z = cos(theta_cm):
    # p1.p2 = (s - M1^2 - m2^2)/2, p3.p4 = (s - M3^2 - m4^2)/2  (z-independent)
    p1p2 = 0.5 * (s_c - M1 * M1 - m2 * m2)
    p3p4 = 0.5 * (s_c - M3 * M3 - m4 * m4)
    # <p2.p4> = E2 E4, <p1.p4> = E1 E4, <p2.p3> = E2 E3
    p2p4 = E2 * E4
    p1p4 = E1 * E4
    p2p3 = E2 * E3
    # <p1.p4 p2.p3>: p1.p4 = E1 E4 + p p' z, p2.p3 = E2 E3 + p p' z
    # Wait: in CM frame, p1 = (E1, p), p2 = (E2, -p), p3 = (E3, p'), p4 = (E4, -p')
    # so p1.p4 = E1 E4 + p.p' = E1 E4 + p p' z, and p2.p3 = E2 E3 + p.p' = E2 E3 + p p' z!
    # Therefore <p1.p4 * p2.p3> = E1 E4 E2 E3 + (1/3) p^2 p'^2!
    p2_cm = E2 * E2 - m2 * m2
    pp2_cm = E4 * E4 - m4 * m4
    p1p4_p2p3 = E1 * E2 * E3 * E4 + (1.0 / 3.0) * p2_cm * pp2_cm

    # <s - u> = <(p1+p2)^2 - (p1-p4)^2> = s - M1^2 - m4^2 + 2 <p1.p4> = s - M1^2 - m4^2 + 2 E1 E4
    # Equivalently check: s - u = 2 E1 E4 + 2 E2 E3 + (M1^2 - M3^2) ... wait:
    # u = M1^2 + m4^2 - 2(E1 E4 + p p' z) -> <u> = M1^2 + m4^2 - 2 E1 E4.
    # For elastic (M1=M3, m2=m4): 2 E1 E2 + s - M^2 - m^2 = 4 E1 E2 + 2 p^2 = 2 E2 sqrt(s) + 2 E1 E2 - 2 m^2.
    # Wait: check against Liu et al. (2012) Eq. (12) / Guo et al. (2009):
    # V_WT = C_LO/(4 F^2) * (s - u) with t = m2^2+m4^2 - 2 E2 E4 + 2 p p' z -> <t> = m2^2+m4^2-2 E2 E4
    # s + t + u = M1^2+m2^2+M3^2+m4^2 -> s - u = 2s + t - M1^2-m2^2-M3^2-m4^2 = 2s - M1^2-M3^2 - 2 E2 E4
    # Check identity: 2s - M1^2 - M3^2 - 2 E2 E4 = (s - M1^2 - m4^2 + 2 E1 E4)?
    # Check: (s - M1^2 - m4^2 + 2 E1 E4) - (2s - M1^2 - M3^2 - 2 E2 E4) = M3^2 - m4^2 - s + 2(E1+E2)E4 = M3^2 - m4^2 - s + 2 sqrt(s) E4 = 0! Exact!
    s_minus_u = s_c - M1 * M1 - m4 * m4 + 2.0 * E1 * E4

    H24 = 2.0 * h24 * p2p4 + h4 * (p1p2 * p3p4 + p1p4_p2p3 - 2.0 * M_bar * M_bar * p2p4)
    H35 = h35 * p2p4 + h5 * (p1p2 * p3p4 + p1p4_p2p3 - 2.0 * M_bar * M_bar * p2p4)

    V = (
        0.25 * C_LO * s_minus_u
        - 4.0 * C_0 * h0
        + 2.0 * C_1 * h1
        - 2.0 * C_24 * H24
        + 2.0 * C_35 * H35
    ) / (F * F)
    return V


def get_channel_spec(sector="0_1/2", spin="0+", use_avg_masses=True):
    """Return list of (M_heavy, m_light) and coefficient dict from Liu et al. (2012) Table III."""
    if spin == "0+":
        MD = C.M_D_AVG if use_avg_masses else C.M_D0
        MDS = C.M_DS
    elif spin == "1+":
        MD = C.M_DST_AVG if use_avg_masses else C.M_DST0
        MDS = C.M_DSST
    else:
        raise ValueError(f"Unknown spin: {spin}")

    mpi = C.M_PI_AVG if use_avg_masses else C.M_PIP
    mk = C.M_K_AVG if use_avg_masses else C.M_KP
    meta = C.M_ETA

    mpi2, mk2, meta2 = mpi * mpi, mk * mk, meta * meta

    if sector == "0_1/2":
        # Channels: 0: D(*) pi, 1: D(*) eta, 2: D_s(*) Kbar
        channels = [(MD, mpi), (MD, meta), (MDS, mk)]
        coeffs = {
            (0, 0): (-2.0, mpi2, -mpi2, 1.0, 1.0),
            (1, 1): (0.0, meta2, -mpi2 / 3.0, 1.0, 1.0 / 3.0),
            (2, 2): (-1.0, mk2, -mk2, 1.0, 1.0),
            (0, 1): (0.0, 0.0, -mpi2, 0.0, 1.0),
            (0, 2): (-np.sqrt(6.0) / 2.0, 0.0, -np.sqrt(6.0) * (mk2 + mpi2) / 4.0, 0.0, np.sqrt(6.0) / 2.0),
            (1, 2): (-np.sqrt(6.0) / 2.0, 0.0, np.sqrt(6.0) * (5.0 * mk2 - 3.0 * mpi2) / 12.0, 0.0, -1.0 / np.sqrt(6.0)),
        }
    elif sector == "1_0":
        # Channels: 0: D(*) K, 1: D_s(*) eta
        channels = [(MD, mk), (MDS, meta)]
        coeffs = {
            (0, 0): (-2.0, mk2, -2.0 * mk2, 1.0, 2.0),
            (1, 1): (0.0, meta2, -2.0 * meta2 + 2.0 * mpi2 / 3.0, 1.0, 4.0 / 3.0),
            (0, 1): (-np.sqrt(3.0), 0.0, -np.sqrt(3.0) * (5.0 * mk2 - 3.0 * mpi2) / 6.0, 0.0, 1.0 / np.sqrt(3.0)),
        }
    elif sector == "0_3/2":
        channels = [(MD, mpi)]
        coeffs = {(0, 0): (1.0, mpi2, -mpi2, 1.0, 1.0)}
    elif sector == "-1_0":
        channels = [(MD, mk)]
        coeffs = {(0, 0): (-1.0, mk2, mk2, 1.0, -1.0)}
    elif sector == "-1_1":
        channels = [(MD, mk)]
        coeffs = {(0, 0): (1.0, mk2, -mk2, 1.0, 1.0)}
    elif sector == "2_1/2":
        channels = [(MDS, mk)]
        coeffs = {(0, 0): (1.0, mk2, -mk2, 1.0, 1.0)}
    elif sector == "1_1":
        channels = [(MDS, mpi), (MD, mk)]
        coeffs = {
            (0, 0): (0.0, mpi2, 0.0, 1.0, 0.0),
            (1, 1): (0.0, mk2, 0.0, 1.0, 0.0),
            (0, 1): (1.0, 0.0, -0.5 * (mk2 + mpi2), 0.0, 1.0),
        }
    else:
        raise ValueError(f"Unknown sector: {sector}")

    return channels, coeffs


def scale_params_hqss(params, spin="0+", scale_mode="fixed"):
    """Optionally scale LECs to the D* sector using HQFS/HQSS counting (h_{0..3} ~ M_Q, h_{4,5} ~ 1/M_Q).

    In Albaladejo et al. (2016) / Du et al. (2017):
    - In the heavy-quark limit, h_{0..3}/M_Q and h_{4,5}*M_Q are heavy-spin independent.
      Wait: since h4' = h4 * M_bar^2 and h5' = h5 * M_bar^2, and M_bar scales as M_Q,
      h4' and h5' scale as M_Q (same as h24, h35, h0, h1)!
    -Wait: check Eq. (12) of Liu2012: V ~ (1/F^2) [ C_LO(s-u)/4 - 4 C0 h0 + 2 C1 h1 - 2 C24 (2 h24 p2.p4) ... ]
      Since s-u ~ 4 M_Q E_pi, V scales as M_Q; and T = V/(1-GV) with G ~ O(1) (at scale mu=1 GeV,
      wait: the heavy-meson mass shift in G gives a small log shift).
      For D -> D*, M_D* / M_D = 1.0757. In Du et al. (2017) PRD 98, 094018, the leading-order
      Lagrangian uses dimensionless c_i = h_i / M_bar held fixed, so h_{0..3} scale by M_D*/M_D,
      and h_{4,5} scale by M_D/M_D* (so h_{4,5}' = h_{4,5} * M_bar^2 scale by M_D*/M_D)!
    """
    if spin == "0+" or scale_mode == "fixed":
        return dict(params), LIU2012_M_D_BAR
    elif scale_mode == "hqss":
        r = 0.5 * (C.M_DST_AVG + C.M_DSST) / LIU2012_M_D_BAR
        p = dict(params)
        p["h0"] = params["h0"] * r
        p["h1"] = params["h1"] * r
        p["h24"] = params["h24"] * r
        p["h35"] = params["h35"] * r
        p["h4p"] = params["h4p"] * r
        p["h5p"] = params["h5p"] * r
        return p, 0.5 * (C.M_DST_AVG + C.M_DSST)
    else:
        raise ValueError(f"Unknown scale_mode: {scale_mode}")


def T_matrix(s, sector="0_1/2", spin="0+", params=None, sheets=None, scale_mode="fixed", use_avg_masses=True):
    """Compute coupled-channel T(s) = [V^{-1}(s) - G(s)]^{-1} (or V (I - G V)^{-1})."""
    if params is None:
        params = LIU2012_PARAMS
    p_eff, M_bar = scale_params_hqss(params, spin=spin, scale_mode=scale_mode)
    channels, coeffs = get_channel_spec(sector=sector, spin=spin, use_avg_masses=use_avg_masses)
    n = len(channels)
    if sheets is None:
        sheets = (0,) * n

    V = np.zeros((n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(i, n):
            M1, m2 = channels[i]
            M3, m4 = channels[j]
            val = V_swave_element(s, M1, m2, M3, m4, coeffs[(i, j)], params=p_eff, M_bar=M_bar)
            V[i, j] = val
            V[j, i] = val

    G = np.zeros((n, n), dtype=np.complex128)
    for i, (Mh, ml) in enumerate(channels):
        G[i, i] = loop_G(s, Mh, ml, a_tilde=p_eff["a_tilde"], mu=LIU2012_MU, sheet=sheets[i])

    # T = V @ (I - G @ V)^{-1} (handles singular V cleanly!)
    I = np.eye(n, dtype=np.complex128)
    T = np.linalg.solve((I - V @ G), V)
    return T


def scattering_length_fm(sector, spin="0+", params=None, scale_mode="hqss", use_avg_masses=True):
    """Compute channel-0 S-wave scattering length a_0 [fm] at threshold (repulsive < 0)."""
    channels, _ = get_channel_spec(sector=sector, spin=spin, use_avg_masses=use_avg_masses)
    Mh, ml = channels[0]
    s_thr = (Mh + ml) ** 2 * (1.0 + 1e-10)
    T = T_matrix(s_thr, sector=sector, spin=spin, params=params, scale_mode=scale_mode, use_avg_masses=use_avg_masses)
    a_gev_inv = -T[0, 0] / (8.0 * np.pi * (Mh + ml))
    return a_gev_inv * C.HBARC_GEV_FM


def find_pole(E_guess, sector="0_1/2", spin="0+", sheets=(1, 0, 0), params=None, scale_mode="hqss", use_avg_masses=True):
    """Find pole sqrt(s) = M - i Gamma/2 of det(I - V(s) G(s)) = 0 on specified Riemann sheet."""
    if params is None:
        params = LIU2012_PARAMS
    p_eff, M_bar = scale_params_hqss(params, spin=spin, scale_mode=scale_mode)
    channels, coeffs = get_channel_spec(sector=sector, spin=spin, use_avg_masses=use_avg_masses)
    n = len(channels)

    def det_func(x):
        E = x[0] + 1j * x[1]
        s = E * E
        V = np.zeros((n, n), dtype=np.complex128)
        for i in range(n):
            for j in range(i, n):
                val = V_swave_element(s, channels[i][0], channels[i][1], channels[j][0], channels[j][1],
                                      coeffs[(i, j)], params=p_eff, M_bar=M_bar)
                V[i, j] = val
                V[j, i] = val
        G = np.diag([loop_G(s, Mh, ml, a_tilde=p_eff["a_tilde"], mu=LIU2012_MU, sheet=sheets[i])
                     for i, (Mh, ml) in enumerate(channels)])
        d = np.linalg.det(np.eye(n, dtype=np.complex128) - V @ G)
        return [d.real, d.imag]

    sol = root(det_func, [E_guess.real, E_guess.imag], tol=1e-12)
    E_pole = sol.x[0] + 1j * sol.x[1]
    s_pole = E_pole * E_pole

    # Extract pole couplings |g_i| from residue of T_{ii}(s) ~ g_i^2 / (s_pole - s)
    eps = 1e-6
    T_p = T_matrix(s_pole + eps, sector=sector, spin=spin, params=params, sheets=sheets,
                   scale_mode=scale_mode, use_avg_masses=use_avg_masses)
    T_m = T_matrix(s_pole - eps, sector=sector, spin=spin, params=params, sheets=sheets,
                   scale_mode=scale_mode, use_avg_masses=use_avg_masses)
    # Near s_pole: T(s) ~ -R/(s - s_pole) -> (s_pole - s) * T(s) = R = g_i g_j
    # Better: contour integral around s_pole
    r = 1e-4
    npts = 32
    thetas = np.linspace(0, 2 * np.pi, npts, endpoint=False)
    res = np.zeros((n, n), dtype=np.complex128)
    for th in thetas:
        ds = r * np.exp(1j * th)
        Ts = T_matrix(s_pole + ds, sector=sector, spin=spin, params=params, sheets=sheets,
                      scale_mode=scale_mode, use_avg_masses=use_avg_masses)
        res += (-ds) * Ts
    res /= npts
    couplings = np.sqrt(np.diag(res))
    return E_pole, np.abs(couplings), sol.success


def sample_liu2012_params(n_samples=60, seed=42):
    rng = np.random.default_rng(seed)
    samples = []
    for _ in range(n_samples):
        p = dict(LIU2012_PARAMS)
        for k, err in LIU2012_ERRS.items():
            p[k] = LIU2012_PARAMS[k] + rng.normal(0.0, err)
        samples.append(p)
    return samples


def coupled_channel_swave_ff(s, spin="0+", params=None, scale_mode="hqss", use_avg_masses=True):
    """Chiral-limit coupled-channel S-wave form-factor shape vector f_i(s) / P(q^2).

    From arXiv:2509.12133 Eq. (12) and arXiv:2605.03021 Eqs. (15)-(16):
      (f_{D(*)pi}, f_{D(*)eta}, f_{D_s(*) Kbar})^T = T^{I=1/2}(s) @ (sqrt(3/2), 1/sqrt(6), 1)^T.
    Note: Exact coupled-channel unitarity Im f_i = -sum_k T^*_{ik} rho_k f_k is satisfied
    automatically since T - T^* = -2i T^* rho T!
    """
    T = T_matrix(s, sector="0_1/2", spin=spin, params=params, scale_mode=scale_mode, use_avg_masses=use_avg_masses)
    c_vec = np.array([np.sqrt(1.5), 1.0 / np.sqrt(6.0), 1.0], dtype=np.complex128)
    return T @ c_vec


def check_unitarity(s, sector="0_1/2", spin="0+", scale_mode="hqss"):
    """Verify exact coupled-channel optical theorem: T - T^dagger = -2i T^dagger rho T."""
    channels, _ = get_channel_spec(sector=sector, spin=spin)
    n = len(channels)
    T = T_matrix(s, sector=sector, spin=spin, scale_mode=scale_mode)
    rho = np.zeros((n, n), dtype=np.complex128)
    for i, (Mh, ml) in enumerate(channels):
        if s > (Mh + ml) ** 2:
            q = np.sqrt(kallen(s, Mh * Mh, ml * ml)) / (2.0 * np.sqrt(s))
            rho[i, i] = q / (8.0 * np.pi * np.sqrt(s))
    lhs = (T - T.conj().T) / (2j)
    rhs = -T.conj().T @ rho @ T
    return np.max(np.abs(lhs - rhs)) / (np.max(np.abs(T)) + 1e-30)


def check_adler_zero(spin="0+", params=None, scale_mode="hqss"):
    """Locate Adler zero of Re V_{Dpi->Dpi}(s) and Re T_{Dpi->Dpi}(s) near s = M_D^2 - M_pi^2."""
    channels, coeffs = get_channel_spec(sector="0_1/2", spin=spin)
    MD, mpi = channels[0]
    p_eff, M_bar = scale_params_hqss(params or LIU2012_PARAMS, spin=spin, scale_mode=scale_mode)
    s_lo = MD * MD - mpi * mpi

    # Scan around s_lo for V_11(s) = 0 and T_11(s) = 0 (real below threshold)
    def v11(s):
        return V_swave_element(s, MD, mpi, MD, mpi, coeffs[(0, 0)], params=p_eff, M_bar=M_bar).real

    def t11(s):
        return T_matrix(s, sector="0_1/2", spin=spin, params=params, scale_mode=scale_mode)[0, 0].real

    # Find zero of v11 using bisection/root
    sv = root(lambda x: v11(x[0]), [s_lo], tol=1e-12).x[0]
    st = root(lambda x: t11(x[0]), [s_lo], tol=1e-12).x[0]
    return {
        "s_Adler_LO": s_lo,
        "sqrt_s_LO": np.sqrt(s_lo),
        "s_zero_V11": sv,
        "s_zero_T11": st,
        "rel_shift_V11": abs(sv - s_lo) / s_lo,
        "rel_shift_T11": abs(st - s_lo) / s_lo,
    }


def self_test():
    print("=== UChPT Self-Test (Liu 2012 / Albaladejo 2016 / Du 2017) ===")
    print("Scattering lengths [fm] (spin 0+, compare Liu2012 Tables VII & VIII):")
    targets = {
        "-1_1": "-0.20(1)",
        "-1_0": "0.84(15)",
        "2_1/2": "-0.18(1)",
        "0_3/2": "-0.100(2)",
        "1_1": "-0.002(1)",
        "0_1/2": "0.37(+3/-2)",
        "1_0": "-0.84(+17/-22)",
    }
    for sec, tgt in targets.items():
        a = scattering_length_fm(sec, spin="0+")
        print(f"  ({sec:5s}): {a.real:+.4f} {a.imag:+.4f}i fm   [Liu2012: {tgt}]")

    print("\nPoles (0+, compare Albaladejo 2016 Table I & Liu 2012):")
    for label, sec, sheets, guess in [
        ("D_s0*(2317)", "1_0", (0, 0), 2.315 + 0j),
        ("D_0*(2100)", "0_1/2", (1, 0, 0), 2.105 - 0.102j),
        ("D_0*(2450)", "0_1/2", (1, 1, 0), 2.451 - 0.134j),
    ]:
        E, g, ok = find_pole(guess, sector=sec, spin="0+", sheets=sheets)
        print(f"  {label:12s}: sqrt(s) = {E.real*1000:.2f} {E.imag*1000:+.2f}i MeV, |g| = {np.round(g, 2)} GeV (ok={ok})")

    print("\nPoles (1+ HQSS partners, compare Du 2017 Tables I & II):")
    for mode in ["fixed", "hqss"]:
        print(f"  [scale_mode={mode}]")
        for label, sec, sheets, guess in [
            ("D_s1(2460)", "1_0", (0, 0), 2.456 + 0j),
            ("D_1(2250)", "0_1/2", (1, 0, 0), 2.247 - 0.107j),
            ("D_1(2550)", "0_1/2", (1, 1, 0), 2.555 - 0.203j),
        ]:
            E, g, ok = find_pole(guess, sector=sec, spin="1+", sheets=sheets, scale_mode=mode)
            print(f"    {label:12s}: sqrt(s) = {E.real*1000:.2f} {E.imag*1000:+.2f}i MeV, |g| = {np.round(g, 2)} GeV (ok={ok})")

    print("\nCoupled-channel unitarity residuals:")
    for s_test in [2.10**2, 2.43**2, 2.60**2, 3.00**2]:
        r0 = check_unitarity(s_test, "0_1/2", "0+")
        r1 = check_unitarity(s_test, "0_1/2", "1+", scale_mode="hqss")
        print(f"  sqrt(s)={np.sqrt(s_test):.2f} GeV: 0+ res={r0:.2e}, 1+ res={r1:.2e}")

    print("\nAdler zero check (0+ Dpi):")
    az = check_adler_zero("0+")
    for k, v in az.items():
        print(f"  {k}: {v:.6f}")


if __name__ == "__main__":
    self_test()
