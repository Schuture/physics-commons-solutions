"""Relativistic kinematics, Wigner rotations, spherical harmonics, CG coefficients,
and two-neutron K-matrix / scattering amplitude conventions matching
Draper et al. (2023) [arXiv:2303.10219] and Schaaf & Sharpe (2025/2026) [arXiv:2512.24508].

Units: neutron mass M_N = 1.0 unless stated otherwise.
"""

from functools import lru_cache
import math
import numpy as np


# ---------------------------------------------------------------------------
# Smooth cutoff function H(k) [2512.24508 Sec. 2.5]
# ---------------------------------------------------------------------------

def smooth_J(z):
    """Standard RFT C^infty transition function J(z) on R (vectorized)."""
    z_arr = np.asarray(z, dtype=np.float64)
    out = np.zeros_like(z_arr)
    mid = (z_arr > 0.0) & (z_arr < 1.0)
    zm = z_arr[mid]
    # Guard against underflow warnings in exp(-1/zm * exp(-1/(1-zm)))
    with np.errstate(over="ignore", under="ignore"):
        arg = -np.exp(-1.0 / (1.0 - zm)) / zm
        out[mid] = np.exp(arg)
    out[z_arr >= 1.0] = 1.0
    return float(out) if np.ndim(z) == 0 else out


def cutoff_H(sigma_k, m_n=1.0, m_pi=0.15, eps_H=0.0):
    """Subthreshold smooth cutoff H(k) = J(z(sigma_k)) [2512.24508 eq. (2.21)].

    For complex sigma_k (used only in checks), H is defined to be 1 when Re(sigma_k) >= 4 m_n^2;
    for the hybrid contour, H is only evaluated on real sigma_k < 4 m_n^2 where it is real.
    """
    sigma_thr = 4.0 * m_n * m_n
    sigma_lhc = sigma_thr - m_pi * m_pi
    if np.iscomplexobj(sigma_k):
        s_arr = np.asarray(sigma_k, dtype=np.complex128)
        out = np.ones_like(s_arr)
        sub = s_arr.real < sigma_thr
        if np.any(sub):
            z = (1.0 + eps_H) * (s_arr[sub].real - sigma_lhc) / (sigma_thr - sigma_lhc)
            out[sub] = smooth_J(z)
        return complex(out) if np.ndim(sigma_k) == 0 else out
    z = (1.0 + eps_H) * (np.asarray(sigma_k, dtype=np.float64) - sigma_lhc) / (sigma_thr - sigma_lhc)
    return smooth_J(z)


def k_max_from_cutoff(E_star, m_n=1.0, m_pi=0.15, eps_H=0.0):
    """Spectator momentum where H(k) hits zero (z = 0 -> sigma_k = sigma_lhc)."""
    sigma_lhc = 4.0 * m_n * m_n - m_pi * m_pi
    omega_max = (E_star * E_star + m_n * m_n - sigma_lhc) / (2.0 * E_star)
    if omega_max <= m_n:
        return 0.0
    return math.sqrt(omega_max * omega_max - m_n * m_n)


def k_thr_from_E(E_star, m_n=1.0):
    """Spectator momentum where pair sits at threshold sigma_k = 4 m_n^2."""
    omega_thr = (E_star * E_star - 3.0 * m_n * m_n) / (2.0 * E_star)
    if omega_thr <= m_n:
        return 0.0
    return math.sqrt(omega_thr * omega_thr - m_n * m_n)


# ---------------------------------------------------------------------------
# Relativistic kinematics (supports both real and complex E, p, k)
# ---------------------------------------------------------------------------

def omega_of_k(k, m_n=1.0):
    """On-shell energy sqrt(k^2 + m_n^2) with principal branch (Re >= 0)."""
    return np.sqrt(np.asarray(k) ** 2 + m_n * m_n)


def sigma_of_k(E, P_vec, k_vec, m_n=1.0):
    """Pair invariant mass squared sigma_k = (E - omega_k)^2 - |P - k|^2."""
    k_vec = np.asarray(k_vec)
    P_vec = np.asarray(P_vec)
    wk = np.sqrt(np.sum(k_vec * k_vec, axis=-1) + m_n * m_n)
    Pmk = P_vec - k_vec
    return (E - wk) ** 2 - np.sum(Pmk * Pmk, axis=-1)


def sigma_of_kmag(E_star, k, m_n=1.0):
    """CM-frame (P=0) pair invariant mass squared sigma_k = (E* - omega_k)^2 - k^2."""
    wk = np.sqrt(k * k + m_n * m_n)
    return (E_star - wk) ** 2 - k * k


def qstar_of_sigma(sigma, m_n=1.0):
    """Pair CM momentum q* = sqrt(sigma/4 - m_n^2) with Im(q*) >= 0 branch."""
    val = 0.25 * np.asarray(sigma, dtype=np.complex128) - m_n * m_n
    q = np.sqrt(val)
    # Enforce Im(q) >= 0 (and Re(q) >= 0 on positive real axis)
    q = np.where((q.imag < 0.0) | ((q.imag == 0.0) & (q.real < 0.0)), -q, q)
    return complex(q) if np.ndim(sigma) == 0 else q


def boost_to_cmf(four_vec, beta):
    """Boost four_vec = (E, vec_p) by velocity -beta (into frame moving at +beta).

    Works for real or complex four_vec and beta (for analytic continuation in CMF).
    """
    p0 = four_vec[..., 0]
    pv = four_vec[..., 1:]
    b2 = np.sum(beta * beta, axis=-1)
    # Avoid 0/0 when beta -> 0 using identity (gamma - 1)/b2 = gamma^2 / (gamma + 1)
    gamma = 1.0 / np.sqrt(1.0 - b2)
    coef = gamma * gamma / (gamma + 1.0)
    bp = np.sum(beta * pv, axis=-1)
    p0_p = gamma * (p0 - bp)
    pv_p = pv + (coef * bp - gamma * p0)[..., None] * beta
    return np.concatenate([p0_p[..., None], pv_p], axis=-1)


def boost_from_cmf(four_vec_star, beta):
    """Boost from pair CMF back to lab frame (velocity +beta)."""
    return boost_to_cmf(four_vec_star, -beta)


# ---------------------------------------------------------------------------
# Pauli matrices, Wigner rotations, and D^(j)(R) matrices
# ---------------------------------------------------------------------------

SIGMA_X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
SIGMA_Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
SIGMA_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
SIGMA_VEC = np.array([SIGMA_X, SIGMA_Y, SIGMA_Z], dtype=np.complex128)
EYE2 = np.eye(2, dtype=np.complex128)


def wigner_D_half_axis_angle(n_vec, cos_theta):
    """Compute D^(1/2)(R) = exp(-i theta/2 n_hat . sigma) = cos(theta/2) I - i sin(theta/2) n_hat . sigma.

    Here n_vec is unnormalized n_hat * sin_factor, assumed parallel to n_hat.
    For smooth analytic behavior at theta -> 0, use direct half-angle formulas.
    """
    ct = np.clip(np.real(cos_theta), -1.0, 1.0)
    c_half = math.sqrt(max(0.0, 0.5 * (1.0 + ct)))
    s_half = math.sqrt(max(0.0, 0.5 * (1.0 - ct)))
    norm = np.linalg.norm(n_vec)
    if norm < 1e-15 or s_half < 1e-15:
        return EYE2.copy()
    nh = n_vec / norm
    return c_half * EYE2 - 1.0j * s_half * (nh[0] * SIGMA_X + nh[1] * SIGMA_Y + nh[2] * SIGMA_Z)


def wigner_rotation_D_half(beta_pair, beta_part, inverse=False):
    """Direct algebraic formula for D^(1/2)(R_{k,p}) or D^(1/2)(R_{k,p}^{-1}) [2512.24508 eq. (2.15)].

    Using the exact singularity-free spinor identity (no division by |beta1 x beta2| or sin(theta)!):
        cos(theta/2) = (1 + g1 + g2 + g') / sqrt(2 (1+g1)(1+g2)(1+g'))
        sin(theta/2) n_hat = - g1 g2 (beta1 x beta2) / sqrt(2 (1+g1)(1+g2)(1+g'))
    Check: c_half^2 + |s_half n_hat|^2 = 1 identically (algebraically, even for complex beta1, beta2!).
    Here beta1 = beta_{P-k}, beta2 = beta_p, and g' = g1 g2 (1 - beta1 . beta2).
    Let's verify this matches eq. (2.15) of 2512.24508:
        2 c_half^2 - 1 = (1 + g1 + g2 + g')^2 / ((1+g1)(1+g2)(1+g')) - 1 = cos(theta)!
        direction of n_hat = -(beta1 x beta2) / |beta1 x beta2|!
    If inverse=True, returns D^(1/2)(R^{-1}) = c_half I + i (s_half n_hat) . sigma.
    """
    b1_2 = np.sum(beta_pair * beta_pair)
    b2_2 = np.sum(beta_part * beta_part)
    g1 = 1.0 / np.sqrt(1.0 - b1_2)
    g2 = 1.0 / np.sqrt(1.0 - b2_2)
    gp = g1 * g2 * (1.0 - np.sum(beta_pair * beta_part))
    denom = np.sqrt(2.0 * (1.0 + g1) * (1.0 + g2) * (1.0 + gp))
    c_half = (1.0 + g1 + g2 + gp) / denom
    # Cross product beta1 x beta2 (works for complex 3-vectors too)
    cross = np.array([
        beta_pair[1] * beta_part[2] - beta_pair[2] * beta_part[1],
        beta_pair[2] * beta_part[0] - beta_pair[0] * beta_part[2],
        beta_pair[0] * beta_part[1] - beta_pair[1] * beta_part[0],
    ], dtype=np.complex128)
    s_vec = -(g1 * g2 / denom) * cross
    sign = +1.0j if inverse else -1.0j
    return c_half * EYE2 + sign * (s_vec[0] * SIGMA_X + s_vec[1] * SIGMA_Y + s_vec[2] * SIGMA_Z)


def wigner_rotation_matrix_SO3(beta_pair, beta_part):
    """Return 3x3 SO(3) matrix R_{k,p} corresponding to D^(1/2)(R_{k,p}).

    Verified by R_{ij} = (1/2) Tr[sigma_i D sigma_j D^dag].
    """
    D = wigner_rotation_D_half(beta_pair, beta_part, inverse=False)
    Dd = D.conj().T
    R = np.zeros((3, 3), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            R[i, j] = np.real(0.5 * np.trace(SIGMA_VEC[i] @ D @ SIGMA_VEC[j] @ Dd))
    return R


def rotation_D_half_euler(alpha, beta, gamma):
    """Standard Rose/Edmonds D^(1/2)_{m' m}(alpha, beta, gamma) = <m'|e^{-i a Jz} e^{-i b Jy} e^{-i g Jz}|m>."""
    cb = math.cos(0.5 * beta)
    sb = math.sin(0.5 * beta)
    ea_p = np.exp(-0.5j * alpha)
    ea_m = np.exp(+0.5j * alpha)
    eg_p = np.exp(-0.5j * gamma)
    eg_m = np.exp(+0.5j * gamma)
    return np.array([
        [ea_p * cb * eg_p, -ea_p * sb * eg_m],
        [ea_m * sb * eg_p,  ea_m * cb * eg_m],
    ], dtype=np.complex128)


def wigner_d_small(j, m1, m2, beta):
    """Small Wigner d^j_{m1, m2}(beta) = <j m1| exp(-i beta J_y) |j m2> (integer or half-integer j)."""
    j2 = int(round(2 * j))
    m1_2 = int(round(2 * m1))
    m2_2 = int(round(2 * m2))
    jm1 = (j2 + m1_2) // 2
    jm1m = (j2 - m1_2) // 2
    jm2 = (j2 + m2_2) // 2
    jm2m = (j2 - m2_2) // 2
    pref = math.sqrt(math.factorial(jm1) * math.factorial(jm1m) * math.factorial(jm2) * math.factorial(jm2m))
    k_min = max(0, (m2_2 - m1_2) // 2)
    k_max = min(jm1m, jm2)
    cb = math.cos(0.5 * beta)
    sb = math.sin(0.5 * beta)
    total = 0.0
    for k in range(k_min, k_max + 1):
        denom = (
            math.factorial(jm1m - k)
            * math.factorial(jm2 - k)
            * math.factorial(k)
            * math.factorial(k + (m1_2 - m2_2) // 2)
        )
        p_c = j2 - k - (k + (m1_2 - m2_2) // 2)
        # Wait: standard Wigner formula:
        # (-1)^{k + m1 - m2} cos^{2j + m2 - m1 - 2k}(b/2) sin^{m1 - m2 + 2k}(b/2)
        pc = jm2 + jm1m - 2 * k
        ps = (m1_2 - m2_2) // 2 + 2 * k
        total += ((-1) ** (k + (m1_2 - m2_2) // 2)) * (cb ** pc) * (sb ** ps) / denom
    return pref * total


def rotation_D_j_euler(j, alpha, beta, gamma):
    """Wigner D^j_{m' m}(alpha, beta, gamma), rows/cols ordered m = j, j-1, ..., -j."""
    j2 = int(round(2 * j))
    dim = j2 + 1
    ms = [j - idx for idx in range(dim)]
    D = np.zeros((dim, dim), dtype=np.complex128)
    for i, mp in enumerate(ms):
        for k, m in enumerate(ms):
            D[i, k] = np.exp(-1.0j * mp * alpha) * wigner_d_small(j, mp, m, beta) * np.exp(-1.0j * m * gamma)
    return D


def rotation_align_to_z(vec):
    """Euler angles (alpha=0, beta=-theta, gamma=-phi) such that R(vec) = |vec| z_hat [2512.24508 fn. 8]."""
    v = np.asarray(vec, dtype=np.float64)
    r = np.linalg.norm(v)
    if r < 1e-15:
        return (0.0, 0.0, 0.0)
    theta = math.acos(np.clip(v[2] / r, -1.0, 1.0))
    phi = math.atan2(v[1], v[0])
    return (0.0, -theta, -phi)


def euler_to_SO3(alpha, beta, gamma):
    """Active 3x3 SO(3) matrix R_z(alpha) R_y(beta) R_z(gamma)."""
    ca, sa = math.cos(alpha), math.sin(alpha)
    cb, sb = math.cos(beta), math.sin(beta)
    cg, sg = math.cos(gamma), math.sin(gamma)
    Rz_a = np.array([[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]])
    Ry_b = np.array([[cb, 0.0, sb], [0.0, 1.0, 0.0], [-sb, 0.0, cb]])
    Rz_g = np.array([[cg, -sg, 0.0], [sg, cg, 0.0], [0.0, 0.0, 1.0]])
    return Rz_a @ Ry_b @ Rz_g


# ---------------------------------------------------------------------------
# Harmonic polynomials cY_{lm}(r) = sqrt(4 pi) r^l Y_{lm}(r_hat)
# and standard complex spherical harmonics Y_{lm}(r_hat)
# Ordering: m = +l, l-1, ..., -l (matches 2512.24508!)
# ---------------------------------------------------------------------------

def calY_lm_complex(l, m, vec):
    """Harmonic polynomial cY_{lm}(vec) = sqrt(4 pi) |vec|^l Y_{lm}(hat{vec}), complex Condon-Shortley.

    Implemented explicitly for l = 0, 1, 2 (exact polynomials in x, y, z; works for complex vec!).
    """
    x, y, z = vec[0], vec[1], vec[2]
    if l == 0:
        return 1.0 + 0.0j
    if l == 1:
        if m == 1:
            return -math.sqrt(1.5) * (x + 1.0j * y)
        if m == 0:
            return math.sqrt(3.0) * z
        if m == -1:
            return math.sqrt(1.5) * (x - 1.0j * y)
    if l == 2:
        r2 = x * x + y * y + z * z
        if m == 2:
            return math.sqrt(15.0 / 8.0) * (x + 1.0j * y) ** 2
        if m == 1:
            return -math.sqrt(15.0 / 2.0) * z * (x + 1.0j * y)
        if m == 0:
            return math.sqrt(5.0 / 4.0) * (3.0 * z * z - r2)
        if m == -1:
            return math.sqrt(15.0 / 2.0) * z * (x - 1.0j * y)
        if m == -2:
            return math.sqrt(15.0 / 8.0) * (x - 1.0j * y) ** 2
    raise ValueError(f"Unsupported (l, m) = ({l}, {m})")


def calY_conj_lm_complex(l, m, vec):
    """Holomorphic continuation of [cY_{lm}(vec)]* = cY_{lm}(vec)* for real vec,
    replacing x, y, z directly (NOT conjugating complex k*, p* magnitudes in continuation!).
    """
    x, y, z = vec[0], vec[1], vec[2]
    if l == 0:
        return 1.0 + 0.0j
    if l == 1:
        if m == 1:
            return -math.sqrt(1.5) * (x - 1.0j * y)
        if m == 0:
            return math.sqrt(3.0) * z
        if m == -1:
            return math.sqrt(1.5) * (x + 1.0j * y)
    if l == 2:
        r2 = x * x + y * y + z * z
        if m == 2:
            return math.sqrt(15.0 / 8.0) * (x - 1.0j * y) ** 2
        if m == 1:
            return -math.sqrt(15.0 / 2.0) * z * (x - 1.0j * y)
        if m == 0:
            return math.sqrt(5.0 / 4.0) * (3.0 * z * z - r2)
        if m == -1:
            return math.sqrt(15.0 / 2.0) * z * (x + 1.0j * y)
        if m == -2:
            return math.sqrt(15.0 / 8.0) * (x + 1.0j * y) ** 2
    raise ValueError(f"Unsupported (l, m) = ({l}, {m})")


def Y_lm_complex(l, m, theta, phi=0.0):
    """Standard Condon-Shortley complex spherical harmonic Y_{lm}(theta, phi) for arbitrary integer l."""
    from scipy.special import lpmv
    abs_m = abs(m)
    if abs_m > l:
        return 0.0 + 0.0j
    norm = math.sqrt((2 * l + 1) / (4.0 * math.pi) * math.factorial(l - abs_m) / math.factorial(l + abs_m))
    # scipy.special.lpmv includes the (-1)^abs_m Condon-Shortley phase!
    val = norm * lpmv(abs_m, l, math.cos(theta)) * np.exp(1.0j * abs_m * phi)
    if m < 0:
        val = ((-1) ** abs_m) * np.conj(val)
    return complex(val)


# Transformation matrix T^{c->r} for l <= 1 ordering {(0,0), (1,1), (1,0), (1,-1)} [2512.24508 eq. (A.16)]
T_C_TO_R_4 = (1.0 / math.sqrt(2.0)) * np.array([
    [math.sqrt(2.0), 0.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 1.0j],
    [0.0, 0.0, math.sqrt(2.0), 0.0],
    [0.0, 1.0, 0.0, 1.0j],
], dtype=np.complex128)


# ---------------------------------------------------------------------------
# Exact SU(2) Clebsch-Gordan coefficients <j1 m1, j2 m2 | J M> (Condon-Shortley)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=None)
def clebsch_gordan(j1, m1, j2, m2, J, M):
    """Exact Condon-Shortley SU(2) Clebsch-Gordan coefficient <j1 m1, j2 m2 | J M> via Racah formula."""
    j1_2 = int(round(2 * j1))
    m1_2 = int(round(2 * m1))
    j2_2 = int(round(2 * j2))
    m2_2 = int(round(2 * m2))
    J_2 = int(round(2 * J))
    M_2 = int(round(2 * M))
    if m1_2 + m2_2 != M_2:
        return 0.0
    if abs(m1_2) > j1_2 or abs(m2_2) > j2_2 or abs(M_2) > J_2:
        return 0.0
    if J_2 < abs(j1_2 - j2_2) or J_2 > j1_2 + j2_2:
        return 0.0
    if (j1_2 + j2_2 + J_2) % 2 != 0:
        return 0.0
    f = math.factorial
    a = (j1_2 + j2_2 - J_2) // 2
    b = (j1_2 - j2_2 + J_2) // 2
    c = (-j1_2 + j2_2 + J_2) // 2
    d = (j1_2 + j2_2 + J_2) // 2 + 1
    tri = math.sqrt((J_2 + 1) * f(a) * f(b) * f(c) / f(d))
    jp1 = (j1_2 + m1_2) // 2
    jm1 = (j1_2 - m1_2) // 2
    jp2 = (j2_2 + m2_2) // 2
    jm2 = (j2_2 - m2_2) // 2
    JpM = (J_2 + M_2) // 2
    JmM = (J_2 - M_2) // 2
    pref = tri * math.sqrt(f(jp1) * f(jm1) * f(jp2) * f(jm2) * f(JpM) * f(JmM))
    k_min = max(0, (j2_2 - J_2 - m1_2) // 2, (j1_2 + m2_2 - J_2) // 2)
    k_max = min(a, jm1, jp2)
    total = 0.0
    for k in range(k_min, k_max + 1):
        denom = (
            f(k)
            * f(a - k)
            * f(jm1 - k)
            * f(jp2 - k)
            * f((J_2 - j2_2 + m1_2) // 2 + k)
            * f((J_2 - j1_2 - m2_2) // 2 + k)
        )
        total += ((-1) ** k) / denom
    return pref * total


# ---------------------------------------------------------------------------
# Dimer-axis basis conversion: 32-d (l, m, m_sk, m_sa*, m_sb*) <-> 20-d (l=s, m, mu_s, m_sk)
# in the COMPLEX spherical-harmonic basis!
# ---------------------------------------------------------------------------

def basis_32_labels():
    """32-d basis labels (l, m, m_sk, m_sa, m_sb) with m_s in {+0.5, -0.5}."""
    lm_list = [(0, 0), (1, 1), (1, 0), (1, -1)]
    out = []
    for l, m in lm_list:
        for m_sk in (0.5, -0.5):
            for m_sa in (0.5, -0.5):
                for m_sb in (0.5, -0.5):
                    out.append((l, m, m_sk, m_sa, m_sb))
    return out


def basis_20_labels(lmax=1):
    """Dimer {l=s, m, mu_s, m_sk} labels: 2 states for lmax=0, 20 states for lmax=1."""
    out = []
    # l=s=0
    for m_sk in (0.5, -0.5):
        out.append((0, 0, 0, 0, m_sk))  # (l, m, s, mu_s, m_sk)
    if lmax >= 1:
        for m in (1, 0, -1):
            for mu_s in (1, 0, -1):
                for m_sk in (0.5, -0.5):
                    out.append((1, m, 1, mu_s, m_sk))
    return out


def build_C20_from_32(lmax=1):
    """Isometry C^{20<-32} mapping complex dimer-axis (l,m,m_sk,m_sa*,m_sb*) -> (l=s,m,mu_s,m_sk)."""
    b32 = basis_32_labels()
    b20 = basis_20_labels(lmax=lmax)
    C = np.zeros((len(b20), len(b32)), dtype=np.complex128)
    for i, (l, m, s, mu_s, m_sk) in enumerate(b20):
        for j, (l2, m2, m_sk2, m_sa, m_sb) in enumerate(b32):
            if l == l2 and m == m2 and m_sk == m_sk2:
                C[i, j] = clebsch_gordan(0.5, m_sa, 0.5, m_sb, s, mu_s)
    return C


def build_JP_channels(J, P, lmax=1):
    """List of channels (L, Sigma, j, l, s) coupling to total angular momentum J and parity P.

    Parity of three neutrons is P = (-1)^{l + L} * (+1)^3 = (-1)^{l + L}.
    Allowed dimer (j, l, s): (0,0,0) for lmax=0; plus (0,1,1), (1,1,1), (2,1,1) for lmax=1.
    """
    dimers = [(0, 0, 0)]
    if lmax >= 1:
        dimers += [(0, 1, 1), (1, 1, 1), (2, 1, 1)]
    chans = []
    for j, l, s in dimers:
        # Sigma in |j - 1/2|, ..., j + 1/2
        sig_min = abs(j - 0.5)
        sig_max = j + 0.5
        n_sig = int(round(sig_max - sig_min)) + 1
        for k_sig in range(n_sig):
            Sigma = sig_min + k_sig
            # L in |J - Sigma|, ..., J + Sigma
            L_min = int(round(abs(J - Sigma)))
            L_max = int(round(J + Sigma))
            for L in range(L_min, L_max + 1):
                if ((-1) ** (l + L)) == P:
                    chans.append((L, Sigma, j, l, s))
    return chans


def build_channel_couplings(J, M_J, chans, lmax=1):
    """Build exact coupling matrix U[alpha, (M_L, idx20)] = <L M_L, ((l,s)j, 1/2)Sigma; J M_J | M_L, (l,m,s,mu_s,m_sk)>.

    Returns dict: chans -> list of dicts mapping (l, m, s, mu_s, m_sk) -> (M_L, coeff).
    Notice M_L = M_J - (mu_s + m + m_sk) is uniquely determined!
    """
    b20 = basis_20_labels(lmax=lmax)
    b20_idx = {lab: idx for idx, lab in enumerate(b20)}
    result = []
    for L, Sigma, j, l, s in chans:
        entries = []
        for idx, (l2, m, s2, mu_s, m_sk) in enumerate(b20):
            if l2 != l or s2 != s:
                continue
            mu_j = m + mu_s
            if abs(mu_j) > j:
                continue
            cg1 = clebsch_gordan(l, m, s, mu_s, j, mu_j)
            if cg1 == 0.0:
                continue
            M_Sig = mu_j + m_sk
            if abs(M_Sig) > Sigma:
                continue
            cg2 = clebsch_gordan(j, mu_j, 0.5, m_sk, Sigma, M_Sig)
            if cg2 == 0.0:
                continue
            M_L = M_J - M_Sig
            if abs(M_L) > L:
                continue
            cg3 = clebsch_gordan(L, M_L, Sigma, M_Sig, J, M_J)
            if cg3 == 0.0:
                continue
            entries.append((idx, int(round(M_L)), cg1 * cg2 * cg3))
        result.append(entries)
    return result


# ---------------------------------------------------------------------------
# Two-neutron phase shifts, K2, M2, rho_2, rho_tilde [2512.24508 Sec. 2.3 & 5.1]
# ---------------------------------------------------------------------------

def qcotd_schaaf_sharpe(j, l, s, q2, m_n=1.0):
    """q^{2l+1} cot(delta^{(j,l,s)}(q)) in units of m_n^{2l+1} from [2512.24508 eq. (5.1)-(5.4)]."""
    q2_dim = q2 / (m_n * m_n)
    if (j, l, s) == (0, 0, 0):
        val = -0.63576 - 0.08711 / (q2_dim - 0.13201) + 0.46267 * q2_dim
    elif (j, l, s) == (0, 1, 1):
        val = -0.08878 - 0.00973 / (q2_dim - 0.10417) - 0.62487 * q2_dim + 1.40252 * q2_dim ** 2
    elif (j, l, s) == (1, 1, 1):
        val = -0.01107 - 0.46700 * q2_dim - 4.71890 * q2_dim ** 2 + 20.14850 * q2_dim ** 3
    elif (j, l, s) == (2, 1, 1):
        val = 0.03137 + 0.23995 * q2_dim + 7.03364 * q2_dim ** 2 - 10.26176 * q2_dim ** 3
    else:
        raise ValueError(f"Unknown channel (j, l, s) = ({j}, {l}, {s})")
    return val * (m_n ** (2 * l + 1))


def make_ere_model(a_dict, r_dict=None, m_n=1.0):
    """Construct simple ERE model q^{2l+1} cot(delta) = -1/a + (1/2) r q^2."""
    r_dict = r_dict or {}

    def qcotd(j, l, s, q2, m_n=m_n):
        a = a_dict[(j, l, s)]
        r = r_dict.get((j, l, s), 0.0)
        return -1.0 / a + 0.5 * r * q2

    return qcotd


def M2Q_channel(j, l, s, sigma_k, qcotd_fn=qcotd_schaaf_sharpe, m_n=1.0):
    """Q-form two-body amplitude M_2^Q = M_2 / (q*)^{2l} = 16 pi sqrt(sigma) / (q^{2l+1} cot(delta) - i (q*)^{2l+1}).

    Completely smooth at threshold q* = 0!
    Branch: Im(q*) >= 0 (so above threshold -i q* is imaginary; below threshold q* = i |q*|, so -i q* = +|q*|).
    """
    q2 = 0.25 * sigma_k - m_n * m_n
    q = qstar_of_sigma(sigma_k, m_n=m_n)
    sqrt_s = np.sqrt(np.asarray(sigma_k, dtype=np.complex128))
    qc = qcotd_fn(j, l, s, q2, m_n=m_n)
    denom = qc - 1.0j * (q ** (2 * l + 1))
    return 16.0 * math.pi * sqrt_s / denom


def K2Q_inv_channel(j, l, s, sigma_k, qcotd_fn=qcotd_schaaf_sharpe, m_n=1.0, m_pi=0.15, eps_H=0.0):
    """Q-form (K_2^Q)^{-1} = [q^{2l+1} cot(delta) + |q*|^{2l+1} (1 - H)] / (16 pi sqrt(sigma))."""
    q2 = 0.25 * sigma_k - m_n * m_n
    sqrt_s = np.sqrt(np.asarray(sigma_k, dtype=np.complex128))
    H = cutoff_H(sigma_k, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
    qc = qcotd_fn(j, l, s, q2, m_n=m_n)
    # Note: for subthreshold (q2.real < 0), -i q = |q| > 0; wait: for l=1, |q|^3 = (-q2)^{3/2} = +i q^3!
    # Check: q = i |q| -> q^3 = -i |q|^3 -> -i q^3 = -|q|^3!
    # WHOA! Good catch! Check [2512.24508 eq. (2.20)] in Q-form:
    # M2^{-1} = K2^{-1} + rho_tilde; M2_Q^{-1} = q^{2l} M2^{-1} = [q^{2l+1} cot(delta) - i q^{2l+1}] / (16 pi sqrt(sigma)).
    # For l=1, below threshold q = i |q|, so -i q^3 = -|q|^3!
    # Therefore rho_tilde^Q = (-i q^{2l+1} H) / (16 pi sqrt(sigma)), and (K2^Q)^{-1} = [q^{2l+1} cot(delta) - i q^{2l+1}(1-H)] / (16 pi sqrt(sigma))!
    # Verify: (K2^Q)^{-1} + rho_tilde^Q = (M2^Q)^{-1} identically for ALL l and ALL sigma_k!
    q = qstar_of_sigma(sigma_k, m_n=m_n)
    sub = np.asarray(sigma_k).real < 4.0 * m_n * m_n
    subterm = np.where(sub, -1.0j * (q ** (2 * l + 1)) * (1.0 - H), 0.0)
    return (qc + subterm) / (16.0 * math.pi * sqrt_s)


def rho_tilde_Q(l, sigma_k, m_n=1.0, m_pi=0.15, eps_H=0.0):
    """Q-form modified phase space rho_tilde^Q(l, sigma) = -i q*^{2l+1} H(sigma) / (16 pi sqrt(sigma)).

    Matches 2303.10219 eq. (4.4) via rho_tilde = -i bold_rho:
      Above threshold (H=1): -i q*^{2l+1} / (16 pi sqrt(sigma))
      Below threshold (q* = i|q*|): (-i)(i|q*|)^{2l+1} H / (16 pi sqrt(sigma)) = (-1)^l |q*|^{2l+1} H / (16 pi sqrt(sigma))
    And satisfies (K_2^Q)^{-1} + rho_tilde^Q = (M_2^Q)^{-1} identically!
    """
    q = qstar_of_sigma(sigma_k, m_n=m_n)
    sqrt_s = np.sqrt(np.asarray(sigma_k, dtype=np.complex128))
    H = cutoff_H(sigma_k, m_n=m_n, m_pi=m_pi, eps_H=eps_H)
    return -1.0j * (q ** (2 * l + 1)) * H / (16.0 * math.pi * sqrt_s)


def rho2_Q(l, sigma_k, m_n=1.0):
    """Positive-semidefinite on-shell 2-body phase space in Q-form: (q*)^{2l+1} / (16 pi sqrt(sigma)) theta(sigma - 4 m_n^2)."""
    s_real = np.real(sigma_k)
    if np.ndim(s_real) == 0:
        if s_real <= 4.0 * m_n * m_n:
            return 0.0
        q = math.sqrt(0.25 * float(s_real) - m_n * m_n)
        return (q ** (2 * l + 1)) / (16.0 * math.pi * math.sqrt(float(s_real)))
    out = np.zeros_like(s_real, dtype=np.float64)
    pos = s_real > 4.0 * m_n * m_n
    q = np.sqrt(0.25 * s_real[pos] - m_n * m_n)
    out[pos] = (q ** (2 * l + 1)) / (16.0 * math.pi * np.sqrt(s_real[pos]))
    return out
