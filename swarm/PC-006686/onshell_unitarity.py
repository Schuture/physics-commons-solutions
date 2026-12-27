"""Independent on-shell three-body unitarity validator for D_inf^{(u,u), Q, J^P} and
dressed K_{df,3} (alpha_K / T) above the 3 M_N breakup threshold.

Deliberately independent of solver.py, fast_g.py, kernels.py, observables.py, and
kinematics.py's M2Q_channel / rho_tilde_Q / wigner_rotation_D_half implementations:
  - Evaluates the on-shell two-body phase space rho_2^{Q,(l)}(E*; q) and real-E*
    two-neutron amplitude M_2^{Q,(j,l,s)}(E*; q) directly from the analytical
    Schaaf & Sharpe (2025/2026) [arXiv:2512.24508] eqs. (5.1)-(5.4) parameterizations.
  - Evaluates the on-shell one-neutron-exchange discontinuity Delta_G^{Q, J^P}(E*; p, k)
    directly on the b^2 = M_N^2 mass shell from explicit 8x8 lab-frame 3-neutron spin
    permutation, axis-angle Wigner rotations (2512.24508 eq. (2.15)), Lorentz boosts,
    and scipy.special.lpmv spherical harmonics.
  - Integrates all continuum on-shell unitarity integrals strictly over the physical
    open interval [0, k_thr] with piecewise panel splitting at all moving exchange
    branch points {k_lo, k_hi} and quadratic cusp grading at breakpoints and k_thr.
"""

from functools import lru_cache
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from scipy.linalg import expm, lu_factor, lu_solve
from scipy.special import lpmv


# ---------------------------------------------------------------------------
# Independent channel definitions & SU(2) Clebsch-Gordan coefficients
# ---------------------------------------------------------------------------

_SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
_SY = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
_SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
_I2 = np.eye(2, dtype=np.complex128)


@lru_cache(maxsize=None)
def _cg(j1, m1, j2, m2, J, M):
    """Standalone Condon-Shortley Clebsch-Gordan <j1 m1, j2 m2 | J M>."""
    j1_2, m1_2 = int(round(2 * j1)), int(round(2 * m1))
    j2_2, m2_2 = int(round(2 * j2)), int(round(2 * m2))
    J_2, M_2 = int(round(2 * J)), int(round(2 * M))
    if m1_2 + m2_2 != M_2 or abs(m1_2) > j1_2 or abs(m2_2) > j2_2 or abs(M_2) > J_2:
        return 0.0
    if J_2 < abs(j1_2 - j2_2) or J_2 > j1_2 + j2_2 or (j1_2 + j2_2 + J_2) % 2 != 0:
        return 0.0
    f = math.factorial
    a = (j1_2 + j2_2 - J_2) // 2
    b = (j1_2 - j2_2 + J_2) // 2
    c = (-j1_2 + j2_2 + J_2) // 2
    d = (j1_2 + j2_2 + J_2) // 2 + 1
    tri = math.sqrt((J_2 + 1) * f(a) * f(b) * f(c) / f(d))
    pref = tri * math.sqrt(
        f((j1_2 + m1_2) // 2) * f((j1_2 - m1_2) // 2)
        * f((j2_2 + m2_2) // 2) * f((j2_2 - m2_2) // 2)
        * f((J_2 + M_2) // 2) * f((J_2 - M_2) // 2)
    )
    k_min = max(0, (j2_2 - J_2 - m1_2) // 2, (j1_2 + m2_2 - J_2) // 2)
    k_max = min(a, (j1_2 - m1_2) // 2, (j2_2 + m2_2) // 2)
    tot = 0.0
    for k in range(k_min, k_max + 1):
        den = (
            f(k) * f(a - k) * f((j1_2 - m1_2) // 2 - k) * f((j2_2 + m2_2) // 2 - k)
            * f((J_2 - j2_2 + m1_2) // 2 + k) * f((J_2 - j1_2 - m2_2) // 2 + k)
        )
        tot += ((-1) ** k) / den
    return pref * tot


def indep_JP_channels(J, P, lmax=1):
    """Independent channel list (L, Sigma, j, l, s) for total J, parity P = (-1)^{l+L}."""
    dimers = [(0, 0, 0)]
    if lmax >= 1:
        dimers += [(0, 1, 1), (1, 1, 1), (2, 1, 1)]
    chans = []
    for j, l, s in dimers:
        sig_min = abs(j - 0.5)
        n_sig = int(round((j + 0.5) - sig_min)) + 1
        for ks in range(n_sig):
            Sig = sig_min + ks
            for L in range(int(round(abs(J - Sig))), int(round(J + Sig)) + 1):
                if ((-1) ** (l + L)) == P:
                    chans.append((L, Sig, j, l, s))
    return chans


def _indep_basis_20(lmax=1):
    out = [(0, 0, 0, 0, 0.5), (0, 0, 0, 0, -0.5)]
    if lmax >= 1:
        for m in (1, 0, -1):
            for mus in (1, 0, -1):
                for ms in (0.5, -0.5):
                    out.append((1, m, 1, mus, ms))
    return out


# ---------------------------------------------------------------------------
# Independent real-E* two-neutron phase space rho_2^Q and M_2^Q
# ---------------------------------------------------------------------------

def indep_qcotd_nn(j, l, s, q2, m_n=1.0):
    """Independent encoding of Schaaf & Sharpe [2512.24508 eqs. (5.1)-(5.4)]."""
    x = np.asarray(q2, dtype=np.float64) / (m_n * m_n)
    if (j, l, s) == (0, 0, 0):
        v = -0.63576 - 0.08711 / (x - 0.13201) + 0.46267 * x
    elif (j, l, s) == (0, 1, 1):
        v = -0.08878 - 0.00973 / (x - 0.10417) - 0.62487 * x + 1.40252 * x * x
    elif (j, l, s) == (1, 1, 1):
        v = -0.01107 - 0.46700 * x - 4.71890 * x * x + 20.14850 * x * x * x
    elif (j, l, s) == (2, 1, 1):
        v = 0.03137 + 0.23995 * x + 7.03364 * x * x - 10.26176 * x * x * x
    else:
        raise ValueError(f"Unsupported channel {(j, l, s)}")
    return v * (m_n ** (2 * l + 1))


def indep_k_thr(E_star, m_n=1.0):
    """On-shell maximum spectator momentum k_thr where sigma_k = 4 m_n^2."""
    w_thr = (E_star * E_star - 3.0 * m_n * m_n) / (2.0 * E_star)
    if w_thr <= m_n:
        return 0.0
    return math.sqrt(w_thr * w_thr - m_n * m_n)


def indep_exchange_bounds(E_star, p_mag, m_n=1.0):
    """Exact real interval [k_lo(p), k_hi(p)] where exchanged neutron is on shell (b^2 = m_n^2)."""
    wp = math.sqrt(p_mag * p_mag + m_n * m_n)
    Ep = E_star - wp
    sig_p = Ep * Ep - p_mag * p_mag
    if sig_p <= 4.0 * m_n * m_n:
        return (0.0, 0.0)
    gp = Ep / math.sqrt(sig_p)
    bp = p_mag / Ep
    wq = 0.5 * math.sqrt(sig_p)
    qp = math.sqrt(0.25 * sig_p - m_n * m_n)
    w_lo = gp * (wq - bp * qp)
    w_hi = gp * (wq + bp * qp)
    return (math.sqrt(max(0.0, w_lo * w_lo - m_n * m_n)),
            math.sqrt(max(0.0, w_hi * w_hi - m_n * m_n)))


def indep_rho2_Q(chans, E_star, q_arr, m_n=1.0):
    """Independent on-shell 2-body phase space rho_2^{Q,(l)} = q*^{2l+1}/(16 pi sqrt(sigma)) * theta(sigma - 4 m_n^2)."""
    qa = np.atleast_1d(np.asarray(q_arr, dtype=np.float64))
    wq = np.sqrt(qa * qa + m_n * m_n)
    sig = (E_star - wq) ** 2 - qa * qa
    open_m = sig > 4.0 * m_n * m_n
    qs = np.zeros_like(qa)
    qs[open_m] = np.sqrt(0.25 * sig[open_m] - m_n * m_n)
    out = np.zeros((len(qa), len(chans)), dtype=np.float64)
    for a, (L, Sig, j, l, s) in enumerate(chans):
        out[open_m, a] = (qs[open_m] ** (2 * l + 1)) / (16.0 * math.pi * np.sqrt(sig[open_m]))
    return out.reshape(-1)


def indep_M2_Q_real(chans, E_star, q_arr, qcotd_fn=indep_qcotd_nn, m_n=1.0):
    """Independent real-E* physical two-neutron amplitude M_2^{Q,(j,l,s)}(E*; q) on open momenta."""
    qa = np.atleast_1d(np.asarray(q_arr, dtype=np.float64))
    wq = np.sqrt(qa * qa + m_n * m_n)
    sig = (E_star - wq) ** 2 - qa * qa
    q2 = 0.25 * sig - m_n * m_n
    if np.any(q2 < -1e-12):
        raise ValueError("indep_M2_Q_real called on subthreshold momentum")
    qs = np.sqrt(np.maximum(0.0, q2))
    sq_sig = np.sqrt(sig)
    out = np.zeros((len(qa), len(chans)), dtype=np.complex128)
    for a, (L, Sig, j, l, s) in enumerate(chans):
        qc = qcotd_fn(j, l, s, q2, m_n=m_n)
        out[:, a] = (16.0 * math.pi * sq_sig) / (qc - 1.0j * (qs ** (2 * l + 1)))
    return out.reshape(-1)


def indep_measure(q_arr, w_arr, m_n=1.0):
    """Invariant radial measure q^2 / (4 pi^2 omega_q) * w_q."""
    qa = np.asarray(q_arr, dtype=np.float64)
    wa = np.asarray(w_arr, dtype=np.float64)
    return (qa * qa) / (4.0 * math.pi * math.pi * np.sqrt(qa * qa + m_n * m_n)) * wa


# ---------------------------------------------------------------------------
# Independent on-shell exchange discontinuity Delta_G^{Q, J^P}(E*; p, k)
# Built from explicit 8x8 lab spin permutation + axis-angle Wigner rotations
# (Schaaf & Sharpe eq. (2.15)) + scipy.special.lpmv harmonics!
# ---------------------------------------------------------------------------

def _axis_angle_wigner_batch(b1, b2, inverse=False):
    """Vectorized axis-angle D^(1/2)(R(b1, b2)) from 2512.24508 eq. (2.15).

    Uses explicit cos(theta) = (1+g1+g2+g')^2 / ((1+g1)(1+g2)(1+g')) - 1 and
    n_hat = -(b1 x b2) / |b1 x b2| (NOT the spinor formula in kinematics/fast_g).
    """
    b1 = np.asarray(b1, dtype=np.float64)
    b2 = np.asarray(b2, dtype=np.float64)
    g1 = 1.0 / np.sqrt(1.0 - np.sum(b1 * b1, axis=-1))
    g2 = 1.0 / np.sqrt(1.0 - np.sum(b2 * b2, axis=-1))
    gp = g1 * g2 * (1.0 - np.sum(b1 * b2, axis=-1))
    cos_th = (1.0 + g1 + g2 + gp) ** 2 / ((1.0 + g1) * (1.0 + g2) * (1.0 + gp)) - 1.0
    cos_th = np.clip(cos_th, -1.0, 1.0)
    half_th = 0.5 * np.arccos(cos_th)
    ch = np.cos(half_th)
    sh = np.sin(half_th)

    cross = np.cross(b1, b2)
    nc = np.linalg.norm(cross, axis=-1)
    safe = nc > 1e-15
    nhat = np.zeros_like(cross)
    nhat[safe] = -cross[safe] / nc[safe, None]  # n_hat = -(b1 x b2) / |b1 x b2|

    sgn = +1.0j if inverse else -1.0j
    sv = sgn * sh[..., None] * nhat
    out = np.empty(b1.shape[:-1] + (2, 2), dtype=np.complex128)
    out[..., 0, 0] = ch + sv[..., 2]
    out[..., 0, 1] = sv[..., 0] - 1.0j * sv[..., 1]
    out[..., 1, 0] = sv[..., 0] + 1.0j * sv[..., 1]
    out[..., 1, 1] = ch - sv[..., 2]
    return out


def _expm_wigner_single(b1, b2, inverse=False):
    """Scalar scipy.linalg.expm reference for 2512.24508 eq. (2.15) (used for verification)."""
    b1 = np.asarray(b1, dtype=np.float64)
    b2 = np.asarray(b2, dtype=np.float64)
    g1 = 1.0 / math.sqrt(1.0 - float(np.dot(b1, b1)))
    g2 = 1.0 / math.sqrt(1.0 - float(np.dot(b2, b2)))
    gp = g1 * g2 * (1.0 - float(np.dot(b1, b2)))
    cos_th = min(1.0, max(-1.0, (1.0 + g1 + g2 + gp) ** 2 / ((1.0 + g1) * (1.0 + g2) * (1.0 + gp)) - 1.0))
    th = math.acos(cos_th)
    cross = np.cross(b1, b2)
    nc = float(np.linalg.norm(cross))
    if nc < 1e-15 or th < 1e-15:
        return _I2.copy()
    nh = -cross / nc
    sgn = +0.5j if inverse else -0.5j
    return expm(sgn * th * (nh[0] * _SX + nh[1] * _SY + nh[2] * _SZ))


def _lorentz_boost_3vec(e0, v3, beta):
    """Independent Lorentz boost of spatial 3-vector part of (e0, v3) into frame moving at +beta."""
    b2 = np.sum(beta * beta, axis=-1)
    gam = 1.0 / np.sqrt(1.0 - b2)
    bp = np.sum(beta * v3, axis=-1)
    # v' = v + [(gamma - 1)/b^2 (beta.v) - gamma e0] beta, using (gamma-1)/b^2 = gamma^2/(gamma+1)
    return v3 + ((gam * gam / (gam + 1.0)) * bp - gam * e0)[..., None] * beta


def _build_spin_transform_8x8():
    """Fixed 8x8 lab spin permutation G_lab and pair-coupling matrix U_pair (8x8)."""
    # Lab 3-neutron basis: |m_spec, m_a, m_b> with index 4*i_s + 2*i_a + i_b (0=up, 1=dn).
    # Switch: |m_p, m_a', m_b'> = -|m_a, m_k, m_b> -> row=(ma, mk, mb), col=(mk, ma, mb).
    G_lab = np.zeros((8, 8), dtype=np.complex128)
    for ma in range(2):
        for mk in range(2):
            for mb in range(2):
                G_lab[4 * ma + 2 * mk + mb, 4 * mk + 2 * ma + mb] = -1.0

    # U_pair maps |m_spec, m_a, m_b> -> |(s, mu_s), m_spec> for (s, mu_s) in [(0,0),(1,1),(1,0),(1,-1)]
    pair_vecs = [
        np.array([0.0, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0], dtype=np.complex128),
        np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128),
        np.array([0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0], dtype=np.complex128),
        np.array([0.0, 0.0, 0.0, 1.0], dtype=np.complex128),
    ]
    U_pair = np.zeros((8, 8), dtype=np.complex128)
    for ik, pv in enumerate(pair_vecs):
        for ms in range(2):
            for mab in range(4):
                U_pair[2 * ik + ms, 4 * ms + mab] = pv[mab]
    return G_lab, U_pair


_G_LAB_8, _U_PAIR_8 = _build_spin_transform_8x8()


class IndependentDeltaG:
    """100% independent evaluator of the on-shell exchange discontinuity Delta_G^{Q, J^P}(E*; p, k)."""

    def __init__(self, J, P, lmax=1, m_n=1.0, include_wigner=True, fermi_sign=-1.0):
        self.J = float(J)
        self.P = int(P)
        self.lmax = int(lmax)
        self.m_n = float(m_n)
        self.include_wigner = bool(include_wigner)
        self.fermi_sign = float(fermi_sign)
        self.chans = indep_JP_channels(self.J, self.P, lmax=self.lmax)
        self.nc = len(self.chans)
        self.b20 = _indep_basis_20(lmax=self.lmax)
        self.dim20 = len(self.b20)
        self.pref_J = 2.0 * math.pi / (2.0 * self.J + 1.0)

        # Build independent M_J coupling tables
        j2 = int(round(2 * self.J))
        m_js = [self.J - q for q in range(j2 + 1)]
        self.L_mats = []
        self.R_coups = []
        for M_J in m_js:
            Lm = np.zeros((self.nc, self.dim20), dtype=np.float64)
            rc = []
            for a, (L, Sig, j, l, s) in enumerate(self.chans):
                entries = []
                for idx, (l2, m, s2, mus, ms) in enumerate(self.b20):
                    if l2 != l or s2 != s:
                        continue
                    muj = m + mus
                    if abs(muj) > j:
                        continue
                    c1 = _cg(l, m, s, mus, j, muj)
                    if c1 == 0.0:
                        continue
                    MS = muj + ms
                    if abs(MS) > Sig:
                        continue
                    c2 = _cg(j, muj, 0.5, ms, Sig, MS)
                    if c2 == 0.0:
                        continue
                    ML = int(round(M_J - MS))
                    if abs(ML) > L:
                        continue
                    c3 = _cg(L, ML, Sig, MS, self.J, M_J)
                    if c3 == 0.0:
                        continue
                    coef = c1 * c2 * c3
                    entries.append((idx, ML, coef))
                    if ML == 0:
                        Lm[a, idx] += math.sqrt((2 * L + 1) / (4.0 * math.pi)) * coef
                rc.append((L, entries))
            self.L_mats.append(Lm)
            self.R_coups.append(rc)

        # Precompute mapping from 20-d basis to (spin_8_idx, y_idx)
        keys = [(0, 0)] if self.lmax == 0 else [(0, 0), (1, 1), (1, 0), (1, -1)]
        kmap = {k: i for i, k in enumerate(keys)}
        self._sp_idx = np.array([2 * kmap[(s, mus)] + (0 if ms > 0 else 1) for (_, _, s, mus, ms) in self.b20])
        ymap = {(0, 0): 0, (1, 1): 1, (1, 0): 2, (1, -1): 3}
        self._y_idx = np.array([ymap[(l, m)] for (l, m, _, _, _) in self.b20])

    def _eval_pairs_on_shell(self, E_star, pv, kv, x0):
        """Evaluate Delta_G^{Q, J^P}(E*; pv[m], kv[m]) for M active on-shell pairs (|x0| < 1)."""
        M = len(pv)
        sx = np.sqrt(np.maximum(0.0, 1.0 - x0 * x0))
        wp = np.sqrt(pv * pv + self.m_n * self.m_n)
        wk = np.sqrt(kv * kv + self.m_n * self.m_n)

        p_vec = np.zeros((M, 3), dtype=np.float64)
        p_vec[:, 2] = pv
        k_vec = np.zeros((M, 3), dtype=np.float64)
        k_vec[:, 0] = kv * sx
        k_vec[:, 2] = kv * x0
        b_vec = -(p_vec + k_vec)
        wb = np.sqrt(np.sum(b_vec * b_vec, axis=-1) + self.m_n * self.m_n)
        # Sanity check: exchanged neutron is genuinely on shell!
        if np.max(np.abs(wb - (E_star - wp - wk))) > 1e-10:
            raise RuntimeError("On-shell b^2 = m_n^2 constraint violated in IndependentDeltaG")

        beta_Pp = -p_vec / (E_star - wp)[:, None]
        beta_Pk = -k_vec / (E_star - wk)[:, None]
        kp_star = _lorentz_boost_3vec(wk, k_vec, beta_Pp)
        pk_star = _lorentz_boost_3vec(wp, p_vec, beta_Pk)

        # Explicit 8x8 lab-frame spin contraction: U_pair @ Dp^dag @ G_lab @ Dk @ U_pair^dag
        G_lab = (-self.fermi_sign) * _G_LAB_8  # _G_LAB_8 already has -1 sign
        if self.include_wigner:
            Uk = _axis_angle_wigner_batch(beta_Pp, k_vec / wk[:, None], inverse=True)
            Ubp = _axis_angle_wigner_batch(beta_Pp, b_vec / wb[:, None], inverse=True)
            Up = _axis_angle_wigner_batch(beta_Pk, p_vec / wp[:, None], inverse=True)
            Ubk = _axis_angle_wigner_batch(beta_Pk, b_vec / wb[:, None], inverse=True)
            # Tensor products Dp = I2 x Uk x Ubp, Dk = I2 x Up x Ubk -> shape (M, 8, 8)
            Dp = np.einsum("ab,mcd,mef->macebdf", _I2, Uk, Ubp).reshape(M, 8, 8)
            Dk = np.einsum("ab,mcd,mef->macebdf", _I2, Up, Ubk).reshape(M, 8, 8)
            G_dim8 = np.einsum("ij,mjk,kl,mln,on->mio", _U_PAIR_8, np.swapaxes(Dp.conj(), -1, -2), G_lab, Dk, _U_PAIR_8.conj())
        else:
            G_dim8_const = _U_PAIR_8 @ G_lab @ _U_PAIR_8.conj().T
            G_dim8 = np.broadcast_to(G_dim8_const[None, :, :], (M, 8, 8))

        # Harmonic polynomials cY*_{l'm'}(kp*) and cY_{lm}(pk*)
        r15, r3 = math.sqrt(1.5), math.sqrt(3.0)
        y_kp = np.stack([
            np.ones(M, dtype=np.complex128),
            -r15 * (kp_star[:, 0] - 1.0j * kp_star[:, 1]),
            r3 * kp_star[:, 2],
            r15 * (kp_star[:, 0] + 1.0j * kp_star[:, 1]),
        ], axis=-1)
        y_pk = np.stack([
            np.ones(M, dtype=np.complex128),
            -r15 * (pk_star[:, 0] + 1.0j * pk_star[:, 1]),
            r3 * pk_star[:, 2],
            r15 * (pk_star[:, 0] - 1.0j * pk_star[:, 1]),
        ], axis=-1)

        # Assemble (M, dim20, dim20) numerator N_mat
        sp_sub = G_dim8[:, self._sp_idx[:, None], self._sp_idx[None, :]]
        N_mat = sp_sub * y_kp[:, self._y_idx, None] * y_pk[:, None, self._y_idx]

        # Evaluate Y_{L, ML}(acos(x0), 0) independently via scipy.special.lpmv
        y_cache = {}
        F0 = np.zeros((M, self.nc, self.nc), dtype=np.complex128)
        for Lm, rc in zip(self.L_mats, self.R_coups):
            Rm = np.zeros((M, self.nc, self.dim20), dtype=np.float64)
            for a, (La, entries) in enumerate(rc):
                for idx, ML, coef in entries:
                    key = (La, ML)
                    if key not in y_cache:
                        am = abs(ML)
                        norm = math.sqrt((2 * La + 1) / (4.0 * math.pi)
                                         * math.factorial(La - am) / math.factorial(La + am))
                        val = norm * lpmv(am, La, x0)
                        if ML < 0:
                            val = ((-1) ** am) * val
                        y_cache[key] = val
                    Rm[:, a, idx] += coef * y_cache[key]
            LN = np.einsum("ai,mij->maj", Lm, N_mat)
            F0 += np.einsum("maj,mbj->mab", LN, Rm)

        pk2 = 2.0 * pv * kv
        return (self.pref_J * (math.pi / pk2))[:, None, None] * F0

    def eval_rect(self, E_star, p_arr, k_arr):
        """Return (len(p_arr)*nc, len(k_arr)*nc) independent matrix Delta_G^{Q, J^P}(E*; p_i, k_j)."""
        pa = np.atleast_1d(np.asarray(p_arr, dtype=np.float64))
        ka = np.atleast_1d(np.asarray(k_arr, dtype=np.float64))
        Np, Nk, nc = len(pa), len(ka), self.nc
        if nc == 0:
            return np.zeros((0, 0), dtype=np.complex128)
        ii, jj = np.meshgrid(np.arange(Np), np.arange(Nk), indexing="ij")
        ii, jj = ii.ravel(), jj.ravel()
        pv, kv = pa[ii], ka[jj]
        wp = np.sqrt(pv * pv + self.m_n * self.m_n)
        wk = np.sqrt(kv * kv + self.m_n * self.m_n)
        al = (E_star - wp - wk) ** 2 - pv * pv - kv * kv - self.m_n * self.m_n
        pk2 = 2.0 * pv * kv
        valid = (pv > 1e-14) & (kv > 1e-14) & (np.abs(al) < pk2)
        out = np.zeros((Np, Nk, nc, nc), dtype=np.complex128)
        if np.any(valid):
            iv, jv = ii[valid], jj[valid]
            x0 = al[valid] / pk2[valid]
            out[iv, jv] = self._eval_pairs_on_shell(E_star, pv[valid], kv[valid], x0)
        return out.transpose(0, 2, 1, 3).reshape(Np * nc, Nk * nc)

    def eval_pairs_list(self, E_star, p_vec, k_vec):
        """Evaluate Delta_G for matched 1D lists (p_vec[m], k_vec[m]) -> shape (M, nc, nc)."""
        pv = np.asarray(p_vec, dtype=np.float64)
        kv = np.asarray(k_vec, dtype=np.float64)
        M, nc = len(pv), self.nc
        out = np.zeros((M, nc, nc), dtype=np.complex128)
        if M == 0 or nc == 0:
            return out
        wp = np.sqrt(pv * pv + self.m_n * self.m_n)
        wk = np.sqrt(kv * kv + self.m_n * self.m_n)
        al = (E_star - wp - wk) ** 2 - pv * pv - kv * kv - self.m_n * self.m_n
        pk2 = 2.0 * pv * kv
        valid = (pv > 1e-14) & (kv > 1e-14) & (np.abs(al) < pk2)
        if np.any(valid):
            out[valid] = self._eval_pairs_on_shell(E_star, pv[valid], kv[valid], al[valid] / pk2[valid])
        return out


# ---------------------------------------------------------------------------
# Graded piecewise quadrature & exact on-shell unitarity test harness
# ---------------------------------------------------------------------------

def _gl_panel(a, b, n):
    x, w = leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


def _make_graded_panel(x0, x1, n_pts, grade_left=False, grade_right=False):
    """Gauss-Legendre panel on [x0, x1] with optional quadratic u^2 clustering at endpoints."""
    L = x1 - x0
    if L < 1e-14:
        return np.array([]), np.array([])
    if grade_left and grade_right:
        xm = 0.5 * (x0 + x1)
        n1 = n_pts // 2
        n2 = n_pts - n1
        q1, w1 = _make_graded_panel(x0, xm, n1, grade_left=True, grade_right=False)
        q2, w2 = _make_graded_panel(xm, x1, n2, grade_left=False, grade_right=True)
        return np.concatenate([q1, q2]), np.concatenate([w1, w2])
    if grade_left:
        u, wu = _gl_panel(0.0, math.sqrt(L), n_pts)
        return x0 + u * u, 2.0 * u * wu
    if grade_right:
        u, wu = _gl_panel(0.0, math.sqrt(L), n_pts)
        q = x1 - u * u
        w = 2.0 * u * wu
        idx = np.argsort(q)
        return q[idx], w[idx]
    return _gl_panel(x0, x1, n_pts)


def make_onshell_split_grid(a, b, breaks, n_per, k_thr, grade_breaks=None):
    """Split [a, b] at breakpoints with quadratic endpoint grading near cusps/branch points."""
    grade_set = set() if grade_breaks is None else {float(x) for x in grade_breaks}
    grade_set.add(float(k_thr))
    pts_c = sorted({float(a), float(b)} | {float(x) for x in breaks if a + 1e-12 < x < b - 1e-12})
    qs_l, ws_l = [], []
    for x0, x1 in zip(pts_c[:-1], pts_c[1:]):
        if x1 - x0 < 1e-13:
            continue
        gl = any(abs(x0 - g) < 1e-11 for g in grade_set)
        gr = any(abs(x1 - g) < 1e-11 for g in grade_set)
        q, w = _make_graded_panel(x0, x1, n_per, grade_left=gl, grade_right=gr)
        qs_l.append(q)
        ws_l.append(w)
    if not qs_l:
        return np.array([], dtype=np.float64), np.array([], dtype=np.float64)
    return np.concatenate(qs_l), np.concatenate(ws_l)


class GradedPanelInterpolator:
    """High-accuracy piecewise cubic-spline interpolator in graded variables
    around logarithmic branch points {k_lo, k_hi} (cubic u^3 grading) and the
    threshold square-root cusp k_thr (quadratic u^2 grading).
    """

    def __init__(self, E_star, breaks, k_thr, n_per_side=20):
        pts_c = sorted({0.0, float(k_thr)} | {float(x) for x in breaks if 1e-12 < x < k_thr - 1e-12})
        self.panels = []
        nodes_all = []
        offset = 0
        for x0, x1 in zip(pts_c[:-1], pts_c[1:]):
            if x1 - x0 < 1e-12:
                continue
            xm = 0.5 * (x0 + x1)
            # Left half: cubic u^3 grading near interior log breakpoints (quadratic at 0)
            pL = 2 if x0 < 1e-12 else 3
            uL = np.linspace(0.0, (xm - x0) ** (1.0 / pL), n_per_side)
            qL = x0 + (uL ** pL)
            self.panels.append((x0, xm, "left", pL, offset, offset + len(qL), uL))
            nodes_all.append(qL)
            offset += len(qL)
            # Right half: quadratic u^2 at k_thr (removes sqrt(k_thr - q) cusp), cubic at interior log breaks
            pR = 2 if abs(x1 - k_thr) < 1e-12 else 3
            uR = np.linspace(0.0, (x1 - xm) ** (1.0 / pR), n_per_side)
            qR = x1 - (uR ** pR)
            self.panels.append((xm, x1, "right", pR, offset, offset + len(qR), uR))
            nodes_all.append(qR)
            offset += len(qR)
        self.nodes = np.concatenate(nodes_all)
        self._splines = None

    def fit(self, vals_nr_N_nc):
        """Fit splines to values of shape (n_row, len(self.nodes)*n_col)."""
        nr = vals_nr_N_nc.shape[0]
        N = len(self.nodes)
        nc = vals_nr_N_nc.shape[1] // N
        assert vals_nr_N_nc.shape[1] == N * nc
        arr = vals_nr_N_nc.reshape(nr, N, nc).transpose(1, 0, 2)  # (N, nr, nc)
        self._nr = nr
        self._nc = nc
        self._splines = []
        for (a, b, side, pwr, i0, i1, u_grid) in self.panels:
            sub = arr[i0:i1]
            sr = CubicSpline(u_grid, sub.real, axis=0)
            si = CubicSpline(u_grid, sub.imag, axis=0)
            self._splines.append((a, b, side, pwr, sr, si))
        return self

    def eval_array(self, q_arr):
        """Evaluate fitted function at q_arr -> shape (n_row, len(q_arr)*n_col)."""
        qa = np.asarray(q_arr, dtype=np.float64)
        out = np.empty((len(qa), self._nr, self._nc), dtype=np.complex128)
        for (a, b, side, pwr, sr, si) in self._splines:
            m = (qa >= a - 1e-13) & (qa <= b + 1e-13)
            if np.any(m):
                if side == "left":
                    u = np.maximum(0.0, qa[m] - a) ** (1.0 / pwr)
                else:
                    u = np.maximum(0.0, b - qa[m]) ** (1.0 / pwr)
                out[m] = sr(u) + 1.0j * si(u)
        return out.transpose(1, 0, 2).reshape(self._nr, len(qa) * self._nc)


def evaluate_D_onshell_unitarity(
    E_star, J, P, p_ext, k_ext, D_pk, D_kp, eval_Dp_fn, eval_Dk_fn,
    lmax=1, m_n=1.0, qcotd_fn=indep_qcotd_nn,
    include_wigner_indep=True, fermi_sign_indep=-1.0,
    n_quad=24, n_quad_inner=16, n_interp=28,
):
    """Evaluate the exact continuum on-shell 3-body ladder unitarity residual for D(p_ext, k_ext):

        LHS = (D(p, k) - D(k, p)^dag) / (2i)
        RHS = M2(p) dG(p, k) M2(k)^dag
            + M2(p) rho2(p) D(k, p)^dag + D(p, k) rho2(k) M2(k)^dag
            + int_0^{k_thr} mu(q) dq D(p, q) rho2(q) D(k, q)^dag
            + int_{lo(p)}^{hi(p)} mu(q) dq M2(p) dG(p, q) D(k, q)^dag
            + int_{lo(k)}^{hi(k)} mu(q) dq D(p, q) dG(q, k) M2(k)^dag
            + int_0^{k_thr} mu(q1) dq1 int_{lo(q1)}^{hi(q1)} mu(q2) dq2 D(p, q1) dG(q1, q2) D(k, q2)^dag

    ALL occurrences of M2, rho2, and dG on the RHS are computed by the independent real-E*
    evaluators above (zero reuse of solver G, M2, or rho_tilde arrays).
    """
    dG_ind = IndependentDeltaG(J, P, lmax=lmax, m_n=m_n,
                               include_wigner=include_wigner_indep,
                               fermi_sign=fermi_sign_indep)
    chans = dG_ind.chans
    nc = dG_ind.nc
    k_thr = indep_k_thr(E_star, m_n=m_n)
    lo_p, hi_p = indep_exchange_bounds(E_star, p_ext, m_n=m_n)
    lo_k, hi_k = indep_exchange_bounds(E_star, k_ext, m_n=m_n)

    # Independent graded panel-split grid on [0, k_thr]
    grade_pts = [x for x in (lo_p, hi_p, lo_k, hi_k) if 1e-12 < x < k_thr - 1e-12]
    breaks_all = grade_pts + ([k_thr - 0.04 * m_n] if k_thr > 0.06 * m_n else [])
    q1, w1 = make_onshell_split_grid(0.0, k_thr, breaks_all, n_quad, k_thr, grade_breaks=grade_pts)
    mu1 = np.repeat(indep_measure(q1, w1, m_n=m_n), nc)

    # Build graded interpolator for D(k_ext, q) (and D(p_ext, q) if p != k)
    same_pk = abs(p_ext - k_ext) < 1e-13
    br_k = [x for x in (lo_k, hi_k) if 1e-12 < x < k_thr - 1e-12]
    if k_thr > 0.06 * m_n:
        br_k.append(k_thr - 0.04 * m_n)
    interp_k = GradedPanelInterpolator(E_star, br_k, k_thr, n_per_side=n_interp)
    # Single batched call to eval_Dk_fn on [q1, interp_k.nodes] to verify spline error directly!
    q_batch_k = np.concatenate([q1, interp_k.nodes])
    Dk_batch = eval_Dk_fn(q_batch_k)
    D_kq1 = Dk_batch[:, :len(q1) * nc]
    interp_k.fit(Dk_batch[:, len(q1) * nc:])
    interp_err_k = float(
        np.max(np.abs(interp_k.eval_array(q1) - D_kq1)) / max(float(np.max(np.abs(D_kq1))), 1e-30)
    )

    if same_pk:
        D_pq1 = D_kq1
        interp_p = interp_k
        interp_err_p = interp_err_k
    else:
        br_p = [x for x in (lo_p, hi_p) if 1e-12 < x < k_thr - 1e-12]
        if k_thr > 0.06 * m_n:
            br_p.append(k_thr - 0.04 * m_n)
        interp_p = GradedPanelInterpolator(E_star, br_p, k_thr, n_per_side=n_interp)
        q_batch_p = np.concatenate([q1, interp_p.nodes])
        Dp_batch = eval_Dp_fn(q_batch_p)
        D_pq1 = Dp_batch[:, :len(q1) * nc]
        interp_p.fit(Dp_batch[:, len(q1) * nc:])
        interp_err_p = float(
            np.max(np.abs(interp_p.eval_array(q1) - D_pq1)) / max(float(np.max(np.abs(D_pq1))), 1e-30)
        )

    # Independent M2 and rho2 at real E*
    M2_p = indep_M2_Q_real(chans, E_star, [p_ext], qcotd_fn=qcotd_fn, m_n=m_n)
    M2_k = indep_M2_Q_real(chans, E_star, [k_ext], qcotd_fn=qcotd_fn, m_n=m_n)
    rho2_p = indep_rho2_Q(chans, E_star, [p_ext], m_n=m_n)
    rho2_k = indep_rho2_Q(chans, E_star, [k_ext], m_n=m_n)
    rho2_q1 = indep_rho2_Q(chans, E_star, q1, m_n=m_n)

    lhs = (D_pk - D_kp.conj().T) / (2.0j)

    # Term 1: direct on-shell exchange discontinuity M2(p) dG(p, k) M2(k)^dag
    dG_pk = dG_ind.eval_rect(E_star, [p_ext], [k_ext])
    term_direct = (M2_p[:, None] * dG_pk) * M2_k.conj()[None, :]

    # Term 2: 2-body phase-space terms
    term_rho = (
        (M2_p * rho2_p)[:, None] * D_kp.conj().T
        + D_pk * (rho2_k * M2_k.conj())[None, :]
        + (D_pq1 * (mu1 * rho2_q1)[None, :]) @ D_kq1.conj().T
    )

    # Terms 3 & 4: single-dG integrals (evaluated via graded panels; direct eval_Dk/Dp or high-acc interp)
    def _single_dG(fixed_val, lo, hi, other_br, is_left):
        if hi <= lo + 1e-13:
            return np.zeros((nc, nc), dtype=np.complex128)
        qs, ws = make_onshell_split_grid(lo, hi, other_br, n_quad, k_thr, grade_breaks=other_br)
        mus = np.repeat(indep_measure(qs, ws, m_n=m_n), nc)
        if is_left:
            dG_b = dG_ind.eval_rect(E_star, [fixed_val], qs)
            D_b = interp_k.eval_array(qs)
            return (M2_p[:, None] * (dG_b * mus[None, :])) @ D_b.conj().T
        dG_b = dG_ind.eval_rect(E_star, qs, [fixed_val])
        D_b = interp_p.eval_array(qs)
        return D_b @ ((mus[:, None] * dG_b) * M2_k.conj()[None, :])

    term_l = _single_dG(p_ext, lo_p, hi_p, br_k, is_left=True)
    term_r = _single_dG(k_ext, lo_k, hi_k, br_p if not same_pk else br_k, is_left=False)

    # Term 5: double-dG integral (batched vectorized Delta_G evaluation!)
    p_flat, k_flat, w2_flat, slices = [], [], [], []
    pos = 0
    for q1v in q1:
        lo1, hi1 = indep_exchange_bounds(E_star, float(q1v), m_n=m_n)
        if hi1 <= lo1 + 1e-13:
            slices.append((pos, pos))
            continue
        q2i, w2i = make_onshell_split_grid(lo1, hi1, br_k, n_quad_inner, k_thr, grade_breaks=br_k)
        p_flat.append(np.full(len(q2i), float(q1v)))
        k_flat.append(q2i)
        w2_flat.append(indep_measure(q2i, w2i, m_n=m_n))
        slices.append((pos, pos + len(q2i)))
        pos += len(q2i)

    inner = np.zeros((len(q1) * nc, nc), dtype=np.complex128)
    if pos > 0:
        p_all = np.concatenate(p_flat)
        k_all = np.concatenate(k_flat)
        mu2_all = np.concatenate(w2_flat)
        dG_all = dG_ind.eval_pairs_list(E_star, p_all, k_all)  # (pos, nc, nc)
        Dk_all = interp_k.eval_array(k_all).reshape(nc, pos, nc).transpose(1, 0, 2)  # (pos, nc, nc)
        # For each q1_i: sum_{m in s0..s1} mu2[m] * dG[m] @ Dk[m]^dag
        # Contract per m: prod[m] = mu2[m] * dG[m] @ Dk[m].conj().T -> shape (pos, nc, nc)
        prod = mu2_all[:, None, None] * np.einsum("mab,mcb->mac", dG_all, Dk_all.conj())
        for i, (s0, s1) in enumerate(slices):
            if s1 > s0:
                inner[i * nc:(i + 1) * nc, :] = np.sum(prod[s0:s1], axis=0)

    term_dd = (D_pq1 * mu1[None, :]) @ inner
    rhs = term_direct + term_rho + term_l + term_r + term_dd

    diff = np.abs(lhs - rhs)
    scale_all = max(float(np.max(np.abs(lhs))), float(np.max(np.abs(rhs))), 1e-30)
    rel_all = float(np.max(diff) / scale_all)
    frob_rel = float(np.linalg.norm(lhs - rhs) / max(float(np.linalg.norm(lhs)), 1e-30))

    # Separate S-wave (l=0) and P-wave (l=1) subblock residuals!
    s_idx = [a for a, (_, _, _, l, _) in enumerate(chans) if l == 0]
    p_idx = [a for a, (_, _, _, l, _) in enumerate(chans) if l == 1]

    def _sub_rel(idx):
        if not idx:
            return None
        sl = lhs[np.ix_(idx, idx)]
        sr = rhs[np.ix_(idx, idx)]
        sc = max(float(np.max(np.abs(sl))), float(np.max(np.abs(sr))), 1e-30)
        return float(np.max(np.abs(sl - sr)) / sc)

    return {
        "lhs": lhs,
        "rhs": rhs,
        "rel_max": rel_all,
        "rel_frob": frob_rel,
        "rel_S_block": _sub_rel(s_idx),
        "rel_P_block": _sub_rel(p_idx),
        "interp_err": max(interp_err_p, interp_err_k),
        "term_norms": {
            "lhs": float(np.max(np.abs(lhs))),
            "direct_dG": float(np.max(np.abs(term_direct))),
            "rho2": float(np.max(np.abs(term_rho))),
            "single_dG_L": float(np.max(np.abs(term_l))),
            "single_dG_R": float(np.max(np.abs(term_r))),
            "double_dG": float(np.max(np.abs(term_dd))),
        },
    }


def solve_and_prepare_D_evaluators(
    E_star, eps, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
    qcotd_fn=None, m_n=1.0, m_pi=0.15, eps_H=0.0,
    include_wigner=True, fermi_sign=-1.0, include_cutoff=True,
    G_scale=1.0, use_real_E_wigner=True,
):
    """Run the production solver (FastGProjector + cusp real mesh) and return reusable
    fast Nystrom evaluators for D(p_fixed, q_arr) (using a single LU factorization).

    G_scale != 1.0 or altered fermi_sign / include_wigner is supported strictly for
    negative-control mutation tests.
    """
    from kinematics import build_JP_channels, qcotd_schaaf_sharpe
    from fast_g import FastGProjector
    from solver import measure_weights, eval_M2Q_diag
    from observables import make_cusp_real_mesh

    if qcotd_fn is None:
        qcotd_fn = qcotd_schaaf_sharpe
    chans = build_JP_channels(J, P, lmax=lmax)
    assert chans == indep_JP_channels(J, P, lmax=lmax), "Channel ordering mismatch!"
    nc = len(chans)
    k_pts, w_pts = make_cusp_real_mesh(E_star, n_phys=n_phys, n_sub=n_sub, m_n=m_n,
                                       m_pi=m_pi, eps_H=eps_H, include_cutoff=include_cutoff)
    Nk = len(k_pts)
    mu_vec = np.repeat(measure_weights(k_pts, w_pts, m_n=m_n).real, nc)
    E_c = E_star + 1.0j * eps

    fproj = FastGProjector(J, P, lmax=lmax, n_x=n_x, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
                           include_wigner=include_wigner, fermi_sign=fermi_sign,
                           include_cutoff=include_cutoff)
    G = G_scale * fproj.build_grid(E_c, k_pts, k_pts, use_subtraction=True, real_E_wigner=use_real_E_wigner)
    M2 = eval_M2Q_diag(chans, E_c, k_pts, qcotd_fn, m_n).reshape(-1)
    A = np.eye(Nk * nc, dtype=np.complex128) + G * (M2 * mu_vec)[None, :]
    lu = lu_factor(A)

    def make_row_eval(p_val):
        pa = np.array([float(p_val)], dtype=np.float64)
        G_pg = G_scale * fproj.build_grid(E_c, pa, k_pts, use_subtraction=True, real_E_wigner=use_real_E_wigner)
        rhs_T = (G_pg * (M2 * mu_vec)[None, :]).T
        vp_T = lu_solve(lu, rhs_T, trans=1).T
        M2_p = eval_M2Q_diag(chans, E_c, pa, qcotd_fn, m_n).reshape(-1)

        def eval_at(q_arr):
            qa = np.atleast_1d(np.asarray(q_arr, dtype=np.float64))
            G_pq = G_scale * fproj.build_grid(E_c, pa, qa, use_subtraction=True, real_E_wigner=use_real_E_wigner)
            G_gq = G_scale * fproj.build_grid(E_c, k_pts, qa, use_subtraction=True, real_E_wigner=use_real_E_wigner)
            d_pq = -G_pq + vp_T @ G_gq
            M2_q = eval_M2Q_diag(chans, E_c, qa, qcotd_fn, m_n).reshape(-1)
            return (M2_p[:, None] * d_pq) * M2_q[None, :]

        return eval_at

    return {
        "chans": chans, "nc": nc, "k_pts": k_pts, "mu_vec": mu_vec,
        "M2": M2, "lu": lu, "fproj": fproj, "E_c": E_c, "G_scale": G_scale,
        "make_row_eval": make_row_eval,
    }


def evaluate_T_onshell_unitarity(
    E_star, eps, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16, n_x_K=12,
    qcotd_fn=None, m_n=1.0, m_pi=0.15, eps_H=0.0,
    include_wigner=True, n_quad=24, n_quad_inner=16,
):
    """Independent on-shell 3-body unitarity check for dressed K_{df,3} (alpha_K / T) with M_2 != 0:

        LHS = -Im(alpha_K) = Im(t) / |t|^2   (from solver with full subthreshold rho_tilde)
        RHS = <L v | (rho_2^{indep} + Delta_G^{indep}) | L v>   (purely on-shell [0, k_thr]!)

    Exact in the eps->0, n->inf limit when Wigner is OFF, and holds up to the O(0.1%-0.3%)
    l=2 Wigner truncation leakage of Delta_G v = 2 rho_2 v when Wigner is ON.
    """
    from kinematics import qcotd_schaaf_sharpe
    from observables import solve_JP_point, _build_KB_basis_vec, build_Kdf_rank1
    from fast_g import FastGProjector
    from solver import measure_weights, eval_M2Q_diag, eval_rho_tilde_Q_diag

    if qcotd_fn is None:
        qcotd_fn = qcotd_schaaf_sharpe
    dG_ind = IndependentDeltaG(J, P, lmax=lmax, m_n=m_n, include_wigner=include_wigner)
    chans = dG_ind.chans
    nc = dG_ind.nc
    k_thr = indep_k_thr(E_star, m_n=m_n)

    # Build independent on-shell quadrature grid q1 on [0, k_thr]
    breaks = [k_thr - 0.04 * m_n] if k_thr > 0.06 * m_n else []
    q1, w1 = make_onshell_split_grid(0.0, k_thr, breaks, n_quad, k_thr)
    mu1 = np.repeat(indep_measure(q1, w1, m_n=m_n), nc)

    # Also build graded interpolator nodes on [0, k_thr] for (L v)(q2)
    interp = GradedPanelInterpolator(E_star, breaks, k_thr, n_per_side=16)
    q_ext = np.concatenate([q1, interp.nodes])

    # Solve once on cusp-removed real mesh and evaluate alpha_K and (L v)(q_ext)
    from observables import make_cusp_real_mesh
    k_pts, w_pts = make_cusp_real_mesh(E_star, n_phys=n_phys, n_sub=n_sub, m_n=m_n,
                                       m_pi=m_pi, eps_H=eps_H, include_cutoff=True)
    mu_vec = np.repeat(measure_weights(k_pts, w_pts, m_n=m_n).real, nc)
    E_c = E_star + 1.0j * eps
    fproj = FastGProjector(J, P, lmax=lmax, n_x=n_x, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
                           include_wigner=include_wigner)
    G = fproj.build_grid(E_c, k_pts, k_pts, use_subtraction=True, real_E_wigner=True)
    M2 = eval_M2Q_diag(chans, E_c, k_pts, qcotd_fn, m_n).reshape(-1)
    rhot = eval_rho_tilde_Q_diag(chans, E_c, k_pts, m_n, m_pi, eps_H, True).reshape(-1)
    A = np.eye(len(k_pts) * nc, dtype=np.complex128) + G * (M2 * mu_vec)[None, :]
    lu = lu_factor(A)
    d_mat = lu_solve(lu, -G)
    D_mat = (M2[:, None] * d_mat) * M2[None, :]
    v_K, _, K_basis = build_Kdf_rank1(E_star, k_pts, J, P, c_A=0.0, c_B=1.0,
                                      m_n=m_n, lmax=lmax, include_wigner=include_wigner,
                                      n_x_K=n_x_K, return_basis=True)
    L_v_grid = ((1.0 / 3.0) - M2 * rhot) * v_K - D_mat @ (mu_vec * rhot * v_K)
    alpha_K = np.vdot(v_K, mu_vec * rhot * L_v_grid)

    # Evaluate (L v)(q_ext) directly: (L v)(q) = (1/3 - M2_q rhot_q) v(q) - D(q, grid) (mu rhot v_K)
    # Note: D(q, grid) @ w = M2_q * (-G_qg - G_qg diag(M2 mu) d_mat) @ (M2 * w)
    #                      = M2_q * (-G_qg) @ [M2 * w + diag(M2 mu) (d_mat @ (M2 * w))]!
    w_rhs = M2 * (mu_vec * rhot * v_K)
    z_rhs = w_rhs + (M2 * mu_vec) * (d_mat @ w_rhs)
    G_qg = fproj.build_grid(E_c, q_ext, k_pts, use_subtraction=True, real_E_wigner=True)
    M2_q = eval_M2Q_diag(chans, E_c, q_ext, qcotd_fn, m_n).reshape(-1)
    rhot_q = eval_rho_tilde_Q_diag(chans, E_c, q_ext, m_n, m_pi, eps_H, True).reshape(-1)
    p_ref, u0, inv_s = K_basis
    vq = _build_KB_basis_vec(E_star, q_ext, J, P, p_ref, u0, inv_s,
                             m_n=m_n, lmax=lmax, include_wigner=include_wigner, n_x_K=n_x_K)
    Lv_all = ((1.0 / 3.0) - M2_q * rhot_q) * vq + M2_q * (G_qg @ z_rhs)
    Lv_q1 = Lv_all[:len(q1) * nc]
    Lv_nodes = Lv_all[len(q1) * nc:]

    # Fit 1-row GradedPanelInterpolator for Lv and self-check interpolation accuracy!
    interp.fit(Lv_nodes.reshape(1, len(interp.nodes) * nc))
    interp_err_Lv = float(
        np.max(np.abs(interp.eval_array(q1).reshape(-1) - Lv_q1)) / max(float(np.max(np.abs(Lv_q1))), 1e-30)
    )

    # RHS Term 1: <Lv | rho2_indep | Lv>
    rho2_q1 = indep_rho2_Q(chans, E_star, q1, m_n=m_n)
    rhs_rho = float(np.real(np.sum(mu1 * rho2_q1 * (np.abs(Lv_q1) ** 2))))

    # RHS Term 2: <Lv | Delta_G_indep | Lv>
    p_flat, k_flat, w2_flat, slices = [], [], [], []
    pos = 0
    for q1v in q1:
        lo1, hi1 = indep_exchange_bounds(E_star, float(q1v), m_n=m_n)
        if hi1 <= lo1 + 1e-13:
            slices.append((pos, pos))
            continue
        q2i, w2i = make_onshell_split_grid(lo1, hi1, breaks, n_quad_inner, k_thr)
        p_flat.append(np.full(len(q2i), float(q1v)))
        k_flat.append(q2i)
        w2_flat.append(indep_measure(q2i, w2i, m_n=m_n))
        slices.append((pos, pos + len(q2i)))
        pos += len(q2i)
    rhs_dG = 0.0
    if pos > 0:
        p_all = np.concatenate(p_flat)
        k_all = np.concatenate(k_flat)
        mu2_all = np.concatenate(w2_flat)
        dG_all = dG_ind.eval_pairs_list(E_star, p_all, k_all)  # (pos, nc, nc)
        Lv_q2 = interp.eval_array(k_all).reshape(pos, nc)
        # prod[m] = mu2[m] * dG[m] @ Lv_q2[m] -> (pos, nc)
        prod = mu2_all[:, None] * np.einsum("mab,mb->ma", dG_all, Lv_q2)
        Lv_q1_2d = Lv_q1.reshape(len(q1), nc)
        mu1_1d = indep_measure(q1, w1, m_n=m_n)
        acc = 0.0 + 0.0j
        for i, (s0, s1) in enumerate(slices):
            if s1 > s0:
                acc += mu1_1d[i] * np.vdot(Lv_q1_2d[i], np.sum(prod[s0:s1], axis=0))
        rhs_dG = float(acc.real)

    lhs = float(-alpha_K.imag)
    rhs = rhs_rho + rhs_dG
    rel = abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1e-30)
    return {
        "lhs_minus_Im_alphaK": lhs,
        "rhs_onshell_total": rhs,
        "rhs_rho2": rhs_rho,
        "rhs_dG": rhs_dG,
        "rel_err": float(rel),
        "interp_err": interp_err_Lv,
    }


def _poly_extrap_zero(eps_vals, arr_list, deg):
    """Exact degree-deg polynomial extrapolation to eps=0 from the last deg+1 entries."""
    es = np.asarray(eps_vals[-(deg + 1):], dtype=np.float64)
    st = np.stack(arr_list[-(deg + 1):], axis=0)
    sh = st.shape[1:]
    V = np.vander(es, N=deg + 1)
    w = np.linalg.inv(V)[-1, :]
    return (w @ st.reshape(deg + 1, -1)).reshape(sh)


def run_D_unitarity_eps_sequence(
    E_star, J, P, p_ext, k_ext, eps_n_list,
    lmax=1, n_sub=24, n_x=14, m_n=1.0, m_pi=0.15, eps_H=0.0,
    qcotd_fn_solver=None, qcotd_fn_indep=indep_qcotd_nn,
    include_wigner_solver=True, include_wigner_indep=True,
    fermi_sign_solver=-1.0, fermi_sign_indep=-1.0,
    G_scale_solver=1.0, include_cutoff=True,
    n_quad=14, n_quad_inner=12, n_interp=18,
):
    """Evaluate independent on-shell unitarity of D across (eps, n_phys) and on
    pointwise eps->0 polynomial extrapolations D_{0^+}.
    """
    k_thr = indep_k_thr(E_star, m_n=m_n)
    lo_p, hi_p = indep_exchange_bounds(E_star, p_ext, m_n=m_n)
    lo_k, hi_k = indep_exchange_bounds(E_star, k_ext, m_n=m_n)
    same_pk = abs(p_ext - k_ext) < 1e-13

    grade_pts = [x for x in (lo_p, hi_p, lo_k, hi_k) if 1e-12 < x < k_thr - 1e-12]
    breaks_all = grade_pts + ([k_thr - 0.04 * m_n] if k_thr > 0.06 * m_n else [])
    q1, _ = make_onshell_split_grid(0.0, k_thr, breaks_all, n_quad, k_thr, grade_breaks=grade_pts)

    br_k = [x for x in (lo_k, hi_k) if 1e-12 < x < k_thr - 1e-12] + ([k_thr - 0.04 * m_n] if k_thr > 0.06 * m_n else [])
    interp_k = GradedPanelInterpolator(E_star, br_k, k_thr, n_per_side=n_interp)
    q_batch_k = np.concatenate([q1, interp_k.nodes])

    if not same_pk:
        br_p = [x for x in (lo_p, hi_p) if 1e-12 < x < k_thr - 1e-12] + ([k_thr - 0.04 * m_n] if k_thr > 0.06 * m_n else [])
        interp_p = GradedPanelInterpolator(E_star, br_p, k_thr, n_per_side=n_interp)
        q_batch_p = np.concatenate([q1, interp_p.nodes])
    else:
        q_batch_p = q_batch_k

    def _cached_eval(arr, q_expected):
        def _fn(q_req):
            assert len(q_req) == len(q_expected) and np.allclose(q_req, q_expected)
            return arr
        return _fn

    eps_vals = []
    D_pk_list, D_kp_list, Dk_list, Dp_list = [], [], [], []
    finite_rows = []
    for eps, n_p in eps_n_list:
        ev = solve_and_prepare_D_evaluators(
            E_star, eps, J, P, lmax=lmax, n_phys=n_p, n_sub=n_sub, n_x=n_x,
            qcotd_fn=qcotd_fn_solver, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
            include_wigner=include_wigner_solver, fermi_sign=fermi_sign_solver,
            include_cutoff=include_cutoff, G_scale=G_scale_solver,
        )
        f_p = ev["make_row_eval"](p_ext)
        f_k = f_p if same_pk else ev["make_row_eval"](k_ext)
        D_pk = f_p([k_ext])
        D_kp = D_pk if same_pk else f_k([p_ext])
        Dk_b = f_k(q_batch_k)
        Dp_b = Dk_b if same_pk else f_p(q_batch_p)
        out = evaluate_D_onshell_unitarity(
            E_star, J, P, p_ext, k_ext, D_pk, D_kp,
            _cached_eval(Dp_b, q_batch_p), _cached_eval(Dk_b, q_batch_k),
            lmax=lmax, m_n=m_n, qcotd_fn=qcotd_fn_indep,
            include_wigner_indep=include_wigner_indep,
            fermi_sign_indep=fermi_sign_indep,
            n_quad=n_quad, n_quad_inner=n_quad_inner, n_interp=n_interp,
        )
        eps_vals.append(float(eps))
        D_pk_list.append(D_pk)
        D_kp_list.append(D_kp)
        Dk_list.append(Dk_b)
        Dp_list.append(Dp_b)
        finite_rows.append({
            "eps": float(eps),
            "n_phys": int(n_p),
            "rel_max": out["rel_max"],
            "rel_frob": out["rel_frob"],
            "rel_S_block": out["rel_S_block"],
            "rel_P_block": out["rel_P_block"],
            "interp_err": out["interp_err"],
            "term_norms": out["term_norms"],
        })

    extrap_rows = {}
    for deg in range(1, min(3, len(eps_vals) - 1) + 1):
        D_pk_0 = _poly_extrap_zero(eps_vals, D_pk_list, deg)
        D_kp_0 = D_pk_0 if same_pk else _poly_extrap_zero(eps_vals, D_kp_list, deg)
        Dk_b_0 = _poly_extrap_zero(eps_vals, Dk_list, deg)
        Dp_b_0 = Dk_b_0 if same_pk else _poly_extrap_zero(eps_vals, Dp_list, deg)
        out0 = evaluate_D_onshell_unitarity(
            E_star, J, P, p_ext, k_ext, D_pk_0, D_kp_0,
            _cached_eval(Dp_b_0, q_batch_p), _cached_eval(Dk_b_0, q_batch_k),
            lmax=lmax, m_n=m_n, qcotd_fn=qcotd_fn_indep,
            include_wigner_indep=include_wigner_indep,
            fermi_sign_indep=fermi_sign_indep,
            n_quad=n_quad, n_quad_inner=n_quad_inner, n_interp=n_interp,
        )
        extrap_rows[f"deg{deg}"] = {
            "rel_max": out0["rel_max"],
            "rel_frob": out0["rel_frob"],
            "rel_S_block": out0["rel_S_block"],
            "rel_P_block": out0["rel_P_block"],
            "interp_err": out0["interp_err"],
            "term_norms": out0["term_norms"],
        }

    return {
        "E_star": float(E_star), "J": float(J), "P": int(P),
        "p_ext": float(p_ext), "k_ext": float(k_ext),
        "finite_eps": finite_rows,
        "extrap_eps0": extrap_rows,
    }

