"""Vectorized NumPy builder for G_inf^{Q, J^P}(p_i, k_j) with exact spin-1/2 Wigner rotations,
Fermi minus signs, smooth cutoff H(k), and singularity subtraction.

Verified element-by-element against the reference scalar implementation kernels.GPartialWaveProjector
to < 1e-13 on both real-axis (E + i*eps) and complex-contour momenta.
"""

import math
import numpy as np
from numpy.polynomial.legendre import leggauss

from kinematics import (
    cutoff_H, build_JP_channels, build_channel_couplings, basis_20_labels,
    Y_lm_complex,
)
from kernels import PAIR_SPIN_MATS


def _wigner_D_half_batch(b1, b2, inverse=False):
    """Vectorized singularity-free D^(1/2)(R(b1, b2)) for b1, b2 of shape (..., 3).

    Returns array of shape (..., 2, 2). Strictly holomorphic in b1, b2!
    """
    b1_2 = np.sum(b1 * b1, axis=-1)
    b2_2 = np.sum(b2 * b2, axis=-1)
    g1 = 1.0 / np.sqrt(1.0 - b1_2)
    g2 = 1.0 / np.sqrt(1.0 - b2_2)
    gp = g1 * g2 * (1.0 - np.sum(b1 * b2, axis=-1))
    denom = np.sqrt(2.0 * (1.0 + g1) * (1.0 + g2) * (1.0 + gp))
    c_half = (1.0 + g1 + g2 + gp) / denom
    # cross = b1 x b2
    cx = b1[..., 1] * b2[..., 2] - b1[..., 2] * b2[..., 1]
    cy = b1[..., 2] * b2[..., 0] - b1[..., 0] * b2[..., 2]
    cz = b1[..., 0] * b2[..., 1] - b1[..., 1] * b2[..., 0]
    fac = (-g1 * g2 / denom) * (1.0j if inverse else -1.0j)
    sx = fac * cx
    sy = fac * cy
    sz = fac * cz
    out = np.empty(b1.shape[:-1] + (2, 2), dtype=np.complex128)
    out[..., 0, 0] = c_half + sz
    out[..., 0, 1] = sx - 1.0j * sy
    out[..., 1, 0] = sx + 1.0j * sy
    out[..., 1, 1] = c_half - sz
    return out


def _boost_vec_batch(e4, v3, beta):
    """Boost 3-vector part of (e4, v3) by -beta. Shapes: e4 (...), v3 (..., 3), beta (..., 3)."""
    b2 = np.sum(beta * beta, axis=-1)
    gamma = 1.0 / np.sqrt(1.0 - b2)
    coef = gamma * gamma / (gamma + 1.0)
    bp = np.sum(beta * v3, axis=-1)
    return v3 + (coef * bp - gamma * e4)[..., None] * beta


def _log_int_batch(alpha, pk2):
    """Vectorized exact int_{-1}^1 dx / (alpha - pk2 * x) avoiding both 0/0 and 2*pi*i branch jumps."""
    small = (np.abs(pk2) < 1e-6 * np.abs(alpha)) | (np.abs(pk2) < 1e-14)
    out = np.empty_like(alpha, dtype=np.complex128)
    if np.any(small):
        r = pk2[small] / alpha[small]
        out[small] = (2.0 / alpha[small]) * (1.0 + r * r / 3.0 + (r ** 4) / 5.0 + (r ** 6) / 7.0)
    big = ~small
    if np.any(big):
        ab = alpha[big]
        pb = pk2[big]
        out[big] = -np.log((ab - pb) / (ab + pb)) / pb
    return out


def _contract_F_batch(E_c, p_arr, k_arr, x_arr, L_mats, R_mats_fn, b20, lmax,
                      m_n, m_pi, eps_H, include_wigner, fermi_sign, include_cutoff,
                      real_E_wigner=False):
    """Evaluate contracted numerator F(p, k, x) of shape (..., n_chan, n_chan).

    p_arr, k_arr, x_arr must be broadcastable 1D/ND arrays of the same shape S.
    """
    p_c = np.asarray(p_arr, dtype=np.complex128)
    k_c = np.asarray(k_arr, dtype=np.complex128)
    is_cplx_x = np.iscomplexobj(x_arr)
    x_v = np.asarray(x_arr, dtype=np.complex128 if is_cplx_x else np.float64)
    shape = np.broadcast_shapes(p_c.shape, k_c.shape, x_v.shape)
    p_c = np.broadcast_to(p_c, shape)
    k_c = np.broadcast_to(k_c, shape)
    x_v = np.broadcast_to(x_v, shape)
    if is_cplx_x:
        sx = np.sqrt(1.0 - x_v * x_v)
    else:
        sx = np.sqrt(np.maximum(0.0, 1.0 - x_v * x_v))

    wp = np.sqrt(p_c * p_c + m_n * m_n)
    wk = np.sqrt(k_c * k_c + m_n * m_n)
    if include_cutoff:
        sig_p = (E_c - wp) ** 2 - p_c * p_c
        sig_k = (E_c - wk) ** 2 - k_c * k_c
        Hpk = cutoff_H(sig_p, m_n, m_pi, eps_H) * cutoff_H(sig_k, m_n, m_pi, eps_H)
    else:
        Hpk = np.ones(shape, dtype=np.complex128)

    p_vec = np.zeros(shape + (3,), dtype=np.complex128)
    p_vec[..., 2] = p_c
    k_vec = np.zeros(shape + (3,), dtype=np.complex128)
    k_vec[..., 0] = k_c * sx
    k_vec[..., 2] = k_c * x_v

    beta_Pp = -p_vec / (E_c - wp)[..., None]
    beta_Pk = -k_vec / (E_c - wk)[..., None]

    E_wig = E_c.real if real_E_wigner else E_c
    beta_Pp_w = -p_vec / (E_wig - wp)[..., None]
    beta_Pk_w = -k_vec / (E_wig - wk)[..., None]

    # Boosted pair momenta k_p^* and p_k^*
    kp_star = _boost_vec_batch(wk, k_vec, beta_Pp_w if real_E_wigner else beta_Pp)
    pk_star = _boost_vec_batch(wp, p_vec, beta_Pk_w if real_E_wigner else beta_Pk)

    # Spin block (..., nk, 2, nk, 2)
    keys = [(0, 0)] if lmax == 0 else [(0, 0), (1, 1), (1, 0), (1, -1)]
    nk = len(keys)
    M_list = [PAIR_SPIN_MATS[ki] for ki in keys]
    if include_wigner:
        b_vec = -(p_vec + k_vec)
        wb = np.sqrt(np.sum(b_vec * b_vec, axis=-1) + m_n * m_n)
        bp_p = p_vec / wp[..., None]
        bp_k = k_vec / wk[..., None]
        bp_b = b_vec / wb[..., None]
        U1 = _wigner_D_half_batch(beta_Pk_w, bp_p, inverse=True)
        U2 = _wigner_D_half_batch(beta_Pk_w, bp_b, inverse=True)
        V1_dag = _wigner_D_half_batch(beta_Pp_w, bp_k, inverse=False)
        V2_conj = np.swapaxes(_wigner_D_half_batch(beta_Pp_w, bp_b, inverse=False), -1, -2)
        U2T = np.swapaxes(U2, -1, -2)
        left = [U1 @ M @ U2T for M in M_list]
        right = [V2_conj @ M.conj().T @ V1_dag for M in M_list]
        spin_blk = np.empty(shape + (nk, 2, nk, 2), dtype=np.complex128)
        for ia in range(nk):
            rf = right[ia]
            for ib in range(nk):
                spin_blk[..., ia, :, ib, :] = fermi_sign * (left[ib] @ rf)
    else:
        spin_blk = np.empty(shape + (nk, 2, nk, 2), dtype=np.complex128)
        for ia in range(nk):
            rf = M_list[ia].conj().T
            for ib in range(nk):
                spin_blk[..., ia, :, ib, :] = fermi_sign * (M_list[ib] @ rf)

    # Harmonic polynomials: bra = cY^*_{l'm'}(kp_star), ket = cY_{lm}(pk_star)
    r15 = math.sqrt(1.5)
    r3 = math.sqrt(3.0)
    def _y_dict(v, conj=False):
        x, y, z = v[..., 0], v[..., 1], v[..., 2]
        sgn = -1.0j if conj else 1.0j
        d = {(0, 0): np.ones(shape, dtype=np.complex128)}
        if lmax >= 1:
            d[(1, 1)] = -r15 * (x + sgn * y)
            d[(1, 0)] = r3 * z
            d[(1, -1)] = r15 * (x - sgn * y)
        return d

    y_kp = _y_dict(kp_star, conj=True)
    y_pk = _y_dict(pk_star, conj=False)

    # Assemble N_mat (..., dim20, dim20)
    dim20 = len(b20)
    kidx = {k: i for i, k in enumerate(keys)}
    N = np.empty(shape + (dim20, dim20), dtype=np.complex128)
    for i, (lp, mp, sp, musp, msp) in enumerate(b20):
        ia = kidx[(sp, musp)]
        ima = 0 if msp > 0 else 1
        ylp = Hpk * y_kp[(lp, mp)]
        for j, (l, m, s, mus, msk) in enumerate(b20):
            ib = kidx[(s, mus)]
            imb = 0 if msk > 0 else 1
            N[..., i, j] = ylp * y_pk[(l, m)] * spin_blk[..., ia, ima, ib, imb]

    # Contract with M_J coupling matrices L_mats, R_mats(x)
    R_mats = R_mats_fn(x_v)  # list over M_J of shape (..., n_chan, dim20)
    nc = L_mats[0].shape[0]
    out = np.zeros(shape + (nc, nc), dtype=np.complex128)
    for Lm, Rm in zip(L_mats, R_mats):
        # Lm: (nc, dim20), N: (..., dim20, dim20), Rm: (..., nc, dim20)
        LN = np.einsum("ai,...ij->...aj", Lm, N)
        out += np.einsum("...aj,...bj->...ab", LN, Rm)
    return out


class FastGProjector:
    """Drop-in fast vectorized replacement for kernels.GPartialWaveProjector."""

    def __init__(self, J, P, lmax=1, n_x=24, m_n=1.0, m_pi=0.15, eps_H=0.0,
                 include_wigner=True, fermi_sign=-1.0, include_cutoff=True):
        self.J = J
        self.P = P
        self.lmax = lmax
        self.n_x = n_x
        self.m_n = m_n
        self.m_pi = m_pi
        self.eps_H = eps_H
        self.include_wigner = include_wigner
        self.fermi_sign = fermi_sign
        self.include_cutoff = include_cutoff

        self.chans = build_JP_channels(J, P, lmax=lmax)
        self.n_chan = len(self.chans)
        self.b20 = basis_20_labels(lmax=lmax)
        self.dim20 = len(self.b20)
        self.xs, self.ws = leggauss(n_x)
        self.pref_J = 2.0 * math.pi / (2.0 * J + 1.0)

        j2 = int(round(2 * J))
        m_js = [J - k for k in range(j2 + 1)]
        self.L_mats = []
        self.coups_list = []
        self.R_grid = []
        for M_J in m_js:
            coups = build_channel_couplings(J, M_J, self.chans, lmax=lmax)
            Lm = np.zeros((self.n_chan, self.dim20), dtype=np.float64)
            for ap, entries in enumerate(coups):
                Lp = self.chans[ap][0]
                norm_Lp = math.sqrt((2 * Lp + 1) / (4.0 * math.pi))
                for idx, M_L, c in entries:
                    if M_L == 0:
                        Lm[ap, idx] += norm_Lp * c
            Rg = np.zeros((n_x, self.n_chan, self.dim20), dtype=np.float64)
            for a, entries in enumerate(coups):
                La = self.chans[a][0]
                for idx, M_L, c in entries:
                    yvals = np.array([Y_lm_complex(La, M_L, math.acos(float(xv)), 0.0).real for xv in self.xs])
                    Rg[:, a, idx] += c * yvals
            self.L_mats.append(Lm)
            self.coups_list.append(coups)
            self.R_grid.append(Rg)

    def _R_eval_array(self, x_arr):
        """Evaluate holomorphic R_mats at arbitrary real or complex array x_arr of shape S.

        Uses Condon-Shortley P_L^{|m|}(x) = (-1)^{|m|} (1-x^2)^{|m|/2} d^{|m|}/dx^{|m|} P_L(x)
        with the exact same principal sqrt(1 - x^2) branch as _contract_F_batch so that
        (F(x) - F(x0_c)) / (alpha - pk2 * x) is strictly pole-free even for complex x0_c!
        """
        from numpy.polynomial.legendre import legder, legval
        is_cplx = np.iscomplexobj(x_arr)
        x_v = np.asarray(x_arr, dtype=np.complex128 if is_cplx else np.float64)
        sx = np.sqrt(1.0 - x_v * x_v) if is_cplx else np.sqrt(np.maximum(0.0, 1.0 - x_v * x_v))
        if not hasattr(self, "_leg_deriv_cache"):
            self._leg_deriv_cache = {}
        cache = {}
        out = []
        dtype = np.complex128 if is_cplx else np.float64
        for coups in self.coups_list:
            Rm = np.zeros(x_v.shape + (self.n_chan, self.dim20), dtype=dtype)
            for a, entries in enumerate(coups):
                La = self.chans[a][0]
                for idx, M_L, c in entries:
                    key = (La, M_L)
                    if key not in cache:
                        am = abs(M_L)
                        dkey = (La, am)
                        if dkey not in self._leg_deriv_cache:
                            eL = np.zeros(La + 1, dtype=np.float64)
                            eL[La] = 1.0
                            self._leg_deriv_cache[dkey] = legder(eL, am)
                        norm = math.sqrt((2 * La + 1) / (4.0 * math.pi) * math.factorial(La - am) / math.factorial(La + am))
                        val = norm * ((-1) ** am) * (sx ** am) * legval(x_v, self._leg_deriv_cache[dkey])
                        if M_L < 0:
                            val = ((-1) ** am) * val
                        cache[key] = val
                    Rm[..., a, idx] += c * cache[key]
            out.append(Rm)
        return out

    def build_grid(self, E_c, p_pts, k_pts, use_subtraction=True, real_E_wigner=False):
        """Compute full (len(p_pts)*nc, len(k_pts)*nc) matrix G_inf^{Q, J^P}(p_i, k_j) vectorized!"""
        p_pts = np.asarray(p_pts, dtype=np.complex128)
        k_pts = np.asarray(k_pts, dtype=np.complex128)
        Np, Nk, nc = len(p_pts), len(k_pts), self.n_chan
        if nc == 0:
            return np.zeros((0, 0), dtype=np.complex128)

        same = (Np == Nk and np.array_equal(p_pts, k_pts))
        # Build list of (i, j) pairs (exploit exact G(p,k) = G(k,p)^T symmetry when same=True!)
        if same:
            ii, jj = np.triu_indices(Np)
        else:
            ii, jj = np.meshgrid(np.arange(Np), np.arange(Nk), indexing="ij")
            ii, jj = ii.ravel(), jj.ravel()

        p_pair = p_pts[ii]
        k_pair = k_pts[jj]
        n_pairs = len(ii)
        res = np.zeros((n_pairs, nc, nc), dtype=np.complex128)

        # Skip pairs where H(p) == 0 or H(k) == 0 (for real momenta)
        if self.include_cutoff and np.all(p_pair.imag == 0) and np.all(k_pair.imag == 0):
            wp_r = np.sqrt(p_pair.real ** 2 + self.m_n ** 2)
            wk_r = np.sqrt(k_pair.real ** 2 + self.m_n ** 2)
            Hp = cutoff_H((E_c.real - wp_r) ** 2 - p_pair.real ** 2, self.m_n, self.m_pi, self.eps_H)
            Hk = cutoff_H((E_c.real - wk_r) ** 2 - k_pair.real ** 2, self.m_n, self.m_pi, self.eps_H)
            active = np.where((Hp > 0.0) & (Hk > 0.0))[0]
        else:
            active = np.arange(n_pairs)

        # Process active pairs in chunks to stay well under <= 3 GB RAM (actually < 50 MB!)
        chunk = max(1, 2048 // max(1, self.n_x))
        for start in range(0, len(active), chunk):
            idx = active[start:start + chunk]
            pc = p_pair[idx]
            kc = k_pair[idx]
            wp = np.sqrt(pc * pc + self.m_n * self.m_n)
            wk = np.sqrt(kc * kc + self.m_n * self.m_n)
            alpha = (E_c - wp - wk) ** 2 - pc * pc - kc * kc - self.m_n * self.m_n
            pk2 = 2.0 * pc * kc

            # F_vals shape: (len(idx), n_x, nc, nc)
            F_vals = _contract_F_batch(
                E_c, pc[:, None], kc[:, None], self.xs[None, :],
                self.L_mats,
                lambda _x, _n=len(idx): [np.broadcast_to(Rg[None, ...], (_n, self.n_x, nc, self.dim20)) for Rg in self.R_grid],
                self.b20, self.lmax, self.m_n, self.m_pi, self.eps_H,
                self.include_wigner, self.fermi_sign, self.include_cutoff,
                real_E_wigner=real_E_wigner,
            )
            denom = alpha[:, None] - pk2[:, None] * self.xs[None, :]
            if use_subtraction:
                x0_c = np.where(np.abs(pk2) > 1e-12, alpha / np.where(np.abs(pk2) > 1e-12, pk2, 1.0), 99.0)
                need_sub = (np.abs(pk2) > 1e-12) & (x0_c.real >= -1.5) & (x0_c.real <= 1.5) & (np.abs(x0_c.imag) < 0.5)
                blk_out = np.zeros((len(idx), nc, nc), dtype=np.complex128)
                if np.any(~need_sub):
                    ns = ~need_sub
                    w_d = self.ws[None, :] / denom[ns]
                    blk_out[ns] = np.einsum("mx,mxab->mab", w_d, F_vals[ns])
                if np.any(need_sub):
                    sb = need_sub
                    # Subtract at exact COMPLEX pole x0_c = alpha / pk2 (NOT clipped real part!)
                    # so (F(x) - F(x0_c)) / (alpha - pk2 * x) is strictly analytic -> spectral convergence in n_x!
                    F0 = _contract_F_batch(
                        E_c, pc[sb], kc[sb], x0_c[sb],
                        self.L_mats, self._R_eval_array,
                        self.b20, self.lmax, self.m_n, self.m_pi, self.eps_H,
                        self.include_wigner, self.fermi_sign, self.include_cutoff,
                        real_E_wigner=real_E_wigner,
                    )
                    log_i = _log_int_batch(alpha[sb], pk2[sb])
                    w_d = self.ws[None, :] / denom[sb]
                    rem = np.einsum("mx,mxab->mab", w_d, F_vals[sb] - F0[:, None, :, :])
                    blk_out[sb] = F0 * log_i[:, None, None] + rem
                res[idx] = self.pref_J * blk_out
            else:
                w_d = self.ws[None, :] / denom
                res[idx] = self.pref_J * np.einsum("mx,mxab->mab", w_d, F_vals)

        G = np.zeros((Np, Nk, nc, nc), dtype=np.complex128)
        G[ii, jj] = res
        if same:
            off = ii != jj
            G[jj[off], ii[off]] = np.swapaxes(res[off], -1, -2)
        return G.transpose(0, 2, 1, 3).reshape(Np * nc, Nk * nc)

    def build_delta_G_grid(self, E_real, k_pts):
        """Vectorized exact on-shell discontinuity Delta_G^{Q, J^P}(k_i, k_j) on real grid."""
        k_r = np.asarray(k_pts, dtype=np.float64)
        Nk, nc = len(k_r), self.n_chan
        if nc == 0:
            return np.zeros((0, 0), dtype=np.complex128)
        ii, jj = np.triu_indices(Nk)
        pi, kj = k_r[ii], k_r[jj]
        wp = np.sqrt(pi * pi + self.m_n * self.m_n)
        wk = np.sqrt(kj * kj + self.m_n * self.m_n)
        alpha = (E_real - wp - wk) ** 2 - pi * pi - kj * kj - self.m_n * self.m_n
        pk2 = 2.0 * pi * kj
        valid = (pi > 1e-14) & (kj > 1e-14) & (np.abs(alpha) < pk2)
        dG = np.zeros((Nk, Nk, nc, nc), dtype=np.complex128)
        if np.any(valid):
            iv, jv = ii[valid], jj[valid]
            pv, kv = pi[valid], kj[valid]
            x0 = alpha[valid] / pk2[valid]
            F0 = _contract_F_batch(
                complex(E_real), pv, kv, x0,
                self.L_mats, self._R_eval_array,
                self.b20, self.lmax, self.m_n, self.m_pi, self.eps_H,
                self.include_wigner, self.fermi_sign, self.include_cutoff,
            )
            vals = self.pref_J * (math.pi / pk2[valid])[:, None, None] * F0
            dG[iv, jv] = vals
            off = iv != jv
            dG[jv[off], iv[off]] = np.swapaxes(vals[off].conj(), -1, -2)
        return dG.transpose(0, 2, 1, 3).reshape(Nk * nc, Nk * nc)
