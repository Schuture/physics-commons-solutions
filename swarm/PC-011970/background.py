"""Exact spectral rotating BH backgrounds in shift-symmetric sGB and dCS gravity to O(zeta).

Action (G=c=M=1, signature (-,+,+,+)):
    16*pi*L_q = R - 1/2 (nabla phi_q)^2 + alpha_q phi_q Q_q,
with vartheta = phi_q / alpha_q, zeta = alpha_q^2 / M^4 = (ell / M)^4,
    Q_sGB = R_{abcd} R^{abcd} - 4 R_{ab} R^{ab} + R^2,
    Q_dCS = *R_{abcd} R^{abcd},   *R_{abcd} = (1/2) eps_{abef} R^{ef}_{cd},
    eps^{t r chi phi} = +1/sqrt(-g).

Field equations:
    Box vartheta + Q_q = 0,
    R_mu^nu + zeta * S_mu^nu = 0.

Metric ansatz in Boyer-Lindquist coordinates x^mu = (t, r, chi=cos(theta), phi):
    ds^2 = -(Sigma*Delta/A)*(1 + zeta*H1) dt^2
         + (1 + zeta*H3)*Sigma*(dr^2/Delta + dchi^2/(1-chi^2))
         + (A/Sigma)*(1-chi^2)*(1 + zeta*H4)*(dphi - omega*(1 + zeta*H2) dt)^2,
with Delta = r^2 - 2r + a^2, Sigma = r^2 + a^2 chi^2,
     A = (r^2+a^2)^2 - a^2 Delta (1-chi^2), omega = 2 a r / A.

Fixed physical ADM mass M=1 and angular momentum J=a conditions at infinity:
    H1(inf) = 0,  H3(inf) = H4(inf) = c_inf,
    lim_{r->inf} r H1 = -c_inf,  H2(inf) = -(3/2)*c_inf.
"""
import numpy as np
from numpy.polynomial import chebyshev as ch
from numpy.polynomial import legendre as leg
from functools import lru_cache


# ---------------------------------------------------------------------------
# Spectral basis helpers: Chebyshev T_n(z) on [-1,1], Legendre P_l(chi)
# ---------------------------------------------------------------------------

def cheb_T_d(z, N):
    """Return T, dT/dz, d2T/dz2 of shape (len(z), N+1)."""
    z = np.asarray(z, dtype=np.result_type(z, float))
    m = len(z)
    T = np.empty((m, N + 1), dtype=z.dtype)
    dT = np.zeros((m, N + 1), dtype=z.dtype)
    ddT = np.zeros((m, N + 1), dtype=z.dtype)
    T[:, 0] = 1.0
    if N >= 1:
        T[:, 1] = z
        dT[:, 1] = 1.0
    for n in range(2, N + 1):
        T[:, n] = 2.0 * z * T[:, n - 1] - T[:, n - 2]
        dT[:, n] = 2.0 * T[:, n - 1] + 2.0 * z * dT[:, n - 1] - dT[:, n - 2]
        ddT[:, n] = 4.0 * dT[:, n - 1] + 2.0 * z * ddT[:, n - 1] - ddT[:, n - 2]
    return T, dT, ddT


def leg_P_d(chi, L_max):
    """Return P, dP/dchi, d2P/dchi2 of shape (len(chi), L_max+1)."""
    x = np.asarray(chi, dtype=np.result_type(chi, float))
    m = len(x)
    P = np.empty((m, L_max + 1), dtype=x.dtype)
    dP = np.zeros((m, L_max + 1), dtype=x.dtype)
    ddP = np.zeros((m, L_max + 1), dtype=x.dtype)
    P[:, 0] = 1.0
    if L_max >= 1:
        P[:, 1] = x
        dP[:, 1] = 1.0
    for l in range(1, L_max):
        c1 = (2 * l + 1) / (l + 1)
        c2 = l / (l + 1)
        P[:, l + 1] = c1 * x * P[:, l] - c2 * P[:, l - 1]
        dP[:, l + 1] = c1 * (P[:, l] + x * dP[:, l]) - c2 * dP[:, l - 1]
        ddP[:, l + 1] = c1 * (2.0 * dP[:, l] + x * ddP[:, l]) - c2 * ddP[:, l - 1]
    return P, dP, ddP


def eval_series_2d(coeffs, z, chi, rp, parity=0, z_power=0):
    """Evaluate f(r,chi) = ((z+1)/2)^z_power * sum_{n,l} c[n,l] T_n(z) P_{2l+parity}(chi)
    and its exact (r, chi) derivatives up to 2nd order.
    z = 2*rp/r - 1. Returns dict with keys f, dr, dc, drr, drc, dcc.
    """
    Nz_p1, Nl = coeffs.shape
    Nz = Nz_p1 - 1
    ls = np.array([2 * l + parity for l in range(Nl)])
    L_max = int(ls[-1])
    T, dT, ddT = cheb_T_d(z, Nz)
    P, dP, ddP = leg_P_d(chi, L_max)
    P, dP, ddP = P[:, ls], dP[:, ls], ddP[:, ls]

    g = np.einsum('in,nl,jl->ij', T, coeffs, P)
    gz = np.einsum('in,nl,jl->ij', dT, coeffs, P)
    gzz = np.einsum('in,nl,jl->ij', ddT, coeffs, P)
    gc = np.einsum('in,nl,jl->ij', T, coeffs, dP)
    gzc = np.einsum('in,nl,jl->ij', dT, coeffs, dP)
    gcc = np.einsum('in,nl,jl->ij', T, coeffs, ddP)

    if z_power > 0:
        w = (0.5 * (z + 1.0))[:, None]
        wp = 0.5 * z_power * (0.5 * (z + 1.0))[:, None] ** (z_power - 1)
        wpp = 0.25 * z_power * (z_power - 1) * (0.5 * (z + 1.0))[:, None] ** (z_power - 2) if z_power >= 2 else 0.0
        f = w ** z_power * g
        fz = wp * g + w ** z_power * gz
        fzz = wpp * g + 2.0 * wp * gz + w ** z_power * gzz
        fc = w ** z_power * gc
        fzc = wp * gc + w ** z_power * gzc
        fcc = w ** z_power * gcc
    else:
        f, fz, fzz, fc, fzc, fcc = g, gz, gzz, gc, gzc, gcc

    r = (2.0 * rp / (z + 1.0))[:, None]
    dz_dr = -2.0 * rp / r ** 2
    d2z_dr2 = 4.0 * rp / r ** 3
    return {
        'f': f,
        'dr': dz_dr * fz,
        'dc': fc,
        'drr': dz_dr ** 2 * fzz + d2z_dr2 * fz,
        'drc': dz_dr * fzc,
        'dcc': fcc,
    }


def eval_series_pts(coeffs, z, chi, rp, parity=0, z_power=0):
    """Evaluate 2D series at paired 1D point arrays (z[p], chi[p])."""
    Nz_p1, Nl = coeffs.shape
    Nz = Nz_p1 - 1
    ls = np.array([2 * l + parity for l in range(Nl)])
    L_max = int(ls[-1])
    T, dT, ddT = cheb_T_d(z, Nz)
    P, dP, ddP = leg_P_d(chi, L_max)
    P, dP, ddP = P[:, ls], dP[:, ls], ddP[:, ls]

    g = np.einsum('pn,nl,pl->p', T, coeffs, P)
    gz = np.einsum('pn,nl,pl->p', dT, coeffs, P)
    gzz = np.einsum('pn,nl,pl->p', ddT, coeffs, P)
    gc = np.einsum('pn,nl,pl->p', T, coeffs, dP)
    gzc = np.einsum('pn,nl,pl->p', dT, coeffs, dP)
    gcc = np.einsum('pn,nl,pl->p', T, coeffs, ddP)

    if z_power > 0:
        u = 0.5 * (z + 1.0)
        w = u ** z_power
        wp = 0.5 * z_power * u ** (z_power - 1)
        wpp = 0.25 * z_power * (z_power - 1) * u ** (z_power - 2) if z_power >= 2 else 0.0
        f = w * g
        fz = wp * g + w * gz
        fzz = wpp * g + 2.0 * wp * gz + w * gzz
        fc = w * gc
        fzc = wp * gc + w * gzc
        fcc = w * gcc
    else:
        f, fz, fzz, fc, fzc, fcc = g, gz, gzz, gc, gzc, gcc

    with np.errstate(divide='ignore', invalid='ignore'):
        r = 2.0 * rp / (z + 1.0)
        dz_dr = np.where(z + 1.0 != 0, -2.0 * rp / r ** 2, 0.0)
        d2z_dr2 = np.where(z + 1.0 != 0, 4.0 * rp / r ** 3, 0.0)
    return {
        'f': f,
        'dr': dz_dr * fz,
        'dc': fc,
        'drr': dz_dr ** 2 * fzz + d2z_dr2 * fz,
        'drc': dz_dr * fzc,
        'dcc': fcc,
    }


# ---------------------------------------------------------------------------
# Exact Kerr metric & curvature invariants in (t, r, chi, phi)
# ---------------------------------------------------------------------------

def kerr_bl_metric_and_derivs(a, r, chi, H=None, zeta=0.0):
    """Compute metric g[p,i,j], ginv[p,i,j], dg[p,u,i,j], ddg[p,u,v,i,j]
    in Boyer-Lindquist (t, r, chi, phi) coordinates at paired points (r[p], chi[p]).
    Supports complex step in zeta or H!
    H: optional tuple of 4 dicts (each with keys f, dr, dc, drr, drc, dcc).
    """
    dtype = np.result_type(a, r, chi, zeta)
    if H is not None:
        for h in H:
            for v in h.values():
                dtype = np.result_type(dtype, v)
    r = np.asarray(r, dtype=dtype)
    chi = np.asarray(chi, dtype=dtype)
    n = len(r)
    S = r * r + a * a * chi * chi
    D = r * r - 2.0 * r + a * a
    om_c = 1.0 - chi * chi  # sin^2(theta)
    A = (r * r + a * a) ** 2 - a * a * D * om_c
    w = 2.0 * a * r / A

    # Derivatives of S, D, om_c, A, w
    Sr, Sc, Srr, Src, Scc = 2.0 * r, 2.0 * a * a * chi, 2.0 + 0 * r, 0 * r, 2.0 * a * a + 0 * r
    Dr, Drr = 2.0 * r - 2.0, 2.0 + 0 * r
    oc, occ = -2.0 * chi, -2.0 + 0 * chi

    Ar = 4.0 * r * (r * r + a * a) - a * a * Dr * om_c
    Ac = -a * a * D * oc
    Arr = 4.0 * (3.0 * r * r + a * a) - a * a * Drr * om_c
    Arc = -a * a * Dr * oc
    Acc = -a * a * D * occ

    def jet_mul(x, y):
        f1, r1, c1, rr1, rc1, cc1 = x
        f2, r2, c2, rr2, rc2, cc2 = y
        return (
            f1 * f2,
            r1 * f2 + f1 * r2,
            c1 * f2 + f1 * c2,
            rr1 * f2 + 2 * r1 * r2 + f1 * rr2,
            rc1 * f2 + r1 * c2 + c1 * r2 + f1 * rc2,
            cc1 * f2 + 2 * c1 * c2 + f1 * cc2,
        )

    def jet_inv(x):
        f, fr, fc, frr, frc, fcc = x
        iv = 1.0 / f
        iv2 = iv * iv
        iv3 = iv2 * iv
        return (
            iv,
            -fr * iv2,
            -fc * iv2,
            (2 * fr * fr - f * frr) * iv3,
            (2 * fr * fc - f * frc) * iv3,
            (2 * fc * fc - f * fcc) * iv3,
        )

    jS = (S, Sr, Sc, Srr, Src, Scc)
    jD = (D, Dr, 0 * r, Drr, 0 * r, 0 * r)
    jo = (om_c, 0 * r, oc, 0 * r, 0 * r, occ)
    jA = (A, Ar, Ac, Arr, Arc, Acc)
    jiS = jet_inv(jS)
    jiD = jet_inv(jD)
    jio = jet_inv(jo)
    jiA = jet_inv(jA)
    jw = jet_mul((2.0 * a * r, 2.0 * a + 0 * r, 0 * r, 0 * r, 0 * r, 0 * r), jiA)

    if H is None:
        j1 = j2 = j3 = j4 = (1.0 + 0 * r, 0 * r, 0 * r, 0 * r, 0 * r, 0 * r)
    else:
        def hjet(d):
            return (1.0 + zeta * d['f'], zeta * d['dr'], zeta * d['dc'],
                    zeta * d['drr'], zeta * d['drc'], zeta * d['dcc'])
        j1, j2, j3, j4 = [hjet(d) for d in H]

    jSD_A = jet_mul(jet_mul(jS, jD), jiA)
    jAo_S = jet_mul(jet_mul(jA, jo), jiS)
    jw_eff = jet_mul(jw, j2)

    jg00_a = jet_mul(jSD_A, j1)
    jg33 = jet_mul(jAo_S, j4)
    jg03 = jet_mul(jg33, jw_eff)
    jg03 = tuple(-x for x in jg03)
    jg00 = tuple(-a_ + b_ for a_, b_ in zip(jg00_a, jet_mul(jg33, jet_mul(jw_eff, jw_eff))))
    jg11 = jet_mul(j3, jet_mul(jS, jiD))
    jg22 = jet_mul(j3, jet_mul(jS, jio))

    g = np.zeros((n, 4, 4), dtype=dtype)
    dg = np.zeros((n, 4, 4, 4), dtype=dtype)
    ddg = np.zeros((n, 4, 4, 4, 4), dtype=dtype)

    def put(i, j, jt):
        val, vr, vc, vrr, vrc, vcc = jt
        g[:, i, j] = g[:, j, i] = val
        dg[:, 1, i, j] = dg[:, 1, j, i] = vr
        dg[:, 2, i, j] = dg[:, 2, j, i] = vc
        ddg[:, 1, 1, i, j] = ddg[:, 1, 1, j, i] = vrr
        ddg[:, 1, 2, i, j] = ddg[:, 1, 2, j, i] = vrc
        ddg[:, 2, 1, i, j] = ddg[:, 2, 1, j, i] = vrc
        ddg[:, 2, 2, i, j] = ddg[:, 2, 2, j, i] = vcc

    put(0, 0, jg00)
    put(0, 3, jg03)
    put(1, 1, jg11)
    put(2, 2, jg22)
    put(3, 3, jg33)

    # Analytic block inverse (0,3) + diagonal (1), (2)
    ginv = np.zeros((n, 4, 4), dtype=dtype)
    ginv[:, 1, 1] = 1.0 / g[:, 1, 1]
    ginv[:, 2, 2] = 1.0 / g[:, 2, 2]
    det03 = g[:, 0, 0] * g[:, 3, 3] - g[:, 0, 3] ** 2
    ginv[:, 0, 0] = g[:, 3, 3] / det03
    ginv[:, 3, 3] = g[:, 0, 0] / det03
    ginv[:, 0, 3] = ginv[:, 3, 0] = -g[:, 0, 3] / det03
    return g, ginv, dg, ddg


def curvature_from_jets(g, ginv, dg, ddg):
    """Compute Gamma^i_jk, d_u Gamma^i_jk, R^i_jkl, R_ij, R_i^j from metric jets.
    Convention: [nabla_rho, nabla_sigma] V^mu = R^mu_{nu rho sigma} V^nu.
    """
    # Gamma^i_jk = 1/2 g^{im} (d_j g_{mk} + d_k g_{mj} - d_m g_{jk})
    C = 0.5 * (dg.transpose(0, 2, 1, 3) + dg.transpose(0, 2, 3, 1) - dg)  # [p, m, j, k]
    G = np.einsum('pim,pmjk->pijk', ginv, C)
    # d_u g^{im} = -g^{ia} (d_u g_{ab}) g^{bm}
    dginv = -np.einsum('pia,puab,pbm->puim', ginv, dg, ginv)
    dC = 0.5 * (ddg.transpose(0, 1, 3, 2, 4) + ddg.transpose(0, 1, 3, 4, 2) - ddg)  # [p, u, m, j, k]
    dG = np.einsum('pim,pumjk->puijk', ginv, dC) + np.einsum('puim,pmjk->puijk', dginv, C)
    # R^i_jkl = d_k G^i_jl - d_l G^i_jk + G^i_km G^m_jl - G^i_lm G^m_jk
    T = dG.transpose(0, 2, 4, 1, 3) + np.einsum('pikm,pmjl->pijkl', G, G)
    Riem_u = T - T.swapaxes(3, 4)
    Ric = np.einsum('pkikl->pil', Riem_u)
    Ric_mix = np.einsum('pik,pkj->pij', Ric, ginv)
    return G, dG, Riem_u, Ric, Ric_mix


def kerr_curvature_invariants(a, r, chi):
    """Exact analytic K = R_{abcd}R^{abcd} and P = *R_{abcd}R^{abcd} for Kerr (M=1).
    Sign convention: eps^{t r chi phi} = +1/sqrt(-g), so eps_{t r chi phi} = -sqrt(-g).
    Check sign numerically once against Levi-Civita contraction!
    """
    S = r * r + a * a * chi * chi
    K = 48.0 * (r**6 - 15*r**4*a**2*chi**2 + 15*r**2*a**4*chi**4 - a**6*chi**6) / S**6
    P = -96.0 * a * chi * r * (3*r**2 - a**2*chi**2) * (r**2 - 3*a**2*chi**2) / S**6
    return K, P


def dual_riemann_and_P(g, ginv, Riem_u):
    """Compute *R^{ab}_{cd} = 1/2 eps^{abef} R_{efcd} and P = *R_{abcd} R^{abcd}.
    Convention: eps^{t r chi phi} = +1/sqrt(-g) (note chi = cos(theta), so [t r chi phi] = +1).
    """
    n = g.shape[0]
    dtype = g.dtype
    # Note det(g) < 0 for real metric
    sqrt_mg = np.sqrt(-np.linalg.det(g))
    # Build Levi-Civita symbol
    lc = np.zeros((4, 4, 4, 4), dtype=float)
    import itertools
    for p in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        lc[p] = 1.0 if inv % 2 == 0 else -1.0
    eps_up = lc[None, ...] / sqrt_mg[:, None, None, None, None]
    R_down = np.einsum('pia,pajkl->pijkl', g, Riem_u)
    R_up = np.einsum('pae,pbf,pcg,pdh,pefgh->pabcd', ginv, ginv, ginv, ginv, R_down, optimize=True)
    # *R_{abcd} = 1/2 eps_{abef} R^{ef}_{cd}; eps_{abef} = -sqrt(-g) lc_{abef}
    # Here compute *R^{ab}_{cd} = 1/2 eps^{abef} R_{efcd} and *R^{abcd}
    sR_up2_dn2 = 0.5 * np.einsum('pabef,pefcd->pabcd', eps_up, R_down, optimize=True)
    sR_up = np.einsum('pabef,pcf,pdg,pefg->pabcd', eps_up, ginv, ginv, R_down[:, :, :, :], optimize=True) if False else \
        np.einsum('pabef,pefcd,pcg,pdh->pabgh', 0.5 * eps_up, R_down, ginv, ginv, optimize=True)
    # Wait: P = *R_{abcd} R^{abcd} = *R^{abcd} R_{abcd}
    P = np.einsum('pabcd,pabcd->p', sR_up, R_down, optimize=True)
    K = np.einsum('pabcd,pabcd->p', R_up, R_down, optimize=True)
    return sR_up, sR_up2_dn2, R_up, R_down, K, P


def _levi_civita_4():
    import itertools
    lc = np.zeros((4, 4, 4, 4), dtype=float)
    for p in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        lc[p] = 1.0 if inv % 2 == 0 else -1.0
    return lc

_LC4 = _levi_civita_4()
# Precomputed dense (16, 16) matricization of _LC4 for fast BLAS contractions
_LC4_16 = _LC4.reshape(16, 16)


def _contract_lc_left(R_up2_dn2):
    """M[p, m, l, a, b] = lc[m, l, g, d] R^{gd}_{ab}[p, g, d, a, b] via single matmul."""
    n = R_up2_dn2.shape[0]
    # R_up2_dn2: (p, g, d, a, b) -> (16, p*16)
    X = R_up2_dn2.reshape(n, 16, 16).transpose(1, 0, 2).reshape(16, n * 16)
    return (_LC4_16 @ X).reshape(16, n, 16).transpose(1, 0, 2).reshape(n, 4, 4, 4, 4)


def _contract_lc_ddv(ddv_mix):
    """N_[p, n, a, b, l] = lc[n, s, a, b] ddv_mix[p, l, s] via fast matmul."""
    n = ddv_mix.shape[0]
    # lc[n, s, a, b] -> (s, n*a*b) = (4, 64)
    lc_s = _LC4.transpose(1, 0, 2, 3).reshape(4, 64)
    # ddv_mix[p, l, s] -> (p*l, s)
    return (ddv_mix.reshape(n * 4, 4) @ lc_s).reshape(n, 4, 4, 4, 4).transpose(0, 2, 3, 4, 1)


def source_tensor_mixed(theory, g, ginv, dg, ddg, v_val, v_d, v_dd_coord,
                        include_ricci_terms=True, eps_sign=1.0):
    """Compute exact mixed source tensor S_mu^nu and scalar residual E_v = Box v + Q
    for ANY 4D metric g (real or complex-step!) and scalar v (val, d_i v, d_i d_j v).
    eps_sign: +1 for right-handed BL (t, r, chi=cos th, phi) coords,
              -1 for ingoing Kerr (v, r, theta, phi_in) coords (det J = -sin th < 0).
    Matches 2608.05268 Eq. (17) (and verified by covariant conservation!).
    """
    n = g.shape[0]
    dtype = np.result_type(g, v_d, v_dd_coord)
    G, dG, Riem_u, Ric, Ric_mix = curvature_from_jets(g, ginv, dg, ddg)
    # Covariant 2nd derivative of scalar: nabla_i nabla_j v = d_i d_j v - Gamma^k_ij d_k v
    v_dd = v_dd_coord - np.einsum('pkij,pk->pij', G, v_d)
    box_v = np.einsum('pij,pij->p', ginv, v_dd)
    v_up = np.einsum('pnm,pm->pn', ginv, v_d)
    T_phi = 0.5 * v_d[:, :, None] * v_up[:, None, :]

    if theory == 'sGB':
        # R^{gd}_{ab} = g^{df} R^g_{fab}
        R_up2_dn2 = np.einsum('pdf,pgfab->pgdab', ginv, Riem_u)
        ddv_mix = np.einsum('plk,psk->pls', ginv, v_dd)
        # Fast BLAS-backed generalized Kronecker contraction (zero einsum_path overhead!)
        M = _contract_lc_left(R_up2_dn2)  # (p, m, l, a, b)
        N_ = _contract_lc_ddv(ddv_mix)    # (p, n, a, b, l)
        # A[p, m, n] = sum_{l,a,b} M[p,m,l,a,b] N_[p,n,a,b,l]
        A = np.einsum('pmlab,pnabl->pmn', M, N_)
        trA = A[:, 0, 0] + A[:, 1, 1] + A[:, 2, 2] + A[:, 3, 3]
        S = A - 0.5 * trA[:, None, None] * np.eye(4, dtype=dtype)[None, :, :] - T_phi
        # Gauss-Bonnet invariant Q_sGB = R_{abcd}R^{abcd} - 4 R_{ab}R^{ab} + R^2
        # Equivalently: R^{gd}_{ab} R^{ab}_{gd} = R_{abcd} R^{abcd} (zero 4-index ginv chains!)
        K = np.einsum('pgdab,pabgd->p', R_up2_dn2, R_up2_dn2)
        Ric_up = np.einsum('pia,pjb,pab->pij', ginv, ginv, Ric)
        Rsc = Ric_mix[:, 0, 0] + Ric_mix[:, 1, 1] + Ric_mix[:, 2, 2] + Ric_mix[:, 3, 3]
        Q = K - 4.0 * np.einsum('pij,pij->p', Ric_up, Ric) + Rsc ** 2
        return S, box_v + Q
    elif theory == 'dCS':
        # eps^{abef} = eps_sign * lc^{abef} / sqrt(-det g)
        sqrt_mg = np.sqrt(-np.linalg.det(g))
        inv_s = eps_sign / sqrt_mg
        # R^{gd}_{ab} = g^{df} R^g_{fab}; R_{ef}{}^{ns} = R^{ns}_{ef} by pair symmetry!
        R_up2_dn2 = np.einsum('pdf,pgfab->pgdab', ginv, Riem_u)
        # M[p, d, m, n, s] = lc[d, m, e, f] R^{ns}_{ef}[p, n, s, e, f]
        # Transpose R_up2_dn2 (p, n, s, e, f) -> (p, e, f, n, s) to reuse _contract_lc_left!
        M_dmns = _contract_lc_left(R_up2_dn2.transpose(0, 3, 4, 1, 2))
        sR_up = (0.5 * inv_s)[:, None, None, None, None] * M_dmns
        # [A_dCS]^{mu nu} = -4 (nabla_s nabla_d v) *R^{d (mu nu) s}
        A_up = -2.0 * (np.einsum('psd,pdmns->pmn', v_dd, sR_up) +
                       np.einsum('psd,pdnms->pmn', v_dd, sR_up))
        A_mix = np.einsum('pma,pan->pmn', g, A_up)
        S = A_mix - T_phi
        # Pontryagin density P = *R_{abcd} R^{abcd} = (1/2) eps^{abef} R_{ef}{}^{cd} R_{abcd}
        # = (1/2) inv_s * M_dmns[p, a, b, c, d] * R_down[p, a, b, c, d]!
        R_down = np.einsum('pia,pajkl->pijkl', g, Riem_u)
        Q = 0.5 * inv_s * np.einsum('pabcd,pabcd->p', M_dmns, R_down)
        return S, box_v + Q
    else:
        raise ValueError(theory)


def solve_scalar_bg(a, theory, Nz=40, Nl=14, oversample_z=1.5, oversample_l=1.5):
    """Solve Box^(0) vartheta + Q^(0) = 0 on Kerr (M=1, spin a) via spectral collocation.
    sGB: parity=0, z_power=1 (vartheta ~ Q/r).
    dCS: parity=1, z_power=2 (vartheta ~ D chi / r^2).
    """
    rp = 1.0 + np.sqrt(1.0 - a * a)
    parity = 0 if theory == 'sGB' else 1
    z_power = 1 if theory == 'sGB' else 2
    n_u = (Nz + 1) * (Nl + 1)

    Mz = int(np.ceil(oversample_z * (Nz + 1)))
    Ml = int(np.ceil(oversample_l * (Nl + 1)))
    # Chebyshev-Gauss nodes in z in (-1, 1) (avoids z=-1 where r=inf)
    iz = np.arange(Mz)
    z_g = np.cos((iz + 0.5) * np.pi / Mz)
    # Positive Gauss-Legendre nodes in chi in (0, 1)
    xg, _ = np.polynomial.legendre.leggauss(2 * Ml)
    c_g = xg[xg > 0]
    r_g = 2.0 * rp / (z_g + 1.0)
    RR, CC = np.meshgrid(r_g, c_g, indexing='ij')
    ZZ, _ = np.meshgrid(z_g, c_g, indexing='ij')
    rr_f, cc_f, zz_f = RR.ravel(), CC.ravel(), ZZ.ravel()
    n_p = len(rr_f)

    # Kerr background scalars:
    # Sigma * Box v = d_r (Delta d_r v) + d_chi ((1-chi^2) d_chi v)
    D = rr_f * rr_f - 2.0 * rr_f + a * a
    Dr = 2.0 * rr_f - 2.0
    S = rr_f * rr_f + a * a * cc_f * cc_f
    om_c = 1.0 - cc_f * cc_f
    K, P = kerr_curvature_invariants(a, rr_f, cc_f)
    Q = K if theory == 'sGB' else P
    rhs = -S * Q  # (Sigma * Box v) = -Sigma * Q

    # Basis derivatives at (zz_f, cc_f)
    T, dT, ddT = cheb_T_d(zz_f, Nz)
    ls = np.array([2 * l + parity for l in range(Nl + 1)])
    Leg, dLeg, ddLeg = leg_P_d(cc_f, int(ls[-1]))
    Leg, dLeg, ddLeg = Leg[:, ls], dLeg[:, ls], ddLeg[:, ls]

    u = 0.5 * (zz_f + 1.0)
    w = u ** z_power
    wp = 0.5 * z_power * u ** (z_power - 1)
    wpp = 0.25 * z_power * (z_power - 1) * u ** (z_power - 2) if z_power >= 2 else 0.0 * u

    dz_dr = -2.0 * rp / rr_f ** 2
    d2z_dr2 = 4.0 * rp / rr_f ** 3

    # For each radial basis T_n(z), compute radial operator R_op[w T_n] = d_r (Delta d_r (w T_n))
    f_r = w[:, None] * T
    fz_r = wp[:, None] * T + w[:, None] * dT
    fzz_r = wpp[:, None] * T + 2.0 * wp[:, None] * dT + w[:, None] * ddT
    fr_r = dz_dr[:, None] * fz_r
    frr_r = (dz_dr ** 2)[:, None] * fzz_r + d2z_dr2[:, None] * fz_r
    Rad = D[:, None] * frr_r + Dr[:, None] * fr_r  # (n_p, Nz+1)

    # Angular operator A_op[P_l] = d_c ((1-c^2) d_c P_l) = -l(l+1) P_l!
    Ang = -(ls * (ls + 1))[None, :] * Leg  # (n_p, Nl+1)

    # Total matrix: M[p, n, l] = Rad[p, n] * Leg[p, l] + f_r[p, n] * Ang[p, l]
    # Factor out u^z_power so z=-1 rows don't become zero-scaled!
    scale = 1.0 / (u ** z_power)
    Mat = ((Rad[:, :, None] * Leg[:, None, :] + f_r[:, :, None] * Ang[:, None, :]) * scale[:, None, None]).reshape(n_p, n_u)
    b = rhs * scale
    # Row normalize
    rmax = np.max(np.abs(Mat), axis=1)
    Mat /= rmax[:, None]
    b /= rmax
    sol, _, _, _ = np.linalg.lstsq(Mat, b, rcond=None)
    coeffs = sol.reshape(Nz + 1, Nl + 1)

    # Compute off-grid residual
    z_chk = np.linspace(-0.98, 0.999, 40)
    c_chk = np.linspace(0.0, 0.999, 25)
    RRc, CCc = np.meshgrid(2.0 * rp / (z_chk + 1.0), c_chk, indexing='ij')
    vd = eval_series_2d(coeffs, z_chk, c_chk, rp, parity=parity, z_power=z_power)
    Dc = RRc * RRc - 2.0 * RRc + a * a
    Drc = 2.0 * RRc - 2.0
    Sc = RRc * RRc + a * a * CCc * CCc
    Kc, Pc = kerr_curvature_invariants(a, RRc, CCc)
    Qc = Kc if theory == 'sGB' else Pc
    box_v = (Dc * vd['drr'] + Drc * vd['dr'] + (1.0 - CCc ** 2) * vd['dcc'] - 2.0 * CCc * vd['dc']) / Sc
    res = np.max(np.abs(box_v + Qc))
    rel_res = np.max(np.abs(box_v + Qc) / (np.abs(Qc) + 1e-12))
    # Scalar charge: lim_{r->inf} r * vartheta (sGB) or r^2 * vartheta / chi (dCS)
    Q_charge = None
    if theory == 'sGB':
        # At z = -1, u = rp/r, so r*v -> rp * sum_n (-1)^n c[n, 0]
        Q_charge = float(rp * np.sum(coeffs[:, 0] * ((-1.0) ** np.arange(Nz + 1))))
    return {
        'a': a, 'rp': rp, 'theory': theory, 'parity': parity, 'z_power': z_power,
        'coeffs': coeffs, 'Nz': Nz, 'Nl': Nl, 'res_abs': float(res), 'res_rel': float(rel_res),
        'Q_charge': Q_charge,
    }


def _lin_ricci_operator_on_grid(a, r_f, c_f, H_basis_vals, step=1e-20):
    """Unused placeholder — see analytic/complex-step vectorized builder in solve_metric_bg."""
    pass


def solve_metric_bg(scalar_bg, Nz=36, Nl=12, oversample_z=1.5, oversample_l=1.5, fix_adm=True):
    """Solve [R_mu^nu]^(1)[H] + [S_mu^nu]^(0) = 0 on Kerr (M=1, spin a) for H_1, H_2, H_3, H_4.
    Uses complex-step differentiation of the exact mixed Ricci tensor R_mu^nu of the ansatz.
    Boundary conditions:
      - Axis regularity H3(r, +-1) = H4(r, +-1)
      - If fix_adm=True (default): H1(inf)=0, H3(inf)=H4(inf)=c_inf, lim r*H1=-c_inf, H2(inf)=-1.5*c_inf
      - If fix_adm=False (2608.05268 fixed kappa, Omega_H): H1(inf)=0, H3(inf)=H4(inf), H1(r+)=H3(r+), H2(r+)=0
    """
    a = scalar_bg['a']
    rp = scalar_bg['rp']
    theory = scalar_bg['theory']
    # Basis: H_i(z, chi) = sum_{n=0}^{Nz} sum_{l=0}^{Nl} v[i,n,l] T_n(z) P_{2l}(chi)
    n_rad = Nz + 1
    n_ang = Nl + 1
    n_per_fn = n_rad * n_ang
    n_unk = 4 * n_per_fn

    Mz = int(np.ceil(oversample_z * n_rad))
    Ml = int(np.ceil(oversample_l * n_ang))
    iz = np.arange(Mz)
    z_g = np.cos((iz + 0.5) * np.pi / Mz)
    xg, _ = np.polynomial.legendre.leggauss(2 * Ml)
    c_g = xg[xg > 0]
    ZZ, CC = np.meshgrid(z_g, c_g, indexing='ij')
    zz_f, cc_f = ZZ.ravel(), CC.ravel()
    rr_f = 2.0 * rp / (zz_f + 1.0)
    n_p = len(rr_f)

    # Evaluate background scalar and derivatives at collocation points
    vd = eval_series_pts(scalar_bg['coeffs'], zz_f, cc_f, rp,
                         parity=scalar_bg['parity'], z_power=scalar_bg['z_power'])
    v_d = np.zeros((n_p, 4))
    v_d[:, 1] = vd['dr']
    v_d[:, 2] = vd['dc']
    v_dd = np.zeros((n_p, 4, 4))
    v_dd[:, 1, 1] = vd['drr']
    v_dd[:, 1, 2] = v_dd[:, 2, 1] = vd['drc']
    v_dd[:, 2, 2] = vd['dcc']

    # Evaluate exact Kerr geometry & source tensor S_mu^nu at collocation points
    g0, gi0, dg0, ddg0 = kerr_bl_metric_and_derivs(a, rr_f, cc_f)
    S0, _ = source_tensor_mixed(theory, g0, gi0, dg0, ddg0, vd['f'], v_d, v_dd)
    # The 6 nonzero components of R_mu^nu for stationary axisymmetric ansatz:
    # (0,0), (0,3), (3,0), (3,3), (1,1), (2,2), (1,2), (2,1) -> 6 independent: (0,0),(0,3),(3,3),(1,1),(2,2),(1,2)
    comps = [(0, 0), (0, 3), (3, 3), (1, 1), (2, 2), (1, 2)]
    rhs_pts = np.stack([-S0[:, i, j] for (i, j) in comps], axis=1)  # (n_p, 6)

    # Compute exact Jacobian of [R_mu^nu] wrt jet of H_i = (f, dr, dc, drr, drc, dcc) via complex step!
    eps = 1e-20
    jet_keys = ['f', 'dr', 'dc', 'drr', 'drc', 'dcc']
    # J_ric[p, comp_idx, i_H, k_jet]
    J_ric = np.zeros((n_p, 6, 4, 6), dtype=float)
    z0 = np.zeros(n_p)
    zero_d = {k: z0 for k in jet_keys}
    for iH in range(4):
        for kj, key in enumerate(jet_keys):
            H_pert = [dict(zero_d) for _ in range(4)]
            H_pert[iH][key] = np.full(n_p, 1j * eps)
            gp, gip, dgp, ddgp = kerr_bl_metric_and_derivs(a, rr_f, cc_f, H=H_pert, zeta=1.0)
            _, _, _, _, Ric_mix_p = curvature_from_jets(gp, gip, dgp, ddgp)
            for ci, (mu, nu) in enumerate(comps):
                J_ric[:, ci, iH, kj] = Ric_mix_p[:, mu, nu].imag / eps

    # Weight equations to balance r->inf and r->r+ (note R_mu^nu ~ 1/r^4 for sGB, 1/r^6 for dCS,
    # and multiply (1,2) by sin(theta)/sqrt(Delta) for conditioning, and multiply by r^2 * Delta^{1/2}?)
    # Check exact scaling: multiplying each row by (r/rp)^2 keeps r->inf finite!
    # Also multiply (0,3) by (r/a) when a>0? Better: row-normalize each collocation equation!
    # Note: at a=0, (0,3) is identically 0, so zero rows get filtered cleanly (or handled via lstsq).
    T, dT, ddT = cheb_T_d(zz_f, Nz)
    ls = np.array([2 * l for l in range(Nl + 1)])
    P, dP, ddP = leg_P_d(cc_f, int(ls[-1]))
    P, dP, ddP = P[:, ls], dP[:, ls], ddP[:, ls]
    dz_dr = -2.0 * rp / rr_f ** 2
    d2z_dr2 = 4.0 * rp / rr_f ** 3

    # Build basis jet arrays: B_jet[p, k_jet, n, l]
    # f=T*P, dr=dz_dr*dT*P, dc=T*dP, drr=dz_dr^2*ddT*P+d2z_dr2*dT*P, drc=dz_dr*dT*dP, dcc=T*ddP
    # To save memory, assemble Mat directly (6*n_p, 4*n_per_fn):
    Mat = np.zeros((6 * n_p, n_unk), dtype=float)
    b = rhs_pts.T.reshape(-1)  # (6*n_p,) ordered by ci then p

    # Note: optimize by contracting k_jet over basis first for each (ci, iH)
    for iH in range(4):
        c0 = iH * n_per_fn
        for ci in range(6):
            r0 = ci * n_p
            J = J_ric[:, ci, iH, :]  # (n_p, 6)
            # Combine radial-derivative coefficients multiplying P, dP, ddP:
            cf_P = J[:, 0:1] * T + (J[:, 1] * dz_dr + J[:, 3] * d2z_dr2)[:, None] * dT + (J[:, 3] * dz_dr**2)[:, None] * ddT
            cf_dP = J[:, 2:3] * T + (J[:, 4] * dz_dr)[:, None] * dT
            cf_ddP = J[:, 5:6] * T
            block = (cf_P[:, :, None] * P[:, None, :]
                     + cf_dP[:, :, None] * dP[:, None, :]
                     + cf_ddP[:, :, None] * ddP[:, None, :])
            Mat[r0:r0 + n_p, c0:c0 + n_per_fn] = block.reshape(n_p, n_per_fn)

    # For a == 0, H_2 is completely decoupled (and vanishes by parity/symmetry); add tiny identity on H2 so lstsq sets H2=0!
    extra_rows = []
    extra_rhs = []

    if abs(a) < 1e-12:
        # Enforce H2 == 0 identically
        for k in range(n_per_fn):
            row = np.zeros(n_unk)
            row[1 * n_per_fn + k] = 1.0
            extra_rows.append(row)
            extra_rhs.append(0.0)

    # Axis regularity BC: H3(r, chi=1) - H4(r, chi=1) = 0 at Chebyshev-Lobatto points in z
    z_bc = np.cos(np.arange(n_rad) * np.pi / Nz)
    T_bc, dT_bc, _ = cheb_T_d(z_bc, Nz)
    P_ax = np.ones(n_ang)  # P_{2l}(1) = 1
    axis_wt = 1.0
    for iz_i in range(n_rad):
        row = np.zeros(n_unk)
        tn = T_bc[iz_i]
        row[2 * n_per_fn:3 * n_per_fn] = (tn[:, None] * P_ax[None, :]).ravel()
        row[3 * n_per_fn:4 * n_per_fn] = -(tn[:, None] * P_ax[None, :]).ravel()
        extra_rows.append(axis_wt * row)
        extra_rhs.append(0.0)

    # Infinity and gauge/ADM boundary conditions at Gauss-Legendre angles in [0, 1]
    c_bc, _ = np.polynomial.legendre.leggauss(2 * n_ang)
    c_bc = c_bc[c_bc > 0]
    P_bc, _, _ = leg_P_d(c_bc, 2 * Nl)
    P_bc = P_bc[:, ls]
    T_inf, dT_inf, _ = cheb_T_d(np.array([-1.0]), Nz)
    T_inf, dT_inf = T_inf[0], dT_inf[0]
    # Note: lim_{r->inf} r H1(r, chi) = 2*rp * dH1/dz |_{z=-1} (since z = 2*rp/r - 1 => dz = -2*rp/r^2 dr, d(H1)/d(1/r) = 2*rp * dH1/dz)!
    if fix_adm:
        for ic in range(len(c_bc)):
            pc = P_bc[ic]
            # 1) H1(inf, c) = 0
            r1 = np.zeros(n_unk)
            r1[0:n_per_fn] = (T_inf[:, None] * pc[None, :]).ravel()
            extra_rows.append(r1); extra_rhs.append(0.0)
            # 2) H3(inf, c) - H4(inf, c) = 0
            r2 = np.zeros(n_unk)
            r2[2 * n_per_fn:3 * n_per_fn] = (T_inf[:, None] * pc[None, :]).ravel()
            r2[3 * n_per_fn:4 * n_per_fn] = -(T_inf[:, None] * pc[None, :]).ravel()
            extra_rows.append(r2); extra_rhs.append(0.0)
            # 3) lim_{r->inf} r H1 + H4(inf) = 0 (fixes ADM mass M = 1!)
            #    Wait: check sign! g_tt = -(1 - 2/r)(1 + zeta H1) = -1 + 2/r - zeta * (2*rp*dH1/dz)/r
            #    And spatial metric = (1 + zeta c_inf)(dr^2 + r^2 dOmega^2) => r_phys = (1 + 0.5*zeta*c_inf) r
            #    So 2/r = (2 + zeta*c_inf)/r_phys => g_tt = -1 + (2 + zeta*(c_inf - lim r H1))/r_phys!
            #    So ADM mass M = 1 requires lim_{r->inf} r H1 = +c_inf = +H4(inf)!
            #    (Let's verify this sign on Schwarzschild sGB: r*H1_s = -49/40 while c_inf = -49/40, YES +c_inf!)
            r3 = np.zeros(n_unk)
            r3[0:n_per_fn] = (2.0 * rp * dT_inf[:, None] * pc[None, :]).ravel()
            r3[3 * n_per_fn:4 * n_per_fn] = -(T_inf[:, None] * pc[None, :]).ravel()
            extra_rows.append(r3); extra_rhs.append(0.0)
            # 4) H2(inf) + 1.5*H4(inf) = 0 (fixes ADM J = a! Wait: check g_{t phi} = -(1+zeta(H2+H4))*2a/r_phys*(1+0.5*zeta*c_inf)*sin^2 th)
            if abs(a) >= 1e-12:
                r4 = np.zeros(n_unk)
                r4[1 * n_per_fn:2 * n_per_fn] = (T_inf[:, None] * pc[None, :]).ravel()
                r4[3 * n_per_fn:4 * n_per_fn] = 1.5 * (T_inf[:, None] * pc[None, :]).ravel()
                extra_rows.append(r4); extra_rhs.append(0.0)
    else:
        # 2608.05268 fixed kappa, Omega_H conditions
        T_hor, _, _ = cheb_T_d(np.array([1.0]), Nz)
        T_hor = T_hor[0]
        for ic in range(len(c_bc)):
            pc = P_bc[ic]
            r1 = np.zeros(n_unk); r1[0:n_per_fn] = (T_inf[:, None] * pc[None, :]).ravel()
            extra_rows.append(r1); extra_rhs.append(0.0)
            r2 = np.zeros(n_unk)
            r2[2 * n_per_fn:3 * n_per_fn] = (T_inf[:, None] * pc[None, :]).ravel()
            r2[3 * n_per_fn:4 * n_per_fn] = -(T_inf[:, None] * pc[None, :]).ravel()
            extra_rows.append(r2); extra_rhs.append(0.0)
            r3 = np.zeros(n_unk)
            r3[0:n_per_fn] = (T_hor[:, None] * pc[None, :]).ravel()
            r3[2 * n_per_fn:3 * n_per_fn] = -(T_hor[:, None] * pc[None, :]).ravel()
            extra_rows.append(r3); extra_rhs.append(0.0)
            if abs(a) >= 1e-12:
                r4 = np.zeros(n_unk); r4[1 * n_per_fn:2 * n_per_fn] = (T_hor[:, None] * pc[None, :]).ravel()
                extra_rows.append(r4); extra_rhs.append(0.0)

    # Row-normalize PDE equations, drop identically zero rows (e.g. (0,3) at a=0)
    rmax = np.max(np.abs(Mat), axis=1)
    keep = rmax > 1e-14
    Mat = Mat[keep] / rmax[keep, None]
    b = b[keep] / rmax[keep]

    Mat_bc = np.array(extra_rows, dtype=float)
    b_bc = np.array(extra_rhs, dtype=float)
    bmax = np.max(np.abs(Mat_bc), axis=1)
    Mat_bc = (Mat_bc / bmax[:, None]) * 10.0  # slight weight on BCs
    b_bc = (b_bc / bmax) * 10.0

    A_all = np.vstack([Mat, Mat_bc])
    b_all = np.concatenate([b, b_bc])

    sol, _, rank, svals = np.linalg.lstsq(A_all, b_all, rcond=None)
    coeffs = sol.reshape(4, n_rad, n_ang)

    # Residual diagnostics on interior AND off-grid points!
    pde_res = float(np.max(np.abs(Mat @ sol - b)))
    bc_res = float(np.max(np.abs(Mat_bc @ sol - b_bc)) / 10.0)

    # Check off-grid PDE residual + zeroth law + rigidity + ADM charges + validity diagnostics
    z_chk = np.linspace(-0.97, 0.999, 30)
    c_chk = np.linspace(0.0, 0.99, 18)
    ZZc, CCc = np.meshgrid(z_chk, c_chk, indexing='ij')
    zzc, ccc = ZZc.ravel(), CCc.ravel()
    rrc = 2.0 * rp / (zzc + 1.0)
    H_chk = [eval_series_pts(coeffs[i], zzc, ccc, rp, parity=0, z_power=0) for i in range(4)]
    v_chk = eval_series_pts(scalar_bg['coeffs'], zzc, ccc, rp,
                            parity=scalar_bg['parity'], z_power=scalar_bg['z_power'])
    vd_c = np.zeros((len(rrc), 4)); vd_c[:, 1] = v_chk['dr']; vd_c[:, 2] = v_chk['dc']
    vdd_c = np.zeros((len(rrc), 4, 4))
    vdd_c[:, 1, 1] = v_chk['drr']; vdd_c[:, 1, 2] = vdd_c[:, 2, 1] = v_chk['drc']; vdd_c[:, 2, 2] = v_chk['dcc']
    g0c, gi0c, dg0c, ddg0c = kerr_bl_metric_and_derivs(a, rrc, ccc)
    S0c, _ = source_tensor_mixed(theory, g0c, gi0c, dg0c, ddg0c, v_chk['f'], vd_c, vdd_c)
    gpc, gipc, dgpc, ddgpc = kerr_bl_metric_and_derivs(a, rrc, ccc, H=H_chk, zeta=1j * eps)
    _, _, _, _, Ric_pc = curvature_from_jets(gpc, gipc, dgpc, ddgpc)
    Ric1_c = Ric_pc.imag / eps
    # Relative to source envelope max(|S0c|) per component
    err_abs = 0.0
    err_rel = 0.0
    for mu, nu in comps:
        if abs(a) < 1e-12 and (mu, nu) == (0, 3):
            continue
        diff = np.abs(Ric1_c[:, mu, nu] + S0c[:, mu, nu])
        env = np.max(np.abs(S0c[:, mu, nu])) + 1e-12
        err_abs = max(err_abs, float(np.max(diff)))
        err_rel = max(err_rel, float(np.max(diff) / env))

    # Horizon diagnostics: zeroth law (H1-H3 at r+) and rigidity (H2 at r+)
    c_hor = np.linspace(0.0, 0.99, 25)
    z_hor = np.ones_like(c_hor)
    H_hor = [eval_series_pts(coeffs[i], z_hor, c_hor, rp) for i in range(4)]
    dkappa_rel = 0.5 * (H_hor[0]['f'] - H_hor[2]['f'])
    dOmega_rel = H_hor[1]['f']
    kappa0 = (rp - 1.0) / (2.0 * rp)
    Omega0 = a / (2.0 * rp)

    # Infinity diagnostics: ADM M^(1), J^(1), c_inf, h_{31} - h_{11}
    c_inf_pts = np.linspace(0.0, 1.0, 11)
    z_inf = -np.ones_like(c_inf_pts)
    H_inf = [eval_series_pts(coeffs[i], z_inf, c_inf_pts, rp) for i in range(4)]
    c_inf_val = float(np.mean(H_inf[3]['f']))
    # lim_{r->inf} r H_i = 2*rp * dH_i/dz |_{z=-1}
    T_in, dT_in, _ = cheb_T_d(np.array([-1.0]), Nz)
    h11 = float(2.0 * rp * np.sum(coeffs[0, :, 0] * dT_in[0]))  # l=0 mode of r*H1
    h31 = float(2.0 * rp * np.sum(coeffs[2, :, 0] * dT_in[0]))
    h41 = float(2.0 * rp * np.sum(coeffs[3, :, 0] * dT_in[0]))
    h20 = float(np.mean(H_inf[1]['f']))
    dM_ADM = 0.5 * (c_inf_val - h11)
    dJ_ADM = a * (h20 + 1.5 * c_inf_val) if abs(a) >= 1e-12 else 0.0

    # Check Kretschmann correction K^(1) at (r+, chi=0) and scalar at (r+, chi=0.5)
    r_eq = np.array([rp + 1e-4, rp + 2e-4])  # extrapolate slightly or evaluate directly near r+
    # Better: evaluate K^(1) directly at r_+, chi=0 (using exact smooth grid at z=1 - eps_z)
    # Wait: K is finite at r+! Evaluate at r = rp*(1 + 1e-5) with 1e-18 complex step (no cancellation!)
    r_k = np.array([rp * 1.0005, rp * 1.001, rp * 1.002])
    c_k = np.zeros_like(r_k)
    z_k = 2.0 * rp / r_k - 1.0
    Hk = [eval_series_pts(coeffs[i], z_k, c_k, rp) for i in range(4)]
    g0k, gi0k, dg0k, ddg0k = kerr_bl_metric_and_derivs(a, r_k, c_k, H=Hk, zeta=1j * 1e-14)
    _, _, Riem_k, _, _ = curvature_from_jets(g0k, gi0k, dg0k, ddg0k)
    Rd_k = np.einsum('pia,pajkl->pijkl', g0k, Riem_k)
    Ru_k = np.einsum('pae,pbf,pcg,pdh,pefgh->pabcd', gi0k, gi0k, gi0k, gi0k, Rd_k, optimize=True)
    K_c = np.einsum('pabcd,pabcd->p', Ru_k, Rd_k, optimize=True)
    K1_eq = float(K_c[0].imag / 1e-14)
    K0_eq = float(48.0 / rp ** 6)

    # Scalar at (r+, chi=0.5)
    v_h = float(eval_series_pts(scalar_bg['coeffs'], np.array([1.0]), np.array([0.5]), rp,
                                parity=scalar_bg['parity'], z_power=scalar_bg['z_power'])['f'][0])

    # Tidal force R_{chi_hat chi_hat}^(1) at (r+, chi=0) (2608.05268 Sec VI.C):
    # Evaluated at small dr = r - r+ with horizon-pole removal (or Richardson in dr).
    R_tidal_0, R_tidal_1 = _compute_equatorial_tidal_force(a, rp, coeffs)

    # Perturbative validity bounds (2608.05268): zeta_A = |A0/A1|, ell_A/M = zeta_A^{1/4}
    zeta_K = abs(K0_eq / K1_eq) if abs(K1_eq) > 0 else np.inf
    zeta_R = abs(R_tidal_0 / R_tidal_1) if (abs(a) > 0 and abs(R_tidal_1) > 0) else np.inf
    zeta_max = min(zeta_K, zeta_R)

    return {
        'a': a, 'rp': rp, 'theory': theory, 'fix_adm': fix_adm,
        'Nz': Nz, 'Nl': Nl, 'coeffs': coeffs, 'scalar_bg': scalar_bg,
        'pde_res': pde_res, 'bc_res': bc_res,
        'offgrid_abs': err_abs, 'offgrid_rel': err_rel,
        'sval_min': float(svals[-1]), 'sval_max': float(svals[0]), 'cond': float(svals[0] / svals[-1]),
        'kappa0': float(kappa0), 'dkappa_rel': float(np.mean(dkappa_rel)),
        'dkappa_chi_spread': float(np.ptp(dkappa_rel)),
        'Omega0': float(Omega0), 'dOmega_rel': float(np.mean(dOmega_rel)),
        'dOmega_chi_spread': float(np.ptp(dOmega_rel)),
        'c_inf': c_inf_val, 'h11': h11, 'h31': h31, 'h41': h41, 'h20': h20,
        'dM_ADM': float(dM_ADM), 'dJ_ADM': float(dJ_ADM),
        'v_hor_half': v_h,
        'K0_eq': K0_eq, 'K1_eq': K1_eq,
        'R_tidal_0': float(R_tidal_0), 'R_tidal_1': float(R_tidal_1),
        'zeta_K': float(zeta_K), 'zeta_R': float(zeta_R), 'zeta_max': float(zeta_max),
        'ell_max': float(zeta_max ** 0.25),
    }


def _compute_equatorial_tidal_force(a, rp, coeffs):
    """Compute R_{hat_chi hat_chi} = R_{mu a nu b} e_chi^mu l^a e_chi^nu l^b at (r+, chi=0)
    to O(zeta) via complex step along the zero-angular-momentum equatorial ingoing null ray.
    """
    if abs(a) < 1e-12:
        return 0.0, 0.0
    # Evaluate at several dr = r - r+ and fit c_{-1}/dr + c_0 + c_1 dr (subtracting any residual p=-1 pole!).
    # Note: with exact zeroth law H1(r+)-H3(r+)=const, c_{-1} = 0 identically!
    drs = np.array([1e-3, 2e-3, 4e-3, 8e-3]) * (rp - 1.0)
    r = rp + drs
    c = np.zeros_like(r)
    z = 2.0 * rp / r - 1.0
    H = [eval_series_pts(coeffs[i], z, c, rp) for i in range(4)]
    eps = 1e-14
    zeta = 1j * eps
    g, gi, dg, ddg = kerr_bl_metric_and_derivs(a, r, c, H=H, zeta=zeta)
    _, _, Riem_u, _, _ = curvature_from_jets(g, gi, dg, ddg)
    Rd = np.einsum('pia,pajkl->pijkl', g, Riem_u)

    S = r * r
    D = r * r - 2.0 * r + a * a
    A = (r * r + a * a) ** 2 - a * a * D
    H1, H2, H3 = H[0]['f'], H[1]['f'], H[2]['f']
    # Null vector l^mu with l_t = -1, l_phi = 0 (ZAMO ingoing null ray on equator!)
    # Check: g_{tt} l^t + g_{t phi} l^phi = -1, g_{t phi} l^t + g_{phi phi} l^phi = 0 => l^t = -g^{tt}, l^phi = -g^{t phi}!
    # And g_{rr} (l^r)^2 = -(g^{tt}) => l^r = -sqrt(-g^{tt} / g_{rr})! (EXACT for any metric of this form!)
    l = np.zeros((len(r), 4), dtype=complex)
    l[:, 0] = -gi[:, 0, 0]
    l[:, 3] = -gi[:, 0, 3]
    l[:, 1] = -np.sqrt(-gi[:, 0, 0] / g[:, 1, 1])
    # Unit polar vector e_chi^mu = delta^mu_2 / sqrt(g_{22})
    Rcc = np.einsum('pa b,pa,pb->p', Rd[:, 2, :, 2, :], l, l) / g[:, 2, 2]
    R0 = 3.0 * a * a / rp ** 5
    # Fit Rcc.imag / eps = c_{-1}/dr + c_0 + c_1*dr + c_2*dr^2
    vals = Rcc.imag / eps
    # Design matrix [1/dr, 1, dr, dr^2]
    X = np.column_stack([1.0 / drs, np.ones_like(drs), drs, drs ** 2])
    coef = np.linalg.solve(X, vals)
    return float(R0), float(coef[1])


# ---------------------------------------------------------------------------
# Transform background metric & scalar to horizon-regular ingoing Kerr (v, r, theta, phi)
# ---------------------------------------------------------------------------

def bg_bl_to_ingoing_jets(bg, r, theta, zeta=0.0):
    """Evaluate g^(B), g^(B)-1, dg^(B), ddg^(B) AND vartheta^(B), dv, ddv
    in horizon-regular ingoing coordinates (v, r, theta, phi_in), where:
        dt     = dv - (alpha_*(r) / Delta) dr
        dphi   = dphi_in - (beta_*(r) / Delta) dr
        chi    = cos(theta)
    with alpha_*(r), beta_*(r) chosen so that:
      - the outer horizon r = r_+ is completely smooth & regular to O(zeta),
      - the asymptotic outgoing phase at r -> inf is unchanged (since M=1, J=a fixed,
        and we absorb any h31 - h11 into alpha_* at O(1/r) if nonzero!).
    Supports complex zeta for exact complex-step O(zeta) derivatives!
    """
    a = bg['a']
    rp = bg['rp']
    dk = bg['dkappa_rel']
    dO = bg['dOmega_rel']
    h_diff = bg['h31'] - bg['h11']  # check if nonzero!

    dtype = np.result_type(a, r, theta, zeta)
    r = np.asarray(r, dtype=dtype)
    theta = np.asarray(theta, dtype=dtype)
    chi = np.cos(theta)
    sin_t = np.sin(theta)
    z = 2.0 * rp / r - 1.0
    n = len(r)

    # Evaluate H_i(r, chi) and convert derivatives from chi to theta:
    # d_th f = -sin_t f_c
    # d_th^2 f = sin_t^2 f_cc - cos_t f_c
    # d_r d_th f = -sin_t f_rc
    H_chi = [eval_series_pts(bg['coeffs'][i], z, chi, rp) for i in range(4)]
    g_bl, gi_bl, dg_bl, ddg_bl = kerr_bl_metric_and_derivs(a, r, chi, H=H_chi, zeta=zeta)

    # Convert BL (t, r, chi, phi) -> BL (t, r, theta, phi) using dchi/dtheta = -sin_t, d2chi/dtheta2 = -cos_t
    J_th = np.zeros((n, 4, 4), dtype=dtype)
    J_th[:, 0, 0] = 1.0; J_th[:, 1, 1] = 1.0; J_th[:, 2, 2] = -sin_t; J_th[:, 3, 3] = 1.0
    dJ_th = np.zeros((n, 4, 4, 4), dtype=dtype)  # dJ_th[p, u, i, j] = d_u (dx_old^i / dx_new^j)
    dJ_th[:, 2, 2, 2] = -chi
    ddJ_th = np.zeros((n, 4, 4, 4, 4), dtype=dtype)
    ddJ_th[:, 2, 2, 2, 2] = sin_t

    def transform_metric_jets(g, dg, ddg, J, dJ, ddJ):
        # g'_ab = J^i_a J^j_b g_ij
        # Note: J depends on new coords x' (u, v are new coord indices!)
        # For chain rule on g_ij(x(x')):
        #   dg_u_ij = J^k_u dg_old_k_ij
        #   ddg_uv_ij = J^k_u J^l_v ddg_old_kl_ij + dJ^k_{uv} dg_old_k_ij (Wait: dJ[u, k, v] = d_u (J^k_v))
        gp = np.einsum('pia,pjb,pij->pab', J, J, g, optimize=True)
        dg_x = np.einsum('pku,pkij->puij', J, dg, optimize=True)
        dgp = (np.einsum('pia,pjb,puij->puab', J, J, dg_x, optimize=True)
               + np.einsum('puia,pjb,pij->puab', dJ, J, g, optimize=True)
               + np.einsum('pia,pujb,pij->puab', J, dJ, g, optimize=True))
        ddg_x = (np.einsum('pku,plv,pklij->puvij', J, J, ddg, optimize=True)
                 + np.einsum('pukv,pkij->puvij', dJ, dg, optimize=True))
        ddgp = (np.einsum('pia,pjb,puvij->puvab', J, J, ddg_x, optimize=True)
                + np.einsum('puia,pjb,pvij->puvab', dJ, J, dg_x, optimize=True)
                + np.einsum('pia,pujb,pvij->puvab', J, dJ, dg_x, optimize=True)
                + np.einsum('pvia,pjb,puij->puvab', dJ, J, dg_x, optimize=True)
                + np.einsum('pia,pvjb,puij->puvab', J, dJ, dg_x, optimize=True)
                + np.einsum('puvia,pjb,pij->puvab', ddJ, J, g, optimize=True)
                + np.einsum('puia,pvjb,pij->puvab', dJ, dJ, g, optimize=True)
                + np.einsum('pvia,pujb,pij->puvab', dJ, dJ, g, optimize=True)
                + np.einsum('pia,puvjb,pij->puvab', J, ddJ, g, optimize=True))
        return gp, dgp, ddgp

    g_bt, dg_bt, ddg_bt = transform_metric_jets(g_bl, dg_bl, ddg_bl, J_th, dJ_th, ddJ_th)

    # Now BL (t, r, theta, phi) -> ingoing (v, r, theta, phi_in):
    # t = v - int (alpha_*/Delta) dr,  phi = phi_in - int (beta_*/Delta) dr
    # So J^0_1 = -alpha_*(r)/Delta, J^3_1 = -beta_*(r)/Delta
    # Choose:
    #   alpha_*(r) = (r^2 + a^2) * (1 + zeta * (-dk * (rp/r)^2 + 0.5*h_diff * (r*rp)/(r^2+a^2)?))
    # WAIT: check 1/r coefficient of alpha_*(r)/Delta!
    #   (r^2+a^2)/Delta = 1 + 2/r + O(r^-2).
    #   With g_rr = (1 + zeta*H3)*S/D and -g_tt_cor = (1+zeta*H1)*SD/A:
    #   Near infinity: H1 = h11/r, H3 = h31/r => g_rr^(v) ~ zeta*(h31 - h11)/r - 2*zeta*c_log_r/r
    #   Adding +zeta*(h31 - h11)/2 * r / (r^2+a^2) * (1 - (rp/r)^2)? Wait: at r=rp, we want factor (1 - zeta*dk)!
    #   So set:
    #     alpha_*(r) = (r^2+a^2) * [1 + zeta * (-dk*(rp/r)^2 + 0.5*h_diff*(1 - rp/r)*(rp/r))]
    #   Check r = rp: 1 - rp/r = 0 => alpha_*(rp) = (rp^2+a^2)*(1 - zeta*dk)! EXACT horizon regularity!
    #   Check r -> inf: 0.5*h_diff*(rp/r) gives alpha_*/Delta = 1 + 2/r + zeta*0.5*h_diff*rp/r?
    #   No, we want 0.5*h_diff/r (NO rp factor!):
    #     f_alpha(r) = -dk*(rp/r)^2 + 0.5*h_diff*(r - rp)/r^2
    #   Check r = rp: f_alpha(rp) = -dk!
    #   Check r -> inf: f_alpha(r) = +0.5*h_diff/r + O(r^-2) => cancels g_rr^(v) O(1/r) term identically!
    #     beta_*(r) = a * [1 + zeta * (dO - dk) * (rp/r)^2]
    #   Check r = rp: beta_*(rp) = a*(1 + zeta*(dO - dk))! EXACT horizon regularity of g_{rr} and g_{r phi}!
    #   Check r -> inf: beta_*/Delta = a/r^2 + O(r^-3) -> unchanged!
    D = r * r - 2.0 * r + a * a
    Dr = 2.0 * r - 2.0
    Drr = 2.0 + 0 * r

    def d1_d2_ratio(num, num1, num2, den, den1, den2):
        q = num / den
        q1 = (num1 - q * den1) / den
        q2 = (num2 - 2.0 * q1 * den1 - q * den2) / den
        return q, q1, q2

    # Note: trace-free check of dCS / full ADM check!
    # Check asymptotic metric: g_{rr} ~ (1 + zeta*c_inf) + zeta*h31/r, g_{tt} ~ -(1 - 2/r - zeta*h11/r)
    # Null condition: (alpha_*/Delta)^2 * (-g_{tt}) = g_{rr}
    # => fa(r) = 1 + zeta*(0.5*c_inf + c1/r + c2/r^2), where:
    #    at inf: 0.5*c_inf + 0 = 0.5*c_inf; 1/r: c1 = 0.5*(h31 - h11)
    #    WAIT: at r->inf, h31 - h11 = 2*c1, and g_{tt}*fa^2 = -1 + 2/r + zeta*(h11/r - c_inf + 2*c_inf/r - 2*c1/r)
    #    so to cancel 1/r in g_{rr}: fa_1 = 0.5*(h31 - h11 - 2*c_inf) = 0.5*(h31 - h11) - c_inf? Let's test directly!
    c_inf = bg['c_inf']
    c1 = 0.5 * (h_diff - c_inf)  # wait: verify numerically below!
    # Actually solve directly: g_{rr}/(-g_{tt}) = (1+zeta*H3)/(1+zeta*H1) * (r^2+a^2)^2/Delta^2
    # => sqrt(...) = 1 + zeta * 0.5 * (H3 - H1) = 1 + zeta * (0.5*c_inf + 0.5*(h31 - h11)/r + O(r^-2))
    c1 = 0.5 * h_diff
    c2 = (-dk - 0.5 * c_inf) * rp ** 2 - c1 * rp
    fa = 1.0 + zeta * (0.5 * c_inf + c1 / r + c2 / r ** 2)
    fa1 = zeta * (-c1 / r ** 2 - 2.0 * c2 / r ** 3)
    fa2 = zeta * (2.0 * c1 / r ** 3 + 6.0 * c2 / r ** 4)
    p0, p1, p2 = r * r + a * a, 2.0 * r, 2.0 + 0 * r
    al = p0 * fa
    al1 = p1 * fa + p0 * fa1
    al2 = p2 * fa + 2.0 * p1 * fa1 + p0 * fa2
    # Wait: use exact analytic cancellation of 1/Delta inside g_{rr}, g_{vr}, g_{r phi} at r = rp!
    # At finite interior collocation points (Gauss nodes, r > rp strictly!), Delta > 0 strictly!
    A_s, A_s1, A_s2 = d1_d2_ratio(al, al1, al2, D, Dr, Drr)

    fb = 1.0 + zeta * (dO - dk) * rp ** 2 / r ** 2
    fb1 = zeta * (-2.0 * (dO - dk) * rp ** 2 / r ** 3)
    fb2 = zeta * (6.0 * (dO - dk) * rp ** 2 / r ** 4)
    B_s, B_s1, B_s2 = d1_d2_ratio(a * fb, a * fb1, a * fb2, D, Dr, Drr)

    J_in = np.zeros((n, 4, 4), dtype=dtype)
    J_in[:, 0, 0] = J_in[:, 1, 1] = J_in[:, 2, 2] = J_in[:, 3, 3] = 1.0
    J_in[:, 0, 1] = -A_s
    J_in[:, 3, 1] = -B_s
    dJ_in = np.zeros((n, 4, 4, 4), dtype=dtype)
    dJ_in[:, 1, 0, 1] = -A_s1
    dJ_in[:, 1, 3, 1] = -B_s1
    ddJ_in = np.zeros((n, 4, 4, 4, 4), dtype=dtype)
    ddJ_in[:, 1, 1, 0, 1] = -A_s2
    ddJ_in[:, 1, 1, 3, 1] = -B_s2

    g_in, dg_in, ddg_in = transform_metric_jets(g_bt, dg_bt, ddg_bt, J_in, dJ_in, ddJ_in)
    ginv_in = np.linalg.inv(g_in)

    # Transform background scalar vartheta(r, chi) -> (v, r, theta, phi_in) (independent of t, phi!)
    sv = eval_series_pts(bg['scalar_bg']['coeffs'], z, chi, rp,
                         parity=bg['scalar_bg']['parity'], z_power=bg['scalar_bg']['z_power'])
    v_val = sv['f']
    v_d = np.zeros((n, 4), dtype=dtype)
    v_d[:, 1] = sv['dr']
    v_d[:, 2] = -sin_t * sv['dc']
    v_dd = np.zeros((n, 4, 4), dtype=dtype)
    v_dd[:, 1, 1] = sv['drr']
    v_dd[:, 1, 2] = v_dd[:, 2, 1] = -sin_t * sv['drc']
    v_dd[:, 2, 2] = sin_t ** 2 * sv['dcc'] - chi * sv['dc']

    return g_in, ginv_in, dg_in, ddg_in, v_val, v_d, v_dd


def test_background():
    import time
    t0 = time.time()
    print("=== Test 1: Schwarzschild sGB (a=0) ===")
    s0 = solve_scalar_bg(0.0, 'sGB', Nz=32, Nl=6)
    print(f"Scalar: Q={s0['Q_charge']:.12f} (exact 2), v(r+,0.5)={eval_series_pts(s0['coeffs'], np.array([1.0]), np.array([0.5]), 2.0, z_power=1)['f'][0]:.12f} (exact {11/6:.12f}), res_rel={s0['res_rel']:.2e}")
    b0 = solve_metric_bg(s0, Nz=32, Nl=6, fix_adm=True)
    print(f"Metric (ADM): pde_res={b0['pde_res']:.2e}, bc_res={b0['bc_res']:.2e}, offgrid_rel={b0['offgrid_rel']:.2e}, cond={b0['cond']:.2e}")
    print(f"  dM_ADM={b0['dM_ADM']:.2e}, c_inf={b0['c_inf']:.10f}, h11={b0['h11']:.10f}, h31={b0['h31']:.10f}, h31-h11={b0['h31']-b0['h11']:.2e}")
    print(f"  dkappa_rel={b0['dkappa_rel']:.10f} (spread {b0['dkappa_chi_spread']:.2e}), K1_eq={b0['K1_eq']:.8f}, K0_eq={b0['K0_eq']:.8f}")
    # Check Schw exact dkappa_rel at fixed M=1: rH=2(1-49/80*zeta), kappa = 1/(2*rH)*(1 + zeta*(-1/240)) = 1/4*(1 + (49/80 - 1/240)*zeta)
    print(f"  Expected Schw dkappa_rel = 49/80 - 1/240 = {49/80 - 1/240:.10f}")
    # Check ingoing smoothness at r = rp + 1e-4 AND r = 1000!
    r_test = np.array([2.0001, 2.5, 5.0, 100.0, 1000.0])
    th_test = np.full_like(r_test, 1.0)
    gin, _, _, _, _, _, _ = bg_bl_to_ingoing_jets(b0, r_test, th_test, zeta=1j * 1e-14)
    print("  ingoing g_rr^(1) at r=[2.0001,2.5,5,100,1000]:", [f"{x:.4e}" for x in gin[:, 1, 1].imag / 1e-14])
    print("  ingoing r*g_rr^(1) at r=[100,1000]:", [f"{x:.4e}" for x in r_test[3:] * gin[3:, 1, 1].imag / 1e-14])

    print("\n=== Test 2: dCS a=0.5 (covariant conservation + offgrid) ===")
    sd = solve_scalar_bg(0.5, 'dCS', Nz=36, Nl=12)
    print(f"Scalar: res_abs={sd['res_abs']:.2e}, res_rel={sd['res_rel']:.2e}")
    bd = solve_metric_bg(sd, Nz=36, Nl=12, fix_adm=True)
    print(f"Metric (ADM): pde_res={bd['pde_res']:.2e}, bc_res={bd['bc_res']:.2e}, offgrid_rel={bd['offgrid_rel']:.2e}, cond={bd['cond']:.2e}")
    print(f"  dM_ADM={bd['dM_ADM']:.2e}, dJ_ADM={bd['dJ_ADM']:.2e}, h31-h11={bd['h31']-bd['h11']:.2e}")
    print(f"  dkappa_rel={bd['dkappa_rel']:.8f} (spread {bd['dkappa_chi_spread']:.2e}), dOmega_rel={bd['dOmega_rel']:.8f} (spread {bd['dOmega_chi_spread']:.2e})")
    print(f"  v(r+,0.5)={bd['v_hor_half']:.8f}, K1_eq={bd['K1_eq']:.6f}, R_tidal_1={bd['R_tidal_1']:.6f}, ell_max={bd['ell_max']:.4f}")
    # Test covariant conservation of S_dCS and S_sGB on Kerr (a=0.5)!
    for th_name, bg_obj in [('dCS', bd), ('sGB', None)]:
        if bg_obj is None:
            ss = solve_scalar_bg(0.5, 'sGB', Nz=36, Nl=12)
            print(f"\n=== Test 3: sGB a=0.5 ===")
            print(f"Scalar: Q={ss['Q_charge']:.10f} (exact {4*np.sqrt(0.75)/(1+np.sqrt(0.75)):.10f}), res_rel={ss['res_rel']:.2e}")
            bg_obj = solve_metric_bg(ss, Nz=36, Nl=12, fix_adm=True)
            print(f"Metric (ADM): pde_res={bg_obj['pde_res']:.2e}, bc_res={bg_obj['bc_res']:.2e}, offgrid_rel={bg_obj['offgrid_rel']:.2e}, cond={bg_obj['cond']:.2e}")
            print(f"  dM_ADM={bg_obj['dM_ADM']:.2e}, dJ_ADM={bg_obj['dJ_ADM']:.2e}, h31-h11={bg_obj['h31']-bg_obj['h11']:.2e}")
            print(f"  dkappa_rel={bg_obj['dkappa_rel']:.8f} (spread {bg_obj['dkappa_chi_spread']:.2e}), dOmega_rel={bg_obj['dOmega_rel']:.8f} (spread {bg_obj['dOmega_chi_spread']:.2e})")
            print(f"  v(r+,0.5)={bg_obj['v_hor_half']:.8f}, K1_eq={bg_obj['K1_eq']:.6f}, R_tidal_1={bg_obj['R_tidal_1']:.6f}, ell_max={bg_obj['ell_max']:.4f}")
        rp = bg_obj['rp']
        r_test = np.array([rp + 1e-4, 3.0, 100.0, 1000.0])
        th_test = np.full_like(r_test, 0.9)
        gin, _, _, _, _, _, _ = bg_bl_to_ingoing_jets(bg_obj, r_test, th_test, zeta=1j * 1e-14)
        print(f"  {th_name} ingoing g_rr^(1) at [r+1e-4,3,100,1000]:", [f"{x:.4e}" for x in gin[:, 1, 1].imag / 1e-14])
        print(f"  {th_name} ingoing g_rt^(1) at [r+1e-4,3,100,1000]:", [f"{x:.4e}" for x in gin[:, 1, 3].imag / 1e-14])
    print(f"\nTotal time: {time.time() - t0:.2f}s")


if __name__ == '__main__':
    test_background()
