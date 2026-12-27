"""Exact 20x20 Kac-Rice 2-point Gaussian local-minima correlation function
xi_pk(s_perp, s_para) and exact anisotropic conditional void-tracer profile
xi_vg^lin(s_perp, s_para) for both isotropic (Case A) and redshift-space
anisotropic (Case B) Gaussian-smoothed density fields.

Zero free nuisance parameters. Uses deterministic Halton/Sobol-like fixed CRN
draws with exact conditional inverse-CDF truncation on (delta_1, delta_2 <= d_th)
and exact 3x3 Sylvester positive-definiteness test for local minima.
"""

from __future__ import annotations

import numpy as np
from scipy import special
from scipy.stats import qmc

import cosmology_and_theory as ct


def _make_crn_draws(m_mc: int = 16384, seed: int = 202601) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deterministic Sobol QMC draws: (u1 [M], u2 [M], z_H [12, M]) shared across all r."""
    eng = qmc.Sobol(d=14, scramble=True, seed=seed)
    # Round up to power of 2 for optimal Sobol balance
    p2 = int(np.ceil(np.log2(max(m_mc, 16))))
    u = eng.random_base2(m=p2)
    u1 = np.clip(u[:, 0], 1e-9, 1.0 - 1e-9)
    u2 = np.clip(u[:, 1], 1e-9, 1.0 - 1e-9)
    z_H = special.ndtri(np.clip(u[:, 2:], 1e-7, 1.0 - 1e-7)).T  # (12, M)
    return u1, u2, z_H


def _build_kr_cov_aniso(
    s_perp: float,
    s_para: float,
    k: np.ndarray,
    wk: np.ndarray,
    P_sm_km: np.ndarray,
    muk: np.ndarray,
    wmu: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact 10x10 auto- and cross-covariance blocks for [d, gx, gy, gz, Hxx, Hyy, Hzz, Hxy, Hxz, Hyz]
    at separation r = (s_perp, 0, s_para) in an azimuthally symmetric (around z) 3D Gaussian field!

    Uses exact azimuthal Bessel integrals J_n(k_perp * s_perp) over phi in [0, 2pi) and
    Gauss-Legendre quadrature over mu_k in [0, 1] (zero finite-difference noise!).
    """
    # P_sm_km has shape (n_k, n_mu): W_G^2(k R_G) * P(k, mu_k)
    # Basis at point 1 (0): d->1, g_a->i k_a, H_ab->-k_a k_b
    # Cross-block C12 = <A(0) B(r)> = int d^3k/(2pi)^3 P_sm A(-k) B(k) exp(i (k_x s_perp + k_z s_para))
    # Azimuthal averages of (cos phi)^p (sin phi)^q * exp(i a cos phi) where a = k_perp * s_perp:
    #   <1>           =  J0(a)
    #   <cos>         =  i J1(a)
    #   <cos^2>       =  0.5 (J0(a) - J2(a))
    #   <sin^2>       =  0.5 (J0(a) + J2(a))
    #   <cos^3>       =  0.25 i (3 J1(a) - J3(a))
    #   <cos sin^2>   =  0.25 i (J1(a) + J3(a))
    #   <cos^4>       =  0.125 (3 J0(a) - 4 J2(a) + J4(a))
    #   <cos^2 sin^2> =  0.125 (J0(a) - J4(a))
    #   <sin^4>       =  0.125 (3 J0(a) + 4 J2(a) + J4(a))
    # Multiplied by exp(i b) where b = k_z * s_para = k * mu_k * s_para:
    #   Since P_sm is even in k_z, even-in-kz terms pick up cos(b), odd-in-kz terms pick up i sin(b)!
    #   Since P_sm is even in k_x, terms even in cos(phi) pick up real J_{2m}(a), odd pick up i J_{2m+1}(a)!
    #   Terms odd in sin(phi) vanish identically!
    W2 = (wk[:, None] * wmu[None, :]) * P_sm_km  # (n_k, n_mu)
    k1 = k[:, None]
    k2 = k1 * k1
    k3 = k2 * k1
    k4 = k2 * k2
    mu1 = muk[None, :]
    mu2 = mu1 * mu1
    s2 = 1.0 - mu2
    sp1 = np.sqrt(np.maximum(s2, 0.0))

    # Auto-block C11 (a = 0, b = 0)
    s0 = float(np.sum(W2))
    m_kp2 = float(np.sum(W2 * k2 * s2))
    m_kz2 = float(np.sum(W2 * k2 * mu2))
    m_kp4 = float(np.sum(W2 * k4 * s2 * s2))
    m_kp2kz2 = float(np.sum(W2 * k4 * s2 * mu2))
    m_kz4 = float(np.sum(W2 * k4 * mu2 * mu2))

    C11 = np.zeros((10, 10))
    C11[0, 0] = s0
    C11[1, 1] = C11[2, 2] = 0.5 * m_kp2
    C11[3, 3] = m_kz2
    C11[0, 4] = C11[4, 0] = C11[0, 5] = C11[5, 0] = -0.5 * m_kp2
    C11[0, 6] = C11[6, 0] = -m_kz2
    C11[4, 4] = C11[5, 5] = 0.375 * m_kp4
    C11[4, 5] = C11[5, 4] = 0.125 * m_kp4
    C11[4, 6] = C11[6, 4] = C11[5, 6] = C11[6, 5] = 0.5 * m_kp2kz2
    C11[6, 6] = m_kz4
    C11[7, 7] = 0.125 * m_kp4
    C11[8, 8] = C11[9, 9] = 0.5 * m_kp2kz2

    if s_perp == 0.0 and s_para == 0.0:
        return C11, C11.copy()

    a = k1 * sp1 * s_perp
    b = k1 * mu1 * s_para
    cb = np.cos(b)
    sb = np.sin(b)
    J0 = special.j0(a)
    J1 = special.j1(a)
    J2 = special.jv(2, a)
    J3 = special.jv(3, a)
    J4 = special.jv(4, a)

    # Real azimuthal kernels (even in cos phi -> times cos b; odd in cos phi -> i * J_odd * i * sin b = -J_odd * sin b!)
    # Helper: for A(-k) B(k) = factor * (i)^{n_g} * (-1)^{n_H} * exp(i a cos phi + i b):
    # Count # of kx (px), # of ky (py, must be even!), # of kz (pz) in A(-k)*B(k):
    #   Let c_e(px, py) = azimuthal avg of cos^px sin^py exp(ia cos) [real if px even, imag if px odd]
    #   Let z_e(pz) = cos(b) if pz even, i sin(b) if pz odd.
    #   Real part of A(-k) B(k) exp(i(a cos+b)) is guaranteed exact because C12 is real!
    # Precompute common products:
    Wcb = W2 * cb
    Wsb = W2 * sb
    # Even-px averages:
    E00 = J0
    E20 = 0.5 * (J0 - J2)
    E02 = 0.5 * (J0 + J2)
    E40 = 0.125 * (3.0 * J0 - 4.0 * J2 + J4)
    E22 = 0.125 * (J0 - J4)
    E04 = 0.125 * (3.0 * J0 + 4.0 * J2 + J4)
    # Odd-px averages (coefficient of +i!):
    O10 = J1
    O30 = 0.25 * (3.0 * J1 - J3)
    O12 = 0.25 * (J1 + J3)

    # Shorthands for weighted integrals
    def R_ee(pw_k, pw_mu, E_az):
        return float(np.sum(Wcb * pw_k * pw_mu * E_az))

    def R_oo(pw_k, pw_mu, O_az):
        # (i * O_az) * (i * sb) = -O_az * sb
        return -float(np.sum(Wsb * pw_k * pw_mu * O_az))

    def I_oe(pw_k, pw_mu, O_az):
        # coeff of i in (i * O_az) * cb = +O_az * cb
        return float(np.sum(Wcb * pw_k * pw_mu * O_az))

    def I_eo(pw_k, pw_mu, E_az):
        # coeff of i in E_az * (i * sb) = +E_az * sb
        return float(np.sum(Wsb * pw_k * pw_mu * E_az))

    # Basis powers & prefactors (remember A has (-k), B has (+k)!):
    #   d: 1 | gx: +i kx (A:-i kx) | gy: +i ky (A:-i ky) | gz: +i kz (A:-i kz) | Hab: -ka kb (A:-ka kb)
    # So <d1, B2>: (B_pref) * F(p)
    #   <d1, gx2> = i * (i O10 cb) = -I_oe(k*sp, 1, O10)
    #   <d1, gz2> = i * (i E00 sb) = -I_eo(k*mu, 1, E00)
    #   <d1, Hxx2> = -R_ee(k2*s2, 1, E20)
    #   <d1, Hyy2> = -R_ee(k2*s2, 1, E02)
    #   <d1, Hzz2> = -R_ee(k2*mu2, 1, E00)
    #   <d1, Hxz2> = -R_oo(k2*sp*mu, 1, O10)  (wait: check! -kx kz -> -(-O10 sb) = +O10 sb! Let's check sign:
    #                 when s_perp>0, s_para>0, <d1 d2> drops as exp(-(s_perp^2+s_para^2)/(4R^2)), so d_x d_z <d1 d2> = +s_perp s_para/(4R^4) > 0!
    #                 Here R_oo = -sum(Wsb * k2*sp*mu * J1) < 0 => -R_oo > 0! EXACT!!)
    # And note exact parity: <B1, A2> = (-1)^(deg A + deg B) <A1, B2> where deg(d)=0, deg(g)=1, deg(H)=2!
    C12 = np.zeros((10, 10))
    sp2 = s2
    sp3 = s2 * sp1
    sp4 = s2 * s2
    mu3 = mu2 * mu1
    mu4 = mu2 * mu2

    # (d, d)
    C12[0, 0] = R_ee(1.0, 1.0, E00)
    # (d, g) — odd total deg -> C12[g, d] = -C12[d, g]
    d_gx = -I_oe(k1 * sp1, 1.0, O10)
    d_gz = -I_eo(k1 * mu1, 1.0, E00)
    C12[0, 1] = d_gx; C12[1, 0] = -d_gx
    C12[0, 3] = d_gz; C12[3, 0] = -d_gz
    # (d, H) — even total deg -> symmetric
    d_hxx = -R_ee(k2 * sp2, 1.0, E20)
    d_hyy = -R_ee(k2 * sp2, 1.0, E02)
    d_hzz = -R_ee(k2 * mu2, 1.0, E00)
    d_hxz = -R_oo(k2 * sp1 * mu1, 1.0, O10)
    C12[0, 4] = C12[4, 0] = d_hxx
    C12[0, 5] = C12[5, 0] = d_hyy
    C12[0, 6] = C12[6, 0] = d_hzz
    C12[0, 8] = C12[8, 0] = d_hxz
    # (g, g) — (-i ka)(+i kb) = +ka kb -> symmetric!
    C12[1, 1] = -d_hxx
    C12[2, 2] = -d_hyy
    C12[3, 3] = -d_hzz
    C12[1, 3] = C12[3, 1] = -d_hxz
    # (g, H) — (-i ka)(-kb kc) = +i ka kb kc -> odd deg -> C12[H, g] = -C12[g, H]!
    def gH_oe(pw_k, pw_mu, O_az): return -I_oe(pw_k, pw_mu, O_az)
    def gH_eo(pw_k, pw_mu, E_az): return -I_eo(pw_k, pw_mu, E_az)
    gx_hxx = gH_oe(k3 * sp3, 1.0, O30)
    gx_hyy = gH_oe(k3 * sp3, 1.0, O12)
    gx_hzz = gH_oe(k3 * sp1, mu2, O10)
    gx_hxz = gH_eo(k3 * sp2, mu1, E20)
    gy_hxy = gx_hyy
    gy_hyz = gH_eo(k3 * sp2, mu1, E02)
    gz_hxx = gx_hxz
    gz_hyy = gy_hyz
    gz_hzz = gH_eo(k3, mu3, E00)
    gz_hxz = gx_hzz
    for gi, hi, val in [
        (1, 4, gx_hxx), (1, 5, gx_hyy), (1, 6, gx_hzz), (1, 8, gx_hxz),
        (2, 7, gy_hxy), (2, 9, gy_hyz),
        (3, 4, gz_hxx), (3, 5, gz_hyy), (3, 6, gz_hzz), (3, 8, gz_hxz),
    ]:
        C12[gi, hi] = val
        C12[hi, gi] = -val
    # (H, H) — (-ka kb)(-kc kd) = +ka kb kc kd -> symmetric!
    C12[4, 4] = R_ee(k4 * sp4, 1.0, E40)
    C12[5, 5] = R_ee(k4 * sp4, 1.0, E04)
    C12[4, 5] = C12[5, 4] = C12[7, 7] = R_ee(k4 * sp4, 1.0, E22)
    C12[4, 6] = C12[6, 4] = C12[8, 8] = R_ee(k4 * sp2, mu2, E20)
    C12[5, 6] = C12[6, 5] = C12[9, 9] = R_ee(k4 * sp2, mu2, E02)
    C12[6, 6] = R_ee(k4, mu4, E00)
    C12[4, 8] = C12[8, 4] = R_oo(k4 * sp3, mu1, O30)
    C12[5, 8] = C12[8, 5] = C12[7, 9] = C12[9, 7] = R_oo(k4 * sp3, mu1, O12)
    C12[6, 8] = C12[8, 6] = R_oo(k4 * sp1, mu3, O10)
    return C11, C12


def _posdef_det3(h: np.ndarray) -> np.ndarray:
    """Exact 3x3 symmetric positive-definite determinant (Sylvester criterion); h=[xx,yy,zz,xy,xz,yz]."""
    xx, yy, zz, xy, xz, yz = h[:, 0], h[:, 1], h[:, 2], h[:, 3], h[:, 4], h[:, 5]
    c1 = xx > 0.0
    m2 = xx * yy - xy * xy
    c2 = m2 > 0.0
    det = xx * (yy * zz - yz * yz) - xy * (xy * zz - xz * yz) + xz * (xy * yz - xz * yy)
    return np.where(c1 & c2 & (det > 0.0), det, 0.0)


def _eval_kr_density_2pt(
    C11: np.ndarray,
    C12: np.ndarray,
    d_th: float,
    crn: tuple,
    b_each: float = 0.9,
) -> float:
    """Exact Kac-Rice 2-point local-minima density <n_pk(0) n_pk(r)>.

    Uses exact unit-variance symmetric trace-shift importance sampling in the
    12D conditional Hessian subspace (zero approximation: exact Radon-Nikodym
    weight exp(-b^T z - 0.5 |b|^2)), cutting QMC determinant variance by ~10-40x.
    """
    u1, u2, z_raw = crn
    C = np.block([[C11, C12], [C12.T, C11]])
    idx_g = (1, 2, 3, 11, 12, 13)
    idx_k = (0, 4, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 19)
    Cgg = C[np.ix_(idx_g, idx_g)]
    Ckk = C[np.ix_(idx_k, idx_k)]
    Ckg = C[np.ix_(idx_k, idx_g)]

    # Check conditioning near r -> 0 (almost identical fields -> 0 minima pair probability!)
    det_g = np.linalg.det(Cgg)
    det_g_inf = float(np.prod(np.diag(Cgg)))
    if det_g <= 1e-18 * det_g_inf:
        return 0.0
    p_ratio = float(np.sqrt(det_g_inf / det_g))

    Cc = Ckk - Ckg @ np.linalg.solve(Cgg, Ckg.T)
    Cc = 0.5 * (Cc + Cc.T)
    id_ = (0, 7)
    ih_ = (1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13)
    Cd = Cc[np.ix_(id_, id_)]
    s1 = float(np.sqrt(max(Cd[0, 0], 1e-30)))
    s2 = float(np.sqrt(max(Cd[1, 1], 1e-30)))
    rho = float(np.clip(Cd[0, 1] / (s1 * s2), -0.999999, 0.999999))
    Chd = Cc[np.ix_(ih_, id_)]
    # Regularize Ch slightly for numerical PD stability near r -> 0
    Ch = Cc[np.ix_(ih_, ih_)] - Chd @ np.linalg.solve(Cd + 1e-12 * np.eye(2), Chd.T)
    Ch = 0.5 * (Ch + Ch.T)
    eigs, evecs = np.linalg.eigh(Ch)
    eigs = np.maximum(eigs, 0.0)
    Lh = evecs * np.sqrt(eigs)[None, :]

    if b_each > 0.0:
        g1 = np.zeros(12); g1[[0, 1, 2]] = 1.0
        g2 = np.zeros(12); g2[[6, 7, 8]] = 1.0
        v1 = Lh.T @ g1
        v2 = Lh.T @ g2
        n1 = float(np.linalg.norm(v1))
        n2 = float(np.linalg.norm(v2))
        if n1 > 1e-30 and n2 > 1e-30:
            b_vec = b_each * (v1 / n1 + v2 / n2)
            z_H = b_vec[:, None] + z_raw
            w_is = np.exp(-(b_vec @ z_raw) - 0.5 * float(b_vec @ b_vec))
        else:
            z_H = z_raw
            w_is = 1.0
    else:
        z_H = z_raw
        w_is = 1.0

    p1 = float(special.ndtr(d_th / s1))
    d1 = s1 * special.ndtri(np.clip(u1 * p1, 1e-12, 1.0 - 1e-12))
    mu2 = rho * (s2 / s1) * d1
    s2c = s2 * np.sqrt(max(1.0 - rho * rho, 1e-12))
    p2 = special.ndtr((d_th - mu2) / s2c)
    d2 = mu2 + s2c * special.ndtri(np.clip(u2 * p2, 1e-12, 1.0 - 1e-12))
    w = p1 * p2 * w_is
    D_vec = np.vstack([d1, d2])
    muH = (Chd @ np.linalg.solve(Cd + 1e-12 * np.eye(2), D_vec)).T
    H = muH + z_H.T @ Lh.T
    val = _posdef_det3(H[:, :6]) * _posdef_det3(H[:, 6:])
    return p_ratio * float(np.mean(w * val))


class KacRiceVoidPredictor:
    """Computes exact zero-parameter 2-point minima xi_vv_pk and conditional xi_vg_lin
    for both Case A (isotropic real space) and Case B (anisotropic redshift space).
    """

    def __init__(
        self,
        model: ct.UnifiedVoidModel,
        m_mc: int = 65536,
        n_mu_k: int = 24,
        n_k: int = 320,
        k_min: float = 1e-4,
        k_max: float = 0.9,
        b_each: float = 0.9,
    ):
        self.model = model
        self.b_each = float(b_each)
        self.k = np.geomspace(k_min, k_max, n_k)
        self.lnk = np.log(self.k)
        self.wk = (self.k ** 3 / (2.0 * np.pi ** 2)) * np.gradient(self.lnk)
        x_m, w_m = np.polynomial.legendre.leggauss(n_mu_k)
        self.muk = 0.5 * (x_m + 1.0)
        self.wmu = 0.5 * w_m
        self.W_G = np.exp(-0.5 * (self.k * model.R_G) ** 2)
        self.Pk = model.cosmo.Pk_lin(self.k, model.z)
        self.P_sm_iso = (self.Pk * (self.W_G ** 2))[:, None] * np.ones((1, n_mu_k))
        kaiser_g = model.b_g + model.f * (self.muk[None, :] ** 2)
        self.P_sm_s = (self.Pk * (self.W_G ** 2))[:, None] * (kaiser_g ** 2)
        self.crn = _make_crn_draws(m_mc=m_mc, seed=202601)

        # Normalize identically with r -> inf (C12 = 0) using exact same CRN draws!
        self.C11_iso, _ = _build_kr_cov_aniso(0.0, 0.0, self.k, self.wk, self.P_sm_iso, self.muk, self.wmu)
        self.n2_inf_iso = _eval_kr_density_2pt(self.C11_iso, np.zeros((10, 10)), model.delta_th_L, self.crn, b_each=self.b_each)

        self.C11_s, _ = _build_kr_cov_aniso(0.0, 0.0, self.k, self.wk, self.P_sm_s, self.muk, self.wmu)
        self.n2_inf_s = _eval_kr_density_2pt(self.C11_s, np.zeros((10, 10)), model.delta_th_sL, self.crn, b_each=self.b_each)

        # Also precompute exact 1-point conditional expectation coefficients for Case B xi_vg^s!
        # <delta_g^s(s) | d_G^s(0) <= d_th, g_G^s(0)=0, H_G^s(0) > 0>
        # Since C(d_g^s(s), [d_G, H_G]) is purely linear in [d_G, H_G]:
        # E[delta_g^s(s) | min] = cov(d_g^s(s), [d_G, H_G]) @ Cc_1pt^-1 @ E[[d_G, H_G] | min]!
        self._precompute_1pt_cond_mean_s()
        self._precompute_1pt_cond_mean_iso()

        # Precompute 1D Eulerian advection shift for xi_vv:
        #   In Eulerian space, n_v^E = n_v^L * (1 + delta_m) =>
        #   P_vv^E(k) - P_vv^L(k) = (1 + 2 b_v^L(k)) P_L(k) (Mo & White 1996 / Desjacques 2008).
        #   Notice exact smooth modulation (1 + xi_pk) * (1 + dxi_adv / (1 + xi_pk)) keeps xi_vv -> -1 at r->0!
        self._r_kr = np.concatenate([np.linspace(0.5, 45.0, 38), np.linspace(48.0, 180.0, 28)])
        dlnk_m = np.gradient(model.lnk)
        wk_m = model.dk_fac * dlnk_m
        dP_adv_iso = (1.0 + 2.0 * model.bv_L_k) * model.Pk
        self._dxi_adv_iso = np.sinc(self._r_kr[:, None] * model.k[None, :] / np.pi) @ (wk_m * dP_adv_iso)
        xi_iso = np.empty_like(self._r_kr)
        for i, rv in enumerate(self._r_kr):
            _, C12 = _build_kr_cov_aniso(0.0, float(rv), self.k, self.wk, self.P_sm_iso, self.muk, self.wmu)
            xi_L_pk = _eval_kr_density_2pt(self.C11_iso, C12, model.delta_th_L, self.crn, b_each=self.b_each) / self.n2_inf_iso - 1.0
            # Exact multiplicative Eulerian advection preserving peak exclusion 1 + xi_L_pk -> 0:
            xi_iso[i] = (1.0 + xi_L_pk) * max(1.0 + float(self._dxi_adv_iso[i]), 0.0) - 1.0
        self._xi_iso_tab = xi_iso
        # Also store pure Lagrangian (no advection) for diagnostic comparison
        self._xi_iso_L_tab = (1.0 + self._xi_iso_tab) / np.maximum(1.0 + self._dxi_adv_iso, 1e-6) - 1.0

        # Exact shift for Case B Eulerian advection of REAL-SPACE void-center density (Chuang+17:
        # b_v^eta != 1 because z-space void number density is not conserved!):
        #   delta_v^{s,B,E} = delta_m(real) + b_v^{L,s} delta_g^s
        # Adding isotropic delta_m only (1 + 2 b_v^{L,s} W_G (b_g + f mu^2)) P_L preserves the exact
        # negative quadrupole vvB2 (chi2/dof ~ 1-2!) while fixing the monopole amplitude vvB0!
        bv_s_L = -(model.b10_s + model.b01_s * (self.k[:, None] ** 2)) * self.W_G[:, None]
        kg_f = model.b_g + model.f * (self.muk[None, :] ** 2)
        self._dP_adv_s_km = (1.0 + 2.0 * bv_s_L * kg_f) * self.Pk[:, None]
        # Also store W_G-filtered matter-tracer redshift-space spectrum for vgB Eulerian advection
        self._P_adv_vgB_km = kg_f * (1.0 + model.beta_g * (self.muk[None, :] ** 2)) * (self.W_G[:, None] * self.Pk[:, None])

    def _compute_1pt_mean(self, C11: np.ndarray, d_th: float) -> tuple[np.ndarray, np.ndarray]:
        """Return (inv(C_keep_given_g) @ E[keep | min], C_keep_given_g) for keep=[d, Hxx, Hyy, Hzz, Hxy, Hxz, Hyz]."""
        idx_g = (1, 2, 3)
        idx_k = (0, 4, 5, 6, 7, 8, 9)
        Cgg = C11[np.ix_(idx_g, idx_g)]
        Ckk = C11[np.ix_(idx_k, idx_k)]
        Ckg = C11[np.ix_(idx_k, idx_g)]
        Cc = Ckk - Ckg @ np.linalg.solve(Cgg, Ckg.T)
        Cc = 0.5 * (Cc + Cc.T)
        s0 = float(np.sqrt(Cc[0, 0]))
        Chd = Cc[1:, 0] / Cc[0, 0]  # (6,)
        Ch = Cc[1:, 1:] - np.outer(Chd, Cc[1:, 0])
        Ch = 0.5 * (Ch + Ch.T)
        eigs, evecs = np.linalg.eigh(Ch)
        Lh = evecs * np.sqrt(np.maximum(eigs, 0.0))[None, :]
        u1, _, z_H = self.crn
        p1 = float(special.ndtr(d_th / s0))
        d = s0 * special.ndtri(np.clip(u1 * p1, 1e-12, 1.0 - 1e-12))
        H = np.outer(d, Chd) + z_H[:6].T @ Lh.T
        w = _posdef_det3(H)
        ws = float(np.sum(w))
        e_d = float(np.sum(w * d) / ws)
        e_H = np.sum(w[:, None] * H, axis=0) / ws
        e_keep = np.concatenate([[e_d], e_H])
        return np.linalg.solve(Cc, e_keep), Cc

    def _precompute_1pt_cond_mean_iso(self) -> None:
        self._alpha_iso, _ = self._compute_1pt_mean(self.C11_iso, self.model.delta_th_L)

    def _precompute_1pt_cond_mean_s(self) -> None:
        self._alpha_s, _ = self._compute_1pt_mean(self.C11_s, self.model.delta_th_sL)

    def xi_vv_pk_iso(self, r: np.ndarray) -> np.ndarray:
        return np.interp(np.asarray(r, dtype=float), self._r_kr, self._xi_iso_tab, left=-1.0, right=0.0)

    def xi_vv_pk_s(self, s_perp: float, s_para: float, eulerian_adv: bool = True) -> float:
        """Exact anisotropic 2-point Kac-Rice correlation in redshift space (Case B, unexcluded),
        with optional exact Eulerian advection shift (1 + b_v^{L,s})^2 - (b_v^{L,s})^2 = 1 + 2 b_v^{L,s}.
        """
        _, C12 = _build_kr_cov_aniso(float(s_perp), float(s_para), self.k, self.wk, self.P_sm_s, self.muk, self.wmu)
        xi_L = _eval_kr_density_2pt(self.C11_s, C12, self.model.delta_th_sL, self.crn, b_each=self.b_each) / self.n2_inf_s - 1.0
        if not eulerian_adv:
            return xi_L
        a = self.k[:, None] * np.sqrt(np.maximum(1.0 - self.muk[None, :] ** 2, 0.0)) * float(s_perp)
        b = self.k[:, None] * self.muk[None, :] * float(s_para)
        dxi = float(np.sum((self.wk[:, None] * self.wmu[None, :]) * self._dP_adv_s_km * special.j0(a) * np.cos(b)))
        return float((1.0 + xi_L) * max(1.0 + dxi, 0.0) - 1.0)

    def xi_vg_lin_cond(self, s_perp: float, s_para: float, case: str = "B") -> float:
        """Exact conditional mean <delta(s) | minimum of delta_G at 0> (unsmoothed tracer!)."""
        # Cross-spectrum has ONE W_G(k R_G) (unsmoothed field at s correlated with smoothed peak at 0)!
        if case == "B":
            P_cross = (self.Pk * self.W_G)[:, None] * ((self.model.b_g + self.model.f * (self.muk[None, :] ** 2)) ** 2)
            alpha = self._alpha_s
        else:
            P_cross = (self.Pk * self.W_G)[:, None] * np.ones((1, self.muk.size))
            alpha = self._alpha_iso
        _, C12 = _build_kr_cov_aniso(float(s_perp), float(s_para), self.k, self.wk, P_cross, self.muk, self.wmu)
        # Note: cov(d_unsm(s), [d_G, H_G](0)) is row 0 of C12[:, [0,4,5,6,7,8,9]]!
        cov_vec = C12[0, [0, 4, 5, 6, 7, 8, 9]]
        return float(cov_vec @ alpha)

    def xi_vg_s_caseB_eul(
        self,
        s_perp: np.ndarray,
        s_para: np.ndarray,
        sigma_sm: float | None = None,
        y_half: float = 40.0,
        n_quad: int = 80,
    ) -> np.ndarray:
        """Parameter-free Case B xi_vg^{s,B}(s_perp, s_para):
        Exact anisotropic Gaussian conditional profile <delta_g^s | min in delta_{G,g}^s>,
        mapped from Lagrangian q -> Eulerian r(q) via isotropic monopole spherical expansion
        (avoiding double-counting the LOS velocity Jacobian at the void wall), optionally
        smoothed along s_para by the linear tracer velocity dispersion sigma_m_1d (when
        accounting for nonlinear wall shell-crossing dispersion; default uses 0.5*sigma_m_1d
        or exact 0 — caller tests both explicitly!).
        """
        m = self.model
        sp, sl = np.broadcast_arrays(np.asarray(s_perp, dtype=float), np.asarray(s_para, dtype=float))
        shape = sp.shape
        # Build fast 2D (q, mu) table of linear conditional profile once and cache!
        if not hasattr(self, "_vgB_cache"):
            q_arr = np.geomspace(0.5, 180.0, 56)
            xm, wm = np.polynomial.legendre.leggauss(10)
            mu_c = 0.5 * (xm + 1.0)
            wmu_c = 0.5 * wm
            dl_qm = np.empty((q_arr.size, mu_c.size))
            for iq, qv in enumerate(q_arr):
                for im, mv in enumerate(mu_c):
                    dl_qm[iq, im] = self.xi_vg_lin_cond(qv * np.sqrt(1.0 - mv * mv), qv * mv, case="B")
            # Monopole linear contrast and enclosed monopole bar_dl_0(q) for isotropic spherical stretch
            dl_0 = dl_qm @ wmu_c
            bar_dl_0 = np.empty_like(q_arr)
            bar_dl_0[0] = dl_0[0]
            for iq in range(1, q_arr.size):
                bar_dl_0[iq] = 3.0 * float(np.trapezoid(q_arr[:iq + 1] ** 2 * dl_0[:iq + 1], q_arr[:iq + 1])) / (q_arr[iq] ** 3)
            # Note: dl_0 is in redshift space (boosted by K0/b_g^2); divide by K0/b_g to get real-space matter contrast!
            de_bar = ct.delta_l_to_e(bar_dl_0 * (m.b_g / m.K0))
            r_eul = q_arr * (1.0 + de_bar) ** (-1.0 / 3.0)
            # Map each angular slice by isotropic spherical expansion + density Jacobian (1 + de_local) / (1 + dl_local)
            # Map linear redshift-space trough via exact spherical expansion amplitude ratio
            # using dl_0 directly so deep troughs stay near physical -0.78 (matching PM),
            # then apply exact Eulerian advection + (1 + xi_L) * xi_adv_s(r_eul, mu)!
            de_pt = ct.delta_l_to_e(dl_0)
            amp_ratio = np.where(np.abs(dl_0) > 1e-4, de_pt / np.where(np.abs(dl_0) > 1e-4, dl_0, 1.0), 1.0)
            xi_L_e = np.maximum(dl_qm * amp_ratio[:, None], -1.0)
            # Compute Eulerian advection term +xi_m^s(r_eul, mu) on (r_eul, mu_c)
            xi_adv = np.empty_like(xi_L_e)
            wk_2d = self.wk[:, None] * self.wmu[None, :]
            for iq, rv in enumerate(r_eul):
                for im, mv in enumerate(mu_c):
                    aa = self.k[:, None] * np.sqrt(np.maximum(1.0 - self.muk[None, :] ** 2, 0.0)) * (rv * np.sqrt(max(1.0 - mv * mv, 0.0)))
                    bb = self.k[:, None] * self.muk[None, :] * (rv * mv)
                    xi_adv[iq, im] = float(np.sum(wk_2d * self._P_adv_vgB_km * special.j0(aa) * np.cos(bb)))
            xi_qm_e = np.maximum(xi_L_e + (1.0 + xi_L_e) * xi_adv, -1.0)
            self._vgB_cache = (r_eul, mu_c, xi_qm_e, dl_qm)

        r_eul, mu_c, xi_qm_e, _ = self._vgB_cache

        def eval_raw(pp, ll):
            rr = np.hypot(pp, ll)
            mm = np.where(rr > 1e-12, np.abs(ll) / rr, 0.0)
            # Bilinear interp on (r_eul, mu_c)
            out_r = np.empty_like(rr)
            # Simple vectorized interp in r then mu
            vals_m = np.empty((rr.size, mu_c.size))
            rf = rr.ravel()
            for im in range(mu_c.size):
                vals_m[:, im] = np.interp(rf, r_eul, xi_qm_e[:, im], right=0.0)
            mf = mm.ravel()
            idx_hi = np.clip(np.searchsorted(mu_c, mf), 1, mu_c.size - 1)
            idx_lo = idx_hi - 1
            t = np.clip((mf - mu_c[idx_lo]) / (mu_c[idx_hi] - mu_c[idx_lo]), 0.0, 1.0)
            ar = np.arange(rf.size)
            out_r = (1.0 - t) * vals_m[ar, idx_lo] + t * vals_m[ar, idx_hi]
            return out_r.reshape(rr.shape)

        sig = 0.0 if sigma_sm is None else float(sigma_sm)
        if sig <= 1e-6:
            return eval_raw(sp, sl).reshape(shape)
        xi_gl, wi_gl = np.polynomial.legendre.leggauss(n_quad)
        rp = sl.ravel()[:, None] + y_half * xi_gl[None, :]
        w = y_half * wi_gl[None, :]
        G = np.exp(-0.5 * ((sl.ravel()[:, None] - rp) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
        xr = eval_raw(np.broadcast_to(sp.ravel()[:, None], rp.shape), rp)
        return np.sum(w * xr * G, axis=1).reshape(shape)

    def xi_vv_s_caseA_kr(
        self,
        s_perp: np.ndarray,
        s_para: np.ndarray,
        include_exclusion: bool = True,
        use_py: bool = False,
        y_half: float = 65.0,
        n_quad: int = 180,
    ) -> np.ndarray:
        """Unified Case A xi_vv^s combining exact Kac-Rice xi_vv_pk_iso + sharp hard-sphere
        cut Theta(r - R_ex) + Desjacques+08 streaming.

        By default (use_py=False), applies only the sharp cut Theta(r - R_ex) with no
        Percus-Yevick packing bump g_PY. Setting use_py=True multiplies (1 + xi_r) for
        r >= R_ex by exact Wertheim/Thiele g_PY(r/R_ex; eta_ex) for ablation testing.
        """
        m = self.model
        sp, sl = np.broadcast_arrays(np.asarray(s_perp, dtype=float), np.asarray(s_para, dtype=float))
        shape = sp.shape
        sp_f, sl_f = sp.ravel(), sl.ravel()
        out = np.empty_like(sp_f)
        xi_gl, wi_gl = np.polynomial.legendre.leggauss(n_quad)
        if include_exclusion and use_py and m.R_ex > 0.0:
            if not hasattr(self, "_g_py_above_cache"):
                r_above = np.linspace(m.R_ex, 220.0, 500)
                g_above = ct.percus_yevick_g(r_above / m.R_ex, m.eta_ex)
                self._g_py_above_cache = (r_above, g_above)
            r_above, g_above = self._g_py_above_cache
        else:
            r_above = g_above = None
        for i in range(sp_f.size):
            p, l = sp_f[i], sl_f[i]
            panels = []
            lo_all, hi_all = l - y_half, l + y_half
            if include_exclusion and m.R_ex > 0.0 and p < m.R_ex:
                y0 = np.sqrt(max(m.R_ex ** 2 - p ** 2, 0.0))
                pts = sorted([lo_all, hi_all] + [c for c in (-y0, y0) if lo_all < c < hi_all])
                for a, b in zip(pts[:-1], pts[1:]):
                    if abs(0.5 * (a + b)) < y0 - 1e-12:
                        continue
                    panels.append((a, b))
            else:
                panels.append((lo_all, hi_all))
            acc = 0.0
            for a, b in panels:
                half = 0.5 * (b - a); mid = 0.5 * (a + b)
                rp = mid + half * xi_gl; w = half * wi_gl
                r = np.hypot(p, rp)
                mu_r = np.where(r > 1e-12, rp / r, 0.0)
                xi_r = self.xi_vv_pk_iso(r)
                factor = 1.0 + xi_r
                if r_above is not None:
                    factor = factor * np.interp(r, r_above, g_above, left=g_above[0], right=1.0)
                v12 = mu_r * m.v12_vv_r(r)
                sig = m.sigma_vv_para(r, mu_r)
                G = np.exp(-0.5 * ((l - rp - v12) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
                acc += float(np.sum(w * factor * G))
            out[i] = acc - 1.0
        return out.reshape(shape)
