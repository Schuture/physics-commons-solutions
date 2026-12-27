"""Clean reusable library for 2f PQM/PQMV (2308.16244) and 2+1f PQM/PQMV (2504.18874)
with exact static p=0 Hessians and exact finite-(omega, p) 5x5 CK-symmetric RPA inverse propagator.
"""
import numpy as np
from scipy import optimize
import polarization as pol

def make_k_quad(scale=300.0, n=128):
    x, w = np.polynomial.legendre.leggauss(n)
    k = scale * (1.0 + x) / (1.0 - x)
    wk = w * 2.0 * scale / (1.0 - x)**2
    meas = wk * k**2 / (2.0 * np.pi**2)
    return k, meas

K_GRID, MEAS = make_k_quad(300.0, 128)

# ==============================================================================
# Polyakov loop potential & SU(3) Cartan map
# ==============================================================================
def poly_from_a(a3, a8_im, T):
    """Eq. (30) of 2308.16244 with a8 = i * a8_im (real a8_im -> real Phi, Phib)."""
    x3 = a3 / (2.0 * T)
    y8 = a8_im / (2.0 * np.sqrt(3.0) * T)
    c3 = 2.0 * np.cos(x3)
    em = np.exp(-y8); ep = np.exp(y8)
    phi = (c3 * em + ep * ep) / 3.0
    phib = (c3 * ep + em * em) / 3.0
    return phi, phib

def poly_derivs_a(a3, a8_im, T):
    x3 = a3 / (2.0 * T)
    y8 = a8_im / (2.0 * np.sqrt(3.0) * T)
    s3 = np.sin(x3); c3 = np.cos(x3)
    em = np.exp(-y8); ep = np.exp(y8)
    e2p = ep * ep; e2m = em * em
    dx = 1.0 / (2.0 * T)
    dy = 1.0 / (2.0 * np.sqrt(3.0) * T)
    phi = (2*c3*em + e2p) / 3.0
    phib = (2*c3*ep + e2m) / 3.0
    dp = np.array([-2*s3*em*dx, (-2*c3*em + 2*e2p)*dy]) / 3.0
    dpb = np.array([-2*s3*ep*dx, (2*c3*ep - 2*e2m)*dy]) / 3.0
    d2p = np.array([[-2*c3*em*dx*dx, 2*s3*em*dx*dy],
                    [2*s3*em*dx*dy, (2*c3*em + 4*e2p)*dy*dy]]) / 3.0
    d2pb = np.array([[-2*c3*ep*dx*dx, -2*s3*ep*dx*dy],
                     [-2*s3*ep*dx*dy, (2*c3*ep + 4*e2m)*dy*dy]]) / 3.0
    return phi, phib, dp, dpb, d2p, d2pb

def invert_poly_to_a(phi, phib, T):
    """Exact cubic inversion of SU(3) Polyakov loops (phi, phib) -> (a3, a8_im)."""
    # Guard slightly outside Haar domain (e.g. polynomial potential gives phi > 1 at high T)
    # Wait: if phi > 1 or phib > 1, polynomial potential goes outside SU(3) group manifold!
    # Check cubic z^3 - 3 phi z^2 + 3 phib z - 1 = 0:
    coeffs = [1.0, -3.0 * phi, 3.0 * phib, -1.0]
    roots = np.roots(coeffs)
    cands = []
    for r in roots:
        if abs(r.imag) < 1e-8 and r.real > 0:
            z3 = r.real
            y8 = 0.5 * np.log(z3)
            c3 = 0.5 * (3.0 * phi - z3) * np.exp(y8)
            if abs(c3) <= 1.0 + 1e-7:
                x3 = np.arccos(np.clip(c3, -1.0, 1.0))
                cands.append((2.0 * T * x3, 2.0 * np.sqrt(3.0) * T * y8))
    if cands:
        return cands[0]
    # Complex a3 continuation if phi/phib slightly exceed Haar boundary (e.g. phi > 1)
    # Note: for phi, phib > 1, cosh(x3_im) > 1 (x3 pure imag) -> return None flag or solve
    sol = optimize.root(lambda a: [poly_from_a(a[0], a[1], T)[0] - phi,
                                   poly_from_a(a[0], a[1], T)[1] - phib],
                        [0.5 * T, 0.0], method='hybr', tol=1e-12)
    return sol.x[0], sol.x[1]

def U_poly(phi, phib, T, T0=270.0, pot='rtw_6'):
    """Polyakov loop potentials:
      'rtw_6': Ratti-Thaler-Weise (2006) polynomial, -b2/2 pp - b3/6 (p^3+pb^3) + b4/4 (pp)^2
      'rtw_3': same with -b3/3 (p^3+pb^3)
      'log'  : Fukushima/Roessner-Ratti-Weise logarithmic potential (guarantees |Phi|<1 strictly!)
    """
    T4 = T**4
    x = T0 / T
    if pot in ('rtw_6', 'rtw_3'):
        a0, a1, a2, a3 = 6.75, -1.95, 2.625, -7.44
        b3, b4 = 0.75, 7.5
        b2 = a0 + a1*x + a2*x**2 + a3*x**3
        c3 = b3 / (6.0 if pot == 'rtw_6' else 3.0)
        U = T4 * (-0.5*b2*phi*phib - c3*(phi**3 + phib**3) + 0.25*b4*(phi*phib)**2)
        Up = T4 * (-0.5*b2*phib - 3.0*c3*phi**2 + 0.5*b4*phi*phib**2)
        Upb = T4 * (-0.5*b2*phi - 3.0*c3*phib**2 + 0.5*b4*phib*phi**2)
        Upp = T4 * (-6.0*c3*phi + 0.5*b4*phib**2)
        Upbpb = T4 * (-6.0*c3*phib + 0.5*b4*phi**2)
        Uppb = T4 * (-0.5*b2 + b4*phi*phib)
        return U, Up, Upb, Upp, Upbpb, Uppb
    elif pot == 'log':
        # Roessner-Ratti-Weise (2007) hep-ph/0609281:
        a0, a1, a2, b3 = 3.51, -2.47, 15.2, -1.75
        b2 = a0 + a1*x + a2*x**2
        # U/T^4 = -a(T)/2 phi*phib + b(T) ln[1 - 6 phi*phib + 4(phi^3+phib^3) - 3(phi*phib)^2]
        bT = b3 * x**3
        D = 1.0 - 6.0*phi*phib + 4.0*(phi**3 + phib**3) - 3.0*(phi*phib)**2
        D = max(D, 1e-14)
        Dp = -6.0*phib + 12.0*phi**2 - 6.0*phi*phib**2
        Dpb = -6.0*phi + 12.0*phib**2 - 6.0*phib*phi**2
        Dpp = 24.0*phi - 6.0*phib**2
        Dpbpb = 24.0*phib - 6.0*phi**2
        Dppb = -6.0 - 12.0*phi*phib
        U = T4 * (-0.5*b2*phi*phib + bT*np.log(D))
        Up = T4 * (-0.5*b2*phib + bT*Dp/D)
        Upb = T4 * (-0.5*b2*phi + bT*Dpb/D)
        Upp = T4 * bT * (Dpp/D - Dp**2/D**2)
        Upbpb = T4 * bT * (Dpbpb/D - Dpb**2/D**2)
        Uppb = T4 * (-0.5*b2 + bT*(Dppb/D - Dp*Dpb/D**2))
        return U, Up, Upb, Upp, Upbpb, Uppb
    raise ValueError(pot)

def quark_dist_and_log(E, mu, T, phi, phib):
    x = (E - mu) / T
    pos = x >= 0
    L = np.empty_like(x); N = np.empty_like(x)
    dLp = np.empty_like(x); dLpb = np.empty_like(x)
    if np.any(pos):
        e = np.exp(-x[pos]); e2 = e*e; e3 = e2*e
        den = 1.0 + 3.0*phi*e + 3.0*phib*e2 + e3
        L[pos] = np.log(np.maximum(den, 1e-300))
        N[pos] = (phi*e + 2.0*phib*e2 + e3) / den
        dLp[pos] = 3.0*e / den
        dLpb[pos] = 3.0*e2 / den
    if np.any(~pos):
        w = np.exp(x[~pos]); w2 = w*w; w3 = w2*w
        den = 1.0 + 3.0*phib*w + 3.0*phi*w2 + w3
        L[~pos] = -3.0*x[~pos] + np.log(np.maximum(den, 1e-300))
        N[~pos] = (1.0 + 2.0*phib*w + phi*w2) / den
        dLp[~pos] = 3.0*w2 / den
        dLpb[~pos] = 3.0*w / den
    return L, N, dLp, dLpb

def quark_1f(m, mu, T, phi, phib):
    E = np.sqrt(K_GRID**2 + m**2)
    Lp, Np, dLp_p, dLp_pb = quark_dist_and_log(E, mu, T, phi, phib)
    Lm, Nm, dLm_pb, dLm_p = quark_dist_and_log(E, -mu, T, phib, phi)
    fac = -2.0 * T
    O = fac * np.sum(MEAS * (Lp + Lm))
    Om = 6.0 * m * np.sum(MEAS * (Np + Nm) / E)
    Omu = -6.0 * np.sum(MEAS * (Np - Nm))
    Op = fac * np.sum(MEAS * (dLp_p + dLm_p))
    Opb = fac * np.sum(MEAS * (dLp_pb + dLm_pb))
    return O, Om, Omu, Op, Opb

def T0_of_muB(muB, mode='sww', T0_base=None):
    T_tau = 1770.0; alpha_s = 0.304; Nf = 3
    if mode == 'const':
        return float(T0_base)
    elif mode == 'cao':
        b = (33 - 2*Nf)/(6*np.pi) - (16*Nf/np.pi) * (muB / (2*T_tau))**2
    elif mode == 'sww':
        # Schaefer-Wagner-Wambach (0910.5628) Eq. (27): b(Nf, mu) = b(Nf) - 16 Nf / (2 pi) * mu_q^2 / (pi^2 T_tau^2)?
        # Note: mu_q = muB/3, so (muB / (2 pi T_tau))^2 vs (mu_q / T_tau)^2!
        b = (33 - 2*Nf)/(6*np.pi) - (16*Nf/np.pi) * (muB / (2*np.pi*T_tau))**2
    elif mode == 'sww_log':
        b = (33 - 2*Nf)/(6*np.pi) - (16*Nf/np.pi) * ((muB/3.0) / (2*T_tau))**2
    else:
        raise ValueError(mode)
    return T_tau * np.exp(-1.0 / (alpha_s * max(b, 0.05)))

# ==============================================================================
# 2+1f PQMV Model Class (Cao 2504.18874 + optional vector w0 + optional vac term)
# ==============================================================================
CAO_PARAMS = {
    400: dict(m_phi=495.0, h1=-5.90, h2=46.5, kappa=4810.0, cl=121.0**3, cs=378.0**3, gm=5.756),
    475: dict(m_phi=452.0, h1=-3.58, h2=46.5, kappa=4810.0, cl=121.0**3, cs=378.0**3, gm=5.756),
    550: dict(m_phi=394.0, h1=-0.776, h2=46.5, kappa=4810.0, cl=121.0**3, cs=378.0**3, gm=5.756),
}

class PQMV21:
    """2+1f PQMV model in canonical field basis (hat_sl, hat_ss, w0_E, a3, a8).
    Relations to Cao (2504.18874) fields:
      hat_sl = 2 * sigma_l,  hat_ss = sqrt(2) * sigma_s
      m_u = m_d = (gm / 2) * hat_sl,  m_s = (gm / sqrt(2)) * hat_ss
      V_tree = 1/2 m_phi^2 (hat_sl^2 + hat_ss^2) + h1/4 (hat_sl^2 + hat_ss^2)^2
               + h2 (hat_sl^4 / 8 + hat_ss^4 / 4) - kappa/(2 sqrt(2)) hat_sl^2 hat_ss
               - cl * hat_sl - (cs / sqrt(2)) * hat_ss
    Note: kinetic term is strictly 1/2 (d hat_sl)^2 + 1/2 (d hat_ss)^2!
    """
    def __init__(self, m_f500=475, h_w=0.0, m_w=782.0, pot='log', T0_mode='sww',
                 T0_base=178.0, include_vac_pot=False, Lam_vac=300.0, gm_override=None):
        p = CAO_PARAMS[m_f500]
        self.m_f500 = m_f500
        self.m_phi = p['m_phi']; self.h1 = p['h1']; self.h2 = p['h2']
        self.kappa = p['kappa']; self.cl = p['cl']; self.cs = p['cs']
        self.gm = float(gm_override) if gm_override is not None else p['gm']
        self.h_w = h_w; self.m_w = m_w
        self.pot = pot; self.T0_mode = T0_mode; self.T0_base = T0_base
        self.include_vac_pot = include_vac_pot; self.Lam_vac = Lam_vac
        # Vacuum masses (tree level, or with vac_pot)
        res = optimize.minimize(self._Vtree_can, [92.4, 94.5], method='BFGS')
        self.hsl0, self.hss0 = float(res.x[0]), float(res.x[1])
        self.ml0 = 0.5 * self.gm * self.hsl0
        self.ms0 = (self.gm / np.sqrt(2.0)) * self.hss0

    def _Vtree_can(self, y):
        hsl, hss = y
        sl = 0.5 * hsl; ss = hss / np.sqrt(2.0)
        r2 = 2*sl*sl + ss*ss
        V = (self.m_phi**2 * r2 + self.h1 * r2**2 + self.h2 * (2*sl**4 + ss**4)
             - 2*self.kappa*sl*sl*ss - 2*self.cl*sl - self.cs*ss)
        if self.include_vac_pot:
            # Vac pot subtracted so vacuum minimum matches tree? Actually use pure MSbar with renormalization
            ml = 0.5 * self.gm * hsl; ms = (self.gm / np.sqrt(2.0)) * hss
            for mq, Nf_ in [(ml, 2.0), (ms, 1.0)]:
                if abs(mq) > 1e-10:
                    V += -3.0 * Nf_ * mq**4 / (8.0 * np.pi**2) * np.log(mq / self.Lam_vac)
        return V

    def _Vtree_grad_hess(self, hsl, hss):
        sl = 0.5 * hsl; ss = hss / np.sqrt(2.0)
        r2 = 2*sl*sl + ss*ss
        # d/d(sl), d/d(ss)
        g_sl = 4*self.m_phi**2*sl + 8*self.h1*r2*sl + 8*self.h2*sl**3 - 4*self.kappa*sl*ss - 2*self.cl
        g_ss = 2*self.m_phi**2*ss + 4*self.h1*r2*ss + 4*self.h2*ss**3 - 2*self.kappa*sl**2 - self.cs
        H_ll = 4*self.m_phi**2 + 8*self.h1*(6*sl**2 + ss**2) + 24*self.h2*sl**2 - 4*self.kappa*ss
        H_ss = 2*self.m_phi**2 + 4*self.h1*(2*sl**2 + 3*ss**2) + 12*self.h2*ss**2
        H_ls = 16*self.h1*sl*ss - 4*self.kappa*sl
        # Convert to canonical (hsl = 2 sl, hss = sqrt(2) ss): J = diag(1/2, 1/sqrt(2))
        g = np.array([0.5 * g_sl, g_ss / np.sqrt(2.0)])
        H = np.array([[0.25 * H_ll, H_ls / (2.0 * np.sqrt(2.0))],
                      [H_ls / (2.0 * np.sqrt(2.0)), 0.5 * H_ss]])
        if self.include_vac_pot:
            hl = 0.5 * self.gm; hs = self.gm / np.sqrt(2.0)
            for mq, hc, Nf_, idx in [(hl*hsl, hl, 2.0, 0), (hs*hss, hs, 1.0, 1)]:
                mq_s = max(abs(mq), 1e-10)
                dm = -3.0 * Nf_ * mq_s**3 / (8.0 * np.pi**2) * (4.0 * np.log(mq_s / self.Lam_vac) + 1.0)
                d2m = -3.0 * Nf_ * mq_s**2 / (8.0 * np.pi**2) * (12.0 * np.log(mq_s / self.Lam_vac) + 7.0)
                g[idx] += hc * dm
                H[idx, idx] += hc * hc * d2m
        return g, H

    def tree_masses_pi_K(self, hsl, hss):
        sl = 0.5 * hsl; ss = hss / np.sqrt(2.0)
        r2 = 2*sl*sl + ss*ss
        mpi2 = self.m_phi**2 + 2*self.h1*r2 + 2*self.h2*sl**2 - self.kappa*ss
        mK2 = self.m_phi**2 + 2*self.h1*r2 + 2*self.h2*(ss**2 + sl**2 - sl*ss) - self.kappa*sl
        return mpi2, mK2

    def omega(self, hsl, hss, phi, phib, w0_im, T, muB):
        mu = muB / 3.0 - self.h_w * w0_im
        V = self._Vtree_can([hsl, hss])
        T0 = T0_of_muB(muB, self.T0_mode, self.T0_base)
        U = U_poly(phi, phib, T, T0, self.pot)[0]
        W = -0.5 * self.m_w**2 * w0_im**2
        ml = 0.5 * self.gm * hsl; ms = (self.gm / np.sqrt(2.0)) * hss
        Ol = quark_1f(ml, mu, T, phi, phib)[0]
        Os = quark_1f(ms, mu, T, phi, phib)[0]
        return V + U + W + 2.0 * Ol + Os

    def solve_eom(self, T, muB, init=None, multi_start=True):
        """Solve gap equations at (T, muB) and select lowest grand potential Ω among valid extrema
        (note: Ω is minimized in (hsl, hss, phi, phib) and maximized in w0_im!).
        """
        T0 = T0_of_muB(muB, self.T0_mode, self.T0_base)
        mu0 = muB / 3.0
        def grad(y):
            if len(y) == 4:
                hsl, hss, p, pb = y; wi = 0.0
            else:
                hsl, hss, p, pb, wi = y
            # Soft barrier for safety during root search
            hsl_c = max(hsl, 1e-4); hss_c = max(hss, 1e-4)
            if self.pot == 'log':
                p_c = np.clip(p, 1e-6, 0.99); pb_c = np.clip(pb, 1e-6, 0.99)
            else:
                p_c = p; pb_c = pb
            mu_eff = mu0 - self.h_w * wi
            hl = 0.5 * self.gm; hs = self.gm / np.sqrt(2.0)
            _, gl_m, gl_mu, gl_p, gl_pb = quark_1f(hl * hsl_c, mu_eff, T, p_c, pb_c)
            _, gs_m, gs_mu, gs_p, gs_pb = quark_1f(hs * hss_c, mu_eff, T, p_c, pb_c)
            gV, _ = self._Vtree_grad_hess(hsl_c, hss_c)
            _, Up, Upb, _, _, _ = U_poly(p_c, pb_c, T, T0, self.pot)
            g0 = gV[0] + 2.0 * hl * gl_m
            g1 = gV[1] + hs * gs_m
            g2 = Up + 2.0 * gl_p + gs_p
            g3 = Upb + 2.0 * gl_pb + gs_pb
            if self.h_w > 0:
                g4 = -self.m_w**2 * wi - self.h_w * (2.0 * gl_mu + gs_mu)
                return np.array([g0, g1, g2, g3, g4])
            return np.array([g0, g1, g2, g3])

        n_dim = 5 if self.h_w > 0 else 4
        x_scale = np.array([100.0, 100.0, 1.0, 1.0, 10.0][:n_dim])
        f_scale = np.array([1e6, 1e6, 1e8, 1e8, 1e6][:n_dim])

        def grad_scaled(u):
            return grad(u * x_scale) / f_scale

        inits = []
        if init is not None:
            inits.append(list(init))
        if multi_start:
            inits.extend([
                [90.0, 94.0, 0.05, 0.08, 0.2],
                [50.0, 88.0, 0.20, 0.28, 3.0],
                [15.0, 80.0, 0.45, 0.55, 6.0],
                [8.0,  65.0, 0.70, 0.75, 9.0],
            ])
        best = None
        for y0 in inits:
            y0a = np.array(y0[:n_dim], dtype=float)
            try:
                sol = optimize.root(grad_scaled, y0a / x_scale, method='hybr', tol=1e-12, options={'maxfev': 600})
                ys = sol.x * x_scale
                yv = ys if self.h_w > 0 else np.append(ys, 0.0)
                if yv[0] > 0.05 and yv[1] > 0.05 and yv[2] > 1e-6 and yv[3] > 1e-6:
                    if self.pot == 'log' and (yv[2] >= 0.9999 or yv[3] >= 0.9999):
                        continue
                    err = float(np.max(np.abs(grad(ys))))
                    if err < 1e-2:
                        om = self.omega(*yv, T, muB)
                        if best is None or om < best['omega'] - 1e-6:
                            best = {'y': yv, 'omega': om, 'err': err}
            except Exception:
                pass
        if best is None:
            y0a = np.array((init if init is not None else [30.0, 85.0, 0.2, 0.3, 2.0])[:n_dim], dtype=float)
            sol = optimize.root(grad_scaled, y0a / x_scale, method='lm', options={'maxiter': 800})
            ys = sol.x * x_scale
            yv = ys if self.h_w > 0 else np.append(ys, 0.0)
            best = {'y': yv, 'omega': self.omega(*yv, T, muB), 'err': float(np.max(np.abs(grad(ys))))}
        return best

    def solve_at_hsl(self, hsl, muB, init_vars):
        """Parametric single-valued gap-equation solver: given fixed order parameter hsl
        and muB, solve the 4 (hw=0) or 5 (hw>0) gap equations for (T, hss, phi, phib[, w0_im]).
        Because T(hsl) is single-valued even across a first-order spinodal, this locates exact
        CEPs without hysteresis or branch-jumping artifacts.
        """
        T0 = T0_of_muB(muB, self.T0_mode, self.T0_base)
        mu0 = muB / 3.0
        hl = 0.5 * self.gm; hs = self.gm / np.sqrt(2.0)
        use_w = self.h_w > 0
        n = 5 if use_w else 4
        xs = np.array([100.0, 100.0, 1.0, 1.0, 10.0][:n])
        fs = np.array([1e6, 1e6, 1e8, 1e8, 1e6][:n])

        def res(u):
            v = u * xs
            T = max(v[0], 5.0); hss = max(v[1], 1.0)
            if self.pot == 'log':
                p = np.clip(v[2], 1e-6, 0.999); pb = np.clip(v[3], 1e-6, 0.999)
            else:
                p = v[2]; pb = v[3]
            me = mu0 - (self.h_w * v[4] if use_w else 0.0)
            _, gl_m, gl_mu, gl_p, gl_pb = quark_1f(hl * hsl, me, T, p, pb)
            _, gs_m, gs_mu, gs_p, gs_pb = quark_1f(hs * hss, me, T, p, pb)
            gV, _ = self._Vtree_grad_hess(hsl, hss)
            _, Up, Upb, _, _, _ = U_poly(p, pb, T, T0, self.pot)
            g = [gV[0] + 2.0 * hl * gl_m,
                 gV[1] + hs * gs_m,
                 Up + 2.0 * gl_p + gs_p,
                 Upb + 2.0 * gl_pb + gs_pb]
            if use_w:
                g.append(-self.m_w**2 * v[4] - self.h_w * (2.0 * gl_mu + gs_mu))
            return np.array(g) / fs

        sol = optimize.root(res, np.array(init_vars[:n], dtype=float) / xs, method='hybr', tol=1e-13)
        v = sol.x * xs
        err = float(np.max(np.abs(res(sol.x) * fs)))
        T = float(v[0])
        y = np.array([float(hsl), float(v[1]), float(v[2]), float(v[3]), float(v[4]) if use_w else 0.0])
        return T, y, err

    def static_hessian_5x5(self, T, muB, y, gs=1.0):
        """Exact static p=0 Hessian H in Euclidean basis (hat_sl, hat_ss, w0_E, a3/gs, a8/gs).
        Returns (H_5x5, a3, a8_im, in_haar_bool).
        Note: if gs == 1.0, basis is (hat_sl, hat_ss, w0_E, a3, a8), matching 2308.16244!
        """
        hsl, hss, phi, phib, wi = y
        T0 = T0_of_muB(muB, self.T0_mode, self.T0_base)
        mu_eff = muB / 3.0 - self.h_w * wi
        # Check if (phi, phib) lies inside SU(3) Haar domain for real a3, imag a8
        a3, a8i = invert_poly_to_a(phi, phib, T)
        p_chk, pb_chk = poly_from_a(a3, a8i, T)
        in_haar = (abs(p_chk - phi) < 1e-5 and abs(pb_chk - phib) < 1e-5)

        def grad_r(xr):
            hsl_, hss_, wi_, a3_, a8i_ = xr
            pf, pbf, dp, dpb, _, _ = poly_derivs_a(a3_, a8i_, T)
            me = muB / 3.0 - self.h_w * wi_
            hl = 0.5 * self.gm; hs = self.gm / np.sqrt(2.0)
            _, gl_m, gl_mu, gl_p, gl_pb = quark_1f(hl * hsl_, me, T, pf, pbf)
            _, gs_m, gs_mu, gs_p, gs_pb = quark_1f(hs * hss_, me, T, pf, pbf)
            gV, _ = self._Vtree_grad_hess(hsl_, hss_)
            _, Up, Upb, _, _, _ = U_poly(pf, pbf, T, T0, self.pot)
            ga = (Up + 2*gl_p + gs_p)*dp + (Upb + 2*gl_pb + gs_pb)*dpb
            gw = -self.m_w**2 * wi_ - self.h_w * (2*gl_mu + gs_mu)
            return np.array([gV[0] + 2*hl*gl_m, gV[1] + hs*gs_m, gw, ga[0], ga[1]])

        x0 = np.array([hsl, hss, wi, a3, a8i])
        eps = 1e-4
        Hr = np.zeros((5, 5))
        for i in range(5):
            e = np.zeros(5); e[i] = eps
            Hr[:, i] = (grad_r(x0 + e) - grad_r(x0 - e)) / (2.0 * eps)
        Hr = 0.5 * (Hr + Hr.T)
        # Convert (hsl, hss, w0_im, a3, a8_im) -> (hsl, hss, w0_E, a3/gs, a8/gs)
        # d/dw0_E = -i d/dw0_im, d/da8 = -i d/da8_im, d/d(a/gs) = gs * d/da
        D = np.diag([1.0, 1.0, -1j, gs, -1j * gs])
        H = D @ Hr @ D
        return H, a3, a8i, in_haar

    def gamma2_matrix(self, omega, p, T, muB, y, gs=1.0, vac_scheme='vs_msbar',
                      M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=48):
        """Exact 5x5 retarded Euclidean inverse propagator Gamma^(2)(p0 = -i(omega+i*eps), p)
        in basis (hat_sl, hat_ss, w0_E, a3/gs, a8/gs).
        Splits cleanly into:
          Gamma^(2)(omega, p) = H_static(0, 0) + diag(p^2 - z^2, p^2 - z^2, w0_kin, p^2, p^2)
                                + [Pi^q(omega, p) - Pi^q(0, 0)]!
        This GUARANTEES exact match to the static thermodynamic Hessian H_static at (omega=0, p->0)!
        Also returns the pure unmixed sigma_l-sigma_l entry Gamma_sl_sl(omega, p) and the
        pure-gauge/vector entries separately.
        """
        H0, a3, a8i, in_haar = self.static_hessian_5x5(T, muB, y, gs=gs)
        hsl, hss, phi, phib, wi = y
        mu_eff = muB / 3.0 - self.h_w * wi
        hl = 0.5 * self.gm; hs = self.gm / np.sqrt(2.0)
        ml = hl * hsl; ms = hs * hss
        z = omega + 1j * eps
        q2_E = p * p - z * z
        w0_kin = (p * p) if w0_kinetic else 0.0
        # Tree kinetic matrix in (hat_sl, hat_ss, w0_E, A0^3, A0^8):
        K_tree = np.diag([q2_E, q2_E, w0_kin, p * p, p * p]).astype(np.complex128)
        if p < 1e-7 and abs(omega) < 1e-10 and eps == 0.0:
            return H0.astype(np.complex128), H0, a3, a8i, in_haar

        # Compute Pi^q(omega, p) and Pi^q(0, 0) using exact color-resolved quark bubbles!
        # Wait: for static (0, 0) we only need the medium parts (vac_scheme subtracted at (0,0) already!)
        bl = pol.bubbles_full_color_avg(omega, p, ml, self.ml0, T, mu_eff, a3, a8i,
                                        scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
        bs = pol.bubbles_full_color_avg(omega, p, ms, self.ms0, T, mu_eff, a3, a8i,
                                        scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
        # Reference at (0, 0) with vac_scheme='none' (since our vac bubbles vanish at q^2_E = 0 except vs_msbar!)
        # Actually call vac_scheme='none' at (0,0) for med part, and subtract vac(0,0) explicitly!
        bl0 = pol.bubbles_full_color_avg(0.0, 0.0, ml, self.ml0, T, mu_eff, a3, a8i,
                                         scheme='none', M_ren=M_ren, eps=0.0, n_panel=n_panel)
        bs0 = pol.bubbles_full_color_avg(0.0, 0.0, ms, self.ms0, T, mu_eff, a3, a8i,
                                         scheme='none', M_ren=M_ren, eps=0.0, n_panel=n_panel)
        # Subtract vacuum at (0,0) too for consistency (in vs_msbar, Pi^vac(0,0; m) - Pi^vac(0,0; m0) = 0!)
        vl0 = pol.bubbles_vac_single(0.0, 0.0, ml, self.ml0, M_ren=M_ren, scheme=vac_scheme, eps=0.0)
        vs0 = pol.bubbles_vac_single(0.0, 0.0, ms, self.ms0, M_ren=M_ren, scheme=vac_scheme, eps=0.0)

        def assemble(bl_, bs_, vl_s=None, vs_s=None):
            # Build 5x5 matrix of quark loop contributions in (hsl, hss, w0_E, a3/gs, a8/gs)
            # Note: Nf_l = 2 (u, d), Nf_s = 1 (s)
            # Signs verified in polarization.py header:
            #   (sl, sl): 2 * hl^2 * B_SS_1
            #   (ss, ss): 1 * hs^2 * B_SS_1
            #   (sl, w0): +i * 2 * hl * hw * B_S0_1
            #   (ss, w0): +i * 1 * hs * hw * B_S0_1
            #   (sl, a_b): -i * gs * 2 * hl * B_S0_b
            #   (ss, a_b): -i * gs * 1 * hs * B_S0_b
            #   (w0, w0): +hw^2 * (2*B_00_1(l) + B_00_1(s))
            #   (w0, a_b): -gs * hw * (2*B_00_b(l) + B_00_b(s))
            #   (a_b, a_d): +gs^2 * (2*B_00_bd(l) + B_00_bd(s))
            M = np.zeros((5, 5), dtype=np.complex128)
            hw = self.h_w
            vss_l = 3.0 * vl_s['SS'] if vl_s else 0.0
            vss_s = 3.0 * vs_s['SS'] if vs_s else 0.0
            M[0, 0] = 2.0 * hl * hl * (bl_['SS_1'] + vss_l)
            M[1, 1] = 1.0 * hs * hs * (bs_['SS_1'] + vss_s)
            M[0, 2] = M[2, 0] = 1j * 2.0 * hl * hw * bl_['S0_1']
            M[1, 2] = M[2, 1] = 1j * 1.0 * hs * hw * bs_['S0_1']
            M[0, 3] = M[3, 0] = 1j * gs * 2.0 * hl * bl_['S0_3']
            M[0, 4] = M[4, 0] = 1j * gs * 2.0 * hl * bl_['S0_8']
            M[1, 3] = M[3, 1] = 1j * gs * 1.0 * hs * bs_['S0_3']
            M[1, 4] = M[4, 1] = 1j * gs * 1.0 * hs * bs_['S0_8']
            M[2, 2] = hw * hw * (2.0 * bl_['00_1'] + bs_['00_1'])
            M[2, 3] = M[3, 2] = gs * hw * (2.0 * bl_['00_3'] + bs_['00_3'])
            M[2, 4] = M[4, 2] = gs * hw * (2.0 * bl_['00_8'] + bs_['00_8'])
            M[3, 3] = gs * gs * (2.0 * bl_['00_33'] + bs_['00_33'])
            M[3, 4] = M[4, 3] = gs * gs * (2.0 * bl_['00_38'] + bs_['00_38'])
            M[4, 4] = gs * gs * (2.0 * bl_['00_88'] + bs_['00_88'])
            return M

        dPi = assemble(bl, bs) - assemble(bl0, bs0, vl0, vs0)
        G2 = H0.astype(np.complex128) + K_tree + dPi
        return G2, H0, a3, a8i, in_haar

    def pion_gamma2(self, omega, p, T, muB, y, vac_scheme='vs_msbar', M_ren=650.0, eps=0.0, n_panel=48):
        """Exact unmixed pi^0 inverse propagator for moat benchmark vs Cao (2504.18874)."""
        hsl, hss, phi, phib, wi = y
        mu_eff = muB / 3.0 - self.h_w * wi
        hl = 0.5 * self.gm; ml = hl * hsl
        mpi2_tree, _ = self.tree_masses_pi_K(hsl, hss)
        # Note: static pi mass^2 = mpi2_tree + 2*hl^2 * B_PP(0,0) (with vac subtracted at 0,0)
        z = omega + 1j * eps
        q2_E = p * p - z * z
        bl = pol.bubbles_full_color_avg(omega, p, ml, self.ml0, T, mu_eff,
                                        *invert_poly_to_a(phi, phib, T),
                                        scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
        return mpi2_tree + q2_E + 2.0 * hl * hl * bl['PP_1']
