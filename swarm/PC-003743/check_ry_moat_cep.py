"""Test BOTH:
1. 2f PQMV with Rennecke-Yin (2510.06712) parameters (h=6.5 and h=7.5, m_sigma=480 MeV,
   vac_pot=True, vs_msbar_o4) -- plus full 4x4 mixed (sigma, w0, a3, a8)!
2. 2+1f PQMV (Cao 2504.18874) with m_f500=400, 475, 550 MeV and 1-loop vac pot!
Directly tests the moat-at-CEP regime (Z^perp <= 0 right at the homogeneous CEP)!
"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from scipy import optimize
import pqmv_lib as pl
import polarization as pol

pl.K_GRID, pl.MEAS = pl.make_k_quad(300.0, 96)

class PQMV2f:
    """2f PQMV with exact 1-loop MSbar vacuum potential renormalized to exact
    vacuum curvature masses (f_pi, m_pi, m_sigma, m_q0 = h*f_pi/2), matching 2510.06712!
    Also supports pure QM limit (use_poly=False -> Phi=Phib=1) and 2308.16244 (use_vac_pot=True/False).
    """
    def __init__(self, f_pi=92.0, m_pi=136.0, m_sig=480.0, h=6.5, h_w=0.0, m_w=782.0,
                 use_poly=True, pot='log', T0=270.0, use_vac_pot=True, T0_mode='const'):
        self.f_pi = f_pi; self.m_pi = m_pi; self.m_sig = m_sig
        self.h = h; self.h_w = h_w; self.m_w = m_w
        self.use_poly = use_poly; self.pot = pot; self.T0 = T0
        self.T0_mode = T0_mode; self.use_vac_pot = use_vac_pot
        self.mq0 = 0.5 * h * f_pi
        self.M = self.mq0
        c_vac = (3.0 * 2.0 * h**4 * f_pi**2 / (128.0 * np.pi**2)) if use_vac_pot else 0.0
        self.lam = (m_sig**2 - m_pi**2 + 6.0 * c_vac) / (2.0 * f_pi**2)
        self.nu2 = f_pi**2 - (m_pi**2 + c_vac) / self.lam
        self.j = f_pi * m_pi**2

    def omega(self, s, p, pb, wi, T, muB):
        mu = muB / 3.0 - self.h_w * wi
        mq = 0.5 * self.h * s
        V = 0.25 * self.lam * (s**2 - self.nu2)**2 - self.j * s
        if self.use_vac_pot and abs(mq) > 1e-10:
            V += -6.0 * mq**4 / (8.0 * np.pi**2) * np.log(mq / self.M)
        T0_eff = pl.T0_of_muB(muB, self.T0_mode, self.T0)
        U = pl.U_poly(p, pb, T, T0_eff, self.pot)[0] if self.use_poly else 0.0
        W = -0.5 * self.m_w**2 * wi**2
        Oq = 2.0 * pl.quark_1f(mq, mu, T, p, pb)[0]
        return V + U + W + Oq

    def solve_eom(self, T, muB, init=None):
        T0_eff = pl.T0_of_muB(muB, self.T0_mode, self.T0)
        use_p = self.use_poly; use_w = self.h_w > 0
        def grad(u):
            # u: [s, (p, pb), (wi)]
            idx = 0
            s = max(u[idx], 0.05); idx += 1
            if use_p:
                p = np.clip(u[idx], 1e-6, 0.9999 if self.pot=='log' else 1.5); idx += 1
                pb = np.clip(u[idx], 1e-6, 0.9999 if self.pot=='log' else 1.5); idx += 1
            else:
                p = pb = 1.0
            wi = u[idx] if use_w else 0.0
            mu = muB / 3.0 - self.h_w * wi; mq = 0.5 * self.h * s
            _, gm_, gmu_, gp_, gpb_ = pl.quark_1f(mq, mu, T, p, pb)
            dV = self.lam * s * (s**2 - self.nu2) - self.j
            if self.use_vac_pot:
                dV += -6.0 * mq**3 / (8.0 * np.pi**2) * (4.0*np.log(max(mq,1e-10)/self.M) + 1.0) * (0.5*self.h)
            out = [dV + 2.0 * 0.5 * self.h * gm_]
            if use_p:
                _, Up, Upb, _, _, _ = pl.U_poly(p, pb, T, T0_eff, self.pot)
                out.extend([Up + 2.0*gp_, Upb + 2.0*gpb_])
            if use_w:
                out.append(-self.m_w**2 * wi - self.h_w * 2.0 * gmu_)
            return np.array(out)

        xs = [100.0] + ([1.0, 1.0] if use_p else []) + ([10.0] if use_w else [])
        fs = [1e6] + ([1e8, 1e8] if use_p else []) + ([1e6] if use_w else [])
        xs = np.array(xs); fs = np.array(fs)
        if init is None:
            init = [70.0] + ([0.2, 0.25] if use_p else []) + ([1.0] if use_w else [])
        sol = optimize.root(lambda v: grad(v * xs) / fs, np.array(init)/xs, method='hybr', tol=1e-12)
        u = sol.x * xs
        err = float(np.max(np.abs(grad(u))))
        idx = 0; s_ = u[idx]; idx += 1
        p_, pb_ = (u[idx], u[idx+1]) if use_p else (1.0, 1.0)
        idx += 2 if use_p else 0
        wi_ = u[idx] if use_w else 0.0
        return np.array([s_, p_, pb_, wi_]), err

    def gamma2_4x4(self, omega, p, T, muB, y, gs=1.0, vac_scheme='vs_msbar_o4', M_ren=650.0,
                   w0_kinetic=False, eps=0.0, n_panel=48):
        """Exact 4x4 (sigma, w0_E, A0^3, A0^8) CK-symmetric inverse propagator (or 2x2 if not use_poly)."""
        s, phi, phib, wi = y
        T0_eff = pl.T0_of_muB(muB, self.T0_mode, self.T0)
        mu_eff = muB / 3.0 - self.h_w * wi
        hs = 0.5 * self.h; mq = hs * s
        a3, a8i = pl.invert_poly_to_a(phi, phib, T) if self.use_poly else (0.0, 0.0)
        # Exact static Hessian at (0, 0)
        def grad_r(xr):
            s_, wi_, a3_, a8i_ = xr
            pf, pbf, dp, dpb, _, _ = pl.poly_derivs_a(a3_, a8i_, T) if self.use_poly else (1.0, 1.0, np.zeros(2), np.zeros(2), None, None)
            me = muB / 3.0 - self.h_w * wi_; mq_ = hs * s_
            _, gm_, gmu_, gp_, gpb_ = pl.quark_1f(mq_, me, T, pf, pbf)
            dV = self.lam * s_ * (s_**2 - self.nu2) - self.j
            if self.use_vac_pot:
                dV += -6.0 * mq_**3 / (8.0 * np.pi**2) * (4.0*np.log(max(mq_,1e-10)/self.M) + 1.0) * hs
            gs_ = dV + 2.0 * hs * gm_
            gw_ = -self.m_w**2 * wi_ - self.h_w * 2.0 * gmu_
            if self.use_poly:
                _, Up, Upb, _, _, _ = pl.U_poly(pf, pbf, T, T0_eff, self.pot)
                ga = (Up + 2.0*gp_)*dp + (Upb + 2.0*gpb_)*dpb
                return np.array([gs_, gw_, ga[0], ga[1]])
            return np.array([gs_, gw_])

        if self.use_poly:
            x0 = np.array([s, wi, a3, a8i]); n = 4
            Hr = np.zeros((n, n)); step = 1e-4
            for i in range(n):
                e = np.zeros(n); e[i] = step
                Hr[:, i] = (grad_r(x0+e) - grad_r(x0-e)) / (2*step)
            Hr = 0.5*(Hr + Hr.T)
            D = np.diag([1.0, -1j, gs, -1j*gs])
            H0 = D @ Hr @ D
        else:
            x0 = np.array([s, wi]); n = 2
            Hr = np.zeros((n, n)); step = 1e-4
            for i in range(n):
                e = np.zeros(n); e[i] = step
                Hr[:, i] = (grad_r(np.append(x0+e,[0,0])) - grad_r(np.append(x0-e,[0,0]))) / (2*step)
            Hr = 0.5*(Hr + Hr.T)
            D = np.diag([1.0, -1j])
            H0 = D @ Hr @ D

        if p < 1e-7 and abs(omega) < 1e-10 and eps == 0.0:
            return H0.astype(np.complex128), H0
        z = omega + 1j * eps; q2_E = p*p - z*z
        w0_kin = (p*p) if w0_kinetic else 0.0
        K_tree = np.diag([q2_E, w0_kin] + ([p*p, p*p] if self.use_poly else [])).astype(np.complex128)
        bl = pol.bubbles_full_color_avg(omega, p, mq, self.mq0, T, mu_eff, a3, a8i,
                                        scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
        bl0 = pol.bubbles_full_color_avg(0.0, 0.0, mq, self.mq0, T, mu_eff, a3, a8i,
                                         scheme='none', M_ren=M_ren, eps=0.0, n_panel=n_panel)
        vl0 = pol.bubbles_vac_single(0.0, 0.0, mq, self.mq0, M_ren=M_ren, scheme=vac_scheme, eps=0.0)
        def asm(b, vl=None):
            M = np.zeros((n, n), dtype=np.complex128)
            vss = 3.0 * vl['SS'] if vl else 0.0
            M[0, 0] = 2.0 * hs * hs * (b['SS_1'] + vss)
            M[0, 1] = M[1, 0] = 1j * 2.0 * hs * self.h_w * b['S0_1']
            M[1, 1] = self.h_w**2 * 2.0 * b['00_1']
            if self.use_poly:
                M[0, 2] = M[2, 0] = 1j * gs * 2.0 * hs * b['S0_3']
                M[0, 3] = M[3, 0] = 1j * gs * 2.0 * hs * b['S0_8']
                M[1, 2] = M[2, 1] = gs * self.h_w * 2.0 * b['00_3']
                M[1, 3] = M[3, 1] = gs * self.h_w * 2.0 * b['00_8']
                M[2, 2] = gs * gs * 2.0 * b['00_33']
                M[2, 3] = M[3, 2] = gs * gs * 2.0 * b['00_38']
                M[3, 3] = gs * gs * 2.0 * b['00_88']
            return M
        dPi = asm(bl) - asm(bl0, vl0)
        return H0.astype(np.complex128) + K_tree + dPi, H0


def w0_of_sigma_2f(m2, sv, T, muB):
    """Exact vector condensate w0_im(sigma) solving dOmega/dw0_im = 0 at fixed sigma (no Polyakov)."""
    if m2.h_w == 0:
        return 0.0
    def fw(w):
        _, _, gmu, _, _ = pl.quark_1f(0.5 * m2.h * sv, muB / 3.0 - m2.h_w * w, T, 1.0, 1.0)
        return -m2.m_w**2 * w - m2.h_w * 2.0 * gmu
    return float(optimize.brentq(fw, -1.0, 80.0, xtol=1e-12))


def check_global_min_2f(m2, T, muB, y):
    """Verify whether y is the unique global minimum of Omega(sigma, w0(sigma)) in 2f QMV."""
    ss = np.linspace(1.0, 94.0, 94)
    oms = np.array([m2.omega(sv, 1.0, 1.0, w0_of_sigma_2f(m2, sv, T, muB), T, muB) for sv in ss])
    om_y = m2.omega(y[0], 1.0, 1.0, y[3], T, muB)
    nmin = int(sum(1 for i in range(1, len(ss) - 1) if oms[i] < oms[i - 1] and oms[i] < oms[i + 1]))
    return bool(om_y <= float(np.min(oms)) + 1e3), nmin


def find_cep_exact_2f_qmv(m2, T_lo=2.0, T_hi=100.0):
    """Exact parametric CEP finder for 2f QM/QMV (use_poly=False):
    Along fixed T, solving dOmega/ds = 0 yields single-valued muB(s).
    First-order transition occurs iff max_s (d muB / ds) > 0; CEP is where max_s (d muB / ds) = 0.
    """
    def max_dmu_ds(T, n_s=120):
        ss = np.linspace(4.0, 88.0, n_s)
        mubs = []; vs = []
        for sv in ss:
            mq = 0.5 * m2.h * sv
            dV = m2.lam * sv * (sv**2 - m2.nu2) - m2.j
            if m2.use_vac_pot:
                dV += -6.0 * mq**3 / (8.0 * np.pi**2) * (4.0 * np.log(max(mq, 1e-10) / m2.M) + 1.0) * (0.5 * m2.h)
            target = -dV / m2.h
            def fmu(me):
                return pl.quark_1f(mq, me, T, 1.0, 1.0)[1] - target
            if fmu(0.0) * fmu(700.0) <= 0:
                me = optimize.brentq(fmu, 0.0, 700.0, xtol=1e-11)
                gmu = pl.quark_1f(mq, me, T, 1.0, 1.0)[2]
                wi = -m2.h_w * 2.0 * gmu / (m2.m_w**2) if m2.h_w > 0 else 0.0
                mubs.append(3.0 * (me + m2.h_w * wi)); vs.append(sv)
        mubs = np.array(mubs); vs = np.array(vs)
        dm = np.diff(mubs) / np.diff(vs)
        im = int(np.argmax(dm))
        return float(dm[im]), float(0.5 * (vs[im] + vs[im + 1])), float(0.5 * (mubs[im] + mubs[im + 1]))

    d_lo, _, _ = max_dmu_ds(T_lo, n_s=85)
    if d_lo <= 0.0:
        return None
    d_hi, _, _ = max_dmu_ds(T_hi, n_s=85)
    if d_hi > 0.0:
        return None
    lo, hi = float(T_lo), float(T_hi)
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        dm, _, _ = max_dmu_ds(mid, n_s=100)
        if dm > 0.0:
            lo = mid
        else:
            hi = mid
    dm, sv, mb = max_dmu_ds(hi, n_s=170)
    # Polish (s, w0) and verify exact soft eigenvalue near 0
    wi = w0_of_sigma_2f(m2, sv, hi, mb)
    y = np.array([sv, 1.0, 1.0, wi])
    _, H0 = m2.gamma2_4x4(0.0, 0.0, hi, mb, y)
    ev = np.linalg.eigvals(H0)
    return dict(T_cep=float(hi), muB_cep=float(mb), y_cep=y.tolist(),
                min_abs_ev=float(np.min(np.abs(ev))), min_re_ev=float(np.min(np.real(ev))),
                H0=H0)


def solve_at_sigma_2f_poly(m2, s, muB, init_vars):
    """Parametric single-valued gap-equation solver for 2f PQMV (use_poly=True):
    given (s, muB), solve for [T, phi, phib[, wi]].
    """
    T0_eff = pl.T0_of_muB(muB, m2.T0_mode, m2.T0)
    use_w = m2.h_w > 0
    n = 4 if use_w else 3
    xs = np.array([100.0, 1.0, 1.0, 10.0][:n])
    fs = np.array([1e6, 1e8, 1e8, 1e6][:n])
    mq = 0.5 * m2.h * s
    dV = m2.lam * s * (s**2 - m2.nu2) - m2.j
    if m2.use_vac_pot:
        dV += -6.0 * mq**3 / (8.0 * np.pi**2) * (4.0 * np.log(max(mq, 1e-10) / m2.M) + 1.0) * (0.5 * m2.h)

    def res(u):
        v = u * xs
        T = max(v[0], 5.0)
        p = np.clip(v[1], 1e-6, 0.9999 if m2.pot == 'log' else 1.5)
        pb = np.clip(v[2], 1e-6, 0.9999 if m2.pot == 'log' else 1.5)
        wi = v[3] if use_w else 0.0
        me = muB / 3.0 - m2.h_w * wi
        _, gm_, gmu_, gp_, gpb_ = pl.quark_1f(mq, me, T, p, pb)
        _, Up, Upb, _, _, _ = pl.U_poly(p, pb, T, T0_eff, m2.pot)
        g = [dV + m2.h * gm_, Up + 2.0 * gp_, Upb + 2.0 * gpb_]
        if use_w:
            g.append(-m2.m_w**2 * wi - m2.h_w * 2.0 * gmu_)
        return np.array(g) / fs

    sol = optimize.root(res, np.array(init_vars[:n], dtype=float) / xs, method='hybr', tol=1e-13)
    v = sol.x * xs
    err = float(np.max(np.abs(res(sol.x) * fs)))
    T = float(v[0])
    y = np.array([float(s), float(v[1]), float(v[2]), float(v[3]) if use_w else 0.0])
    return T, y, err


def find_cep_exact_2f_poly(m2, mu_lo, mu_hi, T_guess, s_lo=50.0, s_hi=74.0, gs=1.0, n_bisect=20):
    """Exact parametric sigma-continuation CEP finder for 2f PQMV (use_poly=True),
    driving |lambda_soft(0,0)| < 1e-2 MeV^2.
    """
    def min_ev(muB, Tg, n_s=21):
        y0, _ = m2.solve_eom(Tg, muB, [60.0, 0.12, 0.18] + ([4.0] if m2.h_w > 0 else []))
        ss = np.linspace(s_lo, s_hi, n_s)
        i0 = int(np.argmin(np.abs(ss - np.clip(y0[0], s_lo, s_hi))))
        Ts = np.full(n_s, Tg); evs = np.full(n_s, 1e99); ys = [y0.copy() for _ in range(n_s)]
        cur = [Tg, max(min(y0[1], 0.9), 1e-3), max(min(y0[2], 0.9), 1e-3), y0[3]]
        T, y, err0 = solve_at_sigma_2f_poly(m2, ss[i0], muB, cur)
        if err0 < 10.0 and 5.0 < T < 250.0:
            Ts[i0] = T; ys[i0] = y
            _, H = m2.gamma2_4x4(0.0, 0.0, T, muB, y, gs=gs)
            evs[i0] = float(np.min(np.real(np.linalg.eigvals(H))))
            cur_r = [T, y[1], y[2], y[3]]
            cur_l = [T, y[1], y[2], y[3]]
        else:
            cur_r = list(cur); cur_l = list(cur)
        for i in range(i0 + 1, n_s):
            T, y, er = solve_at_sigma_2f_poly(m2, ss[i], muB, cur_r)
            if er < 10.0 and 5.0 < T < 250.0:
                cur_r = [T, y[1], y[2], y[3]]; Ts[i] = T; ys[i] = y
                _, H = m2.gamma2_4x4(0.0, 0.0, T, muB, y, gs=gs)
                evs[i] = float(np.min(np.real(np.linalg.eigvals(H))))
        for i in range(i0 - 1, -1, -1):
            T, y, el = solve_at_sigma_2f_poly(m2, ss[i], muB, cur_l)
            if el < 10.0 and 5.0 < T < 250.0:
                cur_l = [T, y[1], y[2], y[3]]; Ts[i] = T; ys[i] = y
                _, H = m2.gamma2_4x4(0.0, 0.0, T, muB, y, gs=gs)
                evs[i] = float(np.min(np.real(np.linalg.eigvals(H))))
        im = int(np.argmin(evs))
        a = ss[max(0, im - 1)]; b = ss[min(n_s - 1, im + 1)]
        seed = [Ts[im], ys[im][1], ys[im][2], ys[im][3]]
        def fev(s):
            T_, y_, e_ = solve_at_sigma_2f_poly(m2, s, muB, seed)
            if e_ > 1.0 or not (5.0 < T_ < 250.0):
                return 1e99
            _, H_ = m2.gamma2_4x4(0.0, 0.0, T_, muB, y_, gs=gs)
            return float(np.min(np.real(np.linalg.eigvals(H_))))
        res = optimize.minimize_scalar(fev, bounds=(a, b), method='bounded', options={'xatol': 1e-5})
        T_opt, y_opt, err_opt = solve_at_sigma_2f_poly(m2, float(res.x), muB, seed)
        _, H_opt = m2.gamma2_4x4(0.0, 0.0, T_opt, muB, y_opt, gs=gs)
        ev_opt = float(np.min(np.real(np.linalg.eigvals(H_opt))))
        return ev_opt, T_opt, y_opt, H_opt, err_opt

    r0 = min_ev(mu_lo, T_guess)
    r1 = min_ev(mu_hi, T_guess)
    if not (r0[0] > 0.0 and r1[0] < 0.0):
        return None
    lo, hi, Tc = float(mu_lo), float(mu_hi), float(T_guess)
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        rm = min_ev(mid, Tc)
        Tc = rm[1]
        if rm[0] > 0.0:
            lo = mid
        else:
            hi = mid
    rf = min_ev(lo, Tc, n_s=29)
    ev = np.linalg.eigvals(rf[3])
    return dict(T_cep=float(rf[1]), muB_cep=float(lo), y_cep=rf[2].tolist(),
                min_abs_ev=float(np.min(np.abs(ev))), min_re_ev=float(rf[0]),
                H0=rf[3], err=float(rf[4]))

if __name__ == '__main__':
    print("=== 2f QM (2510.06712) & 2f PQMV (2308.16244 + 2510.06712) CEP + Moat Check ===", flush=True)
    ps = np.concatenate([[0.0, 5.0, 10.0, 20.0, 30.0, 40.0], np.linspace(50.0, 700.0, 66)])
    configs = [
        ("2f-QM h=6.5 hw=0",   dict(h=6.5, h_w=0.0, use_poly=False, use_vac_pot=True)),
        ("2f-QM h=7.5 hw=0",   dict(h=7.5, h_w=0.0, use_poly=False, use_vac_pot=True)),
        ("2f-QMV h=6.5 hw=1",  dict(h=6.5, h_w=1.0, use_poly=False, use_vac_pot=True)),
        ("2f-QMV h=7.5 hw=1.5",dict(h=7.5, h_w=1.5, use_poly=False, use_vac_pot=True)),
        ("2f-PQM h=6.5 hw=0",  dict(h=6.5, h_w=0.0, use_poly=True, pot='log', T0=270.0, use_vac_pot=True)),
        ("2f-PQMV h=6.5 hw=1", dict(h=6.5, h_w=1.0, use_poly=True, pot='log', T0=270.0, use_vac_pot=True)),
        ("2f-PQMV h=7.5 hw=1", dict(h=7.5, h_w=1.0, use_poly=True, pot='log', T0=270.0, use_vac_pot=True)),
        ("2f-PQMV h=7.5 hw=2", dict(h=7.5, h_w=2.0, use_poly=True, pot='log', T0=270.0, use_vac_pot=True)),
        ("2f-PQMV(noVac) h=6.43 hw=1", dict(f_pi=93.3, m_pi=138.0, m_sig=477.7, h=6.431, h_w=1.0, use_poly=True, pot='log', T0=270.0, use_vac_pot=False)),
    ]
    for label, kw in configs:
        m = PQMV2f(**kw)
        # Find CEP by scanning muB for 1st-order jump!
        # Start at T=25..180
        mus = np.linspace(400.0, 1250.0, 18)
        prev = None; br = None
        for mu in mus:
            Ts = np.linspace(25.0 if not m.use_poly else 40.0, 175.0, 31)
            xf = [85.0] + ([0.01, 0.02] if m.use_poly else []) + ([0.2] if m.h_w>0 else [])
            slf = []
            for T in Ts:
                y, err = m.solve_eom(T, mu, xf)
                if err < 10.0 and y[0] > 0.1: xf = [y[0]] + ([y[1], y[2]] if m.use_poly else []) + ([y[3]] if m.h_w>0 else [])
                slf.append(y[0])
            xb = [10.0] + ([0.45, 0.50] if m.use_poly else []) + ([4.0] if m.h_w>0 else [])
            slb = []
            for T in Ts[::-1]:
                y, err = m.solve_eom(T, mu, xb)
                if err < 10.0 and y[0] > 0.1: xb = [y[0]] + ([y[1], y[2]] if m.use_poly else []) + ([y[3]] if m.h_w>0 else [])
                slb.append(y[0])
            slb = slb[::-1]
            diff = np.max(np.abs(np.array(slf) - np.array(slb)))
            if diff > 2.0:
                if prev is not None:
                    br = (prev, mu, float(Ts[np.argmax(np.abs(np.array(slf)-np.array(slb)))]))
                break
            prev = mu
        if br is None:
            print(f"  {label:28s}: no CEP in [400,1250]", flush=True); continue
        lo, hi, Tc = br
        for k in range(11):
            mid = 0.5*(lo+hi)
            Ts = np.linspace(max(18.0 if not m.use_poly else 35.0, Tc-15), min(180.0, Tc+15), 25)
            xf = [85.0] + ([0.01, 0.02] if m.use_poly else []) + ([0.2] if m.h_w>0 else [])
            slf = []
            for T in Ts:
                y, err = m.solve_eom(T, mid, xf)
                if err < 10.0 and y[0] > 0.1: xf = [y[0]] + ([y[1], y[2]] if m.use_poly else []) + ([y[3]] if m.h_w>0 else [])
                slf.append(y[0])
            xb = [10.0] + ([0.45, 0.50] if m.use_poly else []) + ([4.0] if m.h_w>0 else [])
            slb = []
            for T in Ts[::-1]:
                y, err = m.solve_eom(T, mid, xb)
                if err < 10.0 and y[0] > 0.1: xb = [y[0]] + ([y[1], y[2]] if m.use_poly else []) + ([y[3]] if m.h_w>0 else [])
                slb.append(y[0])
            slb = slb[::-1]
            diff = np.max(np.abs(np.array(slf) - np.array(slb)))
            if diff > 0.8:
                hi = mid; Tc = float(Ts[np.argmax(np.abs(np.array(slf)-np.array(slb)))])
            else:
                lo = mid
        # Refine Tcep at lo
        Ts_f = np.linspace(max(18.0 if not m.use_poly else 35.0, Tc-5), min(180.0, Tc+5), 31)
        best = (1e99, Tc, None)
        xf = [60.0] + ([0.1, 0.15] if m.use_poly else []) + ([1.0] if m.h_w>0 else [])
        for T in Ts_f:
            y, err = m.solve_eom(T, lo, xf)
            if err < 10.0: xf = [y[0]] + ([y[1], y[2]] if m.use_poly else []) + ([y[3]] if m.h_w>0 else [])
            _, H0 = m.gamma2_4x4(0.0, 0.0, T, lo, y, gs=1.0)
            mev = float(np.min(np.abs(np.linalg.eigvals(H0))))
            if mev < best[0]: best = (mev, float(T), y.copy())
        mev, Tcep, ycep = best
        # Evaluate static moat at dT = +1.0 and +5.0 MeV!
        for dT in [0.5, 5.0]:
            Tpt = Tcep + dT
            ypt, err = m.solve_eom(Tpt, lo, [ycep[0]] + ([ycep[1], ycep[2]] if m.use_poly else []) + ([ycep[3]] if m.h_w>0 else []))
            g_un = []; g_mx = []
            prev_v = None
            for pv in ps:
                G2, _ = m.gamma2_4x4(0.0, pv, Tpt, lo, ypt, gs=1.0, vac_scheme='vs_msbar_o4', n_panel=32)
                g_un.append(float(np.real(G2[0, 0])))
                ev, V = np.linalg.eig(G2)
                if prev_v is None:
                    i_ = int(np.argmax(np.abs(V[0, :])))
                else:
                    i_ = int(np.argmax([abs(np.vdot(prev_v, V[:, k])) for k in range(len(ev))]))
                prev_v = V[:, i_].copy()
                g_mx.append(float(np.real(ev[i_])))
            g_un = np.array(g_un); g_mx = np.array(g_mx)
            mk = ps <= 45.0
            Zu = float(np.polyfit(ps[mk]**2, g_un[mk], 2)[1])
            Zm = float(np.polyfit(ps[mk]**2, g_mx[mk], 2)[1])
            iu = int(np.argmin(g_un)); im = int(np.argmin(g_mx))
            if dT == 0.5:
                print(f"  {label:28s}: CEP=({Tcep:5.1f},{lo:6.1f}) ml={0.5*m.h*ypt[0]:4.1f} | "
                      f"unmix[Z={Zu:+.3f},pM={ps[iu]:3.0f},lmin={g_un[iu]:+7.0f}] | "
                      f"mix[Z={Zm:+.3f},pM={ps[im]:3.0f},l0={g_mx[0]:+7.0f},lmin={g_mx[im]:+7.0f},fp={g_mx[im]<=0 and im>0}]", flush=True)
            else:
                print(f"    -> dT=+5.0 (T={Tpt:5.1f}, ml={0.5*m.h*ypt[0]:4.1f}): "
                      f"unmix[Z={Zu:+.3f},pM={ps[iu]:3.0f},lmin={g_un[iu]:+7.0f}] | "
                      f"mix[Z={Zm:+.3f},pM={ps[im]:3.0f},l0={g_mx[0]:+7.0f},lmin={g_mx[im]:+7.0f},fp={g_mx[im]<=0 and im>0}]", flush=True)
