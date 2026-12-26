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
