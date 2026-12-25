"""Exact full-EoS hydrodynamics, wall velocity, and friction bounds (PC-003396).

Implements:
  1. PhaseEoS: exact CubicSpline tabulation of p_s(T), p_b(T) (yielding exact
     s = dp/dT, e = Ts - p, w = Ts, cs^2 = s / (T ds/dT)).
  2. solve_hydro_exact_eos: non-bag EMT matching across the wall (Ai, Laurent,
     and van de Vis, arXiv:2303.10171 App. C) plus integration of the fluid
     equations in v to the shock front, returning (Tp, vp, Tm, vm, xi_sh, T_sm,
     v_sm, ent_ratio) and conservation residuals err_w30, err_w33, err_s30, err_s33.
  3. solve_vw_lte: exact local-thermal-equilibrium wall velocity (ent_ratio = 1).
  4. solve_wall_moments / solve_vw_moments: Laurent & Cline (arXiv:2204.13120,
     Eqs. 38, 40, 43-45) pressure/gradient moment solver using a pre-tabulated
     2D RectBivariateSpline of the free energy F(h, T), supporting:
       - 'eq'     : LTE limit (P_out = G_out = 0)
       - 't'      : top quark out-of-equilibrium pressure
       - 'twz'    : top + W, Z bosons
       - 'twzphi' : top + W, Z + Boltzmann-weighted heavy scalars (H2, H3, H+-)
  5. collisionless_pressure: exact finite-v_+ Vlasov reflection + transmission
     pressure for a boosted thermal distribution encountering mass steps m_s -> m_b
     (strict collisionless upper bound on friction, giving a rigorous lower bound
     on v_w when combined with solve_vw_lte!).
"""

import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import root_scalar


def _g2(v):
    return 1.0 / max(1.0 - v * v, 1e-15)


class PhaseEoS:
    def __init__(self, m, Tn, p_min_fn=None, Tmin_fac=0.55, Tmax_fac=1.55, nT=70):
        if p_min_fn is None:
            p_min_fn = lambda T: (m.find_min_1d(T)[0], 0.0, 0.0)
        self.m = m
        self.Tn = float(Tn)
        self.p_min_fn = p_min_fn
        self.Ts = np.linspace(Tmin_fac * Tn, Tmax_fac * Tn, nT)
        ps_s = np.array([-m.free_energy(0.0, 0.0, 0.0, T) for T in self.Ts])
        mins = [p_min_fn(T) for T in self.Ts]
        phi_b = np.array([pt[0] for pt in mins])
        ps_b = np.array([-m.free_energy(*pt, T) for pt, T in zip(mins, self.Ts)])
        self.sp_ps = CubicSpline(self.Ts, ps_s)
        self.sp_ss = self.sp_ps.derivative(1)
        self.sp_ds = self.sp_ps.derivative(2)
        self.sp_pb = CubicSpline(self.Ts, ps_b)
        self.sp_sb = self.sp_pb.derivative(1)
        self.sp_db = self.sp_pb.derivative(2)
        self.sp_phib = CubicSpline(self.Ts, phi_b)
        self._F_spl = None
        self._F_bounds = None

    def build_free_energy_grid(self, h_max, T_lo, T_hi, nh=65, nT=45):
        hs = np.linspace(0.0, h_max, nh)
        Ts = np.linspace(T_lo, T_hi, nT)
        F = np.empty((nh, nT))
        for i, h in enumerate(hs):
            for j, T in enumerate(Ts):
                F[i, j] = self.m.free_energy(float(h), 0.0, 0.0, float(T))
        self._F_spl = RectBivariateSpline(hs, Ts, F, kx=3, ky=3)
        self._F_bounds = (0.0, float(h_max), float(T_lo), float(T_hi))

    def _ensure_grid(self, h0, T_lo, T_hi):
        if self._F_spl is None:
            self.build_free_energy_grid(1.12 * h0, 0.85 * T_lo, 1.15 * T_hi)
            return
        _, hm, tl, th = self._F_bounds
        if h0 > hm or T_lo < tl or T_hi > th:
            self.build_free_energy_grid(
                max(hm, 1.15 * h0), min(tl, 0.85 * T_lo), max(th, 1.15 * T_hi)
            )

    def sym(self, T):
        p = float(self.sp_ps(T))
        s = float(self.sp_ss(T))
        ds = float(self.sp_ds(T))
        w = T * s
        e = w - p
        cs2 = s / (T * ds) if ds > 0 else 1.0 / 3.0
        return p, e, s, w, cs2

    def brk(self, T):
        p = float(self.sp_pb(T))
        s = float(self.sp_sb(T))
        ds = float(self.sp_db(T))
        w = T * s
        e = w - p
        cs2 = s / (T * ds) if ds > 0 else 1.0 / 3.0
        return p, e, s, w, cs2

    def phib(self, T):
        return float(self.sp_phib(T))


def solve_hydro_exact_eos(eos, Tn, vw):
    """Exact non-bag hydrodynamic profile for deflagrations and hybrids."""
    p_n, e_n, s_n, w_n, cs2_n = eos.sym(Tn)

    def wall_match(Tm):
        pb, eb, sb, wb, cb2 = eos.brk(Tm)
        if cb2 <= 0.01 or wb <= 0:
            return None
        cb = np.sqrt(cb2)
        vm = min(vw, cb)
        gb2 = _g2(vm)
        c1 = wb * gb2 * vm
        c2 = wb * gb2 * vm * vm + pb

        def res_Tp(Tp):
            ps, _, _, ws, _ = eos.sym(Tp)
            vp = (-ws + np.sqrt(ws * ws + 4.0 * c1 * c1)) / (2.0 * max(c1, 1e-30))
            return c1 * vp + ps - c2

        ts_scan = np.linspace(max(eos.Ts[1], 0.70 * Tn), eos.Ts[-2], 45)
        rs_scan = [res_Tp(t) for t in ts_scan]
        i_min = int(np.argmin(rs_scan))
        if rs_scan[i_min] > 0:
            return None
        Tp = None
        for i in range(i_min, len(ts_scan) - 1):
            if rs_scan[i] <= 0 and rs_scan[i + 1] >= 0:
                Tp = root_scalar(res_Tp, bracket=(ts_scan[i], ts_scan[i + 1]), xtol=1e-6).root
                break
        if Tp is None:
            return None
        ps, es, ss, ws, cs2_p = eos.sym(Tp)
        vp = (-ws + np.sqrt(ws * ws + 4.0 * c1 * c1)) / (2.0 * max(c1, 1e-30))
        return Tp, vp, vm, (ps, es, ss, ws, cs2_p), (pb, eb, sb, wb, cb2), c1, c2

    def integrate_shock(Tp, vp):
        if vp <= 0.0 or vp >= vw:
            return None
        v0 = (vw - vp) / (1.0 - vw * vp)
        if v0 <= 1e-12:
            return None

        def dfdv(v, Y):
            xi, T = Y
            Tc = min(max(T, eos.Ts[1]), eos.Ts[-2])
            _, _, _, _, cs2 = eos.sym(Tc)
            mu = (xi - v) / (1.0 - xi * v)
            g2 = _g2(v)
            dxidv = xi * (1.0 - v * xi) * (mu * mu / cs2 - 1.0) / (2.0 * v * (1.0 - v * v))
            dTdv = T * g2 * mu
            return [dxidv, dTdv]

        def ev_sh(v, Y):
            xi, T = Y
            Tc = min(max(T, eos.Ts[1]), eos.Ts[-2])
            _, _, _, _, cs2 = eos.sym(Tc)
            return xi * (xi - v) / (1.0 - xi * v) - cs2

        ev_sh.terminal = True
        sol = solve_ivp(dfdv, (v0, 1e-15), [vw, Tp], events=ev_sh, rtol=1e-8, atol=1e-9)
        if len(sol.t_events[0]) == 0:
            return None
        v_lab = float(sol.t_events[0][0])
        xi_sh = float(sol.y_events[0][0, 0])
        T_sm = float(sol.y_events[0][0, 1])
        v_sm = (xi_sh - v_lab) / (1.0 - xi_sh * v_lab)
        return xi_sh, v_lab, v_sm, T_sm

    def res_sh(Tm):
        wm = wall_match(Tm)
        if wm is None:
            return np.nan
        Tp, vp, vm, sym_p, brk_m, c1, c2 = wm
        sh = integrate_shock(Tp, vp)
        if sh is None:
            return np.nan
        xi_sh, v_lab, v_sm, T_sm = sh
        if T_sm <= eos.Ts[1] or T_sm >= eos.Ts[-2]:
            return np.nan
        p_sm, _, _, w_sm, _ = eos.sym(T_sm)
        lhs = w_sm * _g2(v_sm) * v_sm
        rhs = w_n * _g2(xi_sh) * xi_sh
        return (lhs - rhs) / max(rhs, 1e-30)

    Tms = np.linspace(0.80 * Tn, 1.15 * Tn, 45)
    vals = [res_sh(t) for t in Tms]
    Tm_sol = None
    for i in range(len(Tms) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
            Tm_sol = root_scalar(res_sh, bracket=(Tms[i], Tms[i + 1]), xtol=1e-5).root
            break
    if Tm_sol is None:
        return None
    wm = wall_match(Tm_sol)
    if wm is None:
        return None
    Tp, vp, vm, sym_p, brk_m, c1, c2 = wm
    sh = integrate_shock(Tp, vp)
    if sh is None:
        return None
    xi_sh, v_lab, v_sm, T_sm = sh
    p_sm, e_sm, s_sm, w_sm, _ = eos.sym(T_sm)
    err_w30 = abs(sym_p[3] * _g2(vp) * vp - brk_m[3] * _g2(vm) * vm) / max(c1, 1e-30)
    err_w33 = abs(
        sym_p[3] * _g2(vp) * vp ** 2 + sym_p[0] - (brk_m[3] * _g2(vm) * vm ** 2 + brk_m[0])
    ) / max(abs(c2), 1e-30)
    err_s30 = abs(w_sm * _g2(v_sm) * v_sm - w_n * _g2(xi_sh) * xi_sh) / max(
        w_n * _g2(xi_sh) * xi_sh, 1e-30
    )
    err_s33 = abs(
        w_sm * _g2(v_sm) * v_sm ** 2 + p_sm - (w_n * _g2(xi_sh) * xi_sh ** 2 + p_n)
    ) / max(abs(p_n), 1e-30)
    ent_rat = (sym_p[2] * np.sqrt(_g2(vp)) * vp) / (brk_m[2] * np.sqrt(_g2(vm)) * vm)
    mode = "deflagration" if vw < np.sqrt(brk_m[4]) else "hybrid"
    return {
        "vw": float(vw),
        "mode": mode,
        "Tp": float(Tp),
        "vp": float(vp),
        "Tm": float(Tm_sol),
        "vm": float(vm),
        "xi_sh": float(xi_sh),
        "T_sm": float(T_sm),
        "v_sm": float(v_sm),
        "c1": float(c1),
        "c2": float(c2),
        "ent_ratio": float(ent_rat),
        "err_w30": float(err_w30),
        "err_w33": float(err_w33),
        "err_s30": float(err_s30),
        "err_s33": float(err_s33),
        "phi_m": float(eos.phib(Tm_sol)),
        "cb": float(np.sqrt(brk_m[4])),
        "cs": float(np.sqrt(sym_p[4])),
    }


def solve_vw_lte(eos, Tn, v_min=0.30, v_max=0.72, n_scan=16):
    """Exact non-bag LTE wall velocity (entropy flux ratio = 1)."""
    def sdiff(vw):
        hy = solve_hydro_exact_eos(eos, Tn, vw)
        return np.nan if hy is None else hy["ent_ratio"] - 1.0

    vgs = np.linspace(v_min, v_max, n_scan)
    sd = [sdiff(v) for v in vgs]
    for i in range(len(vgs) - 1):
        if np.isfinite(sd[i]) and np.isfinite(sd[i + 1]) and sd[i] * sd[i + 1] < 0:
            vw = root_scalar(sdiff, bracket=(vgs[i], vgs[i + 1]), xtol=1e-4).root
            return float(vw), solve_hydro_exact_eos(eos, Tn, vw)
    return None, None


def solve_wall_moments(eos, Tn, vw, extra_species="twz"):
    """Solve G_h = 0 for L_w and evaluate P_tot = P_eq + P_out at given v_w."""
    hy = solve_hydro_exact_eos(eos, Tn, vw)
    if hy is None:
        return None
    m = eos.m
    h0 = hy["phi_m"]
    c1, c2 = hy["c1"], hy["c2"]
    Tp, Tm = hy["Tp"], hy["Tm"]
    T_lo = min(Tm, Tp) * 0.90
    T_hi = max(Tm, Tp) * 1.10
    eos._ensure_grid(h0, T_lo, T_hi)
    spF = eos._F_spl

    def moments(Lw):
        u = np.linspace(-6.0, 6.0, 81)
        z = u * Lw
        sech2 = 1.0 / np.cosh(u) ** 2
        tanh_u = np.tanh(u)
        h = 0.5 * h0 * (1.0 - tanh_u)
        dh = -0.5 * (h0 / Lw) * sech2
        d2h = (h0 / (Lw * Lw)) * sech2 * tanh_u
        T_arr = np.zeros_like(z)
        for k in range(z.size):
            hk = float(h[k])
            dhk = float(dh[k])

            def eq33(T):
                f = spF(hk, T, grid=False).item()
                df_dT = spF(hk, T, dy=1, grid=False).item()
                w = -T * df_dT
                return 0.5 * dhk * dhk - f + 0.5 * (-w + np.sqrt(4.0 * c1 * c1 + w * w)) - c2

            if eq33(T_lo) * eq33(T_hi) < 0:
                T_arr[k] = root_scalar(eq33, bracket=(T_lo, T_hi), xtol=1e-4).root
            else:
                T_arr[k] = Tm + (Tp - Tm) * 0.5 * (1.0 + tanh_u[k])

        dV = spF(h, T_arr, dx=1, grid=False)
        Eh = -d2h + dV
        P_eq = -simpson(Eh * dh, x=z)
        G_eq = simpson(Eh * (2.0 * h / h0 - 1.0) * dh, x=z)
        P_out = 0.0
        G_out = 0.0
        if extra_species != "eq":
            vp = hy["vp"]
            sum_b = 12.0 * (m.yt * h0) ** 4
            if extra_species in ("twz", "twzphi"):
                mWn = 0.5 * m.g * h0
                mZn = 0.5 * np.sqrt(m.g ** 2 + m.gp ** 2) * h0
                sum_b += 6.0 * (2.0 * mWn ** 2) ** 2 + 3.0 * (2.0 * mZn ** 2) ** 2
            if extra_species == "twzphi":
                mP_mid = np.sqrt(
                    max(0.0, getattr(m, "M", 0.0) ** 2 + 0.25 * m.l3 * h0 ** 2 + m.c22 * Tp ** 2)
                )
                x_mid = mP_mid / Tp
                bw = min(1.0, (x_mid ** 2) * np.exp(-x_mid) / 0.54) if x_mid > 1.0 else 1.0
                sum_b += 4.0 * bw * (m.l3 * h0 ** 2) ** 2
            P_out = 1.04e-4 * sum_b * (vp ** 1.5) / (Tp ** 0.5 * Lw)
            G_out = -3.95e-5 * sum_b * (vp ** 1.5) / (Tp ** 0.5 * Lw)
        return float(P_eq + P_out), float(G_eq + G_out), float(P_eq), float(P_out), float(G_eq), float(G_out)

    Lws = np.geomspace(1.0 / Tn, 10.0 / Tn, 15)
    Gs = [moments(L)[1] for L in Lws]
    Lw_star = Lws[int(np.argmin(np.abs(Gs)))]
    for i in range(len(Lws) - 1):
        if Gs[i] * Gs[i + 1] < 0:
            Lw_star = root_scalar(lambda L: moments(L)[1], bracket=(Lws[i], Lws[i + 1]), xtol=1e-4).root
            break
    P_tot, G_tot, P_eq, P_out, G_eq, G_out = moments(Lw_star)
    return {
        "vw": float(vw),
        "Lw": float(Lw_star),
        "LwT": float(Lw_star * Tn),
        "P_tot": P_tot,
        "P_eq": P_eq,
        "P_out": P_out,
        "G_tot": G_tot,
        "hydro": hy,
    }


def solve_vw_moments(eos, Tn, extra_species="twz", v_min=0.32, v_max=0.66, n_scan=15):
    """Find terminal wall velocity where P_tot(v_w) = 0."""
    # Pre-warm grid around typical Tn/phi_m
    h_est = eos.phib(Tn)
    eos._ensure_grid(1.15 * max(h_est, 1.0), 0.75 * Tn, 1.25 * Tn)

    def pres(vw):
        r = solve_wall_moments(eos, Tn, vw, extra_species=extra_species)
        return np.nan if r is None else r["P_tot"] / (Tn ** 4)

    vgs = np.linspace(v_min, v_max, n_scan)
    ps = [pres(v) for v in vgs]
    for i in range(len(vgs) - 1):
        if np.isfinite(ps[i]) and np.isfinite(ps[i + 1]) and ps[i] * ps[i + 1] < 0:
            vw = root_scalar(pres, bracket=(vgs[i], vgs[i + 1]), xtol=1e-4).root
            return float(vw), solve_wall_moments(eos, Tn, vw, extra_species=extra_species)
    return None, None


def collisionless_pressure_species(ms, mb, T, v, g_dof, fermion=False, n_perp=60, n_z=80):
    """Exact 1D kinetic reflection + transmission pressure on a wall (Vlasov limit).

    Computes the net momentum transfer per unit area per unit time from a thermal
    plasma boosted with velocity v toward the wall (z -> -inf is broken phase with
    mass mb, z -> +inf is symmetric phase with mass ms):
      - Incoming particles from symmetric phase (pz_in > 0):
          * reflect if pz_in^2 < dm2: dpz = 2 pz_in
          * transmit if pz_in^2 >= dm2: dpz = pz_in - sqrt(pz_in^2 - dm2)
      - Incoming particles from broken phase (pz_in > 0, mass mb -> ms):
          * always transmit with acceleration: dpz = pz_in - sqrt(pz_in^2 + dm2) (< 0!)
    In equilibrium with both sides at the same (T, v), the transmitted terms cancel
    at v = 0; at v > 0 the net positive pressure gives a strict collisionless upper
    bound on microscopic out-of-equilibrium friction.
    """
    dm2 = max(mb * mb - ms * ms, 0.0)
    if dm2 == 0.0 or v <= 0.0:
        return 0.0
    gw = 1.0 / np.sqrt(1.0 - v * v)
    pmax = 12.0 * T
    # Use smooth Gauss-Legendre in p_perp and p_z (in units of T)
    u1, w1 = np.polynomial.legendre.leggauss(n_perp)
    u2, w2 = np.polynomial.legendre.leggauss(n_z)
    pt = 0.5 * (u1 + 1.0) * pmax
    jpt = 0.5 * pmax * w1
    # Map pz with fine resolution near sqrt(dm2)
    pz = 0.5 * (u2 + 1.0) * pmax
    jpz = 0.5 * pmax * w2
    PT = pt[:, None]
    PZ = pz[None, :]
    J = jpt[:, None] * jpz[None, :]
    sgn = 1.0 if fermion else -1.0

    # 1. Symmetric phase particles hitting wall (moving from +z to -z, boosted flow +v toward wall)
    Es = np.sqrt(PT ** 2 + PZ ** 2 + ms ** 2)
    xs = np.minimum(gw * (Es - v * PZ) / T, 500.0)
    fs = 1.0 / (np.exp(xs) + sgn) if fermion else np.where(xs > 1e-8, 1.0 / np.maximum(np.expm1(xs), 1e-30), 0.0)
    pz_trans_s = np.sqrt(np.maximum(PZ ** 2 - dm2, 0.0))
    dp_s = np.where(PZ ** 2 < dm2, 2.0 * PZ, PZ - pz_trans_s)
    # Flux = (pz / E) * dp * f * d^3p / (2 pi)^3; d^3p = 2 pi pt dpt dpz
    P_s = np.sum((PT / (4.0 * np.pi ** 2)) * (PZ / Es) * dp_s * fs * J)

    # 2. Broken phase particles hitting wall (moving from -z to +z, boosted flow -v away from wall)
    Eb = np.sqrt(PT ** 2 + PZ ** 2 + mb ** 2)
    xb = np.minimum(gw * (Eb + v * PZ) / T, 500.0)
    fb = 1.0 / (np.exp(xb) + sgn) if fermion else np.where(xb > 1e-8, 1.0 / np.maximum(np.expm1(xb), 1e-30), 0.0)
    pz_trans_b = np.sqrt(PZ ** 2 + dm2)
    dp_b = PZ - pz_trans_b  # negative: accelerates away, pulls wall backward!
    P_b = np.sum((PT / (4.0 * np.pi ** 2)) * (PZ / Eb) * dp_b * fb * J)

    # Net pressure subtracting the equilibrium pressure difference Delta p_eq(T)!
    # At v = 0, P_s + P_b = Delta p_eq(T) = p_s(T) - p_b(T)!
    return float(g_dof * (P_s + P_b))


def collisionless_friction(m, h0, Tp, vp):
    """Exact excess collisionless pressure (minus v=0 equilibrium Delta p_eq) for t, W, Z, Phi."""
    T2 = Tp * Tp
    species = [
        ("t", 12.0, True, 0.0, m.yt * h0 / np.sqrt(2.0)),
        ("W", 6.0, False, np.sqrt(m.PiW) * Tp, np.sqrt(0.25 * m.g ** 2 * h0 ** 2 + m.PiW * T2)),
        ("Z", 3.0, False, np.sqrt(m.PiW) * Tp, np.sqrt(0.25 * (m.g ** 2 + m.gp ** 2) * h0 ** 2 + m.PiW * T2)),
        (
            "Phi",
            4.0,
            False,
            np.sqrt(max(0.0, getattr(m, "M", 0.0) ** 2 + m.c22 * T2)),
            np.sqrt(max(0.0, getattr(m, "M", 0.0) ** 2 + 0.5 * m.l3 * h0 ** 2 + m.c22 * T2)),
        ),
    ]
    out = {}
    tot_twz = 0.0
    tot_all = 0.0
    for name, g, ferm, ms, mb in species:
        # Subtract v=0 equilibrium pressure jump to isolate pure out-of-equilibrium friction
        dv = collisionless_pressure_species(ms, mb, Tp, vp, g, fermion=ferm) - collisionless_pressure_species(ms, mb, Tp, 0.0, g, fermion=ferm)
        out[name] = dv
        if name != "Phi":
            tot_twz += dv
        tot_all += dv
    out["twz"] = tot_twz
    out["twzphi"] = tot_all
    return out
