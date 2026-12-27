"""Exact piecewise relativistic Cowling l=2 mode & tidal-overlap solver
for barotropic hybrid stars with a sharp first-order density discontinuity
(Counsell, Gittins, Andersson & Tews 2025, arXiv:2504.06181 Eqs. 4-6).

Uses two-sided shooting from r0 -> R_pt and r_surf -> R_pt with exact
slow-conversion junction conditions [xi^r] = 0 and [Delta p] = 0 at R_pt.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from eos import KM_TO_S
from tov_pert import StarBackground, _eval_bg


def solve_gr_cowling_mode(
    star: StarBackground,
    f_lo_hz: float,
    f_hi_hz: float,
    n_scan: int = 12,
    dr_surf: float = 1e-3,
    rtol: float = 1e-8,
    ell: int = 2,
) -> list[dict]:
    """Find all relativistic Cowling l=2 modes in [f_lo_hz, f_hi_hz] for a
    two-segment hybrid star (quark core + hadronic envelope) or smooth star.

    Returns a list of dicts with:
      f_hz, omega, Q_Cow (Counsell et al. Eqs. 4-5),
      dPhi_orb_eq (Counsell et al. Eq. 6 orbital shift for equal-mass q=1),
      dphi_GW_eq (2 * dPhi_orb_eq, GW phase shift for one star in q=1 binary).
    """
    if len(star.segments) < 2:
        raise ValueError("Expected a hybrid star with a phase transition segment.")
    # Support 2 segments (quark + hadron) or 3 segments (quark + polytrope + SLy4)
    # Find the phase-transition boundary where side changes from "plus" to "minus".
    pt_idx = None
    for i in range(len(star.segments) - 1):
        if star.segments[i][2] != star.segments[i + 1][2]:
            pt_idx = i
            break
    if pt_idx is None:
        raise ValueError("No phase-transition side change found in star.segments.")

    segs_in = star.segments[: pt_idx + 1]
    segs_out = star.segments[pt_idx + 1 :]
    r0 = segs_in[0][0]
    R_pt = segs_in[-1][1]
    R = segs_out[-1][1]
    r_surf = R - dr_surf

    def rhs(r: float, y: np.ndarray, seg, w2: float) -> list[float]:
        W, Vp = y
        m, nu, p, eps, _, e_lam, nu_p, _, _, _ = _eval_bg(seg, r, star.eos)
        cs2 = max(star.eos.cs2_of_p(p, side=seg[2]), 1e-8)
        e_lh = np.sqrt(e_lam)
        e_nu = np.exp(nu)
        dW = (0.5 * nu_p / cs2) * W + e_lh * (ell * (ell + 1) - w2 * r * r / (e_nu * cs2)) * Vp
        dV = nu_p * Vp + e_lh * W / (r * r)
        return [dW, dV]

    def match_det(w: float, return_prof: bool = False):
        w2 = w * w
        # Integrate outward from center r0 -> R_pt across segs_in
        y_in = np.array([r0 ** (ell + 1), r0**ell / ell], dtype=float)
        sols_in = []
        for seg in segs_in:
            ra, rb = seg[0], seg[1]
            s = solve_ivp(
                lambda r, yy, sg=seg: rhs(r, yy, sg, w2),
                (ra, rb),
                y_in,
                method="RK45",
                dense_output=return_prof,
                rtol=rtol,
                atol=rtol * 1e-2,
            )
            sols_in.append((seg, ra, rb, s))
            y_in = s.y[:, -1].copy()

        # Integrate inward from r_surf -> R_pt across reversed segs_out
        seg_top = segs_out[-1]
        _, nu_s, _, _, _, e_lam_s, nu_p_s, _, _, _ = _eval_bg(seg_top, r_surf, star.eos)
        W_s = 1.0
        Vp_s = 0.5 * nu_p_s * np.exp(nu_s - 0.5 * np.log(e_lam_s)) * W_s / (w2 * r_surf**2)
        y_out = np.array([W_s, Vp_s], dtype=float)
        sols_out = []
        for idx in range(len(segs_out) - 1, -1, -1):
            seg = segs_out[idx]
            rb_eff = r_surf if idx == len(segs_out) - 1 else seg[1]
            ra_eff = seg[0]
            s = solve_ivp(
                lambda r, yy, sg=seg: rhs(r, yy, sg, w2),
                (rb_eff, ra_eff),
                y_out,
                method="RK45",
                dense_output=return_prof,
                rtol=rtol,
                atol=rtol * 1e-2,
            )
            sols_out.append((seg, ra_eff, rb_eff, s))
            y_out = s.y[:, -1].copy()

        W_in, V_in = y_in
        W_out, V_out = y_out
        # Exact slow-conversion junction conditions [W] = 0, [Delta p] = 0 at R_pt
        _, nu_p_v, p_t, eps_in, _, e_lam_p, nu_p_pt, _, _, _ = _eval_bg(segs_in[-1], R_pt, star.eos)
        _, _, _, eps_out, _, _, _, _, _, _ = _eval_bg(segs_out[0], R_pt, star.eos)
        rat = (eps_in + p_t) / (eps_out + p_t)
        c_shift = 0.5 * nu_p_pt * np.exp(nu_p_v - 0.5 * np.log(e_lam_p)) * W_in / (w2 * R_pt * R_pt)
        V_in_j = rat * V_in + (1.0 - rat) * c_shift

        det = (W_in * V_out - V_in_j * W_out) / (np.hypot(W_in, V_in_j) * np.hypot(W_out, V_out))
        if not return_prof:
            return float(det)

        c_out = W_in / W_out
        Q_num = 0.0
        A2_den = 0.0
        all_pieces = [(seg, ra, rb, s, 1.0) for (seg, ra, rb, s) in sols_in] + [
            (seg, ra, rb, s, c_out) for (seg, ra, rb, s) in reversed(sols_out)
        ]
        for seg, ra, rb, sol, sc in all_pieces:
            rg = np.unique(np.concatenate([sol.t, np.linspace(ra, rb, 350)]))
            rg = rg[(rg >= ra) & (rg <= rb)]
            yg = sc * sol.sol(rg)
            qa = np.zeros_like(rg)
            aa = np.zeros_like(rg)
            for i, r in enumerate(rg):
                _, nu, p, eps, _, e_lam, _, _, _, _ = _eval_bg(seg, float(r), star.eos)
                W_paper = yg[0, i] / (r * np.sqrt(e_lam))
                V_paper = yg[1, i]
                e_lh = np.sqrt(e_lam)
                e_nh = np.exp(0.5 * nu)
                qa[i] = ell * (e_nh * e_lh) * (eps + p) * (r**ell) * (W_paper + (ell + 1) * V_paper)
                aa[i] = (e_lh / e_nh) * (eps + p) * (e_lam * W_paper**2 + ell * (ell + 1) * V_paper**2)
            Q_num += float(np.trapezoid(qa, rg))
            A2_den += float(np.trapezoid(aa, rg))

        Q_tilde = (Q_num / (star.M * star.R**ell)) / np.sqrt(A2_den / (star.M * star.R**2))
        return float(det), float(Q_tilde)

    ws = 2.0 * np.pi * np.linspace(f_lo_hz, f_hi_hz, n_scan) * KM_TO_S
    vals = [match_det(float(w)) for w in ws]
    roots = []
    for i in range(len(ws) - 1):
        if vals[i] * vals[i + 1] < 0.0:
            wr = brentq(match_det, float(ws[i]), float(ws[i + 1]), xtol=1e-10 * ws[i], rtol=1e-10)
            _, Qt = match_det(float(wr), return_prof=True)
            f_hz = float(wr / (2.0 * np.pi * KM_TO_S))
            dPhi_orb = float(-(5.0 * np.pi**2 / 2048.0) * (star.R / star.M) ** 5 * (star.M / (star.R**3 * wr**2)) * Qt**2)
            roots.append(
                {
                    "f_hz": f_hz,
                    "omega": float(wr),
                    "Q_Cow": float(Qt),
                    "dPhi_orb_eq": dPhi_orb,
                    "dphi_GW_eq": float(2.0 * dPhi_orb),
                }
            )
    return roots


def verify_cowling_smooth_tanh(
    eos_sharp,
    pc: float,
    fracs: tuple[float, ...] = (3e-2, 1e-2, 3e-3, 1e-3),
    f_bracket_hz: tuple[float, float] = (820.0, 890.0),
) -> list[dict]:
    """Independent unsplit verification of the piecewise Cowling jump conditions:
    smooths the equilibrium energy density across p_t with width frac*p_t while
    keeping the adiabatic sound speed finite (slow conversion), and integrates
    the non-barotropic relativistic Cowling ODEs continuously with Radau (no
    explicit jump conditions).
    """
    p_t = eos_sharp.p_t
    e_lo = eos_sharp.eps_of_p(p_t, side="minus")
    e_hi = eos_sharp.eps_of_p(p_t, side="plus")
    c2_lo = eos_sharp.cs2_of_p(p_t, side="minus")
    c2_hi = eos_sharp.cs2_of_p(p_t, side="plus")
    out = []
    for frac in fracs:
        dpw = frac * p_t

        def ev_eos(p: float):
            x = (p - p_t) / dpw
            if x < -18.0:
                e = eos_sharp.eps_of_p(p, side="minus")
                c2 = eos_sharp.cs2_of_p(p, side="minus")
                return float(e), float(1.0 / c2), float(c2)
            if x > 18.0:
                e = eos_sharp.eps_of_p(p, side="plus")
                c2 = eos_sharp.cs2_of_p(p, side="plus")
                return float(e), float(1.0 / c2), float(c2)
            if p <= p_t:
                em = eos_sharp.eps_of_p(p, side="minus")
                c2m = eos_sharp.cs2_of_p(p, side="minus")
                ep = e_hi + (p - p_t) / c2_hi
                c2p = c2_hi
            else:
                em = e_lo + (p - p_t) / c2_lo
                c2m = c2_lo
                ep = eos_sharp.eps_of_p(p, side="plus")
                c2p = eos_sharp.cs2_of_p(p, side="plus")
            s = 0.5 * (1.0 + np.tanh(x))
            ds = 0.5 / (dpw * np.cosh(x) ** 2)
            return (
                float((1.0 - s) * em + s * ep),
                float((1.0 - s) / c2m + s / c2p + ds * (ep - em)),
                float((1.0 - s) * c2m + s * c2p),
            )

        r0 = 1e-4
        ec, _, _ = ev_eos(pc)
        m0 = (4.0 * np.pi / 3.0) * ec * r0**3
        p0 = pc - (2.0 * np.pi / 3.0) * (ec + pc) * (ec + 3.0 * pc) * r0**2

        def tov(r, y):
            m, nu, p = y
            if p <= 0.0:
                return [0.0, 0.0, 0.0]
            e, _, _ = ev_eos(p)
            dnu = 2.0 * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
            return [4.0 * np.pi * r * r * e, dnu, -0.5 * (e + p) * dnu]

        def ev_surf(r, y):
            return y[2] - 1e-14 * pc

        ev_surf.terminal = True
        ev_surf.direction = -1
        sol_bg = solve_ivp(tov, (r0, 25.0), [m0, 0.0, p0], method="Radau", events=ev_surf, dense_output=True, rtol=1e-10, atol=1e-12)
        R = float(sol_bg.t[-1])
        M = float(sol_bg.y[0, -1])
        nu_sh = np.log(1.0 - 2.0 * M / R) - float(sol_bg.y[1, -1])
        r_mid = 0.5 * R
        r_s = R - 1e-3

        def bg(r):
            m, nu_r, p = sol_bg.sol(r)
            nu = nu_r + nu_sh
            e, de_eq, cs2_ad = ev_eos(max(float(p), 1e-30))
            elam = 1.0 / (1.0 - 2.0 * m / r)
            nup = 2.0 * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
            dpdr = -0.5 * (e + p) * nup
            A_rad = (de_eq - 1.0 / cs2_ad) * dpdr / (e + p)
            return m, nu, p, e, cs2_ad, elam, nup, A_rad

        def rhs(r, y, w2):
            W, Vp = y
            m, nu, p, e, cs2_ad, elam, nup, A_rad = bg(r)
            elh = np.sqrt(elam)
            enu = np.exp(nu)
            dW = (0.5 * nup / cs2_ad) * W + elh * (6.0 - w2 * r * r / (enu * cs2_ad)) * Vp
            dV = (nup - A_rad) * Vp + (elh + 0.5 * nup * enu * A_rad / (w2 * elh)) * W / (r * r)
            return [dW, dV]

        def det(w, ret=False):
            w2 = w * w
            s1 = solve_ivp(lambda r, y: rhs(r, y, w2), (r0, r_mid), [r0**3, 0.5 * r0**2], method="Radau", dense_output=ret, rtol=1e-8, atol=1e-10)
            _, nus, _, _, _, elams, nups, _ = bg(r_s)
            Vs = 0.5 * nups * np.exp(nus - 0.5 * np.log(elams)) / (w2 * r_s**2)
            s2 = solve_ivp(lambda r, y: rhs(r, y, w2), (r_s, r_mid), [1.0, Vs], method="Radau", dense_output=ret, rtol=1e-8, atol=1e-10)
            y1, y2 = s1.y[:, -1], s2.y[:, -1]
            d = (y1[0] * y2[1] - y1[1] * y2[0]) / (np.hypot(*y1) * np.hypot(*y2))
            if not ret:
                return float(d)
            c2 = y1[0] / y2[0]
            Qn = 0.0
            A2 = 0.0
            for sol, ra, rb, sc in [(s1, r0, r_mid, 1.0), (s2, r_mid, r_s, c2)]:
                rg = np.unique(np.concatenate([sol.t, np.linspace(ra, rb, 500)]))
                rg = rg[(rg >= ra) & (rg <= rb)]
                yg = sc * sol.sol(rg)
                qa = np.zeros_like(rg)
                aa = np.zeros_like(rg)
                for i, r in enumerate(rg):
                    _, nu, p, e, _, elam, _, _ = bg(float(r))
                    elh = np.sqrt(elam)
                    enh = np.exp(0.5 * nu)
                    Wp = yg[0, i] / (r * elh)
                    Vp = yg[1, i]
                    qa[i] = 2.0 * enh * elh * (e + p) * (r**2) * (Wp + 3.0 * Vp)
                    aa[i] = (elh / enh) * (e + p) * (elam * Wp**2 + 6.0 * Vp**2)
                Qn += float(np.trapezoid(qa, rg))
                A2 += float(np.trapezoid(aa, rg))
            return float(d), float((Qn / (M * R**2)) / np.sqrt(A2 / (M * R**2)))

        wr = brentq(det, 2.0 * np.pi * f_bracket_hz[0] * KM_TO_S, 2.0 * np.pi * f_bracket_hz[1] * KM_TO_S, xtol=1e-8 * 2.0 * np.pi * 860.0 * KM_TO_S)
        _, Qt = det(wr, ret=True)
        fhz = float(wr / (2.0 * np.pi * KM_TO_S))
        dPhi = float(-(5.0 * np.pi**2 / 2048.0) * (R / M) ** 5 * (M / (R**3 * wr**2)) * Qt**2)
        out.append({"dp_over_pt": float(frac), "R_km": R, "f_hz": fhz, "Q_Cow": float(Qt), "dPhi_orb_eq": dPhi})
    return out
