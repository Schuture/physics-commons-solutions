"""
Part 1 of PC-011337: Exact parton-level LL CGC and full gamma*->qqbar dipole
calculations of the far-forward nucleon/nuclear energy correlator (NEC)
Sigma(Q^2, x_B, theta) using solved numerical rcBK (Balitsky running coupling)
and GBW dipoles, following Liu-Liu-Pan-Yuan-Zhu (PRL 130, 181901, arXiv:2301.01788).

Outputs:
  submission/PC-011337/nec_cgc_parton_results.json
  submission/PC-011337/rcbk_dipoles.npz  (reused by pythia_nec_study.py)
"""
import json
import math
import os
import time
import numpy as np
from scipy import integrate, interpolate, special

os.makedirs("submission/PC-011337", exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Running-coupling Balitsky-Kovchegov (rcBK) solver (AAMQS MV-like IC)
# ---------------------------------------------------------------------------
def alpha_s_coord(r, Lam=0.241, C2=7.2, nf=3, alpha_max=0.7):
    """Smooth C^inf coordinate-space running coupling with infrared freezing (AAMQS)."""
    beta0 = (11.0 * 3.0 - 2.0 * nf) / 3.0  # 9.0 for nf=3
    a0 = math.exp(4.0 * math.pi / (beta0 * alpha_max))
    return 4.0 * math.pi / (beta0 * np.log(4.0 * C2 / (np.maximum(r, 1e-12) ** 2 * Lam**2) + a0))


def solve_rcbk(Qs02, Y_max=11.0, dY=0.05, N_r=160, N_r1=None, N_phi=24, gamma=1.119, Lam=0.241, C2=7.2):
    """
    Solve rcBK for N(Y, r) = 1 - S(Y, r) with Balitsky running-coupling kernel
    using RK4 and the exact r1 <-> r2 symmetry (r1 <= r2), eliminating the
    collinear r2 -> 0 singularity and UV sawtooth instability completely.
    """
    r_min, r_max = 1e-4, 40.0
    lnr = np.linspace(math.log(r_min), math.log(r_max), N_r)
    dlnr = lnr[1] - lnr[0]
    r = np.exp(lnr)

    # Initial condition: MV-like (Fujii-Watanabe / 2301.01788)
    S0 = np.exp(-((r**2 * Qs02) ** gamma) / 4.0 * np.log(1.0 / (Lam * r) + math.e))
    N = 1.0 - S0

    pg, wpg = np.polynomial.legendre.leggauss(N_phi)
    phi = 0.5 * math.pi * (pg + 1.0)
    dphi = math.pi * wpg
    cphi = np.cos(phi)

    w_r1 = np.full(N_r, dlnr)
    w_r1[0] *= 0.5
    w_r1[-1] *= 0.5
    a_r = alpha_s_coord(r, Lam, C2)
    r_sq = r[:, None, None] ** 2
    r1_sq = r[None, :, None] ** 2
    r2_sq = r_sq + r1_sq - 2.0 * r[:, None, None] * r[None, :, None] * cphi[None, None, :]
    r2 = np.sqrt(np.maximum(r2_sq, 1e-20))
    r2_sq_s = np.maximum(r2_sq, 1e-20)
    a_r2 = alpha_s_coord(r2, Lam, C2)
    a_r1 = a_r[None, :, None]

    K = (3.0 * a_r[:, None, None] / (2.0 * math.pi**2)) * (
        r_sq / (r1_sq * r2_sq_s)
        + (1.0 / r1_sq) * (a_r1 / a_r2 - 1.0)
        + (1.0 / r2_sq_s) * (a_r2 / a_r1 - 1.0)
    )
    W = K * r1_sq * w_r1[None, :, None] * dphi[None, None, :]
    # Exact r1 <-> r2 symmetry: integrate over r1 <= r2 (so r2 >= r/2, zero pole!)
    W_sym = np.where(r[None, :, None] <= r2, 2.0 * W, 0.0)

    lnr2 = np.log(np.clip(r2, r_min, r_max))
    pos = np.clip((lnr2 - lnr[0]) / dlnr, 0.0, N_r - 1.000001)
    idx0 = pos.astype(np.int32)
    frac = pos - idx0

    def rhs(Ncur):
        N2 = (1.0 - frac) * Ncur[idx0] + frac * Ncur[idx0 + 1]
        N2 = np.where(r2 >= r_max, 1.0, np.where(r2 <= r_min, 0.0, N2))
        comb = Ncur[None, :, None] + N2 - Ncur[:, None, None] - Ncur[None, :, None] * N2
        return np.sum(W_sym * comb, axis=(1, 2))

    n_steps = int(round(Y_max / dY))
    Ys = np.linspace(0.0, n_steps * dY, n_steps + 1)
    S_hist = np.zeros((n_steps + 1, N_r))
    S_hist[0] = 1.0 - N
    for step in range(n_steps):
        k1 = rhs(N)
        k2 = rhs(np.clip(N + 0.5 * dY * k1, 0.0, 1.0))
        k3 = rhs(np.clip(N + 0.5 * dY * k2, 0.0, 1.0))
        k4 = rhs(np.clip(N + dY * k3, 0.0, 1.0))
        N = np.clip(N + (dY / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0, 1.0)
        S_hist[step + 1] = 1.0 - N

    return Ys, r, S_hist


def dipole_to_F(r, S_r, g_grid):
    """
    Ringing-free Hankel transform F_g(g_t) = (1 / 2pi) int_0^inf r dr J_0(g_t r) S(r),
    using a smooth log-log cubic spline of -ln(S(r)) and exact J_0-zero panel quadrature
    (with repeated-average Euler acceleration for high g_t).
    """
    neg_lnS = np.maximum(-np.log(np.clip(S_r, 1e-30, 1.0)), 1e-30)
    cs_log = interpolate.CubicSpline(np.log(r), np.log(neg_lnS), bc_type="natural")
    r_min = float(r[0])
    s_slope = float(cs_log(math.log(r_min), 1))

    def eval_S(rv):
        rv_s = np.maximum(rv, 1e-30)
        lnr_v = np.log(rv_s)
        ln_f = np.where(
            rv_s >= r_min,
            cs_log(np.clip(lnr_v, math.log(r_min), math.log(r[-1]))),
            cs_log(math.log(r_min)) + s_slope * (lnr_v - math.log(r_min)),
        )
        return np.where(rv_s > r[-1], 0.0, np.exp(-np.exp(np.clip(ln_f, -50.0, 4.0))))

    idx = np.where(S_r < 1e-10)[0]
    r_cut = float(r[idx[0]]) if len(idx) else float(r[-1])
    Fg = np.zeros(len(g_grid))
    rl = np.geomspace(1e-6, r_cut, 2000)
    Fg[0] = float(np.trapezoid(rl * rl * eval_S(rl), np.log(rl))) / (2.0 * math.pi)

    n_zeros = 100
    jz = np.concatenate([[0.0], special.jn_zeros(0, n_zeros)])
    xg, wg = np.polynomial.legendre.leggauss(12)
    t = 0.5 * (xg + 1.0)
    dt = 0.5 * wg
    for ig, gv in enumerate(g_grid):
        if gv == 0.0:
            continue
        edges = jz / gv
        n_ok = min(n_zeros, max(24, int(gv * r_cut / math.pi) + 8))
        if edges[n_ok] >= r_cut:
            ed = np.concatenate([edges[edges < r_cut], [r_cut]])
            rs = ed[:-1, None] + (ed[1:] - ed[:-1])[:, None] * t[None, :]
            ws = (ed[1:] - ed[:-1])[:, None] * dt[None, :]
            Fg[ig] = float(np.sum(ws * rs * special.j0(gv * rs) * eval_S(rs))) / (2.0 * math.pi)
        else:
            rs_a = edges[:n_ok, None] + (edges[1:n_ok + 1] - edges[:n_ok])[:, None] * t[None, :]
            ws_a = (edges[1:n_ok + 1] - edges[:n_ok])[:, None] * dt[None, :]
            lobes = np.sum(ws_a * rs_a * special.j0(gv * rs_a) * eval_S(rs_a), axis=1)
            ps = np.cumsum(lobes[20:])
            for _ in range(12):
                ps = 0.5 * (ps[:-1] + ps[1:])
            Fg[ig] = (float(np.sum(lobes[:20])) + float(ps[-1])) / (2.0 * math.pi)
    return np.maximum(Fg, 0.0)


def get_Qs_from_S(r, S_r):
    """Standard CGC definition: N(r = sqrt(2)/Q_s) = 1 - e^{-1/2}, i.e. S(r_s) = e^{-1/2}."""
    target = math.exp(-0.5)
    for i in range(len(r) - 1):
        if S_r[i] >= target >= S_r[i + 1]:
            f = (S_r[i] - target) / max(S_r[i] - S_r[i + 1], 1e-30)
            rs = math.exp(math.log(r[i]) + f * (math.log(r[i + 1]) - math.log(r[i])))
            return math.sqrt(2.0) / rs
    return float("nan")


# ---------------------------------------------------------------------------
# 2. GBW and rcBK F_g evaluators + NEC formulas (2301.01788 LL and full dipole)
# ---------------------------------------------------------------------------
def gbw_Qs2(x, A_N):
    """Exact 2301.01788 GBW parameters: x0=2.24e-4, lam=0.27, A_N=1 (p) or 5 (Au)."""
    return A_N * (2.24e-4 / x) ** 0.27


def gbw_Fg(g, Qs2):
    return np.exp(-(g**2) / Qs2) / (math.pi * Qs2)


def nec_ll_cgc(Q2, xB, thetas, Fg_func, n_xi=48, n_l=48, n_phi=20):
    """
    Exact 2301.01788 Eq. (14) / sm.pdf Eq. (14) small-theta LL CGC NEC:
      theta^2 * f_{q,EEC}(xB, theta) = (N_c S_perp / 8 pi^4) int_{xi_cut}^1 dxi/xi
        int d^2 l_t (1-xi) k_t^2 (k_t-l_t)^2 | k_t/(xi k_t^2 + (1-xi)(k_t-l_t)^2) - (k_t-l_t)/(k_t-l_t)^2 |^2 F_g(l_t)
    Returns theta^2 * f_{q,EEC} (up to overall target-species-independent constants times S_perp).
    """
    Q = math.sqrt(Q2)
    # Exact kinematic bound from 2301.01788 sm.pdf Eqs. (9), (12):
    #   theta(Q * (1 - xi) / xi < xB * (Q / xB)) = theta((1 - xi) / xi < 1) => xi_cut = 1/2!
    xi_cut = 0.5

    # Gauss-Legendre in xi on [0.5, 1.0] (linear + endpoint resolution via u = 1 - xi)
    u_g, du_g = np.polynomial.legendre.leggauss(n_xi)
    # Map u = 1 - xi in [0, 0.5] with quadratic clustering near u=0 (xi=1)
    t_g = 0.5 * (u_g + 1.0)
    dt_g = 0.5 * du_g
    u_xi = 0.5 * (t_g**2)
    du_xi = t_g * dt_g
    xi = 1.0 - u_xi
    dlnxi = du_xi / xi

    # Gauss-Legendre in l_t (with log mapping resolving both small l_t ~ 0.1 and tail l_t ~ 15 GeV)
    l_min, l_max = 1e-3, 25.0
    ul, dul = np.polynomial.legendre.leggauss(n_l)
    lnl = 0.5 * (math.log(l_max) - math.log(l_min)) * ul + 0.5 * (math.log(l_max) + math.log(l_min))
    dlnl = 0.5 * (math.log(l_max) - math.log(l_min)) * dul
    lt = np.exp(lnl)
    Fl = Fg_func(lt)

    up, dup = np.polynomial.legendre.leggauss(n_phi)
    phi = 0.5 * math.pi * (up + 1.0)
    dphi = math.pi * dup  # 2 * 0.5 * pi
    cphi = np.cos(phi)

    w_lphi = (lt**2 * Fl * dlnl)[:, None] * dphi[None, :]  # d^2 l_t * F_g(l_t)

    out = np.zeros(len(thetas))
    for it, th in enumerate(thetas):
        kt = 0.5 * ((1.0 - xi) / xi) * Q * th  # shape (n_xi,)
        # Vectorize over (n_l, n_phi) inside loop over xi
        acc = 0.0
        for ix in range(n_xi):
            x_v = xi[ix]
            k_v = kt[ix]
            if k_v > 1e5:
                continue
            k2 = k_v * k_v
            # (k - l)^2 = k^2 + l^2 - 2 k l cos(phi)
            kml2 = k2 + lt[:, None] ** 2 - 2.0 * k_v * lt[:, None] * cphi[None, :]
            kml2_s = np.maximum(kml2, 1e-18)
            k_dot_kml = k2 - k_v * lt[:, None] * cphi[None, :]
            den1 = x_v * k2 + (1.0 - x_v) * kml2_s
            # |k/den1 - (k-l)/kml2|^2 = k2/den1^2 + 1/kml2 - 2 k_dot_kml/(den1 * kml2)
            # Multiply by k2 * kml2:
            # = k2^2 * kml2 / den1^2 + k2 - 2 * k2 * k_dot_kml / den1
            # Rewrite stably using sm.pdf Eq. (13): k2 * |k/k2 - (k-l)/(x*k2+(1-x)*kml2)|^2!
            # Check: |k/den1 - kml/kml2|^2 * k2 * kml2 = k2 * |1 - (k2-k.l)/den1...
            # Actually exact identity:
            #   k2 * kml2 * |k/den1 - kml/kml2|^2 = k2 * (1 - 2 k.kml/den1 + k2*kml2/den1^2)
            # Even better: evaluate vector components directly!
            vx = k_v / den1 - (k_v - lt[:, None] * cphi[None, :]) / kml2_s
            vy = (lt[:, None] * np.sqrt(np.maximum(1.0 - cphi[None, :] ** 2, 0.0))) / kml2_s
            kern = (1.0 - x_v) * k2 * kml2_s * (vx * vx + vy * vy)
            acc += dlnxi[ix] * np.sum(w_lphi * kern)
        out[it] = acc
    return out


def nec_full_dipole(Q2, xB, s_cm, thetas, Fg_func, mf=0.0, n_z=64, n_l=40, n_phi=18):
    """
    Exact full gamma*->qqbar dipole NEC without small-theta approximation (sm.pdf Eqs. (3)-(4)),
    including transverse (f_t = 1-y+y^2/2) and longitudinal (f_l = 1-y) polarizations
    and quark mass m_f (for charm-tagged test!).
    Uses the exact smooth k_t change of variables on (0, sin(th)*sqrt(Q^2/4 - m_f^2)),
    eliminating both the 2 k^0 < Q step discontinuity and the massive-quark double root.
    Returns theta^2 * Sigma(Q^2, xB, theta) (up to overall S_perp * 2 Nc alpha^2 e_q^2 / (pi^2 xB Q^2)).
    """
    y = Q2 / (xB * s_cm)
    if y >= 1.0 or y <= 0.0:
        return np.zeros(len(thetas))
    Q = math.sqrt(Q2)
    f_t = 1.0 - y + 0.5 * y * y
    f_l = 1.0 - y
    if 0.25 * Q2 <= mf * mf:
        return np.zeros(len(thetas))

    # Change variables from (u = 1-z, k_t) to (k_t, theta_k) at fixed theta:
    #   k_z = k_t cot(th), k^0 = sqrt(k_t^2 csc^2(th) + mf^2), a = (1-z)Q = k^0 - k_z.
    #   2 k^0 < Q  <=>  0 < k_t < sin(th) * sqrt(Q^2/4 - mf^2), with 0 < u = a/Q < 1 everywhere.
    #   |du/dtheta|_{k_t} = (k_t csc^2(th) * a) / (k^0 * Q).
    # Measure: int du pi k_t dkt (1/th) delta(th - th(u,k_t)) * th^2
    #        = int_0^{kt_max} dkt * pi * th * k_t * |du/dth|_{k_t}.
    uk, duk = np.polynomial.legendre.leggauss(n_z)

    l_min, l_max = 1e-3, 25.0
    ul, dul = np.polynomial.legendre.leggauss(n_l)
    lnl = 0.5 * (math.log(l_max) - math.log(l_min)) * ul + 0.5 * (math.log(l_max) + math.log(l_min))
    dlnl = 0.5 * (math.log(l_max) - math.log(l_min)) * dul
    lt = np.exp(lnl)
    Fl = Fg_func(lt)

    up, dup = np.polynomial.legendre.leggauss(n_phi)
    phi = 0.5 * math.pi * (up + 1.0)
    dphi = math.pi * dup
    cphi = np.cos(phi)
    sphi = np.sqrt(np.maximum(1.0 - cphi**2, 0.0))

    w_lphi = (lt**2 * Fl * dlnl)[:, None] * dphi[None, :] / (4.0 * math.pi**2)
    rt_disc = math.sqrt(0.25 * Q2 - mf * mf)

    out = np.zeros(len(thetas))
    for it, th in enumerate(thetas):
        sin_th = math.sin(th)
        cot_th = math.cos(th) / sin_th
        csc_th = 1.0 / sin_th
        kt_max = sin_th * rt_disc
        # Map k_t in [0, kt_max] with gentle clustering near 0 to resolve small-u peak for light quarks
        s_g = 0.5 * (uk + 1.0)
        ds_g = 0.5 * duk
        kt_g = kt_max * (s_g**2)
        dkt_g = kt_max * (2.0 * s_g * ds_g)
        acc = 0.0
        for ik in range(n_z):
            kt = kt_g[ik]
            if kt <= 0.0:
                continue
            kz = kt * cot_th
            k0 = math.sqrt((kt * csc_th) ** 2 + mf * mf)
            a = k0 - kz
            uv = a / Q
            if uv <= 0.0 or uv >= 1.0:
                continue
            zv = 1.0 - uv
            du_dth = (kt * csc_th**2 * a) / (k0 * Q)
            ew = 2.0 * k0 * xB / Q
            Delta2 = zv * uv * Q2 + mf * mf
            den1 = kt * kt + Delta2
            kml_x = kt - lt[:, None] * cphi[None, :]
            kml_y = -lt[:, None] * sphi[None, :]
            kml2 = kml_x * kml_x + kml_y * kml_y
            den2 = kml2 + Delta2
            vx = kt / den1 - kml_x / den2
            vy = -kml_y / den2
            diff_sq = vx * vx + vy * vy
            sc_sq = (1.0 / den1 - 1.0 / den2) ** 2
            mat = f_t * ((zv * zv + uv * uv) * diff_sq + mf * mf * sc_sq) + f_l * (4.0 * zv * zv * uv * uv * Q2 * sc_sq)
            acc += dkt_g[ik] * (math.pi * th * kt * du_dth) * ew * np.sum(w_lphi * mat)
        out[it] = acc
    return out


def find_transition_angles(thetas, y_vals, R_vals=None):
    """Extract robust transition angles: inflection in ln(theta), half-plateau, and R=0.8 crossing."""
    lth = np.log(thetas)
    ymax = float(np.max(y_vals))
    # 1. Half-plateau angle (where theta^2 Sigma reaches 0.5 * value at theta_max)
    th_half = None
    target = 0.5 * y_vals[-1]
    if y_vals[0] < target <= y_vals[-1]:
        for i in range(len(thetas) - 1):
            if y_vals[i] <= target <= y_vals[i + 1]:
                f = (target - y_vals[i]) / max(y_vals[i + 1] - y_vals[i], 1e-30)
                th_half = float(math.exp(lth[i] + f * (lth[i + 1] - lth[i])))
                break
    # 2. Maximum log-derivative d(ln y)/d(ln theta) or inflection d^2 y / d(ln theta)^2 = 0
    dy = np.gradient(y_vals, lth)
    d2y = np.gradient(dy, lth)
    th_infl = None
    for i in range(len(thetas) - 1):
        if d2y[i] > 0.0 and d2y[i + 1] <= 0.0:
            f = d2y[i] / max(d2y[i] - d2y[i + 1], 1e-30)
            th_infl = float(math.exp(lth[i] + f * (lth[i + 1] - lth[i])))
            break
    # 3. R_{eA/ep} = 0.8 crossing (if provided)
    th_R08 = None
    if R_vals is not None:
        for i in range(len(thetas) - 1):
            if R_vals[i] <= 0.8 <= R_vals[i + 1]:
                f = (0.8 - R_vals[i]) / max(R_vals[i + 1] - R_vals[i], 1e-30)
                th_R08 = float(math.exp(lth[i] + f * (lth[i + 1] - lth[i])))
                break
    return {"theta_half": th_half, "theta_infl": th_infl, "theta_R08": th_R08}


def normalize_shape(thetas, vals):
    area = float(np.trapezoid(vals, thetas))
    return vals / max(area, 1e-300)


def main():
    t0 = time.time()
    out = {}

    # ------------------------------------------------------------------
    # 1. Solve rcBK for proton (cA=1), Au (cA=1.0), Au (cA=0.5)
    # ------------------------------------------------------------------
    A_au = 197.0
    Qs02_p = 0.168
    Qs02_au_10 = Qs02_p * (A_au ** (1.0 / 3.0))  # 0.9776 GeV^2
    Qs02_au_05 = 0.5 * Qs02_au_10                # 0.4888 GeV^2

    print("Solving rcBK (p, Au cA=1.0, Au cA=0.5)...")
    Ys, r_rcbk, S_p = solve_rcbk(Qs02_p, Y_max=11.0, dY=0.04, N_r=160, N_phi=24)
    _, _, S_au10 = solve_rcbk(Qs02_au_10, Y_max=11.0, dY=0.04, N_r=160, N_phi=24)
    _, _, S_au05 = solve_rcbk(Qs02_au_05, Y_max=11.0, dY=0.04, N_r=160, N_phi=24)

    # Grid convergence check on rcBK at Y=2.0 (x=0.00135) and Y=4.6 (x=1e-4)
    print("rcBK grid convergence check...")
    rcbk_conv = []
    for (Nr, Nph, dY) in [(100, 16, 0.08), (160, 24, 0.04), (220, 32, 0.02)]:
        Yc, rc, Sc = solve_rcbk(Qs02_au_10, Y_max=5.0, dY=dY, N_r=Nr, N_phi=Nph)
        i2 = int(round(2.0 / dY))
        i46 = int(round(4.6 / dY))
        rcbk_conv.append({
            "N_r": Nr, "N_phi": Nph, "dY": dY,
            "Qs_Y2": get_Qs_from_S(rc, Sc[i2]),
            "Qs_Y46": get_Qs_from_S(rc, Sc[i46]),
            "S_r1_Y46": float(np.interp(1.0, rc, Sc[i46])),
        })
        print(f"  N_r={Nr:3d}, N_phi={Nph:2d}, dY={dY:.3f}: Qs(Y=2)={rcbk_conv[-1]['Qs_Y2']:.5f}, Qs(Y=4.6)={rcbk_conv[-1]['Qs_Y46']:.5f}, S(r=1,Y=4.6)={rcbk_conv[-1]['S_r1_Y46']:.6f}")
    out["rcbk_convergence"] = rcbk_conv

    # Precompute F_g(g_t) tables for several x values
    g_grid = np.concatenate([[0.0], np.geomspace(1e-3, 30.0, 220)])
    x_eval_list = [1e-2, 3e-3, 2e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 1e-6]
    Fp_tab, Fau10_tab, Fau05_tab = [], [], []
    Qs_table = []
    for xv in x_eval_list:
        Yv = max(0.0, min(math.log(0.01 / xv), Ys[-1]))
        iy = Yv / (Ys[1] - Ys[0])
        i0 = min(int(iy), len(Ys) - 2)
        f = iy - i0
        sp_x = (1.0 - f) * S_p[i0] + f * S_p[i0 + 1]
        sau10_x = (1.0 - f) * S_au10[i0] + f * S_au10[i0 + 1]
        sau05_x = (1.0 - f) * S_au05[i0] + f * S_au05[i0 + 1]
        Fp_tab.append(dipole_to_F(r_rcbk, sp_x, g_grid))
        Fau10_tab.append(dipole_to_F(r_rcbk, sau10_x, g_grid))
        Fau05_tab.append(dipole_to_F(r_rcbk, sau05_x, g_grid))
        Qs_table.append({
            "x": xv, "Y": float(Yv),
            "Qs_rcbk_p": get_Qs_from_S(r_rcbk, sp_x),
            "Qs_rcbk_au_cA10": get_Qs_from_S(r_rcbk, sau10_x),
            "Qs_rcbk_au_cA05": get_Qs_from_S(r_rcbk, sau05_x),
            "Qs_gbw_p": math.sqrt(gbw_Qs2(xv, 1.0)),
            "Qs_gbw_au": math.sqrt(gbw_Qs2(xv, 5.0)),
        })
    Fp_tab = np.array(Fp_tab)
    Fau10_tab = np.array(Fau10_tab)
    Fau05_tab = np.array(Fau05_tab)
    out["Qs_table"] = Qs_table
    print("\nSaturation scales Q_s [GeV] (N(r=sqrt(2)/Q_s) = 1-e^{-1/2}):")
    for q in Qs_table:
        print(f"  x={q['x']:.0e}: rcBK p={q['Qs_rcbk_p']:.3f}, Au(cA=1)={q['Qs_rcbk_au_cA10']:.3f}, Au(cA=0.5)={q['Qs_rcbk_au_cA05']:.3f} | GBW p={q['Qs_gbw_p']:.3f}, Au={q['Qs_gbw_au']:.3f}")

    # Save dipole & F_g tables for Pythia study reuse
    np.savez(
        "submission/PC-011337/rcbk_dipoles.npz",
        g_grid=g_grid, x_list=np.array(x_eval_list),
        Fp_tab=Fp_tab, Fau10_tab=Fau10_tab, Fau05_tab=Fau05_tab,
        r=r_rcbk, Ys=Ys, S_p=S_p, S_au10=S_au10, S_au05=S_au05,
    )

    def make_F_interp(tab, xv):
        ix = x_eval_list.index(xv)
        cs = interpolate.PchipInterpolator(g_grid, tab[ix], extrapolate=False)
        return lambda g: np.nan_to_num(cs(g), nan=0.0)

    # ------------------------------------------------------------------
    # 2. Benchmark validation against 2301.01788 Figs. 4 & 5
    # ------------------------------------------------------------------
    print("\nBenchmarking against 2301.01788 (Figs. 4 & 5)...")
    thetas_bench = np.geomspace(0.1, 1.3, 20)
    benchmarks = []
    for (label, s_cm, xB, Q2) in [
        ("PRL_fig4L_105GeV", 105.0**2, 3e-3, 25.0),
        ("PRL_fig4R_318GeV", 318.0**2, 3e-3, 100.0),
        ("Review_318GeV_Q10", 318.0**2, 3e-4, 10.0),
        ("eHIJING_89GeV_Q18", 89.0**2, 3e-3, 18.0),
    ]:
        Fp = make_F_interp(Fp_tab, xB)
        Fau10 = make_F_interp(Fau10_tab, xB)
        Fau05 = make_F_interp(Fau05_tab, xB)
        Fgp = lambda g, x=xB: gbw_Fg(g, gbw_Qs2(x, 1.0))
        Fga = lambda g, x=xB: gbw_Fg(g, gbw_Qs2(x, 5.0))

        ll_p = nec_ll_cgc(Q2, xB, thetas_bench, Fp)
        ll_au = nec_ll_cgc(Q2, xB, thetas_bench, Fau10)
        ll_au05 = nec_ll_cgc(Q2, xB, thetas_bench, Fau05)
        ll_gp = nec_ll_cgc(Q2, xB, thetas_bench, Fgp)
        ll_ga = nec_ll_cgc(Q2, xB, thetas_bench, Fga)
        full_p = nec_full_dipole(Q2, xB, s_cm, thetas_bench, Fp, mf=0.0)
        full_au = nec_full_dipole(Q2, xB, s_cm, thetas_bench, Fau10, mf=0.0)
        # Charm full dipole (m_c = 1.4 GeV)
        full_p_c = nec_full_dipole(Q2, xB, s_cm, thetas_bench, Fp, mf=1.4)
        full_au_c = nec_full_dipole(Q2, xB, s_cm, thetas_bench, Fau10, mf=1.4)

        # Area-normalized shape ratio and physical R_{eA/ep} (at large theta, S_perp_A * QsA^2 / (A S_perp_p Qsp^2) -> 1)
        R_ll = (ll_au / ll_au[-1]) / np.maximum(ll_p / ll_p[-1], 1e-30)
        R_ll05 = (ll_au05 / ll_au05[-1]) / np.maximum(ll_p / ll_p[-1], 1e-30)
        R_full = (full_au / full_au[-1]) / np.maximum(full_p / full_p[-1], 1e-30)
        R_charm = (full_au_c / np.maximum(full_au_c[-1], 1e-30)) / np.maximum(full_p_c / np.maximum(full_p_c[-1], 1e-30), 1e-30)

        row = {
            "label": label, "sqrt_s": math.sqrt(s_cm), "xB": xB, "Q2": Q2, "y": Q2 / (xB * s_cm),
            "thetas": thetas_bench.tolist(),
            "ll_p_norm": normalize_shape(thetas_bench, ll_p).tolist(),
            "ll_au10_norm": normalize_shape(thetas_bench, ll_au).tolist(),
            "ll_au05_norm": normalize_shape(thetas_bench, ll_au05).tolist(),
            "ll_gbw_p_norm": normalize_shape(thetas_bench, ll_gp).tolist(),
            "ll_gbw_au_norm": normalize_shape(thetas_bench, ll_ga).tolist(),
            "full_p_norm": normalize_shape(thetas_bench, full_p).tolist(),
            "full_au10_norm": normalize_shape(thetas_bench, full_au).tolist(),
            "full_charm_p_norm": normalize_shape(thetas_bench, full_p_c).tolist(),
            "full_charm_au10_norm": normalize_shape(thetas_bench, full_au_c).tolist(),
            "R_ll_cA10": R_ll.tolist(),
            "R_ll_cA05": R_ll05.tolist(),
            "R_full_cA10": R_full.tolist(),
            "R_charm_cA10": R_charm.tolist(),
            "trans_p": find_transition_angles(thetas_bench, ll_p),
            "trans_au10": find_transition_angles(thetas_bench, ll_au, R_ll),
            "trans_au05": find_transition_angles(thetas_bench, ll_au05, R_ll05),
            "R_at_0p2": float(np.interp(0.2, thetas_bench, R_ll)),
            "R_full_at_0p2": float(np.interp(0.2, thetas_bench, R_full)),
            "R_charm_at_0p2": float(np.interp(0.2, thetas_bench, R_charm)),
        }
        benchmarks.append(row)
        print(f"  {label}: y={row['y']:.3f}, R_ll(0.2)={row['R_at_0p2']:.3f}, R_full(0.2)={row['R_full_at_0p2']:.3f}, "
              f"R_charm(0.2)={row['R_charm_at_0p2']:.3f}, th_half(p/Au)={row['trans_p']['theta_half']}/{row['trans_au10']['theta_half']}, "
              f"th_R08={row['trans_au10']['theta_R08']}")
    out["benchmarks"] = benchmarks

    # ------------------------------------------------------------------
    # 3. Quadrature convergence check on LL CGC integral (PRL Fig. 4L, Au)
    # ------------------------------------------------------------------
    print("\nNEC quadrature convergence check...")
    Fau_q = make_F_interp(Fau10_tab, 3e-3)
    th_q = np.array([0.1, 0.2, 0.4, 0.8])
    qconv = []
    for (nxi, nl, nph) in [(24, 24, 12), (48, 48, 20), (80, 72, 28)]:
        vals = nec_ll_cgc(25.0, 3e-3, th_q, Fau_q, n_xi=nxi, n_l=nl, n_phi=nph)
        qconv.append({"n_xi": nxi, "n_l": nl, "n_phi": nph, "vals": vals.tolist(), "ratio_02_to_08": float(vals[1] / vals[3])})
        print(f"  ({nxi},{nl},{nph}): ratio(0.2/0.8)={qconv[-1]['ratio_02_to_08']:.6f}, vals={[round(v, 5) for v in vals]}")
    out["ll_quadrature_convergence"] = qconv

    # ------------------------------------------------------------------
    # 4. Full facility kinematic scan: EIC (89, 140), HERA (318), LHeC (1300), FCC-eh (3464)
    # ------------------------------------------------------------------
    print("\nKinematic phase-space scan across facilities...")
    scan_configs = [
        ("EIC_89",   89.0,   [(3e-3, 18.0), (2e-3, 10.0), (1e-3, 5.0), (3e-4, 2.0)]),
        ("EIC_140",  140.0,  [(3e-3, 25.0), (2e-3, 25.0), (1e-3, 10.0), (3e-4, 4.0), (1e-4, 1.5)]),
        ("HERA_318", 318.0,  [(3e-3, 100.0), (1e-3, 25.0), (3e-4, 10.0), (1e-4, 4.0)]),
        ("LHeC_1300", 1300.0, [(1e-3, 100.0), (3e-4, 100.0), (1e-4, 100.0), (1e-4, 25.0), (3e-5, 25.0), (1e-5, 10.0)]),
        ("FCCeh_3464", 3464.0, [(1e-4, 100.0), (3e-5, 100.0), (1e-5, 100.0), (1e-6, 10.0)]),
    ]
    thetas_scan = np.geomspace(0.03, 1.0, 24)
    thetas_asym = np.geomspace(0.02, 40.0, 48)
    scan_rows = []
    for fac, sqs, pts in scan_configs:
        for (xB, Q2) in pts:
            y = Q2 / (xB * sqs**2)
            if y >= 0.96:
                continue
            Fp = make_F_interp(Fp_tab, xB)
            Fau10 = make_F_interp(Fau10_tab, xB)
            Fau05 = make_F_interp(Fau05_tab, xB)
            # Extend to theta_max=40.0 so the LL plateau asymptote is converged (zero cutoff bias!)
            ll_p_e = nec_ll_cgc(Q2, xB, thetas_asym, Fp, n_xi=48, n_l=48, n_phi=18)
            ll_au10_e = nec_ll_cgc(Q2, xB, thetas_asym, Fau10, n_xi=48, n_l=48, n_phi=18)
            ll_au05_e = nec_ll_cgc(Q2, xB, thetas_asym, Fau05, n_xi=48, n_l=48, n_phi=18)
            ll_p = np.interp(thetas_scan, thetas_asym, ll_p_e)
            ll_au10 = np.interp(thetas_scan, thetas_asym, ll_au10_e)
            ll_au05 = np.interp(thetas_scan, thetas_asym, ll_au05_e)
            R10_e = (ll_au10_e / ll_au10_e[-1]) / np.maximum(ll_p_e / ll_p_e[-1], 1e-30)
            R05_e = (ll_au05_e / ll_au05_e[-1]) / np.maximum(ll_p_e / ll_p_e[-1], 1e-30)
            R10 = np.interp(thetas_scan, thetas_asym, R10_e)
            tr_p = find_transition_angles(thetas_asym, ll_p_e)
            tr_au10 = find_transition_angles(thetas_asym, ll_au10_e, R10_e)
            tr_au05 = find_transition_angles(thetas_asym, ll_au05_e, R05_e)
            # Also record truncated theta_max=4.0 values for comparison
            mask4 = thetas_asym <= 4.05
            tr_au10_4 = find_transition_angles(thetas_asym[mask4], ll_au10_e[mask4], R10_e[mask4])
            plateau_frac_4 = float(np.interp(4.0, thetas_asym, ll_au10_e) / max(ll_au10_e[-1], 1e-30))
            # Sensitivity d ln theta_half / d ln Q_s (from cA=0.5 -> cA=1.0)
            qs_row = [q for q in Qs_table if q["x"] == xB][0]
            dln_th_dln_Qs = None
            if tr_au10["theta_half"] and tr_au05["theta_half"]:
                dln_th_dln_Qs = float(
                    math.log(tr_au10["theta_half"] / tr_au05["theta_half"])
                    / math.log(qs_row["Qs_rcbk_au_cA10"] / qs_row["Qs_rcbk_au_cA05"])
                )
            # Full-dipole vs LL check at theta=0.2
            full_p_02 = nec_full_dipole(Q2, xB, sqs**2, np.array([0.2, 0.8]), Fp, mf=0.0, n_z=48, n_l=32, n_phi=14)
            full_au_02 = nec_full_dipole(Q2, xB, sqs**2, np.array([0.2, 0.8]), Fau10, mf=0.0, n_z=48, n_l=32, n_phi=14)
            R_full_02 = float((full_au_02[0] / max(full_au_02[1], 1e-30)) / max(full_p_02[0] / max(full_p_02[1], 1e-30), 1e-30))
            Qs_au_o_Q = float(qs_row["Qs_rcbk_au_cA10"] / math.sqrt(Q2))
            row = {
                "facility": fac, "sqrt_s": sqs, "xB": xB, "Q2": Q2, "Q": math.sqrt(Q2), "y": float(y),
                "Qs_p": qs_row["Qs_rcbk_p"], "Qs_au10": qs_row["Qs_rcbk_au_cA10"],
                "Qs_au_over_Q": Qs_au_o_Q,
                "theta_half_p": tr_p["theta_half"], "theta_half_au10": tr_au10["theta_half"],
                "theta_half_au05": tr_au05["theta_half"], "theta_half_au10_4rad": tr_au10_4["theta_half"],
                "plateau_frac_4rad": plateau_frac_4,
                "theta_R08_au10": tr_au10["theta_R08"],
                "theta_half_au_times_Q": float(tr_au10["theta_half"] * math.sqrt(Q2)) if tr_au10["theta_half"] else None,
                "theta_half_over_QsoQ": float(tr_au10["theta_half"] / Qs_au_o_Q) if tr_au10["theta_half"] else None,
                "dln_th_dln_Qs": dln_th_dln_Qs,
                "R_ll_0p1": float(np.interp(0.1, thetas_scan, R10)),
                "R_ll_0p2": float(np.interp(0.2, thetas_scan, R10)),
                "R_full_0p2_over_0p8": R_full_02,
                "small_angle_valid": bool((tr_au10["theta_half"] is not None) and (tr_au10["theta_half"] <= 0.5) and (tr_au10["theta_half"] >= 0.05)),
                "beyond_pi": bool((tr_au10["theta_half"] is not None) and (tr_au10["theta_half"] > math.pi)),
                "ll_p_01_to_1": [float(np.interp(t, thetas_scan, ll_p)) for t in [0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0]],
                "ll_au10_01_to_1": [float(np.interp(t, thetas_scan, ll_au10)) for t in [0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0]],
            }
            scan_rows.append(row)
            print(f"  {fac:10s} x={xB:.0e} Q2={Q2:5.1f} y={y:.2f} Qs/Q={Qs_au_o_Q:.2f}: "
                  f"th1/2(Au)={row['theta_half_au10'] if row['theta_half_au10'] is None else round(row['theta_half_au10'],3)} (pf4={plateau_frac_4:.3f}, th/QsoQ={None if row['theta_half_over_QsoQ'] is None else round(row['theta_half_over_QsoQ'],2)}), "
                  f"dlnth/dlnQs={None if dln_th_dln_Qs is None else round(dln_th_dln_Qs,3)}, valid={row['small_angle_valid']}")
    out["kinematic_scan"] = scan_rows

    out["runtime_s"] = time.time() - t0
    with open("submission/PC-011337/nec_cgc_parton_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['runtime_s']:.1f}s -> submission/PC-011337/nec_cgc_parton_results.json")


if __name__ == "__main__":
    main()
