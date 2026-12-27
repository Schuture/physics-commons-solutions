"""
Part 1 of PC-011337: Parton-level LL CGC and full gamma*->qqbar dipole
calculations of the far-forward nucleon/nuclear energy correlator (NEC)
Sigma(Q^2, x_B, theta) using solved numerical rcBK (Balitsky running coupling)
and GBW dipoles, following Liu-Liu-Pan-Yuan-Zhu (PRL 130, 181901, arXiv:2301.01788).

Outputs:
  nec_cgc_parton_results.json
  rcbk_dipoles.npz  (reused by pythia_nec_study.py)
"""
import json
import math
from functools import lru_cache
from pathlib import Path
import time
import numpy as np
from scipy import interpolate, optimize, special

HERE = Path(__file__).resolve().parent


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
    using RK4 and the exact r1 <-> r2 symmetry (r1 <= r2), keeping r2 >= r/2.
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


def dipole_to_F(r, S_r, g_grid, n_zeros=100):
    """
    Numerical Hankel transform F_g(g_t) = (1 / 2pi) int_0^inf r dr J_0(g_t r) S(r),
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


@lru_cache(maxsize=None)
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def radial_rule(n_l, l_max, l_min=1.e-3, split=True):
    """Nodes and d log(l) weights. Increasing L adds panels without moving old nodes."""
    if not 0 < l_min < l_max:
        raise ValueError("Expected 0 < l_min < l_max")
    edges = [0.01, 0.1, 1., 5., 12.5, 25., 50., 100., 200.] if split else []
    cuts = [l_min] + [c for c in edges if l_min < c < l_max] + [l_max]
    lo, hi = np.log(cuts[:-1])[:, None], np.log(cuts[1:])[:, None]
    x, w = gauss(n_l)
    return np.exp(((hi-lo)*x + (hi+lo))/2).ravel(), ((hi-lo)*w/2).ravel()


def ll_function(Q2, Fg_func, n_xi=64, n_l=32, n_phi=None, l_max=200.,
                l_min=1.e-3, split=True):
    """Return theta -> H(theta), the small-angle LL kernel integrated at fixed x.

    SM (12)-(14) of 2301.01788, dropping theta-independent constants.
    n_l is per log-l panel. By default average over phi analytically. With
    n_phi specified compute the original vector kernel directly as a check.
    """
    x, w = gauss(n_xi)
    t = 0.5 * (x+1.)
    u = (0.5 * t**2)[:, None]       # u = 1 - xi in (0,1/2)
    xi = 1. - u
    dlnxi = (0.5 * t*w)[:, None] / xi
    ell, dlnl = radial_rule(n_l, l_max, l_min, split)
    F = Fg_func(ell)
    if not np.all(np.isfinite(F)) or np.any(F < 0):
        raise ValueError("Invalid F_g on integration domain")
    l2 = ell[None, :]**2
    alpha = 0.5 * math.sqrt(Q2) * u / xi
    weights = 2.*math.pi * dlnxi * l2 * (F*dlnl)[None, :]
    c = u*l2
    if n_phi is None:
        def analytic(theta):
            # Write D = k^2 + u l^2 - 2 u k l cos(phi) = A - b cos(phi),
            # B = sqrt(A^2-b^2). <1/D> = 1/B and <1/D^2> = A/B^3.
            # The expression below avoids cancellation of O(k^2) terms at k >> l.
            k2 = (alpha*theta)**2
            A = k2+c
            b2 = 4.*u*k2*c
            B = np.sqrt((k2-c)**2 + 4.*xi*k2*c)
            v = k2/B
            av = k2 * (c/B - xi*((1.-v)**2 + v**2*b2/(B*(A+B))))
            return float(np.sum(weights * av))
        return analytic

    z, wz = gauss(n_phi)
    phi = 0.5*math.pi*(z+1.)
    lx = ell[:, None]*np.cos(phi)
    ly = ell[:, None]*np.sin(phi)
    def direct(theta):
        total = 0.
        for i, k in enumerate((alpha*theta).ravel()):
            p2 = (k-lx)**2 + ly**2
            D = xi[i, 0]*k**2 + u[i, 0]*p2
            kernel = u[i, 0]*k**2*p2*((k/D - (k-lx)/p2)**2 + (ly/p2)**2)
            total += np.sum(weights[i, :, None] * kernel * (0.5*wz))
        return float(total)
    return direct


def nec_ll_cgc(Q2, xB, thetas, Fg_func, n_xi=64, n_l=32, n_phi=None,
               l_max=200., l_min=1.e-3, split=True):
    """H(theta) for each angle. Fg_func must be evaluated at xB and cover [l_min, l_max]."""
    f = ll_function(Q2, Fg_func, n_xi, n_l, n_phi, l_max, l_min, split)
    return np.asarray([f(th) for th in thetas])


def nec_full_dipole(Q2, xB, s_cm, thetas, Fg_func, mf=0.0, n_z=64, n_l=40, n_phi=18, l_max=25., split=False):
    """
    Full gamma*->qqbar dipole NEC without small-theta approximation (sm.pdf Eqs. (3)-(4)),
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
    uk, duk = gauss(n_z)

    lt, dlnl = radial_rule(n_l, l_max, split=split)
    Fl = Fg_func(lt)
    if not np.all(np.isfinite(Fl)):
        raise ValueError("Invalid F_g on integration domain")

    up, dup = gauss(n_phi)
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


def build_grid():

    # ------------------------------------------------------------------
    # 1. Solve rcBK for proton (cA=1), Au (cA=1.0), Au (cA=0.5)
    # ------------------------------------------------------------------
    A_au = 197.0
    Qs02_p = 0.168
    Qs02_au_10 = Qs02_p * (A_au ** (1.0 / 3.0))
    Qs02_au_05 = 0.5 * Qs02_au_10

    print("Solving rcBK (p, Au cA=1.0, Au cA=0.5)...")
    Ys, r_rcbk, S_p = solve_rcbk(Qs02_p, Y_max=11.0, dY=0.04, N_r=160, N_phi=24)
    _, _, S_au10 = solve_rcbk(Qs02_au_10, Y_max=11.0, dY=0.04, N_r=160, N_phi=24)
    _, _, S_au05 = solve_rcbk(Qs02_au_05, Y_max=11.0, dY=0.04, N_r=160, N_phi=24)

    # Grid convergence check on rcBK at Y=2.0 (x=0.00135) and Y=4.6 (x=1e-4)
    print("rcBK grid convergence check...")
    rcbk_conv = []
    for (Nr, Nph, dY) in [(100, 16, 0.08), (160, 24, 0.04), (220, 32, 0.02)]:
        Yc, rc, Sc = solve_rcbk(Qs02_au_10, Y_max=5.0, dY=dY, N_r=Nr, N_phi=Nph)
        S2, S46 = interpolate.interp1d(Yc, Sc, axis=0)([2.0, 4.6])
        rcbk_conv.append({
            "N_r": Nr, "N_phi": Nph, "dY": dY,
            "Qs_Y2": get_Qs_from_S(rc, S2),
            "Qs_Y46": get_Qs_from_S(rc, S46),
            "S_r1_Y46": float(np.interp(1.0, rc, S46)),
        })
        print(f"  N_r={Nr:3d}, N_phi={Nph:2d}, dY={dY:.3f}: Qs(Y=2)={rcbk_conv[-1]['Qs_Y2']:.5f}, Qs(Y=4.6)={rcbk_conv[-1]['Qs_Y46']:.5f}, S(r=1,Y=4.6)={rcbk_conv[-1]['S_r1_Y46']:.6f}")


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

    print("\nSaturation scales Q_s [GeV] (N(r=sqrt(2)/Q_s) = 1-e^{-1/2}):")
    for q in Qs_table:
        print(f"  x={q['x']:.0e}: rcBK p={q['Qs_rcbk_p']:.3f}, Au(cA=1)={q['Qs_rcbk_au_cA10']:.3f}, Au(cA=0.5)={q['Qs_rcbk_au_cA05']:.3f} | GBW p={q['Qs_gbw_p']:.3f}, Au={q['Qs_gbw_au']:.3f}")

    # Save dipole & F_g tables for Pythia study reuse
    np.savez(
        HERE / "rcbk_dipoles.npz",
        g_grid=g_grid, x_list=np.array(x_eval_list),
        Fp_tab=Fp_tab, Fau10_tab=Fau10_tab, Fau05_tab=Fau05_tab,
        r=r_rcbk, Ys=Ys, S_p=S_p, S_au10=S_au10, S_au05=S_au05,
        rcbk_convergence=json.dumps(rcbk_conv),
        Qs_table=json.dumps(Qs_table),
    )



SCAN = [
    ("EIC_89",   89.0,   [(3e-3, 18.0), (2e-3, 10.0), (1e-3, 5.0), (3e-4, 2.0)]),
    ("EIC_140",  140.0,  [(3e-3, 25.0), (2e-3, 25.0), (1e-3, 10.0), (3e-4, 4.0), (1e-4, 1.5)]),
    ("HERA_318", 318.0,  [(3e-3, 100.0), (1e-3, 25.0), (3e-4, 10.0), (1e-4, 4.0)]),
    ("LHeC_1300", 1300.0, [(1e-3, 100.0), (3e-4, 100.0), (1e-4, 100.0), (1e-4, 25.0), (3e-5, 25.0), (1e-5, 10.0)]),
    ("FCCeh_3464", 3464.0, [(1e-4, 100.0), (3e-5, 100.0), (1e-5, 100.0), (1e-6, 10.0)]),
]

LIMITS = (25., 50., 100., 200., 400.)
REFERENCES = (0.3, 0.5, 1.3)
PRODUCTION = 200.
OBSERVED = (0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.3)
SPECIES = ("p", "au10", "au05")


def extended_transforms(d, xb, fine=False):
    """Hankel transform of the stored S(r), including momenta beyond 30 GeV.

    Use separate momentum grids for the LL study and the original event
    generator. An out-of-range LL evaluation is an error, never a zero.
    """
    g = np.r_[d["g_grid"], np.geomspace(30., 420., 81)[1:]]
    if fine:
        g = np.sort(np.r_[g, np.sqrt(g[1:-1]*g[2:])])
    y = math.log(0.01/xb)
    iy = y/d["Ys"][1]
    j = int(iy)
    f = iy-j
    tables = {}
    for target in SPECIES:
        a = d["S_" + target]
        s = (1.-f)*a[j] + f*a[j+1]
        vals = dipole_to_F(d["r"], s, g)
        if np.min(vals[1:]) <= 0.0:
            raise ValueError(f"Nonpositive transform at {xb} for {target}")
        tables[target] = interpolate.PchipInterpolator(g, vals, extrapolate=False)
    return tables


def half_reference(func, ref):
    """Solve H(t) = H(ref)/2 inside (0, ref), in radians."""
    h = func(ref)
    if not h > 0.:
        raise ValueError("nonpositive reference")
    root = optimize.brentq(lambda th: func(th) / h - 0.5, 1.e-5, ref, xtol=1.e-11)
    return dict(theta=root, H_ref=h, residual=func(root)/h-0.5)


def finite_scan(q2, tab, qs, limit, n_xi=64, n_l=32, l_min=1.e-3,
                refs=REFERENCES, targets=SPECIES):
    scales = dict(p=qs["Qs_rcbk_p"], au10=qs["Qs_rcbk_au_cA10"], au05=qs["Qs_rcbk_au_cA05"])
    funcs = {k: ll_function(q2, tab[k], n_xi=n_xi, n_l=n_l, l_max=limit, l_min=l_min)
             for k in targets}
    results = {}
    for ref in refs:
        r = {k: half_reference(funcs[k], ref) for k in targets}
        for k in targets:
            r[k]["theta_Q_over_Qs"] = r[k]["theta"] * math.sqrt(q2) / scales[k]
        if "au05" in targets:
            r["log_secant"] = (math.log(r["au10"]["theta"]/r["au05"]["theta"])
                               / math.log(scales["au10"]/scales["au05"]))
        results[str(ref)] = r
    return results


def formal_diagnostic(q2, F, qs, limit):
    """Diagnostic outside the angular approximation. No physical interpretation."""
    fn = ll_function(q2, F, l_max=limit)
    r = half_reference(fn, 40.)
    r["theta_Q_over_Qs"] = r["theta"]*math.sqrt(q2)/qs
    # Infinite-theta limit at fixed finite radial limits.
    l, dl = radial_rule(32, limit)
    second = float(2.*math.pi*np.sum(l**4 * F(l)*dl))
    z, w = gauss(64)
    xi = 0.75+0.25*z
    r["ell_second_moment"] = second
    r["H_limit_fixed_cut"] = second*float(0.25*np.sum(w*(1.-xi)*(xi**2+(1.-xi)**2)/xi))
    return r


def full_reference(q2, xb, sqs, F, ref):
    def full(t):
        return float(nec_full_dipole(q2, xb, sqs**2, [t], F, n_z=48,
                                     n_l=20, n_phi=20, l_max=PRODUCTION, split=True)[0])
    return half_reference(full, ref)


def scan_one(fac, sqs, xb, q2, qs, tab, fine):
    y = q2/(xb*sqs**2)
    assert 0. < y < 1.
    row = dict(facility=fac, sqrt_s=sqs, xB=xb, Q2=q2, y=y,
               Qs_au_over_Q=qs["Qs_rcbk_au_cA10"]/math.sqrt(q2))
    row["by_cut"] = {str(int(L)): finite_scan(q2, tab, qs, L) for L in LIMITS}
    row["diagnostic_only_40rad"] = {
        str(int(L)): formal_diagnostic(q2, tab["au10"], qs["Qs_rcbk_au_cA10"], L)
        for L in LIMITS}
    row["au10_checks"] = {
        "finer_quadrature": finite_scan(q2, tab, qs, PRODUCTION, n_xi=96, n_l=64,
                                        targets=("au10",)),
        "finer_F_grid": finite_scan(q2, fine, qs, PRODUCTION, targets=("au10",)),
        "lower_l_min": finite_scan(q2, tab, qs, PRODUCTION, l_min=1.e-4, targets=("au10",)),
        "full_dipole": {str(ref): full_reference(q2, xb, sqs, tab["au10"], ref)
                        for ref in (0.5, 1.3)},
    }
    r = row["by_cut"][str(int(PRODUCTION))]
    row["H_ll"] = {k: nec_ll_cgc(q2, xb, OBSERVED, tab[k]).tolist() for k in SPECIES}
    for target in SPECIES:
        assert np.all(np.diff(row["H_ll"][target]) > 0.)
    print(f"  {fac:12s} x={xb:.0e}, Q2={q2:5.1f}, h(.5)={r['0.5']['au10']['theta']:.6f}, "
          f"h(1.3)={r['1.3']['au10']['theta']:.6f}", flush=True)
    return row


def minmax(v):
    return [float(min(v)), float(max(v))]


def scan_summary(rows):
    result = {}
    for L in LIMITS:
        key = str(int(L))
        part = {}
        for ref in REFERENCES:
            pts = [r["by_cut"][key][str(ref)] for r in rows]
            angles = np.asarray([a["au10"]["theta"] for a in pts])
            ratios = np.asarray([a["au10"]["theta_Q_over_Qs"] for a in pts])
            part[str(ref)] = dict(
                au10_theta_range=minmax(angles), au10_theta_Q_over_Qs_range=minmax(ratios),
                n_au10_le_0p5=int(np.sum(angles <= 0.5)),
                n_au10_above_p=sum(int(a["au10"]["theta"]>a["p"]["theta"]) for a in pts),
                log_secant_range=minmax([a["log_secant"] for a in pts]))
            for k in SPECIES:
                vals = np.asarray([a[k]["theta"] for a in pts])
                href = np.asarray([a[k]["H_ref"] for a in pts])
                change = {}
                for lref in ("25", "200", "400"):
                    t = [r["by_cut"][lref][str(ref)][k] for r in rows]
                    change[lref] = dict(
                        max_abs_rel_theta=float(np.max(abs(vals/[s["theta"] for s in t]-1.))),
                        max_abs_rel_H=float(np.max(abs(href/[s["H_ref"] for s in t]-1.))))
                part[str(ref)][k+"_relative_to"] = change
        part["diagnostic_only_40rad"] = minmax(
            [r["diagnostic_only_40rad"][key]["theta_Q_over_Qs"] for r in rows])
        result[key] = part
    return result


def numerical_checks(rows, tabs):
    out = {}
    for ref in map(str, REFERENCES):
        h = np.asarray([r["by_cut"][str(int(PRODUCTION))][ref]["au10"]["theta"] for r in rows])
        err = {}
        for k in ("finer_quadrature", "finer_F_grid", "lower_l_min"):
            val = [r["au10_checks"][k][ref]["au10"]["theta"] for r in rows]
            err[k+"_max_abs_relative"] = float(np.max(np.abs(val/h-1.)))
        if ref in ("0.5", "1.3"):
            full = np.asarray([r["au10_checks"]["full_dipole"][ref]["theta"] for r in rows])
            err["full_over_LL_minus_one_range"] = minmax(full/h-1.)
        out[ref] = err
    direct = []
    for xb, q2 in [(3.e-3, 100.), (1.e-3, 10.), (1.e-6, 10.)]:
        F = tabs[xb]["au10"]
        v = nec_ll_cgc(q2, xb, OBSERVED, F)
        w = nec_ll_cgc(q2, xb, OBSERVED, F, n_phi=32)
        direct.append(dict(xB=xb, Q2=q2, direct=w.tolist(), analytic=v.tolist(),
                           max_abs_rel=float(np.max(abs(v/w-1.)))))
    out["azimuthal_average"] = direct
    return out


def benchmarks(tabs):
    results = []
    angles = np.asarray(OBSERVED)
    for label, sqs, xb, q2 in [
        ("PRL_fig4L_105GeV", 105., 3.e-3, 25.),
        ("PRL_fig4R_318GeV", 318., 3.e-3, 100.),
        ("Review_318GeV_Q10", 318., 3.e-4, 10.),
        ("eHIJING_89GeV_Q18", 89., 3.e-3, 18.),
    ]:
        tab = tabs[xb]
        row = dict(label=label, sqrt_s=sqs, xB=xb, Q2=q2, y=q2/(xb*sqs**2),
                   thetas=angles.tolist())
        for mode in ("ll", "full", "charm", "ll_gbw"):
            curves = {}
            for k in ("p", "au10"):
                if mode == "ll_gbw":
                    qsat2 = gbw_Qs2(xb, 1. if k == "p" else 5.)
                    h = nec_ll_cgc(q2, xb, angles, lambda l: gbw_Fg(l, qsat2))
                elif mode == "ll":
                    h = nec_ll_cgc(q2, xb, angles, tab[k])
                else:
                    h = nec_full_dipole(q2, xb, sqs**2, angles, tab[k],
                                        mf=1.4 if mode == "charm" else 0.,
                                        n_l=24, n_phi=24, split=True, l_max=PRODUCTION)
                curves[k] = h/h[-1]
                row[mode+"_"+k+"_over_1p3"] = curves[k].tolist()
            row["R_"+mode+"_cA10"] = (curves["au10"]/curves["p"]).tolist()
        results.append(row)
    return results


def deterministic_ratios(tabs):
    """Re-evaluate the fixed-x light-parton band reference with extended F_g."""
    points = [(89., 3.e-3, 18.), (140., 3.e-4, 4.), (140., 1.e-3, 10.), (140., 2.e-3, 25.),
              (318., 3.e-4, 10.), (318., 3.e-3, 100.), (1300., 1.e-4, 25.),
              (1300., 1.e-4, 100.), (3464., 1.e-5, 100.)]
    out = []
    z, w = gauss(10)
    for sqs, xb, q2 in points:
        bands = [0.20, 0.35, 0.60, 1.] if sqs == 89. else [0.1, 0.25, 0.5, 1.]
        lo = np.array(bands[:-1])[:, None]
        hi = np.array(bands[1:])[:, None]
        th = (hi+lo + (hi-lo)*z)*0.5
        weights = (lo*hi)/(hi**2-lo**2) * (hi-lo)*w/th
        row = dict(sqrt_s=sqs, xB=xb, Q2=q2, band_edges=bands)
        for limit in (25., PRODUCTION, 400.):
            a = {}
            for k in SPECIES:
                vals = nec_full_dipole(q2, xb, sqs**2, th.ravel(), tabs[xb][k],
                                       n_z=48, n_l=20, n_phi=20, l_max=limit, split=True)
                y = np.sum(vals.reshape(th.shape)*weights, axis=1)
                a[k] = y/np.sum(y)
            row[str(int(limit))] = {k: (a[k]/a["p"]).tolist() for k in ("au10", "au05")}
        out.append(row)
    return out


def generate_scan(d, qs_table):
    qmap = {a["x"]: a for a in qs_table}
    xs = sorted({x for _, _, pts in SCAN for x, _ in pts})
    tabs = {x: extended_transforms(d, x) for x in xs}
    fine = {x: extended_transforms(d, x, fine=True) for x in xs}
    rows = [scan_one(fac, sqs, xb, q2, qmap[xb], tabs[xb], fine[xb])
            for fac, sqs, pts in SCAN for xb, q2 in pts]
    return dict(Qs_table=qs_table, scan_definition=dict(
        references=REFERENCES, limits_GeV=LIMITS, production_limit_GeV=PRODUCTION,
        H_ll_angles=OBSERVED, Fg_tabulated_max_GeV=420., n_xi=64, n_l_per_panel=32,
        note="h is half of H at a finite reference. 40 rad is a cutoff diagnostic only."),
        kinematic_scan=rows, cutoff_summary=scan_summary(rows),
        checks=numerical_checks(rows, tabs), benchmarks=benchmarks(tabs),
        deterministic_light_bands=deterministic_ratios(tabs))


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-grid", action="store_true",
                        help="Reuse the supplied BK grid. Recompute extended F_g and all angle tests.")
    args = parser.parse_args()
    start = time.monotonic()
    if not args.from_grid:
        build_grid()
    with np.load(HERE / "rcbk_dipoles.npz") as z:
        d = dict(z)
    out = generate_scan(d, json.loads(str(d["Qs_table"])))
    out["rcbk_convergence"] = json.loads(str(d["rcbk_convergence"]))
    for L, row in out["cutoff_summary"].items():
        print(L, row["0.5"]["au10_theta_range"], row["1.3"]["au10_theta_range"],
              row["diagnostic_only_40rad"])
    (HERE / "nec_cgc_parton_results.json").write_text(
        json.dumps(out, indent=2, allow_nan=False)+"\n")
    print(f"Parton scan finished in {time.monotonic()-start:.1f} s")


if __name__ == "__main__":
    main()
