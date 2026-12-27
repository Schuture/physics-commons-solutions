#!/usr/bin/env python3
"""
High-precision continuum Fokker-Planck solver for heavy-tailed Levy-flight EPM
with stress-dependent yielding rate lambda(|x|) = |x|^eta (x < 0) and physical
kick cutoff |x - y| <= d_max (default d_max = 1.0, matching Lin & Wyart PRE 2018 Eq. 3).
"""
import numpy as np
from scipy import linalg, optimize
import json, os

def build_sinh_grid(n_neg, n_pos, x_min, x_max, x_scale):
    s_neg = np.arcsinh(abs(x_min) / x_scale)
    s_pos = np.arcsinh(abs(x_max) / x_scale)
    s_faces = np.concatenate([
        np.linspace(-s_neg, 0.0, n_neg + 1),
        np.linspace(0.0, s_pos, n_pos + 1)[1:]
    ])
    x_faces = x_scale * np.sinh(s_faces)
    x_c = 0.5 * (x_faces[:-1] + x_faces[1:])
    dx = np.diff(x_faces)
    return x_c, dx, x_faces

def build_levy_operator_bounded(x_c, dx, x_faces, mu, A, d_max=1.0):
    """
    Exact finite-volume discretization of
      A * int_{|x-y| <= d_max} (P(y) - P(x)) / |x - y|^{mu+1} dy
    For every cell j != i, integrates |x_i - y|^{-(mu+1)} analytically over [xL_j, xR_j] cap [x_i - d_max, x_i + d_max].
    """
    N = len(x_c)
    xL = x_faces[:-1][None, :]  # (1, N)
    xR = x_faces[1:][None, :]   # (1, N)
    xi = x_c[:, None]           # (N, 1)
    # Clip cell [xL, xR] to [xi - d_max, xi + d_max]
    lo = np.maximum(xL, xi - d_max)
    hi = np.minimum(xR, xi + d_max)
    valid = hi > lo
    # For j != i, cell is strictly on one side of xi
    d1 = np.abs(xi - lo)
    d2 = np.abs(xi - hi)
    dmin = np.minimum(d1, d2)
    dmax = np.maximum(d1, d2)
    with np.errstate(divide='ignore', invalid='ignore'):
        W = np.where(valid, (A / mu) * (dmin**(-mu) - dmax**(-mu)), 0.0)
    np.fill_diagonal(W, 0.0)
    # Also include tail beyond domain boundary within d_max (absorbing P=0 outside)
    tail_L = np.where(x_c - x_faces[0] < d_max,
                      (A / mu) * (np.abs(x_c - x_faces[0])**(-mu) - d_max**(-mu)), 0.0)
    tail_R = np.where(x_faces[-1] - x_c < d_max,
                      (A / mu) * (np.abs(x_faces[-1] - x_c)**(-mu) - d_max**(-mu)), 0.0)
    diag = -(np.sum(W, axis=1) + tail_L + tail_R)
    np.fill_diagonal(W, diag)
    # Local self-cell principal-value contribution + exact linear-gradient correction for stretched grid:
    # Exact symmetric integral around x_i of width 2*r_i = dx_i has zero P'(x_i) term and
    # A * r_i^{2-mu}/(2-mu) * P''(x_i). For adjacent cells j = i+-1 with unequal widths,
    # piecewise-constant P(y)=P_j has error P'(x_j)*(y-x_j) which integrates to nonzero O(h^{1-mu}) on stretched grids!
    # Fix: integrate exact piecewise-linear P(y) between x_{i-1}, x_i, x_{i+1} on [x_{i-1}, x_{i+1}]!
    # Wait: even simpler & exact! Evaluate off-diagonal integral ONLY outside [x_{i-1}, x_{i+1}]?
    # Let's do exact analytic piecewise-linear integration on [x_{i-1}, x_i] and [x_i, x_{i+1}]!
    # On [x_i, x_{i+1}] with hp = x_{i+1} - x_i:
    #   P(y) - P(x_i) = (P_{i+1} - P_i) * (y - x_i)/hp + 0.5 * P''(x_i) * (y - x_i)*(y - x_{i+1}) ...
    #Wait: for mu < 2, int_0^{hp} s * s^{-mu-1} ds = hp^{1-mu} / (1 - mu) diverges at 0 if mu >= 1,
    # cancelling ONLY between left (-hm) and right (+hp)!
    # EXACT cancellation on [x_i - r, x_i + r] where r = min(hm, hp):
    #   Let r_i = 0.5 * min(hm, hp) (symmetric ball around x_i!).
    #   Inside [x_i - r_i, x_i + r_i], odd P' cancels IDENTICALLY, leaving A * r_i^{2-mu}/(2-mu) * P''(x_i).
    #   Outside [x_i - r_i, x_i + r_i], integrate piecewise-linear P(y) on EVERY interval [x_j, x_{j+1}]!
    # Let's build this exact second-order quadrature matrix directly!
    return build_levy_operator_exact_p1(x_c, mu, A, d_max)

def build_levy_operator_exact_p1(x_c, mu, A, d_max=1.0):
    """
    Second-order exact quadrature of A * int_{|y-x_i|<=d_max} (P(y) - P(x_i)) / |y - x_i|^{mu+1} dy
    using piecewise-linear P(y) on intervals [x_j, x_{j+1}] and a strictly symmetric core ball
    [x_i - r_i, x_i + r_i] (where odd P'(x_i) cancels identically to machine precision!).
    """
    N = len(x_c)
    W = np.zeros((N, N))
    # For each row i, define symmetric core radius r_i around x_i:
    for i in range(N):
        xi = x_c[i]
        hm = (xi - x_c[i - 1]) if i > 0 else (x_c[1] - x_c[0])
        hp = (x_c[i + 1] - xi) if i < N - 1 else (x_c[-1] - x_c[-2])
        ri = min(hm, hp, d_max)
        # 1) Symmetric core [xi - ri, xi + ri]:
        #    int_{-ri}^{ri} (P(xi+s) - P(xi)) / |s|^{mu+1} ds = 2 * (0.5 * P''(xi)) * ri^{2-mu}/(2-mu)
        #    Wait: for exact piecewise-linear on [xi-hm, xi] and [xi, xi+hp], use 3-point P''(xi) on [i-1, i, i+1]:
        if 0 < i < N - 1:
            c2 = A * (ri**(2.0 - mu)) / (2.0 - mu)
            coeff = 2.0 * c2 / (hm + hp)
            W[i, i + 1] += coeff / hp
            W[i, i - 1] += coeff / hm
            W[i, i] -= coeff * (1.0 / hp + 1.0 / hm)
        # 2) Remaining part of immediate neighbor intervals:
        #    Left side: if hm > ri, integrate on [max(x_{i-1}, xi-d_max), xi - ri]
        #    Right side: if hp > ri, integrate on [xi + ri, min(x_{i+1}, xi+d_max)]
        #    Plus ALL other intervals [x_j, x_{j+1}] clipped to [xi-d_max, xi-ri] U [xi+ri, xi+d_max]!
        # On any interval [a, b] strictly on ONE side of xi (s = |y - xi| in [s1, s2] with 0 < s1 < s2)
        # with linear interpolation P(y) = P_j * (x_{j+1}-y)/h_j + P_{j+1} * (y-x_j)/h_j:
        #   I0 = int_{s1}^{s2} s^{-mu-1} ds = (s1^{-mu} - s2^{-mu}) / mu
        #   I1 = int_{s1}^{s2} s^{-mu} ds = (s2^{1-mu} - s1^{1-mu}) / (1 - mu)  [or ln(s2/s1) if mu==1]
        # Vectorized over all intervals j = 0..N-2!
        x0 = x_c[:-1]
        x1 = x_c[1:]
        hj = x1 - x0
        # Right region [xi + ri, xi + d_max]
        aR = np.maximum(x0, xi + ri)
        bR = np.minimum(x1, xi + d_max)
        mR = bR > aR + 1e-15
        if np.any(mR):
            s1 = aR[mR] - xi
            s2 = bR[mR] - xi
            I0 = (s1**(-mu) - s2**(-mu)) / mu
            I1 = np.log(s2 / s1) if abs(mu - 1.0) < 1e-12 else (s2**(1.0 - mu) - s1**(1.0 - mu)) / (1.0 - mu)
            # y - x0 = (xi - x0) + s, x1 - y = (x1 - xi) - s
            w0 = A * ((x1[mR] - xi) * I0 - I1) / hj[mR]
            w1 = A * ((xi - x0[mR]) * I0 + I1) / hj[mR]
            idx = np.nonzero(mR)[0]
            np.add.at(W[i], idx, w0)
            np.add.at(W[i], idx + 1, w1)
            W[i, i] -= A * np.sum(I0)
        # Left region [xi - d_max, xi - ri]
        aL = np.maximum(x0, xi - d_max)
        bL = np.minimum(x1, xi - ri)
        mL = bL > aL + 1e-15
        if np.any(mL):
            s1 = xi - bL[mL]
            s2 = xi - aL[mL]
            I0 = (s1**(-mu) - s2**(-mu)) / mu
            I1 = np.log(s2 / s1) if abs(mu - 1.0) < 1e-12 else (s2**(1.0 - mu) - s1**(1.0 - mu)) / (1.0 - mu)
            # y = xi - s => x1 - y = (x1 - xi) + s, y - x0 = (xi - x0) - s
            w0 = A * ((x1[mL] - xi) * I0 + I1) / hj[mL]
            w1 = A * ((xi - x0[mL]) * I0 - I1) / hj[mL]
            idx = np.nonzero(mL)[0]
            np.add.at(W[i], idx, w0)
            np.add.at(W[i], idx + 1, w1)
            W[i, i] -= A * np.sum(I0)
        # Domain-boundary absorbing tail within d_max (where P=0 outside [x_c[0], x_c[-1]])
        if xi - x_c[0] < d_max:
            s1 = max(ri, xi - x_c[0])
            W[i, i] -= (A / mu) * (s1**(-mu) - d_max**(-mu))
        if x_c[-1] - xi < d_max:
            s1 = max(ri, x_c[-1] - xi)
            W[i, i] -= (A / mu) * (s1**(-mu) - d_max**(-mu))
    return W

def build_upwind_drift(x_c, dx, v):
    N = len(x_c)
    D = np.zeros((N, N))
    for i in range(N - 1):
        h = x_c[i + 1] - x_c[i]
        D[i, i + 1] = v / h
        D[i, i] = -v / h
    D[N - 1, N - 1] = -v / dx[N - 1]
    return D

def build_fv_drift(x_c, dx, v):
    """Conservative finite-volume upwind drift operator: int dx_i (D P)_i = v (P_{N-1} - P_0)."""
    N = len(x_c)
    D = np.zeros((N, N))
    for i in range(N - 1):
        D[i, i + 1] = v / dx[i]
        D[i, i] = -v / dx[i]
    D[N - 1, N - 1] = -v / dx[N - 1]
    return D

def solve_inner_mu1(A=0.3, v_c=1.0, etas=(0.0, 0.1, 0.25, 0.5, 1.0), n_half=320):
    theta = np.arctan(np.pi * A / v_c) / np.pi
    u_c, du, u_faces = build_sinh_grid(n_half, n_half, -1e5, 1e5, 0.03)
    L_levy = build_levy_operator_bounded(u_c, du, u_faces, 1.0, A, d_max=1e9)
    L_drift = build_upwind_drift(u_c, du, v_c)
    L_base = L_levy + L_drift
    neg = u_c < 0
    rhs = np.zeros_like(u_c)
    rhs[neg] = -np.abs(u_c[neg])**(theta - 1.0)

    results = {"theta": float(theta), "A": A, "v_c": v_c, "n_half": n_half, "cases": {}}
    for eta in etas:
        M = L_base.copy()
        M[neg, neg] -= np.abs(u_c[neg])**eta
        Phi = linalg.solve(M, rhs)
        pts = [10.0, 30.0, 100.0, 300.0, 1000.0]
        vals = [float(np.interp(p, u_c, Phi) / (p**(theta - 1.0))) for p in pts]
        # Local slope of (Phi / u^{theta-1}) vs ln(u) between u=100 and u=1000
        dln = (vals[-1] - vals[2]) / np.log(10.0)
        rel_100_1000 = (vals[-1] - vals[2]) / vals[2]
        results["cases"][str(eta)] = {
            "u_pts": pts,
            "Phi_over_u_theta_m1": vals,
            "d_ratio_d_lnu_100_1000": float(dln),
            "rel_change_100_1000": float(rel_100_1000),
        }
        print(f"[INNER mu=1, eta={eta:.2f}] Phi/u^(theta-1) at u=10,30,100,300,1000: "
              f"{', '.join(f'{v:.4f}' for v in vals)} | rel(100->1000)={rel_100_1000:+.4f}")
    return results

def solve_full(mu, eta, A=0.5, d_max=1.0, gammas=(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3),
               n_neg=220, n_pos=260, x_scale=1e-6, conservative_drift=False):
    # Domain [-6, 8] is plenty since d_max=1.0 makes P(x) decay super-exponentially outside [-1, 2]!
    x_c, dx, x_faces = build_sinh_grid(n_neg, n_pos, -6.0, 8.0, x_scale)
    i_reset = int(np.argmin(np.abs(x_c - 1.0)))
    if mu >= 1.9999:
        N = len(x_c)
        L_levy = np.zeros((N, N))
        for i in range(1, N - 1):
            hm = x_c[i] - x_c[i - 1]
            hp = x_c[i + 1] - x_c[i]
            coeff = 2.0 * A / (hm + hp)
            L_levy[i, i + 1] = coeff / hp
            L_levy[i, i - 1] = coeff / hm
            L_levy[i, i] = -coeff * (1.0 / hp + 1.0 / hm)
        L_levy[0, 0] = -2.0 * A / (dx[0]**2)
        L_levy[-1, -1] = -2.0 * A / (dx[-1]**2)
    else:
        L_levy = build_levy_operator_bounded(x_c, dx, x_faces, mu, A, d_max=d_max)

    L_drift1 = build_fv_drift(x_c, dx, 1.0) if conservative_drift else build_upwind_drift(x_c, dx, 1.0)
    neg = x_c < 0
    pos = x_c > 0
    rhs = np.zeros_like(x_c)
    rhs[i_reset] = -1.0 / dx[i_reset]

    def norm_minus_1(v, Gamma):
        M = v * L_drift1 + L_levy
        if Gamma == 0.0:
            P_pos = linalg.solve(M[np.ix_(pos, pos)], rhs[pos])
            return float(np.sum(P_pos * dx[pos]) - 1.0)
        else:
            M = M.copy()
            M[neg, neg] -= (np.abs(x_c[neg])**eta) / Gamma
            P = linalg.solve(M, rhs)
            return float(np.sum(P * dx) - 1.0)

    v_c = optimize.brentq(lambda v: norm_minus_1(v, 0.0), 0.05, 8.0, xtol=1e-12)
    P_c = np.zeros_like(x_c)
    P_c[pos] = linalg.solve((v_c * L_drift1 + L_levy)[np.ix_(pos, pos)], rhs[pos])
    sigma_c = float(np.sum((1.0 - x_c) * P_c * dx))
    m_th = (x_c > 3e-5) & (x_c < 3e-3)
    theta_num = float(np.polyfit(np.log(x_c[m_th]), np.log(np.maximum(1e-30, P_c[m_th])), 1)[0])
    theta_th = 0.0 if mu < 1.0 else (np.arctan(np.pi * A / v_c) / np.pi if abs(mu - 1.0) < 1e-6 else min(mu / 2.0, 1.0))

    rows = []
    for G in gammas:
        v = optimize.brentq(lambda vv: norm_minus_1(vv, G), 0.05, 8.0, xtol=1e-12)
        M = v * L_drift1 + L_levy
        M[neg, neg] -= (np.abs(x_c[neg])**eta) / G
        P = linalg.solve(M, rhs)
        sigma = float(np.sum((1.0 - x_c) * P * dx))
        dsig = sigma - sigma_c
        D_minus = float(np.sum(P[neg] * dx[neg]))
        D_plus = float(np.sum(np.maximum(0.0, P[pos] - P_c[pos]) * dx[pos]))
        G_chk = float(np.sum((np.abs(x_c[neg])**eta) * P[neg] * dx[neg]))
        rows.append({
            "Gamma": float(G), "v": float(v), "sigma": sigma,
            "dsig": dsig, "D_minus": D_minus, "G_chk_ratio": G_chk / G
        })

    Gs = np.array([r["Gamma"] for r in rows])
    ds = np.array([r["dsig"] for r in rows])
    dms = np.array([r["D_minus"] for r in rows])
    beta_loc = np.diff(np.log(Gs)) / np.diff(np.log(ds))
    dm_loc = np.diff(np.log(dms)) / np.diff(np.log(Gs))
    beta_pred = max(1.0, min(mu, 2.0)) + eta
    eta_c = 1.0 + theta_th - mu if mu >= 1.0 else -1.0
    dm_pred = (1.0 / (1.0 + eta)) if mu < 1.0 else (1.0 if eta <= eta_c else (1.0 + theta_th) / (min(mu, 2.0) + eta))
    print(f"[FULL mu={mu:.2f} eta={eta:.2f} A={A:.1f}] v_c={v_c:.5f} sig_c={sigma_c:.5f} theta={theta_num:.4f}(th={theta_th:.4f}) | "
          f"beta_eff(lowest 4)={np.round(beta_loc[:4], 4)} (pred={beta_pred:.3f}) | "
          f"dm_exp(lowest 4)={np.round(dm_loc[:4], 4)} (pred={dm_pred:.3f})")
    return {
        "mu": mu, "eta": eta, "A": A, "d_max": d_max, "v_c": float(v_c), "sigma_c": sigma_c,
        "theta_num": theta_num, "theta_th": float(theta_th),
        "beta_pred": float(beta_pred), "beta_loc": [float(x) for x in beta_loc],
        "dm_pred": float(dm_pred), "dm_loc": [float(x) for x in dm_loc],
        "rows": rows
    }

if __name__ == "__main__":
    print("=== 1. EXACT INNER BOUNDARY-LAYER SOLVER AT mu=1 (u up to 1e5) ===")
    inner = solve_inner_mu1(A=0.3, v_c=1.0, etas=(0.0, 0.1, 0.25, 0.5, 1.0), n_half=320)

    print("\n=== 2. FULL BOUNDED-KERNEL (d_max=1) CONTINUUM FP SOLVER ===")
    full_res = []
    # Use A=0.3 for mu=0.5,1.0,2.0 (matching LW) and A=1.0 for mu=1.5 to reach asymptotic Levy regime cleanly!
    for mu, A in [(0.5, 0.3), (1.0, 0.3), (1.5, 1.0), (2.0, 0.3)]:
        for eta in [0.0, 0.25, 0.5, 1.0]:
            r = solve_full(mu, eta, A=A, d_max=1.0,
                           gammas=(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3),
                           n_neg=200, n_pos=240, x_scale=1e-6)
            full_res.append(r)

    print("\n=== 3. MESH CONVERGENCE CHECK AT mu=1.0, eta=0.5 AND mu=1.5, eta=0.5 ===")
    conv = []
    for n_neg, n_pos in [(140, 170), (200, 240), (300, 360)]:
        r1 = solve_full(1.0, 0.5, A=0.3, d_max=1.0, gammas=(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5), n_neg=n_neg, n_pos=n_pos)
        r2 = solve_full(1.5, 0.5, A=1.0, d_max=1.0, gammas=(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5), n_neg=n_neg, n_pos=n_pos)
        conv.append({"n": [n_neg, n_pos], "mu1_eta05_beta_low": r1["beta_loc"][:3], "mu15_eta05_beta_low": r2["beta_loc"][:3]})

    print("\n=== 4. CONSERVATIVE FV REFINEMENT AT mu=0.5, eta=0.25 (diagnosing finite-Gamma / near-origin scale) ===")
    mu05_ref = []
    for xsc, nn, np_ in [(1e-6, 200, 240), (1e-7, 220, 260), (1e-8, 220, 260), (1e-8, 300, 360)]:
        r05 = solve_full(0.5, 0.25, A=0.3, d_max=1.0,
                         gammas=(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5),
                         n_neg=nn, n_pos=np_, x_scale=xsc, conservative_drift=True)
        mu05_ref.append({
            "x_scale": xsc, "n": [nn, np_], "beta_loc": r05["beta_loc"][:4],
            "dm_loc": r05["dm_loc"][:4], "G_chk_low": r05["rows"][0]["G_chk_ratio"]
        })

    print("\n=== 5. CONTINUUM FP EXTENSION STRICTLY OUTSIDE JAGLA DOMAIN (eta=1.5 > 1) ===")
    eta15_ext = []
    for mu, A in [(0.5, 0.3), (1.0, 0.3), (1.5, 1.0), (2.0, 0.3)]:
        r15 = solve_full(mu, 1.5, A=A, d_max=1.0,
                         gammas=(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3),
                         n_neg=200, n_pos=240, x_scale=1e-6)
        eta15_ext.append(r15)

    print("\n=== 6. 6-DECADE mu=1 LOG-VS-POWER-LAW CHECK (Gamma in [1e-10, 1e-4]) ===")
    mu1_log_chk = {}
    gs6 = (1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4)
    for eta in [0.0, 0.25, 0.5, 1.0]:
        rl = solve_full(1.0, eta, A=0.3, d_max=1.0, gammas=gs6, n_neg=240, n_pos=280, x_scale=1e-9, conservative_drift=True)
        ds = np.array([row["dsig"] for row in rl["rows"]])
        ga = np.array([row["Gamma"] for row in rl["rows"]])
        pure = ds / (ga**(1.0 / (1.0 + eta)))
        with_log = ds / ((ga**(1.0 / (1.0 + eta))) * np.abs(np.log(ga)))
        mu1_log_chk[f"eta_{eta:.2f}"] = {
            "gammas": list(gs6),
            "dsig_over_G_pow": [float(x) for x in pure],
            "dsig_over_G_pow_lnG": [float(x) for x in with_log],
            "ratio_pure_1e-10_to_1e-5": float(pure[0] / pure[5]),
            "ratio_log_1e-10_to_1e-5": float(with_log[0] / with_log[5]),
        }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mf_continuum_results.json")
    with open(out_path, "w") as f:
        json.dump({"inner_mu1": inner, "full": full_res, "convergence": conv,
                   "mu05_fv_refinement": mu05_ref, "eta15_extension": eta15_ext,
                   "mu1_log_vs_power": mu1_log_chk}, f, indent=2)
    print("Saved:", out_path)
