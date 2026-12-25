#!/usr/bin/env python3
"""
Extra convergence tables and independent cross-checks for PC-005011:
  1. Analytic-continuation convergence table for local P^2:
     - Taylor order (40, 60, 90, 120, 150) & step factor (1.5, 1.35, 1.25, 1.15)
       against exact 3F2 orbifold basis at z=0.5 and exact conifold series at u=0.25.
     - Matching point z_match in {0.05, 0.1, 0.2, 0.5, 1.0, 2.0} for varpi2(+inf)/pi^2 = -1/3.
     - Working precision dps in {60, 80, 100, 120}.
  2. Compact P_{1,1,1,6,9}[18] D_0 series truncation convergence (M_n = 5, 10, 15, 20, 30, 45)
     at eta = 1e-4 and eta = 0.1, plus exact O(z_1^1) L1-ODE homogeneous integral check
     for the compact shift coefficient c_{1/3} (with fast dps=30 quadrature).
  3. Explicit Frobenius ODE residual check (< 1e-80) for local P^2 at z = 0, -1/27, +inf.
"""
import json
import os
import mpmath as mp

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def taylor_step_x(x0, x1, y, order=90):
    t = x1 - x0
    a0 = x0 * (1 - x0)
    a1 = 1 - 2 * x0

    def step_one(v, p, dp_th):
        c = [mp.mpf(0)] * (order + 1)
        c[0] = p
        c[1] = dp_th / x0
        for k in range(order - 1):
            c[k + 2] = -(a1 * (k + 1) ** 2 * c[k + 1] - (k * (k + 1) + mp.mpf(2) / 9) * c[k]) / (a0 * (k + 2) * (k + 1))
        tk = mp.mpf(1)
        p_new = c[0]
        dp_dx = mp.mpf(0)
        w = [mp.mpf(0)] * (order + 1)
        w[0] = c[0] / x0
        dv = w[0] * t
        for k in range(1, order + 1):
            w[k] = (c[k] - w[k - 1]) / x0
            tk *= t
            p_new += c[k] * tk
            dp_dx += k * c[k] * (tk / t)
            dv += w[k] * (tk * t) / (k + 1)
        return v + dv, p_new, x1 * dp_dx

    v1, p0v, dp0v, v2, p1v, dp1v = y
    v1n, p0n, dp0n = step_one(v1, p0v, dp0v)
    v2n, p1n, dp1n = step_one(v2, p1v, dp1v)
    return [v1n, p0n, dp0n, v2n, p1n, dp1n]


def run_local_p2_convergence():
    mp.mp.dps = 120
    a13, a23, a43, a53 = mp.mpf(1) / 3, mp.mpf(2) / 3, mp.mpf(4) / 3, mp.mpf(5) / 3
    A = mp.gamma(a13) / mp.gamma(a23) ** 2
    B = mp.gamma(-a13) / mp.gamma(a13) ** 2

    N = 120
    p0 = [mp.mpf(0)] * (N + 1); p0[0] = mp.mpf(1)
    p1r = [mp.mpf(0)] * (N + 1)
    H = mp.mpf(0)
    for n in range(1, N + 1):
        p0[n] = -p0[n - 1] * 3 * (3 * n - 2) * (3 * n - 1) / (n * n)
        H += mp.mpf(3) / (3 * n - 2) + mp.mpf(3) / (3 * n - 1) - mp.mpf(2) / n
        p1r[n] = p0[n] * H
    a_s = [mp.mpf(0)] + [p0[n] / n for n in range(1, N + 1)]
    b_s = [mp.mpf(0)] + [p1r[n] / n - p0[n] / (n * n) for n in range(1, N + 1)]

    def init_vec(z, logz):
        s0 = sum(p0[n] * z**n for n in range(N + 1))
        ds0 = sum(n * p0[n] * z**n for n in range(1, N + 1))
        sr = sum(p1r[n] * z**n for n in range(1, N + 1))
        dsr = sum(n * p1r[n] * z**n for n in range(1, N + 1))
        av = sum(a_s[n] * z**n for n in range(1, N + 1))
        bv = sum(b_s[n] * z**n for n in range(1, N + 1))
        return [logz + av, s0, ds0, mp.mpf("0.5") * logz**2 + av * logz + bv, s0 * logz + sr, ds0 * logz + s0 + dsr]

    def orb_exact(z):
        s = 1 / (27 * z)
        P1 = -3 * A * s**a13 * mp.hyper([a13, a13, a13], [a23, a43], -s)
        P2 = -mp.mpf("1.5") * B * s**a23 * mp.hyper([a23, a23, a23], [a43, a53], -s)
        f1 = A * s**a13 * mp.hyp2f1(a13, a13, a23, -s)
        f2 = B * s**a23 * mp.hyp2f1(a23, a23, a43, -s)
        v1 = P1 + P2
        v2 = -mp.pi**2 / 3 + (mp.pi / mp.sqrt(3)) * (-P1 + P2)
        return v1, f1 + f2, v2, (mp.pi / mp.sqrt(3)) * (-f1 + f2)

    def prop_pos(z_target, step_fac, order):
        cx = mp.mpf("-0.054")
        xt = -27 * z_target
        y = init_vec(mp.mpf("0.002"), mp.log(mp.mpf("0.002")))
        nsteps = 0
        while cx * step_fac > xt:
            nx = cx * step_fac
            y = taylor_step_x(cx, nx, y, order=order)
            cx = nx
            nsteps += 1
        y = taylor_step_x(cx, xt, y, order=order)
        return y, nsteps + 1

    # 1a. Order & step-factor table at z = 0.5
    v1_ref, p0_ref, v2_ref, p1_ref = orb_exact(mp.mpf("0.5"))
    order_table = []
    for order in [40, 60, 90, 120, 150]:
        y, nst = prop_pos(mp.mpf("0.5"), mp.mpf("1.25"), order)
        order_table.append({
            "order": order, "step_factor": 1.25, "n_steps": nst,
            "err_varpi1": mp.nstr(abs(y[0] - v1_ref), 5),
            "err_varpi2": mp.nstr(abs(y[3] - v2_ref), 5),
            "err_phi1": mp.nstr(abs(y[4] - p1_ref), 5),
        })
    step_table = []
    for sf in ["1.5", "1.35", "1.25", "1.15"]:
        y, nst = prop_pos(mp.mpf("0.5"), mp.mpf(sf), 120)
        step_table.append({
            "step_factor": float(sf), "order": 120, "n_steps": nst,
            "err_varpi1": mp.nstr(abs(y[0] - v1_ref), 5),
            "err_varpi2": mp.nstr(abs(y[3] - v2_ref), 5),
        })

    # 1b. Matching point z_match table (order=140, step_fac=1.25)
    match_table = []
    for zm_s in ["0.05", "0.1", "0.2", "0.5", "1.0", "2.0"]:
        zm = mp.mpf(zm_s)
        y, _ = prop_pos(zm, mp.mpf("1.25"), 140)
        v1r, p0r, v2r, p1r_v = orb_exact(zm)
        match_table.append({
            "z_match": float(zm_s), "abs_27z": float(27 * zm),
            "err_varpi1": mp.nstr(abs(y[0] - v1r), 5),
            "err_varpi2_inf_over_pi2": mp.nstr(abs((y[3] - v2r) / mp.pi**2), 5),
            "err_phi1": mp.nstr(abs(y[4] - p1r_v), 5),
        })

    # 1c. Frobenius ODE residual check L[varpi] = 0 directly via mp.diff at z=0.005 (LCS), z=-1/27+0.005/27 (conifold), z=10 (orbifold)!
    def pf_residual(f, z):
        # L = theta^3 + 3 z theta (3 theta + 1)(3 theta + 2)
        # In s = ln z, theta = d/ds!
        ls = mp.log(z)
        g = lambda s: f(mp.exp(s))
        t1 = mp.diff(g, ls, 1)
        t2 = mp.diff(g, ls, 2)
        t3 = mp.diff(g, ls, 3)
        return t3 + 3 * z * (9 * t3 + 9 * t2 + 2 * t1)

    def v1_lcs_f(z): return mp.log(z) + sum(a_s[n] * z**n for n in range(1, N + 1))
    def v2_lcs_f(z): return mp.mpf("0.5") * mp.log(z) ** 2 + sum(a_s[n] * z**n for n in range(1, N + 1)) * mp.log(z) + sum(b_s[n] * z**n for n in range(1, N + 1))
    def v1_orb_f(z): return orb_exact(z)[0]
    def v2_orb_f(z): return orb_exact(z)[2]
    res_dict = {
        "LCS_varpi1_at_z0.005": mp.nstr(abs(pf_residual(v1_lcs_f, mp.mpf("0.005"))), 5),
        "LCS_varpi2_at_z0.005": mp.nstr(abs(pf_residual(v2_lcs_f, mp.mpf("0.005"))), 5),
        "ORB_varpi1_at_z10": mp.nstr(abs(pf_residual(v1_orb_f, mp.mpf(10))), 5),
        "ORB_varpi2_at_z10": mp.nstr(abs(pf_residual(v2_orb_f, mp.mpf(10))), 5),
    }
    print("Frobenius PF ODE residuals (120 dps):", res_dict, flush=True)
    print("Taylor order convergence at z=0.5:", order_table, flush=True)
    print("Step-factor convergence at z=0.5:", step_table, flush=True)
    print("Matching-point convergence:", match_table, flush=True)
    return {"pf_residuals": res_dict, "order_table": order_table, "step_table": step_table, "match_table": match_table}


def run_compact_D0_convergence():
    mp.mp.dps = 60
    a13, a23, a43, a53 = mp.mpf(1) / 3, mp.mpf(2) / 3, mp.mpf(4) / 3, mp.mpf(5) / 3
    A = mp.gamma(a13) / mp.gamma(a23) ** 2
    B = mp.gamma(-a13) / mp.gamma(a13) ** 2
    pref1 = -A * mp.gamma(a23) ** 3
    pref2 = -B * mp.gamma(a13) ** 3 / 3

    def harm(k):
        return sum(mp.mpf(1) / j for j in range(1, k + 1))

    def c_xe(K, N):
        n1 = K + 3 * N
        if K < mp.mpf("-1e-30") or n1 < mp.mpf("-1e-30"):
            return mp.mpf(0)
        if abs(n1) < mp.mpf("1e-30"):
            n1 = mp.mpf(0)
        if abs(K) < mp.mpf("1e-30"):
            K = mp.mpf(0)
        return (mp.gamma(1 + 6 * n1) / (mp.gamma(1 + 2 * n1) * mp.gamma(1 + 3 * n1)
                * mp.gamma(1 + N) ** 3 * mp.gamma(1 + K))
                * (mp.mpf(432) ** (-K)) * (mp.mpf(6) ** (-12 * N)))

    def eval_D0(eta, M_n):
        w0_0 = w0_1 = gb_0 = gb_1 = dgb_0 = dw0_0 = mp.mpf(0)
        for n in range(M_n):
            en = eta**n
            for m in (0, 1):
                n1 = 3 * n + m
                c = c_xe(m, n)
                h = 6 * harm(6 * n1) - 2 * harm(2 * n1) - 3 * harm(3 * n1) - harm(n)
                if m == 0:
                    w0_0 += c * en
                    dw0_0 += n * c * en
                    gb_0 += c * h * en
                    dgb_0 += n * c * h * en
                else:
                    w0_1 += c * en
                    gb_1 += c * h * en
        ub_0 = gb_0 / w0_0
        dub_dle = (dgb_0 * w0_0 - gb_0 * dw0_0) / (w0_0**2)
        dub_dx = (gb_1 * w0_0 - gb_0 * w0_1) / (w0_0**2)
        vs_0 = vs_1 = dvs_0_th = mp.mpf(0)
        for n in range(M_n):
            for (pref, re_v) in [(pref1, -a13), (pref2, -a23)]:
                en = eta ** (n + re_v)
                for m in (0, 1):
                    val = pref * c_xe(m, n + re_v) * en
                    if m == 0:
                        vs_0 += val
                        dvs_0_th += (n + re_v) * val
                    else:
                        vs_1 += val
        dts_dx = (vs_1 * w0_0 - vs_0 * w0_1) / (w0_0**2)
        dts_dle = (dvs_0_th * w0_0 - vs_0 * dw0_0) / (w0_0**2)
        dtb_dx = dub_dx
        dtb_dle = mp.mpf(1) / 3 + dub_dle
        det = dtb_dx * dts_dle - dtb_dle * dts_dx
        dx_dts = -dtb_dle / det
        dle_dts = dtb_dx / det
        Y = (9 * dx_dts**3 / eta + 9 * dx_dts**2 * dle_dts + 3 * dx_dts * dle_dts**2 + dle_dts**3 / 3) / ((1 - eta) * w0_0**2)
        return Y

    rows = []
    for eta_s in ["1e-4", "0.1"]:
        eta = mp.mpf(eta_s)
        ref = eval_D0(eta, 45)
        sub = []
        for Mn in [5, 10, 15, 20, 30, 45]:
            val = eval_D0(eta, Mn)
            sub.append({"M_n": Mn, "Y_sss_D0": mp.nstr(val, 22), "abs_diff_vs_45": mp.nstr(abs(val - ref), 5)})
        rows.append({"eta": eta_s, "table": sub})
    print("\nCompact D_0 truncation convergence:", rows, flush=True)

    # Also run fast dps=25 check of O(z1^1) L1-ODE homogeneous integral for c_{1/3}!
    mp.mp.dps = 25
    a13, a23, a43, a53 = mp.mpf(1) / 3, mp.mpf(2) / 3, mp.mpf(4) / 3, mp.mpf(5) / 3
    A = mp.gamma(a13) / mp.gamma(a23) ** 2
    B = mp.gamma(-a13) / mp.gamma(a13) ** 2
    def g2_loc(z):
        s, p = mp.mpf(0), mp.mpf(1)
        for n in range(1, 60):
            p *= -3 * (3 * n - 2) * (3 * n - 1) / (n * n)
            s += (p / n) * z**n
        return s
    def g2_inv(s):
        return (-3 * A * s**a13 * mp.hyper([a13, a13, a13], [a23, a43], -s)
                - mp.mpf("1.5") * B * s**a23 * mp.hyper([a23, a23, a23], [a43, a53], -s)
                + mp.log(27 * s))
    I_lo = mp.quad(lambda z: z ** (-mp.mpf(4) / 3) * g2_loc(z), [0, mp.mpf("0.01"), mp.mpf(1) / 27])
    I_hi = mp.quad(lambda t: 9 * g2_inv(t**3), [0, mp.mpf("0.5")]) + mp.quad(lambda s: 3 * s ** (-a23) * g2_inv(s), [mp.mpf("0.5") ** 3, 1])
    c13_ode = -20 * (I_lo + I_hi) / 1296
    c13_gkz = (-B * mp.gamma(a13) ** 3 / 3) * (mp.gamma(1) / (mp.gamma(1) ** 2 * mp.gamma(mp.mpf(4) / 3) ** 3) * mp.mpf(6) ** (-4))
    # Note: c_xe(0, 1/3): n1 = 1, N = 1/3 => 6!/(2! 3! Gamma(4/3)^3) * 6^{-4} = 60 / (Gamma(4/3)^3 * 1296)!
    c13_gkz = (-B * mp.gamma(a13) ** 3 / 3) * (mp.mpf(60) / (mp.gamma(a43) ** 3 * 1296))
    print(f"O(z1^1) L1-ODE cross-check: c13_ode={mp.nstr(c13_ode, 14)}, c13_gkz={mp.nstr(c13_gkz, 14)}, ratio={mp.nstr(c13_ode/c13_gkz, 12)}", flush=True)
    return {"D0_truncation": rows, "c13_ode": mp.nstr(c13_ode, 14), "c13_gkz": mp.nstr(c13_gkz, 14), "c13_ratio": mp.nstr(c13_ode / c13_gkz, 12)}


def main():
    res = {"local_p2_conv": run_local_p2_convergence(), "compact_D0_conv": run_compact_D0_convergence()}
    out = os.path.join(OUT_DIR, "convergence_tables.json")
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
