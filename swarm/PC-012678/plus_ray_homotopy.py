"""High-precision homotopy, interior-continuation, and branch-point analysis
for the Model 3a plus ray (m^2/H^2 = 20/9, |phi_0| = 0.8, H*y_f = 6, H = 1).

Demonstrates and quantifies:
1. Downward continuation of the straight plus ray x_a^+ = x_r + pi/2 from y = 6
   reaches y = 0 with |a| ~ 1.2493 (not a regular origin) and grows again for y < 0.
2. Tracing the real-negative-metric locus Gamma_+ = {Re(a) = 0, Im(a) < 0}
   downward from y = 6 terminates at a crunch branch point tau_2 ~ 2.8511 + 0.3090i,
   whereas Gamma_- = {Re(a) = 0, Im(a) > 0} connects smoothly to the regular SP tau = 0.
3. Between x_r and x_a^+, the upper continuation encounters two kinetic-dominated
   crunch branch points tau_1 ~ 2.2859 + 1.2345i and tau_2 ~ 2.8511 + 0.3090i
   (plus tau_3 ~ 3.6563 + 0.1640i beyond x_a^+), with a ~ c*(tau - tau_*)^{1/3}
   and phi ~ +-sqrt(2/3) log(tau - tau_*).
4. Reaching the plus asymptotic ray of Theorem 2 requires a connector in the
   upper homotopy class passing above Im(tau_1) ~ 1.2345 (e.g. Hy > 1.24).
   Passing below tau_1 (e.g. 0 -> x_a^+ -> x_a^+ + 6i along the real axis) or
   between tau_1 and tau_2 yields different analytic continuations at x_a^+ + 6i.

Writes data_plus_ray_homotopy.json alongside this script.
"""
import cmath
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

import complex_ode_models as cm
import complex_ode_study as study
from two_leg_check import THETA, XR, action, as_pair

V0_F = 3.0
M2_F = 20.0 / 9.0


def dop_seg(y_start, tau_start, tau_end, rtol=1e-13, atol=1e-13, min_a=1e-9):
    """Integrate Model 3a along a straight complex segment in double precision."""
    rem = tau_end - tau_start
    if abs(rem) < 1e-15:
        return y_start.copy(), True
    def rhs_fn(s, Y):
        av, dav, pv, dpv, _ = Y
        V = V0_F + 0.5 * M2_F * pv * pv
        ddav = -(av / 3.0) * (dpv * dpv + V)
        ddpv = -3.0 * (dav / av) * dpv + M2_F * pv
        dIv = 4.0 * np.pi**2 * av * (av * av * V - 3.0)
        return np.array([dav * rem, ddav * rem, dpv * rem, ddpv * rem, dIv * rem],
                        dtype=np.complex128)
    def small_a(s, Y):
        return abs(Y[0]) - min_a
    small_a.terminal = True
    def huge_p(s, Y):
        return 1e5 - abs(Y[2])
    huge_p.terminal = True
    sol = solve_ivp(rhs_fn, (0.0, 1.0), y_start, method="DOP853",
                    rtol=rtol, atol=atol, events=[small_a, huge_p])
    ok = sol.success and len(sol.t_events[0]) == 0 and len(sol.t_events[1]) == 0
    return sol.y[:, -1], ok


def check_rect_grid(st_xr6, xr_f, x0, x1, y0, y1, nx=18, ny=32):
    """Cross-check vertical vs horizontal integration across an interior grid."""
    xs = np.linspace(x0, x1, nx)
    ys = np.linspace(y1, y0, ny)
    st_top_x0, ok = dop_seg(st_xr6, complex(xr_f, 6.0), complex(x0, 6.0), rtol=1e-12, atol=1e-12)
    assert ok
    st_tl, ok = dop_seg(st_top_x0, complex(x0, 6.0), complex(x0, y1), rtol=1e-12, atol=1e-12)
    assert ok
    top_row = [st_tl]
    for ix in range(1, nx):
        st, ok = dop_seg(top_row[-1], complex(xs[ix - 1], y1), complex(xs[ix], y1), rtol=1e-12, atol=1e-12)
        assert ok
        top_row.append(st)
    grid = [[None] * nx for _ in range(ny)]
    min_a, max_phi = 1e9, 0.0
    for ix in range(nx):
        grid[0][ix] = top_row[ix]
        for iy in range(1, ny):
            st, ok = dop_seg(grid[iy - 1][ix], complex(xs[ix], ys[iy - 1]),
                             complex(xs[ix], ys[iy]), rtol=1e-12, atol=1e-12)
            assert ok
            grid[iy][ix] = st
            min_a = min(min_a, abs(st[0]))
            max_phi = max(max_phi, abs(st[2]))
    max_rel_a, max_rel_p = 0.0, 0.0
    for iy in range(1, ny):
        cur = grid[iy][0]
        for ix in range(1, nx):
            cur, ok = dop_seg(cur, complex(xs[ix - 1], ys[iy]), complex(xs[ix], ys[iy]), rtol=1e-12, atol=1e-12)
            assert ok
            ref = grid[iy][ix]
            max_rel_a = max(max_rel_a, abs(cur[0] - ref[0]) / max(1e-12, abs(ref[0])))
            max_rel_p = max(max_rel_p, abs(cur[2] - ref[2]) / max(1e-12, abs(ref[2])))
    return {"x_range": [float(x0), float(x1)], "y_range": [float(y0), float(y1)],
            "grid": [nx, ny], "min_abs_a": float(min_a), "max_abs_phi": float(max_phi),
            "max_rel_diff_a": float(max_rel_a), "max_rel_diff_phi": float(max_rel_p)}


def trace_gamma_plus(st_p6, xa_p_f):
    """Trace Gamma_+ = {Re(a)=0, Im(a)<0} downward from x_a^+ + 6i."""
    tau = complex(xa_p_f, 6.0)
    st = st_p6.copy()
    for _ in range(10):
        if abs(st[0].real) < 1e-13 * max(1.0, abs(st[0])):
            break
        dt = -st[0].real / st[1]
        st, ok = dop_seg(st, tau, tau + dt)
        assert ok
        tau += dt
    samples = []
    def record(t_v, s_v):
        samples.append({
            "tau": [float(t_v.real), float(t_v.imag)],
            "Im_a": float(s_v[0].imag),
            "Re_a": float(s_v[0].real),
            "abs_da": float(abs(s_v[1])),
            "phi": [float(s_v[2].real), float(s_v[2].imag)],
        })
    record(tau, st)
    targets = [50.0, 10.0, 4.0, 2.0, 1.0, 0.5, 0.2, 0.05, 0.005, 0.0005]
    t_idx = 0
    for _ in range(400):
        a, da = st[0], st[1]
        if abs(a) < 2e-4:
            break
        da_step = min(0.12 * max(abs(a), 0.25), 0.22 * abs(a))
        dt = (1j * da_step) / da  # moves Im(a) upward toward 0
        if abs(dt) > 0.15:
            dt *= 0.15 / abs(dt)
        st_new, ok = dop_seg(st, tau, tau + dt, min_a=1e-7)
        if not ok:
            break
        tau_new = tau + dt
        for _ in range(8):
            if abs(st_new[0].real) < 1e-13 * max(1.0, abs(st_new[0])):
                break
            corr = -st_new[0].real / st_new[1]
            if abs(corr) > 0.2:
                break
            st_new, ok2 = dop_seg(st_new, tau_new, tau_new + corr, min_a=1e-7)
            if not ok2:
                break
            tau_new += corr
        tau, st = tau_new, st_new
        while t_idx < len(targets) and abs(st[0].imag) <= targets[t_idx]:
            record(tau, st)
            t_idx += 1
    record(tau, st)
    return samples


def loop_monodromy_dop(st_xr4, xr_f, center, radius, start_ref):
    """Integrate a small CCW loop around a branch point in double precision."""
    st_top, ok1 = dop_seg(st_xr4, complex(xr_f, 4.0), complex(start_ref.real, 4.0))
    assert ok1
    st_ref, ok2 = dop_seg(st_top, complex(start_ref.real, 4.0), start_ref)
    assert ok2
    p0 = center + 1j * radius
    st0, ok3 = dop_seg(st_ref, start_ref, p0)
    assert ok3
    cur = st0.copy()
    prev = p0
    for k in range(1, 17):
        pt = center + radius * cmath.exp(1j * (math.pi / 2.0 + 2.0 * math.pi * k / 16.0))
        cur, ok = dop_seg(cur, prev, pt)
        assert ok
        prev = pt
    return {
        "center": [float(center.real), float(center.imag)],
        "radius": float(radius),
        "a_ratio_after_over_before": as_pair(cur[0] / st0[0]),
        "phi_shift_after_minus_before": as_pair(cur[2] - st0[2]),
        "abs_I_jump": float(abs(cur[4] - st0[4])),
    }


def main():
    mp.mp.dps = 42
    v0_mp = mp.mpf(3)
    m2_mp = mp.mpf(20) / 9
    sqrt6 = mp.sqrt(6)
    sqrt23 = mp.sqrt(mp.mpf(2) / 3)
    xr = mp.mpf(XR)
    th = mp.mpf(THETA)
    phi0 = mp.mpf("0.8") * mp.exp(1j * th)
    xa_m = xr - mp.pi / 2
    xa_p = xr + mp.pi / 2
    opts = dict(order=24, tol_exp=-30, max_step=mp.mpf("0.45"))

    def from_sp(wps, **kw):
        o = dict(opts)
        o.update(kw)
        return cm.integrate_quad_from_sp(phi0, v0_mp, m2_mp, wps, **o)[-1]

    def seg(st, target, **kw):
        o = dict(opts)
        o.update(kw)
        return cm.integrate_quad_segment(st, target, v0_mp, m2_mp, **o)

    print("1. Verifying fixed shot and upper/middle/lower continuations to x_a^+ + 6i...", flush=True)
    st_xr6 = from_sp([xr, xr + 6j])
    ep_res = [abs(float(mp.im(st_xr6[j]) / abs(st_xr6[j]))) for j in (1, 3)]
    assert max(ep_res) < 1e-23
    st_up_6 = seg(st_xr6, xa_p + 6j)
    st_up_2 = from_sp([xr, xr + 2j, xa_p + 2j, xa_p + 6j])
    st_up_13 = from_sp([xr, xr + mp.mpf("1.3") * 1j, xa_p + mp.mpf("1.3") * 1j, xa_p + 6j])
    st_up_diag = from_sp([xa_p + 4j, xa_p + 6j])

    upper_checks = {}
    for label, st in [("y_c_2p0", st_up_2), ("y_c_1p3", st_up_13), ("diag_0_to_xap4i_to_xap6i", st_up_diag)]:
        da = float(abs(st[1] - st_up_6[1]) / abs(st_up_6[1]))
        dp = float(abs(st[3] - st_up_6[3]) / abs(st_up_6[3]))
        dI = float(abs(st[5] - st_up_6[5]) / abs(st_up_6[5]))
        dR = float(abs(action(st) - action(st_up_6)))
        assert max(da, dp, dI) < 1e-25 and dR < 1e-18
        upper_checks[label] = {"rel_diff_a": da, "rel_diff_phi": dp, "rel_diff_I": dI, "abs_diff_R": dR}

    # Lower homotopy class: along real axis 0 -> x_a^+ -> x_a^+ + 6i, plus y_c = 0.5 and 1.2
    st_low_0 = from_sp([xa_p, xa_p + 6j])
    st_low_05 = from_sp([xr, xr + mp.mpf("0.5") * 1j, xa_p + mp.mpf("0.5") * 1j, xa_p + 6j])
    st_low_12 = from_sp([xr, xr + mp.mpf("1.2") * 1j, xa_p + mp.mpf("1.2") * 1j, xa_p + 6j])
    lower_checks = {}
    for label, st in [("y_c_0p5", st_low_05), ("y_c_1p2", st_low_12)]:
        da = float(abs(st[1] - st_low_0[1]) / abs(st_low_0[1]))
        dp = float(abs(st[3] - st_low_0[3]) / abs(st_low_0[3]))
        dI = float(abs(st[5] - st_low_0[5]) / abs(st_low_0[5]))
        assert max(da, dp, dI) < 1e-25
        lower_checks[label] = {"rel_diff_a": da, "rel_diff_phi": dp, "rel_diff_I": dI}

    # Check lower continuation at y = 12 to show asymptotic metric phase != +-pi/2
    st_low_12y = seg(st_low_0, xa_p + 12j)
    low_arg_y12_over_pi = float(mp.arg(st_low_12y[1]) / mp.pi)

    # Middle homotopy class: above tau_1, below tau_2
    st_mid = from_sp([xr, xr + mp.mpf("1.5") * 1j, mp.mpf("2.5") + mp.mpf("1.5") * 1j,
                      mp.mpf("2.5") + mp.mpf("0.1") * 1j, xa_p + mp.mpf("0.1") * 1j, xa_p + 6j])

    print("2. Following straight x = x_a^+ downward to y = 0 and y = -2...", flush=True)
    down_rows = []
    cur_st = st_up_6
    for yv in (6, 4, 2, 1, 0.5, 0.25, 0, -1, -2):
        if yv < 6:
            cur_st = seg(cur_st, xa_p + mp.mpf(str(yv)) * 1j)
        cres = float(abs(cm.constraint_res_quad(cur_st[1], cur_st[2], cur_st[3], cur_st[4],
                                                v0_mp, m2_mp)) / max(abs(cur_st[1])**2, mp.mpf(1)))
        assert cres < 1e-26
        down_rows.append({
            "y": float(yv), "a": as_pair(cur_st[1]), "abs_a": float(abs(cur_st[1])),
            "da": as_pair(cur_st[2]), "phi": as_pair(cur_st[3]),
            "constraint_rel": cres,
        })
    row_y0 = next(r for r in down_rows if r["y"] == 0.0)
    print(f"   At x_a^+ + 0i: |a| = {row_y0['abs_a']:.10f}, a = {row_y0['a']}", flush=True)
    assert abs(row_y0["abs_a"] - 1.2493030386) < 1e-7

    print("3. Pinpointing interior crunch branch points tau_1, tau_2, tau_3 in mpmath...", flush=True)
    st_xr4 = from_sp([xr, xr + 4j])
    def refine_bp(start_tau, guess_tau):
        st_b = seg(st_xr4, mp.mpc(mp.re(start_tau), 4))
        st_b = seg(st_b, start_tau)
        tau = guess_tau
        for _ in range(18):
            st_b = seg(st_b, tau, order=24, tol_exp=-30, max_step=mp.mpf("0.3"))
            dt = -st_b[1] / (3 * st_b[2])
            if abs(dt) < mp.mpf("1e-17"):
                tau_star = tau + dt
                return tau_star, st_b, tau
            damp = mp.mpf("0.97") if abs(dt) < mp.mpf("1e-3") else mp.mpf("0.85")
            tau = tau + damp * dt
        return tau - st_b[1] / (3 * st_b[2]), st_b, tau

    branch_points = {}
    for name, st_t, g_t, sgn in [
        ("tau_1", mp.mpc("2.29", "1.6"), mp.mpc("2.2859", "1.25"), -1),
        ("tau_2", mp.mpc("2.85", "0.8"), mp.mpc("2.8511", "0.33"), +1),
        ("tau_3", mp.mpc("3.66", "0.8"), mp.mpc("3.6563", "0.20"), -1),
    ]:
        t_star, st_n, t_n = refine_bp(st_t, g_t)
        a_n, da_n, p_n, dp_n = st_n[1], st_n[2], st_n[3], st_n[4]
        s_n = t_n - t_star
        ratio = a_n * dp_n / da_n
        s_dp = s_n * dp_n
        assert abs(ratio - sgn * sqrt6) < mp.mpf("1e-8")
        assert abs(s_dp - sgn * sqrt23) < mp.mpf("1e-7")
        branch_points[name] = {
            "tau": [mp.nstr(mp.re(t_star), 18), mp.nstr(mp.im(t_star), 18)],
            "tau_float": as_pair(t_star),
            "3_a2_da": as_pair(3 * a_n**2 * da_n),
            "a_dp_over_da": as_pair(ratio),
            "s_dp": as_pair(s_dp),
            "log_phi_sign": sgn,
            "sample_abs_s": float(abs(s_n)),
            "sample_abs_a": float(abs(a_n)),
            "sample_abs_phi": float(abs(p_n)),
        }
        print(f"   {name} = {mp.nstr(t_star, 16)}  (a*dp/da = {float(mp.re(ratio)):+.10f})", flush=True)

    print("4. Closed-loop checks (upper box and minus side) and Gamma_- to SP...", flush=True)
    # Upper box [x_r, x_a^+] x [1.25, 6] closed loop
    st_lp = seg(st_xr6, xa_p + 6j)
    st_lp = seg(st_lp, xa_p + mp.mpf("1.25") * 1j)
    st_lp = seg(st_lp, xr + mp.mpf("1.25") * 1j)
    st_lp = seg(st_lp, xr + 6j)
    up_loop = {
        "rel_diff_a": float(abs(st_lp[1] - st_xr6[1]) / abs(st_xr6[1])),
        "rel_diff_phi": float(abs(st_lp[3] - st_xr6[3]) / abs(st_xr6[3])),
        "rel_diff_I": float(abs(st_lp[5] - st_xr6[5]) / abs(st_xr6[5])),
    }
    assert max(up_loop.values()) < 1e-26

    # Minus side: downward continuation to x_a^- + 0i vs SP -> x_a^- + 0i
    st_m6 = seg(st_xr6, xa_m + 6j, order=26, tol_exp=-34)
    st_m0_down = seg(st_m6, xa_m + 0j, order=26, tol_exp=-34)
    st_m0_sp = from_sp([xa_m + 0j], order=26, tol_exp=-34)
    minus_closure = {
        "rel_diff_a": float(abs(st_m0_down[1] - st_m0_sp[1]) / abs(st_m0_sp[1])),
        "rel_diff_phi": float(abs(st_m0_down[3] - st_m0_sp[3]) / abs(st_m0_sp[3])),
        "abs_diff_I": float(abs(st_m0_down[5] - st_m0_sp[5])),
        "rel_diff_I_vs_I_at_y6": float(abs(st_m0_down[5] - st_m0_sp[5]) / abs(st_m6[5])),
    }
    print("   Minus closure:", minus_closure, flush=True)
    assert minus_closure["rel_diff_a"] < 1e-26
    assert minus_closure["rel_diff_phi"] < 1e-25
    assert minus_closure["rel_diff_I_vs_I_at_y6"] < 1e-28
    assert minus_closure["abs_diff_I"] < 1e-20

    # Gamma_- samples from y = 6 down to y = 0.01 approaching SP tau = 0
    V_sp = v0_mp + mp.mpf("0.5") * m2_mp * phi0**2
    gamma_minus = []
    for y_str, x_guess in [("6.0", "0.064788"), ("4.0", "0.064663"), ("2.0", "0.054777"),
                           ("1.0", "0.021237"), ("0.5", "0.003969"), ("0.1", "0.0000367"),
                           ("0.01", "3.687e-8")]:
        yv = mp.mpf(y_str)
        xv = mp.mpf(x_guess)
        for _ in range(8):
            st_g = from_sp([xv + 1j * yv])
            if abs(mp.re(st_g[1])) / abs(st_g[1]) < mp.mpf("1e-25"):
                break
            xv -= mp.re(st_g[1]) / mp.re(st_g[2])
        assert abs(mp.re(st_g[1])) / abs(st_g[1]) < mp.mpf("1e-24")
        gamma_minus.append({
            "y": float(yv), "x": float(xv), "b_h": float(mp.im(st_g[1])),
            "rel_Re_a": float(abs(mp.re(st_g[1])) / abs(st_g[1])),
            "da": as_pair(st_g[2]), "phi": as_pair(st_g[3]),
        })

    print("5. DOP853 cross-checks: Gamma_+ trace, interior grid scans, and loop monodromy...", flush=True)
    xr_f, th_f = float(xr), float(th)
    xa_m_f, xa_p_f = float(xa_m), float(xa_p)
    phi0_c = 0.8 * np.exp(1j * th_f)
    res_dop = study.dop853_quad(phi0_c, V0_F, M2_F, [complex(xr_f, 0.0), complex(xr_f, 6.0)])
    st_xr6_d = np.array(res_dop[-1][1:], dtype=np.complex128)
    st_p6_d, ok = dop_seg(st_xr6_d, complex(xr_f, 6.0), complex(xa_p_f, 6.0))
    assert ok
    st_xr4_d = np.array(study.dop853_quad(phi0_c, V0_F, M2_F, [complex(xr_f, 0.0), complex(xr_f, 4.0)])[-1][1:],
                        dtype=np.complex128)

    # Cross-check y=0 on straight plus ray between DOP853 and mpmath
    st_p0_d, ok = dop_seg(st_p6_d, complex(xa_p_f, 6.0), complex(xa_p_f, 0.0))
    assert ok
    dop_vs_mp_y0 = float(abs(st_p0_d[0] - complex(*row_y0["a"])) / row_y0["abs_a"])
    assert dop_vs_mp_y0 < 1e-11

    gamma_plus = trace_gamma_plus(st_p6_d, xa_p_f)
    tau2_c = complex(*branch_points["tau_2"]["tau_float"])
    gp_end = complex(*gamma_plus[-1]["tau"])
    gp_dist_tau2 = float(abs(gp_end - tau2_c))
    print(f"   Gamma_+ endpoint dist from tau_2 = {gp_dist_tau2:.3e}, |Im a| = {abs(gamma_plus[-1]['Im_a']):.3e}, |da| = {gamma_plus[-1]['abs_da']:.3e}", flush=True)
    assert gp_dist_tau2 < 1e-6 and gamma_plus[-1]["abs_da"] > 1e6

    # 42-digit mpmath verification of Gamma_+ approaching tau_2 along the
    # analytic cube-root ray tau - tau_2 ~ i * b_h^3 / (3 * a^2 * da|_{tau_2}).
    tau2_mp = mp.mpc(branch_points["tau_2"]["tau"][0], branch_points["tau_2"]["tau"][1])
    c2_3_mp = mp.mpc(*branch_points["tau_2"]["3_a2_da"])
    ray_dir_mp = 1j / c2_3_mp
    st_gp_top = seg(st_up_6, mp.mpc("2.85", "6.0"))
    st_gp_mid = seg(st_gp_top, mp.mpc("2.85", "0.8"))
    gp_mp_checks = []
    for idx in (7, 8, 9):
        samp = gamma_plus[idx]
        t_s = mp.mpc(samp["tau"][0], samp["tau"][1])
        st_s = seg(st_gp_mid, t_s, max_step=mp.mpf("0.15"))
        for _ in range(4):
            dt = -mp.re(st_s[1]) / st_s[2]
            if abs(dt) < mp.mpf("1e-26"):
                break
            t_s += dt
            st_s = seg(st_s, t_s, max_step=mp.mpf("0.1"))
        b_h = -mp.im(st_s[1])
        ratio = (t_s - tau2_mp) / (ray_dir_mp * b_h**3)
        diff_dop = float(abs(t_s - mp.mpc(*samp["tau"])))
        assert abs(mp.re(st_s[1]) / st_s[1]) < mp.mpf("1e-25")
        assert diff_dop < 1e-10
        gp_mp_checks.append({
            "Im_a": float(mp.im(st_s[1])),
            "rel_Re_a": float(abs(mp.re(st_s[1]) / st_s[1])),
            "abs_tau_mp_minus_dop": diff_dop,
            "s_over_analytic_cube_root_ray": as_pair(ratio),
            "abs_da": float(abs(st_s[2])),
            "phi": as_pair(st_s[3]),
        })
    assert abs(complex(*gp_mp_checks[-1]["s_over_analytic_cube_root_ray"]) - 1.0) < 1e-8
    print("   Gamma_+ mpmath check at Im(a) ~ -0.005: ratio =",
          gp_mp_checks[-1]["s_over_analytic_cube_root_ray"],
          "|tau_mp-dop| =", f"{gp_mp_checks[-1]['abs_tau_mp_minus_dop']:.3e}", flush=True)

    grids = {
        "upper_plus_box": check_rect_grid(st_xr6_d, xr_f, xr_f, xa_p_f, 1.25, 6.0, nx=18, ny=32),
        "minus_box": check_rect_grid(st_xr6_d, xr_f, xa_m_f, xr_f, 0.0, 6.0, nx=18, ny=32),
        "minus_near_sp_box": check_rect_grid(st_xr6_d, xr_f, 0.0, xa_m_f, 0.05, 6.0, nx=6, ny=24),
    }
    for k, g in grids.items():
        assert g["max_rel_diff_a"] < 1e-8 and g["max_rel_diff_phi"] < 1e-7

    monodromy = {
        "around_tau_1": loop_monodromy_dop(st_xr4_d, xr_f, complex(*branch_points["tau_1"]["tau_float"]), 0.15, 2.29 + 1.6j),
        "around_tau_2": loop_monodromy_dop(st_xr4_d, xr_f, complex(*branch_points["tau_2"]["tau_float"]), 0.15, 2.85 + 0.8j),
    }

    # Sharp DOP853 bracketing of the horizontal connector transition across Im(tau_1) ~ 1.23451
    st_low_d = np.array(study.dop853_quad(phi0_c, V0_F, M2_F, [complex(xa_p_f, 0.0), complex(xa_p_f, 6.0)])[-1][1:],
                        dtype=np.complex128)
    bracket = []
    for yc in (1.230, 1.234, 1.235, 1.240, 1.250):
        st_yc = np.array(study.dop853_quad(
            phi0_c, V0_F, M2_F, [complex(xr_f, 0.0), complex(xr_f, yc), complex(xa_p_f, yc), complex(xa_p_f, 6.0)])[-1][1:],
            dtype=np.complex128)
        du = float(abs(st_yc[0] - st_p6_d[0]) / abs(st_p6_d[0]))
        dl = float(abs(st_yc[0] - st_low_d[0]) / abs(st_low_d[0]))
        if yc < 1.2345:
            assert dl < 1e-10 and du > 1.0
        else:
            assert du < 1e-10 and dl > 1.0
        bracket.append({"y_c": yc, "rel_diff_vs_upper_a": du, "rel_diff_vs_lower_a": dl})

    out = {
        "description": "Homotopy, interior continuation, and branch-point checks for Model 3a (m^2/H^2=20/9, |phi_0|=0.8, y_f=6, H=1).",
        "shot": {"arg_phi_0": THETA, "x_r": XR, "x_a_minus": mp.nstr(xa_m, 18), "x_a_plus": mp.nstr(xa_p, 18),
                 "endpoint_relative_imaginary_parts": ep_res},
        "branch_points_upper_sheet": branch_points,
        "loop_monodromy_dop853": monodromy,
        "homotopy_classes_at_xap_plus_6i": {
            "upper_above_tau1_and_tau2": {
                "a": as_pair(st_up_6[1]), "abs_a": float(abs(st_up_6[1])),
                "phi": as_pair(st_up_6[3]), "R": as_pair(action(st_up_6)),
                "path_agreement_vs_yc6": upper_checks,
            },
            "lower_along_real_axis_below_tau1": {
                "a": as_pair(st_low_0[1]), "abs_a": float(abs(st_low_0[1])),
                "arg_a_over_pi": float(mp.arg(st_low_0[1]) / mp.pi),
                "arg_a_over_pi_at_y12": low_arg_y12_over_pi,
                "phi": as_pair(st_low_0[3]),
                "path_agreement_vs_real_axis": lower_checks,
            },
            "middle_above_tau1_below_tau2": {
                "a": as_pair(st_mid[1]), "abs_a": float(abs(st_mid[1])),
                "phi": as_pair(st_mid[3]),
            },
        },
        "straight_plus_ray_downward": {
            "rows": down_rows,
            "dop853_vs_mpmath_rel_diff_at_y0": dop_vs_mp_y0,
        },
        "gamma_minus_to_sp": {
            "Im_V_phi0_over_18": float(mp.im(V_sp) / 18),
            "samples": gamma_minus,
            "minus_down_vs_sp_closure": minus_closure,
        },
        "gamma_plus_to_tau2": {
            "endpoint_dist_to_tau2": gp_dist_tau2,
            "analytic_ray_i_over_3a2da": as_pair(ray_dir_mp),
            "mpmath_checks_near_tau2": gp_mp_checks,
            "samples": gamma_plus,
        },
        "upper_box_1p25_to_6_mpmath_loop": up_loop,
        "connector_height_bracket_dop853": bracket,
        "singularity_free_grid_checks_dop853": grids,
    }
    path = Path(__file__).with_name("data_plus_ray_homotopy.json")
    path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {path}", flush=True)


if __name__ == "__main__":
    main()
