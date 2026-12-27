"""Reproducible hybrid SciPy-DOP853 + high-precision mpmath Taylor ODE study
for PC-012678: Uniqueness of Euclidean AdS data in the holographic no-boundary proposal.

Uses SciPy DOP853 (double precision) for shooting and comparison, followed
by 42-56 digit mpmath Taylor integration for the saddle and its splits.
See two_leg_check.py for the separate fixed-shot UV comparison.

Units: 8*pi*G = 1, ds^2 = dtau^2 + a(tau)^2 dOmega_3^2.
Action: I_E = 4*pi^2 * int_C dtau a*(a^2*V(phi) - 3).
Single CPU thread (OMP_NUM_THREADS=1). Writes data_ode_models.json in same directory.
"""
import json
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
import mpmath as mp
import complex_ode_models as cm

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------- Fast complex DOP853 integrator for shooting & scans ----------------

def dop853_quad(phi0, V0, m2, waypoints, rtol=1e-13, atol=1e-13):
    """Integrate quadratic-potential Einstein-scalar EOM along piecewise-linear waypoints."""
    tau0 = waypoints[0]
    h_mag = min(abs(tau0), 0.05)
    t_cur = tau0 * (h_mag / abs(tau0))
    # Regular SP series through degree ten.
    a_c = np.zeros(11, dtype=np.complex128)
    p_c = np.zeros(11, dtype=np.complex128)
    dp_c = np.zeros(11, dtype=np.complex128)
    p2_c = np.zeros(11, dtype=np.complex128)
    a_c[1] = 1.0
    p_c[0] = phi0
    p2_c[0] = phi0 * phi0
    for n in range(1, 10):
        sa = 0j
        for j in range(n):
            k = n - 1 - j
            fk = (V0 if k == 0 else 0.0) + 0.5 * m2 * p2_c[k] + sum(dp_c[i] * dp_c[k - i] for i in range(k + 1))
            sa += a_c[j] * fk
        a_c[n + 1] = -sa / (3.0 * n * (n + 1))
        rhs = 0j
        for j in range(2, n + 1):
            m = n - j
            if m + 2 <= n:
                rhs += a_c[j] * (m + 1) * (m + 2) * p_c[m + 2]
        for j in range(1, n):
            rhs += 3.0 * (j + 1) * a_c[j + 1] * dp_c[n - j]
        for j in range(1, n + 1):
            rhs -= m2 * a_c[j] * p_c[n - j]
        p_c[n + 1] = -rhs / ((n + 1) * (n + 3))
        dp_c[n] = (n + 1) * p_c[n + 1]
        p2_c[n + 1] = sum(p_c[i] * p_c[n + 1 - i] for i in range(n + 2))
    # Eval at t_cur
    hp = t_cur ** np.arange(11)
    a = np.dot(a_c, hp)
    da = np.dot(a_c[1:] * np.arange(1, 11), t_cur ** np.arange(10))
    p = np.dot(p_c, hp)
    dp = np.dot(p_c[1:] * np.arange(1, 11), t_cur ** np.arange(10))
    # Integrate the same power series for the SP action. In particular,
    # the cubic coefficient of -3*a contributes to the t_cur^4 term.
    V_c = (0.5*m2) * np.convolve(p_c, p_c)[:11]
    V_c[0] += V0
    a3_c = np.convolve(np.convolve(a_c, a_c), a_c)[:11]
    F_c = np.convolve(a3_c, V_c)[:11] - 3*a_c
    I = 4*np.pi**2 * t_cur * np.dot(F_c / np.arange(1, 12), hp)
    y = np.array([a, da, p, dp, I], dtype=np.complex128)
    out = []
    for target in waypoints:
        rem = target - t_cur
        if abs(rem) > 1e-15:
            def rhs_fn(s, Y):
                av, dav, pv, dpv, _ = Y
                V = V0 + 0.5 * m2 * pv * pv
                ddav = -(av / 3.0) * (dpv * dpv + V)
                ddpv = -3.0 * (dav / av) * dpv + m2 * pv
                dIv = 4.0 * np.pi**2 * av * (av * av * V - 3.0)
                return np.array([dav * rem, ddav * rem, dpv * rem, ddpv * rem, dIv * rem], dtype=np.complex128)
            sol = solve_ivp(rhs_fn, (0.0, 1.0), y, method="DOP853", rtol=rtol, atol=atol)
            if not sol.success:
                raise RuntimeError(f"DOP853 failed toward {target}: {sol.message}")
            y = sol.y[:, -1]
            t_cur = target
        out.append((t_cur, y[0], y[1], y[2], y[3], y[4]))
    return out


def shoot_fast_quad(phi0_abs, V0, m2, y_end, guess=None):
    """Fast 13-digit shooting via DOP853 + scipy.optimize.root with conservative trust region."""
    if guess is None:
        Heff = np.sqrt(V0 + 0.5 * m2 * phi0_abs**2) / np.sqrt(3.0)
        guess = (-0.05 * m2 * phi0_abs / (3.0 * Heff**2), np.pi / (2.0 * Heff))
    def f(x):
        th, xr = float(x[0]), float(x[1])
        ph0 = phi0_abs * np.exp(1j * th)
        _, a, _, p, _, _ = dop853_quad(ph0, V0, m2, [complex(xr, 0.0), complex(xr, y_end)])[-1]
        return [a.imag / max(abs(a), 1.0), p.imag / max(abs(p), 1e-8)]
    sol = root(f, list(guess), method="hybr", tol=1e-13, options={"factor": 0.2})
    th, xr = float(sol.x[0]), float(sol.x[1])
    ph0 = phi0_abs * np.exp(1j * th)
    _, a, da, p, dp, I = dop853_quad(ph0, V0, m2, [complex(xr, 0.0), complex(xr, y_end)])[-1]
    if max(abs(a.imag)/max(abs(a),1.), abs(p.imag)/max(abs(p),1.e-8)) > 1.e-9:
        raise RuntimeError("DOP853 endpoint reality residual too large")
    return th, xr, a, da, p, dp, I


# ---------------- High-precision mpmath polish helpers ----------------

def polish_nb_saddle(phi0_abs, V0, m2, y_end, th_f, xr_f, order=24, tol_exp=-28):
    """1-2 Newton polish steps from a 13-digit DOP853 guess."""
    th, xr = mp.mpf(repr(float(th_f))), mp.mpf(repr(float(xr_f)))
    eps = mp.mpf('1e-12')
    def res(t_v, x_v):
        ph0 = phi0_abs * mp.exp(1j * t_v)
        st = cm.integrate_quad_from_sp(ph0, V0, m2, [x_v, x_v + 1j * y_end],
                                       order=order, tol_exp=tol_exp, max_step=mp.mpf('0.8'))[-1]
        return mp.im(st[1]) / max(abs(st[1]), mp.mpf('1')), mp.im(st[3]) / max(abs(st[3]), mp.mpf('1e-8')), st
    for _ in range(3):
        f0, f1, st = res(th, xr)
        if max(abs(f0), abs(f1)) < mp.mpf('1e-22'):
            break
        f0t, f1t, _ = res(th + eps, xr)
        f0x, f1x, _ = res(th, xr + eps)
        J00, J10 = (f0t - f0) / eps, (f1t - f1) / eps
        J01, J11 = (f0x - f0) / eps, (f1x - f1) / eps
        det = J00 * J11 - J01 * J10
        th -= (J11 * f0 - J01 * f1) / det
        xr -= (-J10 * f0 + J00 * f1) / det
    else:
        f0, f1, st = res(th, xr)
    cres = abs(cm.constraint_res_quad(st[1], st[2], st[3], st[4], V0, m2)) / max(abs(st[1])**2, mp.mpf('1'))
    if max(abs(f0), abs(f1)) > mp.mpf("1e-20"):
        raise RuntimeError("Newton polish failed the endpoint reality test")
    return {"theta0": th, "x_r": xr, "phi0": phi0_abs * mp.exp(1j * th),
            "state": st, "Im_a_rel": abs(f0), "Im_p_rel": abs(f1), "constraint_rel": cres}


def extract_ct_quad(a, p, lam_m):
    """Minimal local counterterm I_ct matching I_E = 4*pi^2 int a*(a^2*V-3) dtau."""
    return -2 * mp.pi**2 * 1j * (2 * a**3 - 3 * a + mp.mpf('0.5') * lam_m * a**3 * p**2)


def find_real_eads_at_y_fast(phi0, V0, m2, x_init, y_val):
    ph0_c = complex(float(mp.re(phi0)), float(mp.im(phi0)))
    V0_f, m2_f = float(V0), float(m2)
    yv = float(y_val)
    def f_fast(x):
        return dop853_quad(ph0_c, V0_f, m2_f, [complex(float(x[0]), yv)])[-1][1].real
    x_f = float(root(f_fast, [float(x_init)], tol=1e-13).x[0])
    x = mp.mpf(repr(x_f))
    dx = mp.mpf('1e-12')
    for _ in range(3):
        st = cm.integrate_quad_from_sp(phi0, V0, m2, [x + 1j * y_val],
                                       order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
        r0 = mp.re(st[1])
        if abs(r0) / abs(st[1]) < mp.mpf('1e-22'):
            break
        st1 = cm.integrate_quad_from_sp(phi0, V0, m2, [x + dx + 1j * y_val],
                                        order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
        x -= r0 * dx / (mp.re(st1[1]) - r0)
    else:
        st = cm.integrate_quad_from_sp(phi0, V0, m2, [x + 1j * y_val],
                                       order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
    return x, st


def find_real_eads_matched_b_fast(phi0, V0, m2, x_init, y_init, b_target):
    ph0_c = complex(float(mp.re(phi0)), float(mp.im(phi0)))
    V0_f, m2_f, bt_f = float(V0), float(m2), float(b_target)
    def f_fast(v):
        a = dop853_quad(ph0_c, V0_f, m2_f, [complex(float(v[0]), float(v[1]))])[-1][1]
        return [a.real / bt_f, (a.imag - bt_f) / bt_f]
    sol = root(f_fast, [float(x_init), float(y_init)], tol=1e-13).x
    x, y = mp.mpf(repr(float(sol[0]))), mp.mpf(repr(float(sol[1])))
    eps = mp.mpf('1e-12')
    for _ in range(3):
        st = cm.integrate_quad_from_sp(phi0, V0, m2, [x + 1j * y],
                                       order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
        f0, f1 = mp.re(st[1]) / b_target, (mp.im(st[1]) - b_target) / b_target
        if max(abs(f0), abs(f1)) < mp.mpf('1e-22'):
            break
        ax = cm.integrate_quad_from_sp(phi0, V0, m2, [x + eps + 1j * y],
                                       order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1][1]
        ay = cm.integrate_quad_from_sp(phi0, V0, m2, [x + 1j * (y + eps)],
                                       order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1][1]
        J00, J10 = mp.re(ax - st[1]) / (eps * b_target), mp.im(ax - st[1]) / (eps * b_target)
        J01, J11 = mp.re(ay - st[1]) / (eps * b_target), mp.im(ay - st[1]) / (eps * b_target)
        det = J00 * J11 - J01 * J10
        x -= (J11 * f0 - J01 * f1) / det
        y -= (-J10 * f0 + J00 * f1) / det
    else:
        st = cm.integrate_quad_from_sp(phi0, V0, m2, [x + 1j * y],
                                       order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
    return x, y, st


# ---------------- Individual model drivers ----------------

def run_model_3a():
    print("\n=== Model 3a: m^2 = 20/9 (lam_- = 4/3, lam_+ = 5/3) ===", flush=True)
    t0 = time.time()
    mp.mp.dps = 42
    V0, m2 = mp.mpf(3), mp.mpf(20) / 9
    q = mp.sqrt(1 - 4 * m2 / 9)
    lam_m, lam_p = mp.mpf(3) * (1 - q) / 2, mp.mpf(3) * (1 + q) / 2
    phi0_abs, y_f = mp.mpf('0.8'), mp.mpf('6.0')

    th_f, xr_f, a_dop, _, p_dop, _, I_dop = shoot_fast_quad(0.8, 3.0, 20.0 / 9.0, 6.0, guess=(-2.23, 1.63))
    s = polish_nb_saddle(phi0_abs, V0, m2, y_f, th_f, xr_f, order=24, tol_exp=-28)
    phi0, xr, st_f = s["phi0"], s["x_r"], s["state"]
    xa = xr - mp.pi / 2
    b, chi, I_tot = mp.re(st_f[1]), mp.re(st_f[3]), st_f[5]
    # Separate finite-endpoint shot at y_f=10.
    th_10, xr_10, a_10, _, p_10, _, _ = shoot_fast_quad(0.8, 3.0, 20.0 / 9.0, 10.0, guess=(th_f, xr_f))
    # Linear test-field limit check at |phi0| = 0.01 against exact 2F1(lam_-, lam_+; 2; sin^2(tau/2))
    th_lin, xr_lin, _, _, p_lin, _, _ = shoot_fast_quad(0.01, 3.0, 20.0 / 9.0, 6.0, guess=(-2.09, 1.57))
    ph0_lin = mp.mpf('0.01') * mp.exp(1j * mp.mpf(repr(th_lin)))
    tau_lin = mp.mpf(repr(xr_lin)) + 6j
    z_lin = mp.sin(tau_lin / 2)**2
    p_2f1 = ph0_lin * mp.hyp2f1(lam_m, lam_p, mp.mpf(2), z_lin)
    p_lin_vs_2f1 = mp.nstr(abs(p_2f1 - p_lin) / abs(p_lin), 8)
    dop_vs_mp = {
        "a_rel": mp.nstr(abs(st_f[1] - a_dop) / abs(st_f[1]), 6),
        "phi_rel": mp.nstr(abs(st_f[3] - p_dop) / abs(st_f[3]), 6),
        "I_rel": mp.nstr(abs(st_f[5] - I_dop) / abs(st_f[5]), 6),
    }
    print(f"  Shot: th0={mp.nstr(s['theta0'],12)} xr={mp.nstr(xr,12)} b={mp.nstr(b,12)} chi={mp.nstr(chi,12)} "
          f"Im_a={mp.nstr(s['Im_a_rel'],4)} DOP_vs_mp={dop_vs_mp['a_rel']} ({time.time()-t0:.1f}s)", flush=True)

    # Estimate c_r, alpha_r, beta_r using the two modes at y=22.
    st_far = cm.integrate_quad_segment(st_f, xr + 22j, V0, m2, order=28,
                                       tol_exp=-32, max_step=mp.mpf('0.45'))
    u = mp.exp(-22)
    py = 1j*st_far[4]
    alpha_r = (py + lam_p*st_far[3])/((lam_p-lam_m)*u**lam_m)
    beta_r = -(py + lam_m*st_far[3])/((lam_p-lam_m)*u**lam_p)
    c_r = st_far[1]*u
    c_r /= 1 + u**2/(4*c_r**2) - alpha_r**2*u**(2*lam_m)/8
    tilde_alpha_dS = abs(c_r)**lam_m * alpha_r
    tilde_alpha_h = tilde_alpha_dS * mp.exp(-1j * mp.pi * lam_m / 2)
    print(f"  Asym: c_r={mp.nstr(c_r,14)} alpha_r={mp.nstr(alpha_r,14)} beta_r={mp.nstr(beta_r,14)}", flush=True)

    # 3-path Cauchy invariance check (using EAdS L-contour and direct diagonal!)
    st_p2 = cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 4j, xr + 4j, xr + 1j * y_f],
                                      order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
    st_p3 = cm.integrate_quad_from_sp(phi0, V0, m2, [xr + 1j * y_f],
                                      order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
    path_check = {
        "dS_L_vs_EAdS_L_I_rel": mp.nstr(abs(I_tot - st_p2[5]) / abs(I_tot), 8),
        "dS_L_vs_direct_I_rel": mp.nstr(abs(I_tot - st_p3[5]) / abs(I_tot), 8),
        "dS_L_vs_EAdS_L_a_rel": mp.nstr(abs(st_f[1] - st_p2[1]) / abs(st_f[1]), 8),
    }

    # Vertical splits S1 & S2: y_h = 2, 3, 4, 5, 6, 7, 8, 9
    vert_splits = []
    tchi_S1 = None
    prev_st = None
    for yh in [mp.mpf(k) for k in [2, 3, 4, 5, 6, 7, 8, 9]]:
        if prev_st is None:
            st_a = cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 1j * yh],
                                             order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
        else:
            st_a = cm.integrate_quad_segment(prev_st, xa + 1j * yh, V0, m2,
                                             order=24, tol_exp=-28, max_step=mp.mpf('0.8'))
        prev_st = st_a
        st_b = cm.integrate_quad_segment(st_a, xr + 1j * yh, V0, m2,
                                         order=24, tol_exp=-28, max_step=mp.mpf('0.8'))
        aa, pa, Ia = st_a[1], st_a[3], st_a[5]
        Ih = st_b[5] - Ia
        Ict_a = extract_ct_quad(aa, pa, lam_m)
        I_reg_a = Ia + Ict_a
        bh = abs(aa)
        tchi = bh**lam_m * pa
        if int(yh) == 6:
            tchi_S1 = tchi
        tchi_diff = tchi - tilde_alpha_h
        tchi_pred = abs(c_r)**lam_m * beta_r * mp.exp(-1j * mp.pi * lam_p / 2) * mp.exp(-(lam_p - lam_m) * yh)
        re_a_actual = mp.re(aa) / mp.im(aa)
        # Include the small finite-shot phase of c_r and both modes.
        L = -yh - 1j*mp.pi/2
        a_pred = c_r * mp.exp(-L) * (1 + mp.exp(2*L)/(4*c_r**2)
                  - alpha_r**2 * mp.exp(2*lam_m*L)/8
                  - m2*alpha_r*beta_r * mp.exp(3*L)/9
                  - beta_r**2 * mp.exp(2*lam_p*L)/8)
        re_a_pred = mp.re(a_pred) / mp.im(a_pred)
        vert_splits.append({
            "y_h": float(yh),
            "b_h_mag": mp.nstr(bh, 16),
            "b_h_over_b": mp.nstr(bh / b, 10),
            "Re_a_over_Im_a": mp.nstr(re_a_actual, 10),
            "Re_a_over_Im_a_pred": mp.nstr(re_a_pred, 10),
            "chi_h": mp.nstr(pa, 16),
            "tilde_chi_h": mp.nstr(tchi, 16),
            "tilde_chi_err_abs": mp.nstr(abs(tchi_diff), 10),
            "tilde_chi_err_pred_rel": mp.nstr(abs(tchi_diff - tchi_pred) / abs(tchi_diff), 6),
            "Re_I_reg_a": mp.nstr(mp.re(I_reg_a), 16),
            "Im_I_reg_a": mp.nstr(mp.im(I_reg_a), 16),
            "Re_I_reg_minus_Re_Itot_y6": mp.nstr(mp.re(I_reg_a - I_tot), 10),
            "Re_Ih_minus_Re_Ict_a": mp.nstr(mp.re(Ih - Ict_a), 10),
        })

    # Real-3-metric EAdS locus splits S3 (b_h = b) and S4 (y_h = y_f = 6)
    xa_y6, st_e6 = find_real_eads_at_y_fast(phi0, V0, m2, xa, y_f)
    xa_b, ya_b, st_eb = find_real_eads_matched_b_fast(phi0, V0, m2, xa, y_f, b)
    tchi_S3 = mp.im(st_eb[1])**lam_m * st_eb[3]
    tchi_S4 = mp.im(st_e6[1])**lam_m * st_e6[3]
    tchi_local = (b**lam_m * chi) * mp.exp(-1j * mp.pi * lam_m / 2)
    nl_pred = (abs(c_r)**lam_m * beta_r * mp.exp(-1j * mp.pi * lam_m / 2)
               * (mp.exp(-1j * mp.pi * (lam_p - lam_m) / 2) - 1) * mp.exp(-(lam_p - lam_m) * y_f))
    real_eads_splits = {
        "S4_y6_on_Gamma_EAdS": {
            "x_a": mp.nstr(xa_y6, 16), "x_a_minus_vert": mp.nstr(xa_y6 - xa, 10),
            "b_h": mp.nstr(mp.im(st_e6[1]), 16), "Re_a": mp.nstr(mp.re(st_e6[1]), 6),
            "chi_h": mp.nstr(st_e6[3], 16), "tilde_chi_h": mp.nstr(tchi_S4, 16),
            "diff_vs_S1_tilde_chi_h": mp.nstr(tchi_S4 - tchi_S1, 10),
        },
        "S3_matched_bh_eq_b": {
            "x_a": mp.nstr(xa_b, 16), "x_a_minus_vert": mp.nstr(xa_b - xa, 10),
            "y_a": mp.nstr(ya_b, 16), "y_a_minus_yf": mp.nstr(ya_b - y_f, 10),
            "b_h": mp.nstr(mp.im(st_eb[1]), 16), "Re_a": mp.nstr(mp.re(st_eb[1]), 6),
            "chi_h": mp.nstr(st_eb[3], 16), "tilde_chi_h": mp.nstr(tchi_S3, 16),
            "diff_vs_S1_tilde_chi_h": mp.nstr(tchi_S3 - tchi_S1, 10),
            "diff_vs_local_cont_tilde_chi": mp.nstr(tchi_S3 - tchi_local, 10),
            "nonlocal_beta_pred": mp.nstr(nl_pred, 10),
        },
    }

    # Compare two paths in the upper homotopy class to x_a^+ + 6i. Both
    # pass above the interior branch points near 2.29+1.23i and 2.85+0.31i
    # (the diagonal to x_a^+ + 4i crosses x=2.29 at y~2.85). See
    # plus_ray_homotopy.py for the lower real-axis homotopy class and branch points.
    xa_plus = xr + mp.pi / 2
    st_p_via_dS = cm.integrate_quad_from_sp(phi0, V0, m2, [xr + 6j, xa_plus + 6j],
                                            order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
    opp_leg = {
        "y_h": 6,
        "cutoff_note": "Regulated action at y_h=6 only. Both UV limits are in data_two_legs.json.",
        "homotopy_note": "Both routes (via x_r+6i and diagonal 0->x_a^+ + 4i->x_a^+ + 6i) lie in the upper homotopy class passing above the interior branch points near 2.29+1.23i and 2.85+0.31i; see data_plus_ray_homotopy.json.",
        "a_at_xa_plus_y6": mp.nstr(st_p_via_dS[1], 14),
        "chi_at_xa_plus_y6": mp.nstr(st_p_via_dS[3], 14),
        "tilde_chi_h_plus": mp.nstr(abs(st_p_via_dS[1])**lam_m * st_p_via_dS[3], 14),
        "tilde_alpha_h_plus_estimate": mp.nstr(tilde_alpha_dS * mp.exp(1j * mp.pi * lam_m / 2), 14),
        "I_reg_plus": mp.nstr(st_p_via_dS[5] + extract_ct_quad(st_p_via_dS[1], st_p_via_dS[3], lam_m), 14),
    }
    try:
        st_p_via_diag = cm.integrate_quad_from_sp(phi0, V0, m2, [xa_plus + 4j, xa_plus + 6j],
                                                  order=24, tol_exp=-26, max_step=mp.mpf('0.6'))[-1]
        opp_leg["upper_homotopy_diagonal_agreed"] = True
        reg1 = st_p_via_diag[5] + extract_ct_quad(st_p_via_diag[1], st_p_via_diag[3], lam_m)
        reg2 = st_p_via_dS[5] + extract_ct_quad(st_p_via_dS[1], st_p_via_dS[3], lam_m)
        opp_leg["diff_R_abs"] = mp.nstr(abs(reg1 - reg2), 8)
        opp_leg["diff_diag_vs_dS_a_rel"] = mp.nstr(abs(st_p_via_diag[1] - st_p_via_dS[1]) / abs(st_p_via_dS[1]), 8)
        opp_leg["diff_diag_vs_dS_I_rel"] = mp.nstr(abs(st_p_via_diag[5] - st_p_via_dS[5]) / abs(st_p_via_dS[5]), 8)
    except Exception as e:
        opp_leg["upper_homotopy_diagonal_agreed"] = False
        opp_leg["error"] = str(e)[:120]

    # Angle-shift test S5: fixed dx = 0.1 vs decaying dx = 0.5*exp(-yh)
    angle_splits = []
    for label, dx_fn in [("fixed dx=0.1", lambda yv: mp.mpf('0.1')),
                         ("decaying dx=0.5*exp(-yh)", lambda yv: mp.mpf('0.5') * mp.exp(-yv))]:
        for yv in [mp.mpf(4), mp.mpf(6), mp.mpf(8)]:
            dx = dx_fn(yv)
            st_s = cm.integrate_quad_from_sp(phi0, V0, m2, [xa + dx + 1j * yv],
                                             order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
            tchi = abs(st_s[1])**lam_m * st_s[3]
            angle_splits.append({
                "label": label, "y_h": float(yv), "dx": mp.nstr(dx, 8),
                "a_phase_over_pi": mp.nstr(mp.arg(st_s[1]) / mp.pi, 10),
                "ratio_to_tilde_alpha_h": mp.nstr(tchi / tilde_alpha_h, 10),
                "exp_i_lam_dx": mp.nstr(mp.exp(1j * lam_m * dx), 10),
            })

    # Convergence table (order p = 16, 24, 32, 40 at tau_a = xa + 6i, dps=50!)
    print("  Computing Taylor-order convergence table (p=16,24,32,40)...", flush=True)
    mp.mp.dps = 50
    ref = cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 6j], order=40, tol_exp=-44, max_step=mp.mpf('0.6'))[-1]
    conv_table = []
    for p_ord, te in [(16, -18), (24, -26), (32, -36), (40, -44)]:
        st_c = cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 6j], order=p_ord, tol_exp=te, max_step=mp.mpf('0.8'))[-1]
        cres = abs(cm.constraint_res_quad(st_c[1], st_c[2], st_c[3], st_c[4], V0, m2)) / abs(st_c[1])**2
        R_ref = ref[5] + extract_ct_quad(ref[1], ref[3], lam_m)
        R_c = st_c[5] + extract_ct_quad(st_c[1], st_c[3], lam_m)
        conv_table.append({
            "R_abs_err_vs_p40": mp.nstr(abs(R_c - R_ref), 6),
            "order": p_ord, "tol_exp": te,
            "a_rel_err_vs_p40": mp.nstr(abs(st_c[1] - ref[1]) / abs(ref[1]), 6),
            "phi_rel_err_vs_p40": mp.nstr(abs(st_c[3] - ref[3]) / abs(ref[3]), 6),
            "I_rel_err_vs_p40": mp.nstr(abs(st_c[5] - ref[5]) / abs(ref[5]), 6),
            "constraint_rel": mp.nstr(cres, 6),
        })
    mp.mp.dps = 42

    # Auxiliary samples. No inference about the global number of saddles.
    scan = []
    g = (-2.09, 1.57)
    for p0v in [0.1, 0.3, 0.5, 0.8, 1.2, 1.6, 2.0]:
        try:
            th_i, xr_i, a_i, _, p_i, _, I_i = shoot_fast_quad(p0v, 3.0, 20.0 / 9.0, 6.0, guess=g)
            g = (th_i, xr_i)
            scan.append({
                "phi0_abs": p0v, "theta0": round(th_i, 10), "x_r": round(xr_i, 10),
                "b": float(f"{a_i.real:.10g}"), "chi": float(f"{p_i.real:.10g}"),
                "tilde_alpha_approx": float(f"{(a_i.real**(4/3))*p_i.real:.10g}"),
                "Re_I": float(f"{I_i.real:.10g}"),
            })
        except Exception as e:
            scan.append({"phi0_abs": p0v, "error": str(e)[:60]})

    print(f"  Model 3a complete ({time.time()-t0:.1f}s)", flush=True)
    return {
        "m2": "20/9", "lam_m": "4/3", "lam_p": "5/3", "phi0_abs": "0.8", "y_f": "6.0",
        "theta0": mp.nstr(s["theta0"], 18), "x_r": mp.nstr(xr, 18),
        "theta0_at_y10": round(th_10, 12), "x_r_at_y10": round(xr_10, 12),
        "lin_phi0_0p01_vs_2F1_rel": p_lin_vs_2f1,
        "b": mp.nstr(b, 20), "chi": mp.nstr(chi, 20),
        "Im_a_rel": mp.nstr(s["Im_a_rel"], 6), "Im_p_rel": mp.nstr(s["Im_p_rel"], 6),
        "constraint_rel": mp.nstr(s["constraint_rel"], 6),
        "DOP853_vs_mpmath": dop_vs_mp,
        "I_tot_re_y6": mp.nstr(mp.re(I_tot), 20), "I_tot_im_y6": mp.nstr(mp.im(I_tot), 20),
        "extraction_height": 22,
        "c_r": mp.nstr(c_r, 16), "alpha_r": mp.nstr(alpha_r, 16), "beta_r": mp.nstr(beta_r, 16),
        "tilde_alpha_dS_estimate": mp.nstr(tilde_alpha_dS, 16),
        "tilde_alpha_h_estimate": mp.nstr(tilde_alpha_h, 16),
        "path_independence": path_check,
        "vertical_splits": vert_splits,
        "real_eads_splits": real_eads_splits,
        "opposite_leg_xa_plus": opp_leg,
        "angle_splits": angle_splits,
        "convergence_table": conv_table,
        "global_scan_dop853": scan,
    }



def run_model_3b():
    """Resonant m^2=5/4. Retain complex FG coefficients before subtraction.

    The reference heights 44 and 48 are well above all measured cuts.
    The first omitted error in c is O(exp(-2*Y_ref)), amplified by
    exp(3*y_h) in the horizontal action. All fractions here use mpmath.
    """
    print("\n=== Model 3b: m^2=5/4, complex power subtractions ===", flush=True)
    mp.mp.dps = 56
    V0, m2 = mp.mpf(3), mp.mpf(5)/4
    th, x, *_ = shoot_fast_quad(0.6, 3., 1.25, 6., guess=(-0.75, 1.53))
    shot = polish_nb_saddle(mp.mpf("0.6"), V0, m2, 6, th, x, order=24, tol_exp=-28)
    phi0, xr = shot["phi0"], shot["x_r"]
    opts = dict(order=36, tol_exp=-41, max_step=mp.mpf(".33"))

    def advance(st, tau):
        return cm.integrate_quad_segment(st, tau, V0, m2, **opts)

    def extract(st):
        u = mp.exp(-mp.im(st[0]))
        p0 = st[3]/mp.sqrt(u)
        C = st[1]*u/(1 - p0**2*u/8)
        A = p0 + 3*p0**3*u/16
        return C, A

    def coeffs(C, A):
        # F = sum D[k] w^(-k) + o(1), w=exp(-y+i(x-x_r)).
        return [A**2*C/8, 3*C*(5*A**4*C**2 - 64)/256,
                -A**2*C**3/2, 3*C**3]

    def powers(y, D, horizontal=True):
        # Antiderivative of w^(-k) is (i/k) w^(-k). At x_a^- the
        # argument of w is -pi/2 and w^(-k) = i^k exp(k*y).
        return 4*mp.pi**2 * sum(D[k]*mp.j/k * mp.exp(k*y) *
                                    (1-mp.j**k if horizontal else mp.j**k)
                                    for k in (1, 2, 3))

    # Use a common high-precision history, without re-shooting at new cuts.
    xa = xr - mp.pi/2
    st_a = cm.integrate_quad_from_sp(phi0, V0, m2, [xa+3j], **opts)[0]
    raw = {}
    for y in (3, 4, 5, 6, 7, 8, 10, 12, 14, 15, 16, 17, 18, 19, 20):
        if y > 3:
            st_a = advance(st_a, xa+1j*y)
        st_r = advance(st_a, xr+1j*y)
        raw[y] = st_a, st_r[5] - st_a[5]

    st44 = advance(st_r, xr+44j)
    st48 = advance(st44, xr+48j)
    C44, A44 = extract(st44)
    C, A = extract(st48)
    D44, D = coeffs(C44, A44), coeffs(C, A)
    Ih0 = 2*mp.pi**3 * D[0]
    Ia_slope = 4*mp.pi**2 * mp.j * D[0]

    def pair(z):
        return [mp.nstr(mp.re(z), 48), mp.nstr(mp.im(z), 48)]

    rows, Ia_rest, drift = [], {}, []
    for y, (st, Ih) in raw.items():
        H = Ih - powers(y, D)
        Ia_rest[y] = st[5] - powers(y, D, horizontal=False)
        drift.append(abs(powers(y, D) - powers(y, D44)))
        row = {
            "y_h": y, "b_h_mag": mp.nstr(abs(st[1]), 15),
            "tilde_chi_h": mp.nstr(mp.sqrt(abs(st[1]))*st[3], 15),
            "Ih_raw": pair(Ih), "Ia_raw": pair(st[5]),
            "Re_Ih_finite_extracted": mp.nstr(mp.re(H), 16),
            "Im_Ih_finite_extracted": mp.nstr(mp.im(H), 16),
            "abs_error_vs_constant": mp.nstr(abs(H - Ih0), 10),
            "abs_change_Yref_44_to_48": mp.nstr(drift[-1], 8),
        }
        if y-1 in Ia_rest:
            slope = Ia_rest[y] - Ia_rest[y-1]
            row["Im_Ia_log_slope_previous_unit"] = mp.nstr(mp.im(slope), 16)
            row["abs_slope_error_complex"] = mp.nstr(abs(slope - Ia_slope), 9)
        print(f"  y={y}  horizontal={mp.nstr(H, 13)}  "
              f"|diff|={row['abs_error_vs_constant']}", flush=True)
        rows.append(row)
    assert abs(H - Ih0) < mp.mpf("3e-6")
    assert abs(slope - Ia_slope) < mp.mpf("3e-6")
    assert max(drift) < mp.mpf("1e-9")
    return {
        "m2": "5/4", "lam_m": "1/2", "lam_p": "5/2", "phi0_abs": "0.6", "y_f": "6",
        "theta0": mp.nstr(shot["theta0"], 23), "x_r": mp.nstr(xr, 23),
        "method": "p36, 56 digits. Complex raw arrays are [real,imaginary]. Subtract k=1,2,3 power terms only.",
        "Yref": [44, 48], "c_r": mp.nstr(C, 52), "alpha_r": mp.nstr(A, 52),
        "C_anom_pred": mp.nstr(D[0], 20),
        "Ih_finite_pred": mp.nstr(Ih0, 17),
        "Re_Ih_finite_pred": mp.nstr(mp.re(Ih0), 17),
        "Im_Ia_log_slope_pred": mp.nstr(mp.im(Ia_slope), 17),
        "Im_Ia_log_slope_meas_19_20": mp.nstr(mp.im(slope), 17),
        "max_delta_Ih_from_Yref_change": mp.nstr(max(drift), 10),
        "horizontal_splits": rows,
    }


def run_model_3c():
    print("\n=== Model 3c: exact BF bound m^2 = 9/4 (lam = 3/2, log mode) ===", flush=True)
    t0 = time.time()
    mp.mp.dps = 42
    V0, m2 = mp.mpf(3), mp.mpf(9) / 4
    th_f, xr_f, *_ = shoot_fast_quad(0.6, 3.0, 2.25, 6.0, guess=(-2.25, 1.52))
    s = polish_nb_saddle(mp.mpf('0.6'), V0, m2, mp.mpf('6.0'), th_f, xr_f, order=24, tol_exp=-28)
    phi0, xr, st_f = s["phi0"], s["x_r"], s["state"]
    xa = xr - mp.pi / 2
    st10 = cm.integrate_quad_segment(st_f, xr + 10j, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.8'))
    st12 = cm.integrate_quad_segment(st10, xr + 12j, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.8'))
    f10 = st10[3] * mp.exp(mp.mpf('15'))
    f12 = st12[3] * mp.exp(mp.mpf('18'))
    alpha_r = -(f12 - f10) / 2
    beta_r = f12 + 12 * alpha_r
    c_r = st12[1] * mp.exp(-mp.mpf('12'))
    rows = []
    prev = None
    for yh in [mp.mpf(k) for k in [3, 4, 5, 6, 8, 10]]:
        st_a = (cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 1j * yh], order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
                if prev is None else
                cm.integrate_quad_segment(prev, xa + 1j * yh, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.8')))
        prev = st_a
        tchi = abs(st_a[1])**mp.mpf('1.5') * st_a[3]
        tchi_pred = abs(c_r)**mp.mpf('1.5') * mp.exp(-3j * mp.pi / 4) * (alpha_r * (-yh - 1j * mp.pi / 2) + beta_r)
        rows.append({
            "y_h": float(yh), "b_h": mp.nstr(abs(st_a[1]), 14),
            "tilde_chi_h": mp.nstr(tchi, 14),
            "tilde_chi_h_err": mp.nstr(abs(tchi - tchi_pred), 8),
        })
    print(f"  alpha_r={mp.nstr(alpha_r,10)} beta_r={mp.nstr(beta_r,10)} ({time.time()-t0:.1f}s)", flush=True)
    return {
        "pred_slope": mp.nstr(-abs(c_r)**mp.mpf("1.5") * mp.exp(-3j*mp.pi/4) * alpha_r, 14),
        "m2": "9/4", "lam": "3/2 (double root, log mode)", "phi0_abs": "0.6", "y_f": "6.0",
        "theta0": mp.nstr(s["theta0"], 16), "x_r": mp.nstr(xr, 16),
        "c_r": mp.nstr(c_r, 14), "alpha_r": mp.nstr(alpha_r, 14), "beta_r": mp.nstr(beta_r, 14),
        "vertical_splits": rows,
    }


def run_model_3d():
    print("\n=== Model 3d: heavy scalar m^2 = 3 (nu = sqrt(3)/2, oscillatory modes) ===", flush=True)
    t0 = time.time()
    mp.mp.dps = 42
    V0, m2 = mp.mpf(3), mp.mpf(3)
    nu = mp.sqrt(m2 - mp.mpf(9) / 4)
    th_f, xr_f, *_ = shoot_fast_quad(0.5, 3.0, 3.0, 6.0, guess=(-1.0, 1.55))
    s = polish_nb_saddle(mp.mpf('0.5'), V0, m2, mp.mpf('6.0'), th_f, xr_f, order=24, tol_exp=-28)
    phi0, xr, st_f = s["phi0"], s["x_r"], s["state"]
    xa = xr - mp.pi / 2
    eads_osc = []
    prev = None
    for yh in [mp.mpf(k) for k in [3, 4, 5, 6, 7, 8, 9]]:
        st_a = (cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 1j * yh], order=24, tol_exp=-28, max_step=mp.mpf('0.7'))[-1]
                if prev is None else
                cm.integrate_quad_segment(prev, xa + 1j * yh, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.7')))
        prev = st_a
        tchi = abs(st_a[1])**mp.mpf('1.5') * st_a[3]
        eads_osc.append({
            "y_h": float(yh), "b_h": mp.nstr(abs(st_a[1]), 14),
            "abs_tilde_chi_h": mp.nstr(abs(tchi), 12),
            "tilde_chi_h": mp.nstr(tchi, 12),
            "Re_a_over_Im_a": mp.nstr(mp.re(st_a[1]) / mp.im(st_a[1]), 8),
        })

    print(f"  Model 3d |a|^(3/2)|phi| sampled at y=3..9 ({time.time()-t0:.1f}s)", flush=True)
    return {
        "m2": "3", "nu": mp.nstr(nu, 14), "exp_pi_nu_over_2": mp.nstr(mp.exp(mp.pi * nu / 2), 12),
        "s1": {"phi0_abs": "0.5", "theta0": mp.nstr(s["theta0"], 16), "x_r": mp.nstr(xr, 16),
               "b": mp.nstr(mp.re(st_f[1]), 16), "chi": mp.nstr(mp.re(st_f[3]), 16)},
        "eads_oscillation_y3_to_y9": eads_osc,
    }


def run_model_4():
    print("\n=== Model 4: Lambda=0 slow-roll inflation V = 0.5*phi^2 ===", flush=True)
    t0 = time.time()
    mp.mp.dps = 42
    V0, m2 = mp.mpf(0), mp.mpf(1)
    x_g = float(np.pi * np.sqrt(6) / 8.0)
    th_g = float(np.arctan(-np.pi / 96.0))
    th_f, xr_f, *_ = shoot_fast_quad(4.0, 0.0, 1.0, 3.2, guess=(th_g, x_g))
    s = polish_nb_saddle(mp.mpf('4.0'), V0, m2, mp.mpf('3.2'), th_f, xr_f, order=24, tol_exp=-28)
    phi0, xr, st_f = s["phi0"], s["x_r"], s["state"]
    rows = []
    for yh in [mp.mpf('1.0'), mp.mpf('1.5'), mp.mpf('2.0'), mp.mpf('2.5'), mp.mpf('3.0'), mp.mpf('3.2')]:
        st_d = cm.integrate_quad_from_sp(phi0, V0, m2, [xr, xr + 1j * yh],
                                         order=24, tol_exp=-28, max_step=mp.mpf('0.6'))[-1]
        H_eff = abs(st_d[2] / st_d[1])
        x_pred = xr - mp.pi / (2 * H_eff)
        x_sol, st_a = find_real_eads_at_y_fast(phi0, V0, m2, x_pred, yh)
        bh = mp.im(st_a[1])
        st_b = cm.integrate_quad_segment(st_a, xr + 1j * yh, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.6'))
        Ih = st_b[5] - st_a[5]
        rows.append({
            "y_h": float(yh),
            "phi_dS": mp.nstr(mp.re(st_d[3]), 10),
            "H_eff_dS": mp.nstr(H_eff, 10),
            "x_a": mp.nstr(x_sol, 12),
            "x_a_minus_xr": mp.nstr(x_sol - xr, 12),
            "x_pred_minus_xr": mp.nstr(x_pred - xr, 12),
            "b_h": mp.nstr(bh, 12),
            "chi_h": mp.nstr(st_a[3], 12),
            "Re_Ia_plus_Ih_minus_ReItot": mp.nstr(mp.re(st_a[5] + Ih) - mp.re(st_f[5]), 8),
        })
    print(f"  Model 4 complete ({time.time()-t0:.1f}s)", flush=True)
    return {
        "V": "0.5*phi^2 (Lambda=0)", "phi0_abs": "4.0", "y_f": "3.2",
        "theta0": mp.nstr(s["theta0"], 16), "x_r": mp.nstr(xr, 16),
        "b": mp.nstr(mp.re(st_f[1]), 16), "chi": mp.nstr(mp.re(st_f[3]), 16),
        "Re_I_tot": mp.nstr(mp.re(st_f[5]), 16),
        "slow_roll_splits": rows,
    }


def run_model_5():
    """Flat scaling limit only. No numerical ekpyrotic shooting claimed."""
    ce2 = 8
    power = 2/ce2
    return {"V": "-exp(-sqrt(8)*phi)", "c_e_squared": ce2, "a_power": power,
            "epsilon_H": 1/power, "V_times_t_squared": power*(3*power-1),
            "interpretation": "Local scaling solution at contraction, not a complex saddle search."}


def main():
    out = {
        "model3a_m2_20_9": run_model_3a(),
        "model3b_m2_5_4_resonant": run_model_3b(),
        "model3c_m2_9_4_BF": run_model_3c(),
        "model3d_m2_3_heavy": run_model_3d(),
        "model4_Lambda0_slowroll": run_model_4(),
        "model5_ekpyrotic": run_model_5(),
    }
    path = os.path.join(HERE, "data_ode_models.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nALL DONE. Wrote {path}", flush=True)


if __name__ == "__main__":
    main()
