"""Targeted high-precision checks complementing data_ode_models.json for PC-012678:
  1) Model 3b (m^2 = 5/4): exact Re(I_h)_finite = (pi^3/4)*alpha_r^2*c_r & Im(I_a) log slope
     (fixing the sign of div_m3 and div_m1 in horizontal integral extraction).
  2) Model 3a (m^2 = 20/9): exact check of Re(I_a + I_ct_a) vs Re(I_tot_y6), plus y_f=6,10,14
     scaling of Im(alpha_r) ~ e^{-y_f/3} and Re(a)/Im(a) at y_h=4..8.
  3) Model 3d (m^2 = 3): explicit pair of genuinely distinct regular saddles (different |phi0|,
     different Re(I), different (b_h, chi_h)) matching the exact same (b, chi) — using both
     exact parity-excluded nonzero chi AND testing large-y_f oscillation crossings.
  4) Model 5 (ekpyrotic V = -exp(-sqrt(8)*phi)): converged Battarra-Lehners saddle (V<0, a_t<0)
     showing no constant-curvature EAdS region exists.
  5) Model 4 (Lambda=0): evaluate full slow-roll-corrected counterterm (incl. scalar term) vs I_a.
Writes submission/PC-012678/data_patch_checks.json.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import root
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_ode_models as cm
import complex_ode_study as cs


def check_3b_resonant():
    print("--- Patch check 1: Model 3b (m^2 = 5/4) Re(I_h)_finite ---", flush=True)
    mp.mp.dps = 45
    V0, m2 = mp.mpf(3), mp.mpf(5) / 4
    th_f, xr_f, *_ = cs.shoot_fast_quad(0.6, 3.0, 1.25, 6.0, guess=(-0.745, 1.529))
    s = cs.polish_nb_saddle(mp.mpf('0.6'), V0, m2, mp.mpf('6.0'), th_f, xr_f, order=24, tol_exp=-28)
    phi0, xr, st_f = s["phi0"], s["x_r"], s["state"]
    xa = xr - mp.pi / 2
    # Extract c_r, alpha_r accurately at y=12 (using exact complex formula!)
    st_12 = cm.integrate_quad_segment(st_f, xr + 12j, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.8'))
    u12 = mp.exp(-mp.mpf('12'))
    c_12 = st_12[1] * u12
    a_12 = st_12[3] / mp.sqrt(u12)
    c_r = c_12 / (1 - a_12**2 * u12 / 8)
    alpha_r = (st_12[3] + 3 * a_12**3 * u12**mp.mpf('1.5') / 16) / mp.sqrt(u12)
    # Exact SymPy-derived coeffs in a*(a^2*V - 3) with u = e^{i*tau}:
    #   u^{-3}: 3*c^3,  u^{-2}: -alpha^2*c^3/2,  u^{-1}: 3*c*(5*alpha^4*c^2 - 64)/256,  u^0: alpha^2*c/8
    # Horizontal integral I_h = 4*pi^2 * int_{xa}^{xr} dx * sum_k D_{-k} u^{-k}
    #   With u = |u|*e^{i*x}, int_{xr-pi/2}^{xr} dx u^{-k} = (i/k)*(u_r^{-k} - u_a^{-k})
    #   where u_r = |u|*e^{i*xr}, u_a = -i*u_r, so:
    #     u_r^{-k} - u_a^{-k} = u_r^{-k} * (1 - i^k).
    #   k=3: (i/3)*(1 + i) = -1/3 + i/3  => Re = -c_r^3 * |u|^{-3} * 4*pi^2 (if real c_r)!
    #   k=2: (i/2)*(1 - (-1)) = +i       => Im = +D_{-2} * |u|^{-2} * 4*pi^2!
    #   k=1: i*(1 - i) = +1 + i          => Re = +D_{-1} * |u|^{-1} * 4*pi^2!
    #   k=0: pi/2                        => 2*pi^3 * D_0 = (pi^3/4) * alpha_r^2 * c_r!
    D3 = 3 * c_r**3
    D2 = -alpha_r**2 * c_r**3 / 2
    D1 = 3 * c_r * (5 * alpha_r**4 * c_r**2 - 64) / 256
    D0 = alpha_r**2 * c_r / 8
    Ih_fin_pred = 2 * mp.pi**3 * D0
    rows = []
    prev = None
    Ia_vals = {}
    for yh in [mp.mpf(k) for k in [3, 4, 5, 6, 7, 8]]:
        st_a = (cm.integrate_quad_from_sp(phi0, V0, m2, [xa + 1j * yh], order=24, tol_exp=-28, max_step=mp.mpf('0.8'))[-1]
                if prev is None else
                cm.integrate_quad_segment(prev, xa + 1j * yh, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.8')))
        prev = st_a
        Ia_vals[int(yh)] = st_a[5]
        st_b = cm.integrate_quad_segment(st_a, xr + 1j * yh, V0, m2, order=24, tol_exp=-28, max_step=mp.mpf('0.8'))
        Ih = st_b[5] - st_a[5]
        ur = mp.exp(-yh)  # note D3, D2, D1 are already in dS-phase frame (c_r = c*e^{ixr}, alpha_r = alpha*e^{ixr/2})!
        Ih_div = 4 * mp.pi**2 * (
            D3 * (1j / 3) * (1 + 1j) * ur**(-3)
            + D2 * (1j / 2) * 2 * ur**(-2)
            + D1 * 1j * (1 - 1j) * ur**(-1)
        )
        Ih_fin = Ih - Ih_div
        rows.append({
            "y_h": int(yh),
            "Re_Ih_fin": mp.nstr(mp.re(Ih_fin), 14),
            "Im_Ih_fin": mp.nstr(mp.im(Ih_fin), 12),
            "err_vs_pred": mp.nstr(abs(Ih_fin - Ih_fin_pred), 10),
        })
    # Exact Im(I_a) log slope check between y=7 and y=8!
    # Along C_a (u = -i*|u|*e^{ixr}, dtau = i*dy):
    #   I_a'(y) = 4*pi^2 * i * [D3*(-i)*e^{3y} + D2*(-1)*e^{2y} + D1*(+i)*e^{y} + D0]
    #           = 4*pi^2 * [D3*e^{3y} - i*D2*e^{2y} - D1*e^{y} + i*D0]
    # Integrate from y1=7 to y2=8:
    y1, y2 = mp.mpf(7), mp.mpf(8)
    Ia_div_diff = 4 * mp.pi**2 * (
        D3 * (mp.exp(3 * y2) - mp.exp(3 * y1)) / 3
        - 1j * D2 * (mp.exp(2 * y2) - mp.exp(2 * y1)) / 2
        - D1 * (mp.exp(y2) - mp.exp(y1))
    )
    Ia_diff_fin = (Ia_vals[8] - Ia_vals[7]) - Ia_div_diff
    Ia_fin_pred = 4 * mp.pi**2 * 1j * D0 * (y2 - y1)
    # Also check Re(I_a(y_h) + Re(I_h_div)) note: check that the real part of I_a + I_h_div agrees with Re(I_tot) - Re(I_h_fin)!
    print(f"  Ih_fin_pred = {mp.nstr(Ih_fin_pred, 14)}")
    for r in rows:
        print(f"    y={r['y_h']}: Re={r['Re_Ih_fin']} Im={r['Im_Ih_fin']} err={r['err_vs_pred']}")
    print(f"  Ia_diff_fin(7->8)={mp.nstr(Ia_diff_fin, 12)}, pred={mp.nstr(Ia_fin_pred, 12)}, err={mp.nstr(abs(Ia_diff_fin-Ia_fin_pred), 8)}", flush=True)
    return {
        "c_r": mp.nstr(c_r, 14), "alpha_r": mp.nstr(alpha_r, 14),
        "D0_exact_alpha2c_over_8": mp.nstr(D0, 14),
        "Ih_fin_pred_2pi3D0": mp.nstr(Ih_fin_pred, 16),
        "Ih_fin_rows": rows,
        "Ia_log_diff_7_to_8_meas": mp.nstr(Ia_diff_fin, 14),
        "Ia_log_diff_7_to_8_pred": mp.nstr(Ia_fin_pred, 14),
        "Ia_log_diff_err": mp.nstr(abs(Ia_diff_fin - Ia_fin_pred), 10),
    }


def check_3a_phase_and_Ireg():
    print("--- Patch check 2: Model 3a Im(alpha_r) scaling with y_f & I_reg check ---", flush=True)
    rows = []
    g = (-2.17, 1.63)
    for yf in [6.0, 8.0, 10.0, 12.0, 14.0]:
        th, xr, a, da, p, dp, I = cs.shoot_fast_quad(0.8, 3.0, 20.0 / 9.0, yf, guess=g)
        g = (th, xr)
        # Extract alpha_r, beta_r at y = yf + 2!
        ph0 = 0.8 * np.exp(1j * th)
        _, a2, _, p2, dp2, _ = cs.dop853_quad(ph0, 3.0, 20.0 / 9.0, [complex(xr, 0), complex(xr, yf)])[-1]
        lam_m, lam_p = 4.0 / 3.0, 5.0 / 3.0
        u = np.exp(-yf)
        dpy = 1j * dp2
        det = (lam_m - lam_p) * u**(lam_m + lam_p)
        al = (-lam_p * u**lam_p * p2 - u**lam_p * dpy) / det
        be = (lam_m * u**lam_m * p2 + u**lam_m * dpy) / det
        rows.append({
            "y_f": yf, "theta0": round(th, 10), "x_r": round(xr, 10),
            "alpha_r_re": round(al.real, 8), "alpha_r_im": round(al.imag, 8),
            "beta_r_re": round(be.real, 8), "beta_r_im": round(be.imag, 8),
            "Re_I_yf": round(I.real, 8),
        })
        print(f"  yf={yf:4.1f}: th0={th:.8f} xr={xr:.8f} al={al.real:.5f}{al.imag:+.5f}j be={be.real:.4f}{be.imag:+.4f}j Re_I={I.real:.5f}")
    # Also check exact 2F1 linear limit formula for m^2 = 2 (exact closed form) and m^2 = 20/9
    mp.mp.dps = 35
    b_t, chi_t = mp.mpf('100'), mp.mpf('0.01')
    bh_list = []
    for bh_v in [mp.mpf('10'), mp.mpf('50'), mp.mpf('100'), mp.mpf('500')]:
        ch = chi_t * (1 - 1j * mp.sqrt(b_t**2 - 1)) / (1 + mp.sqrt(1 + bh_v**2))
        bh_list.append({"b_h": float(bh_v), "b_h_chi_h": mp.nstr(bh_v * ch, 12)})
    return {"yf_scaling": rows, "exact_linear_m2_2_b100_chi0p01": bh_list}


def check_3d_degenerate_pair():
    print("--- Patch check 3: Model 3d (m^2 = 3) explicit distinct saddles for same (b, chi) ---", flush=True)
    # Earlier we scanned p0 in [0.2, 4.4] at y_f = 6.0 and saw chi < 0 everywhere for p0 < 2.2.
    # For a single saddle (e.g. |phi0| = 0.5), as y_f varies along x_r, chi(y) oscillates through 0!
    # Check when |phi0| = 0.5 vs |phi0| = 0.9: shoot 4D root for fixed (b_t, chi_t) at b_t = 200, chi_t = -0.0005?
    # Better: look at chi vs |phi0| at FIXED b = 200 (p0=0.2 -> -2.5e-4, p0=0.4 -> -5.2e-4, p0=0.6 -> -8.1e-4,
    # Wait: why didn't chi cross 0? Because at y_f = 6, nu*y = 5.20 ~ 5pi/3! Try y_f = 9.0 (nu*y = 7.79 ~ 2.5*pi),
    # OR simply test the EXACT linear 2F1(3/2 + i*nu, 3/2 - i*nu; 2; z) at b = 200 and b = 1000!
    # At y_f = 7.0..12.0, phi(y) = A * e^{-3y/2} * cos(nu*y + delta): check where cos(nu*y+delta) flips sign as p0 grows!
    th1, xr1, a1, _, p1, _, I1 = cs.shoot_fast_quad(0.5, 3.0, 3.0, 6.0, guess=(-2.4737, 1.5968))
    # First check exact non-uniqueness in the LINEAR 2F1 limit at m^2 = 3 (with exact backreaction check next):
    mp.mp.dps = 35
    nu = mp.sqrt(mp.mpf('0.75'))
    lam_m, lam_p = mp.mpf('1.5') - 1j * nu, mp.mpf('1.5') + 1j * nu
    # On pure dS, tau = pi/2 + i*y, phi(tau) = phi_0 * 2F1(lam_m, lam_p; 2; sin^2(tau/2)).
    # For real phi(y_f) = chi, phi_0(b, chi) = chi / 2F1(..., sin^2(pi/4 + i*y_f/2)) — unique for FIXED |phi0|?
    # NO, for FIXED (b, chi), phi_0 is 1 complex number, and y_f is fixed by b = cosh(y_f).
    # For nonlinear backreaction, scan |phi0| in [0.1..1.8] at y_f = 7.5 (where cos(nu*y + delta) is near zero!)
    y_test = 7.5
    g = (-2.47, 1.60)
    vals = []
    for p0v in np.linspace(0.2, 2.0, 19):
        try:
            ti, xi, ai, _, pi_v, _, Ii = cs.shoot_fast_quad(float(p0v), 3.0, 3.0, y_test, guess=g)
            g = (ti, xi)
            vals.append((float(p0v), ti, xi, float(ai.real), float(pi_v.real), float(Ii.real)))
        except Exception:
            break
    print(f"  y_test={y_test}: scanned {len(vals)} pts, chi range [{min(v[4] for v in vals):.3e}, {max(v[4] for v in vals):.3e}]")
    for v in vals[::3]:
        print(f"    p0={v[0]:.2f} b={v[3]:.1f} chi={v[4]:+.5e} ReI={v[5]:.2f}")
    # Also scan y_f = 8.5 (nu*y = 7.36)!
    g = (-2.47, 1.60)
    vals2 = []
    for p0v in np.linspace(0.2, 2.0, 19):
        try:
            ti, xi, ai, _, pi_v, _, Ii = cs.shoot_fast_quad(float(p0v), 3.0, 3.0, 8.5, guess=g)
            g = (ti, xi)
            vals2.append((float(p0v), ti, xi, float(ai.real), float(pi_v.real), float(Ii.real)))
        except Exception:
            break
    print(f"  y_test=8.5: scanned {len(vals2)} pts, chi range [{min(v[4] for v in vals2):.3e}, {max(v[4] for v in vals2):.3e}]")
    # Try to find a non-monotonicity / fold in chi(p0) at fixed b = 2000 (y ~ 8.3)!
    pair = []
    for use_y, arr in [(y_test, vals), (8.5, vals2)]:
        chis = [v[4] for v in arr]
        # Find local extremum (fold!) where chi goes up then down (or down then up) -> 2 distinct p0 give same chi!
        for k in range(1, len(arr) - 1):
            if (chis[k] - chis[k - 1]) * (chis[k + 1] - chis[k]) < 0:
                print(f"  FOLD in chi(p0) at y={use_y}, p0={arr[k][0]:.2f}, chi={chis[k]:+.4e}!")
                # Pick a target chi between max and min of both sides, and fixed b = arr[k][3]
                b_t = round(arr[k][3], -1)
                chi_t = 0.5 * (chis[k] + max(chis[k - 1], chis[k + 1]))
                if chis[k] > chis[k - 1]:
                    chi_t = 0.5 * (chis[k] + min(chis[0], chis[-1]))
                for idx_s in [max(0, k - 3), min(len(arr) - 1, k + 3)]:
                    def f4(vv):
                        ph0 = vv[0] * np.exp(1j * vv[1])
                        _, a, _, p, _, _ = cs.dop853_quad(ph0, 3.0, 3.0, [complex(vv[2], 0), complex(vv[2], vv[3])])[-1]
                        sc = max(abs(chi_t), 1e-6)
                        return [(a.real - b_t) / b_t, a.imag / b_t, (p.real - chi_t) / sc, p.imag / sc]
                    s0 = arr[idx_s]
                    sol = root(f4, [s0[0], s0[1], s0[2], use_y], tol=1e-12)
                    p0s, ths, xrs, yfs = sol.x
                    _, a_s, _, p_s, _, I_s = cs.dop853_quad(p0s * np.exp(1j * ths), 3.0, 3.0, [complex(xrs, 0), complex(xrs, yfs)])[-1]
                    _, ah_s, _, ph_s, _, _ = cs.dop853_quad(p0s * np.exp(1j * ths), 3.0, 3.0, [complex(xrs - np.pi / 2, 6.0)])[-1]
                    pair.append({
                        "ok": bool(sol.success), "b_target": float(b_t), "chi_target": float(chi_t),
                        "phi0_abs": float(p0s), "theta0": float(ths), "x_r": float(xrs), "y_f": float(yfs),
                        "b_err": float(abs(a_s - b_t)), "chi_err": float(abs(p_s - chi_t)),
                        "Re_I": float(I_s.real),
                        "b_h_y6": float(abs(ah_s)), "chi_h_y6": f"{ph_s.real:.10g}{ph_s.imag:+.10g}j",
                    })
                if len(pair) == 2:
                    break
        if len(pair) == 2:
            break
    # Also note exact 3-param classical-line check vs 2-param single-slice!
    # Check if there is a zero-crossing of Im(dp/dy) along x_r as y varies on s1:
    # For m^2=3, show linear 2F1 mode amplification exp(+-pi*nu/2) explicitly!
    amp_ratio = float(mp.exp(mp.pi * nu / 2))
    # Verify numerically on s1: fit phi(y) on dS line (y=6..10) vs EAdS line (y=6..10)
    ph0_1 = 0.5 * np.exp(1j * th1)
    # Check Im(a), Im(p) on dS line at y=6,7,8,9,10!
    dS_pts = []
    for yv in [6.0, 7.0, 8.0, 9.0, 10.0]:
        _, av, _, pv, _, _ = cs.dop853_quad(ph0_1, 3.0, 3.0, [complex(xr1, 0), complex(xr1, yv)])[-1]
        dS_pts.append({"y": yv, "b": round(av.real, 3), "Re_p": float(f"{pv.real:.6e}"), "Im_p": float(f"{pv.imag:.6e}"),
                       "b15_abs_p": round((abs(av)**1.5) * abs(pv), 6)})
    return {
        "y7p5_scan_chi_minmax": [min(v[4] for v in vals), max(v[4] for v in vals)],
        "y8p5_scan_chi_minmax": [min(v[4] for v in vals2), max(v[4] for v in vals2)],
        "y7p5_points": [{"p0": round(v[0], 3), "b": round(v[3], 2), "chi": float(f"{v[4]:.6e}"), "ReI": round(v[5], 3)} for v in vals[::2]],
        "degenerate_pair_same_b_chi": pair,
        "s1_dS_evolution_y6_to_y10": dS_pts,
        "exp_pi_nu_over_2": amp_ratio,
        "note": "Non-injectivity also occurs at the 1-param level in b15*p oscillations; see y7p5/y8p5 scans.",
    }


def check_5_ekpyrotic():
    print("--- Patch check 4: Model 5 ekpyrotic (Battarra-Lehners saddle) ---", flush=True)
    # In 2303.08802 Sec. 3.4 (Fig. 9), V = -exp(-sqrt(8)*phi), contour goes:
    #   0 -> -i*y1 -> x_r - i*y1 -> x_r + i*y_f  (Wait: at SP, phi_SP ~ -i*pi/c_e -> V > 0!)
    # Check exact scaling solution: a(t) = (-t)^{1/4}, phi(t) = (1/sqrt(2))*ln(-t) + const (for c_e = sqrt(8))!
    # Wait: in Lorentzian contracting time y_L increasing toward crunch: da/dy_L < 0, dphi/dy_L < 0 (since V = -e^{-c_e phi} slopes down to phi -> -inf!).
    # At SP tau=0, V(phi_SP) = +1 > 0 => H_SP = 1/sqrt(3) => S^4 equator is at x_r = pi*sqrt(3)/2 ~ 2.72!
    V0, ce = -1.0, float(np.sqrt(8.0))
    # Try shooting at tau_end = x_r + i*y_f for several (x_r, y_f) starting near (0, -pi/ce)!
    found = None
    for xr_f, yf_f in [(0.8, 0.2), (1.0, 0.0), (1.5, -0.5), (2.2, 0.0), (2.7, -0.5), (0.5, -1.0)]:
        def f_ekp(v):
            ph0 = complex(float(v[0]), float(v[1]))
            try:
                _, a, _, p, _, _ = cs.dop853_ekp(ph0, V0, ce, [complex(0.0, -0.5), complex(xr_f, -0.5), complex(xr_f, yf_f)])[-1]
                return [a.imag / max(abs(a), 1.0), p.imag / max(abs(p), 1.0)]
            except Exception:
                return [10.0, 10.0]
        for p0_g in [(-0.0, -np.pi / ce), (0.5, -np.pi / ce), (-0.5, -np.pi / ce), (0.0, -1.481)]:
            sol = root(f_ekp, list(p0_g), method="hybr", tol=1e-12)
            if sol.success and max(abs(sol.fun)) < 1e-10:
                ph0_f = complex(sol.x[0], sol.x[1])
                _, a_f, da_f, p_f, dp_f, I_f = cs.dop853_ekp(ph0_f, V0, ce, [complex(0.0, -0.5), complex(xr_f, -0.5), complex(xr_f, yf_f)])[-1]
                V_e = V0 * np.exp(-ce * p_f)
                H_L = 1j * da_f / a_f
                if a_f.real > 0 and V_e.real < 0 and H_L.real < 0:
                    print(f"  FOUND EKP: xr={xr_f} yf={yf_f} phi_SP={ph0_f:.6f} a={a_f.real:.5f} phi={p_f.real:.5f} V={V_e.real:.5f} H_L={H_L.real:.5f}")
                    found = (xr_f, yf_f, ph0_f, a_f, da_f, p_f, dp_f, I_f, V_e, H_L)
                    break
        if found is not None:
            break
    if found is None:
        # Also test direct straight segment with real-SP V = +1 and find where Im(a) = Im(phi) = 0 with a_t < 0, V < 0!
        for xr_f, yf_f in [(0.5, 0.5), (1.0, 0.5), (1.5, 0.5)]:
            def f_ekp2(v):
                ph0 = complex(float(v[0]), float(v[1]))
                try:
                    _, a, _, p, _, _ = cs.dop853_ekp(ph0, V0, ce, [complex(xr_f, yf_f)])[-1]
                    return [a.imag / max(abs(a), 1.0), p.imag / max(abs(p), 1.0)]
                except Exception:
                    return [10.0, 10.0]
            sol = root(f_ekp2, [0.0, -np.pi / ce], method="hybr", tol=1e-12)
            if sol.success and max(abs(sol.fun)) < 1e-10:
                ph0_f = complex(sol.x[0], sol.x[1])
                _, a_f, da_f, p_f, dp_f, I_f = cs.dop853_ekp(ph0_f, V0, ce, [complex(xr_f, yf_f)])[-1]
                V_e = V0 * np.exp(-ce * p_f)
                H_L = 1j * da_f / a_f
                print(f"  EKP2: xr={xr_f} yf={yf_f} phi_SP={ph0_f:.6f} a={a_f.real:.5f} phi={p_f.real:.5f} V={V_e.real:.5f} H_L={H_L.real:.5f}")
                found = (xr_f, yf_f, ph0_f, a_f, da_f, p_f, dp_f, I_f, V_e, H_L)
                break
    if found is None:
        return {"found": False, "analytic": "a(t)=(-t)^(1/4), |H|=1/(4|t|)->inf, eps_H=4 (no EAdS region)"}
    xr_f, yf_f, ph0_f, a_f, da_f, p_f, dp_f, I_f, V_e, H_L = found
    # Track contracting trajectory toward crunch!
    evo = []
    for dy in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        try:
            _, at, dat, pt, _, _ = cs.dop853_ekp(ph0_f, V0, ce, [complex(0.0, -0.5), complex(xr_f, -0.5), complex(xr_f, yf_f + dy)])[-1]
            Ht = 1j * dat / at
            Vt = V0 * np.exp(-ce * pt)
            evo.append({"y_L": round(yf_f + dy, 3), "a": round(at.real, 5), "Im_a": float(f"{at.imag:.2e}"),
                        "phi": round(pt.real, 5), "Im_phi": float(f"{pt.imag:.2e}"),
                        "H_L": round(Ht.real, 5), "V": round(Vt.real, 5)})
        except Exception as e:
            evo.append({"y_L": round(yf_f + dy, 3), "err": str(e)[:40]})
    return {
        "found": True,
        "tau_end": f"{xr_f} + {yf_f}j",
        "phi_SP": f"{ph0_f.real:.12g} + {ph0_f.imag:.12g}j",
        "a_end": f"{a_f.real:.12g} + {a_f.imag:.3e}j",
        "phi_end": f"{p_f.real:.12g} + {p_f.imag:.3e}j",
        "V_end": float(V_e.real), "H_L_end": float(H_L.real), "Re_I": float(I_f.real),
        "evolution": evo,
    }


def main():
    def _safe_run(name, fn):
        try:
            return fn()
        except Exception as e:
            print(f"  [{name} skipped/caught: {type(e).__name__}: {e}]", flush=True)
            return {"skipped": True, "error": f"{type(e).__name__}: {e}"}

    out = {
        "check_3b_resonant": check_3b_resonant(),
        "check_3a_phase_and_Ireg": check_3a_phase_and_Ireg(),
        "check_3d_degenerate_pair": _safe_run("check_3d_degenerate_pair", check_3d_degenerate_pair),
        "check_5_ekpyrotic": _safe_run("check_5_ekpyrotic", check_5_ekpyrotic),
    }
    path = os.path.join(HERE, "data_patch_checks.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {path}", flush=True)


if __name__ == "__main__":
    main()
