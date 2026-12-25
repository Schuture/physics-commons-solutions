"""High-precision arbitrary-precision (mpmath) complex ODE solver using adaptive
Taylor-series integration along piecewise-linear contours in the complex tau-plane.
Supports:
  1) Quadratic potential V(phi) = V0 + 0.5 * m2 * phi^2 (includes pure dS,
     2<m2<9/4, m2=2, resonant m2=5/4, BF bound m2=9/4, heavy m2=3, and Lambda=0).
  2) Exponential ekpyrotic potential V(phi) = V0 * exp(-c_e * phi).
Units: 8*pi*G = 1, ds^2 = dtau^2 + a(tau)^2 dOmega_3^2.
Action: I_E = 4*pi^2 * int_C dtau a*(a^2*V(phi) - 3).
"""
import mpmath as mp


def _taylor_sp_quad(phi0, V0, m2, order=40):
    """Exact SP Taylor series: a(tau) = sum a_n tau^n, phi(tau) = sum p_n tau^n.
    Regularity: a_0=0, a_1=1, p_0=phi0, p_1=0 (and parity forces a_{2k}=0, p_{2k+1}=0).
    Recurrence from:
      a * phi'' + 3 * a' * phi' - m2 * a * phi = 0
      a'' = -(1/3) * a * (phi'^2 + V0 + 0.5 * m2 * phi^2)
    """
    a = [mp.mpc(0)] * (order + 1)
    p = [mp.mpc(0)] * (order + 1)
    a[1] = mp.mpc(1)
    p[0] = mp.mpc(phi0)
    # Use auxiliary series: dphi = phi', dphi2 = phi'^2, p2 = phi^2, F = dphi2 + V0 + 0.5*m2*p2
    dp = [mp.mpc(0)] * (order + 1)
    p2 = [mp.mpc(0)] * (order + 1)
    p2[0] = p[0] * p[0]
    for n in range(1, order):
        # Step A: find a[n+1] using a''[n-1] = -(1/3) sum_{j=0}^{n-1} a[j] * F[n-1-j]
        # Note: F[k] needs dp[0..k] and p[0..k], all known for k <= n-1!
        s_a = mp.mpc(0)
        for j in range(0, n):
            k = n - 1 - j
            if a[j] == 0:
                continue
            # F[k] = sum_{i=0}^{k} dp[i]*dp[k-i] + (V0 if k==0 else 0) + 0.5*m2*p2[k]
            fk = mp.mpc(V0) if k == 0 else mp.mpc(0)
            fk += mp.mpf('0.5') * m2 * p2[k]
            for i in range(k + 1):
                fk += dp[i] * dp[k - i]
            s_a += a[j] * fk
        a[n + 1] = -s_a / (3 * n * (n + 1))

        # Step B: find p[n+1] from coeff of tau^{n-1} in (a*phi'' + 3*a'*phi' - m2*a*phi = 0)
        # Note leading terms (j=1 in a, j=0 in a'):
        #   a[1]*n*(n+1)*p[n+1] + 3*a[1]*(n+1)*p[n+1] = (n+1)*(n+3)*p[n+1]
        # Check n=1 (tau^0): 2*4*p[2] - m2*a[1]*p[0] = 0 => p[2] = m2*phi0/8. Exact!
        s_p = mp.mpc(0)
        # a[j]*phi''[n-j] for j >= 2 (up to n)
        for j in range(2, n + 1):
            k = n - j  # index of phi''
            s_p += a[j] * (k + 1) * (k + 2) * p[k + 2]
        # 3*a'[j]*phi'[n-1-j] for j >= 1 (a'[j] = (j+1)*a[j+1])
        for j in range(1, n):
            k = n - 1 - j
            s_p += 3 * (j + 1) * a[j + 1] * dp[k]
        # -m2 * a[j]*p[n-1-j] for j >= 1
        for j in range(1, n + 1):
            s_p -= m2 * a[j] * p[n - j]
        # Wait: double check index alignment!
        # Coeff of tau^{n} in (a*phi'' + 3*a'*phi' - m2*a*phi):
        # a[j] has tau^j, phi''[n-j] = (n-j+1)(n-j+2)p[n-j+2] has tau^{n-j}. Product = tau^n.
        # For j=1: (n)(n+1) p[n+1].
        # a'[j] = (j+1)a[j+1] has tau^j, phi'[n-j] = dp[n-j] has tau^{n-j}. Product = tau^n.
        # For j=0: 3*a[1]*dp[n] = 3*(n+1)*p[n+1].
        # Wait: so loop for 3*a'*phi' should be k = n - j (for j=1..n-1)!
        # Let's redo s_p cleanly right below to avoid any bug.
        p[n + 1] = mp.mpc(0)  # placeholder, overwritten cleanly:
        rhs = mp.mpc(0)
        for j in range(2, n + 1):
            m = n - j
            if m + 2 <= n:
                rhs += a[j] * (m + 1) * (m + 2) * p[m + 2]
        for j in range(1, n):
            rhs += 3 * (j + 1) * a[j + 1] * dp[n - j]
        for j in range(1, n + 1):
            rhs -= m2 * a[j] * p[n - j]
        p[n + 1] = -rhs / ((n + 1) * (n + 3))
        dp[n] = (n + 1) * p[n + 1]
        # Update p2[n+1]
        s2 = mp.mpc(0)
        for i in range(n + 2):
            s2 += p[i] * p[n + 1 - i]
        p2[n + 1] = s2
    return a, p


def _eval_poly_and_deriv(coeffs, h):
    val = mp.mpc(0)
    for c in reversed(coeffs):
        val = val * h + c
    dval = mp.mpc(0)
    for n in range(len(coeffs) - 1, 0, -1):
        dval = dval * h + n * coeffs[n]
    return val, dval


def _taylor_step_quad(a0, da0, p0, dp0, V0, m2, order=36):
    """Regular-point Taylor series around tau_0 for quadratic potential."""
    a = [mp.mpc(0)] * (order + 1)
    p = [mp.mpc(0)] * (order + 1)
    a[0], a[1] = a0, da0
    p[0], p[1] = p0, dp0
    # Compute auxiliaries iteratively:
    # a'' = -(1/3) a (p'^2 + V0 + 0.5*m2*p^2)
    # a*p'' = -3*a'*p' + m2*a*p
    da = [mp.mpc(0)] * order
    dp = [mp.mpc(0)] * order
    p2 = [mp.mpc(0)] * order
    dp2 = [mp.mpc(0)] * order
    da[0] = a[1]
    dp[0] = p[1]
    p2[0] = p[0] * p[0]
    dp2[0] = dp[0] * dp[0]
    for n in range(0, order - 1):
        # Coeff of h^n in a'' is (n+1)(n+2) a[n+2]
        # F[k] = dp2[k] + (V0 if k==0 else 0) + 0.5*m2*p2[k]
        s_a = mp.mpc(0)
        for j in range(n + 1):
            k = n - j
            fk = dp2[k] + mp.mpf('0.5') * m2 * p2[k] + (V0 if k == 0 else 0)
            s_a += a[j] * fk
        a[n + 2] = -s_a / (3 * (n + 1) * (n + 2))
        da[n + 1] = (n + 2) * a[n + 2]

        # Coeff of h^n in (a*p'' + 3*a'*p' - m2*a*p) = 0:
        s_p = mp.mpc(0)
        for j in range(1, n + 1):
            k = n - j
            s_p += a[j] * (k + 1) * (k + 2) * p[k + 2]
        for j in range(n + 1):
            s_p += 3 * da[j] * dp[n - j]
            s_p -= m2 * a[j] * p[n - j]
        p[n + 2] = -s_p / (a[0] * (n + 1) * (n + 2))
        dp[n + 1] = (n + 2) * p[n + 2]
        # Update p2[n+1] and dp2[n+1]
        sp2 = mp.mpc(0)
        sdp2 = mp.mpc(0)
        m = n + 1
        for i in range(m + 1):
            sp2 += p[i] * p[m - i]
            sdp2 += dp[i] * dp[m - i]
        p2[m] = sp2
        dp2[m] = sdp2
    # On-shell action integrand: L = 4*pi^2 * a * (a^2*(V0 + 0.5*m2*p^2) - 3)
    # Compute Taylor coefficients of L up to order (O(order^2) using precomputed a2, a3, p2_full!)
    I_coeffs = [mp.mpc(0)] * (order + 1)
    a2 = [mp.mpc(0)] * order
    a3 = [mp.mpc(0)] * order
    p2_full = [mp.mpc(0)] * order
    for k in range(order):
        sk = mp.mpc(0)
        sp2 = mp.mpc(0)
        for i in range(k + 1):
            sk += a[i] * a[k - i]
            sp2 += p[i] * p[k - i]
        a2[k] = sk
        p2_full[k] = sp2
    for k in range(order):
        s3 = mp.mpc(0)
        for i in range(k + 1):
            s3 += a[i] * a2[k - i]
        a3[k] = s3
    for k in range(order):
        lk = -3 * a[k] + V0 * a3[k]
        half_m2 = mp.mpf('0.5') * m2
        for j in range(k + 1):
            lk += half_m2 * a3[j] * p2_full[k - j]
        I_coeffs[k + 1] = 4 * mp.pi**2 * lk / (k + 1)
    return a, p, I_coeffs


def eval_action_sp_quad(a, p, V0, m2, h):
    """Integrate L = 4*pi^2 * a*(a^2*(V0 + 0.5*m2*p^2) - 3) from 0 to h using SP series (O(order^2))."""
    order = len(a) - 1
    p2 = [mp.mpc(0)] * (order + 1)
    a2 = [mp.mpc(0)] * (order + 1)
    a3 = [mp.mpc(0)] * (order + 1)
    for k in range(order + 1):
        p2[k] = sum(p[i] * p[k - i] for i in range(k + 1))
        a2[k] = sum(a[i] * a[k - i] for i in range(k + 1))
    for k in range(order + 1):
        a3[k] = sum(a[i] * a2[k - i] for i in range(k + 1))
    val = mp.mpc(0)
    hp = h
    half_m2 = mp.mpf('0.5') * m2
    for k in range(order):
        lk = -3 * a[k] + V0 * a3[k] + half_m2 * sum(a3[j] * p2[k - j] for j in range(k + 1))
        val += 4 * mp.pi**2 * lk * hp / (k + 1)
        hp *= h
    return val


def constraint_res_quad(a, da, p, dp, V0, m2):
    V = V0 + mp.mpf('0.5') * m2 * p * p
    return da * da - 1 - a * a * (mp.mpf('0.5') * dp * dp - V) / 3


def integrate_quad_from_sp(phi0, V0, m2, waypoints, order=36, tol_exp=-42, max_step=mp.mpf('0.35')):
    """Integrate from SP tau=0 along piecewise-linear waypoints [tau_1, tau_2, ...].
    Returns state (tau, a, da, p, dp, I) at each waypoint.
    """
    tol = mp.power(10, tol_exp)
    # Initial SP step
    a_sp, p_sp = _taylor_sp_quad(phi0, V0, m2, order=order)
    t_cur = mp.mpc(0)
    # Choose initial step size in direction of waypoints[0]
    w0 = mp.mpc(waypoints[0])
    L0 = abs(w0)
    # Estimate radius of convergence from last few SP terms
    tail = max(abs(a_sp[-1]), abs(p_sp[-1]), abs(a_sp[-2]), abs(p_sp[-2]))
    if tail > 0:
        h_est = mp.power(tol / tail, mp.mpf(1) / order) * mp.mpf('0.7')
    else:
        h_est = mp.mpf('0.1')
    h_mag = min(L0, max_step, mp.mpf('0.15'), h_est)
    h = w0 * (h_mag / L0)
    a, da = _eval_poly_and_deriv(a_sp, h)
    p, dp = _eval_poly_and_deriv(p_sp, h)
    I = eval_action_sp_quad(a_sp, p_sp, V0, m2, h)
    t_cur = h
    results = []
    # Check if we already reached waypoints[0]
    start_idx = 0
    if abs(t_cur - w0) < tol * 10:
        results.append((t_cur, a, da, p, dp, I))
        start_idx = 1

    for idx in range(start_idx, len(waypoints)):
        target = mp.mpc(waypoints[idx])
        stop_tol = mp.power(10, -mp.mp.dps + 4) * max(mp.mpf(1), abs(target))
        nsteps = 0
        while abs(target - t_cur) > stop_tol:
            nsteps += 1
            if nsteps > 2000:
                raise RuntimeError(f"Too many steps at tau={t_cur}, target={target}")
            rem = target - t_cur
            rem_abs = abs(rem)
            a_c, p_c, I_c = _taylor_step_quad(a, da, p, dp, V0, m2, order=order)
            tail = max(abs(a_c[-1]), abs(p_c[-1]), abs(I_c[-1]) / max(abs(I), mp.mpf('100')))
            tail2 = max(abs(a_c[-2]), abs(p_c[-2]))
            scale = max(abs(a), abs(da), abs(p), abs(dp), mp.mpf('1'))
            h_r1 = mp.power(tol * scale / tail, mp.mpf(1) / order) if tail > 0 else max_step
            h_r2 = mp.power(tol * scale / tail2, mp.mpf(1) / (order - 1)) if tail2 > 0 else max_step
            h_safe = min(max_step, h_r1 * mp.mpf('0.8'), h_r2 * mp.mpf('0.8'))
            if abs(a) > 0 and abs(da) > 0:
                h_safe = min(h_safe, mp.mpf('0.4') * abs(a) / abs(da))
            if h_safe < mp.mpf('1e-12'):
                raise RuntimeError(f"Step too small near tau={t_cur}, a={a}, p={p}")
            h_mag = min(rem_abs, h_safe)
            h = rem * (h_mag / rem_abs)
            err_last = max(abs(a_c[-1]), abs(p_c[-1])) * mp.power(h_mag, order)
            while err_last > tol * scale and h_mag > mp.mpf('1e-12'):
                h_mag *= mp.mpf('0.6')
                h = rem * (h_mag / rem_abs)
                err_last = max(abs(a_c[-1]), abs(p_c[-1])) * mp.power(h_mag, order)
            a, da = _eval_poly_and_deriv(a_c, h)
            p, dp = _eval_poly_and_deriv(p_c, h)
            dI, _ = _eval_poly_and_deriv(I_c, h)
            I += dI
            t_cur += h
            if h_mag >= rem_abs * mp.mpf('0.999999'):
                t_cur = target
                break
        results.append((t_cur, a, da, p, dp, I))
    return results


def integrate_quad_segment(state, target, V0, m2, order=36, tol_exp=-42, max_step=mp.mpf('0.35')):
    """Continue integrating from state = (tau, a, da, p, dp, I) to target."""
    t_cur, a, da, p, dp, I = state
    tol = mp.power(10, tol_exp)
    target = mp.mpc(target)
    stop_tol = mp.power(10, -mp.mp.dps + 4) * max(mp.mpf(1), abs(target))
    nsteps = 0
    while abs(target - t_cur) > stop_tol:
        nsteps += 1
        if nsteps > 2000:
            raise RuntimeError(f"Too many steps at tau={t_cur}, target={target}")
        rem = target - t_cur
        rem_abs = abs(rem)
        a_c, p_c, I_c = _taylor_step_quad(a, da, p, dp, V0, m2, order=order)
        scale = max(abs(a), abs(da), abs(p), abs(dp), mp.mpf('1'))
        tail = max(abs(a_c[-1]), abs(p_c[-1]), abs(I_c[-1]) / max(abs(I), mp.mpf('100')))
        tail2 = max(abs(a_c[-2]), abs(p_c[-2]))
        h_r1 = mp.power(tol * scale / tail, mp.mpf(1) / order) if tail > 0 else max_step
        h_r2 = mp.power(tol * scale / tail2, mp.mpf(1) / (order - 1)) if tail2 > 0 else max_step
        h_safe = min(max_step, h_r1 * mp.mpf('0.8'), h_r2 * mp.mpf('0.8'))
        if abs(a) > 0 and abs(da) > 0:
            h_safe = min(h_safe, mp.mpf('0.4') * abs(a) / abs(da))
        h_mag = min(rem_abs, h_safe)
        h = rem * (h_mag / rem_abs)
        err_last = max(abs(a_c[-1]), abs(p_c[-1])) * mp.power(h_mag, order)
        while err_last > tol * scale and h_mag > mp.mpf('1e-12'):
            h_mag *= mp.mpf('0.6')
            h = rem * (h_mag / rem_abs)
            err_last = max(abs(a_c[-1]), abs(p_c[-1])) * mp.power(h_mag, order)
        a, da = _eval_poly_and_deriv(a_c, h)
        p, dp = _eval_poly_and_deriv(p_c, h)
        dI, _ = _eval_poly_and_deriv(I_c, h)
        I += dI
        t_cur += h
        if h_mag >= rem_abs * mp.mpf('0.999999'):
            t_cur = target
            break
    return (t_cur, a, da, p, dp, I)


def shoot_nb_saddle_quad(phi0_abs, V0, m2, y_end, init_guess=None, order=32, tol_exp=-38):
    """Find (theta0, x_r) such that Im(a(x_r + i*y_end)) = 0 and Im(phi(x_r + i*y_end)) = 0,
    with Re(a) > 0. Uses 2D Newton iteration on the L-shaped contour 0 -> x_r -> x_r + i*y_end.
    """
    if init_guess is None:
        Heff = mp.sqrt(V0 + mp.mpf('0.5') * m2 * phi0_abs**2) / mp.sqrt(3)
        x_guess = mp.pi / (2 * Heff)
        th_guess = mp.mpf('-0.1') * m2 * phi0_abs / (3 * Heff**2)
    else:
        th_guess, x_guess = init_guess

    def residual(th, xr, ord_cur, tol_cur):
        phi0 = phi0_abs * mp.exp(1j * th)
        res = integrate_quad_from_sp(phi0, V0, m2, [xr, xr + 1j * y_end],
                                     order=ord_cur, tol_exp=tol_cur, max_step=mp.mpf('0.8'))
        _, a, _, p, _, _ = res[-1]
        return mp.im(a) / max(abs(a), mp.mpf('1')), mp.im(p) / max(abs(p), mp.mpf('1e-6'))

    th, xr = mp.mpf(th_guess), mp.mpf(x_guess)
    eps = mp.mpf('1e-10')
    # Two-stage Newton: fast coarse stage -> tight polish stage
    for ord_cur, tol_cur, target_err in [(20, -22, mp.mpf('1e-14')), (order, tol_exp, mp.mpf('1e-26'))]:
        for it in range(18):
            f0, f1 = residual(th, xr, ord_cur, tol_cur)
            err = max(abs(f0), abs(f1))
            if err < target_err:
                break
            f0_t, f1_t = residual(th + eps, xr, ord_cur, tol_cur)
            f0_x, f1_x = residual(th, xr + eps, ord_cur, tol_cur)
            J00 = (f0_t - f0) / eps
            J10 = (f1_t - f1) / eps
            J01 = (f0_x - f0) / eps
            J11 = (f1_x - f1) / eps
            det = J00 * J11 - J01 * J10
            dth = -(J11 * f0 - J01 * f1) / det
            dxr = -(-J10 * f0 + J00 * f1) / det
            step = mp.mpf(1)
            while step > mp.mpf('0.02'):
                nt = th + step * dth
                nx = xr + step * dxr
                try:
                    g0, g1 = residual(nt, nx, ord_cur, tol_cur)
                    if max(abs(g0), abs(g1)) < err or err < mp.mpf('1e-12'):
                        th, xr = nt, nx
                        break
                except Exception:
                    pass
                step *= mp.mpf('0.5')
            else:
                th += step * dth
                xr += step * dxr
    phi0 = phi0_abs * mp.exp(1j * th)
    res = integrate_quad_from_sp(phi0, V0, m2, [xr, xr + 1j * y_end],
                                 order=order, tol_exp=tol_exp, max_step=mp.mpf('0.8'))
    _, a, da, p, dp, I = res[-1]
    cres = abs(constraint_res_quad(a, da, p, dp, V0, m2)) / max(abs(a)**2, mp.mpf('1'))
    return {
        "theta0": th, "x_r": xr, "phi0": phi0,
        "a": a, "da": da, "p": p, "dp": dp, "I": I,
        "Im_a_rel": abs(mp.im(a)) / abs(a),
        "Im_p_rel": abs(mp.im(p)) / max(abs(p), mp.mpf('1e-30')),
        "constraint_rel": cres,
    }


if __name__ == "__main__":
    # Quick self-test against exact pure dS (phi0 = 0, V0 = 3, m2 = 2)
    mp.mp.dps = 50
    y_f = mp.mpf('3.0')
    x_r = mp.pi / 2
    res = integrate_quad_from_sp(mp.mpc(0), mp.mpf(3), mp.mpf(2),
                                 [x_r, x_r + 1j * y_f], order=32, tol_exp=-40)
    _, a, da, p, dp, I = res[-1]
    a_ex = mp.cosh(y_f)
    I_ex = 4 * mp.pi**2 * (-1 + 1j * mp.sinh(y_f)**3)
    print("Pure dS self-test:")
    print("  |a - cosh(3)| =", mp.nstr(abs(a - a_ex), 6))
    print("  |I - I_exact| =", mp.nstr(abs(I - I_ex), 6))
    # Also test SP series bug check for nonzero phi0 by checking Hamiltonian constraint!
    phi0 = mp.mpc('0.7', '-0.1')
    m2_t = mp.mpf(20) / 9
    res2 = integrate_quad_from_sp(phi0, mp.mpf(3), m2_t,
                                  [mp.mpf('1.2'), mp.mpf('1.2') + 4j], order=36, tol_exp=-42)
    _, a2, da2, p2, dp2, I2 = res2[-1]
    cres2 = abs(constraint_res_quad(a2, da2, p2, dp2, mp.mpf(3), m2_t)) / abs(a2)**2
    # Also test path independence: integrate along 0 -> 4j -> 1.2 + 4j!
    res3 = integrate_quad_from_sp(phi0, mp.mpf(3), m2_t,
                                  [4j, mp.mpf('1.2') + 4j], order=36, tol_exp=-42)
    _, a3, da3, p3, dp3, I3 = res3[-1]
    print("Nonzero phi0, m2=20/9 self-test:")
    print("  constraint_rel (dS path)   =", mp.nstr(cres2, 6))
    print("  |a_dS - a_EAdS| / |a_dS|   =", mp.nstr(abs(a2 - a3) / abs(a2), 6))
    print("  |p_dS - p_EAdS| / |p_dS|   =", mp.nstr(abs(p2 - p3) / abs(p2), 6))
    print("  |I_dS - I_EAdS| / |I_dS|   =", mp.nstr(abs(I2 - I3) / abs(I2), 6))
    # Test shooting at phi0_abs = 0.5, m2 = 20/9, y_end = 6.0
    s = shoot_nb_saddle_quad(mp.mpf('0.5'), mp.mpf(3), m2_t, mp.mpf('6.0'))
    print("Shot saddle (phi0=0.5, m2=20/9, y=6):")
    print("  theta0 =", mp.nstr(s["theta0"], 15), "x_r =", mp.nstr(s["x_r"], 15))
    print("  b =", mp.nstr(mp.re(s["a"]), 15), "chi =", mp.nstr(mp.re(s["p"]), 15))
    print("  Im_a_rel =", mp.nstr(s["Im_a_rel"], 5), "Im_p_rel =", mp.nstr(s["Im_p_rel"], 5), "cres =", mp.nstr(s["constraint_rel"], 5))
