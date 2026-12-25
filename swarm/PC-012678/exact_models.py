"""Exact analytical + high-precision mpmath analysis of Model 1 (pure dS)
and Model 2 (ABJM / cosh supergravity model of arXiv:2411.18396).
Outputs small JSON data to submission/PC-012678/data_exact_models.json.
"""
import json
import os
import mpmath as mp

mp.mp.dps = 60

def analyze_pure_ds():
    """Model 1: V = 3*H^2, H = 1, 8*pi*G = 1.
    a(tau) = sin(tau), endpoint tau_f = pi/2 + i*y_f, b = cosh(y_f).
    Horizontal split at tau_a = i*y_h, tau_b = pi/2 + i*y_h, b_h = sinh(y_h).
    I_a = 4*pi^2*(cosh^3(y_h) - 1)
    I_h = 4*pi^2*(-cosh^3(y_h) + i*sinh^3(y_h))
    I_d = 4*pi^2*i*(sinh^3(y_f) - sinh^3(y_h))
    I_ct(b_h) = -4*pi^2*(b_h^3 + 3/2*b_h)
    Note: I_reg^{BK}(b_h) = I_a + I_ct(b_h) -> -4*pi^2 as y_h -> inf.
    Exact finite-cutoff discrepancy: Delta_I = I_a + I_ct(b_h) - Re(I_total).
    """
    pi = mp.pi
    y_f = mp.mpf('4.0')
    b = mp.cosh(y_f)
    I_tot = 4 * pi**2 * (-1 + 1j * mp.sinh(y_f)**3)

    splits = []
    for label, y_h in [
        ("y_h = 1.0", mp.mpf('1.0')),
        ("y_h = 2.0", mp.mpf('2.0')),
        ("y_h = 3.0", mp.mpf('3.0')),
        ("y_h = y_f = 4.0 (horizontal)", y_f),
        ("b_h = b (matched radius)", mp.asinh(b)),
        ("y_h = 5.0 (overshoot)", mp.mpf('5.0')),
        ("y_h = 6.0 (overshoot)", mp.mpf('6.0')),
        ("y_h = 8.0 (overshoot)", mp.mpf('8.0')),
    ]:
        b_h = mp.sinh(y_h)
        I_a = 4 * pi**2 * (mp.cosh(y_h)**3 - 1)
        I_h = 4 * pi**2 * (-mp.cosh(y_h)**3 + 1j * mp.sinh(y_h)**3)
        I_d = 4 * pi**2 * 1j * (mp.sinh(y_f)**3 - mp.sinh(y_h)**3)
        I_ct = -4 * pi**2 * (b_h**3 + mp.mpf('1.5') * b_h)
        I_reg_bk = I_a + I_ct
        delta_I = I_reg_bk - mp.re(I_tot)
        asym_pred = 4 * pi**2 * (mp.mpf('3') / (8 * b_h) - mp.mpf('1') / (16 * b_h**3))
        sum_err = abs((I_a + I_h + I_d) - I_tot)
        splits.append({
            "label": label,
            "y_h": mp.nstr(y_h, 20),
            "b_h": mp.nstr(b_h, 20),
            "b_h_over_b": mp.nstr(b_h / b, 20),
            "I_reg_BK": mp.nstr(I_reg_bk, 25),
            "Delta_I_split": mp.nstr(delta_I, 20),
            "asym_2term_err": mp.nstr(abs(delta_I - asym_pred), 15),
            "contour_sum_err": mp.nstr(sum_err, 10),
        })
    return {
        "model": "pure_dS_4D (H=1, 8piG=1)",
        "y_f": mp.nstr(y_f, 20),
        "b": mp.nstr(b, 20),
        "Re_I_tot": mp.nstr(mp.re(I_tot), 25),
        "splits": splits,
    }


def abjm_fields(rho, c, L=mp.mpf('1')):
    """Exact solution of arXiv:2411.18396 Eqs. (2.2)-(2.3), (2.10), rewritten
    in u = exp(-rho) to avoid cancellation at large Re(rho).
    In EAdS convention: ds^2 = g_rhorho drho^2 + a_E(rho)^2 dOmega_3^2.
    Real EAdS leg: rho > 0 real (a_E > 0 real, bar_phi = i*varphi real).
    Asymptotic dS leg: Im(rho) = pi/2, Re(rho) = t -> +inf.
    Returns: g_rhorho, a_E, varphi, z_ztilde.
    """
    u = mp.exp(-rho)
    p = (1 + u)
    m = (1 - u)
    p2, m2 = p * p, m * m
    p4, m4 = p2 * p2, m2 * m2
    denom = p2 + c * m2
    g_rr = L**2 * (1 + c) * (p4 + c * m4) / (denom * denom)
    # Note: a_E^2 = 4*L^2*(1+c)*r^2*(1+c*r^4) / ((1-r^2)^2*(1+c*r^2)^2)
    # With r = m/p, 1-r^2 = 4u/p^2 => r^2/(1-r^2)^2 = m^2*p^2 / (16*u^2)
    a_E = L * mp.sqrt(1 + c) * m * p * mp.sqrt(p4 + c * m4) / (2 * u * denom)
    # zz = -c * (4u)^2 / denom^2
    zz = -16 * c * u * u / (denom * denom)
    varphi = mp.sqrt(6) * mp.atanh(mp.sqrt(zz))
    return g_rr, a_E, varphi, zz


def abjm_proper_time_fg(c, n_terms=10):
    """High-precision check of proper-time FG expansion for ABJM/cosh model
    using rho_p = int sqrt(g_rhorho) drho (normalized so w = e^{-rho_p} ~ e^{-rho}).
    Also directly evaluates action on EAdS leg, horizontal leg, and dS leg!
    """
    # Exact check of singularities in r and rho:
    # 1) 1 + c r^2 = 0 => r = +/- i / sqrt(c) => rho = 2 atanh(i/sqrt(c)) = 2i atan(1/sqrt(c))
    # 2) 1 + c r^4 = 0 => a_E = 0
    # 3) z*ztilde = 1 => (1+c)r^2 + ... => (1+c r^2)^2 + c(1-r^2)^2 = 0
    #    Check: (1+c^2+2c)... no: (1+c)r^4 + ...
    theta_B = 2 * mp.atan(1 / mp.sqrt(c))  # pole of g_rhorho on imaginary rho axis!
    # Check that at rho = i*theta_B, 1 + c*tanh^2(i*theta_B/2) = 1 - c*tan^2(theta_B/2) = 0!
    check_B = abs(1 + c * mp.tanh(1j * theta_B / 2)**2)

    # Integrate proper distance shift from rho = inf to rho_0:
    # rho_p(rho) - rho = int_rho^inf (1 - sqrt(g_rhorho(s))) ds
    def shift_integrand(s):
        if s > 20:
            return mp.mpf(0)
        g_rr, _, _, _ = abjm_fields(s, c)
        return 1 - mp.sqrt(g_rr)
    # Integrate shift on [rho_big, 25] to avoid singular endpoint transformation at inf

    # Also compute exact Euclidean action of EAdS leg (with GHY, BK counterterms, and S_SUSY)!
    # Action (2.1): S_bulk = int d^4x sqrt(g) [-R/2 + (1/2)(d phi)^2 - 3 cosh(sqrt(2/3) phi)]
    # On-shell: R = (d phi)^2 + 4 V_EAdS => -R/2 + (1/2)(d phi)^2 + V_EAdS = -V_EAdS = +3 cosh(sqrt(2/3) phi)!
    # WAIT: check sign! EOM: R_{mn} - (1/2) R g_{mn} = d_m phi d_n phi - g_{mn}((1/2)(d phi)^2 + V).
    # Trace: -R = -(d phi)^2 - 4 V => R = (d phi)^2 + 4 V.
    # On-shell bulk Lagrangian density: -R/2 + (1/2)(d phi)^2 + V = -V.
    # With GHY term -int sqrt(h) K (check sign!):
    # On EAdS ball of radius rho: V = -3 cosh(sqrt(2/3) phi).
    # Pure AdS (c=0): -V = +3, vol = 2*pi^2 int_0^rho sinh^3(s) ds = 2*pi^2 [cosh^3/3 - cosh + 2/3]
    # Wait: K = 3 a_E' / (a_E sqrt(g_rr)) = 3 coth(rho), sqrt(h) K = 2*pi^2 * 3 sinh^2(rho) cosh(rho).
    # Bulk + GHY = 2*pi^2 [cosh^3 - 3 cosh + 2 - 3 sinh^2 cosh] = 2*pi^2 [-2 cosh^3 + 2].
    # Check BK counterterm: +2*pi^2 * (2 a_E^3 + 3 a_E) = 2*pi^2 (2 sinh^3 + 3 sinh) -> cancels -2 cosh^3, leaves +4*pi^2!
    # Check eq (3.2) of 2411.18396: I_reg[c=0] = +4*pi^2! EXACT MATCH!
    def act_integrand(s):
        g_rr, a_E, varphi, _ = abjm_fields(s, c)
        V_EAdS = -3 * mp.cosh(mp.sqrt(mp.mpf('2') / 3) * varphi)
        return 2 * mp.pi**2 * mp.sqrt(g_rr) * a_E**3 * (-V_EAdS)

    def ghy_ct_terms(rho_val):
        g_rr, a_E, varphi, zz = abjm_fields(rho_val, c)
        # Compute da_E / drho accurately via complex step or direct derivative
        eps = mp.mpf('1e-25')
        _, a_p, _, _ = abjm_fields(rho_val + eps, c)
        _, a_m, _, _ = abjm_fields(rho_val - eps, c)
        da = (a_p - a_m) / (2 * eps)
        K = 3 * da / (a_E * mp.sqrt(g_rr))
        ghy = -2 * mp.pi**2 * a_E**3 * K
        # Standard minimal counterterms (with phi = varphi, m^2_AdS = -2, lam_- = 1):
        # Note: in EAdS, V = -3 - phi^2 + ..., I_ct = +2*pi^2*(2*a_E^3 + 3*a_E + (1/2)*a_E^3*phi^2)
        # WAIT: check sign of (1/2)*a_E^3*phi^2!
        # Let's check for c=1 at large rho: phi ~ -i*2*sqrt(6)*e^{-rho}, so phi^2 < 0!
        # V = -3 - phi^2 => -V = 3 + phi^2 < 3.
        # In pure AdS: I_bulk + I_GHY = -2*pi^2*(2*a_E^3 + 3*a_E) + 4*pi^2.
        # With phi = alpha e^{-rho}: I_bulk gets +(1/2)*a_E^3*phi^2? Let's compute!
        # a_E = (e^rho/2)*(1 - alpha^2 e^{-2rho}/8): -2*a_E^3 has +(3/4)*e^{rho}*alpha^2/4...
        # We compute it with both signs? No, derive: I_ct = 2*pi^2*a_E^3*(2 + 3/a_E^2 + (1/2)*varphi^2)
        # Check S_SUSY = 2*pi^2 * a_E^3 * (z1*z2*z3 + zt1*zt2*zt3) (eq 3.1 of 2411.18396)
        u = mp.exp(-rho_val)
        denom = (1 + u)**2 + c * (1 - u)**2
        z_prod = 64 * c * u**3 / denom**3
        zt_prod = -64 * c**2 * u**3 / denom**3
        S_susy = 2 * mp.pi**2 * a_E**3 * (z_prod + zt_prod)
        # For varphi = sqrt(6) atanh(sqrt(zz)), note z*zt = -c(1-r^2)^2/(1+cr^2)^2 = tanh^2(varphi/sqrt(6))
        # Using minimal scalar counterterm +(1/2)*a_E^3*varphi^2 (check sign in output!):
        I_ct_min = 2 * mp.pi**2 * (2 * a_E**3 + 3 * a_E + mp.mpf('0.5') * a_E**3 * varphi**2)
        return ghy, I_ct_min, S_susy

    # Integrate bulk from 0 to rho_h along real rho (avoiding singularities; real c > 0 has NONE on real rho!)
    I_exact_susy = 4 * mp.pi**2 * (1 - c) / (1 + c)
    I_exact_nonsusy = 4 * mp.pi**2 * ((1 - c) / (1 + c))**3

    # Verify dS leg and horizontal leg!
    # Pick t_f = 5.0 (so dS endpoint is rho_f = t_f + i*pi/2, Wait: on the straight line Im(rho)=pi/2,
    # a_E is NOT purely imaginary when c != 1!)
    rows = []
    # For c != 1, compute the proper-time asymptotic coefficients phi_B, phi_2, c_3:
    rho_big = mp.mpf('12.0')
    g_rr_b, a_E_b, varphi_b, _ = abjm_fields(rho_big, c)
    shift_b = mp.quad(shift_integrand, [rho_big, mp.mpf('40')])
    rho_p_b = rho_big - shift_b
    w_b = mp.exp(-rho_p_b)
    # Check w_b * a_E_b -> 1/2, varphi_b / (i*w_b) -> -varphi_B
    phi_B_exact = 4 * mp.sqrt(6) * mp.sqrt(c) / (1 + c)

    # First check bulk+GHY+CT at increasing rho_h on real EAdS axis (Im(rho)=0)
    # Also check contour shift Im(rho) = 0 -> Im(rho) = pi/2 (avoiding B at rho = i*theta_B!)
    for rho_h in [mp.mpf('1.5'), mp.mpf('2.5'), mp.mpf('4.0'), mp.mpf('6.0'), mp.mpf('8.0')]:
        I_bulk = mp.quad(act_integrand, [0, rho_h])
        ghy, I_ct_min, S_susy = ghy_ct_terms(rho_h)
        I_reg_min = I_bulk + ghy + I_ct_min
        I_reg_with_susy = I_reg_min + S_susy
        # Proper-time shift and bare data at rho_h
        shift_h = mp.quad(shift_integrand, [rho_h, mp.mpf('40')])
        rho_p_h = rho_h - shift_h
        _, a_E_h, varphi_h, _ = abjm_fields(rho_h, c)
        tilde_chi_h = 2 * a_E_h * varphi_h  # since w ~ 1/(2 a_E)
        rows.append({
            "rho_h": mp.nstr(rho_h, 12),
            "b_h": mp.nstr(mp.re(a_E_h), 18),
            "Im_b_h": mp.nstr(mp.im(a_E_h), 10),
            "chi_h_imag": mp.nstr(mp.im(varphi_h), 18),
            "tilde_chi_h_imag": mp.nstr(mp.im(tilde_chi_h), 18),
            "I_reg_min": mp.nstr(mp.re(I_reg_min), 20),
            "I_reg_min_minus_nonsusy": mp.nstr(mp.re(I_reg_min) - I_exact_nonsusy, 14),
            "I_reg_susy": mp.nstr(mp.re(I_reg_with_susy), 20),
            "I_reg_susy_minus_exact": mp.nstr(mp.re(I_reg_with_susy) - I_exact_susy, 14),
            "S_susy": mp.nstr(mp.re(S_susy), 16),
        })

    # Verify the two asymptotic EAdS legs: Im(rho) = 0 vs Im(rho) = pi!
    # At Im(rho) = 0: c; at Im(rho) = pi: r -> 1/r => sends c -> 1/c!
    rho_test = mp.mpf('6.0')
    _, a0, phi0, _ = abjm_fields(rho_test, c)
    _, api, phipi, _ = abjm_fields(rho_test + 1j * mp.pi, c)
    _, adS, phidS, _ = abjm_fields(rho_test + 1j * mp.pi / 2, c)
    _, a_inv, phi_inv, _ = abjm_fields(rho_test, 1 / c)
    # Check exact identity under rho -> rho + i*pi:
    # a_E(rho + i*pi, c) == -a_E(rho, 1/c) or +a_E(rho, 1/c)?
    # varphi(rho + i*pi, c) == -varphi(rho, 1/c) or conj?
    # Also check contour integral along Im(rho) = 0 -> i*pi/2 at Re(rho) = t_h = 6.0!
    I_h_to_dS = mp.quad(act_integrand, [rho_test, rho_test + 1j * mp.pi / 2])
    ghy0, ct0, s0 = ghy_ct_terms(rho_test)
    ghydS, ctdS, sdS = ghy_ct_terms(rho_test + 1j * mp.pi / 2)
    I_bulk0 = mp.quad(act_integrand, [0, rho_test])
    I_tot_dS = I_bulk0 + I_h_to_dS + ghydS + ctdS + sdS

    # Also test exact finite-(b, chi) injectivity / degeneracy for c vs 1/c!
    # Along the real-metric dS locus near Im(rho)=pi/2, solve Im(a_E^2)=0 and Im(varphi)=0!
    def find_real_dS_point(c_val, t_val):
        def eqs(y_im, phi_shift=0):
            return None
        # For real c > 0, find y such that a_E(t_val + i*y)^2 is real negative (i.e. Re(a_E) = 0)
        # Note: at t_val large, y ~ pi/2 + delta_y where delta_y = O(e^{-3 t_val})!
        y0 = mp.pi / 2
        def f_re(y):
            _, a_val, _, _ = abjm_fields(t_val + 1j * y, c_val)
            return mp.re(a_val)
        y_sol = mp.findroot(f_re, y0)
        g_rr, a_val, phi_val, _ = abjm_fields(t_val + 1j * y_sol, c_val)
        return y_sol, mp.im(a_val), phi_val, g_rr

    t_f = mp.mpf('4.0')
    y_c, b_c, chi_c, grr_c = find_real_dS_point(c, t_f)
    y_inv, b_inv, chi_inv, grr_inv = find_real_dS_point(1 / c, t_f)
    # Now check: for the SAME exact finite (b_c, Re(chi_c)) (note Im(chi_c) != 0 on Re(a_E)=0 when c!=1!):
    # Check what Im(chi_c) is!
    return {
        "c": mp.nstr(c, 15),
        "theta_B_singularity": mp.nstr(theta_B, 20),
        "check_B_residual": mp.nstr(check_B, 10),
        "phi_B_exact": mp.nstr(phi_B_exact, 25),
        "I_exact_susy": mp.nstr(I_exact_susy, 25),
        "I_exact_nonsusy": mp.nstr(I_exact_nonsusy, 25),
        "rho_h_convergence": rows,
        "shifted_leg_check": {
            "rho_test": mp.nstr(rho_test, 10),
            "a_E_0": mp.nstr(a0, 18),
            "phi_0": mp.nstr(phi0, 18),
            "a_E_pi": mp.nstr(api, 18),
            "phi_pi": mp.nstr(phipi, 18),
            "a_E_1overc": mp.nstr(a_inv, 18),
            "phi_1overc": mp.nstr(phi_inv, 18),
            "a_E_dS_straight": mp.nstr(adS, 18),
            "phi_dS_straight": mp.nstr(phidS, 18),
            "I_h_plus_ghy_plus_ct_Re": mp.nstr(mp.re(I_tot_dS), 20),
            "I_h_plus_ghy_plus_ct_Im": mp.nstr(mp.im(I_tot_dS), 20),
            "Re_I_tot_dS_minus_exact_susy": mp.nstr(mp.re(I_tot_dS) - I_exact_susy, 14),
            "S_susy_at_dS": mp.nstr(sdS, 16),
            "S_susy_at_EAdS": mp.nstr(s0, 16),
        },
        "dS_reality_check_t4": {
            "c_y_sol": mp.nstr(y_c, 20),
            "c_y_minus_pi_over_2": mp.nstr(y_c - mp.pi / 2, 14),
            "c_b": mp.nstr(b_c, 20),
            "c_chi": mp.nstr(chi_c, 20),
            "c_grr_im": mp.nstr(mp.im(grr_c), 14),
            "invc_y_minus_pi_over_2": mp.nstr(y_inv - mp.pi / 2, 14),
            "invc_b": mp.nstr(b_inv, 20),
            "invc_chi": mp.nstr(chi_inv, 20),
        },
        "c_to_1overc_note": "phi_B(c) == phi_B(1/c), I_reg(1/c) == -I_reg(c)",
    }


def main():
    out = {
        "model1_pure_dS": analyze_pure_ds(),
        "model2_ABJM_c_0p25": abjm_proper_time_fg(mp.mpf('0.25')),
        "model2_ABJM_c_1": abjm_proper_time_fg(mp.mpf('1.0')),
        "model2_ABJM_c_4": abjm_proper_time_fg(mp.mpf('4.0')),
    }
    os.makedirs("submission/PC-012678", exist_ok=True)
    path = "submission/PC-012678/data_exact_models.json"
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {path}")
    # Print compact summary
    print("\n=== Pure dS ===")
    for r in out["model1_pure_dS"]["splits"]:
        print(f"  {r['label']:28s} b_h={r['b_h'][:10]:10s} b_h/b={r['b_h_over_b'][:9]:9s} dI={r['Delta_I_split'][:13]}")
    for k in ["model2_ABJM_c_0p25", "model2_ABJM_c_1", "model2_ABJM_c_4"]:
        d = out[k]
        print(f"\n=== {k}: phi_B={d['phi_B_exact'][:12]}, I_susy={d['I_exact_susy'][:12]}, I_nonsusy={d['I_exact_nonsusy'][:12]}, theta_B={d['theta_B_singularity'][:10]} ===")
        for r in d["rho_h_convergence"]:
            print(f"  rho_h={r['rho_h']:4s} b_h={r['b_h'][:11]:11s} Im(tchi)={r['tilde_chi_h_imag'][:12]:12s} dI_min={r['I_reg_min_minus_nonsusy'][:12]:12s} dI_susy={r['I_reg_susy_minus_exact'][:12]}")
        s = d["shifted_leg_check"]
        print(f"  leg0: a={s['a_E_0'][:12]}, phi={s['phi_0'][:14]}")
        print(f"  legpi: a={s['a_E_pi'][:12]}, phi={s['phi_pi'][:14]}")
        print(f"  1/c: a={s['a_E_1overc'][:12]}, phi={s['phi_1overc'][:14]}")
        print(f"  dS_st: a={s['a_E_dS_straight'][:14]}, phi={s['phi_dS_straight'][:16]}")
        print(f"  Re(I_tot_dS)-I_susy = {s['Re_I_tot_dS_minus_exact_susy']}, Im(I_tot_dS) = {s['I_h_plus_ghy_plus_ct_Im'][:14]}")
        print(f"  dS_real@t=4: dy={d['dS_reality_check_t4']['c_y_minus_pi_over_2']}, chi={d['dS_reality_check_t4']['c_chi'][:20]}")

if __name__ == "__main__":
    main()
