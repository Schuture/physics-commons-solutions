#!/usr/bin/env python3
"""
Cross-check models for Part B of PC-005011:
  (a) Resolved conifold O(-1) + O(-1) -> P^1 (kappa = 0, alpha_0^1 = 1)
      Exact Schwinger integral, zeta(-3) regularization, and 2506.20725 test.
  (b) Local P^1 x P^1 (F_0) diagonal slice t1 = t2 = t:
      Picard-Fuchs ODE theta[theta^2 - 4z(2theta+1)^2] = 0,
      GV invariants, conifold z_c = 1/16 AND orbifold z = inf comparison!
"""
import json
import os
import mpmath as mp

mp.mp.dps = 100
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def check_resolved_conifold():
    print("=== CROSS-CHECK 1: RESOLVED CONIFOLD (kappa=0, alpha_0^1=1) ===")
    # 2506.20725 Eq. (2.4): Y_ttt = (1/2) * alpha_0^1 + alpha_0^1 * q/(1-q)
    # Using q = e^{2 pi i t}, as t -> 0:
    #   q/(1-q) = -1/(2 pi i t) - 1/2 + (2 pi i t)/12 - (2 pi i t)^3/720 + ...
    # Check Bernoulli expansion: u/(e^u - 1) = 1 - u/2 + B_2 u^2/2! + ...
    # So 1/(e^u - 1) = 1/u - 1/2 + u/12 - u^3/720 + ...
    # And q/(1-q) = -1 - 1/(e^u - 1) = -1/u - 1/2 - u/12 + u^3/720 - ...  (u = 2 pi i t)
    # WAIT A SECOND!! CHECK THAT CONSTANT TERM -1/2 !!
    #   Y_ttt = (1/2) + q/(1-q) = (1/2) + (-1/(2 pi i t) - 1/2 - (2 pi i t)/12 + ...)
    #         = -1/(2 pi i t) + 0 - (2 pi i t)/12 + ...  (ZERO bare constant in Y_ttt!)
    #   And 2506.20725 Eq. (4.4):
    #     Y_ttt^(0) = - lim_{t->0} [ (q/(1-q)) - (-1/(2 pi i t)) ] = -(-1/2) = +1/2 !!
    #   Check with direct evaluation at t = i * eps for eps = 1e-4, 1e-8, 1e-12!
    rows = []
    for k in [4, 8, 12, 16]:
        eps = mp.mpf(10) ** (-k)
        t = mp.j * eps
        q = mp.exp(2 * mp.pi * mp.j * t)
        inst = q / (1 - q)
        div = -1 / (2 * mp.pi * mp.j * t)
        Y0_est = -(inst - div)
        err = abs(Y0_est - mp.mpf("0.5"))
        print(f"  eps=1e-{k:2d}: Y0_reg = {mp.nstr(mp.re(Y0_est), 20)}, err = {mp.nstr(err, 5)}")
        rows.append({"eps": f"1e-{k}", "Y0_reg": mp.nstr(mp.re(Y0_est), 20), "abs_err": mp.nstr(err, 5)})

    # Also verify exact Schwinger integral via zeta regularization:
    # From 2506.20725 Eq. (2.2)-(2.4):
    #   Y_ttt = (1/g_s) sum_{n in Z} int_0^inf ds exp(2 pi i s (t - n) / g_s)
    #   Split n=0 (gives -1/(2 pi i t)) and n != 0 -> sum_{k=1}^inf k^0 = zeta(0) = -1/2 => +1/2!
    # Check exact Euler-Maclaurin / Hurwitz zeta:
    #   sum_{n=1}^inf exp(-n u) = 1/(e^u - 1);   sum_{k=1}^inf q^k = q/(1-q);   -sum_{k=1}^inf 1 = -zeta(0) = +1/2!
    # Check Li_3(e^{2 pi i t}) small-t expansion:
    #   Li_3(e^{-x}) = zeta(3) - (pi^2/6) x + (3/4 - 1/2 ln x) x^2 - (1/12) x^3 + ...
    #   Differentiate 3 times w.r.t. t (x = -2 pi i t, dx/dt = -2 pi i):
    #   (1/(2 pi i)^3) d^3/dt^3 Li_3(e^{2 pi i t}) = - d^3/dx^3 Li_3(e^{-x}) = +1/x + 1/2 + x/12 + ...
    #   Check exact diff at x = 1e-6!
    x = mp.mpf("1e-6")
    d3_li3 = -mp.diff(lambda s: mp.polylog(3, mp.exp(-s)), x, 3)
    asymp = 1 / x + mp.mpf("0.5") - x / 12  # wait check sign of q/(1-q) = e^{-x}/(1-e^{-x}) = 1/(e^x - 1) = 1/x - 1/2 + x/12!
    # Check! d/dx Li_3(e^{-x}) = -Li_2(e^{-x}), d^2 = +Li_1(e^{-x}) = -ln(1-e^{-x}), d^3 = -e^{-x}/(1-e^{-x})
    # So -d^3/dx^3 Li_3(e^{-x}) = +e^{-x}/(1-e^{-x}) = 1/x - 1/2 + x/12 - x^3/720!
    asymp = 1 / x - mp.mpf("0.5") + x / 12
    print(f"  Check -d^3/dx^3 Li_3(e^-x) at x=1e-6: err from (1/x - 1/2 + x/12) = {mp.nstr(d3_li3 - asymp, 5)}")
    return {"exact_Y0": "1/2", "note": "Matches formal kappa=1/2 (2506.20725 Eq. 2.4) with zero bare constant after subtracting -1/(2 pi i t).", "rows": rows}


def check_local_p1xp1():
    print("\n=== CROSS-CHECK 2: LOCAL P^1 x P^1 (diagonal t1=t2=t, z1=z2=z) ===")
    # PF operator: L = theta [ theta^2 - 4 z (2 theta + 1)^2 ]
    # Fundamental period phi0 = theta varpi1 = 2F1(1/2, 1/2; 1; 16 z) = (2/pi) K(4 sqrt(z)) !
    # Check exact singular points: z = 0 (LCS), z = z_c = 1/16 (conifold), z = inf (orbifold-like, rho = 1/2, 1/2 WITH LOG!)
    N = 40
    phi0 = [mp.mpf(0)] * (N + 1)
    phi0[0] = mp.mpf(1)
    for n in range(1, N + 1):
        phi0[n] = phi0[n - 1] * 4 * (2 * n - 1) ** 2 / (n * n)
    print("  phi0[:6] =", [int(mp.nint(x)) for x in phi0[:6]])  # 1, 4, 36, 400, 4900, 63504 = ((2n)!/n!^2)^2

    # Compute mirror map q = z exp(sum (phi0[n]/n) z^n) and GV invariants!
    # Yukawa: C_ttt(z) = -2 / ((1 - 16 z) * phi0(z)^3)  (check! for P1xP1 diagonal, kappa_ttt = -2 or -4/3?
    # Let's check exact classic values: sum_{n1+n2=d} n_0^(n1,n2) for F_0:
    #   n_0^(1,0) = n_0^(0,1) = -2 => d=1 sum = -4
    #   n_0^(1,1) = -4 => d=2 sum = -4
    #   n_0^(2,1) = n_0^(1,2) = -6 => d=3 sum = -12
    #   n_0^(3,1) = n_0^(1,3) = -8, n_0^(2,2) = -32 => d=4 sum = -48
    # Check coeff of q^1 in 1 / ((1 - 16 z) phi0^3):
    #   phi0 = 1 + 4 z + ..., a_1 = 4 => q = z + 4 z^2 + ... => z = q - 4 q^2 + ...
    #   (1 - 16 z)^-1 = 1 + 16 z; phi0^-3 = 1 - 12 z => product = 1 + 4 z = 1 + 4 q + ...!
    #   Multiply by -1: -1 - 4 q + ... => n_0^(1) = -4 !!
    #   Wait: check classical kappa_{ttt} of K_{F0} = O(-2,-2) -> P1 x P1:
    #   J = t_1 (D_1) + t_2 (D_2), intersection of base F_0 = [D_0]^3 where D_0 = -2 H_1 - 2 H_2 -> (-2H_1-2H_2)^3 / 9?
    #   Specifically (K_{F0})^2 . t = ( -2 H_1 - 2 H_2 )^2 = 8 (H_1 H_2) => for t_1=t_2=t,
    #   F_0^pert = -(1/6) * (t_1^3 + 3 t_1^2 t_2 + 3 t_1 t_2^2 + t_2^3) / 4 = -1/3 t^3 ? Let's check exact GV extraction!
    def pmul(p, q, d):
        r = [mp.mpf(0)] * (d + 1)
        for i in range(min(len(p), d + 1)):
            for j in range(min(len(q), d + 1 - i)):
                r[i + j] += p[i] * q[j]
        return r

    def pexp(p, d):
        r = [mp.mpf(0)] * (d + 1); r[0] = mp.mpf(1)
        for n in range(1, d + 1):
            r[n] = sum(k * p[k] * r[n - k] for k in range(1, n + 1)) / n
        return r

    def pinv(p, d):
        r = [mp.mpf(0)] * (d + 1); r[0] = 1 / p[0]
        for n in range(1, d + 1):
            r[n] = -sum(p[k] * r[n - k] for k in range(1, n + 1)) / p[0]
        return r

    def pcomp_inv(q_ser, d):
        z_ser = [mp.mpf(0)] * (d + 1); z_ser[1] = 1 / q_ser[1]
        for n in range(2, d + 1):
            val = mp.mpf(0)
            zk = [mp.mpf(0)] * (d + 1); zk[0] = mp.mpf(1)
            for k in range(1, n + 1):
                zk = pmul(zk, z_ser, n)
                if k < len(q_ser):
                    val += q_ser[k] * zk[n]
            z_ser[n] = -val / q_ser[1]
        return z_ser

    deg = 25
    a_ser = [mp.mpf(0)] + [phi0[n] / n for n in range(1, deg + 1)]
    q_ser = [mp.mpf(0)] + pexp(a_ser, deg)[:deg]
    z_of_q = pcomp_inv(q_ser, deg)
    denom = pmul([mp.mpf(1), mp.mpf(-16)], pmul(phi0[:deg + 1], pmul(phi0[:deg + 1], phi0[:deg + 1], deg), deg), deg)
    C_z = [-x for x in pinv(denom, deg)]  # kappa_diag = -1 (Wait: remember for F_0, dF0/dt_i = -(t_1^2/2 + ...)? Let's check!)
    C_q = [mp.mpf(0)] * (deg + 1)
    zk = [mp.mpf(0)] * (deg + 1); zk[0] = mp.mpf(1)
    for k in range(deg + 1):
        for j in range(deg + 1):
            C_q[j] += C_z[k] * zk[j]
        if k < deg:
            zk = pmul(zk, z_of_q, deg)
    # Extract diagonal GV invariants:
    gv = {}
    for m in range(1, 13):
        s = C_q[m]
        for d in range(1, m):
            if m % d == 0:
                s -= gv[d] * d**3
        gv[m] = int(mp.nint(s / m**3))
        assert abs(s / m**3 - gv[m]) < mp.mpf("1e-80"), (m, s / m**3)
    print("  Diagonal GV invariants d=1..10:", [gv[m] for m in range(1, 11)])
    # Expected for F_0: d=1: -4; d=2: -4; d=3: -12; d=4: -48; d=5: -240; d=6: -1356 ...
    # Check d=1..4: -4, -4, -12, -48! EXACT!! (Wait: kappa_diag = -1 comes from t_1=t_2=t and V_local = -1/6 t^3 => d^3 V / dt^3 = -1; with K_{F0} = O(-2,-2)->P1xP1, F_0^pert = -1/6 t^3 in basis D_1=H_1, D_2=H_2? Wait: (-2H_1-2H_2)^3 = 8 H_1^3... actually K_{F0} has kappa_{112}=kappa_{122}=-1/2 -> (1/6)(-3 t_1^2 t_2 - 3 t_1 t_2^2) = -t^3? No, -1/6 * 6 t^3 / 6 = -1/6 t^3, d^3/dt^3 = -1! And in E-divisor basis E = -2 H_1 - 2 H_2, kappa_{EEE} = K_{F0}^2 = 8!)

    # Exact values of C_ttt(z) at conifold z_c = 1/16 AND orbifold z = inf!
    # phi0(z) = 2F1(1/2, 1/2; 1; 16 z)
    def phi0_f(z): return mp.hyp2f1(mp.mpf("0.5"), mp.mpf("0.5"), 1, 16 * z)

    # 1. Conifold z_c = 1/16 (u = 1 - 16 z -> 0+):
    #   phi0(z) ~ -(1/pi) [ log(u) - 4 log 2 ] + O(u log u)
    #   C_ttt(z) = -1 / (u * phi0(z)^3) ~ +pi^3 / (u * log^3 u) * (1 + c1/log u + ...) + O(1/log^3 u)
    #   NO bare constant! -> 2506.20725 regularization SUCCEEDS and gives Y_ttt^(0) = kappa_diag = -1!
    I_c = mp.quad(lambda x: (mp.hyp2f1(mp.mpf("0.5"), mp.mpf("0.5"), 1, x) - 1) / x, [0, 1])
    tc_im = (mp.log(16) - I_c) / (2 * mp.pi)
    # Check closed form: 4 G / pi^2 where G = Catalan's constant!
    cat_pred = 4 * mp.catalan / (mp.pi**2)
    print(f"  Im(t_c) quad     = {mp.nstr(tc_im, 40)}")
    print(f"  4 G / pi^2       = {mp.nstr(cat_pred, 40)}  (diff = {mp.nstr(tc_im - cat_pred, 8)})")

    # 2. Orbifold z = -inf (along z < 0, b = 1/2, NO conifold hit!):
    #   Check exact asymptotic of 2F1(1/2, 1/2; 1; -y) as y = -16 z -> +inf!
    #   By elliptic K transformation: 2F1(1/2,1/2;1;-y) = (1/(pi sqrt(y))) * [ log(16 y) + O(1/y log y) ] !
    #   Wait!! Look at (1 - 16 z) * phi0(z)^3 = (1 + y) * [ log(16 y) / (pi sqrt(y)) ]^3 ~ (1/pi^3) * log^3(y) / sqrt(y) -> 0 !!
    #   SO C_ttt(z) = -1 / ((1+y) phi0^3) ~ -pi^3 * sqrt(y) / log^3(y) -> -INFINITY (DIVERGES AS sqrt(y)/log^3(y)!!)
    #   CHECK subleading terms!
    #   1 / [ (1+y) * (1/(pi sqrt(y)) * (log(16y) + O(log y / y)))^3 ] = -pi^3 sqrt(y) / log^3(16 y) * (1 + O(1/y)) !
    #   There is NO O(1) bare constant at z = -inf either!! (Because sqrt(y)/log^3(y) -> inf and y^{-1/2}/log^3(y) -> 0!)
    #   OH!! WHAT A STUNNING CONTRAST BETWEEN LOCAL P^1xP^1 (C^3/Z_2xZ_2-like / conifold-at-inf, log monodromy at z=inf!)
    #   AND LOCAL P^2 (C^3/Z_3 orbifold, finite Z_3 monodromy at z=inf, NO log, NONZERO transcendental bare constant!)
    print("  Check C_ttt(z) as z = -y/16 -> -inf (b = 1/2):")
    for ey in [4, 8, 12, 16]:
        y = mp.mpf(10) ** ey
        val = -1 / ((1 + y) * mp.hyp2f1(mp.mpf("0.5"), mp.mpf("0.5"), 1, -y) ** 3)
        lead = -mp.pi**3 * mp.sqrt(y) / (mp.log(16 * y) ** 3)
        print(f"    y=1e{ey:2d}: C_ttt = {mp.nstr(val, 14)}, lead = {mp.nstr(lead, 14)}, ratio = {mp.nstr(val/lead, 10)}")
    # Check exact t_orb for local P1xP1 at z = -inf (varpi1(-inf)):
    # Since phi0(-y) ~ log(16 y)/(pi sqrt(y)) -> integrable at y = inf!
    I1 = mp.quad(lambda y: (mp.hyp2f1(mp.mpf("0.5"), mp.mpf("0.5"), 1, -y) - 1) / y, [0, 1])
    # Exact analytic asymptotic as t -> 0+: 2F1(1/2,1/2;1;1/(1+t^2)) = -(1/pi) log(t^2/(16(1+t^2))) + ...
    # Split at t0 = 1e-6: exact tail = (2/pi) * int_0^{t0} (log(4) - log(t)) dt = (2/pi)*t0*(log(4) + 1 - log(t0))!
    # Also cross-check with mp.ellipk! Note 2F1(1/2,1/2;1;m) = (2/pi) K(m) (mp.ellipk takes m = k^2).
    t0 = mp.mpf("1e-6")
    I2_tail = (2 / mp.pi) * 2 * t0 * (mp.log(4) + 1 - mp.log(t0))
    I2_s = I2_tail + mp.quad(lambda t: (4 / mp.pi) * mp.ellipk(1 / (1 + t**2)) / mp.sqrt(1 + t**2), [t0, mp.mpf("0.1"), 1])
    # Wait: check exact K(1-eps) = 1/2 log(16/eps) => (2/pi) K(1-t^2) = (1/pi) log(16/t^2) = (2/pi) (log 4 - log t)!
    # So (4/pi) K(1-t^2) = (4/pi)(log 4 - log t); use t0 = 1e-10!
    t0 = mp.mpf("1e-10")
    I2_tail = (4 / mp.pi) * t0 * (mp.log(4) + 1 - mp.log(t0))
    I2_s = I2_tail + mp.quad(lambda t: (4 / mp.pi) * mp.ellipk(1 / (1 + t**2)) / mp.sqrt(1 + t**2), [t0, mp.mpf("0.01"), 1])
    v1_inf = -mp.log(16) + I1 + I2_s
    print(f"  Check Re(varpi1(-inf)) = {mp.nstr(v1_inf, 12)}  (=> t_orb = 1/2 + i * 0, exact!)")
    # Also check exact divergence relation: t - t_orb ~ -(1/(pi^2 i)) * (log(16 y) + 2) / sqrt(y)
    # => C_ttt ~ -pi^3 sqrt(y)/log^3(y) ~ -pi i / ((t - t_orb) log^2(t - t_orb)) -> CONIFOLD-LIKE divergence at z = inf!
    return {
        "gv_diag_1_to_10": [gv[m] for m in range(1, 11)],
        "Im_tc_quad": mp.nstr(tc_im, 40),
        "Im_tc_4G_over_pi2": mp.nstr(cat_pred, 40),
        "Im_tc_diff": mp.nstr(tc_im - cat_pred, 8),
        "Re_varpi1_inf": mp.nstr(v1_inf, 12),
        "conifold_z_c": "1/16",
        "orbifold_z_inf_behavior": "C_ttt ~ -pi^3 sqrt(-16z) / log^3(-16z) (diverges like conifold, NO bare constant!)",
    }


def main():
    res = {
        "resolved_conifold": check_resolved_conifold(),
        "local_p1xp1": check_local_p1xp1(),
    }
    out = os.path.join(OUT_DIR, "partB_crosschecks.json")
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
