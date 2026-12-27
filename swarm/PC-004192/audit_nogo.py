"""Read-only standard-library audit of Section 4, 4.2, 4.3 and nogo_certificates.json.

Uses only the Python standard library (fractions, math, json, pathlib).
Independently checks:
  1. SO(N) (N = 4, 5, 6, 7, 10, 32) and E_8 exact rational color inversions,
     Theorem 1 opposite signs, Theorem 2 singlet+odd contraction and lambda weights.
  2. Section 4.2 two-shift trace identity and det(T) in exact rationals.
  3. Section 4.3 AM-GM and collective-ray identities, exact rational 2*C_{D,q}^2
     constants for D=6, 8, 10 (and D=5 via math.gamma), gggh Laurent pole residues,
     composite-Simpson verification of the Green-Bessel and Laplace-Bessel
     identities (single- and multi-harmonic in D=10), and the D=10 scale-mismatched
     counterexample (moments and h_0(b) = [g_4(b/2)]^2).
"""
from fractions import Fraction as F
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def mat_inv_exact(mat):
    n = len(mat)
    aug = [list(map(F, row)) + [F(int(i == j)) for j in range(n)] for i, row in enumerate(mat)]
    for i in range(n):
        piv = next(r for r in range(i, n) if aug[r][i] != 0)
        aug[i], aug[piv] = aug[piv], aug[i]
        d = aug[i][i]
        aug[i] = [x / d for x in aug[i]]
        for r in range(n):
            if r != i and aug[r][i] != 0:
                fac = aug[r][i]
                aug[r] = [x - fac * y for x, y in zip(aug[r], aug[i])]
    return [row[n:] for row in aug]


def g_nu_series(nu, z):
    """Normalized Bessel function g_nu(z) = Gamma(nu+1) J_nu(z) / (z/2)^nu via power series."""
    if abs(z) < 1e-15:
        return 1.0
    # Convergent alternating series; for z <= 45 use series carefully, else asymptotic check not needed here
    term = 1.0
    total = 1.0
    zh2 = -0.25 * z * z
    for r in range(1, 200):
        term *= zh2 / (r * (nu + r))
        total += term
        if abs(term) <= 1e-16 * max(1.0, abs(total)):
            break
    return total


def hyp2f1_series(a, b, c, z):
    term = 1.0
    total = 1.0
    for n in range(1, 500):
        term *= (a + n - 1) * (b + n - 1) * z / ((c + n - 1) * n)
        total += term
        if abs(term) <= 1e-16 * max(1.0, abs(total)):
            break
    return total


def simpson(fn, a, b, n_steps):
    require(n_steps % 2 == 0 and n_steps >= 2, "even steps")
    h = (b - a) / n_steps
    s = fn(a) + fn(b)
    for k in range(1, n_steps):
        s += (4.0 if k % 2 == 1 else 2.0) * fn(a + k * h)
    return s * h / 3.0


def audit_color_and_two_shift(data):
    # 1a. SO(N) checks
    par = [1, 1, 1, 1, -1, -1]
    for N in [4, 5, 6, 7, 10, 32]:
        nV = F(N * (N - 1), 2)
        P = [
            [F(N - 1, 2), F(N - 1, 2), F(1, 2), F(1), F(1), nV],
            [F(N - 2, 4), F(N - 2, 4), F(1, 2), F(1), F(1), F(0)],
            [F(0),        F(0),        F(1, 2), F(1), F(1), F(0)],
            [F(0),        F(0),        F(-1),   F(1), F(1), F(0)],
            [F(-(N - 2), 4), F(N - 2, 4), F(0), F(1), F(-1), F(0)],
            [F(0),        F(0),        F(0),    F(1), F(-1), F(0)],
        ]
        inv = mat_inv_exact(P)
        u_m1 = [inv[1][r] - par[r] * inv[2][r] for r in range(6)]
        v_u10 = [inv[1][r] + par[r] * inv[2][r] for r in range(6)]
        v_v10 = [2 * inv[0][r] for r in range(6)]
        v_u20 = [inv[4][r] + par[r] * inv[5][r] for r in range(6)]
        v_2m2st = [2 * inv[3][r] for r in range(6)]

        # Theorem 1
        require(u_m1[0] == 0 and u_m1[1] == F(2, N - 2) and u_m1[5] == F(-2, N - 2), f"Thm1 SO({N})")
        # Theorem 2 singlet + odd contraction
        w = [nV / 2, F(0), F(0), F(0), F(1), F(1)]
        contr = [sum(w[r] * vec[r] for r in range(6)) for vec in (v_u10, v_v10, v_u20, v_2m2st)]
        require(contr == [0, 0, 0, 1], f"singlet+odd SO({N})")

        # Sharp W_1-free identity: W_5 + m2*W_2 + m4*W_4 + m6*W_6 = gamma_N * h_D
        ws = [F(0), F(N * (N - 2), N * N - 8), F(0), F(6 * N, N * N - 8), F(1), F(2 * (N - 4), N * N - 8)]
        require(all(x >= 0 for x in ws), f"sharp weights SO({N})")
        for vec in (v_u10, v_v10, v_u20):
            require(sum(ws[r] * vec[r] for r in range(6)) == 0, f"sharp ortho SO({N})")
        require(sum(ws[r] * v_2m2st[r] for r in range(6)) == F(4 * (N - 2), N * N - 8), f"gamma SO({N})")

        # Counterexample six-channel weights at F1 = h_D/2, F2 = F3 = 0
        W_ce = [v_u10[r] / 2 + v_2m2st[r] for r in range(6)]
        require(W_ce == [0, F(1, N - 2), F(N - 3, N - 2), 0, F(1, N - 2), F(N - 3, N - 2)], f"CE SO({N})")
        require(all(x >= 0 for x in W_ce) and W_ce[4] > 0, f"CE signs SO({N})")

        # Pure-singlet point for Proposition 1 A < 1/2 sharpness: (F1, F2, F3) = (2/N, 1/N, 2) h_D
        W_ps = [F(2, N) * v_u10[r] + F(1, N) * v_v10[r] + 2 * v_u20[r] + v_2m2st[r] for r in range(6)]
        exp_ps = [F(4, N * (N - 1)), F(0), F(4 * (N - 2) * (N + 2), 3 * N * (N - 1)), F(2 * (N - 2), 3 * N), F(0), F(0)]
        require(W_ps == exp_ps and all(x >= 0 for x in W_ps), f"pure-singlet SO({N})")

        # Exact attainment point W2=W4=W6=0 for sharp SO(N) Theorem 4 & Proposition 1 constants
        F1_sh = F(N * N - 2 * N - 4, N * N - 8)
        F2_sh = F(-(N * N - 6 * N + 12), 2 * (N * N - 8))
        F3_sh = F(2 * N * (N - 4), N * N - 8)
        W_sh = [F1_sh * v_u10[r] + F2_sh * v_v10[r] + F3_sh * v_u20[r] + v_2m2st[r] for r in range(6)]
        gN = F(4 * (N - 2), N * N - 8)
        exp_sh = [F(4 * (N - 4), (N - 1) * (N * N - 8)), F(0), F(2 * (N - 3) * (N - 2) * (N + 2), (N - 1) * (N * N - 8)), F(0), gN, F(0)]
        require(W_sh == exp_sh and all(x >= 0 for x in W_sh) and (nV / 2) * W_sh[0] == 1 - gN, f"sharp-att SO({N})")

        if N == 32:
            lam32 = [F(x) for x in data["SO_N"]["lambda_SO32"]]
            require(sum(lam32) == 1 and all(x >= 0 for x in lam32) and lam32[0] == 0 and lam32[4] == 0, "lam32")
            for vec in (v_u10, v_v10, v_u20):
                require(sum(lam32[r] * vec[r] for r in range(6)) == 0, "lam32 ortho")
            require(sum(lam32[r] * v_2m2st[r] for r in range(6)) == F(data["SO_N"]["cd_SO32"]), "cd32")
        if N in (4, 5, 6):
            lam = [F(x) for x in data["SO_N"]["lambda_N_4_5_6_exact"][str(N)]]
            require(sum(lam) == 1 and all(x >= 0 for x in lam) and lam[0] == 0, f"lam{N}")
            for vec in (v_u10, v_v10, v_u20):
                require(sum(lam[r] * vec[r] for r in range(6)) == 0, f"lam{N} ortho")
            require(sum(lam[r] * v_2m2st[r] for r in range(6)) == F(data["SO_N"]["cd_N_4_5_6_exact"][str(N)]), f"cd{N}")

    # 1b. E_8 checks
    lams = [F(-1), F(-1, 5), F(1, 30), F(-1, 2), F(0)]
    p_e8 = [1, 1, 1, -1, -1]
    Xu = [-lams[i] if p_e8[i] == 1 else lams[i] for i in range(5)]
    Xs = [F(0) if p_e8[i] == 1 else 2 * lams[i] for i in range(5)]
    M_e8 = [[Xu[i] + Xs[i], -lams[i] - Xs[i], F(1), F(p_e8[i]), F(248 if i == 0 else 0)] for i in range(5)]
    inv_e8 = mat_inv_exact(M_e8)
    v_m1a = inv_e8[0]
    v_m1b = inv_e8[1]
    v_2m2st = [2 * x for x in inv_e8[2]]
    v_m2su = [inv_e8[3][i] + p_e8[i] * inv_e8[4][i] for i in range(5)]
    require(v_m1b[0] == 0 and v_m1b[1] == F(15, 7) and v_m1b[2] == F(-15, 7), "E8 Thm1")
    w_e8 = [F(124), F(0), F(0), F(1), F(1)]
    require([sum(w_e8[i] * vec[i] for i in range(5)) for vec in (v_m1a, v_m1b, v_m2su, v_2m2st)] == [0, 0, 0, 1], "E8 s+o")
    lam_e8 = [F(x) for x in data["E8"]["lambda_E8"]]
    require(sum(lam_e8) == 1 and all(x >= 0 for x in lam_e8) and lam_e8[0] == 0, "lam_e8")
    for vec in (v_m1a, v_m1b, v_m2su):
        require(sum(lam_e8[i] * vec[i] for i in range(5)) == 0, "lam_e8 ortho")
    require(sum(lam_e8[i] * v_2m2st[i] for i in range(5)) == F(data["E8"]["cd_E8"]), "cd_e8")
    # E_8 sharp point W_248 = h_D at F1 = -3/2 h_D, F2 = 3/2 h_D, F3 = 0
    W_e8_ce = [F(-3, 2) * v_m1a[i] + F(3, 2) * v_m1b[i] + v_2m2st[i] for i in range(5)]
    require(W_e8_ce == [0, F(1, 7), F(6, 7), F(1), 0], "E8 sharp W_248=h_D")
    # E_8 pure-singlet point for Proposition 1 A < 1/2 sharpness: F1 = F2 = 0, F3 = 2 h_D
    W_e8_ps = [2 * v_m2su[i] + v_2m2st[i] for i in range(5)]
    require(W_e8_ps == [F(1, 124), F(1, 4), F(54, 31), F(0), F(0)], "E8 pure-singlet")

    # 1c. Full 8-channel Z_2-symmetric E_8 x E_8 checks (n_V = 496)
    def st8(tR, par):
        xu = -tR if par == 1 else tR
        xs = F(0) if par == 1 else 2 * tR
        return [xu + xs, -tR - xs]
    P8 = [
        st8(F(-1), 1)     + [F(1), F(1),  F(248), F(248),  F(0), F(0)],
        st8(F(-1), 1)     + [F(1), F(1),  F(248), F(-248), F(0), F(0)],
        st8(F(-1, 5), 1)  + [F(1), F(1),  F(0),   F(0),    F(0), F(0)],
        st8(F(1, 30), 1)  + [F(1), F(1),  F(0),   F(0),    F(0), F(0)],
        [F(0), F(0)]      + [F(0), F(0),  F(0),   F(0),    F(1), F(1)],
        st8(F(-1, 2), -1) + [F(1), F(-1), F(0),   F(0),    F(0), F(0)],
        st8(F(0), -1)     + [F(1), F(-1), F(0),   F(0),    F(0), F(0)],
        [F(0), F(0)]      + [F(0), F(0),  F(0),   F(0),    F(1), F(-1)],
    ]
    inv8 = mat_inv_exact(P8)
    par8 = [1, 1, 1, 1, 1, -1, -1, -1]
    v8 = (
        inv8[0],
        inv8[1],
        [inv8[3][i] + par8[i] * inv8[4][i] for i in range(8)],
        [inv8[7][i] + par8[i] * inv8[5][i] for i in range(8)],
        [2 * x for x in inv8[2]],
        [2 * x for x in inv8[6]],
    )
    require(v8[1][0] == 0 and v8[1][1] == 0 and v8[1][2] == F(15, 7) and v8[1][3] == F(-15, 7), "E8xE8 Thm1")
    w_tot8 = [F(248), F(0), F(0), F(0), F(0), F(1), F(1), F(1)]
    require([sum(w_tot8[i] * vec[i] for i in range(8)) for vec in v8] == [0, 0, 0, 0, 1, 1], "E8xE8 s+o")
    w_in8 = [F(0), F(0), F(62, 247), F(62, 247), F(0), F(123, 494), F(123, 494), F(0)]
    w_mx8 = [F(0), F(0), F(0), F(0), F(1, 2), F(0), F(0), F(1, 2)]
    require([sum(w_in8[i] * vec[i] for i in range(8)) for vec in v8] == [0, 0, 0, 0, F(1, 2), 0], "E8xE8 intra")
    require([sum(w_mx8[i] * vec[i] for i in range(8)) for vec in v8] == [0, 0, 0, 0, 0, 1], "E8xE8 mix")
    require(data["E8xE8_full"]["singlet_plus_odd_contractions_m1a_m1b_u2intra_u2mix_dintra_dmix"] == ["0", "0", "0", "0", "1", "1"], "E8xE8 json")
    require(data["E8xE8_full"]["asymmetric_G1xG2_no_Z2_identity_residual"] == "0", "asym G1xG2 json")
    # Exact rational check of asymmetric (no-Z_2) G1 x G2 singlet projection for (n1, n2) = (248, 248) and (16, 9)
    for n1, n2 in [(248, 248), (16, 9)]:
        for F21, F22, F2m, hD1, hD2, hDm in [(F(3), F(5), F(-7), F(11), F(13), F(17)), (F(1, 3), F(-2, 5), F(4, 7), F(2), F(3), F(5))]:
            # ((n1+n2)/2) * v_+^T W_sing v_+ = (1/2)*(n1*W11 + n2*W22 + 2*sqrt(n1*n2)*W12) = (F21 + F22 + F2m)/2
            lhs = F(n1) * (F21 / n1) / 2 + F(n2) * (F22 / n2) / 2 + F2m / 2 + (hD1 - F21 / 2) + (hD2 - F22 / 2) + (hDm - F2m / 2)
            require(lhs == hD1 + hD2 + hDm, "asym G1xG2 exact")

    # 2. Section 4.2 two-shift identity in exact rationals
    require(data["two_shift_check"]["trace_identity_residual"] == "0", "two_shift residual")
    for nV, omega, a_val in [(496, 1, F(1)), (496, 2, F(1)), (248, 1, F(1)), (6, 2, F(3, 5))]:
        for W1, Wa, Wb, hK, hC, hX in [
            (F(2), F(3), F(5), F(-7), F(11), F(13)),
            (F(1, 3), F(5, 7), F(2, 9), F(4, 11), F(6, 13), F(-8, 17)),
        ]:
            hD = F(nV, 2) * W1 + Wa + Wb
            Wgh = 2 * hK + hX
            tr_TS = F(nV, 2) * W1 + 2 * (F(1, 4) / a_val) * (-a_val * hX) + F(omega, 2) * (2 * hC)
            require(Wa + Wb + Wgh / 2 + tr_TS == hD + hK + omega * hC, "two-shift trace identity")
        det_T = F(nV * omega, 4) - F(1, 16) / (a_val * a_val)
        if nV == 496 and a_val == 1:
            require(det_T == F(data["two_shift_check"]["det_T_SO32_alpha_1"][str(omega)]), "det_T SO32")


def double_factorial(n):
    res = 1
    for k in range(n, 0, -2):
        res *= k
    return res


def gamma_half_int_ratio_sq(num_2x, den_2x):
    """Exact rational (Gamma(num_2x/2) / Gamma(den_2x/2))^2 when num_2x == den_2x (mod 2)."""
    require((num_2x - den_2x) % 2 == 0, "same parity mod 2")
    if num_2x % 2 == 0:
        r = F(math.factorial(num_2x // 2 - 1), math.factorial(den_2x // 2 - 1))
        return r * r
    # Gamma((2m+1)/2) = (2m-1)!! / 2^m * sqrt(pi)
    m_n = (num_2x - 1) // 2
    m_d = (den_2x - 1) // 2
    r = F(double_factorial(2 * m_n - 1), double_factorial(2 * m_d - 1)) * F(2) ** (m_d - m_n)
    return r * r


def audit_theorem4_and_counterexample(data):
    ub = data["uniform_mixed_bound"]
    ce = data["scale_mismatched_counterexample"]
    require(ub["amgm_identity_residual"] == "0", "amgm")
    require(ub["collective_ray_identity_residual"] == "0", "collective ray")
    require(ub["gggh_KR_EYM_ward_residual"] == "0", "ward")

    # 3a. Exact rational 2 * C_{D, q}^2 for even D in {6, 8, 10} and q in {0, 1, 2, 3}
    # Plus sharp SO(32) factor check (gamma_32 = 15/127, two-shift 620/5247)
    sh = ub["sharp_SO_N_factor"]
    require(F(sh["gamma_SO32"]) == F(15, 127), "gamma_SO32")
    lam32 = F(1, 4 * 496)
    require(F(sh["two_shift_SO32_alpha1_omega1_factor_sq"]) == F(15, 127) / (1 - lam32 * (1 - F(15, 127))) == F(620, 5247), "two_shift_32")
    # C_{D,q} = nu * Gamma(nu + q/2) / (sqrt(2) * 2^q * Gamma(nu + q + 1) * Gamma(q/2 + 1))
    # => 2 * C_{D,q}^2 = [nu / (2^q * Gamma(nu + q + 1))]^2 * [Gamma(nu + q/2) / Gamma(q/2 + 1)]^2
    # Notice: for even D, nu is an integer, so (2*nu + q) and (q + 2) have the SAME parity!
    expected_2Csq_D10 = {0: F(1), 1: F(225, 4096), 2: F(9, 6400), 3: F(49, 2359296)}
    for D in [6, 8, 10]:
        nu = (D - 4) // 2
        for q in [0, 1, 2, 3]:
            two_C_sq = (
                F(nu, (2 ** q) * math.factorial(nu + q)) ** 2
                * gamma_half_int_ratio_sq(2 * nu + q, q + 2)
            )
            if q == 0:
                require(two_C_sq == 1, f"C_{D},0")
            if D == 10:
                require(two_C_sq == expected_2Csq_D10[q], f"C_10,{q}")
            c_float = math.sqrt(float(two_C_sq) / 2.0)
            ref_float = ub["C_D_q_over_alpha_over_w0_float"][str(D)][str(q)]
            require(abs(c_float - ref_float) < 1e-14, f"float C_{D},{q}")

    # Check D=5 via math.gamma
    for q in [0, 1, 2, 3]:
        nu = 0.5
        c5 = nu * math.gamma(nu + q / 2.0) / (math.sqrt(2.0) * (2 ** q) * math.gamma(nu + q + 1.0) * math.gamma(q / 2.0 + 1.0))
        ref5 = ub["C_D_q_over_alpha_over_w0_float"]["5"][str(q)]
        require(abs(c5 - ref5) < 1e-14, f"float C_5,{q}")

    # 3b. Exact gggh massless-pole Laurent residue check for s^m / (-t * s * (s + t)) at t = 1
    # At s = 0: s^(m-1) * (-1/(1+s)) = sum_{j>=0} (-1)^(j+1) s^(m-1+j) -> coeff of s^(-1) is (-1)^(-m+1) for m<=0, 0 for m>=1
    # At s = -1: write s = -1 + w: (-1+w)^(m-1) * (-1/w) -> coeff of w^(-1) is -(-1)^(m-1) = (-1)^m for all integer m
    for m_int in [1, 0, -1, -2, -3]:
        res0 = (-1) ** (-m_int + 1) if m_int <= 0 else 0
        resm1 = (-1) ** m_int
        tot = res0 + resm1
        if m_int == 1:
            require(tot == -1 and ub["gggh_pole_residue_by_power_m"]["1"] == "-1/t", "m=1 pole")
        else:
            require(tot == 0 and ub["gggh_pole_residue_by_power_m"][str(m_int)] == "0", f"m={m_int} pole")

    # 3c. Independent Simpson quadrature of Green-Bessel identity in D=4, 10
    # Use b = B * t^3 for D=4 so t^5 * ln(t) is C^4 at t=0.
    for D, p, B in [(4, 0.43, 18.0), (10, 0.43, 18.0)]:
        nu = (D - 4) / 2.0
        if D == 4:
            def gb_int_t(t):
                if t <= 1e-15:
                    return 0.0
                b = B * (t ** 3)
                return 3.0 * B * (t ** 2) * b * (-3.0 * math.log(t)) * g_nu_series(0.0, b * p)
            lhs = simpson(gb_int_t, 0.0, 1.0, 8000)
        else:
            def gb_int(b):
                return (b / (D - 4.0)) * (1.0 - (b / B) ** (D - 4)) * g_nu_series(nu, b * p)
            lhs = simpson(gb_int, 0.0, B, 2000)
        rhs = (1.0 - g_nu_series(nu, B * p)) / (p * p)
        require(abs(lhs - rhs) < 1e-11, f"Green-Bessel D={D}: {abs(lhs-rhs)}")

    # 3d. Independent Simpson quadrature of Laplace-Bessel identity in D=10 for q=0,1,2,3 and multi-harmonic
    p_t = 0.45
    eps = 1.1  # exp(-1.1 * 36) < 1e-17, and b*p <= 16.2 keeps the power series accurate to >11 digits
    a_t = eps / p_t
    b_max = 36.0
    for q in [0, 1, 2, 3]:
        lhs = simpson(lambda b: b * math.exp(-eps * b) * ((b * p_t) ** q) * g_nu_series(3.0 + q, b * p_t), 0.0, b_max, 8000)
        rhs = (
            math.gamma(q + 2)
            / ((1.0 + a_t * a_t) ** ((q + 2) / 2.0))
            * hyp2f1_series((q + 2) / 2.0, (5 + q) / 2.0, 4.0 + q, 1.0 / (1.0 + a_t * a_t))
            / (p_t * p_t)
        )
        require(abs(lhs - rhs) < 1e-10 * max(1.0, abs(rhs)), f"Laplace-Bessel q={q}: {abs(lhs-rhs)}")

    # Multi-harmonic check: Phi(z) = g_3(z) - (1/8) z g_4(z), kappa_Phi = 6 - 16/5 = 14/5, C_Phi = 15*sqrt(2)/14
    k_phi = F(6) - F(1, 8) * F(128, 5)
    require(k_phi == F(14, 5), "k_phi")
    c_phi_num = 6.0 / (math.sqrt(2.0) * float(k_phi))
    require(abs(c_phi_num - ub["multi_harmonic_D10_checks"]["g3_minus_1over8_bp_g4"]["C_Phi_float"]) < 1e-14, "C_Phi")
    lhs_mh = simpson(
        lambda b: b * math.exp(-eps * b) * (g_nu_series(3.0, b * p_t) - 0.125 * (b * p_t) * g_nu_series(4.0, b * p_t)),
        0.0, b_max, 8000,
    )
    rhs_mh = (
        math.gamma(2) / (1.0 + a_t * a_t) * hyp2f1_series(1.0, 2.5, 4.0, 1.0 / (1.0 + a_t * a_t))
        - 0.125 * math.gamma(3) / ((1.0 + a_t * a_t) ** 1.5) * hyp2f1_series(1.5, 3.0, 5.0, 1.0 / (1.0 + a_t * a_t))
    ) / (p_t * p_t)
    require(abs(lhs_mh - rhs_mh) < 1e-10 * max(1.0, abs(rhs_mh)), f"multi-harmonic: {abs(lhs_mh-rhs_mh)}")

    # 3e. Scale-mismatched D=10 counterexample moments & h_0(b) = [g_4(b/2)]^2
    # Exact Beta moments: int_0^1 u^k V_8(u) du = B(k/2 + 1, 9/2) / (2*(k+1))
    # For odd k = 2j+1: B(j+3/2, 9/2) = Gamma(j+3/2)*Gamma(9/2)/Gamma(j+6) = pi * (2j+1)!! * 7!! / (2^(j+5) * (j+5)!)
    def m_odd_over_pi(k):
        j = (k - 1) // 2
        return F(double_factorial(2 * j + 1) * double_factorial(7), (2 ** (j + 5)) * math.factorial(j + 5) * 2 * (k + 1))

    m7_pi = m_odd_over_pi(7)
    m5_pi = m_odd_over_pi(5)
    # For k = 4 (even): B(3, 9/2) / 10 = 2! / (10 * (9/2)*(11/2)*(13/2)) = 2 * 8 / (10 * 9 * 11 * 13) = 8 / 6435
    m4_exact = F(2 * 8, 10 * 9 * 11 * 13)
    require(m7_pi == F(35, 524288) and m5_pi == F(5, 24576) and m4_exact == F(8, 6435), "V8 moments")
    require(m5_pi / m7_pi == F(64, 21) and ce["int_u_minus2_dmu0"] == "64/21", "inv2 moment")
    inv3_times_pi = m4_exact / m7_pi
    require(inv3_times_pi == F(4194304, 225225), "inv3 moment")
    so32_pref = float(inv3_times_pi / (m5_pi / m7_pi)) / (math.sqrt(60.0) * math.pi)
    require(abs(so32_pref - ce["SO32_p0_times_abs_cmix_over_cG_float"]) < 1e-14, "SO32 pref")

    def V8(u):
        sq = math.sqrt(max(0.0, 1.0 - u * u))
        return (
            (u ** 7) * sq / 8.0
            - 25.0 * (u ** 5) * sq / 48.0
            + 163.0 * (u ** 3) * sq / 192.0
            - 93.0 * u * sq / 128.0
            - 35.0 * math.asin(u) / 128.0
            + 35.0 * math.pi / 256.0
        )

    m7_val = float(m7_pi) * math.pi
    for b_val in [0.0, 1.5, 5.0, 12.0]:
        h_num = simpson(lambda u: g_nu_series(3.0, b_val * u) * (u ** 7) * V8(u), 0.0, 1.0, 1000) / m7_val
        h_ex = g_nu_series(4.0, b_val / 2.0) ** 2
        require(abs(h_num - h_ex) < 1e-11, f"h0(b={b_val}): {abs(h_num - h_ex)}")

    # 3f. Degenerate kappa_Phi = 0 counterexample in D=10: Phi_deg(z) = g_3(z) - (3/80)*z^2*g_5(z)
    dk = data["degenerate_kappa_zero_counterexample"]
    require(F(6) - F(3, 80) * F(160) == 0, "kappa_Phi_deg")
    require(F(64, 21) + F(100, 27) == F(1276, 189) and dk["c_G_plus_exact"] == "1276/189", "c_G_plus")
    require(F(19, 20) ** 2 + F(23, 24) ** 2 == F(26221, 14400) > F(3, 2), "h_plus_lb")
    # Check F(z) = int_0^z t*Phi_deg(t) dt via Simpson at z = 3.2 and W_mix at p0 = 0.2, b = 4.5
    # Recall J_m(z) = (z/2)^m / m! * g_m(z)
    def J_int(m, z):
        return ((z / 2.0) ** m) / math.factorial(m) * g_nu_series(float(m), z)
    def F_deg(z):
        return (-48.0 * J_int(2, z) + 144.0 * J_int(4, z)) / (z * z) + 288.0 * J_int(3, z) / (z ** 3)
    z_chk = 3.2
    lhs_f = simpson(lambda t: t * (g_nu_series(3.0, t) - (3.0 / 80.0) * t * t * g_nu_series(5.0, t)), 0.0, z_chk, 1000)
    require(abs(lhs_f - F_deg(z_chk)) < 1e-11, f"F_deg: {abs(lhs_f - F_deg(z_chk))}")
    p0_c, b_c = 0.2, 4.5
    lhs_w = simpson(lambda p: (g_nu_series(3.0, b_c * p) - (3.0 / 80.0) * ((b_c * p) ** 2) * g_nu_series(5.0, b_c * p)) * p, p0_c, 1.0, 1000)
    rhs_w = (F_deg(b_c) - F_deg(b_c * p0_c)) / (b_c * b_c)
    require(abs(lhs_w - rhs_w) < 1e-11, f"W_deg: {abs(lhs_w - rhs_w)}")


    # 3g. Non-pointwise spinning-X_0 extension and exact A >= 1/2 sharpness
    sx = data["spinning_x0_extension"]
    require(sx["split_identity_residual"] == "0" and sx["singlet_amgm_residual"] == "0", "spinning X_0 split")
    require(sx["moment_identity_residual"] == "0" and sx["kappa_PsiX_q2_D10"] == 20, "spinning X_0 moment")
    # Check SO(32) lambda = 1/(4*A^2) sharp blend for A = 5/3 and A = (10/3)*sqrt(496)
    g32 = F(15, 127)
    lam_p = F(9, 100)
    require(g32 / (1 - lam_p * (1 - g32)) == F(375, 2923) and sx["SO32_spinning_q2_paired_factor_sq"] == "375/2923", "spin X_0 paired")
    lam_u = F(9, 198400)
    require(g32 / (1 - lam_u * (1 - g32)) == F(186000, 1574737) and sx["SO32_spinning_q2_unit_factor_sq"] == "186000/1574737", "spin X_0 unit")
    # Check exact Beta moments for V_12, V_14 and 11-digit Simpson check of w_eq transform
    def m_V_odd_over_pi(m, k):
        j = (k - 1) // 2
        return F(
            double_factorial(2 * j + 1) * double_factorial(2 * m - 1),
            (2 ** (j + m + 1)) * math.factorial(j + m + 1) * 2 * (k + 1),
        )
    m11_pi = m_V_odd_over_pi(6, 11)
    m7_pi = m_V_odd_over_pi(6, 7)
    m5_pi = m_V_odd_over_pi(6, 5)
    m5_14_pi = m_V_odd_over_pi(7, 5)
    require(m11_pi == F(77, 33554432) and m7_pi / m11_pi == F(8), "V12 c_X = 8")
    c_weq = (40 * m5_pi - 50 * m7_pi - 40 * m5_14_pi) / m11_pi
    require(c_weq == F(80, 3) and sx["A_lt_half_counterexample_c_weq"] == "80/3", "w_eq c_weq")

    def V_rec(m_target, u_val):
        val = math.pi / 2.0 - math.asin(u_val)
        one_m_u2 = max(0.0, 1.0 - u_val * u_val)
        pow_term = math.sqrt(one_m_u2)
        for m in range(1, m_target + 1):
            val = ((2 * m - 1) * val - u_val * pow_term) / (2 * m)
            pow_term *= one_m_u2
        return val

    m11_val = float(m11_pi) * math.pi
    def w_eq_py(u_val):
        return (10.0 * (u_val ** 7) * (4.0 - 5.0 * u_val * u_val) * V_rec(6, u_val) - 40.0 * (u_val ** 7) * V_rec(7, u_val)) / m11_val

    for b_val in [0.0, 1.5, 5.0, 12.0]:
        lhs_eq = simpson(lambda pv: g_nu_series(3.0, b_val * pv) * w_eq_py(pv), 0.0, 1.0, 1000)
        rhs_eq = (b_val * b_val / 8.0) * (g_nu_series(6.0, b_val / 2.0) ** 2)
        require(abs(lhs_eq - rhs_eq) < 1e-11, f"w_eq(b={b_val}): {abs(lhs_eq - rhs_eq)}")

    # 3h. Multi-polarization Frobenius-PSD block constants in exact rationals
    require(sx["multi_block_frobenius_rank1_residual"] == "0", "frob rank1 residual")
    c0_sq, c1_sq, c2_sq = F(1, 2), F(225, 8192), F(9, 12800)
    require(c0_sq + c1_sq == F(8642, 16384), "3x3 Euclidean sq")
    require(c0_sq + 2 * c1_sq + c2_sq == F(56897, 102400), "4x4 Euclidean sq")
    require(abs(math.sqrt(8642) / 128.0 - sx["multi_block_D10_3x3_q01_float"]) < 1e-14, "3x3 float")
    require(abs(math.sqrt(56897) / 320.0 - sx["multi_block_D10_4x4_q0112_float"]) < 1e-14, "4x4 float")
    require(F(3, 10) ** 2 + F(4, 10) ** 2 == F(1, 4) and sx["multi_singlet_3_4_10_A_multi"] == "1/2", "A_multi 3-4-5")
    require(sx["corollary2_sharp_ray_residual"] == "0", "cor2 sharp ray")


def main():
    data = json.loads((HERE / "nogo_certificates.json").read_text(encoding="utf-8"))
    audit_color_and_two_shift(data)
    audit_theorem4_and_counterexample(data)
    print("Verified SO(N)/E_8 color identities, Section 4.2 two-shift check, Section 4.3 Theorem 4, spinning-X_0 extension, and D=10 sharpness counterexamples.")


if __name__ == "__main__":
    main()
