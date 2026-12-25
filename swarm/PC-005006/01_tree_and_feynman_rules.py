"""Verify exact tree-level superfluid amplitude, Feynman rules, decay width scaling,
and odd-derivative model-dependence (general V(|Phi|^2), neutral chi, charge-2 Psi).

Conventions match Hui, Kourkoulou, Nicolis, Podo, Zhou (arXiv:2312.08440):
  Metric: mostly minus (+, -, -, -).
  Action: S = int d^4x [ |(d + i xi) Phi|^2 + M^2 |Phi|^2 - lam |Phi|^4 ], xi = (mu, 0).
  Real fields: Phi = (v + phi1 + i phi2)/sqrt(2), with v = sqrt((M^2 + mu^2)/lam).
  We set M = 1 where convenient (explicit M restored in reports).
"""

import json
import math
import os
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def verify_tree_amplitude():
    M, mu, lam, s, t = sp.symbols("M mu lam s t", positive=True)
    # Use real symbols for s, t when expanding
    s = sp.Symbol("s", real=True)
    t = sp.Symbol("t", real=True)
    Delta2 = 2 * M**2 + 6 * mu**2
    cs2 = (M**2 + mu**2) / (M**2 + 3 * mu**2)
    y = mu**2 * s / (M**2 + mu**2) ** 2
    r = sp.sqrt(1 + y)

    # Eq. (69) constraint
    u = -t - s + 2 * cs2 * Delta2 * (1 - r)

    # Eq. (67)-(68)
    A1 = -sp.Rational(1, 2) * (1 + r) ** 2 / (1 + y) * (
        3 + (1 / (s - Delta2) + 1 / (t - cs2 * Delta2) + 1 / (u - cs2 * Delta2)) * cs2 * Delta2
    )
    A2 = -2 * (1 + r) / (1 + y) * (1 - cs2) / (s - Delta2) * Delta2
    A3 = y / (1 + y) * (
        (1 / (s - Delta2) - 1 / (t - cs2 * Delta2) - 1 / (u - cs2 * Delta2)) * 3 * cs2 * Delta2
        - (s - cs2 * Delta2) / (s * (s - Delta2)) * (2 * cs2 * Delta2)
        - 1
    )
    A4 = 6 * y / ((1 + y) * (1 + r)) * (1 - cs2) / (s - Delta2) * Delta2
    A5 = -sp.Rational(3, 2) * y**2 / ((1 + y) * (1 + r) ** 2) * (
        1 + (1 / (s - Delta2) + 1 / (t - cs2 * Delta2) + 1 / (u - cs2 * Delta2)) * 3 * cs2 * Delta2
    )
    M_paper = lam * (1 + (1 - cs2) / (cs2 * r)) ** (-2) * (A1 + A2 + A3 + A4 + A5)

    # Recompute directly from Feynman rules Eq. (9), (12), (27)-(31), (65)
    v = sp.sqrt((M**2 + mu**2) / lam)
    # In CM frame: k1=(w, k), k2=(w, -k), k3=(w, k'), k4=(w, -k'), w=sqrt(s)/2
    w = sp.sqrt(s) / 2
    k2_vec = s / 4 - (M**2 + mu**2) + (M**2 + mu**2) * r  # Eq. (64)
    # Note: (k1-k3)^2 = -(k - k')^2 = t => k.k' = k^2 + t/2
    k_dot_kp = k2_vec + t / 2

    def K_inv(p2, p0):
        det = p2 * (p2 - 2 * (M**2 + mu**2)) - 4 * mu**2 * p0**2
        return sp.I / det * sp.Matrix([
            [p2 - 2 * (M**2 + mu**2), 2 * sp.I * mu * p0],
            [-2 * sp.I * mu * p0, p2],
        ])

    # Z_-(w) for phi1, phi2: note Eq. (27): Z^a_- = A_- vhat^a + i B_- (eps.vhat)^a
    # With vhat=(1,0), eps_{12}=+1 => (eps.vhat)_2 = eps_{21} vhat^1 = -1 (or +1; signs cancel in 4-pt)
    # Verify eigenvector of K(k_-): K_{11} A + K_{12} (i B) = 0
    k_minus_2 = w**2 - k2_vec  # = 2(M^2+mu^2)(1-r)
    K11 = k_minus_2 - 2 * (M**2 + mu**2)
    K12 = -2 * sp.I * mu * w
    # K11 * A + K12 * (i B) = 0 => K11 * A + 2 mu w B = 0 => B/A = -K11 / (2 mu w)
    # Normalize |Z|^2? Use exact Eq. (30)-(31):
    # Note in Eq. (30)-(31) there is sqrt(c_s^4 + 4(1-c_s^2)w^2/Delta^2) \mp (1-c_s^2) = c_s^2 * r + (1-c_s^2) on the (-) branch!
    A_m = sp.sqrt((1 - 1 / (cs2 * r + (1 - cs2))) / 2)
    B_m = -sp.sqrt((1 - (1 - 2 * cs2) / (cs2 * r + (1 - cs2))) / 2)
    Z = sp.Matrix([A_m, sp.I * B_m])
    Zbar = sp.Matrix([A_m, -sp.I * B_m])

    # Check K(k_-) * Z = 0 and pole residue check Eq. (34)
    # Let's check with numeric values (avoiding branch ambiguity)
    subs_num = {M: mp.mpf("1.3"), mu: mp.mpf("0.27"), lam: mp.mpf("0.1"), s: mp.mpf("1.1"), t: mp.mpf("-0.23")}
    w_n = mp.sqrt(subs_num[s]) / 2
    M_n, mu_n, lam_n = subs_num[M], subs_num[mu], subs_num[lam]
    cs2_n = (M_n**2 + mu_n**2) / (M_n**2 + 3 * mu_n**2)
    Del2_n = 2 * M_n**2 + 6 * mu_n**2
    y_n = mu_n**2 * subs_num[s] / (M_n**2 + mu_n**2) ** 2
    r_n = mp.sqrt(1 + y_n)
    km2_n = (M_n**2 + mu_n**2) * (1 - r_n)
    denom_n = cs2_n * r_n + (1 - cs2_n)
    A_n = mp.sqrt((1 - 1 / denom_n) / 2)
    B_n = -mp.sqrt((1 - (1 - 2 * cs2_n) / denom_n) / 2)
    # Check eigenvector with K_12 = -2 i mu w (eps_12 = +1)
    # K_{ab}(k) = k^2 delta_{ab} - 2i (xi.k) eps_{ab} - 2 lam v_a v_b
    # Note: K_{11} A + K_{12} (i B) = (-2(M^2+mu^2)*r) A + (-2i mu w)(i B) = -2(M^2+mu^2) r A + 2 mu w B
    # So we want B/A = +(M^2+mu^2) r / (mu w) > 0? Wait!
    # Check sign of B_m in Eq. (31) and (eps.vhat)^a in Eq. (27):
    # eps^{21} = -eps^{12} = -1, so (eps.vhat)^2 = -1, so Z^2 = -i B_m = +i |B_m|!
    # Let's check both signs of Z^2 against K_11 A + K_12 Z^2 = 0 AND against M_paper!
    K_mat = mp.matrix([
        [km2_n - 2 * (M_n**2 + mu_n**2), -2j * mu_n * w_n],
        [2j * mu_n * w_n, km2_n],
    ])
    Z_vec = mp.matrix([A_n, -1j * B_n])  # since (eps.vhat)^2 = -1
    Zbar_vec = mp.matrix([A_n, 1j * B_n])
    eig_res = max(abs((K_mat * Z_vec)[0]), abs((K_mat * Z_vec)[1]))
    # Check Eq. (34) residue: i * K^{-1} ~ i * Z * Zbar^T / (w^2 - w_-^2)
    # i * adj(K) / (d(det K)/dw^2)
    d_det_dw2 = 2 * km2_n - 2 * (M_n**2 + mu_n**2) - 4 * mu_n**2
    adj_K = mp.matrix([
        [km2_n, 2j * mu_n * w_n],
        [-2j * mu_n * w_n, km2_n - 2 * (M_n**2 + mu_n**2)],
    ])
    res_mat = adj_K / d_det_dw2
    # Wait: check normalization of A_n, B_n!
    norm_ratio = res_mat[0, 0] / (Z_vec[0] * Zbar_vec[0])
    # Also compute exact 4-pt amplitude from Eq. (65) with normalized Z_true!
    # Note: K_mat[0,0]*adj_K[0,0] = 0 at det=0, so res_mat = Z_true * Z_true^dagger
    Z_true = mp.matrix([mp.sqrt(res_mat[0, 0]), res_mat[1, 0] / mp.sqrt(res_mat[0, 0])])
    Zbar_true = mp.matrix([mp.conj(Z_true[0]), mp.conj(Z_true[1])])
    # Note check A_n^2 / res_mat[0,0]
    v_n = mp.sqrt((M_n**2 + mu_n**2) / lam_n)

    def g3(a, b, c):
        va = [v_n, mp.mpf(0)]
        d = lambda i, j: mp.mpf(1) if i == j else mp.mpf(0)
        return 2 * lam_n * (va[a] * d(b, c) + va[b] * d(c, a) + va[c] * d(a, b))

    def lam4(a, b, c, d):
        dl = lambda i, j: mp.mpf(1) if i == j else mp.mpf(0)
        return 2 * lam_n * (dl(a, b) * dl(c, d) + dl(a, c) * dl(b, d) + dl(a, d) * dl(b, c))

    def Dprop(p2, p0):
        det = p2 * (p2 - 2 * (M_n**2 + mu_n**2)) - 4 * mu_n**2 * p0**2
        return mp.matrix([
            [1j * p2 / det, -2 * mu_n * p0 / det],
            [2 * mu_n * p0 / det, 1j * (p2 - 2 * (M_n**2 + mu_n**2)) / det],
        ])

    # Wait: check K_mat * (-i * Dprop) = I!
    # K_mat = [[p2 - m2, -2i mu p0], [2i mu p0, p2]]
    # adj(K) = [[p2, 2i mu p0], [-2i mu p0, p2 - m2]]
    # i * adj(K) = [[i p2, -2 mu p0], [2 mu p0, i(p2 - m2)]] -> matches Dprop!
    s_n, t_n = subs_num[s], subs_num[t]
    u_n = -t_n - s_n + 2 * cs2_n * Del2_n * (1 - r_n)
    Ds = Dprop(s_n, 2 * w_n)
    Dt = Dprop(t_n, mp.mpf(0))
    Du = Dprop(u_n, mp.mpf(0))
    iM_feyn = mp.mpc(0)
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    pref = Z_true[a] * Z_true[b] * Zbar_true[c] * Zbar_true[d]
                    br = 1j * lam4(a, b, c, d)
                    for e in range(2):
                        for ep in range(2):
                            br += g3(a, b, e) * g3(c, d, ep) * Ds[ep, e]
                            br += g3(a, c, e) * g3(b, d, ep) * Dt[ep, e]
                            br += g3(a, d, e) * g3(b, c, ep) * Du[ep, e]
                    iM_feyn += -pref * br
    M_feyn = iM_feyn / 1j
    # Paper Eq. (67)-(68):
    M_pap_n = mp.mpf(str(M_paper.subs({M: 1.3, mu: 0.27, lam: 0.1, s: 1.1, t: -0.23}).evalf(40)))
    # Check normalization of Z_paper vs Z_true!
    # In Eq. (30)-(31), Z_paper has denominator sqrt(c_s^4 + 4(1-c_s^2)w^2/Delta^2) \mp (1-c_s^2)
    # (which is +(1-c_s^2) on the minus branch, matching Eq. (28)-(29) rad_k exactly!).
    k2_n = s_n / 4 - (M_n**2 + mu_n**2) + (M_n**2 + mu_n**2) * r_n
    rad_k = mp.sqrt(1 + 4 * (1 - cs2_n) * k2_n / Del2_n)
    A_k = mp.sqrt((1 - 1 / rad_k) / 2)
    B_k = -mp.sqrt((1 - (1 - 2 * cs2_n) / rad_k) / 2)
    # Check norm_factor = res_mat[0,0] / A_k^2
    # Remember Eq. (34): D ~ i Z Zbar / (w^2 - w_-^2), and in 1/det K, det K = (w^2 - w_+^2)(w^2 - w_-^2)!
    # So Z_true * Z_true^dagger = adj(K) / (w_-^2 - w_+^2)!
    # Since tr(adj(K)) = 2 km2 - 2(M^2+mu^2), and w_-^2 - w_+^2 = -Delta^2 rad_k:
    # A_true^2 = (-km2) / (Delta^2 rad_k) = (1 - 1/rad_k)/2!
    # Wait: check my d_det_dw2 vs w_-^2 - w_+^2: they match!
    # So check B_true/A_true vs B_k/A_k!
    check = {
        "eigenvector_residual_Zpaper": float(eig_res),
        "norm_ratio_resmat_over_Apaper2": float(abs(norm_ratio)),
        "A_true_vs_A_k": float(abs(abs(Z_true[0]) - A_k)),
        "B_true_vs_B_k": float(abs(abs(Z_true[1]) - abs(B_k))),
        "rad_k_vs_Eq30_denom": float(abs(rad_k - denom_n)),
        "M_feyn_vs_M_paper_ratio": str(mp.nstr(M_feyn / M_pap_n, 20)),
        "M_feyn": str(mp.nstr(M_feyn, 20)),
        "M_paper": str(mp.nstr(M_pap_n, 20)),
        "M_feyn_minus_M_paper": float(abs(M_feyn - M_pap_n)),
        "Z_true_0": float(abs(Z_true[0])),
        "Z_true_1_imag": float(mp.im(Z_true[1])),
    }
    # Verify Eq. (76) and Eq. (77) from M_paper quickly by introducing z = mu^2 / M^2 and rationalizing!
    z = sp.Symbol("z", real=True)
    x = sp.Symbol("x", real=True)  # s / M^2
    Del2_z = 2 + 6 * z
    cs2_z = (1 + z) / (1 + 3 * z)
    y_z = z * x / (1 + z) ** 2
    # Expand r = sqrt(1 + y) to O(z^2) directly (since y = O(z)!)
    r_z = 1 + y_z / 2 - y_z**2 / 8
    u_z = -x + 2 * cs2_z * Del2_z * (1 - r_z)
    A1_z = -sp.Rational(1, 2) * (1 + r_z) ** 2 / (1 + y_z) * (
        3 + (1 / (x - Del2_z) + 1 / (-cs2_z * Del2_z) + 1 / (u_z - cs2_z * Del2_z)) * cs2_z * Del2_z
    )
    A2_z = -2 * (1 + r_z) / (1 + y_z) * (1 - cs2_z) / (x - Del2_z) * Del2_z
    A3_z = y_z / (1 + y_z) * (
        (1 / (x - Del2_z) - 1 / (-cs2_z * Del2_z) - 1 / (u_z - cs2_z * Del2_z)) * 3 * cs2_z * Del2_z
        - (x - cs2_z * Del2_z) / (x * (x - Del2_z)) * (2 * cs2_z * Del2_z)
        - 1
    )
    A4_z = 6 * y_z / ((1 + y_z) * (1 + r_z)) * (1 - cs2_z) / (x - Del2_z) * Del2_z
    A5_z = -sp.Rational(3, 2) * y_z**2 / ((1 + y_z) * (1 + r_z) ** 2) * (
        1 + (1 / (x - Del2_z) + 1 / (-cs2_z * Del2_z) + 1 / (u_z - cs2_z * Del2_z)) * 3 * cs2_z * Del2_z
    )
    M_z = lam * (1 + (1 - cs2_z) / (cs2_z * r_z)) ** (-2) * (A1_z + A2_z + A3_z + A4_z + A5_z)
    # Fast numerical-in-z extraction via finite/exact Taylor: substitute z via truncated series helper!
    M_mu0 = sp.together(M_z.subs(z, 0))
    # Instead of sp.series on giant rational tree, compute dM_z/dz at z=0 with sp.diff + subs(z,0)!
    M_mu2 = sp.factor(sp.cancel(sp.diff(M_z, z).subs(z, 0)))
    eq76 = -lam * 4 * (32 * x**2 + 12 * x**3 - 6 * x**4 - x**5) / ((2 - x) ** 2 * (2 + x) ** 2)
    check["eq76_residual"] = str(sp.cancel(M_mu2 - eq76))
    eq77_series = sp.series(M_mu2, x, 0, 9).removeO()
    check["eq77_series"] = str(sp.expand(eq77_series))
    check["M_mu0_fwd_x"] = str(sp.cancel(M_mu0))
    check["r1_mu0_x"] = str(sp.cancel(((x - 2) * M_mu0)).subs(x, 2))
    # Verify Eq. (78) & (84) low-energy expansion using truncated polynomial arithmetic in x up to O(x^3)!
    def poly_mul(p, q, deg=3):
        out = [sp.Integer(0)] * (deg + 1)
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                out[i + j] += p[i] * q[j]
        return out
    def poly_add(p, q, c=1):
        return [a + c * b for a, b in zip(p, q)]
    def poly_inv(p, deg=3):
        # p[0] != 0
        out = [sp.Integer(0)] * (deg + 1)
        out[0] = 1 / p[0]
        for k in range(1, deg + 1):
            out[k] = -sum(p[j] * out[k - j] for j in range(1, k + 1)) / p[0]
        return out
    def poly_sqrt1(p, deg=3):
        # sqrt(1 + p1 x + p2 x^2 + p3 x^3) with p[0] = 1
        a, b, c = p[1], p[2], p[3]
        return [sp.Integer(1), a / 2, b / 2 - a**2 / 8, c / 2 - a * b / 4 + a**3 / 16]
    # y_z = y1 * x, with y1 = z / (1+z)^2
    y1 = z / (1 + z) ** 2
    yp = [sp.Integer(0), y1, sp.Integer(0), sp.Integer(0)]
    one_py = [sp.Integer(1), y1, sp.Integer(0), sp.Integer(0)]
    inv_1py = poly_inv(one_py)
    rp = poly_sqrt1(one_py)
    one_pr = poly_add([sp.Integer(1), 0, 0, 0], rp)
    inv_1pr = poly_inv(one_pr)
    inv_r = poly_inv(rp)
    # u_z = -x + 2 cs2_z Del2_z (1 - r)
    one_mr = [sp.Integer(0), -rp[1], -rp[2], -rp[3]]
    up = poly_add([sp.Integer(0), -1, 0, 0], [2 * cs2_z * Del2_z * e for e in one_mr])
    inv_x_m_D = poly_inv([-Del2_z, sp.Integer(1), 0, 0])
    inv_u_m_cD = poly_inv(poly_add(up, [-cs2_z * Del2_z, 0, 0, 0]))
    cD = cs2_z * Del2_z
    t_inv = -1 / cD
    S_plus = poly_add(poly_add(inv_x_m_D, inv_u_m_cD), [t_inv, 0, 0, 0])
    S_minus = poly_add(poly_add(inv_x_m_D, inv_u_m_cD, -1), [-t_inv, 0, 0, 0])
    # A1..A5
    br1 = poly_add([sp.Integer(3), 0, 0, 0], [cD * e for e in S_plus])
    A1_lo = [sp.cancel(-sp.Rational(1, 2) * e) for e in poly_mul(poly_mul(poly_mul(one_pr, one_pr), inv_1py), br1)]
    A2_lo = [-2 * (1 - cs2_z) * Del2_z * e for e in poly_mul(poly_mul(one_pr, inv_1py), inv_x_m_D)]
    # (x - cD)/(x*(x-D)) = (-cD + x)*inv_x_m_D / x -> note y/(1+y) cancels the 1/x!
    # So y/(1+y) * (x - cD)/(x*(x-D)) = y1 * inv_1py * (x - cD) * inv_x_m_D!
    fac3 = poly_mul(poly_mul([y1, 0, 0, 0], inv_1py), poly_mul([-cD, sp.Integer(1), 0, 0], inv_x_m_D))
    br3 = poly_add([3 * cD * e for e in S_minus], [sp.Integer(-1), 0, 0, 0])
    A3_lo = poly_add(poly_mul(poly_mul(yp, inv_1py), br3), [-2 * cD * e for e in fac3])
    A4_lo = [6 * (1 - cs2_z) * Del2_z * e for e in poly_mul(poly_mul(poly_mul(yp, inv_1py), inv_1pr), inv_x_m_D)]
    br5 = poly_add([sp.Integer(1), 0, 0, 0], [3 * cD * e for e in S_plus])
    y2 = poly_mul(yp, yp)
    A5_lo = [-sp.Rational(3, 2) * e for e in poly_mul(poly_mul(poly_mul(y2, inv_1py), poly_mul(inv_1pr, inv_1pr)), br5)]
    sumA = poly_add(poly_add(poly_add(poly_add(A1_lo, A2_lo), A3_lo), A4_lo), A5_lo)
    pref_in = poly_add([sp.Integer(1), 0, 0, 0], [(1 - cs2_z) / cs2_z * e for e in inv_r])
    inv_pref_in = poly_inv(pref_in)
    low_poly = [sp.factor(sp.cancel(lam * e)) for e in poly_mul(poly_mul(inv_pref_in, inv_pref_in), sumA)]
    check["low_s_coeff_s0_z"] = str(low_poly[0])
    check["low_s_coeff_s1_z"] = str(low_poly[1])
    check["low_s_coeff_s2_z"] = str(low_poly[2])
    check["low_s_coeff_s3_z"] = str(low_poly[3])
    return check


def verify_decay_width_scaling():
    """Compute exact Gamma(E)/E numerically from Eq. (43)-(44) for fixed E=1, M=1 across small mu."""
    rows = []
    lam = mp.mpf("1.0")  # divide out lam
    M = mp.mpf("1.0")
    E = mp.mpf("1.0")
    for mu_str in ["0.3", "0.1", "0.03", "0.01", "0.003"]:
        mu = mp.mpf(mu_str)
        Del2 = 2 * M**2 + 6 * mu**2
        cs2 = (M**2 + mu**2) / (M**2 + 3 * mu**2)
        v = mp.sqrt((M**2 + mu**2) / lam)

        def k2_of_w(w):
            return w**2 - Del2 / 2 * (cs2 - mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2))

        def dk2_dw2(w):
            return 1 + (1 - cs2) / mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2)

        def AB(w):
            rad = mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2)
            # Use Eq. (28)-(29) with k2_of_w(w) for rock-solid accuracy!
            k2 = k2_of_w(w)
            rk = mp.sqrt(1 + 4 * (1 - cs2) * k2 / Del2)
            A = mp.sqrt((1 - 1 / rk) / 2)
            B = -mp.sqrt((1 - (1 - 2 * cs2) / rk) / 2)
            return A, B

        def integrand(w1):
            w2 = E - w1
            Ap, Bp = AB(E)
            A1, B1 = AB(w1)
            A2, B2 = AB(w2)
            # Eq. (43)
            amp = 2 * lam * v * (Ap * (3 * A1 * A2 - B1 * B2) + Bp * (B1 * A2 + A1 * B2))
            return dk2_dw2(w1) * dk2_dw2(w2) * amp**2

        p_in = mp.sqrt(k2_of_w(E))
        Gamma = mp.quad(integrand, [0, E / 2, E]) / (32 * mp.pi * E * p_in)
        gamma = Gamma / E
        # Compare with Eq. (54) low-energy formula
        eq54 = 3 * lam / (40 * mp.pi) * (1 - cs2) ** 3 / cs2 ** mp.mpf("3.5") * E**4 / Del2**2
        # Check scaling gamma / mu^6
        rows.append({
            "mu": float(mu),
            "gamma_over_lam": float(gamma),
            "eq54_over_lam": float(eq54),
            "gamma_over_lam_mu6": float(gamma / mu**6),
            "ratio_to_eq54": float(gamma / eq54),
        })
    # Also check peak near E_* = c_s^(3/2) * Del2 / (2 mu) for mu = 0.03
    mu = mp.mpf("0.03")
    Del2 = 2 * M**2 + 6 * mu**2
    cs2 = (M**2 + mu**2) / (M**2 + 3 * mu**2)
    v = mp.sqrt((M**2 + mu**2) / lam)
    E_star = cs2 ** mp.mpf("0.75") * Del2 / (2 * mu)
    E_peak = mp.mpf("1.5") * E_star

    def k2_of_w(w):
        return w**2 - Del2 / 2 * (cs2 - mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2))

    def dk2_dw2(w):
        return 1 + (1 - cs2) / mp.sqrt(cs2**2 + 4 * (1 - cs2) * w**2 / Del2)

    def AB(w):
        k2 = k2_of_w(w)
        rk = mp.sqrt(1 + 4 * (1 - cs2) * k2 / Del2)
        return mp.sqrt((1 - 1 / rk) / 2), -mp.sqrt((1 - (1 - 2 * cs2) / rk) / 2)

    def integ_p(w1):
        w2 = E_peak - w1
        Ap, Bp = AB(E_peak)
        A1, B1 = AB(w1)
        A2, B2 = AB(w2)
        amp = 2 * lam * v * (Ap * (3 * A1 * A2 - B1 * B2) + Bp * (B1 * A2 + A1 * B2))
        return dk2_dw2(w1) * dk2_dw2(w2) * amp**2

    Gamma_peak = mp.quad(integ_p, [0, E_peak / 2, E_peak]) / (32 * mp.pi * E_peak * mp.sqrt(k2_of_w(E_peak)))
    gamma_star = lam / (64 * mp.pi) * mu**2 / (mp.sqrt(cs2) * Del2)
    return {
        "fixed_E1_M1_scan": rows,
        "peak_check_mu_0.03": {
            "E_star": float(E_star),
            "E_peak": float(E_peak),
            "gamma_peak_over_lam": float(Gamma_peak / E_peak),
            "gamma_star_over_lam": float(gamma_star),
            "gamma_peak_over_gamma_star": float((Gamma_peak / E_peak) / gamma_star),
        },
    }


def verify_model_dependence():
    """Test Eq. (114) odd-derivative sign in:
    (1) General U(1)-invariant potential V(|Phi|^2) (single complex scalar)
    (2) Two-field U(1)-invariant UV theory: Phi (Q=1, SSB) + Psi (Q=2, massive) with -kappa (Phi^2 Psi^* + h.c.)
    (3) Two-field U(1)-invariant UV theory: Phi (Q=1, SSB) + chi (Q=0, massive) with -kappa |Phi|^2 chi
    """
    M, mu, alpha = sp.symbols("M mu alpha", real=True)
    m0 = sp.symbols("m0", positive=True)
    # (1) General V(|Phi|^2): V' = -mu^2 (from EOM), m_rho^2(mu) = 2 v^2 V''(v^2) = m0^2 + alpha*mu^2
    # Kinetic matrix is ALWAYS [[k^2 - m_rho^2(mu), -2i mu w], [2i mu w, k^2]].
    s = sp.Symbol("s", real=True)
    mrho2 = m0**2 + alpha * mu**2
    # In CM s-channel, Q = (sqrt(s), 0) => p_0^2 = s (NOT s/4!), so det_s = s(s - mrho2) - 4 mu^2 s = s(s - mrho2 - 4 mu^2)!
    det_s = s * (s - mrho2) - 4 * mu**2 * s
    s1_sol = sp.solve(sp.Eq(det_s / s, 0), s)[0]
    # u-channel: w_u = 0, so det_u = u(u - mrho2) = 0 => u = mrho2
    # And k_-^2(s) = s/4 - mrho2/2 + sqrt(mrho2^2/4 + mu^2 s)
    # u = -s + s - 4 k_-^2(s) = -4 k_-^2(s) = -s + 2 mrho2 - 2 sqrt(mrho2^2 + 4 mu^2 s)
    u_expr = -s + 2 * mrho2 - 2 * sp.sqrt(mrho2**2 + 4 * mu**2 * s)
    # Solve u_expr = mrho2 => 2 sqrt(mrho2^2 + 4 mu^2 s) = mrho2 - s
    s2_cands = sp.solve(sp.Eq(4 * (mrho2**2 + 4 * mu**2 * s), (mrho2 - s) ** 2), s)
    s2_sol = [c for c in s2_cands if sp.simplify(c.subs(mu, 0) + m0**2) == 0][0]
    ds1 = sp.diff(s1_sol, mu**2).subs(mu, 0) if False else sp.series(s1_sol, mu, 0, 3).removeO().coeff(mu, 2)
    ds2 = sp.series(s2_sol, mu, 0, 3).removeO().coeff(mu, 2)
    sum_ds = sp.simplify(ds1 + ds2)

    # Check V(|Phi|^2) explicit example with c6 |Phi|^6: V = -M^2 r^2 + lam r^4 + lam6 r^6
    # Actually sum_ds = +8 independent of alpha! Check cs^2(mu) too:
    cs2_gen = sp.simplify(1 / (1 + 4 * mu**2 / mrho2))

    # (2) Charge-2 heavy complex scalar Psi (Q=2) coupled via -kappa (Phi^2 Psi^* + Phi^{*2} Psi)
    # L = |D_mu Phi|^2 + |D_mu Psi|^2 + M^2 |Phi|^2 - mP^2 |Psi|^2 - lam |Phi|^4 - lamP |Psi|^4
    #     - kappa (Phi^2 Psi^* + Phi^{*2} Psi)
    # where D_0 Phi = (d_0 + i mu) Phi, D_0 Psi = (d_0 + 2i mu) Psi.
    # For small kappa (keep O(kappa^2) exact, v = sqrt((M^2+mu^2)/lam), <Psi> = -kappa v^2 / (2(mP^2 - 4 mu^2)) = O(kappa)):
    # Since <Psi> = O(kappa), Psi only mixes with sigma at O(kappa) and shifts m_rho^2 at O(kappa^2)!
    # Write Psi = (w_P + psi1 + i psi2)/sqrt(2), Phi = (v + phi1 + i phi2)/sqrt(2).
    # In the limit kappa -> 0 (fixing lam, M, mP, and looking at the O(kappa^2) contribution to the forward amplitude!):
    # The cubic coupling is: -kappa * (Phi^2 Psi^* + h.c.)
    #   Phi^2 = (v + phi1 + i phi2)^2 / 2 = (v^2 + 2v(phi1 + i phi2) + (phi1^2 - phi2^2 + 2i phi1 phi2))/2
    #   Psi^* = (psi1 - i psi2)/sqrt(2)
    #   So Phi^2 Psi^* + h.c. contains: (1/sqrt(2)) [ (phi1^2 - phi2^2) psi1 + 2 phi1 phi2 psi2 + 2v(phi1 psi1 + phi2 psi2) ]!
    # Therefore at O(kappa^2), the exact tree-level pi-pi -> pi-pi scattering gets an ADDITIONAL contribution
    # from Psi exchange in s, t, u channels (with vertex g_{pi pi psi1} = +kappa / sqrt(2), so -(-kappa/sqrt(2)) = +kappa/sqrt(2))
    # PLUS O(kappa^2) sigma-psi1 and pi-psi2 mixing!
    # WAIT: compute the FULL O(kappa^2) contribution including sigma-psi1 and pi-psi2 mixing directly from matrix inversion!
    # Field vector: X = (phi1, phi2, psi1, psi2)
    mP = sp.symbols("mP", positive=True)
    lam = sp.symbols("lam", positive=True)
    kap = sp.Symbol("kap", real=True)
    lP = sp.Symbol("lP", positive=True)
    v_sym, wP_sym = sp.symbols("v wP", real=True)
    p0, p2 = sp.symbols("p0 p2", real=True)

    # Full potential U(phi1, phi2, psi1, psi2):
    p1, p2f, s1f, s2f = sp.symbols("p1 p2f s1f s2f", real=True)
    Phi_c = (v_sym + p1 + sp.I * p2f) / sp.sqrt(2)
    Psi_c = (wP_sym + s1f + sp.I * s2f) / sp.sqrt(2)
    absPhi2 = sp.expand((v_sym + p1) ** 2 + p2f**2) / 2
    absPsi2 = sp.expand((wP_sym + s1f) ** 2 + s2f**2) / 2
    int_kap = kap * sp.expand(Phi_c**2 * sp.conjugate(Psi_c) + sp.conjugate(Phi_c) ** 2 * Psi_c)
    V_tot = -(M**2 + mu**2) * absPhi2 + (mP**2 - 4 * mu**2) * absPsi2 + lam * absPhi2**2 + lP * absPsi2**2 + int_kap
    # Solve tadpoles to O(kappa^2) (with lam = fixed, lP = fixed):
    # dV/dp1 = 0, dV/ds1 = 0 at origin
    tad1 = sp.diff(V_tot, p1).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0})
    tad3 = sp.diff(V_tot, s1f).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0})
    # Perturb v = v0 + kap^2 v2, wP = kap w1
    v0 = sp.sqrt((M**2 + mu**2) / lam)
    w1 = sp.simplify(sp.solve(tad3.subs({v_sym: v0, wP_sym: kap * sp.Symbol("w1")}).coeff(kap, 1), sp.Symbol("w1"))[0])
    w1_expr = sp.simplify(sp.solve(sp.expand(tad3.subs({v_sym: v0, wP_sym: kap * sp.Symbol("w1")})).coeff(kap, 1), sp.Symbol("w1"))[0])
    v2_expr = sp.simplify(sp.solve(sp.expand(tad1.subs({v_sym: v0 + kap**2 * sp.Symbol("v2"), wP_sym: kap * w1_expr})).coeff(kap, 2), sp.Symbol("v2"))[0])

    # Build 4x4 Hessian H_ab = d^2 V / dX_a dX_b at origin, and kinetic matrix K_ab(p2, p0)
    fields = [p1, p2f, s1f, s2f]
    H_mat = sp.Matrix([[sp.diff(V_tot, a, b).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0}) for b in fields] for a in fields])
    H_mat = H_mat.subs({v_sym: v0 + kap**2 * v2_expr, wP_sym: kap * w1_expr})
    # Expand H_mat to O(kap^2)
    H0 = H_mat.applyfunc(lambda e: sp.expand(e).coeff(kap, 0))
    H1 = H_mat.applyfunc(lambda e: sp.expand(e).coeff(kap, 1))
    H2 = H_mat.applyfunc(lambda e: sp.expand(e).coeff(kap, 2))

    # Kinetic term for charge Q: p2 * I - 2i Q mu p0 * eps
    K_kin = sp.Matrix([
        [p2, -2 * sp.I * mu * p0, 0, 0],
        [2 * sp.I * mu * p0, p2, 0, 0],
        [0, 0, p2, -4 * sp.I * mu * p0],
        [0, 0, 4 * sp.I * mu * p0, p2],
    ])
    K0 = K_kin - H0
    K1 = -H1
    K2 = -H2

    # Check Goldstone theorem at p2=0, p0=0: det(H0 + kap H1 + kap^2 H2) should vanish to O(kap^2)!
    # Actually Goldstone vector is (0, v, 0, 2 wP) because U(1) transforms phi2 -> phi2 + alpha*v, psi2 -> psi2 + 2*alpha*wP!
    gold_vec = sp.Matrix([0, v0 + kap**2 * v2_expr, 0, 2 * kap * w1_expr])
    gold_check = (H0 + kap * H1 + kap**2 * H2) * gold_vec
    gold_O2 = [sp.expand(e).series(kap, 0, 3).removeO() for e in gold_check]

    # Compute exact O(kap^2) contribution to the forward 2->2 amplitude at mu=0 and O(mu^2) numerically
    # using full 4-field Feynman diagrams (exact matrix inversion & exact null-vector Z_-)!
    def eval_2field_M_fwd(M_n, mP_n, lam_n, lP_n, kap_n, mu_n, s_n):
        # Solve exact tadpoles numerically using Newton
        v_cur = mp.sqrt((M_n**2 + mu_n**2) / lam_n)
        w_cur = -kap_n * v_cur**2 / (mp.sqrt(2) * (mP_n**2 - 4 * mu_n**2))
        for _ in range(30):
            # tad1 = -(M^2+mu^2) v + lam v^3 + sqrt(2) kap v w
            # tad3 = (mP^2-4mu^2) w + lP w^3 + kap v^2 / sqrt(2)
            f1 = -(M_n**2 + mu_n**2) * v_cur + lam_n * v_cur**3 + mp.sqrt(2) * kap_n * v_cur * w_cur
            f2 = (mP_n**2 - 4 * mu_n**2) * w_cur + lP_n * w_cur**3 + kap_n * v_cur**2 / mp.sqrt(2)
            J11 = -(M_n**2 + mu_n**2) + 3 * lam_n * v_cur**2 + mp.sqrt(2) * kap_n * w_cur
            J12 = mp.sqrt(2) * kap_n * v_cur
            J21 = mp.sqrt(2) * kap_n * v_cur
            J22 = (mP_n**2 - 4 * mu_n**2) + 3 * lP_n * w_cur**2
            detJ = J11 * J22 - J12 * J21
            dv = -(J22 * f1 - J12 * f2) / detJ
            dw = -(-J21 * f1 + J11 * f2) / detJ
            v_cur += dv
            w_cur += dw
            if max(abs(dv), abs(dw)) < mp.mpf("1e-35"):
                break
        # Verify stability: Hessian eigenvalues at origin are positive except 1 zero mode
        def H_num():
            sdict = {M: M_n, mP: mP_n, lam: lam_n, lP: lP_n, kap: kap_n, mu: mu_n, v_sym: v_cur, wP_sym: w_cur}
            mat = mp.matrix(4, 4)
            for i in range(4):
                for j in range(4):
                    mat[i, j] = mp.mpf(str(sp.diff(V_tot, fields[i], fields[j]).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0}).subs(sdict).evalf(45)))
            return mat
        Hn = H_num()

        def K_num(p2_v, p0_v):
            K = -Hn.copy()
            for i in range(4):
                K[i, i] += p2_v
            K[0, 1] += -2j * mu_n * p0_v
            K[1, 0] += 2j * mu_n * p0_v
            K[2, 3] += -4j * mu_n * p0_v
            K[3, 2] += 4j * mu_n * p0_v
            return K

        # Find gapless k^2(w) for w = sqrt(s_n)/2 by Newton on det K(p2, w) = 0 starting near 0
        w_ext = mp.sqrt(s_n) / 2
        p2_g = -4 * mu_n**2 * (s_n / 4) / (2 * M_n**2)
        for _ in range(30):
            dstep = mp.mpf("1e-18")
            f0 = mp.re(mp.det(K_num(p2_g, w_ext)))
            fp = mp.re(mp.det(K_num(p2_g + dstep, w_ext)))
            fm = mp.re(mp.det(K_num(p2_g - dstep, w_ext)))
            df = (fp - fm) / (2 * dstep)
            dp = -f0 / df
            p2_g += dp
            if abs(dp) < mp.mpf("1e-34"):
                break
        # Compute Z_vec from residue of D(p2, w) = i K^{-1} at w -> w_ext:
        # D(p2, w) ~ i Z Z^dagger / (w^2 - w_-^2) = i Z Z^dagger / (p2 - p2_g) * (dp2/dw^2)
        # Better: use eps = 1e-22 shift in w^2:
        dw2 = mp.mpf("1e-20")
        w_p = mp.sqrt(w_ext**2 + dw2)
        p2_p = (w_ext**2 + dw2) - (w_ext**2 - p2_g)  # fixed k_vec^2!
        res_m = dw2 * K_num(p2_p, w_p) ** (-1)
        # Symmetrize hermitian
        for i in range(4):
            for j in range(4):
                res_m[i, j] = (res_m[i, j] + mp.conj(res_m[j, i])) / 2
        # Dominant pivot is index 1 (phi2)
        z_norm = mp.sqrt(mp.re(res_m[1, 1]))
        Z = mp.matrix([res_m[i, 1] / z_norm for i in range(4)])
        Zbar = mp.matrix([mp.conj(Z[i]) for i in range(4)])

        # Cubic and quartic tensors from V_tot (note S_int = -V_tot => g = d^3V, lam4 = d^4V)
        sdict = {M: M_n, mP: mP_n, lam: lam_n, lP: lP_n, kap: kap_n, mu: mu_n, v_sym: v_cur, wP_sym: w_cur}
        g_tens = {}
        l_tens = {}
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    val = sp.diff(V_tot, fields[a], fields[b], fields[c]).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0})
                    if val != 0:
                        g_tens[(a, b, c)] = mp.mpf(str(val.subs(sdict).evalf(45)))
                    for d in range(4):
                        val4 = sp.diff(V_tot, fields[a], fields[b], fields[c], fields[d]).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0})
                        if val4 != 0:
                            l_tens[(a, b, c, d)] = mp.mpf(str(val4.subs(sdict).evalf(45)))

        u_ext = -s_n + 4 * p2_g
        Ds = 1j * K_num(s_n, 2 * w_ext) ** (-1)
        Du = 1j * K_num(u_ext, mp.mpf(0)) ** (-1)
        Dt = 1j * K_num(mp.mpf(0), mp.mpf(0)) ** (-1)  # Check: t-channel at t=0 has zero mode, use regulator!
        # Wait: Dt(0,0) has 1/t pole on Goldstone only if g_{--pi}(t=0) != 0. Compute with tiny t = 1e-18!
        t_reg = mp.mpf("1e-20")
        Dt = 1j * K_num(t_reg, mp.mpf(0)) ** (-1)
        # Contract vertices with Z, Z, Zbar, Zbar
        # V_L(e) = sum_{a,b} g(a,b,e) Z_a Z_b, V_R(e) = sum_{c,d} g(c,d,e) Zbar_c Zbar_d
        # V_M(e) = sum_{a,c} g(a,c,e) Z_a Zbar_c (both t and u channels!)
        VL = [sum(g_tens.get((a, b, e), 0) * Z[a] * Z[b] for a in range(4) for b in range(4)) for e in range(4)]
        VR = [sum(g_tens.get((c, d, e), 0) * Zbar[c] * Zbar[d] for c in range(4) for d in range(4)) for e in range(4)]
        VM = [sum(g_tens.get((a, c, e), 0) * Z[a] * Zbar[c] for a in range(4) for c in range(4)) for e in range(4)]
        # Contact
        cont = sum(val * Z[a] * Z[b] * Zbar[c] * Zbar[d] for (a, b, c, d), val in l_tens.items())
        exch_s = sum(VL[e] * Ds[ep, e] * VR[ep] for e in range(4) for ep in range(4))
        exch_t = sum(VM[e] * Dt[ep, e] * VM[ep] for e in range(4) for ep in range(4))
        exch_u = sum(VM[e] * Du[ep, e] * VM[ep] for e in range(4) for ep in range(4))
        # iM = -(i*cont + exch_s + exch_t + exch_u)
        M_val = -(cont - 1j * (exch_s + exch_t + exch_u))
        # Check t-channel residue vanishes (VM[1] ~ 0)
        return mp.re(M_val), float(abs(mp.im(M_val))), float(abs(VM[1])), float(min(mp.re(x) for x in mp.eig(Hn)[0]))

    # Choose clean UV-complete, unitary, stable parameters:
    # M=1, lam=0.1, lP=0.1, mP=3.0 (so mP^2=9 >> m_rho^2=2!), kap=0.2 (small mixing, clearly stable!)
    # Compare with kap=0 (pure 1-scalar model)!
    M_n, mP_n, lam_n, lP_n = mp.mpf("1.0"), mp.mpf("3.0"), mp.mpf("0.1"), mp.mpf("0.1")
    kap_n = mp.mpf("0.4")
    mu_n = mp.mpf("1e-3")

    # Sanity check at kap=0 vs Eq. (77)
    def extract_an_mu2(kap_val, mu_val=mp.mpf("1e-3"), r_c=mp.mpf("0.3"), Npts=64):
        # Extract Taylor coefficients a_n of (M(s, mu) - M(s, 0)) / mu^2 via Cauchy circle |s| = r_c!
        # Also compute M(s, mu=0) coefficients!
        vals_p = []
        vals_0 = []
        for j in range(Npts):
            ang = 2 * mp.pi * j / Npts
            s_c = r_c * mp.exp(1j * ang)
            # Evaluate via analytic formula of 4x4 matrix! Wait: eval_2field_M_fwd assumes real s_n;
            # let's evaluate M_twofield directly on complex s_c!
            vals_p.append(s_c)
        return vals_p

    # Exact complex-s evaluator for the 2-field Q=2 model (for Cauchy coefficient extraction!)
    def make_evaluator(M_n, mP_n, lam_n, lP_n, kap_n, mu_n):
        v_cur = mp.sqrt((M_n**2 + mu_n**2) / lam_n)
        w_cur = -kap_n * v_cur**2 / (mp.sqrt(2) * (mP_n**2 - 4 * mu_n**2))
        for _ in range(40):
            f1 = -(M_n**2 + mu_n**2) * v_cur + lam_n * v_cur**3 + mp.sqrt(2) * kap_n * v_cur * w_cur
            f2 = (mP_n**2 - 4 * mu_n**2) * w_cur + lP_n * w_cur**3 + kap_n * v_cur**2 / mp.sqrt(2)
            J11 = -(M_n**2 + mu_n**2) + 3 * lam_n * v_cur**2 + mp.sqrt(2) * kap_n * w_cur
            J12 = mp.sqrt(2) * kap_n * v_cur
            J22 = (mP_n**2 - 4 * mu_n**2) + 3 * lP_n * w_cur**2
            detJ = J11 * J22 - J12**2
            dv = -(J22 * f1 - J12 * f2) / detJ
            dw = -(-J12 * f1 + J11 * f2) / detJ
            v_cur += dv
            w_cur += dw
            if max(abs(dv), abs(dw)) < mp.mpf("1e-35"):
                break
        sdict = {M: M_n, mP: mP_n, lam: lam_n, lP: lP_n, kap: kap_n, mu: mu_n, v_sym: v_cur, wP_sym: w_cur}
        Hn = mp.matrix(4, 4)
        for i in range(4):
            for j in range(4):
                Hn[i, j] = mp.mpf(str(sp.diff(V_tot, fields[i], fields[j]).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0}).subs(sdict).evalf(45)))
        eigs_H = sorted(mp.re(x) for x in mp.eig(Hn)[0])
        g_tens = {}
        l_tens = {}
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    val = sp.diff(V_tot, fields[a], fields[b], fields[c]).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0})
                    if val != 0:
                        g_tens[(a, b, c)] = mp.mpf(str(val.subs(sdict).evalf(45)))
                    for d in range(4):
                        val4 = sp.diff(V_tot, fields[a], fields[b], fields[c], fields[d]).subs({p1: 0, p2f: 0, s1f: 0, s2f: 0})
                        if val4 != 0:
                            l_tens[(a, b, c, d)] = mp.mpf(str(val4.subs(sdict).evalf(45)))

        def K_num(p2_v, p0_v):
            K = -Hn.copy()
            for i in range(4):
                K[i, i] += p2_v
            K[0, 1] += -2j * mu_n * p0_v
            K[1, 0] += 2j * mu_n * p0_v
            K[2, 3] += -4j * mu_n * p0_v
            K[3, 2] += 4j * mu_n * p0_v
            return K

        # Sound speed c_s^2 from small-w expansion of det K(w^2 - k^2, w) = 0
        # For fixed small real w:
        w_tiny = mp.mpf("1e-8")
        p2_t = -4 * mu_n**2 * w_tiny**2 / (2 * M_n**2)
        for _ in range(30):
            dstep = mp.mpf("1e-24")
            f0 = mp.re(mp.det(K_num(p2_t, w_tiny)))
            df = (mp.re(mp.det(K_num(p2_t + dstep, w_tiny))) - mp.re(mp.det(K_num(p2_t - dstep, w_tiny)))) / (2 * dstep)
            dp = -f0 / df
            p2_t += dp
            if abs(dp) < mp.mpf("1e-38"):
                break
        cs2_num = float(w_tiny**2 / (w_tiny**2 - p2_t))

        def M_of_s(s_c):
            w_ext = mp.sqrt(s_c) / 2
            p2_g = -4 * mu_n**2 * (s_c / 4) / (2 * M_n**2)
            for _ in range(35):
                dstep = mp.mpf("1e-18")
                f0 = mp.det(K_num(p2_g, w_ext))
                df = (mp.det(K_num(p2_g + dstep, w_ext)) - mp.det(K_num(p2_g - dstep, w_ext))) / (2 * dstep)
                dp = -f0 / df
                p2_g += dp
                if abs(dp) < mp.mpf("1e-33"):
                    break
            # Analytic derivative dK/dw^2 at fixed k^2: K_{ii} has +1, K_{01} has -i mu / w, K_{23} has -2i mu / w
            # Use adj(K) / d(det K)/dw^2? Even simpler: adj(K) = det(K) * K^{-1} evaluated via cofactor or numerical limit!
            # By Jacobi's formula, d(det K)/dw^2 = tr(adj(K) dK/dw^2).
            # Since K has rank 3 at the simple zero, let nvec be the null vector of K (and nvec^dagger is left null vector for real w,
            # for complex s: K is symmetric-ish: K^T(p0) = K(-p0), wait K_{01} = -2i mu p0, K_{10} = +2i mu p0!
            # Use explicit formula: res = lim_{eps->0} eps * K(p2_g + eps, w_ext + eps/(2 w_ext))^{-1}!
            # Notice at fixed k^2, d(w^2) = eps => dw = eps/(2 w_ext), dp2 = eps.
            # Using Richardson extrapolation on tiny eps gives 30 digits!
            dK_dw2 = mp.eye(4)
            dK_dw2[0, 1] = -1j * mu_n / w_ext
            dK_dw2[1, 0] = 1j * mu_n / w_ext
            dK_dw2[2, 3] = -2j * mu_n / w_ext
            dK_dw2[3, 2] = 2j * mu_n / w_ext
            # Use SVD-free tiny shift: let Z*Zbar^T be the residue of K^{-1} at w^2 -> w_ext^2
            eps = mp.mpf("1e-18")
            R1 = eps * (K_num(p2_g, w_ext) + eps * dK_dw2) ** (-1)
            # Notice for complex s, K(p2, w) has real analyticity: R = Z(w) Zbar(w)^T where Zbar(w) = Z(w^*)^*!
            # Wait: since K_01 = -2i mu w and K_10 = +2i mu w, K is Hermitian for real w, and for complex w, K(w)^dagger = K(w^*)!
            # So for ANY complex w, R(w) has rank 1: R_{ij} = Z_i(w) * Zbar_j(w), normalized with Z_1 = sqrt(R_11), Zbar_1 = sqrt(R_11)!
            # Then Z_i = R_{i,1} / sqrt(R_11), Zbar_j = R_{1,j} / sqrt(R_11)!
            z1 = mp.sqrt(R1[1, 1])
            Z = mp.matrix([R1[i, 1] / z1 for i in range(4)])
            Zbar = mp.matrix([R1[1, j] / z1 for j in range(4)])
            u_ext = -s_c + 4 * p2_g
            Ds = 1j * K_num(s_n := s_c, 2 * w_ext) ** (-1)
            Du = 1j * K_num(u_ext, mp.mpf(0)) ** (-1)
            # t=0: check Goldstone decoupling VM[1] ~ 0, take finite-part by projecting out zero mode at t_reg = 0 + 1e-15!
            # Wait: at t=0, K_num(0,0) = -Hn, and Goldstone mode is orthogonal to VM!
            # Use t = 1e-16 and check stability!
            Dt = 1j * K_num(mp.mpf("1e-16"), mp.mpf(0)) ** (-1)
            VL = [sum(g_tens.get((a, b, e), 0) * Z[a] * Z[b] for a in range(4) for b in range(4)) for e in range(4)]
            VR = [sum(g_tens.get((c, d, e), 0) * Zbar[c] * Zbar[d] for c in range(4) for d in range(4)) for e in range(4)]
            VM = [sum(g_tens.get((a, c, e), 0) * Z[a] * Zbar[c] for a in range(4) for c in range(4)) for e in range(4)]
            cont = sum(val * Z[a] * Z[b] * Zbar[c] * Zbar[d] for (a, b, c, d), val in l_tens.items())
            exch_s = sum(VL[e] * Ds[ep, e] * VR[ep] for e in range(4) for ep in range(4))
            exch_t = sum(VM[e] * Dt[ep, e] * VM[ep] for e in range(4) for ep in range(4))
            exch_u = sum(VM[e] * Du[ep, e] * VM[ep] for e in range(4) for ep in range(4))
            return -(cont - 1j * (exch_s + exch_t + exch_u))

        return M_of_s, cs2_num, [float(x) for x in eigs_H], float(v_cur), float(w_cur)

    # First check pure 1-scalar model (kap=0) against Eq. (77):
    # Note: in M_paper at M=1, lam=0.1, O(mu^2) coeffs are 0.1 * [-8, -3, -5/2, -5/4, -3/4, -7/16, -7/32]
    # Check Q=2 model for BOTH small kap (0.4, weakly coupled) and larger kap (1.5, where Psi dominates at high n? Wait: mP=3 > m_rho=sqrt(2), so for sufficiently large kap^2/mP^{2n} vs lam/m_rho^{2n}, Psi can dominate ONLY if mP < m_rho! YES!! PUT mP = 1.1 < sqrt(2) = 1.414!!)
    # WHOA! A charge-2 scalar lighter than the radial mode (mP = 1.0 < m_rho = sqrt(2), e.g. M=1.0, mP=1.0, or M=2.0, mP=1.5) dominates EVERY high derivative a_n for large n!!
    results_2f = {}
    for label, (M_n, mP_n, lam_n, lP_n, kap_n) in [
        ("baseline_kap0", (mp.mpf("1.0"), mp.mpf("3.0"), mp.mpf("0.1"), mp.mpf("0.1"), mp.mpf("0.0"))),
        ("charge2_heavy_mP3", (mp.mpf("1.0"), mp.mpf("3.0"), mp.mpf("0.1"), mp.mpf("0.1"), mp.mpf("0.4"))),
        ("charge2_light_mP0.9_kap0.05", (mp.mpf("1.0"), mp.mpf("0.9"), mp.mpf("0.1"), mp.mpf("0.1"), mp.mpf("0.05"))),
        ("charge2_light_mP0.8_kap0.02", (mp.mpf("1.0"), mp.mpf("0.8"), mp.mpf("0.1"), mp.mpf("0.1"), mp.mpf("0.02"))),
        ("charge2_light_mP1_kap0.2", (mp.mpf("1.0"), mp.mpf("1.0"), mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.2"))),
        ("charge2_light_mP0.8_kap0.2", (mp.mpf("1.0"), mp.mpf("0.8"), mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.2"))),
    ]:
        mu_eps = mp.mpf("1e-3")
        f_mu, cs2_mu, eigs_mu, v_mu, w_mu = make_evaluator(M_n, mP_n, lam_n, lP_n, kap_n, mu_eps)
        f_0, cs2_0, eigs_0, v_0, w_0 = make_evaluator(M_n, mP_n, lam_n, lP_n, kap_n, mp.mpf("0"))
        r_c = mp.mpf("0.25")
        Npts = 64
        vals_diff = []
        vals_0 = []
        for j in range(Npts):
            s_c = r_c * mp.exp(2j * mp.pi * j / Npts)
            vals_diff.append((f_mu(s_c) - f_0(s_c)) / mu_eps**2)
            vals_0.append(f_0(s_c))
        coeffs_0 = {}
        coeffs_mu2 = {}
        for n in range(0, 16):
            c0 = sum(vals_0[j] * mp.exp(-2j * mp.pi * j * n / Npts) for j in range(Npts)) / (Npts * r_c**n)
            cd = sum(vals_diff[j] * mp.exp(-2j * mp.pi * j * n / Npts) for j in range(Npts)) / (Npts * r_c**n)
            coeffs_0[n] = float(mp.re(c0))
            coeffs_mu2[n] = float(mp.re(cd))
        # Analytic check for small kap: g_P = kap / sqrt(2) (vertex g_{pi pi psi1} = sqrt(2)*kap? check:
        # int_kap = kap*(Phi^2 Psi^* + h.c.) -> (kap/sqrt(2))*(phi1^2 - phi2^2)*psi1 => 2!*(kap/sqrt(2)) = sqrt(2)*kap!)
        gP2 = (mp.sqrt(2) * kap_n) ** 2
        pred_kap2 = {}
        if kap_n > 0:
            for n in range(2, 16):
                # Analytic O(kap^2) Q=2 doublet contribution (ignoring O(kap^2) sigma-psi1 mixing, valid for small kap):
                b1_s_P = gP2 * 4 * (n + 1) * (2 * n + 3) / (mP_n ** (2 * n + 4))
                b1_u_P = ((-1) ** n) * gP2 * ((n + 1) * 4 + 2 * n * mP_n**2 / M_n**2) / (mP_n ** (2 * n + 4))
                pred_kap2[n] = float(b1_s_P + b1_u_P)
        results_2f[label] = {
            "params": {"M": float(M_n), "mP": float(mP_n), "lam": float(lam_n), "lP": float(lP_n), "kap": float(kap_n)},
            "lam_eff_stability_lam_minus_kap2_over_mP2": float(lam_n - kap_n**2 / mP_n**2),
            "cs2_at_mu_1e-3": cs2_mu,
            "hessian_eigs": eigs_mu,
            "v": v_mu,
            "wP": w_mu,
            "a_n_mu0": coeffs_0,
            "b_1n_Omu2": coeffs_mu2,
            "b_1n_Psi_analytic_O_kap2": pred_kap2,
            "odd_signs_n3_5_7_9_11_13_15": [1 if coeffs_mu2[n] > 0 else -1 for n in [3, 5, 7, 9, 11, 13, 15]],
            "all_signs_n2_to_15": [1 if coeffs_mu2[n] > 0 else -1 for n in range(2, 16)],
        }
    return {
        "general_V_Phi2": {
            "s1": str(sp.simplify(s1_sol)),
            "ds1_dmu2": str(sp.simplify(ds1)),
            "ds2_dmu2": str(sp.simplify(ds2)),
            "ds1_plus_ds2_dmu2": str(sum_ds),
            "cs2": str(cs2_gen),
        },
        "goldstone_theorem_check_O_kap2": [str(sp.simplify(e)) for e in gold_O2],
        "two_field_Q2_scan": results_2f,
    }


def main():
    print("1. Verifying tree-level amplitude & Feynman rules...")
    tree = verify_tree_amplitude()
    print(json.dumps(tree, indent=2))

    print("\n2. Verifying exact decay-width scaling...")
    dec = verify_decay_width_scaling()
    print(json.dumps(dec, indent=2))

    print("\n3. Verifying model-dependence of odd-derivative sign...")
    mod = verify_model_dependence()
    print(json.dumps(mod, indent=2))

    out_path = os.path.join(OUT_DIR, "data_01_tree_and_models.json")
    with open(out_path, "w") as f:
        json.dump({"tree": tree, "decay": dec, "models": mod}, f, indent=2)
    print("\nSaved:", out_path)


if __name__ == "__main__":
    main()
