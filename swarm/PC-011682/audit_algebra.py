#!/usr/bin/env python3
"""
60-digit mpmath algebraic observability audit for the minimal 3+2 seesaw
(m_lightest = 0, both NH and IH).

Tests sampled algebraic identities and leading approximations for the
Casas-Ibarra mixings, discrete symmetries, time-dependent amplitudes,
double-beta decay and Breit-Wigner interference. The SNR scaling check
compares a counting proxy at selected mixings.
"""
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60  # 60 working digits, check errors < 1e-45

# NuFIT 6.0 (IC19 w/o SK atm; note NO s12^2=0.308 here vs 0.307 in Table 1) [arXiv:2410.05380v1]
# True IC24 w/ SK atm comparison is quantified in revision_checks.py -> data/revision_checks.json.
NUFIT60 = {
    "NH": {
        "s12_2": mp.mpf("0.308"),
        "s13_2": mp.mpf("0.02195"),
        "s23_2": mp.mpf("0.561"),
        "dm21_2": mp.mpf("7.49e-5"),   # eV^2
        "dm3l_2": mp.mpf("2.534e-3"),  # eV^2 (dm31^2)
        "delta": mp.mpf("177") * mp.pi / 180,
    },
    "IH": {
        "s12_2": mp.mpf("0.308"),
        "s13_2": mp.mpf("0.02224"),
        "s23_2": mp.mpf("0.562"),
        "dm21_2": mp.mpf("7.49e-5"),   # eV^2
        "dm3l_2": mp.mpf("-2.510e-3"), # eV^2 (dm32^2)
        "delta": mp.mpf("285") * mp.pi / 180,
    },
}


DATA = Path(__file__).resolve().parent / "data"


def light_masses_and_pmns(ordering, eta, delta=None, alpha31=mp.mpf("0")):
    """Return m = [m1, m2, m3] in GeV and 3x3 PMNS matrix U_nu (2407.10560 Eq. 2.25)."""
    p = NUFIT60[ordering]
    s12 = mp.sqrt(p["s12_2"])
    c12 = mp.sqrt(1 - p["s12_2"])
    s13 = mp.sqrt(p["s13_2"])
    c13 = mp.sqrt(1 - p["s13_2"])
    s23 = mp.sqrt(p["s23_2"])
    c23 = mp.sqrt(1 - p["s23_2"])
    d = p["delta"] if delta is None else mp.mpf(delta)
    ev_to_gev = mp.mpf("1e-9")

    if ordering == "NH":
        m1 = mp.mpf("0")
        m2 = mp.sqrt(p["dm21_2"]) * ev_to_gev
        m3 = mp.sqrt(p["dm3l_2"]) * ev_to_gev
        alpha21 = alpha31 + 2 * eta
    else:
        m3 = mp.mpf("0")
        m2 = mp.sqrt(-p["dm3l_2"]) * ev_to_gev
        m1 = mp.sqrt(-p["dm3l_2"] - p["dm21_2"]) * ev_to_gev
        alpha21 = 2 * eta

    R23 = mp.matrix([[1, 0, 0], [0, c23, s23], [0, -s23, c23]])
    R13 = mp.matrix([
        [c13, 0, s13 * mp.exp(-1j * d)],
        [0, 1, 0],
        [-s13 * mp.exp(1j * d), 0, c13],
    ])
    R12 = mp.matrix([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]])
    P = mp.diag([1, mp.exp(1j * alpha21 / 2), mp.exp(1j * alpha31 / 2)])
    U = R23 * R13 * R12 * P
    return [m1, m2, m3], U


def casas_ibarra_theta(ordering, Mbar, mu, re_w, im_w, eta, delta=None, xi=1, alpha31=mp.mpf("0")):
    """Exact 3x2 Casas-Ibarra mixing matrix theta (2407.10560 Eq. 2.23). Mbar in GeV."""
    m, U = light_masses_and_pmns(ordering, eta, delta=delta, alpha31=alpha31)
    w = mp.mpc(re_w, im_w)
    cw, sw = mp.cos(w), mp.sin(w)
    if ordering == "NH":
        R = mp.matrix([[0, 0], [cw, sw], [-xi * sw, xi * cw]])
    else:
        R = mp.matrix([[cw, sw], [-xi * sw, xi * cw], [0, 0]])
    M4 = Mbar * (1 - mu / 2)
    M5 = Mbar * (1 + mu / 2)
    sqrt_m = mp.diag([mp.sqrt(x) for x in m])
    inv_sqrt_M = mp.diag([1 / mp.sqrt(M4), 1 / mp.sqrt(M5)])
    theta = 1j * U * sqrt_m * R * inv_sqrt_M
    return theta, m, U, M4, M5


def zw_vectors(ordering, U, m):
    """Exact z_alpha, w_alpha decomposition (xi = +1):
    cos(x+iy) = (e^{y-ix} + e^{-y+ix})/2, sin(x+iy) = i(e^{y-ix} - e^{-y+ix})/2,
    so col 1 of R is (e^{y-ix}(1,-i)^T + e^{-y+ix}(1,+i)^T)/2,
    col 2 of R is i(e^{y-ix}(1,-i)^T - e^{-y+ix}(1,+i)^T)/2.
    """
    i1, i2 = (1, 2) if ordering == "NH" else (0, 1)
    sm1, sm2 = mp.sqrt(m[i1]), mp.sqrt(m[i2])
    # z pairs with e^{y-ix} (dominant for Im w > 0); w pairs with e^{-y+ix}
    z = [U[a, i1] * sm1 - 1j * U[a, i2] * sm2 for a in range(3)]
    w = [U[a, i1] * sm1 + 1j * U[a, i2] * sm2 for a in range(3)]
    return z, w, m[i1], m[i2]


def run_audit():
    results = {"precision_digits": 60, "checks": {}}
    max_err_decomp = mp.mpf("0")
    max_err_seesaw = mp.mpf("0")
    max_err_sym_pi = mp.mpf("0")
    max_err_sym_halfpi = mp.mpf("0")
    max_err_U_formulas = mp.mpf("0")
    max_err_xi = mp.mpf("0")

    test_points = [
        ("NH", mp.mpf("2.0"), mp.mpf("1e-3"), mp.mpf("0.7"), mp.mpf("2.5"), mp.mpf("0.9")),
        ("NH", mp.mpf("15.0"), mp.mpf("-2e-4"), mp.mpf("1.9"), mp.mpf("4.0"), mp.mpf("2.1")),
        ("IH", mp.mpf("1.5"), mp.mpf("1e-2"), mp.mpf("0.4"), mp.mpf("2.2"), mp.mpf("1.3")),
        ("IH", mp.mpf("14.0"), mp.mpf("5e-6"), mp.mpf("2.6"), mp.mpf("5.0"), mp.mpf("0.3")),
    ]

    for ord_, Mbar, mu, x, y, eta in test_points:
        theta, m, U, M4, M5 = casas_ibarra_theta(ord_, Mbar, mu, x, y, eta)
        z, w, ma1, ma2 = zw_vectors(ord_, U, m)

        # 1a. Exact decomposition check
        for a in range(3):
            t4 = 1j / (2 * mp.sqrt(M4)) * (mp.exp(y - 1j * x) * z[a] + mp.exp(-y + 1j * x) * w[a])
            t5 = -1 / (2 * mp.sqrt(M5)) * (mp.exp(y - 1j * x) * z[a] - mp.exp(-y + 1j * x) * w[a])
            max_err_decomp = max(max_err_decomp, abs(t4 - theta[a, 0]) / abs(theta[a, 0]))
            max_err_decomp = max(max_err_decomp, abs(t5 - theta[a, 1]) / abs(theta[a, 1]))

        # 1b. Exact seesaw sum rule: theta M_N theta^T = - U m_d U^T
        M_N = mp.diag([M4, M5])
        lhs = theta * M_N * theta.T
        rhs = -U * mp.diag(m) * U.T
        scale = max(abs(rhs[i, j]) for i in range(3) for j in range(3))
        for i in range(3):
            for j in range(3):
                max_err_seesaw = max(max_err_seesaw, abs(lhs[i, j] - rhs[i, j]) / scale)

        # 1c. Discrete symmetries: omega -> omega + pi sends theta -> -theta
        th_pi, *_ = casas_ibarra_theta(ord_, Mbar, mu, x + mp.pi, y, eta)
        for a in range(3):
            for k in range(2):
                max_err_sym_pi = max(max_err_sym_pi, abs(th_pi[a, k] + theta[a, k]) / abs(theta[a, k]))

        # 1d. Discrete symmetry: (omega + pi/2, -mu) swaps (col 0, col 1) -> (-col 1, col 0)
        th_hpi, *_ = casas_ibarra_theta(ord_, Mbar, -mu, x + mp.pi / 2, y, eta)
        for a in range(3):
            max_err_sym_halfpi = max(max_err_sym_halfpi, abs(th_hpi[a, 0] + theta[a, 1]) / abs(theta[a, 1]))
            max_err_sym_halfpi = max(max_err_sym_halfpi, abs(th_hpi[a, 1] - theta[a, 0]) / abs(theta[a, 0]))

        # 1e. xi = -1 redundancy: theta(omega, xi=-1) = theta(-omega, xi=+1) * diag(1, -1)
        th_xm, *_ = casas_ibarra_theta(ord_, Mbar, mu, x, y, eta, xi=-1)
        th_mw, *_ = casas_ibarra_theta(ord_, Mbar, mu, -x, -y, eta, xi=+1)
        for a in range(3):
            max_err_xi = max(max_err_xi, abs(th_xm[a, 0] - th_mw[a, 0]) / abs(th_xm[a, 0]))
            max_err_xi = max(max_err_xi, abs(th_xm[a, 1] + th_mw[a, 1]) / abs(th_xm[a, 1]))

        # 1f. Exact formulas for U^2, U_4^2, U_5^2, U_a4^2, U_a5^2, U_a^2
        U2_num = sum(abs(theta[a, k]) ** 2 for a in range(3) for k in range(2))
        U2_ex = (1 / (Mbar * (1 - mu ** 2 / 4))) * (
            (ma1 + ma2) * mp.cosh(2 * y) + (mu / 2) * (ma1 - ma2) * mp.cos(2 * x)
        )
        max_err_U_formulas = max(max_err_U_formulas, abs(U2_num - U2_ex) / U2_num)

        for k, sgn in [(0, -1), (1, +1)]:
            Uk_num = sum(abs(theta[a, k]) ** 2 for a in range(3))
            Uk_ex = (1 / (2 * Mbar * (1 + sgn * mu / 2))) * (
                (ma1 + ma2) * mp.cosh(2 * y) - sgn * (ma1 - ma2) * mp.cos(2 * x)
            )
            max_err_U_formulas = max(max_err_U_formulas, abs(Uk_num - Uk_ex) / Uk_num)

        # Note: |t4|^2 + |t5|^2 uses 1/M4 + 1/M5 = 2/(Mbar(1-mu^2/4)), 1/M4 - 1/M5 = mu/(Mbar(1-mu^2/4)).
        for a in range(3):
            za2, wa2 = abs(z[a]) ** 2, abs(w[a]) ** 2
            cr = mp.exp(-2j * x) * mp.conj(w[a]) * z[a]
            Ua4_ex = (mp.exp(2 * y) * za2 + mp.exp(-2 * y) * wa2 + 2 * mp.re(cr)) / (4 * M4)
            Ua5_ex = (mp.exp(2 * y) * za2 + mp.exp(-2 * y) * wa2 - 2 * mp.re(cr)) / (4 * M5)
            Ua_ex = (mp.exp(2 * y) * za2 + mp.exp(-2 * y) * wa2 + mu * mp.re(cr)) / (2 * Mbar * (1 - mu ** 2 / 4))
            err4 = abs(abs(theta[a, 0]) ** 2 - Ua4_ex) / abs(theta[a, 0]) ** 2
            err5 = abs(abs(theta[a, 1]) ** 2 - Ua5_ex) / abs(theta[a, 1]) ** 2
            erra = abs(abs(theta[a, 0]) ** 2 + abs(theta[a, 1]) ** 2 - Ua_ex) / Ua_ex
            max_err_U_formulas = max(max_err_U_formulas, err4, err5, erra)

    results["checks"]["exact_decomp_rel_err"] = mp.nstr(max_err_decomp, 6)
    results["checks"]["seesaw_sumrule_rel_err"] = mp.nstr(max_err_seesaw, 6)
    results["checks"]["sym_omega_pi_rel_err"] = mp.nstr(max_err_sym_pi, 6)
    results["checks"]["sym_halfpi_flip_mu_rel_err"] = mp.nstr(max_err_sym_halfpi, 6)
    results["checks"]["xi_redundancy_rel_err"] = mp.nstr(max_err_xi, 6)
    results["checks"]["U_formulas_rel_err"] = mp.nstr(max_err_U_formulas, 6)

    # 2. Time-resolved oscillations P_{ab}^{LNV/LNC}(tau) and CP-odd asymmetry A_{ab}(tau)
    # Check exact formula, e^{-2y} scaling, CPT identity A_{aa}^{LNC}=0, and symmetry
    osc_table = []
    max_err_osc_formula = mp.mpf("0")
    max_err_cpt_lnc = mp.mpf("0")
    max_err_asym_sym = mp.mpf("0")
    max_err_asym_expand = mp.mpf("0")
    max_err_dg0_even = mp.mpf("0")
    max_err_bw_formula = mp.mpf("0")

    for ord_ in ["NH", "IH"]:
        Mbar = mp.mpf("2.0")
        mu = mp.mpf("1e-7")
        dM = mu * Mbar
        x = mp.mpf("0.7")
        eta = mp.mpf("1.1")
        for y_val in [mp.mpf("1.5"), mp.mpf("3.0"), mp.mpf("5.0")]:
            theta, m, U, M4, M5 = casas_ibarra_theta(ord_, Mbar, mu, x, y_val, eta)
            z, w, ma1, ma2 = zw_vectors(ord_, U, m)
            Gamma = mp.mpf("1e-16")  # GeV (<< dM here for clean check)
            tau = mp.mpf("1.0") / dM  # dM * tau = 1 rad
            e4 = mp.exp(-1j * M4 * tau - Gamma * tau / 2)
            e5 = mp.exp(-1j * M5 * tau - Gamma * tau / 2)
            # Flip (dM -> -dM, x -> x + pi/2)
            th_f, _, _, M4f, M5f = casas_ibarra_theta(ord_, Mbar, -mu, x + mp.pi / 2, y_val, eta)
            e4f = mp.exp(-1j * M4f * tau - Gamma * tau / 2)
            e5f = mp.exp(-1j * M5f * tau - Gamma * tau / 2)

            for a in range(3):
                for b in range(3):
                    P_lnv = abs(theta[a, 0] * theta[b, 0] * e4 + theta[a, 1] * theta[b, 1] * e5) ** 2
                    Pb_lnv = abs(mp.conj(theta[a, 0] * theta[b, 0]) * e4 + mp.conj(theta[a, 1] * theta[b, 1]) * e5) ** 2
                    P_lnc = abs(theta[a, 0] * mp.conj(theta[b, 0]) * e4 + theta[a, 1] * mp.conj(theta[b, 1]) * e5) ** 2
                    Pb_lnc = abs(mp.conj(theta[a, 0]) * theta[b, 0] * e4 + mp.conj(theta[a, 1]) * theta[b, 1] * e5) ** 2

                    # Exact closed form for Gamma4=Gamma5
                    t_ab_lnv = theta[a, 0] * theta[b, 0] * mp.conj(theta[a, 1] * theta[b, 1])
                    P_sum_ex = 2 * mp.exp(-Gamma * tau) * (
                        abs(theta[a, 0] * theta[b, 0]) ** 2 + abs(theta[a, 1] * theta[b, 1]) ** 2
                        + 2 * mp.re(t_ab_lnv) * mp.cos(dM * tau)
                    )
                    P_dif_ex = -4 * mp.exp(-Gamma * tau) * mp.im(t_ab_lnv) * mp.sin(dM * tau)
                    # Check sign: Re(t e^{i dM tau}) = Re(t) cos - Im(t) sin; for conjugate, Re(t*) cos - Im(t*) sin = Re(t) cos + Im(t) sin
                    # Here e4 e5* = e^{+i dM tau}, so P - Pb = 2 Re(t e^{i dM tau} - t* e^{i dM tau}) = 2 Re(2i Im(t) e^{i dM tau}) = -4 Im(t) sin(dM tau).
                    max_err_osc_formula = max(max_err_osc_formula, abs((P_lnv + Pb_lnv) - P_sum_ex) / P_sum_ex)
                    max_err_osc_formula = max(max_err_osc_formula, abs((P_lnv - Pb_lnv) - P_dif_ex) / P_sum_ex)

                    # CPT identity for a == b LNC
                    if a == b:
                        max_err_cpt_lnc = max(max_err_cpt_lnc, abs(P_lnc - Pb_lnc) / (P_lnc + Pb_lnc))

                    # Exact invariance under (dM -> -dM, Re w -> Re w + pi/2)
                    P_lnv_f = abs(th_f[a, 0] * th_f[b, 0] * e4f + th_f[a, 1] * th_f[b, 1] * e5f) ** 2
                    Pb_lnv_f = abs(mp.conj(th_f[a, 0] * th_f[b, 0]) * e4f + mp.conj(th_f[a, 1] * th_f[b, 1]) * e5f) ** 2
                    max_err_asym_sym = max(max_err_asym_sym, abs(P_lnv_f - P_lnv) / (P_lnv + Pb_lnv))
                    max_err_asym_sym = max(max_err_asym_sym, abs(Pb_lnv_f - Pb_lnv) / (P_lnv + Pb_lnv))

                    # Exact leading expansion of A_{ab}^{LNV} and A_{ab}^{LNC}
                    # With t5 = -(1/2 sqrt(M5))(e^{y-ix} z - e^{-y+ix} w), sign of theta_{a4} theta_{a5}* flips!
                    # theta_{a4} theta_{a5}* = -(i/4 sqrt(M4 M5))(e^{2y}|z|^2 - e^{-2y}|w|^2 - i |z|^2 ca)
                    #   = (1/4 sqrt(M4 M5))[-i(e^{2y}|z|^2 - e^{-2y}|w|^2) - |z|^2 ca].
                    # Im(t4 t5*) = -(1/16 M4 M5) e^{2y} |z_a|^2 |z_b|^2 (ca + cb).
                    # P - Pb = -4 Im(t4 t5*) sin(dM tau) = +(1/4 M4 M5) e^{2y} |z_a|^2 |z_b|^2 (ca + cb) sin(dM tau).
                    # P + Pb = (1/4 M4 M5) e^{4y} |z_a|^2 |z_b|^2 (1 - cos(dM tau)).
                    # => A_lnv = +cot(dM tau / 2) * e^{-2y} * (ca + cb).
                    ca = 2 * mp.im(mp.exp(2j * x) * mp.conj(z[a]) * w[a]) / (abs(z[a]) ** 2)
                    cb = 2 * mp.im(mp.exp(2j * x) * mp.conj(z[b]) * w[b]) / (abs(z[b]) ** 2)
                    A_lnv_num = (P_lnv - Pb_lnv) / (P_lnv + Pb_lnv)
                    A_lnc_num = (P_lnc - Pb_lnc) / (P_lnc + Pb_lnc)
                    A_lnv_lead = mp.cot(dM * tau / 2) * mp.exp(-2 * y_val) * (ca + cb)
                    A_lnc_lead = -mp.tan(dM * tau / 2) * mp.exp(-2 * y_val) * (ca - cb)
                    # Residual should be O(e^{-4y}) (since mu = 1e-7 << e^{-2y})
                    if y_val == mp.mpf("5.0"):
                        max_err_asym_expand = max(
                            max_err_asym_expand,
                            abs(A_lnv_num - A_lnv_lead) / max(abs(A_lnv_lead), mp.mpf("1e-10")),
                            abs(A_lnc_num - A_lnc_lead) / max(abs(A_lnc_lead), mp.mpf("1e-10")) if a != b else mp.mpf("0"),
                        )

                    # Also check evenness of P + Pb in dM
                    e4m = mp.exp(-1j * (Mbar + dM / 2) * tau - Gamma * tau / 2)
                    e5m = mp.exp(-1j * (Mbar - dM / 2) * tau - Gamma * tau / 2)
                    P_lnv_m = abs(theta[a, 0] * theta[b, 0] * e4m + theta[a, 1] * theta[b, 1] * e5m) ** 2
                    Pb_lnv_m = abs(mp.conj(theta[a, 0] * theta[b, 0]) * e4m + mp.conj(theta[a, 1] * theta[b, 1]) * e5m) ** 2
                    max_err_dg0_even = max(max_err_dg0_even, abs((P_lnv_m + Pb_lnv_m) - (P_lnv + Pb_lnv)) / (P_lnv + Pb_lnv))

                    if a == 1 and b == 1:
                        osc_table.append({
                            "ordering": ord_,
                            "im_w": float(y_val),
                            "A_mumu_LNV_exact": float(A_lnv_num),
                            "A_mumu_LNV_lead": float(A_lnv_lead),
                            "rel_diff": float(abs(A_lnv_num - A_lnv_lead) / abs(A_lnv_lead)),
                            "exp_minus_2y": float(mp.exp(-2 * y_val)),
                        })

            # 4. Exact 3+2 Breit-Wigner CP asymmetry (propagator interference included)
            for kappa in [mp.mpf("0.1"), mp.mpf("1.0"), mp.mpf("10.0")]:  # dM / Gamma_N
                GamN = dM / kappa
                for a, b in [(0, 0), (1, 1), (0, 1)]:
                    # Cauchy residue integral ratio: I_45 / I_44 = i*GamN / (dM + i*GamN)
                    r45 = 1j * GamN / (dM + 1j * GamN)
                    t4 = theta[a, 0] * theta[b, 0]
                    t5 = theta[a, 1] * theta[b, 1]
                    Gm = abs(t4) ** 2 + abs(t5) ** 2 + 2 * mp.re(t4 * mp.conj(t5) * r45)
                    Gp = abs(t4) ** 2 + abs(t5) ** 2 + 2 * mp.re(mp.conj(t4) * t5 * r45)
                    A_bw = (Gm - Gp) / (Gm + Gp)
                    # Analytic formula:
                    ca = 2 * mp.im(mp.exp(2j * x) * mp.conj(z[a]) * w[a]) / (abs(z[a]) ** 2)
                    cb = 2 * mp.im(mp.exp(2j * x) * mp.conj(z[b]) * w[b]) / (abs(z[b]) ** 2)
                    # Gm - Gp = 2 Re((t4 t5* - t4* t5) * r45) = 2 Re(2i Im(t4 t5*) * (1 + i kappa)/(kappa^2+1))
                    #         = -4 Im(t4 t5*) * kappa / (kappa^2 + 1)
                    # Gm + Gp = 2 (|t4|^2 + |t5|^2 + 2 Re(t4 t5*) / (kappa^2 + 1))
                    A_bw_ex = -2 * mp.im(t4 * mp.conj(t5)) * (kappa / (kappa ** 2 + 1)) / (
                        abs(t4) ** 2 + abs(t5) ** 2 + 2 * mp.re(t4 * mp.conj(t5)) / (kappa ** 2 + 1)
                    )
                    max_err_bw_formula = max(max_err_bw_formula, abs(A_bw - A_bw_ex))

    # Also test exact BW scaling at large y and kappa=1 vs kappa -> 0 (maximum!)
    bw_table = []
    bw_peak_check = []
    max_err_bw_peak = mp.mpf("0")
    for ord_ in ["NH", "IH"]:
        Mbar, y_val, x, eta = mp.mpf("20.0"), mp.mpf("3.0"), mp.mpf("0.7"), mp.mpf("1.1")
        mu = mp.mpf("1e-13")  # ~ Gamma_N / Mbar at U^2 ~ 1e-8, M=20 GeV
        theta, m, U, M4, M5 = casas_ibarra_theta(ord_, Mbar, mu, x, y_val, eta)
        z, w, _, _ = zw_vectors(ord_, U, m)
        U2 = sum(abs(theta[a, k]) ** 2 for a in range(3) for k in range(2))
        for a, b, lbl in [(0, 0, "ee"), (1, 1, "mumu"), (0, 1, "emu")]:
            t4, t5 = theta[a, 0] * theta[b, 0], theta[a, 1] * theta[b, 1]
            C = abs(t4) ** 2 + abs(t5) ** 2
            B = -2 * mp.im(t4 * mp.conj(t5)) / C
            R = abs(t4 + t5) ** 2 / C
            R_lead = 2 * mp.exp(-4 * y_val) * abs(w[a] / z[a] + w[b] / z[b]) ** 2
            k_A = mp.sqrt(R)
            k_S = R ** mp.mpf("0.25")
            r45_A, r45_S = 1j / (k_A + 1j), 1j / (k_S + 1j)
            Gm_A = C + 2 * mp.re(t4 * mp.conj(t5) * r45_A)
            Gp_A = C + 2 * mp.re(mp.conj(t4) * t5 * r45_A)
            A_peak = (Gm_A - Gp_A) / (Gm_A + Gp_A)
            A_peak_ex = B / (2 * mp.sqrt(R))
            Gm_S = C + 2 * mp.re(t4 * mp.conj(t5) * r45_S)
            Gp_S = C + 2 * mp.re(mp.conj(t4) * t5 * r45_S)
            A_S = (Gm_S - Gp_S) / (Gm_S + Gp_S)
            S_peak = ((Gm_S + Gp_S) / (2 * C)) * A_S ** 2
            S_peak_ex = B ** 2 / (1 + mp.sqrt(R)) ** 2
            max_err_bw_peak = max(max_err_bw_peak, abs(A_peak - A_peak_ex), abs(S_peak - S_peak_ex))
            bw_peak_check.append({
                "ordering": ord_, "channel": lbl,
                "B": float(B), "R": float(R), "R_lead": float(R_lead),
                "kappa_A": float(k_A), "A_CP_max": float(A_peak),
                "kappa_SNR": float(k_S), "SNR2_max_per_incoh_event": float(S_peak),
                "B_squared": float(B ** 2),
            })
            ca = 2 * mp.im(mp.exp(2j * x) * mp.conj(z[a]) * w[a]) / (abs(z[a]) ** 2)
            cb = 2 * mp.im(mp.exp(2j * x) * mp.conj(z[b]) * w[b]) / (abs(z[b]) ** 2)
            for kappa in [mp.mpf("1e-4"), mp.mpf("1e-3"), mp.mpf("1e-2"), mp.mpf("0.1"), mp.mpf("1.0"), mp.mpf("10.0")]:
                r45 = 1j / (kappa + 1j)
                Gm = abs(t4) ** 2 + abs(t5) ** 2 + 2 * mp.re(t4 * mp.conj(t5) * r45)
                Gp = abs(t4) ** 2 + abs(t5) ** 2 + 2 * mp.re(mp.conj(t4) * t5 * r45)
                A_bw = (Gm - Gp) / (Gm + Gp)
                rate_ratio = (Gm + Gp) / (2 * (abs(t4) ** 2 + abs(t5) ** 2))
                # Wait: Gm - Gp = -4 Im(t4 t5*) kappa/(kappa^2+1), with Im(t4 t5*) = -(1/16) e^{2y} |za|^2 |zb|^2 (ca+cb)
                # => Gm - Gp = +(1/4) e^{2y} |za|^2 |zb|^2 (ca+cb) kappa/(kappa^2+1)
                # Gm + Gp = (1/4) e^{4y} |za|^2 |zb|^2 kappa^2/(kappa^2+1)
                # => A_lead = + e^{-2y} (ca + cb) / kappa
                A_lead = mp.exp(-2 * y_val) * (ca + cb) / kappa
                bw_table.append({
                    "ordering": ord_, "channel": lbl, "U2": float(U2),
                    "kappa_dM_over_Gam": float(kappa),
                    "A_CP_LNV": float(A_bw),
                    "A_CP_lead": float(A_lead),
                    "rate_over_incoh": float(rate_ratio),
                    "SNR2_per_incoh_event": float(rate_ratio * A_bw ** 2),
                })

    results["checks"]["osc_closed_form_rel_err"] = mp.nstr(max_err_osc_formula, 6)
    results["checks"]["cpt_lnc_diag_err"] = mp.nstr(max_err_cpt_lnc, 6)
    results["checks"]["asym_halfpi_mu_sym_err"] = mp.nstr(max_err_asym_sym, 6)
    results["checks"]["asym_leading_rel_err_at_imw5"] = mp.nstr(max_err_asym_expand, 6)
    results["checks"]["dM_even_P_plus_Pb_err"] = mp.nstr(max_err_dg0_even, 6)
    results["checks"]["bw_formula_abs_err"] = mp.nstr(max_err_bw_formula, 6)
    results["checks"]["bw_peak_formula_abs_err"] = mp.nstr(max_err_bw_peak, 6)
    results["osc_asym_table"] = osc_table
    results["bw_table"] = bw_table
    results["bw_peak_check"] = bw_peak_check

    # 3. 0nu beta beta exact check against 2407.10560 Eqs. (5.4), (C.1)-(C.5)
    # Test using 136Xe amplitude from App. B for M >= 0.1 GeV
    def A_136Xe(M_gev):
        m_pi = mp.mpf("0.13957")
        gA = mp.mpf("1.27")
        M_Fsd, M_GTap, M_GTpp, M_Tap, M_Tpp = (
            mp.mpf("-1.94"), mp.mpf("-1.99"), mp.mpf("0.74"), mp.mpf("0.05"), mp.mpf("-0.02")
        )
        m_a, m_b, m_c, m_d, M0 = (
            mp.mpf("0.157"), mp.mpf("0.221"), mp.mpf("1.0"), mp.mpf("0.146"), mp.mpf("2.7")
        )
        g_nu_NN0 = mp.mpf("-1.01") * (mp.mpf("1") / mp.mpf("0.1973269804")) ** 2  # fm^2 -> GeV^-2
        g1_NN = (1 + 3 * gA ** 2) / 4
        g1_pp = mp.mpf("0.36")
        g1_pN = mp.mpf("0")  # 2407.10560 App B: "We consider only g_1^NN and g_1^pipi"
        if M_gev < mp.mpf("2.0"):
            M_int = M0 / (1 + M_gev / m_a + (M_gev / m_b) ** 2)
            # The numerator in Eq. (B.3) uses the positive m_d^2 sign.
            g_nu = g_nu_NN0 * (1 + (M_gev / m_c) ** 2) / (1 + (M_gev / m_c) ** 2 * (M_gev / m_d) ** 2)
            return -M_int - 2 * g_nu * m_pi ** 2 * M_Fsd / (gA ** 2)
        else:
            # 1-loop alpha_s running matching alpha_s(mZ)=0.1179
            mZ = mp.mpf("91.1876")
            mb = mp.mpf("4.18")
            mt = mp.mpf("172.76")
            mu0 = mp.mpf("2.0")
            aZ = mp.mpf("0.1179")
            def alpha_s(q):
                # Continuous 1-loop matching at mt and mb
                b6 = 11 - 4
                b5 = 11 - mp.mpf(10) / 3
                b4 = 11 - mp.mpf(8) / 3
                inv_mb = 1 / aZ + b5 / (2 * mp.pi) * mp.log(mb / mZ)
                inv_mt = 1 / aZ + b5 / (2 * mp.pi) * mp.log(mt / mZ)
                if q < mb:
                    return 1 / (inv_mb + b4 / (2 * mp.pi) * mp.log(q / mb))
                elif q < mt:
                    return 1 / (1 / aZ + b5 / (2 * mp.pi) * mp.log(q / mZ))
                else:
                    return 1 / (inv_mt + b6 / (2 * mp.pi) * mp.log(q / mt))
            if M_gev <= mb:
                eta_qcd = (alpha_s(M_gev) / alpha_s(mu0)) ** (mp.mpf(6) / 25)
            elif M_gev <= mt:
                eta_qcd = (alpha_s(mb) / alpha_s(mu0)) ** (mp.mpf(6) / 25) * (alpha_s(M_gev) / alpha_s(mb)) ** (mp.mpf(6) / 23)
            else:
                eta_qcd = (
                    (alpha_s(mb) / alpha_s(mu0)) ** (mp.mpf(6) / 25)
                    * (alpha_s(mt) / alpha_s(mb)) ** (mp.mpf(6) / 23)
                    * (alpha_s(M_gev) / alpha_s(mt)) ** (mp.mpf(2) / 7)
                )
            return -2 * eta_qcd * (m_pi ** 2 / M_gev ** 2) * (
                mp.mpf(5) / 6 * g1_pp * (M_GTpp + M_Tpp)
                + g1_pN / 2 * (M_GTap + M_Tap)
                - 2 / (gA ** 2) * g1_NN * M_Fsd
            )

    # A(0) = -M(0) - 2 g_nu(0) m_pi^2 M_Fsd / gA^2
    m_pi = mp.mpf("0.13957")
    gA = mp.mpf("1.27")
    g_nu_NN0 = mp.mpf("-1.01") * (mp.mpf("1") / mp.mpf("0.1973269804")) ** 2
    A0_xe = -mp.mpf("2.7") - 2 * g_nu_NN0 * m_pi ** 2 * mp.mpf("-1.94") / (gA ** 2)
    # Check Eq. (5.4), (C.1)-(C.5) against exact sum!
    bb_checks = []
    for ord_, Mbar, mu, x, y, eta in [
        ("IH", mp.mpf("1.0"), mp.mpf("1e-2"), mp.mpf("0.8"), mp.mpf("2.5"), mp.mpf("0.6")),
        ("NH", mp.mpf("1.0"), mp.mpf("1e-2"), mp.mpf("0.8"), mp.mpf("2.5"), mp.mpf("0.6")),
        ("IH", mp.mpf("5.0"), mp.mpf("1e-3"), mp.mpf("1.4"), mp.mpf("3.0"), mp.mpf("2.0")),
        ("NH", mp.mpf("5.0"), mp.mpf("1e-3"), mp.mpf("1.4"), mp.mpf("3.0"), mp.mpf("2.0")),
    ]:
        theta, m, U, M4, M5 = casas_ibarra_theta(ord_, Mbar, mu, x, y, eta)
        mbb = sum(U[0, i] ** 2 * m[i] for i in range(3))
        mbar_exact = (mbb * A0_xe + theta[0, 0] ** 2 * M4 * A_136Xe(M4) + theta[0, 1] ** 2 * M5 * A_136Xe(M5)) / A0_xe
        # Derivative A'(Mbar) via 50-digit central finite diff (h=1e-20)
        h = mp.mpf("1e-20")
        Ap = (A_136Xe(Mbar + h) - A_136Xe(Mbar - h)) / (2 * h)
        AM = A_136Xe(Mbar)
        Ue2 = abs(theta[0, 0]) ** 2 + abs(theta[0, 1]) ** 2
        # 2407.10560 Eqs. (C.4)-(C.5)
        p = NUFIT60[ord_]
        s12, c12 = mp.sqrt(p["s12_2"]), mp.sqrt(1 - p["s12_2"])
        s13, c13 = mp.sqrt(p["s13_2"]), mp.sqrt(1 - p["s13_2"])
        d = p["delta"]
        arg_mbb = mp.arg(mbb)
        if ord_ == "IH":
            f_c = mp.sqrt(m[0]) * c12 + 1j * mp.sqrt(m[1]) * mp.exp(1j * eta) * s12
            eilam = mp.exp(2j * (x - arg_mbb / 2)) * (f_c ** 2) / (abs(f_c) ** 2)
            mbb2_c1 = m[0] ** 2 * c12 ** 4 * c13 ** 4 + m[1] ** 2 * c13 ** 4 * s12 ** 4 + 2 * m[0] * m[1] * c12 ** 2 * c13 ** 4 * s12 ** 2 * mp.cos(2 * eta)
        else:
            f_c = c13 * mp.sqrt(m[1]) * s12 * mp.exp(1j * (d + eta)) + 1j * mp.sqrt(m[2]) * s13
            eilam = mp.exp(2j * (x - d - arg_mbb / 2)) * (f_c ** 2) / (abs(f_c) ** 2)
            mbb2_c1 = m[1] ** 2 * c13 ** 4 * s12 ** 4 + m[2] ** 2 * s13 ** 4 + 2 * m[1] * m[2] * c13 ** 2 * s12 ** 2 * s13 ** 2 * mp.cos(2 * (eta + d))
        # Check sign of A'/A0 and compare Eq (5.4) with exact!
        mbar_54 = mp.exp(1j * arg_mbb) * (
            abs(mbb) * (1 - AM / A0_xe) - mp.mpf("0.5") * eilam * Mbar ** 2 * mu * Ue2 * abs(Ap / A0_xe)
        )
        mbar_54_plus = mp.exp(1j * arg_mbb) * (
            abs(mbb) * (1 - AM / A0_xe) + mp.mpf("0.5") * eilam * Mbar ** 2 * mu * Ue2 * abs(Ap / A0_xe)
        )
        rel_m = abs(abs(mbar_exact) - abs(mbar_54)) / abs(mbar_exact)
        rel_p = abs(abs(mbar_exact) - abs(mbar_54_plus)) / abs(mbar_exact)
        # Also test lambda -> -lambda discrete degeneracy!
        # Find x_deg such that 2 x_deg + phi = -(2 x + phi) mod 2pi
        lam = mp.arg(eilam)
        phi = lam - 2 * x
        x_deg = (-x - phi) % mp.pi
        th_d, _, _, M4d, M5d = casas_ibarra_theta(ord_, Mbar, mu, x_deg, y, eta)
        mbar_deg = (mbb * A0_xe + th_d[0, 0] ** 2 * M4d * A_136Xe(M4d) + th_d[0, 1] ** 2 * M5d * A_136Xe(M5d)) / A0_xe
        # Check exact identity (C.3): mbb^2 from U_e^2/U^2 at large y
        bb_checks.append({
            "ordering": ord_, "Mbar_GeV": float(Mbar), "mu": float(mu),
            "A0_136Xe": float(A0_xe), "A_M": float(AM), "Ap_over_A0": float(Ap / A0_xe),
            "mbb_rel_err_C1C2": float(abs(abs(mbb) ** 2 - mbb2_c1) / abs(mbb) ** 2),
            "Eq54_minus_sign_rel_diff": float(rel_m),
            "Eq54_plus_sign_rel_diff": float(rel_p),
            "exact_mbar_meV": float(abs(mbar_exact) * 1e12),
            "deg_mbar_meV": float(abs(mbar_deg) * 1e12),
            "deg_rel_diff": float(abs(abs(mbar_exact) - abs(mbar_deg)) / abs(mbar_exact)),
            "x_rad": float(x), "x_deg_rad": float(x_deg), "lambda_rad": float(lam),
            "exp_minus_2y": float(mp.exp(-2 * y)),
        })
    results["checks"]["mbar_bb_checks"] = bb_checks

    # 5. Check of the leading squared-SNR scaling in long-lived regime
    # For N_evt = N_0 * (L_max / (gamma * c * tau_N)), gamma = M_Z / (2 Mbar), Gamma_N ~ C_G * G_F^2 Mbar^5 U^2
    # => N_det ~ Mbar^6 U^4, while A_CP^2 ~ e^{-4y} ~ m_nu^2 / (Mbar^2 U^4)
    # => SNR^2 = N_det * A_CP^2 ~ Mbar^4 m_nu^2 (leading U^2 dependence cancels)
    snr_scaling = []
    for ord_ in ["NH", "IH"]:
        Mbar = mp.mpf("14.0")
        eta = mp.mpf("1.1")
        x = mp.mpf("0.7")
        mu = mp.mpf("1e-7")
        dM = mu * Mbar
        Gamma_unit = mp.mpf("2.5e-14") * Mbar ** 5  # proportional to M^5 (GeV / U^2)
        for y_val in [mp.mpf("1.5"), mp.mpf("2.5"), mp.mpf("3.5"), mp.mpf("4.5")]:
            theta, m, U, M4, M5 = casas_ibarra_theta(ord_, Mbar, mu, x, y_val, eta)
            U2 = sum(abs(theta[a, k]) ** 2 for a in range(3) for k in range(2))
            Gamma = Gamma_unit * U2
            # Long-lived proxy: N_det proportional to U^2 * Gamma * (2 Mbar / M_Z) = U^4 * Mbar^6
            N_det_proxy = U2 * Gamma * (2 * Mbar / mp.mpf("91.1876"))
            # Effective channel: a=1 (mu), b=1 (mu)
            tau = mp.mpf("1.0") / dM
            e4 = mp.exp(-1j * M4 * tau)
            e5 = mp.exp(-1j * M5 * tau)
            P = abs(theta[1, 0] ** 2 * e4 + theta[1, 1] ** 2 * e5) ** 2
            Pb = abs(mp.conj(theta[1, 0] ** 2) * e4 + mp.conj(theta[1, 1] ** 2) * e5) ** 2
            P_lnc = abs(abs(theta[1, 0]) ** 2 * e4 + abs(theta[1, 1]) ** 2 * e5) ** 2
            # Normalized asymmetry at dM*tau = 1 weighted by (P+Pb)/(P+Pb+2 P_lnc)
            f_lnv = (P + Pb) / (P + Pb + 2 * P_lnc)
            A_lnv = (P - Pb) / (P + Pb)
            snr2_proxy = N_det_proxy * f_lnv * A_lnv ** 2
            snr_scaling.append({
                "ordering": ord_, "im_w": float(y_val), "U2": float(U2),
                "snr2_proxy": float(snr2_proxy),
            })
    results["snr_scaling_check"] = snr_scaling

    DATA.mkdir(exist_ok=True)
    with open(DATA / "audit_algebra.json", "w") as f:
        json.dump(results, f, indent=2)

    print("=== 60-DIGIT MPMATH AUDIT SUMMARY ===")
    for k, v in results["checks"].items():
        if k != "mbar_bb_checks":
            print(f"  {k}: {v}")
    print("\n--- 0nu beta beta Eq. (5.4) & (C.1)-(C.5) sign & degeneracy check ---")
    for row in bb_checks:
        print(
            f"  {row['ordering']} M={row['Mbar_GeV']} GeV mu={row['mu']}: "
            f"C1/C2={row['mbb_rel_err_C1C2']:.2e} "
            f"Eq54(-)= {row['Eq54_minus_sign_rel_diff']:.2e} "
            f"Eq54(+)= {row['Eq54_plus_sign_rel_diff']:.2e} "
            f"deg={row['deg_rel_diff']:.2e} "
            f"(x={row['x_rad']:.3f} vs x_deg={row['x_deg_rad']:.3f}) "
            f"A'/A0={row['Ap_over_A0']:.4f}"
        )
    print("\n--- Oscillation A_mumu^LNV(tau=1/dM) exact vs leading ---")
    for row in osc_table:
        print(
            f"  {row['ordering']} Im w={row['im_w']}: exact={row['A_mumu_LNV_exact']:+.6e} "
            f"lead={row['A_mumu_LNV_lead']:+.6e} rel_diff={row['rel_diff']:.3e} (e^-2y={row['exp_minus_2y']:.3e})"
        )
    print("\n--- Long-lived SNR^2 invariance in U^2 (M=14 GeV) ---")
    for row in snr_scaling:
        print(f"  {row['ordering']} Im w={row['im_w']} U2={row['U2']:.3e} SNR2_proxy={row['snr2_proxy']:.6e}")
    print("\n--- Breit-Wigner A_CP^LNV (M=20 GeV, Im w=3.0) ---")
    for row in bw_table:
        if row["channel"] == "ee" and row["kappa_dM_over_Gam"] in (1e-4, 1e-2, 1.0, 10.0):
            print(
                f"  {row['ordering']} ee kappa={row['kappa_dM_over_Gam']:.0e}: "
                f"A_CP={row['A_CP_LNV']:+.4e} (lead={row['A_CP_lead']:+.4e}) "
                f"rate/incoh={row['rate_over_incoh']:.3e} SNR2/evt={row['SNR2_per_incoh_event']:.3e}"
            )


if __name__ == "__main__":
    run_audit()
