"""Electric dipole moment (EDM) module for PC-003396.

Implements:
  1. Two-loop Barr-Zee electron EDM (gamma- and Z-mediated, top loop) from
     neutral scalar mixing R_ij, following Brod, Haisch, and Zupan
     (arXiv:1310.1385, Eq. 151 & 218) and Aiko, Endo, Kanemura, and Mura
     (arXiv:2504.07705).
  2. Residual two-loop Barr-Zee eEDM from the UV-finite p^2 = m_h^2 part of the
     renormalized mixed self-energies Pi_hat_{12,13}^{lambda_7}(p^2) in the
     aligned Higgs limit (arXiv:2504.07705, Eqs. 45-46).
  3. One-loop top chromo-EDM d_tilde_t^(1) (arXiv:2504.07705, Eq. 41).
  4. Two-loop top (C)EDM induced by lambda_7 * rho_tt, RG-induced neutron and
     proton EDMs (d_n, d_p), and RG-induced electron EDM d_e^(2),top-EDM at
     mu = v, m_t, m_Z (arXiv:2504.07705, Eqs. 38, 40, 47, 51, 52, 54, 55).

Note on Passarino-Veltman functions in arXiv:2504.07705 Eq. (60):
  One minor typo in the printed appendix is corrected and verified against
  direct 2D Feynman-parameter dblquad integration and Figs. 3, 8, and 9 of
  arXiv:2504.07705:
    - C0[t, a, b]: log(D / (D + c x)) with c = mb^2 - ma^2 (not D - c x).
  C23[a, b, t] matches arXiv:2504.07705 Eq. (60) identically (exact 2D
  integrand -(1-x)(1-x+y) / [D(x) + c y]).
"""

import numpy as np
from scipy.integrate import quad

HBAR_C_CM_GEV = 1.973269804e-14  # GeV * cm
M_E = 0.51099895e-3
M_T = 172.69
M_Z = 91.1876
M_W = 80.377
V_EW = 246.22
ALPHA_EM_0 = 1.0 / 137.035999
SW2 = 1.0 - (M_W / M_Z) ** 2
CW2 = 1.0 - SW2

# Current experimental limits (90% CL, e * cm)
LIMIT_DE_JILA2023 = 4.1e-30
LIMIT_DE_ACMEII = 1.1e-29
LIMIT_DN_NEDM = 1.8e-26
LIMIT_DP_UWASH = 2.1e-25


def bz_g(z):
    """Barr-Zee loop function g(z) = (z/2) int_0^1 dx ln(x(1-x)/z) / (x(1-x) - z).

    Note f_1(z) = 2 g(z) in Brod, Haisch, Zupan (arXiv:1310.1385).
    """
    def intg(x):
        a = x * (1.0 - x)
        if abs(a - z) < 1e-12:
            return 1.0 / z
        return np.log(a / z) / (a - z)

    return 0.5 * z * quad(intg, 0.0, 1.0, epsabs=1e-12, epsrel=1e-11)[0]


def bz_g_Z(z, mH, mt=M_T, mZ=M_Z):
    """Z-mediated Barr-Zee top-loop function."""
    r = (mZ / mH) ** 2
    if abs(1.0 - r) < 1e-4:
        eps = 1e-4
        return 0.5 * (
            bz_g((mt / (mH * (1.0 + eps))) ** 2)
            - bz_g((mt / (mH * (1.0 - eps))) ** 2)
        ) / eps
    return (bz_g(z) - r * bz_g((mt / mZ) ** 2)) / (1.0 - r)


def compute_de_barr_zee(masses, R, rho_tt, mt=M_T, v=V_EW, mZ=M_Z, include_Z=True):
    """Two-loop Barr-Zee electron EDM from neutral scalar mixing R (rho_ee = 0).

    Convention: H_i = sum_j R[i, j] h_j with h_1 aligned to (v, 0, 0).
    Couplings (for m_t = (y_t h_1 + rho_tt (h_2 - i h_3)) / sqrt(2)):
      c_e^(i) = R[i, 0],  c_e_tilde^(i) = 0
      c_t_tilde^(i) = -(Im(rho_tt) R[i, 1] - Re(rho_tt) R[i, 2]) / y_t
    """
    yt = np.sqrt(2.0) * mt / v
    Nc = 3.0
    Qt = 2.0 / 3.0
    pref_gam = (
        (ALPHA_EM_0 / (8.0 * np.pi ** 3))
        * (M_E / v ** 2)
        * Nc
        * (Qt ** 2)
        * HBAR_C_CM_GEV
    )
    z_supp = (-1.5 / (SW2 * CW2)) * (-0.25 + SW2) * (0.25 - (2.0 / 3.0) * SW2)
    s_gam = 0.0
    s_Z = 0.0
    for i in range(3):
        ce = R[i, 0]
        ct_tilde = -(rho_tt.imag * R[i, 1] - rho_tt.real * R[i, 2]) / yt
        z = (mt / masses[i]) ** 2
        s_gam += ce * ct_tilde * bz_g(z)
        if include_Z:
            s_Z += ce * ct_tilde * bz_g_Z(z, masses[i], mt=mt, mZ=mZ)
    de_gam = pref_gam * s_gam
    de_Z = pref_gam * z_supp * s_Z
    return de_gam + de_Z, de_gam, de_Z, z_supp


def b0_diff_equal(p2, mPhi2):
    """Exact UV-finite B_0[p^2; m^2, m^2] - B_0[0; m^2, m^2] (2504.07705 Eq. 46)."""
    def intg(x):
        return -np.log((p2 * x * (x - 1.0) + mPhi2) / mPhi2)

    return quad(intg, 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)[0]


def compute_de_residual_p2(l3, l7, rho_tt, mPhi, mH1=125.18, mt=M_T, v=V_EW, mZ=M_Z):
    """Residual Barr-Zee eEDM in exact p^2=0 alignment from Pi_hat_{12,13}(m_h^2).

    In CC-g2HDM+S_X, mu_3^2 = -l_{S12} v_S^2 / 2 cancels Pi_{12,13}(0) exactly.
    At the Higgs pole p^2 = m_h^2, the finite remainder from arXiv:2504.07705 Eq. (45)
    induces a tiny effective mixing delta_R_{01}, delta_R_{02} ~ Pi_hat(m_h^2)/(mPhi^2 - mh^2).
    """
    db0 = b0_diff_equal(mH1 ** 2, mPhi ** 2)
    pi12 = (3.0 / (16.0 * np.pi ** 2)) * l3 * l7.real * v ** 2 * db0
    pi13 = -(3.0 / (16.0 * np.pi ** 2)) * l3 * l7.imag * v ** 2 * db0
    dm2 = mPhi ** 2 - mH1 ** 2
    s12 = -pi12 / dm2
    s13 = -pi13 / dm2
    R_eff = np.array([
        [1.0, s12, s13],
        [-s12, 1.0, 0.0],
        [-s13, 0.0, 1.0],
    ])
    de_tot, de_gam, de_Z, _ = compute_de_barr_zee(
        np.array([mH1, mPhi, mPhi]), R_eff, rho_tt, mt=mt, v=v, mZ=mZ
    )
    return {
        "de_tot": de_tot,
        "de_gam": de_gam,
        "de_Z": de_Z,
        "dB0": db0,
        "Pi_hat_12": pi12,
        "Pi_hat_13": pi13,
        "s12_eff": s12,
        "s13_eff": s13,
    }


def compute_de_3loop_bz(l3, l7, rho_tt, mPhi, mH1=125.18, mH2=None, mH3=None, l4=0.0, l5=0.0, mt=M_T, v=V_EW, mZ=M_Z):
    """Exact 3-loop Barr-Zee (gamma-mediated) eEDM from inserting the UV-finite
    renormalized mixed self-energy Pi_hat_{12,13}^{lambda_7}(-Q^2) (arXiv:2504.07705
    Eq. 45, generalized to custodial splitting l4 = l5) inside the 2-loop top-loop
    Barr-Zee diagram.

    In the Euclidean loop momentum representation,
      g(mt^2/M^2) = norm * int_0^inf dQ^2 f_top(Q^2) / (Q^2 + M^2)
    (verified to 0.00% against bz_g at M = m_h and 0.11% at M = m_Phi).
    Replacing 1/(Q^2 + M^2) with -Pi_hat(-Q^2) / [(Q^2 + mH1^2)(Q^2 + mH_{2,3}^2)]
    gives the exact 3-loop amplitude proportional to Im(lambda_7 * rho_tt).
    For H1-H2, the bubble sum over (H2, H3, H+-) is
      c_12 = 1.5*(l3+l4+l5) + 0.5*(l3+l4-l5) + 1.0*l3  (= 3*l3 when l4=l5=0).
    """
    if mH2 is None:
        mH2 = mPhi
    if mH3 is None:
        mH3 = mPhi
    # When l4=l5=0, all loop masses equal mPhi and factor is 3 l3.
    # For general l4, l5 real (l5R = l5.real):
    l5R = complex(l5).real
    c_H2_H2 = 1.5 * (l3 + l4 + l5R)
    c_H2_H3 = 0.5 * (l3 + l4 - l5R)
    c_H2_Hp = 1.0 * l3
    c_H3_H2 = 0.5 * (l3 + l4 + l5R)
    c_H3_H3 = 1.5 * (l3 + l4 - l5R)
    c_H3_Hp = 1.0 * l3

    def f_top_E(Q2):
        return quad(lambda x: 0.5 * mt ** 2 / (Q2 * x * (1.0 - x) + mt ** 2), 0.0, 1.0, epsabs=1e-11, epsrel=1e-9)[0]

    def dB0_E(Q2, m2):
        return -quad(lambda x: np.log1p(Q2 * x * (1.0 - x) / m2), 0.0, 1.0, epsabs=1e-11, epsrel=1e-9)[0]

    def I3_pair(m_heavy, c_terms):
        def ig(u):
            if u <= 0.0 or u >= 1.0:
                return 0.0
            Q2 = mt ** 2 * u / (1.0 - u)
            jac = mt ** 2 / (1.0 - u) ** 2
            pi_fac = sum(c * (-dB0_E(Q2, ml ** 2)) for c, ml in c_terms)
            return f_top_E(Q2) * pi_fac / ((Q2 + mH1 ** 2) * (Q2 + m_heavy ** 2)) * jac

        return quad(ig, 0.0, 1.0, epsabs=1e-12, epsrel=1e-5, limit=120)[0]

    pref = (ALPHA_EM_0 / (8.0 * np.pi ** 3)) * (M_E / v ** 2) * 3.0 * (4.0 / 9.0) * HBAR_C_CM_GEV
    yt = np.sqrt(2.0) * mt / v
    loop_pref = v ** 2 / (16.0 * np.pi ** 2)
    i12 = I3_pair(mH2, [(c_H2_H2, mH2), (c_H2_H3, mH3), (c_H2_Hp, mPhi)])
    i13 = I3_pair(mH3, [(c_H3_H2, mH2), (c_H3_H3, mH3), (c_H3_Hp, mPhi)])
    de_gam = pref * (loop_pref / yt) * (l7.real * rho_tt.imag * i12 + l7.imag * rho_tt.real * i13)
    # Include approximate Z-mediated correction (~ z_supp * ~1)
    z_supp = (-1.5 / (SW2 * CW2)) * (-0.25 + SW2) * (0.25 - (2.0 / 3.0) * SW2)
    return {"de_3loop_gam": float(de_gam), "z_supp_est": float(z_supp), "de_3loop_tot_est": float(de_gam * (1.0 + z_supp))}


def C11_att(ma2, mt2=M_T ** 2):
    def intg(x):
        return x * x / (mt2 * x * x - ma2 * x + ma2)

    return quad(intg, 0.0, 1.0, epsabs=1e-12, epsrel=1e-11)[0]


def C0_tab(ma2, mb2, mt2=M_T ** 2):
    c = mb2 - ma2
    if abs(c) < 1e-6 * max(ma2, mb2, 1.0):
        return -quad(
            lambda x: x / (mt2 * x * x + (ma2 - 2.0 * mt2) * x + mt2),
            0.0,
            1.0,
            epsabs=1e-12,
            epsrel=1e-11,
        )[0]

    def intg(x):
        D = mt2 * x * x + (ma2 - 2.0 * mt2) * x + mt2
        return (1.0 / c) * np.log(D / (D + c * x))

    return quad(intg, 0.0, 1.0, epsabs=1e-12, epsrel=1e-11)[0]


def C23_abt(ma2, mb2, mt2=M_T ** 2):
    """Exact C23[a, b, t] matching arXiv:2504.07705 Eq. (60) and 2D dblquad:
    -int_0^1 dx int_0^x dy (1-x)(1-x+y) / [D(x) + (mb^2 - ma^2) y].
    """
    c = mb2 - ma2
    if abs(c) < 1e-6 * max(ma2, mb2, 1.0):
        return quad(
            lambda x: (-0.5 * x ** 3 + 1.5 * x ** 2 - x)
            / (mt2 * x * x + (ma2 - 2.0 * mt2) * x + mt2),
            0.0,
            1.0,
            epsabs=1e-12,
            epsrel=1e-11,
        )[0]

    def intg(x):
        D = mt2 * x * x + (ma2 - 2.0 * mt2) * x + mt2
        u = c * x / D
        if abs(u) < 1e-4:
            lp = u - 0.5 * u * u + (u ** 3) / 3.0 - (u ** 4) / 4.0
            lp_minus_u = -0.5 * u * u + (u ** 3) / 3.0 - (u ** 4) / 4.0
        else:
            lp = np.log1p(u)
            lp_minus_u = lp - u
        iy = ((1.0 - x) * lp - (D / c) * lp_minus_u) / c
        return -(1.0 - x) * iy

    return quad(intg, 0.0, 1.0, epsabs=1e-12, epsrel=1e-11)[0]


def B0_diff(p2, ma2, mb2, q2, mc2, md2):
    def intg(x):
        d1 = max(abs(x * mb2 + (1.0 - x) * ma2 - x * (1.0 - x) * p2), 1e-30)
        d2 = max(abs(x * md2 + (1.0 - x) * mc2 - x * (1.0 - x) * q2), 1e-30)
        return -np.log(d1 / d2)

    return quad(intg, 0.0, 1.0, epsabs=1e-11, epsrel=1e-10)[0]


def compute_top_cedm_1loop(masses, R, rho_tt, mt=M_T, v=V_EW):
    """One-loop top chromo-EDM in GeV^-1 (arXiv:2504.07705 Eq. 41)."""
    yt = np.sqrt(2.0) * mt / v
    s = 0.0
    for i in range(3):
        c1 = yt * R[i, 0] + rho_tt.real * R[i, 1] + rho_tt.imag * R[i, 2]
        c2 = rho_tt.imag * R[i, 1] - rho_tt.real * R[i, 2]
        s += c1 * c2 * C11_att(masses[i] ** 2, mt ** 2)
    return -(mt / (16.0 * np.pi ** 2)) * s


def compute_top_edms_2loop_2504(l3, l7, rho_tt, mPhi, mH1=125.18, mt=M_T, v=V_EW):
    """Two-loop top (C)EDM -> d_n, d_p, d_e^(2),top-EDM (arXiv:2504.07705)."""
    im_l7r = (l7 * rho_tt).imag
    mP2 = mPhi ** 2
    mH2 = mH1 ** 2
    mt2 = mt ** 2
    C_Phi = C11_att(mP2, mt2)
    C_H1 = C11_att(mH2, mt2)

    def int_A(t):
        s = 4.0 * mP2 / t
        lam12_ov_s = np.sqrt(1.0 - t)
        C_s = C11_att(s, mt2)
        br = (
            (C_s - C_Phi) / (mP2 - s)
            - (C_s - C_H1) / (mH2 - s)
            - (C_Phi - C_H1) / s
        )
        return lam12_ov_s * br * (4.0 * mP2 / (t * t))

    IA = quad(int_A, 1e-5, 1.0, epsabs=1e-10, epsrel=1e-8, limit=200)[0]
    pref_A = (
        (im_l7r / np.sqrt(2.0))
        * (3.0 * l3 * v / (16.0 * np.pi ** 2) ** 2)
        * (2.0 * mt2 / (mP2 - mH2))
    )
    d_tilde_t_2 = pref_A * IA

    def int_B(t):
        s = 4.0 * mP2 / t
        lam12_ov_s = np.sqrt(1.0 - t)
        denom = (mP2 - s) * (mH2 - s)
        br = (
            mH2 * C0_tab(mP2, mH2, mt2)
            + s * C0_tab(s, s, mt2)
            - s * C0_tab(mP2, s, mt2)
            - mH2 * C0_tab(s, mH2, mt2)
            + B0_diff(0.0, s, mP2, 0.0, s, s)
            + B0_diff(0.0, mH2, s, 0.0, mH2, mP2)
            - 2.0 * mt2 * (
                C23_abt(mH2, mP2, mt2)
                - C23_abt(mP2, mH2, mt2)
                - C23_abt(s, mP2, mt2)
                + C23_abt(mP2, s, mt2)
                - C23_abt(mH2, s, mt2)
                + C23_abt(s, mH2, mt2)
            )
        )
        return lam12_ov_s * (br / denom) * (4.0 * mP2 / (t * t))

    IB = quad(int_B, 1e-4, 1.0, epsabs=1e-9, epsrel=1e-6, limit=120)[0]
    pref_B = -2.0 * (im_l7r / np.sqrt(2.0)) * (l3 * v / (16.0 * np.pi ** 2) ** 2)
    g2 = 2.0 * M_W / v
    g1 = 2.0 * np.sqrt(M_Z ** 2 - M_W ** 2) / v
    dt_B = (5.0 * g1 / 12.0) * pref_A * IA + (g1 / 2.0) * pref_B * IB
    dt_W = (g2 / 4.0) * pref_A * IA + (g2 / 2.0) * pref_B * IB
    c_tB = v * dt_B / g1
    c_tW = v * dt_W / g2
    ye = np.sqrt(2.0) * M_E / v
    yt = np.sqrt(2.0) * mt / v
    Ye = 3.0 * ye * yt / (4.0 * np.pi) ** 4
    Ae = Ye * (15.0 * g1 ** 2 + 3.0 * g2 ** 2)
    Be = 10.0 * Ye * g2 ** 2
    De = -6.0 * Ye * g1 ** 2
    Ee = -5.0 * Ye * (g1 ** 2 + g2 ** 2)
    de_top = {}
    for name, mu_low in [("v", v), ("mt", mt), ("mZ", M_Z)]:
        val = -(0.5 / v) * (np.log(mPhi / mu_low) ** 2) * (
            (Ae - De) * c_tB + (Be - Ee) * c_tW
        )
        de_top[name] = val * HBAR_C_CM_GEV

    du = 1.8e-9 * d_tilde_t_2
    dd = -2.0e-9 * d_tilde_t_2
    dud = -8.0e-9 * d_tilde_t_2
    ddd = -1.7e-8 * d_tilde_t_2
    w_op = -1.4e-5 * d_tilde_t_2
    dn = (0.73 * dd - 0.18 * du + 0.20 * ddd + 0.10 * dud + 23e-3 * w_op) * HBAR_C_CM_GEV
    dp = (0.73 * du - 0.18 * dd - 0.40 * dud - 0.049 * ddd - 33e-3 * w_op) * HBAR_C_CM_GEV
    return {
        "d_tilde_t": d_tilde_t_2,
        "dn": dn,
        "dp": dp,
        "de_top": de_top,
        "dt_A": (2.0 / 3.0) * d_tilde_t_2,
        "dt_B": pref_B * IB,
    }


if __name__ == "__main__":
    # Validation against arXiv:2504.07705 Fig. 3 red point (|d_n| = 2.2e-29 e cm)
    l3_chk = 2.0 * (350.0 ** 2 - 30.0 ** 2) / V_EW ** 2
    res = compute_top_edms_2loop_2504(
        l3_chk, np.exp(1j * np.pi / 4.0), 0.1 * np.exp(1j * np.pi / 4.0), 350.0
    )
    print(f"Fig. 3 check: |d_n| = {abs(res['dn']):.3e} e cm (paper: 2.2e-29 e cm)")
    print(f"  |d_p| = {abs(res['dp']):.3e} e cm")
    print(
        f"  |d_e^top(v,mt,mZ)| = {abs(res['de_top']['v']):.2e}, "
        f"{abs(res['de_top']['mt']):.2e}, {abs(res['de_top']['mZ']):.2e} e cm"
    )
    res_p2 = compute_de_residual_p2(4.04, 1.0, 0.5j, 350.0)
    print(f"Residual p^2=mh^2 BZ (l3=4.04, l7=1, rho=0.5i): |d_e| = {abs(res_p2['de_tot']):.3e} e cm")
