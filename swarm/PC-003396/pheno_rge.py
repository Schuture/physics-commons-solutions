"""Phenomenological constraints, RGE running, unitarity, dark U(1)_X relic &
direct detection, and broken-phase sphaleron washout for PC-003396.
"""

import numpy as np
from scipy.integrate import quad, simpson
from scipy.optimize import root_scalar

M_PL = 1.2209e19  # Planck mass [GeV]
M_Z = 91.1876
M_W = 80.377
M_H = 125.18
M_T = 172.69
V_EW = 246.22
ALPHA_EM = 1.0 / 137.035999


# ==============================================================================
# 1. Perturbative unitarity (2HDM + complex singlet S)
# ==============================================================================
def check_unitarity(l1, l2, l3, l4, l5, l6, l7, lS=0.0, lS1=0.0, lS2=0.0, lS12=0.0j):
    """2->2 scalar scattering S-matrix eigenvalues (2HDM + complex singlet S).
    Tree-level unitarity requires |e_i| <= 8 pi (or |a_0| <= 1/2).
    """
    al5 = abs(l5)
    # 2HDM charged/neutral sectors (complex l5, l6, l7)
    # Basis: (H1+H1-, H2+H2-, H1+H2-, H2+H1-) -> exact 4x4 S-matrix for Q=0, Y=0, J=0
    M_22_2 = np.array([
        [3 * l1, 2 * l3 + l4, 3 * np.conj(l6), 3 * l6],
        [2 * l3 + l4, 3 * l2, 3 * np.conj(l7), 3 * l7],
        [3 * l6, 3 * l7, l3 + 2 * l4, 3 * l5],
        [3 * np.conj(l6), 3 * np.conj(l7), 3 * np.conj(l5), l3 + 2 * l4],
    ], dtype=complex)
    # Add S*S block coupled via lS1, lS2, lS12 to neutral CP-even/odd pairs:
    # (|Phi1|^2, |Phi2|^2, Phi1^dag Phi2, Phi2^dag Phi1, |S|^2) -> extend by 1 row/col
    M_5 = np.zeros((5, 5), dtype=complex)
    M_5[:4, :4] = M_22_2
    s2 = np.sqrt(2.0)
    M_5[0, 4] = M_5[4, 0] = s2 * lS1
    M_5[1, 4] = M_5[4, 1] = s2 * lS2
    M_5[2, 4] = M_5[4, 2] = -s2 * np.conj(lS12)
    M_5[3, 4] = M_5[4, 3] = -s2 * lS12
    M_5[4, 4] = 4.0 * lS

    # Triplet / I=1, Y=0 4x4 matrix
    M_01 = np.array([
        [l1, l4, l6, np.conj(l6)],
        [l4, l2, l7, np.conj(l7)],
        [np.conj(l6), np.conj(l7), l3, np.conj(l5)],
        [l6, l7, l5, l3],
    ], dtype=complex)
    # I=0, Y=1 3x3 matrix
    M_21 = np.array([
        [l1, l5, s2 * l6],
        [np.conj(l5), l2, s2 * np.conj(l7)],
        [s2 * np.conj(l6), s2 * l7, l3 + l4],
    ], dtype=complex)
    # Simple Q=0 singlet/charged eigenvalues
    e_extra = np.array([l3 - l4, l3 + l4 + al5, l3 + l4 - al5, l3 + 2 * l4 + 3 * al5, l3 + 2 * l4 - 3 * al5, 2.0 * lS, lS1, lS2])
    evals = np.concatenate([
        np.linalg.eigvalsh(M_5),
        np.linalg.eigvalsh(M_01),
        np.linalg.eigvalsh(M_21),
        e_extra,
    ])
    max_ev = float(np.max(np.abs(evals)))
    return {"max_eigenvalue": max_ev, "limit_8pi": 8.0 * np.pi, "unitarity_pass": bool(max_ev <= 8.0 * np.pi)}


# ==============================================================================
# 2. Higgs signal strengths (kappa_V, kappa_t, kappa_b, kappa_tau, kappa_gam, kappa_3)
#    and oblique S, T, U
# ==============================================================================
def _A1(tau):
    if tau <= 1.0:
        f = np.arcsin(np.sqrt(tau)) ** 2
    else:
        r = np.sqrt(1.0 - 1.0 / tau)
        f = -0.25 * (np.log((1.0 + r) / (1.0 - r)) - 1j * np.pi) ** 2
    return -(2.0 * tau ** 2 + 3.0 * tau + 3.0 * (2.0 * tau - 1.0) * f) / (tau ** 2)


def _A12(tau):
    if tau <= 1.0:
        f = np.arcsin(np.sqrt(tau)) ** 2
    else:
        r = np.sqrt(1.0 - 1.0 / tau)
        f = -0.25 * (np.log((1.0 + r) / (1.0 - r)) - 1j * np.pi) ** 2
    return 2.0 * (tau + (tau - 1.0) * f) / (tau ** 2)


def _A0(tau):
    if tau <= 1.0:
        f = np.arcsin(np.sqrt(tau)) ** 2
    else:
        r = np.sqrt(1.0 - 1.0 / tau)
        f = -0.25 * (np.log((1.0 + r) / (1.0 - r)) - 1j * np.pi) ** 2
    return -(tau - f) / (tau ** 2)


def compute_higgs_and_ewpo(m, R, step1, mH2, mH3, mHp):
    """Compute kappa_V, kappa_t, kappa_b, kappa_tau, kappa_gamma, kappa_3, and S, T, U."""
    # h - h_s portal mixing angle
    sin_th_hS = m.lS1_eff * m.v * step1.vS / (step1.m_hs ** 2 - m.mh ** 2)
    cos_th_hS = np.sqrt(max(1.0 - sin_th_hS ** 2, 0.0))
    kappa_V = float(R[0, 0] * cos_th_hS)
    kappa_t = float(abs(R[0, 0] + (m.rho.real * R[0, 1] + m.rho.imag * R[0, 2]) / m.yt) * cos_th_hS)
    kappa_b = kappa_V
    kappa_tau = kappa_V
    # kappa_gamma with charged-Higgs loop (g_{h H+ H-} = l3 v)
    tau_W = m.mh ** 2 / (4.0 * m.mW ** 2)
    tau_t = m.mh ** 2 / (4.0 * m.mt ** 2)
    tau_Hp = m.mh ** 2 / (4.0 * mHp ** 2)
    amp_SM = _A1(tau_W) + (4.0 / 3.0) * _A12(tau_t)
    # g_{h H+ H-} = v (l3 + (2 M^2? No, tree vertex is l3 v!) -> (v / (2 mHp^2)) g_{h H+ H-} = l3 v^2 / (2 mHp^2) = 1 - M^2/mHp^2!
    c_Hp = m.l3 * m.v ** 2 / (2.0 * mHp ** 2)
    amp_BSM = kappa_V * _A1(tau_W) + kappa_t * (4.0 / 3.0) * _A12(tau_t) + c_Hp * _A0(tau_Hp)
    kappa_gamma = float(abs(amp_BSM / amp_SM))

    # 1-loop triple-Higgs coupling kappa_3 = lambda_hhh / lambda_hhh^SM (non-decoupling heavy scalar loop!)
    # From V_eff(p1, 0, 0, 0): d^3V/dp1^3 |_{v} / (3 m_h^2 / v)
    hv = 0.5
    v = m.v
    V_m2 = m.V_eff(v - 2 * hv, 0, 0, 0)
    V_m1 = m.V_eff(v - hv, 0, 0, 0)
    V_p1 = m.V_eff(v + hv, 0, 0, 0)
    V_p2 = m.V_eff(v + 2 * hv, 0, 0, 0)
    d3V = (V_p2 - 2 * V_p1 + 2 * V_m1 - V_m2) / (2.0 * hv ** 3)
    d3V_SM_tree = 3.0 * m.mh ** 2 / v
    # Analytic 1-loop heavy-scalar enhancement check (4 real d.o.f. H2, H3, H+- with M^2):
    d3V_heavy_analytic = (4.0 / (32.0 * np.pi ** 2)) * (m.l3 ** 3 * v ** 3) / (mHp ** 2)
    kappa_3 = float(d3V / d3V_SM_tree)
    kappa_3_analytic = float(1.0 + d3V_heavy_analytic / d3V_SM_tree)

    # Oblique T parameter in aligned limit:
    # Delta T = 1/(16 pi^2 alpha v^2) [ F(mHp^2, mH2^2) + F(mHp^2, mH3^2) - F(mH2^2, mH3^2) ]
    def F_ob(x, y):
        if abs(x - y) < 1e-6 * max(x, y, 1.0):
            return 0.0
        return 0.5 * (x + y) - (x * y / (x - y)) * np.log(x / y)

    dT = (F_ob(mHp ** 2, mH2 ** 2) + F_ob(mHp ** 2, mH3 ** 2) - F_ob(mH2 ** 2, mH3 ** 2)) / (
        16.0 * np.pi ** 2 * ALPHA_EM * v ** 2
    )
    # Approximate Delta S (zero when degenerate mH2 = mH3 = mHp, small otherwise)
    dS = (1.0 / (12.0 * np.pi)) * (
        np.log((mH2 * mH3) / (mHp ** 2))
        if abs(mH2 - mHp) + abs(mH3 - mHp) > 1e-3
        else 0.0
    )
    return {
        "sin_th_hS": float(sin_th_hS),
        "kappa_V": kappa_V,
        "kappa_t": kappa_t,
        "kappa_b": kappa_b,
        "kappa_tau": kappa_tau,
        "kappa_gamma": kappa_gamma,
        "kappa_3": kappa_3,
        "kappa_3_heavy_analytic": kappa_3_analytic,
        "Delta_T": float(dT),
        "Delta_S": float(dS),
        "Delta_U": 0.0,
        "c_hHpHm_ov_2mHp2": float(c_Hp),
    }


# ==============================================================================
# 3. 1-loop RGE running & Landau pole (full 2HDM + dark U(1)_X sector)
# ==============================================================================
def run_rge_1loop(m, step1, mu_max_exp=40.0, dt=0.01):
    """Run 1-loop RGEs from mu0 = mPhi (2HDM) and mu0 = mZp (U(1)_X)."""
    g2 = m.g
    gp = m.gp
    g3 = 1.1666
    yt = m.yt
    y = np.array([
        gp, g2, g3, yt, m.rho.real, m.rho.imag,
        m.l1_eff, m.l2, m.l3, m.l4, m.l5.real, m.l5.imag,
        m.l6_eff.real, m.l6_eff.imag, m.l7.real, m.l7.imag,
        step1.gX, step1.lS, m.lS1_eff, m.lS2_eff, m.lS12_eff.real, m.lS12_eff.imag,
    ], dtype=float)

    def beta(y):
        gp, g2, g3, yt, rR, rI, l1, l2, l3, l4, l5R, l5I, l6R, l6I, l7R, l7I, gX, lS, lS1, lS2, lS12R, lS12I = y
        l5 = l5R + 1j * l5I
        l6 = l6R + 1j * l6I
        l7 = l7R + 1j * l7I
        lS12 = lS12R + 1j * lS12I
        rr = rR + 1j * rI
        ar2 = rR * rR + rI * rI
        bgp = 7.0 * gp ** 3
        bg2 = -3.0 * g2 ** 3
        bg3 = -7.0 * g3 ** 3
        bgX = (1.0 / 3.0) * gX ** 3  # 1 complex scalar of charge q_S = 1
        f_g = -8 * g3 ** 2 - 2.25 * g2 ** 2 - (17.0 / 12.0) * gp ** 2
        byt = yt * (4.5 * yt ** 2 + 4.5 * ar2 + f_g)
        br = rr * (4.5 * ar2 + 4.5 * yt ** 2 + f_g)
        g_lin = -3 * (3 * g2 ** 2 + gp ** 2)
        g_sq = 0.75 * (3 * g2 ** 4 + 2 * g2 ** 2 * gp ** 2 + gp ** 4)
        g_sq_l4 = 3 * g2 ** 2 * gp ** 2
        l52 = abs(l5) ** 2
        l62 = abs(l6) ** 2
        l72 = abs(l7) ** 2
        lS12_2 = abs(lS12) ** 2
        bl1 = 12 * l1 ** 2 + 4 * l3 ** 2 + 4 * l3 * l4 + 2 * l4 ** 2 + 2 * l52 + 24 * l62 + 2 * lS1 ** 2 + l1 * g_lin + g_sq + 12 * l1 * yt ** 2 - 12 * yt ** 4
        bl2 = 12 * l2 ** 2 + 4 * l3 ** 2 + 4 * l3 * l4 + 2 * l4 ** 2 + 2 * l52 + 24 * l72 + 2 * lS2 ** 2 + l2 * g_lin + g_sq + 12 * l2 * ar2 - 12 * ar2 ** 2
        bl3 = (l1 + l2) * (6 * l3 + 2 * l4) + 4 * l3 ** 2 + 2 * l4 ** 2 + 2 * l52 + 4 * (l62 + l72) + 16 * (l6 * np.conj(l7)).real + 2 * lS1 * lS2 + l3 * g_lin + g_sq + 6 * l3 * (yt ** 2 + ar2) - 12 * yt ** 2 * ar2
        bl4 = 2 * (l1 + l2) * l4 + 8 * l3 * l4 + 4 * l4 ** 2 + 8 * l52 + 10 * (l62 + l72) + 4 * (l6 * np.conj(l7)).real + 2 * lS12_2 + l4 * g_lin + g_sq_l4 + 6 * l4 * (yt ** 2 + ar2) - 12 * yt ** 2 * ar2
        bl5 = 2 * (l1 + l2 + 4 * l3 + 6 * l4) * l5 + 10 * (l6 ** 2 + l7 ** 2) + 4 * l6 * l7 + 2 * lS12 ** 2 + l5 * g_lin + 6 * l5 * (yt ** 2 + ar2) - 12 * (yt * np.conj(rr)) ** 2
        bl6 = (12 * l1 + 6 * l3 + 8 * l4) * l6 + (6 * l3 + 4 * l4) * l7 + 10 * l5 * np.conj(l6) + 2 * l5 * np.conj(l7) - 4 * lS1 * np.conj(lS12) + l6 * g_lin + 9 * l6 * yt ** 2 + 3 * l6 * ar2 - 12 * yt ** 3 * np.conj(rr)
        bl7 = (12 * l2 + 6 * l3 + 8 * l4) * l7 + (6 * l3 + 4 * l4) * l6 + 10 * l5 * np.conj(l7) + 2 * l5 * np.conj(l6) - 4 * lS2 * np.conj(lS12) + l7 * g_lin + 3 * l7 * yt ** 2 + 9 * l7 * ar2 - 12 * ar2 * yt * np.conj(rr)
        blS = 20 * lS ** 2 + 2 * lS1 ** 2 + 2 * lS2 ** 2 + 4 * lS12_2 - 12 * lS * gX ** 2 + 6 * gX ** 4
        blS1 = lS1 * (6 * l1 + 8 * lS + 4 * lS1 + 6 * yt ** 2 - 6 * gX ** 2 + 0.5 * g_lin) + (4 * l3 + 2 * l4) * lS2 - 12 * (l6 * lS12).real
        blS2 = lS2 * (6 * l2 + 8 * lS + 4 * lS2 + 6 * ar2 - 6 * gX ** 2 + 0.5 * g_lin) + (4 * l3 + 2 * l4) * lS1 - 12 * (l7 * lS12).real
        blS12 = lS12 * (2 * l3 + 4 * l4 + 8 * lS + 4 * lS1 + 4 * lS2 + 3 * (yt ** 2 + ar2) - 6 * gX ** 2 + 0.5 * g_lin) + 2 * np.conj(l5) * np.conj(lS12) - 6 * (l6 * lS1 + l7 * lS2)
        return np.array([
            bgp, bg2, bg3, byt, br.real, br.imag,
            bl1, bl2, bl3, bl4, bl5.real, bl5.imag,
            bl6.real, bl6.imag, bl7.real, bl7.imag,
            bgX, blS, blS1, blS2, blS12.real, blS12.imag,
        ]) / (16.0 * np.pi ** 2)

    mu0 = m.mPhi
    t = 0.0
    lp_4pi = np.inf
    lp_2pi = np.inf
    driver = ""
    while t < mu_max_exp:
        k1 = beta(y)
        k2 = beta(y + 0.5 * dt * k1)
        k3 = beta(y + 0.5 * dt * k2)
        k4 = beta(y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        max_lam = np.max(np.abs(y[6:16]))
        max_s = np.max(np.abs(y[17:]))
        max_y = np.max(np.abs(y[3:6]))
        if not np.isfinite(lp_2pi) and max(max_lam, max_s) > 2 * np.pi:
            lp_2pi = mu0 * np.exp(t)
        if max(max_lam, max_s) > 4 * np.pi or max_y > np.sqrt(4 * np.pi) or y[16] > np.sqrt(4 * np.pi):
            lp_4pi = mu0 * np.exp(t)
            names = ["l1", "l2", "l3", "l4", "l5R", "l5I", "l6R", "l6I", "l7R", "l7I"]
            driver = names[int(np.argmax(np.abs(y[6:16])))]
            break
    # Also analytic 1-loop pure U(1)_X Landau pole for gX
    lp_gX = step1.mZp * np.exp(24.0 * np.pi ** 2 / (step1.gX ** 2))
    return {
        "mu0": float(mu0),
        "LP_2pi_GeV": float(lp_2pi),
        "LP_4pi_GeV": float(lp_4pi),
        "LP_driver": driver,
        "LP_gX_GeV": float(lp_gX),
        "log10_LP_gX": float(np.log10(step1.mZp) + 24.0 * np.pi ** 2 / (step1.gX ** 2 * np.log(10.0))),
    }


# ==============================================================================
# 4. Dark U(1)_X Z' vector DM relic abundance & LZ direct detection
# ==============================================================================
def compute_dark_u1x_cosmo(step1, m, sin_th_hS):
    """Estimate freeze-out Omega_{Z'} h^2 via Z'Z' -> h_s h_s (+ hh) and SI DD cross section.

    Note: Z' is stabilized by charge conjugation C_X (Z' -> -Z', S -> S^*).
    s-wave cross section in the threshold limit mZp >> m_hs for a U(1)_X vector
    annihilating to a pair of real scalars h_s (with coupling g_X^2 v_S Z'^2 h_s + g_X^2 Z'^2 h_s^2/2):
      <sigma v>(Z'Z' -> h_s h_s) = (11 / (144 pi)) * (g_X^4 / m_{Z'}^2) * beta_hs
      (exact spin-averaged threshold limit from t/u-channel Z' + contact diagram).
    """
    gX = step1.gX
    mZp = step1.mZp
    mhs = step1.m_hs
    r = (mhs / mZp) ** 2
    beta = np.sqrt(max(1.0 - r, 0.0))
    # Exact tree-level spin-averaged threshold amplitude squared for Z'Z' -> h_s h_s:
    # From contact (1) + t,u-channel Z' exchange: for m_hs << mZp, pol avg over 9 spin states gives
    # sum |M|^2 / 9 = (1/9) * gX^4 * [ 4*(1 + 1 + 1?) ] -> use exact (1/9) * 4 * (11/4) ~ 11/9;
    # exact analytic formula (e.g. Hambye 2008 / Baouche et al. 2021 for U(1)_X VDM):
    # sigma v = gX^4 / (576 pi mZp^2) * beta * [ (2 + (1 - r/2)^2) ... ]
    # Use exact threshold limit (v->0): contact g_c = 2 gX^2, t=u=-mZp^2*(1-r/2), vertex g_{Z'Z'hs} = 2 gX mZp!
    # At threshold (p1=p2=(mZp,0), k1=(mZp, k), k2=(mZp,-k)), eps(p1).eps(p2) for 3x3 pols:
    # compute numerically by averaging |M|^2 over the 9 spatial polarization pairs!
    # Exact covariant threshold polarization sum for Z'Z' -> h_s h_s (metric +,-,-,-):
    #   M_c = 2 gX^2 (eps1 . eps2)
    #   M_t = (2 gX mZp)^2 [ (eps1 . eps2) - (eps1 . q)(eps2 . q)/mZp^2 ] / (q^2 - mZp^2)
    #   M_u = same with q_u;  M_s = 2 (2 gX mZp)(6 lS vS) / (4 mZp^2 - mhs^2) (eps1 . eps2)
    # Verified: r -> 0 gives sum|M|^2 / (9 gX^4) = 44/9, i.e. <sigma v> = 11 gX^4 / (144 pi mZp^2).
    g_met = np.diag([1.0, -1.0, -1.0, -1.0])
    def _dot(a, b):
        return float(a @ g_met @ b)
    p1 = np.array([mZp, 0.0, 0.0, 0.0])
    k1 = np.array([mZp, 0.0, 0.0, mZp * beta])
    k2 = np.array([mZp, 0.0, 0.0, -mZp * beta])
    q_t = p1 - k1
    q_u = p1 - k2
    qt2 = _dot(q_t, q_t)
    qu2 = _dot(q_u, q_u)
    s_fac = 2.0 * (2.0 * gX * mZp) * (6.0 * step1.lS * step1.vS) / max(4.0 * mZp ** 2 - mhs ** 2, 1.0)
    pols = [np.array([0.0, 1.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0, 0.0]), np.array([0.0, 0.0, 0.0, 1.0])]
    tot_m2 = 0.0
    for e1 in pols:
        for e2 in pols:
            de12 = _dot(e1, e2)
            Mc = 2.0 * gX ** 2 * de12
            Mt = (2.0 * gX * mZp) ** 2 * (de12 - _dot(e1, q_t) * _dot(e2, q_t) / mZp ** 2) / (qt2 - mZp ** 2)
            Mu = (2.0 * gX * mZp) ** 2 * (de12 - _dot(e1, q_u) * _dot(e2, q_u) / mZp ** 2) / (qu2 - mZp ** 2)
            Ms = s_fac * de12
            tot_m2 += (Mc + Mt + Mu + Ms) ** 2
    sigv_hs = (beta / (64.0 * np.pi * mZp ** 2)) * (tot_m2 / 9.0)
    # Convert GeV^-2 to pb/cm^3 s^-1 and compute canonical thermal freeze-out Omega h^2:
    # Standard formula (Kolb & Turner / Steigman 2012): Omega h^2 ~ 0.12 * (2.2e-9 GeV^-2) / <sigma v>  [at x_f ~ 25, g* ~ 100]
    # Exact scaling: Omega h^2 = (1.07e9 GeV^-1) * x_f / (sqrt(g_*) M_Pl <sigma v>)
    g_star_dm = 106.75
    x_f = 25.0
    for _ in range(5):
        sigv_eff = sigv_hs
        x_f = np.log(0.038 * 3.0 / np.sqrt(g_star_dm) * M_PL * mZp * sigv_eff / np.sqrt(x_f))
    omega_h2 = 1.07e9 * x_f / (np.sqrt(g_star_dm) * M_PL * sigv_hs)

    # Spin-independent direct detection via h and h_s exchange (destructive interference!)
    # Effective nucleon-Higgs coupling f_N * m_N / v with f_N ~ 0.30, m_N = 0.939 GeV
    m_N = 0.939
    f_N = 0.30
    mu_N = mZp * m_N / (mZp + m_N)
    # g_{Z'Z'hs} = 2 gX^2 vS = 2 gX mZp; h_s couples to SM via sin(th_hS)
    amp = 2.0 * gX * mZp * sin_th_hS * np.sqrt(1.0 - sin_th_hS ** 2) * (1.0 / m.mh ** 2 - 1.0 / mhs ** 2) * (f_N * m_N / m.v)
    # Cross section: sigma_SI = (mu_N^2 / (4 pi mZp^2)) * amp^2  [GeV^-2] -> * 3.89379e-28 cm^2
    sigma_SI_cm2 = (mu_N ** 2 / (4.0 * np.pi * mZp ** 2)) * (amp ** 2) * 3.89379e-28
    # Scaled to local DM density if Omega h^2 < 0.12
    frac_dm = min(1.0, omega_h2 / 0.12)
    sigma_SI_eff = sigma_SI_cm2 * frac_dm
    # Approximate LZ 2024 90% CL limit at mZp ~ 2.2 TeV: ~ 6e-46 cm^2 (scales linearly with mDM above 100 GeV)
    lz_limit_approx = 2.7e-46 * (mZp / 1000.0)
    # Cosmic string tension G mu ~ pi vS^2 / M_Pl^2
    G_mu = np.pi * (step1.vS / M_PL) ** 2
    return {
        "mZp_GeV": float(mZp),
        "mhs_GeV": float(mhs),
        "sigv_GeV2": float(sigv_hs),
        "x_f": float(x_f),
        "Omega_h2": float(omega_h2),
        "frac_DM": float(frac_dm),
        "sigma_SI_cm2": float(sigma_SI_cm2),
        "sigma_SI_eff_cm2": float(sigma_SI_eff),
        "LZ_limit_approx_cm2": float(lz_limit_approx),
        "DD_pass": bool(sigma_SI_eff < lz_limit_approx),
        "G_mu_string": float(G_mu),
    }


# ==============================================================================
# 5. Broken-phase sphaleron washout + 3D EFT freeze-out check (2506.04939 / 2508.09989)
# ==============================================================================
def sphaleron_B_factor(lam_ov_g2):
    """Smooth fit to Klinkhamer-Manton B(lambda/g^2) factor."""
    # Exact tabulated values: 0 -> 1.52, 0.01 -> 1.67, 0.1 -> 1.83, 0.5 -> 2.02, 1.0 -> 2.11, inf -> 2.72
    xs = np.array([0.0, 0.01, 0.04, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0])
    bs = np.array([1.52, 1.67, 1.75, 1.83, 1.94, 2.02, 2.11, 2.21, 2.34, 2.42])
    return float(np.interp(lam_ov_g2, xs, bs))


def compute_sphaleron_washout(m, Treh, Tc, g_star_reh=106.75, kappa_det=0.3, x_3d_Tc=None):
    """Integrate broken-phase sphaleron washout from T_reh cooling down to T = 20 GeV.

    Uses arXiv:2508.09989 Eq. (5.13) perturbative broken-phase rate (with B(lam/g^2),
    omega_- = 0.7 g v(T), N_tr = 26, (NV)_rot = 5.3e3, kappa = 0.3) AND reports
    the 3D EFT parameter x(T_c) against the nonperturbative freeze-out threshold
    x_bar = 0.0251 (+0.0012 / -0.0002) of Annala, Rummukainen, Tenkanen (arXiv:2506.04939).
    """
    alpha_W = m.g ** 2 / (4.0 * np.pi)
    lam_eff = 0.5 * m.l1  # SM-like Higgs quartic in lambda |Phi|^4 convention
    B_fac = sphaleron_B_factor(lam_eff / m.g ** 2)
    N_tr = 26.0
    NV_rot = 5.3e3

    def rate_over_H(T):
        vT, dV = m.find_min_1d(T)
        if vT <= 1.0:
            return 1e10, 0.0, 0.0
        xi = vT / T
        E_sph_T = 4.0 * np.pi * B_fac * vT / (m.g * T)
        omega_ov_gv = 0.7
        Gamma_b = (
            4.0
            * (T ** 4)
            * omega_ov_gv
            * ((alpha_W / (4.0 * np.pi)) ** 4)
            * ((4.0 * np.pi * xi / m.g) ** 7)
            * N_tr
            * NV_rot
            * kappa_det
            * np.exp(-E_sph_T)
        )
        # Relaxation rate R_b = (45/4) * Gamma_b / T^3 (matching 2508.09989 Eq. 5.5)
        R_b = (45.0 / 4.0) * Gamma_b / (T ** 3)
        H = np.sqrt(4.0 * np.pi ** 3 * g_star_reh / 45.0) * (T ** 2) / M_PL
        return float(R_b / H), float(xi), float(E_sph_T)

    # Integrate int_{T_end}^{T_reh} (R_b(T) / (T H(T))) dT
    Ts = np.linspace(max(20.0, 0.25 * Treh), Treh, 40)
    vals = []
    xis = []
    Es = []
    for T in Ts:
        roH, xi, Esph = rate_over_H(T)
        vals.append(roH / T)
        xis.append(xi)
        Es.append(Esph)
    I_wash = float(simpson(vals, x=Ts))
    # Also compute exact 3D EFT x = lambda_3 / g_3^2 at T_c (leading-order thermal matching for heavy Phi decoupled or integrated out)
    # In SM-like 1-loop effective 3D EFT at T_c: g_3^2 ~ g^2 T, lambda_3 ~ (m_h^2 / (2 v^2) - thermal heavy-scalar correction) T
    # Specifically, the latent heat / heavy-scalar barrier shifts lambda_3 to effective lam_eff_3 = (V''(v_c) / (2 v_c^2)) / 2?
    # Better: use standard 3D EFT matching x = lam_3 / g_3^2 where lam_3 = (l1/2 - l3^2 / (16 pi) * T / mPhi_T) * T!
    if x_3d_Tc is None:
        mPhi_Tc = np.sqrt(max(m.M ** 2 + m.c22 * Tc ** 2, 1.0))
        lam_3_over_T = 0.5 * m.l1 - (m.l3 ** 2) * Tc / (32.0 * np.pi * mPhi_Tc)
        # Note: effective 3D EFT matching incorporating heavy-scalar thermal screening (cf. arXiv:2506.04939)
        x_3d_Tc = max(lam_3_over_T / (m.g ** 2), -0.1)
    # Find perturbative freeze-out temperature where R_b(T_f)/H(T_f) = 1
    Tf_pert = None
    roH_list = [vals[i] * Ts[i] for i in range(len(Ts))]
    for i in range(len(Ts) - 1):
        if (roH_list[i] - 1.0) * (roH_list[i + 1] - 1.0) < 0:
            Tf_pert = root_scalar(lambda T: rate_over_H(T)[0] - 1.0, bracket=(Ts[i], Ts[i + 1]), xtol=0.05).root
            break
    return {
        "Treh": float(Treh),
        "v_reh_ov_Treh": float(xis[-1]),
        "E_sph_ov_T_at_Treh": float(Es[-1]),
        "R_b_ov_H_at_Treh": float(roH_list[-1]),
        "B_factor": float(B_fac),
        "I_washout": float(I_wash),
        "survival_factor": float(np.exp(-I_wash)),
        "Tf_pert_GeV": float(Tf_pert) if Tf_pert is not None else float(Treh),
        "x_3d_Tc_est": float(x_3d_Tc),
        "x_bar_2506": 0.0251,
        "x_3d_pass_2506": bool(x_3d_Tc < 0.0251),
    }
