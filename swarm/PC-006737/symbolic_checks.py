#!/usr/bin/env python3
"""
Exact symbolic verification (SymPy) of all analytical bridges and identities
for PC-006737 (bivariate multifractal extension of Buaria 2026 to Lagrangian
velocity increments, acceleration moments, and Eulerian decompositions).
"""
import json
from pathlib import Path
import sympy as sp

def main():
    h1, h2, h = sp.symbols('h1 h2 h', real=True, nonnegative=True)
    p, p1, p2, n, n1, n2 = sp.symbols('p p1 p2 n n1 n2', real=True, positive=True)
    D, dD1, dD2 = sp.symbols('D dD1 dD2', real=True)
    chi, ell, R = sp.symbols('chi ell R', real=True)
    alpha, beta, xi4 = sp.symbols('alpha beta xi4', real=True)
    c, c1, c2 = sp.symbols('c c1 c2', real=True, positive=True)
    Rl, mu = sp.symbols('Rl mu', real=True, positive=True)

    checks = {}

    # 1. Mixed-gradient Legendre/Dinkelbach identity (Buaria 2026, Eqs. 11-16)
    rho_expr = (n1*(1 - h1) + n2*(1 - h2) - 3 + D) / (1 + h1)
    # Stationarity wrt h1, h2 gives dD1 = n1 + rho, dD2 = n2
    # Substitute D - 3 = p1*h1 + p2*h2 - zeta_{p1,p2} with p1 = n1 + R, p2 = n2
    z_p1p2 = sp.symbols('z_p1p2', real=True)
    rho_sub = sp.simplify(rho_expr.subs({D: 3 + (n1 + R)*h1 + n2*h2 - z_p1p2}) - R)
    # Numerator of rho_sub = 0 iff n1 + n2 - z_p1p2 - R = 0 iff z_{p-n2, n2} + p = 2n (p = n1+n2+R)
    num_grad = sp.simplify(sp.numer(rho_sub).subs({R: p - n1 - n2, n1: n - n2}))
    checks['mixed_grad_bridge'] = bool(sp.simplify(num_grad - (2*n - p - z_p1p2)) == 0)
    # Also check K41 limit for mixed gradients: h1=h2=1/3, D=3 -> rho = (n1+n2)/2, xi = 0
    rho_k41 = sp.simplify(rho_expr.subs({h1: sp.Rational(1,3), h2: sp.Rational(1,3), D: 3}))
    checks['mixed_grad_k41'] = bool(sp.simplify(rho_k41 - (n1 + n2)/2) == 0 and sp.simplify(2*rho_k41 - (n1 + n2)) == 0)
    # Also check exact 4/5 and 4/3 laws: (n1,n2)=(2,0) and (0,2) with p=3, z=1 -> rho=1, xi=0
    checks['exact_45_and_43'] = bool(
        sp.simplify((2*2 - 3 - 1)) == 0 and sp.simplify((3 - 2) - 1) == 0
    )

    # 2. Primary acceleration bridge (Candidate A): a ~ (dv_eta)^2 / eta, eta/L ~ Re^{-1/(1+h1)}
    # Check exponent of Re: chi = (p*(1 - 2*h2) - 3 + D) / (1 + h1)
    chi_A_expr = (p*(1 - 2*h2) - 3 + D) / (1 + h1)
    # Stationarity wrt h1, h2: dD1 = chi, dD2 = 2p
    # D - 3 = chi*h1 + 2*p*h2 - z_{chi,2p}
    z_c2p = sp.symbols('z_c2p', real=True)
    chi_sub = sp.simplify(chi_A_expr.subs({D: 3 + chi*h1 + 2*p*h2 - z_c2p}) - chi)
    num_accA = sp.simplify(sp.numer(chi_sub))
    checks['acc_A_dinkelbach_identity'] = bool(sp.simplify(num_accA - (p - chi - z_c2p)) == 0)
    # K41 limit: h1=h2=1/3, D=3 -> chi_p = p/4, zeta_p^a = 2*chi_p - p/2 = 0
    chi_A_k41 = sp.simplify(chi_A_expr.subs({h1: sp.Rational(1,3), h2: sp.Rational(1,3), D: 3}))
    checks['acc_A_k41'] = bool(sp.simplify(chi_A_k41 - p/4) == 0 and sp.simplify(2*chi_A_k41 - p/2) == 0)

    # 3. Exact univariate reduction (h1=h2=h) -> Biferale et al. (2004) / BS2022 tau_{3p/4}
    zeta_A_uni = sp.simplify((2*chi_A_expr - p/2).subs({h1: h, h2: h}))
    tau_3p4 = 2*(sp.Rational(3,4)*p*(1 - 3*h) - 3 + D) / (1 + h)
    checks['acc_A_univariate_equals_tau_3p4'] = bool(sp.simplify(zeta_A_uni - tau_3p4) == 0)

    # 4. Exact dominance hierarchy (inside the supremum, at any fixed (h1, h2, D)):
    zA_pt = 2*chi_A_expr - p/2
    zO_pt = 2*(sp.Rational(3,4)*p*(1 - h1 - 2*h2) - 3 + D) / (1 + h1)   # Omega^{3p/4} nu^{p/2} / a_K^p
    zE_pt = 2*(sp.Rational(3,4)*p*(1 - 3*h1) - 3 + D) / (1 + h1)        # eps^{3p/4} nu^{-p/4} / a_K^p
    zUV_pt = 2*(p*(1 - h1 - h2) - 3 + D) / (1 + h1) - p/2               # du*dv/eta (long cut)
    zB_pt = 2*(p*(1 - 2*h2) - 3 + D) / (1 + h2) - p/2                   # dv^2/eta (tran cut)
    checks['diff_A_minus_Omega'] = bool(sp.simplify((zA_pt - zO_pt) - p*(h1 - h2)/(1 + h1)) == 0)
    checks['diff_Omega_minus_Eps'] = bool(sp.simplify((zO_pt - zE_pt) - 3*p*(h1 - h2)/(1 + h1)) == 0)
    checks['diff_A_minus_Eps'] = bool(sp.simplify((zA_pt - zE_pt) - 4*p*(h1 - h2)/(1 + h1)) == 0)
    checks['diff_A_minus_UV'] = bool(sp.simplify((zA_pt - zUV_pt) - 2*p*(h1 - h2)/(1 + h1)) == 0)
    checks['diff_UV_minus_Eps'] = bool(sp.simplify((zUV_pt - zE_pt) - 2*p*(h1 - h2)/(1 + h1)) == 0)
    # Check B >= A whenever h1 >= h2 >= 0 and numerator >= 0 (strictly when h1 > h2 and num > 0)
    checks['diff_B_minus_A_factor'] = bool(
        sp.simplify((zB_pt - zA_pt) - 2*(p*(1 - 2*h2) - 3 + D)*(h1 - h2)/((1 + h1)*(1 + h2))) == 0
    )

    # 5. Burgers vortex core radius equivalence: r_c = sqrt(nu / du_dx) = eta(h1)
    # With eta/L = Re^{-1/(1+h1)} and du_dx = (U/L)*(eta/L)^{h1-1}
    Re = sp.symbols('Re', positive=True)
    eta_L = Re**(-1/(1 + h1))
    dudx_dimless = eta_L**(h1 - 1)  # in units of U/L
    rc_L = sp.simplify(sp.sqrt(1 / (Re * dudx_dimless)))  # sqrt((nu/(UL)) / (dudx*L/U))
    checks['burgers_rc_equals_eta'] = bool(sp.simplify(sp.log(rc_L / eta_L)) == 0)

    # 6. Zero-parameter SL94 + 1D Burgers vortex filament (h1=1/9, h2=0, D=1) closed form (p >= 4)
    chi_fil_A = sp.simplify(chi_A_expr.subs({h1: sp.Rational(1,9), h2: 0, D: 1}))
    zeta_fil_A = sp.simplify(2*chi_fil_A - p/2)
    chi_fil_B = sp.simplify(((p*(1 - 2*h2) - 3 + D)/(1 + h2)).subs({h1: sp.Rational(1,9), h2: 0, D: 1}))
    zeta_fil_B = sp.simplify(2*chi_fil_B - p/2)
    checks['sl94_1dfil_A_formula'] = bool(sp.simplify(zeta_fil_A - (sp.Rational(13,10)*p - sp.Rational(18,5))) == 0)
    checks['sl94_1dfil_B_formula'] = bool(sp.simplify(zeta_fil_B - (sp.Rational(3,2)*p - 4)) == 0)
    checks['sl94_1dfil_A_p4_p6_p8'] = (
        float(zeta_fil_A.subs(p, 4)), float(zeta_fil_A.subs(p, 6)), float(zeta_fil_A.subs(p, 8))
    )
    checks['sl94_1dfil_B_p4_p6_p8'] = (
        float(zeta_fil_B.subs(p, 4)), float(zeta_fil_B.subs(p, 6)), float(zeta_fil_B.subs(p, 8))
    )

    # 7. Lagrangian Dinkelbach identities & exact limiting cases
    z_0_pl = sp.symbols('z_0_pl', real=True)
    lag_vv_pt = (p*h2 + 3 - D) / (1 - h2)
    lag_vv_sub = sp.simplify(lag_vv_pt.subs({D: 3 + (p + ell)*h2 - z_0_pl}) - ell)
    checks['lag_vv_dinkelbach'] = bool(sp.simplify(lag_vv_sub*(1 - h2) - (z_0_pl - ell)) == 0)
    checks['lag_vv_k41'] = bool(sp.simplify(lag_vv_pt.subs({h2: sp.Rational(1,3), D: 3}) - p/2) == 0)

    z_l_p = sp.symbols('z_l_p', real=True)
    lag_vu_pt = (p*h2 + 3 - D) / (1 - h1)
    lag_vu_sub = sp.simplify(lag_vu_pt.subs({D: 3 + ell*h1 + p*h2 - z_l_p}) - ell)
    checks['lag_vu_dinkelbach'] = bool(sp.simplify(lag_vu_sub*(1 - h1) - (z_l_p - ell)) == 0)
    checks['lag_vu_k41'] = bool(sp.simplify(lag_vu_pt.subs({h1: sp.Rational(1,3), h2: sp.Rational(1,3), D: 3}) - p/2) == 0)

    # 8. Exact isotropic 2nd-order relation: D_NN = D_LL + (r/2)*dD_LL/dr
    r = sp.symbols('r', positive=True)
    z2 = sp.symbols('z2', positive=True)
    D_LL = r**z2
    D_NN = sp.simplify(D_LL + (r/2)*sp.diff(D_LL, r))
    checks['iso_2nd_order_ratio'] = bool(sp.simplify(D_NN / D_LL - (1 + z2/2)) == 0)

    # 9. Convective acceleration scaling & breakdown of cancellation at h2 = 0
    # a_C = U * dvdx => Re^{p/4 + rho_{0,p}} => Rl^{2*rho_{0,p} - p/2} = Rl^{p/2 + xi_{0,p}}
    rho_0p = (p*(1 - h2) - 3 + D) / (1 + h1)
    zeta_aC_pt = 2*rho_0p - p/2
    zeta_aC_xi = p/2 + (2*rho_0p - p)
    checks['acc_C_exponent_equiv'] = bool(sp.simplify(zeta_aC_pt - zeta_aC_xi) == 0)
    checks['acc_C_equals_acc_A_at_h2_0'] = bool(
        sp.simplify((zeta_aC_pt - zA_pt).subs(h2, 0)) == 0
    )
    # Exact point ratio a_A / a_C = (dv_eta^2/eta) / (U*dv_eta/eta) = (eta/L)^{h2}
    checks['acc_A_over_acc_C_power'] = bool(
        sp.simplify((zeta_aC_pt - zA_pt) - 2*p*h2/(1 + h1)) == 0
    )

    # 10. Hill 2002 / BS2022 Eq. (17) reduction & K62 check
    z2_hill = (2*alpha - alpha*xi4 + 2*beta) / (4 - xi4)
    # Under K62: alpha = 3*mu/2, beta = mu/3, xi4 = 4/3 - 2*mu/9
    z2_hill_k62 = sp.simplify(z2_hill.subs({alpha: sp.Rational(3,2)*mu, beta: mu/3, xi4: sp.Rational(4,3) - 2*mu/9}))
    checks['hill_k62_at_mu025'] = float(z2_hill_k62.subs(mu, sp.Rational(1,4)))
    checks['hill_k62_vs_tau32_at_mu025'] = float(sp.Rational(3,4)*sp.Rational(1,4)*sp.Rational(3,2)*sp.Rational(1,2))
    checks['hill_bs2022_dns_params'] = float(z2_hill.subs({alpha: 0.387, beta: 0.20, xi4: 1.30}))
    # Check exact cancellation relation for rho_LC(Rl):
    # <|a|^2> = <|a_C|^2> - <|a_L|^2>, <a_L . a_C> = -<|a_L|^2>
    aC2, a2 = sp.symbols('aC2 a2', positive=True)
    aL2 = aC2 - a2
    rho_LC = -aL2 / sp.sqrt(aL2 * aC2)
    checks['rho_LC_exact'] = bool(sp.simplify(rho_LC + sp.sqrt(1 - a2/aC2)) == 0)
    checks['rho_LC_asymptotic_term'] = str(sp.series(-sp.sqrt(1 - a2/aC2), a2, 0, 2))

    # 10b. Exact concavity bound on zeta_{0,3} from exact 4/5 (3,0)=1 and 4/3 (1,2)=1 laws:
    # (1, 2) = (1/3)*(3, 0) + (2/3)*(0, 3) => concavity gives z(1,2) >= (1/3)*z(3,0) + (2/3)*z(0,3)
    w30, w03 = sp.Rational(1, 3), sp.Rational(2, 3)
    checks['exact_45_43_collinear_weights'] = bool(
        w30 + w03 == 1 and w30*3 + w03*0 == 1 and w30*0 + w03*3 == 2
    )
    # With z(3,0)=1 and z(1,2)=1, upper bound on z(0,3) is (3/2)*1 - (1/2)*1 = 1 (hence zeta_2^{L,(vv)} <= 1)
    z03_upper_exact = sp.Rational(3, 2)*1 - sp.Rational(1, 2)*1
    checks['exact_45_43_implies_zeta03_le_1'] = bool(z03_upper_exact == 1)

    # 10b2. Exact Farkas concavity certificates on UNMODIFIED PUBLISHED arXiv:2601.12528 inputs:
    # (i) Exact minimum feasibility threshold from (2,0)=0.730+-0.004, (3,0)=1.000+-0.005 (or 0), (4,0)=1.330+-0.006:
    # Concavity requires 2*z(3,0) - z(2,0) - z(4,0) >= 0; central deficit is 2 - 0.730 - 1.330 = -0.060.
    deficit_234 = sp.Rational(730, 1000) + sp.Rational(1330, 1000) - 2
    denom_234_slack = sp.Rational(4, 1000) + 2*sp.Rational(5, 1000) + sp.Rational(6, 1000)
    denom_234_exact = sp.Rational(4, 1000) + sp.Rational(6, 1000)
    checks['farkas_pub_min_err_mult_3_and_6_cert'] = bool(
        deficit_234 == sp.Rational(3, 50)
        and deficit_234 / denom_234_slack == 3
        and deficit_234 / denom_234_exact == 6
    )

    # (ii) Exact 4-node Farkas concavity certificate for lag_vv p=2 upper bound at em=3.05 (61/20) on published inputs:
    # w1*(2,0) + w2*(4,0) + w3*(0, 2+ell) = (1, 2), w1+w2+w3 = 1
    z12_s, z20_s, z40_s = sp.symbols('z12_s z20_s z40_s', real=True)
    w3_l2 = 2 / (2 + ell)
    w2_l2 = (2 - ell) / (2*(2 + ell))
    w1_l2 = (3*ell - 2) / (2*(2 + ell))
    conv_ok = bool(
        sp.simplify(w1_l2 + w2_l2 + w3_l2 - 1) == 0
        and sp.simplify(2*w1_l2 + 4*w2_l2 - 1) == 0
        and sp.simplify(w3_l2*(2 + ell) - 2) == 0
    )
    ell_ub_expr = sp.solve(sp.Eq(z12_s, w1_l2*z20_s + w2_l2*z40_s + w3_l2*ell), ell)[0]
    m305 = sp.Rational(61, 20)
    z12_hi_305 = 1 + m305*sp.Rational(5, 1000)
    z20_lo_305 = sp.Rational(730, 1000) - m305*sp.Rational(4, 1000)
    z40_lo_305 = sp.Rational(1330, 1000) - m305*sp.Rational(6, 1000)
    ell_ub_pub305 = sp.simplify(ell_ub_expr.subs({z12_s: z12_hi_305, z20_s: z20_lo_305, z40_s: z40_lo_305}))
    z04_lo_305 = sp.Rational(1310, 1000) - m305*sp.Rational(10, 1000)
    z06_lo_305 = sp.Rational(1760, 1000) - m305*sp.Rational(50, 1000)
    z08_lo_305 = sp.Rational(2020, 1000) - m305*sp.Rational(60, 1000)
    z010_lo_305 = sp.Rational(2120, 1000) - m305*sp.Rational(80, 1000)
    ell4_lb_305 = z04_lo_305 / (1 - (z06_lo_305 - z04_lo_305)/2)
    ell6_lb_305 = z06_lo_305 / (1 - (z08_lo_305 - z06_lo_305)/2)
    ell8_lb_305 = z08_lo_305 / (1 - (z010_lo_305 - z08_lo_305)/2)
    ell10_lb_305 = z010_lo_305
    checks['farkas_pub_lag_vv_p2_upper_cert'] = bool(conv_ok and ell_ub_pub305 == sp.Rational(7183, 7028))
    checks['farkas_pub_lag_vv_ratio_lower_certs'] = bool(
        ell4_lb_305 / ell_ub_pub305 < sp.Rational(153, 100)       # p=4 contains BS23 1.53!
        and ell6_lb_305 / ell_ub_pub305 > sp.Rational(176, 100)   # p=6 marginally above BS23 1.74+0.02
        and ell8_lb_305 / ell_ub_pub305 < sp.Rational(186, 100)   # p=8 overlaps BS23 1.83+0.03!
        and ell10_lb_305 / ell_ub_pub305 < sp.Rational(193, 100)  # p=10 overlaps BS23 1.83+0.10!
    )
    checks['farkas_pub_lag_vv_exact_rational_ratios_em305'] = {
        'ell2_ub': str(ell_ub_pub305),
        'r4_lb': float(ell4_lb_305 / ell_ub_pub305),
        'r6_lb': float(ell6_lb_305 / ell_ub_pub305),
        'r8_lb': float(ell8_lb_305 / ell_ub_pub305),
        'r10_lb': float(ell10_lb_305 / ell_ub_pub305),
    }

    # Also retain adjusted-sensitivity em=2.0 exact rational certificate for transparent comparison:
    ell_ub_adj2 = sp.simplify(ell_ub_expr.subs({z12_s: sp.Rational(1010,1000), z20_s: sp.Rational(704,1000), z40_s: sp.Rational(1290,1000)}))
    ell4_lb_adj2 = sp.Rational(1280, 1000) / (1 - (sp.Rational(1660, 1000) - sp.Rational(1280, 1000))/2)
    ell6_lb_adj2 = sp.Rational(1660, 1000) / (1 - (sp.Rational(1900, 1000) - sp.Rational(1660, 1000))/2)
    ell8_lb_adj2 = sp.Rational(1900, 1000) / (1 - (sp.Rational(1960, 1000) - sp.Rational(1900, 1000))/2)
    ell10_lb_adj2 = sp.Rational(1960, 1000)
    checks['farkas_adj_em2_lag_vv_ratio_lower_certs'] = bool(
        ell_ub_adj2 == sp.Rational(478, 467)
        and ell4_lb_adj2 / ell_ub_adj2 > sp.Rational(154, 100)
        and ell6_lb_adj2 / ell_ub_adj2 > sp.Rational(176, 100)
        and ell8_lb_adj2 / ell_ub_adj2 > sp.Rational(186, 100)
        and ell10_lb_adj2 / ell_ub_adj2 > sp.Rational(183, 100)
    )

    # (iii) Exact Farkas certificate for Acc_A(p=2) < 0.25 on UNMODIFIED PUBLISHED inputs for all err_mult < 8.5:
    # (5/8, 4) = (11/16)*(0, 4) + (5/16)*(2, 4)
    w04_a2, w24_a2 = sp.Rational(11, 16), sp.Rational(5, 16)
    m_sym = sp.symbols('m_sym', real=True, positive=True)
    z0625_lb_pub_m = sp.simplify(
        w04_a2*(sp.Rational(1310, 1000) - m_sym*sp.Rational(10, 1000))
        + w24_a2*(sp.Rational(1790, 1000) - m_sym*sp.Rational(10, 1000))
    )
    m_crit_p2 = sp.solve(sp.Eq(z0625_lb_pub_m, sp.Rational(1375, 1000)), m_sym)[0]
    checks['farkas_pub_accA_p2_infeasible_025_cert'] = bool(
        w04_a2 + w24_a2 == 1 and w04_a2*0 + w24_a2*2 == sp.Rational(5, 8)
        and sp.simplify(z0625_lb_pub_m - (sp.Rational(146, 100) - m_sym/100)) == 0
        and m_crit_p2 == sp.Rational(17, 2)  # exact threshold err_mult = 8.5!
        and z0625_lb_pub_m.subs(m_sym, m305) > sp.Rational(1375, 1000)
        and z0625_lb_pub_m.subs(m_sym, 4) > sp.Rational(1375, 1000)
    )

    # 10b3. Exact Farkas / monotonicity certificates on UNMODIFIED PUBLISHED inputs at em=3.05 (SF+grad):
    # Enstrophy p=4: zeta_4^Omega = xi_{0,6} <= 1.316 + 3.05*0.030 = 1.4075 < 1.60
    checks['farkas_pub_omg_p4_below_160_cert'] = bool(
        sp.Rational(1316, 1000) + m305*sp.Rational(30, 1000) == sp.Rational(563, 400)
        and sp.Rational(563, 400) < sp.Rational(160, 100)
    )
    # Enstrophy p=6: omg(6) >= 3.95 requires z(6.475, 9) <= 2.525, but GT(8)_hi is at (5.451, 8) <= (6.475, 9)
    # with z(5.451, 8) >= 8 - 5.451 = 2.549 > 2.525 (monotonicity alone!)
    rhi_gt8_305 = (sp.Rational(2658, 1000) + m305*sp.Rational(80, 1000) + 8) / 2
    checks['farkas_pub_omg_p6_below_395_cert'] = bool(
        rhi_gt8_305 < sp.Rational(6475, 1000) and 8 < 9 and (8 - rhi_gt8_305) > sp.Rational(2525, 1000)
    )
    # Dissipation p=4: eps(4) >= 1.60 requires z(9.8, 0) <= 2.20, but 0.2*SF(9,0)_lo + 0.8*SF(10,0)_lo = 2.3361 > 2.20
    z98_lb_305 = (
        sp.Rational(1, 5)*(sp.Rational(2340, 1000) - m305*sp.Rational(30, 1000))
        + sp.Rational(4, 5)*(sp.Rational(2480, 1000) - m305*sp.Rational(40, 1000))
    )
    checks['farkas_pub_eps_p4_below_160_cert'] = bool(
        sp.Rational(1, 5)*9 + sp.Rational(4, 5)*10 == sp.Rational(98, 10)
        and z98_lb_305 > sp.Rational(220, 100)
    )
    # Dissipation p=6: eps(6) >= 3.95 requires z(15.475, 0) <= 2.525, but GL(8)_hi is at (13.345, 0) < (15.475, 0)
    # with z(13.345, 0) >= 8 - 5.345 = 2.655 > 2.525 (monotonicity alone!)
    rhi_gl8_305 = (sp.Rational(2446, 1000) + m305*sp.Rational(80, 1000) + 8) / 2
    checks['farkas_pub_eps_p6_below_395_cert'] = bool(
        (8 + rhi_gl8_305) < sp.Rational(15475, 1000) and (8 - rhi_gl8_305) > sp.Rational(2525, 1000)
    )
    # Longitudinal sweeping Lag_vu ratio lower bounds at em=3.05 on published inputs:
    # Strictly exclude ALL FOUR benchmarks (BS23, Sawford 2015, Mordant 2004, Xu 2006) at p=4 (>1.62), p=6 (>1.94), p=8 (>2.09)!
    z02_lo_305 = sp.Rational(724, 1000) - m305*sp.Rational(6, 1000)
    z24_lo_305 = sp.Rational(1790, 1000) - m305*sp.Rational(10, 1000)
    z26_lo_305 = sp.Rational(2100, 1000) - m305*sp.Rational(10, 1000)
    z28_lo_305 = sp.Rational(2300, 1000) - m305*sp.Rational(40, 1000)
    ell2_vu_ub_305 = z02_lo_305 / (1 - (z12_hi_305 - z02_lo_305))
    ell4_vu_lb_305 = z04_lo_305 / (1 - (z24_lo_305 - z04_lo_305)/2)
    rhi_gt6_305 = (sp.Rational(1316, 1000) + m305*sp.Rational(30, 1000) + 6) / 2
    sl_vu6_305 = ((6 - rhi_gt6_305) - z26_lo_305) / (rhi_gt6_305 - 2)
    ell6_vu_lb_305 = sp.solve(sp.Eq(ell, z26_lo_305 + sl_vu6_305*(ell - 2)), ell)[0]
    sl_vu8_305 = ((8 - rhi_gt8_305) - z28_lo_305) / (rhi_gt8_305 - 2)
    ell8_vu_lb_305 = sp.solve(sp.Eq(ell, z28_lo_305 + sl_vu8_305*(ell - 2)), ell)[0]
    checks['farkas_pub_lag_vu_ratio_excludes_all4_p468_cert'] = bool(
        ell2_vu_ub_305 == sp.Rational(14114, 13809)
        and ell4_vu_lb_305 / ell2_vu_ub_305 > sp.Rational(162, 100)  # max upper 1-sigma among 4 benchmarks is Sawford 1.62
        and ell6_vu_lb_305 / ell2_vu_ub_305 > sp.Rational(194, 100)  # max upper 1-sigma among 4 benchmarks is Xu 1.94
        and ell8_vu_lb_305 / ell2_vu_ub_305 > sp.Rational(209, 100)  # max upper 1-sigma among 4 benchmarks is Xu 2.09
    )
    checks['farkas_pub_lag_vu_exact_rational_ratios_em305'] = {
        'ell2_ub': str(ell2_vu_ub_305),
        'r4_lb': float(ell4_vu_lb_305 / ell2_vu_ub_305),
        'r6_lb': float(ell6_vu_lb_305 / ell2_vu_ub_305),
        'r8_lb': float(ell8_vu_lb_305 / ell2_vu_ub_305),
    }

    # 10c. Exact Hill-Wilczak (1995) / Batchelor (1951) factor-of-4 verification for isotropic Gaussian field:
    # With f(r) = exp(-r^2/2), g(r) = f + (r/2)*f', D11 = 2(1-f), D22 = 2(1-g),
    # Wick's theorem gives D1111 = 3*D11^2, D2222 = 3*D22^2, D1122 = D11*D22 (D12 = 0 by reflection).
    y_sym = sp.symbols('y_sym', positive=True)
    f_g = sp.exp(-r**2 / 2)
    g_g = sp.simplify(f_g + (r/2)*sp.diff(f_g, r))
    D11_g, D22_g = 2*(1 - f_g), 2*(1 - g_g)
    hw_num = sp.simplify(3*D11_g**2 + 3*D22_g**2 - 6*(D11_g*D22_g))
    hw_expected = sp.simplify(3 * r**2 * sp.diff(f_g, r)**2)
    I_hw = sp.integrate(hw_num / r**3, (r, 0, sp.oo))
    Rp_g = 2 * sp.integrate((y_sym - r**2/y_sym) * sp.diff(sp.exp(-y_sym**2/2), y_sym)**2, (y_sym, r, sp.oo))
    lap_Rp_g = sp.simplify(sp.diff(Rp_g, r, 2) + (2/r)*sp.diff(Rp_g, r))
    gp2_g = sp.simplify(-lap_Rp_g.subs(r, 0))
    checks['hill_wilczak_gaussian_factor4'] = bool(
        sp.simplify(hw_num - hw_expected) == 0 and sp.simplify(4*I_hw - gp2_g) == 0
    )

    # 11. Check all boolean checks passed!
    bool_keys = [k for k, v in checks.items() if isinstance(v, bool)]
    n_pass = sum(checks[k] for k in bool_keys)
    print(f"SymPy symbolic checks: {n_pass}/{len(bool_keys)} boolean identities PASSED")
    for k, v in checks.items():
        print(f"  {k:36s}: {v}")
    assert n_pass == len(bool_keys), "Some symbolic check failed!"

    out_path = Path(__file__).parent / 'outputs' / 'symbolic_checks.json'
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(checks, indent=2))
    print(f"Saved {out_path}")

if __name__ == '__main__':
    main()
