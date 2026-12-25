#!/usr/bin/env python3
"""Independent phenomenological, chiral, and low-Q^2 / r_cut systematic checks
for the sign and magnitude of F_disc(q1^2, q2^2) / F_conn(q1^2, q2^2).

1. Exact symbolic (SymPy) + numerical verification of omega-phi mass mixing and
   current mixing (2x2 propagators), linking M_omega^2 - M_rho^2 > 0 (PDG),
   c_phi / c_omega < 0 (Hoferichter et al. 2018, arXiv:1808.04823 Table 1),
   a_mu^{HVP,disc} < 0, and the signs of F_{disc,s}, F_{disc,l}, and F_disc.
2. Exact numerical check of the low-Q^2 (F_disc(0,0)) behavior in BMW 2025
   (arXiv:2305.04570), Mainz 2023 E250 (arXiv:2311.07330), and Lin 2025
   (arXiv:2411.06349) — testing why BMW 2025 (a=0.064 fm) gives -0.86(18) x 10^-11
   while Lin 2025 (24D) gives +1.92(27) x 10^-11 despite |Lin/BMW| = 0.96 for Q^2 in [0.2, 2.2] GeV^2!
3. Quantitative audit of Lin 2025's r_cut = 1.8 fm tail (amu_rslice.pdf) on 64I & 24D,
   plus Lin 2025's C_7^{Wr,disc} assumption against Lin et al. 2026 (arXiv:2608.31024).
4. Exact check of the shift in a_mu^{pi0-pole} relative to WP25 and dispersive values.
"""
import csv
import json
import os
import sys
import numpy as np
import sympy as sp
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(__file__))
import hlbl_pi0_kernel as h

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))


def section1_omega_phi_sympy():
    print("=== 1. EXACT SYMPY CHECK: OMEGA-PHI MASS & CURRENT MIXING ===")
    ml2, ms2, Q2, q2, delta, chi = sp.symbols("m_l2 m_s2 Q2 q2 delta chi", positive=True)
    # Use ideal basis (omega_I, phi_I) = ((uu+dd)/sqrt(2), ss)
    # Isoscalar EM current: J^{I=0} = (1/6)(uu + dd) - (1/3) ss = (1/(3 sqrt(2))) omega_I - (1/3) phi_I
    # (note: J^{I=0,l} = +1/(3 sqrt(2)) omega_I, J^{(s)} = -1/3 phi_I)
    # OZI-allowed pi0-rho-V coupling vector: g_vec = (g, 0) [only omega_I couples to pi0-rho0!]
    c_l = 1 / (3 * sp.sqrt(2))
    c_s = -1 / 3

    # (A) Mass mixing: M^2 = [[ml2 + 2*delta, sqrt(2)*delta], [sqrt(2)*delta, ms2 + delta]]
    # Note: M_rho^2 = ml2, so M_omega^2 - M_rho^2 = +2*delta + O(delta^2) > 0 => delta > 0!
    M2 = sp.Matrix([[ml2 + 2 * delta, sp.sqrt(2) * delta],
                    [sp.sqrt(2) * delta, ms2 + delta]])
    M2_conn = sp.Matrix([[ml2, 0], [0, ms2]])
    # Spacelike Euclidean propagator: D(Q^2) = (M^2 + Q^2 I)^-1  (positive definite!)
    D_mm = (M2 + Q2 * sp.eye(2)).inv()
    D_c = (M2_conn + Q2 * sp.eye(2)).inv()
    D_disc = D_mm - D_c

    F_conn_l = sp.simplify(c_l * D_c[0, 0])
    F_disc_l = sp.simplify(sp.series(c_l * D_disc[0, 0], delta, 0, 2).removeO())
    F_disc_s = sp.simplify(sp.series(c_s * D_disc[1, 0], delta, 0, 2).removeO())
    F_disc_tot = sp.simplify(F_disc_l + F_disc_s)
    print(f"  [Mass mixing, O(delta)]")
    print(f"    F_conn    / g = {F_conn_l}")
    print(f"    F_disc,l  / g = {F_disc_l}   (< 0 for delta > 0!)")
    print(f"    F_disc,s  / g = {F_disc_s}   (> 0 for delta > 0!)")
    print(f"    F_disc    / g = {sp.factor(F_disc_tot)}   (< 0 for m_s > m_l, delta > 0!)")
    print(f"    SU(3) limit (ms2=ml2): {sp.simplify(F_disc_tot.subs(ms2, ml2))}")
    assert sp.simplify(F_disc_tot.subs(ms2, ml2)) == 0

    # Check exact residue ratio r_phi / r_omega from 2x2 eigenvectors of M^2 (timelike pole M_V^2):
    # Note: expanding (M^2 - q^2)^{-1} in delta before taking the residue produces a double pole
    # at q^2 = m_l^2 due to the mass shift M_omega^2 = m_l^2 + 2*delta; use exact eigenvectors v_k!
    J0 = sp.Matrix([c_l, c_s])
    g_vec = sp.Matrix([1, 0])
    # Exact 1st-order mass-mixing eigenvectors (orthonormal, M2 v_k = lam_k v_k) verified directly:
    s_eig = sp.sqrt((ml2 - ms2 + delta) ** 2 + 8 * delta ** 2)
    lam_om = sp.Rational(1, 2) * (ml2 + ms2 + 3 * delta - s_eig)
    lam_ph = sp.Rational(1, 2) * (ml2 + ms2 + 3 * delta + s_eig)
    v_om_raw = sp.Matrix([sp.sqrt(2) * delta, lam_om - (ml2 + 2 * delta)])
    v_ph_raw = sp.Matrix([sp.sqrt(2) * delta, lam_ph - (ml2 + 2 * delta)])
    # Use s_eig -> (ms2 - ml2) - delta + O(delta^2) since ms2 > ml2!
    def sub_abs(expr):
        return expr.replace(sp.Abs(ms2 - ml2), ms2 - ml2).replace(sp.Abs(ml2 - ms2), ms2 - ml2)
    # Check eigenvector normalization numerically and exact O(delta) via series in delta
    # Exact residue for symmetric M2: r_k = (J0^T v_k)(v_k^T g_vec) / (v_k^T v_k)
    r_om_ex = (J0.T * v_om_raw)[0] * (v_om_raw.T * g_vec)[0] / (v_om_raw.T * v_om_raw)[0]
    r_ph_ex = (J0.T * v_ph_raw)[0] * (v_ph_raw.T * g_vec)[0] / (v_ph_raw.T * v_ph_raw)[0]
    # Note: numerator/denominator vanish as O(delta^2) for v_om; cancel via direct formula using theta_mix
    # tan(2 theta) = 2 sqrt(2) delta / (ms2 - ml2 - delta) => r_phi/r_omega = (c_s sin th + c_l cos th)...
    # Simpler exact parameterization: v_om = (cos th, -sin th), v_ph = (sin th, cos th)
    # where tan(2 th) = 2 sqrt(2) delta / (ms2 - ml2 - delta), th = sqrt(2) delta / (ms2 - ml2) + O(delta^2)
    th = sp.symbols("theta", real=True)
    r_om_th = (c_l * sp.cos(th) - c_s * sp.sin(th)) * sp.cos(th)
    r_ph_th = (c_l * sp.sin(th) + c_s * sp.cos(th)) * sp.sin(th)
    th_ser = sp.Rational(1, 2) * sp.atan(2 * sp.sqrt(2) * delta / (ms2 - ml2 - delta))
    r_ratio_mm = sp.simplify(sp.series((r_ph_th / r_om_th).subs(th, th_ser), delta, 0, 2).removeO())
    # Verify numerically at random (ml2, ms2, delta)
    num_check_mm = float((r_ph_ex / r_om_ex).subs({ml2: 0.60, ms2: 1.04, delta: 1e-4}))
    num_ser_mm = float(r_ratio_mm.subs({ml2: 0.60, ms2: 1.04, delta: 1e-4}))
    assert abs(num_check_mm - num_ser_mm) < 1e-6, (num_check_mm, num_ser_mm)
    print(f"    Residue r_phi / r_omega (mass mix, O(delta)) = {r_ratio_mm}  (< 0 for ms2>ml2, delta>0!; num check diff={abs(num_check_mm-num_ser_mm):.2e})")

    # Also check HVP disconnected correlator: J^{I=0} D_disc J^{I=0}
    HVP_disc_mm = sp.simplify(sp.series((J0.T * D_disc * J0)[0], delta, 0, 2).removeO())
    print(f"    HVP_disc (mass mix, O(delta)) = {sp.factor(HVP_disc_mm)}  (< 0 for delta > 0!)")

    # (B) Current mixing: D(Q^2) = (M_0^2 + Q^2 K)^-1 with K = [[1, chi], [chi, 1]]
    K = sp.Matrix([[1, chi], [chi, 1]])
    D_cm = (M2_conn + Q2 * K).inv()
    D_cm_disc = D_cm - D_c
    F_cm_l = sp.simplify(sp.series(c_l * D_cm_disc[0, 0], chi, 0, 3).removeO())
    F_cm_s = sp.simplify(sp.series(c_s * D_cm_disc[1, 0], chi, 0, 2).removeO())
    D_cm_tl = (M2_conn - q2 * K).inv()
    amp_cm_tl = sp.simplify(c_l * D_cm_tl[0, 0] + c_s * D_cm_tl[1, 0])
    # Exact generalized eigenvalues of M2_conn v = q2 K v satisfy det(M2_conn - q2 K) = 0
    q2_sols = sp.solve(sp.det(M2_conn - q2 * K), q2)
    q2_om_cm = [s for s in q2_sols if abs(float(s.subs({ml2: 0.60, ms2: 1.04, chi: 0.01})) - 0.60) < 0.1][0]
    q2_ph_cm = [s for s in q2_sols if s != q2_om_cm][0]
    # Exact residues via L'Hopital: lim_{q2->q2_k} (q2_k - q2) * num / den = -num(q2_k) / den'(q2_k)
    num_cm, den_cm = sp.fraction(sp.together(amp_cm_tl))
    r_om_cm_ex = -num_cm.subs(q2, q2_om_cm) / sp.diff(den_cm, q2).subs(q2, q2_om_cm)
    r_ph_cm_ex = -num_cm.subs(q2, q2_ph_cm) / sp.diff(den_cm, q2).subs(q2, q2_ph_cm)
    r_ratio_cm = sp.simplify(sub_abs(sp.series(r_ph_cm_ex / r_om_cm_ex, chi, 0, 2).removeO()))
    # Check numerically
    num_check_cm = float((r_ph_cm_ex / r_om_cm_ex).subs({ml2: 0.60, ms2: 1.04, chi: 1e-4}))
    num_ser_cm = float(r_ratio_cm.subs({ml2: 0.60, ms2: 1.04, chi: 1e-4}))
    assert abs(num_check_cm - num_ser_cm) < 1e-6, (num_check_cm, num_ser_cm)
    print(f"  [Current mixing, K=[[1,chi],[chi,1]]]")
    print(f"    F_disc,s / g (O(chi)) = {F_cm_s}  (> 0 for chi > 0, Q^2 > 0!)")
    print(f"    F_disc,s(Q^2=0) = {F_cm_s.subs(Q2, 0)}  (vanishes at Q^2=0!)")
    print(f"    F_disc,l / g (O(chi^2)) = {F_cm_l}  (NOTE: O(chi^2), POSITIVE at Q^2>0!)")
    print(f"    Residue r_phi / r_omega (curr mix, O(chi)) = {r_ratio_cm}  (< 0 for ms2>ml2, chi>0!; num check diff={abs(num_check_cm-num_ser_cm):.2e})")
    print(f"    HVP_disc (curr mix, O(chi)) = {sp.factor(sp.series((J0.T * D_cm_disc * J0)[0], chi, 0, 2).removeO())}")
    # Check signs of eigenvalue shift M_omega^2 - M_rho^2 under current mixing (with ms2 > ml2):
    m_om_shift = sp.simplify(sub_abs(sp.series(q2_om_cm, chi, 0, 3).removeO() - ml2))
    print(f"    M_omega^2 - M_rho^2 shift under pure current mixing (ms2>ml2): {m_om_shift} -> NEGATIVE!")

    # Numerical evaluation using PDG masses (GeV) and Hoferichter et al. 2018 (1808.04823) c_phi/c_omega
    Mr, Mw, Mp = 0.77526, 0.78266, 1.01946
    delta_num = 0.5 * (Mw**2 - Mr**2)  # +0.00577 GeV^2
    F0_abj = 1.0 / (4.0 * np.pi**2 * h.F_PI)
    # Ratio F_disc/F_conn in pure mass mixing (no free params!):
    # At Q1=Q2=Q: F_disc/F_conn = -2*delta * (1/(Mw^2+Q^2) - 1/(Mp^2+Q^2))
    print(f"\n  [Zero-free-parameter PDG mass-mixing prediction (delta = {delta_num:.5f} GeV^2)]")
    for q2 in [0.0, 0.24, 0.5, 1.0, 1.5, 2.0]:
        rat = -2 * delta_num * (1.0 / (Mw**2 + q2) - 1.0 / (Mp**2 + q2))
        fc = F0_abj * (Mr**2 / (Mr**2 + q2)) * (Mw**2 / (Mw**2 + q2))
        print(f"    Q^2={q2:4.2f}: F_disc/F_conn = {rat*100:+.3f}%,  Q^2*F_disc = {q2*rat*fc*1e3:+.3f} MeV")
    def F_mm_pred(Q1s, Q2s):
        r12 = -2 * delta_num * (1.0 / (Mw**2 + Q2s) - 1.0 / (Mp**2 + Q2s))
        r21 = -2 * delta_num * (1.0 / (Mw**2 + Q1s) - 1.0 / (Mp**2 + Q1s))
        f12 = 0.5 * F0_abj * (Mr**2 / (Mr**2 + Q1s)) * (Mw**2 / (Mw**2 + Q2s))
        f21 = 0.5 * F0_abj * (Mr**2 / (Mr**2 + Q2s)) * (Mw**2 / (Mw**2 + Q1s))
        return f12 * r12 + f21 * r21
    dA_mm = h.integrate_hlbl(h.F_VMD, F_mm_pred, nQ=64, ntau=36, Qmax=50.0)
    print(f"    Zero-free-param mass-mixing dA/deps|_0 = {dA_mm:+.3f} x 10^-11  (vs BMW25 -1.33(19), Mainz19 -1.0(5))")

    # Note Hoferichter et al. 2018 (1808.04823 Table 1): c_omega = 2.83..2.90, c_phi = -(0.400..0.414)
    # In pure mass mixing: r_phi / r_omega = -2 * delta / (Mp^2 - Mw^2)
    r_mm_num = -2 * delta_num / (Mp**2 - Mw**2)
    # In pure current mixing: r_phi / r_omega = -2 * chi * Mp^2 / (Mp^2 - Mw^2)
    r_exp = -0.407 / 2.86  # -0.1423 (note: also includes omega' / omega'' interference & f_phi/f_omega!)
    # From PDG Gamma(phi->pi0 g)=5.5 keV, Gamma(omega->pi0 g)=713 keV, Gamma(phi->ee)=1.27 keV, Gamma(omega->ee)=0.60 keV:
    k_w = (Mw**2 - h.M_PI0**2) / (2 * Mw)
    k_p = (Mp**2 - h.M_PI0**2) / (2 * Mp)
    g_ratio = np.sqrt((5.5 / 713.0) * (k_w / k_p)**3)
    f_ratio = np.sqrt((Mp * 1.27) / (Mw * 0.60))  # M_V * f_V ratio
    print(f"    r_phi/r_omega from PDG (M_omega^2-M_rho^2) mass mix: {r_mm_num:+.4f}")
    print(f"    |r_phi/r_omega| from PDG Gamma(V->pi0 g, ee):        {g_ratio*f_ratio:.4f} (g_ratio={g_ratio:.4f}, f_ratio={f_ratio:.4f})")
    print(f"    r_phi/r_omega from Hoferichter18 (1808.04823 Tab 1): {r_exp:+.4f} (NEGATIVE!)")
    # Note the factor of ~3-5 enhancement in |r_phi/r_omega| over naive mass mixing (-0.027 vs -0.096 to -0.142)!
    # Under current mixing: chi_eff = -r_exp * (Mp^2 - Mw^2) / (2 * Mp^2)
    chi_eff = -r_exp * (Mp**2 - Mw**2) / (2 * Mp**2)
    chi_pdg = +(g_ratio * f_ratio) * (Mp**2 - Mw**2) / (2 * Mp**2)
    print(f"    Implied chi_eff (if pure current mix): {chi_eff:+.4f} (Hoferichter18), {chi_pdg:+.4f} (PDG widths)")
    # Compare F_disc,s at Q^2 = 0.516 GeV^2 (ETMC cC211/cD211 orbit 10!)
    q2_et = 0.516
    fds_mm = +2 * delta_num * (1.0 / (Mw**2 + q2_et) - 1.0 / (Mp**2 + q2_et))
    # For pure current mixing: F_disc,s / F_conn = +2 * chi * Q^2 / (Mp^2 + Q^2)  [wait: check exact factor!]
    # Check F_cm_s / F_conn_l = (-c_s * chi * Q^2) / (c_l * (ms2 + Q^2)) = sqrt(2) * chi * Q^2 / (ms2 + Q^2)!
    fds_cm_exp = np.sqrt(2) * chi_eff * q2_et / (Mp**2 + q2_et)
    fds_cm_pdg = np.sqrt(2) * chi_pdg * q2_et / (Mp**2 + q2_et)
    print(f"    Predicted F_disc,s/F_conn at Q^2=0.516 GeV^2: mass-mix={fds_mm*100:+.2f}%, curr-mix(PDG)={fds_cm_pdg*100:+.2f}%, curr-mix(Hoferichter18)={fds_cm_exp*100:+.2f}% (ETMC cC211=+0.36%, cD211=+0.44%)")
    return {
        "delta_GeV2": delta_num,
        "dA_massmix_1e11": dA_mm,
        "r_phi_over_omega_massmix": r_mm_num,
        "r_phi_over_omega_pdg_mag": float(g_ratio * f_ratio),
        "r_phi_over_omega_hoferichter18": r_exp,
    }


def section2_lowQ2_and_bmw_check():
    print("\n=== 2. LOW-Q^2 F_disc(0,0) & BMW 2025 vs LIN 2025 vs MAINZ E250 ===")
    def cm_mm_2d(Q1s, Q2s, c0, c1, M, p=2.0):
        return (c0 + c1 * (Q1s + Q2s)) / ((1.0 + Q1s / M**2)**p * (1.0 + Q2s / M**2)**p)

    # BMW 2025 p0 points
    b_rows = [r for r in csv.DictReader(open(os.path.join(DATA, "bmw2025_tff_disc.csv"))) if r["frame"] == "p0"]
    Qb = np.array([float(r["Q2_GeV2"]) for r in b_rows])
    Q2Fb = np.array([float(r["Q2_Fdisc_GeV"]) for r in b_rows])
    eQ2Fb = np.array([float(r["err_GeV"]) for r in b_rows])

    out_bmw = {}
    for label, c0_fix, p_exp in [
        ("p2_free", None, 2.0),
        ("p2_c0=0", 0.0, 2.0),
        ("p2_c0=-3.4e-3", -3.4e-3, 2.0),
        ("p2.5_free", None, 2.5),
        ("p2.5_c0=0", 0.0, 2.5),
    ]:
        if c0_fix is None:
            popt, pcov = curve_fit(lambda q, c0, c1, M: q * cm_mm_2d(q, q, c0, c1, M, p_exp),
                                   Qb, Q2Fb, p0=[-0.001, -0.015, 0.77], sigma=eQ2Fb, absolute_sigma=True,
                                   bounds=([-0.02, -0.2, 0.3], [0.02, 0.05, 2.5]))
            c0, c1, M = popt
            ec0 = np.sqrt(pcov[0, 0])
            dof = len(Qb) - 3
        else:
            popt, pcov = curve_fit(lambda q, c1, M: q * cm_mm_2d(q, q, c0_fix, c1, M, p_exp),
                                   Qb, Q2Fb, p0=[-0.015, 0.77], sigma=eQ2Fb, absolute_sigma=True,
                                   bounds=([-0.2, 0.3], [0.05, 2.5]))
            c0, c1, M = c0_fix, popt[0], popt[1]
            ec0 = 0.0
            dof = len(Qb) - 2
        chi2 = float(np.sum(((Q2Fb - Qb * cm_mm_2d(Qb, Qb, c0, c1, M, p_exp)) / eQ2Fb)**2))
        dA = h.integrate_hlbl(h.F_BMW2025_zexp, lambda q1, q2, a=c0, b=c1, m=M, pe=p_exp: cm_mm_2d(q1, q2, a, b, m, pe),
                              nQ=64, ntau=36, Qmax=50.0)
        print(f"  BMW25 {label:14s}: c0={c0*1e3:+.3f}({ec0*1e3:.3f})e-3, M={M:.3f}, chi2/dof={chi2:.1f}/{dof}, dA={dA:+.3f} x10^-11")
        out_bmw[label] = {"c0": float(c0), "ec0": float(ec0), "c1": float(c1), "M": float(M), "chi2": chi2, "dof": dof, "dA": dA}

    # Check Mainz 2023 E250 p=2.0 vs p=2.5 (c0 free and c0=0)
    m_rows = list(csv.DictReader(open(os.path.join(DATA, "mainz2023_e250_ratio_dv.csv"))))
    qm = np.array([float(r["Q2_GeV2"]) for r in m_rows])
    rm = np.array([float(r["Fdisc_over_Fconn"]) for r in m_rows])
    erm = np.array([float(r["err"]) for r in m_rows])
    Fcm = h.F_BMW2025_zexp(qm, qm)
    fm, efm = rm * Fcm, erm * Fcm
    out_mz = {}
    for label, c0_fix, p_exp in [("p2_free", None, 2.0), ("p2_c0=0", 0.0, 2.0), ("p2.5_free", None, 2.5), ("p2.5_c0=0", 0.0, 2.5)]:
        if c0_fix is None:
            popt, pcov = curve_fit(lambda q, c0, c1, M: cm_mm_2d(q, q, c0, c1, M, p_exp),
                                   qm, fm, p0=[-0.004, -0.005, 0.9], sigma=efm, absolute_sigma=True,
                                   bounds=([-0.02, -0.2, 0.3], [0.02, 0.05, 2.5]))
            c0, c1, M = popt; ec0 = np.sqrt(pcov[0, 0]); dof = len(qm) - 3
        else:
            popt, pcov = curve_fit(lambda q, c1, M: cm_mm_2d(q, q, c0_fix, c1, M, p_exp),
                                   qm, fm, p0=[-0.015, 0.8], sigma=efm, absolute_sigma=True,
                                   bounds=([-0.2, 0.3], [0.05, 2.5]))
            c0, c1, M = c0_fix, popt[0], popt[1]; ec0 = 0.0; dof = len(qm) - 2
        chi2 = float(np.sum(((fm - cm_mm_2d(qm, qm, c0, c1, M, p_exp)) / efm)**2))
        dA = h.integrate_hlbl(h.F_BMW2025_zexp, lambda q1, q2, a=c0, b=c1, m=M, pe=p_exp: cm_mm_2d(q1, q2, a, b, m, pe),
                              nQ=64, ntau=36, Qmax=50.0)
        print(f"  MZ23  {label:14s}: c0={c0*1e3:+.3f}({ec0*1e3:.3f})e-3, M={M:.3f}, chi2/dof={chi2:.1f}/{dof}, dA={dA:+.3f} x10^-11")
        out_mz[label] = {"c0": float(c0), "ec0": float(ec0), "c1": float(c1), "M": float(M), "chi2": chi2, "dof": dof, "dA": dA}

    # Audit BMW25 p=2.0 with c0=-3.4e-3 vs free c0: Delta chi^2!
    dchi2_bmw_c0 = out_bmw["p2_c0=-3.4e-3"]["chi2"] - out_bmw["p2_free"]["chi2"]
    print(f"  BMW25 Delta chi^2 (forcing c0 = -3.4e-3 GeV^-1 vs free -0.57e-3): {dchi2_bmw_c0:.2f} ({np.sqrt(max(0, dchi2_bmw_c0)):.2f} sigma)")
    print(f"  BMW25 Delta chi^2 (forcing c0 = 0 vs free -0.57e-3): {out_bmw['p2_c0=0']['chi2'] - out_bmw['p2_free']['chi2']:.2f}")
    print(f"  MZ23  Delta chi^2 (forcing c0 = 0 vs free -4.19e-3): {out_mz['p2_c0=0']['chi2'] - out_mz['p2_free']['chi2']:.2f}")
    return {"bmw": out_bmw, "mainz_e250": out_mz}


def section3_lin_rslice_and_2608():
    print("\n=== 3. LIN 2025 r_cut=1.8 fm AUDIT (amu_rslice.pdf) & 2608.31024 CHECK ===")
    rows = list(csv.DictReader(open(os.path.join(DATA, "lin2025_amu_rslice.csv"))))
    out = {}
    for ser, scale in [("conn_64I", 1.0), ("10xdisc_64I", 0.1), ("10xdisc_24D", 0.1)]:
        sub = sorted([(float(r["r_fm"]), float(r["integrand_1e11_per_fm"]), float(r["err"])) for r in rows if r["series"] == ser])
        r = np.array([x[0] for x in sub])
        y = np.array([x[1] for x in sub]) * scale
        e = np.array([x[2] for x in sub]) * scale
        dr = float(np.median(np.diff(r)))
        # Riemann sum with uniform bin width dr (since plot shows discrete r-slices spaced by dr=0.208 fm!)
        m1 = r <= 1.8
        m2 = (r > 1.8) & (r <= 3.0)
        m3 = r > 1.8
        s_cut = float(np.sum(y[m1]) * dr)
        e_cut = float(np.sqrt(np.sum(e[m1]**2)) * dr)
        s_dip = float(np.sum(y[m2]) * dr)
        e_dip = float(np.sqrt(np.sum(e[m2]**2)) * dr)
        s_tail = float(np.sum(y[m3]) * dr)
        e_tail = float(np.sqrt(np.sum(e[m3]**2)) * dr)
        s_tot = float(np.sum(y) * dr)
        e_tot = float(np.sqrt(np.sum(e**2)) * dr)
        print(f"  {ser:12s} (dr={dr:.3f} fm): I[<=1.8]={s_cut:+.3f}({e_cut:.3f}), "
              f"I[1.8..3.0]={s_dip:+.3f}({e_dip:.3f}), I[>1.8]={s_tail:+.3f}({e_tail:.3f}), "
              f"I[all]={s_tot:+.3f}({e_tot:.3f}) x10^-11")
        out[ser] = {"dr_fm": dr, "I_le_1p8": [s_cut, e_cut], "I_1p8_3p0": [s_dip, e_dip], "I_gt_1p8": [s_tail, e_tail], "I_all": [s_tot, e_tot]}
    print("  NOTE: Error bars on I[1.8..3.0] assume uncorrelated bins (lower/rough bound on true correlated error).")
    s64, e64 = out["10xdisc_64I"]["I_1p8_3p0"]
    s24, e24 = out["10xdisc_24D"]["I_1p8_3p0"]
    print(f"  Notice BOTH 64I and 24D show a negative excursion at r=1.8..3.0 fm (I[1.8..3.0] = {s64:+.3f}({e64:.3f}) on 64I, {s24:+.3f}({e24:.3f}) on 24D)!")

    # Audit Lin 2025 C_7^{Wr} chiral-limit assumption vs Lin et al. 2026 (arXiv:2608.31024)
    # Exact PCAC relation (2608.31024 Eq. 12; Eq. 11 is Delta K = Delta K^{IS} + Delta K^{IB}):
    #   Delta K^{IS,tot} = K_hat^{(3)}(m_pi^2) - K_hat^{(3)}(0) = -(64/3) C_7^{Wr} m_pi^2 + O(m_pi^4).
    # For disc alone, K_hat^{(3),disc}(0) at m_pi=143.1 MeV can differ from K_0^{disc} by +c_0' m_pi^2
    # (canceled by -c_0' m_pi^2 in conn); the total (conn + disc) test eliminates this splitting!
    r_25 = 4.1 / 283.0
    er_25 = np.hypot(0.7 / 283.0, 4.1 * 1.6 / 283.0**2)
    c7_64i, ec7_64i = -0.77e-3, 0.07e-3
    k0 = 1.0 / (4.0 * np.pi**2)
    fac_c7 = (64.0 / 3.0) * (0.1431**2) / k0
    r_c7, er_c7 = -fac_c7 * c7_64i, fac_c7 * ec7_64i
    r_26, er_26 = -0.0014, 0.0020
    tens = (r_25 - r_26) / np.hypot(er_25, er_26)
    tens_c7 = (r_c7 - r_26) / np.hypot(er_c7, er_26)
    # Cross-checks for conn and tot (conn + disc, free of c_0' m_pi^2 splitting!)
    c7_checks = {}
    for lbl, c7v, ec7v, m26, em26 in [
        ("conn_lin25", -0.61e-3, 0.11e-3, 0.0036, 0.0016),
        ("disc_lin25_64I", -0.77e-3, 0.07e-3, -0.0014, 0.0020),
        ("tot_lin25", -1.38e-3, 0.13e-3, 0.0022, 0.0026),
        ("tot_mainz19", +0.16e-3, 0.18e-3, 0.0022, 0.0026),
    ]:
        pv, epv = -fac_c7 * c7v, fac_c7 * ec7v
        sg = (pv - m26) / np.hypot(epv, em26)
        c7_checks[lbl] = {"pred_pct": [float(pv * 100), float(epv * 100)],
                          "meas_2608_pct": [float(m26 * 100), float(em26 * 100)],
                          "sigma": float(sg)}
    print(f"\n  Audit of Lin 2025 C_7^{{Wr}} vs Lin et al. 2026 (arXiv:2608.31024, 24D, m_pi=143.1 MeV):")
    print(f"    disc (24D F_d/F_c, assuming K_0^d=0): {r_25*100:+.2f}({er_25*100:.2f})% vs -0.14(0.20)% -> {tens:+.2f} sigma")
    for lbl, d in c7_checks.items():
        print(f"    {lbl:16s}: pred={d['pred_pct'][0]:+.2f}({d['pred_pct'][1]:.2f})% vs 2608 {d['meas_2608_pct'][0]:+.2f}({d['meas_2608_pct'][1]:.2f})% -> {d['sigma']:+.2f} sigma")
    print(f"    (Expected O(m_pi^2/(m_K^2-m_pi^2)) shift of 1.4% SU(3)-breaking term: {1.4*0.1431**2/(0.495**2-0.1431**2):.2f}%)")
    out["lin2025_c7w_audit_sigma"] = float(tens)
    out["lin2025_c7w_64i_audit_sigma"] = float(tens_c7)
    out["lin2025_c7w_pred_24D_pct"] = [float(r_c7 * 100), float(er_c7 * 100)]
    out["c7w_2608_checks"] = c7_checks
    return out


def section4_amu_impact():
    print("\n=== 4. IMPACT ON a_mu^{pi0-pole} (RELATIVE TO WP25 & DISPERSIVE) ===")
    # WP25 v3 (arXiv:2505.21476v3, Sec. 6.3.3 footnote):
    #   With final Lin 2025: a_mu^{pi0-pole} = 59.4(0.9)_stat(1.1)_syst(1.5)_disc [2.1]_tot x 10^-11
    #   (connected-only central value = 59.4)
    #   Dispersive (Hoferichter et al. 2018): 62.6^{+3.0}_{-2.5} x 10^-11
    a_conn = 59.4
    e_conn = np.hypot(0.9, 1.1)  # 1.42
    a_disp = 62.6
    e_disp_lo = 2.5
    scenarios = [
        ("Negative: Mainz19+BMW25 pool", -1.29, 0.18),
        ("Negative: BMW25 cont. alone", -1.33, 0.19),
        ("Negative: |Lin25 64I| (r<=1.8)", -1.59, 0.10),
        ("Negative: BMW25 p=2.0 (a=0.064)", -0.95, 0.18),
        ("Negative: Mainz23 E250 p=2.0", -1.84, 0.25),
        ("Positive: Lin25 64I (published)", +1.59, 0.10),
    ]
    for lbl, d, ed in scenarios:
        tot = a_conn + d
        etot = np.hypot(e_conn, ed)
        # Tension vs dispersive 62.6 - 2.5
        t_disp = (a_disp - tot) / np.hypot(etot, e_disp_lo)
        print(f"  {lbl:34s}: dA={d:+.2f}({ed:.2f}) -> a_mu={tot:.2f}({etot:.2f}) x10^-11  (tension vs Disp18: {t_disp:.2f} sigma)")


if __name__ == "__main__":
    s1 = section1_omega_phi_sympy()
    s2 = section2_lowQ2_and_bmw_check()
    s3 = section3_lin_rslice_and_2608()
    section4_amu_impact()
    out_all = {"omega_phi": s1, "lowQ2_fits": s2, "lin_rslice_and_2608": s3}
    with open(os.path.join(DATA, "pheno_and_systematics.json"), "w") as f:
        json.dump(out_all, f, indent=2)
    print("\nSaved data/pheno_and_systematics.json")
