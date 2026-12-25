#!/usr/bin/env python3
"""
Rigorous verification suite + publication-grade plots for PC-012441:
  1. Cauchy argument-principle pole count on ALL 8 Riemann sheets of (I=0, J=0)
     in the exact SU(3) chiral limit (proving zero missed poles in the lower-half sqrt(s)-plane).
  2. 50-digit mpmath independent verification of exact closed-form chiral-limit poles
     and rigorous lower bounds on |sqrt(s_p)|.
  3. Quadrature convergence table (n_gl = 8, 12, 16, 24, 32, 48, 64), chiral-limit
     mass-sequence convergence (M0 = 50 -> 0.2 MeV vs M0 = 0), and Monte Carlo
     sample-size convergence (N = 200, 1000, 5000, 10000).
  4. Stationary maximum of Re(sqrt(s_1))/F0 vs A_1(mu=4 pi F0) and exact chiral-mass
     approach along the SU(3)_F symmetric line (M0 = 0..413 MeV) + f0(980) Sheet-V check.
  5. Three summary figures in submission/PC-012441/.
"""

import cmath
import json
import math
import sys
import numpy as np
import mpmath as mp
from scipy import optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "submission/PC-012441")
import su3_chpt_iam as iam
import analyze_chiral_poles as acp
import nnlo_su2_check as su2
import dchpt_comparison as dch


def cauchy_winding_count(fn, re_lo, re_hi, im_lo, im_hi, n_per_side=300):
    """
    Compute (1 / (2 pi i)) oint (f'(E)/f(E)) dE around the rectangle
    [re_lo, re_hi] x [im_lo, im_hi] using adaptive unwrapped phase of f(E).
    Also reports min |f| along contour to verify no pole/zero sits on boundary.
    """
    pts = []
    # Counter-clockwise rectangle
    for x in np.linspace(re_lo, re_hi, n_per_side, endpoint=False):
        pts.append(complex(x, im_lo))
    for y in np.linspace(im_lo, im_hi, n_per_side, endpoint=False):
        pts.append(complex(re_hi, y))
    for x in np.linspace(re_hi, re_lo, n_per_side, endpoint=False):
        pts.append(complex(x, im_hi))
    for y in np.linspace(im_hi, im_lo, n_per_side, endpoint=False):
        pts.append(complex(re_lo, y))
    vals = np.array([fn(z) for z in pts], dtype=complex)
    vals = np.append(vals, vals[0])
    dphases = np.angle(vals[1:] / vals[:-1])
    max_step = float(np.max(np.abs(dphases)))
    min_abs = float(np.min(np.abs(vals)))
    wind = float(np.sum(dphases) / (2.0 * math.pi))
    return wind, max_step, min_abs


def mpmath_verify_chiral_poles():
    """Independent 50-digit mpmath evaluation of exact closed-form singlet, 8_s, 8_a poles."""
    mp.mp.dps = 50
    F0 = mp.mpf("0.080")
    mu = mp.mpf("0.770")
    L1 = mp.mpf("0.56e-3")
    L2 = mp.mpf("1.21e-3")
    L3 = mp.mpf("-2.79e-3")
    pi = mp.pi

    res = {}
    for rep, guess in [("1", mp.mpc("0.312", "-0.145")), ("8_s", mp.mpc("0.422", "-0.325")), ("8_a", mp.mpc("0.678", "-0.130"))]:
        c = acp.CHIRAL_COEFFS[rep]
        al = mp.mpf(str(c["alpha"]))
        # Exact rational coefficients
        rats = {
            "1": (mp.mpf(3)/2, mp.mpf(9)/4, mp.mpf(7)/8, mp.mpf(104)/3, mp.mpf(16), mp.mpf(124)/9, mp.mpf(51)/16),
            "8_s": (mp.mpf(3)/4, mp.mpf(9)/16, mp.mpf(1)/16, mp.mpf(8)/3, mp.mpf(16)/3, mp.mpf(32)/9, mp.mpf(17)/32),
            "8_a": (mp.mpf(1)/4, mp.mpf(1)/16, -mp.mpf(1)/16, -mp.mpf(4)/3, mp.mpf(2)/3, -mp.mpf(1), mp.mpf(1)/24),
        }[rep]
        al, bR, bL, c1, c2, c3, d = rats
        A = d + 16 * pi**2 * (c1 * L1 + c2 * L2 + c3 * L3)
        def f(E):
            s = E**2
            t2 = al * s / (16 * pi * F0**2)
            LR = mp.log(-s / mu**2)
            LL = mp.log(s / mu**2)
            t4 = s**2 / (pi * (16 * pi * F0**2)**2) * (A - bR * LR - bL * LL)
            return 1 - t4 / t2 - 2j * t2
        root = mp.findroot(f, guess)
        # Also verify mu-independence at mu2 = 1.5 GeV!
        mu2 = mp.mpf("1.500")
        fac = mp.log(mu2 / mu) / (16 * pi**2)
        A2 = d + 16 * pi**2 * (c1 * (L1 - mp.mpf(3)/32 * fac) + c2 * (L2 - mp.mpf(3)/16 * fac) + c3 * L3)
        def f2(E):
            s = E**2
            t2 = al * s / (16 * pi * F0**2)
            t4 = s**2 / (pi * (16 * pi * F0**2)**2) * (A2 - bR * mp.log(-s / mu2**2) - bL * mp.log(s / mu2**2))
            return 1 - t4 / t2 - 2j * t2
        mu_err = abs(f2(root))
        res[rep] = (str(mp.nstr(root.real * 1000, 15)), str(mp.nstr(-root.imag * 1000, 15)), float(mu_err))
        print(f"  mpmath 50-digit {rep:3s}: {mp.nstr(root.real*1000, 12)} - {mp.nstr(-root.imag*1000, 12)}i MeV  (|f_mu2|={float(mu_err):.2e})")
    return res


def main():
    L = iam.LEC_SETS["GNP02_fit"]["L"]
    mu = 0.770
    F0 = 0.080

    print("=" * 72)
    print("1. CAUCHY ARGUMENT-PRINCIPLE POLE COUNT ON ALL 8 RIEMANN SHEETS (M0 = 0)")
    print("=" * 72)
    print("   Domain: Re sqrt(s) in [1, 1200] MeV, Im sqrt(s) in [-700, -1] MeV")
    print("   (Note: det M_red has poles at det(T2)=0? No, T2=s/(16pi F0^2) D => det T2=0 ONLY at s=0!")
    print("    Outside s=0, det M_red is strictly holomorphic in Im(s)<0, Re(s)>0, so winding = #zeros = #poles!)")
    winding_results = {}
    for eps in [(0,0,0), (1,0,0), (1,1,0), (0,1,0), (1,1,1), (0,1,1), (0,0,1), (1,0,1)]:
        fn = lambda E, e=eps: acp.chiral_denom_matrix_sheet(E, F0, L, mu, e)
        w, mstep, mabs = cauchy_winding_count(fn, 0.001, 1.200, -0.700, -0.001, n_per_side=300)
        # Double resolution check if max phase step > 0.35
        if mstep > 0.35:
            w, mstep, mabs = cauchy_winding_count(fn, 0.001, 1.200, -0.700, -0.001, n_per_side=800)
        print(f"  Sheet {str(eps):9s}: winding = {w:+6.4f}  (max_dphi={mstep:.3f} rad, min|det|={mabs:.3e})")
        winding_results[str(eps)] = {"winding": w, "max_dphi": mstep, "min_abs": mabs}

    # Check also an ultra-small box near origin [0.0001, 0.200] x [-0.200, -0.0001] on Sheet V!
    w_o, ms_o, ma_o = cauchy_winding_count(
        lambda E: acp.chiral_denom_matrix_sheet(E, F0, L, mu, (1,1,1)),
        0.0001, 0.200, -0.200, -0.0001, n_per_side=300
    )
    print(f"  Sheet (1,1,1) near-origin [0.1, 200]x[-200,-0.1] MeV: winding = {w_o:+.4f} (max_dphi={ms_o:.3f})")

    print("\n" + "=" * 72)
    print("2. 50-DIGIT MPMATH INDEPENDENT VERIFICATION")
    print("=" * 72)
    mp_res = mpmath_verify_chiral_poles()

    print("\n" + "=" * 72)
    print("3. CONVERGENCE TABLES (QUADRATURE n_gl, CHIRAL LIMIT M0->0, MC SIZE N)")
    print("=" * 72)
    print("\n3A. Gauss-Legendre quadrature convergence (GNP02_fit, Phys Sheet II sigma & SU3F(140) Sheet V):")
    Mpi_p, MK_p = 0.13957, 0.4957
    Meta_p = iam.gmo_eta_mass(Mpi_p, MK_p)
    conv_gl = []
    for n in [8, 12, 16, 24, 32, 48, 64]:
        rp = acp.find_root_2d(lambda E, ng=n: iam.iam_denom_det(*iam.T2_T4_matrix_I0J0(E**2, Mpi_p, MK_p, Meta_p, 0.0924, L, mu, ng), E**2, [(Mpi_p,Mpi_p),(MK_p,MK_p),(Meta_p,Meta_p)], (1,0,0)), 0.443 - 0.219j)
        rs = acp.find_root_2d(lambda E, ng=n: iam.iam_denom_det(*iam.T2_T4_matrix_I0J0(E**2, 0.14, 0.14*1.001, iam.gmo_eta_mass(0.14, 0.14*1.001), 0.080, L, mu, ng), E**2, [(0.14,0.14),(0.14*1.001,0.14*1.001),(iam.gmo_eta_mass(0.14,0.14*1.001),iam.gmo_eta_mass(0.14,0.14*1.001))], (1,1,1)), 0.34 - 0.11j)
        print(f"  n_gl={n:2d}: Phys II = {rp.real*1000:.6f} {rp.imag*1000:+.6f}i MeV  |  SU3F(140) V = {rs.real*1000:.6f} {rs.imag*1000:+.6f}i MeV")
        conv_gl.append({"n_gl": n, "phys_II": [rp.real*1000, -rp.imag*1000], "su3f_V": [rs.real*1000, -rs.imag*1000]})

    print("\n3B. Exact SU(3)_F mass-limit convergence M0 -> 0 (GNP02_fit, F0 = 80 MeV, Sheet V singlet 1):")
    # Also compute full SU(3)_F symmetric trajectory from M0 = 413 MeV down to 0!
    conv_m0 = []
    exact_1 = acp.find_root_2d(lambda E: acp.chiral_iam_denom_irrep(E, F0, L, mu, "1", 1), 0.312 - 0.145j)
    for M0_m in [412.7, 300.0, 200.0, 140.0, 100.0, 70.0, 50.0, 30.0, 20.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2, 0.0]:
        if M0_m == 0.0:
            rt = exact_1
        else:
            m0 = M0_m / 1000.0
            mk = m0 * 1.0005
            me = iam.gmo_eta_mass(m0, mk)
            mlist = [(m0, m0), (mk, mk), (me, me)]
            guess = 0.312 - 0.145j if M0_m < 100 else (0.45 - 0.05j if M0_m > 350 else 0.35 - 0.12j)
            rt = acp.find_root_2d(lambda E, m0=m0, mk=mk, me=me, ml=mlist: iam.iam_denom_det(*iam.T2_T4_matrix_I0J0(E**2, m0, mk, me, F0, L, mu, 24), E**2, ml, (1,1,1)), guess)
            if rt is None:
                rs = acp.find_all_roots_grid(lambda E, m0=m0, mk=mk, me=me, ml=mlist: iam.iam_denom_det(*iam.T2_T4_matrix_I0J0(E**2, m0, mk, me, F0, L, mu, 16), E**2, ml, (1,1,1)), (0.2, 0.7), (-0.3, -0.001), 12, 10)
                rt = min(rs, key=lambda z: abs(z - exact_1)) if rs else None
        diff = abs(rt - exact_1) * 1000 if rt else float("nan")
        print(f"  M0={M0_m:5.1f} MeV: 1(V) = {rt.real*1000:7.3f} {rt.imag*1000:+7.3f}i MeV  |  |E - E(0)| = {diff:8.4f} MeV")
        conv_m0.append({"M0_MeV": M0_m, "m_MeV": rt.real*1000, "hG_MeV": -rt.imag*1000, "diff_MeV": diff})

    print("\n3C. Monte Carlo sample-size convergence (GNP02_ChPT — widest errors, F0 = 80 MeV):")
    d_mc = iam.LEC_SETS["GNP02_ChPT"]
    conv_mc = []
    for N_mc in [200, 1000, 5000, 10000]:
        rng = np.random.default_rng(123)
        ms, gs = [], []
        for _ in range(N_mc):
            Ls = {i: d_mc["L"][i] + rng.normal(0.0, d_mc["dL"][i]) for i in (1, 2, 3)}
            rt = acp.find_root_2d(lambda E, Ls=Ls: acp.chiral_iam_denom_irrep(E, 0.080, Ls, 0.770, "1", 1), 0.30 - 0.17j)
            if rt is not None and rt.real > 0.01 and rt.imag < -0.001:
                ms.append(rt.real * 1000)
                gs.append(-rt.imag * 1000)
        ma, ga = np.array(ms), np.array(gs)
        mq = np.percentile(ma, [16, 50, 84])
        gq = np.percentile(ga, [16, 50, 84])
        print(f"  N={N_mc:5d} (ok={len(ms):5d}): m={mq[1]:.2f} (+{mq[2]-mq[1]:.2f}/-{mq[1]-mq[0]:.2f}), "
              f"hG={gq[1]:.2f} (+{gq[2]-gq[1]:.2f}/-{gq[1]-gq[0]:.2f}) MeV")
        conv_mc.append({"N": N_mc, "ok": len(ms), "m_16_50_84": mq.tolist(), "hG_16_50_84": gq.tolist()})

    print("\n3D. NNLO SU(2) quadrature convergence (BCEGS_SetI, Mpi=2 MeV, F=86.2 MeV):")
    lb1, lb2, lb3, lb4 = -1.7, 6.1, 2.9, 4.3
    r_R = (-0.6e-4, 1.3e-4, -1.7e-4, -1.0e-4, 1.1e-4, 0.3e-4)
    l1 = su2.lbar_to_lr(lb1, su2.GAM[1], 0.13957, 1.0)
    l2 = su2.lbar_to_lr(lb2, su2.GAM[2], 0.13957, 1.0)
    l3 = su2.lbar_to_lr(lb3, su2.GAM[3], 0.13957, 1.0)
    l4 = su2.lbar_to_lr(lb4, su2.GAM[4], 0.13957, 1.0)
    for ng in [8, 12, 16, 24, 32, 48]:
        r6 = su2.find_root(lambda E, n=ng: su2.iam_denom(E, 0.002, 0.0862, l1, l2, l3, l4, r_R, 1.0, order=6, n_gl=n), 0.427 - 0.277j)
        print(f"  n_gl={ng:2d}: O(p^6) SU(2) CL = {r6.real*1000:.6f} {r6.imag*1000:+.6f}i MeV")

    print("\n" + "=" * 72)
    print("4. EXACT STATIONARY MAXIMUM OF Re(sqrt(s_1))/F0 vs A_1(mu = 4 pi F0)")
    print("=" * 72)
    # Rewrite chiral-limit singlet equation at mu = 4 pi F0!
    #   z = s / (4 pi F0)^2,  t4/t2 = (z / alpha) * [ A1_4pi - bR log(-z) - bL log(z) ]
    #   where A1_4pi = d + 16 pi^2 (c1 L1^r(4pi F0) + c2 L2^r(4pi F0) + c3 L3)
    #   So sqrt(s_p) / (4 pi F0) = sqrt(z_p(A1_4pi)) is STRICTLY UNIVERSAL (independent of F0 and mu)!
    c1 = acp.CHIRAL_COEFFS["1"]
    def f_univ(w, A1_val):
        z = w**2
        return 1.0 - (z / c1["alpha"]) * (A1_val - c1["bR"] * cmath.log(-z) - c1["bL"] * cmath.log(z)) - 2j * math.pi * c1["alpha"] * z

    A1_grid = np.linspace(-10.0, 40.0, 501)
    w_re, w_im = [], []
    w_cur = 0.30 - 0.14j
    # Trace from A1 = 2 upward and downward
    w_pos, A_pos = [], []
    wc = acp.find_root_2d(lambda w: f_univ(w, 2.0), 0.30 - 0.14j)
    # Cross-check against F0=80, GNP02_fit!
    L_4pi = iam.run_L(L, 0.770, 4.0 * math.pi * 0.080)
    A1_gnp_4pi = c1["d"] + 16 * math.pi**2 * (c1["c1"] * L_4pi[1] + c1["c2"] * L_4pi[2] + c1["c3"] * L_4pi[3])
    w_gnp = acp.find_root_2d(lambda w: f_univ(w, A1_gnp_4pi), 0.31 - 0.14j)
    E_gnp_u = w_gnp * 4.0 * math.pi * 0.080 * 1000.0
    print(f"  Cross-check universal eq (GNP02_fit, A1(4pi*80)={A1_gnp_4pi:.4f}): {E_gnp_u.real:.4f}{E_gnp_u.imag:+.4f}i MeV")

    # Find exact maximum of Re(w(A1))!
    def neg_re_w(A1_v):
        rt = acp.find_root_2d(lambda w: f_univ(w, float(A1_v)), 0.31 - 0.14j)
        return -rt.real if rt else 0.0
    opt = optimize.minimize_scalar(neg_re_w, bounds=(-2.0, 8.0), method="bounded", options={"xatol": 1e-10})
    w_max = acp.find_root_2d(lambda w: f_univ(w, opt.x), 0.31 - 0.14j)
    print(f"  EXACT GLOBAL MAX of Re(sqrt(s_1))/F0: A1*(4pi F0) = {opt.x:.5f}")
    print(f"    w* = {w_max.real:.6f} {w_max.imag:+.6f}i   =>   sqrt(s_1)* / F0 = {w_max.real*4*math.pi:.5f} {w_max.imag*4*math.pi:+.5f}i")
    print(f"    At F0 = 70 MeV: max m_sigma = {w_max.real*4*math.pi*70:.2f} MeV")
    print(f"    At F0 = 80 MeV: max m_sigma = {w_max.real*4*math.pi*80:.2f} MeV")
    print(f"    At F0 = 86 MeV: max m_sigma = {w_max.real*4*math.pi*86:.2f} MeV")

    # Also compute universal curve across A1 in [-10, 30]
    A_scan = np.linspace(-10.0, 30.0, 201)
    u_re, u_im = [], []
    wg = w_max
    for av in sorted(A_scan, key=lambda v: abs(v - opt.x)):
        pass
    # Clean trace up from opt.x and down from opt.x
    A_up = np.linspace(opt.x, 30.0, 120)
    A_dn = np.linspace(opt.x, -10.0, 80)
    up_w, dn_w = [], []
    wc = w_max
    for av in A_up:
        rt = acp.find_root_2d(lambda w, a=av: f_univ(w, a), wc)
        if rt: wc = rt; up_w.append((av, rt.real * 4 * math.pi, -rt.imag * 4 * math.pi))
    wc = w_max
    for av in A_dn:
        rt = acp.find_root_2d(lambda w, a=av: f_univ(w, a), wc)
        if rt: wc = rt; dn_w.append((av, rt.real * 4 * math.pi, -rt.imag * 4 * math.pi))
    curve = sorted(dn_w[1:] + up_w, key=lambda t: t[0])

    # Check A1(4pi*80) for all 10 LEC sets!
    lec_pts = []
    for name, d in iam.LEC_SETS.items():
        L4 = iam.run_L(d["L"], d["mu"], 4.0 * math.pi * 0.080)
        a4 = c1["d"] + 16 * math.pi**2 * (c1["c1"] * L4[1] + c1["c2"] * L4[2] + c1["c3"] * L4[3])
        rt = acp.find_root_2d(lambda w, a=a4: f_univ(w, a), w_max)
        lec_pts.append((name, a4, rt.real * 4 * math.pi, -rt.imag * 4 * math.pi))

    # Print exact f0(980) Sheet-V pole at physical point for GNP02_fit too
    print("\n5. Physical-point Sheet-V f0(980) shadow pole search (GNP02_fit, fpi=92.4):")
    Mpi_p, MK_p = 0.13957, 0.4957
    Meta_p = iam.gmo_eta_mass(Mpi_p, MK_p)
    rs_V = acp.find_all_roots_grid(
        lambda E: iam.iam_denom_det(*iam.T2_T4_matrix_I0J0(E**2, Mpi_p, MK_p, Meta_p, 0.0924, L, mu, 16), E**2, [(Mpi_p,Mpi_p),(MK_p,MK_p),(Meta_p,Meta_p)], (1,1,1)),
        (0.30, 1.05), (-0.45, -0.01), 16, 12
    )
    print("  All Sheet-V poles (GNP02_fit, fpi=92.4):", [f"{z.real*1000:.1f}{z.imag*1000:+.1f}i" for z in rs_V])
    # Also check Sheet V for BE14_p4 (closer to 2606.14634 Fig. 6!)
    L_be = iam.LEC_SETS["BE14_p4"]["L"]
    rs_V_be = acp.find_all_roots_grid(
        lambda E: iam.iam_denom_det(*iam.T2_T4_matrix_I0J0(E**2, Mpi_p, MK_p, Meta_p, 0.0924, L_be, mu, 16), E**2, [(Mpi_p,Mpi_p),(MK_p,MK_p),(Meta_p,Meta_p)], (1,1,1)),
        (0.30, 1.05), (-0.45, -0.01), 16, 12
    )
    print("  All Sheet-V poles (BE14_p4,   fpi=92.4):", [f"{z.real*1000:.1f}{z.imag*1000:+.1f}i" for z in rs_V_be])

    # Save rigor data
    rigor_out = {
        "winding_all_8_sheets": winding_results,
        "near_origin_winding_V": w_o,
        "mpmath_50digit": mp_res,
        "conv_gl": conv_gl,
        "conv_m0": conv_m0,
        "conv_mc": conv_mc,
        "universal_max": {"A1_star_4piF0": float(opt.x), "m_over_F0": float(w_max.real * 4 * math.pi), "hG_over_F0": float(-w_max.imag * 4 * math.pi)},
    }
    with open("submission/PC-012441/rigor_summary.json", "w") as fp:
        json.dump(rigor_out, fp, indent=2)

    # =========================================================================
    # GENERATE THREE PUBLICATION-GRADE FIGURES
    # =========================================================================
    plt.rcParams.update({"font.size": 10.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # Fig 1: Complex-plane trajectories (Paths A, B, C, D + LO dChPT contrast)
    try:
        tdata = json.load(open("submission/PC-012441/trajectories_data.json"))
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.8))
        # Left: fixed f_pi = 92.4 MeV showing Paths A, B, C, D on Sheets II and V
        for key, lbl, col, ls in [
            ("PathA_2606_sigma_II", "Sheet II, Path A ($m_s\\to m_{ud}$ then $0$)", "#d95f02", "--"),
            ("PathC_SU2first_sigma_II", "Sheet II, Path C ($m_{ud}\\to 0$ then $m_s\\to 0$)", "#e6ab02", ":"),
            ("PathA_2606_sigma_V", "Sheet V, Path A ($m_s\\to m_{ud}$ then $0$)", "#1b9e77", "-"),
            ("PathB_ray_sigma_V", "Sheet V, Path B (ray $\\lambda m_q\\to 0$)", "#7570b3", "-."),
            ("PathD_TrM_sigma_V", "Sheet V, Path D ($\\mathrm{Tr}\\mathcal{M}=C$ then $0$)", "#66a61e", ":"),
        ]:
            if key in tdata["fixed"]:
                tr = tdata["fixed"][key]
                ax1.plot([p["m_MeV"] for p in tr], [-p["hG_MeV"] for p in tr], color=col, ls=ls, lw=1.9, label=lbl)
                ax1.scatter([tr[0]["m_MeV"]], [-tr[0]["hG_MeV"]], color=col, s=42, zorder=5)
                ax1.scatter([tr[-1]["m_MeV"]], [-tr[-1]["hG_MeV"]], color=col, marker="s", s=46, zorder=5)
        ax1.axhline(0, color="k", lw=0.7, ls=":")
        ax1.set_xlim(0, 560); ax1.set_ylim(-310, 15)
        ax1.set_xlabel(r"$\mathrm{Re}\sqrt{s_\sigma}$ (MeV)")
        ax1.set_ylabel(r"$\mathrm{Im}\sqrt{s_\sigma}$ (MeV)")
        ax1.set_title(r"SU(3) ChPT-IAM Paths (fixed $f_\pi = 92.4$ MeV)")
        ax1.legend(fontsize=7.6, loc="lower left")

        # Right: SU(3)_F symmetric line M0 = 0..413 MeV (F0 = 80 MeV): UChPT vs LO dChPT dilaton!
        ddata = json.load(open("submission/PC-012441/dchpt_results.json"))
        ax2.plot([p["m_MeV"] for p in conv_m0], [-p["hG_MeV"] for p in conv_m0], "o-", color="#1b9e77", lw=2.0, ms=4.5,
                 label=r"SU(3) ChPT-IAM ($\mathbf{1}$, Sheet V, $F_0=80$ MeV)")
        dt = ddata["dchpt_traj_F0_80"]
        ax2.plot([0] + [p["m_MeV"] for p in dt], [0] + [-p["hG_MeV"] for p in dt], "s--", color="#e7298a", lw=2.0, ms=4.5,
                 label=r"LO d$\chi$PT dilaton ($\gamma_*=1, F_D=F_0=80$ MeV)")
        ax2.scatter([exact_1.real*1000], [exact_1.imag*1000], color="#1b9e77", marker="*", s=160, zorder=6,
                    label=r"Chiral limit: $312.0 - 144.7i$ MeV")
        ax2.scatter([0], [0], color="#e7298a", marker="*", s=160, zorder=6,
                    label=r"Massless dilaton limit: $0 - 0i$ MeV")
        # Mark M0 = 140 MeV and 50 MeV
        for p in conv_m0:
            if p["M0_MeV"] in (412.7, 140.0, 0.0):
                ax2.annotate(f"$M_0$={p['M0_MeV']:.0f}", (p["m_MeV"], -p["hG_MeV"]), textcoords="offset points", xytext=(5, 4), fontsize=7.5, color="#1b9e77")
        for p in dt:
            if p["M0_MeV"] in (140.0, 50.0):
                ax2.annotate(f"$M_0$={p['M0_MeV']:.0f}", (p["m_MeV"], -p["hG_MeV"]), textcoords="offset points", xytext=(5, -10), fontsize=7.5, color="#e7298a")
        ax2.axhline(0, color="k", lw=0.7, ls=":")
        ax2.set_xlim(-15, 560); ax2.set_ylim(-210, 18)
        ax2.set_xlabel(r"$\mathrm{Re}\sqrt{s_\sigma}$ (MeV)")
        ax2.set_ylabel(r"$\mathrm{Im}\sqrt{s_\sigma}$ (MeV)")
        ax2.set_title(r"SU(3)$_F$ Line ($M_\pi=M_K=M_\eta=M_0\to 0$): UChPT vs d$\chi$PT")
        ax2.legend(fontsize=7.6, loc="lower left")
        fig.tight_layout()
        fig.savefig("submission/PC-012441/fig1_trajectories_su3.png")
        plt.close(fig)
        print("  Saved submission/PC-012441/fig1_trajectories_su3.png")
    except Exception as e:
        print("  WARN fig1:", e)

    # Fig 2: Universal curve sqrt(s_1)/F0 vs A_1(4 pi F0) + 10 LEC sets + elementary-dilaton limit
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6))
    as_ = [t[0] for t in curve]
    ax1.plot(as_, [t[1] for t in curve], color="#1f78b4", lw=2.2, label=r"$\mathrm{Re}\sqrt{s_{\mathbf{1}}}/F_0$")
    ax1.plot(as_, [t[2] for t in curve], color="#e31a1c", lw=2.2, ls="--", label=r"$-\mathrm{Im}\sqrt{s_{\mathbf{1}}}/F_0 = \Gamma_{\mathbf{1}}/(2F_0)$")
    for name, a4, mr, gi in lec_pts:
        ax1.scatter([a4], [mr], color="#1f78b4", s=26, zorder=5)
        ax1.scatter([a4], [gi], color="#e31a1c", s=26, marker="s", zorder=5)
    ax1.axvspan(min(p[1] for p in lec_pts), max(p[1] for p in lec_pts), color="#33a02c", alpha=0.14, label="10 published LEC sets")
    ax1.axhline(w_max.real * 4 * math.pi, color="#1f78b4", lw=0.8, ls=":")
    ax1.set_xlim(-10, 30); ax1.set_ylim(0, 4.6)
    ax1.set_xlabel(r"$A_{\mathbf{1}}(\mu = 4\pi F_0) = \frac{51}{16} + 16\pi^2(\frac{104}{3}L_1^r + 16L_2^r + \frac{124}{9}L_3)$")
    ax1.set_ylabel(r"Pole coordinates / $F_0$")
    ax1.set_title(r"Universal SU(3) Chiral-Limit Singlet Pole vs $A_{\mathbf{1}}(4\pi F_0)$")
    ax1.legend(fontsize=8.2, loc="upper right")

    # Right: zoom on complex plane showing 10 LEC sets + exclusion disk + LO N/D + NNLO SU(2)
    th = np.linspace(-math.pi/2, 0, 200)
    Emin = acp.rigorous_no_zero_pole_bound(0.080, L, 0.770, "1", 1) * 1000.0
    ax2.fill_between(Emin * np.cos(th), Emin * np.sin(th), 0, color="#fb9a99", alpha=0.25, label=rf"Rigorous exclusion $|\sqrt{{s}}|< {Emin:.0f}$ MeV (GNP02)")
    ax2.plot([t[1]*80 for t in curve], [-t[2]*80 for t in curve], color="#1f78b4", lw=1.4, alpha=0.6, label=r"IAM locus ($A_{\mathbf{1}}\in[-10,30]$, $F_0=80$)")
    for name, a4, mr, gi in lec_pts:
        ax2.scatter([mr*80], [-gi*80], color="#1b9e77", s=34, zorder=6)
    ax2.scatter([325.5, 324.1, 320.1, 314.2, 307.3], [-164.0, -144.7, -127.1, -111.8, -98.6],
                color="#ff7f00", marker="^", s=36, zorder=5, label=r"LO N/D ($a(1\mathrm{GeV})=-1$ to $-3$)")
    ax2.scatter([353.8], [-273.6], color="#6a3d9a", marker="D", s=45, zorder=6, label=r"SU(2) NNLO $O(p^6)$ CL ($F=80$)")
    ax2.scatter([415.0], [-218.0], color="#a65628", marker="v", s=45, zorder=6, label=r"SU(3) Sheet II CL (GNP02, $F_0=80$)")
    ax2.axhline(0, color="k", lw=0.7, ls=":")
    ax2.set_xlim(0, 460); ax2.set_ylim(-310, 12)
    ax2.set_xlabel(r"$\mathrm{Re}\sqrt{s_\sigma}$ (MeV)")
    ax2.set_ylabel(r"$\mathrm{Im}\sqrt{s_\sigma}$ (MeV)")
    ax2.set_title(r"Chiral-Limit Singlet Pole Map ($F_0 = 80$ MeV)")
    ax2.legend(fontsize=7.3, loc="lower left")
    fig.tight_layout()
    fig.savefig("submission/PC-012441/fig2_chiral_poles_and_A1.png")
    plt.close(fig)
    print("  Saved submission/PC-012441/fig2_chiral_poles_and_A1.png")

    # Fig 3: dChPT threshold parameters (a00, b00) vs (FD/F0, mD) compared to CGL2001
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5))
    fdr = np.linspace(0.8, 3.0, 120)
    for mD, col, ls, lbl in [
        (0.45, "#e31a1c", "-", "$m_D = 450$ MeV"),
        (0.60, "#ff7f00", "-.", "$m_D = 600$ MeV"),
        (1.00, "#1f78b4", "--", "$m_D = 1000$ MeV"),
    ]:
        a00s = [dch.pipi_threshold_dchpt(0.0924, r * 0.0924, mD)["a00"] for r in fdr]
        b00s = [dch.pipi_threshold_dchpt(0.0924, r * 0.0924, mD)["b00"] for r in fdr]
        ax1.plot(fdr, a00s, color=col, ls=ls, lw=2.0, label=lbl)
        ax2.plot(fdr, b00s, color=col, ls=ls, lw=2.0, label=lbl)
    # GMOR curve (mD = 1.011 GeV * F0/FD)
    a_g = [dch.pipi_threshold_dchpt(0.0924, r * 0.0924, 1.011 / r)["a00"] for r in fdr]
    b_g = [dch.pipi_threshold_dchpt(0.0924, r * 0.0924, 1.011 / r)["b00"] for r in fdr]
    ax1.plot(fdr, a_g, color="#1b9e77", lw=2.2, label=r"$m_D = m_D^{\mathrm{GMOR}}$")
    ax2.plot(fdr, b_g, color="#1b9e77", lw=2.2, label=r"$m_D = m_D^{\mathrm{GMOR}}$")
    ax1.axhspan(0.215, 0.225, color="k", alpha=0.14, label="CGL2001 Roy eq.")
    ax1.axhline(0.1589, color="gray", lw=1.0, ls=":", label="LO ChPT (WT)")
    ax2.axhspan(0.270, 0.282, color="k", alpha=0.14, label="CGL2001 Roy eq.")
    ax2.axhline(0.1816, color="gray", lw=1.0, ls=":", label="LO ChPT (WT)")
    ax1.set_ylim(0.14, 0.42); ax2.set_ylim(0.15, 0.85)
    ax1.set_xlabel(r"$F_D / F_\pi$"); ax2.set_xlabel(r"$F_D / F_\pi$")
    ax1.set_ylabel(r"$a_{00}$ (tree-level LO d$\chi$PT)")
    ax2.set_ylabel(r"$b_{00}$ (tree-level LO d$\chi$PT)")
    ax1.set_title(r"LO d$\chi$PT ($\gamma_*=1$) $a_{00}$ vs $F_D/F_\pi$")
    ax2.set_title(r"LO d$\chi$PT ($\gamma_*=1$) $b_{00}$ vs $F_D/F_\pi$")
    ax1.legend(fontsize=7.8, loc="upper right"); ax2.legend(fontsize=7.8, loc="upper right")
    fig.tight_layout()
    fig.savefig("submission/PC-012441/fig3_dchpt_vs_uchpt.png")
    plt.close(fig)
    print("  Saved submission/PC-012441/fig3_dchpt_vs_uchpt.png")


if __name__ == "__main__":
    main()
