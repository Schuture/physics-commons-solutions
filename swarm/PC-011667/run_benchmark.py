#!/usr/bin/env python3
"""
Single-command reproducible benchmark suite for PC-011667:
"Disagreement about direct-space and Laplace-space thrust resummation"

Usage (from repository root):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011667/run_benchmark.py

Produces:
  - submission/PC-011667/benchmark_results.json   (all numerical tables, convergence checks, MC errors)
  - submission/PC-011667/figures/fig1_unmatched_ablation.png
  - submission/PC-011667/figures/fig2_matched_forensic_reproduction.png
  - submission/PC-011667/figures/fig3_ingredient_ablation_and_bands.png
  - submission/PC-011667/figures/fig4_theta_and_alphas_sensitivity.png
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import time
import json
import math
import cmath
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import thrust_resummation as tr

ALPHA_S_MZ = 0.118
A_S_MZ = ALPHA_S_MZ / math.pi
Q_MZ = 91.1876

DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def run_module1_calibration_and_convergence(fo, bench):
    """Module 1: 35-digit RGE check, Table 1 calibration, exact O(a_s^1..3) checks, and numerical convergence."""
    print("\n=== MODULE 1: ALGEBRAIC CALIBRATION & CONVERGENCE CHECKS ===")
    out = {}

    # 1a. 35-digit RGE verification of g1, f2..f5 (including 2502.01570 Eq. 25 typo test)
    rge = tr.verify_f1_to_f5_rge()
    # Spectrum impact of Eq. 25 typo at N4LL (unmatched) at tau = 0.06, 0.10, 0.15
    typo_shift = {}
    for t in [0.06, 0.10, 0.15]:
        v_fix = tr.laplace_mp(t, A_S_MZ, 4, diff=True, appA_typo=False)
        v_typ = tr.laplace_mp(t, A_S_MZ, 4, diff=True, appA_typo=True)
        typo_shift[str(t)] = {'fixed': v_fix, 'printed_Eq25': v_typ, 'rel_pct': (v_typ / v_fix - 1.0) * 100.0}
    out['rge_verification'] = rge
    out['f5_eq25_typo_spectrum_shift'] = typo_shift
    print(f"  RGE rel_err: g1={rge['g1']['rel_err']:.2e}, f2={rge['f2']['rel_err']:.2e}, "
          f"f3={rge['f3']['rel_err']:.2e}, f4={rge['f4']['rel_err']:.2e}, "
          f"f5_fixed={rge['f5_fixed']['rel_err']:.2e}, f5_Eq25_typo={rge['f5_printed_Eq25']['rel_err']:.2e}")
    print(f"  Eq. 25 typo spectrum shift at N4LL: " + ", ".join(f"tau={k}:{v['rel_pct']:+.4f}%" for k, v in typo_shift.items()))

    # 1b. Exact 2603.06091 Table 1 & Eq. (39) calibration
    # Eq. (39) LL series at tau = 1:
    d_ll, _, _, _ = tr.direct_space_coeffs(0.0, 0, max_n=3)
    eq39_terms = [d_ll[i] * (A_S_MZ ** i) for i in range(4)]
    eq39_mp = tr.laplace_mp(1.0, A_S_MZ, 0, diff=False, C_mode='none')
    tab1_ref = bench['buonocore_2603_06091']['table1_Rlog_at_tau1']
    tab1_cal = {}
    max_err_buon = 0.0
    for k, name in [(1, 'NLL'), (2, 'NNLL'), (3, 'N3LL'), (4, 'N4LL')]:
        d_l, dp_l, _, _ = tr.direct_space_coeffs(0.0, k, max_n=k - 1)
        sig_N = tr.laplace_mp(1.0, A_S_MZ, k, diff=False, C_mode='none')
        sig_C = sum(d_l[i] * (A_S_MZ ** i) for i in range(k))
        sig_D = math.exp(sum(dp_l[i] * (A_S_MZ ** i) for i in range(k)))
        C_tot = tr.hard_C(A_S_MZ, k, C_mode='tot')
        C_born = tr.hard_C(A_S_MZ, k, C_mode='born')
        C_tab1 = tr.hard_C(A_S_MZ, k, C_mode='buon_table1')
        ref = tab1_ref[name]
        errs = [abs(C_tab1 * sig_N - ref['Conj']), abs(C_tab1 * sig_C - ref['Direct_C']), abs(C_tab1 * sig_D - ref['Direct_D'])]
        max_err_buon = max(max_err_buon, *errs)
        tab1_cal[name] = {
            'noC': {'Conj': sig_N, 'Direct_C': sig_C, 'Direct_D': sig_D},
            'C_tot': {'Conj': C_tot * sig_N, 'Direct_C': C_tot * sig_C, 'Direct_D': C_tot * sig_D},
            'C_born': {'Conj': C_born * sig_N, 'Direct_C': C_born * sig_C, 'Direct_D': C_born * sig_D},
            'C_buon_as_over_pi': {'Conj': C_tab1 * sig_N, 'Direct_C': C_tab1 * sig_C, 'Direct_D': C_tab1 * sig_D},
            'published_Table1': ref,
            'max_abs_diff_with_C_as_over_pi': max(errs),
        }
    out['table1_calibration'] = tab1_cal
    out['eq39_LL_tau1'] = {'terms': eq39_terms, 'partial_sum': sum(eq39_terms), 'full_MP': eq39_mp,
                           'published': bench['buonocore_2603_06091']['eq39_LL_series_at_tau1']}
    print(f"  2603.06091 Eq. (39) LL(tau=1): sum={sum(eq39_terms):.5f} (pub 1.06965), MP={eq39_mp:.5f} (pub 1.06947)")
    print(f"  2603.06091 Table 1 (all 12 entries) max |diff| with C(a_s/pi): {max_err_buon:.2e}")

    # 1c. Exact O(a_s^1..3) algebraic agreement (Laplace MP vs Direct D vs Analytic LO) + Cauchy-FFT convergence
    _, cN = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(0.10, z, 4, diff=True, C_mode='tot', u_max=60.0, n_pts=300), A_S_MZ, 3, R=0.004, N_fft=16)
    _, cD = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(0.10, z, 4, variant='D', C_mode='tot'), A_S_MZ, 3, R=0.004, N_fft=16)
    sing_LO = 0.5 * tr.CF * (4.0 * math.log(1.0 / 0.10) / 0.10 - 3.0 / 0.10)
    fo_alg = {f'O_as_{m}': {'laplace': cN[m], 'direct_D': cD[m], 'rel_diff': abs(cN[m] - cD[m]) / abs(cN[m])} for m in [1, 2, 3]}
    fo_alg['analytic_LO_rel_diff'] = abs(cN[1] - sing_LO) / abs(sing_LO)
    # Cauchy-FFT convergence in R and N_fft (including beyond relied R=0.004, N_fft=16)
    fft_conv = []
    for R_t, Nf_t in [(0.008, 12), (0.004, 16), (0.002, 24)]:
        _, cc = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(0.10, z, 4, diff=True, C_mode='tot', u_max=60.0, n_pts=300), A_S_MZ, 3, R=R_t, N_fft=Nf_t)
        fft_conv.append({'R': R_t, 'N_fft': Nf_t, 'c1': cc[1], 'c2': cc[2], 'c3': cc[3],
                         'c3_rel_vs_ref': abs(cc[3] - cN[3]) / abs(cN[3])})
    out['fo_expansion_verification'] = {'terms': fo_alg, 'fft_convergence': fft_conv}
    print(f"  O(a_s^1..3) Laplace vs Direct D rel_diff: "
          f"O(a_s)={fo_alg['O_as_1']['rel_diff']:.2e} (LO exact: {fo_alg['analytic_LO_rel_diff']:.2e}), "
          f"O(a_s^2)={fo_alg['O_as_2']['rel_diff']:.2e}, O(a_s^3)={fo_alg['O_as_3']['rel_diff']:.2e}")

    # 1d. Minimal Prescription Hankel contour convergence (tau=0.10, N4LL) + Eq (33) vs Eq (34) FD check
    ref_mp = tr.laplace_mp(0.10, A_S_MZ, 4, diff=True, c=1.5, phi=0.75 * math.pi, u_max=80.0, n_pts=400)
    mp_conv = []
    for c_v, ph_v, um_v, np_v in [
        (1.0, 0.75, 80.0, 400), (1.5, 0.75, 80.0, 400), (2.5, 0.75, 80.0, 400), (5.0, 0.75, 80.0, 400),
        (1.5, 0.65, 80.0, 400), (1.5, 0.85, 80.0, 400),
        (1.5, 0.75, 40.0, 400), (1.5, 0.75, 120.0, 400),
        (1.5, 0.75, 80.0, 200), (1.5, 0.75, 80.0, 800),
    ]:
        v = tr.laplace_mp(0.10, A_S_MZ, 4, diff=True, c=c_v, phi=ph_v * math.pi, u_max=um_v, n_pts=np_v)
        mp_conv.append({'c': c_v, 'phi_pi': ph_v, 'u_max': um_v, 'n_pts': np_v, 'val': v, 'rel_diff': abs(v - ref_mp) / abs(ref_mp)})
    # Direct FD check on Eq (33) vs Eq (34) & Direct D cumulant FD step check
    fd_conv = []
    d_ref = tr.direct_diff(0.10, A_S_MZ, 4, variant='D', fd_rel=1e-4)
    for rel_eps in [1e-3, 1e-4, 1e-5]:
        eps = 0.10 * rel_eps
        mp_fd = (tr.laplace_mp(0.10 + eps, A_S_MZ, 4, diff=False) - tr.laplace_mp(0.10 - eps, A_S_MZ, 4, diff=False)) / (2.0 * eps)
        d_fd = tr.direct_diff(0.10, A_S_MZ, 4, variant='D', fd_rel=rel_eps)
        fd_conv.append({'fd_rel': rel_eps, 'mp_fd_rel_diff': abs(mp_fd - ref_mp) / abs(ref_mp),
                        'direct_D_rel_vs_1e4': abs(d_fd - d_ref) / abs(d_ref)})
    # Borel quadrature convergence
    borel_conv = []
    for nw, nth, W in [(64, 96, 2.0), (128, 192, 2.0), (128, 192, 3.0)]:
        vb = tr.laplace_borel_diff(0.10, A_S_MZ, 1, W=W, n_w=nw, n_th=nth)
        vmp1 = tr.laplace_mp(0.10, A_S_MZ, 1, diff=True)
        borel_conv.append({'n_w': nw, 'n_th': nth, 'W': W, 'val': vb, 'rel_vs_MP_pct': (vb / vmp1 - 1.0) * 100.0})
    out['mp_contour_convergence'] = mp_conv
    out['fd_convergence'] = fd_conv
    out['borel_convergence'] = borel_conv
    max_mp_c = max(r['rel_diff'] for r in mp_conv if r['u_max'] >= 80.0 and r['n_pts'] >= 400)
    print(f"  MP contour independence (c, phi, u_max>=80, n_pts=400 vs 800): max rel_diff = {max_mp_c:.2e}")
    return out


def run_module2_unmatched_ablation():
    """Module 2: Purely resummed (unmatched) ablation across NLL..N4LL and all variants."""
    print("\n=== MODULE 2: UNMATCHED RESUMMED ABLATION (mu_R = mu_L = Q, alpha_s = 0.118) ===")
    taus = [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25]
    out = {'taus': taus, 'by_order': {}, 'n4ll_variants': {}, 'nll_borel': {}}

    # Order-by-order Laplace MP vs Direct A, B, C, D, Naive Eq. 9, L=ln(N_bar), Saddle-Point
    for k, name in [(1, 'NLL'), (2, 'NNLL'), (3, 'N3LL'), (4, 'N4LL')]:
        row = {m: [] for m in ['MP', 'Direct_A', 'Direct_B', 'Direct_C', 'Direct_D', 'Naive_Eq9', 'MP_Nbar', 'Direct_D_Nbar', 'Saddle_SP']}
        for t in taus:
            v_mp = tr.laplace_mp(t, A_S_MZ, k, diff=True, C_mode='tot')
            row['MP'].append(v_mp)
            for vname in ['A', 'B', 'C', 'D']:
                row[f'Direct_{vname}'].append(tr.direct_diff(t, A_S_MZ, k, variant=vname, C_mode='tot'))
            row['Naive_Eq9'].append(tr.direct_diff(t, A_S_MZ, k, variant='naive', C_mode='tot'))
            row['MP_Nbar'].append(tr.laplace_mp(t, A_S_MZ, k, diff=True, C_mode='tot', use_Nbar=True))
            row['Direct_D_Nbar'].append(tr.direct_diff(t, A_S_MZ, k, variant='D', C_mode='tot', use_Nbar_tau=True))
            row['Saddle_SP'].append(tr.interacting_saddle_diff(t, A_S_MZ, k, C_mode='tot'))
        out['by_order'][name] = row
        # Print ratio Direct_D / MP at tau = 0.06, 0.10, 0.15
        i06, i10, i15 = taus.index(0.06), taus.index(0.10), taus.index(0.15)
        print(f"  {name:4s} Direct_D/MP: tau=0.06:{(row['Direct_D'][i06]/row['MP'][i06]-1)*100:+.2f}%, "
              f"tau=0.10:{(row['Direct_D'][i10]/row['MP'][i10]-1)*100:+.2f}%, "
              f"tau=0.15:{(row['Direct_D'][i15]/row['MP'][i15]-1)*100:+.2f}% | "
              f"MP_Nbar/MP(0.15):{(row['MP_Nbar'][i15]/row['MP'][i15]-1)*100:+.2f}% | "
              f"Saddle/MP(0.15):{(row['Saddle_SP'][i15]/row['MP'][i15]-1)*100:+.2f}%")

    # Borel prescription at NLL (W=2.0 and W=3.0) and NNLL (W=2.0)
    for k, name in [(1, 'NLL'), (2, 'NNLL')]:
        b2 = [tr.laplace_borel_diff(t, A_S_MZ, k, W=2.0, n_w=64, n_th=96) for t in taus]
        b3 = [tr.laplace_borel_diff(t, A_S_MZ, k, W=3.0, n_w=80, n_th=112) for t in taus] if k == 1 else None
        out['nll_borel'][name] = {'W2': b2, 'W3': b3}
    i06, i10, i15 = taus.index(0.06), taus.index(0.10), taus.index(0.15)
    mp1 = out['by_order']['NLL']['MP']
    b2_1 = out['nll_borel']['NLL']['W2']
    print(f"  NLL Borel(W=2)/MP: tau=0.06:{(b2_1[i06]/mp1[i06]-1)*100:+.3f}%, "
          f"tau=0.10:{(b2_1[i10]/mp1[i10]-1)*100:+.3f}%, tau=0.15:{(b2_1[i15]/mp1[i15]-1)*100:+.3f}%")
    return out


def _solve_N0_consistent(tmax, k, fo_ord, p_shift=1, C_mode='tot', mu_R_ratio=1.0, mu_L_ratio=1.0, alpha_s_Q=ALPHA_S_MZ):
    """
    Solve exact consistent unitarity condition R_log(tmax; N0) - [R_log(tmax; N0)]_{O(a_s^{fo_ord})} = 0.
    For p_shift == 1, uses exact contour shift N' = N - N0/mu_L so exp(F(N')) is precomputed ONCE
    (100x faster while algebraically identical to 14 digits!).
    """
    a_R = tr.run_as(mu_R_ratio, alpha_s_Q)
    if p_shift == 1:
        # Choose shifted contour N'(t) = c' + t*e^{i*phi} so Re(N' + s) > 0 for all s = N0/mu_L >= -4.5/mu_L
        c_p = max(6.0, 5.0 / mu_L_ratio + 1.0)
        phi = 0.75 * math.pi
        e_iphi, e_miphi = cmath.exp(1j * phi), cmath.exp(-1j * phi)
        edges = [0.0, 0.2, 1.0, 4.0, 15.0, 60.0]
        xs, ws = np.polynomial.legendre.leggauss(40)
        s_all = np.concatenate([0.5 * (b - a) * xs + 0.5 * (b + a) for a, b in zip(edges[:-1], edges[1:])])
        w_all = np.concatenate([0.5 * (b - a) * ws for a, b in zip(edges[:-1], edges[1:])])
        t_all = s_all / tmax
        Np = c_p + t_all * e_iphi
        Nm = c_p + t_all * e_miphi
        Lp = np.log(mu_L_ratio * Np)
        Lm = np.log(mu_L_ratio * Nm)
        # Precompute resummed kernel at real a_R
        gp_r = tr.sudakov_g(a_R * tr.BETA0 * Lp, a_R, k, mu_R_ratio, mu_L_ratio)
        K_r = (e_iphi / tmax) * np.exp(Np * tmax + gp_r) * tr.hard_C(a_R, k, mu_R_ratio, mu_L_ratio, C_mode)
        # Precompute Cauchy-FFT kernels on |z| = R_fft
        R_fft, N_fft = 0.004, 12
        z_nodes = [R_fft * cmath.exp(2j * math.pi * j / N_fft) for j in range(N_fft)]
        Kp_z, Km_z = [], []
        for z in z_nodes:
            Cz = tr.hard_C(z, k, mu_R_ratio, mu_L_ratio, C_mode)
            gp_z = tr.sudakov_g(z * tr.BETA0 * Lp, z, k, mu_R_ratio, mu_L_ratio)
            gm_z = tr.sudakov_g(z * tr.BETA0 * Lm, z, k, mu_R_ratio, mu_L_ratio)
            Kp_z.append((e_iphi / tmax) * np.exp(Np * tmax + gp_z) * Cz)
            Km_z.append((e_miphi / tmax) * np.exp(Nm * tmax + gm_z) * Cz)
        def f(n0):
            s_sh = n0 / mu_L_ratio
            pref = math.exp(s_sh * tmax)
            r_res = pref * (np.sum(w_all * np.imag(K_r / (Np + s_sh))) / math.pi)
            vals_z = [pref * (np.sum(w_all * (Kp_z[j] / (Np + s_sh) - Km_z[j] / (Nm + s_sh))) / (2j * math.pi)) for j in range(N_fft)]
            r_exp = sum((sum(vals_z[j] * (z_nodes[j] ** (-m)) for j in range(N_fft)) / N_fft).real * (a_R ** m) for m in range(fo_ord + 1))
            return r_res - r_exp
        grid = np.linspace(-4.5, 0.3, 18)
        vals = [f(x) for x in grid]
        for i in range(len(grid) - 1):
            if vals[i] * vals[i + 1] <= 0.0:
                return brentq(f, grid[i], grid[i + 1], xtol=1e-6)
        return float(grid[int(np.argmin(np.abs(vals)))])

    def f_gen(n0):
        r_res = tr.laplace_mp(tmax, a_R, k, diff=False, N_shift=n0, p_shift=p_shift, C_mode=C_mode,
                              mu_R_ratio=mu_R_ratio, mu_L_ratio=mu_L_ratio, u_max=60.0, n_pts=200)
        r_exp, _ = tr.cauchy_fo_expansion(
            lambda z: tr.laplace_mp(tmax, z, k, diff=False, N_shift=n0, p_shift=p_shift, C_mode=C_mode,
                                    mu_R_ratio=mu_R_ratio, mu_L_ratio=mu_L_ratio, u_max=60.0, n_pts=200),
            a_R, fo_ord, R=0.004, N_fft=12
        )
        return r_res - r_exp
    grid = np.linspace(-25.0, 0.3, 16)
    vals = [f_gen(x) for x in grid]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            return brentq(f_gen, grid[i], grid[i + 1], xtol=1e-4)
    return float(grid[int(np.argmin(np.abs(vals)))])


def run_module3_matched_ablation_and_forensics(fo, bench):
    """Module 3: Matched order-by-order progression, ingredient-by-ingredient ablation, and forensic reproduction."""
    print("\n=== MODULE 3: MATCHED ORDER PROGRESSION, INGREDIENT ABLATION & FORENSIC REPRODUCTION ===")
    taus_core = [0.04, 0.06, 0.10, 0.145, 0.15, 0.20, 0.25, 0.295]
    out = {'taus': taus_core, 'order_progression': {}, 'ingredient_ablation_N3LL_NNLO': {}, 'forensic_2502_01570': {}}

    # 3a. Order-by-order matched progression (NLL+LO, NNLL+NLO, N3LL+NNLO, N4LL+NNLO)
    # Compare consistent Laplace (N_0), consistent Laplace (N_c=0), consistent Direct D (p=1), and unsubtracted N_c!
    order_specs = [
        (1, 1, 1.0 / 3.0, 'NLL+LO'),
        (2, 2, 0.42265,   'NNLL+NLO'),
        (3, 3, 0.4539,    'N3LL+NNLO'),
        (4, 3, 0.4539,    'N4LL+NNLO'),
    ]
    for k, fo_ord, tmax, lbl in order_specs:
        # Unitarity shifts
        nc_sig1 = brentq(lambda nc: tr.laplace_mp(tmax, A_S_MZ, k, diff=False, N_shift=nc, C_mode='none') - 1.0, -3.5, 0.8)
        n0_cons = _solve_N0_consistent(tmax, k, fo_ord, p_shift=1, C_mode='tot')
        n0_cons_p1 = _solve_N0_consistent(tmax, k, fo_ord, p_shift=1, C_mode='tot_p1')

        rec = {'tmax': tmax, 'Nc_Sigma_eq_1': nc_sig1, 'N0_consistent_tot': n0_cons, 'N0_consistent_tot_p1': n0_cons_p1, 'rows': {}}
        for t in taus_core:
            fo_v = fo.diff(t, fo_ord, 'tot')
            fo_err = fo.diff_mc_err(t, fo_ord, 'tot')

            # Standard counting ('tot': C1 at NNLL, C2 at N3LL, C3 at N4LL)
            N_unsh_r = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=0.0, C_mode='tot')
            N_unsh_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, diff=True, N_shift=0.0, C_mode='tot', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
            N_unsh = N_unsh_r + fo_v - N_unsh_e

            N_buon_r = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=n0_cons, C_mode='tot')
            N_buon_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, diff=True, N_shift=n0_cons, C_mode='tot', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
            N_buon = N_buon_r + fo_v - N_buon_e

            N_ag_cons_r = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=nc_sig1, C_mode='tot')
            N_ag_cons_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, diff=True, N_shift=nc_sig1, C_mode='tot', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
            N_ag_cons = N_ag_cons_r + fo_v - N_ag_cons_e

            # Unsubtracted N_c = -1.00 (forensic model) and N_c = nc_sig1 (literal Eq. 17 unsubtracted)
            N_unsub_m1 = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=-1.0, C_mode='tot') + fo_v - N_unsh_e
            N_unsub_sig1 = N_ag_cons_r + fo_v - N_unsh_e

            # Consistent Direct D (p=1, order-dependent tmax)
            D_p1_r = tr.direct_diff(t, A_S_MZ, k, variant='D', mod_log=('p', 1, tmax), C_mode='tot')
            D_p1_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, variant='D', mod_log=('p', 1, tmax), C_mode='tot'), A_S_MZ, fo_ord)
            D_p1_cons = D_p1_r + fo_v - D_p1_e

            # Also 'tot_p1' counting (Aglietti 2502.01570 matched counting: C1 at NLL+LO, C2 at NNLL+NLO, C3 at N3LL/N4LL+NNLO)
            N_unsh_p1_r = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=0.0, C_mode='tot_p1')
            N_unsh_p1_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, diff=True, N_shift=0.0, C_mode='tot_p1', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
            N_unsh_p1 = N_unsh_p1_r + fo_v - N_unsh_p1_e
            N_unsub_m1_p1 = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=-1.0, C_mode='tot_p1') + fo_v - N_unsh_p1_e
            D_p1_p1_r = tr.direct_diff(t, A_S_MZ, k, variant='D', mod_log=('p', 1, tmax), C_mode='tot_p1')
            D_p1_p1_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, variant='D', mod_log=('p', 1, tmax), C_mode='tot_p1'), A_S_MZ, fo_ord)
            D_p1_p1_cons = D_p1_p1_r + fo_v - D_p1_p1_e

            rec['rows'][str(t)] = {
                'FO': fo_v, 'FO_mc_err': fo_err,
                'N_unsh': N_unsh, 'N_buon': N_buon, 'N_ag_cons': N_ag_cons,
                'N_unsub_m1': N_unsub_m1, 'N_unsub_sig1': N_unsub_sig1,
                'D_p1_cons': D_p1_cons,
                'N_unsh_p1': N_unsh_p1, 'N_unsub_m1_p1': N_unsub_m1_p1, 'D_p1_p1_cons': D_p1_p1_cons,
                'ratio_D_over_Nbuon': D_p1_cons / N_buon,
                'ratio_D_over_Nunsh': D_p1_cons / N_unsh,
                'ratio_D_over_Nag_cons': D_p1_cons / N_ag_cons,
                'ratio_D_over_Nunsub_m1': D_p1_cons / N_unsub_m1,
                'ratio_D_over_Nunsub_sig1': D_p1_cons / N_unsub_sig1,
            }
        out['order_progression'][lbl] = rec
        r06, r10, r15, r25 = rec['rows']['0.06'], rec['rows']['0.1'], rec['rows']['0.15'], rec['rows']['0.25']
        print(f"  {lbl:9s} (N0={n0_cons:+.3f}, Nc={nc_sig1:+.3f}) | D_p1/N_buon: "
              f"0.06:{(r06['ratio_D_over_Nbuon']-1)*100:+.2f}%, 0.10:{(r10['ratio_D_over_Nbuon']-1)*100:+.2f}%, "
              f"0.15:{(r15['ratio_D_over_Nbuon']-1)*100:+.2f}%, 0.25:{(r25['ratio_D_over_Nbuon']-1)*100:+.2f}%")

    # 3b. Single-ingredient ablation table at N3LL+NNLO (and N4LL+NNLO) at tau = 0.06, 0.10, 0.15, 0.25!
    abl_taus = [0.06, 0.10, 0.15, 0.25]
    k, fo_ord, tmax = 3, 3, 0.4539
    n0_p1 = out['order_progression']['N3LL+NNLO']['N0_consistent_tot']
    n0_p2 = _solve_N0_consistent(tmax, k, fo_ord, p_shift=2, C_mode='tot')
    nc_sig1 = out['order_progression']['N3LL+NNLO']['Nc_Sigma_eq_1']

    ablation = {'taus': abl_taus, 'N0_p1': n0_p1, 'N0_p2': n0_p2, 'Nc_Sigma_eq_1': nc_sig1, 'configs': {}}
    for t in abl_taus:
        fo_tot = fo.diff(t, fo_ord, 'tot')
        fo_err = fo.diff_mc_err(t, fo_ord, 'tot')
        fo_born = fo.diff(t, fo_ord, 'born')
        fo_cum_tot = fo.cumulant(t, fo_ord, 'tot')
        # Baseline: Consistent Laplace (N0, p=1, sigma_tot, R-matching) vs Direct D (p=1, tmax=0.4539, sigma_tot, R-matching)
        base_N = out['order_progression']['N3LL+NNLO']['rows'][str(t)]['N_buon']
        base_D = out['order_progression']['N3LL+NNLO']['rows'][str(t)]['D_p1_cons']
        base_Nunsh = out['order_progression']['N3LL+NNLO']['rows'][str(t)]['N_unsh']

        # Toggle 1: Direct unmodified log (no endpoint mod)
        Du_r = tr.direct_diff(t, A_S_MZ, k, 'D', None, 'tot')
        Du_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', None, 'tot'), A_S_MZ, fo_ord)
        D_unmod = Du_r + fo_tot - Du_e

        # Toggle 2: Direct p=2 & Laplace p=2 (N0_p2)
        Dp2_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('p', 2, tmax), 'tot')
        Dp2_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('p', 2, tmax), 'tot'), A_S_MZ, fo_ord)
        D_p2 = Dp2_r + fo_tot - Dp2_e
        Np2_r = tr.laplace_mp(t, A_S_MZ, k, True, N_shift=n0_p2, p_shift=2, C_mode='tot')
        Np2_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, True, N_shift=n0_p2, p_shift=2, C_mode='tot', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
        N_p2 = Np2_r + fo_tot - Np2_e

        # Toggle 3: Dynamical mu_M modified logs (2511.16723, mu_M/Q = 0.4, p=1 [Fig. 8L] and p=2 [Fig. 8R])
        DmM1_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('muM', 0.4, 1, 2), 'tot')
        DmM1_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('muM', 0.4, 1, 2), 'tot'), A_S_MZ, fo_ord)
        D_muM_p1 = DmM1_r + fo_tot - DmM1_e
        DmM2_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('muM', 0.4, 2, 2), 'tot')
        DmM2_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('muM', 0.4, 2, 2), 'tot'), A_S_MZ, fo_ord)
        D_muM = DmM2_r + fo_tot - DmM2_e

        # Toggle 4: Fixed tau_max = 1/3 vs 0.4539 (on Direct p=1)
        Dt3_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('p', 1, 1.0 / 3.0), 'tot')
        Dt3_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('p', 1, 1.0 / 3.0), 'tot'), A_S_MZ, fo_ord)
        D_tmax13 = Dt3_r + fo_tot - Dt3_e

        # Toggle 5: Normalization sigma_0 (Born) vs sigma_tot (ratio D_born/N_born!)
        Db_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('p', 1, tmax), 'born')
        Db_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('p', 1, tmax), 'born'), A_S_MZ, fo_ord)
        D_born = Db_r + fo_born - Db_e
        Nb_r = tr.laplace_mp(t, A_S_MZ, k, True, N_shift=n0_p1, p_shift=1, C_mode='born')
        Nb_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, True, N_shift=n0_p1, p_shift=1, C_mode='born', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
        N_born = Nb_r + fo_born - Nb_e

        # Toggle 6: 2603.06091 Table 1 C(a_s/pi) convention once matched!
        Dt1_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('p', 1, tmax), 'buon_table1')
        Dt1_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('p', 1, tmax), 'buon_table1'), A_S_MZ, fo_ord)
        D_tab1 = Dt1_r + fo_tot - Dt1_e
        Nt1_r = tr.laplace_mp(t, A_S_MZ, k, True, N_shift=n0_p1, p_shift=1, C_mode='buon_table1')
        Nt1_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, True, N_shift=n0_p1, p_shift=1, C_mode='buon_table1', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
        N_tab1 = Nt1_r + fo_tot - Nt1_e

        # Toggle 7: Multiplicative / log-R matching: R_mult(tau) = R_log(tau) * (R_FO(tau) / R_log|_FO(tau))
        eps = 1e-4
        def _mult_N(tt):
            rc = tr.laplace_mp(tt, A_S_MZ, k, False, N_shift=n0_p1, C_mode='tot')
            re, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(tt, z, k, False, N_shift=n0_p1, C_mode='tot', u_max=60.0, n_pts=260), A_S_MZ, fo_ord)
            return rc * (fo.cumulant(tt, fo_ord, 'tot') / re)
        def _mult_D(tt):
            rc = tr.direct_eval(tt, A_S_MZ, k, 'D', ('p', 1, tmax), 'tot')
            re, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_eval(tt, z, k, 'D', ('p', 1, tmax), 'tot'), A_S_MZ, fo_ord)
            return rc * (fo.cumulant(tt, fo_ord, 'tot') / re)
        N_mult = (_mult_N(t + eps) - _mult_N(t - eps)) / (2.0 * eps)
        D_mult = (_mult_D(t + eps) - _mult_D(t - eps)) / (2.0 * eps)

        # Toggle 8: Direct variant C (expanded) vs D (exponentiated) matched
        DC_r = tr.direct_diff(t, A_S_MZ, k, 'C', ('p', 1, tmax), 'tot')
        DC_e, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'C', ('p', 1, tmax), 'tot'), A_S_MZ, fo_ord)
        D_varC = DC_r + fo_tot - DC_e

        # Toggle 9: Unsubtracted N-space shift (N_c = -1.00 and N_c = -1.676)
        N_unsub_m1 = out['order_progression']['N3LL+NNLO']['rows'][str(t)]['N_unsub_m1']
        N_unsub_sig1 = out['order_progression']['N3LL+NNLO']['rows'][str(t)]['N_unsub_sig1']
        N_ag_cons = out['order_progression']['N3LL+NNLO']['rows'][str(t)]['N_ag_cons']

        # Toggle 10: Unmodified subtraction in Direct p=1 (inconsistent tau-space D)
        D_p1_r = tr.direct_diff(t, A_S_MZ, k, 'D', ('p', 1, tmax), 'tot')
        D_unm_sub = D_p1_r + fo_tot - Du_e

        # MC uncertainty propagated to ratio D/N (since D and N share the SAME FO_v, wait:
        # d(D/N)/d(FO) = (N - D)/N^2 = -(D/N - 1)/N -> tiny correlated error; also report individual rel FO_mc_err/N!)
        mc_rel_dist_pct = (fo_err / base_N) * 100.0
        mc_rel_ratio_pct = abs(base_D / base_N - 1.0) * (fo_err / base_N) * 100.0

        ablation['configs'][str(t)] = {
            'FO_tot': fo_tot, 'FO_mc_err': fo_err,
            'mc_rel_on_dist_pct': mc_rel_dist_pct, 'mc_rel_on_ratio_pct': mc_rel_ratio_pct,
            'baseline_D_p1_over_N_N0_pct': (base_D / base_N - 1.0) * 100.0,
            'unshifted_D_unmod_over_N_unsh_pct': (D_unmod / base_Nunsh - 1.0) * 100.0,
            'p2_D_over_N_pct': (D_p2 / N_p2 - 1.0) * 100.0,
            'muM_04_p1_D_over_N_N0_pct': (D_muM_p1 / base_N - 1.0) * 100.0,
            'muM_04_D_over_N_N0_pct': (D_muM / base_N - 1.0) * 100.0,
            'tmax_1_3_D_over_N_N0_pct': (D_tmax13 / base_N - 1.0) * 100.0,
            'born_norm_D_over_N_pct': (D_born / N_born - 1.0) * 100.0,
            'buon_C_as_over_pi_D_over_N_pct': (D_tab1 / N_tab1 - 1.0) * 100.0,
            'multiplicative_D_over_N_pct': (D_mult / N_mult - 1.0) * 100.0,
            'direct_varC_over_N_N0_pct': (D_varC / base_N - 1.0) * 100.0,
            'consistent_Ag_Nc_D_over_N_pct': (base_D / N_ag_cons - 1.0) * 100.0,
            'UNSUBTRACTED_Nc_m100_D_over_N_pct': (base_D / N_unsub_m1 - 1.0) * 100.0,
            'UNSUBTRACTED_Nc_sig1_D_over_N_pct': (base_D / N_unsub_sig1 - 1.0) * 100.0,
            'UNMOD_SUB_direct_p1_over_N_N0_pct': (D_unm_sub / base_N - 1.0) * 100.0,
            # Individual shift on N-space from N0_cons vs N_unsh and on D-space from p=1 vs unmod:
            'shift_N_N0_vs_Nunsh_pct': (base_N / base_Nunsh - 1.0) * 100.0,
            'shift_D_p1_vs_Dunmod_pct': (base_D / D_unmod - 1.0) * 100.0,
            'shift_N_unsub_m1_vs_cons_pct': (N_unsub_m1 / base_N - 1.0) * 100.0,
            'shift_N_unsub_sig1_vs_cons_pct': (N_unsub_sig1 / base_N - 1.0) * 100.0,
        }
    out['ingredient_ablation_N3LL_NNLO'] = ablation
    print("  N3LL+NNLO Ingredient Ablation (D/N - 1 in %) at tau = [0.06, 0.10, 0.15, 0.25]:")
    for key in ['baseline_D_p1_over_N_N0_pct', 'unshifted_D_unmod_over_N_unsh_pct', 'p2_D_over_N_pct',
                'muM_04_D_over_N_N0_pct', 'born_norm_D_over_N_pct', 'multiplicative_D_over_N_pct',
                'direct_varC_over_N_N0_pct', 'consistent_Ag_Nc_D_over_N_pct',
                'UNSUBTRACTED_Nc_m100_D_over_N_pct', 'UNSUBTRACTED_Nc_sig1_D_over_N_pct']:
        vals_s = ", ".join(f"{ablation['configs'][str(t)][key]:+6.2f}%" for t in abl_taus)
        print(f"    {key:36s}: {vals_s}")

    # 3c. Quantitative Forensic Comparison against 2502.01570 Fig. 1 (exact PDF vector data!)
    ag = bench['aglietti_2502_01570']
    ag_taus = ag['taus']
    forensic = {'taus': [0.04, 0.06, 0.10, 0.145, 0.20, 0.25, 0.295], 'N4LL_NNLO': {}, 'N3LL_NNLO': {}}
    for lbl, k, ag_t_key, ag_n_key in [('N4LL_NNLO', 4, 'N4LL_tau', 'N4LL_N'), ('N3LL_NNLO', 3, 'N3LL_tau', 'N3LL_N')]:
        prog = out['order_progression'][lbl.replace('_', '+')]['rows']
        rows_f = {}
        for t in forensic['taus']:
            idx = ag_taus.index(t)
            ag_t = ag['curves'][ag_t_key]['val'][idx]
            ag_n = ag['curves'][ag_n_key]['val'][idx] if 'val' in ag['curves'][ag_n_key] else ag['curves'][ag_n_key]['mid'][idx]
            p_r = prog[str(t)]
            # Exact implied N_c^eff if Ag_N = N_unsh_p1 + (e^{Nc*t} - 1) * C*Sigma_0'
            cs0_p1 = tr.laplace_mp(t, A_S_MZ, k, diff=True, N_shift=0.0, C_mode='tot_p1')
            nc_eff = math.log(1.0 + (ag_n - p_r['N_unsh_p1']) / cs0_p1) / t if (ag_n is not None and (1.0 + (ag_n - p_r['N_unsh_p1']) / cs0_p1) > 0) else None
            rows_f[str(t)] = {
                'FO_NNLO': p_r['FO'],
                'Ag_tau_vec': ag_t, 'Our_D_p1_p1': p_r['D_p1_p1_cons'],
                'Ag_tau_vs_Our_D_pct': ((ag_t / p_r['D_p1_p1_cons'] - 1.0) * 100.0) if ag_t is not None else None,
                'Ag_N_vec': ag_n, 'Our_N_buon': p_r['N_buon'], 'Our_N_unsh_p1': p_r['N_unsh_p1'],
                'Model_unsub_Nc_m1': p_r['N_unsub_m1_p1'],
                'Ag_N_over_FO': (ag_n / p_r['FO']) if ag_n is not None else None,
                'Model_m1_vs_Ag_N_pct': ((p_r['N_unsub_m1_p1'] / ag_n - 1.0) * 100.0) if ag_n is not None else None,
                'Nc_eff_implied': nc_eff,
            }
        forensic[lbl] = rows_f
    out['forensic_2502_01570'] = forensic

    # 3d. Direct apples-to-apples reproduction of 2603.06091 Fig. 7 (Eq. 42 N^k LL + N^{k-1} LO counting!)
    f7_ref = bench['buonocore_2603_06091']['fig7_lower_panel']
    f7_taus = f7_ref['taus']
    n0_4_f7 = out['order_progression']['N4LL+NNLO']['N0_consistent_tot']
    n4_ref_f7 = []
    n4_ref_f7_N0m1 = []
    for t in f7_taus:
        nr = tr.laplace_mp(t, A_S_MZ, 4, True, N_shift=n0_4_f7, C_mode='tot')
        ne, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, 4, True, N_shift=n0_4_f7, C_mode='tot', u_max=60.0, n_pts=240), A_S_MZ, 3)
        n4_ref_f7.append(nr + fo.diff(t, 3, 'tot') - ne)
        nr1 = tr.laplace_mp(t, A_S_MZ, 4, True, N_shift=-1.0, C_mode='tot')
        ne1, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, 4, True, N_shift=-1.0, C_mode='tot', u_max=60.0, n_pts=240), A_S_MZ, 3)
        n4_ref_f7_N0m1.append(nr1 + fo.diff(t, 3, 'tot') - ne1)
    buon_f7 = {'taus': f7_taus, 'curves': {}, 'curves_N0_m1': {}}
    for k_f, fo_f, tm_f, bkey in [
        (2, 1, 1.0 / 3.0, 'NNLL_tau_plus_NLO'),
        (3, 2, 0.42265,   'N3LL_tau_plus_NNLO'),
        (4, 3, 0.4539,    'N4LL_tau_plus_N3LO'),
    ]:
        rats, rats_m1 = [], []
        for i, t in enumerate(f7_taus):
            dr = tr.direct_diff(t, A_S_MZ, k_f, 'D', ('p', 1, tm_f), 'tot')
            de, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k_f, 'D', ('p', 1, tm_f), 'tot'), A_S_MZ, fo_f)
            dv = dr + fo.diff(t, fo_f, 'tot') - de
            rats.append(dv / n4_ref_f7[i])
            rats_m1.append(dv / n4_ref_f7_N0m1[i])
        pub = f7_ref['ratios_to_N4LL_N'][bkey]
        buon_f7['curves'][bkey] = {'ours': rats, 'published': pub, 'max_abs_diff_pct': max(abs(a - b) * 100.0 for a, b in zip(rats, pub))}
        buon_f7['curves_N0_m1'][bkey] = {
            'ours': rats_m1, 'published': pub,
            'max_abs_diff_pct': max(abs(a - b) * 100.0 for a, b in zip(rats_m1, pub)),
            'max_abs_diff_010_019_pct': max(abs(rats_m1[i] - pub[i]) * 100.0 for i in [2, 3, 4]),
        }
    out['buonocore_fig7_reproduction'] = buon_f7
    print("  2603.06091 Fig. 7 (Eq. 42 N^kLL+N^{k-1}LO) reproduction max |diff|:")
    for bkey, rec_f7 in buon_f7['curves'].items():
        r1 = buon_f7['curves_N0_m1'][bkey]
        print(f"    {bkey:20s}: max_diff(N0={n0_4_f7:.2f})={rec_f7['max_abs_diff_pct']:.2f}% | "
              f"max_diff(N0=-1.0)={r1['max_abs_diff_pct']:.2f}% ([0.10,0.19]: {r1['max_abs_diff_010_019_pct']:.2f}%) | "
              f"ours(0.15)={rec_f7['ours'][3]:.4f} (N0=-1: {r1['ours'][3]:.4f}) vs pub={rec_f7['published'][3]:.4f}")
    print("  Forensic match against 2502.01570 Fig. 1 N4LL+NNLO vector curves:")
    for t in [0.06, 0.10, 0.145, 0.20, 0.25, 0.295]:
        r = forensic['N4LL_NNLO'][str(t)]
        st = f"{r['Ag_tau_vs_Our_D_pct']:+.2f}%" if r['Ag_tau_vs_Our_D_pct'] is not None else "  N/A "
        print(f"    tau={t:5.3f}: Ag_tau vs D_p1={st} | Ag_N={r['Ag_N_vec']:.3f} ({r['Ag_N_over_FO']:.3f}*FO) vs Model(Nc=-1)={r['Model_unsub_Nc_m1']:.3f} ({r['Model_m1_vs_Ag_N_pct']:+.2f}%) | Nc_eff={r['Nc_eff_implied']:+.3f}")
    return out


def run_module4_scale_bands_theta_alphas(fo):
    """Module 4: 3/7/21-pt scale bands, Theta-function approx, and Delta alpha_s(m_Z) sensitivity."""
    print("\n=== MODULE 4: SCALE BANDS (3/7/21-PT), THETA-APPROX & ALPHA_S SENSITIVITY ===")
    out = {}

    # 4a. 3-pt (mu_R), 7-pt (mu_R, mu_L), and 21-pt (mu_R, mu_L, mu_M) bands at N4LL+NNLO and N3LL+NNLO!
    band_taus = [0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25]
    pairs_3 = [(0.5, 1.0), (1.0, 1.0), (2.0, 1.0)]
    pairs_7 = [(mr, ml) for mr in (0.5, 1.0, 2.0) for ml in (0.5, 1.0, 2.0) if 0.5 <= mr / ml <= 2.0]
    muMs = [0.3, 0.4, 0.5]
    k, fo_ord, tmax = 4, 3, 0.4539

    # Pre-solve consistent N_0 for each of the 7 (mu_R, mu_L) pairs!
    n0_map = {}
    for mr, ml in pairs_7:
        n0_map[(mr, ml)] = _solve_N0_consistent(tmax, k, fo_ord, p_shift=1, C_mode='tot', mu_R_ratio=mr, mu_L_ratio=ml)

    bands = {'taus': band_taus, 'N4LL_NNLO': {}}
    for t in band_taus:
        # Evaluate Laplace N (7 pts) and Direct D p=1 (7 pts) and Direct D mu_M (21 pts)
        N_vals, Dp1_vals, DmuM_vals = {}, {}, {}
        for mr, ml in pairs_7:
            a_R = tr.run_as(mr, ALPHA_S_MZ)
            fo_v = fo.diff(t, fo_ord, 'tot', ALPHA_S_MZ, mr)
            n0 = n0_map[(mr, ml)]
            # Laplace N_0
            Nr = tr.laplace_mp(t, a_R, k, True, N_shift=n0, C_mode='tot', mu_R_ratio=mr, mu_L_ratio=ml, u_max=60.0, n_pts=240)
            Ne, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k, True, N_shift=n0, C_mode='tot', mu_R_ratio=mr, mu_L_ratio=ml, u_max=60.0, n_pts=200), a_R, fo_ord, N_fft=12)
            N_vals[(mr, ml)] = Nr + fo_v - Ne
            # Direct D p=1
            Dr = tr.direct_diff(t, a_R, k, 'D', ('p', 1, tmax), 'tot', mu_R_ratio=mr, mu_L_ratio=ml)
            De, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('p', 1, tmax), 'tot', mu_R_ratio=mr, mu_L_ratio=ml), a_R, fo_ord, N_fft=12)
            Dp1_vals[(mr, ml)] = Dr + fo_v - De
            # Direct D mu_M (2603.06091 Fig. 8 left panel uses p=1, right panel uses p=2; evaluate p=1 for primary 21-pt band)
            for mM in muMs:
                Dmr = tr.direct_diff(t, a_R, k, 'D', ('muM', mM, 1, 2), 'tot', mu_R_ratio=mr, mu_L_ratio=ml)
                Dme, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k, 'D', ('muM', mM, 1, 2), 'tot', mu_R_ratio=mr, mu_L_ratio=ml), a_R, fo_ord, N_fft=12)
                DmuM_vals[(mr, ml, mM)] = Dmr + fo_v - Dme

        N_c = N_vals[(1.0, 1.0)]
        Dp1_c = Dp1_vals[(1.0, 1.0)]
        DmuM_c = DmuM_vals[(1.0, 1.0, 0.4)]
        N_3 = [N_vals[p] for p in pairs_3]
        D_3 = [Dp1_vals[p] for p in pairs_3]
        N_7 = list(N_vals.values())
        D_7 = list(Dp1_vals.values())
        D_21 = list(DmuM_vals.values())

        def _rng(vals, ref):
            return [float(min(vals) / ref), float(max(vals) / ref)]
        bands['N4LL_NNLO'][str(t)] = {
            'N_central': float(N_c), 'Dp1_central': float(Dp1_c), 'DmuM_central': float(DmuM_c),
            'Dp1_over_N': float(Dp1_c / N_c), 'DmuM_over_N': float(DmuM_c / N_c),
            'N_3pt_rel': _rng(N_3, N_c), 'Dp1_3pt_rel': _rng(D_3, N_c),
            'N_7pt_rel': _rng(N_7, N_c), 'Dp1_7pt_rel': _rng(D_7, N_c),
            'DmuM_21pt_rel': _rng(D_21, N_c),
            'overlap_3pt': bool(min(max(N_3), max(D_3)) >= max(min(N_3), min(D_3))),
            'overlap_7pt': bool(min(max(N_7), max(D_7)) >= max(min(N_7), min(D_7))),
            'overlap_21pt': bool(min(max(N_7), max(D_21)) >= max(min(N_7), min(D_21))),
        }
    out['scale_bands'] = bands
    print("  N4LL+NNLO Scale Bands (relative to N_central) at tau = 0.06, 0.10, 0.15, 0.25:")
    for t in [0.06, 0.10, 0.15, 0.25]:
        b = bands['N4LL_NNLO'][str(t)]
        print(f"    tau={t:.2f}: Dp1/N={b['Dp1_over_N']:.4f} | N_3pt=[{b['N_3pt_rel'][0]:.4f},{b['N_3pt_rel'][1]:.4f}] vs D_3pt=[{b['Dp1_3pt_rel'][0]:.4f},{b['Dp1_3pt_rel'][1]:.4f}] (ov={b['overlap_3pt']}) | "
              f"N_7pt=[{b['N_7pt_rel'][0]:.4f},{b['N_7pt_rel'][1]:.4f}] vs D_7pt=[{b['Dp1_7pt_rel'][0]:.4f},{b['Dp1_7pt_rel'][1]:.4f}] (ov={b['overlap_7pt']}) | "
              f"D_21pt=[{b['DmuM_21pt_rel'][0]:.4f},{b['DmuM_21pt_rel'][1]:.4f}] (ov={b['overlap_21pt']})")

    # 4b. Theta-function approximation (2603.06091 Sec. 6, Eqs. 52-56) + convergence & tau_L -> 2*tau_L check
    th_taus = [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25]
    f1, sp1, tr1 = tr.ll_full_vs_trunc_diff(th_taus, ALPHA_S_MZ, tauL_mult=1.0, n_t=400, x_max=300.0)
    f2, _, _ = tr.ll_full_vs_trunc_diff(th_taus, ALPHA_S_MZ, tauL_mult=2.0, n_t=400, x_max=300.0)
    # Quadrature convergence check at one resolution beyond (n_t=600, x_max=500) at tau=0.06, 0.10, 0.15
    f_hi, _, _ = tr.ll_full_vs_trunc_diff([0.06, 0.10, 0.15], ALPHA_S_MZ, tauL_mult=1.0, n_t=600, x_max=500.0)
    th_conv_err = max(abs(f_hi[i] - f1[th_taus.index(t)]) / abs(f_hi[i]) for i, t in enumerate([0.06, 0.10, 0.15]))
    out['theta_approx_LL'] = {
        'taus': th_taus, 'full_tauL1': f1, 'full_tauL2': f2, 'saddle_SP': sp1, 'trunc_theta': tr1,
        'ratio_full_over_trunc': [a / b for a, b in zip(f1, tr1)],
        'ratio_tauL2_over_tauL1': [a / b for a, b in zip(f2, f1)],
        'quad_conv_max_rel_diff': th_conv_err,
    }
    print(f"  Theta-approx LL (quad conv={th_conv_err:.2e}): full/trunc at tau=0.02:{f1[0]/tr1[0]:.3f}, "
          f"0.06:{f1[2]/tr1[2]:.3f}, 0.10:{f1[4]/tr1[4]:.3f}, 0.15:{f1[6]/tr1[6]:.3f} "
          f"(tau_L->2*tau_L shift at 0.10: {(f2[4]/f1[4]-1)*100:+.2f}%)")

    # 4c. Perturbative alpha_s(m_Z) sensitivity across fit window 0.06 <= tau <= 0.15!
    # Compute S(tau) = d ln(d sigma/d tau) / d alpha_s(m_Z) at N3LL+NNLO and N4LL+NNLO (consistent Laplace N_0)
    # via central FD at alpha_s = 0.118 +/- 0.001, then translate:
    #   (i) true irreducible direct-vs-Laplace shift -> Delta alpha_s_irred
    #   (ii) unsubtracted N_c = -1.00 shift -> Delta alpha_s_unsub (comparing directly to Aglietti 0.1181 vs ~0.112!)
    fit_taus = [0.06, 0.08, 0.10, 0.12, 0.15]
    da = 0.001
    as_sens = {'taus': fit_taus, 'N3LL_NNLO': {}, 'N4LL_NNLO': {}}
    for k_s, lbl in [(3, 'N3LL_NNLO'), (4, 'N4LL_NNLO')]:
        n0_m = _solve_N0_consistent(0.4539, k_s, 3, p_shift=1, C_mode='tot', alpha_s_Q=ALPHA_S_MZ - da)
        n0_0 = _solve_N0_consistent(0.4539, k_s, 3, p_shift=1, C_mode='tot', alpha_s_Q=ALPHA_S_MZ)
        n0_p = _solve_N0_consistent(0.4539, k_s, 3, p_shift=1, C_mode='tot', alpha_s_Q=ALPHA_S_MZ + da)
        rows_a = {}
        d_irred_list, d_unsub_list = [], []
        for t in fit_taus:
            def _eval_N(as_val, n0_val):
                av = as_val / math.pi
                nr = tr.laplace_mp(t, av, k_s, True, N_shift=n0_val, C_mode='tot')
                ne, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k_s, True, N_shift=n0_val, C_mode='tot', u_max=60.0, n_pts=240), av, 3)
                return nr + fo.diff(t, 3, 'tot', as_val, 1.0) - ne
            vm = _eval_N(ALPHA_S_MZ - da, n0_m)
            v0 = _eval_N(ALPHA_S_MZ, n0_0)
            vp = _eval_N(ALPHA_S_MZ + da, n0_p)
            S_tau = (math.log(vp) - math.log(vm)) / (2.0 * da)  # d ln(sigma') / d alpha_s
            # Direct D (p=1) consistent
            dr = tr.direct_diff(t, A_S_MZ, k_s, 'D', ('p', 1, 0.4539), 'tot')
            de, _ = tr.cauchy_fo_expansion(lambda z: tr.direct_diff(t, z, k_s, 'D', ('p', 1, 0.4539), 'tot'), A_S_MZ, 3)
            vD = dr + fo.diff(t, 3, 'tot', ALPHA_S_MZ, 1.0) - de
            # Unsubtracted N_c = -1.00
            n_unsh_e, _ = tr.cauchy_fo_expansion(lambda z: tr.laplace_mp(t, z, k_s, True, N_shift=0.0, C_mode='tot', u_max=60.0, n_pts=240), A_S_MZ, 3)
            vN_unsub = tr.laplace_mp(t, A_S_MZ, k_s, True, N_shift=-1.0, C_mode='tot') + fo.diff(t, 3, 'tot', ALPHA_S_MZ, 1.0) - n_unsh_e
            # If data matches Direct D, how much higher alpha_s does Laplace N need to match Direct D?
            # Delta ln(sigma') = ln(vD / v0) = S_tau * Delta alpha_s  => Delta alpha_s = ln(vD / v0) / S_tau!
            das_irred = math.log(vD / v0) / S_tau
            das_unsub = math.log(vD / vN_unsub) / S_tau
            d_irred_list.append(das_irred)
            d_unsub_list.append(das_unsub)
            rows_a[str(t)] = {
                'S_dln_das': S_tau,
                'shift_irred_pct': (vD / v0 - 1.0) * 100.0,
                'Delta_as_irred': das_irred,
                'shift_unsub_m1_pct': (vD / vN_unsub - 1.0) * 100.0,
                'Delta_as_unsub_m1': das_unsub,
            }
        # Least-squares window-averaged Delta alpha_s across [0.06, 0.15]:
        # Minimize sum_i (ln(vD_i/vN_i) - S_i * Delta_as)^2 => Delta_as = sum(S_i * dln_i) / sum(S_i^2)
        S_vec = np.array([rows_a[str(t)]['S_dln_das'] for t in fit_taus])
        dln_ir = np.array([math.log(1.0 + rows_a[str(t)]['shift_irred_pct'] / 100.0) for t in fit_taus])
        dln_un = np.array([math.log(1.0 + rows_a[str(t)]['shift_unsub_m1_pct'] / 100.0) for t in fit_taus])
        fit_irred = float(np.dot(S_vec, dln_ir) / np.dot(S_vec, S_vec))
        fit_unsub = float(np.dot(S_vec, dln_un) / np.dot(S_vec, S_vec))
        as_sens[lbl] = {'by_tau': rows_a, 'window_fit_Delta_as_irred': fit_irred, 'window_fit_Delta_as_unsub_m1': fit_unsub}
        print(f"  {lbl} alpha_s sensitivity (fit window [0.06, 0.15]): "
              f"S(0.10)={rows_a['0.1']['S_dln_das']:.2f}, S(0.15)={rows_a['0.15']['S_dln_das']:.2f} | "
              f"window Delta_as(irred)={fit_irred:+.5f} vs Delta_as(unsub Nc=-1)={fit_unsub:+.5f}")
    out['alphas_sensitivity'] = as_sens
    return out


def make_figures(m2, m3, m4, bench):
    """Generate 4 publication-quality diagnostic figures in submission/PC-011667/figures/."""
    plt.rcParams.update({
        'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 11,
        'legend.fontsize': 8.5, 'lines.linewidth': 1.8, 'figure.dpi': 150,
    })

    # --- Figure 1: Unmatched Resummed Ablation ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    taus = np.array(m2['taus'])
    colors = {'NLL': '#1f77b4', 'NNLL': '#ff7f0e', 'N3LL': '#2ca02c', 'N4LL': '#d62728'}
    for name in ['NLL', 'NNLL', 'N3LL', 'N4LL']:
        r = np.array(m2['by_order'][name]['Direct_D']) / np.array(m2['by_order'][name]['MP'])
        ax1.plot(taus, r, 'o-', ms=4, color=colors[name], label=f'{name}: Direct D / Laplace MP')
    ax1.axhline(1.0, color='k', ls=':', lw=1.0)
    ax1.axvspan(0.06, 0.15, color='gray', alpha=0.10, label=r'Fit window $[0.06, 0.15]$')
    ax1.set_xlabel(r'$\tau = 1 - T$')
    ax1.set_ylabel(r'Unmatched Ratio $(\mathrm{Direct\ D}) / (\mathrm{Laplace\ MP})$')
    ax1.set_title(r'Order-by-Order Unmatched Convergence ($\mu_R=\mu_L=Q$)')
    ax1.set_xlim(0.015, 0.255); ax1.set_ylim(0.88, 1.12); ax1.grid(alpha=0.25)
    ax1.legend(loc='lower right', frameon=True)

    mp4 = np.array(m2['by_order']['N4LL']['MP'])
    for key, lbl, ls, col in [
        ('Direct_A', 'Direct A (diff, expd)', '--', '#1f77b4'),
        ('Direct_B', 'Direct B (diff, expon)', '-.', '#9467bd'),
        ('Direct_C', 'Direct C (cum, expd)', ':', '#ff7f0e'),
        ('Direct_D', 'Direct D (cum, expon)', '-', '#d62728'),
        ('MP_Nbar', r'Laplace MP ($L=\ln\bar N$)', '--', '#2ca02c'),
        ('Saddle_SP', 'Interacting Saddle (2506.18707)', '-.', '#8c564b'),
        ('Naive_Eq9', 'Naive Eq. (9) Taylor', ':', '#7f7f7f'),
    ]:
        ax2.plot(taus, np.array(m2['by_order']['N4LL'][key]) / mp4, ls=ls, color=col, label=lbl)
    # Overlay NLL Borel W=2 / MP
    ax2.plot(taus, np.array(m2['nll_borel']['NLL']['W2']) / np.array(m2['by_order']['NLL']['MP']),
             's', ms=3.5, color='black', label='Borel ($W=2$) / MP (NLL)')
    ax2.axhline(1.0, color='k', ls=':', lw=1.0)
    ax2.axvspan(0.06, 0.15, color='gray', alpha=0.10)
    ax2.set_xlabel(r'$\tau = 1 - T$')
    ax2.set_ylabel(r'Ratio to $\mathrm{N}^4\mathrm{LL}$ Laplace MP')
    ax2.set_title(r'Unmatched Formulation Variants at $\mathrm{N}^4\mathrm{LL}$')
    ax2.set_xlim(0.015, 0.255); ax2.set_ylim(0.84, 1.12); ax2.grid(alpha=0.25)
    ax2.legend(loc='lower left', ncol=1, fontsize=7.8, frameon=True)
    fig.tight_layout()
    fig.savefig(FIG_DIR / 'fig1_unmatched_ablation.png', bbox_inches='tight')
    plt.close(fig)

    # --- Figure 2: Forensic Reproduction of 2502.01570 Fig. 1 & 2603.06091 Fig. 7 ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ft = np.array([0.04, 0.06, 0.10, 0.145, 0.20, 0.25, 0.295])
    f4 = m3['forensic_2502_01570']['N4LL_NNLO']
    fo_v = np.array([f4[str(t)]['FO_NNLO'] for t in ft])
    our_D = np.array([f4[str(t)]['Our_D_p1_p1'] for t in ft])
    our_Nb = np.array([f4[str(t)]['Our_N_buon'] for t in ft])
    mod_m1 = np.array([f4[str(t)]['Model_unsub_Nc_m1'] for t in ft])
    ag_N = np.array([f4[str(t)]['Ag_N_vec'] for t in ft])
    ag_t_mask = [t for t in ft if f4[str(t)]['Ag_tau_vec'] is not None]
    ag_t_val = np.array([f4[str(t)]['Ag_tau_vec'] for t in ag_t_mask])
    fo_t_mask = np.array([f4[str(t)]['FO_NNLO'] for t in ag_t_mask])

    ax1.plot(ft, our_D / fo_v, '-', color='#d62728', label=r'Consistent $\mathrm{N}^4\mathrm{LL}_\tau+\mathrm{NNLO}$ ($p=1$)')
    ax1.plot(ag_t_mask, ag_t_val / fo_t_mask, 'o', ms=6, mfc='none', mew=1.8, color='#d62728', label=r'2502.01570 Fig. 1 $\mathrm{N}^4\mathrm{LL}_\tau$ (PDF vector)')
    ax1.plot(ft, our_Nb / fo_v, '--', color='#1f77b4', label=r'Consistent $\mathrm{N}^4\mathrm{LL}_N+\mathrm{NNLO}$ ($N_0$ subtracted)')
    ax1.plot(ft, mod_m1 / fo_v, '-', color='#2ca02c', label=r'Unsubtracted $N_c=-1.00$ model ($C e^{N_c\tau}\Sigma_0^\prime+D_0^\prime$)')
    ax1.plot(ft, ag_N / fo_v, 's', ms=5.5, color='black', label=r'2502.01570 Fig. 1 $\mathrm{N}^4\mathrm{LL}_N$ (PDF vector)')
    ax1.axhline(1.0, color='k', ls=':', lw=1.2, label='Fixed-order NNLO (Weinzierl 0904.1077)')
    ax1.set_xlabel(r'$\tau = 1 - T$')
    ax1.set_ylabel(r'Ratio to Fixed-Order NNLO')
    ax1.set_title(r'Forensic Audit of 2502.01570 Fig. 1 ($\mathrm{N}^4\mathrm{LL}+\mathrm{NNLO}$)')
    ax1.set_xlim(0.035, 0.305); ax1.set_ylim(0.58, 1.25); ax1.grid(alpha=0.25)
    ax1.legend(loc='lower left', fontsize=7.8, frameon=True)

    # Right panel: Apples-to-apples Eq. (42) N^kLL + N^{k-1}LO reproduction vs 2603.06091 Fig. 7 vector benchmarks!
    bf7 = m3['buonocore_fig7_reproduction']
    bt = np.array(bf7['taus'])
    for bkey, lbl_short, col in [
        ('NNLL_tau_plus_NLO',  r'$\mathrm{NNLL}_\tau+\mathcal{O}(\alpha_s)$', '#1f77b4'),
        ('N3LL_tau_plus_NNLO', r'$\mathrm{N}^3\mathrm{LL}_\tau+\mathcal{O}(\alpha_s^2)$', '#2ca02c'),
        ('N4LL_tau_plus_N3LO', r'$\mathrm{N}^4\mathrm{LL}_\tau+\mathcal{O}(\alpha_s^3)$', '#d62728'),
    ]:
        ax2.plot(bt, bf7['curves'][bkey]['ours'], '-', color=col, label=f'Ours: {lbl_short}')
        ax2.plot(bt, bf7['curves'][bkey]['published'], 'o', ms=6.0, color=col, mfc='none', mew=1.8, label=f'2603.06091 Fig. 7: {lbl_short}')
    ax2.axhline(1.0, color='k', ls=':', lw=1.0)
    ax2.axvspan(0.06, 0.15, color='gray', alpha=0.10)
    ax2.set_xlabel(r'$\tau = 1 - T$')
    ax2.set_ylabel(r'Ratio to Consistent $\mathrm{N}^4\mathrm{LL}_N+\mathcal{O}(\alpha_s^3)$')
    ax2.set_title(r'Order-by-Order Convergence vs 2603.06091 Fig. 7')
    ax2.set_xlim(0.035, 0.198); ax2.set_ylim(0.94, 1.10); ax2.grid(alpha=0.25)
    ax2.legend(loc='lower right', fontsize=7.5, frameon=True)
    fig.tight_layout()
    fig.savefig(FIG_DIR / 'fig2_matched_forensic_reproduction.png', bbox_inches='tight')
    plt.close(fig)

    # --- Figure 3: Ingredient-by-Ingredient Ablation & 3/7/21-pt Scale Bands ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    abl = m3['ingredient_ablation_N3LL_NNLO']['configs']
    items = [
        ('baseline_D_p1_over_N_N0_pct', 'Baseline: Direct $p=1$ / Laplace $N_0$'),
        ('unshifted_D_unmod_over_N_unsh_pct', 'Unmodified $\\ell$ / Unshifted $N$'),
        ('p2_D_over_N_pct', 'Modified logs $p=2$ (both)'),
        ('muM_04_p1_D_over_N_N0_pct', r'Dynamical $\mu_M=0.4Q$ ($p=1$) / $N_0$'),
        ('born_norm_D_over_N_pct', r'$\sigma_0$ (Born) norm instead of $\sigma_{\rm tot}$'),
        ('multiplicative_D_over_N_pct', r'Multiplicative / $\log$-$R$ matching'),
        ('direct_varC_over_N_N0_pct', 'Direct Variant C (expanded)'),
        ('consistent_Ag_Nc_D_over_N_pct', r'Consistent $N_c(\Sigma=1)=-1.68$'),
        ('UNSUBTRACTED_Nc_m100_D_over_N_pct', r'UNSUBTRACTED $N_c=-1.00$ in $D$'),
        ('UNSUBTRACTED_Nc_sig1_D_over_N_pct', r'UNSUBTRACTED $N_c=-1.68$ in $D$'),
    ]
    y_pos = np.arange(len(items))
    v10 = [abl['0.1'][k] for k, _ in items]
    v15 = [abl['0.15'][k] for k, _ in items]
    ax1.barh(y_pos - 0.18, v10, height=0.34, color='#1f77b4', alpha=0.85, label=r'$\tau = 0.10$')
    ax1.barh(y_pos + 0.18, v15, height=0.34, color='#d62728', alpha=0.85, label=r'$\tau = 0.15$')
    ax1.axvline(0.0, color='k', lw=0.8)
    ax1.axvspan(-5, 5, color='green', alpha=0.08)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([lbl for _, lbl in items], fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlabel(r'Matched $(\mathrm{Direct}/\mathrm{Laplace} - 1)$ at $\mathrm{N}^3\mathrm{LL}+\mathrm{NNLO}$ [%]')
    ax1.set_title('Ingredient-by-Ingredient Matched Ablation')
    ax1.grid(axis='x', alpha=0.25)
    ax1.legend(loc='center right', frameon=True)

    # Right panel: 3-pt, 7-pt, 21-pt scale bands at N4LL+NNLO
    bt = np.array(m4['scale_bands']['taus'])
    bd = m4['scale_bands']['N4LL_NNLO']
    n7_lo = [bd[str(t)]['N_7pt_rel'][0] for t in bt]
    n7_hi = [bd[str(t)]['N_7pt_rel'][1] for t in bt]
    d7_lo = [bd[str(t)]['Dp1_7pt_rel'][0] for t in bt]
    d7_hi = [bd[str(t)]['Dp1_7pt_rel'][1] for t in bt]
    d21_lo = [bd[str(t)]['DmuM_21pt_rel'][0] for t in bt]
    d21_hi = [bd[str(t)]['DmuM_21pt_rel'][1] for t in bt]
    dp1_c = [bd[str(t)]['Dp1_over_N'] for t in bt]
    dm_c = [bd[str(t)]['DmuM_over_N'] for t in bt]
    ax2.fill_between(bt, n7_lo, n7_hi, color='#1f77b4', alpha=0.30, label=r'$\mathrm{N}^4\mathrm{LL}_N$ 7-pt $(\mu_R,\mu_L)$')
    ax2.fill_between(bt, d7_lo, d7_hi, color='#d62728', alpha=0.28, label=r'$\mathrm{N}^4\mathrm{LL}_\tau$ ($p=1$) 7-pt $(\mu_R,\mu_L)$')
    ax2.fill_between(bt, d21_lo, d21_hi, color='#2ca02c', alpha=0.18, hatch='//', edgecolor='#2ca02c', label=r'$\mathrm{N}^4\mathrm{LL}_\tau$ ($\mu_M$) 21-pt $(\mu_R,\mu_L,\mu_M)$')
    ax2.plot(bt, dp1_c, '-', color='#d62728', lw=1.6)
    ax2.plot(bt, dm_c, '--', color='#2ca02c', lw=1.6)
    ax2.axhline(1.0, color='#1f77b4', lw=1.4)
    ax2.axvspan(0.06, 0.15, color='gray', alpha=0.08)
    ax2.set_xlabel(r'$\tau = 1 - T$')
    ax2.set_ylabel(r'Ratio to Central $\mathrm{N}^4\mathrm{LL}_N+\mathrm{NNLO}$')
    ax2.set_title(r'Scale-Variation Bands at $\mathrm{N}^4\mathrm{LL}+\mathrm{NNLO}$')
    ax2.set_xlim(0.04, 0.25); ax2.set_ylim(0.92, 1.12); ax2.grid(alpha=0.25)
    ax2.legend(loc='upper left', fontsize=7.8, frameon=True)
    fig.tight_layout()
    fig.savefig(FIG_DIR / 'fig3_ingredient_ablation_and_bands.png', bbox_inches='tight')
    plt.close(fig)

    # --- Figure 4: Theta-Function Approximation & Delta alpha_s(m_Z) Sensitivity ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    tt = np.array(m4['theta_approx_LL']['taus'])
    f1 = np.array(m4['theta_approx_LL']['full_tauL1'])
    f2 = np.array(m4['theta_approx_LL']['full_tauL2'])
    sp1 = np.array(m4['theta_approx_LL']['saddle_SP'])
    tr1 = np.array(m4['theta_approx_LL']['trunc_theta'])
    ax1.plot(tt, f1 / tr1, 'o-', color='#d62728', label=r'Full LL exp (Eq. 52, $\tau_L$) / Theta-trunc')
    ax1.fill_between(tt, np.minimum(f1, f2) / tr1, np.maximum(f1, f2) / tr1, color='#d62728', alpha=0.20, label=r'Cutoff band $\tau_L \to 2\tau_L$')
    ax1.plot(tt, sp1 / tr1, '--', color='#1f77b4', label=r'Saddle-point (Eq. 56) / Theta-trunc')
    ax1.axhline(1.0, color='k', ls=':', lw=1.0)
    ax1.axvspan(0.06, 0.15, color='gray', alpha=0.10)
    ax1.set_xlabel(r'$\tau = 1 - T$')
    ax1.set_ylabel(r'Ratio to Theta-Truncated LL (Eq. 54)')
    ax1.set_title(r'Theta-Function Approximation Impact (2603.06091 Sec. 6)')
    ax1.set_xlim(0.015, 0.255); ax1.set_ylim(0.55, 2.20); ax1.grid(alpha=0.25)
    ax1.legend(loc='upper left', fontsize=8.0, frameon=True)

    ft_a = np.array(m4['alphas_sensitivity']['taus'])
    for lbl, col, mk in [('N3LL_NNLO', '#1f77b4', 'o'), ('N4LL_NNLO', '#d62728', 's')]:
        d_ir = [m4['alphas_sensitivity'][lbl]['by_tau'][str(t)]['Delta_as_irred'] * 1e3 for t in ft_a]
        d_un = [m4['alphas_sensitivity'][lbl]['by_tau'][str(t)]['Delta_as_unsub_m1'] * 1e3 for t in ft_a]
        ax2.plot(ft_a, d_ir, f'{mk}-', color=col, label=f'{lbl.replace("_","+")} Irreducible (Direct vs $N_0$)')
        ax2.plot(ft_a, d_un, f'{mk}--', color=col, alpha=0.75, label=f'{lbl.replace("_","+")} Unsubtracted $N_c=-1.0$')
    ax2.axhline(0.0, color='k', lw=0.8)
    ax2.axhline(6.1, color='gray', ls=':', lw=1.2, label=r'Ref. gap $0.1181 - 0.1120 = +6.1 \times 10^{-3}$')
    ax2.set_xlabel(r'$\tau = 1 - T$ (Fit Window)')
    ax2.set_ylabel(r'Implied $\Delta\alpha_s(m_Z) \times 10^{3}$')
    ax2.set_title(r'Implied $\Delta\alpha_s(m_Z)$ Shift Across $[0.06, 0.15]$')
    ax2.set_xlim(0.055, 0.155); ax2.set_ylim(-0.5, 11.0); ax2.grid(alpha=0.25)
    ax2.legend(loc='upper left', fontsize=7.6, frameon=True)
    fig.tight_layout()
    fig.savefig(FIG_DIR / 'fig4_theta_and_alphas_sensitivity.png', bbox_inches='tight')
    plt.close(fig)
    print(f"\nSaved 4 diagnostic figures in {FIG_DIR}/")


def main():
    t0 = time.time()
    print("PC-011667 Perturbative Thrust Resummation Benchmark Suite")
    print(f"alpha_s(m_Z) = {ALPHA_S_MZ}, Q = {Q_MZ} GeV, nf = {tr.NF}")

    fo = tr.WeinzierlFixedOrder(DATA_DIR / "weinzierl_thrust.json")
    bench = json.load(open(DATA_DIR / "published_benchmarks.json"))

    m1 = run_module1_calibration_and_convergence(fo, bench)
    m2 = run_module2_unmatched_ablation()
    m3 = run_module3_matched_ablation_and_forensics(fo, bench)
    m4 = run_module4_scale_bands_theta_alphas(fo)

    make_figures(m2, m3, m4, bench)

    results = {
        'metadata': {'alpha_s_mZ': ALPHA_S_MZ, 'Q_GeV': Q_MZ, 'nf': tr.NF, 'elapsed_sec': round(time.time() - t0, 2)},
        'module1_calibration_and_convergence': m1,
        'module2_unmatched_ablation': m2,
        'module3_matched_ablation_and_forensics': m3,
        'module4_scale_bands_theta_alphas': m4,
    }
    out_path = ROOT / "benchmark_results.json"
    def _clean(obj):
        if isinstance(obj, dict): return {k: _clean(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)): return [_clean(v) for v in obj]
        if isinstance(obj, (np.floating, float)): return float(obj)
        if isinstance(obj, (np.integer, int)) and not isinstance(obj, bool): return int(obj)
        if isinstance(obj, (np.bool_, bool)): return bool(obj)
        return obj
    with open(out_path, "w") as f:
        json.dump(_clean(results), f, indent=2)
    print(f"\nALL DONE in {time.time() - t0:.2f}s! Results written to {out_path}")


if __name__ == '__main__':
    main()
