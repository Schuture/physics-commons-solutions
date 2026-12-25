"""
Exact algebraic checks, convergence tests (one step finer than production settings),
and quantitative benchmarks against Wang & Yang [WY25] (PRB 111, 014512; arXiv:2408.09774v3),
Wang, Yuan & Yang [WY26] (arXiv:2606.04821v2), and Lu et al. / Chen et al. [Ch26b] (arXiv:2603.14519v5).

Writes: submission/PC-008365/benchmarks_convergence.json
"""
from __future__ import annotations
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from dsb_solver import (
    make_kgrid, solve_dsb, find_T_instability,
    fft_f_iw_to_tau_mid, fft_f_tau_mid_to_iw,
    fft_b_iw_to_tau_mid, fft_b_tau_mid_to_iw,
    superfluid_stiffness_bilayer, EV_TO_K,
)
from hund_sbmf import solve_hund_sbmf


def check_exact_identities() -> dict:
    """Verify particle constraint, gap equation, FFT convolutions, Ward identity, BS parity, and Hund dimer limit."""
    out = {}

    # 1. FFT convolution accuracy vs exact analytic Matsubara sums (free poles)
    T = 0.05
    beta = 1.0 / T
    N = 512
    wn = (2.0 * np.arange(N) + 1.0) * np.pi / beta
    vn = 2.0 * np.pi * np.arange(N) / beta
    ec, ech, eb = -0.3, 0.4, 0.6
    Gc = 1.0 / (1j * wn - ec)
    Gch = 1.0 / (1j * wn - ech)
    Gb = 1.0 / (1j * vn - eb)
    fc = 1.0 / (np.exp(beta * ec) + 1.0)
    fch = 1.0 / (np.exp(beta * ech) + 1.0)
    nb = 1.0 / np.expm1(beta * eb)
    # Exact direct Matsubara reference sums (N_ref = 4096) for Sig_c, Sig_b, Sig_zeta
    Nr = 4096
    wn_r0 = (2.0 * np.arange(-Nr, Nr) + 1.0) * np.pi / beta
    vn_r0 = 2.0 * np.pi * np.arange(-Nr, Nr) / beta
    sig_c_exact = np.array([
        float(np.real(np.sum(1.0 / ((1j * vn_r0 - 1j * w - ech) * (1j * vn_r0 - eb))) / beta))
        + 1j * float(np.imag(np.sum(1.0 / ((1j * vn_r0 - 1j * w - ech) * (1j * vn_r0 - eb))) / beta))
        for w in wn[:32]
    ])
    sig_b_exact = np.array([
        -np.sum(1.0 / ((1j * wn_r0 - ec) * (1j * v - 1j * wn_r0 - ech))) / beta
        for v in vn[:32]
    ])
    sig_z_exact = np.array([
        -2.0 * np.sum(1.0 / ((1j * wn_r0 - ec) * (1j * w - 1j * wn_r0 - eb))) / beta
        for w in wn[:32]
    ])
    Gc_t = fft_f_iw_to_tau_mid(Gc, beta, tail1=1.0, c_pole=ec)
    Gch_t = fft_f_iw_to_tau_mid(Gch, beta, tail1=1.0, c_pole=ech)
    Gb_t = fft_b_iw_to_tau_mid(Gb, beta, tail1=1.0, c_pole=eb)
    # Exact solver conventions: Sig_c = (-Gch_t[::-1]) * Gb_t, Sig_b = -Gc_t * Gch_t, Sig_zeta = -2 * Gc_t * Gb_t
    sig_c_fft = fft_f_tau_mid_to_iw((-Gch_t[::-1]) * Gb_t, beta, N)
    sig_b_fft = fft_b_tau_mid_to_iw(-Gc_t * Gch_t, beta, N)
    sig_z_fft = fft_f_tau_mid_to_iw(-2.0 * Gc_t * Gb_t, beta, N)
    out['fft_max_err'] = {
        'Sig_c': float(np.max(np.abs(sig_c_fft[:32] - sig_c_exact))),
        'Sig_b': float(np.max(np.abs(sig_b_fft[:32] - sig_b_exact))),
        'Sig_zeta': float(np.max(np.abs(sig_z_fft[:32] - sig_z_exact))),
    }

    # 2. DSB constraint, gap equation, and brute-force Eq. (S13)-(S15) + parity check
    kg24 = make_kgrid(24, t=1.0)
    r = solve_dsb(T=0.021, V=0.5, J=0.14, U=None, delta_d=None, mu=-1.44, kgrid=kg24, N_freq=512, tol=1e-7)
    beta_r = 1.0 / 0.021
    vn_r = 2.0 * np.pi * np.arange(512) / beta_r
    gb_r = 1j * vn_r - r['lam'] - r['Sig_b']
    denom_r = np.real(gb_r * np.conj(gb_r)) - r['Delta'] ** 2
    gap_sum = (denom_r[0] ** -1 + 2.0 * float(np.sum(denom_r[1:] ** -1))) / beta_r
    # Tail correction for sum_n 1/(vn^2 + E^2)
    le_r = r['lam'] + float(np.real(r['Sig_b'][-1]))
    E_r = np.sqrt(max(le_r * le_r - r['Delta'] ** 2, 1e-10))
    free_tail = (1.0 / np.tanh(0.5 * beta_r * E_r)) / (2.0 * E_r) - (
        (1.0 / (vn_r[0] ** 2 + E_r ** 2)) + 2.0 * float(np.sum(1.0 / (vn_r[1:] ** 2 + E_r ** 2)))
    ) / beta_r
    gap_sum_corr = gap_sum + free_tail

    # Finite-U constraint check
    ru = solve_dsb(T=0.025, V=0.5, J=0.5, U=7.0, delta_d=0.15, mu=-1.44, kgrid=kg24, N_freq=512, tol=1e-7)

    # Brute-force Eq. (S13) Gamma^0(i*pi*T, -i*pi*T) and leading eigenvector parity
    mw, ms = 64, 256
    W_f = np.real(r['G_chi'] * np.conj(r['G_chi']))
    m_sub = np.arange(-ms, ms)
    W_sub = np.where(m_sub >= 0, W_f[np.minimum(m_sub, 511)], W_f[np.minimum(-m_sub - 1, 511)])
    F_b = r['F_b']
    # Direct scalar sum for n=0, n'=-1 (i*pi*T, -i*pi*T)
    g0_bf = float(np.sum([
        (0.25 ** 2 / beta_r) * F_b[abs(m - 0)] * F_b[abs(m - 0)] * W_sub[m + ms]
        for m in m_sub if abs(m) < 512
    ]))
    # Full kernel parity check
    n_vec = np.arange(-mw, mw)
    idx_d = np.abs(m_sub[None, :] - n_vec[:, None])
    F_mat = np.where(idx_d < 512, F_b[np.minimum(idx_d, 511)], 0.0)
    A = F_mat * np.sqrt(W_sub[None, :] * (0.25 ** 2 / beta_r))
    G0_mat = A @ A.T
    wn_r = (2.0 * np.arange(mw) + 1.0) * np.pi / beta_r
    D_pos = np.empty(mw)
    for i0 in range(mw):
        den = 1j * wn_r[i0] - (kg24['eps0_f'] + 1.44) - r['Sig_c'][i0] * kg24['xi2_f']
        D_pos[i0] = (2.0 / beta_r) * float(np.sum(kg24['w_f'] * kg24['xi4_f'] / (den.real ** 2 + den.imag ** 2)))
    D_full = np.concatenate([D_pos[::-1], D_pos])
    sqD = np.sqrt(D_full)
    vals, vecs = np.linalg.eigh(sqD[:, None] * G0_mat * sqD[None, :])
    v_top = vecs[:, -1]
    parity = float(np.dot(v_top, v_top[::-1]))

    # 3. Free-metal superfluid stiffness Ward identity
    zero_sig = np.zeros(256, dtype=np.complex128)
    rho_zero_gap = superfluid_stiffness_bilayer(zero_sig, -1.44, kg24, 0.0, 0.02, 256, use_self_energy=False)
    rho_fin_gap = superfluid_stiffness_bilayer(zero_sig, -1.44, kg24, 0.2, 0.02, 256, use_self_energy=False)
    # Exact free-fermion diamagnetic stiffness at T=0: 0.5 * (-2 * <txx * f>) wait: D_s = <txx * n_k>
    eps_mu = kg24['eps0'] + 1.44
    f_0 = (eps_mu < 0.0).astype(float)
    D_s_free_exact_T0 = 0.5 * float(np.mean(2.0 * kg24['txx'] * f_0))  # per bilayer = 0.5 * D_s_layer

    # 4. Hund SBMF exact dimer limit & weak-coupling BCS ratio
    r_dim = solve_hund_sbmf(J_perp=1.0, n_x=0.9999, t=1.0, nk=16, gutzwiller=False)
    r_bcs = solve_hund_sbmf(J_perp=0.60, n_x=0.60, t=1.0, nk=128, gutzwiller=False)

    out['dsb_constraints'] = {
        'U_inf_n_sum_err': float(abs(r['n_b'] + r['n_chi'] + r['n_zeta'] - 1.0)),
        'U_inf_gap_lhs': float(gap_sum_corr),
        'U_inf_gap_rhs': float(1.0 / 0.14),
        'U_inf_gap_rel_err': float(abs(gap_sum_corr - 1.0 / 0.14) * 0.14),
        'U7_n_sum_err': float(abs(ru['n_b'] + ru['n_chi'] + ru['n_zeta'] - 1.0)),
        'U7_delta_d_err': float(abs((ru['n_chi'] - ru['n_zeta']) - 0.15)),
        'Gamma0_00_solver': float(r['Gamma_bare_00']),
        'Gamma0_00_bruteforce': float(g0_bf),
        'BS_top_eig_parity': parity,
        'BS_top_eig': float(vals[-1]),
    }
    out['stiffness_ward'] = {
        'rho_s_Delta0': float(rho_zero_gap),
        'rho_s_Delta0p2_T0p02': float(rho_fin_gap),
        'rho_s_free_exact_T0_upper_bound': float(D_s_free_exact_T0),
    }
    out['hund_sbmf_checks'] = {
        'dimer_T_pair': float(r_dim['T_pair']),
        'dimer_T_pair_exact': 0.1875,
        'dimer_order_sq_sum': float(r_dim['Delta_p'] ** 2 + r_dim['chi_perp'] ** 2),
        'bcs_2Delta_over_Tc': float(2.0 * r_bcs['Delta_MF0'] / r_bcs['T_pair']) if r_bcs['T_pair'] > 0 else 0.0,
        'bcs_exact': 3.528,
    }
    return out


def run_convergence() -> dict:
    """Grid/cutoff convergence tables going one step finer than production (nk=24, N_freq=512, M_win=64, M_sum=256)."""
    res = {'nk_Uinf': [], 'nk_U7_V1': [], 'N_freq_U7': [], 'M_win_U7': [], 'M_sum_U7': [], 'hund_nk': []}

    for nk in [16, 24, 32, 48]:
        kg = make_kgrid(nk, t=1.0)
        r1 = solve_dsb(T=0.021, V=0.5, J=0.14, U=None, delta_d=None, mu=-1.44, kgrid=kg, N_freq=512, tol=1e-7)
        res['nk_Uinf'].append({'nk': nk, 'bs_eig': float(r1['bs_eig']), 'Delta': float(r1['Delta']), 'n_c': float(r1['n_c'])})
        r2 = solve_dsb(T=0.030, V=1.0, J=0.50, U=7.0, delta_d=0.08, mu=-1.2302, kgrid=kg, N_freq=512, tol=1e-7)
        res['nk_U7_V1'].append({'nk': nk, 'bs_eig': float(r2['bs_eig']), 'Delta': float(r2['Delta']), 'n_c': float(r2['n_c'])})

    kg24 = make_kgrid(24, t=1.0)
    for nf in [256, 512, 1024, 2048]:
        r = solve_dsb(T=0.025, V=0.5, J=0.5, U=7.0, delta_d=0.15, mu=-1.44, kgrid=kg24, N_freq=nf, tol=1e-7, M_win=64, M_sum=256)
        res['N_freq_U7'].append({'N_freq': nf, 'bs_eig': float(r['bs_eig']), 'Delta': float(r['Delta']), 'n_c': float(r['n_c'])})

    for mw in [1, 8, 16, 32, 64, 128]:
        r = solve_dsb(T=0.015, V=0.5, J=0.5, U=7.0, delta_d=0.40, mu=-1.44, kgrid=kg24, N_freq=512, tol=1e-7, M_win=mw, M_sum=256)
        res['M_win_U7'].append({'M_win': mw, 'bs_eig': float(r['bs_eig'])})

    for ms in [64, 128, 256, 512]:
        r = solve_dsb(T=0.015, V=0.5, J=0.5, U=7.0, delta_d=0.40, mu=-1.44, kgrid=kg24, N_freq=512, tol=1e-7, M_win=64, M_sum=ms)
        res['M_sum_U7'].append({'M_sum': ms, 'bs_eig': float(r['bs_eig'])})

    for nk in [32, 64, 128, 256]:
        rh = solve_hund_sbmf(J_perp=0.8, n_x=0.60, t=1.0, nk=nk, gutzwiller=False)
        res['hund_nk'].append({'nk': nk, 'T_pair': float(rh['T_pair']), 'T_BEC': float(rh['T_BEC']), 'Delta_MF0': float(rh['Delta_MF0'])})

    return res


def run_wy_benchmarks() -> dict:
    """Compare directly against [WY25] Fig. 2(a-c) and [WY26] Fig. 1(a)."""
    kg24 = make_kgrid(24, t=1.0)
    out = {'WY25_Fig2b_T0p01': [], 'WY25_Fig2c_Vscale': [], 'WY26_Fig1a_J0p5': [], 'WY26_Fig1a_J0p1': [], 'WY26_Fig1a_J0p5_diluted': []}

    # [WY25] Fig. 2(b) at V=0.5, U=inf, T=0.01 (approximate published values read from Fig. 2b)
    for J, pub in [(0.10, (0.46, 0.54, 0.62, 0.00)), (0.12, (0.88, 0.12, 0.57, 0.09)),
                   (0.14, (0.90, 0.10, 0.57, 0.11)), (0.20, (0.92, 0.08, 0.56, 0.16)),
                   (0.30, (0.93, 0.07, 0.56, 0.24)), (0.50, (0.95, 0.05, 0.55, 0.41))]:
        r = solve_dsb(T=0.01, V=0.5, J=J, U=None, delta_d=None, mu=-1.44, kgrid=kg24, N_freq=512, tol=1e-7)
        out['WY25_Fig2b_T0p01'].append({
            'J': J, 'n_b': float(r['n_b']), 'n_chi': float(r['n_chi']), 'n_c': float(r['n_c']), 'Delta': float(r['Delta']),
            'pub_approx': {'n_b': pub[0], 'n_chi': pub[1], 'n_c': pub[2], 'Delta': pub[3]},
        })

    # [WY25] Fig. 2(c) peak (V, J_max, T_pub_max)
    for V, Jm, Tp_pub in [(0.25, 0.04, 0.0073), (0.50, 0.14, 0.0210), (0.75, 0.25, 0.0410), (1.00, 0.38, 0.0640)]:
        r_pub = solve_dsb(T=Tp_pub, V=V, J=Jm, U=None, delta_d=None, mu=-1.44, kgrid=kg24, N_freq=512, tol=1e-7)
        r1 = find_T_instability(V=V, J=Jm, U=None, delta_d=None, mu=-1.44, kgrid=kg24, bs_thresh=1.0, T_min=0.001, T_max=0.15)
        r6 = find_T_instability(V=V, J=Jm, U=None, delta_d=None, mu=-1.44, kgrid=kg24, bs_thresh=0.625, T_min=0.001, T_max=0.15)
        out['WY25_Fig2c_Vscale'].append({
            'V': V, 'J_max': Jm, 'T_pub': Tp_pub,
            'bs_eig_at_T_pub': float(r_pub['bs_eig']),
            'T_pair_bs1p0': float(r1['T_pair']),
            'T_pair_bs0p625': float(r6['T_pair']),
            'ratio_Tpub_to_bs1p0': float(Tp_pub / r1['T_pair']) if r1['T_pair'] > 0 else 0.0,
        })

    # [WY26] Fig. 1(a): V=0.5, U=7.0, J=0.5 (pub Tc already multiplied by 0.3)
    wy26_j05_pub = [(-0.30, 0.0079, 0.21), (-0.10, 0.0127, 0.32), (0.00, 0.0135, 0.402),
                    (0.05, 0.0079, 0.38), (0.10, 0.0118, 0.35), (0.15, 0.0123, 0.33),
                    (0.20, 0.0115, 0.30), (0.30, 0.0086, 0.24), (0.40, 0.0046, 0.173)]
    for dd, tc_pub, D_pub in wy26_j05_pub:
        r1 = find_T_instability(V=0.5, J=0.5, U=7.0, delta_d=dd, mu=-1.44, kgrid=kg24, bs_thresh=1.0, T_min=0.002, T_max=0.12)
        r6 = find_T_instability(V=0.5, J=0.5, U=7.0, delta_d=dd, mu=-1.44, kgrid=kg24, bs_thresh=0.625, T_min=0.002, T_max=0.12)
        rd = solve_dsb(T=0.004, V=0.5, J=0.5, U=7.0, delta_d=dd, mu=-1.44, kgrid=kg24, N_freq=512, tol=2e-6, max_iter=150)
        out['WY26_Fig1a_J0p5'].append({
            'delta_d': dd, 'pub_0p3Tp': tc_pub, 'pub_Delta': D_pub,
            'T_pair_bs1p0': float(r1['T_pair']), '0p3_T_pair_bs1p0': float(0.3 * r1['T_pair']),
            'T_pair_bs0p625': float(r6['T_pair']), '0p3_T_pair_bs0p625': float(0.3 * r6['T_pair']),
            'Delta_T0p004': float(rd['Delta']),
        })
        # Also test J_eff = J * (1 - |delta_d|)^2 hypothesis
        J_eff = 0.5 * ((1.0 - abs(dd)) ** 2)
        rd_dil = solve_dsb(T=0.004, V=0.5, J=J_eff, U=7.0, delta_d=dd, mu=-1.44, kgrid=kg24, N_freq=512, tol=2e-6, max_iter=150)
        out['WY26_Fig1a_J0p5_diluted'].append({'delta_d': dd, 'J_eff': J_eff, 'Delta_T0p004': float(rd_dil['Delta']), 'pub_Delta': D_pub})

    # [WY26] Fig. 1(a): V=0.5, U=7.0, J=0.1
    wy26_j01_pub = [(-0.20, 0.0026), (-0.10, 0.0036), (0.00, 0.0046), (0.05, 0.0039),
                    (0.10, 0.0040), (0.15, 0.0026), (0.20, 0.0013)]
    for dd, tc_pub in wy26_j01_pub:
        r1 = find_T_instability(V=0.5, J=0.1, U=7.0, delta_d=dd, mu=-1.44, kgrid=kg24, bs_thresh=1.0, T_min=0.0015, T_max=0.05)
        r6 = find_T_instability(V=0.5, J=0.1, U=7.0, delta_d=dd, mu=-1.44, kgrid=kg24, bs_thresh=0.625, T_min=0.0015, T_max=0.05)
        out['WY26_Fig1a_J0p1'].append({
            'delta_d': dd, 'pub_0p3Tp': tc_pub,
            '0p3_T_pair_bs1p0': float(0.3 * r1['T_pair']),
            '0p3_T_pair_bs0p625': float(0.3 * r6['T_pair']),
        })

    return out


def main():
    t0 = time.time()
    print("Running exact identity checks...", flush=True)
    ident = check_exact_identities()
    print(f"  FFT max errs: {ident['fft_max_err']}", flush=True)
    print(f"  DSB constraints: {ident['dsb_constraints']}", flush=True)
    print(f"  Stiffness Ward: {ident['stiffness_ward']}", flush=True)
    print(f"  Hund SBMF checks: {ident['hund_sbmf_checks']}", flush=True)

    print("Running convergence tables...", flush=True)
    conv = run_convergence()
    print(f"  nk_Uinf: {conv['nk_Uinf']}", flush=True)
    print(f"  N_freq_U7: {conv['N_freq_U7']}", flush=True)

    print("Running [WY25] & [WY26] benchmarks...", flush=True)
    bench = run_wy_benchmarks()
    for row in bench['WY25_Fig2c_Vscale']:
        print(f"  WY25 V={row['V']:.2f}: bs(T_pub)={row['bs_eig_at_T_pub']:.4f}, Tp(1.0)={row['T_pair_bs1p0']:.4f}, Tp(0.625)={row['T_pair_bs0p625']:.4f}, T_pub={row['T_pub']:.4f}", flush=True)
    for row in bench['WY26_Fig1a_J0p5']:
        print(f"  WY26 J=0.5 d={row['delta_d']:+.2f}: pub={row['pub_0p3Tp']:.4f}, 0.3*Tp(1.0)={row['0p3_T_pair_bs1p0']:.4f}, 0.3*Tp(0.625)={row['0p3_T_pair_bs0p625']:.4f}, D={row['Delta_T0p004']:.3f} (pub {row['pub_Delta']:.3f})", flush=True)

    payload = {'identities': ident, 'convergence': conv, 'benchmarks': bench, 'elapsed_s': float(time.time() - t0)}
    out_path = os.path.join(HERE, 'benchmarks_convergence.json')
    with open(out_path, 'w') as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {out_path} in {payload['elapsed_s']:.1f}s", flush=True)


if __name__ == '__main__':
    main()
