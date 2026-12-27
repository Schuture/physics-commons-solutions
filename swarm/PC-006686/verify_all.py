"""Comprehensive verification suite for PC-006686 (relativistic three-neutron integral equations).

Saves checkpointed results section-by-section to submission/PC-006686/data/verify_summary.json.
Runs single-core in ~2-3 minutes with <500 MB RAM.
"""

import json
import math
import os
import sys
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from kinematics import (
    wigner_rotation_D_half, rotation_D_j_euler, euler_to_SO3,
    build_JP_channels, build_channel_couplings, basis_20_labels, Y_lm_complex,
    qcotd_schaaf_sharpe, make_ere_model, M2Q_channel, K2Q_inv_channel,
    rho_tilde_Q, sigma_of_kmag, qstar_of_sigma, k_thr_from_E, k_max_from_cutoff,
    cutoff_H, boost_from_cmf,
)
from kernels import (
    SIGMA_X, SIGMA_Y, SIGMA_Z, EYE2,
    G_spin_matrix_20, G_inf_Q_dimer, GPartialWaveProjector,
    I_prime_Q_analytic, I_prime_Q_numerical,
    K_lab_direct_eval, K_Q_lab_32_complex, K_Q_dimer_20,
    project_K_Q_to_JP, eval_Xuu_from_JP, antisymmetrize_3n,
)
from fast_g import FastGProjector, _log_int_batch
from solver import (
    make_bound_state_contour, make_hybrid_contour, measure_weights,
    eval_M2Q_diag, ThreeNeutronJPSolver, _gl_panel,
)
from observables import (
    make_cusp_real_mesh, build_Kdf_rank1, build_G_S_real_vec,
    solve_JP_point, solve_JP_extrap, make_on_shell_triad, check_antisymmetry_36,
)

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
OUT_PATH = os.path.join(DATA_DIR, "verify_summary.json")


def _to_json(obj):
    if isinstance(obj, (np.floating, float)):
        return float(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.complexfloating, complex)):
        return {"re": float(obj.real), "im": float(obj.imag)}
    if isinstance(obj, np.ndarray):
        return [_to_json(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_json(x) for x in obj]
    return obj


def _save(results):
    with open(OUT_PATH, "w") as f:
        json.dump(_to_json(results), f, indent=2)


def _wigner_ref_2512(beta1, beta2):
    """Independent reference for 2512.24508 eq. (2.15) using explicit axis-angle matrix exp."""
    b1 = np.asarray(beta1, dtype=np.float64)
    b2 = np.asarray(beta2, dtype=np.float64)
    g1 = 1.0 / math.sqrt(1.0 - float(np.dot(b1, b1)))
    g2 = 1.0 / math.sqrt(1.0 - float(np.dot(b2, b2)))
    gp = g1 * g2 * (1.0 - float(np.dot(b1, b2)))
    c_theta = (1.0 + g1 + g2 + gp) / math.sqrt(2.0 * (1.0 + g1) * (1.0 + g2) * (1.0 + gp))
    c_theta = min(1.0, max(-1.0, c_theta))
    theta = 2.0 * math.acos(c_theta)
    cross = np.cross(b1, b2)
    nc = float(np.linalg.norm(cross))
    if nc < 1e-15 or theta < 1e-15:
        return np.eye(2, dtype=np.complex128)
    nhat = cross / nc
    # Note: R(b1, b2) has D^(1/2)(R) = exp(+i (theta/2) n . sigma) matching kinematics.wigner_rotation_D_half
    return expm(+0.5j * theta * (nhat[0] * SIGMA_X + nhat[1] * SIGMA_Y + nhat[2] * SIGMA_Z))


def _G_spin_explicit_8x8(beta_Pp, beta_Pk, p_hat, k_hat, b_hat, fermi_sign=-1.0):
    """Independent 8x8 lab-frame contraction of G_spin using explicit spin-1/2 Wigner matrices."""
    from kinematics import build_C20_from_32
    # Clebsch-Gordan singlet/triplet basis for pair spins (m_a, m_b)
    def pair_vec(s, mus):
        v = np.zeros(4, dtype=np.complex128)
        if (s, mus) == (0, 0):
            v[1] = 1.0 / math.sqrt(2.0)
            v[2] = -1.0 / math.sqrt(2.0)
        elif (s, mus) == (1, 1):
            v[0] = 1.0
        elif (s, mus) == (1, 0):
            v[1] = 1.0 / math.sqrt(2.0)
            v[2] = 1.0 / math.sqrt(2.0)
        elif (s, mus) == (1, -1):
            v[3] = 1.0
        return v

    # Lab-frame switch operator: |m_p, m_a', m_b'> = |m_a, m_k, m_b> * fermi_sign
    G_lab = np.zeros((8, 8), dtype=np.complex128)
    for ma in range(2):
        for mk in range(2):
            for mb in range(2):
                rf = ma * 4 + mk * 2 + mb
                ci = mk * 4 + ma * 2 + mb
                G_lab[rf, ci] = fermi_sign

    Uk = wigner_rotation_D_half(beta_Pp, k_hat, inverse=True)
    Ub_p = wigner_rotation_D_half(beta_Pp, b_hat, inverse=True)
    Dp = np.kron(EYE2, np.kron(Uk, Ub_p))  # final pair is (a'=k, b'=b), boosted by beta_Pp

    Uk_k = wigner_rotation_D_half(beta_Pk, p_hat, inverse=True)
    Ub_k = wigner_rotation_D_half(beta_Pk, b_hat, inverse=True)
    Dk = np.kron(EYE2, np.kron(Uk_k, Ub_k))  # initial pair is (a=p, b=b), boosted by beta_Pk
    G_dim = Dp.conj().T @ G_lab @ Dk
    # Project onto (s, mu_s, m_spec) basis (8 states)
    keys = [(0, 0), (1, 1), (1, 0), (1, -1)]
    U_s = np.zeros((8, 8), dtype=np.complex128)
    for ik, (s, mus) in enumerate(keys):
        pv = pair_vec(s, mus)
        for ms in range(2):
            row = ik * 2 + ms
            for mab in range(4):
                U_s[row, ms * 4 + mab] = pv[mab]
    return U_s @ G_dim @ U_s.conj().T


def section_1_kinematics():
    print("[1/7] Kinematics, Wigner D^(1/2), G_spin, and G_inf SO(3) / Hermiticity ...", flush=True)
    rng = np.random.default_rng(42)
    max_wig_ref = 0.0
    max_wig_unit = 0.0
    max_wig_inv = 0.0
    for _ in range(30):
        b1 = rng.uniform(-0.4, 0.4, 3)
        b2 = rng.uniform(-0.4, 0.4, 3)
        D = wigner_rotation_D_half(b1, b2, inverse=False)
        Di = wigner_rotation_D_half(b1, b2, inverse=True)
        Dref = _wigner_ref_2512(b1, b2)
        max_wig_ref = max(max_wig_ref, float(np.max(np.abs(D - Dref))))
        max_wig_unit = max(max_wig_unit, float(np.max(np.abs(D @ D.conj().T - EYE2))))
        max_wig_inv = max(max_wig_inv, float(np.max(np.abs(D @ Di - EYE2))))

    # G_spin_matrix_20 Hermiticity + explicit 8x8 comparison
    P0 = np.zeros(3)
    p = np.array([0.05, -0.08, 0.14])
    k = np.array([-0.09, 0.06, 0.11])
    wp = math.sqrt(np.dot(p, p) + 1.0)
    wk = math.sqrt(np.dot(k, k) + 1.0)
    b = -(p + k)
    wb = math.sqrt(np.dot(b, b) + 1.0)
    E = 3.12
    Gs_pk = G_spin_matrix_20(E, P0, p, k, fermi_sign=-1.0, include_wigner=True).reshape(8, 8)
    Gs_kp = G_spin_matrix_20(E, P0, k, p, fermi_sign=-1.0, include_wigner=True).reshape(8, 8)
    Gs_herm = float(np.max(np.abs(Gs_pk - Gs_kp.conj().T)))
    G_ref8 = _G_spin_explicit_8x8(-p / (E - wp), -k / (E - wk), p / wp, k / wk, b / wb, fermi_sign=-1.0)
    Gs_s0 = Gs_pk[:2, :2]
    Gs_8_diff = float(np.max(np.abs(Gs_s0 - G_ref8[:2, :2])))

    # SO(3) invariance & Hermiticity of G_inf_Q_dimer (real and complex E)
    G_real_pk = G_inf_Q_dimer(3.10 + 1e-5j, P0, p, k, lmax=1, include_wigner=True)
    G_real_kp = G_inf_Q_dimer(3.10 - 1e-5j, P0, k, p, lmax=1, include_wigner=True)
    herm_real = float(np.max(np.abs(G_real_pk - G_real_kp.conj().T)) / np.max(np.abs(G_real_pk)))
    G_c_pk = G_inf_Q_dimer(3.10 + 0.05j, P0, p, k, lmax=1, include_wigner=True)
    G_c_kp = G_inf_Q_dimer(3.10 - 0.05j, P0, k, p, lmax=1, include_wigner=True)
    herm_complex = float(np.max(np.abs(G_c_pk - G_c_kp.conj().T)) / np.max(np.abs(G_c_pk)))

    # SO(3) rotation test with D^{(l)} x D^{(s)} x D^{(1/2)}
    al, be, ga = 0.73, 1.12, -0.45
    R = euler_to_SO3(al, be, ga)
    D1 = rotation_D_j_euler(1.0, al, be, ga)
    Dh = rotation_D_j_euler(0.5, al, be, ga)
    # Basis ordering in kernels.basis_20_labels(lmax=1):
    # (0,0,0,0,ms) [2] + (1,m,1,mus,ms) [18]
    U20 = np.zeros((20, 20), dtype=np.complex128)
    U20[:2, :2] = Dh
    U20[2:, 2:] = np.kron(D1, np.kron(D1, Dh))
    G_rot = G_inf_Q_dimer(3.10 + 0.02j, P0, R @ p, R @ k, lmax=1, include_wigner=True)
    G_orig = G_inf_Q_dimer(3.10 + 0.02j, P0, p, k, lmax=1, include_wigner=True)
    so3_err = float(np.max(np.abs(G_rot - U20 @ G_orig @ U20.conj().T)) / np.max(np.abs(G_orig)))

    # Also verify rho_tilde^Q + K_2^{-1} = M_2^{-1} identity above & below threshold
    max_m2_id = 0.0
    for l_val, j_val, s_val in [(0, 0, 0), (1, 0, 1), (1, 1, 1), (1, 2, 1)]:
        for km in [0.05, 0.20, 0.365, 0.375, 0.379]:
            sig = sigma_of_kmag(3.10, km)
            m2 = M2Q_channel(j_val, l_val, s_val, sig, qcotd_schaaf_sharpe)
            k2i = K2Q_inv_channel(j_val, l_val, s_val, sig, qcotd_schaaf_sharpe)
            rt = rho_tilde_Q(l_val, sig)
            err = abs(1.0 / m2 - (k2i + rt)) / max(abs(1.0 / m2), 1e-30)
            max_m2_id = max(max_m2_id, float(err))

    res = {
        "wigner_vs_2512_eq215": max_wig_ref,
        "wigner_unitarity": max_wig_unit,
        "wigner_inverse": max_wig_inv,
        "G_spin_hermiticity": Gs_herm,
        "G_spin_vs_explicit_8x8_s0": Gs_8_diff,
        "G_inf_herm_real_E": herm_real,
        "G_inf_herm_complex_E": herm_complex,
        "G_inf_SO3_invariance": so3_err,
        "M2_K2inv_rho_tilde_identity": max_m2_id,
    }
    print("  ", res, flush=True)
    return res


def section_2_partial_wave_G():
    print("[2/7] FastG vs ref G, complex-E holomorphicity, and independent 3D angular quadrature ...", flush=True)
    ks_r = np.array([0.05, 0.18, 0.32])
    E_c = 3.10 + 1e-3j
    E_cc = 3.10 + 0.04j
    fast_vs_ref_real = {}
    fast_vs_ref_cplx = {}
    dG_vs_ref = {}
    sym_T_err = {}
    herm_cplx_E = {}
    cr_holo = {}

    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1)]:
        lbl = f"{int(2*J)}/2{'+' if P > 0 else '-'}"
        fp = FastGProjector(J, P, lmax=1, n_x=20, include_wigner=True)
        gp = GPartialWaveProjector(J, P, lmax=1, n_x=20, include_wigner=True)
        nc = fp.n_chan
        # Real + i*eps
        Gf = fp.build_grid(E_c, ks_r, ks_r, use_subtraction=True, real_E_wigner=False)
        Gp = np.zeros_like(Gf)
        for i, pi in enumerate(ks_r):
            for j, kj in enumerate(ks_r):
                Gp[i*nc:(i+1)*nc, j*nc:(j+1)*nc] = gp.project(E_c, pi, kj)
        fast_vs_ref_real[lbl] = float(np.max(np.abs(Gf - Gp)) / np.max(np.abs(Gp)))
        # real_E_wigner=True symmetry
        Gft = fp.build_grid(E_c, ks_r, ks_r, use_subtraction=True, real_E_wigner=True)
        sym_T_err[lbl] = float(np.max(np.abs(Gft - Gft.T)) / np.max(np.abs(Gft)))
        # Complex momenta contour
        ks_c = np.array([0.05 - 0.01j, 0.18 - 0.02j, 0.30 - 0.01j])
        Gfc = fp.build_grid(E_cc, ks_c, ks_c, use_subtraction=True, real_E_wigner=False)
        Gpc = np.zeros_like(Gfc)
        for i, pi in enumerate(ks_c):
            for j, kj in enumerate(ks_c):
                Gpc[i*nc:(i+1)*nc, j*nc:(j+1)*nc] = gp.project(E_cc, pi, kj)
        fast_vs_ref_cplx[lbl] = float(np.max(np.abs(Gfc - Gpc)) / np.max(np.abs(Gpc)))
        # delta_G
        dGf = fp.build_delta_G_grid(3.10, ks_r)
        dGp = np.zeros_like(dGf)
        for i, pi in enumerate(ks_r):
            for j, kj in enumerate(ks_r):
                dGp[i*nc:(i+1)*nc, j*nc:(j+1)*nc] = gp.delta_G_project(3.10, pi, kj)
        dG_vs_ref[lbl] = float(np.max(np.abs(dGf - dGp)) / max(np.max(np.abs(dGp)), 1e-30))
        # Complex-E Hermiticity: G(E_c) == G(E_c^*)^dag
        Gm = fp.build_grid(E_cc.conjugate(), ks_r, ks_r, use_subtraction=True, real_E_wigner=False)
        Gp2 = fp.build_grid(E_cc, ks_r, ks_r, use_subtraction=True, real_E_wigner=False)
        herm_cplx_E[lbl] = float(np.max(np.abs(Gp2 - Gm.conj().T)) / np.max(np.abs(Gp2)))
        # Cauchy-Riemann holomorphicity in E at E = 3.10 + 0.05j
        h = 1e-6
        dE_r = (fp.build_grid(3.10 + 0.05j + h, [0.12], [0.18]) - fp.build_grid(3.10 + 0.05j - h, [0.12], [0.18])) / (2*h)
        dE_i = (fp.build_grid(3.10 + 0.05j + 1j*h, [0.12], [0.18]) - fp.build_grid(3.10 + 0.05j - 1j*h, [0.12], [0.18])) / (2j*h)
        cr_holo[lbl] = float(np.max(np.abs(dE_r - dE_i)) / np.max(np.abs(dE_r)))

    # Holomorphic complex-pole x0_c subtraction test inside exchange cut at tiny eps=1e-4!
    pole_sub_err = {}
    for (pm, km) in [(0.15, 0.25), (0.20, 0.30), (0.12, 0.243)]:
        Ec_t = 3.10 + 1e-4j
        g12 = FastGProjector(0.5, +1, lmax=1, n_x=12, include_wigner=True).build_grid(Ec_t, [pm], [km], real_E_wigner=True)
        g128 = FastGProjector(0.5, +1, lmax=1, n_x=128, include_wigner=True).build_grid(Ec_t, [pm], [km], real_E_wigner=True)
        pole_sub_err[f"p={pm},k={km}"] = float(np.max(np.abs(g12 - g128)) / np.max(np.abs(g128)))

    # Independent 3D angular quadrature (NO z-axis assumption on p_hat!)
    # G^{JP}(p, k) = (1/(2J+1)) sum_{M_J} int dOmega_p/(4pi) dOmega_k/(4pi) * (4pi) U_p G_20(p_vec, k_vec) U_k^dag
    # By azimuthal symmetry around z we average over (cos_tp, cos_tk, dphi = phi_k - phi_p)!
    p_m, k_m = 0.10, 0.14
    E_q = 3.10 + 0.04j
    tp_x, tp_w = leggauss(6)
    tk_x, tk_w = leggauss(12)
    n_phi = 10
    phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    w_phi = 1.0 / n_phi
    P0 = np.zeros(3)
    quad3d_err = {}
    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, -1)]:
        lbl = f"{int(2*J)}/2{'+' if P > 0 else '-'}"
        chans = build_JP_channels(J, P, lmax=1)
        nc = len(chans)
        j2 = int(round(2 * J))
        m_js = [J - q for q in range(j2 + 1)]
        coups_mj = [build_channel_couplings(J, mj, chans, lmax=1) for mj in m_js]
        G_acc = np.zeros((nc, nc), dtype=np.complex128)
        for xp, wp_gl in zip(tp_x, tp_w):
            thp = math.acos(float(xp))
            pv = np.array([p_m * math.sin(thp), 0.0, p_m * float(xp)])  # phi_p = 0, thp != 0!
            Up_list = []
            for coups in coups_mj:
                Up = np.zeros((nc, 20), dtype=np.complex128)
                for a, entries in enumerate(coups):
                    La = chans[a][0]
                    for idx, ML, c in entries:
                        Up[a, idx] += c * Y_lm_complex(La, ML, thp, 0.0)
                Up_list.append(Up)
            for xk, wk_gl in zip(tk_x, tk_w):
                thk = math.acos(float(xk))
                sk = math.sin(thk)
                for ph in phis:
                    kv = np.array([k_m * sk * math.cos(ph), k_m * sk * math.sin(ph), k_m * float(xk)])
                    G20 = G_inf_Q_dimer(E_q, P0, pv, kv, lmax=1, include_wigner=True)
                    wt = (0.5 * wp_gl) * (0.5 * wk_gl) * w_phi * (4.0 * math.pi)
                    blk = np.zeros((nc, nc), dtype=np.complex128)
                    for Up, coups in zip(Up_list, coups_mj):
                        Uk = np.zeros((nc, 20), dtype=np.complex128)
                        for a, entries in enumerate(coups):
                            La = chans[a][0]
                            for idx, ML, c in entries:
                                Uk[a, idx] += c * Y_lm_complex(La, ML, thk, ph)
                        blk += (Up.conj() @ G20) @ Uk.T
                    G_acc += wt * blk
        G_3d = G_acc / (2.0 * J + 1.0)
        G_1d = FastGProjector(J, P, lmax=1, n_x=24, include_wigner=True).build_grid(E_q, [p_m], [k_m])
        quad3d_err[lbl] = float(np.max(np.abs(G_3d - G_1d)) / np.max(np.abs(G_1d)))

    res = {
        "fast_vs_ref_real_eps": fast_vs_ref_real,
        "fast_vs_ref_complex_contour": fast_vs_ref_cplx,
        "delta_G_vs_ref": dG_vs_ref,
        "real_E_wigner_G_transpose_sym": sym_T_err,
        "complex_E_hermiticity": herm_cplx_E,
        "cauchy_riemann_holomorphicity": cr_holo,
        "complex_x0_sub_n12_vs_n128_eps1e4": pole_sub_err,
        "quad3d_vs_1d_JP_wigner_on": quad3d_err,
    }
    print("  ", res, flush=True)
    return res


def section_3_I_and_Kdf():
    print("[3/7] Table 1 integrals, I'^Q, K_A/K_B ranks, K_A=3 K_B, global rank-1, l=2 truncation ...", flush=True)
    # Table 1 of 2512.24508 analytic formulas vs direct scipy.integrate.quad
    def _tbl1_check(beta, r):
        def _I(fn):
            return quad(fn, -1.0, 1.0, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        I1_q = _I(lambda x: 1.0 / (1.0 + beta * x))
        I2_q = _I(lambda x: x / (1.0 + beta * x))
        I3_q = _I(lambda x: (1.0 - x*x) / (1.0 + beta * x))
        I4_q = _I(lambda x: (1.0 - x*x) / (1.0 + beta * x)**2)
        I7_q = _I(lambda x: (1.0 - x*x) * x / (1.0 + beta * x))
        I8_q = _I(lambda x: (1.0 - x*x) / ((1.0 + beta * x) * (1.0 + r * x)))
        L_b = math.log((1.0 + beta) / (1.0 - beta))
        L_r = math.log((1.0 + r) / (1.0 - r))
        I1_a = L_b / beta
        I2_a = (2.0 - I1_a) / beta
        I3_a = (2.0 / beta**2) * (1.0 - ((1.0 - beta**2) / (2.0 * beta)) * L_b)
        I4_a = (2.0 / beta**2) * (I1_a - 2.0)
        I7_a = (4.0 / 3.0 - I3_a) / beta
        I8_a = (beta * (2.0 / beta**2) * (1.0 - ((1.0 - beta**2) / (2.0 * beta)) * L_b)
                - r * (2.0 / r**2) * (1.0 - ((1.0 - r**2) / (2.0 * r)) * L_r)) / (beta - r)
        return max(
            abs(I1_a - I1_q), abs(I2_a - I2_q), abs(I3_a - I3_q),
            abs(I4_a - I4_q), abs(I7_a - I7_q), abs(I8_a - I8_q),
        )

    tbl1_max = max(_tbl1_check(0.37, 0.19), _tbl1_check(0.65, 0.25))

    # Compare I_prime_Q_analytic vs I_prime_Q_numerical across E = 3.12, 3.80, 5.00 (incl. subthreshold)
    P0 = np.zeros(3)
    Ip_errs = {}
    for E_val, km in [(3.12, 0.12), (3.12, 0.38), (3.80, 0.45), (5.00, 0.80)]:
        kv = np.array([0.0, 0.0, km])
        Ia = I_prime_Q_analytic(E_val, P0, kv, m_n=1.0)
        In = I_prime_Q_numerical(E_val, P0, kv, m_n=1.0)
        Ip_errs[f"E={E_val},k={km}"] = float(np.max(np.abs(Ia - In)) / max(np.max(np.abs(In)), 1e-30))

    # K_A vs 3 K_B in 1/2-, K_A = 0 in 3/2-, global rank-1 & positivity
    E = 3.10
    ps = [0.04, 0.12, 0.22, 0.35]
    ka_kb = {}
    for wig in [False, True]:
        md12 = 0.0
        ma32 = 0.0
        for p in ps:
            for k in ps:
                KA = project_K_Q_to_JP(E, p, k, 0.5, -1, kind="A", lmax=1, include_wigner=wig, n_x=16)
                KB = project_K_Q_to_JP(E, p, k, 0.5, -1, kind="B", lmax=1, include_wigner=wig, n_x=16)
                md12 = max(md12, float(np.max(np.abs(KA - 3.0 * KB)) / np.max(np.abs(KB))))
                KA32 = project_K_Q_to_JP(E, p, k, 1.5, -1, kind="A", lmax=1, include_wigner=wig, n_x=16)
                ma32 = max(ma32, float(np.max(np.abs(KA32))))
        ka_kb[f"wigner={wig}"] = {"max_KA_minus_3KB_rel_12m": md12, "max_KA_abs_32m": ma32}

    # Global (momentum x channel) rank-1 check & Hermiticity & positivity
    global_rank1 = {}
    for (J, P) in [(0.5, -1), (1.5, -1)]:
        lbl = f"{int(2*J)}/2-"
        nc = len(build_JP_channels(J, P, lmax=1))
        M_B = np.zeros((len(ps)*nc, len(ps)*nc), dtype=np.complex128)
        for i, pi in enumerate(ps):
            for j, kj in enumerate(ps):
                M_B[i*nc:(i+1)*nc, j*nc:(j+1)*nc] = project_K_Q_to_JP(E, pi, kj, J, P, kind="B", lmax=1, include_wigner=True, n_x=16)
        herm = float(np.max(np.abs(M_B - M_B.conj().T)) / np.max(np.abs(M_B)))
        ev = np.linalg.eigvalsh(0.5 * (M_B + M_B.conj().T))
        v_K, coeff = build_Kdf_rank1(E, ps, J, P, c_A=0.0, c_B=1.0, Lambda_EFT=0.15, m_n=1.0, lmax=1, include_wigner=True, n_x_K=16)
        M_r1 = (coeff * 0.15**2) * np.outer(v_K, v_K.conj())
        r1_err = float(np.max(np.abs(M_B - M_r1)) / np.max(np.abs(M_B)))
        global_rank1[lbl] = {"herm": herm, "ev_top": float(ev[-1]), "ev_2nd": float(ev[-2]), "ev_min": float(ev[0]), "r1_rel": r1_err}

    # Zero check in 1/2+, 3/2+, 5/2+
    other_JP_max = {}
    for (J, P) in [(0.5, +1), (1.5, +1), (2.5, +1), (2.5, -1)]:
        lbl = f"{int(2*J)}/2{'+' if P > 0 else '-'}"
        mA = float(np.max(np.abs(project_K_Q_to_JP(E, 0.14, 0.22, J, P, kind="A", lmax=1, include_wigner=True, n_x=16))))
        mB = float(np.max(np.abs(project_K_Q_to_JP(E, 0.14, 0.22, J, P, kind="B", lmax=1, include_wigner=True, n_x=16))))
        other_JP_max[lbl] = {"max_KA": mA, "max_KB": mB}

    # 6-triad 48x48 lab-frame ranks of K_A and K_B (matching 2512.24508 Table tab:Kdfirreps: 2 and 6)
    triads = [
        make_on_shell_triad(E, 0.10, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        make_on_shell_triad(E, 0.14, [0.4, -0.5, 0.7], [0.2, 0.9, -0.3]),
        make_on_shell_triad(E, 0.18, [-0.6, 0.2, 0.7], [-0.4, -0.5, 0.7]),
        make_on_shell_triad(E, 0.22, [0.8, 0.4, -0.3], [0.1, -0.6, 0.7]),
        make_on_shell_triad(E, 0.26, [-0.3, -0.7, -0.5], [0.6, 0.1, -0.7]),
        make_on_shell_triad(E, 0.30, [0.2, 0.9, 0.1], [-0.7, 0.3, 0.5]),
    ]
    lab_ranks = {}
    for kind in ["A", "B"]:
        M48 = np.zeros((48, 48), dtype=np.complex128)
        for i, ti in enumerate(triads):
            for j, tj in enumerate(triads):
                M48[8*i:8*i+8, 8*j:8*j+8] = K_lab_direct_eval(ti, tj, kind=kind)
        sv = np.linalg.svd(M48, compute_uv=False)
        rank = int(np.sum(sv > 1e-12 * sv[0]))
        lab_ranks[kind] = {"rank": rank, "sv_nonzero": [float(x) for x in sv[:rank]], "sv_next": float(sv[rank])}

    # l=2 Wigner truncation error on K_A, K_B round-trip at E*=3.10 and E*=3.12
    trunc = {}
    for E_t, pm, km in [(3.10, 0.14, 0.19), (3.12, 0.124, 0.124)]:
        pv = make_on_shell_triad(E_t, pm, [0.2, -0.5, 0.8], [0.7, 0.6, -0.1])
        kv = make_on_shell_triad(E_t, km, [-0.6, 0.3, 0.7], [-0.2, 0.9, 0.3])
        for kind in ["A", "B"]:
            for wig in [False, True]:
                cache = {}
                def uu(ps_, ap_, ks_, ak_):
                    key = (round(float(np.linalg.norm(ps_)), 12), round(float(np.linalg.norm(ks_)), 12))
                    if key not in cache:
                        cache[key] = {(J, -1): project_K_Q_to_JP(E_t, key[0], key[1], J, -1, kind=kind, lmax=1, include_wigner=wig, n_x=12)
                                      for J in (0.5, 1.5)}
                    return eval_Xuu_from_JP(E_t, cache[key], ps_, ap_, ks_, ak_, m_n=1.0, lmax=1, include_wigner=wig)
                rec = antisymmetrize_3n(uu, pv, kv)
                ref = 9.0 * K_lab_direct_eval(pv, kv, kind=kind)
                err = float(np.max(np.abs(rec - ref)) / np.max(np.abs(ref)))
                trunc[f"E={E_t},kind={kind},wig={wig}"] = err

    res = {
        "table1_2512_vs_quad_max_abs": tbl1_max,
        "I_prime_Q_analytic_vs_num": Ip_errs,
        "KA_vs_3KB": ka_kb,
        "global_rank1_KB": global_rank1,
        "other_JP_Kdf_leak": other_JP_max,
        "lab_6triad_ranks": lab_ranks,
        "roundtrip_l2_wigner_trunc": trunc,
    }
    print("  KA=3KB:", ka_kb, "ranks:", {k: v["rank"] for k, v in lab_ranks.items()}, "trunc:", trunc, flush=True)
    return res


def section_4_limiting_cases():
    print("[4/7] Limiting cases: Born series, bound-state unitarity, NR STM quartet ...", flush=True)
    # 4a. Weak-coupling Born/Neumann series check (a = -0.05, E* = 3.10, eps = 2e-3)
    E_star, eps = 3.10, 2e-3
    E_c = E_star + 1.0j * eps
    qcot_weak = make_ere_model({(0, 0, 0): -0.05, (0, 1, 1): -1e-12, (1, 1, 1): -1e-12, (2, 1, 1): -1e-12})
    k_pts, w_pts = make_cusp_real_mesh(E_star, n_phys=80, n_sub=20, include_cutoff=True)
    mu_k = measure_weights(k_pts, w_pts, m_n=1.0).real
    born = {}
    for label, lmax, wig, J, P in [("s_wave_no_wig", 0, False, 0.5, +1), ("lmax1_wig_12p", 1, True, 0.5, +1)]:
        chans = build_JP_channels(J, P, lmax=lmax)
        nc = len(chans)
        mu = np.repeat(mu_k, nc)
        if lmax == 0 and not wig:
            G = build_G_S_real_vec(E_c, k_pts, k_pts, -1.0, 1.0, 0.15, 0.0, True)
        else:
            G = FastGProjector(J, P, lmax=lmax, n_x=20, include_wigner=wig).build_grid(E_c, k_pts, k_pts, real_E_wigner=True)
        M2 = eval_M2Q_diag(chans, E_c, k_pts, qcot_weak, 1.0).reshape(-1)
        A = np.eye(len(mu), dtype=np.complex128) + G * (M2 * mu)[None, :]
        d_full = np.linalg.solve(A, -G)
        # Neumann series: d = -G + G M2 G - G M2 G M2 G + ...
        K_op = -G * (M2 * mu)[None, :]
        term = -G.copy()
        s = term.copy()
        errs = {}
        norm = float(np.max(np.abs(d_full)))
        for order in range(1, 5):
            if order > 1:
                term = K_op @ term
                s = s + term
            errs[f"order_{order}"] = float(np.max(np.abs(d_full - s)) / norm)
        born[label] = errs

    # 4b. Elastic bound-state-spectator unitarity (E = 2.90, k_max = 1.20, H=1)
    def _solve_elastic(fermi_sign, a_len, n_gl, include_wigner=False, E_b=2.90):
        # make_ere_model uses q cot d = -1/a + 0.5 r q^2; for a_len > 0, pole is at q = +i/a_len (bound state)!
        q_b = 1.0 / a_len
        qcot_b = make_ere_model({(0, 0, 0): a_len})
        # Bound state at q*^2 = -q_b^2 -> M_d = 2 sqrt(M_N^2 - q_b^2) < 2 M_N!
        M_d = 2.0 * math.sqrt(1.0 - q_b * q_b)
        q0 = math.sqrt((E_b * E_b - (M_d + 1.0)**2) * (E_b * E_b - (M_d - 1.0)**2)) / (2.0 * E_b)
        k_pts_c, w_pts_c = make_bound_state_contour(E_b, 1.20, k_b=q0, n_k=n_gl, gamma=min(0.05, 0.5 * q0), m_n=1.0)
        mu = measure_weights(k_pts_c, w_pts_c, m_n=1.0)
        chans = build_JP_channels(0.5, +1, lmax=0)
        if include_wigner:
            fp = FastGProjector(0.5, +1, lmax=0, n_x=20, m_n=1.0, include_wigner=True,
                                fermi_sign=fermi_sign, include_cutoff=False)
            G = fp.build_grid(E_b + 0j, k_pts_c, k_pts_c)
            G_pg = fp.build_grid(E_b + 0j, [q0], k_pts_c)
            G_gp = fp.build_grid(E_b + 0j, k_pts_c, [q0])
            G_pp = fp.build_grid(E_b + 0j, [q0], [q0])
        else:
            G = build_G_S_real_vec(E_b + 0j, k_pts_c, k_pts_c, fermi_sign, 1.0, 0.15, 0.0, False)
            G_pg = build_G_S_real_vec(E_b + 0j, [q0], k_pts_c, fermi_sign, 1.0, 0.15, 0.0, False)
            G_gp = build_G_S_real_vec(E_b + 0j, k_pts_c, [q0], fermi_sign, 1.0, 0.15, 0.0, False)
            G_pp = build_G_S_real_vec(E_b + 0j, [q0], [q0], fermi_sign, 1.0, 0.15, 0.0, False)
        M2 = eval_M2Q_diag(chans, E_b + 0j, k_pts_c, qcot_b, 1.0).reshape(-1)
        A = np.eye(len(k_pts_c), dtype=np.complex128) + G * (M2 * mu)[None, :]
        d_gp = np.linalg.solve(A, -G_gp)
        d_ext = -G_pp[0, 0] - (G_pg[0] * (M2 * mu)) @ d_gp[:, 0]
        # Wait: exact relativistic residue at sigma = M_d^2: d(sqrt(-q^2))/dsigma = -1/(8 q_b)
        g_d2 = 128.0 * math.pi * M_d * q_b
        M_ad = g_d2 * d_ext
        rho_ad = q0 / (8.0 * math.pi * E_b)
        S_ad = 1.0 + 2.0j * rho_ad * M_ad
        qcot_ad = (1.0 / M_ad + 1.0j * rho_ad) / (rho_ad / q0)
        return {"n": n_gl, "abs_S_minus_1": float(abs(S_ad) - 1.0), "qcotd_re": float(qcot_ad.real), "qcotd_im": float(qcot_ad.imag)}

    elastic_boson = [_solve_elastic(+2.0, 2.0, n, False, 2.90) for n in [60, 100, 160]]
    elastic_3n_off = _solve_elastic(-1.0, 2.0, 100, False, 2.90)
    elastic_3n_on = _solve_elastic(-1.0, 2.0, 100, True, 2.90)

    # 4c. NR STM quartet scattering length a_3 / a (exact STM benchmark: 1.17906621)
    def _nr_stm_a3_over_a(n_pts=160, k_max=100.0):
        # Quartet STM equation (units kappa=1/a=1):
        #   a(p) = (8/3) L(p,0) - (8/(3 pi)) int_0^inf dq (sqrt(1 + 3 q^2/4) + 1) L(p,q) a(q),  a_3/a = a(0).
        t_x, t_w = _gl_panel(0.0, math.atan(k_max), n_pts)
        q = np.tan(t_x)
        wq = t_w / (np.cos(t_x) ** 2)
        p = q[:, None]; k = q[None, :]
        z = (p * k) / (p * p + k * k + 1.0)
        L = np.where(z > 1e-6, np.arctanh(z) / (p * k), (1.0 + z*z/3.0 + z**4/5.0) / (p*p + k*k + 1.0))
        L0 = 1.0 / (q * q + 1.0)
        fac = (8.0 / (3.0 * math.pi)) * (np.sqrt(1.0 + 0.75 * q * q) + 1.0) * wq
        A = np.eye(n_pts) + L * fac[None, :]
        H = np.linalg.solve(A, (8.0 / 3.0) * L0)
        return float(H[0])

    stm_val = _nr_stm_a3_over_a(160, 100.0)

    def _make_bs_split(q0, q_b, k_max=1.20, n1=60, n2=60, n3=40):
        k1 = max(3.0 * q0, 0.5 * q_b)
        k2 = min(k_max, max(8.0 * q_b, 4.0 * k1))
        gam = min(0.5 * k1, 0.3 * q_b)
        t1, w1 = _gl_panel(0.0, k1, n1)
        kp1 = t1 - 1.0j * gam * np.sin(math.pi * t1 / k1)
        wp1 = w1 * (1.0 - 1.0j * gam * (math.pi / k1) * np.cos(math.pi * t1 / k1))
        t2, w2 = _gl_panel(k1, k2, n2)
        t3, w3 = _gl_panel(k2, k_max, n3)
        return np.concatenate([kp1, t2, t3]), np.concatenate([wp1, w2, w3])

    # Relativistic 3n quartet limit (fermi_sign=-1, no Wigner, H=1, k_max=1.20)
    rel_stm = []
    for a_len, q0 in [(10.0, 0.005), (20.0, 0.002), (40.0, 0.001)]:
        q_b = 1.0 / a_len
        M_d = 2.0 * math.sqrt(1.0 - q_b * q_b)
        E_b = math.sqrt(M_d * M_d + q0 * q0) + math.sqrt(1.0 + q0 * q0)
        kp, wp = _make_bs_split(q0, q_b)
        mu = measure_weights(kp, wp, 1.0)
        ch = build_JP_channels(0.5, +1, lmax=0)
        qc = make_ere_model({(0, 0, 0): a_len})
        G = build_G_S_real_vec(E_b + 0j, kp, kp, -1.0, 1.0, 0.15, 0.0, False)
        Gp = build_G_S_real_vec(E_b + 0j, [q0], kp, -1.0, 1.0, 0.15, 0.0, False)
        Gk = build_G_S_real_vec(E_b + 0j, kp, [q0], -1.0, 1.0, 0.15, 0.0, False)
        Gpp = build_G_S_real_vec(E_b + 0j, [q0], [q0], -1.0, 1.0, 0.15, 0.0, False)
        M2 = eval_M2Q_diag(ch, E_b + 0j, kp, qc, 1.0).reshape(-1)
        A = np.eye(len(kp), dtype=np.complex128) + G * (M2 * mu)[None, :]
        dg = np.linalg.solve(A, -Gk)
        de = -Gpp[0, 0] - (Gp[0] * (M2 * mu)) @ dg[:, 0]
        Mad = (128.0 * math.pi * M_d * q_b) * de
        rh = q0 / (8.0 * math.pi * E_b)
        S = 1.0 + 2.0j * rh * Mad
        qcd = (1.0 / Mad + 1.0j * rh) / (rh / q0)
        rel_stm.append({"a": a_len, "q0": q0, "a3_over_a": float(-1.0 / (qcd.real * a_len)), "abs_S_minus_1": float(abs(S) - 1.0)})

    res = {
        "born_series_rel_err": born,
        "elastic_boson_E290": elastic_boson,
        "elastic_3n_E290_wigner_off": elastic_3n_off,
        "elastic_3n_E290_wigner_on": elastic_3n_on,
        "nr_stm_quartet_a3_over_a": stm_val,
        "rel_3n_quartet_to_stm": rel_stm,
    }
    print("  born:", born, "\n  boson:", elastic_boson, "\n  nr_stm:", stm_val, "rel_stm:", rel_stm, flush=True)
    return res


def section_5_moving_cuts_and_contour_audit():
    print("[5/7] Moving-cut topology at E*=3.10 and contour-deformation failure audit (Method B) ...", flush=True)
    E = 3.10
    eps = 1e-3
    E_c = E + 1.0j * eps
    # Exact moving branch points k_lo(p), k_hi(p) satisfying (E_c - w_p - w_k)^2 - (p +- k)^2 = 1
    def _branch_pts(p_val, Ec):
        wp = np.sqrt(p_val * p_val + 1.0)
        A = Ec - wp
        out = []
        for sgn in (+1.0, -1.0):
            c0 = (A * A - p_val * p_val) ** 2 - 4.0 * A * A
            c1 = 4.0 * sgn * p_val * (A * A - p_val * p_val)
            c2 = 4.0 * p_val * p_val - 4.0 * A * A
            roots = np.roots([c2, c1, c0])
            for r in roots:
                if r.real > -0.05 and abs(r.imag) < 0.2:
                    wk = np.sqrt(r * r + 1.0)
                    if abs((A - wk) ** 2 - (p_val - sgn * r) ** 2 - 1.0) < 1e-8:
                        out.append(r)
        return sorted(out, key=lambda z: z.real)

    bp_info = {}
    for pv in [0.10, 0.25, 0.3193, 0.35]:
        bps = _branch_pts(pv, E_c)
        bp_info[f"p={pv}"] = [{"re": float(z.real), "im": float(z.imag)} for z in bps]

    # Measure log vs Gauss-Legendre discrepancy for Method A (real axis) vs sine vs ray+vert
    def _check_log_gl(k_pts, w_pts, Ec):
        n_ang = 256
        xs, ws = leggauss(n_ang)
        G_log = build_G_S_real_vec(Ec, k_pts, k_pts, -1.0, 1.0, 0.15, 0.0, False)
        p = k_pts[:, None, None]; k = k_pts[None, :, None]; x = xs[None, None, :]
        wp = np.sqrt(p*p + 1.0); wk = np.sqrt(k*k + 1.0)
        al = (Ec - wp - wk)**2 - p*p - k*k - 1.0
        pk2 = 2.0 * p * k
        G_gl = -0.25 * np.sum(ws[None, None, :] / (al - pk2 * x), axis=-1)
        return float(np.max(np.abs(G_log - G_gl)))

    k_thr = k_thr_from_E(E)
    k_max = k_max_from_cutoff(E)
    ka, wa = make_cusp_real_mesh(E, n_phys=80, n_sub=0, include_cutoff=False)
    err_A = _check_log_gl(ka, wa, E + 4e-3j)

    def _make_ray_vert(k_thr_val, k_max_val, n_ray=140, n_vert=32, n_sub=28, phi=0.04, incl_cut=True):
        s_r, ws_r = _gl_panel(0.0, k_thr_val, n_ray)
        c_ph = complex(math.cos(phi), -math.sin(phi))
        k_ray = (s_r / math.cos(phi)) * c_ph
        w_ray = (ws_r / math.cos(phi)) * c_ph
        y_max = k_thr_val * math.tan(phi)
        uy, wuy = _gl_panel(0.0, math.sqrt(y_max), n_vert)
        k_v = k_thr_val - 1.0j * (uy * uy)
        w_v = 1.0j * 2.0 * uy * wuy
        order = np.argsort(k_v.imag)
        k_v, w_v = k_v[order], w_v[order]
        if incl_cut and k_max_val > k_thr_val and n_sub > 0:
            us, wus = _gl_panel(0.0, math.sqrt(k_max_val - k_thr_val), n_sub)
            k_s = (k_thr_val + us * us).astype(np.complex128)
            w_s = (2.0 * us * wus).astype(np.complex128)
            return np.concatenate([k_ray, k_v, k_s]), np.concatenate([w_ray, w_v, w_s])
        return np.concatenate([k_ray, k_v]), np.concatenate([w_ray, w_v])

    u, wu = _gl_panel(0.0, k_thr, 80)
    k_sin = u - 1.0j * 0.04 * np.sin(math.pi * u / k_thr)
    err_sin = _check_log_gl(k_sin, wu, E + 0j)
    k_rv, w_rv = _make_ray_vert(k_thr, k_thr, n_ray=60, n_vert=20, n_sub=0, phi=0.04, incl_cut=False)
    err_rv = _check_log_gl(k_rv, w_rv, E + 0j)

    # Audit cut crossings by contour segment for ray+vert+sub (phi=0.04)
    phi_aud = 0.04
    s1 = np.linspace(0.01, k_thr, 120)
    k1 = (s1 / math.cos(phi_aud)) * complex(math.cos(phi_aud), -math.sin(phi_aud))
    y_max_aud = k_thr * math.tan(phi_aud)
    k2 = k_thr - 1.0j * np.linspace(y_max_aud, 0.0, 60)[1:]
    k3 = np.linspace(k_thr, k_max, 30)[1:].astype(np.complex128)
    k_all = np.concatenate([k1, k2, k3])
    seg = np.array(["ray"] * len(k1) + ["vert"] * len(k2) + ["sub"] * len(k3))
    seg_crossings = {"ray-ray": 0, "ray-vert": 0, "vert-ray": 0, "vert-vert": 0, "sub-ray": 0, "ray-sub": 0}
    for i, pv in enumerate(k_all):
        wp = np.sqrt(pv * pv + 1.0)
        wk = np.sqrt(k_all * k_all + 1.0)
        x0 = ((E - wp - wk) ** 2 - pv * pv - k_all * k_all - 1.0) / (2.0 * pv * k_all)
        cs = np.where((x0[:-1].imag * x0[1:].imag <= 0) & (x0[:-1].real >= -1.0) & (x0[:-1].real <= 1.0))[0]
        for j in cs:
            key = f"{seg[i]}-{seg[j]}"
            seg_crossings[key] = seg_crossings.get(key, 0) + 1

    # Audit external real p crossing on the ray
    ext_ray_crossings = {}
    wk1 = np.sqrt(k1 * k1 + 1.0)
    for pr in [0.10, 0.25, 0.3193, 0.35]:
        wp = math.sqrt(pr * pr + 1.0)
        x0 = ((E - wp - wk1) ** 2 - pr * pr - k1 * k1 - 1.0) / (2.0 * pr * k1)
        cs = np.where((x0[:-1].imag * x0[1:].imag <= 0) & (x0[:-1].real >= -1.0) & (x0[:-1].real <= 1.0))[0]
        ext_ray_crossings[f"p={pr}"] = int(len(cs))

    # Method A (eps->0) for 2512.24508 1S0 (lmax=0, smooth H(k)) at p=k=0.10 and p=k=0.35
    eps_list = [4e-3, 2e-3, 1e-3, 5e-4]
    D_A_1S0 = []
    for ep in eps_list:
        n_p = max(160, int(round(0.24 / ep)))
        n_p += n_p % 2
        o = solve_JP_point(E, ep, 0.5, +1, lmax=0, n_phys=n_p, n_sub=28, include_wigner=False,
                           ext_p=[0.10], ext_k=[0.10], check_unitarity=False)
        D_A_1S0.append(complex(o["D_ext"][0, 0]))
    es = np.array(eps_list)
    ys = np.array(D_A_1S0)
    deg_1S0 = {f"deg{d}": complex(np.polyfit(es, ys.real, d)[-1] + 1j * np.polyfit(es, ys.imag, d)[-1])
               for d in [1, 2, 3]}

    def _solve_method_B(qcot_fn, incl_cut, phi=0.04, n_p=240, n_v=64, n_s=28, p_ext=0.10):
        km_val = k_max if incl_cut else k_thr
        k_m, w_m = _make_ray_vert(k_thr, km_val, n_ray=n_p, n_vert=n_v, n_sub=n_s, phi=phi, incl_cut=incl_cut)
        mu = measure_weights(k_m, w_m, m_n=1.0)
        G = build_G_S_real_vec(E + 0j, k_m, k_m, -1.0, 1.0, 0.15, 0.0, incl_cut)
        chans = build_JP_channels(0.5, +1, lmax=0)
        M2 = eval_M2Q_diag(chans, E + 0j, k_m, qcot_fn, 1.0).reshape(-1)
        A = np.eye(len(k_m), dtype=np.complex128) + G * (M2 * mu)[None, :]
        G_pg = build_G_S_real_vec(E + 0j, [p_ext], k_m, -1.0, 1.0, 0.15, 0.0, incl_cut)
        G_gp = build_G_S_real_vec(E + 0j, k_m, [p_ext], -1.0, 1.0, 0.15, 0.0, incl_cut)
        G_pp = build_G_S_real_vec(E + 0j, [p_ext], [p_ext], -1.0, 1.0, 0.15, 0.0, incl_cut)
        d_gp = np.linalg.solve(A, -G_gp)
        d_pp = -G_pp[0, 0] - (G_pg[0] * (M2 * mu)) @ d_gp[:, 0]
        M2_0 = M2Q_channel(0, 0, 0, sigma_of_kmag(E, p_ext), qcot_fn)
        return complex(M2_0 * d_pp * M2_0)

    # Demonstrate Method B fails Cauchy phi-invariance even at p=k=0.10 (< k_0)
    B_phi_scan_010 = {f"phi={ph:.2f}": _solve_method_B(qcotd_schaaf_sharpe, True, phi=ph, n_p=240, n_v=64, p_ext=0.10)
                      for ph in [0.01, 0.02, 0.04, 0.08, 0.15]}

    # Demonstrate catastrophic Method B failure at p=k=0.35 (> k_0)
    D_A_035 = [complex(solve_JP_point(E, ep, 0.5, +1, lmax=0, n_phys=max(200, int(round(0.24 / ep))), n_sub=28,
                                      include_wigner=False, ext_p=[0.35], ext_k=[0.35], check_unitarity=False)["D_ext"][0, 0])
               for ep in [2e-3, 1e-3, 5e-4]]
    es35 = np.array([2e-3, 1e-3, 5e-4])
    ys35 = np.array(D_A_035)
    D_A_035_ex = complex(np.polyfit(es35, ys35.real, 2)[-1] + 1j * np.polyfit(es35, ys35.imag, 2)[-1])
    D_B_035_phi04 = _solve_method_B(qcotd_schaaf_sharpe, True, phi=0.04, n_p=240, n_v=64, p_ext=0.35)
    rel_B_fail_035 = float(abs(D_B_035_phi04 - D_A_035_ex) / abs(D_A_035_ex))

    # Compare H=1 hard cutoff vs smooth H(k) for 1S0
    D_A_1S0_hard = solve_JP_point(E, 1e-3, 0.5, +1, lmax=0, n_phys=200, n_sub=0, include_wigner=False,
                                  include_cutoff=False, ext_p=[0.10], ext_k=[0.10], check_unitarity=False)["D_ext"][0, 0]

    res = {
        "moving_branch_points_E310_eps1e3": bp_info,
        "max_abs_Glog_minus_Ggl": {"method_A_real": err_A, "sine_contour": err_sin, "ray_vert": err_rv},
        "ray_vert_segment_cut_crossings": seg_crossings,
        "external_real_p_ray_crossings": ext_ray_crossings,
        "1S0_method_A_eps_list": eps_list,
        "1S0_method_A_D_list": D_A_1S0,
        "1S0_method_A_extrap": deg_1S0,
        "1S0_method_B_phi_drift_p010": B_phi_scan_010,
        "1S0_p035_method_A_eps_list": [2e-3, 1e-3, 5e-4],
        "1S0_p035_method_A_D_list": D_A_035,
        "1S0_p035_method_A_extrap_deg2": D_A_035_ex,
        "1S0_p035_method_B_phi04": D_B_035_phi04,
        "1S0_p035_method_B_failure_rel": rel_B_fail_035,
        "1S0_hard_cutoff_eps1e3": complex(D_A_1S0_hard),
    }
    print(f"  seg_crossings={seg_crossings}; ext_crossings={ext_ray_crossings}; p=0.35 Method B rel err={rel_B_fail_035:.3e}", flush=True)
    return res


def section_6_algebraic_consistency():
    print("[6/7] Algebraic consistency (Sherman-Morrison vs dense T, reciprocity D(p,k)=D(k,p)^T, 3c_A+c_B) ...", flush=True)
    cases = [
        (0.5, +1, 5.0, 5.0),
        (0.5, -1, 5.0, 0.0),
        (0.5, -1, 0.0, 15.0),
        (0.5, -1, 2.0, -3.0),
        (1.5, +1, 5.0, 5.0),
        (1.5, -1, 0.0, 5.0),
        (1.5, -1, 2.0, -3.0),
        (2.5, +1, 5.0, 5.0),
    ]
    rows = []
    m3df_50 = None
    m3df_015 = None
    for (J, P, cA, cB) in cases:
        o = solve_JP_point(
            3.10, 4e-3, J, P, lmax=1, n_phys=60, n_sub=16, n_x=16,
            c_A=cA, c_B=cB, ext_p=[0.10], ext_k=[0.14],
            check_unitarity=False, verify_dense_T=True, use_real_E_wigner=True,
        )
        Dp = o["D_ext"]
        Dpk_sw = solve_JP_point(
            3.10, 4e-3, J, P, lmax=1, n_phys=60, n_sub=16, n_x=16,
            c_A=0.0, c_B=0.0, ext_p=[0.14], ext_k=[0.10],
            check_unitarity=False, use_real_E_wigner=True,
        )["D_ext"]
        recip = float(np.max(np.abs(Dp - Dpk_sw.T)) / np.max(np.abs(Dp)))
        if (J, P, cA, cB) == (0.5, -1, 5.0, 0.0):
            m3df_50 = o["M3df_ext"]
        if (J, P, cA, cB) == (0.5, -1, 0.0, 15.0):
            m3df_015 = o["M3df_ext"]
        rows.append({
            "JP": f"{int(2*J)}/2{'+' if P > 0 else '-'}",
            "c_A": cA, "c_B": cB, "n_chan": o["n_chan"],
            "dense_vs_sm_T_rel": o["dense_vs_sm_T_rel"],
            "reciprocity_D_pk_vs_kpT": recip,
            "max_abs_D_ext": float(np.max(np.abs(Dp))),
            "max_abs_M3df_ext": float(np.max(np.abs(o["M3df_ext"]))),
        })
    degen_12m = float(np.max(np.abs(m3df_50 - m3df_015)) / np.max(np.abs(m3df_50)))
    res = {"cases": rows, "degeneracy_3cA_plus_cB_12m": degen_12m}
    max_sm = max(r["dense_vs_sm_T_rel"] for r in rows if r["dense_vs_sm_T_rel"] is not None)
    max_rec = max(r["reciprocity_D_pk_vs_kpT"] for r in rows)
    print(f"  max dense_vs_sm_T={max_sm:.2e}, max reciprocity={max_rec:.2e}, degen={degen_12m:.2e}", flush=True)
    return res


def section_7_antisymmetry_and_optical():
    print("[7/7] 36-perm antisymmetry, SO(3)/parity of full M_3, pure-K_B 3-body optical theorem, weak-coupling dG ...", flush=True)
    E = 3.10
    # 7a. Full M_3 = A[D + L T R] 36-perm antisymmetry, SO(3) rotation, and parity invariance!
    pv = make_on_shell_triad(E, 0.10, [0.2, -0.5, 0.8], [0.7, 0.6, -0.1])
    kv = make_on_shell_triad(E, 0.14, [-0.6, 0.3, 0.7], [-0.2, 0.9, 0.3])
    # Collect unique spectator magnitudes across all 3x3 pairs of triads!
    pm_all = sorted({round(float(np.linalg.norm(v)), 12) for v in pv})
    km_all = sorted({round(float(np.linalg.norm(v)), 12) for v in kv})
    u_mags = sorted(set(pm_all) | set(km_all))
    JPs = [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1), (2.5, +1), (2.5, -1)]
    pw_D = {}
    pw_M3 = {}
    for (J, P) in JPs:
        o = solve_JP_point(E, 4e-3, J, P, lmax=1, n_phys=60, n_sub=16, n_x=16,
                           c_A=5.0, c_B=3.0, ext_p=u_mags, ext_k=u_mags,
                           check_unitarity=False, use_real_E_wigner=True)
        pw_D[(J, P)] = (o["D_ext"], o["n_chan"])
        pw_M3[(J, P)] = (o["M3_ext"], o["n_chan"])

    idx_map = {m: i for i, m in enumerate(u_mags)}
    def _make_M3(pw_src):
        def fn(pt, kt):
            def uu(ps_, ap_, ks_, ak_):
                ip = idx_map[round(float(np.linalg.norm(ps_)), 12)]
                ik = idx_map[round(float(np.linalg.norm(ks_)), 12)]
                d = {jp: mat[ip*nc:(ip+1)*nc, ik*nc:(ik+1)*nc] for jp, (mat, nc) in pw_src.items()}
                return eval_Xuu_from_JP(E, d, ps_, ap_, ks_, ak_, m_n=1.0, lmax=1, include_wigner=True)
            return antisymmetrize_3n(uu, pt, kt)
        return fn

    fn_D = _make_M3(pw_D)
    fn_M3 = _make_M3(pw_M3)
    anti_D_abs, anti_D_rel = check_antisymmetry_36(fn_D, pv, kv)
    anti_M3_abs, anti_M3_rel = check_antisymmetry_36(fn_M3, pv, kv)

    # Parity invariance: M_3(-p, -k) == M_3(p, k)
    M3_ref = fn_M3(pv, kv)
    M3_par = fn_M3(tuple(-v for v in pv), tuple(-v for v in kv))
    parity_rel = float(np.max(np.abs(M3_par - M3_ref)) / np.max(np.abs(M3_ref)))

    # SO(3) invariance: M_3(R p, R k) == (Dh x Dh x Dh) M_3(p, k) (Dh x Dh x Dh)^dag
    al, be, ga = 0.61, 0.94, -0.37
    R = euler_to_SO3(al, be, ga)
    Dh = rotation_D_j_euler(0.5, al, be, ga)
    D8 = np.kron(Dh, np.kron(Dh, Dh))
    M3_rot = fn_M3(tuple(R @ v for v in pv), tuple(R @ v for v in kv))
    so3_M3_rel = float(np.max(np.abs(M3_rot - D8 @ M3_ref @ D8.conj().T)) / np.max(np.abs(M3_ref)))

    # Note: because rotations change magnitudes? No, |Rv|=|v|! So idx_map works identically!

    # 7b. Exact 3-body phase-space optical theorem for pure K_B (M_2=0, H=1)
    k_thr = k_thr_from_E(E)
    uk, wuk = leggauss(48)
    ks_g = 0.5 * k_thr * (uk + 1.0); ws_g = 0.5 * k_thr * wuk
    xa_g, wxa_g = leggauss(16)
    I_dot = np.zeros((3, 3), dtype=np.float64)
    for km, wkm in zip(ks_g, ws_g):
        wk = math.sqrt(km * km + 1.0)
        sig = sigma_of_kmag(E, km)
        qs = math.sqrt(0.25 * sig - 1.0)
        w_k = (1.0 / 12.0) * (km * km * wkm / (2 * math.pi**2 * 2 * wk)) * (qs / (4 * math.pi * math.sqrt(sig)))
        q0 = np.array([0.0, 0.0, km])
        beta = -q0 / (E - wk)
        wa_s = 0.5 * math.sqrt(sig)
        acc = np.zeros((3, 3), dtype=np.float64)
        for xa, wxa in zip(xa_g, wxa_g):
            sa = math.sqrt(max(0.0, 1.0 - xa * xa))
            q1 = boost_from_cmf(np.array([wa_s, qs * sa, 0.0, qs * xa]), beta).real[1:]
            q2 = -(q0 + q1)
            qs_arr = np.stack([q0, q1, q2], axis=0)
            acc += (0.5 * wxa) * (qs_arr @ qs_arr.T)
        I_dot += w_k * acc
    from kernels import _KDF_SB
    p_arr = np.stack(pv, 0); k_arr = np.stack(kv, 0)
    M_opt = np.zeros((8, 8), dtype=np.complex128)
    for r in range(3):
        for c1 in range(3):
            for r2 in range(3):
                for c2 in range(3):
                    M_opt += (I_dot[c1, r2] / 3.0) * float(np.dot(p_arr[r], k_arr[c2])) * (_KDF_SB[r, c1] @ _KDF_SB[r2, c2])

    opt_res = {}
    for wig in [False, True]:
        alphas = {}
        for (J, P) in [(0.5, -1), (1.5, -1)]:
            o = solve_JP_point(E, 1e-8, J, P, lmax=1, n_phys=48, n_sub=0, n_x=12,
                               qcotd_fn=lambda j, l, s, q2, m_n=1.0: 1e30, include_cutoff=False,
                               k_max_override=k_thr, c_A=0.0, c_B=1.0, Lambda_EFT=1.0,
                               include_wigner=wig, n_x_K=12, check_unitarity=False)
            alphas[(J, P)] = o["alpha_K"]
        def eval_im(pt, kt):
            cache = {}
            def uu(ps_, ap_, ks_, ak_):
                key = (round(float(np.linalg.norm(ps_)), 12), round(float(np.linalg.norm(ks_)), 12))
                if key not in cache:
                    cache[key] = {(J, P): project_K_Q_to_JP(E, key[0], key[1], J, P, kind="B", lmax=1, include_wigner=wig, n_x=12)
                                  for (J, P) in [(0.5, -1), (1.5, -1)]}
                pw_s = {jp: (-alphas[jp].imag) * mat for jp, mat in cache[key].items()}
                return eval_Xuu_from_JP(E, pw_s, ps_, ap_, ks_, ak_, m_n=1.0, lmax=1, include_wigner=wig)
            return antisymmetrize_3n(uu, pt, kt)
        M_jp = eval_im(pv, kv) / 9.0
        opt_res[f"wigner={wig}"] = float(np.max(np.abs(M_jp - M_opt)) / np.max(np.abs(M_opt)))

    # 7c. Weak-coupling M_2 != 0 exact on-shell discontinuity check (Im D_born = M_2 dG_exact M_2)
    qcot_w = make_ere_model({(0, 0, 0): -0.05})
    fp_s = FastGProjector(0.5, +1, lmax=0, n_x=20, include_wigner=False)
    pe_w = np.array([0.10, 0.14])
    ke_w = np.array([0.30, 0.34])  # inside exchange cut for p=0.10, 0.14!
    # Check using D^{(1)} = -M2 G M2 at eps -> 0 vs exact build_delta_G_grid
    dG_ex = fp_s.build_delta_G_grid(E, np.concatenate([pe_w, ke_w]))[:2, 2:]
    M2_p = np.array([M2Q_channel(0, 0, 0, sigma_of_kmag(E, p), qcot_w) for p in pe_w])
    M2_k = np.array([M2Q_channel(0, 0, 0, sigma_of_kmag(E, k), qcot_w) for k in ke_w])
    G_w = fp_s.build_grid(E + 1e-7j, pe_w, ke_w)
    dG_num = -(G_w - G_w.conj()) / 2.0j
    dG_exact_rel = float(np.max(np.abs(dG_num - dG_ex)) / np.max(np.abs(dG_ex)))

    res = {
        "antisym36_D_abs": anti_D_abs,
        "antisym36_D_rel": anti_D_rel,
        "antisym36_M3_abs": anti_M3_abs,
        "antisym36_M3_rel": anti_M3_rel,
        "parity_M3_rel": parity_rel,
        "SO3_M3_rel": so3_M3_rel,
        "optical_theorem_pure_KB": opt_res,
        "delta_G_exact_vs_eps1e7_rel": dG_exact_rel,
    }
    print("  anti36_D:", anti_D_rel, "anti36_M3:", anti_M3_rel, "parity:", parity_rel, "SO3:", so3_M3_rel, "opt:", opt_res, flush=True)
    return res


def main():
    t_start = time.time()
    results = {}
    for name, fn in [
        ("kinematics_wigner_Gspin", section_1_kinematics),
        ("partial_wave_G_and_3D", section_2_partial_wave_G),
        ("I_integrals_and_Kdf", section_3_I_and_Kdf),
        ("limiting_cases", section_4_limiting_cases),
        ("moving_cuts_and_contour_audit", section_5_moving_cuts_and_contour_audit),
        ("algebraic_consistency_and_SM", section_6_algebraic_consistency),
        ("antisymmetry_SO3_and_optical", section_7_antisymmetry_and_optical),
    ]:
        t0 = time.time()
        results[name] = fn()
        results[name]["_elapsed_s"] = round(time.time() - t0, 2)
        _save(results)
    results["_total_elapsed_s"] = round(time.time() - t_start, 2)
    _save(results)
    print(f"\nALL VERIFICATION CHECKS COMPLETE in {results['_total_elapsed_s']:.1f} s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
