"""Upgraded pole-free linear-Thouless homotopy kernel engine and fast single-pass
multi-operator projection for P^{NJpi}-BCCSD / BCCD (both Model 1 3D spherical and
Model 2 schematic pairing-plus-octupole), plus exact-W Fock-space benchmark helpers
for cleanly separating disentanglement error (W_{>k}) from cluster error (T_{>2}).
"""
from __future__ import annotations

from typing import Dict, List, Tuple
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import expm_multiply
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan

from qpalg import (
    QPOperator, normal_order_1b, normal_order_2b, bccsd_residuals,
    bivariational_expectation, bogoliubov_rotation_disentangle,
    apply_D_to_T, disentangled_ode_rhs,
)
from pbcc import BCCResult, small_wigner_d
from fock_exact import FockBasis, fock_bogoliubov_vacuum, fock_build_qp_ops


def integrate_linear_Z(
    Z_end: np.ndarray, t1: np.ndarray, t2: np.ndarray,
    n_steps: int | None = None, use_w3: bool = False,
) -> Tuple[complex, np.ndarray, np.ndarray, np.ndarray | None]:
    """Integrate the linear-Thouless homotopy Z~(s) = s * Z_end, s in [0, 1]:
        dW/ds |Phi> = e^{-W(s)} Z_end e^{W(s)} |Phi>,   W(0) = T1 + T2.
    Because Z_end is constant and finite, this completely bypasses all intermediate
    gauge-angle (phi=pi/2), parity-angle (Theta=pi/2), and Euler-angle poles,
    has identically zero monodromy (Z(pi)=0 => W(pi)=W(0)), and preserves exact
    realness for real (U, V, T, Z_end).
    """
    M = Z_end.shape[0]
    z_norm = float(np.linalg.norm(Z_end))
    if z_norm < 1e-14:
        w3z = np.zeros((M,) * 6, dtype=np.complex128) if use_w3 else None
        return 0.0j, t1.copy(), t2.copy(), w3z
    if n_steps is None:
        n_steps = max(12, min(80, int(6.0 * z_norm))) if not use_w3 else max(8, min(20, int(4.0 * z_norm)))
    dt = 1.0 / n_steps
    W0 = 0.0j
    W1 = t1.astype(np.complex128).copy()
    W2 = t2.astype(np.complex128).copy()
    W3 = np.zeros((M,) * 6, dtype=np.complex128) if use_w3 else None
    for _ in range(n_steps):
        k1 = disentangled_ode_rhs(Z_end, W1, W2, W3)
        k2 = disentangled_ode_rhs(Z_end, W1 + 0.5 * dt * k1[1], W2 + 0.5 * dt * k1[2],
                                  None if not use_w3 else W3 + 0.5 * dt * k1[3])
        k3 = disentangled_ode_rhs(Z_end, W1 + 0.5 * dt * k2[1], W2 + 0.5 * dt * k2[2],
                                  None if not use_w3 else W3 + 0.5 * dt * k2[3])
        k4 = disentangled_ode_rhs(Z_end, W1 + dt * k3[1], W2 + dt * k3[2],
                                  None if not use_w3 else W3 + dt * k3[3])
        W0 += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        W1 += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        W2 += (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        if use_w3:
            W3 += (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
    return W0, W1, W2, W3


def _build_grid_arrays(
    n_phi: int, n_beta: int, proj_N: bool, proj_pi: bool, proj_J: bool,
    midpoint_phi: bool = True, eta_phi: float = 0.0,
):
    if proj_N:
        shift = 0.5 if midpoint_phi else 0.0
        phis = np.array([np.pi * (k + shift) / n_phi + 1j * eta_phi for k in range(n_phi)], dtype=np.complex128)
        w_phi = np.full(n_phi, 1.0 / n_phi, dtype=np.complex128)
    else:
        phis = np.array([0.0 + 0.0j], dtype=np.complex128)
        w_phi = np.array([1.0 + 0.0j], dtype=np.complex128)
    if proj_J:
        x_gl, w_gl = leggauss(n_beta)
        betas = 0.5 * np.pi * (x_gl + 1.0)
        w_beta = 0.5 * np.pi * w_gl * np.sin(betas)
    else:
        betas = np.array([0.0], dtype=np.float64)
        w_beta = np.array([1.0], dtype=np.float64)
    thetas = np.array([0.0, np.pi], dtype=np.float64) if proj_pi else np.array([0.0], dtype=np.float64)
    return phis, w_phi, betas, w_beta, thetas


def compute_fast_kernels_m1(
    model, U: np.ndarray, V: np.ndarray, bcc: BCCResult | None,
    n_phi: int = 8, n_beta: int = 12,
    proj_N: bool = True, proj_pi: bool = True, proj_J: bool = True,
    midpoint_phi: bool = True, eta_phi: float = 0.0,
    zero_T: bool = False, use_w3: bool = False, n_steps_override: int | None = None,
    two_K: int = 0,
) -> dict:
    """Single-pass computation of all projected kernels (id, H, N, N^2, J^2, Q1_nu, S_nu, V_PT)
    for BOTH one-sided (ul=0, Lambda=0) and bivariational LR (ul=1, Lambda!=0) using the
    pole-free linear-Thouless homotopy Z~(s) = s * Z(g)!
    """
    M = model.M
    z2 = np.zeros((M, M), dtype=np.complex128)
    z4 = np.zeros((M, M, M, M), dtype=np.complex128)
    t1_in = z2 if (zero_T or bcc is None) else bcc.t1
    t2_in = z4 if (zero_T or bcc is None) else bcc.t2
    lam_in = (z2, z4) if (zero_T or bcc is None) else (bcc.l1, bcc.l2)

    phis, w_phi, betas, w_beta, thetas = _build_grid_arrays(
        n_phi, n_beta, proj_N, proj_pi, proj_J, midpoint_phi=midpoint_phi, eta_phi=eta_phi
    )
    n_p, n_t, n_b = len(phis), len(thetas), len(betas)

    # Normal-ordered operators (computed once!)
    op_id = QPOperator(M=M, h00=1.0 + 0j, h11=z2, h20=z2, h02=z2)
    op_H = normal_order_2b(model.h, model.v, U, V)
    op_N = normal_order_1b(np.eye(M, dtype=np.complex128), U, V)
    v_N2 = 2.0 * (np.einsum("pr,qs->pqrs", np.eye(M), np.eye(M)) - np.einsum("ps,qr->pqrs", np.eye(M), np.eye(M)))
    op_N2 = normal_order_2b(np.eye(M, dtype=np.complex128), v_N2, U, V)
    h_J2 = model.Jx @ model.Jx + model.Jy @ model.Jy + model.Jz @ model.Jz
    w_J2 = sum(np.einsum("pr,qs->pqrs", A, A) for A in (model.Jx, model.Jy, model.Jz))
    v_J2 = w_J2 - w_J2.transpose(0, 1, 3, 2) - w_J2.transpose(1, 0, 2, 3) + w_J2.transpose(1, 0, 3, 2)
    op_J2 = normal_order_2b(h_J2, v_J2, U, V)
    ops_Q1 = {mu: normal_order_1b(model.Q1[mu], U, V) for mu in (-1, 0, 1)}
    ops_S = {mu: normal_order_1b(model.S_vec[mu], U, V) for mu in (-1, 0, 1)}
    op_Vpt = normal_order_1b(model.V_PT, U, V)

    # Operator list: 0:id, 1:H, 2:N, 3:N2, 4:J2, 5..7:Q1(-1,0,1), 8..10:S(-1,0,1), 11:Vpt
    op_list = [op_id, op_H, op_N, op_N2, op_J2,
               ops_Q1[-1], ops_Q1[0], ops_Q1[1],
               ops_S[-1], ops_S[0], ops_S[1], op_Vpt]
    n_ops = len(op_list)
    K = np.zeros((2, n_p, n_t, n_b, n_ops), dtype=np.complex128)
    rot_b = [expm(-1j * float(b) * model.Jy) for b in betas]

    min_sv = 1e9
    max_z = 0.0
    max_w1 = 0.0
    max_w2 = 0.0
    n_blowup = 0

    for k, phi in enumerate(phis):
        pf = np.exp(1j * phi)
        for l, th in enumerate(thetas):
            tf = np.exp(1j * th * (model.pi_vec < 0).astype(np.float64))
            for j, b in enumerate(betas):
                rm = pf * (rot_b[j] * tf[None, :])
                dis = bogoliubov_rotation_disentangle(U, V, rm, compute_overlap=True)
                min_sv = min(min_sv, dis["min_sv_A"])
                max_z = max(max_z, float(np.max(np.abs(dis["Z02"]))))
                if zero_T or bcc is None:
                    W0 = 0.0j
                    t_hat = (dis["X20"], z4)
                    dt_t = None
                else:
                    W0, W1, W2, _ = integrate_linear_Z(
                        dis["Z02"], t1_in, t2_in, n_steps=n_steps_override, use_w3=use_w3
                    )
                    if not (np.isfinite(W0) and np.all(np.isfinite(W1)) and np.all(np.isfinite(W2))):
                        n_blowup += 1
                        continue
                    max_w1 = max(max_w1, float(np.max(np.abs(W1))))
                    max_w2 = max(max_w2, float(np.max(np.abs(W2))))
                    t1d, t2d = apply_D_to_T(dis["D_mat"], W1, W2)
                    t_hat = (dis["X20"] + t1d, t2d)
                    dt_t = (t_hat[0] - t1_in, t_hat[1] - t2_in)
                ov = dis["overlap"] * np.exp(W0)
                for io, op in enumerate(op_list):
                    r0, r1, r2 = bccsd_residuals(op, t_hat[0], t_hat[1])
                    K[0, k, l, j, io] = ov * r0
                    if zero_T or bcc is None:
                        K[1, k, l, j, io] = ov * r0
                    else:
                        dt1, dt2 = dt_t
                        l1, l2 = lam_in
                        val = r0 + 0.5 * np.einsum("ab,ab->", l1, r1 + r0 * dt1)
                        val += (1.0 / 24.0) * np.einsum("abcd,abcd->", l2, r2 + r0 * dt2)
                        val += 0.125 * r0 * np.einsum("abcd,ab,cd->", l2, dt1, dt1, optimize=True)
                        val += 0.25 * np.einsum("abcd,ab,cd->", l2, dt1, r1, optimize=True)
                        K[1, k, l, j, io] = ov * val

    return {
        "K": K, "phis": phis, "w_phi": w_phi, "betas": betas, "w_beta": w_beta, "thetas": thetas,
        "min_sv_A": min_sv, "max_Z": max_z, "max_W1": max_w1, "max_W2": max_w2, "n_blowup": n_blowup,
    }


def extract_state_from_kernels(
    kdata: dict, N_target: int, two_J: int, two_K: int, par: int, ul: int = 1
) -> dict:
    phis, w_phi = kdata["phis"], kdata["w_phi"]
    betas, w_beta, thetas = kdata["betas"], kdata["w_beta"], kdata["thetas"]
    n_p, n_t, n_b = len(phis), len(thetas), len(betas)
    wp = w_phi * (np.exp(-1j * N_target * phis) if n_p > 1 else 1.0)
    wt = np.array([1.0 / n_t * (1.0 if abs(th) < 1e-12 else float(par)) for th in thetas])
    wt_pi = np.array([1.0 / n_t * (1.0 if abs(th) < 1e-12 else float(-par)) for th in thetas])
    if n_b > 1:
        wb = 0.5 * (two_J + 1) * w_beta * np.array([small_wigner_d(two_J, two_K, two_K, float(b)) for b in betas])
    else:
        wb = np.array([1.0])
    tot = np.einsum("k,l,j,kljc->c", wp, wt, wb, kdata["K"][ul])
    pi_num = np.einsum("k,l,j,klj->", wp, wt_pi, wb, kdata["K"][ul, :, :, :, 0])
    nrm = tot[0]
    if abs(nrm) < 1e-14 or not np.isfinite(nrm):
        return {"norm": complex(nrm), "E": np.nan + 0j, "N_avg": np.nan + 0j, "N_var": np.nan + 0j,
                "J2_avg": np.nan + 0j, "Pi_avg": np.nan + 0j}
    nav = tot[2] / nrm
    return {
        "norm": complex(nrm),
        "E": complex(tot[1] / nrm),
        "N_avg": complex(nav),
        "N_var": complex(tot[3] / nrm - nav ** 2),
        "J2_avg": complex(tot[4] / nrm),
        "Pi_avg": complex(pi_num / nrm),
    }


def extract_doublet_from_kernels(
    kdata: dict, N_target: int, two_J: int, two_K: int, ul: int = 1
) -> dict:
    st_p = extract_state_from_kernels(kdata, N_target, two_J, two_K, +1, ul=ul)
    st_m = extract_state_from_kernels(kdata, N_target, two_J, two_K, -1, ul=ul)
    phis, w_phi = kdata["phis"], kdata["w_phi"]
    betas, w_beta, thetas = kdata["betas"], kdata["w_beta"], kdata["thetas"]
    n_p, n_t, n_b = len(phis), len(thetas), len(betas)
    wp = w_phi * (np.exp(-1j * N_target * phis) if n_p > 1 else 1.0)

    def red_me(op_indices: Dict[int, int], lam_rank: int, par_p: int, par_r: int) -> complex:
        if par_p != -par_r:
            return 0.0 + 0.0j
        np_ = st_p["norm"] if par_p == 1 else st_m["norm"]
        nr_ = st_p["norm"] if par_r == 1 else st_m["norm"]
        if abs(np_) < 1e-14 or abs(nr_) < 1e-14:
            return np.nan + 0j
        wt = np.array([1.0 / n_t * (1.0 if abs(th) < 1e-12 else float(par_r)) for th in thetas])
        tot = 0.0j
        for nu, io in op_indices.items():
            two_Km = two_K - 2 * nu
            if abs(two_Km) > two_J:
                continue
            cg = float(clebsch_gordan(
                Rational(two_J, 2), Rational(lam_rank, 1), Rational(two_J, 2),
                Rational(two_Km, 2), Rational(nu, 1), Rational(two_K, 2),
            ))
            if abs(cg) < 1e-15:
                continue
            if n_b > 1:
                wb = 0.5 * (two_J + 1) * w_beta * np.array([small_wigner_d(two_J, two_Km, two_K, float(b)) for b in betas])
            else:
                wb = np.array([1.0 if two_Km == two_K else 0.0])
            tot += cg * np.einsum("k,l,j,klj->", wp, wt, wb, kdata["K"][ul, :, :, :, io])
        return np.sqrt(two_J + 1.0) * tot / np.sqrt(np_ * nr_)

    Q1_pm = red_me({-1: 5, 0: 6, 1: 7}, 1, +1, -1)
    Q1_mp = red_me({-1: 5, 0: 6, 1: 7}, 1, -1, +1)
    S_pm = red_me({-1: 8, 0: 9, 1: 10}, 1, +1, -1)
    S_mp = red_me({-1: 8, 0: 9, 1: 10}, 1, -1, +1)
    V_pm = red_me({0: 11}, 0, +1, -1)
    V_mp = red_me({0: 11}, 0, -1, +1)

    if two_J > 0:
        cg_10 = float(clebsch_gordan(Rational(two_J, 2), 1, Rational(two_J, 2),
                                     Rational(two_J, 2), 0, Rational(two_J, 2)))
        s_fac = cg_10 / np.sqrt(two_J + 1.0)
        v_fac = 1.0 / np.sqrt(two_J + 1.0)
        Sz_pm, Sz_mp = s_fac * S_pm, s_fac * S_mp
        Q1z_pm, Q1z_mp = s_fac * Q1_pm, s_fac * Q1_mp
        Vpt_pm, Vpt_mp = v_fac * V_pm, v_fac * V_mp
        Ep, Em = st_p["E"], st_m["E"]
        if np.isfinite(Ep) and np.isfinite(Em) and abs(Em - Ep) > 1e-14:
            if Ep.real <= Em.real:
                dE = Em - Ep
                S_doub = -(Sz_pm * Vpt_mp + Vpt_pm * Sz_mp) / dE
                gs_par = +1
            else:
                dE = Ep - Em
                S_doub = -(Sz_mp * Vpt_pm + Vpt_mp * Sz_pm) / dE
                gs_par = -1
        else:
            dE = Em - Ep; S_doub = np.nan + 0j; gs_par = 0
    else:
        Sz_pm = Sz_mp = Q1z_pm = Q1z_mp = Vpt_pm = Vpt_mp = 0j
        S_doub = 0j
        dE = st_m["E"] - st_p["E"]
        gs_par = +1 if (np.isfinite(dE) and dE.real >= 0) else -1

    return {
        "plus": st_p, "minus": st_m, "dE": dE, "gs_par": gs_par,
        "Sz_pm": Sz_pm, "Sz_mp": Sz_mp, "Q1z_pm": Q1z_pm, "Q1z_mp": Q1z_mp,
        "Vpt_pm": Vpt_pm, "Vpt_mp": Vpt_mp,
        "S_doublet": S_doub,
    }


def exact_w_doublet_m1(
    model, U: np.ndarray, V: np.ndarray, bcc: BCCResult | None,
    N_target: int, two_J: int, two_K: int, n_beta: int = 16,
    proj_N: bool = True, proj_pi: bool = True, proj_J: bool = True,
) -> dict:
    """Exact untruncated-W Fock-space projection of |Psi> = e^T |Phi> and <tilde_Psi| = <Phi|(1+L)e^{-T}
    for Model 1 (M=12), returning exact (L=0), (LR), and variational Rayleigh (<P|H|P>/<P|P>)
    energies, symmetry diagnostics, and parity-doublet transition matrix elements!
    """
    M = model.M
    phi = fock_bogoliubov_vacuum(U, V)
    dim = 1 << M
    if bcc is None:
        psi = phi
        bra_L = phi
    else:
        betas_op, bds_op = fock_build_qp_ops(U, V)
        T_sp = csc_matrix((dim, dim), dtype=np.complex128)
        for (a, b) in bcc.packer.idx1:
            if abs(bcc.t1[a, b]) > 1e-14:
                T_sp = T_sp + bcc.t1[a, b] * (bds_op[a] @ bds_op[b])
        for (a, b, c, d) in bcc.packer.idx2:
            if abs(bcc.t2[a, b, c, d]) > 1e-14:
                T_sp = T_sp + bcc.t2[a, b, c, d] * (bds_op[a] @ bds_op[b] @ bds_op[c] @ bds_op[d])
        L_sp = csc_matrix((dim, dim), dtype=np.complex128)
        for (a, b) in bcc.packer.idx1:
            if abs(bcc.l1[a, b]) > 1e-14:
                L_sp = L_sp + bcc.l1[a, b] * (betas_op[b] @ betas_op[a])
        for (a, b, c, d) in bcc.packer.idx2:
            if abs(bcc.l2[a, b, c, d]) > 1e-14:
                L_sp = L_sp + bcc.l2[a, b, c, d] * (betas_op[d] @ betas_op[c] @ betas_op[b] @ betas_op[a])
        psi = expm_multiply(T_sp, phi)
        bra_L = expm_multiply(-T_sp.conj().T, phi + L_sp.conj().T @ phi)

    x_gl, w_gl = leggauss(n_beta)
    betas_g = 0.5 * np.pi * (x_gl + 1.0)
    w_b = 0.5 * np.pi * w_gl * np.sin(betas_g)

    # Project onto (N_target, J, K, par=+-1) directly in fixed-(N, par) subspace!
    two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
    P_psi, P_braL, P_phi, H_mats, fbs = {}, {}, {}, {}, {}
    for par in (1, -1):
        fb = FockBasis(M, N=N_target, two_m_vec=two_m_vec, two_M=two_K, pi_vec=model.pi_vec, parity=par)
        # Need full M_J space inside fixed (N, par) for R_y(beta), then project onto M = K!
        fb_n = FockBasis(M, N=N_target, pi_vec=model.pi_vec, parity=par)
        fbs[par] = fb_n
        m_vals = np.array(
            [sum(int(two_m_vec[p]) for p in range(M) if (int(st) >> p) & 1) for st in fb_n.states],
            dtype=np.int64,
        )
        mask_M = (m_vals == two_K).astype(np.float64)
        psi_s = np.array([psi[s] for s in fb_n.states], dtype=np.complex128)
        bL_s = np.array([bra_L[s] for s in fb_n.states], dtype=np.complex128)
        ph_s = np.array([phi[s] for s in fb_n.states], dtype=np.complex128)
        H_mats[par] = fb_n.hamiltonian(model.h, model.v, sparse=True).tocsc()
        if proj_J:
            Jy_s = fb_n.one_body_matrix(model.Jy, sparse=True).tocsc()
            pp = np.zeros_like(psi_s)
            pl = np.zeros_like(bL_s)
            pph = np.zeros_like(ph_s)
            for b, wb in zip(betas_g, w_b):
                dw = small_wigner_d(two_J, two_K, two_K, float(b))
                fac = 0.5 * (two_J + 1) * wb * dw
                pp += fac * expm_multiply(-1j * float(b) * Jy_s, psi_s)
                pl += fac * expm_multiply(-1j * float(b) * Jy_s, bL_s)  # P^J_{KK} is Hermitian!
                pph += fac * expm_multiply(-1j * float(b) * Jy_s, ph_s)
            P_psi[par] = mask_M * pp
            P_braL[par] = mask_M * pl
            P_phi[par] = mask_M * pph
        else:
            P_psi[par] = psi_s
            P_braL[par] = bL_s
            P_phi[par] = ph_s

    # Cross-parity one-body operator matrices from fb_n[par_r] -> fb_n[par_l]
    def xmat(o1: np.ndarray, par_l: int, par_r: int):
        fbl, fbr = fbs[par_l], fbs[par_r]
        from fock_exact import apply_create_annihilate
        rows, cols = np.nonzero(np.abs(o1) > 1e-15)
        nz = [(int(p), int(q), complex(o1[p, q])) for p, q in zip(rows, cols)]
        ri, ci, dv = [], [], []
        for j, st in enumerate(fbr.states):
            sti = int(st)
            for p, q, val in nz:
                st2, sgn = apply_create_annihilate(sti, p, q)
                if st2 >= 0:
                    i = fbl.index.get(st2)
                    if i is not None:
                        ri.append(i); ci.append(j); dv.append(val * sgn)
        from scipy.sparse import csr_matrix
        return csr_matrix((dv, (ri, ci)), shape=(fbl.dim, fbr.dim), dtype=np.complex128)

    # Note: for two_M = two_K = +1/2, the lab operator O_{1,0} (Sz, Q1z) and V_PT conserve M_J!
    Sz_pm_m = xmat(model.S_vec[0], +1, -1)
    Q1_pm_m = xmat(model.Q1[0], +1, -1)
    Vpt_pm_m = xmat(model.V_PT, +1, -1)

    out = {}
    for mode, bra_dict in [("L0", P_phi), ("LR", P_braL), ("Var", P_psi)]:
        np_ = np.vdot(bra_dict[+1], P_psi[+1])
        nm_ = np.vdot(bra_dict[-1], P_psi[-1])
        Ep = np.vdot(bra_dict[+1], H_mats[+1] @ P_psi[+1]) / np_ if abs(np_) > 1e-14 else np.nan + 0j
        Em = np.vdot(bra_dict[-1], H_mats[-1] @ P_psi[-1]) / nm_ if abs(nm_) > 1e-14 else np.nan + 0j
        if abs(np_) > 1e-14 and abs(nm_) > 1e-14:
            denom = np.sqrt(np_ * nm_)
            Sz_pm = np.vdot(bra_dict[+1], Sz_pm_m @ P_psi[-1]) / denom
            Sz_mp = np.vdot(bra_dict[-1], Sz_pm_m.conj().T @ P_psi[+1]) / denom
            Q1_pm = np.vdot(bra_dict[+1], Q1_pm_m @ P_psi[-1]) / denom
            V_pm = np.vdot(bra_dict[+1], Vpt_pm_m @ P_psi[-1]) / denom
            V_mp = np.vdot(bra_dict[-1], Vpt_pm_m.conj().T @ P_psi[+1]) / denom
            if Ep.real <= Em.real:
                dE = Em - Ep
                Sd = -(Sz_pm * V_mp + V_pm * Sz_mp) / dE if abs(dE) > 1e-14 else np.nan + 0j
            else:
                dE = Ep - Em
                Sd = -(Sz_mp * V_pm + V_mp * Sz_pm) / dE if abs(dE) > 1e-14 else np.nan + 0j
        else:
            Sz_pm = Sz_mp = Q1_pm = V_pm = V_mp = Sd = np.nan + 0j
            dE = Em - Ep
        out[mode] = {
            "norm_p": complex(np_), "norm_m": complex(nm_),
            "E_p": complex(Ep), "E_m": complex(Em), "dE": complex(dE),
            "Sz_pm": complex(Sz_pm), "Sz_mp": complex(Sz_mp),
            "Q1z_pm": complex(Q1_pm), "Vpt_pm": complex(V_pm), "Vpt_mp": complex(V_mp),
            "S_doublet": complex(Sd),
        }
    return out


# ----------------------------------------------------------------------
# Model 2 (pairing-plus-octupole): full P^N P^pi kernel engine (fast!)
# ----------------------------------------------------------------------
def run_pbcc_m2(
    pm: dict, U: np.ndarray, V: np.ndarray, bcc: BCCResult | None,
    N_target: int, n_phi: int = 8,
    proj_N: bool = True, proj_pi: bool = True,
    midpoint_phi: bool = True, eta_phi: float = 0.0,
    zero_T: bool = False, use_w3: bool = False, ul: int = 1,
    n_steps_override: int | None = None,
) -> dict:
    """Evaluate P^N, P^pi, P^N P^pi (or unprojected) BCCSD/BCCD/PHFB on Model 2
    using pole-free linear-Thouless homotopy Z~(s) = s * Z(g)!
    """
    M = pm["M"]
    z2 = np.zeros((M, M), dtype=np.complex128)
    z4 = np.zeros((M, M, M, M), dtype=np.complex128)
    t1_in = z2 if (zero_T or bcc is None) else bcc.t1
    t2_in = z4 if (zero_T or bcc is None) else bcc.t2
    lam_in = (z2, z4) if (zero_T or bcc is None or ul == 0) else (bcc.l1, bcc.l2)

    phis, w_phi, _, _, thetas = _build_grid_arrays(
        n_phi, 1, proj_N, proj_pi, False, midpoint_phi=midpoint_phi, eta_phi=eta_phi
    )
    op_id = QPOperator(M=M, h00=1.0 + 0j, h11=z2, h20=z2, h02=z2)
    op_H = normal_order_2b(pm["h"], pm["v"], U, V)
    op_N = normal_order_1b(np.eye(M, dtype=np.complex128), U, V)
    v_N2 = 2.0 * (np.einsum("pr,qs->pqrs", np.eye(M), np.eye(M)) - np.einsum("ps,qr->pqrs", np.eye(M), np.eye(M)))
    op_N2 = normal_order_2b(np.eye(M, dtype=np.complex128), v_N2, U, V)
    op_Q3 = normal_order_1b(pm["Q3"], U, V)
    op_S = normal_order_1b(pm["S_z"], U, V)
    op_V = normal_order_1b(pm["V_PT"], U, V)
    ops = [op_id, op_H, op_N, op_N2, op_Q3, op_S, op_V]
    K = np.zeros((len(phis), len(thetas), len(ops)), dtype=np.complex128)

    min_sv, max_z, max_w1, max_w2 = 1e9, 0.0, 0.0, 0.0
    for k, phi in enumerate(phis):
        pf = np.exp(1j * phi)
        for l, th in enumerate(thetas):
            tf = np.exp(1j * th * (pm["pi_vec"] < 0).astype(np.float64))
            rm = np.diag(pf * tf)
            dis = bogoliubov_rotation_disentangle(U, V, rm, compute_overlap=True)
            min_sv = min(min_sv, dis["min_sv_A"])
            max_z = max(max_z, float(np.max(np.abs(dis["Z02"]))))
            if zero_T or bcc is None:
                W0 = 0j; t_hat = (dis["X20"], z4); dt_t = None
            else:
                W0, W1, W2, _ = integrate_linear_Z(
                    dis["Z02"], t1_in, t2_in, n_steps=n_steps_override, use_w3=use_w3
                )
                max_w1 = max(max_w1, float(np.max(np.abs(W1))))
                max_w2 = max(max_w2, float(np.max(np.abs(W2))))
                t1d, t2d = apply_D_to_T(dis["D_mat"], W1, W2)
                t_hat = (dis["X20"] + t1d, t2d)
                dt_t = (t_hat[0] - t1_in, t_hat[1] - t2_in)
            ov = dis["overlap"] * np.exp(W0)
            for io, op in enumerate(ops):
                K[k, l, io] = ov * bivariational_expectation(op, t_hat, lam_in, dt_t)

    wp = w_phi * (np.exp(-1j * N_target * phis) if proj_N else 1.0)
    n_t = len(thetas)

    def proj(par: int):
        wt = np.array([1.0 / n_t * (1.0 if abs(th) < 1e-12 else float(par)) for th in thetas])
        wt_pi = np.array([1.0 / n_t * (1.0 if abs(th) < 1e-12 else float(-par)) for th in thetas])
        tot = np.einsum("k,l,klc->c", wp, wt, K)
        pi_n = np.einsum("k,l,kl->", wp, wt_pi, K[:, :, 0])
        return tot, pi_n

    res = {"min_sv_A": min_sv, "max_Z": max_z, "max_W1": max_w1, "max_W2": max_w2}
    if not proj_pi:
        tot, _ = proj(+1)
        nrm = tot[0]
        nav = tot[2] / nrm
        res["E"] = complex(tot[1] / nrm)
        res["norm"] = complex(nrm)
        res["N_avg"] = complex(nav)
        res["N_var"] = complex(tot[3] / nrm - nav ** 2)
        return res

    tp, pp = proj(+1)
    tm, pm_n = proj(-1)
    np_, nm_ = tp[0], tm[0]
    norm_tol = 1e-10
    Ep = tp[1] / np_ if abs(np_) > norm_tol else np.nan + 0j
    Em = tm[1] / nm_ if abs(nm_) > norm_tol else np.nan + 0j
    den = np.sqrt(np_ * nm_) if (abs(np_) > norm_tol and abs(nm_) > norm_tol) else np.nan
    if np.isfinite(den):
        Q3_pm, Q3_mp = tm[4] / den, tp[4] / den
        Sz_pm, Sz_mp = tm[5] / den, tp[5] / den
        V_pm, V_mp = tm[6] / den, tp[6] / den
    else:
        Q3_pm = Q3_mp = Sz_pm = Sz_mp = V_pm = V_mp = np.nan + 0j
    dE_m_minus_p = Em - Ep
    if np.isfinite(Ep) and np.isfinite(Em) and abs(Em - Ep) > 1e-14:
        if Ep.real <= Em.real:
            dE = Em - Ep
            S_d = -(Sz_pm * V_mp + V_pm * Sz_mp) / dE
            gs_par = +1
        else:
            dE = Ep - Em
            S_d = -(Sz_mp * V_pm + V_mp * Sz_pm) / dE
            gs_par = -1
    else:
        dE = np.nan + 0j; S_d = np.nan + 0j
        gs_par = +1 if (np.isfinite(Ep) and not np.isfinite(Em)) else (-1 if (np.isfinite(Em) and not np.isfinite(Ep)) else 0)
    Nav_p = tp[2] / np_ if abs(np_) > norm_tol else np.nan + 0j
    Nav_m = tm[2] / nm_ if abs(nm_) > norm_tol else np.nan + 0j
    Nvar_p = tp[3] / np_ - Nav_p ** 2 if abs(np_) > norm_tol else np.nan + 0j
    Nvar_m = tm[3] / nm_ - Nav_m ** 2 if abs(nm_) > norm_tol else np.nan + 0j
    Pi_p = pp / np_ if abs(np_) > norm_tol else np.nan + 0j
    Pi_m = pm_n / nm_ if abs(nm_) > norm_tol else np.nan + 0j
    res.update({
        "norm_p": complex(np_), "norm_m": complex(nm_),
        "E_p": complex(Ep), "E_m": complex(Em),
        "dE": complex(dE), "dE_m_minus_p": complex(dE_m_minus_p), "gs_par": gs_par,
        "N_p": complex(Nav_p), "N_m": complex(Nav_m),
        "N_var_p": complex(Nvar_p), "N_var_m": complex(Nvar_m),
        "Pi_p": complex(Pi_p), "Pi_m": complex(Pi_m),
        "Q3_pm": complex(Q3_pm), "Q3_mp": complex(Q3_mp),
        "Sz_pm": complex(Sz_pm), "Sz_mp": complex(Sz_mp),
        "Vpt_pm": complex(V_pm), "Vpt_mp": complex(V_mp),
        "S_doublet": complex(S_d),
    })
    return res


def exact_w_m2(pm: dict, U: np.ndarray, V: np.ndarray, bcc: BCCResult | None, N_target: int) -> dict:
    """Exact untruncated-W Fock-space projection P^N P^pi of Model 2."""
    M = pm["M"]
    phi = fock_bogoliubov_vacuum(U, V)
    dim = 1 << M
    if bcc is None:
        psi, bra_L = phi, phi
    else:
        betas_op, bds_op = fock_build_qp_ops(U, V)
        T_sp = csc_matrix((dim, dim), dtype=np.complex128)
        for (a, b) in bcc.packer.idx1:
            if abs(bcc.t1[a, b]) > 1e-14:
                T_sp = T_sp + bcc.t1[a, b] * (bds_op[a] @ bds_op[b])
        for (a, b, c, d) in bcc.packer.idx2:
            if abs(bcc.t2[a, b, c, d]) > 1e-14:
                T_sp = T_sp + bcc.t2[a, b, c, d] * (bds_op[a] @ bds_op[b] @ bds_op[c] @ bds_op[d])
        L_sp = csc_matrix((dim, dim), dtype=np.complex128)
        for (a, b) in bcc.packer.idx1:
            if abs(bcc.l1[a, b]) > 1e-14:
                L_sp = L_sp + bcc.l1[a, b] * (betas_op[b] @ betas_op[a])
        for (a, b, c, d) in bcc.packer.idx2:
            if abs(bcc.l2[a, b, c, d]) > 1e-14:
                L_sp = L_sp + bcc.l2[a, b, c, d] * (betas_op[d] @ betas_op[c] @ betas_op[b] @ betas_op[a])
        psi = expm_multiply(T_sp, phi)
        bra_L = expm_multiply(-T_sp.conj().T, phi + L_sp.conj().T @ phi)

    fbp = FockBasis(M, N=N_target, pi_vec=pm["pi_vec"], parity=+1)
    fbm = FockBasis(M, N=N_target, pi_vec=pm["pi_vec"], parity=-1)
    Hp = fbp.hamiltonian(pm["h"], pm["v"], sparse=True).tocsc()
    Hm = fbm.hamiltonian(pm["h"], pm["v"], sparse=True).tocsc()

    from fock_exact import apply_create_annihilate
    from scipy.sparse import csr_matrix
    def xmat(o1):
        rows, cols = np.nonzero(np.abs(o1) > 1e-15)
        nz = [(int(p), int(q), complex(o1[p, q])) for p, q in zip(rows, cols)]
        ri, ci, dv = [], [], []
        for j, st in enumerate(fbm.states):
            sti = int(st)
            for p, q, val in nz:
                st2, sgn = apply_create_annihilate(sti, p, q)
                if st2 >= 0:
                    i = fbp.index.get(st2)
                    if i is not None:
                        ri.append(i); ci.append(j); dv.append(val * sgn)
        return csr_matrix((dv, (ri, ci)), shape=(fbp.dim, fbm.dim), dtype=np.complex128)

    Q3_m = xmat(pm["Q3"]); S_m = xmat(pm["S_z"]); V_m = xmat(pm["V_PT"])
    def sub(vec, fb):
        return np.array([vec[s] for s in fb.states], dtype=np.complex128)

    out = {}
    norm_tol = 1e-10
    for mode, bra in [("L0", phi), ("LR", bra_L), ("Var", psi)]:
        pp, pm_ = sub(psi, fbp), sub(psi, fbm)
        bp, bm_ = sub(bra, fbp), sub(bra, fbm)
        np_, nm_ = np.vdot(bp, pp), np.vdot(bm_, pm_)
        Ep = np.vdot(bp, Hp @ pp) / np_ if abs(np_) > norm_tol else np.nan + 0j
        Em = np.vdot(bm_, Hm @ pm_) / nm_ if abs(nm_) > norm_tol else np.nan + 0j
        den = np.sqrt(np_ * nm_) if (abs(np_) > norm_tol and abs(nm_) > norm_tol) else np.nan
        if np.isfinite(den):
            Q3_pm = np.vdot(bp, Q3_m @ pm_) / den; Q3_mp = np.vdot(bm_, Q3_m.conj().T @ pp) / den
            Sz_pm = np.vdot(bp, S_m @ pm_) / den; Sz_mp = np.vdot(bm_, S_m.conj().T @ pp) / den
            V_pm = np.vdot(bp, V_m @ pm_) / den; V_mp = np.vdot(bm_, V_m.conj().T @ pp) / den
        else:
            Q3_pm = Q3_mp = Sz_pm = Sz_mp = V_pm = V_mp = np.nan + 0j
        dE_m_minus_p = Em - Ep
        if np.isfinite(Ep) and np.isfinite(Em) and abs(Em - Ep) > 1e-14:
            if Ep.real <= Em.real:
                dE = Em - Ep; Sd = -(Sz_pm * V_mp + V_pm * Sz_mp) / dE
                gs_par = +1
            else:
                dE = Ep - Em; Sd = -(Sz_mp * V_pm + V_mp * Sz_pm) / dE
                gs_par = -1
        else:
            dE = np.nan + 0j; Sd = np.nan + 0j
            gs_par = +1 if (np.isfinite(Ep) and not np.isfinite(Em)) else (-1 if (np.isfinite(Em) and not np.isfinite(Ep)) else 0)
        out[mode] = {
            "norm_p": complex(np_), "norm_m": complex(nm_),
            "E_p": complex(Ep), "E_m": complex(Em),
            "dE": complex(dE), "dE_m_minus_p": complex(dE_m_minus_p), "gs_par": gs_par,
            "Q3_pm": complex(Q3_pm), "Q3_mp": complex(Q3_mp),
            "Sz_pm": complex(Sz_pm), "Sz_mp": complex(Sz_mp),
            "Vpt_pm": complex(V_pm), "Vpt_mp": complex(V_mp),
            "S_doublet": complex(Sd),
        }
    return out
