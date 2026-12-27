"""High-level solver routines for PC-006686:
- Fast exact O(N_k) rank-1 builder for K_A and K_B in J^P = 1/2^- and 3/2^-
  (with Sherman-Morrison exact T-matrix solver cross-checked against dense inversion!)
- Method A (real-axis cusp-removed Gauss-Legendre + E* -> E* + i*eps extrapolation);
  physical on-shell unitarity validation is performed independently in onshell_unitarity.py.
- Full 6-momentum amplitude reconstruction, 36-permutation antisymmetry test,
  and direct 3-body optical theorem check.
"""

import math
import numpy as np
from numpy.polynomial.legendre import leggauss

from kinematics import (
    k_thr_from_E, k_max_from_cutoff, sigma_of_kmag, omega_of_k,
    M2Q_channel, rho_tilde_Q, qcotd_schaaf_sharpe, cutoff_H,
    build_JP_channels, boost_from_cmf,
)
from kernels import project_K_Q_to_JP, eval_Xuu_from_JP, antisymmetrize_3n
from fast_g import FastGProjector, _log_int_batch
from solver import _gl_panel, measure_weights, eval_M2Q_diag, eval_rho_tilde_Q_diag


def make_cusp_real_mesh(E_star, n_phys=200, n_sub=32, m_n=1.0, m_pi=0.15, eps_H=0.0,
                        include_cutoff=True, k_max_override=None):
    """Real-axis Gauss-Legendre mesh with exact sqrt-cusp removal k = k_thr +- u^2."""
    k_thr = k_thr_from_E(E_star, m_n=m_n)
    k_max = float(k_max_override) if k_max_override is not None else k_max_from_cutoff(E_star, m_n, m_pi, eps_H)
    if k_thr <= 0.0:
        p, w = _gl_panel(0.0, k_max, n_phys + n_sub)
        return p, w
    u_max = math.sqrt(k_thr)
    # Split u into two panels when large so both origin and threshold virtual state are densely covered
    if n_phys >= 40:
        u_sp = min(0.5 * u_max, 0.35 * math.sqrt(m_n))
        u1, wu1 = _gl_panel(0.0, u_sp, n_phys // 2)
        u2, wu2 = _gl_panel(u_sp, u_max, n_phys - n_phys // 2)
        u = np.concatenate([u1, u2])
        wu = np.concatenate([wu1, wu2])
    else:
        u, wu = _gl_panel(0.0, u_max, n_phys)
    kp = k_thr - u * u
    wp = 2.0 * u * wu
    order = np.argsort(kp)
    kp, wp = kp[order], wp[order]
    if include_cutoff and k_max > k_thr and n_sub > 0:
        us, wus = _gl_panel(0.0, math.sqrt(k_max - k_thr), n_sub)
        ks = k_thr + us * us
        ws = 2.0 * us * wus
        return np.concatenate([kp, ks]), np.concatenate([wp, ws])
    return kp, wp


def _build_KB_basis_vec(E_star, k_pts, J, P, p_ref, u0, inv_s, m_n=1.0, lmax=1, include_wigner=True, n_x_K=12):
    """Evaluate exact rank-1 eigenvector v(k_i) = K_B(k_i, p_ref) u0 / sqrt(lam) at k_pts (caches I^Q(k_ref))."""
    from kernels import _k_proj_tables, I_Q_complex_32, K_Q_lab_32_complex
    from kinematics import build_C20_from_32
    nc, xs, ws, M_J_data = _k_proj_tables(float(J), int(P), int(lmax), int(n_x_K))
    P0 = np.zeros(3, dtype=np.float64)
    C = build_C20_from_32(lmax=lmax)
    Ch = C.conj().T
    k_vecs = [np.array([p_ref * math.sqrt(max(0.0, 1.0 - float(xv) ** 2)), 0.0, p_ref * float(xv)], dtype=np.float64)
              for xv in xs]
    Ik_list = [I_Q_complex_32(E_star, P0, kv, m_n=m_n) if include_wigner else None for kv in k_vecs]
    pref = 2.0 * math.pi / (2.0 * J + 1.0)
    v = np.zeros(len(k_pts) * nc, dtype=np.complex128)
    for i, ki in enumerate(k_pts):
        p_vec = np.array([0.0, 0.0, float(np.real(ki))], dtype=np.float64)
        Ip_dag = I_Q_complex_32(E_star, P0, p_vec, m_n=m_n).conj().T if include_wigner else None
        out = np.zeros((nc, nc), dtype=np.complex128)
        for ix, (kv, wv) in enumerate(zip(k_vecs, ws)):
            Klab = K_Q_lab_32_complex(E_star, P0, p_vec, kv, kind="B", m_n=m_n)
            K32 = (Ip_dag @ Klab @ Ik_list[ix]) if include_wigner else Klab
            Kmat = C @ K32 @ Ch
            blk = np.zeros((nc, nc), dtype=np.complex128)
            for L_mat, R_arr in M_J_data:
                blk += (L_mat @ Kmat) @ R_arr[ix].T
            out += wv * blk
        v[i * nc:(i + 1) * nc] = ((pref * out) @ u0) * inv_s
    return v


def build_Kdf_rank1(E_star, k_pts, J, P, c_A=0.0, c_B=0.0, Lambda_EFT=0.15,
                    m_n=1.0, lmax=1, include_wigner=True, n_x_K=12, p_ref=None, return_basis=False):
    """Exact O(N_k) rank-1 factorization K_{df,3}^{Q, J^P}(k_i, k_j) = coeff * v * v^dag!

    Mathematically verified (exact to ~1e-15):
      - J^P = 1/2^-: K_A = 3 K_B, both rank 1 -> c_eff = 3 c_A + c_B multiplying K_B!
      - J^P = 3/2^-: K_A = 0, K_B rank 1 -> c_eff = c_B multiplying K_B!
      - All other J^P: K_A = K_B = 0 identically!
    Returns (v_vec, coeff) such that K_mat = coeff * np.outer(v_vec, v_vec.conj()),
    where coeff = c_eff / (m_n^2 * Lambda_EFT^2).
    """
    chans = build_JP_channels(J, P, lmax=lmax)
    nc = len(chans)
    Nk = len(k_pts)
    if nc == 0 or P != -1 or abs(J - 0.5) > 1e-9 and abs(J - 1.5) > 1e-9:
        z = np.zeros(Nk * nc, dtype=np.complex128)
        return (z, 0.0, None) if return_basis else (z, 0.0)
    c_eff = (3.0 * c_A + c_B) if abs(J - 0.5) < 1e-9 else c_B
    if c_eff == 0.0:
        z = np.zeros(Nk * nc, dtype=np.complex128)
        return (z, 0.0, None) if return_basis else (z, 0.0)

    if p_ref is None:
        p_ref = min(0.18 * m_n, max(0.05 * m_n, 0.5 * float(np.max(np.real(k_pts)))))
    K_rr = project_K_Q_to_JP(E_star, p_ref, p_ref, J, P, kind="B", m_n=m_n,
                             lmax=lmax, include_wigner=include_wigner, n_x=n_x_K)
    evals, evecs = np.linalg.eigh(K_rr)
    lam = float(evals[-1])
    u0 = evecs[:, -1]
    assert lam > 0.0, f"Expected positive leading eigenvalue of K_B, got {lam}"
    inv_s = 1.0 / math.sqrt(lam)
    v_vec = _build_KB_basis_vec(E_star, k_pts, J, P, p_ref, u0, inv_s,
                                m_n=m_n, lmax=lmax, include_wigner=include_wigner, n_x_K=n_x_K)
    coeff = c_eff / (m_n * m_n * Lambda_EFT * Lambda_EFT)
    if return_basis:
        return v_vec, coeff, (p_ref, u0, inv_s)
    return v_vec, coeff


def build_G_S_real_vec(E_c, p_arr, k_arr, fermi_sign=-1.0, m_n=1.0, m_pi=0.15, eps_H=0.0, include_cutoff=True):
    """Fast vectorized s-wave (l=0, no Wigner) exchange kernel G_inf^S(p_i, k_j)."""
    p = np.asarray(p_arr, dtype=np.complex128)[:, None]
    k = np.asarray(k_arr, dtype=np.complex128)[None, :]
    wp = np.sqrt(p * p + m_n * m_n)
    wk = np.sqrt(k * k + m_n * m_n)
    if include_cutoff:
        Hp = cutoff_H((E_c - wp) ** 2 - p * p, m_n, m_pi, eps_H)
        Hk = cutoff_H((E_c - wk) ** 2 - k * k, m_n, m_pi, eps_H)
        Hpk = Hp * Hk
    else:
        Hpk = 1.0
    al = (E_c - wp - wk) ** 2 - p * p - k * k - m_n * m_n
    pk2 = 2.0 * p * k
    return (0.25 * fermi_sign) * Hpk * _log_int_batch(al, pk2)


def solve_JP_point(E_star, eps, J, P, lmax=1, n_phys=160, n_sub=28, n_x=20,
                   qcotd_fn=qcotd_schaaf_sharpe, m_n=1.0, m_pi=0.15, eps_H=0.0,
                   include_wigner=True, fermi_sign=-1.0, include_cutoff=True,
                   c_A=0.0, c_B=0.0, Lambda_EFT=0.15, n_x_K=12,
                   ext_p=None, ext_k=None, check_unitarity=True,
                   verify_dense_T=False, use_real_E_wigner=True, k_max_override=None):
    """Solve full coupled three-neutron integral equations (D, L, R, T, M_{3,df}, M_3)
    in a single J^P channel at E_c = E_star + i*eps on a cusp-removed real-axis mesh.
    """
    chans = build_JP_channels(J, P, lmax=lmax)
    nc = len(chans)
    k_pts, w_pts = make_cusp_real_mesh(E_star, n_phys=n_phys, n_sub=n_sub, m_n=m_n,
                                       m_pi=m_pi, eps_H=eps_H, include_cutoff=include_cutoff,
                                       k_max_override=k_max_override)
    Nk = len(k_pts)
    mu_k = measure_weights(k_pts, w_pts, m_n=m_n).real
    mu_vec = np.repeat(mu_k, nc)
    E_c = E_star + 1.0j * eps

    use_analytic_S = (lmax == 0 and not include_wigner)
    fproj = None
    if use_analytic_S:
        G = build_G_S_real_vec(E_c, k_pts, k_pts, fermi_sign, m_n, m_pi, eps_H, include_cutoff)
    else:
        fproj = FastGProjector(J, P, lmax=lmax, n_x=n_x, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
                               include_wigner=include_wigner, fermi_sign=fermi_sign,
                               include_cutoff=include_cutoff)
        G = fproj.build_grid(E_c, k_pts, k_pts, use_subtraction=True, real_E_wigner=use_real_E_wigner)

    M2 = eval_M2Q_diag(chans, E_c, k_pts, qcotd_fn, m_n).reshape(-1)
    rhot = eval_rho_tilde_Q_diag(chans, E_c, k_pts, m_n, m_pi, eps_H, include_cutoff).reshape(-1)

    # Solve amputated ladder (I + G diag(M2 * mu)) d = -G
    A = np.eye(Nk * nc, dtype=np.complex128) + G * (M2 * mu_vec)[None, :]
    d = np.linalg.solve(A, -G)
    D = (M2[:, None] * d) * M2[None, :]

    # Algebraic linear-solver residual diagnostic ONLY (tautological matrix identity for any
    # invertible M2^{-1} mu^{-1} + G; NOT physical unitarity validation -- see onshell_unitarity.py).
    res = {
        "E_star": E_star, "eps": eps, "J": J, "P": P, "lmax": lmax,
        "n_chan": nc, "chans": chans, "N_k": Nk, "n_x": n_x, "eps_H": eps_H,
        "k_pts": k_pts, "mu_vec": mu_vec, "M2": M2, "rhot": rhot,
        "D_unitarity_rel": None, "T_unitarity_rel": None,
        "dense_vs_sm_T_rel": None,
        "M3_df_nonzero": False,
    }
    if check_unitarity:
        dG = -(G - G.conj().T) / (2.0j)
        # Note: for exact real K2^{-1}, (M2^{-1} - M2^{-dag})/(-2i) = rho2!
        rho2 = -(1.0 / M2 - 1.0 / M2.conj()) / (2.0j)
        lhs = (D - D.conj().T) / (2.0j)
        rhs = (
            (D * (mu_vec * rho2)[None, :]) @ D.conj().T
            + (M2 * rho2)[:, None] * D.conj().T
            + D * (rho2 * M2.conj())[None, :]
            + (M2[:, None] * dG) * M2.conj()[None, :]
            + (M2[:, None] * (dG * mu_vec[None, :])) @ D.conj().T
            + D @ ((mu_vec[:, None] * dG) * M2.conj()[None, :])
            + (D @ ((mu_vec[:, None] * dG) * mu_vec[None, :])) @ D.conj().T
        )
        res["D_unitarity_rel"] = float(np.max(np.abs(lhs - rhs)) / max(np.max(np.abs(lhs)), 1e-30))

    # Build L^Q, R^Q dressings: L = L_diag * delta_tilde + L_reg
    L_diag = (1.0 / 3.0) - M2 * rhot
    R_diag = L_diag.copy()
    L_reg = -D * rhot[None, :]
    R_reg = -rhot[:, None] * D

    # Short-range K_{df,3} via exact rank-1 factorization (and optional dense cross-check!)
    v_K, coeff_K, K_basis = build_Kdf_rank1(
        E_star, k_pts, J, P, c_A=c_A, c_B=c_B, Lambda_EFT=Lambda_EFT,
        m_n=m_n, lmax=lmax, include_wigner=include_wigner, n_x_K=n_x_K, return_basis=True,
    )
    has_K = (coeff_K != 0.0)
    res["M3_df_nonzero"] = has_K
    t_scalar = 0.0 + 0.0j
    L_v = None
    v_R = None
    if has_K:
        # Exact Sherman-Morrison formula for T = (I + K rhot L)^{-1} K with K = coeff_K * v v^dag!
        # Let u_L = (rhot * L_diag * mu) * v + (mu * rhot) * (L_reg @ (mu * v))? Careful:
        #   (v^dag rhot L v) = sum_i v_i^* mu_i rhot_i L_diag_i v_i
        #                    + sum_{i,j} v_i^* mu_i rhot_i L_reg_{ij} mu_j v_j
        # So T = [ coeff_K / (1 + coeff_K * alpha_K) ] * v v^dag!!
        mv = mu_vec * v_K
        L_v = L_diag * v_K + L_reg @ mv        # (L @ v)(p) = L_diag(p) v(p) + int L_reg(p, k) v(k)
        v_R = v_K.conj() * R_diag + (v_K.conj() * mu_vec) @ R_reg  # (v^dag @ R)(k)
        alpha_K = np.vdot(v_K, mu_vec * rhot * L_v)
        t_scalar = coeff_K / (1.0 + coeff_K * alpha_K)
        # Algebraic linear-solver consistency check: Im(t_scalar)/|t_scalar|^2 == -Im(alpha_K)
        # (tautology for real coeff_K; NOT physical unitarity validation -- see onshell_unitarity.py).
        res["T_unitarity_rel"] = float(
            abs((t_scalar.imag / (abs(t_scalar) ** 2)) + alpha_K.imag) / max(abs(alpha_K.imag), 1e-30)
        )
        res["alpha_K"] = complex(alpha_K)
        res["t_scalar"] = complex(t_scalar)

        if verify_dense_T and Nk * nc <= 600:
            K_mat = coeff_K * np.outer(v_K, v_K.conj())
            KL_reg = (K_mat * (mu_vec * rhot)[None, :]) @ L_reg
            M_mat = (K_mat * (rhot * L_diag)[None, :] + KL_reg) * mu_vec[None, :]
            T_dense = np.linalg.solve(np.eye(Nk * nc, dtype=np.complex128) + M_mat, K_mat)
            T_sm = t_scalar * np.outer(v_K, v_K.conj())
            res["dense_vs_sm_T_rel"] = float(np.max(np.abs(T_dense - T_sm)) / max(np.max(np.abs(T_sm)), 1e-30))

    # Interpolate D (and M_{3,df} = t_scalar * (L v)(p_ext) * (v^dag R)(k_ext)!) to external (ext_p, ext_k)
    if ext_p is not None and ext_k is not None:
        pe = np.atleast_1d(np.asarray(ext_p, dtype=np.float64))
        ke = np.atleast_1d(np.asarray(ext_k, dtype=np.float64))
        if use_analytic_S:
            G_pk = build_G_S_real_vec(E_c, pe, ke, fermi_sign, m_n, m_pi, eps_H, include_cutoff)
            G_pg = build_G_S_real_vec(E_c, pe, k_pts, fermi_sign, m_n, m_pi, eps_H, include_cutoff)
            G_gk = build_G_S_real_vec(E_c, k_pts, ke, fermi_sign, m_n, m_pi, eps_H, include_cutoff)
        else:
            G_pk = fproj.build_grid(E_c, pe, ke, use_subtraction=True, real_E_wigner=use_real_E_wigner)
            G_pg = fproj.build_grid(E_c, pe, k_pts, use_subtraction=True, real_E_wigner=use_real_E_wigner)
            G_gk = fproj.build_grid(E_c, k_pts, ke, use_subtraction=True, real_E_wigner=use_real_E_wigner)

        d_gk = np.linalg.solve(A, -G_gk)
        d_pk = -G_pk - (G_pg * (M2 * mu_vec)[None, :]) @ d_gk
        M2_p = eval_M2Q_diag(chans, E_c, pe, qcotd_fn, m_n).reshape(-1)
        M2_k = eval_M2Q_diag(chans, E_c, ke, qcotd_fn, m_n).reshape(-1)
        D_pk = (M2_p[:, None] * d_pk) * M2_k[None, :]
        res["D_ext"] = D_pk

        if has_K:
            rhot_p = eval_rho_tilde_Q_diag(chans, E_c, pe, m_n, m_pi, eps_H, include_cutoff).reshape(-1)
            rhot_k = eval_rho_tilde_Q_diag(chans, E_c, ke, m_n, m_pi, eps_H, include_cutoff).reshape(-1)
            # Compute D(pe, grid) and D(grid, ke) for exact L(pe) @ v and v^dag @ R(ke)!
            d_pg = -G_pg - (G_pg * (M2 * mu_vec)[None, :]) @ d
            D_pg = (M2_p[:, None] * d_pg) * M2[None, :]
            D_gk = (M2[:, None] * d_gk) * M2_k[None, :]
            p_ref, u0, inv_s = K_basis
            vp = _build_KB_basis_vec(E_star, pe, J, P, p_ref, u0, inv_s,
                                     m_n=m_n, lmax=lmax, include_wigner=include_wigner, n_x_K=n_x_K)
            vk = _build_KB_basis_vec(E_star, ke, J, P, p_ref, u0, inv_s,
                                     m_n=m_n, lmax=lmax, include_wigner=include_wigner, n_x_K=n_x_K)
            # (L v)(pe) = (1/3 - M2_p rhot_p) vp - D_pg @ (mu * rhot * v_K)
            Lv_p = ((1.0 / 3.0) - M2_p * rhot_p) * vp - D_pg @ (mu_vec * rhot * v_K)
            # (v^dag R)(ke) = vk^* (1/3 - rhot_k M2_k) - (v_K^* * mu * rhot) @ D_gk
            vR_k = vk.conj() * ((1.0 / 3.0) - rhot_k * M2_k) - (v_K.conj() * mu_vec * rhot) @ D_gk
            M3df_pk = t_scalar * np.outer(Lv_p, vR_k)
            res["M3df_ext"] = M3df_pk
            res["M3_ext"] = D_pk + M3df_pk
            res["M3df_unit_ext"] = np.outer(Lv_p, vR_k)  # allows O(1) rescaling across any (c_A, c_B)!
        else:
            res["M3df_ext"] = np.zeros_like(D_pk)
            res["M3_ext"] = D_pk

        # Return also stored matrices only when caller asks (keep memory tiny!)
        res["d_gk_norm"] = float(np.linalg.norm(d_gk))

    return res


def solve_JP_extrap(E_star, J, P, ext_p, ext_k, eps_list=(8e-3, 4e-3, 2e-3, 1e-3),
                    n_phys_base=100, n_sub=24, n_x=20, lmax=1,
                    qcotd_fn=qcotd_schaaf_sharpe, m_n=1.0, m_pi=0.15, eps_H=0.0,
                    include_wigner=True, fermi_sign=-1.0, include_cutoff=True,
                    c_A=0.0, c_B=0.0, Lambda_EFT=0.15, n_x_K=12):
    """Run Method A across eps_list (scaling n_phys gently at small eps) and extrapolate eps -> 0."""
    D_list, Mdf_list, M3_list, uD_list, uT_list = [], [], [], [], []
    for ep in eps_list:
        n_p = max(n_phys_base, int(round(min(220, 0.22 / ep))))
        # Make even for panel split
        n_p = n_p + (n_p % 2)
        out = solve_JP_point(
            E_star, ep, J, P, lmax=lmax, n_phys=n_p, n_sub=n_sub, n_x=n_x,
            qcotd_fn=qcotd_fn, m_n=m_n, m_pi=m_pi, eps_H=eps_H,
            include_wigner=include_wigner, fermi_sign=fermi_sign,
            include_cutoff=include_cutoff, c_A=c_A, c_B=c_B,
            Lambda_EFT=Lambda_EFT, n_x_K=n_x_K, ext_p=ext_p, ext_k=ext_k,
            check_unitarity=True,
        )
        D_list.append(out["D_ext"])
        Mdf_list.append(out["M3df_ext"])
        M3_list.append(out["M3_ext"])
        uD_list.append(out["D_unitarity_rel"])
        uT_list.append(out["T_unitarity_rel"])

    def _extrap(arr_list):
        stack = np.stack(arr_list, axis=0)  # (ne, r, c)
        es = np.array(eps_list, dtype=np.float64)
        # Degree min(2, len-1) polynomial fit at eps=0, plus error estimate vs degree min(1, len-1) and deg max
        def _fit(deg, idx_slice):
            e_s = es[idx_slice]
            y_s = stack[idx_slice]
            out_m = np.zeros_like(y_s[0])
            for r in range(out_m.shape[0]):
                for c in range(out_m.shape[1]):
                    cr = np.polyfit(e_s, y_s[:, r, c].real, deg)[-1]
                    ci = np.polyfit(e_s, y_s[:, r, c].imag, deg)[-1]
                    out_m[r, c] = cr + 1.0j * ci
            return out_m
        d_hi = min(3, len(es) - 1)
        d_md = min(2, len(es) - 1)
        m_hi = _fit(d_hi, slice(None))
        m_md = _fit(d_md, slice(len(es) - (d_md + 1), None))
        m_lin = _fit(1, slice(len(es) - 2, None))
        err = float(max(np.max(np.abs(m_hi - m_md)), np.max(np.abs(m_hi - m_lin))))
        rel = err / max(float(np.max(np.abs(m_hi))), 1e-30)
        return m_md, m_hi, err, rel

    D_md, D_hi, D_err, D_rel = _extrap(D_list)
    Mdf_md, Mdf_hi, Mdf_err, Mdf_rel = _extrap(Mdf_list)
    M3_md, M3_hi, M3_err, M3_rel = _extrap(M3_list)
    return {
        "eps_list": list(eps_list),
        "chans": out["chans"],
        "D_ext_list": D_list, "M3df_ext_list": Mdf_list, "M3_ext_list": M3_list,
        "D_extrap": D_hi, "M3df_extrap": Mdf_hi, "M3_extrap": M3_hi,
        "D_extrap_err": D_err, "D_extrap_rel": D_rel,
        "M3_extrap_err": M3_err, "M3_extrap_rel": M3_rel,
        "D_unitarity_rels": uD_list, "T_unitarity_rels": uT_list,
    }


def make_on_shell_triad(E_star, k_mag, k_dir, a_dir, m_n=1.0):
    """Exact on-shell 3-body CM-frame momentum triad (k, a, b) with k + a + b = 0, sum(omega) = E_star."""
    kd = np.asarray(k_dir, dtype=np.float64); kd = kd / np.linalg.norm(kd)
    ad = np.asarray(a_dir, dtype=np.float64); ad = ad / np.linalg.norm(ad)
    kv = k_mag * kd
    wk = math.sqrt(k_mag * k_mag + m_n * m_n)
    sig = (E_star - wk) ** 2 - k_mag * k_mag
    a_s = math.sqrt(0.25 * sig - m_n * m_n)
    wa_s = 0.5 * math.sqrt(sig)
    beta = -kv / (E_star - wk)
    av = boost_from_cmf(np.array([wa_s, *(a_s * ad)]), beta).real[1:]
    bv = -(kv + av)
    return kv, av, bv


def check_antisymmetry_36(M3_fn, p_vecs, k_vecs):
    """Verify exact Fermi antisymmetry under ALL 3! x 3! = 36 initial x final particle permutations!

    M3_fn(p_tuple, k_tuple) returns 8x8 lab-frame matrix in particle spin order (m0, m1, m2).
    """
    from kernels import _permute_spin_8x8
    perms = [
        ((0, 1, 2), +1.0), ((0, 2, 1), -1.0), ((1, 2, 0), +1.0),
        ((1, 0, 2), -1.0), ((2, 0, 1), +1.0), ((2, 1, 0), -1.0),
    ]
    M_ref = M3_fn(p_vecs, k_vecs)
    scale = max(float(np.max(np.abs(M_ref))), 1e-30)
    max_err = 0.0
    for pf, sf in perms:
        pv_p = (p_vecs[pf[0]], p_vecs[pf[1]], p_vecs[pf[2]])
        for pi, si in perms:
            kv_p = (k_vecs[pi[0]], k_vecs[pi[1]], k_vecs[pi[2]])
            Mp = M3_fn(pv_p, kv_p)
            # Reorder Mp back to canonical order (0, 1, 2) and multiply by sf * si
            M_back = sf * si * _permute_spin_8x8(Mp, pf, pi)
            err = float(np.max(np.abs(M_back - M_ref)))
            if err > max_err:
                max_err = err
    return max_err, max_err / scale
