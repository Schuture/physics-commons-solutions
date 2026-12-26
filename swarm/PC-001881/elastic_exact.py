#!/usr/bin/env python3
"""Exact 6x6 stiffness tensor decomposition from exported contact list (.cs).

Computes:
  C_full = C_born - C_na   (exact Hessian including repulsive pre-stress)
  C_np   = C_born_np - C_na_np   (zero-prestress harmonic spring network)
  C_0    = c0 * tau_ab * tau_cd / P^2  (EXACT rank-1 state-of-self-stress part of C_np!)
  C_virt = C_np - C_0  (exact contribution of virtual states of self-stress, PSD!)
  C_pre  = C_full - C_np  (exact geometric/pre-stress contribution, O(P)!)

Sign convention (Voigt engineering strain):
  e = (eps_xx, eps_yy, eps_zz, 2*eps_yz, 2*eps_xz, 2*eps_xy)
  C_{AB} = (1/V) d^2 E / (de_A de_B)
  (Wait: for Cauchy stress vs second Piola-Kirchhoff stress, under finite initial stress
   sigma_ab = -sigma_ab^virial, d(sigma_ab^Cauchy)/de_B differs from (1/V) d^2 E/de_A de_B
   by O(P) geometric terms, which we explicitly print and compare with fd_elastic!)
"""
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

VOIGT = [(0,0), (1,1), (2,2), (1,2), (0,2), (0,1)]
# Factor multiplying n_a * n_b for engineering strain e_A:
# r_b changes by r_b * (n_x^2 e0 + n_y^2 e1 + n_z^2 e2 + n_y n_z e3 + n_x n_z e4 + n_x n_y e5)
# because sum_{a,b} n_a n_b eps_ab = n_y n_z (2 eps_yz) + ... = n_y n_z e_3 + ...!

def load_contacts(path):
    with open(path) as f:
        header = f.readline().strip()
        N_r, N_b, V = f.readline().split()
        N_r, N_b, V = int(N_r), int(N_b), float(V)
        data = np.loadtxt(f, dtype=np.float64)
    if data.ndim == 1:
        data = data[None, :]
    meta = {}
    for tok in header.lstrip('#').split():
        if '=' in tok:
            k, v = tok.split('=', 1)
            meta[k] = float(v)
    return meta, N_r, N_b, V, data

def compute_tensor(path, include_prestress=True, pin_reg=0.0):
    meta, N_r, N_b, V, data = load_contacts(path)
    ii = data[:, 0].astype(np.int64)
    jj = data[:, 1].astype(np.int64)
    dvec = data[:, 2:5]  # r_j - r_i
    r = data[:, 5]
    dij = data[:, 6]
    s = data[:, 7]
    f = data[:, 8]  # repulsive force magnitude s / dij > 0
    n = dvec / r[:, None]
    k = 1.0 / (dij * dij)  # d^2 U / dr^2
    g = -f / r             # (dU/dr)/r < 0  (pre-stress term)

    # Bond-strain projection Xi[b, A] = r_b * n_a * n_b for Voigt A
    Xi = np.empty((N_b, 6), dtype=np.float64)
    for A, (a, b) in enumerate(VOIGT):
        Xi[:, A] = r * n[:, a] * n[:, b]

    # Exact stress: tau_ab = (1/V) dE/d(e_A) = -(1/V) sum f_b Xi_{b,A}
    # Virial compressive stress: sig_v_ab = +(1/V) sum f_b r_b n_a n_b
    sig_v = np.array([np.sum(f * Xi[:, A]) / V for A in range(6)])
    P = (sig_v[0] + sig_v[1] + sig_v[2]) / 3.0
    mu = sig_v / P  # mu_0..2 ~ 1, mu_4 = sig_v_xz / P = -tau_xz/P

    # Exact c0 = V * P^2 / sum s^2
    c0 = V * P * P / np.sum(s * s)
    C0 = c0 * np.outer(mu, mu)

    # Build S (N_b x 3*N_r) such that delta_r_b = (u_j - u_i) . n_b
    b_idx = np.arange(N_b, dtype=np.int64)
    rows_S = np.repeat(b_idx, 6)
    cols_S = np.empty(6 * N_b, dtype=np.int64)
    vals_S = np.empty(6 * N_b, dtype=np.float64)
    for c in range(3):
        cols_S[c::6] = 3 * jj + c
        vals_S[c::6] = n[:, c]
        cols_S[3+c::6] = 3 * ii + c
        vals_S[3+c::6] = -n[:, c]
    S = sp.coo_matrix((vals_S, (rows_S, cols_S)), shape=(N_b, 3 * N_r)).tocsr()

    # Zero-prestress Hessian H_np = S^T diag(k) S
    Kt = sp.diags(k)
    H_np = (S.T @ Kt @ S).tocsc()

    # Born zero-prestress stiffness: (1/V) Xi^T K Xi
    C_born_np = (Xi.T * k[None, :]) @ Xi / V

    # Affine force vectors Xi_aff = S^T K Xi  (3N_r x 6)
    F_aff_np = S.T @ (k[:, None] * Xi)

    # Pre-stress Hessian and Born terms (exact second derivative of U(r) w.r.t. r_i and symmetric eps_ab)
    # For a pair bond with vector d = r_j - r_i, under F = I + eps (symmetric):
    #   d(eps, u) = (I + eps) d + (u_j - u_i)
    #   r(eps, u) = sqrt(|d|^2 + 2 d.(eps d + du) + |eps d + du|^2)
    #   d^2 U / d(u_j - u_i)_a d(u_j - u_i)_b = (k - g) n_a n_b + g delta_ab
    #   d^2 U / d(u_j - u_i)_a d(eps_cd) = k n_a r n_c n_d + g (r/2)(delta_ac n_d + delta_ad n_c - 2 n_a n_c n_d)
    #   d^2 U / d(eps_ab) d(eps_cd) = k r^2 n_a n_b n_c n_d
    #       + g r^2 [ (1/4)(delta_ac n_b n_d + delta_ad n_b n_c + delta_bc n_a n_d + delta_bd n_a n_c) - n_a n_b n_c n_d ]
    # (Wait: note for diagonal eps_aa, e_A = eps_aa; for off-diagonal, eps_ab = eps_ba = e_A/2!
    #  Since we sum over symmetric pairs, using symmetric matrix E_A with E_A = diag(1) or 0.5*(e_a e_b^T + e_b e_a^T):
    #  delta_d_aff = E_A d -> D_A[b, :] = E_A @ dvec[b, :]!)
    def make_E(A):
        a, b = VOIGT[A]
        E = np.zeros((3, 3))
        if a == b:
            E[a, a] = 1.0
        else:
            E[a, b] = 0.5
            E[b, a] = 0.5
        return E

    Es = [make_E(A) for A in range(6)]
    D_aff = np.stack([dvec @ Es[A].T for A in range(6)], axis=2)  # (N_b, 3, 6)
    # Verify: np.sum(D_aff * n[:,:,None], axis=1) == Xi!
    assert np.max(np.abs(np.sum(D_aff * n[:, :, None], axis=1) - Xi)) < 1e-13

    # Pre-stress Born term: g * (D_A . D_B - Xi_A * Xi_B) / V
    C_born_pre = np.zeros((6, 6))
    for A in range(6):
        for B in range(6):
            dot_AB = np.sum(D_aff[:, :, A] * D_aff[:, :, B], axis=1)
            C_born_pre[A, B] = np.sum(g * (dot_AB - Xi[:, A] * Xi[:, B])) / V

    # Pre-stress affine force: g * (D_A - Xi_A * n)
    F_aff_pre = np.zeros((3 * N_r, 6))
    for A in range(6):
        vec = g[:, None] * (D_aff[:, :, A] - Xi[:, A:A+1] * n)  # (N_b, 3)
        for c in range(3):
            np.add.at(F_aff_pre[:, A], 3 * jj + c, vec[:, c])
            np.add.at(F_aff_pre[:, A], 3 * ii + c, -vec[:, c])

    # Pre-stress Hessian: g * sum_b (I - n n^T) on pair (i, j)
    # Block K_pair = g * (I - n n^T)
    rr, cc, vv = [], [], []
    for a in range(3):
        for b in range(3):
            k_ab = g * ((1.0 if a == b else 0.0) - n[:, a] * n[:, b])
            # (j,j) +, (i,i) +, (i,j) -, (j,i) -
            rr.extend([3*jj+a, 3*ii+a, 3*ii+a, 3*jj+a])
            cc.extend([3*jj+b, 3*ii+b, 3*jj+b, 3*ii+b])
            vv.extend([k_ab, k_ab, -k_ab, -k_ab])
    H_pre = sp.coo_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                          shape=(3 * N_r, 3 * N_r)).tocsc()

    def solve_elastic(H, F_aff, C_born):
        # Pin particle 0 to eliminate exact 3 translational zero modes
        keep = np.arange(3, 3 * N_r)
        Hr = H[keep, :][:, keep]
        if pin_reg > 0:
            Hr = Hr + pin_reg * sp.eye(Hr.shape[0], format='csc')
        lu = spla.splu(Hr)
        C_na = np.zeros((6, 6))
        res_max = 0.0
        for A in range(6):
            rhs = F_aff[keep, A]
            u = lu.solve(rhs)
            res = np.linalg.norm(Hr @ u - rhs) / max(np.linalg.norm(rhs), 1e-30)
            res_max = max(res_max, res)
            for B in range(6):
                C_na[A, B] = np.dot(F_aff[keep, B], u) / V
        return C_born - C_na, res_max

    C_np, res_np = solve_elastic(H_np, F_aff_np, C_born_np)
    C_virt = C_np - C0
    C_full, res_full = solve_elastic(H_np + H_pre, F_aff_np + F_aff_pre, C_born_np + C_born_pre)
    C_pre = C_full - C_np

    # Note: convert to Cauchy-stress derivative d(sigma_v)/de_B for direct comparison with fd_elastic
    # Under symmetric strain eps, d(V sigma_v_ab)/de_B = -d^2 E / de_a de_b (wait: sign of shear)
    # Specifically: d(sigma_v_ab)/de_B = -C_full[A,B] + (eps_ik sig_v_kj + sig_v_ik eps_kj - sig_v_ab Tr(eps))
    C_cauchy_v = -C_full.copy()
    for B in range(6):
        EB = Es[B]
        trE = np.trace(EB)
        SV = np.array([[sig_v[0], sig_v[5], sig_v[4]],
                       [sig_v[5], sig_v[1], sig_v[3]],
                       [sig_v[4], sig_v[3], sig_v[2]]])
        dSV = 0.5 * (EB @ SV + SV @ EB) - SV * trE
        for A, (a, b) in enumerate(VOIGT):
            C_cauchy_v[A, B] += dSV[a, b]

    return {
        'meta': meta, 'N_r': N_r, 'N_b': N_b, 'V': V, 'P': P,
        'sig_v': sig_v, 'mu': mu, 'c0': c0, 'C0': C0,
        'C_np': C_np, 'C_virt': C_virt, 'C_full': C_full, 'C_pre': C_pre,
        'C_cauchy_v': C_cauchy_v, 'res_np': res_np, 'res_full': res_full,
        'dZ': 2.0 * N_b / N_r - 6.0 + 6.0 / N_r,
        'N_sss': N_b - 3 * N_r + 3,
    }

def extract_moduli(C):
    B = np.sum(C[0:3, 0:3]) / 9.0
    G_par = C[4, 4]      # xz,xz
    G_xy = C[5, 5]       # xy,xy
    G_yz = C[3, 3]       # yz,yz
    G_pure_xz = 0.25 * (C[0,0] + C[2,2] - 2*C[0,2])
    G_pure_xy = 0.25 * (C[0,0] + C[1,1] - 2*C[0,1])
    G_pure_yz = 0.25 * (C[1,1] + C[2,2] - 2*C[1,2])
    C_vol_xz = (C[0,4] + C[1,4] + C[2,4]) / 3.0
    return dict(B=B, G_par=G_par, G_xy=G_xy, G_yz=G_yz,
                G_pure_xz=G_pure_xz, G_pure_xy=G_pure_xy, G_pure_yz=G_pure_yz,
                C_vol_xz=C_vol_xz)

if __name__ == '__main__':
    path = sys.argv[1]
    res = compute_tensor(path)
    print(f"N_r={res['N_r']} N_b={res['N_b']} dZ={res['dZ']:.6e} N_sss={res['N_sss']} "
          f"P={res['P']:.6e} mu_xz={-res['mu'][4]:.6f} c0={res['c0']:.6f} "
          f"res_np={res['res_np']:.2e} res_full={res['res_full']:.2e}")
    for name in ['C0', 'C_virt', 'C_np', 'C_pre', 'C_full']:
        m = extract_moduli(res[name])
        print(f"  {name:6s}: B={m['B']:+.6e} G_par={m['G_par']:+.6e} G_xy={m['G_xy']:+.6e} "
              f"G_yz={m['G_yz']:+.6e} G_pxz={m['G_pure_xz']:+.6e} C_vx={m['C_vol_xz']:+.6e}")
    # Eigenvalues of C_full, C_np, C_virt in orthonormal Kelvin basis (diag*1, offdiag*sqrt(2) -> wait: e_A = sqrt(2)*eps_ab)
    # In Kelvin basis: eps_K = (eps_xx, eps_yy, eps_zz, sqrt(2)eps_yz, sqrt(2)eps_xz, sqrt(2)eps_xy)
    # So C_K = D @ C @ D with D = diag(1, 1, 1, 1/sqrt(2), 1/sqrt(2), 1/sqrt(2))!
    D = np.diag([1, 1, 1, 1/np.sqrt(2), 1/np.sqrt(2), 1/np.sqrt(2)])
    for name in ['C_np', 'C_full', 'C_virt']:
        evals = np.linalg.eigvalsh(D @ res[name] @ D)
        print(f"  eig_Kelvin({name:6s}):", np.array2string(evals, precision=4, suppress_small=False))
    print("  C_cauchy_v:")
    for row in res['C_cauchy_v']:
        print("   ", " ".join(f"{x:+.7e}" for x in row))
