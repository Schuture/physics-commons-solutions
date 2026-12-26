#!/usr/bin/env python3
"""Exact 2D periodic dynamical matrix D(q) and phonon stability checker for KA2D crystals."""
import json, math, sys
import numpy as np

EPS = np.array([[1.0, 1.5, 0.75], [1.5, 0.5, 1.5], [0.75, 1.5, 0.75]], dtype=np.float64)
SIG = np.array([[1.0, 0.8, 0.9], [0.8, 0.88, 0.8], [0.9, 0.8, 0.94]], dtype=np.float64)
C0 = 0.04049023795
C2 = -0.00970155098
C4 = 0.00062012616
RCUT_FAC = 2.5

def dynamical_matrix(cell_ax_bx_by, types, s_frac, q_cart):
    """Exact 2N x 2N Hermitian dynamical matrix D(q) (mass m=1 for all species) summing all images."""
    ax, bx, by = map(float, cell_ax_bx_by)
    H = np.array([[ax, bx], [0.0, by]], dtype=np.float64)
    A = abs(ax * by)
    types = np.asarray(types, dtype=np.int64)
    s = np.asarray(s_frac, dtype=np.float64).reshape(-1, 2) % 1.0
    n = len(types)
    rc_max = RCUT_FAC * SIG.max()

    a1 = H[:, 0]; a2 = H[:, 1]
    h1 = A / np.linalg.norm(a2)
    h2 = A / np.linalg.norm(a1)
    n1max = int(math.ceil(rc_max / h1)) + 2
    n2max = int(math.ceil(rc_max / h2)) + 2
    n1s = np.arange(-n1max, n1max + 1)
    n2s = np.arange(-n2max, n2max + 1)
    G1, G2 = np.meshgrid(n1s, n2s, indexing='ij')
    G1 = G1.ravel(); G2 = G2.ravel()
    T = G1[:, None] * a1[None, :] + G2[:, None] * a2[None, :]
    r_pos = (H @ s.T).T
    q = np.asarray(q_cart, dtype=np.float64)

    D = np.zeros((2 * n, 2 * n), dtype=np.complex128)
    for i in range(n):
        ti = types[i]
        for j in range(n):
            tj = types[j]
            sg = SIG[ti, tj]; ep = EPS[ti, tj]; rc = RCUT_FAC * sg
            # Displacement R_j + T - R_i
            d = (r_pos[j] - r_pos[i])[None, :] + T
            r2 = d[:, 0]**2 + d[:, 1]**2
            if i == j:
                mask = (r2 > 1e-18) & (r2 < rc * rc)
            else:
                mask = (r2 < rc * rc)
            if not np.any(mask):
                continue
            dm = d[mask]
            r2m = r2[mask]
            x2 = r2m / (sg * sg)
            ix2 = 1.0 / x2
            ix6 = ix2**3
            ix12 = ix6**2
            # w = (1/r) dV/dr
            w = (4.0 * ep / (sg * sg)) * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2)
            # vpp = d^2V/dr^2
            vpp = (4.0 * ep / (sg * sg)) * (156.0 * ix12 * ix2 - 42.0 * ix6 * ix2 + 2.0 * C2 + 12.0 * C4 * x2)
            # Pair Hessian block Phi(d) = (vpp - w) * (d d^T)/r^2 + w * I
            coeff = (vpp - w) / r2m  # (K,)
            # Phases exp(i q . d) (standard Bloch phase using R_j + T - R_i)
            phases = np.exp(1j * (dm @ q))
            # Sum over images k
            p00 = coeff * dm[:, 0] * dm[:, 0] + w
            p01 = coeff * dm[:, 0] * dm[:, 1]
            p11 = coeff * dm[:, 1] * dm[:, 1] + w
            # Diagonal block i,i gets +sum Phi(d) (independent of q!)
            D[2*i,   2*i  ] += np.sum(p00)
            D[2*i,   2*i+1] += np.sum(p01)
            D[2*i+1, 2*i  ] += np.sum(p01)
            D[2*i+1, 2*i+1] += np.sum(p11)
            # Off-diagonal block i,j gets -sum Phi(d) exp(i q . d)
            D[2*i,   2*j  ] -= np.sum(p00 * phases)
            D[2*i,   2*j+1] -= np.sum(p01 * phases)
            D[2*i+1, 2*j  ] -= np.sum(p01 * phases)
            D[2*i+1, 2*j+1] -= np.sum(p11 * phases)
    # Enforce exact Hermiticity (rounding)
    D = 0.5 * (D + D.conj().T)
    return D

def check_phonon_stability(rec, nk=16):
    """Check dynamical matrix eigenvalues over an nk x nk Monkhorst-Pack-like BZ grid (plus Gamma)."""
    ax, bx, by = rec['cell']
    H = np.array([[ax, bx], [0.0, by]], dtype=np.float64)
    B = 2.0 * np.pi * np.linalg.inv(H).T  # columns are reciprocal basis b1, b2
    min_eig_nonzero = 1e99
    min_eig_gamma_ac = 1e99
    worst_q = None
    neg_count = 0
    total_q = 0
    for i1 in range(nk):
        for i2 in range(nk):
            u1 = (i1 + 0.0) / nk
            u2 = (i2 + 0.0) / nk
            if u1 > 0.5: u1 -= 1.0
            if u2 > 0.5: u2 -= 1.0
            q = u1 * B[:, 0] + u2 * B[:, 1]
            D = dynamical_matrix(rec['cell'], rec['types'], rec['s'], q)
            ev = np.linalg.eigvalsh(D)
            total_q += 1
            if i1 == 0 and i2 == 0:
                # Two acoustic translational modes at Gamma should be 0
                min_eig_gamma_ac = float(np.min(ev[:2]))
                e_check = ev[2:] if len(ev) > 2 else np.array([])
            else:
                e_check = ev
            if len(e_check) > 0:
                m = float(np.min(e_check))
                if m < min_eig_nonzero:
                    min_eig_nonzero = m
                    worst_q = [float(u1), float(u2)]
                if m < -1e-6:
                    neg_count += 1
    return {
        "nk": nk,
        "total_q": total_q,
        "gamma_min_2_modes": min_eig_gamma_ac,
        "min_eig_nonzero": min_eig_nonzero,
        "worst_q_frac": worst_q,
        "unstable_q_count": neg_count,
        "stable": (neg_count == 0 and abs(min_eig_gamma_ac) < 1e-6),
    }

def elastic_tensor_2d(rec, tol_zero=1e-9):
    """Exact analytical Born-Huang (affine + non-affine Schur complement) 2D Voigt elastic tensor
    of the enthalpy density h(eps) = E(F*H0, {F*r_i + u_i})/A0 + P0 * det(F) at P0 = P_int,
    using symmetric Voigt strain eps = (exx, eyy, gxy) with F = [[1+exx, gxy/2], [gxy/2, 1+eyy]]."""
    ax, bx, by = rec['cell']
    H = np.array([[ax, bx], [0.0, by]], dtype=np.float64)
    A0 = abs(ax * by)
    P0 = float(rec['P_int'])
    types = np.asarray(rec['types'], dtype=np.int64)
    s = np.asarray(rec['s'], dtype=np.float64).reshape(-1, 2) % 1.0
    n = len(types)
    rc_max = RCUT_FAC * SIG.max()

    a1 = H[:, 0]; a2 = H[:, 1]
    h1 = A0 / np.linalg.norm(a2)
    h2 = A0 / np.linalg.norm(a1)
    n1max = int(math.ceil(rc_max / h1)) + 2
    n2max = int(math.ceil(rc_max / h2)) + 2
    n1s = np.arange(-n1max, n1max + 1)
    n2s = np.arange(-n2max, n2max + 1)
    G1, G2 = np.meshgrid(n1s, n2s, indexing='ij')
    T = G1.ravel()[:, None] * a1[None, :] + G2.ravel()[:, None] * a2[None, :]
    r_pos = (H @ s.T).T

    C_aff = np.zeros((3, 3), dtype=np.float64)
    Xi = np.zeros((2 * n, 3), dtype=np.float64)
    D0 = np.zeros((2 * n, 2 * n), dtype=np.float64)
    for i in range(n):
        ti = types[i]
        for j in range(n):
            tj = types[j]
            sg = SIG[ti, tj]; ep = EPS[ti, tj]; rc = RCUT_FAC * sg
            d = (r_pos[j] - r_pos[i])[None, :] + T
            r2 = d[:, 0] ** 2 + d[:, 1] ** 2
            mask = (r2 > 1e-18) & (r2 < rc * rc) if i == j else (r2 < rc * rc)
            if not np.any(mask):
                continue
            dm = d[mask]; r2m = r2[mask]
            dx, dy = dm[:, 0], dm[:, 1]
            x2 = r2m / (sg * sg); ix2 = 1.0 / x2; ix6 = ix2 ** 3; ix12 = ix6 ** 2
            w = (4.0 * ep / (sg * sg)) * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2)
            vpp = (4.0 * ep / (sg * sg)) * (156.0 * ix12 * ix2 - 42.0 * ix6 * ix2 + 2.0 * C2 + 12.0 * C4 * x2)
            coeff = (vpp - w) / r2m
            p00 = coeff * dx * dx + w
            p01 = coeff * dx * dy
            p11 = coeff * dy * dy + w
            # D(0) blocks
            D0[2 * i, 2 * i] += np.sum(p00)
            D0[2 * i, 2 * i + 1] += np.sum(p01)
            D0[2 * i + 1, 2 * i] += np.sum(p01)
            D0[2 * i + 1, 2 * i + 1] += np.sum(p11)
            D0[2 * i, 2 * j] -= np.sum(p00)
            D0[2 * i, 2 * j + 1] -= np.sum(p01)
            D0[2 * i + 1, 2 * j] -= np.sum(p01)
            D0[2 * i + 1, 2 * j + 1] -= np.sum(p11)
            # J_0 = (dx, 0), J_1 = (0, dy), J_2 = 0.5*(dy, dx)
            J = [
                np.column_stack([dx, np.zeros_like(dx)]),
                np.column_stack([np.zeros_like(dx), dy]),
                0.5 * np.column_stack([dy, dx]),
            ]
            PJ = [np.column_stack([p00 * Jk[:, 0] + p01 * Jk[:, 1], p01 * Jk[:, 0] + p11 * Jk[:, 1]]) for Jk in J]
            for a_idx in range(3):
                # Xi_{i, a} = -sum_{j,T} Phi(d) J_a(d)
                Xi[2 * i, a_idx] -= np.sum(PJ[a_idx][:, 0])
                Xi[2 * i + 1, a_idx] -= np.sum(PJ[a_idx][:, 1])
                for b_idx in range(3):
                    C_aff[a_idx, b_idx] += 0.5 * np.sum(J[a_idx][:, 0] * PJ[b_idx][:, 0] + J[a_idx][:, 1] * PJ[b_idx][:, 1])

    C_aff /= A0
    # Add exact prestress term P0 * d^2(det F)/d(eps)^2 for F = [[1+exx, gxy/2], [gxy/2, 1+eyy]]
    C_aff[0, 1] += P0
    C_aff[1, 0] += P0
    C_aff[2, 2] -= 0.5 * P0

    # Non-affine relaxation via Moore-Penrose pseudoinverse of D(0) (dropping the 2 translational zero modes)
    D0 = 0.5 * (D0 + D0.T)
    if n > 1:
        ev, evec = np.linalg.eigh(D0)
        keep = ev > tol_zero
        inv_ev = np.where(keep, 1.0 / np.where(keep, ev, 1.0), 0.0)
        D0_pinv = (evec * inv_ev[None, :]) @ evec.T
        C_rel = C_aff - (Xi.T @ D0_pinv @ Xi) / A0
    else:
        C_rel = C_aff
    C_sym = 0.5 * (C_rel + C_rel.T)
    eigs = np.linalg.eigvalsh(C_sym)
    return {
        "C_voigt_enthalpy": C_sym.tolist(),
        "asym_err": float(np.max(np.abs(C_rel - C_rel.T))),
        "eigs": eigs.tolist(),
        "born_stable": bool(np.min(eigs) > 0),
    }

if __name__ == "__main__":
    path = sys.argv[1]
    nk = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    with open(path) as f:
        for idx, line in enumerate(f):
            if not line.strip(): continue
            r = json.loads(line)
            res = check_phonon_stability(r, nk=nk)
            print(f"#{idx} n={r['n']} comp={r['comp']} e/N={r['e_per_n']:.6f} P={r['P_int']:.4f} -> {res}")
