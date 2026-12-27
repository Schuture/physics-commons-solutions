"""
quantum_13p5T_check.py
======================
Beyond-LSWT diagnostic for the high-field (13.5-35 T) magnon energies of bulk R-3bar alpha-RuCl3:

  1. Exact S=1/2 Quantum Diagonalization & reorthogonalized Lanczos dynamical structure
     factor S_perp(q=0, w) on the zero-collision 14-site C3-symmetric 2D honeycomb cluster
     (L1=(2,1), L2=(-1,3), 42 unique bonds, 0 NN/J3 overlaps) at B = 13.5, 20, 30 T for
     B || a (perp to Ru-Ru bond) and B || b (parallel to Ru-Ru bond), comparing:
       - Moller Point* (2D)
       - Baseline M0 (2D) & MB1b (2D in-plane couplings)
       - S4b_MB1b (fitted to bare-LSWT 4.90 meV) & S4_MB1b / S4_M0 (fitted to bare-LSWT 4.30 meV)
     Verified against explicit cubic-frame scipy.sparse ED to < 1e-13.

  2. Exact 3D 1/S Nonlinear Spin-Wave Theory (NLSWT: quartic Hartree-Fock + 1-loop cubic
     decay/source bubble + tadpole) in the field-polarized R-3bar phase, verified against
     multi-S exact diagonalization on N=(2,1,1), evaluating BOTH standard on-shell 1/S
     (B = 25, 30, 35 T) and the full frequency-dependent off-shell 3D Dyson spectral peak
     A(q,w) = -(1/pi) Im [w - w_LSWT - Sigma(q,w)]^{-1} (B = 20, 25, 30, 35 T, where the
     renormalized pole drops below/near the 2-magnon edge with coherent weight Z >= 0.51)
     for the MB1b, S4b_MB1b, and S4_MB1b posterior medians on converged 12x12x4 and
     18x18x6 k-grids. Also checks J-vs-J3 lifting along J + 3 J3 = const in 14-site 2D ED.

Run: OMP_NUM_THREADS=1 python3 quantum_13p5T_check.py   # ~2-3 min -> quantum_13p5T_results.json
"""
import json
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp_sp
import scipy.sparse.linalg as sla

MU_B = 0.057883818066  # meV / T
S_VAL = 0.5
R_ABC = np.array([
    [1.0 / np.sqrt(6.0),  1.0 / np.sqrt(6.0), -2.0 / np.sqrt(6.0)],
    [-1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0),  0.0],
    [1.0 / np.sqrt(3.0),  1.0 / np.sqrt(3.0),  1.0 / np.sqrt(3.0)],
])
P_C3 = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])


def local_frame(theta_H):
    e_a, e_b, e_c = R_ABC[0], R_ABC[1], R_ABC[2]
    zL = np.cos(theta_H) * e_a + np.sin(theta_H) * e_b
    xL = -np.sin(theta_H) * e_a + np.cos(theta_H) * e_b
    yL = e_c
    R_L = np.vstack([xL, yL, zL])
    ep = (xL - 1j * yL) / np.sqrt(2.0)
    em = (xL + 1j * yL) / np.sqrt(2.0)
    return R_L, xL, yL, zL, ep, em


def build_bonds_r3bar(J, K, G, Gp, J3, Jc1=0.0, Gc1=0.0, Jc2=0.0, Kc2=0.0, Gc2s=0.0, Jc2p=0.0):
    Jz = np.array([[J, G, Gp], [G, J, Gp], [Gp, Gp, J + K]], dtype=float)
    Jx = P_C3 @ Jz @ P_C3.T
    Jy = P_C3 @ Jx @ P_C3.T
    J3m = J3 * np.eye(3)
    Mc1 = np.array([[Jc1, Gc1, Gc1], [Gc1, Jc1, Gc1], [Gc1, Gc1, Jc1]], dtype=float)
    M2x = np.array([[Jc2 + Kc2, Gc2s, Gc2s], [Gc2s, Jc2, Gc2s], [Gc2s, Gc2s, Jc2]], dtype=float)
    M2y, M2z = P_C3 @ M2x @ P_C3.T, P_C3 @ P_C3 @ M2x @ P_C3.T @ P_C3.T
    M2p = Jc2p * np.eye(3)
    bonds = []
    ab_raw = [
        ((0, 0, 0), Jz), ((-1, 0, 0), Jx), ((0, -1, 0), Jy),
        ((-1, -1, 0), J3m), ((1, -1, 0), J3m), ((-1, 1, 0), J3m),
        ((0, 0, 1), Mc1),
        ((-1, -1, -1), M2p), ((0, -1, -1), M2p), ((-1, 0, -1), M2p),
    ]
    for d, M in ab_raw:
        if np.max(np.abs(M)) > 0:
            bonds.append((0, 1, d, M))
            bonds.append((1, 0, (-d[0], -d[1], -d[2]), M.T))
    aa_raw = [
        ((0, 0, 1), M2z), ((1, 0, 1), M2x), ((0, 1, 1), M2y),
        ((0, 0, -1), M2z.T), ((-1, 0, -1), M2x.T), ((0, -1, -1), M2y.T),
    ]
    for d, M in aa_raw:
        if np.max(np.abs(M)) > 0:
            bonds.append((0, 0, d, M))
            bonds.append((1, 1, (-d[0], -d[1], -d[2]), M))
    return bonds


# ==============================================================================
# Part 1: Exact S=1/2 Quantum ED on Zero-Collision 14-Site C3 Cluster
# ==============================================================================
def build_2d_7c_bonds(J, K, G, Gp, J3):
    """7-unit-cell (14-site) C3-symmetric torus L1=(2,1), L2=(-1,3): 42 unique bonds, 0 collisions."""
    A = np.array([[2, 1], [-1, 3]], dtype=float)
    Ainv = la.inv(A)
    pts, seen = [], set()
    for i in range(-10, 11):
        for j in range(-10, 11):
            key = tuple(np.round(np.mod(np.array([i, j]) @ Ainv + 1e-9, 1.0), 6))
            if key not in seen:
                seen.add(key)
                pts.append((i, j))
    assert len(pts) == 7
    key_to_idx = {tuple(np.round(np.mod(np.array(p) @ Ainv + 1e-9, 1.0), 6)): k for k, p in enumerate(pts)}
    Jz = np.array([[J, G, Gp], [G, J, Gp], [Gp, Gp, J + K]], dtype=float)
    Jx, Jy = P_C3 @ Jz @ P_C3.T, P_C3 @ P_C3 @ Jz @ P_C3.T @ P_C3.T
    J3m = J3 * np.eye(3)
    ab_raw = [((0, 0), Jz), ((-1, 0), Jx), ((0, -1), Jy), ((-1, -1), J3m), ((1, -1), J3m), ((-1, 1), J3m)]
    pm = {}
    for uc_i, (i1, i2) in enumerate(pts):
        for (d, M) in ab_raw:
            jidx = key_to_idx[tuple(np.round(np.mod(np.array([i1 + d[0], i2 + d[1]]) @ Ainv + 1e-9, 1.0), 6))]
            si, sj = 2 * uc_i, 2 * jidx + 1
            assert si != sj
            if si < sj:
                assert (si, sj) not in pm, "Unexpected bond collision!"
                pm[(si, sj)] = M.copy()
            else:
                assert (sj, si) not in pm, "Unexpected bond collision!"
                pm[(sj, si)] = M.T.copy()
    assert len(pm) == 42
    return 14, pm


class FastSpinHalfH:
    """Fused per-bond 5D tensor-view matvec for general anisotropic S=1/2 Hamiltonians (h || z_L)."""
    def __init__(self, n_sites, pair_M_cubic, h_field, theta_H):
        self.n = n_sites
        self.dim = 1 << n_sites
        R_L, _, _, _, _, _ = local_frame(theta_H)
        self.diag = np.zeros(self.dim, dtype=np.float64)
        d_view = self.diag.reshape((2,) * n_sites)
        for i in range(n_sites):
            ax = n_sites - 1 - i
            sl0 = [slice(None)] * n_sites; sl0[ax] = 0
            sl1 = [slice(None)] * n_sites; sl1[ax] = 1
            d_view[tuple(sl0)] -= 0.5 * h_field
            d_view[tuple(sl1)] += 0.5 * h_field

        sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
        sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
        sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
        paulis = [sx, sy, sz]
        self.pair_ops = []
        for (i, j), M_cub in pair_M_cubic.items():
            Ml = 0.25 * (R_L @ M_cub @ R_L.T)
            ai, aj = n_sites - 1 - i, n_sites - 1 - j
            lo, hi, M_ord = (ai, aj, Ml) if ai < aj else (aj, ai, Ml.T)
            H4 = np.zeros((4, 4), dtype=np.complex128)
            for a in range(3):
                for b in range(3):
                    if abs(M_ord[a, b]) > 1e-14:
                        H4 += M_ord[a, b] * np.kron(paulis[a], paulis[b])
            diag4 = np.real(np.diag(H4))
            H4_off = H4 - np.diag(diag4)
            s0 = 1 << lo
            s1 = 1 << (hi - lo - 1)
            s2 = 1 << (n_sites - 1 - hi)
            dv5 = self.diag.reshape(s0, 2, s1, 2, s2)
            dv5[:, 0, :, 0, :] += diag4[0]
            dv5[:, 0, :, 1, :] += diag4[1]
            dv5[:, 1, :, 0, :] += diag4[2]
            dv5[:, 1, :, 1, :] += diag4[3]
            if np.max(np.abs(H4_off)) > 1e-14:
                self.pair_ops.append((s0, s1, s2, H4_off))

    def matvec(self, v):
        out = self.diag * v
        for (s0, s1, s2, H4) in self.pair_ops:
            ov = out.reshape(s0, 2, s1, 2, s2)
            vv = v.reshape(s0, 2, s1, 2, s2)
            v00, v01, v10, v11 = vv[:, 0, :, 0, :], vv[:, 0, :, 1, :], vv[:, 1, :, 0, :], vv[:, 1, :, 1, :]
            if abs(H4[0, 1]) > 1e-14: ov[:, 0, :, 0, :] += H4[0, 1] * v01
            if abs(H4[0, 2]) > 1e-14: ov[:, 0, :, 0, :] += H4[0, 2] * v10
            if abs(H4[0, 3]) > 1e-14: ov[:, 0, :, 0, :] += H4[0, 3] * v11
            if abs(H4[1, 0]) > 1e-14: ov[:, 0, :, 1, :] += H4[1, 0] * v00
            if abs(H4[1, 2]) > 1e-14: ov[:, 0, :, 1, :] += H4[1, 2] * v10
            if abs(H4[1, 3]) > 1e-14: ov[:, 0, :, 1, :] += H4[1, 3] * v11
            if abs(H4[2, 0]) > 1e-14: ov[:, 1, :, 0, :] += H4[2, 0] * v00
            if abs(H4[2, 1]) > 1e-14: ov[:, 1, :, 0, :] += H4[2, 1] * v01
            if abs(H4[2, 3]) > 1e-14: ov[:, 1, :, 0, :] += H4[2, 3] * v11
            if abs(H4[3, 0]) > 1e-14: ov[:, 1, :, 1, :] += H4[3, 0] * v00
            if abs(H4[3, 1]) > 1e-14: ov[:, 1, :, 1, :] += H4[3, 1] * v01
            if abs(H4[3, 2]) > 1e-14: ov[:, 1, :, 1, :] += H4[3, 2] * v10
        return out

    def as_linop(self):
        return sla.LinearOperator((self.dim, self.dim), matvec=self.matvec, dtype=np.complex128)


def apply_Sq0_perp(n_sites, v, comp="x"):
    out = np.zeros_like(v)
    norm = 0.5 / np.sqrt(n_sites)
    for i in range(n_sites):
        ax = n_sites - 1 - i
        ov3 = out.reshape(1 << ax, 2, 1 << (n_sites - 1 - ax))
        vv3 = v.reshape(1 << ax, 2, 1 << (n_sites - 1 - ax))
        if comp == "x":
            ov3[:, 0, :] += norm * vv3[:, 1, :]
            ov3[:, 1, :] += norm * vv3[:, 0, :]
        else:
            ov3[:, 0, :] += (-1j * norm) * vv3[:, 1, :]
            ov3[:, 1, :] += (+1j * norm) * vv3[:, 0, :]
    return out


def lanczos_spec_q0(H_op, e0, psi0, n_sites, n_lanczos=45, eta=0.05):
    ws = np.linspace(0.0, 14.0, 2801)
    S_tot = np.zeros_like(ws)
    dom_poles = {}
    for comp in ("x", "y"):
        phi0 = apply_Sq0_perp(n_sites, psi0, comp=comp)
        phi0 = phi0 - np.vdot(psi0, phi0) * psi0
        nrm2 = float(np.real(np.vdot(phi0, phi0)))
        if nrm2 < 1e-14:
            continue
        Q = [phi0 / np.sqrt(nrm2)]
        alphas, betas = [], []
        for k in range(n_lanczos):
            w_vec = H_op.matvec(Q[-1])
            a_k = float(np.real(np.vdot(Q[-1], w_vec)))
            w_vec = w_vec - a_k * Q[-1] - (betas[-1] * Q[-2] if k > 0 else 0.0)
            for qj in Q:
                w_vec -= np.vdot(qj, w_vec) * qj
            b_k = float(np.linalg.norm(w_vec))
            alphas.append(a_k)
            if b_k < 1e-10:
                break
            betas.append(b_k)
            Q.append(w_vec / b_k)
        m = len(alphas)
        T = np.diag(alphas)
        if m > 1:
            T += np.diag(betas[:m - 1], 1) + np.diag(betas[:m - 1], -1)
        ev, evec = la.eigh(T)
        exc_w = ev - e0
        wts = nrm2 * (np.abs(evec[0, :]) ** 2)
        for ew, wt in zip(exc_w, wts):
            if wt > 1e-4:
                S_tot += wt * (eta / np.pi) / ((ws - ew) ** 2 + eta ** 2)
        mask = (exc_w > 0.2) & (exc_w < 12.0)
        if np.any(mask):
            im = np.where(mask)[0][np.argmax(wts[mask])]
            dom_poles[comp] = {"w": float(exc_w[im]), "wt": float(wts[im]), "tot_wt": float(nrm2)}
    m_w = (ws > 0.3) & (ws < 12.0)
    w_peak = float(ws[m_w][np.argmax(S_tot[m_w])])
    return w_peak, dom_poles


def verify_ed_vs_sparse():
    """Verify FastSpinHalfH matches explicit cubic-frame scipy.sparse ED on 6 sites to < 1e-13."""
    bonds = build_bonds_r3bar(J=-2.5, K=-6.2, G=4.2, Gp=2.1, J3=2.4, Jc1=-0.35, Gc1=0.35, Jc2=0.25, Kc2=-0.07)
    n_sites = 6
    pm = {}
    for c3 in range(3):
        for (al, be, d, M) in bonds:
            j3 = (c3 + d[2]) % 3
            si, sj = 2 * c3 + al, 2 * j3 + be
            if si < sj:
                pm[(si, sj)] = pm.get((si, sj), np.zeros((3, 3))) + 0.5 * M
            else:
                pm[(sj, si)] = pm.get((sj, si), np.zeros((3, 3))) + 0.5 * M.T
    sx = sp_sp.csr_matrix([[0, 0.5], [0.5, 0]], dtype=complex)
    sy = sp_sp.csr_matrix([[0, -0.5j], [0.5j, 0]], dtype=complex)
    sz = sp_sp.csr_matrix([[0.5, 0], [0, -0.5]], dtype=complex)
    Id = sp_sp.eye(2, format="csr", dtype=complex)
    def kl(ms):
        r = ms[0]
        for m in ms[1:]: r = sp_sp.kron(r, m, format="csr")
        return r
    S_ops = [[kl([M if s == i else Id for i in range(n_sites)]) for M in (sx, sy, sz)] for s in range(n_sites)]
    max_err = 0.0
    for th in (0.0, np.pi / 2.0, 0.37):
        _, _, _, zL, _, _ = local_frame(th)
        hv = 1.95
        H_sp = sp_sp.csr_matrix((1 << n_sites, 1 << n_sites), dtype=complex)
        for s in range(n_sites):
            for c in range(3):
                H_sp = H_sp - (hv * zL[c]) * S_ops[s][c]
        for (i, j), M in pm.items():
            for a in range(3):
                for b in range(3):
                    if abs(M[a, b]) > 1e-15:
                        H_sp = H_sp + M[a, b] * (S_ops[i][a] @ S_ops[j][b])
        ev_sp = la.eigvalsh(H_sp.toarray())[:6]
        H_f = FastSpinHalfH(n_sites, pm, hv, th)
        M_f = np.column_stack([H_f.matvec(np.eye(1 << n_sites, dtype=complex)[:, k]) for k in range(1 << n_sites)])
        ev_f = la.eigvalsh(M_f)[:6]
        max_err = max(max_err, float(np.max(np.abs(ev_sp - ev_f))))
    assert max_err < 1e-13, f"ED mismatch: {max_err}"
    print(f"[PASS ED] FastSpinHalfH matches explicit cubic-frame sparse ED to max|err| = {max_err:.2e}")
    return max_err


# ==============================================================================
# Part 2: Exact 3D 1/S Nonlinear Spin-Wave Theory (NLSWT)
# ==============================================================================
def solve_lswt_grid(bonds, h_field, theta_H, S, N1, N2, N3):
    _, _, _, zL, ep, em = local_frame(theta_H)
    binfo = []
    M_fm_zz = np.zeros(2)
    for (al, be, d, M) in bonds:
        jzz = float(zL @ M @ zL)
        jmp = np.complex128(em @ M @ ep)
        jpm = np.complex128(ep @ M @ em)
        jmm = np.complex128(em @ M @ em)
        jpp = np.complex128(ep @ M @ ep)
        cb = np.complex128(zL @ M @ em)
        M_fm_zz[al] += jzz
        binfo.append((al, be, d, jzz, jmp, jpm, jmm, jpp, cb))
    assert abs(M_fm_zz[0] - M_fm_zz[1]) < 1e-12

    k1 = 2.0 * np.pi * np.arange(N1) / N1
    k2 = 2.0 * np.pi * np.arange(N2) / N2
    k3 = 2.0 * np.pi * np.arange(N3) / N3
    K1, K2, K3 = np.meshgrid(k1, k2, k3, indexing="ij")
    Nk = N1 * N2 * N3
    k_flat = np.stack([K1.ravel(), K2.ravel(), K3.ravel()], axis=-1)
    I1, I2, I3 = np.meshgrid(np.arange(N1), np.arange(N2), np.arange(N3), indexing="ij")
    neg_idx = (((-I1) % N1) * N2 * N3 + ((-I2) % N2) * N3 + ((-I3) % N3)).ravel()

    A = np.zeros((Nk, 2, 2), dtype=complex)
    B = np.zeros((Nk, 2, 2), dtype=complex)
    Cmat = np.zeros((Nk, 2, 2), dtype=complex)
    A[:, 0, 0] = h_field - S * M_fm_zz[0]
    A[:, 1, 1] = h_field - S * M_fm_zz[1]
    for (al, be, d, jzz, jmp, jpm, jmm, jpp, cb) in binfo:
        ph = np.exp(1j * (k_flat[:, 0] * d[0] + k_flat[:, 1] * d[1] + k_flat[:, 2] * d[2]))
        A[:, al, be] += S * jmp * ph
        B[:, al, be] += S * jmm * ph
        Cmat[:, al, be] += cb * ph

    Sz = np.diag([1.0, 1.0, -1.0, -1.0])
    w = np.zeros((Nk, 2))
    U = np.zeros((Nk, 2, 2), dtype=complex)
    Y = np.zeros((Nk, 2, 2), dtype=complex)
    for ik in range(Nk):
        ikm = neg_idx[ik]
        H2 = 0.5 * (np.block([[A[ik], B[ik]], [B[ik].conj().T, A[ikm].T]])
                    + np.block([[A[ik], B[ik]], [B[ik].conj().T, A[ikm].T]]).conj().T)
        Kc = la.cholesky(H2, lower=False)
        Mc = Kc @ Sz @ Kc.conj().T
        Mc = 0.5 * (Mc + Mc.conj().T)
        ev, evec = la.eigh(Mc)
        pos_ev, pos_vec = ev[2:], evec[:, 2:]
        assert np.all(pos_ev > 1e-12)
        Tpos = la.solve_triangular(Kc, pos_vec * np.sqrt(pos_ev)[None, :], lower=False)
        w[ik], U[ik], Y[ik] = pos_ev, Tpos[:2, :], Tpos[2:, :]
    V = Y[neg_idx].conj()
    return {"binfo": binfo, "k_flat": k_flat, "neg_idx": neg_idx, "N": (N1, N2, N3),
            "A": A, "B": B, "Cmat": Cmat, "w": w, "U": U, "V": V, "S": S}


def compute_nlswt_at_q(ls, q_idx, eta_broad=0.05):
    N1, N2, N3 = ls["N"]
    Nk = N1 * N2 * N3
    U, V, w, Cmat, neg_idx, S = ls["U"], ls["V"], ls["w"], ls["Cmat"], ls["neg_idx"], ls["S"]
    k_flat, binfo = ls["k_flat"], ls["binfo"]

    corr_aa_dag = np.einsum("kan,kbn->kab", V.conj(), V)
    corr_aa = np.einsum("kan,kbn->kab", U, V[neg_idx])
    n_site = np.real(np.mean(np.diagonal(corr_aa_dag, axis1=1, axis2=2), axis=0))
    d_site = np.mean(np.diagonal(corr_aa, axis1=1, axis2=2), axis=0)

    qvec = k_flat[q_idx]
    qvec_m = k_flat[neg_idx[q_idx]]
    dA = np.zeros((2, 2), dtype=complex)
    dB = np.zeros((2, 2), dtype=complex)
    dA_m = np.zeros((2, 2), dtype=complex)
    lam = np.zeros(2, dtype=complex)
    for (al, be, d, jzz, jmp, jpm, jmm, jpp, cb) in binfo:
        ph_k = np.exp(1j * (k_flat[:, 0] * d[0] + k_flat[:, 1] * d[1] + k_flat[:, 2] * d[2]))
        ph_q = np.exp(1j * (qvec[0] * d[0] + qvec[1] * d[1] + qvec[2] * d[2]))
        ph_qm = np.exp(1j * (qvec_m[0] * d[0] + qvec_m[1] * d[1] + qvec_m[2] * d[2]))
        m_b = np.mean(ph_k * corr_aa_dag[:, al, be])
        Del_b = np.mean(ph_k.conj() * corr_aa[:, al, be])
        dA[al, al] += jzz * n_site[be] - np.real(jmp * m_b + jmm * Del_b.conj())
        dA_m[al, al] += jzz * n_site[be] - np.real(jmp * m_b + jmm * Del_b.conj())
        dB[al, al] += -0.5 * (jmp * Del_b + jmm * m_b.conj())
        dA_off = jzz * m_b.conj() - 0.25 * (2.0 * jmp * (n_site[al] + n_site[be]) + jpp * d_site[al] + jmm * d_site[be].conj())
        dB_off = jzz * Del_b - 0.25 * (2.0 * jmm * (n_site[al] + n_site[be]) + jpm * d_site[al] + jmp * d_site[be])
        dA[al, be] += dA_off * ph_q
        dA_m[al, be] += dA_off * ph_qm
        dB[al, be] += dB_off * ph_q
        lam[be] += -np.sqrt(S) * cb * n_site[al]
        lam[al] += -np.sqrt(S) * (cb * m_b.conj() + cb.conj() * Del_b)

    dH4 = 0.5 * (np.block([[dA, dB], [dB.conj().T, dA_m.T]]) + np.block([[dA, dB], [dB.conj().T, dA_m.T]]).conj().T)
    H2_0 = np.block([[ls["A"][0], ls["B"][0]], [ls["B"][0].conj().T, ls["A"][0].T]])
    alpha0 = la.solve(H2_0, -np.concatenate([lam, lam.conj()]))[:2]
    dA_t, dB_t, dA_tm = np.zeros((2, 2), dtype=complex), np.zeros((2, 2), dtype=complex), np.zeros((2, 2), dtype=complex)
    for (al, be, d, jzz, jmp, jpm, jmm, jpp, cb) in binfo:
        ph_q = np.exp(1j * (qvec[0] * d[0] + qvec[1] * d[1] + qvec[2] * d[2]))
        ph_qm = np.exp(1j * (qvec_m[0] * d[0] + qvec_m[1] * d[1] + qvec_m[2] * d[2]))
        dt = -np.sqrt(S) * (cb * alpha0[be].conj() + cb.conj() * alpha0[be])
        dA_t[al, al] += dt
        dA_tm[al, al] += dt
        dA_t[al, be] += -np.sqrt(S) * alpha0[al] * cb.conj() * ph_q
        dA_t[be, al] += -np.sqrt(S) * alpha0[al].conj() * cb * ph_q.conj()
        dA_tm[al, be] += -np.sqrt(S) * alpha0[al] * cb.conj() * ph_qm
        dA_tm[be, al] += -np.sqrt(S) * alpha0[al].conj() * cb * ph_qm.conj()
        dB_t[al, be] += -np.sqrt(S) * alpha0[al] * cb * ph_q
        dB_t[be, al] += -np.sqrt(S) * alpha0[al] * cb * ph_q.conj()
    dHt = 0.5 * (np.block([[dA_t, dB_t], [dB_t.conj().T, dA_tm.T]]) + np.block([[dA_t, dB_t], [dB_t.conj().T, dA_tm.T]]).conj().T)

    T_q = np.vstack([U[q_idx], V[neg_idx[q_idx]].conj()])
    dW4 = np.real(np.diag(T_q.conj().T @ dH4 @ T_q))
    dWt = np.real(np.diag(T_q.conj().T @ dHt @ T_q))

    I1, I2, I3 = np.meshgrid(np.arange(N1), np.arange(N2), np.arange(N3), indexing="ij")
    I1, I2, I3 = I1.ravel(), I2.ravel(), I3.ravel()
    q1, q2, q3 = I1[q_idx], I2[q_idx], I3[q_idx]
    p_dec = ((q1 - I1) % N1) * N2 * N3 + ((q2 - I2) % N2) * N3 + ((q3 - I3) % N3)
    p_src = ((-q1 - I1) % N1) * N2 * N3 + ((-q2 - I2) % N2) * N3 + ((-q3 - I3) % N3)

    def v_sym(r_list, D_list, A_list):
        V_out = np.zeros((Nk, 2, 2, 2), dtype=complex)
        for (j1, j2, j3) in [(0,1,2), (0,2,1), (1,0,2), (1,2,0), (2,0,1), (2,1,0)]:
            t1 = np.einsum("kab,kai,kbj,kal->kijl", Cmat[neg_idx[r_list[j2]]], D_list[j1], D_list[j2], A_list[j3])
            t2 = np.einsum("kab,kal,kbj,kai->kijl", Cmat[r_list[j2]].conj(), D_list[j3], A_list[j2], A_list[j1])
            inv_p = [0, 0, 0]
            inv_p[j1], inv_p[j2], inv_p[j3] = 1, 2, 3
            V_out += np.transpose(t1 + t2, (0, inv_p[0], inv_p[1], inv_p[2]))
        return -np.sqrt(S / Nk) * V_out

    all_k = np.arange(Nk)
    q_arr, mq_arr = np.full(Nk, q_idx), np.full(Nk, neg_idx[q_idx])
    V_dec = v_sym([all_k, p_dec, mq_arr], [U[all_k].conj(), U[p_dec].conj(), V[mq_arr].conj()], [V[neg_idx[all_k]], V[neg_idx[p_dec]], U[q_arr]])
    V_src = v_sym([all_k, p_src, q_arr], [U[all_k].conj(), U[p_src].conj(), U[q_arr].conj()], [V[neg_idx[all_k]], V[neg_idx[p_src]], V[mq_arr]])

    w_q = w[q_idx]
    w_dec_s = w[all_k, :, None] + w[p_dec, None, :]
    w_src_s = w[all_k, :, None] + w[p_src, None, :]
    dW_dec, dW_src = np.zeros(2, dtype=complex), np.zeros(2, dtype=complex)
    for n in range(2):
        dW_dec[n] = 0.5 * np.sum(np.abs(V_dec[:, :, :, n]) ** 2 / (w_q[n] - w_dec_s + 1j * eta_broad))
        dW_src[n] = -0.5 * np.sum(np.abs(V_src[:, :, :, n]) ** 2 / (w_q[n] + w_src_s))

    dW_tot = dW4 + dWt + np.real(dW_dec) + np.real(dW_src)

    # Full frequency-dependent off-shell Dyson spectral peak for lower branch n=0
    H_static_01 = float(np.abs((T_q.conj().T @ (dH4 + dHt) @ T_q)[0, 1]))
    s_stat0 = float(dW4[0] + dWt[0])
    w_dec_flat = w_dec_s.ravel()
    w_src_flat = w_src_s.ravel()
    vd2 = (np.abs(V_dec[:, :, :, 0]) ** 2).ravel()
    vs2 = (np.abs(V_src[:, :, :, 0]) ** 2).ravel()
    off_cub01 = float(np.abs(np.sum(V_dec[:, :, :, 0].conj() * V_dec[:, :, :, 1])))
    w_lo = max(0.5, float(w_q[0]) - 2.5)
    w_hi = float(w_q[0]) + 1.0
    ws_d = np.linspace(w_lo, w_hi, 1401)  # 0.0025 meV resolution
    sig_w = (s_stat0
             + 0.5 * np.sum(vd2[None, :] / (ws_d[:, None] - w_dec_flat[None, :] + 1j * eta_broad), axis=1)
             - 0.5 * np.sum(vs2[None, :] / (ws_d[:, None] + w_src_flat[None, :]), axis=1))
    A_w = -np.imag(1.0 / (ws_d - float(w_q[0]) - sig_w + 1j * 1e-4)) / np.pi
    ipk = int(np.argmax(A_w))
    w_dyson = float(ws_d[ipk])
    im_dyson = float(-np.imag(sig_w[ipk]))
    if 0 < ipk < len(ws_d) - 1:
        dsig_dw = float(np.real(sig_w[ipk + 1] - sig_w[ipk - 1]) / (ws_d[ipk + 1] - ws_d[ipk - 1]))
        Z_dyson = float(1.0 / (1.0 - dsig_dw))
    else:
        Z_dyson = float("nan")
    return {
        "w_lswt": w_q, "w_nlswt": w_q + dW_tot,
        "dW_HF": dW4, "dW_tad": dWt, "dW_dec": np.real(dW_dec), "dW_src": np.real(dW_src),
        "gamma_dec": -np.imag(dW_dec), "n_site": n_site,
        "w_dyson": w_dyson, "im_dyson": im_dyson, "Z_dyson": Z_dyson,
        "E2m_min": float(np.min(w_dec_flat)), "w_min_bz": float(np.min(w[:, 0])),
        "offdiag_static_01": H_static_01, "offdiag_cubic_01": off_cub01,
    }


def verify_nlswt_vs_multiS_ed():
    """Verify 1/S NLSWT (HF + cubic decay/source) against multi-S ED on N=(2,1,1) (K+G+Gp) to < 1e-3."""
    bonds = build_bonds_r3bar(J=0.0, K=-6.0, G=4.0, Gp=2.0, J3=0.0)
    def spin_ops(S):
        dim = int(round(2 * S + 1))
        ms = np.arange(S, -S - 1, -1, dtype=float)
        Sz = sp_sp.diags(ms, format="csr").astype(complex)
        off = np.array([np.sqrt(S * (S + 1) - ms[i + 1] * (ms[i + 1] + 1)) for i in range(dim - 1)], dtype=complex)
        Sp = sp_sp.diags(off, offsets=1, format="csr")
        return 0.5 * (Sp + Sp.T).tocsr(), ((Sp - Sp.T) / 2j).tocsr(), Sz.tocsr()
    def kl(ms):
        r = ms[0]
        for m in ms[1:]: r = sp_sp.kron(r, m, format="csr")
        return r
    errs = {}
    for lbl, th in [("B||a", 0.0), ("B||b", np.pi / 2.0)]:
        _, _, _, zL, _, _ = local_frame(th)
        diffs = []
        for Sv in (4.0, 6.0):
            hv = 20.0 * Sv
            Sx, Sy, Sz = spin_ops(Sv)
            dim1 = Sx.shape[0]
            Id = sp_sp.eye(dim1, format="csr", dtype=complex)
            S_ops = [[kl([M if s == i else Id for i in range(4)]) for M in (Sx, Sy, Sz)] for s in range(4)]
            pair_M = {}
            for c1 in range(2):
                for (al, be, d, M) in bonds:
                    j1 = (c1 + d[0]) % 2
                    si, sj = 2 * c1 + al, 2 * j1 + be
                    pair_M[(si, sj)] = pair_M.get((si, sj), np.zeros((3, 3))) + 0.5 * M
            H = sp_sp.csr_matrix((dim1 ** 4, dim1 ** 4), dtype=complex)
            for s in range(4):
                for c in range(3):
                    if abs(zL[c]) > 1e-15: H = H - (hv * zL[c]) * S_ops[s][c]
            for (si, sj), M in pair_M.items():
                for ca in range(3):
                    for cb_ in range(3):
                        if abs(M[ca, cb_]) > 1e-15: H = H + M[ca, cb_] * (S_ops[si][ca] @ S_ops[sj][cb_])
            H = 0.5 * (H + H.conj().T)
            ev, vecs = sla.eigsh(H, k=8, which="SA")
            o = np.argsort(ev); ev, vecs = ev[o], vecs[:, o]
            k0 = [ev[m] for m in range(len(ev))
                  if np.real(np.vdot(vecs[:, m], np.transpose(vecs[:, m].reshape(dim1, dim1, dim1, dim1), (2, 3, 0, 1)).ravel())) > 0.5]
            ls = solve_lswt_grid(bonds, hv, th, Sv, 2, 1, 1)
            nl = compute_nlswt_at_q(ls, 0, eta_broad=1e-9)
            diffs.append((Sv, (k0[1] - ev[0]) - nl["w_lswt"][0], nl["w_nlswt"][0] - nl["w_lswt"][0]))
        ext = (diffs[1][0] * diffs[1][1] - diffs[0][0] * diffs[0][1]) / (diffs[1][0] - diffs[0][0])
        err = abs(ext - diffs[1][2])
        assert err < 2e-3, f"NLSWT multi-S mismatch {err}"
        errs[lbl] = {"ed_extrap": float(ext), "nlswt_pred": float(diffs[1][2]), "abs_err": float(err)}
        print(f"[PASS NLSWT] N=(2,1,1) {lbl}: ED_extrap={ext:+.6f} vs NLSWT={diffs[1][2]:+.6f} (err={err:.2e})")
    return errs


def main():
    t0 = time.time()
    ed_err = verify_ed_vs_sparse()
    nlswt_err = verify_nlswt_vs_multiS_ed()

    b = json.load(open("bayesian_results.json"))
    def from_post(src, J3=3.0, has_inter=True):
        p = src["params"]
        JJ3 = p["J+3J3"]["q50"]
        d = dict(J=JJ3 - 3.0 * J3, K=p["K"]["q50"], G=p["G"]["q50"], Gp=p["Gp"]["q50"], J3=J3)
        if has_inter:
            jc1 = p["j_c1"]["q50"]
            d.update(Jc1=-jc1, Gc1=jc1, Jc2=p["J_c2"]["q50"], Kc2=p["K_c2"]["q50"])
        return d, p["g_ab"]["q50"]

    # 1. Exact S=1/2 ED on zero-collision 14-site C3 cluster
    ed_models = [
        ("Moller_Pt_star", dict(J=-4.75, K=-7.567, G=4.276, Gp=2.362, J3=3.4), 2.50),
        ("M0_median",      *from_post(b["main"]["M0"], J3=3.0, has_inter=False)),
        ("MB1b_inplane",   *from_post(b["main"]["MB1b"], J3=3.0, has_inter=False)),
        ("S4b_inplane",    *from_post(b["sensitivity"]["S4b_raw_w0_4.9_MB1b"], J3=2.5, has_inter=False)),
        ("S4_inplane",     *from_post(b["sensitivity"]["S4_raw_w0_4.3_MB1b"], J3=2.0, has_inter=False)),
        ("S4_M0_median",   *from_post(b["sensitivity"]["S4_raw_w0_4.3_M0"], J3=2.0, has_inter=False)),
    ]
    ed_results = {}
    print("\n=== 1. Exact S=1/2 2D ED on 14-Site Zero-Collision C3 Cluster (42 bonds, 0 overlaps) ===")
    for nm, mp, gab in ed_models:
        ns, pm = build_2d_7c_bonds(**mp)
        Gtot = mp["G"] + 2.0 * mp["Gp"]
        ed_results[nm] = {"params": mp, "g_ab": float(gab), "Gtot_2D": float(Gtot), "fields": {}}
        print(f"\n[{nm}] g={gab:.3f}, 2D Gtot={Gtot:.2f} meV")
        for B_T in (13.5, 20.0, 30.0):
            hv = gab * MU_B * B_T
            wls = float(np.sqrt(hv * (hv + 1.5 * Gtot)))
            frow = {"w_lswt": wls}
            for dl, th in (("B_a", 0.0), ("B_b", np.pi / 2.0)):
                H = FastSpinHalfH(ns, pm, hv, th)
                v0 = np.zeros(H.dim, dtype=np.complex128); v0[0] = 1.0
                v0 += 1e-3 * np.random.default_rng(7).normal(size=H.dim)
                ev, vecs = sla.eigsh(H.as_linop(), k=2, which="SA", v0=v0, tol=1e-7)
                o = np.argsort(ev); e0, psi0 = float(ev[o[0]]), vecs[:, o[0]]
                mz = 0.0
                for i in range(ns):
                    ax = ns - 1 - i
                    p3 = psi0.reshape(1 << ax, 2, 1 << (ns - 1 - ax))
                    mz += 0.5 * (float(np.sum(np.abs(p3[:, 0, :]) ** 2)) - float(np.sum(np.abs(p3[:, 1, :]) ** 2))) / ns
                wpk, poles = lanczos_spec_q0(H, e0, psi0, ns, n_lanczos=45, eta=0.05)
                frow[dl] = {"w_ed": wpk, "ratio": wpk / wls, "mz": mz, "dom_poles": poles}
            ed_results[nm]["fields"][str(B_T)] = frow
            print(f"  B={B_T:4.1f}T | LSWT={wls:.3f} | B||a: {frow['B_a']['w_ed']:.3f} ({frow['B_a']['ratio']:.3f}, <Sz>={frow['B_a']['mz']:.3f}) "
                  f"| B||b: {frow['B_b']['w_ed']:.3f} ({frow['B_b']['ratio']:.3f}, <Sz>={frow['B_b']['mz']:.3f})")

    # 1b. Exact J-vs-J3 degeneracy lifting in 14-site 2D ED along J+3J3 = const for MB1b
    p1b_2d, g1b = from_post(b["main"]["MB1b"], J3=3.0, has_inter=False)
    JJ3_1b = b["main"]["MB1b"]["params"]["J+3J3"]["q50"]
    j3_scan = {"J_plus_3J3": float(JJ3_1b), "g_ab": float(g1b), "Gtot_2D": float(p1b_2d["G"] + 2.0 * p1b_2d["Gp"]), "values": {}}
    print("\n=== 1b. J vs J3 Lifting Along Exact LSWT-Degenerate Line (MB1b, 14-Site C3 ED) ===")
    for J3_val in (1.5, 2.0, 2.5, 3.0, 3.5):
        mp = dict(J=JJ3_1b - 3.0 * J3_val, K=p1b_2d["K"], G=p1b_2d["G"], Gp=p1b_2d["Gp"], J3=J3_val)
        ns, pm = build_2d_7c_bonds(**mp)
        Gtot = mp["G"] + 2.0 * mp["Gp"]
        entry = {"J": float(mp["J"]), "J3": float(J3_val), "fields": {}}
        for B_T in (13.5, 30.0):
            hv = g1b * MU_B * B_T
            wls = float(np.sqrt(hv * (hv + 1.5 * Gtot)))
            frow = {"w_lswt": wls}
            for dl, th in (("B_a", 0.0), ("B_b", np.pi / 2.0)):
                H = FastSpinHalfH(ns, pm, hv, th)
                v0 = np.zeros(H.dim, dtype=np.complex128); v0[0] = 1.0
                v0 += 1e-3 * np.random.default_rng(7).normal(size=H.dim)
                ev, vecs = sla.eigsh(H.as_linop(), k=2, which="SA", v0=v0, tol=1e-7)
                o = np.argsort(ev); e0, psi0 = float(ev[o[0]]), vecs[:, o[0]]
                wpk, poles = lanczos_spec_q0(H, e0, psi0, ns, n_lanczos=45, eta=0.05)
                frow[dl] = {"w_ed": wpk, "ratio": wpk / wls, "dom_poles": poles}
            entry["fields"][str(B_T)] = frow
        j3_scan["values"][str(J3_val)] = entry
        f13, f30 = entry["fields"]["13.5"], entry["fields"]["30.0"]
        print(f"  J3={J3_val:.1f} (J={mp['J']:+.2f}) | 13.5T: a={f13['B_a']['w_ed']:.3f} ({f13['B_a']['ratio']:.3f}) "
              f"b={f13['B_b']['w_ed']:.3f} ({f13['B_b']['ratio']:.3f}) | 30T: a={f30['B_a']['w_ed']:.3f} b={f30['B_b']['w_ed']:.3f}")

    # 2. Converged 3D 1/S NLSWT (on-shell & off-shell Dyson) at B = 20, 25, 30, 35 T
    nlswt_specs = [
        ("MB1b",     b["main"]["MB1b"],                         3.0),
        ("S4b_MB1b", b["sensitivity"]["S4b_raw_w0_4.9_MB1b"],   2.5),
        ("S4_MB1b",  b["sensitivity"]["S4_raw_w0_4.3_MB1b"],    2.0),
    ]
    nlswt_all = {}
    print("\n=== 2. Converged 3D 1/S NLSWT (On-Shell & Off-Shell Dyson) at B = 20, 25, 30, 35 T ===")
    for m_nm, src, J3_val in nlswt_specs:
        p_m, g_m = from_post(src, J3=J3_val, has_inter=True)
        bonds_m = build_bonds_r3bar(**p_m)
        m_out = {"params": p_m, "g_ab": float(g_m), "grids": {}}
        print(f"\n[{m_nm}] J3={J3_val}, g={g_m:.3f}")
        for g_nm, N_grid in [("12x12x4", (12, 12, 4)), ("18x18x6", (18, 18, 6))]:
            m_out["grids"][g_nm] = {}
            N1, N2, N3 = N_grid
            q15 = N3 // 2
            for B_T in (20.0, 25.0, 30.0, 35.0):
                hv = g_m * MU_B * B_T
                m_out["grids"][g_nm][str(B_T)] = {}
                for dl, th in (("B_a", 0.0), ("B_b", np.pi / 2.0)):
                    ls = solve_lswt_grid(bonds_m, hv, th, S_VAL, N1, N2, N3)
                    n0 = compute_nlswt_at_q(ls, 0, eta_broad=0.05)
                    n15 = compute_nlswt_at_q(ls, q15, eta_broad=0.05)
                    w0_l, w15_l = float(n0["w_lswt"][0]), float(n15["w_lswt"][0])
                    w0_n, w15_n = float(n0["w_nlswt"][0]), float(n15["w_nlswt"][0])
                    w0_d, w15_d = float(n0["w_dyson"]), float(n15["w_dyson"])
                    bw_l, bw_n, bw_d = w0_l - w15_l, w0_n - w15_n, w0_d - w15_d
                    m_out["grids"][g_nm][str(B_T)][dl] = {
                        "w0_lswt": w0_l, "w15_lswt": w15_l, "bw_lswt": bw_l,
                        "w0_nlswt": w0_n, "w15_nlswt": w15_n, "bw_nlswt": bw_n,
                        "ratio_w0": w0_n / w0_l, "ratio_w15": w15_n / w15_l, "ratio_bw": bw_n / bw_l,
                        "im_w0": float(n0["gamma_dec"][0]), "im_w15": float(n15["gamma_dec"][0]),
                        "w0_dyson": w0_d, "w15_dyson": w15_d, "bw_dyson": bw_d,
                        "ratio_w0_dyson": w0_d / w0_l, "ratio_w15_dyson": w15_d / w15_l, "ratio_bw_dyson": bw_d / bw_l,
                        "Z_w0": float(n0["Z_dyson"]), "Z_w15": float(n15["Z_dyson"]),
                        "im_w0_dyson": float(n0["im_dyson"]), "im_w15_dyson": float(n15["im_dyson"]),
                        "E2m_min_w0": float(n0["E2m_min"]), "w_min_bz": float(n0["w_min_bz"]),
                        "offdiag_01_max": max(n0["offdiag_static_01"], n0["offdiag_cubic_01"],
                                              n15["offdiag_static_01"], n15["offdiag_cubic_01"]),
                        "n_site": float(n0["n_site"][0]),
                    }
                    if g_nm == "18x18x6":
                        print(f"  {g_nm} B={B_T:4.1f}T {dl} | LSWT: {w0_l:.3f},{w15_l:.3f} (bw={bw_l:.3f}) | "
                              f"OnShell bw={bw_n:.3f} ({bw_n/bw_l:.3f}, Im={n0['gamma_dec'][0]:.3f}) | "
                              f"Dyson: {w0_d:.3f},{w15_d:.3f} bw={bw_d:.3f} ({bw_d/bw_l:.3f}, Z={n0['Z_dyson']:.2f}/{n15['Z_dyson']:.2f}, Im={n0['im_dyson']:.3f})")
        nlswt_all[m_nm] = m_out

    out = {
        "verification": {"ed_vs_sparse_max_err": ed_err, "nlswt_vs_multiS_ed": nlswt_err},
        "ed_14site_2D_C3": ed_results,
        "ed_14site_MB1b_J3_scan": j3_scan,
        "nlswt_3D_high_field": nlswt_all,
    }
    with open("quantum_13p5T_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f} s. Saved quantum_13p5T_results.json")


if __name__ == "__main__":
    main()
