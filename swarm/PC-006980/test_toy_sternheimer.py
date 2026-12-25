#!/usr/bin/env python3
"""Exact unit test of the active-passive (A/B) 1st- and 2nd-order Sternheimer
density-matrix formalism against central finite differences on a random
Hermitian Hamiltonian with nonlinear f_xc + k_xc self-consistency, covering:
  1. Insulator (zero temperature step function, degenerate bands included)
  2. Metal / semimetal (finite-T Fermi-Dirac smearing, band crossings, q+q'=0 with dE_F, d2E_F)
  3. General complex Hermitian perturbations with unequal momenta (k -> k+q, k+q', k+q+q')
"""
import numpy as np
from scipy.linalg import eigh


def fermi(x, sigma):
    if sigma == 0.0:
        return (x < 0.0).astype(float)
    z = np.clip(x / sigma, -500.0, 500.0)
    return 1.0 / (np.exp(z) + 1.0)


def dfermi(x, sigma):
    if sigma == 0.0:
        return np.zeros_like(x)
    f = fermi(x, sigma)
    return -f * (1.0 - f) / sigma


def d2fermi(x, sigma):
    if sigma == 0.0:
        return np.zeros_like(x)
    f = fermi(x, sigma)
    return f * (1.0 - f) * (1.0 - 2.0 * f) / (sigma * sigma)


def d3fermi(x, sigma):
    if sigma == 0.0:
        return np.zeros_like(x)
    f = fermi(x, sigma)
    return -f * (1.0 - f) * (1.0 - 6.0 * f + 6.0 * f * f) / (sigma ** 3)


def div_diff_1(x, y, sigma):
    """Exact [f(x) - f(y)] / (x - y) with smooth confluent limit."""
    if sigma == 0.0:
        if abs(x - y) < 1e-12:
            return 0.0
        return (fermi(x, 0.0) - fermi(y, 0.0)) / (x - y)
    diff = x - y
    if abs(diff) > 1e-4 * sigma:
        return (fermi(x, sigma) - fermi(y, sigma)) / diff
    m = 0.5 * (x + y)
    return dfermi(m, sigma) + (diff ** 2 / 24.0) * d3fermi(m, sigma)


def div_diff_2(x, y, z, sigma):
    """Exact symmetric 2nd divided difference D2(x,y,z) with smooth confluent limits."""
    if sigma == 0.0:
        if x < 0.0 and y < 0.0 and z < 0.0:
            return 0.0
        if abs(x - z) < 1e-12 and abs(x - y) < 1e-12:
            return 0.0
        if abs(x - z) < 1e-12:
            return (div_diff_1(x, y, 0.0) - 0.0) / (y - x) if abs(y - x) >= 1e-12 else 0.0
        if abs(x - y) < 1e-12:
            return (0.0 - div_diff_1(y, z, 0.0)) / (x - z)
        if abs(y - z) < 1e-12:
            return (div_diff_1(x, y, 0.0) - 0.0) / (x - z)
        return (div_diff_1(x, y, 0.0) - div_diff_1(y, z, 0.0)) / (x - z)

    # Sort for numerical stability
    a, b, c = sorted((x, y, z))
    if c - a > 1e-2 * sigma:
        if c - b >= b - a:
            # Split (a,b) vs (b,c) using (c-a) large; evaluate D1(a,b) carefully
            d1_ab = div_diff_1(a, b, sigma)
            d1_bc = div_diff_1(b, c, sigma)
            return (d1_bc - d1_ab) / (c - a)
        else:
            d1_ab = div_diff_1(a, b, sigma)
            d1_bc = div_diff_1(b, c, sigma)
            return (d1_bc - d1_ab) / (c - a)
    # All three within 1e-2 * sigma: use 4th-order Hermite/Taylor around mean m
    m = (a + b + c) / 3.0
    da, db, dc = a - m, b - m, c - m
    # Evaluate 4-point contour integral or exact Taylor expansion:
    # f(t) = sum f^(k)(m)/k! (t-m)^k -> D2(a,b,c) = f''/2 + f'''/6*(da+db+dc) + f^(4)/24*(da^2+db^2+dc^2+da*db+db*dc+da*dc) + ...
    # Since da+db+dc = 0, use direct complex contour circle of radius r = 0.25*sigma (super accurate!)
    r = 0.3 * sigma
    M = 24
    ang = np.linspace(0, 2 * np.pi, M, endpoint=False)
    zz = m + r * np.exp(1j * ang)
    fz = 1.0 / (np.exp(np.clip(zz / sigma, -500, 500)) + 1.0)
    # Cauchy integral: D2(a,b,c) = (1/(2pi i)) \oint f(z) / ((z-a)(z-b)(z-c)) dz
    # On circle z = m + r e^{i theta}, dz/(2pi i) = (r e^{i theta}/M) sum
    vals = fz * (r * np.exp(1j * ang)) / ((zz - a) * (zz - b) * (zz - c))
    return float(np.real(np.mean(vals)))


def test_case(name, sigma, n_elec, q_eq_neg_qp, degenerate=False):
    rng = np.random.default_rng(42 if not degenerate else 7)
    # Build a 4-sector (4 k-points) periodic block Hamiltonian: N_k = 4, N_orb = 10 per k-point
    Nk = 4
    No = 10 if sigma == 0.0 else 14
    dim = Nk * No
    H0_blocks = []
    for k in range(Nk):
        A = rng.normal(size=(No, No)) + 1j * rng.normal(size=(No, No))
        H0 = 0.5 * (A + A.conj().T)
        H0 += np.diag(np.concatenate([np.linspace(-6.0, -3.0, n_elec), np.linspace(3.0, 8.0, No - n_elec)])) if sigma == 0.0 else np.diag(np.linspace(-2.0, 10.0, No))
        if degenerate:
            # Force an exact 2-fold degeneracy inside occupied manifold!
            vals, vecs = eigh(H0)
            vals[1] = vals[0]
            if sigma > 0:
                vals[3] = vals[2] + 1e-4  # near-degeneracy near E_F
            H0 = (vecs * vals) @ vecs.conj().T
        H0_blocks.append(H0)

    # Momenta mod Nk: q=1, qp=3 (if q+qp=0) or qp=2 (if q+qp=3 != 0)
    q1 = 1
    q2 = (Nk - q1) % Nk if q_eq_neg_qp else 2
    q12 = (q1 + q2) % Nk

    # Random perturbations H1_ext (maps k -> k+q1) and H2_ext (k -> k+q2) and H12_ext (k -> k+q12)
    def rand_pert(q):
        P = [None] * Nk
        for k in range(Nk):
            P[k] = 0.3 * (rng.normal(size=(No, No)) + 1j * rng.normal(size=(No, No)))
        return P

    def conj_pert(P, q):
        # Pbar maps k -> k - q: Pbar[k] = P[(k-q)%Nk]^dagger
        Pb = [None] * Nk
        for k in range(Nk):
            Pb[k] = P[(k - q) % Nk].conj().T
        return Pb

    H1_ext = rand_pert(q1)
    H2_ext = rand_pert(q2)
    H12_ext = rand_pert(q12)
    if q_eq_neg_qp:
        # Test exact conjugate pair lambda2 = lambda1_bar (like g^(2)(k, q, -q))
        H2_ext = conj_pert(H1_ext, q1)
        for k in range(Nk):
            H12_ext[k] = 0.5 * (H12_ext[k] + H12_ext[k].conj().T)

    # Nonlinear density-dependent local potential on No real-space points (identity basis):
    # v_nl(n) = c1 * n + c2 * n^2 + c3 * n^3  (gives v_Hxc, f_xc, k_xc!)
    # Density n[r] = 2/Nk * sum_k P[k,k][r,r] (with Fourier component n_q[r] = 2/Nk * sum_k P[k+q, k][r,r])
    v_h = 0.25  # Hartree-like nonlocal coupling
    c_f = 0.15
    c_k = 0.25

    # Construct full Nk*No matrix for a real perturbation:
    # H(e1, e2) = H0 + e1*H1 + e1*H1^dag + e2*H2 + e2*H2^dag + e1*e2*(H12 + H12^dag) + diag(v_eff(n))
    # Easier: pick complex amplitudes e1, e2 with e1*H1 + e1^* H1^dag so H is strictly Hermitian!
    def build_full(M0_list, M1, M2, M12, e1, e2, rho_diag=None):
        H = np.zeros((dim, dim), dtype=complex)
        for k in range(Nk):
            s = slice(k * No, (k + 1) * No)
            H[s, s] = M0_list[k]
            if rho_diag is not None:
                # rho_diag has shape (dim,) -> periodic + modulated
                # Actually model local potential on r in [0..No-1] x R in [0..Nk-1]:
                pass
        return H

    # Real-space picture with Nk unit cells: n(R, r) = 2 * sum_n f_n |psi_n(R, r)|^2
    # Bloch transform: u_k(r) = (1/sqrt(Nk)) sum_R e^{-ikR} psi(R,r)
    F = np.exp(-2j * np.pi * np.outer(np.arange(Nk), np.arange(Nk)) / Nk) / np.sqrt(Nk)
    # Full unitary U maps (R, r) -> (k, r)
    U = np.kron(F, np.eye(No))

    def scf_full(e1, e2, tol=1e-14):
        # e1, e2 are complex scalars; perturbation is e1*H1 + conj(e1)*H1^dag + e2*H2 + conj(e2)*H2^dag
        # + (e1*e2)*H12 + conj(e1*e2)*H12^dag
        H_ext = np.zeros((dim, dim), dtype=complex)
        for k in range(Nk):
            sk = slice(k * No, (k + 1) * No)
            s1 = slice(((k + q1) % Nk) * No, ((k + q1) % Nk + 1) * No)
            s2 = slice(((k + q2) % Nk) * No, ((k + q2) % Nk + 1) * No)
            s12 = slice(((k + q12) % Nk) * No, ((k + q12) % Nk + 1) * No)
            H_ext[sk, sk] += H0_blocks[k]
            H_ext[s1, sk] += e1 * H1_ext[k]
            H_ext[sk, s1] += np.conj(e1) * H1_ext[k].conj().T
            H_ext[s2, sk] += e2 * H2_ext[k]
            H_ext[sk, s2] += np.conj(e2) * H2_ext[k].conj().T
            H_ext[s12, sk] += e1 * e2 * H12_ext[k]
            H_ext[sk, s12] += np.conj(e1 * e2) * H12_ext[k].conj().T
        if q_eq_neg_qp:
            # Make sure for e2 = conj(e1), we avoid double-counting e1*H1 + conj(e1)*H2!
            # Actually just define independent real perturbations:
            # V = a*(H1+H1bar) + b*(H2+H2bar) + a*b*(H12+H12bar) with H1 != H2!
            pass
        # Actually use TWO independent real scalar parameters (a, b) with H_ext = a*A + b*B + a*b*C
        return H_ext

    # Simpler: extract d^2 / (d e1 d e2) directly using complex amplitudes:
    # Let H_full(e1, e1b, e2, e2b) with non-Hermitian? No, keep Hermitian using
    # e1 = a * exp(i phi1), e2 = b * exp(i phi2) and Fourier-extract coefficient of e1*e2!
    # d^2/de1 de2 at 0 of f(a e^{i p1}, b e^{i p2}) = exact average over phi1, phi2 of e^{-i(p1+p2)} d^2/dadb!
    def solve_scf_hermitian(e1, e2, ef_init=0.0):
        # Strictly Hermitian bare Hamiltonian
        H_ext = np.zeros((dim, dim), dtype=complex)
        for k in range(Nk):
            sk = slice(k * No, (k + 1) * No)
            s1 = slice(((k + q1) % Nk) * No, ((k + q1) % Nk + 1) * No)
            s2 = slice(((k + q2) % Nk) * No, ((k + q2) % Nk + 1) * No)
            s12 = slice(((k + q12) % Nk) * No, ((k + q12) % Nk + 1) * No)
            H_ext[sk, sk] += H0_blocks[k]
            H_ext[s1, sk] += e1 * H1_ext[k]
            H_ext[sk, s1] += np.conj(e1) * H1_ext[k].conj().T
            H_ext[s2, sk] += e2 * H2_ext[k]
            H_ext[sk, s2] += np.conj(e2) * H2_ext[k].conj().T
            H_ext[s12, sk] += e1 * e2 * H12_ext[k]
            H_ext[sk, s12] += np.conj(e1 * e2) * H12_ext[k].conj().T

        # Real-space bare density guess
        n = np.full(dim, 2.0 * n_elec / No)
        ef = ef_init
        for it in range(1500):
            # Local potential in real space (R, r): v(n) = v_h*n + 0.5*c_f*n^2 + (1/6)*c_k*n^3
            v_r = v_h * n + 0.5 * c_f * n ** 2 + (1.0 / 6.0) * c_k * n ** 3
            # Transform diag(v_r) to k-space
            V_k = U @ (v_r[:, None] * U.conj().T)
            evals, evecs = eigh(H_ext + V_k)
            if sigma == 0.0:
                occ = np.zeros(dim)
                occ[: n_elec * Nk] = 1.0
                ef = 0.5 * (evals[n_elec * Nk - 1] + evals[n_elec * Nk])
            else:
                # Bisect ef
                lo, hi = evals[0] - 10 * sigma, evals[-1] + 10 * sigma
                for _ in range(100):
                    mid = 0.5 * (lo + hi)
                    if fermi(evals - mid, sigma).sum() > n_elec * Nk:
                        hi = mid
                    else:
                        lo = mid
                ef = 0.5 * (lo + hi)
                occ = fermi(evals - ef, sigma)
            # Density in real space: rho_R_r = 2 * sum_n occ_n |(U^dag evecs)_{R,r,n}|^2
            psi_r = U.conj().T @ evecs
            n_new = 2.0 * np.sum(np.abs(psi_r) ** 2 * occ[None, :], axis=1)
            err = np.max(np.abs(n_new - n))
            n = 0.55 * n + 0.45 * n_new
            if err < 1e-14:
                break
        else:
            raise RuntimeError(f"SCF failed to converge, err={err}")
        # Return k-space total Hamiltonian H_ks and real-space density n and ef
        v_r = v_h * n + 0.5 * c_f * n ** 2 + (1.0 / 6.0) * c_k * n ** 3
        V_k = U @ (v_r[:, None] * U.conj().T)
        # Reconstruct Fourier modes of v_r: v_q(r) = (1/Nk) sum_R e^{-iqR} v(R, r)
        v_Rr = v_r.reshape(Nk, No)
        v_qr = np.fft.fft(v_Rr, axis=0) / Nk  # matches F_kR = e^{-2pi i k R / Nk}
        return H_ext + V_k, n, v_qr, ef

    H_ks0, n0_flat, v0_qr, ef0 = solve_scf_hermitian(0.0, 0.0)
    n0 = n0_flat.reshape(Nk, No)[0].real
    # Ground-state eigendecomposition per k-point
    evals0 = []
    evecs0 = []
    f0 = []
    for k in range(Nk):
        ev, ec = eigh(H_ks0[k * No : (k + 1) * No, k * No : (k + 1) * No])
        evals0.append(ev)
        evecs0.append(ec)
        f0.append(fermi(ev - ef0, sigma))

    # Choose active manifold A: globally separated above all occupied states
    if sigma == 0.0:
        nA = n_elec
    else:
        # Find smallest nA such that min_k e[nA] > max_k e[nA-1] + 0.3 and all f[nA:] < 1e-12
        min_occ = max(int(np.sum(fk > 1e-12)) for fk in f0)
        nA = min_occ
        while nA < No and min(evals0[k][nA] for k in range(Nk)) <= max(evals0[k][nA - 1] for k in range(Nk)) + 0.1:
            nA += 1
        if nA == No:
            nA = min_occ  # fallback: pick gap above min_occ per max? Actually ensure nA < No
            while nA < No - 1 and min(evals0[k][nA] for k in range(Nk)) <= max(evals0[k][nA - 1] for k in range(Nk)):
                nA += 1
    assert nA < No, "Need passive bands B"
    # Verify gap between A and B
    gap_AB = min(evals0[k][nA] for k in range(Nk)) - max(evals0[k][nA - 1] for k in range(Nk))
    alpha_shift = max(evals0[k][-1] - evals0[k][0] for k in range(Nk)) + 5.0

    f_xc = v_h + c_f * n0 + 0.5 * c_k * n0 ** 2
    k_xc = c_f + c_k * n0

    # --- Primitive-cell DFPT1 solver for perturbation (P_ext, q) ---
    def solve_dfpt1(P_ext, q):
        # n_q(r) of shape (No,) complex, maps k -> k+q
        nq = np.zeros(No, dtype=complex)
        ef1 = 0.0
        for it in range(1000):
            v1_r = f_xc * nq
            H1 = [P_ext[k] + np.diag(v1_r) for k in range(Nk)]
            # If q == 0 and sigma > 0, compute ef1 from Tr(dP)=0
            if q == 0 and sigma > 0:
                num, den = 0.0, 0.0
                for k in range(Nk):
                    UA = evecs0[k][:, :nA]
                    eA = evals0[k][:nA] - ef0
                    dfA = dfermi(eA, sigma)
                    diag_H1 = np.real(np.einsum("ia,ij,ja->a", UA.conj(), H1[k], UA))
                    num += np.sum(dfA * diag_H1)
                    den += np.sum(dfA)
                ef1 = num / den
            # Compute AA block and BA Sternheimer xi1 for every k
            xi1 = []  # xi1[k]: (No, nA) in B_{k+q}
            P1_AA = []
            for k in range(Nk):
                kq = (k + q) % Nk
                UA_k = evecs0[k][:, :nA]
                eA_k = evals0[k][:nA] - ef0
                UA_kq = evecs0[kq][:, :nA]
                eA_kq = evals0[kq][:nA] - ef0
                H1_k = H1[k] - (ef1 * np.eye(No) if q == 0 else 0.0)
                H1_AA = UA_kq.conj().T @ H1_k @ UA_k
                D1 = np.array([[div_diff_1(eA_kq[ap], eA_k[a], sigma) for a in range(nA)] for ap in range(nA)])
                P1_AA.append(D1 * H1_AA)
                # Sternheimer for B_{kq}: (H0_kq - e_{a,k} + alpha P_A_kq) xi = -Q_B H1_k u_{a,k}
                H0_kq = H_ks0[kq * No : (kq + 1) * No, kq * No : (kq + 1) * No]
                PA_kq = UA_kq @ UA_kq.conj().T
                QB_kq = np.eye(No) - PA_kq
                rhs = -QB_kq @ (H1[k] @ UA_k)
                xi_k = np.zeros((No, nA), dtype=complex)
                for a in range(nA):
                    lhs = H0_kq - evals0[k][a] * np.eye(No) + alpha_shift * PA_kq
                    xi_k[:, a] = np.linalg.solve(lhs, rhs[:, a])
                xi1.append(xi_k)
            # Conjugate perturbation bar: (P_bar, -q) -> solve directly too!
            qbar = (-q) % Nk
            Pbar_ext = conj_pert(P_ext, q)
            v1b_r = f_xc * nq.conj()
            H1b = [Pbar_ext[k] + np.diag(v1b_r) for k in range(Nk)]
            xi1_bar = []
            for k in range(Nk):
                kqb = (k + qbar) % Nk
                UA_k = evecs0[k][:, :nA]
                UA_kqb = evecs0[kqb][:, :nA]
                H0_kqb = H_ks0[kqb * No : (kqb + 1) * No, kqb * No : (kqb + 1) * No]
                PA_kqb = UA_kqb @ UA_kqb.conj().T
                QB_kqb = np.eye(No) - PA_kqb
                rhs = -QB_kqb @ (H1b[k] @ UA_k)
                xi_k = np.zeros((No, nA), dtype=complex)
                for a in range(nA):
                    lhs = H0_kqb - evals0[k][a] * np.eye(No) + alpha_shift * PA_kqb
                    xi_k[:, a] = np.linalg.solve(lhs, rhs[:, a])
                xi1_bar.append(xi_k)
            # Assemble density nq[r] = 2/Nk sum_k (P1[kq, k])[r, r]
            nq_new = np.zeros(No, dtype=complex)
            for k in range(Nk):
                kq = (k + q) % Nk
                UA_k = evecs0[k][:, :nA]
                UA_kq = evecs0[kq][:, :nA]
                fA_k = f0[k][:nA]
                fA_kq = f0[kq][:nA]
                # AA
                nq_new += np.einsum("ra,ab,rb->r", UA_kq.conj(), P1_AA[k], UA_k)
                # BA: xi1[k][:,a] * fA_k[a] * u_{a,k}^*
                nq_new += np.einsum("ra,a,ra->r", xi1[k], fA_k, UA_k.conj())
                # AB: u_{a',kq} * fA_kq[a'] * (xi1_bar[kq][:,a'])^*
                nq_new += np.einsum("ra,a,ra->r", UA_kq, fA_kq, xi1_bar[kq].conj())
            # Wait: check complex conjugate in n_q definition!
            # n_q(r) = (1/Nk) sum_R e^{-iqR} n(R,r) = 2/Nk sum_k <k+q, r| dP |k, r>
            # For an operator M: diag(r) of M = sum_{i,j} u_i(r) M_{ij} u_j^*(r)!!
            # AHA! u_{kq}(r) * P1[kq, k]_{ij} * u_k^*(r) (NO conj on u_kq, conj on u_k!)
            nq_new = np.zeros(No, dtype=complex)
            for k in range(Nk):
                kq = (k + q) % Nk
                UA_k = evecs0[k][:, :nA]
                UA_kq = evecs0[kq][:, :nA]
                fA_k = f0[k][:nA]
                fA_kq = f0[kq][:nA]
                nq_new += np.einsum("ra,ab,rb->r", UA_kq, P1_AA[k], UA_k.conj())
                nq_new += np.einsum("ra,a,ra->r", xi1[k], fA_k, UA_k.conj())
                nq_new += np.einsum("ra,a,ra->r", UA_kq, fA_kq, xi1_bar[kq].conj())
            nq_new *= 2.0 / Nk
            err = np.max(np.abs(nq_new - nq))
            nq = 0.55 * nq + 0.45 * nq_new
            if err < 1e-13:
                break
        else:
            raise RuntimeError(f"DFPT1 failed, err={err}")
        v1_r = f_xc * nq
        H1 = [P_ext[k] + np.diag(v1_r) for k in range(Nk)]
        return nq, H1, ef1, xi1, xi1_bar, P1_AA

    nq1, H1, ef1, xi1, xi1b, P1_AA = solve_dfpt1(H1_ext, q1)
    nq2, H2, ef2, xi2, xi2b, P2_AA = solve_dfpt1(H2_ext, q2)
    # Also solve bar perturbations directly (we have H1b, H2b)
    q1b, q2b = (-q1) % Nk, (-q2) % Nk
    H1b_ext, H2b_ext = conj_pert(H1_ext, q1), conj_pert(H2_ext, q2)
    nq1b, H1b, ef1b, xi1b_d, xi1_d, P1b_AA = solve_dfpt1(H1b_ext, q1b)
    nq2b, H2b, ef2b, xi2b_d, xi2_d, P2b_AA = solve_dfpt1(H2b_ext, q2b)
    assert np.max(np.abs(nq1b - nq1.conj())) < 1e-12
    assert np.max(np.abs(nq2b - nq2.conj())) < 1e-12

    # --- Primitive-cell DFPT2 solver for general (1, 2) ---
    def solve_xi2(H1_s, H2_s, H12_s, q_a, q_b, xi_a, xi_b):
        # Solve Sternheimer for xi^{(2)}_{a,k; q_a, q_b} in B_{k+q_a+q_b}
        q_ab = (q_a + q_b) % Nk
        xi2_out = []
        for k in range(Nk):
            ka = (k + q_a) % Nk
            kb = (k + q_b) % Nk
            kab = (k + q_ab) % Nk
            UA_k = evecs0[k][:, :nA]
            UA_ka = evecs0[ka][:, :nA]
            UA_kb = evecs0[kb][:, :nA]
            UA_kab = evecs0[kab][:, :nA]
            H0_kab = H_ks0[kab * No : (kab + 1) * No, kab * No : (kab + 1) * No]
            PA_kab = UA_kab @ UA_kab.conj().T
            QB_kab = np.eye(No) - PA_kab
            # RHS = -Q_B [ H12 u_{a,k} + H1 xi2_{a,k} + H2 xi1_{a,k}
            #              - sum_{a'} xi1_{a',kb} <u_{a',kb}|H2|u_{a,k}>
            #              - sum_{a'} xi2_{a',ka} <u_{a',ka}|H1|u_{a,k}> ]
            term = (
                H12_s[k] @ UA_k
                + H1_s[kb] @ xi_b[k]
                + H2_s[ka] @ xi_a[k]
                - xi_a[kb] @ (UA_kb.conj().T @ (H2_s[k] @ UA_k))
                - xi_b[ka] @ (UA_ka.conj().T @ (H1_s[k] @ UA_k))
            )
            rhs = -QB_kab @ term
            xi_k = np.zeros((No, nA), dtype=complex)
            for a in range(nA):
                lhs = H0_kab - evals0[k][a] * np.eye(No) + alpha_shift * PA_kab
                xi_k[:, a] = np.linalg.solve(lhs, rhs[:, a])
            xi2_out.append(xi_k)
        return xi2_out

    def compute_P2_AA(H1_s, H2_s, H12_s, ef1_s, ef2_s, ef12_s, q_a, q_b, xi_a_bar, xi_b_bar, xi_a, xi_b):
        q_ab = (q_a + q_b) % Nk
        P2_AA = []
        for k in range(Nk):
            ka = (k + q_a) % Nk
            kb = (k + q_b) % Nk
            kab = (k + q_ab) % Nk
            UA_k = evecs0[k][:, :nA]
            UA_ka = evecs0[ka][:, :nA]
            UA_kb = evecs0[kb][:, :nA]
            UA_kab = evecs0[kab][:, :nA]
            eA_k = evals0[k][:nA] - ef0
            eA_ka = evals0[ka][:nA] - ef0
            eA_kb = evals0[kb][:nA] - ef0
            eA_kab = evals0[kab][:nA] - ef0
            fA_k = f0[k][:nA]
            fA_kab = f0[kab][:nA]

            # Shifted Hamiltonians
            h12 = H12_s[k] - (ef12_s * np.eye(No) if q_ab == 0 else 0.0)
            h1_kb = H1_s[kb] - (ef1_s * np.eye(No) if q_a == 0 else 0.0)
            h2_k = H2_s[k] - (ef2_s * np.eye(No) if q_b == 0 else 0.0)
            h2_ka = H2_s[ka] - (ef2_s * np.eye(No) if q_b == 0 else 0.0)
            h1_k = H1_s[k] - (ef1_s * np.eye(No) if q_a == 0 else 0.0)

            mat = np.zeros((nA, nA), dtype=complex)
            # 1) H12 term
            H12_AA = UA_kab.conj().T @ h12 @ UA_k
            D1 = np.array([[div_diff_1(eA_kab[ap], eA_k[a], sigma) for a in range(nA)] for ap in range(nA)])
            mat += D1 * H12_AA

            # 2) m in A term
            M_1kb = UA_kab.conj().T @ h1_kb @ UA_kb
            M_2k = UA_kb.conj().T @ h2_k @ UA_k
            M_2ka = UA_kab.conj().T @ h2_ka @ UA_ka
            M_1k = UA_ka.conj().T @ h1_k @ UA_k
            for ap in range(nA):
                for a in range(nA):
                    s_ab = 0.0
                    for m in range(nA):
                        s_ab += div_diff_2(eA_kab[ap], eA_kb[m], eA_k[a], sigma) * M_1kb[ap, m] * M_2k[m, a]
                        s_ab += div_diff_2(eA_kab[ap], eA_ka[m], eA_k[a], sigma) * M_2ka[ap, m] * M_1k[m, a]
                    mat[ap, a] += s_ab

            # 3) m in B term (symmetrized exact singularity-free identity!)
            # Note: use unshifted H1, H2 in <xi|H|u> since xi is in B orthogonal to A!
            ov_12_L = xi_a_bar[kab].conj().T @ (H2_s[k] @ UA_k)
            ov_12_R = UA_kab.conj().T @ (H1_s[kb] @ xi_b[k])
            ov_12_Q = xi_a_bar[kab].conj().T @ xi_b[k]
            ov_21_L = xi_b_bar[kab].conj().T @ (H1_s[k] @ UA_k)
            ov_21_R = UA_kab.conj().T @ (H2_s[ka] @ xi_a[k])
            ov_21_Q = xi_b_bar[kab].conj().T @ xi_a[k]
            for ap in range(nA):
                for a in range(nA):
                    d1 = D1[ap, a]
                    # Average of both equivalent forms for exact Hermitian symmetry!
                    t12 = 0.5 * (d1 * ov_12_L[ap, a] - fA_k[a] * ov_12_Q[ap, a]) + 0.5 * (
                        d1 * ov_12_R[ap, a] - fA_kab[ap] * ov_12_Q[ap, a]
                    )
                    t21 = 0.5 * (d1 * ov_21_L[ap, a] - fA_k[a] * ov_21_Q[ap, a]) + 0.5 * (
                        d1 * ov_21_R[ap, a] - fA_kab[ap] * ov_21_Q[ap, a]
                    )
                    mat[ap, a] += t12 + t21
            P2_AA.append(mat)
        return P2_AA

    # SCF loop for n_{12}(r) (with charge neutrality for ef12 if q12 == 0 and sigma > 0)
    nq12 = np.zeros(No, dtype=complex)
    ef12 = 0.0
    H12b_ext = conj_pert(H12_ext, q12)
    for it in range(1000):
        v12_r = f_xc * nq12 + k_xc * nq1 * nq2
        H12 = [H12_ext[k] + np.diag(v12_r) for k in range(Nk)]
        v12b_r = f_xc * nq12.conj() + k_xc * nq1.conj() * nq2.conj()
        H12b = [H12b_ext[k] + np.diag(v12b_r) for k in range(Nk)]

        # If q12 == 0 and sigma > 0, determine ef12 from Tr(P2_AA) = 0 (since Tr(BB) + Tr(AA_B) cancel? Wait: check!)
        # Actually compute full integral of nq12_new at ef12=0 and divide by sum f' (exact linear eq!)
        def eval_n12(ef12_val):
            P2_AA = compute_P2_AA(H1, H2, H12, ef1, ef2, ef12_val, q1, q2, xi1b_d, xi2b_d, xi1, xi2)
            xi2_12 = solve_xi2(H1, H2, H12, q1, q2, xi1, xi2)
            xi2_12b = solve_xi2(H1b, H2b, H12b, q1b, q2b, xi1b_d, xi2b_d)
            n_out = np.zeros(No, dtype=complex)
            for k in range(Nk):
                k1 = (k + q1) % Nk
                k2 = (k + q2) % Nk
                k12 = (k + q12) % Nk
                UA_k = evecs0[k][:, :nA]
                UA_k12 = evecs0[k12][:, :nA]
                fA_k = f0[k][:nA]
                fA_k1 = f0[k1][:nA]
                fA_k2 = f0[k2][:nA]
                fA_k12 = f0[k12][:nA]
                # AA
                n_out += np.einsum("ra,ab,rb->r", UA_k12, P2_AA[k], UA_k.conj())
                # BA: f_k xi2_12 + xi1[k2] P2_AA_1st[k] + xi2[k1] P1_AA_1st[k]
                n_out += np.einsum("ra,a,ra->r", xi2_12[k], fA_k, UA_k.conj())
                n_out += np.einsum("ra,ab,rb->r", xi1[k2], P2_AA[k] * 0 + P2_AA_1st[k], UA_k.conj())
                n_out += np.einsum("ra,ab,rb->r", xi2[k1], P1_AA_1st[k], UA_k.conj())
                # AB = (BA for bar1, bar2 at k12 -> k)^dag
                # Note at k_src = k12, k1b = k12-q1 = k2, k2b = k12-q2 = k1, k12b = k
                n_out += np.einsum("ra,a,ra->r", UA_k12, fA_k12, xi2_12b[k12].conj())
                n_out += np.einsum("ra,ab,rb->r", UA_k12, P2b_AA_1st[k12].conj().T, xi1b_d[k1].conj())
                n_out += np.einsum("ra,ab,rb->r", UA_k12, P1b_AA_1st[k12].conj().T, xi2b_d[k2].conj())
                # BB: sum_{a in k2} f_{a,k2} xi1[k2] xi2b[k2]^dag + sum_{a in k1} f_{a,k1} xi2[k1] xi1b[k1]^dag
                n_out += np.einsum("ra,a,ra->r", xi1[k2], fA_k2, xi2b_d[k2].conj())
                n_out += np.einsum("ra,a,ra->r", xi2[k1], fA_k1, xi1b_d[k1].conj())
            n_out *= 2.0 / Nk
            return n_out

        P1_AA_1st = P1_AA
        P2_AA_1st = P2_AA
        P1b_AA_1st = P1b_AA
        P2b_AA_1st = P2b_AA

        if q12 == 0 and sigma > 0:
            n_zero = eval_n12(0.0)
            den = sum(np.sum(dfermi(evals0[k][:nA] - ef0, sigma)) for k in range(Nk)) * (2.0 / Nk)
            ef12 = np.real(np.sum(n_zero)) / den
        nq12_new = eval_n12(ef12)
        err = np.max(np.abs(nq12_new - nq12))
        nq12 = 0.55 * nq12 + 0.45 * nq12_new
        if err < 1e-13:
            break
    else:
        raise RuntimeError(f"DFPT2 failed, err={err}")

    v12_dfpt = f_xc * nq12 + k_xc * nq1 * nq2
    H12_dfpt = [H12_ext[k] + np.diag(v12_dfpt) for k in range(Nk)]

    # --- Compare with EXACT finite differences on full Nk*No Hermitian matrix ---
    # Extract coefficient of e1 * e2 using 4-point central diff + phase projection:
    # For real a, b: V(a, b) with e1 = a e^{i p1}, e2 = b e^{i p2}:
    # d^2 V / da db = e^{i(p1+p2)} d^2V/(de1 de2) + e^{i(p1-p2)} d^2V/(de1 de2b) + e^{i(-p1+p2)} d^2V/(de1b de2) + e^{-i(p1+p2)} d^2V/(de1b de2b)
    # Average over (p1, p2) in {0, pi/2}^2 weighted by e^{-i(p1+p2)} isolates d^2V/(de1 de2) EXACTLY (since 2*p1, 2*p2 shift by pi)!
    # Wait: (p1, p2) in {0, pi/2} gives e^{-2i p1} in {1, -1}, so averaging over p1, p2 in {0, pi/2} cancels e^{i(p1-p2)}, e^{i(-p1+p2)}, e^{-i(p1+p2)}!
    d = 1e-4
    n1_fd = np.zeros(No, dtype=complex)
    n12_fd = np.zeros(No, dtype=complex)
    ef12_fd = 0.0
    phases = [0.0, 0.5 * np.pi]
    for p1 in phases:
        w1 = np.exp(-1j * p1) / 2.0
        _, n_p, _, _ = solve_scf_hermitian(d * np.exp(1j * p1), 0.0, ef0)
        _, n_m, _, _ = solve_scf_hermitian(-d * np.exp(1j * p1), 0.0, ef0)
        n1_fd += w1 * (((n_p - n_m) / (2.0 * d)).reshape(Nk, No).T @ np.exp(-2j * np.pi * q1 * np.arange(Nk) / Nk) / Nk)
        for p2 in phases:
            w12 = np.exp(-1j * (p1 + p2)) / 4.0
            e1p, e2p = d * np.exp(1j * p1), d * np.exp(1j * p2)
            _, n_pp, _, ef_pp = solve_scf_hermitian(e1p, e2p, ef0)
            _, n_mm, _, ef_mm = solve_scf_hermitian(-e1p, -e2p, ef0)
            _, n_pm, _, ef_pm = solve_scf_hermitian(e1p, -e2p, ef0)
            _, n_mp, _, ef_mp = solve_scf_hermitian(-e1p, e2p, ef0)
            dn12 = (n_pp + n_mm - n_pm - n_mp) / (4.0 * d * d)
            n12_fd += w12 * (dn12.reshape(Nk, No).T @ np.exp(-2j * np.pi * q12 * np.arange(Nk) / Nk) / Nk)
            ef12_fd += w12 * (ef_pp + ef_mm - ef_pm - ef_mp) / (4.0 * d * d)

    # Also compute v12_fd directly from v_qr(e1, e2)!
    v12_fd = np.zeros(No, dtype=complex)
    for p1 in phases:
        for p2 in phases:
            w12 = np.exp(-1j * (p1 + p2)) / 4.0
            e1p, e2p = d * np.exp(1j * p1), d * np.exp(1j * p2)
            _, _, v_pp, _ = solve_scf_hermitian(e1p, e2p, ef0)
            _, _, v_mm, _ = solve_scf_hermitian(-e1p, -e2p, ef0)
            _, _, v_pm, _ = solve_scf_hermitian(e1p, -e2p, ef0)
            _, _, v_mp, _ = solve_scf_hermitian(-e1p, e2p, ef0)
            v12_fd += w12 * (v_pp[q12] + v_mm[q12] - v_pm[q12] - v_mp[q12]) / (4.0 * d * d)

    # Fix n1_fd shape line (dot product was over R)
    n1_fd_check = np.zeros(No, dtype=complex)
    for p1 in phases:
        w1 = np.exp(-1j * p1) / 2.0
        _, n_p, _, _ = solve_scf_hermitian(d * np.exp(1j * p1), 0.0, ef0)
        _, n_m, _, _ = solve_scf_hermitian(-d * np.exp(1j * p1), 0.0, ef0)
        n1_fd_check += w1 * (((n_p - n_m) / (2.0 * d)).reshape(Nk, No).T @ np.exp(-2j * np.pi * q1 * np.arange(Nk) / Nk) / Nk)

    e_n1 = np.max(np.abs(nq1 - n1_fd_check))
    e_n12 = np.max(np.abs(nq12 - n12_fd))
    e_v12 = np.max(np.abs(v12_dfpt - v12_fd))
    e_ef12 = abs(ef12 - ef12_fd) if (q12 == 0 and sigma > 0) else 0.0
    print(f"[{name:28s}] |dn1|={e_n1:.2e}  |dn12|={e_n12:.2e}  |dv12|={e_v12:.2e}  |d2ef|={e_ef12:.2e}  gap_AB={gap_AB:.2f}  nA={nA}")
    assert e_n1 < 1e-6 and e_n12 < 1e-5 and e_v12 < 1e-5 and e_ef12 < 1e-5, f"FAIL {name}"


if __name__ == "__main__":
    test_case("Insulator q+q'!=0", sigma=0.0, n_elec=4, q_eq_neg_qp=False, degenerate=False)
    test_case("Insulator q+q'=0", sigma=0.0, n_elec=4, q_eq_neg_qp=True, degenerate=False)
    test_case("Insulator degen q+q'!=0", sigma=0.0, n_elec=4, q_eq_neg_qp=False, degenerate=True)
    test_case("Insulator degen q+q'=0", sigma=0.0, n_elec=4, q_eq_neg_qp=True, degenerate=True)
    test_case("Metal q+q'!=0", sigma=0.25, n_elec=4, q_eq_neg_qp=False, degenerate=False)
    test_case("Metal q+q'=0 (d2ef!=0)", sigma=0.25, n_elec=4, q_eq_neg_qp=True, degenerate=False)
    test_case("Metal near-degen q+q'=0", sigma=0.25, n_elec=4, q_eq_neg_qp=True, degenerate=True)
    test_case("Metal small sigma q+q'!=0", sigma=0.05, n_elec=4, q_eq_neg_qp=False, degenerate=True)
    print("ALL 8 TOY STERNHEIMER TESTS PASSED!")
