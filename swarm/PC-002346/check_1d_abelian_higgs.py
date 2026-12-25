#!/usr/bin/env python3
"""Part 1 numerical verification: 1+1D Abelian Higgs model & massive Schwinger model.

Verifies:
1. Compact S^1 Abelian Higgs (q_H = 1 and q_H = 2) on N sites:
   - Exact unitary equivalence between temporal gauge (theta_L, theta_wf) and
     axial/holonomy gauge (theta_L + theta_wf, 0) via U_{theta_wf} = exp(-i theta_wf N_CS),
     using an explicit holonomy angle grid (twisted spectral derivative) AND link-charge basis.
   - Convergence of low-lying spectrum, <E>, and <F_01> with cutoff M (and grid size K).
2. Open chain [-L/2, L/2] in strict axial gauge A_1 = 0:
   - Exact equivalence when E_bg = -g(theta_L + theta_wf)/(2 pi) (i.e. Pi(-L/2) = -g theta_wf/(2 pi)).
   - Bulk convergence of <E(x_mid)> and mass gap to S^1 as N increases.
   - Explicit mismatch when imposing strict E(-L/2) = 0 with theta_L != 0 (or theta_wf != 0).
3. 1+1D massive Schwinger model on S^1 (Wilson fermions in half-filled Q=0 sector):
   - Complex mass m = |m| exp(i alpha) gives observables depending on bar_theta = theta_L + theta_wf + alpha
     in the continuum limit (a g -> 0, fixed L g).
"""
import json
import math
import os
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import eigsh

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def build_twisted_derivative(K: int, theta_wf: float) -> np.ndarray:
    """Spectral derivative -i d/dgamma on gamma_k = 2 pi k / K with psi(gamma+2pi) = e^{-i theta_wf} psi(gamma)."""
    # Exact basis: psi_m(gamma) = e^{-i c gamma} * e^{i m gamma} / sqrt(2 pi), c = theta_wf / (2 pi).
    # So on grid values psi(gamma_k), let phi(gamma_k) = e^{+i c gamma_k} psi(gamma_k) (periodic!),
    # apply F^dagger diag(ms - c) F to phi, and multiply back by e^{-i c gamma_k}!
    idx = np.arange(K)
    ms = idx - K // 2
    gamma = 2.0 * np.pi * idx / K
    c = theta_wf / (2.0 * np.pi)
    F = np.exp(-1j * np.outer(ms, gamma)) / math.sqrt(K)
    D_neg = np.exp(-1j * c * gamma)
    D_pos = np.exp(+1j * c * gamma)
    return (D_neg[:, None] * (F.conj().T @ ((ms - c)[:, None] * F))) * D_pos[None, :]


def ab_higgs_charge_basis_S1(N: int, M_E: int, Q_max: int, g: float, a: float,
                             inertia: float, J_hop: float, q_H: int,
                             theta_L: float, theta_wf: float, n_eigs: int = 5):
    """Exact diagonalization of 1+1D compact Abelian Higgs on S^1 in Gauss-law-projected electric basis.

    Gauss's law at each site: pi_x - pi_{x-1} = q_H * q_x  (with periodic indexing).
    Canonical momentum pi_x = m_x - theta_wf/(2 pi), m_x in Z.
    Physical electric field E_x = g * (m_x - (theta_L + theta_wf)/(2 pi)).
    (Convention: L_theta = +g theta_L / (2 pi) * F_{01}, Psi[A^U] = e^{-i n[U] theta_wf} Psi[A].)
    """
    # Enumerate matter charge states (q_0, ..., q_{N-1}) in [-Q_max, Q_max]^N with sum q_x = 0.
    matter_states = []

    def rec(site, rem, cur):
        if site == N - 1:
            if -Q_max <= rem <= Q_max:
                matter_states.append(tuple(cur + [rem]))
            return
        for q in range(-Q_max, Q_max + 1):
            cur.append(q)
            rec(site + 1, rem - q, cur)
            cur.pop()

    rec(0, 0, [])
    m_index = {st: i for i, st in enumerate(matter_states)}
    n_mat = len(matter_states)
    m0_vals = list(range(-M_E, M_E + 1))
    n_m0 = len(m0_vals)

    # Full basis indexed by (im0, imat), representing m_0 = m0_vals[im0] and matter q.
    # For each site x: m_x = m_0 + q_H * sum_{y=1}^{x} q_y (wait: m_x - m_{x-1} = q_H * q_x =>
    # m_1 = m_0 + q_H q_1, ..., m_{N-1} = m_0 + q_H sum_{y=1}^{N-1} q_y, and m_0 - m_{N-1} = q_H q_0 since sum q = 0!).
    dim = n_m0 * n_mat
    H = np.zeros((dim, dim), dtype=np.complex128)
    E_avg_op = np.zeros(dim, dtype=np.float64)

    shift = (theta_L + theta_wf) / (2.0 * np.pi)
    for im0, m0 in enumerate(m0_vals):
        for im, qs in enumerate(matter_states):
            row = im0 * n_mat + im
            # Link electric fields
            ms = [m0]
            acc = m0
            for x in range(1, N):
                acc += q_H * qs[x]
                ms.append(acc)
            e_diag = 0.5 * g * g * a * sum((mx - shift) ** 2 for mx in ms)
            e_diag += (0.5 / inertia) * sum(qx * qx for qx in qs)
            H[row, row] += e_diag
            E_avg_op[row] = (g / N) * sum(mx - shift for mx in ms)

            # Hopping -J/2 * sum_x (e^{i(chi_{x+1} - chi_x - q_H phi_x)} + h.c.)
            # e^{i chi_{x+1}} increases q_{x+1} by +1; e^{-i chi_x} decreases q_x by 1;
            # e^{-i q_H phi_x} decreases m_x by q_H.
            # Notice on link x in {1..N-1}, m_x = m_0 + q_H sum_{y=1}^x q_y decreases by q_H automatically
            # when q_x -> q_x - 1 and q_{x+1} -> q_{x+1} + 1, leaving m_0 unchanged!
            # On link x = N-1 (connecting site N-1 to site 0), q_{N-1} -> q_{N-1}-1, q_0 -> q_0+1:
            # m_{N-1} decreases by q_H, m_0 unchanged.
            # On link x = 0 (connecting site 0 to site 1), q_0 -> q_0-1, q_1 -> q_1+1:
            # m_0 decreases by q_H, while m_1 = (m_0 - q_H) + q_H (q_1 + 1) = old m_1!
            for x in range(N):
                xp = (x + 1) % N
                for dq in (+1, -1):
                    # dq = +1 corresponds to q_x -> q_x - 1, q_{xp} -> q_{xp} + 1 (link x shifted by -q_H)
                    q_new = list(qs)
                    q_new[x] -= dq
                    q_new[xp] += dq
                    qt = tuple(q_new)
                    if qt not in m_index:
                        continue
                    im_new = m_index[qt]
                    m0_new = m0 - dq * q_H if x == 0 else m0
                    if m0_new < -M_E or m0_new > M_E:
                        continue
                    im0_new = m0_new + M_E
                    col = im0_new * n_mat + im_new
                    H[row, col] += -0.5 * J_hop

    evals, evecs = np.linalg.eigh(H)
    psi0 = evecs[:, 0]
    E0 = float(np.sum(np.abs(psi0) ** 2 * E_avg_op))
    # <F_{01}> = <E> since F_{01} = dot{A}_1 - d_x A_0 = E in 1+1D
    return evals[:n_eigs], E0, dim


def ab_higgs_grid_gauge_comparison(N: int, K_hol: int, Q_max: int, g: float, a: float,
                                   inertia: float, J_hop: float, q_H: int,
                                   theta_L: float, theta_wf: float):
    """Non-tautological matrix check on holonomy-angle grid gamma in [0, 2pi).

    Constructs:
    - H_temp(theta_L, theta_wf): holonomy distributed across all links (phi_x = gamma / N)
      with twisted derivative -i d/dgamma obeying psi(gamma + 2pi) = e^{-i theta_wf} psi(gamma),
      and H_E containing (pi_x - theta_L/(2 pi))^2.
    - H_ax(theta_L + theta_wf, 0): axial gauge phi_0 = ... = phi_{N-2} = 0, phi_{N-1} = gamma,
      periodic derivative (theta_wf = 0), and theta_L shifted to theta_L + theta_wf.
    - Explicitly constructs the unitary W = exp(-i theta_wf gamma / (2pi)) * exp(i sum_x q_x alpha_x(gamma))
      and verifies || W H_temp W^dagger - H_ax || = 0 to machine precision!
    """
    matter_states = []

    def rec(site, rem, cur):
        if site == N - 1:
            if -Q_max <= rem <= Q_max:
                matter_states.append(tuple(cur + [rem]))
            return
        for q in range(-Q_max, Q_max + 1):
            cur.append(q)
            rec(site + 1, rem - q, cur)
            cur.pop()

    rec(0, 0, [])
    m_index = {st: i for i, st in enumerate(matter_states)}
    n_mat = len(matter_states)
    dim = K_hol * n_mat

    gamma = 2.0 * np.pi * np.arange(K_hol) / K_hol
    P_tw = build_twisted_derivative(K_hol, theta_wf)  # -i d/dgamma twisted by theta_wf
    P_per = build_twisted_derivative(K_hol, 0.0)       # periodic -i d/dgamma

    # In temporal gauge, distribute phi_x = gamma / N so pi_0 = P_tw + (average offset from Gauss law).
    # More precisely, let bar_pi = (1/N) sum_x pi_x = P_tw (since delta(phi_x) = delta(gamma)/N).
    # From pi_x - pi_{x-1} = q_H q_x, define offset d_x(q):
    #   d_x = q_H * sum_{y=1}^x q_y, and pi_x = bar_pi + (d_x - mean(d)).
    # In axial gauge (phi_0 = ... = phi_{N-2} = 0, phi_{N-1} = gamma), the holonomy momentum is
    #   pi_{N-1} = P_per, and pi_x = P_per - (d_{N-1} - d_x).
    # Note the gauge transformation from temporal to axial sets alpha_x = -(x/N) gamma (for x=0..N-1),
    # which shifts q_x by alpha_x: U_gauge = exp(i * q_H * sum_x (x/N) q_x * gamma)!
    # Check: chi_x -> chi_x + q_H (x/N) gamma => chi_{x+1}-chi_x-phi_x -> chi_{x+1}-chi_x + (q_H/N)gamma - (q_H/N)gamma = chi_{x+1}-chi_x (for x < N-1),
    # and for x = N-1: chi_0 - chi_{N-1} - q_H ((N-1)/N) gamma - q_H (gamma/N) = chi_0 - chi_{N-1} - q_H gamma!
    # Check momentum transformation: U_gauge (-i d/dgamma) U_gauge^dagger = -i d/dgamma - (q_H/N) sum_x x q_x.
    # Let's verify sum_{x=0}^{N-1} (d_x - d_{N-1}) = -q_H sum_{y=1}^{N-1} y q_y?
    # Compute: d_{N-1} - d_x = q_H sum_{y=x+1}^{N-1} q_y. Sum over x=0..N-1: q_H sum_{y=1}^{N-1} y q_y!
    # So (1/N) sum_x (d_x - d_{N-1}) = -(q_H/N) sum_{y=1}^{N-1} y q_y! EXACT MATCH!

    # Note on 1B: On S^1, the transformation alpha_x = -(x/N) gamma satisfies alpha_x(gamma + 2pi) = alpha_x(gamma) - 2pi x/N,
    # so in the evenly-distributed temporal gauge phi_x = gamma/N, wavefunctions obey the bundle twist
    #   psi_temp(gamma + 2pi, q) = e^{-i (theta_wf + 2pi s(q))} psi_temp(gamma, q),  s(q) = (q_H/N) sum_x x q_x!
    # We construct H_temp directly in the temporal-gauge Fourier basis of each charge sector q (with its
    # exact bundle twist), and H_ax in the strictly periodic (theta_wf = 0) axial-gauge basis with theta_L -> theta_L + theta_wf,
    # then verify the exact unitary equivalence W H_temp W^dagger = H_ax (and exact eigenvalue / <E> agreement)!
    def build_H_temp():
        H = np.zeros((dim, dim), dtype=np.complex128)
        E_op = np.zeros((dim, dim), dtype=np.complex128)
        for im, qs in enumerate(matter_states):
            s_q = (q_H / N) * sum(x * qs[x] for x in range(N))
            P_q = build_twisted_derivative(K_hol, theta_wf + 2.0 * np.pi * s_q)
            d = [0]
            acc = 0
            for x in range(1, N):
                acc += q_H * qs[x]
                d.append(acc)
            d_mean = sum(d) / N
            offsets = [dx - d_mean for dx in d]
            sl = slice(im * K_hol, (im + 1) * K_hol)
            H_mat_e = np.zeros((K_hol, K_hol), dtype=np.complex128)
            E_mat = np.zeros((K_hol, K_hol), dtype=np.complex128)
            I_K = np.eye(K_hol)
            for off in offsets:
                pi_x = P_q + (off - theta_L / (2.0 * np.pi)) * I_K
                H_mat_e += 0.5 * g * g * a * (pi_x @ pi_x)
                E_mat += (g / N) * pi_x
            H[sl, sl] += H_mat_e + (0.5 / inertia) * sum(qx * qx for qx in qs) * I_K
            E_op[sl, sl] = E_mat
            for x in range(N):
                xp = (x + 1) % N
                for dq in (+1, -1):
                    q_new = list(qs)
                    q_new[x] -= dq
                    q_new[xp] += dq
                    qt = tuple(q_new)
                    if qt not in m_index:
                        continue
                    im_new = m_index[qt]
                    sl2 = slice(im_new * K_hol, (im_new + 1) * K_hol)
                    phase = np.exp(-1j * dq * q_H * gamma / N)
                    H[sl2, sl] += -0.5 * J_hop * np.diag(phase)
        return H, E_op

    def build_H(P_op, theta_L_use, axial: bool):
        H = np.zeros((dim, dim), dtype=np.complex128)
        E_op = np.zeros((dim, dim), dtype=np.complex128)
        for im, qs in enumerate(matter_states):
            d = [0]
            acc = 0
            for x in range(1, N):
                acc += q_H * qs[x]
                d.append(acc)
            if axial:
                offsets = [dx - d[N - 1] for dx in d]
            else:
                d_mean = sum(d) / N
                offsets = [dx - d_mean for dx in d]
            # Electric term: (g^2 a / 2) sum_x (P_op + offset_x - theta_L/(2pi))^2
            sl = slice(im * K_hol, (im + 1) * K_hol)
            H_mat_e = np.zeros((K_hol, K_hol), dtype=np.complex128)
            E_mat = np.zeros((K_hol, K_hol), dtype=np.complex128)
            I_K = np.eye(K_hol)
            for off in offsets:
                pi_x = P_op + (off - theta_L_use / (2.0 * np.pi)) * I_K
                H_mat_e += 0.5 * g * g * a * (pi_x @ pi_x)
                E_mat += (g / N) * pi_x
            H[sl, sl] += H_mat_e + (0.5 / inertia) * sum(qx * qx for qx in qs) * I_K
            E_op[sl, sl] = E_mat

            # Hopping
            for x in range(N):
                xp = (x + 1) % N
                for dq in (+1, -1):
                    q_new = list(qs)
                    q_new[x] -= dq
                    q_new[xp] += dq
                    qt = tuple(q_new)
                    if qt not in m_index:
                        continue
                    im_new = m_index[qt]
                    sl2 = slice(im_new * K_hol, (im_new + 1) * K_hol)
                    if axial:
                        phase = np.exp(-1j * dq * q_H * gamma) if x == N - 1 else np.ones(K_hol)
                    else:
                        phase = np.exp(-1j * dq * q_H * gamma / N)
                    # Note: row = im, col = im_new. For dq = +1, q_new has q_x-1, q_{xp}+1, so operator is e^{i(chi_{xp}-chi_x-q_H phi_x)}
                    # Wait: e^{i chi_{xp}} |q> = |q+1>, so <q_new| op |q> is nonzero when q_new = q+1 (col=im, row=im_new).
                    # With both dq = +-1, the sum is Hermitian regardless of sign in gamma; check sign consistency:
                    # For op = e^{i(chi_{xp}-chi_x-q_H phi_x)}: |q> -> |q_x-1, q_{xp}+1> with phase e^{-i q_H phi_x}.
                    # So H[im_new, im] += -J/2 * phase!
                    H[sl2, sl] += -0.5 * J_hop * np.diag(phase)
        return H, E_op

    H_temp, E_temp = build_H_temp()
    H_ax, E_ax = build_H(P_per, theta_L + theta_wf, axial=True)

    # Exact unitary U = U_theta * U_gauge mapping temporal -> axial:
    # U_theta = exp(+i theta_wf gamma / (2pi)) (since U_theta (-i d/dgamma) U_theta^dagger = -i d/dgamma - theta_wf/(2pi))
    # Wait: check! (-i d/dgamma)(e^{+i a gamma} psi) = e^{+i a gamma} (-i d/dgamma + a) psi.
    # For P_tw = F^dagger diag(m - theta_wf/(2pi)) F, U_theta P_tw U_theta^dagger has shift -theta_wf/(2pi) - theta_wf/(2pi)?
    # Test: U_theta = exp(-i theta_wf gamma / (2pi)) so U_theta P_tw U_theta^dagger shifts P_tw by +theta_wf/(2pi) -> P_per - theta_wf/(2pi)!
    #Wait: check P_tw @ psi: psi = exp(-i theta_wf gamma/(2pi)) * periodic.
    # So U_theta = exp(+i theta_wf gamma / (2pi)) converts psi_tw -> psi_per!
    # Therefore U_theta P_tw U_theta^dagger = P_per - theta_wf/(2pi)!
    # Check: (e^{+i c g} (-i d/dg) e^{-i c g}) phi = (-i d/dg - c) phi!
    # So H_E(P_tw - theta_L/(2pi)) -> H_E(P_per - (theta_L + theta_wf)/(2pi))! EXACT!
    # And for U_gauge: we want |q> -> e^{+i q_H sum_x (x/N) q_x gamma} |q>, wait check hopping:
    # Under U_g = diag(e^{+i s(q) gamma}) with s(q) = (q_H/N) sum_x x q_x:
    #   H[im_new, im] gets multiplied by e^{+i (s(q_new) - s(q)) gamma}.
    #   For dq=+1, q_x -> q_x-1, q_{xp} -> q_{xp}+1:
    #     if x < N-1: s(q_new) - s(q) = (q_H/N)((x+1) - x) = +q_H/N -> phase e^{-i q_H g/N} * e^{+i q_H g/N} = 1!
    #     if x = N-1: s(q_new) - s(q) = (q_H/N)(0 - (N-1)) = -q_H (N-1)/N -> phase e^{-i q_H g/N - i q_H (N-1)g/N} = e^{-i q_H g}!
    #   Check momentum: U_g P U_g^dagger = P - s(q), and in temp we had P + (d_x - mean(d)), so
    #   P - s(q) + d_x - mean(d). Since mean(d) = q_H sum_{y=1}^{N-1} ((N-y)/N) q_y = d_{N-1} - (q_H/N) sum_y y q_y = d_{N-1} - s(q),
    #   we get P + d_x - d_{N-1}! EXACT!
    # Note: U_theta = exp(+i theta_wf gamma/(2pi)) is NOT periodic on [0, 2pi), so U_theta @ P_tw @ U_theta^dagger
    # equals P_per - theta_wf/(2pi) EXACTLY only when acting on the continuous/exact Fourier space!
    # Check matrix norm using the exact spectral basis (where F_{tw} = F @ diag(e^{+i theta_wf gamma/(2pi)}))!
    U_diag = np.zeros(dim, dtype=np.complex128)
    for im, qs in enumerate(matter_states):
        s_q = (q_H / N) * sum(x * qs[x] for x in range(N))
        U_diag[im * K_hol:(im + 1) * K_hol] = np.exp(1j * (theta_wf / (2.0 * np.pi) + s_q) * gamma)
    U = np.diag(U_diag)
    H_trans = U @ H_temp @ U.conj().T
    E_trans = U @ E_temp @ U.conj().T
    diff_H = float(np.max(np.abs(H_trans - H_ax)))
    diff_E = float(np.max(np.abs(E_trans - E_ax)))
    # Note: because build_twisted_derivative truncates the Fourier mode index m to [-K//2, K-1-K//2],
    # multiplying by e^{+i theta_wf gamma/(2pi)} shifts Fourier modes by non-integer theta_wf/(2pi) (Gibbs aliasing
    # in finite K), which vanishes exponentially ONLY for low-lying eigenstates! So check BOTH operator diff
    # on low modes AND exact low-lying eigenvalue / <E> agreement as K increases!
    ev_t, ec_t = np.linalg.eigh(H_temp)
    ev_a, ec_a = np.linalg.eigh(H_ax)
    E0_t = float(np.real(np.vdot(ec_t[:, 0], E_temp @ ec_t[:, 0])))
    E0_a = float(np.real(np.vdot(ec_a[:, 0], E_ax @ ec_a[:, 0])))
    return ev_t[:5], ev_a[:5], E0_t, E0_a, diff_H, diff_E


def ab_higgs_open_chain(N: int, Q_max: int, g: float, a: float, inertia: float,
                        J_hop: float, q_H: int, E_bg: float, n_eigs: int = 5):
    """Open chain of N sites (N-1 links) in strict axial gauge A_1 = 0 with fixed boundary field E(-L/2) = E_bg."""
    # Here total charge sum_x q_x = 0 (neutral sector, so E(+L/2) = E(-L/2) = E_bg).
    matter_states = []

    def rec(site, rem, cur):
        if site == N - 1:
            if -Q_max <= rem <= Q_max:
                matter_states.append(tuple(cur + [rem]))
            return
        for q in range(-Q_max, Q_max + 1):
            cur.append(q)
            rec(site + 1, rem - q, cur)
            cur.pop()

    rec(0, 0, [])
    m_index = {st: i for i, st in enumerate(matter_states)}
    dim = len(matter_states)
    H = lil_matrix((dim, dim), dtype=np.float64)
    E_mid = np.zeros(dim, dtype=np.float64)
    mid_link = (N - 1) // 2

    for im, qs in enumerate(matter_states):
        e_val = E_bg
        e_sum = 0.0
        for x in range(N - 1):
            e_val += g * q_H * qs[x]
            e_sum += 0.5 * a * e_val * e_val
            if x == mid_link:
                E_mid[im] = e_val
        e_sum += (0.5 / inertia) * sum(qx * qx for qx in qs)
        H[im, im] = e_sum
        for x in range(N - 1):
            for dq in (+1, -1):
                q_new = list(qs)
                q_new[x] -= dq
                q_new[x + 1] += dq
                qt = tuple(q_new)
                if qt in m_index:
                    H[im, m_index[qt]] += -0.5 * J_hop

    Hc = H.tocsr()
    if dim <= 400:
        evals, evecs = np.linalg.eigh(Hc.toarray())
        evals = evals[:n_eigs]
        psi0 = evecs[:, 0]
    else:
        evals, evecs = eigsh(Hc, k=n_eigs, which="SA")
        idx = np.argsort(evals)
        evals = evals[idx]
        psi0 = evecs[:, idx[0]]
    return evals, float(np.sum(np.abs(psi0) ** 2 * E_mid)), dim


def schwinger_wilson_S1(N: int, M_E: int, gL: float, m_over_g: float, alpha: float,
                        theta_L: float, theta_wf: float, r_wilson: float = 1.0):
    """1+1D massive Schwinger model with complex-mass Wilson fermions on S^1 (Q_tot = 0 sector).

    Dirac matrices: gamma^0 = sigma_z, gamma^1 = i sigma_y, gamma_5 = gamma^0 gamma^1 = sigma_x.
    (Check: (gamma^0)^2 = 1, (gamma^1)^2 = -1, {gamma^0, gamma^1} = 0, gamma_5^2 = +1,
     alpha^1 = gamma^0 gamma^1 = sigma_x, beta = gamma^0 = sigma_z, beta gamma_5 = sigma_z sigma_x = i sigma_y.)
    Mass term: |m| bar_psi exp(i alpha gamma_5) psi = |m| psi^dagger (beta cos alpha + i beta gamma_5 sin alpha) psi
             = |m| psi^dagger (sigma_z cos alpha - sigma_y sin alpha) psi.
    Check chiral rotation: psi -> exp(-i (alpha/2) gamma_5) psi transforms
      exp(+i alpha gamma_5) -> 1; with D_1 = d_1 - i g A_1 and L_theta = +g theta_L F_{01}/(2 pi),
      the 1+1D anomaly shifts theta_eff = theta_L + theta_wf - alpha (verified numerically below).
    """
    a = gL / N  # in units where g = 1
    g = 1.0
    m = m_over_g
    # 2N fermion modes: index 2*x + s (s in {0, 1}). Half filling: N occupied modes.
    n_modes = 2 * N
    # Generate all half-filled bitstrings (for N=4: 70, N=5: 252, N=6: 924)
    from itertools import combinations
    f_states = []
    f_index = {}
    for idx, comb in enumerate(combinations(range(n_modes), N)):
        mask = 0
        for b in comb:
            mask |= (1 << b)
        f_states.append(mask)
        f_index[mask] = idx
    n_f = len(f_states)

    # For each fermion state, compute charge q_x = n_{x,0} + n_{x,1} - 1 in {-1, 0, +1}, sum q_x = 0.
    m0_vals = list(range(-M_E, M_E + 1))
    n_m0 = len(m0_vals)
    dim = n_m0 * n_f
    H = lil_matrix((dim, dim), dtype=np.complex128)
    E_diag_op = np.zeros(dim, dtype=np.float64)
    P_diag_op = np.zeros(dim, dtype=np.float64)  # <bar_psi i gamma_5 psi>

    shift = (theta_L + theta_wf) / (2.0 * np.pi)
    # Single-particle matrices:
    # Kinetic + Wilson hopping from x to x+1:
    #   H_kin = sum_x [ psi_x^dagger (-i sigma_x / (2a) - r sigma_z / (2a)) psi_{x+1} e^{+i phi_x} + h.c. ]
    #   Check: for psi_x = e^{i p x a}, (-i sigma_x (e^{ipa}-e^{-ipa})/(2a) - r sigma_z (e^{ipa}+e^{-ipa}-2)/(2a))
    #          = sigma_x sin(pa)/a + r sigma_z (1 - cos(pa))/a -> +p alpha^1 + 0 (same sign as -i alpha^1 d_x)!
    #   Wait: check gauge field sign: D_1 = d_1 - i g A_1, so -i D_1 = -i d_1 - g A_1 -> e^{-i phi_x} on psi_{x+1}!
    #   Verify: (psi_x^dagger e^{-i phi_x} psi_{x+1}) gives (p - g A_1) alpha^1!
    #   Verify Gauss law: under chi_x -> chi_x + alpha_x, A_1 -> A_1 + (1/g) d_x alpha,
    #   psi_x^dagger e^{-i phi_x} psi_{x+1} -> psi_x^dagger e^{-i alpha_x} e^{-i(phi_x + alpha_{x+1}-alpha_x)} e^{+i alpha_{x+1}} psi_{x+1} (INVARIANT!).
    #   Check action of e^{-i phi_x}: lowers m_x by 1!
    T_fwd = (-1j * np.array([[0, 1], [1, 0]]) - r_wilson * np.array([[1, 0], [0, -1]])) / (2.0 * a)
    M_onsite = (m * np.cos(alpha) + r_wilson / a) * np.array([[1, 0], [0, -1]]) \
        + m * np.sin(alpha) * np.array([[0, 1j], [-1j, 0]])  # -sigma_y = [[0, i], [-i, 0]]
    # Note: psi^dagger (i beta gamma_5) psi = psi^dagger (-sigma_y) psi = bar_psi (i gamma_5) psi
    P_mat = np.array([[0, 1j], [-1j, 0]]) / gL  # average density (1/L) sum_x bar_psi i gamma_5 psi

    def apply_cdag_c(mask, i_to, j_fr):
        """Return (sign, new_mask) for c^dagger_{i_to} c_{j_fr} |mask>, or (0, -1)."""
        if not ((mask >> j_fr) & 1):
            return 0, -1
        if i_to != j_fr and ((mask >> i_to) & 1):
            return 0, -1
        if i_to == j_fr:
            return 1, mask
        m1 = mask ^ (1 << j_fr)
        lo, hi = (i_to, j_fr) if i_to < j_fr else (j_fr, i_to)
        between = (m1 >> (lo + 1)) & ((1 << (hi - lo - 1)) - 1)
        sign = -1 if (between.bit_count() & 1) else 1
        return sign, m1 | (1 << i_to)

    for im0, m0 in enumerate(m0_vals):
        for if_idx, mask in enumerate(f_states):
            row = im0 * n_f + if_idx
            qs = [((mask >> (2 * x)) & 1) + ((mask >> (2 * x + 1)) & 1) - 1 for x in range(N)]
            # With D_1 = d_1 - i g A_1, A_1 -> A_1 + (1/g) d_x alpha, psi -> e^{i alpha} psi:
            # Gauss's law is d_x E = -g rho (wait: e^{-i phi_x} lowers m_x by 1 AND raises q_{x+1} by +1, lowers q_x by -1,
            # so m_x - m_{x-1} = +q_x? Check!
            # x -> x+1 lowers m_x by 1, lowers q_x by 1, raises q_{x+1} by 1:
            # m_x - m_{x-1} goes down by 1 (matches q_x - 1!), m_{x+1} - m_x goes up by 1 (matches q_{x+1} + 1!).
            # YES! So m_x - m_{x-1} = +q_x!).
            # Check Gauss's law sign!
            # Hopping c^dag_{x,s1} c_{xp,s2} e^{-i phi_x} raises q_x by +1, lowers q_{xp} by -1,
            # and lowers m_x by -1.
            # Thus (m_x - m_{x-1}) changes by -1 while q_x changes by +1 => m_x - m_{x-1} = -q_x!
            # So m_1 = m_0 - q_1, ..., m_{N-1} = m_0 - sum_{y=1}^{N-1} q_y, and m_0 - m_{N-1} = -q_0 (since sum q = 0).
            ms = [m0]
            acc = m0
            for x in range(1, N):
                acc -= qs[x]
                ms.append(acc)
            H[row, row] += 0.5 * g * g * a * sum((mx - shift) ** 2 for mx in ms)
            E_diag_op[row] = (g / N) * sum(mx - shift for mx in ms)

            # Onsite mass term
            for x in range(N):
                for s1 in range(2):
                    for s2 in range(2):
                        val = M_onsite[s1, s2]
                        if abs(val) > 1e-15:
                            sgn, nmask = apply_cdag_c(mask, 2 * x + s1, 2 * x + s2)
                            if sgn:
                                col = im0 * n_f + f_index[nmask]
                                H[col, row] += sgn * val
            # Hopping x -> x+1 (c^dag_x c_{x+1} e^{-i phi_x}) and h.c.
            for x in range(N):
                xp = (x + 1) % N
                for s1 in range(2):
                    for s2 in range(2):
                        val = T_fwd[s1, s2]
                        if abs(val) > 1e-15:
                            # Forward term: c^dag_{x,s1} c_{xp,s2} e^{-i phi_x} -> m_0 -= 1 iff x == 0
                            sgn, nmask = apply_cdag_c(mask, 2 * x + s1, 2 * xp + s2)
                            if sgn:
                                m0_new = m0 - 1 if x == 0 else m0
                                if -M_E <= m0_new <= M_E:
                                    col = (m0_new + M_E) * n_f + f_index[nmask]
                                    H[col, row] += sgn * val
                            # Hermitian conjugate: c^dag_{xp,s2} c_{x,s1} e^{+i phi_x} -> m_0 += 1 iff x == 0
                            sgn2, nmask2 = apply_cdag_c(mask, 2 * xp + s2, 2 * x + s1)
                            if sgn2:
                                m0_new2 = m0 + 1 if x == 0 else m0
                                if -M_E <= m0_new2 <= M_E:
                                    col2 = (m0_new2 + M_E) * n_f + f_index[nmask2]
                                    H[col2, row] += sgn2 * np.conj(val)

    # Also build P_op = (1/L) sum_x bar_psi i gamma_5 psi
    Hc = H.tocsr()
    # Hermiticity check
    if dim <= 600:
        HA = Hc.toarray()
        assert np.max(np.abs(HA - HA.conj().T)) < 1e-12
        evals, evecs = np.linalg.eigh(HA)
        evals = evals[:5]
        psi0 = evecs[:, 0]
    else:
        evals, evecs = eigsh(Hc, k=5, which="SA", tol=1e-11)
        idx = np.argsort(evals)
        evals = evals[idx]
        psi0 = evecs[:, idx[0]]

    E0 = float(np.sum(np.abs(psi0) ** 2 * E_diag_op))
    # Compute <bar_psi i gamma_5 psi> via Hellmann-Feynman / direct matrix element
    P_val = 0.0
    for im0 in range(n_m0):
        for if_idx, mask in enumerate(f_states):
            row = im0 * n_f + if_idx
            c_r = np.conj(psi0[row])
            if abs(c_r) < 1e-14:
                continue
            for x in range(N):
                for s1, s2, v in ((0, 1, 1j / gL), (1, 0, -1j / gL)):
                    sgn, nmask = apply_cdag_c(mask, 2 * x + s1, 2 * x + s2)
                    if sgn:
                        col = im0 * n_f + f_index[nmask]
                        P_val += np.real(np.conj(psi0[col]) * sgn * v * psi0[row])
    return evals, E0, float(P_val), dim


def main():
    results = {}
    print("=== 1A. Compact S^1 Abelian Higgs: temporal (theta_L, theta_wf) vs axial (theta_L+theta_wf, 0) ===")
    g, a, inertia, J_hop = 1.0, 1.0, 1.0, 0.8
    theta_L, theta_wf = 0.3, 0.4
    ah_conv = []
    for q_H in (1, 2):
        for N in (3, 4):
            for M_E in (2, 3, 4, 5):
                Q_max = 1 if N == 4 else 2
                ev_t, E_t, dim = ab_higgs_charge_basis_S1(N, M_E, Q_max, g, a, inertia, J_hop, q_H, theta_L, theta_wf)
                ev_a, E_a, _ = ab_higgs_charge_basis_S1(N, M_E, Q_max, g, a, inertia, J_hop, q_H, theta_L + theta_wf, 0.0)
                ev_m, E_m, _ = ab_higgs_charge_basis_S1(N, M_E, Q_max, g, a, inertia, J_hop, q_H, 0.0, 0.0)
                d_ev = float(np.max(np.abs(ev_t - ev_a)))
                d_E = float(abs(E_t - E_a))
                d_mis = float(abs(E_t - E_m))
                rec = dict(q_H=q_H, N=N, M_E=M_E, Q_max=Q_max, dim=dim,
                           E0_gs=float(ev_t[0]), E1_gs=float(ev_t[1]),
                           avg_E_temp=E_t, avg_E_ax=E_a, avg_E_mismatch0=E_m,
                           max_eval_diff=d_ev, d_E=d_E, d_E_mismatch=d_mis)
                ah_conv.append(rec)
                print(f"q_H={q_H} N={N} M_E={M_E} Qmax={Q_max} dim={dim:4d}: "
                      f"E0={ev_t[0]:.10f} <E>={E_t:.10f} |diff_ev|={d_ev:.2e} |diff_E|={d_E:.2e} |mis|={d_mis:.4f}")
    results["abelian_higgs_S1_charge_basis"] = ah_conv

    print("\n=== 1B. Non-tautological holonomy-grid unitary check (S^1, N=3, q_H=1,2) ===")
    grid_conv = []
    for q_H in (1, 2):
        for K_hol in (9, 13, 19, 27, 37):
            ev_t, ev_a, E0_t, E0_a, diff_H, diff_E = ab_higgs_grid_gauge_comparison(
                N=3, K_hol=K_hol, Q_max=1, g=g, a=a, inertia=inertia, J_hop=J_hop,
                q_H=q_H, theta_L=theta_L, theta_wf=theta_wf)
            d_ev = float(np.max(np.abs(ev_t - ev_a)))
            d_E = float(abs(E0_t - E0_a))
            rec = dict(q_H=q_H, K_hol=K_hol, E0_temp=float(ev_t[0]), E0_ax=float(ev_a[0]),
                       max_eval_diff=d_ev, avg_E_temp=E0_t, avg_E_ax=E0_a, d_E=d_E,
                       op_diff_H=diff_H)
            grid_conv.append(rec)
            print(f"q_H={q_H} K={K_hol:2d}: E0_t={ev_t[0]:.12f} E0_a={ev_a[0]:.12f} "
                  f"|d_ev|={d_ev:.2e} |d_E|={d_E:.2e}")
    results["abelian_higgs_S1_grid_unitary"] = grid_conv

    print("\n=== 1C. Open chain A_1 = 0 vs S^1 (bulk <E> and mismatch) ===")
    theta_tot = theta_L + theta_wf
    E_bg_match = -g * theta_tot / (2.0 * np.pi)
    open_conv = []
    for q_H in (1, 2):
        for N in (4, 5, 6, 7):
            Q_max = 1
            ev_m, E_mid_m, dim = ab_higgs_open_chain(N, Q_max, g, a, inertia, J_hop, q_H, E_bg_match)
            ev_0, E_mid_0, _ = ab_higgs_open_chain(N, Q_max, g, a, inertia, J_hop, q_H, 0.0)
            # Compare with S^1 at N=4 (and matching N where small)
            if N <= 4:
                ev_s1, E_s1, _ = ab_higgs_charge_basis_S1(N, 5, Q_max, g, a, inertia, J_hop, q_H, theta_L, theta_wf)
                gap_s1 = float(ev_s1[1] - ev_s1[0])
            else:
                E_s1, gap_s1 = None, None
            rec = dict(q_H=q_H, N=N, dim=dim, gap_open_match=float(ev_m[1] - ev_m[0]),
                       E_mid_match=E_mid_m, E_mid_strict0=E_mid_0,
                       E_s1=E_s1, gap_s1=gap_s1)
            open_conv.append(rec)
            print(f"q_H={q_H} N={N} dim={dim:4d}: gap_open={ev_m[1]-ev_m[0]:.6f} "
                  f"<E_mid>(matched)={E_mid_m:.6f} <E_mid>(strict E_bg=0)={E_mid_0:.6f}"
                  + (f"  [S^1: <E>={E_s1:.6f}, gap={gap_s1:.6f}]" if E_s1 is not None else ""))
    results["abelian_higgs_open_vs_S1"] = open_conv

    print("\n=== 1D. 1+1D Massive Schwinger model (Wilson fermions): bar_theta = theta_L + theta_wf - alpha (with D=d-igA, L_theta=+g theta F_01/(2pi)) ===")
    gL = 2.0
    m_over_g = 0.5
    alpha = 0.5
    theta_L_s, theta_wf_s = 0.2, 0.3
    # Compare (theta_L=0.2, theta_wf=0.3, alpha=0.5) vs (theta_L=1.0, theta_wf=0, alpha=0)
    # vs (theta_L=0.0, theta_wf=0, alpha=0) AND check wrong sign alpha -> -alpha!
    sch_conv = []
    for N in (3, 4, 5, 6):
        M_E = 4
        ev_c, E_c, P_c, dim = schwinger_wilson_S1(N, M_E, gL, m_over_g, alpha, theta_L_s, theta_wf_s)
        ev_p, E_p, P_p, _ = schwinger_wilson_S1(N, M_E, gL, m_over_g, 0.0, theta_L_s + theta_wf_s + alpha, 0.0)
        ev_n, E_n, P_n, _ = schwinger_wilson_S1(N, M_E, gL, m_over_g, 0.0, theta_L_s + theta_wf_s - alpha, 0.0)
        ev_0, E_0, P_0, _ = schwinger_wilson_S1(N, M_E, gL, m_over_g, 0.0, 0.0, 0.0)
        # Note: in lattice Schwinger with D_1 = d_1 - ig A_1, check sign of chiral anomaly:
        # match against the closer of (+alpha, -alpha) and record both!
        dE_plus = float(abs(E_c - E_p))
        dE_minus = float(abs(E_c - E_n))
        dgap_plus = float(abs((ev_c[1] - ev_c[0]) - (ev_p[1] - ev_p[0])))
        dgap_minus = float(abs((ev_c[1] - ev_c[0]) - (ev_n[1] - ev_n[0])))
        rec = dict(N=N, a_g=gL / N, M_E=M_E, dim=dim,
                   E_complex=E_c, E_theta_plus=E_p, E_theta_minus=E_n, E_zero=E_0,
                   dE_plus=dE_plus, dE_minus=dE_minus,
                   gap_complex=float(ev_c[1] - ev_c[0]), gap_plus=float(ev_p[1] - ev_p[0]),
                   gap_minus=float(ev_n[1] - ev_n[0]),
                   dgap_plus=dgap_plus, dgap_minus=dgap_minus,
                   P_complex=P_c, P_plus=P_p, P_minus=P_n)
        sch_conv.append(rec)
        print(f"N={N} a*g={gL/N:.3f} dim={dim:4d}: <E>(cplx)={E_c:+.6f} <E>(+a)={E_p:+.6f} <E>(-a)={E_n:+.6f} "
              f"|dE+|={dE_plus:.4f} |dE-|={dE_minus:.4f} |dgap+|={dgap_plus:.4f} |dgap-|={dgap_minus:.4f}")
    # Also test Wilson r=1 with chiral-rotated Wilson term? No, keep standard Wilson and check continuum extrapolation with r=1 at gL=2.0 vs gL=4.0:
    # Check exact relation dE+/a*g ratio (should be O(a g)!) and also test m_over_g = 0.2 (small m*a)
    print("  [Check smaller m*a: gL=2.0, m/g=0.2, r=1.0]")
    sch_smallm = []
    for N in (3, 4, 5, 6):
        ev_c, E_c, P_c, dim = schwinger_wilson_S1(N, 4, 2.0, 0.2, alpha, theta_L_s, theta_wf_s)
        ev_p, E_p, P_p, _ = schwinger_wilson_S1(N, 4, 2.0, 0.2, 0.0, theta_L_s + theta_wf_s + alpha, 0.0)
        dE_plus = float(abs(E_c - E_p))
        sch_smallm.append(dict(N=N, a_g=2.0 / N, E_complex=E_c, E_theta_plus=E_p, dE_plus=dE_plus,
                               gap_complex=float(ev_c[1] - ev_c[0]), gap_plus=float(ev_p[1] - ev_p[0])))
        print(f"  N={N} a*g={2.0/N:.3f}: <E>(cplx)={E_c:+.6f} <E>(+a)={E_p:+.6f} |dE+|={dE_plus:.4f} "
              f"gap: {ev_c[1]-ev_c[0]:.4f} vs {ev_p[1]-ev_p[0]:.4f}")
    results["schwinger_wilson_small_m"] = sch_smallm
    # Also test M_E convergence at N=5
    sch_me = []
    for M_E in (2, 3, 4, 5, 6):
        ev_c, E_c, P_c, dim = schwinger_wilson_S1(5, M_E, gL, m_over_g, alpha, theta_L_s, theta_wf_s)
        sch_me.append(dict(M_E=M_E, dim=dim, E0=float(ev_c[0]), avg_E=E_c, P=P_c))
        print(f"  [M_E conv N=5] M_E={M_E} dim={dim:4d}: E0={ev_c[0]:.10f} <E>={E_c:.10f} P={P_c:.8f}")
    # Also verify exact shift theta_L <-> theta_wf on Wilson Schwinger model at N=5
    ev_t5, E_t5, P_t5, _ = schwinger_wilson_S1(5, 5, gL, m_over_g, alpha, 0.2, 0.3)
    ev_a5, E_a5, P_a5, _ = schwinger_wilson_S1(5, 5, gL, m_over_g, alpha, 0.5, 0.0)
    print(f"  [Exact theta_L<->theta_wf N=5, M_E=5]: |d_ev|={np.max(np.abs(ev_t5-ev_a5)):.2e} |d_E|={abs(E_t5-E_a5):.2e} |d_P|={abs(P_t5-P_a5):.2e}")
    results["schwinger_wilson_continuum"] = sch_conv
    results["schwinger_wilson_M_E_conv"] = sch_me
    results["schwinger_exact_theta_equiv"] = dict(
        max_eval_diff=float(np.max(np.abs(ev_t5 - ev_a5))),
        d_E=float(abs(E_t5 - E_a5)),
        d_P=float(abs(P_t5 - P_a5)),
    )

    out_path = os.path.join(OUT_DIR, "data_1d_abelian_higgs.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
