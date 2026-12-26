"""Verify the EXACT normalization factor of our helical EDQNM3 transfer formula
against a direct Monte-Carlo ensemble integration of the exact stochastic
Langevin ODEs for a single isolated triad (k, p, q) with k + p + q = 0!
This catches ANY factor-of-2, sign, or complex-conjugate error unambiguously."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from verify_helical_edqnm import helical_vec, M_coeff


def run_triad_mc(Omega=5.0, eta_k=1.0, eta_p=1.2, eta_q=0.9,
                 sigma_p=1.0, sigma_q=1.3, sigma_k=0.5,
                 dt=0.002, nsteps=80000, nens=200, seed=0):
    """Integrate the exact 3-mode rotating NS Langevin system:
       db_v^s/dt + (i w_v^s + eta_v) b_v^s = 2 sum_{s1,s2} M_{v,v1,v2}^{s,s1,s2} b_{v1}^{s1*} b_{v2}^{s2*} + f_v^s
    where <f_v^s(t) f_v^{s'*}(t')> = 2 eta_v q_v^0 delta_{ss'} delta(t-t'),
    so in the linear (small-coupling) limit <|b_v^s|^2> = q_v^0!
    Scale M by eps=0.05 so the QN closure is asymptotically EXACT at O(eps^2)!"""
    rng = np.random.default_rng(seed)
    k = np.array([3., 0., 0.])
    p = np.array([-1., 2., 3.])
    q = -(k + p)
    vecs = [k, p, q]
    etas = np.array([eta_k, eta_p, eta_q])
    q0 = np.array([sigma_k, sigma_p, sigma_q])
    eps = 0.05  # weak nonlinearity so QN exact to O(eps^4) relative error O(eps^2)~0.25%!

    # Precompute frequencies and coupling tensors M[a, s, s1, s2]
    w = np.zeros((3, 2))
    M = np.zeros((3, 2, 2, 2), dtype=complex)
    ss = [+1, -1]
    for a in range(3):
        va, vb, vc = vecs[a], vecs[(a + 1) % 3], vecs[(a + 2) % 3]
        na = np.linalg.norm(va)
        for ia, sa in enumerate(ss):
            w[a, ia] = -2.0 * Omega * sa * va[2] / na
            for ib, sb in enumerate(ss):
                for ic, sc in enumerate(ss):
                    M[a, ia, ib, ic] = eps * 2.0 * M_coeff(va, vb, vc, sa, sb, sc)

    # Exact linear integrating factor for exp(-(eta + i w) dt)
    lin = np.exp(-(etas[:, None] + 1j * w) * dt)
    # Exact OU variance per step: q0 * (1 - exp(-2 eta dt))
    noise_std = np.sqrt(q0[:, None] * (1.0 - np.exp(-2.0 * etas[:, None] * dt)) / 2.0)

    b = np.zeros((nens, 3, 2), dtype=complex)
    for a in range(3):
        b[:, a, :] = np.sqrt(q0[a] / 2.0) * (rng.normal(size=(nens, 2)) + 1j * rng.normal(size=(nens, 2)))

    # Accumulate steady-state <|b_k^s|^2> and <b_k^+ b_k^{-*}> and exact nonlinear transfer T_a^{s1,s2}
    burn = nsteps // 4
    Q_acc = np.zeros((3, 2, 2), dtype=complex)
    T_acc = np.zeros((3, 2, 2), dtype=complex)
    nsamp = 0

    def nl_rhs(state):
        out = np.zeros_like(state)
        for a in range(3):
            b1 = np.conj(state[:, (a + 1) % 3, :])  # (nens, 2)
            b2 = np.conj(state[:, (a + 2) % 3, :])  # (nens, 2)
            out[:, a, :] = np.einsum("ijk,ej,ek->ei", M[a], b1, b2)
        return out

    for step in range(nsteps):
        # RK2 (Heun) for NL in interaction picture + exact OU noise
        k1 = nl_rhs(b)
        b_pred = (b + dt * k1) * lin[None, :, :]
        k2 = nl_rhs(b_pred)
        noise = noise_std[None, :, :] * (rng.normal(size=(nens, 3, 2)) + 1j * rng.normal(size=(nens, 3, 2)))
        b = b * lin[None, :, :] + 0.5 * dt * (k1 * lin[None, :, :] + k2) + noise
        if step >= burn and step % 4 == 0:
            nl = nl_rhs(b)
            # d(b^{s1} b^{s2*})/dt |_NL = nl^{s1} b^{s2*} + b^{s1} nl^{s2*}
            Q_acc += np.einsum("eai,eaj->aij", b, np.conj(b)) / nens
            T_acc += np.einsum("eai,eaj->aij", nl, np.conj(b)) / nens + np.einsum("eai,eaj->aij", b, np.conj(nl)) / nens
            nsamp += 1

    Q_mc = Q_acc / nsamp
    T_mc = T_acc / nsamp

    # Now compute our analytical EDQNM3 prediction on the EXACT measured Q_mc!
    Gamma = eta_k + eta_p + eta_q
    T_th = np.zeros((3, 2, 2), dtype=complex)
    for a in range(3):
        b_i, c_i = (a + 1) % 3, (a + 2) % 3
        for s1 in range(2):
            for s2 in range(2):
                val = 0.0j
                for sb in range(2):
                    for sc in range(2):
                        # M_eff = M[a] already includes eps * 2!
                        # Contraction of <b_{b'}^* b_{c'}^* b_b^* b_c^*> with M_eff[a]:
                        # Note M[a] has factor 2 (for (b,c) and (c,b)), so single contraction gives 1*M_eff*Q*Q!
                        # Double check: in sum_{b,c}, (p,q) and (q,p) are ALREADY summed into M_eff = 2 M.
                        # So QN source for <b_a^{s2*} b_b^{sb*} b_c^{sc*}> uses SINGLE M_eff (no extra 2)!
                        denom = Gamma - 1j * (w[a, s2] + w[b_i, sb] + w[c_i, sc])
                        qn = 0.0j
                        for sbp in range(2):
                            for scp in range(2):
                                qn += np.conj(M[a, s2, sbp, scp]) * Q_mc[b_i, sbp, sb] * Q_mc[c_i, scp, sc]
                        for scp in range(2):
                            for s2p in range(2):
                                qn += np.conj(M[b_i, sb, scp, s2p]) * Q_mc[c_i, scp, sc] * Q_mc[a, s2p, s2]
                        for s2p in range(2):
                            for sbp in range(2):
                                qn += np.conj(M[c_i, sc, s2p, sbp]) * Q_mc[a, s2p, s2] * Q_mc[b_i, sbp, sb]
                        val += M[a, s1, sb, sc] * qn / denom
                T_th[a, s1, s2] = val
        T_th[a] = T_th[a] + T_th[a].conj().T

    print(f"Triad MC vs EDQNM3 (Omega={Omega}, eps={eps}, Gamma={Gamma}):")
    for a, nm in enumerate(["k (slow)", "p (wave)", "q (wave)"]):
        dE_mc = 0.5 * np.trace(T_mc[a]).real / eps**2
        dE_th = 0.5 * np.trace(T_th[a]).real / eps**2
        dZ_mc = T_mc[a, 0, 1].real / eps**2
        dZ_th = T_th[a, 0, 1].real / eps**2
        print(f"  {nm}: dE  MC={dE_mc:+.5f}, TH={dE_th:+.5f}, ratio={dE_mc/dE_th:.4f} | "
              f"dZ  MC={dZ_mc:+.5f}, TH={dZ_th:+.5f}, ratio={dZ_mc/dZ_th if abs(dZ_th)>1e-8 else 0:.4f}")
    # Also check with Z_W dropped (diagonal Q_p, Q_q) and pure Lorentzian!
    Q_diag = [Q_mc[0].copy(), np.diag(np.diag(Q_mc[1])), np.diag(np.diag(Q_mc[2]))]
    T_lor = np.zeros((2, 2), dtype=complex)
    for s1 in range(2):
        for s2 in range(2):
            val = 0.0j
            for sb in range(2):
                for sc in range(2):
                    dw = w[0, s2] + w[1, sb] + w[2, sc]
                    L = Gamma / (Gamma**2 + dw**2)
                    qn = np.conj(M[0, s2, sb, sc]) * Q_diag[1][sb, sb] * Q_diag[2][sc, sc]
                    for s2p in range(2):
                        qn += np.conj(M[1, sb, sc, s2p]) * Q_diag[2][sc, sc] * Q_diag[0][s2p, s2]
                        qn += np.conj(M[2, sc, s2p, sb]) * Q_diag[0][s2p, s2] * Q_diag[1][sb, sb]
                    val += M[0, s1, sb, sc] * qn * L
            T_lor[s1, s2] = val
    T_lor = T_lor + T_lor.conj().T
    print(f"  Pure-Lorentzian (no Z_W, k_z=0): dE_th={0.5*np.trace(T_lor).real/eps**2:+.5f}, dZ_th={T_lor[0,1].real/eps**2:+.5f}")
    # Wait: check exact factor in QN! Is it 1*M_eff or 0.5*M_eff? The ratio above tells us IMMEDIATELY!


if __name__ == "__main__":
    run_triad_mc(Omega=5.0, seed=1)
    run_triad_mc(Omega=0.0, seed=2)
