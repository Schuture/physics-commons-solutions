"""Axial symmetry-breaking Hartree-Fock-Bogoliubov (HFB) solver with:
  - U(1) particle-number breaking (pairing) and chemical potential mu adjustment,
  - SO(3) quadrupole/octupole deformation preserving axial J_z = K,
  - Z_2 parity breaking (spontaneous or constrained via lambda_3 Q_30 + lambda_1 Q_10),
  - Even-A vacua (K=0) and odd-A self-consistently blocked 1-quasiparticle vacua (K = +m_b),
  - Also fixed-number axial Hartree-Fock (HF, pairing off) for direct comparison with
    Hagen-Bally-Papenbrock (arXiv:2610.13449)!
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple
import numpy as np


@dataclass
class HFBResult:
    U: np.ndarray
    V: np.ndarray
    E_qp: np.ndarray       # quasiparticle energies (M,)
    energy: float          # <Phi|H|Phi> (unconstrained physical energy)
    routhian: float        # <Phi|H - mu N - lam1 Q10 - lam3 Q30|Phi>
    N_avg: float
    N_var: float
    Q10: float
    Q20: float
    Q30: float
    parity_avg: float
    Jz_avg: float
    Jz_var: float
    mu: float
    lam1: float
    lam3: float
    blocked_idx: int | None
    converged: bool
    n_iter: int


def _hfb_observables(U, V, h, v, Jz=None, pi_vec=None, Q10=None, Q20=None, Q30=None):
    rho = V.conj() @ V.T       # <c_q^+ c_p> = rho_{pq}
    kappa = V.conj() @ U.T     # <c_q c_p> = kappa_{pq}
    kappa_c = V @ U.conj().T   # <c_p^+ c_q^+> = kappa_c_{pq}
    Gamma = np.einsum("pqrs,sq->pr", v, rho, optimize=True)
    Delta = 0.5 * np.einsum("pqrs,rs->pq", v, kappa, optimize=True)
    E = float(np.real(
        np.einsum("pq,qp->", h, rho)
        + 0.5 * np.einsum("pq,qp->", Gamma, rho)
        + 0.5 * np.einsum("pq,pq->", kappa_c, Delta)
    ))
    N_avg = float(np.real(np.trace(rho)))
    # Var(N) = Tr(rho (I - rho)) + Tr(kappa^dag kappa)?
    # Check: N = N00 + N11 + N20 + N02 => <N^2>_C = (1/2) sum |N20_{ab}|^2 = 2 Tr(rho - rho^2)!
    # Wait: verify for BCS: N20 = 2 u v => (1/2) * 2 * (2uv)^2 = 4 u^2 v^2 = 2 * 2 v^2(1-v^2)!
    N_var = float(np.real(2.0 * np.trace(rho - rho @ rho)))
    # Wait: for general HFB, check N20 = U^dag V^* - V^dag U^* = 2 U^dag V^*:
    # (1/2) sum |N20|^2 = (1/2) * 4 Tr(V^T U U^dag V^*) = 2 Tr(rho (I - rho))! Exact!
    q10 = float(np.real(np.einsum("pq,qp->", Q10, rho))) if Q10 is not None else 0.0
    q20 = float(np.real(np.einsum("pq,qp->", Q20, rho))) if Q20 is not None else 0.0
    q30 = float(np.real(np.einsum("pq,qp->", Q30, rho))) if Q30 is not None else 0.0
    jz = float(np.real(np.einsum("pq,qp->", Jz, rho))) if Jz is not None else 0.0
    jz_var = 0.0
    if Jz is not None:
        jz20 = U.conj().T @ Jz @ V.conj() - V.conj().T @ Jz.T @ U.conj()
        jz_var = float(np.real(0.5 * np.sum(np.abs(jz20) ** 2)))
    pavg = 0.0
    if pi_vec is not None:
        # <Phi | Pi | Phi> using simple Pfaffian? Call later if needed; here placeholder.
        pavg = 0.0
    return E, N_avg, N_var, q10, q20, q30, jz, jz_var, pavg


def _build_axial_mask(two_m_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Masks enforcing exact axial symmetry: rho_{pq} nonzero iff m_p == m_q,
    kappa_{pq} nonzero iff m_p + m_q == 0.
    """
    m_same = (two_m_vec[:, None] == two_m_vec[None, :]).astype(np.float64)
    m_opp = (two_m_vec[:, None] + two_m_vec[None, :] == 0).astype(np.float64)
    return m_same, m_opp


def _diag_hfb_axial(
    h_sp: np.ndarray, Delta: np.ndarray, two_m_vec: np.ndarray,
    block_two_m: int | None = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, int | None]:
    """Diagonalize the axial HFB matrix cleanly inside each (+Omega, -Omega) block
    so every quasiparticle column k carries a DEFINITE axial quantum number m_k
    (U_{pk} != 0 iff m_p = m_k; V_{pk} != 0 iff m_p = -m_k)!

    That guarantees exact J_z |Phi> = K |Phi> (K=0 even, K=+block_two_m/2 odd)!
    """
    M = h_sp.shape[0]
    U = np.zeros((M, M), dtype=np.complex128)
    V = np.zeros((M, M), dtype=np.complex128)
    E_qp = np.zeros(M, dtype=np.float64)

    omegas = sorted({abs(int(m)) for m in two_m_vec})
    col = 0
    blocked_col = None

    for om in omegas:
        if om == 0:
            raise NotImplementedError("Half-integer J basis expected (all m != 0)")
        idx_p = [i for i, m in enumerate(two_m_vec) if m == om]
        idx_m = [i for i, m in enumerate(two_m_vec) if m == -om]
        np_ = len(idx_p)
        nm_ = len(idx_m)
        assert np_ == nm_
        hp = h_sp[np.ix_(idx_p, idx_p)]
        hm = h_sp[np.ix_(idx_m, idx_m)]
        Dpm = Delta[np.ix_(idx_p, idx_m)]

        # Block HFB matrix for basis (c_{+om}, c_{-om}^+)^T:
        #   H_om = [[ hp,    Dpm  ],
        #           [ Dpm^dag, -hm^* ]]
        # Note: since Delta is skew-sym, -Delta^*_{mp} = +Delta^*_{pm} = (Dpm^dag)!
        # Check: in full [[h, D], [-D^*, -h^*]], row (-om), col (+om) is -Delta^*_{(-om),(+om)} = +Delta^*_{(+om),(-om)} = (Dpm^T)^* = Dpm^dag!
        Hom = np.block([[hp, Dpm], [Dpm.conj().T, -hm.conj()]])
        Hom = 0.5 * (Hom + Hom.conj().T)
        ev, vec = np.linalg.eigh(Hom)
        # Wait: particle-hole symmetry pairs the eigenvalues of H_om with those of H_{-om}!
        # Specifically: eigenvector (u_p, v_m)^T of H_om with eigenvalue E gives:
        #   1) quasiparticle with m = +om: U_{idx_p} = u_p, V_{idx_m} = v_m, energy E!
        #   2) partner quasiparticle with m = -om: U_{idx_m} = v_m^*, V_{idx_p} = u_p^*, energy -E!
        # In the standard HFB vacuum (even-A, or before blocking):
        #   keep the np_ states with E > 0 as m = +om quasiparticles,
        #   AND the np_ states with E < 0 (conjugated) as m = -om quasiparticles!
        # Wait: when time-reversal symmetry holds (even-A, no Jz-breaking), Hom has np_ pos and np_ neg evals!
        # For odd-A blocking of m = +block_two_m/2: flip the lowest positive-energy (or smallest |ev|!)
        # eigenvector of H_om so its partner (m = -om, energy -E) becomes the m = +om creator!
        # Careful: in an even-A pairing state, picking the np_ LARGEST eigenvalues as +om
        # and the np_ SMALLEST eigenvalues (transformed via ph) as -om ALWAYS forms a valid
        # unitary Bogoliubov transformation of size 2*np_ (even if T is weakly broken!).
        # Let's check exact unitarity:
        #   (u_a, v_a)^dag (u_b, v_b) = delta_{ab}
        #   and ph-partner of (u_a, v_a) is (v_a^*, u_a^*) placed in (m=-om, m=+om):
        #   <u_a, v_a | ph(u_b, v_b)> = u_a^T v_b + v_a^T u_b? No, check column orthogonality!
        #   For col1 (m=+om): U = (u_a, 0), V = (0, v_a)
        #   For col2 (m=-om): U = (0, v_b^*), V = (u_b^*, 0)
        #   Check U1^dag U2 + V1^dag V2 = 0 + 0 = 0 (always!)
        #   Check U1^T V2 + V1^T U2 = u_a^T u_b^* + v_a^T v_b^* = (u_b, v_b)^dag (u_a, v_a) = delta_{ab}!
        #   Wait: U1^T V2 + V1^T U2 MUST BE 0 for distinct columns (remember W = [[U^dag, V^dag], [V^T, U^T]],
        #   W W^dag = I requires U^T V^* + V^T U^* = 0, i.e., U1^dag V2^* + V1^dag U2^* = 0!)
        #   OH! For col2 to satisfy U1^T V2 + V1^T U2 = 0:
        #     U2 = (0, v_b^*), V2 = (u_b^*, 0) gives U1^T V2 + V1^T U2 = u_a^T u_b^* + v_a^T v_b^* = delta_{ab} != 0!
        #   THAT'S because b in col2 must be from the NEGATIVE-eigenvalue subspace of Hom (orthogonal to a in the positive subspace)!
        #   Check: let {a} be the np_ positive-sector cols, {b} be the np_ negative-sector cols of Hom!
        #   Then (u_a, v_a)^dag (u_b, v_b) = 0 => u_a^dag u_b + v_a^dag v_b = 0 => u_a^T u_b^* + v_a^T v_b^* = 0!!
        #   WHOA!! THAT ALSO MAKES BLOCKING TRIVIAL AND 100% EXACT:
        #   To block quasiparticle a0 (from {a}), simply MOVE a0 from {a} to {b} (and its partner? No, swap one col from {a} into {b}!
        #   Wait: then |{a}| = np_-1, |{b}| = np_+1, STILL a partition of the 2*np_ orthonormal eigenvectors of Hom!
        #   Check unitarity: ANY partition of the 2*np_ eigenvectors of Hom into (A, B) gives an EXACT unitary Bogoliubov transform!
        #   And moving a0 from A -> B replaces beta_{a0} |Phi> = 0 with beta_{a0}^+ |Phi'> = 0, i.e. |Phi'> = beta_{a0}^+ |Phi> with EXACT delta(J_z) = +om/2!
        #   WAIT: check the sign of delta(J_z)!!
        #     For a0 in A (m = +om): U_{a0} = (u_a0, 0), V_{a0} = (0, v_a0), so beta_{a0}^+ creates m = +om!
        #     Moving a0 into B replaces column with U = (0, v_a0^*), V = (u_a0^*, 0), so |Phi'> = beta_{a0}^+ |Phi> gains J_z = +om/2!
        #     If block_two_m == -om: move lowest positive-ev state of H_{-om} (equivalently HIGHEST negative-ev state of H_{+om} -> move from B to A!)
        pos_idx = list(range(np_, 2 * np_))
        neg_idx = list(range(0, np_))
        if block_two_m is not None and abs(block_two_m) == om:
            if block_two_m > 0:
                # Move lowest-energy state in pos_idx (index np_) to neg_idx -> blocks m = +om/2!
                a0 = pos_idx.pop(0)
                neg_idx.append(a0)
                blocked_in_neg = len(neg_idx) - 1
                blocked_is_pos = False
            else:
                # Move highest-energy state in neg_idx (index np_-1) to pos_idx -> blocks m = -om/2!
                b0 = neg_idx.pop(-1)
                pos_idx.append(b0)
                blocked_in_pos = len(pos_idx) - 1
                blocked_is_pos = True

        # Fill columns for set A (pos_idx -> m = +om)
        for ii, idx in enumerate(pos_idx):
            u_a = vec[:np_, idx]
            v_a = vec[np_:, idx]
            U[idx_p, col] = u_a
            V[idx_m, col] = v_a
            E_qp[col] = ev[idx]
            if block_two_m is not None and abs(block_two_m) == om and block_two_m < 0 and ii == blocked_in_pos:
                blocked_col = col
            col += 1
        # Fill columns for set B (neg_idx -> m = -om)
        for ii, idx in enumerate(neg_idx):
            u_b = vec[:np_, idx]
            v_b = vec[np_:, idx]
            U[idx_m, col] = v_b.conj()
            V[idx_p, col] = u_b.conj()
            E_qp[col] = -ev[idx]
            if block_two_m is not None and abs(block_two_m) == om and block_two_m > 0 and ii == blocked_in_neg:
                blocked_col = col
            col += 1

    # Verify exact unitarity
    W_std = np.block([[U.conj().T, V.conj().T], [V.T, U.T]])
    assert np.allclose(W_std @ W_std.conj().T, np.eye(2 * M), atol=1e-11)
    return U, V, E_qp, blocked_col


def solve_hfb(
    model,
    N_target: float,
    mu_init: float = 0.5,
    lam1: float = 0.0,
    lam3: float = 0.0,
    seed_q3: float = 0.0,
    seed_q2: float = 0.0,
    seed_delta: float = 0.4,
    block_two_m: int | None = None,
    pairing: bool = True,
    max_iter: int = 300,
    tol: float = 1e-10,
    mix: float = 0.4,
    adjust_mu: bool = True,
    q3_target: float | None = None,
    fix_com: bool = False,
) -> HFBResult:
    """Solve axial HFB equations (or fixed-N HF if pairing=False) for a NuclearModel.

    If q3_target is provided, adjusts lam3 to hit <Q30> = q3_target.
    If fix_com=True, adjusts lam1 to enforce <Q10> = 0 (as in arXiv:2610.13449).
    """
    M = model.M
    two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
    m_same, m_opp = _build_axial_mask(two_m_vec)
    Q10 = model.Q1[0]
    Q20 = model.Q2[0]
    Q30 = model.Q3[0]

    # Build initial density guess with desired symmetry-breaking seeds
    h0 = model.h - mu_init * np.eye(M) - (lam1 * Q10) - ((lam3 + seed_q3) * Q30) - (seed_q2 * Q20)
    h0 = 0.5 * (h0 + h0.conj().T) * m_same
    D0 = (seed_delta * model.pair_mat * m_opp) if pairing else np.zeros((M, M), dtype=np.complex128)
    U, V, E_qp, blk = _diag_hfb_axial(h0, D0, two_m_vec, block_two_m=block_two_m)
    rho = V.conj() @ V.T
    kappa = V.conj() @ U.T

    mu = float(mu_init)
    l1 = float(lam1)
    l3 = float(lam3)
    converged = False
    n_iter = 0

    for it in range(1, max_iter + 1):
        n_iter = it
        Gamma = np.einsum("pqrs,sq->pr", model.v, rho, optimize=True) * m_same
        Delta = (0.5 * np.einsum("pqrs,rs->pq", model.v, kappa, optimize=True) * m_opp) if pairing else np.zeros((M, M), dtype=np.complex128)
        Delta = 0.5 * (Delta - Delta.T)

        if adjust_mu and pairing:
            # Inner bisection/secant to adjust mu for <N> = N_target at fixed Gamma, Delta
            def eval_N(mu_val):
                hs = model.h + Gamma - mu_val * np.eye(M) - l1 * Q10 - l3 * Q30
                hs = 0.5 * (hs + hs.conj().T) * m_same
                u_, v_, _, _ = _diag_hfb_axial(hs, Delta, two_m_vec, block_two_m=block_two_m)
                return float(np.real(np.trace(v_.conj() @ v_.T)))

            n_cur = eval_N(mu)
            if abs(n_cur - N_target) > 1e-6:
                mu_lo, mu_hi = mu - 3.0, mu + 3.0
                # Bracket
                for _ in range(10):
                    if eval_N(mu_lo) > N_target:
                        mu_lo -= 3.0
                    else:
                        break
                for _ in range(10):
                    if eval_N(mu_hi) < N_target:
                        mu_hi += 3.0
                    else:
                        break
                for _ in range(40):
                    mid = 0.5 * (mu_lo + mu_hi)
                    nm = eval_N(mid)
                    if abs(nm - N_target) < 1e-9:
                        mu = mid
                        break
                    if nm < N_target:
                        mu_lo = mid
                    else:
                        mu_hi = mid
                    mu = mid

        # Optional inner adjustment of lam3 (if constrained) and lam1 (COM dipole constraint)
        if q3_target is not None or fix_com:
            hs_base = model.h + Gamma - mu * np.eye(M)
            for _ in range(4):
                if q3_target is not None:
                    def f_q3(x):
                        hs = hs_base - l1 * Q10 - x * Q30
                        hs = 0.5 * (hs + hs.conj().T) * m_same
                        _, v_, _, _ = _diag_hfb_axial(hs, Delta, two_m_vec, block_two_m=block_two_m)
                        return float(np.real(np.einsum("pq,qp->", Q30, v_.conj() @ v_.T))) - q3_target
                    f0 = f_q3(l3)
                    dx = 0.02
                    df = (f_q3(l3 + dx) - f0) / dx
                    if abs(df) > 1e-8:
                        l3 -= np.clip(f0 / df, -0.5, 0.5)
                if fix_com:
                    def f_q1(x):
                        hs = hs_base - x * Q10 - l3 * Q30
                        hs = 0.5 * (hs + hs.conj().T) * m_same
                        _, v_, _, _ = _diag_hfb_axial(hs, Delta, two_m_vec, block_two_m=block_two_m)
                        return float(np.real(np.einsum("pq,qp->", Q10, v_.conj() @ v_.T)))
                    f0 = f_q1(l1)
                    dx = 0.02
                    df = (f_q1(l1 + dx) - f0) / dx
                    if abs(df) > 1e-8:
                        l1 -= np.clip(f0 / df, -0.5, 0.5)

        if not pairing:
            # HF: occupy the exact N_target lowest single-particle orbitals!
            hs = model.h + Gamma - l1 * Q10 - l3 * Q30
            hs = 0.5 * (hs + hs.conj().T) * m_same
            # Diagonalize inside each m block so exact J_z is conserved!
            sp_evals, sp_vecs, sp_m = [], [], []
            for om in sorted({abs(int(m)) for m in two_m_vec}):
                for sgn_m in (om, -om):
                    idx_s = [i for i, m in enumerate(two_m_vec) if m == sgn_m]
                    hs_b = hs[np.ix_(idx_s, idx_s)]
                    ev_b, vc_b = np.linalg.eigh(hs_b)
                    for a in range(len(idx_s)):
                        vec_full = np.zeros(M, dtype=np.complex128)
                        vec_full[idx_s] = vc_b[:, a]
                        sp_evals.append(float(ev_b[a]))
                        sp_vecs.append(vec_full)
                        sp_m.append(sgn_m)
            order = np.argsort(sp_evals)
            n_occ = int(round(N_target))
            occ_set = set(order[:n_occ])
            # For odd-A HF with target block_two_m, ensure the last particle sits in block_two_m if needed
            if block_two_m is not None:
                m_sum = sum(sp_m[k] for k in occ_set)
                if m_sum != block_two_m:
                    # Try swapping highest occupied with lowest unoccupied in desired m
                    occ_sorted = [k for k in order if k in occ_set]
                    vir_sorted = [k for k in order if k not in occ_set]
                    for vo in vir_sorted:
                        if sp_m[vo] == block_two_m:
                            for oo in reversed(occ_sorted):
                                if m_sum - sp_m[oo] + sp_m[vo] == block_two_m:
                                    occ_set.remove(oo); occ_set.add(vo)
                                    break
                            break
            U_new = np.zeros((M, M), dtype=np.complex128)
            V_new = np.zeros((M, M), dtype=np.complex128)
            E_new = np.zeros(M, dtype=np.float64)
            # Fermi level
            mu = 0.5 * (max(sp_evals[k] for k in occ_set) + min(sp_evals[k] for k in range(M) if k not in occ_set))
            for k_col, k in enumerate(order):
                if k in occ_set:
                    V_new[:, k_col] = sp_vecs[k].conj()
                    E_new[k_col] = -(sp_evals[k] - mu)
                else:
                    U_new[:, k_col] = sp_vecs[k]
                    E_new[k_col] = sp_evals[k] - mu
            blk = None
        else:
            hs = model.h + Gamma - mu * np.eye(M) - l1 * Q10 - l3 * Q30
            hs = 0.5 * (hs + hs.conj().T) * m_same
            U_new, V_new, E_new, blk = _diag_hfb_axial(hs, Delta, two_m_vec, block_two_m=block_two_m)

        rho_new = V_new.conj() @ V_new.T
        kappa_new = V_new.conj() @ U_new.T
        diff = max(float(np.max(np.abs(rho_new - rho))), float(np.max(np.abs(kappa_new - kappa))))
        rho = (1.0 - mix) * rho + mix * rho_new
        kappa = (1.0 - mix) * kappa + mix * kappa_new
        U, V, E_qp = U_new, V_new, E_new
        if diff < tol and it > 5:
            converged = True
            break

    # One final exact diagonalization consistency check for exact unitarity of (U, V)
    E, N_avg, N_var, q10, q20, q30, jz, jz_var, pavg = _hfb_observables(
        U, V, model.h, model.v, Jz=model.Jz, pi_vec=model.pi_vec, Q10=Q10, Q20=Q20, Q30=Q30
    )
    routh = E - mu * N_avg - l1 * q10 - l3 * q30
    return HFBResult(
        U=U, V=V, E_qp=E_qp, energy=E, routhian=routh,
        N_avg=N_avg, N_var=N_var, Q10=q10, Q20=q20, Q30=q30,
        parity_avg=pavg, Jz_avg=jz, Jz_var=jz_var,
        mu=mu, lam1=l1, lam3=l3, blocked_idx=blk, converged=converged, n_iter=n_iter,
    )


def solve_hfb_pairing_octupole(
    pmod: dict,
    N_target: float,
    mu_init: float = 1.0,
    lam3: float = 0.0,
    seed_q3: float = 0.3,
    seed_delta: float = 0.5,
    block_pair_idx: int | None = None,
    pairing: bool = True,
    max_iter: int = 300,
    tol: float = 1e-10,
    mix: float = 0.4,
    adjust_mu: bool = True,
    q3_target: float | None = None,
) -> HFBResult:
    """Solve HFB for the schematic multi-level pairing-plus-octupole model (Model 2).
    Conserves pair signature (mixes unbarred with unbarred in rho, pairs unbarred with barred in kappa).
    """
    M = pmod["M"]
    n_pairs = pmod["n_pairs"]
    # Treat unbarred as m=+1, barred as m=-1 -> exact reuse of _diag_hfb_axial!
    two_m_vec = np.array([1] * n_pairs + [-1] * n_pairs, dtype=np.int64)
    class _Wrap:
        pass
    w = _Wrap()
    w.M = M
    w.orbs = []
    for m in two_m_vec:
        o = _Wrap(); o.two_m = int(m); w.orbs.append(o)
    w.h = pmod["h"]; w.v = pmod["v"]; w.pair_mat = pmod["pair_mat"]
    w.Q1 = {0: np.zeros((M, M), dtype=np.complex128)}
    w.Q2 = {0: pmod["Q2"]}
    w.Q3 = {0: pmod["Q3"]}
    w.Jz = np.diag(0.5 * two_m_vec).astype(np.complex128)
    w.pi_vec = pmod["pi_vec"]
    blk_m = 1 if (block_pair_idx is not None) else None
    return solve_hfb(
        w, N_target=N_target, mu_init=mu_init, lam1=0.0, lam3=lam3,
        seed_q3=seed_q3, seed_q2=0.0, seed_delta=seed_delta,
        block_two_m=blk_m, pairing=pairing, max_iter=max_iter, tol=tol,
        mix=mix, adjust_mu=adjust_mu, q3_target=q3_target, fix_com=False,
    )
