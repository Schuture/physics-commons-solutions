"""Axial symmetry-breaking Hartree-Fock-Bogoliubov (HFB) solver with:
  - U(1) particle-number breaking (pairing) and chemical potential mu adjustment,
  - SO(3) quadrupole/octupole deformation preserving axial J_z = K,
  - Z_2 parity breaking (spontaneous or constrained via lambda_3 Q_30 + lambda_1 Q_10),
  - Even-A vacua (K=0) and odd-A self-consistently blocked 1-quasiparticle vacua (K = +m_b),
  - Bracketed root-finding (Brent's method) for (mu, lam3, lam1) constraints with explicit
    constraint-residual verification in the convergence test,
  - Direct constrained energy minimization (`solve_hfb_direct`) on the axial Bogoliubov
    Grassmannian manifold for non-convex / orbital-crossing odd-A blocked regimes where
    linear-multiplier SCF fails or lands on higher-energy saddle points,
  - Fixed-number axial Hartree-Fock (HF, pairing off) with proper HF occupation inside
    the constraint solver for direct comparison with Hagen-Bally-Papenbrock (arXiv:2610.13449).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, List, Tuple
import numpy as np
from scipy.optimize import brentq, minimize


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
    constraint_err: float = 0.0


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
    N_var = float(np.real(2.0 * np.trace(rho - rho @ rho)))
    q10 = float(np.real(np.einsum("pq,qp->", Q10, rho))) if Q10 is not None else 0.0
    q20 = float(np.real(np.einsum("pq,qp->", Q20, rho))) if Q20 is not None else 0.0
    q30 = float(np.real(np.einsum("pq,qp->", Q30, rho))) if Q30 is not None else 0.0
    jz = float(np.real(np.einsum("pq,qp->", Jz, rho))) if Jz is not None else 0.0
    jz_var = 0.0
    if Jz is not None:
        jz20 = U.conj().T @ Jz @ V.conj() - V.conj().T @ Jz.T @ U.conj()
        jz_var = float(np.real(0.5 * np.sum(np.abs(jz20) ** 2)))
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
    block_ref_vec: np.ndarray | None = None,
    block_rank: int = 0,
    return_block_vec: bool = False,
):
    """Diagonalize the axial HFB matrix cleanly inside each (+Omega, -Omega) block
    so every quasiparticle column k carries a DEFINITE axial quantum number m_k
    (U_{pk} != 0 iff m_p = m_k; V_{pk} != 0 iff m_p = -m_k).

    That guarantees exact J_z |Phi> = K |Phi> (K=0 even, K=+block_two_m/2 odd).
    If block_ref_vec is supplied, selects the blocked quasiparticle by maximum overlap.
    """
    M = h_sp.shape[0]
    U = np.zeros((M, M), dtype=np.complex128)
    V = np.zeros((M, M), dtype=np.complex128)
    E_qp = np.zeros(M, dtype=np.float64)

    omegas = sorted({abs(int(m)) for m in two_m_vec})
    col = 0
    blocked_col = None
    blocked_vec_out = None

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

        Hom = np.block([[hp, Dpm], [Dpm.conj().T, -hm.conj()]])
        Hom = 0.5 * (Hom + Hom.conj().T)
        ev, vec = np.linalg.eigh(Hom)
        pos_idx = list(range(np_, 2 * np_))
        neg_idx = list(range(0, np_))
        if block_two_m is not None and abs(block_two_m) == om:
            if block_two_m > 0:
                if block_ref_vec is not None and len(block_ref_vec) == 2 * np_:
                    ovs = [abs(np.vdot(block_ref_vec, vec[:, idx])) for idx in pos_idx]
                    pick = int(np.argmax(ovs))
                else:
                    pick = min(max(0, block_rank), len(pos_idx) - 1)
                a0 = pos_idx.pop(pick)
                neg_idx.append(a0)
                blocked_vec_out = vec[:, a0].copy()
                blocked_in_neg = len(neg_idx) - 1
            else:
                if block_ref_vec is not None and len(block_ref_vec) == 2 * np_:
                    ovs = [abs(np.vdot(block_ref_vec, vec[:, idx])) for idx in neg_idx]
                    pick = int(np.argmax(ovs))
                else:
                    pick = max(0, len(neg_idx) - 1 - max(0, block_rank))
                b0 = neg_idx.pop(pick)
                pos_idx.append(b0)
                blocked_vec_out = vec[:, b0].copy()
                blocked_in_pos = len(pos_idx) - 1

        for ii, idx in enumerate(pos_idx):
            u_a = vec[:np_, idx]
            v_a = vec[np_:, idx]
            U[idx_p, col] = u_a
            V[idx_m, col] = v_a
            E_qp[col] = ev[idx]
            if block_two_m is not None and abs(block_two_m) == om and block_two_m < 0 and ii == blocked_in_pos:
                blocked_col = col
            col += 1
        for ii, idx in enumerate(neg_idx):
            u_b = vec[:np_, idx]
            v_b = vec[np_:, idx]
            U[idx_m, col] = v_b.conj()
            V[idx_p, col] = u_b.conj()
            E_qp[col] = -ev[idx]
            if block_two_m is not None and abs(block_two_m) == om and block_two_m > 0 and ii == blocked_in_neg:
                blocked_col = col
            col += 1

    W_std = np.block([[U.conj().T, V.conj().T], [V.T, U.T]])
    assert np.allclose(W_std @ W_std.conj().T, np.eye(2 * M), atol=1e-11)
    if return_block_vec:
        return U, V, E_qp, blocked_col, blocked_vec_out
    return U, V, E_qp, blocked_col


def _diag_hf_axial(
    h_sp: np.ndarray, two_m_vec: np.ndarray, n_occ: int, block_two_m: int | None = None
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, None]:
    """Diagonalize axial Hartree-Fock single-particle Hamiltonian and occupy exact n_occ states."""
    M = h_sp.shape[0]
    sp_evals, sp_vecs, sp_m = [], [], []
    for om in sorted({abs(int(m)) for m in two_m_vec}):
        for sgn_m in (om, -om):
            idx_s = [i for i, m in enumerate(two_m_vec) if m == sgn_m]
            hs_b = h_sp[np.ix_(idx_s, idx_s)]
            ev_b, vc_b = np.linalg.eigh(hs_b)
            for a in range(len(idx_s)):
                vec_full = np.zeros(M, dtype=np.complex128)
                vec_full[idx_s] = vc_b[:, a]
                sp_evals.append(float(ev_b[a]))
                sp_vecs.append(vec_full)
                sp_m.append(sgn_m)
    order = np.argsort(sp_evals)
    occ_set = set(order[:n_occ])
    if block_two_m is not None:
        m_sum = sum(sp_m[k] for k in occ_set)
        if m_sum != block_two_m:
            occ_sorted = [k for k in order if k in occ_set]
            vir_sorted = [k for k in order if k not in occ_set]
            for vo in vir_sorted:
                if sp_m[vo] == block_two_m:
                    for oo in reversed(occ_sorted):
                        if m_sum - sp_m[oo] + sp_m[vo] == block_two_m:
                            occ_set.remove(oo)
                            occ_set.add(vo)
                            break
                    break
    U_new = np.zeros((M, M), dtype=np.complex128)
    V_new = np.zeros((M, M), dtype=np.complex128)
    E_new = np.zeros(M, dtype=np.float64)
    if 0 < n_occ < M:
        mu = 0.5 * (max(sp_evals[k] for k in occ_set) + min(sp_evals[k] for k in range(M) if k not in occ_set))
    else:
        mu = 0.0
    for k_col, k in enumerate(order):
        if k in occ_set:
            V_new[:, k_col] = sp_vecs[k].conj()
            E_new[k_col] = -(sp_evals[k] - mu)
        else:
            U_new[:, k_col] = sp_vecs[k]
            E_new[k_col] = sp_evals[k] - mu
    return U_new, V_new, E_new, mu, None


def _solve_1d_bracketed(
    f: Callable[[float], float],
    x0: float,
    step: float = 0.05,
    max_expand: int = 28,
    xtol: float = 1e-12,
    f_tol: float = 1e-12,
) -> Tuple[float, float, bool]:
    """Solve f(x) = 0 robustly near x0 using incremental bracketing + Brent's method.

    Tries a tiny local secant bracket first (fast when already close to the root),
    then expands incrementally in both directions from x0 so nearby roots are not
    skipped, and finally solves with `scipy.optimize.brentq`.
    """
    f0 = float(f(x0))
    if not np.isfinite(f0):
        return x0, f0, False
    if abs(f0) <= f_tol:
        return x0, f0, True

    # Fast local probe for smooth near-converged steps
    dx = min(1e-4, 0.05 * step)
    fp_loc = float(f(x0 + dx))
    if np.isfinite(fp_loc):
        if abs(fp_loc) <= f_tol:
            return x0 + dx, fp_loc, True
        if np.sign(fp_loc) != np.sign(f0):
            root = float(brentq(f, x0, x0 + dx, xtol=xtol, rtol=1e-12, maxiter=100))
            return root, float(f(root)), True
        df = (fp_loc - f0) / dx
        if abs(df) > 1e-10:
            newton_dx = -f0 / df
            if abs(newton_dx) <= 4.0 * step:
                # Bracket around the predicted root with slight overshoot
                x_try = x0 + 1.25 * newton_dx
                f_try = float(f(x_try))
                if np.isfinite(f_try):
                    if abs(f_try) <= f_tol:
                        return x_try, f_try, True
                    if np.sign(f_try) != np.sign(f0):
                        a, b = (x0, x_try) if x0 < x_try else (x_try, x0)
                        root = float(brentq(f, a, b, xtol=xtol, rtol=1e-12, maxiter=100))
                        return root, float(f(root)), True

    # Incremental symmetric outward bracketing (never skips adjacent sign changes)
    s = step
    xp_prev, fp_prev = x0, f0
    xm_prev, fm_prev = x0, f0
    best_x, best_f = x0, f0
    for _ in range(max_expand):
        xp = x0 + s
        fp = float(f(xp))
        if np.isfinite(fp):
            if abs(fp) < abs(best_f):
                best_x, best_f = xp, fp
            if abs(fp) <= f_tol:
                return xp, fp, True
            if np.sign(fp) != np.sign(fp_prev):
                root = float(brentq(f, xp_prev, xp, xtol=xtol, rtol=1e-12, maxiter=100))
                return root, float(f(root)), True
            xp_prev, fp_prev = xp, fp

        xm = x0 - s
        fm = float(f(xm))
        if np.isfinite(fm):
            if abs(fm) < abs(best_f):
                best_x, best_f = xm, fm
            if abs(fm) <= f_tol:
                return xm, fm, True
            if np.sign(fm) != np.sign(fm_prev):
                root = float(brentq(f, xm, xm_prev, xtol=xtol, rtol=1e-12, maxiter=100))
                return root, float(f(root)), True
            xm_prev, fm_prev = xm, fm

        s *= 1.6

    return best_x, best_f, (abs(best_f) <= 1e-9)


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
    q1_target: float | None = None,
    seed_q1: float = 0.0,
    constraint_tol: float = 1e-8,
    max_inner_iter: int = 20,
    block_max_overlap: bool = False,
    block_rank: int = 0,
    fallback_direct: bool = True,
) -> HFBResult:
    """Solve axial HFB equations (or fixed-N HF if pairing=False) for a NuclearModel.

    If q3_target is provided, adjusts lam3 via bracketed root search to hit <Q30> = q3_target.
    If q1_target is provided (or fix_com=True, which sets q1_target=0.0), adjusts lam1 via
    bracketed root search to enforce <Q10> = q1_target.
    Convergence requires BOTH density/pairing convergence (< tol) AND all active constraint
    residuals <= constraint_tol. If linear-multiplier SCF does not converge on a constrained
    paired HFB problem (e.g., due to odd-A blocked orbital crossing) and fallback_direct=True
    (with M <= 16), automatically falls back to `solve_hfb_direct` to find the lowest
    constrained HFB minimum.
    """
    M = model.M
    two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
    m_same, m_opp = _build_axial_mask(two_m_vec)
    Q10 = model.Q1[0]
    Q20 = model.Q2[0]
    Q30 = model.Q3[0]
    n_occ = int(round(N_target))

    q1_tgt = float(q1_target) if q1_target is not None else (0.0 if fix_com else None)

    # Initial density guess with desired symmetry-breaking seeds
    h0 = (
        model.h
        - mu_init * np.eye(M)
        - ((lam1 + seed_q1) * Q10)
        - ((lam3 + seed_q3) * Q30)
        - (seed_q2 * Q20)
    )
    h0 = 0.5 * (h0 + h0.conj().T) * m_same
    if pairing:
        D0 = seed_delta * model.pair_mat * m_opp
        U, V, E_qp, blk, blk_vec = _diag_hfb_axial(
            h0, D0, two_m_vec, block_two_m=block_two_m, block_rank=block_rank, return_block_vec=True
        )
    else:
        U, V, E_qp, mu_init, blk = _diag_hf_axial(h0, two_m_vec, n_occ, block_two_m=block_two_m)
        blk_vec = None
    rho = V.conj() @ V.T
    kappa = V.conj() @ U.T

    mu = float(mu_init)
    l1 = float(lam1)
    l3 = float(lam3)
    converged = False
    n_iter = 0
    c_err = float("inf")

    for it in range(1, max_iter + 1):
        n_iter = it
        Gamma = np.einsum("pqrs,sq->pr", model.v, rho, optimize=True) * m_same
        Delta = (
            (0.5 * np.einsum("pqrs,rs->pq", model.v, kappa, optimize=True) * m_opp)
            if pairing
            else np.zeros((M, M), dtype=np.complex128)
        )
        Delta = 0.5 * (Delta - Delta.T)
        hs_base = model.h + Gamma
        ref_vec = blk_vec if block_max_overlap else None

        def _rho_at(mu_val: float, l1_val: float, l3_val: float) -> np.ndarray:
            if pairing:
                hs_ = hs_base - mu_val * np.eye(M) - l1_val * Q10 - l3_val * Q30
                hs_ = 0.5 * (hs_ + hs_.conj().T) * m_same
                _, v_, _, _ = _diag_hfb_axial(
                    hs_, Delta, two_m_vec, block_two_m=block_two_m,
                    block_ref_vec=ref_vec, block_rank=block_rank,
                )
            else:
                hs_ = hs_base - l1_val * Q10 - l3_val * Q30
                hs_ = 0.5 * (hs_ + hs_.conj().T) * m_same
                _, v_, _, _, _ = _diag_hf_axial(hs_, two_m_vec, n_occ, block_two_m=block_two_m)
            return v_.conj() @ v_.T

        # Coupled inner bracketed root search for active constraints (mu, lam3, lam1)
        has_constraints = (adjust_mu and pairing) or (q3_target is not None) or (q1_tgt is not None)
        if has_constraints:
            inner_tol = min(1e-11, 0.01 * constraint_tol)
            for _ in range(max_inner_iter):
                inner_err = 0.0
                if adjust_mu and pairing:
                    mu, rN, _ = _solve_1d_bracketed(
                        lambda x: float(np.real(np.trace(_rho_at(x, l1, l3)))) - N_target,
                        mu, step=0.2, xtol=1e-12, f_tol=inner_tol,
                    )
                    inner_err = max(inner_err, abs(rN))
                if q3_target is not None:
                    l3, r3, _ = _solve_1d_bracketed(
                        lambda x: float(np.real(np.einsum("pq,qp->", Q30, _rho_at(mu, l1, x)))) - q3_target,
                        l3, step=0.1, xtol=1e-12, f_tol=inner_tol,
                    )
                    inner_err = max(inner_err, abs(r3))
                if q1_tgt is not None:
                    l1, r1, _ = _solve_1d_bracketed(
                        lambda x: float(np.real(np.einsum("pq,qp->", Q10, _rho_at(mu, x, l3)))) - q1_tgt,
                        l1, step=0.05, xtol=1e-12, f_tol=inner_tol,
                    )
                    inner_err = max(inner_err, abs(r1))
                if inner_err <= inner_tol:
                    break

        if not pairing:
            hs = hs_base - l1 * Q10 - l3 * Q30
            hs = 0.5 * (hs + hs.conj().T) * m_same
            U_new, V_new, E_new, mu, blk = _diag_hf_axial(hs, two_m_vec, n_occ, block_two_m=block_two_m)
        else:
            hs = hs_base - mu * np.eye(M) - l1 * Q10 - l3 * Q30
            hs = 0.5 * (hs + hs.conj().T) * m_same
            U_new, V_new, E_new, blk, blk_vec_new = _diag_hfb_axial(
                hs, Delta, two_m_vec, block_two_m=block_two_m,
                block_ref_vec=ref_vec, block_rank=block_rank, return_block_vec=True,
            )
            if blk_vec_new is not None:
                blk_vec = blk_vec_new

        rho_new = V_new.conj() @ V_new.T
        kappa_new = V_new.conj() @ U_new.T
        diff = max(float(np.max(np.abs(rho_new - rho))), float(np.max(np.abs(kappa_new - kappa))))
        rho = (1.0 - mix) * rho + mix * rho_new
        kappa = (1.0 - mix) * kappa + mix * kappa_new
        U, V, E_qp = U_new, V_new, E_new

        c_err = 0.0
        if adjust_mu and pairing:
            c_err = max(c_err, abs(float(np.real(np.trace(rho_new))) - N_target))
        if q3_target is not None:
            c_err = max(c_err, abs(float(np.real(np.einsum("pq,qp->", Q30, rho_new))) - q3_target))
        if q1_tgt is not None:
            c_err = max(c_err, abs(float(np.real(np.einsum("pq,qp->", Q10, rho_new))) - q1_tgt))

        if diff < tol and c_err <= constraint_tol and it > 5:
            converged = True
            break

    E, N_avg, N_var, q10, q20, q30, jz, jz_var, pavg = _hfb_observables(
        U, V, model.h, model.v, Jz=model.Jz, pi_vec=model.pi_vec, Q10=Q10, Q20=Q20, Q30=Q30
    )
    final_c_err = 0.0
    if adjust_mu and pairing:
        final_c_err = max(final_c_err, abs(N_avg - N_target))
    if q3_target is not None:
        final_c_err = max(final_c_err, abs(q30 - q3_target))
    if q1_tgt is not None:
        final_c_err = max(final_c_err, abs(q10 - q1_tgt))
    converged = bool(converged and (final_c_err <= constraint_tol))

    has_any_constraint = (adjust_mu and pairing) or (q3_target is not None) or (q1_tgt is not None)
    if (not converged) and fallback_direct and pairing and has_any_constraint and M <= 16:
        try:
            res_dir = solve_hfb_direct(
                model,
                N_target=N_target,
                q3_target=q3_target,
                q1_target=q1_tgt,
                fix_com=False,
                block_two_m=block_two_m,
                n_starts=12,
                seed=42,
                constraint_tol=constraint_tol,
            )
            if res_dir.converged and res_dir.constraint_err <= constraint_tol:
                return res_dir
        except Exception:
            pass

    routh = E - mu * N_avg - l1 * q10 - l3 * q30
    return HFBResult(
        U=U, V=V, E_qp=E_qp, energy=E, routhian=routh,
        N_avg=N_avg, N_var=N_var, Q10=q10, Q20=q20, Q30=q30,
        parity_avg=pavg, Jz_avg=jz, Jz_var=jz_var,
        mu=mu, lam1=l1, lam3=l3, blocked_idx=blk,
        converged=converged, n_iter=n_iter, constraint_err=final_c_err,
    )


def solve_hfb_direct(
    model,
    N_target: float,
    q3_target: float | None = None,
    q1_target: float | None = None,
    fix_com: bool = False,
    block_two_m: int | None = None,
    n_starts: int = 16,
    seed: int = 42,
    constraint_tol: float = 1e-8,
    canonicalize: bool = True,
) -> HFBResult:
    """Direct constrained energy minimization on the exact unitary real axial Bogoliubov
    Grassmannian manifold using Augmented Lagrangian (BFGS) + SLSQP polish.

    Reliably finds the lowest constrained HFB minimum even in non-convex or orbital-crossing
    odd-A blocked regimes where linear-multiplier SCF oscillates or lands on saddle points.
    """
    M = model.M
    two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
    h = np.real(model.h)
    v = np.real(model.v)
    Q10 = np.real(model.Q1[0])
    Q20 = np.real(model.Q2[0])
    Q30 = np.real(model.Q3[0])
    q1_tgt = float(q1_target) if q1_target is not None else (0.0 if fix_com else None)

    omegas = sorted({abs(int(m)) for m in two_m_vec})
    blocks = []
    n_params = 0
    for om in omegas:
        ip = np.array([i for i, m in enumerate(two_m_vec) if m == om], dtype=np.int64)
        im = np.array([i for i, m in enumerate(two_m_vec) if m == -om], dtype=np.int64)
        np_ = len(ip)
        assert np_ == len(im)
        n_pos = np_
        n_neg = np_
        if block_two_m is not None and abs(block_two_m) == om:
            if block_two_m > 0:
                n_pos -= 1
                n_neg += 1
            else:
                n_pos += 1
                n_neg -= 1
        blocks.append((om, ip, im, np_, n_pos, n_neg, n_params, n_pos * n_neg))
        n_params += n_pos * n_neg

    v_g = v.transpose(0, 2, 3, 1).reshape(M * M, M * M)
    v_d = v.reshape(M * M, M * M)

    def unpack_UV(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        U = np.zeros((M, M), dtype=np.float64)
        V = np.zeros((M, M), dtype=np.float64)
        col = 0
        for om, ip, im, np_, n_pos, n_neg, off, npar in blocks:
            B = x[off:off + npar].reshape(n_pos, n_neg)
            # Exact closed-form exp([[0, B], [-B^T, 0]]) via thin SVD of B (faster than expm)
            ub, sb, vtb = np.linalg.svd(B, full_matrices=False)
            cs = np.cos(sb) - 1.0
            sn = np.sin(sb)
            O11 = np.eye(n_pos, dtype=np.float64) + (ub * cs) @ ub.T
            O12 = (ub * sn) @ vtb
            O21 = -O12.T
            O22 = np.eye(n_neg, dtype=np.float64) + (vtb.T * cs) @ vtb
            O = np.empty((2 * np_, 2 * np_), dtype=np.float64)
            O[:n_pos, :n_pos] = O11
            O[:n_pos, n_pos:] = O12
            O[n_pos:, :n_pos] = O21
            O[n_pos:, n_pos:] = O22
            U[ip, col:col + n_pos] = O[:np_, :n_pos]
            V[im, col:col + n_pos] = O[np_:, :n_pos]
            col += n_pos
            U[im, col:col + n_neg] = O[np_:, n_pos:]
            V[ip, col:col + n_neg] = O[:np_, n_pos:]
            col += n_neg
        return U, V

    def eval_all(x: np.ndarray):
        U, V = unpack_UV(x)
        rho = V @ V.T
        kappa = V @ U.T
        Gamma = (v_g @ rho.ravel()).reshape(M, M)
        Delta = 0.5 * (v_d @ kappa.ravel()).reshape(M, M)
        E = float(np.sum(h * rho.T) + 0.5 * np.sum(Gamma * rho.T) + 0.5 * np.sum(kappa * Delta))
        return E, float(np.trace(rho)), float(np.sum(Q10 * rho.T)), float(np.sum(Q30 * rho.T)), U, V, rho, kappa, Gamma, Delta

    rng = np.random.default_rng(seed)
    best = None
    best_it = 0
    for _ in range(n_starts):
        x = rng.normal(scale=0.8, size=n_params)
        mu_l = 0.5
        l1_l = 0.0
        l3_l = 0.3 if q3_target is not None else 0.0
        pen = 25.0
        tot_it = 0
        for _ in range(7):
            def f_al(z):
                E_, na_, q1_, q3_ = eval_all(z)[:4]
                cN = na_ - N_target
                c1 = (q1_ - q1_tgt) if q1_tgt is not None else 0.0
                c3 = (q3_ - q3_target) if q3_target is not None else 0.0
                return E_ - mu_l * cN - l1_l * c1 - l3_l * c3 + 0.5 * pen * (cN ** 2 + c1 ** 2 + c3 ** 2)
            res_al = minimize(f_al, x, method="BFGS", options={"gtol": 1e-8, "maxiter": 90})
            x = res_al.x
            tot_it += int(res_al.nit)
            _, na_, q1_, q3_ = eval_all(x)[:4]
            cN = na_ - N_target
            c1 = (q1_ - q1_tgt) if q1_tgt is not None else 0.0
            c3 = (q3_ - q3_target) if q3_target is not None else 0.0
            mu_l -= pen * cN
            if q1_tgt is not None:
                l1_l -= pen * c1
            if q3_target is not None:
                l3_l -= pen * c3
            if max(abs(cN), abs(c1), abs(c3)) < 1e-9:
                break
            pen = min(pen * 5.0, 1e6)

        cons = [{"type": "eq", "fun": lambda z: eval_all(z)[1] - N_target}]
        if q1_tgt is not None:
            cons.append({"type": "eq", "fun": lambda z: eval_all(z)[2] - q1_tgt})
        if q3_target is not None:
            cons.append({"type": "eq", "fun": lambda z: eval_all(z)[3] - q3_target})
        res = minimize(lambda z: eval_all(z)[0], x, method="SLSQP", constraints=cons,
                       options={"ftol": 1e-13, "maxiter": 200})
        tot_it += int(res.nit)
        E_, na_, q1_, q3_, U_, V_, rho_, kappa_, Gamma_, Delta_ = eval_all(res.x)
        c_err = max(
            abs(na_ - N_target),
            0.0 if q1_tgt is None else abs(q1_ - q1_tgt),
            0.0 if q3_target is None else abs(q3_ - q3_target),
        )
        if c_err <= constraint_tol and (best is None or E_ < best[0]):
            best = (E_, na_, q1_, q3_, U_, V_, rho_, kappa_, Gamma_, Delta_, c_err)
            best_it = tot_it

    if best is None:
        raise RuntimeError("solve_hfb_direct found no feasible constrained solution")

    E_, na_, q1_, q3_, U_r, V_r, rho_r, kappa_r, Gamma_r, Delta_r, c_err = best

    # Extract exact Lagrange multipliers (mu, lam1, lam3) from HFB stationarity H_20 = 0
    def _h20(op1):
        return U_r.T @ op1 @ V_r - V_r.T @ op1.T @ U_r

    h20_H = _h20(h + Gamma_r) + U_r.T @ Delta_r @ U_r - V_r.T @ Delta_r @ V_r
    cols = [_h20(np.eye(M)).ravel()]
    if q1_tgt is not None:
        cols.append(_h20(Q10).ravel())
    if q3_target is not None:
        cols.append(_h20(Q30).ravel())
    mults, _, _, _ = np.linalg.lstsq(np.column_stack(cols), h20_H.ravel(), rcond=None)
    h20_res = float(np.linalg.norm(np.column_stack(cols) @ mults - h20_H.ravel()))
    idx_m = 0
    mu_v = float(mults[idx_m]); idx_m += 1
    l1_v = float(mults[idx_m]) if q1_tgt is not None else 0.0
    if q1_tgt is not None:
        idx_m += 1
    l3_v = float(mults[idx_m]) if q3_target is not None else 0.0

    U_c = U_r.astype(np.complex128)
    V_c = V_r.astype(np.complex128)
    E_qp = np.zeros(M, dtype=np.float64)

    # Canonicalize (U, V) inside each fixed-m quasiparticle block so H_11 is diagonal
    heff = h + Gamma_r - mu_v * np.eye(M) - l1_v * Q10 - l3_v * Q30
    H11 = U_r.T @ heff @ U_r - V_r.T @ heff.T @ V_r + U_r.T @ Delta_r @ V_r - V_r.T @ Delta_r @ U_r
    H11 = 0.5 * (H11 + H11.T)
    if canonicalize:
        col = 0
        for om, ip, im, np_, n_pos, n_neg, _, _ in blocks:
            for cnt in (n_pos, n_neg):
                sl = slice(col, col + cnt)
                ev_b, vec_b = np.linalg.eigh(H11[sl, sl])
                U_c[:, sl] = U_c[:, sl] @ vec_b
                V_c[:, sl] = V_c[:, sl] @ vec_b
                E_qp[sl] = ev_b
                col += cnt
    else:
        E_qp = np.diag(H11).copy()

    W_std = np.block([[U_c.conj().T, V_c.conj().T], [V_c.T, U_c.T]])
    assert np.allclose(W_std @ W_std.conj().T, np.eye(2 * M), atol=1e-11)

    E, N_avg, N_var, q10, q20, q30, jz, jz_var, pavg = _hfb_observables(
        U_c, V_c, model.h, model.v, Jz=model.Jz, pi_vec=model.pi_vec, Q10=model.Q1[0], Q20=model.Q2[0], Q30=model.Q3[0]
    )
    final_c_err = max(
        abs(N_avg - N_target),
        0.0 if q1_tgt is None else abs(q10 - q1_tgt),
        0.0 if q3_target is None else abs(q30 - q3_target),
    )
    conv = bool(final_c_err <= constraint_tol and h20_res < 1e-4)
    routh = E - mu_v * N_avg - l1_v * q10 - l3_v * q30
    blk_idx = int(np.argmin(E_qp)) if block_two_m is not None else None
    return HFBResult(
        U=U_c, V=V_c, E_qp=E_qp, energy=E, routhian=routh,
        N_avg=N_avg, N_var=N_var, Q10=q10, Q20=q20, Q30=q30,
        parity_avg=pavg, Jz_avg=jz, Jz_var=jz_var,
        mu=mu_v, lam1=l1_v, lam3=l3_v, blocked_idx=blk_idx,
        converged=conv, n_iter=best_it, constraint_err=final_c_err,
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
    two_m_vec = np.array([1] * n_pairs + [-1] * n_pairs, dtype=np.int64)

    class _Wrap:
        pass

    w = _Wrap()
    w.M = M
    w.orbs = []
    for m in two_m_vec:
        o = _Wrap()
        o.two_m = int(m)
        w.orbs.append(o)
    w.h = pmod["h"]
    w.v = pmod["v"]
    w.pair_mat = pmod["pair_mat"]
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
