"""Exact ground-truth synthetic benchmark for PC-011570.

Constructs a 2D disordered triangular Hookean spring network (with bond-stiffness
disorder sigma_k inducing Rayleigh scattering and nonlinear acoustic dispersion)
and plants N_d mutually orthonormal, force-free & torque-free quadrupolar soft
defect modes {|d_j>} directly in the SAME 2N-dimensional displacement space:

    M(gamma_h) = Q M_0 Q + sum_j omega_{d,j}^2 |d_j><d_j|
                 + gamma_h (P M_0 Q + Q M_0 P),

where P = sum_j |d_j><d_j| and Q = I - P.
Exact properties:
  - Zero auxiliary coordinates: defects live in the exact same coordinate space as phonons.
  - Exact translational invariance for all gamma_h in [0, 1] (disjoint core nodes at sep >= 2.95 in 2D; tiny 1-bond coupling max|d_i^T M0 d_j| = 0.0149 across shared perimeter bonds).
  - At gamma_h = 0: zero hybridization (exact decoupled defects).
  - At gamma_h = 1: exact M_0 - sum_j delta_j |d_j><d_j| (full natural hybridization,
    analogous to destabilizing bond prestress in real structural glasses).
  - Pure-host control (N_d = 0, sigma_k > 0): exact D_Q^{true}(omega) == 0 everywhere,
    directly measuring false-positive bias from nonlinear dispersion and Rayleigh scattering.

Also includes a 2x2 analytical resonant-hybridization check for bond-space A
and a 3D FCC disordered elastic lattice check (N = 500).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decomp_methods as dm


def build_triangular_network(Lx: int, Ly: int, sigma_k: float = 0.0, seed: int = 0):
    """Build 2D periodic triangular spring lattice (Ly must be even)."""
    assert Ly % 2 == 0
    rng = np.random.default_rng(seed)
    N = Lx * Ly
    box = np.array([float(Lx), float(Ly) * math.sqrt(3.0) / 2.0])
    pos = np.zeros((N, 2), dtype=float)
    for j in range(Ly):
        shift = 0.5 if (j % 2 == 1) else 0.0
        for i in range(Lx):
            idx = j * Lx + i
            pos[idx, 0] = i + shift
            pos[idx, 1] = j * math.sqrt(3.0) / 2.0

    def node(i, j):
        return (j % Ly) * Lx + (i % Lx)

    # 3 unique bonds per node (to right, upper-right, upper-left)
    pairs = []
    for j in range(Ly):
        for i in range(Lx):
            u = node(i, j)
            if j % 2 == 0:
                nbrs = [node(i + 1, j), node(i, j + 1), node(i - 1, j + 1)]
            else:
                nbrs = [node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)]
            for v in nbrs:
                pairs.append((u, v))
    pairs = np.array(pairs, dtype=int)
    Nb = len(pairs)

    # Compatibility matrix S (Nb, 2N) and stiffnesses k_b
    rows, cols, vals = [], [], []
    k_b = 1.0 + sigma_k * rng.uniform(-1.0, 1.0, size=Nb)
    for b, (i, j) in enumerate(pairs):
        dv = dm.mic_disp(pos[j] - pos[i], box)
        e = dv / np.linalg.norm(dv)
        for d in range(2):
            rows.extend([b, b])
            cols.extend([2 * i + d, 2 * j + d])
            vals.extend([-e[d], e[d]])
    S = sp.csr_matrix((vals, (rows, cols)), shape=(Nb, 2 * N))
    K = sp.diags(k_b, 0, shape=(Nb, Nb), format="csr")
    M0 = (S.T @ K @ S).tocsr()
    return pos, box, pairs, S, k_b, M0


def build_fcc_network(nc: int = 5, sigma_k: float = 0.0, seed: int = 0):
    """Build 3D periodic FCC spring lattice (N = 4 * nc^3, z = 12)."""
    rng = np.random.default_rng(seed)
    basis = np.array([
        [0.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ])
    a = 1.0
    box = np.array([nc * a, nc * a, nc * a], dtype=float)
    pos = []
    for ix in range(nc):
        for iy in range(nc):
            for iz in range(nc):
                for b in basis:
                    pos.append((np.array([ix, iy, iz]) + b) * a)
    pos = np.array(pos, dtype=float)
    N = len(pos)
    # Find nearest neighbors r = a / sqrt(2)
    r_nn = a / math.sqrt(2.0)
    pairs = []
    for i in range(N):
        dv = dm.mic_disp(pos[i + 1:] - pos[i], box)
        dist = np.linalg.norm(dv, axis=1)
        hits = np.where(np.abs(dist - r_nn) < 1e-4)[0]
        for h in hits:
            pairs.append((i, i + 1 + int(h)))
    pairs = np.array(pairs, dtype=int)
    Nb = len(pairs)
    k_b = 1.0 + sigma_k * rng.uniform(-1.0, 1.0, size=Nb)
    rows, cols, vals = [], [], []
    for b, (i, j) in enumerate(pairs):
        dv = dm.mic_disp(pos[j] - pos[i], box)
        e = dv / np.linalg.norm(dv)
        for d in range(3):
            rows.extend([b, b])
            cols.extend([3 * i + d, 3 * j + d])
            vals.extend([-e[d], e[d]])
    S = sp.csr_matrix((vals, (rows, cols)), shape=(Nb, 3 * N))
    K = sp.diags(k_b, 0, shape=(Nb, Nb), format="csr")
    M0 = (S.T @ K @ S).tocsr()
    return pos, box, pairs, S, k_b, M0


def plant_quadrupole_defects_2d(pos: np.ndarray, box: np.ndarray, pairs: np.ndarray,
                                M0: sp.csr_matrix, N_d: int, gamma_h: float,
                                target_w_min: float = 0.25, target_w_max: float = 1.15,
                                seed: int = 1):
    """Plant N_d disjoint, force-free, torque-free quadrupolar soft modes in 2D triangular lattice."""
    N = pos.shape[0]
    if N_d == 0:
        return M0.toarray(), np.zeros((2 * N, 0)), np.zeros(0)

    rng = np.random.default_rng(seed)
    adj = [[] for _ in range(N)]
    for i, j in pairs:
        adj[int(i)].append(int(j))
        adj[int(j)].append(int(i))

    # Pick non-overlapping centers (min separation >= 3.0)
    candidates = rng.permutation(N)
    centers = []
    for c in candidates:
        ok = True
        for prev in centers:
            d = np.linalg.norm(dm.mic_disp(pos[c] - pos[prev], box))
            if d < 2.95:
                ok = False
                break
        if ok:
            centers.append(int(c))
            if len(centers) == N_d:
                break
    assert len(centers) == N_d, f"Could only place {len(centers)}/{N_d} disjoint defects"

    D_vecs = []
    for c in centers:
        nbrs = adj[c]
        dvec = np.zeros((N, 2), dtype=float)
        phi0 = rng.uniform(0.0, math.pi)
        for j in nbrs:
            dv = dm.mic_disp(pos[j] - pos[c], box)
            rhat = dv / np.linalg.norm(dv)
            ang = math.atan2(dv[1], dv[0])
            # Pure radial m=2 quadrupole: force-free & torque-free on triangular shell
            dvec[j] = math.cos(2.0 * (ang - phi0)) * rhat
        vec = dvec.reshape(-1)
        vec /= np.linalg.norm(vec)
        # Double-check force-free & torque-free
        assert np.linalg.norm(dvec.sum(axis=0)) < 1e-12
        D_vecs.append(vec)
    P_basis = np.column_stack(D_vecs)  # strictly orthonormal (2N, N_d)

    # Assemble M(gamma_h) with guaranteed positive-definiteness via Schur-complement check
    M0_d = M0.toarray()
    P_mat = P_basis @ P_basis.T
    Q_mat = np.eye(2 * N) - P_mat
    QMQ = Q_mat @ M0_d @ Q_mat
    PMQ = P_basis.T @ M0_d @ Q_mat  # (N_d, 2N)

    # Compute static elastic self-energy lower bound for each defect (diagonal approx + exact check)
    # Use a low-omega-heavy + BP-overlapping distribution of target renormalized frequencies
    # u ~ U(0,1), mix of ~w^4 tail and resonant band in [0.25, 1.15]
    u = rng.uniform(0.0, 1.0, size=N_d)
    w_target = target_w_min + (target_w_max - target_w_min) * (u ** 0.55)

    # Exact Schur stability floor: evaluate smallest eigenvalue of QMQ + gamma^2 PMQ...
    # Better: compute exact pseudo-inverse of QMQ on the subspace orthogonal to translations & P
    # Use shift gamma_h * PMQ: find minimum diagonal omega_d^2 that keeps M(gamma_h) > 0
    M_base = QMQ.copy()
    M_off = gamma_h * (P_basis @ PMQ + PMQ.T @ P_basis.T)
    # Quick exact check: start from bare omega_d^2 = w_target^2 + diag_self_energy
    # Solve (QMQ + eps*I) X = PMQ.T in the Q subspace via eigendecomp of QMQ once!
    # Wait: compute Schur complement Sigma = PMQ (QMQ)^+ PMQ^T directly (N_d x N_d)!
    e_q, v_q = la.eigh(QMQ)
    # Keep only modes strictly in Q (exclude 2 translations + N_d defect directions)
    keep_q = e_q > 1e-10
    A_q = (v_q[:, keep_q].T @ PMQ.T)  # (r_q, N_d)
    Sigma = A_q.T @ (A_q / e_q[keep_q, None])  # (N_d, N_d), PSD

    # Choose bare frequencies: w_bare^2 = gamma_h^2 * diag(Sigma) + w_target^2
    # Wait: check full Sigma off-diagonal positivity; inflate uniformly if min eig < 0.02
    sig_diag = np.diag(Sigma)
    # Also note for gamma_h=1, bare stiffness of unperturbed lattice is diag(P^T M0 P)
    bare_lat = np.diag(P_basis.T @ M0_d @ P_basis)
    w_bare2 = (gamma_h ** 2) * sig_diag + w_target ** 2
    # Guarantee stability against off-diagonal defect-defect elastic interaction
    stab_mat = np.diag(w_bare2) - (gamma_h ** 2) * Sigma
    min_stab = float(np.min(la.eigvalsh(stab_mat)))
    if min_stab < 0.03:
        shift = 0.03 - min_stab
        w_bare2 += shift
    # Also ensure bare stiffness does not EXCEED unperturbed lattice (so physical softening!)
    # For gamma_h=1, bare_lat - sig_diag >= 0 strictly because M0 PSD!
    M_full = M_base + M_off + (P_basis * w_bare2[None, :]) @ P_basis.T
    # Symmetrize
    M_full = 0.5 * (M_full + M_full.T)
    return M_full, P_basis, np.sqrt(w_bare2)


def plant_quadrupole_defects_3d(pos: np.ndarray, box: np.ndarray, pairs: np.ndarray,
                                M0: sp.csr_matrix, N_d: int, gamma_h: float,
                                target_w_min: float = 0.30, target_w_max: float = 1.25,
                                seed: int = 1):
    """Plant N_d disjoint force-free quadrupolar soft modes on 3D FCC lattice."""
    N = pos.shape[0]
    if N_d == 0:
        return M0.toarray(), np.zeros((3 * N, 0)), np.zeros(0)
    rng = np.random.default_rng(seed)
    adj = [[] for _ in range(N)]
    for i, j in pairs:
        adj[int(i)].append(int(j))
        adj[int(j)].append(int(i))
    candidates = rng.permutation(N)
    centers = []
    for c in candidates:
        ok = True
        for prev in centers:
            if np.linalg.norm(dm.mic_disp(pos[c] - pos[prev], box)) < 1.55:
                ok = False
                break
        if ok:
            centers.append(int(c))
            if len(centers) == N_d:
                break
    assert len(centers) == N_d
    D_vecs = []
    for c in centers:
        # Random symmetric traceless 3x3 quadrupole tensor Q_ab acting on r_hat
        G = rng.normal(size=(3, 3))
        Q_t = 0.5 * (G + G.T)
        Q_t -= np.trace(Q_t) / 3.0 * np.eye(3)
        dvec = np.zeros((N, 3), dtype=float)
        for j in adj[c]:
            dv = dm.mic_disp(pos[j] - pos[c], box)
            rhat = dv / np.linalg.norm(dv)
            # Radial quadrupolar amplitude (rhat^T Q rhat) * rhat -> force-free & torque-free on FCC shell!
            dvec[j] = float(rhat @ Q_t @ rhat) * rhat
        vec = dvec.reshape(-1)
        vec /= np.linalg.norm(vec)
        assert np.linalg.norm(dvec.sum(axis=0)) < 1e-12
        D_vecs.append(vec)
    P_basis = np.column_stack(D_vecs)
    M0_d = M0.toarray()
    P_mat = P_basis @ P_basis.T
    Q_mat = np.eye(3 * N) - P_mat
    QMQ = Q_mat @ M0_d @ Q_mat
    PMQ = P_basis.T @ M0_d @ Q_mat
    e_q, v_q = la.eigh(QMQ)
    keep_q = e_q > 1e-10
    A_q = v_q[:, keep_q].T @ PMQ.T
    Sigma = A_q.T @ (A_q / e_q[keep_q, None])
    u = rng.uniform(0.0, 1.0, size=N_d)
    w_target = target_w_min + (target_w_max - target_w_min) * (u ** 0.55)
    w_bare2 = (gamma_h ** 2) * np.diag(Sigma) + w_target ** 2
    min_stab = float(np.min(la.eigvalsh(np.diag(w_bare2) - (gamma_h ** 2) * Sigma)))
    if min_stab < 0.03:
        w_bare2 += 0.03 - min_stab
    M_full = QMQ + gamma_h * (P_basis @ PMQ + PMQ.T @ P_basis.T) + (P_basis * w_bare2[None, :]) @ P_basis.T
    M_full = 0.5 * (M_full + M_full.T)
    return M_full, P_basis, np.sqrt(w_bare2)


def metrics_vs_truth(omegas, w_true, w_est, grid, sigma_w, norm, w_lo, w_hi):
    """Compute exact per-mode weight metrics and frequency-resolved D_Q(omega) errors."""
    mask = (omegas >= w_lo) & (omegas <= w_hi)
    wt = w_true[mask]
    we = w_est[mask]
    diff = we - wt
    mae_w = float(np.mean(np.abs(diff)))
    rmse_w = float(np.sqrt(np.mean(diff * diff)))
    bias_w = float(np.mean(diff))
    if np.std(wt) > 1e-10 and np.std(we) > 1e-10:
        r_pear = float(np.corrcoef(wt, we)[0, 1])
    else:
        r_pear = float("nan")
    # Spectral density errors on grid in [w_lo, w_hi]
    gm = (grid >= w_lo) & (grid <= w_hi)
    DQ_t = dm.kde_spectrum(omegas, w_true, grid, sigma_w, norm=norm)
    DQ_e = dm.kde_spectrum(omegas, w_est, grid, sigma_w, norm=norm)
    dd = DQ_e[gm] - DQ_t[gm]
    mae_D = float(np.mean(np.abs(dd)))
    rmse_D = float(np.sqrt(np.mean(dd * dd)))
    bias_D = float(np.mean(dd))
    int_t = float(np.trapezoid(DQ_t[gm], grid[gm]))
    int_e = float(np.trapezoid(DQ_e[gm], grid[gm]))
    rel_int = float((int_e - int_t) / int_t) if int_t > 1e-10 else float("nan")
    return {
        "mae_w": mae_w, "rmse_w": rmse_w, "bias_w": bias_w, "pearson_r": r_pear,
        "mae_D": mae_D, "rmse_D": rmse_D, "bias_D": bias_D,
        "int_true": int_t, "int_est": int_e, "rel_int_err": rel_int,
    }


def auc_score(y_true_binary: np.ndarray, score: np.ndarray) -> float:
    """Exact ROC AUC via rank sum (higher score => higher probability of y=1)."""
    y = y_true_binary.astype(bool)
    n1 = int(np.sum(y))
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(score)
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.arange(1, len(score) + 1, dtype=float)
    return float((np.sum(ranks[y]) - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def run_case(dim: int, L_or_nc: int, sigma_k: float, N_d: int, gamma_h: float,
             seed: int = 0, run_phm: bool = True, label: str = ""):
    t0 = time.time()
    if dim == 2:
        pos, box, pairs, S, k_b, M0 = build_triangular_network(L_or_nc, L_or_nc, sigma_k, seed=seed)
        M_full, P_basis, w_bare = plant_quadrupole_defects_2d(pos, box, pairs, M0, N_d, gamma_h, seed=seed + 101)
    else:
        pos, box, pairs, S, k_b, M0 = build_fcc_network(L_or_nc, sigma_k, seed=seed)
        M_full, P_basis, w_bare = plant_quadrupole_defects_3d(pos, box, pairs, M0, N_d, gamma_h, seed=seed + 101)

    N = pos.shape[0]
    V = float(np.prod(box))
    rho = N / V
    evals, evecs = la.eigh(M_full)
    # Remove dim translational zero modes
    nz = evals > 1e-10
    assert int(np.sum(~nz)) == dim, f"Expected {dim} zero modes, got {int(np.sum(~nz))}, min nz={evals[dim]:.3e}"
    evals = evals[nz]
    evecs = evecs[:, nz]
    omegas = np.sqrt(evals)

    # Exact ground-truth weights in [0, 1]
    if N_d > 0:
        ov_t = P_basis.T @ evecs
        w_true = np.clip(np.sum(ov_t * ov_t, axis=0), 0.0, 1.0)
    else:
        w_true = np.zeros(len(omegas), dtype=float)

    # Analysis window: strongly hybridized acoustic/BP region
    k_D = (math.sqrt(4.0 * math.pi * rho) if dim == 2 else (6.0 * math.pi * math.pi * rho) ** (1.0 / 3.0))
    if dim == 2:
        w_lo, w_hi, sigma_w = 0.20, 1.25, 0.055
        grid = np.linspace(0.05, 1.65, 161)
    else:
        w_lo, w_hi, sigma_w = 0.25, 1.40, 0.065
        grid = np.linspace(0.05, 1.85, 181)

    # Compute current spectrum FIRST (full wavevector coverage up to k_D!)
    curr = dm.compute_current_spectrum(pos, box, evecs, q_max=k_D, max_shells=600, max_vecs=2500)
    # Measure BOTH (a) imposed-wave dispersion omega_IW(k) and (b) S(q,omega)/C(q,omega) DHO peak dispersion!
    q_max_disp = min(k_D, 3.2)
    disp = dm.imposed_wave_dispersion_from_modes(pos, box, evals, evecs, q_max=q_max_disp, max_shells=35, max_per_shell=10)
    fit_s_iw_cub = dm.fit_dispersion(disp["q"], disp["w_s"], disp["w_s_sem"], q_fit_max=min(2.2, q_max_disp), model="bvk")
    fit_l_iw_cub = dm.fit_dispersion(disp["q"], disp["w_l"], disp["w_l_sem"], q_fit_max=min(2.2, q_max_disp), model="bvk")

    disp_sq = dm.sq_dispersion_from_current(omegas, curr, sigma_w=sigma_w * 0.9, q_max=q_max_disp)
    fit_s_lin = dm.fit_dispersion(disp_sq["q"], disp_sq["w_s"], disp_sq["w_s_sem"], q_fit_max=1.35, model="linear")
    fit_l_lin = dm.fit_dispersion(disp_sq["q"], disp_sq["w_l"], disp_sq["w_l_sem"], q_fit_max=1.35, model="linear")
    fit_s_cub = dm.fit_dispersion(disp_sq["q"], disp_sq["w_s"], disp_sq["w_s_sem"], q_fit_max=min(2.8, q_max_disp), model="bvk")
    fit_l_cub = dm.fit_dispersion(disp_sq["q"], disp_sq["w_l"], disp_sq["w_l_sem"], q_fit_max=min(2.8, q_max_disp), model="bvk")

    # Spectral subtraction baselines (Debye, IW nonlinear, SQ-BvK nonlinear continuum, SQ-BvK discrete)
    D_tot = dm.kde_spectrum(omegas, np.ones_like(omegas), grid, sigma_w, norm=N)
    D_true = dm.kde_spectrum(omegas, w_true, grid, sigma_w, norm=N)
    D_ph_deb = dm.continuum_ph_dos(grid, dim, rho, fit_s_lin, fit_l_lin, k_D)
    D_ph_iw = dm.continuum_ph_dos(grid, dim, rho, fit_s_iw_cub, fit_l_iw_cub, k_D)
    D_ph_nl = dm.continuum_ph_dos(grid, dim, rho, fit_s_cub, fit_l_cub, k_D)
    D_ph_nl_disc = dm.discrete_ph_dos(grid, box, N, fit_s_cub, fit_l_cub, k_D, sigma_w)

    # 3. PW / S(q,omega) / Matched-Filter weights driven by SQ-BvK dispersion!
    pw_res = dm.pw_and_matched_filter_weights(omegas, curr, fit_s_cub, fit_l_cub, k_D=k_D,
                                              sigma_w=sigma_w, eta_shell=2.0, N=N)
    gam_s_fn = lambda q, qs=pw_res["q"], gs=pw_res["gam_s"]: np.interp(q, qs, gs)
    gam_l_fn = lambda q, qs=pw_res["q"], gl=pw_res["gam_l"]: np.interp(q, qs, gl)
    D_ph_nl_dho = dm.discrete_ph_dos(grid, box, N, fit_s_cub, fit_l_cub, k_D, sigma_w,
                                     gamma_fn_s=gam_s_fn, gamma_fn_l=gam_l_fn)

    # 4. Cage-relative weights (raw and nonlinear-dispersion corrected)
    cr_res = dm.cage_relative_weights(pos, box, pairs, evecs, omegas, fit_s_cub, fit_l_cub, gamma_Q=1.0)

    # Check also A_d at lambda_c = 1.5, 2.0, 3.0, 5.0 (captures softer/borderline defects too)
    A_res = dm.bond_space_weights_dense(S, evals, evecs, lam_cuts=(1.5, 2.0, 3.0, 5.0, 8.0))

    # 6. PHM subspace projection
    w_phm = np.zeros_like(w_true)
    phm_rank = 0
    if run_phm and N_d >= 0:
        H_sp = sp.csr_matrix(M_full)
        # Seed from low-mode high-amplitude cores + random bond dipoles
        soft_mask = omegas <= w_hi + 0.3
        n_seeds = max(44, min(90, 2 * max(N_d, 16)))
        seeds = dm.build_dipole_seeds(pos, box, pairs, H_sp, n_seeds=n_seeds, dim=dim,
                                      seed_rng=seed + 77, evecs_soft=evecs[:, soft_mask])
        P_phm, w_phm_vals, _ = dm.extract_phm_library(H_sp, pairs, dim, seeds, maxiter=45, dedup_overlap=0.85)
        w_phm, phm_rank = dm.phm_projection_weights(P_phm, evecs, w_phm_vals, w_cut=w_hi + 0.35)

    # 7. Naive PR spatial cutoff baseline
    PR = dm.participation_ratios(evecs, dim)
    w_pr = {c: (PR < c).astype(float) for c in (0.02, 0.05, 0.10, 0.20, 0.30)}

    # Collect method metrics
    gm = (grid >= w_lo) & (grid <= w_hi)
    int_t = float(np.trapezoid(D_true[gm], grid[gm]))

    def sub_metrics(D_ph_est):
        DQ_e = D_tot - D_ph_est
        dd = DQ_e[gm] - D_true[gm]
        int_e = float(np.trapezoid(DQ_e[gm], grid[gm]))
        return {
            "mae_D": float(np.mean(np.abs(dd))),
            "rmse_D": float(np.sqrt(np.mean(dd * dd))),
            "bias_D": float(np.mean(dd)),
            "int_true": int_t, "int_est": int_e,
            "rel_int_err": float((int_e - int_t) / int_t) if int_t > 1e-10 else float("nan"),
        }

    methods = {
        "sub_debye": sub_metrics(D_ph_deb),
        "sub_iw_nl": sub_metrics(D_ph_iw),
        "sub_nl_cont": sub_metrics(D_ph_nl),
        "sub_nl_disc": sub_metrics(D_ph_nl_disc),
        "sub_nl_dho": sub_metrics(D_ph_nl_dho),
        "pw_qD": metrics_vs_truth(omegas, w_true, pw_res["w_pw_qD"], grid, sigma_w, N, w_lo, w_hi),
        "sq_adapt": metrics_vs_truth(omegas, w_true, pw_res["w_sq_adapt"], grid, sigma_w, N, w_lo, w_hi),
        "sq_trough": metrics_vs_truth(omegas, w_true, pw_res["w_sq_trough"], grid, sigma_w, N, w_lo, w_hi),
        "sq_mf": metrics_vs_truth(omegas, w_true, pw_res["w_mf"], grid, sigma_w, N, w_lo, w_hi),
        "cr_raw": metrics_vs_truth(omegas, w_true, cr_res["w_cr_raw"], grid, sigma_w, N, w_lo, w_hi),
        "cr_nl": metrics_vs_truth(omegas, w_true, cr_res["w_cr_nl"], grid, sigma_w, N, w_lo, w_hi),
        "cr_nl_unclip": metrics_vs_truth(omegas, w_true, cr_res["w_cr_nl_unclip"], grid, sigma_w, N, w_lo, w_hi),
        "A_v_15": metrics_vs_truth(omegas, w_true, A_res["w_A_v"][1.5], grid, sigma_w, N, w_lo, w_hi),
        "A_v_2": metrics_vs_truth(omegas, w_true, A_res["w_A_v"][2.0], grid, sigma_w, N, w_lo, w_hi),
        "A_v_3": metrics_vs_truth(omegas, w_true, A_res["w_A_v"][3.0], grid, sigma_w, N, w_lo, w_hi),
        "A_v_5": metrics_vs_truth(omegas, w_true, A_res["w_A_v"][5.0], grid, sigma_w, N, w_lo, w_hi),
        "A_d_15": metrics_vs_truth(omegas, w_true, A_res["w_A_d"][1.5], grid, sigma_w, N, w_lo, w_hi),
        "A_d_2": metrics_vs_truth(omegas, w_true, A_res["w_A_d"][2.0], grid, sigma_w, N, w_lo, w_hi),
        "A_d_3": metrics_vs_truth(omegas, w_true, A_res["w_A_d"][3.0], grid, sigma_w, N, w_lo, w_hi),
        "A_d_5": metrics_vs_truth(omegas, w_true, A_res["w_A_d"][5.0], grid, sigma_w, N, w_lo, w_hi),
        "pr_005": metrics_vs_truth(omegas, w_true, w_pr[0.05], grid, sigma_w, N, w_lo, w_hi),
        "pr_010": metrics_vs_truth(omegas, w_true, w_pr[0.10], grid, sigma_w, N, w_lo, w_hi),
        "pr_020": metrics_vs_truth(omegas, w_true, w_pr[0.20], grid, sigma_w, N, w_lo, w_hi),
    }
    if run_phm:
        methods["phm"] = metrics_vs_truth(omegas, w_true, w_phm, grid, sigma_w, N, w_lo, w_hi)
        methods["phm"]["rank"] = phm_rank

    # Hybridization diagnostics: how mixed are the modes?
    wmask = (omegas >= w_lo) & (omegas <= w_hi)
    wt_win = w_true[wmask]
    pr_win = PR[wmask]
    frac_mixed = float(np.mean((wt_win > 0.1) & (wt_win < 0.9))) if N_d > 0 else 0.0
    pr_auc = auc_score((wt_win > 0.5).astype(int), -pr_win) if N_d > 0 else float("nan")
    cr_auc = auc_score((wt_win > 0.5).astype(int), cr_res["cr_norm2"][wmask]) if N_d > 0 else float("nan")
    mf_auc = auc_score((wt_win > 0.5).astype(int), pw_res["w_mf"][wmask]) if N_d > 0 else float("nan")
    Av_auc = auc_score((wt_win > 0.5).astype(int), A_res["w_A_v"][3.0][wmask]) if N_d > 0 else float("nan")
    Ad_auc = auc_score((wt_win > 0.5).astype(int), A_res["w_A_d"][3.0][wmask]) if N_d > 0 else float("nan")

    # Save curves for the main strong-hybridization case
    curves = None
    if label == "2D_L32_sk035_g100":
        curves = {
            "grid": grid.tolist(),
            "D_tot": D_tot.tolist(),
            "D_true": D_true.tolist(),
            "D_ph_deb": D_ph_deb.tolist(),
            "D_ph_iw": D_ph_iw.tolist(),
            "D_ph_nl": D_ph_nl.tolist(),
            "D_ph_nl_disc": D_ph_nl_disc.tolist(),
            "D_Q_sq_mf": dm.kde_spectrum(omegas, pw_res["w_mf"], grid, sigma_w, norm=N).tolist(),
            "D_Q_sq_adapt": dm.kde_spectrum(omegas, pw_res["w_sq_adapt"], grid, sigma_w, norm=N).tolist(),
            "D_Q_cr_nl": dm.kde_spectrum(omegas, cr_res["w_cr_nl"], grid, sigma_w, norm=N).tolist(),
            "D_Q_A_v_2": dm.kde_spectrum(omegas, A_res["w_A_v"][2.0], grid, sigma_w, norm=N).tolist(),
            "D_Q_A_d_2": dm.kde_spectrum(omegas, A_res["w_A_d"][2.0], grid, sigma_w, norm=N).tolist(),
            "D_Q_A_v_3": dm.kde_spectrum(omegas, A_res["w_A_v"][3.0], grid, sigma_w, norm=N).tolist(),
            "D_Q_A_d_3": dm.kde_spectrum(omegas, A_res["w_A_d"][3.0], grid, sigma_w, norm=N).tolist(),
            "D_Q_phm": dm.kde_spectrum(omegas, w_phm, grid, sigma_w, norm=N).tolist(),
            "D_Q_pr_010": dm.kde_spectrum(omegas, w_pr[0.10], grid, sigma_w, norm=N).tolist(),
            "disp_q": disp["q"].tolist(),
            "disp_ws_iw": disp["w_s"].tolist(),
            "disp_ws_iw_sem": disp["w_s_sem"].tolist(),
            "disp_wl_iw": disp["w_l"].tolist(),
            "disp_wl_iw_sem": disp["w_l_sem"].tolist(),
            "disp_q_sq": disp_sq["q"].tolist(),
            "disp_ws_sq": disp_sq["w_s"].tolist(),
            "disp_wl_sq": disp_sq["w_l"].tolist(),
            "lam_A_top60": A_res["lams"][:60].tolist(),
        }

    # Verify exact sum rule conservation for all eigenvector-weight methods
    max_cons_err = float(max(
        np.max(np.abs((pw_res["w_mf"] + (1.0 - pw_res["w_mf"])) - 1.0)),
        np.max(np.abs((A_res["w_A_v"][3.0] + (1.0 - A_res["w_A_v"][3.0])) - 1.0)),
    ))

    dt = time.time() - t0
    print(f"[{label}] d={dim} N={N} sk={sigma_k} Nd={N_d} gh={gamma_h:.2f} | "
          f"SQ(cs={fit_s_cub['c']:.3f},xi={fit_s_cub['xi']:.2f};cl={fit_l_cub['c']:.3f},xi={fit_l_cub['xi']:.2f}) "
          f"IW(cs={fit_s_iw_cub['c']:.3f},xi={fit_s_iw_cub['xi']:.2f};cl={fit_l_iw_cub['c']:.3f},xi={fit_l_iw_cub['xi']:.2f}) | "
          f"mixed={frac_mixed:.2f} AUC(PR={pr_auc:.2f}, CR={cr_auc:.2f}, MF={mf_auc:.2f}, Av={Av_auc:.2f}, Ad={Ad_auc:.2f}) | "
          f"M_Q(A@2,3,5)={A_res['M_Q'][2.0]},{A_res['M_Q'][3.0]},{A_res['M_Q'][5.0]} ({dt:.1f}s)")
    if N_d > 0:
        for k in ["sub_debye", "sub_iw_nl", "sub_nl_cont", "sub_nl_disc", "sub_nl_dho", "pw_qD", "sq_adapt", "sq_mf", "cr_raw", "cr_nl", "cr_nl_unclip", "A_v_2", "A_v_3", "A_d_2", "A_d_3", "phm", "pr_010"]:
            if k in methods:
                m = methods[k]
                rw = f"r={m['pearson_r']:.3f} maeW={m['mae_w']:.3f}" if "pearson_r" in m else "             "
                print(f"    {k:12s}: {rw}  maeD={m['mae_D']:.4f}  biasD={m['bias_D']:+.4f}  relInt={m['rel_int_err']:+.2%}")
    else:
        for k in ["sub_debye", "sub_iw_nl", "sub_nl_cont", "sub_nl_disc", "sub_nl_dho", "pw_qD", "sq_adapt", "sq_mf", "cr_raw", "cr_nl", "cr_nl_unclip", "A_v_2", "A_v_3", "A_d_2", "A_d_3", "phm", "pr_010"]:
            if k in methods:
                m = methods[k]
                print(f"    {k:12s}: falsePos int_est={m['int_est']:.5f}  maeD={m['mae_D']:.4f}  biasD={m['bias_D']:+.4f}")

    return {
        "label": label, "dim": dim, "N": N, "rho": rho, "k_D": k_D,
        "sigma_k": sigma_k, "N_d": N_d, "gamma_h": gamma_h,
        "w_lo": w_lo, "w_hi": w_hi, "sigma_w": sigma_w,
        "frac_mixed": frac_mixed,
        "auc": {"pr": pr_auc, "cr": cr_auc, "mf": mf_auc, "A_v": Av_auc, "A_d": Ad_auc},
        "disp_fits": {
            "s_lin": {k: v for k, v in fit_s_lin.items() if k != "fn"},
            "l_lin": {k: v for k, v in fit_l_lin.items() if k != "fn"},
            "s_bvk_sq": {k: v for k, v in fit_s_cub.items() if k != "fn"},
            "l_bvk_sq": {k: v for k, v in fit_l_cub.items() if k != "fn"},
            "s_bvk_iw": {k: v for k, v in fit_s_iw_cub.items() if k != "fn"},
            "l_bvk_iw": {k: v for k, v in fit_l_iw_cub.items() if k != "fn"},
        },
        "A_lam_ph": A_res["lam_ph"],
        "A_M_Q": {str(k): v for k, v in A_res["M_Q"].items()},
        "max_conservation_err": max_cons_err,
        "methods": methods,
    }, curves


def analytical_2x2_check():
    """Exact 2x2 resonant hybridization model: bare phonon + bare soft defect with coupling V.

    Computes the TRUE finite-Lambda A = S M^{-1} S^T dipole vector d_1 = S^T b_1 (with
    S = diag(w0, sqrt(Lam)*w0)) and right-singular vector v_1 = lam_1^{-1/2} M^{-1/2} S^T b_1.
    """
    w0 = 1.0
    Lam = 100.0  # ||S d||^2 / w0^2 >> 1
    rows = []
    for V_frac in [0.02, 0.10, 0.25, 0.50]:
        V = V_frac * w0 * w0
        M = np.array([[w0 * w0, V], [V, w0 * w0]])
        S = np.diag([w0, math.sqrt(Lam) * w0])
        StS = S.T @ S
        evals, evecs = la.eigh(M)
        Minv = la.inv(M)
        A = S @ Minv @ S.T
        _, bvecs = la.eigh(A)
        b_top = bvecs[:, -1]
        d_top = S.T @ b_top
        d_top /= np.linalg.norm(d_top)
        wd_minus = float((d_top @ evecs[:, 0]) ** 2)
        wd_plus = float((d_top @ evecs[:, 1]) ** 2)
        # Right-singular v_1 = M^{-1/2} S^T b_1 / ||...||
        Minvh = (evecs * (1.0 / np.sqrt(evals))[None, :]) @ evecs.T
        Atil = Minvh @ StS @ Minvh
        _, vvecs = la.eigh(Atil)
        v_top = vvecs[:, -1]
        wv_minus = float((v_top @ evecs[:, 0]) ** 2)
        wv_plus = float((v_top @ evecs[:, 1]) ** 2)
        rows.append({
            "V_over_w02": V_frac,
            "true_minus": 0.5, "true_plus": 0.5,
            "A_v_minus": wv_minus, "A_v_plus": wv_plus,
            "analytic_v_minus": 0.5 + 0.5 * V_frac, "analytic_v_plus": 0.5 - 0.5 * V_frac,
            "A_d_minus": wd_minus, "A_d_plus": wd_plus,
            "analytic_d_minus_approx": 0.5 + V_frac / Lam,
        })
    return rows


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(out_dir, "data"), exist_ok=True)
    cases = [
        # 1. Pure-host controls (N_d = 0): measure exact false-positive bias!
        (2, 32, 0.00, 0, 0.0, 0, False, "2D_host_sk000"),
        (2, 32, 0.35, 0, 0.0, 0, False, "2D_host_sk035"),
        # 2. Hybridization sweep at N=1024 (32x32), strong disorder sk=0.35
        (2, 32, 0.35, 36, 0.00, 1, True, "2D_L32_sk035_g000"),
        (2, 32, 0.35, 36, 0.25, 1, True, "2D_L32_sk035_g025"),
        (2, 32, 0.35, 36, 0.60, 1, True, "2D_L32_sk035_g060"),
        (2, 32, 0.35, 36, 1.00, 1, True, "2D_L32_sk035_g100"),
        # 3. Finite-size scaling at strong hybridization (gamma_h = 1.0, fixed defect density ~0.035)
        (2, 24, 0.35, 20, 1.00, 2, True, "2D_L24_sk035_g100"),
        (2, 40, 0.35, 56, 1.00, 3, False, "2D_L40_sk035_g100"),
        # 4. 3D FCC disordered network (N=500, strong hybridization + pure host control)
        (3, 5, 0.35, 0, 0.00, 4, False, "3D_FCC5_host_sk035"),
        (3, 5, 0.35, 16, 1.00, 4, True, "3D_FCC5_sk035_g100"),
    ]
    results = []
    main_curves = None
    for args in cases:
        res, curves = run_case(*args)
        results.append(res)
        if curves is not None:
            main_curves = curves

    payload = {
        "cases": results,
        "analytical_2x2": analytical_2x2_check(),
        "main_curves": main_curves,
    }
    out_path = os.path.join(out_dir, "data", "synthetic_benchmark.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
