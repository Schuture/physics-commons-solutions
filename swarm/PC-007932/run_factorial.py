#!/usr/bin/env python3
"""Production factorial simulation driver for PC-007932:
Crosses:
  (1) Interaction potential: poly (0), m2 (1), minf (2), kalj (3) [optional m4 (4)]
  (2) Mechanical stability class:
        - FB (fixed-box inherent structure)
        - EH_lin+ / EH_lin- (Dagois-Bohy/Chakraborty linear-strain Extended Hessian)
        - EH_VP+ / EH_VP- (physical volume-preserving/Wallace stiffness Extended Hessian)
        - SM (shear-minimized: all 5 traceless shear stresses relaxed to < 1e-10;
              for kalj also optional SM_p0 with all 6 stresses relaxed to p=0)
        - True/Fictitious elastic branches under simple (S) and pure (P) AQS shear
  (3) System size N: 1500, 3000, 6000 (and 12000 spot-check via matrix-free Lanczos/CG)
      (For KA-LJ: 1000, 2000, 4000)
  (4) Minimization tolerance check: 1e-12 vs 1e-10 on matched parents.

Runs strictly with n_workers=3, 1 thread per worker (max 3 CPU cores total).
Saves compact .npz files in submission/PC-007932/data/.
"""
import argparse, ctypes, json, math, os, time
from multiprocessing import Pool
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)

MODEL_IDS = {"poly": 0, "m2": 1, "minf": 2, "kalj": 3, "m4": 4}

def load_lib():
    lib = ctypes.CDLL(os.path.join(HERE, "libqlm.so"))
    lib.qlm_create.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_uint64]
    lib.qlm_create.restype = ctypes.c_void_p
    lib.qlm_destroy.argtypes = [ctypes.c_void_p]
    lib.qlm_clone.argtypes = [ctypes.c_void_p]
    lib.qlm_clone.restype = ctypes.c_void_p
    lib.qlm_init_velocities.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_uint64]
    lib.qlm_run_md.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_double,
                               ctypes.c_double, ctypes.c_int, ctypes.c_uint64]
    lib.qlm_minimize.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_int,
                                 ctypes.c_int, ctypes.c_double, ctypes.POINTER(ctypes.c_double),
                                 ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                 ctypes.POINTER(ctypes.c_double)]
    lib.qlm_minimize.restype = ctypes.c_int
    lib.qlm_volume.argtypes = [ctypes.c_void_p]
    lib.qlm_volume.restype = ctypes.c_double
    lib.qlm_hessian_nnz.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_int)]
    lib.qlm_hessian_nnz.restype = ctypes.c_int
    lib.qlm_assemble_eh.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
                                    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
                                    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.qlm_assemble_eh.restype = ctypes.c_int
    lib.qlm_aqs_branch.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_double,
                                   ctypes.c_double, ctypes.POINTER(ctypes.c_double),
                                   ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
                                   ctypes.POINTER(ctypes.c_double)]
    lib.qlm_aqs_branch.restype = ctypes.c_double
    lib.qlm_pair_stresses.argtypes = [ctypes.c_void_p, ctypes.c_int,
                                      ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.qlm_pair_stresses.restype = ctypes.c_int
    lib.qlm_get_state.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                  ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)]
    lib.qlm_set_state.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                  ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)]
    return lib

def analyze_min_eh_and_modes(lib, sys_p, N, k_modes, use_shift_invert=True):
    """Assemble Extended Hessian, compute exact Schur complements (linear & Wallace),
    exact low-frequency modes (omega, PR, max_part_frac, shear_coupling, dil_coupling),
    and quasi-saddle count after projecting out the 3 translational modes.
    """
    nnz_est = ctypes.c_int(0)
    lib.qlm_hessian_nnz(sys_p, ctypes.byref(nnz_est))
    cap = nnz_est.value + 128
    rows = np.empty(cap, dtype=np.int32)
    cols = np.empty(cap, dtype=np.int32)
    vals = np.empty(cap, dtype=np.float64)
    H_rs = np.empty((3*N, 6), dtype=np.float64)
    H_ss_lin = np.empty((6, 6), dtype=np.float64)
    H_ss_born = np.empty((6, 6), dtype=np.float64)
    stress = np.empty(6, dtype=np.float64)
    nnz = lib.qlm_assemble_eh(sys_p, cap,
                              rows.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                              cols.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                              vals.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              H_rs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              H_ss_lin.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              H_ss_born.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              stress.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    H_rr = sp.coo_matrix((vals[:nnz], (rows[:nnz], cols[:nnz])), shape=(3*N, 3*N)).tocsc()
    V = lib.qlm_volume(sys_p)
    rho = N / V
    L = V ** (1.0 / 3.0)
    p = -(stress[0] + stress[1] + stress[2]) / 3.0

    # Orthonormal translational vectors (3N x 3)
    T = np.zeros((3*N, 3), dtype=np.float64)
    inv_sqrtN = 1.0 / math.sqrt(N)
    T[0::3, 0] = inv_sqrtN
    T[1::3, 1] = inv_sqrtN
    T[2::3, 2] = inv_sqrtN

    if use_shift_invert:
        lu = None
        w = None; evecs = None
        for shift in [1.37e-8, 7.1e-7, 2.3e-6]:
            try:
                H_reg = H_rr + shift * sp.eye(3*N, format='csc')
                lu = spla.splu(H_reg, permc_spec='MMD_AT_PLUS_A')
                # Project H_rs orthogonal to translations (already zero up to 1e-15)
                Hrs_p = H_rs - T @ (T.T @ H_rs)
                X = np.column_stack([lu.solve(Hrs_p[:, a]) for a in range(6)])
                # Remove tiny shift bias by projecting X orthogonal to T
                X = X - T @ (T.T @ X)
                # Compute low modes with shift-invert Lanczos
                def mv(v):
                    y = v - T @ (T.T @ v)
                    z = lu.solve(y)
                    return z - T @ (T.T @ z)
                op = spla.LinearOperator((3*N, 3*N), matvec=mv, dtype=np.float64)
                # Ask for k_modes + 3 to safely remove translational subspace
                k_ask = k_modes + 3
                ev_inv, evec = spla.eigsh(op, k=k_ask, which='LM', tol=1e-5, maxiter=2000)
                # Wait: (H_rr + shift I)^{-1} has eigenvalues 1/(lam + shift); recover exact Rayleigh quotients!
                # Also remove any translational contamination
                order = []
                w_list = []
                v_list = []
                for idx in range(evec.shape[1]):
                    vec = evec[:, idx]
                    tr = float(np.sum((T.T @ vec)**2))
                    if tr > 0.5:
                        continue
                    vec = vec - T @ (T.T @ vec)
                    nrm = np.linalg.norm(vec)
                    if nrm < 0.5:
                        continue
                    vec /= nrm
                    lam = float(vec @ (H_rr @ vec))
                    w_list.append(lam)
                    v_list.append(vec)
                ord_i = np.argsort(w_list)[:k_modes]
                w = np.array([w_list[i] for i in ord_i], dtype=np.float64)
                evecs = np.column_stack([v_list[i] for i in ord_i]) if len(ord_i) > 0 else np.zeros((3*N, 0))
                break
            except Exception:
                lu = None
                continue
        if lu is None:
            return None
        M_lin = H_ss_lin - Hrs_p.T @ X
    else:
        # Matrix-free fallback for large N (e.g. N=6000, 12000): LOBPCG / eigsh(which='SA') for modes,
        # and Jacobi-PCG for the 6 Schur complement solves!
        D = H_rr.diagonal()
        D_safe = np.where(D > 1e-6, D, 1.0)
        M_pre = spla.LinearOperator((3*N, 3*N), matvec=lambda x: x / D_safe[:, None] if x.ndim == 2 else x / D_safe,
                                    matmat=lambda X: X / D_safe[:, None], dtype=np.float64)
        Hrs_p = H_rs - T @ (T.T @ H_rs)
        X = np.empty_like(Hrs_p)
        for a in range(6):
            sol, _ = spla.cg(H_rr + 1e-9 * sp.eye(3*N, format='csc'), Hrs_p[:, a], M=M_pre, rtol=1e-7, maxiter=4000)
            X[:, a] = sol - T @ (T.T @ sol)
        M_lin = H_ss_lin - Hrs_p.T @ X
        # Low modes via eigsh(SA) on H_rr with translational shift
        H_sh = H_rr  # shift translations upward? Use lobpcg with constraint Y=T!
        rng = np.random.default_rng(12345)
        X0 = rng.standard_normal((3*N, k_modes))
        X0 -= T @ (T.T @ X0)
        X0, _ = np.linalg.qr(X0)
        w, evecs = spla.lobpcg(H_rr, X0, M=M_pre, Y=T, largest=False, tol=1e-5, maxiter=1500)
        ord_i = np.argsort(w)
        w = w[ord_i]
        evecs = evecs[:, ord_i]

    # Exact Schur complements (remember: check Sylvester law of inertia on H_rr + M!)
    # Because H_rr is evaluated slightly shifted by +shift, wait: if H_rr has a negative mode,
    # M_lin = H_ss - H_rs^T H_rr^{-1} H_rs can still be computed, and we flag n_neg_H separately!
    W_corr = np.diag([2.0, -1.0, -1.0, -1.0, -1.0, -1.0]) * (p * V)
    M_wal = M_lin + W_corr
    M_lin = 0.5 * (M_lin + M_lin.T)
    M_wal = 0.5 * (M_wal + M_wal.T)
    evals_M6_lin = np.linalg.eigvalsh(M_lin)
    evals_M5_lin = np.linalg.eigvalsh(M_lin[1:, 1:])
    evals_M6_wal = np.linalg.eigvalsh(M_wal)
    evals_M5_wal = np.linalg.eigvalsh(M_wal[1:, 1:])

    K = float(M_wal[0, 0] / (3.0 * V))
    G = float(np.mean(np.diag(M_wal[1:, 1:])) / (2.0 * V))
    cT = math.sqrt(max(G, 1e-12) / rho)
    cL = math.sqrt(max(K + 4.0 * G / 3.0, 1e-12) / rho)
    cD = (3.0 / (1.0 / (cL**3) + 2.0 / (cT**3))) ** (1.0 / 3.0)
    omega_D = (6.0 * math.pi**2 * rho) ** (1.0 / 3.0) * cD
    omega_0 = 2.0 * math.pi * cT / L

    n_neg_H = int(np.sum(w < -1e-7))
    # Mode observables
    pos_mask = w > 1e-14
    omegas = np.where(pos_mask, np.sqrt(np.maximum(w, 0.0)), 0.0)
    # Eigenvector particle weights |e_i|^2
    e3 = evecs.reshape(N, 3, evecs.shape[1])
    w_i = np.sum(e3**2, axis=1)  # (N, k)
    denom = np.sum(w_i**2, axis=0)
    numer = np.sum(w_i, axis=0)**2
    PR = numer / (N * np.maximum(denom, 1e-30))
    max_pf = np.max(w_i, axis=0) / np.maximum(np.sum(w_i, axis=0), 1e-30)
    # Strain coupling per mode: ||e^T H_rs[:, 1:]||^2 / (2 V G) and dil coupling
    coup = evecs.T @ H_rs  # (k, 6)
    g_shear2 = np.sum(coup[:, 1:]**2, axis=1) / max(2.0 * V * abs(G), 1e-12)
    g_dil2 = (coup[:, 0]**2) / max(3.0 * V * abs(K), 1e-12)
    # Also compute exact shear-instability ratio g_shear^2 / (omega^2) (= fraction of G_rest eaten by mode alpha!)
    # Note: strictly using the 5x5 M_wal[1:,1:] quadratic form is even cleaner, here g_shear2/lam is the trace proxy!

    # Check if H_rr had negative eigenvalue via shifted eigenvalues of M
    # Wait: if w[0] is positive, Sylvester's law of inertia is EXACT!
    # Also store M_lin_min/M_wal_min divided by 2*V (units of shear modulus)
    return {
        "p": p, "stress": stress, "K": K, "G": G, "omega_D": omega_D, "omega_0": omega_0,
        "lam_min_M6_lin": float(evals_M6_lin[0] / (2.0 * V)),
        "lam_min_M5_lin": float(evals_M5_lin[0] / (2.0 * V)),
        "lam_min_M6_wal": float(evals_M6_wal[0] / (2.0 * V)),
        "lam_min_M5_wal": float(evals_M5_wal[0] / (2.0 * V)),
        "n_neg_M6_lin": int(np.sum(evals_M6_lin < 0.0)),
        "n_neg_M5_lin": int(np.sum(evals_M5_lin < 0.0)),
        "n_neg_M6_wal": int(np.sum(evals_M6_wal < 0.0)),
        "n_neg_M5_wal": int(np.sum(evals_M5_wal < 0.0)),
        "lam_min_H": float(w[0]) if len(w) > 0 else np.nan,
        "n_neg_H": n_neg_H,
        "omegas": omegas,
        "PR": PR,
        "max_pf": max_pf,
        "g_shear2": g_shear2,
        "g_dil2": g_dil2,
    }

def worker_parent(args):
    (model_id, N, rho, T_p, parent_id, n_chain, eq_steps, hop_steps, hop_swap,
     f_tol, s_tol, k_modes, do_sm, sm_mode, aqs_n, aqs_dg, use_si, do_pstress, base_seed) = args
    lib = load_lib()
    dt = 0.005 if model_id == 3 else 0.01
    T_melt = 1.5 if model_id == 3 else 1.0
    melt_steps = 800 if model_id == 3 else 500
    tau_eq = 0.5 if model_id == 3 else 0.1
    do_swap_eq = 0 if model_id == 3 else 1
    tau_hop = 1.0 if model_id == 3 else (0.1 if hop_swap else 1.0)

    p_seed = base_seed + parent_id * 1000003
    sys_p = lib.qlm_create(N, model_id, rho, p_seed)
    lib.qlm_init_velocities(sys_p, T_melt, p_seed + 1)
    lib.qlm_run_md(sys_p, melt_steps, T_melt, dt, 1.0, 0, p_seed + 2)
    lib.qlm_init_velocities(sys_p, T_p, p_seed + 3)
    lib.qlm_run_md(sys_p, eq_steps, T_p, dt, tau_eq, do_swap_eq, p_seed + 4)

    cfg_rows = []
    mode_rows = []
    # Optional log-spaced histogram of |sigma_ij| in [1e-12, 1e2] (56 bins)
    ps_bins = np.logspace(-12, 2, 57)
    ps_hist = np.zeros(56, dtype=np.int64)
    ps_tot = 0

    for c_idx in range(n_chain):
        c_seed = p_seed + 100 + c_idx * 97
        lib.qlm_init_velocities(sys_p, T_p, c_seed)
        lib.qlm_run_md(sys_p, hop_steps, T_p, dt, tau_hop, hop_swap if model_id != 3 else 0, c_seed + 1)

        # Clone for FB minimization (keep parent evolving independently on MD chain!)
        fb_p = lib.qlm_clone(sys_p)
        E_fb, fn_fb, sd_fb = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
        st_fb = np.empty(6)
        it_fb = lib.qlm_minimize(fb_p, f_tol, s_tol, 5000, 0, 0.0, ctypes.byref(E_fb), ctypes.byref(fn_fb),
                                 ctypes.byref(sd_fb), st_fb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        res_fb = analyze_min_eh_and_modes(lib, fb_p, N, k_modes, use_shift_invert=use_si)
        if res_fb is not None:
            # Pair stress distribution on first chain config per parent
            if do_pstress and c_idx == 0:
                cap_p = N * 30
                s_arr = np.empty(cap_p, dtype=np.float64)
                x_arr = np.empty(cap_p, dtype=np.float64)
                cnt = lib.qlm_pair_stresses(fb_p, cap_p,
                                            s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                            x_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                if cnt > 0 and cnt <= cap_p:
                    vals_p = np.abs(s_arr[:cnt])
                    vals_p = vals_p[vals_p > 0]
                    h, _ = np.histogram(vals_p, bins=ps_bins)
                    ps_hist += h
                    ps_tot += len(vals_p)

            # Optional AQS True/Fictitious branch classification on first aqs_n chain configs per parent
            aqs_s_msd = aqs_p_msd = aqs_s_drop = aqs_p_drop = aqs_s_rem = aqs_p_rem = -1.0
            if c_idx < aqs_n:
                a_drop, a_rem = ctypes.c_double(), ctypes.c_double()
                nf, nr = ctypes.c_int(), ctypes.c_int()
                ap = lib.qlm_clone(fb_p)
                aqs_s_msd = lib.qlm_aqs_branch(ap, 3, aqs_dg, 1e-9, 1e-6,
                                               ctypes.byref(a_drop), ctypes.byref(nf), ctypes.byref(nr), ctypes.byref(a_rem))
                aqs_s_drop = a_drop.value; aqs_s_rem = a_rem.value
                lib.qlm_destroy(ap)
                ap = lib.qlm_clone(fb_p)
                aqs_p_msd = lib.qlm_aqs_branch(ap, 4, aqs_dg, 1e-9, 1e-6,
                                               ctypes.byref(a_drop), ctypes.byref(nf), ctypes.byref(nr), ctypes.byref(a_rem))
                aqs_p_drop = a_drop.value; aqs_p_rem = a_rem.value
                lib.qlm_destroy(ap)

            cfg_rows.append([
                parent_id, c_idx, 0, E_fb.value / N, fn_fb.value, sd_fb.value, it_fb,
                res_fb["p"], res_fb["K"], res_fb["G"], res_fb["omega_D"], res_fb["omega_0"],
                res_fb["lam_min_M6_lin"], res_fb["lam_min_M5_lin"], res_fb["lam_min_M6_wal"], res_fb["lam_min_M5_wal"],
                res_fb["n_neg_M6_lin"], res_fb["n_neg_M5_lin"], res_fb["n_neg_M6_wal"], res_fb["n_neg_M5_wal"],
                res_fb["lam_min_H"], res_fb["n_neg_H"],
                aqs_s_msd, aqs_p_msd, aqs_s_drop, aqs_p_drop, aqs_s_rem, aqs_p_rem,
                *res_fb["stress"].tolist()
            ])
            mode_rows.append((parent_id, c_idx, 0, res_fb["omegas"], res_fb["PR"], res_fb["max_pf"],
                              res_fb["g_shear2"], res_fb["g_dil2"]))

        if do_sm:
            # Relax from FB minimum to SM (zero residual shear stress)
            sm_p = lib.qlm_clone(fb_p)
            E_sm, fn_sm, sd_sm = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            st_sm = np.empty(6)
            it_sm = lib.qlm_minimize(sm_p, f_tol, s_tol, 5000, sm_mode, 0.0, ctypes.byref(E_sm), ctypes.byref(fn_sm),
                                     ctypes.byref(sd_sm), st_sm.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            res_sm = analyze_min_eh_and_modes(lib, sm_p, N, k_modes, use_shift_invert=use_si)
            if res_sm is not None:
                cfg_rows.append([
                    parent_id, c_idx, sm_mode, E_sm.value / N, fn_sm.value, sd_sm.value, it_sm,
                    res_sm["p"], res_sm["K"], res_sm["G"], res_sm["omega_D"], res_sm["omega_0"],
                    res_sm["lam_min_M6_lin"], res_sm["lam_min_M5_lin"], res_sm["lam_min_M6_wal"], res_sm["lam_min_M5_wal"],
                    res_sm["n_neg_M6_lin"], res_sm["n_neg_M5_lin"], res_sm["n_neg_M6_wal"], res_sm["n_neg_M5_wal"],
                    res_sm["lam_min_H"], res_sm["n_neg_H"],
                    -1.0, -1.0, -1.0, -1.0, -1.0, -1.0,
                    *res_sm["stress"].tolist()
                ])
                mode_rows.append((parent_id, c_idx, sm_mode, res_sm["omegas"], res_sm["PR"], res_sm["max_pf"],
                                  res_sm["g_shear2"], res_sm["g_dil2"]))
            lib.qlm_destroy(sm_p)

        lib.qlm_destroy(fb_p)
    lib.qlm_destroy(sys_p)
    return cfg_rows, mode_rows, ps_hist, ps_tot

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=list(MODEL_IDS.keys()))
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--rho", type=float, default=1.0)
    ap.add_argument("--Tp", type=float, default=0.1)
    ap.add_argument("--parents", type=int, default=64)
    ap.add_argument("--chain", type=int, default=16)
    ap.add_argument("--eq-steps", type=int, default=10000)
    ap.add_argument("--hop-steps", type=int, default=300)
    ap.add_argument("--hop-swap", type=int, default=0)
    ap.add_argument("--ftol", type=float, default=1e-12)
    ap.add_argument("--stol", type=float, default=1e-9)
    ap.add_argument("--kmodes", type=int, default=30)
    ap.add_argument("--do-sm", type=int, default=1)
    ap.add_argument("--sm-mode", type=int, default=1)
    ap.add_argument("--do-aqs", type=int, default=0, help="Number of chain configs per parent to run AQS branch test on")
    ap.add_argument("--aqs-dg", type=float, default=2e-3)
    ap.add_argument("--use-si", type=int, default=1)
    ap.add_argument("--do-pstress", type=int, default=1)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--seed", type=int, default=100000)
    ap.add_argument("--tag", default="")
    args = ap.parse_args()

    t0 = time.time()
    mid = MODEL_IDS[args.model]
    tasks = [
        (mid, args.N, args.rho, args.Tp, pid, args.chain, args.eq_steps, args.hop_steps, args.hop_swap,
         args.ftol, args.stol, args.kmodes, args.do_sm, args.sm_mode, args.do_aqs, args.aqs_dg,
         args.use_si == 1, args.do_pstress == 1, args.seed + mid * 100000000 + args.N * 10000)
        for pid in range(args.parents)
    ]
    print(f"Starting {args.model} N={args.N} Tp={args.Tp} parents={args.parents}x{args.chain} "
          f"sm={args.do_sm}(m{args.sm_mode}) aqs={args.do_aqs} k={args.kmodes} ftol={args.ftol} tag={args.tag}", flush=True)

    all_cfg = []
    all_pid, all_cid, all_stab = [], [], []
    all_w, all_pr, all_mpf, all_gs, all_gd = [], [], [], [], []
    ps_hist = np.zeros(56, dtype=np.int64)
    ps_tot = 0

    with Pool(args.workers) as pool:
        for i, (cfg_rows, mode_rows, ph, pt) in enumerate(pool.imap_unordered(worker_parent, tasks)):
            all_cfg.extend(cfg_rows)
            ps_hist += ph; ps_tot += pt
            for (pid, cid, stab, w, pr, mpf, gs, gd) in mode_rows:
                kk = len(w)
                all_pid.append(np.full(kk, pid, dtype=np.int32))
                all_cid.append(np.full(kk, cid, dtype=np.int32))
                all_stab.append(np.full(kk, stab, dtype=np.int8))
                all_w.append(w.astype(np.float32))
                all_pr.append(pr.astype(np.float32))
                all_mpf.append(mpf.astype(np.float32))
                all_gs.append(gs.astype(np.float32))
                all_gd.append(gd.astype(np.float32))
            if (i + 1) % max(1, args.parents // 8) == 0 or (i + 1) == args.parents:
                print(f"  [{i+1}/{args.parents}] elapsed={time.time()-t0:.1f}s cfgs={len(all_cfg)}", flush=True)

    cfg_arr = np.array(all_cfg, dtype=np.float64)
    fname = f"{args.model}_N{args.N}_Tp{args.Tp}{('_' + args.tag) if args.tag else ''}.npz"
    out_path = os.path.join(DATA_DIR, fname)
    np.savez_compressed(
        out_path,
        meta=json.dumps(vars(args)),
        cfg_cols=json.dumps([
            "parent_id", "chain_id", "stab", "e_IS", "fnorm", "sdev", "n_iter",
            "p", "K", "G", "omega_D", "omega_0",
            "lam_min_M6_lin", "lam_min_M5_lin", "lam_min_M6_wal", "lam_min_M5_wal",
            "n_neg_M6_lin", "n_neg_M5_lin", "n_neg_M6_wal", "n_neg_M5_wal",
            "lam_min_H", "n_neg_H",
            "aqs_s_msd", "aqs_p_msd", "aqs_s_drop", "aqs_p_drop", "aqs_s_rem", "aqs_p_rem",
            "s_xx", "s_yy", "s_zz", "s_yz", "s_zx", "s_xy"
        ]),
        cfg=cfg_arr,
        m_pid=np.concatenate(all_pid) if all_pid else np.array([], dtype=np.int32),
        m_cid=np.concatenate(all_cid) if all_cid else np.array([], dtype=np.int32),
        m_stab=np.concatenate(all_stab) if all_stab else np.array([], dtype=np.int8),
        m_w=np.concatenate(all_w) if all_w else np.array([], dtype=np.float32),
        m_pr=np.concatenate(all_pr) if all_pr else np.array([], dtype=np.float32),
        m_mpf=np.concatenate(all_mpf) if all_mpf else np.array([], dtype=np.float32),
        m_gs=np.concatenate(all_gs) if all_gs else np.array([], dtype=np.float32),
        m_gd=np.concatenate(all_gd) if all_gd else np.array([], dtype=np.float32),
        ps_bins=np.logspace(-12, 2, 57),
        ps_hist=ps_hist,
        ps_tot=ps_tot,
        wall_s=time.time() - t0,
    )
    print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB) in {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
