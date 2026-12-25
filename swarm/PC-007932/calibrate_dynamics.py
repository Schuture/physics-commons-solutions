#!/usr/bin/env python3
"""Parallel (3 workers, 1 thread each) calibration of Fs(q,t), tau_alpha,
and inherent-structure (K, G, p) vs Mocanu et al. (2026, arXiv:2609.12665v2).
"""
import ctypes, os, json, time, math
from multiprocessing import Pool
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))

def load_lib():
    lib = ctypes.CDLL(os.path.join(HERE, "libqlm.so"))
    lib.qlm_create.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_uint64]
    lib.qlm_create.restype = ctypes.c_void_p
    lib.qlm_destroy.argtypes = [ctypes.c_void_p]
    lib.qlm_init_velocities.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_uint64]
    lib.qlm_run_md.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_double,
                               ctypes.c_double, ctypes.c_int, ctypes.c_uint64]
    lib.qlm_measure_fs.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_double,
                                   ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
                                   ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)]
    lib.qlm_measure_fs.restype = ctypes.c_double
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
    return lib

def moduli_from_eh(lib, sys_p, N):
    nnz_est = ctypes.c_int(0)
    lib.qlm_hessian_nnz(sys_p, ctypes.byref(nnz_est))
    cap = nnz_est.value + 100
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
    H_reg = H_rr + 1e-10 * sp.eye(3*N, format='csc')
    lu = spla.splu(H_reg, permc_spec='MMD_AT_PLUS_A')
    X = np.column_stack([lu.solve(H_rs[:, a]) for a in range(6)])
    M_lin = H_ss_lin - H_rs.T @ X
    V = lib.qlm_volume(sys_p)
    p = -(stress[0] + stress[1] + stress[2]) / 3.0
    W_corr = np.diag([2.0, -1.0, -1.0, -1.0, -1.0, -1.0]) * (p * V)
    M_wal = M_lin + W_corr
    K = M_wal[0, 0] / (3.0 * V)
    G = np.mean(np.diag(M_wal[1:, 1:])) / (2.0 * V)
    return K, G, p

def run_one_model(args):
    m, name = args
    lib = load_lib()
    if m == 3:
        Ks, Gs, ps, es, taus = [], [], [], [], []
        for r in range(6):
            seed = 80000 + r * 31
            kp = lib.qlm_create(1000, 3, 1.20, seed)
            lib.qlm_init_velocities(kp, 1.5, seed + 1)
            lib.qlm_run_md(kp, 1000, 1.5, 0.005, 0.5, 0, seed + 2)
            lib.qlm_init_velocities(kp, 0.55, seed + 3)
            lib.qlm_run_md(kp, 10000, 0.55, 0.005, 0.5, 0, seed + 4)
            if r < 4:
                fs = np.empty(40, dtype=np.float64)
                ta = lib.qlm_measure_fs(kp, 40, 200, 0.55, 0.005, 1.0, 0, 7.25, seed + 5,
                                        fs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                taus.append(float(ta))
            E, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            st = np.empty(6)
            lib.qlm_minimize(kp, 1e-12, 1e-10, 5000, 0, 0.0, ctypes.byref(E), ctypes.byref(fn),
                             ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            K, G, p = moduli_from_eh(lib, kp, 1000)
            Ks.append(K); Gs.append(G); ps.append(p); es.append(E.value / 1000.0)
            lib.qlm_destroy(kp)
        return name, {"K_mean": float(np.mean(Ks)), "G_mean": float(np.mean(Gs)),
                      "p_mean": float(np.mean(ps)), "e_IS_mean": float(np.mean(es)),
                      "tau_MD_T0.55": taus}
    else:
        Ks, Gs, ps, es, taus_sw, taus_md = [], [], [], [], [], []
        for r in range(6):
            seed = 50000 + m * 1000 + r * 17
            sp_ptr = lib.qlm_create(1500, m, 1.0, seed)
            lib.qlm_init_velocities(sp_ptr, 1.0, seed + 1)
            lib.qlm_run_md(sp_ptr, 500, 1.0, 0.01, 1.0, 0, seed + 2)
            lib.qlm_init_velocities(sp_ptr, 0.1, seed + 3)
            lib.qlm_run_md(sp_ptr, 4000, 0.1, 0.01, 0.1, 1, seed + 4) # 40 tau swap
            if r < 4:
                fs = np.empty(40, dtype=np.float64)
                ta = lib.qlm_measure_fs(sp_ptr, 40, 100, 0.1, 0.01, 0.1, 1, 7.0, seed + 5,
                                        fs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                taus_sw.append(float(ta))
            E, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            st = np.empty(6)
            lib.qlm_minimize(sp_ptr, 1e-12, 1e-10, 5000, 0, 0.0, ctypes.byref(E), ctypes.byref(fn),
                             ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            K, G, p = moduli_from_eh(lib, sp_ptr, 1500)
            Ks.append(K); Gs.append(G); ps.append(p); es.append(E.value / 1500.0)
            lib.qlm_destroy(sp_ptr)

            if r < 3:
                mp = lib.qlm_create(1500, m, 1.0, seed + 200)
                lib.qlm_init_velocities(mp, 1.0, seed + 201)
                lib.qlm_run_md(mp, 500, 1.0, 0.01, 1.0, 0, seed + 202)
                lib.qlm_init_velocities(mp, 0.15, seed + 203)
                lib.qlm_run_md(mp, 3000, 0.15, 0.01, 0.1, 1, seed + 204)
                lib.qlm_run_md(mp, 1000, 0.15, 0.01, 10.0, 0, seed + 205)
                fs = np.empty(40, dtype=np.float64)
                ta = lib.qlm_measure_fs(mp, 40, 100, 0.15, 0.01, 10.0, 0, 7.0, seed + 206,
                                        fs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                taus_md.append(float(ta))
                lib.qlm_destroy(mp)
        return name, {
            "K_mean": float(np.mean(Ks)), "K_se": float(np.std(Ks, ddof=1)/math.sqrt(len(Ks))),
            "G_mean": float(np.mean(Gs)), "G_se": float(np.std(Gs, ddof=1)/math.sqrt(len(Gs))),
            "p_mean": float(np.mean(ps)), "p_se": float(np.std(ps, ddof=1)/math.sqrt(len(ps))),
            "e_IS_mean": float(np.mean(es)),
            "tau_swap_T0.1": taus_sw,
            "tau_MD_T0.15": taus_md,
        }

if __name__ == "__main__":
    t0 = time.time()
    tasks = [(0, "poly"), (1, "m2"), (2, "minf"), (3, "kalj_rho1.20")]
    with Pool(3) as pool:
        results = dict(pool.map(run_one_model, tasks))
    for k, v in results.items():
        print(k, json.dumps(v), flush=True)
    print(f"Total calibration time: {time.time()-t0:.1f}s", flush=True)
    with open(os.path.join(HERE, "calibration.json"), "w") as f:
        json.dump(results, f, indent=2)
