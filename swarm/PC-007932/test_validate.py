#!/usr/bin/env python3
"""Finite-difference checks of pair potentials, Hessian blocks and relaxed moduli.

Run with --bench for the optional runtime and memory benchmark. The default
checks require only a small N=128 test configuration from each potential.
"""
import argparse
import ctypes, os, time, math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(os.path.join(HERE, "libqlm.so"))

lib.qlm_create.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_uint64]
lib.qlm_create.restype = ctypes.c_void_p
lib.qlm_destroy.argtypes = [ctypes.c_void_p]
lib.qlm_clone.argtypes = [ctypes.c_void_p]
lib.qlm_clone.restype = ctypes.c_void_p
lib.qlm_set_state.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                              ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)]
lib.qlm_get_state.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                              ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)]
lib.qlm_init_velocities.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_uint64]
lib.qlm_run_md.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_double,
                           ctypes.c_double, ctypes.c_int, ctypes.c_uint64]
lib.qlm_eval_forces.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
lib.qlm_eval_forces.restype = ctypes.c_double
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
lib.qlm_eval_pair_test.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                   ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
lib.qlm_eval_pair_test.restype = ctypes.c_double

MODEL_NAMES = {0: "poly", 1: "m2", 2: "minf", 3: "kalj", 4: "m4"}

def strain_mat(a):
    s2, s3, s6 = 1.0/math.sqrt(2.0), 1.0/math.sqrt(3.0), 1.0/math.sqrt(6.0)
    if a == 0: return np.diag([s3, s3, s3])
    if a == 1: return np.diag([s2, -s2, 0.0])
    if a == 2: return np.diag([s6, s6, -2*s6])
    if a == 3: return np.array([[0,0,0],[0,0,s2],[0,s2,0]])
    if a == 4: return np.array([[0,0,s2],[0,0,0],[s2,0,0]])
    if a == 5: return np.array([[0,s2,0],[s2,0,0],[0,0,0]])

def box_to_mat(b6):
    Lx, Ly, Lz, yz, xz, xy = b6
    return np.array([[Lx, xy, xz], [0.0, Ly, yz], [0.0, 0.0, Lz]])

def mat_to_upper_box(H):
    # QR factor H = Q * R with positive diag(R)
    Q, R = np.linalg.qr(H)
    s = np.sign(np.diag(R)); s[s == 0] = 1.0
    R = R * s[:, None]; Q = Q * s[None, :]
    return Q, np.array([R[0,0], R[1,1], R[2,2], R[1,2], R[0,2], R[0,1]])

def get_eh(sys_ptr, N):
    nnz_est = ctypes.c_int(0)
    lib.qlm_hessian_nnz(sys_ptr, ctypes.byref(nnz_est))
    cap = nnz_est.value + 100
    rows = np.empty(cap, dtype=np.int32)
    cols = np.empty(cap, dtype=np.int32)
    vals = np.empty(cap, dtype=np.float64)
    H_rs = np.empty((3*N, 6), dtype=np.float64)
    H_ss_lin = np.empty((6, 6), dtype=np.float64)
    H_ss_born = np.empty((6, 6), dtype=np.float64)
    stress = np.empty(6, dtype=np.float64)
    nnz = lib.qlm_assemble_eh(sys_ptr, cap,
                              rows.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                              cols.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                              vals.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              H_rs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              H_ss_lin.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              H_ss_born.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              stress.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    assert nnz <= cap
    H_rr = sp.coo_matrix((vals[:nnz], (rows[:nnz], cols[:nnz])), shape=(3*N, 3*N)).tocsc()
    return H_rr, H_rs, H_ss_lin, H_ss_born, stress

def test_pair_potentials():
    print("=== 1. Pair potential derivative FD check ===")
    eps_fd = 1e-6
    eps_fd2 = 1e-4
    for m in [0, 1, 2, 3, 4]:
        sig = 1.07 if m != 3 else 0.8
        ep = 1.5 if m == 3 else 1.0
        rc = (2.5 if m == 3 else 1.25) * sig
        d1, d2 = ctypes.c_double(), ctypes.c_double()
        max_e1 = max_e2 = 0.0
        for frac in [0.65, 0.78, 0.85, 0.90, 0.95, 0.985, 0.995]:
            r = frac * rc
            v0 = lib.qlm_eval_pair_test(m, r, sig, ep, ctypes.byref(d1), ctypes.byref(d2))
            vp = lib.qlm_eval_pair_test(m, r + eps_fd, sig, ep, ctypes.byref(ctypes.c_double()), ctypes.byref(ctypes.c_double()))
            vm = lib.qlm_eval_pair_test(m, r - eps_fd, sig, ep, ctypes.byref(ctypes.c_double()), ctypes.byref(ctypes.c_double()))
            fd1 = (vp - vm) / (2 * eps_fd)
            vp2 = lib.qlm_eval_pair_test(m, r + eps_fd2, sig, ep, ctypes.byref(ctypes.c_double()), ctypes.byref(ctypes.c_double()))
            vm2 = lib.qlm_eval_pair_test(m, r - eps_fd2, sig, ep, ctypes.byref(ctypes.c_double()), ctypes.byref(ctypes.c_double()))
            fd2 = (vp2 - 2*v0 + vm2) / (eps_fd2**2)
            max_e1 = max(max_e1, abs(d1.value - fd1) / max(1.0, abs(d1.value)))
            max_e2 = max(max_e2, abs(d2.value - fd2) / max(1.0, abs(d2.value)))
        print(f"  model={MODEL_NAMES[m]:4s}: max_rel_err(V')={max_e1:.2e}, max_rel_err(V'')={max_e2:.2e}")
        assert max_e1 < 1e-6 and max_e2 < 1e-5

def test_eh_fd():
    print("\n=== 2. Extended Hessian (H_rr, H_rs, H_ss_lin, Wallace K/G) FD check ===")
    N = 128
    for m in [0, 1, 2, 3, 4]:
        rho = 1.2 if m == 3 else 1.0
        T = 0.6 if m == 3 else 0.15
        sys_p = lib.qlm_create(N, m, rho, 42 + m)
        lib.qlm_init_velocities(sys_p, T, 99 + m)
        lib.qlm_run_md(sys_p, 1500, T, 0.01, 0.1, 1 if m != 3 else 0, 123 + m)
        E0, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
        st = np.empty(6)
        it = lib.qlm_minimize(sys_p, 1e-12, 1e-10, 5000, 0, 0.0, ctypes.byref(E0), ctypes.byref(fn),
                              ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        H_rr, H_rs, H_ss_lin, H_ss_born, stress = get_eh(sys_p, N)
        V = lib.qlm_volume(sys_p)
        p = -(stress[0] + stress[1] + stress[2]) / 3.0
        r0 = np.empty(3*N); b0 = np.empty(6); sig0 = np.empty(N); typ0 = np.empty(N, dtype=np.int32)
        lib.qlm_get_state(sys_p, r0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                          b0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                          sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                          typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
        H0 = box_to_mat(b0)
        # Check H_ss_lin and H_rs against central FD using F = I + eps*E_a
        tmp = lib.qlm_clone(sys_p)
        eps = 1e-5
        max_err_ss = 0.0
        max_err_rs = 0.0
        max_err_st = 0.0
        f_tmp = np.empty(3*N); s_tmp = np.empty(6)
        for a in range(6):
            Ea = strain_mat(a)
            def eval_at(sa):
                F = np.eye(3) + sa * Ea
                Q, bnew = mat_to_upper_box(F @ H0)
                # Rotate particles by Q^T so r_new = Q^T @ F @ r0
                rnew = (r0.reshape(N, 3) @ (Q.T @ F).T).ravel()
                lib.qlm_set_state(tmp, rnew.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  bnew.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
                E = lib.qlm_eval_forces(tmp, f_tmp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                        s_tmp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                # Rotate forces back to original frame: f_orig = Q @ f_tmp
                fo = (f_tmp.reshape(N, 3) @ Q.T).ravel()
                return E, fo
            Ep, fp = eval_at(+eps)
            Em, fm = eval_at(-eps)
            dEds = (Ep - Em) / (2 * eps)
            Smat = np.array([[stress[0], stress[5], stress[4]],
                             [stress[5], stress[1], stress[3]],
                             [stress[4], stress[3], stress[2]]])
            an_dEds = V * np.sum(Smat * Ea)
            max_err_st = max(max_err_st, abs(dEds - an_dEds) / max(1.0, abs(an_dEds)))
            # d(-F)/ds = H_rs[:, a]
            fd_rs = -(fp - fm) / (2 * eps)
            max_err_rs = max(max_err_rs, np.linalg.norm(fd_rs - H_rs[:, a]) / max(1.0, np.linalg.norm(H_rs[:, a])))
            # diag H_ss_lin
            fd_ss = (Ep - 2*E0.value + Em) / (eps**2)
            max_err_ss = max(max_err_ss, abs(fd_ss - H_ss_lin[a, a]) / max(1.0, abs(H_ss_lin[a, a])))
        # Check cross term H_ss_lin[1, 5] and H_ss_lin[0, 1]
        for (a, b) in [(0, 1), (1, 5), (3, 4)]:
            Ea, Eb = strain_mat(a), strain_mat(b)
            def eval_ab(sa, sb):
                F = np.eye(3) + sa * Ea + sb * Eb
                Q, bnew = mat_to_upper_box(F @ H0)
                rnew = (r0.reshape(N, 3) @ (Q.T @ F).T).ravel()
                lib.qlm_set_state(tmp, rnew.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  bnew.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
                return lib.qlm_eval_forces(tmp, None, None)
            fd_ab = (eval_ab(eps, eps) - eval_ab(eps, -eps) - eval_ab(-eps, eps) + eval_ab(-eps, -eps)) / (4 * eps**2)
            max_err_ss = max(max_err_ss, abs(fd_ab - H_ss_lin[a, b]) / max(1.0, abs(H_ss_lin[a, b])))

        # Also check H_rr against FD on 5 random components
        rng = np.random.default_rng(7)
        Hd = H_rr.toarray()
        max_err_rr = 0.0
        for idx in rng.choice(3*N, size=5, replace=False):
            rp = r0.copy(); rp[idx] += eps
            rm = r0.copy(); rm[idx] -= eps
            lib.qlm_set_state(tmp, rp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              b0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
            lib.qlm_eval_forces(tmp, f_tmp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), None)
            fp = f_tmp.copy()
            lib.qlm_set_state(tmp, rm.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              b0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
            lib.qlm_eval_forces(tmp, f_tmp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), None)
            fd_col = -(fp - f_tmp) / (2 * eps)
            max_err_rr = max(max_err_rr, np.linalg.norm(fd_col - Hd[:, idx]) / max(1.0, np.linalg.norm(Hd[:, idx])))

        # Check the non-affine moduli on the corresponding deformation paths.
        # Regularize translation zero modes slightly via pinv or ridge
        H_reg = H_rr + 1e-12 * sp.eye(3*N, format='csc')
        lu = spla.splu(H_reg, permc_spec='MMD_AT_PLUS_A')
        X = np.column_stack([lu.solve(H_rs[:, a]) for a in range(6)])
        M_lin = H_ss_lin - H_rs.T @ X
        # Check Wallace/enthalpy H = U + p*V moduli:
        # For E_0 = (1/sqrt3) I: det(I + s*E_0) = (1 + s/sqrt3)^3 = 1 + sqrt3*s + s^2 + ... -> d^2(pV)/ds^2 = +2*p*V
        # For E_a (a=1..5): det(I+s*E_a) = 1 - s^2/2 -> d^2(pV)/ds^2 = -p*V
        W_corr = np.diag([2.0, -1.0, -1.0, -1.0, -1.0, -1.0]) * (p * V)
        M_wal = M_lin + W_corr
        # Relax after a dilation and a symmetric, volume-preserving xy strain.
        K_schur = M_wal[0, 0] / (3.0 * V)
        # FD relaxed K = -V dp/dV
        dv = 1e-4
        def rel_p(fac):
            lib.qlm_set_state(tmp, (r0 * fac).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              (b0 * fac).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
            e_, f_, s_ = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            st_ = np.empty(6)
            lib.qlm_minimize(tmp, 1e-12, 1e-10, 5000, 0, 0.0, ctypes.byref(e_), ctypes.byref(f_),
                             ctypes.byref(s_), st_.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            return -(st_[0]+st_[1]+st_[2])/3.0, st_[5]
        pp, _ = rel_p((1.0 + dv)**(1/3))
        pm, _ = rel_p((1.0 - dv)**(1/3))
        K_fd = -(pp - pm) / (2 * dv)
        # With residual deviatoric stress, a simple shear response need not
        # equal the symmetric VP modulus. Test the actual VP tangent E_5
        # using F(t) = (I+t E_5) / det(I+t E_5)^(1/3). For unit Frobenius
        # norm E_5, F''(0)=I/3 and the stress correction is exactly -pV.
        # G = U_relaxed''(0)/(2V) in this strain normalization.
        def relaxed_work_rate(step):
            F = np.eye(3) + step * strain_mat(5)
            F /= np.cbrt(np.linalg.det(F))
            Q, bnew = mat_to_upper_box(F @ H0)
            rnew = (r0.reshape(N, 3) @ (Q.T @ F).T).ravel()
            lib.qlm_set_state(tmp, rnew.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              bnew.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              sig0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              typ0.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
            e_, f_, s_ = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            st_ = np.empty(6)
            lib.qlm_minimize(tmp, 1e-12, 1e-10, 5000, 0, 0.0, ctypes.byref(e_), ctypes.byref(f_),
                             ctypes.byref(s_), st_.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            # U_relaxed'(t)/V = sigma : F'(t) F(t)^(-1). Rotate the
            # Cauchy stress back from the upper-triangular cell coordinates.
            sig = np.array([[st_[0], st_[5], st_[4]],
                            [st_[5], st_[1], st_[3]],
                            [st_[4], st_[3], st_[2]]])
            E = strain_mat(5)
            R = E @ np.linalg.inv(np.eye(3) + step * E)
            R -= np.eye(3) * np.trace(R) / 3.0
            return np.sum((Q @ sig @ Q.T) * R)

        # Differencing work rates avoids cancellation of total energies.
        steps = [1e-4, 1e-5, 1e-6]
        shear_fd = [(relaxed_work_rate(h) - relaxed_work_rate(-h))/(4*h) for h in steps]
        G_xy_fd = shear_fd[-1]
        G_xy_wal = M_wal[5, 5] / (2.0 * V)
        G_xy_lin = M_lin[5, 5] / (2.0 * V)
        lib.qlm_destroy(tmp); lib.qlm_destroy(sys_p)
        print(f"  model={MODEL_NAMES[m]:4s} (it={it:4d}, fn={fn.value:.1e}): p={p:.3f} | "
              f"err_st={max_err_st:.1e} err_rr={max_err_rr:.1e} err_rs={max_err_rs:.1e} err_ss={max_err_ss:.1e} | "
              f"K_schur={K_schur:.4f} vs K_fd={K_fd:.4f} | Gxy_wal={G_xy_wal:.4f} (lin={G_xy_lin:.4f}) vs Gxy_VP_fd={G_xy_fd:.4f} | abs_dK={abs(K_schur-K_fd):.2g} abs_dG={abs(G_xy_wal-G_xy_fd):.2g}")
        print("    VP shear absolute errors " + ", ".join(
              f"h={h:.0e} {abs(fd-G_xy_wal):.3e}" for h, fd in zip(steps, shear_fd)))
        np.testing.assert_allclose(G_xy_lin - G_xy_wal, p/2, atol=1e-12, rtol=1e-12)
        np.testing.assert_allclose(K_schur, K_fd, atol=1e-5, rtol=1e-5)
        np.testing.assert_allclose(G_xy_wal, G_xy_fd, atol=1e-5, rtol=1e-5)
        assert max_err_st < 1e-6 and max_err_rr < 1e-5 and max_err_rs < 1e-5 and max_err_ss < 1e-4

def bench_sizes():
    print("\n=== 3. Runtime & RAM benchmark (N=1500, 3000, 6000, 12000; IPL poly, 1 sample) ===")
    import resource
    for N in [1500, 3000, 6000, 12000]:
        t0 = time.time()
        p = lib.qlm_create(N, 0, 1.0, 1001)
        lib.qlm_init_velocities(p, 1.0, 1002)
        lib.qlm_run_md(p, 500, 1.0, 0.01, 1.0, 0, 1003)
        lib.qlm_init_velocities(p, 0.1, 1004)
        lib.qlm_run_md(p, 10000, 0.1, 0.01, 0.1, 1, 1005) # 100 tau swap!
        t_md = time.time() - t0
        t1 = time.time()
        E, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
        st = np.empty(6)
        it = lib.qlm_minimize(p, 1e-12, 1e-10, 5000, 0, 0.0, ctypes.byref(E), ctypes.byref(fn),
                              ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        t_min = time.time() - t1
        t2 = time.time()
        H_rr, H_rs, H_ss_lin, H_ss_born, stress = get_eh(p, N)
        t_asm = time.time() - t2
        t3 = time.time()
        if N <= 6000:
            H_reg = H_rr + 1e-9 * sp.eye(3*N, format='csc')
            lu = spla.splu(H_reg, permc_spec='MMD_AT_PLUS_A')
            op = spla.LinearOperator(H_rr.shape, matvec=lu.solve)
            w, _ = spla.eigsh(H_rr, k=25, sigma=-1e-9, OPinv=op, which='LM', tol=1e-9)
            t_eig = time.time() - t3
            w_min = np.sort(w)[:6]
        else:
            t_eig = -1.0
            w_min = np.array([])
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        print(f"  N={N:5d}: nnz={H_rr.nnz:7d} md100tau={t_md:.2f}s min(it={it:3d},fn={fn.value:.1e})={t_min:.2f}s "
              f"asm={t_asm:.2f}s splu+eig25={t_eig:.2f}s peakRSS={rss_mb:.0f}MB lam0..5={np.round(w_min, 6)}", flush=True)
        lib.qlm_destroy(p)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", action="store_true", help="run the separate large-system benchmark")
    args = parser.parse_args()
    test_pair_potentials()
    test_eh_fd()
    if args.bench:
        bench_sizes()
