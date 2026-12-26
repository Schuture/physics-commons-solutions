#!/usr/bin/env python3
"""
3D periodic numerical experiments for PC-003789 using solver_3d.py:
  3D-A: Limiting cases (exact FLRW + small-amplitude 3D polarized GW perturbation check).
  3D-B: Full 3D non-conformally-flat metric (no coordinate translations) + covariant York
        TT extrinsic curvature + independently prescribed scalar field (phi, Pi) with V=m^2 phi^2/2
        and nonzero net momentum in all three directions. Solved with both non-CF CTT and non-CF CTTK,
        convergence table for N = 9, 13, 17, 21, 25 (+ independent FD4 physical ADM check + Weyl invariants).
  3D-C: Constructive 3D conformally flat (gamma_bar = delta_ij) strictly expanding (K < 0)
        slice carrying uniform momentum S = (0.01, -0.007, 0.005)
        (winding shift-symmetric scalar, V = 0), using the construction in Theorem 2.
"""
import json
import os
import time
import numpy as np
from solver_3d import (
    SpectralTorus3D,
    build_metric_geometry,
    metric_from_traceless_log,
    project_tt_tensor,
    conformal_killing_op,
    div_sym_tensor_up,
    contract_A2,
    compute_physical_constraints_spectral,
    compute_constraints_fd4,
    compute_weyl_invariants,
    solve_noncf_ctt,
    solve_noncf_cttk,
    upsample_3d,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def cotton_yyx_at_origin(grid, geom):
    """C_yyx = D_x Q_yy - D_y Q_yx of the 3-metric, Q = Ric - R*g/4."""
    Q = geom["Ric"] - 0.25 * geom["R"] * geom["g"]
    G = geom["Gamma"]
    component = grid.d(Q[1, 1], 0) - grid.d(Q[1, 0], 1)
    for k in range(3):
        component += G[k, 1, 1]*Q[k, 0] - G[k, 0, 1]*Q[k, 1]
    return float(component[0, 0, 0])


def run_3d_a():
    # (1) Exact FLRW limiting case
    grid = SpectralTorus3D(N=8)
    gamma_bar = np.zeros((3, 3, 8, 8, 8))
    for i in range(3):
        gamma_bar[i, i] = 1.0
    geom = build_metric_geometry(grid, gamma_bar)
    ATT = np.zeros_like(gamma_bar)
    dphi = np.zeros((3, 8, 8, 8))
    Pi = -0.3 * np.ones((8, 8, 8))
    phi0 = 1.0; m = 0.5
    V = 0.5 * m ** 2 * phi0 ** 2 * np.ones((8, 8, 8))
    K_exact = -np.sqrt(24.0 * np.pi * (0.5 * 0.3 ** 2 + 0.5 * m ** 2 * phi0 ** 2))
    res = solve_noncf_cttk(grid, geom, ATT, dphi, Pi, V, psi=np.ones((8, 8, 8)), sign_K=-1.0)
    phys = compute_physical_constraints_spectral(grid, geom, res["psi"], res["K"], res["A_bar_up"], dphi, Pi, V)
    weyl = compute_weyl_invariants(grid, phys, dphi)
    flrw = {
        "K_exact": float(K_exact),
        "K_err": float(np.max(np.abs(res["K"] - K_exact))),
        "W_max": float(np.max(np.abs(res["W"]))),
        "H_max": phys["H_max"],
        "M_max": phys["M_max"],
        "C_rms": weyl["C_rms"],
        "P_rms": weyl["P_rms"],
    }

    # (2) Small-amplitude 3D metric perturbation with zero momentum: check R_bar = O(eps^2) and Weyl C = O(eps^2)
    N = 13
    grid2 = SpectralTorus3D(N=N)
    X, Y, Z = grid2.X, grid2.Y, grid2.Z
    lin_rows = []
    for eps in [0.05, 0.025, 0.0125]:
        H = np.zeros((3, 3, N, N, N))
        H[1, 1] = eps * np.sin(X)
        H[2, 2] = -eps * np.sin(X)
        gbar = metric_from_traceless_log(grid2, H)
        geom2 = build_metric_geometry(grid2, gbar)
        ATT2 = np.zeros_like(gbar)
        dphi2 = np.zeros((3, N, N, N))
        Pi2 = -0.2 * np.ones((N, N, N))
        V2 = 0.2 * np.ones((N, N, N))
        res2 = solve_noncf_cttk(grid2, geom2, ATT2, dphi2, Pi2, V2, psi=np.ones((N, N, N)), sign_K=-1.0)
        phys2 = compute_physical_constraints_spectral(grid2, geom2, res2["psi"], res2["K"], res2["A_bar_up"], dphi2, Pi2, V2)
        weyl2 = compute_weyl_invariants(grid2, phys2, dphi2)
        # Analytic R_bar = -0.5 * (eps cos X)^2 => mean(R_bar) = -0.25 * eps^2
        R_exact = -0.5 * (eps * np.cos(X)) ** 2
        # Analytic E_{yy} = R_{yy} = -0.5 * d_x^2 (eps sin X) + O(eps^2) = +0.5 * eps sin X, E_{zz} = -0.5 * eps sin X
        # So E2 = 0.5 * eps^2 sin^2 X => C = 8 E2 = 4 eps^2 sin^2 X => C_rms = 4 eps^2 * sqrt(3/8) = sqrt(6) * eps^2
        C_rms_analytic = float(np.sqrt(6.0) * eps ** 2)
        lin_rows.append({
            "eps": eps,
            "R_bar_err_vs_exact": float(np.max(np.abs(geom2["R"] - R_exact))),
            "cotton_yyx_origin_err": abs(cotton_yyx_at_origin(grid2, geom2)
                                         - (eps/2 + eps**3/4)),
            "C_rms": weyl2["C_rms"],
            "C_rms_ratio_analytic": weyl2["C_rms"] / C_rms_analytic,
            "H_max": phys2["H_max"],
            "M_max": phys2["M_max"],
        })
    return {"flrw_exact": flrw, "gw_linear_limit": lin_rows}


def make_3d_case_b_fields(grid: SpectralTorus3D):
    """Fully 3D metric without coordinate translation symmetry, inhomogeneous scalar (phi, Pi) with 3D net momentum, seed M^{ij}."""
    X, Y, Z = grid.X, grid.Y, grid.Z
    N = grid.N
    # Symmetric traceless log-metric H breaking the coordinate translation symmetries.
    H = np.zeros((3, 3, N, N, N))
    H[0, 0] = 0.14 * np.sin(X) + 0.08 * np.cos(Y + Z)
    H[1, 1] = 0.12 * np.cos(Y) - 0.09 * np.sin(X - Z)
    H[2, 2] = -(H[0, 0] + H[1, 1])
    H[0, 1] = H[1, 0] = 0.11 * np.sin(Z) + 0.06 * np.cos(X + Y)
    H[0, 2] = H[2, 0] = 0.09 * np.cos(X + Z)
    H[1, 2] = H[2, 1] = 0.10 * np.sin(X + Y)
    gbar = metric_from_traceless_log(grid, H)

    # Scalar field phi(x) and independently prescribed momentum Pi(x) with nonzero mean momentum in x, y, z.
    # phi = 1.0 + 0.08 sin(X) + 0.06 sin(Y) + 0.05 sin(Z)
    # Pi  = -0.15 - 0.06 cos(X) + 0.05 cos(Y) - 0.04 cos(Z) + 0.02 sin(X + Y)
    # Note: <S_x> = -<Pi d_x phi> = +0.06*0.08/2 = +0.0024 > 0
    #       <S_y> = -<Pi d_y phi> = -0.05*0.06/2 = -0.0015 < 0
    #       <S_z> = -<Pi d_z phi> = +0.04*0.05/2 = +0.0010 > 0
    phi = 1.0 + 0.08 * np.sin(X) + 0.06 * np.sin(Y) + 0.05 * np.sin(Z)
    dphi = np.array([
        0.08 * np.cos(X),
        0.06 * np.cos(Y),
        0.05 * np.cos(Z),
    ])
    Pi = -0.15 - 0.06 * np.cos(X) + 0.05 * np.cos(Y) - 0.04 * np.cos(Z) + 0.02 * np.sin(X + Y)
    m = 0.4
    V_phi = 0.5 * m ** 2 * phi ** 2

    # Seed tensor M^{ij} for York covariant TT projection
    M = np.zeros((3, 3, N, N, N))
    M[0, 1] = M[1, 0] = 0.12 * np.cos(Z) + 0.05 * np.sin(X - Y)
    M[0, 2] = M[2, 0] = 0.10 * np.sin(Y)
    M[1, 2] = M[2, 1] = 0.09 * np.cos(X)
    M[0, 0] = 0.07 * np.sin(Y + Z)
    M[1, 1] = -0.07 * np.sin(Y + Z)
    return gbar, phi, dphi, Pi, V_phi, M


def run_3d_b():
    # Odd N eliminates the singular Nyquist plane of Fourier first derivatives.
    N_list = [9, 13, 17, 21, 25]
    ctt_rows, cttk_rows = [], []
    ctt_sols, cttk_sols = {}, {}

    for N in N_list:
        t0 = time.time()
        grid = SpectralTorus3D(N=N)
        gbar, phi, dphi, Pi, V_phi, M_seed = make_3d_case_b_fields(grid)
        geom = build_metric_geometry(grid, gbar)
        A_TT, tt_info = project_tt_tensor(grid, geom, M_seed, tol=1e-12)
        if tt_info["info"] != 0:
            raise RuntimeError(f"N={N}: York projection did not converge")
        net_S = [float(np.mean(-Pi * dphi[i])) for i in range(3)]

        # 1) Non-CF CTTK (fix psi = 1.0, solve for K < 0 and W^i)
        psi_fix = np.ones((N, N, N))
        W0_cttk = None if N == N_list[0] else upsample_3d(cttk_sols[prev_N]["W"], N)
        res_cttk = solve_noncf_cttk(grid, geom, A_TT, dphi, Pi, V_phi, psi=psi_fix,
                                    W_init=W0_cttk, sign_K=-1.0, tol=1e-11, gmres_tol=1e-9)
        phys_cttk = compute_physical_constraints_spectral(grid, geom, res_cttk["psi"], res_cttk["K"],
                                                          res_cttk["A_bar_up"], dphi, Pi, V_phi)
        fd4_cttk = compute_constraints_fd4(grid.L, phys_cttk["gamma"], phys_cttk["K_dn"], dphi, Pi, V_phi)
        weyl_cttk = compute_weyl_invariants(grid, phys_cttk, dphi)
        cttk_sols[N] = res_cttk
        cttk_rows.append({
            "N": N, "time_s": round(time.time() - t0, 2), "iters": res_cttk["iters"],
            "max_newton_residual": res_cttk["max_res"],
            "det_gbar_err": float(np.max(np.abs(geom["detg"] - 1.0))),
            "cotton_yyx_origin": cotton_yyx_at_origin(grid, geom),
            "TT_tr_err": tt_info["tr_err"], "TT_div_err": tt_info["div_err"],
            "net_S": net_S,
            "K_min": float(res_cttk["K"].min()), "K_max": float(res_cttk["K"].max()),
            "W_mean": [float(np.mean(res_cttk["W"][i])) for i in range(3)],
            "H_spec_max": phys_cttk["H_max"], "H_spec_rel": phys_cttk["H_rel"],
            "M_spec_max": phys_cttk["M_max"], "M_spec_rel": phys_cttk["M_rel"],
            "H_fd4_max": fd4_cttk["H_max"], "M_fd4_max": fd4_cttk["M_max"],
            "C_rms": weyl_cttk["C_rms"], "P_rms": weyl_cttk["P_rms"],
            "R_phys_min": float(phys_cttk["R_phys"].min()), "R_phys_max": float(phys_cttk["R_phys"].max()),
        })

        # 2) Non-CF CTT (fix K = -4.0 constant, solve for psi > 0 and W^i)
        t1 = time.time()
        K_fix = -4.0 * np.ones((N, N, N))
        psi0_ctt = None if N == N_list[0] else upsample_3d(ctt_sols[prev_N]["psi"], N)
        W0_ctt = None if N == N_list[0] else upsample_3d(ctt_sols[prev_N]["W"], N)
        res_ctt = solve_noncf_ctt(grid, geom, A_TT, dphi, Pi, V_phi, K=K_fix,
                                  psi_init=psi0_ctt, W_init=W0_ctt, tol=1e-11, gmres_tol=1e-8)
        phys_ctt = compute_physical_constraints_spectral(grid, geom, res_ctt["psi"], res_ctt["K"],
                                                         res_ctt["A_bar_up"], dphi, Pi, V_phi)
        fd4_ctt = compute_constraints_fd4(grid.L, phys_ctt["gamma"], phys_ctt["K_dn"], dphi, Pi, V_phi)
        weyl_ctt = compute_weyl_invariants(grid, phys_ctt, dphi)
        ctt_sols[N] = res_ctt
        ctt_rows.append({
            "N": N, "time_s": round(time.time() - t1, 2), "iters": res_ctt["iters"],
            "net_S": net_S,
            "max_newton_residual": res_ctt["max_res"],
            "psi_min": float(res_ctt["psi"].min()), "psi_max": float(res_ctt["psi"].max()),
            "W_mean": [float(np.mean(res_ctt["W"][i])) for i in range(3)],
            "H_spec_max": phys_ctt["H_max"], "H_spec_rel": phys_ctt["H_rel"],
            "M_spec_max": phys_ctt["M_max"], "M_spec_rel": phys_ctt["M_rel"],
            "H_fd4_max": fd4_ctt["H_max"], "M_fd4_max": fd4_ctt["M_max"],
            "C_rms": weyl_ctt["C_rms"], "P_rms": weyl_ctt["P_rms"],
            "R_phys_min": float(phys_ctt["R_phys"].min()), "R_phys_max": float(phys_ctt["R_phys"].max()),
        })
        for result in (res_cttk, res_ctt):
            if not np.isfinite(result["max_res"]) or result["max_res"] >= 1e-11:
                raise RuntimeError(f"N={N}: non-flat solve did not reach tolerance")
        prev_N = N
        print(f"  3D-B N={N:2d}: CTTK ({cttk_rows[-1]['time_s']}s) H={cttk_rows[-1]['H_spec_max']:.2e} M={cttk_rows[-1]['M_spec_max']:.2e} (FD4 {cttk_rows[-1]['H_fd4_max']:.2e},{cttk_rows[-1]['M_fd4_max']:.2e}) | "
              f"CTT ({ctt_rows[-1]['time_s']}s) H={ctt_rows[-1]['H_spec_max']:.2e} M={ctt_rows[-1]['M_spec_max']:.2e} (FD4 {ctt_rows[-1]['H_fd4_max']:.2e},{ctt_rows[-1]['M_fd4_max']:.2e})", flush=True)

    # Solution convergence vs N=25
    N_ref = N_list[-1]
    ref_cttk = cttk_sols[N_ref]
    ref_ctt = ctt_sols[N_ref]
    for r in cttk_rows:
        N = r["N"]
        dK = upsample_3d(cttk_sols[N]["K"], N_ref) - ref_cttk["K"]
        dW = upsample_3d(cttk_sols[N]["W"], N_ref) - ref_cttk["W"]
        r["K_l2_vs_ref"] = float(np.sqrt(np.mean(dK ** 2)))
        r["W_l2_vs_ref"] = float(np.sqrt(np.mean(dW ** 2)))
    for r in ctt_rows:
        N = r["N"]
        dp = upsample_3d(ctt_sols[N]["psi"], N_ref) - ref_ctt["psi"]
        dW = upsample_3d(ctt_sols[N]["W"], N_ref) - ref_ctt["W"]
        r["psi_l2_vs_ref"] = float(np.sqrt(np.mean(dp ** 2)))
        r["W_l2_vs_ref"] = float(np.sqrt(np.mean(dW ** 2)))
    return {"noncf_cttk": cttk_rows, "noncf_ctt": ctt_rows}


def run_3d_c():
    """
    Constructive 3D conformally flat (gamma_bar = delta_ij) strictly expanding (K < 0) slice
    with uniform momentum S = (0.01, -0.007, 0.005) (winding scalar, V=0),
    directly using the construction in Theorem 2.
    """
    S_vec = np.array([0.01, -0.007, 0.005])
    # Choose winding dphi = c * S_vec / |S_vec|, Pi = -|S_vec| / c so -Pi * dphi = S_vec.
    S_norm = float(np.linalg.norm(S_vec))
    c_val = np.sqrt(S_norm)
    dphi_const = c_val * S_vec / S_norm
    Pi_const = -S_norm / c_val
    delta = 0.25
    Lam = 15.0  # Fixed large enough that |a_i| < 0.08.

    def solve_3d_cf_constS(N, a_init, W_init=None):
        from scipy.sparse.linalg import LinearOperator, gmres
        grid = SpectralTorus3D(N=N)
        X, Y, Z = grid.X, grid.Y, grid.Z
        size = 3 * N ** 3
        gbar = np.zeros((3, 3, N, N, N))
        for i in range(3):
            gbar[i, i] = 1.0
        geom = build_metric_geometry(grid, gbar)
        fx = np.sqrt(1.0 + delta * np.cos(X))
        fy = np.sqrt(1.0 + delta * np.cos(Y))
        fz = np.sqrt(1.0 + delta * np.cos(Z))
        ATT = np.zeros((3, 3, N, N, N))
        ATT[0, 1] = ATT[1, 0] = Lam * fz
        ATT[0, 2] = ATT[2, 0] = Lam * fy
        ATT[1, 2] = ATT[2, 1] = Lam * fx
        dphi = np.broadcast_to(dphi_const[:, None, None, None], (3, N, N, N)).copy()
        Pi = Pi_const * np.ones((N, N, N))
        V_phi = np.zeros((N, N, N))
        sines = np.array([np.sin(X), np.sin(Y), np.sin(Z)])

        # Outer Newton on 3-vector a = (a0, a1, a2) driving F(a) = mean(M) -> 0;
        # inner Newton-GMRES solves the zero-mean projection of M(W)=0.
        # In this high-shear example, differentiating K on N=25 gives
        # roundoff at the level of a few 1e-12 in the maximum norm.
        inner_tol, mean_tol = 5e-12, 1e-12
        def eval_F(a, W_guess):
            psi = 1.0 + a[0] * sines[0] + a[1] * sines[1] + a[2] * sines[2]
            lap_psi = -(a[0] * sines[0] + a[1] * sines[1] + a[2] * sines[2])
            rho = 0.5 * (psi ** (-4)) * float(np.dot(dphi_const, dphi_const)) + 0.5 * Pi_const ** 2
            base = 12.0 * (psi ** (-5)) * lap_psi + 24.0 * np.pi * rho
            W = np.zeros((3, N, N, N)) if W_guess is None else W_guess.copy()
            for it in range(15):
                LW = conformal_killing_op(grid, geom, W)
                A = ATT + LW
                A2 = np.sum(A * A, axis=(0, 1))
                K = -np.sqrt(base + 1.5 * (psi ** (-12)) * A2)
                M = np.zeros((3, N, N, N))
                for i in range(3):
                    for j in range(3):
                        M[i] += grid.d(LW[i, j], j)
                    M[i] -= (psi ** 6) * ((2.0 / 3.0) * grid.d(K, i) + 8.0 * np.pi * S_vec[i])
                F_val = np.mean(M, axis=(1, 2, 3))
                M0 = M - F_val[:, None, None, None]
                # Keep F_val, W, K and A on the same iterate even at
                # the iteration cap. Record the attained norm below.
                if float(np.max(np.abs(M0))) < inner_tol or it == 14:
                    break
                def jvp(v):
                    dW = v.reshape(3, N, N, N)
                    dW = dW - np.mean(dW, axis=(1, 2, 3), keepdims=True)
                    LdW = conformal_killing_op(grid, geom, dW)
                    dA2 = 2.0 * np.sum(A * LdW, axis=(0, 1))
                    dK = 0.75 * (psi ** (-12)) * dA2 / K
                    jM = np.array([
                        sum(grid.d(LdW[i, j], j) for j in range(3)) - (2.0 / 3.0) * (psi ** 6) * grid.d(dK, i)
                        for i in range(3)
                    ])
                    jM -= np.mean(jM, axis=(1, 2, 3), keepdims=True)
                    return jM.reshape(size)
                def prec(v):
                    return grid.inv_flat_delta_L(v.reshape(3, N, N, N)).reshape(size)
                dv, _ = gmres(LinearOperator((size, size), matvec=jvp, dtype=float), -M0.reshape(size),
                              M=LinearOperator((size, size), matvec=prec, dtype=float),
                              rtol=1e-9, atol=1e-14, restart=40, maxiter=5)
                W += dv.reshape(3, N, N, N)
                W -= np.mean(W, axis=(1, 2, 3), keepdims=True)
            return F_val, W, psi, K, A, float(np.max(np.abs(M0))), it

        a = np.array(a_init, float)
        W = W_init
        for outer in range(10):
            F_val, W, psi, K, A, m0_err, inner_it = eval_F(a, W)
            if float(np.max(np.abs(F_val))) < mean_tol:
                break
            h = 1e-5
            J3 = np.zeros((3, 3))
            for j in range(3):
                ap = a.copy(); ap[j] += h
                am = a.copy(); am[j] -= h
                Fp, _, _, _, _, _, _ = eval_F(ap, W)
                Fm, _, _, _, _, _, _ = eval_F(am, W)
                J3[:, j] = (Fp - Fm) / (2.0 * h)
            a = a - np.linalg.solve(J3, F_val)
        else:
            F_val, W, psi, K, A, m0_err, inner_it = eval_F(a, W)
        if not (np.max(np.abs(F_val)) < mean_tol and m0_err < inner_tol):
            raise RuntimeError(f"N={N}: 3D-C momentum solve missed tolerance")
        phys = compute_physical_constraints_spectral(grid, geom, psi, K, A, dphi, Pi, V_phi)
        fd4 = compute_constraints_fd4(grid.L, phys["gamma"], phys["K_dn"], dphi, Pi, V_phi)
        weyl = compute_weyl_invariants(grid, phys, dphi)
        tt_div = float(np.max(np.abs(div_sym_tensor_up(grid, geom, ATT))))
        tt_tr = float(np.max(np.abs(np.einsum("ii...->...", ATT))))
        return {
            "N": N, "outer_iters": outer + 1, "inner_iters": inner_it + 1,
            "a": [float(v) for v in a], "Lambda": Lam, "delta": delta,
            "S_const": [float(v) for v in S_vec],
            "psi_min": float(psi.min()), "psi_max": float(psi.max()),
            "K_min": float(K.min()), "K_max": float(K.max()), "K_all_negative": bool(np.all(K < 0)),
            "TT_tr_err": tt_tr, "TT_div_err": tt_div,
            "F_res_max": float(np.max(np.abs(F_val))),
            "M_zero_mean_res_max": m0_err,
            "M_zero_mean_tol": inner_tol, "F_tol": mean_tol,
            "H_spec_max": phys["H_max"], "H_spec_rel": phys["H_rel"],
            "M_spec_max": phys["M_max"], "M_spec_rel": phys["M_rel"],
            "H_fd4_max": fd4["H_max"], "M_fd4_max": fd4["M_max"],
            "C_rms": weyl["C_rms"], "P_rms": weyl["P_rms"],
        }, a, W

    rows = []
    # Initial guess from Theorem 2 with the additional small-delta
    # approximation B_delta = -delta I + O(delta^2).
    a_cur = -8.0 * np.pi * S_vec / (Lam * delta)
    W_cur = None
    for N in [9, 13, 17, 21, 25]:
        W0 = None if W_cur is None else upsample_3d(W_cur, N)
        row, a_cur, W_cur = solve_3d_cf_constS(N, a_cur, W0)
        rows.append(row)
        print(f"  3D-C N={N:2d}: a={np.round(a_cur,6)} H={row['H_spec_max']:.2e} M={row['M_spec_max']:.2e} (FD4 {row['H_fd4_max']:.2e},{row['M_fd4_max']:.2e}) K<0:{row['K_all_negative']}", flush=True)
    return rows


def main():
    print("Running 3D-A...")
    r3a = run_3d_a()
    print("  FLRW:", r3a["flrw_exact"])
    for r in r3a["gw_linear_limit"]:
        print("  GW lin:", r)
    print("Running 3D-B...")
    r3b = run_3d_b()
    print("Running 3D-C...")
    r3c = run_3d_c()
    out = {"test_3d_a": r3a, "test_3d_b": r3b, "test_3d_c": r3c}
    out_path = os.path.join(OUT_DIR, "results_3d.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
