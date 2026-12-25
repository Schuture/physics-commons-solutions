#!/usr/bin/env python3
"""Clean, fast, converged 1D & 2D multi-frequency convex SDP benchmarks (Theorem 3, PC-004714).

Uses non-redundant Hermitian equality constraints so both SCS and CLARABEL can certify
feasibility/infeasibility cleanly. Runs:
  1. 1D spaceplate (L=2 lam_c, chi_max=3, sin_th=[0, 0.5], eps=0.15, eta=0.70):
     R = 5, 10, 20 (dispersionless vs lossy), plus N-convergence at R=10 and TMM ID check.
  2. 2D volumetric metalens-spaceplate (D=3 lam_c, L=0.5 lam_c, chi_max=1.5, K=2 Gauss beams,
     eps=0.15, eta=0.60, free complex alpha(omega_l)):
     (a) Pure spaceplate (F=inf): monochromatic R-cutoff & broadband b-cutoff
     (b) Metalens-spaceplate (F=3 lam_c, RL/F = 0.17..1.0): R=1, 2, 3, 6!
     (c) Grid convergence table (4x1, 6x2, 8x2, 10x2) on 2D SDP.
"""
import json, time
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize
import cvxpy as cp

import sys
sys.path.insert(0, "submission/PC-004714")
from sdp_bound_1d import green_1d, tmm_1d_oblique
from sdp_bound_2d import build_grid, green_matrix_2d, eval_field_operator, angular_spectrum_prop, make_modes_and_ref, forward_vie


def add_hermitian_eq(cons, H, q):
    """Non-redundant H == H^H constraints."""
    for r in range(q):
        cons.append(cp.imag(H[r, r]) == 0)
        for c in range(r + 1, q):
            cons.append(cp.real(H[r, c] - cp.conj(H[c, r])) == 0)
            cons.append(cp.imag(H[r, c] - cp.conj(H[c, r])) == 0)


def solve_sdp_1d_clean(L, R, ws, thetas_sin, chi_max, eps_tol, eta, N, lossy=False, solver="SCS"):
    dz = L / N
    zs = (np.arange(N) + 0.5) * dz
    Nf, K = len(ws), len(thetas_sin)
    q = Nf * K
    dim = 1 + q * N + Nf

    Gs, Cs, Evacs, Eincs, Urefs = [], [], [], [], []
    for w in ws:
        Gl, Cl, Evl, Eil, Url = [], [], [], [], []
        for s_th in thetas_sin:
            G, kz = green_1d(zs, dz, w, s_th)
            C = (1j * w**2 / (2.0 * kz)) * np.exp(1j * kz * (L - zs)) * dz
            Gl.append(G); Cl.append(C)
            Evl.append(np.exp(1j * kz * L))
            Eil.append(np.exp(1j * kz * zs))
            Url.append(np.exp(1j * kz * R * L))
        Gs.append(Gl); Cs.append(Cl); Evacs.append(Evl); Eincs.append(Eil); Urefs.append(Url)

    X = cp.Variable((dim, dim), hermitian=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    def p_idx(l, k):
        s = 1 + (l * K + k) * N
        return slice(s, s + N)
    def a_idx(l):
        return 1 + q * N + l

    for i in range(N):
        A_i = np.zeros((q, dim), dtype=np.complex128)
        B_i = np.zeros((q, dim), dtype=np.complex128)
        for l in range(Nf):
            for k in range(K):
                a = l * K + k
                sl = p_idx(l, k)
                A_i[a, sl.start + i] = 1.0
                B_i[a, 0] = Eincs[l][k][i]
                B_i[a, sl] = Gs[l][k][i, :]
        if not lossy:
            E_i = B_i @ X @ B_i.conj().T
            H_i = B_i @ X @ A_i.conj().T
            P_i = A_i @ X @ A_i.conj().T
            add_hermitian_eq(cons, H_i, q)
            H_sym = 0.5 * (H_i + H_i.H)
            cons += [H_sym >> 0, chi_max * H_sym - P_i >> 0, chi_max * E_i - H_sym >> 0]
        else:
            for l in range(Nf):
                sl_a = slice(l * K, (l + 1) * K)
                Al, Bl = A_i[sl_a, :], B_i[sl_a, :]
                El = Bl @ X @ Bl.conj().T
                Hl = Bl @ X @ Al.conj().T
                Pl = Al @ X @ Al.conj().T
                cons += [(Hl.H - Hl) / (2j) >> 0, chi_max**2 * El - Pl >> 0]

    for l in range(Nf):
        for k in range(K):
            fk = np.zeros(dim, dtype=np.complex128)
            fk[0] = Evacs[l][k]
            fk[p_idx(l, k)] = Cs[l][k]
            tk = fk.copy()
            fk[a_idx(l)] = -Urefs[l][k]
            cons.append(cp.real(cp.trace(np.outer(fk.conj(), fk) @ X)) <= eps_tol**2)
            cons.append(cp.real(cp.trace(np.outer(tk.conj(), tk) @ X)) >= eta)
        a_min = max(0.0, np.sqrt(eta) - eps_tol)
        cons.append(cp.real(X[a_idx(l), a_idx(l)]) >= a_min**2)

    prob = cp.Problem(cp.Minimize(0), cons)
    if solver == "CLARABEL":
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-5, tol_gap_rel=1e-5, tol_feas=1e-5, max_iter=150)
        except Exception as ex:
            return f"cb_err:{type(ex).__name__}"
    else:
        prob.solve(solver=cp.SCS, eps=2e-4, max_iters=4000)
    return prob.status


def solve_sdp_2d_clean(D, L, F, R, ws, chi_max, eps_tol, eta, ny, nz, mode_type="gauss", lossy=False, solver="SCS"):
    pts, dy, dz, dA = build_grid(D, L, ny, nz)
    N = len(pts)
    K, Nf = 2, len(ws)
    q = Nf * K
    dim = 1 + q * N + Nf
    n_obs = 24
    y_obs = -D / 2 + (np.arange(n_obs) + 0.5) * (D / n_obs)
    pts_obs = np.column_stack([y_obs, np.full(n_obs, L + 0.25)])
    y_fine = -D / 2 + (np.arange(256) + 0.5) * (D / 256)

    Gs, Cs, Evacs, Eincs, Urefs, smax_list = [], [], [], [], [], []
    for w in ws:
        G = green_matrix_2d(pts, dA, w)
        C = eval_field_operator(pts_obs, pts, dA, w)
        f_inc, _, w_obs, U_in_fine = make_modes_and_ref(D, L, F, R, w, y_obs, ny_ref=256, mode_type=mode_type)
        lp = np.ones_like(y_fine, dtype=np.complex128) if np.isinf(F) else np.exp(-1j * w * np.sign(F) * (np.sqrt(F**2 + y_fine**2) - abs(F)))
        Ur_f = np.column_stack([angular_spectrum_prop(U_in_fine[:, k] * lp, y_fine, w, R * L + 0.25) for k in range(K)])
        Ur_o = np.column_stack([np.interp(y_obs, y_fine, Ur_f[:, k].real) + 1j * np.interp(y_obs, y_fine, Ur_f[:, k].imag) for k in range(K)]) * w_obs
        Gs.append(G); Cs.append(C * w_obs); Evacs.append(f_inc(pts_obs) * w_obs); Eincs.append(f_inc(pts)); Urefs.append(Ur_o)
        smax_list.append(float(la.svdvals(Ur_o)[0]))

    X = cp.Variable((dim, dim), hermitian=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    def p_idx(l, k):
        s = 1 + (l * K + k) * N
        return slice(s, s + N)
    def a_idx(l):
        return 1 + q * N + l

    for i in range(N):
        A_i = np.zeros((q, dim), dtype=np.complex128)
        B_i = np.zeros((q, dim), dtype=np.complex128)
        for l in range(Nf):
            for k in range(K):
                a = l * K + k
                sl = p_idx(l, k)
                A_i[a, sl.start + i] = 1.0
                B_i[a, 0] = Eincs[l][i, k]
                B_i[a, sl] = Gs[l][i, :]
        if not lossy:
            E_i = B_i @ X @ B_i.conj().T
            H_i = B_i @ X @ A_i.conj().T
            P_i = A_i @ X @ A_i.conj().T
            add_hermitian_eq(cons, H_i, q)
            H_sym = 0.5 * (H_i + H_i.H)
            cons += [H_sym >> 0, chi_max * H_sym - P_i >> 0, chi_max * E_i - H_sym >> 0]
        else:
            for l in range(Nf):
                sl_a = slice(l * K, (l + 1) * K)
                Al, Bl = A_i[sl_a, :], B_i[sl_a, :]
                El = Bl @ X @ Bl.conj().T
                Hl = Bl @ X @ Al.conj().T
                Pl = Al @ X @ Al.conj().T
                cons += [(Hl.H - Hl) / (2j) >> 0, chi_max**2 * El - Pl >> 0]

    for l in range(Nf):
        Fs, Ts = [], []
        for k in range(K):
            F_lk = np.zeros((n_obs, dim), dtype=np.complex128)
            F_lk[:, 0] = Evacs[l][:, k]
            F_lk[:, p_idx(l, k)] = Cs[l]
            T_lk = F_lk.copy()
            F_lk[:, a_idx(l)] = -Urefs[l][:, k]
            Fs.append(F_lk); Ts.append(T_lk)
        M_l = cp.bmat([[cp.trace((Fs[kp].conj().T @ Fs[k]) @ X) for kp in range(K)] for k in range(K)])
        G_l = cp.bmat([[cp.trace((Ts[kp].conj().T @ Ts[k]) @ X) for kp in range(K)] for k in range(K)])
        cons += [eps_tol**2 * np.eye(K) - 0.5 * (M_l + M_l.H) >> 0, 0.5 * (G_l + G_l.H) - eta * np.eye(K) >> 0]
        a_min = max(0.0, (np.sqrt(eta) - eps_tol) / smax_list[l])
        cons.append(cp.real(X[a_idx(l), a_idx(l)]) >= a_min**2)

    prob = cp.Problem(cp.Minimize(0), cons)
    if solver == "CLARABEL":
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-5, tol_gap_rel=1e-5, tol_feas=1e-5, max_iter=150)
        except Exception as ex:
            return f"cb_err:{type(ex).__name__}"
    else:
        prob.solve(solver=cp.SCS, eps=2e-4, max_iters=4000)
    return prob.status


def inverse_design_1d_fast(L, R, ws, thetas_sin, chi_max, eta_req, N=24):
    dz = L / N
    def loss(chi):
        tot = 0.0
        for w in ws:
            ts = np.array([tmm_1d_oblique(chi, dz, w, s) for s in thetas_sin])
            urs = np.array([np.exp(1j * w * np.sqrt(1 - s**2) * R * L) for s in thetas_sin])
            alpha = np.vdot(urs, ts) / len(urs)
            tot += float(np.sum(np.abs(ts - alpha * urs)**2) + 2.0 * np.sum(np.maximum(0.0, eta_req + 0.02 - np.abs(ts)**2)**2))
        return tot
    best = None
    for seed in range(6):
        c0 = np.random.default_rng(seed).uniform(0.0, chi_max, size=N)
        res = minimize(loss, c0, method="L-BFGS-B", bounds=[(0.0, chi_max)] * N, options={"maxiter": 100})
        if best is None or res.fun < best.fun:
            best = res
    chi = best.x
    errs, etas = [], []
    for w in ws:
        ts = np.array([tmm_1d_oblique(chi, dz, w, s) for s in thetas_sin])
        urs = np.array([np.exp(1j * w * np.sqrt(1 - s**2) * R * L) for s in thetas_sin])
        alpha = np.vdot(urs, ts) / len(urs)
        errs.append(float(np.max(np.abs(ts - alpha * urs))))
        etas.append(float(np.min(np.abs(ts)**2)))
    return max(errs), min(etas)


def main():
    t0 = time.time()
    wc = 2 * np.pi
    out = {}

    # 1. Verify CLARABEL works with non-redundant Hermitian equalities on 1D SDP!
    st_cb = solve_sdp_1d_clean(2.0, 5.0, [wc*0.95, wc*1.05], [0.0, 0.5], 3.0, 0.15, 0.70, N=8, lossy=False, solver="CLARABEL")
    print(f"CLARABEL check (1D L=2, R=5, b=0.10, N=8): {st_cb} ({time.time()-t0:.1f}s)")

    # 2. 1D SDP sweep: L=2.0, chi_max=3.0, sin_th=[0, 0.5], eps=0.15, eta=0.70
    print("\n=== TABLE A: 1D Spaceplate SDP (L=2 lam_c, chi_max=3, sin_th=[0,0.5], eps=0.15, eta=0.70) ===")
    L1, chi1, eps1, eta1, th1 = 2.0, 3.0, 0.15, 0.70, [0.0, 0.5]
    rows_1d = []
    for R in [5.0, 10.0, 20.0]:
        sm_s = (chi1 / (2 * np.sqrt(3))) * np.sqrt(0.75) * 0.5 / max(R * 0.5 - 0.5, 1e-9)
        sm_c = (chi1 / (2 * np.sqrt(3))) * np.sqrt(0.75) * 1.0 / max(R * 0.5 - 1.0, 1e-9)
        # Exact 1D Thm 1 differential delay bound:
        dtau_rel = (R - 1.0) * (1.0 / np.sqrt(0.75) - 1.0)
        dphi = np.arcsin(eps1 / (np.sqrt(eta1) - eps1))
        lo, hi = 0.0, 2.0
        for _ in range(60):
            m = 0.5 * (lo + hi)
            wp, wm = 1.0 + m / 2, 1.0 - m / 2
            rhs = 2 * np.pi * L1 * (np.sqrt(max(0.0, 4.0 * wp**2 - 0.25)) - np.sqrt(max(0.0, wm**2 - 0.25))) + 3 * np.pi
            if 2 * np.pi * L1 * m * dtau_rel - 2 * dphi - rhs < 0: lo = m
            else: hi = m
        thm1_b = hi
        # Sweep b upward at N=12 (SCS)
        b_grid = [0.00, 0.05, 0.10, 0.20, 0.30, 0.40, 0.55, 0.70]
        statuses = {}
        last_feas, first_infeas = None, None
        for b in b_grid:
            ws = [wc] if b == 0 else [wc * (1 - b / 2), wc * (1 + b / 2)]
            st = solve_sdp_1d_clean(L1, R, ws, th1, chi1, eps1, eta1, N=12, lossy=False, solver="SCS")
            statuses[f"{b:.2f}"] = st
            if st == "infeasible" and first_infeas is None:
                first_infeas = b
                break
            if st in ("optimal", "optimal_inaccurate"):
                last_feas = b
        # Cross-check first infeasible with CLARABEL!
        cb_check = None
        if first_infeas is not None:
            ws_c = [wc] if first_infeas == 0 else [wc * (1 - first_infeas / 2), wc * (1 + first_infeas / 2)]
            try:
                cb_check = solve_sdp_1d_clean(L1, R, ws_c, th1, chi1, eps1, eta1, N=12, lossy=False, solver="CLARABEL")
            except Exception as ex:
                cb_check = f"err:{type(ex).__name__}"
        # Also test lossy at first_infeas (or 0.70)
        b_l = first_infeas if first_infeas is not None else 0.70
        ws_l = [wc] if b_l == 0 else [wc * (1 - b_l / 2), wc * (1 + b_l / 2)]
        st_lossy = solve_sdp_1d_clean(L1, R, ws_l, th1, chi1, eps1, eta1, N=12, lossy=True, solver="SCS")
        id_err, id_eta = inverse_design_1d_fast(L1, R, [wc * 0.975, wc * 1.025], th1, chi1, eta1, N=20)
        print(f"  R={R:4.0f}: SM(sin)={sm_s:.3f}, SM(c)={sm_c:.3f}, Thm1-1D={thm1_b:.3f} | "
              f"last_feas={last_feas}, first_infeas={first_infeas} (CB={cb_check}), lossy@{b_l:.2f}={st_lossy} | ID@0.05=({id_err:.3f},{id_eta:.3f})")
        rows_1d.append({
            "R": R, "SM_sin": sm_s, "SM_c": sm_c, "Thm1_1D": thm1_b,
            "last_feas": last_feas, "first_infeas": first_infeas, "clarabel_check": cb_check,
            "lossy_at_b": b_l, "lossy_status": st_lossy, "statuses": statuses,
            "ID_005_err": id_err, "ID_005_eta": id_eta,
        })
    out["table_1d"] = rows_1d

    # 3. 1D SDP grid convergence at R=20 (N=8, 12, 16, 20)
    print("\n=== 1D SDP Grid Convergence (R=20, L=2, chi=3, b=0.0, 0.2, 0.4) ===")
    conv1d = []
    for N in [8, 12, 16, 20]:
        s0 = solve_sdp_1d_clean(L1, 20.0, [wc], th1, chi1, eps1, eta1, N=N, lossy=False, solver="SCS")
        s2 = solve_sdp_1d_clean(L1, 20.0, [wc * 0.9, wc * 1.1], th1, chi1, eps1, eta1, N=N, lossy=False, solver="SCS")
        s4 = solve_sdp_1d_clean(L1, 20.0, [wc * 0.8, wc * 1.2], th1, chi1, eps1, eta1, N=N, lossy=False, solver="SCS")
        print(f"  N={N:2d} (dz={L1/N:.4f}): b=0.00:{s0:10s}, b=0.20:{s2:10s}, b=0.40:{s4:10s}")
        conv1d.append({"N": N, "dz": L1 / N, "b00": s0, "b20": s2, "b40": s4})
    out["conv_1d"] = conv1d

    # 4. 2D transversely inhomogeneous metalens-spaceplate SDP (K=2 Gauss beams!)
    print("\n=== TABLE B: 2D Metalens-Spaceplate SDP (D=3 lam_c, L=0.5 lam_c, chi_max=1.5, eps=0.15, eta=0.60) ===")
    D, L, chi2, eps2, eta2 = 3.0, 0.5, 1.5, 0.15, 0.60
    rows_2d = []
    for F_label, F_val, R_list in [("inf", np.inf, [1.0, 1.5, 2.0, 3.0]), ("3.0", 3.0, [1.0, 2.0, 3.0, 6.0])]:
        for R in R_list:
            row = {"F": F_label, "R": R, "RL_over_F": 0.0 if np.isinf(F_val) else R * L / F_val}
            for b in [0.00, 0.20]:
                ws = [wc] if b == 0 else [wc * (1 - b / 2), wc * (1 + b / 2)]
                st_d = solve_sdp_2d_clean(D, L, F_val, R, ws, chi2, eps2, eta2, ny=6, nz=2, lossy=False, solver="SCS")
                st_l = solve_sdp_2d_clean(D, L, F_val, R, ws, chi2, eps2, eta2, ny=6, nz=2, lossy=True, solver="SCS")
                row[f"disp_b{int(b*100):02d}"] = st_d
                row[f"lossy_b{int(b*100):02d}"] = st_l
            # Cross-check one infeasible with CLARABEL if any
            print(f"  F={F_label:>3s}, R={R:3.1f} (RL/F={row['RL_over_F']:.2f}): "
                  f"b=0.00[d={row['disp_b00']}, l={row['lossy_b00']}] | b=0.20[d={row['disp_b20']}, l={row['lossy_b20']}]")
            rows_2d.append(row)
    out["table_2d"] = rows_2d

    # 5. 2D grid convergence at F=inf, R=3.0, b=0.00 & 0.20 (ny x nz = 4x1, 6x2, 8x2, 10x2)
    print("\n=== 2D SDP Grid Convergence (F=inf, R=3.0, chi_max=1.5, eps=0.15, eta=0.60) ===")
    conv2d = []
    for ny, nz in [(4, 1), (6, 2), (8, 2), (10, 2)]:
        s0 = solve_sdp_2d_clean(D, L, np.inf, 3.0, [wc], chi2, eps2, eta2, ny=ny, nz=nz, lossy=False, solver="SCS")
        s2 = solve_sdp_2d_clean(D, L, np.inf, 3.0, [wc * 0.9, wc * 1.1], chi2, eps2, eta2, ny=ny, nz=nz, lossy=False, solver="SCS")
        print(f"  ({ny:2d}x{nz:1d}, N={ny*nz:2d}, dy={D/ny:.3f}, dz={L/nz:.3f}): b=0.00:{s0:10s}, b=0.20:{s2:10s}")
        conv2d.append({"ny": ny, "nz": nz, "N": ny * nz, "b00": s0, "b20": s2})
    out["conv_2d"] = conv2d

    # Also cross-check F=3.0, R=6.0, b=0.00 with CLARABEL at (6, 2)!
    cb_2d = solve_sdp_2d_clean(D, L, 3.0, 6.0, [wc], chi2, eps2, eta2, ny=6, nz=2, lossy=False, solver="CLARABEL")
    print(f"\nCLARABEL cross-check (2D F=3, R=6, b=0.00, 6x2): {cb_2d}")
    out["clarabel_2d_check"] = cb_2d

    out["elapsed_s"] = round(time.time() - t0, 1)
    with open("submission/PC-004714/sdp_benchmarks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_s']}s. Saved submission/PC-004714/sdp_benchmarks.json")


if __name__ == "__main__":
    main()
