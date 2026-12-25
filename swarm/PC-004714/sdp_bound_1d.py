#!/usr/bin/env python3
"""Exact 1D multi-frequency lifted SDP feasibility bound for a spaceplate (PC-004714).

Compares for a 1D multilayer slab (thickness L, chi(z) in [0, chi_max], K=2 angles
theta_1=0 and theta_2=arcsin(NA), free complex alpha(omega_l) at every frequency):
  - Shastri-Monticone (2022) Eq. (3)
  - Exact 1D Theorem 1 (finite-L and asymptotic)
  - Multi-frequency Kuang-Miller convex SDP (dispersionless real chi AND lossy passive chi)
  - Exact 1D TMM inverse-designed multilayer stack
"""
import json
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize
import cvxpy as cp


def green_1d(zs, dz, k0, sin_th):
    ky = k0 * sin_th
    kz = np.sqrt(k0**2 - ky**2 + 0j)
    dist = np.abs(zs[:, None] - zs[None, :])
    G = (1j * k0**2 / (2.0 * kz)) * np.exp(1j * kz * dist) * dz
    np.fill_diagonal(G, (k0**2 / kz**2) * (np.exp(1j * kz * dz / 2.0) - 1.0))
    return G, kz


def tmm_1d_oblique(chi_z, dz, k0, sin_th):
    ky = k0 * sin_th
    kz0 = np.sqrt(k0**2 - ky**2 + 0j)
    M = np.eye(2, dtype=np.complex128)
    for c_val in chi_z:
        k = np.sqrt(k0**2 * (1.0 + c_val) - ky**2 + 0j)
        if abs(k * dz) < 1e-10:
            Mi = np.array([[1.0, dz], [-k**2 * dz, 1.0]], dtype=np.complex128)
        else:
            cs, sn = np.cos(k * dz), np.sin(k * dz)
            Mi = np.array([[cs, sn / k], [-k * sn, cs]], dtype=np.complex128)
        M = Mi @ M
    A = np.column_stack([M @ np.array([1.0, -1j * kz0]), np.array([-1.0, -1j * kz0])])
    B = np.column_stack([-M @ np.array([1.0, 1j * kz0]), np.array([1.0, 1j * kz0])])
    S = la.solve(A, B)
    return S[1, 0]  # transmission amplitude (same as flux-normalized since symmetric air!)


def validate_vie_1d():
    L, k0, sin_th, chi0 = 1.0, 2 * np.pi, 0.5, 3.0
    t_exact = tmm_1d_oblique([chi0], L, k0, sin_th)
    print(f"=== 1D VIE Validation vs Exact TMM (L=1, chi=3, sin_th=0.5): t_exact={t_exact:.6f} ===")
    for N in [8, 16, 32, 64]:
        dz = L / N
        zs = (np.arange(N) + 0.5) * dz
        G, kz = green_1d(zs, dz, k0, sin_th)
        Einc = np.exp(1j * kz * zs)
        E = la.solve(np.eye(N, dtype=np.complex128) - G * chi0, Einc)
        C = (1j * k0**2 / (2.0 * kz)) * np.exp(1j * kz * (L - zs)) * dz
        t_vie = np.exp(1j * kz * L) + C @ (chi0 * E)
        print(f"  N={N:2d} (dz={dz:.4f}): |t_vie - t_exact| = {abs(t_vie - t_exact):.3e}")


def solve_sdp_1d(L, R, ws, thetas_sin, chi_max, eps_tol, eta, N, lossy=False):
    dz = L / N
    zs = (np.arange(N) + 0.5) * dz
    Nf = len(ws)
    K = len(thetas_sin)
    q = Nf * K
    dim = 1 + q * N + Nf

    Gs, Cs, Evacs, Eincs, Urefs = [], [], [], [], []
    for w in ws:
        k0 = w
        Gl, Cl, Evl, Eil, Url = [], [], [], [], []
        for s_th in thetas_sin:
            G, kz = green_1d(zs, dz, k0, s_th)
            C = (1j * k0**2 / (2.0 * kz)) * np.exp(1j * kz * (L - zs)) * dz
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

    # Local conservation (z_i is the same across modes & frequencies for 1D!)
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
            cons.append(H_i == H_i.H)
            cons.append(H_i >> 0)
            cons.append(chi_max * H_i - P_i >> 0)
            cons.append(chi_max * E_i - H_i >> 0)
        else:
            for l in range(Nf):
                sl_a = slice(l * K, (l + 1) * K)
                Al, Bl = A_i[sl_a, :], B_i[sl_a, :]
                El = Bl @ X @ Bl.conj().T
                Hl = Bl @ X @ Al.conj().T
                Pl = Al @ X @ Al.conj().T
                cons.append((Hl.H - Hl) / (2j) >> 0)
                cons.append(chi_max**2 * El - Pl >> 0)

    # Note: for decoupled plane waves, T_l = diag(t_{l,0}, ..., t_{l,K-1}),
    # so ||T_l - alpha_l U_ref||_op <= eps_tol <=> |t_{l,k} - alpha_l U_ref_k| <= eps_tol for all k!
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
    prob.solve(solver=cp.SCS, eps=1e-4, max_iters=6000)
    return prob.status


def inverse_design_1d(L, R, ws, thetas_sin, chi_max, N=24):
    dz = L / N
    def loss(chi):
        tot = 0.0
        for w in ws:
            ts = np.array([tmm_1d_oblique(chi, dz, w, s) for s in thetas_sin])
            urs = np.array([np.exp(1j * w * np.sqrt(1 - s**2) * R * L) for s in thetas_sin])
            alpha = np.vdot(urs, ts) / len(urs)
            # Enforce |t_k| >= sqrt(0.8) softly
            tot += float(np.sum(np.abs(ts - alpha * urs)**2) + 0.5 * np.sum(np.maximum(0.0, 0.8 - np.abs(ts)**2)**2))
        return tot
    best = None
    for seed in range(5):
        rng = np.random.default_rng(seed)
        c0 = rng.uniform(0.0, chi_max, size=N)
        res = minimize(loss, c0, method="L-BFGS-B", bounds=[(0.0, chi_max)] * N, options={"maxiter": 120})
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
    validate_vie_1d()
    L, chi_max, eps_tol, eta = 1.0, 3.0, 0.15, 0.80
    wc = 2 * np.pi
    thetas_sin = [0.0, 0.6]  # normal + 36.9 deg (cos = 0.8, diff sec = 0.25!)
    # Check required differential delay: dtau = (R-1)*L*(1/0.8 - 1) = 0.25*(R-1)*L/c!
    results = {"params": {"L": L, "chi_max": chi_max, "eps_tol": eps_tol, "eta": eta, "thetas_sin": thetas_sin}}

    # Also test N-convergence at R=20, b=0.20, 0.30, 0.40!
    print("\n=== 1D SDP Multi-Frequency Sweep (L=1 lam_c, chi_max=3, sin_th=[0, 0.6], eps=0.15, eta=0.80) ===")
    rows = []
    for R in [5.0, 10.0, 20.0, 40.0]:
        # Compare SM(sin) and Thm 1 (1D causal)
        sm_c = (chi_max / (2 * np.sqrt(3))) * 0.8 * 1.0 / max(R * 0.6 - 1.0, 1e-9)
        sm_s = (chi_max / (2 * np.sqrt(3))) * 0.8 * 0.6 / max(R * 0.6 - 0.6, 1e-9)
        # Thm 1 1D exact differential delay (alpha free!): dtau = 0.25*(R-1)*L/c, plus 2*delta_phi + C_refl!
        dtau_rel = 0.25 * (R - 1.0)
        dphi = np.arcsin(eps_tol / (np.sqrt(eta) - eps_tol))
        # Exact 1D (non-asymptotic, w2*n2 - w1*n1 + 3*pi for theta=0.6: kz_max = sqrt(4 - 0.36) = 1.908, kz_min = 0.8):
        def thm1_1d_diff(b):
            wp, wm = 1.0 + b/2, 1.0 - b/2
            rhs = 2*np.pi*L*(np.sqrt(4.0*wp**2 - 0.36) - np.sqrt(wm**2 - 0.36)) + 3*np.pi
            return 2*np.pi*L*b*dtau_rel - 2*dphi - rhs
        lo, hi = 0.0, 2.0
        for _ in range(60):
            m = 0.5*(lo+hi)
            if thm1_1d_diff(m) < 0: lo = m
            else: hi = m
        thm1_b = hi
        # SDP sweep upward from b=0.05 (continuous-bandwidth certified first infeasible!)
        sdp_disp_hi, sdp_disp_lo = None, 0.0
        for b in [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.60, 0.80, 1.00, 1.20]:
            st = solve_sdp_1d(L, R, [wc*(1-b/2), wc*(1+b/2)], thetas_sin, chi_max, eps_tol, eta, N=12, lossy=False)
            if st == "infeasible":
                sdp_disp_hi = b
                break
            elif st in ("optimal", "optimal_inaccurate"):
                sdp_disp_lo = b
        if sdp_disp_hi is not None:
            lo, hi = sdp_disp_lo, sdp_disp_hi
            for _ in range(4):
                m = 0.5*(lo+hi)
                st = solve_sdp_1d(L, R, [wc*(1-m/2), wc*(1+m/2)], thetas_sin, chi_max, eps_tol, eta, N=12, lossy=False)
                if st == "infeasible": hi = m
                elif st in ("optimal", "optimal_inaccurate"): lo = m
                else: break
            sdp_disp_lo, sdp_disp_hi = lo, hi
        # Quick lossy check at sdp_disp_hi
        st_lossy = solve_sdp_1d(L, R, [wc*(1-sdp_disp_hi/2), wc*(1+sdp_disp_hi/2)], thetas_sin, chi_max, eps_tol, eta, N=12, lossy=True) if sdp_disp_hi else None
        # Inverse design check at b = 0.05 and 0.15
        id_err, id_eta = inverse_design_1d(L, R, [wc*0.975, wc*1.025], thetas_sin, chi_max, N=20)
        print(f"  R={R:4.0f}: SM(sin)={sm_s:.3f}, SM(c)={sm_c:.3f}, Thm1-1D={thm1_b:.3f}, "
              f"SDP(disp)<={sdp_disp_hi} (last feas {sdp_disp_lo:.3f}), lossy@hi={st_lossy}, ID@0.05=(err={id_err:.3f},eta={id_eta:.3f})")
        rows.append({
            "R": R, "SM_sin": float(sm_s), "SM_c": float(sm_c), "Thm1_1D_rel": float(thm1_b),
            "SDP_disp_last_feas": float(sdp_disp_lo), "SDP_disp_first_infeas": float(sdp_disp_hi) if sdp_disp_hi else None,
            "SDP_lossy_at_disp_hi": st_lossy, "ID_005_err": id_err, "ID_005_eta": id_eta,
        })
    results["sdp_1d_sweep"] = rows

    print("\n=== 1D SDP Convergence Table (R=20, b sweep) ===")
    conv = []
    for N in [8, 12, 16, 20]:
        hi_n, lo_n = None, 0.0
        for b in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.60]:
            st = solve_sdp_1d(L, 20.0, [wc*(1-b/2), wc*(1+b/2)], thetas_sin, chi_max, eps_tol, eta, N=N, lossy=False)
            if st == "infeasible":
                hi_n = b; break
            elif st in ("optimal", "optimal_inaccurate"):
                lo_n = b
        print(f"  N={N:2d} (dz={L/N:.4f} lam): last_feas={lo_n:.2f}, first_infeas={hi_n}")
        conv.append({"N": N, "dz": L/N, "last_feas": lo_n, "first_infeas": hi_n})
    results["sdp_1d_conv"] = conv

    with open("submission/PC-004714/sdp_1d_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved submission/PC-004714/sdp_1d_results.json")


if __name__ == "__main__":
    main()
