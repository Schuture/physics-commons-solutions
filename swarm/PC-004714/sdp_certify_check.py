#!/usr/bin/env python3
"""SCS residuals and forward convergence for the discrete 2D relaxation.

The numerical statuses here are not continuum infeasibility certificates.
"""
from pathlib import Path
import json, time
import numpy as np
import scipy.linalg as la
import cvxpy as cp
if __package__:
    from .sdp_bound_2d import build_grid, green_matrix_2d, eval_field_operator, angular_spectrum_prop, make_modes_and_ref, forward_vie
    from .run_sdp_benchmarks import add_hermitian_eq
else:
    from sdp_bound_2d import build_grid, green_matrix_2d, eval_field_operator, angular_spectrum_prop, make_modes_and_ref, forward_vie
    from run_sdp_benchmarks import add_hermitian_eq


def solve_2d_with_stats(D, L, F, R, ws, chi_max, eps_tol, eta, ny, nz, lossy=False, eps_scs=1e-4, max_iters=8000):
    pts, dy, dz, dA = build_grid(D, L, ny, nz)
    N, K, Nf = len(pts), 2, len(ws)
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
        f_inc, _, w_obs, U_in_fine = make_modes_and_ref(D, L, F, R, w, y_obs, ny_ref=256, mode_type="gauss")
        lp = np.ones_like(y_fine, dtype=np.complex128) if np.isinf(F) else np.exp(-1j * w * np.sign(F) * (np.sqrt(F**2 + y_fine**2) - abs(F)))
        Ur_f = np.column_stack([angular_spectrum_prop(U_in_fine[:, k] * lp, y_fine, w, R * L + 0.25) for k in range(K)])
        Ur_o = np.column_stack([np.interp(y_obs, y_fine, Ur_f[:, k].real) + 1j * np.interp(y_obs, y_fine, Ur_f[:, k].imag) for k in range(K)]) * w_obs
        Gs.append(G); Cs.append(C * w_obs); Evacs.append(f_inc(pts_obs) * w_obs); Eincs.append(f_inc(pts)); Urefs.append(Ur_o)
        smax_list.append(float(la.svdvals(Ur_o)[0]))

    X = cp.Variable((dim, dim), hermitian=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    p_idx = lambda l, k: slice(1 + (l * K + k) * N, 1 + (l * K + k + 1) * N)
    a_idx = lambda l: 1 + q * N + l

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
            Hs = 0.5 * (H_i + H_i.H)
            cons += [Hs >> 0, chi_max * Hs - P_i >> 0, chi_max * E_i - Hs >> 0]
        else:
            for l in range(Nf):
                sl_a = slice(l * K, (l + 1) * K)
                Al, Bl = A_i[sl_a, :], B_i[sl_a, :]
                El, Hl, Pl = Bl @ X @ Bl.conj().T, Bl @ X @ Al.conj().T, Al @ X @ Al.conj().T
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
    prob.solve(solver=cp.SCS, eps=eps_scs, max_iters=max_iters)
    stats = prob.solver_stats
    extra = stats.extra_stats if stats and hasattr(stats, "extra_stats") else None
    info_d = {}
    if isinstance(extra, dict) and "info" in extra:
        inf = extra["info"]
        info_d = {k: float(inf[k]) if np.isfinite(inf[k]) else None for k in ["res_pri", "res_dual", "res_infeas", "gap", "iter"] if k in inf}
    return {"ny": ny, "nz": nz, "N": N, "dim": dim, "lossy": lossy, "status": prob.status, "scs_info": info_d}


def main():
    t0 = time.time()
    D, L, F, R, chi2, eps2, eta2 = 3.0, 0.5, 3.0, 6.0, 1.5, 0.15, 0.60
    wc = 2 * np.pi
    out = {}

    # 1. VIE validation at chi = 1.5 (n = 1.581, lam_diel = 0.632 lam_c)
    print("=== VIE Grid Validation at chi=1.5 (D=3, L=0.5, w=wc) ===")
    y_obs = -D / 2 + (np.arange(24) + 0.5) * (D / 24)
    pts_obs = np.column_stack([y_obs, np.full(24, L + 0.25)])
    prev, vie_rows = None, []
    for ny, nz in [(8, 2), (10, 2), (12, 2), (10, 3), (12, 3), (18, 4), (24, 6)]:
        pts, dy, dz, dA = build_grid(D, L, ny, nz)
        G = green_matrix_2d(pts, dA, wc)
        C = eval_field_operator(pts_obs, pts, dA, wc)
        fi, _, wo, _ = make_modes_and_ref(D, L, np.inf, 1.0, wc, y_obs, ny_ref=256, mode_type="gauss")
        _, _, T = forward_vie(np.full(len(pts), chi2), G, fi(pts), C * wo, fi(pts_obs) * wo)
        p0 = float(np.sum(np.abs(T[:, 0])**2))
        df = float(la.norm(T - prev)) if prev is not None else None
        print(f"  ({ny:2d}x{nz}, dy={dy:.3f}, dz={dz:.3f}): P0={p0:.5f}, ||dT||={df if df is not None else 'n/a'}")
        vie_rows.append({"ny": ny, "nz": nz, "dy": dy, "dz": dz, "P0": p0, "dT": df})
        prev = T
    p0_ref = vie_rows[-1]["P0"]
    for row in vie_rows:
        row["P0_rel_err_vs_24x6"] = float((row["P0"] - p0_ref) / p0_ref)
    out["vie_conv_chi15"] = vie_rows

    # 2. Flagship 2D SDP check: F=3.0, R=6.0 (RL=F) and pure lens R=1.0, chi_max=1.5, eps=0.15, eta=0.60
    print("\n=== High-Acc SDP Check: F=3.0, R=6.0 & Pure Lens R=1.0 ===")
    checks = []
    for R_c, ny, nz, b, lossy in [
        (1.0,  8, 2, 0.00, False),
        (1.0,  8, 2, 0.20, False),
        (1.0, 10, 2, 0.00, False),
        (1.0, 10, 2, 0.20, False),
        (6.0, 10, 2, 0.00, False),
        (6.0, 10, 2, 0.20, False),
        (6.0, 12, 2, 0.00, False),
        (6.0, 12, 2, 0.10, False),
        (6.0, 12, 2, 0.20, False),
        (6.0, 12, 2, 0.20, True),
        (6.0, 10, 3, 0.00, False),
        (6.0, 10, 3, 0.20, False),  # +1 size beyond in BOTH nz AND N (N=30, dim=123)!
    ]:
        ws = [wc * (1 - b / 2), wc * (1 + b / 2)]
        res = solve_2d_with_stats(D, L, F, R_c, ws, chi2, eps2, eta2, ny, nz, lossy=lossy, eps_scs=1e-4, max_iters=8000)
        res["F"] = F
        res["R"] = R_c
        res["b"] = b
        print(f"  (R={R_c:.1f}, {ny:2d}x{nz}, N={ny*nz:2d}, dim={res['dim']:3d}) b={b:.2f} {'lossy' if lossy else 'disp '}: "
              f"{res['status']:22s} info={res['scs_info']}", flush=True)
        checks.append(res)
    out["flagship_checks"] = checks
    path = Path(__file__).with_name("sdp_certify_results.json")
    with path.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nDone in {time.time() - t0:.1f}s. Saved {path.name}")



if __name__ == "__main__":
    main()
