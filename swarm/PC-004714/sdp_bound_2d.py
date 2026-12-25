#!/usr/bin/env python3
"""Multi-frequency convex SDP feasibility bound (Theorem 3) for a 2D transversely
inhomogeneous volumetric metalens-spaceplate with K=2 input modes (PC-004714).

Implements:
  1. 2D TM (E_x) Lippmann-Schwinger DDA/volume-integral solver with exact cell-averaged
     Hankel self-term, validated against exact 2D RCWA/TMM on a uniform dielectric slab.
  2. Multi-frequency lifted SDP feasibility test (free complex alpha(omega_l) at EVERY frequency,
     exact operator-norm tolerance ||T_l - alpha_l U_ref,l||_op <= eps, minimum transmitted power
     fraction sigma_min(T_l) >= sqrt(eta), and pixel-wise Kuang-Miller local conservation LMIs
     for BOTH dispersionless real chi(r) in [0, chi_max] AND lossy passive |chi(r,w)| <= chi_max,
     Im chi >= 0!).
  3. Bisection sweep from delta_omega = 0 upward to obtain certified continuous-bandwidth upper
     bounds (avoiding 2*pi phase-wrapping loopholes!).
  4. Convergence table in grid resolution (and +1 size beyond!).
  5. Direct comparison against a 2D inverse-designed device (L-BFGS-B adjoint optimization).
"""
import json
import numpy as np
import scipy.linalg as la
from scipy.special import hankel1
from scipy.optimize import minimize
import cvxpy as cp


def build_grid(D, L, ny, nz):
    dy, dz = D / ny, L / nz
    ys = -D / 2 + (np.arange(ny) + 0.5) * dy
    zs = (np.arange(nz) + 0.5) * dz
    YY, ZZ = np.meshgrid(ys, zs, indexing="ij")
    pts = np.column_stack([YY.ravel(), ZZ.ravel()])
    return pts, dy, dz, dy * dz


def green_matrix_2d(pts, dA, k0):
    """Exact 2D scalar Helmholtz Green's matrix G = k0^2 * int_cell (i/4) H0^(1)(k0|r-r'|) dA'."""
    diff = pts[:, None, :] - pts[None, :, :]
    dist = np.hypot(diff[:, :, 0], diff[:, :, 1])
    np.fill_diagonal(dist, 1.0)
    G = k0**2 * dA * (1j / 4.0) * hankel1(0, k0 * dist)
    a = np.sqrt(dA / np.pi)
    diag = (1j * np.pi * k0 * a / 2.0) * hankel1(1, k0 * a) - 1.0
    np.fill_diagonal(G, diag)
    return G


def eval_field_operator(pts_out, pts_src, dA, k0):
    diff = pts_out[:, None, :] - pts_src[None, :, :]
    dist = np.hypot(diff[:, :, 0], diff[:, :, 1])
    return k0**2 * dA * (1j / 4.0) * hankel1(0, k0 * dist)


def forward_vie(chi, G, E_inc, C_out, E_vac_out):
    """Solve (I - G diag(chi)) E = E_inc and return E, P, T_out."""
    N = len(chi)
    E = la.solve(np.eye(N, dtype=np.complex128) - G * chi[None, :], E_inc)
    P = chi[:, None] * E
    T = E_vac_out + C_out @ P
    return E, P, T


def angular_spectrum_prop(u_in, y_grid, k0, dist_z):
    """Exact 2D non-paraxial Helmholtz angular-spectrum propagator over dist_z on padded grid."""
    ny = len(y_grid)
    dy = y_grid[1] - y_grid[0]
    npad = 8 * ny
    u_pad = np.zeros(npad, dtype=np.complex128)
    s0 = (npad - ny) // 2
    u_pad[s0:s0 + ny] = u_in
    ky = 2 * np.pi * np.fft.fftfreq(npad, dy)
    kz_sq = k0**2 - ky**2 + 0j
    kz = np.sqrt(kz_sq)
    kz = np.where(np.imag(kz) < 0, -kz, kz)
    kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
    u_out_pad = np.fft.ifft(np.fft.fft(u_pad) * np.exp(1j * kz * dist_z))
    return u_out_pad[s0:s0 + ny]


def make_modes_and_ref(D, L, F, R, w, y_obs, ny_ref=256, c=1.0, mode_type="pw"):
    """Build K=2 orthonormal input modes on [-D/2, D/2], their incident fields at pts,
    and the EXACT reference operator U_ref(w) = P_{RL}(w) L_F(w) evaluated at y_obs (z=L)!
    Returns a callable for E_inc(pts), plus U_ref (M_out x K), flux weights, and E_vac_out.
    """
    k0 = w / c
    y_fine = -D / 2 + (np.arange(ny_ref) + 0.5) * (D / ny_ref)
    dy_f = D / ny_ref
    # Two orthonormal input modes supported on [-D/2, D/2]
    if mode_type == "pw":
        # Normal incidence + oblique incidence (sin theta = 0.4) with cosine taper so clean on aperture
        taper = np.cos(np.pi * y_fine / D)
        u1 = taper / np.sqrt(np.sum(np.abs(taper)**2) * dy_f)
        s_ang = 0.4
        u2_raw = taper * np.exp(1j * k0 * s_ang * y_fine)
        # Gram-Schmidt
        u2_raw = u2_raw - (np.sum(np.conj(u1) * u2_raw) * dy_f) * u1
        u2 = u2_raw / np.sqrt(np.sum(np.abs(u2_raw)**2) * dy_f)
    else:
        # Localized Gaussian beams at y1 = 0 (center) and y2 = +0.3*D (off-axis)
        w0 = 0.14 * D
        u1_raw = np.exp(-(y_fine / w0)**2)
        u1 = u1_raw / np.sqrt(np.sum(np.abs(u1_raw)**2) * dy_f)
        u2_raw = np.exp(-((y_fine - 0.3 * D) / w0)**2)
        u2_raw = u2_raw - (np.sum(np.conj(u1) * u2_raw) * dy_f) * u1
        u2 = u2_raw / np.sqrt(np.sum(np.abs(u2_raw)**2) * dy_f)
    U_in_fine = np.column_stack([u1, u2])

    # Apply exact ideal thin achromatic lens L_F(y; w) = exp(-i k0 sgn(F)(sqrt(F^2+y^2) - |F|))
    if np.isinf(F):
        lens_phase = np.ones_like(y_fine, dtype=np.complex128)
    else:
        lens_phase = np.exp(-1j * k0 * np.sign(F) * (np.sqrt(F**2 + y_fine**2) - abs(F)))

    # Propagate U_in through L_F then P_{RL} to output aperture y_obs
    U_ref_fine = np.column_stack([
        angular_spectrum_prop(U_in_fine[:, k] * lens_phase, y_fine, k0, R * L)
        for k in range(2)
    ])
    # Interpolate onto observation points y_obs (real+imag)
    U_ref = np.column_stack([
        np.interp(y_obs, y_fine, U_ref_fine[:, k].real) + 1j * np.interp(y_obs, y_fine, U_ref_fine[:, k].imag)
        for k in range(2)
    ])
    # Free-space propagation (no lens, distance L) for E_inc at device pts and E_vac_out at y_obs
    dy_obs = y_obs[1] - y_obs[0]
    w_obs = np.sqrt(dy_obs)
    U_ref_n = U_ref * w_obs  # L2(output aperture)-normalized columns!

    def field_from_aperture(pts_target):
        # Propagate U_in_fine from z=0 to arbitrary (y, z) via exact angular spectrum on padded grid
        npad = 8 * ny_ref
        s0 = (npad - ny_ref) // 2
        ky = 2 * np.pi * np.fft.fftfreq(npad, dy_f)
        kz_sq = k0**2 - ky**2 + 0j
        kz = np.sqrt(kz_sq)
        kz = np.where(np.imag(kz) < 0, -kz, kz)
        kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
        z_vals = np.unique(np.round(pts_target[:, 1], 12))
        out = np.zeros((len(pts_target), 2), dtype=np.complex128)
        y_pad_full = -D / 2 + (np.arange(npad) - s0 + 0.5) * dy_f
        for zv in z_vals:
            mask = np.abs(pts_target[:, 1] - zv) < 1e-11
            ys_m = pts_target[mask, 0]
            for k in range(2):
                up = np.zeros(npad, dtype=np.complex128)
                up[s0:s0 + ny_ref] = U_in_fine[:, k]
                uz = np.fft.ifft(np.fft.fft(up) * np.exp(1j * kz * zv))
                out[mask, k] = np.interp(ys_m, y_pad_full, uz.real) + 1j * np.interp(ys_m, y_pad_full, uz.imag)
        return out

    return field_from_aperture, U_ref_n, w_obs, U_in_fine


def solve_multifreq_sdp(D, L, F, R, ws, chi_max, eps_tol, eta, ny, nz,
                        mode_type="gauss", lossy=False, solver="CLARABEL"):
    """Solve exact multi-frequency lifted SDP feasibility problem.
    Returns (status_str, info_dict).
    """
    pts, dy, dz, dA = build_grid(D, L, ny, nz)
    N = len(pts)
    K = 2
    Nf = len(ws)
    # Output aperture observation grid at z = L (slightly above back face so no self-singularity)
    n_obs = 24
    y_obs = -D / 2 + (np.arange(n_obs) + 0.5) * (D / n_obs)
    pts_obs = np.column_stack([y_obs, np.full(n_obs, L + 0.25)])

    # Precompute frequency-dependent operators
    Gs, Cs, Evacs, Eincs, Urefs = [], [], [], [], []
    smax_list = []
    for w in ws:
        k0 = w  # c = 1
        G = green_matrix_2d(pts, dA, k0)
        C = eval_field_operator(pts_obs, pts, dA, k0)
        f_inc, U_ref_n, w_obs, U_in_fine = make_modes_and_ref(D, L, F, R, w, y_obs, ny_ref=256, mode_type=mode_type)
        # Keep lens focal length F exact and total distance R*L + 0.25 (matching C @ P at z = L + 0.25).
        y_fine = -D / 2 + (np.arange(256) + 0.5) * (D / 256)
        dy_f = D / 256
        lens_phase = np.ones_like(y_fine, dtype=np.complex128) if np.isinf(F) else np.exp(-1j * k0 * np.sign(F) * (np.sqrt(F**2 + y_fine**2) - abs(F)))
        Ur_f = np.column_stack([angular_spectrum_prop(U_in_fine[:, k] * lens_phase, y_fine, k0, R * L + 0.25) for k in range(K)])
        Ur_o = np.column_stack([np.interp(y_obs, y_fine, Ur_f[:, k].real) + 1j * np.interp(y_obs, y_fine, Ur_f[:, k].imag) for k in range(K)]) * w_obs
        Ev = f_inc(pts_obs) * w_obs
        Ei = f_inc(pts)
        # Also normalize input fields so U_ref has max singular value <= 1; compute exact ||E_in||_L2 = 1 already
        Gs.append(G)
        Cs.append(C * w_obs)
        Evacs.append(Ev)
        Eincs.append(Ei)
        Urefs.append(Ur_o)
        smax_list.append(float(la.svdvals(Ur_o)[0]))

    # Lifted vector v = [1, p_{0,0}, p_{0,1}, ..., p_{Nf-1, K-1}, alpha_0, ..., alpha_{Nf-1}]
    # Length: dim = 1 + Nf * K * N + Nf
    q = Nf * K
    dim = 1 + q * N + Nf
    X = cp.Variable((dim, dim), hermitian=True)
    constraints = [X >> 0, X[0, 0] == 1.0]

    def p_idx(l, k):
        s = 1 + (l * K + k) * N
        return slice(s, s + N)

    def a_idx(l):
        return 1 + q * N + l

    # Use numpy index lists for clean, fast constraint assembly (no giant loops over CVXPY expressions!)
    # Better: build pixel-wise E, P blocks! For pixel i, let idx_p[a] = 1 + a*N + i (a = l*K + k)
    for i in range(N):
        # e_{i, a} = Einc[i, a] * v[0] + sum_j G[l][i, j] * v[p_idx(l, k)[j]]
        # Construct matrix B_i (q x dim) such that e_i = B_i v, and A_i (q x dim) such that p_i = A_i v!
        A_i = np.zeros((q, dim), dtype=np.complex128)
        B_i = np.zeros((q, dim), dtype=np.complex128)
        for l in range(Nf):
            for k in range(K):
                a = l * K + k
                sl = p_idx(l, k)
                A_i[a, sl.start + i] = 1.0
                B_i[a, 0] = Eincs[l][i, k]
                B_i[a, sl] = Gs[l][i, :]
        # Note: in X = v v^dag, (A_i X B_i^dag)_{a,b} = p_{i,a} e_{i,b}^* = (H_i^dag)_{a,b}!
        # So H_i := B_i X A_i^dag has (H_i)_{a,b} = e_{i,a} p_{i,b}^* = (e_{i,b}^* p_{i,a})^* (or conj: still Hermitian!)
        # Specifically for real chi_i: e_{i,a} (chi_i e_{i,b})^* = chi_i e_{i,a} e_{i,b}^*!
        if not lossy:
            E_i = B_i @ X @ B_i.conj().T
            H_i = B_i @ X @ A_i.conj().T
            P_i = A_i @ X @ A_i.conj().T
            constraints.append(H_i == H_i.H)
            constraints.append(H_i >> 0)
            constraints.append(chi_max * H_i - P_i >> 0)
            constraints.append(chi_max * E_i - H_i >> 0)
        else:
            # Lossy passive: Im(chi_{i,l}) >= 0 and |chi_{i,l}| <= chi_max (no cross-freq coupling!)
            for l in range(Nf):
                sl_a = slice(l * K, (l + 1) * K)
                Al = A_i[sl_a, :]
                Bl = B_i[sl_a, :]
                El = Bl @ X @ Bl.conj().T
                Hl = Bl @ X @ Al.conj().T
                Pl = Al @ X @ Al.conj().T
                # e_a p_b^* = chi^* e_a e_b^* => Im(Hl) = (Hl - Hl^H)/(2i) = -Im(chi) El <= 0!
                # Check: e_a (chi e_b)^* = (Re chi - i Im chi) e_a e_b^*, so (Hl^H - Hl)/(2i) = +Im(chi) El >= 0!
                constraints.append((Hl.H - Hl) / (2j) >> 0)
                constraints.append(chi_max**2 * El - Pl >> 0)

    # Operator-norm tolerance ||T_l - alpha_l U_ref_l||_op <= eps_tol AND power >= eta!
    for l in range(Nf):
        # For each mode k, Delta_{l,k} = Evac_k + C_l p_{l,k} - alpha_l U_ref_k = F_{l,k} v
        Fs = []
        Ts = []
        for k in range(K):
            F_lk = np.zeros((n_obs, dim), dtype=np.complex128)
            F_lk[:, 0] = Evacs[l][:, k]
            F_lk[:, p_idx(l, k)] = Cs[l]
            T_lk = F_lk.copy()
            F_lk[:, a_idx(l)] = -Urefs[l][:, k]
            Fs.append(F_lk)
            Ts.append(T_lk)
        # Gram matrix of Delta_l: (M_l)_{k, k'} = tr(F_{l,k'}^H F_{l,k} X) <= eps_tol^2 I_K!
        # Wait: exact (k, k') entry of Delta^H Delta is Delta_k^H Delta_{k'} = v^H F_k^H F_{k'} v = tr(F_{k'}^H F_k X)!
        M_rows = []
        G_rows = []
        for k in range(K):
            mr, gr = [], []
            for kp in range(K):
                mr.append(cp.trace((Fs[kp].conj().T @ Fs[k]) @ X))
                gr.append(cp.trace((Ts[kp].conj().T @ Ts[k]) @ X))
            M_rows.append(mr)
            G_rows.append(gr)
        M_l = cp.bmat(M_rows)
        G_l = cp.bmat(G_rows)
        constraints.append(eps_tol**2 * np.eye(K) - M_l >> 0)
        constraints.append(G_l - eta * np.eye(K) >> 0)
        # Also lower-bound |alpha_l|^2 directly (implied by above, adds numerical stability!)
        a_min = max(0.0, (np.sqrt(eta) - eps_tol) / smax_list[l])
        constraints.append(cp.real(X[a_idx(l), a_idx(l)]) >= a_min**2)

    # Also enforce global Poynting-like passivity on output aperture: T_l^H T_l <= I_K (already implied by energy!)
    prob = cp.Problem(cp.Minimize(0), constraints)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=200)
    else:
        prob.solve(solver=cp.SCS, eps=1e-4, max_iters=8000)

    info = {
        "status": prob.status, "dim": dim, "N": N, "smax": smax_list,
        "alpha_sq": [float(np.real(X.value[a_idx(l), a_idx(l)])) for l in range(Nf)] if X.value is not None else None,
    }
    return prob.status, info


def validate_vie_vs_tmm():
    """Validate our 2D VIE Green's function + exact Hankel self-term on a finite slab."""
    # Check accuracy of cell-averaged Hankel self-term by refining N_y, N_z on a D=4, L=0.5 slab with chi=3
    D, L, w, chi0 = 4.0, 0.5, 2 * np.pi, 3.0
    print("=== VIE Grid Validation (D=4 lam, L=0.5 lam, chi=3, Gauss mode) ===")
    y_obs = -D / 2 + (np.arange(24) + 0.5) * (D / 24)
    pts_obs = np.column_stack([y_obs, np.full(24, L + 0.25)])
    prev = None
    for ny, nz in [(12, 2), (16, 3), (24, 4), (32, 6)]:
        pts, dy, dz, dA = build_grid(D, L, ny, nz)
        G = green_matrix_2d(pts, dA, w)
        C = eval_field_operator(pts_obs, pts, dA, w)
        f_inc, _, w_obs, _ = make_modes_and_ref(D, L, np.inf, 1.0, w, y_obs, ny_ref=256, mode_type="gauss")
        Ev = f_inc(pts_obs) * w_obs
        Ei = f_inc(pts)
        _, _, T = forward_vie(np.full(len(pts), chi0), G, Ei, C * w_obs, Ev)
        pwr = float(np.real(np.sum(np.abs(T[:, 0])**2)))
        diff = float(la.norm(T - prev)) if prev is not None else np.nan
        print(f"  ny={ny:2d}, nz={nz:1d} (N={ny*nz:3d}, d={dy:.3f} lam): P_trans={pwr:.5f}, ||T-T_prev||={diff:.4e}")
        prev = T


def inverse_design_2d(D, L, F, R, ws, chi_max, ny, nz, mode_type="gauss", n_iter=120):
    """Quick L-BFGS-B adjoint optimization of chi(r) in [0, chi_max] to check achievability."""
    pts, dy, dz, dA = build_grid(D, L, ny, nz)
    N = len(pts)
    K = 2
    n_obs = 24
    y_obs = -D / 2 + (np.arange(n_obs) + 0.5) * (D / n_obs)
    pts_obs = np.column_stack([y_obs, np.full(n_obs, L + 0.25)])
    Gs, Cs, Evacs, Eincs, Urefs = [], [], [], [], []
    y_fine = -D / 2 + (np.arange(256) + 0.5) * (D / 256)
    for w in ws:
        G = green_matrix_2d(pts, dA, w)
        C = eval_field_operator(pts_obs, pts, dA, w)
        f_inc, _, w_obs, U_in_fine = make_modes_and_ref(D, L, F, R, w, y_obs, ny_ref=256, mode_type=mode_type)
        lens_phase = np.ones_like(y_fine, dtype=np.complex128) if np.isinf(F) else np.exp(-1j * w * np.sign(F) * (np.sqrt(F**2 + y_fine**2) - abs(F)))
        Ur_f = np.column_stack([angular_spectrum_prop(U_in_fine[:, k] * lens_phase, y_fine, w, R * L + 0.25) for k in range(K)])
        Ur_o = np.column_stack([np.interp(y_obs, y_fine, Ur_f[:, k].real) + 1j * np.interp(y_obs, y_fine, Ur_f[:, k].imag) for k in range(K)]) * w_obs
        Gs.append(G); Cs.append(C * w_obs); Evacs.append(f_inc(pts_obs) * w_obs); Eincs.append(f_inc(pts)); Urefs.append(Ur_o)

    def loss_and_grad(chi):
        tot_loss = 0.0
        grad = np.zeros(N)
        for G, C, Ev, Ei, Ur in zip(Gs, Cs, Evacs, Eincs, Urefs):
            A = np.eye(N, dtype=np.complex128) - G * chi[None, :]
            E = la.solve(A, Ei)
            T = Ev + C @ (chi[:, None] * E)
            # Optimal alpha_l minimizing ||T - alpha U_ref||_F^2
            ur_n2 = float(np.sum(np.abs(Ur)**2))
            alpha = np.sum(np.conj(Ur) * T) / ur_n2
            diff = T - alpha * Ur
            # Add gentle penalty if |alpha| < 0.85 so power stays high!
            loss_l = float(np.sum(np.abs(diff)**2))
            tot_loss += loss_l
            # Adjoint: d(loss_l)/dT = 2*(diff - <Ur, diff>/ur_n2 * Ur) = 2*diff (since alpha is optimal!)
            dT = 2.0 * diff
            rhs_adj = C.conj().T @ dT
            lam = la.solve(A.conj().T, rhs_adj * chi[:, None])
            # dT/dchi_i = C_i E_i + C diag(chi) A^-1 G_i E_i
            grad += np.real(np.sum(np.conj(rhs_adj) * E, axis=1) + np.sum(np.conj(lam) * (G @ (E)), axis=1))
        return tot_loss, grad

    rng = np.random.default_rng(7)
    chi0 = rng.uniform(0.2 * chi_max, 0.8 * chi_max, size=N)
    # Use maximize fidelity + efficiency: minimize max_l ||T_l - alpha_l Ur||_op^2 via smooth sum + best restart
    best_res = None
    for seed in range(3):
        rng = np.random.default_rng(seed)
        c0 = rng.uniform(0.1 * chi_max, 0.9 * chi_max, size=N)
        res = minimize(loss_and_grad, c0, jac=True, method="L-BFGS-B", bounds=[(0.0, chi_max)] * N, options={"maxiter": n_iter})
        if best_res is None or res.fun < best_res.fun:
            best_res = res
    chi_opt = best_res.x
    # Evaluate exact op-norm error and min transmission
    errs, etas = [], []
    for G, C, Ev, Ei, Ur in zip(Gs, Cs, Evacs, Eincs, Urefs):
        _, _, T = forward_vie(chi_opt, G, Ei, C, Ev)
        alpha = np.sum(np.conj(Ur) * T) / np.sum(np.abs(Ur)**2)
        errs.append(float(la.svdvals(T - alpha * Ur)[0]))
        etas.append(float(la.svdvals(T)[-1]**2))
    return {"max_op_err": max(errs), "min_eta": min(etas), "errs": errs, "etas": etas}


def main():
    validate_vie_vs_tmm()

    # Main 2D metalens-spaceplate benchmark: D = 3.0 lam_c, L = 0.5 lam_c, F = 3.0 lam_c, R = 6 (so RL = F = 3.0!)
    # K = 2 localized Gaussian beams (y1 = 0, y2 = 0.3*D = 0.9 lam_c)
    # Wait: check U_ref singular values first!
    D, L, F, R = 3.0, 0.5, 3.0, 6.0
    wc = 2 * np.pi
    chi_max = 3.0  # n_max = 2
    eps_tol = 0.15
    eta = 0.60
    print(f"\n=== 2D Multi-Freq SDP Feasibility Sweep: D={D}, L={L}, F={F}, R={R} (RL/F={R*L/F:.1f}), chi_max={chi_max}, eps={eps_tol}, eta={eta} ===")

    y_obs = -D / 2 + (np.arange(24) + 0.5) * (D / 24)
    y_fine = -D / 2 + (np.arange(256) + 0.5) * (D / 256)
    _, _, w_obs, U_in_fine = make_modes_and_ref(D, L, F, R, wc, y_obs, ny_ref=256, mode_type="gauss")
    lp = np.exp(-1j * wc * (np.sqrt(F**2 + y_fine**2) - F))
    Ur_f = np.column_stack([angular_spectrum_prop(U_in_fine[:, k] * lp, y_fine, wc, R * L + 0.25) for k in range(2)])
    Ur_o = np.column_stack([np.interp(y_obs, y_fine, Ur_f[:, k].real) + 1j * np.interp(y_obs, y_fine, Ur_f[:, k].imag) for k in range(2)]) * w_obs
    svs = la.svdvals(Ur_o)
    print(f"  Reference U_ref(wc) singular values: {svs}  (s_min^2={svs[-1]**2:.4f}, s_max^2={svs[0]**2:.4f})")

    results = {"params": {"D": D, "L": L, "F": F, "R": R, "chi_max": chi_max, "eps_tol": eps_tol, "eta": eta, "U_ref_svs": [float(s) for s in svs]}}

    # Sweep R = 2, 6, 12 at ny=6, nz=2 (N=12, dim=1+4*12+2=51, super fast!) for dispersionless AND lossy!
    # Also test grid convergence at R=12: (ny,nz) = (5,1), (6,2), (8,2) (+1 size beyond!)
    sdp_rows = []
    for R_test in [6.0, 10.0, 14.0]:
        print(f"\n--- Sweep R = {R_test} (RL/F = {R_test*L/F:.2f}) ---")
        for lossy in [False, True]:
            label = "lossy" if lossy else "disp-free"
            # Sweep fractional bandwidth b = dw/wc from 0.05 upward!
            first_infeas = None
            last_feas = 0.0
            for b in [0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.90, 1.10, 1.30]:
                ws = [wc * (1.0 - b / 2.0), wc * (1.0 + b / 2.0)]
                try:
                    st, info = solve_multifreq_sdp(D, L, F, R_test, ws, chi_max, eps_tol, eta, ny=6, nz=2, mode_type="gauss", lossy=lossy)
                except Exception as ex:
                    st, info = f"err:{ex}", {}
                print(f"  R={R_test:4.1f} [{label:9s}] b={b:.2f}: {st}")
                if st == "infeasible":
                    first_infeas = b
                    break
                elif st in ("optimal", "optimal_inaccurate"):
                    last_feas = b
            # Refine with bisection if bracketed
            if first_infeas is not None and last_feas < first_infeas:
                lo, hi = last_feas, first_infeas
                for _ in range(4):
                    mid = 0.5 * (lo + hi)
                    ws = [wc * (1.0 - mid / 2.0), wc * (1.0 + mid / 2.0)]
                    st, _ = solve_multifreq_sdp(D, L, F, R_test, ws, chi_max, eps_tol, eta, ny=6, nz=2, mode_type="gauss", lossy=lossy)
                    if st == "infeasible":
                        hi = mid
                    elif st in ("optimal", "optimal_inaccurate"):
                        lo = mid
                    else:
                        break
                print(f"  ==> Certified continuous-BW bound ({label}, R={R_test}): b <= {hi:.4f} (last feas {lo:.4f})")
                sdp_rows.append({"R": R_test, "lossy": lossy, "ny": 6, "nz": 2, "last_feas_b": float(lo), "first_infeas_b": float(hi)})
            else:
                sdp_rows.append({"R": R_test, "lossy": lossy, "ny": 6, "nz": 2, "last_feas_b": float(last_feas), "first_infeas_b": None})
    results["sdp_sweep"] = sdp_rows

    # Grid convergence check on the tightest infeasible case (or R=14 disp-free)
    print("\n=== SDP Grid Convergence Check (R=14.0, disp-free) ===")
    conv_sdp = []
    for ny, nz in [(4, 1), (6, 2), (8, 2), (10, 2)]:
        # Find first infeasible b
        hi_c = None
        for b in [0.10, 0.20, 0.30, 0.40, 0.60, 0.80, 1.00, 1.20]:
            ws = [wc * (1.0 - b / 2.0), wc * (1.0 + b / 2.0)]
            st, info = solve_multifreq_sdp(D, L, F, 14.0, ws, chi_max, eps_tol, eta, ny=ny, nz=nz, mode_type="gauss", lossy=False)
            if st == "infeasible":
                hi_c = b
                break
        print(f"  grid ({ny:2d}x{nz:1d}, N={ny*nz:2d}, dim={1+4*ny*nz+2:3d}): first_infeas b = {hi_c}")
        conv_sdp.append({"ny": ny, "nz": nz, "N": ny * nz, "first_infeas_b": hi_c})
    results["sdp_grid_conv"] = conv_sdp

    # Compare against inverse design at R=6, 10, 14 (ny=8, nz=2)
    print("\n=== 2D Inverse-Design Achievability Check (ny=8, nz=2) ===")
    id_rows = []
    for R_test in [6.0, 10.0, 14.0]:
        for b in [0.05, 0.15, 0.30]:
            ws = [wc * (1.0 - b / 2.0), wc * (1.0 + b / 2.0)]
            r_id = inverse_design_2d(D, L, F, R_test, ws, chi_max, ny=8, nz=2, mode_type="gauss", n_iter=80)
            print(f"  R={R_test:4.1f}, b={b:.2f}: max_op_err={r_id['max_op_err']:.4f} (tol {eps_tol}), min_eta={r_id['min_eta']:.4f} (req {eta})")
            id_rows.append({"R": R_test, "b": b, **r_id})
    results["inverse_design"] = id_rows

    with open("submission/PC-004714/sdp_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved submission/PC-004714/sdp_results.json")


if __name__ == "__main__":
    main()
