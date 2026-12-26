"""Part A: Local block analysis, examples of failure and Sobolev preconditioning
for alternating path deformation of multi-field O(3) bounces.

Compare the linearized maps with nonlinear iterations.
  - Fixed-profile normal update with m=1, m=3, m=10 inner steps and m=inf (T_inf)
  - Arc-length spline experiment inspired by arXiv:2305.02357, Eq. (3.68)
  - Sobolev-preconditioned iteration u_perp <- u_perp - alpha * (-Delta_r + mu^2 I)^{-1} S_perp u_perp
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.linalg import eigh, eigvals, solve
from scipy.interpolate import CubicSpline

from potentials import get_primary_models, Z2ThreeFieldTrap
from coupled_det import solve_bounce_bvp


def make_fvm_radial(nr, rmax):
    """Symmetric cell-centered finite-volume discretization of -Delta_r = -u'' - (2/r) u'
    with zero flux at r=0 and a zero outer ghost value.
    Self-adjoint in inner product <u, v>_w = sum r_j^2 h u_j v_j.
    """
    h = rmax / nr
    r = (np.arange(nr) + 0.5) * h
    w = r**2 * h
    rp = (np.arange(nr) + 1.0) * h
    rm = np.arange(nr) * h
    K = (np.diag((rp**2 + rm**2) / h)
         + np.diag(-rp[:-1]**2 / h, 1)
         + np.diag(-rp[:-1]**2 / h, -1))
    isw = 1.0 / np.sqrt(w)
    L_sym = (K * isw[:, None]) * isw[None, :]
    return r, h, w, L_sym


def solve_fvm_bounce_exact(pot, bounce_sol, r, w, L_sym, tol=1e-13, maxit=25):
    """Refine the collocation profile on the discrete FVM grid with Newton steps."""
    nr = len(r)
    nf = pot.nf
    sw = np.sqrt(w)
    phi = bounce_sol.sol(r)[:nf].T.copy()
    u = (phi * sw[:, None]).ravel()
    L_full = np.kron(L_sym, np.eye(nf))
    for _ in range(maxit):
        phi = u.reshape(nr, nf) / sw[:, None]
        res = (L_sym @ (phi * sw[:, None]) + pot.grad(phi) * sw[:, None]).ravel()
        if np.max(np.abs(res)) < tol:
            break
        H = L_full.copy()
        Hs = pot.hess(phi)
        for j in range(nr):
            H[j * nf:(j + 1) * nf, j * nf:(j + 1) * nf] += Hs[j]
        step = solve(H, -res, assume_a="sym")
        u += step
    phi = u.reshape(nr, nf) / sw[:, None]
    dphi = bounce_sol.sol(r)[nf:].T  # Smooth derivative for the frame.
    return phi, dphi


def build_hessian_and_blocks(pot, bounce_sol, r, w, L_sym, refine_fvm=True):
    """Assemble full symmetric Hessian H and exact tangent/normal blocks (Htt, Hnn, Htn, S_perp)."""
    nr = len(r)
    nf = pot.nf
    sw = np.sqrt(w)
    if refine_fvm:
        phi, _ = solve_fvm_bounce_exact(pot, bounce_sol, r, w, L_sym)
        # Sample the smooth BVP tangent at the finite-volume centers.
        dphi = bounce_sol.sol(r)[nf:].T
    else:
        yv = bounce_sol.sol(r)
        phi = yv[:nf].T
        dphi = yv[nf:].T
    sp = np.linalg.norm(dphi, axis=1)
    # Handle exact r=0 regularity if sp small (cell-centered r_0 = 0.5*h > 0 avoids 0)
    et = dphi / sp[:, None]
    # Build orthonormal normal frame (for nf=2 unique up to sign; for nf>=3 Gram-Schmidt)
    Q_t = np.zeros((nr * nf, nr))
    Q_perp = np.zeros((nr * nf, nr * (nf - 1)))
    for j in range(nr):
        t = et[j]
        Q_t[j * nf:(j + 1) * nf, j] = t
        if nf == 2:
            nvec = np.array([-t[1], t[0]])
            Q_perp[j * nf:(j + 1) * nf, j] = nvec
        else:
            # Householder / QR completion
            A = np.eye(nf)
            A[:, 0] = t
            Qloc, _ = np.linalg.qr(A)
            if np.dot(Qloc[:, 0], t) < 0:
                Qloc[:, 0] = -Qloc[:, 0]
            for a in range(nf - 1):
                Q_perp[j * nf:(j + 1) * nf, j * (nf - 1) + a] = Qloc[:, 1 + a]

    H = np.kron(L_sym, np.eye(nf))
    Hs = pot.hess(phi)
    for j in range(nr):
        H[j * nf:(j + 1) * nf, j * nf:(j + 1) * nf] += Hs[j]

    Htt = Q_t.T @ H @ Q_t
    Hnn = Q_perp.T @ H @ Q_perp
    Htn = Q_t.T @ H @ Q_perp
    S_perp = Hnn - Htn.T @ solve(Htt, Htn, assume_a="sym")
    S_perp = 0.5 * (S_perp + S_perp.T)

    # Derrick vector v = r * phi_b' in weighted coords
    v_derr = (r[:, None] * dphi * sw[:, None]).ravel()
    derr_val = float(v_derr @ (H @ v_derr)) * 4.0 * np.pi
    u_phi = (phi * sw[:, None]).ravel()
    K_disc = 4.0 * np.pi * 0.5 * float(u_phi @ (np.kron(L_sym, np.eye(nf)) @ u_phi))
    return {
        "H": H, "Htt": Htt, "Hnn": Hnn, "Htn": Htn, "S_perp": S_perp,
        "Q_t": Q_t, "Q_perp": Q_perp, "phi_b": phi, "dphi_b": dphi,
        "et": et, "sp": sp, "derr_val": derr_val, "minus_2K": -2.0 * K_disc,
    }


def spectral_summary(blocks, L_sym, nf, alpha_list=None):
    H, Htt, Hnn, Htn, S_perp = (
        blocks["H"], blocks["Htt"], blocks["Hnn"], blocks["Htn"], blocks["S_perp"]
    )
    evH = eigh(H, eigvals_only=True)
    evtt = eigh(Htt, eigvals_only=True)
    evnn = eigh(Hnn, eigvals_only=True)
    evS = eigh(S_perp, eigvals_only=True)
    T_inf = np.eye(S_perp.shape[0]) - solve(Hnn, S_perp, assume_a="sym")
    evTinf = eigvals(T_inf).real
    alpha_crit = 2.0 / evS[-1] if evS[-1] > 0 else np.nan
    alpha_opt = 2.0 / (evS[0] + evS[-1]) if evS[0] > 0 else np.nan
    rho_opt = (evS[-1] - evS[0]) / (evS[-1] + evS[0]) if evS[0] > 0 else np.inf
    # Sobolev preconditioner M = -Delta_r + mu^2 I (with mu=1.5)
    M_1 = L_sym + (1.5**2) * np.eye(L_sym.shape[0])
    M = np.kron(M_1, np.eye(nf - 1))
    M_inv_S = solve(M, S_perp, assume_a="sym")
    evMS = eigvals(M_inv_S).real
    evMS_pos = np.sort(evMS)
    cond_MS = float(evMS_pos[-1] / evMS_pos[0]) if evMS_pos[0] > 0 else np.inf
    return {
        "n_neg_H": int(np.sum(evH < 0)),
        "lam1_H": float(evH[0]), "lam2_H": float(evH[1]),
        "n_neg_Htt": int(np.sum(evtt < 0)),
        "lam1_Htt": float(evtt[0]), "lam2_Htt": float(evtt[1]),
        "n_neg_Hnn": int(np.sum(evnn < 0)),
        "lam1_Hnn": float(evnn[0]),
        "n_neg_S": int(np.sum(evS < 0)),
        "lam1_S": float(evS[0]), "lam_max_S": float(evS[-1]),
        "cond_S": float(evS[-1] / evS[0]) if evS[0] > 0 else np.inf,
        "alpha_crit": float(alpha_crit),
        "alpha_opt": float(alpha_opt),
        "rho_1_opt": float(rho_opt),
        "T_inf_min": float(evTinf.min()),
        "T_inf_max": float(evTinf.max()),
        "rho_T_inf": float(np.max(np.abs(evTinf))),
        "MS_min": float(evMS_pos[0]),
        "MS_max": float(evMS_pos[-1]),
        "cond_MS": cond_MS,
        "derr_val": blocks["derr_val"],
        "minus_2K": blocks["minus_2K"],
    }


def run_nonlinear_path_deform(pot, blocks, r, w, L_sym, alpha, mode="explicit", m_inner=1,
                              prec_M=None, eps_init=1e-2, max_iter=120, tol=1e-11):
    """Nonlinear block iteration in a fixed frame at the discrete bounce.

    Solve Q_t^T R = 0 by Newton for the tangential coefficients dx, then hold
    dx fixed for m_inner normal steps. This has the normal-graph linearization
    under study. Away from the base point the frame stays fixed, unlike that
    of a reparameterized path. The spline test below uses a moving frame.
    """
    nr = len(r)
    nf = pot.nf
    sw = np.sqrt(w)
    phi_b = blocks["phi_b"]
    Q_t = blocks["Q_t"]
    Q_perp = blocks["Q_perp"]
    n_p = Q_perp.shape[1]

    # Seeded normal perturbation with both low and high frequencies
    rng = np.random.default_rng(123)
    u_perp = rng.standard_normal(n_p)
    u_perp = eps_init * u_perp / np.linalg.norm(u_perp)
    dx = np.zeros(nr)

    def full_res(dx_cur, up_cur):
        delta_u = Q_t @ dx_cur + Q_perp @ up_cur
        phi = phi_b + delta_u.reshape(nr, nf) / sw[:, None]
        return (L_sym @ (phi * sw[:, None]) + pot.grad(phi) * sw[:, None]).ravel(), phi

    def solve_tangential(dx_guess, up_cur):
        dx_c = dx_guess.copy()
        for _ in range(15):
            res, phi = full_res(dx_c, up_cur)
            rt = Q_t.T @ res
            if np.linalg.norm(rt) < 1e-13 * max(1.0, np.linalg.norm(up_cur)):
                return dx_c
            Hs = pot.hess(phi)
            H = np.kron(L_sym, np.eye(nf))
            for j in range(nr):
                H[j * nf:(j + 1) * nf, j * nf:(j + 1) * nf] += Hs[j]
            Htt_c = Q_t.T @ H @ Q_t
            dx_c += solve(Htt_c, -rt, assume_a="sym")
        return dx_c

    errs = [float(np.linalg.norm(u_perp))]
    for it in range(max_iter):
        dx = solve_tangential(dx, u_perp)
        if mode == "exact_inner":
            # Solve e_n . R(dx, u_perp) = 0 with dx fixed (exact m -> inf limit!)
            for _ in range(25):
                res, phi = full_res(dx, u_perp)
                rn = Q_perp.T @ res
                if np.linalg.norm(rn) < 1e-13 * max(1.0, np.linalg.norm(u_perp)):
                    break
                Hs = pot.hess(phi)
                H = np.kron(L_sym, np.eye(nf))
                for j in range(nr):
                    H[j * nf:(j + 1) * nf, j * nf:(j + 1) * nf] += Hs[j]
                Hnn_c = Q_perp.T @ H @ Q_perp
                u_perp += solve(Hnn_c, -rn, assume_a="sym")
        else:
            for _ in range(m_inner):
                res, _ = full_res(dx, u_perp)
                rn = Q_perp.T @ res
                if prec_M is not None:
                    du = solve(prec_M, rn, assume_a="sym")
                else:
                    du = rn
                u_perp = u_perp - alpha * du
        e = float(np.linalg.norm(u_perp))
        errs.append(e)
        if not np.isfinite(e) or e > 1e3:
            return {"converged": False, "iters": it + 1, "errs": errs, "emp_rate": float(errs[-1] / max(errs[-2], 1e-30))}
        if e < tol:
            # Estimate asymptotic rate from last several ratios before noise floor
            valid = [errs[k] / errs[k - 1] for k in range(2, len(errs)) if errs[k - 1] > 10 * tol]
            return {"converged": True, "iters": it + 1, "errs": errs, "emp_rate": float(np.median(valid[-8:])) if valid else None}
    valid = [errs[k] / errs[k - 1] for k in range(max(2, len(errs) - 10), len(errs)) if errs[k - 1] > 1e-14]
    return {"converged": False, "iters": max_iter, "errs": errs, "emp_rate": float(np.median(valid)) if valid else np.nan}


def arclength_reference(pot, bounce_sol, rmax, n_x):
    """Reference grid and fixed Eq. (3.68)-style scale, before perturbing M1.

    For frozen speed, the uniform natural cubic second derivative at the
    interior knots has spectral radius < 12 / dx**2. The resulting estimate
    concerns the principal curvature term only, not the full spline loop.
    """
    r_eval = np.linspace(0.0, rmax, 400)
    phi_b_eval = bounce_sol.sol(r_eval)[:2].T
    dphi_b_eval = bounce_sol.sol(r_eval)[2:].T
    # Arc length x from r=0 (phi0) to r=rmax (phi_f)
    sp = np.linalg.norm(dphi_b_eval, axis=1)
    dx_cum = np.concatenate([[0.0], np.cumsum(0.5 * (sp[:-1] + sp[1:]) * np.diff(r_eval))])
    L = dx_cum[-1]
    x_grid = np.linspace(0.0, L, n_x)
    phi_b_x = CubicSpline(dx_cum, phi_b_eval)(x_grid)
    # Scale factor from Eq. 3.68:
    d_phi = float(np.linalg.norm(phi_b_x[0] - phi_b_x[-1]))
    g_max = float(np.max(np.linalg.norm(pot.grad(phi_b_x), axis=1)))
    dx = float(L / (n_x - 1))
    vmax = float(np.max(sp))
    scale = {
        "length": float(L), "dx": dx, "speed_max": vmax,
        "d_phi": d_phi, "g_max": g_max, "alpha_per_f": d_phi / g_max,
        "alpha_x_est": dx**2 / (6.0 * vmax**2),
    }
    return scale, (r_eval, dx_cum, x_grid, phi_b_x, sp, dphi_b_eval)


def run_arclength_cosmo_test(pot, bounce_sol, rmax=16.0, n_r=140, n_x=80, f_step=0.05,
                             n_iter=60, pert_amp=0.15, trace=None):
    """Test a spline update inspired by arXiv:2305.02357, Eq. (3.68).

    Use a damped, clipped tangential iteration and an explicit update
      Delta phi(x) = -alpha * n * n.(grad V - x_dot^2 * phi_xx).
    The optional trace records each profile before the next normal update,
    so trace[k] measures the effect of k updates. It does not change them.
    The legacy 'converged' flag tests a 95 percent empirical error reduction.
    """
    scale, arrays = arclength_reference(pot, bounce_sol, rmax, n_x)
    r_eval, dx_cum, x_grid, phi_b_x, sp, dphi_b_eval = arrays
    L = dx_cum[-1]
    # Perturb interior smoothly (keep endpoints near phi_b(0), phi_f=0)
    perp_b = np.stack([-CubicSpline(dx_cum, dphi_b_eval / np.maximum(sp[:, None], 1e-12))(x_grid)[:, 1],
                        CubicSpline(dx_cum, dphi_b_eval / np.maximum(sp[:, None], 1e-12))(x_grid)[:, 0]], axis=1)
    phi_path = phi_b_x + pert_amp * np.sin(np.pi * x_grid / L)[:, None] * perp_b
    alpha_eq368 = float(f_step * scale["d_phi"] / scale["g_max"])
    run_info = {
        "n_r": n_r, "n_x": n_x, "f_step": float(f_step),
        "alpha_eq368": alpha_eq368, "alpha_x_est": scale["alpha_x_est"],
        "alpha_over_est": alpha_eq368 / scale["alpha_x_est"],
    }

    # FVM 1D radial grid for Step 1 solve
    r, h, w, L_sym = make_fvm_radial(n_r, rmax)
    sw = np.sqrt(w)
    x_r = CubicSpline(r_eval, dx_cum)(r)

    errs = []
    for it in range(n_iter):
        # Redistribute using cumulative chord length, then fit a natural spline
        seg = np.linalg.norm(np.diff(phi_path, axis=0), axis=1)
        s_arc = np.concatenate([[0.0], np.cumsum(seg)])
        L_cur = s_arc[-1]
        cs_phi = CubicSpline(s_arc, phi_path, bc_type="natural")
        x_grid = np.linspace(0.0, L_cur, n_x)
        phi_path = cs_phi(x_grid)
        cs_phi = CubicSpline(x_grid, phi_path, bc_type="natural")

        # Step 1: damped quasi-Newton solve on the spline with endpoint clipping
        x_r = np.clip(x_r, 0.0, L_cur)
        for inner in range(20):
            p_full = np.clip(x_r, 0.0, L_cur)
            p_v = cs_phi(p_full)
            et_v = cs_phi(p_full, 1)
            et_n = np.linalg.norm(et_v, axis=1)
            et_v = et_v / et_n[:, None]
            R_full = L_sym @ (p_v * sw[:, None]) + pot.grad(p_v) * sw[:, None]
            res1 = np.sum(et_v * R_full, axis=1)
            if np.linalg.norm(res1 / sw) < 1e-11:
                break
            # Frozen unit tangent approximation to the projected Jacobian.
            # Ignore d(et_v)/dx times the residual and approximate |dp/dx| by 1.
            H_full = np.kron(L_sym, np.eye(2))
            Hs = pot.hess(p_v)
            for j in range(n_r):
                H_full[2*j:2*j+2, 2*j:2*j+2] += Hs[j]
            Qt = np.zeros((2 * n_r, n_r))
            for j in range(n_r):
                Qt[2*j:2*j+2, j] = et_v[j]
            J1 = Qt.T @ H_full @ Qt
            step = solve(J1, -res1, assume_a="sym") / sw
            x_r = np.clip(x_r + 0.8 * step, 0.0, L_cur)

        # Compare the current profile to the reference BVP solution.
        p_now = cs_phi(x_r)
        p_true = bounce_sol.sol(r)[:2].T
        err = float(np.sqrt(np.sum(w * np.sum((p_now - p_true)**2, axis=1))))
        errs.append(err)
        if not np.isfinite(err) or err > 10.0:
            return {**run_info, "converged": False, "iters": it + 1, "errs": errs}

        # Step 2: compute normal force F_n = grad_perp V - x_dot^2 * phi_xx on x_grid (with x_dot(x) interpolated from x_r!)
        # Evaluate the speed on the radial grid before interpolation.
        dx_dr = np.gradient(x_r, r)
        # x_dot^2 as function of x:
        # Interpolate (x_r, dx_dr^2) -> clamp edges safely
        order_x = np.argsort(x_r)
        xdot2_x = np.interp(x_grid, x_r[order_x], dx_dr[order_x]**2)
        et_x = cs_phi(x_grid, 1)
        et_x = et_x / np.linalg.norm(et_x, axis=1, keepdims=True)
        en_x = np.stack([-et_x[:, 1], et_x[:, 0]], axis=1)
        phi_xx = cs_phi(x_grid, 2)
        g_x = pot.grad(phi_path)
        F_vec = g_x - xdot2_x[:, None] * phi_xx
        Fn = np.sum(en_x * F_vec, axis=1)
        if trace is not None:
            dx = float(L_cur / (n_x - 1))
            vmax = float(np.max(np.abs(dx_dr)))
            # Use the full radial speed maximum, conservative relative to
            # the speed interpolated at the knots. No division by v at rest.
            trace.append({
                "updates": it, "error": err, "dx": dx, "speed_max": vmax,
                "alpha_over_current_est": 6.0 * alpha_eq368 * (vmax / dx)**2,
                "max_phi_xx": float(np.max(np.linalg.norm(phi_xx, axis=1))),
                "all_at_end": bool(np.all(x_r == L_cur)),
                "inner_steps": inner + 1,
                "inner_tolerance_met": bool(np.linalg.norm(res1 / sw) < 1e-11),
            })
            if it == 0:
                trace[-1]["speed_sq_knots"] = xdot2_x.tolist()
        # Hold the finite-radius endpoint fixed. The escape point is free.
        Fn[-1] = 0.0
        phi_path = phi_path - alpha_eq368 * Fn[:, None] * en_x
        if err < 1e-4:
            break
    return {
        **run_info,
        "converged": errs[-1] < errs[0] * 0.05,
        "iters": len(errs), "err_init": errs[0], "err_final": errs[-1],
        "errs_sample": errs[:10] + errs[-5:],
    }


def run_all_part_a():
    models = get_primary_models()
    results = {}

    # Helper to solve bounce cleanly
    def init_g(r, amp, R0=2.0, w=0.9):
        return (0.5 * (1.0 - np.tanh((r - R0) / w)))[:, None] * np.asarray(amp)[None, :]

    # 1. M1_curved: spectral theorem verification + empirical rate vs predicted rho(T_1(alpha))!
    pot1 = models["M1_curved"]
    b1 = solve_bounce_bvp(pot1, lambda r: init_g(r, [1.7, 0.75]), rmax=22.0, tol=1e-11)
    r, h, w, L_sym = make_fvm_radial(120, 14.0)
    blk1 = build_hessian_and_blocks(pot1, b1["sol"], r, w, L_sym)
    spec1 = spectral_summary(blk1, L_sym, 2)
    alpha_crit = spec1["alpha_crit"]

    alpha_sweep = []
    for fac in [0.25, 0.5, 0.85, 0.98, 1.03, 1.10]:
        alpha = fac * alpha_crit
        evS = eigh(blk1["S_perp"], eigvals_only=True)
        rho_pred = float(np.max(np.abs(1.0 - alpha * evS)))
        run = run_nonlinear_path_deform(pot1, blk1, r, w, L_sym, alpha=alpha, m_inner=1, max_iter=400, eps_init=1e-4, tol=1e-12)
        alpha_sweep.append({
            "factor_of_alpha_crit": fac, "alpha": alpha,
            "rho_predicted": rho_pred, "rho_empirical": run["emp_rate"],
            "converged": run["converged"], "iters": run["iters"],
        })

    # Also test exact_inner (m -> inf) and m = 1, 3, 10 at alpha = 0.85 * alpha_crit
    m_sweep = []
    for m_in in [1, 3, 10]:
        A = np.eye(len(r)) - 0.85 * alpha_crit * blk1["Hnn"]
        Am = np.linalg.matrix_power(A, m_in)
        T_inf = np.eye(len(r)) - solve(blk1["Hnn"], blk1["S_perp"], assume_a="sym")
        Tm = Am + (np.eye(len(r)) - Am) @ T_inf
        rho_pred = float(np.max(np.abs(eigvals(Tm))))
        run = run_nonlinear_path_deform(pot1, blk1, r, w, L_sym, alpha=0.85 * alpha_crit, m_inner=m_in, max_iter=400, eps_init=1e-4, tol=1e-12)
        m_sweep.append({"m_inner": m_in, "rho_predicted": rho_pred, "rho_empirical": run["emp_rate"], "iters": run["iters"], "converged": run["converged"]})
    run_inf = run_nonlinear_path_deform(pot1, blk1, r, w, L_sym, alpha=0.0, mode="exact_inner", max_iter=40, eps_init=1e-4, tol=1e-12)
    m_sweep.append({"m_inner": "inf", "rho_predicted": spec1["rho_T_inf"], "rho_empirical": run_inf["emp_rate"], "iters": run_inf["iters"], "converged": run_inf["converged"]})

    # Original large-step spline tests. See spline_check.py for the controls.
    ct_tests = [
        run_arclength_cosmo_test(pot1, b1["sol"], rmax=14.0, n_r=120, n_x=70, f_step=f, n_iter=80)
        for f in [0.004, 0.008, 0.012, 0.02, 0.05]
    ]
    results["M1_curved"] = {"spectrum": spec1, "alpha_sweep": alpha_sweep, "m_sweep": m_sweep, "cosmo_eq368": ct_tests}

    # 2. Mesh-refinement CFL failure & Sobolev-preconditioned remedy on M3_stiff (m2=6.0)
    pot3 = models["M3_stiff"]
    b3 = solve_bounce_bvp(pot3, lambda r: init_g(r, [1.7, 0.2]), rmax=22.0, tol=1e-11)
    mesh_sweep = []
    for nr in [40, 80, 160, 240, 320]:
        rn, hn, wn, Ln = make_fvm_radial(nr, 14.0)
        blkn = build_hessian_and_blocks(pot3, b3["sol"], rn, wn, Ln)
        spn = spectral_summary(blkn, Ln, 2)
        # Sobolev preconditioner M = -Delta_r + W_{perp,f} (or mu^2 = 1.5^2 and mu^2 = m2^2)
        M_sob = Ln + (1.5**2) * np.eye(nr)
        M_wf = Ln + (6.0**2) * np.eye(nr)
        ev_sob = eigvals(solve(M_sob, blkn["S_perp"], assume_a="sym")).real
        ev_wf = eigvals(solve(M_wf, blkn["S_perp"], assume_a="sym")).real
        alpha_sob = 2.0 / (ev_sob.min() + ev_sob.max())
        alpha_wf = 2.0 / (ev_wf.min() + ev_wf.max())
        run_sob = run_nonlinear_path_deform(pot3, blkn, rn, wn, Ln, alpha=alpha_sob, prec_M=M_sob, max_iter=200, eps_init=1e-4, tol=1e-12)
        run_wf = run_nonlinear_path_deform(pot3, blkn, rn, wn, Ln, alpha=alpha_wf, prec_M=M_wf, max_iter=80, eps_init=1e-4, tol=1e-12)
        # Also test fixed explicit alpha = 0.005 (works at nr=40,80; blows up at nr>=160!)
        run_exp = run_nonlinear_path_deform(pot3, blkn, rn, wn, Ln, alpha=0.005, prec_M=None, max_iter=200, eps_init=1e-4, tol=1e-12)
        mesh_sweep.append({
            "nr": nr, "h": hn,
            "lam_max_S": spn["lam_max_S"],
            "alpha_crit": spn["alpha_crit"],
            "alpha_crit_over_h2": spn["alpha_crit"] / (hn**2),
            "rho_1_opt": spn["rho_1_opt"],
            "explicit_alpha005_conv": run_exp["converged"],
            "explicit_alpha005_iters": run_exp["iters"],
            "explicit_alpha005_final_norm": run_exp["errs"][-1],
            "cond_sob": float(ev_sob.max() / ev_sob.min()),
            "iters_sob": run_sob["iters"], "conv_sob": run_sob["converged"],
            "cond_wf": float(ev_wf.max() / ev_wf.min()),
            "iters_wf": run_wf["iters"], "conv_wf": run_wf["converged"],
        })
    results["M3_stiff_mesh_sweep"] = mesh_sweep

    # 3. Softening of the radial mode and a growing direction past the index change.
    # Discrete circular-arc two-field family (R=1.3, my2=6.0, V1=0.5s^2 - 0.8s^3 + 0.125s^4)
    r_c, h_c, w_c, L_c = make_fvm_radial(120, 14.0)
    sw_c = np.sqrt(w_c)
    s = 2.0 * 0.5 * (1.0 - np.tanh((r_c - 2.0) / 0.9))
    for _ in range(30):
        res_s = L_c @ (sw_c * s) + sw_c * (s - 2.4 * s**2 + 0.5 * s**3)
        if np.max(np.abs(res_s / sw_c)) < 1e-13:
            break
        s += solve(L_c + np.diag(1.0 - 4.8 * s + 1.5 * s**2), -res_s, assume_a="sym") / sw_c
    sp_s = np.gradient(s, r_c)
    V1p = s - 2.4 * s**2 + 0.5 * s**3
    V1pp = 1.0 - 4.8 * s + 1.5 * s**2
    spp = V1p - 2.0 * sp_s / r_c
    R_arc = 1.3
    theta = s / R_arc
    et_a = np.stack([np.cos(theta), np.sin(theta)], axis=1)
    en_a = np.stack([-np.sin(theta), np.cos(theta)], axis=1)
    Qt_a = np.zeros((240, 120))
    Qn_a = np.zeros((240, 120))
    for j in range(120):
        Qt_a[2*j:2*j+2, j] = et_a[j]
        Qn_a[2*j:2*j+2, j] = en_a[j]
    L_full = np.kron(L_c, np.eye(2))
    V_tt = V1pp - (sp_s / R_arc)**2
    V_tn = 2.0 * spp / R_arc + V1p / R_arc
    bif_sweep = []
    for mu in [0.0, 1.5, 2.3, 2.5, 2.6, 2.7, 3.0, 3.2]:
        V_nn = 6.0 - mu**2 * np.exp(-((s - 0.8) / 0.6)**2)
        H = L_full.copy()
        for j in range(120):
            H[2*j:2*j+2, 2*j:2*j+2] += (V_tt[j] * np.outer(et_a[j], et_a[j])
                                        + V_nn[j] * np.outer(en_a[j], en_a[j])
                                        + V_tn[j] * (np.outer(et_a[j], en_a[j]) + np.outer(en_a[j], et_a[j])))
        Htt = Qt_a.T @ H @ Qt_a
        Hnn = Qn_a.T @ H @ Qn_a
        Htn = Qt_a.T @ H @ Qn_a
        S = Hnn - Htn.T @ solve(Htt, Htn, assume_a="sym")
        evH = eigh(H, eigvals_only=True)
        evtt = eigh(Htt, eigvals_only=True)
        evnn = eigh(Hnn, eigvals_only=True)
        evS = eigh(S, eigvals_only=True)
        evT = eigvals(np.eye(120) - solve(Hnn, S, assume_a="sym")).real
        bif_sweep.append({
            "mu": mu, "n_neg_H": int(np.sum(evH < 0)),
            "n_neg_Htt": int(np.sum(evtt < 0)),
            "lam1_H": float(evH[0]), "lam2_H": float(evH[1]),
            "lam1_Htt": float(evtt[0]), "lam1_Hnn": float(evnn[0]),
            "lam1_S": float(evS[0]),
            "T_inf_min": float(evT.min()), "T_inf_max": float(evT.max()),
            "rho_T_inf": float(np.max(np.abs(evT))),
        })
    results["bifurcation_arc_sweep"] = bif_sweep

    # 4. Exact 2x2 algebraic block counterexample for Theorem 2:
    # H = [[-a, c], [c, b]] with a=1, b=1, c=1.5 => n_neg(H)=1, Htt=-1<0, Hnn=+1>0, S=3.25>0, yet T_inf = -2.25!
    a_t, b_t, c_t = 1.0, 1.0, 1.5
    H_toy = np.array([[-a_t, c_t], [c_t, b_t]])
    S_toy = b_t + c_t**2 / a_t
    T_inf_toy = 1.0 - S_toy / b_t
    results["theorem2_counterexample_2x2"] = {
        "a": a_t, "b": b_t, "c": c_t,
        "eigs_H": eigh(H_toy, eigvals_only=True).tolist(),
        "Htt": -a_t, "Hnn": b_t, "S_perp": S_toy,
        "T_inf": T_inf_toy, "two_Hnn_minus_S": 2.0 * b_t - S_toy,
        "T1_alpha_crit": 2.0 / S_toy,
    }

    # 5. Invariant planar subspace of the three-field Z2 test.
    pot_z2 = Z2ThreeFieldTrap(g_z=2.0)
    rz, hz, wz, Lz = make_fvm_radial(100, 14.0)
    swz = np.sqrt(wz)
    b_trap = solve_bounce_bvp(pot_z2, lambda r: np.stack([
        1.88 * 0.5 * (1.0 - np.tanh((r - 2.0) / 0.9)),
        0.56 * 0.5 * (1.0 - np.tanh((r - 2.0) / 0.9)),
        np.zeros_like(r)
    ], axis=1), rmax=20.0, tol=1e-11)
    # Seed the symmetry-breaking solution by damped FVM Newton with z_init=2.5.
    prof_z = 0.5 * (1.0 - np.tanh((rz - 2.0) / 0.9))
    u_z = (np.stack([1.7 * prof_z, 0.5 * prof_z, 2.5 * prof_z], axis=1) * swz[:, None]).ravel()
    Lf_z = np.kron(Lz, np.eye(3))
    for _ in range(30):
        pz = u_z.reshape(len(rz), 3) / swz[:, None]
        resz = (Lz @ (pz * swz[:, None]) + pot_z2.grad(pz) * swz[:, None]).ravel()
        if np.max(np.abs(resz / swz.repeat(3))) < 1e-11:
            break
        Hz = Lf_z.copy()
        Hsz = pot_z2.hess(pz)
        for j in range(len(rz)):
            Hz[3*j:3*j+3, 3*j:3*j+3] += Hsz[j]
        stepz = solve(Hz, -resz, assume_a="sym")
        r0z = np.dot(resz, resz)
        az = 1.0
        while az > 0.05:
            ut = u_z + az * stepz
            pt = ut.reshape(len(rz), 3) / swz[:, None]
            rr = (Lz @ (pt * swz[:, None]) + pot_z2.grad(pt) * swz[:, None]).ravel()
            if np.dot(rr, rr) < r0z:
                u_z = ut
                break
            az *= 0.5
        else:
            u_z += 0.05 * stepz
    pz_seed = u_z.reshape(len(rz), 3) / swz[:, None]
    cs_seed = CubicSpline(np.concatenate([[0.0], rz]), np.vstack([pz_seed[0], pz_seed]), bc_type="natural")
    def true_seed_fn(r_arr):
        out_s = np.zeros((len(r_arr), 3))
        m_in = r_arr <= rz[-1]
        out_s[m_in] = cs_seed(r_arr[m_in])
        return out_s
    b_true = solve_bounce_bvp(pot_z2, true_seed_fn, rmax=20.0, tol=1e-11)
    # Compare the two solutions. Parity preserves the plane under the update.
    blk_trap = build_hessian_and_blocks(pot_z2, b_trap["sol"], rz, wz, Lz)
    blk_true = build_hessian_and_blocks(pot_z2, b_true["sol"], rz, wz, Lz)
    sp_trap = spectral_summary(blk_trap, Lz, 3)
    sp_true = spectral_summary(blk_true, Lz, 3)
    # A random perturbation may decay at first. The seeded unstable mode
    # is tested separately in extra_checks.py.
    run_trap_z = run_nonlinear_path_deform(
        pot_z2, blk_trap, rz, wz, Lz, alpha=0.25 * sp_trap["alpha_crit"],
        m_inner=1, eps_init=1e-4, max_iter=150, tol=1e-12
    )
    results["Z2_three_field_trap"] = {
        "planar_S3": b_trap["S3"], "planar_phi0": b_trap["phi0"].tolist(),
        "planar_n_neg_H": sp_trap["n_neg_H"], "planar_lam1_S": sp_trap["lam1_S"],
        "planar_lam1_2_H": [sp_trap["lam1_H"], sp_trap["lam2_H"]],
        "planar_z_perturbed_conv": run_trap_z["converged"],
        "planar_z_perturbed_emp_rate": run_trap_z["emp_rate"],
        "planar_z_perturbed_pred_rate": float(1.0 - 0.25 * sp_trap["alpha_crit"] * sp_trap["lam1_S"]),
        "true_S3": b_true["S3"], "true_phi0": b_true["phi0"].tolist(),
        "true_n_neg_H": sp_true["n_neg_H"], "true_lam1_S": sp_true["lam1_S"],
        "true_lam1_2_H": [sp_true["lam1_H"], sp_true["lam2_H"]],
        "dS3": b_trap["S3"] - b_true["S3"],
    }

    # 6. Check M4_three_field torsion/binormal spectral properties
    pot4 = models["M4_three_field"]
    b4 = solve_bounce_bvp(pot4, lambda r: init_g(r, [1.7, 0.7, 0.3]), rmax=22.0, tol=1e-11)
    blk4 = build_hessian_and_blocks(pot4, b4["sol"], rz, wz, Lz)
    sp4 = spectral_summary(blk4, Lz, 3)
    results["M4_three_field_spec"] = sp4

    return results


if __name__ == "__main__":
    import json
    res = run_all_part_a()
    print(json.dumps(res, indent=2))
