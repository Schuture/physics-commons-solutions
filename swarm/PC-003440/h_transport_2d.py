"""
h_transport_2d.py
2D Finite-Volume Scharfetter-Gummel transient stress-driven hydrogen drift-diffusion
and Oriani trapping PDE solver around an evolving discrete dislocation pileup head.

Governing conservation law (in atomic fraction theta_L = c_L / N_L):
  d/dt [ theta_L + sum_a n_{T,a}(r, t) * K_a * theta_L / (1 + K_a * theta_L) ]
    = div [ D_L * (grad theta_L - theta_L * grad psi(r, t)) ]
where:
  psi(r, t) = sigma_h(r, t) * V_H / (R * T)
  n_{T,a} = N_{T,a} / N_L (trap site atomic fraction)
  K_a = exp(E_{b,a} / (R * T)).

Features:
  - Smoothly stretched 2D FVM mesh resolving the slip-band head (dx_min ~ 10 nm) while
    extending to far-field boundary R_dom (~ 4-8 um) where theta_L = theta_L0.
  - Scharfetter-Gummel Bernoulli flux discretization: strictly positive M-matrix for all
    Peclet numbers and preserves exact Boltzmann-Oriani equilibrium theta_L = theta_L0 * exp(psi)
    to machine precision (< 1e-12).
  - Exact mass-conserving implicit Backward-Euler + Newton-Raphson nonlinear trap update.
"""
import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.sparse.linalg import spsolve
from scipy.interpolate import RegularGridInterpolator


R_GAS = 8.314462618  # J/(mol K)


def bernoulli(z):
    """Numerically stable Bernoulli function B(z) = z / (exp(z) - 1)."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-4
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + (zs * zs) / 12.0 - (zs ** 4) / 720.0
    zl = z[~small]
    # Avoid overflow for large positive/negative z
    pos = zl > 50.0
    neg = zl < -50.0
    mid = ~(pos | neg)
    ol = np.empty_like(zl)
    ol[pos] = zl[pos] * np.exp(-zl[pos])
    ol[neg] = -zl[neg]
    ol[mid] = zl[mid] / np.expm1(zl[mid])
    out[~small] = ol
    return out


def make_stretched_grid_1d(N, R_dom, stretch=4.5):
    """
    Create symmetric sinh-stretched 1D cell centers x_c (len N) and faces x_f (len N+1)
    on [-R_dom, +R_dom], finely clustered around x = 0.
    """
    xi_f = np.linspace(-1.0, 1.0, N + 1)
    x_f = R_dom * np.sinh(stretch * xi_f) / np.sinh(stretch)
    x_c = 0.5 * (x_f[:-1] + x_f[1:])
    dx = np.diff(x_f)
    return x_c, x_f, dx


def build_sg_operator(x_c, y_c, dx, dy, D_L, psi, theta_L0):
    """
    Assemble the 2D finite-volume Scharfetter-Gummel discrete operator L (size N*N)
    and boundary source vector rhs_bc such that:
      (div J_h)_k = (L @ theta_L - rhs_bc)_k
    with outward flux convention: d(c_tot)/dt + L @ theta_L = rhs_bc,
    where Dirichlet BC theta_L = theta_L0 * exp(psi_bc) is enforced on the outer boundary
    (far-field psi_bc ~ 0 => theta_L = theta_L0).
    Note: L is an M-matrix (diagonal > 0, off-diagonal <= 0).
    """
    Nx = len(x_c)
    Ny = len(y_c)
    N = Nx * Ny

    # Cell center spacings
    hx = np.diff(x_c)  # len Nx - 1
    hy = np.diff(y_c)  # len Ny - 1

    # Index helper: flat index idx(i, j) = i * Ny + j (i in 0..Nx-1, j in 0..Ny-1)
    # Assemble using COO lists
    rows = []
    cols = []
    vals = []
    diag = np.zeros(N, dtype=float)
    rhs_bc = np.zeros(N, dtype=float)

    # 1. Internal x-faces between (i, j) and (i+1, j), i = 0..Nx-2
    dpsi_x = psi[1:, :] - psi[:-1, :]  # (Nx-1, Ny)
    Bx_p = bernoulli(dpsi_x)
    Bx_m = bernoulli(-dpsi_x)
    # Flux from i to i+1 per unit y: J_{i+1/2} = -(D_L/hx_i) * [Bx_p * c_{i+1} - Bx_m * c_i]
    # Contribution to d(c_i)/dt = -(1/dx_i) * J_{i+1/2} = +(D_L/(dx_i*hx_i))*(Bx_p*c_{i+1} - Bx_m*c_i)
    # So in L @ c (which is -div J):
    #   cell i: +coeff_L * (Bx_m * c_i - Bx_p * c_{i+1})
    #   cell i+1: +coeff_R * (Bx_p * c_{i+1} - Bx_m * c_i)
    ii, jj = np.meshgrid(np.arange(Nx - 1), np.arange(Ny), indexing="ij")
    idx_L = (ii * Ny + jj).ravel()
    idx_R = ((ii + 1) * Ny + jj).ravel()
    c_L = np.broadcast_to(D_L / (dx[:-1, None] * hx[:, None]), (Nx - 1, Ny)).ravel()
    c_R = np.broadcast_to(D_L / (dx[1:, None] * hx[:, None]), (Nx - 1, Ny)).ravel()
    bp = Bx_p.ravel()
    bm = Bx_m.ravel()

    np.add.at(diag, idx_L, c_L * bm)
    np.add.at(diag, idx_R, c_R * bp)
    rows.extend([idx_L, idx_R])
    cols.extend([idx_R, idx_L])
    vals.extend([-c_L * bp, -c_R * bm])

    # 2. Internal y-faces between (i, j) and (i, j+1), j = 0..Ny-2
    dpsi_y = psi[:, 1:] - psi[:, :-1]  # (Nx, Ny-1)
    By_p = bernoulli(dpsi_y)
    By_m = bernoulli(-dpsi_y)
    ii, jj = np.meshgrid(np.arange(Nx), np.arange(Ny - 1), indexing="ij")
    idx_B = (ii * Ny + jj).ravel()
    idx_T = (ii * Ny + (jj + 1)).ravel()
    c_B = np.broadcast_to(D_L / (dy[None, :-1] * hy[None, :]), (Nx, Ny - 1)).ravel()
    c_T = np.broadcast_to(D_L / (dy[None, 1:] * hy[None, :]), (Nx, Ny - 1)).ravel()
    bp = By_p.ravel()
    bm = By_m.ravel()

    np.add.at(diag, idx_B, c_B * bm)
    np.add.at(diag, idx_T, c_T * bp)
    rows.extend([idx_B, idx_T])
    cols.extend([idx_T, idx_B])
    vals.extend([-c_B * bp, -c_T * bm])

    # 3. Outer Dirichlet boundaries (equilibrated far-field reservoir theta_L = theta_L0 * exp(psi_bc))
    # Left boundary (i = 0, face distance = 0.5*dx[0])
    j_all = np.arange(Ny)
    idx_0 = j_all
    psi_bc_L = psi[0, :]  # zero normal stress gradient at outer far-field boundary
    coeff_bc_L = D_L / (dx[0] * (0.5 * dx[0]))
    diag[idx_0] += coeff_bc_L
    rhs_bc[idx_0] += coeff_bc_L * theta_L0 * np.exp(psi_bc_L)

    # Right boundary (i = Nx - 1)
    idx_1 = (Nx - 1) * Ny + j_all
    psi_bc_R = psi[-1, :]
    coeff_bc_R = D_L / (dx[-1] * (0.5 * dx[-1]))
    diag[idx_1] += coeff_bc_R
    rhs_bc[idx_1] += coeff_bc_R * theta_L0 * np.exp(psi_bc_R)

    # Bottom boundary (j = 0)
    i_all = np.arange(Nx)
    idx_b = i_all * Ny
    psi_bc_B = psi[:, 0]
    coeff_bc_B = D_L / (dy[0] * (0.5 * dy[0]))
    diag[idx_b] += coeff_bc_B
    rhs_bc[idx_b] += coeff_bc_B * theta_L0 * np.exp(psi_bc_B)

    # Top boundary (j = Ny - 1)
    idx_t = i_all * Ny + (Ny - 1)
    psi_bc_T = psi[:, -1]
    coeff_bc_T = D_L / (dy[-1] * (0.5 * dy[-1]))
    diag[idx_t] += coeff_bc_T
    rhs_bc[idx_t] += coeff_bc_T * theta_L0 * np.exp(psi_bc_T)

    # Assemble CSC matrix
    all_rows = np.concatenate(rows + [np.arange(N)])
    all_cols = np.concatenate(cols + [np.arange(N)])
    all_vals = np.concatenate(vals + [diag])
    L_mat = csc_matrix((all_vals, (all_rows, all_cols)), shape=(N, N))
    return L_mat, rhs_bc


def solve_transient_h_pileup(
    sigma_h_unit,
    x_c,
    y_c,
    dx,
    dy,
    D_L,
    theta_L0,
    t_total,
    N_steps,
    V_H=2.0e-6,
    T=300.0,
    ramp_mode="linear",
    trap_list=None,
    sigma_h_cap=8.0e9,
    newton_tol=1e-10,
):
    """
    Solve the coupled 2D transient stress-driven H drift-diffusion + Oriani trapping PDE
    as the pileup stress field ramps from 0 to sigma_h_unit over [0, t_total].

    Parameters:
      sigma_h_unit : 2D array (Nx, Ny), final hydrostatic stress field (Pa) of the pileup
                     (capped at +-sigma_h_cap to avoid unphysical core divergence).
      trap_list    : optional list of dicts {"n_T": 2D array or float, "K": float,
                     "dynamic": bool} where dynamic traps scale linearly with ramp f(t).
    Returns:
      dict with time history of peak lattice H, tip GB coverage, steady-state check, etc.
    """
    Nx, Ny = len(x_c), len(y_c)
    N = Nx * Ny
    sh_capped = np.clip(sigma_h_unit, -sigma_h_cap, sigma_h_cap)
    psi_full = sh_capped * V_H / (R_GAS * T)

    if trap_list is None:
        trap_list = []

    dt = t_total / N_steps
    theta = np.full(N, theta_L0, dtype=float)

    def eval_ctot_and_deriv(th, f_ramp):
        ct = th.copy()
        dct = np.ones_like(th)
        for tr in trap_list:
            nT = tr["n_T"] * (f_ramp if tr.get("dynamic", False) else 1.0)
            nT_flat = np.broadcast_to(nT, (Nx, Ny)).ravel()
            K = tr["K"]
            denom = 1.0 + K * th
            ct += nT_flat * (K * th / denom)
            dct += nT_flat * (K / (denom * denom))
        return ct, dct

    # Fixed physical probe point at (x_probe, y_probe) = (-60 nm, -60 nm) = (-h_SB, -h_SB)
    # strictly ahead of the obstacle in the tensile hydrostatic lobe so grid refinement
    # measures true PDE discretization convergence with zero cell-index jumping!
    probe_pt = np.array([[-60e-9, -60e-9]])
    interp_psi = RegularGridInterpolator((x_c, y_c), psi_full, bounds_error=False, fill_value=None)
    interp_sh = RegularGridInterpolator((x_c, y_c), sh_capped, bounds_error=False, fill_value=None)
    psi_probe_full = float(interp_psi(probe_pt)[0])
    sh_probe_GPa = float(interp_sh(probe_pt)[0] * 1e-9)

    # Also compute exact Boltzmann steady state at final stress for direct comparison
    L_ss, rhs_ss = build_sg_operator(x_c, y_c, dx, dy, D_L, psi_full, theta_L0)
    theta_ss_num = spsolve(L_ss, rhs_ss)
    theta_ss_exact = (theta_L0 * np.exp(psi_full)).ravel()
    ss_max_rel_err = float(np.max(np.abs(theta_ss_num - theta_ss_exact) / theta_ss_exact))

    times = np.zeros(N_steps + 1)
    th_tip_hist = np.zeros(N_steps + 1)
    th_eq_hist = np.zeros(N_steps + 1)
    th_tip_hist[0] = theta_L0
    th_eq_hist[0] = theta_L0

    # Previous total H (at t=0, f_ramp=0 or 1 for step)
    f0 = 1.0 if ramp_mode == "step" else 0.0
    c_tot_prev, _ = eval_ctot_and_deriv(theta, f0)

    for step in range(1, N_steps + 1):
        t = step * dt
        times[step] = t
        f_ramp = 1.0 if ramp_mode == "step" else (t / t_total)
        psi_now = f_ramp * psi_full
        L_mat, rhs_bc = build_sg_operator(x_c, y_c, dx, dy, D_L, psi_now, theta_L0)

        if len(trap_list) == 0:
            A = (1.0 / dt) * diags(np.ones(N), 0, format="csc") + L_mat
            b = (1.0 / dt) * c_tot_prev + rhs_bc
            theta = spsolve(A, b)
            c_tot_prev = theta.copy()
        else:
            for _ in range(12):
                ct, dct = eval_ctot_and_deriv(theta, f_ramp)
                F = (ct - c_tot_prev) / dt + L_mat @ theta - rhs_bc
                if np.max(np.abs(F)) / (theta_L0 / dt + 1e-30) < newton_tol:
                    break
                J = diags(dct / dt, 0, format="csc") + L_mat
                dth = spsolve(J, -F)
                alpha = 1.0
                while np.any(theta + alpha * dth <= 0.0) and alpha > 1e-4:
                    alpha *= 0.5
                theta = theta + alpha * dth
            c_tot_prev, _ = eval_ctot_and_deriv(theta, f_ramp)

        interp_th = RegularGridInterpolator((x_c, y_c), theta.reshape(Nx, Ny))
        th_tip_hist[step] = float(interp_th(probe_pt)[0])
        th_eq_hist[step] = theta_L0 * np.exp(f_ramp * psi_probe_full)

    th_final_tip = float(th_tip_hist[-1])
    th_eq_final = float(th_eq_hist[-1])
    exp_psi_probe = float(np.exp(psi_probe_full))
    f_eq_enrichment = (th_final_tip / theta_L0 - 1.0) / max(1e-12, exp_psi_probe - 1.0)

    return {
        "times": times,
        "theta_final": theta.reshape(Nx, Ny),
        "theta_tip_hist": th_tip_hist,
        "theta_eq_tip_hist": th_eq_hist,
        "equilibration_ratio_final": float(th_final_tip / th_eq_final),
        "f_eq_enrichment_final": float(f_eq_enrichment),
        "peak_coords_nm": (-60.0, -60.0),
        "peak_sigma_h_GPa": sh_probe_GPa,
        "dx_min_nm": float(np.min(dx) * 1e9),
        "ss_exact_max_rel_err": ss_max_rel_err,
    }


if __name__ == "__main__":
    from pileup_solver import solve_multiplane_pileup, evaluate_pileup_field

    mu = 78e9
    nu = 0.31
    tau_eff = 350e6
    B_tot = 0.50e-6
    h_SB = 60e-9
    M, Np = 5, 30
    b_eff = B_tot / (M * Np)
    A_s = mu * b_eff / (2.0 * np.pi * (1.0 - nu))
    rm = solve_multiplane_pileup(M, Np, tau_eff, A_s, h_SB)
    xd = rm["x"].ravel()
    yd = np.repeat(rm["y"], Np)

    # Alloy 725 diffusivity D_L = 5.8 um^2/h = 1.611e-15 m^2/s (PMC466962)
    D_725 = 5.8e-12 / 3600.0
    theta_L0 = 56.1e-6  # Low-H Alloy 725 lattice H
    t_load = 2000.0     # s (~8% strain at 4e-5 /s)

    print("=== 2D Scharfetter-Gummel Spatial & Temporal Convergence (Alloy 725 Low-H) ===")
    for Ng, R_dom, Nt in [
        (41, 4.0e-6, 50),
        (61, 4.0e-6, 50),
        (81, 4.0e-6, 50),
        (101, 4.0e-6, 50),
        (81, 6.0e-6, 50),
        (81, 4.0e-6, 100),
        (81, 4.0e-6, 200),
    ]:
        xc, _, dx = make_stretched_grid_1d(Ng, R_dom, stretch=4.0)
        yc, _, dy = make_stretched_grid_1d(Ng, R_dom, stretch=4.0)
        XX, YY = np.meshgrid(xc, yc, indexing="ij")
        _, _, _, sh = evaluate_pileup_field(xd, yd, XX, YY, A_s, nu, core_reg=1.0e-9)
        res = solve_transient_h_pileup(
            sh, xc, yc, dx, dy, D_725, theta_L0, t_load, Nt,
            V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=5.0e9
        )
        print(
            f"Ng={Ng:3d}, R={R_dom*1e6:.1f}um, Nt={Nt:3d}: "
            f"ss_err={res['ss_exact_max_rel_err']:.2e}, "
            f"sh_pk={res['peak_sigma_h_GPa']:.3f} GPa at ({res['peak_coords_nm'][0]:.1f},{res['peak_coords_nm'][1]:.1f})nm, "
            f"th_tip={res['theta_tip_hist'][-1]*1e6:.1f} appm, "
            f"th_tip/th_eq={res['equilibration_ratio_final']:.5f}"
        )

    print("\n=== Strain-Rate Kinetic Crossover (Pi_diff = D_L * t_load / h_SB^2) ===")
    xc, _, dx = make_stretched_grid_1d(81, 4.0e-6, stretch=4.0)
    yc, _, dy = make_stretched_grid_1d(81, 4.0e-6, stretch=4.0)
    XX, YY = np.meshgrid(xc, yc, indexing="ij")
    _, _, _, sh = evaluate_pileup_field(xd, yd, XX, YY, A_s, nu, core_reg=1.0e-9)
    for t_l in [2000.0, 200.0, 20.0, 2.0, 0.2]:
        res = solve_transient_h_pileup(
            sh, xc, yc, dx, dy, D_725, theta_L0, t_l, 80,
            V_H=2.0e-6, T=300.0, ramp_mode="linear", sigma_h_cap=5.0e9
        )
        pi_diff = D_725 * t_l / (h_SB * h_SB)
        print(
            f"t_load={t_l:7.1f}s (eps_dot~{0.08/t_l:.1e}/s), Pi_diff={pi_diff:8.2f}: "
            f"th_tip={res['theta_tip_hist'][-1]*1e6:6.1f} appm, th_tip/th_eq={res['equilibration_ratio_final']:.4f}"
        )
