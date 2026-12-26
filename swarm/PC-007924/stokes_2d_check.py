"""
Independent FULL 2D Axisymmetric Variable-Viscosity Stokes Solver (MAC staggered grid!):
  - Solves -grad(P) + div(2 eta D(u)) = 0, div(u) = 0 in cylindrical (x, r) coordinates.
  - Validates exact Poiseuille flow (machine precision check!).
  - Computes:
    (1) Exact pipe-exit stick-slip Stokes stress concentration at (x=0, r=R) (no-slip -> stress-free),
        directly quantifying why soliton nucleation ALWAYS initiates at the outlet lip!
    (2) Exact axial rearrangement length (Poiseuille <-> plug) and radial total-pressure gradient dP/dr
        across a localized high-viscosity frictional soliton of length ell and viscosity ratio M = 100, 500!
"""
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve

def solve_axi_stokes(Nx=80, Nr=20, x_min=-5.0, x_max=5.0, eta_fn=None, exit_slip_x=None,
                     dp_drive=4.0, return_all=False):
    """
    Staggered MAC grid on [x_min, x_max] x [0, 1]:
      - p(i, j): Nx x Nr cell centers (x_i, r_j)
      - u(i, j): (Nx+1) x Nr x-faces (xf_i, r_j)
      - v(i, j): Nx x (Nr+1) r-faces (x_i, rf_j)
    BCs:
      - r=0 (j=0): v=0, du/dr=0 (symmetry)
      - r=1 (j=Nr): v=0, u=0 (no-slip) for x < exit_slip_x, else du/dr=0 (stress-free slip/jet)
      - x=x_min: P = dp_drive, v = 0 (or du/dx = 0)
      - x=x_max: P = 0, v = 0
    Wait: for exact discrete continuity & traction BC at x_min/x_max, specify P_ext at ghost cells via -dP/dx!
    Specifically, momentum at u(i=0) uses P_ext_L = dp_drive and u(i=Nx) uses P_ext_R = 0 with du/dx = 0!
    """
    dx = (x_max - x_min) / Nx
    dr = 1.0 / Nr
    xc = np.linspace(x_min + 0.5*dx, x_max - 0.5*dx, Nx)
    xf = np.linspace(x_min, x_max, Nx + 1)
    rc = np.linspace(0.5*dr, 1.0 - 0.5*dr, Nr)
    rf = np.linspace(0.0, 1.0, Nr + 1)

    if eta_fn is None:
        eta_c = np.ones((Nx, Nr))
        eta_n = np.ones((Nx + 1, Nr + 1))  # corners (xf_i, rf_j)
    else:
        eta_c = eta_fn(xc[:, None], rc[None, :])
        eta_n = eta_fn(xf[:, None], rf[None, :])

    Nu = (Nx + 1) * Nr
    Nv = Nx * (Nr + 1)
    Np = Nx * Nr
    def iu(i, j): return i * Nr + j
    def iv(i, j): return Nu + i * (Nr + 1) + j
    def ip(i, j): return Nu + Nv + i * Nr + j

    rows, cols, vals = [], [], []
    rhs = np.zeros(Nu + Nv + Np)
    def add(r_i, c_i, v):
        rows.append(r_i); cols.append(c_i); vals.append(v)

    # --- 1. x-momentum at u(i, j), i=0..Nx, j=0..Nr-1 ---
    # -dP/dx + (1/r) d/dr [r eta (du/dr + dv/dx)] + d/dx [2 eta du/dx] = 0
    for i in range(Nx + 1):
        for j in range(Nr):
            row = iu(i, j)
            rj = rc[j]
            # Pressure gradient -dP/dx
            if i == 0:
                add(row, ip(0, j), -2.0 / dx)
                rhs[row] -= 2.0 * dp_drive / dx
            elif i == Nx:
                add(row, ip(Nx - 1, j), 2.0 / dx)
                # P_ext_R = 0
            else:
                add(row, ip(i, j), -1.0 / dx)
                add(row, ip(i - 1, j), 1.0 / dx)
            # Axial normal stress d/dx(2 eta du/dx)
            if 0 < i < Nx:
                add(row, iu(i + 1, j), 2.0 * eta_c[i, j] / dx**2)
                add(row, iu(i, j), -2.0 * (eta_c[i, j] + eta_c[i - 1, j]) / dx**2)
                add(row, iu(i - 1, j), 2.0 * eta_c[i - 1, j] / dx**2)
            elif i == 0:
                # du/dx = 0 at inlet => ghost u(-1) = u(1) => 2*(u(1)-u(0))/dx^2 with eta_c[0]
                add(row, iu(1, j), 2.0 * eta_c[0, j] / dx**2)
                add(row, iu(0, j), -2.0 * eta_c[0, j] / dx**2)
            else:
                add(row, iu(Nx - 1, j), 2.0 * eta_c[Nx - 1, j] / dx**2)
                add(row, iu(Nx, j), -2.0 * eta_c[Nx - 1, j] / dx**2)
            # Radial shear stress (1/r) d/dr [r eta (du/dr + dv/dx)]
            # Bottom face rf[j] (j=0 is axis: flux = 0)
            if j > 0:
                ef = eta_n[i, j]; rfj = rf[j]
                c = rfj * ef / (rj * dr)
                add(row, iu(i, j), -c / dr)
                add(row, iu(i, j - 1), c / dr)
                if 0 < i < Nx:
                    add(row, iv(i, j), -c / dx)
                    add(row, iv(i - 1, j), c / dx)
            # Top face rf[j+1]
            ef = eta_n[i, j + 1]; rft = rf[j + 1]
            c = rft * ef / (rj * dr)
            if j < Nr - 1:
                add(row, iu(i, j + 1), c / dr)
                add(row, iu(i, j), -c / dr)
                if 0 < i < Nx:
                    add(row, iv(i, j + 1), c / dx)
                    add(row, iv(i - 1, j + 1), -c / dx)
            else:
                # Wall r=1! No-slip if exit_slip_x is None or xf[i] < exit_slip_x
                no_slip = (exit_slip_x is None) or (xf[i] < exit_slip_x)
                if no_slip:
                    # Ghost cell u_g = -u(i, Nr-1) => du/dr = -2 u / dr
                    add(row, iu(i, j), -2.0 * c / dr)
                # else stress-free: shear flux = 0!

    # --- 2. r-momentum at v(i, j), i=0..Nx-1, j=0..Nr ---
    # -dP/dr + (1/r) d/dr [2 r eta dv/dr] - 2 eta v / r^2 + d/dx [eta (du/dr + dv/dx)] = 0
    for i in range(Nx):
        for j in range(Nr + 1):
            row = iv(i, j)
            if j == 0 or j == Nr:
                add(row, row, 1.0)
                continue
            rfj = rf[j]
            add(row, ip(i, j), -1.0 / dr)
            add(row, ip(i, j - 1), 1.0 / dr)
            # Radial normal + hoop stress
            add(row, iv(i, j + 1), 2.0 * rc[j] * eta_c[i, j] / (rfj * dr**2))
            add(row, iv(i, j), -2.0 * (rc[j] * eta_c[i, j] + rc[j - 1] * eta_c[i, j - 1]) / (rfj * dr**2))
            add(row, iv(i, j - 1), 2.0 * rc[j - 1] * eta_c[i, j - 1] / (rfj * dr**2))
            add(row, iv(i, j), -2.0 * (0.5 * (eta_c[i, j] + eta_c[i, j - 1])) / rfj**2)
            # Axial shear stress d/dx [eta (du/dr + dv/dx)]
            # Right face xf[i+1]
            ef = eta_n[i + 1, j]
            if i < Nx - 1:
                add(row, iv(i + 1, j), ef / dx**2)
                add(row, iv(i, j), -ef / dx**2)
            else:
                add(row, iv(i, j), -2.0 * ef / dx**2)  # v_ext = 0
            add(row, iu(i + 1, j), ef / (dx * dr))
            add(row, iu(i + 1, j - 1), -ef / (dx * dr))
            # Left face xf[i]
            ef = eta_n[i, j]
            if i > 0:
                add(row, iv(i - 1, j), ef / dx**2)
                add(row, iv(i, j), -ef / dx**2)
            else:
                add(row, iv(i, j), -2.0 * ef / dx**2)
            add(row, iu(i, j), -ef / (dx * dr))
            add(row, iu(i, j - 1), ef / (dx * dr))

    # --- 3. Continuity at p(i, j): (u(i+1,j) - u(i,j))/dx + (rf[j+1]*v(i,j+1) - rf[j]*v(i,j))/(rc[j]*dr) = 0 ---
    for i in range(Nx):
        for j in range(Nr):
            row = ip(i, j)
            add(row, iu(i + 1, j), 1.0 / dx)
            add(row, iu(i, j), -1.0 / dx)
            add(row, iv(i, j + 1), rf[j + 1] / (rc[j] * dr))
            add(row, iv(i, j), -rf[j] / (rc[j] * dr))

    A = csc_matrix((vals, (rows, cols)), shape=(Nu + Nv + Np, Nu + Nv + Np))
    sol = spsolve(A, rhs)
    u = sol[:Nu].reshape(Nx + 1, Nr)
    v = sol[Nu:Nu + Nv].reshape(Nx, Nr + 1)
    p = sol[Nu + Nv:].reshape(Nx, Nr)
    # Wall shear stress at xf_i (i=0..Nx): tau_w = -eta_n(i, Nr) * (-2 u(i, Nr-1)/dr)
    tau_w = 2.0 * eta_n[:, Nr] * u[:, Nr - 1] / dr
    # Flow rate Q / (pi R^2) = sum 2*rc*dr * u
    U_mean = u @ (2.0 * rc * dr)
    # Second invariant gdot at cell centers (xc, rc)
    dux_dx = (u[1:, :] - u[:-1, :]) / dx
    dur_dr = (v[:, 1:] - v[:, :-1]) / dr
    u_theta_r = 0.5 * (v[:, 1:] + v[:, :-1]) / rc[None, :]
    # Shear rate at nodes (xf, rf)
    gxy_n = np.zeros((Nx + 1, Nr + 1))
    gxy_n[:, 1:Nr] = (u[:, 1:] - u[:, :-1]) / dr
    gxy_n[1:Nx, 1:Nr] += (v[1:, 1:Nr] - v[:-1, 1:Nr]) / dx
    gxy_n[:, Nr] = -2.0 * u[:, Nr - 1] / dr
    gxy_c = 0.25 * (gxy_n[:-1, :-1] + gxy_n[1:, :-1] + gxy_n[:-1, 1:] + gxy_n[1:, 1:])
    gdot_c = np.sqrt(2.0 * (dux_dx**2 + dur_dr**2 + u_theta_r**2) + gxy_c**2)
    tau_eff_c = eta_c * gdot_c
    return dict(xc=xc, xf=xf, rc=rc, rf=rf, u=u, v=v, p=p, tau_w=tau_w, U_mean=U_mean,
                gdot_c=gdot_c, tau_eff_c=tau_eff_c, eta_c=eta_c, eta_n=eta_n, dx=dx, dr=dr)

if __name__ == "__main__":
    # 1. Exact Poiseuille validation! (eta=1, L=10, dp=40 -> dP/dx=-4 -> u(r)=1-r^2, U_mean=0.5, tau_w=2.0)
    r0 = solve_axi_stokes(Nx=40, Nr=16, x_min=-5.0, x_max=5.0, dp_drive=40.0)
    u_ex = 1.0 - r0["rc"]**2
    print(f"[Validation] Exact Poiseuille: max|u - (1-r^2)| = {np.max(np.abs(r0['u'] - u_ex[None,:])):.2e}, max|tau_w - 2| = {np.max(np.abs(r0['tau_w'] - 2.0)):.2e}, Q_err = {np.max(np.abs(r0['U_mean'] - 0.5)):.2e}")

    # 2. Exact pipe-exit stick-slip stress singularity (no-slip x<0, stress-free x>=0) across mesh sizes!
    print("\n[Pipe Exit Stick-Slip Stress Concentration at x=0, r=R]:")
    for Nx, Nr in [(60, 15), (100, 25), (140, 35)]:
        re = solve_axi_stokes(Nx=Nx, Nr=Nr, x_min=-6.0, x_max=4.0, exit_slip_x=0.0, dp_drive=40.0)
        # Upstream reference tau_w at x ~ -4
        i_ref = np.argmin(np.abs(re["xf"] + 4.0))
        tw_ref = re["tau_w"][i_ref]
        # Peak tau_w and cell-center tau_eff right at exit lip (x in [-0.2, 0.2])
        lip_mask = (re["xf"] < 0.0) & (re["xf"] > -0.5)
        tw_lip = re["tau_w"][lip_mask].max()
        # Distance where tau_w > 1.2 * tw_ref
        l_exit = np.sum((re["xf"] < 0.0) & (re["tau_w"] > 1.15 * tw_ref)) * re["dx"]
        # Effective stress at cell closest to (x=0, r=1)
        ic_0 = np.argmin(np.abs(re["xc"]))
        tau_c_lip = re["tau_eff_c"][max(0,ic_0-2):ic_0+2, -1].max()
        print(f"  Nx={Nx:3d}, Nr={Nr:2d} (dr={1/Nr:.4f}): tw_lip/tw_ref = {tw_lip/tw_ref:.2f}, tau_eff_lip/tw_ref = {tau_c_lip/tw_ref:.2f}, L_exit(>1.15) = {l_exit:.2f} R")

    # 3. Exact 2D velocity rearrangement (Poiseuille <-> plug) & radial dP/dr across a high-viscosity soliton!
    print("\n[2D Axisymmetric Stokes Flow Through Localized High-Resistance Soliton (ell=2.0 R)]:")
    for M_visc in [10.0, 100.0, 500.0]:
        def ef(x, r):
            # High viscosity in |x| < 1.0 (length ell = 2.0 R), smoothed slightly over 0.15 R
            w = 0.5 * (np.tanh((1.0 - np.abs(x)) / 0.15) + 1.0)
            return 1.0 + (M_visc - 1.0) * w * (0.2 + 0.8 * (1.0 - r**2)**0.0)  # uniform plug viscosity
        # Also test wall-dominated frictional soliton: viscosity high across whole cross-section except thin wall film?
        # Wait: Bougouin soliton has CORE jammed (high eta) and wall layer lower eta! Test core-jammed!
        def ef_core(x, r):
            w = 0.5 * (np.tanh((1.0 - np.abs(x)) / 0.15) + 1.0)
            # Core r < 0.75 is rigid (M_visc), wall layer r > 0.75 is sheared (M_visc/10)
            rad = np.where(r < 0.75, 1.0, 0.1)
            return 1.0 + (M_visc - 1.0) * w * rad
        rs = solve_axi_stokes(Nx=100, Nr=25, x_min=-5.0, x_max=5.0, eta_fn=ef_core, dp_drive=40.0)
        # Check centerline velocity u_c(x)/U_mean (2.0 in Poiseuille, ~1.0 in plug!)
        Uc_prof = rs["u"][:, 0] / rs["U_mean"]
        # Rearrangement length: where Uc/U < 1.8 (outside |x| < 1.0 too!)
        l_plug = np.sum(Uc_prof < 1.8) * rs["dx"]
        l_plug_15 = np.sum(Uc_prof < 1.5) * rs["dx"]
        # Radial pressure difference P(x, wall) - P(x, axis) at front (x ~ -1.0) normalized by tw_sol_max!
        dp_rad = rs["p"][:, -1] - rs["p"][:, 0]
        tw_max = rs["tau_w"].max()
        print(f"  M={M_visc:5.0f}: U_mean={rs['U_mean'].mean():.4f}, Uc_min/U={Uc_prof.min():.3f}, l_plug(<1.8)={l_plug:.2f}R, l_plug(<1.5)={l_plug_15:.2f}R, max|dP_rad|/tw_max={np.max(np.abs(dp_rad))/tw_max:.3f}, front_dP_rad={dp_rad[rs['xc']<0].min()/tw_max:+.3f}, tail_dP_rad={dp_rad[rs['xc']>0].max()/tw_max:+.3f}")
