"""Independent 2D centered FD solver for Eq. (8) of arXiv:1705.03390,
plus asymptotic analysis of j_l(L) and L_f(delta).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

a = 0.25
k = 2.0 * np.pi
delta = 0.05


def solve_fd_2d(L, N=64, Nz=None):
    """Solve (ikx + dz)(dxx - k^2)(ikx + dz) chi_bar = 0 on [-a,a] x [0,L]."""
    if Nz is None:
        Nz = max(16, int(round(N * L / 8)))
    # Let psi = (ikx + dz) chi_bar, dj = (dxx - k^2) psi
    # Actually discretize the 4th-order PDE directly on interior nodes (i=1..Nx-1, m=1..Nz-1)
    # Using exact 2nd-order matrix product D = D_par @ L_perp @ D_par, where
    #   L_perp = d_x^2 - k^2 (on interior x, Dirichlet at +-a)
    #   Wait: chi_bar is known on +-a and 0,L; psi = (ikx+dz)chi_bar is known on +-a, NOT on 0,L!
    # So introduce psi on ALL z levels m=0..Nz (interior x i=1..Nx-1), and chi_bar on interior (i=1..Nx-1, m=1..Nz-1)!
    # Equations:
    #   1) psi = D_z chi_bar + i*k*x*chi_bar   (at m=0..Nz? Wait: centered D_z needs ghost or staggered z!)
    # Better: staggered in z! chi_bar on integer nodes m=0..Nz (with chi_bar[:,0]=chi_bar[:,Nz]=0),
    #   psi on half-integer nodes m+1/2 (m=0..Nz-1):
    #     psi_{i,m+1/2} = (chi_{i,m+1} - chi_{i,m})/dz + i*k*x_i*(chi_{i,m+1} + chi_{i,m})/2
    #   Then dj_{i,m+1/2} = (L_perp psi)_{i,m+1/2}
    #   And outer operator (D_z + i*k*x) dj = 0 evaluated on integer interior nodes m=1..Nz-1!
    # Count unknowns: chi_bar interior has (Nx-1)*(Nz-1) unknowns! Equations: (Nx-1)*(Nz-1)! EXACTLY SQUARE!
    # Wait: that staggered discretization is 2nd-order, symmetric, and has zero checkerboard modes!
    Nx = N
    dx = 2.0 * a / Nx
    dz = L / Nz
    x = np.linspace(-a, a, Nx + 1)
    xi = x[1:-1]
    nx_i = Nx - 1
    nz_i = Nz - 1
    nz_h = Nz

    # Build L_perp (nx_i x nx_i) and boundary vector b_L at x=+-a
    e = np.ones(nx_i)
    L_perp = sp.diags([e / dx**2, -2.0 * e / dx**2 - k**2, e / dx**2], [-1, 0, 1], shape=(nx_i, nx_i), format="csc")

    # Build D_par: chi_int (nx_i, nz_i) -> psi_half (nx_i, nz_h)
    # psi_{i,m+1/2} = ((1/dz + ikx/2) chi_{i,m+1} + (-1/dz + ikx/2) chi_{i,m})
    # For fixed i, D_z1(x_i) is (nz_h x nz_i)
    rows, cols, vals = [], [], []
    # Also outer D_z2(x_i) is (nz_i x nz_h): maps dj_{m-1/2}, dj_{m+1/2} -> integer node m
    # Build global sparse matrix A = sum_i? Better Kronecker!
    # Order vector as (i, m) -> i*nz + m
    Dm = sp.diags([-np.ones(nz_h), np.ones(nz_h)], [-1, 0], shape=(nz_h, nz_i), format="csc") / dz
    Am = sp.diags([0.5 * np.ones(nz_h), 0.5 * np.ones(nz_h)], [-1, 0], shape=(nz_h, nz_i), format="csc")
    # Check m=0 (row 0): only col 0 (chi_1) -> +1/dz, +0.5. Correct since chi_0 = 0!
    # Check m=Nz-1 (row Nz-1): only col Nz-2 (chi_{Nz-1}) -> -1/dz, +0.5. Correct since chi_Nz = 0!
    # Wait: outer operator D2 maps half -> interior: (f_{m+1/2} - f_{m-1/2})/dz + ikx (f_{m+1/2}+f_{m-1/2})/2
    Dm2 = sp.diags([-np.ones(nz_i), np.ones(nz_i)], [0, 1], shape=(nz_i, nz_h), format="csc") / dz
    Am2 = sp.diags([0.5 * np.ones(nz_i), 0.5 * np.ones(nz_i)], [0, 1], shape=(nz_i, nz_h), format="csc")

    Ix = sp.eye(nx_i, format="csc")
    X = sp.diags(xi, 0, format="csc")
    P1 = sp.kron(Ix, Dm) + 1j * k * sp.kron(X, Am)
    P2 = sp.kron(Ix, Dm2) + 1j * k * sp.kron(X, Am2)
    LP = sp.kron(L_perp, sp.eye(nz_h, format="csc"))
    A = (P2 @ LP @ P1).tocsc()

    # RHS from chi_bar(+-a, z) = +- i (delta/k) sin(pi z / L)
    zh = (np.arange(nz_h) + 0.5) * dz
    om = np.pi / L
    # psi(+-a, zh) = (i*k*(+-a) + d_z) (+- i delta/k sin(om*zh))
    #              = -delta*a*sin(om*zh) +- i*(delta*om/k)*cos(om*zh)
    psi_m = -delta * a * np.sin(om * zh) - 1j * (delta * om / k) * np.cos(om * zh)
    psi_p = -delta * a * np.sin(om * zh) + 1j * (delta * om / k) * np.cos(om * zh)
    # Contribution to L_perp @ psi at i=0 is psi_m / dx^2, at i=nx_i-1 is psi_p / dx^2
    b_lp = np.zeros((nx_i, nz_h), dtype=complex)
    b_lp[0, :] = psi_m / dx**2
    b_lp[-1, :] = psi_p / dx**2
    rhs = -(P2 @ b_lp.ravel())

    chi = spla.spsolve(A, rhs).reshape(nx_i, nz_i)
    psi = (P1 @ chi.ravel()).reshape(nx_i, nz_h)
    dj = (LP @ psi.ravel() + b_lp.ravel()).reshape(nx_i, nz_h)

    # Note: dj_z = -Re(dj) at y=0 (matching linear_hkt.py sign convention!)
    ic = nx_i // 2  # x = 0 if Nx even
    mc = nz_h // 2  # z ~ L/2
    assert abs(xi[ic]) < 1e-14, f"xi[ic]={xi[ic]}"
    jz_axis = 1.0 - np.real(dj[ic, :])
    j_l = np.mean(jz_axis)
    j_l_std = np.std(jz_axis)
    j_l_max = 1.0 + np.max(np.abs(dj))
    # xi_x(x, 0, L/2) = -k * Im(chi_bar)
    chi_mid = 0.5 * (chi[:, mc - 1] + chi[:, mc]) if Nz % 2 == 0 else chi[:, mc]
    xi_x_mid = -k * np.imag(chi_mid)
    dxi_dx0_0 = (xi_x_mid[ic + 1] - xi_x_mid[ic - 1]) / (2.0 * dx)
    return j_l, j_l_std, j_l_max, dxi_dx0_0, Nz


if __name__ == "__main__":
    print("2D staggered FD check of Eq. (8):")
    for L in [6, 12, 18, 28, 32]:
        for N in [64, 128, 256]:
            if L >= 28 and N == 256:
                continue
            jl, jstd, jmax, dxi, Nz = solve_fd_2d(L, N=N)
            print(f"  L={L:2d} N={N:3d} Nz={Nz:4d}: j_l(0)={jl:.6f} +- {jstd:.2e}  j_max={jmax:.6f}  dxi_x/dx0(0)={dxi:.6f}")
