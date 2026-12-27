"""
stokes2d.py — 2D Incompressible Variable-Viscosity Stokes + Thermochemical Mantle Convection Solver.

Discretization:
- Staggered Marker-and-Cell (MAC) finite-volume discretization on a Cartesian grid (nx x nz):
    * Pressure p, temperature T, composition C, normal viscosity eta_n at cell centers.
    * Horizontal velocity u at vertical cell faces; vertical velocity w at horizontal cell faces.
    * Shear viscosity eta_s and shear stress tau_xz at cell vertices (corners).
- Direct sparse LU solve (SciPy SuperLU) for exact discrete incompressibility (div u ~ 1e-14).
  Supports cached LU factorization when viscosity is purely static (1D depth-dependent or fixed lateral).
- Temperature advection: conservative 2D finite-volume with Koren TVD flux limiter + RK2 (Heun),
  operator-split with implicit Crank-Nicolson thermal diffusion (cached LU).
- Composition advection: Numba-accelerated Marker-in-Cell (MIC) with RK4 velocity advection
  (zero numerical diffusion of sharp compositional interfaces) + fallback Eulerian Koren TVD.
- Supports:
    * Free-slip or prescribed-velocity top/bottom walls, free-slip or periodic side walls.
    * Depth-, temperature-, composition-, and strain-rate-dependent viscosity (harmonic vertex averaging).
    * Smooth hyperbolic-tangent 660-km endothermic phase transition Gamma_660(z, T).
    * Depth-dependent thermal expansivity alpha(z).
"""

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from numba import njit


# ---------------------------------------------------------------------------
# Fast vectorized Staggered-MAC Variable-Viscosity Stokes Matrix Assembly
# ---------------------------------------------------------------------------

def harmonic_vertex_viscosity(eta_c):
    """
    Compute shear viscosity at cell vertices (nx+1, nz+1) via harmonic mean of adjacent
    cell-center viscosities (nx, nz). Boundary vertices use available interior neighbors.
    """
    nx, nz = eta_c.shape
    inv_c = 1.0 / eta_c
    inv_s = np.zeros((nx + 1, nz + 1), dtype=np.float64)
    cnt = np.zeros((nx + 1, nz + 1), dtype=np.float64)
    inv_s[:-1, :-1] += inv_c; cnt[:-1, :-1] += 1.0
    inv_s[1:, :-1]  += inv_c; cnt[1:, :-1]  += 1.0
    inv_s[:-1, 1:]  += inv_c; cnt[:-1, 1:]  += 1.0
    inv_s[1:, 1:]   += inv_c; cnt[1:, 1:]   += 1.0
    return cnt / inv_s


def harmonic_vertex_viscosity_periodic_x(eta_c):
    """Harmonic vertex viscosity with periodic x boundaries."""
    nx, nz = eta_c.shape
    inv_c = 1.0 / eta_c
    # Extend periodically in x by 1 cell on left
    inv_ext = np.empty((nx + 1, nz), dtype=np.float64)
    inv_ext[0, :] = inv_c[-1, :]
    inv_ext[1:, :] = inv_c
    inv_s = np.zeros((nx, nz + 1), dtype=np.float64)
    cnt = np.zeros((nx, nz + 1), dtype=np.float64)
    # Vertex (i, j) touches cells (i-1 mod nx, j-1), (i, j-1), (i-1 mod nx, j), (i, j)
    c_left = inv_ext[:-1, :]
    c_right = inv_ext[1:, :]
    inv_s[:, :-1] += c_left + c_right; cnt[:, :-1] += 2.0
    inv_s[:, 1:]  += c_left + c_right; cnt[:, 1:]  += 2.0
    return cnt / inv_s


def assemble_stokes_matrix(nx, nz, dx, dz, eta_n, eta_s,
                           bc_top='free_slip', bc_bot='free_slip',
                           u_top=0.0, u_bot=0.0,
                           bc_sides='free_slip',
                           eta_scale=None):
    """
    Assemble the symmetric saddle-point Stokes matrix:
        [ K   G ] [ v ] = [ f ]
        [ G^T 0 ] [ p ]   [ 0 ]
    where:
        K v + G p = f  corresponds to  -div(tau) + grad(p) = f_body
        G^T v = 0      corresponds to  -div(v) = 0
    Coordinates: x in [0, Lx] right, z in [0, D] downward.
    f_body_z = +Delta_rho * g (downward positive for dense cold slab; upward negative for hot plume).

    If bc_sides == 'free_slip':
        Unknown u: interior vertical faces i=1..nx-1, j=0..nz-1  -> nu = (nx-1)*nz
        Unknown w: interior horizontal faces i=0..nx-1, j=1..nz-1 -> nw = nx*(nz-1)
        Unknown p: cell centers i=0..nx-1, j=0..nz-1             -> np = nx*nz (pin p[0,0]=0)
    If bc_sides == 'periodic':
        Unknown u: vertical faces i=0..nx-1, j=0..nz-1 (u[nx]=u[0]) -> nu = nx*nz
        Unknown w: interior horizontal faces i=0..nx-1, j=1..nz-1   -> nw = nx*(nz-1)
        Unknown p: cell centers i=0..nx-1, j=0..nz-1                -> np = nx*nz (pin p[0,0]=0)

    Returns:
        A (csc_matrix), rhs_bc (ndarray, nonzero only for inhomogeneous Dirichlet u_top/u_bot),
        meta (dict with indexing sizes and scaling).
    """
    if eta_scale is None:
        eta_scale = float(np.exp(np.mean(np.log(eta_n))))
    # Pressure scaling so G has same magnitude as K: p_tilde = p / p_scale, where p_scale = eta_scale / min(dx, dz)
    h_ref = min(dx, dz)
    p_scale = eta_scale / h_ref

    periodic_x = (bc_sides == 'periodic')
    nu_x = nx if periodic_x else (nx - 1)
    nu = nu_x * nz
    nw = nx * (nz - 1)
    np_ = nx * nz
    N = nu + nw + np_

    rows = []
    cols = []
    vals = []
    rhs_bc = np.zeros(N, dtype=np.float64)

    def add(r, c, v):
        ra = np.asarray(r, dtype=np.int64).ravel()
        ca = np.asarray(c, dtype=np.int64).ravel()
        va = np.asarray(v, dtype=np.float64)
        if va.ndim == 0:
            va = np.full(ra.shape, float(va), dtype=np.float64)
        else:
            va = va.ravel()
        rows.append(ra)
        cols.append(ca)
        vals.append(va)

    # Indexing helpers
    # u(iu, j): for free_slip, iu = i-1 in [0..nx-2] corresponds to physical face i in [1..nx-1]
    #           for periodic,  iu = i   in [0..nx-1] corresponds to physical face i in [0..nx-1]
    def u_idx(iu, j):
        return (iu % nu_x) * nz + j

    # w(i, jw): jw = j-1 in [0..nz-2] corresponds to physical horizontal face j in [1..nz-1]
    def w_idx(i, jw):
        return nu + (i % nx) * (nz - 1) + jw

    def p_idx(i, j):
        return nu + nw + (i % nx) * nz + j

    inv_dx = 1.0 / dx
    inv_dz = 1.0 / dz
    inv_dx2 = inv_dx * inv_dx
    inv_dz2 = inv_dz * inv_dz
    inv_dxdz = inv_dx * inv_dz

    # ------------------------------------------------------------------
    # 1. X-MOMENTUM: -(tau_xx(i,j) - tau_xx(i-1,j))/dx - (tau_xz(i,j+1) - tau_xz(i,j))/dz + (p(i,j) - p(i-1,j))/dx = 0
    # ------------------------------------------------------------------
    iu_grid, j_grid = np.meshgrid(np.arange(nu_x), np.arange(nz), indexing='ij')
    i_phys = iu_grid if periodic_x else (iu_grid + 1)  # physical face index
    u_self = u_idx(iu_grid, j_grid).ravel()

    # Cell to right is (i_phys % nx, j), cell to left is ((i_phys - 1) % nx, j)
    i_right = (i_phys % nx)
    i_left = ((i_phys - 1) % nx)
    eta_r = eta_n[i_right, j_grid].ravel()
    eta_l = eta_n[i_left, j_grid].ravel()

    # -tau_xx(right)/dx = -2*eta_r/dx^2 * (u(i+1,j) - u(i,j))
    # +tau_xx(left)/dx  = +2*eta_l/dx^2 * (u(i,j) - u(i-1,j))
    diag_u = 2.0 * (eta_r + eta_l) * inv_dx2

    # Neighbor u(i+1, j)
    if periodic_x:
        add(u_self, u_idx(iu_grid + 1, j_grid).ravel(), -2.0 * eta_r * inv_dx2)
        add(u_self, u_idx(iu_grid - 1, j_grid).ravel(), -2.0 * eta_l * inv_dx2)
    else:
        mask_r = (iu_grid < nu_x - 1).ravel()
        add(u_self[mask_r], u_idx(iu_grid + 1, j_grid).ravel()[mask_r], -2.0 * eta_r[mask_r] * inv_dx2)
        mask_l = (iu_grid > 0).ravel()
        add(u_self[mask_l], u_idx(iu_grid - 1, j_grid).ravel()[mask_l], -2.0 * eta_l[mask_l] * inv_dx2)

    # Shear stress top of u-face: +tau_xz(i, j) / dz  (at vertex (i_phys, j))
    # Shear stress bottom of u-face: -tau_xz(i, j+1) / dz (at vertex (i_phys, j+1))
    # Vertex array eta_s has shape (nx, nz+1) if periodic_x else (nx+1, nz+1)
    eta_st = eta_s[i_phys, j_grid].ravel()       # vertex (i_phys, j)   [top of u-face]
    eta_sb = eta_s[i_phys, j_grid + 1].ravel()   # vertex (i_phys, j+1) [bottom of u-face]

    # Interior top vertex (j > 0):
    # +tau_xz(i, j)/dz = +eta_st/dz * ((u(i,j) - u(i,j-1))/dz + (w(i,j) - w(i-1,j))/dx)
    m_top = (j_grid > 0).ravel()
    diag_u[m_top] += eta_st[m_top] * inv_dz2
    add(u_self[m_top], u_idx(iu_grid, j_grid - 1).ravel()[m_top], -eta_st[m_top] * inv_dz2)
    add(u_self[m_top], w_idx(i_right, j_grid - 1).ravel()[m_top],  eta_st[m_top] * inv_dxdz)
    add(u_self[m_top], w_idx(i_left,  j_grid - 1).ravel()[m_top], -eta_st[m_top] * inv_dxdz)

    # Top boundary vertex (j == 0):
    if bc_top == 'no_slip' or bc_top == 'velocity':
        m_j0 = (j_grid == 0).ravel()
        # tau_xz(i, 0) = eta_st * 2*(u(i,0) - u_top)/dz  -> +tau_xz(i,0)/dz adds +2*eta_st/dz^2 * u - 2*eta_st/dz^2 * u_top
        diag_u[m_j0] += 2.0 * eta_st[m_j0] * inv_dz2
        if np.ndim(u_top) == 0:
            rhs_bc[u_self[m_j0]] += 2.0 * eta_st[m_j0] * inv_dz2 * float(u_top)
        else:
            rhs_bc[u_self[m_j0]] += 2.0 * eta_st[m_j0] * inv_dz2 * np.asarray(u_top)[i_phys.ravel()[m_j0]]

    # Interior bottom vertex (j < nz - 1):
    # -tau_xz(i, j+1)/dz = -eta_sb/dz * ((u(i,j+1) - u(i,j))/dz + (w(i,j+1) - w(i-1,j+1))/dx)
    m_bot = (j_grid < nz - 1).ravel()
    diag_u[m_bot] += eta_sb[m_bot] * inv_dz2
    add(u_self[m_bot], u_idx(iu_grid, j_grid + 1).ravel()[m_bot], -eta_sb[m_bot] * inv_dz2)
    add(u_self[m_bot], w_idx(i_right, j_grid).ravel()[m_bot],     -eta_sb[m_bot] * inv_dxdz)
    add(u_self[m_bot], w_idx(i_left,  j_grid).ravel()[m_bot],      eta_sb[m_bot] * inv_dxdz)

    # Bottom boundary vertex (j == nz - 1):
    if bc_bot == 'no_slip' or bc_bot == 'velocity':
        m_jn = (j_grid == nz - 1).ravel()
        # tau_xz(i, nz) = eta_sb * 2*(u_bot - u(i,nz-1))/dz -> -tau_xz(i,nz)/dz adds +2*eta_sb/dz^2 * u - 2*eta_sb/dz^2 * u_bot
        diag_u[m_jn] += 2.0 * eta_sb[m_jn] * inv_dz2
        if np.ndim(u_bot) == 0:
            rhs_bc[u_self[m_jn]] += 2.0 * eta_sb[m_jn] * inv_dz2 * float(u_bot)
        else:
            rhs_bc[u_self[m_jn]] += 2.0 * eta_sb[m_jn] * inv_dz2 * np.asarray(u_bot)[i_phys.ravel()[m_jn]]

    add(u_self, u_self, diag_u)

    # Pressure gradient in x-momentum: +(p(i_right, j) - p(i_left, j)) / dx * p_scale
    add(u_self, p_idx(i_right, j_grid).ravel(),  p_scale * inv_dx)
    add(u_self, p_idx(i_left,  j_grid).ravel(), -p_scale * inv_dx)

    # ------------------------------------------------------------------
    # 2. Z-MOMENTUM: -(tau_zz(i,j) - tau_zz(i,j-1))/dz - (tau_xz(i+1,j) - tau_xz(i,j))/dx + (p(i,j) - p(i,j-1))/dz = f_z
    # ------------------------------------------------------------------
    i_grid, jw_grid = np.meshgrid(np.arange(nx), np.arange(nz - 1), indexing='ij')
    j_phys = jw_grid + 1  # physical horizontal face index 1..nz-1
    w_self = w_idx(i_grid, jw_grid).ravel()

    eta_b = eta_n[i_grid, j_phys].ravel()      # cell below face (i, j_phys)
    eta_t = eta_n[i_grid, j_phys - 1].ravel()  # cell above face (i, j_phys-1)

    diag_w = 2.0 * (eta_b + eta_t) * inv_dz2
    m_wb = (jw_grid < nz - 2).ravel()
    add(w_self[m_wb], w_idx(i_grid, jw_grid + 1).ravel()[m_wb], -2.0 * eta_b[m_wb] * inv_dz2)
    m_wt = (jw_grid > 0).ravel()
    add(w_self[m_wt], w_idx(i_grid, jw_grid - 1).ravel()[m_wt], -2.0 * eta_t[m_wt] * inv_dz2)

    # Shear stress left vertex (i, j_phys) and right vertex (i+1, j_phys)
    eta_sl = eta_s[i_grid, j_phys].ravel()
    i_vr = ((i_grid + 1) % nx) if periodic_x else (i_grid + 1)
    eta_sr = eta_s[i_vr, j_phys].ravel()

    # Left vertex (i, j_phys): +tau_xz(i, j_phys)/dx (nonzero if periodic_x or i > 0)
    m_wl = np.ones_like(i_grid, dtype=bool).ravel() if periodic_x else (i_grid > 0).ravel()
    diag_w[m_wl] += eta_sl[m_wl] * inv_dx2
    add(w_self[m_wl], w_idx(i_grid - 1, jw_grid).ravel()[m_wl], -eta_sl[m_wl] * inv_dx2)
    iu_left = i_grid if periodic_x else (i_grid - 1)
    add(w_self[m_wl], u_idx(iu_left, j_phys).ravel()[m_wl],      eta_sl[m_wl] * inv_dxdz)
    add(w_self[m_wl], u_idx(iu_left, j_phys - 1).ravel()[m_wl], -eta_sl[m_wl] * inv_dxdz)

    # Right vertex (i+1, j_phys): -tau_xz(i+1, j_phys)/dx (nonzero if periodic_x or i < nx-1)
    m_wr = np.ones_like(i_grid, dtype=bool).ravel() if periodic_x else (i_grid < nx - 1).ravel()
    diag_w[m_wr] += eta_sr[m_wr] * inv_dx2
    add(w_self[m_wr], w_idx(i_grid + 1, jw_grid).ravel()[m_wr], -eta_sr[m_wr] * inv_dx2)
    iu_right = (i_grid + 1) if periodic_x else i_grid
    add(w_self[m_wr], u_idx(iu_right, j_phys).ravel()[m_wr],     -eta_sr[m_wr] * inv_dxdz)
    add(w_self[m_wr], u_idx(iu_right, j_phys - 1).ravel()[m_wr],  eta_sr[m_wr] * inv_dxdz)

    add(w_self, w_self, diag_w)

    # Pressure gradient in z-momentum: +(p(i, j_phys) - p(i, j_phys-1)) / dz * p_scale
    add(w_self, p_idx(i_grid, j_phys).ravel(),      p_scale * inv_dz)
    add(w_self, p_idx(i_grid, j_phys - 1).ravel(), -p_scale * inv_dz)

    # ------------------------------------------------------------------
    # 3. CONTINUITY: -p_scale * ((u(i+1,j) - u(i,j))/dx + (w(i,j+1) - w(i,j))/dz) = 0
    #    (Exact transpose G^T of pressure gradient!)
    # ------------------------------------------------------------------
    ip, jp = np.meshgrid(np.arange(nx), np.arange(nz), indexing='ij')
    p_self = p_idx(ip, jp).ravel()

    # u(i+1, j) term (-p_scale/dx) and u(i, j) term (+p_scale/dx)
    if periodic_x:
        add(p_self, u_idx(ip + 1, jp).ravel(), -p_scale * inv_dx)
        add(p_self, u_idx(ip,     jp).ravel(),  p_scale * inv_dx)
    else:
        m_ur = (ip < nx - 1).ravel()
        add(p_self[m_ur], u_idx(ip,     jp).ravel()[m_ur], -p_scale * inv_dx)
        m_ul = (ip > 0).ravel()
        add(p_self[m_ul], u_idx(ip - 1, jp).ravel()[m_ul],  p_scale * inv_dx)

    # w(i, j+1) term (-p_scale/dz) and w(i, j) term (+p_scale/dz)
    m_wb2 = (jp < nz - 1).ravel()
    add(p_self[m_wb2], w_idx(ip, jp).ravel()[m_wb2],     -p_scale * inv_dz)
    m_wt2 = (jp > 0).ravel()
    add(p_self[m_wt2], w_idx(ip, jp - 1).ravel()[m_wt2],  p_scale * inv_dz)

    # Assemble sparse matrix and pin pressure p[0, 0] = 0 cleanly
    A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr()
    pin_id = nu + nw  # p[0, 0]
    # Zero row and col of pin_id, set diag = p_scale/h_ref (keeps symmetry!)
    A = A.tolil()
    A[pin_id, :] = 0.0
    A[:, pin_id] = 0.0
    A[pin_id, pin_id] = eta_scale / (h_ref * h_ref)
    A = A.tocsc()

    meta = {
        'nx': nx, 'nz': nz, 'dx': dx, 'dz': dz,
        'nu': nu, 'nw': nw, 'np': np_, 'nu_x': nu_x,
        'p_scale': p_scale, 'periodic_x': periodic_x, 'pin_id': pin_id
    }
    return A, rhs_bc, meta


def solve_stokes(A_or_lu, rhs_bc, meta, fz_faces, fx_faces=None):
    """
    Solve the Stokes system given either sparse matrix A or pre-factorized SuperLU object.
    fz_faces: shape (nx, nz-1), body force on interior horizontal faces (+Delta_rho * g).
    fx_faces: optional shape (nu_x, nz), horizontal body force.
    Returns full staggered arrays:
        u: shape (nx+1, nz)
        w: shape (nx, nz+1)
        p: shape (nx, nz) with zero mean.
    """
    nx, nz = meta['nx'], meta['nz']
    nu, nw, nu_x = meta['nu'], meta['nw'], meta['nu_x']
    N = nu + nw + meta['np']

    rhs = rhs_bc.copy()
    if fx_faces is not None:
        rhs[:nu] += fx_faces.ravel()
    rhs[nu:nu + nw] += fz_faces.ravel()
    rhs[meta['pin_id']] = 0.0

    if isinstance(A_or_lu, spla.SuperLU):
        sol = A_or_lu.solve(rhs)
    else:
        sol = spla.spsolve(A_or_lu, rhs)

    u_int = sol[:nu].reshape((nu_x, nz))
    w_int = sol[nu:nu + nw].reshape((nx, nz - 1))
    p = sol[nu + nw:].reshape((nx, nz)) * meta['p_scale']
    p -= np.mean(p)

    u = np.zeros((nx + 1, nz), dtype=np.float64)
    if meta['periodic_x']:
        u[:nx, :] = u_int
        u[nx, :] = u_int[0, :]
    else:
        u[1:nx, :] = u_int

    w = np.zeros((nx, nz + 1), dtype=np.float64)
    w[:, 1:nz] = w_int
    return u, w, p


def compute_strain_rate_invariant(u, w, dx, dz, bc_top='free_slip', bc_bot='free_slip',
                                  u_top=0.0, u_bot=0.0, periodic_x=False):
    """
    Compute second invariant of strain-rate tensor at cell centers (nx, nz):
        eps_II = sqrt(0.5*(eps_xx^2 + eps_zz^2) + eps_xz^2)
    """
    nx, nz = u.shape[0] - 1, u.shape[1]
    exx = (u[1:, :] - u[:-1, :]) / dx
    ezz = (w[:, 1:] - w[:, :-1]) / dz

    # Shear strain rate at vertices (nx+1, nz+1)
    exz_v = np.zeros((nx + 1, nz + 1), dtype=np.float64)
    # Interior vertices i=1..nx-1, j=1..nz-1
    exz_v[1:nx, 1:nz] = 0.5 * (
        (u[1:nx, 1:nz] - u[1:nx, :-1]) / dz +
        (w[1:nx, 1:nz] - w[:-1, 1:nz]) / dx
    )
    if periodic_x:
        dudz = (u[0, 1:nz] - u[0, :-1]) / dz
        dwdx = (w[0, 1:nz] - w[-1, 1:nz]) / dx
        exz_v[0, 1:nz] = 0.5 * (dudz + dwdx)
        exz_v[nx, 1:nz] = exz_v[0, 1:nz]
    if bc_top in ('no_slip', 'velocity'):
        exz_v[:, 0] = (u[:, 0] - u_top) / dz
    if bc_bot in ('no_slip', 'velocity'):
        exz_v[:, nz] = (u_bot - u[:, nz - 1]) / dz

    # Average 4 vertices to cell center
    exz_c = 0.25 * (exz_v[:-1, :-1] + exz_v[1:, :-1] + exz_v[:-1, 1:] + exz_v[1:, 1:])
    return np.sqrt(0.5 * (exx * exx + ezz * ezz) + exz_c * exz_c + 1e-40)


# ---------------------------------------------------------------------------
# Numba-Accelerated Koren TVD Finite-Volume Advection (2nd/3rd order, monotone)
# ---------------------------------------------------------------------------

@njit(cache=True)
def _koren(r):
    # Koren limiter: max(0, min(2r, (1+2r)/3, 2))
    if r <= 0.0:
        return 0.0
    a = 2.0 * r
    b = (1.0 + 2.0 * r) / 3.0
    m = a if a < b else b
    return m if m < 2.0 else 2.0


@njit(cache=True)
def advect_rhs_koren(phi, u, w, dx, dz, periodic_x,
                     top_bc_type, top_val, bot_bc_type, bot_val):
    """
    Compute -div(u * phi) using conservative Koren TVD fluxes on cell centers (nx, nz).
    top_bc_type / bot_bc_type: 0 = Neumann (zero-gradient), 1 = Dirichlet (fixed value).
    """
    nx, nz = phi.shape
    rhs = np.zeros((nx, nz), dtype=np.float64)
    inv_dx = 1.0 / dx
    inv_dz = 1.0 / dz

    # X-fluxes across faces i = 0..nx
    for j in range(nz):
        for i in range(nx + 1):
            vel = u[i, j]
            if vel == 0.0:
                continue
            if not periodic_x and (i == 0 or i == nx):
                continue
            # Periodic or interior face between cell i-1 and cell i
            if periodic_x:
                im2 = (i - 2) % nx
                im1 = (i - 1) % nx
                i0  = i % nx
                ip1 = (i + 1) % nx
                p_im2, p_im1, p_i0, p_ip1 = phi[im2, j], phi[im1, j], phi[i0, j], phi[ip1, j]
            else:
                im1 = i - 1
                i0 = i
                p_im1 = phi[im1, j]
                p_i0  = phi[i0, j]
                p_im2 = phi[im1 - 1, j] if im1 > 0 else p_im1
                p_ip1 = phi[i0 + 1, j] if i0 < nx - 1 else p_i0

            if vel > 0.0:
                denom = p_i0 - p_im1
                if abs(denom) < 1e-30:
                    fval = p_im1
                else:
                    r = (p_im1 - p_im2) / denom
                    fval = p_im1 + 0.5 * _koren(r) * denom
            else:
                denom = p_im1 - p_i0
                if abs(denom) < 1e-30:
                    fval = p_i0
                else:
                    r = (p_i0 - p_ip1) / denom
                    fval = p_i0 + 0.5 * _koren(r) * denom

            flux = vel * fval * inv_dx
            if i < nx:
                rhs[i, j] += flux
            if i > 0:
                rhs[i - 1, j] -= flux
            if periodic_x and i == 0:
                # Note: face 0 is same as face nx; handle only i=0..nx-1 for periodic!
                pass

    # Fix double-counting on periodic_x? Better: loop i in range(nx) if periodic, else 1..nx-1!
    if periodic_x:
        rhs[:, :] = 0.0
        for j in range(nz):
            for i in range(nx):
                vel = u[i, j]
                if vel == 0.0:
                    continue
                im2 = (i - 2) % nx
                im1 = (i - 1) % nx
                i0  = i
                ip1 = (i + 1) % nx
                p_im2, p_im1, p_i0, p_ip1 = phi[im2, j], phi[im1, j], phi[i0, j], phi[ip1, j]
                if vel > 0.0:
                    denom = p_i0 - p_im1
                    fval = p_im1 if abs(denom) < 1e-30 else p_im1 + 0.5 * _koren((p_im1 - p_im2) / denom) * denom
                else:
                    denom = p_im1 - p_i0
                    fval = p_i0 if abs(denom) < 1e-30 else p_i0 + 0.5 * _koren((p_i0 - p_ip1) / denom) * denom
                flux = vel * fval * inv_dx
                rhs[i0, j]  += flux
                rhs[im1, j] -= flux

    # Z-fluxes across interior horizontal faces j = 1..nz-1 (w=0 at j=0, nz)
    for i in range(nx):
        for j in range(1, nz):
            vel = w[i, j]
            if vel == 0.0:
                continue
            jm1 = j - 1
            j0 = j
            p_jm1 = phi[i, jm1]
            p_j0  = phi[i, j0]
            if jm1 > 0:
                p_jm2 = phi[i, jm1 - 1]
            else:
                p_jm2 = (2.0 * top_val - p_jm1) if top_bc_type == 1 else p_jm1
            if j0 < nz - 1:
                p_jp1 = phi[i, j0 + 1]
            else:
                p_jp1 = (2.0 * bot_val - p_j0) if bot_bc_type == 1 else p_j0

            if vel > 0.0:
                denom = p_j0 - p_jm1
                fval = p_jm1 if abs(denom) < 1e-30 else p_jm1 + 0.5 * _koren((p_jm1 - p_jm2) / denom) * denom
            else:
                denom = p_jm1 - p_j0
                fval = p_j0 if abs(denom) < 1e-30 else p_j0 + 0.5 * _koren((p_j0 - p_jp1) / denom) * denom

            flux = vel * fval * inv_dz
            rhs[i, j0]  += flux
            rhs[i, jm1] -= flux

    return rhs


def advect_rk2_koren(phi, u, w, dx, dz, dt, periodic_x=False,
                     top_bc='dirichlet', top_val=0.0, bot_bc='dirichlet', bot_val=1.0):
    """2nd-order Heun (SSP-RK2) step with Koren TVD advection."""
    t_bc = 1 if top_bc == 'dirichlet' else 0
    b_bc = 1 if bot_bc == 'dirichlet' else 0
    k1 = advect_rhs_koren(phi, u, w, dx, dz, periodic_x, t_bc, float(top_val), b_bc, float(bot_val))
    phi1 = phi + dt * k1
    k2 = advect_rhs_koren(phi1, u, w, dx, dz, periodic_x, t_bc, float(top_val), b_bc, float(bot_val))
    return 0.5 * (phi + phi1 + dt * k2)


# ---------------------------------------------------------------------------
# Implicit Crank-Nicolson Thermal Diffusion Operator
# ---------------------------------------------------------------------------

def build_diffusion_operators(nx, nz, dx, dz, kappa, dt, periodic_x=False,
                              top_bc='dirichlet', top_val=0.0,
                              bot_bc='dirichlet', bot_val=1.0, theta=0.5):
    """
    Build sparse matrices for (I - theta*dt*kappa*Lap) T^{n+1} = (I + (1-theta)*dt*kappa*Lap) T^n + b_bc.
    Side boundaries: zero-flux Neumann (free_slip) or periodic_x.
    Top/Bottom boundaries: Dirichlet (ghost cell 2*T_bc - T_0) or Neumann.
    """
    N = nx * nz
    ix, jz = np.meshgrid(np.arange(nx), np.arange(nz), indexing='ij')
    idx = (ix * nz + jz).ravel()
    inv_dx2 = 1.0 / (dx * dx)
    inv_dz2 = 1.0 / (dz * dz)

    rows, cols, vals = [], [], []
    diag = np.zeros(N, dtype=np.float64)
    bc_src = np.zeros(N, dtype=np.float64)

    # X-direction Laplacian
    if periodic_x:
        diag -= 2.0 * inv_dx2
        rows.append(idx); cols.append((((ix + 1) % nx) * nz + jz).ravel()); vals.append(np.full(N, inv_dx2))
        rows.append(idx); cols.append((((ix - 1) % nx) * nz + jz).ravel()); vals.append(np.full(N, inv_dx2))
    else:
        mr = (ix < nx - 1).ravel()
        diag[mr] -= inv_dx2
        rows.append(idx[mr]); cols.append(((ix + 1) * nz + jz).ravel()[mr]); vals.append(np.full(np.sum(mr), inv_dx2))
        ml = (ix > 0).ravel()
        diag[ml] -= inv_dx2
        rows.append(idx[ml]); cols.append(((ix - 1) * nz + jz).ravel()[ml]); vals.append(np.full(np.sum(ml), inv_dx2))

    # Z-direction Laplacian
    mb = (jz < nz - 1).ravel()
    diag[mb] -= inv_dz2
    rows.append(idx[mb]); cols.append((ix * nz + (jz + 1)).ravel()[mb]); vals.append(np.full(np.sum(mb), inv_dz2))
    mt = (jz > 0).ravel()
    diag[mt] -= inv_dz2
    rows.append(idx[mt]); cols.append((ix * nz + (jz - 1)).ravel()[mt]); vals.append(np.full(np.sum(mt), inv_dz2))

    if top_bc == 'dirichlet':
        m0 = (jz == 0).ravel()
        # (T_1 - 2*T_0 + (2*T_top - T_0))/dz^2 -> extra -2*T_0/dz^2 + 2*T_top/dz^2
        diag[m0] -= 2.0 * inv_dz2
        bc_src[m0] += 2.0 * float(top_val) * inv_dz2
    if bot_bc == 'dirichlet':
        mn = (jz == nz - 1).ravel()
        diag[mn] -= 2.0 * inv_dz2
        bc_src[mn] += 2.0 * float(bot_val) * inv_dz2

    rows.append(idx); cols.append(idx); vals.append(diag)
    L = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsc()
    I = sp.eye(N, format='csc')
    A_lhs = spla.splu(I - theta * dt * kappa * L)
    A_rhs = I + (1.0 - theta) * dt * kappa * L
    rhs_const = dt * kappa * bc_src
    return A_lhs, A_rhs, rhs_const


def apply_diffusion_step(T, A_lhs, A_rhs, rhs_const):
    shape = T.shape
    vec = A_rhs.dot(T.ravel()) + rhs_const
    return A_lhs.solve(vec).reshape(shape)


# ---------------------------------------------------------------------------
# Numba-Accelerated Marker-in-Cell (MIC) RK4 Compositional Advection
# ---------------------------------------------------------------------------

@njit(cache=True)
def _interp_vel(xp, zp, u, w, dx, dz, Lx, D, periodic_x):
    """Bilinear interpolation of staggered (u, w) velocity at marker position (xp, zp)."""
    nx = u.shape[0] - 1
    nz = u.shape[1]
    if periodic_x:
        xp = xp % Lx
    else:
        if xp < 0.0: xp = 0.0
        elif xp > Lx: xp = Lx
    if zp < 0.0: zp = 0.0
    elif zp > D: zp = D

    # u lives at (i*dx, (j+0.5)*dz)
    fx = xp / dx
    ix = int(np.floor(fx))
    if ix >= nx: ix = nx - 1
    if ix < 0: ix = 0
    sx = fx - ix

    fz = zp / dz - 0.5
    iz = int(np.floor(fz))
    if iz < 0:
        iz = 0; sz = 0.0
    elif iz >= nz - 1:
        iz = nz - 2; sz = 1.0
    else:
        sz = fz - iz

    up = ((1.0 - sx) * (1.0 - sz) * u[ix, iz] +
          sx         * (1.0 - sz) * u[ix + 1, iz] +
          (1.0 - sx) * sz         * u[ix, iz + 1] +
          sx         * sz         * u[ix + 1, iz + 1])

    # w lives at ((i+0.5)*dx, j*dz)
    fx2 = xp / dx - 0.5
    ix2 = int(np.floor(fx2))
    if periodic_x:
        sx2 = fx2 - ix2
        ix2_0 = ix2 % nx
        ix2_1 = (ix2 + 1) % nx
    else:
        if ix2 < 0:
            ix2_0 = 0; ix2_1 = 0; sx2 = 0.0
        elif ix2 >= nx - 1:
            ix2_0 = nx - 1; ix2_1 = nx - 1; sx2 = 0.0
        else:
            ix2_0 = ix2; ix2_1 = ix2 + 1; sx2 = fx2 - ix2

    fz2 = zp / dz
    iz2 = int(np.floor(fz2))
    if iz2 >= nz: iz2 = nz - 1
    if iz2 < 0: iz2 = 0
    sz2 = fz2 - iz2

    wp = ((1.0 - sx2) * (1.0 - sz2) * w[ix2_0, iz2] +
          sx2         * (1.0 - sz2) * w[ix2_1, iz2] +
          (1.0 - sx2) * sz2         * w[ix2_0, iz2 + 1] +
          sx2         * sz2         * w[ix2_1, iz2 + 1])
    return up, wp


@njit(cache=True)
def advect_markers_rk4(mx, mz, u, w, dx, dz, Lx, D, dt, periodic_x):
    """4th-order Runge-Kutta advection of passive Lagrangian markers."""
    n = mx.shape[0]
    for k in range(n):
        x0 = mx[k]
        z0 = mz[k]
        u1, w1 = _interp_vel(x0, z0, u, w, dx, dz, Lx, D, periodic_x)
        u2, w2 = _interp_vel(x0 + 0.5 * dt * u1, z0 + 0.5 * dt * w1, u, w, dx, dz, Lx, D, periodic_x)
        u3, w3 = _interp_vel(x0 + 0.5 * dt * u2, z0 + 0.5 * dt * w2, u, w, dx, dz, Lx, D, periodic_x)
        u4, w4 = _interp_vel(x0 + dt * u3, z0 + dt * w3, u, w, dx, dz, Lx, D, periodic_x)
        xn = x0 + (dt / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4)
        zn = z0 + (dt / 6.0) * (w1 + 2.0 * w2 + 2.0 * w3 + w4)
        if periodic_x:
            xn = xn % Lx
        else:
            if xn < 1e-9 * dx: xn = 1e-9 * dx
            elif xn > Lx - 1e-9 * dx: xn = Lx - 1e-9 * dx
        if zn < 1e-9 * dz: zn = 1e-9 * dz
        elif zn > D - 1e-9 * dz: zn = D - 1e-9 * dz
        mx[k] = xn
        mz[k] = zn


@njit(cache=True)
def markers_to_grid_2fields(mx, mz, mc1, mc2, nx, nz, dx, dz, fallback1, fallback2):
    """Project two compositional marker fields onto cell centers (simple cell average with fallback)."""
    s1 = np.zeros((nx, nz), dtype=np.float64)
    s2 = np.zeros((nx, nz), dtype=np.float64)
    cnt = np.zeros((nx, nz), dtype=np.int64)
    n = mx.shape[0]
    for k in range(n):
        i = int(mx[k] / dx)
        j = int(mz[k] / dz)
        if i < 0: i = 0
        elif i >= nx: i = nx - 1
        if j < 0: j = 0
        elif j >= nz: j = nz - 1
        s1[i, j] += mc1[k]
        s2[i, j] += mc2[k]
        cnt[i, j] += 1
    out1 = np.empty((nx, nz), dtype=np.float64)
    out2 = np.empty((nx, nz), dtype=np.float64)
    for i in range(nx):
        for j in range(nz):
            c = cnt[i, j]
            if c > 0:
                out1[i, j] = s1[i, j] / c
                out2[i, j] = s2[i, j] / c
            else:
                out1[i, j] = fallback1[i, j]
                out2[i, j] = fallback2[i, j]
    return out1, out2


def init_markers(nx, nz, dx, dz, ppc_x=4, ppc_z=4, jitter=0.2, seed=42):
    """Initialize stratified-jittered markers uniformly across the domain."""
    rng = np.random.default_rng(seed)
    xs = (np.arange(nx * ppc_x) + 0.5) * (dx / ppc_x)
    zs = (np.arange(nz * ppc_z) + 0.5) * (dz / ppc_z)
    X, Z = np.meshgrid(xs, zs, indexing='ij')
    mx = X.ravel() + rng.uniform(-jitter, jitter, X.size) * (dx / ppc_x)
    mz = Z.ravel() + rng.uniform(-jitter, jitter, Z.size) * (dz / ppc_z)
    mx = np.clip(mx, 1e-9 * dx, nx * dx - 1e-9 * dx)
    mz = np.clip(mz, 1e-9 * dz, nz * dz - 1e-9 * dz)
    return mx, mz
