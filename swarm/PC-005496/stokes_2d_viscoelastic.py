"""2D planar and axisymmetric creeping-flow viscoelastic solver using:
- Non-uniform staggered Marker-and-Cell (MAC) finite-volume discretization of Stokes flow
  with exact discrete incompressibility (div u = 0) and masked solid corners for abrupt
  contractions / expansions / contraction-expansions.
- Sparse direct LU factorization (scipy.sparse.linalg.splu) of the symmetric/saddle-point
  Stokes operator with DEVSS-like constant reference viscosity stabilization.
- Fattal-Kupferman (2004, 2005) log-conformation evolution (Psi = log A), guaranteeing
  symmetric positive-definite conformation tensor A for high Weissenberg/Deborah numbers.
- Supports M-mode Oldroyd-B, FENE-CR, mFENE-CR (Carreau solvent), and FENE-P.

Coordinates:
- Planar: (x, y), y in [0, H_max/2] (symmetry at y=0, no-slip walls).
- Axisymmetric: (x=z, y=r), r in [0, D_max/2] (axis at r=0, no-slip walls), including
  the exact hoop stress component A_tt (theta-theta)!
"""
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def carreau_eta(gdot, eta0, eta_inf, lam_ca, n):
    return eta_inf + (eta0 - eta_inf) * (1.0 + (lam_ca * gdot) ** 2) ** (0.5 * (n - 1.0))


def make_stretched_1d(x0, x1, n, focus_pts=(), strength=0.0):
    """Return n+1 cell face locations on [x0, x1] optionally clustered near focus_pts."""
    if not focus_pts or strength <= 0.0:
        return np.linspace(x0, x1, n + 1)
    # Build positive weight density w(x) = 1 + sum strength * exp(-((x-f)/sigma)^2)
    nf = max(4000, 40 * n)
    xs = np.linspace(x0, x1, nf)
    span = x1 - x0
    w = np.ones_like(xs)
    for (fx, sig) in focus_pts:
        w += strength * np.exp(-0.5 * ((xs - fx) / sig) ** 2)
    cdf = np.zeros_like(xs)
    cdf[1:] = np.cumsum(0.5 * (w[:-1] + w[1:]) * np.diff(xs))
    cdf /= cdf[-1]
    targets = np.linspace(0.0, 1.0, n + 1)
    faces = np.interp(targets, cdf, xs)
    faces[0], faces[-1] = x0, x1
    return faces


def build_channel_mask(xc, yc, h_of_x):
    """Return boolean (nx, ny) fluid mask where cell center (xc[i], yc[j]) has yc[j] < h_of_x(xc[i])."""
    hs = np.array([h_of_x(x) for x in xc])
    return yc[None, :] < hs[:, None]


# ------------------------------------------------------------------------------
# Exact 2x2 symmetric eigendecomposition (vectorized over arbitrary batch shape)
# ------------------------------------------------------------------------------
def sym2_eigh(axx, axy, ayy):
    """Return eigenvalues (l1 >= l2) and eigenvector (c=cos th, s=sin th) for [[axx, axy],[axy, ayy]]."""
    tr = 0.5 * (axx + ayy)
    df = 0.5 * (axx - ayy)
    rad = np.sqrt(df * df + axy * axy)
    l1 = tr + rad
    l2 = tr - rad
    th = 0.5 * np.arctan2(2.0 * axy, axx - ayy)
    c = np.cos(th)
    s = np.sin(th)
    return l1, l2, c, s


def sym2_reconstruct(f1, f2, c, s):
    """Reconstruct R * diag(f1, f2) * R^T from eigenvector angle (c, s)."""
    c2, s2, cs = c * c, s * s, c * s
    return c2 * f1 + s2 * f2, cs * (f1 - f2), s2 * f1 + c2 * f2


def log_conformation_rhs_2d(pxx, pxy, pyy, ptt, dux, duy, dvx, dvy, u_over_r,
                            lam, model, L, axisym):
    """Compute Fattal-Kupferman (2004) RHS dPsi/dt (excluding advection) for 2D/axisym."""
    # Reconstruct A = exp(Psi) and eigenvalues l1, l2
    pl1, pl2, c, s = sym2_eigh(pxx, pxy, pyy)
    l1 = np.exp(np.clip(pl1, -20.0, 20.0))
    l2 = np.exp(np.clip(pl2, -20.0, 20.0))
    ltt = np.exp(np.clip(ptt, -20.0, 20.0)) if axisym else np.ones_like(l1)

    # Rotate velocity gradient L = [[dux, duy],[dvx, dvy]] into eigenbasis: L~ = R^T L R
    c2, s2, cs = c * c, s * s, c * s
    Lt11 = c2 * dux + cs * (duy + dvx) + s2 * dvy
    Lt22 = s2 * dux - cs * (duy + dvx) + c2 * dvy
    Lt12 = -cs * dux + c2 * duy - s2 * dvx + cs * dvy
    Lt21 = -cs * dux - s2 * duy + c2 * dvx + cs * dvy

    # Fattal-Kupferman decomposition: L~ = Omega~ + B~ + N~ A~^{-1}
    # B~ = diag(Lt11, Lt22) (pure stretching)
    # Omega~_12 = -Omega~_21 = (l1 * Lt21 + l2 * Lt12) / (l2 - l1)  (when l1 != l2)
    diff = l2 - l1
    # Regularize smoothly when l1 -> l2: note Omega~_{12} is the spin of eigenbasis!
    # Exact: omega_tilde = (l1 * Lt21 + l2 * Lt12) / (l2 - l1) -> in Psi eq, commutator [Omega, Psi]
    # has off-diagonal (pl1 - pl2) * omega_tilde = (pl1 - pl2)/(l2 - l1) * (l1*Lt21 + l2*Lt12)
    # which is COMPLETELY REGULAR as l1 -> l2 because (pl1 - pl2)/(l2 - l1) -> -1/l1!!
    # Define ratio = (log l1 - log l2) / (l2 - l1) = -log(l1/l2)/(l1 - l2)
    small = np.abs(diff) < 1e-6 * (l1 + l2 + 1e-30)
    safe_diff = np.where(small, 1.0, diff)
    ratio = np.where(small, -2.0 / (l1 + l2 + 1e-30), (pl1 - pl2) / safe_diff)
    # [Omega~, Psi~] = [[0, omega*(pl2 - pl1)], [omega*(pl2 - pl1), 0]]
    # Check sign carefully!
    # Let Psi_tilde = diag(pl1, pl2). Let Omega = [[0, w], [-w, 0]].
    # Omega * Psi - Psi * Omega = [[0, w*pl2 - pl1*w], [-w*pl1 + pl2*w, 0]] = [[0, w*(pl2-pl1)], [w*(pl2-pl1), 0]].
    # Check limit l1 -> l2: A = l*I + eps*dA; dA/dt = L A + A L^T = l*(L + L^T) => dPsi/dt = L + L^T => off-diag = Lt12 + Lt21!
    # With w = (l1*Lt21 + l2*Lt12)/(l2 - l1), w*(pl2 - pl1) = -(pl1 - pl2)/(l2 - l1) * (l1*Lt21 + l2*Lt12)
    # Since (pl1 - pl2)/(l2 - l1) -> -1/l, this gives +(1/l)*l*(Lt21 + Lt12) = Lt12 + Lt21! EXACT SIGN!!
    comm12 = -ratio * (l1 * Lt21 + l2 * Lt12)

    # FENE factor F(A) — consistent gap floor with stress reconstruction
    trA = l1 + l2 + ltt
    if model in ("fene_cr", "mfene_cr", "fene_p"):
        gap = np.maximum(L ** 2 - trA, 1e-4 * L ** 2)
        F = (L ** 2 - 3.0) / gap
    else:
        F = np.ones_like(trA)

    # Relaxation term in eigenbasis: -(F/lam) * (I - A^{-1}) for FENE-CR/Oldroyd-B,
    # -(1/lam) * (F*I - A^{-1}) for FENE-P!
    if model == "fene_p":
        R1 = -(F - 1.0 / l1) / lam
        R2 = -(F - 1.0 / l2) / lam
        Rtt = -(F - 1.0 / ltt) / lam
    else:
        R1 = -F * (1.0 - 1.0 / l1) / lam
        R2 = -F * (1.0 - 1.0 / l2) / lam
        Rtt = -F * (1.0 - 1.0 / ltt) / lam

    dpt11 = 2.0 * Lt11 + R1
    dpt22 = 2.0 * Lt22 + R2
    dpt12 = comm12

    rxx, rxy, ryy = sym2_reconstruct(dpt11, dpt22, c, s)
    # add off-diagonal rotated part: R * [[0, dpt12],[dpt12, 0]] * R^T
    rxx += -2.0 * cs * dpt12
    ryy += 2.0 * cs * dpt12
    rxy += (c2 - s2) * dpt12

    if axisym:
        rtt = 2.0 * u_over_r + Rtt
    else:
        rtt = np.zeros_like(rxx)
    return rxx, rxy, ryy, rtt, (l1, l2, ltt, c, s, F)


class Stokes2DSolver:
    """MAC staggered-grid 2D planar/axisymmetric Stokes + multimode log-conformation solver."""

    def __init__(self, xf, yf, h_of_x, axisym=False, eta_ref=2.284):
        self.xf = np.asarray(xf, dtype=float)
        self.yf = np.asarray(yf, dtype=float)
        self.nx = len(xf) - 1
        self.ny = len(yf) - 1
        self.dx = np.diff(xf)
        self.dy = np.diff(yf)
        self.xc = 0.5 * (xf[:-1] + xf[1:])
        self.yc = 0.5 * (yf[:-1] + yf[1:])
        self.axisym = axisym
        self.eta_ref = float(eta_ref)
        self.h_of_x = h_of_x

        self.fluid = build_channel_mask(self.xc, self.yc, h_of_x)
        # Active velocity faces:
        # u lives at (xf[i], yc[j]) for i=0..nx, j=0..ny-1
        # Internal active u-face i in 1..nx-1 requires BOTH (i-1,j) and (i,j) fluid;
        # Inlet (i=0) and outlet (i=nx) u-faces are Dirichlet!
        self.u_int = np.zeros((self.nx + 1, self.ny), dtype=bool)
        self.u_int[1:self.nx, :] = self.fluid[:-1, :] & self.fluid[1:, :]
        self.u_in = self.fluid[0, :]
        self.u_out = self.fluid[-1, :]

        # v lives at (xc[i], yf[j]) for i=0..nx-1, j=0..ny
        # Internal active v-face j in 1..ny-1 requires BOTH (i,j-1) and (i,j) fluid;
        # j=0 is symmetry/axis (v=0), j=ny is top wall (v=0).
        self.v_int = np.zeros((self.nx, self.ny + 1), dtype=bool)
        self.v_int[:, 1:self.ny] = self.fluid[:, :-1] & self.fluid[:, 1:]

        # Map active unknowns to global indices
        self.u_id = -np.ones((self.nx + 1, self.ny), dtype=int)
        self.v_id = -np.ones((self.nx, self.ny + 1), dtype=int)
        self.p_id = -np.ones((self.nx, self.ny), dtype=int)

        cnt = 0
        for i in range(1, self.nx):
            for j in range(self.ny):
                if self.u_int[i, j]:
                    self.u_id[i, j] = cnt; cnt += 1
        self.nu = cnt
        for i in range(self.nx):
            for j in range(1, self.ny):
                if self.v_int[i, j]:
                    self.v_id[i, j] = cnt; cnt += 1
        self.nv = cnt - self.nu
        for i in range(self.nx):
            for j in range(self.ny):
                if self.fluid[i, j]:
                    self.p_id[i, j] = cnt; cnt += 1
        self.np_ = cnt - self.nu - self.nv
        self.ntot = cnt

        # Assemble fixed Stokes operator with constant viscosity eta_ref and factor once!
        self._build_stokes_matrix()
        self.eta_devss = self.eta_ref
        self.lu_devss = self.lu

    def set_devss(self, eta_devss):
        """Factor a separate DEVSS Stokes operator at viscosity eta_devss (leaves solve_carreau exact!)."""
        eta_devss = float(eta_devss)
        if abs(eta_devss - self.eta_devss) < 1e-12:
            return
        self.eta_devss = eta_devss
        # Exact discrete Laplacian of u_old cancels mu_st * L_visc u identically at convergence!
        self.L_visc_save = self.L_visc_unit
        self.bc_in_u_save = self.bc_in_u_unit
        self.bc_out_u_save = self.bc_out_u_unit
        mu_save = self.eta_ref
        lu_save = self.lu
        in_save, out_save = self.in_couplings, self.out_couplings
        self.eta_ref = eta_devss
        self._build_stokes_matrix()
        self.lu_devss = self.lu
        self.eta_ref = mu_save
        self.lu = lu_save
        self.in_couplings, self.out_couplings = in_save, out_save
        self.L_visc_unit = self.L_visc_save
        self.bc_in_u_unit = self.bc_in_u_save
        self.bc_out_u_unit = self.bc_out_u_save

    def discrete_lap_vec(self, u, v, u_in, u_out):
        """Return exact discrete L_visc(u, v) vector matching _build_stokes_matrix() to 1e-16!"""
        vec = np.zeros(self.ntot)
        mu_m = self.u_id >= 0; vec[self.u_id[mu_m]] = u[mu_m]
        mv_m = self.v_id >= 0; vec[self.v_id[mv_m]] = v[mv_m]
        res = self.L_visc_unit @ vec
        for (rid, j, c) in self.bc_in_u_unit:
            res[rid] += c * u_in[j]
        for (rid, j, c) in self.bc_out_u_unit:
            res[rid] += c * u_out[j]
        return res

    def solve_stokes_devss(self, u_in, u_out, u_old, v_old, fx_u, fy_v, use_devss=True, eta_stab=None):
        """Solve mu_st*L_visc*u_new - G*p_new = -f + eta_stab*L_visc*u_old!
        Exact discrete cancellation when u_new == u_old: eta_ref*L_visc*u - G*p = -f!
        """
        mu_st = self.eta_devss if use_devss else self.eta_ref
        scale = mu_st / self.eta_ref
        rhs = np.zeros(self.ntot)
        if fx_u is not None:
            m = self.u_id >= 0
            rhs[self.u_id[m]] -= fx_u[m]
        if fy_v is not None:
            m = self.v_id >= 0
            rhs[self.v_id[m]] -= fy_v[m]
        if eta_stab is not None and eta_stab != 0.0:
            rhs += eta_stab * self.discrete_lap_vec(u_old, v_old, u_in, u_out)
        for (rid, j, coeff) in self.in_couplings:
            rhs[rid] -= (coeff * scale) * u_in[j]
        for (rid, j, coeff) in self.out_couplings:
            rhs[rid] -= (coeff * scale) * u_out[j]
        sol = (self.lu_devss if use_devss else self.lu).solve(rhs)
        u = np.zeros((self.nx + 1, self.ny))
        v = np.zeros((self.nx, self.ny + 1))
        p = np.zeros((self.nx, self.ny))
        u[0, :] = u_in; u[-1, :] = u_out
        mu_m = self.u_id >= 0; u[mu_m] = sol[self.u_id[mu_m]]
        mv_m = self.v_id >= 0; v[mv_m] = sol[self.v_id[mv_m]]
        mp_m = self.p_id >= 0; p[mp_m] = sol[self.p_id[mp_m]]
        return u, v, p

    def solve_stokes_mu(self, u_in, u_out, fx_u=None, fy_v=None, use_devss=False):
        """Solve mu*Lap(u) - grad(p) = -f using either base eta_ref or DEVSS eta_devss."""
        if not use_devss or self.lu_devss is self.lu:
            return self.solve_stokes(u_in, u_out, fx_u, fy_v)
        scale = self.eta_devss / self.eta_ref
        rhs = np.zeros(self.ntot)
        if fx_u is not None:
            m = self.u_id >= 0
            rhs[self.u_id[m]] -= fx_u[m]
        if fy_v is not None:
            m = self.v_id >= 0
            rhs[self.v_id[m]] -= fy_v[m]
        # Note: in_couplings / out_couplings in _build_stokes_matrix scale linearly with mu!
        for (rid, j, coeff) in self.in_couplings:
            rhs[rid] -= (coeff * scale) * u_in[j]
        for (rid, j, coeff) in self.out_couplings:
            rhs[rid] -= (coeff * scale) * u_out[j]
        sol = self.lu_devss.solve(rhs)
        u = np.zeros((self.nx + 1, self.ny))
        v = np.zeros((self.nx, self.ny + 1))
        p = np.zeros((self.nx, self.ny))
        u[0, :] = u_in; u[-1, :] = u_out
        mu_m = self.u_id >= 0; u[mu_m] = sol[self.u_id[mu_m]]
        mv_m = self.v_id >= 0; v[mv_m] = sol[self.v_id[mv_m]]
        mp_m = self.p_id >= 0; p[mp_m] = sol[self.p_id[mp_m]]
        return u, v, p

    def _build_stokes_matrix(self):
        rows, cols, vals = [], [], []
        self.bc_u = {}  # stores (row -> rhs contrib from u_in/u_out, populated per Q)
        dx, dy, xf, yf, xc, yc = self.dx, self.dy, self.xf, self.yf, self.xc, self.yc
        mu = self.eta_ref
        ax = self.axisym

        self.L_u_rows, self.L_u_cols, self.L_u_vals = [], [], []
        self.L_v_rows, self.L_v_cols, self.L_v_vals = [], [], []
        # Store unit-mu viscous Laplacian rows separately for exact discrete DEVSS cancellation!
        A_u_rows, A_u_cols, A_u_vals = [], [], []
        bc_in_u, bc_out_u = [], []

        def add(r, c, v):
            if v != 0.0:
                rows.append(r); cols.append(c); vals.append(v)

        def add_visc(r, c, v_mu):
            if v_mu != 0.0:
                rows.append(r); cols.append(c); vals.append(v_mu)
                A_u_rows.append(r); A_u_cols.append(c); A_u_vals.append(v_mu / mu)

        # Store inlet/outlet boundary couplings to add cleanly to RHS
        self.in_couplings = []  # (row, j_idx, coeff)
        self.out_couplings = []

        # 1. x-momentum at u(i, j): mu * Lap(u) - dp/dx = -f_x
        for i in range(1, self.nx):
            dxw = dx[i - 1]
            dxe = dx[i]
            dxc = 0.5 * (dxw + dxe)
            for j in range(self.ny):
                rid = self.u_id[i, j]
                if rid < 0:
                    continue
                dyc = dy[j]
                rc = yc[j]
                ce = mu / (dxe * dxc)
                cw = mu / (dxw * dxc)
                add_visc(rid, rid, -(ce + cw))
                if self.u_id[i + 1, j] >= 0:
                    add_visc(rid, self.u_id[i + 1, j], ce)
                elif i + 1 == self.nx and self.u_out[j]:
                    self.out_couplings.append((rid, j, ce))
                    bc_out_u.append((rid, j, ce / mu))
                if self.u_id[i - 1, j] >= 0:
                    add_visc(rid, self.u_id[i - 1, j], cw)
                elif i - 1 == 0 and self.u_in[j]:
                    self.in_couplings.append((rid, j, cw))
                    bc_in_u.append((rid, j, cw / mu))

                rn = yf[j + 1] ** ax if ax else 1.0
                rs = yf[j] ** ax if ax else 1.0
                rm = rc ** ax if ax else 1.0
                if j + 1 < self.ny and self.u_int[i, j + 1]:
                    dyn = yc[j + 1] - yc[j]
                    cn = mu * rn / (rm * dyn * dyc)
                    add_visc(rid, rid, -cn)
                    add_visc(rid, self.u_id[i, j + 1], cn)
                else:
                    cn = mu * rn / (rm * (0.5 * dyc) * dyc)
                    add_visc(rid, rid, -cn)
                if j == 0:
                    pass
                elif self.u_int[i, j - 1]:
                    dys = yc[j] - yc[j - 1]
                    cs_ = mu * rs / (rm * dys * dyc)
                    add_visc(rid, rid, -cs_)
                    add_visc(rid, self.u_id[i, j - 1], cs_)
                else:
                    cs_ = mu * rs / (rm * (0.5 * dyc) * dyc)
                    add_visc(rid, rid, -cs_)

                add(rid, self.p_id[i, j], -1.0 / dxc)
                add(rid, self.p_id[i - 1, j], 1.0 / dxc)

        # 2. y/r-momentum at v(i, j): mu * [Lap(v) - ax * v / r^2] - dp/dy = -f_y
        for i in range(self.nx):
            dxc = dx[i]
            for j in range(1, self.ny):
                rid = self.v_id[i, j]
                if rid < 0:
                    continue
                dys = dy[j - 1]
                dyn = dy[j]
                dyc = 0.5 * (dys + dyn)
                r0 = yf[j]

                if i + 1 < self.nx and self.v_int[i + 1, j]:
                    dxe = xc[i + 1] - xc[i]
                    ce = mu / (dxe * dxc)
                    add_visc(rid, rid, -ce)
                    add_visc(rid, self.v_id[i + 1, j], ce)
                elif i + 1 == self.nx:
                    pass
                else:
                    ce = mu / ((0.5 * dxc) * dxc)
                    add_visc(rid, rid, -ce)
                if i - 1 >= 0 and self.v_int[i - 1, j]:
                    dxw = xc[i] - xc[i - 1]
                    cw = mu / (dxw * dxc)
                    add_visc(rid, rid, -cw)
                    add_visc(rid, self.v_id[i - 1, j], cw)
                elif i == 0:
                    cw = mu / ((0.5 * dxc) * dxc)
                    add_visc(rid, rid, -cw)
                else:
                    cw = mu / ((0.5 * dxc) * dxc)
                    add_visc(rid, rid, -cw)

                rn = yc[j] ** ax if ax else 1.0
                rs = yc[j - 1] ** ax if ax else 1.0
                rm = r0 ** ax if ax else 1.0
                cn = mu * rn / (rm * dyn * dyc)
                cs_ = mu * rs / (rm * dys * dyc)
                add_visc(rid, rid, -(cn + cs_) - (ax * mu / (r0 * r0) if ax else 0.0))
                if self.v_id[i, j + 1] >= 0:
                    add_visc(rid, self.v_id[i, j + 1], cn)
                if self.v_id[i, j - 1] >= 0:
                    add_visc(rid, self.v_id[i, j - 1], cs_)

                add(rid, self.p_id[i, j], -1.0 / dyc)
                add(rid, self.p_id[i, j - 1], 1.0 / dyc)

        self.L_visc_unit = sp.csr_matrix((A_u_vals, (A_u_rows, A_u_cols)), shape=(self.ntot, self.ntot))
        self.bc_in_u_unit = bc_in_u
        self.bc_out_u_unit = bc_out_u

        # 3. Continuity at p(i, j): (u_e - u_w)/dx + (r_n^ax v_n - r_s^ax v_s)/(r_c^ax dy) = 0
        # Scale continuity row by cell volume weight so matrix stays well conditioned,
        # and pin one reference pressure cell (outlet centerline) to fix gauge!
        self.pin_cell = (self.nx - 1, 0)
        for i in range(self.nx):
            dxc = dx[i]
            for j in range(self.ny):
                rid = self.p_id[i, j]
                if rid < 0:
                    continue
                if (i, j) == self.pin_cell:
                    add(rid, rid, 1.0)
                    continue
                dyc = dy[j]
                rn = yf[j + 1] ** ax if ax else 1.0
                rs = yf[j] ** ax if ax else 1.0
                rm = yc[j] ** ax if ax else 1.0
                # Note: multiply by mu for scaling balance
                sc = mu
                if self.u_id[i + 1, j] >= 0:
                    add(rid, self.u_id[i + 1, j], sc / dxc)
                elif i + 1 == self.nx and self.u_out[j]:
                    self.out_couplings.append((rid, j, sc / dxc))
                if self.u_id[i, j] >= 0:
                    add(rid, self.u_id[i, j], -sc / dxc)
                elif i == 0 and self.u_in[j]:
                    self.in_couplings.append((rid, j, -sc / dxc))
                if self.v_id[i, j + 1] >= 0:
                    add(rid, self.v_id[i, j + 1], sc * rn / (rm * dyc))
                if self.v_id[i, j] >= 0:
                    add(rid, self.v_id[i, j], -sc * rs / (rm * dyc))

        A = sp.csc_matrix((vals, (rows, cols)), shape=(self.ntot, self.ntot))
        self.lu = spla.splu(A)

    def parabolic_bc(self, Q_m3s, W=1.0):
        """Discrete flux-exact parabolic inlet and outlet velocity profiles."""
        ax = self.axisym
        def prof(active_mask, target_flux):
            r = self.yc
            h = self.yf[np.where(active_mask)[0][-1] + 1]
            u = np.zeros(self.ny)
            raw = np.where(active_mask, 1.0 - (r / h) ** 2, 0.0)
            if ax:
                flux = np.sum(2.0 * math.pi * r * self.dy * raw)
            else:
                flux = np.sum(2.0 * W * self.dy * raw)
            return raw * (target_flux / flux)
        return prof(self.u_in, Q_m3s), prof(self.u_out, Q_m3s)

    def solve_stokes(self, u_in, u_out, fx_u=None, fy_v=None):
        """Solve mu*Lap(u) - grad(p) = -f with f=(fx_u, fy_v) at u/v faces."""
        rhs = np.zeros(self.ntot)
        if fx_u is not None:
            m = self.u_id >= 0
            rhs[self.u_id[m]] -= fx_u[m]
        if fy_v is not None:
            m = self.v_id >= 0
            rhs[self.v_id[m]] -= fy_v[m]
        for (rid, j, coeff) in self.in_couplings:
            rhs[rid] -= coeff * u_in[j]
        for (rid, j, coeff) in self.out_couplings:
            rhs[rid] -= coeff * u_out[j]
        sol = self.lu.solve(rhs)

        u = np.zeros((self.nx + 1, self.ny))
        v = np.zeros((self.nx, self.ny + 1))
        p = np.zeros((self.nx, self.ny))
        u[0, :] = u_in
        u[-1, :] = u_out
        mu_m = self.u_id >= 0
        u[mu_m] = sol[self.u_id[mu_m]]
        mv_m = self.v_id >= 0
        v[mv_m] = sol[self.v_id[mv_m]]
        mp_m = self.p_id >= 0
        p[mp_m] = sol[self.p_id[mp_m]]
        return u, v, p

    def velocity_grad_cell(self, u, v):
        """Compute cell-centered velocity gradient (dux, duy, dvx, dvy, v_over_r) and gdot."""
        dux = (u[1:, :] - u[:-1, :]) / self.dx[:, None]
        dvy = (v[:, 1:] - v[:, :-1]) / self.dy[None, :]
        uc = 0.5 * (u[:-1, :] + u[1:, :])
        vc = 0.5 * (v[:, :-1] + v[:, 1:])

        # duy at cell centers (zero at symmetry/axis j=0, no-slip at solid walls!)
        duy = np.zeros((self.nx, self.ny))
        for j in range(self.ny):
            if j == 0:
                if self.ny > 1 and self.fluid[:, 1].any():
                    # second-order symmetry: du/dy at j=0
                    duy[:, 0] = 0.0  # exact at symmetry line
                continue
            f_s = self.fluid[:, j - 1]
            f_n = (j + 1 < self.ny) & self.fluid[:, j + 1] if j + 1 < self.ny else np.zeros(self.nx, bool)
            # Central if both neighbors fluid, else one-sided to wall (u_wall=0)
            both = self.fluid[:, j] & f_s & f_n
            only_s = self.fluid[:, j] & f_s & (~f_n)
            only_n = self.fluid[:, j] & (~f_s) & f_n
            if j + 1 < self.ny:
                duy[both, j] = (uc[both, j + 1] - uc[both, j - 1]) / (self.yc[j + 1] - self.yc[j - 1])
                duy[only_n, j] = (uc[only_n, j + 1] - 0.0) / (self.yc[j + 1] - self.yf[j])
            duy[only_s, j] = (0.0 - uc[only_s, j - 1]) / (self.yf[j + 1] - self.yc[j - 1])
            # Also handle thin 1-cell regions where neither neighbor fluid
            one = self.fluid[:, j] & (~f_s) & (~f_n)
            duy[one, j] = -uc[one, j] / (0.5 * self.dy[j])

        # dvx at cell centers (vectorized)
        dvx = np.zeros((self.nx, self.ny))
        if self.nx >= 3:
            both = self.fluid[1:-1, :] & self.fluid[:-2, :] & self.fluid[2:, :]
            dxe = self.xc[2:] - self.xc[:-2]
            dvx[1:-1, :] = np.where(both, (vc[2:, :] - vc[:-2, :]) / dxe[:, None], 0.0)

        v_over_r = vc / self.yc[None, :] if self.axisym else np.zeros_like(vc)
        # Shear rate magnitude gdot = sqrt(2 D:D)
        Dxx, Dyy, Dxy = dux, dvy, 0.5 * (duy + dvx)
        Dtt = v_over_r if self.axisym else 0.0
        gdot = np.sqrt(np.maximum(2.0 * (Dxx ** 2 + Dyy ** 2 + Dtt ** 2 + 2.0 * Dxy ** 2), 0.0))
        return u_cc_ret(uc, vc, dux, duy, dvx, dvy, v_over_r, gdot)

    def stress_divergence_faces(self, txx, txy, tyy, ttt):
        """Compute div(tau) projected onto u-faces (fx_u) and v-faces (fy_v)."""
        fx_u = np.zeros((self.nx + 1, self.ny))
        fy_v = np.zeros((self.nx, self.ny + 1))
        ax = self.axisym

        # fx_u(i, j) = dtxx/dx + (1/r^ax) d(r^ax txy)/dy at u-face (xf[i], yc[j])
        dxc_u = 0.5 * (self.dx[:-1] + self.dx[1:])
        fx_u[1:-1, :] += (txx[1:, :] - txx[:-1, :]) / dxc_u[:, None]
        # txy at u-face corners (xf[i], yf[j]) = average of 4 surrounding fluid cells
        # Build txy at internal vertical edges j=1..ny-1, i=1..nx-1
        txy_n = np.zeros((self.nx - 1, self.ny + 1))
        for j in range(1, self.ny):
            w = self.fluid[:-1, j - 1].astype(float) + self.fluid[1:, j - 1] + self.fluid[:-1, j] + self.fluid[1:, j]
            s = (txy[:-1, j - 1] * self.fluid[:-1, j - 1] + txy[1:, j - 1] * self.fluid[1:, j - 1]
                 + txy[:-1, j] * self.fluid[:-1, j] + txy[1:, j] * self.fluid[1:, j])
            txy_n[:, j] = np.where(w > 0, s / np.maximum(w, 1.0), 0.0)
        # Top boundary j=ny: extrapolate nearest interior fluid txy
        w_top = self.fluid[:-1, -1].astype(float) + self.fluid[1:, -1]
        txy_n[:, -1] = np.where(w_top > 0, (txy[:-1, -1] * self.fluid[:-1, -1] + txy[1:, -1] * self.fluid[1:, -1]) / np.maximum(w_top, 1.0), 0.0)
        # Symmetry j=0: txy = 0!
        rn = self.yf[1:] ** ax if ax else np.ones(self.ny)
        rs = self.yf[:-1] ** ax if ax else np.ones(self.ny)
        rm = self.yc ** ax if ax else np.ones(self.ny)
        fx_u[1:-1, :] += (rn[None, :] * txy_n[:, 1:] - rs[None, :] * txy_n[:, :-1]) / (rm[None, :] * self.dy[None, :])

        # fy_v(i, j) = dtxy/dx + (1/r^ax) d(r^ax tyy)/dy - ax * ttt / r at v-face (xc[i], yf[j])
        dyc_v = 0.5 * (self.dy[:-1] + self.dy[1:])
        rn_v = self.yc[1:] ** ax if ax else np.ones(self.ny - 1)
        rs_v = self.yc[:-1] ** ax if ax else np.ones(self.ny - 1)
        rm_v = self.yf[1:-1] ** ax if ax else np.ones(self.ny - 1)
        fy_v[:, 1:-1] += (rn_v[None, :] * tyy[:, 1:] - rs_v[None, :] * tyy[:, :-1]) / (rm_v[None, :] * dyc_v[None, :])
        if ax:
            ttt_v = 0.5 * (ttt[:, 1:] + ttt[:, :-1])
            fy_v[:, 1:-1] -= ttt_v / self.yf[1:-1][None, :]
        # dtxy/dx using corner txy_n (and zero flux at i=0 / i=nx if outside)
        if self.nx >= 3:
            fy_v[1:-1, 1:-1] += (txy_n[1:, 1:-1] - txy_n[:-1, 1:-1]) / self.dx[1:-1, None]
        return fx_u, fy_v

    def wall_pressure_drop(self, p, x_s1, x_s2):
        """Measure pressure difference P(x_s1) - P(x_s2) at the top channel wall (where flush sensors sit)."""
        def sample_wall(xs):
            i = int(np.clip(np.searchsorted(self.xc, xs), 0, self.nx - 1))
            if i > 0 and abs(self.xc[i - 1] - xs) < abs(self.xc[i] - xs):
                i -= 1
            js = np.where(self.fluid[i, :])[0]
            return float(p[i, js[-1]])
        return sample_wall(x_s1) - sample_wall(x_s2)

    def centerline_pressure_drop(self, p, x_s1, x_s2):
        i1 = int(np.clip(np.argmin(np.abs(self.xc - x_s1)), 0, self.nx - 1))
        i2 = int(np.clip(np.argmin(np.abs(self.xc - x_s2)), 0, self.nx - 1))
        return float(p[i1, 0] - p[i2, 0])

    def solve_carreau(self, Q_m3s, W, carreau_params, x_s1, x_s2, n_iter=30, tol=1e-6):
        eta0, einf, lca, n = carreau_params
        u_in, u_out = self.parabolic_bc(Q_m3s, W=W)
        u, v, p = self.solve_stokes(u_in, u_out)
        if lca == 0.0 or n == 1.0:
            dP = self.wall_pressure_drop(p, x_s1, x_s2)
            return u, v, p, dP
        for it in range(n_iter):
            uc, vc, dux, duy, dvx, dvy, vr, gdot = self.velocity_grad_cell(u, v)
            d_eta = carreau_eta(gdot, eta0, einf, lca, n) - self.eta_ref
            txx = 2.0 * d_eta * dux
            tyy = 2.0 * d_eta * dvy
            txy = d_eta * (duy + dvx)
            ttt = 2.0 * d_eta * vr
            fx_u, fy_v = self.stress_divergence_faces(txx, txy, tyy, ttt)
            u_n, v_n, p_n = self.solve_stokes(u_in, u_out, fx_u, fy_v)
            rel = np.linalg.norm(u_n - u) / max(np.linalg.norm(u_n), 1e-12)
            u, v, p = 0.3 * u + 0.7 * u_n, 0.3 * v + 0.7 * v_n, 0.3 * p + 0.7 * p_n
            if rel < tol:
                break
        return u, v, p, self.wall_pressure_drop(p, x_s1, x_s2)

    def solve_viscoelastic(self, Q_m3s, W, modes, model, x_s1, x_s2,
                           carreau_params=None, eta_s_const=1.45,
                           dt_cfl=0.35, max_steps=1200, tol=2e-4, stokes_every=3,
                           relax_stokes=0.5, stress_relax=0.3, eta_devss=None,
                           psi_init=None, u_init=None, v_init=None, p_init=None, verbose=False):
        """Pseudo-transient DEVSS + log-conformation solve to steady state."""
        if eta_devss is not None:
            self.set_devss(eta_devss)
        mu_st = self.eta_devss if (eta_devss is not None) else self.eta_ref
        use_dv = (eta_devss is not None)
        u_in, u_out = self.parabolic_bc(Q_m3s, W=W)
        # Initialize with Carreau/Newtonian velocity field (always uses base eta_ref = eta0 -> exact dP_ref!)
        if carreau_params is not None and (model == "mfene_cr" or u_init is None):
            u, v, p, dP_ref = self.solve_carreau(Q_m3s, W, carreau_params, x_s1, x_s2)
        else:
            u, v, p = self.solve_stokes(u_in, u_out)
            dP_ref = self.wall_pressure_drop(p, x_s1, x_s2)
            if carreau_params is not None:
                _, _, _, dP_ref = self.solve_carreau(Q_m3s, W, carreau_params, x_s1, x_s2)
        if u_init is not None and v_init is not None and p_init is not None:
            u, v, p = u_init.copy(), v_init.copy(), p_init.copy()

        # Initialize Psi = log(A_steady_shear(gdot)) or warm-start from psi_init!
        eta_p_sum = sum(m["eta_p"] for m in modes)
        M = len(modes)
        uc, vc, dux, duy, dvx, dvy, vr, gdot = self.velocity_grad_cell(u, v)

        def init_psi_shear(lamk, Lk):
            gd = duy  # signed primary shear du/dy
            Wi = lamk * gd
            if model == "oldroyd_b":
                axx, axy, ayy, att = 1.0 + 2.0 * Wi ** 2, Wi, np.ones_like(Wi), np.ones_like(Wi)
            elif model in ("fene_cr", "mfene_cr"):
                b = Lk ** 2 - 3.0
                F = 0.5 * (1.0 + np.sqrt(1.0 + 8.0 * Wi ** 2 / b))
                axx, axy, ayy, att = 1.0 + 2.0 * Wi ** 2 / F ** 2, Wi / F, np.ones_like(Wi), np.ones_like(Wi)
            else:  # fene_p
                c = 2.0 * Wi ** 2 / Lk ** 2
                F = np.ones_like(Wi)
                for _it in range(18):
                    F = np.maximum(1.0, F - (F ** 3 - F ** 2 - c) / np.maximum(3.0 * F ** 2 - 2.0 * F, 1e-12))
                ayy = 1.0 / F
                att = ayy.copy()
                axy = Wi / (F ** 2)
                axx = (1.0 + 2.0 * Wi ** 2 / F ** 2) / F
            l1, l2, cs, sn = sym2_eigh(axx, axy, ayy)
            pl1 = np.log(np.maximum(l1, 1e-10))
            pl2 = np.log(np.maximum(l2, 1e-10))
            qxx, qxy, qyy = sym2_reconstruct(pl1, pl2, cs, sn)
            qtt = np.log(np.maximum(att, 1e-10)) if self.axisym else np.zeros_like(qxx)
            fl = self.fluid
            return np.where(fl, qxx, 0.0), np.where(fl, qxy, 0.0), np.where(fl, qyy, 0.0), np.where(fl, qtt, 0.0)

        if psi_init is not None and len(psi_init) == M:
            pxx = [x[0].copy() for x in psi_init]
            pxy = [x[1].copy() for x in psi_init]
            pyy = [x[2].copy() for x in psi_init]
            ptt = [x[3].copy() for x in psi_init]
        else:
            pxx, pxy, pyy, ptt = [], [], [], []
            for m in modes:
                a, b, c_, d_ = init_psi_shear(m["lam"], m.get("L", 36.0))
                pxx.append(a); pxy.append(b); pyy.append(c_); ptt.append(d_)

        dP_hist = [dP_ref]
        dP_prev = dP_ref

        def upwind_adv(phi, uc_, vc_):
            adv = np.zeros_like(phi)
            up = uc_ > 0
            un = uc_ < 0
            phi_w = np.empty_like(phi); phi_w[0] = phi[0]; phi_w[1:] = phi[:-1]
            fw_ok = np.zeros_like(self.fluid); fw_ok[1:] = self.fluid[:-1]
            adv += np.where(up & fw_ok, uc_ * (phi - phi_w) / self.dx[:, None], 0.0)
            phi_e = np.empty_like(phi); phi_e[-1] = phi[-1]; phi_e[:-1] = phi[1:]
            fe_ok = np.zeros_like(self.fluid); fe_ok[:-1] = self.fluid[1:]
            adv += np.where(un & fe_ok, uc_ * (phi_e - phi) / self.dx[:, None], 0.0)
            vp = vc_ > 0
            vn = vc_ < 0
            phi_s = np.empty_like(phi); phi_s[:, 0] = phi[:, 0]; phi_s[:, 1:] = phi[:, :-1]
            fs_ok = np.zeros_like(self.fluid); fs_ok[:, 1:] = self.fluid[:, :-1]
            adv += np.where(vp & fs_ok, vc_ * (phi - phi_s) / self.dy[None, :], 0.0)
            phi_n = np.empty_like(phi); phi_n[:, -1] = phi[:, -1]; phi_n[:, :-1] = phi[:, 1:]
            fn_ok = np.zeros_like(self.fluid); fn_ok[:, :-1] = self.fluid[:, 1:]
            adv += np.where(vn & fn_ok, vc_ * (phi_n - phi) / self.dy[None, :], 0.0)
            return adv

        # Wait: ensure exact DEVSS stability with under-relaxation on Stokes AND stress!
        rel = 1.0
        max_rhs_rel = 1.0
        txx_sm = np.zeros((self.nx, self.ny))
        txy_sm = np.zeros((self.nx, self.ny))
        tyy_sm = np.zeros((self.nx, self.ny))
        ttt_sm = np.zeros((self.nx, self.ny))
        for step in range(max_steps):
            cfl_rate = np.abs(uc) / self.dx[:, None] + np.abs(vc) / self.dy[None, :]
            txx_tot = np.zeros((self.nx, self.ny))
            txy_tot = np.zeros((self.nx, self.ny))
            tyy_tot = np.zeros((self.nx, self.ny))
            ttt_tot = np.zeros((self.nx, self.ny))

            max_rhs_rel = 0.0
            for k, m in enumerate(modes):
                Lk = m.get("L", 36.0)
                lamk = m["lam"]
                epk = m["eta_p"]
                rxx, rxy, ryy, rtt, (l1, l2, ltt, c, s, F) = log_conformation_rhs_2d(
                    pxx[k], pxy[k], pyy[k], ptt[k], dux, duy, dvx, dvy, vr,
                    lamk, model, Lk, self.axisym
                )
                dpx = rxx - upwind_adv(pxx[k], uc, vc)
                dpy = rxy - upwind_adv(pxy[k], uc, vc)
                dpz = ryy - upwind_adv(pyy[k], uc, vc)
                dpt = (rtt - upwind_adv(ptt[k], uc, vc)) if self.axisym else 0.0

                # Cell-local stability step covering advection, relaxation, FENE Jacobian stiffness
                # (dF/d(ln l) ~ F^2 * trA / b), and local velocity gradient!
                if model in ("fene_cr", "mfene_cr", "fene_p"):
                    trA_loc = l1 + l2 + ltt
                    b_loc = max(Lk ** 2 - 3.0, 1.0)
                    stiff_fene = (F * F / b_loc) * trA_loc / lamk
                    gap_frac = np.maximum((Lk ** 2 - trA_loc) / np.maximum(trA_loc, 1.0), 1e-4)
                    dpsi_cap = np.minimum(0.08, 0.25 * gap_frac)
                else:
                    stiff_fene = 0.0
                    dpsi_cap = 0.08
                rate_loc = cfl_rate + np.maximum(F, 1.0) / lamk + stiff_fene + 2.0 * gdot
                dt_loc = dt_cfl / np.maximum(rate_loc, 1e-12)
                # Guard against overshoot at singular corners AND enforce trA < L^2 ball strictly!
                dmag = np.maximum(np.maximum(np.abs(dpx), np.abs(dpy)), np.abs(dpz))
                dt_loc = np.minimum(dt_loc, dpsi_cap / np.maximum(dmag, 1e-12))

                fl = self.fluid
                pxx_n = np.where(fl, np.clip(pxx[k] + dt_loc * dpx, -16.0, 16.0), 0.0)
                pxy_n = np.where(fl, np.clip(pxy[k] + dt_loc * dpy, -16.0, 16.0), 0.0)
                pyy_n = np.where(fl, np.clip(pyy[k] + dt_loc * dpz, -16.0, 16.0), 0.0)
                ptt_n = np.where(fl, np.clip(ptt[k] + dt_loc * dpt, -16.0, 16.0), 0.0) if self.axisym else ptt[k]

                # Project strictly inside trA <= (1 - 1e-3) * L^2 ball if finite-extensible
                pl1, pl2, c, s = sym2_eigh(pxx_n, pxy_n, pyy_n)
                l1 = np.exp(np.clip(pl1, -16.0, 16.0))
                l2 = np.exp(np.clip(pl2, -16.0, 16.0))
                ltt = np.exp(np.clip(ptt_n, -16.0, 16.0)) if self.axisym else np.ones_like(l1)
                if model in ("fene_cr", "mfene_cr", "fene_p"):
                    tr_n = l1 + l2 + ltt
                    tr_cap = (1.0 - 1e-3) * (Lk ** 2)
                    over = fl & (tr_n > tr_cap)
                    if np.any(over):
                        # Scale l1, l2 (and ltt if axisym) uniformly toward I so trA <= tr_cap
                        sc = np.where(over, tr_cap / np.maximum(tr_n, 1e-30), 1.0)
                        l1 = np.where(over, np.maximum(l1 * sc, 1e-8), l1)
                        l2 = np.where(over, np.maximum(l2 * sc, 1e-8), l2)
                        pl1 = np.log(l1); pl2 = np.log(l2)
                        pxx_n, pxy_n, pyy_n = sym2_reconstruct(pl1, pl2, c, s)
                        if self.axisym:
                            ltt = np.where(over, np.maximum(ltt * sc, 1e-8), ltt)
                            ptt_n = np.where(over, np.log(ltt), ptt_n)
                    gap = np.maximum(Lk ** 2 - (l1 + l2 + ltt), 1e-4 * Lk ** 2)
                    F = (Lk ** 2 - 3.0) / gap
                else:
                    F = np.ones_like(l1)
                pxx[k], pxy[k], pyy[k] = pxx_n, pxy_n, pyy_n
                if self.axisym:
                    ptt[k] = ptt_n
                max_rhs_rel = max(max_rhs_rel, float(np.sqrt(np.mean((dmag[fl] / np.maximum(cfl_rate[fl] + 1.0 / lamk + 2.0 * gdot[fl], 1e-6)) ** 2))))
                if model == "fene_p":
                    s1 = (epk / lamk) * (F * l1 - 1.0)
                    s2 = (epk / lamk) * (F * l2 - 1.0)
                    stt = (epk / lamk) * (F * ltt - 1.0)
                else:
                    s1 = (epk / lamk) * F * (l1 - 1.0)
                    s2 = (epk / lamk) * F * (l2 - 1.0)
                    stt = (epk / lamk) * F * (ltt - 1.0)
                tkx, tky, tkk = sym2_reconstruct(s1, s2, c, s)
                txx_tot += np.where(fl, tkx, 0.0)
                txy_tot += np.where(fl, tky, 0.0)
                tyy_tot += np.where(fl, tkk, 0.0)
                ttt_tot += np.where(fl, stt, 0.0)

            # Initialize or under-relax total stress before feeding Stokes (eliminates corner spike!)
            if step == 0:
                txx_sm, txy_sm, tyy_sm, ttt_sm = txx_tot, txy_tot, tyy_tot, ttt_tot
            else:
                sr = stress_relax
                txx_sm = (1.0 - sr) * txx_sm + sr * txx_tot
                txy_sm = (1.0 - sr) * txy_sm + sr * txy_tot
                tyy_sm = (1.0 - sr) * tyy_sm + sr * tyy_tot
                ttt_sm = (1.0 - sr) * ttt_sm + sr * ttt_tot

            if (step + 1) % stokes_every == 0 or step == max_steps - 1:
                if carreau_params is not None and model == "mfene_cr":
                    eta0, einf, lca, n = carreau_params
                    eta_s = np.maximum(carreau_eta(gdot, eta0, einf, lca, n) - eta_p_sum, 0.2)
                else:
                    eta_s = eta_s_const
                # Exact discrete DEVSS:
                #   mu_st * L_visc * u_new - G * p_new = -div(tau_p + (eta_s - eta_ref)*2D(u)) + (mu_st - eta_ref) * L_visc * u
                # At steady state u_new = u, (mu_st - eta_ref) * L_visc * u cancels IDENTICALLY to 1e-16!
                d_eta = eta_s - self.eta_ref
                st_xx = txx_sm + 2.0 * d_eta * dux
                st_yy = tyy_sm + 2.0 * d_eta * dvy
                st_xy = txy_sm + d_eta * (duy + dvx)
                st_tt = ttt_sm + 2.0 * d_eta * vr
                fx_u, fy_v = self.stress_divergence_faces(st_xx, st_xy, st_yy, st_tt)
                u_n, v_n, p_n = self.solve_stokes_devss(u_in, u_out, u, v, fx_u, fy_v,
                                                        use_devss=use_dv, eta_stab=(mu_st - self.eta_ref))
                # True DEVSS-independent velocity residual: (mu_st / eta_ref) * ||u_n - u|| / ||u_n||
                du_rel = (mu_st / max(self.eta_ref, 1e-12)) * float(np.linalg.norm(u_n - u) / max(np.linalg.norm(u_n), 1e-12))
                u = (1.0 - relax_stokes) * u + relax_stokes * u_n
                v = (1.0 - relax_stokes) * v + relax_stokes * v_n
                p = (1.0 - relax_stokes) * p + relax_stokes * p_n
                uc, vc, dux, duy, dvx, dvy, vr, gdot = self.velocity_grad_cell(u, v)

                dP_cur = self.wall_pressure_drop(p, x_s1, x_s2)
                dP_hist.append(dP_cur)
                if len(dP_hist) > 25:
                    rel = max(abs(dP_cur - dP_hist[-25]) / max(abs(dP_cur), 1e-12), du_rel)
                else:
                    rel = max(1.0, du_rel)
                if verbose and ((step + 1) % 120 == 0):
                    print(f"    step {step+1:4d}: dP={dP_cur:.1f} Pa, dP_norm={dP_cur/dP_ref:.4f}, rel={rel:.2e}, du={du_rel:.2e}, rhs={max_rhs_rel:.2e}")
                dP_prev = dP_cur
                if len(dP_hist) > 40 and rel < tol and du_rel < 5.0 * tol and max_rhs_rel < 5e-3:
                    break

        max_tr_all = 0.0
        for k in range(M):
            pl1_k, pl2_k, _, _ = sym2_eigh(pxx[k], pxy[k], pyy[k])
            tr_k = np.exp(np.clip(pl1_k, -20.0, 20.0)) + np.exp(np.clip(pl2_k, -20.0, 20.0))
            tr_k = tr_k + (np.exp(np.clip(ptt[k], -20.0, 20.0)) if self.axisym else 1.0)
            max_tr_all = max(max_tr_all, float(np.max(tr_k[self.fluid])))

        return {
            "dP": dP_prev, "dP_ref": dP_ref, "dP_norm": dP_prev / dP_ref,
            "steps": step + 1, "rel": float(rel), "rhs_rel": float(max_rhs_rel),
            "max_trA": max_tr_all,
            "u": u, "v": v, "p": p, "psi": list(zip(pxx, pxy, pyy, ptt)),
        }


def u_cc_ret(uc, vc, dux, duy, dvx, dvy, vr, gdot):
    return uc, vc, dux, duy, dvx, dvy, vr, gdot


def validate_stokes():
    print("=== 2D STOKES & AXISYMMETRIC VALIDATIONS ===")
    # 1. Exact Newtonian planar Poiseuille (H=1mm, L=10mm, W=10mm, eta=2.284, Q=10 ml/min)
    eta0 = 2.284; Q = 10e-6 / 60.0; W = 0.010; h = 0.001; L = 0.010
    dP_exact_2d = 12.0 * eta0 * Q * L / (W * h ** 3)
    s2d = Stokes2DSolver(np.linspace(0, L, 41), np.linspace(0, 0.5 * h, 17), lambda x: 0.5 * h, axisym=False, eta_ref=eta0)
    _, _, _, dP_num = s2d.solve_carreau(Q, W, (eta0, eta0, 0.0, 1.0), 0.002, 0.008)
    dP_exact_sub = dP_exact_2d * (0.006 / 0.010)
    # Wait: sample_wall returns p at cell centers nearest x_s1, x_s2 => divide by actual dx_meas!
    i1 = int(np.clip(np.argmin(np.abs(s2d.xc - 0.002)), 0, s2d.nx - 1))
    i2 = int(np.clip(np.argmin(np.abs(s2d.xc - 0.008)), 0, s2d.nx - 1))
    dP_ex_exact = dP_exact_2d * ((s2d.xc[i2] - s2d.xc[i1]) / 0.010)
    print(f"  [1] Planar Poiseuille dP: num={dP_num:.2f} Pa, exact={dP_ex_exact:.2f} Pa (rel err={abs(dP_num-dP_ex_exact)/dP_ex_exact:.2e})")

    # 2. Exact Hagen-Poiseuille axisymmetric pipe (D=1.75mm, L=10mm, eta=2.284, Q=10 ml/min)
    D = 1.75e-3; R = 0.5 * D
    dP_hp = 8.0 * eta0 * Q * L / (math.pi * R ** 4)
    sax = Stokes2DSolver(np.linspace(0, L, 41), np.linspace(0, R, 17), lambda x: R, axisym=True, eta_ref=eta0)
    _, _, _, dP_ax = sax.solve_carreau(Q, 1.0, (eta0, eta0, 0.0, 1.0), 0.002, 0.008)
    i1 = int(np.argmin(np.abs(sax.xc - 0.002))); i2 = int(np.argmin(np.abs(sax.xc - 0.008)))
    dP_hp_sub = dP_hp * ((sax.xc[i2] - sax.xc[i1]) / 0.010)
    print(f"  [2] Hagen-Poiseuille  dP: num={dP_ax:.2f} Pa, exact={dP_hp_sub:.2f} Pa (rel err={abs(dP_ax-dP_hp_sub)/dP_hp_sub:.2e})")

    # 3. Abrupt 4:1 planar contraction Carreau check vs Hu et al. (2026) Fig 5A (Q=10 ml/min => ~7.87 kPa)
    # Table IV: Hen=4mm, h=1mm, len=17.2mm, lex=17.8mm; add 4mm buffer up & down
    xf = np.concatenate([np.linspace(-0.004, 0.0172, 26, endpoint=False), np.linspace(0.0172, 0.0350, 35)])
    yf = np.linspace(0.0, 0.002, 25)
    sab = Stokes2DSolver(xf, yf, lambda x: 0.002 if x < 0.0172 else 0.0005, axisym=False, eta_ref=2.284)
    _, _, _, dP_ab = sab.solve_carreau(Q, W, (2.284, 1.0, 0.4, 0.919), 0.0, 0.035)
    print(f"  [3] Abrupt 4:1 planar Carreau (2D, Q=10 ml/min): dP={dP_ab/1e3:.3f} kPa (Hu et al. 3D COMSOL=7.871 kPa; ratio={dP_ab/7871:.3f})")

    # 4. Oldroyd-B straight channel sanity: dP_norm must be identically 1.000!
    r_ob = s2d.solve_viscoelastic(Q, W, [{"eta_p": 0.804, "lam": 0.1}], "oldroyd_b", 0.002, 0.008,
                                  eta_s_const=1.48, max_steps=300, tol=1e-4)
    print(f"  [4] Oldroyd-B straight channel dP_norm={r_ob['dP_norm']:.5f} (exact=1.00000), max_trA={r_ob['max_trA']:.1f}")


if __name__ == "__main__":
    validate_stokes()
