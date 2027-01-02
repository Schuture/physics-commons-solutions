"""Sparse block-tridiagonal (1+1)D finite-temperature Euclidean bounce & Langer-Affleck
solver for a quantized neutron-star superfluid vortex line under Magnus dynamics.

Dimensionless units:
  z   in b_z (axial lattice spacing along vortex)
  u_x in xi_p (pinning interaction range),  u_y = i * y * xi_p (complexified transverse coord)
  E   in E_* = eps_v * xi_p^2 / b_z
  w   in Omega_K = eps_v / (rho_s * kappa * b_z^2) = hbar * Lambda / (4 * m_n * b_z^2)
  tau in 1 / Omega_K,  beta_t = hbar * Omega_K / (k_B * T) = 1 / T_t
  S_E / hbar = Lambda_Q * S_t,  Lambda_Q = pi * n_s * b_z * xi_p^2

Action (even in z on [-L/2, L/2], periodic in tau on [-beta_t/2, beta_t/2]):
  S_t[x, y] = int dtau dz [ y * dx/dtau + 0.5*((dx/dz)^2 - (dy/dz)^2) + V(x, iy, z) - f*x ]

Unknown ordering: interleaved by z-node i = 0..Nz-1:
  block_i = [x[i, 0..M], y[i, 1..M-1]]  (size 2*M)
This makes the Newton Jacobian strictly block-tridiagonal with block size 2*M!
"""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csc_matrix, bmat
from scipy.sparse.linalg import splu


def make_z_grid(L_half, Nz, bc="neumann"):
    dz = L_half / Nz
    z = (np.arange(Nz) + 0.5) * dz
    D2 = np.zeros((Nz, Nz))
    for i in range(Nz):
        D2[i, i] = -2.0
        if i > 0:
            D2[i, i - 1] = 1.0
        else:
            D2[i, i] += 1.0  # even at z=0
        if i < Nz - 1:
            D2[i, i + 1] = 1.0
        else:
            D2[i, i] += 1.0 if bc == "neumann" else -1.0
    D2 /= dz**2
    return z, dz, D2


def make_gz(z, sigma_z=0.15, shift=0.0):
    """Period-1 normalized Gaussian profile centered at z = shift + n (n in Z)."""
    if sigma_z is None:
        return np.ones_like(z)
    zf = np.mod(z - shift + 0.5, 1.0) - 0.5
    n_max = max(2, int(np.ceil(6.0 * sigma_z)))
    g = np.zeros_like(z)
    for n in range(-n_max, n_max + 1):
        g += np.exp(-0.5 * ((zf - n) / sigma_z) ** 2)
    z_m = (np.arange(2000) + 0.5) / 2000.0 - 0.5
    gf = np.zeros_like(z_m)
    for n in range(-n_max, n_max + 1):
        gf += np.exp(-0.5 * ((z_m - n) / sigma_z) ** 2)
    return g / np.mean(gf)


class Potential:
    """Pinning potentials V(x, iy, z) = gamma * v_perp(x, iy) * g(z) (plus BCC_NP)."""

    def __init__(self, kind, gamma, z, sigma_z=0.15, b_perp=4.0, c_gap=1.5, n_img=3, y_rows=0):
        self.kind = kind
        self.gamma = float(gamma)
        self.b_perp = float(b_perp)
        self.c_gap = float(c_gap)  # half-gap (in xi_p) between repulsive nuclei for IP
        self.n_img = n_img
        self.y_rows = y_rows
        self.sigma_z = sigma_z
        self.g_z = make_gz(z, sigma_z=sigma_z, shift=0.0)
        self.g_z_half = make_gz(z, sigma_z=sigma_z, shift=0.5)

    def eval_all(self, x, y):
        """Return V, Vx, Vy, Vxx, Vyy, Vxy (derivatives w.r.t. real x, y).
        Note d^2 V / d(u_y)^2 = -Vyy!"""
        gz = self.g_z[:, None] if (x.ndim == 2 and self.g_z.ndim == 1) else self.g_z
        gzh = self.g_z_half[:, None] if (x.ndim == 2 and self.g_z_half.ndim == 1) else self.g_z_half
        kind = self.kind
        gamma = self.gamma
        b = self.b_perp

        if kind == "cubic":
            V = gamma * gz * (0.5 * (x**2 - y**2) - x**3 / 3.0)
            Vx = gamma * gz * (x - x**2)
            Vy = -gamma * gz * y
            Vxx = gamma * gz * (1.0 - 2.0 * x)
            Vyy = -gamma * gz * np.ones_like(x)
            Vxy = np.zeros_like(x)
            return V, Vx, Vy, Vxx, Vyy, Vxy

        if kind == "cos_sep":
            k = 2.0 * np.pi / b
            V = gamma * gz * ((1.0 - np.cos(k * x)) + (1.0 - np.cosh(k * y))) / k**2
            Vx = gamma * gz * np.sin(k * x) / k
            Vy = -gamma * gz * np.sinh(k * y) / k
            Vxx = gamma * gz * np.cos(k * x)
            Vyy = -gamma * gz * np.cosh(k * y)
            Vxy = np.zeros_like(x)
            return V, Vx, Vy, Vxx, Vyy, Vxy

        if kind == "cos_2d":
            # Non-separable 2D periodic lattice: V = (gamma/k^2)*gz*[1 - cos(kx)cos(ky)]
            # At y=0: V = (gamma/k^2)*gz*(1 - cos(kx)*cosh(ky)); min at (0,0), max at (b/2, 0)?
            # Wait: use -(1/2)*[cos(kx)+cos(ky) + 0.5*(cos(kx)*cos(ky))] so (b/2, 0) is a saddle!
            # Check at (b/2, 0): V_xx = -cos(pi)*(1+0.5) < 0, V_yy = cos(0)*(1-0.5) > 0!
            k = 2.0 * np.pi / b
            c1 = np.cos(k * x)
            s1 = np.sin(k * x)
            ch = np.cosh(k * y)
            sh = np.sinh(k * y)
            fac = gamma * gz / (1.5 * k**2)
            V = fac * (2.5 - c1 - ch - 0.5 * c1 * ch)
            Vx = fac * k * s1 * (1.0 + 0.5 * ch)
            Vy = -fac * k * sh * (1.0 + 0.5 * c1)
            Vxx = fac * k**2 * c1 * (1.0 + 0.5 * ch)
            Vyy = -fac * k**2 * ch * (1.0 + 0.5 * c1)
            Vxy = fac * k**2 * (-0.5 * s1 * sh)
            return V, Vx, Vy, Vxx, Vyy, Vxy

        if kind in ("NP", "BCC_NP"):
            V = np.zeros_like(x)
            Vx = np.zeros_like(x)
            Vy = np.zeros_like(x)
            Vxx = np.zeros_like(x)
            Vyy = np.zeros_like(x)
            Vxy = np.zeros_like(x)
            # For NP: sublattice A at (m*b, 0) with gz
            # For BCC_NP: along [110], hop distance b_hop = b/sqrt(2), A at (m*b_hop, 0) with gz,
            #             B at ((m+0.5)*b_hop, 0) with gz_half (shifted by 0.5 in z!)
            if kind == "NP":
                sublattices = [(0.0, b, gz)]
            else:
                # Exact BCC rotated by 45 deg around [001]:
                #   A-sublattice on y'=0: x' = m * sqrt(2)*b, z = p
                #   B-sublattice on y'=0: x' = (m + 0.5) * sqrt(2)*b, z = p + 0.5
                #   Adjacent A->B hop distance in x' is b/sqrt(2) = sqrt(2)*R_ws!
                step_ab = b * np.sqrt(2.0)
                sublattices = [(0.0, step_ab, gz), (0.5 * step_ab, step_ab, gzh)]
            for xsh, step, gcur in sublattices:
                for m in range(-self.n_img, self.n_img + 2):
                    dx = x - (m * step + xsh)
                    e0 = -gamma * gcur * np.exp(-0.5 * (dx**2 - y**2))
                    V += e0
                    Vx += -dx * e0
                    Vy += y * e0
                    Vxx += (dx**2 - 1.0) * e0
                    Vyy += (y**2 + 1.0) * e0
                    Vxy += -dx * y * e0
                    for n in range(1, self.y_rows + 1):
                        c = n * step
                        amp = 2.0 * e0 * np.exp(-0.5 * c**2)
                        cs = np.cos(c * y)
                        sn = np.sin(c * y)
                        f = amp * cs
                        fy = amp * (y * cs - c * sn)
                        fyy = amp * ((1.0 + y**2 - c**2) * cs - 2.0 * c * y * sn)
                        V += f
                        Vx += -dx * f
                        Vy += fy
                        Vxx += (dx**2 - 1.0) * f
                        Vyy += fyy
                        Vxy += -dx * fy
            return V, Vx, Vy, Vxx, Vyy, Vxy

        if kind == "IP":
            # Repulsive Gaussian gate: pairs of nuclei at ((m+0.5)*b, +-c_gap)
            # At x=0,y=0: pinned interstitial minimum; at x=b/2,y=0: saddle squeezing through gate!
            V = np.zeros_like(x)
            Vx = np.zeros_like(x)
            Vy = np.zeros_like(x)
            Vxx = np.zeros_like(x)
            Vyy = np.zeros_like(x)
            Vxy = np.zeros_like(x)
            c = self.c_gap
            for m in range(-self.n_img, self.n_img + 2):
                dx = x - (m + 0.5) * b
                # normalize so saddle height of single pair at dx=0,y=0 is +gamma*gz (or keep bare 2*exp(-c^2/2)?)
                # Keep physical amplitude of each nucleus = +gamma*gz!
                amp = 2.0 * gamma * gz * np.exp(-0.5 * (dx**2 + c**2 - y**2))
                cs = np.cos(c * y)
                sn = np.sin(c * y)
                f = amp * cs
                fy = amp * (y * cs - c * sn)
                fyy = amp * ((1.0 + y**2 - c**2) * cs - 2.0 * c * y * sn)
                V += f
                Vx += -dx * f
                Vy += fy
                Vxx += (dx**2 - 1.0) * f
                Vyy += fyy
                Vxy += -dx * fy
            return V, Vx, Vy, Vxx, Vyy, Vxy

        if kind == "WS_NP":
            # Flat-bottom steep-wall Woods-Saxon-like row: -gamma*gz*norm/(1 + exp((r^2 - R^2)/w2))
            V = np.zeros_like(x)
            Vx = np.zeros_like(x)
            Vy = np.zeros_like(x)
            Vxx = np.zeros_like(x)
            Vyy = np.zeros_like(x)
            Vxy = np.zeros_like(x)
            R2 = 1.0
            w2 = 0.6
            norm = 1.0 + np.exp(-R2 / w2)
            for m in range(-self.n_img, self.n_img + 2):
                dx = x - m * b
                r2 = dx**2 - y**2
                arg = np.clip((r2 - R2) / w2, -50.0, 50.0)
                s = 1.0 / (1.0 + np.exp(arg))
                sp = -s * (1.0 - s) / w2
                spp = -sp * (1.0 - 2.0 * s) / w2
                A = -gamma * gz * norm
                V += A * s
                Vx += A * sp * (2.0 * dx)
                Vy += A * sp * (-2.0 * y)
                Vxx += A * (spp * 4.0 * dx**2 + sp * 2.0)
                Vyy += A * (spp * 4.0 * y**2 - sp * 2.0)
                Vxy += A * (spp * (-4.0 * dx * y))
            return V, Vx, Vy, Vxx, Vyy, Vxy

        raise ValueError(f"Unknown potential kind: {kind}")

    @property
    def hop_dist(self):
        return self.b_perp / np.sqrt(2.0) if self.kind == "BCC_NP" else self.b_perp


def build_tau_mats(M):
    th_x = np.pi * np.arange(M + 1) / M
    th_y = th_x[1:M]
    ms = np.arange(M + 1)
    C_x = np.cos(np.outer(th_x, ms))
    C_x_inv = np.linalg.inv(C_x)
    Dx_to_y = (-np.sin(np.outer(th_y, ms)) * ms[None, :]) @ C_x_inv
    ms_y = np.arange(1, M)
    S_y = np.sin(np.outer(th_y, ms_y))
    S_y_inv = np.linalg.inv(S_y)
    Dy_to_x = (np.cos(np.outer(th_x, ms_y)) * ms_y[None, :]) @ S_y_inv
    w_x = np.full(M + 1, np.pi / M)
    w_x[0] *= 0.5
    w_x[M] *= 0.5
    w_y = np.full(M - 1, np.pi / M)
    return dict(M=M, th_x=th_x, th_y=th_y, Dx_to_y=Dx_to_y, Dy_to_x=Dy_to_x, w_x=w_x, w_y=w_y)


class VortexSystem:
    def __init__(self, z, dz, D2, pot, f):
        self.z = z
        self.dz = dz
        self.D2 = D2
        self.Nz = len(z)
        self.pot = pot
        self.f = float(f)

    def energy_static(self, x):
        V, _, _, _, _, _ = self.pot.eval_all(x, np.zeros_like(x))
        return -np.dot(x, self.D2 @ x) * self.dz + 2.0 * np.sum(V - self.f * x) * self.dz

    def static_res_jac(self, x):
        _, Vx, _, Vxx, _, _ = self.pot.eval_all(x, np.zeros_like(x))
        return -self.D2 @ x + Vx - self.f, -self.D2 + np.diag(Vxx)

    def solve_min(self, x0=None):
        x = np.zeros(self.Nz) if x0 is None else x0.copy()
        for _ in range(80):
            r, J = self.static_res_jac(x)
            if np.linalg.norm(r) < 1e-12:
                break
            dx = np.linalg.solve(J, -r)
            nrm = np.linalg.norm(dx)
            if nrm > 1.0:
                dx /= nrm
            x += dx
        r, J = self.static_res_jac(x)
        ev_x = eigh(J, eigvals_only=True)
        return x, (np.linalg.norm(r) < 1e-10 and ev_x[0] > 0), ev_x

    def solve_sphaleron(self, x_min, widths=None, amps=None):
        bh = self.pot.hop_dist
        if widths is None:
            g = self.pot.gamma
            w0 = max(0.35, 1.0 / np.sqrt(max(g, 1e-4)))
            widths = [w0, 0.35, 0.7, 1.4, 2.8, 5.6, 11.0]
        if amps is None:
            amps = [1.0, 1.2, 0.8] if self.pot.kind == "cubic" else [0.5 * bh, 0.7 * bh, 0.35 * bh, 0.9 * bh, 0.25 * bh]
        best = None
        E_min = self.energy_static(x_min)
        for w in widths:
            for amp in amps:
                x = x_min + amp * np.exp(-0.5 * (self.z / w) ** 2)
                for _ in range(80):
                    r, J = self.static_res_jac(x)
                    if np.linalg.norm(r) < 1e-12:
                        break
                    dx = np.linalg.solve(J, -r)
                    nrm = np.linalg.norm(dx)
                    if nrm > 1.0:
                        dx /= nrm
                    x += dx
                r, J = self.static_res_jac(x)
                if np.linalg.norm(r) < 1e-10 and np.max(x - x_min) > 1e-3:
                    ev_x = eigh(J, eigvals_only=True)
                    if ev_x[0] < -1e-9 and (self.Nz == 1 or ev_x[1] > 1e-9):
                        dE = self.energy_static(x) - E_min
                        if dE > 0 and (best is None or dE < best[0]):
                            best = (dE, x, ev_x)
        if best is None:
            return None, False, None
        return best[1], True, best[2]

    def static_spectrum(self, x):
        _, _, _, Vxx, Vyy, _ = self.pot.eval_all(x, np.zeros_like(x))
        Ax = -self.D2 + np.diag(Vxx)
        Ay = -self.D2 + np.diag(-Vyy)
        ev_y, Q_y = eigh(Ay)
        if np.min(ev_y) <= 0:
            return None, None, None, ev_y, eigh(Ax, eigvals_only=True)
        sy = np.sqrt(ev_y)
        Ay_h = (Q_y * sy) @ Q_y.T
        Ay_mh = (Q_y / sy) @ Q_y.T
        M = Ay_h @ Ax @ Ay_h
        M = 0.5 * (M + M.T)
        mu, Phi = eigh(M)
        ev_x = eigh(Ax, eigvals_only=True)
        psi_x = Ay_h @ Phi[:, 0]
        if mu[0] < 0:
            wb = np.sqrt(-mu[0])
            psi_y = -wb * (Ay_mh @ Phi[:, 0])
        else:
            psi_y = Ay_mh @ Phi[:, 0]
        s = np.max(np.abs(psi_x))
        if psi_x[np.argmax(np.abs(psi_x))] < 0:
            s = -s
        return mu, psi_x / s, psi_y / s, ev_y, ev_x

    def crossover_T0_with_mass_drag(self, x_sp, mu_m=0.0, alpha_d=0.0):
        """Exact bifurcation frequency nu_1 solving det M_1(nu_1) = 0, where
        M_1 = [[Ax + alpha_d*nu + mu_m*nu^2, -nu], [nu, Ay + alpha_d*nu + mu_m*nu^2]].
        Returns nu_1 (T_0 = nu_1 / (2 pi)).
        """
        _, _, _, Vxx, Vyy, _ = self.pot.eval_all(x_sp, np.zeros_like(x_sp))
        Ax = -self.D2 + np.diag(Vxx)
        Ay = -self.D2 + np.diag(-Vyy)

        def min_schur_ev(nu):
            if nu <= 0:
                return eigh(Ax, eigvals_only=True)[0]
            A1 = Ax + (alpha_d * nu + mu_m * nu**2) * np.eye(self.Nz)
            A2 = Ay + (alpha_d * nu + mu_m * nu**2) * np.eye(self.Nz)
            # A2 > 0 always since Ay > 0
            S = A1 + (nu**2) * np.linalg.inv(A2)
            S = 0.5 * (S + S.T)
            return eigh(S, eigvals_only=True)[0]

        mu, _, _, _, _ = self.static_spectrum(x_sp)
        w_mag = np.sqrt(-mu[0])
        lo = 0.0
        hi = max(w_mag * 1.5, 1e-3)
        while min_schur_ev(hi) < 0:
            hi *= 2.0
            if hi > 1e6:
                return np.nan
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if min_schur_ev(mid) < 0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def langer_affleck_log_rate(self, x_min, x_sp, beta_t, Lambda_Q, kmax_renorm=True):
        """Log of exact Langer-Affleck rate above T_0:
          Gamma_sp = (wb / (2 pi)) * prod_j sinh(beta_t w0_j / 2) / [sin(beta_t wb / 2) prod_{j>=1} sinh(beta_t ws_j / 2)] * exp(-Lambda_Q beta_t dE)
        If kmax_renorm=True, divides out exp(0.5*beta_t*sum(w0_j - ws_j)) (normal-ordered ZPE shift,
        removing UV-cutoff-dependent Debye-Waller shift already absorbed into bare V).
        """
        mu_m, _, _, _, _ = self.static_spectrum(x_min)
        mu_s, _, _, _, _ = self.static_spectrum(x_sp)
        w0 = np.sqrt(mu_m)
        wb = np.sqrt(-mu_s[0])
        ws = np.sqrt(mu_s[1:])
        dE = self.energy_static(x_sp) - self.energy_static(x_min)
        if beta_t * wb >= 2.0 * np.pi:
            return -np.inf, dE, wb
        # Numerically stable log sinh(x) = x - log(2) + log1p(-exp(-2x))
        def log_sinh(x):
            return x - np.log(2.0) + np.log1p(-np.exp(-2.0 * x))
        log_det_raw = np.sum(log_sinh(0.5 * beta_t * w0)) - np.sum(log_sinh(0.5 * beta_t * ws)) - np.log(np.sin(0.5 * beta_t * wb))
        # Note: w0 has Nz terms, ws has Nz-1 terms; the extra 0.5*beta_t*w0[0] matches the wb term!
        if kmax_renorm:
            zpe_shift = 0.5 * beta_t * (np.sum(w0) - np.sum(ws))
            log_pref = np.log(wb / (2.0 * np.pi)) + log_det_raw - zpe_shift
        else:
            log_pref = np.log(wb / (2.0 * np.pi)) + log_det_raw
        return log_pref - Lambda_Q * beta_t * dE, dE, wb

    def pack(self, x, y_int):
        """Interleaved by z-node: [x[0,:], y_int[0,:], x[1,:], y_int[1,:], ...]."""
        return np.hstack([x, y_int]).ravel()

    def unpack(self, vec, M):
        mat = vec.reshape(self.Nz, 2 * M)
        x = mat[:, :M + 1]
        y_int = mat[:, M + 1:]
        y = np.zeros((self.Nz, M + 1))
        y[:, 1:M] = y_int
        return x, y, y_int

    def bounce_res_jac_sparse(self, vec, Omega, tm, need_jac=True):
        M = tm["M"]
        Nz = self.Nz
        bs = 2 * M
        x, y, y_int = self.unpack(vec, M)
        _, Vx, Vy, Vxx, Vyy, Vxy = self.pot.eval_all(x, y)

        Dy_T = tm["Dy_to_x"].T
        Dx_T = tm["Dx_to_y"].T
        R1 = Omega * (y_int @ Dy_T) + self.D2 @ x - Vx + self.f
        R2 = Omega * (x @ Dx_T) + self.D2 @ y_int + Vy[:, 1:M]
        res = self.pack(R1, R2)
        if not need_jac:
            return res, None

        # Assemble strictly block-tridiagonal CSC matrix directly via COO indices!
        Dx = tm["Dx_to_y"]
        Dy = tm["Dy_to_x"]
        rows = []
        cols = []
        vals = []
        # Precompute local index grid for one diagonal block (bs x bs)
        rr, cc = np.meshgrid(np.arange(bs), np.arange(bs), indexing="ij")
        rr = rr.ravel()
        cc = cc.ravel()
        # Precompute off-diagonal diagonal indices
        d_idx = np.arange(bs)
        for i in range(Nz):
            off = i * bs
            B = np.zeros((bs, bs))
            dii = self.D2[i, i]
            # (1,1): dii*I - diag(Vxx)
            idx_x = np.arange(M + 1)
            B[idx_x, idx_x] = dii - Vxx[i, :]
            # (1,2): Omega*Dy - diag(Vxy[:, 1:M])
            B[:M + 1, M + 1:] = Omega * Dy
            idx_m = np.arange(1, M)
            B[idx_m, M + 1 + idx_m - 1] -= Vxy[i, 1:M]
            # (2,1): Omega*Dx + diag(Vxy[:, 1:M])
            B[M + 1:, :M + 1] = Omega * Dx
            B[M + 1 + idx_m - 1, idx_m] += Vxy[i, 1:M]
            # (2,2): dii*I + diag(Vyy[:, 1:M])
            idx_y = np.arange(M + 1, bs)
            B[idx_y, idx_y] = dii + Vyy[i, 1:M]
            rows.append(off + rr)
            cols.append(off + cc)
            vals.append(B.ravel())
            if i > 0:
                rows.append(off + d_idx)
                cols.append((i - 1) * bs + d_idx)
                vals.append(np.full(bs, self.D2[i, i - 1]))
            if i < Nz - 1:
                rows.append(off + d_idx)
                cols.append((i + 1) * bs + d_idx)
                vals.append(np.full(bs, self.D2[i, i + 1]))

        n = Nz * bs
        J = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        dR_dO = self.pack(y_int @ Dy_T, x @ Dx_T)
        return res, (J, dR_dO)

    def _solve_bordered(self, J, dRdO, tang, r, c):
        """Sherman-Morrison bordered sparse LU solve."""
        lu = splu(J)
        u1 = lu.solve(-r)
        u2 = lu.solve(-dRdO)
        denom = tang[-1] + np.dot(tang[:-1], u2)
        if abs(denom) < 1e-13:
            raise np.linalg.LinAlgError("Singular bordered solve")
        dO = (-c - np.dot(tang[:-1], u1)) / denom
        dv = u1 + u2 * dO
        return dv, dO

    def bounce_action_and_diag(self, vec, Omega, tm, x_min):
        M = tm["M"]
        x, y, y_int = self.unpack(vec, M)
        beta_t = 2.0 * np.pi / Omega
        T_t = 1.0 / beta_t
        V, _, _, _, _, _ = self.pot.eval_all(x, y)
        H_min = self.energy_static(x_min)
        # Vectorized energy H_k
        D2x = self.D2 @ x
        D2y = self.D2 @ y
        H_k = (-np.sum(x * D2x, axis=0) + np.sum(y * D2y, axis=0) + 2.0 * np.sum(V - self.f * x, axis=0)) * self.dz
        dxdth = x @ tm["Dx_to_y"].T
        W = 4.0 * self.dz * np.sum((y_int * dxdth) * tm["w_y"][None, :])
        H_avg = np.sum(H_k * tm["w_x"]) / np.pi
        S_B = W + beta_t * (H_avg - H_min)
        return dict(T_t=T_t, beta_t=beta_t, Omega=Omega, S_B=S_B, W=W,
                    E=H_avg, E_min=H_min, dE_H=H_avg - H_min, H_spread=float(np.max(H_k) - np.min(H_k)),
                    x_amp=float(np.max(np.abs(x[:, 0] - x[:, M]))),
                    x0_mid=float(x[0, 0] - x[0, M]),
                    y_max=float(np.max(np.abs(y))))

    def continue_bounce(self, x_min, x_sp, M=24, init_amp=0.05, ds=0.15, max_steps=160,
                        T_min_frac=0.10, max_amp=None, max_H_spread_frac=0.05, verbose=False,
                        save_vecs=False):
        mu, psi_x, psi_y, _, _ = self.static_spectrum(x_sp)
        if mu is None or mu[0] >= 0:
            raise RuntimeError("Sphaleron lacks single negative mode or Ay not positive definite")
        wb = float(np.sqrt(-mu[0]))
        T0 = wb / (2.0 * np.pi)
        E_sp = self.energy_static(x_sp)
        E_min = self.energy_static(x_min)
        dE_sp = E_sp - E_min
        if max_amp is None:
            max_amp = 2.5 * self.pot.hop_dist

        tm = build_tau_mats(M)
        x0 = x_sp[:, None] + init_amp * np.outer(psi_x, np.cos(tm["th_x"]))
        y0 = init_amp * np.outer(psi_y, np.sin(tm["th_y"]))
        vec0 = self.pack(x0, y0)
        vec_sp = self.pack(np.repeat(x_sp[:, None], M + 1, axis=1), np.zeros((self.Nz, M - 1)))

        e_vec = vec0 - vec_sp
        target_amp = np.linalg.norm(e_vec)
        e_vec /= target_amp

        vec = vec0.copy()
        Om = wb
        tang0 = np.concatenate([e_vec, [0.0]])
        for _ in range(30):
            r, (J, dRdO) = self.bounce_res_jac_sparse(vec, Om, tm)
            c = np.dot(e_vec, vec - vec_sp) - target_amp
            if np.linalg.norm(r) < 1e-10 and abs(c) < 1e-10:
                break
            dv, dO = self._solve_bordered(J, dRdO, tang0, r, c)
            step = np.concatenate([dv, [dO]])
            if np.linalg.norm(step) > 2.0:
                step *= 2.0 / np.linalg.norm(step)
            vec = vec + step[:-1]
            Om = Om + step[-1]
        if Om < 0:
            Om = -Om
            xt, _, yit = self.unpack(vec, M)
            vec = self.pack(xt, -yit)

        z_prev = np.concatenate([vec_sp, [wb]])
        z_curr = np.concatenate([vec, [Om]])
        tang = z_curr - z_prev
        tang /= np.linalg.norm(tang)
        order = "first-order" if Om > wb else "second-order"

        branch = []
        d0 = self.bounce_action_and_diag(vec, Om, tm, x_min)
        d0["S_th"] = d0["beta_t"] * dE_sp
        if save_vecs:
            d0["vec"] = vec.copy()
        branch.append(d0)
        if verbose:
            print(f"  [start] wb={wb:.5f}, T0={T0:.5e}, Om1/wb={Om/wb:.5f} ({order}), dE_sp={dE_sp:.5f}")

        # Scale initial ds sensibly with vector norm
        ds_cur = ds * max(1.0, 0.25 * np.sqrt(self.Nz * M / 200.0))
        ds_min = 1e-4 * max(1.0, 0.25 * np.sqrt(self.Nz * M / 200.0))
        ds_max = ds_cur * 5.0
        for step_idx in range(max_steps):
            z_pred = z_curr + ds_cur * tang
            if z_pred[-1] <= 0.02 * wb:
                ds_cur *= 0.5
                if ds_cur < ds_min:
                    break
                continue
            v = z_pred[:-1].copy()
            O = float(z_pred[-1])
            converged = False
            it_used = 0
            for it in range(16):
                it_used = it + 1
                r, (J, dRdO) = self.bounce_res_jac_sparse(v, O, tm)
                c = np.dot(tang[:-1], v - z_curr[:-1]) + tang[-1] * (O - z_curr[-1]) - ds_cur
                if np.linalg.norm(r) < 1e-9 and abs(c) < 1e-9:
                    converged = True
                    break
                try:
                    dv, dO = self._solve_bordered(J, dRdO, tang, r, c)
                except (np.linalg.LinAlgError, RuntimeError):
                    break
                step = np.concatenate([dv, [dO]])
                nrm = np.linalg.norm(step)
                if nrm > 3.0 * np.sqrt(max(1.0, self.Nz * M / 200.0)):
                    step *= (3.0 * np.sqrt(max(1.0, self.Nz * M / 200.0))) / nrm
                v = v + step[:-1]
                O = O + step[-1]
                if O <= 1e-5 or np.any(np.abs(v) > 30.0) or not np.isfinite(O):
                    break
            if not converged:
                ds_cur *= 0.5
                if ds_cur < ds_min:
                    if verbose:
                        print(f"  [stop step {step_idx}] failed to converge")
                    break
                continue

            z_new = np.concatenate([v, [O]])
            dz_vec = z_new - z_curr
            if np.dot(dz_vec, tang) < 0:
                ds_cur *= 0.5
                if ds_cur < ds_min:
                    break
                continue
            tang = dz_vec / np.linalg.norm(dz_vec)
            z_curr = z_new
            diag = self.bounce_action_and_diag(v, O, tm, x_min)
            diag["S_th"] = diag["beta_t"] * dE_sp
            if save_vecs:
                diag["vec"] = v.copy()
            branch.append(diag)
            if verbose and (step_idx % 5 == 0):
                print(f"  [{step_idx:3d}] T/T0={diag['T_t']/T0:6.4f} SB={diag['S_B']:8.4f} Sth={diag['S_th']:8.4f} "
                      f"E-Em={diag['dE_H']:7.4f} Hs={diag['H_spread']/max(dE_sp,1e-12):.1e} amp={diag['x_amp']:.3f} ym={diag['y_max']:.3f}")
            if it_used <= 4 and ds_cur < ds_max:
                ds_cur = min(ds_max, ds_cur * 1.4)
            elif it_used >= 9:
                ds_cur *= 0.7
            if diag["T_t"] / T0 < T_min_frac:
                break
            if diag["x_amp"] < 1e-3 and step_idx > 3:
                break
            if diag["x_amp"] > max_amp:
                break
            if diag["E"] < E_min - 1e-2 * max(dE_sp, 1e-6):
                break
            if diag["H_spread"] > max_H_spread_frac * max(dE_sp, 1e-6) and diag["T_t"] / T0 < 0.5:
                if verbose:
                    print(f"  [stop] H_spread/dE={diag['H_spread']/dE_sp:.2e}, refine M")
                break
        return dict(wb=wb, T0=T0, dE_sp=dE_sp, E_min=E_min, E_sp=E_sp, order=order, branch=branch)

    def bounce_fluctuation_prefactor(self, vec, Omega, M, x_min, M_eval=None):
        """Compute exact fluctuation determinant ratio and count negative/zero modes on an
        ODD uniform periodic Fourier grid (Nt = 2*M_eval + 1, eliminating the Nyquist mode!).

        Evaluates the exact Hessian H_B of S_E[x, u_y] at (x_B, i*y_B) using real-contour
        displacement variables (dx, du_y) where u_y = i*y, so d^2V/(dx du_y) = -i Vxy:
          H_B = [[ -D2_z + Vxx,       +i*D_tau - i*Vxy ],
                 [ -i*D_tau - i*Vxy,  -D2_z - Vyy      ]]
        Note: for Vxy=0, H_B is strictly Hermitian; for Vxy != 0 it is complex-symmetric
        after basis rotation and has an exact tau-translation zero mode (dx/dtau, i*dy/dtau).
        """
        tm = build_tau_mats(M)
        x_half, y_half, _ = self.unpack(vec, M)
        if M_eval is None:
            M_eval = M
        Nt = 2 * M_eval + 1  # ODD -> no Nyquist mode!
        # Reconstruct exact cosine/sine modal coefficients from M-grid
        ms_x = np.arange(M + 1)
        C_x = np.cos(np.outer(tm["th_x"], ms_x))
        cx = x_half @ np.linalg.inv(C_x).T  # (Nz, M+1)
        ms_y = np.arange(1, M)
        S_y = np.sin(np.outer(tm["th_y"], ms_y))
        sy = y_half[:, 1:M] @ np.linalg.inv(S_y).T  # (Nz, M-1)
        # Evaluate on uniform odd grid theta_j = 2*pi*j / Nt, j = 0..Nt-1
        th_f = 2.0 * np.pi * np.arange(Nt) / Nt
        x_full = cx @ np.cos(np.outer(ms_x, th_f))
        y_full = sy @ np.sin(np.outer(ms_y, th_f))

        # Exact Fourier first-derivative matrix on odd Nt grid (skew-symmetric, -Dt^2 = exact D2_fourier!)
        ks = np.fft.fftfreq(Nt, d=1.0 / Nt)  # 0, 1..M_eval, -M_eval..-1
        F = np.fft.fft(np.eye(Nt), axis=0)
        D_th = np.real(np.fft.ifft((1j * ks)[:, None] * F, axis=0))
        Dt = Omega * D_th

        _, _, _, Vxx, Vyy, Vxy = self.pot.eval_all(x_full, y_full)
        _, _, _, Vxx_m, Vyy_m, _ = self.pot.eval_all(np.repeat(x_min[:, None], Nt, axis=1), np.zeros((self.Nz, Nt)))

        n = self.Nz * Nt
        HB = np.zeros((2 * n, 2 * n), dtype=complex)
        Hm = np.zeros((2 * n, 2 * n), dtype=complex)
        for i in range(self.Nz):
            ix = slice(i * Nt, (i + 1) * Nt)
            iy = slice(n + i * Nt, n + (i + 1) * Nt)
            HB[ix, ix] = -self.D2[i, i] * np.eye(Nt) + np.diag(Vxx[i, :])
            HB[iy, iy] = -self.D2[i, i] * np.eye(Nt) - np.diag(Vyy[i, :])
            HB[ix, iy] = 1j * Dt - 1j * np.diag(Vxy[i, :])
            HB[iy, ix] = -1j * Dt - 1j * np.diag(Vxy[i, :])
            Hm[ix, ix] = -self.D2[i, i] * np.eye(Nt) + np.diag(Vxx_m[i, :])
            Hm[iy, iy] = -self.D2[i, i] * np.eye(Nt) - np.diag(Vyy_m[i, :])
            Hm[ix, iy] = 1j * Dt
            Hm[iy, ix] = -1j * Dt
            for j in (i - 1, i + 1):
                if 0 <= j < self.Nz:
                    jx = slice(j * Nt, (j + 1) * Nt)
                    jy = slice(n + j * Nt, n + (j + 1) * Nt)
                    HB[ix, jx] = -self.D2[i, j] * np.eye(Nt)
                    HB[iy, jy] = -self.D2[i, j] * np.eye(Nt)
                    Hm[ix, jx] = -self.D2[i, j] * np.eye(Nt)
                    Hm[iy, jy] = -self.D2[i, j] * np.eye(Nt)

        dxdt = (x_full @ Dt.T).ravel()
        dydt = (1j * (y_full @ Dt.T)).ravel()
        zm = np.concatenate([dxdt, dydt])
        zm_res = np.linalg.norm(HB @ zm) / max(np.linalg.norm(zm), 1e-15)

        ev_B = np.linalg.eigvals(HB)
        ev_m = np.linalg.eigvals(Hm)
        idx_zero = int(np.argmin(np.abs(ev_B)))
        zero_ev = ev_B[idx_zero]
        ev_Bp = np.delete(ev_B, idx_zero)
        n_neg = int(np.sum(np.real(ev_Bp) < -1e-7))
        log_det_ratio = float(np.sum(np.log(np.abs(ev_m))) - np.sum(np.log(np.abs(ev_Bp))))
        beta_t = 2.0 * np.pi / Omega
        dtau = beta_t / Nt
        zm_phys_sq = 2.0 * self.dz * dtau * float(np.sum(np.abs(zm) ** 2))
        # Also compute 1D-equivalent effective zero-mode norm int (dx/dtau)^2 dtau dz
        zm_x_sq = 2.0 * self.dz * dtau * float(np.sum(np.abs(dxdt) ** 2))
        # Wait: exact saddle-point integral check: trace shift sum(Vxx - Vxx_m + (-Vyy) - (-Vyy_m))
        dV_int = 2.0 * self.dz * dtau * float(np.sum((Vxx - Vxx_m) + (-Vyy + Vyy_m)))
        return dict(
            n_neg=n_neg, zero_ev=complex(zero_ev), zm_res=float(zm_res),
            log_det_ratio=log_det_ratio, zm_phys_sq=zm_phys_sq, zm_x_sq=zm_x_sq,
            dV_int=dV_int, min_neg_ev=float(np.min(np.real(ev_Bp))),
            smallest_abs_evs=np.sort(np.abs(ev_Bp))[:5].tolist(),
        )


def find_fc(z, dz, D2, pot, x_lim_frac=0.65):
    bh = pot.hop_dist
    xs = np.linspace(0, bh * 0.6, 600)
    # peak force for uniform-z (upper bound estimate)
    p_tmp = Potential(pot.kind, pot.gamma, np.array([0.0]), sigma_z=None, b_perp=pot.b_perp, c_gap=pot.c_gap, n_img=pot.n_img, y_rows=pot.y_rows)
    _, Vx, _, _, _, _ = p_tmp.eval_all(xs, np.zeros_like(xs))
    f_est = max(float(np.max(Vx)), 1e-6)
    lo, hi = 0.0, f_est * 1.6
    x_prev = np.zeros_like(z)
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        sys = VortexSystem(z, dz, D2, pot, mid)
        xm, ok, _ = sys.solve_min(x_prev)
        if ok and np.max(np.abs(xm)) < bh * x_lim_frac:
            lo = mid
            x_prev = xm
        else:
            hi = mid
    return lo


def crossover_summary(res):
    T0 = res["T0"]
    br = res["branch"]
    Ts = np.array([b["T_t"] for b in br])
    SB = np.array([b["S_B"] for b in br])
    Sth = np.array([b["S_th"] for b in br])
    diff = SB - Sth
    T_max = float(np.max(Ts))
    Tc = T0
    cross_type = "second-order"
    E_jump_frac = 0.0
    if np.any(diff > 1e-6 * max(Sth[0], 1e-9)) and np.any(diff < -1e-6 * max(Sth[0], 1e-9)):
        # A genuine first-order thermal-to-quantum crossover requires S_B = S_th at T_c > T_0.
        # A crossing with T_c <= T_0 on a multi-folded branch that bifurcated supercritically
        # below T_0 is superseded by the lower-action supercritical branch (S_B < S_th at T_c).
        best = None
        for i in range(len(diff) - 1):
            if diff[i] > 0 and diff[i + 1] <= 0:
                a = diff[i] / (diff[i] - diff[i + 1])
                Tc_cand = float(Ts[i] + a * (Ts[i + 1] - Ts[i]))
                if Tc_cand > T0 * (1.0 + 1e-9) and (best is None or Tc_cand > best[0]):
                    E_cross = br[i]["E"] + a * (br[i + 1]["E"] - br[i]["E"])
                    Ej = float((res["E_sp"] - E_cross) / max(res["dE_sp"], 1e-12))
                    best = (Tc_cand, Ej)
        if best is not None:
            Tc, E_jump_frac = best
            cross_type = "first-order"
    elif np.all(diff > 0) and res["order"] == "first-order":
        cross_type = "first-order (incomplete)"
    return dict(
        T0=T0, Tc=Tc, T_max=T_max, Tc_over_T0=Tc / T0, Tmax_over_T0=T_max / T0,
        cross_type=cross_type, E_jump_frac=E_jump_frac,
        S_B_minT=float(SB[-1]), S_th_T0=float(res["dE_sp"] / T0),
        min_T_over_T0=float(Ts[-1] / T0),
        max_Hs_frac=float(max(b["H_spread"] for b in br) / max(res["dE_sp"], 1e-12)),
    )
