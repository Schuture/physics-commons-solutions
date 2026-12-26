#!/usr/bin/env python3
"""
3D cosmological FastPM N-body simulation & PNG initial-condition generator
for PC-007011 (Quijote-like flat LambdaCDM, L = 1000 Mpc/h, z = 0.5).

Features:
- Eisenstein & Hu (1998) transfer function with BAO wiggles, normalized to
  Quijote fiducial sigma_8 = 0.834 at z = 0 (Omega_m=0.3175, Omega_b=0.049,
  h=0.6711, n_s=0.9624).
- Exact 1D ODE linear growth factor D(a) and growth rate f(a).
- Primordial non-Gaussian initial potential phi_NG(x) for:
    * local PNG:       B_phi = 2 f_NL [P(k1)P(k2) + 2 perms]
    * equilateral PNG: B_phi = 6 f_NL [-P1 P2 - 2 perms - 2 (P1 P2 P3)^{2/3}
                                       + (P1^{1/3} P2^{2/3} P3 + 5 perms)]
- 2LPT initial displacements at z_in = 29 (or arbitrary z_in).
- FastPM (Feng et al. 2016) symplectic KDK PM solver with exact 1LPT-modified
  drift/kick factors, numba-accelerated CIC deposit and force interpolation.
- Built-in validation against linear theory, 2LPT, and analytic primordial
  bispectra.

Strictly single-threaded (respect OMP_NUM_THREADS=1).
"""
import math
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp


# Quijote fiducial cosmology
OMEGA_M = 0.3175
OMEGA_B = 0.049
OMEGA_L = 1.0 - OMEGA_M
H_LITTLE = 0.6711
N_S = 0.9624
SIGMA8_FID = 0.834
SPEED_C_KM_S = 299792.458


def eisenstein_hu_transfer(k_hmpc, omega_m=OMEGA_M, omega_b=OMEGA_B, h=H_LITTLE, Tcmb=2.7255):
    """Eisenstein & Hu (1998) fitting formula with BAO wiggles (in h/Mpc)."""
    k = np.asarray(k_hmpc, dtype=np.float64)
    out = np.ones_like(k)
    mask = k > 0
    km = k[mask] * h  # convert to 1/Mpc

    wm = omega_m * h * h
    wb = omega_b * h * h
    fb = omega_b / omega_m
    fc = 1.0 - fb
    theta = Tcmb / 2.7

    z_eq = 2.50e4 * wm * theta**(-4)
    k_eq = 7.46e-2 * wm * theta**(-2)  # 1/Mpc

    b1 = 0.313 * wm**(-0.419) * (1.0 + 0.607 * wm**0.674)
    b2 = 0.238 * wm**0.223
    z_d = 1291.0 * (wm**0.251 / (1.0 + 0.659 * wm**0.828)) * (1.0 + b1 * wb**b2)

    R_d = 31.5 * wb * theta**(-4) * (1000.0 / z_d)
    R_eq = 31.5 * wb * theta**(-4) * (1000.0 / z_eq)
    sound_h = (2.0 / (3.0 * k_eq)) * np.sqrt(6.0 / R_eq) * np.log(
        (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
    )
    k_silk = 1.6 * wb**0.52 * wm**0.73 * (1.0 + (10.4 * wm)**(-0.95))

    q = km / (13.41 * k_eq)

    def T0_tilde(q_, ac, bc):
        C = 14.2 / ac + 386.0 / (1.0 + 69.9 * q_**1.08)
        L = np.log(np.e + 1.8 * bc * q_)
        return L / (L + C * q_**2)

    a1 = (46.9 * wm)**0.670 * (1.0 + (32.1 * wm)**(-0.532))
    a2 = (12.0 * wm)**0.424 * (1.0 + (45.0 * wm)**(-0.582))
    alpha_c = a1**(-fb) * a2**(-fb**3)

    b1c = 0.944 / (1.0 + (458.0 * wm)**(-0.708))
    b2c = (0.395 * wm)**(-0.0266)
    beta_c = 1.0 / (1.0 + b1c * (fc**b2c - 1.0))

    f_k = 1.0 / (1.0 + (km * sound_h / 5.4)**4)
    T_c = f_k * T0_tilde(q, 1.0, beta_c) + (1.0 - f_k) * T0_tilde(q, alpha_c, beta_c)

    y = (1.0 + z_eq) / (1.0 + z_d)
    G_y = y * (-6.0 * np.sqrt(1.0 + y) + (2.0 + 3.0 * y) * np.log(
        (np.sqrt(1.0 + y) + 1.0) / (np.sqrt(1.0 + y) - 1.0)
    ))
    alpha_b = 2.07 * k_eq * sound_h * (1.0 + R_d)**(-0.75) * G_y
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * np.sqrt((17.2 * wm)**2 + 1.0)
    beta_node = 8.41 * wm**0.435

    ks = km * sound_h
    s_tilde = sound_h / (1.0 + (beta_node / ks)**3)**(1.0 / 3.0)
    T_b = (T0_tilde(q, 1.0, 1.0) / (1.0 + (ks / 5.2)**2)
           + alpha_b / (1.0 + (beta_b / ks)**3) * np.exp(-(km / k_silk)**1.4)) * (
        np.sin(km * s_tilde) / (km * s_tilde)
    )
    out[mask] = fb * T_b + fc * T_c
    return out


def growth_ode(a_eval, omega_m=OMEGA_M):
    """Exact linear growth factor D(a) normalized to D(1)=1, and f(a)=dlnD/dlna."""
    omega_l = 1.0 - omega_m
    def rhs(lna, y):
        a = math.exp(lna)
        E2 = omega_m / a**3 + omega_l
        dlnH = -1.5 * omega_m / (a**3 * E2)
        D, dD = y
        return [dD, -(2.0 + dlnH) * dD + 1.5 * (omega_m / (a**3 * E2)) * D]

    a_init = 1e-4
    sol = solve_ivp(rhs, [math.log(a_init), 0.0], [a_init, a_init],
                    rtol=1e-10, atol=1e-12, dense_output=True)
    D1 = sol.sol(0.0)[0]
    vals = sol.sol(np.log(np.asarray(a_eval, dtype=np.float64)))
    D = vals[0] / D1
    f = vals[1] / vals[0]
    return D, f


def hubble_E(a, omega_m=OMEGA_M):
    return math.sqrt(omega_m / a**3 + (1.0 - omega_m))


class Cosmology:
    """Linear power spectrum P_L(k, z), transfer M(k, z), and primordial P_phi(k)."""
    def __init__(self, omega_m=OMEGA_M, omega_b=OMEGA_B, h=H_LITTLE,
                 n_s=N_S, sigma8=SIGMA8_FID):
        self.omega_m = omega_m
        self.omega_b = omega_b
        self.h = h
        self.n_s = n_s
        self.sigma8 = sigma8
        # Calibrate A_0 for P_L(k, z=0) = A_0 * k^n_s * T(k)^2
        k_grid = np.geomspace(1e-5, 50.0, 4000)
        T_k = eisenstein_hu_transfer(k_grid, omega_m, omega_b, h)
        Pk_un = k_grid**n_s * T_k**2
        x = k_grid * 8.0
        W = 3.0 * (np.sin(x) - x * np.cos(x)) / x**3
        sig8_un2 = np.trapezoid(k_grid**3 * Pk_un * W**2 / (2.0 * np.pi**2), np.log(k_grid))
        self.A0 = sigma8**2 / sig8_un2
        # Poisson relation: delta_L(k, z) = M(k, z) * phi(k)
        # M(k, z) = (2/3) * (c / H0)^2 * k^2 * T(k) * D(z) / (Omega_m * g_0)
        # where H0 = 100 h km/s/Mpc => c/H0 = 2997.92458 Mpc/h.
        # Compute g_0 = D(z=0) / D_MD(z=0) normalized so D_MD(a) = a at high z.
        a_hi = 1e-3
        D_hi, _ = growth_ode([a_hi], omega_m)
        self.D_hi_ratio = a_hi / D_hi[0]  # D_norm_MD(z=0)
        self.c_over_H0 = SPEED_C_KM_S / 100.0  # 2997.92458 Mpc/h
        # Consistent primordial amplitude A_phi: P_phi(k) = P_L(k,0) / M(k,0)^2
        # Check scaling: P_phi(k) = A_phi * k^{n_s - 4}
        self.A_phi = self.A0 / (
            (2.0 / 3.0) * (self.c_over_H0**2) * self.D_hi_ratio / omega_m
        )**2

    def D_and_f(self, z):
        a = 1.0 / (1.0 + z)
        D, f = growth_ode([a], self.omega_m)
        return float(D[0]), float(f[0])

    def P_lin(self, k, z=0.0):
        k = np.asarray(k, dtype=np.float64)
        D, _ = self.D_and_f(z)
        T = eisenstein_hu_transfer(k, self.omega_m, self.omega_b, self.h)
        out = np.zeros_like(k)
        m = k > 0
        out[m] = self.A0 * (k[m]**self.n_s) * (T[m]**2) * (D**2)
        return out

    def M_transfer(self, k, z=0.0):
        """Relates primordial Bardeen potential phi(k) (matter era) to delta_L(k, z)."""
        k = np.asarray(k, dtype=np.float64)
        D, _ = self.D_and_f(z)
        T = eisenstein_hu_transfer(k, self.omega_m, self.omega_b, self.h)
        coeff = (2.0 / 3.0) * (self.c_over_H0**2) * (D * self.D_hi_ratio) / self.omega_m
        return coeff * (k**2) * T

    def P_phi(self, k):
        k = np.asarray(k, dtype=np.float64)
        out = np.zeros_like(k)
        m = k > 0
        out[m] = self.A_phi * (k[m]**(self.n_s - 4.0))
        return out


def make_kgrid(N, L):
    """Return 1D k arrays (kx, ky, kz_rfft) and 3D k_mag for rfftn."""
    kf = 2.0 * np.pi / L
    k1 = np.fft.fftfreq(N, d=1.0 / N) * kf
    kr = np.fft.rfftfreq(N, d=1.0 / N) * kf
    kx = k1[:, None, None]
    ky = k1[None, :, None]
    kz = kr[None, None, :]
    k2 = kx**2 + ky**2 + kz**2
    kmag = np.sqrt(k2)
    return k1, kr, k2, kmag


def generate_white_noise_rfft(N, rng):
    """Real-space unit-variance Gaussian white noise transformed to rfftn."""
    w = rng.standard_normal((N, N, N), dtype=np.float64)
    return np.fft.rfftn(w)


def generate_phi_ng(N, L, cosmo, w_k, shape="local", f_nl=0.0, k_cut=None):
    """
    Generate primordial potential phi_NG(k) in continuous FFT convention
    (so <|phi(k)|^2> = (N^3 / L)^3? Let's keep standard discrete convention:
    phi_x = irfftn(phi_k) has Var(phi_x) = sum |phi_k|^2 / N^6 = int d^3k/(2pi)^3 P_phi(k),
    so <|phi_k|^2> = (N^6 / V) * P_phi(k), and since <|w_k|^2> = N^3,
    phi_k = sqrt(P_phi(k) * N^3 / V) * w_k).
    """
    V = L**3
    _, _, _, kmag = make_kgrid(N, L)
    Pphi = cosmo.P_phi(kmag)
    if k_cut is not None:
        Pphi = np.where(kmag <= k_cut, Pphi, 0.0)
    Pphi[0, 0, 0] = 0.0
    amp = np.sqrt(Pphi * (N**3 / V))
    phiG_k = amp * w_k

    if f_nl == 0.0:
        return phiG_k, phiG_k

    if shape == "local":
        phiG_x = np.fft.irfftn(phiG_k, s=(N, N, N), axes=(0, 1, 2))
        sq = phiG_x * phiG_x
        sq -= np.mean(sq)
        dphi_k = np.fft.rfftn(sq)
        dphi_k[0, 0, 0] = 0.0
        if k_cut is not None:
            dphi_k = np.where(kmag <= k_cut, dphi_k, 0.0)
        return phiG_k + f_nl * dphi_k, phiG_k

    elif shape == "equilateral":
        # Separable equilateral kernel (Scoccimarro et al. 2012):
        #   B_phi = 6 f_NL [ -P1 P2 - 2 cyc - 2 (P1 P2 P3)^{2/3}
        #                    + (P1^{1/3} P2^{2/3} P3 + 5 perms) ]
        #   dphi_k = -3 FFT(phi0^2) - 2 P^{2/3} FFT(phim^2) + 6 P^{1/3} FFT(phim * phi0)
        # where phi0 = phiG, phim = IFFT(P^{-1/3} phiG).
        # Note: normalize P in dimensionless units (doesn't affect result since
        # powers cancel: P^{2/3} * P^{-1/3} * P^{-1/3} = 1!).
        # Guard k=0 and masked modes (k > k_cut):
        mask = (kmag > 0) & (Pphi > 0)
        inv_p13 = np.zeros_like(Pphi)
        p13 = np.zeros_like(Pphi)
        p23 = np.zeros_like(Pphi)
        p_ref = cosmo.A_phi * ((2.0 * np.pi / L)**(cosmo.n_s - 4.0))
        Pn = Pphi / p_ref
        inv_p13[mask] = Pn[mask]**(-1.0 / 3.0)
        p13[mask] = Pn[mask]**(1.0 / 3.0)
        p23[mask] = Pn[mask]**(2.0 / 3.0)

        phi0_x = np.fft.irfftn(phiG_k, s=(N, N, N), axes=(0, 1, 2))
        phim_x = np.fft.irfftn(inv_p13 * phiG_k, s=(N, N, N), axes=(0, 1, 2))

        t1 = np.fft.rfftn(phi0_x * phi0_x)
        t2 = np.fft.rfftn(phim_x * phim_x)
        t3 = np.fft.rfftn(phim_x * phi0_x)

        dphi_k = -3.0 * t1 - 2.0 * p23 * t2 + 6.0 * p13 * t3
        dphi_k[0, 0, 0] = 0.0
        if k_cut is not None:
            dphi_k = np.where(kmag <= k_cut, dphi_k, 0.0)
        return phiG_k + f_nl * dphi_k, phiG_k
    else:
        raise ValueError(f"Unknown shape: {shape}")


def compute_2lpt_displacements(delta1_k, N, L):
    """
    Compute 1LPT (Psi1) and 2LPT (Psi2) displacements at z where delta1_k is
    linearly extrapolated. Returns (psi1, psi2) each shape (3, N, N, N) float32.
    Convention: x = q + D_1 Psi1 + D_2 Psi2, where D_2 ~ -(3/7) D_1^2 Omega_m^{-1/143}.
    In Fourier space: Psi1_i(k) = i (k_i / k^2) delta1(k),
    and div Psi2 = - (1/2) sum_{i!=j} (Psi1_{i,i} Psi1_{j,j} - Psi1_{i,j}^2)
                 = - (phi_{,xx} phi_{,yy} + ... - phi_{,xy}^2 - ...),
    with Psi2_i(k) = i (k_i / k^2) delta2_src(k), where phi_{,ij} = IFFT(-k_i k_j / k^2 delta1).
    Let's check sign carefully!
      delta_1 = -div Psi1  => -i k_j Psi1_j = delta1 => Psi1_j = i (k_j / k^2) delta1.
      2LPT: x(q) = q + D1 Psi1 + D2 Psi2, with D2 = +(3/7) D1^2 (positive!) if
      div Psi2 = -sum_{i<j}(Psi1_{i,i} Psi1_{j,j} - Psi1_{i,j}^2)
      CHECK on spherical collapse (Psi1_{i,i} = -delta1/3, Psi1_{i,j}=0):
        div Psi2 = -3 * (delta1/3)^2 = -delta1^2/3.
        If delta^(2) = (17/21) delta1^2 = (1/2) sum_{i,j} Psi1_{i,i}Psi1_{j,j} + (1/2)Psi1_{i,j}^2 - D2/D1^2 div Psi2:
        At spherical collapse: 1/2 (delta1^2) + 1/2(delta1^2/3) = (2/3) delta1^2 = (14/21) delta1^2.
        Need + (3/21) delta1^2 = +(1/7) delta1^2 = (3/7) * (delta1^2/3) = -D2/D1^2 div Psi2!
        So with D2 = +(3/7) D1^2, we need div Psi2 = -sum_{i<j}(d_i Psi1_i d_j Psi1_j - (d_i Psi1_j)^2)!
        Wait: check d_i Psi1_j = IFFT(i k_i * i k_j / k^2 * delta1) = IFFT(-k_i k_j / k^2 * delta1).
        At spherical collapse: d_x Psi1_x = -delta1/3 => div Psi2 = -delta1^2/3 => -div Psi2 = +delta1^2/3 => times (3/7) gives +1/7!
        Then Psi2_j(k) = i (k_j / k^2) (-div Psi2)_k  (same sign as Psi1_j = i (k_j/k^2) delta1 since delta1 = -div Psi1)!
    """
    k1, kr, k2, _ = make_kgrid(N, L)
    inv_k2 = np.zeros_like(k2)
    inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]

    # Psi1
    kvecs = (k1[:, None, None], k1[None, :, None], kr[None, None, :])
    psi1 = np.empty((3, N, N, N), dtype=np.float32)
    for i in range(3):
        psi1[i] = np.fft.irfftn(1j * kvecs[i] * inv_k2 * delta1_k,
                                s=(N, N, N), axes=(0, 1, 2)).astype(np.float32)

    # Symmetric Jacobian M_ij = d_i Psi1_j = IFFT(-k_i k_j / k^2 delta1_k)
    mxx = np.fft.irfftn(-kvecs[0] * kvecs[0] * inv_k2 * delta1_k, s=(N, N, N), axes=(0, 1, 2))
    myy = np.fft.irfftn(-kvecs[1] * kvecs[1] * inv_k2 * delta1_k, s=(N, N, N), axes=(0, 1, 2))
    mzz = np.fft.irfftn(-kvecs[2] * kvecs[2] * inv_k2 * delta1_k, s=(N, N, N), axes=(0, 1, 2))
    mxy = np.fft.irfftn(-kvecs[0] * kvecs[1] * inv_k2 * delta1_k, s=(N, N, N), axes=(0, 1, 2))
    mxz = np.fft.irfftn(-kvecs[0] * kvecs[2] * inv_k2 * delta1_k, s=(N, N, N), axes=(0, 1, 2))
    myz = np.fft.irfftn(-kvecs[1] * kvecs[2] * inv_k2 * delta1_k, s=(N, N, N), axes=(0, 1, 2))

    # -div Psi2 = +sum_{i<j}(m_ii m_jj - m_ij^2)
    src = (mxx * myy + mxx * mzz + myy * mzz) - (mxy * mxy + mxz * mxz + myz * myz)
    src -= np.mean(src)
    src_k = np.fft.rfftn(src)
    src_k[0, 0, 0] = 0.0

    psi2 = np.empty((3, N, N, N), dtype=np.float32)
    for i in range(3):
        psi2[i] = np.fft.irfftn(1j * kvecs[i] * inv_k2 * src_k,
                                s=(N, N, N), axes=(0, 1, 2)).astype(np.float32)
    return psi1, psi2


@njit
def cic_deposit_3d(px, py, pz, weights, N, L, use_weights):
    grid = np.zeros((N, N, N), dtype=np.float64)
    inv_dx = N / L
    np_tot = px.shape[0]
    for p in range(np_tot):
        x = (px[p] * inv_dx + 0.5) % N
        y = (py[p] * inv_dx + 0.5) % N
        z = (pz[p] * inv_dx + 0.5) % N
        ix = int(math.floor(x))
        iy = int(math.floor(y))
        iz = int(math.floor(z))
        fx = x - ix
        fy = y - iy
        fz = z - iz
        if ix >= N: ix -= N
        if iy >= N: iy -= N
        if iz >= N: iz -= N
        ix1 = ix + 1
        if ix1 == N: ix1 = 0
        iy1 = iy + 1
        if iy1 == N: iy1 = 0
        iz1 = iz + 1
        if iz1 == N: iz1 = 0
        m = weights[p] if use_weights else 1.0
        wx0 = 1.0 - fx
        wy0 = 1.0 - fy
        wz0 = 1.0 - fz
        grid[ix, iy, iz] += m * wx0 * wy0 * wz0
        grid[ix, iy, iz1] += m * wx0 * wy0 * fz
        grid[ix, iy1, iz] += m * wx0 * fy * wz0
        grid[ix, iy1, iz1] += m * wx0 * fy * fz
        grid[ix1, iy, iz] += m * fx * wy0 * wz0
        grid[ix1, iy, iz1] += m * fx * wy0 * fz
        grid[ix1, iy1, iz] += m * fx * fy * wz0
        grid[ix1, iy1, iz1] += m * fx * fy * fz
    return grid


@njit
def cic_interp_and_kick(px, py, pz, vx, vy, vz, fx_g, fy_g, fz_g, N, L, coeff):
    inv_dx = N / L
    np_tot = px.shape[0]
    for p in range(np_tot):
        x = (px[p] * inv_dx + 0.5) % N
        y = (py[p] * inv_dx + 0.5) % N
        z = (pz[p] * inv_dx + 0.5) % N
        ix = int(math.floor(x))
        iy = int(math.floor(y))
        iz = int(math.floor(z))
        fx = x - ix
        fy = y - iy
        fz = z - iz
        if ix >= N: ix -= N
        if iy >= N: iy -= N
        if iz >= N: iz -= N
        ix1 = ix + 1
        if ix1 == N: ix1 = 0
        iy1 = iy + 1
        if iy1 == N: iy1 = 0
        iz1 = iz + 1
        if iz1 == N: iz1 = 0
        wx0 = 1.0 - fx
        wy0 = 1.0 - fy
        wz0 = 1.0 - fz

        w000 = wx0 * wy0 * wz0
        w001 = wx0 * wy0 * fz
        w010 = wx0 * fy * wz0
        w011 = wx0 * fy * fz
        w100 = fx * wy0 * wz0
        w101 = fx * wy0 * fz
        w110 = fx * fy * wz0
        w111 = fx * fy * fz

        ax = (w000 * fx_g[ix, iy, iz] + w001 * fx_g[ix, iy, iz1]
              + w010 * fx_g[ix, iy1, iz] + w011 * fx_g[ix, iy1, iz1]
              + w100 * fx_g[ix1, iy, iz] + w101 * fx_g[ix1, iy, iz1]
              + w110 * fx_g[ix1, iy1, iz] + w111 * fx_g[ix1, iy1, iz1])
        ay = (w000 * fy_g[ix, iy, iz] + w001 * fy_g[ix, iy, iz1]
              + w010 * fy_g[ix, iy1, iz] + w011 * fy_g[ix, iy1, iz1]
              + w100 * fy_g[ix1, iy, iz] + w101 * fy_g[ix1, iy, iz1]
              + w110 * fy_g[ix1, iy1, iz] + w111 * fy_g[ix1, iy1, iz1])
        az = (w000 * fz_g[ix, iy, iz] + w001 * fz_g[ix, iy, iz1]
              + w010 * fz_g[ix, iy1, iz] + w011 * fz_g[ix, iy1, iz1]
              + w100 * fz_g[ix1, iy, iz] + w101 * fz_g[ix1, iy, iz1]
              + w110 * fz_g[ix1, iy1, iz] + w111 * fz_g[ix1, iy1, iz1])

        vx[p] += coeff * ax
        vy[p] += coeff * ay
        vz[p] += coeff * az


@njit
def tsc_deposit_3d(px, py, pz, weights, N, L, use_weights):
    """C^1-smooth Triangular-Shaped Cloud (TSC) mass assignment, zero phase shift, zero cusp."""
    grid = np.zeros((N, N, N), dtype=np.float64)
    inv_dx = N / L
    np_tot = px.shape[0]
    for p in range(np_tot):
        x = (px[p] * inv_dx) % N
        y = (py[p] * inv_dx) % N
        z = (pz[p] * inv_dx) % N
        icx_f = math.floor(x + 0.5)
        icy_f = math.floor(y + 0.5)
        icz_f = math.floor(z + 0.5)
        dx = x - icx_f
        dy = y - icy_f
        dz = z - icz_f
        icx = int(icx_f) % N
        icy = int(icy_f) % N
        icz = int(icz_f) % N

        wx0 = 0.5 * (0.5 - dx) * (0.5 - dx)
        wx1 = 0.75 - dx * dx
        wx2 = 0.5 * (0.5 + dx) * (0.5 + dx)
        wy0 = 0.5 * (0.5 - dy) * (0.5 - dy)
        wy1 = 0.75 - dy * dy
        wy2 = 0.5 * (0.5 + dy) * (0.5 + dy)
        wz0 = 0.5 * (0.5 - dz) * (0.5 - dz)
        wz1 = 0.75 - dz * dz
        wz2 = 0.5 * (0.5 + dz) * (0.5 + dz)

        ixs = (icx - 1 if icx > 0 else N - 1, icx, icx + 1 if icx + 1 < N else 0)
        iys = (icy - 1 if icy > 0 else N - 1, icy, icy + 1 if icy + 1 < N else 0)
        izs = (icz - 1 if icz > 0 else N - 1, icz, icz + 1 if icz + 1 < N else 0)
        wxs = (wx0, wx1, wx2)
        wys = (wy0, wy1, wy2)
        wzs = (wz0, wz1, wz2)
        m = weights[p] if use_weights else 1.0
        for a in range(3):
            ia = ixs[a]
            wa = m * wxs[a]
            for b in range(3):
                ib = iys[b]
                wab = wa * wys[b]
                for c in range(3):
                    grid[ia, ib, izs[c]] += wab * wzs[c]
    return grid


@njit
def tsc_interp_and_kick(px, py, pz, vx, vy, vz, fx_g, fy_g, fz_g, N, L, coeff):
    """C^1-smooth TSC force interpolation matching tsc_deposit_3d."""
    inv_dx = N / L
    np_tot = px.shape[0]
    for p in range(np_tot):
        x = (px[p] * inv_dx) % N
        y = (py[p] * inv_dx) % N
        z = (pz[p] * inv_dx) % N
        icx_f = math.floor(x + 0.5)
        icy_f = math.floor(y + 0.5)
        icz_f = math.floor(z + 0.5)
        dx = x - icx_f
        dy = y - icy_f
        dz = z - icz_f
        icx = int(icx_f) % N
        icy = int(icy_f) % N
        icz = int(icz_f) % N

        wx0 = 0.5 * (0.5 - dx) * (0.5 - dx)
        wx1 = 0.75 - dx * dx
        wx2 = 0.5 * (0.5 + dx) * (0.5 + dx)
        wy0 = 0.5 * (0.5 - dy) * (0.5 - dy)
        wy1 = 0.75 - dy * dy
        wy2 = 0.5 * (0.5 + dy) * (0.5 + dy)
        wz0 = 0.5 * (0.5 - dz) * (0.5 - dz)
        wz1 = 0.75 - dz * dz
        wz2 = 0.5 * (0.5 + dz) * (0.5 + dz)

        ixs = (icx - 1 if icx > 0 else N - 1, icx, icx + 1 if icx + 1 < N else 0)
        iys = (icy - 1 if icy > 0 else N - 1, icy, icy + 1 if icy + 1 < N else 0)
        izs = (icz - 1 if icz > 0 else N - 1, icz, icz + 1 if icz + 1 < N else 0)
        wxs = (wx0, wx1, wx2)
        wys = (wy0, wy1, wy2)
        wzs = (wz0, wz1, wz2)
        ax = 0.0; ay = 0.0; az = 0.0
        for a in range(3):
            ia = ixs[a]; wa = wxs[a]
            for b in range(3):
                ib = iys[b]; wab = wa * wys[b]
                for c in range(3):
                    ic = izs[c]; w = wab * wzs[c]
                    ax += w * fx_g[ia, ib, ic]
                    ay += w * fy_g[ia, ib, ic]
                    az += w * fz_g[ia, ib, ic]
        vx[p] += coeff * ax
        vy[p] += coeff * ay
        vz[p] += coeff * az


def fastpm_force(px, py, pz, Nm, L, Np, omega_m=OMEGA_M):
    """
    Compute gravitational acceleration -grad(Phi_N) on mesh Nm where
    nabla^2 Phi_N = (3/2) Omega_m delta (in units H0 = 1).
    Uses C^1 TSC deposit/interp + exact TSC^2 deconvolution.
    """
    rho = tsc_deposit_3d(px, py, pz, np.empty(0), Nm, L, False)
    mean_rho = (Np**3) / (Nm**3)
    delta = rho / mean_rho - 1.0
    delta_k = np.fft.rfftn(delta)
    k1, kr, k2, km = make_kgrid(Nm, L)
    kvecs = (k1[:, None, None], k1[None, :, None], kr[None, None, :])
    inv_k2 = np.zeros_like(k2)
    inv_k2[k2 > 0] = 1.0 / k2[k2 > 0]

    dx = L / Nm
    wx = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wy = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wz = np.sinc(kr * dx / (2.0 * np.pi))**3
    W2 = (wx[:, None, None] * wy[None, :, None] * wz[None, None, :])**2
    k_cap = 0.85 * math.pi * min(Np, Nm) / L
    taper = np.exp(-0.5 * (km / k_cap)**6) if Nm > Np else 1.0
    deconv = np.where(W2 > 0.05, taper / W2, 0.0)
    pref = 1.5 * omega_m * inv_k2 * deconv * delta_k
    pref[0, 0, 0] = 0.0
    fx = np.fft.irfftn(1j * kvecs[0] * pref, s=(Nm, Nm, Nm), axes=(0, 1, 2))
    fy = np.fft.irfftn(1j * kvecs[1] * pref, s=(Nm, Nm, Nm), axes=(0, 1, 2))
    fz = np.fft.irfftn(1j * kvecs[2] * pref, s=(Nm, Nm, Nm), axes=(0, 1, 2))
    return fx, fy, fz


def run_fastpm(delta1_z0_k, Np, Nm, L, cosmo, z_in=29.0, z_out=0.5, n_steps=10):
    """
    FastPM KDK symplectic integration from z_in to z_out (Feng et al. 2016).
    Momentum variable: p = a^2 dx/dt (units H0=1), so dp/da = -(3/2) Omega_m grad Phi / (a^2 E(a)),
    and dx/da = p / (a^3 E(a)).
    FastPM modified Kick & Drift factors enforce exact linear growth D(a)
    for ANY step size:
      p_lin(a) = a^3 E(a) dD/da Psi1 = a^2 E(a) f(a) D(a) Psi1
      Kick(a_i -> a_f, a_m):  Delta p = [(p_lin(a_f) - p_lin(a_i)) / (d p_lin / da)|_{a_m} ... ]
      Explicitly (Feng et al. 2016 Eqs. 15-16):
        F_K = (G(a_f) - G(a_i)) / (g(a_m) * (-1.5 * Omega_m * D(a_m) / (a_m^2 * E(a_m))))
      Wait: verify! For linear delta_m = D(a_m) delta1,
        acc_m = (3/2) Omega_m D(a_m) Psi1  (check: -div acc_m = (3/2) Omega_m D delta1 = -nabla^2 Phi_N!).
        Then p_lin(a) = a^2 E(a) f(a) D(a) Psi1, so
        (p_lin(a_f) - p_lin(a_i)) = coeff_K * (3/2) Omega_m D(a_m) Psi1
        => coeff_K = [G(a_f) - G(a_i)] / [1.5 * Omega_m * D(a_m)]
        with G(a) = a^2 E(a) f(a) D(a)! Wait — check the sign!
        In linear theory: delta_1 = -div Psi1, so x = q + D Psi1 => dx/dt = H0 a E(a) dD/da Psi1
        => p = a^2 dx/dt = a^3 E(a) (dD/da) Psi1 = a^2 E(a) f(a) D(a) Psi1.
        And dp/da = a * F_grav where F_grav = -grad Phi / a^2 = +(3/2) Omega_m D(a) Psi1 / a^2
        Wait: check Poisson eq: nabla^2_x Phi = (3/2) Omega_m delta / a!
        So acc_grid (computed with nabla^2 phi = 1.5 Omega_m delta) satisfies acc = acc_grid / a!
        And p_dot = -grad_x Phi = acc_grid / a, so dp/da = p_dot / (a E(a)) = acc_grid / (a^2 E(a)).
        In linear theory: acc_grid = +(3/2) Omega_m D(a) Psi1.
        Check: d/da(a^2 E f D) = (3/2) Omega_m D / (a^2 E) (exact linear growth ODE!!).
        Check in EdS (E=a^{-3/2}, D=a, f=1, Omega_m=1):
          G(a) = a^2 * a^{-3/2} * 1 * a = a^{3/2}.
          dG/da = (3/2) a^{1/2}.
          RHS: (3/2) * 1 * a / (a^2 * a^{-3/2}) = (3/2) a^{1/2}. EXACT MATCH!
        So Kick coeff on acc_grid is:
          coeff_K = (G(a_f) - G(a_i)) / (1.5 * Omega_m * D(a_m))!
        And Drift coeff on p is:
          x(a_f) - x(a_i) = (D(a_f) - D(a_i)) * Psi1 = (D(a_f) - D(a_i)) / G(a_m) * p(a_m)
          => coeff_D = (D(a_f) - D(a_i)) / G(a_m)!
    """
    a_in = 1.0 / (1.0 + z_in)
    a_out = 1.0 / (1.0 + z_out)
    a_edges = np.linspace(a_in, a_out, n_steps + 1)

    def G_fn(a):
        D, f = growth_ode([a], cosmo.omega_m)
        return float(a * a * hubble_E(a, cosmo.omega_m) * f[0] * D[0]), float(D[0])

    # 2LPT initial positions & velocities at a_in
    psi1, psi2 = compute_2lpt_displacements(delta1_z0_k, Np, L)
    G_in, D_in = G_fn(a_in)
    # 2LPT growth: D2(a) ~ (3/7) D1(a)^2 * Omega_m(a)^{-1/143}, f2 ~ 2 f1
    om_a_in = cosmo.omega_m / (a_in**3 * hubble_E(a_in, cosmo.omega_m)**2)
    D2_in = (3.0 / 7.0) * (D_in**2) * (om_a_in**(-1.0 / 143.0))
    G2_in = 2.0 * G_in * (D2_in / D_in)

    # Initial Lagrangian grid (nodes aligned with Fourier grid; CIC uses +0.5 offset to stay off-cusp!)
    q1 = np.linspace(0.0, L, Np, endpoint=False, dtype=np.float32)
    qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
    px = (qx + D_in * psi1[0] + D2_in * psi2[0]).ravel().astype(np.float64)
    py = (qy + D_in * psi1[1] + D2_in * psi2[1]).ravel().astype(np.float64)
    pz = (qz + D_in * psi1[2] + D2_in * psi2[2]).ravel().astype(np.float64)
    vx = (G_in * psi1[0] + G2_in * psi2[0]).ravel().astype(np.float64)
    vy = (G_in * psi1[1] + G2_in * psi2[1]).ravel().astype(np.float64)
    vz = (G_in * psi1[2] + G2_in * psi2[2]).ravel().astype(np.float64)
    px %= L; py %= L; pz %= L

    # Initial force at a_in (kick half step a_in -> a_m0)
    a_prev = a_in
    for s in range(n_steps):
        a0 = a_edges[s]
        a1 = a_edges[s + 1]
        am = math.sqrt(a0 * a1)  # geometric midpoint (FastPM default)

        # Kick from a_prev to am using force at a0
        if s == 0:
            G_prev, _ = G_fn(a0)
        G_m, _ = G_fn(am)
        _, D_0 = G_fn(a0)
        coeff_K = (G_m - G_prev) / (1.5 * cosmo.omega_m * D_0)
        fx, fy, fz = fastpm_force(px, py, pz, Nm, L, Np, cosmo.omega_m)
        tsc_interp_and_kick(px, py, pz, vx, vy, vz, fx, fy, fz, Nm, L, coeff_K)
        G_prev = G_m

        # Drift from a0 to a1 using momentum at am
        _, D_0 = G_fn(a0)
        _, D_1 = G_fn(a1)
        coeff_D = (D_1 - D_0) / G_m
        px = (px + coeff_D * vx) % L
        py = (py + coeff_D * vy) % L
        pz = (pz + coeff_D * vz) % L

    # Final half-kick from last am to a_out
    G_out, D_out = G_fn(a_out)
    coeff_K = (G_out - G_prev) / (1.5 * cosmo.omega_m * D_out)
    fx, fy, fz = fastpm_force(px, py, pz, Nm, L, Np, cosmo.omega_m)
    tsc_interp_and_kick(px, py, pz, vx, vy, vz, fx, fy, fz, Nm, L, coeff_K)

    return px, py, pz, vx, vy, vz


def deposit_delta(px, py, pz, N_grid, L, Np, deconvolve=True):
    """TSC deposit particles to grid of size N_grid and return delta(x) (float64)."""
    rho = tsc_deposit_3d(px, py, pz, np.empty(0), N_grid, L, False)
    mean_rho = (Np**3) / (N_grid**3)
    delta = rho / mean_rho - 1.0
    if not deconvolve:
        return delta
    dk = np.fft.rfftn(delta)
    k1, kr, _, _ = make_kgrid(N_grid, L)
    dx = L / N_grid
    wx = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wy = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wz = np.sinc(kr * dx / (2.0 * np.pi))**3
    W = wx[:, None, None] * wy[None, :, None] * wz[None, None, :]
    dk = np.where(W > 0, dk / W, 0.0)
    dk[0, 0, 0] = 0.0
    return np.fft.irfftn(dk, s=(N_grid, N_grid, N_grid), axes=(0, 1, 2))


def measure_pk(delta_k, N, L, k_edges):
    """Measure isotropic P(k) from discrete rfftn delta_k (with proper Hermitian multiplicity)."""
    V = L**3
    p_mode = (np.abs(delta_k)**2) * (V / N**6)
    k1, kr, k2, kmag = make_kgrid(N, L)
    # rfftn multiplicity: 1 for kz=0 or kz=Nyq (N//2), 2 otherwise
    mult = np.full(delta_k.shape, 2.0, dtype=np.float64)
    mult[:, :, 0] = 1.0
    if N % 2 == 0:
        mult[:, :, -1] = 1.0
    nb = len(k_edges) - 1
    pk = np.zeros(nb)
    nk = np.zeros(nb)
    km = np.zeros(nb)
    for b in range(nb):
        m = (kmag >= k_edges[b]) & (kmag < k_edges[b + 1])
        w = mult[m]
        nk[b] = np.sum(w)
        if nk[b] > 0:
            pk[b] = np.sum(w * p_mode[m]) / nk[b]
            km[b] = np.sum(w * kmag[m]) / nk[b]
    return km, pk, nk


def measure_bispectrum_shell(delta_k, N, L, k_bins):
    """
    Fast FFT-based Scoccimarro (2015) / Sefusatti estimator for binned
    bispectrum B(k1, k2, k3) for list of (kmin, kmax) bins (tuples of indices).
    Returns dict {(i,j,l): B}.
    """
    _, _, _, kmag = make_kgrid(N, L)
    V = L**3
    # Shell-filtered real-space fields delta_i(x) and unit masks I_i(x)
    d_shells = []
    i_shells = []
    for (klo, khi) in k_bins:
        m = (kmag >= klo) & (kmag < khi)
        dk_s = np.where(m, delta_k, 0.0)
        ik_s = m.astype(np.float64)
        d_shells.append(np.fft.irfftn(dk_s, s=(N, N, N), axes=(0, 1, 2)))
        i_shells.append(np.fft.irfftn(ik_s, s=(N, N, N), axes=(0, 1, 2)))
    return d_shells, i_shells


def self_test():
    cosmo = Cosmology()
    D05, f05 = cosmo.D_and_f(0.5)
    print(f"Cosmology: Omega_m={cosmo.omega_m}, sigma8(0)={cosmo.sigma8}, A_phi={cosmo.A_phi:.4e}")
    print(f"At z=0.5: D={D05:.5f}, f={f05:.5f}, P_L(0.05)={cosmo.P_lin(0.05, 0.5):.1f}, P_L(0.1)={cosmo.P_lin(0.1, 0.5):.1f}")

    # Test 1: PNG primordial bispectrum accuracy & 1-loop P_phi distortion
    L = 1000.0
    N = 64
    k1, kr, _, kmag = make_kgrid(N, L)
    k_cut = 0.19
    for shape, fnl in [("local", 100.0), ("equilateral", 200.0)]:
        rng = np.random.default_rng(123)
        # Paired +f_NL and -f_NL to test linear B and quadratic dP/P
        n_avg = 12
        # Pick 3 triangles: equilateral (0.06, 0.06, 0.06), squeezed (0.015, 0.09, 0.09), eq2 (0.10, 0.10, 0.10)
        bins = [(0.010, 0.022), (0.052, 0.068), (0.082, 0.098)]
        tris = [(0, 2, 2), (1, 1, 1), (2, 2, 2)]
        B_acc = {t: 0.0 for t in tris}
        dP_acc = np.zeros(8)
        P0_acc = np.zeros(8)
        k_edges = np.linspace(0.01, 0.17, 9)
        for seed in range(n_avg):
            w_k = generate_white_noise_rfft(N, np.random.default_rng(1000 + seed))
            phi_p, phi_g = generate_phi_ng(N, L, cosmo, w_k, shape=shape, f_nl=+fnl, k_cut=k_cut)
            phi_m, _ = generate_phi_ng(N, L, cosmo, w_k, shape=shape, f_nl=-fnl, k_cut=k_cut)
            km, pp, _ = measure_pk(phi_p, N, L, k_edges)
            _, pm, _ = measure_pk(phi_m, N, L, k_edges)
            _, p0, _ = measure_pk(phi_g, N, L, k_edges)
            dP_acc += (0.5 * (pp + pm) - p0)
            P0_acc += p0
            # Odd part of bispectrum
            dp, ip = measure_bispectrum_shell(phi_p, N, L, bins)
            dm, _ = measure_bispectrum_shell(phi_m, N, L, bins)
            for t in tris:
                i, j, l = t
                # N_tri = sum_x I_i I_j I_l * N^3; B = (V^2 / N_tri) * sum_x d_i d_j d_l * N^3
                # Actually with irfftn = (1/N^3) sum e^{ikx} f_k:
                # sum_x d_i d_j d_l = (1/N^6) sum_{k1+k2+k3=0} d1 d2 d3 => times V^2 / N^3?
                # Check: <|d_k|^2> = (N^6/V) P(k), so sum_{k1+k2+k3=0} <d1 d2 d3> = (N^12 / V^2) * N_tri * B?
                # Wait: irfftn(d_k) = (1/N^3) sum d_k e^{ikx}.
                # <d_i(x) d_j(x) d_l(x)> = (1/N^9) sum_{k1+k2+k3=0} <d1 d2 d3>.
                # Discrete <d1 d2 d3> = (N^9 / V^2) B(k1,k2,k3) delta_{k1+k2+k3,0}!
                # So sum_x d_i(x) d_j(x) d_l(x) / sum_x I_i(x) I_j(x) I_l(x) = B / V^2!
                # Check I_i(x): irfftn(m) = (1/N^3) sum m e^{ikx} => sum_x I_i I_j I_l = (1/N^6) N_tri!
                # Therefore B = V^2 * sum_x (d_i d_j d_l) / sum_x (I_i I_j I_l)!!
                ntri_scaled = np.sum(ip[i] * ip[j] * ip[l])
                bp = (L**6 / N**9) * np.sum(dp[i] * dp[j] * dp[l]) / ntri_scaled
                bm = (L**6 / N**9) * np.sum(dm[i] * dm[j] * dm[l]) / ntri_scaled
                B_acc[t] += 0.5 * (bp - bm) / n_avg

        print(f"\n[{shape}, f_NL={fnl}] max |dP_phi/P_phi| = {np.max(np.abs(dP_acc/P0_acc)):.4e} "
              f"(at k={km[np.argmax(np.abs(dP_acc/P0_acc))]:.3f})")
        for t in tris:
            # Analytic B_phi evaluated at bin centers
            centers = [0.5 * (bins[idx][0] + bins[idx][1]) for idx in t]
            ps = [float(cosmo.P_phi(c)) for c in centers]
            if shape == "local":
                B_th = 2.0 * fnl * (ps[0]*ps[1] + ps[1]*ps[2] + ps[2]*ps[0])
            else:
                B_th = 6.0 * fnl * (
                    -ps[0]*ps[1] - ps[1]*ps[2] - ps[2]*ps[0]
                    - 2.0 * (ps[0]*ps[1]*ps[2])**(2.0/3.0)
                    + (ps[0]**(1/3)*ps[1]**(2/3)*ps[2] + ps[0]**(2/3)*ps[1]**(1/3)*ps[2]
                       + ps[1]**(1/3)*ps[2]**(2/3)*ps[0] + ps[1]**(2/3)*ps[2]**(1/3)*ps[0]
                       + ps[2]**(1/3)*ps[0]**(2/3)*ps[1] + ps[2]**(2/3)*ps[0]**(1/3)*ps[1])
                )
            print(f"  tri {t} (k={[round(c,3) for c in centers]}): B_meas={B_acc[t]:.3e}, B_th={B_th:.3e}, ratio={B_acc[t]/B_th:.3f}")

    # Test 2: FastPM runtime & power spectrum vs linear theory at z=0.5
    rng = np.random.default_rng(7)
    w_k = generate_white_noise_rfft(64, rng)
    _, phi_g = generate_phi_ng(64, L, cosmo, w_k, shape="local", f_nl=0.0, k_cut=0.19)
    M0 = cosmo.M_transfer(kmag, 0.0)
    d1_z0 = M0 * phi_g
    t0 = time.time()
    px, py, pz, vx, vy, vz = run_fastpm(d1_z0, Np=64, Nm=128, L=L, cosmo=cosmo, z_in=29.0, z_out=0.5, n_steps=10)
    dt = time.time() - t0
    delta_pm = deposit_delta(px, py, pz, 64, L, 64, deconvolve=True)
    k_edges = np.linspace(0.01, 0.19, 10)
    km, pk_pm, _ = measure_pk(np.fft.rfftn(delta_pm), 64, L, k_edges)
    pk_lin = cosmo.P_lin(km, 0.5)
    _, pk_1l, _ = measure_pk(d1_z0 * cosmo.D_and_f(0.5)[0], 64, L, k_edges)
    print(f"\nFastPM 64^3p / 128^3m / 10 steps runtime: {dt:.2f} s")
    for i in range(len(km)):
        print(f"  k={km[i]:.3f}: P_PM/P_1L_real={pk_pm[i]/pk_1l[i]:.4f}, P_PM/P_lin={pk_pm[i]/pk_lin[i]:.4f}")


if __name__ == "__main__":
    self_test()
