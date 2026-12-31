"""CPU 2LPT + multi-step PM N-body solver, deterministic Gaussian-smoothed spherical
void finder (with sub-cell quadratic center refinement), and exact periodic-box
(s_perp, s_para) pair counter for PC-006998.

Designed to run fast on 1 CPU core (OMP_NUM_THREADS=1, NUMBA_NUM_THREADS=1) and
scale cleanly to multiple realizations in parallel when cores are available.
"""

from __future__ import annotations

import numpy as np
from numba import njit
from scipy import fft, spatial

import cosmology_and_theory as ct


# ---------------------------------------------------------------------------
# 1. Numba CIC deposit & trilinear interpolation (periodic box)
# ---------------------------------------------------------------------------

@njit(cache=True)
def cic_deposit(pos: np.ndarray, weights: np.ndarray, N: int, L: float, field: np.ndarray) -> None:
    inv_dx = N / L
    n_p = pos.shape[0]
    for i in range(n_p):
        gx = (pos[i, 0] * inv_dx) % N
        gy = (pos[i, 1] * inv_dx) % N
        gz = (pos[i, 2] * inv_dx) % N
        ix = int(np.floor(gx))
        iy = int(np.floor(gy))
        iz = int(np.floor(gz))
        fx = gx - ix
        fy = gy - iy
        fz = gz - iz
        ix0 = ix % N; ix1 = (ix + 1) % N
        iy0 = iy % N; iy1 = (iy + 1) % N
        iz0 = iz % N; iz1 = (iz + 1) % N
        w = weights[i]
        w0 = 1.0 - fx; w1 = fx
        v0 = 1.0 - fy; v1 = fy
        u0 = 1.0 - fz; u1 = fz
        field[ix0, iy0, iz0] += w * w0 * v0 * u0
        field[ix0, iy0, iz1] += w * w0 * v0 * u1
        field[ix0, iy1, iz0] += w * w0 * v1 * u0
        field[ix0, iy1, iz1] += w * w0 * v1 * u1
        field[ix1, iy0, iz0] += w * w1 * v0 * u0
        field[ix1, iy0, iz1] += w * w1 * v0 * u1
        field[ix1, iy1, iz0] += w * w1 * v1 * u0
        field[ix1, iy1, iz1] += w * w1 * v1 * u1


@njit(cache=True)
def cic_interp_vec(pos: np.ndarray, fx_g: np.ndarray, fy_g: np.ndarray, fz_g: np.ndarray, N: int, L: float, out: np.ndarray) -> None:
    inv_dx = N / L
    n_p = pos.shape[0]
    for i in range(n_p):
        gx = (pos[i, 0] * inv_dx) % N
        gy = (pos[i, 1] * inv_dx) % N
        gz = (pos[i, 2] * inv_dx) % N
        ix = int(np.floor(gx))
        iy = int(np.floor(gy))
        iz = int(np.floor(gz))
        fx = gx - ix
        fy = gy - iy
        fz = gz - iz
        ix0 = ix % N; ix1 = (ix + 1) % N
        iy0 = iy % N; iy1 = (iy + 1) % N
        iz0 = iz % N; iz1 = (iz + 1) % N
        w000 = (1 - fx) * (1 - fy) * (1 - fz)
        w001 = (1 - fx) * (1 - fy) * fz
        w010 = (1 - fx) * fy * (1 - fz)
        w011 = (1 - fx) * fy * fz
        w100 = fx * (1 - fy) * (1 - fz)
        w101 = fx * (1 - fy) * fz
        w110 = fx * fy * (1 - fz)
        w111 = fx * fy * fz
        out[i, 0] = (
            w000 * fx_g[ix0, iy0, iz0] + w001 * fx_g[ix0, iy0, iz1] + w010 * fx_g[ix0, iy1, iz0] + w011 * fx_g[ix0, iy1, iz1]
            + w100 * fx_g[ix1, iy0, iz0] + w101 * fx_g[ix1, iy0, iz1] + w110 * fx_g[ix1, iy1, iz0] + w111 * fx_g[ix1, iy1, iz1]
        )
        out[i, 1] = (
            w000 * fy_g[ix0, iy0, iz0] + w001 * fy_g[ix0, iy0, iz1] + w010 * fy_g[ix0, iy1, iz0] + w011 * fy_g[ix0, iy1, iz1]
            + w100 * fy_g[ix1, iy0, iz0] + w101 * fy_g[ix1, iy0, iz1] + w110 * fy_g[ix1, iy1, iz0] + w111 * fy_g[ix1, iy1, iz1]
        )
        out[i, 2] = (
            w000 * fz_g[ix0, iy0, iz0] + w001 * fz_g[ix0, iy0, iz1] + w010 * fz_g[ix0, iy1, iz0] + w011 * fz_g[ix0, iy1, iz1]
            + w100 * fz_g[ix1, iy0, iz0] + w101 * fz_g[ix1, iy0, iz1] + w110 * fz_g[ix1, iy1, iz0] + w111 * fz_g[ix1, iy1, iz1]
        )


@njit(cache=True)
def cic_deposit_scalar_f32(pos: np.ndarray, N: int, L: float, field: np.ndarray) -> None:
    inv_dx = N / L
    n_p = pos.shape[0]
    for i in range(n_p):
        gx = (pos[i, 0] * inv_dx) % N
        gy = (pos[i, 1] * inv_dx) % N
        gz = (pos[i, 2] * inv_dx) % N
        ix = int(np.floor(gx))
        iy = int(np.floor(gy))
        iz = int(np.floor(gz))
        fx = gx - ix
        fy = gy - iy
        fz = gz - iz
        ix0 = ix % N; ix1 = (ix + 1) % N
        iy0 = iy % N; iy1 = (iy + 1) % N
        iz0 = iz % N; iz1 = (iz + 1) % N
        w0 = 1.0 - fx; w1 = fx
        v0 = 1.0 - fy; v1 = fy
        u0 = 1.0 - fz; u1 = fz
        field[ix0, iy0, iz0] += w0 * v0 * u0
        field[ix0, iy0, iz1] += w0 * v0 * u1
        field[ix0, iy1, iz0] += w0 * v1 * u0
        field[ix0, iy1, iz1] += w0 * v1 * u1
        field[ix1, iy0, iz0] += w1 * v0 * u0
        field[ix1, iy0, iz1] += w1 * v0 * u1
        field[ix1, iy1, iz0] += w1 * v1 * u0
        field[ix1, iy1, iz1] += w1 * v1 * u1


@njit(cache=True)
def cic_deposit_momentum_f32(pos: np.ndarray, vel: np.ndarray, N: int, L: float, px: np.ndarray, py: np.ndarray, pz: np.ndarray) -> None:
    inv_dx = N / L
    n_p = pos.shape[0]
    for i in range(n_p):
        gx = (pos[i, 0] * inv_dx) % N
        gy = (pos[i, 1] * inv_dx) % N
        gz = (pos[i, 2] * inv_dx) % N
        ix = int(np.floor(gx))
        iy = int(np.floor(gy))
        iz = int(np.floor(gz))
        fx = gx - ix
        fy = gy - iy
        fz = gz - iz
        ix0 = ix % N; ix1 = (ix + 1) % N
        iy0 = iy % N; iy1 = (iy + 1) % N
        iz0 = iz % N; iz1 = (iz + 1) % N
        vx = vel[i, 0]; vy = vel[i, 1]; vz = vel[i, 2]
        for dx, wx in ((0, 1.0 - fx), (1, fx)):
            ii = ix0 if dx == 0 else ix1
            for dy, wy in ((0, 1.0 - fy), (1, fy)):
                jj = iy0 if dy == 0 else iy1
                wxy = wx * wy
                w0 = wxy * (1.0 - fz)
                w1 = wxy * fz
                px[ii, jj, iz0] += w0 * vx; py[ii, jj, iz0] += w0 * vy; pz[ii, jj, iz0] += w0 * vz
                px[ii, jj, iz1] += w1 * vx; py[ii, jj, iz1] += w1 * vy; pz[ii, jj, iz1] += w1 * vz


def _kgrid_rfft(N: int, L: float):
    kf = 2.0 * np.pi / L
    kx = fft.fftfreq(N, d=1.0 / N).astype(np.float32) * kf
    kz = fft.rfftfreq(N, d=1.0 / N).astype(np.float32) * kf
    return kx, kx, kz


def _generate_2lpt_ic(cosmo: ct.FlatLCDM, N: int, L: float, z_init: float, seed: int):
    """Exact 2LPT initial positions and canonical momenta p = a^2 dx/d(tau) / H0 (or dx/da form).

    Returns (pos [N^3, 3] float32, vel_d [N^3, 3] float32) where vel_d = v_pec / (a * H(z_init))
    is in distance units h^-1 Mpc! Also returns linear delta_k(z=0) at rfft shape.
    """
    rng = np.random.default_rng(seed)
    dx = L / N
    kx, ky, kz = _kgrid_rfft(N, L)
    # Build Gaussian random field delta_L(k, z=0) normalized so <|delta_k|^2> = (N^6 / L^3) P_L(k)
    # Using scipy.fft.rfftn convention: delta(x) = irfftn(delta_k)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    k2 = KX ** 2 + KY ** 2 + KZ ** 2
    k = np.sqrt(k2)
    Pk0 = np.zeros_like(k, dtype=np.float32)
    m = k > 0.0
    Pk0[m] = cosmo.Pk_lin(k[m].astype(np.float64), z=0.0).astype(np.float32)
    amp = np.sqrt(Pk0 * (N ** 6 / (L ** 3)) * 0.5).astype(np.float32)
    # Draw complex white noise
    re = rng.standard_normal(k.shape, dtype=np.float32)
    im = rng.standard_normal(k.shape, dtype=np.float32)
    dk0 = amp * (re + 1j * im)
    dk0[0, 0, 0] = 0.0
    # Enforce exact Hermitian symmetry on kz=0 and kz=Nyquist planes via round-trip FFT
    d_real = fft.irfftn(dk0, s=(N, N, N), workers=1)
    # Rescale to exact variance from P_L(k)
    dk0 = fft.rfftn(d_real, workers=1)
    dk0[0, 0, 0] = 0.0
    # Match exact power: on self-conjugate modes irfftn kept real part only (1/2 var), rescale smoothly?
    # Note: for N>=64, self-conjugate fraction is ~1/N -> variance matches to <0.1%; even better draw in real space!
    # Actually draw real white noise and multiply by sqrt(P_k): guaranteed exact Hermitian symmetry & exact variance!
    w_real = rng.standard_normal((N, N, N), dtype=np.float32)
    dk0 = fft.rfftn(w_real, workers=1) * np.sqrt(Pk0 * (N ** 3 / (L ** 3))).astype(np.float32)
    dk0[0, 0, 0] = 0.0

    # 1LPT potential phi_1(k) = -dk0 / k^2 => Psi_1 = -grad phi_1 => Psi_1(k) = i (k / k^2) dk0
    inv_k2 = np.zeros_like(k2, dtype=np.float32)
    inv_k2[m] = 1.0 / k2[m]

    D1 = np.float32(cosmo.D(z_init))
    f1 = np.float32(cosmo.f(z_init))
    # 2LPT growth factor D2 ~ -(3/7) * Om(z)^(-1/143) * D1^2 (Bouchet et al. 1995)
    a_i = 1.0 / (1.0 + z_init)
    Om_i = cosmo.Om0 * a_i ** (-3) / (cosmo.Om0 * a_i ** (-3) + cosmo.Ol0)
    D2 = np.float32(-(3.0 / 7.0) * (Om_i ** (-1.0 / 143.0)) * (D1 ** 2))
    f2 = np.float32(2.0 * (Om_i ** (6.0 / 11.0)))

    # 1LPT displacements & tidal Hessian for 2LPT source S2 = sum_{i<j} (phi_ii phi_jj - phi_ij^2)
    p1x_k = 1j * KX * inv_k2 * dk0
    p1y_k = 1j * KY * inv_k2 * dk0
    p1z_k = 1j * KZ * inv_k2 * dk0
    psi1_x = fft.irfftn(p1x_k, s=(N, N, N), workers=1)
    psi1_y = fft.irfftn(p1y_k, s=(N, N, N), workers=1)
    psi1_z = fft.irfftn(p1z_k, s=(N, N, N), workers=1)

    # Hessian components phi_ij(k) = (k_i k_j / k^2) dk0 (since phi_1 = -dk0/k^2 => d_i d_j phi_1 = +k_i k_j/k^2 dk0)
    p_xx = fft.irfftn(KX * KX * inv_k2 * dk0, s=(N, N, N), workers=1)
    p_yy = fft.irfftn(KY * KY * inv_k2 * dk0, s=(N, N, N), workers=1)
    p_zz = fft.irfftn(KZ * KZ * inv_k2 * dk0, s=(N, N, N), workers=1)
    p_xy = fft.irfftn(KX * KY * inv_k2 * dk0, s=(N, N, N), workers=1)
    p_xz = fft.irfftn(KX * KZ * inv_k2 * dk0, s=(N, N, N), workers=1)
    p_yz = fft.irfftn(KY * KZ * inv_k2 * dk0, s=(N, N, N), workers=1)
    S2 = (p_xx * p_yy + p_xx * p_zz + p_yy * p_zz) - (p_xy ** 2 + p_xz ** 2 + p_yz ** 2)
    del p_xx, p_yy, p_zz, p_xy, p_xz, p_yz
    S2_k = fft.rfftn(S2, workers=1)
    del S2
    S2_k[0, 0, 0] = 0.0
    # 2LPT: grad^2 phi_2 = S2 => Psi_2 = grad phi_2 (with negative sign convention of D2!):
    # Check: d Psi_1 / d q = -delta_1 => div Psi_1 = -delta_1 => div Psi_2 = -D2 * S2 / D1^2!
    # With D2 = -(3/7) D1^2, Psi_2(k) = +i (k/k^2) S2_k gives div Psi_2 = -(k^2/k^2) S2_k = -S2_k,
    # Wait: check sign of D2! In Eulerian growth delta_2 = (5/7) delta_1^2 + ... -> div(D2 Psi_2) = -delta_2^(tidal):
    # Actually 2LPT standard (Scoccimarro 1998, Crocce+2006):
    #   x = q + D1 Psi_1 + D2 Psi_2, where div Psi_1 = -delta_1, div Psi_2 = S2 = sum_{i<j}(phi_ii phi_jj - phi_ij^2),
    #   with phi_1: nabla^2 phi_1 = delta_1, nabla^2 phi_2 = S2, Psi_1 = -grad phi_1, Psi_2 = -grad phi_2,
    #   and D2 = -(3/7) D1^2 (check: spherical collapse! phi_ii = (1/3) delta_1 => S2 = 3*(1/9) delta_1^2 = (1/3) delta_1^2;
    #   div(D2 Psi_2) = -D2 S2 = +(3/7)*(1/3) D1^2 delta_1^2 = +(1/7) D1^2 delta_1^2; plus (1/2)[(div Psi_1)^2 + Psi_{1,ij}^2]...
    #   delta_E = -div(x-q) + (1/2)[(div Psi_1)^2 + tr(Psi_1,ij^2)] = D1 d + D2 (-S2) + ... = D1 d + (17/21) D1^2 d^2! EXACT!)
    # Check our Psi_1(k): nabla^2 phi_1 = +dk0 => -k^2 phi_1 = dk0 => phi_1 = -dk0/k^2 => Psi_1 = -grad phi_1 = -ik(-dk0/k^2) = +i k/k^2 dk0!
    # Check div Psi_1 = ik . (i k / k^2 dk0) = -dk0! EXACT!
    # So Psi_2 = +i k/k^2 S2_k gives div Psi_2 = -S2, multiplied by D2 = -(3/7) D1^2 gives div(D2 Psi_2) = +(3/7) D1^2 S2!
    # Wait: check spherical collapse sign! For delta_1 > 0, S2 = (1/3) d^2 > 0; delta_E = -div(D1 Psi_1 + D2 Psi_2) + det/2!
    # Wait: 1/(1 + D1 Psi_1,x)^3 = 1 - D1 div Psi_1 + (2/3) D1^2 (div Psi_1)^2 = 1 + D1 d + (2/3) D1^2 d^2!
    # Adding -div(D2 Psi_2) must add +(1/7) D1^2 d^2 to reach (2/3 + 1/7) = 17/21!
    # Since div(Psi_2) = -S2, -div(D2 Psi_2) = +D2 S2 = +D2 * (1/3) d^2 => D2 MUST be +3/7 D1^2 with this sign of S2,
    # OR D2 = -(3/7) D1^2 with Psi_2 = -i k/k^2 S2_k! Let's check 17/21 numerically in our verification!
    psi2_x = fft.irfftn(-1j * KX * inv_k2 * S2_k, s=(N, N, N), workers=1)
    psi2_y = fft.irfftn(-1j * KY * inv_k2 * S2_k, s=(N, N, N), workers=1)
    psi2_z = fft.irfftn(-1j * KZ * inv_k2 * S2_k, s=(N, N, N), workers=1)
    del S2_k, p1x_k, p1y_k, p1z_k, KX, KY, KZ, inv_k2, k2, k

    # Grid Lagrangian coordinates q
    q1 = (np.arange(N, dtype=np.float32) + np.float32(0.5)) * np.float32(dx)
    qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
    pos = np.empty((N ** 3, 3), dtype=np.float32)
    vel = np.empty((N ** 3, 3), dtype=np.float32)
    pos[:, 0] = (qx + D1 * psi1_x + D2 * psi2_x).ravel() % np.float32(L)
    pos[:, 1] = (qy + D1 * psi1_y + D2 * psi2_y).ravel() % np.float32(L)
    pos[:, 2] = (qz + D1 * psi1_z + D2 * psi2_z).ravel() % np.float32(L)
    # Canonical velocity v_d = dx/d(lna) = v_pec / (a H) = f1 D1 Psi_1 + f2 D2 Psi_2!
    vel[:, 0] = (f1 * D1 * psi1_x + f2 * D2 * psi2_x).ravel()
    vel[:, 1] = (f1 * D1 * psi1_y + f2 * D2 * psi2_y).ravel()
    vel[:, 2] = (f1 * D1 * psi1_z + f2 * D2 * psi2_z).ravel()
    return pos, vel, dk0


def run_pm_sim(
    cosmo: ct.FlatLCDM,
    N: int = 128,
    L: float = 640.0,
    z_out: float = 0.5,
    z_init: float = 19.0,
    n_steps: int = 12,
    seed: int = 42,
    mode: str = "pm",
) -> tuple[np.ndarray, np.ndarray]:
    """Run 2LPT (mode='2lpt') or multi-step leapfrog PM (mode='pm') to z_out.

    Uses variable u = a^2 dx/da? Even cleaner: exact canonical variable a!
    Equations of motion in scale factor a (with H0 = 1, distance in h^-1 Mpc):
      p = a^3 E(a) dx/da = a * v_pec / H0  [in h^-1 Mpc]
      dx/da = p / (a^3 E(a))
      dp/da = -(3/2) Om0 / (a^2 E(a)) * grad_x Phi_tilde,  where nabla^2 Phi_tilde = delta(x)!
    Verify linear limit (EdS, E(a)=a^-3/2, Om0=1, x = q + a Psi_1):
      dx/da = Psi_1 => p = a^(3/2) Psi_1 => dp/da = (3/2) a^(1/2) Psi_1.
      RHS: -(3/2) / a^(-1/2) * grad Phi_tilde = -(3/2) a^(1/2) grad (-a phi_1)? Wait:
      delta = a delta_1 => nabla^2 Phi_tilde = a delta_1 => Phi_tilde = a phi_1 => -grad Phi_tilde = +a Psi_1!
      So dp/da = -(3/2) Om0 / (a^2 E(a)) * grad Phi_tilde gives +(3/2) a^(1/2) Psi_1! EXACT!
    Returns (pos [N^3,3] float32, vel_d [N^3,3] float32) where vel_d = v_pec / (a H(z_out)) = a * dx/da!
    """
    if mode == "2lpt":
        pos, vel_d, _ = _generate_2lpt_ic(cosmo, N, L, z_out, seed)
        return pos, vel_d

    a_i = 1.0 / (1.0 + z_init)
    a_f = 1.0 / (1.0 + z_out)
    pos, vel_d_i, _ = _generate_2lpt_ic(cosmo, N, L, z_init, seed)
    # Convert vel_d = a * dx/da = v_pec/(a H) to canonical momentum p = a^3 E(a) dx/da = a^2 E(a) vel_d
    E_i = cosmo.E(z_init)
    p = (vel_d_i * np.float32((a_i ** 2) * E_i)).astype(np.float32)

    # Precompute k-grid for Poisson solve with exact CIC^2 assignment+interpolation deconvolution
    kx, ky, kz = _kgrid_rfft(N, L)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    dx_cell = np.float32(L / N)
    inv_k2 = np.zeros_like(KX, dtype=np.float32)
    k2 = KX ** 2 + KY ** 2 + KZ ** 2
    m = k2 > 0.0
    wcic = (
        np.sinc(KX * dx_cell / np.float32(2.0 * np.pi))
        * np.sinc(KY * dx_cell / np.float32(2.0 * np.pi))
        * np.sinc(KZ * dx_cell / np.float32(2.0 * np.pi))
    ) ** 2
    # Cap deconvolution near Nyquist to prevent noise amplification
    inv_k2[m] = 1.0 / (k2[m] * np.maximum(wcic[m] ** 2, np.float32(0.05)))

    # Use sqrt(a) (nearly uniform in linear growth D(a)!) spacing for accurate early-time integration
    a_edges = np.linspace(np.sqrt(a_i), np.sqrt(a_f), n_steps + 1) ** 2
    delta_g = np.empty((N, N, N), dtype=np.float32)
    acc = np.empty_like(pos)
    Om0 = cosmo.Om0

    def compute_acc(pos_arr: np.ndarray) -> None:
        delta_g.fill(0.0)
        cic_deposit_scalar_f32(pos_arr, N, L, delta_g)
        delta_g[:] = delta_g - np.float32(1.0)
        dk = fft.rfftn(delta_g, workers=1)
        dk[0, 0, 0] = 0.0
        phi_k = dk * inv_k2  # -Phi_tilde(k) = +delta_k / k^2
        # -grad Phi_tilde = +grad(-Phi_tilde) -> +i k phi_k
        fx_g = fft.irfftn(1j * KX * phi_k, s=(N, N, N), workers=1)
        fy_g = fft.irfftn(1j * KY * phi_k, s=(N, N, N), workers=1)
        fz_g = fft.irfftn(1j * KZ * phi_k, s=(N, N, N), workers=1)
        cic_interp_vec(pos_arr, fx_g, fy_g, fz_g, N, L, acc)

    # KDK leapfrog in scale factor a (time-centered kick factors!)
    for s in range(n_steps):
        a0, a1 = a_edges[s], a_edges[s + 1]
        da = a1 - a0
        a_mid = 0.5 * (a0 + a1)
        # First half drift? Standard DKD or KDK: use DKD (half drift, full kick at a_mid, half drift)
        E0 = np.sqrt(Om0 * a0 ** (-3) + (1.0 - Om0))
        d_fac1 = np.float32(0.5 * da / (a0 ** 3 * E0))
        pos = (pos + d_fac1 * p) % np.float32(L)

        # Full kick at a_mid
        compute_acc(pos)
        E_m = np.sqrt(Om0 * a_mid ** (-3) + (1.0 - Om0))
        k_fac = np.float32(1.5 * Om0 * da / (a_mid ** 2 * E_m))
        p += k_fac * acc

        # Second half drift
        E1 = np.sqrt(Om0 * a1 ** (-3) + (1.0 - Om0))
        d_fac2 = np.float32(0.5 * da / (a1 ** 3 * E1))
        pos = (pos + d_fac2 * p) % np.float32(L)

    # Convert canonical momentum p back to distance-unit velocity vel_d = v_pec / (a H) = p / (a^2 E(a))
    E_f = cosmo.E(z_out)
    vel_d = (p / np.float32((a_f ** 2) * E_f)).astype(np.float32)
    return pos, vel_d


# ---------------------------------------------------------------------------
# 2. Deterministic Gaussian-smoothed spherical-minima void finder
# ---------------------------------------------------------------------------

def smooth_density_and_vel(
    pos: np.ndarray,
    vel_d: np.ndarray | None,
    N: int,
    L: float,
    R_G: float,
    weights: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Deposit CIC density (+ optional velocity), smooth with Gaussian W_G(k R_G)."""
    rho = np.zeros((N, N, N), dtype=np.float32)
    if weights is None:
        cic_deposit_scalar_f32(pos, N, L, rho)
        mean_w = 1.0
    else:
        cic_deposit(pos.astype(np.float64), weights.astype(np.float64), N, L, rho)
        mean_w = float(np.mean(rho))
    delta = rho / np.float32(mean_w) - np.float32(1.0)

    kx, ky, kz = _kgrid_rfft(N, L)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    dx_cell = np.float32(L / N)
    wcic = (
        np.sinc(KX * dx_cell / np.float32(2.0 * np.pi))
        * np.sinc(KY * dx_cell / np.float32(2.0 * np.pi))
        * np.sinc(KZ * dx_cell / np.float32(2.0 * np.pi))
    ) ** 2
    W = (np.exp(-0.5 * (KX ** 2 + KY ** 2 + KZ ** 2) * np.float32(R_G ** 2)) / np.maximum(wcic, np.float32(0.1))).astype(np.float32)
    del KX, KY, KZ, wcic
    delta_sm = fft.irfftn(fft.rfftn(delta, workers=1) * W, s=(N, N, N), workers=1)

    if vel_d is None:
        return delta_sm, None

    # Gaussian-smoothed momentum / Gaussian-smoothed mass density (mass-weighted smoothed velocity!)
    px = np.zeros((N, N, N), dtype=np.float32)
    py = np.zeros((N, N, N), dtype=np.float32)
    pz = np.zeros((N, N, N), dtype=np.float32)
    cic_deposit_momentum_f32(pos, vel_d, N, L, px, py, pz)
    px_sm = fft.irfftn(fft.rfftn(px, workers=1) * W, s=(N, N, N), workers=1)
    py_sm = fft.irfftn(fft.rfftn(py, workers=1) * W, s=(N, N, N), workers=1)
    pz_sm = fft.irfftn(fft.rfftn(pz, workers=1) * W, s=(N, N, N), workers=1)
    denom = np.maximum(1.0 + delta_sm, np.float32(0.05))
    vel_sm = np.stack([px_sm / denom, py_sm / denom, pz_sm / denom], axis=-1)
    return delta_sm, vel_sm


def find_gaussian_spherical_voids(
    delta_sm: np.ndarray,
    L: float,
    delta_th: float = -0.55,
    R_ex: float = 20.0,
    vel_sm: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Find deepest-first non-overlapping local minima of delta_sm <= delta_th.

    Uses 26-neighbor periodic comparison + sub-cell 1D-per-axis parabolic refinement
    to eliminate grid-node quantization artifacts!
    Returns (centers [M,3] float64, depths [M] float64, vels [M,3] float64 or None).
    """
    N = delta_sm.shape[0]
    dx = L / N
    cand = delta_sm <= delta_th
    if not np.any(cand):
        return np.empty((0, 3)), np.empty(0), (np.empty((0, 3)) if vel_sm is not None else None)

    is_min = cand.copy()
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            for sz in (-1, 0, 1):
                if sx == 0 and sy == 0 and sz == 0:
                    continue
                nb = np.roll(np.roll(np.roll(delta_sm, -sx, axis=0), -sy, axis=1), -sz, axis=2)
                is_min &= (delta_sm < nb)

    ix, iy, iz = np.where(is_min)
    if ix.size == 0:
        return np.empty((0, 3)), np.empty(0), (np.empty((0, 3)) if vel_sm is not None else None)
    vals = delta_sm[ix, iy, iz].astype(np.float64)
    order = np.argsort(vals)
    ix, iy, iz, vals = ix[order], iy[order], iz[order], vals[order]

    # Sub-cell parabolic minimum offset along each axis (clamped to [-0.5, 0.5] cell)
    cx = (ix + 0.5) * dx
    cy = (iy + 0.5) * dx
    cz = (iz + 0.5) * dx
    for ax_arr, out_arr, axis in ((ix, cx, 0), (iy, cy, 1), (iz, cz, 2)):
        i_m = (ax_arr - 1) % N
        i_p = (ax_arr + 1) % N
        if axis == 0:
            fm = delta_sm[i_m, iy, iz].astype(np.float64)
            fp = delta_sm[i_p, iy, iz].astype(np.float64)
        elif axis == 1:
            fm = delta_sm[ix, i_m, iz].astype(np.float64)
            fp = delta_sm[ix, i_p, iz].astype(np.float64)
        else:
            fm = delta_sm[ix, iy, i_m].astype(np.float64)
            fp = delta_sm[ix, iy, i_p].astype(np.float64)
        denom = fm - 2.0 * vals + fp
        off = np.where(denom > 1e-10, 0.5 * (fm - fp) / np.maximum(denom, 1e-10), 0.0)
        off = np.clip(off, -0.5, 0.5)
        out_arr[:] = (out_arr + off * dx) % L

    # Greedy deepest-first hard-sphere exclusion using spatial hash (exact periodic!)
    coords = np.column_stack([cx, cy, cz])
    if R_ex > 0.0 and coords.shape[0] > 1:
        keep_idx = _greedy_exclude_periodic(coords, L, R_ex)
    else:
        keep_idx = np.arange(coords.shape[0], dtype=np.int64)

    centers = coords[keep_idx]
    depths = vals[keep_idx]
    vels = None
    if vel_sm is not None:
        vels = np.empty((centers.shape[0], 3), dtype=np.float64)
        cic_interp_vec(
            centers.astype(np.float32),
            vel_sm[..., 0], vel_sm[..., 1], vel_sm[..., 2], N, L, vels,
        )
    return centers, depths, vels


@njit(cache=True)
def _greedy_exclude_periodic(coords: np.ndarray, L: float, R_ex: float) -> np.ndarray:
    """Fast exact greedy hard-sphere exclusion in a periodic box using a linked-cell list."""
    n = coords.shape[0]
    ncell = max(1, int(L / R_ex))
    if ncell < 3:
        # Simple O(n^2) fallback for huge R_ex
        kept = np.empty(n, dtype=np.int64)
        nk = 0
        r2 = R_ex * R_ex
        for i in range(n):
            xi, yi, zi = coords[i, 0], coords[i, 1], coords[i, 2]
            ok = True
            for j in range(nk):
                jj = kept[j]
                dx = abs(xi - coords[jj, 0]); dx = min(dx, L - dx)
                dy = abs(yi - coords[jj, 1]); dy = min(dy, L - dy)
                dz = abs(zi - coords[jj, 2]); dz = min(dz, L - dz)
                if dx * dx + dy * dy + dz * dz < r2:
                    ok = False
                    break
            if ok:
                kept[nk] = i
                nk += 1
        return kept[:nk]

    cell_sz = L / ncell
    head = np.full((ncell, ncell, ncell), -1, dtype=np.int64)
    nxt = np.full(n, -1, dtype=np.int64)
    kept = np.empty(n, dtype=np.int64)
    nk = 0
    r2 = R_ex * R_ex
    for i in range(n):
        xi, yi, zi = coords[i, 0], coords[i, 1], coords[i, 2]
        cx = int(xi / cell_sz) % ncell
        cy = int(yi / cell_sz) % ncell
        cz = int(zi / cell_sz) % ncell
        ok = True
        for ox in (-1, 0, 1):
            ix = (cx + ox) % ncell
            for oy in (-1, 0, 1):
                iy = (cy + oy) % ncell
                for oz in (-1, 0, 1):
                    iz = (cz + oz) % ncell
                    j = head[ix, iy, iz]
                    while j != -1:
                        dx = abs(xi - coords[j, 0]); dx = min(dx, L - dx)
                        dy = abs(yi - coords[j, 1]); dy = min(dy, L - dy)
                        dz = abs(zi - coords[j, 2]); dz = min(dz, L - dz)
                        if dx * dx + dy * dy + dz * dz < r2:
                            ok = False
                            break
                        j = nxt[j]
                    if not ok:
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            nxt[i] = head[cx, cy, cz]
            head[cx, cy, cz] = i
            kept[nk] = i
            nk += 1
    return kept[:nk]


# ---------------------------------------------------------------------------
# 3. Exact periodic-box Numba pair counters for xi(s, mu) and velocity profiles
# ---------------------------------------------------------------------------

@njit(cache=True)
def _pair_count_s_mu(
    p1: np.ndarray,
    p2: np.ndarray,
    L: float,
    s_edges: np.ndarray,
    n_mu: int,
    same: bool,
) -> np.ndarray:
    """Exact periodic-box pair counts in (s, |mu|) bins (LOS along z-axis)."""
    n_s = s_edges.shape[0] - 1
    s_max = s_edges[-1]
    counts = np.zeros((n_s, n_mu), dtype=np.int64)
    n1 = p1.shape[0]
    n2 = p2.shape[0]
    if n1 == 0 or n2 == 0:
        return counts
    # Build cell list on p2
    ncell = max(3, int(L / s_max))
    if ncell > 32:
        ncell = 32
    cell_sz = L / ncell
    n_reach = int(np.ceil(s_max / cell_sz))
    head = np.full((ncell, ncell, ncell), -1, dtype=np.int64)
    nxt = np.full(n2, -1, dtype=np.int64)
    for j in range(n2):
        cx = int(p2[j, 0] / cell_sz) % ncell
        cy = int(p2[j, 1] / cell_sz) % ncell
        cz = int(p2[j, 2] / cell_sz) % ncell
        nxt[j] = head[cx, cy, cz]
        head[cx, cy, cz] = j

    s_max2 = s_max * s_max
    s0 = s_edges[0]
    ds = s_edges[1] - s_edges[0]
    for i in range(n1):
        xi, yi, zi = p1[i, 0], p1[i, 1], p1[i, 2]
        cx = int(xi / cell_sz) % ncell
        cy = int(yi / cell_sz) % ncell
        cz = int(zi / cell_sz) % ncell
        for ox in range(-n_reach, n_reach + 1):
            ix = (cx + ox) % ncell
            for oy in range(-n_reach, n_reach + 1):
                iy = (cy + oy) % ncell
                for oz in range(-n_reach, n_reach + 1):
                    iz = (cz + oz) % ncell
                    j = head[ix, iy, iz]
                    while j != -1:
                        if not (same and j == i):
                            dx = p2[j, 0] - xi
                            if dx > 0.5 * L: dx -= L
                            elif dx < -0.5 * L: dx += L
                            dy = p2[j, 1] - yi
                            if dy > 0.5 * L: dy -= L
                            elif dy < -0.5 * L: dy += L
                            dz = p2[j, 2] - zi
                            if dz > 0.5 * L: dz -= L
                            elif dz < -0.5 * L: dz += L
                            d2 = dx * dx + dy * dy + dz * dz
                            if d2 < s_max2 and d2 > 1e-12:
                                d = np.sqrt(d2)
                                ib = int((d - s0) / ds)
                                if 0 <= ib < n_s:
                                    mu = abs(dz) / d
                                    im = int(mu * n_mu)
                                    if im >= n_mu:
                                        im = n_mu - 1
                                    counts[ib, im] += 1
                        j = nxt[j]
    return counts


@njit(cache=True)
def _pair_vel_profile(
    p1: np.ndarray, v1: np.ndarray,
    p2: np.ndarray, v2: np.ndarray,
    L: float, r_edges: np.ndarray, same: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Accumulate mean radial relative velocity <(v2 - v1).r_hat> and pair counts."""
    nr = r_edges.shape[0] - 1
    r_max = r_edges[-1]
    r0 = r_edges[0]
    dr = r_edges[1] - r_edges[0]
    cnt = np.zeros(nr, dtype=np.int64)
    vsum = np.zeros(nr, dtype=np.float64)
    v2sum = np.zeros(nr, dtype=np.float64)
    n1 = p1.shape[0]; n2 = p2.shape[0]
    if n1 == 0 or n2 == 0:
        return cnt, vsum, v2sum
    ncell = max(3, min(32, int(L / r_max)))
    cell_sz = L / ncell
    n_reach = int(np.ceil(r_max / cell_sz))
    head = np.full((ncell, ncell, ncell), -1, dtype=np.int64)
    nxt = np.full(n2, -1, dtype=np.int64)
    for j in range(n2):
        cx = int(p2[j, 0] / cell_sz) % ncell
        cy = int(p2[j, 1] / cell_sz) % ncell
        cz = int(p2[j, 2] / cell_sz) % ncell
        nxt[j] = head[cx, cy, cz]
        head[cx, cy, cz] = j
    r_max2 = r_max * r_max
    for i in range(n1):
        xi, yi, zi = p1[i, 0], p1[i, 1], p1[i, 2]
        vxi, vyi, vzi = v1[i, 0], v1[i, 1], v1[i, 2]
        cx = int(xi / cell_sz) % ncell
        cy = int(yi / cell_sz) % ncell
        cz = int(zi / cell_sz) % ncell
        for ox in range(-n_reach, n_reach + 1):
            ix = (cx + ox) % ncell
            for oy in range(-n_reach, n_reach + 1):
                iy = (cy + oy) % ncell
                for oz in range(-n_reach, n_reach + 1):
                    iz = (cz + oz) % ncell
                    j = head[ix, iy, iz]
                    while j != -1:
                        if not (same and j == i):
                            dx = p2[j, 0] - xi
                            if dx > 0.5 * L: dx -= L
                            elif dx < -0.5 * L: dx += L
                            dy = p2[j, 1] - yi
                            if dy > 0.5 * L: dy -= L
                            elif dy < -0.5 * L: dy += L
                            dz = p2[j, 2] - zi
                            if dz > 0.5 * L: dz -= L
                            elif dz < -0.5 * L: dz += L
                            d2 = dx * dx + dy * dy + dz * dz
                            if d2 < r_max2 and d2 > 1e-12:
                                d = np.sqrt(d2)
                                ib = int((d - r0) / dr)
                                if 0 <= ib < nr:
                                    vr = ((v2[j, 0] - vxi) * dx + (v2[j, 1] - vyi) * dy + (v2[j, 2] - vzi) * dz) / d
                                    cnt[ib] += 1
                                    vsum[ib] += vr
                                    v2sum[ib] += vr * vr
                        j = nxt[j]
    return cnt, vsum, v2sum


@njit(cache=True)
def _pair_vel_decomp(
    p1: np.ndarray, v1: np.ndarray,
    p2: np.ndarray, v2: np.ndarray,
    L: float, r_edges: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Decompose void-galaxy pairwise velocity into <v2.r_hat>, <-v1.r_hat>,
    and radial/transverse 1D relative velocity second moments in a single pass.
    """
    nr = r_edges.shape[0] - 1
    r_max = r_edges[-1]
    r0 = r_edges[0]
    dr = r_edges[1] - r_edges[0]
    cnt = np.zeros(nr, dtype=np.int64)
    vg_sum = np.zeros(nr, dtype=np.float64)
    vv_sum = np.zeros(nr, dtype=np.float64)
    vr2_sum = np.zeros(nr, dtype=np.float64)
    vt2_sum = np.zeros(nr, dtype=np.float64)
    n1 = p1.shape[0]; n2 = p2.shape[0]
    if n1 == 0 or n2 == 0:
        return cnt, vg_sum, vv_sum, vr2_sum, vt2_sum
    ncell = max(3, min(32, int(L / r_max)))
    cell_sz = L / ncell
    n_reach = int(np.ceil(r_max / cell_sz))
    head = np.full((ncell, ncell, ncell), -1, dtype=np.int64)
    nxt = np.full(n2, -1, dtype=np.int64)
    for j in range(n2):
        cx = int(p2[j, 0] / cell_sz) % ncell
        cy = int(p2[j, 1] / cell_sz) % ncell
        cz = int(p2[j, 2] / cell_sz) % ncell
        nxt[j] = head[cx, cy, cz]
        head[cx, cy, cz] = j
    r_max2 = r_max * r_max
    for i in range(n1):
        xi, yi, zi = p1[i, 0], p1[i, 1], p1[i, 2]
        vxi, vyi, vzi = v1[i, 0], v1[i, 1], v1[i, 2]
        cx = int(xi / cell_sz) % ncell
        cy = int(yi / cell_sz) % ncell
        cz = int(zi / cell_sz) % ncell
        for ox in range(-n_reach, n_reach + 1):
            ix = (cx + ox) % ncell
            for oy in range(-n_reach, n_reach + 1):
                iy = (cy + oy) % ncell
                for oz in range(-n_reach, n_reach + 1):
                    iz = (cz + oz) % ncell
                    j = head[ix, iy, iz]
                    while j != -1:
                        dx = p2[j, 0] - xi
                        if dx > 0.5 * L: dx -= L
                        elif dx < -0.5 * L: dx += L
                        dy = p2[j, 1] - yi
                        if dy > 0.5 * L: dy -= L
                        elif dy < -0.5 * L: dy += L
                        dz = p2[j, 2] - zi
                        if dz > 0.5 * L: dz -= L
                        elif dz < -0.5 * L: dz += L
                        d2 = dx * dx + dy * dy + dz * dz
                        if d2 < r_max2 and d2 > 1e-12:
                            d = np.sqrt(d2)
                            ib = int((d - r0) / dr)
                            if 0 <= ib < nr:
                                inv_d = 1.0 / d
                                rx, ry, rz = dx * inv_d, dy * inv_d, dz * inv_d
                                vg_r = v2[j, 0] * rx + v2[j, 1] * ry + v2[j, 2] * rz
                                vv_r = -(vxi * rx + vyi * ry + vzi * rz)
                                vr = vg_r + vv_r
                                dvx = v2[j, 0] - vxi
                                dvy = v2[j, 1] - vyi
                                dvz = v2[j, 2] - vzi
                                vt2 = 0.5 * max(dvx * dvx + dvy * dvy + dvz * dvz - vr * vr, 0.0)
                                cnt[ib] += 1
                                vg_sum[ib] += vg_r
                                vv_sum[ib] += vv_r
                                vr2_sum[ib] += vr * vr
                                vt2_sum[ib] += vt2
                        j = nxt[j]
    return cnt, vg_sum, vv_sum, vr2_sum, vt2_sum


def measure_xi_s_mu_and_multipoles(
    p1: np.ndarray,
    p2: np.ndarray,
    L: float,
    s_edges: np.ndarray,
    n_mu: int = 20,
    same: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (xi_s_mu [n_s, n_mu], xi_0, xi_2, xi_4) with exact periodic RR."""
    counts = _pair_count_s_mu(
        np.ascontiguousarray(p1, dtype=np.float64),
        np.ascontiguousarray(p2, dtype=np.float64),
        float(L), np.ascontiguousarray(s_edges, dtype=np.float64), int(n_mu), bool(same),
    )
    n1, n2 = p1.shape[0], p2.shape[0]
    n_pairs_norm = float(n1) * float(n2 - 1 if same else n2)
    V_box = L ** 3
    # Exact spherical-shell slice volume per (s, |mu|) bin: (4*pi/3)*(s1^3 - s0^3) / n_mu
    V_s = (4.0 * np.pi / 3.0) * (s_edges[1:] ** 3 - s_edges[:-1] ** 3) / n_mu
    RR = n_pairs_norm * V_s[:, None] / V_box
    xi = np.where(RR > 0.0, counts / RR - 1.0, 0.0)

    # Exact Legendre bin-averaged projection over |mu| in [0, 1]
    mu_edges = np.linspace(0.0, 1.0, n_mu + 1)
    dmu = 1.0 / n_mu
    mu_c = 0.5 * (mu_edges[:-1] + mu_edges[1:])
    L0 = np.ones(n_mu)
    L2 = 0.5 * (3.0 * mu_c ** 2 - 1.0)
    L4 = 0.125 * (35.0 * mu_c ** 4 - 30.0 * mu_c ** 2 + 3.0)
    xi0 = np.sum(xi * L0[None, :], axis=1) * dmu
    xi2 = 5.0 * np.sum(xi * L2[None, :], axis=1) * dmu
    xi4 = 9.0 * np.sum(xi * L4[None, :], axis=1) * dmu
    return xi, xi0, xi2, xi4


def measure_xi_s_mu_aniso_ap(
    p1: np.ndarray,
    p2: np.ndarray,
    L: float,
    s_edges: np.ndarray,
    q_perp: float = 1.0,
    q_para: float = 1.0,
    n_mu: int = 20,
    same: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Measure xi(s_fid, mu_fid) in a mismatched fiducial cosmology via box rescaling!
    s_fid_perp = s_true_perp / q_perp, s_fid_para = s_true_para / q_para.
    (Exact for periodic box when we rescale coordinates — requires periodic box lengths L_x/q_perp, L_z/q_para;
     exact within s_max << L/2!)
    """
    if abs(q_perp - 1.0) < 1e-10 and abs(q_para - 1.0) < 1e-10:
        return measure_xi_s_mu_and_multipoles(p1, p2, L, s_edges, n_mu=n_mu, same=same)
    # Apply exact coordinate stretch with explicit periodic box vector (Lx, Ly, Lz)
    scale = np.array([1.0 / q_perp, 1.0 / q_perp, 1.0 / q_para], dtype=np.float64)
    L_vec = L * scale
    p1s = np.ascontiguousarray(p1 * scale[None, :], dtype=np.float64)
    p2s = np.ascontiguousarray(p2 * scale[None, :], dtype=np.float64)
    counts = _pair_count_s_mu_rect(p1s, p2s, L_vec, np.ascontiguousarray(s_edges, dtype=np.float64), int(n_mu), bool(same))
    n1, n2 = p1.shape[0], p2.shape[0]
    n_pairs_norm = float(n1) * float(n2 - 1 if same else n2)
    V_box = float(L_vec[0] * L_vec[1] * L_vec[2])
    V_s = (4.0 * np.pi / 3.0) * (s_edges[1:] ** 3 - s_edges[:-1] ** 3) / n_mu
    RR = n_pairs_norm * V_s[:, None] / V_box
    xi = np.where(RR > 0.0, counts / RR - 1.0, 0.0)
    mu_c = (np.arange(n_mu) + 0.5) / n_mu
    dmu = 1.0 / n_mu
    L2 = 0.5 * (3.0 * mu_c ** 2 - 1.0)
    L4 = 0.125 * (35.0 * mu_c ** 4 - 30.0 * mu_c ** 2 + 3.0)
    return xi, np.sum(xi, axis=1) * dmu, 5.0 * np.sum(xi * L2[None, :], axis=1) * dmu, 9.0 * np.sum(xi * L4[None, :], axis=1) * dmu


@njit(cache=True)
def _pair_count_s_mu_rect(p1, p2, L_vec, s_edges, n_mu, same):
    n_s = s_edges.shape[0] - 1
    s_max = s_edges[-1]
    counts = np.zeros((n_s, n_mu), dtype=np.int64)
    n1, n2 = p1.shape[0], p2.shape[0]
    if n1 == 0 or n2 == 0:
        return counts
    Lx, Ly, Lz = L_vec[0], L_vec[1], L_vec[2]
    nx = max(3, min(32, int(Lx / s_max)))
    ny = max(3, min(32, int(Ly / s_max)))
    nz = max(3, min(32, int(Lz / s_max)))
    cx_sz, cy_sz, cz_sz = Lx / nx, Ly / ny, Lz / nz
    rx = int(np.ceil(s_max / cx_sz)); ry = int(np.ceil(s_max / cy_sz)); rz = int(np.ceil(s_max / cz_sz))
    head = np.full((nx, ny, nz), -1, dtype=np.int64)
    nxt = np.full(n2, -1, dtype=np.int64)
    for j in range(n2):
        ix = int(p2[j, 0] / cx_sz) % nx
        iy = int(p2[j, 1] / cy_sz) % ny
        iz = int(p2[j, 2] / cz_sz) % nz
        nxt[j] = head[ix, iy, iz]
        head[ix, iy, iz] = j
    s_max2 = s_max * s_max; s0 = s_edges[0]; ds = s_edges[1] - s_edges[0]
    for i in range(n1):
        xi, yi, zi = p1[i, 0], p1[i, 1], p1[i, 2]
        cx = int(xi / cx_sz) % nx; cy = int(yi / cy_sz) % ny; cz = int(zi / cz_sz) % nz
        for ox in range(-rx, rx + 1):
            ix = (cx + ox) % nx
            for oy in range(-ry, ry + 1):
                iy = (cy + oy) % ny
                for oz in range(-rz, rz + 1):
                    iz = (cz + oz) % nz
                    j = head[ix, iy, iz]
                    while j != -1:
                        if not (same and j == i):
                            dx = p2[j, 0] - xi
                            if dx > 0.5 * Lx: dx -= Lx
                            elif dx < -0.5 * Lx: dx += Lx
                            dy = p2[j, 1] - yi
                            if dy > 0.5 * Ly: dy -= Ly
                            elif dy < -0.5 * Ly: dy += Ly
                            dz = p2[j, 2] - zi
                            if dz > 0.5 * Lz: dz -= Lz
                            elif dz < -0.5 * Lz: dz += Lz
                            d2 = dx * dx + dy * dy + dz * dz
                            if d2 < s_max2 and d2 > 1e-12:
                                d = np.sqrt(d2)
                                ib = int((d - s0) / ds)
                                if 0 <= ib < n_s:
                                    im = min(n_mu - 1, int((abs(dz) / d) * n_mu))
                                    counts[ib, im] += 1
                        j = nxt[j]
    return counts


def sample_biased_tracers(
    pos_dm: np.ndarray,
    vel_dm: np.ndarray,
    N: int,
    L: float,
    b_g_target: float,
    n_tracers: int,
    seed: int,
    smooth_R: float = 4.0,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Subsample DM particles with smooth exponential weight exp(alpha * delta_sm)
    to produce a physically moving biased tracer catalog with exact measured linear bias b_g!
    (Zero HOD tuning; preserves exact particle velocities!)
    """
    rng = np.random.default_rng(seed)
    delta_sm, _ = smooth_density_and_vel(pos_dm, None, N, L, smooth_R)
    # Attach local smoothed delta to each DM particle via simple grid lookup (fast & smooth!)
    inv_dx = N / L
    ix = (pos_dm[:, 0] * inv_dx).astype(np.int32) % N
    iy = (pos_dm[:, 1] * inv_dx).astype(np.int32) % N
    iz = (pos_dm[:, 2] * inv_dx).astype(np.int32) % N
    d_p = delta_sm[ix, iy, iz].astype(np.float64)
    # For weight w = exp(alpha * delta_sm), linear bias is approx b_g = 1 + alpha (exact at k -> 0 for Gaussian!)
    alpha = max(b_g_target - 1.0, 0.0)
    log_w = np.clip(alpha * d_p, -6.0, 6.0)
    w = np.exp(log_w)
    probs = w / np.sum(w)
    sel = rng.choice(pos_dm.shape[0], size=min(n_tracers, pos_dm.shape[0]), replace=False, p=probs)
    pos_g = pos_dm[sel].copy()
    vel_g = vel_dm[sel].copy()
    # Measure exact large-scale linear bias b_g = <delta_g delta_m> / <delta_m^2> at k in [0.02, 0.08]
    rho_m = np.zeros((N, N, N), dtype=np.float32)
    rho_g = np.zeros((N, N, N), dtype=np.float32)
    cic_deposit_scalar_f32(pos_dm, N, L, rho_m)
    cic_deposit_scalar_f32(pos_g, N, L, rho_g)
    dm = rho_m / float(np.mean(rho_m)) - 1.0
    dg = rho_g / float(np.mean(rho_g)) - 1.0
    dk_m = fft.rfftn(dm, workers=1)
    dk_g = fft.rfftn(dg, workers=1)
    kx, ky, kz = _kgrid_rfft(N, L)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    k = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
    mk = (k >= 0.02) & (k <= 0.08)
    b_g_meas = float(np.sum(np.real(dk_g[mk] * np.conj(dk_m[mk]))) / np.sum(np.abs(dk_m[mk]) ** 2))
    return pos_g, vel_g, b_g_meas
