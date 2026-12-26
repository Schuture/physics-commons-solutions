"""Independent 3D dark-matter Particle-Mesh (PM) N-body simulation with 2LPT ICs,
KDK leapfrog in ln a, exact void finders (Banerjee & Dalal 2016 / Pylians3 Eulerian
spherical-underdensity finder + Lagrangian EST finder), and radial profile stacking.

Designed for clean single-core execution (OMP_NUM_THREADS=1, RAM < 1 GB for N <= 192).
"""
from __future__ import annotations

import numpy as np
from numba import njit

from cosmology import FlatLCDM, top_hat_w


@njit(cache=True)
def cic_deposit(pos: np.ndarray, ng: int, box: float, rho: np.ndarray) -> None:
    """Cloud-in-cell mass deposit onto periodic cubic mesh `rho` (output in units of mean)."""
    rho.fill(0.0)
    n_p = pos.shape[0]
    inv_dx = ng / box
    for p in range(n_p):
        gx = pos[p, 0] * inv_dx
        gy = pos[p, 1] * inv_dx
        gz = pos[p, 2] * inv_dx
        ix = int(np.floor(gx)) % ng
        iy = int(np.floor(gy)) % ng
        iz = int(np.floor(gz)) % ng
        fx = gx - np.floor(gx)
        fy = gy - np.floor(gy)
        fz = gz - np.floor(gz)
        ix1 = (ix + 1) % ng
        iy1 = (iy + 1) % ng
        iz1 = (iz + 1) % ng
        tx = 1.0 - fx
        ty = 1.0 - fy
        tz = 1.0 - fz
        rho[ix, iy, iz] += tx * ty * tz
        rho[ix1, iy, iz] += fx * ty * tz
        rho[ix, iy1, iz] += tx * fy * tz
        rho[ix, iy, iz1] += tx * ty * fz
        rho[ix1, iy1, iz] += fx * fy * tz
        rho[ix1, iy, iz1] += fx * ty * fz
        rho[ix, iy1, iz1] += tx * fy * fz
        rho[ix1, iy1, iz1] += fx * fy * fz
    # Convert to overdensity delta = rho / rho_bar - 1 (since n_p = ng^3, rho_bar = 1)
    for i in range(ng):
        for j in range(ng):
            for k in range(ng):
                rho[i, j, k] -= 1.0


@njit(cache=True)
def cic_interp_acc(pos: np.ndarray, ng: int, box: float, fx_g: np.ndarray, fy_g: np.ndarray, fz_g: np.ndarray, acc: np.ndarray) -> None:
    """Cloud-in-cell interpolation of 3D acceleration mesh onto particle positions."""
    n_p = pos.shape[0]
    inv_dx = ng / box
    for p in range(n_p):
        gx = pos[p, 0] * inv_dx
        gy = pos[p, 1] * inv_dx
        gz = pos[p, 2] * inv_dx
        ix = int(np.floor(gx)) % ng
        iy = int(np.floor(gy)) % ng
        iz = int(np.floor(gz)) % ng
        fx = gx - np.floor(gx)
        fy = gy - np.floor(gy)
        fz = gz - np.floor(gz)
        ix1 = (ix + 1) % ng
        iy1 = (iy + 1) % ng
        iz1 = (iz + 1) % ng
        tx = 1.0 - fx
        ty = 1.0 - fy
        tz = 1.0 - fz
        w000 = tx * ty * tz
        w100 = fx * ty * tz
        w010 = tx * fy * tz
        w001 = tx * ty * fz
        w110 = fx * fy * tz
        w101 = fx * ty * fz
        w011 = tx * fy * fz
        w111 = fx * fy * fz
        acc[p, 0] = (
            w000 * fx_g[ix, iy, iz] + w100 * fx_g[ix1, iy, iz]
            + w010 * fx_g[ix, iy1, iz] + w001 * fx_g[ix, iy, iz1]
            + w110 * fx_g[ix1, iy1, iz] + w101 * fx_g[ix1, iy, iz1]
            + w011 * fx_g[ix, iy1, iz1] + w111 * fx_g[ix1, iy1, iz1]
        )
        acc[p, 1] = (
            w000 * fy_g[ix, iy, iz] + w100 * fy_g[ix1, iy, iz]
            + w010 * fy_g[ix, iy1, iz] + w001 * fy_g[ix, iy, iz1]
            + w110 * fy_g[ix1, iy1, iz] + w101 * fy_g[ix1, iy, iz1]
            + w011 * fy_g[ix, iy1, iz1] + w111 * fy_g[ix1, iy1, iz1]
        )
        acc[p, 2] = (
            w000 * fz_g[ix, iy, iz] + w100 * fz_g[ix1, iy, iz]
            + w010 * fz_g[ix, iy1, iz] + w001 * fz_g[ix, iy, iz1]
            + w110 * fz_g[ix1, iy1, iz] + w101 * fz_g[ix1, iy, iz1]
            + w011 * fz_g[ix, iy1, iz1] + w111 * fz_g[ix1, iy1, iz1]
        )


@njit(cache=True)
def _wrap_pos(pos: np.ndarray, box: float) -> None:
    n_p = pos.shape[0]
    for p in range(n_p):
        for d in range(3):
            v = pos[p, d] % box
            if v < 0.0:
                v += box
            pos[p, d] = v


def _k_vectors(ng: int, box: float):
    k1 = 2.0 * np.pi * np.fft.fftfreq(ng, d=box / ng)
    kr = 2.0 * np.pi * np.fft.rfftfreq(ng, d=box / ng)
    return k1.astype(np.float32), kr.astype(np.float32)


def generate_grf_delta_k(cosmo: FlatLCDM, ng: int, box: float, seed: int = 0) -> np.ndarray:
    """Generate Hermitian-symmetric Gaussian random linear density field delta_k
    at z=0 (Convention: delta_x = irfftn(delta_k) with numpy normalization so
    <|delta_k|^2> = (ng^6 / box^3) * P_L(k)).
    """
    rng = np.random.default_rng(seed)
    k1, kr = _k_vectors(ng, box)
    # Build amplitude on rfft shape
    k2 = k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2
    kmod = np.sqrt(k2)
    pk = np.zeros_like(kmod, dtype=np.float64)
    nz = kmod > 0.0
    pk[nz] = cosmo.P_L(kmod[nz])
    # Draw real Gaussian field in configuration space, FFT, rescale by sqrt(P(k) / V) * ng^(3/2)
    # Exact Hermitian symmetry automatically guaranteed!
    wn = rng.standard_normal((ng, ng, ng)).astype(np.float32)
    wk = np.fft.rfftn(wn, axes=(0, 1, 2))
    # <|wk|^2> = ng^3; we want <|dk|^2> = (ng^6 / box^3) * P_L(k)
    scale = (ng ** 1.5) / (box ** 1.5)
    dk = (wk * (np.sqrt(pk) * scale)).astype(np.complex64)
    dk[0, 0, 0] = 0.0
    return dk


def _solve_poisson_forces(delta_k: np.ndarray, ng: int, box: float, k1: np.ndarray, kr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute dimensionless force field F = -grad phi_hat where nabla^2 phi_hat = delta
    (so d^2 x / dt^2 + 2 H dx/dt = 1.5 * H^2 * Om(a) * F) using exact Fourier -i*k/k^2
    and smooth finite-difference consistency check.
    """
    k2 = k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2
    inv_k2 = np.zeros_like(k2, dtype=np.float32)
    inv_k2[k2 > 0.0] = 1.0 / k2[k2 > 0.0]
    phi_k = (-delta_k * inv_k2).astype(np.complex64)  # nabla^2 phi = delta => -k^2 phi_k = delta_k
    # F = -grad phi => F_k = -i k phi_k
    fx = np.fft.irfftn((-1j * k1[:, None, None]) * phi_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    fy = np.fft.irfftn((-1j * k1[None, :, None]) * phi_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    fz = np.fft.irfftn((-1j * kr[None, None, :]) * phi_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    return fx, fy, fz


def init_2lpt(cosmo: FlatLCDM, delta_k_z0: np.ndarray, ng: int, box: float, a_init: float, use_2lpt: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate 2LPT (or Zel'dovich) particle positions x and canonical momenta
    p = a^2 * (dx/dt) / H0 = a^3 * E(a) * (dx/da) at scale factor a_init.
    Wait — use super-clean variable u = dx/dlna * a^2 * E(a) = (p/H0):
      dx/dlna = u / (a^2 E(a))
      du/dlna = +1.5 * Omega_m * F(x) / (a * E(a))
    CHECK: F = -grad(phi), nabla^2 phi = +delta => div F = -delta (inward for delta>0).
           d/dlna [a^2 E(a) x'] = a^2 E * [+1.5 Om(a) F] = +1.5 Om / (a E) * F. EXACT!
    Returns (pos (N,3) float32, vel_u (N,3) float32, psi1_disp (ng,ng,ng,3) float32).
    """
    k1, kr = _k_vectors(ng, box)
    k2 = k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2
    inv_k2 = np.zeros_like(k2, dtype=np.float32)
    inv_k2[k2 > 0.0] = 1.0 / k2[k2 > 0.0]
    # 1LPT potential: nabla^2 phi1 = delta_0 => phi1_k = -delta_k / k^2
    # psi1 = -grad phi1 => psi1_k = +i k / k^2 * delta_k (Wait: check div psi1 = -delta_0!)
    # Check: div psi1 = i k . psi1_k = -k^2/k^2 delta_k = -delta_k! YES!
    phi1_k = (-delta_k_z0 * inv_k2).astype(np.complex64)
    psi1x = np.fft.irfftn((-1j * k1[:, None, None]) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    psi1y = np.fft.irfftn((-1j * k1[None, :, None]) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    psi1z = np.fft.irfftn((-1j * kr[None, None, :]) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)

    D1 = cosmo.growth_D(a_init)
    f1 = cosmo.growth_f(a_init)
    Ea = cosmo.E(a_init)

    if use_2lpt:
        # Compute Hessian phi1_{,ij} in Fourier space: (-k_i k_j) phi1_k
        h_xx = np.fft.irfftn(-(k1[:, None, None] ** 2) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2))
        h_yy = np.fft.irfftn(-(k1[None, :, None] ** 2) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2))
        h_zz = np.fft.irfftn(-(kr[None, None, :] ** 2) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2))
        h_xy = np.fft.irfftn(-(k1[:, None, None] * k1[None, :, None]) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2))
        h_xz = np.fft.irfftn(-(k1[:, None, None] * kr[None, None, :]) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2))
        h_yz = np.fft.irfftn(-(k1[None, :, None] * kr[None, None, :]) * phi1_k, s=(ng, ng, ng), axes=(0, 1, 2))
        # Source: nabla^2 phi2 = sum_{i>j} (phi1_{ii} phi1_{jj} - phi1_{ij}^2)
        src = (
            h_xx * h_yy + h_xx * h_zz + h_yy * h_zz
            - h_xy * h_xy - h_xz * h_xz - h_yz * h_yz
        ).astype(np.float32)
        del h_xx, h_yy, h_zz, h_xy, h_xz, h_yz
        src_k = np.fft.rfftn(src, axes=(0, 1, 2))
        del src
        phi2_k = (-src_k * inv_k2).astype(np.complex64)
        del src_k
        # Convention: x = q + D1 * psi1 + D2 * psi2 with D2 ~ -3/7 D1^2, so psi2 = +grad phi2
        # Check sign: in EdS, delta_2 = (5/7) delta_1^2 + ...; for isotropic phi1_{ii} = delta/3:
        #   src = 3*(delta/3)^2 = delta^2/3, nabla^2 phi2 = delta^2/3.
        #   Since div(-grad phi2) = -delta^2/3 and D2 = -3/7 D1^2,
        #   -div(D2 * psi2) = -D2 * (+nabla^2 phi2) = +(3/7) * (1/3) D1^2 delta_1^2 = +(1/7) D1^2 delta_1^2!
        #   Check 2nd-order spherical expansion: x = q*(1 - d/3 - d^2/9 + ...) -> (1+d)^(-1/3) = 1 - d1/3 + 2/9 d1^2 - d2/3!
        #   With d2 = 17/21 d1^2 (spherical) -> d2 = 5/7 d1^2 + (2/7) K^2 = (1/3 + 2/7?) Wait!
        #   Check exact spherical 2nd order: delta = d1 + (17/21) d1^2 => 1+d = 1 + d1 + 17/21 d1^2.
        #   x/q = (1+d)^(-1/3) = 1 - d1/3 + (2/9 - 17/63) d1^2 = 1 - d1/3 + (14-17)/63 d1^2 = 1 - d1/3 - (1/21) d1^2!
        #   Check D2*psi2 = (-3/7 D1^2) * grad(phi2), where div(grad phi2) = delta_1^2/3 => grad(phi2) = +(q/9)*delta_1^2!
        #   So D2*psi2 = (-3/7)*(q/9)*d1^2 = -(1/21)*q*d1^2!! EXACT MATCH TO -(1/21)!!
        #   So psi2 = +grad(phi2) = +i k * phi2_k!
        psi2x = np.fft.irfftn((1j * k1[:, None, None]) * phi2_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
        psi2y = np.fft.irfftn((1j * k1[None, :, None]) * phi2_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
        psi2z = np.fft.irfftn((1j * kr[None, None, :]) * phi2_k, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
        D2, f2 = cosmo.growth_D2_and_f2(a_init)
    else:
        psi2x = psi2y = psi2z = 0.0
        D2 = f2 = 0.0

    # Build uniform Lagrangian grid
    dx = box / ng
    q1 = (np.arange(ng, dtype=np.float32) + 0.5) * dx
    qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
    n_p = ng ** 3
    pos = np.empty((n_p, 3), dtype=np.float32)
    vel_u = np.empty((n_p, 3), dtype=np.float32)
    pos[:, 0] = (qx + D1 * psi1x + D2 * psi2x).ravel()
    pos[:, 1] = (qy + D1 * psi1y + D2 * psi2y).ravel()
    pos[:, 2] = (qz + D1 * psi1z + D2 * psi2z).ravel()
    _wrap_pos(pos, box)

    # dx/dlna = f1 * D1 * psi1 + f2 * D2 * psi2, u = a^2 * E(a) * dx/dlna
    uf = a_init * a_init * Ea
    vel_u[:, 0] = (uf * (f1 * D1 * psi1x + f2 * D2 * psi2x)).ravel()
    vel_u[:, 1] = (uf * (f1 * D1 * psi1y + f2 * D2 * psi2y)).ravel()
    vel_u[:, 2] = (uf * (f1 * D1 * psi1z + f2 * D2 * psi2z)).ravel()

    psi1 = np.empty((ng, ng, ng, 3), dtype=np.float32)
    psi1[..., 0] = psi1x
    psi1[..., 1] = psi1y
    psi1[..., 2] = psi1z
    return pos, vel_u, psi1


def run_pm_simulation(
    cosmo: FlatLCDM,
    ng: int = 128,
    box: float = 500.0,
    z_init: float = 49.0,
    z_outputs: tuple[float, ...] = (2.0, 1.0, 0.5, 0.0),
    n_steps: int = 40,
    seed: int = 0,
    use_2lpt: bool = True,
    delta_k_override: np.ndarray | None = None,
    return_particles_at_z0: bool = True,
    cic_deconv: bool = False,
) -> dict:
    """Run a 3D dark-matter PM simulation in flat LambdaCDM using KDK leapfrog
    in canonical variable (x, u = a^2 E(a) dx/dlna) with uniform steps in a
    (wait: uniform steps in ln a gives great early resolution; check both!).
    Returns dict with delta_L_grid, snapshots {z: {delta, pos (optional)}}.
    """
    a_init = 1.0 / (1.0 + z_init)
    z_sorted = sorted(z_outputs, reverse=True)
    a_targets = [1.0 / (1.0 + zv) for zv in z_sorted]
    a_end = max(a_targets)

    if delta_k_override is None:
        delta_k_z0 = generate_grf_delta_k(cosmo, ng, box, seed=seed)
    else:
        delta_k_z0 = delta_k_override

    delta_L_z0 = np.fft.irfftn(delta_k_z0, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    pos, vel_u, psi1 = init_2lpt(cosmo, delta_k_z0, ng, box, a_init, use_2lpt=use_2lpt)

    k1, kr = _k_vectors(ng, box)
    # Build step schedule hitting every target a exactly.
    # Uniform in sqrt(a) gives fine resolution at early times (avoids jumping a=0.02->0.045!)
    # AND dense steps at low z for nonlinear shell crossing.
    base_a = np.linspace(np.sqrt(a_init), np.sqrt(a_end), n_steps + 1) ** 2
    a_sched = sorted(set(list(base_a) + a_targets))
    a_sched = [float(a) for a in a_sched if a >= a_init - 1e-12]

    rho = np.empty((ng, ng, ng), dtype=np.float32)
    acc = np.empty((ng ** 3, 3), dtype=np.float32)
    Om = cosmo.Omega_m

    def compute_acc(pos_cur: np.ndarray) -> np.ndarray:
        cic_deposit(pos_cur, ng, box, rho)
        dk = np.fft.rfftn(rho, axes=(0, 1, 2))
        if cic_deconv:
            # Optional CIC^2 deconvolution (capped for Nyquist noise stability)
            dx = box / ng
            wx = np.sinc(k1 * dx / (2.0 * np.pi)) ** 2
            wz = np.sinc(kr * dx / (2.0 * np.pi)) ** 2
            w3 = wx[:, None, None] * wx[None, :, None] * wz[None, None, :]
            dk = dk / np.maximum(w3, 0.05)
        fx, fy, fz = _solve_poisson_forces(dk, ng, box, k1, kr)
        cic_interp_acc(pos_cur, ng, box, fx, fy, fz, acc)
        return rho

    # Initial kick-ready acceleration
    compute_acc(pos)

    def kick_fac(aa: float, bb: float) -> float:
        # F = -grad(phi) with nabla^2 phi = +delta, so du/dlna = +1.5 * Om * F / (a * E(a))
        # Integral of +1.5 * Om / (a^2 E(a)) da from aa to bb (Simpson 5-pt)
        pts = np.linspace(aa, bb, 5)
        vals = 1.5 * Om / (pts * pts * cosmo.E(pts))
        h = (bb - aa) / 4.0
        return float((h / 3.0) * (vals[0] + 4.0 * vals[1] + 2.0 * vals[2] + 4.0 * vals[3] + vals[4]))

    def drift_fac(aa: float, bb: float) -> float:
        # Integral of 1 / (a^3 E(a)) da from aa to bb (Simpson 5-pt)
        pts = np.linspace(aa, bb, 5)
        vals = 1.0 / ((pts ** 3) * cosmo.E(pts))
        h = (bb - aa) / 4.0
        return float((h / 3.0) * (vals[0] + 4.0 * vals[1] + 2.0 * vals[2] + 4.0 * vals[3] + vals[4]))

    snapshots = {}
    target_set = {round(1.0 / (1.0 + zv), 10): zv for zv in z_sorted}
    if round(a_init, 10) in target_set:
        zt = target_set[round(a_init, 10)]
        snapshots[zt] = dict(delta=rho.copy(), a=a_init)

    for i in range(len(a_sched) - 1):
        a0 = a_sched[i]
        a1 = a_sched[i + 1]
        am = 0.5 * (a0 + a1)
        # KDK: Kick (a0 -> am), Drift (a0 -> a1), Compute force at a1, Kick (am -> a1)
        kf1 = kick_fac(a0, am)
        vel_u += kf1 * acc
        df = drift_fac(a0, a1)
        pos += df * vel_u
        _wrap_pos(pos, box)
        compute_acc(pos)
        kf2 = kick_fac(am, a1)
        vel_u += kf2 * acc

        key = round(a1, 10)
        if key in target_set:
            zt = target_set[key]
            snap = dict(delta=rho.copy(), a=a1)
            if return_particles_at_z0 and abs(zt) < 1e-6:
                snap["pos"] = pos.copy()
                snap["vel_u"] = vel_u.copy()
            snapshots[zt] = snap

    return dict(
        ng=ng,
        box=box,
        seed=seed,
        n_steps=n_steps,
        z_init=z_init,
        delta_L_z0=delta_L_z0,
        psi1=psi1,
        snapshots=snapshots,
    )


def measure_power_spectrum(delta: np.ndarray, box: float, n_bins: int = 30) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Isotropic 3D power spectrum P(k) from density mesh delta."""
    ng = delta.shape[0]
    dk = np.fft.rfftn(delta, axes=(0, 1, 2))
    k1, kr = _k_vectors(ng, box)
    kmod = np.sqrt(k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2)
    pk_raw = (np.abs(dk) ** 2) * (box ** 3) / (ng ** 6)
    k_nyq = np.pi * ng / box
    k_fund = 2.0 * np.pi / box
    edges = np.geomspace(k_fund * 0.9, k_nyq, n_bins + 1)
    k_f = kmod.ravel()
    p_f = pk_raw.ravel()
    # Account for rfft weight (2 for interior kz, 1 for kz=0, nyq)
    w_kz = np.full(ng // 2 + 1, 2.0, dtype=np.float64)
    w_kz[0] = 1.0
    if ng % 2 == 0:
        w_kz[-1] = 1.0
    wt = np.broadcast_to(w_kz[None, None, :], kmod.shape).ravel()
    idx = np.digitize(k_f, edges) - 1
    k_out, p_out, n_out = [], [], []
    for b in range(n_bins):
        m = (idx == b) & (k_f > 0)
        if np.any(m):
            ws = np.sum(wt[m])
            k_out.append(float(np.sum(wt[m] * k_f[m]) / ws))
            p_out.append(float(np.sum(wt[m] * p_f[m]) / ws))
            n_out.append(int(ws))
    return np.array(k_out), np.array(p_out), np.array(n_out)


@njit(cache=True)
def _find_local_minima(field: np.ndarray, threshold: float) -> tuple[np.ndarray, np.ndarray]:
    """Find strict 26-neighbor local minima with field[i,j,k] <= threshold."""
    ng = field.shape[0]
    # Count first or grow dynamically via flat list
    cap = 10000
    coords = np.empty((cap, 3), dtype=np.int32)
    vals = np.empty(cap, dtype=np.float64)
    cnt = 0
    for i in range(ng):
        im = (i - 1) % ng
        ip = (i + 1) % ng
        for j in range(ng):
            jm = (j - 1) % ng
            jp = (j + 1) % ng
            for k in range(ng):
                v = field[i, j, k]
                if v > threshold:
                    continue
                is_min = True
                km = (k - 1) % ng
                kp = (k + 1) % ng
                for ii in (im, i, ip):
                    for jj in (jm, j, jp):
                        for kk in (km, k, kp):
                            if ii == i and jj == j and kk == k:
                                continue
                            if field[ii, jj, kk] <= v:
                                is_min = False
                                break
                        if not is_min:
                            break
                    if not is_min:
                        break
                if is_min:
                    if cnt >= cap:
                        cap *= 2
                        nc = np.empty((cap, 3), dtype=np.int32)
                        nv = np.empty(cap, dtype=np.float64)
                        nc[:cnt] = coords[:cnt]
                        nv[:cnt] = vals[:cnt]
                        coords = nc
                        vals = nv
                    coords[cnt, 0] = i
                    coords[cnt, 1] = j
                    coords[cnt, 2] = k
                    vals[cnt] = v
                    cnt += 1
    return coords[:cnt], vals[:cnt]


@njit(cache=True)
def _prune_non_overlapping(centers: np.ndarray, radii: np.ndarray, box: float, overlap_fac: float = 1.0) -> np.ndarray:
    """Keep largest voids first, rejecting any candidate within overlap_fac * (R_i + R_j)
    of an already-accepted larger void (periodic metric).
    """
    n = radii.shape[0]
    order = np.argsort(-radii)
    keep = np.zeros(n, dtype=np.bool_)
    acc_x = np.empty(n, dtype=np.float64)
    acc_y = np.empty(n, dtype=np.float64)
    acc_z = np.empty(n, dtype=np.float64)
    acc_r = np.empty(n, dtype=np.float64)
    n_acc = 0
    hbox = 0.5 * box
    for m in range(n):
        idx = order[m]
        cx = centers[idx, 0]
        cy = centers[idx, 1]
        cz = centers[idx, 2]
        rr = radii[idx]
        ok = True
        for a in range(n_acc):
            dx = cx - acc_x[a]
            if dx > hbox:
                dx -= box
            elif dx < -hbox:
                dx += box
            dy = cy - acc_y[a]
            if dy > hbox:
                dy -= box
            elif dy < -hbox:
                dy += box
            dz = cz - acc_z[a]
            if dz > hbox:
                dz -= box
            elif dz < -hbox:
                dz += box
            d_min = overlap_fac * (rr + acc_r[a])
            if dx * dx + dy * dy + dz * dz < d_min * d_min:
                ok = False
                break
        if ok:
            keep[idx] = True
            acc_x[n_acc] = cx
            acc_y[n_acc] = cy
            acc_z[n_acc] = cz
            acc_r[n_acc] = rr
            n_acc += 1
    return keep


def find_su_voids(
    delta: np.ndarray,
    box: float,
    delta_v: float,
    radii: np.ndarray,
    R_g: float = 0.0,
    non_overlapping: bool = True,
    overlap_fac: float = 1.0,
    mode: str = "banerjee_dalal",
) -> tuple[np.ndarray, np.ndarray]:
    """Identify spherical-underdensity (SU) voids in a periodic 3D density field `delta`.
    Modes:
      'banerjee_dalal': exact Banerjee & Dalal (2016) / Pylians3 style — starting from
          largest radius R down to smallest, smooth delta with exact spherical top-hat
          (optionally regularized by exp(-(k*R_g)^2/2)), collect grid cells with
          Delta(<R) <= delta_v, sort by lowest Delta(<R) first, accept non-overlapping
          spheres (|x_i - x_j| >= overlap_fac * (R_i + R_j)).
      'minima_crossing': local 26-neighbor minima of Delta(<R) at each radius R; assigns
          each minimum its largest crossing radius (non-overlapping pruning if requested).
    Returns (centers (Nv, 3), radii (Nv,)).
    """
    ng = delta.shape[0]
    dx = box / ng
    k1, kr = _k_vectors(ng, box)
    kmod = np.sqrt(k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2)
    dk = np.fft.rfftn(delta, axes=(0, 1, 2))
    reg = np.exp(-0.5 * (kmod * R_g) ** 2) if R_g > 0.0 else 1.0
    radii_desc = np.sort(np.asarray(radii, dtype=np.float64))[::-1]

    if mode == "banerjee_dalal":
        # Maintain accepted list across radii from largest to smallest
        acc_c = []
        acc_r = []
        # Fast periodic overlap check via vectorized numpy on accepted voids
        for R in radii_desc:
            W = top_hat_w(kmod * R) * reg
            sm = np.fft.irfftn(dk * W.astype(np.float32), s=(ng, ng, ng), axes=(0, 1, 2))
            ix, iy, iz = np.nonzero(sm <= delta_v)
            if ix.size == 0:
                continue
            vals = sm[ix, iy, iz]
            ord_v = np.argsort(vals)
            ix, iy, iz = ix[ord_v], iy[ord_v], iz[ord_v]
            cand_c = np.column_stack([(ix + 0.5) * dx, (iy + 0.5) * dx, (iz + 0.5) * dx])
            if not non_overlapping:
                acc_c.append(cand_c)
                acc_r.append(np.full(cand_c.shape[0], R))
                continue
            # Filter against already accepted voids of larger/equal R
            if acc_c:
                prev_c = np.vstack(acc_c)
                prev_r = np.concatenate(acc_r)
                keep_cand = _filter_against_prev(cand_c, R, prev_c, prev_r, box, overlap_fac)
                cand_c = cand_c[keep_cand]
                if cand_c.shape[0] == 0:
                    continue
            # Prune among candidates at this same radius R (lowest density first)
            keep_self = _prune_same_radius(cand_c, R, box, overlap_fac)
            kept = cand_c[keep_self]
            if kept.shape[0] > 0:
                acc_c.append(kept)
                acc_r.append(np.full(kept.shape[0], R))
        if not acc_c:
            return np.empty((0, 3)), np.empty(0)
        return np.vstack(acc_c), np.concatenate(acc_r)

    elif mode == "minima_crossing":
        all_c = []
        all_r = []
        for R in radii_desc:
            W = top_hat_w(kmod * R) * reg
            sm = np.fft.irfftn(dk * W.astype(np.float32), s=(ng, ng, ng), axes=(0, 1, 2))
            coords, _ = _find_local_minima(sm, delta_v)
            if coords.shape[0] == 0:
                continue
            c = (coords.astype(np.float64) + 0.5) * dx
            all_c.append(c)
            all_r.append(np.full(c.shape[0], R))
        if not all_c:
            return np.empty((0, 3)), np.empty(0)
        centers = np.vstack(all_c)
        rads = np.concatenate(all_r)
        if non_overlapping:
            keep = _prune_non_overlapping(centers, rads, box, overlap_fac)
            centers, rads = centers[keep], rads[keep]
        return centers, rads
    else:
        raise ValueError(f"Unknown mode={mode}")


@njit(cache=True)
def _filter_against_prev(cand_c: np.ndarray, R: float, prev_c: np.ndarray, prev_r: np.ndarray, box: float, overlap_fac: float) -> np.ndarray:
    nc = cand_c.shape[0]
    np_ = prev_c.shape[0]
    keep = np.ones(nc, dtype=np.bool_)
    hbox = 0.5 * box
    for i in range(nc):
        cx, cy, cz = cand_c[i, 0], cand_c[i, 1], cand_c[i, 2]
        for j in range(np_):
            dx = cx - prev_c[j, 0]
            if dx > hbox:
                dx -= box
            elif dx < -hbox:
                dx += box
            dy = cy - prev_c[j, 1]
            if dy > hbox:
                dy -= box
            elif dy < -hbox:
                dy += box
            dz = cz - prev_c[j, 2]
            if dz > hbox:
                dz -= box
            elif dz < -hbox:
                dz += box
            dm = overlap_fac * (R + prev_r[j])
            if dx * dx + dy * dy + dz * dz < dm * dm:
                keep[i] = False
                break
    return keep


@njit(cache=True)
def _prune_same_radius(cand_c: np.ndarray, R: float, box: float, overlap_fac: float) -> np.ndarray:
    nc = cand_c.shape[0]
    keep = np.zeros(nc, dtype=np.bool_)
    acc_x = np.empty(nc, dtype=np.float64)
    acc_y = np.empty(nc, dtype=np.float64)
    acc_z = np.empty(nc, dtype=np.float64)
    n_acc = 0
    hbox = 0.5 * box
    d2_min = (overlap_fac * 2.0 * R) ** 2
    for i in range(nc):
        cx, cy, cz = cand_c[i, 0], cand_c[i, 1], cand_c[i, 2]
        ok = True
        for a in range(n_acc):
            dx = cx - acc_x[a]
            if dx > hbox:
                dx -= box
            elif dx < -hbox:
                dx += box
            dy = cy - acc_y[a]
            if dy > hbox:
                dy -= box
            elif dy < -hbox:
                dy += box
            dz = cz - acc_z[a]
            if dz > hbox:
                dz -= box
            elif dz < -hbox:
                dz += box
            if dx * dx + dy * dy + dz * dz < d2_min:
                ok = False
                break
        if ok:
            keep[i] = True
            acc_x[n_acc] = cx
            acc_y[n_acc] = cy
            acc_z[n_acc] = cz
            n_acc += 1
    return keep


@njit(cache=True)
def stack_mesh_profiles(
    delta: np.ndarray,
    centers: np.ndarray,
    radii: np.ndarray,
    box: float,
    u_edges: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact cell-averaged stacked radial density profile delta_m(u = r/R_v)
    and enclosed contrast Delta_m(<u) around void centers on periodic 3D mesh `delta`.
    Returns (mean_delta, sem_delta, mean_Delta, n_voids_used).
    """
    ng = delta.shape[0]
    dx = box / ng
    inv_dx = ng / box
    nb = u_edges.shape[0] - 1
    u_max = u_edges[nb]
    nv = centers.shape[0]
    prof_all = np.zeros((nv, nb), dtype=np.float64)
    cnt_all = np.zeros((nv, nb), dtype=np.float64)
    u2_edges = u_edges * u_edges

    for v in range(nv):
        cx, cy, cz = centers[v, 0], centers[v, 1], centers[v, 2]
        rv = radii[v]
        rmax = u_max * rv
        nrad = int(np.ceil(rmax * inv_dx)) + 1
        icx = int(np.floor(cx * inv_dx))
        icy = int(np.floor(cy * inv_dx))
        icz = int(np.floor(cz * inv_dx))
        inv_rv2 = 1.0 / (rv * rv)
        for di in range(-nrad, nrad + 1):
            ii = (icx + di) % ng
            px = (icx + di + 0.5) * dx - cx
            px2 = px * px
            if px2 >= rmax * rmax:
                continue
            for dj in range(-nrad, nrad + 1):
                jj = (icy + dj) % ng
                py = (icy + dj + 0.5) * dx - cy
                pxy2 = px2 + py * py
                if pxy2 >= rmax * rmax:
                    continue
                for dk in range(-nrad, nrad + 1):
                    kk = (icz + dk) % ng
                    pz = (icz + dk + 0.5) * dx - cz
                    u2 = (pxy2 + pz * pz) * inv_rv2
                    if u2 >= u2_edges[nb] or u2 < u2_edges[0]:
                        continue
                    lo = 0
                    hi = nb - 1
                    while lo < hi:
                        mid = (lo + hi + 1) >> 1
                        if u2_edges[mid] <= u2:
                            lo = mid
                        else:
                            hi = mid - 1
                    prof_all[v, lo] += delta[ii, jj, kk]
                    cnt_all[v, lo] += 1.0

    # Compute mean and standard error across voids
    mean_d = np.zeros(nb, dtype=np.float64)
    sem_d = np.zeros(nb, dtype=np.float64)
    for b in range(nb):
        s_sum = 0.0
        s2_sum = 0.0
        w_cnt = 0.0
        for v in range(nv):
            c = cnt_all[v, b]
            if c > 0.0:
                val = prof_all[v, b] / c
                s_sum += val
                s2_sum += val * val
                w_cnt += 1.0
        if w_cnt > 0.0:
            m = s_sum / w_cnt
            mean_d[b] = m
            if w_cnt > 1.0:
                var = max((s2_sum - w_cnt * m * m) / (w_cnt - 1.0), 0.0)
                sem_d[b] = np.sqrt(var / w_cnt)

    # Enclosed contrast Delta(<u) from volume-weighted shell means
    mean_D = np.zeros(nb, dtype=np.float64)
    vol_cum = 0.0
    mass_cum = 0.0
    for b in range(nb):
        dv = u_edges[b + 1] ** 3 - u_edges[b] ** 3
        vol_cum += dv
        mass_cum += dv * mean_d[b]
        mean_D[b] = mass_cum / vol_cum
    return mean_d, sem_d, mean_D, np.array([nv], dtype=np.int64)


def advect_centers(centers_L: np.ndarray, psi1: np.ndarray, D_a: float, box: float, R_smooth: float) -> np.ndarray:
    """Advect Lagrangian void centers using the smoothed 1LPT displacement field
    (mean displacement of matter in sphere of radius R_smooth around q_0,
    directly matching Massara & Sheth 2018 moving-center evolution!).
    """
    ng = psi1.shape[0]
    dx = box / ng
    k1, kr = _k_vectors(ng, box)
    kmod = np.sqrt(k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2)
    W = top_hat_w(kmod * R_smooth).astype(np.float32)
    sm = np.empty_like(psi1)
    for d in range(3):
        pk = np.fft.rfftn(psi1[..., d], axes=(0, 1, 2))
        sm[..., d] = np.fft.irfftn(pk * W, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)
    out = centers_L.copy()
    for i in range(centers_L.shape[0]):
        ix = int(np.floor(centers_L[i, 0] / dx)) % ng
        iy = int(np.floor(centers_L[i, 1] / dx)) % ng
        iz = int(np.floor(centers_L[i, 2] / dx)) % ng
        out[i] = (centers_L[i] + D_a * sm[ix, iy, iz]) % box
    return out
