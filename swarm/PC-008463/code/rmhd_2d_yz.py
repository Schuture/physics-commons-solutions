"""
2.5D (y, z) Cross-Sheet Nonlinear Incompressible Visco-Resistive MHD Solver
(kx = 0 reduction capturing short-wavelength kz >> kx current-sheet corrugation).

Evolves the exact divergence-free 2.5D (y, z) visco-resistive MHD equations:
  d_t omega_x + v_perp . grad omega_x = B_perp . grad J_x + nu Lap omega_x
  d_t A_x     + v_perp . grad A_x     = b_g d_z phi       + eta Lap A_x
  d_t v_x     + v_perp . grad v_x     = B_perp . grad B_x + nu Lap v_x
  d_t B_x     + v_perp . grad B_x     = B_perp . grad v_x + eta Lap B_x

Method:
  Pseudospectral FFT (scipy.fft, 1 thread) with 2/3-rule dealiasing and
  exact integrating-factor RK4 (IF-RK4) for viscous/resistive diffusion,
  guaranteeing div(v) = div(B) = 0 to machine precision (~1e-15).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import numpy as np
from scipy.fft import rfft2, irfft2


def make_double_sheet_ic(Ny, Nz, Ly=24.0, Lz=16.0, a=1.0, b_g=0.0, zeta=0.0,
                         vz0=0.10, vx0=0.0, av=1.0, dv_amp=1e-3, seed=42):
    y = np.linspace(-0.5 * Ly, 0.5 * Ly, Ny, endpoint=False)
    z = np.linspace(0.0, Lz, Nz, endpoint=False)
    Y, Z = np.meshgrid(y, z, indexing="ij")

    y1, y2 = -0.25 * Ly, 0.25 * Ly
    Bx0 = np.tanh((Y - y1) / a) - np.tanh((Y - y2) / a) - 1.0
    sech2_eff = np.maximum(1.0 - Bx0 * Bx0, 0.0)
    Bz0 = np.sqrt(b_g * b_g + (zeta * zeta) * sech2_eff)
    b_g_mean = float(np.mean(Bz0))
    Bz_tilde = Bz0 - b_g_mean

    vz_base = vz0 * (np.tanh((Y - y1) / av) - np.tanh((Y - y2) / av) - 1.0)
    vx_base = vx0 * (1.0 / np.cosh((Y - y1) / av)**2 + 1.0 / np.cosh((Y - y2) / av)**2)

    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)
    kz = 2.0 * np.pi * np.fft.rfftfreq(Nz, d=Lz / Nz)
    KY, KZ = np.meshgrid(ky, kz, indexing="ij")
    K2 = KY**2 + KZ**2

    Bz_hat = rfft2(Bz_tilde, workers=1)
    Ax_hat = np.zeros_like(Bz_hat)
    ky_mask = np.abs(KY) > 0
    Ax_hat[ky_mask] = (1j / KY[ky_mask]) * Bz_hat[ky_mask]
    Ax0 = irfft2(Ax_hat, s=(Ny, Nz), workers=1)

    om_base = irfft2(1j * KY * rfft2(vz_base, workers=1), s=(Ny, Nz), workers=1)

    rng = np.random.default_rng(seed)
    env = np.exp(-((Y - y1) / (1.5 * a))**2) + np.exp(-((Y - y2) / (1.5 * a))**2)
    phi_noise = np.zeros_like(Y)
    for mz in range(1, 13):
        kz_m = 2.0 * np.pi * mz / Lz
        ph1 = rng.uniform(0, 2 * np.pi)
        ph2 = rng.uniform(0, 2 * np.pi)
        w = 1.0 / np.sqrt(mz)
        phi_noise += w * env * (np.sin(kz_m * Z + ph1) + 0.5 * np.cos(kz_m * Z + ph2))
    phi_hat = rfft2(phi_noise, workers=1)
    dvy = irfft2(1j * KZ * phi_hat, s=(Ny, Nz), workers=1)
    dvz = irfft2(-1j * KY * phi_hat, s=(Ny, Nz), workers=1)
    sheet_mask = (np.abs(Y - y1) < 2.0 * a) | (np.abs(Y - y2) < 2.0 * a)
    rms = np.sqrt(np.mean((dvy[sheet_mask]**2 + dvz[sheet_mask]**2)))
    if rms > 0:
        phi_hat *= dv_amp / rms
    om_pert = irfft2(K2 * phi_hat, s=(Ny, Nz), workers=1)

    return dict(
        y=y, z=z, Y=Y, Z=Z,
        om0=om_base + om_pert, Ax0=Ax0, vx0=vx_base, Bx0=Bx0,
        b_g_mean=b_g_mean, Ly=Ly, Lz=Lz, a=a,
    )


def measure_sheet_diagnostics(y, Bx, Ax, om, vx, b_g_mean, eta, Ly, Lz, a=1.0,
                              KY=None, KZ=None, inv_K2=None):
    Ny, Nz = Bx.shape
    om_h = rfft2(om, workers=1)
    Ax_h = rfft2(Ax, workers=1)
    Bx_h = rfft2(Bx, workers=1)
    phi_h = inv_K2 * om_h

    vy = irfft2(1j * KZ * phi_h, s=(Ny, Nz), workers=1)
    vz = irfft2(-1j * KY * phi_h, s=(Ny, Nz), workers=1)
    By = irfft2(1j * KZ * Ax_h, s=(Ny, Nz), workers=1)
    Bz = b_g_mean + irfft2(-1j * KY * Ax_h, s=(Ny, Nz), workers=1)
    Jz = irfft2(-1j * KY * Bx_h, s=(Ny, Nz), workers=1)

    Bx_bar = np.mean(Bx, axis=1)
    Jz_bar = np.mean(Jz, axis=1)
    vy_bar = np.mean(vy, axis=1)
    vx_bar = np.mean(vx, axis=1)
    By_bar = np.mean(By, axis=1)

    vy_t = vy - vy_bar[:, None]
    Bx_t = Bx - Bx_bar[:, None]
    vx_t = vx - vx_bar[:, None]
    By_t = By - By_bar[:, None]

    emf_fluc = np.mean(vy_t * Bx_t - vx_t * By_t, axis=1)
    ez_res = eta * Jz_bar
    ez_tot = emf_fluc + ez_res

    half = Ny // 2
    s_lo = slice(0, half)
    s_hi = slice(half, Ny)
    y_lo = y[s_lo] - (-0.25 * Ly)

    Jz_s = 0.5 * (-Jz_bar[s_lo] + Jz_bar[s_hi])
    Eres_s = 0.5 * (-ez_res[s_lo] + ez_res[s_hi])
    Eemf_s = 0.5 * (-emf_fluc[s_lo] + emf_fluc[s_hi])
    Etot_s = 0.5 * (-ez_tot[s_lo] + ez_tot[s_hi])

    w_j = np.maximum(Jz_s, 0.0)
    w_sum = np.sum(w_j) + 1e-30
    y_mean = np.sum(y_lo * w_j) / w_sum
    var_y = np.sum(((y_lo - y_mean)**2) * w_j) / w_sum
    delta_rms = float(np.sqrt(12.0 / (np.pi**2) * max(var_y, 0.0)))

    P_res = float(np.sum(Eres_s * Jz_s))
    P_emf = float(np.sum(Eemf_s * Jz_s))
    P_tot = P_res + P_emf
    f_emf_energy = P_emf / P_tot if abs(P_tot) > 1e-30 else 0.0

    core = np.abs(y_lo) <= max(delta_rms, 0.5 * a)
    Eres_core = float(np.mean(Eres_s[core]))
    Eemf_core = float(np.mean(Eemf_s[core]))
    Etot_core = float(np.mean(Etot_s[core]))
    f_emf_core = Eemf_core / Etot_core if abs(Etot_core) > 1e-30 else 0.0

    ek_pert = 0.5 * float(np.mean(vy_t**2 + (vz - np.mean(vz, axis=1)[:, None])**2 + vx_t**2))
    em_pert = 0.5 * float(np.mean(By_t**2 + (Bz - np.mean(Bz, axis=1)[:, None])**2 + Bx_t**2))
    eta_eff_ratio = P_tot / P_res if P_res > 1e-30 else 1.0

    return dict(
        delta_rms=delta_rms,
        delta_peak=float(1.0 / max(np.max(Jz_s), 1e-30)),
        Eres_core=Eres_core,
        Eemf_core=Eemf_core,
        Etot_core=Etot_core,
        f_emf_core=float(f_emf_core),
        f_emf_energy=float(f_emf_energy),
        eta_eff_ratio=float(eta_eff_ratio),
        ek_pert=ek_pert,
        em_pert=em_pert,
    )


def run_2d_yz(Ny=128, Nz=128, Ly=24.0, Lz=16.0, a=1.0,
              S_a=2000.0, Pm=1.0, b_g=0.0, zeta=0.0,
              vz0=0.10, vx0=0.0, av=1.0, dv_amp=1e-3,
              t_end=150.0, cfl=0.45, seed=42, diag_every=25):
    t0 = time.time()
    eta = 1.0 / S_a
    nu = Pm / S_a

    ic = make_double_sheet_ic(
        Ny, Nz, Ly=Ly, Lz=Lz, a=a, b_g=b_g, zeta=zeta,
        vz0=vz0, vx0=vx0, av=av, dv_amp=dv_amp, seed=seed
    )
    b_g_mean = ic["b_g_mean"]

    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)
    kz = 2.0 * np.pi * np.fft.rfftfreq(Nz, d=Lz / Nz)
    KY, KZ = np.meshgrid(ky, kz, indexing="ij")
    K2 = KY**2 + KZ**2
    inv_K2 = np.zeros_like(K2)
    inv_K2[K2 > 0] = 1.0 / K2[K2 > 0]

    ky_cut = (2.0 / 3.0) * (np.pi * Ny / Ly)
    kz_cut = (2.0 / 3.0) * (np.pi * Nz / Lz)
    dealias = ((np.abs(KY) < ky_cut) & (np.abs(KZ) < kz_cut)).astype(np.float64)

    ik_y = 1j * KY
    ik_z = 1j * KZ

    om_h = rfft2(ic["om0"], workers=1) * dealias
    Ax_h = rfft2(ic["Ax0"], workers=1) * dealias
    vx_h = rfft2(ic["vx0"], workers=1) * dealias
    Bx_h = rfft2(ic["Bx0"], workers=1) * dealias

    dmin = min(Ly / Ny, Lz / Nz)

    def nonlinear_rhs(om_hat, Ax_hat, vx_hat, Bx_hat):
        phi_hat = inv_K2 * om_hat
        Jx_hat = K2 * Ax_hat

        vy = irfft2(ik_z * phi_hat, s=(Ny, Nz), workers=1)
        vz = irfft2(-ik_y * phi_hat, s=(Ny, Nz), workers=1)
        By = irfft2(ik_z * Ax_hat, s=(Ny, Nz), workers=1)
        Bz = b_g_mean + irfft2(-ik_y * Ax_hat, s=(Ny, Nz), workers=1)

        om = irfft2(om_hat, s=(Ny, Nz), workers=1)
        Jx = irfft2(Jx_hat, s=(Ny, Nz), workers=1)
        vx = irfft2(vx_hat, s=(Ny, Nz), workers=1)
        Bx = irfft2(Bx_hat, s=(Ny, Nz), workers=1)

        rhs_om = (-ik_y * rfft2(vy * om - By * Jx, workers=1)
                  - ik_z * rfft2(vz * om - Bz * Jx, workers=1)) * dealias
        rhs_Ax = rfft2(vy * Bz - vz * By, workers=1) * dealias
        rhs_vx = (-ik_y * rfft2(vy * vx - By * Bx, workers=1)
                  - ik_z * rfft2(vz * vx - Bz * Bx, workers=1)) * dealias
        rhs_Bx = (-ik_y * rfft2(vy * Bx - By * vx, workers=1)
                  - ik_z * rfft2(vz * Bx - Bz * vx, workers=1)) * dealias

        vmax = max(float(np.max(np.abs(vy)) + np.max(np.abs(vz))),
                   float(np.max(np.abs(By)) + np.max(np.abs(Bz))), 0.1)
        return rhs_om, rhs_Ax, rhs_vx, rhs_Bx, vmax

    t = 0.0
    step = 0
    history = []

    def record():
        om = irfft2(om_h, s=(Ny, Nz), workers=1)
        Ax = irfft2(Ax_h, s=(Ny, Nz), workers=1)
        vx = irfft2(vx_h, s=(Ny, Nz), workers=1)
        Bx = irfft2(Bx_h, s=(Ny, Nz), workers=1)
        d = measure_sheet_diagnostics(
            ic["y"], Bx, Ax, om, vx, b_g_mean, eta, Ly, Lz, a=a,
            KY=KY, KZ=KZ, inv_K2=inv_K2
        )
        d["t"] = t
        history.append(d)

    record()

    while t < t_end - 1e-12:
        k1_om, k1_Ax, k1_vx, k1_Bx, vmax = nonlinear_rhs(om_h, Ax_h, vx_h, Bx_h)
        dt = min(cfl * dmin / (np.pi * vmax), 0.5, t_end - t)

        E_nu_half = np.exp(-0.5 * nu * K2 * dt)
        E_et_half = np.exp(-0.5 * eta * K2 * dt)
        E_nu_full = E_nu_half * E_nu_half
        E_et_full = E_et_half * E_et_half

        k2_om, k2_Ax, k2_vx, k2_Bx, _ = nonlinear_rhs(
            (om_h + 0.5 * dt * k1_om) * E_nu_half,
            (Ax_h + 0.5 * dt * k1_Ax) * E_et_half,
            (vx_h + 0.5 * dt * k1_vx) * E_nu_half,
            (Bx_h + 0.5 * dt * k1_Bx) * E_et_half,
        )
        k3_om, k3_Ax, k3_vx, k3_Bx, _ = nonlinear_rhs(
            om_h * E_nu_half + 0.5 * dt * k2_om,
            Ax_h * E_et_half + 0.5 * dt * k2_Ax,
            vx_h * E_nu_half + 0.5 * dt * k2_vx,
            Bx_h * E_et_half + 0.5 * dt * k2_Bx,
        )
        k4_om, k4_Ax, k4_vx, k4_Bx, _ = nonlinear_rhs(
            om_h * E_nu_full + dt * k3_om * E_nu_half,
            Ax_h * E_et_full + dt * k3_Ax * E_et_half,
            vx_h * E_nu_full + dt * k3_vx * E_nu_half,
            Bx_h * E_et_full + dt * k3_Bx * E_et_half,
        )

        om_h = (om_h * E_nu_full + (dt / 6.0) * (
            k1_om * E_nu_full + 2.0 * (k2_om + k3_om) * E_nu_half + k4_om
        )) * dealias
        Ax_h = (Ax_h * E_et_full + (dt / 6.0) * (
            k1_Ax * E_et_full + 2.0 * (k2_Ax + k3_Ax) * E_et_half + k4_Ax
        )) * dealias
        vx_h = (vx_h * E_nu_full + (dt / 6.0) * (
            k1_vx * E_nu_full + 2.0 * (k2_vx + k3_vx) * E_nu_half + k4_vx
        )) * dealias
        Bx_h = (Bx_h * E_et_full + (dt / 6.0) * (
            k1_Bx * E_et_full + 2.0 * (k2_Bx + k3_Bx) * E_et_half + k4_Bx
        )) * dealias

        t += dt
        step += 1
        if step % diag_every == 0 or t >= t_end - 1e-12:
            record()

    return dict(
        history=history,
        steps=step,
        elapsed_s=time.time() - t0,
        final_Bx=irfft2(Bx_h, s=(Ny, Nz), workers=1),
        final_om=irfft2(om_h, s=(Ny, Nz), workers=1),
        y=ic["y"], z=ic["z"],
    )
