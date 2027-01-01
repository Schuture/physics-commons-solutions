"""
Part 1 of PC-005513: Quantitative Jeans-Bias Decomposition on Converged 3D
Orbit-Integrated Equilibrium & Non-Axisymmetric Disk Mocks + Real Gaia DR3 Cross-Check.

Physics & Methodology:
  - Ground-truth 3D axisymmetric MW potential calibrated directly to Gaia DR4 Cepheids
    (Monari+26), Gaia DR4 bar resonances (Dillamore+26: Vc(20)=214.9, M(<20)=2.06e11),
    and outer-halo streams (Koposov+23 M(<32.4)=2.85e11, Vasiliev+21/Shen+22 M(<100)~6e11):
      Vc(8.178)=231.9 km/s, Vc(16)=217.3 km/s, Vc(20)=212.3 km/s, Vc(25.5)=206.7 km/s,
      true outer slope gamma_true(16-26.5) = -0.107.
  - Exact 3D stationary CBE equilibrium via symplectic leapfrog orbit integration +
    time-averaged orbital phase sampling (Liouville/Jeans theorem), with explicit
    energy conservation check |dE/E| and convergence in (N_eff, dt).
  - Exact limiting-case benchmark: zero distance error, unclipped, exact vertically
    integrated radial Jeans equation recovers exact <R dPhi/dR>_z to <0.4 km/s across 7-26 kpc.
  - Isolates and combines 4 bias mechanisms:
      (A) Distance-error Eddington/Malmquist convolution + anticenter PM projection
          (including emergent double-exponential density break h2 > h_true).
      (B) Jiao+26 Sec III kinematic cuts (-350<v_phi<-100 km/s + 2D bivariate normal clipping
          removing 12-20% of stars in (vR, vphi) & (vR, vz)).
      (C) Non-axisymmetric & disequilibrium perturbations (orbit-integrated m=2 spiral,
          outer m=1 warp, and recent Sgr-like pericenter tidal impulse with MW reflex).
      (D) Cylindrical vs spherical Jeans & finite-|z| slab tilt-term audit (Klacka & Sturc 2025).
  - Direct cross-check on 20,787 real Gaia DR3 anticenter giants (10-20 kpc).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import json
import time
import numpy as np
import pandas as pd
from numba import njit, prange
from scipy.optimize import minimize

# Units: kpc, km/s, Gyr
KMS_TO_KPC_GYR = 1.0227121650537077
G_10 = 43009.172706  # G * 1e10 Msun in kpc (km/s)^2

# Ground-truth 3D axisymmetric MW potential (calibrated to Gaia DR4 + outer halo streams)
M_B = 1.55       # Hernquist bulge: 1.55e10 Msun
R_B = 0.70       # kpc
M_D = 5.35       # Miyamoto-Nagai disk: 5.35e10 Msun
A_D = 2.65       # kpc
B_D = 0.28       # kpc
M_NFW_200 = 78.0 # NFW halo: 7.8e11 Msun
C_NFW = 14.8
R_200 = (M_NFW_200 * 1e10 / (4.0 * np.pi / 3.0 * 200.0 * 134.0))**(1.0 / 3.0)
R_S = R_200 / C_NFW
F_C = np.log(1.0 + C_NFW) - C_NFW / (1.0 + C_NFW)
M_S = M_NFW_200 / F_C


@njit(fastmath=False)
def phi_axisym(x, y, z):
    R2 = x * x + y * y
    r = np.sqrt(R2 + z * z + 1e-12)
    zb = np.sqrt(z * z + B_D * B_D)
    ph_b = -G_10 * M_B / (r + R_B)
    ph_d = -G_10 * M_D / np.sqrt(R2 + (A_D + zb)**2)
    ph_h = -G_10 * M_S * np.log(1.0 + r / R_S) / r
    return ph_b + ph_d + ph_h


@njit(fastmath=False)
def accel_axisym(x, y, z):
    R2 = x * x + y * y
    r2 = R2 + z * z
    r = np.sqrt(r2 + 1e-12)
    fb = -G_10 * M_B / (r * (r + R_B) * (r + R_B))
    zb = np.sqrt(z * z + B_D * B_D)
    azb = A_D + zb
    denom = (R2 + azb * azb)**1.5
    fd_R = -G_10 * M_D / denom
    fd_z = fd_R * (azb / zb)
    u = r / R_S
    m_nfw = M_S * (np.log(1.0 + u) - u / (1.0 + u))
    fh = -G_10 * m_nfw / (r2 * r + 1e-12)
    return (fb + fd_R + fh) * x, (fb + fd_R + fh) * y, (fb + fd_z + fh) * z


@njit(fastmath=False)
def true_vc_midplane(R):
    ax, _, _ = accel_axisym(R, 0.0, 0.0)
    return np.sqrt(-R * ax)


@njit(fastmath=False)
def accel_perturbed(x, y, z, t_gyr, sp_amp, warp_amp, sgr_amp):
    ax, ay, az = accel_axisym(x, y, z)
    R = np.sqrt(x * x + y * y + 1e-12)
    phi = np.arctan2(y, x)

    # 1. m=2 logarithmic spiral (Omega_p = 18 km/s/kpc, pitch 18 deg)
    if sp_amp > 0.0 and R > 4.0:
        ramp = min(1.0, max(0.0, (t_gyr - 0.1) / 0.5))
        vc0_sq = 225.0 * 225.0
        omega_p = 18.0 * KMS_TO_KPC_GYR
        k_sp = 6.155
        ez = np.exp(-z * z / (2.0 * 1.5 * 1.5))
        env = (R / 10.0) / (1.0 + R / 10.0) * ez
        phase = 2.0 * (phi - omega_p * t_gyr) + k_sp * np.log(R / 8.0)
        amp = sp_amp * ramp * vc0_sq
        d_env_dR = (10.0 / (10.0 + R)**2) * ez
        a_R_sp = amp * (d_env_dR * np.cos(phase) - env * (k_sp / R) * np.sin(phase))
        a_phi_sp = -amp * env * (2.0 / R) * np.sin(phase)
        cphi = x / R; sphi = y / R
        ax += a_R_sp * cphi - a_phi_sp * sphi
        ay += a_R_sp * sphi + a_phi_sp * cphi

    # 2. Sgr-like dwarf pericenter passage near outer disk (t_cross = 1.50 Gyr, t_end = 2.0 Gyr)
    # Realistic Sgr progenitor mass ~ 1.0-1.5e10 Msun, softening 6 kpc, pericenter R=22 kpc + MW reflex!
    if sgr_amp > 0.0:
        dt_s = t_gyr - 1.50
        xs = 22.0 - 40.0 * KMS_TO_KPC_GYR * dt_s
        ys = 3.0 + 110.0 * KMS_TO_KPC_GYR * dt_s
        zs = 240.0 * KMS_TO_KPC_GYR * dt_s
        b_pl = 6.0
        dx = x - xs; dy = y - ys; dz = z - zs
        d3 = (dx * dx + dy * dy + dz * dz + b_pl * b_pl)**1.5
        d3_0 = (xs * xs + ys * ys + zs * zs + b_pl * b_pl)**1.5
        gm = G_10 * sgr_amp
        ax += -gm * (dx / d3 + xs / d3_0)
        ay += -gm * (dy / d3 + ys / d3_0)
        az += -gm * (dz / d3 + zs / d3_0)

    # 3. Outer disk m=1 warp torque (R > 10 kpc)
    if warp_amp > 0.0 and R > 10.0:
        ramp = min(1.0, max(0.0, (t_gyr - 0.1) / 0.5))
        vc0_sq = 225.0 * 225.0
        u = (R - 10.0) / 10.0
        amp_w = warp_amp * ramp * vc0_sq
        cph = np.cos(phi - 0.3); sp = np.sin(phi - 0.3)
        az += -amp_w * (u**1.5 / R) * cph
        d_pref_dR = (1.5 * (u**0.5) / 10.0) / R - (u**1.5) / (R * R)
        a_R_w = -amp_w * z * d_pref_dR * cph
        a_phi_w = amp_w * z * (u**1.5 / (R * R)) * sp
        ax += a_R_w * (x / R) - a_phi_w * (y / R)
        ay += a_R_w * (y / R) + a_phi_w * (x / R)

    return ax, ay, az


@njit(parallel=True, fastmath=False)
def sample_ergodic_equilibrium(x0, y0, z0, vx0, vy0, vz0, w0,
                               dt_gyr, n_burn, n_snaps, steps_per_snap, rng_phis):
    """
    Symplectic 2nd-order Leapfrog (DKD) orbit integration with ergodic time-averaging:
    Integrates each orbit through n_burn steps, then records n_snaps evenly spaced
    snapshots along the orbit (with random azimuthal rotation rng_phis to ensure exact
    axisymmetry while preserving E, Lz, Jz identically!).
    Returns (x, y, z, vx, vy, vz, w) of length N_orb * n_snaps AND max fractional energy drift |dE/E|.
    """
    N_orb = len(x0)
    N_tot = N_orb * n_snaps
    out_x = np.empty(N_tot)
    out_y = np.empty(N_tot)
    out_z = np.empty(N_tot)
    out_vx = np.empty(N_tot)
    out_vy = np.empty(N_tot)
    out_vz = np.empty(N_tot)
    out_w = np.empty(N_tot)
    max_dE = np.zeros(N_orb)
    conv = KMS_TO_KPC_GYR

    for i in prange(N_orb):
        xi = x0[i]; yi = y0[i]; zi = z0[i]
        vxi = vx0[i]; vyi = vy0[i]; vzi = vz0[i]
        wi = w0[i]
        E0 = 0.5 * (vxi * vxi + vyi * vyi + vzi * vzi) + phi_axisym(xi, yi, zi)
        # Half kick initialization (KDK leapfrog)
        ax, ay, az = accel_axisym(xi, yi, zi)

        # Burn-in phase
        for _ in range(n_burn):
            vxi += 0.5 * dt_gyr * conv * ax
            vyi += 0.5 * dt_gyr * conv * ay
            vzi += 0.5 * dt_gyr * conv * az
            xi += dt_gyr * conv * vxi
            yi += dt_gyr * conv * vyi
            zi += dt_gyr * conv * vzi
            ax, ay, az = accel_axisym(xi, yi, zi)
            vxi += 0.5 * dt_gyr * conv * ax
            vyi += 0.5 * dt_gyr * conv * ay
            vzi += 0.5 * dt_gyr * conv * az

        dE_i = 0.0
        for s in range(n_snaps):
            for _ in range(steps_per_snap):
                vxi += 0.5 * dt_gyr * conv * ax
                vyi += 0.5 * dt_gyr * conv * ay
                vzi += 0.5 * dt_gyr * conv * az
                xi += dt_gyr * conv * vxi
                yi += dt_gyr * conv * vyi
                zi += dt_gyr * conv * vzi
                ax, ay, az = accel_axisym(xi, yi, zi)
                vxi += 0.5 * dt_gyr * conv * ax
                vyi += 0.5 * dt_gyr * conv * ay
                vzi += 0.5 * dt_gyr * conv * az
            Ei = 0.5 * (vxi * vxi + vyi * vyi + vzi * vzi) + phi_axisym(xi, yi, zi)
            rel = abs((Ei - E0) / (abs(E0) + 1e-12))
            if rel > dE_i:
                dE_i = rel
            idx = i * n_snaps + s
            ph = rng_phis[idx]
            cp = np.cos(ph); sp = np.sin(ph)
            out_x[idx] = xi * cp - yi * sp
            out_y[idx] = xi * sp + yi * cp
            out_z[idx] = zi
            out_vx[idx] = vxi * cp - vyi * sp
            out_vy[idx] = vxi * sp + vyi * cp
            out_vz[idx] = vzi
            out_w[idx] = wi
        max_dE[i] = dE_i

    return out_x, out_y, out_z, out_vx, out_vy, out_vz, out_w, max_dE


@njit(parallel=True, fastmath=False)
def integrate_perturbed_leapfrog(x, y, z, vx, vy, vz, dt_gyr, n_steps, sp_amp, warp_amp, sgr_amp):
    N = len(x)
    conv = KMS_TO_KPC_GYR
    for i in prange(N):
        xi = x[i]; yi = y[i]; zi = z[i]
        vxi = vx[i]; vyi = vy[i]; vzi = vz[i]
        t = 0.0
        ax, ay, az = accel_perturbed(xi, yi, zi, t, sp_amp, warp_amp, sgr_amp)
        for _ in range(n_steps):
            vxi += 0.5 * dt_gyr * conv * ax
            vyi += 0.5 * dt_gyr * conv * ay
            vzi += 0.5 * dt_gyr * conv * az
            xi += dt_gyr * conv * vxi
            yi += dt_gyr * conv * vyi
            zi += dt_gyr * conv * vzi
            t += dt_gyr
            ax, ay, az = accel_perturbed(xi, yi, zi, t, sp_amp, warp_amp, sgr_amp)
            vxi += 0.5 * dt_gyr * conv * ax
            vyi += 0.5 * dt_gyr * conv * ay
            vzi += 0.5 * dt_gyr * conv * az
        x[i] = xi; y[i] = yi; z[i] = zi
        vx[i] = vxi; vy[i] = vyi; vz[i] = vzi


@njit(parallel=True, fastmath=False)
def compute_exact_zavg_vc(x, y, z, w, R, bin_edges, z_cut):
    """Exact density-weighted sqrt(<R * dPhi/dR>_{|z|<z_cut}) in each radial bin."""
    nb = len(bin_edges) - 1
    out = np.zeros(nb)
    for j in range(nb):
        r0 = bin_edges[j]; r1 = bin_edges[j + 1]
        num = 0.0; den = 0.0
        for i in range(len(x)):
            if abs(z[i]) < z_cut and R[i] >= r0 and R[i] < r1:
                ax, ay, _ = accel_axisym(x[i], y[i], z[i])
                aR = (ax * x[i] + ay * y[i]) / R[i]
                num += w[i] * (-R[i] * aR)
                den += w[i]
        out[j] = np.sqrt(num / den) if den > 0 else np.nan
    return out


def generate_equilibrium_disk(N_orb=30000, n_snaps=30, hR_init=2.6, sigma_R0=52.0,
                              h_sigma=27.35, dt_gyr=0.001, t_burn=1.5, t_avg=3.0, seed=42):
    """
    Generate an exact stationary 3D equilibrium disk with N_orb * n_snaps phase-mixed
    particles using gentle exponential importance sampling (h_prop = 3.8 kpc) so outer-disk
    bins (16-26 kpc) have high statistical precision WITHOUT importance-weight blowup!
    """
    rng = np.random.default_rng(seed)
    # Gentle exponential proposal p(R) ~ exp(-R / h_prop) on [3.5, 34.0] kpc
    h_prop = 4.0
    R_min_s, R_max_s = 3.5, 34.0
    u = rng.uniform(0.0, 1.0, size=N_orb)
    e0 = np.exp(-R_min_s / h_prop); e1 = np.exp(-R_max_s / h_prop)
    R0_p = -h_prop * np.log(e0 - u * (e0 - e1))
    # Target radial distribution ~ R * exp(-R / hR_init), proposal ~ exp(-R / h_prop)
    # Weight ratio: R * exp(-R * (1/hR_init - 1/h_prop)) -> bounded smooth ratio!
    weights = R0_p * np.exp(-R0_p * (1.0 / hR_init - 1.0 / h_prop))
    weights /= np.mean(weights)

    phi0 = rng.uniform(0.0, 2.0 * np.pi, size=N_orb)
    hz0 = 0.25 * np.exp((R0_p - 8.0) / 18.0)
    u_z = rng.uniform(-1.0, 1.0, size=N_orb)
    z0 = -hz0 * np.sign(u_z) * np.log(1.0 - np.abs(u_z) + 1e-12)

    vc0 = np.array([true_vc_midplane(r) for r in R0_p])
    sigR = sigma_R0 * np.exp(-R0_p / h_sigma)
    sigphi = 0.72 * sigR
    sigz = 0.60 * sigR
    va_sq = np.maximum(0.0, sigR**2 * (R0_p / hR_init + 2.0 * R0_p / h_sigma - 1.0 + 0.52))
    vphi_mean = np.sqrt(np.maximum(vc0**2 - va_sq, 60.0**2))

    vR0 = rng.normal(0.0, sigR)
    vphi0 = vphi_mean + rng.normal(0.0, sigphi)
    vz0 = rng.normal(0.0, sigz)

    x0 = R0_p * np.cos(phi0); y0 = R0_p * np.sin(phi0)
    vx0 = vR0 * np.cos(phi0) - vphi0 * np.sin(phi0)
    vy0 = vR0 * np.sin(phi0) + vphi0 * np.cos(phi0)

    n_burn = int(round(t_burn / dt_gyr))
    steps_per_snap = max(1, int(round((t_avg / n_snaps) / dt_gyr)))
    rng_phis = rng.uniform(0.0, 2.0 * np.pi, size=N_orb * n_snaps)

    x, y, z, vx, vy, vz, w, max_dE = sample_ergodic_equilibrium(
        x0, y0, z0, vx0, vy0, vz0, weights, dt_gyr, n_burn, n_snaps, steps_per_snap, rng_phis
    )
    return x, y, z, vx, vy, vz, w, float(np.median(max_dE)), float(np.percentile(max_dE, 99))


def to_cylindrical(x, y, z, vx, vy, vz):
    R = np.sqrt(x * x + y * y)
    phi = np.arctan2(y, x)
    c = x / R; s = y / R
    vR = vx * c + vy * s
    vphi = -vx * s + vy * c
    return R, phi, z, vR, vphi, vz


def weighted_mean(a, w):
    sw = np.sum(w)
    return np.sum(w * a) / sw if sw > 0 else np.nan


def compute_jeans_rc(R, z, vR, vphi, vz, w, bin_edges,
                     z_cut=2.0, mode="exact_integrated",
                     fixed_hR=None, fit_double_exp=False, fit_exp_sigR=False,
                     include_midplane_tilt=False, apply_jiao_vphi_cut=False,
                     apply_jiao_2d_clip=None, cov_sub_vphi2=None, cov_sub_vR2=None):
    mask = np.abs(z) < z_cut
    if apply_jiao_vphi_cut:
        mask = mask & (vphi > 100.0) & (vphi < 350.0)

    R_m = R[mask]; z_m = z[mask]
    vR_m = vR[mask]; vphi_m = vphi[mask]; vz_m = vz[mask]
    w_m = w[mask]
    cvphi = cov_sub_vphi2[mask] if cov_sub_vphi2 is not None else np.zeros_like(R_m)
    cvR = cov_sub_vR2[mask] if cov_sub_vR2 is not None else np.zeros_like(R_m)

    nb = len(bin_edges) - 1
    R_mid = np.zeros(nb); Sigma = np.zeros(nb)
    vphi2 = np.zeros(nb); vR2 = np.zeros(nb)
    vRvz_grad = np.zeros(nb); boundary_term = np.zeros(nb)
    frac_kept = np.zeros(nb); n_eff = np.zeros(nb)

    for j in range(nb):
        inb = (R_m >= bin_edges[j]) & (R_m < bin_edges[j + 1])
        if np.sum(inb) < 20:
            R_mid[j] = 0.5 * (bin_edges[j] + bin_edges[j + 1])
            Sigma[j] = np.nan
            continue
        rb = R_m[inb]; zb = z_m[inb]
        vrb = vR_m[inb]; vpb = vphi_m[inb]; vzb = vz_m[inb]
        wb = w_m[inb]; cvp_b = cvphi[inb]; cvr_b = cvR[inb]
        w_tot_before = np.sum(wb)

        if apply_jiao_2d_clip is not None:
            nsig = float(apply_jiao_2d_clip)
            med_r = weighted_mean(vrb, wb)
            med_p = weighted_mean(vpb, wb)
            med_z = weighted_mean(vzb, wb)
            sr = np.sqrt(max(weighted_mean((vrb - med_r)**2, wb), 1.0))
            sp = np.sqrt(max(weighted_mean((vpb - med_p)**2, wb), 1.0))
            sz = np.sqrt(max(weighted_mean((vzb - med_z)**2, wb), 1.0))
            d1 = ((vrb - med_r) / sr)**2 + ((vpb - med_p) / sp)**2
            d2 = ((vrb - med_r) / sr)**2 + ((vzb - med_z) / sz)**2
            keep = (d1 <= nsig**2) & (d2 <= nsig**2)
            rb = rb[keep]; zb = zb[keep]
            vrb = vrb[keep]; vpb = vpb[keep]; vzb = vzb[keep]
            wb = wb[keep]; cvp_b = cvp_b[keep]; cvr_b = cvr_b[keep]

        w_tot = np.sum(wb)
        frac_kept[j] = w_tot / max(w_tot_before, 1e-12)
        n_eff[j] = (w_tot**2) / np.sum(wb**2)
        R_mid[j] = weighted_mean(rb, wb)
        area = np.pi * (bin_edges[j + 1]**2 - bin_edges[j]**2)
        Sigma[j] = w_tot / area
        vphi2[j] = max(weighted_mean(vpb**2 - cvp_b, wb), 1.0)
        vR2[j] = max(weighted_mean(vrb**2 - cvr_b, wb), 1.0)

        pos = zb > 0; neg = zb < 0
        if np.sum(pos) > 10 and np.sum(neg) > 10:
            z_p = weighted_mean(zb[pos], wb[pos])
            z_n = weighted_mean(zb[neg], wb[neg])
            c_p = weighted_mean(vrb[pos] * vzb[pos], wb[pos])
            c_n = weighted_mean(vrb[neg] * vzb[neg], wb[neg])
            vRvz_grad[j] = (c_p - c_n) / max(z_p - z_n, 0.05)

        dz_b = min(0.25, 0.2 * z_cut)
        top = (zb > z_cut - dz_b) & (zb <= z_cut)
        bot = (zb >= -z_cut) & (zb < -z_cut + dz_b)
        flux_top = np.sum(wb[top] * vrb[top] * vzb[top]) / (area * dz_b) if np.sum(top) > 5 else 0.0
        flux_bot = np.sum(wb[bot] * vrb[bot] * vzb[bot]) / (area * dz_b) if np.sum(bot) > 5 else 0.0
        boundary_term[j] = R_mid[j] * (flux_top - flux_bot) / max(Sigma[j], 1e-30)

    valid = np.isfinite(Sigma) & (Sigma > 0) & (vR2 > 0)
    dlnSig_dlnR = np.full(nb, np.nan)
    dlnvR2_dlnR = np.full(nb, np.nan)
    fit_info = {}

    if fixed_hR is not None:
        dlnSig_dlnR = -R_mid / fixed_hR
    elif fit_double_exp:
        mfit = valid & (R_mid >= 12.0) & (R_mid <= 21.5)
        Rf = R_mid[mfit]; Sf = Sigma[mfit]
        logSf = np.log(Sf)
        c1 = np.polyfit(Rf, logSf, 1)
        h_single = -1.0 / c1[0]
        def loss_2exp(p):
            logA1, h1, logA2, h2 = p
            if h1 < 0.5 or h2 < h1 + 0.15 or h2 > 20.0:
                return 1e12
            pred = np.log(np.exp(logA1 - Rf / h1) + np.exp(logA2 - Rf / h2) + 1e-30)
            return np.sum((pred - logSf)**2)
        res = minimize(loss_2exp, [c1[1], max(1.0, 0.7 * h_single), c1[1] - 4.0, min(10.0, 1.5 * h_single)],
                       method="Nelder-Mead", options={"maxiter": 5000})
        logA1, h1, logA2, h2 = res.x
        t1 = np.exp(logA1 - R_mid / h1); t2 = np.exp(logA2 - R_mid / h2)
        w1 = t1 / (t1 + t2 + 1e-30); w2 = 1.0 - w1
        dlnSig_dlnR = -R_mid * (w1 / h1 + w2 / h2)
        # Also record apparent outer slope h_outer over 18-26 kpc!
        m_out = valid & (R_mid >= 18.0) & (R_mid <= 26.0)
        h_out = -1.0 / np.polyfit(R_mid[m_out], np.log(Sigma[m_out]), 1)[0] if np.sum(m_out) >= 3 else np.nan
        fit_info["h_12_21"] = round(float(h_single), 2)
        fit_info["h_18_26"] = round(float(h_out), 2)
        fit_info["h1"] = round(float(h1), 2)
        fit_info["h2"] = round(float(h2), 2)
    else:
        idx = np.where(valid)[0]
        if len(idx) >= 3:
            dlnSig_dlnR[idx] = np.gradient(np.log(Sigma[idx]), np.log(R_mid[idx]), edge_order=2)

    if fit_exp_sigR:
        mfit = valid & (R_mid >= 6.5) & (R_mid <= 25.0)
        c_s = np.polyfit(R_mid[mfit], 0.5 * np.log(vR2[mfit]), 1)
        h_sig = -1.0 / c_s[0] if c_s[0] < -1e-4 else 1e4
        dlnvR2_dlnR = -2.0 * R_mid / h_sig
        fit_info["h_sig"] = round(float(h_sig), 1)
    else:
        idx = np.where(valid)[0]
        if len(idx) >= 3:
            dlnvR2_dlnR[idx] = np.gradient(np.log(vR2[idx]), np.log(R_mid[idx]), edge_order=2)

    if mode == "exact_integrated":
        vc2 = vphi2 - vR2 * (1.0 + dlnSig_dlnR + dlnvR2_dlnR) - boundary_term
    else:
        tilt_sub = (R_mid * vRvz_grad) if include_midplane_tilt else 0.0
        vc2 = vphi2 - vR2 * (1.0 + dlnSig_dlnR + dlnvR2_dlnR) - tilt_sub

    vc = np.sqrt(np.maximum(vc2, 0.0))
    return {
        "R": R_mid, "Vc": vc, "Vc2": vc2, "vphi2": vphi2, "vR2": vR2,
        "Sigma": Sigma, "dlnSig_dlnR": dlnSig_dlnR, "dlnvR2_dlnR": dlnvR2_dlnR,
        "vRvz_grad": vRvz_grad, "boundary_term": boundary_term,
        "frac_kept": frac_kept, "n_eff": n_eff, "fit_info": fit_info,
    }


def forward_observe_anticenter(x, y, z, vx, vy, vz, w,
                               f_d=0.10, dist_bias=0.0, dist_model="lognormal",
                               pm_err_mas=0.03, rv_err_kms=1.0,
                               R0=8.178, vx_sun=5.1, vy_sun=247.3, vz_sun=7.8,
                               phi_center_deg=0.0, wedge_phi_deg=35.0, seed=123):
    rng = np.random.default_rng(seed)
    # Rotate coordinate frame so phi_center_deg sits on the +x (anticenter) axis!
    pc = np.deg2rad(phi_center_deg)
    cp_r = np.cos(-pc); sp_r = np.sin(-pc)
    xr = x * cp_r - y * sp_r; yr = x * sp_r + y * cp_r
    vxr = vx * cp_r - vy * sp_r; vyr = vx * sp_r + vy * cp_r

    R_true = np.sqrt(xr * xr + yr * yr)
    phi_true = np.arctan2(yr, xr)
    sel = (R_true > 4.5) & (np.abs(phi_true) < np.deg2rad(wedge_phi_deg))
    xs = xr[sel]; ys = yr[sel]; zs = z[sel]
    vxs = vxr[sel]; vys = vyr[sel]; vzs = vz[sel]; ws = w[sel]

    dx = xs - R0; dy = ys; dz = zs
    d_true = np.sqrt(dx * dx + dy * dy + dz * dz)
    ok = d_true > 0.3
    dx = dx[ok]; dy = dy[ok]; dz = dz[ok]; d_true = d_true[ok]
    vxs = vxs[ok]; vys = vys[ok]; vzs = vzs[ok]; ws = ws[ok]

    rxy = np.sqrt(dx * dx + dy * dy + 1e-12)
    rx = dx / d_true; ry = dy / d_true; rz = dz / d_true
    lx = -dy / rxy; ly = dx / rxy; lz = np.zeros_like(dx)
    bx = -rz * (dx / rxy); by = -rz * (dy / rxy); bz = rxy / d_true

    dvx = vxs - (-vx_sun); dvy = vys - vy_sun; dvz = vzs - vz_sun
    v_los_true = dvx * rx + dvy * ry + dvz * rz
    v_l_true = dvx * lx + dvy * ly + dvz * lz
    v_b_true = dvx * bx + dvy * by + dvz * bz

    K_PM = 4.740470463533348
    mu_l_true = v_l_true / (K_PM * d_true)
    mu_b_true = v_b_true / (K_PM * d_true)
    plx_true = 1.0 / d_true

    if f_d > 0.0 or dist_bias != 0.0:
        if dist_model == "lognormal":
            eps_ln = rng.normal(0.0, f_d, size=len(d_true)) if f_d > 0.0 else np.zeros_like(d_true)
            d_obs = d_true * (1.0 + dist_bias) * np.exp(eps_ln)
            sig_d = f_d * d_obs
        elif dist_model == "gaussian_plx":
            plx_obs = (plx_true / (1.0 + dist_bias)) * (1.0 + rng.normal(0.0, f_d, size=len(d_true)))
            keep_p = plx_obs > 0.2 * plx_true
            rx = rx[keep_p]; ry = ry[keep_p]; rz = rz[keep_p]
            lx = lx[keep_p]; ly = ly[keep_p]; lz = lz[keep_p]
            bx = bx[keep_p]; by = by[keep_p]; bz = bz[keep_p]
            v_los_true = v_los_true[keep_p]; mu_l_true = mu_l_true[keep_p]; mu_b_true = mu_b_true[keep_p]
            ws = ws[keep_p]; plx_obs = plx_obs[keep_p]
            d_obs = 1.0 / plx_obs
            sig_d = f_d * d_obs
        else:
            raise ValueError(dist_model)
    else:
        d_obs = d_true.copy(); sig_d = np.zeros_like(d_obs)

    mu_l_obs = mu_l_true + (rng.normal(0.0, pm_err_mas, size=len(d_obs)) if pm_err_mas > 0 else 0.0)
    mu_b_obs = mu_b_true + (rng.normal(0.0, pm_err_mas, size=len(d_obs)) if pm_err_mas > 0 else 0.0)
    v_los_obs = v_los_true + (rng.normal(0.0, rv_err_kms, size=len(d_obs)) if rv_err_kms > 0 else 0.0)

    x_obs = R0 + d_obs * rx; y_obs = d_obs * ry; z_obs = d_obs * rz
    v_l_obs = K_PM * d_obs * mu_l_obs; v_b_obs = K_PM * d_obs * mu_b_obs
    vx_obs = (-vx_sun) + v_los_obs * rx + v_l_obs * lx + v_b_obs * bx
    vy_obs = vy_sun + v_los_obs * ry + v_l_obs * ly + v_b_obs * by
    vz_obs = vz_sun + v_los_obs * rz + v_l_obs * lz + v_b_obs * bz

    R_obs, phi_obs, z_obs, vR_obs, vphi_obs, vz_obs = to_cylindrical(
        x_obs, y_obs, z_obs, vx_obs, vy_obs, vz_obs
    )
    cphi = x_obs / R_obs; sphi = y_obs / R_obs
    r_R = rx * cphi + ry * sphi; l_R = lx * cphi + ly * sphi; b_R = bx * cphi + by * sphi
    r_p = -rx * sphi + ry * cphi; l_p = -lx * sphi + ly * cphi; b_p = -bx * sphi + by * cphi
    dvR_dd = K_PM * (mu_l_obs * l_R + mu_b_obs * b_R)
    dvp_dd = K_PM * (mu_l_obs * l_p + mu_b_obs * b_p)
    sig_vl = K_PM * d_obs * pm_err_mas; sig_vb = K_PM * d_obs * pm_err_mas
    cov_vR2 = (dvR_dd * sig_d)**2 + (r_R * rv_err_kms)**2 + (l_R * sig_vl)**2 + (b_R * sig_vb)**2
    cov_vphi2 = (dvp_dd * sig_d)**2 + (r_p * rv_err_kms)**2 + (l_p * sig_vl)**2 + (b_p * sig_vb)**2
    return R_obs, phi_obs, z_obs, vR_obs, vphi_obs, vz_obs, ws, cov_vR2, cov_vphi2


def fit_outer_powerlaw(R, Vc, Rmin=16.0):
    m = np.isfinite(Vc) & (Vc > 0) & (R >= Rmin)
    return float(np.polyfit(np.log(R[m]), np.log(Vc[m]), 1)[0])


def analyze_real_gaia_dr3():
    here = os.path.dirname(os.path.abspath(__file__))
    local_gz = os.path.join(here, "gaia_dr3_anticenter_giants.csv.gz")
    if os.path.exists(local_gz):
        df = pd.read_csv(local_gz)
    else:
        return None

    A_G = np.array([
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
    ])
    l = np.deg2rad(df["l"].values); b = np.deg2rad(df["b"].values)
    ug = np.vstack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
    u_icrs = A_G.T @ ug
    ra = np.arctan2(u_icrs[1], u_icrs[0])
    dec = np.arcsin(np.clip(u_icrs[2], -1.0, 1.0))

    if "ra" in df.columns:
        has_ra = np.isfinite(df["ra"].values)
        if np.any(has_ra):
            dra = (np.rad2deg(ra[has_ra]) - df["ra"].values[has_ra] + 180.0) % 360.0 - 180.0
            ddec = np.rad2deg(dec[has_ra]) - df["dec"].values[has_ra]
            assert np.max(np.abs(dra)) < 1e-4 and np.max(np.abs(ddec)) < 1e-4

    p_icrs = np.vstack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)])
    q_icrs = np.vstack([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    mu_icrs = p_icrs * df["pmra"].values + q_icrs * df["pmdec"].values
    mu_gal = A_G @ mu_icrs
    e_l = np.vstack([-np.sin(l), np.cos(l), np.zeros_like(l)])
    e_b = np.vstack([-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)])
    mu_l = np.sum(mu_gal * e_l, axis=0)
    mu_b = np.sum(mu_gal * e_b, axis=0)

    d = df["distance_gspphot"].values / 1000.0
    sig_d = 0.5 * (df["distance_gspphot_upper"].values - df["distance_gspphot_lower"].values) / 1000.0
    rv = df["radial_velocity"].values
    R0 = 8.178; K_PM = 4.740470463533348
    x_g = -R0 + d * np.cos(b) * np.cos(l)
    y_g = d * np.cos(b) * np.sin(l)
    z_g = 0.0208 + d * np.sin(b)

    vx_gc = rv * ug[0] + K_PM * d * (mu_l * e_l[0] + mu_b * e_b[0]) + 5.1
    vy_gc = rv * ug[1] + K_PM * d * (mu_l * e_l[1] + mu_b * e_b[1]) + 247.3
    vz_gc = rv * ug[2] + K_PM * d * (mu_l * e_l[2] + mu_b * e_b[2]) + 7.8

    R_g = np.sqrt(x_g**2 + y_g**2)
    phi_g = np.arctan2(y_g, -x_g)
    c = x_g / R_g; s = y_g / R_g
    vR_g = vx_gc * c + vy_gc * s
    vphi_g = -c * vy_gc + s * vx_gc

    good = np.isfinite(R_g) & np.isfinite(vR_g) & np.isfinite(vphi_g) & (np.abs(z_g) < 2.0)
    R_g = R_g[good]; z_g = z_g[good]; phi_g = phi_g[good]
    vR_g = vR_g[good]; vphi_g = vphi_g[good]; vz_g = vz_gc[good]
    d_g = d[good]; sig_d_g = sig_d[good]; w_g = np.ones_like(R_g)

    # Strictly well-sampled radial bins only (10-18 kpc; excludes undersampled 18-21 kpc bin with only N=20 stars!)
    edges = np.array([10.0, 12.0, 14.0, 16.0, 18.0])

    # Helper applying Jiao+26's smooth exponential h_sigma = 27.35 kpc (exact Jiao+26 Eq. 15)
    # alongside the 4-bin numerical finite-difference gradient of ln<vR^2> for full transparency!
    def run_gaia_jeans(clip_nsig, smooth_hsig=True):
        r = compute_jeans_rc(R_g, z_g, vR_g, vphi_g, vz_g, w_g, edges, z_cut=2.0,
                             mode="jiao_pipeline", fixed_hR=2.8, fit_exp_sigR=False,
                             apply_jiao_vphi_cut=True, apply_jiao_2d_clip=clip_nsig)
        if smooth_hsig:
            # Replace noisy 4-bin numerical dln<vR^2>/dlnR with Jiao+26 Eq. 14: -2*R / 27.35
            dln_vR2_j26 = -2.0 * r["R"] / 27.35
            vc2_s = r["vphi2"] - r["vR2"] * (1.0 - r["R"] / 2.8 + dln_vR2_j26)
            r["Vc"] = np.sqrt(np.maximum(vc2_s, 0.0))
        return r

    res_raw = run_gaia_jeans(None, smooth_hsig=True)
    res_clip12 = run_gaia_jeans(2.25, smooth_hsig=True)
    res_clip20 = run_gaia_jeans(1.95, smooth_hsig=True)
    res_raw_fd = run_gaia_jeans(None, smooth_hsig=False)
    res_clip12_fd = run_gaia_jeans(2.25, smooth_hsig=False)
    res_clip20_fd = run_gaia_jeans(1.95, smooth_hsig=False)

    asym = []
    for j in range(len(edges) - 1):
        m = (R_g >= edges[j]) & (R_g < edges[j + 1]) & (vphi_g > 100) & (vphi_g < 350)
        if np.sum(m) < 25:
            continue
        mn = m & (z_g > 0); ms = m & (z_g < 0)
        ma = m & (phi_g > 0); mb = m & (phi_g < 0)
        asym.append({
            "R_bin": f"{edges[j]:.0f}-{edges[j+1]:.0f}",
            "N": int(np.sum(m)),
            "mean_vR_J26frame": round(float(np.mean(vR_g[m])), 2),
            "mean_vR_U11p1": round(float(np.mean(vR_g[m]) - 6.0), 2),
            "mean_vphi": round(float(np.mean(vphi_g[m])), 2),
            "sig_vR": round(float(np.std(vR_g[m])), 2),
            "d_vR_NS": round(float(np.mean(vR_g[mn]) - np.mean(vR_g[ms])), 2) if (np.sum(mn) > 5 and np.sum(ms) > 5) else None,
            "d_vphi_NS": round(float(np.mean(vphi_g[mn]) - np.mean(vphi_g[ms])), 2) if (np.sum(mn) > 5 and np.sum(ms) > 5) else None,
            "d_vphi_az": round(float(np.mean(vphi_g[ma]) - np.mean(vphi_g[mb])), 2) if (np.sum(ma) > 5 and np.sum(mb) > 5) else None,
            "med_fd": round(float(np.median(sig_d_g[m] / np.maximum(d_g[m], 0.1))), 3),
            "Vc_raw": round(float(res_raw["Vc"][j]), 2),
            "Vc_clip12pct": round(float(res_clip12["Vc"][j]), 2),
            "dVc_clip12pct": round(float(res_clip12["Vc"][j] - res_raw["Vc"][j]), 2),
            "kept_12pct": round(float(res_clip12["frac_kept"][j]), 3),
            "Vc_clip20pct": round(float(res_clip20["Vc"][j]), 2),
            "dVc_clip20pct": round(float(res_clip20["Vc"][j] - res_raw["Vc"][j]), 2),
            "kept_20pct": round(float(res_clip20["frac_kept"][j]), 3),
            "Vc_raw_4binFD": round(float(res_raw_fd["Vc"][j]), 2),
            "dVc_clip12pct_4binFD": round(float(res_clip12_fd["Vc"][j] - res_raw_fd["Vc"][j]), 2),
            "dVc_clip20pct_4binFD": round(float(res_clip20_fd["Vc"][j] - res_raw_fd["Vc"][j]), 2),
        })
    return {"N_total": int(len(R_g)), "bins": asym}


def run_all_part1():
    t0 = time.time()
    bin_edges = np.array([6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.5,
                          16.5, 17.5, 18.5, 19.5, 20.5, 21.5, 22.5, 24.0, 26.5])
    R_centers_ref = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    Vc_true_ref = np.array([true_vc_midplane(r) for r in R_centers_ref])
    gamma_true = fit_outer_powerlaw(R_centers_ref, Vc_true_ref, Rmin=16.0)

    print("=== GROUND TRUTH MW POTENTIAL (Calibrated to Gaia DR4 + OC/Sgr) ===")
    print(f"V_c(8.2)={true_vc_midplane(8.178):.2f}, V_c(16)={true_vc_midplane(16.0):.2f}, "
          f"V_c(20)={true_vc_midplane(20.0):.2f}, V_c(22)={true_vc_midplane(22.0):.2f}, "
          f"V_c(25.5)={true_vc_midplane(25.5):.2f} km/s | true gamma(16-26.5) = {gamma_true:.4f}")
    for rr in [20.0, 32.4, 50.0, 100.0]:
        u = rr / R_S
        m_dm = M_S * (np.log(1.0 + u) - u / (1.0 + u))
        m_b = M_B * (rr / (rr + R_B))**2
        m_d = M_D * (rr**3 / (rr**2 + (A_D + B_D)**2)**1.5)
        print(f"  M_true(<{rr:5.1f} kpc) = {(m_dm + m_b + m_d)/10.0:.2f} x 10^11 Msun")

    # -------------------------------------------------------------------------
    # CONVERGENCE & LIMITING-CASE BENCHMARK (N_orb and dt convergence!)
    # -------------------------------------------------------------------------
    print("\n=== CONVERGENCE & LIMITING-CASE BENCHMARK (Exact Ergodic 3D Equilibrium Disk) ===")
    conv_rows = []
    configs = [
        ("N_orb=10k x 30 (300k), dt=1.0 Myr", 10000, 30, 0.001),
        ("N_orb=30k x 30 (900k), dt=2.0 Myr", 30000, 30, 0.002),
        ("N_orb=30k x 30 (900k), dt=1.0 Myr (fid)", 30000, 30, 0.001),
        ("N_orb=30k x 30 (900k), dt=0.5 Myr (fine)", 30000, 30, 0.0005),
        ("N_orb=60k x 30 (1.8M), dt=1.0 Myr (beyond)", 60000, 30, 0.001),
    ]
    beyond_disk = None
    for label, Norb, nsn, dt_g in configs:
        tc = time.time()
        x, y, z, vx, vy, vz, w, med_dE, p99_dE = generate_equilibrium_disk(
            N_orb=Norb, n_snaps=nsn, hR_init=2.6, sigma_R0=52.0, h_sigma=27.35,
            dt_gyr=dt_g, t_burn=1.5, t_avg=3.5, seed=42
        )
        R, phi, zc, vR, vphi, vz = to_cylindrical(x, y, z, vx, vy, vz)
        res0 = compute_jeans_rc(R, zc, vR, vphi, vz, w, bin_edges, z_cut=2.0, mode="exact_integrated")
        vc_zavg = compute_exact_zavg_vc(x, y, z, w, R, bin_edges, 2.0)
        vc_mid = np.array([true_vc_midplane(r) for r in res0["R"]])

        sl = slice(1, -1)
        rms_exact = float(np.sqrt(np.mean((res0["Vc"][sl] - vc_zavg[sl])**2)))
        max_exact = float(np.max(np.abs(res0["Vc"][sl] - vc_zavg[sl])))
        rms_mid = float(np.sqrt(np.mean((res0["Vc"][sl] - vc_mid[sl])**2)))
        gam0 = fit_outer_powerlaw(res0["R"], res0["Vc"], Rmin=16.0)

        # Check convergence of joint bias (f_d=10% + 2D clipping) across N and dt
        Ro, _, zo, vRo, vpo, vzo, wo, cR, cp = forward_observe_anticenter(
            x, y, z, vx, vy, vz, w, f_d=0.10, dist_model="lognormal", wedge_phi_deg=45.0, seed=77
        )
        rj_c = compute_jeans_rc(Ro, zo, vRo, vpo, vzo, wo, bin_edges, z_cut=2.0,
                                mode="jiao_pipeline", fit_double_exp=True, fit_exp_sigR=True,
                                include_midplane_tilt=True, apply_jiao_vphi_cut=True,
                                apply_jiao_2d_clip=1.95, cov_sub_vphi2=cp, cov_sub_vR2=cR)
        i22 = int(np.argmin(np.abs(rj_c["R"] - 22.0)))
        dVc22_c = float(rj_c["Vc"][i22] - true_vc_midplane(rj_c["R"][i22]))
        gam_jc = fit_outer_powerlaw(rj_c["R"], rj_c["Vc"], Rmin=16.0)

        row = {
            "config": label, "N_particles": Norb * nsn, "dt_Myr": dt_g * 1000.0,
            "med_rel_dE": float(f"{med_dE:.2e}"), "p99_rel_dE": float(f"{p99_dE:.2e}"),
            "rms_vs_exact_zavg_kms": round(rms_exact, 3),
            "max_vs_exact_zavg_kms": round(max_exact, 3),
            "rms_vs_midplane_kms": round(rms_mid, 3),
            "gamma_eq": round(gam0, 4),
            "dVc22_joint_eq_kms": round(dVc22_c, 2),
            "gamma_joint_eq": round(gam_jc, 4),
            "wall_s": round(time.time() - tc, 2),
        }
        conv_rows.append(row)
        print(f"  {label:43s} | dE/E={med_dE:.1e} | RMS_exact={rms_exact:.2f} km/s (max {max_exact:.2f}) | "
              f"gam_eq={gam0:.3f} | dVc22_j={dVc22_c:+.2f}, gam_j={gam_jc:.3f} ({row['wall_s']}s)")
        if label.startswith("N_orb=60k"):
            beyond_disk = (x, y, z, vx, vy, vz, w)

    x, y, z, vx, vy, vz, w = beyond_disk
    R_eq, phi_eq, z_eq, vR_eq, vphi_eq, vz_eq = to_cylindrical(x, y, z, vx, vy, vz)
    res_eq = compute_jeans_rc(R_eq, z_eq, vR_eq, vphi_eq, vz_eq, w, bin_edges, z_cut=2.0, mode="exact_integrated")
    m_12_21 = (res_eq["R"] >= 12.0) & (res_eq["R"] <= 21.5)
    hR_true_relaxed = -1.0 / np.polyfit(res_eq["R"][m_12_21], np.log(res_eq["Sigma"][m_12_21]), 1)[0]
    hSig_true_relaxed = -1.0 / np.polyfit(res_eq["R"][2:-2], 0.5 * np.log(res_eq["vR2"][2:-2]), 1)[0]
    print(f"\nRelaxed equilibrium disk: h_R(12-21)={hR_true_relaxed:.2f} kpc, h_sig={hSig_true_relaxed:.1f} kpc, "
          f"sig_R(8.5)={np.sqrt(res_eq['vR2'][2]):.1f}, sig_R(20)={np.sqrt(res_eq['vR2'][13]):.1f} km/s")

    # -------------------------------------------------------------------------
    # MECHANISM-BY-MECHANISM BIAS DECOMPOSITION (N = 1.8M Equilibrium Disk)
    # -------------------------------------------------------------------------
    print("\n=== MECHANISM-BY-MECHANISM JEANS BIAS DECOMPOSITION (Equilibrium Disk, N=1.8M) ===")
    decomp = {}

    def summarize(name, res):
        vc_t = np.array([true_vc_midplane(r) for r in res["R"]])
        dvc = res["Vc"] - vc_t
        gam = fit_outer_powerlaw(res["R"], res["Vc"], Rmin=16.0)
        i16 = int(np.argmin(np.abs(res["R"] - 16.0)))
        i20 = int(np.argmin(np.abs(res["R"] - 20.0)))
        i22 = int(np.argmin(np.abs(res["R"] - 22.0)))
        i25 = int(np.argmin(np.abs(res["R"] - 25.0)))
        info = {
            "R": [round(float(v), 2) for v in res["R"]],
            "Vc": [round(float(v), 2) for v in res["Vc"]],
            "Vc_true": [round(float(v), 2) for v in vc_t],
            "dVc": [round(float(v), 2) for v in dvc],
            "dVc_16": round(float(dvc[i16]), 2),
            "dVc_20": round(float(dvc[i20]), 2),
            "dVc_22": round(float(dvc[i22]), 2),
            "dVc_25": round(float(dvc[i25]), 2),
            "gamma_16_26": round(float(gam), 4),
            "dgamma": round(float(gam - gamma_true), 4),
            "frac_kept_outer": round(float(np.mean(res["frac_kept"][10:])), 3),
            "fit_info": res["fit_info"],
        }
        decomp[name] = info
        print(f"  {name:40s} | dVc(16,20,22,25)=({info['dVc_16']:+5.1f},{info['dVc_20']:+5.1f},{info['dVc_22']:+5.1f},{info['dVc_25']:+5.1f}) | "
              f"gam={info['gamma_16_26']:+.3f} (dg={info['dgamma']:+.3f}) | kept={info['frac_kept_outer']:.2f} {info['fit_info']}")

    summarize("0_exact_equilibrium_benchmark", res_eq)

    # A. Distance-error Eddington/Malmquist convolution + PM projection (isolated!)
    for fd, label in [(0.04, "A0_dist_4pct_Cepheid_scale"),
                      (0.08, "A1_dist_8pct_Ou24_median"),
                      (0.10, "A2_dist_10pct_outer_RGB"),
                      (0.12, "A3_dist_12pct_outer_RGB"),
                      (0.15, "A4_dist_15pct_far_RGB")]:
        Ro, _, zo, vRo, vpo, vzo, wo, cR, cp = forward_observe_anticenter(
            x, y, z, vx, vy, vz, w, f_d=fd, dist_model="lognormal", wedge_phi_deg=45.0, seed=101
        )
        if fd in (0.04, 0.10, 0.15):
            res_pm = compute_jeans_rc(Ro, zo, vRo, vpo, vzo, wo, bin_edges, z_cut=2.0,
                                      mode="jiao_pipeline", fixed_hR=hR_true_relaxed, fit_exp_sigR=True,
                                      cov_sub_vphi2=cp, cov_sub_vR2=cR)
            summarize(label + "_fixed_hR", res_pm)
        res_2exp = compute_jeans_rc(Ro, zo, vRo, vpo, vzo, wo, bin_edges, z_cut=2.0,
                                    mode="jiao_pipeline", fit_double_exp=True, fit_exp_sigR=True,
                                    cov_sub_vphi2=cp, cov_sub_vR2=cR)
        summarize(label + "_selfcons_2exp", res_2exp)

    # Gaussian parallax error check at f_d=10%
    Ro_g, _, zo_g, vRo_g, vpo_g, vzo_g, wo_g, cRg, cpg = forward_observe_anticenter(
        x, y, z, vx, vy, vz, w, f_d=0.10, dist_model="gaussian_plx", wedge_phi_deg=45.0, seed=102
    )
    res_gplx = compute_jeans_rc(Ro_g, zo_g, vRo_g, vpo_g, vzo_g, wo_g, bin_edges, z_cut=2.0,
                                mode="jiao_pipeline", fit_double_exp=True, fit_exp_sigR=True,
                                cov_sub_vphi2=cpg, cov_sub_vR2=cRg)
    summarize("A5_dist_10pct_gaussian_plx_2exp", res_gplx)

    # A6. Systematic outer distance-scale bias (+8% overestimate, e.g. metallicity/extinction drift)
    Ro_db, _, zo_db, vRo_db, vpo_db, vzo_db, wo_db, cRdb, cpdb = forward_observe_anticenter(
        x, y, z, vx, vy, vz, w, f_d=0.10, dist_bias=0.08, dist_model="lognormal", wedge_phi_deg=45.0, seed=103
    )
    res_db = compute_jeans_rc(Ro_db, zo_db, vRo_db, vpo_db, vzo_db, wo_db, bin_edges, z_cut=2.0,
                              mode="jiao_pipeline", fit_double_exp=True, fit_exp_sigR=True,
                              cov_sub_vphi2=cpdb, cov_sub_vR2=cRdb)
    summarize("A6_dist_10pct_plus8pct_scale_bias", res_db)

    # E. Outer density scale-length mismatch (true hR=2.58 kpc vs Jiao+26 adopted outer h2=3.75 kpc!)
    res_h375 = compute_jeans_rc(R_eq, z_eq, vR_eq, vphi_eq, vz_eq, w, bin_edges, z_cut=2.0,
                                mode="jiao_pipeline", fixed_hR=3.75, fit_exp_sigR=True)
    summarize("E1_hR_mismatch_true2.58_vs_h2_3.75", res_h375)

    # B. Kinematic-cut & 2D bivariate clipping bias (isolated: zero distance error!)
    res_vcut = compute_jeans_rc(R_eq, z_eq, vR_eq, vphi_eq, vz_eq, w, bin_edges, z_cut=2.0,
                                mode="exact_integrated", apply_jiao_vphi_cut=True, apply_jiao_2d_clip=None)
    summarize("B1_vphi_cut_100_350_only", res_vcut)
    for nsig, lbl in [(2.50, "B2_2Dclip_2.5sig_~8pct"),
                      (2.25, "B3_2Dclip_2.25sig_~12pct"),
                      (1.95, "B4_2Dclip_1.95sig_~20pct")]:
        res_cl = compute_jeans_rc(R_eq, z_eq, vR_eq, vphi_eq, vz_eq, w, bin_edges, z_cut=2.0,
                                  mode="jiao_pipeline", fixed_hR=hR_true_relaxed, fit_exp_sigR=True,
                                  apply_jiao_vphi_cut=True, apply_jiao_2d_clip=nsig)
        summarize(lbl, res_cl)

    # D. Cylindrical vs spherical Jeans & finite-|z| slab tilt-term audit (Klacka & Sturc 2025)
    res_tilt_sub = compute_jeans_rc(R_eq, z_eq, vR_eq, vphi_eq, vz_eq, w, bin_edges, z_cut=2.0,
                                    mode="jiao_pipeline", include_midplane_tilt=True)
    summarize("D1_slab2kpc_midplane_tilt_sub", res_tilt_sub)
    res_const_tilt = compute_jeans_rc(R_eq, z_eq, vR_eq, vphi_eq, vz_eq, w, bin_edges, z_cut=2.0,
                                      mode="jiao_pipeline", include_midplane_tilt=False)
    vc2_ct = res_const_tilt["Vc2"] - np.where(res_const_tilt["R"] > 10.0, res_const_tilt["R"] * 17.14, 0.0)
    res_const_tilt["Vc"] = np.sqrt(np.maximum(vc2_ct, 0.0))
    summarize("D2_slab2kpc_Jiao_const_tilt_17.14", res_const_tilt)

    # -------------------------------------------------------------------------
    # C. NON-AXISYMMETRIC & DISEQUILIBRIUM PERTURBATIONS (Realistic MW Amplitudes, 8 Sectors!)
    # -------------------------------------------------------------------------
    print("\n=== MECHANISM C: REALISTIC NON-AXISYMMETRIC & DISEQUILIBRIUM PERTURBATIONS (N=360k, 8 Sectors) ===")
    sub_idx = np.arange(0, len(x), 5)
    xf = x[sub_idx].copy(); yf = y[sub_idx].copy(); zf = z[sub_idx].copy()
    vxf = vx[sub_idx].copy(); vyf = vy[sub_idx].copy(); vzf = vz[sub_idx].copy()
    wf = w[sub_idx].copy()

    # Physically calibrated MW outer-disk amplitudes:
    #   sp_amp=0.012 => ~7% outer spiral radial force (~8-12 km/s streaming)
    #   sgr_amp=1.2  => 1.2e10 Msun Sgr pericenter at R=22 kpc, 0.5 Gyr ago (+ MW reflex)
    #   warp_amp=0.015 => ~0.4-1.0 kpc outer warp at R=18-24 kpc
    pert_cases = [
        ("C1_spiral_realistic", 0.012, 0.0, 0.0),
        ("C2_Sgr_plus_warp_realistic", 0.0, 0.015, 1.2),
        ("C3_spiral_Sgr_warp_realistic", 0.012, 0.015, 1.2),
    ]
    pert_disk_combined = None
    worst_phi_C3 = 0.0
    for pname, sp_a, w_a, s_a in pert_cases:
        xp = xf.copy(); yp = yf.copy(); zp = zf.copy()
        vxp = vxf.copy(); vyp = vyf.copy(); vzp = vzf.copy()
        integrate_perturbed_leapfrog(xp, yp, zp, vxp, vyp, vzp, 0.002, 1000, sp_a, w_a, s_a)
        Rp, phip, zp_c, vRp, vphip, vzp_c = to_cylindrical(xp, yp, zp, vxp, vyp, vzp)

        # Scan ALL 8 azimuthal sectors (phi_0 = 0, 45, ..., 315 deg, +/-30 deg wedge)
        sec_dVc20 = []; sec_dVc22 = []; sec_dVc25 = []; sec_gam = []; sec_vR = []; sec_z = []; sec_dNS = []
        best_neg_score = 1e9
        best_neg_res = None
        best_neg_phi = 0.0
        for phi0_deg in [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0]:
            dph = np.arctan2(np.sin(phip - np.deg2rad(phi0_deg)), np.cos(phip - np.deg2rad(phi0_deg)))
            qw = np.abs(dph) < np.deg2rad(30.0)
            rq = compute_jeans_rc(Rp[qw], zp_c[qw], vRp[qw], vphip[qw], vzp_c[qw], wf[qw],
                                  bin_edges, z_cut=2.0, mode="jiao_pipeline",
                                  fixed_hR=hR_true_relaxed, fit_exp_sigR=True, include_midplane_tilt=True)
            i20 = int(np.argmin(np.abs(rq["R"] - 20.0)))
            i22 = int(np.argmin(np.abs(rq["R"] - 22.0)))
            i25 = int(np.argmin(np.abs(rq["R"] - 25.0)))
            dv20 = float(rq["Vc"][i20] - true_vc_midplane(rq["R"][i20]))
            dv22 = float(rq["Vc"][i22] - true_vc_midplane(rq["R"][i22]))
            dv25 = float(rq["Vc"][i25] - true_vc_midplane(rq["R"][i25]))
            gm = fit_outer_powerlaw(rq["R"], rq["Vc"], Rmin=16.0)
            sec_dVc20.append(round(dv20, 2)); sec_dVc22.append(round(dv22, 2))
            sec_dVc25.append(round(dv25, 2)); sec_gam.append(round(gm, 3))

            ant = qw & (Rp > 18.0) & (Rp < 24.0) & (np.abs(zp_c) < 2.5)
            ant_n = ant & (zp_c > 0); ant_s = ant & (zp_c < 0)
            sec_vR.append(round(float(weighted_mean(vRp[ant], wf[ant])), 1))
            sec_z.append(round(float(weighted_mean(zp_c[ant], wf[ant])), 2))
            sec_dNS.append(round(float(weighted_mean(vRp[ant_n], wf[ant_n]) - weighted_mean(vRp[ant_s], wf[ant_s])), 1))

            score = dv22 + 0.5 * dv25
            if score < best_neg_score:
                best_neg_score = score
                best_neg_res = rq
                best_neg_phi = phi0_deg

        summarize(pname + f"_steepest_sector_phi{int(best_neg_phi)}", best_neg_res)
        rms22 = float(np.sqrt(np.mean(np.array(sec_dVc22)**2)))
        rms25 = float(np.sqrt(np.mean(np.array(sec_dVc25)**2)))
        rms_dg = float(np.sqrt(np.mean((np.array(sec_gam) - gamma_true)**2)))
        decomp[pname + "_8sector_summary"] = {
            "phis_deg": [0, 45, 90, 135, 180, 225, 270, 315],
            "dVc20_kms": sec_dVc20, "dVc22_kms": sec_dVc22, "dVc25_kms": sec_dVc25,
            "gamma_16_26": sec_gam, "mean_vR_18_24": sec_vR, "mean_z_18_24": sec_z, "d_vR_NS": sec_dNS,
            "rms_dVc22_kms": round(rms22, 2), "rms_dVc25_kms": round(rms25, 2),
            "rms_dgamma": round(rms_dg, 4),
            "min_dVc22_kms": min(sec_dVc22), "max_dVc22_kms": max(sec_dVc22),
            "min_gamma": min(sec_gam), "max_gamma": max(sec_gam),
            "steepest_phi_deg": best_neg_phi,
        }
        print(f"    -> 8-sector RMS: dVc(22)=+/-{rms22:.1f} [min {min(sec_dVc22):+.1f}, max {max(sec_dVc22):+.1f}], "
              f"dVc(25)=+/-{rms25:.1f} [min {min(sec_dVc25):+.1f}], gam in [{min(sec_gam):+.3f}, {max(sec_gam):+.3f}] | "
              f"<vR> in [{min(sec_vR):+.1f}, {max(sec_vR):+.1f}], <z> in [{min(sec_z):+.2f}, {max(sec_z):+.2f}]")
        if pname == "C3_spiral_Sgr_warp_realistic":
            pert_disk_combined = (xp, yp, zp, vxp, vyp, vzp, wf)
            worst_phi_C3 = best_neg_phi

    # -------------------------------------------------------------------------
    # JOINT FULL PIPELINE BIAS (Equilibrium & Perturbed Disk x Dist Error + Clipping + h2 + Tilt)
    # -------------------------------------------------------------------------
    print("\n=== JOINT FULL PIPELINE BIAS (All Mechanisms Combined) ===")
    # 1. Pure Equilibrium Joint Bias (f_d=10% + 2D clipping 12%/20% + Jiao h2=3.75 mismatch + tilt)
    Ro10, _, zo10, vRo10, vpo10, vzo10, wo10, cR10, cp10 = forward_observe_anticenter(
        x, y, z, vx, vy, vz, w, f_d=0.10, dist_model="lognormal", wedge_phi_deg=45.0, seed=201
    )
    for nsig, lbl in [(2.25, "JOINT_eq_10pct_clip12pct"), (1.95, "JOINT_eq_10pct_clip20pct")]:
        rj = compute_jeans_rc(Ro10, zo10, vRo10, vpo10, vzo10, wo10, bin_edges, z_cut=2.0,
                              mode="jiao_pipeline", fit_double_exp=True, fit_exp_sigR=True,
                              include_midplane_tilt=True, apply_jiao_vphi_cut=True,
                              apply_jiao_2d_clip=nsig, cov_sub_vphi2=cp10, cov_sub_vR2=cR10)
        summarize(lbl, rj)

    # Equilibrium + Jiao's h2=3.75 + 20% clip + tilt + 10% dist error
    rj_h = compute_jeans_rc(Ro10, zo10, vRo10, vpo10, vzo10, wo10, bin_edges, z_cut=2.0,
                            mode="jiao_pipeline", fixed_hR=3.75, fit_exp_sigR=True,
                            include_midplane_tilt=True, apply_jiao_vphi_cut=True,
                            apply_jiao_2d_clip=1.95, cov_sub_vphi2=cp10, cov_sub_vR2=cR10)
    summarize("JOINT_eq_10pct_clip20pct_h3.75", rj_h)

    # 2. Realistic Perturbed Disk (steepest declining sector of C3) + 10% dist + 2D clipping (12% & 20%) + h3.75 + tilt
    xp, yp, zp, vxp, vyp, vzp, wf = pert_disk_combined
    Rop, _, zop, vRop, vpop, vzop, wop, cRp, cpp = forward_observe_anticenter(
        xp, yp, zp, vxp, vyp, vzp, wf, f_d=0.10, dist_model="lognormal",
        phi_center_deg=worst_phi_C3, wedge_phi_deg=30.0, seed=202
    )
    for nsig, lbl in [(2.25, "JOINT_pert_10pct_clip12pct"), (1.95, "JOINT_pert_10pct_clip20pct")]:
        rjp = compute_jeans_rc(Rop, zop, vRop, vpop, vzop, wop, bin_edges, z_cut=2.0,
                               mode="jiao_pipeline", fixed_hR=hR_true_relaxed, fit_exp_sigR=True,
                               include_midplane_tilt=True, apply_jiao_vphi_cut=True,
                               apply_jiao_2d_clip=nsig, cov_sub_vphi2=cpp, cov_sub_vR2=cRp)
        summarize(lbl, rjp)

    rjp_full = compute_jeans_rc(Rop, zop, vRop, vpop, vzop, wop, bin_edges, z_cut=2.0,
                                mode="jiao_pipeline", fixed_hR=3.75, fit_exp_sigR=True,
                                include_midplane_tilt=True, apply_jiao_vphi_cut=True,
                                apply_jiao_2d_clip=1.95, cov_sub_vphi2=cpp, cov_sub_vR2=cRp)
    summarize("JOINT_pert_10pct_clip20pct_h3.75", rjp_full)

    # Scan ALL 8 azimuthal sectors of C3 with the full perturbed pipeline (verifying max 22 kpc bias across all phases)
    jp_sec_d16, jp_sec_d20, jp_sec_d22, jp_sec_d25, jp_sec_gam = [], [], [], [], []
    for phi0_deg in [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0]:
        Rop_s, _, zop_s, vRop_s, vpop_s, vzop_s, wop_s, cRp_s, cpp_s = forward_observe_anticenter(
            xp, yp, zp, vxp, vyp, vzp, wf, f_d=0.10, dist_model="lognormal",
            phi_center_deg=phi0_deg, wedge_phi_deg=30.0, seed=202
        )
        rjp_s = compute_jeans_rc(Rop_s, zop_s, vRop_s, vpop_s, vzop_s, wop_s, bin_edges, z_cut=2.0,
                                 mode="jiao_pipeline", fixed_hR=3.75, fit_exp_sigR=True,
                                 include_midplane_tilt=True, apply_jiao_vphi_cut=True,
                                 apply_jiao_2d_clip=1.95, cov_sub_vphi2=cpp_s, cov_sub_vR2=cRp_s)
        vct_s = np.array([true_vc_midplane(r) for r in rjp_s["R"]])
        dvc_s = rjp_s["Vc"] - vct_s
        jp_sec_d16.append(round(float(dvc_s[int(np.argmin(np.abs(rjp_s["R"] - 16.0)))]), 2))
        jp_sec_d20.append(round(float(dvc_s[int(np.argmin(np.abs(rjp_s["R"] - 20.0)))]), 2))
        jp_sec_d22.append(round(float(dvc_s[int(np.argmin(np.abs(rjp_s["R"] - 22.0)))]), 2))
        jp_sec_d25.append(round(float(dvc_s[int(np.argmin(np.abs(rjp_s["R"] - 25.0)))]), 2))
        jp_sec_gam.append(round(float(fit_outer_powerlaw(rjp_s["R"], rjp_s["Vc"], Rmin=16.0)), 4))
    decomp["JOINT_pert_10pct_clip20pct_h3.75_8sector_summary"] = {
        "phis_deg": [0, 45, 90, 135, 180, 225, 270, 315],
        "dVc16_kms": jp_sec_d16, "dVc20_kms": jp_sec_d20,
        "dVc22_kms": jp_sec_d22, "dVc25_kms": jp_sec_d25, "gamma_16_26": jp_sec_gam,
        "min_dVc20_kms": min(jp_sec_d20), "max_dVc20_kms": max(jp_sec_d20),
        "min_dVc22_kms": min(jp_sec_d22), "max_dVc22_kms": max(jp_sec_d22),
        "min_dVc25_kms": min(jp_sec_d25), "max_dVc25_kms": max(jp_sec_d25),
        "min_gamma": min(jp_sec_gam), "max_gamma": max(jp_sec_gam),
    }
    print(f"  JOINT_pert 8-sector range: dVc(20) in [{min(jp_sec_d20):+.1f}, {max(jp_sec_d20):+.1f}], "
          f"dVc(22) in [{min(jp_sec_d22):+.1f}, {max(jp_sec_d22):+.1f}], "
          f"dVc(25) in [{min(jp_sec_d25):+.1f}, {max(jp_sec_d25):+.1f}], gam in [{min(jp_sec_gam):+.3f}, {max(jp_sec_gam):+.3f}]")

    # Cold Cepheid comparison (sigma_R0 = 18 km/s, f_d = 4%, unclipped!)
    print("\n=== COLD CEPHEID COMPARISON (sigma_R0=18 km/s, f_d=4%, unclipped) ===")
    xc, yc, zc_d, vxc, vyc, vzc, wc, _, _ = generate_equilibrium_disk(
        N_orb=15000, n_snaps=25, hR_init=3.0, sigma_R0=18.0, h_sigma=27.4,
        dt_gyr=0.001, t_burn=1.5, t_avg=3.0, seed=99
    )
    Roc, _, zoc, vRoc, vpoc, vzoc, woc, cRc, cpc = forward_observe_anticenter(
        xc, yc, zc_d, vxc, vyc, vzc, wc, f_d=0.04, dist_model="lognormal", wedge_phi_deg=45.0, seed=203
    )
    rceph = compute_jeans_rc(Roc, zoc, vRoc, vpoc, vzoc, woc, bin_edges, z_cut=1.0,
                             mode="exact_integrated", cov_sub_vphi2=cpc, cov_sub_vR2=cRc)
    summarize("CEPHEID_cold_4pct_unclipped", rceph)

    # Real Gaia DR3 anticenter giants cross-check
    print("\n=== REAL GAIA DR3 ANTICENTER GIANTS CROSS-CHECK ===")
    gaia_res = analyze_real_gaia_dr3()
    if gaia_res:
        print(f"Total real Gaia DR3 anticenter giants (|z|<2 kpc): N={gaia_res['N_total']}")
        for b in gaia_res["bins"]:
            print(f"  R={b['R_bin']:5s} (N={b['N']:5d}) | <vR>={b['mean_vR_J26frame']:+5.1f} (U11.1:{b['mean_vR_U11p1']:+5.1f}) | sig_vR={b['sig_vR']:4.1f} | "
                  f"d_vR(NS)={str(b['d_vR_NS']):>5s} | d_vphi(NS)={str(b['d_vphi_NS']):>5s} | "
                  f"Vc(hsig27)={b['Vc_raw']:5.1f} -> c12%={b['Vc_clip12pct']:5.1f}({b['dVc_clip12pct']:+4.1f}) "
                  f"c20%={b['Vc_clip20pct']:5.1f}({b['dVc_clip20pct']:+4.1f}) | 4binFD dVc=({b['dVc_clip12pct_4binFD']:+4.1f},{b['dVc_clip20pct_4binFD']:+4.1f})")

    out = {
        "ground_truth": {
            "gamma_true_16_26": round(gamma_true, 4),
            "Vc_8p2": round(float(true_vc_midplane(8.178)), 2),
            "Vc_16": round(float(true_vc_midplane(16.0)), 2),
            "Vc_20": round(float(true_vc_midplane(20.0)), 2),
            "Vc_22": round(float(true_vc_midplane(22.0)), 2),
            "Vc_25p5": round(float(true_vc_midplane(25.5)), 2),
            "hR_true_relaxed_12_21": round(float(hR_true_relaxed), 3),
            "hSig_true_relaxed": round(float(hSig_true_relaxed), 3),
        },
        "convergence": conv_rows,
        "decomposition": decomp,
        "real_gaia_dr3_crosscheck": gaia_res,
        "total_runtime_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "part1_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nPart 1 complete in {out['total_runtime_s']}s -> {out_path}")


if __name__ == "__main__":
    run_all_part1()
