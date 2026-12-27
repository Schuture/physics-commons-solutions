"""
Numba-accelerated 6D orbit integrator for Milky Way satellites in static MW and
coupled live MW + LMC gravitational potentials (including MW reflex motion and
Chandrasekhar dynamical friction on the LMC).

Units throughout:
  length: kpc
  velocity: km/s
  time: Gyr (1 kpc / (km/s) = 0.9777922216807891 Gyr)
  mass: M_sun
"""
import math
import numpy as np
from numba import njit

G_KPC = 4.300917270038e-6       # kpc (km/s)^2 / Msun
KPC_PER_KMS_IN_GYR = 0.9777922216807891
KMS_TO_KPC_PER_GYR = 1.0 / KPC_PER_KMS_IN_GYR  # 1.022712165045695 kpc / Gyr per (km/s)

# Potential suite bracketing 2606.13787 Table 1 (V23, M10, M11 x L1.5, L2.0) + static MW
# Dict fields: M_vir_mw, r_vir_mw, r_s_mw, M_b, a_b, M_d, a_d, b_d, M_lmc, a_lmc
POTENTIAL_MODELS = {
    'MW_static': dict(
        M_vir_mw=1.00e12, r_vir_mw=260.0, r_s_mw=17.0,
        M_b=5.0e9, a_b=0.7, M_d=6.8e10, a_d=3.0, b_d=0.28,
        M_lmc=0.0, a_lmc=17.1,
    ),
    'M10_L15': dict(  # Fiducial coupled MW + LMC
        M_vir_mw=1.00e12, r_vir_mw=260.0, r_s_mw=17.0,
        M_b=5.0e9, a_b=0.7, M_d=6.8e10, a_d=3.0, b_d=0.28,
        M_lmc=1.50e11, a_lmc=17.1,
    ),
    'M08_L15': dict(  # Low-mass MW (~V23 in 2606.13787)
        M_vir_mw=0.80e12, r_vir_mw=242.0, r_s_mw=15.5,
        M_b=5.0e9, a_b=0.7, M_d=6.8e10, a_d=3.0, b_d=0.28,
        M_lmc=1.50e11, a_lmc=17.1,
    ),
    'M10_L20': dict(  # Heavy LMC (~L2M10 in 2606.13787)
        M_vir_mw=1.00e12, r_vir_mw=260.0, r_s_mw=17.0,
        M_b=5.0e9, a_b=0.7, M_d=6.8e10, a_d=3.0, b_d=0.28,
        M_lmc=2.00e11, a_lmc=21.1,
    ),
    'M13_L20': dict(  # Heavy MW + Heavy LMC (~L2M11 in 2606.13787)
        M_vir_mw=1.30e12, r_vir_mw=284.0, r_s_mw=19.0,
        M_b=5.0e9, a_b=0.7, M_d=6.8e10, a_d=3.0, b_d=0.28,
        M_lmc=2.00e11, a_lmc=21.1,
    ),
}


def pot_params_tuple(name):
    p = POTENTIAL_MODELS[name]
    c = p['r_vir_mw'] / p['r_s_mw']
    fc = math.log(1.0 + c) - c / (1.0 + c)
    # NFW scale density rho_0 = M_vir / (4 pi r_s^3 f(c))
    rho0_nfw = p['M_vir_mw'] / (4.0 * math.pi * p['r_s_mw']**3 * fc)
    # NFW V_max = sqrt(0.2162166 * G * M_vir / (r_s * f(c)))
    vmax_nfw = math.sqrt(0.216216595 * G_KPC * p['M_vir_mw'] / (p['r_s_mw'] * fc))
    return (
        p['M_vir_mw'], p['r_s_mw'], fc, rho0_nfw, vmax_nfw,
        p['M_b'], p['a_b'], p['M_d'], p['a_d'], p['b_d'],
        p['M_lmc'], p['a_lmc'],
    )


@njit
def mw_accel_and_phi(x, y, z, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d):
    """Return MW acceleration (ax, ay, az) in (km/s)^2/kpc and potential phi in (km/s)^2."""
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2 + 1e-12)

    # 1. Hernquist bulge
    denom_b = r + a_b
    phi_b = -G_KPC * M_b / denom_b
    f_b = -G_KPC * M_b / (r * denom_b * denom_b)

    # 2. Miyamoto-Nagai disk
    R2 = x * x + y * y
    zb = math.sqrt(z * z + b_d * b_d)
    azb = a_d + zb
    D2 = R2 + azb * azb
    D = math.sqrt(D2)
    D3 = D2 * D
    phi_d = -G_KPC * M_d / D
    f_d_xy = -G_KPC * M_d / D3
    f_d_z = -G_KPC * M_d * azb / (D3 * zb)

    # 3. NFW halo
    u = r / r_s
    lu = math.log(1.0 + u)
    phi_h = -G_KPC * M_vir * lu / (fc * r)
    # M(<r) = M_vir * (ln(1+u) - u/(1+u)) / fc
    f_h = -G_KPC * M_vir * (lu - u / (1.0 + u)) / (fc * r * r * r)

    ax = (f_b + f_h + f_d_xy) * x
    ay = (f_b + f_h + f_d_xy) * y
    az = (f_b + f_h + f_d_z) * z
    phi = phi_b + phi_d + phi_h
    return ax, ay, az, phi


@njit
def mw_enclosed_mass(r, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d):
    """Approximate spherical enclosed mass of MW inside radius r [kpc]."""
    u = r / r_s
    m_h = M_vir * (math.log(1.0 + u) - u / (1.0 + u)) / fc
    m_b = M_b * (r / (r + a_b))**2
    # Effective spherical disk mass via r * |a_d(r, 0)| / G
    D = math.sqrt(r * r + (a_d + b_d)**2)
    m_d = M_d * (r**3) / (D**3)
    return m_h + m_b + m_d


@njit
def hernquist_accel_and_phi(dx, dy, dz, M, a):
    """Acceleration and potential of a Hernquist sphere at displacement (dx, dy, dz)."""
    if M <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    r = math.sqrt(dx * dx + dy * dy + dz * dz + 1e-12)
    denom = r + a
    phi = -G_KPC * M / denom
    f = -G_KPC * M / (r * denom * denom)
    return f * dx, f * dy, f * dz, phi


@njit
def lmc_df_accel(dx, dy, dz, dvx, dvy, dvz, r_s, rho0_nfw, vmax_nfw, M_lmc, a_lmc):
    """Chandrasekhar dynamical friction acceleration on LMC in MW NFW halo [(km/s)^2/kpc]."""
    if M_lmc <= 0.0:
        return 0.0, 0.0, 0.0
    r = math.sqrt(dx * dx + dy * dy + dz * dz + 1e-12)
    v = math.sqrt(dvx * dvx + dvy * dvy + dvz * dvz + 1e-12)
    u = r / r_s
    rho = rho0_nfw / (u * (1.0 + u) * (1.0 + u))
    # Zentner & Bullock (2003) 1D velocity dispersion of NFW halo
    sigma = vmax_nfw * (1.4393 * (u**0.354)) / (1.0 + 1.1756 * (u**0.725))
    if sigma < 1.0:
        sigma = 1.0
    X = v / (1.4142135623730951 * sigma)
    erfX = math.erf(X)
    bracket = erfX - (2.0 * X / 1.7724538509055159) * math.exp(-X * X)
    # Hashimoto+2003 / Patel+2020 Coulomb logarithm
    arg = r / (1.6 * a_lmc)
    if arg <= 1.0:
        return 0.0, 0.0, 0.0
    lnL = math.log(arg)
    coeff = -4.0 * math.pi * G_KPC * G_KPC * M_lmc * rho * lnL * bracket / (v * v * v)
    return coeff * dvx, coeff * dvy, coeff * dvz


@njit
def integrate_mw_lmc_2body(x_lmc0, v_lmc0, params, t_end, dt, use_df=True):
    """
    Integrate coupled MW + LMC 2-body system in inertial frame from t=0 to t_end [Gyr]
    with step dt [Gyr] (dt negative for backward integration).
    Returns t_arr, x_mw(N,3), v_mw(N,3), x_lmc(N,3), v_lmc(N,3).
    Note: dx/dt = v * KMS_TO_KPC_PER_GYR, dv/dt = a * KMS_TO_KPC_PER_GYR
    (since [a] = (km/s)^2/kpc and 1 (km/s)^2/kpc * Gyr = KMS_TO_KPC_PER_GYR km/s).
    """
    M_vir, r_s, fc, rho0_nfw, vmax_nfw, M_b, a_b, M_d, a_d, b_d, M_lmc, a_lmc = params
    n_steps = int(round(abs(t_end / dt)))
    dt_signed = t_end / n_steps
    c_u = KMS_TO_KPC_PER_GYR

    t_arr = np.empty(n_steps + 1, dtype=np.float64)
    x_mw = np.empty((n_steps + 1, 3), dtype=np.float64)
    v_mw = np.empty((n_steps + 1, 3), dtype=np.float64)
    x_lmc = np.empty((n_steps + 1, 3), dtype=np.float64)
    v_lmc = np.empty((n_steps + 1, 3), dtype=np.float64)

    # State: y = [xmw(3), vmw(3), xlmc(3), vlmc(3)]
    y = np.zeros(12, dtype=np.float64)
    y[6], y[7], y[8] = x_lmc0[0], x_lmc0[1], x_lmc0[2]
    y[9], y[10], y[11] = v_lmc0[0], v_lmc0[1], v_lmc0[2]

    t_arr[0] = 0.0
    x_mw[0, :] = y[0:3]
    v_mw[0, :] = y[3:6]
    x_lmc[0, :] = y[6:9]
    v_lmc[0, :] = y[9:12]

    k1 = np.empty(12, dtype=np.float64)
    k2 = np.empty(12, dtype=np.float64)
    k3 = np.empty(12, dtype=np.float64)
    k4 = np.empty(12, dtype=np.float64)
    yt = np.empty(12, dtype=np.float64)

    for step in range(n_steps):
        for stage in range(4):
            if stage == 0:
                for i in range(12): yt[i] = y[i]
            elif stage == 1:
                for i in range(12): yt[i] = y[i] + 0.5 * dt_signed * k1[i]
            elif stage == 2:
                for i in range(12): yt[i] = y[i] + 0.5 * dt_signed * k2[i]
            else:
                for i in range(12): yt[i] = y[i] + dt_signed * k3[i]

            dx = yt[6] - yt[0]
            dy = yt[7] - yt[1]
            dz = yt[8] - yt[2]
            dvx = yt[9] - yt[3]
            dvy = yt[10] - yt[4]
            dvz = yt[11] - yt[5]

            # Accel of LMC due to MW
            alx, aly, alz, _ = mw_accel_and_phi(dx, dy, dz, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
            if use_df and M_lmc > 0.0:
                dfx, dfy, dfz = lmc_df_accel(dx, dy, dz, dvx, dvy, dvz, r_s, rho0_nfw, vmax_nfw, M_lmc, a_lmc)
                alx += dfx
                aly += dfy
                alz += dfz

            # Reflex accel of MW due to LMC
            amx, amy, amz, _ = hernquist_accel_and_phi(-dx, -dy, -dz, M_lmc, a_lmc)

            if stage == 0:
                k1[0], k1[1], k1[2] = yt[3]*c_u, yt[4]*c_u, yt[5]*c_u
                k1[3], k1[4], k1[5] = amx*c_u, amy*c_u, amz*c_u
                k1[6], k1[7], k1[8] = yt[9]*c_u, yt[10]*c_u, yt[11]*c_u
                k1[9], k1[10], k1[11] = alx*c_u, aly*c_u, alz*c_u
            elif stage == 1:
                k2[0], k2[1], k2[2] = yt[3]*c_u, yt[4]*c_u, yt[5]*c_u
                k2[3], k2[4], k2[5] = amx*c_u, amy*c_u, amz*c_u
                k2[6], k2[7], k2[8] = yt[9]*c_u, yt[10]*c_u, yt[11]*c_u
                k2[9], k2[10], k2[11] = alx*c_u, aly*c_u, alz*c_u
            elif stage == 2:
                k3[0], k3[1], k3[2] = yt[3]*c_u, yt[4]*c_u, yt[5]*c_u
                k3[3], k3[4], k3[5] = amx*c_u, amy*c_u, amz*c_u
                k3[6], k3[7], k3[8] = yt[9]*c_u, yt[10]*c_u, yt[11]*c_u
                k3[9], k3[10], k3[11] = alx*c_u, aly*c_u, alz*c_u
            else:
                k4[0], k4[1], k4[2] = yt[3]*c_u, yt[4]*c_u, yt[5]*c_u
                k4[3], k4[4], k4[5] = amx*c_u, amy*c_u, amz*c_u
                k4[6], k4[7], k4[8] = yt[9]*c_u, yt[10]*c_u, yt[11]*c_u
                k4[9], k4[10], k4[11] = alx*c_u, aly*c_u, alz*c_u

        for i in range(12):
            y[i] += (dt_signed / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])

        t_arr[step + 1] = (step + 1) * dt_signed
        x_mw[step + 1, 0], x_mw[step + 1, 1], x_mw[step + 1, 2] = y[0], y[1], y[2]
        v_mw[step + 1, 0], v_mw[step + 1, 1], v_mw[step + 1, 2] = y[3], y[4], y[5]
        x_lmc[step + 1, 0], x_lmc[step + 1, 1], x_lmc[step + 1, 2] = y[6], y[7], y[8]
        v_lmc[step + 1, 0], v_lmc[step + 1, 1], v_lmc[step + 1, 2] = y[9], y[10], y[11]

    return t_arr, x_mw, v_mw, x_lmc, v_lmc


@njit
def integrate_particles_in_mw_lmc(x0, v0, x_mw_traj, x_lmc_traj, params, dt_signed, stride=1):
    """
    Integrate N test particles from initial inertial (x0, v0) along precomputed MW+LMC trajectories
    (at full RK4 resolution, using linear midpoint interpolation for MW/LMC positions at half-steps).
    Returns MW-centric positions and velocities sampled every `stride` steps:
      pos_rel (N, n_out, 3), vel_rel_inertial (N, n_out, 3) [note: we pass v_mw_traj separately if needed]
    Here returns inertial pos (N, n_out, 3) and inertial vel (N, n_out, 3).
    """
    M_vir, r_s, fc, rho0_nfw, vmax_nfw, M_b, a_b, M_d, a_d, b_d, M_lmc, a_lmc = params
    n_p = x0.shape[0]
    n_steps = x_mw_traj.shape[0] - 1
    n_out = n_steps // stride + 1
    c_u = KMS_TO_KPC_PER_GYR

    pos_out = np.empty((n_p, n_out, 3), dtype=np.float64)
    vel_out = np.empty((n_p, n_out, 3), dtype=np.float64)

    for p in range(n_p):
        px, py, pz = x0[p, 0], x0[p, 1], x0[p, 2]
        vx, vy, vz = v0[p, 0], v0[p, 1], v0[p, 2]
        pos_out[p, 0, 0], pos_out[p, 0, 1], pos_out[p, 0, 2] = px, py, pz
        vel_out[p, 0, 0], vel_out[p, 0, 1], vel_out[p, 0, 2] = vx, vy, vz
        out_idx = 1

        for s in range(n_steps):
            mw0x, mw0y, mw0z = x_mw_traj[s, 0], x_mw_traj[s, 1], x_mw_traj[s, 2]
            mw1x, mw1y, mw1z = x_mw_traj[s + 1, 0], x_mw_traj[s + 1, 1], x_mw_traj[s + 1, 2]
            mwhx, mwhy, mwhz = 0.5 * (mw0x + mw1x), 0.5 * (mw0y + mw1y), 0.5 * (mw0z + mw1z)

            l0x, l0y, l0z = x_lmc_traj[s, 0], x_lmc_traj[s, 1], x_lmc_traj[s, 2]
            l1x, l1y, l1z = x_lmc_traj[s + 1, 0], x_lmc_traj[s + 1, 1], x_lmc_traj[s + 1, 2]
            lhx, lhy, lhz = 0.5 * (l0x + l1x), 0.5 * (l0y + l1y), 0.5 * (l0z + l1z)

            # k1
            a1x, a1y, a1z, _ = mw_accel_and_phi(px - mw0x, py - mw0y, pz - mw0z, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
            if M_lmc > 0.0:
                b1x, b1y, b1z, _ = hernquist_accel_and_phi(px - l0x, py - l0y, pz - l0z, M_lmc, a_lmc)
                a1x += b1x; a1y += b1y; a1z += b1z
            k1x, k1y, k1z = vx * c_u, vy * c_u, vz * c_u
            k1vx, k1vy, k1vz = a1x * c_u, a1y * c_u, a1z * c_u

            # k2
            p2x, p2y, p2z = px + 0.5 * dt_signed * k1x, py + 0.5 * dt_signed * k1y, pz + 0.5 * dt_signed * k1z
            v2x, v2y, v2z = vx + 0.5 * dt_signed * k1vx, vy + 0.5 * dt_signed * k1vy, vz + 0.5 * dt_signed * k1vz
            a2x, a2y, a2z, _ = mw_accel_and_phi(p2x - mwhx, p2y - mwhy, p2z - mwhz, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
            if M_lmc > 0.0:
                b2x, b2y, b2z, _ = hernquist_accel_and_phi(p2x - lhx, p2y - lhy, p2z - lhz, M_lmc, a_lmc)
                a2x += b2x; a2y += b2y; a2z += b2z
            k2x, k2y, k2z = v2x * c_u, v2y * c_u, v2z * c_u
            k2vx, k2vy, k2vz = a2x * c_u, a2y * c_u, a2z * c_u

            # k3
            p3x, p3y, p3z = px + 0.5 * dt_signed * k2x, py + 0.5 * dt_signed * k2y, pz + 0.5 * dt_signed * k2z
            v3x, v3y, v3z = vx + 0.5 * dt_signed * k2vx, vy + 0.5 * dt_signed * k2vy, vz + 0.5 * dt_signed * k2vz
            a3x, a3y, a3z, _ = mw_accel_and_phi(p3x - mwhx, p3y - mwhy, p3z - mwhz, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
            if M_lmc > 0.0:
                b3x, b3y, b3z, _ = hernquist_accel_and_phi(p3x - lhx, p3y - lhy, p3z - lhz, M_lmc, a_lmc)
                a3x += b3x; a3y += b3y; a3z += b3z
            k3x, k3y, k3z = v3x * c_u, v3y * c_u, v3z * c_u
            k3vx, k3vy, k3vz = a3x * c_u, a3y * c_u, a3z * c_u

            # k4
            p4x, p4y, p4z = px + dt_signed * k3x, py + dt_signed * k3y, pz + dt_signed * k3z
            v4x, v4y, v4z = vx + dt_signed * k3vx, vy + dt_signed * k3vy, vz + dt_signed * k3vz
            a4x, a4y, a4z, _ = mw_accel_and_phi(p4x - mw1x, p4y - mw1y, p4z - mw1z, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
            if M_lmc > 0.0:
                b4x, b4y, b4z, _ = hernquist_accel_and_phi(p4x - l1x, p4y - l1y, p4z - l1z, M_lmc, a_lmc)
                a4x += b4x; a4y += b4y; a4z += b4z
            k4x, k4y, k4z = v4x * c_u, v4y * c_u, v4z * c_u
            k4vx, k4vy, k4vz = a4x * c_u, a4y * c_u, a4z * c_u

            px += (dt_signed / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            py += (dt_signed / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
            pz += (dt_signed / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
            vx += (dt_signed / 6.0) * (k1vx + 2.0 * k2vx + 2.0 * k3vx + k4vx)
            vy += (dt_signed / 6.0) * (k1vy + 2.0 * k2vy + 2.0 * k3vy + k4vy)
            vz += (dt_signed / 6.0) * (k1vz + 2.0 * k2vz + 2.0 * k3vz + k4vz)

            if (s + 1) % stride == 0 and out_idx < n_out:
                pos_out[p, out_idx, 0], pos_out[p, out_idx, 1], pos_out[p, out_idx, 2] = px, py, pz
                vel_out[p, out_idx, 0], vel_out[p, out_idx, 1], vel_out[p, out_idx, 2] = vx, vy, vz
                out_idx += 1

    return pos_out, vel_out


@njit
def specific_energy_mw(pos, vel, params):
    """Specific orbital energy E = 0.5 v^2 + Phi_MW(r) [(km/s)^2] for (N,3) arrays."""
    M_vir, r_s, fc, rho0_nfw, vmax_nfw, M_b, a_b, M_d, a_d, b_d, M_lmc, a_lmc = params
    n = pos.shape[0]
    E = np.empty(n, dtype=np.float64)
    for i in range(n):
        _, _, _, phi = mw_accel_and_phi(pos[i, 0], pos[i, 1], pos[i, 2], M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
        v2 = vel[i, 0]**2 + vel[i, 1]**2 + vel[i, 2]**2
        E[i] = 0.5 * v2 + phi
    return E


if __name__ == '__main__':
    import os
    from coords_and_data import load_mw_catalog

    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    df = load_mw_catalog(os.path.join(base, 'data', 'dwarf_mw_lvdb_v1.1.3.csv'))
    lmc = df[df['key'] == 'lmc'].iloc[0]
    x_lmc0 = lmc[['X', 'Y', 'Z']].values.astype(np.float64)
    v_lmc0 = lmc[['VX', 'VY', 'VZ']].values.astype(np.float64)

    # Test 1: Circular velocity curve of fiducial MW
    p_fid = pot_params_tuple('M10_L15')
    print("=== Test 1: MW circular velocity curve (M10_L15) ===")
    for R in [8.122, 20.0, 50.0, 100.0, 200.0]:
        ax, ay, az, _ = mw_accel_and_phi(R, 0.0, 0.0, p_fid[0], p_fid[1], p_fid[2], p_fid[5], p_fid[6], p_fid[7], p_fid[8], p_fid[9])
        vc = math.sqrt(-R * ax)
        print(f"  R={R:6.2f} kpc -> v_c = {vc:6.2f} km/s")

    # Test 2: Energy conservation in static MW & timestep convergence
    print("\n=== Test 2: Static MW Energy Conservation (Draco over 5 Gyr) ===")
    p_stat = pot_params_tuple('MW_static')
    draco = df[df['key'] == 'draco_1'].iloc[0]
    x0 = draco[['X', 'Y', 'Z']].values.astype(np.float64)[None, :]
    v0 = draco[['VX', 'VY', 'VZ']].values.astype(np.float64)[None, :]
    for dt in [0.004, 0.001, 0.00025]:
        t_arr, xmw, vmw, xlmc, vlmc = integrate_mw_lmc_2body(x_lmc0, v_lmc0, p_stat, -5.0, dt, use_df=False)
        pos, vel = integrate_particles_in_mw_lmc(x0, v0, xmw, xlmc, p_stat, t_arr[1]-t_arr[0], stride=10)
        E = specific_energy_mw(pos[0], vel[0], p_stat)
        dE_rel = np.max(np.abs(E - E[0])) / abs(E[0])
        print(f"  dt={dt*1000:5.2f} Myr -> max |dE/E| = {dE_rel:.3e}, end pos = {pos[0, -1]}")

    # Test 3: Coupled MW+LMC orbit history & backward-forward reversibility with DF
    print("\n=== Test 3: Coupled MW+LMC 2-body orbits & reversibility ===")
    for pname in ['M08_L15', 'M10_L15', 'M10_L20', 'M13_L20']:
        pp = pot_params_tuple(pname)
        t_b, xmw_b, vmw_b, xlmc_b, vlmc_b = integrate_mw_lmc_2body(x_lmc0, v_lmc0, pp, -5.0, 0.001, use_df=True)
        d_rel = np.linalg.norm(xlmc_b - xmw_b, axis=1)
        idx_min = int(np.argmin(d_rel))
        mw_shift = np.linalg.norm(xmw_b[-1])
        # Reversibility test from -3 Gyr back to 0:
        t_b3, xmw_b3, vmw_b3, xlmc_b3, vlmc_b3 = integrate_mw_lmc_2body(x_lmc0, v_lmc0, pp, -3.0, 0.001, use_df=True)
        # Integrate forward from (-3 Gyr) state
        x_rel3 = xlmc_b3[-1] - xmw_b3[-1]
        v_rel3 = vlmc_b3[-1] - vmw_b3[-1]
        t_f3, xmw_f3, vmw_f3, xlmc_f3, vlmc_f3 = integrate_mw_lmc_2body(x_rel3, v_rel3, pp, +3.0, 0.001, use_df=True)
        err_pos = np.linalg.norm((xlmc_f3[-1] - xmw_f3[-1]) - x_lmc0)
        err_vel = np.linalg.norm((vlmc_f3[-1] - vmw_f3[-1]) - v_lmc0)
        print(f"  {pname:8s}: peri={d_rel[idx_min]:4.1f} kpc at t={t_b[idx_min]*1000:5.1f} Myr, d(-2Gyr)={d_rel[2000]:5.1f}, d(-5Gyr)={d_rel[-1]:5.1f} kpc, MW_shift(-5Gyr)={mw_shift:5.1f} kpc | rev_err: {err_pos:.2e} kpc, {err_vel:.2e} km/s")
