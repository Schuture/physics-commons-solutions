"""First-principles relativistic Boris test-particle simulation of electron
pitch-angle scattering by whistler wave packets inside 1D magnetic dips.

Dimensionless units anchored to background B0 and electron density n0:
  - time:     t_tilde = Omega_ce0 * t
  - velocity: v_tilde = v / v_Ae0,  v_Ae0 = c * (Omega_ce0 / omega_pe0)
  - length:   z_tilde = z / d_e0,   d_e0  = c / omega_pe0
  - B-field:  B_tilde = B / B0
  - E-field:  E_tilde = E / (v_Ae0 * B0)
  - speed of light: c_tilde = omega_pe0 / Omega_ce0  (= 87 at 0.2 au, Colomban+2024)

Background magnetic dip (exactly divergence-free paraxial model):
  B_z(z) = 1 - Delta_B * sech^2(z / L_dip)
  B_x(x,y,z) = -0.5 * x * dB_z/dz
  B_y(x,y,z) = -0.5 * y * dB_z/dz

Whistler wave packet (exact Coulomb-gauge vector potential A_w => div B_w = 0,
div E_w = 0, curl E_w = -dB_w/dt to machine precision):
  sum_m A_{w,m}(z,t) with R-mode cold-plasma dispersion k_m(z),
  s_k = -1 counter-streaming (sunward, resonant with v_z > 0 strahl) or
  s_k = +1 strahl-aligned (anti-sunward, non-resonant for fundamental n=-1).
"""

from __future__ import annotations

import json
import math
import pathlib
import time

import numba as nb
import numpy as np

M_E_EV = 510998.95  # m_e c^2 in eV


def energy_ev_to_vtilde(e_ev: float, c_tilde: float) -> float:
    gamma = 1.0 + e_ev / M_E_EV
    beta = math.sqrt(1.0 - 1.0 / (gamma * gamma))
    return beta * c_tilde


def vtilde_to_energy_ev(v_tilde: float, c_tilde: float) -> float:
    b2 = (v_tilde / c_tilde) ** 2
    gamma = 1.0 / math.sqrt(max(1.0 - b2, 1e-15))
    return (gamma - 1.0) * M_E_EV


def cold_whistler_k(omega: float, b_z: float, c_tilde: float) -> float:
    """Exact cold-plasma parallel R-mode (whistler) wavenumber."""
    denom = b_z - omega
    if denom <= 1e-12:
        raise ValueError(f"Wave frequency omega={omega} >= local B_z={b_z}")
    k2 = omega * omega * (1.0 / (c_tilde * c_tilde) + 1.0 / (omega * denom))
    return math.sqrt(k2)


def cold_whistler_vg(omega: float, b_z: float, c_tilde: float) -> float:
    """Group velocity d(omega)/dk of cold-plasma parallel R-mode."""
    denom = b_z - omega
    k = cold_whistler_k(omega, b_z, c_tilde)
    dk2_dw = 2.0 * omega / (c_tilde * c_tilde) + b_z / (denom * denom)
    return 2.0 * k / dk2_dw


def build_wave_tables(
    omegas: np.ndarray,
    dB_amps: np.ndarray,
    phases: np.ndarray,
    delta_B: float,
    L_dip: float,
    sigma_z: float,
    z_max: float,
    c_tilde: float,
    s_k: float,
    wkb_amp: bool = True,
    uniform_env: bool = False,
    n_tab: int = 8193,
):
    """Precompute exact WKB phase integral phi(z), amplitude g(z), and g'(z)."""
    z_tab = np.linspace(-z_max, z_max, n_tab)
    dz = z_tab[1] - z_tab[0]
    u = z_tab / L_dip
    ch = np.cosh(np.clip(u, -40.0, 40.0))
    sech2 = 1.0 / (ch * ch)
    bz = 1.0 - delta_B * sech2

    m_modes = len(omegas)
    cphi_tab = np.zeros((m_modes, n_tab), dtype=np.float64)
    sphi_tab = np.zeros((m_modes, n_tab), dtype=np.float64)
    wg_tab = np.zeros((m_modes, n_tab), dtype=np.float64)
    gp_tab = np.zeros((m_modes, n_tab), dtype=np.float64)
    dB_tab = np.zeros((m_modes, n_tab), dtype=np.float64)

    for m in range(m_modes):
        w = float(omegas[m])
        k_arr = np.array([cold_whistler_k(w, float(b), c_tilde) for b in bz])
        cint = np.zeros(n_tab, dtype=np.float64)
        cint[1:] = np.cumsum(0.5 * (k_arr[:-1] + k_arr[1:]) * dz)
        i0 = n_tab // 2
        cint -= cint[i0]
        phi = s_k * cint + phases[m]
        cphi_tab[m] = np.cos(phi)
        sphi_tab[m] = np.sin(phi)

        if uniform_env:
            env = np.ones(n_tab, dtype=np.float64)
        else:
            env = np.exp(-0.5 * (z_tab / sigma_z) ** 2)

        if wkb_amp and delta_B > 0.0:
            vg0 = cold_whistler_vg(w, 1.0, c_tilde)
            vg_arr = np.array([cold_whistler_vg(w, float(b), c_tilde) for b in bz])
            amp_factor = np.sqrt(vg0 / vg_arr)
        else:
            amp_factor = np.ones(n_tab, dtype=np.float64)

        dB_local = dB_amps[m] * env * amp_factor
        g_local = dB_local / (s_k * k_arr)
        gp_local = np.gradient(g_local, dz, edge_order=2)
        dB_tab[m] = dB_local
        wg_tab[m] = w * g_local
        gp_tab[m] = gp_local

    return z_tab[0], dz, n_tab, cphi_tab, sphi_tab, wg_tab, gp_tab, dB_tab


@nb.njit(inline="always")
def _fields_at(
    x: float,
    y: float,
    z: float,
    delta_B: float,
    L_dip: float,
    z0: float,
    inv_dz: float,
    n_tab: int,
    m_modes: int,
    cw_arr: np.ndarray,
    sw_arr: np.ndarray,
    cphi_tab: np.ndarray,
    sphi_tab: np.ndarray,
    wg_tab: np.ndarray,
    gp_tab: np.ndarray,
    dB_tab: np.ndarray,
):
    if delta_B > 0.0:
        u = z / L_dip
        if abs(u) > 40.0:
            bz = 1.0
            dbz_dz = 0.0
        else:
            ch = math.cosh(u)
            sech2 = 1.0 / (ch * ch)
            bz = 1.0 - delta_B * sech2
            dbz_dz = 2.0 * delta_B * sech2 * math.tanh(u) / L_dip
        bx = -0.5 * x * dbz_dz
        by = -0.5 * y * dbz_dz
    else:
        bx = 0.0
        by = 0.0
        bz = 1.0

    ex = 0.0
    ey = 0.0
    if m_modes > 0:
        fidx = (z - z0) * inv_dz
        if 0.0 <= fidx < (n_tab - 1):
            idx = int(fidx)
            frac = fidx - idx
            omf = 1.0 - frac
            for m in range(m_modes):
                cph = cphi_tab[m, idx] * omf + cphi_tab[m, idx + 1] * frac
                sph = sphi_tab[m, idx] * omf + sphi_tab[m, idx + 1] * frac
                wg = wg_tab[m, idx] * omf + wg_tab[m, idx + 1] * frac
                gp = gp_tab[m, idx] * omf + gp_tab[m, idx + 1] * frac
                dB = dB_tab[m, idx] * omf + dB_tab[m, idx + 1] * frac
                cw = cw_arr[m]
                sw = sw_arr[m]
                # cos(wt - phi) = cw*cph + sw*sph; sin(wt - phi) = sw*cph - cw*sph
                ca = cw * cph + sw * sph
                sa = sw * cph - cw * sph
                ex += wg * sa
                ey -= wg * ca
                bx += dB * ca - gp * sa
                by += dB * sa + gp * ca
    return ex, ey, 0.0, bx, by, bz


@nb.njit(parallel=True)
def push_ensemble_boris(
    v0_mag: float,
    mu0_arr: np.ndarray,
    gyro_phi0: np.ndarray,
    t0_arr: np.ndarray,
    c_tilde: float,
    dt: float,
    max_steps: int,
    z_start: float,
    z_exit: float,
    delta_B: float,
    L_dip: float,
    z0_tab: float,
    dz_tab: float,
    n_tab: int,
    omegas: np.ndarray,
    cphi_tab: np.ndarray,
    sphi_tab: np.ndarray,
    wg_tab: np.ndarray,
    gp_tab: np.ndarray,
    dB_tab: np.ndarray,
    stop_on_exit: bool,
    track_mub: bool,
):
    """Relativistic Boris pusher with q/m = -1 in dimensionless units."""
    n_p = mu0_arr.shape[0]
    m_modes = omegas.shape[0]
    mu_out = np.zeros(n_p, dtype=np.float64)
    vmag_out = np.zeros(n_p, dtype=np.float64)
    gamma_out = np.zeros(n_p, dtype=np.float64)
    exit_flag = np.zeros(n_p, dtype=np.int32)
    t_end = np.zeros(n_p, dtype=np.float64)
    z_end = np.zeros(n_p, dtype=np.float64)
    b_min_arr = np.ones(n_p, dtype=np.float64)
    mub_err_max = np.zeros(n_p, dtype=np.float64)

    inv_dz = 1.0 / dz_tab
    inv_c2 = 1.0 / (c_tilde * c_tilde)
    gamma0 = 1.0 / math.sqrt(1.0 - v0_mag * v0_mag * inv_c2)
    half_dt = 0.5 * dt

    # Precompute phase rotation steps for phasor recurrence
    cdw = np.empty(max(1, m_modes), dtype=np.float64)
    sdw = np.empty(max(1, m_modes), dtype=np.float64)
    for m in range(m_modes):
        cdw[m] = math.cos(omegas[m] * dt)
        sdw[m] = math.sin(omegas[m] * dt)

    for i in nb.prange(n_p):
        mu0 = mu0_arr[i]
        sin0 = math.sqrt(max(0.0, 1.0 - mu0 * mu0))
        vperp0 = v0_mag * sin0
        vz0 = v0_mag * mu0
        ph0 = gyro_phi0[i]
        ux = gamma0 * vperp0 * math.cos(ph0)
        uy = gamma0 * vperp0 * math.sin(ph0)
        uz = gamma0 * vz0

        z = z_start
        t = t0_arr[i]
        u_dip = z / L_dip if delta_B > 0.0 else 41.0
        if delta_B > 0.0 and abs(u_dip) < 40.0:
            ch = math.cosh(u_dip)
            bz0 = 1.0 - delta_B / (ch * ch)
        else:
            bz0 = 1.0
        x = uy / bz0
        y = -ux / bz0
        mub0 = (ux * ux + uy * uy) / (2.0 * bz0)

        cw_arr = np.empty(max(1, m_modes), dtype=np.float64)
        sw_arr = np.empty(max(1, m_modes), dtype=np.float64)
        for m in range(m_modes):
            ang0 = omegas[m] * t
            cw_arr[m] = math.cos(ang0)
            sw_arr[m] = math.sin(ang0)

        flag = 0
        b_min = bz0
        max_mub_err = 0.0

        for step in range(max_steps):
            ex, ey, ez, bx, by, bz = _fields_at(
                x, y, z, delta_B, L_dip, z0_tab, inv_dz, n_tab, m_modes,
                cw_arr, sw_arr, cphi_tab, sphi_tab, wg_tab, gp_tab, dB_tab,
            )
            if track_mub:
                bmag = math.sqrt(bx * bx + by * by + bz * bz)
                if bmag < b_min:
                    b_min = bmag
                if mub0 > 1e-12:
                    ub = (ux * bx + uy * by + uz * bz) / bmag
                    up2 = max(0.0, ux * ux + uy * uy + uz * uz - ub * ub)
                    mub = up2 / (2.0 * bmag)
                    err = abs(mub - mub0) / mub0
                    if err > max_mub_err:
                        max_mub_err = err

            ux_m = ux - half_dt * ex
            uy_m = uy - half_dt * ey
            uz_m = uz - half_dt * ez

            gam = math.sqrt(1.0 + (ux_m * ux_m + uy_m * uy_m + uz_m * uz_m) * inv_c2)
            coef = -half_dt / gam

            tx = coef * bx
            ty = coef * by
            tz = coef * bz
            t2 = tx * tx + ty * ty + tz * tz
            sf = 2.0 / (1.0 + t2)
            sx = sf * tx
            sy = sf * ty
            sz = sf * tz

            upx = ux_m + (uy_m * tz - uz_m * ty)
            upy = uy_m + (uz_m * tx - ux_m * tz)
            upz = uz_m + (ux_m * ty - uy_m * tx)

            ux_p = ux_m + (upy * sz - upz * sy)
            uy_p = uy_m + (upz * sx - upx * sz)
            uz_p = uz_m + (upx * sy - upy * sx)

            ux = ux_p - half_dt * ex
            uy = uy_p - half_dt * ey
            uz = uz_p - half_dt * ez

            gam = math.sqrt(1.0 + (ux * ux + uy * uy + uz * uz) * inv_c2)
            inv_gam = 1.0 / gam
            x += ux * inv_gam * dt
            y += uy * inv_gam * dt
            z += uz * inv_gam * dt
            t += dt

            if m_modes > 0:
                renorm = (step & 255) == 255
                for m in range(m_modes):
                    ncw = cw_arr[m] * cdw[m] - sw_arr[m] * sdw[m]
                    nsw = sw_arr[m] * cdw[m] + cw_arr[m] * sdw[m]
                    if renorm:
                        inv_n = 1.5 - 0.5 * (ncw * ncw + nsw * nsw)
                        ncw *= inv_n
                        nsw *= inv_n
                    cw_arr[m] = ncw
                    sw_arr[m] = nsw

            if stop_on_exit:
                if z >= z_exit:
                    flag = 1
                    break
                if z <= z_start - 5.0 and uz < 0.0:
                    flag = -1
                    break

        gam = math.sqrt(1.0 + (ux * ux + uy * uy + uz * uz) * inv_c2)
        umag = math.sqrt(ux * ux + uy * uy + uz * uz)
        vmag = umag / gam
        mu_f = uz / umag if umag > 0.0 else 0.0
        mu_out[i] = mu_f
        vmag_out[i] = vmag
        gamma_out[i] = gam
        exit_flag[i] = flag
        t_end[i] = t
        z_end[i] = z
        b_min_arr[i] = b_min
        mub_err_max[i] = max_mub_err

    return mu_out, vmag_out, gamma_out, exit_flag, t_end, z_end, b_min_arr, mub_err_max


def exact_linear_impulse_var_mu(
    v0_mag: float,
    mu0: float,
    omega: float,
    dB0: float,
    sigma_z: float,
    c_tilde: float,
    s_k: float,
) -> float:
    """Exact closed-form Born/linear-impulse variance <(Delta mu)^2> for a single
    Gaussian spatial whistler packet in a uniform background field B0.
    """
    k = s_k * cold_whistler_k(omega, 1.0, c_tilde)
    v_par = v0_mag * mu0
    dw = 1.0 - omega + k * v_par
    v_ph = omega / k
    env_factor = math.pi * (sigma_z / v_par) ** 2 * math.exp(-((dw * sigma_z / v_par) ** 2))
    return env_factor * (dB0 ** 2) * (1.0 - mu0 * mu0) * (1.0 - mu0 * v_ph / v0_mag) ** 2


def run_case(
    *,
    e_ev: float,
    mu0_values: np.ndarray,
    n_per_mu: int,
    delta_B: float,
    L_dip: float,
    omegas: np.ndarray,
    dB_total: float,
    s_k: float,
    sigma_z: float,
    z_half: float,
    c_tilde: float,
    dt: float,
    wkb_amp: bool = True,
    uniform_env: bool = False,
    seed: int = 42,
    t_factor: float = 3.0,
    max_steps_cap: int = 40000,
    track_mub: bool = False,
):
    rng = np.random.default_rng(seed)
    v0 = energy_ev_to_vtilde(e_ev, c_tilde)
    m_modes = len(omegas)
    if m_modes > 0 and dB_total > 0.0:
        dB_amps = np.full(m_modes, dB_total / math.sqrt(m_modes), dtype=np.float64)
        phases = rng.uniform(0.0, 2.0 * math.pi, size=m_modes)
    else:
        omegas = np.zeros(0, dtype=np.float64)
        dB_amps = np.zeros(0, dtype=np.float64)
        phases = np.zeros(0, dtype=np.float64)

    z_tab_max = z_half + 100.0
    z0_tab, dz_tab, n_tab, cphi_tab, sphi_tab, wg_tab, gp_tab, dB_tab = build_wave_tables(
        omegas=omegas,
        dB_amps=dB_amps,
        phases=phases,
        delta_B=delta_B,
        L_dip=L_dip,
        sigma_z=sigma_z,
        z_max=z_tab_max,
        c_tilde=c_tilde,
        s_k=s_k,
        wkb_amp=wkb_amp,
        uniform_env=uniform_env,
        n_tab=16385,
    )

    n_mu = len(mu0_values)
    mu0_all = np.repeat(mu0_values, n_per_mu)
    gyro_all = rng.uniform(0.0, 2.0 * math.pi, size=n_mu * n_per_mu)
    if m_modes > 0:
        t0_all = rng.uniform(0.0, 2.0 * math.pi / float(np.min(omegas)) * 4.0, size=n_mu * n_per_mu)
    else:
        t0_all = np.zeros(n_mu * n_per_mu, dtype=np.float64)

    min_vpar = v0 * float(np.min(mu0_values))
    max_steps = min(max_steps_cap, int(t_factor * (2.0 * z_half) / max(min_vpar, 0.2) / dt) + 200)

    mu_out, vmag_out, gam_out, flag, t_end, z_end, b_min, mub_err = push_ensemble_boris(
        v0_mag=v0,
        mu0_arr=mu0_all,
        gyro_phi0=gyro_all,
        t0_arr=t0_all,
        c_tilde=c_tilde,
        dt=dt,
        max_steps=max_steps,
        z_start=-z_half,
        z_exit=z_half,
        delta_B=delta_B,
        L_dip=L_dip,
        z0_tab=z0_tab,
        dz_tab=dz_tab,
        n_tab=n_tab,
        omegas=omegas,
        cphi_tab=cphi_tab,
        sphi_tab=sphi_tab,
        wg_tab=wg_tab,
        gp_tab=gp_tab,
        dB_tab=dB_tab,
        stop_on_exit=True,
        track_mub=track_mub,
    )

    results_per_mu = []
    for j, m0 in enumerate(mu0_values):
        sl = slice(j * n_per_mu, (j + 1) * n_per_mu)
        dmu = mu_out[sl] - m0
        fl = flag[sl]
        tr = fl == 1
        dmu_tr = dmu[tr]
        dE = np.array([vtilde_to_energy_ev(float(vm), c_tilde) - e_ev for vm in vmag_out[sl]])
        results_per_mu.append({
            "mu0": float(m0),
            "alpha0_deg": float(math.degrees(math.acos(m0))),
            "n_total": int(n_per_mu),
            "n_transmitted": int(np.sum(tr)),
            "n_reflected": int(np.sum(fl == -1)),
            "n_trapped": int(np.sum(fl == 0)),
            "mean_dmu": float(np.mean(dmu_tr)) if np.any(tr) else None,
            "var_dmu": float(np.mean(dmu_tr ** 2)) if np.any(tr) else None,
            "std_dmu": float(np.std(dmu_tr)) if np.any(tr) else None,
            "dmu_rms_all": float(np.sqrt(np.mean(dmu ** 2))),
            "dalpha_rms_deg": float(math.degrees(math.sqrt(np.mean((np.arccos(np.clip(mu_out[sl], -1.0, 1.0)) - math.acos(m0)) ** 2)))),
            "mean_dE_ev": float(np.mean(dE)),
            "rms_dE_over_E": float(np.sqrt(np.mean((dE / e_ev) ** 2))),
            "mean_transit_t": float(np.mean(t_end[sl] - t0_all[sl])),
            "max_mub_err": float(np.max(mub_err[sl])),
            "median_mub_err": float(np.median(mub_err[sl])),
        })
    return results_per_mu


def run_self_tests(c_tilde: float = 87.0) -> dict:
    """Verify (1) adiabatic mu & energy conservation with waves off,
    (2) exact uniform plane-wave frame-energy conservation,
    (3) exact closed-form linear-impulse <(Delta mu)^2> & (dB/B0)^2 scaling.
    """
    out = {}
    v0 = energy_ev_to_vtilde(300.0, c_tilde)
    mu0_test = np.array([0.5, 0.7, 0.85, 0.95], dtype=np.float64)
    for L_dip in (10.0, 30.0, 100.0):
        res = run_case(
            e_ev=300.0,
            mu0_values=mu0_test,
            n_per_mu=500,
            delta_B=0.30,
            L_dip=L_dip,
            omegas=np.zeros(0),
            dB_total=0.0,
            s_k=-1.0,
            sigma_z=100.0,
            z_half=max(300.0, 5.0 * L_dip),
            c_tilde=c_tilde,
            dt=0.05,
            seed=101,
            track_mub=True,
        )
        out[f"waves_off_L{int(L_dip)}"] = {
            "max_rms_dE_over_E": max(r["rms_dE_over_E"] for r in res),
            "max_dmu_rms": max(r["dmu_rms_all"] for r in res),
            "max_mub_err_dip": max(r["max_mub_err"] for r in res),
            "by_mu": [{k: r[k] for k in ("mu0", "dmu_rms_all", "rms_dE_over_E", "max_mub_err")} for r in res],
        }

    w_pw = 0.10
    dB_pw = 0.01
    k_pw = -cold_whistler_k(w_pw, 1.0, c_tilde)
    vph = w_pw / k_pw
    z0_tab, dz_tab, n_tab, cphi_tab, sphi_tab, wg_tab, gp_tab, dB_tab = build_wave_tables(
        omegas=np.array([w_pw]),
        dB_amps=np.array([dB_pw]),
        phases=np.array([0.0]),
        delta_B=0.0,
        L_dip=100.0,
        sigma_z=100.0,
        z_max=1000.0,
        c_tilde=c_tilde,
        s_k=-1.0,
        wkb_amp=False,
        uniform_env=True,
        n_tab=2049,
    )
    rng = np.random.default_rng(7)
    n_pw = 256
    mu0_pw = np.full(n_pw, 0.85)
    g0_pw = rng.uniform(0.0, 2.0 * math.pi, n_pw)
    t0_pw = rng.uniform(0.0, 2.0 * math.pi / w_pw, n_pw)
    mu_o, vm_o, gam_o, _, _, _, _, _ = push_ensemble_boris(
        v0_mag=v0, mu0_arr=mu0_pw, gyro_phi0=g0_pw, t0_arr=t0_pw, c_tilde=c_tilde,
        dt=0.05, max_steps=2000, z_start=0.0, z_exit=1e9,
        delta_B=0.0, L_dip=100.0, z0_tab=z0_tab, dz_tab=dz_tab, n_tab=n_tab,
        omegas=np.array([w_pw]), cphi_tab=cphi_tab, sphi_tab=sphi_tab, wg_tab=wg_tab, gp_tab=gp_tab, dB_tab=dB_tab,
        stop_on_exit=False, track_mub=False,
    )
    e_wf0 = v0 * v0 * (1.0 - 0.85 ** 2) + (v0 * 0.85 - vph) ** 2
    e_wf1 = vm_o * vm_o * (1.0 - mu_o ** 2) + (vm_o * mu_o - vph) ** 2
    out["uniform_plane_wave_frame_energy_max_rel_err"] = float(np.max(np.abs(e_wf1 - e_wf0) / e_wf0))

    k_res = cold_whistler_k(0.10, 1.0, c_tilde)
    v_res = (1.0 - 0.10) / k_res
    e_res = vtilde_to_energy_ev(v_res / 0.90, c_tilde)
    sigma_t = 30.0
    ql_checks = []
    for dB_t in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2):
        res_t = run_case(
            e_ev=e_res,
            mu0_values=np.array([0.90]),
            n_per_mu=4096,
            delta_B=0.0,
            L_dip=100.0,
            omegas=np.array([0.10]),
            dB_total=dB_t,
            s_k=-1.0,
            sigma_z=sigma_t,
            z_half=6.0 * sigma_t,
            c_tilde=c_tilde,
            dt=0.05,
            wkb_amp=False,
            seed=202,
        )[0]
        v_t = energy_ev_to_vtilde(e_res, c_tilde)
        ana = exact_linear_impulse_var_mu(v_t, 0.90, 0.10, dB_t, sigma_t, c_tilde, -1.0)
        ql_checks.append({
            "dB_over_B0": dB_t,
            "sim_var_dmu": res_t["var_dmu"],
            "analytic_var_dmu": ana,
            "ratio_sim_to_analytic": res_t["var_dmu"] / ana,
            "dalpha_rms_deg": res_t["dalpha_rms_deg"],
        })
    out["linear_impulse_benchmark"] = {
        "e_res_ev": float(e_res),
        "mu0": 0.90,
        "omega": 0.10,
        "sigma_z": sigma_t,
        "checks": ql_checks,
    }
    return out


def compute_dip_enhancement_table(c_tilde: float = 87.0) -> dict:
    """Comprehensive sweep of magnetic-dip scattering enhancement eta_dip = <(dmu)^2>_dip / <(dmu)^2>_unif."""
    bb_omegas = np.linspace(0.05, 0.18, 9)
    mono_omegas = np.array([0.10])
    mu_grid = np.array([0.75, 0.85, 0.92, 0.96], dtype=np.float64)
    n_per_mu = 1024
    dt = 0.10

    L_dip_nom = 100.0
    sigma_z_nom = 80.0
    z_half_nom = 400.0

    energies = [100.0, 200.0, 300.0, 500.0, 700.0, 1000.0]
    delta_Bs = [0.0, 0.05, 0.15, 0.30, 0.50]
    dB_list = [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]

    bb_grid = []
    unif_ref = {}
    t_sw = time.time()
    for dB_t in dB_list:
        print(f"  [sweep] dB_w/B0 = {dB_t:.0e} (elapsed {time.time() - t_sw:.1f}s)", flush=True)
        for e_ev in energies:
            res_u = run_case(
                e_ev=e_ev, mu0_values=mu_grid, n_per_mu=n_per_mu,
                delta_B=0.0, L_dip=L_dip_nom, omegas=bb_omegas, dB_total=dB_t,
                s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
                c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=300,
            )
            unif_ref[(dB_t, e_ev)] = res_u
            for dB_dip in delta_Bs:
                if dB_dip == 0.0:
                    res = res_u
                else:
                    res = run_case(
                        e_ev=e_ev, mu0_values=mu_grid, n_per_mu=n_per_mu,
                        delta_B=dB_dip, L_dip=L_dip_nom, omegas=bb_omegas, dB_total=dB_t,
                        s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
                        c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=300,
                    )
                var_u = np.array([r["var_dmu"] if r["var_dmu"] is not None else 0.0 for r in res_u])
                var_d = np.array([r["var_dmu"] if r["var_dmu"] is not None else 0.0 for r in res])
                eta_arr = [float(var_d[k] / var_u[k]) if var_u[k] > 1e-12 else None for k in range(len(mu_grid))]
                eta_mean = float(np.sum(var_d) / np.sum(var_u)) if np.sum(var_u) > 1e-12 else None
                eta_strahl = float(np.sum(var_d[1:]) / np.sum(var_u[1:])) if np.sum(var_u[1:]) > 1e-12 else None
                bb_grid.append({
                    "dB_w_over_B0": dB_t,
                    "e_ev": e_ev,
                    "delta_B_dip": dB_dip,
                    "L_dip": L_dip_nom,
                    "sigma_z": sigma_z_nom,
                    "var_dmu_mean": float(np.mean(var_d)),
                    "var_dmu_strahl": float(np.mean(var_d[1:])),
                    "dalpha_rms_deg_strahl": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in res[1:]]))),
                    "eta_dip_all": eta_mean,
                    "eta_dip_strahl": eta_strahl,
                    "eta_by_mu": eta_arr,
                    "n_reflected_frac": float(np.mean([r["n_reflected"] / r["n_total"] for r in res])),
                    "n_trapped_frac": float(np.mean([r["n_trapped"] / r["n_total"] for r in res])),
                    "per_mu": res,
                })

    wkb_ablation = []
    for dB_dip in (0.15, 0.30, 0.50):
        for e_ev in (100.0, 300.0, 700.0, 1000.0):
            res_u = unif_ref[(1e-2, e_ev)]
            res_nowkb = run_case(
                e_ev=e_ev, mu0_values=mu_grid, n_per_mu=n_per_mu,
                delta_B=dB_dip, L_dip=L_dip_nom, omegas=bb_omegas, dB_total=1e-2,
                s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
                c_tilde=c_tilde, dt=dt, wkb_amp=False, seed=300,
            )
            var_u = np.array([r["var_dmu"] for r in res_u])
            var_nw = np.array([r["var_dmu"] for r in res_nowkb])
            wkb_ablation.append({
                "e_ev": e_ev,
                "delta_B_dip": dB_dip,
                "dB_w_over_B0": 1e-2,
                "eta_dip_strahl_nowkb": float(np.sum(var_nw[1:]) / np.sum(var_u[1:])),
                "dalpha_rms_deg_strahl_nowkb": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in res_nowkb[1:]]))),
                "var_dmu_strahl_nowkb": float(np.mean(var_nw[1:])),
            })

    scale_sweep = []
    for L_d in (10.0, 30.0, 100.0, 300.0):
        zh = max(450.0, 4.5 * L_d)
        ref_fx = None
        for dB_dip in (0.0, 0.30):
            res_fx = run_case(
                e_ev=300.0, mu0_values=mu_grid, n_per_mu=n_per_mu,
                delta_B=dB_dip, L_dip=L_d, omegas=bb_omegas, dB_total=1e-2,
                s_k=-1.0, sigma_z=80.0, z_half=zh,
                c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=301, track_mub=True,
            )
            if dB_dip == 0.0:
                ref_fx = res_fx
            else:
                vu = np.array([r["var_dmu"] for r in ref_fx])
                vd = np.array([r["var_dmu"] for r in res_fx])
                scale_sweep.append({
                    "mode": "fixed_sigma80",
                    "L_dip": L_d,
                    "sigma_z": 80.0,
                    "delta_B_dip": dB_dip,
                    "e_ev": 300.0,
                    "eta_dip_strahl": float(np.sum(vd[1:]) / np.sum(vu[1:])),
                    "dalpha_rms_deg_strahl": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in res_fx[1:]]))),
                    "max_mub_err": max(r["max_mub_err"] for r in res_fx),
                })
        ref_pr = None
        for dB_dip in (0.0, 0.30):
            sig = 0.8 * L_d
            res_pr = run_case(
                e_ev=300.0, mu0_values=mu_grid, n_per_mu=n_per_mu,
                delta_B=dB_dip, L_dip=L_d, omegas=bb_omegas, dB_total=1e-2,
                s_k=-1.0, sigma_z=sig, z_half=max(120.0, 4.5 * L_d),
                c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=301, track_mub=True,
            )
            if dB_dip == 0.0:
                ref_pr = res_pr
            else:
                vu = np.array([r["var_dmu"] for r in ref_pr])
                vd = np.array([r["var_dmu"] for r in res_pr])
                scale_sweep.append({
                    "mode": "prop_sigma0.8L",
                    "L_dip": L_d,
                    "sigma_z": sig,
                    "delta_B_dip": dB_dip,
                    "e_ev": 300.0,
                    "eta_dip_strahl": float(np.sum(vd[1:]) / np.sum(vu[1:])),
                    "dalpha_rms_deg_strahl": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in res_pr[1:]]))),
                })

    mono_sweep = []
    for e_ev in (100.0, 200.0, 300.0, 500.0, 700.0, 1000.0):
        ru = run_case(
            e_ev=e_ev, mu0_values=np.array([0.90]), n_per_mu=n_per_mu,
            delta_B=0.0, L_dip=L_dip_nom, omegas=mono_omegas, dB_total=1e-2,
            s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
            c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=302,
        )[0]
        rd = run_case(
            e_ev=e_ev, mu0_values=np.array([0.90]), n_per_mu=n_per_mu,
            delta_B=0.30, L_dip=L_dip_nom, omegas=mono_omegas, dB_total=1e-2,
            s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
            c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=302,
        )[0]
        mono_sweep.append({
            "e_ev": e_ev,
            "mu0": 0.90,
            "omega": 0.10,
            "delta_B_dip": 0.30,
            "var_dmu_unif": ru["var_dmu"],
            "var_dmu_dip": rd["var_dmu"],
            "dalpha_unif_deg": ru["dalpha_rms_deg"],
            "dalpha_dip_deg": rd["dalpha_rms_deg"],
            "eta_mono": rd["var_dmu"] / ru["var_dmu"] if ru["var_dmu"] > 1e-14 else None,
        })

    aligned_control = []
    for e_ev in (100.0, 300.0, 700.0):
        for dB_dip in (0.0, 0.30):
            ra = run_case(
                e_ev=e_ev, mu0_values=mu_grid, n_per_mu=n_per_mu,
                delta_B=dB_dip, L_dip=L_dip_nom, omegas=bb_omegas, dB_total=1e-2,
                s_k=+1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
                c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=303,
            )
            aligned_control.append({
                "e_ev": e_ev,
                "delta_B_dip": dB_dip,
                "dB_w_over_B0": 1e-2,
                "var_dmu_strahl_aligned": float(np.mean([r["var_dmu"] for r in ra[1:]])),
                "dalpha_rms_deg_strahl_aligned": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in ra[1:]]))),
            })

    c_sensitivity = []
    for ct in (50.0, 87.0, 150.0, 220.0):
        ru = run_case(
            e_ev=300.0, mu0_values=mu_grid, n_per_mu=n_per_mu,
            delta_B=0.0, L_dip=L_dip_nom, omegas=bb_omegas, dB_total=1e-2,
            s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
            c_tilde=ct, dt=dt, wkb_amp=True, seed=304,
        )
        rd = run_case(
            e_ev=300.0, mu0_values=mu_grid, n_per_mu=n_per_mu,
            delta_B=0.30, L_dip=L_dip_nom, omegas=bb_omegas, dB_total=1e-2,
            s_k=-1.0, sigma_z=sigma_z_nom, z_half=z_half_nom,
            c_tilde=ct, dt=dt, wkb_amp=True, seed=304,
        )
        vu = np.array([r["var_dmu"] for r in ru])
        vd = np.array([r["var_dmu"] for r in rd])
        c_sensitivity.append({
            "wpe_over_wce": ct,
            "e_ev": 300.0,
            "delta_B_dip": 0.30,
            "dB_w_over_B0": 1e-2,
            "var_dmu_strahl_unif": float(np.mean(vu[1:])),
            "var_dmu_strahl_dip": float(np.mean(vd[1:])),
            "dalpha_rms_deg_unif": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in ru[1:]]))),
            "dalpha_rms_deg_dip": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in rd[1:]]))),
            "eta_dip_strahl": float(np.sum(vd[1:]) / np.sum(vu[1:])),
        })

    return {
        "broadband_omegas": bb_omegas.tolist(),
        "mu_grid": mu_grid.tolist(),
        "L_dip_nom": L_dip_nom,
        "sigma_z_nom": sigma_z_nom,
        "z_half_nom": z_half_nom,
        "n_per_mu": n_per_mu,
        "dt": dt,
        "broadband_grid": bb_grid,
        "wkb_ablation": wkb_ablation,
        "scale_sweep": scale_sweep,
        "mono_sweep": mono_sweep,
        "aligned_control": aligned_control,
        "wpe_wce_sensitivity": c_sensitivity,
    }


def run_convergence_tests(c_tilde: float = 87.0) -> dict:
    """Convergence in dt, N_p, z_half, and random seed — including +1 refinement beyond headline."""
    bb_omegas = np.linspace(0.05, 0.18, 9)
    mu_grid = np.array([0.85, 0.92, 0.96], dtype=np.float64)

    def _eval(dt, n_per_mu, z_half, seed):
        ru = run_case(
            e_ev=300.0, mu0_values=mu_grid, n_per_mu=n_per_mu,
            delta_B=0.0, L_dip=100.0, omegas=bb_omegas, dB_total=1e-2,
            s_k=-1.0, sigma_z=80.0, z_half=z_half,
            c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=seed,
        )
        rd = run_case(
            e_ev=300.0, mu0_values=mu_grid, n_per_mu=n_per_mu,
            delta_B=0.30, L_dip=100.0, omegas=bb_omegas, dB_total=1e-2,
            s_k=-1.0, sigma_z=80.0, z_half=z_half,
            c_tilde=c_tilde, dt=dt, wkb_amp=True, seed=seed,
        )
        vu = float(np.mean([r["var_dmu"] for r in ru]))
        vd = float(np.mean([r["var_dmu"] for r in rd]))
        return {
            "dt": dt,
            "n_per_mu": n_per_mu,
            "z_half": z_half,
            "seed": seed,
            "var_unif": vu,
            "var_dip": vd,
            "eta_dip": vd / vu,
            "dalpha_dip_deg": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in rd]))),
        }

    return {
        "dt_sweep": [_eval(dt, 1024, 400.0, 300) for dt in (0.30, 0.16, 0.10, 0.05)],
        "np_sweep": [_eval(0.10, np_, 400.0, 300) for np_ in (256, 512, 1024, 2048, 4096)],
        "zhalf_sweep": [_eval(0.10, 1024, zh, 300) for zh in (300.0, 400.0, 600.0)],
        "seed_sweep": [_eval(0.10, 1024, 400.0, sd) for sd in (300, 301, 302, 303, 304)],
    }


def run_direct_amp_validation(c_tilde: float = 87.0) -> list[dict]:
    """Direct Boris validation at intermediate amplitudes dB_w/B0 = 0.005 (Colomban+2024 mean)
    and 0.020 (broadening onset knee) at Delta_B = 0.30 across all 6 strahl energies,
    leaving the main broadband_grid and all existing seeds untouched.
    """
    bb_omegas = np.linspace(0.05, 0.18, 9)
    mu_grid = np.array([0.75, 0.82, 0.88, 0.93, 0.97], dtype=np.float64)
    energies = (100.0, 200.0, 300.0, 500.0, 700.0, 1000.0)
    rows = []
    for dB_t in (0.005, 0.020):
        for e_ev in energies:
            res = run_case(
                e_ev=e_ev, mu0_values=mu_grid, n_per_mu=1024,
                delta_B=0.30, L_dip=100.0, omegas=bb_omegas, dB_total=dB_t,
                s_k=-1.0, sigma_z=80.0, z_half=400.0,
                c_tilde=c_tilde, dt=0.10, wkb_amp=True, seed=300,
            )
            var_d = np.array([r["var_dmu"] if r["var_dmu"] is not None else 0.0 for r in res])
            rows.append({
                "dB_w_over_B0": dB_t,
                "e_ev": e_ev,
                "delta_B_dip": 0.30,
                "var_dmu_strahl": float(np.mean(var_d[1:])),
                "dalpha_rms_deg_strahl": float(np.sqrt(np.mean([r["dalpha_rms_deg"] ** 2 for r in res[1:]]))),
                "per_mu": res,
            })
    return rows


def main():
    t0 = time.time()
    base_dir = pathlib.Path(__file__).resolve().parent
    out_dir = base_dir / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[boris] numba threads = {nb.get_num_threads()}")
    print("[boris] Running self-tests...")
    self_tests = run_self_tests(c_tilde=87.0)
    print(f"  wave-off L=100 max dE/E={self_tests['waves_off_L100']['max_rms_dE_over_E']:.3e}, "
          f"max dmu={self_tests['waves_off_L100']['max_dmu_rms']:.3e}, "
          f"max mub_err={self_tests['waves_off_L100']['max_mub_err_dip']:.3e}")
    print(f"  wave-off L=10  max dmu={self_tests['waves_off_L10']['max_dmu_rms']:.3e}, "
          f"max mub_err={self_tests['waves_off_L10']['max_mub_err_dip']:.3e}")
    print(f"  plane-wave frame-E rel err={self_tests['uniform_plane_wave_frame_energy_max_rel_err']:.3e}")
    for c in self_tests["linear_impulse_benchmark"]["checks"]:
        print(f"  QL dB/B0={c['dB_over_B0']:.0e}: ratio={c['ratio_sim_to_analytic']:.4f}, dalpha={c['dalpha_rms_deg']:.4f} deg")

    print("[boris] Running dip enhancement sweeps...")
    sweeps = compute_dip_enhancement_table(c_tilde=87.0)

    print("[boris] Running convergence tests (+1 refinement beyond headline)...")
    conv = run_convergence_tests(c_tilde=87.0)

    print("[boris] Running direct amplitude validation at dB_w/B0 = 0.005 and 0.020...")
    direct_amp_val = run_direct_amp_validation(c_tilde=87.0)

    payload = {
        "c_tilde_wpe_over_wce": 87.0,
        "elapsed_s": time.time() - t0,
        "self_tests": self_tests,
        "sweeps": sweeps,
        "convergence": conv,
        "direct_amp_validation": direct_amp_val,
    }
    out_path = out_dir / "boris_dip_results.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"[boris] Saved {out_path} ({out_path.stat().st_size} bytes) in {time.time() - t0:.1f}s")

    print("\n=== Summary: broadband eta_dip_strahl (L_dip=100 d_e) ===")
    for e_ev in (100.0, 300.0, 700.0, 1000.0):
        print(f"  E = {e_ev:.0f} eV:")
        for dB_t in (1e-3, 1e-2, 3e-2, 1e-1):
            row = [x for x in sweeps["broadband_grid"] if x["e_ev"] == e_ev and x["dB_w_over_B0"] == dB_t]
            vals = "  ".join(
                f"dB={x['delta_B_dip']:.2f}:eta={(x['eta_dip_strahl'] or 0.0):.3f}({x['dalpha_rms_deg_strahl']:.2f}deg)"
                for x in row
            )
            print(f"    dBw={dB_t:.0e} | {vals}")

    print("\n=== Convergence (dt & N_p & z_half & seed) ===")
    for k in ("dt_sweep", "np_sweep", "zhalf_sweep", "seed_sweep"):
        print(f"  {k}:")
        for r in conv[k]:
            print(f"    dt={r['dt']} np={r['n_per_mu']} zh={r['z_half']} sd={r['seed']} -> "
                  f"eta={r['eta_dip']:.4f}, dalpha_dip={r['dalpha_dip_deg']:.3f} deg")


if __name__ == "__main__":
    main()
