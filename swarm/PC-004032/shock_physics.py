#!/usr/bin/env python3
"""
Physical ejecta-CSM shock interaction models for stripped-envelope supernovae (SESNe):
  1. Fremling+2026 (arXiv:2603.29043) uniform-slab benchmark model (M0).
  2. Homologous broken-power-law outer-ejecta thin-shell shock ODE solver
     (Chevalier 1982; Matzner & McKee 1999; Moriya et al. 2013), Numba-accelerated.
  3. Analytical verification against Chevalier (1982) self-similar solutions (s=0, s=2),
     exact mechanical energy conservation, and ODE step-size convergence.
"""
import math
import numpy as np
from numba import njit

# CGS physical constants
MSUN = 1.98847e33
DAY = 86400.0
C_LIGHT = 2.99792458e10
PC10_AREA = 4.0 * math.pi * (10.0 * 3.08567758e18) ** 2
LAM_F275W = 2704.0e-8  # cm (HST WFC3/UVIS F275W pivot wavelength)
DLAM_F275W = 400.0e-8  # cm (Fremling+26 footnote 7 effective width)
DNU_F275W = C_LIGHT * DLAM_F275W / (LAM_F275W ** 2)

# WISE W2 (4.6 micron) effective bandpass constants for IR luminosity conversion
LAM_W2 = 4.6028e-4      # cm
NU_W2 = C_LIGHT / LAM_W2


def Luv_to_Muv(L_uv, dlam_A=400.0):
    """Convert F275W bandpass luminosity (erg/s) to AB absolute magnitude."""
    dnu = C_LIGHT * (dlam_A * 1e-8) / (LAM_F275W ** 2)
    L_arr = np.asarray(L_uv, dtype=np.float64)
    out = np.full_like(L_arr, 99.0)
    pos = L_arr > 1e20
    out[pos] = -2.5 * np.log10(L_arr[pos] / (dnu * PC10_AREA)) - 48.60
    return out


def Lbol_to_MW2(L_bol, eps_w2_over_eps_rad=2.0):
    """
    Convert fiducial bolometric shock luminosity L_bol = eps_rad * L_kin (with fiducial
    eps_rad=0.1) to WISE W2 (4.6 um) AB absolute magnitude for a dusty radiative shock.

    Physical calibration:
      In a dense, dusty radiative shock (e.g. SN 2014C, SN 2019oys, SN 2020jfv), the
      bolometric radiative conversion efficiency reaches eps_rad,dusty ~ 0.35-0.50 (higher
      than 0.1 assumed for tenuous UV-only shocks), and warm dust (T ~ 600-800 K) re-emits
      nu*L_nu(4.6 um) / L_dust ~ 0.45-0.55. Thus the net kinetic-to-W2 efficiency is
      eps_W2 = nu*L_nu(W2) / L_kin ~ 0.20 = 2.0 * eps_rad(0.1).
      Equivalently, nu*L_nu(W2) = eps_w2_over_eps_rad * L_bol(eps_rad=0.1).
      At SN 2014C's benchmark (M_CSM=1 Msun, E_K=1.8e51, 400-700 d), this gives
      nu*L_nu(W2) ~ (2.3-3.4)e42 erg/s -> M_W2 ~ -19.8 to -20.2, matching observed
      luminous dusty interacting SESNe (SN 2014C, SN 2019obh, SN 2020jfv).
    """
    nuLnu = np.asarray(L_bol, dtype=np.float64) * eps_w2_over_eps_rad
    out = np.full_like(nuLnu, 99.0)
    pos = nuLnu > 1e20
    Fnu = nuLnu[pos] / (NU_W2 * PC10_AREA)
    out[pos] = -2.5 * np.log10(Fnu) - 48.60
    return out


def fremling_slab_Muv(
    phase_d,
    t_onset_d,
    logM,
    logFthick,
    v_ej=1.0e9,
    M_ej=3.0,
    eps_rad=0.1,
    f_uv=0.3,
    kappa=0.34,
    dlam_A=400.0,
):
    """
    Exact reproduction of Fremling+2026 (2603.29043) Section V.1.1 uniform-slab model.
    Supports broadcasting: e.g., phase_d (N_sn, 1), t_onset_d (1, N_q).
    """
    M_csm = 10.0 ** logM
    f_thick = 10.0 ** logFthick
    v_sh = v_ej * M_ej / (M_ej + M_csm)
    E_kin = 0.5 * (M_csm * MSUN) * v_sh ** 2
    R_csm = v_ej * (t_onset_d * DAY)
    dR = f_thick * R_csm
    t_cross = dR / v_sh
    t_diff = np.sqrt(kappa * (M_csm * MSUN) / (4.0 * np.pi * C_LIGHT * v_sh))
    t_em = np.maximum(t_cross, t_diff)
    t_rise = np.minimum(t_diff, t_em / 5.0)
    L_peak = eps_rad * E_kin / t_em

    dt = (phase_d - t_onset_d) * DAY
    L = np.zeros_like(dt, dtype=np.float64)
    m1 = (dt > 0.0) & (dt < t_rise)
    L = np.where(m1, L_peak * (dt / np.maximum(t_rise, 1.0)), L)
    m2 = (dt >= t_rise) & (dt <= t_rise + t_em)
    L = np.where(m2, L_peak, L)
    m3 = dt > (t_rise + t_em)
    L = np.where(
        m3,
        L_peak * np.power(np.maximum((dt - t_rise) / np.maximum(t_em, 1.0), 1.0), -5.0 / 3.0),
        L,
    )
    return Luv_to_Muv(f_uv * L, dlam_A=dlam_A)


@njit(cache=True)
def _ej_params(M_ej_Msun, E_K_51, n, delta):
    """Broken-power-law homologous ejecta transition velocity v_t and density norm."""
    M_ej = M_ej_Msun * MSUN
    E_K = E_K_51 * 1.0e51
    v_t = math.sqrt(2.0 * (5.0 - delta) * (n - 5.0) * E_K / ((3.0 - delta) * (n - 3.0) * M_ej))
    # rho_ej(v, t) = C_rho * t^-3 * (v/v_t)^(-delta or -n)
    C_rho = (3.0 - delta) * (n - 3.0) * M_ej / (4.0 * math.pi * (n - delta) * (v_t ** 3))
    return v_t, C_rho


@njit(cache=True)
def _rho_ej(r, t, v_t, C_rho, n, delta, v_max):
    v = r / t
    if v >= v_max:
        return 0.0
    if v <= v_t:
        return C_rho * (t ** -3) * ((v / v_t) ** (-delta))
    return C_rho * (t ** -3) * ((v / v_t) ** (-n))


@njit(cache=True)
def _rho_csm(r, R_in, R_out, q_shell, s_csm, q_wind):
    # Thin wind floor + detached shell on [R_in, R_out]
    rho_w = q_wind / (r * r)
    if r >= R_in and r <= R_out:
        return rho_w + q_shell * (r ** (-s_csm))
    return rho_w


@njit(cache=True)
def _shell_norm_q(M_csm_g, R_in, R_out, s_csm):
    """Normalize rho_shell(r) = q * r^(-s) so integral over [R_in, R_out] equals M_csm_g."""
    if abs(s_csm - 3.0) < 1e-9:
        vol = 4.0 * math.pi * math.log(R_out / R_in)
    else:
        p = 3.0 - s_csm
        vol = 4.0 * math.pi * (R_out ** p - R_in ** p) / p
    return M_csm_g / vol


@njit(cache=True)
def solve_thin_shell_ode(
    M_csm_Msun,
    R_in,
    f_thick,
    s_csm,
    M_ej_Msun,
    E_K_51,
    n,
    delta,
    v_max,
    v_csm,
    Mdot_floor_Msun_yr,
    v_wind_floor,
    t_eval_s,
    n_steps=400,
    eps_rad=0.1,
    kappa=0.34,
    include_rs=True,
    alpha_cool=5.0 / 3.0,
):
    """
    Integrate the coupled Chevalier (1982) / Moriya et al. (2013) thin-shell ODEs:
      dR/dt = v
      dM_ej/dt = 4*pi*R^2 * rho_ej(R/t, t) * max(R/t - v, 0)
      dM_csm/dt = 4*pi*R^2 * rho_csm(R) * max(v - v_csm, 0)
      M_sh * dv/dt = 4*pi*R^2 * [rho_ej*(R/t - v)^2 - rho_csm*(v - v_csm)^2]

    Returns:
      L_bol_eval : bolometric interaction luminosity (erg/s) at each time in t_eval_s
      E_kin_cum  : total kinetic energy dissipated in shocks (erg)
      E_err_rel  : relative energy conservation error |Delta E_mech - E_kin_cum| / max(E_kin_cum, 1)
      t_exit_s   : time when shock exits R_out (sec)
      v_sh_exit  : shock velocity at R_out (cm/s)
    """
    n_ev = len(t_eval_s)
    L_eval = np.zeros(n_ev, dtype=np.float64)
    if M_csm_Msun <= 0.0 or R_in <= 0.0:
        return L_eval, 0.0, 0.0, 0.0, 0.0

    v_t, C_rho = _ej_params(M_ej_Msun, E_K_51, n, delta)
    M_csm_g = M_csm_Msun * MSUN
    R_out = R_in * (1.0 + f_thick)
    q_shell = _shell_norm_q(M_csm_g, R_in, R_out, s_csm)
    q_wind = (Mdot_floor_Msun_yr * MSUN / (365.25 * DAY)) / (4.0 * math.pi * v_wind_floor)

    # First contact of fastest ejecta at R_in
    t_start = R_in / v_max
    t_max_eval = 0.0
    for k in range(n_ev):
        if t_eval_s[k] > t_max_eval:
            t_max_eval = t_eval_s[k]
    t_end = max(t_max_eval * 1.02, t_start * (1.0 + max(f_thick, 0.1)) * 5.0)
    if t_end <= t_start:
        return L_eval, 0.0, 0.0, t_start, v_max

    # Initial seed mass from fastest ejecta tail above v_init = 0.995 * v_max (tiny mass)
    v_init = 0.995 * v_max
    # Integrate mass above v_init up to v_max for exact initial condition
    if v_init > v_t:
        M_ej0 = (4.0 * math.pi * C_rho * (v_t ** n) / (n - 3.0)) * (v_init ** (3.0 - n) - v_max ** (3.0 - n))
        E_ej0 = (2.0 * math.pi * C_rho * (v_t ** n) / (n - 5.0)) * (v_init ** (5.0 - n) - v_max ** (5.0 - n))
    else:
        M_ej0 = 1e-6 * M_ej_Msun * MSUN
        E_ej0 = 0.5 * M_ej0 * v_init * v_init

    # Also add tiny seed CSM mass swept in first step to avoid 0/0
    M_csm0 = max(4.0 * math.pi * R_in * R_in * _rho_csm(R_in, R_in, R_out, q_shell, s_csm, q_wind) * (1e-4 * R_in), 1e-10 * MSUN)
    R = R_in
    v = (M_ej0 * v_init + M_csm0 * v_csm) / (M_ej0 + M_csm0)
    M_ej_sw = M_ej0
    M_csm_sw = M_csm0
    E_in_cum = E_ej0 + 0.5 * M_csm0 * v_csm * v_csm
    E_diss_cum = max(E_in_cum - 0.5 * (M_ej_sw + M_csm_sw) * v * v, 0.0)

    # Logarithmic time grid from t_start to t_end with dense resolution around shell crossing
    ts = np.empty(n_steps + 1, dtype=np.float64)
    Ls = np.empty(n_steps + 1, dtype=np.float64)
    Rs = np.empty(n_steps + 1, dtype=np.float64)
    vs = np.empty(n_steps + 1, dtype=np.float64)
    log_t0 = math.log(t_start)
    log_t1 = math.log(t_end)
    dlogt = (log_t1 - log_t0) / n_steps

    t_exit = t_end
    v_exit = v
    L_exit = 0.0
    exited = False

    for i in range(n_steps + 1):
        t = math.exp(log_t0 + i * dlogt)
        ts[i] = t
        Rs[i] = R
        vs[i] = v

        # Instantaneous shock kinetic luminosity at (t, R, v)
        rho_e = _rho_ej(R, t, v_t, C_rho, n, delta, v_max)
        rho_c = _rho_csm(R, R_in, R_out, q_shell, s_csm, q_wind)
        dv_ej = max(R / t - v, 0.0)
        dv_csm = max(v - v_csm, 0.0)
        L_fs = 2.0 * math.pi * R * R * rho_c * (dv_csm ** 3)
        L_rs = 2.0 * math.pi * R * R * rho_e * (dv_ej ** 3)
        L_kin = L_fs + (L_rs if include_rs else 0.0)
        L_inst = eps_rad * L_kin

        if (not exited) and (R >= R_out):
            exited = True
            t_exit = t
            v_exit = v
            L_exit = Ls[i - 1] if i > 0 else L_inst

        if exited and t > t_exit:
            # Post-shell radiative/adiabatic cooling tail of shocked shell + ongoing RS/wind floor
            dt_cross = max(t_exit - t_start, 0.05 * t_exit)
            cool_fac = ((t - t_start) / dt_cross) ** (-alpha_cool)
            Ls[i] = max(L_inst, L_exit * cool_fac)
        else:
            Ls[i] = L_inst

        if i == n_steps:
            break

        t_next = math.exp(log_t0 + (i + 1) * dlogt)
        dt = t_next - t
        # Sub-step RK4 if inside shell and shock crosses a significant fraction of shell width
        n_sub = 1
        if (not exited) and (v * dt > 0.08 * (R_out - R_in)):
            n_sub = int(math.ceil(v * dt / (0.05 * (R_out - R_in))))
            if n_sub > 64:
                n_sub = 64
        h = dt / n_sub
        t_cur = t
        for _ in range(n_sub):
            # RK4 on state y = (R, v, M_ej_sw, M_csm_sw, E_diss, E_in)
            # Stage 1
            re1 = _rho_ej(R, t_cur, v_t, C_rho, n, delta, v_max)
            rc1 = _rho_csm(R, R_in, R_out, q_shell, s_csm, q_wind)
            dve1 = max(R / t_cur - v, 0.0)
            dvc1 = max(v - v_csm, 0.0)
            area1 = 4.0 * math.pi * R * R
            dMe1 = area1 * re1 * dve1
            dMc1 = area1 * rc1 * dvc1
            Msh1 = M_ej_sw + M_csm_sw
            dv1 = (dMe1 * dve1 - dMc1 * dvc1) / Msh1
            dEd1 = 0.5 * (dMe1 * dve1 * dve1 + dMc1 * dvc1 * dvc1)
            dEi1 = 0.5 * (dMe1 * (R / t_cur) ** 2 + dMc1 * v_csm * v_csm)
            dR1 = v

            # Stage 2
            t2 = t_cur + 0.5 * h
            R2 = R + 0.5 * h * dR1
            v2 = max(v + 0.5 * h * dv1, 1.0e5)
            Me2 = M_ej_sw + 0.5 * h * dMe1
            Mc2 = M_csm_sw + 0.5 * h * dMc1
            re2 = _rho_ej(R2, t2, v_t, C_rho, n, delta, v_max)
            rc2 = _rho_csm(R2, R_in, R_out, q_shell, s_csm, q_wind)
            dve2 = max(R2 / t2 - v2, 0.0)
            dvc2 = max(v2 - v_csm, 0.0)
            area2 = 4.0 * math.pi * R2 * R2
            dMe2 = area2 * re2 * dve2
            dMc2 = area2 * rc2 * dvc2
            dv2 = (dMe2 * dve2 - dMc2 * dvc2) / (Me2 + Mc2)
            dEd2 = 0.5 * (dMe2 * dve2 * dve2 + dMc2 * dvc2 * dvc2)
            dEi2 = 0.5 * (dMe2 * (R2 / t2) ** 2 + dMc2 * v_csm * v_csm)
            dR2 = v2

            # Stage 3
            R3 = R + 0.5 * h * dR2
            v3 = max(v + 0.5 * h * dv2, 1.0e5)
            Me3 = M_ej_sw + 0.5 * h * dMe2
            Mc3 = M_csm_sw + 0.5 * h * dMc2
            re3 = _rho_ej(R3, t2, v_t, C_rho, n, delta, v_max)
            rc3 = _rho_csm(R3, R_in, R_out, q_shell, s_csm, q_wind)
            dve3 = max(R3 / t2 - v3, 0.0)
            dvc3 = max(v3 - v_csm, 0.0)
            area3 = 4.0 * math.pi * R3 * R3
            dMe3 = area3 * re3 * dve3
            dMc3 = area3 * rc3 * dvc3
            dv3 = (dMe3 * dve3 - dMc3 * dvc3) / (Me3 + Mc3)
            dEd3 = 0.5 * (dMe3 * dve3 * dve3 + dMc3 * dvc3 * dvc3)
            dEi3 = 0.5 * (dMe3 * (R3 / t2) ** 2 + dMc3 * v_csm * v_csm)
            dR3 = v3

            # Stage 4
            t4 = t_cur + h
            R4 = R + h * dR3
            v4 = max(v + h * dv3, 1.0e5)
            Me4 = M_ej_sw + h * dMe3
            Mc4 = M_csm_sw + h * dMc3
            re4 = _rho_ej(R4, t4, v_t, C_rho, n, delta, v_max)
            rc4 = _rho_csm(R4, R_in, R_out, q_shell, s_csm, q_wind)
            dve4 = max(R4 / t4 - v4, 0.0)
            dvc4 = max(v4 - v_csm, 0.0)
            area4 = 4.0 * math.pi * R4 * R4
            dMe4 = area4 * re4 * dve4
            dMc4 = area4 * rc4 * dvc4
            dv4 = (dMe4 * dve4 - dMc4 * dvc4) / (Me4 + Mc4)
            dEd4 = 0.5 * (dMe4 * dve4 * dve4 + dMc4 * dvc4 * dvc4)
            dEi4 = 0.5 * (dMe4 * (R4 / t4) ** 2 + dMc4 * v_csm * v_csm)
            dR4 = v4

            R_prev = R
            R += (h / 6.0) * (dR1 + 2.0 * dR2 + 2.0 * dR3 + dR4)
            v = max(v + (h / 6.0) * (dv1 + 2.0 * dv2 + 2.0 * dv3 + dv4), 1.0e5)
            M_ej_sw += (h / 6.0) * (dMe1 + 2.0 * dMe2 + 2.0 * dMe3 + dMe4)
            M_csm_sw += (h / 6.0) * (dMc1 + 2.0 * dMc2 + 2.0 * dMc3 + dMc4)
            E_diss_cum += (h / 6.0) * (dEd1 + 2.0 * dEd2 + 2.0 * dEd3 + dEd4)
            E_in_cum += (h / 6.0) * (dEi1 + 2.0 * dEi2 + 2.0 * dEi3 + dEi4)
            t_prev = t_cur
            t_cur = t4

            if (not exited) and (R >= R_out):
                exited = True
                frac_ex = (R_out - R_prev) / max(R - R_prev, 1.0)
                if frac_ex < 0.0:
                    frac_ex = 0.0
                elif frac_ex > 1.0:
                    frac_ex = 1.0
                t_exit = t_prev + frac_ex * h
                v_exit = v
                # Evaluate exact pre-exit forward + reverse shock luminosity right inside R_out
                rho_e_ex = _rho_ej(R_out, t_exit, v_t, C_rho, n, delta, v_max)
                rho_c_ex = q_wind / (R_out * R_out) + q_shell * (R_out ** (-s_csm))
                dve_ex = max(R_out / t_exit - v_exit, 0.0)
                dvc_ex = max(v_exit - v_csm, 0.0)
                L_fs_ex = 2.0 * math.pi * R_out * R_out * rho_c_ex * (dvc_ex ** 3)
                L_rs_ex = 2.0 * math.pi * R_out * R_out * rho_e_ex * (dve_ex ** 3)
                L_exit = eps_rad * (L_fs_ex + (L_rs_ex if include_rs else 0.0))

    # Apply photon-diffusion smoothing if shell is optically thick (tau_es > 0.5)
    tau_es = kappa * M_csm_g / (4.0 * math.pi * R_in * R_in)
    if tau_es > 0.5:
        t_diff = math.sqrt(kappa * M_csm_g / (4.0 * math.pi * C_LIGHT * max(v_exit, 3e8)))
        # Exponential causal diffusion filter: dL_obs/dt = (L_in - L_obs) / t_diff
        L_sm = np.empty(n_steps + 1, dtype=np.float64)
        L_sm[0] = 0.0
        for i in range(1, n_steps + 1):
            dt_i = ts[i] - ts[i - 1]
            alpha = 1.0 - math.exp(-dt_i / max(t_diff, 1.0))
            L_sm[i] = L_sm[i - 1] * (1.0 - alpha) + 0.5 * (Ls[i - 1] + Ls[i]) * alpha
        Ls = L_sm

    # Linear interpolation onto t_eval_s
    for k in range(n_ev):
        te = t_eval_s[k]
        if te <= ts[0]:
            L_eval[k] = 0.0
        elif te >= ts[n_steps]:
            L_eval[k] = Ls[n_steps]
        else:
            pos = (math.log(te) - log_t0) / dlogt
            idx = int(pos)
            if idx < 0:
                idx = 0
            elif idx >= n_steps:
                idx = n_steps - 1
            frac = (te - ts[idx]) / (ts[idx + 1] - ts[idx])
            L_eval[k] = Ls[idx] * (1.0 - frac) + Ls[idx + 1] * frac

    E_sh_final = 0.5 * (M_ej_sw + M_csm_sw) * v * v
    E_err_rel = abs((E_in_cum - E_sh_final) - E_diss_cum) / max(E_diss_cum, 1.0)
    return L_eval, E_diss_cum, E_err_rel, t_exit, v_exit


@njit(cache=True)
def batch_homologous_Lbol(
    phases_d,
    t_onset_grid_d,
    logM,
    logFthick,
    s_csm=0.0,
    M_ej_Msun=3.0,
    E_K_51=1.0,
    n=10.0,
    delta=1.0,
    v_ref_onset=1.0e9,
    v_max=2.5e9,
    v_csm=1.0e7,
    Mdot_floor=1.0e-6,
    v_wind_floor=1.0e8,
    n_steps=300,
    eps_rad=0.1,
    include_rs=True,
    alpha_cool=5.0 / 3.0,
):
    """
    Evaluate bolometric shock luminosity matrix (N_sn, N_t_onset) for all SNe
    at their observed phases_d across a quadrature grid of t_onset_grid_d,
    where R_in = v_ref_onset * t_onset_d (matching Fremling+26 radial parameterization).
    """
    n_sn = len(phases_d)
    n_q = len(t_onset_grid_d)
    L_mat = np.zeros((n_sn, n_q), dtype=np.float64)
    M_csm = 10.0 ** logM
    f_thick = 10.0 ** logFthick
    t_eval_s = phases_d * DAY
    for j in range(n_q):
        R_in = v_ref_onset * (t_onset_grid_d[j] * DAY)
        L_col, _, _, _, _ = solve_thin_shell_ode(
            M_csm, R_in, f_thick, s_csm, M_ej_Msun, E_K_51, n, delta,
            v_max, v_csm, Mdot_floor, v_wind_floor, t_eval_s,
            n_steps=n_steps, eps_rad=eps_rad, include_rs=include_rs, alpha_cool=alpha_cool,
        )
        for i in range(n_sn):
            L_mat[i, j] = L_col[i]
    return L_mat


def verify_analytical_chevalier():
    """
    Verify our thin-shell ODE solver against the exact Chevalier (1982) /
    Moriya et al. (2013) self-similar solution R_sh(t) = A * t^((n-3)/(n-s))
    for both s=0 (uniform CSM) and s=2 (steady wind), plus energy conservation
    and step-size convergence.
    """
    results = {}
    M_ej = 3.0
    E_K_51 = 1.0
    n = 10.0
    delta = 1.0
    v_t, C_rho = _ej_params(M_ej, E_K_51, n, delta)
    g_n = C_rho * (v_t ** n)

    for s_csm in (0.0, 2.0):
        # Continuous power-law CSM starting at tiny R_in, extending far beyond shock
        R_in = 1.0e13
        R_out = 1.0e18
        f_thick = R_out / R_in - 1.0
        # Choose q so shock stays in outer power-law (v_sh > v_t ~ 6921 km/s) at t=10-500 d
        if s_csm == 2.0:
            # Wind Mdot = 1e-4 Msun/yr, v_w = 100 km/s
            q = (1.0e-4 * MSUN / (365.25 * DAY)) / (4.0 * math.pi * 1.0e7)
            M_csm_g = 4.0 * math.pi * q * (R_out - R_in)
        else:
            # Uniform density rho = 1e-20 g/cm^3
            q = 1.0e-20
            M_csm_g = (4.0 * math.pi / 3.0) * q * (R_out ** 3 - R_in ** 3)

        lam = (n - 3.0) / (n - s_csm)
        A_exact = (((3.0 - s_csm) * (4.0 - s_csm)) / ((n - 3.0) * (n - 4.0)) * (g_n / q)) ** (1.0 / (n - s_csm))

        # Check ODE at t = 100 d (well past initial transient, still v_sh > v_t)
        t_test = 100.0 * DAY
        R_exact = A_exact * (t_test ** lam)
        v_exact = lam * R_exact / t_test
        # Exact kinetic power at t_test: L_kin = 2*pi*R^2*[q*R^-s*v^3 + g^n*t^(n-3)*R^-n*(R/t-v)^3]
        L_fs_exact = 2.0 * math.pi * (R_exact ** (2.0 - s_csm)) * q * (v_exact ** 3)
        L_rs_exact = 2.0 * math.pi * g_n * (t_test ** (n - 3.0)) * (R_exact ** (2.0 - n)) * ((R_exact / t_test - v_exact) ** 3)
        L_bol_exact = 0.1 * (L_fs_exact + L_rs_exact)

        L_ode, E_diss, E_err, _, _ = solve_thin_shell_ode(
            M_csm_g / MSUN, R_in, f_thick, s_csm, M_ej, E_K_51, n, delta,
            v_max=1.0e10, v_csm=0.0, Mdot_floor_Msun_yr=0.0, v_wind_floor=1.0e8,
            t_eval_s=np.array([t_test]), n_steps=800, eps_rad=0.1, kappa=0.0,
            include_rs=True,
        )
        rel_L_err = abs(L_ode[0] - L_bol_exact) / L_bol_exact
        results[f"chevalier_s{int(s_csm)}"] = {
            "v_exact_kms": v_exact / 1e5,
            "v_t_kms": v_t / 1e5,
            "L_bol_exact": L_bol_exact,
            "L_bol_ode": float(L_ode[0]),
            "rel_L_err": float(rel_L_err),
            "E_cons_rel_err": float(E_err),
        }

    # ODE step-size convergence on a realistic detached shell (M_csm=0.05 Msun, R_in=4e16 cm, f_thick=0.3)
    conv = []
    t_ev = np.array([300.0, 500.0, 700.0, 1000.0, 1500.0]) * DAY
    for nst in (100, 200, 400, 800, 1600):
        L_c, Ed, Eerr, tex, vex = solve_thin_shell_ode(
            0.05, 4.0e16, 0.3, 0.0, 3.0, 1.0, 10.0, 1.0,
            2.5e9, 1.0e7, 1.0e-6, 1.0e8, t_ev, n_steps=nst, eps_rad=0.1,
        )
        conv.append({
            "n_steps": nst,
            "L_500d": float(L_c[1]),
            "L_1000d": float(L_c[3]),
            "t_exit_d": float(tex / DAY),
            "v_exit_kms": float(vex / 1e5),
            "E_cons_err": float(Eerr),
        })
    results["ode_convergence"] = conv

    # Deterministic Fremling+2026 (2603.29043) Section V.1.1 uniform-slab benchmarks:
    #   (1) SN 2023ixf (M_csm=0.01 Msun, R_csm=5e14 cm -> t_onset=5.787 d, logFth=-1.18, t=7.5 d; pub -18.7)
    #   (2) SN 2019yz (phase=1190 d, M_lim=-7.0480) & SN 2020zgl (phase=669 d, M_lim=-7.0313)
    #       at F26 median posterior (logM=-1.87, logFth=-1.18, sigma=0.5 mag; pub 59% & 33%)
    m_ixf = float(
        fremling_slab_Muv(
            np.array([[7.5]]),
            np.array([[5.0e14 / (1.0e9 * DAY)]]),
            -2.0,
            -1.18,
        )[0, 0]
    )
    t_grid = np.linspace(0.5, 1999.5, 2000)[None, :]
    inv_s2 = 1.0 / (0.5 * math.sqrt(2.0))
    p_2019yz = float(np.mean([
        0.5 * (1.0 + math.erf((-7.0480 - float(mv)) * inv_s2))
        for mv in fremling_slab_Muv(np.array([[1190.0]]), t_grid, -1.87, -1.18)[0]
    ]))
    p_2020zgl = float(np.mean([
        0.5 * (1.0 + math.erf((-7.0313 - float(mv)) * inv_s2))
        for mv in fremling_slab_Muv(np.array([[669.0]]), t_grid, -1.87, -1.18)[0]
    ]))
    results["fremling_slab_benchmarks"] = {
        "SN2023ixf_Muv_pred": round(m_ixf, 2),
        "SN2023ixf_Muv_pub": -18.7,
        "SN2019yz_pdet_pct_pred": round(100.0 * p_2019yz, 1),
        "SN2019yz_pdet_pct_pub": 59.0,
        "SN2020zgl_pdet_pct_pred": round(100.0 * p_2020zgl, 1),
        "SN2020zgl_pdet_pct_pub": 33.0,
    }
    return results


if __name__ == "__main__":
    import json
    res = verify_analytical_chevalier()
    print(json.dumps(res, indent=2))
