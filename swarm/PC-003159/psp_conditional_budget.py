#!/usr/bin/env python3
"""
psp_conditional_budget.py — Multi-regime Parker Solar Probe analysis of the interaction
between coherent intermittent structures (PVI), ion-scale waves (ICW/KAW), and turbulent
heating (intermittent stochastic heating Q_SH, signed resonant Q_ICW, signed/unsigned LET,
and non-adiabatic CGL/entropy epoch diagnostics).

Reproduces & extends Bowen et al. (2024 NatAs, arXiv:2306.04881), Bowen et al. (2025,
arXiv:2509.20654), and Xi et al. (2026, arXiv:2607.17484) across 90 hours of PSP FIELDS
(292.97 Sa/s mag_rtn) + SWEAP SPAN-i (protons sf00 & alphas sf0a) spanning 5 encounters
(E6, E8, E9, E10, E12) and 3 distinct solar-wind regimes:
  R1: Sub-Alfvenic imbalanced (M_A < 1, |sigma_c| >= 0.6)
  R2: Super-Alfvenic imbalanced (M_A >= 1, |sigma_c| >= 0.6)
  R3: Low-cross-helicity / non-Alfvenic (|sigma_c| < 0.45)

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=./.local/lib/python3.10/site-packages \
    python3 submission/PC-003159/psp_conditional_budget.py --data_dir .tmp/PC-003159/psp_data \
    --out_dir submission/PC-003159/psp_results
"""

from concurrent.futures import ProcessPoolExecutor
import argparse
import glob
import json
import os
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import stats, fft as sp_fft
import cdflib

warnings.filterwarnings("ignore", category=RuntimeWarning)

# Physical constants (SI)
MU0 = 4.0e-7 * np.pi
MP  = 1.67262192369e-27
QP  = 1.602176634e-19
EV  = 1.602176634e-19
KB  = 1.380649e-23
RS  = 6.957e5  # km

# Official SPAN-i L3 QUALITY_FLAG bad-data bitmask:
# Bit 0 (Overflow), Bit 3 (Spoiler), Bit 8 (Over-deflection), Bit 10 (Bad E-table), Bit 11 (MCP test)
SPI_BAD_MASK = 0x0D09


def load_spi_day(path_p, path_a=None, path_qtn=None):
    """Load SPAN-i proton (and optionally alpha + SQTN) CDF for one day with strict quality/FOV hygiene."""
    cp = cdflib.CDF(path_p)
    ep = cp.varget("Epoch").astype(np.int64)
    t_s = ep * 1e-9  # seconds (TT2000)
    qf = cp.varget("QUALITY_FLAG")
    dens = cp.varget("DENS").astype(np.float64)        # cm^-3
    temp = cp.varget("TEMP").astype(np.float64)        # eV
    tten = cp.varget("T_TENSOR_INST").astype(np.float64)  # (N,6): Txx,Tyy,Tzz,Txy,Txz,Tyz [eV]
    vel_rtn = cp.varget("VEL_RTN_SUN").astype(np.float64) # km/s
    vel_sc  = cp.varget("VEL_SC").astype(np.float64)      # km/s
    vel_inst = cp.varget("VEL_INST").astype(np.float64)   # km/s
    mag_inst = cp.varget("MAGF_INST").astype(np.float64)  # nT
    r_rs = cp.varget("SUN_DIST").astype(np.float64) / RS
    eflux = cp.varget("EFLUX_VS_PHI").astype(np.float64)

    # FOV quality: peak azimuthal flux bin strictly interior (1..6) AND sunward edge bin < 35% of flux
    ef_clean = np.nan_to_num(eflux, nan=-1.0)
    phi_peak = np.argmax(ef_clean, axis=1)
    tot_ef = np.nansum(np.maximum(eflux, 0.0), axis=1)
    edge_frac = np.nan_to_num(eflux[:, 0], nan=0.0) / np.where(tot_ef > 0, tot_ef, np.nan)
    fov_ok = (phi_peak >= 1) & (phi_peak <= 6) & (edge_frac < 0.35)

    # Compute exact T_par and T_perp in instrument frame using MAGF_INST
    bmag_inst = np.linalg.norm(mag_inst, axis=1)
    bhat = mag_inst / np.where(bmag_inst[:, None] > 1e-3, bmag_inst[:, None], np.nan)
    bx, by, bz = bhat[:, 0], bhat[:, 1], bhat[:, 2]
    Txx, Tyy, Tzz, Txy, Txz, Tyz = [tten[:, i] for i in range(6)]
    Tpar = (Txx*bx*bx + Tyy*by*by + Tzz*bz*bz
            + 2.0*(Txy*bx*by + Txz*bx*bz + Tyz*by*bz))
    Tperp = 0.5 * ((Txx + Tyy + Tzz) - Tpar)

    good = (((qf & SPI_BAD_MASK) == 0)
            & fov_ok
            & np.isfinite(dens) & (dens > 1.0) & (dens < 1e5)
            & np.isfinite(temp) & (temp > 1.0) & (temp < 2000.0)
            & np.isfinite(Tpar) & (Tpar > 0.5) & (Tpar < 2500.0)
            & np.isfinite(Tperp) & (Tperp > 0.5) & (Tperp < 2500.0)
            & np.isfinite(bmag_inst) & (bmag_inst > 1.0)
            & np.all(np.isfinite(vel_rtn), axis=1))

    out = {
        "t": t_s, "good": good, "dens": dens, "temp": temp,
        "Tpar": Tpar, "Tperp": Tperp,
        "vel_rtn": vel_rtn, "vel_sc": vel_sc, "vel_inst": vel_inst,
        "mag_inst": mag_inst, "bmag_inst": bmag_inst, "r_rs": r_rs,
        "fov_ok_frac": float(np.mean(fov_ok)),
    }

    # Optional alpha moments interpolated onto proton timestamps (nearest within 7s)
    if path_a and os.path.exists(path_a):
        ca = cdflib.CDF(path_a)
        epa = ca.varget("Epoch").astype(np.int64) * 1e-9
        qfa = ca.varget("QUALITY_FLAG")
        da = ca.varget("DENS").astype(np.float64)
        ta = ca.varget("TEMP").astype(np.float64)
        tta = ca.varget("T_TENSOR_INST").astype(np.float64)
        maga = ca.varget("MAGF_INST").astype(np.float64)
        vela = ca.varget("VEL_RTN_SUN").astype(np.float64)
        bma = np.linalg.norm(maga, axis=1)
        bha = maga / np.where(bma[:, None] > 1e-3, bma[:, None], np.nan)
        Tpa = (tta[:,0]*bha[:,0]**2 + tta[:,1]*bha[:,1]**2 + tta[:,2]*bha[:,2]**2
               + 2.0*(tta[:,3]*bha[:,0]*bha[:,1] + tta[:,4]*bha[:,0]*bha[:,2] + tta[:,5]*bha[:,1]*bha[:,2]))
        Tpera = 0.5 * ((tta[:,0] + tta[:,1] + tta[:,2]) - Tpa)
        good_a = (((qfa & SPI_BAD_MASK) == 0) & np.isfinite(da) & (da > 0.05)
                  & np.isfinite(ta) & (ta > 5.0) & (ta < 1e4)
                  & np.isfinite(Tpa) & (Tpa > 1.0) & np.isfinite(Tpera) & (Tpera > 1.0))
        # Nearest-neighbor alignment onto proton grid within 7.5 s
        idx = np.searchsorted(epa, t_s)
        idx = np.clip(idx, 0, len(epa) - 1)
        idx_m = np.clip(idx - 1, 0, len(epa) - 1)
        use_m = np.abs(t_s - epa[idx_m]) < np.abs(t_s - epa[idx])
        idx = np.where(use_m, idx_m, idx)
        dt_match = np.abs(t_s - epa[idx])
        ok_a = good_a[idx] & (dt_match < 7.5)
        out["alpha_ok"] = ok_a
        out["dens_a"] = np.where(ok_a, da[idx], np.nan)
        out["temp_a"] = np.where(ok_a, ta[idx], np.nan)
        out["Tpar_a"] = np.where(ok_a, Tpa[idx], np.nan)
        out["Tperp_a"] = np.where(ok_a, Tpera[idx], np.nan)
        out["vel_a"] = np.where(ok_a[:, None], vela[idx], np.nan)
    else:
        out["alpha_ok"] = np.zeros(len(t_s), dtype=bool)
        for k in ["dens_a", "temp_a", "Tpar_a", "Tperp_a"]:
            out[k] = np.full(len(t_s), np.nan)
        out["vel_a"] = np.full((len(t_s), 3), np.nan)

    # Optional SQTN density sanity check
    out["qtn_ratio_med"] = np.nan
    if path_qtn and os.path.exists(path_qtn):
        try:
            cq = cdflib.CDF(path_qtn)
            zv = cq.cdf_info().zVariables
            epq = cq.varget("Epoch").astype(np.int64) * 1e-9
            nq = cq.varget("electron_density").astype(np.float64) if "electron_density" in zv else None
            if nq is not None:
                m_q = np.isfinite(nq) & (nq > 1.0)
                if np.sum(m_q) > 50:
                    nq_i = np.interp(t_s[good], epq[m_q], nq[m_q], left=np.nan, right=np.nan)
                    rat = dens[good] / nq_i
                    fin = rat[np.isfinite(rat) & (rat > 0.1) & (rat < 5.0)]
                    if len(fin) > 20:
                        out["qtn_ratio_med"] = float(np.median(fin))
        except Exception:
            pass

    return out


def morlet_cwt_fft(x, dt, freqs, w0=6.0):
    """
    Fast exact 6th-order Morlet continuous wavelet transform via FFT convolution
    (Torrence & Compo 1998 normalization so sum_t |W(t,f)|^2 / N corresponds to PSD).
    """
    N = len(x)
    # Pad to next fast length to avoid wrap-around artifacts
    nfft = sp_fft.next_fast_len(N)
    X = sp_fft.fft(x - np.mean(x), n=nfft)
    ang_f = 2.0 * np.pi * sp_fft.fftfreq(nfft, d=dt)  # rad/s
    pos = ang_f > 0.0
    W = np.empty((len(freqs), N), dtype=np.complex128)
    # Fourier factor for Morlet: s = (w0 + sqrt(2 + w0^2)) / (4*pi*f)
    fourier_factor = (4.0 * np.pi) / (w0 + np.sqrt(2.0 + w0 * w0))
    norm_pref = (np.pi ** -0.25)
    for i, f in enumerate(freqs):
        s = 1.0 / (f * fourier_factor)
        psi_hat = np.zeros(nfft, dtype=np.float64)
        arg = s * ang_f[pos] - w0
        # Normalize so that (2 * dt / N) * sum_t |W(t,f)|^2 approximates one-sided PSD [units^2 / Hz]
        # Specifically: integral |psi_hat(w)|^2 dw/(2*pi) = 1/dt => norm = sqrt(2*pi*s/dt) * pi^-0.25
        psi_hat[pos] = np.sqrt(2.0 * np.pi * s / dt) * norm_pref * np.exp(-0.5 * arg * arg)
        w_full = sp_fft.ifft(X * psi_hat)
        W[i, :] = w_full[:N]
    # Note: one-sided PSD estimate at (t,f) is 2 * dt * |W(t,f)|^2
    return W


def cold_icw_kpar_from_fsc(f_sc, Omega_p, vA, Vpar_sc):
    """
    Solve the Doppler-shifted cold-plasma parallel LH-ICW dispersion relation:
      2*pi*f_sc = omega(k_par) + k_par * Vpar_sc
    where omega(k) = (Omega_p/2) * (k d_p)^2 * (sqrt(1 + 4/(k d_p)^2) - 1), d_p = vA / Omega_p.
    Returns (k_par [rad/m], omega [rad/s], v_ph [m/s]) for vectorized f_sc > 0.
    For outward waves with Vpar_sc = V_sw * |cos(theta_VB)| >= 0, RHS is strictly monotonic in k_par > 0!
    """
    dp = vA / Omega_p
    w_sc = 2.0 * np.pi * np.asarray(f_sc, dtype=np.float64)
    # Vectorized Newton/bisection on dimensionless x = k_par * dp > 0
    # RHS(x) = Omega_p * [0.5 * x^2 * (sqrt(1 + 4/x^2) - 1) + (Vpar_sc / vA) * x]
    Mpar = max(abs(Vpar_sc) / vA, 0.01)
    lo = np.full_like(w_sc, 1e-6)
    hi = np.maximum(w_sc / (Omega_p * Mpar) * 2.0, 20.0)
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        om = 0.5 * mid * mid * (np.sqrt(1.0 + 4.0 / (mid * mid)) - 1.0)
        val = Omega_p * (om + Mpar * mid)
        lo = np.where(val < w_sc, mid, lo)
        hi = np.where(val >= w_sc, mid, hi)
    x = 0.5 * (lo + hi)
    kpar = x / dp
    omega = Omega_p * 0.5 * x * x * (np.sqrt(1.0 + 4.0 / (x * x)) - 1.0)
    vph = omega / np.maximum(kpar, 1e-30)
    return kpar, omega, vph


def compute_Q_icw_signed(P_icw_f, freqs, Omega_p, vA, Vpar_sc, Tperp_eV, Tpar_eV):
    """
    Exact Kennel-Engelmann quasilinear parallel-ICW heating rate Q_ICW [W/m^3]
    for a bi-Maxwellian proton VDF (verified exact against Q = 2*|gamma|*U_w):
      Q_ICW = (sqrt(pi)/mu0) * int df_sc [Omega_p*(Omega_p - omega)/(|k_par|*v_th_par)]
              * P_ICW(f_sc) * exp(-(omega - Omega_p)^2 / (k_par^2 v_th_par^2))
              * [1 - (Omega_p/omega - 1)*(Tperp/Tpar - 1)]
    Positive = cyclotron damping (proton heating); Negative = ICW instability emission (proton cooling).
    Input P_icw_f is one-sided PSD of circularly polarized perpendicular B in [T^2 / Hz].
    """
    kpar, omega, _ = cold_icw_kpar_from_fsc(freqs, Omega_p, vA, Vpar_sc)
    vth_par = np.sqrt(2.0 * Tpar_eV * EV / MP)
    aniso = Tperp_eV / max(Tpar_eV, 0.1)
    # Avoid numerical singularity if omega -> Omega_p
    d_om = np.maximum(Omega_p - omega, 1e-6 * Omega_p)
    wres = -d_om / np.maximum(kpar, 1e-30)
    arg = (wres / vth_par) ** 2
    # Cap exponent to avoid underflow noise
    exp_fac = np.where(arg < 100.0, np.exp(-arg), 0.0)
    bracket = 1.0 - (Omega_p / np.maximum(omega, 1e-9) - 1.0) * (aniso - 1.0)
    integrand = (np.sqrt(np.pi) / MU0) * (Omega_p * d_om / (np.maximum(kpar, 1e-30) * vth_par)) * P_icw_f * exp_fac * bracket
    return float(np.trapezoid(integrand, freqs))


def compute_5pt_sh_series(B_nT, dt, B0_nT, n_m3, Tperp_eV, Vsw_ms, vA_ms, theta_VB_rad,
                          c1=0.75, c2=0.34, mapping="CB", lags_samp=None):
    """
    Scale-dependent intermittent Stochastic Heating Q_SH(t) [W/m^3] following
    Bowen et al. (2025, arXiv:2509.20654 Eqs. 1-4 & 7-11) using 5-point increments.
    Returns:
      Q_sh_t   : time series of instantaneous Q_SH(t) [W/m^3] (same length as B_nT)
      Q_sh_rms : scalar non-intermittent Q_SH^RMS [W/m^3]
      dQ_spec  : (n_lags,) differential heating spectrum vs frequency f = 1/(2*tau)
      freqs_sh : (n_lags,) frequencies [Hz]
    """
    N = B_nT.shape[0]
    B0_T = B0_nT * 1e-9
    Omega_p = QP * B0_T / MP
    vth_perp = np.sqrt(2.0 * Tperp_eV * EV / MP)
    rho_th = vth_perp / Omega_p

    if lags_samp is None:
        # 20 log-spaced lags from 2 samples (~6.8 ms, f~73 Hz) to 1024 samples (~3.5 s, f~0.14 Hz)
        lags_samp = np.unique(np.round(np.geomspace(2, 1024, 20)).astype(int))

    freqs = 1.0 / (2.0 * lags_samp * dt)
    # Sort by increasing v_perp (i.e., decreasing frequency / increasing lag)
    order = np.argsort(lags_samp)
    lags_samp = lags_samp[order]
    freqs = freqs[order]
    n_lags = len(lags_samp)

    du_t_mat = np.zeros((n_lags, N), dtype=np.float64)
    vperp_grid = np.zeros(n_lags, dtype=np.float64)
    du_rms_arr = np.zeros(n_lags, dtype=np.float64)

    sin_th = max(np.sin(theta_VB_rad), 0.05)
    cos_th = abs(np.cos(theta_VB_rad))

    for m, L in enumerate(lags_samp):
        # 5-point increment: [B(t-2L) - 4B(t-L) + 6B(t) - 4B(t+L) + B(t+2L)] / sqrt(35)
        # Use centered slicing with zero-pad at edges (edges trimmed below)
        if 4 * L >= N:
            continue
        inc = (B_nT[:-4*L] - 4.0*B_nT[L:-3*L] + 6.0*B_nT[2*L:-2*L]
               - 4.0*B_nT[3*L:-L] + B_nT[4*L:]) / np.sqrt(35.0)
        dB_mag = np.linalg.norm(inc, axis=1)  # nT
        # Raw Alfvenic velocity amplitude [m/s]
        du_alf = (dB_mag / B0_nT) * vA_ms
        du_rms_raw = np.sqrt(np.mean(du_alf ** 2))
        f = freqs[m]
        # Doppler map f -> k_perp, v_perp = Omega_p / k_perp
        if mapping == "CB":
            vperp = (Omega_p / (2.0 * np.pi * f)) * (du_rms_raw * (1.0 + (Vsw_ms / vA_ms) * cos_th) + Vsw_ms * sin_th)
        elif mapping == "2D":
            vperp = (Omega_p / (2.0 * np.pi * f)) * (Vsw_ms * sin_th)
        elif mapping == "TH":
            vperp = (Omega_p / (2.0 * np.pi * f)) * Vsw_ms
        else:
            raise ValueError(mapping)
        kperp = Omega_p / max(vperp, 1.0)
        # KAW phase-speed conversion factor sqrt(1 + (k_perp * rho_th)^2)
        kaw_fac = np.sqrt(1.0 + (kperp * rho_th) ** 2)
        du_kaw = du_alf * kaw_fac
        du_t_mat[m, 2*L:-2*L] = du_kaw
        du_rms_arr[m] = np.sqrt(np.mean(du_kaw ** 2))
        vperp_grid[m] = vperp

    # Trim edges by max_edge = 2*max_lag? Better: evaluate cleanly over interior mask
    # For Maxwellian reduced VDF F(v_perp) = (n / (pi v_th^2)) exp(-v_perp^2 / v_th^2):
    #   Q_SH = -2*pi*m_p * int_0^inf v_perp^2 * (D_E / v_perp^2) * (dF/dv_perp) dv_perp
    #        = 4 * m_p * n / v_th^4 * int_0^inf D_E(v_perp) * v_perp * exp(-v_perp^2/v_th^2) dv_perp
    # Check: if D_E = const * v_perp^2 -> int 4 m n / v_th^4 * v^3 e^{-v^2/v_th^2} dv = 2 m n * const (exact!)
    # Enforce monotonicity in vperp_grid for trapezoid integration
    valid = vperp_grid > 0
    vp = vperp_grid[valid]
    idx_sort = np.argsort(vp)
    vp = vp[idx_sort]
    du_mat = du_t_mat[valid][idx_sort]
    du_rms = du_rms_arr[valid][idx_sort]
    f_sorted = freqs[valid][idx_sort]

    # Integration weights in v_perp (trapezoidal)
    dvp = np.zeros_like(vp)
    if len(vp) >= 2:
        dvp[0] = 0.5 * (vp[1] - vp[0])
        dvp[-1] = 0.5 * (vp[-1] - vp[-2])
        dvp[1:-1] = 0.5 * (vp[2:] - vp[:-2])

    # Reduced Maxwellian weight W(v_perp) = 4 * m_p * n / v_th^4 * v_perp * exp(-v_perp^2/v_th^2) * dv_perp
    # Wait: restrict lower v_perp >= 0.3 * v_th_perp? Bowen 2025 integrates over all v_perp and notes <v_th contributes negligibly
    W_vp = (4.0 * MP * n_m3 / (vth_perp ** 4)) * vp * np.exp(- (vp / vth_perp) ** 2) * dvp

    # Sample-by-sample Q_SH(t)
    # D_E(t, v_p) = c1 * v_p * du^3 * Omega_p * exp(-c2 * v_p / du)
    Q_sh_t = np.zeros(N, dtype=np.float64)
    dQ_spec = np.zeros(len(vp), dtype=np.float64)
    for j in range(len(vp)):
        du = du_mat[j]
        eps_u = du / vp[j]
        # Avoid division by zero and overflow
        mask_pos = eps_u > 1e-4
        DE_t = np.zeros(N, dtype=np.float64)
        DE_t[mask_pos] = c1 * vp[j] * (du[mask_pos] ** 3) * Omega_p * np.exp(-c2 / eps_u[mask_pos])
        contrib = W_vp[j] * DE_t
        Q_sh_t += contrib
        dQ_spec[j] = np.mean(contrib)

    # Non-intermittent RMS Q_SH^RMS
    eps_rms = du_rms / np.maximum(vp, 1.0)
    DE_rms = np.where(eps_rms > 1e-4, c1 * vp * (du_rms ** 3) * Omega_p * np.exp(-c2 / np.maximum(eps_rms, 1e-4)), 0.0)
    Q_sh_rms = float(np.sum(W_vp * DE_rms))

    return Q_sh_t, Q_sh_rms, dQ_spec, f_sorted


def structure_func_curvature(B_perp_1d, dt, f_min=15.0, f_max=55.0):
    """
    Compute sub-ion structure function scaling exponents zeta(p) for p=1..4
    and curvature Gamma_zeta = mean(|zeta''| / (1 + zeta'^2)^{3/2}) (Bowen 2024 Eq. 8).
    """
    lags = np.unique(np.round(1.0 / (2.0 * dt * np.geomspace(f_min, f_max, 8))).astype(int))
    lags = lags[lags >= 1]
    if len(lags) < 4:
        return np.nan, np.nan
    taus = lags * dt
    ps = np.array([1.0, 2.0, 3.0, 4.0])
    zeta = np.zeros(len(ps))
    log_tau = np.log(taus)
    S = np.zeros((len(ps), len(lags)))
    for j, L in enumerate(lags):
        inc = np.abs(B_perp_1d[L:] - B_perp_1d[:-L])
        for ip, p in enumerate(ps):
            S[ip, j] = np.mean(inc ** p)
    for ip in range(len(ps)):
        if np.all(S[ip] > 0):
            zeta[ip], _ = np.polyfit(log_tau, np.log(S[ip]), 1)
        else:
            return np.nan, np.nan
    # Second derivative zeta'' on p=1,2,3,4
    dz = np.gradient(zeta, ps)
    d2z = np.gradient(dz, ps)
    gamma = float(np.mean(np.abs(d2z) / ((1.0 + dz ** 2) ** 1.5)))
    # Also kurtosis at lag ~ 0.017 s (~30 Hz)
    L_sub = max(1, int(round(0.017 / dt)))
    inc_s = B_perp_1d[L_sub:] - B_perp_1d[:-L_sub]
    kurt = float(np.mean(inc_s ** 4) / (np.mean(inc_s ** 2) ** 2 + 1e-30))
    return gamma, kurt


def block_bootstrap_ci(vals, block_ids, stat_fn=np.nanmedian, n_boot=500, seed=42):
    """Cluster/block bootstrap 95% CI preserving temporal autocorrelation across 10-min blocks."""
    vals = np.asarray(vals, dtype=np.float64)
    bids = np.asarray(block_ids)
    fin = np.isfinite(vals)
    vals = vals[fin]
    bids = bids[fin]
    if len(vals) < 10:
        return np.nan, np.nan, np.nan
    ub = np.unique(bids)
    if len(ub) < 3:
        m = float(stat_fn(vals))
        return m, np.nan, np.nan
    groups = [vals[bids == b] for b in ub]
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, dtype=np.float64)
    nb = len(groups)
    for i in range(n_boot):
        pick = rng.integers(0, nb, size=nb)
        sample = np.concatenate([groups[k] for k in pick])
        boots[i] = stat_fn(sample)
    pt = float(stat_fn(vals))
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    return pt, float(lo), float(hi)


def process_block(mag_path, spi_day, win_sec=224.0, pvi_thetas=(2.0, 3.0, 4.0, 6.0),
                  do_sensitivity=False):
    """Process one 6-hour 293 Sa/s mag_rtn block paired with SPAN-i moments."""
    cm = cdflib.CDF(mag_path)
    ep_m = cm.varget("epoch_mag_RTN").astype(np.int64) * 1e-9
    B_m  = cm.varget("psp_fld_l2_mag_RTN").astype(np.float64)  # (N, 3) nT

    # Check quality flags if present & finite mask
    fin_B = np.all(np.isfinite(B_m), axis=1)
    if np.mean(fin_B) < 0.9:
        B_m = B_m[fin_B]
        ep_m = ep_m[fin_B]
    dt_m = float(np.median(np.diff(ep_m[:20000])))
    if not (0.001 < dt_m < 0.02):
        print(f"  Skipping {mag_path}: unexpected dt_m={dt_m}")
        return [], [], {}

    # Compute block-wide 6-hour PVI at tau_in = 3.5 s and tau_sub = 0.017 s (5 samples)
    L_in = max(1, int(round(3.5 / dt_m)))
    L_sub = max(1, int(round(0.017 / dt_m)))
    dB_in = np.linalg.norm(B_m[L_in:] - B_m[:-L_in], axis=1)
    rms_in_6h = np.sqrt(np.mean(dB_in ** 2))
    pvi_in_6h = np.zeros(len(ep_m), dtype=np.float64)
    pvi_in_6h[:-L_in] = dB_in / (rms_in_6h + 1e-12)

    # Also compute 1-hr local-window PVI for window-length sensitivity!
    n_1hr = int(round(3600.0 / dt_m))
    pvi_in_1h = np.zeros(len(ep_m), dtype=np.float64)
    for i0 in range(0, len(ep_m) - L_in, n_1hr):
        i1 = min(i0 + n_1hr, len(ep_m) - L_in)
        if i1 - i0 < 1000:
            continue
        r1 = np.sqrt(np.mean(dB_in[i0:i1] ** 2))
        pvi_in_1h[i0:i1] = dB_in[i0:i1] / (r1 + 1e-12)

    # Magnetic compressibility of increments |d|B|| / |dB| at tau_in = 3.5 s
    Bmag_m = np.linalg.norm(B_m, axis=1)
    comp_in = np.zeros(len(ep_m), dtype=np.float64)
    comp_in[:-L_in] = np.abs(Bmag_m[L_in:] - Bmag_m[:-L_in]) / np.maximum(dB_in, 1e-6)

    # Slice SPI data overlapping this 6-hr block
    t0_blk, t1_blk = ep_m[0], ep_m[-1]
    t_spi = spi_day["t"]
    ms = (t_spi >= t0_blk) & (t_spi <= t1_blk)
    if np.sum(ms & spi_day["good"]) < 300:
        return [], [], {}

    # Compute PVI on SPI cadence (3.5s) and BOXCAR-AVERAGE high-cadence B_m over each SPI cadence window!
    t_spi_blk = t_spi[ms]
    dt_spi_cad = float(np.median(np.diff(t_spi_blk))) if len(t_spi_blk) > 5 else 3.5
    half_cad = 0.5 * min(max(dt_spi_cad, 1.0), 7.0)
    idx_spi_in_m = np.clip(np.searchsorted(ep_m, t_spi_blk), 0, len(ep_m) - 1)
    pvi_spi_6h = pvi_in_6h[idx_spi_in_m]
    pvi_spi_1h = pvi_in_1h[idx_spi_in_m]
    comp_spi   = comp_in[idx_spi_in_m]

    # Exact O(N) cumulative-sum boxcar average of B_m over [t_k - half_cad, t_k + half_cad]
    csum_B = np.vstack([np.zeros((1, 3), dtype=np.float64), np.cumsum(B_m, axis=0)])
    i_lo = np.clip(np.searchsorted(ep_m, t_spi_blk - half_cad, side="left"), 0, len(ep_m))
    i_hi = np.clip(np.searchsorted(ep_m, t_spi_blk + half_cad, side="right"), 0, len(ep_m))
    cnt_b = np.maximum(i_hi - i_lo, 1)
    B_spi_rtn = (csum_B[i_hi] - csum_B[i_lo]) / cnt_b[:, None]
    # Fallback to point sample if window had 0 MAG points
    zero_m = (i_hi <= i_lo)
    if np.any(zero_m):
        B_spi_rtn[zero_m] = B_m[idx_spi_in_m[zero_m]]
    Bmag_spi = np.linalg.norm(B_spi_rtn, axis=1)

    # Pre-allocate interval rows and epoch records
    interval_rows = []
    N_spi_blk = int(np.sum(ms))
    P_lh_spi_blk   = np.full(N_spi_blk, np.nan)
    P_lh90_spi_blk = np.full(N_spi_blk, np.nan)
    P_tot_spi_blk  = np.full(N_spi_blk, np.nan)
    f_lh_spi_blk   = np.full(N_spi_blk, np.nan)
    Q_icw_spi_blk  = np.full(N_spi_blk, np.nan)
    f_icw_spi_blk  = np.full(N_spi_blk, np.nan)
    regime_spi_blk = np.full(N_spi_blk, -1, dtype=int)

    # Step through non-overlapping sub-intervals of length win_sec
    n_win = int(round(win_sec / dt_m))
    cwt_freqs = np.geomspace(0.25, 60.0, 36)
    blk_name = os.path.basename(mag_path).split("_")[-2]

    spi_idx_global = np.where(ms)[0]
    good_spi_blk = spi_day["good"][ms]

    n_intervals = len(ep_m) // n_win
    for iw in range(n_intervals):
        i0 = iw * n_win
        i1 = i0 + n_win
        tw0, tw1 = ep_m[i0], ep_m[i1 - 1]
        if (tw1 - tw0) > 1.15 * win_sec:  # reject data gaps
            continue
        mw = (t_spi_blk >= tw0) & (t_spi_blk < tw1)
        mw_g = mw & good_spi_blk
        if np.sum(mw_g) < max(15, int(0.35 * win_sec / 3.5)):
            continue

        gi = spi_idx_global[mw_g]
        dens_w = float(np.median(spi_day["dens"][gi])) * 1e6  # m^-3
        temp_w = float(np.median(spi_day["temp"][gi]))        # eV
        Tpar_w = float(np.median(spi_day["Tpar"][gi]))        # eV
        Tperp_w = float(np.median(spi_day["Tperp"][gi]))      # eV
        r_rs_w = float(np.median(spi_day["r_rs"][gi]))

        Bw = B_m[i0:i1]  # (n_win, 3) nT
        B0_vec = np.mean(Bw, axis=0)
        B0_nT = float(np.linalg.norm(B0_vec))
        B0_T = B0_nT * 1e-9
        if B0_nT < 5.0:
            continue
        bhat = B0_vec / B0_nT
        s_BR = 1.0 if B0_vec[0] >= 0.0 else -1.0

        # Solar wind speed in inertial & spacecraft frame
        V_rtn_w = np.median(spi_day["vel_rtn"][gi], axis=0) * 1e3  # m/s
        Vsw_ms = float(np.linalg.norm(V_rtn_w))
        V_sc_w = np.median(spi_day["vel_sc"][gi], axis=0) * 1e3
        Vsc_ms = float(np.linalg.norm(V_sc_w))
        if Vsw_ms < 50e3 or Vsc_ms < 50e3:
            continue

        vA_ms = B0_T / np.sqrt(MU0 * dens_w * MP)
        MA_w = Vsw_ms / vA_ms
        beta_p = (2.0 * MU0 * dens_w * temp_w * EV) / (B0_T ** 2)
        Omega_p = QP * B0_T / MP
        di_m = vA_ms / Omega_p
        vth_perp = np.sqrt(2.0 * Tperp_w * EV / MP)
        rho_i_m = vth_perp / Omega_p

        # Angle theta_VB between mean B and V_sw (RTN)
        cos_th = abs(np.dot(bhat, V_rtn_w) / Vsw_ms)
        theta_VB = float(np.arccos(np.clip(cos_th, 0.0, 1.0)))
        theta_VB_deg = float(np.degrees(theta_VB))

        # Ion-scale spacecraft frequencies (standard & modified Taylor)
        f_di = Vsw_ms / (2.0 * np.pi * di_m)
        f_rhoi = Vsw_ms / (2.0 * np.pi * rho_i_m)

        # Normalized cross helicity sigma_c and residual energy sigma_r from RTN V and B on SPI cadence!
        V_arr = spi_day["vel_rtn"][gi] * 1e3  # m/s
        B_arr_alf = (B_spi_rtn[mw_g] * 1e-9) / np.sqrt(MU0 * dens_w * MP)  # m/s
        dv = V_arr - np.mean(V_arr, axis=0)
        db = B_arr_alf - np.mean(B_arr_alf, axis=0)
        ev2 = float(np.mean(np.sum(dv ** 2, axis=1)))
        eb2 = float(np.mean(np.sum(db ** 2, axis=1)))
        sc = float(2.0 * np.mean(np.sum(dv * db, axis=1)) / (ev2 + eb2 + 1e-12))
        sr = float((ev2 - eb2) / (ev2 + eb2 + 1e-12))
        abs_sc = abs(sc)

        # Classify wind regime:
        # 1: Sub-Alfvenic imbalanced (M_A < 1.0, |sigma_c| >= 0.6)
        # 2: Super-Alfvenic imbalanced (M_A >= 1.0, |sigma_c| >= 0.6)
        # 3: Low-cross-helicity (|sigma_c| < 0.45)
        # 0: Intermediate / transitional (0.45 <= |sigma_c| < 0.6)
        if MA_w < 1.0 and abs_sc >= 0.6:
            regime = 1
        elif MA_w >= 1.0 and abs_sc >= 0.6:
            regime = 2
        elif abs_sc < 0.45:
            regime = 3
        else:
            regime = 0
        regime_spi_blk[mw] = regime

        # Right-handed mean-field-aligned basis (e_perp1, e_perp2, e_par = bhat)
        ref = np.array([1.0, 0.0, 0.0]) if abs(bhat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(bhat, ref); e1 /= np.linalg.norm(e1)
        e2 = np.cross(bhat, e1);  e2 /= np.linalg.norm(e2)
        B_p1 = Bw @ e1
        B_p2 = Bw @ e2
        B_pa = Bw @ bhat

        # 6th-order Morlet CWT on B_p1, B_p2, B_pa (downsample 2x -> 146.5 Sa/s, Nyq=73 Hz, exact for f<=60Hz!)
        B_p1_d = B_p1[::2]; B_p2_d = B_p2[::2]; B_pa_d = B_pa[::2]
        dt_d = 2.0 * dt_m
        W1 = morlet_cwt_fft(B_p1_d, dt_d, cwt_freqs)
        W2 = morlet_cwt_fft(B_p2_d, dt_d, cwt_freqs)
        Wp = morlet_cwt_fft(B_pa_d, dt_d, cwt_freqs)

        # One-sided wavelet PSD [nT^2/Hz]
        P1 = 2.0 * dt_d * (W1.real**2 + W1.imag**2)
        P2 = 2.0 * dt_d * (W2.real**2 + W2.imag**2)
        Pp = 2.0 * dt_d * (Wp.real**2 + Wp.imag**2)
        Pperp = P1 + P2
        Ptot = Pperp + Pp

        # Reduced magnetic helicity sigma_B(f, t) in [-1, 1]
        # Positive sigma_B = -2 Im(W1 W2*) / (|W1|^2 + |W2|^2)
        cross_im = W1.real * (-W2.imag) + W1.imag * W2.real  # Im(W1 * W2*)
        sigma_B = -2.0 * cross_im / (Pperp / (2.0 * dt_d) + 1e-30)

        # Ion-scale band: f in [0.2*f_di, min(3.0*f_di, 25 Hz)]
        f_lo = max(0.3, 0.2 * f_di)
        f_hi = min(25.0, 3.0 * f_di)
        band_ion = (cwt_freqs >= f_lo) & (cwt_freqs <= f_hi)
        if np.sum(band_ion) < 3:
            band_ion = (cwt_freqs >= 0.5) & (cwt_freqs <= 15.0)

        # Strictly signed circularly polarized ion-scale wave power:
        # Because (e1, e2, bhat) is right-handed around +B0, a physical outward LH-ICW has sigma_B > 0
        # regardless of sign(B_R)! Separate strictly LH (>+0.7 and stricter >+0.9) vs RH (<-0.7).
        mask_lh70 = (sigma_B > 0.7)
        mask_lh90 = (sigma_B > 0.9)
        mask_rh70 = (sigma_B < -0.7)
        mask_cp_any = (np.abs(sigma_B) > 0.7)

        P_ion_tot  = np.mean(Pperp[band_ion, :], axis=1)
        P_ion_lh70 = np.mean(Pperp[band_ion, :] * mask_lh70[band_ion, :], axis=1)
        P_ion_lh90 = np.mean(Pperp[band_ion, :] * mask_lh90[band_ion, :], axis=1)
        P_ion_rh70 = np.mean(Pperp[band_ion, :] * mask_rh70[band_ion, :], axis=1)
        P_ion_any  = np.mean(Pperp[band_ion, :] * mask_cp_any[band_ion, :], axis=1)

        E_ion_tot  = float(np.trapezoid(P_ion_tot,  cwt_freqs[band_ion]))
        E_ion_lh70 = float(np.trapezoid(P_ion_lh70, cwt_freqs[band_ion]))
        E_ion_lh90 = float(np.trapezoid(P_ion_lh90, cwt_freqs[band_ion]))
        E_ion_rh70 = float(np.trapezoid(P_ion_rh70, cwt_freqs[band_ion]))
        E_ion_any  = float(np.trapezoid(P_ion_any,  cwt_freqs[band_ion]))

        f_icw_any  = E_ion_any  / (E_ion_tot + 1e-30)
        f_icw_lh70 = E_ion_lh70 / (E_ion_tot + 1e-30)
        f_icw_lh90 = E_ion_lh90 / (E_ion_tot + 1e-30)
        f_icw_rh70 = E_ion_rh70 / (E_ion_tot + 1e-30)
        # Signed helicity asymmetry in +B0 frame (NO spurious * s_BR flip!):
        # +1 = 100% LH (ion-resonant), -1 = 100% RH (whistler/opposite)
        H_asym_raw = (E_ion_lh70 - E_ion_rh70) / (E_ion_any + 1e-30)
        # Peak circular polarization ratios: unsigned (any) and strictly LH (>+0.7 & >+0.9)
        max_cp_ratio   = float(np.max(P_ion_any  / (P_ion_tot + 1e-30)))
        max_lh70_ratio = float(np.max(P_ion_lh70 / (P_ion_tot + 1e-30)))
        max_lh90_ratio = float(np.max(P_ion_lh90 / (P_ion_tot + 1e-30)))

        # Sub-ion KAW magnetic compressibility C_par = P_par / P_tot in [2*f_di, min(6*f_di, 50Hz)]
        band_sub = (cwt_freqs >= min(2.0 * f_di, 20.0)) & (cwt_freqs <= min(6.0 * f_di, 55.0))
        if np.sum(band_sub) >= 2:
            C_par_sub = float(np.mean(Pp[band_sub, :]) / (np.mean(Ptot[band_sub, :]) + 1e-30))
        else:
            C_par_sub = np.nan
        C_par_kaw_th = beta_p / (1.0 + 2.0 * beta_p)  # linear KAW prediction for Te ~ Ti

        # Transition-range drop E_TK = E(min(6*f_di, 45Hz)) / E(0.35*f_di)
        Ptot_f = np.mean(Ptot, axis=1)
        idx_c = int(np.argmin(np.abs(cwt_freqs - max(0.35 * f_di, 0.5))))
        idx_k = int(np.argmin(np.abs(cwt_freqs - min(6.0 * f_di, 45.0))))
        E_TK = float(Ptot_f[idx_k] / (Ptot_f[idx_c] + 1e-30))

        # Instantaneous ion-scale power time series: broadband P_tot_ion(t), strictly LH (>0.7 & >0.9), and fractional f_LH(t)
        P_tot_f_t  = Pperp[band_ion, :]
        P_lh70_f_t = Pperp[band_ion, :] * mask_lh70[band_ion, :]
        P_lh90_f_t = Pperp[band_ion, :] * mask_lh90[band_ion, :]
        P_tot_ion_t = np.trapezoid(P_tot_f_t,  cwt_freqs[band_ion], axis=0)
        P_lh70_t    = np.trapezoid(P_lh70_f_t, cwt_freqs[band_ion], axis=0)
        P_lh90_t    = np.trapezoid(P_lh90_f_t, cwt_freqs[band_ion], axis=0)
        f_lh70_t    = P_lh70_t / (P_tot_ion_t + 1e-30)

        # Multi-scale PVI inside this sub-interval
        pvi_in_w = pvi_in_6h[i0:i1]
        L_tr = max(2, min(n_win // 20, int(round(1.0 / (2.0 * max(f_di, 0.5) * dt_m)))))
        dB_tr = np.linalg.norm(Bw[L_tr:] - Bw[:-L_tr], axis=1)
        pvi_tr_w = np.zeros(n_win, dtype=np.float64)
        pvi_tr_w[:-L_tr] = dB_tr / (np.sqrt(np.mean(dB_tr ** 2)) + 1e-12)

        dB_sub = np.linalg.norm(Bw[L_sub:] - Bw[:-L_sub], axis=1)
        pvi_sub_w = np.zeros(n_win, dtype=np.float64)
        pvi_sub_w[:-L_sub] = dB_sub / (np.sqrt(np.mean(dB_sub ** 2)) + 1e-12)

        # Sub-ion intermittency: structure-function curvature Gamma_zeta & kurtosis kappa (Bowen 2024!)
        gamma_zeta, kurt_sub = structure_func_curvature(B_p1, dt_m, f_min=15.0, f_max=50.0)
        kurt_tr = float(np.mean(dB_tr ** 4) / (np.mean(dB_tr ** 2) ** 2 + 1e-30))

        # Co-location separated cleanly into broadband P_tot jump vs strictly-LH P_LH jump vs polarization FRACTION f_LH!
        pvi_tr_d = pvi_tr_w[::2][:len(P_lh70_t)]
        pvi_in_d = pvi_in_w[::2][:len(P_lh70_t)]
        m_hi_tr = pvi_tr_d > 3.0; m_lo_tr = pvi_tr_d <= 2.0
        if np.sum(m_hi_tr) > 10 and np.sum(m_lo_tr) > 100:
            Ptot_coloc_tr = float(np.mean(P_tot_ion_t[m_hi_tr]) / (np.mean(P_tot_ion_t[m_lo_tr]) + 1e-30))
            PLH_coloc_tr  = float(np.mean(P_lh70_t[m_hi_tr])    / (np.mean(P_lh70_t[m_lo_tr])    + 1e-30))
            PLH90_coloc_tr= float(np.mean(P_lh90_t[m_hi_tr])    / (np.mean(P_lh90_t[m_lo_tr])    + 1e-30))
            fLH_coloc_tr  = float(np.mean(f_lh70_t[m_hi_tr])    / (np.mean(f_lh70_t[m_lo_tr])    + 1e-30))
        else:
            Ptot_coloc_tr = PLH_coloc_tr = PLH90_coloc_tr = fLH_coloc_tr = np.nan
        m_hi_in = pvi_in_d > 3.0; m_lo_in = pvi_in_d <= 2.0
        if np.sum(m_hi_in) > 10 and np.sum(m_lo_in) > 100:
            Ptot_coloc_in = float(np.mean(P_tot_ion_t[m_hi_in]) / (np.mean(P_tot_ion_t[m_lo_in]) + 1e-30))
            PLH_coloc_in  = float(np.mean(P_lh70_t[m_hi_in])    / (np.mean(P_lh70_t[m_lo_in])    + 1e-30))
            fLH_coloc_in  = float(np.mean(f_lh70_t[m_hi_in])    / (np.mean(f_lh70_t[m_lo_in])    + 1e-30))
        else:
            Ptot_coloc_in = PLH_coloc_in = fLH_coloc_in = np.nan

        # === ENERGY BUDGET TERM 1: Intermittent Scale-Dependent Stochastic Heating Q_SH(t) ===
        Q_sh_t, Q_sh_rms, _, _ = compute_5pt_sh_series(
            Bw, dt_m, B0_nT, dens_w, Tperp_w, Vsw_ms, vA_ms, theta_VB,
            c1=0.75, c2=0.34, mapping="CB")
        # Trim edge margin (2*1024 samples = 7s) for clean stats
        pad = min(2048, n_win // 10)
        q_int = Q_sh_t[pad:-pad]
        Q_sh_mean = float(np.mean(q_int))
        Q_sh_enh = Q_sh_mean / (Q_sh_rms + 1e-30)

        # Partition Q_SH by PVI(tau_tr) and PVI(tau_in) across thresholds theta = 2, 3, 4, 6!
        pvi_tr_int = pvi_tr_w[pad:-pad]
        pvi_in_int = pvi_in_w[pad:-pad]
        q_sum = float(np.sum(q_int)) + 1e-40
        fQ_tr = {}; fV_tr = {}; fQ_in = {}; fV_in = {}
        for th in pvi_thetas:
            mt = pvi_tr_int > th
            fV_tr[th] = float(np.mean(mt))
            fQ_tr[th] = float(np.sum(q_int[mt]) / q_sum)
            mi = pvi_in_int > th
            fV_in[th] = float(np.mean(mi))
            fQ_in[th] = float(np.sum(q_int[mi]) / q_sum)

        # Optional mapping/constant sensitivity check (2D, TH, Johnston 2025 c1=2.09, c2=0.13)
        Q_sh_2D = np.nan; Q_sh_TH = np.nan; Q_sh_J25 = np.nan; fQ_tr3_J25 = np.nan
        if do_sensitivity and (iw % 4 == 0):
            qt2, _, _, _ = compute_5pt_sh_series(Bw, dt_m, B0_nT, dens_w, Tperp_w, Vsw_ms, vA_ms, theta_VB, c1=0.75, c2=0.34, mapping="2D")
            qtT, _, _, _ = compute_5pt_sh_series(Bw, dt_m, B0_nT, dens_w, Tperp_w, Vsw_ms, vA_ms, theta_VB, c1=0.75, c2=0.34, mapping="TH")
            qtJ, _, _, _ = compute_5pt_sh_series(Bw, dt_m, B0_nT, dens_w, Tperp_w, Vsw_ms, vA_ms, theta_VB, c1=2.09, c2=0.13, mapping="CB")
            Q_sh_2D = float(np.mean(qt2[pad:-pad]))
            Q_sh_TH = float(np.mean(qtT[pad:-pad]))
            qJ_i = qtJ[pad:-pad]
            Q_sh_J25 = float(np.mean(qJ_i))
            fQ_tr3_J25 = float(np.sum(qJ_i[pvi_tr_int > 3.0]) / (np.sum(qJ_i) + 1e-40))

        # === ENERGY BUDGET TERM 2: Signed Resonant Q_ICW (STRICTLY LH sigma_B > +0.7 AND stricter > +0.9!) ===
        Vpar_sc = Vsw_ms * np.cos(theta_VB)
        Q_icw_bulk    = compute_Q_icw_signed(P_ion_lh70 * 1e-18, cwt_freqs[band_ion],
                                             Omega_p, vA_ms, Vpar_sc, Tperp_w, Tpar_w)
        Q_icw_bulk_90 = compute_Q_icw_signed(P_ion_lh90 * 1e-18, cwt_freqs[band_ion],
                                             Omega_p, vA_ms, Vpar_sc, Tperp_w, Tpar_w)

        # Sample-by-sample strictly-LH Q_ICW at SPAN-i cadence (+-1.75 s wavelet window)
        t_d = ep_m[i0:i1:2][:len(P_lh70_t)]
        q_icw_in_list = []; q_icw_out_list = []
        mw_idx = np.where(mw)[0]
        for loc_k in mw_idx:
            t_k = t_spi_blk[loc_k]
            j_c = int(np.searchsorted(t_d, t_k))
            j0 = max(0, j_c - 256); j1 = min(len(t_d), j_c + 256)
            if j1 <= j0:
                continue
            P_loc_lh  = np.mean(P_lh70_f_t[:, j0:j1], axis=1)
            P_loc_90  = np.mean(P_lh90_f_t[:, j0:j1], axis=1)
            P_loc_tot = np.mean(P_tot_f_t[:, j0:j1], axis=1)
            el_lh  = float(np.trapezoid(P_loc_lh,  cwt_freqs[band_ion]))
            el_90  = float(np.trapezoid(P_loc_90,  cwt_freqs[band_ion]))
            el_tot = float(np.trapezoid(P_loc_tot, cwt_freqs[band_ion]))
            P_lh_spi_blk[loc_k]   = el_lh
            P_lh90_spi_blk[loc_k] = el_90
            P_tot_spi_blk[loc_k]  = el_tot
            f_lh_spi_blk[loc_k]   = el_lh / (el_tot + 1e-30)
            f_icw_spi_blk[loc_k]  = f_icw_lh70
            if good_spi_blk[loc_k]:
                g_k = spi_idx_global[loc_k]
                Bk_T = max(Bmag_spi[loc_k], 1.0) * 1e-9
                nk_m3 = spi_day["dens"][g_k] * 1e6
                Om_k = QP * Bk_T / MP
                vA_k = Bk_T / np.sqrt(MU0 * nk_m3 * MP)
                qk = compute_Q_icw_signed(P_loc_lh * 1e-18, cwt_freqs[band_ion],
                                          Om_k, vA_k, Vpar_sc, spi_day["Tperp"][g_k], spi_day["Tpar"][g_k])
                Q_icw_spi_blk[loc_k] = qk
                if pvi_spi_6h[loc_k] > 3.0:
                    q_icw_in_list.append(qk)
                elif pvi_spi_6h[loc_k] <= 2.0:
                    q_icw_out_list.append(qk)

        Q_icw_in_pvi  = float(np.mean(q_icw_in_list)) if len(q_icw_in_list) >= 1 else np.nan
        Q_icw_out_pvi = float(np.mean(q_icw_out_list)) if len(q_icw_out_list) >= 5 else np.nan

        # === ENERGY BUDGET TERM 3: Gap-Free Boxcar-Averaged Signed vs Unsigned LET (tau_nom = 28 s) ===
        t_g = t_spi_blk[mw_g]
        dt_s = float(np.median(np.diff(t_g))) if len(t_g) > 5 else 3.5
        if 1.0 < dt_s < 8.0 and len(t_g) >= 20:
            zp = V_arr - s_BR * B_arr_alf
            zm = V_arr + s_BR * B_arr_alf
            vhat = V_rtn_w / Vsw_ms
            rho_w = dens_w * MP
            pvi_g = pvi_spi_6h[mw_g]
            tau_nom = 28.0
            L_let = max(1, int(round(tau_nom / dt_s)))
            if L_let < len(zp) - 5:
                actual_tau = t_g[L_let:] - t_g[:-L_let]
                # Strict gap rejection: retain ONLY pairs within +-25% of nominal lag 28 s!
                ok_lag = np.abs(actual_tau - tau_nom) <= 0.25 * tau_nom
                if np.sum(ok_lag) >= 8:
                    dzp = (zp[L_let:] - zp[:-L_let])[ok_lag]
                    dzm = (zm[L_let:] - zm[:-L_let])[ok_lag]
                    tau_ok = actual_tau[ok_lag]
                    eps_let_arr = (3.0 / 8.0) * (rho_w / (Vsw_ms * tau_ok)) * (
                        (dzm @ vhat) * np.sum(dzp ** 2, axis=1) + (dzp @ vhat) * np.sum(dzm ** 2, axis=1)
                    )
                    eps_let_signed = float(np.mean(eps_let_arr))
                    eps_let_abs    = float(np.mean(np.abs(eps_let_arr)))
                    pvi_pair = np.maximum(pvi_g[L_let:], pvi_g[:-L_let])[ok_lag]
                    m_in_let = pvi_pair > 3.0
                    eps_let_in_s  = float(np.sum(eps_let_arr[m_in_let]) / len(eps_let_arr))
                    eps_let_in_a  = float(np.sum(np.abs(eps_let_arr[m_in_let])) / len(eps_let_arr))
                    eps_let_in_mean_s  = float(np.mean(eps_let_arr[m_in_let])) if np.sum(m_in_let) >= 1 else np.nan
                    eps_let_in_mean_a  = float(np.mean(np.abs(eps_let_arr[m_in_let]))) if np.sum(m_in_let) >= 1 else np.nan
                    eps_let_out_mean_s = float(np.mean(eps_let_arr[~m_in_let])) if np.sum(~m_in_let) >= 5 else np.nan
                    eps_let_out_mean_a = float(np.mean(np.abs(eps_let_arr[~m_in_let]))) if np.sum(~m_in_let) >= 5 else np.nan
                else:
                    eps_let_signed = eps_let_abs = eps_let_in_s = eps_let_in_a = np.nan
                    eps_let_in_mean_s = eps_let_in_mean_a = eps_let_out_mean_s = eps_let_out_mean_a = np.nan
            else:
                eps_let_signed = eps_let_abs = eps_let_in_s = eps_let_in_a = np.nan
                eps_let_in_mean_s = eps_let_in_mean_a = eps_let_out_mean_s = eps_let_out_mean_a = np.nan
        else:
            eps_let_signed = eps_let_abs = eps_let_in_s = eps_let_in_a = np.nan
            eps_let_in_mean_s = eps_let_in_mean_a = eps_let_out_mean_s = eps_let_out_mean_a = np.nan

        row = {
            "block": blk_name, "iw": iw, "t_mid": 0.5*(tw0 + tw1),
            "block10m": f"{blk_name}_{int((0.5*(tw0+tw1) - t0_blk)//600)}",
            "r_rs": r_rs_w, "Vsw_kms": Vsw_ms*1e-3, "B0_nT": B0_nT, "n_cm3": dens_w*1e-6,
            "vA_kms": vA_ms*1e-3, "MA": MA_w, "beta_p": beta_p,
            "Tperp_eV": Tperp_w, "Tpar_eV": Tpar_w, "aniso_p": Tperp_w/Tpar_w,
            "sigma_c": sc, "abs_sc": abs_sc, "sigma_r": sr, "theta_VB_deg": theta_VB_deg,
            "f_di": f_di, "f_rhoi": f_rhoi, "regime": regime,
            "f_icw": f_icw_any, "f_icw_lh70": f_icw_lh70, "f_icw_lh90": f_icw_lh90, "f_icw_rh70": f_icw_rh70,
            "max_cp_ratio": max_cp_ratio, "max_lh70_ratio": max_lh70_ratio, "max_lh90_ratio": max_lh90_ratio,
            "H_asym_raw": H_asym_raw,
            "C_par_sub": C_par_sub, "C_par_kaw_th": C_par_kaw_th, "E_TK": E_TK,
            "gamma_zeta": gamma_zeta, "kurt_sub": kurt_sub, "kurt_tr": kurt_tr,
            "f_pvi3_sub": float(np.mean(pvi_sub_w > 3.0)),
            "f_pvi3_tr": fV_tr[3.0], "f_pvi4_tr": fV_tr[4.0], "f_pvi6_tr": fV_tr[6.0],
            "f_pvi3_in": fV_in[3.0], "f_pvi4_in": fV_in[4.0], "f_pvi6_in": fV_in[6.0],
            "Ptot_coloc_tr": Ptot_coloc_tr, "PLH_coloc_tr": PLH_coloc_tr, "PLH90_coloc_tr": PLH90_coloc_tr,
            "fLH_coloc_tr": fLH_coloc_tr,
            "Ptot_coloc_in": Ptot_coloc_in, "PLH_coloc_in": PLH_coloc_in, "fLH_coloc_in": fLH_coloc_in,
            "Q_sh": Q_sh_mean, "Q_sh_rms": Q_sh_rms, "Q_sh_enh": Q_sh_enh,
            "fQ_sh_tr2": fQ_tr[2.0], "fQ_sh_tr3": fQ_tr[3.0], "fQ_sh_tr4": fQ_tr[4.0], "fQ_sh_tr6": fQ_tr[6.0],
            "fV_tr2": fV_tr[2.0],
            "fQ_sh_in2": fQ_in[2.0], "fQ_sh_in3": fQ_in[3.0], "fQ_sh_in4": fQ_in[4.0], "fQ_sh_in6": fQ_in[6.0],
            "Q_sh_2D": Q_sh_2D, "Q_sh_TH": Q_sh_TH, "Q_sh_J25": Q_sh_J25, "fQ_tr3_J25": fQ_tr3_J25,
            "Q_icw_bulk": Q_icw_bulk, "Q_icw_bulk_90": Q_icw_bulk_90,
            "Q_icw_in_pvi": Q_icw_in_pvi, "Q_icw_out_pvi": Q_icw_out_pvi,
            "eps_let_s": eps_let_signed, "eps_let_a": eps_let_abs,
            "eps_let_in_s": eps_let_in_s, "eps_let_in_a": eps_let_in_a,
            "eps_let_in_mean_s": eps_let_in_mean_s, "eps_let_in_mean_a": eps_let_in_mean_a,
            "eps_let_out_mean_s": eps_let_out_mean_s, "eps_let_out_mean_a": eps_let_out_mean_a,
        }
        interval_rows.append(row)

    # === SUPERPOSED EPOCH EXTRACTION (CGL Invariants, Entropy, Alphas, ICW co-location!) ===
    # Extract events at PVI(tau_in=3.5s, 6h) > 3.0 with local peak selection (min spacing 21 s)
    dt_spi_med = float(np.median(np.diff(t_spi_blk)))
    win_bg = max(20, int(round(350.0 / dt_spi_med)))  # +-350s = 700s background (Xi et al. 2026!)
    min_sep = max(3, int(round(21.0 / dt_spi_med)))
    lag_steps = np.arange(-12, 13)  # +-12 steps (~ +-42s at 3.5s cadence)

    # Precompute physical quantities on SPI block
    dens_b = np.where(good_spi_blk, spi_day["dens"][ms], np.nan)
    T_b    = np.where(good_spi_blk, spi_day["temp"][ms], np.nan)
    Tper_b = np.where(good_spi_blk, spi_day["Tperp"][ms], np.nan)
    Tpar_b = np.where(good_spi_blk, spi_day["Tpar"][ms], np.nan)
    B_b    = np.where(good_spi_blk, Bmag_spi, np.nan)
    # CGL double-adiabatic invariants & specific entropy proxy!
    mu_p_b   = Tper_b / B_b
    Jpar_p_b = Tpar_b * (B_b ** 2) / (dens_b ** 2)
    s_p_b    = np.log(T_b / (dens_b ** (2.0 / 3.0)))

    # Alphas
    aok_b  = good_spi_blk & spi_day["alpha_ok"][ms]
    Ta_b   = np.where(aok_b, spi_day["temp_a"][ms], np.nan)
    Tpera_b= np.where(aok_b, spi_day["Tperp_a"][ms], np.nan)
    na_b   = np.where(aok_b, spi_day["dens_a"][ms], np.nan)
    mu_a_b = Tpera_b / B_b
    s_a_b  = np.log(Ta_b / (na_b ** (2.0 / 3.0)))
    TaTp_b = Ta_b / T_b

    # Peak-finding for PVI > 3.0 events
    cand = np.where((pvi_spi_6h > 3.0) & good_spi_blk & (regime_spi_blk > 0))[0]
    events = []
    last_ev = -100000
    for idx_c in cand:
        if idx_c < win_bg or idx_c >= N_spi_blk - win_bg:
            continue
        if idx_c - last_ev < min_sep:
            continue
        # Local maximum within +-3 samples
        lo_m = max(0, idx_c - 3); hi_m = min(N_spi_blk, idx_c + 4)
        idx_pk = lo_m + int(np.argmax(pvi_spi_6h[lo_m:hi_m]))
        if not good_spi_blk[idx_pk] or idx_pk < win_bg or idx_pk >= N_spi_blk - win_bg:
            continue
        if idx_pk - last_ev < min_sep:
            continue
        last_ev = idx_pk

        # Background medians in [idx_pk - win_bg, idx_pk + win_bg]
        sl_bg = slice(idx_pk - win_bg, idx_pk + win_bg + 1)
        Tper0 = np.nanmedian(Tper_b[sl_bg])
        Tpar0 = np.nanmedian(Tpar_b[sl_bg])
        T0    = np.nanmedian(T_b[sl_bg])
        n0    = np.nanmedian(dens_b[sl_bg])
        B0    = np.nanmedian(B_b[sl_bg])
        mu0   = np.nanmedian(mu_p_b[sl_bg])
        Jpar0 = np.nanmedian(Jpar_p_b[sl_bg])
        s0    = np.nanmedian(s_p_b[sl_bg])
        if not (np.isfinite(mu0) and np.isfinite(Jpar0) and np.isfinite(s0)):
            continue

        Plh0  = np.nanmedian(P_lh_spi_blk[sl_bg])
        Plh90_0 = np.nanmedian(P_lh90_spi_blk[sl_bg])
        Ptot0 = np.nanmedian(P_tot_spi_blk[sl_bg])
        flh0  = np.nanmedian(f_lh_spi_blk[sl_bg])
        Qicw0 = np.nanmedian(Q_icw_spi_blk[sl_bg])
        Ta0   = np.nanmedian(Ta_b[sl_bg])
        Tpera0= np.nanmedian(Tpera_b[sl_bg])
        mua0  = np.nanmedian(mu_a_b[sl_bg])
        sa0   = np.nanmedian(s_a_b[sl_bg])
        TaTp0 = np.nanmedian(TaTp_b[sl_bg])

        ev = {
            "block": blk_name,
            "block10m": f"{blk_name}_{int((t_spi_blk[idx_pk] - t0_blk)//600)}",
            "regime": int(regime_spi_blk[idx_pk]),
            "f_icw": float(f_icw_spi_blk[idx_pk]),
            "pvi_6h": float(pvi_spi_6h[idx_pk]),
            "pvi_1h": float(pvi_spi_1h[idx_pk]),
            "comp": float(comp_spi[idx_pk]),
            "dln_T":     float(np.log(T_b[idx_pk] / T0)),
            "dln_Tperp": float(np.log(Tper_b[idx_pk] / Tper0)),
            "dln_Tpar":  float(np.log(Tpar_b[idx_pk] / Tpar0)),
            "dln_n":     float(np.log(dens_b[idx_pk] / n0)),
            "dln_B":     float(np.log(B_b[idx_pk] / B0)),
            "dln_mu_p":  float(np.log(mu_p_b[idx_pk] / mu0)),
            "dln_Jpar_p":float(np.log(Jpar_p_b[idx_pk] / Jpar0)),
            "ds_p":      float(s_p_b[idx_pk] - s0),
            "dln_Tperp_a": float(np.log(Tpera_b[idx_pk] / Tpera0)) if np.isfinite(Tpera_b[idx_pk]) and np.isfinite(Tpera0) else np.nan,
            "dln_mu_a":    float(np.log(mu_a_b[idx_pk] / mua0)) if np.isfinite(mu_a_b[idx_pk]) and np.isfinite(mua0) else np.nan,
            "ds_a":        float(s_a_b[idx_pk] - sa0) if np.isfinite(s_a_b[idx_pk]) and np.isfinite(sa0) else np.nan,
            "dln_TaTp":    float(np.log(TaTp_b[idx_pk] / TaTp0)) if np.isfinite(TaTp_b[idx_pk]) and np.isfinite(TaTp0) else np.nan,
            "PLH_ratio":   float(P_lh_spi_blk[idx_pk] / (Plh0 + 1e-30)) if np.isfinite(P_lh_spi_blk[idx_pk]) and np.isfinite(Plh0) and Plh0 > 0 else np.nan,
            "PLH90_ratio": float(P_lh90_spi_blk[idx_pk] / (Plh90_0 + 1e-30)) if np.isfinite(P_lh90_spi_blk[idx_pk]) and np.isfinite(Plh90_0) and Plh90_0 > 0 else np.nan,
            "Ptot_ratio":  float(P_tot_spi_blk[idx_pk] / (Ptot0 + 1e-30)) if np.isfinite(P_tot_spi_blk[idx_pk]) and np.isfinite(Ptot0) and Ptot0 > 0 else np.nan,
            "fLH_ratio":   float(f_lh_spi_blk[idx_pk] / (flh0 + 1e-30)) if np.isfinite(f_lh_spi_blk[idx_pk]) and np.isfinite(flh0) and flh0 > 0 else np.nan,
            "Qicw_at_pk":  float(Q_icw_spi_blk[idx_pk]) if np.isfinite(Q_icw_spi_blk[idx_pk]) else np.nan,
            "Qicw_bg":     float(Qicw0) if np.isfinite(Qicw0) else np.nan,
        }
        events.append(ev)

    return interval_rows, events, {"block": blk_name, "n_intervals": len(interval_rows), "n_events": len(events)}


def _worker_block(task):
    mf, data_dir, win_sec = task
    blk = os.path.basename(mf).split("_")[-2]
    day = blk[:8]
    pp = os.path.join(data_dir, f"psp_swp_spi_sf00_l3_mom_{day}_v04.cdf")
    pa = os.path.join(data_dir, f"psp_swp_spi_sf0a_l3_mom_{day}_v04.cdf")
    pq = os.path.join(data_dir, f"psp_fld_l3_sqtn_rfs_v1v2_{day}_v2.0.cdf")
    if not os.path.exists(pp):
        return blk, day, None, [], [], {}
    spi = load_spi_day(pp, pa if os.path.exists(pa) else None, pq if os.path.exists(pq) else None)
    irows, evs, meta = process_block(mf, spi, win_sec=win_sec, do_sensitivity=True)
    return blk, day, {"fov_ok_frac": spi["fov_ok_frac"], "n_spi_over_qtn": spi["qtn_ratio_med"]}, irows, evs, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", default=".tmp/PC-003159/psp_data")
    ap.add_argument("--out_dir",  default="submission/PC-003159/psp_results")
    ap.add_argument("--win_sec",  type=float, default=224.0)
    ap.add_argument("--workers",  type=int, default=1)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    mag_files = sorted(glob.glob(os.path.join(args.data_dir, "psp_fld_l2_mag_rtn_*_v02.cdf")))
    print(f"Found {len(mag_files)} 6-hr mag_rtn files in {args.data_dir} (workers={args.workers})")

    all_intervals = []
    all_events = []
    qtn_checks = {}

    tasks = [(mf, args.data_dir, args.win_sec) for mf in mag_files]
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            results = list(ex.map(_worker_block, tasks))
    else:
        results = [_worker_block(t) for t in tasks]

    for blk, day, qinfo, irows, evs, meta in results:
        if qinfo is not None:
            qtn_checks[day] = qinfo
        all_intervals.extend(irows)
        all_events.extend(evs)
        print(f"  Processed {blk}: {meta.get('n_intervals',0)} intervals, {meta.get('n_events',0)} PVI>3 events")

    df_int = pd.DataFrame(all_intervals)
    df_ev  = pd.DataFrame(all_events)
    df_int.to_csv(os.path.join(args.out_dir, f"intervals_w{int(args.win_sec)}.csv"), index=False)
    df_ev.to_csv(os.path.join(args.out_dir, f"pvi_events_w{int(args.win_sec)}.csv"), index=False)
    print(f"\nTOTAL: {len(df_int)} clean {args.win_sec:.0f}s intervals, {len(df_ev)} PVI>3 events")

    # === SUMMARY TABLES & BLOCK-BOOTSTRAP STATISTICS ===
    summary = {"n_intervals": len(df_int), "n_events": len(df_ev), "qtn_fov_checks": qtn_checks}

    # Define ICW-active vs ICW-quiet threshold: f_icw >= 0.10 (active) vs f_icw < 0.03 (quiet)
    # Also compute continuous Spearman correlations!
    reg_names = {1: "R1_SubA_HighSC", 2: "R2_SupA_HighSC", 3: "R3_LowSC"}

    print("\n================ TABLE A1: WAVE-INTERMITTENCY CORRELATIONS BY REGIME ================")
    corr_tbl = {}
    for rid, rname in list(reg_names.items()) + [(None, "ALL")]:
        sub = df_int if rid is None else df_int[df_int["regime"] == rid]
        if len(sub) < 15:
            continue
        # Overall Spearman correlations of f_icw (unsigned), f_icw_lh70 (strictly LH), f_icw_lh90, and f_icw*|H|
        c_dict = {"N": int(len(sub)), "med_MA": float(sub["MA"].median()),
                  "med_beta": float(sub["beta_p"].median()), "med_sc": float(sub["abs_sc"].median()),
                  "med_ficw": float(sub["f_icw"].median()),
                  "med_ficw_lh70": float(sub["f_icw_lh70"].median()),
                  "med_ficw_lh90": float(sub["f_icw_lh90"].median()),
                  "med_H_asym_raw": float(sub["H_asym_raw"].median()),
                  "med_Cpar_sub": float(sub["C_par_sub"].median()),
                  "med_Cpar_kaw_th": float(sub["C_par_kaw_th"].median())}
        ficw_net = sub["f_icw"] * sub["H_asym_raw"].abs()
        for col in ["gamma_zeta", "kurt_sub", "f_pvi3_sub", "f_pvi3_tr", "f_pvi3_in", "E_TK", "Q_sh", "fQ_sh_tr3"]:
            for wkey, wser in [("ficw", sub["f_icw"]), ("lh70", sub["f_icw_lh70"]),
                               ("lh90", sub["f_icw_lh90"]), ("netH", ficw_net)]:
                m = np.isfinite(wser) & np.isfinite(sub[col])
                if np.sum(m) >= 15:
                    r, p = stats.spearmanr(wser[m], sub.loc[m, col])
                    c_dict[f"rho_{wkey}_{col}"] = [round(float(r), 4), float(p)]
        # Also matched-angle subset (theta_VB < 35 deg) to eliminate sampling-angle bias!
        sub_par = sub[sub["theta_VB_deg"] < 35.0]
        c_dict["N_par35"] = int(len(sub_par))
        ficw_net_par = sub_par["f_icw"] * sub_par["H_asym_raw"].abs()
        for col in ["gamma_zeta", "kurt_sub", "f_pvi3_sub", "E_TK"]:
            for wkey, wser in [("ficw", sub_par["f_icw"]), ("lh70", sub_par["f_icw_lh70"]), ("netH", ficw_net_par)]:
                m = np.isfinite(wser) & np.isfinite(sub_par[col])
                if np.sum(m) >= 15:
                    r, p = stats.spearmanr(wser[m], sub_par.loc[m, col])
                    c_dict[f"rho_par35_{wkey}_{col}"] = [round(float(r), 4), float(p)]
        corr_tbl[rname] = c_dict
        print(f"  {rname:16s} (N={len(sub):4d}, N_par35={len(sub_par):3d}): med lh70={c_dict['med_ficw_lh70']:.3f} H={c_dict['med_H_asym_raw']:+.2f}, "
              f"rho(lh70,kurt)={c_dict.get('rho_lh70_kurt_sub',['?'])[0]}, "
              f"rho(netH,kurt)={c_dict.get('rho_netH_kurt_sub',['?'])[0]}, "
              f"par35 rho(lh70,kurt)={c_dict.get('rho_par35_lh70_kurt_sub',['?'])[0]}")
    summary["wave_intermittency_corr"] = corr_tbl

    print("\n================ TABLE A2: CONDITIONAL ENERGY BUDGET (REGIME x WAVE STATE) ================")
    budget_tbl = {}
    for rid, rname in reg_names.items():
        sub_r = df_int[df_int["regime"] == rid]
        for wlabel, wmask in [("ICW_Active(>=0.10)", sub_r["f_icw"] >= 0.10),
                              ("ICW_Quiet(<0.03)",  sub_r["f_icw"] < 0.03),
                              ("All_Waves",         np.ones(len(sub_r), dtype=bool))]:
            s = sub_r[wmask]
            if len(s) < 8:
                continue
            key = f"{rname}__{wlabel}"
            bids = s["block10m"].values
            entry = {"N": int(len(s))}
            for col in ["Q_sh", "Q_sh_rms", "Q_sh_enh", "fQ_sh_tr3", "f_pvi3_tr", "fQ_sh_tr4", "f_pvi4_tr",
                        "fQ_sh_in3", "f_pvi3_in", "Q_icw_bulk", "Q_icw_bulk_90", "Q_icw_in_pvi", "Q_icw_out_pvi",
                        "eps_let_s", "eps_let_a", "Ptot_coloc_tr", "PLH_coloc_tr", "fLH_coloc_tr", "kurt_sub", "gamma_zeta"]:
                pt, lo, hi = block_bootstrap_ci(s[col].values, bids, np.nanmedian, n_boot=400)
                entry[col] = [pt, lo, hi]
            # Mean signed forward cascade efficiency eta_fwd = <eps_s> / <eps_a>
            m_let = np.isfinite(s["eps_let_s"]) & np.isfinite(s["eps_let_a"])
            if np.sum(m_let) >= 8:
                eta_all = float(np.mean(s.loc[m_let, "eps_let_s"]) / (np.mean(s.loc[m_let, "eps_let_a"]) + 1e-40))
                eta_in  = float(np.mean(s.loc[m_let, "eps_let_in_s"]) / (np.mean(s.loc[m_let, "eps_let_in_a"]) + 1e-40))
                f_let_in_abs = float(np.mean(s.loc[m_let, "eps_let_in_a"]) / (np.mean(s.loc[m_let, "eps_let_a"]) + 1e-40))
                entry["eta_fwd_all"] = eta_all
                entry["eta_fwd_pvi3"] = eta_in
                entry["f_let_in_abs"] = f_let_in_abs
                entry["frac_Qicw_pos"] = float(np.mean(s["Q_icw_bulk"].dropna() > 0))
                entry["frac_Qicw_in_pos"] = float(np.mean(s["Q_icw_in_pvi"].dropna() > 0)) if s["Q_icw_in_pvi"].notna().sum() > 3 else np.nan
            budget_tbl[key] = entry
            print(f"  {key:35s} N={len(s):3d} | Q_SH={entry['Q_sh'][0]:.2e} (enh={entry['Q_sh_enh'][0]:4.1f}x) "
                  f"| fQ_SH(PVI>3)={100*entry['fQ_sh_tr3'][0]:4.1f}% in {100*entry['f_pvi3_tr'][0]:4.2f}% vol "
                  f"| Q_ICW={entry['Q_icw_bulk'][0]:+.2e} (in={entry['Q_icw_in_pvi'][0]:+.2e}) "
                  f"| LET_s={entry['eps_let_s'][0]:+.2e} (eta={entry.get('eta_fwd_all',np.nan):+.2f}, eta_in={entry.get('eta_fwd_pvi3',np.nan):+.2f})")
    summary["conditional_budget"] = budget_tbl

    print("\n================ TABLE A3: NON-ADIABATIC CGL & ENTROPY AT PVI>3 EVENTS ================")
    epoch_tbl = {}
    for rid, rname in reg_names.items():
        se = df_ev[df_ev["regime"] == rid]
        for wlabel, wmask in [("ICW_Active", se["f_icw"] >= 0.10),
                              ("ICW_Quiet",  se["f_icw"] < 0.03),
                              ("All",        np.ones(len(se), dtype=bool)),
                              ("Rotational(comp<0.25)", se["comp"] < 0.25),
                              ("Compressive(comp>=0.25)", se["comp"] >= 0.25)]:
            s = se[wmask]
            if len(s) < 15:
                continue
            key = f"{rname}__{wlabel}"
            bids = s["block10m"].values
            entry = {"N_ev": int(len(s))}
            for col in ["dln_T", "dln_Tperp", "dln_Tpar", "dln_n", "dln_B",
                        "dln_mu_p", "dln_Jpar_p", "ds_p", "dln_Tperp_a", "dln_mu_a", "ds_a", "dln_TaTp",
                        "Ptot_ratio", "PLH_ratio", "PLH90_ratio", "fLH_ratio", "Qicw_at_pk", "Qicw_bg"]:
                pt, lo, hi = block_bootstrap_ci(s[col].values, bids, np.nanmedian, n_boot=400)
                entry[col] = [pt, lo, hi]
            entry["irrev_frac_Tperp"] = float(entry["dln_mu_p"][0] / entry["dln_Tperp"][0]) if abs(entry["dln_Tperp"][0]) > 1e-4 else np.nan
            epoch_tbl[key] = entry
            print(f"  {key:40s} N={len(s):4d} | dlnTperp={100*entry['dln_Tperp'][0]:+5.2f}% [{100*entry['dln_Tperp'][1]:+5.2f},{100*entry['dln_Tperp'][2]:+5.2f}] "
                  f"| dln_mu={100*entry['dln_mu_p'][0]:+5.2f}% [{100*entry['dln_mu_p'][1]:+5.2f},{100*entry['dln_mu_p'][2]:+5.2f}] "
                  f"| ds_p={100*entry['ds_p'][0]:+5.2f}% | Ptot={entry['Ptot_ratio'][0]:.2f}x PLH={entry['PLH_ratio'][0]:.2f}x fLH={entry['fLH_ratio'][0]:.2f}x")
    summary["epoch_nonadiabatic"] = epoch_tbl

    # Sensitivity summary (mapping CB vs 2D vs TH vs Johnston 2025, and PVI 6h vs 1h window!)
    sens = {}
    ms = df_int["Q_sh_2D"].notna()
    if np.sum(ms) > 10:
        sens["N_sens"] = int(np.sum(ms))
        sens["med_ratio_2D_over_CB"] = float(np.nanmedian(df_int.loc[ms, "Q_sh_2D"] / (df_int.loc[ms, "Q_sh"] + 1e-40)))
        sens["med_ratio_TH_over_CB"] = float(np.nanmedian(df_int.loc[ms, "Q_sh_TH"] / (df_int.loc[ms, "Q_sh"] + 1e-40)))
        sens["med_ratio_J25_over_C10"] = float(np.nanmedian(df_int.loc[ms, "Q_sh_J25"] / (df_int.loc[ms, "Q_sh"] + 1e-40)))
        sens["med_fQ_tr3_C10"] = float(np.nanmedian(df_int.loc[ms, "fQ_sh_tr3"]))
        sens["med_fQ_tr3_J25"] = float(np.nanmedian(df_int.loc[ms, "fQ_tr3_J25"]))
    # PVI 6h vs 1h event agreement
    if len(df_ev) > 20:
        sens["pvi_6h_vs_1h_spearman"] = float(stats.spearmanr(df_ev["pvi_6h"], df_ev["pvi_1h"])[0])
        sens["frac_pvi6h3_also_pvi1h3"] = float(np.mean(df_ev["pvi_1h"] > 3.0))
    summary["sensitivity"] = sens
    print("\n================ SENSITIVITY CHECKS ================")
    print(json.dumps(sens, indent=2))

    with open(os.path.join(args.out_dir, f"summary_w{int(args.win_sec)}.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved results to {args.out_dir}")


if __name__ == "__main__":
    main()
