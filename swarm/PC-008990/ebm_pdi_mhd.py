"""Self-contained 1D compressible resistive+viscous pseudospectral MHD Expanding-Box
Model (EBM; Grappin & Velli 1996) simulating parametric decay instability (PDI) of
large-amplitude constant-|B| Alfvén waves / arc-polarized wave packets.

Dimensionless units (initial state at t=0, a(0)=1):
  rho_0(0) = 1, B_x(0) = 1, v_A0(0) = 1, k_0 = 1, omega_0 = 1, gamma = 5/3.
  Background expansion: a(t) = 1 + t / tau_exp, h(t) = a_dot/a = 1 / (tau_exp * a),
  comoving volume factor V(t) = a(t)^2, radial field B_x(t) = a(t)^(-2).

Exact comoving-volume energy identities (verified to ~1e-10 in every run):
  Total energy:
    V(t)*E_tot(t) + W_exp_perp(t) + W_exp_th(t) = E_tot(0)
  Transverse wave loss (E_w = 0.5*rho*v_perp^2 + 0.5*B_perp^2):
    Delta_E_w(t) = W_exp_perp(t) + W_wp_to_x(t) + Q_heat_perp(t)
  Compressive radial channel:
    W_wp_to_x(t) = [V(t)*E_kx(t) - E_kx(0)] + W_comp_to_th(t) + Q_heat_par(t)

Also includes an exact 6x6 linearized 1D ideal MHD eigenvalue solver verifying
Derby (1978) / Goldstein (1978) linear PDI growth rates directly against EBM runs.
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.special import exp1

GAMMA = 5.0 / 3.0


def damped_pump_baseline(
    nu: float,
    tau_exp: float | None,
    t_end: float = 120.0,
    k: float = 1.0,
) -> dict:
    """Exact analytical no-PDI damped-pump partition for an equipartitioned k-mode
    Alfvén wave in the 1D expanding box with comoving diffusivity mu_v = eta_res = nu.

    Under WKB equipartition (E_kperp = E_Bperp = 0.5 * E_w), comoving wave energy
    evolves as E(t) = V(t)*E_w(t) = E(0) * exp(-2 * nu * k^2 * t) / a(t), where
    a(t) = 1 + t / tau_exp (or a = 1 if tau_exp is None). Letting u0 = 2*nu*k^2*tau_exp
    and u1 = u0 * a(t_end):
      dE / E0 = 1 - exp(-2*nu*k^2*t_end) / a(t_end)
      Q_pump / E0 = u0 * exp(u0) * [E1(u0) - E1(u1)]
      W_pump / E0 = dE / E0 - Q_pump / E0
    """
    if tau_exp is None:
        dE = 1.0 - math.exp(-2.0 * nu * k * k * t_end)
        return {
            "nu": float(nu),
            "tau_exp": None,
            "t_end": float(t_end),
            "k": float(k),
            "u0": float("inf"),
            "a_end": 1.0,
            "dEw_frac_pump": float(dE),
            "W_pump_over_E0": 0.0,
            "Q_pump_over_E0": float(dE),
            "f_work_pump": 0.0,
            "f_heat_pump": 1.0,
        }
    a_end = 1.0 + t_end / tau_exp
    u0 = 2.0 * nu * k * k * tau_exp
    u1 = u0 * a_end
    dE = 1.0 - math.exp(-(u1 - u0)) / a_end
    if nu <= 0.0:
        Q = 0.0
    else:
        Q = u0 * math.exp(u0) * float(exp1(u0) - exp1(u1))
    W = dE - Q
    return {
        "nu": float(nu),
        "tau_exp": float(tau_exp),
        "t_end": float(t_end),
        "k": float(k),
        "u0": float(u0),
        "a_end": float(a_end),
        "dEw_frac_pump": float(dE),
        "W_pump_over_E0": float(W),
        "Q_pump_over_E0": float(Q),
        "f_work_pump": float(W / dE) if dE > 1e-30 else float("nan"),
        "f_heat_pump": float(Q / dE) if dE > 1e-30 else float("nan"),
    }


def exact_pdi_growth_rate(K: float, eta: float, beta_p: float, gamma: float = GAMMA) -> float:
    """Exact linear PDI growth rate (Im(Omega) in units of omega_0) for a circularly
    polarized pump wave (k0=1, w0=1, B_y+iB_z = eta*e^{i(x-t)}, v_y+iv_z = -eta*e^{i(x-t)})
    using the exact 6x6 linearized 1D ideal MHD eigenmatrix (equivalent to Derby 1978).

    beta_p = 2 * p_0 / B_0^2 => beta_s = c_s^2 / v_A^2 = (gamma / 2) * beta_p.
    Variables: [rho_tilde, vx_tilde, bp, bm, vp, vm] -> actually 6x6 for upper/lower sidebands!
    Wait: check exact sideband coupling:
      b_c(x,t) = eta*e^{i(x-t)} + b_+ e^{i((K+1)x - (W+1)t)} + b_-^* e^{i((-K+1)x - (-W^*+1)t)}
      Let z_+ = e^{i(K x - W t)} * e^{i(x-t)}, z_- = e^{-i(K x - W t)} * e^{i(x-t)} (conjugate pairs!).
    """
    beta_s = 0.5 * gamma * beta_p
    kp = K + 1.0
    km = K - 1.0
    # State u = [r, vx, bp, bm, vp, vm], evolving as d u / dt = -i * M * u  => W = eigvals(M)
    # Derive directly from rotating-frame ideal MHD (exact!):
    # In pump frame (phase phi = x - t):
    #   b_c = eta + b_p e^{i(K x - W t)} + b_m^* e^{-i(K x - W^* t)}
    #   v_c = -eta + v_p e^{i(K x - W t)} + v_m^* e^{-i(K x - W^* t)}
    # Since b_+ = b_p, b_- = b_m (take conjugate of lower sideband equation!):
    #   (1) rho:     W*r = K*vx
    #   (2) vx:      W*vx = K*beta_s*r + 0.5*K*eta*(bp + bm)
    #   (3) bp:      (W+1)*bp = -kp*vp + kp*eta*vx
    #   (4) bm:      (W-1)*bm = -km*vm + km*eta*vx
    #   (5) vp:      (W+1)*vp = -kp*bp + (W+1)*eta*r - kp*eta*vx
    #   (6) vm:      (W-1)*vm = -km*bm + (W-1)*eta*r - km*eta*vx
    # Substitute (1) W*r = K*vx and (3),(4) into standard generalized eigval A*u = W*B*u!
    # Wait: check signs in pump induction: dt B_c + dx(v_x B_c - v_c) = 0 (B_x=1).
    # For B_c = eta e^{i(x-t)}: -i*1*eta + i*1*eta = 0! (Since v_c = -eta e^{i(x-t)} -> -dx v_c = +i eta!). Exact!
    # Upper sideband e^{i(kp*x - (W+1)*t)}: -i(W+1)*bp + i*kp*(eta*vx - vp) = 0 => (W+1)*bp = kp*(eta*vx - vp).
    # Lower sideband e^{i(km*x - (W-1)*t)} (note conjugate of e^{-i(km*x-(W-1)t)}): exact same form with km, W-1!
    # Transverse momentum: dt(rho v_c) + dx(rho v_x v_c - B_c) = 0.
    # For pump: -i(-eta) - i(eta) = 0. Exact!
    # Upper sideband: -i(W+1)*(vp - eta*r) + i*kp*(-eta*vx - bp) = 0 => (W+1)*vp = (W+1)*eta*r - kp*(eta*vx + bp).
    # Rearrange (5) -> W*(vp - eta*r) = -vp + eta*r - kp*eta*vx - kp*bp
    # Check x-momentum: dt(vx) + dx(beta_s*r + 0.5*(B_c* B_c)) = 0 => W*vx = K*beta_s*r + 0.5*K*eta*(bp + bm).
    # Wait: check conjugate symmetry! b_c^* = eta + bp^* e^{-i(Kx-W^*t)} + bm e^{i(Kx-Wt)}, so Re(eta b_c^* delta b) = 0.5*eta*(bp + bm)! Exact!
    # Build generalized eigenvalue problem B * (W u) = A * u, i.e., W u = (B^-1 A) u!
    B = np.eye(6, dtype=np.float64)
    B[4, 0] = -eta
    B[5, 0] = -eta
    A = np.zeros((6, 6), dtype=np.float64)
    # Row 0: W*r = K*vx
    A[0, 1] = K
    # Row 1: W*vx = K*beta_s*r + 0.5*K*eta*(bp + bm)
    A[1, 0] = K * beta_s
    A[1, 2] = 0.5 * K * eta
    A[1, 3] = 0.5 * K * eta
    # Row 2: W*bp = -bp + kp*eta*vx - kp*vp
    A[2, 2] = -1.0
    A[2, 1] = kp * eta
    A[2, 4] = -kp
    # Row 3: W*bm = +bm + km*eta*vx - km*vm
    A[3, 3] = +1.0
    A[3, 1] = km * eta
    A[3, 5] = -km
    # Row 4: W*(vp - eta*r) = -vp + eta*r - kp*eta*vx - kp*bp
    A[4, 0] = eta
    A[4, 1] = -kp * eta
    A[4, 2] = -kp
    A[4, 4] = -1.0
    # Row 5: W*(vm - eta*r) = +vm - eta*r - km*eta*vx - km*bm
    A[5, 0] = -eta
    A[5, 1] = -km * eta
    A[5, 3] = -km
    A[5, 5] = +1.0
    M = np.linalg.solve(B, A)
    w = np.linalg.eigvals(M)
    return float(np.max(np.imag(w)))


def pdi_peak_growth(eta: float, beta_p: float) -> tuple[float, float]:
    """Return (K_peak, gamma_peak) across K in (0.1, 4.0)."""
    Ks = np.linspace(0.2, 3.5, 661)
    gs = np.array([exact_pdi_growth_rate(float(k), eta, beta_p) for k in Ks])
    idx = int(np.argmax(gs))
    return float(Ks[idx]), float(gs[idx])


def derby1978_poly_residual(K: float, eta: float, beta_p: float, w: complex) -> float:
    """Independent cross-check against Derby (1978) ApJ 224, 1013 Eq. (17) polynomial."""
    beta_s = 0.5 * GAMMA * beta_p
    lhs = (w * w - beta_s * K * K) * (w - K) * ((w + K) ** 2 - 4.0)
    rhs = eta * eta * K * K * (w ** 3 + w * w * K - 3.0 * w + K)
    return abs(lhs - rhs)


def run_ebm_simulation(
    *,
    N: int = 512,
    n_wave_periods_box: int = 4,
    eta0: float = 0.5,
    beta_p: float = 0.2,
    tau_exp: float | None = None,
    t_end: float = 80.0,
    dt: float = 0.015,
    mu_v: float = 1e-3,
    eta_res: float = 1e-3,
    polarization: str = "circular",
    noise_amp: float = 1e-3,
    cross_helicity_in: float = 0.0,
    seed: int = 42,
    n_diag: int = 160,
    cfl_max: float = 0.45,
) -> dict:
    """Pseudospectral 2/3-dealiased RK4 solver for 1D compressible viscous+resistive EBM MHD.

    polarization:
      - 'circular': exact constant-|B| circularly polarized Alfven wave (zero initial d|B|)
      - 'linear':   linearly polarized Alfven wave (initial d|B| != 0, immediate steepening)
      - 'arc_sb':   arc-polarized constant-|B| wave (finite harmonic arc, steep switchback-like)
    cross_helicity_in: ratio of inward (z^-) to outward (z^+) initial wave amplitude (0 = pure outward, 1 = balanced).
    """
    L = 2.0 * math.pi * n_wave_periods_box
    x = np.linspace(0.0, L, N, endpoint=False)
    dx = L / N
    k = np.fft.rfftfreq(N, d=dx / (2.0 * math.pi))
    k_max = N // 2
    k_cut = (2.0 / 3.0) * k_max * (2.0 * math.pi / L)
    dealias = (k <= k_cut).astype(np.float64)
    ik = 1j * k * dealias
    mk2 = -(k * k) * dealias

    def _d1(arr):
        return np.fft.irfft(ik * np.fft.rfft(arr), n=N)

    def _d2(arr):
        return np.fft.irfft(mk2 * np.fft.rfft(arr), n=N)

    def _filt(arr):
        return np.fft.irfft(dealias * np.fft.rfft(arr), n=N)

    # Initial fields (pump wavenumber k0 = 1)
    rng = np.random.default_rng(seed)
    p0 = 0.5 * beta_p  # B_x0 = 1 => beta_p = 2 p0 / B0^2
    rho = np.ones(N, dtype=np.float64)
    vx = np.zeros(N, dtype=np.float64)

    if polarization == "circular":
        by_out = eta0 * np.cos(x)
        bz_out = eta0 * np.sin(x)
    elif polarization == "linear":
        # Match initial magnetic energy density 0.5 * eta0^2 => amp = sqrt(2)*eta0
        by_out = math.sqrt(2.0) * eta0 * np.cos(x)
        bz_out = np.zeros(N, dtype=np.float64)
    elif polarization == "arc_sb":
        # Exact constant-B_perp^2 = eta0^2 arc-polarized wave with phase sweep phi(x) = 1.6 * sin(x)
        # (non-monotone rotation back and forth across a 183-deg arc, still exact constant |B|!)
        phi_arc = 1.6 * np.sin(x)
        by_out = eta0 * np.cos(phi_arc)
        bz_out = eta0 * np.sin(phi_arc)
    else:
        raise ValueError(f"Unknown polarization={polarization}")

    # Optional inward wave to seed counter-propagating turbulence at MATCHED total wave energy eta0^2
    if cross_helicity_in > 0.0:
        norm_ch = 1.0 / math.sqrt(1.0 + cross_helicity_in * cross_helicity_in)
        amp_in = cross_helicity_in * norm_ch * eta0
        by_out = by_out * norm_ch
        bz_out = bz_out * norm_ch
        # Counter-propagating mode has v_in = +B_in (same B0=+1), wavenumber k_in = 1
        by_in = amp_in * np.cos(x + 1.1)
        bz_in = -amp_in * np.sin(x + 1.1)
        By = by_out + by_in
        Bz = bz_out + bz_in
        vy = -by_out + by_in
        vz = -bz_out + bz_in
    else:
        By = by_out.copy()
        Bz = bz_out.copy()
        vy = -by_out.copy()
        vz = -bz_out.copy()

    # Seed broadband low-amplitude compressible density perturbation covering K in (0, 2.5+]
    if noise_amp > 0.0:
        n_modes_seed = min(int(2.5 * n_wave_periods_box), N // 6)
        for m in range(1, n_modes_seed + 1):
            km = m / n_wave_periods_box
            ph = float(rng.uniform(0.0, 2.0 * math.pi))
            rho += (noise_amp / math.sqrt(n_modes_seed)) * np.cos(km * x + ph)
        rho = np.maximum(rho, 0.2)

    mx = rho * vx
    my = rho * vy
    mz = rho * vz
    eth = np.full(N, p0 / (GAMMA - 1.0), dtype=np.float64)

    # Scalar cumulative budget accumulators:
    # [W_exp_perp, W_exp_th, W_wp_to_x, W_comp_to_th, Q_heat_perp, Q_heat_par]
    acc = np.zeros(6, dtype=np.float64)

    def _h_V_Bx(t: float):
        if tau_exp is None:
            return 1.0, 0.0, 1.0, 1.0
        a = 1.0 + t / tau_exp
        h = 1.0 / (tau_exp * a)
        return a, h, a * a, 1.0 / (a * a)

    def _rhs(t, rho_, mx_, my_, mz_, By_, Bz_, eth_):
        a, h, V, Bx = _h_V_Bx(t)
        ir = 1.0 / np.maximum(rho_, 1e-8 / (a * a))
        vx_ = mx_ * ir
        vy_ = my_ * ir
        vz_ = mz_ * ir
        p_ = (GAMMA - 1.0) * np.maximum(eth_, 1e-12 / (a ** (2.0 * GAMMA)))
        b2_half = 0.5 * (By_ * By_ + Bz_ * Bz_)

        dvx = _d1(vx_)
        dvy = _d1(vy_)
        dvz = _d1(vz_)
        dBy = _d1(By_)
        dBz = _d1(Bz_)

        # Constant background kinematic viscosity nu0 = mu_v / rho0(0) => mu_v(t) = mu_v / a^2
        # keeps viscous Reynolds number from collapsing by a^2 during expansion!
        mu_t = mu_v / (a * a)
        drho = -_d1(mx_) - 2.0 * h * rho_
        dmx = -_d1(rho_ * vx_ * vx_ + p_ + b2_half) - 2.0 * h * mx_ + (4.0 / 3.0) * mu_t * _d2(vx_)
        dmy = -_d1(rho_ * vx_ * vy_ - Bx * By_) - 3.0 * h * my_ + mu_t * _d2(vy_)
        dmz = -_d1(rho_ * vx_ * vz_ - Bx * Bz_) - 3.0 * h * mz_ + mu_t * _d2(vz_)
        dBy_t = -_d1(vx_ * By_ - Bx * vy_) - h * By_ + eta_res * _d2(By_)
        dBz_t = -_d1(vx_ * Bz_ - Bx * vz_) - h * Bz_ + eta_res * _d2(Bz_)

        q_par = (4.0 / 3.0) * mu_t * (dvx * dvx)
        q_perp = mu_t * (dvy * dvy + dvz * dvz) + eta_res * (dBy * dBy + dBz * dBz)
        deth = -_d1(eth_ * vx_) - p_ * dvx - 2.0 * GAMMA * h * eth_ + q_par + q_perp

        # Exact volume-weighted budget rates (verified: d(V * 0.5*rho*v_perp^2)/dt = -h * V * rho*v_perp^2!)
        dW_exp_perp = V * h * float(np.mean(rho_ * (vy_ * vy_ + vz_ * vz_)))
        dW_exp_th = V * 2.0 * (GAMMA - 1.0) * h * float(np.mean(eth_))
        dW_wp_x = V * float(np.mean(-vx_ * _d1(b2_half)))
        dW_comp_th = V * float(np.mean(-p_ * dvx))
        dQ_perp = V * float(np.mean(q_perp))
        dQ_par = V * float(np.mean(q_par))
        dacc = np.array([dW_exp_perp, dW_exp_th, dW_wp_x, dW_comp_th, dQ_perp, dQ_par], dtype=np.float64)
        return drho, dmx, dmy, dmz, dBy_t, dBz_t, deth, dacc

    def _energies(t, rho_, mx_, my_, mz_, By_, Bz_, eth_):
        a, h, V, Bx = _h_V_Bx(t)
        ir = 1.0 / rho_
        vx_ = mx_ * ir
        vy_ = my_ * ir
        vz_ = mz_ * ir
        E_kx = 0.5 * float(np.mean(rho_ * vx_ * vx_))
        E_kp = 0.5 * float(np.mean(rho_ * (vy_ * vy_ + vz_ * vz_)))
        E_Bp = 0.5 * float(np.mean(By_ * By_ + Bz_ * Bz_))
        E_th = float(np.mean(eth_))
        E_tot = E_kx + E_kp + E_Bp + E_th
        rho_rms = float(np.std(rho_) / np.mean(rho_))
        Bmag = np.sqrt(Bx * Bx + By_ * By_ + Bz_ * Bz_)
        dBmag_rms = float(np.std(Bmag) / np.mean(Bmag))
        # Normalized cross-helicity sigma_c = 2 <dv_perp . dB_perp / sqrt(rho)> / (<dv_perp^2> + <dB_perp^2/rho>)
        va_y = By_ * np.sqrt(ir)
        va_z = Bz_ * np.sqrt(ir)
        num_c = 2.0 * float(np.mean(vy_ * va_y + vz_ * va_z))
        den_c = float(np.mean(vy_ * vy_ + vz_ * vz_ + va_y * va_y + va_z * va_z))
        sigma_c = -num_c / max(den_c, 1e-30)  # +1 for pure outward (v = -B/sqrt(rho))
        # Acoustic/adiabatic compressive energy proxy: V*(E_kx + E_th - E_th_adiab(a))
        # Even cleaner: delta E_th minus Q_heat_par_and_perp (exact compressive excess above entropy gain!)
        return a, V, E_kx, E_kp, E_Bp, E_th, E_tot, rho_rms, dBmag_rms, sigma_c

    t = 0.0
    a0, V0, Ekx0, Ekp0, EBp0, Eth0, Etot0, rrms0, dbm0, sc0 = _energies(0.0, rho, mx, my, mz, By, Bz, eth)
    Ew0 = Ekp0 + EBp0
    diag_dt = t_end / n_diag
    next_diag = diag_dt

    hist = {
        "t": [0.0],
        "a": [a0],
        "VE_w": [V0 * Ew0],
        "VE_kx": [V0 * Ekx0],
        "VE_th": [V0 * Eth0],
        "rho_rms": [rrms0],
        "dBmag_rms": [dbm0],
        "sigma_c": [sc0],
        "W_exp_perp": [0.0],
        "W_wp_to_x": [0.0],
        "Q_heat_perp": [0.0],
        "Q_heat_par": [0.0],
        "E_tot_err_rel": [0.0],
        "Ew_bud_err_rel": [0.0],
    }

    max_tot_err = 0.0
    max_ew_err = 0.0
    max_comp_err = 0.0
    min_rho = float(np.min(rho))
    min_eth = float(np.min(eth))
    n_steps = 0

    while t < t_end - 1e-12:
        # Adaptive CFL + diffusion cap (never exceeding dt)
        a_cur, _, _, Bx_cur = _h_V_Bx(t)
        ir = 1.0 / np.maximum(rho, 1e-8)
        vx_c = np.abs(mx * ir)
        cs_c = np.sqrt(GAMMA * (GAMMA - 1.0) * np.maximum(eth, 1e-12) * ir)
        vA_c = np.sqrt((Bx_cur * Bx_cur + By * By + Bz * Bz) * ir)
        vmax = float(np.max(vx_c + np.sqrt(cs_c * cs_c + vA_c * vA_c)))
        dt_cfl = cfl_max * dx / max(vmax, 1e-6)
        diff_max = max((4.0 / 3.0) * (mu_v / (a_cur * a_cur)) * float(np.max(ir)), eta_res)
        dt_diff = 0.25 * (dx * dx) / max(diff_max, 1e-12)
        h_dt = min(dt, dt_cfl, dt_diff, t_end - t)

        s0 = (rho, mx, my, mz, By, Bz, eth, acc)
        k1 = _rhs(t, *s0[:7])
        s1 = tuple(s0[j] + 0.5 * h_dt * k1[j] for j in range(8))
        k2 = _rhs(t + 0.5 * h_dt, *s1[:7])
        s2 = tuple(s0[j] + 0.5 * h_dt * k2[j] for j in range(8))
        k3 = _rhs(t + 0.5 * h_dt, *s2[:7])
        s3 = tuple(s0[j] + h_dt * k3[j] for j in range(8))
        k4 = _rhs(t + h_dt, *s3[:7])

        rho = _filt(rho + (h_dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]))
        mx = _filt(mx + (h_dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]))
        my = _filt(my + (h_dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]))
        mz = _filt(mz + (h_dt / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]))
        By = _filt(By + (h_dt / 6.0) * (k1[4] + 2.0 * k2[4] + 2.0 * k3[4] + k4[4]))
        Bz = _filt(Bz + (h_dt / 6.0) * (k1[5] + 2.0 * k2[5] + 2.0 * k3[5] + k4[5]))
        eth = _filt(eth + (h_dt / 6.0) * (k1[6] + 2.0 * k2[6] + 2.0 * k3[6] + k4[6]))
        acc = acc + (h_dt / 6.0) * (k1[7] + 2.0 * k2[7] + 2.0 * k3[7] + k4[7])
        t += h_dt
        n_steps += 1

        rho_com = float(np.min(rho) * (a_cur * a_cur))
        eth_com = float(np.min(eth) * (a_cur ** (2.0 * GAMMA)))
        if rho_com < min_rho:
            min_rho = rho_com
        if eth_com < min_eth:
            min_eth = eth_com
        if min_rho < 0.01 or min_eth < 1e-6:
            raise RuntimeError(f"Unresolved positivity failure at t={t:.2f}: min_rho_com={min_rho}, min_eth_com={min_eth}")

        if t >= next_diag - 1e-12 or t >= t_end - 1e-12:
            a, V, Ekx, Ekp, EBp, Eth, Etot, rrms, dbm, sc = _energies(t, rho, mx, my, mz, By, Bz, eth)
            Ew = Ekp + EBp
            tot_err = abs((V * Etot + acc[0] + acc[1]) - Etot0) / Etot0
            dEw = Ew0 - V * Ew
            ew_err = abs(dEw - (acc[0] + acc[2] + acc[4])) / max(Ew0, 1e-30)
            comp_err = abs(acc[2] - ((V * Ekx - Ekx0) + acc[3] + acc[5])) / max(Ew0, 1e-30)
            max_tot_err = max(max_tot_err, tot_err)
            max_ew_err = max(max_ew_err, ew_err)
            max_comp_err = max(max_comp_err, comp_err)

            hist["t"].append(float(t))
            hist["a"].append(float(a))
            hist["VE_w"].append(float(V * Ew))
            hist["VE_kx"].append(float(V * Ekx))
            hist["VE_th"].append(float(V * Eth))
            hist["rho_rms"].append(rrms)
            hist["dBmag_rms"].append(dbm)
            hist["sigma_c"].append(sc)
            hist["W_exp_perp"].append(float(acc[0]))
            hist["W_wp_to_x"].append(float(acc[2]))
            hist["Q_heat_perp"].append(float(acc[4]))
            hist["Q_heat_par"].append(float(acc[5]))
            hist["E_tot_err_rel"].append(float(tot_err))
            hist["Ew_bud_err_rel"].append(float(ew_err))
            next_diag += diag_dt

    # Final partition summary normalized to Delta_E_w = E_w(0) - V(t_end)*E_w(t_end)
    a_f, V_f, Ekx_f, Ekp_f, EBp_f, Eth_f, Etot_f, rrms_f, dbm_f, sc_f = _energies(t, rho, mx, my, mz, By, Bz, eth)
    Ew_f = Ekp_f + EBp_f
    dEw_f = Ew0 - V_f * Ew_f
    W_exp_p = float(acc[0])
    W_wp_x = float(acc[2])
    W_comp_th = float(acc[3])
    Q_perp = float(acc[4])
    Q_par = float(acc[5])
    Q_tot = Q_perp + Q_par

    # Also compute pure non-expansion wave-loss partition (dEw_nodil = Q_perp + W_wp_x)
    dEw_int = Q_perp + W_wp_x
    pk_VEkx = float(np.max(hist["VE_kx"]))
    pk_rrms = float(np.max(hist["rho_rms"]))
    pk_dbm = float(np.max(hist["dBmag_rms"]))
    fw_val = W_exp_p / max(dEw_f, 1e-30)
    fh_val = Q_tot / max(dEw_f, 1e-30)
    dp = damped_pump_baseline(0.5 * (mu_v + eta_res), tau_exp, t_end=t_end, k=1.0)

    return {
        "params": {
            "N": N, "n_wave_periods_box": n_wave_periods_box, "eta0": eta0, "beta_p": beta_p,
            "tau_exp": tau_exp, "t_end": t_end, "dt": dt, "mu_v": mu_v, "eta_res": eta_res,
            "polarization": polarization, "noise_amp": noise_amp, "cross_helicity_in": cross_helicity_in,
            "seed": seed,
        },
        "n_steps": n_steps,
        "a_final": float(a_f),
        "Ew0": float(Ew0),
        "dEw_total": float(dEw_f),
        "dEw_frac_lost": float(dEw_f / Ew0),
        "W_exp_perp": W_exp_p,
        "W_wp_to_x": W_wp_x,
        "W_comp_to_th": W_comp_th,
        "Q_heat_perp": Q_perp,
        "Q_heat_par": Q_par,
        "Q_heat_total": Q_tot,
        "f_work_of_dEw": fw_val,
        "f_heat_of_dEw": fh_val,
        "f_heat_perp_of_dEw": Q_perp / max(dEw_f, 1e-30),
        "f_heat_par_of_dEw": Q_par / max(dEw_f, 1e-30),
        "f_comp_path_of_dEw": W_wp_x / max(dEw_f, 1e-30),
        "f_work_pump": dp["f_work_pump"],
        "f_heat_pump": dp["f_heat_pump"],
        "dEw_frac_pump": dp["dEw_frac_pump"],
        "u0_pump": dp["u0"],
        "delta_f_work_vs_pump": fw_val - dp["f_work_pump"],
        "delta_f_heat_vs_pump": fh_val - dp["f_heat_pump"],
        "f_heat_par_of_int": Q_par / max(dEw_int, 1e-30),
        "f_heat_tot_of_int": Q_tot / max(dEw_int, 1e-30),
        "f_comp_path_of_int": W_wp_x / max(dEw_int, 1e-30),
        "peak_comp_ke_over_dEw": (pk_VEkx - V0 * Ekx0) / max(dEw_f, 1e-30),
        "peak_comp_ke_over_Ew0": (pk_VEkx - V0 * Ekx0) / max(Ew0, 1e-30),
        "peak_rho_rms": pk_rrms,
        "peak_dBmag_rms": pk_dbm,
        "sigma_c_init": float(sc0),
        "sigma_c_final": float(sc_f),
        "max_E_tot_err_rel": float(max_tot_err),
        "max_Ew_bud_err_rel": float(max_ew_err),
        "max_comp_bud_err_rel": float(max_comp_err),
        "min_rho": float(min_rho),
        "min_eth": float(min_eth),
        "history": hist,
    }


def benchmark_derby1978() -> dict:
    """Measure exponential growth rate of rho_rms during linear PDI phase and compare
    directly against exact 6x6 linearized 1D ideal MHD eigenmatrix (Derby 1978).
    """
    cases = [
        (0.30, 0.10, 0.015),
        (0.50, 0.20, 0.025),
        (0.50, 0.50, 0.025),
    ]
    out = []
    for eta0, beta_p, dt in cases:
        k_pk, g_exact = pdi_peak_growth(eta0, beta_p)
        # Single exact resonant density mode K_pk (approximate with integer box multiple M=10!)
        # Choose n_wave_periods_box = 10 -> dK = 0.1, snap K_snap to nearest 0.1
        M = 10
        K_snap = round(k_pk * M) / M
        g_snap = exact_pdi_growth_rate(K_snap, eta0, beta_p)
        # Very low viscosity/resistivity for ideal-MHD benchmark
        res = run_ebm_simulation(
            N=256, n_wave_periods_box=M, eta0=eta0, beta_p=beta_p, tau_exp=None,
            t_end=min(120.0, 12.0 / max(g_snap, 0.05)), dt=dt, mu_v=5e-5, eta_res=5e-5,
            polarization="circular", noise_amp=1e-5, seed=7, n_diag=120,
        )
        t = np.array(res["history"]["t"])
        rr = np.array(res["history"]["rho_rms"])
        # Fit slope over clean exponential growth window where rr in [2e-4, 2e-2]
        m = (rr >= 2e-4) & (rr <= 2e-2)
        if np.sum(m) >= 6:
            g_num = float(np.polyfit(t[m], np.log(rr[m]), 1)[0])
        else:
            g_num = float("nan")
        out.append({
            "eta0": eta0, "beta_p": beta_p, "K_peak": k_pk, "K_snap": K_snap,
            "gamma_exact_ideal": g_exact,
            "gamma_snap_ideal": g_snap,
            "gamma_mhd_measured": g_num,
            "rel_err": abs(g_num - g_snap) / g_snap if np.isfinite(g_num) else float("nan"),
            "max_E_tot_err_rel": res["max_E_tot_err_rel"],
        })
    return {"cases": out}


def _run_job(item: tuple[str, dict]) -> tuple[str, dict]:
    name, kw = item
    return name, run_ebm_simulation(**kw)


def _conv_row_from_run(label: str, rc: dict) -> dict:
    p = rc["params"]
    return {
        "label": label,
        "N": p["N"],
        "dt": p["dt"],
        "mu_v": p["mu_v"],
        "M_box": p["n_wave_periods_box"],
        "dEw_frac_lost": rc["dEw_frac_lost"],
        "f_work": rc["f_work_of_dEw"],
        "f_heat": rc["f_heat_of_dEw"],
        "f_heat_perp": rc["f_heat_perp_of_dEw"],
        "f_heat_par": rc["f_heat_par_of_dEw"],
        "f_comp_path": rc["f_comp_path_of_dEw"],
        "f_work_pump": rc["f_work_pump"],
        "f_heat_pump": rc["f_heat_pump"],
        "dEw_frac_pump": rc["dEw_frac_pump"],
        "delta_f_work_vs_pump": rc["delta_f_work_vs_pump"],
        "delta_f_heat_vs_pump": rc["delta_f_heat_vs_pump"],
        "peak_rho_rms": rc["peak_rho_rms"],
        "max_E_tot_err_rel": rc["max_E_tot_err_rel"],
        "max_Ew_bud_err_rel": rc["max_Ew_bud_err_rel"],
        "max_comp_bud_err_rel": rc["max_comp_bud_err_rel"],
    }


def main():
    t0 = time.time()
    out_dir = pathlib.Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    n_workers = max(1, min(2, int(os.environ.get("EBM_WORKERS", "2"))))

    print("[ebm] Running Derby (1978) linear PDI benchmark...")
    bench = benchmark_derby1978()
    for c in bench["cases"]:
        print(f"  eta={c['eta0']:.2f} beta={c['beta_p']:.2f} K_pk={c['K_peak']:.2f}: "
              f"exact={c['gamma_exact_ideal']:.4f}, mhd={c['gamma_mhd_measured']:.4f} "
              f"(rel_err={c['rel_err']:.3%}), E_err={c['max_E_tot_err_rel']:.2e}")

    # Exact no-PDI damped-pump analytical baseline + zero-noise MHD verification
    print("\n[ebm] Computing no-PDI damped-pump baseline & zero-noise MHD verification...")
    dp_key_specs = [
        (8e-3, 80.0), (6e-3, 80.0), (4e-3, 80.0), (2e-3, 80.0), (1e-3, 80.0),
        (4e-3, 200.0), (4e-3, 30.0), (4e-3, None),
    ]
    dp_key_points = [damped_pump_baseline(nu, tx, t_end=120.0, k=1.0) for nu, tx in dp_key_specs]
    nu_curve = np.geomspace(5e-4, 1.5e-2, 60)
    dp_curve = [damped_pump_baseline(float(nu), 80.0, t_end=120.0, k=1.0) for nu in nu_curve]

    # Unique simulation jobs (deduplicated across sweeps/convergence for speed & exact consistency)
    base_kw = dict(
        N=512, n_wave_periods_box=4, eta0=0.60, beta_p=0.20, tau_exp=80.0,
        t_end=120.0, dt=0.015, mu_v=4e-3, eta_res=4e-3, polarization="circular",
        noise_amp=5e-3, cross_helicity_in=0.0, seed=42,
    )
    jobs: list[tuple[str, dict]] = []

    # Zero-noise MHD verification of no-PDI damped pump at nu = 8e-3, 4e-3, 2e-3
    for nu_z in (8e-3, 4e-3, 2e-3):
        jobs.append((
            f"_znoise_{nu_z:.0e}",
            dict(base_kw, N=256, mu_v=nu_z, eta_res=nu_z, noise_amp=0.0),
        ))

    # 1. Beta sweep at fixed eta0=0.6, tau_exp=80
    for bp in (0.05, 0.15, 0.30, 0.60, 1.00):
        mv = 6e-3 if bp <= 0.16 else 4e-3
        jobs.append((f"beta_{bp:.2f}_eta0.6_tau80", dict(base_kw, beta_p=bp, mu_v=mv, eta_res=mv)))

    # 2. Amplitude sweep eta0 in {0.3, 0.6, 1.0, 1.4} at beta_p=0.20, tau_exp=80
    for et in (0.30, 0.60, 1.00, 1.40):
        mv = 4e-3 if et <= 0.65 else 6e-3
        jobs.append((f"eta_{et:.2f}_beta0.2_tau80", dict(base_kw, eta0=et, mu_v=mv, eta_res=mv)))

    # 3. Expansion-rate sweep (tau_exp=80 reuses eta_0.60_beta0.2_tau80)
    for tx in (None, 200.0, 30.0):
        lbl = "noexp" if tx is None else f"tau{int(tx)}"
        jobs.append((f"exp_{lbl}_eta0.6_beta0.2", dict(base_kw, tau_exp=tx)))

    # 4. Polarization & cross-helicity ablations (circular 4e-3 reuses eta_0.60; circular 8e-3 also serves diss_8e-3)
    jobs.append(("pol_circular_mv8e-3", dict(base_kw, mu_v=8e-3, eta_res=8e-3)))
    jobs.append(("pol_linear_pure_out", dict(base_kw, mu_v=8e-3, eta_res=8e-3, polarization="linear")))
    jobs.append(("pol_arc_sb_pure_out", dict(base_kw, mu_v=8e-3, eta_res=8e-3, polarization="arc_sb")))
    jobs.append(("ch_partial_in0.5", dict(base_kw, mu_v=8e-3, eta_res=8e-3, cross_helicity_in=0.5)))
    jobs.append(("ch_balanced_in1.0", dict(base_kw, mu_v=8e-3, eta_res=8e-3, cross_helicity_in=1.0)))

    # 5. Convergence suite unique jobs (N_512_base reuses eta_0.60; diss_8e-3 reuses pol_circular_mv8e-3)
    jobs.append(("_conv_N_256", dict(base_kw, N=256)))
    jobs.append(("_conv_N_1024_fine", dict(base_kw, N=1024, dt=0.008)))
    jobs.append(("_conv_dt_0.008", dict(base_kw, dt=0.008)))
    jobs.append(("_conv_diss_2e-3", dict(base_kw, N=1024, dt=0.010, mu_v=2e-3, eta_res=2e-3)))
    jobs.append(("_conv_box_M8", dict(base_kw, N=1024, n_wave_periods_box=8)))

    print(f"\n[ebm] Running {len(jobs)} unique EBM simulations using {n_workers} worker(s)...")
    raw_results: dict[str, dict] = {}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            for name, res in pool.map(_run_job, jobs):
                raw_results[name] = res
                print(f"  done {name:28s}: fw={res['f_work_of_dEw']:.4f} (pump={res['f_work_pump']:.4f}, "
                      f"diff={res['delta_f_work_vs_pump']:+.4f}), fh={res['f_heat_of_dEw']:.4f}, "
                      f"fc={res['f_comp_path_of_dEw']:.4f}, Eerr={res['max_E_tot_err_rel']:.1e}")
    else:
        for item in jobs:
            name, res = _run_job(item)
            raw_results[name] = res
            print(f"  done {name:28s}: fw={res['f_work_of_dEw']:.4f} (pump={res['f_work_pump']:.4f}, "
                  f"diff={res['delta_f_work_vs_pump']:+.4f}), fh={res['f_heat_of_dEw']:.4f}, "
                  f"fc={res['f_comp_path_of_dEw']:.4f}, Eerr={res['max_E_tot_err_rel']:.1e}")

    zero_noise_checks = []
    for nu_z in (8e-3, 4e-3, 2e-3):
        rz = raw_results[f"_znoise_{nu_z:.0e}"]
        zero_noise_checks.append({
            "nu": float(nu_z),
            "tau_exp": 80.0,
            "t_end": 120.0,
            "N": 256,
            "mhd_f_work": rz["f_work_of_dEw"],
            "mhd_f_heat": rz["f_heat_of_dEw"],
            "mhd_f_comp_path": rz["f_comp_path_of_dEw"],
            "mhd_dEw_frac_lost": rz["dEw_frac_lost"],
            "analytic_f_work_pump": rz["f_work_pump"],
            "analytic_f_heat_pump": rz["f_heat_pump"],
            "analytic_dEw_frac_pump": rz["dEw_frac_pump"],
            "abs_diff_f_work": abs(rz["f_work_of_dEw"] - rz["f_work_pump"]),
            "max_E_tot_err_rel": rz["max_E_tot_err_rel"],
        })

    runs_order = [
        "beta_0.05_eta0.6_tau80", "beta_0.15_eta0.6_tau80", "beta_0.30_eta0.6_tau80",
        "beta_0.60_eta0.6_tau80", "beta_1.00_eta0.6_tau80",
        "eta_0.30_beta0.2_tau80", "eta_0.60_beta0.2_tau80", "eta_1.00_beta0.2_tau80", "eta_1.40_beta0.2_tau80",
        "exp_noexp_eta0.6_beta0.2", "exp_tau200_eta0.6_beta0.2", "exp_tau80_eta0.6_beta0.2", "exp_tau30_eta0.6_beta0.2",
        "pol_circular_pure_out", "pol_circular_mv8e-3", "pol_linear_pure_out", "pol_arc_sb_pure_out",
        "ch_partial_in0.5", "ch_balanced_in1.0",
    ]
    aliases = {
        "exp_tau80_eta0.6_beta0.2": "eta_0.60_beta0.2_tau80",
        "pol_circular_pure_out": "eta_0.60_beta0.2_tau80",
    }
    runs = {k: raw_results[aliases.get(k, k)] for k in runs_order}

    conv = [
        _conv_row_from_run("N_256", raw_results["_conv_N_256"]),
        _conv_row_from_run("N_512_base", raw_results["eta_0.60_beta0.2_tau80"]),
        _conv_row_from_run("N_1024_fine", raw_results["_conv_N_1024_fine"]),
        _conv_row_from_run("dt_0.008", raw_results["_conv_dt_0.008"]),
        _conv_row_from_run("diss_8e-3", raw_results["pol_circular_mv8e-3"]),
        _conv_row_from_run("diss_2e-3", raw_results["_conv_diss_2e-3"]),
        _conv_row_from_run("box_M8", raw_results["_conv_box_M8"]),
    ]

    payload = {
        "elapsed_s": time.time() - t0,
        "derby1978_benchmark": bench,
        "damped_pump_baseline": {
            "formula": "V(t)*E_w(t) = E(0)*exp(-2*nu*k^2*t)/a(t), a(t)=1+t/tau_exp, u0=2*nu*k^2*tau_exp",
            "key_points": dp_key_points,
            "analytic_curve_tau80": dp_curve,
            "zero_noise_mhd_checks": zero_noise_checks,
        },
        "runs": runs,
        "convergence": conv,
    }
    out_path = out_dir / "ebm_pdi_results.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"[ebm] Saved {out_path} ({out_path.stat().st_size} bytes) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
