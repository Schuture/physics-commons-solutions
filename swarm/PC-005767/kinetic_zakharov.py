"""First-principles 1D and 2D kinetic-Zakharov FFT split-step PDE solver.

Dimensionless units:
  tau = omega_p * t,  xi = x / lambda_D,  |E|^2 = W_elec / (n_e * T_e),
  N = delta_n / n_e,  mu = m_i / m_e = 1836.15267,  tau_T = T_i / T_e.

Equations:
  i d_tau E + (3/2) laplacian(E) - (1/2) N E = i * Gamma_op * E
  N_{q,Omega} = -R(Omega / (sqrt(2) * |q| * v_ti)) * (|E|^2)_q
where R(zeta) = [1 + zeta Z(zeta)] / [tau_T + 1 + zeta Z(zeta)] is represented
by a strictly passive conjugate-symmetric rational pole expansion:
  (d_tau + lambda_m(q)) N_{q,m} = i * r_m * sqrt(2) * |q| * v_ti * (|E|^2)_q,
  N_q = sum_m N_{q,m},   lambda_m(q) = i * p_m * sqrt(2) * |q| * v_ti.

Also supports mode="fluid" (isothermal/adiabatic fluid ions) and mode="static"
(adiabatic NLS limit N = -|E|^2 / (1 + tau_T)).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_k, "2")

import time
import numpy as np
import scipy.fft as sfft
from scipy.optimize import brentq
from ion_response import get_poles_tau1_K4, R_exact

MU_PROTON = 1836.15267343


def exact_mi_growth_kinetic(W0, mu=MU_PROTON, tau_T=1.0, q_grid=None):
    """Exact maximum purely growing MI rate (Omega = i*gamma) from kinetic ion dispersion."""
    if W0 <= 0.0:
        return 0.0, 0.0
    vti = np.sqrt(tau_T / mu)
    qmax = np.sqrt(2.0 * W0 / (3.0 * (1.0 + tau_T)))
    if q_grid is None:
        qs = np.geomspace(1e-3 * qmax, 0.9999 * qmax, 200)
    else:
        qs = q_grid[(q_grid > 0.0) & (q_grid < qmax)]
    best_g, best_q = 0.0, 0.0
    for q in qs:
        def f(g):
            y = g / (np.sqrt(2.0) * q * vti)
            return g * g + 2.25 * q**4 - 1.5 * q * q * W0 * R_exact(1j * y, tau_T).real
        if f(0.0) < 0.0:
            ghi = np.sqrt(max(1.5 * q * q * W0 / (1.0 + tau_T) - 2.25 * q**4, 1e-30)) * 1.2
            while f(ghi) < 0.0:
                ghi *= 2.0
            g = brentq(f, 0.0, ghi, xtol=1e-13, rtol=1e-11)
            if g > best_g:
                best_g, best_q = g, float(q)
    return float(best_g), float(best_q)


def exact_mi_growth_at_q_kinetic(q, W0, mu=MU_PROTON, tau_T=1.0):
    vti = np.sqrt(tau_T / mu)
    def f(g):
        y = g / (np.sqrt(2.0) * q * vti)
        return g * g + 2.25 * q**4 - 1.5 * q * q * W0 * R_exact(1j * y, tau_T).real
    if f(0.0) >= 0.0:
        return 0.0
    ghi = np.sqrt(max(1.5 * q * q * W0 / (1.0 + tau_T) - 2.25 * q**4, 1e-30)) * 1.2
    while f(ghi) < 0.0:
        ghi *= 2.0
    return float(brentq(f, 0.0, ghi, xtol=1e-13, rtol=1e-11))


def exact_mi_growth_at_q_fluid(q, W0, mu=MU_PROTON, tau_T=1.0):
    cs2 = (1.0 + tau_T) / mu
    b = 2.25 * q**4 + q**2 * cs2
    c = 2.25 * q**6 * cs2 - 1.5 * q**4 * W0 / mu
    disc = b * b - 4.0 * c
    if c >= 0.0 or disc < 0.0:
        return 0.0
    return float(np.sqrt(0.5 * (-b + np.sqrt(disc))))


def run_kz_1d(
    N=2048,
    L=4021.24,
    dt=1.0,
    t_end=2.0e5,
    mode="kinetic",
    mu=MU_PROTON,
    tau_T=1.0,
    gamma0=5.0e-5,
    k_res=0.05,
    nu_coll=0.0,
    ll_scale=1.0,
    W0_init=1.0e-7,
    seed=123,
    poles=None,
    residues=None,
    snap_every=200,
    drive_fn=None,
    E_init=None,
    dealias=True,
    cond_cut_frac=0.9,
):
    """Run 1D (kinetic / fluid / static) Zakharov PDE with Strang splitting."""
    dx = L / N
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    kabs = np.abs(k)
    kmax_dealias = (2.0 / 3.0) * np.max(kabs)
    mask_da = (kabs <= kmax_dealias) if dealias else np.ones(N, dtype=bool)

    # Linear growth + Landau damping + collisional damping
    if drive_fn is not None:
        wi = drive_fn(k)
    else:
        # Vafin+19 Eq. (11) shape mapped to dimensionless k = k_phys * lambda_D, k_res = u_e/c
        kp_safe = np.maximum(k / k_res, 0.0)
        wi = np.where(k >= k_res, gamma0 / (1.0 + kp_safe ** 1.7), 0.0)
        # Keep symmetric? Wait: in 1D beam propagates in +x, so drive k >= k_res > 0 only!
    wll = np.zeros(N)
    if ll_scale > 0.0:
        mk = kabs > 1.0 / 35.0
        invk = np.zeros(N)
        invk[mk] = 1.0 / kabs[mk]
        wll[mk] = -ll_scale * np.sqrt(np.pi / 8.0) * invk[mk]**3 * np.exp(-0.5 * invk[mk]**2)
    Gamma = wi + wll - nu_coll
    if dealias:
        Gamma = np.where(mask_da, Gamma, -1e3)  # hard dealias damping not needed, we zero modes

    lin_half = np.exp((Gamma - 1.5j * k * k) * (0.5 * dt))
    if dealias:
        lin_half = np.where(mask_da, lin_half, 0.0)

    # Initial electric field
    if E_init is not None:
        E = E_init.astype(np.complex128).copy()
    else:
        rng = np.random.default_rng(seed)
        phases = rng.uniform(0.0, 2.0 * np.pi, N)
        amp = np.sqrt(W0_init / N) * np.exp(1j * phases)
        amp[~mask_da] = 0.0
        E = np.fft.ifft(amp) * N  # so mean(|E|^2) = sum(|amp|^2) ~ W0_init
        # Normalize exactly
        E *= np.sqrt(W0_init / np.mean(np.abs(E) ** 2))

    # Ion response setup
    vti = np.sqrt(tau_T / mu)
    if mode == "kinetic":
        if poles is None or residues is None:
            poles, residues = get_poles_tau1_K4()
        M = len(poles)
        N_m = np.zeros((M, N), dtype=np.complex128)
        om_q = np.sqrt(2.0) * kabs * vti  # (N,)
        lam = 1j * poles[:, None] * om_q[None, :]  # Re(lam) > 0 for k != 0
        exp_lam = np.exp(-lam * dt)
        # Coefficient (r_m / p_m) * (1 - exp(-lam * dt)), zero at k == 0
        gain = (residues[:, None] / poles[:, None]) * (1.0 - exp_lam)
        gain[:, 0] = 0.0
        if dealias:
            gain[:, ~mask_da] = 0.0
        N_real = np.zeros(N, dtype=np.float64)
    elif mode == "fluid":
        # (d_tau^2 + cs^2 q^2) N_q = -(q^2 / mu) (|E|^2)_q
        cs = np.sqrt((1.0 + tau_T) / mu)
        om_s = cs * kabs
        cos_dt = np.cos(om_s * dt)
        sin_dt = np.sin(om_s * dt)
        N_q = np.zeros(N, dtype=np.complex128)
        dN_q = np.zeros(N, dtype=np.complex128)
        N_real = np.zeros(N, dtype=np.float64)
    elif mode == "static":
        N_real = -np.abs(E) ** 2 / (1.0 + tau_T)
    elif mode == "none":
        N_real = np.zeros(N, dtype=np.float64)
    else:
        raise ValueError(f"Unknown mode {mode}")

    n_steps = int(np.round(t_end / dt))
    ts, W_tot, W_cond, W_res, W_high, P_in, P_ll, N_rms = [], [], [], [], [], [], [], []
    spec_accum = np.zeros(N, dtype=np.float64)
    n_spec = 0
    spec_early = None
    spec_mid = None

    m_cond = kabs < cond_cut_frac * k_res
    m_res = (kabs >= cond_cut_frac * k_res) & (kabs < 3.0 * k_res)
    m_high = kabs >= 3.0 * k_res

    def record(tau_now, E_cur, N_cur):
        Ek = np.fft.fft(E_cur) / N
        Sk = np.abs(Ek) ** 2  # sum(Sk) = mean(|E|^2) = W / (n_e T_e)
        wt = float(np.sum(Sk))
        ts.append(tau_now)
        W_tot.append(wt)
        W_cond.append(float(np.sum(Sk[m_cond])))
        W_res.append(float(np.sum(Sk[m_res])))
        W_high.append(float(np.sum(Sk[m_high])))
        P_in.append(float(2.0 * np.sum(wi * Sk)))
        P_ll.append(float(-2.0 * np.sum(wll * Sk)))
        N_rms.append(float(np.sqrt(np.mean(N_cur * N_cur))))
        return Sk

    Sk0 = record(0.0, E, N_real)
    # Time-integrated beam energy injected (in units of n_e T_e, including equipartition factor 2)
    E_inj_cum = 0.0
    E_ll_cum = 0.0
    prev_pin = P_in[-1]
    prev_pll = P_ll[-1]
    # Also compute wavenumber moment of condensate
    keff_list = [0.0]

    # Track exact energy/plasmon balance per linear half-step (machine-precision closure!)
    exp_gamma_half = np.where(mask_da, np.exp(2.0 * Gamma * (0.5 * dt)), 1.0)
    dN_in_cum = 0.0
    dN_ll_cum = 0.0
    dN_coll_cum = 0.0
    w_wi = np.where(np.abs(Gamma) > 0, wi / np.where(np.abs(Gamma) > 0, Gamma, 1.0), 0.0)
    w_ll = np.where(np.abs(Gamma) > 0, wll / np.where(np.abs(Gamma) > 0, Gamma, 1.0), 0.0)
    w_co = np.where(np.abs(Gamma) > 0, -nu_coll / np.where(np.abs(Gamma) > 0, Gamma, 1.0), 0.0)

    def linear_half_step(E_cur):
        nonlocal dN_in_cum, dN_ll_cum, dN_coll_cum
        Ek = sfft.fft(E_cur, workers=1)
        Sk_pre = (np.abs(Ek) ** 2) / (N * N)
        dSk = Sk_pre * (exp_gamma_half - 1.0)
        if dealias:
            dSk[~mask_da] = 0.0
        dN_in_cum += float(np.sum(dSk * w_wi))
        dN_ll_cum += float(-np.sum(dSk * w_ll))
        dN_coll_cum += float(-np.sum(dSk * w_co))
        return sfft.ifft(Ek * lin_half, workers=1)

    for step in range(1, n_steps + 1):
        # 1. Half linear step
        E = linear_half_step(E)
        # 2. Half nonlinear phase step
        E *= np.exp(-0.25j * dt * N_real)
        # 3. Full ion density step driven by |E|^2
        S = np.abs(E) ** 2
        if mode == "kinetic":
            Sq = sfft.fft(S, workers=1)
            if dealias:
                Sq[~mask_da] = 0.0
            N_m = exp_lam * N_m + gain * Sq[None, :]
            Nq = np.sum(N_m, axis=0)
            N_real = sfft.ifft(Nq, workers=1).real
        elif mode == "fluid":
            Sq = sfft.fft(S, workers=1)
            if dealias:
                Sq[~mask_da] = 0.0
            N_eq = -Sq / (1.0 + tau_T)
            N_eq[0] = 0.0
            N_new = N_eq + (N_q - N_eq) * cos_dt + np.where(om_s > 0, dN_q / np.maximum(om_s, 1e-30) * sin_dt, 0.0)
            dN_new = -(N_q - N_eq) * om_s * sin_dt + dN_q * cos_dt
            N_q, dN_q = N_new, dN_new
            N_real = sfft.ifft(N_q, workers=1).real
        elif mode == "static":
            N_real = -S / (1.0 + tau_T)
            N_real -= np.mean(N_real)
            if dealias:
                Nq = sfft.fft(N_real, workers=1)
                Nq[~mask_da] = 0.0
                N_real = sfft.ifft(Nq, workers=1).real
        # 4. Half nonlinear phase step
        E *= np.exp(-0.25j * dt * N_real)
        # 5. Half linear step
        E = linear_half_step(E)

        if step % snap_every == 0 or step == n_steps:
            tau_now = step * dt
            Sk = record(tau_now, E, N_real)
            dt_rec = snap_every * dt if step % snap_every == 0 else (step % snap_every) * dt
            E_inj_cum += 0.5 * (prev_pin + P_in[-1]) * dt_rec
            E_ll_cum += 0.5 * (prev_pll + P_ll[-1]) * dt_rec
            prev_pin = P_in[-1]
            prev_pll = P_ll[-1]
            wc = np.sum(Sk[m_cond])
            if wc > 0:
                keff_list.append(float(np.sqrt(np.sum((k[m_cond] ** 2) * Sk[m_cond]) / wc)))
            else:
                keff_list.append(0.0)
            if tau_now >= 0.4 * t_end:
                spec_accum += Sk
                n_spec += 1
            if spec_early is None and tau_now >= 0.25 * t_end:
                spec_early = Sk.copy()
            if spec_mid is None and tau_now >= 0.55 * t_end:
                spec_mid = Sk.copy()

    if n_spec > 0:
        spec_avg = spec_accum / n_spec
    else:
        spec_avg = Sk0

    ts = np.array(ts)
    W_tot = np.array(W_tot)
    W_cond = np.array(W_cond)
    W_res = np.array(W_res)
    W_high = np.array(W_high)
    P_in = np.array(P_in)
    P_ll = np.array(P_ll)
    N_rms = np.array(N_rms)
    keff_arr = np.array(keff_list)

    late = ts >= 0.4 * t_end
    dN_bal_err = float((dN_in_cum - dN_ll_cum - dN_coll_cum - (W_tot[-1] - W_tot[0])) / max(dN_in_cum, W_tot[0], 1e-30))
    return dict(
        k=k, ts=ts, W_tot=W_tot, W_cond=W_cond, W_res=W_res, W_high=W_high,
        P_in=P_in, P_ll=P_ll, N_rms=N_rms, keff_cond=keff_arr,
        spec_avg=spec_avg, spec_early=spec_early, spec_mid=spec_mid,
        E_inj_cum=dN_in_cum, E_ll_cum=dN_ll_cum, E_coll_cum=dN_coll_cum,
        plasmon_balance_rel_err=dN_bal_err,
        dN_dealias_loss=dN_bal_err,
        W_sat=float(np.mean(W_tot[late])),
        W_sat_max=float(np.max(W_tot[late])),
        W_cond_sat=float(np.mean(W_cond[late])),
        W_res_sat=float(np.mean(W_res[late])),
        W_high_sat=float(np.mean(W_high[late])),
        P_in_sat=float(np.mean(P_in[late])),
        P_ll_sat=float(np.mean(P_ll[late])),
        keff_sat=float(np.mean(keff_arr[late])),
        N_rms_sat=float(np.mean(N_rms[late])),
        params=dict(N=N, L=L, dt=dt, t_end=t_end, mode=mode, mu=mu, tau_T=tau_T,
                    gamma0=gamma0, k_res=k_res, nu_coll=nu_coll, ll_scale=ll_scale, W0_init=W0_init),
    )


def run_kz_2d(
    Nx=256,
    Ny=256,
    Lx=1005.3,
    Ly=1005.3,
    dt=1.0,
    t_end=6.0e4,
    mode="kinetic",
    mu=MU_PROTON,
    tau_T=1.0,
    gamma0=1.5e-4,
    k_res=0.05,
    dk_par=0.015,
    nu_coll=0.0,
    W0_init=1.0e-5,
    seed=42,
    snap_every=250,
):
    """2D kinetic-Zakharov FFT split-step PDE (captures supercritical 2D caviton collapse!)."""
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)[:, None]
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)[None, :]
    k2 = kx * kx + ky * ky
    kabs = np.sqrt(k2)
    kmax_da = (2.0 / 3.0) * min(np.max(np.abs(kx)), np.max(np.abs(ky)))
    mask_da = kabs <= kmax_da

    # Beam drive along kx ~ k_res, ky >= k_res (quasi-parallel + oblique)
    wi = np.where(
        (kx >= k_res - dk_par) & (kx <= k_res + dk_par) & (np.abs(ky) >= 0.0),
        gamma0 / (1.0 + (np.abs(ky) / k_res) ** 1.7),
        0.0,
    )
    wll = np.zeros_like(kabs)
    mk = kabs > 1.0 / 35.0
    invk = np.zeros_like(kabs)
    invk[mk] = 1.0 / kabs[mk]
    wll[mk] = -np.sqrt(np.pi / 8.0) * invk[mk]**3 * np.exp(-0.5 * invk[mk]**2)
    Gamma = wi + wll - nu_coll

    # Scalar potential Zakharov (2D electrostatic field E = -grad psi, |E|^2 = |Ex|^2 + |Ey|^2)
    # Using scalar envelope approximation (tracks full isotropic caviton collapse cleanly)
    lin_half = np.exp((Gamma - 1.5j * k2) * (0.5 * dt))
    lin_half = np.where(mask_da, lin_half, 0.0)

    rng = np.random.default_rng(seed)
    E = np.fft.ifft2(np.sqrt(W0_init) * np.exp(1j * rng.uniform(0, 2 * np.pi, (Nx, Ny))) * mask_da)
    E *= np.sqrt(W0_init / np.mean(np.abs(E) ** 2))

    poles, residues = get_poles_tau1_K4()
    M = len(poles)
    vti = np.sqrt(tau_T / mu)
    om_q = np.sqrt(2.0) * kabs * vti
    if mode == "kinetic":
        N_m = np.zeros((M, Nx, Ny), dtype=np.complex128)
        exp_lam = np.empty((M, Nx, Ny), dtype=np.complex128)
        gain = np.empty((M, Nx, Ny), dtype=np.complex128)
        for m in range(M):
            lam = 1j * poles[m] * om_q
            el = np.exp(-lam * dt)
            exp_lam[m] = el
            g = (residues[m] / poles[m]) * (1.0 - el)
            g[0, 0] = 0.0
            g[~mask_da] = 0.0
            gain[m] = g
        N_real = np.zeros((Nx, Ny), dtype=np.float64)
    else:
        cs = np.sqrt((1.0 + tau_T) / mu)
        om_s = cs * kabs
        cos_dt = np.cos(om_s * dt)
        sin_dt = np.sin(om_s * dt)
        N_q = np.zeros((Nx, Ny), dtype=np.complex128)
        dN_q = np.zeros((Nx, Ny), dtype=np.complex128)
        N_real = np.zeros((Nx, Ny), dtype=np.float64)

    n_steps = int(np.round(t_end / dt))
    m_cond = kabs < 0.85 * k_res
    m_high = kabs >= 2.5 * k_res
    ts, Wt, Wc, Wh, Emax2, Nmin, P_in, P_ll = [], [], [], [], [], [], [], []
    # Isotropic k-binned spectrum
    kbins = np.geomspace(2.0 * np.pi / max(Lx, Ly), kmax_da, 40)
    spec_avg = np.zeros(len(kbins) - 1)
    n_avg = 0

    exp_gh = np.where(mask_da, np.exp(2.0 * Gamma * (0.5 * dt)), 1.0)
    nz = np.abs(Gamma) > 0
    w_wi2 = np.where(nz, wi / np.where(nz, Gamma, 1.0), 0.0)
    w_ll2 = np.where(nz, wll / np.where(nz, Gamma, 1.0), 0.0)
    dN_in2, dN_ll2 = 0.0, 0.0

    for step in range(0, n_steps + 1):
        if step > 0:
            Ek2 = sfft.fft2(E, workers=2)
            dSk2 = (np.abs(Ek2) ** 2 / ((Nx * Ny) ** 2)) * (exp_gh - 1.0)
            dSk2[~mask_da] = 0.0
            dN_in2 += float(np.sum(dSk2 * w_wi2))
            dN_ll2 += float(-np.sum(dSk2 * w_ll2))
            E = sfft.ifft2(Ek2 * lin_half, workers=2)
            E *= np.exp(-0.25j * dt * N_real)
            S = np.abs(E) ** 2
            Sq = sfft.fft2(S, workers=2)
            Sq[~mask_da] = 0.0
            if mode == "kinetic":
                Nq = np.zeros((Nx, Ny), dtype=np.complex128)
                for m in range(M):
                    N_m[m] = exp_lam[m] * N_m[m] + gain[m] * Sq
                    Nq += N_m[m]
                N_real = sfft.ifft2(Nq, workers=2).real
            else:
                N_eq = -Sq / (1.0 + tau_T)
                N_eq[0, 0] = 0.0
                N_new = N_eq + (N_q - N_eq) * cos_dt + np.where(om_s > 0, dN_q / np.maximum(om_s, 1e-30) * sin_dt, 0.0)
                dN_new = -(N_q - N_eq) * om_s * sin_dt + dN_q * cos_dt
                N_q, dN_q = N_new, dN_new
                N_real = sfft.ifft2(N_q, workers=2).real
            E *= np.exp(-0.25j * dt * N_real)
            Ek2 = sfft.fft2(E, workers=2)
            dSk2 = (np.abs(Ek2) ** 2 / ((Nx * Ny) ** 2)) * (exp_gh - 1.0)
            dSk2[~mask_da] = 0.0
            dN_in2 += float(np.sum(dSk2 * w_wi2))
            dN_ll2 += float(-np.sum(dSk2 * w_ll2))
            E = sfft.ifft2(Ek2 * lin_half, workers=2)

        if step % snap_every == 0 or step == n_steps:
            Ek = sfft.fft2(E, workers=2) / (Nx * Ny)
            Sk = np.abs(Ek) ** 2
            ts.append(step * dt)
            Wt.append(float(np.sum(Sk)))
            Wc.append(float(np.sum(Sk[m_cond])))
            Wh.append(float(np.sum(Sk[m_high])))
            Emax2.append(float(np.max(np.abs(E) ** 2)))
            Nmin.append(float(np.min(N_real)))
            P_in.append(float(2.0 * np.sum(wi * Sk)))
            P_ll.append(float(-2.0 * np.sum(wll * Sk)))
            if step * dt >= 0.4 * t_end:
                h, _ = np.histogram(kabs.ravel(), bins=kbins, weights=Sk.ravel())
                spec_avg += h
                n_avg += 1

    ts = np.array(ts)
    late = ts >= 0.4 * t_end
    return dict(
        ts=ts, W_tot=np.array(Wt), W_cond=np.array(Wc), W_high=np.array(Wh),
        Emax2=np.array(Emax2), Nmin=np.array(Nmin),
        P_in=np.array(P_in), P_ll=np.array(P_ll),
        k_centers=np.sqrt(kbins[:-1] * kbins[1:]),
        spec_avg=spec_avg / max(n_avg, 1),
        W_sat=float(np.mean(np.array(Wt)[late])),
        W_cond_sat=float(np.mean(np.array(Wc)[late])),
        W_high_sat=float(np.mean(np.array(Wh)[late])),
        P_in_sat=float(np.mean(np.array(P_in)[late])),
        P_ll_sat=float(np.mean(np.array(P_ll)[late])),
        E_inj_cum=dN_in2, E_ll_cum=dN_ll2,
        plasmon_balance_rel_err=float((dN_in2 - dN_ll2 - (Wt[-1] - Wt[0])) / max(dN_in2, Wt[0], 1e-30)),
        max_E2_peak=float(np.max(Emax2)),
        min_N_peak=float(np.min(Nmin)),
        params=dict(Nx=Nx, Ny=Ny, Lx=Lx, Ly=Ly, dt=dt, t_end=t_end, mode=mode,
                    mu=mu, tau_T=tau_T, gamma0=gamma0, k_res=k_res, dk_par=dk_par),
    )


def run_unit_tests():
    """Verify: (1) plasmon conservation, (2) linear MI growth rate, (3) 2-wave NLD rate."""
    results = {}
    # Test 1: Plasmon conservation with gamma0=0, ll_scale=0, dealias=False
    out1 = run_kz_1d(N=512, L=1000.0, dt=1.0, t_end=2000.0, mode="kinetic",
                     gamma0=0.0, ll_scale=0.0, W0_init=1e-3, snap_every=200, dealias=False)
    dN = abs(out1["W_tot"][-1] - out1["W_tot"][0]) / out1["W_tot"][0]
    results["plasmon_conservation_rel_err"] = float(dN)

    # Test 2: Linear MI growth rate (pump k=0, W0=1e-2, perturbation q=0.03)
    N, L = 256, 2.0 * np.pi / 0.005  # dk = 0.005
    x = np.arange(N) * (L / N)
    W0 = 1.0e-2
    q_test = 6 * 0.005  # 0.03
    eps = 1.0e-7
    E0 = np.sqrt(W0) * (1.0 + eps * np.cos(q_test * x))
    g_kin_ex = exact_mi_growth_at_q_kinetic(q_test, W0, MU_PROTON, 1.0)
    g_fl_ex = exact_mi_growth_at_q_fluid(q_test, W0, MU_PROTON, 1.0)

    def measure_mi(mode):
        dx = L / N
        k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
        kabs = np.abs(k)
        dt = 0.5
        lin_half = np.exp(-1.5j * k * k * (0.5 * dt))
        E = E0.astype(np.complex128).copy()
        vti = np.sqrt(1.0 / MU_PROTON)
        poles, res = get_poles_tau1_K4()
        N_m = np.zeros((len(poles), N), dtype=np.complex128)
        om_q = np.sqrt(2.0) * kabs * vti
        exp_l = np.exp(-1j * poles[:, None] * om_q[None, :] * dt)
        gain = (res[:, None] / poles[:, None]) * (1.0 - exp_l)
        gain[:, 0] = 0.0
        cs = np.sqrt(2.0 / MU_PROTON)
        om_s = cs * kabs
        N_q = np.zeros(N, dtype=np.complex128)
        dN_q = np.zeros(N, dtype=np.complex128)
        N_real = np.zeros(N)
        amp_q = []
        ts_q = []
        for s in range(1, 20001):
            E = np.fft.ifft(np.fft.fft(E) * lin_half)
            E *= np.exp(-0.25j * dt * N_real)
            Sq = np.fft.fft(np.abs(E) ** 2)
            if mode == "kinetic":
                N_m = exp_l * N_m + gain * Sq[None, :]
                N_real = np.fft.ifft(np.sum(N_m, axis=0)).real
            else:
                N_eq = -Sq / 2.0; N_eq[0] = 0.0
                Nn = N_eq + (N_q - N_eq) * np.cos(om_s * dt) + np.where(om_s > 0, dN_q / np.maximum(om_s, 1e-30) * np.sin(om_s * dt), 0.0)
                dNn = -(N_q - N_eq) * om_s * np.sin(om_s * dt) + dN_q * np.cos(om_s * dt)
                N_q, dN_q = Nn, dNn
                N_real = np.fft.ifft(N_q).real
            E *= np.exp(-0.25j * dt * N_real)
            E = np.fft.ifft(np.fft.fft(E) * lin_half)
            if s % 500 == 0:
                Ek = np.fft.fft(E) / N
                amp_q.append(abs(Ek[6]))
                ts_q.append(s * dt)
        ts_q = np.array(ts_q); amp_q = np.array(amp_q)
        m = (ts_q >= 5000.0) & (ts_q <= 9500.0)
        slope = np.polyfit(ts_q[m], np.log(amp_q[m]), 1)[0]
        return float(slope)

    g_kin_num = measure_mi("kinetic")
    g_fl_num = measure_mi("fluid")
    results["mi_kinetic_exact"] = g_kin_ex
    results["mi_kinetic_num"] = g_kin_num
    results["mi_kinetic_rel_err"] = abs(g_kin_num - g_kin_ex) / g_kin_ex
    results["mi_fluid_exact"] = g_fl_ex
    results["mi_fluid_num"] = g_fl_num
    results["mi_fluid_rel_err"] = abs(g_fl_num - g_fl_ex) / g_fl_ex

    # Test 3: 2-wave nonlinear Landau damping (k1=0.020 -> k2=0.010, zeta_i ~ 1.36 -> near peak NLD!)
    N3, L3 = 256, 2.0 * np.pi / 0.005
    x3 = np.arange(N3) * (L3 / N3)
    k1, k2 = 0.020, 0.010  # indices 4 and 2
    W1, W2 = 1.0e-9, 1.0e-6
    E3 = np.sqrt(W1) * np.exp(1j * k1 * x3) + np.sqrt(W2) * np.exp(1j * k2 * x3)
    dq = k1 - k2
    dOm = 1.5 * (k1**2 - k2**2)
    zeta_i = dOm / (np.sqrt(2.0) * abs(dq) / np.sqrt(MU_PROTON))
    nld_ex = float(-R_exact(zeta_i, 1.0).imag * W2)
    dx3 = L3 / N3; k3 = 2.0 * np.pi * np.fft.fftfreq(N3, d=dx3)
    dt3 = 1.0
    lh3 = np.exp(-1.5j * k3 * k3 * (0.5 * dt3))
    poles, res = get_poles_tau1_K4()
    N_m = np.zeros((len(poles), N3), dtype=np.complex128)
    om_q = np.sqrt(2.0) * np.abs(k3) / np.sqrt(MU_PROTON)
    el3 = np.exp(-1j * poles[:, None] * om_q[None, :] * dt3)
    g3 = (res[:, None] / poles[:, None]) * (1.0 - el3); g3[:, 0] = 0.0
    Nr = np.zeros(N3)
    Ec = E3.astype(np.complex128).copy()
    t3, w1_t = [], []
    for s in range(1, 20001):
        Ec = np.fft.ifft(np.fft.fft(Ec) * lh3)
        Ec *= np.exp(-0.25j * dt3 * Nr)
        Sq = np.fft.fft(np.abs(Ec) ** 2)
        N_m = el3 * N_m + g3 * Sq[None, :]
        Nr = np.fft.ifft(np.sum(N_m, axis=0)).real
        Ec *= np.exp(-0.25j * dt3 * Nr)
        Ec = np.fft.ifft(np.fft.fft(Ec) * lh3)
        if s >= 12000 and s % 1000 == 0:
            Ek = np.fft.fft(Ec) / N3
            t3.append(s * dt3); w1_t.append(abs(Ek[4]) ** 2)
    nld_num = float(np.polyfit(t3, np.log(w1_t), 1)[0])
    results["nld_2wave_zeta_i"] = float(zeta_i)
    results["nld_2wave_exact"] = nld_ex
    results["nld_2wave_num"] = nld_num
    results["nld_2wave_rel_err"] = abs(nld_num - nld_ex) / abs(nld_ex)
    return results


def run_kz_2d_vector_packet(
    kind="vector",
    W0=6.0e-6,
    k0x=4.0e-3,
    dkx=4.0e-4,
    dky=4.0e-4,
    noise_frac=1.0e-4,
    Nx=64,
    Ny=64,
    Lx=15707.963267948966,
    Ly=15707.963267948966,
    dt=200.0,
    t_end=3.0e6,
    tau_T=1.0,
    mu=MU_PROTON,
    seed=7,
    n_snaps=30,
):
    """Undriven 2D vector longitudinal (E = -grad psi) or scalar kinetic-Zakharov test
    for a subsonic wave packet centered at carrier (k0x, 0) with spectral widths (dkx, dky).

    Tests directly whether subsonic MI depends on carrier |k0| or spectral width Delta_k
    when v_g = 3*k0x*lambda_D*u_e < sqrt(2)*v_ti and W0 << 3*(k0x*lambda_D)^2.
    """
    t0 = time.time()
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)[:, None]
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)[None, :]
    k2 = kx * kx + ky * ky
    kabs = np.sqrt(k2)
    kmax_da = (2.0 / 3.0) * min(np.max(np.abs(kx)), np.max(np.abs(ky)))
    mask_da = kabs <= kmax_da
    k_safe = np.where(kabs > 0.0, kabs, 1.0)
    khat_x = np.where(kabs > 0.0, kx / k_safe, 1.0)
    khat_y = np.where(kabs > 0.0, ky / k_safe, 0.0)
    lin_half = np.where(mask_da, np.exp(-1.5j * k2 * (0.5 * dt)), 0.0)

    rng = np.random.default_rng(seed)
    ix0 = int(np.argmin(np.abs(kx[:, 0] - k0x)))
    k0x_exact = float(kx[ix0, 0])
    wx = np.exp(-0.5 * ((kx - k0x_exact) / dkx) ** 2) if dkx > 0.0 else (np.abs(kx - k0x_exact) < 1e-9).astype(float)
    wy = np.exp(-0.5 * (ky / dky) ** 2) if dky > 0.0 else (np.abs(ky) < 1e-9).astype(float)
    env = np.sqrt(wx * wy) * mask_da
    amp = env * np.exp(1j * rng.uniform(0.0, 2.0 * np.pi, (Nx, Ny)))
    amp *= np.sqrt(W0 / np.sum(np.abs(amp) ** 2))
    noise = np.sqrt(noise_frac * W0 / np.sum(mask_da)) * np.exp(1j * rng.uniform(0.0, 2.0 * np.pi, (Nx, Ny))) * mask_da
    amp_tot = amp + noise
    amp_tot *= np.sqrt(W0 / np.sum(np.abs(amp_tot) ** 2))

    if kind == "scalar":
        E = sfft.ifft2(amp_tot * (Nx * Ny), workers=1)
        Ex = Ey = None
    else:
        E = None
        Ex = sfft.ifft2(khat_x * amp_tot * (Nx * Ny), workers=1)
        Ey = sfft.ifft2(khat_y * amp_tot * (Nx * Ny), workers=1)

    poles, residues = get_poles_tau1_K4()
    M = len(poles)
    vti = np.sqrt(tau_T / mu)
    om_q = np.sqrt(2.0) * kabs * vti
    N_m = np.zeros((M, Nx, Ny), dtype=np.complex128)
    exp_lam = np.empty((M, Nx, Ny), dtype=np.complex128)
    gain = np.empty((M, Nx, Ny), dtype=np.complex128)
    for m in range(M):
        lam = 1j * poles[m] * om_q
        el = np.exp(-lam * dt)
        exp_lam[m] = el
        g = (residues[m] / poles[m]) * (1.0 - el)
        g[0, 0] = 0.0
        g[~mask_da] = 0.0
        gain[m] = g
    N_real = np.zeros((Nx, Ny), dtype=np.float64)
    n_steps = int(np.round(t_end / dt))
    snap_int = max(1, n_steps // n_snaps)

    def nl_vec(ex, ey, nr, h):
        fx = sfft.fft2(nr * ex, workers=1)
        fy = sfft.fft2(nr * ey, workers=1)
        proj = (khat_x * fx + khat_y * fy) * mask_da
        px = sfft.ifft2(khat_x * proj, workers=1)
        py = sfft.ifft2(khat_y * proj, workers=1)
        ex_m = ex - 0.25j * h * px
        ey_m = ey - 0.25j * h * py
        fx = sfft.fft2(nr * ex_m, workers=1)
        fy = sfft.fft2(nr * ey_m, workers=1)
        proj = (khat_x * fx + khat_y * fy) * mask_da
        px = sfft.ifft2(khat_x * proj, workers=1)
        py = sfft.ifft2(khat_y * proj, workers=1)
        return ex - 0.5j * h * px, ey - 0.5j * h * py

    def measure(step):
        if kind == "scalar":
            E2 = np.abs(E) ** 2
            Sk = np.abs(sfft.fft2(E, workers=1) / (Nx * Ny)) ** 2
        else:
            E2 = np.abs(Ex) ** 2 + np.abs(Ey) ** 2
            Sk = (np.abs(sfft.fft2(Ex, workers=1)) ** 2 + np.abs(sfft.fft2(Ey, workers=1)) ** 2) / ((Nx * Ny) ** 2)
        W_cur = float(np.sum(Sk))
        r_sb = np.sqrt((kx - k0x_exact) ** 2 + ky ** 2)
        W_sb = float(np.sum(Sk[r_sb > max(2.5 * max(dkx, dky), 0.0006)]))
        W_hi = float(np.sum(Sk[kabs > 2.0 * k0x_exact]))
        k_rms = float(np.sqrt(np.sum(k2 * Sk) / W_cur))
        return dict(
            t=float(step * dt), W=W_cur, peak_ratio=float(np.max(E2) / W0),
            max_E2=float(np.max(E2)), N_min=float(np.min(N_real)),
            f_sb=W_sb / W_cur, f_hi=W_hi / W_cur, k_rms=k_rms,
        )

    hist = [measure(0)]
    for step in range(1, n_steps + 1):
        if kind == "scalar":
            E = sfft.ifft2(sfft.fft2(E, workers=1) * lin_half, workers=1)
            E *= np.exp(-0.25j * dt * N_real)
            Sq = sfft.fft2(np.abs(E) ** 2, workers=1)
            Sq[~mask_da] = 0.0
            Nq = np.zeros((Nx, Ny), dtype=np.complex128)
            for m in range(M):
                N_m[m] = exp_lam[m] * N_m[m] + gain[m] * Sq
                Nq += N_m[m]
            N_real = sfft.ifft2(Nq, workers=1).real
            E *= np.exp(-0.25j * dt * N_real)
            E = sfft.ifft2(sfft.fft2(E, workers=1) * lin_half, workers=1)
        else:
            Ex = sfft.ifft2(sfft.fft2(Ex, workers=1) * lin_half, workers=1)
            Ey = sfft.ifft2(sfft.fft2(Ey, workers=1) * lin_half, workers=1)
            Ex, Ey = nl_vec(Ex, Ey, N_real, 0.5 * dt)
            Sq = sfft.fft2(np.abs(Ex) ** 2 + np.abs(Ey) ** 2, workers=1)
            Sq[~mask_da] = 0.0
            Nq = np.zeros((Nx, Ny), dtype=np.complex128)
            for m in range(M):
                N_m[m] = exp_lam[m] * N_m[m] + gain[m] * Sq
                Nq += N_m[m]
            N_real = sfft.ifft2(Nq, workers=1).real
            Ex, Ey = nl_vec(Ex, Ey, N_real, 0.5 * dt)
            Ex = sfft.ifft2(sfft.fft2(Ex, workers=1) * lin_half, workers=1)
            Ey = sfft.ifft2(sfft.fft2(Ey, workers=1) * lin_half, workers=1)
        if step % snap_int == 0 or step == n_steps:
            hist.append(measure(step))

    return dict(
        params=dict(kind=kind, W0=W0, k0x=k0x_exact, dkx=dkx, dky=dky, noise_frac=noise_frac,
                    Nx=Nx, Ny=Ny, Lx=Lx, Ly=Ly, dt=dt, t_end=t_end,
                    vg_over_sqrt2_vti=float(3.0 * k0x_exact / (np.sqrt(2.0) * vti)),
                    W0_over_3k02=float(W0 / (3.0 * k0x_exact * k0x_exact))),
        t0=hist[0], tf=hist[-1],
        peak_ratio_max=float(max(h["peak_ratio"] for h in hist)),
        max_E2_peak=float(max(h["max_E2"] for h in hist)),
        min_N_peak=float(min(h["N_min"] for h in hist)),
        W_drift_rel=float(abs(hist[-1]["W"] - hist[0]["W"]) / hist[0]["W"]),
        ts=[h["t"] for h in hist],
        peak_ratio_ts=[h["peak_ratio"] for h in hist],
        f_hi_ts=[h["f_hi"] for h in hist],
        k_rms_ts=[h["k_rms"] for h in hist],
        elapsed_s=round(time.time() - t0, 2),
    )


def run_kz_2d_vector_driven(
    Nx=128,
    Ny=128,
    Lx=1005.3,
    Ly=1005.3,
    dt=2.0,
    t_end=5.0e4,
    kind="vector",
    ion_mode="kinetic",  # "kinetic" (NLD+MI) or "static" (pure subsonic MI, zero NLD)
    mu=MU_PROTON,
    tau_T=1.0,
    gamma0=1.5e-4,
    k_res=0.05,
    dk_par=0.015,
    W0_init=5.0e-5,
    seed=42,
    snap_every=500,
):
    """Driven 2D vector longitudinal (E = -grad psi) kinetic-Zakharov PDE solver.

    Retains exact longitudinal projection P_L(N*E) and 8-pole thermal-ion response R(zeta_i),
    enabling direct first-principles verification of simultaneous 2D vector NLD parallel
    condensation (|k_x| < 0.5*k_res, |k| < 0.85*k_res) and vector MI collapse/cascade.
    """
    t0 = time.time()
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)[:, None]
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)[None, :]
    k2 = kx * kx + ky * ky
    kabs = np.sqrt(k2)
    kmax_da = (2.0 / 3.0) * min(np.max(np.abs(kx)), np.max(np.abs(ky)))
    mask_da = kabs <= kmax_da
    k_safe = np.where(kabs > 0.0, kabs, 1.0)
    khat_x = np.where(kabs > 0.0, kx / k_safe, 1.0)
    khat_y = np.where(kabs > 0.0, ky / k_safe, 0.0)

    wi = np.where(
        (kx >= k_res - dk_par) & (kx <= k_res + dk_par),
        gamma0 / (1.0 + (np.abs(ky) / k_res) ** 1.7),
        0.0,
    )
    wll = np.zeros_like(kabs)
    mk = kabs > 1.0 / 35.0
    invk = np.zeros_like(kabs)
    invk[mk] = 1.0 / kabs[mk]
    wll[mk] = -np.sqrt(np.pi / 8.0) * (invk[mk] ** 3) * np.exp(-0.5 * invk[mk] ** 2)
    Gamma = wi + wll

    lin_half = np.where(mask_da, np.exp((Gamma - 1.5j * k2) * (0.5 * dt)), 0.0)
    exp_gh = np.where(mask_da, np.exp(2.0 * Gamma * (0.5 * dt)), 1.0)
    nz = np.abs(Gamma) > 0
    w_wi = np.where(nz, wi / np.where(nz, Gamma, 1.0), 0.0)
    w_ll = np.where(nz, wll / np.where(nz, Gamma, 1.0), 0.0)

    rng = np.random.default_rng(seed)
    amp0 = np.sqrt(W0_init / np.sum(mask_da)) * np.exp(1j * rng.uniform(0.0, 2.0 * np.pi, (Nx, Ny))) * mask_da
    if kind == "scalar":
        E = sfft.ifft2(amp0 * (Nx * Ny), workers=1)
        E *= np.sqrt(W0_init / np.mean(np.abs(E) ** 2))
        Ex = Ey = None
    else:
        Ex = sfft.ifft2(khat_x * amp0 * (Nx * Ny), workers=1)
        Ey = sfft.ifft2(khat_y * amp0 * (Nx * Ny), workers=1)
        sc = np.sqrt(W0_init / np.mean(np.abs(Ex) ** 2 + np.abs(Ey) ** 2))
        Ex *= sc
        Ey *= sc
        E = None

    poles, residues = get_poles_tau1_K4()
    M = len(poles)
    vti = np.sqrt(tau_T / mu)
    om_q = np.sqrt(2.0) * kabs * vti
    N_m = np.zeros((M, Nx, Ny), dtype=np.complex128)
    exp_lam = np.empty((M, Nx, Ny), dtype=np.complex128)
    gain = np.empty((M, Nx, Ny), dtype=np.complex128)
    for m in range(M):
        lam = 1j * poles[m] * om_q
        el = np.exp(-lam * dt)
        exp_lam[m] = el
        g = (residues[m] / poles[m]) * (1.0 - el)
        g[0, 0] = 0.0
        g[~mask_da] = 0.0
        gain[m] = g
    N_real = np.zeros((Nx, Ny), dtype=np.float64)

    m_cond = kabs < 0.85 * k_res
    m_kxlo = np.broadcast_to(np.abs(kx) < 0.50 * k_res, (Nx, Ny))
    m_res = np.broadcast_to((kx >= k_res - dk_par) & (kx <= k_res + dk_par), (Nx, Ny))
    m_high = kabs >= 1.5 * k_res

    def nl_vec(ex, ey, nr, h):
        fx = sfft.fft2(nr * ex, workers=1)
        fy = sfft.fft2(nr * ey, workers=1)
        proj = (khat_x * fx + khat_y * fy) * mask_da
        px = sfft.ifft2(khat_x * proj, workers=1)
        py = sfft.ifft2(khat_y * proj, workers=1)
        ex_m = ex - 0.25j * h * px
        ey_m = ey - 0.25j * h * py
        fx = sfft.fft2(nr * ex_m, workers=1)
        fy = sfft.fft2(nr * ey_m, workers=1)
        proj = (khat_x * fx + khat_y * fy) * mask_da
        px = sfft.ifft2(khat_x * proj, workers=1)
        py = sfft.ifft2(khat_y * proj, workers=1)
        return ex - 0.5j * h * px, ey - 0.5j * h * py

    n_steps = int(np.round(t_end / dt))
    dN_in = dN_ll = 0.0
    ts, Wt, Wc, Wkx, Wr, Wh, Emax2, Nmin = [], [], [], [], [], [], [], []
    kbins = np.geomspace(2.0 * np.pi / max(Lx, Ly), kmax_da, 36)
    spec_avg = np.zeros(len(kbins) - 1)
    n_avg = 0
    norm2 = (Nx * Ny) ** 2

    for step in range(0, n_steps + 1):
        if step > 0:
            if kind == "scalar":
                Ek = sfft.fft2(E, workers=1)
                dSk = (np.abs(Ek) ** 2 / norm2) * (exp_gh - 1.0)
                dSk[~mask_da] = 0.0
                dN_in += float(np.sum(dSk * w_wi))
                dN_ll += float(-np.sum(dSk * w_ll))
                E = sfft.ifft2(Ek * lin_half, workers=1)
                E *= np.exp(-0.25j * dt * N_real)
                Sq = sfft.fft2(np.abs(E) ** 2, workers=1)
                Sq[~mask_da] = 0.0
                Nq = np.zeros((Nx, Ny), dtype=np.complex128)
                for m in range(M):
                    N_m[m] = exp_lam[m] * N_m[m] + gain[m] * Sq
                    Nq += N_m[m]
                N_real = sfft.ifft2(Nq, workers=1).real
                E *= np.exp(-0.25j * dt * N_real)
                Ek = sfft.fft2(E, workers=1)
                dSk = (np.abs(Ek) ** 2 / norm2) * (exp_gh - 1.0)
                dSk[~mask_da] = 0.0
                dN_in += float(np.sum(dSk * w_wi))
                dN_ll += float(-np.sum(dSk * w_ll))
                E = sfft.ifft2(Ek * lin_half, workers=1)
            else:
                Ekx = sfft.fft2(Ex, workers=1)
                Eky = sfft.fft2(Ey, workers=1)
                dSk = ((np.abs(Ekx) ** 2 + np.abs(Eky) ** 2) / norm2) * (exp_gh - 1.0)
                dSk[~mask_da] = 0.0
                dN_in += float(np.sum(dSk * w_wi))
                dN_ll += float(-np.sum(dSk * w_ll))
                Ex = sfft.ifft2(Ekx * lin_half, workers=1)
                Ey = sfft.ifft2(Eky * lin_half, workers=1)
                Ex, Ey = nl_vec(Ex, Ey, N_real, 0.5 * dt)
                Sq = sfft.fft2(np.abs(Ex) ** 2 + np.abs(Ey) ** 2, workers=1)
                Sq[~mask_da] = 0.0
                if ion_mode == "kinetic":
                    Nq = np.zeros((Nx, Ny), dtype=np.complex128)
                    for m in range(M):
                        N_m[m] = exp_lam[m] * N_m[m] + gain[m] * Sq
                        Nq += N_m[m]
                    N_real = sfft.ifft2(Nq, workers=1).real
                else:
                    Nq = -Sq / (1.0 + tau_T)
                    Nq[0, 0] = 0.0
                    N_real = sfft.ifft2(Nq, workers=1).real
                Ex, Ey = nl_vec(Ex, Ey, N_real, 0.5 * dt)
                Ekx = sfft.fft2(Ex, workers=1)
                Eky = sfft.fft2(Ey, workers=1)
                dSk = ((np.abs(Ekx) ** 2 + np.abs(Eky) ** 2) / norm2) * (exp_gh - 1.0)
                dSk[~mask_da] = 0.0
                dN_in += float(np.sum(dSk * w_wi))
                dN_ll += float(-np.sum(dSk * w_ll))
                Ex = sfft.ifft2(Ekx * lin_half, workers=1)
                Ey = sfft.ifft2(Eky * lin_half, workers=1)

        if step % snap_every == 0 or step == n_steps:
            if kind == "scalar":
                Sk = (np.abs(sfft.fft2(E, workers=1)) ** 2) / norm2
                E2 = np.abs(E) ** 2
            else:
                Sk = (np.abs(sfft.fft2(Ex, workers=1)) ** 2 + np.abs(sfft.fft2(Ey, workers=1)) ** 2) / norm2
                E2 = np.abs(Ex) ** 2 + np.abs(Ey) ** 2
            ts.append(float(step * dt))
            Wt.append(float(np.sum(Sk)))
            Wc.append(float(np.sum(Sk[m_cond])))
            Wkx.append(float(np.sum(Sk[m_kxlo])))
            Wr.append(float(np.sum(Sk[m_res])))
            Wh.append(float(np.sum(Sk[m_high])))
            Emax2.append(float(np.max(E2)))
            Nmin.append(float(np.min(N_real)))
            if step * dt >= 0.4 * t_end:
                h, _ = np.histogram(kabs.ravel(), bins=kbins, weights=Sk.ravel())
                spec_avg += h
                n_avg += 1

    ts_a = np.array(ts)
    Wt_a = np.array(Wt)
    Wc_a = np.array(Wc)
    Wkx_a = np.array(Wkx)
    Wr_a = np.array(Wr)
    Wh_a = np.array(Wh)
    late = ts_a >= 0.4 * t_end
    bal = (dN_in - dN_ll - (Wt_a[-1] - Wt_a[0])) / max(dN_in, Wt_a[0], 1e-30)
    return dict(
        params=dict(Nx=Nx, Ny=Ny, Lx=Lx, Ly=Ly, dt=dt, t_end=t_end, kind=kind, ion_mode=ion_mode,
                    mu=mu, tau_T=tau_T, gamma0=gamma0, k_res=k_res, dk_par=dk_par, W0_init=W0_init,
                    vg_over_sqrt2_vti=float(3.0 * k_res / (np.sqrt(2.0) * vti))),
        W_sat=float(np.mean(Wt_a[late])), W_end=float(Wt_a[-1]),
        W_cond_sat=float(np.mean(Wc_a[late])), W_kxlo_sat=float(np.mean(Wkx_a[late])),
        W_res_sat=float(np.mean(Wr_a[late])), W_high_sat=float(np.mean(Wh_a[late])),
        f_cond_end=float(Wc_a[-1] / Wt_a[-1]), f_kxlo_end=float(Wkx_a[-1] / Wt_a[-1]),
        f_high_end=float(Wh_a[-1] / Wt_a[-1]),
        max_E2_peak=float(np.max(Emax2)), min_N_peak=float(np.min(Nmin)),
        E_inj_cum=float(dN_in), E_ll_cum=float(dN_ll),
        ll_fraction=float(dN_ll / max(dN_in, 1e-30)),
        plasmon_balance_rel_err=float(bal),
        ts=ts, W_tot_ts=Wt, W_cond_ts=Wc, W_kxlo_ts=Wkx, W_high_ts=Wh,
        Emax2_ts=Emax2, Nmin_ts=Nmin,
        k_centers=np.sqrt(kbins[:-1] * kbins[1:]).tolist(),
        spec_avg=(spec_avg / max(n_avg, 1)).tolist(),
        elapsed_s=round(time.time() - t0, 2),
    )


if __name__ == "__main__":
    t0 = time.time()
    res = run_unit_tests()
    print("Kinetic-Zakharov unit tests:")
    for k, v in res.items():
        print(f"  {k}: {v:.6e}" if isinstance(v, float) else f"  {k}: {v}")
    print(f"Elapsed: {time.time() - t0:.2f} s")
