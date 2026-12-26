"""
Fast, vectorized Oseledets/QR tangent-space Lyapunov integrator and
weak-compressibility 4th-order velocity-gradient integral estimator
for PC-010027.

Supports:
1. 3D fluid-flow Lyapunov spectrum (lambda_1 >= lambda_2 >= lambda_3) via RK4 + batched QR.
2. 6D inertial-particle phase-space Lyapunov spectrum (Lambda_1 >= ... >= Lambda_6)
   with dimensionless velocity rescaling dv_tilde = tau * dv, exact trace check
   sum_{k=1}^6 Lambda_k = -3/tau, substepped RK4 for stiffness at small St,
   exact caustic/sling detection via det(delta X) sign flips, and optional
   1D minimal-eigenvalue angle variable (Batge, Fouxon & Wilczek 2023, Eq. 5).
3. Sling-excluded (smooth-flow) Lyapunov spectrum & ratio alpha_Lyap = 2*sum(lambda_i)/lambda_3
   with explicit sensitivity to excision window around caustic crossings.
4. Weak-compressibility integral E(0) = int_{-inf}^{inf} <phi(0) phi(t)> dt,
   where phi = -tr(A^2) = omega^2 - s^2 = 2*Q, and alpha_weak = -tau^2 E(0) / lambda_3
   = +tau^2 E(0) / |lambda_3| (correcting the sign/index notation in arXiv:2208.05384 Eq. SUr).
"""

import numpy as np


def _batched_qr_pos(Y):
    """Batched QR decomposition with positive diagonal of R.
    Y: shape (N, d, k) with d >= k.
    Returns Q (N, d, k), log_diag_R (N, k).
    """
    Q, R = np.linalg.qr(Y, mode='reduced')
    diag = np.diagonal(R, axis1=-2, axis2=-1)  # (N, k)
    sgn = np.where(diag >= 0.0, 1.0, -1.0)
    Q = Q * sgn[:, None, :]
    log_diag = np.log(np.maximum(np.abs(diag), 1e-300))
    return Q, log_diag


def decompose_A(A):
    """Decompose velocity-gradient tensor A_{ik} = d_k u_i into strain and rotation.
    Returns s2 = s_{ik} s_{ik}, w2 = a_{ik} a_{ik} (= 0.5 * |omega|^2),
    phi = w2 - s2 = -tr(A^2) = 2*Q, trA = tr(A), trA2 = tr(A^2).
    """
    S = 0.5 * (A + np.swapaxes(A, -1, -2))
    W = 0.5 * (A - np.swapaxes(A, -1, -2))
    s2 = np.einsum('...ik,...ik->...', S, S)
    w2 = np.einsum('...ik,...ik->...', W, W)
    trA = np.einsum('...ii->...', A)
    trA2 = np.einsum('...ik,...ki->...', A, A)
    phi = w2 - s2
    return s2, w2, phi, trA, trA2


def min_real_eigenvalue(A):
    """Compute the most negative real eigenvalue a(t) of each 3x3 matrix in A (..., 3, 3)."""
    evals = np.linalg.eigvals(A)
    is_real = np.abs(evals.imag) < 1e-10 * (1.0 + np.abs(evals.real))
    real_vals = np.where(is_real, evals.real, np.inf)
    a = np.min(real_vals, axis=-1)
    # Fallback: if all three eigenvalues are somehow complex (impossible for real 3x3), return min real
    a = np.where(np.isfinite(a), a, np.min(evals.real, axis=-1))
    return a


def _rk4_step_3d(Q, A0, Am, A1, dt):
    """RK4 step for dQ/dt = A(t) Q with A linearly interpolated between A0 and A1."""
    k1 = A0 @ Q
    k2 = Am @ (Q + 0.5 * dt * k1)
    k3 = Am @ (Q + 0.5 * dt * k2)
    k4 = A1 @ (Q + dt * k3)
    return Q + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def integrate_3d_lyap(A_series, dt, qr_every=1, warmup_steps=0, block_steps=None):
    """Integrate 3D tangent-space Oseledets/QR Lyapunov exponents on A_series (T, N_p, 3, 3).

    Uses RK4 across each interval [t_n, t_{n+1}] with midpoint A_m = 0.5*(A_n + A_{n+1}).
    Returns dict with mean exponents, per-particle exponents, block means, and running averages.
    """
    T_len, N_p, _, _ = A_series.shape
    n_intervals = T_len - 1
    Q = np.broadcast_to(np.eye(3), (N_p, 3, 3)).copy()
    log_accum = np.zeros((N_p, 3))
    step_logs = np.zeros((n_intervals, 3))  # mean across particles per interval (recorded on QR steps)
    counted_steps = 0

    block_logs = []
    b_accum = np.zeros((N_p, 3))
    b_count = 0

    pending = np.zeros((N_p, 3))
    for n in range(n_intervals):
        A0 = A_series[n]
        A1 = A_series[n + 1]
        Am = 0.5 * (A0 + A1)
        Q = _rk4_step_3d(Q, A0, Am, A1, dt)
        if ((n + 1) % qr_every == 0) or (n == n_intervals - 1):
            Q, ld = _batched_qr_pos(Q)
            if n >= warmup_steps:
                log_accum += ld
                b_accum += ld
                # distribute evenly over steps since last QR
                k_span = qr_every if (n + 1) % qr_every == 0 else ((n + 1) % qr_every)
                # handle partial span crossing warmup
                eff_dt = k_span * dt
                step_logs[n] = ld.mean(axis=0) / dt  # scaled by 1/dt; averaged properly below
                counted_steps += k_span
                b_count += k_span
                if block_steps is not None and b_count >= block_steps:
                    block_logs.append(b_accum / (b_count * dt))
                    b_accum[:] = 0.0
                    b_count = 0

    if block_steps is not None and b_count > 0:
        block_logs.append(b_accum / (b_count * dt))

    T_meas = counted_steps * dt
    lam_p = log_accum / T_meas  # (N_p, 3)
    lam_mean = lam_p.mean(axis=0)
    lam_se = lam_p.std(axis=0, ddof=1) / np.sqrt(N_p) if N_p > 1 else np.zeros(3)

    return {
        'lam_mean': lam_mean,
        'lam_se': lam_se,
        'lam_per_particle': lam_p,
        'blocks': np.array(block_logs) if block_logs else None,
        'T_meas': T_meas,
    }


def integrate_3d_lyap_analytic(A_func, t0, t_end, dt, N_p, qr_every=1, warmup_time=0.0,
                               n_blocks=10, particle_step_fn=None, state=None):
    """Integrate 3D tangent-space Lyapunov exponents with an exact time-continuous A_func(t, state).
    Useful for synthetic benchmarks (zero interpolation error).
    """
    n_steps = int(round((t_end - t0) / dt))
    n_warm = int(round(warmup_time / dt))
    n_meas = n_steps - n_warm
    block_len = max(1, n_meas // n_blocks)

    Q = np.broadcast_to(np.eye(3), (N_p, 3, 3)).copy()
    log_accum = np.zeros((N_p, 3))
    b_accum = np.zeros((N_p, 3))
    b_count = 0
    blocks = []
    counted = 0

    t = t0
    for n in range(n_steps):
        A0 = A_func(t, state)
        if particle_step_fn is not None:
            # Advance state to midpoint and endpoint via caller if coupled
            state_m, state_1 = particle_step_fn(t, dt, state)
            Am = A_func(t + 0.5 * dt, state_m)
            A1 = A_func(t + dt, state_1)
            state = state_1
        else:
            Am = A_func(t + 0.5 * dt, state)
            A1 = A_func(t + dt, state)
        Q = _rk4_step_3d(Q, A0, Am, A1, dt)
        t += dt
        if ((n + 1) % qr_every == 0) or (n == n_steps - 1):
            Q, ld = _batched_qr_pos(Q)
            if n >= n_warm:
                log_accum += ld
                b_accum += ld
                span = qr_every if (n + 1) % qr_every == 0 else ((n + 1) % qr_every)
                counted += span
                b_count += span
                if b_count >= block_len:
                    blocks.append(b_accum.mean(axis=0) / (b_count * dt))
                    b_accum[:] = 0.0
                    b_count = 0

    if b_count > 0:
        blocks.append(b_accum.mean(axis=0) / (b_count * dt))

    T_meas = counted * dt
    lam_p = log_accum / T_meas
    return {
        'lam_mean': lam_p.mean(axis=0),
        'lam_se_particle': lam_p.std(axis=0, ddof=1) / np.sqrt(N_p) if N_p > 1 else np.zeros(3),
        'blocks': np.array(blocks),
        'T_meas': T_meas,
    }


def _inertial_rhs_block(X, V, A, inv_tau):
    """RHS for dimensionless 6D tangent system with V = tau * dv:
    dX/dt = inv_tau * V
    dV/dt = A @ X - inv_tau * V
    """
    dX = inv_tau * V
    dV = A @ X - inv_tau * V
    return dX, dV


def _rk4_step_6d_sub(X, V, A0, A1, dt, inv_tau, n_sub):
    """Substepped RK4 for the 6D inertial tangent-space ODE with linearly interpolated A(t)."""
    h = dt / n_sub
    dA = (A1 - A0) / n_sub
    for s in range(n_sub):
        a0 = A0 + s * dA
        am = a0 + 0.5 * dA
        a1 = a0 + dA
        k1x, k1v = _inertial_rhs_block(X, V, a0, inv_tau)
        k2x, k2v = _inertial_rhs_block(X + 0.5 * h * k1x, V + 0.5 * h * k1v, am, inv_tau)
        k3x, k3v = _inertial_rhs_block(X + 0.5 * h * k2x, V + 0.5 * h * k2v, am, inv_tau)
        k4x, k4v = _inertial_rhs_block(X + h * k3x, V + h * k3v, a1, inv_tau)
        X = X + (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        V = V + (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
    return X, V


def integrate_inertial_6d_lyap(A_series, dt, tau, qr_every=1, warmup_steps=0,
                               max_h_over_tau=0.1, track_caustics=True,
                               excise_windows_tau=(0.0, 0.5, 1.0, 2.0),
                               p_norm_cuts=(5.0, 10.0),
                               track_1d_angle=True):
    """Exact 6D phase-space Oseledets/QR Lyapunov integrator for heavy inertial particles.

    Uses rescaled velocity perturbation dv_tilde = tau * dv:
        d(dx)/dt = (1/tau) * dv_tilde
        d(dv_tilde)/dt = A(t) dx - (1/tau) * dv_tilde
    Trace of the 6x6 matrix is identically -3/tau, providing an exact conservation check:
        sum_{k=1}^6 Lambda_k == -3/tau.

    For small tau (small St), uses automatic RK4 substepping so h/tau <= max_h_over_tau.

    Caustic (sling) detection on the top-3 Oseledets subspace (X_3, V_3):
      - Detects sign flips of det(X_3) (caustic crossing where P = V_3 X_3^{-1} / tau blows up).
      - Computes P_tilde = V_3 X_3^{-1} (= tau * P) outside near-singular steps.
      - Computes sling-excluded Lambda_{1..3} by masking steps within [-w_pre*tau, +w_post*tau]
        of any det(X_3) sign flip (using symmetric window [-w*tau, +w*tau]) AND optionally
        where ||P_tilde||_F > p_cut.
      - Also tracks the 1D minimal-eigenvalue angle variable (BFW23 Eq. 5):
        d(theta)/dt = cos^2(theta) + (-1/(4 tau^2) - a(t)/tau) sin^2(theta)
        counting crossings of k*pi (sling rate F_1D).
    """
    T_len, N_p, _, _ = A_series.shape
    n_intervals = T_len - 1
    inv_tau = 1.0 / tau
    n_sub = max(1, int(np.ceil(dt / (max_h_over_tau * tau))))

    # Initialize orthonormal 6x6 frame: first 3 cols = (I_3, 0), last 3 cols = (0, I_3)
    X = np.zeros((N_p, 3, 6))
    V = np.zeros((N_p, 3, 6))
    idx3 = np.arange(3)
    X[:, idx3, idx3] = 1.0
    V[:, idx3, idx3 + 3] = 1.0

    log_accum = np.zeros((N_p, 6))
    counted = 0

    # Per-step recording for caustic masking (only for post-warmup steps)
    # Note: for large N_p*T_len, store compact arrays (float32 for logs/masks if needed)
    n_meas = max(0, n_intervals - warmup_steps)
    store_series = track_caustics and (n_meas * N_p <= 2_000_000)
    if track_caustics:
        prev_det_sign = np.sign(np.linalg.det(X[:, :, :3]))
        prev_det_sign[prev_det_sign == 0] = 1.0
        caustic_events = np.zeros((n_meas, N_p), dtype=bool)
        ld_top3_hist = np.zeros((n_meas, N_p, 3), dtype=np.float32) if store_series else None
        pnorm_hist = np.zeros((n_meas, N_p), dtype=np.float32) if store_series else None
        caustic_count_p = np.zeros(N_p, dtype=np.int64)
        # Running masked sums if series is too big for full history
        det_abs_min = np.full(N_p, np.inf)

    if track_1d_angle:
        theta = np.full(N_p, 0.5 * np.pi)  # cot(theta) = 0 -> sigma = -1/(2*tau)
        # Actually equilibrium at a=0: sigma = 0 -> cot(theta) = 1/(2*tau)
        theta[:] = np.arctan(2.0 * tau)
        sling_1d_count_p = np.zeros(N_p, dtype=np.int64)
        h_1d = dt / n_sub
        e_val = -1.0 / (4.0 * tau * tau)

    # Note: to track det(X_3) sign flips consistently across QR steps,
    # notice Q_new[:, :3] = Q_old[:, :3] @ R_{0:3, 0:3}^{-1}, and since diag(R) > 0,
    # det(R_{0:3, 0:3}) > 0 ALWAYS! Thus positive-diag QR NEVER flips sign of det(X_3)!
    # That is a clean geometric invariant.
    # Also note we do QR every `qr_every` steps; if track_caustics, check det(X_3) every step
    # so we don't miss a double-crossing inside a QR block.
    ld_step_accum = np.zeros((N_p, 3))
    n_since_qr = 0

    for n in range(n_intervals):
        A0 = A_series[n]
        A1 = A_series[n + 1]
        X, V = _rk4_step_6d_sub(X, V, A0, A1, dt, inv_tau, n_sub)
        n_since_qr += 1

        if track_1d_angle:
            a0 = min_real_eigenvalue(A0)
            a1 = min_real_eigenvalue(A1)
            da = (a1 - a0) / n_sub
            for s in range(n_sub):
                aa0 = a0 + s * da
                aam = aa0 + 0.5 * da
                aa1 = aa0 + da
                def phi_rhs(th, a_val):
                    ct = np.cos(th); st = np.sin(th)
                    return ct * ct + (e_val - a_val * inv_tau) * st * st
                k1 = phi_rhs(theta, aa0)
                k2 = phi_rhs(theta + 0.5 * h_1d * k1, aam)
                k3 = phi_rhs(theta + 0.5 * h_1d * k2, aam)
                k4 = phi_rhs(theta + h_1d * k3, aa1)
                theta_new = theta + (h_1d / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                if n >= warmup_steps:
                    # count integer crossings of pi
                    sling_1d_count_p += np.abs(
                        np.floor(theta_new / np.pi) - np.floor(theta / np.pi)
                    ).astype(np.int64)
                theta = theta_new

        if track_caustics:
            detX = np.linalg.det(X[:, :, :3])
            sgn = np.where(detX >= 0.0, 1.0, -1.0)
            flipped = (sgn != prev_det_sign)
            prev_det_sign = sgn
            if n >= warmup_steps:
                m_idx = n - warmup_steps
                caustic_events[m_idx] = flipped
                caustic_count_p += flipped.astype(np.int64)
                if store_series:
                    # Compute Frobenius norm of P_tilde = V_3 @ X_3^{-1} safely
                    abs_det = np.abs(detX)
                    det_abs_min = np.minimum(det_abs_min, abs_det)
                    pnorm = np.full(N_p, np.inf)
                    safe = abs_det > 1e-8 * np.maximum(np.linalg.norm(X[:, :, :3], axis=(1, 2))**3, 1e-30)
                    if np.any(safe):
                        # Solve X_3^T P^T = V_3^T
                        Pt = np.linalg.solve(
                            np.swapaxes(X[safe, :, :3], -1, -2),
                            np.swapaxes(V[safe, :, :3], -1, -2),
                        )
                        pnorm[safe] = np.linalg.norm(Pt, axis=(1, 2))
                    pnorm_hist[m_idx] = np.minimum(pnorm, 1e6).astype(np.float32)

        do_qr = (n_since_qr == qr_every) or (n == n_intervals - 1)
        if do_qr:
            Y = np.concatenate([X, V], axis=1)  # (N_p, 6, 6)
            Q, ld = _batched_qr_pos(Y)
            X = Q[:, :3, :].copy()
            V = Q[:, 3:, :].copy()
            if n >= warmup_steps:
                # Only count post-warmup portion of this QR interval
                log_accum += ld
                counted += n_since_qr
                if store_series:
                    m_idx = n - warmup_steps
                    # spread log growth across steps in this QR block
                    for back in range(n_since_qr):
                        if m_idx - back >= 0:
                            ld_top3_hist[m_idx - back] = (ld[:, :3] / (n_since_qr * dt)).astype(np.float32)
            n_since_qr = 0

    T_meas = counted * dt
    Lam_p = log_accum / T_meas  # (N_p, 6)
    Lam_mean = Lam_p.mean(axis=0)
    Lam_se = Lam_p.std(axis=0, ddof=1) / np.sqrt(N_p) if N_p > 1 else np.zeros(6)

    # Top-3 exponents and alpha_Lyap
    sum3 = Lam_mean[:3].sum()
    lam3 = Lam_mean[2]
    alpha_full = 2.0 * sum3 / lam3 if lam3 < 0 else np.nan
    dky_codim_full = sum3 / lam3 if lam3 < 0 else np.nan

    res = {
        'tau': tau,
        'dt': dt,
        'n_sub': n_sub,
        'T_meas': T_meas,
        'Lam_mean': Lam_mean,
        'Lam_se': Lam_se,
        'Lam_per_particle': Lam_p,
        'trace_sum': float(Lam_mean.sum()),
        'trace_exact': float(-3.0 / tau),
        'trace_rel_err': float(abs(Lam_mean.sum() + 3.0 / tau) / (3.0 / tau)),
        'alpha_full': float(alpha_full),
        'ky_codim_full': float(dky_codim_full),
    }

    if track_1d_angle:
        res['sling_rate_1d'] = float(sling_1d_count_p.mean() / T_meas)
        res['sling_count_1d_total'] = int(sling_1d_count_p.sum())
        res['frac_particles_sling_1d'] = float((sling_1d_count_p > 0).mean())

    if track_caustics:
        res['caustic_rate_3d'] = float(caustic_count_p.mean() / T_meas)
        res['caustic_count_3d_total'] = int(caustic_count_p.sum())
        res['frac_particles_caustic_3d'] = float((caustic_count_p > 0).mean())

        if store_series and n_meas > 0:
            # 1) Trajectory-level sling-free subset (zero caustic crossings in entire window)
            clean_p = (caustic_count_p == 0)
            if np.any(clean_p):
                lam_c = Lam_p[clean_p, :3].mean(axis=0)
                res['n_clean_particles'] = int(clean_p.sum())
                res['alpha_clean_particles'] = float(2.0 * lam_c.sum() / lam_c[2])
                res['lam_clean_particles'] = lam_c
            else:
                res['n_clean_particles'] = 0
                res['alpha_clean_particles'] = np.nan

            # 2) Window-excised statistics around every det(X_3) sign flip
            excised = {}
            for w_tau in excise_windows_tau:
                hw = int(np.ceil(w_tau * tau / dt))
                mask = caustic_events.copy()
                if hw > 0:
                    # Dilate along axis 0
                    dil = np.zeros_like(mask)
                    for shift in range(-hw, hw + 1):
                        if shift == 0:
                            dil |= mask
                        elif shift > 0:
                            dil[shift:] |= mask[:-shift]
                        else:
                            dil[:shift] |= mask[-shift:]
                    mask = dil
                keep = ~mask
                frac_kept = float(keep.mean())
                if keep.any():
                    lam_ex = ld_top3_hist[keep].mean(axis=0).astype(np.float64)
                    a_ex = float(2.0 * lam_ex.sum() / lam_ex[2]) if lam_ex[2] < 0 else np.nan
                    excised[f'w_{w_tau:g}tau'] = {
                        'frac_kept': frac_kept,
                        'lam_top3': lam_ex.tolist(),
                        'alpha': a_ex,
                    }
            res['excised_windows'] = excised

            # 3) Norm-cut excised statistics (||tau * P||_F <= p_cut AND not caustic flip)
            pnorm_exc = {}
            for pc in p_norm_cuts:
                keep = (~caustic_events) & (pnorm_hist <= pc)
                frac_kept = float(keep.mean())
                if keep.any():
                    lam_ex = ld_top3_hist[keep].mean(axis=0).astype(np.float64)
                    a_ex = float(2.0 * lam_ex.sum() / lam_ex[2]) if lam_ex[2] < 0 else np.nan
                    pnorm_exc[f'p_{pc:g}'] = {
                        'frac_kept': frac_kept,
                        'lam_top3': lam_ex.tolist(),
                        'alpha': a_ex,
                    }
            res['excised_pnorm'] = pnorm_exc

    return res


def compute_lagrangian_integral(phi_series, dt, max_lag_steps=None, subtract_mean=False,
                                n_boot=200, seed=0):
    """Compute E(0) = int_{-inf}^{inf} <phi(0) phi(t)> dt along trajectories (T, N_p).

    Uses FFT-based unbiased autocorrelation per particle, averages over particles,
    integrates 2 * int_0^{T_max} C(t) dt via trapezoid rule, and computes particle-level
    bootstrap SEs plus cumulative convergence curve E(0; T_max).
    """
    T_len, N_p = phi_series.shape
    x = np.asarray(phi_series, dtype=np.float64)
    mean_phi = float(x.mean())
    if subtract_mean:
        x = x - mean_phi

    if max_lag_steps is None:
        max_lag_steps = T_len // 4
    max_lag_steps = min(max_lag_steps, T_len - 2)

    # FFT autocorrelation along axis=0
    n_fft = 1 << int(np.ceil(np.log2(2 * T_len)))
    fx = np.fft.rfft(x, n=n_fft, axis=0)
    ac = np.fft.irfft(fx * fx.conj(), n=n_fft, axis=0)[:max_lag_steps + 1]
    counts = np.arange(T_len, T_len - max_lag_steps - 1, -1)[:, None]
    ac_p = ac / counts  # (L+1, N_p) unbiased per particle

    # Trapezoidal cumulative integral: 2 * int_0^{k*dt} C(t) dt
    # For each particle, E_p(k) = dt * (ac_p[0] + 2*sum_{j=1}^{k-1} ac_p[j] + ac_p[k])
    c_mean = ac_p.mean(axis=1)
    # Cumulative E(0; t) curve
    cum = np.zeros(max_lag_steps + 1)
    cum[1:] = np.cumsum(dt * (ac_p[:-1].mean(axis=1) + ac_p[1:].mean(axis=1)))

    # Per-particle E_p at max_lag_steps
    E_p = dt * (ac_p[0] + 2.0 * ac_p[1:-1].sum(axis=0) + ac_p[-1])
    E0 = float(E_p.mean())
    var_phi = float(ac_p[0].mean())
    T_phi = float(0.5 * E0 / var_phi) if var_phi > 0 else np.nan

    rng = np.random.default_rng(seed)
    if N_p > 1:
        boot = np.empty(n_boot)
        for b in range(n_boot):
            idx = rng.integers(0, N_p, size=N_p)
            boot[b] = E_p[idx].mean()
        E0_se = float(boot.std(ddof=1))
    else:
        E0_se = np.nan

    return {
        'E0': E0,
        'E0_se': E0_se,
        'mean_phi': mean_phi,
        'var_phi': var_phi,
        'T_phi': T_phi,
        'lags': np.arange(max_lag_steps + 1) * dt,
        'corr': c_mean,
        'E0_cum': cum,
    }


def integrate_riccati_reg(A_series, dt, tau, max_h_over_tau=0.1):
    """Cross-check: integrate full 3x3 matrix Riccati ODE tau*(dP/dt + P^2) = A - P
    starting from P=0 on each particle, recording blowup occurrences (||tau*P||_F > 100)
    and resetting P=0 after blowup. Only for diagnostic comparison against 6D Oseledets!
    """
    T_len, N_p, _, _ = A_series.shape
    inv_tau = 1.0 / tau
    n_sub = max(1, int(np.ceil(dt / (max_h_over_tau * tau))))
    h = dt / n_sub
    P = np.zeros((N_p, 3, 3))
    blowups = np.zeros(N_p, dtype=np.int64)
    trP_sum = np.zeros(N_p)
    steps_ok = np.zeros(N_p, dtype=np.int64)
    for n in range(T_len - 1):
        A0 = A_series[n]
        A1 = A_series[n + 1]
        dA = (A1 - A0) / n_sub
        for s in range(n_sub):
            a0 = A0 + s * dA
            am = a0 + 0.5 * dA
            a1 = a0 + dA
            k1 = inv_tau * (a0 - P) - P @ P
            Pm = P + 0.5 * h * k1
            k2 = inv_tau * (am - Pm) - Pm @ Pm
            Pm2 = P + 0.5 * h * k2
            k3 = inv_tau * (am - Pm2) - Pm2 @ Pm2
            Pe = P + h * k3
            k4 = inv_tau * (a1 - Pe) - Pe @ Pe
            P = P + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            pnorm = np.linalg.norm(tau * P, axis=(1, 2))
            bad = (~np.isfinite(pnorm)) | (pnorm > 100.0)
            if np.any(bad):
                blowups[bad] += 1
                P[bad] = 0.0
            else:
                pass
        ok = np.linalg.norm(tau * P, axis=(1, 2)) <= 20.0
        trP_sum[ok] += np.einsum('...ii->...', P[ok])
        steps_ok[ok] += 1
    mean_trP = np.sum(trP_sum) / max(1, np.sum(steps_ok))
    return {
        'mean_trP': float(mean_trP),
        'blowups_total': int(blowups.sum()),
        'frac_particles_blowup': float((blowups > 0).mean()),
    }
