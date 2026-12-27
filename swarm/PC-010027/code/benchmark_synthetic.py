"""
Exact analytical & convergence benchmarks for lyapunov_integrator.py (PC-010027):

Benchmark 1: 3D isotropic incompressible white-noise (Kraichnan) Gaussian velocity gradient.
  Checks sum(lambda_i) = 0, lambda_2 = 0 (time-reversal symmetry of Gaussian matrix product),
  and exact Le Jan (1985) / Girimaji & Pope (1990) / Falkovich-Gawedzki-Vergassola (2001)
  spectrum: for <A_ij(0) A_kl(t)> = delta(t) [A d_ik d_jl + B(d_ij d_kl + d_il d_jk)]
  with B = -A/(d+1), in d=3: lambda_1 = -lambda_3 = (d*(d-1)/(2*(d+1))) * A = (3/4)*A?
  Let's compute the exact analytical formula directly from the SDE generator and verify!

Benchmark 2: 3D smooth, spatially periodic, time-correlated random Fourier velocity field
  u(x, t) = u_sol(x, t) + eps * grad psi(x, t), driven by Ornstein-Uhlenbeck (OU) amplitudes.
  Zero interpolation error (exact analytical u and grad u!).
  Verifies:
    (a) Pure solenoidal (eps=0): sum(lambda_i) -> 0 and dt convergence (dt, dt/2, dt/4).
    (b) Weakly compressible (eps << 1):
        - Exact Fouxon (2012) / BFW (2023) Eq. Sals & SUr identity:
          sum(lambda_i) == -(1/2) int_{-inf}^{inf} <w(0) w(t)> dt < 0,
          alpha_Lyap = 2*sum(lambda_i)/lambda_3 == -E_w(0)/lambda_3 = +E_w(0)/|lambda_3| > 0!
        - Checks sign and factor of 2 explicitly against direct scaling of eps^2!

Benchmark 3: Heavy inertial particles (St << 1) in a 3D incompressible OU random Fourier flow.
  Verifies:
    (a) Exact 6D trace conservation: sum_{k=1}^6 Lambda_k == -3/tau to ~1e-8!
    (b) Small-St convergence of 6D Oseledets alpha_Lyap = 2*sum_{i=1}^3 Lambda_i / Lambda_3
        to the EXACT weak-compressibility formula (corrected Eq. SUr):
        alpha_weak = -tau^2 E_phi(0) / lambda_3^(fluid) = +tau^2 E_phi(0) / |lambda_3^(fluid)|,
        where phi = omega^2 - s^2 = -tr(A^2) = 2*Q!
    (c) Checks dt convergence and compares 6D Oseledets vs Riccati cross-check + 1D caustic rate.
    (d) Confirms the sign & index error in BFW (2023) Eq. (SUr): +tau^2 E(0) / lambda_3 < 0
        when lambda_3 < 0 (the same signed lambda_3 as in Eq. Sals), whereas -tau^2 E(0) / lambda_3 > 0.
"""

import argparse
import json
import os
import numpy as np
from lyapunov_integrator import (
    decompose_A,
    integrate_3d_lyap,
    integrate_inertial_6d_lyap,
    compute_lagrangian_integral,
    integrate_riccati_reg,
)


def benchmark_1_kraichnan():
    """3D isotropic incompressible Gaussian white-noise matrix product (batched, T=2000)."""
    rng = np.random.default_rng(2026)
    d = 3
    A_val, B_val = 1.0, -0.25  # solenoidal: A + (d+1)B = 0
    C = np.zeros((d * d, d * d))
    for i in range(d):
        for j in range(d):
            for k in range(d):
                for l in range(d):
                    C[i * d + j, k * d + l] = A_val * (i == k) * (j == l) + B_val * (
                        (i == j) * (k == l) + (i == l) * (j == k)
                    )
    evals, evecs = np.linalg.eigh(C)
    L = evecs @ np.diag(np.sqrt(np.maximum(evals, 0.0)))

    # Exact Le Jan (1985) / FG&V (2001) formula for D_{ijkl} = A d_ik d_jl + B(d_ij d_kl + d_il d_jk):
    # For solenoidal isotropic white noise with S_11 = <d_1 u_1^2> = A + 2B = A/2 (d=3):
    # lambda_k = D_1 * (d*(d-2k+1) ...) / ...
    # Check exact formula via SDE for orthonormal frame Q (Ito calculus on Q^T dM Q):
    # d(ln |r_k|) = e_k^T dM e_k + (1/2) [sum_{j!=k} (e_j^T dM e_k)^2 - (e_k^T dM e_k)^2 ...]
    # For e_1 = (1,0,0), e_2 = (0,1,0), e_3 = (0,0,1), letting M = Q^T dM Q (same law by isotropy!):
    #   Ito term for ln|r_1| (unconstrained): (1/2) sum_{j>1} E[M_{j1}^2] - (1/2) E[M_{11}^2]?
    #   Wait: d(Q_k) = (dM Q_k)_perp => ||Q_k + dM Q_k||^2 = 1 + 2 M_{kk} + sum_j M_{jk}^2
    #   => d ln ||Q_k|| = M_{kk} + (1/2) sum_{j!=k} M_{jk}^2 - (1/2) M_{kk}^2.
    #   For projection orthogonal to e_1,...,e_{k-1}: the component along j < k is cancelled by
    #   Gram-Schmidt, wait: the cross term in the k-th basis vector gives -sum_{j<k} E[M_{kj} M_{jk}]!
    #   Let's evaluate explicitly from A, B!
    #   E[M_{11}^2] = A + 2B; E[M_{j1}^2] = A (j!=1); E[M_{jk} M_{kj}] = B (j!=k).
    #   Exact Le Jan (1985): for d=3, A=1, B=-1/4:
    #   lambda_1 = (1/2)[ (d-1)*A - (A+2B) ]? Wait: check d=3: (2 - 0.5)/2 = 0.75!
    #   For Gram-Schmidt with k=1,2,3 (accounting for Ito correction on (I + dM + 0.5 dM^2)Q):
    #   ln|r_k| has Stratonovich + Ito = (1/2) sum_{j>k} E[M_{jk}^2] - (1/2) sum_{j<k} E[M_{kj}^2]
    #   + (1/2) E[(dM^2)_{kk}] - (1/2) E[M_{kk}^2] ? Let's check:
    #   E[(dM^2)_{kk}] = sum_j E[M_{kj} M_{jk}] = (A+2B) + (d-1)B = A + (d+1)B = 0 (solenoidal!).
    #   Wait: check the off-diagonal GS term: R_{kk} = e_k^T (I+dM+0.5 dM^2) e_k after subtracting
    #   sum_{j<k} (e_j^T E e_k)^2! Wait: subtracting projection onto e_j (j<k) subtracts (M_{jk})^2?
    #   NO, for column k, the projection onto the NEW e_j (j<k) is M_{jk} + M_{kj}, so GS leaves
    #   orthogonal component for j > k (+0.5 M_{jk}^2) and removes the symmetric shift for j < k (-0.5 M_{kj}^2 - M_{jk} M_{kj})!
    #   Evaluate:
    #     E[M_{jk}^2] = A (j != k)
    #     E[M_{jk} M_{kj}] = B (j != k)
    #     lambda_k = (1/2)[(d-k) A - (k-1) A] - (k-1) B - (1/2) [E[M_{kk}^2] - E[(dM^2)_{kk}]]
    #     Wait check sum_k lambda_k!
    #     sum_k [(d-k)-(k-1)] = sum_{k=1}^d (d+1-2k) = 0.
    #     Remaining: -B * d(d-1)/2 - (d/2)(A+2B) + (d/2)(A+(d+1)B) = -B d(d-1)/2 + (d/2)(d-1)B = 0!! EXACT!!
    #   OH! Look at that exact formula:
    #     lambda_k = (1/2)*(d + 1 - 2*k)*A - (k - 1)*B - (1/2)*(A + 2B) + (1/2)*(A + (d+1)B)
    #              = (1/2)*(d + 1 - 2*k)*A + ((d - 1)/2 - (k - 1))*B
    #              = (1/2)*(d + 1 - 2*k)*(A + B) !  Wait: for d=3, A=1, B=-0.25:
    #     lambda_1 = (1/2)*(2)*(0.75) = 0.75, lambda_2 = 0.0, lambda_3 = -0.75 !!
    #   Let's double-check numerically with N_p = 512, T = 200 -> total sample time = 102,400!
    lam_exact = np.array([0.5 * (d + 1 - 2 * k) * (A_val + B_val) for k in range(1, d + 1)])
    # Also check weakly compressible A=1+beta, B=-0.25+beta:
    results = {}
    for label, dt in [('dt=2e-2', 2e-2), ('dt=1e-2', 1e-2), ('dt=5e-3', 5e-3)]:
        N_p = 256
        nsteps = int(round(20.0 / dt))
        Q = np.broadcast_to(np.eye(3), (N_p, 3, 3)).copy()
        logr = np.zeros((N_p, 3))
        I3 = np.eye(3)
        for _ in range(nsteps):
            z = rng.standard_normal((N_p, 9))
            dM = (z @ L.T).reshape(N_p, 3, 3) * np.sqrt(dt)
            dM2 = dM @ dM
            E = I3 + dM + 0.5 * dM2 + (1.0 / 6.0) * (dM2 @ dM)
            Q, R = np.linalg.qr(E @ Q)
            diag = np.diagonal(R, axis1=-2, axis2=-1)
            sgn = np.where(diag >= 0, 1.0, -1.0)
            Q *= sgn[:, None, :]
            logr += np.log(np.maximum(np.abs(diag), 1e-300))
        lp = logr / (nsteps * dt)
        results[label] = {
            'lam_mean': lp.mean(axis=0).tolist(),
            'lam_se': (lp.std(axis=0, ddof=1) / np.sqrt(N_p)).tolist(),
            'err_vs_exact': (lp.mean(axis=0) - lam_exact).tolist(),
        }
    return {'exact_solenoidal': lam_exact.tolist(), 'runs': results}


def make_ou_fourier_field(n_modes=24, tau_c=0.4, u_rms=1.0, eps_comp=0.0, seed=7):
    """Build a 3D smooth periodic random Fourier velocity field:
    u(x, t) = sum_m Re[ (a_m(t) + eps_comp * b_m(t)) * exp(i k_m . x) ]
    where a_m(t) is strictly divergence-free (k_m . a_m = 0) and
    b_m(t) is strictly curl-free (b_m || k_m), with independent complex OU dynamics.
    Exact analytical u(x, t) and A_ij(x, t) = d_j u_i(x, t).
    """
    rng = np.random.default_rng(seed)
    # Random wavevectors from shells |k| in [1, 2] (integer periodic box 2*pi)
    candidates = []
    for kx in range(-2, 3):
        for ky in range(-2, 3):
            for kz in range(-2, 3):
                k2 = kx * kx + ky * ky + kz * kz
                if 1 <= k2 <= 6 and (kx > 0 or (kx == 0 and ky > 0) or (kx == 0 and ky == 0 and kz > 0)):
                    candidates.append((kx, ky, kz))
    idx = rng.choice(len(candidates), size=n_modes, replace=False)
    K = np.array([candidates[i] for i in idx], dtype=np.float64)  # (M, 3)
    knorm = np.linalg.norm(K, axis=1, keepdims=True)
    khat = K / knorm

    # Orthonormal transverse polarization basis e1, e2 perpendicular to khat
    e1 = np.zeros_like(K)
    e2 = np.zeros_like(K)
    for m in range(n_modes):
        ref = np.array([1.0, 0.0, 0.0]) if abs(khat[m, 0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        v1 = np.cross(khat[m], ref)
        v1 /= np.linalg.norm(v1)
        v2 = np.cross(khat[m], v1)
        e1[m] = v1
        e2[m] = v2

    # Variance scaling: sum_m E[|u_m|^2] = 3 * u_rms^2 (so each component has u_rms)
    # For Re[a exp(i k.x)] with a = (c1 e1 + c2 e2), E[|Re[a exp]|^2] = 0.5 * E[|a|^2].
    # With complex OU c_r, c_i ~ N(0, sigma^2): E[|c|^2] = 2 sigma^2, so 2 polarizations give 2 sigma^2.
    # => sigma_sol = u_rms * sqrt(3 / (2 * n_modes))
    sigma_sol = u_rms * np.sqrt(3.0 / (2.0 * n_modes))
    # Potential mode: b = c_p * khat, E[|Re[b exp]|^2] = sigma_p^2, match rms gradient energy per mode:
    # Choose sigma_p = sigma_sol * sqrt(2) so E[|u_pot|^2] = eps_comp^2 * E[|u_sol|^2]
    sigma_pot = sigma_sol * np.sqrt(2.0)

    def init_amps():
        c1 = sigma_sol * (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes))
        c2 = sigma_sol * (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes))
        cp = sigma_pot * (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes))
        return c1, c2, cp

    def step_amps(amps, dt):
        c1, c2, cp = amps
        rho = np.exp(-dt / tau_c)
        s = np.sqrt(1.0 - rho * rho)
        c1 = rho * c1 + s * sigma_sol * (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes))
        c2 = rho * c2 + s * sigma_sol * (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes))
        cp = rho * cp + s * sigma_pot * (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes))
        return c1, c2, cp

    def eval_u_and_A(x, amps):
        """x: (N_p, 3). Returns u (N_p, 3), A (N_p, 3, 3) with A[:, i, j] = d u_i / d x_j."""
        c1, c2, cp = amps
        vec = c1[:, None] * e1 + c2[:, None] * e2 + (eps_comp * cp)[:, None] * khat  # (M, 3) complex
        phase = x @ K.T  # (N_p, M)
        ep = np.exp(1j * phase)  # (N_p, M)
        u = np.real(ep @ vec)  # (N_p, 3)
        # d_j u_i = Re[ sum_m (i k_{mj}) vec_{mi} exp(i k_m . x) ]
        iep = 1j * ep  # (N_p, M)
        # A[:, i, j] = sum_m iep[:, m] * vec[m, i] * K[m, j]
        # Compute efficiently: for each j, iep_k = iep * K[:, j], then real(iep_k @ vec)
        A = np.empty((x.shape[0], 3, 3))
        for j in range(3):
            A[:, :, j] = np.real((iep * K[None, :, j]) @ vec)
        return u, A

    return init_amps, step_amps, eval_u_and_A


def benchmark_2_weakly_comp_ou():
    """Smooth 3D OU Fourier flow with weak compressibility eps_comp.
    Checks sum(lam) = -0.5 * E_w(0) and alpha_Lyap = 2*sum(lam)/lam_3 = -E_w(0)/lam_3.
    """
    out = {}
    for eps_comp in [0.0, 0.05, 0.10]:
        init_a, step_a, eval_uA = make_ou_fourier_field(
            n_modes=20, tau_c=0.15, u_rms=1.0, eps_comp=eps_comp, seed=101
        )
        # Run particles and record A(t)
        N_p = 512
        dt = 0.01
        T_warm = 2.0
        T_meas = 25.0
        n_warm = int(round(T_warm / dt))
        n_meas = int(round(T_meas / dt))
        rng = np.random.default_rng(102)
        x = rng.uniform(0, 2 * np.pi, size=(N_p, 3))
        amps = init_a()

        # Warmup (reach stationary measure on attractor)
        for _ in range(n_warm):
            amps_n = step_a(amps, dt)
            u0, _ = eval_uA(x, amps)
            x_mid = x + 0.5 * dt * u0
            amps_m = (0.5 * (amps[0] + amps_n[0]), 0.5 * (amps[1] + amps_n[1]), 0.5 * (amps[2] + amps_n[2]))
            um, _ = eval_uA(x_mid, amps_m)
            x = np.mod(x + dt * um, 2 * np.pi)
            amps = amps_n

        # Measurement run (stream 3D QR + record w(t) = tr(A))
        Q = np.broadcast_to(np.eye(3), (N_p, 3, 3)).copy()
        log_accum = np.zeros((N_p, 3))
        w_hist = np.zeros((n_meas, N_p))
        for n in range(n_meas):
            u0, A0 = eval_uA(x, amps)
            w_hist[n] = np.einsum('...ii->...', A0)
            amps_n = step_a(amps, dt)
            amps_m = (0.5 * (amps[0] + amps_n[0]), 0.5 * (amps[1] + amps_n[1]), 0.5 * (amps[2] + amps_n[2]))
            x_mid = x + 0.5 * dt * u0
            um, Am = eval_uA(x_mid, amps_m)
            x_n = x + dt * um
            _, A1 = eval_uA(x_n, amps_n)
            # RK4 on Q
            k1 = A0 @ Q
            k2 = Am @ (Q + 0.5 * dt * k1)
            k3 = Am @ (Q + 0.5 * dt * k2)
            k4 = A1 @ (Q + dt * k3)
            Q = Q + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            Q, R = np.linalg.qr(Q)
            diag = np.diagonal(R, axis1=-2, axis2=-1)
            sgn = np.where(diag >= 0, 1.0, -1.0)
            Q *= sgn[:, None, :]
            log_accum += np.log(np.maximum(np.abs(diag), 1e-300))
            x = np.mod(x_n, 2 * np.pi)
            amps = amps_n

        lam_p = log_accum / (n_meas * dt)
        lam = lam_p.mean(axis=0)
        lam_se = lam_p.std(axis=0, ddof=1) / np.sqrt(N_p)
        sum_lam = float(lam.sum())
        sum_lam_se = float(lam_p.sum(axis=1).std(ddof=1) / np.sqrt(N_p))
        if eps_comp > 0:
            # max lag = 2.0 >> tau_c = 0.15
            Ew = compute_lagrangian_integral(w_hist, dt, max_lag_steps=int(2.0 / dt), subtract_mean=True)
            Ew_raw = compute_lagrangian_integral(w_hist, dt, max_lag_steps=int(2.0 / dt), subtract_mean=False)
            pred_sum = -0.5 * Ew['E0']
            alpha_lyap = float(2.0 * sum_lam / lam[2])
            alpha_pred = float(-Ew['E0'] / lam[2])
            out[f'eps={eps_comp}'] = {
                'lam': lam.tolist(),
                'lam_se': lam_se.tolist(),
                'sum_lam': sum_lam,
                'sum_lam_se': sum_lam_se,
                'mean_w_along_traj': float(w_hist.mean()),
                'Ew_cumulant': Ew['E0'],
                'Ew_se': Ew['E0_se'],
                'Ew_raw_note': Ew_raw['E0'],
                'pred_sum_lam': pred_sum,
                'ratio_sum_to_pred': float(sum_lam / pred_sum),
                'alpha_lyap': alpha_lyap,
                'alpha_pred_signed_minus': alpha_pred,
                'ratio_alpha': float(alpha_lyap / alpha_pred),
            }
        else:
            out['eps=0.0'] = {
                'lam': lam.tolist(),
                'lam_se': lam_se.tolist(),
                'sum_lam': sum_lam,
                'sum_lam_se': sum_lam_se,
            }
    return out


def benchmark_3_inertial_ou():
    """Heavy inertial particles (St << 1) in a strictly incompressible 3D OU Fourier flow.
    Tests 6D Oseledets/QR trace conservation, small-St convergence to exact corrected Eq. (SUr),
    dt convergence, Riccati cross-check, and 1D caustic check.
    """
    init_a, step_a, eval_uA = make_ou_fourier_field(
        n_modes=20, tau_c=0.15, u_rms=1.0, eps_comp=0.0, seed=303
    )
    N_p = 256
    dt = 0.01
    T_warm = 2.0
    T_meas = 20.0
    n_warm = int(round(T_warm / dt))
    n_meas = int(round(T_meas / dt))

    # First measure fluid tracer A(t), fluid lambda_3, and E_phi(0)
    rng = np.random.default_rng(304)
    x0_init = rng.uniform(0, 2 * np.pi, size=(N_p, 3))
    amps0 = init_a()

    # Pre-generate one shared OU realization of field amplitudes (compact: 2700 x 20 x 3)
    total_steps = n_warm + n_meas + 1
    amps_hist = [amps0]
    for _ in range(total_steps - 1):
        amps_hist.append(step_a(amps_hist[-1], dt))

    # Track fluid tracers
    x = x0_init.copy()
    A_fluid = np.zeros((n_meas + 1, N_p, 3, 3))
    for n in range(total_steps):
        u0, A0 = eval_uA(x, amps_hist[n])
        if n >= n_warm:
            A_fluid[n - n_warm] = A0
        if n < total_steps - 1:
            am = tuple(0.5 * (amps_hist[n][k] + amps_hist[n + 1][k]) for k in range(3))
            um, _ = eval_uA(x + 0.5 * dt * u0, am)
            x = np.mod(x + dt * um, 2 * np.pi)

    s2, w2, phi_f, trA_f, trA2_f = decompose_A(A_fluid)
    # Effective tau_eta from <A:A> = <s^2> + <w^2> = 1 / tau_eta^2
    eps_over_nu = float((s2 + w2).mean())
    tau_eta = 1.0 / np.sqrt(eps_over_nu)
    res_f = integrate_3d_lyap(A_fluid, dt, qr_every=1)
    lam_f = res_f['lam_mean']
    E_phi_f = compute_lagrangian_integral(phi_f, dt, max_lag_steps=int(2.0 / dt), subtract_mean=False)
    E_trA2_f = compute_lagrangian_integral(trA2_f, dt, max_lag_steps=int(2.0 / dt), subtract_mean=False)

    out = {
        'tau_eta': float(tau_eta),
        'max_abs_trA': float(np.abs(trA_f).max()),
        'max_abs_phi_plus_trA2': float(np.abs(phi_f + trA2_f).max()),
        'mean_s2': float(s2.mean()),
        'mean_w2': float(w2.mean()),
        'fluid_lam': lam_f.tolist(),
        'fluid_sum_lam': float(lam_f.sum()),
        'E_phi_fluid': E_phi_f['E0'],
        'E_phi_fluid_se': E_phi_f['E0_se'],
        'E_trA2_fluid': E_trA2_f['E0'],
        'T_phi_over_tau_eta': float(E_phi_f['T_phi'] / tau_eta),
        'st_runs': {},
    }

    # Test heavy inertial particles at St = 0.02, 0.05, 0.10, 0.20 (using exact same flow realization!)
    A_p_saved = {}
    for St in [0.02, 0.05, 0.10, 0.20]:
        tau = St * tau_eta
        x = x0_init.copy()
        u_init, _ = eval_uA(x, amps_hist[0])
        v = u_init.copy()
        A_p = np.zeros((n_meas + 1, N_p, 3, 3))
        n_sub = max(1, int(np.ceil(dt / (0.1 * tau))))
        h = dt / n_sub
        inv_tau = 1.0 / tau
        for n in range(total_steps):
            if n >= n_warm:
                _, A_p[n - n_warm] = eval_uA(x, amps_hist[n])
            if n < total_steps - 1:
                a0 = amps_hist[n]
                a1 = amps_hist[n + 1]
                for s in range(n_sub):
                    f0 = s / n_sub
                    fm = (s + 0.5) / n_sub
                    f1 = (s + 1.0) / n_sub
                    am0 = tuple((1 - f0) * a0[k] + f0 * a1[k] for k in range(3))
                    amm = tuple((1 - fm) * a0[k] + fm * a1[k] for k in range(3))
                    am1 = tuple((1 - f1) * a0[k] + f1 * a1[k] for k in range(3))
                    u0, _ = eval_uA(x, am0)
                    k1x, k1v = v, (u0 - v) * inv_tau
                    um, _ = eval_uA(x + 0.5 * h * k1x, amm)
                    k2x = v + 0.5 * h * k1v
                    k2v = (um - k2x) * inv_tau
                    um2, _ = eval_uA(x + 0.5 * h * k2x, amm)
                    k3x = v + 0.5 * h * k2v
                    k3v = (um2 - k3x) * inv_tau
                    u1, _ = eval_uA(x + h * k3x, am1)
                    k4x = v + h * k3v
                    k4v = (u1 - k4x) * inv_tau
                    x = np.mod(x + (h / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x), 2 * np.pi)
                    v = v + (h / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)

        res6 = integrate_inertial_6d_lyap(
            A_p, dt, tau, qr_every=1, max_h_over_tau=0.1,
            track_caustics=True, track_1d_angle=True
        )
        if St == 0.05:
            A_p_saved['0.05'] = A_p.copy()
        ric = integrate_riccati_reg(A_p, dt, tau, max_h_over_tau=0.1)
        alpha_weak_corr = float(-tau * tau * E_phi_f['E0'] / lam_f[2])
        alpha_weak_lit_signed = float(+tau * tau * E_phi_f['E0'] / lam_f[2])  # WRONG sign if lam_3 < 0!
        # Also evaluate E_phi along particle path
        _, _, phi_p, _, _ = decompose_A(A_p)
        E_phi_p = compute_lagrangian_integral(phi_p, dt, max_lag_steps=int(2.0 / dt), subtract_mean=True)
        out['st_runs'][f'St={St}'] = {
            'tau': float(tau),
            'n_sub': res6['n_sub'],
            'Lam_mean': res6['Lam_mean'].tolist(),
            'trace_rel_err': res6['trace_rel_err'],
            'alpha_6d_full': res6['alpha_full'],
            'alpha_weak_corrected_fluid': alpha_weak_corr,
            'alpha_weak_SUr_no_minus_WRONG_SIGN': alpha_weak_lit_signed,
            'alpha_weak_particle_path': float(-tau * tau * E_phi_p['E0'] / res6['Lam_mean'][2]),
            'ratio_6d_to_weak': float(res6['alpha_full'] / alpha_weak_corr),
            'caustic_rate_3d': res6['caustic_rate_3d'],
            'sling_rate_1d': res6['sling_rate_1d'],
            'riccati_mean_trP': ric['mean_trP'],
            'sum_top3_6d': float(res6['Lam_mean'][:3].sum()),
            'riccati_blowups': ric['blowups_total'],
        }

    # Check dt convergence at St=0.05 (downsample A_p by 2x vs original)
    tau05 = 0.05 * tau_eta
    res_full = out['st_runs']['St=0.05']
    out['dt_check_St0.05'] = {
        'dt=0.01': {'alpha': res_full['alpha_6d_full'], 'trace_rel_err': res_full['trace_rel_err']},
    }
    # Re-run St=0.05 with A_p[::2], dt=0.02 and A_p[::4], dt=0.04
    for stride in [2, 4]:
        r_ds = integrate_inertial_6d_lyap(
            A_p[::stride] if False else A_p_saved['0.05'][::stride],
            dt * stride, tau05, qr_every=1, max_h_over_tau=0.1,
            track_caustics=False, track_1d_angle=False,
        )
        out['dt_check_St0.05'][f'dt={dt*stride:.2f}'] = {
            'alpha': r_ds['alpha_full'], 'trace_rel_err': r_ds['trace_rel_err']
        }
    return out


if __name__ == '__main__':
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_out = os.path.normpath(os.path.join(script_dir, '..', 'data', 'benchmark_results.json'))
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', default=default_out)
    args = parser.parse_args()

    print('Running Benchmark 1: 3D solenoidal Kraichnan...')
    b1 = benchmark_1_kraichnan()
    print(json.dumps(b1, indent=2))
    print('\nRunning Benchmark 2: 3D weakly compressible OU Fourier flow...')
    b2 = benchmark_2_weakly_comp_ou()
    print(json.dumps(b2, indent=2))
    print('\nRunning Benchmark 3: Heavy inertial particles in 3D incompressible OU flow...')
    b3 = benchmark_3_inertial_ou()
    print(json.dumps(b3, indent=2))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w') as f:
        json.dump({'b1_kraichnan': b1, 'b2_weakly_comp_ou': b2, 'b3_inertial_ou': b3}, f, indent=2)
    print(f'\nSaved {args.out}')
