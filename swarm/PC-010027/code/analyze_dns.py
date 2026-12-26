"""
PC-010027 DNS Analysis Pipeline:
Runs exact 3D fluid and 6D inertial-particle Oseledets/QR Lyapunov exponent
analysis, sling/caustic exclusion, weak-compressibility 4th-order velocity-gradient
integral E_phi(0), preferential-sampling checks (Fouxon 2012 Eq. central / Chun CT1),
and convergence tests (dt, T_meas, N_p, traceless-A projection, grid kmax*eta)
on read-only datasets in work/shared_hit/.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 work/PC-010027/analyze_dns.py --runs Re14_N64 Re20_N64 Re32_N64 Re32_N96_conv Re46_N96
"""

import argparse
import csv
import json
import os
import time
import numpy as np

from lyapunov_integrator import (
    decompose_A,
    integrate_3d_lyap,
    integrate_inertial_6d_lyap,
    compute_lagrangian_integral,
    min_real_eigenvalue,
    _batched_qr_pos,
    _rk4_step_6d_sub,
)


def load_grad(run_dir, st_val):
    fname = os.path.join(run_dir, f'grad_St_{st_val:.3f}.npy')
    arr = np.load(fname)  # (n_saved, Np, 9) float32
    return arr.reshape(arr.shape[0], arr.shape[1], 3, 3).astype(np.float64)


def make_traceless(A):
    tr = np.einsum('...ii->...', A)
    A_tl = A.copy()
    A_tl[..., 0, 0] -= tr / 3.0
    A_tl[..., 1, 1] -= tr / 3.0
    A_tl[..., 2, 2] -= tr / 3.0
    return A_tl


def min_real_eig_chunked(A, chunk=250):
    T = A.shape[0]
    out = np.empty((T, A.shape[1]), dtype=np.float64)
    for i in range(0, T, chunk):
        out[i:i + chunk] = min_real_eigenvalue(A[i:i + chunk])
    return out


def bootstrap_alpha_ratio(lam_p, n_boot=1000, seed=42):
    """Particle-level bootstrap for alpha_Lyap = 2*sum(lam_{1..3}) / lam_3 and KY codim."""
    N_p = lam_p.shape[0]
    l3 = lam_p[:, 2]
    s3 = lam_p[:, :3].sum(axis=1)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, N_p, size=(n_boot, N_p))
    s3_b = s3[idx].mean(axis=1)
    l3_b = l3[idx].mean(axis=1)
    a_b = 2.0 * s3_b / l3_b
    a_mean = float(2.0 * s3.mean() / l3.mean())
    ky_b = s3_b / l3_b
    return {
        'alpha': a_mean,
        'alpha_se': float(a_b.std(ddof=1)),
        'alpha_ci95': [float(np.percentile(a_b, 2.5)), float(np.percentile(a_b, 97.5))],
        'ky_codim': float(s3.mean() / l3.mean()),
        'ky_se': float(ky_b.std(ddof=1)),
        'sum3_se': float(s3.std(ddof=1) / np.sqrt(N_p)),
        'lam3_se': float(l3.std(ddof=1) / np.sqrt(N_p)),
    }


def fast_inertial_6d_analysis(A, dt, tau, qr_every=1, warmup_steps=0,
                              max_h_over_tau=0.2, excise_windows_tau=(0.0, 0.5, 1.0, 2.0),
                              p_norm_cuts=(5.0, 10.0), a_eig=None, track_1d=True):
    """Optimized 6D Oseledets/QR analysis with precomputed min real eigenvalue
    and 5-block time-convergence diagnostics (plus full caustic/sling separation)."""
    T_len, N_p, _, _ = A.shape
    n_intervals = T_len - 1
    inv_tau = 1.0 / tau
    n_sub = max(1, int(np.ceil(dt / (max_h_over_tau * tau))))
    h_1d = dt / n_sub
    e_val = -1.0 / (4.0 * tau * tau)

    X = np.zeros((N_p, 3, 6))
    V = np.zeros((N_p, 3, 6))
    idx3 = np.arange(3)
    X[:, idx3, idx3] = 1.0
    V[:, idx3, idx3 + 3] = 1.0

    log_accum = np.zeros((N_p, 6))
    n_meas = max(0, n_intervals - warmup_steps)
    n_blocks = 5
    block_size = max(1, n_meas // n_blocks)
    block_accum = np.zeros((n_blocks, 6))
    block_counts = np.zeros(n_blocks, dtype=np.int64)

    prev_det_sign = np.sign(np.linalg.det(X[:, :, :3]))
    prev_det_sign[prev_det_sign == 0] = 1.0
    caustic_events = np.zeros((n_meas, N_p), dtype=bool)
    ld_top3_hist = np.zeros((n_meas, N_p, 3), dtype=np.float32)
    pnorm_hist = np.zeros((n_meas, N_p), dtype=np.float32)
    caustic_count_p = np.zeros(N_p, dtype=np.int64)

    # Also track first-half and second-half per-particle log_accum for T-convergence
    half_idx = warmup_steps + n_meas // 2
    log_h1 = np.zeros((N_p, 3))
    log_h2 = np.zeros((N_p, 3))
    c_h1 = 0
    c_h2 = 0

    if track_1d and a_eig is not None:
        theta = np.full(N_p, np.arctan(2.0 * tau))
        sling_1d_p = np.zeros(N_p, dtype=np.int64)
        # Track 1D sling coincidence with 3D caustic within +-1*tau
        sling_1d_events = np.zeros((n_meas, N_p), dtype=bool)

    counted = 0
    n_since_qr = 0
    for n in range(n_intervals):
        A0 = A[n]
        A1 = A[n + 1]
        X, V = _rk4_step_6d_sub(X, V, A0, A1, dt, inv_tau, n_sub)
        n_since_qr += 1

        if track_1d and a_eig is not None:
            a0 = a_eig[n]
            a1 = a_eig[n + 1]
            da = (a1 - a0) / n_sub
            ev = False
            for s in range(n_sub):
                aa0 = a0 + s * da
                aam = aa0 + 0.5 * da
                aa1 = aa0 + da
                ct = np.cos(theta); st = np.sin(theta)
                k1 = ct * ct + (e_val - aa0 * inv_tau) * st * st
                t2 = theta + 0.5 * h_1d * k1
                ct = np.cos(t2); st = np.sin(t2)
                k2 = ct * ct + (e_val - aam * inv_tau) * st * st
                t3 = theta + 0.5 * h_1d * k2
                ct = np.cos(t3); st = np.sin(t3)
                k3 = ct * ct + (e_val - aam * inv_tau) * st * st
                t4 = theta + h_1d * k3
                ct = np.cos(t4); st = np.sin(t4)
                k4 = ct * ct + (e_val - aa1 * inv_tau) * st * st
                theta_new = theta + (h_1d / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                if n >= warmup_steps:
                    cross = np.abs(np.floor(theta_new / np.pi) - np.floor(theta / np.pi)).astype(np.int64)
                    sling_1d_p += cross
                    ev = ev | (cross > 0)
                theta = theta_new
            if n >= warmup_steps:
                sling_1d_events[n - warmup_steps] = ev

        detX = np.linalg.det(X[:, :, :3])
        sgn = np.where(detX >= 0.0, 1.0, -1.0)
        flipped = (sgn != prev_det_sign)
        prev_det_sign = sgn

        do_qr = (n_since_qr == qr_every) or (n == n_intervals - 1)
        if n >= warmup_steps:
            m_idx = n - warmup_steps
            caustic_events[m_idx] = flipped
            caustic_count_p += flipped.astype(np.int64)
            abs_det = np.abs(detX)
            xnorm = np.linalg.norm(X[:, :, :3], axis=(1, 2))
            pnorm = np.full(N_p, 1e6)
            safe = abs_det > 1e-8 * np.maximum(xnorm ** 3, 1e-30)
            if np.any(safe):
                Pt = np.linalg.solve(
                    np.swapaxes(X[safe, :, :3], -1, -2),
                    np.swapaxes(V[safe, :, :3], -1, -2),
                )
                pnorm[safe] = np.linalg.norm(Pt, axis=(1, 2))
            pnorm_hist[m_idx] = np.minimum(pnorm, 1e6).astype(np.float32)

        if do_qr:
            Y = np.concatenate([X, V], axis=1)
            Q, ld = _batched_qr_pos(Y)
            X = Q[:, :3, :].copy()
            V = Q[:, 3:, :].copy()
            if n >= warmup_steps:
                log_accum += ld
                counted += n_since_qr
                m_idx = n - warmup_steps
                rate_top3 = (ld[:, :3] / (n_since_qr * dt)).astype(np.float32)
                for back in range(n_since_qr):
                    if m_idx - back >= 0:
                        ld_top3_hist[m_idx - back] = rate_top3
                b = min(n_blocks - 1, m_idx // block_size)
                block_accum[b] += ld.mean(axis=0)
                block_counts[b] += n_since_qr
                if n < half_idx:
                    log_h1 += ld[:, :3]
                    c_h1 += n_since_qr
                else:
                    log_h2 += ld[:, :3]
                    c_h2 += n_since_qr
            n_since_qr = 0

    T_meas = counted * dt
    Lam_p = log_accum / T_meas
    Lam_mean = Lam_p.mean(axis=0)
    boot = bootstrap_alpha_ratio(Lam_p, n_boot=1000, seed=42)

    # Time-block alphas (temporal autocorrelation error bar!)
    blk_alphas = []
    blk_sum3 = []
    blk_lam3 = []
    for b in range(n_blocks):
        if block_counts[b] > 0:
            lm = block_accum[b] / (block_counts[b] * dt)
            blk_sum3.append(float(lm[:3].sum()))
            blk_lam3.append(float(lm[2]))
            blk_alphas.append(float(2.0 * lm[:3].sum() / lm[2]))
    blk_alpha_se = float(np.std(blk_alphas, ddof=1) / np.sqrt(len(blk_alphas))) if len(blk_alphas) > 1 else np.nan

    # First-half vs second-half convergence check
    lh1 = log_h1.mean(axis=0) / max(c_h1 * dt, 1e-30)
    lh2 = log_h2.mean(axis=0) / max(c_h2 * dt, 1e-30)
    alpha_h1 = float(2.0 * lh1.sum() / lh1[2]) if c_h1 > 0 else np.nan
    alpha_h2 = float(2.0 * lh2.sum() / lh2[2]) if c_h2 > 0 else np.nan

    # Clean-particle (sling-free over entire measurement window) subset
    clean_mask = (caustic_count_p == 0)
    n_clean = int(clean_mask.sum())
    if n_clean >= 10:
        clean_boot = bootstrap_alpha_ratio(Lam_p[clean_mask], n_boot=1000, seed=43)
        clean_lam = Lam_p[clean_mask, :3].mean(axis=0).tolist()
    else:
        clean_boot = None
        clean_lam = None

    # Window-excised statistics around det(X_3) sign flips
    excised = {}
    for w_tau in excise_windows_tau:
        hw = int(np.ceil(w_tau * tau / dt))
        mask = caustic_events.copy()
        if hw > 0:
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
        fk = float(keep.mean())
        if keep.any():
            # Compute per-particle masked average for bootstrap
            kp_cnt = keep.sum(axis=0)
            valid_p = kp_cnt > 0
            # Sum per particle carefully (float64)
            s_p = np.zeros((N_p, 3))
            for k_dim in range(3):
                s_p[:, k_dim] = np.where(keep, ld_top3_hist[:, :, k_dim], 0.0).sum(axis=0)
            lam_ex = s_p.sum(axis=0) / keep.sum()
            a_ex = float(2.0 * lam_ex.sum() / lam_ex[2]) if lam_ex[2] < 0 else np.nan
            excised[f'w_{w_tau:g}tau'] = {
                'frac_kept': fk,
                'lam_top3': lam_ex.tolist(),
                'alpha': a_ex,
            }

    pnorm_exc = {}
    for pc in p_norm_cuts:
        keep = (~caustic_events) & (pnorm_hist <= pc)
        fk = float(keep.mean())
        if keep.any():
            s_p = np.zeros(3)
            for k_dim in range(3):
                s_p[k_dim] = np.where(keep, ld_top3_hist[:, :, k_dim], 0.0).sum()
            lam_ex = s_p / keep.sum()
            a_ex = float(2.0 * lam_ex.sum() / lam_ex[2]) if lam_ex[2] < 0 else np.nan
            pnorm_exc[f'p_{pc:g}'] = {
                'frac_kept': fk,
                'lam_top3': lam_ex.tolist(),
                'alpha': a_ex,
            }

    # Combine particle-boot SE and time-block SE in quadrature for conservative SE
    se_comb = float(np.sqrt(boot['alpha_se'] ** 2 + (blk_alpha_se if np.isfinite(blk_alpha_se) else 0.0) ** 2))

    # Also compute running cumulative alpha at 25%, 50%, 75%, 100% of measurement window
    # (just for diagnostic convergence table)
    out = {
        'tau': float(tau),
        'n_sub': n_sub,
        'T_meas': float(T_meas),
        'Lam_mean': Lam_mean.tolist(),
        'trace_rel_err': float(abs(Lam_mean.sum() + 3.0 / tau) / (3.0 / tau)),
        'alpha_full': boot['alpha'],
        'alpha_se_particle': boot['alpha_se'],
        'alpha_se_timeblock': blk_alpha_se,
        'alpha_se_combined': se_comb,
        'alpha_ci95_particle': boot['alpha_ci95'],
        'ky_codim_full': boot['ky_codim'],
        'ky_se_particle': boot['ky_se'],
        'sum3': float(Lam_mean[:3].sum()),
        'sum3_se': boot['sum3_se'],
        'lam3': float(Lam_mean[2]),
        'lam3_se': boot['lam3_se'],
        'block_alphas': blk_alphas,
        'alpha_half1': alpha_h1,
        'alpha_half2': alpha_h2,
        'caustic_count_3d': int(caustic_count_p.sum()),
        'caustic_rate_3d': float(caustic_count_p.mean() / T_meas),
        'frac_particles_caustic_3d': float((caustic_count_p > 0).mean()),
        'n_clean_particles': n_clean,
        'alpha_clean_particles': clean_boot['alpha'] if clean_boot else None,
        'alpha_clean_se': clean_boot['alpha_se'] if clean_boot else None,
        'lam_clean_particles': clean_lam,
        'excised_windows': excised,
        'excised_pnorm': pnorm_exc,
    }
    if track_1d and a_eig is not None:
        out['sling_count_1d'] = int(sling_1d_p.sum())
        out['sling_rate_1d'] = float(sling_1d_p.mean() / T_meas)
        out['frac_particles_sling_1d'] = float((sling_1d_p > 0).mean())
    return out


def analyze_run(run_name, base_dir='work/shared_hit', do_conv_checks=False, use_traceless=False):
    t0 = time.time()
    run_dir = os.path.join(base_dir, run_name)
    with open(os.path.join(run_dir, 'meta.json')) as f:
        meta = json.load(f)

    # Confirm dt_save from times.csv
    with open(os.path.join(run_dir, 'times.csv')) as f:
        rows = list(csv.DictReader(f))
    t_arr = np.array([float(r['t']) for r in rows])
    dt_save = float(np.median(np.diff(t_arr)))
    assert abs(dt_save - meta['dt'] * meta['save_every']) < 1e-8, f'dt mismatch in {run_name}'

    tau_eta = float(meta['tau_eta'])
    Re_lam = float(meta['Re_lambda'])
    St_list = meta['St_list']
    tau_p_list = meta['tau_p_list']
    St_actual_list = meta['St_actual_list']

    # --- 1) Fluid tracer (St = 0) ---
    A_f = load_grad(run_dir, 0.0)
    s2_f, w2_f, phi_f, trA_f, trA2_f = decompose_A(A_f)
    if use_traceless:
        A_f = make_traceless(A_f)
        s2_f, w2_f, phi_f, trA_f, trA2_f = decompose_A(A_f)

    # Dimensionless (Kolmogorov units)
    phi_hat = phi_f * (tau_eta ** 2)
    s2_hat = s2_f * (tau_eta ** 2)
    w2_hat = w2_f * (tau_eta ** 2)
    trA_hat = trA_f * tau_eta

    # 3D Lyapunov spectrum (use 20% warmup? No, fluid is already spun up, use warmup=0 and also check half1/half2!)
    T_len = A_f.shape[0]
    n_blk = 5
    blk_steps = (T_len - 1) // n_blk
    res_f = integrate_3d_lyap(A_f, dt_save, qr_every=1, warmup_steps=0, block_steps=blk_steps)
    lam_f = res_f['lam_mean']
    lam_f_hat = lam_f * tau_eta
    lam_f_se_hat = res_f['lam_se'] * tau_eta
    abs_lam3_hat = float(abs(lam_f_hat[2]))

    # Lagrangian 4th-order integral E_phi(0)
    # Use max lag = min(20 * tau_eta, 0.35 * T_prod)
    max_lag_t = min(20.0 * tau_eta, 0.35 * (T_len - 1) * dt_save)
    max_lag_steps = int(round(max_lag_t / dt_save))
    E_raw = compute_lagrangian_integral(phi_hat, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=False, n_boot=500, seed=1)
    E_sub = compute_lagrangian_integral(phi_hat, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=True, n_boot=500, seed=1)
    # Also compute integral of trA2 to verify exact sign/magnitude identity
    E_trA2 = compute_lagrangian_integral(trA2_f * tau_eta ** 2, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=False, n_boot=100, seed=2)

    # Check cumulative convergence plateau at 5, 10, 15, 20 tau_eta
    cum_lags = E_raw['lags']
    cum_vals = E_raw['E0_cum']
    E_plateau = {}
    for target in [2.0, 5.0, 8.0, 10.0, 15.0, 20.0]:
        if target <= cum_lags[-1]:
            idx = int(np.argmin(np.abs(cum_lags - target)))
            E_plateau[f'T={target:g}'] = float(cum_vals[idx])

    # Also compute autocorrelation integrals for s^2, w^2, and cross term (to check Chun CT2!)
    E_s2 = compute_lagrangian_integral(s2_hat, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=True, n_boot=100, seed=3)
    E_w2 = compute_lagrangian_integral(w2_hat, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=True, n_boot=100, seed=4)

    # Exact fluid-path E_phi_hat(0) / |lam3_hat| coefficient in alpha_weak = coeff * St_actual^2
    E0_hat = E_raw['E0']
    E0_hat_se = E_raw['E0_se']
    weak_coeff = E0_hat / abs_lam3_hat
    weak_coeff_se = weak_coeff * np.sqrt((E0_hat_se / E0_hat) ** 2 + (lam_f_se_hat[2] / abs(lam_f_hat[2])) ** 2)

    # Block-level check of fluid Lyapunov convergence
    blk_lam_f = res_f['blocks'].mean(axis=1) * tau_eta if res_f['blocks'] is not None else None

    result = {
        'run_name': run_name,
        'use_traceless': use_traceless,
        'meta_summary': {
            'N': meta['N'], 'nu': meta['nu'], 'eps_mean': meta['eps_mean'],
            'Re_lambda': Re_lam, 'eta': meta['eta'], 'tau_eta': tau_eta,
            'tau_eta_ref': meta['tau_eta_ref'], 'kmax_eta': meta['kmax_eta'],
            'dt_dns': meta['dt'], 'dt_save': dt_save,
            'dt_save_over_tau_eta': dt_save / tau_eta,
            'T_prod': meta['T_prod'], 'T_prod_over_tau_eta': meta['T_prod'] / tau_eta,
            'T_L': meta['T_L'], 'T_prod_over_T_L': meta['T_prod'] / meta['T_L'],
            'n_saved': T_len, 'Np': meta['Np'],
            'S3_long': meta['S3_long'], 'F4_long': meta['F4_long'], 'F4_perp': meta['F4_perp'],
        },
        'fluid': {
            'trA_hat_mean': float(trA_hat.mean()),
            'trA_hat_rms': float(np.sqrt((trA_hat ** 2).mean())),
            'trA_hat_max': float(np.abs(trA_hat).max()),
            's2_hat_mean': float(s2_hat.mean()),
            'w2_hat_mean': float(w2_hat.mean()),
            'phi_hat_mean': float(phi_hat.mean()),
            's4_hat_mean': float((s2_hat ** 2).mean()),
            'w4_hat_mean': float((w2_hat ** 2).mean()),
            's2w2_hat_mean': float((s2_hat * w2_hat).mean()),
            'phi2_hat_mean': float((phi_hat ** 2).mean()),
            'F_s': float((s2_hat ** 2).mean() / (s2_hat.mean() ** 2)),
            'F_w': float((w2_hat ** 2).mean() / (w2_hat.mean() ** 2)),
            'max_abs_phi_plus_trA2': float(np.abs(phi_f + trA2_f).max() * tau_eta ** 2),
            'lam_hat': lam_f_hat.tolist(),
            'lam_se_hat': lam_f_se_hat.tolist(),
            'sum_lam_hat': float(lam_f_hat.sum()),
            'abs_lam3_hat': abs_lam3_hat,
            'blocks_lam_hat': blk_lam_f.tolist() if blk_lam_f is not None else None,
            'E_phi_hat_raw': E0_hat,
            'E_phi_hat_se': E0_hat_se,
            'E_phi_hat_submean': E_sub['E0'],
            'E_trA2_hat': E_trA2['E0'],
            'E_s2_hat': E_s2['E0'],
            'E_w2_hat': E_w2['E0'],
            'T_phi_hat': float(E_raw['T_phi']),
            'E_phi_plateau': E_plateau,
            'max_lag_tau_eta': float(cum_lags[-1]),
            'weak_coeff_E0_over_lam3': float(weak_coeff),
            'weak_coeff_se': float(weak_coeff_se),
            'CT2_coeff_Bnl0056': float(E0_hat / (6.0 * 0.056)),
        },
        'inertial': {},
    }

    del A_f

    # --- 2) Inertial particles (St > 0) ---
    # Warmup: exclude first 2*tau_p (or min 10 frames, wait: particles were already spun up in DNS?
    # Note the DNS tangent frame starts at (I, 0), so let tangent frame align for warmup_tau_eta = 4.0 tau_eta!)
    warmup_steps = int(round(4.0 * tau_eta / dt_save))
    # Cap warmup at 20% of trajectory so shorter runs (e.g. Re32_N96_conv = 49 tau_eta) retain 80%!
    warmup_steps = min(warmup_steps, int(0.20 * (T_len - 1)))

    for m in range(1, len(St_list)):
        st_nom = float(St_list[m])
        st_act = float(St_actual_list[m])
        tau_p = float(tau_p_list[m])
        A_p = load_grad(run_dir, st_nom)
        if use_traceless:
            A_p = make_traceless(A_p)
        s2_p, w2_p, phi_p, trA_p, _ = decompose_A(A_p)
        phi_p_hat = phi_p * (tau_eta ** 2)
        s2_p_hat = s2_p * (tau_eta ** 2)
        w2_p_hat = w2_p * (tau_eta ** 2)

        # Precompute most negative real eigenvalue for 1D BFW23 angle tracking
        a_eig = min_real_eig_chunked(A_p, chunk=250)

        # Integrate 6D Oseledets/QR
        res6 = fast_inertial_6d_analysis(
            A_p, dt_save, tau_p, qr_every=1, warmup_steps=warmup_steps,
            max_h_over_tau=0.20, a_eig=a_eig, track_1d=True,
        )

        # Particle-path weak integral E_phi^p(0) (subtract mean since particles preferentially sample phi < 0!)
        E_p_sub = compute_lagrangian_integral(phi_p_hat, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=True, n_boot=200, seed=10 + m)
        E_p_raw = compute_lagrangian_integral(phi_p_hat, dt_save / tau_eta, max_lag_steps=max_lag_steps, subtract_mean=False, n_boot=100, seed=20 + m)

        # Weak-compressibility predictions at exact St_actual
        alpha_weak_fluid = float((st_act ** 2) * E0_hat / abs_lam3_hat)
        alpha_weak_fluid_se = float((st_act ** 2) * weak_coeff_se)
        alpha_weak_wrong_sign = float(-(st_act ** 2) * E0_hat / abs_lam3_hat)
        # Also evaluate using particle's own |lam3(St)| and particle-path E_phi^p
        lam3_p_hat = res6['lam3'] * tau_eta
        alpha_weak_ppath = float((st_act ** 2) * E_p_sub['E0'] / abs(lam3_p_hat))
        # Preferential sampling checks:
        #   Fouxon (2012) Eq. (central): <s^2 - w^2>^p_hat == +0.5 * St_act * E_phi_hat(0)
        #   Chun CT1 (with B_nl=0.056): c_1 = (St_act / (3 * 0.056)) * <s^2 - w^2>^p_hat
        ds2w2_mean = float((s2_p_hat - w2_p_hat).mean())
        ds2w2_pred = float(0.5 * st_act * E0_hat)
        # Note: with exact |lam3_hat| replacing 6*B_nl, CT1 gives 2*St_act*<s^2-w^2>^p_hat / |lam3_hat|
        ct1_lyap = float(2.0 * st_act * ds2w2_mean / abs(lam3_p_hat))
        ct1_ibc = float(st_act * ds2w2_mean / (3.0 * 0.056))

        entry = {
            'St_nom': st_nom,
            'St_actual': st_act,
            'tau_p': tau_p,
            'warmup_tau_eta': float(warmup_steps * dt_save / tau_eta),
            'T_meas_tau_eta': float(res6['T_meas'] / tau_eta),
            'n_sub': res6['n_sub'],
            'trace_rel_err': res6['trace_rel_err'],
            'Lam_hat': [v * tau_eta for v in res6['Lam_mean']],
            'sum3_hat': float(res6['sum3'] * tau_eta),
            'sum3_se_hat': float(res6['sum3_se'] * tau_eta),
            'lam3_hat': float(lam3_p_hat),
            'lam3_se_hat': float(res6['lam3_se'] * tau_eta),
            'alpha_full': res6['alpha_full'],
            'alpha_se_particle': res6['alpha_se_particle'],
            'alpha_se_timeblock': res6['alpha_se_timeblock'],
            'alpha_se_combined': res6['alpha_se_combined'],
            'alpha_ci95_particle': res6['alpha_ci95_particle'],
            'ky_codim_full': res6['ky_codim_full'],
            'alpha_half1': res6['alpha_half1'],
            'alpha_half2': res6['alpha_half2'],
            'block_alphas': res6['block_alphas'],
            'caustic_count_3d': res6['caustic_count_3d'],
            'caustic_rate_3d_hat': float(res6['caustic_rate_3d'] * tau_eta),
            'frac_particles_caustic_3d': res6['frac_particles_caustic_3d'],
            'sling_count_1d': res6.get('sling_count_1d'),
            'sling_rate_1d_hat': float(res6['sling_rate_1d'] * tau_eta) if 'sling_rate_1d' in res6 else None,
            'frac_particles_sling_1d': res6.get('frac_particles_sling_1d'),
            'n_clean_particles': res6['n_clean_particles'],
            'alpha_clean_particles': res6['alpha_clean_particles'],
            'alpha_clean_se': res6['alpha_clean_se'],
            'excised_windows': res6['excised_windows'],
            'excised_pnorm': res6['excised_pnorm'],
            'alpha_weak_fluid': alpha_weak_fluid,
            'alpha_weak_fluid_se': alpha_weak_fluid_se,
            'alpha_weak_SUr_no_minus_WRONG_SIGN': alpha_weak_wrong_sign,
            'alpha_weak_ppath': alpha_weak_ppath,
            'E_phi_p_submean': E_p_sub['E0'],
            'E_phi_p_raw': E_p_raw['E0'],
            'ratio_weak_over_lyap': float(alpha_weak_fluid / res6['alpha_full']) if res6['alpha_full'] > 0 else None,
            'rel_dev_weak_vs_lyap': float((alpha_weak_fluid - res6['alpha_full']) / res6['alpha_full']) if res6['alpha_full'] > 0 else None,
            's2_p_hat_mean': float(s2_p_hat.mean()),
            'w2_p_hat_mean': float(w2_p_hat.mean()),
            'ds2w2_p_hat_mean': ds2w2_mean,
            'ds2w2_fouxon2012_pred': ds2w2_pred,
            'ratio_ds2w2_to_pred': float(ds2w2_mean / ds2w2_pred) if ds2w2_pred != 0 else None,
            'ct1_with_lyap_lam3': ct1_lyap,
            'ct1_with_Bnl0056': ct1_ibc,
            'trA_p_hat_rms': float(np.sqrt(((trA_p * tau_eta) ** 2).mean())),
        }
        result['inertial'][f'St={st_nom:g}'] = entry

        # Optional convergence checks (stride dt, N_p, max_h_over_tau) at St=0.1 and St=0.3
        if do_conv_checks and st_nom in (0.05, 0.1, 0.2, 0.3):
            conv = {}
            for stride in [2, 4]:
                r_dt = fast_inertial_6d_analysis(
                    A_p[::stride], dt_save * stride, tau_p, qr_every=1,
                    warmup_steps=warmup_steps // stride, max_h_over_tau=0.20,
                    track_1d=False,
                )
                conv[f'dt_stride_{stride}'] = {
                    'dt_over_tau_eta': float(dt_save * stride / tau_eta),
                    'alpha_full': r_dt['alpha_full'],
                    'trace_rel_err': r_dt['trace_rel_err'],
                }
            # max_h_over_tau = 0.10 check (only for St=0.1 to save time)
            if st_nom == 0.1:
                r_h = fast_inertial_6d_analysis(
                    A_p, dt_save, tau_p, qr_every=1, warmup_steps=warmup_steps,
                    max_h_over_tau=0.10, track_1d=False,
                )
                conv['max_h_over_tau_0.10'] = {
                    'n_sub': r_h['n_sub'],
                    'alpha_full': r_h['alpha_full'],
                    'trace_rel_err': r_h['trace_rel_err'],
                }
            # N_p subset convergence (256, 512, 1024)
            np_conv = {}
            for np_sub in [256, 512, A_p.shape[1]]:
                r_np = fast_inertial_6d_analysis(
                    A_p[:, :np_sub], dt_save, tau_p, qr_every=1, warmup_steps=warmup_steps,
                    max_h_over_tau=0.20, track_1d=False,
                )
                np_conv[f'Np={np_sub}'] = {
                    'alpha_full': r_np['alpha_full'],
                    'alpha_se_particle': r_np['alpha_se_particle'],
                }
            conv['Np_subset'] = np_conv
            entry['conv_checks'] = conv

        del A_p

    result['wall_seconds'] = round(time.time() - t0, 2)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--runs', nargs='+', required=True)
    parser.add_argument('--base-dir', default='work/shared_hit')
    parser.add_argument('--conv-runs', nargs='*', default=['Re32_N64', 'Re46_N96'])
    parser.add_argument('--traceless', action='store_true')
    parser.add_argument('--out', default='work/PC-010027/dns_analysis.json')
    args = parser.parse_args()

    all_res = {}
    for rn in args.runs:
        print(f'\n=== Analyzing {rn} (traceless={args.traceless}) ===', flush=True)
        do_conv = (rn in args.conv_runs)
        r = analyze_run(rn, base_dir=args.base_dir, do_conv_checks=do_conv, use_traceless=args.traceless)
        all_res[rn] = r
        ms = r['meta_summary']
        fl = r['fluid']
        print(
            f'  Re_lam={ms["Re_lambda"]:.2f}, N={ms["N"]}, kmax*eta={ms["kmax_eta"]:.2f}, '
            f'T/tau_eta={ms["T_prod_over_tau_eta"]:.1f}, lam_hat={[round(v,4) for v in fl["lam_hat"]]}, '
            f'sum_lam={fl["sum_lam_hat"]:+.2e}, E_phi_hat={fl["E_phi_hat_raw"]:.4f}+/-{fl["E_phi_hat_se"]:.4f}, '
            f'T_phi_hat={fl["T_phi_hat"]:.3f}, wall={r["wall_seconds"]:.1f}s', flush=True
        )
        for sk, sv in r['inertial'].items():
            ac = f'{sv["alpha_clean_particles"]:.4f}' if sv['alpha_clean_particles'] is not None else '  N/A '
            print(
                f'  {sk:7s} (act={sv["St_actual"]:.4f}): '
                f'a_6D={sv["alpha_full"]:.4f}+/-{sv["alpha_se_combined"]:.4f} '
                f'a_clean={ac}(n={sv["n_clean_particles"]:4d}) '
                f'a_weak={sv["alpha_weak_fluid"]:.4f} '
                f'dev={sv["rel_dev_weak_vs_lyap"]:+.3f} '
                f'c3d={sv["caustic_count_3d"]:4d} s1d={sv["sling_count_1d"]:4d} '
                f'trErr={sv["trace_rel_err"]:.1e}', flush=True
            )

    with open(args.out, 'w') as f:
        json.dump(all_res, f, indent=2)
    print(f'\nSaved {args.out}', flush=True)


if __name__ == '__main__':
    main()
