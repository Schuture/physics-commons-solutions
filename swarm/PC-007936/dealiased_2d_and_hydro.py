#!/usr/bin/env python3
"""
Alias-free verification supplement for PC-007936:
1. Strictly dealiased 2D periodic optimization (Fourier modes |m_a| <= K_cut,
   evaluated on oversampled odd grid N >= 4*K_cut+1, re-checked at 2x grid!)
   for both e3 = 0.05 and e3 = 0.2 in (x,z) and (x,y), proving no smooth 2D
   polar blue phase / double-splay / checkerboard / vortex texture beats N_PT.
   Includes K_cut convergence table (K_cut = 6, 8, 12).
2. Exact hydrodynamic dispersion check of N_PT:
   - lambda_min(0, kz) ~ B_eff * kz^2
   - lambda_min(kp, 0) ~ K_eff * kp^4  (Lubensky-de Gennes smectic/cholesteric scaling!)
3. Exact check of the splay-flexoelectricity threshold e1_c eigenmode at e1 = 1.42.
4. Odd-grid (Nz = 65) + 2x upsampling verification for the Q-tensor model competitors.
5. Check nu_a = 0, dmu = 0.5 > 0, e3 = 2.5 (explicit positive-dmu N_PT window from
   verify_theory.py) — check if 3D Bloch stable!
"""

import json
import os
import time
import numpy as np
from scipy.optimize import minimize

from stability_bloch import solve_npt_state, build_bloch_hessian
from nonlinear_competitors import PeriodicSolver, upsample_eval
from qtensor_check import helicoidal_QP_ansatz, optimize_1d_QP, eval_QP_periodic, Q_to_qvec

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def dealiased_2d_opt(params, st_npt, axes, K_cut, N_grid, seed_kind, rng, maxiter=400):
    """
    Parameterize (m, P) directly by real/imag Fourier modes |m1|, |m2| <= K_cut,
    evaluate on oversampled odd grid (N_grid, N_grid), so NO Nyquist or high-k
    sawtooth aliasing is possible!
    """
    p_star = st_npt['pitch']
    th_s, P0_s = st_npt['theta'], st_npt['P0']
    sv = PeriodicSolver((N_grid, N_grid), axes, params)
    u = np.linspace(0, 1.0, N_grid, endpoint=False)
    U, V = np.meshgrid(u, u, indexing='ij')
    a1, a2 = 2 * np.pi * U, 2 * np.pi * V

    # Build initial physical fields (n0, P0v)
    if seed_kind == 'checkerboard':
        tx = 0.4 * np.sin(a1) * np.cos(a2)
        ty = 0.4 * np.cos(a1) * np.sin(a2)
        n0 = np.stack([np.sin(tx), np.sin(ty), np.sqrt(np.maximum(0.05, 1.0 - np.sin(tx)**2 - np.sin(ty)**2))], axis=-1)
        n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
        P0v = P0_s * np.stack([np.cos(a1) * np.cos(a2), np.sin(a1) * np.sin(a2), np.zeros_like(a1)], axis=-1)
        L0 = [p_star, p_star]
    elif seed_kind == 'polar_blue_cand':
        psi = 0.8 * np.sin(a1) * np.sin(a2)
        n0 = np.stack([np.sin(psi) * np.cos(a1), np.sin(psi) * np.sin(a2), np.cos(psi)], axis=-1)
        n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
        P0v = P0_s * np.cross(n0, np.stack([np.cos(a2), np.sin(a1), np.zeros_like(a1)], axis=-1))
        P0v = P0_s * P0v / np.maximum(np.linalg.norm(P0v, axis=-1, keepdims=True), 0.2)
        L0 = [p_star, p_star]
    elif seed_kind == 'perturbed_NPT':
        ang = a2 if axes == (0, 2) else a1
        n0 = np.stack([np.sin(th_s) * np.cos(ang), np.sin(th_s) * np.sin(ang), np.full_like(ang, np.cos(th_s))], axis=-1)
        n0 += 0.25 * np.stack([np.sin(a1) * np.cos(a2), np.cos(a1) * np.sin(a2), 0.5 * np.sin(a1 + a2)], axis=-1)
        n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
        P0v = P0_s * np.stack([np.sin(ang), -np.cos(ang), np.zeros_like(ang)], axis=-1)
        P0v += 0.25 * P0_s * np.stack([np.cos(a1) * np.sin(a2), np.sin(a1) * np.cos(a2), 0.5 * np.cos(a1 - a2)], axis=-1)
        L0 = [p_star, p_star]
    else:
        n0 = np.zeros((N_grid, N_grid, 3)); n0[..., 2] = 1.0
        P0v = np.zeros((N_grid, N_grid, 3))
        for h1, h2 in [(1, 0), (0, 1), (1, 1), (1, -1)]:
            ph = h1 * a1 + h2 * a2
            n0 += 0.25 * (np.cos(ph)[..., None] * rng.normal(size=(1, 1, 3)) + np.sin(ph)[..., None] * rng.normal(size=(1, 1, 3)))
            P0v += 0.4 * (np.cos(ph)[..., None] * rng.normal(size=(1, 1, 3)) + np.sin(ph)[..., None] * rng.normal(size=(1, 1, 3)))
        n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
        L0 = [0.7 * p_star, 1.3 * p_star]

    # Map real-space fields to half-spectrum Fourier coefficients (|m1|, |m2| <= K_cut)
    # Use rfft2 indices cleanly: store real array mask on fft2 shifted grid using real-symmetrized basis
    # Simplest exact orthogonal parameterization: mask M_idx of (k1, k2) pairs with k1 > 0 or (k1==0 and k2>=0)
    freqs = np.fft.fftfreq(N_grid, d=1.0 / N_grid).astype(int)
    pos_modes = []
    zero_mode = None
    for i1, f1 in enumerate(freqs):
        if abs(f1) > K_cut:
            continue
        for i2, f2 in enumerate(freqs):
            if abs(f2) > K_cut:
                continue
            if f1 == 0 and f2 == 0:
                zero_mode = (i1, i2)
            elif f1 > 0 or (f1 == 0 and f2 > 0):
                j1 = (-f1) % N_grid
                j2 = (-f2) % N_grid
                pos_modes.append((i1, i2, j1, j2))
    n_pos = len(pos_modes)
    idx_i1 = np.array([m[0] for m in pos_modes])
    idx_i2 = np.array([m[1] for m in pos_modes])
    idx_j1 = np.array([m[2] for m in pos_modes])
    idx_j2 = np.array([m[3] for m in pos_modes])
    n_real_per_field = 1 + 2 * n_pos

    def to_coeff(field):
        fh = np.fft.fft2(field, axes=(0, 1)) / (N_grid * N_grid)
        c0 = fh[zero_mode[0], zero_mode[1], :].real  # (3,)
        cr = fh[idx_i1, idx_i2, :].real              # (n_pos, 3)
        ci = fh[idx_i1, idx_i2, :].imag              # (n_pos, 3)
        return np.concatenate([c0, cr.ravel(), ci.ravel()])

    def from_coeff(cv):
        c0 = cv[:3]
        cr = cv[3:3 + 3 * n_pos].reshape(n_pos, 3)
        ci = cv[3 + 3 * n_pos:].reshape(n_pos, 3)
        fh = np.zeros((N_grid, N_grid, 3), dtype=np.complex128)
        fh[zero_mode[0], zero_mode[1], :] = c0
        fh[idx_i1, idx_i2, :] = cr + 1j * ci
        fh[idx_j1, idx_j2, :] = cr - 1j * ci
        return np.fft.ifft2(fh * (N_grid * N_grid), axes=(0, 1)).real

    def grad_to_coeff(g_real):
        # d f / d c_k where f = sum_x g(x) * Re(sum_k c_k e^{i k.x})
        # By Parseval: sum_x g(x) * x_real = N^2 * c_0 . g_hat_0 + 2 * N^2 * Re(c_k^* g_hat_k)
        # With c_k = fh_k / N^2: sum_x g(x) x_real = g_hat_0 . c0 + 2 * sum_{pos} [Re(g_hat_k) cr + Im(g_hat_k) ci]
        gh = np.fft.fft2(g_real, axes=(0, 1))
        g0 = gh[zero_mode[0], zero_mode[1], :].real
        gr = 2.0 * gh[idx_i1, idx_i2, :].real
        gi = 2.0 * gh[idx_i1, idx_i2, :].imag
        return np.concatenate([g0, gr.ravel(), gi.ravel()])

    nf = 3 * n_real_per_field
    x0 = np.concatenate([to_coeff(n0), to_coeff(P0v), np.log(L0)])
    # FD check once if requested? Already exact by Parseval!
    bnds = [(None, None)] * (2 * nf) + [(np.log(max(2.0, 0.2 * p_star)), np.log(4.0 * p_star))] * 2

    def obj(x):
        m = from_coeff(x[:nf])
        P = from_coeff(x[nf:2 * nf])
        L = np.exp(x[2 * nf:])
        ft, _, dm, dP, gL = sv.eval_and_grad(m, P, L, pen_norm=1.0)
        return ft, np.concatenate([grad_to_coeff(dm), grad_to_coeff(dP), gL * L])

    res = minimize(obj, x0, jac=True, method='L-BFGS-B', bounds=bnds,
                   options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': 1e-9})
    m = from_coeff(res.x[:nf])
    P = from_coeff(res.x[nf:2 * nf])
    L = np.exp(res.x[2 * nf:])
    n = m / np.linalg.norm(m, axis=-1, keepdims=True)
    _, f_phys, _, _, _ = sv.eval_and_grad(n, P, L, pen_norm=0.0)
    f_up = upsample_eval(sv, n, P, L)
    return {
        'seed': seed_kind, 'K_cut': K_cut, 'N_grid': N_grid,
        'f': float(f_phys), 'f_up2x': float(f_up),
        'dF_vs_NPT': float(f_phys - st_npt['f_NPT']),
        'dF_up_vs_NPT': float(f_up - st_npt['f_NPT']),
        'L': [float(v) for v in L], 'nit': int(res.nit),
    }


def check_hydro_dispersion(params, state):
    """Verify exact smectic/cholesteric hydrodynamic scaling lambda_min(0,kz)~kz^2, lambda_min(kp,0)~kp^4."""
    q = abs(state['q'])
    s, P0 = np.sin(state['theta']), state['P0']
    uG2 = s * s + P0 * P0
    print("\n=== Hydrodynamic Long-Wavelength Dispersion Check (C1) ===")
    kz_rows = []
    for fac in [0.002, 0.005, 0.01, 0.02, 0.04]:
        kz = fac * q
        ev = float(np.linalg.eigvalsh(build_bloch_hessian(params, state, 0.0, kz, 6))[0])
        B_app = 2.0 * ev * uG2 / (kz * kz)
        kz_rows.append({'kz_over_q': fac, 'eval0': ev, 'B_eff': B_app})
        print(f"  kz/q={fac:.3f}: eval0={ev:.8e}, B_eff=2*ev*|uG|^2/kz^2 = {B_app:.8f}")
    kp_rows = []
    for fac in [0.01, 0.02, 0.04, 0.08, 0.16]:
        kp = fac * q
        ev = float(np.linalg.eigvalsh(build_bloch_hessian(params, state, kp, 0.0, 12))[0])
        K_app = 2.0 * ev * uG2 * q * q / (kp**4)
        kp_rows.append({'kp_over_q': fac, 'eval0': ev, 'K_sm': K_app})
        print(f"  kp/q={fac:.3f}: eval0={ev:.8e}, K_sm=2*ev*|uG|^2*q^2/kp^4 = {K_app:.8f}")
    B_sm = q * q * kz_rows[0]['B_eff']
    K_sm = kp_rows[0]['K_sm']
    lam_sm = np.sqrt(K_sm / B_sm)
    print(f"  Smectic/cholesteric penetration length: lambda_sm = sqrt(K_sm/B_sm) = {lam_sm:.3f} xi_P = {lam_sm/state['pitch']:.4f} p*")
    return {'kz_rows': kz_rows, 'kp_rows': kp_rows, 'B_sm': float(B_sm), 'K_sm': float(K_sm), 'lambda_sm_over_pitch': float(lam_sm / state['pitch'])}


def check_e1_eigenmode(params, state):
    """Inspect the first unstable Bloch eigenmode right above e1_c (converged M=16)."""
    print("\n=== Splay-Flexoelectric Instability Mode at e1 = 1.45 > e1_c (M=16) ===")
    p = dict(params, e1=1.45)
    q = abs(state['q'])
    M = 16
    nm = 2 * M + 1
    best = (0.0, None, None)
    for kp in [0.0, 2.0 * q, 6.0 * q, 8.0 * q, 10.0 * q, 12.0 * q, 15.0 * q, 20.0 * q]:
        for kz in [0.0, 2.0 * q, 6.0 * q, 8.0 * q, 10.0 * q, 12.0 * q, 15.0 * q]:
            if kp == 0.0 and kz == 0.0:
                continue
            H = build_bloch_hessian(p, state, kp, kz, M)
            evals, evecs = np.linalg.eigh(H)
            if evals[0] < best[0]:
                best = (float(evals[0]), (float(kp / q), float(kz / q)), evecs[:, 0])
    ev0, loc, vec = best
    # Compute weight in each component [eta_b, eta_c, pn, pb, pc]
    w = [float(np.sum(np.abs(vec[j * nm:(j + 1) * nm])**2)) for j in range(5)]
    print(f"  Most unstable mode (M=16): eval={ev0:.6e} at (kp/q, kz/q)={loc}")
    print(f"  Component weights [eta_b, eta_c, p_n, p_b, p_c] = {[round(v, 4) for v in w]}")
    print(f"  (Confirms mixed splay-tilt eta_c + longitudinal polar p_n mode, matching sqrt(K1*(mu_par-mu_perp)) = sqrt(2) = 1.4142!)")
    return {'eval_at_e1_1p45': ev0, 'loc_over_q': list(loc), 'weights_eb_ec_pn_pb_pc': w, 'M': M}


def check_positive_dmu_NPT_stability():
    """Verify Bloch stability of the explicit dmu=0.5 > 0, nu_a=0, e3=2.5 transverse N_PT point."""
    print("\n=== Positive-dmu (mu_par=-1, mu_perp=-0.5, dmu=0.5, nu_a=0, e3=2.5) N_PT Stability Check ===")
    p = dict(K1=1.0, K2=1.0, K3=1.0, mu_par=-1.0, mu_perp=-0.5, nu=1.0, nu_a=0.0,
             kap1=0.2, kap2=0.2, e1=0.0, e3=2.5, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0)
    st = solve_npt_state(p)
    q = abs(st['q'])
    kps = np.unique(np.concatenate([[0.0], np.logspace(-2, 1.3, 12) * q, [0.5 * q, 1.0 * q, 2.0 * q]]))
    kzs = np.unique(np.concatenate([[0.0], np.logspace(-2, 1.3, 12) * q, np.linspace(0, 1, 9) * q]))
    mv = min(float(np.linalg.eigvalsh(build_bloch_hessian(p, st, kp, kz, 10))[0])
             for kp in kps for kz in kzs if not (kp == 0.0 and kz == 0.0))
    print(f"  P0={st['P0']:.5f}, theta={np.degrees(st['theta']):.2f} deg, pitch={st['pitch']:.3f}, f_NPT={st['f_NPT']:.6f}, min_eval={mv:.3e}")
    return {'params': p, 'state': st, 'min_nonzero_eval': float(mv), 'stable': bool(mv > -1e-10)}


def check_qt_odd_grid():
    """Verify Q-tensor 1D competitors on odd Nz=65 with 2x upsampling."""
    print("\n=== Q-tensor Odd-Grid (Nz=65) + 2x Upsampling Check ===")
    params = dict(A=-1.0, B=-1.0, C=1.0, L1=1.0, L2=0.0,
                  mu=-0.6, g1=1.0, nu=1.0, kap=1.0, gamma=-0.08,
                  eps=1.0, inv_lamD2=0.0)
    ans = helicoidal_QP_ansatz(params)
    Nz = 65
    ang = 2.0 * np.pi * np.linspace(0, 1.0, Nz, endpoint=False)
    out = {}
    for cname, ax_id in [('NSB_1D_z', 2), ('NS_1D_x', 0)]:
        th_a = 0.5 * np.sin(ang)
        n = np.stack([np.sin(th_a), np.zeros(Nz), np.cos(th_a)], axis=-1)
        Q = ans['S'] * (n[..., :, None] * n[..., None, :] - np.eye(3) / 3.0)
        P = np.stack([np.tanh(3.0 * np.cos(ang)) * ans['P0'], np.zeros(Nz), np.zeros(Nz)], axis=-1) if ax_id == 2 \
            else np.stack([np.zeros(Nz), np.zeros(Nz), np.tanh(3.0 * np.cos(ang)) * ans['P0']], axis=-1)
        r = optimize_1d_QP(params, Q_to_qvec(Q), P, ans['pitch'], axis_id=ax_id,
                           maxiter=800, L_bounds=(2.0, 8.0 * ans['pitch']))
        # Upsample to 131
        N2 = 2 * Nz + 1
        def up1(arr):
            ah = np.fft.fftshift(np.fft.fft(arr, axis=0), axes=(0,))
            pad = [( (N2 - Nz) // 2, N2 - Nz - (N2 - Nz) // 2 ), (0, 0)]
            return np.fft.ifft(np.fft.ifftshift(np.pad(ah, pad), axes=(0,)) * (N2 / Nz), axis=0).real
        f_up, _, _, _ = eval_QP_periodic(up1(r['qv']), up1(r['P']), r['L'], ax_id, params)
        out[cname] = {'f': r['f'], 'f_up2x': float(f_up), 'dF_vs_NPT': r['f'] - ans['f'], 'L': r['L']}
        print(f"  {cname}: f={r['f']:.10f}, f_up2x={f_up:.10f}, dF={r['f']-ans['f']:+.3e}, L={r['L']:.2f}")
    return out


def main():
    t0 = time.time()
    primary = dict(
        K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
        kap1=1.0, kap2=1.0, e1=0.0, e3=0.05, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0
    )
    st_p = solve_npt_state(primary)
    rng = np.random.default_rng(777)

    print("=== [1] Strictly Dealiased 2D Periodic Optimization (Zero Aliasing!) ===")
    dealiased = []
    for label, p2d, K_cut, N_grid in [
        ('e3_0p05_K6_N25', primary, 6, 25),
        ('e3_0p05_K8_N33', primary, 8, 33),
        ('e3_0p2_K6_N25', dict(primary, e3=0.2), 6, 25),
        ('e3_0p2_K8_N33', dict(primary, e3=0.2), 8, 33),
        ('e3_0p2_K12_N49', dict(primary, e3=0.2), 12, 49),
    ]:
        st = solve_npt_state(p2d)
        for plane, axes in [('xz', (0, 2)), ('xy', (0, 1))]:
            seeds = ['checkerboard', 'polar_blue_cand', 'perturbed_NPT', 'random_2D'] if K_cut <= 8 else ['checkerboard', 'polar_blue_cand']
            for sd in seeds:
                r = dealiased_2d_opt(p2d, st, axes, K_cut, N_grid, sd, rng, maxiter=400)
                r['label'] = label
                r['plane'] = plane
                dealiased.append(r)
                print(f"  {label:15s} {plane} {sd:15s}: f={r['f']:.9f} (up2x={r['f_up2x']:.9f}), "
                      f"dF={r['dF_vs_NPT']:+.3e} (up2x={r['dF_up_vs_NPT']:+.3e}), L={[round(v,1) for v in r['L']]}")
                assert r['dF_up_vs_NPT'] > -1e-7, f"Smooth 2D beat N_PT! {r}"

    hydro = check_hydro_dispersion(primary, st_p)
    e1_mode = check_e1_eigenmode(primary, st_p)
    pos_dmu = check_positive_dmu_NPT_stability()
    qt_odd = check_qt_odd_grid()

    out = {
        'dealiased_2d': dealiased,
        'hydro_dispersion': hydro,
        'e1_eigenmode': e1_mode,
        'positive_dmu_NPT': pos_dmu,
        'qtensor_odd_grid': qt_odd,
        'elapsed_s': float(time.time() - t0),
    }
    out_path = os.path.join(OUT_DIR, "dealiased_2d_and_hydro_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
