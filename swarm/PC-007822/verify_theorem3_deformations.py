"""Supporting computations for the bounded lattice examples in Section 5.

The older 64-component fit in this script is an exploratory, unsuccessful
trial with four harmonic orders. The 32-component fit in Section 5.1 is
generated separately by run_3a_polish.py. Section 5.2 uses the mirror test.
The scalar-dispersion check in Section 5.3 keeps a common spectral gap.
"""

from __future__ import annotations

import json
import os
import sys
import time
import numpy as np
from numba import njit

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hhg_solver as hs


@njit(cache=False)
def _rodrigues_drive(
    K, Nt, n_modes, dt,
    base_d0, base_dm, base_vx, base_vy,
    ca0, sa0, ca_t, sa_t, ca_m, sa_m,
    C_c, C_s, Vx_s, Vx_c, Vy_s, Vy_c,
):
    Jx = np.zeros(Nt)
    Jy = np.zeros(Nt)
    invK = 1.0 / K
    for k in range(K):
        d0x = base_d0[k, 0]
        d0y = base_d0[k, 1]
        d0z = base_d0[k, 2]
        for j in range(n_modes):
            cc = ca0[k, j]
            ss = sa0[k, j]
            d0x += cc * C_c[j, 0] + ss * C_s[j, 0]
            d0y += cc * C_c[j, 1] + ss * C_s[j, 1]
            d0z += cc * C_c[j, 2] + ss * C_s[j, 2]
        inv_dn = 1.0 / np.sqrt(d0x * d0x + d0y * d0y + d0z * d0z)
        sx = -d0x * inv_dn
        sy = -d0y * inv_dn
        sz = -d0z * inv_dn
        for m in range(Nt):
            vx0 = base_vx[m, k, 0]
            vx1 = base_vx[m, k, 1]
            vx2 = base_vx[m, k, 2]
            vy0 = base_vy[m, k, 0]
            vy1 = base_vy[m, k, 1]
            vy2 = base_vy[m, k, 2]
            for j in range(n_modes):
                cc = ca_t[m, k, j]
                ss = sa_t[m, k, j]
                vx0 += ss * Vx_s[j, 0] + cc * Vx_c[j, 0]
                vx1 += ss * Vx_s[j, 1] + cc * Vx_c[j, 1]
                vx2 += ss * Vx_s[j, 2] + cc * Vx_c[j, 2]
                vy0 += ss * Vy_s[j, 0] + cc * Vy_c[j, 0]
                vy1 += ss * Vy_s[j, 1] + cc * Vy_c[j, 1]
                vy2 += ss * Vy_s[j, 2] + cc * Vy_c[j, 2]
            Jx[m] -= (sx * vx0 + sy * vx1 + sz * vx2) * invK
            Jy[m] -= (sx * vy0 + sy * vy1 + sz * vy2) * invK
            if m + 1 < Nt:
                hx = base_dm[m, k, 0]
                hy = base_dm[m, k, 1]
                hz = base_dm[m, k, 2]
                for j in range(n_modes):
                    cc = ca_m[m, k, j]
                    ss = sa_m[m, k, j]
                    hx += cc * C_c[j, 0] + ss * C_s[j, 0]
                    hy += cc * C_c[j, 1] + ss * C_s[j, 1]
                    hz += cc * C_c[j, 2] + ss * C_s[j, 2]
                hn = np.sqrt(hx * hx + hy * hy + hz * hz)
                inv_hn = 1.0 / hn
                nx = hx * inv_hn
                ny = hy * inv_hn
                nz = hz * inv_hn
                ang = 2.0 * hn * dt
                ca = np.cos(ang)
                sa = np.sin(ang)
                omc = 1.0 - ca
                nd = nx * sx + ny * sy + nz * sz
                cx = ny * sz - nz * sy
                cy = nz * sx - nx * sz
                cz = nx * sy - ny * sx
                sx_n = sx * ca + cx * sa + nx * nd * omc
                sy_n = sy * ca + cy * sa + ny * nd * omc
                sz_n = sz * ca + cz * sa + nz * nd * omc
                sx, sy, sz = sx_n, sy_n, sz_n
    return Jx, Jy


def run_3a_finite_set_matching() -> dict:
    """Deform a C=0 two-band model to match C=-2 target on n=2,3,4,5 over a 2x2 (eps, E0) grid."""
    omega = 0.45
    n_cyc = 6
    drives = [(0.0, 0.6), (0.0, 1.0), (0.6, 0.6), (0.6, 1.0)]
    target_ns = [2, 3, 4, 5]
    # 4 drives * 4 harmonics * 2 components (Jx, Jy) * 2 (Re, Im) = 64 real equations!
    Nk_opt = 16
    Nt_opt = 160
    is_break = 0.35

    H_tgt, V_tgt = hs.make_H2_slice(M0=2.0, kz=0.0, is_break=is_break)
    H_base, V_base = hs.make_H2_slice(M0=4.5, kz=0.0, is_break=is_break)

    s_chk = np.linspace(-np.pi, np.pi, 32, endpoint=False)
    KX_c, KY_c = np.meshgrid(s_chk, s_chk, indexing="ij")
    C_tgt, gap_tgt, bw_tgt = hs.fhs_chern_number(H_tgt(KX_c, KY_c), 1)
    C_bas, gap_bas, bw_bas = hs.fhs_chern_number(H_base(KX_c, KY_c), 1)

    # Precompute target harmonic vector (64 real numbers)
    def eval_obs(H_fn, V_fn, Nk=Nk_opt, Nt=Nt_opt) -> np.ndarray:
        vals = []
        for eps, E0 in drives:
            Af, _, T = hs.make_smooth_pulse(E0, omega, eps, n_cyc)
            ts = np.linspace(0.0, T, Nt, endpoint=False)
            Jx, Jy = hs.propagate_2band_current(H_fn, V_fn, Af, ts, Nk=Nk)
            ords, sx = hs.harmonic_spectrum(ts, Jx, omega, window="hann")
            _, sy = hs.harmonic_spectrum(ts, Jy, omega, window="hann")
            hx = hs.sample_harmonics(ords, sx, target_ns)
            hy = hs.sample_harmonics(ords, sy, target_ns)
            for n in target_ns:
                vals.extend([hx[n].real, hx[n].imag, hy[n].real, hy[n].imag])
        return np.array(vals, dtype=np.float64)

    y_tgt = eval_obs(H_tgt, V_tgt)
    y_bas = eval_obs(H_base, V_base)

    # Construct 72 smooth real Fourier basis functions delta_d_a(k) * sigma_a (a in {x, y, z})
    # Modes (m1, m2) with 1 <= |m1|+|m2| <= 3 (half-plane to avoid duplicates), cos and sin for each Pauli.
    modes = []
    for m1 in range(-3, 4):
        for m2 in range(-3, 4):
            if 1 <= abs(m1) + abs(m2) <= 3:
                if (m1 > 0) or (m1 == 0 and m2 > 0):
                    modes.append((m1, m2))
    assert len(modes) == 12  # cos/sin * three Pauli matrices * 12 = 72 parameters
    m1_arr = np.array([m[0] for m in modes], dtype=np.float64)
    m2_arr = np.array([m[1] for m in modes], dtype=np.float64)

    # Precompute k-grid + A(t) arrays for ultra-fast residual evaluation!
    s_opt = np.linspace(-np.pi, np.pi, Nk_opt, endpoint=False)
    KX_o, KY_o = np.meshgrid(s_opt, s_opt, indexing="ij")
    KX_o = KX_o.ravel()
    KY_o = KY_o.ravel()

    # Precompute pulse trajectories AND all cos/sin basis arrays (50x speedup — independent of theta!)
    drive_cache = []
    for eps, E0 in drives:
        Af, _, T = hs.make_smooth_pulse(E0, omega, eps, n_cyc)
        ts = np.linspace(0.0, T, Nt_opt, endpoint=False)
        dt = float(ts[1] - ts[0])
        Ax = np.array([Af(t)[0] for t in ts])
        Ay = np.array([Af(t)[1] for t in ts])
        Axm = np.array([Af(t + 0.5 * dt)[0] for t in ts[:-1]])
        Aym = np.array([Af(t + 0.5 * dt)[1] for t in ts[:-1]])
        w_hann = np.hanning(Nt_opt)
        w_hann = w_hann / np.sum(w_hann)
        freqs = np.fft.rfftfreq(Nt_opt, d=dt) * 2.0 * np.pi / omega
        n_idx = [int(np.argmin(np.abs(freqs - n))) for n in target_ns]
        proj = np.array([w_hann * np.exp(-1.0j * freqs[idx] * omega * ts) for idx in n_idx])

        # Precompute basis tensors: (Nt, K, n_modes) and base vectors (Nt, K, 3)
        kx_t = KX_o[None, :] + Ax[:, None]
        ky_t = KY_o[None, :] + Ay[:, None]
        ang_t = kx_t[:, :, None] * m1_arr[None, None, :] + ky_t[:, :, None] * m2_arr[None, None, :]
        ca_t = np.cos(ang_t)
        sa_t = np.sin(ang_t)
        kx_m = KX_o[None, :] + Axm[:, None]
        ky_m = KY_o[None, :] + Aym[:, None]
        ang_m = kx_m[:, :, None] * m1_arr[None, None, :] + ky_m[:, :, None] * m2_arr[None, None, :]
        ca_m = np.cos(ang_m)
        sa_m = np.sin(ang_m)

        base_d0 = np.stack([
            np.cos(ky_t[0]) - np.cos(kx_t[0]),
            np.sin(kx_t[0]) * np.sin(ky_t[0]),
            3.5 - np.cos(kx_t[0]) - np.cos(ky_t[0]) + is_break * np.sin(kx_t[0]),
        ], axis=-1)  # (K, 3)
        base_dm = np.stack([
            np.cos(ky_m) - np.cos(kx_m),
            np.sin(kx_m) * np.sin(ky_m),
            3.5 - np.cos(kx_m) - np.cos(ky_m) + is_break * np.sin(kx_m),
        ], axis=-1)  # (Nt-1, K, 3)
        base_vx = np.stack([
            np.sin(kx_t),
            np.cos(kx_t) * np.sin(ky_t),
            np.sin(kx_t) + is_break * np.cos(kx_t),
        ], axis=-1)  # (Nt, K, 3)
        base_vy = np.stack([
            -np.sin(ky_t),
            np.sin(kx_t) * np.cos(ky_t),
            np.sin(ky_t),
        ], axis=-1)  # (Nt, K, 3)
        drive_cache.append((dt, proj, base_d0, base_dm, base_vx, base_vy, ca_t[0], sa_t[0], ca_t, sa_t, ca_m, sa_m))

    def make_deformed(theta: np.ndarray):
        # theta layout: (3, 2, n_modes): [pauli, cos/sin, mode]
        th = theta.reshape(3, 2, len(modes))

        def d_and_dd(kx, ky):
            # Base H2(M0=4.5, is_break=0.35)
            dx = np.cos(ky) - np.cos(kx)
            dy = np.sin(kx) * np.sin(ky)
            dz = 4.5 - np.cos(kx) - np.cos(ky) - 1.0 + is_break * np.sin(kx)
            ddx_x = np.sin(kx)
            ddx_y = -np.sin(ky)
            ddy_x = np.cos(kx) * np.sin(ky)
            ddy_y = np.sin(kx) * np.cos(ky)
            ddz_x = np.sin(kx) + is_break * np.cos(kx)
            ddz_y = np.sin(ky)
            ds = [dx, dy, dz]
            ddxs = [ddx_x, ddy_x, ddz_x]
            ddys = [ddx_y, ddy_y, ddz_y]
            for j, (m1, m2) in enumerate(modes):
                ang = m1 * kx + m2 * ky
                ca = np.cos(ang)
                sa = np.sin(ang)
                for a in range(3):
                    cc = th[a, 0, j]
                    cs = th[a, 1, j]
                    if cc != 0.0:
                        ds[a] = ds[a] + cc * ca
                        ddxs[a] = ddxs[a] - cc * m1 * sa
                        ddys[a] = ddys[a] - cc * m2 * sa
                    if cs != 0.0:
                        ds[a] = ds[a] + cs * sa
                        ddxs[a] = ddxs[a] + cs * m1 * ca
                        ddys[a] = ddys[a] + cs * m2 * ca
            return ds, ddxs, ddys

        def H_fn(kx, ky):
            ds, _, _ = d_and_dd(np.asarray(kx, float), np.asarray(ky, float))
            return (
                ds[0][..., None, None] * hs.PAULI_X
                + ds[1][..., None, None] * hs.PAULI_Y
                + ds[2][..., None, None] * hs.PAULI_Z
            )

        def V_fn(kx, ky):
            _, ddxs, ddys = d_and_dd(np.asarray(kx, float), np.asarray(ky, float))
            vx = (
                ddxs[0][..., None, None] * hs.PAULI_X
                + ddxs[1][..., None, None] * hs.PAULI_Y
                + ddxs[2][..., None, None] * hs.PAULI_Z
            )
            vy = (
                ddys[0][..., None, None] * hs.PAULI_X
                + ddys[1][..., None, None] * hs.PAULI_Y
                + ddys[2][..., None, None] * hs.PAULI_Z
            )
            return vx, vy

        return H_fn, V_fn

    def eval_obs_fast(theta: np.ndarray) -> np.ndarray:
        th = theta.reshape(3, 2, len(modes))
        C_c = np.ascontiguousarray(th[:, 0, :].T)
        C_s = np.ascontiguousarray(th[:, 1, :].T)
        Vx_s = np.ascontiguousarray((-m1_arr[:, None]) * C_c)
        Vx_c = np.ascontiguousarray(m1_arr[:, None] * C_s)
        Vy_s = np.ascontiguousarray((-m2_arr[:, None]) * C_c)
        Vy_c = np.ascontiguousarray(m2_arr[:, None] * C_s)
        n_m = len(modes)
        K_val = len(KX_o)

        vals = []
        for dt, proj, base_d0, base_dm, base_vx, base_vy, ca0, sa0, ca_t, sa_t, ca_m, sa_m in drive_cache:
            Jx, Jy = _rodrigues_drive(
                K_val, Nt_opt, n_m, dt,
                base_d0, base_dm, base_vx, base_vy,
                ca0, sa0, ca_t, sa_t, ca_m, sa_m,
                C_c, C_s, Vx_s, Vx_c, Vy_s, Vy_c,
            )
            hx = proj @ Jx
            hy = proj @ Jy
            for k in range(len(target_ns)):
                vals.extend([hx[k].real, hx[k].imag, hy[k].real, hy[k].imag])
        return np.array(vals, dtype=np.float64)

    # Cross-check Rodrigues Bloch-vector solver against complex 2x2 propagator at theta = 0!
    y_fast_0 = eval_obs_fast(np.zeros(len(modes) * 6))
    rodrigues_err = float(np.max(np.abs(y_fast_0 - y_bas)))
    print(f"3a. Rodrigues vs 2x2 check err = {rodrigues_err:.2e}, init residual = {np.linalg.norm(y_bas - y_tgt):.4e}")
    assert rodrigues_err < 1e-12, f"Rodrigues mismatch: {rodrigues_err}"

    # Fast custom Levenberg-Marquardt with progress printing (avoids unbounded scipy trf njev calls)
    n_p = len(modes) * 6
    x = np.zeros(n_p, dtype=np.float64)
    eps_fd = 1e-6

    def resid(th):
        return eval_obs_fast(th) - y_tgt

    def jac_fd(th, f0):
        J = np.empty((len(f0), n_p), dtype=np.float64)
        for j in range(n_p):
            tp = th.copy()
            tp[j] += eps_fd
            J[:, j] = (eval_obs_fast(tp) - y_tgt - f0) / eps_fd
        return J

    t_opt = time.time()
    f = resid(x)
    print(f"3a. single eval = {time.time() - t_opt:.4f}s, ||r0|| = {np.linalg.norm(f):.4e}")
    lam = 1e-2
    for it in range(25):
        r_norm = float(np.linalg.norm(f))
        if r_norm < 1e-13:
            break
        J = jac_fd(x, f)
        # Damped minimum-norm Gauss-Newton step: (J J^T + lam I) w = -f, dx = J^T w
        # The linearized system has 64 rows and 72 columns. Check actual descent below.
        JJt = J @ J.T
        accepted = False
        for _ in range(10):
            dx = J.T @ np.linalg.solve(JJt + lam * np.eye(len(f)), -f)
            if np.linalg.norm(dx) > 1.0:
                dx = dx / np.linalg.norm(dx)
            x_new = x + dx
            f_new = resid(x_new)
            rn_new = float(np.linalg.norm(f_new))
            if rn_new < r_norm:
                x, f = x_new, f_new
                lam = max(lam * 0.25, 1e-16)
                accepted = True
                print(f"   it={it:2d}: ||r||={rn_new:.4e}, ||dx||={np.linalg.norm(dx):.2e}, lam={lam:.1e}, t={time.time()-t_opt:.1f}s")
                break
            lam *= 10.0
        if not accepted:
            print(f"   it={it:2d}: stalled at ||r||={r_norm:.4e}")
            break
    theta_star = x
    r_final = f
    # Final Jacobian at theta_star for the numerical rank
    J = jac_fd(theta_star, r_final)
    # Sample gap, bandwidth and Chern number on the FHS mesh. Check the 2x2 propagator.
    H_def, V_def = make_deformed(theta_star)
    C_def, gap_def, bw_def = hs.fhs_chern_number(H_def(KX_c, KY_c), 1)
    y_def_2x2 = eval_obs(H_def, V_def, Nk=Nk_opt, Nt=Nt_opt)
    err_2x2 = float(np.linalg.norm(y_def_2x2 - y_tgt))
    max_err_2x2 = float(np.max(np.abs(y_def_2x2 - y_tgt)))
    # Also check k-grid convergence (Nk=28, Nt=240) of the fitted pair.
    y_tgt_fine = eval_obs(H_tgt, V_tgt, Nk=28, Nt=240)
    y_def_fine = eval_obs(H_def, V_def, Nk=28, Nt=240)
    err_fine = float(np.linalg.norm(y_def_fine - y_tgt_fine))
    # Compute Jacobian singular values (numerical rank).
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int(np.sum(sv > 1e-10 * sv[0]))
    # Check gap along linear path from base (theta=0) to theta_star (verify smooth gap-preserving deformation!)
    min_gap_path = min(
        hs.fhs_chern_number(make_deformed(alpha * theta_star)[0](KX_c, KY_c), 1)[1]
        for alpha in np.linspace(0.0, 1.0, 11)
    )
    # Compare fundamental amplitudes at finite field.
    def eval_n1(H_fn, V_fn):
        Af, _, T = hs.make_smooth_pulse(0.6, omega, 0.0, n_cyc)
        ts = np.linspace(0.0, T, Nt_opt, endpoint=False)
        Jx, Jy = hs.propagate_2band_current(H_fn, V_fn, Af, ts, Nk=Nk_opt)
        ords, sx = hs.harmonic_spectrum(ts, Jx, omega, window="hann")
        _, sy = hs.harmonic_spectrum(ts, Jy, omega, window="hann")
        return hs.sample_harmonics(ords, sx, [1])[1], hs.sample_harmonics(ords, sy, [1])[1]
    t1x, t1y = eval_n1(H_tgt, V_tgt)
    d1x, d1y = eval_n1(H_def, V_def)

    res = {
        "omega": omega,
        "n_cyc": n_cyc,
        "drives_eps_E0": drives,
        "orders_in_fit": target_ns,
        "note": "Exploratory trial only. The residual is nonzero. For Section 5.1 see theorem3a_exact.json.",
        "n_real_equations": len(y_tgt),
        "n_parameters": n_p,
        "is_break": is_break,
        "target_C": C_tgt,
        "target_gap": gap_tgt,
        "target_bandwidth": bw_tgt,
        "base_C": C_bas,
        "base_gap": gap_bas,
        "base_bandwidth": bw_bas,
        "deformed_C": C_def,
        "deformed_gap": gap_def,
        "deformed_bandwidth": bw_def,
        "sampled_min_gap_along_path_0_to_1": float(min_gap_path),
        "theta_l2_norm": float(np.linalg.norm(theta_star)),
        "theta_linf_norm": float(np.max(np.abs(theta_star))),
        "target_obs_l2_norm": float(np.linalg.norm(y_tgt)),
        "init_residual_l2": float(np.linalg.norm(y_bas - y_tgt)),
        "final_residual_l2_fast": float(np.linalg.norm(r_final)),
        "final_residual_l2_2x2": err_2x2,
        "final_residual_linf_2x2": max_err_2x2,
        "fine_grid_Nk28_Nt240_residual_l2": err_fine,
        "fine_grid_target_l2": float(np.linalg.norm(y_tgt_fine)),
        "jacobian_rank": rank,
        "jacobian_sigma_max": float(sv[0]),
        "jacobian_sigma_min": float(sv[-1]),
        "fundamental_n1_target_Jy_abs": float(abs(t1y)),
        "fundamental_n1_deformed_Jy_abs": float(abs(d1y)),
        "fundamental_n1_Jy_diff_abs": float(abs(t1y - d1y)),
        "fundamental_n1_Jx_diff_abs": float(abs(t1x - d1x)),
        "theta_star": [float(x) for x in theta_star],
        "modes": modes,
    }
    print(f"3a. DONE: C_tgt={C_tgt:+.3f}, C_def={C_def:+.3f}, gap_def={gap_def:.3f}, path_min_gap={min_gap_path:.3f}, "
          f"res_2x2={err_2x2:.3e} (rel={err_2x2/np.linalg.norm(y_tgt):.2e}), fine_res={err_fine:.3e}, "
          f"rank={rank}/{len(y_tgt)}, s_min={sv[-1]:.3e}, |dJ1y|={abs(t1y-d1y):.4f}")
    return res


def run_3b_longitudinal_stack() -> dict:
    """Test longitudinal equality for H(+)H and H(+)H* using an x-polarized pulse."""
    omega = 0.45
    E0 = 1.0
    n_cyc = 8
    Af, _, T = hs.make_smooth_pulse(E0, omega, eps=0.0, n_cyc=n_cyc, phi=0.0)
    Nt = 400
    # The vector potential is symmetric about T/2. The argument itself does not require time symmetry.
    ts = np.linspace(0.0, T, Nt, endpoint=False)
    results = {}
    for label, (H_fn, V_fn) in [
        ("H1_QWZ_M0_2", hs.make_H1_slice(M0=2.0, kz=0.0)),
        ("H2_double_M0_2", hs.make_H2_slice(M0=2.0, kz=0.0)),
    ]:
        # Complex-conjugated model H*(k), V*(k)
        H_star = lambda kx, ky, f=H_fn: np.conj(f(kx, ky))
        V_star = lambda kx, ky, f=V_fn: (np.conj(f(kx, ky)[0]), np.conj(f(kx, ky)[1]))
        s = np.linspace(-np.pi, np.pi, 32, endpoint=False)
        KX, KY = np.meshgrid(s, s, indexing="ij")
        C_h, gap_h, _ = hs.fhs_chern_number(H_fn(KX, KY), 1)
        C_s, _, _ = hs.fhs_chern_number(H_star(KX, KY), 1)
        Jx1, Jy1 = hs.propagate_2band_current(H_fn, V_fn, Af, ts, Nk=32)
        Jx2, Jy2 = hs.propagate_2band_current(H_star, V_star, Af, ts, Nk=32)
        Jx_plus, Jy_plus = Jx1 + Jx1, Jy1 + Jy1
        Jx_minus, Jy_minus = Jx1 + Jx2, Jy1 + Jy2
        ords, spx = hs.harmonic_spectrum(ts, Jx_plus, omega, window="hann")
        _, smx = hs.harmonic_spectrum(ts, Jx_minus, omega, window="hann")
        _, spy = hs.harmonic_spectrum(ts, Jy_plus, omega, window="hann")
        _, smy = hs.harmonic_spectrum(ts, Jy_minus, omega, window="hann")
        diff_x_t = float(np.max(np.abs(Jx_plus - Jx_minus)))
        diff_y_t = float(np.max(np.abs(Jy_plus - Jy_minus)))
        h_comp = {
            str(n): {
                "Jx_diff": float(abs(hs.sample_harmonics(ords, spx, [n])[n] - hs.sample_harmonics(ords, smx, [n])[n])),
                "Jy_plus": float(abs(hs.sample_harmonics(ords, spy, [n])[n])),
                "Jy_minus": float(abs(hs.sample_harmonics(ords, smy, [n])[n])),
            }
            for n in [1, 3, 5, 7, 9]
        }
        results[label] = {
            "C_plus": int(round(C_h + C_h)),
            "C_minus": int(round(C_h + C_s)),
            "gap": gap_h,
            "max_diff_Jx_time": diff_x_t,
            "max_diff_Jy_time": diff_y_t,
            "harmonics": h_comp,
        }
        print(f"3b. {label}: C_plus={int(round(2*C_h))}, C_minus={int(round(C_h+C_s))}, "
              f"max|dJx(t)|={diff_x_t:.2e}, max|dJy(t)|={diff_y_t:.3e}")
    return results


def run_3c_deformations() -> dict:
    """Test scalar dispersion invariance & CD_5/yield fragility on |C|=0,1,2,3 from 2612.36038."""
    omega = 0.35
    E0 = 0.8
    n_cyc = 8
    Nt = 480
    Af_rcp, _, T = hs.make_smooth_pulse(E0, omega, eps=+1.0, n_cyc=n_cyc)
    Af_lcp, _, _ = hs.make_smooth_pulse(E0, omega, eps=-1.0, n_cyc=n_cyc)
    Af_lp, _, _ = hs.make_smooth_pulse(E0, omega, eps=0.0, n_cyc=n_cyc)
    ts = np.linspace(0.0, T, Nt, endpoint=False)

    def eval_cd5_and_yields(H_fn, V_fn, Nk=36, bz_basis=None, area_factor=1.0):
        Jxr, Jyr = hs.propagate_2band_current(H_fn, V_fn, Af_rcp, ts, Nk=Nk, bz_basis=bz_basis, area_factor=area_factor)
        Jxl, Jyl = hs.propagate_2band_current(H_fn, V_fn, Af_lcp, ts, Nk=Nk, bz_basis=bz_basis, area_factor=area_factor)
        Jxp, Jyp = hs.propagate_2band_current(H_fn, V_fn, Af_lp, ts, Nk=Nk, bz_basis=bz_basis, area_factor=area_factor)
        ords, sxr = hs.harmonic_spectrum(ts, Jxr, omega, window="hann")
        _, syr = hs.harmonic_spectrum(ts, Jyr, omega, window="hann")
        _, sxl = hs.harmonic_spectrum(ts, Jxl, omega, window="hann")
        _, syl = hs.harmonic_spectrum(ts, Jyl, omega, window="hann")
        _, sxp = hs.harmonic_spectrum(ts, Jxp, omega, window="hann")
        _, syp = hs.harmonic_spectrum(ts, Jyp, omega, window="hann")
        res = {}
        for n in [1, 3, 5, 7]:
            # Co-rotating circular component: J_+ = (J_x - i J_y)/sqrt(2), J_- = (J_x + i J_y)/sqrt(2)
            jrp = (hs.sample_harmonics(ords, sxr, [n])[n] - 1j * hs.sample_harmonics(ords, syr, [n])[n]) / np.sqrt(2.0)
            jrm = (hs.sample_harmonics(ords, sxr, [n])[n] + 1j * hs.sample_harmonics(ords, syr, [n])[n]) / np.sqrt(2.0)
            jlp = (hs.sample_harmonics(ords, sxl, [n])[n] - 1j * hs.sample_harmonics(ords, syl, [n])[n]) / np.sqrt(2.0)
            jlm = (hs.sample_harmonics(ords, sxl, [n])[n] + 1j * hs.sample_harmonics(ords, syl, [n])[n]) / np.sqrt(2.0)
            I_r_tot = abs(jrp) ** 2 + abs(jrm) ** 2
            I_l_tot = abs(jlp) ** 2 + abs(jlm) ** 2
            cd_tot = (I_r_tot - I_l_tot) / (I_r_tot + I_l_tot + 1e-30)
            I_lp = abs(hs.sample_harmonics(ords, sxp, [n])[n]) ** 2 + abs(hs.sample_harmonics(ords, syp, [n])[n]) ** 2
            res[str(n)] = {"CD_tot": float(cd_tot), "I_RCP": float(I_r_tot), "I_LCP": float(I_l_tot), "I_LP": float(I_lp)}
        return res, (Jxr, Jyr)

    # 1. Exact scalar dispersion h0(k)*I invariance check on H2 (C=-2)
    H2_0, V2_0 = hs.make_H2_slice(M0=2.0, kz=0.0, h0_amp=0.0)
    # A scalar shift can destroy the indirect gap despite preserving all
    # direct gaps. Use a small shift and record the original diagnostic too.
    scalar_scale = 0.15
    H2_h, V2_h = hs.make_H2_slice(M0=2.0, kz=0.0, h0_amp=scalar_scale)
    grid = np.linspace(-np.pi, np.pi, 128, endpoint=False)
    kx, ky = np.meshgrid(grid, grid, indexing="ij")
    scalar_gaps = {}
    for amp in (0.0, scalar_scale, 1.5):
        hh, _ = hs.make_H2_slice(M0=2.0, kz=0.0, h0_amp=amp)
        ee = np.linalg.eigvalsh(hh(kx, ky))
        scalar_gaps[str(amp)] = float(np.min(ee[..., 1]) - np.max(ee[..., 0]))
    assert scalar_gaps["1.5"] < 0 < scalar_gaps[str(scalar_scale)]
    cd2_0, (Jxr0, Jyr0) = eval_cd5_and_yields(H2_0, V2_0, Nk=36)
    cd2_h, (Jxrh, Jyrh) = eval_cd5_and_yields(H2_h, V2_h, Nk=36)
    h0_diff = float(np.max(np.hypot(Jxrh - Jxr0, Jyrh - Jyr0)))
    print(f"3c. Scalar dispersion h0(k)I max|dJ(t)| = {h0_diff:.2e}")

    # 2. Energy-scaling deformation (1 + alpha*cos kx)*H2(k) (EXACT same eigenstates, Berry curvature, C=-2!)
    s = np.linspace(-np.pi, np.pi, 40, endpoint=False)
    KX, KY = np.meshgrid(s, s, indexing="ij")
    rows = []
    for label, fn_args, bz, af in [
        ("H1_triv (M0=4)", ("H1", 4.0, 0.0), None, 1.0),
        ("H1_topo (M0=2)", ("H1", 2.0, 0.0), None, 1.0),
        ("H2_triv (M0=4.5)", ("H2", 4.5, 0.0), None, 1.0),
        ("H2_topo (alpha=0.0)", ("H2", 2.0, 0.0), None, 1.0),
        ("H2_topo (alpha=0.3)", ("H2", 2.0, 0.3), None, 1.0),
        ("H2_topo (alpha=0.6)", ("H2", 2.0, 0.6), None, 1.0),
        ("H2_topo (alpha=-0.6)", ("H2", 2.0, -0.6), None, 1.0),
        ("H3_triv (M=2.5)", ("H3", 2.5, 0.0), None, 1.0),
        ("H3_topo (M=0.0)", ("H3", 0.0, 0.0), None, 1.0),
    ]:
        kind, Mv, alpha = fn_args
        if kind == "H1":
            H_fn, V_fn = hs.make_H1_slice(M0=Mv, kz=0.0)
            C, g, W = hs.fhs_chern_number(H_fn(KX, KY), 1)
            out_r, _ = eval_cd5_and_yields(H_fn, V_fn, Nk=36)
        elif kind == "H2":
            H_fn, V_fn = hs.make_H2_slice(M0=Mv, kz=0.0, scale_fn=alpha)
            C, g, W = hs.fhs_chern_number(H_fn(KX, KY), 1)
            out_r, _ = eval_cd5_and_yields(H_fn, V_fn, Nk=36)
        else:
            H_fn, V_fn, bz3, ca3 = hs.make_H3_slice(M=Mv, kz=0.0, t0=1.0, t1=0.25, t2=0.5)
            u = np.linspace(0.0, 1.0, 48, endpoint=False)
            U1, U2 = np.meshgrid(u, u, indexing="ij")
            KX3 = U1 * bz3[0, 0] + U2 * bz3[0, 1]
            KY3 = U1 * bz3[1, 0] + U2 * bz3[1, 1]
            C, g, W = hs.fhs_chern_number(H_fn(KX3, KY3), 1)
            out_r, _ = eval_cd5_and_yields(H_fn, V_fn, Nk=40, bz_basis=bz3, area_factor=1.0 / ca3)
        rows.append({"label": label, "C": C, "gap": g, "W": W, "harmonics": out_r})
        print(f"3c. {label:22s}: C={C:+.2f}, gap={g:.3f}, CD5={out_r['5']['CD_tot']:+.4f}, "
              f"I_LP3={out_r['3']['I_LP']:.3e}, I_LP5={out_r['5']['I_LP']:.3e}")

    # 3. Momentum diffeomorphism k -> (kx + beta sin kx, ky + beta sin ky) on H2 (M0=2.0, C=-2)
    for beta in [0.4, -0.4]:
        H2_b, V2_b = hs.make_H2_slice(M0=2.0, kz=0.0)
        def make_diffeo(beta_val):
            def H_d(kx, ky):
                kx = np.asarray(kx, float); ky = np.asarray(ky, float)
                return H2_b(kx + beta_val * np.sin(kx), ky + beta_val * np.sin(ky))
            def V_d(kx, ky):
                kx = np.asarray(kx, float); ky = np.asarray(ky, float)
                vx, vy = V2_b(kx + beta_val * np.sin(kx), ky + beta_val * np.sin(ky))
                return vx * (1.0 + beta_val * np.cos(kx))[..., None, None], vy * (1.0 + beta_val * np.cos(ky))[..., None, None]
            return H_d, V_d
        Hd, Vd = make_diffeo(beta)
        C, g, W = hs.fhs_chern_number(Hd(KX, KY), 1)
        out_r, _ = eval_cd5_and_yields(Hd, Vd, Nk=36)
        rows.append({"label": f"H2_diffeo (beta={beta:+.1f})", "C": C, "gap": g, "W": W, "harmonics": out_r})
        print(f"3c. H2_diffeo (beta={beta:+.1f}): C={C:+.2f}, gap={g:.3f}, CD5={out_r['5']['CD_tot']:+.4f}, "
              f"I_LP3={out_r['3']['I_LP']:.3e}, I_LP5={out_r['5']['I_LP']:.3e}")

    return {"scalar_h0_max_diff": h0_diff, "scalar_amplitude": scalar_scale,
            "indirect_gap_Nk128_by_scalar_amplitude": scalar_gaps,
            "drive": {"E0": E0, "omega": omega, "n_cyc": n_cyc, "Nt": Nt}, "rows": rows}


def main() -> None:
    t0 = time.time()
    out = {
        "3a_finite_set_matching": run_3a_finite_set_matching(),
        "3b_longitudinal_stack": run_3b_longitudinal_stack(),
        "3c_deformations_C0123": run_3c_deformations(),
    }
    out_path = os.path.join(HERE, "theorem3_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
