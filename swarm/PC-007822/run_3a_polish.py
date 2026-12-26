"""Section 5.1 example: numerical match on the fitting grid (C=0 vs C=-2 on 2x2 (eps, E0) drive grid).

Fits the complex harmonic amplitudes (J_x(n*w), J_y(n*w))
for n = 2, 3 across 4 drives (eps, E0) in {(0.0, 1.5), (0.0, 2.5), (0.6, 1.5), (0.6, 2.5)}
(32 real equations) between C = -2 target H_2(M0=2.0, kz=0, is_break=0.35) and a smoothly
deformed trivial C = 0 two-band periodic Bloch Hamiltonian (starting from M0=4.0, gap=1.88),
plus a numerical Jacobian rank check (32/32), gap-preserving path check, and fine-grid check.
"""

from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hhg_solver as hs
from verify_theorem3_deformations import _rodrigues_drive


def main() -> None:
    t0 = time.time()
    omega = 3.0
    n_cyc = 4
    drives = [(0.0, 1.5), (0.0, 2.5), (0.6, 1.5), (0.6, 2.5)]
    target_ns = [2, 3]
    is_break = 0.35
    M0_tgt = 2.0
    M0_base = 4.0
    Nk = 24
    Nt = 240

    H_tgt, V_tgt = hs.make_H2_slice(M0=M0_tgt, kz=0.0, is_break=is_break)
    H_bas, V_bas = hs.make_H2_slice(M0=M0_base, kz=0.0, is_break=is_break)

    s_chk = np.linspace(-np.pi, np.pi, 40, endpoint=False)
    KX_c, KY_c = np.meshgrid(s_chk, s_chk, indexing="ij")
    C_tgt, gap_tgt, bw_tgt = hs.fhs_chern_number(H_tgt(KX_c, KY_c), 1)
    C_bas, gap_bas, bw_bas = hs.fhs_chern_number(H_bas(KX_c, KY_c), 1)

    def eval_obs_2x2(H_fn, V_fn, Nk_e=Nk, Nt_e=Nt) -> np.ndarray:
        vals = []
        for eps, E0 in drives:
            Af, _, T = hs.make_smooth_pulse(E0, omega, eps, n_cyc)
            ts = np.linspace(0.0, T, Nt_e, endpoint=False)
            Jx, Jy = hs.propagate_2band_current(H_fn, V_fn, Af, ts, Nk=Nk_e)
            ords, sx = hs.harmonic_spectrum(ts, Jx, omega, window="hann")
            _, sy = hs.harmonic_spectrum(ts, Jy, omega, window="hann")
            hx = hs.sample_harmonics(ords, sx, target_ns)
            hy = hs.sample_harmonics(ords, sy, target_ns)
            for n in target_ns:
                vals.extend([hx[n].real, hx[n].imag, hy[n].real, hy[n].imag])
        return np.array(vals, dtype=np.float64)

    y_tgt = eval_obs_2x2(H_tgt, V_tgt)
    y_bas = eval_obs_2x2(H_bas, V_bas)
    print(f"Target: C={C_tgt:+.2f}, gap={gap_tgt:.3f}, ||y_tgt||={np.linalg.norm(y_tgt):.4e}")
    print(f"Base:   C={C_bas:+.2f}, gap={gap_bas:.3f}, ||r0||={np.linalg.norm(y_bas - y_tgt):.4e}")

    # 12 low-order modes (1 <= |m1|+|m2| <= 3) -> 12 * 2 * 3 = 72 smooth real parameters for 32 equations!
    modes = []
    for m1 in range(-3, 4):
        for m2 in range(-3, 4):
            if 1 <= abs(m1) + abs(m2) <= 3:
                if (m1 > 0) or (m1 == 0 and m2 > 0):
                    modes.append((m1, m2))
    # 12 modes -> 72 parameters (no zero-sin column!)
    m1_arr = np.array([m[0] for m in modes], dtype=np.float64)
    m2_arr = np.array([m[1] for m in modes], dtype=np.float64)

    s_opt = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    KX_o, KY_o = np.meshgrid(s_opt, s_opt, indexing="ij")
    KX_o, KY_o = KX_o.ravel(), KY_o.ravel()
    K_val = len(KX_o)

    drive_cache = []
    for eps, E0 in drives:
        Af, _, T = hs.make_smooth_pulse(E0, omega, eps, n_cyc)
        ts = np.linspace(0.0, T, Nt, endpoint=False)
        dt = float(ts[1] - ts[0])
        Ax = np.array([Af(t)[0] for t in ts])
        Ay = np.array([Af(t)[1] for t in ts])
        Axm = np.array([Af(t + 0.5 * dt)[0] for t in ts[:-1]])
        Aym = np.array([Af(t + 0.5 * dt)[1] for t in ts[:-1]])
        w_hann = np.hanning(Nt)
        w_hann = w_hann / np.sum(w_hann)
        freqs = np.fft.rfftfreq(Nt, d=dt) * 2.0 * np.pi / omega
        n_idx = [int(np.argmin(np.abs(freqs - n))) for n in target_ns]
        proj = np.array([w_hann * np.exp(-1.0j * freqs[idx] * omega * ts) for idx in n_idx])

        kx_t = KX_o[None, :] + Ax[:, None]
        ky_t = KY_o[None, :] + Ay[:, None]
        ang_t = kx_t[:, :, None] * m1_arr[None, None, :] + ky_t[:, :, None] * m2_arr[None, None, :]
        ca_t, sa_t = np.cos(ang_t), np.sin(ang_t)
        kx_m = KX_o[None, :] + Axm[:, None]
        ky_m = KY_o[None, :] + Aym[:, None]
        ang_m = kx_m[:, :, None] * m1_arr[None, None, :] + ky_m[:, :, None] * m2_arr[None, None, :]
        ca_m, sa_m = np.cos(ang_m), np.sin(ang_m)

        base_d0 = np.stack([
            np.cos(ky_t[0]) - np.cos(kx_t[0]),
            np.sin(kx_t[0]) * np.sin(ky_t[0]),
            (M0_base - 1.0) - np.cos(kx_t[0]) - np.cos(ky_t[0]) + is_break * np.sin(kx_t[0]),
        ], axis=-1)
        base_dm = np.stack([
            np.cos(ky_m) - np.cos(kx_m),
            np.sin(kx_m) * np.sin(ky_m),
            (M0_base - 1.0) - np.cos(kx_m) - np.cos(ky_m) + is_break * np.sin(kx_m),
        ], axis=-1)
        base_vx = np.stack([
            np.sin(kx_t),
            np.cos(kx_t) * np.sin(ky_t),
            np.sin(kx_t) + is_break * np.cos(kx_t),
        ], axis=-1)
        base_vy = np.stack([
            -np.sin(ky_t),
            np.sin(kx_t) * np.cos(ky_t),
            np.sin(ky_t),
        ], axis=-1)
        drive_cache.append((dt, proj, base_d0, base_dm, base_vx, base_vy, ca_t[0].copy(), sa_t[0].copy(), ca_t, sa_t, ca_m, sa_m))

    def eval_obs_fast(theta: np.ndarray) -> np.ndarray:
        th = theta.reshape(3, 2, len(modes))
        C_c = np.ascontiguousarray(th[:, 0, :].T)
        C_s = np.ascontiguousarray(th[:, 1, :].T)
        Vx_s = np.ascontiguousarray((-m1_arr[:, None]) * C_c)
        Vx_c = np.ascontiguousarray(m1_arr[:, None] * C_s)
        Vy_s = np.ascontiguousarray((-m2_arr[:, None]) * C_c)
        Vy_c = np.ascontiguousarray(m2_arr[:, None] * C_s)
        n_m = len(modes)
        vals = []
        for dt, proj, base_d0, base_dm, base_vx, base_vy, ca0, sa0, ca_t, sa_t, ca_m, sa_m in drive_cache:
            Jx, Jy = _rodrigues_drive(
                K_val, Nt, n_m, dt, base_d0, base_dm, base_vx, base_vy,
                ca0, sa0, ca_t, sa_t, ca_m, sa_m, C_c, C_s, Vx_s, Vx_c, Vy_s, Vy_c,
            )
            hx = proj @ Jx
            hy = proj @ Jy
            for k in range(len(target_ns)):
                vals.extend([hx[k].real, hx[k].imag, hy[k].real, hy[k].imag])
        return np.array(vals, dtype=np.float64)

    n_p = len(modes) * 6
    rodrigues_error = float(np.max(np.abs(eval_obs_fast(np.zeros(n_p)) - y_bas)))
    assert rodrigues_error < 1e-12

    # Build a fast gap evaluator on the fitting grid to keep gap >= 0.80 safely during optimization
    ca_g = np.cos(KX_o[:, None] * m1_arr[None, :] + KY_o[:, None] * m2_arr[None, :])
    sa_g = np.sin(KX_o[:, None] * m1_arr[None, :] + KY_o[:, None] * m2_arr[None, :])
    base_dg = np.stack([
        np.cos(KY_o) - np.cos(KX_o),
        np.sin(KX_o) * np.sin(KY_o),
        (M0_base - 1.0) - np.cos(KX_o) - np.cos(KY_o) + is_break * np.sin(KX_o),
    ], axis=-1)

    def fast_gap(theta: np.ndarray) -> float:
        th = theta.reshape(3, 2, len(modes))
        dg = base_dg + ca_g @ th[:, 0, :].T + sa_g @ th[:, 1, :].T
        return float(2.0 * np.min(np.sqrt(np.sum(dg * dg, axis=1))))

    eps_fd = 1e-7
    def jac_fd(th, f0):
        J = np.empty((len(f0), n_p), dtype=np.float64)
        for j in range(n_p):
            tp = th.copy(); tp[j] += eps_fd
            J[:, j] = (eval_obs_fast(tp) - y_tgt - f0) / eps_fd
        return J

    # Cap trial steps to limit the parameter excursions.
    x = np.zeros(n_p, dtype=np.float64)
    f = eval_obs_fast(x) - y_tgt
    lam = 1e-4
    for it in range(30):
        rn = float(np.linalg.norm(f))
        if rn < 1e-13:
            print(f"CONVERGED at it={it}: ||r||={rn:.3e}, t={time.time()-t0:.1f}s")
            break
        J = jac_fd(x, f)
        U, sv_it, Vt = np.linalg.svd(J, full_matrices=False)
        Ut_f = U.T @ f
        accepted = False
        for _ in range(16):
            dx = -Vt.T @ ((sv_it / (sv_it * sv_it + lam)) * Ut_f)
            nd = float(np.linalg.norm(dx))
            if nd > 0.35:
                dx = dx * (0.35 / nd)
            for alpha in [1.0, 0.5, 0.25]:
                x_new = x + alpha * dx
                g_new = fast_gap(x_new)
                if g_new < 0.80:
                    continue
                f_new = eval_obs_fast(x_new) - y_tgt
                rn_new = float(np.linalg.norm(f_new))
                if rn_new < rn:
                    x, f = x_new, f_new
                    lam = max(lam * 0.1, 1e-18)
                    accepted = True
                    print(f"  it={it:2d}: ||r||={rn_new:.3e}, gap={g_new:.3f}, a={alpha}, ||dx||={alpha*nd:.2e}, s_min={sv_it[-1]:.2e}, t={time.time()-t0:.1f}s")
                    break
            if accepted:
                break
            lam *= 4.0
        if not accepted:
            print(f"  it={it:2d}: stalled at ||r||={rn:.3e}")
            break

    # Polish with exact un-damped central-difference Newton if needed (to reach 1e-14!)
    for it_p in range(10):
        rn = float(np.linalg.norm(f))
        if rn < 1e-14:
            break
        Jc = np.empty((len(f), n_p), dtype=np.float64)
        for j in range(n_p):
            tp = x.copy(); tm = x.copy()
            tp[j] += 1e-6; tm[j] -= 1e-6
            Jc[:, j] = (eval_obs_fast(tp) - eval_obs_fast(tm)) / 2e-6
        U, sv_p, Vt = np.linalg.svd(Jc, full_matrices=False)
        dx = -Vt.T @ ((U.T @ f) / sv_p)
        if np.linalg.norm(dx) > 0.2:
            dx = dx * (0.2 / np.linalg.norm(dx))
        x_new = x + dx
        if fast_gap(x_new) >= 0.70:
            f_new = eval_obs_fast(x_new) - y_tgt
            if np.linalg.norm(f_new) < rn:
                x, f = x_new, f_new
                print(f"  polish {it_p}: ||r||={np.linalg.norm(f):.3e}, gap={fast_gap(x):.3f}, s_min={sv_p[-1]:.2e}")
            else:
                break
        else:
            break

    theta_star = x
    J_fin = jac_fd(theta_star, f)
    sv = np.linalg.svd(J_fin, compute_uv=False)
    rank = int(np.sum(sv > 1e-10 * sv[0]))

    def make_deformed(theta: np.ndarray):
        th = theta.reshape(3, 2, len(modes))
        def d_and_dd(kx, ky):
            dx = np.cos(ky) - np.cos(kx)
            dy = np.sin(kx) * np.sin(ky)
            dz = (M0_base - 1.0) - np.cos(kx) - np.cos(ky) + is_break * np.sin(kx)
            ddx_x = np.sin(kx); ddx_y = -np.sin(ky)
            ddy_x = np.cos(kx) * np.sin(ky); ddy_y = np.sin(kx) * np.cos(ky)
            ddz_x = np.sin(kx) + is_break * np.cos(kx); ddz_y = np.sin(ky)
            ds = [dx, dy, dz]; ddxs = [ddx_x, ddy_x, ddz_x]; ddys = [ddx_y, ddy_y, ddz_y]
            for j, (m1, m2) in enumerate(modes):
                ang = m1 * kx + m2 * ky
                ca, sa = np.cos(ang), np.sin(ang)
                for a in range(3):
                    cc, cs = th[a, 0, j], th[a, 1, j]
                    ds[a] = ds[a] + cc * ca + cs * sa
                    ddxs[a] = ddxs[a] - cc * m1 * sa + cs * m1 * ca
                    ddys[a] = ddys[a] - cc * m2 * sa + cs * m2 * ca
            return ds, ddxs, ddys
        def H_fn(kx, ky):
            ds, _, _ = d_and_dd(np.asarray(kx, float), np.asarray(ky, float))
            return ds[0][..., None, None] * hs.PAULI_X + ds[1][..., None, None] * hs.PAULI_Y + ds[2][..., None, None] * hs.PAULI_Z
        def V_fn(kx, ky):
            _, ddxs, ddys = d_and_dd(np.asarray(kx, float), np.asarray(ky, float))
            vx = ddxs[0][..., None, None] * hs.PAULI_X + ddxs[1][..., None, None] * hs.PAULI_Y + ddxs[2][..., None, None] * hs.PAULI_Z
            vy = ddys[0][..., None, None] * hs.PAULI_X + ddys[1][..., None, None] * hs.PAULI_Y + ddys[2][..., None, None] * hs.PAULI_Z
            return vx, vy
        return H_fn, V_fn

    H_def, V_def = make_deformed(theta_star)
    C_def, gap_def, bw_def = hs.fhs_chern_number(H_def(KX_c, KY_c), 1)
    y_def_2x2 = eval_obs_2x2(H_def, V_def, Nk_e=Nk, Nt_e=Nt)
    err_2x2 = float(np.linalg.norm(y_def_2x2 - y_tgt))
    max_2x2 = float(np.max(np.abs(y_def_2x2 - y_tgt)))

    # Fine-grid check (Nk=36, Nt=480) + pure Nk check (Nk=36, Nt=240) + pure Nt check (Nk=24, Nt=480)
    y_tgt_nt = eval_obs_2x2(H_tgt, V_tgt, Nk_e=Nk, Nt_e=2 * Nt)
    y_def_nt = eval_obs_2x2(H_def, V_def, Nk_e=Nk, Nt_e=2 * Nt)
    y_tgt_nk = eval_obs_2x2(H_tgt, V_tgt, Nk_e=36, Nt_e=Nt)
    y_def_nk = eval_obs_2x2(H_def, V_def, Nk_e=36, Nt_e=Nt)
    y_tgt_f = eval_obs_2x2(H_tgt, V_tgt, Nk_e=36, Nt_e=2 * Nt)
    y_def_f = eval_obs_2x2(H_def, V_def, Nk_e=36, Nt_e=2 * Nt)
    err_nt = float(np.linalg.norm(y_def_nt - y_tgt_nt))
    err_nk = float(np.linalg.norm(y_def_nk - y_tgt_nk))
    err_fine = float(np.linalg.norm(y_def_f - y_tgt_f))

    # Path gap check (21 points)
    path_gaps = [hs.fhs_chern_number(make_deformed(a * theta_star)[0](KX_c, KY_c), 1)[1] for a in np.linspace(0.0, 1.0, 21)]
    min_path_gap = float(min(path_gaps))

    # Fundamental n=1 at finite field, not a linear-response calculation.
    Af1, _, T1 = hs.make_smooth_pulse(1.5, omega, 0.0, n_cyc)
    ts1 = np.linspace(0.0, T1, Nt, endpoint=False)
    Jxt, Jyt = hs.propagate_2band_current(H_tgt, V_tgt, Af1, ts1, Nk=Nk)
    Jxd, Jyd = hs.propagate_2band_current(H_def, V_def, Af1, ts1, Nk=Nk)
    ords1, sxt = hs.harmonic_spectrum(ts1, Jxt, omega, window="hann")
    _, syt = hs.harmonic_spectrum(ts1, Jyt, omega, window="hann")
    _, sxd = hs.harmonic_spectrum(ts1, Jxd, omega, window="hann")
    _, syd = hs.harmonic_spectrum(ts1, Jyd, omega, window="hann")
    t1x, t1y = hs.sample_harmonics(ords1, sxt, [1])[1], hs.sample_harmonics(ords1, syt, [1])[1]
    d1x, d1y = hs.sample_harmonics(ords1, sxd, [1])[1], hs.sample_harmonics(ords1, syd, [1])[1]

    out = {
        "omega": omega, "n_cyc": n_cyc, "drives_eps_E0": drives, "harmonics_matched": target_ns,
        "Nk_opt": Nk, "Nt_opt": Nt, "is_break": is_break, "M0_base": M0_base, "M0_tgt": M0_tgt,
        "n_real_equations": len(y_tgt), "n_parameters": n_p, "modes": modes,
        "target_C": C_tgt, "target_gap": gap_tgt, "target_bandwidth": bw_tgt,
        "base_C": C_bas, "base_gap": gap_bas, "base_bandwidth": bw_bas,
        "deformed_C": C_def, "deformed_gap": gap_def, "deformed_bandwidth": bw_def,
        "sampled_min_gap_along_path_0_to_1": min_path_gap,
        "path_mesh": {"Nk": 40, "alpha_count": 21},
        "rodrigues_check_max_abs": rodrigues_error,
        "theta_l2_norm": float(np.linalg.norm(theta_star)),
        "theta_linf_norm": float(np.max(np.abs(theta_star))),
        "target_obs_l2_norm": float(np.linalg.norm(y_tgt)),
        "init_residual_l2": float(np.linalg.norm(y_bas - y_tgt)),
        "final_residual_l2_2x2": err_2x2,
        "final_residual_linf_2x2": max_2x2,
        "rel_residual_2x2": float(err_2x2 / np.linalg.norm(y_tgt)),
        "fine_grid_Nk24_Nt480_residual_l2": err_nt,
        "fine_grid_Nk36_Nt240_residual_l2": err_nk,
        "fine_grid_Nk36_Nt480_residual_l2": err_fine,
        "fine_grid_rel_residual": float(err_fine / np.linalg.norm(y_tgt_f)),
        "fine_grid_target_l2": float(np.linalg.norm(y_tgt_f)),
        "jacobian_rank": rank,
        "jacobian_sigma_max": float(sv[0]),
        "jacobian_sigma_min": float(sv[-1]),
        "fundamental_n1_target_Jy": [float(t1y.real), float(t1y.imag)],
        "fundamental_n1_deformed_Jy": [float(d1y.real), float(d1y.imag)],
        "fundamental_n1_Jy_diff_abs": float(abs(t1y - d1y)),
        "fundamental_n1_Jx_diff_abs": float(abs(t1x - d1x)),
        "theta_star": [float(v) for v in theta_star],
    }
    print(f"DONE: C_def={C_def:+.3f}, gap_def={gap_def:.3f}, bw_def={bw_def:.3f}, path_min_gap={min_path_gap:.3f}, "
          f"res_2x2={err_2x2:.3e} (rel={out['rel_residual_2x2']:.2e}), err_nt={err_nt:.3e}, err_nk={err_nk:.3e}, "
          f"fine_res={err_fine:.3e} (rel={out['fine_grid_rel_residual']:.2e}), "
          f"rank={rank}/{len(y_tgt)}, s_min={sv[-1]:.3e}, |dJ1y|={abs(t1y-d1y):.4f}")
    with open(os.path.join(HERE, "theorem3a_exact.json"), "w") as fp:
        json.dump(out, fp, indent=2, allow_nan=False)
        fp.write("\n")


if __name__ == "__main__":
    main()
