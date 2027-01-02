"""
run_static_control.py — Controlled one-ingredient-at-a-time static control ablation
and 6D linearization benchmark for PC-006475.

Diagnoses why the Round-1 static baseline (`D0_nib26` split-normal approximation)
missed Nibauer et al. (2026, arXiv:2510.02247)'s static compactness preference,
evaluates static control recovery using the digitized Fig. 10 marginal posterior
histograms (`D0_fig10`, whose middle-bin histogram edge lies at 1.604 km/s; see
`run_review_diagnostics.py` for sensitivity to nonzero tails below that edge)
for both assumed stream histories (`p20` and `m21`, averaged over bin order), and
benchmarks 6D Cartesian linearization (`Cart6`), curvature-exact track-relative
adjoint (`AdjTrack`), and naive curved-track adjoint (`Jv_raw`) directly
against full simultaneous 6D nonlinear orbit integration.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 run_static_control.py
"""
import os
import sys
import time
import json
import gc
import numpy as np
from numba import njit, prange

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import gd1_physics as gp
import adjoint_engine as ae

DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
OUT_JSON = os.path.join(DATA_DIR, 'static_control_ablation.json')


# =============================================================================
# 1. 6D CARTESIAN LINEARIZATION BENCHMARK (StreamSculptor-style vs AdjTrack vs NL)
# =============================================================================
@njit(parallel=True, fastmath=False)
def compute_cartesian_adjoint_slices_nb(
    final_xv, strip_t_myr, t_age, dt, M_slices,
    mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc
):
    """Exact 6x3 Cartesian adjoint Jacobian d(x(0), v(0)) / dv(t_slice)."""
    N = final_xv.shape[0]
    nsteps = int(round(t_age / dt))
    slice_step = np.empty(M_slices, dtype=np.int64)
    for k in range(M_slices):
        t_k = -t_age + k * (t_age / (M_slices - 1))
        slice_step[k] = int(round((0.0 - t_k) / dt))

    pos_s = np.empty((M_slices, N, 3), dtype=np.float64)
    vel_s = np.empty((M_slices, N, 3), dtype=np.float64)
    Jv6_s = np.empty((M_slices, N, 6, 3), dtype=np.float64)
    act_s = np.zeros((M_slices, N), dtype=np.uint8)
    H_stride = max(1, int(round(2.0 / dt)))

    for p in prange(N):
        x = final_xv[p, 0]; y = final_xv[p, 1]; z = final_xv[p, 2]
        vx = final_xv[p, 3]; vy = final_xv[p, 4]; vz = final_xv[p, 5]
        Jx = np.zeros((6, 3), dtype=np.float64)
        Jv = np.zeros((6, 3), dtype=np.float64)
        for r in range(3):
            Jx[r, r] = 1.0
            Jv[r + 3, r] = 1.0

        t_strip = strip_t_myr[p]
        k_cur = M_slices - 1
        pos_s[k_cur, p, 0] = x; pos_s[k_cur, p, 1] = y; pos_s[k_cur, p, 2] = z
        vel_s[k_cur, p, 0] = vx; vel_s[k_cur, p, 1] = vy; vel_s[k_cur, p, 2] = vz
        for r in range(6):
            for c in range(3):
                Jv6_s[k_cur, p, r, c] = Jv[r, c]
        if 0.0 >= t_strip:
            act_s[k_cur, p] = 1
        k_cur -= 1

        t = 0.0
        dt_b = -dt
        ax, ay, az = gp.host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
        H = ae._host_hessian(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)

        for bstep in range(1, nsteps + 1):
            for r in range(6):
                for c in range(3):
                    Jx[r, c] += 0.5 * dt * (Jv[r, 0] * H[0, c] + Jv[r, 1] * H[1, c] + Jv[r, 2] * H[2, c])
            for r in range(6):
                for c in range(3):
                    Jv[r, c] += dt * Jx[r, c]
            vx += 0.5 * dt_b * ax; vy += 0.5 * dt_b * ay; vz += 0.5 * dt_b * az
            x += dt_b * vx; y += dt_b * vy; z += dt_b * vz
            t = -bstep * dt
            ax, ay, az = gp.host_acc(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
            vx += 0.5 * dt_b * ax; vy += 0.5 * dt_b * ay; vz += 0.5 * dt_b * az
            if (bstep % H_stride == 0) or (k_cur >= 0 and bstep == slice_step[k_cur]):
                H = ae._host_hessian(x, y, z, t, mode, t_lmc, traj_lmc, a_mw, m_lmc, rs_lmc)
            for r in range(6):
                for c in range(3):
                    Jx[r, c] += 0.5 * dt * (Jv[r, 0] * H[0, c] + Jv[r, 1] * H[1, c] + Jv[r, 2] * H[2, c])
            while k_cur >= 0 and bstep == slice_step[k_cur]:
                pos_s[k_cur, p, 0] = x; pos_s[k_cur, p, 1] = y; pos_s[k_cur, p, 2] = z
                vel_s[k_cur, p, 0] = vx; vel_s[k_cur, p, 1] = vy; vel_s[k_cur, p, 2] = vz
                for r in range(6):
                    for c in range(3):
                        Jv6_s[k_cur, p, r, c] = Jv[r, c]
                if t >= t_strip:
                    act_s[k_cur, p] = 1
                k_cur -= 1
    return pos_s, vel_s, Jv6_s, act_s


@njit(fastmath=False)
def _eval_cart6_realization_nb(enc_sidx, enc_x0, enc_v0, enc_m, enc_rs, pos_s, vel_s, Jv6_s, act_s):
    N = pos_s.shape[1]; K = enc_m.shape[0]
    dxv = np.zeros((N, 6), dtype=np.float64)
    for k in range(K):
        s_idx = enc_sidx[k]
        sx = enc_x0[k, 0]; sy = enc_x0[k, 1]; sz = enc_x0[k, 2]
        svx = enc_v0[k, 0]; svy = enc_v0[k, 1]; svz = enc_v0[k, 2]
        coef_m = -2.0 * gp.G_KPC_MYR * enc_m[k]
        r_s = enc_rs[k]
        for p in range(N):
            if act_s[s_idx, p] == 0:
                continue
            dx = pos_s[s_idx, p, 0] - sx; dy = pos_s[s_idx, p, 1] - sy; dz = pos_s[s_idx, p, 2] - sz
            wx = vel_s[s_idx, p, 0] - svx; wy = vel_s[s_idx, p, 1] - svy; wz = vel_s[s_idx, p, 2] - svz
            w2 = wx * wx + wy * wy + wz * wz + 1e-18
            w = np.sqrt(w2)
            dot = (dx * wx + dy * wy + dz * wz) / w2
            bx = dx - dot * wx; by = dy - dot * wy; bz = dz - dot * wz
            b2 = bx * bx + by * by + bz * bz + 1e-12
            b = np.sqrt(b2)
            fac = (coef_m / (w * b2)) * ae.f_2d_hern_nb(b / r_s)
            dvx = fac * bx; dvy = fac * by; dvz = fac * bz
            for r in range(6):
                dxv[p, r] += Jv6_s[s_idx, p, r, 0] * dvx + Jv6_s[s_idx, p, r, 1] * dvy + Jv6_s[s_idx, p, r, 2] * dvz
    return dxv


@njit(fastmath=False)
def _eval_raw_realization_nb(
    enc_sidx, enc_x0, enc_v0, enc_m, enc_rs,
    phi1_0, phi2_0, vgsr_0, poly_v_c, poly_p2_c,
    pos_s, vel_s, Jv_raw, act_s, dv_cut=30.0
):
    N = phi1_0.shape[0]; K = enc_m.shape[0]
    lut_d = np.zeros((2, 2), dtype=np.float64)
    dp1 = np.zeros(N); dp2 = np.zeros(N); dvr = np.zeros(N)
    t1 = np.empty(N); t2 = np.empty(N); t3 = np.empty(N)
    for k in range(K):
        ae._eval_encounter_vec_nb(
            enc_sidx[k], enc_x0[k, 0], enc_x0[k, 1], enc_x0[k, 2],
            enc_v0[k, 0], enc_v0[k, 1], enc_v0[k, 2],
            enc_m[k], enc_rs[k], 1.0, 0, lut_d,
            pos_s, vel_s, Jv_raw, act_s, t1, t2, t3
        )
        for p in range(N):
            dp1[p] += t1[p]; dp2[p] += t2[p]; dvr[p] += t3[p]
    sv = np.zeros(3); sw = np.zeros(3); cnt = np.zeros(3, dtype=np.int64)
    s1v = np.zeros(3); s2v = np.zeros(3); s1w = np.zeros(3); s2w = np.zeros(3)
    for p in range(N):
        p1 = phi1_0[p] + dp1[p]
        if p1 < -60.0 or p1 >= 0.0:
            continue
        b = 0 if p1 < -40.0 else (1 if p1 < -20.0 else 2)
        pv = (((poly_v_c[0] * p1 + poly_v_c[1]) * p1 + poly_v_c[2]) * p1 + poly_v_c[3]) * p1 + poly_v_c[4]
        dv = (vgsr_0[p] + dvr[p]) - pv
        if abs(dv) >= dv_cut:
            continue
        pp = (((poly_p2_c[0] * p1 + poly_p2_c[1]) * p1 + poly_p2_c[2]) * p1 + poly_p2_c[3]) * p1 + poly_p2_c[4]
        dw = (phi2_0[p] + dp2[p]) - pp
        cnt[b] += 1
        s1v[b] += dv; s2v[b] += dv * dv; s1w[b] += dw; s2w[b] += dw * dw
    for b in range(3):
        n = cnt[b]
        if n >= 5:
            mv = s1v[b] / n; mw = s1w[b] / n
            vv = (s2v[b] - n * mv * mv) / (n - 1); vw = (s2w[b] - n * mw * mw) / (n - 1)
            sv[b] = np.sqrt(vv) if vv > 0.0 else 0.0
            sw[b] = np.sqrt(vw) if vw > 0.0 else 0.0
        else:
            sv[b] = -1.0; sw[b] = 99.0
    return sv, sw, cnt


def run_linearization_benchmark(lmc, n_trials=20):
    """Compare AdjTrack, Cart6 (6D Cartesian linear), and naive Jv_raw 1-to-1 against exact 6D NL."""
    print("\n--- Linearization Benchmark (Exact 6D NL vs AdjTrack vs Cart6 vs Jv_raw) ---", flush=True)
    st = gp.build_base_stream(5.0, 2e4, 0, lmc, N_arm=1200, dt=0.5, t_dissolve_myr=-500.0, seed=42, prog_w0=gp.GD1_PROG_P20)
    adj = ae.build_adjoint_cache(st, lmc, M_slices=81, dt=0.5)
    idx = adj['idx_keep']
    final_xv = np.ascontiguousarray(st['unpert_xv'][idx])
    init_xv_k = np.ascontiguousarray(st['init_xv'][idx])
    strip_step_k = np.ascontiguousarray(st['strip_step'][idx])
    strip_t = -st['t_age'] + strip_step_k.astype(np.float64) * st['dt']
    pos_c, vel_c, Jv6_c, act_c = compute_cartesian_adjoint_slices_nb(
        final_xv, strip_t, st['t_age'], 0.5, 81, 0, lmc['t_lmc'], lmc['traj_lmc'], lmc['a_mw'], 0.0, 10.0
    )
    rate_info = gp.subhalo_rate_and_cdf(st['prog_fwd'], st['t_age'], adj['l_seg'], logM_min=5.0, logM_max=9.0, b_max_fac=5.0)
    lut = ae.get_tnfw_f2d_lut()
    t_slices = adj['t_slices']; M_slices = len(t_slices)
    out = {}

    for Ar_tag, Ar_val in [('H0_CDM_Ar1.0', 1.0), ('H0_Compact_Ar0.25', 0.25)]:
        rng = np.random.default_rng(7100 if Ar_val > 0.5 else 7200)
        sv_nl = np.full((n_trials, 3), np.nan)
        sv_tk = np.full((n_trials, 3), np.nan)
        sv_c6 = np.full((n_trials, 3), np.nan)
        sv_rw = np.full((n_trials, 3), np.nan)
        for tr in range(n_trials):
            K = int(rng.poisson(rate_info['N_tot']))
            sidx_a = np.empty(K, dtype=np.int64); t0_a = np.empty(K)
            x0_a = np.empty((K, 3)); v0_a = np.empty((K, 3))
            m_a = np.empty(K); rs_a = np.empty(K); tau_a = np.ones(K); pr_a = np.zeros(K, dtype=np.int64)
            for k in range(K):
                M_k = 10.0**float(np.interp(rng.random(), rate_info['cdf_M'], rate_info['logM_grid']))
                t_d = float(np.interp(rng.random(), rate_info['cdf_t'], rate_info['ts']))
                s_i = int(np.clip(round((t_d + st['t_age']) / st['t_age'] * (M_slices - 1)), 1, M_slices - 1))
                p1_d = float(rng.uniform(-75.0, 15.0))
                b_d = float(rng.uniform(0.0, 5.0 * gp.rs_vlii(M_k)))
                ang_d = float(rng.uniform(0.0, 2.0 * np.pi))
                X_I, V_I = ae.sample_impact_on_slice(adj, s_i, p1_d, b_d, ang_d, 180.0, rng)
                if X_I is None:
                    s_i = M_slices - 1
                    X_I, V_I = ae.sample_impact_on_slice(adj, s_i, p1_d, b_d, ang_d, 180.0, rng)
                sidx_a[k] = s_i; t0_a[k] = t_slices[s_i]; x0_a[k] = X_I; v0_a[k] = V_I
                m_a[k] = M_k; rs_a[k] = Ar_val * gp.rs_vlii(M_k)

            # 1) Exact 6D NL
            nl_xv = gp.integrate_stream_multi_subhalo_nb(
                st['prog_fwd'], -st['t_age'], st['nsteps'], st['dt'], strip_step_k, init_xv_k,
                st['Msat'], 0.005, st['t_diss_step'], 0,
                lmc['t_lmc'], lmc['traj_lmc'], lmc['a_mw'], 0.0, 10.0,
                x0_a, v0_a, t0_a, m_a, rs_a, tau_a, pr_a, 150.0
            )
            p1_n, p2_n, _, vr_n = gp.sim_to_gd1_obs(nl_xv)
            s_nl, _, _ = gp.measure_stream_stats(p1_n, p2_n, vr_n, st['poly_v'], st['poly_p2'], 30.0)
            # 2) AdjTrack
            s_tk, _, _ = ae.eval_realization_direct_nb(
                sidx_a, x0_a, v0_a, m_a, rs_a, tau_a, pr_a, lut,
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'], adj['pos_s'], adj['vel_s'], adj['Jv_s'], adj['act_s'], 30.0
            )
            # 3) Cart6 (StreamSculptor 6D Cartesian linear perturbation)
            dxv = _eval_cart6_realization_nb(sidx_a, x0_a, v0_a, m_a, rs_a, pos_c, vel_c, Jv6_c, act_c)
            p1_6, p2_6, _, vr_6 = gp.sim_to_gd1_obs(final_xv + dxv)
            s_c6, _, _ = gp.measure_stream_stats(p1_6, p2_6, vr_6, st['poly_v'], st['poly_p2'], 30.0)
            # 4) Naive Jv_raw
            s_rw, _, _ = _eval_raw_realization_nb(
                sidx_a, x0_a, v0_a, m_a, rs_a,
                adj['phi1_0'], adj['phi2_0'], adj['vgsr_0'], adj['poly_v_coef'], adj['poly_p2_coef'],
                adj['pos_s'], adj['vel_s'], adj['Jv_raw'], adj['act_s'], 30.0
            )
            if np.all(np.isfinite(s_nl)) and np.all(s_tk >= 0) and np.all(np.isfinite(s_c6)) and np.all(s_rw >= 0):
                sv_nl[tr] = s_nl; sv_tk[tr] = s_tk; sv_c6[tr] = s_c6; sv_rw[tr] = s_rw

        ok = np.all(np.isfinite(sv_nl), axis=1)
        out[Ar_tag] = {'n_ok': int(np.sum(ok))}
        for mname, arr in [('AdjTrack', sv_tk[ok]), ('Cart6', sv_c6[ok]), ('Jv_raw', sv_rw[ok])]:
            diff = np.abs(arr - sv_nl[ok])
            bias = arr - sv_nl[ok]
            out[Ar_tag][mname] = {
                'med_abs_err_kms': round(float(np.median(diff)), 4),
                'p90_abs_err_kms': round(float(np.percentile(diff, 90)), 4),
                'med_bias_kms': round(float(np.median(bias)), 4),
                'max_vr_q50_84': [round(float(x), 3) for x in np.percentile(np.max(arr, axis=1), [50, 84])],
            }
        out[Ar_tag]['NL_exact'] = {
            'max_vr_q50_84': [round(float(x), 3) for x in np.percentile(np.max(sv_nl[ok], axis=1), [50, 84])]
        }
        print(f"  [{Ar_tag}] NL={out[Ar_tag]['NL_exact']['max_vr_q50_84']} | "
              f"AdjTrack med={out[Ar_tag]['AdjTrack']['med_abs_err_kms']:.4f} p90={out[Ar_tag]['AdjTrack']['p90_abs_err_kms']:.3f} | "
              f"Cart6 med={out[Ar_tag]['Cart6']['med_abs_err_kms']:.4f} p90={out[Ar_tag]['Cart6']['p90_abs_err_kms']:.3f} | "
              f"Jv_raw med={out[Ar_tag]['Jv_raw']['med_abs_err_kms']:.4f} p90={out[Ar_tag]['Jv_raw']['p90_abs_err_kms']:.3f}",
              flush=True)
    return out


# =============================================================================
# 2. ONE-INGREDIENT-AT-A-TIME STATIC CONTROL ABLATION
# =============================================================================
@njit(parallel=True, fastmath=False)
def _fill_pool_shrinkb_nb(
    sidx_arr, xs_arr, bhat_arr, b0_arr, v0_arr, m_arr, rs_mat, ar_grid,
    pos_s, vel_s, Jv_s, act_s
):
    L = m_arr.shape[0]; NA = rs_mat.shape[1]; N = pos_s.shape[1]
    pool = np.empty((L, NA, 3, N), dtype=np.float32)
    lut_dummy = np.zeros((2, 2), dtype=np.float64)
    for l in prange(L):
        s_idx = sidx_arr[l]
        svx = v0_arr[l, 0]; svy = v0_arr[l, 1]; svz = v0_arr[l, 2]
        m_sub = m_arr[l]
        t1 = np.empty(N, dtype=np.float64)
        t2 = np.empty(N, dtype=np.float64)
        t3 = np.empty(N, dtype=np.float64)
        for a in range(NA):
            ba = b0_arr[l] * ar_grid[a]
            sx = xs_arr[l, 0] + ba * bhat_arr[l, 0]
            sy = xs_arr[l, 1] + ba * bhat_arr[l, 1]
            sz = xs_arr[l, 2] + ba * bhat_arr[l, 2]
            ae._eval_encounter_vec_nb(
                s_idx, sx, sy, sz, svx, svy, svz,
                m_sub, rs_mat[l, a], 1.0, 0, lut_dummy,
                pos_s, vel_s, Jv_s, act_s, t1, t2, t3
            )
            for p in range(N):
                pool[l, a, 0, p] = np.float32(t1[p])
                pool[l, a, 1, p] = np.float32(t2[p])
                pool[l, a, 2, p] = np.float32(t3[p])
    return pool


@njit(fastmath=False)
def _eval_poly4(c, x):
    return (((c[0] * x + c[1]) * x + c[2]) * x + c[3]) * x + c[4]


@njit(parallel=True, fastmath=False)
def simulate_batch_raw_nb(
    pool, L_per_bin, lam_mat, log_ar_mat,
    phi1_0, phi2_0, vgsr_0, poly_v_c, poly_p2_c,
    dv_cut, seed
):
    N_sim = lam_mat.shape[0]; N_keep = phi1_0.shape[0]; NA = ae.LOG_AR_GRID.shape[0]
    out_sv = np.empty((N_sim, 3), dtype=np.float64)
    out_sw = np.empty((N_sim, 3), dtype=np.float64)
    out_cnt = np.empty((N_sim, 3), dtype=np.int64)
    for i in prange(N_sim):
        st = np.uint64(seed + i * 11400714819323198485)
        if st == 0:
            st = np.uint64(123456789)
        dp1 = np.zeros(N_keep, dtype=np.float64)
        dp2 = np.zeros(N_keep, dtype=np.float64)
        dvr = np.zeros(N_keep, dtype=np.float64)
        for b in range(8):
            lam = lam_mat[i, b]
            if lam <= 0.0:
                continue
            if lam < 30.0:
                L_exp = np.exp(-lam); k_cnt = 0; prod = 1.0
                while True:
                    st ^= st >> np.uint64(12); st ^= st << np.uint64(25); st ^= st >> np.uint64(27)
                    u = ((st * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)
                    if u <= 0.0:
                        u = 1e-16
                    prod *= u
                    if prod <= L_exp:
                        break
                    k_cnt += 1
            else:
                st ^= st >> np.uint64(12); st ^= st << np.uint64(25); st ^= st >> np.uint64(27)
                u1 = ((st * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)
                st ^= st >> np.uint64(12); st ^= st << np.uint64(25); st ^= st >> np.uint64(27)
                u2 = ((st * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)
                if u1 < 1e-16:
                    u1 = 1e-16
                z = np.sqrt(-2.0 * np.log(u1)) * np.cos(6.283185307179586 * u2)
                k_cnt = int(round(lam + np.sqrt(lam) * z))
                if k_cnt < 0:
                    k_cnt = 0
            if k_cnt == 0:
                continue
            lar = log_ar_mat[i, b]
            if lar <= ae.LOG_AR_GRID[0]:
                a0 = 0; a1 = 0; wa = 0.0
            elif lar >= ae.LOG_AR_GRID[NA - 1]:
                a0 = NA - 1; a1 = NA - 1; wa = 0.0
            else:
                a0 = 0
                for aa in range(NA - 1):
                    if lar >= ae.LOG_AR_GRID[aa] and lar <= ae.LOG_AR_GRID[aa + 1]:
                        a0 = aa; break
                a1 = a0 + 1
                wa = (lar - ae.LOG_AR_GRID[a0]) / (ae.LOG_AR_GRID[a1] - ae.LOG_AR_GRID[a0])
            w0 = 1.0 - wa; base_l = b * L_per_bin
            for _ in range(k_cnt):
                st ^= st >> np.uint64(12); st ^= st << np.uint64(25); st ^= st >> np.uint64(27)
                l_idx = base_l + int((st * np.uint64(2685821657736338717)) % np.uint64(L_per_bin))
                if a0 == a1:
                    for p in range(N_keep):
                        dp1[p] += pool[l_idx, a0, 0, p]
                        dp2[p] += pool[l_idx, a0, 1, p]
                        dvr[p] += pool[l_idx, a0, 2, p]
                else:
                    for p in range(N_keep):
                        dp1[p] += w0 * pool[l_idx, a0, 0, p] + wa * pool[l_idx, a1, 0, p]
                        dp2[p] += w0 * pool[l_idx, a0, 1, p] + wa * pool[l_idx, a1, 1, p]
                        dvr[p] += w0 * pool[l_idx, a0, 2, p] + wa * pool[l_idx, a1, 2, p]
        sv = np.zeros(3); sw = np.zeros(3); cnt = np.zeros(3, dtype=np.int64)
        s1v = np.zeros(3); s2v = np.zeros(3); s1w = np.zeros(3); s2w = np.zeros(3)
        for p in range(N_keep):
            p1 = phi1_0[p] + dp1[p]
            if p1 < -60.0 or p1 >= 0.0:
                continue
            b = 0 if p1 < -40.0 else (1 if p1 < -20.0 else 2)
            dv = (vgsr_0[p] + dvr[p]) - _eval_poly4(poly_v_c, p1)
            if abs(dv) >= dv_cut:
                continue
            dw = (phi2_0[p] + dp2[p]) - _eval_poly4(poly_p2_c, p1)
            cnt[b] += 1
            s1v[b] += dv; s2v[b] += dv * dv; s1w[b] += dw; s2w[b] += dw * dw
        for b in range(3):
            n = cnt[b]
            if n >= 5:
                mv = s1v[b] / n; mw = s1w[b] / n
                vv = (s2v[b] - n * mv * mv) / (n - 1); vw = (s2w[b] - n * mw * mw) / (n - 1)
                sv[b] = np.sqrt(vv) if vv > 0.0 else 0.0
                sw[b] = np.sqrt(vw) if vw > 0.0 else 0.0
            else:
                sv[b] = -1.0; sw[b] = 99.0
        for j in range(3):
            out_sv[i, j] = sv[j]; out_sw[i, j] = sw[j]; out_cnt[i, j] = cnt[j]
    return out_sv, out_sw, out_cnt


def compute_l_full(base):
    m = base['primary_mask'] & (base['phi1'] > -150.0) & (base['phi1'] < 55.0)
    p1 = base['phi1'][m]
    edges = np.linspace(max(-150.0, np.percentile(p1, 1)), min(55.0, np.percentile(p1, 99)), 25)
    pts = [np.median(base['unpert_xv'][m][(p1 >= edges[j]) & (p1 < edges[j + 1]), :3], axis=0)
           for j in range(24) if np.sum((p1 >= edges[j]) & (p1 < edges[j + 1])) >= 3]
    return float(np.sum(np.linalg.norm(np.diff(np.array(pts), axis=0), axis=1)))


def build_pool_flexible(adj_cache, shrink_b=False, use_raw_jac=False,
                        b_max_fac=5.0, L_per_bin=350, seed=12345):
    base = adj_cache['base']
    rng = np.random.default_rng(seed)
    l_seg = adj_cache['l_seg']
    l_full = compute_l_full(base)
    rate_info = gp.subhalo_rate_and_cdf(
        base['prog_fwd'], base['t_age'], l_seg,
        logM_min=5.0, logM_max=9.0, b_max_fac=b_max_fac,
        disk_factor=1.0, gamma_evol=0.0, host_mode=0, lmc_boost=1.0, M_hm=0.0, norm=1.0
    )
    lam_cdm = np.zeros(8)
    lm_g = rate_info['logM_grid']; rd_g = rate_info['rate_dlogM']
    for b in range(8):
        sub_lm = np.linspace(ae.MASS_BIN_EDGES[b], ae.MASS_BIN_EDGES[b + 1], 50)
        lam_cdm[b] = float(np.trapezoid(np.interp(sub_lm, lm_g, rd_g), sub_lm))

    M_slices = len(adj_cache['t_slices'])
    L_tot = 8 * L_per_bin
    sidx_arr = np.empty(L_tot, dtype=np.int64)
    xs_arr = np.empty((L_tot, 3)); bhat_arr = np.empty((L_tot, 3))
    b0_arr = np.empty(L_tot); v0_arr = np.empty((L_tot, 3)); m_arr = np.empty(L_tot)
    rs_mat = np.empty((L_tot, len(ae.AR_GRID)))
    p1_lo, p1_hi = adj_cache['phi1_imp_range']

    for b in range(8):
        sub_lm = np.linspace(ae.MASS_BIN_EDGES[b], ae.MASS_BIN_EDGES[b + 1], 64)
        sub_rd = np.interp(sub_lm, lm_g, rd_g)
        sub_cdf = np.cumsum(sub_rd); sub_cdf = (sub_cdf - sub_cdf[0]) / max(sub_cdf[-1] - sub_cdf[0], 1e-30)
        M_draw = 10.0**np.interp(rng.random(L_per_bin), sub_cdf, sub_lm)
        t_draw = np.interp(rng.random(L_per_bin), rate_info['cdf_t'], rate_info['ts'])
        s_draw = np.clip(np.round((t_draw + base['t_age']) / base['t_age'] * (M_slices - 1)).astype(np.int64), 1, M_slices - 1)
        phi1_draw = rng.uniform(p1_lo, p1_hi, L_per_bin)
        b_draw = rng.uniform(0.0, 1.0, L_per_bin) * (b_max_fac * gp.rs_vlii(M_draw))
        ang_draw = rng.uniform(0.0, 2.0 * np.pi, L_per_bin)
        for j in range(L_per_bin):
            idx = b * L_per_bin + j; s_i = int(s_draw[j])
            phi1_0 = adj_cache['phi1_0']; act = adj_cache['act_s'][s_i] == 1
            m = act & (np.abs(phi1_0 - phi1_draw[j]) < 1.5)
            if np.sum(m) < 3:
                m = act & (np.abs(phi1_0 - phi1_draw[j]) < 4.0)
            if np.sum(m) < 3:
                act_idx = np.where(act)[0]
                if len(act_idx) == 0:
                    s_i = M_slices - 1; act_idx = np.where(adj_cache['act_s'][s_i] == 1)[0]
                near = act_idx[np.argsort(np.abs(phi1_0[act_idx] - phi1_draw[j]))[:min(10, len(act_idx))]]
                x_s = np.mean(adj_cache['pos_s'][s_i, near], axis=0); v_s = np.mean(adj_cache['vel_s'][s_i, near], axis=0)
            else:
                x_s = np.mean(adj_cache['pos_s'][s_i, m], axis=0); v_s = np.mean(adj_cache['vel_s'][s_i, m], axis=0)
            T = v_s / np.linalg.norm(v_s)
            B = np.cross(x_s, v_s); B /= np.linalg.norm(B)
            N_v = np.cross(B, T)
            sig = 180.0 * gp.KMS_TO_KPC_MYR
            v_par = rng.normal(0.0, sig)
            w_perp = np.sqrt(rng.chisquare(3.0)) * sig * (-1.0 if rng.random() < 0.5 else 1.0)
            V_I = v_par * T + w_perp * (-N_v * np.sin(ang_draw[j]) + B * np.cos(ang_draw[j]))
            b_hat = N_v * np.cos(ang_draw[j]) + B * np.sin(ang_draw[j])
            sidx_arr[idx] = s_i; xs_arr[idx] = x_s; bhat_arr[idx] = b_hat
            b0_arr[idx] = b_draw[j]; v0_arr[idx] = V_I; m_arr[idx] = M_draw[j]
            rs_mat[idx, :] = gp.rs_vlii(M_draw[j]) * ae.AR_GRID

    ar_b = ae.AR_GRID if shrink_b else np.ones_like(ae.AR_GRID)
    Jv_use = adj_cache['Jv_raw'] if use_raw_jac else adj_cache['Jv_s']
    pool = _fill_pool_shrinkb_nb(
        sidx_arr, xs_arr, bhat_arr, b0_arr, v0_arr, m_arr, rs_mat, ar_b,
        adj_cache['pos_s'], adj_cache['vel_s'], Jv_use, adj_cache['act_s']
    )
    return {'pool': pool, 'L_per_bin': L_per_bin, 'lam_cdm': lam_cdm,
            'l_ratio': l_full / max(l_seg, 1e-6), 'use_raw_jac': use_raw_jac}


def sample_prior_flex(mtype, N_sim, rng, norm_min=0.05, norm_max=3.0, tri_alpha=False):
    l_min, l_max = np.log10(0.1), np.log10(2.0)
    if mtype == 'fixed_cdm':
        return {'norm': np.ones(N_sim), 'M_hm': np.zeros(N_sim), 'log_ar_8': np.zeros((N_sim, 8)), 'log_ar_dec': np.zeros((N_sim, 4))}
    norm = 10.0**rng.uniform(np.log10(norm_min), np.log10(norm_max), N_sim)
    if mtype == 'model1_cdm_shmf':
        lar = rng.uniform(l_min, l_max, N_sim)
        return {'norm': norm, 'M_hm': np.zeros(N_sim), 'log_ar_8': np.repeat(lar[:, None], 8, 1), 'log_ar_dec': np.repeat(lar[:, None], 4, 1)}
    elif mtype == 'model2':
        a1 = rng.uniform(l_min, l_max, N_sim); a2 = rng.uniform(5.0, 9.0, N_sim)
        if tri_alpha:
            u1 = rng.uniform(0.0, 1.0, N_sim); u2 = rng.uniform(0.0, 1.0, N_sim)
            alp1 = np.maximum(u1, u2); alp2 = np.minimum(u1, u2)
        else:
            alp1 = rng.uniform(0.0, 1.0, N_sim); alp2 = rng.uniform(0.0, 1.0, N_sim) * alp1
        lm8 = ae.MASS_BIN_CENTERS[None, :]
        lar8 = np.clip(np.where(lm8 < a2[:, None], a1[:, None] + alp1[:, None] * (lm8 - a2[:, None]),
                                a1[:, None] + alp2[:, None] * (lm8 - a2[:, None])), l_min, l_max)
        lm_e = np.array([5.0, 6.0, 7.0, 8.0])[None, :]
        lar_d = np.clip(np.where(lm_e < a2[:, None], a1[:, None] + alp1[:, None] * (lm_e - a2[:, None]),
                                 a1[:, None] + alp2[:, None] * (lm_e - a2[:, None])), l_min, l_max)
        return {'norm': norm, 'M_hm': np.zeros(N_sim), 'log_ar_8': lar8, 'log_ar_dec': lar_d}
    raise ValueError(mtype)


def run_config(name, adjs, pools, obs_grid, pdf3, use_l_full=False, norm_min=0.05, tri_alpha=False,
               width_mode='rms', w_max=0.75, literal_cnt=False, N_cdm=6000, N_pr=15000):
    sv_c_l, sw_c_l, cn_c_l, cu_c_l = [], [], [], []
    sv_1_l, sw_1_l, cn_1_l, cu_1_l, pr_1_l = [], [], [], [], []
    sv_2_l, sw_2_l, cn_2_l, cu_2_l, pr_2_l = [], [], [], [], []
    n_encs = []
    for mi, (adj, pd) in enumerate(zip(adjs, pools)):
        z0 = np.zeros(adj['N_keep'])
        _, _, cu0 = ae._measure_binned_nb(adj['phi1_0'], adj['dp2_0'], adj['dv_0'], z0, z0, z0, 30.0)
        dummy_sp = np.zeros((1, 3, adj['N_keep']), dtype=np.float32)
        lam_use = pd['lam_cdm'] * (pd['l_ratio'] if use_l_full else 1.0)
        n_encs.append(float(np.sum(lam_use)))
        rng = np.random.default_rng(1000 + mi * 71)
        for ti, (tag, Nr, svl, swl, cnl, cul, prl) in enumerate([
            ('fixed_cdm', N_cdm, sv_c_l, sw_c_l, cn_c_l, cu_c_l, None),
            ('model1_cdm_shmf', N_pr, sv_1_l, sw_1_l, cn_1_l, cu_1_l, pr_1_l),
            ('model2', N_pr, sv_2_l, sw_2_l, cn_2_l, cu_2_l, pr_2_l),
        ]):
            pr = sample_prior_flex(tag, Nr, rng, norm_min=norm_min, tri_alpha=tri_alpha)
            lam = ae.compute_lam_mat(lam_use, pr['norm'], pr['M_hm'])
            seed = 50000 + mi * 1009 + ti * 10007
            if pd['use_raw_jac']:
                sv, sw, cnt = simulate_batch_raw_nb(
                    pd['pool'], pd['L_per_bin'], lam, pr['log_ar_8'],
                    adj['phi1_0'], adj['phi2_0'], adj['vgsr_0'], adj['poly_v_coef'], adj['poly_p2_coef'],
                    30.0, seed
                )
            else:
                sv, sw, cnt = ae.simulate_batch_from_pool_nb(
                    pd['pool'], pd['L_per_bin'], lam, pr['log_ar_8'],
                    adj['phi1_0'], adj['dp2_0'], adj['dv_0'], dummy_sp, 0, 30.0, seed
                )
            svl.append(sv); swl.append(sw); cnl.append(cnt)
            cul.append(np.repeat(cu0[None, :], Nr, axis=0))
            if prl is not None:
                prl.append(pr)

    def cat_pr(pl):
        return {k: np.concatenate([p[k] for p in pl], 0) for k in ['norm', 'M_hm', 'log_ar_dec']}

    sv_c, sw_c, cn_c, cu_c = np.vstack(sv_c_l), np.vstack(sw_c_l), np.vstack(cn_c_l), np.vstack(cu_c_l)
    sv_1, sw_1, cn_1, cu_1, pr_1 = np.vstack(sv_1_l), np.vstack(sw_1_l), np.vstack(cn_1_l), np.vstack(cu_1_l), cat_pr(pr_1_l)
    sv_2, sw_2, cn_2, cu_2, pr_2 = np.vstack(sv_2_l), np.vstack(sw_2_l), np.vstack(cn_2_l), np.vstack(cu_2_l), cat_pr(pr_2_l)

    ev_c = ae.evaluate_abc_and_exact(sv_c, sw_c, cn_c, obs_grid, pdf3, w_max=w_max, width_mode=width_mode, cnt_unpert=None if literal_cnt else cu_c)
    ev_1 = ae.evaluate_abc_and_exact(sv_1, sw_1, cn_1, obs_grid, pdf3, w_max=w_max, width_mode=width_mode, cnt_unpert=None if literal_cnt else cu_1)
    ev_2 = ae.evaluate_abc_and_exact(sv_2, sw_2, cn_2, obs_grid, pdf3, w_max=w_max, width_mode=width_mode, cnt_unpert=None if literal_cnt else cu_2)

    Ar1 = 10.0**pr_1['log_ar_dec'][:, 0]
    m_cmp = (Ar1 <= 0.35) & (pr_1['norm'] >= 0.7) & (pr_1['norm'] <= 1.4)
    bf = float(np.mean(ev_1['w_rb'][m_cmp]) / max(ev_c['mean_w_rb'], 1e-30))
    w1_cn = np.where((pr_1['norm'] >= 0.7) & (pr_1['norm'] <= 1.4), ev_1['w_rb'], 0.0)
    q1_cn = ae.weighted_quantile(Ar1, w1_cn, [0.16, 0.50, 0.68, 0.84, 0.95])
    q1_all = ae.weighted_quantile(Ar1, ev_1['w_rb'], [0.50, 0.68, 0.95])
    fsub1 = ae.weighted_quantile(pr_1['norm'] * 0.0745, ev_1['w_rb'], [0.16, 0.50, 0.84])

    m2_68 = []; m2_95 = []
    for di, lM in enumerate([5, 6, 7]):
        ar2 = 10.0**pr_2['log_ar_dec'][:, di]
        q2 = ae.weighted_quantile(ar2, ev_2['w_rb'], [0.68, 0.95])
        m2_68.append(round(ae.ar_to_c_m2_at_M200(10.0**lM, q2[0], 'vlii_hern'), 1))
        m2_95.append(round(ae.ar_to_c_m2_at_M200(10.0**lM, q2[1], 'vlii_hern'), 1))
    cdm_q = np.round(np.percentile(np.max(sv_c, axis=1), [50, 84, 95]), 2)
    print(f"[{name:24s}] <N>={np.mean(n_encs):5.1f} CDM={cdm_q} | BF={bf:6.2f} ESS1={ev_1['ess_rb']:5.0f} ESS2={ev_2['ess_rb']:5.0f} | "
          f"M1cn=[{q1_cn[1]:.2f},{q1_cn[2]:.2f},{q1_cn[4]:.2f}] all95={q1_all[2]:.2f} | M2_68={m2_68} 95={m2_95}", flush=True)
    return {
        'BF': round(bf, 4),
        'M1c_cn_q': [round(float(x), 4) for x in q1_cn],
        'M1c_all_q': [round(float(x), 4) for x in q1_all],
        'fsub_q': [round(float(x), 5) for x in fsub1],
        'M2_68LL': m2_68,
        'M2_95LL': m2_95,
        'ESS1': round(float(ev_1['ess_rb']), 1),
        'ESS2': round(float(ev_2['ess_rb']), 1),
        'cdm_max_q': [float(x) for x in cdm_q],
        'mean_N': round(float(np.mean(n_encs)), 2),
    }


def main():
    t0 = time.time()
    assert gp.run_profile_unit_tests()
    lmc = gp.load_lmc_tracks(os.path.join(DATA_DIR, 'lmc_mw_tracks.npz'))
    obs = np.load(os.path.join(DATA_DIR, 'obs_posteriors.npz'))
    sgrid = obs['sgrid']
    D0_old = obs['D0_nib26']
    D0_f10 = obs['D0_fig10']

    results = {
        'target_nibauer26': {
            'M2_68LL': [422.0, 190.0, 90.0],
            'M2_95LL': [115.0, 57.0, 27.0],
            'M1_cn_Ar_med': 0.30,
        },
        'linearization_benchmark': run_linearization_benchmark(lmc, n_trials=20),
        'static_ablation': {},
    }
    res = results['static_ablation']

    print("\n--- One-Ingredient-at-a-Time Static Control Ablation (L_per_bin=350, N_cdm=36k, N_pr=90k) ---", flush=True)
    # ---- BLOCK 1: p20 (Nibauer+25 App. A) ----
    adjs_p20 = []
    for age in [3.5, 5.0, 8.0]:
        for Msat in [2e4, 1e5]:
            td_p = -1500.0 if (age <= 3.6 and Msat < 5e4) else -500.0
            na_p = 2500 if (age <= 3.6 and Msat < 5e4) else 1500
            st_p = gp.build_base_stream(age, Msat, 0, lmc, N_arm=na_p, dt=0.5, t_dissolve_myr=td_p, seed=42, prog_w0=gp.GD1_PROG_P20)
            adjs_p20.append(ae.build_adjoint_cache(st_p, lmc, M_slices=81, dt=0.5))

    p = [build_pool_flexible(a, shrink_b=False, use_raw_jac=False, L_per_bin=350, seed=100 + i) for i, a in enumerate(adjs_p20)]
    res['S0_A0_baseline']      = run_config('S0_A0_baseline',      adjs_p20, p, sgrid, D0_old)
    res['S1_only_D0_fig10']    = run_config('S1_only_D0_fig10',    adjs_p20, p, sgrid, D0_f10)
    res['S3_only_norm_1e-3']   = run_config('S3_only_norm_1e-3',   adjs_p20, p, sgrid, D0_old, norm_min=1e-3)
    res['S5_only_l_full']      = run_config('S5_only_l_full',      adjs_p20, p, sgrid, D0_old, use_l_full=True)
    res['S7_only_lit_cuts']    = run_config('S7_only_lit_cuts',    adjs_p20, p, sgrid, D0_old, width_mode='max', literal_cnt=True)
    res['S8_only_tri_alpha']   = run_config('S8_only_tri_alpha',   adjs_p20, p, sgrid, D0_old, tri_alpha=True)
    res['C1_p20_fig10_norm']   = run_config('C1_p20_fig10_norm',   adjs_p20, p, sgrid, D0_f10, norm_min=1e-3, literal_cnt=True)
    del p; gc.collect()

    p = [build_pool_flexible(a, shrink_b=True, use_raw_jac=False, L_per_bin=350, seed=100 + i) for i, a in enumerate(adjs_p20)]
    res['S4_only_shrink_b']    = run_config('S4_only_shrink_b',    adjs_p20, p, sgrid, D0_old)
    res['C2_p20_fig10_shrk']   = run_config('C2_p20_fig10_shrk',   adjs_p20, p, sgrid, D0_f10, norm_min=1e-3, literal_cnt=True)
    res['C3_p20_fig10_sh_lf']  = run_config('C3_p20_fig10_sh_lf',  adjs_p20, p, sgrid, D0_f10, use_l_full=True, norm_min=1e-3, literal_cnt=True)
    del p; gc.collect()

    p = [build_pool_flexible(a, shrink_b=False, use_raw_jac=True, L_per_bin=350, seed=100 + i) for i, a in enumerate(adjs_p20)]
    res['S6_only_Jv_raw']      = run_config('S6_only_Jv_raw',      adjs_p20, p, sgrid, D0_old)
    del p, adjs_p20; gc.collect()

    # ---- BLOCK 2: m21 (StreamSculptor GD1_progenitor.npy, t_diss=-200 Myr) ----
    adjs_m21 = []
    for age in [3.5, 5.0, 8.0]:
        for Msat in [2e4, 1e5]:
            st_m = gp.build_base_stream(age, Msat, 0, lmc, N_arm=1500, dt=0.5, t_dissolve_myr=-200.0, seed=42, prog_w0=gp.GD1_PROG_M21)
            adjs_m21.append(ae.build_adjoint_cache(st_m, lmc, M_slices=81, dt=0.5))

    p = [build_pool_flexible(a, shrink_b=False, use_raw_jac=False, L_per_bin=350, seed=200 + i) for i, a in enumerate(adjs_m21)]
    res['S2_only_prog_m21']    = run_config('S2_only_prog_m21',    adjs_m21, p, sgrid, D0_old)
    res['C4_m21_fig10_prod']   = run_config('C4_m21_fig10_prod',   adjs_m21, p, sgrid, D0_f10)
    res['C5_m21_fig10_norm']   = run_config('C5_m21_fig10_norm',   adjs_m21, p, sgrid, D0_f10, norm_min=1e-3, literal_cnt=True)
    del p; gc.collect()

    p = [build_pool_flexible(a, shrink_b=True, use_raw_jac=False, L_per_bin=350, seed=200 + i) for i, a in enumerate(adjs_m21)]
    res['C6_m21_fig10_shrk']   = run_config('C6_m21_fig10_shrk',   adjs_m21, p, sgrid, D0_f10, norm_min=1e-3, literal_cnt=True)
    res['C7_m21_fig10_sh_lf']  = run_config('C7_m21_fig10_sh_lf',  adjs_m21, p, sgrid, D0_f10, use_l_full=True, norm_min=1e-3, literal_cnt=True)
    del p, adjs_m21; gc.collect()

    results['total_elapsed_s'] = round(time.time() - t0, 1)
    with open(OUT_JSON, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\n=== STATIC CONTROL ABLATION COMPLETED in {results['total_elapsed_s']:.1f}s -> {OUT_JSON} ===", flush=True)


if __name__ == '__main__':
    main()
