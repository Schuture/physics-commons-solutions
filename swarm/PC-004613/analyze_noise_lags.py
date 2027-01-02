#!/usr/bin/env python3
"""
analyze_noise_lags.py
Multi-lag Kramers-Moyal variance scaling, deterministic-drift/advection residual separation,
Fourier-mode timescale analysis, and synthetic white-vs-colored SDE controls for PC-004613.

Usage:
  # Run fast (<4 s) synthetic white vs. colored SDE controls (used by reproduce.sh --offline):
  python3 analyze_noise_lags.py --synthetic_only --out data/synthetic_sde_controls.json

  # Run full multi-lag & residual analysis on a float32 field dump from waleffe4_sim --dump or rft_dp --dump:
  python3 analyze_noise_lags.py dump.bin --Nx 128 --Nz 128 --Lx 80 --Lz 80 --dt_samp 1.0 --out lags.json
"""
import argparse
import json
import math
import os
import numpy as np


def make_kgrid(Nx, Nz, Lx, Lz):
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)[:, None]
    kz = 2.0 * np.pi * np.fft.rfftfreq(Nz, d=Lz / Nz)[None, :]
    return kx, kz, kx**2 + kz**2


def gaussian_filter_series(field, ell, kx, kz, k2, need_derivs=False):
    T, Nx, Nz = field.shape
    g = np.exp(-0.5 * (ell**2) * k2)
    fhat = np.fft.rfft2(field, axes=(1, 2))
    qf = np.fft.irfft2(fhat * g[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
    if not need_derivs:
        return qf
    lap = np.fft.irfft2(fhat * (-k2 * g)[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
    dqx = np.fft.irfft2(fhat * (1j * kx * g)[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
    dqz = np.fft.irfft2(fhat * (1j * kz * g)[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
    return qf, lap, dqx, dqz


def fit_power_law(q_arr, y_arr, q_lo_frac=0.05, q_hi_frac=0.65, q_range=None):
    mask = np.isfinite(q_arr) & np.isfinite(y_arr) & (q_arr > 0) & (y_arr > 0)
    q, y = q_arr[mask], y_arr[mask]
    if len(q) < 4:
        return None
    if q_range is not None:
        m2 = (q >= q_range[0]) & (q <= q_range[1])
    else:
        lo, hi = np.quantile(q, [q_lo_frac, q_hi_frac])
        m2 = (q >= lo) & (q <= hi)
    q, y = q[m2], y[m2]
    if len(q) < 4:
        return None
    lx, ly = np.log(q), np.log(y)
    sl, ic = np.polyfit(lx, ly, 1)
    resid = ly - (sl * lx + ic)
    se = float(math.sqrt(np.sum(resid**2) / max(len(lx) - 2, 1) / max(np.sum((lx - lx.mean())**2), 1e-30)))
    r2 = float(np.corrcoef(lx, ly)[0, 1]**2)
    return {"alpha": float(sl), "se": se, "r2": r2, "pref": float(math.exp(ic)), "n_bins": int(len(lx)),
            "q_min": float(q.min()), "q_max": float(q.max())}


def conditional_stats(q0_arr, dy_arr, bins_edges, stride_x=2):
    q0 = q0_arr[:, ::stride_x, ::stride_x].ravel().astype(np.float64)
    dy = dy_arr[:, ::stride_x, ::stride_x].ravel().astype(np.float64)
    NB = len(bins_edges) - 1
    lq_min = math.log(bins_edges[0])
    dlq = (math.log(bins_edges[-1]) - lq_min) / NB
    valid = (q0 > bins_edges[0]) & (q0 < bins_edges[-1])
    q0v, dyv = q0[valid], dy[valid]
    bi = np.clip(np.floor((np.log(q0v) - lq_min) / dlq).astype(np.int64), 0, NB - 1)
    cnt = np.bincount(bi, minlength=NB).astype(np.float64)
    sq = np.bincount(bi, weights=q0v, minlength=NB)
    s1 = np.bincount(bi, weights=dyv, minlength=NB)
    s2 = np.bincount(bi, weights=dyv * dyv, minlength=NB)
    ok = cnt >= 200
    qm = np.where(ok, sq / np.maximum(cnt, 1), np.nan)
    m1 = np.where(ok, s1 / np.maximum(cnt, 1), np.nan)
    m2 = np.where(ok, s2 / np.maximum(cnt, 1), np.nan)
    var = np.where(ok, np.maximum(m2 - m1 * m1, 0.0), np.nan)
    return cnt, qm, m1, var


def autocorr_1d(arr, max_lag):
    T = arr.shape[0]
    a = arr[:, ::4, ::4].reshape(T, -1).astype(np.float64)
    ac_c = a - a.mean()
    var0 = np.mean(ac_c**2)
    if var0 < 1e-30:
        return np.zeros(max_lag + 1)
    out = np.zeros(max_lag + 1)
    out[0] = 1.0
    for lag in range(1, max_lag + 1):
        out[lag] = np.mean(ac_c[:-lag] * ac_c[lag:]) / var0
    return out


def run_synthetic_sde_controls():
    """Exact synthetic SDE controls distinguishing white noise (gamma_lag~1) from smooth colored evolution (gamma_lag~2 -> rollover)."""
    rng = np.random.default_rng(12345)
    N = 4096
    dt = 0.05
    n_burn = 2000
    n_steps = 8000
    samp = 4
    dt_s = dt * samp  # 0.20
    n_rec = n_steps // samp
    r, u = 0.06, 1.0

    def eval_series(Q, label):
        lags = [1, 2, 4, 8, 16, 32, 64, 128]
        bins = np.exp(np.linspace(math.log(2e-3), math.log(0.15), 20))
        lq0 = math.log(bins[0])
        dlq = (math.log(bins[-1]) - lq0) / (len(bins) - 1)
        prev_v, prev_dtau = None, None
        rows = []
        for lg in lags:
            dtau = lg * dt_s
            q0 = Q[:-lg].ravel()
            dq = (Q[lg:] - Q[:-lg]).ravel()
            ok = (q0 > bins[0]) & (q0 < bins[-1])
            q0v, dqv = q0[ok], dq[ok]
            bi = np.clip(np.floor((np.log(q0v) - lq0) / dlq).astype(int), 0, len(bins) - 2)
            cnt = np.bincount(bi, minlength=len(bins) - 1)
            sq = np.bincount(bi, weights=q0v, minlength=len(bins) - 1)
            s1 = np.bincount(bi, weights=dqv, minlength=len(bins) - 1)
            s2 = np.bincount(bi, weights=dqv**2, minlength=len(bins) - 1)
            m = cnt >= 200
            qm = sq[m] / cnt[m]
            v = (s2[m] / cnt[m] - (s1[m] / cnt[m])**2) / dtau
            mf = (qm >= 0.004) & (qm <= 0.04) & (v > 0)
            sl = float(np.polyfit(np.log(qm[mf]), np.log(v[mf]), 1)[0]) if mf.sum() >= 4 else float("nan")
            v_tot = float(np.var(dq) / dtau)
            gamma = (1.0 + math.log(v_tot / prev_v) / math.log(dtau / prev_dtau)) if prev_v else None
            rows.append({"dtau": round(dtau, 3), "alpha": None if math.isnan(sl) else round(sl, 4),
                         "Vtot_over_dtau": v_tot, "gamma_lag": None if gamma is None else round(gamma, 4)})
            prev_v, prev_dtau = v_tot, dtau
        return {"label": label, "q_mean": float(Q.mean()), "q_std": float(Q.std()), "lags": rows}

    out = {}
    # (a) White demographic noise (alpha_true=1, tau_c=0)
    q = np.full(N, 0.05)
    G1 = 0.0015
    Q_rec = np.empty((n_rec, N), dtype=np.float32)
    for st in range(n_burn + n_steps):
        dW = rng.standard_normal(N) * math.sqrt(dt)
        q = np.maximum(q + (r * q - u * q**2 + 2e-4) * dt + np.sqrt(G1 * np.maximum(q, 0.0)) * dW + 0.25 * G1 * (dW**2 - dt), 1e-6)
        if st >= n_burn and (st - n_burn) % samp == 0:
            Q_rec[(st - n_burn) // samp] = q
    out["white_alpha1"] = eval_series(Q_rec, "White demographic noise (alpha_true=1, tau_c=0)")

    # (b) White multiplicative noise (alpha_true=2, tau_c=0)
    q = np.full(N, 0.05)
    G2 = 0.04
    for st in range(n_burn + n_steps):
        dW = rng.standard_normal(N) * math.sqrt(dt)
        q = np.maximum(q + (r * q - u * q**2 + 2e-4) * dt + math.sqrt(G2) * q * dW + 0.5 * G2 * q * (dW**2 - dt), 1e-6)
        if st >= n_burn and (st - n_burn) % samp == 0:
            Q_rec[(st - n_burn) // samp] = q
    out["white_alpha2"] = eval_series(Q_rec, "White multiplicative noise (alpha_true=2, tau_c=0)")

    # (c) Smooth colored multiplicative noise (alpha_true=2, tau_c=10, tau_rel~17)
    q = np.full(N, 0.05)
    eta = np.zeros(N)
    tau_c = 10.0
    sig_eta = math.sqrt(2.0 * 0.004 / tau_c)
    decay = math.exp(-dt / tau_c)
    noise_sd = sig_eta * math.sqrt(0.5 * tau_c * (1.0 - math.exp(-2.0 * dt / tau_c)))
    for st in range(n_burn + n_steps):
        eta = eta * decay + noise_sd * rng.standard_normal(N)
        q = np.maximum(q + (r * q - u * q**2 + 2e-4 + eta * q) * dt, 1e-6)
        if st >= n_burn and (st - n_burn) % samp == 0:
            Q_rec[(st - n_burn) // samp] = q
    out["colored_tau10_alpha2"] = eval_series(Q_rec, "Smooth colored mult noise (tau_c=10, tau_rel~17)")
    return out


def analyze_file(dump_path, Nx, Nz, Lx, Lz, dt_samp, has_u0=True,
                 ells=(0.0, 2.0, 4.0, 6.0, 8.0, 12.0),
                 lags=(1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256),
                 out_json=None, q_min=1e-4, q_max=0.25):
    raw = np.fromfile(dump_path, dtype=np.float32)
    n_fields = 3 if has_u0 else 1
    T = len(raw) // (n_fields * Nx * Nz)
    raw = raw[:T * n_fields * Nx * Nz].reshape(T, n_fields, Nx, Nz)
    q_raw = raw[:, 0]
    u0_raw = raw[:, 1] if has_u0 else None
    w0_raw = raw[:, 2] if has_u0 else None
    print(f"Loaded {dump_path}: T={T} snapshots (dt_samp={dt_samp}, span={(T-1)*dt_samp:.1f}), mean(q)={q_raw.mean():.5f}")

    kx, kz, k2 = make_kgrid(Nx, Nz, Lx, Lz)
    NB = 28
    bins_edges = np.exp(np.linspace(math.log(q_min), math.log(q_max), NB + 1))
    valid_lags = [lg for lg in lags if lg <= T // 4]

    results = {
        "dump_path": os.path.basename(dump_path),
        "T_snapshots": int(T), "dt_samp": float(dt_samp),
        "Nx": int(Nx), "Nz": int(Nz), "Lx": float(Lx), "Lz": float(Lz),
        "q_mean": float(q_raw.mean()), "q_std": float(q_raw.std()),
        "by_ell": {}, "by_cell_box": {},
    }

    for ell in ells:
        if ell > 0:
            qf, lap, dqx, dqz = gaussian_filter_series(q_raw, ell, kx, kz, k2, need_derivs=True)
            if has_u0:
                u0f = gaussian_filter_series(u0_raw, ell, kx, kz, k2, need_derivs=False)
                w0f = gaussian_filter_series(w0_raw, ell, kx, kz, k2, need_derivs=False)
                adv = -(u0f * dqx + w0f * dqz)
            else:
                adv = np.zeros_like(qf)
        else:
            qf = q_raw
            fhat = np.fft.rfft2(q_raw, axes=(1, 2))
            lap = np.fft.irfft2(fhat * (-k2)[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
            dqx = np.fft.irfft2(fhat * (1j * kx)[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
            dqz = np.fft.irfft2(fhat * (1j * kz)[None, :, :], s=(Nx, Nz), axes=(1, 2)).astype(np.float32)
            adv = -(u0_raw * dqx + w0_raw * dqz) if has_u0 else np.zeros_like(qf)

        dq1 = (qf[1:] - qf[:-1]) / dt_samp
        s_q = qf[:-1, ::2, ::2].ravel().astype(np.float64)
        s_lap = lap[:-1, ::2, ::2].ravel().astype(np.float64)
        s_adv = adv[:-1, ::2, ::2].ravel().astype(np.float64)
        s_y = dq1[:, ::2, ::2].ravel().astype(np.float64)
        y_var = float(np.var(s_y))

        X0 = np.column_stack([np.ones_like(s_q), s_q, s_q**2, s_q**3])
        c0, *_ = np.linalg.lstsq(X0, s_y, rcond=None)
        r2_local = 1.0 - float(np.var(s_y - X0 @ c0)) / max(y_var, 1e-30)

        X1 = np.column_stack([np.ones_like(s_q), s_q, s_q**2, s_q**3, s_lap])
        c1, *_ = np.linalg.lstsq(X1, s_y, rcond=None)
        r2_diff = 1.0 - float(np.var(s_y - X1 @ c1)) / max(y_var, 1e-30)

        if has_u0:
            X2 = np.column_stack([np.ones_like(s_q), s_q, s_q**2, s_q**3, s_lap, s_adv])
            c2, *_ = np.linalg.lstsq(X2, s_y, rcond=None)
            r2_full = 1.0 - float(np.var(s_y - X2 @ c2)) / max(y_var, 1e-30)
            D_fit, c_adv_fit = float(c2[4]), float(c2[5])
            qm_mid = 0.5 * (qf[:-1] + qf[1:])
            lap_mid = 0.5 * (lap[:-1] + lap[1:])
            adv_mid = 0.5 * (adv[:-1] + adv[1:])
            fdet_mid = (c2[0] + c2[1]*qm_mid + c2[2]*(qm_mid**2) + c2[3]*(qm_mid**3)
                        + c2[4]*lap_mid + c2[5]*adv_mid)
        else:
            r2_full, D_fit, c_adv_fit = r2_diff, float(c1[4]), 0.0
            qm_mid = 0.5 * (qf[:-1] + qf[1:])
            lap_mid = 0.5 * (lap[:-1] + lap[1:])
            fdet_mid = c1[0] + c1[1]*qm_mid + c1[2]*(qm_mid**2) + c1[3]*(qm_mid**3) + c1[4]*lap_mid

        dR_mid = ((qf[1:] - qf[:-1]) - fdet_mid * dt_samp).astype(np.float32)
        r2_mid = 1.0 - float(np.var(dR_mid / dt_samp)) / max(y_var, 1e-30)

        m_front = (s_q >= 3e-4) & (s_q <= 1.5e-2)
        m_core = (s_q >= 0.035)
        D_causal_front = float(np.sum(s_y[m_front] * s_lap[m_front]) / max(np.sum(s_lap[m_front]**2), 1e-30)) if m_front.sum() > 100 else None
        D_causal_core = float(np.sum(s_y[m_core] * s_lap[m_core]) / max(np.sum(s_lap[m_core]**2), 1e-30)) if m_core.sum() > 100 else None

        max_ac_lag = min(200, T // 4)
        ac_q = autocorr_1d(qf, max_ac_lag)
        ac_dq = autocorr_1d(dq1, max_ac_lag)
        ac_R = autocorr_1d(dR_mid / dt_samp, max_ac_lag)

        def tau_from_ac(ac):
            z = np.where(ac <= 0)[0]
            cut = int(z[0]) if len(z) > 0 else len(ac)
            tau_int = float(dt_samp * (0.5 + np.sum(ac[1:cut])))
            e1 = np.where(ac <= math.exp(-1.0))[0]
            tau_1e = float(dt_samp * e1[0]) if len(e1) > 0 else None
            return {"tau_1e": tau_1e, "tau_int": tau_int, "zero_cross": float(cut * dt_samp),
                    "min_ac": float(ac.min()), "min_ac_lag": float(np.argmin(ac) * dt_samp)}

        t_q, t_dq, t_R = tau_from_ac(ac_q), tau_from_ac(ac_dq), tau_from_ac(ac_R)

        cumR = np.zeros_like(qf, dtype=np.float32)
        cumR[1:] = np.cumsum(dR_mid, axis=0, dtype=np.float64).astype(np.float32)

        lag_rows = []
        for lg in valid_lags:
            dtau = lg * dt_samp
            dq_lg = qf[lg:] - qf[:-lg]
            W_lg = cumR[lg:] - cumR[:-lg]
            q0_lg = qf[:-lg]
            _, qm, _, var_raw = conditional_stats(q0_lg, dq_lg, bins_edges, stride_x=2)
            _, _, _, var_W = conditional_stats(q0_lg, W_lg, bins_edges, stride_x=2)
            gk_raw_total = float(np.var(dq_lg[:, ::4, ::4]) / dtau)
            gk_W_total = float(np.var(W_lg[:, ::4, ::4]) / dtau)
            fit_raw = fit_power_law(qm, var_raw / dtau)
            fit_W = fit_power_law(qm, var_W / dtau)

            def pick_val(arr, q_target):
                ok = np.isfinite(qm) & np.isfinite(arr)
                if not np.any(ok):
                    return None
                idx = np.argmin(np.abs(np.where(ok, qm, 1e9) - q_target))
                return float(arr[idx])

            lag_rows.append({
                "lag_steps": int(lg), "dtau": float(dtau),
                "gk_raw_total": gk_raw_total, "gk_W_total": gk_W_total,
                "fit_raw_subsat": fit_raw, "fit_W_subsat": fit_W,
                "Vraw_over_dtau_q5e3": pick_val(var_raw / dtau, 5e-3),
                "Vraw_over_dtau_q4e2": pick_val(var_raw / dtau, 4e-2),
                "VW_over_dtau_q5e3": pick_val(var_W / dtau, 5e-3),
                "VW_over_dtau_q4e2": pick_val(var_W / dtau, 4e-2),
            })

        for i in range(1, len(lag_rows)):
            r0, r1 = lag_rows[i - 1], lag_rows[i]
            dl = math.log(r1["dtau"] / r0["dtau"])
            for src, dst in [("gk_raw_total", "gamma_raw_total"), ("gk_W_total", "gamma_W_total"),
                             ("Vraw_over_dtau_q5e3", "gamma_raw_q5e3"), ("VW_over_dtau_q5e3", "gamma_W_q5e3"),
                             ("Vraw_over_dtau_q4e2", "gamma_raw_q4e2"), ("VW_over_dtau_q4e2", "gamma_W_q4e2")]:
                v0, v1 = r0[src], r1[src]
                r1[dst] = float(1.0 + math.log(v1 / v0) / dl) if (v0 and v1 and v0 > 0 and v1 > 0) else None

        results["by_ell"][str(ell)] = {
            "r2_local": r2_local, "r2_diff": r2_diff, "r2_full": r2_full, "r2_mid": r2_mid,
            "D_fit": D_fit, "c_adv_fit": c_adv_fit,
            "D_causal_front": D_causal_front, "D_causal_core": D_causal_core,
            "tau_q": t_q, "tau_dq": t_dq, "tau_R": t_R,
            "ac_q_sample": [float(ac_q[k]) for k in [0, 1, 2, 4, 8, 16, 32, 64, 128] if k < len(ac_q)],
            "ac_R_sample": [float(ac_R[k]) for k in [0, 1, 2, 4, 8, 16, 32, 64, 128] if k < len(ac_R)],
            "lags": lag_rows,
        }
        del qf, lap, dqx, dqz, adv, dq1, dR_mid, cumR

    for b_grid in [8, 16, 24, 32, 48]:
        if Nx % b_grid != 0 or Nz % b_grid != 0 or Nx // b_grid < 4:
            continue
        nx_b, nz_b = Nx // b_grid, Nz // b_grid
        qb = q_raw.reshape(T, nx_b, b_grid, nz_b, b_grid).mean(axis=(2, 4))
        b_phys = b_grid * (Lx / Nx)
        box_rows = []
        for lg in valid_lags:
            dtau = lg * dt_samp
            dq_b = qb[lg:] - qb[:-lg]
            _, qm, _, var_b = conditional_stats(qb[:-lg], dq_b, bins_edges, stride_x=1)
            fit_b = fit_power_law(qm, var_b / dtau)
            box_rows.append({"dtau": float(dtau), "gk_total": float(np.var(dq_b) / dtau), "fit_subsat": fit_b})
        for i in range(1, len(box_rows)):
            dl = math.log(box_rows[i]["dtau"] / box_rows[i - 1]["dtau"])
            box_rows[i]["gamma_total"] = float(1.0 + math.log(box_rows[i]["gk_total"] / box_rows[i - 1]["gk_total"]) / dl)
        results["by_cell_box"][f"B={b_phys:.1f}"] = box_rows

    if out_json:
        with open(out_json, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Wrote {out_json}")
    return results


def analyze_two_field_u1(dump_path, Nx, Nz, Lx, Lz, dt_samp=1.0, ells=(4.0, 6.0, 8.0), out_json=None):
    """Test whether adding Benavides-Barkley baroclinic shear u1 separates a diffusive residual."""
    raw = np.fromfile(dump_path, dtype=np.float32)
    T = len(raw) // (4 * Nx * Nz)
    raw = raw[:T * 4 * Nx * Nz].reshape(T, 4, Nx, Nz)
    q_raw, u0_raw, w0_raw, u1_raw = raw[:, 0], raw[:, 1], raw[:, 2], raw[:, 3]
    kx, kz, k2 = make_kgrid(Nx, Nz, Lx, Lz)
    lags = [lg for lg in [1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128] if lg <= T // 4]
    res = {"path": os.path.basename(dump_path), "T": int(T), "q_mean": float(q_raw.mean()), "u1_mean": float(u1_raw.mean()), "by_ell": {}}
    for ell in ells:
        qf, lap, dqx, dqz = gaussian_filter_series(q_raw, ell, kx, kz, k2, need_derivs=True)
        u0f = gaussian_filter_series(u0_raw, ell, kx, kz, k2)
        w0f = gaussian_filter_series(w0_raw, ell, kx, kz, k2)
        u1f = gaussian_filter_series(u1_raw, ell, kx, kz, k2)
        adv = -(u0f * dqx + w0f * dqz)
        dq1 = (qf[1:] - qf[:-1]) / dt_samp
        sq = qf[:-1, ::2, ::2].ravel().astype(np.float64)
        su1 = u1f[:-1, ::2, ::2].ravel().astype(np.float64)
        slap = lap[:-1, ::2, ::2].ravel().astype(np.float64)
        sadv = adv[:-1, ::2, ::2].ravel().astype(np.float64)
        sy = dq1[:, ::2, ::2].ravel().astype(np.float64)
        yv = max(float(np.var(sy)), 1e-30)
        X1 = np.column_stack([np.ones_like(sq), sq, sq**2, sq**3, slap, sadv])
        c1, *_ = np.linalg.lstsq(X1, sy, rcond=None)
        r2_1f = 1.0 - float(np.var(sy - X1 @ c1)) / yv
        X2 = np.column_stack([np.ones_like(sq), sq, sq**2, sq**3, slap, sadv, su1, su1 * sq, su1 * sq**2, (su1**2) * sq])
        c2, *_ = np.linalg.lstsq(X2, sy, rcond=None)
        r2_2f = 1.0 - float(np.var(sy - X2 @ c2)) / yv
        mf = (sq >= 3e-4) & (sq <= 1.5e-2)
        r2_1f_f, r2_2f_f = None, None
        if mf.sum() > 200:
            c1f, *_ = np.linalg.lstsq(X1[mf], sy[mf], rcond=None)
            c2f, *_ = np.linalg.lstsq(X2[mf], sy[mf], rcond=None)
            r2_1f_f = 1.0 - float(np.var(sy[mf] - X1[mf] @ c1f)) / max(float(np.var(sy[mf])), 1e-30)
            r2_2f_f = 1.0 - float(np.var(sy[mf] - X2[mf] @ c2f)) / max(float(np.var(sy[mf])), 1e-30)
        qm, u1m = 0.5 * (qf[:-1] + qf[1:]), 0.5 * (u1f[:-1] + u1f[1:])
        lapm, advm = 0.5 * (lap[:-1] + lap[1:]), 0.5 * (adv[:-1] + adv[1:])
        f2 = (c2[0] + c2[1]*qm + c2[2]*qm**2 + c2[3]*qm**3 + c2[4]*lapm + c2[5]*advm
              + c2[6]*u1m + c2[7]*u1m*qm + c2[8]*u1m*qm**2 + c2[9]*(u1m**2)*qm)
        dR2 = ((qf[1:] - qf[:-1]) - f2 * dt_samp).astype(np.float32)
        ac_R2 = autocorr_1d(dR2 / dt_samp, min(120, T // 4))
        cumR2 = np.zeros_like(qf, dtype=np.float32)
        cumR2[1:] = np.cumsum(dR2, axis=0, dtype=np.float64).astype(np.float32)
        gk_rows, prev_v, prev_dt = [], None, None
        for lg in lags:
            dtau = lg * dt_samp
            W = cumR2[lg:] - cumR2[:-lg]
            v = float(np.var(W[:, ::4, ::4]) / dtau)
            g = float(1.0 + math.log(v / prev_v) / math.log(dtau / prev_dt)) if prev_v else None
            gk_rows.append({"dtau": float(dtau), "gk_W2_total": v, "gamma_W2_total": g})
            prev_v, prev_dt = v, dtau
        res["by_ell"][str(ell)] = {
            "r2_1field": r2_1f, "r2_2field_qu1": r2_2f, "r2_1field_front": r2_1f_f, "r2_2field_front": r2_2f_f,
            "min_ac_R2": float(ac_R2.min()), "min_ac_R2_lag": int(np.argmin(ac_R2)), "gk_W2": gk_rows,
        }
    if out_json:
        with open(out_json, "w") as f:
            json.dump(res, f, indent=2)
    return res


def analyze_area_fraction(dump_path, Nx, Nz, Lx, Lz, dt_samp=1.0, has_u0=True, q_th=0.01, out_json=None):
    """Coarse-grain binary turbulent area fraction rho = 1[q > q_th] across lags and boxes."""
    raw = np.fromfile(dump_path, dtype=np.float32)
    nf = 3 if has_u0 else 1
    T = len(raw) // (nf * Nx * Nz)
    raw = raw[:T * nf * Nx * Nz].reshape(T, nf, Nx, Nz)
    ind = (raw[:, 0] > q_th).astype(np.float32)
    kx, kz, k2 = make_kgrid(Nx, Nz, Lx, Lz)
    lags = [lg for lg in [1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128] if lg <= T // 4]
    edges = np.linspace(0.02, 0.98, 25)
    out = {"file": os.path.basename(dump_path), "T": int(T), "dt_samp": float(dt_samp),
           "q_th": float(q_th), "mean_rho": float(ind.mean()), "by_ell": {}, "by_box": {}}

    def _cond(rho0, drho, stride=2):
        r0 = rho0[:, ::stride, ::stride].ravel().astype(np.float64)
        dr = drho[:, ::stride, ::stride].ravel().astype(np.float64)
        bi = np.digitize(r0, edges) - 1
        ok = (bi >= 0) & (bi < len(edges) - 1)
        nb = len(edges) - 1
        cnt = np.bincount(bi[ok], minlength=nb).astype(np.float64)
        sr = np.bincount(bi[ok], weights=r0[ok], minlength=nb)
        s1 = np.bincount(bi[ok], weights=dr[ok], minlength=nb)
        s2 = np.bincount(bi[ok], weights=dr[ok] * dr[ok], minlength=nb)
        m = cnt >= 200
        rm = np.where(m, sr / np.maximum(cnt, 1), np.nan)
        v = np.where(m, np.maximum(s2 / np.maximum(cnt, 1) - (s1 / np.maximum(cnt, 1))**2, 0.0), np.nan)
        mf = np.isfinite(rm) & np.isfinite(v) & (rm >= 0.02) & (rm <= 0.65) & (v > 0)
        alpha = float(np.polyfit(np.log(rm[mf]), np.log(v[mf]), 1)[0]) if mf.sum() >= 4 else None
        f = np.isfinite(rm) & np.isfinite(v)
        v25 = float(v[np.argmin(np.abs(np.where(f, rm, 1e9) - 0.25))]) if np.any(f) else None
        return alpha, v25

    for ell in [4.0, 6.0, 8.0]:
        rf = gaussian_filter_series(ind, ell, kx, kz, k2)
        ac_dr = autocorr_1d((rf[1:] - rf[:-1]) / dt_samp, min(120, T // 4))
        e1 = np.where(ac_dr <= math.exp(-1))[0]
        rows, prev = [], None
        for lg in lags:
            dtau = lg * dt_samp
            dr = rf[lg:] - rf[:-lg]
            v_tot = float(np.var(dr[:, ::4, ::4]) / dtau)
            a, v25 = _cond(rf[:-lg], dr, stride=2)
            v25_dt = v25 / dtau if v25 is not None else None
            g_tot = float(1.0 + math.log(v_tot / prev["v_tot"]) / math.log(dtau / prev["dtau"])) if prev else None
            g25 = float(1.0 + math.log(v25_dt / prev["v25_dt"]) / math.log(dtau / prev["dtau"])) if (prev and v25_dt and prev["v25_dt"]) else None
            row = {"dtau": float(dtau), "v_tot": v_tot, "gamma_tot": g_tot, "alpha_002_065": a, "v25_dt": v25_dt, "gamma_25": g25}
            rows.append(row)
            prev = row
        out["by_ell"][str(ell)] = {"tau_dr_1e": float(e1[0] * dt_samp) if len(e1) else None,
                                   "min_ac_dr": float(ac_dr.min()), "lags": rows}
    if out_json:
        with open(out_json, "w") as f:
            json.dump(out, f, indent=2)
    return out


def _analyze_mode_spectra_single(bin_path: str, Nx: int, Nz: int, Lx: float, dt_samp: float):
    dk = 2.0 * math.pi / Lx
    raw = np.fromfile(bin_path, dtype=np.float32)
    nf = len(raw) // (4 * Nx * Nz)
    assert len(raw) == nf * 4 * Nx * Nz, f"Unexpected 4-field dump size in {bin_path}"
    data = raw.reshape(nf, 4, Nx, Nz)
    q = data[:, 0].astype(np.float64)
    u0 = data[:, 1].astype(np.float64)
    w0 = data[:, 2].astype(np.float64)
    u1 = data[:, 3].astype(np.float64)
    invN2 = 1.0 / (Nx * Nz)
    u0h = np.fft.rfft2(u0, axes=(1, 2)) * invN2
    w0h = np.fft.rfft2(w0, axes=(1, 2)) * invN2
    qh = np.fft.rfft2(q, axes=(1, 2)) * invN2
    u1h = np.fft.rfft2(u1, axes=(1, 2)) * invN2
    Nc = Nz // 2 + 1
    mult = np.full((Nx, Nc), 2.0)
    mult[:, 0] = 1.0
    if Nz % 2 == 0:
        mult[:, Nz // 2] = 1.0
    Eu0_t = 0.5 * mult[None, :, :] * (np.abs(u0h) ** 2 + np.abs(w0h) ** 2)
    Sq_t = mult[None, :, :] * (np.abs(qh) ** 2)

    def mode_ts(ix_abs: int, iz_abs: int):
        ix_set = [0] if ix_abs == 0 else [ix_abs, Nx - ix_abs]
        return sum(Eu0_t[:, ix, iz_abs] for ix in ix_set), sum(Sq_t[:, ix, iz_abs] for ix in ix_set)

    nb = 10
    bl = max(1, nf // nb)
    modes = {}
    for name, (ix, iz) in [
        ("(0,1)", (0, 1)), ("(1,0)", (1, 0)), ("(1,1)", (1, 1)),
        ("(0,2)", (0, 2)), ("(2,0)", (2, 0)), ("(1,2)", (1, 2)),
        ("(2,1)", (2, 1)), ("(2,2)", (2, 2)),
    ]:
        e, s = mode_ts(ix, iz)
        eb = [float(np.mean(e[b * bl : (b + 1) * bl])) for b in range(nb)]
        sb = [float(np.mean(s[b * bl : (b + 1) * bl])) for b in range(nb)]
        jk = [(sum(eb) - eb[b]) / max(sum(sb) - sb[b], 1e-30) for b in range(nb)]
        jk_mean = float(np.mean(jk))
        jk_se = float(math.sqrt((nb - 1) / nb * sum((v - jk_mean) ** 2 for v in jk)))
        modes[name] = {
            "Eu0": float(np.mean(e)),
            "Eu0_se": float(np.std(eb, ddof=1) / math.sqrt(nb)),
            "Sq": float(np.mean(s)),
            "Sq_se": float(np.std(sb, ddof=1) / math.sqrt(nb)),
            "Eu0_over_Sq": float(np.mean(e) / max(np.mean(s), 1e-30)),
            "Eu0_over_Sq_jk_se": jk_se,
        }

    coherence = {}
    for ix, iz in [(1, 1), (-1, 1), (1, 2), (-1, 2), (2, 1), (-2, 1)]:
        i_idx = ix % Nx
        kx, kz = ix * dk, iz * dk
        k2 = kx * kx + kz * kz
        om0h = 1j * kx * w0h[:, i_idx, iz] - 1j * kz * u0h[:, i_idx, iz]
        psi0h = om0h / k2
        c_psi = np.mean(psi0h * np.conj(qh[:, i_idx, iz])) / math.sqrt(
            np.mean(np.abs(psi0h) ** 2) * np.mean(np.abs(qh[:, i_idx, iz]) ** 2)
        )
        c_u1 = np.mean(u1h[:, i_idx, iz] * np.conj(qh[:, i_idx, iz])) / math.sqrt(
            np.mean(np.abs(u1h[:, i_idx, iz]) ** 2) * np.mean(np.abs(qh[:, i_idx, iz]) ** 2)
        )
        coherence[f"({ix:+d},{iz:+d})"] = {
            "sgn_kx_kz": int(math.copysign(1, kx * kz)),
            "corr_psi0_q_re": float(c_psi.real),
            "corr_psi0_q_im": float(c_psi.imag),
            "corr_u1_q_re": float(c_u1.real),
            "corr_u1_q_im": float(c_u1.imag),
        }

    freqs = np.abs(2.0 * math.pi * np.fft.fftfreq(nf, d=dt_samp))
    win = np.hanning(nf)
    freq_stats = {}
    for mname, ix, iz in [("(1,1)", 1, 1), ("(0,1)", 0, 1)]:
        psd_u = (
            np.abs(np.fft.fft(u0h[:, ix, iz] * win)) ** 2
            + np.abs(np.fft.fft(w0h[:, ix, iz] * win)) ** 2
        )
        tot_u = float(np.sum(psd_u))
        idx = np.argsort(freqs)
        om_med = float(freqs[idx][np.searchsorted(np.cumsum(psd_u[idx]) / tot_u, 0.5)])
        om_rms = float(math.sqrt(np.sum(freqs**2 * psd_u) / tot_u))
        freq_stats[mname] = {
            "om_med": om_med,
            "om_rms": om_rms,
            "frac_lt_003": float(np.sum(psd_u[freqs < 0.03]) / tot_u),
        }

    s1_e = modes["(0,1)"]["Eu0"] + modes["(1,0)"]["Eu0"] + modes["(1,1)"]["Eu0"]
    s1_s = modes["(0,1)"]["Sq"] + modes["(1,0)"]["Sq"] + modes["(1,1)"]["Sq"]
    return {
        "n_frames": nf,
        "Ft": float(np.mean(q > 0.01)),
        "Ep": float(np.mean(q)),
        "Eu0_total": float(0.5 * np.mean(u0**2 + w0**2)),
        "u1_mean": float(np.mean(u1)),
        "u1_active": float(np.mean(u1[q > 0.01])),
        "shell1_Eu0": s1_e,
        "shell1_Sq": s1_s,
        "shell1_Eu0_over_Sq": s1_e / max(s1_s, 1e-30),
        "modes": modes,
        "coherence": coherence,
        "freq_stats": freq_stats,
    }


def analyze_mode_spectra_pair(path_a0pos: str, path_a0zer: str, Nx: int, Nz: int, Lx: float, dt_samp: float, out_json: str = None):
    out = {
        "L": Lx, "N": Nx, "dt_samp": dt_samp,
        "alpha0_001": _analyze_mode_spectra_single(path_a0pos, Nx, Nz, Lx, dt_samp),
        "alpha0_000": _analyze_mode_spectra_single(path_a0zer, Nx, Nz, Lx, dt_samp),
    }
    if out_json:
        with open(out_json, "w") as f:
            json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("dump_path", nargs="?", default=None)
    ap.add_argument("--synthetic_only", action="store_true")
    ap.add_argument("--two_field_u1", action="store_true")
    ap.add_argument("--area_fraction", action="store_true")
    ap.add_argument("--mode_spectra", action="store_true")
    ap.add_argument("--dump_b", type=str, default=None)
    ap.add_argument("--q_th", type=float, default=0.01)
    ap.add_argument("--Nx", type=int, default=128)
    ap.add_argument("--Nz", type=int, default=128)
    ap.add_argument("--Lx", type=float, default=80.0)
    ap.add_argument("--Lz", type=float, default=80.0)
    ap.add_argument("--dt_samp", type=float, default=1.0)
    ap.add_argument("--no_u0", action="store_true")
    ap.add_argument("--ells", type=str, default="0,2,4,6,8,12")
    ap.add_argument("--q_min", type=float, default=1e-4)
    ap.add_argument("--q_max", type=float, default=0.25)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    if args.synthetic_only:
        res = run_synthetic_sde_controls()
        outp = args.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "synthetic_sde_controls.json")
        with open(outp, "w") as f:
            json.dump(res, f, indent=2)
        for k, v in res.items():
            g0 = v["lags"][1]["gamma_lag"]
            a0 = v["lags"][0]["alpha"]
            print(f"  {k:22s}: dtau=0.2 alpha={a0:.3f}, dtau=0.4 gamma_lag={g0:.2f}")
        print(f"Wrote {outp}")
    elif args.mode_spectra:
        assert args.dump_path and args.dump_b, "Provide dump_path (alpha0>0) and --dump_b (alpha0=0) for --mode_spectra"
        analyze_mode_spectra_pair(args.dump_path, args.dump_b, args.Nx, args.Nz, args.Lx, args.dt_samp, out_json=args.out)
    elif args.two_field_u1:
        assert args.dump_path, "Provide 4-field dump_path for --two_field_u1"
        ells = tuple(float(x) for x in args.ells.split(","))
        analyze_two_field_u1(args.dump_path, args.Nx, args.Nz, args.Lx, args.Lz, args.dt_samp, ells=ells, out_json=args.out)
    elif args.area_fraction:
        assert args.dump_path, "Provide dump_path for --area_fraction"
        analyze_area_fraction(args.dump_path, args.Nx, args.Nz, args.Lx, args.Lz, args.dt_samp,
                              has_u0=(not args.no_u0), q_th=args.q_th, out_json=args.out)
    else:
        assert args.dump_path, "Provide dump_path or --synthetic_only"
        ells = tuple(float(x) for x in args.ells.split(","))
        analyze_file(args.dump_path, args.Nx, args.Nz, args.Lx, args.Lz, args.dt_samp,
                     has_u0=(not args.no_u0), ells=ells, out_json=args.out,
                     q_min=args.q_min, q_max=args.q_max)
