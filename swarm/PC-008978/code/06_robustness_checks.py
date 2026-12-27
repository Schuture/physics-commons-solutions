#!/usr/bin/env python3
"""
Targeted robustness and 2D-to-PDE bridge checks for PC-008978:
  1. Physical-scale estimate of K0 from 2D supergranular lane transport (D, u_sg, f_lane, A_sun)
  2. Saturation-scale (b_sat) invariance of effective solar-max SSD suppression q_eff,max
  3. Joint HMI-matched (F_AR/F_SSD, q) attribution across encounter kernel exponent p in {0.0, 0.5, 1.0}
  4. Jin et al. (2026) 5-min averaged HMI extractor (sigma=2.7 G, 3sigma, min_pix=9) vs
     Noble et al. (2026) dual-threshold extractor (8.0 G, 3sigma/2sigma, min_pix=5) at anti_drop=23%
  5. Direct non-geminate 2D encounter kernel extraction (K0_2D, p_2D, Kc/Km) from 2D particle
     transport (pure diffusion, static supergranules, evolving tau_sg=24h supergranules) and
     uncalibrated 2D-to-PDE transfer test
  6. Causal physical AR-dispersal reservoir (tau_AR = 0, 1, 2, 3, 6 months) invariance check
"""
import importlib.util
import json
import os
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CODE_DIR = os.path.join(BASE_DIR, "code")
DATA_DIR = os.path.join(BASE_DIR, "data")

spec1 = importlib.util.spec_from_file_location("s01", os.path.join(CODE_DIR, "01_smoluchowski_model.py"))
s01 = importlib.util.module_from_spec(spec1)
spec1.loader.exec_module(s01)

spec2 = importlib.util.spec_from_file_location("s02", os.path.join(CODE_DIR, "02_supergranule_2d_synth.py"))
s02 = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(s02)

spec5 = importlib.util.spec_from_file_location("s05", os.path.join(CODE_DIR, "05_resolution_shift_test.py"))
s05 = importlib.util.module_from_spec(spec5)
spec5.loader.exec_module(s05)


def measure_nongeminate_2d_kernel(label, u_sg_kms=0.45, tau_sg_hr=24.0, n_seeds=6,
                                  spinup_days=10.0, meas_days=14.0, dt_s=900.0, r_capture=2.5):
    """Measure non-geminate 2D encounter kernel (fam[i] != fam[j]) via Poisson MLE."""
    L_BOX_KM = s02.L_BOX_KM
    CM_PER_KM = s02.CM_PER_KM
    BOX_FRAC = s02.BOX_FRAC
    edges = np.geomspace(3e17, 1.5e20, 7)
    centers = np.sqrt(edges[:-1] * edges[1:])
    nb = len(centers)
    dt_day = dt_s / 86400.0
    k_sg = 2.0 * np.pi / 29000.0
    diff_std = np.sqrt(2.0 * 250.0 * dt_s)
    f_ssd = 9.5e22 * BOX_FRAC
    f_ar = 2.8e22 * BOX_FRAC
    mu_s, sig_s = 17.85, 0.30
    mu_a, sig_a = 19.75, 0.40
    lam_s = 0.5 * f_ssd * dt_day / (10.0 ** (mu_s + 0.5 * np.log(10.0) * sig_s ** 2))
    lam_a = 0.5 * f_ar * dt_day / (10.0 ** (mu_a + 0.5 * np.log(10.0) * sig_a ** 2))

    ev_m = np.zeros((nb, nb))
    ev_c = np.zeros((nb, nb))
    exp_m = np.zeros((nb, nb))
    exp_c = np.zeros((nb, nb))
    gem_m = 0
    gem_c = 0
    n_spin = int(round(spinup_days / dt_day))
    n_tot = int(round((spinup_days + meas_days) / dt_day))

    for s in range(n_seeds):
        rng = np.random.default_rng(5100 + s)
        n_init = 200
        pos = rng.uniform(0.0, L_BOX_KM, size=(n_init, 2))
        fm0 = 10.0 ** rng.normal(18.5, 0.5, size=n_init // 2)
        flx = np.concatenate([fm0, -fm0])
        fam = np.arange(len(flx), dtype=np.int64)
        next_fam = len(flx)
        ph_x, ph_y = 0.0, 0.0
        p_shift = (dt_s / (tau_sg_hr * 3600.0)) if np.isfinite(tau_sg_hr) else 0.0

        for step in range(1, n_tot + 1):
            if p_shift > 0 and rng.random() < p_shift:
                ph_x = rng.uniform(0.0, 2.0 * np.pi)
                ph_y = rng.uniform(0.0, 2.0 * np.pi)
            if u_sg_kms > 0:
                ux = u_sg_kms * np.sin(k_sg * pos[:, 0] + ph_x) * np.cos(k_sg * pos[:, 1] + ph_y)
                uy = u_sg_kms * np.cos(k_sg * pos[:, 0] + ph_x) * np.sin(k_sg * pos[:, 1] + ph_y)
                pos[:, 0] = (pos[:, 0] + ux * dt_s + rng.normal(0.0, diff_std, len(pos))) % L_BOX_KM
                pos[:, 1] = (pos[:, 1] + uy * dt_s + rng.normal(0.0, diff_std, len(pos))) % L_BOX_KM
            else:
                pos[:, 0] = (pos[:, 0] + rng.normal(0.0, diff_std, len(pos))) % L_BOX_KM
                pos[:, 1] = (pos[:, 1] + rng.normal(0.0, diff_std, len(pos))) % L_BOX_KM

            nb_s = rng.poisson(lam_s)
            if nb_s > 0:
                p0 = rng.uniform(0.0, L_BOX_KM, size=(nb_s, 2))
                ang = rng.uniform(0.0, 2.0 * np.pi, size=nb_s)
                p1 = (p0 + 2000.0 * np.column_stack([np.cos(ang), np.sin(ang)])) % L_BOX_KM
                fm = 10.0 ** np.clip(rng.normal(mu_s, sig_s, size=nb_s), 17.2, 18.9)
                fids = np.arange(next_fam, next_fam + nb_s, dtype=np.int64)
                next_fam += nb_s
                pos = np.vstack([pos, p0, p1])
                flx = np.concatenate([flx, fm, -fm])
                fam = np.concatenate([fam, fids, fids])

            nb_a = rng.poisson(lam_a)
            if nb_a > 0:
                p0 = rng.uniform(0.0, L_BOX_KM, size=(nb_a, 2))
                p1 = rng.uniform(0.0, L_BOX_KM, size=(nb_a, 2))
                fm = 10.0 ** np.clip(rng.normal(mu_a, sig_a, size=nb_a), 18.8, 21.0)
                fids = np.arange(next_fam, next_fam + 2 * nb_a, dtype=np.int64)
                next_fam += 2 * nb_a
                pos = np.vstack([pos, p0, p1])
                flx = np.concatenate([flx, fm, -fm])
                fam = np.concatenate([fam, fids])

            af = np.abs(flx)
            p_frag = np.where(af > 3e18, 1.0 - np.exp(-0.45 * (af / 1e19) ** 0.35 * dt_day), 0.0)
            do_f = rng.random(len(flx)) < p_frag
            if np.any(do_f):
                idx_f = np.flatnonzero(do_f)
                frac = rng.uniform(0.25, 0.75, size=len(idx_f))
                f_old = flx[idx_f]
                flx[idx_f] = f_old * frac
                p_new = (pos[idx_f] + rng.normal(0.0, 1500.0, size=(len(idx_f), 2))) % L_BOX_KM
                pos = np.vstack([pos, p_new])
                flx = np.concatenate([flx, f_old * (1.0 - frac)])
                fam = np.concatenate([fam, fam[idx_f]])

            if step > n_spin:
                hp, _ = np.histogram(flx[flx > 0], bins=edges)
                hm, _ = np.histogram(-flx[flx < 0], bins=edges)
                for a in range(nb):
                    exp_m[a, a] += 0.5 * (hp[a] * (hp[a] - 1) + hm[a] * (hm[a] - 1)) * dt_day
                    exp_c[a, a] += (hp[a] * hm[a]) * dt_day
                    for b in range(a + 1, nb):
                        exp_m[a, b] += (hp[a] * hp[b] + hm[a] * hm[b]) * dt_day
                        exp_c[a, b] += (hp[a] * hm[b] + hm[a] * hp[b]) * dt_day

            n = len(flx)
            if n >= 2:
                rad_km = np.sqrt(np.abs(flx) / (np.pi * 1000.0)) / CM_PER_KM
                r_int = np.clip(r_capture * rad_km, 250.0, 8000.0)
                tree = cKDTree(pos, boxsize=L_BOX_KM)
                pairs = tree.query_pairs(r=2.0 * float(np.max(r_int)), output_type="ndarray")
                if len(pairs) > 0:
                    dvec = pos[pairs[:, 1]] - pos[pairs[:, 0]]
                    dvec -= L_BOX_KM * np.round(dvec / L_BOX_KM)
                    dist = np.linalg.norm(dvec, axis=1)
                    pairs = pairs[dist < (r_int[pairs[:, 0]] + r_int[pairs[:, 1]])]
                if len(pairs) > 0:
                    rng.shuffle(pairs)
                    alive = np.ones(n, dtype=bool)
                    for i, j in pairs:
                        if not (alive[i] and alive[j]):
                            continue
                        fi, fj = flx[i], flx[j]
                        same_fam = (fam[i] == fam[j])
                        bi = int(np.searchsorted(edges, abs(fi), side="right") - 1)
                        bj = int(np.searchsorted(edges, abs(fj), side="right") - 1)
                        in_r = (0 <= bi < nb) and (0 <= bj < nb)
                        if fi * fj > 0:
                            if step > n_spin and in_r:
                                if same_fam:
                                    gem_m += 1
                                else:
                                    a, b = (bi, bj) if bi <= bj else (bj, bi)
                                    ev_m[a, b] += 1.0
                            ft = fi + fj
                            dv = pos[j] - pos[i]
                            dv -= L_BOX_KM * np.round(dv / L_BOX_KM)
                            pos[i] = (pos[i] + (fj / ft) * dv) % L_BOX_KM
                            flx[i] = ft
                            alive[j] = False
                        else:
                            if step > n_spin and in_r:
                                if same_fam:
                                    gem_c += 1
                                else:
                                    a, b = (bi, bj) if bi <= bj else (bj, bi)
                                    ev_c[a, b] += 1.0
                            ft = fi + fj
                            if abs(ft) < 1e16:
                                alive[i] = False
                                alive[j] = False
                            elif abs(fi) >= abs(fj):
                                flx[i] = ft
                                alive[j] = False
                            else:
                                flx[j] = ft
                                alive[i] = False
                    pos, flx, fam = pos[alive], flx[alive], fam[alive]

            af = np.abs(flx)
            p_loss = 1.0 - np.exp(-(dt_day / 12.0) * (af / 1e20) ** 0.5)
            keep = (af >= 1e17) & (rng.random(len(flx)) >= p_loss)
            pos, flx, fam = pos[keep], flx[keep], fam[keep]

    ri = (centers / 1e19) ** 0.5
    r_avg = 0.5 * (ri[:, None] + ri[None, :])
    iu = np.triu_indices(nb)

    def fit_k(ev, exp):
        e_v, x_v, r_v = ev[iu], exp[iu], r_avg[iu]
        ok = x_v >= 10.0

        def nll(th):
            k_sun = np.exp(th[0]) * (r_v[ok] ** (2.0 * th[1]))
            lam = np.maximum((k_sun / BOX_FRAC) * x_v[ok], 1e-30)
            return float(np.sum(lam - e_v[ok] * np.log(lam)))

        res = minimize(nll, [np.log(5e-5), 0.3], method="Nelder-Mead")
        return float(np.exp(res.x[0])), float(res.x[1]), float(np.sum(e_v))

    km0, pm, nem = fit_k(ev_m, exp_m)
    kc0, pc, nec = fit_k(ev_c, exp_c)
    em_x = float(np.sum(ev_m[:3, 3:]))
    xm_x = float(np.sum(exp_m[:3, 3:]))
    ec_x = float(np.sum(ev_c[:3, 3:]))
    xc_x = float(np.sum(exp_c[:3, 3:]))
    return {
        "regime": label, "K0_merge": km0, "p_merge": pm, "K0_cancel": kc0, "p_cancel": pc,
        "Kc_over_Km": kc0 / km0, "n_merge_nongem": nem, "n_cancel_nongem": nec,
        "n_merge_gem_excl": gem_m, "n_cancel_gem_excl": gem_c,
        "Km_cross": BOX_FRAC * em_x / max(xm_x, 1.0),
        "Kc_cross": BOX_FRAC * ec_x / max(xc_x, 1.0),
    }


def causal_ar_reservoir(a_raw, tau_months):
    if tau_months <= 0:
        return a_raw.copy()
    M = np.zeros_like(a_raw)
    m_cur = float(a_raw[0])
    decay = np.exp(-1.0 / tau_months)
    for i, a in enumerate(a_raw):
        m_cur = m_cur * decay + float(a) * (1.0 - decay)
        M[i] = m_cur
    return M


def cross_corr_lag(x, y, max_lag=12):
    best_k, best_r = 0, 0.0
    for k in range(0, max_lag + 1):
        xs = x[:len(x) - k] if k > 0 else x
        ys = y[k:]
        r = float(np.corrcoef(xs, ys)[0, 1])
        if abs(r) > abs(best_r):
            best_r = r
            best_k = k
    return best_k, best_r


def main():
    t0 = time.time()
    silso = s01.load_silso()
    acts_s = silso["act"].to_numpy()
    acts_m = silso["act_raw"].to_numpy()
    m_full = np.ones(len(silso), dtype=bool)
    m_hmi = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()
    m_c24 = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2019) | ((silso["yr"] == 2019) & (silso["mo"] <= 12)))).to_numpy()
    m_c25 = (((silso["yr"] > 2019) | ((silso["yr"] == 2019) & (silso["mo"] >= 12))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()

    base_kw = dict(n_bins=80, phi_min=1e17, phi_max=1e22,
                   K0=1.2e-4, kernel_p=0.5, can_ratio=1.0,
                   nu_f0=0.40, gamma_f=0.35, phi_f_ref=1e19,
                   tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
    F_ssd = 4.0e22

    # 1. Physical-scale order-of-magnitude check for K0
    A_sun_km2 = 6.087e12
    D_km2_day = 250.0 * 86400.0
    f_lane = 0.18
    K_diff_uniform = 4.0 * np.pi * D_km2_day / (A_sun_km2 * 2.5)
    K_diff_lane = K_diff_uniform / f_lane
    r_1e19_km = np.sqrt(1e19 / (np.pi * 1000.0)) / 1e5
    v_rel_km_day = 0.45 * 86400.0
    K_bal_lane = (2.0 * 2.5 * r_1e19_km * v_rel_km_day) / (f_lane * A_sun_km2)
    print(f"[1. PHYSICAL K0 SCALE] K_diff_uniform={K_diff_uniform:.2e}, K_diff_lane(f=0.18)={K_diff_lane:.2e}, "
          f"K_bal_lane={K_bal_lane:.2e} day^-1 (calibrated K0=1.20e-04)", flush=True)

    # 2. b_sat invariance of effective solar-max SSD suppression q_eff,max
    m = s01.SmoluchowskiQS(**base_kw)
    S_ssd = m.make_source(F_ssd, 17.8, 0.35)
    S_ar = m.make_source(F_ssd * 0.875, 20.1, 0.45)

    def solve_q(acts_u, mask_eval, target_rjin, b_val, is_ext=True):
        lo, hi = 0.0, (0.95 if b_val < 10 else 60.0)
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            sn = s01.run_cycle_cn(m, S_ssd, S_ar, acts_u, q_quench=mid, b_sat=b_val, nsub=6)
            sh = s01.window_metrics(m, sn, acts_u, m_hmi)
            se = s01.window_metrics(m, sn, acts_u, mask_eval, anti_bins_ref=(sh["bins"] if is_ext else None))
            val = se["anti_ext_rjin_pct"] if is_ext else se["anti_q_rjin_pct"]
            if val < target_rjin:
                lo = mid
            else:
                hi = mid
        q_star = 0.5 * (lo + hi)
        a_ref = (float(acts_u[mask_eval].max()) if is_ext
                 else float(acts_u[mask_eval][acts_u[mask_eval] >= np.quantile(acts_u[mask_eval], 0.85)].mean()))
        q_eff = q_star * a_ref / (a_ref + b_val)
        return q_star, 100.0 * q_eff

    bsat_rows = []
    print("\n[2. BSAT INVARIANCE CHECK] (F_AR/F_SSD = 0.875):", flush=True)
    for bsat in [0.4, 0.8, 1.6, 100.0]:
        qf, qef = solve_q(acts_s, m_full, 30.0, bsat, is_ext=False)
        qc, qec = solve_q(acts_m, m_c25, 0.8 / 2.6 * 100.0, bsat, is_ext=True)
        bsat_rows.append({
            "b_sat": bsat,
            "q_req_full_q15_smooth": qf, "q_eff_max_full_q15_smooth_pct": qef,
            "q_req_c25_ext_raw": qc, "q_eff_max_c25_ext_raw_pct": qec,
        })
        print(f"  b_sat={bsat:5.1f}: Full_q15(smooth) q={qf:6.3f} (q_eff={qef:5.2f}%) | "
              f"C25_ext(raw) q={qc:6.3f} (q_eff={qec:5.2f}%)", flush=True)
    pd.DataFrame(bsat_rows).to_csv(os.path.join(DATA_DIR, "robustness_bsat.csv"), index=False)

    # 3. Joint HMI-matched attribution across kernel_p in {0.0, 0.5, 1.0}
    kp_rows = []
    print("\n[3. KERNEL_P JOINT HMI-MATCHED CHECK] (raw monthly SILSO):", flush=True)
    for kp in [0.0, 0.5, 1.0]:
        kw = dict(base_kw)
        kw["kernel_p"] = kp
        mp = s01.SmoluchowskiQS(**kw)
        Ss = mp.make_source(F_ssd, 17.8, 0.35)
        fars = np.geomspace(0.35, 3.0, 12)
        c24_rats, c25_rats, c24_d0, c25_d0, c24_r0, c25_r0, phi_cs = [], [], [], [], [], [], []
        for far in fars:
            Sa = mp.make_source(F_ssd * far, 20.1, 0.45)
            sn = s01.run_cycle_cn(mp, Ss, Sa, acts_m, q_quench=0.0, b_sat=0.8, nsub=6)
            sh = s01.window_metrics(mp, sn, acts_m, m_hmi)
            s24 = s01.window_metrics(mp, sn, acts_m, m_c24, anti_bins_ref=sh["bins"])
            s25 = s01.window_metrics(mp, sn, acts_m, m_c25, anti_bins_ref=sh["bins"])
            c24_rats.append(s24["tot_ext_rat"]); c25_rats.append(s25["tot_ext_rat"])
            c24_d0.append(s24["anti_ext_dmin_pct"]); c25_d0.append(s25["anti_ext_dmin_pct"])
            c24_r0.append(s24["anti_ext_rjin_pct"]); c25_r0.append(s25["anti_ext_rjin_pct"])
            phi_cs.append(sh["phi_c"])
        far_c24 = float(np.interp(2.40, c24_rats, fars)) if c24_rats[0] <= 2.40 <= c24_rats[-1] else np.nan
        far_c25 = float(np.interp(2.91, c25_rats, fars)) if c25_rats[0] <= 2.91 <= c25_rats[-1] else np.nan
        d24_at = float(np.interp(far_c24, fars, c24_d0)) if np.isfinite(far_c24) else np.nan
        d25_at = float(np.interp(far_c25, fars, c25_d0)) if np.isfinite(far_c25) else np.nan
        r24_at = float(np.interp(far_c24, fars, c24_r0)) if np.isfinite(far_c24) else np.nan
        r25_at = float(np.interp(far_c25, fars, c25_r0)) if np.isfinite(far_c25) else np.nan
        pc_at = float(np.interp(far_c25, fars, phi_cs)) if np.isfinite(far_c25) else np.nan
        surf24 = min(100.0, abs(d24_at) / (0.7 / 3.4 * 100.0) * 100.0) if np.isfinite(d24_at) else np.nan
        surf25 = min(100.0, abs(d25_at) / (0.8 / 3.4 * 100.0) * 100.0) if np.isfinite(d25_at) else np.nan
        kp_rows.append({
            "kernel_p": kp,
            "c24_rat_min_tested": c24_rats[0], "c24_rat_max_tested": c24_rats[-1],
            "c25_rat_min_tested": c25_rats[0], "c25_rat_max_tested": c25_rats[-1],
            "far_for_c24_240": far_c24, "dmin_q0_at_c24_pct": d24_at, "rjin_q0_at_c24_pct": r24_at, "surf_share_c24_pct": surf24,
            "far_for_c25_291": far_c25, "dmin_q0_at_c25_pct": d25_at, "rjin_q0_at_c25_pct": r25_at, "surf_share_c25_pct": surf25,
            "phi_c_hmi_at_c25_Mx": pc_at,
        })
        print(f"  p={kp:.1f} | far(2.40x)={far_c24:.2f} (d0={d24_at:+.1f}%, surf={surf24:.0f}%) | "
              f"far(2.91x)={far_c25:.2f} (d0={d25_at:+.1f}%, surf={surf25:.0f}%)", flush=True)
    pd.DataFrame(kp_rows).to_csv(os.path.join(DATA_DIR, "robustness_kernel_p.csv"), index=False)

    # 4. Jin+2026 5-min averaged HMI extractor vs Noble+2026 at anti_drop=23%
    edges = np.geomspace(3e17, 1.5e21, 23)
    rng = np.random.default_rng(2026)
    ext_rows = []
    print("\n[4. EXTRACTOR CHECK: Jin+2026 vs Noble+2026, anti_drop=23%]:", flush=True)
    for cname, mode, sig_a, ar_ex, npc in [
        ("uniform_1.5x",          "uniform",          1.6, 0.53, 1),
        ("mixed_lane_1.5x",       "mixed_lane",       1.6, 0.53, 4),
        ("rosette_sig1.6_c6_1.5", "unipolar_rosette", 1.6, 0.53, 6),
        ("rosette_sig1.6_c6_3.0", "unipolar_rosette", 1.6, 2.00, 6),
    ]:
        out = {k: ([], []) for k in ["true", "HMI_Noble8", "HMI_Jin26", "MDI"]}
        for _ in range(30):
            for im, is_max in [(0, False), (1, True)]:
                pos, flx = s05.make_clustered_snapshot(rng, is_max=is_max, anti_drop=0.23,
                                                       ar_excess_frac=ar_ex, cluster_mode=mode,
                                                       cluster_sig_arcsec=sig_a, n_per_cluster=npc)
                out["true"][im].append(np.abs(flx))
                _, f1 = s05.extract(pos, flx, rng, pix_arcsec=0.5, fwhm_arcsec=1.0, noise_G=8.0, clump_sig=3.0, growth_sig=2.0, min_pix=5, sub_arcsec=0.25)
                _, f2 = s05.extract(pos, flx, rng, pix_arcsec=0.5, fwhm_arcsec=1.0, noise_G=2.7, clump_sig=3.0, growth_sig=3.0, min_pix=9, sub_arcsec=0.25)
                _, f3 = s05.extract(pos, flx, rng, pix_arcsec=2.0, fwhm_arcsec=4.0, noise_G=16.0, clump_sig=3.0, growth_sig=2.0, min_pix=3, sub_arcsec=0.25)
                out["HMI_Noble8"][im].append(f1)
                out["HMI_Jin26"][im].append(f2)
                out["MDI"][im].append(f3)
        mets = {k: s05.compute_metrics(out[k][0], out[k][1], edges) for k in out}
        for inst in ("true", "HMI_Noble8", "HMI_Jin26", "MDI"):
            ext_rows.append({
                "case": cname, "inst": inst, "phi_c_Mx": mets[inst]["phi_c_Mx"],
                "anti_chg_pct": mets[inst]["anti_chg_pct"],
                "tot_min_1e23": mets[inst]["tot_min_1e23"], "tot_max_1e23": mets[inst]["tot_max_1e23"],
            })
        print(f"  {cname:22s}: HMI_Noble={mets['HMI_Noble8']['phi_c_Mx']:.2e} HMI_Jin26={mets['HMI_Jin26']['phi_c_Mx']:.2e} "
              f"MDI={mets['MDI']['phi_c_Mx']:.2e}", flush=True)
    pd.DataFrame(ext_rows).to_csv(os.path.join(DATA_DIR, "robustness_jin26_extractor.csv"), index=False)

    # 5. Direct non-geminate 2D encounter kernel extraction + uncalibrated 2D-to-PDE test
    print("\n[5. NON-GEMINATE 2D KERNEL EXTRACTION & 2D-TO-PDE BRIDGE]:", flush=True)
    k_rows = [
        measure_nongeminate_2d_kernel("pure_diffusion_u0", u_sg_kms=0.0, tau_sg_hr=np.inf, n_seeds=6),
        measure_nongeminate_2d_kernel("static_sg_baseline", u_sg_kms=0.45, tau_sg_hr=np.inf, n_seeds=6),
        measure_nongeminate_2d_kernel("evolving_sg_tau24h", u_sg_kms=0.45, tau_sg_hr=24.0, n_seeds=6),
    ]
    for row in k_rows:
        print(f"  {row['regime']:18s}: K0_m={row['K0_merge']:.3e} (p={row['p_merge']:.3f}), "
              f"K0_c={row['K0_cancel']:.3e} (p={row['p_cancel']:.3f}), Kc/Km={row['Kc_over_Km']:.3f}", flush=True)
        if row["regime"] != "pure_diffusion_u0":
            K0_u = row["K0_merge"]
            p_u = 0.5 * (row["p_merge"] + row["p_cancel"])
            cr_u = row["Kc_over_Km"]
            m2 = s01.SmoluchowskiQS(n_bins=80, phi_min=1e17, phi_max=1e22,
                                    K0=K0_u, kernel_p=p_u, can_ratio=cr_u,
                                    nu_f0=0.45, gamma_f=0.35, phi_f_ref=1e19,
                                    tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
            # Uncalibrated run with 2D simulation's own emergence rates (9.5e22 SSD, 2.8e22 AR)
            sn_own = s01.run_cycle_cn(m2, m2.make_source(9.5e22, 17.85, 0.30),
                                      m2.make_source(2.8e22, 19.75, 0.40), acts_m, q_quench=0.0, b_sat=0.8, nsub=6)
            sh_own = s01.window_metrics(m2, sn_own, acts_m, m_hmi)
            row["uncal_2d_own_phi_c_hmi_Mx"] = sh_own["phi_c"]
            # HMI Table-1-matched attribution at this empirically measured p_2D
            Ss2 = m2.make_source(4.0e22, 17.80, 0.35)
            fars = [0.45, 0.55, 0.60, 0.65, 0.75]
            r24s, r25s, d24s, d25s, q24s, q25s, pcs = [], [], [], [], [], [], []
            for far in fars:
                Sa2 = m2.make_source(4.0e22 * far, 20.10, 0.45)
                qs = [0.0, 0.15, 0.30, 0.45]
                rj24, rj25, rt24, rt25 = [], [], [], []
                d0_24 = d0_25 = pc0 = 0.0
                for qv in qs:
                    sn = s01.run_cycle_cn(m2, Ss2, Sa2, acts_m, q_quench=qv, b_sat=0.8, nsub=6)
                    sh = s01.window_metrics(m2, sn, acts_m, m_hmi)
                    s24 = s01.window_metrics(m2, sn, acts_m, m_c24, anti_bins_ref=sh["bins"])
                    s25 = s01.window_metrics(m2, sn, acts_m, m_c25, anti_bins_ref=sh["bins"])
                    rj24.append(s24["anti_ext_rjin_pct"]); rj25.append(s25["anti_ext_rjin_pct"])
                    rt24.append(s24["tot_ext_rat"]); rt25.append(s25["tot_ext_rat"])
                    if qv == 0.0:
                        d0_24, d0_25, pc0 = s24["anti_ext_dmin_pct"], s25["anti_ext_dmin_pct"], sh["phi_c"]
                q24 = float(np.interp(25.926, rj24, qs))
                q25 = float(np.interp(30.769, rj25, qs))
                r24s.append(float(np.interp(q24, qs, rt24))); r25s.append(float(np.interp(q25, qs, rt25)))
                d24s.append(d0_24); d25s.append(d0_25); q24s.append(q24); q25s.append(q25); pcs.append(pc0)
            f24 = float(np.interp(2.40, r24s, fars)); f25 = float(np.interp(2.91, r25s, fars))
            row["hmi_c24_far"] = f24
            row["hmi_c24_q_req"] = float(np.interp(f24, fars, q24s))
            row["hmi_c24_surf_pct"] = abs(float(np.interp(f24, fars, d24s))) / (0.7 / 3.4 * 100.0) * 100.0
            row["hmi_c25_far"] = f25
            row["hmi_c25_q_req"] = float(np.interp(f25, fars, q25s))
            row["hmi_c25_surf_pct"] = abs(float(np.interp(f25, fars, d25s))) / (0.8 / 3.4 * 100.0) * 100.0
            row["hmi_matched_phi_c_Mx"] = float(np.interp(f25, fars, pcs))
            print(f"    -> uncal Phi_c={row['uncal_2d_own_phi_c_hmi_Mx']:.2e} | HMI-matched: "
                  f"C24 q={row['hmi_c24_q_req']:.3f} (surf={row['hmi_c24_surf_pct']:.0f}%), "
                  f"C25 q={row['hmi_c25_q_req']:.3f} (surf={row['hmi_c25_surf_pct']:.0f}%)", flush=True)
    pd.DataFrame(k_rows).to_csv(os.path.join(DATA_DIR, "robustness_2d_kernel_extraction.csv"), index=False)

    # 6. Causal AR-dispersal reservoir (tau_AR = 0, 1, 2, 3, 6 months) invariance check
    print("\n[6. CAUSAL AR-DISPERSAL RESERVOIR INVARIANCE (tau_AR = 0..6 mo)]:", flush=True)
    lag_rows = []
    for tau in [0.0, 1.0, 2.0, 3.0, 6.0]:
        a_disp = causal_ar_reservoir(acts_m, tau)
        for far in [0.80, 0.875, 1.00, 1.20]:
            S_ar_l = m.make_source(F_ssd * far, 20.1, 0.45)
            qs = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]
            c24_rj, c25_rj, c24_rat, c25_rat = [], [], [], []
            d0_24 = d0_25 = 0.0
            lag_inph = lag_anti = 0
            for qv in qs:
                sn = s01.run_cycle_cn(m, S_ssd, S_ar_l, a_disp, q_quench=qv, b_sat=0.8, nsub=6)
                sh = s01.window_metrics(m, sn, a_disp, m_hmi)
                s24 = s01.window_metrics(m, sn, a_disp, m_c24, anti_bins_ref=sh["bins"])
                s25 = s01.window_metrics(m, sn, a_disp, m_c25, anti_bins_ref=sh["bins"])
                c24_rj.append(s24["anti_ext_rjin_pct"]); c25_rj.append(s25["anti_ext_rjin_pct"])
                c24_rat.append(s24["tot_ext_rat"]); c25_rat.append(s25["tot_ext_rat"])
                if qv == 0.0:
                    d0_24, d0_25 = s24["anti_ext_dmin_pct"], s25["anti_ext_dmin_pct"]
                    fb = 2.0 * sn * m.phi[None, :]
                    ab, ib = sh["bins"]
                    lag_inph, _ = cross_corr_lag(acts_m[m_hmi], np.sum(fb[m_hmi][:, ib], axis=1))
                    lag_anti, _ = cross_corr_lag(acts_m[m_hmi], np.sum(fb[m_hmi][:, ab], axis=1))
            q24 = 0.0 if 25.926 <= c24_rj[0] else float(np.interp(25.926, c24_rj, qs))
            q25 = 0.0 if 30.769 <= c25_rj[0] else float(np.interp(30.769, c25_rj, qs))
            rat24 = float(np.interp(q24, qs, c24_rat))
            rat25 = float(np.interp(q25, qs, c25_rat))
            s24_p = min(100.0, abs(d0_24) / (0.7 / 3.4 * 100.0) * 100.0)
            s25_p = min(100.0, abs(d0_25) / (0.8 / 3.4 * 100.0) * 100.0)
            lag_rows.append({
                "tau_ar_months": tau, "far_ratio": far,
                "lag_inph_months": lag_inph, "lag_anti_months": lag_anti,
                "c24_q_req": q24, "c24_tot_rat_at_q": rat24, "c24_dmin_q0_pct": d0_24, "c24_surf_share_pct": s24_p,
                "c25_q_req": q25, "c25_tot_rat_at_q": rat25, "c25_dmin_q0_pct": d0_25, "c25_surf_share_pct": s25_p,
            })
        # Print the HMI-matched row for this tau
        sub_t = [r for r in lag_rows if r["tau_ar_months"] == tau]
        best = min(sub_t, key=lambda r: abs(r["c24_tot_rat_at_q"] - 2.40) + abs(r["c25_tot_rat_at_q"] - 2.91))
        print(f"  tau={tau:.1f} mo (best far={best['far_ratio']:.3f}, lag={best['lag_inph_months']} mo): "
              f"C24 {best['c24_tot_rat_at_q']:.2f}x q={best['c24_q_req']:.3f} (surf={best['c24_surf_share_pct']:.0f}%) | "
              f"C25 {best['c25_tot_rat_at_q']:.2f}x q={best['c25_q_req']:.3f} (surf={best['c25_surf_share_pct']:.0f}%)", flush=True)
    pd.DataFrame(lag_rows).to_csv(os.path.join(DATA_DIR, "robustness_ar_dispersal_lag.csv"), index=False)

    meta = {
        "K_diff_uniform_per_day": K_diff_uniform,
        "K_diff_lane_f018_per_day": K_diff_lane,
        "K_bal_lane_f018_per_day": K_bal_lane,
        "calibrated_K0_per_day": 1.2e-4,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(DATA_DIR, "robustness_summary.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
