#!/usr/bin/env python3
"""
Targeted robustness, active-region-mask proxy, and 2D-to-PDE bridge checks for PC-008978:
  1. Physical-scale estimate of K0 from 2D supergranular lane transport (D, u_sg, f_lane, A_sun)
  2. Saturation-scale (b_sat) invariance of effective solar-max SSD suppression q_eff,max
     (checked at baseline far=0.875 smoothed Full q15 and AR-excluded matched far=1.0 raw C24/C25)
  3. Joint HMI-matched (F_AR/F_SSD, q) attribution across encounter kernel exponent p in {0.0, 0.5, 1.0}
     under the stated Phi <= 4.2e20 Mx active-region exclusion (plus 3.0e20 and uncut comparisons)
  4. Jin et al. (2026) 5-min averaged HMI extractor (sigma=2.7 G, 3sigma, min_pix=9) vs
     Noble et al. (2026) dual-threshold extractor (8.0 G, 3sigma/2sigma, min_pix=5) at anti_drop=23%
  5. Direct non-geminate 2D encounter kernel extraction (K0_2D, p_2D, Kc/Km) from 2D particle
     transport (pure diffusion, static supergranules, evolving tau_sg=24h supergranules) and
     uncalibrated 2D-to-PDE transfer + AR-excluded HMI Table 1 matching at p_2D
  6. Causal physical AR-dispersal reservoir (tau_AR = 0, 1, 2, 3, 6 months) invariance check
     under Phi <= 4.2e20 Mx active-region exclusion (plus 3.0e20 and uncut comparisons)
  7. Literal 2D HMI (120 G, >=80 px) active-region mask proxy analysis:
     compact kG flux tubes vs Gaussian profiles vs multi-knot enhanced-network lanes,
     2D supergranular simulation AR-mask verification, and PDE scavenging-origin breakdown.
"""
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
import os
import time
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, label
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

PHI_QR_MAX = s01.PHI_QR_MAX_DEFAULT  # 4.2e20 Mx


def _cn_worker(args):
    """Run one CN6 integration in a worker process."""
    kw, F_ssd, far, qv, acts_u, b_sat, nsub = args
    mp = s01.SmoluchowskiQS(**kw)
    Ss = mp.make_source(F_ssd, 17.8, 0.35)
    Sa = mp.make_source(F_ssd * far, 20.1, 0.45)
    sn = s01.run_cycle_cn(mp, Ss, Sa, acts_u, q_quench=qv, b_sat=b_sat, nsub=nsub)
    return far, qv, sn


def _solve_joint_match(mp, snaps_map, acts_u, m_hmi, m_c24, m_c25, fars, qs, cut_rule, b_sat=0.8):
    """Exact joint (far, q_req) match to Jin+2026 Table 1 (2.40x/2.91x) and Sec. 5 drops under cut_rule."""
    w_qr = mp.make_qr_weights(cut_rule)
    r24_t, d24_t = 0.7 / 2.7 * 100.0, 0.7 / 3.4 * 100.0
    r25_t, d25_t = 0.8 / 2.6 * 100.0, 0.8 / 3.4 * 100.0
    a24_m, a25_m = float(acts_u[m_c24].max()), float(acts_u[m_c25].max())

    c24_r, c25_r, q24s, q25s, d0_24_l, d0_25_l, r0_24_l, r0_25_l, pcs = [], [], [], [], [], [], [], [], []
    for far in fars:
        rj24, rj25, rt24, rt25 = [], [], [], []
        d0_24 = d0_25 = r0_24 = r0_25 = pc0 = 0.0
        for qv in qs:
            sn = snaps_map[(far, qv)]
            sh = s01.window_metrics(mp, sn, acts_u, m_hmi, bin_weights=w_qr)
            s24 = s01.window_metrics(mp, sn, acts_u, m_c24, anti_bins_ref=sh["bins"], bin_weights=w_qr)
            s25 = s01.window_metrics(mp, sn, acts_u, m_c25, anti_bins_ref=sh["bins"], bin_weights=w_qr)
            rj24.append(s24["anti_ext_rjin_pct"]); rj25.append(s25["anti_ext_rjin_pct"])
            rt24.append(s24["tot_ext_rat"]); rt25.append(s25["tot_ext_rat"])
            if qv == 0.0:
                d0_24, d0_25 = abs(s24["anti_ext_dmin_pct"]), abs(s25["anti_ext_dmin_pct"])
                r0_24, r0_25 = s24["anti_ext_rjin_pct"], s25["anti_ext_rjin_pct"]
                pc0 = sh["phi_c"]

        def _iq_unclamped(vals, targ):
            if targ > vals[-1]:
                return np.nan
            if targ <= vals[0]:
                # Smooth negative continuation so linear interp across q=0 has no kink bias
                slope = (vals[1] - vals[0]) / max(qs[1] - qs[0], 1e-12)
                return float((targ - vals[0]) / max(slope, 1e-12))
            return float(np.interp(targ, vals, qs))

        q24_u = _iq_unclamped(rj24, r24_t)
        q25_u = _iq_unclamped(rj25, r25_t)
        q24 = max(0.0, q24_u) if np.isfinite(q24_u) else np.nan
        q25 = max(0.0, q25_u) if np.isfinite(q25_u) else np.nan
        c24_r.append(float(np.interp(q24, qs, rt24)) if np.isfinite(q24) else np.nan)
        c25_r.append(float(np.interp(q25, qs, rt25)) if np.isfinite(q25) else np.nan)
        q24s.append(q24_u); q25s.append(q25_u); pcs.append(pc0)
        d0_24_l.append(d0_24); d0_25_l.append(d0_25)
        r0_24_l.append(r0_24); r0_25_l.append(r0_25)

    fars_a = np.asarray(fars, dtype=float)
    def _pick(rats, targ, q_u_l, d0_l, d_targ, a_max):
        ra = np.asarray(rats, dtype=float)
        ok = np.isfinite(ra)
        rmin = float(np.nanmin(ra)) if np.any(ok) else np.nan
        rmax = float(np.nanmax(ra)) if np.any(ok) else np.nan
        if not np.any(ok) or not (rmin <= targ <= rmax):
            return dict(rmin=rmin, rmax=rmax, far=np.nan, q=np.nan, q_eff=np.nan, surf=np.nan, phi_c=np.nan)
        fo, ro = fars_a[ok], ra[ok]
        fm = float(np.interp(targ, ro, fo))
        qm = max(0.0, float(np.interp(fm, fo, np.asarray(q_u_l)[ok])))
        d0m = float(np.interp(fm, fo, np.asarray(d0_l)[ok]))
        sm = min(100.0, d0m / d_targ * 100.0)
        pm = float(np.interp(fm, fo, np.asarray(pcs)[ok]))
        return dict(rmin=rmin, rmax=rmax, far=fm, q=qm, q_eff=100.0 * qm * a_max / (a_max + b_sat), surf=sm, phi_c=pm)

    m24 = _pick(c24_r, 2.40, q24s, d0_24_l, d24_t, a24_m)
    m25 = _pick(c25_r, 2.91, q25s, d0_25_l, d25_t, a25_m)
    return m24, m25


def measure_nongeminate_2d_kernel(label_name, u_sg_kms=0.45, tau_sg_hr=24.0, n_seeds=6,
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
        "regime": label_name, "K0_merge": km0, "p_merge": pm, "K0_cancel": kc0, "p_cancel": pc,
        "Kc_over_Km": kc0 / km0, "n_merge_nongem": nem, "n_cancel_nongem": nec,
        "n_merge_gem_excl": gem_m, "n_cancel_gem_excl": gem_c,
        "Km_cross": BOX_FRAC * em_x / max(xm_x, 1.0),
        "Kc_cross": BOX_FRAC * ec_x / max(xc_x, 1.0),
    }


def _kernel_2d_worker(args):
    return measure_nongeminate_2d_kernel(*args)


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


def run_ar_mask_proxy_diagnostic(m, S_ssd, acts_m, m_c25):
    """
    Evaluate literal Jin et al. (2026) HMI active-region mask (|B| >= 120 G, contiguous area >= 80 px
    at 0.5"/px, FWHM=1.0") across compact flux tubes, Gaussian profiles, and multi-knot enhanced-network
    lanes, plus verify 2D sg2d quiet-Sun maps and PDE scavenging origin above 4.2e20 Mx.
    """
    KM_PER_ARCSEC = s02.KM_PER_ARCSEC
    CM_PER_KM = s02.CM_PER_KM
    pix_arcsec = 0.5
    sub_arcsec = 0.25
    rebin = 2
    n_pix = 96  # 48"x48" patch
    n_sub = n_pix * rebin
    sub_km = sub_arcsec * KM_PER_ARCSEC
    pix_area_cm2 = (pix_arcsec * KM_PER_ARCSEC * CM_PER_KM) ** 2
    sig_psf_sub = (1.0 / 2.35482) / sub_arcsec
    yy, xx = np.mgrid[:n_sub, :n_sub]
    r_km = np.hypot((xx - n_sub / 2) * sub_km, (yy - n_sub / 2) * sub_km)
    struct8 = np.ones((3, 3), dtype=bool)
    rows = []

    # (a) Compact uniform-field flux tubes (B0 = 200..2000 G)
    for B0 in [200.0, 300.0, 500.0, 1000.0, 1500.0, 2000.0]:
        phis = np.geomspace(1e19, 1e21, 100)
        phi_crit = np.nan
        for phi in phis:
            r0_km = np.sqrt(phi / (np.pi * B0)) / CM_PER_KM
            B_sub = np.where(r_km <= r0_km, B0, 0.0)
            B_hmi = gaussian_filter(B_sub, sigma=sig_psf_sub, mode="constant").reshape(n_pix, rebin, n_pix, rebin).mean(axis=(1, 3))
            lbl, n = label(B_hmi >= 120.0, structure=struct8)
            max_c = int(np.bincount(lbl.ravel())[1:].max()) if n > 0 else 0
            if max_c >= 80:
                phi_crit = float(phi)
                break
        rows.append({
            "category": "compact_tube", "config": f"B0_{int(B0)}G",
            "phi_Mx": phi_crit, "p_survive_qr": 0.0, "med_max_120G_px": 80.0,
            "note": f"A_0=80px gives {B0 * 80.0 * pix_area_cm2:.2e} Mx",
        })

    # (b) Dispersed multi-knot enhanced-network / decaying-plage complexes (including elongated lanes)
    for cfg, nk, sx_arc, sy_arc in [
        ("compact_pore_1knot", 1, 0.0, 0.0),
        ("tight_cluster_4knot_2.5as", 4, 2.5, 2.5),
        ("enh_network_6knot_4.0as", 6, 4.0, 4.0),
        ("dispersed_plage_8knot_6.0as", 8, 6.0, 6.0),
        ("elongated_lane_12knot_12x3as", 12, 12.0, 3.0),
    ]:
        for phi_tot in [7e19, 1e20, 2e20, 3e20, 4.2e20, 6e20]:
            rng = np.random.default_rng(700 + nk)
            n_trials = 30
            surv = 0
            c120_l, fqr_l = [], []
            for _ in range(n_trials):
                B_sub = np.zeros((n_sub, n_sub), dtype=np.float64)
                w = rng.dirichlet(np.ones(nk) * 2.0)
                phis = phi_tot * w
                cx = n_sub / 2 + rng.normal(0.0, sx_arc / sub_arcsec, size=nk)
                cy = n_sub / 2 + rng.normal(0.0, sy_arc / sub_arcsec, size=nk)
                for pk, x0, y0 in zip(phis, cx, cy):
                    r0_sub = np.sqrt(pk / (np.pi * 1000.0)) / CM_PER_KM / sub_km
                    if r0_sub < 0.7:
                        ix, iy = int(np.clip(round(x0), 0, n_sub - 1)), int(np.clip(round(y0), 0, n_sub - 1))
                        B_sub[iy, ix] += pk / ((sub_km * CM_PER_KM) ** 2)
                    else:
                        d2 = (xx - x0) ** 2 + (yy - y0) ** 2
                        msk = d2 <= r0_sub ** 2
                        if np.any(msk):
                            B_sub[msk] += pk / (msk.sum() * (sub_km * CM_PER_KM) ** 2)
                B_hmi = gaussian_filter(B_sub, sigma=sig_psf_sub, mode="constant").reshape(n_pix, rebin, n_pix, rebin).mean(axis=(1, 3))
                lbl, n = label(B_hmi >= 120.0, structure=struct8)
                max_c = int(np.bincount(lbl.ravel())[1:].max()) if n > 0 else 0
                c120_l.append(max_c)
                if max_c < 80:
                    surv += 1
                lblq, nq = label(B_hmi >= 8.1, structure=struct8)
                if nq > 0:
                    fqr_l.append(float(np.bincount(lblq.ravel(), weights=B_hmi.ravel() * pix_area_cm2)[1:].max()))
            rows.append({
                "category": "multi_knot_cluster", "config": cfg,
                "phi_Mx": phi_tot, "p_survive_qr": surv / n_trials,
                "med_max_120G_px": float(np.median(c120_l)),
                "note": f"med_largest_QR_clump={float(np.median(fqr_l)) if fqr_l else 0.0:.2e} Mx",
            })

    # (c) Scavenging-origin breakdown at 3e18 Mx at C25 peak (far=1.0, q=0)
    S_ar1 = m.make_source(4.0e22, 20.1, 0.45)
    sn0 = s01.run_cycle_cn(m, S_ssd, S_ar1, acts_m, q_quench=0.0, b_sat=0.8, nsub=6)
    n_max = sn0[m_c25][np.argmax(acts_m[m_c25])]
    i3 = int(np.argmin(np.abs(m.phi - 3e18)))
    scav = m.K_tot[i3, :] * n_max
    tot_scav = float(scav[m.phi >= 1e19].sum())
    fb_max = 2.0 * n_max * m.phi
    scav_meta = {}
    for cut in [4.2e20, 3.0e20, 1.0e20]:
        sf = float(scav[m.phi > cut].sum() / tot_scav * 100.0)
        ff = float(fb_max[m.phi > cut].sum() / fb_max.sum() * 100.0)
        scav_meta[f"gt_{cut:.1e}"] = {"scav_frac_pct": sf, "flux_frac_pct": ff}

    # (d) Verify 2D sg2d maps & profiles have zero masked clumps
    sg2d_check = {}
    smap_path = os.path.join(DATA_DIR, "sg2d_sample_maps.npz")
    if os.path.exists(smap_path):
        sm = np.load(smap_path)
        for key in ("min_HMI", "max_HMI"):
            B = sm[key]
            lbl, n = label(np.abs(B) >= 120.0, structure=struct8)
            max_c = int(np.bincount(lbl.ravel())[1:].max()) if n > 0 else 0
            sg2d_check[key] = {"max_contig_120G_px": max_c, "masked_ar_count": int(np.sum(np.bincount(lbl.ravel())[1:] >= 80)) if n > 0 else 0}
    prof_path = os.path.join(DATA_DIR, "sg2d_profiles.csv")
    if os.path.exists(prof_path):
        pr = pd.read_csv(prof_path)
        ph = pr[(pr["q_tag"] == "q0") & (pr["inst"] == "HMI") & (pr["flux_max"] > 0)]
        sg2d_check["max_populated_hmi_bin_Mx"] = float(ph["phi_Mx"].max())

    pd.DataFrame(rows).to_csv(os.path.join(DATA_DIR, "robustness_ar_mask_proxy.csv"), index=False)
    return scav_meta, sg2d_check


def main():
    t0 = time.time()
    n_workers = min(2, os.cpu_count() or 1)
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
    S_ar_0875 = m.make_source(F_ssd * 0.875, 20.1, 0.45)
    S_ar_100 = m.make_source(F_ssd * 1.00, 20.1, 0.45)

    def solve_q(S_ar_u, acts_u, mask_eval, target_rjin, b_val, is_ext=True):
        lo, hi = 0.0, (0.95 if b_val < 10 else 60.0)
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            sn = s01.run_cycle_cn(m, S_ssd, S_ar_u, acts_u, q_quench=mid, b_sat=b_val, nsub=6)
            sh = s01.window_metrics(m, sn, acts_u, m_hmi, phi_qr_max=PHI_QR_MAX)
            se = s01.window_metrics(m, sn, acts_u, mask_eval, anti_bins_ref=(sh["bins"] if is_ext else None), phi_qr_max=PHI_QR_MAX)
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
    print("\n[2. BSAT INVARIANCE CHECK] (baseline far=0.875 smooth & AR-cut matched far=1.00 raw):", flush=True)
    for bsat in [0.4, 0.8, 1.6, 100.0]:
        qf, qef = solve_q(S_ar_0875, acts_s, m_full, 30.0, bsat, is_ext=False)
        qc24, qec24 = solve_q(S_ar_100, acts_m, m_c24, 0.7 / 2.7 * 100.0, bsat, is_ext=True)
        qc25, qec25 = solve_q(S_ar_100, acts_m, m_c25, 0.8 / 2.6 * 100.0, bsat, is_ext=True)
        bsat_rows.append({
            "b_sat": bsat,
            "q_req_full_q15_smooth_far0875": qf, "q_eff_max_full_q15_smooth_pct": qef,
            "q_req_c24_ext_raw_far100": qc24, "q_eff_max_c24_ext_raw_far100_pct": qec24,
            "q_req_c25_ext_raw_far100": qc25, "q_eff_max_c25_ext_raw_far100_pct": qec25,
        })
        print(f"  b_sat={bsat:5.1f}: Full_q15(0.875) q={qf:6.3f} (q_eff={qef:5.2f}%) | "
              f"C24_ext(1.0) q={qc24:6.3f} ({qec24:5.2f}%) | C25_ext(1.0) q={qc25:6.3f} ({qec25:5.2f}%)", flush=True)
    pd.DataFrame(bsat_rows).to_csv(os.path.join(DATA_DIR, "robustness_bsat.csv"), index=False)

    # 3. Joint HMI-matched attribution across kernel_p in {0.0, 0.5, 1.0} WITH Phi <= 4.2e20 Mx AR cut
    kp_rows = []
    print("\n[3. KERNEL_P JOINT HMI-MATCHED CHECK] (raw monthly SILSO, exact joint (far, q) solve):", flush=True)
    kp_fars = [0.35, 0.45, 0.55, 0.75, 1.00, 1.10, 1.25, 1.75, 2.50]
    kp_qs = [0.0, 0.05, 0.12, 0.20, 0.30, 0.45, 0.60, 0.80]
    for kp in [0.0, 0.5, 1.0]:
        kw = dict(base_kw)
        kw["kernel_p"] = kp
        mp = s01.SmoluchowskiQS(**kw)
        tasks = [(kw, F_ssd, far, qv, acts_m, 0.8, 6) for far in kp_fars for qv in kp_qs]
        smap = {}
        if n_workers > 1:
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                for far, qv, sn in ex.map(_cn_worker, tasks):
                    smap[(far, qv)] = sn
        else:
            for t in tasks:
                far, qv, sn = _cn_worker(t)
                smap[(far, qv)] = sn
        for cname in ["cut_4.2e20", "cut_3.0e20", "uncut_1.0e22"]:
            m24, m25 = _solve_joint_match(mp, smap, acts_m, m_hmi, m_c24, m_c25, kp_fars, kp_qs, cname)
            kp_rows.append({
                "kernel_p": kp, "ar_rule": cname,
                "c24_rat_min": m24["rmin"], "c24_rat_max": m24["rmax"],
                "c24_far_match": m24["far"], "c24_q_req": m24["q"], "c24_q_eff_pct": m24["q_eff"], "c24_surf_share_pct": m24["surf"],
                "c25_rat_min": m25["rmin"], "c25_rat_max": m25["rmax"],
                "c25_far_match": m25["far"], "c25_q_req": m25["q"], "c25_q_eff_pct": m25["q_eff"], "c25_surf_share_pct": m25["surf"],
                "phi_c_hmi_at_c25_Mx": m25["phi_c"],
            })
            print(f"  p={kp:.1f} [{cname:12s}] | C24: far={m24['far']:5.3f} q={m24['q']:5.3f} (surf={m24['surf']:5.1f}%, max={m24['rmax']:.2f}x) | "
                  f"C25: far={m25['far']:5.3f} q={m25['q']:5.3f} (surf={m25['surf']:5.1f}%, max={m25['rmax']:.2f}x)", flush=True)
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

    # 5. Direct non-geminate 2D encounter kernel extraction + AR-excluded 2D-to-PDE bridge
    print("\n[5. NON-GEMINATE 2D KERNEL EXTRACTION & 2D-TO-PDE BRIDGE (with Phi <= 4.2e20 Mx)]:", flush=True)
    k_cfgs = [
        ("pure_diffusion_u0", 0.0, np.inf, 6),
        ("static_sg_baseline", 0.45, np.inf, 6),
        ("evolving_sg_tau24h", 0.45, 24.0, 6),
    ]
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            k_rows = list(ex.map(_kernel_2d_worker, k_cfgs))
    else:
        k_rows = [_kernel_2d_worker(c) for c in k_cfgs]

    k2d_fars = [0.45, 0.55, 0.65, 0.75, 0.90, 1.10, 1.35]
    k2d_qs = [0.0, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60]
    for row in k_rows:
        print(f"  {row['regime']:18s}: K0_m={row['K0_merge']:.3e} (p={row['p_merge']:.3f}), "
              f"K0_c={row['K0_cancel']:.3e} (p={row['p_cancel']:.3f}), Kc/Km={row['Kc_over_Km']:.3f}", flush=True)
        if row["regime"] != "pure_diffusion_u0":
            K0_u = row["K0_merge"]
            p_u = 0.5 * (row["p_merge"] + row["p_cancel"])
            cr_u = row["Kc_over_Km"]
            kw2 = dict(n_bins=80, phi_min=1e17, phi_max=1e22,
                       K0=K0_u, kernel_p=p_u, can_ratio=cr_u,
                       nu_f0=0.45, gamma_f=0.35, phi_f_ref=1e19,
                       tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
            m2 = s01.SmoluchowskiQS(**kw2)
            # Uncalibrated run with 2D simulation's own emergence rates (9.5e22 SSD, 2.8e22 AR)
            sn_own = s01.run_cycle_cn(m2, m2.make_source(9.5e22, 17.85, 0.30),
                                      m2.make_source(2.8e22, 19.75, 0.40), acts_m, q_quench=0.0, b_sat=0.8, nsub=6)
            sh_own = s01.window_metrics(m2, sn_own, acts_m, m_hmi, phi_qr_max=PHI_QR_MAX)
            row["uncal_2d_own_phi_c_hmi_Mx"] = sh_own["phi_c"]

            tasks = [(kw2, 4.0e22, far, qv, acts_m, 0.8, 6) for far in k2d_fars for qv in k2d_qs]
            smap = {}
            if n_workers > 1:
                with ProcessPoolExecutor(max_workers=n_workers) as ex:
                    for far, qv, sn in ex.map(_cn_worker, tasks):
                        smap[(far, qv)] = sn
            else:
                for t in tasks:
                    far, qv, sn = _cn_worker(t)
                    smap[(far, qv)] = sn

            for tag_c, rule_c in [("cut42", "cut_4.2e20"), ("cut30", "cut_3.0e20"), ("uncut", "uncut_1.0e22")]:
                m24, m25 = _solve_joint_match(m2, smap, acts_m, m_hmi, m_c24, m_c25, k2d_fars, k2d_qs, rule_c)
                row[f"hmi_c24_far_{tag_c}"] = m24["far"]
                row[f"hmi_c24_q_req_{tag_c}"] = m24["q"]
                row[f"hmi_c24_surf_pct_{tag_c}"] = m24["surf"]
                row[f"hmi_c25_far_{tag_c}"] = m25["far"]
                row[f"hmi_c25_q_req_{tag_c}"] = m25["q"]
                row[f"hmi_c25_surf_pct_{tag_c}"] = m25["surf"]
                if tag_c == "cut42":
                    row["hmi_matched_phi_c_Mx"] = m25["phi_c"]
            print(f"    -> uncal Phi_c={row['uncal_2d_own_phi_c_hmi_Mx']:.2e} | "
                  f"cut4.2e20: C24 far={row['hmi_c24_far_cut42']:.3f} q={row['hmi_c24_q_req_cut42']:.3f} (surf={row['hmi_c24_surf_pct_cut42']:.1f}%), "
                  f"C25 far={row['hmi_c25_far_cut42']:.3f} q={row['hmi_c25_q_req_cut42']:.3f} (surf={row['hmi_c25_surf_pct_cut42']:.1f}%) | "
                  f"uncut: q={row['hmi_c24_q_req_uncut']:.3f}/{row['hmi_c25_q_req_uncut']:.3f}", flush=True)
    pd.DataFrame(k_rows).to_csv(os.path.join(DATA_DIR, "robustness_2d_kernel_extraction.csv"), index=False)

    # 6. Causal AR-dispersal reservoir (tau_AR = 0, 1, 2, 3, 6 months) invariance under Phi <= 4.2e20 Mx
    print("\n[6. CAUSAL AR-DISPERSAL RESERVOIR INVARIANCE (tau_AR = 0..6 mo, Phi <= 4.2e20 Mx)]:", flush=True)
    lag_rows = []
    lag_matched_rows = []
    lag_fars = [0.80, 1.00, 1.20, 1.45, 1.75, 2.15, 2.50]
    lag_qs = [0.0, 0.05, 0.10, 0.15, 0.22, 0.35]
    for tau in [0.0, 1.0, 2.0, 3.0, 6.0]:
        a_disp = causal_ar_reservoir(acts_m, tau)
        tasks = [(base_kw, F_ssd, far, qv, a_disp, 0.8, 6) for far in lag_fars for qv in lag_qs]
        smap = {}
        if n_workers > 1:
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                for far, qv, sn in ex.map(_cn_worker, tasks):
                    smap[(far, qv)] = sn
        else:
            for t in tasks:
                far, qv, sn = _cn_worker(t)
                smap[(far, qv)] = sn

        # Compute per-grid lag rows (under primary Phi <= 4.2e20 Mx cut)
        lag_inph_ref = lag_anti_ref = 0
        for far in lag_fars:
            c24_rj, c25_rj, c24_rat, c25_rat = [], [], [], []
            d0_24 = d0_25 = 0.0
            lag_inph = lag_anti = 0
            for qv in lag_qs:
                sn = smap[(far, qv)]
                sh = s01.window_metrics(m, sn, a_disp, m_hmi, phi_qr_max=PHI_QR_MAX)
                s24 = s01.window_metrics(m, sn, a_disp, m_c24, anti_bins_ref=sh["bins"], phi_qr_max=PHI_QR_MAX)
                s25 = s01.window_metrics(m, sn, a_disp, m_c25, anti_bins_ref=sh["bins"], phi_qr_max=PHI_QR_MAX)
                c24_rj.append(s24["anti_ext_rjin_pct"]); c25_rj.append(s25["anti_ext_rjin_pct"])
                c24_rat.append(s24["tot_ext_rat"]); c25_rat.append(s25["tot_ext_rat"])
                if qv == 0.0:
                    d0_24, d0_25 = s24["anti_ext_dmin_pct"], s25["anti_ext_dmin_pct"]
                    fb = 2.0 * sn * m.phi[None, :]
                    ab, ib = sh["bins"]
                    lag_inph, _ = cross_corr_lag(acts_m[m_hmi], np.sum(fb[m_hmi][:, ib], axis=1))
                    lag_anti, _ = cross_corr_lag(acts_m[m_hmi], np.sum(fb[m_hmi][:, ab], axis=1))
            if far == 1.00:
                lag_inph_ref, lag_anti_ref = lag_inph, lag_anti
            q24 = 0.0 if 25.9259 <= c24_rj[0] else float(np.interp(25.9259, c24_rj, lag_qs))
            q25 = 0.0 if 30.7692 <= c25_rj[0] else float(np.interp(30.7692, c25_rj, lag_qs))
            rat24 = float(np.interp(q24, lag_qs, c24_rat))
            rat25 = float(np.interp(q25, lag_qs, c25_rat))
            s24_p = min(100.0, abs(d0_24) / (0.7 / 3.4 * 100.0) * 100.0)
            s25_p = min(100.0, abs(d0_25) / (0.8 / 3.4 * 100.0) * 100.0)
            lag_rows.append({
                "tau_ar_months": tau, "far_ratio": far,
                "lag_inph_months": lag_inph, "lag_anti_months": lag_anti,
                "c24_q_req": q24, "c24_tot_rat_at_q": rat24, "c24_dmin_q0_pct": d0_24, "c24_surf_share_pct": s24_p,
                "c25_q_req": q25, "c25_tot_rat_at_q": rat25, "c25_dmin_q0_pct": d0_25, "c25_surf_share_pct": s25_p,
            })

        # Exact interpolated joint HMI Table 1 match for this tau under cut_4.2e20, cut_3.0e20, and uncut
        for cname in ["cut_4.2e20", "cut_3.0e20", "uncut_1.0e22"]:
            m24, m25 = _solve_joint_match(m, smap, a_disp, m_hmi, m_c24, m_c25, lag_fars, lag_qs, cname)
            lag_matched_rows.append({
                "tau_ar_months": tau, "ar_rule": cname,
                "lag_inph_months": lag_inph_ref, "lag_anti_months": lag_anti_ref,
                "c24_far_match": m24["far"], "c24_q_req": m24["q"], "c24_surf_share_pct": m24["surf"],
                "c25_far_match": m25["far"], "c25_q_req": m25["q"], "c25_surf_share_pct": m25["surf"],
            })
            if cname == "cut_4.2e20":
                print(f"  tau={tau:.1f} mo (lag={lag_inph_ref} mo, cut4.2e20): "
                      f"C24 far={m24['far']:.3f} q={m24['q']:.3f} (surf={m24['surf']:.1f}%) | "
                      f"C25 far={m25['far']:.3f} q={m25['q']:.3f} (surf={m25['surf']:.1f}%)", flush=True)
    pd.DataFrame(lag_rows).to_csv(os.path.join(DATA_DIR, "robustness_ar_dispersal_lag.csv"), index=False)
    pd.DataFrame(lag_matched_rows).to_csv(os.path.join(DATA_DIR, "robustness_ar_dispersal_matched.csv"), index=False)

    # 7. Literal 2D HMI (120 G, >=80 px) active-region mask proxy & scavenging-origin diagnostic
    print("\n[7. LITERAL 2D HMI (120 G, 80 px) AR-MASK PROXY & SCAVENGING ORIGIN]:", flush=True)
    scav_meta, sg2d_check = run_ar_mask_proxy_diagnostic(m, S_ssd, acts_m, m_c25)
    print(f"  Scavenging at 3e18 Mx from >4.2e20: {scav_meta['gt_4.2e+20']['scav_frac_pct']:.2f}% "
          f"(flux frac={scav_meta['gt_4.2e+20']['flux_frac_pct']:.1f}%)")
    print(f"  Scavenging at 3e18 Mx from >3.0e20: {scav_meta['gt_3.0e+20']['scav_frac_pct']:.2f}% "
          f"(flux frac={scav_meta['gt_3.0e+20']['flux_frac_pct']:.1f}%)")
    print(f"  2D sg2d check: {sg2d_check}", flush=True)

    meta = {
        "K_diff_uniform_per_day": K_diff_uniform,
        "K_diff_lane_f018_per_day": K_diff_lane,
        "K_bal_lane_f018_per_day": K_bal_lane,
        "calibrated_K0_per_day": 1.2e-4,
        "primary_ar_cut_Mx": PHI_QR_MAX,
        "scavenging_above_cut_c25_far1": scav_meta,
        "sg2d_ar_mask_check": sg2d_check,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(DATA_DIR, "robustness_summary.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
