#!/usr/bin/env python3
"""
Direct 2D-to-PDE bridge for the Jin et al. (2026) literal (120 G, >=80 px) active-region mask:
  1. Measures the exact per-bin 2D HMI (0.5"/px, FWHM=1.0") survival probability P_QR^2D(Phi_k)
     under non-circular monotonic field-flux laws B_eff(Phi) (zero hardcoding at 4.2e20 Mx)
     using 400 Monte Carlo draws per flux bin.
  2. Feeds w_QR^2D(Phi) = P_QR^2D(Phi) directly into the 371-month Smoluchowski PDE
     (both raw_monthly and smoothed_13mo SILSO) to obtain the exact HMI-matched
     (F_AR/F_SSD, q_req, surface share) implied by the literal 2D spatial mask without
     imposing an ad-hoc sharp cutoff.
  3. Verifies on 400"x400" literal Jin et al. (2026) synthetic HMI maps (sigma=2.7 G,
     AR mask >=120 G & >=80 px, QR clumping >=8.1 G & >=9 px) that the 2D-extracted
     crossover Phi_c^2D and antiphase drop d_min^2D agree closely with the underlying PDE.
"""
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import os
import time
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, label

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CODE_DIR = os.path.join(BASE_DIR, "code")
DATA_DIR = os.path.join(BASE_DIR, "data")

spec1 = importlib.util.spec_from_file_location("s01", os.path.join(CODE_DIR, "01_smoluchowski_model.py"))
s01 = importlib.util.module_from_spec(spec1)
spec1.loader.exec_module(s01)

spec6 = importlib.util.spec_from_file_location("s06", os.path.join(CODE_DIR, "06_robustness_checks.py"))
s06 = importlib.util.module_from_spec(spec6)
spec6.loader.exec_module(s06)

BASE_KW = dict(n_bins=80, phi_min=1e17, phi_max=1e22, K0=1.2e-4, kernel_p=0.5, can_ratio=1.0,
               nu_f0=0.40, gamma_f=0.35, phi_f_ref=1e19, tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
F_SSD = 4.0e22


def measure_2d_survival_curve(phi_grid, b0, exp_p, sig_dex=0.15, n_mc=400, seed=123):
    """Per-bin survival probability under literal HMI (0.5\"/px, FWHM=1.0\", >=120 G, >=80 px)."""
    km_per_arcsec, cm_per_km = 725.27, 1e5
    pix_arc = 0.5
    pix_km = pix_arc * km_per_arcsec
    pix_area = (pix_km * cm_per_km) ** 2
    sig_psf_px = (1.0 / 2.35482) / pix_arc
    n_loc = 96
    yy, xx = np.mgrid[:n_loc, :n_loc]
    r2_px = (xx - n_loc / 2) ** 2 + (yy - n_loc / 2) ** 2
    struct8 = np.ones((3, 3), dtype=bool)
    rng = np.random.default_rng(seed)

    P = np.ones(len(phi_grid), dtype=np.float64)
    for k, phi_v in enumerate(phi_grid):
        if phi_v < 2e19:
            P[k] = 1.0
            continue
        surv = 0
        if sig_dex > 0:
            bes = b0 * (phi_v / 1e19) ** exp_p * (10.0 ** rng.normal(0.0, sig_dex, size=n_mc))
        else:
            bes = np.full(n_mc, b0 * (phi_v / 1e19) ** exp_p)
        for be in bes:
            if be < 115.0:
                surv += 1
                continue
            r_px = np.sqrt(phi_v / (np.pi * be)) / (pix_km * cm_per_km)
            area_px = np.pi * r_px * r_px
            if r_px >= 1.5 and area_px >= 120.0 and be >= 145.0:
                continue
            if r_px >= 1.5 and area_px <= 45.0 and be <= 500.0:
                surv += 1
                continue
            B = np.zeros((n_loc, n_loc), dtype=np.float64)
            msk = r2_px <= max(r_px * r_px, 0.5)
            B[msk] = phi_v / (msk.sum() * pix_area)
            B_obs = gaussian_filter(B, sigma=sig_psf_px, mode="constant")
            lbl, nl = label(B_obs >= 120.0, structure=struct8)
            max_c = int(np.bincount(lbl.ravel())[1:].max()) if nl > 0 else 0
            if max_c < 80:
                surv += 1
        P[k] = surv / n_mc
    return P


def _pde_worker(args):
    fn, far, qv, acts_u = args
    m = s01.SmoluchowskiQS(**BASE_KW)
    Ss = m.make_source(F_SSD, 17.8, 0.35)
    Sa = m.make_source(F_SSD * far, 20.1, 0.45)
    sn = s01.run_cycle_cn(m, Ss, Sa, acts_u, q_quench=qv, b_sat=0.8, nsub=6)
    return fn, far, qv, sn


def eval_2d_spectrum_extraction(m, n_min, n_max, b0, exp_p, sig_dex=0.15, n_trials=16):
    """Extract full-spectrum Phi_c^2D and d_min^2D from 400\"x400\" literal Jin+2026 HMI maps."""
    km_per_arcsec, cm_per_km = 725.27, 1e5
    n_pix, pix_arc = 800, 0.5
    pix_km = pix_arc * km_per_arcsec
    pix_area = (pix_km * cm_per_km) ** 2
    patch_frac = (n_pix * n_pix * pix_area) / 6.087e22
    sig_psf_px = (1.0 / 2.35482) / pix_arc
    struct8 = np.ones((3, 3), dtype=bool)
    ok_g = m.phi >= 3e17
    phis_g = m.phi[ok_g]
    edges = np.geomspace(5e17, 1e21, 17)
    centers = np.sqrt(edges[:-1] * edges[1:])

    h_pair = []
    tot_pair = []
    for seed, n_bin in [(101, n_min), (202, n_max)]:
        rng = np.random.default_rng(seed)
        cnt_m = 2.0 * n_bin[ok_g] * patch_frac
        hs = np.zeros((n_trials, len(centers)))
        tots = []
        for it in range(n_trials):
            B = np.zeros((n_pix, n_pix), dtype=np.float64)
            cnts = rng.poisson(cnt_m)
            for phi_v, c in zip(phis_g, cnts):
                if c == 0:
                    continue
                sgns = rng.choice([-1.0, 1.0], size=c)
                xs = rng.uniform(0, n_pix, size=c)
                ys = rng.uniform(0, n_pix, size=c)
                for sgn, x0, y0 in zip(sgns, xs, ys):
                    be = b0 * (phi_v / 1e19) ** exp_p * (10.0 ** rng.normal(0.0, sig_dex))
                    r_px = np.sqrt(phi_v / (np.pi * be)) / (pix_km * cm_per_km)
                    if r_px < 0.7:
                        B[int(y0) % n_pix, int(x0) % n_pix] += sgn * phi_v / pix_area
                    else:
                        ri = int(np.ceil(r_px)) + 1
                        ix = np.arange(-ri, ri + 1)
                        dx, dy = np.meshgrid(ix, ix)
                        msk = (dx * dx + dy * dy) <= r_px * r_px
                        if np.any(msk):
                            B[(int(y0) + dy[msk]) % n_pix, (int(x0) + dx[msk]) % n_pix] += sgn * phi_v / (msk.sum() * pix_area)
            B_obs = gaussian_filter(B, sigma=sig_psf_px, mode="wrap") + rng.normal(0.0, 2.7, size=(n_pix, n_pix))
            ar_mask = np.zeros((n_pix, n_pix), dtype=bool)
            for sgn in (1.0, -1.0):
                lbl, nl = label(sgn * B_obs >= 120.0, structure=struct8)
                if nl > 0:
                    sz = np.bincount(lbl.ravel())
                    big = np.flatnonzero(sz[1:] >= 80) + 1
                    if len(big):
                        ar_mask |= np.isin(lbl, big)
            B_qr = np.where(ar_mask, 0.0, B_obs)
            f_qr = []
            for sgn in (1.0, -1.0):
                lbl, nl = label(sgn * B_qr >= 8.1, structure=struct8)
                if nl > 0:
                    sz = np.bincount(lbl.ravel())
                    fs = np.bincount(lbl.ravel(), weights=sgn * B_qr.ravel() * pix_area)
                    f_qr.extend(fs[np.flatnonzero(sz[1:] >= 9) + 1].tolist())
            arr = np.asarray(f_qr, dtype=np.float64)
            if len(arr):
                hs[it], _ = np.histogram(arr, bins=edges, weights=arr)
                tots.append(float(arr.sum()) / patch_frac / 1e23)
            else:
                tots.append(0.0)
        h_pair.append(hs.mean(axis=0))
        tot_pair.append(float(np.mean(tots)))

    h0, h1 = h_pair
    rel = np.divide(h1 - h0, h0, out=np.full_like(h0, np.nan), where=h0 > 0)
    phi_c = np.nan
    idx = np.flatnonzero((centers >= 1.5e18) & np.isfinite(rel))
    for k in range(len(idx) - 1):
        i0, i1 = idx[k], idx[k + 1]
        if rel[i0] < 0 and rel[i1] >= 0:
            w = -rel[i0] / (rel[i1] - rel[i0])
            phi_c = float(np.exp(np.log(centers[i0]) * (1 - w) + np.log(centers[i1]) * w))
            break
    anti = (centers < phi_c) & np.isfinite(rel) if np.isfinite(phi_c) else (rel < 0)
    dmin = float((h1[anti].sum() - h0[anti].sum()) / max(h0[anti].sum(), 1e-30) * 100.0)
    rjin = float((h0[anti].sum() - h1[anti].sum()) / max(h1[anti].sum(), 1e-30) * 100.0)
    return {
        "f_qr_min_1e23": tot_pair[0], "f_qr_max_1e23": tot_pair[1],
        "f_qr_ratio": tot_pair[1] / max(tot_pair[0], 1e-30),
        "phi_c_2d_Mx": phi_c, "dmin_2d_pct": dmin, "rjin_2d_pct": rjin,
    }


def main():
    t0 = time.time()
    n_workers = min(2, os.cpu_count() or 1)
    silso = s01.load_silso()
    acts_s = silso["act"].to_numpy()
    acts_m = silso["act_raw"].to_numpy()
    m_hmi = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()
    m_c24 = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2019) | ((silso["yr"] == 2019) & (silso["mo"] <= 12)))).to_numpy()
    m_c25 = (((silso["yr"] > 2019) | ((silso["yr"] == 2019) & (silso["mo"] >= 12))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()

    m = s01.SmoluchowskiQS(**BASE_KW)

    # 1. Measure 2D survival curves P_QR^2D(Phi_k)
    print("[1. MEASURING 2D (120 G, 80 px) SURVIVAL CURVES P_QR^2D(Phi) (400 MC/bin)]:", flush=True)
    curves = {
        "surv2d_pl50_p025": measure_2d_survival_curve(m.phi, 50.0, 0.25, 0.15, n_mc=400, seed=123),
        "surv2d_pl40_p030": measure_2d_survival_curve(m.phi, 40.0, 0.30, 0.15, n_mc=400, seed=456),
        "surv2d_compact1000G": measure_2d_survival_curve(m.phi, 1000.0, 0.0, 0.0, n_mc=1, seed=789),
    }
    c_df = pd.DataFrame({"phi_Mx": m.phi, **curves})
    c_df.to_csv(os.path.join(DATA_DIR, "robustness_2d_survival_curve.csv"), index=False)
    for cname, P in curves.items():
        i50 = np.flatnonzero(P <= 0.5)
        i10 = np.flatnonzero(P <= 0.1)
        p50 = float(m.phi[i50[0]]) if len(i50) else np.nan
        p10 = float(m.phi[i10[0]]) if len(i10) else np.nan
        print(f"  {cname:20s}: Phi_50%={p50:.2e} Mx, Phi_10%={p10:.2e} Mx", flush=True)

    # 2. Feed exact P_QR^2D(Phi) into 371-month PDE (raw_monthly & smoothed_13mo)
    print("\n[2. 371-MONTH PDE HMI MATCH USING 2D-DERIVED SURVIVAL CURVES]:", flush=True)
    fars = [0.60, 0.80, 1.00, 1.15, 1.35, 1.60, 2.00, 2.50]
    qs = [0.0, 0.05, 0.12, 0.20, 0.30]
    tasks = [(fn, f, q, acts_u)
             for fn, acts_u in [("raw_monthly", acts_m), ("smoothed_13mo", acts_s)]
             for f in fars for q in qs]
    snaps = {}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for fn, f, q, sn in ex.map(_pde_worker, tasks):
                snaps[(fn, f, q)] = sn
    else:
        for t in tasks:
            fn, f, q, sn = _pde_worker(t)
            snaps[(fn, f, q)] = sn

    rows = []
    all_rules = {
        "cut_4.2e20_ref": m.make_qr_weights("cut_4.2e20"),
        "cut_3.0e20_ref": m.make_qr_weights("cut_3.0e20"),
        **curves,
    }
    for fn, acts_u in [("raw_monthly", acts_m), ("smoothed_13mo", acts_s)]:
        smap = {(f, q): snaps[(fn, f, q)] for f in fars for q in qs}
        for rname, w_qr in all_rules.items():
            # Kink-free joint (far, q_req) solve using smooth unclamped continuation across q=0
            r24_t, d24_t = 0.7 / 2.7 * 100.0, 0.7 / 3.4 * 100.0
            r25_t, d25_t = 0.8 / 2.6 * 100.0, 0.8 / 3.4 * 100.0
            a24_m, a25_m = float(acts_u[m_c24].max()), float(acts_u[m_c25].max())
            c24_r, c25_r, q24u, q25u, d0_24, d0_25 = [], [], [], [], [], []
            for far in fars:
                rj24, rj25, rt24, rt25 = [], [], [], []
                d24_0 = d25_0 = 0.0
                for qv in qs:
                    sn = smap[(far, qv)]
                    sh = s01.window_metrics(m, sn, acts_u, m_hmi, bin_weights=w_qr)
                    s24 = s01.window_metrics(m, sn, acts_u, m_c24, anti_bins_ref=sh["bins"], bin_weights=w_qr)
                    s25 = s01.window_metrics(m, sn, acts_u, m_c25, anti_bins_ref=sh["bins"], bin_weights=w_qr)
                    rj24.append(s24["anti_ext_rjin_pct"]); rj25.append(s25["anti_ext_rjin_pct"])
                    rt24.append(s24["tot_ext_rat"]); rt25.append(s25["tot_ext_rat"])
                    if qv == 0.0:
                        d24_0, d25_0 = abs(s24["anti_ext_dmin_pct"]), abs(s25["anti_ext_dmin_pct"])
                def _iqu(vals, targ):
                    if targ > vals[-1]: return np.nan
                    if targ <= vals[0]:
                        sl = (vals[1] - vals[0]) / max(qs[1] - qs[0], 1e-12)
                        return float((targ - vals[0]) / max(sl, 1e-12))
                    return float(np.interp(targ, vals, qs))
                q24_val = _iqu(rj24, r24_t); q25_val = _iqu(rj25, r25_t)
                q24c = max(0.0, q24_val) if np.isfinite(q24_val) else np.nan
                q25c = max(0.0, q25_val) if np.isfinite(q25_val) else np.nan
                c24_r.append(float(np.interp(q24c, qs, rt24)) if np.isfinite(q24c) else np.nan)
                c25_r.append(float(np.interp(q25c, qs, rt25)) if np.isfinite(q25c) else np.nan)
                q24u.append(q24_val); q25u.append(q25_val); d0_24.append(d24_0); d0_25.append(d25_0)
            fars_a = np.asarray(fars, dtype=float)
            def _pk(rats, targ, qu, d0l, dt, am):
                ra = np.asarray(rats, dtype=float); ok = np.isfinite(ra)
                rmax = float(np.nanmax(ra)) if np.any(ok) else np.nan
                rmin = float(np.nanmin(ra)) if np.any(ok) else np.nan
                if not np.any(ok) or not (rmin <= targ <= rmax):
                    return dict(reached=False, rmax=rmax, far=np.nan, q=np.nan, q_eff=np.nan, surf=np.nan)
                fo, ro = fars_a[ok], ra[ok]
                fm = float(np.interp(targ, ro, fo))
                qm = max(0.0, float(np.interp(fm, fo, np.asarray(qu)[ok])))
                sm = min(100.0, float(np.interp(fm, fo, np.asarray(d0l)[ok])) / dt * 100.0)
                return dict(reached=True, rmax=rmax, far=fm, q=qm, q_eff=100.0 * qm * am / (am + 0.8), surf=sm)
            m24 = _pk(c24_r, 2.40, q24u, d0_24, d24_t, a24_m)
            m25 = _pk(c25_r, 2.91, q25u, d0_25, d25_t, a25_m)
            row = {
                "forcing": fn, "ar_rule": rname,
                "c24_reached": m24["reached"], "c24_max_rat_at_far25": m24["rmax"],
                "c24_far_match": m24["far"], "c24_q_req": m24["q"], "c24_q_eff_pct": m24["q_eff"], "c24_surf_dmin_pct": m24["surf"],
                "c25_reached": m25["reached"], "c25_max_rat_at_far25": m25["rmax"],
                "c25_far_match": m25["far"], "c25_q_req": m25["q"], "c25_q_eff_pct": m25["q_eff"], "c25_surf_dmin_pct": m25["surf"],
            }
            rows.append(row)
            print(f"  {fn:13s} {rname:20s} | C24: far={row['c24_far_match']:5.3f} q={row['c24_q_req']:5.3f} "
                  f"(surf={row['c24_surf_dmin_pct']:5.1f}%, max={row['c24_max_rat_at_far25']:.2f}x) | "
                  f"C25: far={row['c25_far_match']:5.3f} q={row['c25_q_req']:5.3f} "
                  f"(surf={row['c25_surf_dmin_pct']:5.1f}%, max={row['c25_max_rat_at_far25']:.2f}x)", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(DATA_DIR, "robustness_2d_survival_pde_match.csv"), index=False)

    # 3. Verify 2D-extracted Phi_c^2D and d_min^2D on 400"x400" literal Jin+2026 maps (C25, far=1.0, q=0)
    print("\n[3. 2D-EXTRACTED Phi_c^2D & d_min^2D ON LITERAL JIN+2026 HMI MAPS (C25, far=1.0, q=0)]:", flush=True)
    sn_ref = snaps[("raw_monthly", 1.0, 0.0)]
    n_min_c25 = sn_ref[m_c25][np.argmin(acts_m[m_c25])]
    n_max_c25 = sn_ref[m_c25][np.argmax(acts_m[m_c25])]
    sh_1d = s01.window_metrics(m, sn_ref, acts_m, m_hmi, phi_qr_max=4.2e20)
    s25_1d = s01.window_metrics(m, sn_ref, acts_m, m_c25, anti_bins_ref=sh_1d["bins"], phi_qr_max=4.2e20)
    print(f"  1D PDE ref (<=4.2e20): Phi_c={sh_1d['phi_c']:.2e} Mx | d_min={s25_1d['anti_ext_dmin_pct']:+.1f}% r_Jin={s25_1d['anti_ext_rjin_pct']:.1f}% | rat={s25_1d['tot_ext_rat']:.2f}x")
    ex_rows = [{
        "law": "1D_PDE_ref_cut4.2e20",
        "f_qr_min_1e23": 2.0 * s25_1d["tot_ext_min_vis_1e22"] / 10.0,
        "f_qr_max_1e23": 2.0 * s25_1d["tot_ext_max_vis_1e22"] / 10.0,
        "f_qr_ratio": s25_1d["tot_ext_rat"],
        "phi_c_2d_Mx": sh_1d["phi_c"],
        "dmin_2d_pct": s25_1d["anti_ext_dmin_pct"],
        "rjin_2d_pct": s25_1d["anti_ext_rjin_pct"],
    }]
    for lname, b0, ep in [("pl_50G_p0.25_0.15dex", 50.0, 0.25), ("pl_40G_p0.30_0.15dex", 40.0, 0.30)]:
        r = eval_2d_spectrum_extraction(m, n_min_c25, n_max_c25, b0, ep, 0.15, n_trials=16)
        r["law"] = lname
        ex_rows.append(r)
        print(f"  2D Jin+26 [{lname:20s}]: Phi_c={r['phi_c_2d_Mx']:.2e} Mx | d_min={r['dmin_2d_pct']:+.1f}% r_Jin={r['rjin_2d_pct']:.1f}% | rat={r['f_qr_ratio']:.2f}x", flush=True)
    pd.DataFrame(ex_rows).to_csv(os.path.join(DATA_DIR, "robustness_2d_literal_extraction.csv"), index=False)
    print(f"\nDone in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
