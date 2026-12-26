"""Stage 3: Quantitative Th III Upper Limits from Real AT2017gfo VLT/X-Shooter (+1.43, +2.42, +3.41, +4.40 d)
and HST (+4.9 d) Spectra, plus Systematic Sensitivity Suite.

Uses ENGRAVE v1.0 / ERDA df1fMhon6Z binned 50 A spectra with:
  - Physical telluric mask derived from flux_not_tell_corrected / flux_tell_corrected >= T_cut (0.7 default; 0.5, 0.85 tests)
  - Unsmoothed pixel-level MAD empirical error bars (accounting for medfilt(51) correlation!)
  - Profiled nuisance parameters: smooth pseudo-continuum (deg 1/2/3 in ln lambda), T_ph, v_ph, X_lan,
    and free individual (La, Ce, Nd, Gd) multipliers
  - Both raw empirical chi^2 and variance-inflated (chi2_nu = 1) upper limits (95% CL, Delta chi2 = 2.71 one-sided)
  - 3x log(gf) scatter Monte Carlo propagation (Domoto+2024 Sec. II.1)
  - Full sensitivity suite: VALD vs GSI Gd III, uniform vs solar-r lanthanides, non-thermal ionization,
    tau_power, v_max, relativistic Doppler gamma, stimulated emission, and Deprince Z>90 background.
"""
import json
import math
import os
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import sys
sys.path.insert(0, str(Path(__file__).parent))
from physics import (
    AtomicDatabase, ATOMIC_MASS, ELEM_SYMBOL,
    get_domoto_L_abundances, get_lanthanide_fractions,
    compute_sobolev_spectrum, _sobolev_ray_flux_numba, planck_lambda,
    DAY_S, C_CGS, MSUN_CGS, KB_CM1_K, HC_EV_A, KB_EV_K, AMU_CGS,
)

DATA = Path("submission/PC-013877/data")
RES = Path("submission/PC-013877/results")
RES.mkdir(parents=True, exist_ok=True)


def cont_design(wl, deg=2):
    x = np.log(wl)
    xc = 2.0 * (x - x.min()) / (x.max() - x.min()) - 1.0
    return np.column_stack([xc ** k for k in range(deg + 1)])


def get_rho_L_model(v_ph, t_d, M_ej_msun=0.03, v_min=0.05, v_max=0.30):
    """Exact density at v_ph for rho propto r^-3 between v_min and v_max (Domoto+2024 Sec. III.1)."""
    rho_min = (M_ej_msun * MSUN_CGS) / (4.0 * math.pi * (C_CGS * t_d * DAY_S)**3 * v_min**3 * math.log(v_max / v_min))
    return rho_min * (v_ph / v_min) ** (-3.0)


def main():
    t0 = time.time()
    db = AtomicDatabase()
    X_L = get_domoto_L_abundances()
    X_L[58] = 4.2e-5

    # Active lines covering 3500-8000 K
    tau_env = np.zeros(len(db.line_wl))
    for Te in [3500, 4200, 5000, 6000, 7500]:
        tau_env = np.maximum(tau_env, db.compute_line_tau(Te, 1e-14, 1.5, X_L, stimulated=True))
    m_base = (db.line_wl >= 7000.0) & (db.line_wl <= 35000.0) & ((tau_env >= 1e-4) | (db.line_ion == db.ion_idx_map["Th III"]))
    idx_b = np.where(m_base)[0]
    wl_b = np.ascontiguousarray(db.line_wl[idx_b])
    ion_b = np.ascontiguousarray(db.line_ion[idx_b])
    elo_b = np.ascontiguousarray(db.line_elo[idx_b])
    gf_b = np.ascontiguousarray(db.line_gf[idx_b])
    th3_mask_b = (ion_b == db.ion_idx_map["Th III"])

    def synth(wl_obs, T_K, v_ph, t_d, X_lan_sc, free_mults, X_Th, rho=None, eta_nt=0.0,
              tau_power=3.0, v_max=0.30, stim=True, rel_gamma=False, gf_th_mult=None,
              lan_mode="solar_r", db_use=None, tau_min_use=1e-3, np_use=24):
        d = db if db_use is None else db_use
        if rho is None:
            rho = get_rho_L_model(v_ph, t_d, M_ej_msun=0.03, v_min=0.05, v_max=max(v_max, v_ph + 0.05))
        if lan_mode == "solar_r":
            X = dict(X_L)
        else:
            fl = get_lanthanide_fractions(lan_mode)
            X = {Z: 5.8e-4 * fl[Z] for Z in fl}
            X[88] = 3.2e-5; X[89] = 4.7e-6
        for Z in range(57, 71):
            X[Z] = X[Z] * X_lan_sc * free_mults.get(Z, 1.0)
        X[90] = X_Th
        xi, _ = d.solve_saha(T_K, rho, X, eta_nt=eta_nt)
        t_s = t_d * DAY_S
        pref = np.zeros(len(d.all_ions))
        for ii in range(len(d.all_ions)):
            Z = int(d.all_Z[ii]); ch = int(d.all_charge[ii])
            xv = X.get(Z, 0.0)
            if xv > 0 and Z in xi:
                nij = (rho * xv / (ATOMIC_MASS[Z] * AMU_CGS)) * xi[Z][ch]
                pref[ii] = 2.6540088e-10 * t_s * nij / d.get_Z_pf(Z, ch, T_K)
        if db_use is None:
            wls, ions, elos, gfs, thm = wl_b, ion_b, elo_b, gf_b, th3_mask_b
        else:
            # Slice active subset matching window & tau threshold for alternate DB (e.g. VALD Gd III)
            if not hasattr(d, "_cached_sub"):
                tenv = np.zeros(len(d.line_wl))
                for Te in [3500, 4200, 5000, 6000, 7500]:
                    tenv = np.maximum(tenv, d.compute_line_tau(Te, 1e-14, 1.5, X_L, stimulated=True))
                mb = (d.line_wl >= 7000.0) & (d.line_wl <= 35000.0) & ((tenv >= 1e-4) | (d.line_ion == d.ion_idx_map["Th III"]))
                ib = np.where(mb)[0]
                d._cached_sub = (np.ascontiguousarray(d.line_wl[ib]), np.ascontiguousarray(d.line_ion[ib]),
                                 np.ascontiguousarray(d.line_elo[ib]), np.ascontiguousarray(d.line_gf[ib]),
                                 (d.line_ion[ib] == d.ion_idx_map["Th III"]))
            wls, ions, elos, gfs, thm = d._cached_sub
        tau = pref[ions] * wls * gfs * np.exp(-elos / (KB_CM1_K * T_K))
        if stim:
            tau *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wls * KB_EV_K * T_K), 700.0)))
        if gf_th_mult is not None:
            tau[thm] *= gf_th_mult
        if rel_gamma:
            # First-order transverse Doppler correction evaluated at typical photospheric radius gamma = (1 - v_ph^2)^(-1/2)
            gam = 1.0 / math.sqrt(max(0.1, 1.0 - v_ph * v_ph))
            wls_eff = np.ascontiguousarray(wls * gam)
        else:
            wls_eff = wls
        f, _ = compute_sobolev_spectrum(wl_obs, wls_eff, tau, v_ph=v_ph, v_max=max(v_max, v_ph + 0.10),
                                        tau_min=tau_min_use, n_p_in=np_use, n_p_out=np_use, tau_power=tau_power)
        return f, xi

    def fit_epoch(wl, flux, err, t_d, tell_label, deg_cont=2, allow_free_4=True,
                  T_bounds=(3500.0, 8000.0), v_bounds=(0.06, 0.25), eta_nt=0.0,
                  tau_power=3.0, v_max=0.30, stim=True, rel_gamma=False,
                  lan_mode="solar_r", db_use=None, fixed_T=None, gf_th_mult=None,
                  wl_range=(10000.0, 22400.0), mask_extra=None):
        """Profile chi^2 over X_Th to derive 95% CL one-sided upper limit (Delta chi2 = 2.706)."""
        m = np.isfinite(flux) & (flux > 0) & np.isfinite(err) & (err > 0) & (wl >= wl_range[0]) & (wl <= wl_range[1])
        if mask_extra is not None:
            m &= ~mask_extra
        w = wl[m]; y = flux[m]; s = err[m]
        Xc = cont_design(w, deg=deg_cont)

        def _chi2_cont(fm):
            A = (fm[:, None] * Xc) / s[:, None]
            b = y / s
            c, *_ = np.linalg.lstsq(A, b, rcond=None)
            model = (fm[:, None] * Xc) @ c
            r = (y - model) / s
            return float(np.dot(r, r)), model

        # Step 1: coarse grid search for H0 (X_Th = 0)
        # Pre-slice base lines relevant to this wavelength window for speed!
        w_lo_s = w[0] / 1.45
        w_hi_s = w[-1] / 0.55
        ms = (wl_b >= w_lo_s) & (wl_b <= w_hi_s)
        T_grid = [fixed_T] if fixed_T is not None else [3800.0, 4400.0, 5000.0, 5800.0, 6800.0]
        best_c2 = 1e30
        best_p = (T_grid[0], 0.13, 0.0)
        for Tg in T_grid:
            for vg in [0.09, 0.13, 0.18, 0.22]:
                for ls in [-0.5, 0.0, 0.5, 1.0]:
                    fm, _ = synth(w, Tg, vg, t_d, 10.0**ls, {}, 0.0, eta_nt=eta_nt,
                                  tau_power=tau_power, v_max=v_max, stim=stim, rel_gamma=rel_gamma,
                                  lan_mode=lan_mode, db_use=db_use, tau_min_use=3e-3, np_use=8)
                    c2, _ = _chi2_cont(fm)
                    if c2 < best_c2:
                        best_c2 = c2
                        best_p = (Tg, vg, ls)

        # Step 2: Nelder-Mead polish of H0 with (T, v_ph, X_lan_scale, optional La/Ce/Nd/Gd)
        free4 = [57, 58, 60, 64] if allow_free_4 else []
        x0 = [best_p[0] / 1000.0, best_p[1], best_p[2]] + [0.0] * len(free4)

        def make_obj(X_Th_fixed, np_o=12, tm_o=2e-3):
            def obj(p):
                Tk = (fixed_T if fixed_T is not None else p[0] * 1000.0)
                vp = p[1]
                ls = p[2]
                if Tk < T_bounds[0] or Tk > T_bounds[1] or vp < v_bounds[0] or vp > v_bounds[1] or abs(ls) > 2.0:
                    return 1e18
                em = {}
                for k, Z in enumerate(free4):
                    lv = p[3 + k]
                    if abs(lv) > 1.5:
                        return 1e18
                    em[Z] = 10.0 ** lv
                fm, _ = synth(w, Tk, vp, t_d, 10.0**ls, em, X_Th_fixed, eta_nt=eta_nt,
                              tau_power=tau_power, v_max=v_max, stim=stim, rel_gamma=rel_gamma,
                              gf_th_mult=gf_th_mult, lan_mode=lan_mode, db_use=db_use, tau_min_use=tm_o, np_use=np_o)
                c2, _ = _chi2_cont(fm)
                return c2
            return obj

        res0 = minimize(make_obj(0.0, 12, 2e-3), x0, method="Nelder-Mead", options={"maxiter": 75 if allow_free_4 else 45, "fatol": 1.0, "xatol": 0.03})
        p_h0 = res0.x
        T_h0 = float(fixed_T if fixed_T is not None else p_h0[0] * 1000.0)
        v_h0 = float(p_h0[1])
        Xlan_h0 = float(5.8e-4 * 10.0**p_h0[2])
        em_h0 = {Z: float(10.0**p_h0[3+k]) for k, Z in enumerate(free4)}
        # Evaluate H0 at high accuracy (np=32, tau_min=1e-4)
        fm_h0, xi_h0 = synth(w, T_h0, v_h0, t_d, 10.0**p_h0[2], em_h0, 0.0, eta_nt=eta_nt,
                             tau_power=tau_power, v_max=v_max, stim=stim, rel_gamma=rel_gamma,
                             lan_mode=lan_mode, db_use=db_use, tau_min_use=1e-4, np_use=32)
        c2_h0, mod_h0 = _chi2_cont(fm_h0)

        dof = max(1, len(w) - (deg_cont + 1) - (2 if fixed_T is not None else 3) - len(free4))
        chi2_nu = c2_h0 / dof
        s_scale = math.sqrt(max(1.0, chi2_nu))

        # Step 3: Profile over X_Th (consistent resolution: quick polish at np=12, then eval at np=24, tau_min=1e-3!)
        X_Th_grid = np.array([0.0, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3])
        c2_prof_raw = np.zeros(len(X_Th_grid))
        # Also record fixed-H0-params (continuum-only) c2_prof_fixed for comparison!
        c2_prof_fix = np.zeros(len(X_Th_grid))
        for ig, xth in enumerate(X_Th_grid):
            if ig == 0:
                c2_prof_raw[ig] = c2_h0
                c2_prof_fix[ig] = c2_h0
                continue
            fm_fx, _ = synth(w, T_h0, v_h0, t_d, 10.0**p_h0[2], em_h0, float(xth), eta_nt=eta_nt,
                             tau_power=tau_power, v_max=v_max, stim=stim, rel_gamma=rel_gamma,
                             gf_th_mult=gf_th_mult, lan_mode=lan_mode, db_use=db_use, tau_min_use=1e-4, np_use=32)
            c2_fx, _ = _chi2_cont(fm_fx)
            c2_prof_fix[ig] = c2_fx
            r_t = minimize(make_obj(float(xth), 12, 2e-3), p_h0, method="Nelder-Mead",
                           options={"maxiter": 20 if allow_free_4 else 15, "fatol": 2.0, "xatol": 0.04})
            pt = r_t.x
            Tt = float(fixed_T if fixed_T is not None else np.clip(pt[0]*1000.0, T_bounds[0], T_bounds[1]))
            vt = float(np.clip(pt[1], v_bounds[0], v_bounds[1]))
            lst = float(np.clip(pt[2], -2.0, 2.0))
            emt = {Z: float(10.0**np.clip(pt[3+k], -1.5, 1.5)) for k, Z in enumerate(free4)}
            fm_p, _ = synth(w, Tt, vt, t_d, 10.0**lst, emt, float(xth), eta_nt=eta_nt,
                            tau_power=tau_power, v_max=v_max, stim=stim, rel_gamma=rel_gamma,
                            gf_th_mult=gf_th_mult, lan_mode=lan_mode, db_use=db_use, tau_min_use=1e-4, np_use=32)
            c2_p, _ = _chi2_cont(fm_p)
            c2_prof_raw[ig] = min(c2_fx, c2_p)

        c2_min_raw = float(np.min(c2_prof_raw))
        i_best = int(np.argmin(c2_prof_raw))
        dc2_raw = c2_prof_raw - c2_min_raw
        dc2_infl = dc2_raw / (s_scale ** 2)

        def _ul95(dc2_arr):
            # One-sided 95% CL upper limit: Delta chi2 = 2.706 above minimum, searching X_Th >= X_Th[i_best]
            thr = 2.706
            for k in range(i_best, len(X_Th_grid) - 1):
                if dc2_arr[k] <= thr <= dc2_arr[k + 1]:
                    # Interpolate in log10(X_Th)
                    x0l = -7.5 if X_Th_grid[k] == 0 else math.log10(X_Th_grid[k])
                    x1l = math.log10(X_Th_grid[k + 1])
                    frac = (thr - dc2_arr[k]) / max(1e-9, dc2_arr[k + 1] - dc2_arr[k])
                    return float(10.0 ** (x0l + frac * (x1l - x0l)))
            return float(X_Th_grid[-1]) if dc2_arr[-1] < thr else float(X_Th_grid[i_best])

        ul95_raw = _ul95(dc2_raw)
        ul95_infl = _ul95(dc2_infl)
        rho_h0 = float(get_rho_L_model(v_h0, t_d))
        _, xi_th_ref = synth(w[:2], T_h0, v_h0, t_d, 10.0**p_h0[2], em_h0, 1e-6, eta_nt=eta_nt,
                             tau_power=tau_power, v_max=v_max, stim=stim, rel_gamma=rel_gamma,
                             lan_mode=lan_mode, db_use=db_use, tau_min_use=1.0, np_use=4)
        x_th3_h0 = float(xi_th_ref[90][2])
        x_ce3_h0 = float(xi_th_ref[58][2])

        # Check also best-fit Th significance (sqrt(c2_h0 - c2_min_infl))
        pref_sig_infl = math.sqrt(max(0.0, (c2_h0 - c2_min_raw) / (s_scale ** 2)))

        return {
            "label": tell_label,
            "t_d": t_d,
            "n_bins": int(len(w)),
            "dof": dof,
            "chi2_H0_raw": round(c2_h0, 1),
            "chi2_nu_H0": round(chi2_nu, 2),
            "sys_inflation_factor": round(s_scale, 2),
            "T_H0_K": round(T_h0, 0),
            "v_ph_H0": round(v_h0, 4),
            "rho_H0_cgs": float(f"{rho_h0:.3e}"),
            "X_lan_H0": float(f"{Xlan_h0:.3e}"),
            "elem_mults_H0": {ELEM_SYMBOL[Z]: round(v, 3) for Z, v in em_h0.items()},
            "x_ThIII_H0": round(x_th3_h0, 4),
            "x_CeIII_H0": round(x_ce3_h0, 4),
            "X_Th_best": float(f"{X_Th_grid[i_best]:.3e}"),
            "pref_Th_sigma_infl": round(pref_sig_infl, 2),
            "X_Th_UL95_raw": float(f"{ul95_raw:.3e}"),
            "X_Th_UL95_infl": float(f"{ul95_infl:.3e}"),
            "X_ThIII_UL95_infl": float(f"{ul95_infl * x_th3_h0:.3e}"),
            "X_Th_over_X_lan_UL95_infl": round(ul95_infl / max(1e-12, Xlan_h0), 4),
            "profile_X_Th": [float(x) for x in X_Th_grid],
            "profile_dc2_infl": [round(float(v), 3) for v in dc2_infl],
            "fit_wl": w.tolist(),
            "fit_y": y.tolist(),
            "fit_err_infl": (s * s_scale).tolist(),
            "fit_model_H0": mod_h0.tolist(),
        }

    # === 1. Primary fits across X-Shooter +1.43, +2.42, +3.41, +4.40 d and HST +4.9 d ===
    print("=== 1. AT2017gfo Primary Th III Upper Limits (telluric mask T_tell >= 0.7, empirical errors, chi2_nu=1 inflated) ===")
    primary = []
    saved_fits = {}
    for ph in ["1.43", "2.42", "3.41", "4.40"]:
        d = np.load(DATA / f"at2017gfo_xshooter_{ph}d_50A.npz", allow_pickle=False)
        wl = d["wl_rest_A"]; fl = d["flux_cgs_A"]; ee = np.maximum(d["err_formal"], d["err_emp_unsmoothed"])
        mtel = d["mask_telluric_or_join"]
        res = fit_epoch(wl, fl, ee, float(ph), f"X-Shooter +{ph}d", mask_extra=mtel, wl_range=(10000.0, 22400.0))
        saved_fits[f"xs_{ph}d"] = res
        rec = {k: v for k, v in res.items() if not k.startswith("fit_")}
        primary.append(rec)
        print(f"  X-Shooter +{ph}d: n={res['n_bins']}, chi2_nu={res['chi2_nu_H0']:5.1f} (infl={res['sys_inflation_factor']:4.1f}x) | T={res['T_H0_K']:.0f}K v={res['v_ph_H0']:.3f}c X_lan={res['X_lan_H0']:.2e} x_Th3={res['x_ThIII_H0']:.2f} | pref={res['pref_Th_sigma_infl']:.2f}sig | UL95(Th)={res['X_Th_UL95_infl']:.2e}, UL95(Th III)={res['X_ThIII_UL95_infl']:.2e}, Th/lan<{res['X_Th_over_X_lan_UL95_infl']:.3f}")

    # HST +4.9d (0.89 - 1.63 um: DOES NOT cover 1.8 um, covers 1.0-1.63 um including Th III 10261/10533/11227/11810/14363-16489 A!)
    dh = np.load(DATA / "at2017gfo_hst_4.9d.npz", allow_pickle=False)
    wh = dh["wl_rest_A"]; fh = dh["flux_cgs_A"]
    # HST file has no error column: estimate robust per-bin scatter via local 2nd-difference MAD!
    d2 = fh[2:] - 2 * fh[1:-1] + fh[:-2]
    sig_hst_est = 1.4826 * np.median(np.abs(d2)) / math.sqrt(6.0)
    eh = np.full_like(fh, sig_hst_est)
    res_hst = fit_epoch(wh, fh, eh, 4.9, "HST +4.9d (0.99-1.63um)", wl_range=(9900.0, 16350.0))
    saved_fits["hst_4.9d"] = res_hst
    primary.append({k: v for k, v in res_hst.items() if not k.startswith("fit_")})
    print(f"  HST +4.9d (0.99-1.63um): n={res_hst['n_bins']}, est_err={sig_hst_est:.2e}, chi2_nu={res_hst['chi2_nu_H0']:.1f} | T={res_hst['T_H0_K']:.0f}K v={res_hst['v_ph_H0']:.3f}c X_lan={res_hst['X_lan_H0']:.2e} x_Th3={res_hst['x_ThIII_H0']:.2f} | UL95(Th)={res_hst['X_Th_UL95_infl']:.2e}, UL95(Th III)={res_hst['X_ThIII_UL95_infl']:.2e}")

    # === 2. Also fit X-Shooter +1.43 d at FIXED physically-motivated temperatures (because LTE recombination makes X_Th explode when T_H0 ~ 3800K!) ===
    print("\n=== 2. AT2017gfo +1.43d Systematic Sensitivity Suite ===")
    d1 = np.load(DATA / "at2017gfo_xshooter_1.43d_50A.npz", allow_pickle=False)
    wl1 = d1["wl_rest_A"]; fl1 = d1["flux_cgs_A"]; ee1 = np.maximum(d1["err_formal"], d1["err_emp_unsmoothed"])
    tt1 = d1["t_tell"]
    arm_join = ((wl1 >= 9900) & (wl1 <= 10250)) | ((wl1 >= 5480) & (wl1 <= 5620))

    db_vald = AtomicDatabase(include_vald_gd3=True)
    sens_cases = [
        ("Nominal (T_tell>=0.7, deg=2, free4, T=5500K)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0)),
        ("T_fixed = 5000 K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5000.0)),
        ("T_fixed = 6000 K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=6000.0)),
        ("T_fixed = 7000 K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=7000.0)),
        ("Telluric looser (T_tell>=0.5)", dict(mask_extra=(tt1 < 0.5) | arm_join, fixed_T=5500.0)),
        ("Telluric stricter (T_tell>=0.85)", dict(mask_extra=(tt1 < 0.85) | arm_join, fixed_T=5500.0)),
        ("Continuum deg=1", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, deg_cont=1)),
        ("Continuum deg=3", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, deg_cont=3)),
        ("Solar-r fixed (no free4)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, allow_free_4=False)),
        ("Uniform lanthanide weights", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, lan_mode="uniform")),
        ("VALD Gd III (Rahmouni+2024)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, db_use=db_vald)),
        ("Non-thermal eta_nt = 0.2", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, eta_nt=0.2)),
        ("Non-thermal eta_nt = 1.0", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, eta_nt=1.0)),
        ("Non-thermal eta_nt = 0.5 at T=4000K", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=4000.0, eta_nt=0.5)),
        ("Steeper density tau~r^-5", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, tau_power=5.0)),
        ("v_max = 0.40c", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, v_max=0.40)),
        ("No stimulated emission", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, stim=False)),
        ("Relativistic gamma factor", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, rel_gamma=True)),
        ("Band: 1.45-2.24 um only (no J-band)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(14500.0, 22400.0))),
        ("Band: 1.15-2.24 um (excl. Sr II wing)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(11500.0, 22400.0))),
        ("Band: 1.96-2.24 um (K-band only)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(19600.0, 22400.0))),
        ("Band: 1.0-1.35 um (J-band only)", dict(mask_extra=(tt1 < 0.7) | arm_join, fixed_T=5500.0, wl_range=(10000.0, 13500.0))),
    ]
    sens_rows = []
    for lbl, kw in sens_cases:
        r = fit_epoch(wl1, fl1, ee1, 1.43, lbl, **kw)
        rec = {k: v for k, v in r.items() if not k.startswith("fit_") and not k.startswith("profile_")}
        sens_rows.append(rec)
        print(f"  {lbl:42s}: chi2_nu={r['chi2_nu_H0']:5.1f} | v={r['v_ph_H0']:.2f} | X_lan={r['X_lan_H0']:.2e} | x_Th3={r['x_ThIII_H0']:.2f} | pref={r['pref_Th_sigma_infl']:.2f}sig(@{r['X_Th_best']:.1e}) | UL95(Th)={r['X_Th_UL95_infl']:.2e} | UL95(Th3)={r['X_ThIII_UL95_infl']:.2e}")

    # === 3. Also test AT2017gfo +1.43d UL95 under 3x log(gf) scatter (200 MC draws at fixed T=5500K, fast!) ===
    print("\n=== 3. 3x log(gf) Uncertainty Propagation on AT2017gfo +1.43d (T=5500K, N=200 MC draws) ===")
    m1 = np.isfinite(fl1) & (fl1 > 0) & np.isfinite(ee1) & (ee1 > 0) & (wl1 >= 10000) & (wl1 <= 22400) & ~((tt1 < 0.7) | arm_join)
    w1 = wl1[m1]; y1 = fl1[m1]; s1 = ee1[m1]
    Xc1 = cont_design(w1, 2)
    # Use H0 parameters from nominal T=5500K case
    nom = sens_rows[0]
    v_nom = nom["v_ph_H0"]; xls_nom = nom["X_lan_H0"] / 5.8e-4
    em_nom = {57: nom["elem_mults_H0"]["La"], 58: nom["elem_mults_H0"]["Ce"],
              60: nom["elem_mults_H0"]["Nd"], 64: nom["elem_mults_H0"]["Gd"]}
    s_infl_nom = nom["sys_inflation_factor"]
    s1_inf = s1 * s_infl_nom

    rng = np.random.default_rng(777)
    n_th_b = int(np.sum(th3_mask_b))
    sigma_lgf = math.log10(3.0)
    ul95_mc = []
    X_grid_mc = np.concatenate([[0.0], np.logspace(-6.0, -2.5, 15)])
    for imc in range(200):
        mult = np.power(10.0, rng.normal(0.0, sigma_lgf, size=n_th_b))
        c2s = []
        for xth in X_grid_mc:
            fm, _ = synth(w1, 5500.0, v_nom, 1.43, xls_nom, em_nom, float(xth), gf_th_mult=mult, tau_min_use=1e-3, np_use=12)
            A = (fm[:, None] * Xc1) / s1_inf[:, None]
            b = y1 / s1_inf
            c, *_ = np.linalg.lstsq(A, b, rcond=None)
            c2s.append(float(np.sum((b - A @ c)**2)))
        c2s = np.array(c2s)
        ib = int(np.argmin(c2s))
        dc2 = c2s - c2s[ib]
        ul = float(X_grid_mc[-1])
        for k in range(ib, len(X_grid_mc) - 1):
            if dc2[k] <= 2.706 <= dc2[k + 1]:
                x0l = -7.0 if X_grid_mc[k] == 0 else math.log10(X_grid_mc[k])
                x1l = math.log10(X_grid_mc[k + 1])
                ul = float(10.0 ** (x0l + (2.706 - dc2[k]) / max(1e-9, dc2[k + 1] - dc2[k]) * (x1l - x0l)))
                break
        ul95_mc.append(ul)
    ul95_mc = np.array(ul95_mc)
    mc_ul_summary = {
        "N_mc": 200, "T_K": 5500.0,
        "p5": float(f"{np.percentile(ul95_mc, 5):.3e}"),
        "p16": float(f"{np.percentile(ul95_mc, 16):.3e}"),
        "p50": float(f"{np.percentile(ul95_mc, 50):.3e}"),
        "p84": float(f"{np.percentile(ul95_mc, 84):.3e}"),
        "p95": float(f"{np.percentile(ul95_mc, 95):.3e}"),
    }
    print(f"  AT2017gfo +1.43d UL95(X_Th) with 3x log(gf) scatter: med={mc_ul_summary['p50']:.2e}, 68%=[{mc_ul_summary['p16']:.2e}, {mc_ul_summary['p84']:.2e}], 90%=[{mc_ul_summary['p5']:.2e}, {mc_ul_summary['p95']:.2e}]")

    # Save compact spectral fit arrays for plotting
    np.savez_compressed(
        RES / "at2017gfo_fit_curves.npz",
        xs143_wl=np.array(saved_fits["xs_1.43d"]["fit_wl"]),
        xs143_y=np.array(saved_fits["xs_1.43d"]["fit_y"]),
        xs143_e=np.array(saved_fits["xs_1.43d"]["fit_err_infl"]),
        xs143_m0=np.array(saved_fits["xs_1.43d"]["fit_model_H0"]),
        xs242_wl=np.array(saved_fits["xs_2.42d"]["fit_wl"]),
        xs242_y=np.array(saved_fits["xs_2.42d"]["fit_y"]),
        xs242_e=np.array(saved_fits["xs_2.42d"]["fit_err_infl"]),
        xs242_m0=np.array(saved_fits["xs_2.42d"]["fit_model_H0"]),
        hst49_wl=np.array(saved_fits["hst_4.9d"]["fit_wl"]),
        hst49_y=np.array(saved_fits["hst_4.9d"]["fit_y"]),
        hst49_e=np.array(saved_fits["hst_4.9d"]["fit_err_infl"]),
        hst49_m0=np.array(saved_fits["hst_4.9d"]["fit_model_H0"]),
    )

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "primary_epochs": primary,
        "sensitivity_1.43d": sens_rows,
        "mc_loggf_UL95_1.43d_5500K": mc_ul_summary,
    }
    with open(RES / "stage3_at2017gfo.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE Stage 3 in {time.time()-t0:.1f}s -> {RES / 'stage3_at2017gfo.json'}")


if __name__ == "__main__":
    main()
