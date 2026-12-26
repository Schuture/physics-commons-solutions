"""Stage 2: Formal Identifiability, Confusion Matrix, Adversarial GLRT,
Multi-Zone Radial Transfer Check, Non-Thermal Ionization Shift, and
3x log(gf) Monte Carlo Uncertainty Propagation.

Tests whether Th III (plus Ac III and Ra II controls) is uniquely identifiable
against ALL 27 GSI March 2026 calibrated lanthanide ions (La-Yb II-III, minus Pm III)
+ GSI non-xmatch background + Deprince+2025 uncalibrated actinide (Z=91-103) opacity.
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
    AtomicDatabase, ATOMIC_MASS, ELEM_SYMBOL, SYM_TO_Z,
    get_domoto_L_abundances, get_lanthanide_fractions,
    compute_sobolev_spectrum, _sobolev_multizone_flux_numba,
    planck_lambda, DAY_S, MSUN_CGS, C_CGS, KB_CM1_K, HC_EV_A, KB_EV_K, AMU_CGS,
)

RES = Path("submission/PC-013877/results")
RES.mkdir(parents=True, exist_ok=True)


def continuum_poly_design(wl_A, deg=2):
    """Low-order polynomial basis in centered ln(lambda) to marginalize pseudo-continuum."""
    x = np.log(wl_A)
    xc = 2.0 * (x - x.min()) / (x.max() - x.min()) - 1.0
    return np.column_stack([xc ** k for k in range(deg + 1)])


def project_out_continuum(y, wl_A, deg=2, weights=None):
    """Fit and divide/subtract multiplicative/additive smooth continuum (for linear template cosine similarity)."""
    X = continuum_poly_design(wl_A, deg=deg)
    if weights is None:
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    else:
        w = np.sqrt(weights)
        coef, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
    return y - X @ coef


def cos_sim(a, b):
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na < 1e-12 or nb < 1e-12:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def main():
    t0 = time.time()
    db = AtomicDatabase()
    X_L = get_domoto_L_abundances()
    X_L[58] = 4.2e-5  # exact Domoto Table 1

    # Wavelength grids (R ~ 200-500 equivalent for broad kilonova lines v ~ 0.1c -> dwl/wl ~ 0.005-0.01)
    # 50 A spacing in 1.0-2.5 um + 100 A spacing in 2.5-5.0 um (551 points, resolves dv = 1500 km/s << 30,000 km/s!)
    wl_full = np.concatenate([np.arange(10000.0, 25000.0, 50.0), np.arange(25000.0, 50001.0, 100.0)])
    # Also check optical-to-NIR for Ac III and Ra II (0.3-1.2 um)
    wl_opt = np.arange(3000.0, 12001.0, 25.0)

    # Windows
    W_18 = (wl_full >= 15000.0) & (wl_full <= 22000.0)
    W_JHK = (wl_full >= 10000.0) & (wl_full <= 24500.0)
    W_JHK_NOTEL = W_JHK & ~(((wl_full >= 13400.0) & (wl_full <= 14500.0)) | ((wl_full >= 17900.0) & (wl_full <= 19600.0)))
    W_JWST = (wl_full >= 10000.0) & (wl_full <= 50000.0)
    # Split JWST into "non-1.8um" check to test the MULTI-LINE PATTERN independently of the 1.8 um feature!
    W_JWST_NO18 = W_JWST & ~((wl_full >= 15000.0) & (wl_full <= 22000.0))

    windows = {
        "1.5-2.2um": W_18,
        "1.0-2.45um_JHK": W_JHK,
        "1.0-2.45um_ground_tellmask": W_JHK_NOTEL,
        "1.0-5.0um_JWST": W_JWST,
        "JWST_excl_1.5-2.2um": W_JWST_NO18,
    }

    # === 1. Single-Ion Confusion Matrix (cosine similarity in continuum-subtracted 1 - F/F_c space) ===
    print("=== 1. Single-Ion Confusion Matrix: Th III vs ALL 27 Calibrated Lanthanides (floating T, v_ph) ===")
    # Reference Th III template at T=6000K, v_ph=0.13c, rho=1e-14, t=1.5d, X_Th=1e-5
    tau_ref = db.compute_line_tau(6000.0, 1e-14, 1.5, X_L, stimulated=True)
    m_th3 = db.line_ion == db.ion_idx_map["Th III"]
    f_th_ref, _ = compute_sobolev_spectrum(wl_full, db.line_wl[m_th3], tau_ref[m_th3], v_ph=0.13, v_max=0.30, tau_min=1e-4, n_p_in=32, n_p_out=32)
    y_th_ref = 1.0 - f_th_ref

    # For each competing ion, maximize positive cosine similarity over T in [4000, 4500, 5000, 6000, 7000] and v_ph in [0.08, 0.11, 0.13, 0.16, 0.20, 0.25]
    T_scan = [4000.0, 4500.0, 5000.0, 6000.0, 7000.0]
    v_scan = [0.08, 0.11, 0.13, 0.16, 0.20, 0.25]
    taus_T = {T: db.compute_line_tau(T, 1e-14, 1.5, X_L, stimulated=True) for T in T_scan}

    conf_rows = []
    for i, lbl in enumerate(db.all_ions):
        if lbl == "Th III":
            continue
        mi = db.line_ion == i
        if not np.any(mi):
            continue
        best = {wn: {"cos": -1.0, "T": 0, "v": 0, "ion_dip": 0.0} for wn in windows}
        for T in T_scan:
            tau_i = taus_T[T][mi]
            if np.max(tau_i) < 0.005:
                continue
            wl_i = db.line_wl[mi]
            for v in v_scan:
                fi, _ = compute_sobolev_spectrum(wl_full, wl_i, tau_i, v_ph=v, v_max=max(0.30, v + 0.12), tau_min=1e-4, n_p_in=24, n_p_out=24)
                yi = 1.0 - fi
                for wn, wm in windows.items():
                    dip_w = float(np.max(np.abs(yi[wm])))
                    if dip_w < 0.002:
                        continue
                    c_val = cos_sim(project_out_continuum(y_th_ref[wm], wl_full[wm], deg=2),
                                    project_out_continuum(yi[wm], wl_full[wm], deg=2))
                    if c_val > best[wn]["cos"]:
                        best[wn] = {"cos": round(c_val, 4), "T": T, "v": v, "ion_dip": round(dip_w, 4)}
        # Replace sentinel -1.0 with 0.0 when no active line existed in window
        for wn in windows:
            if best[wn]["cos"] <= -0.999 and best[wn]["ion_dip"] == 0.0:
                best[wn]["cos"] = 0.0
        if max(best[wn]["ion_dip"] for wn in windows) >= 0.005 or lbl in ("La III", "Ce III", "Gd III", "Nd II", "Ce II", "Nd III", "Pr III", "Pr II", "Ac III", "Ra II"):
            conf_rows.append({"ion": lbl, "best": best})

    conf_rows.sort(key=lambda r: -r["best"]["1.5-2.2um"]["cos"])
    print(f"  {'Ion':7s} | {'1.5-2.2um (T,v,dip)':>24s} | {'JHK (no tell)':>18s} | {'JWST 1-5um':>18s} | {'JWST excl 1.8':>14s}")
    for r in conf_rows[:18]:
        b18 = r["best"]["1.5-2.2um"]
        bj = r["best"]["1.0-2.45um_ground_tellmask"]
        bw = r["best"]["1.0-5.0um_JWST"]
        bn = r["best"]["JWST_excl_1.5-2.2um"]
        print(f"  {r['ion']:7s} | {b18['cos']:+.3f} ({b18['T']:.0f},{b18['v']:.2f},{b18['ion_dip']:.2f}) | {bj['cos']:+.3f} ({bj['ion_dip']:.3f})     | {bw['cos']:+.3f} ({bw['ion_dip']:.3f})     | {bn['cos']:+.3f} ({bn['ion_dip']:.3f})")

    # Also test optical Ac III & Ra II confusion vs 27 lanthanides!
    print("\n  Ac III & Ra II Optical/NIR Controls (0.3-1.2 um, L model, T=6000K/4500K, v_ph=0.13c):")
    ctrl_results = {}
    for sp, T_c, wlo, whi in [("Ac III", 5500.0, 3000.0, 5500.0), ("Ra II", 4000.0, 3500.0, 11000.0)]:
        tau_c = db.compute_line_tau(T_c, 1e-14, 1.5, X_L, stimulated=True)
        m_sp = db.line_ion == db.ion_idx_map[sp]
        m_g27 = db.line_ion < 27
        f_sp, _ = compute_sobolev_spectrum(wl_opt, db.line_wl[m_sp], tau_c[m_sp], v_ph=0.13, v_max=0.30, tau_min=1e-5, n_p_in=32, n_p_out=32)
        f_bg, _ = compute_sobolev_spectrum(wl_opt, db.line_wl[m_g27], tau_c[m_g27], v_ph=0.13, v_max=0.30, tau_min=1e-4, n_p_in=32, n_p_out=32)
        f_both, _ = compute_sobolev_spectrum(wl_opt, db.line_wl, np.where(m_g27 | m_sp, tau_c, 0.0), v_ph=0.13, v_max=0.30, tau_min=1e-5, n_p_in=32, n_p_out=32)
        mw = (wl_opt >= wlo) & (wl_opt <= whi)
        ctrl_results[sp] = {
            "T_K": T_c, "window_A": [wlo, whi],
            "isolated_max_dip": round(float(1.0 - f_sp[mw].min()), 5),
            "lan_bg_min_F": round(float(f_bg[mw].min()), 5),
            "lan_bg_med_F": round(float(np.median(f_bg[mw])), 5),
            "max_dF_when_embedded_in_GSI27": round(float(np.max(np.abs(f_both[mw] - f_bg[mw]))), 5),
        }
        print(f"    {sp:6s} (T={T_c:.0f}K, {wlo:.0f}-{whi:.0f}A): isolated_dip={ctrl_results[sp]['isolated_max_dip']:.4f}, GSI27_med_F={ctrl_results[sp]['lan_bg_med_F']:.3f}, embedded_max|dF|={ctrl_results[sp]['max_dF_when_embedded_in_GSI27']:.4f}")

    # === 2. Adversarial Composite Lanthanide-Mixture GLRT ===
    # Key question: given an observed spectrum with (Th III + L-model GSI27 lanthanides) at noise sigma = 1/SNR per bin
    # (note: fiducial R~100-200 bin => 50 A at 1.5-2.5 um, 100 A at 2.5-5 um),
    # how small is the residual chi2 AFTER allowing H0 (NO Th III!) to float:
    #   - T_ph in [3800, 8000] K
    #   - v_ph in [0.06, 0.25] c
    #   - global X_lan scale factor s_lan in [0.05, 20]
    #   - INDIVIDUAL element scaling factors for the top confusing lanthanides: La, Ce, Pr, Nd, Sm, Gd, Dy, Yb!
    #   - multiplicative continuum polynomial of degree 2 in ln(lambda)
    #   - non-thermal ionization parameter eta_nt in [0, 3.0]!
    print("\n=== 2. Adversarial Composite Lanthanide-Mixture GLRT (H1: GSI27+Th III vs H0: free GSI27 only) ===")
    # Preselect fast subset: keep ALL lines with max tau > 1e-4 at any T in [3500, 8000], rho=1e-14
    tau_env = np.zeros(len(db.line_wl))
    for T_e in [3800, 4500, 5500, 7000]:
        tau_env = np.maximum(tau_env, db.compute_line_tau(T_e, 1e-14, 1.5, X_L, stimulated=True))
    m_keep_base = (db.line_wl >= 7000.0) & (db.line_wl <= 65000.0) & ((tau_env >= 1e-4) | (db.line_ion == db.ion_idx_map["Th III"]))
    idx_base = np.where(m_keep_base)[0]
    wl_b = np.ascontiguousarray(db.line_wl[idx_base])
    ion_b = np.ascontiguousarray(db.line_ion[idx_base])
    elo_b = np.ascontiguousarray(db.line_elo[idx_base])
    gf_b = np.ascontiguousarray(db.line_gf[idx_base])
    print(f"  Active line subset for GLRT optimization: {len(idx_base)} lines (covers all tau>=1e-4 in 3800-7000K + all Th III)")

    free_elems = [57, 58, 59, 60, 62, 64, 66, 70]  # La, Ce, Pr, Nd, Sm, Gd, Dy, Yb (free individually!)

    def synth_model(wl_grid, T_K, v_ph, X_lan_scale, elem_mults, X_Th, eta_nt=0.0, rho=1e-14, t_d=1.5, gf_th_mult=None, n_p=32, v_max=0.30, stim=True):
        X = dict(X_L)
        for Z in range(57, 71):
            X[Z] = X_L[Z] * X_lan_scale * elem_mults.get(Z, 1.0)
        X[90] = X_Th
        x_ion, _ = db.solve_saha(T_K, rho, X, eta_nt=eta_nt)
        t_s = t_d * DAY_S
        pref = np.zeros(len(db.all_ions))
        for ii, lbl in enumerate(db.all_ions):
            Z = int(db.all_Z[ii])
            ch = int(db.all_charge[ii])
            xv = X.get(Z, 0.0)
            if xv > 0 and Z in x_ion:
                nij = (rho * xv / (ATOMIC_MASS[Z] * AMU_CGS)) * x_ion[Z][ch]
                pref[ii] = 2.6540088e-10 * t_s * nij / db.get_Z_pf(Z, ch, T_K)
        tau = pref[ion_b] * wl_b * gf_b * np.exp(-elo_b / (KB_CM1_K * T_K))
        if stim:
            tau *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_b * KB_EV_K * T_K), 700.0)))
        if gf_th_mult is not None:
            mth = ion_b == db.ion_idx_map["Th III"]
            tau[mth] *= gf_th_mult
        f, _ = compute_sobolev_spectrum(wl_grid, wl_b, tau, v_ph=v_ph, v_max=max(v_max, v_ph + 0.10), tau_min=1e-4, n_p_in=n_p, n_p_out=n_p)
        return f

    def fit_null_H0(y_obs, wm, sigma_frac, allow_free_elems=True, allow_nt=False, deg_cont=2, n_p=24, init_T=6000.0, init_p_solar=None):
        """Minimize chi2 of H0 (X_Th = 0) with continuum + (T, v_ph, X_lan, optional individual lanthanides & eta_nt).
        When allow_free_elems=True, strictly warm-starts from init_p_solar so chi2_free <= chi2_solar is guaranteed!
        """
        wl_w = np.ascontiguousarray(wl_full[wm])
        y_w = y_obs[wm]
        sig_w = np.maximum(1e-6, sigma_frac * y_w)
        X_c = continuum_poly_design(wl_w, deg=deg_cont)
        b_vec = y_w / sig_w
        # Pre-slice base lines relevant to this wavelength window (huge speedup!)
        w_lo_s = wl_w[0] / 1.40
        w_hi_s = wl_w[-1] / 0.60
        ms = (wl_b >= w_lo_s) & (wl_b <= w_hi_s)
        wl_s = np.ascontiguousarray(wl_b[ms])
        ion_s = ion_b[ms]
        elo_s = elo_b[ms]
        gf_s = gf_b[ms]
        th3_i = db.ion_idx_map["Th III"]

        def _fast_model(T_k, vp, xls, em, ent=0.0, np_use=n_p, tmin=1e-3):
            X = dict(X_L)
            for Z in range(57, 71):
                X[Z] = X_L[Z] * xls * em.get(Z, 1.0)
            X[90] = 0.0
            xi, _ = db.solve_saha(T_k, 1e-14, X, eta_nt=ent)
            t_s = 1.5 * DAY_S
            pref = np.zeros(len(db.all_ions))
            for ii in range(len(db.all_ions)):
                if ii == th3_i:
                    continue
                Z = int(db.all_Z[ii]); ch = int(db.all_charge[ii])
                xv = X.get(Z, 0.0)
                if xv > 0 and Z in xi:
                    pref[ii] = 2.6540088e-10 * t_s * (1e-14 * xv / (ATOMIC_MASS[Z] * AMU_CGS)) * xi[Z][ch] / db.get_Z_pf(Z, ch, T_k)
            tau = pref[ion_s] * wl_s * gf_s * np.exp(-elo_s / (KB_CM1_K * T_k))
            tau *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_s * KB_EV_K * T_k), 700.0)))
            fm, _ = compute_sobolev_spectrum(wl_w, wl_s, tau, v_ph=vp, v_max=max(0.30, vp + 0.10), tau_min=tmin, n_p_in=np_use, n_p_out=np_use)
            return fm

        def _chi2_with_cont(f_mod):
            A = (f_mod[:, None] * X_c) / sig_w[:, None]
            coef, *_ = np.linalg.lstsq(A, b_vec, rcond=None)
            res = b_vec - A @ coef
            return float(np.dot(res, res))

        if init_p_solar is None:
            best_c2 = 1e30
            best_p = (init_T, 0.13, 0.0)
            for T_g in [3800.0, 4400.0, 5000.0, 5800.0, 6800.0]:
                for v_g in [0.09, 0.13, 0.18]:
                    for ls in [-0.5, 0.0, 0.5]:
                        fm = _fast_model(T_g, v_g, 10.0**ls, {}, 0.0, np_use=12, tmin=2e-3)
                        c2 = _chi2_with_cont(fm)
                        if c2 < best_c2:
                            best_c2 = c2
                            best_p = (T_g, v_g, ls)
        else:
            best_p = init_p_solar
            best_c2 = _chi2_with_cont(_fast_model(best_p[0], best_p[1], 10.0**best_p[2], {}, 0.0, np_use=16, tmin=1e-3))

        x0 = [best_p[0] / 1000.0, best_p[1], best_p[2]]
        if allow_free_elems:
            x0 += [0.0] * len(free_elems)
        if allow_nt:
            x0 += [-3.0]

        def obj(p, np_use=16, tmin=1e-3):
            T_k = p[0] * 1000.0
            vp = p[1]
            if T_k < 3500 or T_k > 8500 or vp < 0.06 or vp > 0.25 or abs(p[2]) > 2.0:
                return 1e12
            xls = 10.0 ** p[2]
            idx = 3
            em = {}
            if allow_free_elems:
                for Z in free_elems:
                    if abs(p[idx]) > 2.0:
                        return 1e12
                    em[Z] = 10.0 ** p[idx]
                    idx += 1
            ent = 0.0
            if allow_nt:
                if p[idx] < -4.0 or p[idx] > 0.7:
                    return 1e12
                ent = 0.0 if p[idx] <= -3.9 else (10.0 ** p[idx])
            return _chi2_with_cont(_fast_model(T_k, vp, xls, em, ent, np_use=np_use, tmin=tmin))

        c2_start = obj(x0, np_use=16, tmin=1e-3)
        p_cur = np.array(x0, dtype=np.float64)
        c2_cur = c2_start
        if allow_free_elems:
            for sweep in range(2):
                for j in range(len(p_cur)):
                    step = 0.4 if j >= 3 else (0.3 if j == 0 else (0.02 if j == 1 else 0.25))
                    if sweep == 1:
                        step *= 0.4
                    for sgn in (1.0, -1.0):
                        cand = p_cur.copy()
                        cand[j] += sgn * step
                        c_val = obj(cand, np_use=16, tmin=1e-3)
                        if c_val < c2_cur:
                            p_cur = cand
                            c2_cur = c_val
        res = minimize(lambda p: obj(p, np_use=16, tmin=1e-3), p_cur, method="Nelder-Mead",
                       options={"maxiter": 110 if allow_free_elems else 65, "xatol": 0.025, "fatol": 0.4})
        if res.fun < c2_cur:
            p_best = res.x
        else:
            p_best = p_cur
        # Re-evaluate final optimum at high accuracy (n_p=32, tau_min=1e-4) and ensure <= x0 high-acc chi2!
        c2_hi_best = obj(p_best, np_use=32, tmin=1e-4)
        c2_hi_start = obj(x0, np_use=32, tmin=1e-4)
        if c2_hi_start < c2_hi_best:
            p_best = np.array(x0)
            c2_best = c2_hi_start
        else:
            c2_best = c2_hi_best

        out_p = {"T_K": float(p_best[0]*1000), "v_ph": float(p_best[1]), "log10_Xlan_scale": float(p_best[2])}
        if allow_free_elems:
            out_p["elem_log10_mults"] = {ELEM_SYMBOL[Z]: round(float(p_best[3+k]), 3) for k, Z in enumerate(free_elems)}
        if allow_nt:
            out_p["eta_nt"] = round(float(0.0 if p_best[-1] <= -3.9 else 10.0**p_best[-1]), 4)
        return c2_best, out_p

    # Run adversarial GLRT for fiducial L-model injection at T=6000K, v_ph=0.13c, X_Th = 1e-5 (solar-like) and 3e-5 (actinide-boost)
    # Using fiducial per-bin noise sigma = 2% (SNR=50 per 50-100 A bin, typical JWST NIRSpec/high-SNR X-Shooter!)
    glrt_results = []
    for (T_tr, X_lan_sc, X_Th_tr, snr_bin) in [
        (6000.0, 1.0, 1.0e-5, 50.0),
        (6000.0, 1.0, 3.0e-5, 50.0),
        (7000.0, 1.0, 1.0e-5, 50.0),
        (5000.0, 1.0, 1.0e-5, 50.0),
        (6000.0, 0.33, 1.0e-5, 50.0),
        (6000.0, 3.0, 3.0e-5, 50.0),
    ]:
        # Noiseless Asimov dataset (exact expected GLRT = Delta chi^2!)
        y_true = synth_model(wl_full, T_tr, 0.13, X_lan_sc, {}, X_Th_tr, n_p=48)
        row = {"T_true_K": T_tr, "X_lan": round(5.8e-4 * X_lan_sc, 6), "X_Th": X_Th_tr, "SNR_per_bin": snr_bin, "windows": {}}
        print(f"\n  Injection: T={T_tr:.0f}K, X_lan={5.8e-4*X_lan_sc:.1e}, X_Th={X_Th_tr:.1e} (SNR={snr_bin:.0f}/bin, Asimov sqrt(Dchi2) in sigma):")
        for wn in ["1.5-2.2um", "1.0-2.45um_ground_tellmask", "1.0-5.0um_JWST", "JWST_excl_1.5-2.2um"]:
            wm = windows[wn]
            c2_null_fix, p_fix = fit_null_H0(y_true, wm, 1.0 / snr_bin, allow_free_elems=False, allow_nt=False, n_p=24, init_T=T_tr)
            p_warm = (p_fix["T_K"], p_fix["v_ph"], p_fix["log10_Xlan_scale"])
            c2_null_free, p_free = fit_null_H0(y_true, wm, 1.0 / snr_bin, allow_free_elems=True, allow_nt=True, n_p=24, init_p_solar=p_warm)
            assert c2_null_free <= c2_null_fix + 1e-6, f"Nesting violated: {c2_null_free} > {c2_null_fix}"
            row["windows"][wn] = {
                "dchi2_solar_float": round(c2_null_fix, 2),
                "sigma_solar_float": round(math.sqrt(max(0.0, c2_null_fix)), 2),
                "dchi2_free_elems_nt": round(c2_null_free, 2),
                "sigma_free_elems_nt": round(math.sqrt(max(0.0, c2_null_free)), 2),
                "null_free_params": p_free,
            }
            print(f"    {wn:28s}: solar-float={math.sqrt(max(0,c2_null_fix)):5.1f} sig | FREE 8-elem+nt={math.sqrt(max(0,c2_null_free)):5.1f} sig (T0={p_free['T_K']:.0f}, v0={p_free['v_ph']:.2f}, nt={p_free.get('eta_nt',0):.2f})")
        glrt_results.append(row)

    # === 3. False-Positive Check: Can Non-Solar Lanthanide Mixtures Mimic Th III (X_Th=0 true)? ===
    print("\n=== 3. False-Positive Test: Non-Solar Lanthanide Mixtures (TRUE X_Th = 0) Fitted by Solar Lan + Th III ===")
    fp_cases = [
        ("Ce-rich 5x (T=6000K)", 6000.0, {58: 5.0}),
        ("Gd-rich 10x (T=6000K)", 6000.0, {64: 10.0}),
        ("La-rich 5x (T=6000K)", 6000.0, {57: 5.0}),
        ("Nd-rich 10x (T=4200K)", 4200.0, {60: 10.0}),
        ("Ce+Nd-rich 5x (T=4200K)", 4200.0, {58: 5.0, 60: 5.0}),
        ("Pr-rich 10x (T=4500K)", 4500.0, {59: 10.0}),
        ("Dy-rich 30x (T=4000K)", 4000.0, {66: 30.0}),
        ("Dy-rich 10x (T=4500K)", 4500.0, {66: 10.0}),
        ("Pure solar L (T=4000K)", 4000.0, {}),
        ("Pure solar L (T=6000K)", 6000.0, {}),
    ]
    fp_results = []
    for name, T_c, em_c in fp_cases:
        y_fp = synth_model(wl_full, T_c, 0.13, 1.0, em_c, 0.0, n_p=32)
        res_fp = {"case": name, "T_K": T_c}
        for wn in ["1.5-2.2um", "1.0-2.45um_ground_tellmask", "1.0-5.0um_JWST"]:
            wm = windows[wn]
            wl_w = wl_full[wm]
            y_w = y_fp[wm]
            sig_w = 0.02 * y_w  # SNR=50
            X_c = continuum_poly_design(wl_w, deg=2)
            def _c2(fm):
                A = (fm[:, None] * X_c) / sig_w[:, None]
                b = y_w / sig_w
                coef, *_ = np.linalg.lstsq(A, b, rcond=None)
                return float(np.sum((b - A @ coef)**2))
            # Fit solar-lan + floating (T, v_ph, X_lan) WITH X_Th=0 vs WITH free X_Th in [0, 3e-4]
            c2_no_th, _ = fit_null_H0(y_fp, wm, 0.02, allow_free_elems=False, allow_nt=False, n_p=20, init_T=T_c)
            best_th_c2 = c2_no_th
            best_Xth = 0.0
            for lxt in [-6.0, -5.5, -5.0, -4.7, -4.4, -4.0, -3.7]:
                fm = synth_model(wl_w, T_c, 0.13, 1.0, {}, 10.0**lxt, n_p=20)
                c2_t = _c2(fm)
                if c2_t < best_th_c2:
                    best_th_c2 = c2_t
                    best_Xth = 10.0**lxt
            res_fp[wn] = {
                "dchi2_fake_Th": round(c2_no_th - best_th_c2, 2),
                "fake_sigma": round(math.sqrt(max(0.0, c2_no_th - best_th_c2)), 2),
                "best_fake_X_Th": best_Xth,
                "chi2_no_Th": round(c2_no_th, 1),
                "chi2_with_Th": round(best_th_c2, 1),
            }
        fp_results.append(res_fp)
        print(f"  {name:24s}: fake Th sigma [1.8um]={res_fp['1.5-2.2um']['fake_sigma']:4.1f} (X={res_fp['1.5-2.2um']['best_fake_X_Th']:.1e}) | [JHK]={res_fp['1.0-2.45um_ground_tellmask']['fake_sigma']:4.1f} | [JWST]={res_fp['1.0-5.0um_JWST']['fake_sigma']:4.1f} (chi2_0={res_fp['1.0-5.0um_JWST']['chi2_no_Th']:.0f})")

    # === 4. Non-Thermal Ionization Shift (Brethauer+2025/2026) ===
    print("\n=== 4. Non-Thermal Ionization Shift (eta_nt sweep at T=3500-7000K, rho=1e-14, t=1.5d) ===")
    nt_rows = []
    for T_nt in [3500.0, 4000.0, 4500.0, 5000.0, 6000.0, 7000.0]:
        for eta in [0.0, 0.05, 0.2, 0.5, 1.0, 3.0]:
            xi, ne = db.solve_saha(T_nt, 1e-14, X_L, eta_nt=eta)
            tau_nt = db.compute_line_tau(T_nt, 1e-14, 1.5, X_L, x_ion=xi, stimulated=True)
            m_g27 = db.line_ion < 27
            m_th3 = db.line_ion == db.ion_idx_map["Th III"]
            f_bg, _ = compute_sobolev_spectrum(wl_full, db.line_wl[m_g27], tau_nt[m_g27], v_ph=0.13, v_max=0.30, n_p_in=24, n_p_out=24)
            f_all, _ = compute_sobolev_spectrum(wl_full, db.line_wl, np.where(m_g27 | m_th3, tau_nt, 0.0), v_ph=0.13, v_max=0.30, n_p_in=24, n_p_out=24)
            df18 = float(np.max(np.abs(f_all[W_18] - f_bg[W_18])))
            dfjw = float(np.max(np.abs(f_all[W_JWST] - f_bg[W_JWST])))
            nt_rows.append({
                "T_K": T_nt, "eta_nt": eta,
                "Th_II": round(float(xi[90][1]), 3), "Th_III": round(float(xi[90][2]), 3), "Th_IV": round(float(xi[90][3]), 3),
                "Ce_II": round(float(xi[58][1]), 3), "Ce_III": round(float(xi[58][2]), 3), "Ce_IV": round(float(xi[58][3]), 3),
                "Nd_II": round(float(xi[60][1]), 3), "Nd_III": round(float(xi[60][2]), 3),
                "max_dF_Th_1.8um": round(df18, 4), "max_dF_Th_JWST": round(dfjw, 4),
            })
            if eta in (0.0, 0.2, 1.0, 3.0) and T_nt in (3500, 4000, 5000, 6000, 7000):
                r = nt_rows[-1]
                print(f"  T={T_nt:.0f}K eta={eta:4.2f}: Th(II/III/IV)={r['Th_II']:.2f}/{r['Th_III']:.2f}/{r['Th_IV']:.2f} | CeIII={r['Ce_III']:.2f} NdII={r['Nd_II']:.2f} | dF_Th(1.8)={df18:.3f} dF_Th(JWST)={dfjw:.3f}")

    # === 5. Multi-Zone Radial Density/Temperature Check (16 zones vs 1-shell!) ===
    # Mimics Domoto+2024 Fig. 8 L model at t=1.5d (T drops from 7500K at v=0.10c to 3800K at v=0.30c, rho propto r^-3, M_ej=0.03 Msun!)
    print("\n=== 5. Multi-Zone Radial Structure Check (rho~r^-3, M_ej=0.03 Msun, T(v) dropping outward) ===")
    mz_rows = []
    v_ph_mz = 0.11
    v_max_mz = 0.30
    # Compute exact rho0 for M_ej = int_{v_min}^{v_max} 4 pi r^2 rho dr, rho = rho0 (v/v_min)^-3
    # M_ej = 4 pi (c t)^3 rho0 v_min^3 ln(v_max / v_min)
    v_min_ej = 0.05
    t_d = 1.5
    rho_min = (0.03 * MSUN_CGS) / (4.0 * math.pi * (C_CGS * t_d * DAY_S)**3 * v_min_ej**3 * math.log(v_max_mz / v_min_ej))
    print(f"  Exact L-model density at v=0.13c, t=1.5d: rho = {rho_min * (0.13/v_min_ej)**(-3):.3e} g/cm^3 (vs fiducial 1.0e-14 g/cm^3)")
    for n_z in [1, 4, 8, 16, 32]:
        r_edges = np.linspace(v_ph_mz, v_max_mz, n_z + 1)
        r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
        # T profile matching Domoto+2024 Fig. 8 at t=1.5d: T(0.11)=7200K -> T(0.30)=3800K
        T_mid = 7200.0 * (r_mid / v_ph_mz) ** (-0.638)
        rho_mid = rho_min * (r_mid / v_min_ej) ** (-3.0)
        tau_z_bg = np.zeros((len(idx_base), n_z), dtype=np.float64)
        tau_z_all = np.zeros((len(idx_base), n_z), dtype=np.float64)
        src_z = np.zeros((len(idx_base), n_z), dtype=np.float64)
        B_ph = planck_lambda(wl_b, 7200.0)
        m_th_b = ion_b == db.ion_idx_map["Th III"]
        for iz in range(n_z):
            xi, _ = db.solve_saha(float(T_mid[iz]), float(rho_mid[iz]), X_L)
            t_s = t_d * DAY_S
            pref = np.zeros(len(db.all_ions))
            for ii in range(len(db.all_ions)):
                Z = int(db.all_Z[ii]); ch = int(db.all_charge[ii])
                xv = X_L.get(Z, 0.0)
                if xv > 0 and Z in xi:
                    nij = (rho_mid[iz] * xv / (ATOMIC_MASS[Z] * AMU_CGS)) * xi[Z][ch]
                    pref[ii] = 2.6540088e-10 * t_s * nij / db.get_Z_pf(Z, ch, float(T_mid[iz]))
            tau_iz = pref[ion_b] * wl_b * gf_b * np.exp(-elo_b / (KB_CM1_K * T_mid[iz]))
            tau_iz *= (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_b * KB_EV_K * T_mid[iz]), 700.0)))
            tau_z_all[:, iz] = tau_iz
            tau_z_bg[:, iz] = np.where(m_th_b, 0.0, tau_iz)
            ratio = v_ph_mz / r_mid[iz]
            W = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - ratio * ratio)))
            src_z[:, iz] = W  # pure scattering source function relative to B(T_ph)
        # Keep only lines with max_z tau >= 1e-4
        m_act = np.max(tau_z_all, axis=1) >= 1e-4
        cont_z = np.zeros((len(wl_full), 32), dtype=np.float64)
        f_bg = _sobolev_multizone_flux_numba(wl_full, wl_b[m_act], tau_z_bg[m_act], src_z[m_act], r_edges, 32, 32, cont_z)
        f_all = _sobolev_multizone_flux_numba(wl_full, wl_b[m_act], tau_z_all[m_act], src_z[m_act], r_edges, 32, 32, cont_z)
        # Check Th III feature amplitude and cool-shell Nd II / Ce II overlay!
        df18 = float(np.max(np.abs(f_all[W_18] - f_bg[W_18])))
        dfjw = float(np.max(np.abs(f_all[W_JWST] - f_bg[W_JWST])))
        wpk = float(wl_full[W_18][np.argmin(f_all[W_18] - f_bg[W_18])])
        mz_rows.append({"n_zones": n_z, "max_dF_Th_1.8um": round(df18, 4), "max_dF_Th_JWST": round(dfjw, 4),
                        "wl_dip_A": round(wpk, 0), "min_F_bg_1.8": round(float(f_bg[W_18].min()), 4),
                        "f_all_sample_18000": round(float(np.interp(18000.0, wl_full, f_all)), 5)})
        print(f"  n_zones={n_z:2d}: max|dF_Th|(1.8um)={df18:.4f} (@{wpk:.0f} A), max|dF_Th|(JWST)={dfjw:.4f}, min_F_bg(1.8)={f_bg[W_18].min():.4f}, F(18000)={mz_rows[-1]['f_all_sample_18000']:.5f}")

    # === 6. 3x log(gf) Scatter Monte Carlo Propagation + Convergence Check ===
    print("\n=== 6. 3x log(gf) Scatter Monte Carlo on Th III Detection Significance (T=6000K, X_lan=5.8e-4, SNR=50/bin) ===")
    sigma_lgf = math.log10(3.0)  # 0.4771 dex (Domoto+2024 Sec. II.1 & Fig. 1)
    m_th_b = ion_b == db.ion_idx_map["Th III"]
    n_th = int(np.sum(m_th_b))
    f_bg_6 = synth_model(wl_full, 6000.0, 0.13, 1.0, {}, 0.0, n_p=32)

    mc_gf_conv = []
    # Run 1000 MC realizations once, measure convergence at N=100, 250, 500, 1000!
    rng = np.random.default_rng(2026)
    N_MC = 1000
    dchi2_18 = np.zeros(N_MC)
    dchi2_jhk = np.zeros(N_MC)
    dchi2_jwst = np.zeros(N_MC)
    dchi2_no18 = np.zeros(N_MC)
    max_df_18 = np.zeros(N_MC)
    wl_dip_mc = np.zeros(N_MC)

    # Precompute baseline tau at T=6000K, rho=1e-14, t=1.5d, X_Th=1e-5
    xi6, _ = db.solve_saha(6000.0, 1e-14, X_L)
    pref6 = np.zeros(len(db.all_ions))
    for ii in range(len(db.all_ions)):
        Z = int(db.all_Z[ii]); ch = int(db.all_charge[ii])
        if Z in xi6 and X_L.get(Z, 0.0) > 0:
            pref6[ii] = 2.6540088e-10 * (1.5 * DAY_S) * (1e-14 * X_L[Z] / (ATOMIC_MASS[Z] * AMU_CGS)) * xi6[Z][ch] / db.get_Z_pf(Z, ch, 6000.0)
    tau6_base = pref6[ion_b] * wl_b * gf_b * np.exp(-elo_b / (KB_CM1_K * 6000.0)) * (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_b * KB_EV_K * 6000.0), 700.0)))
    X_cont_18 = continuum_poly_design(wl_full[W_18], 2)
    X_cont_jhk = continuum_poly_design(wl_full[W_JHK_NOTEL], 2)
    X_cont_jw = continuum_poly_design(wl_full[W_JWST], 2)
    X_cont_n18 = continuum_poly_design(wl_full[W_JWST_NO18], 2)

    def _cont_resid_dchi2(f_all, f_bg, wm, Xc, snr=50.0):
        y = f_all[wm]
        sig = y / snr
        A = (f_bg[wm, None] * Xc) / sig[:, None]
        b = y / sig
        c, *_ = np.linalg.lstsq(A, b, rcond=None)
        return float(np.sum((b - A @ c)**2))

    # Note: fast fixed-(T,v,X_lan) continuum-marginalized dchi2 across 1000 MC draws (exact relative spread due to 3x log gf!)
    for imc in range(N_MC):
        mult = np.power(10.0, rng.normal(0.0, sigma_lgf, size=n_th))
        tau_m = tau6_base.copy()
        tau_m[m_th_b] *= mult
        fm, _ = compute_sobolev_spectrum(wl_full, wl_b, tau_m, v_ph=0.13, v_max=0.30, tau_min=5e-4, n_p_in=16, n_p_out=16)
        dchi2_18[imc] = _cont_resid_dchi2(fm, f_bg_6, W_18, X_cont_18)
        dchi2_jhk[imc] = _cont_resid_dchi2(fm, f_bg_6, W_JHK_NOTEL, X_cont_jhk)
        dchi2_jwst[imc] = _cont_resid_dchi2(fm, f_bg_6, W_JWST, X_cont_jw)
        dchi2_no18[imc] = _cont_resid_dchi2(fm, f_bg_6, W_JWST_NO18, X_cont_n18)
        max_df_18[imc] = float(np.max(np.abs(fm[W_18] - f_bg_6[W_18])))
        wl_dip_mc[imc] = float(wl_full[W_18][np.argmin(fm[W_18] - f_bg_6[W_18])])

    for N_sub in [100, 250, 500, 1000]:
        s18 = np.sqrt(dchi2_18[:N_sub])
        sjw = np.sqrt(dchi2_jwst[:N_sub])
        mc_gf_conv.append({
            "N_mc": N_sub,
            "med_sig_1.8": round(float(np.median(s18)), 2),
            "p16_sig_1.8": round(float(np.percentile(s18, 16)), 2),
            "p84_sig_1.8": round(float(np.percentile(s18, 84)), 2),
            "med_sig_JWST": round(float(np.median(sjw)), 2),
            "p16_sig_JWST": round(float(np.percentile(sjw, 16)), 2),
            "p84_sig_JWST": round(float(np.percentile(sjw, 84)), 2),
        })
        print(f"  N_mc={N_sub:4d}: sig(1.8um)={mc_gf_conv[-1]['med_sig_1.8']:.1f} [{mc_gf_conv[-1]['p16_sig_1.8']:.1f}, {mc_gf_conv[-1]['p84_sig_1.8']:.1f}] | sig(JWST)={mc_gf_conv[-1]['med_sig_JWST']:.1f} [{mc_gf_conv[-1]['p16_sig_JWST']:.1f}, {mc_gf_conv[-1]['p84_sig_JWST']:.1f}]")

    # Summary quantiles for all windows at N=1000
    gf_summary = {}
    for label, arr in [("1.5-2.2um", np.sqrt(dchi2_18)), ("JHK_ground_tellmask", np.sqrt(dchi2_jhk)),
                       ("JWST_1-5um", np.sqrt(dchi2_jwst)), ("JWST_excl_1.8um", np.sqrt(dchi2_no18)),
                       ("max_dF_1.8um", max_df_18), ("wl_dip_1.8um_A", wl_dip_mc)]:
        gf_summary[label] = {
            "p5": round(float(np.percentile(arr, 5)), 3),
            "p16": round(float(np.percentile(arr, 16)), 3),
            "p50": round(float(np.percentile(arr, 50)), 3),
            "p84": round(float(np.percentile(arr, 84)), 3),
            "p95": round(float(np.percentile(arr, 95)), 3),
        }
    print(f"  3x log gf dip-wavelength spread (5-95%): [{gf_summary['wl_dip_1.8um_A']['p5']:.0f}, {gf_summary['wl_dip_1.8um_A']['p95']:.0f}] A (med={gf_summary['wl_dip_1.8um_A']['p50']:.0f} A)")
    print(f"  3x log gf JWST excl 1.8um sigma (16-50-84%): {gf_summary['JWST_excl_1.8um']['p16']:.1f} - {gf_summary['JWST_excl_1.8um']['p50']:.1f} - {gf_summary['JWST_excl_1.8um']['p84']:.1f}")

    # === 7. Minimum Detectable (X_Th, X_lan) Threshold Map (3-sigma & 5-sigma, JWST vs ground) ===
    print("\n=== 7. Detectability Boundary Map: (X_lan, T_K) -> Minimum X_Th for 5-sigma Identification ===")
    det_map = []
    # Also compute uniform lanthanide distribution sensitivity!
    for T_d in [4500.0, 5000.0, 6000.0, 7000.0]:
        for X_lan_v in [2.0e-4, 6.0e-4, 2.0e-3, 1.0e-2]:
            xl_sc = X_lan_v / 5.8e-4
            # Fast scaling of fixed-SNR=50 continuum-marginalized significance across X_Th grid
            f_bg_d = synth_model(wl_full, T_d, 0.13, xl_sc, {}, 0.0, n_p=24)
            lxt_grid = np.linspace(-6.5, -2.5, 17)
            s_18_g, s_jhk_g, s_jw_g, s_n18_g = [], [], [], []
            for lxt in lxt_grid:
                fm = synth_model(wl_full, T_d, 0.13, xl_sc, {}, 10.0**lxt, n_p=24)
                s_18_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_18, X_cont_18, 50.0))))
                s_jhk_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_JHK_NOTEL, X_cont_jhk, 50.0))))
                s_jw_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_JWST, X_cont_jw, 50.0))))
                s_n18_g.append(math.sqrt(max(0.0, _cont_resid_dchi2(fm, f_bg_d, W_JWST_NO18, X_cont_n18, 50.0))))
            def _interp_thr(sg, thr=5.0):
                arr = np.array(sg)
                if arr[-1] < thr:
                    return None
                if arr[0] >= thr:
                    return float(10.0**lxt_grid[0])
                return float(10.0**np.interp(thr, arr, lxt_grid))
            rec = {
                "T_K": T_d, "X_lan": X_lan_v, "SNR_per_bin": 50.0,
                "X_Th_5sig_1.8um": _interp_thr(s_18_g, 5.0),
                "X_Th_5sig_JHK_notel": _interp_thr(s_jhk_g, 5.0),
                "X_Th_5sig_JWST": _interp_thr(s_jw_g, 5.0),
                "X_Th_5sig_JWST_no18": _interp_thr(s_n18_g, 5.0),
                "X_Th_3sig_JWST": _interp_thr(s_jw_g, 3.0),
            }
            rec["ratio_5sig_JWST"] = round(rec["X_Th_5sig_JWST"] / X_lan_v, 5) if rec["X_Th_5sig_JWST"] else None
            det_map.append(rec)
            print(f"  T={T_d:.0f}K X_lan={X_lan_v:.1e}: 5sig X_Th [1.8um]={rec['X_Th_5sig_1.8um'] or 0:.2e} | [JHK_nt]={rec['X_Th_5sig_JHK_notel'] or 0:.2e} | [JWST]={rec['X_Th_5sig_JWST'] or 0:.2e} (Th/lan={rec['ratio_5sig_JWST'] or 0:.4f}) | [JWST_no18]={rec['X_Th_5sig_JWST_no18'] or 0:.2e}")

    # Save also a representative spectrum bundle for high-quality plotting!
    f_lace_6 = synth_model(wl_full, 6000.0, 0.13, 1.0, {Z: 0.0 for Z in range(59, 71)}, 0.0, n_p=48)
    f_lace_th_6 = synth_model(wl_full, 6000.0, 0.13, 1.0, {Z: 0.0 for Z in range(59, 71)}, 1.0e-5, n_p=48)
    f_g27_6 = synth_model(wl_full, 6000.0, 0.13, 1.0, {}, 0.0, n_p=48)
    f_g27_th_6 = synth_model(wl_full, 6000.0, 0.13, 1.0, {}, 1.0e-5, n_p=48)
    f_g27_th3_6 = synth_model(wl_full, 6000.0, 0.13, 1.0, {}, 3.0e-5, n_p=48)
    f_g27_4 = synth_model(wl_full, 4000.0, 0.11, 1.0, {}, 0.0, n_p=48)
    f_g27_th_4 = synth_model(wl_full, 4000.0, 0.11, 1.0, {}, 1.0e-5, n_p=48)
    f_th_only_6 = synth_model(wl_full, 6000.0, 0.13, 0.0, {}, 1.0e-5, n_p=48)
    np.savez_compressed(
        RES / "identifiability_spectra.npz",
        wl_A=wl_full,
        f_lace_6000=f_lace_6, f_lace_th_6000=f_lace_th_6,
        f_g27_6000=f_g27_6, f_g27_th_6000=f_g27_th_6, f_g27_th3_6000=f_g27_th3_6,
        f_g27_4000=f_g27_4, f_g27_th_4000=f_g27_th_4,
        f_th_only_6000=f_th_only_6,
    )

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "confusion_matrix": conf_rows,
        "controls_ac3_ra2": ctrl_results,
        "glrt_adversarial": glrt_results,
        "false_positive_tests": fp_results,
        "non_thermal_ionization": nt_rows,
        "multizone_convergence": mz_rows,
        "mc_loggf_convergence": mc_gf_conv,
        "mc_loggf_summary_N1000": gf_summary,
        "detectability_map_SNR50": det_map,
    }
    with open(RES / "stage2_identifiability.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE Stage 2 in {time.time()-t0:.1f}s -> {RES / 'stage2_identifiability.json'}")


if __name__ == "__main__":
    main()
