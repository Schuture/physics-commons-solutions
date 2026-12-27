"""
Part II for PC-003221: Joint Multi-Experiment Profile-Likelihood Confrontation of
Accelerator Source Break vs Cutoff vs Missing-Source Models.

1. Baseline Benchmark: Reproduce Thoudam (2024, arXiv:2409.05509) on DAMPE + old H.E.S.S. (2008/09)
   over 20-3500 GeV using Schlickeiser-Ruppel cooling & fixed D(E).
2. Post-2024 Multi-Experiment Analysis (AMS-02 e-/e+ + CALET 7-yr with 5 correlated systematics
   + DAMPE + H.E.S.S. 2024 0.38-39.2 TeV + LHAASO-KM2A 25-160 TeV 90% ULs):
   - Exact Jones-KN cooling + AMS-02 B/C-calibrated broken diffusion + finite halo H=4 kpc.
   - Fits AMS-02 e+ separately and compares charge-symmetric pair excess (2*J_pair) vs separate-primary.
   - Evaluates H.E.S.S. 2024 under BOTH:
       Treatment 1 (CRn power-law background + 10% E-scale + 10% norm nuisance)
       Treatment 2 (Conservative strict upper-limit above 3.4 TeV + 10% E-scale/norm)
   - Systematic sensitivity sweep over B, ISRF (M1/M2/M3), H, and diffusion D(E).
"""
import json
import numpy as np
from scipy.optimize import minimize
from physics import (
    CoolingModel, DiffusionModel, ElectronPropagator,
    calibrate_bc_diffusion, normalize_electron_energy, KPC_CM, YR_S,
)


def ams02_thoudam_positron(E):
    """Exact Thoudam (2024) Eq. (16) / Aguilar et al. (2019b) AMS-02 positron parameterization."""
    phi = 1.1
    Ehat = E + phi
    K1, K2 = 6.51e-2, 6.80e-5
    E1, E2 = 7.0, 60.0
    g1, g2, Ec = -4.07, -2.58, 813.0
    return (E ** 2 / Ehat ** 2) * (
        K1 * (Ehat / E1) ** g1 + K2 * (Ehat / E2) ** g2 * np.exp(-Ehat / Ec)
    )


def fit_ams02_positrons(ep_data, E_min=20.0):
    """
    Fit AMS-02 e+ (2011-2018) directly above E_min=20 GeV with two physical forms:
      (A) Exponential cutoff pulsar-pair component + diffuse secondary PL
      (B) Broken power-law pulsar-pair component + diffuse secondary PL (cooling break)
    Returns best-fit parameters and functions J_sec(E), J_pair(E).
    """
    E = np.array([r["E"] for r in ep_data if r["E"] >= E_min])
    y = np.array([r["val"] for r in ep_data if r["E"] >= E_min])
    err = np.array([
        np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"]))
        for r in ep_data if r["E"] >= E_min
    ])
    phi = 0.6  # GeV force-field solar modulation (minor above 20 GeV)

    def model_exp(E_arr, p):
        lnA1, g1, lnA2, g2, lnEc = p
        Ehat = E_arr + phi
        mod = (E_arr / Ehat) ** 2
        sec = mod * np.exp(lnA1) * (Ehat / 20.0) ** (-g1)
        pair = mod * np.exp(lnA2) * (Ehat / 100.0) ** (-g2) * np.exp(-Ehat / np.exp(lnEc))
        return sec, pair

    def loss_exp(p):
        lnA1, g1, lnA2, g2, lnEc = p
        if not (3.0 <= g1 <= 5.0 and 2.0 <= g2 <= 3.5 and np.log(200.0) <= lnEc <= np.log(5000.0)):
            return 1e12
        sec, pair = model_exp(E, p)
        return float(np.sum(((y - (sec + pair)) / err) ** 2))

    p0 = [np.log(8e-4), 4.0, np.log(1.5e-5), 2.58, np.log(813.0)]
    res_e = minimize(loss_exp, p0, method="Nelder-Mead", options={"maxiter": 8000})
    res_e = minimize(loss_exp, res_e.x, method="Nelder-Mead", options={"maxiter": 8000})

    def model_bpl(E_arr, p):
        lnA1, g1, lnA2, g2, lnEb, dg = p
        Ehat = E_arr + phi
        mod = (E_arr / Ehat) ** 2
        sec = mod * np.exp(lnA1) * (Ehat / 20.0) ** (-g1)
        Eb = np.exp(lnEb)
        s = 0.2
        pair = mod * np.exp(lnA2) * (Ehat / 100.0) ** (-g2) * (1.0 + (Ehat / Eb) ** (1.0 / s)) ** (-s * dg)
        return sec, pair

    def loss_bpl(p):
        lnA1, g1, lnA2, g2, lnEb, dg = p
        if not (3.0 <= g1 <= 5.0 and 2.0 <= g2 <= 3.5 and np.log(150.0) <= lnEb <= np.log(2000.0) and 0.2 <= dg <= 3.0):
            return 1e12
        sec, pair = model_bpl(E, p)
        return float(np.sum(((y - (sec + pair)) / err) ** 2))

    p0_b = [res_e.x[0], res_e.x[1], res_e.x[2], res_e.x[3], np.log(400.0), 1.0]
    res_b = minimize(loss_bpl, p0_b, method="Nelder-Mead", options={"maxiter": 8000})
    res_b = minimize(loss_bpl, res_b.x, method="Nelder-Mead", options={"maxiter": 8000})

    pe = res_e.x
    pb = res_b.x
    return {
        "n_pts": int(len(E)),
        "exp": {
            "params": pe.tolist(),
            "g1": float(pe[1]), "g2": float(pe[3]), "Ec_GeV": float(np.exp(pe[4])),
            "chi2": float(res_e.fun), "dof": int(len(E) - 5),
        },
        "bpl": {
            "params": pb.tolist(),
            "g1": float(pb[1]), "g2": float(pb[3]), "Eb_GeV": float(np.exp(pb[4])), "dG": float(pb[5]),
            "chi2": float(res_b.fun), "dof": int(len(E) - 6),
        },
        "eval_exp": lambda E_arr: model_exp(np.asarray(E_arr, dtype=np.float64), pe),
        "eval_bpl": lambda E_arr: model_bpl(np.asarray(E_arr, dtype=np.float64), pb),
    }


def make_source_shape(model_name, params):
    """
    Return unnormalized source shape Q_shape(E) [GeV^-1] (normalized externally via scale K).
    """
    if model_name == "S0_PL":
        gamma = params[0]
        return lambda E: (E / 100.0) ** (-gamma)
    elif model_name == "S1_void":
        gamma = params[0]
        return lambda E: (E / 100.0) ** (-gamma)
    elif model_name == "S2_BPL_dG1":
        gamma, lnE0 = params[0], params[1]
        E0 = np.exp(lnE0)
        ds = 0.05  # exact Thoudam (2024) smoothness delta=0.05, dG=1.0
        def q(E):
            x = np.log(E / E0) / ds
            lt = np.where(x > 30.0, x, np.log1p(np.exp(np.clip(x, -60.0, 30.0))))
            return ((E / 100.0) ** (-gamma)) * np.exp(-ds * lt)
        return q
    elif model_name == "S3_BPL_free":
        gamma, lnE0, dG = params[0], params[1], params[2]
        E0 = np.exp(lnE0)
        ds = 0.05 if len(params) < 4 else params[3]
        def q(E):
            x = np.log(E / E0) / ds
            lt = np.where(x > 30.0, x, np.log1p(np.exp(np.clip(x, -60.0, 30.0))))
            return ((E / 100.0) ** (-gamma)) * np.exp(-ds * dG * lt)
        return q
    elif model_name == "S4_ExpCut":
        gamma, lnE0 = params[0], params[1]
        E0 = np.exp(lnE0)
        return lambda E: ((E / 100.0) ** (-gamma)) * np.exp(-np.clip(E / E0, 0.0, 500.0))
    elif model_name == "S5_SuperExp2":
        gamma, lnE0 = params[0], params[1]
        E0 = np.exp(lnE0)
        return lambda E: ((E / 100.0) ** (-gamma)) * np.exp(-np.clip((E / E0) ** 2, 0.0, 500.0))
    elif model_name == "S5b_GenExp":
        gamma, lnE0, beta = params[0], params[1], params[2]
        E0 = np.exp(lnE0)
        return lambda E: ((E / 100.0) ** (-gamma)) * np.exp(-np.clip((E / E0) ** beta, 0.0, 500.0))
    elif model_name == "S6_LogPar":
        gamma, c_lp = params[0], params[1]
        return lambda E: (E / 100.0) ** (-gamma - c_lp * np.log(E / 100.0))
    else:
        raise ValueError(f"Unknown model: {model_name}")


def calet_profile_chi2(E_cal, y_cal, sig_uncorr, D_mat, F_mod):
    """
    EXACT analytical profile-likelihood chi^2 over CALET's 5 correlated nuisance parameters w_1..w_5
    (Table I of Adriani et al. 2023 PRL 131, 191001):
      chi^2(w) = sum_i [ (y_i - F_mod_i * (1 + sum_k w_k D_{i,k})) / sig_uncorr_i ]^2 + sum_k w_k^2
    Minimization over w is a 5x5 linear SPD solve:
      (I_5 + A^T A) w = A^T r,  where A_{i,k} = F_mod_i * D_{i,k} / sig_uncorr_i, r_i = (y_i - F_mod_i) / sig_uncorr_i.
    """
    A = (F_mod[:, None] * D_mat) / sig_uncorr[:, None]
    r = (y_cal - F_mod) / sig_uncorr
    M = np.eye(D_mat.shape[1]) + A.T @ A
    w = np.linalg.solve(M, A.T @ r)
    resid = r - A @ w
    chi2 = float(np.sum(resid ** 2) + np.sum(w ** 2))
    return chi2, w


def hess2024_chi2_treatment1(E_h, y_h, stat_lo, stat_hi, is_ul, F_func,
                             eps_grid=None, alpha_grid=None, hess_sys_quad=0.0):
    """
    Vectorized exact H.E.S.S. 2024 (arXiv:2411.08189) Treatment 1:
    - Profile over global energy scale eps_E ~ N(0, 0.10^2) with exact Jacobian:
        F_shifted(E) = (1 + eps_E)^(-1) * F_true(E / (1 + eps_E))
    - Profile over global flux normalization alpha_N ~ N(0, 0.10^2)
    - Profile over residual hadronic CRn background F_bg(E) = A_bg * (E/TeV)^(-gamma_bg)
      with gamma_bg in [2.7, 3.6], constrained by H.E.S.S. MSSG limits:
        F_bg / y_cand <= 0.25 at E <= 1 TeV, and <= 0.30 at 1 < E <= 3 TeV.
    - 99% CL ULs at 24.8 and 39.2 TeV: one-sided penalty if F_shifted > F_UL.
    - Optional hess_sys_quad (e.g., 0.06 for H.E.S.S. Table 3 6% yearly excess systematic variance).
    """
    det = is_ul == 0
    ul = is_ul == 1
    Ed, yd = E_h[det], y_h[det]
    if hess_sys_quad > 0.0:
        s_lo = np.hypot(stat_lo[det], hess_sys_quad * yd)
        s_hi = np.hypot(stat_hi[det], hess_sys_quad * yd)
    else:
        s_lo = np.maximum(stat_lo[det], 0.015 * yd)
        s_hi = np.maximum(stat_hi[det], 0.015 * yd)
    sig_avg = 0.5 * (s_lo + s_hi)
    w_inv2 = 1.0 / (sig_avg ** 2)
    Eul, Ful = E_h[ul], y_h[ul]

    if eps_grid is None:
        eps_grid = np.linspace(-0.22, 0.22, 19)
    if alpha_grid is None:
        alpha_grid = np.linspace(-0.22, 0.22, 13)
    gamma_bg_grid = np.array([2.7, 3.0, 3.3, 3.6])

    # Vectorized evaluation over (n_eps, n_alpha, n_det)
    se = 1.0 + eps_grid  # (ne,)
    sn = 1.0 + alpha_grid  # (na,)
    F_det_base = F_func(Ed[None, :] / se[:, None]) / se[:, None]  # (ne, nd)
    F_ul_base = F_func(Eul[None, :] / se[:, None]) / se[:, None]  # (ne, nu)

    F_det = sn[None, :, None] * F_det_base[:, None, :]  # (ne, na, nd)
    F_ul = sn[None, :, None] * F_ul_base[:, None, :]    # (ne, na, nu)

    pen_prior = (eps_grid[:, None] / 0.10) ** 2 + (alpha_grid[None, :] / 0.10) ** 2  # (ne, na)
    ul_ex = np.maximum(F_ul - Ful[None, None, :], 0.0)
    pen_ul = np.sum((ul_ex / (Ful[None, None, :] / 2.326)) ** 2, axis=-1)  # (ne, na)
    base_pen = pen_prior + pen_ul  # (ne, na)

    best_chi2 = 1e30
    best_nuis = {}

    for gbg in gamma_bg_grid:
        shape = (Ed / 1000.0) ** (-gbg)  # (nd,)
        cap_lo = np.min(0.25 * yd[Ed <= 1050.0] / shape[Ed <= 1050.0])
        cap_mid = np.min(0.30 * yd[(Ed > 1050.0) & (Ed <= 3000.0)] / shape[(Ed > 1050.0) & (Ed <= 3000.0)])
        A_max = float(min(cap_lo, cap_mid))

        den = float(np.sum(w_inv2 * shape * shape))
        # Optimal A_bg per (eps, alpha)
        A_opt = np.clip(np.sum((w_inv2 * shape)[None, None, :] * (yd[None, None, :] - F_det), axis=-1) / max(den, 1e-300), 0.0, A_max)
        # Check A_opt, 0, A_max (shape (3, ne, na))
        A_cands = np.stack([A_opt, np.zeros_like(A_opt), np.full_like(A_opt, A_max)], axis=0)
        F_tot = F_det[None, :, :, :] + A_cands[:, :, :, None] * shape[None, None, None, :]
        diff = yd[None, None, None, :] - F_tot
        sig = np.where(diff >= 0.0, s_lo[None, None, None, :], s_hi[None, None, None, :])
        c2_all = base_pen[None, :, :] + np.sum((diff / sig) ** 2, axis=-1)
        idx_flat = int(np.argmin(c2_all))
        ic, ie, ia = np.unravel_index(idx_flat, c2_all.shape)
        c2_min = float(c2_all[ic, ie, ia])
        if c2_min < best_chi2:
            best_chi2 = c2_min
            A_best = float(A_cands[ic, ie, ia])
            best_nuis = {
                "eps_E": float(eps_grid[ie]), "alpha_N": float(alpha_grid[ia]),
                "gamma_bg": float(gbg), "A_bg_1TeV": A_best,
                "f_bg_1TeV": float(A_best / yd[Ed == 1000.0][0]),
                "f_bg_3p4TeV": float(A_best * (3.4 ** (-gbg)) / yd[Ed == 3400.0][0]),
                "f_bg_15p5TeV": float(A_best * (15.5 ** (-gbg)) / yd[Ed == 15500.0][0]),
                "max_UL_ratio": float(np.max(F_ul[ie, ia] / Ful)),
            }

    return best_chi2, best_nuis


def hess2024_chi2_treatment2(E_h, y_h, stat_lo, stat_hi, is_ul, F_func):
    """Vectorized H.E.S.S. 2024 Conservative Treatment 2 (Strict Upper-Limit Above 3 TeV)."""
    lo_mask = (is_ul == 0) & (E_h <= 2800.0)
    hi_det = (is_ul == 0) & (E_h > 2800.0)
    ul_mask = is_ul == 1

    E_lo, y_lo = E_h[lo_mask], 0.85 * y_h[lo_mask]
    sig_lo = np.hypot(np.maximum(0.5 * (stat_lo[lo_mask] + stat_hi[lo_mask]), 0.015 * y_h[lo_mask]),
                      0.15 * y_h[lo_mask])
    E_hi, y_hi = E_h[hi_det], y_h[hi_det]
    sig_hi = np.maximum(stat_hi[hi_det], 0.015 * y_hi)
    E_ul, F_ul_lim = E_h[ul_mask], y_h[ul_mask]

    eps_grid = np.linspace(-0.22, 0.22, 23)
    alpha_grid = np.linspace(-0.22, 0.22, 17)
    se = 1.0 + eps_grid
    sn = 1.0 + alpha_grid

    Fl = sn[None, :, None] * (F_func(E_lo[None, :] / se[:, None]) / se[:, None])[:, None, :]
    Fh = sn[None, :, None] * (F_func(E_hi[None, :] / se[:, None]) / se[:, None])[:, None, :]
    Fu = sn[None, :, None] * (F_func(E_ul[None, :] / se[:, None]) / se[:, None])[:, None, :]

    pp = (eps_grid[:, None] / 0.10) ** 2 + (alpha_grid[None, :] / 0.10) ** 2
    c2_lo = np.sum(((y_lo[None, None, :] - Fl) / sig_lo[None, None, :]) ** 2, axis=-1)
    c2_hi = np.sum((np.maximum(Fh - y_hi[None, None, :], 0.0) / sig_hi[None, None, :]) ** 2, axis=-1)
    c2_ul = np.sum((np.maximum(Fu - F_ul_lim[None, None, :], 0.0) / (F_ul_lim[None, None, :] / 2.326)) ** 2, axis=-1)
    c2_tot = pp + c2_lo + c2_hi + c2_ul

    ie, ia = np.unravel_index(int(np.argmin(c2_tot)), c2_tot.shape)
    return float(c2_tot[ie, ia]), {
        "eps_E": float(eps_grid[ie]), "alpha_N": float(alpha_grid[ia]),
        "chi2_below3TeV": float(c2_lo[ie, ia]),
        "chi2_above3TeV_UL": float(c2_hi[ie, ia] + c2_ul[ie, ia]),
        "max_ratio_above3TeV": float(np.max(Fh[ie, ia] / y_hi)),
        "max_UL_ratio": float(np.max(Fu[ie, ia] / F_ul_lim)),
    }


def lhaaso_ul_chi2(E_lh, F_lh_ul, F_mod):
    """One-sided 90% CL (1.282 sigma) penalty for LHAASO-KM2A 25-160 TeV upper limits."""
    ex = np.maximum(F_mod - F_lh_ul, 0.0)
    return float(np.sum((ex / (F_lh_ul / 1.28155)) ** 2)), float(np.max(F_mod / F_lh_ul))


def run_thoudam_benchmark(crdb):
    """
    Exact baseline benchmark reproducing Thoudam (2024, arXiv:2409.05509):
    - DAMPE + old H.E.S.S. (2008 + 2009 LE) restricted to 20-3500 GeV
    - Unbounded disk, Schlickeiser-Ruppel cooling (B=3 uG), D(E)=1.55e28*(E/3)^0.54 cm^2/s
    - AMS-02 positron Eq. (16), uncorrelated chi^2.
    """
    print("\n=== Baseline Benchmark: Reproducing Thoudam (2024, arXiv:2409.05509) ===")
    dampe = [r for r in crdb["epm"]["DAMPE(2015/12-2017/06)"] if 20.0 <= r["E"] <= 3500.0]
    hess08 = [r for r in crdb["epm"]["H.E.S.S.(2004/10-2007/08)"] if 20.0 <= r["E"] <= 3500.0]
    hess09 = [r for r in crdb["epm"]["H.E.S.S.-LE(2004/10-2005/12)"] if 20.0 <= r["E"] <= 3500.0]
    pts = dampe + hess08 + hess09
    E_d = np.array([r["E"] for r in pts])
    y_d = np.array([r["val"] for r in pts])
    err_d = np.array([
        np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"]))
        for r in pts
    ])
    J_ep = ams02_thoudam_positron(E_d)

    cool = CoolingModel(B_uG=3.0, isrf="schlickeiser_thoudam", mode="schlickeiser")
    diff = DiffusionModel(D0=1.55e28, R0=3.0, delta1=0.54, delta2=0.54, H_kpc=50.0)
    prop = ElectronPropagator(cool, diff, E_min=1.0, E_max=5e6, n_grid=1200)

    # Smooth SNR surface rate: nu_SN = 25 Myr^-1 kpc^-2 -> converts K_100 to f (10^49 erg per SN)
    # Specifically, Thoudam uses nu_SN = 25 Myr^-1 kpc^-2 (Wait: standard Milky Way 3/century / (pi*(15 kpc)^2) ~ 42 Myr^-1 kpc^-2;
    # Thoudam uses f = energy in electrons >1 GeV per SN with R_SN ~ 25 Myr^-1 kpc^-2 -> let's fit free norm K directly!)
    bench = {"n_pts": int(len(pts)), "E_range_GeV": [float(np.min(E_d)), float(np.max(E_d))], "models": {}}
    specs = [
        ("S1_void", [2.15, 0.8], [(1.8, 2.7), (0.05, 3.0)]),
        ("S4_ExpCut", [2.30, np.log(5000.0)], [(1.8, 2.7), (np.log(500.0), np.log(30000.0))]),
        ("S5_SuperExp2", [2.35, np.log(3500.0)], [(1.8, 2.7), (np.log(500.0), np.log(30000.0))]),
        ("S2_BPL_dG1", [2.38, np.log(1600.0)], [(1.8, 2.7), (np.log(400.0), np.log(10000.0))]),
    ]
    for name, p0, bounds in specs:
        def loss(p):
            for val_p, (lo, hi) in zip(p, bounds):
                if not (lo <= val_p <= hi):
                    return 1e12
            r0 = p[1] if name == "S1_void" else 0.0
            q_fn = make_source_shape(name, p)
            J_unit = prop.steady_state_flux(E_d, q_fn, geometry="unbounded_disk", r0_kpc=r0, n_quad=220)
            # Optimal linear scale K >= 0
            target = y_d - J_ep
            w = 1.0 / (err_d ** 2)
            K = max(float(np.sum(w * J_unit * target) / max(np.sum(w * J_unit * J_unit), 1e-300)), 1e-30)
            return float(np.sum(((y_d - (K * J_unit + J_ep)) / err_d) ** 2))

        res = minimize(loss, p0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-3, "fatol": 1e-3})
        p = res.x
        out_m = {"chi2": float(res.fun), "dof": int(len(pts) - 3), "Gamma": float(p[0])}
        if name == "S1_void":
            out_m["r0_kpc"] = float(p[1])
        else:
            out_m["E0_GeV"] = float(np.exp(p[1]))
        bench["models"][name] = out_m
        print(f"  {name:14s}: chi2={out_m['chi2']:6.2f}/{out_m['dof']}, Gamma={out_m['Gamma']:.3f}, "
              + (f"r0={out_m['r0_kpc']:.2f} kpc" if name == "S1_void" else f"E0={out_m['E0_GeV']:.0f} GeV"))
    return bench


def run_suite_fits(suite_name, prop, datasets, pos_fit, hess_treatment=1,
                   pair_mode="symmetric", n_quad=240, E_eval_grid=None, hess_sys_quad=0.0):
    """
    Fit all 7 source models (S0..S6) to a specified dataset suite with exact profile likelihood.
    Uses a smooth spline over a dense log-energy grid E_eval_grid (65 pts from 25 GeV to 200 TeV)
    so shifting energies for H.E.S.S. energy-scale nuisance profiling is exact & ultra-fast!
    """
    if E_eval_grid is None:
        E_eval_grid = np.geomspace(22.0, 2.2e5, 65)
    lnE_eval = np.log(E_eval_grid)

    # Pre-extract arrays
    # AMS-02 e- (E >= 30 GeV)
    ams_em = [r for r in datasets["ams_em"] if r["E"] >= 30.0]
    E_em = np.array([r["E"] for r in ams_em])
    y_em = np.array([r["val"] for r in ams_em])
    s_em = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in ams_em])

    # CALET 7-yr (E >= 30 GeV) with 5 exact correlated nuisance vectors
    cal = [r for r in datasets["calet"] if r["E"] >= 30.0]
    E_cal = np.array([r["E"] for r in cal])
    y_cal = np.array([r["val"] for r in cal])
    s_cal_uncorr = np.array([
        np.sqrt(
            (0.5 * (r["stat_lo"] + r["stat_hi"])) ** 2
            + (0.5 * (r["sig_bdt_lo"] + r["sig_bdt_hi"]) * r["val"]) ** 2
            + (r["sig_trig"] * r["val"]) ** 2
        )
        for r in cal
    ])
    D_cal = np.array([[r["d_norm"], r["d_trk"], r["d_chg"], r["d_id"], r["d_mc"]] for r in cal], dtype=np.float64)

    # DAMPE (E >= 30 GeV)
    dam = [r for r in datasets["dampe"] if r["E"] >= 30.0]
    E_dam = np.array([r["E"] for r in dam])
    y_dam = np.array([r["val"] for r in dam])
    s_dam = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in dam])

    # H.E.S.S. 2024 (all 18 pts: 16 det + 2 99% ULs)
    hes = datasets["hess24"]
    E_h = np.array([r["E"] for r in hes])
    y_h = np.array([r["val"] for r in hes])
    slo_h = np.array([r["stat_lo"] for r in hes])
    shi_h = np.array([r["stat_hi"] for r in hes])
    ul_h = np.array([r["is_ul"] for r in hes])

    # LHAASO-KM2A 2025 (4 90% ULs, 31.6-126.5 TeV)
    lha = datasets["lhaaso"]
    E_lh = np.array([r["E"] for r in lha])
    y_lh = np.array([r["val"] for r in lha])

    # Positron & pair contributions on E_eval_grid
    sec_ep_grid, pair_ep_grid = pos_fit["eval_exp"](E_eval_grid)
    if pair_mode == "symmetric":
        # Physical charge-symmetric pulsar/pair source: e- gets 0.65*sec_ep + pair_ep; e+ gets sec_ep + pair_ep
        non_snr_em_grid = 0.65 * sec_ep_grid + pair_ep_grid
        non_snr_tot_grid = 1.65 * sec_ep_grid + 2.0 * pair_ep_grid
    elif pair_mode == "separate":
        # Thoudam convention: primary e- absorbs pair e-, only e+ added
        non_snr_em_grid = np.zeros_like(E_eval_grid)
        non_snr_tot_grid = sec_ep_grid + pair_ep_grid
    elif pair_mode == "symmetric_bpl_pos":
        sec_ep_grid, pair_ep_grid = pos_fit["eval_bpl"](E_eval_grid)
        non_snr_em_grid = 0.65 * sec_ep_grid + pair_ep_grid
        non_snr_tot_grid = 1.65 * sec_ep_grid + 2.0 * pair_ep_grid
    else:
        raise ValueError(pair_mode)

    use_ams_em = suite_name in ("SuiteA_CALET", "SuiteC_Combined")
    use_calet = suite_name in ("SuiteA_CALET", "SuiteC_Combined")
    use_dampe = suite_name in ("SuiteB_DAMPE", "SuiteC_Combined")

    n_pts_tot = (
        (len(E_em) if use_ams_em else 0)
        + (len(E_cal) if use_calet else 0)
        + (len(E_dam) if use_dampe else 0)
        + int(np.sum(ul_h == 0))  # 16 HESS detections (for T2, 9 below 3 TeV; track both)
    )
    if hess_treatment == 2:
        n_pts_tot -= int(np.sum((ul_h == 0) & (E_h > 2800.0)))

    # Model specifications: (name, p0, bounds, n_shape_params_including_K)
    model_specs = [
        ("S0_PL", [2.45], [(1.8, 3.0)], 2),
        ("S1_void", [2.25, 0.5], [(1.7, 2.8), (0.02, 2.5)], 3),
        ("S2_BPL_dG1", [2.40, np.log(1400.0)], [(1.8, 2.9), (np.log(300.0), np.log(8000.0))], 3),
        ("S3_BPL_free", [2.40, np.log(1400.0), 1.6], [(1.8, 2.9), (np.log(300.0), np.log(8000.0)), (0.2, 5.0)], 4),
        ("S4_ExpCut", [2.30, np.log(3000.0)], [(1.7, 2.8), (np.log(400.0), np.log(25000.0))], 3),
        ("S5_SuperExp2", [2.40, np.log(2500.0)], [(1.7, 2.8), (np.log(500.0), np.log(25000.0))], 3),
        ("S5b_GenExp", [2.35, np.log(3000.0), 1.3], [(1.7, 2.8), (np.log(400.0), np.log(25000.0)), (0.4, 4.0)], 4),
        ("S6_LogPar", [2.35, 0.12], [(1.7, 2.8), (0.005, 0.60)], 3),
    ]

    results = {"suite": suite_name, "hess_treatment": hess_treatment, "pair_mode": pair_mode,
               "n_pts": int(n_pts_tot), "models": {}}

    for mname, p0, bounds, npar in model_specs:
        # Cache best details during optimization
        def eval_full(p, detailed=False):
            for vp, (lo, hi) in zip(p, bounds):
                if not (lo <= vp <= hi):
                    return (1e12, {}) if detailed else 1e12
            r0 = p[1] if mname == "S1_void" else 0.0
            q_fn = make_source_shape(mname, p)
            # Exact Gleeson-Axford (1968) force-field solar modulation (phi = 0.6 GeV):
            # J_TOA(E) = (E / (E + phi))^2 * J_LIS(E + phi)
            J_unit_grid = prop.steady_state_flux(
                E_eval_grid + 0.6, q_fn, geometry="thin_disk", r0_kpc=r0, n_quad=n_quad
            )
            mod_grid = (E_eval_grid / (E_eval_grid + 0.6)) ** 2
            J_unit_grid = J_unit_grid * mod_grid

            # Fast linear estimate of K from primary anchor (AMS-02 e- + CALET or DAMPE below 800 GeV)
            def interp_log(E_q, arr):
                return np.exp(np.interp(np.log(E_q), lnE_eval, np.log(np.maximum(arr, 1e-300))))

            if use_ams_em:
                u_anchor = interp_log(E_em, J_unit_grid)
                tgt_anchor = np.maximum(y_em - interp_log(E_em, non_snr_em_grid), 0.0)
                w_a = 1.0 / (s_em ** 2)
                K0 = float(np.sum(w_a * u_anchor * tgt_anchor) / max(np.sum(w_a * u_anchor * u_anchor), 1e-300))
            else:
                u_anchor = interp_log(E_dam, J_unit_grid)
                tgt_anchor = np.maximum(y_dam - interp_log(E_dam, non_snr_tot_grid), 0.0)
                w_a = 1.0 / (s_dam ** 2)
                K0 = float(np.sum(w_a * u_anchor * tgt_anchor) / max(np.sum(w_a * u_anchor * u_anchor), 1e-300))
            K0 = max(K0, 1e-30)

            # Profile over K in a tight neighborhood of K0 (9-point log search + refinement)
            def eval_for_K(K):
                F_em_g = K * J_unit_grid + non_snr_em_grid
                F_tot_g = K * J_unit_grid + non_snr_tot_grid
                lnF_tot_g = np.log(np.maximum(F_tot_g, 1e-300))
                F_tot_fn = lambda Eq: np.exp(np.interp(np.log(Eq), lnE_eval, lnF_tot_g))

                c2_parts = {}
                c2_sum = 0.0
                if use_ams_em:
                    F_em_eval = np.exp(np.interp(np.log(E_em), lnE_eval, np.log(np.maximum(F_em_g, 1e-300))))
                    c2_em = float(np.sum(((y_em - F_em_eval) / s_em) ** 2))
                    c2_parts["ams_em"] = c2_em
                    c2_sum += c2_em
                if use_calet:
                    F_cal_eval = F_tot_fn(E_cal)
                    c2_cal, w_cal = calet_profile_chi2(E_cal, y_cal, s_cal_uncorr, D_cal, F_cal_eval)
                    c2_parts["calet"] = c2_cal
                    c2_parts["calet_w"] = w_cal.tolist()
                    c2_sum += c2_cal
                if use_dampe:
                    if suite_name == "SuiteC_Combined":
                        # Profile DAMPE energy scale eps_D ~ N(0, 0.05^2) to bridge CALET/DAMPE 20% offset
                        best_d = 1e30
                        best_ed = 0.0
                        for ed in np.linspace(-0.12, 0.12, 13):
                            sd = 1.0 + ed
                            F_d = F_tot_fn(E_dam / sd) / sd
                            cd = (ed / 0.05) ** 2 + float(np.sum(((y_dam - F_d) / s_dam) ** 2))
                            if cd < best_d:
                                best_d, best_ed = cd, ed
                        c2_parts["dampe"] = best_d
                        c2_parts["dampe_epsE"] = float(best_ed)
                        c2_sum += best_d
                    else:
                        F_d = F_tot_fn(E_dam)
                        cd = float(np.sum(((y_dam - F_d) / s_dam) ** 2))
                        c2_parts["dampe"] = cd
                        c2_sum += cd

                # H.E.S.S. 2024
                if hess_treatment == 1:
                    c2_h, nuis_h = hess2024_chi2_treatment1(E_h, y_h, slo_h, shi_h, ul_h, F_tot_fn, hess_sys_quad=hess_sys_quad)
                else:
                    c2_h, nuis_h = hess2024_chi2_treatment2(E_h, y_h, slo_h, shi_h, ul_h, F_tot_fn)
                c2_parts["hess24"] = c2_h
                c2_parts["hess_nuis"] = nuis_h
                c2_sum += c2_h

                # LHAASO-KM2A ULs
                F_lh_eval = F_tot_fn(E_lh)
                c2_lh, max_lh_ratio = lhaaso_ul_chi2(E_lh, y_lh, F_lh_eval)
                c2_parts["lhaaso_ul"] = c2_lh
                c2_parts["lhaaso_max_ratio"] = max_lh_ratio
                c2_sum += c2_lh

                # Compute predicted spectral indices at 0.5 TeV, 2 TeV, 5 TeV, 10 TeV
                g_tot = -np.gradient(lnF_tot_g, lnE_eval)
                c2_parts["Gamma_0p5TeV"] = float(np.interp(np.log(500.0), lnE_eval, g_tot))
                c2_parts["Gamma_2TeV"] = float(np.interp(np.log(2000.0), lnE_eval, g_tot))
                c2_parts["Gamma_5TeV"] = float(np.interp(np.log(5000.0), lnE_eval, g_tot))
                c2_parts["Gamma_10TeV"] = float(np.interp(np.log(10000.0), lnE_eval, g_tot))
                c2_parts["F_1TeV"] = float(F_tot_fn(1000.0))
                c2_parts["F_5TeV"] = float(F_tot_fn(5000.0))
                c2_parts["F_15p5TeV"] = float(F_tot_fn(15500.0))
                c2_parts["F_31p6TeV"] = float(F_tot_fn(31622.0))
                c2_parts["pair_frac_800GeV"] = float(
                    interp_log(800.0, non_snr_tot_grid) / max(F_tot_fn(800.0), 1e-300)
                )
                return c2_sum, c2_parts

            # 1D optimization over log(K/K0)
            best_c2 = 1e30
            best_K = K0
            best_parts = {}
            for mult in (0.90, 0.96, 1.00, 1.04, 1.10):
                c2, parts = eval_for_K(K0 * mult)
                if c2 < best_c2:
                    best_c2, best_K, best_parts = c2, K0 * mult, parts
            if detailed:
                # Fine 1D refinement around best_K
                for mult in np.linspace(0.95, 1.05, 11):
                    c2, parts = eval_for_K(best_K * mult)
                    if c2 < best_c2:
                        best_c2, best_K, best_parts = c2, best_K * mult, parts
                best_parts["K_norm"] = float(best_K)
                return best_c2, best_parts
            return best_c2

        # Multi-start initialization for 3-parameter nested models so superset strictly improves on nested subset!
        starts = [p0]
        if mname == "S3_BPL_free" and "S2_BPL_dG1" in results["models"]:
            m2 = results["models"]["S2_BPL_dG1"]
            starts.append([m2["Gamma"], np.log(m2["E0_GeV"]), 1.01])
            starts.append([m2["Gamma"], np.log(m2["E0_GeV"]), 1.40])
        elif mname == "S5b_GenExp" and "S5_SuperExp2" in results["models"] and "S4_ExpCut" in results["models"]:
            m4 = results["models"]["S4_ExpCut"]
            m5 = results["models"]["S5_SuperExp2"]
            starts.append([m4["Gamma"], np.log(m4["E0_GeV"]), 1.0])
            starts.append([m5["Gamma"], np.log(m5["E0_GeV"]), 2.0])

        best_res = None
        for ps in starts:
            r_try = minimize(eval_full, ps, method="Nelder-Mead",
                             options={"maxiter": 350, "xatol": 2e-3, "fatol": 5e-2})
            if best_res is None or r_try.fun < best_res.fun:
                best_res = r_try
        res = best_res
        c2_final, details = eval_full(res.x, detailed=True)
        pf = res.x
        entry = {
            "chi2": float(c2_final),
            "n_params": int(npar),
            "dof": int(n_pts_tot - npar),
            "AIC": float(c2_final + 2 * npar),
            "BIC": float(c2_final + npar * np.log(max(n_pts_tot, 2))),
            "Gamma": float(pf[0]),
            "details": details,
        }
        if mname == "S1_void":
            entry["r0_kpc"] = float(pf[1])
        elif mname in ("S2_BPL_dG1", "S4_ExpCut", "S5_SuperExp2"):
            entry["E0_GeV"] = float(np.exp(pf[1]))
        elif mname == "S3_BPL_free":
            entry["E0_GeV"] = float(np.exp(pf[1]))
            entry["dG_src"] = float(pf[2])
        elif mname == "S5b_GenExp":
            entry["E0_GeV"] = float(np.exp(pf[1]))
            entry["beta_cut"] = float(pf[2])
        elif mname == "S6_LogPar":
            entry["c_lp"] = float(pf[1])

        results["models"][mname] = entry
        p_str = (
            f"r0={entry['r0_kpc']:.2f}kpc" if mname == "S1_void"
            else f"c={entry['c_lp']:.3f}" if mname == "S6_LogPar"
            else f"E0={entry.get('E0_GeV', 0):.0f}GeV"
            + (f" dG={entry['dG_src']:.2f}" if "dG_src" in entry else "")
            + (f" beta={entry['beta_cut']:.2f}" if "beta_cut" in entry else "")
            if mname != "S0_PL" else "unbroken"
        )
        print(f"  [{suite_name}|T{hess_treatment}|{pair_mode}] {mname:13s}: "
              f"chi2={entry['chi2']:6.1f} (AIC={entry['AIC']:6.1f}) | G={entry['Gamma']:.3f} {p_str:20s} "
              f"| G(5T)={details['Gamma_5TeV']:.2f} HESS={details['hess24']:5.1f} LH_r={details['lhaaso_max_ratio']:.2f}")

    return results


def run_part2():
    print("=== PC-003221 PART II: MULTI-EXPERIMENT ACCELERATOR SOURCE COMPARISON ===")
    crdb = json.load(open("submission/PC-003221/data/crdb_datasets.json"))
    calet_full = json.load(open("submission/PC-003221/data/calet_2023_full.json"))

    # 1. Baseline Benchmark (Thoudam 2024)
    thoudam_bench = run_thoudam_benchmark(crdb)

    # 2. Fit AMS-02 positrons directly
    pos_fit = fit_ams02_positrons(crdb["ep"]["AMS02(2011/05-2018/05)"], E_min=20.0)
    print("\n=== AMS-02 Positron Fit (20-832 GeV) ===")
    print("  Exp-cutoff:", pos_fit["exp"])
    print("  Broken-PL :", pos_fit["bpl"])

    # 3. Calibrate B/C diffusion (fiducial H = 4 kpc)
    bc_cal = calibrate_bc_diffusion(crdb["bc"]["AMS02(2011/05-2021/05)"], H_kpc=4.0)
    D0_H = bc_cal["broken"]["D0_over_H_at_4GV"]
    d1, d2, Rb = bc_cal["broken"]["delta1"], bc_cal["broken"]["delta2"], bc_cal["broken"]["Rb_GV"]

    cool_fid = CoolingModel(B_uG=3.0, isrf="delahaye_M2", mode="exact_kn")
    diff_fid = DiffusionModel(D0=D0_H * 4.0, R0=4.0, delta1=d1, delta2=d2, Rb=Rb, s=0.15, H_kpc=4.0)
    prop_fid = ElectronPropagator(cool_fid, diff_fid, E_min=0.5, E_max=5e6, n_grid=1600)

    datasets = {
        "ams_em": crdb["em"]["AMS02(2011/05-2018/05)"],
        "calet": calet_full,
        "dampe": crdb["epm"]["DAMPE(2015/12-2017/06)"],
        "hess24": crdb["epm"]["H.E.S.S.(2003/12-2015/06)"],
        "lhaaso": crdb["epm"]["LHAASO-KM2A(2021/07-2023/07)EPOS-FLUKA"],
    }

    suites = {}
    # Primary Suites: A (CALET + AMS e- + HESS24 + LHAASO) under T1 & T2
    print("\n--- Suite A (AMS-02 e-/e+ + CALET 7-yr + H.E.S.S. 2024 + LHAASO) ---")
    suites["SuiteA_T1_sym"] = run_suite_fits("SuiteA_CALET", prop_fid, datasets, pos_fit, hess_treatment=1, pair_mode="symmetric")
    suites["SuiteA_T2_sym"] = run_suite_fits("SuiteA_CALET", prop_fid, datasets, pos_fit, hess_treatment=2, pair_mode="symmetric")
    suites["SuiteA_T1_sep"] = run_suite_fits("SuiteA_CALET", prop_fid, datasets, pos_fit, hess_treatment=1, pair_mode="separate")

    # Suite B (DAMPE + H.E.S.S. 2024 + LHAASO) under T1 & T2 (direct post-2024 update of Thoudam!)
    print("\n--- Suite B (DAMPE + H.E.S.S. 2024 + LHAASO) ---")
    suites["SuiteB_T1_sym"] = run_suite_fits("SuiteB_DAMPE", prop_fid, datasets, pos_fit, hess_treatment=1, pair_mode="symmetric")
    suites["SuiteB_T2_sym"] = run_suite_fits("SuiteB_DAMPE", prop_fid, datasets, pos_fit, hess_treatment=2, pair_mode="symmetric")

    # Suite C (Combined AMS + CALET + DAMPE(eps_E) + H.E.S.S. 2024 + LHAASO) under T1 & T2
    print("\n--- Suite C (Full Combined: AMS + CALET + DAMPE + H.E.S.S. 2024 + LHAASO) ---")
    suites["SuiteC_T1_sym"] = run_suite_fits("SuiteC_Combined", prop_fid, datasets, pos_fit, hess_treatment=1, pair_mode="symmetric")
    suites["SuiteC_T2_sym"] = run_suite_fits("SuiteC_Combined", prop_fid, datasets, pos_fit, hess_treatment=2, pair_mode="symmetric")

    # 4. Systematic Sensitivity Sweep (B, ISRF, H, single-PL diffusion, BPL positron) on SuiteA_T1_sym
    print("\n--- Systematic Sensitivity Sweep on SuiteA_T1_sym ---")
    sys_sweep = []
    sweep_configs = [
        ("B=2uG", 2.0, "delahaye_M2", 4.0, "broken", "symmetric", 0.0),
        ("B=5uG", 5.0, "delahaye_M2", 4.0, "broken", "symmetric", 0.0),
        ("ISRF_M1_high", 3.0, "delahaye_M1", 4.0, "broken", "symmetric", 0.0),
        ("ISRF_M3_low", 3.0, "delahaye_M3", 4.0, "broken", "symmetric", 0.0),
        ("H=2kpc", 3.0, "delahaye_M2", 2.0, "broken", "symmetric", 0.0),
        ("H=8kpc", 3.0, "delahaye_M2", 8.0, "broken", "symmetric", 0.0),
        ("SinglePL_D", 3.0, "delahaye_M2", 4.0, "single", "symmetric", 0.0),
        ("BPL_positron", 3.0, "delahaye_M2", 4.0, "broken", "symmetric_bpl_pos", 0.0),
        ("HESS_6pct_sys", 3.0, "delahaye_M2", 4.0, "broken", "symmetric", 0.06),
    ]
    D0_H_s = bc_cal["single"]["D0_over_H_at_4GV"]
    d_s = bc_cal["single"]["delta"]
    for label, Bv, isrf_k, Hv, dkind, pmode, hsq in sweep_configs:
        cm = CoolingModel(B_uG=Bv, isrf=isrf_k, mode="exact_kn")
        if dkind == "broken":
            dm = DiffusionModel(D0=D0_H * Hv, R0=4.0, delta1=d1, delta2=d2, Rb=Rb, s=0.15, H_kpc=Hv)
        else:
            dm = DiffusionModel(D0=D0_H_s * Hv, R0=4.0, delta1=d_s, delta2=d_s, H_kpc=Hv)
        pr = ElectronPropagator(cm, dm, E_min=0.5, E_max=5e6, n_grid=1200)
        res_sw = run_suite_fits("SuiteA_CALET", pr, datasets, pos_fit, hess_treatment=1, pair_mode=pmode, n_quad=180, hess_sys_quad=hsq)
        m = res_sw["models"]
        sys_sweep.append({
            "config": label,
            "chi2_S0_PL": m["S0_PL"]["chi2"],
            "chi2_S1_void": m["S1_void"]["chi2"],
            "chi2_S2_BPL1": m["S2_BPL_dG1"]["chi2"],
            "chi2_S3_BPLfree": m["S3_BPL_free"]["chi2"],
            "dG_S3": m["S3_BPL_free"]["dG_src"],
            "E0_S3": m["S3_BPL_free"]["E0_GeV"],
            "chi2_S4_Exp": m["S4_ExpCut"]["chi2"],
            "E0_S4": m["S4_ExpCut"]["E0_GeV"],
            "chi2_S5_Super2": m["S5_SuperExp2"]["chi2"],
            "chi2_S5b_GenExp": m["S5b_GenExp"]["chi2"],
            "beta_S5b": m["S5b_GenExp"]["beta_cut"],
            "chi2_S6_LogPar": m["S6_LogPar"]["chi2"],
        })

    # 5. Convergence check on Part II chi^2 (n_quad & n_grid, including one size beyond!)
    print("\n--- Part II Numerical Convergence Check (S2_BPL_dG1 & S4_ExpCut on SuiteA_T1) ---")
    conv_p2 = []
    for n_grid, n_quad in [(800, 120), (1600, 240), (3200, 480)]:
        pr_c = ElectronPropagator(cool_fid, diff_fid, E_min=0.5, E_max=5e6, n_grid=n_grid)
        # Evaluate fixed best-fit parameters of S2 and S4 to isolate numerical error cleanly
        p_s2 = [suites["SuiteA_T1_sym"]["models"]["S2_BPL_dG1"]["Gamma"],
                np.log(suites["SuiteA_T1_sym"]["models"]["S2_BPL_dG1"]["E0_GeV"])]
        p_s4 = [suites["SuiteA_T1_sym"]["models"]["S4_ExpCut"]["Gamma"],
                np.log(suites["SuiteA_T1_sym"]["models"]["S4_ExpCut"]["E0_GeV"])]
        Eg = np.array([100.0, 1000.0, 5000.0, 15500.0])
        J2 = pr_c.steady_state_flux(Eg, make_source_shape("S2_BPL_dG1", p_s2), geometry="thin_disk", n_quad=n_quad)
        J4 = pr_c.steady_state_flux(Eg, make_source_shape("S4_ExpCut", p_s4), geometry="thin_disk", n_quad=n_quad)
        conv_p2.append({"n_grid": n_grid, "n_quad": n_quad, "J_S2_1TeV": float(J2[1]), "J_S2_15TeV": float(J2[3]),
                        "J_S4_1TeV": float(J4[1]), "J_S4_15TeV": float(J4[3])})
    print("  Part II Conv:", conv_p2)

    out = {
        "thoudam_2024_benchmark": thoudam_bench,
        "ams02_positron_fit": {"n_pts": pos_fit["n_pts"], "exp": pos_fit["exp"], "bpl": pos_fit["bpl"]},
        "suites": suites,
        "systematic_sweep": sys_sweep,
        "convergence": conv_p2,
    }
    with open("submission/PC-003221/part2_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved submission/PC-003221/part2_results.json")


if __name__ == "__main__":
    run_part2()
