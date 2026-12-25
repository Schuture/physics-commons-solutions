#!/usr/bin/env python3
"""Main reproducible analysis for PC-014382:
Testing proton gluon EMT form factors across near-threshold J/psi and Upsilon(1S) photoproduction.

Produces:
  - results_summary.json  (all numbers, tables, covariances, convergence checks)
  - fig_gff_and_mass_profile.png
  - fig_breit_profiles.png
  - fig_amplitude_comparison.png
  - fig_upsilon_sensitivity.png
  - fig_bimodality_and_profile.png

Run with (1 CPU core, <4 GB RAM):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-014382 python3 submission/PC-014382/run_analysis.py
"""
import json, math, os, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import physics_models as pm

RNG = np.random.default_rng(20261225)
DATA = json.load(open(os.path.join(ROOT, "data", "jpsi_world_data.json")))
OUT_JSON = os.path.join(ROOT, "results_summary.json")

EXPS_ALL = ["GlueX23", "CLAS12_26", "Jpsi007_ee", "Jpsi007_mm"]


# ---------------------------------------------------------------------------
# Helpers: dataset packing, profiled normalization chi2, Poisson deviance, MCMC
# ---------------------------------------------------------------------------
def pack_jpsi(exps=EXPS_ALL, xi_cut=None):
    E_l, t_l, y_l, e_l, id_l = [], [], [], [], []
    scale_sig = []
    for idx, name in enumerate(exps):
        scale_sig.append(DATA["scale_uncertainties"][name])
        for r in DATA["differential"][name]:
            W = float(pm.W_from_Eg(r["E_mean"]))
            if xi_cut is not None and pm.xi_of(W, r["abs_t"], pm.M_J) <= xi_cut:
                continue
            E_l.append(r["E_mean"])
            t_l.append(r["abs_t"])
            y_l.append(r["dsdt"])
            e_l.append(r["err"])
            id_l.append(idx)
    E = np.array(E_l, dtype=float)
    W = pm.W_from_Eg(E)
    return {
        "E": E, "W": W,
        "abs_t": np.array(t_l, dtype=float),
        "y": np.array(y_l, dtype=float),
        "err": np.array(e_l, dtype=float),
        "grp": np.array(id_l, dtype=int),
        "names": list(exps),
        "scale_sig": np.array(scale_sig, dtype=float),
    }


def profiled_chi2(pred, y, err, grp, scale_sig, include_nuis=True):
    """Exact analytic profiling over multiplicative normalization nuisances nu_g ~ N(1, scale_sig_g^2)."""
    if not include_nuis:
        return float(np.sum(((pred - y) / err)**2)), np.ones(len(scale_sig))
    n_g = len(scale_sig)
    nu = np.ones(n_g)
    chi2 = 0.0
    w = 1.0 / (err * err)
    for g in range(n_g):
        m = (grp == g)
        if not np.any(m):
            continue
        p_g = pred[m]; y_g = y[m]; w_g = w[m]
        if np.isinf(scale_sig[g]):
            denom = np.sum(w_g * p_g * p_g)
            nu_g = np.sum(w_g * p_g * y_g) / denom if denom > 0 else 1.0
            nu[g] = nu_g
            chi2 += float(np.sum(w_g * (nu_g * p_g - y_g)**2))
        elif scale_sig[g] == 0:
            nu[g] = 1.0
            chi2 += float(np.sum(w_g * (p_g - y_g)**2))
        else:
            inv_s2 = 1.0 / (scale_sig[g]**2)
            denom = np.sum(w_g * p_g * p_g) + inv_s2
            numer = np.sum(w_g * p_g * y_g) + inv_s2
            nu_g = numer / denom if denom > 0 else 1.0
            nu[g] = nu_g
            chi2 += float(np.sum(w_g * (nu_g * p_g - y_g)**2) + ((nu_g - 1.0) / scale_sig[g])**2)
    return chi2, nu


def poisson_deviance(n_obs, lam0, scale_sig=None):
    """Exact profiled Poisson deviance 2 sum [n_obs ln(n_obs/(nu*lam0)) - (n_obs - nu*lam0)] + ((nu-1)/s)^2.
    For scale_sig=None -> nu=1 fixed; scale_sig=inf -> free norm; finite -> Gaussian prior.
    """
    n_obs = np.asarray(n_obs, dtype=float)
    lam0 = np.maximum(np.asarray(lam0, dtype=float), 1e-30)
    def dev_at(nu):
        lam = np.maximum(nu * lam0, 1e-30)
        pos = n_obs > 0
        val = 2.0 * float(np.sum(lam - n_obs) + np.sum(n_obs[pos] * np.log(n_obs[pos] / lam[pos])))
        if scale_sig is not None and np.isfinite(scale_sig) and scale_sig > 0:
            val += ((nu - 1.0) / scale_sig)**2
        return val
    if scale_sig is None or scale_sig == 0:
        return dev_at(1.0), 1.0
    if np.isinf(scale_sig):
        nu_opt = float(np.sum(n_obs) / np.sum(lam0)) if np.sum(lam0) > 0 else 1.0
        return dev_at(max(nu_opt, 1e-6)), max(nu_opt, 1e-6)
    res = minimize_scalar(dev_at, bounds=(0.01, 20.0), method="bounded")
    return float(res.fun), float(res.x)


def finite_diff_cov(fn_chi2, theta, bounds):
    k = len(theta)
    f0 = fn_chi2(theta)
    H = np.zeros((k, k))
    steps = []
    for i in range(k):
        lo, hi = bounds[i]
        h = max(1e-4, 1e-3 * max(abs(theta[i]), 0.1))
        if theta[i] - h < lo:
            h = min(h, 0.5 * (hi - theta[i]))
        if theta[i] + h > hi:
            h = min(h, 0.5 * (theta[i] - lo))
        steps.append(h)
    for i in range(k):
        ei = np.zeros(k); ei[i] = steps[i]
        fp = fn_chi2(theta + ei); fm = fn_chi2(theta - ei)
        H[i, i] = (fp - 2.0 * f0 + fm) / (steps[i]**2)
        for j in range(i + 1, k):
            ej = np.zeros(k); ej[j] = steps[j]
            fpp = fn_chi2(theta + ei + ej)
            fpm = fn_chi2(theta + ei - ej)
            fmp = fn_chi2(theta - ei + ej)
            fmm = fn_chi2(theta - ei - ej)
            H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4.0 * steps[i] * steps[j])
    ev = np.linalg.eigvalsh(H)
    try:
        cov = 2.0 * np.linalg.inv(H)
    except np.linalg.LinAlgError:
        cov = 2.0 * np.linalg.pinv(H)
    diag = np.diag(cov)
    errs = np.where(diag > 0, np.sqrt(np.maximum(0.0, diag)), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = cov / np.outer(errs, errs)
    cond = float(np.max(np.abs(ev)) / max(np.min(np.abs(ev)), 1e-16))
    return cov, errs, corr, ev, cond


def fisher_cov(model_vec_fn, theta, sigmas):
    k = len(theta)
    y0 = model_vec_fn(theta)
    J = np.zeros((len(y0), k))
    for i in range(k):
        h = max(1e-5, 1e-4 * max(abs(theta[i]), 0.1))
        ei = np.zeros(k); ei[i] = h
        J[:, i] = (model_vec_fn(theta + ei) - model_vec_fn(theta - ei)) / (2.0 * h)
    return J.T @ (J / (sigmas[:, None]**2))


def stretch_move_mcmc(logpost_batch, p0_center, p0_scale, bounds, n_walkers=32, n_steps=8000,
                      burn_frac=0.35, seed=42, a=2.0):
    """Vectorized Goodman-Weare (2010) affine-invariant ensemble sampler with split-Rhat and ESS."""
    rng = np.random.default_rng(seed)
    ndim = len(p0_center)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)
    pos = np.empty((n_walkers, ndim))
    for w in range(n_walkers):
        for _ in range(200):
            cand = np.clip(p0_center + p0_scale * rng.standard_normal(ndim), lo + 1e-6, hi - 1e-6)
            if np.isfinite(logpost_batch(cand[None, :])[0]):
                pos[w] = cand
                break
        else:
            pos[w] = np.clip(p0_center, lo + 1e-6, hi - 1e-6)
    lp = logpost_batch(pos)
    chain = np.empty((n_steps, n_walkers, ndim))
    acc = 0
    half = n_walkers // 2
    for s in range(n_steps):
        for grp_idx in (0, 1):
            active = np.arange(0, half) if grp_idx == 0 else np.arange(half, n_walkers)
            comp = np.arange(half, n_walkers) if grp_idx == 0 else np.arange(0, half)
            partners = rng.choice(comp, size=len(active), replace=True)
            u = rng.random(len(active))
            z = ((a - 1.0) * u + 1.0)**2 / a
            prop = pos[partners] + z[:, None] * (pos[active] - pos[partners])
            in_b = np.all((prop >= lo[None, :]) & (prop <= hi[None, :]), axis=1)
            if np.any(in_b):
                lpn = logpost_batch(prop[in_b])
                log_alpha = (ndim - 1.0) * np.log(z[in_b]) + lpn - lp[active[in_b]]
                accept = np.isfinite(lpn) & (np.log(rng.random(lpn.shape)) < log_alpha)
                idx_acc = active[in_b][accept]
                pos[idx_acc] = prop[in_b][accept]
                lp[idx_acc] = lpn[accept]
                acc += int(np.sum(accept))
        chain[s] = pos
    burn = int(n_steps * burn_frac)
    post = chain[burn:]
    n_keep = post.shape[0]
    m_half = n_keep // 2
    splits = np.concatenate([post[:m_half], post[m_half:2 * m_half]], axis=1)
    rhat, ess = [], []
    for d in range(ndim):
        X = splits[:, :, d]
        n, _ = X.shape
        W_var = np.mean(X.var(axis=0, ddof=1))
        B_var = n * np.var(X.mean(axis=0), ddof=1)
        var_hat = ((n - 1.0) / n) * W_var + (1.0 / n) * B_var
        rhat.append(float(np.sqrt(var_hat / W_var)) if W_var > 0 else 1.0)
        fl = post[:, :, d]
        ac_sum = 0.0
        for wi in range(n_walkers):
            x = fl[:, wi] - fl[:, wi].mean()
            vx = np.var(x)
            if vx <= 0:
                continue
            f = np.fft.rfft(x, n=2 * len(x))
            ac = np.fft.irfft(f * np.conj(f))[:len(x)] / (len(x) * vx)
            tau = 1.0
            for lag in range(1, min(len(ac), 300)):
                if ac[lag] <= 0:
                    break
                tau += 2.0 * ac[lag]
                if lag >= 5.0 * tau:
                    break
            ac_sum += tau
        ess.append(float(n_keep * n_walkers / max(1.0, ac_sum / n_walkers)))
    flat = post.reshape(-1, ndim)
    return flat, {
        "acc_frac": round(acc / (n_steps * n_walkers), 4),
        "rhat": [round(x, 4) for x in rhat],
        "ess": [round(x, 1) for x in ess],
        "n_samples": int(flat.shape[0]),
    }


def summarize_samples(flat, names):
    out = {}
    for i, nm in enumerate(names):
        q16, q50, q84, q05, q95 = np.percentile(flat[:, i], [15.865, 50.0, 84.135, 5.0, 95.0])
        out[nm] = {
            "median": round(float(q50), 4),
            "mean": round(float(np.mean(flat[:, i])), 4),
            "std": round(float(np.std(flat[:, i])), 4),
            "ci68": [round(float(q16), 4), round(float(q84), 4)],
            "ci90": [round(float(q05), 4), round(float(q95), 4)],
            "half68": round(float(0.5 * (q84 - q16)), 4),
        }
    return out


# ---------------------------------------------------------------------------
# Part A: Unit tests & reproduction of published benchmarks
# ---------------------------------------------------------------------------
def part_a_verification():
    res = {}
    kin = {}
    for name, MV in [("J/psi", pm.M_J), ("Upsilon(1S)", pm.M_Y)]:
        W_th = pm.M_N + MV
        t_th = pm.M_N * MV**2 / (pm.M_N + MV)
        xi_th = float(pm.xi_of(W_th, t_th, MV))
        eta_th = float(pm.eta_of(W_th, t_th, MV))
        rhs = 4.0 * pm.M_N**2 * xi_th**2 / (1.0 - xi_th**2)
        dp2 = float(pm.delta_perp2(W_th, t_th, MV))
        kin[name] = {
            "W_th_GeV": round(W_th, 4),
            "Eg_th_GeV": round(float(pm.Eg_from_W(W_th)), 4),
            "abs_t_th_GeV2": round(t_th, 4),
            "xi_th": round(xi_th, 5),
            "eta_th": round(eta_th, 5),
            "lever_arm_D_minus_B": round(xi_th**2 / (1.0 - xi_th**2), 4),
            "identity_residual": float(abs(t_th - rhs)),
            "delta_perp2_th": float(dp2),
        }
    res["kinematic_identities"] = kin

    as_conv = []
    for rtol in [1e-5, 1e-7, 1e-9, 1e-11, 1e-13]:
        vals = {str(mu): pm.alpha_s_2loop_exact(mu, rtol=rtol) for mu in [1.27, 1.50, 2.0, 4.18, 4.73]}
        as_conv.append({"rtol": rtol, **vals})
    res["alpha_s_convergence"] = as_conv

    emt_check = {}
    for nf, mu_hi in [(3, 1.2), (4, 4.0), (5, 1e8)]:
        E = pm._emt_matrix_nf(2.0, mu_hi, nf) if nf == 5 else pm.emt_evolution_matrix(2.0, mu_hi)
        col_sums = E.sum(axis=0).tolist()
        emt_check[f"nf{nf}_mu{mu_hi}"] = {
            "col_sums": [round(x, 12) for x in col_sums],
            "E11_nf5_mu1e8": round(float(pm._emt_matrix_nf(2.0, 1e8, 5)[1, 1]), 5) if nf == 5 else None,
            "asym_Ag_nf5_exact_16_over_31": round(16.0 / 31.0, 5) if nf == 5 else None,
            "CT18_Ag_nf5_mu1e8": round(float((pm._emt_matrix_nf(2.0, 1e8, 5) @ np.array([0.586, 0.414]))[1]), 5) if nf == 5 else None,
        }
    v_ct18 = {}
    for mu in [1.0, 1.27, 1.50, 2.0, 3.097, 4.18, 4.73, 9.46]:
        E = pm.emt_evolution_matrix(2.0, mu)
        aq, ag = E @ np.array([0.586, 0.414])
        v_ct18[f"mu={mu}"] = {"Aq0": round(float(aq), 4), "Ag0": round(float(ag), 4), "sum": round(float(aq + ag), 12)}
    res["emt_evolution_check"] = {"invariance": emt_check, "CT18_trajectory": v_ct18}

    wc = {}
    cq0_c, cg0_c, a_c = pm.nlo_wilson_coeffs(1.5, 1.5)
    cref = a_c * cg0_c
    for muF in [1.0, 1.27, 1.5, 2.0, 2.5, 3.0]:
        cq, cg, aF = pm.nlo_wilson_coeffs(1.5, muF)
        E = pm.emt_evolution_matrix(1.5, muF)
        ceff_q = aF * (cq * E[0, 0] + cg * E[1, 0])
        ceff_g = aF * (cq * E[0, 1] + cg * E[1, 1])
        wc[f"c_muF={muF}"] = {"Cg_evo_rel": round(float(ceff_g / cref), 4), "Cq_evo_rel": round(float(ceff_q / cref), 4), "alpha_s": round(aF, 4)}
    cq0_b, cg0_b, a_b = pm.nlo_wilson_coeffs(4.73, 4.73)
    wc["b_muF=4.73"] = {"Cg": round(cg0_b, 4), "Cq": round(cq0_b, 4), "Cq_over_Cg": round(cq0_b / cg0_b, 4), "alpha_s": round(a_b, 4)}
    wc["c_muF=1.50"] = {"Cg": round(cg0_c, 4), "Cq": round(cq0_c, 4), "Cq_over_Cg": round(cq0_c / cg0_c, 4), "alpha_s": round(a_c, 4)}
    res["nlo_wilson_coeffs"] = wc

    ft_checks = {}
    for pA, pC in [(2, 2), (2, 3), (3, 3)]:
        Ag0, mA, Cg0, mC = 0.414, 1.575, -0.45, 1.12
        norm_A = quad(lambda r: 4 * np.pi * r**2 * pm.breit_densities_gluon(r, Ag0, mA, 0.0, mC, pA, pC)[0], 0, 15, limit=200)[0]
        r2_num = quad(lambda r: 4 * np.pi * r**4 * pm.breit_densities_gluon(r, Ag0, mA, Cg0, mC, pA, pC)[0], 0, 15, limit=200)[0] / (pm.M_N * Ag0)
        r_m_ana, _ = pm.radii_gluon(Ag0, mA, Cg0, pA=pA)
        von_laue = quad(lambda r: r**2 * pm.breit_densities_gluon(r, Ag0, mA, Cg0, mC, pA, pC)[1], 0, 15, limit=200)[0]
        ft_checks[f"({pA},{pC})"] = {
            "norm_err": float(abs(norm_A / (pm.M_N * Ag0) - 1.0)),
            "rm_num_fm": round(float(np.sqrt(r2_num)), 6),
            "rm_ana_fm": round(float(r_m_ana), 6),
            "von_laue_GeV": float(von_laue),
        }
    res["breit_ft_checks"] = ft_checks

    benches = {}
    d_ee = pack_jpsi(["Jpsi007_ee"])
    Ag0 = 0.414
    def fit_bench(ds, model_fn, x0, bounds, include_nuis=False):
        def c2(th):
            p = model_fn(ds, th)
            return profiled_chi2(p, ds["y"], ds["err"], ds["grp"], ds["scale_sig"], include_nuis=include_nuis)[0]
        r = minimize(c2, x0, method="Nelder-Mead", options={"maxiter": 10000, "xatol": 1e-6, "fatol": 1e-7})
        r = minimize(c2, np.clip(r.x, [b[0] + 1e-4 for b in bounds], [b[1] - 1e-4 for b in bounds]),
                     method="L-BFGS-B", bounds=bounds)
        _, errs, _, _, _ = finite_diff_cov(c2, r.x, bounds)
        ndf = len(ds["y"]) - len(x0)
        return {"chi2_ndf": round(float(r.fun / ndf), 4), "ndf": int(ndf),
                "params": [round(float(x), 4) for x in r.x],
                "errs": [round(float(x), 4) if np.isfinite(x) else None for x in errs]}

    benches["Duran23_MZ_tripole"] = fit_bench(
        d_ee, lambda ds, th: pm.dsdt_MZ(ds["W"], ds["abs_t"], pm.multipole(ds["abs_t"], Ag0, th[0], 3),
                                        pm.multipole(ds["abs_t"], th[1], th[2], 3), Ag0),
        [1.575, -0.45, 1.12], [(0.2, 6.0), (-5.0, 2.0), (0.2, 6.0)]
    )
    benches["Duran23_MZ_published"] = {"chi2_ndf": 0.925, "params": [1.575, -0.45, 1.12], "errs": [0.059, 0.132, 0.21]}
    benches["Duran23_GPD_preErr"] = fit_bench(
        d_ee, lambda ds, th: pm.dsdt_GPD_LO(ds["W"], ds["abs_t"], pm.multipole(ds["abs_t"], Ag0, th[0], 3),
                                            pm.multipole(ds["abs_t"], th[1], th[2], 3), fac4=False, Cbar=1.0, alpha_s_val=0.30),
        [2.71, -0.20, 1.28], [(0.2, 6.0), (-5.0, 2.0), (0.2, 6.0)]
    )
    benches["Duran23_GPD_published"] = {"chi2_ndf": 0.924, "params": [2.71, -0.20, 1.28], "errs": [0.19, 0.11, 0.50]}

    d_eg = pack_jpsi(["Jpsi007_ee", "GlueX23"], xi_cut=0.4)
    benches["GJLY23_GPD_xi04"] = fit_bench(
        d_eg, lambda ds, th: pm.dsdt_GPD_LO(ds["W"], ds["abs_t"], pm.multipole(ds["abs_t"], Ag0, th[0], 3),
                                            pm.multipole(ds["abs_t"], th[1], th[2], 3), fac4=True, Cbar=1.0, alpha_s_val=0.30),
        [2.07, -1.20, 0.91], [(0.2, 6.0), (-10.0, 2.0), (0.2, 6.0)]
    )
    benches["GJLY23_published"] = {"params": [2.07, -1.2, 0.91], "errs": [0.05, 0.4, 0.10]}

    d_cl_g = pack_jpsi(["Jpsi007_ee", "GlueX23", "CLAS12_26"], xi_cut=0.4)
    benches["CLAS12_GPD_xi04"] = fit_bench(
        d_cl_g, lambda ds, th: pm.dsdt_GPD_LO(ds["W"], ds["abs_t"], pm.multipole(ds["abs_t"], Ag0, th[0], 3),
                                              pm.multipole(ds["abs_t"], th[1], th[2], 3), fac4=True, Cbar=1.0, alpha_s_val=0.30),
        [2.08, -1.32, 0.88], [(0.2, 6.0), (-10.0, 2.0), (0.2, 6.0)]
    )
    benches["CLAS12_GPD_published"] = {"chi2_ndf": 1.37, "params": [2.08, -1.32, 0.88], "errs": [0.06, 0.52, 0.12]}

    d_cl_m = pack_jpsi(["Jpsi007_ee", "GlueX23", "CLAS12_26"])
    benches["CLAS12_MZ_all"] = fit_bench(
        d_cl_m, lambda ds, th: pm.dsdt_MZ(ds["W"], ds["abs_t"], pm.multipole(ds["abs_t"], Ag0, th[0], 3),
                                          pm.multipole(ds["abs_t"], th[1], th[2], 3), Ag0),
        [1.70, -0.38, 1.38], [(0.2, 6.0), (-5.0, 2.0), (0.2, 6.0)]
    )
    benches["CLAS12_MZ_published"] = {"chi2_ndf": 1.05, "params": [1.70, -0.38, 1.38], "errs": [0.032, 0.03, 0.09]}
    res["published_benchmarks"] = benches

    # Exact M-Z normalization audit & asymptotic s->inf ratios
    mz_audit = {
        "NE2_J_MZ": round(pm.NE2_J_MZ, 4),
        "NE2_Y_MZ_ALG": round(pm.NE2_Y_MZ_ALG, 6),
        "NE2_Y_MZ_LIT": round(pm.NE2_Y_MZ_LIT, 4),
        "LIT_over_ALG_factor": round(pm.NE2_Y_MZ_LIT / pm.NE2_Y_MZ_ALG, 2),
        "asymptotic_s_inf_MZ_over_GPD_LO_J_as030": round(float(
            pm.dsdt_MZ(1000.0, 0.0, 0.414, 0.0, 0.414, pm.M_J, pm.NE2_J_MZ) /
            pm.dsdt_GPD_LO(1000.0, 0.0, 0.414, 0.0, 0.0, pm.M_J, pm.E_C, pm.PSI2_J, 0.30, 1.0)
        ), 4),
        "asymptotic_s_inf_MZ_over_GPD_LO_Y_asMb": round(float(
            pm.dsdt_MZ(1000.0, 0.0, 0.414, 0.0, 0.414, pm.M_Y, pm.NE2_Y_MZ_ALG) /
            pm.dsdt_GPD_LO(1000.0, 0.0, 0.414, 0.0, 0.0, pm.M_Y, pm.E_B, pm.PSI2_Y, pm.alpha_s_2loop(pm.M_B_POLE), 1.0)
        ), 4),
        "asymptotic_s_inf_MZ_over_GPD_LO_Y_common_as030": round(float(
            pm.dsdt_MZ(1000.0, 0.0, 0.414, 0.0, 0.414, pm.M_Y, pm.NE2_Y_MZ_ALG) /
            pm.dsdt_GPD_LO(1000.0, 0.0, 0.414, 0.0, 0.0, pm.M_Y, pm.E_B, pm.PSI2_Y, 0.30, 1.0)
        ), 4),
        "alpha_s_mb_473": round(float(pm.alpha_s_2loop(pm.M_B_POLE)), 5),
        "alpha_s_running_factor_030_over_asMb_sq": round(float((0.30 / pm.alpha_s_2loop(pm.M_B_POLE))**2), 4),
        "high_W_check_t_min": [],
    }
    hps = DATA["lattice_mu2GeV"]["HPS24_dipole"]
    for W in [10.6, 12.0, 15.0, 20.0, 25.0, 50.0, 100.0]:
        tlo, _ = pm.t_bounds(W, pm.M_Y)
        Ag3 = pm.multipole(tlo, Ag0, 1.641, 3); Cg3 = pm.multipole(tlo, -0.483, 1.070, 3)
        Ag2 = pm.multipole(tlo, Ag0, 1.262, 2)
        Aq2 = pm.multipole(tlo, 1.0 - Ag0, hps["m_Aq"][0], 2)
        Cq3 = pm.multipole(tlo, hps["C_q_0"][0], hps["m_Cq"][0], 3)
        mz_audit["high_W_check_t_min"].append({
            "W": W, "xi": round(float(pm.xi_of(W, tlo, pm.M_Y)), 3),
            "abs_t_min": round(float(tlo), 4),
            "MZ_alg": float(f"{pm.dsdt_MZ(W, tlo, Ag3, Cg3, Ag0, pm.M_Y, pm.NE2_Y_MZ_ALG):.3e}"),
            "MZ_lit": float(f"{pm.dsdt_MZ(W, tlo, Ag3, Cg3, Ag0, pm.M_Y, pm.NE2_Y_MZ_LIT):.3e}"),
            "GPD_LO": float(f"{pm.dsdt_GPD_LO(W, tlo, Ag3, Cg3, 0.0, pm.M_Y, pm.E_B, pm.PSI2_Y, pm.alpha_s_2loop(pm.M_B_POLE), 1.0):.3e}"),
            "GPD_NLO": float(f"{pm.dsdt_GPD_NLO(W, tlo, Ag2, Cg3, Aq2, Cq3, MV=pm.M_Y, eQ=pm.E_B, psi2=pm.PSI2_Y, mQ=4.73, muF=4.73, mu0=2.0):.3e}"),
        })
    res["mz_normalization_and_high_W"] = mz_audit
    return res


# ---------------------------------------------------------------------------
# Part B: World near-threshold J/psi fits (202 pts), bimodality & NLO profiles
# ---------------------------------------------------------------------------
def fit_jpsi_model(ds, model_kind, pA=3, pC=3, Ag0=0.414, include_nuis=True,
                   mu0=2.0, m_c=pm.M_C_POLE, muF=None, cff_th_frac=0.0,
                   x0=None, bounds=None, extra_starts=None):
    lat_hps = DATA["lattice_mu2GeV"]["HPS24_dipole"]
    if muF is None:
        muF = m_c

    def predict(th, ds_in=ds):
        mA, Cg0, mC = th[0], th[1], th[2]
        Ag = pm.multipole(ds_in["abs_t"], Ag0, mA, pA)
        Cg = pm.multipole(ds_in["abs_t"], Cg0, mC, pC)
        if model_kind == "MZ":
            return pm.dsdt_MZ(ds_in["W"], ds_in["abs_t"], Ag, Cg, Ag0, MV=pm.M_J, Ne2=pm.NE2_J_MZ)
        elif model_kind == "GPD_LO_legacy":
            return pm.dsdt_GPD_LO(ds_in["W"], ds_in["abs_t"], Ag, Cg, MV=pm.M_J, eQ=pm.E_C, psi2=pm.PSI2_J,
                                  alpha_s_val=0.30, Cbar=1.0, fac4=True)
        elif model_kind == "GPD_NLO":
            Aq = pm.multipole(ds_in["abs_t"], 1.0 - Ag0, lat_hps["m_Aq"][0], 2)
            Cq = pm.multipole(ds_in["abs_t"], lat_hps["C_q_0"][0], lat_hps["m_Cq"][0], 3)
            return pm.dsdt_GPD_NLO(ds_in["W"], ds_in["abs_t"], Ag, Cg, Aq, Cq,
                                   MV=pm.M_J, eQ=pm.E_C, psi2=pm.PSI2_J, mQ=m_c, muF=muF, mu0=mu0, evolve=True)
        raise ValueError(model_kind)

    if bounds is None:
        bounds = [(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0)]
    if x0 is None:
        x0 = [1.7, -0.4, 1.3] if model_kind == "MZ" else [2.0, -1.0, 0.9]

    def chi2_fn(th):
        p = predict(th)
        eff_err = np.hypot(ds["err"], 2.0 * cff_th_frac * np.abs(p)) if cff_th_frac > 0 else ds["err"]
        c2, _ = profiled_chi2(p, ds["y"], eff_err, ds["grp"], ds["scale_sig"], include_nuis=include_nuis)
        return c2

    starts = [x0]
    if extra_starts is not None:
        starts.extend(extra_starts)
    else:
        for mA_s in [1.2, 1.7, 2.1, 2.6]:
            if bounds[0][0] < mA_s < bounds[0][1]:
                for C0_s in [-0.3, -1.0]:
                    starts.append([mA_s, C0_s, 1.0 if C0_s < -0.5 else 2.0])
    best = None
    for st in starts:
        r = minimize(chi2_fn, st, method="Nelder-Mead", options={"maxiter": 6000})
        xc = np.clip(r.x, [b[0] + 1e-4 for b in bounds], [b[1] - 1e-4 for b in bounds])
        r2 = minimize(chi2_fn, xc, method="L-BFGS-B", bounds=bounds)
        if best is None or r2.fun < best.fun:
            best = r2
    p_best = predict(best.x)
    eff_err = np.hypot(ds["err"], 2.0 * cff_th_frac * np.abs(p_best)) if cff_th_frac > 0 else ds["err"]
    c2_data, nu_best = profiled_chi2(p_best, ds["y"], eff_err, ds["grp"], ds["scale_sig"], include_nuis=include_nuis)
    cov, errs, _, ev, cond = finite_diff_cov(chi2_fn, best.x, bounds)
    ndf = len(ds["y"]) - len(best.x)
    rm, rs = pm.radii_gluon(Ag0, best.x[0], best.x[1], pA=pA)
    try:
        L = np.linalg.cholesky(cov + 1e-10 * np.eye(len(best.x)))
        dr = best.x[None, :] + RNG.standard_normal((5000, len(best.x))) @ L.T
        ok = (dr[:, 0] > 0.2) & (dr[:, 2] > 0.2)
        rms, rss = pm.radii_gluon(Ag0, dr[ok, 0], dr[ok, 1], pA=pA)
        rm_err = float(np.std(rms)); rs_err = float(np.std(rss))
    except np.linalg.LinAlgError:
        rm_err = rs_err = None
    return {
        "model": model_kind,
        "pA": pA, "pC": pC, "N": int(len(ds["y"])), "ndf": int(ndf),
        "chi2_data_plus_nuis": round(float(c2_data), 3),
        "chi2_ndf": round(float(c2_data / max(ndf, 1)), 4),
        "nuis_best": {ds["names"][i]: round(float(nu_best[i]), 4) for i in range(len(ds["names"]))},
        "params": [round(float(x), 4) for x in best.x],
        "errs": [round(float(x), 4) if np.isfinite(x) else None for x in errs],
        "cov": [[round(float(v), 6) for v in row] for row in cov],
        "eigvals_H": [float(f"{x:.3e}") for x in ev],
        "cond_H": float(f"{cond:.3e}"),
        "r_m_g_fm": round(float(rm), 4), "r_m_g_err": round(rm_err, 4) if rm_err is not None else None,
        "r_s_g_fm": round(float(rs), 4), "r_s_g_err": round(rs_err, 4) if rs_err is not None else None,
    }


def part_b_jpsi_world():
    res = {}
    Ag0 = 0.414
    d_all = pack_jpsi(EXPS_ALL)
    d_4 = pack_jpsi(EXPS_ALL, xi_cut=0.4)
    d_45 = pack_jpsi(EXPS_ALL, xi_cut=0.45)
    d_5 = pack_jpsi(EXPS_ALL, xi_cut=0.5)
    d_exact = pack_jpsi(["GlueX23", "CLAS12_26"])
    d_exact_4 = pack_jpsi(["GlueX23", "CLAS12_26"], xi_cut=0.4)
    d_eg_4 = pack_jpsi(["Jpsi007_ee", "GlueX23"], xi_cut=0.4)
    d_cl_4 = pack_jpsi(["Jpsi007_ee", "GlueX23", "CLAS12_26"], xi_cut=0.4)

    res["datasets"] = {
        "all_4_exp_N": len(d_all["y"]),
        "xi_gt_04_N": len(d_4["y"]),
        "xi_gt_045_N": len(d_45["y"]),
        "xi_gt_05_N": len(d_5["y"]),
        "exact_tables_only_N": len(d_exact["y"]),
        "exact_tables_xi04_N": len(d_exact_4["y"]),
    }

    fits = {}
    fits["MZ_33_all4"] = fit_jpsi_model(d_all, "MZ", pA=3, pC=3)
    fits["MZ_23_all4"] = fit_jpsi_model(d_all, "MZ", pA=2, pC=3)
    fits["MZ_33_all4_free_nuis"] = fit_jpsi_model({**d_all, "scale_sig": np.array([np.inf] * 4)}, "MZ", pA=3, pC=3)
    fits["MZ_33_exact_tables"] = fit_jpsi_model(d_exact, "MZ", pA=3, pC=3)
    fits["MZ_33_xi04"] = fit_jpsi_model(d_4, "MZ", pA=3, pC=3)

    # GPD-LO (3,3) both modes explicitly!
    fits["GPD_LO_33_xi04_Mode1"] = fit_jpsi_model(d_4, "GPD_LO_legacy", pA=3, pC=3,
                                                  x0=[2.10, -1.05, 0.95], bounds=[(1.5, 2.35), (-8.0, 2.0), (0.3, 5.0)], extra_starts=[])
    fits["GPD_LO_33_xi04_Mode2"] = fit_jpsi_model(d_4, "GPD_LO_legacy", pA=3, pC=3,
                                                  x0=[2.61, -0.315, 2.20], bounds=[(2.35, 3.5), (-8.0, 2.0), (0.3, 5.0)], extra_starts=[])
    fits["GPD_LO_33_xi045"] = fit_jpsi_model(d_45, "GPD_LO_legacy", pA=3, pC=3)
    fits["GPD_LO_33_xi05"] = fit_jpsi_model(d_5, "GPD_LO_legacy", pA=3, pC=3)
    fits["GPD_LO_33_all4"] = fit_jpsi_model(d_all, "GPD_LO_legacy", pA=3, pC=3)
    fits["GPD_LO_23_xi04"] = fit_jpsi_model(d_4, "GPD_LO_legacy", pA=2, pC=3)
    fits["GPD_LO_33_exact_xi04"] = fit_jpsi_model(d_exact_4, "GPD_LO_legacy", pA=3, pC=3)

    # GPD-NLO (2,3) and (3,3)
    fits["GPD_NLO_23_xi04_noThErr"] = fit_jpsi_model(d_4, "GPD_NLO", pA=2, pC=3, cff_th_frac=0.0,
                                                     x0=[1.70, -0.47, 1.00], extra_starts=[[1.65, -0.7, 0.85]])
    fits["GPD_NLO_23_exact_xi04"] = fit_jpsi_model(d_exact_4, "GPD_NLO", pA=2, pC=3, cff_th_frac=0.0,
                                                   x0=[1.70, -0.47, 1.00], extra_starts=[[1.65, -0.7, 0.85]])
    fits["GPD_NLO_23_xi05_noThErr"] = fit_jpsi_model(d_5, "GPD_NLO", pA=2, pC=3, cff_th_frac=0.0)
    fits["GPD_NLO_23_xi04_40pctCFF"] = fit_jpsi_model(d_4, "GPD_NLO", pA=2, pC=3, cff_th_frac=0.40)
    fits["GPD_NLO_33_xi04_noThErr"] = fit_jpsi_model(d_4, "GPD_NLO", pA=3, pC=3, cff_th_frac=0.0)
    fits["GPD_NLO_23_xi04_muF_MJ"] = fit_jpsi_model(d_4, "GPD_NLO", pA=2, pC=3, m_c=1.50, muF=pm.M_J,
                                                    x0=[1.60, -0.85, 0.92], extra_starts=[[1.65, -0.6, 1.05]])
    fits["GPD_NLO_23_xi04_muF_127"] = fit_jpsi_model(d_4, "GPD_NLO", pA=2, pC=3, m_c=1.27, muF=1.27)
    res["fits"] = fits

    # Bimodality documentation across datasets & 1D profile-chi2 curves
    bimod = {"modes_by_dataset": [], "profile_GLO_33_d4": [], "profile_GNLO_23_d4_mu15": [], "profile_GNLO_23_d4_muMJ": []}
    for dname, ds, nuis in [
        ("ee+GX23_noNuis", d_eg_4, False),
        ("ee+GX23+CL12_noNuis", d_cl_4, False),
        ("ee+GX23+CL12_nuis", d_cl_4, True),
        ("all4_xi04_noNuis", d_4, False),
        ("all4_xi04_nuis", d_4, True),
        ("all4_noXiCut_nuis", d_all, True),
    ]:
        def c2(th):
            p = pm.dsdt_GPD_LO(ds["W"], ds["abs_t"], pm.multipole(ds["abs_t"], Ag0, th[0], 3),
                               pm.multipole(ds["abs_t"], th[1], th[2], 3), alpha_s_val=0.30, Cbar=1.0, fac4=True)
            return profiled_chi2(p, ds["y"], ds["err"], ds["grp"], ds["scale_sig"], nuis)[0]
        r1 = minimize(c2, [2.09, -1.20, 0.91], method="L-BFGS-B", bounds=[(1.5, 2.35), (-6.0, 1.0), (0.3, 5.0)])
        r2 = minimize(c2, [2.61, -0.315, 2.20], method="L-BFGS-B", bounds=[(2.35, 3.5), (-6.0, 1.0), (0.3, 5.0)])
        ndf = len(ds["y"]) - 3
        rm1, rs1 = pm.radii_gluon(Ag0, r1.x[0], r1.x[1], pA=3)
        rm2, rs2 = pm.radii_gluon(Ag0, r2.x[0], r2.x[1], pA=3)
        bimod["modes_by_dataset"].append({
            "dataset": dname, "N": len(ds["y"]),
            "M1_params": [round(float(x), 3) for x in r1.x], "M1_chi2": round(float(r1.fun), 2),
            "M1_chi2_ndf": round(float(r1.fun / ndf), 3), "M1_rm_fm": round(float(rm1), 3),
            "M2_params": [round(float(x), 3) for x in r2.x], "M2_chi2": round(float(r2.fun), 2),
            "M2_chi2_ndf": round(float(r2.fun / ndf), 3), "M2_rm_fm": round(float(rm2), 3),
            "dchi2_M2_minus_M1": round(float(r2.fun - r1.fun), 2),
        })

    def c2_glo_d4(th):
        p = pm.dsdt_GPD_LO(d_4["W"], d_4["abs_t"], pm.multipole(d_4["abs_t"], Ag0, th[0], 3),
                           pm.multipole(d_4["abs_t"], th[1], th[2], 3), alpha_s_val=0.30, Cbar=1.0, fac4=True)
        return profiled_chi2(p, d_4["y"], d_4["err"], d_4["grp"], d_4["scale_sig"], True)[0]
    for mA in np.round(np.linspace(1.50, 3.10, 33), 3):
        best = (1e9, None)
        for C0_i, mC_i in [(-1.2, 0.9), (-0.5, 1.4), (-0.31, 2.2)]:
            rr = minimize(lambda z: c2_glo_d4([mA, z[0], z[1]]), [C0_i, mC_i], method="L-BFGS-B", bounds=[(-6.0, 1.0), (0.3, 5.0)])
            if rr.fun < best[0]:
                best = (rr.fun, rr.x)
        bimod["profile_GLO_33_d4"].append({"m_A": float(mA), "chi2": round(float(best[0]), 2),
                                            "C_g0": round(float(best[1][0]), 3), "m_C": round(float(best[1][1]), 3)})

    hps = DATA["lattice_mu2GeV"]["HPS24_dipole"]
    for muF, key in [(1.50, "profile_GNLO_23_d4_mu15"), (pm.M_J, "profile_GNLO_23_d4_muMJ")]:
        def c2_nlo(th):
            Ag = pm.multipole(d_4["abs_t"], Ag0, th[0], 2)
            Cg = pm.multipole(d_4["abs_t"], th[1], th[2], 3)
            Aq = pm.multipole(d_4["abs_t"], 1.0 - Ag0, hps["m_Aq"][0], 2)
            Cq = pm.multipole(d_4["abs_t"], hps["C_q_0"][0], hps["m_Cq"][0], 3)
            p = pm.dsdt_GPD_NLO(d_4["W"], d_4["abs_t"], Ag, Cg, Aq, Cq, MV=pm.M_J, eQ=pm.E_C, psi2=pm.PSI2_J, mQ=1.50, muF=muF, mu0=2.0)
            return profiled_chi2(p, d_4["y"], d_4["err"], d_4["grp"], d_4["scale_sig"], True)[0]
        for mA in [0.55, 0.65, 0.80, 1.00, 1.20, 1.40, 1.50, 1.58, 1.63, 1.68, 1.72, 1.78, 1.85, 2.00, 2.20, 2.50]:
            best = (1e9, None)
            for C0_i, mC_i in [(-0.06, 2.7), (-0.5, 1.0), (-1.4, 0.75), (-0.25, 2.3)]:
                rr = minimize(lambda z: c2_nlo([mA, z[0], z[1]]), [C0_i, mC_i], method="L-BFGS-B", bounds=[(-6.0, 1.0), (0.3, 5.0)])
                if rr.fun < best[0]:
                    best = (rr.fun, rr.x)
            bimod[key].append({"m_A": float(mA), "chi2": round(float(best[0]), 2),
                               "C_g0": round(float(best[1][0]), 3), "m_C": round(float(best[1][1]), 3)})
    res["bimodality_and_profiles"] = bimod

    # Lattice direct tests (no tuning)
    phs = DATA["lattice_mu2GeV"]["PHS22_tripole"]
    lat_tests = {}
    for label, dset in [("all4", d_all), ("xi04", d_4), ("xi05", d_5)]:
        Ag_p = pm.multipole(dset["abs_t"], 0.414, phs["m_Ag"][0], 3)
        Cg_p = pm.multipole(dset["abs_t"], phs["C_g_0"][0], phs["m_Cg"][0], 3)
        Ag_h = pm.multipole(dset["abs_t"], 0.414, hps["m_Ag"][0], 2)
        Cg_h = pm.multipole(dset["abs_t"], hps["C_g_0"][0], hps["m_Cg"][0], 2)
        Aq_h = pm.multipole(dset["abs_t"], 0.586, hps["m_Aq"][0], 2)
        Cq_h = pm.multipole(dset["abs_t"], hps["C_q_0"][0], hps["m_Cq"][0], 2)
        p_mz = pm.dsdt_MZ(dset["W"], dset["abs_t"], Ag_p, Cg_p, 0.414)
        p_glo = pm.dsdt_GPD_LO(dset["W"], dset["abs_t"], Ag_p, Cg_p, alpha_s_val=0.30, Cbar=1.0)
        p_gnlo = pm.dsdt_GPD_NLO(dset["W"], dset["abs_t"], Ag_h, Cg_h, Aq_h, Cq_h, mQ=1.50, muF=1.50, mu0=2.0)
        p_gnlo_MJ = pm.dsdt_GPD_NLO(dset["W"], dset["abs_t"], Ag_h, Cg_h, Aq_h, Cq_h, mQ=1.50, muF=pm.M_J, mu0=2.0)
        c2_mz, _ = profiled_chi2(p_mz, dset["y"], dset["err"], dset["grp"], dset["scale_sig"])
        c2_glo, _ = profiled_chi2(p_glo, dset["y"], dset["err"], dset["grp"], dset["scale_sig"])
        c2_gnlo, _ = profiled_chi2(p_gnlo, dset["y"], dset["err"], dset["grp"], dset["scale_sig"])
        c2_gnlo_mj, _ = profiled_chi2(p_gnlo_MJ, dset["y"], dset["err"], dset["grp"], dset["scale_sig"])
        c2_gnlo_sh, _ = profiled_chi2(p_gnlo, dset["y"], dset["err"], dset["grp"], np.array([np.inf] * 4))
        n = len(dset["y"])
        lat_tests[label] = {
            "N": n,
            "MZ_PHS22_chi2_ndf": round(c2_mz / n, 3),
            "GPD_LO_PHS22_chi2_ndf": round(c2_glo / n, 3),
            "GPD_NLO_HPS24_mc15_chi2_ndf": round(c2_gnlo / n, 3),
            "GPD_NLO_HPS24_mc15_med_data_over_pred": round(float(np.median(dset["y"] / p_gnlo)), 3),
            "GPD_NLO_HPS24_muMJ_chi2_ndf": round(c2_gnlo_mj / n, 3),
            "GPD_NLO_HPS24_muMJ_med_data_over_pred": round(float(np.median(dset["y"] / p_gnlo_MJ)), 3),
            "GPD_NLO_HPS24_shape_only_chi2_ndf": round(c2_gnlo_sh / n, 3),
        }
    res["lattice_direct_tests"] = lat_tests

    # Rosenbluth energy-independence check
    ros = []
    for tlo, thi in [(0.5, 0.9), (0.9, 1.3), (1.3, 1.8), (1.8, 2.5), (2.5, 3.5)]:
        m = (d_all["abs_t"] >= tlo) & (d_all["abs_t"] < thi)
        if np.sum(m) < 6:
            continue
        xi_v = pm.xi_of(d_all["W"][m], d_all["abs_t"][m], pm.M_J)
        eta_v = pm.eta_of(d_all["W"][m], d_all["abs_t"][m], pm.M_J)
        pref_g = pm._gpd_prefactor(d_all["W"][m], pm.M_J, pm.E_C, pm.PSI2_J, 0.30)
        sig_R_g = d_all["y"][m] * xi_v**4 / (4.0 * pref_g)
        err_R_g = d_all["err"][m] * xi_v**4 / (4.0 * pref_g)
        s_m = d_all["W"][m]**2; t_m = -d_all["abs_t"][m]
        pref_mz = pm.NE2_J_MZ / (64 * np.pi * (s_m - pm.M_N**2)**2) * pm.F_MZ(s_m, t_m, pm.M_J, pm.M_N) * (-2 * t_m + 8 * pm.M_N**2) / (4 * pm.M_N**2)
        sig_R_mz = d_all["y"][m] / pref_mz
        err_R_mz = d_all["err"][m] / pref_mz
        for tag, x_var, sr, er in [("GPD", xi_v**2, sig_R_g, err_R_g), ("MZ", eta_v**2, sig_R_mz, err_R_mz)]:
            w = 1.0 / er**2
            c0 = np.sum(w * sr) / np.sum(w)
            chi2_const = float(np.sum(w * (sr - c0)**2))
            A_mat = np.vstack([np.ones_like(x_var), x_var]).T
            cov_lin = np.linalg.inv(A_mat.T @ (w[:, None] * A_mat))
            beta = cov_lin @ (A_mat.T @ (w * sr))
            chi2_lin = float(np.sum(w * (sr - A_mat @ beta)**2))
            ros.append({
                "t_bin": [tlo, thi], "n": int(np.sum(m)), "model": tag,
                "x_range": [round(float(x_var.min()), 4), round(float(x_var.max()), 4)],
                "chi2_ndf_const": round(chi2_const / (np.sum(m) - 1), 3),
                "chi2_ndf_lin": round(chi2_lin / (np.sum(m) - 2), 3),
                "slope": round(float(beta[1]), 4), "slope_err": round(float(np.sqrt(cov_lin[1, 1])), 4),
            })
    res["rosenbluth_xi_slope_check"] = ros

    # Amplitude ratios M-Z / GPD-LO on identical PHS22 GFFs
    comp = {}
    for mname, MV, W_list in [("J/psi", pm.M_J, [4.2, 4.4, 4.6, 4.8]), ("Upsilon(1S)", pm.M_Y, [10.6, 11.0, 11.5, 12.5, 15.0])]:
        rows = []
        for W in W_list:
            tlo, thi = pm.t_bounds(W, MV)
            for abs_t in [tlo, min(tlo + 1.0, 0.5 * (tlo + thi)), min(tlo + 2.5, thi)]:
                Ag = pm.multipole(abs_t, 0.414, 1.641, 3)
                Cg = pm.multipole(abs_t, -0.483, 1.07, 3)
                ne2 = pm.NE2_J_MZ if MV == pm.M_J else pm.NE2_Y_MZ_ALG
                eq = pm.E_C if MV == pm.M_J else pm.E_B
                psi2 = pm.PSI2_J if MV == pm.M_J else pm.PSI2_Y
                a_s = pm.alpha_s_2loop(1.50 if MV == pm.M_J else 4.73)
                dmz = float(pm.dsdt_MZ(W, abs_t, Ag, Cg, 0.414, MV=MV, Ne2=ne2))
                dglo = float(pm.dsdt_GPD_LO(W, abs_t, Ag, Cg, MV=MV, eQ=eq, psi2=psi2, alpha_s_val=a_s, Cbar=1.0))
                rows.append({
                    "W": W, "abs_t": round(float(abs_t), 3),
                    "xi": round(float(pm.xi_of(W, abs_t, MV)), 3),
                    "eta": round(float(pm.eta_of(W, abs_t, MV)), 3),
                    "dsdt_MZ": float(f"{dmz:.4e}"), "dsdt_GPD_LO": float(f"{dglo:.4e}"),
                    "ratio_MZ_over_GLO": round(dmz / max(dglo, 1e-30), 2),
                })
        comp[mname] = rows
    res["exact_amplitude_ratios_PHS22"] = comp
    return res


# ---------------------------------------------------------------------------
# EIC Upsilon(1S) pseudodata generator
# ---------------------------------------------------------------------------
def generate_eic_upsilon(true_fn, s_ep=4000.0, L_fb=100.0, eps_det=0.5,
                         W_edges=None, n_t_bins=6, dt_max=4.0, xi_cut=None,
                         scale_sig=0.05, p2p_syst=0.03, n_quad=80, min_events=5.0):
    if W_edges is None:
        W_edges = np.array([10.4, 11.0, 11.5, 12.0, 12.6, 13.5, 15.0, 17.5, 20.0])
    L_eff_nb = L_fb * 1e6 * pm.BR_Y_LL * eps_det
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_quad)
    W_l, t_l, y_l, e_l, st_l, N_l, xi_l, fac_l = [], [], [], [], [], [], [], []
    for Wlo, Whi in zip(W_edges[:-1], W_edges[1:]):
        W_nodes = 0.5 * (Whi - Wlo) * gl_x + 0.5 * (Whi + Wlo)
        flux_nodes = np.array([pm.epa_flux_dW(w, s_ep) for w in W_nodes])
        dW = 0.5 * (Whi - Wlo)
        flux_int = float(np.sum(gl_w * flux_nodes) * dW)
        if flux_int <= 0:
            continue
        W_eff = float(np.sum(gl_w * flux_nodes * W_nodes) * dW / flux_int)
        tlo, thi = pm.t_bounds(W_eff, pm.M_Y)
        thi_use = min(thi, tlo + dt_max)
        if thi_use <= tlo + 0.05:
            continue
        t_edges = np.linspace(tlo, thi_use, n_t_bins + 1)
        for ta, tb in zip(t_edges[:-1], t_edges[1:]):
            tm = 0.5 * (ta + tb)
            xv = float(pm.xi_of(W_eff, tm, pm.M_Y))
            if xi_cut is not None and xv <= xi_cut:
                continue
            t_nodes = 0.5 * (tb - ta) * gl_x + tm
            vals = true_fn(np.full_like(t_nodes, W_eff), t_nodes)
            ds_avg = float(0.5 * np.sum(gl_w * vals))
            dt_w = tb - ta
            conv_fac = dt_w * flux_int * L_eff_nb
            N_exp = ds_avg * conv_fac
            if N_exp < min_events:
                continue
            stat_rel = 1.0 / np.sqrt(max(N_exp, 1e-30))
            stat_err = ds_avg * stat_rel
            tot_err = ds_avg * math.hypot(stat_rel, p2p_syst)
            W_l.append(W_eff); t_l.append(tm); y_l.append(ds_avg)
            e_l.append(tot_err); st_l.append(stat_err); N_l.append(N_exp)
            xi_l.append(xv); fac_l.append(conv_fac)
    return {
        "W": np.array(W_l, dtype=float),
        "abs_t": np.array(t_l, dtype=float),
        "y": np.array(y_l, dtype=float),
        "err": np.array(e_l, dtype=float),
        "stat": np.array(st_l, dtype=float),
        "N_exp": np.array(N_l, dtype=float),
        "conv_fac": np.array(fac_l, dtype=float),
        "xi": np.array(xi_l, dtype=float),
        "grp": np.zeros(len(y_l), dtype=int),
        "names": ["EIC_Upsilon1S"],
        "scale_sig": np.array([scale_sig], dtype=float),
    }


def merge_datasets(ds_a, ds_b):
    n_ga = len(ds_a["names"])
    return {
        "W": np.r_[ds_a["W"], ds_b["W"]],
        "abs_t": np.r_[ds_a["abs_t"], ds_b["abs_t"]],
        "y": np.r_[ds_a["y"], ds_b["y"]],
        "err": np.r_[ds_a["err"], ds_b["err"]],
        "grp": np.r_[ds_a["grp"], ds_b["grp"] + n_ga],
        "is_Y": np.r_[np.zeros(len(ds_a["y"]), dtype=bool), np.ones(len(ds_b["y"]), dtype=bool)],
        "names": ds_a["names"] + ds_b["names"],
        "scale_sig": np.r_[ds_a["scale_sig"], ds_b["scale_sig"]],
    }


# ---------------------------------------------------------------------------
# Part C: Converged MCMC forecasts (reparameterized log|C_g0|, log m_C + Jacobian)
# ---------------------------------------------------------------------------
def part_c_upsilon_forecast(res_b):
    res = {}
    Ag0 = 0.414
    hps = DATA["lattice_mu2GeV"]["HPS24_dipole"]
    W_ed_4 = np.linspace(10.4, 13.0, 11)
    W_ed_25 = np.array([10.4, 11.0, 11.5, 12.0, 12.6, 13.5, 15.0])
    W_ed_20 = np.array([10.4, 11.0, 11.5, 12.0, 12.6, 13.5, 15.0, 17.5, 20.0])
    W_ed_w25 = np.array([10.4, 11.0, 11.5, 12.0, 12.6, 13.5, 15.0, 17.5, 20.0, 22.5, 25.0])

    # Truth functions
    def make_Y_fn(kind, th):
        mA, C0, mC = th
        pA = 2 if kind == "GPD_NLO" else 3
        def f(W, abs_t):
            Ag = pm.multipole(abs_t, Ag0, mA, pA)
            Cg = pm.multipole(abs_t, C0, mC, 3)
            if kind == "MZ":
                return pm.dsdt_MZ(W, abs_t, Ag, Cg, Ag0, MV=pm.M_Y, Ne2=pm.NE2_Y_MZ_ALG)
            elif kind == "GPD_LO":
                return pm.dsdt_GPD_LO(W, abs_t, Ag, Cg, MV=pm.M_Y, eQ=pm.E_B, psi2=pm.PSI2_Y,
                                      alpha_s_val=pm.alpha_s_2loop(pm.M_B_POLE), Cbar=1.0, fac4=True)
            else:
                Aq = pm.multipole(abs_t, 1.0 - Ag0, hps["m_Aq"][0], 2)
                Cq = pm.multipole(abs_t, hps["C_q_0"][0], hps["m_Cq"][0], 3)
                return pm.dsdt_GPD_NLO(W, abs_t, Ag, Cg, Aq, Cq, MV=pm.M_Y, eQ=pm.E_B, psi2=pm.PSI2_Y,
                                       mQ=pm.M_B_POLE, muF=pm.M_B_POLE, mu0=2.0, evolve=True)
        return f

    nlo_lat_Y = make_Y_fn("GPD_NLO", (1.262, -0.483, 1.070))
    glo_lat_Y = make_Y_fn("GPD_LO", (1.641, -0.483, 1.070))
    mz_lat_Y = make_Y_fn("MZ", (1.641, -0.483, 1.070))

    # 1. Event yields across EIC configurations, W cuts, and detector efficiencies
    yields = {}
    for sname, s_ep in [("EIC1_10x100", 4000.0), ("EIC2_18x275", 19800.0)]:
        for wname, W_ed, xic in [
            ("xi>0.5", np.linspace(10.4, 12.0, 9), 0.5),
            ("xi>0.4", W_ed_4, 0.4),
            ("xi>0.25", W_ed_25, 0.25),
            ("W<=20", W_ed_20, None),
            ("W<=25", W_ed_w25, None),
        ]:
            for mname, fn in [("GPD_NLO", nlo_lat_Y), ("GPD_LO", glo_lat_Y), ("MZ_alg", mz_lat_Y)]:
                ps = generate_eic_upsilon(fn, s_ep=s_ep, L_fb=100.0, W_edges=W_ed, xi_cut=xic, n_t_bins=6, min_events=0.0)
                yields[f"{sname}|{wname}|{mname}"] = {
                    "n_bins": len(ps["y"]),
                    "total_events_100fb": round(float(np.sum(ps["N_exp"])), 1),
                    "min_abs_t": round(float(ps["abs_t"].min()), 3) if len(ps["abs_t"]) else None,
                    "max_abs_t": round(float(ps["abs_t"].max()), 3) if len(ps["abs_t"]) else None,
                    "xi_range": [round(float(ps["xi"].min()), 3), round(float(ps["xi"].max()), 3)] if len(ps["xi"]) else None,
                }
    res["eic_upsilon_yields_100fb"] = yields

    eps_sens = {}
    for eps in [0.2, 0.5, 0.8]:
        for wname, W_ed, xic in [("xi>0.25", W_ed_25, 0.25), ("W<=20", W_ed_20, None)]:
            ps_n = generate_eic_upsilon(nlo_lat_Y, 4000.0, 100.0, eps_det=eps, W_edges=W_ed, xi_cut=xic, min_events=0.0)
            ps_m = generate_eic_upsilon(mz_lat_Y, 4000.0, 100.0, eps_det=eps, W_edges=W_ed, xi_cut=xic, min_events=0.0)
            eps_sens[f"eps={eps}|{wname}"] = {
                "GPD_NLO_100fb": round(float(np.sum(ps_n["N_exp"])), 1),
                "MZ_alg_100fb": round(float(np.sum(ps_m["N_exp"])), 1),
            }
    res["detector_efficiency_sensitivity"] = eps_sens

    # 2. Exact Poisson rate-discrimination tests on low-count xi>0.4 (and Mode 1 vs Mode 2 resolution!)
    th_m1 = tuple(res_b["fits"]["GPD_LO_33_xi04_Mode1"]["params"])
    th_m2 = tuple(res_b["fits"]["GPD_LO_33_xi04_Mode2"]["params"])
    th_j_mz = tuple(res_b["fits"]["MZ_33_all4"]["params"])
    th_j_nlo = tuple(res_b["fits"]["GPD_NLO_23_xi04_noThErr"]["params"])
    glo_m1_Y = make_Y_fn("GPD_LO", th_m1)
    glo_m2_Y = make_Y_fn("GPD_LO", th_m2)
    mz_jfit_Y = make_Y_fn("MZ", th_j_mz)
    nlo_jfit_Y = make_Y_fn("GPD_NLO", th_j_nlo)

    pois_tests = {}
    for wname, W_ed, xic in [("xi>0.4", W_ed_4, 0.4), ("xi>0.25", W_ed_25, 0.25), ("W<=20", W_ed_20, None)]:
        p1 = generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=W_ed, xi_cut=xic, min_events=0.0)
        p2 = generate_eic_upsilon(glo_m2_Y, 4000.0, 100.0, W_edges=W_ed, xi_cut=xic, min_events=0.0)
        pmz = generate_eic_upsilon(mz_lat_Y, 4000.0, 100.0, W_edges=W_ed, xi_cut=xic, min_events=0.0)
        pnlo = generate_eic_upsilon(nlo_lat_Y, 4000.0, 100.0, W_edges=W_ed, xi_cut=xic, min_events=0.0)
        d12_abs, _ = poisson_deviance(p1["N_exp"], p2["N_exp"], scale_sig=0.05)
        d12_shp, _ = poisson_deviance(p1["N_exp"], p2["N_exp"], scale_sig=np.inf)
        dmz_nlo_abs, _ = poisson_deviance(pnlo["N_exp"], pmz["N_exp"], scale_sig=0.30)
        dmz_nlo_shp, _ = poisson_deviance(pnlo["N_exp"], pmz["N_exp"], scale_sig=np.inf)
        pois_tests[wname] = {
            "N_GLO_M1": round(float(np.sum(p1["N_exp"])), 1),
            "N_GLO_M2": round(float(np.sum(p2["N_exp"])), 1),
            "N_GNLO_lat": round(float(np.sum(pnlo["N_exp"])), 1),
            "N_MZ_alg_lat": round(float(np.sum(pmz["N_exp"])), 1),
            "M1_vs_M2_dchi2_norm5": round(d12_abs, 2),
            "M1_vs_M2_dchi2_shape": round(d12_shp, 2),
            "GNLO_true_vs_MZ_dchi2_norm30": round(dmz_nlo_abs, 2),
            "GNLO_true_vs_MZ_dchi2_shape": round(dmz_nlo_shp, 2),
        }
    res["poisson_exact_discrimination_100fb"] = pois_tests

    # 3. Reparameterized MCMC in u = (m_A, log(-C_g0), log m_C) with EXACT Jacobian log|C_g0| + log m_C
    #    (preserves uniform prior in physical (m_A, C_g0, m_C) while eliminating banana curvature!)
    def run_joint_mcmc(label, d_j, ps_y, model_kind, pA=3, pC=3, n_steps=8000, n_walkers=32,
                       seed=100, p0_phys=(1.67, -0.39, 1.34), p0_log_scale=(0.03, 0.08, 0.08),
                       mA_bounds=(0.3, 5.0), Cg_abs_bounds=(1e-3, 8.0), mC_bounds=(0.3, 5.0),
                       m_c=pm.M_C_POLE, m_b=pm.M_B_POLE, mu0=2.0, free_nuis_Y=False):
        merged = merge_datasets(d_j, ps_y) if (ps_y is not None and len(ps_y["y"]) > 0) else {**d_j, "is_Y": np.zeros(len(d_j["y"]), dtype=bool)}
        if ps_y is not None and len(ps_y["y"]) > 0 and free_nuis_Y:
            sc = merged["scale_sig"].copy(); sc[-1] = np.inf
            merged = {**merged, "scale_sig": sc}
        is_Y = merged["is_Y"]; is_J = ~is_Y
        MV_arr = np.where(is_Y, pm.M_Y, pm.M_J)
        u_bounds = [mA_bounds, (math.log(Cg_abs_bounds[0]), math.log(Cg_abs_bounds[1])), (math.log(mC_bounds[0]), math.log(mC_bounds[1]))]
        p0_u = np.array([p0_phys[0], math.log(-p0_phys[1]), math.log(p0_phys[2])], dtype=float)
        p0_s = np.array(p0_log_scale, dtype=float)

        E_c = pm.emt_evolution_matrix(mu0, m_c)
        E_b = pm.emt_evolution_matrix(mu0, m_b)
        a_c = pm.alpha_s_2loop(m_c); a_b = pm.alpha_s_2loop(m_b)
        Cq_c, Cg_c, _ = pm.nlo_wilson_coeffs(m_c, m_c)
        Cq_b, Cg_b, _ = pm.nlo_wilson_coeffs(m_b, m_b)
        xi_arr = pm.xi_of(merged["W"], merged["abs_t"], MV_arr)
        t_neg = -merged["abs_t"]
        pref_c = pm._gpd_prefactor(merged["W"][is_J], pm.M_J, pm.E_C, pm.PSI2_J, a_c if model_kind != "GPD_LO" else 0.30) if np.any(is_J) else None
        pref_b = pm._gpd_prefactor(merged["W"][is_Y], pm.M_Y, pm.E_B, pm.PSI2_Y, a_b) if np.any(is_Y) else None
        if model_kind == "MZ":
            s_a = merged["W"]**2
            eta_a = pm.eta_of(merged["W"], merged["abs_t"], MV_arr)
            ne2_a = np.where(is_Y, pm.NE2_Y_MZ_ALG, pm.NE2_J_MZ)
            kin_mz = ne2_a / (64.0 * np.pi * (s_a - pm.M_N**2)**2) * pm.F_MZ(s_a, t_neg, MV_arr, pm.M_N) * (-2.0 * t_neg + 8.0 * pm.M_N**2) / (4.0 * pm.M_N**2)
        Aq_hps = pm.multipole(merged["abs_t"], 1.0 - Ag0, hps["m_Aq"][0], 2)
        Cq_hps = pm.multipole(merged["abs_t"], hps["C_q_0"][0], hps["m_Cq"][0], 3)
        abs_t_a = merged["abs_t"]; y_a = merged["y"]; w_a = 1.0 / (merged["err"]**2)
        grp_a = merged["grp"]; sc_a = merged["scale_sig"]; n_grp = len(sc_a)
        grp_masks = [grp_a == g for g in range(n_grp)]
        inv_s2 = np.array([0.0 if np.isinf(s) else (1.0 / s**2 if s > 0 else 1e30) for s in sc_a])
        is_free = np.isinf(sc_a)
        xi_j = xi_arr[is_J]; xi_y = xi_arr[is_Y]
        tj_fac = 1.0 + abs_t_a[is_J] / (4.0 * pm.M_N**2)
        ty_fac = 1.0 + abs_t_a[is_Y] / (4.0 * pm.M_N**2)
        Aq_hj = Aq_hps[is_J]; Cq_hj = Cq_hps[is_J]
        Aq_hy = Aq_hps[is_Y]; Cq_hy = Cq_hps[is_Y]
        has_J = bool(np.any(is_J)); has_Y = bool(np.any(is_Y))

        def logpost_batch(U):
            B = U.shape[0]
            mA = U[:, 0:1]
            log_absC = U[:, 1:2]
            log_mC = U[:, 2:3]
            Cg0 = -np.exp(log_absC)
            mC = np.exp(log_mC)
            Ag = Ag0 / (1.0 + abs_t_a[None, :] / (mA * mA))**pA
            Cg = Cg0 / (1.0 + abs_t_a[None, :] / (mC * mC))**pC
            if model_kind == "MZ":
                pred = kin_mz[None, :] * ((Ag + 4.0 * (eta_a[None, :]**2) * Cg) / Ag0)**2
            elif model_kind == "GPD_LO":
                pred = np.empty((B, len(y_a)))
                if has_J:
                    Agj = Ag[:, is_J]; Cgj = Cg[:, is_J]
                    Hj = (2.0 / xi_j[None, :]**2) * (Agj + 4.0 * xi_j[None, :]**2 * Cgj)
                    Ej = -8.0 * Cgj
                    pred[:, is_J] = pref_c[None, :] * ((1.0 - xi_j[None, :]**2) * (Hj + Ej)**2 - 2.0 * Ej * (Hj + Ej) + tj_fac[None, :] * Ej**2)
                if has_Y:
                    Agy = Ag[:, is_Y]; Cgy = Cg[:, is_Y]
                    Hy = (2.0 / xi_y[None, :]**2) * (Agy + 4.0 * xi_y[None, :]**2 * Cgy)
                    Ey = -8.0 * Cgy
                    pred[:, is_Y] = pref_b[None, :] * ((1.0 - xi_y[None, :]**2) * (Hy + Ey)**2 - 2.0 * Ey * (Hy + Ey) + ty_fac[None, :] * Ey**2)
            elif model_kind == "GPD_NLO":
                pred = np.empty((B, len(y_a)))
                if has_J:
                    Agj = Ag[:, is_J]; Cgj = Cg[:, is_J]
                    Aqf = E_c[0, 0] * Aq_hj[None, :] + E_c[0, 1] * Agj
                    Agf = E_c[1, 0] * Aq_hj[None, :] + E_c[1, 1] * Agj
                    Cqf = E_c[0, 0] * Cq_hj[None, :] + E_c[0, 1] * Cgj
                    Cgf = E_c[1, 0] * Cq_hj[None, :] + E_c[1, 1] * Cgj
                    Hj = (2.0 / xi_j[None, :]**2) * (Cg_c * (Agf + 4.0 * xi_j[None, :]**2 * Cgf) + Cq_c * (Aqf + 4.0 * xi_j[None, :]**2 * Cqf))
                    Ej = -8.0 * (Cg_c * Cgf + Cq_c * Cqf)
                    pred[:, is_J] = pref_c[None, :] * ((1.0 - xi_j[None, :]**2) * (Hj + Ej)**2 - 2.0 * Ej * (Hj + Ej) + tj_fac[None, :] * Ej**2)
                if has_Y:
                    Agy = Ag[:, is_Y]; Cgy = Cg[:, is_Y]
                    Aqf = E_b[0, 0] * Aq_hy[None, :] + E_b[0, 1] * Agy
                    Agf = E_b[1, 0] * Aq_hy[None, :] + E_b[1, 1] * Agy
                    Cqf = E_b[0, 0] * Cq_hy[None, :] + E_b[0, 1] * Cgy
                    Cgf = E_b[1, 0] * Cq_hy[None, :] + E_b[1, 1] * Cgy
                    Hy = (2.0 / xi_y[None, :]**2) * (Cg_b * (Agf + 4.0 * xi_y[None, :]**2 * Cgf) + Cq_b * (Aqf + 4.0 * xi_y[None, :]**2 * Cqf))
                    Ey = -8.0 * (Cg_b * Cgf + Cq_b * Cqf)
                    pred[:, is_Y] = pref_b[None, :] * ((1.0 - xi_y[None, :]**2) * (Hy + Ey)**2 - 2.0 * Ey * (Hy + Ey) + ty_fac[None, :] * Ey**2)
            c2 = np.zeros(B)
            for g in range(n_grp):
                m = grp_masks[g]
                if not np.any(m):
                    continue
                pg = pred[:, m]; yg = y_a[None, m]; wg = w_a[None, m]
                if is_free[g]:
                    denom = np.sum(wg * pg * pg, axis=1)
                    nug = np.where(denom > 0, np.sum(wg * pg * yg, axis=1) / np.maximum(denom, 1e-30), 1.0)
                    c2 += np.sum(wg * (nug[:, None] * pg - yg)**2, axis=1)
                else:
                    is2 = inv_s2[g]
                    denom = np.sum(wg * pg * pg, axis=1) + is2
                    nug = (np.sum(wg * pg * yg, axis=1) + is2) / denom
                    c2 += np.sum(wg * (nug[:, None] * pg - yg)**2, axis=1) + ((nug - 1.0)**2) * is2
            # Exact log-Jacobian for uniform prior in physical (m_A, C_g0, m_C)
            lp = -0.5 * c2 + log_absC[:, 0] + log_mC[:, 0]
            return np.where(np.isfinite(lp), lp, -np.inf)

        t_ch = time.time()
        flat_u, diag = stretch_move_mcmc(logpost_batch, p0_u, p0_s, u_bounds, n_walkers=n_walkers, n_steps=n_steps, seed=seed)
        flat = np.column_stack([flat_u[:, 0], -np.exp(flat_u[:, 1]), np.exp(flat_u[:, 2])])
        print(f"    [{label}] nY={0 if ps_y is None else len(ps_y['y']):2d} n_steps={n_steps} ({time.time()-t_ch:.1f}s) acc={diag['acc_frac']:.3f} rhat_max={max(diag['rhat']):.4f} ess_min={min(diag['ess']):.0f}", flush=True)
        summ = summarize_samples(flat, ["m_A", "C_g0", "m_C"])
        rms, rss = pm.radii_gluon(Ag0, flat[:, 0], flat[:, 1], pA=pA)
        dAg0 = pA / (flat[:, 0]**2)
        derived = {
            "r_m_g_fm": {"median": round(float(np.median(rms)), 4), "half68": round(float(0.5 * np.subtract(*np.percentile(rms, [84.135, 15.865]))), 4)},
            "r_s_g_fm": {"median": round(float(np.median(rss)), 4), "half68": round(float(0.5 * np.subtract(*np.percentile(rss, [84.135, 15.865]))), 4)},
            "slope_Ag0_GeV2": {"median": round(float(np.median(dAg0)), 4), "half68": round(float(0.5 * np.subtract(*np.percentile(dAg0, [84.135, 15.865]))), 4)},
        }
        for tv in [0.1, 0.2, 0.5, 1.0, 2.0, 4.0]:
            av = pm.multipole(tv, Ag0, flat[:, 0], pA)
            cv = pm.multipole(tv, flat[:, 1], flat[:, 2], pC)
            derived[f"Ag_t{tv}"] = {"median": round(float(np.median(av)), 4), "half68": round(float(0.5 * np.subtract(*np.percentile(av, [84.135, 15.865]))), 4)}
            derived[f"Cg_t{tv}"] = {"median": round(float(np.median(cv)), 4), "half68": round(float(0.5 * np.subtract(*np.percentile(cv, [84.135, 15.865]))), 4)}
        sub = flat[::max(1, len(flat) // 4000)]
        for rv in [0.3, 0.6, 1.0]:
            ev, _, _ = pm.breit_densities_gluon(rv, Ag0, sub[:, 0], sub[:, 1], sub[:, 2], pA=pA, pC=pC)
            re_v = rv**2 * ev
            derived[f"r2_eps_r{rv}"] = {"median": round(float(np.median(re_v)), 4), "half68": round(float(0.5 * np.subtract(*np.percentile(re_v, [84.135, 15.865]))), 4)}
        cov_p = np.cov(flat.T)
        ev_c = np.linalg.eigvalsh(cov_p)
        return {
            "label": label, "model": model_kind, "n_J": len(d_j["y"]),
            "n_Y": 0 if ps_y is None else len(ps_y["y"]),
            "N_Y_events": 0.0 if ps_y is None else round(float(np.sum(ps_y["N_exp"])), 1),
            "diag": diag, "params": summ, "derived": derived,
            "cov3": [[round(float(x), 6) for x in r] for r in cov_p],
            "cond_cov3": round(float(ev_c.max() / max(ev_c.min(), 1e-16)), 1),
        }, flat

    d_j_all = pack_jpsi(EXPS_ALL)
    d_j_xi04 = pack_jpsi(EXPS_ALL, xi_cut=0.4)
    mcmc_results = {}
    samples_store = {}

    # --- A. Holographic M-Z (202 J/psi + EIC1 Upsilon) ---
    for lbl, ps_y, fn_nuis in [
        ("MZ_Jonly", None, False),
        ("MZ_J+Y_100fb_xi04_norm30", generate_eic_upsilon(mz_jfit_Y, 4000.0, 100.0, W_edges=W_ed_4, xi_cut=0.4, scale_sig=0.30), False),
        ("MZ_J+Y_100fb_xi04_shape", generate_eic_upsilon(mz_jfit_Y, 4000.0, 100.0, W_edges=W_ed_4, xi_cut=0.4, scale_sig=0.30), True),
        ("MZ_J+Y_300fb_xi04_shape", generate_eic_upsilon(mz_jfit_Y, 4000.0, 300.0, W_edges=W_ed_4, xi_cut=0.4, scale_sig=0.30), True),
        ("MZ_J+Y_100fb_W20_shape", generate_eic_upsilon(mz_jfit_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.30), True),
    ]:
        rm, fl = run_joint_mcmc(lbl, d_j_all, ps_y, "MZ", pA=3, pC=3, p0_phys=th_j_mz,
                                p0_log_scale=(0.02, 0.05, 0.04), free_nuis_Y=fn_nuis, seed=101)
        mcmc_results[lbl] = rm
        if lbl in ("MZ_Jonly", "MZ_J+Y_100fb_W20_shape"):
            samples_store[lbl] = fl

    # --- B. GPD-LO (mode-conditional on J/psi-only; Mode-1 truth for +EIC Upsilon!) ---
    for lbl, ps_y, p0_m, mA_b, fn_nuis, s_id in [
        ("GLO_Jonly_Mode1", None, th_m1, (1.5, 2.35), False, 201),
        ("GLO_Jonly_Mode2", None, th_m2, (2.35, 3.5), False, 202),
        ("GLO_J+Y_100fb_xi025_M1", generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=W_ed_25, xi_cut=0.25, scale_sig=0.05), th_m1, (1.5, 2.35), False, 203),
        ("GLO_J+Y_100fb_W20_M1", generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), th_m1, (0.3, 5.0), False, 204),
        ("GLO_J+Y_100fb_W20_shape_M1", generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), th_m1, (0.3, 5.0), True, 205),
        ("GLO_J+Y_300fb_W20_M1", generate_eic_upsilon(glo_m1_Y, 4000.0, 300.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), th_m1, (0.3, 5.0), False, 206),
        ("GLO_J+Y_1000fb_xi04_M1", generate_eic_upsilon(glo_m1_Y, 4000.0, 1000.0, W_edges=W_ed_4, xi_cut=0.4, scale_sig=0.05), th_m1, (0.3, 5.0), False, 207),
        ("GLO_J+Y_EIC2_100fb_W20_M1", generate_eic_upsilon(glo_m1_Y, 19800.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), th_m1, (0.3, 5.0), False, 208),
    ]:
        rm, fl = run_joint_mcmc(lbl, d_j_xi04, ps_y, "GPD_LO", pA=3, pC=3, p0_phys=p0_m,
                                p0_log_scale=(0.015, 0.04, 0.03), mA_bounds=mA_b, free_nuis_Y=fn_nuis, seed=s_id)
        mcmc_results[lbl] = rm
        if lbl in ("GLO_Jonly_Mode1", "GLO_Jonly_Mode2", "GLO_J+Y_100fb_W20_M1"):
            samples_store[lbl] = fl

    # --- C. GPD-NLO (self-consistent J/psi-fit truth (1.69, -0.50, 0.98) + HPS24 quark fixed, mu0=2 -> m_c, m_b) ---
    for lbl, ps_y, fn_nuis, s_id in [
        ("GNLO_Jonly_3p", None, False, 301),
        ("GNLO_J+Y_100fb_xi025_3p", generate_eic_upsilon(nlo_jfit_Y, 4000.0, 100.0, W_edges=W_ed_25, xi_cut=0.25, scale_sig=0.05), False, 302),
        ("GNLO_J+Y_100fb_W20_3p", generate_eic_upsilon(nlo_jfit_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), False, 303),
        ("GNLO_J+Y_100fb_W20_shape_3p", generate_eic_upsilon(nlo_jfit_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), True, 304),
        ("GNLO_J+Y_300fb_W20_3p", generate_eic_upsilon(nlo_jfit_Y, 4000.0, 300.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05), False, 305),
    ]:
        rm, fl = run_joint_mcmc(lbl, d_j_xi04, ps_y, "GPD_NLO", pA=2, pC=3, p0_phys=th_j_nlo,
                                p0_log_scale=(0.015, 0.12, 0.06), mA_bounds=(1.25, 2.3),
                                Cg_abs_bounds=(0.05, 5.0), mC_bounds=(0.4, 3.0), free_nuis_Y=fn_nuis, seed=s_id)
        mcmc_results[lbl] = rm
        if lbl in ("GNLO_Jonly_3p", "GNLO_J+Y_100fb_W20_3p"):
            samples_store[lbl] = fl

    # Also test self-consistent Asimov Lattice GPD-NLO (1.262, -0.483, 1.070) at J/psi+EIC Upsilon W<=20!
    def nlo_j_lat(W, abs_t):
        return pm.dsdt_GPD_NLO(W, abs_t, pm.multipole(abs_t, Ag0, 1.262, 2), pm.multipole(abs_t, -0.483, 1.070, 3),
                               pm.multipole(abs_t, 1.0 - Ag0, hps["m_Aq"][0], 2), pm.multipole(abs_t, hps["C_q_0"][0], hps["m_Cq"][0], 3),
                               MV=pm.M_J, eQ=pm.E_C, psi2=pm.PSI2_J, mQ=pm.M_C_POLE, muF=pm.M_C_POLE, mu0=2.0)
    d_j_as_lat = {**d_j_xi04, "y": nlo_j_lat(d_j_xi04["W"], d_j_xi04["abs_t"])}
    ps_y_lat = generate_eic_upsilon(nlo_lat_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05)
    mcmc_results["GNLO_AsimovLat_Jonly"], _ = run_joint_mcmc(
        "GNLO_AsimovLat_Jonly", d_j_as_lat, None, "GPD_NLO", pA=2, pC=3,
        p0_phys=(1.262, -0.483, 1.070), p0_log_scale=(0.02, 0.10, 0.06), mA_bounds=(0.6, 2.5), seed=401
    )
    mcmc_results["GNLO_AsimovLat_J+Y_100fb_W20"], _ = run_joint_mcmc(
        "GNLO_AsimovLat_J+Y_100fb_W20", d_j_as_lat, ps_y_lat, "GPD_NLO", pA=2, pC=3,
        p0_phys=(1.262, -0.483, 1.070), p0_log_scale=(0.02, 0.10, 0.06), mA_bounds=(0.6, 2.5), seed=402
    )
    res["mcmc_forecasts"] = mcmc_results

    # --- 4. Convergence tables on POPULATED Upsilon datasets! ---
    conv = {"mcmc_chain_length_GLO_W20": [], "quadrature_N_GLO_W20": [], "quadrature_N_MZ_xi04": [], "binning_NW_Nt_GLO_W20": []}
    ps_conv_glo = generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05)
    for ns in [2000, 4000, 8000, 16000]:
        rm_c, _ = run_joint_mcmc(f"conv_{ns}", d_j_xi04, ps_conv_glo, "GPD_LO", pA=3, pC=3,
                                 p0_phys=th_m1, p0_log_scale=(0.015, 0.04, 0.03), n_steps=ns, seed=777)
        conv["mcmc_chain_length_GLO_W20"].append({
            "n_steps": ns, "n_samples": rm_c["diag"]["n_samples"],
            "rhat_max": max(rm_c["diag"]["rhat"]), "ess_min": min(rm_c["diag"]["ess"]),
            "m_A": rm_c["params"]["m_A"]["median"], "m_A_err": rm_c["params"]["m_A"]["half68"],
            "C_g0": rm_c["params"]["C_g0"]["median"], "C_g0_err": rm_c["params"]["C_g0"]["half68"],
            "r_m_g_err": rm_c["derived"]["r_m_g_fm"]["half68"],
        })
    for nq in [20, 40, 80, 160]:
        pq = generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, n_quad=nq)
        conv["quadrature_N_GLO_W20"].append({
            "n_quad": nq, "n_bins": len(pq["y"]),
            "total_events": round(float(np.sum(pq["N_exp"])), 4),
            "sum_y": round(float(np.sum(pq["y"])), 8),
        })
        pmq = generate_eic_upsilon(mz_jfit_Y, 4000.0, 100.0, W_edges=W_ed_4, xi_cut=0.4, n_quad=nq)
        conv["quadrature_N_MZ_xi04"].append({
            "n_quad": nq, "n_bins": len(pmq["y"]),
            "total_events": round(float(np.sum(pmq["N_exp"])), 4),
            "sum_y": round(float(np.sum(pmq["y"])), 8),
        })
    for nw, nt in [(4, 4), (6, 6), (10, 6), (14, 8), (20, 10)]:
        we = np.linspace(10.4, 20.0, nw + 1)
        pb = generate_eic_upsilon(glo_m1_Y, 4000.0, 100.0, W_edges=we, n_t_bins=nt, xi_cut=None)
        def mvec(th):
            Ag = pm.multipole(pb["abs_t"], Ag0, th[0], 3)
            Cg = pm.multipole(pb["abs_t"], th[1], th[2], 3)
            return pm.dsdt_GPD_LO(pb["W"], pb["abs_t"], Ag, Cg, MV=pm.M_Y, eQ=pm.E_B, psi2=pm.PSI2_Y,
                                  alpha_s_val=pm.alpha_s_2loop(pm.M_B_POLE), Cbar=1.0)
        F_mat = fisher_cov(mvec, np.array(th_m1), pb["err"])
        ev_f = np.linalg.eigvalsh(F_mat)
        conv["binning_NW_Nt_GLO_W20"].append({
            "NW": nw, "Nt": nt, "n_bins": len(pb["y"]),
            "total_events": round(float(np.sum(pb["N_exp"])), 2),
            "trace_F": round(float(np.trace(F_mat)), 2),
            "eig_min_F": round(float(ev_f.min()), 3),
            "eig_max_F": round(float(ev_f.max()), 1),
        })
    res["convergence"] = conv
    return res, samples_store, th_m1, th_m2, th_j_mz, th_j_nlo


# ---------------------------------------------------------------------------
# Part D: Cross-model misspecification, RG bias, non-universality, NRQCD O(v^2), B_g & scale
# ---------------------------------------------------------------------------
def part_d_systematics(res_c, th_m1, th_m2, th_j_mz, th_j_nlo):
    res = {}
    Ag0 = 0.414
    hps = DATA["lattice_mu2GeV"]["HPS24_dipole"]
    phs = DATA["lattice_mu2GeV"]["PHS22_tripole"]
    W_ed_20 = np.array([10.4, 11.0, 11.5, 12.0, 12.6, 13.5, 15.0, 17.5, 20.0])
    W_ed_25 = np.array([10.4, 11.0, 11.5, 12.0, 12.6, 13.5, 15.0])

    def make_fn(kind, mv, mA, C0, mC, evolve=True, muF=None, Ag0_val=Ag0):
        eQ = pm.E_C if mv == pm.M_J else pm.E_B
        psi2 = pm.PSI2_J if mv == pm.M_J else pm.PSI2_Y
        mQ = pm.M_C_POLE if mv == pm.M_J else pm.M_B_POLE
        mf = mQ if muF is None else muF
        def f(W, abs_t):
            Ag = pm.multipole(abs_t, Ag0_val, mA, 3 if kind != "GPD_NLO" else 2)
            Cg = pm.multipole(abs_t, C0, mC, 3)
            if kind == "MZ":
                return pm.dsdt_MZ(W, abs_t, Ag, Cg, Ag0_val, MV=mv, Ne2=pm.NE2_J_MZ if mv == pm.M_J else pm.NE2_Y_MZ_ALG)
            elif kind == "GPD_LO":
                a_s = 0.30 if mv == pm.M_J else pm.alpha_s_2loop(pm.M_B_POLE)
                return pm.dsdt_GPD_LO(W, abs_t, Ag, Cg, MV=mv, eQ=eQ, psi2=psi2, alpha_s_val=a_s, Cbar=1.0)
            else:
                Aq = pm.multipole(abs_t, 1.0 - Ag0_val, hps["m_Aq"][0], 2)
                Cq = pm.multipole(abs_t, hps["C_q_0"][0], hps["m_Cq"][0], 3)
                return pm.dsdt_GPD_NLO(W, abs_t, Ag, Cg, Aq, Cq, MV=mv, eQ=eQ, psi2=psi2, mQ=mQ, muF=mf, mu0=2.0, evolve=evolve)
        return f

    d_j_real = pack_jpsi(EXPS_ALL, xi_cut=0.4)

    # 1. Cross-model misspecification on POPULATED W<=20 (100 fb^-1)
    cross = {}
    for inj_kind, fit_kind in [("GPD_NLO", "GPD_LO"), ("GPD_NLO", "MZ"), ("MZ", "GPD_LO"), ("GPD_LO", "MZ"), ("GPD_LO", "GPD_NLO")]:
        mA_t = 1.262 if inj_kind == "GPD_NLO" else 1.641
        C0_t, mC_t = -0.483, 1.070
        fj = make_fn(inj_kind, pm.M_J, mA_t, C0_t, mC_t)
        fy = make_fn(inj_kind, pm.M_Y, mA_t, C0_t, mC_t)
        ds_j_as = {**d_j_real, "y": fj(d_j_real["W"], d_j_real["abs_t"])}
        ds_y_as = generate_eic_upsilon(fy, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05)
        for mode, sc_y in [("abs_norm", 0.05 if fit_kind != "MZ" else 0.30), ("shape_only_Y", np.inf)]:
            m_ds = merge_datasets(ds_j_as, {**ds_y_as, "scale_sig": np.array([sc_y])})
            def c2(th):
                fjm = make_fn(fit_kind, pm.M_J, th[0], th[1], th[2])
                fym = make_fn(fit_kind, pm.M_Y, th[0], th[1], th[2])
                p = np.where(m_ds["is_Y"], fym(m_ds["W"], m_ds["abs_t"]), fjm(m_ds["W"], m_ds["abs_t"]))
                return profiled_chi2(p, m_ds["y"], m_ds["err"], m_ds["grp"], m_ds["scale_sig"], include_nuis=True)[0]
            best = None
            for st in [[1.6, -0.5, 1.1], [2.1, -1.0, 0.9], [1.26, -0.48, 1.07]]:
                r = minimize(c2, st, method="Nelder-Mead", options={"maxiter": 4000})
                r = minimize(c2, np.clip(r.x, [0.31, -7.9, 0.31], [4.9, 1.9, 4.9]), method="L-BFGS-B", bounds=[(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0)])
                if best is None or r.fun < best.fun:
                    best = r
            ndf = len(m_ds["y"]) - 3
            cross[f"{inj_kind}_fit_{fit_kind}_{mode}"] = {
                "chi2": round(float(best.fun), 2), "ndf": ndf,
                "chi2_ndf": round(float(best.fun / ndf), 3),
                "fitted_params": [round(float(x), 3) for x in best.x],
                "n_Y": len(ds_y_as["y"]), "N_Y_events": round(float(np.sum(ds_y_as["N_exp"])), 1),
            }
    res["cross_model_misspecification_W20"] = cross

    # 2. RG evolution bias test on W<=20 (L=100, 300 fb^-1; also float A_g(0)!)
    rg_bias = {}
    fj_t = make_fn("GPD_NLO", pm.M_J, 1.262, -0.483, 1.070, evolve=True)
    fy_t = make_fn("GPD_NLO", pm.M_Y, 1.262, -0.483, 1.070, evolve=True)
    ds_j_as = {**d_j_real, "y": fj_t(d_j_real["W"], d_j_real["abs_t"])}
    for L_fb in [100.0, 300.0]:
        ds_y_as = generate_eic_upsilon(fy_t, 4000.0, L_fb, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05)
        m_rg = merge_datasets(ds_j_as, ds_y_as)
        for ev_flag, lbl in [(True, f"L{int(L_fb)}_with_RG"), (False, f"L{int(L_fb)}_no_RG_3p")]:
            def c2(th):
                fjm = make_fn("GPD_NLO", pm.M_J, th[0], th[1], th[2], evolve=ev_flag)
                fym = make_fn("GPD_NLO", pm.M_Y, th[0], th[1], th[2], evolve=ev_flag)
                p = np.where(m_rg["is_Y"], fym(m_rg["W"], m_rg["abs_t"]), fjm(m_rg["W"], m_rg["abs_t"]))
                return profiled_chi2(p, m_rg["y"], m_rg["err"], m_rg["grp"], m_rg["scale_sig"], include_nuis=True)[0]
            r = minimize(c2, [1.262, -0.483, 1.070], method="L-BFGS-B", bounds=[(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0)])
            rm_v, rs_v = pm.radii_gluon(Ag0, r.x[0], r.x[1], pA=2)
            rg_bias[lbl] = {
                "chi2": round(float(r.fun), 2), "n_Y": len(ds_y_as["y"]), "N_Y": round(float(np.sum(ds_y_as["N_exp"])), 1),
                "m_A": round(float(r.x[0]), 4), "C_g0": round(float(r.x[1]), 4), "m_C": round(float(r.x[2]), 4),
                "r_m_g_fm": round(float(rm_v), 4), "r_s_g_fm": round(float(rs_v), 4),
            }
        # 4p float A_g(0) without evolution
        def c2_4p(th):
            fjm = make_fn("GPD_NLO", pm.M_J, th[0], th[1], th[2], evolve=False, Ag0_val=th[3])
            fym = make_fn("GPD_NLO", pm.M_Y, th[0], th[1], th[2], evolve=False, Ag0_val=th[3])
            p = np.where(m_rg["is_Y"], fym(m_rg["W"], m_rg["abs_t"]), fjm(m_rg["W"], m_rg["abs_t"]))
            return profiled_chi2(p, m_rg["y"], m_rg["err"], m_rg["grp"], m_rg["scale_sig"], include_nuis=True)[0]
        r4 = minimize(c2_4p, [1.262, -0.483, 1.070, 0.414], method="L-BFGS-B", bounds=[(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0), (0.2, 0.7)])
        rm4, _ = pm.radii_gluon(r4.x[3], r4.x[0], r4.x[1], pA=2)
        rg_bias[f"L{int(L_fb)}_no_RG_4p_floatAg0"] = {
            "chi2": round(float(r4.fun), 2), "m_A": round(float(r4.x[0]), 4), "C_g0": round(float(r4.x[1]), 4),
            "m_C": round(float(r4.x[2]), 4), "Ag0": round(float(r4.x[3]), 4), "r_m_g_fm": round(float(rm4), 4),
        }
    res["rg_evolution_bias_test_W20"] = rg_bias

    # 3. Minimum detectable non-universality (delta m_A / m_A AND delta C_g0 / C_g0)
    nonuniv_mA, nonuniv_Cg = {}, {}
    for tag, W_ed, xic, L_list in [("W<=20", W_ed_20, None, [10.0, 100.0, 300.0]), ("xi>0.25", W_ed_25, 0.25, [100.0, 300.0, 1000.0])]:
        for L_fb in L_list:
            rows_A, rows_C = [], []
            for frac in [0.05, 0.10, 0.15, 0.20, 0.30]:
                fj_u = make_fn("GPD_NLO", pm.M_J, 1.262, -0.483, 1.070)
                ds_j_u = {**d_j_real, "y": fj_u(d_j_real["W"], d_j_real["abs_t"])}
                # m_A shift
                fy_a = make_fn("GPD_NLO", pm.M_Y, 1.262 * (1.0 + frac), -0.483, 1.070)
                ds_y_a = generate_eic_upsilon(fy_a, 4000.0, L_fb, W_edges=W_ed, xi_cut=xic, scale_sig=0.05)
                m_a = merge_datasets(ds_j_u, ds_y_a)
                def c2a(th):
                    p = np.where(m_a["is_Y"], make_fn("GPD_NLO", pm.M_Y, th[0], th[1], th[2])(m_a["W"], m_a["abs_t"]),
                                 make_fn("GPD_NLO", pm.M_J, th[0], th[1], th[2])(m_a["W"], m_a["abs_t"]))
                    return profiled_chi2(p, m_a["y"], m_a["err"], m_a["grp"], m_a["scale_sig"], True)[0]
                ra = minimize(c2a, [1.262, -0.483, 1.070], method="L-BFGS-B", bounds=[(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0)])
                rows_A.append({"frac": frac, "n_Y": len(ds_y_a["y"]), "delta_chi2": round(float(ra.fun), 2), "sigma_rej": round(float(np.sqrt(max(0.0, ra.fun))), 2)})
                # C_g0 shift
                fy_c = make_fn("GPD_NLO", pm.M_Y, 1.262, -0.483 * (1.0 + frac), 1.070)
                ds_y_c = generate_eic_upsilon(fy_c, 4000.0, L_fb, W_edges=W_ed, xi_cut=xic, scale_sig=0.05)
                m_c = merge_datasets(ds_j_u, ds_y_c)
                def c2c(th):
                    p = np.where(m_c["is_Y"], make_fn("GPD_NLO", pm.M_Y, th[0], th[1], th[2])(m_c["W"], m_c["abs_t"]),
                                 make_fn("GPD_NLO", pm.M_J, th[0], th[1], th[2])(m_c["W"], m_c["abs_t"]))
                    return profiled_chi2(p, m_c["y"], m_c["err"], m_c["grp"], m_c["scale_sig"], True)[0]
                rc = minimize(c2c, [1.262, -0.483, 1.070], method="L-BFGS-B", bounds=[(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0)])
                rows_C.append({"frac": frac, "n_Y": len(ds_y_c["y"]), "delta_chi2": round(float(rc.fun), 2), "sigma_rej": round(float(np.sqrt(max(0.0, rc.fun))), 2)})
            nonuniv_mA[f"{tag}|L={int(L_fb)}fb"] = rows_A
            nonuniv_Cg[f"{tag}|L={int(L_fb)}fb"] = rows_C
    res["nonuniversality_sensitivity_mA"] = nonuniv_mA
    res["nonuniversality_sensitivity_Cg0"] = nonuniv_Cg

    # 4. NRQCD O(v^2) relativistic correction systematic (amp +/-30% J/psi, +/-10% Upsilon)
    nrqcd = {}
    fj_n = make_fn("GPD_NLO", pm.M_J, 1.262, -0.483, 1.070)
    fy_n = make_fn("GPD_NLO", pm.M_Y, 1.262, -0.483, 1.070)
    ds_j_base = {**d_j_real, "y": fj_n(d_j_real["W"], d_j_real["abs_t"])}
    ds_y_base = generate_eic_upsilon(fy_n, 4000.0, 100.0, W_edges=W_ed_20, xi_cut=None, scale_sig=0.05)
    for tag, fJ, fY in [("J_+30%_Y_+10%", 1.30**2, 1.10**2), ("J_-30%_Y_-10%", 0.70**2, 0.90**2), ("J_+30%_Y_-10%", 1.30**2, 0.90**2), ("J_-30%_Y_+10%", 0.70**2, 1.10**2)]:
        ds_j_s = {**ds_j_base, "y": ds_j_base["y"] * fJ}
        ds_y_s = {**ds_y_base, "y": ds_y_base["y"] * fY}
        m_s = merge_datasets(ds_j_s, ds_y_s)
        def c2s(th):
            p = np.where(m_s["is_Y"], make_fn("GPD_NLO", pm.M_Y, th[0], th[1], th[2])(m_s["W"], m_s["abs_t"]),
                         make_fn("GPD_NLO", pm.M_J, th[0], th[1], th[2])(m_s["W"], m_s["abs_t"]))
            return profiled_chi2(p, m_s["y"], m_s["err"], m_s["grp"], m_s["scale_sig"], True)[0]
        rs = minimize(c2s, [1.262, -0.483, 1.070], method="L-BFGS-B", bounds=[(0.3, 5.0), (-8.0, 2.0), (0.3, 5.0)])
        rm_s, _ = pm.radii_gluon(Ag0, rs.x[0], rs.x[1], pA=2)
        nrqcd[tag] = {
            "chi2": round(float(rs.fun), 2), "m_A": round(float(rs.x[0]), 4),
            "C_g0": round(float(rs.x[1]), 4), "m_C": round(float(rs.x[2]), 4),
            "r_m_g_fm": round(float(rm_s), 4),
            "dmA_pct": round((rs.x[0] / 1.262 - 1.0) * 100, 1),
            "dC0_pct": round((rs.x[1] / -0.483 - 1.0) * 100, 1),
            "drm_pct": round((rm_s / pm.radii_gluon(Ag0, 1.262, -0.483, pA=2)[0] - 1.0) * 100, 1),
        }
    res["nrqcd_ov2_systematic_W20"] = nrqcd

    # 5. B_g(t) impact & perturbative scale variation
    bg_rows = []
    for mname, MV, W, at in [
        ("J/psi", pm.M_J, 4.30, 1.5),
        ("J/psi", pm.M_J, 4.30, 2.5),
        ("Upsilon(1S)", pm.M_Y, 10.60, 4.0),
        ("Upsilon(1S)", pm.M_Y, 11.50, 2.0),
        ("Upsilon(1S)", pm.M_Y, 13.00, 1.0),
    ]:
        Ag = pm.multipole(at, 0.414, 1.641, 3); Cg = pm.multipole(at, -0.483, 1.070, 3)
        Bg_phs = pm.multipole(at, phs["B_g_0"][0], phs["m_Bg"][0], 3)
        Bg_hps = pm.multipole(at, 2 * hps["J_g_0"][0] - hps["A_g_0"][0], 1.40, 2)
        eQ = pm.E_C if MV == pm.M_J else pm.E_B
        psi2 = pm.PSI2_J if MV == pm.M_J else pm.PSI2_Y
        a_s = 0.30 if MV == pm.M_J else pm.alpha_s_2loop(pm.M_B_POLE)
        d0 = float(pm.dsdt_GPD_LO(W, at, Ag, Cg, 0.0, MV, eQ, psi2, a_s, 1.0))
        dp = float(pm.dsdt_GPD_LO(W, at, Ag, Cg, Bg_phs, MV, eQ, psi2, a_s, 1.0))
        dh = float(pm.dsdt_GPD_LO(W, at, Ag, Cg, Bg_hps, MV, eQ, psi2, a_s, 1.0))
        bg_rows.append({
            "meson": mname, "W": W, "abs_t": at, "xi": round(float(pm.xi_of(W, at, MV)), 3),
            "frac_shift_PHS22_Bg_rescaledAg0414": round((dp - d0) / max(d0, 1e-30), 4),
            "frac_shift_HPS24_Bg_mixedPHS22_mBg140": round((dh - d0) / max(d0, 1e-30), 4),
        })
    # Also compute native PHS22 (Ag0=0.429) and pure HPS24 (Ag0=0.501, m_Ag=m_Bg=1.262) at Y(10.6, 4.0)
    a_b_bg = pm.alpha_s_2loop(pm.M_B_POLE)
    d0_nat = float(pm.dsdt_GPD_LO(10.6, 4.0, pm.multipole(4.0, 0.429, 1.641, 3), pm.multipole(4.0, -0.4825, 1.07, 3), 0.0, pm.M_Y, pm.E_B, pm.PSI2_Y, a_b_bg, 1.0))
    dp_nat = float(pm.dsdt_GPD_LO(10.6, 4.0, pm.multipole(4.0, 0.429, 1.641, 3), pm.multipole(4.0, -0.4825, 1.07, 3), pm.multipole(4.0, 0.097, 4.0, 3), pm.M_Y, pm.E_B, pm.PSI2_Y, a_b_bg, 1.0))
    d0_ph = float(pm.dsdt_GPD_LO(10.6, 4.0, pm.multipole(4.0, 0.501, 1.262, 2), pm.multipole(4.0, -0.6425, 0.538, 2), 0.0, pm.M_Y, pm.E_B, pm.PSI2_Y, a_b_bg, 1.0))
    dh_ph = float(pm.dsdt_GPD_LO(10.6, 4.0, pm.multipole(4.0, 0.501, 1.262, 2), pm.multipole(4.0, -0.6425, 0.538, 2), pm.multipole(4.0, 0.009, 1.262, 2), pm.M_Y, pm.E_B, pm.PSI2_Y, a_b_bg, 1.0))
    bg_native = {
        "Y_10.6_4.0_native_PHS22_Ag0429_frac_shift": round((dp_nat - d0_nat) / d0_nat, 4),
        "Y_10.6_4.0_native_PHS22_Ag0429_ratio": round(dp_nat / d0_nat, 4),
        "Y_10.6_4.0_pure_HPS24_mBg1262_frac_shift": round((dh_ph - d0_ph) / d0_ph, 4),
    }
    sc_var = {}
    for mname, MV, mQ, mu_list, W_t, at_t in [
        ("J/psi", pm.M_J, 1.50, [1.0, 1.27, 1.50, 2.0, 3.0], 4.30, 2.0),
        ("Upsilon(1S)", pm.M_Y, 4.73, [2.37, 4.18, 4.73, 6.5, 9.46], 12.0, 1.5),
    ]:
        eQ = pm.E_C if MV == pm.M_J else pm.E_B
        psi2 = pm.PSI2_J if MV == pm.M_J else pm.PSI2_Y
        Ag = pm.multipole(at_t, 0.414, 1.262, 2); Cg = pm.multipole(at_t, -0.483, 1.070, 3)
        Aq = pm.multipole(at_t, 0.586, 1.477, 2); Cq = pm.multipole(at_t, -0.325, 0.81, 3)
        vals = {str(mu): float(pm.dsdt_GPD_NLO(W_t, at_t, Ag, Cg, Aq, Cq, MV=MV, eQ=eQ, psi2=psi2, mQ=mQ, muF=mu, mu0=2.0)) for mu in mu_list}
        v0 = vals[str(mQ)]
        sc_var[mname] = {
            "W": W_t, "abs_t": at_t, "ref_muF": mQ, "ref_dsdt": float(f"{v0:.4e}"),
            "ratios_to_ref": {k: round(v / v0, 3) for k, v in vals.items()},
        }
    res["systematics_budget"] = {"Bg_impact": bg_rows, "Bg_native_and_pure_checks": bg_native, "muF_scale_variation_NLO": sc_var}

    # 6. Functional-form extrapolation to t = 0 & realistic A_g(t) profile table
    extrap = {}
    d_j_all = pack_jpsi(EXPS_ALL)
    for pA, pC in [(2, 2), (2, 3), (3, 3)]:
        f_mz = fit_jpsi_model(d_j_all, "MZ", pA=pA, pC=pC)
        f_gl = fit_jpsi_model(d_j_real, "GPD_LO_legacy", pA=pA, pC=pC)
        for tag, ff in [(f"Jonly_MZ_({pA},{pC})", f_mz), (f"Jonly_GLO_({pA},{pC})", f_gl)]:
            mA, C0, mC = ff["params"]
            extrap[tag] = {
                "chi2_ndf": ff["chi2_ndf"], "m_A": mA, "C_g0": C0, "m_C": mC,
                "slope_Ag0": round(pA / mA**2, 4), "r_m_g_fm": ff["r_m_g_fm"], "r_s_g_fm": ff["r_s_g_fm"],
                "Ag_at_t": {str(tv): round(float(pm.multipole(tv, Ag0, mA, pA)), 4) for tv in [0.1, 0.2, 0.5, 1.0, 2.0, 4.0]},
            }
    # Add Mode-1 GPD-LO (3,3) explicitly
    extrap["Jonly_GLO_Mode1_(3,3)"] = {
        "m_A": th_m1[0], "C_g0": th_m1[1], "m_C": th_m1[2],
        "slope_Ag0": round(3.0 / th_m1[0]**2, 4),
        "r_m_g_fm": round(float(pm.radii_gluon(Ag0, th_m1[0], th_m1[1], 3)[0]), 4),
        "r_s_g_fm": round(float(pm.radii_gluon(Ag0, th_m1[0], th_m1[1], 3)[1]), 4),
        "Ag_at_t": {str(tv): round(float(pm.multipole(tv, Ag0, th_m1[0], 3)), 4) for tv in [0.1, 0.2, 0.5, 1.0, 2.0, 4.0]},
    }
    res["functional_form_extrapolation"] = extrap

    # 7. Forward-boundary dip analysis along Delta_perp = 0
    dip_info = {}
    for mname, MV, W_arr in [("J/psi", pm.M_J, np.linspace(4.04, 5.0, 200)), ("Upsilon(1S)", pm.M_Y, np.linspace(10.405, 13.0, 200))]:
        tlo_a = np.array([pm.t_bounds(w, MV)[0] for w in W_arr])
        xi_a = pm.xi_of(W_arr, tlo_a, MV); eta_a = pm.eta_of(W_arr, tlo_a, MV)
        Ag_a = pm.multipole(tlo_a, 0.414, 1.641, 3); Cg_a = pm.multipole(tlo_a, -0.483, 1.070, 3)
        dg_over_ag = 4.0 * Cg_a / Ag_a
        gpd_zero = -4.0 * pm.M_N**2 / tlo_a
        mz_zero = -1.0 / (eta_a**2)
        eQ = pm.E_C if MV == pm.M_J else pm.E_B
        psi2 = pm.PSI2_J if MV == pm.M_J else pm.PSI2_Y
        a_s = 0.30 if MV == pm.M_J else pm.alpha_s_2loop(pm.M_B_POLE)
        ds_glo = pm.dsdt_GPD_LO(W_arr, tlo_a, Ag_a, Cg_a, 0.0, MV, eQ, psi2, a_s, 1.0)
        i_min = int(np.argmin(np.abs(dg_over_ag - gpd_zero)))
        dip_info[mname] = {
            "closest_W_GeV": round(float(W_arr[i_min]), 3),
            "closest_abs_t_min": round(float(tlo_a[i_min]), 3),
            "xi_at_closest": round(float(xi_a[i_min]), 3),
            "Dg_over_Ag": round(float(dg_over_ag[i_min]), 3),
            "GPD_zero_locus": round(float(gpd_zero[i_min]), 3),
            "MZ_zero_locus": round(float(mz_zero[i_min]), 3),
            "dsdt_GLO_min_nb": float(f"{ds_glo[i_min]:.3e}"),
        }
    res["forward_boundary_dip_analysis"] = dip_info
    return res


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def make_plots(res_b, res_c, samples_store):
    plt.rcParams.update({"font.size": 10, "figure.dpi": 140})
    Ag0 = 0.414
    phs = DATA["lattice_mu2GeV"]["PHS22_tripole"]

    styles = [
        ("MZ_Jonly", "Holographic M-Z (J/ψ, 202 pts)", "C0", "-", 3, 3),
        ("GLO_Jonly_Mode1", "GPD LO Mode 1 (J/ψ ξ>0.4)", "C1", "--", 3, 3),
        ("GLO_Jonly_Mode2", "GPD LO Mode 2 (J/ψ ξ>0.4)", "C4", "-.", 3, 3),
        ("GLO_J+Y_100fb_W20_M1", "GPD LO (J/ψ + Υ W≤20, 100 fb⁻¹)", "C2", "-", 3, 3),
        ("GNLO_J+Y_100fb_W20_3p", "GPD NLO (J/ψ + Υ W≤20, 100 fb⁻¹)", "C3", ":", 2, 3),
    ]

    # Fig 1: A_g(t) and D_g(t)
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4))
    t_grid = np.linspace(0, 4.5, 200)
    for key, lbl, col, ls, pA, pC in styles:
        if key not in samples_store:
            continue
        fl = samples_store[key][::max(1, len(samples_store[key]) // 2000)]
        A_m = Ag0 / (1.0 + t_grid[None, :] / fl[:, 0:1]**2)**pA
        D_m = 4.0 * fl[:, 1:2] / (1.0 + t_grid[None, :] / fl[:, 2:3]**2)**pC
        a16, a50, a84 = np.percentile(A_m, [16, 50, 84], axis=0)
        d16, d50, d84 = np.percentile(D_m, [16, 50, 84], axis=0)
        axes[0].plot(t_grid, a50, color=col, ls=ls, lw=1.7, label=lbl)
        axes[0].fill_between(t_grid, a16, a84, color=col, alpha=0.14)
        axes[1].plot(t_grid, d50, color=col, ls=ls, lw=1.7, label=lbl)
        axes[1].fill_between(t_grid, d16, d84, color=col, alpha=0.14)
    axes[0].plot(t_grid, Ag0 / (1 + t_grid / phs["m_Ag"][0]**2)**3, "k:", lw=1.4, label="PHS22 Lattice (rescaled A_g(0)=0.414)")
    axes[1].plot(t_grid, phs["D_g_0"][0] / (1 + t_grid / phs["m_Dg"][0]**2)**3, "k:", lw=1.4, label="PHS22 Lattice (tripole)")
    axes[0].set_xlabel(r"$|t|$ [GeV$^2$]"); axes[0].set_ylabel(r"$A_g(t)$ at $\mu_0=2$ GeV")
    axes[1].set_xlabel(r"$|t|$ [GeV$^2$]"); axes[1].set_ylabel(r"$D_g(t)=4C_g(t)$ at $\mu_0=2$ GeV")
    axes[0].set_ylim(0, 0.45); axes[1].set_ylim(-5.8, 0.2)
    axes[0].legend(fontsize=7.2, loc="upper right"); axes[1].legend(fontsize=7.2, loc="lower right")
    axes[0].grid(alpha=0.25); axes[1].grid(alpha=0.25)
    fig.suptitle("Proton Gluon EMT Form Factors: World J/ψ Data (Both Modes) vs EIC Υ(1S) Forecast", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig_gff_and_mass_profile.png"))
    plt.close(fig)

    # Fig 2: Breit-frame profiles
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3))
    r_grid = np.linspace(0.02, 2.0, 150)
    for key, lbl, col, ls, pA, pC in styles:
        if key not in samples_store:
            continue
        fl = samples_store[key][::max(1, len(samples_store[key]) // 800)]
        em_list, pm_list = [], []
        for row in fl:
            eg, pg, _ = pm.breit_densities_gluon(r_grid, Ag0, row[0], row[1], row[2], pA=pA, pC=pC)
            em_list.append(r_grid**2 * eg); pm_list.append(r_grid**2 * pg)
        e16, e50, e84 = np.percentile(em_list, [16, 50, 84], axis=0)
        p16, p50, p84 = np.percentile(pm_list, [16, 50, 84], axis=0)
        axes[0].plot(r_grid, e50, color=col, ls=ls, lw=1.7, label=lbl)
        axes[0].fill_between(r_grid, e16, e84, color=col, alpha=0.14)
        axes[1].plot(r_grid, p50, color=col, ls=ls, lw=1.7, label=lbl)
        axes[1].fill_between(r_grid, p16, p84, color=col, alpha=0.14)
    axes[1].axhline(0, color="k", lw=0.8, alpha=0.5)
    axes[0].set_xlabel("r [fm]"); axes[0].set_ylabel(r"$r^2 \epsilon_g(r)$ [GeV/fm]")
    axes[1].set_xlabel("r [fm]"); axes[1].set_ylabel(r"$r^2 p_g(r)$ [GeV/fm]")
    axes[0].legend(fontsize=7.2); axes[1].legend(fontsize=7.2)
    axes[0].grid(alpha=0.25); axes[1].grid(alpha=0.25)
    fig.suptitle(r"Breit-Frame Gluon Mass & Pressure Profiles ($B_g=\bar{C}_g=0$)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig_breit_profiles.png"))
    plt.close(fig)

    # Fig 3: Upsilon forward cross section & zero locus
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2))
    W_u = np.linspace(10.42, 16.0, 200)
    tlo_u = np.array([pm.t_bounds(w, pm.M_Y)[0] for w in W_u])
    Ag_u = pm.multipole(tlo_u, 0.414, 1.641, 3); Cg_u = pm.multipole(tlo_u, -0.483, 1.070, 3)
    Aq_u = pm.multipole(tlo_u, 0.586, 1.477, 2); Cq_u = pm.multipole(tlo_u, -0.325, 0.810, 3)
    a_b = pm.alpha_s_2loop(pm.M_B_POLE)
    axes[0].semilogy(W_u, pm.dsdt_MZ(W_u, tlo_u, Ag_u, Cg_u, 0.414, pm.M_Y, pm.NE2_Y_MZ_ALG), label=r"M-Z (alg. $1/f_V^2 M_V^6$)")
    axes[0].semilogy(W_u, pm.dsdt_MZ(W_u, tlo_u, Ag_u, Cg_u, 0.414, pm.M_Y, pm.NE2_Y_MZ_LIT), color="C0", ls="--", alpha=0.65, label=r"M-Z (lit. Eq. VIII.63)")
    axes[0].semilogy(W_u, pm.dsdt_GPD_LO(W_u, tlo_u, Ag_u, Cg_u, 0.0, pm.M_Y, pm.E_B, pm.PSI2_Y, a_b, 1.0), color="C1", label=r"GPD-LO ($B_g=0$)")
    axes[0].semilogy(W_u, pm.dsdt_GPD_LO(W_u, tlo_u, Ag_u, Cg_u, pm.multipole(tlo_u, 0.097, 4.0, 3), pm.M_Y, pm.E_B, pm.PSI2_Y, a_b, 1.0), color="C1", ls="--", label=r"GPD-LO (PHS22 $B_g$)")
    axes[0].semilogy(W_u, pm.dsdt_GPD_NLO(W_u, tlo_u, pm.multipole(tlo_u, 0.414, 1.262, 2), Cg_u, Aq_u, Cq_u, MV=pm.M_Y, eQ=pm.E_B, psi2=pm.PSI2_Y, mQ=4.73, muF=4.73, mu0=2.0), color="C3", ls=":", lw=2.0, label="GPD-NLO (HPS24+PHS22)")
    axes[0].set_xlabel("W [GeV]"); axes[0].set_ylabel(r"$d\sigma/dt|_{t=t_{\min}}$ [nb/GeV$^2$]")
    axes[0].set_title(r"$\Upsilon(1S)$ Forward Cross Section (Common Lattice GFFs)")
    axes[0].legend(fontsize=7.2); axes[0].grid(alpha=0.25)

    eta_u = pm.eta_of(W_u, tlo_u, pm.M_Y)
    axes[1].plot(W_u, 4.0 * Cg_u / Ag_u, "k-", lw=2, label=r"PHS22 Lattice $D_g(t_{\min})/A_g(t_{\min})$")
    axes[1].plot(W_u, -4.0 * pm.M_N**2 / tlo_u, "C1--", lw=1.8, label=r"GPD exact zero $-4M_N^2/|t_{\min}|$")
    axes[1].plot(W_u, -1.0 / eta_u**2, "C0-.", lw=1.8, label=r"M-Z exact zero $-1/\eta^2$")
    axes[1].set_xlabel("W [GeV]"); axes[1].set_ylabel(r"$D_g / A_g$ ratio")
    axes[1].set_ylim(-5, 0.2); axes[1].set_title(r"Near-Threshold Zero Locus at $\Delta_\perp = 0$")
    axes[1].legend(fontsize=7.5); axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig_amplitude_comparison.png"))
    plt.close(fig)

    # Fig 4: Uncertainty contraction bar chart (populated runs!)
    fig, ax = plt.subplots(figsize=(9.6, 4.4))
    mc = res_c["mcmc_forecasts"]
    labels = ["GLO_Jonly_Mode1", "GLO_J+Y_100fb_xi025_M1", "GLO_J+Y_1000fb_xi04_M1",
              "GLO_J+Y_100fb_W20_shape_M1", "GLO_J+Y_100fb_W20_M1", "GLO_J+Y_300fb_W20_M1"]
    x = np.arange(len(labels)); w = 0.25
    mA_rel = [mc[k]["params"]["m_A"]["half68"] / mc[k]["params"]["m_A"]["median"] * 100 for k in labels]
    C0_rel = [mc[k]["params"]["C_g0"]["half68"] / abs(mc[k]["params"]["C_g0"]["median"]) * 100 for k in labels]
    rm_rel = [mc[k]["derived"]["r_m_g_fm"]["half68"] / mc[k]["derived"]["r_m_g_fm"]["median"] * 100 for k in labels]
    ax.bar(x - w, mA_rel, w, label=r"$\sigma(m_A)/m_A$ [%]")
    ax.bar(x, C0_rel, w, label=r"$\sigma(C_g(0))/|C_g(0)|$ [%]")
    ax.bar(x + w, rm_rel, w, label=r"$\sigma(r_m^g)/r_m^g$ [%]")
    ax.set_xticks(x)
    ax.set_xticklabels(["J/ψ only\n(Mode 1, ξ>0.4)", "+Υ 100 fb⁻¹\n(ξ>0.25)", "+Υ 1000 fb⁻¹\n(ξ>0.4)",
                        "+Υ 100 fb⁻¹\n(W≤20, shape)", "+Υ 100 fb⁻¹\n(W≤20, abs)", "+Υ 300 fb⁻¹\n(W≤20, abs)"], fontsize=8)
    ax.set_ylabel("68% Posterior Relative Uncertainty [%]")
    ax.set_title(r"Impact of EIC1 $\Upsilon(1S)$ Photoproduction on Gluon GFF Precision (GPD-LO, Converged MCMC)")
    ax.legend(); ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig_upsilon_sensitivity.png"))
    plt.close(fig)

    # Fig 5: 1D profile-chi2 double-well in GPD-LO (3,3) and secondary valley in GPD-NLO (2,3)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1))
    bp = res_b["bimodality_and_profiles"]
    p_lo = bp["profile_GLO_33_d4"]
    mA_lo = [r["m_A"] for r in p_lo]
    c2_lo = [r["chi2"] - min(x["chi2"] for x in p_lo) for r in p_lo]
    axes[0].plot(mA_lo, c2_lo, "o-", color="C1", lw=1.8, ms=4)
    axes[0].axhline(1.0, color="k", ls=":", lw=0.9, label=r"$\Delta\chi^2=1$")
    axes[0].axhline(4.0, color="gray", ls="--", lw=0.9, label=r"$\Delta\chi^2=4$")
    axes[0].annotate("Mode 1\n(r_m=0.92 fm)", xy=(2.10, 2.5), xytext=(1.62, 42), arrowprops=dict(arrowstyle="->", color="C1"), fontsize=8)
    axes[0].annotate("Mode 2\n(r_m=0.55 fm)", xy=(2.60, 0.0), xytext=(2.58, 42), arrowprops=dict(arrowstyle="->", color="C4"), fontsize=8)
    axes[0].set_ylim(-2, 110)
    axes[0].set_xlabel(r"$m_A$ [GeV]"); axes[0].set_ylabel(r"$\Delta\chi^2(m_A)$ (profiling $C_g(0), m_C$)")
    axes[0].set_title(r"GPD-LO (3,3) Bimodality on J/ψ ($\xi>0.4$, N=136)")
    axes[0].legend(fontsize=8); axes[0].grid(alpha=0.25)

    for key, lbl, col, ls in [
        ("profile_GNLO_23_d4_mu15", r"GPD-NLO (2,3) $\mu_F=1.50$ GeV", "C3", "-"),
        ("profile_GNLO_23_d4_muMJ", r"GPD-NLO (2,3) $\mu_F=M_{J/\psi}$", "C0", "--"),
    ]:
        pr = bp[key]
        cmin = min(x["chi2"] for x in pr)
        axes[1].plot([r["m_A"] for r in pr], [r["chi2"] - cmin for r in pr], "o" + ls, color=col, lw=1.7, ms=4, label=lbl)
    axes[1].set_ylim(-5, 220)
    axes[1].set_xlabel(r"$m_A$ [GeV]"); axes[1].set_ylabel(r"$\Delta\chi^2(m_A)$ (profiling $C_g(0), m_C$)")
    axes[1].set_title(r"GPD-NLO (2,3) Profile-$\chi^2$ & Secondary Valley ($\xi>0.4$)")
    axes[1].legend(fontsize=8); axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig_bimodality_and_profile.png"))
    plt.close(fig)


def main():
    t0 = time.time()
    print("Running Part A: verification, published benchmarks, M-Z audit...")
    res_a = part_a_verification()
    print(f"  Part A done in {time.time()-t0:.1f}s")

    t1 = time.time()
    print("Running Part B: world J/psi 202-pt fits, bimodality profiles, Rosenbluth...")
    res_b = part_b_jpsi_world()
    print(f"  Part B done in {time.time()-t1:.1f}s")

    t2 = time.time()
    print("Running Part C: converged reparameterized MCMC forecasts & convergence tables...")
    res_c, samples_store, th_m1, th_m2, th_j_mz, th_j_nlo = part_c_upsilon_forecast(res_b)
    print(f"  Part C done in {time.time()-t2:.1f}s")

    t3 = time.time()
    print("Running Part D: cross-model misspecification, RG bias, non-universality, NRQCD O(v^2)...")
    res_d = part_d_systematics(res_c, th_m1, th_m2, th_j_mz, th_j_nlo)
    print(f"  Part D done in {time.time()-t3:.1f}s")

    print("Generating 5 figures...")
    make_plots(res_b, res_c, samples_store)

    all_res = {
        "runtime_s": round(time.time() - t0, 1),
        "part_a_verification": res_a,
        "part_b_jpsi_world": res_b,
        "part_c_upsilon_forecast": res_c,
        "part_d_systematics": res_d,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(all_res, f, indent=1)
    print(f"ALL DONE in {time.time()-t0:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
