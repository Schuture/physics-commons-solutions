#!/usr/bin/env python3
"""Unified, apples-to-apples Bayesian robustness suite for DESI DR2 dark-energy history (PC-015119).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 run_all.py [b1 b2 ... | all]
"""
import json
import os
import sys
import time
import numpy as np
from scipy.special import kv, logsumexp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import cosmology as co
import likelihood as lk
import inference as inf

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)

# Identical uniform cosmological base priors across ALL models (cancel in Bayes factors vs LCDM)
BASE_LO = np.array([0.015, 0.10, 0.40], dtype=np.float64)
BASE_HI = np.array([0.030, 0.20, 1.00], dtype=np.float64)
LOG_BASE_VOL = float(np.sum(np.log(BASE_HI - BASE_LO)))

# Dense redshift grid for posterior diagnostics w(z), phantom crossing, z_c, f_DE peak
Z_DIAG = np.concatenate([np.linspace(0.0, 1.0, 101), np.linspace(1.02, 2.5, 75), np.linspace(2.55, 3.5, 20)])
A_DIAG = 1.0 / (1.0 + Z_DIAG)
SN_LIST = ["none", "pantheonplus", "union3", "desy5", "dovekie"]


def _base_logprior(theta):
    b = theta[:, :3]
    ok = np.all((b >= BASE_LO[None, :]) & (b <= BASE_HI[None, :]), axis=1)
    return np.where(ok, -LOG_BASE_VOL, -np.inf)


def _gauss_lp(x, mu, sig):
    return -0.5 * ((x - mu) / sig) ** 2 - np.log(sig * np.sqrt(2.0 * np.pi))


def _make_prior(kind, d_de, **kw):
    """Return (logprior_fn, prior_sample_fn, step_scales, x0_de, info_dict)."""
    base_steps = np.array([1.5e-4, 1.2e-3, 6e-3], dtype=np.float64)
    if kind == "LCDM":
        return (
            lambda th: _base_logprior(th),
            lambda n, rng: rng.uniform(BASE_LO, BASE_HI, size=(n, 3)),
            base_steps,
            np.array([]),
            {"prior_kind": "LCDM"},
        )
    elif kind == "wCDM_gauss":
        sig = kw["sig"]
        def lp(th):
            return _base_logprior(th) + _gauss_lp(th[:, 3], -1.0, sig)
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            w = rng.normal(-1.0, sig, size=(n, 1))
            return np.hstack([b, w])
        return lp, ps, np.concatenate([base_steps, [min(0.15, sig)]]), np.array([-1.0]), {"prior_kind": f"N(-1,{sig})"}
    elif kind == "wCDM_box":
        lo, hi = kw.get("lo", -3.0), kw.get("hi", 1.0)
        lvol = np.log(hi - lo)
        def lp(th):
            ok = (th[:, 3] >= lo) & (th[:, 3] <= hi)
            return _base_logprior(th) + np.where(ok, -lvol, -np.inf)
        def ps(n, rng):
            return np.hstack([rng.uniform(BASE_LO, BASE_HI, size=(n, 3)), rng.uniform(lo, hi, size=(n, 1))])
        return lp, ps, np.concatenate([base_steps, [0.1]]), np.array([-1.0]), {"prior_kind": f"U[{lo},{hi}]"}
    elif kind == "desi_box":
        # Exact DESI DR2 Table 1: w0 in [-3, 1], wa in [-3, 2], w0 + wa < 0 (exact area = 15.5)
        lvol = np.log(15.5)
        def lp(th):
            w0, wa = th[:, 3], th[:, 4]
            ok = (w0 >= -3.0) & (w0 <= 1.0) & (wa >= -3.0) & (wa <= 2.0) & (w0 + wa < 0.0)
            return _base_logprior(th) + np.where(ok, -lvol, -np.inf)
        def ps(n, rng):
            out = []
            while len(out) < n:
                w0 = rng.uniform(-3.0, 1.0, size=2 * (n - len(out)))
                wa = rng.uniform(-3.0, 2.0, size=2 * (n - len(out)))
                ok = w0 + wa < 0.0
                if np.any(ok):
                    out.append(np.column_stack([w0[ok], wa[ok]]))
                if sum(len(a) for a in out) >= n:
                    break
            de = np.vstack(out)[:n]
            return np.hstack([rng.uniform(BASE_LO, BASE_HI, size=(n, 3)), de])
        return lp, ps, np.concatenate([base_steps, [0.12, 0.35]]), np.array([-0.75, -0.75]), {"prior_kind": "DESI_box"}
    elif kind == "li26_box":
        # Exact Li+26 (2511.22512) Table 1: w0 in [-3, 2], wa in [-8, 3] (area = 55)
        lvol = np.log(55.0)
        def lp(th):
            w0, wa = th[:, 3], th[:, 4]
            ok = (w0 >= -3.0) & (w0 <= 2.0) & (wa >= -8.0) & (wa <= 3.0)
            return _base_logprior(th) + np.where(ok, -lvol, -np.inf)
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            w0 = rng.uniform(-3.0, 2.0, size=(n, 1))
            wa = rng.uniform(-8.0, 3.0, size=(n, 1))
            return np.hstack([b, w0, wa])
        return lp, ps, np.concatenate([base_steps, [0.12, 0.4]]), np.array([-0.75, -0.8]), {"prior_kind": "Li26_box"}
    elif kind == "matched_gauss":
        sig0 = kw["sig0"]
        sig_wa = kw["sig_wa"]
        mu_wa = kw.get("mu_wa", 0.0)
        wa_min = kw.get("wa_min", -np.inf)
        # Note: if Pade01, restrict wa > -0.99 (renormalized normal! compute exact norm factor)
        from scipy.stats import norm as sp_norm
        cdf_tail = float(sp_norm.cdf((wa_min - mu_wa) / sig_wa)) if np.isfinite(wa_min) else 0.0
        log_renorm = -np.log(max(1.0 - cdf_tail, 1e-30))
        def lp(th):
            w0, wa = th[:, 3], th[:, 4]
            ok = wa > wa_min
            return _base_logprior(th) + _gauss_lp(w0, -1.0, sig0) + np.where(ok, _gauss_lp(wa, mu_wa, sig_wa) + log_renorm, -np.inf)
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            w0 = rng.normal(-1.0, sig0, size=(n, 1))
            if np.isfinite(wa_min):
                u = rng.uniform(cdf_tail, 1.0, size=n)
                wa = (mu_wa + sig_wa * sp_norm.ppf(u))[:, None]
            else:
                wa = rng.normal(mu_wa, sig_wa, size=(n, 1))
            return np.hstack([b, w0, wa])
        return lp, ps, np.concatenate([base_steps, [min(0.12, sig0), min(0.4, 0.6 * sig_wa)]]), np.array([-0.8, -0.3 * sig_wa]), {
            "prior_kind": kw.get("label", "matched"), "sig0": sig0, "sig_wa": sig_wa, "wa_min": float(wa_min) if np.isfinite(wa_min) else None
        }
    elif kind == "pade_gen":
        sig0, sig_wa = kw["sig0"], kw["sig_wa"]
        b_lo, b_hi = kw["b_lo"], kw["b_hi"]
        lbv = np.log(b_hi - b_lo)
        def lp(th):
            w0, wa, b = th[:, 3], th[:, 4], th[:, 5]
            ok = (b >= b_lo) & (b <= b_hi)
            return _base_logprior(th) + _gauss_lp(w0, -1.0, sig0) + _gauss_lp(wa, 0.0, sig_wa) + np.where(ok, -lbv, -np.inf)
        def ps(n, rng):
            bs = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            w0 = rng.normal(-1.0, sig0, size=(n, 1))
            wa = rng.normal(0.0, sig_wa, size=(n, 1))
            bv = rng.uniform(b_lo, b_hi, size=(n, 1))
            return np.hstack([bs, w0, wa, bv])
        return lp, ps, np.concatenate([base_steps, [0.12, 0.4, 0.5]]), np.array([-0.75, -0.8, 0.5 * (b_lo + b_hi) if b_lo >= 0 else 0.5]), {
            "prior_kind": f"Pade_gen_b[{b_lo},{b_hi}]", "sig0": sig0, "sig_wa": sig_wa
        }
    elif kind == "thawing_alg":
        # DESI DR2 Table 1: w0 in [-1, 1], p in [0, 30] (strictly w >= -1!)
        lvol = np.log(2.0 * 30.0)
        def lp(th):
            w0, p = th[:, 3], th[:, 4]
            ok = (w0 >= -1.0) & (w0 <= 1.0) & (p >= 0.0) & (p <= 30.0)
            return _base_logprior(th) + np.where(ok, -lvol, -np.inf)
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            w0 = rng.uniform(-1.0, 1.0, size=(n, 1))
            p = rng.uniform(0.0, 30.0, size=(n, 1))
            return np.hstack([b, w0, p])
        return lp, ps, np.concatenate([base_steps, [0.06, 2.0]]), np.array([-0.85, 5.0]), {"prior_kind": "DESI_thawing_alg"}
    elif kind == "thawing_fixed_p":
        sig = kw.get("sig", 0.5)
        from scipy.stats import norm as sp_norm
        def lp(th):
            w0 = th[:, 3]
            ok = w0 >= -1.0
            return _base_logprior(th) + np.where(ok, _gauss_lp(w0, -1.0, sig) + np.log(2.0), -np.inf)
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            w0 = -1.0 + np.abs(rng.normal(0.0, sig, size=(n, 1)))
            return np.hstack([b, w0])
        return lp, ps, np.concatenate([base_steps, [0.08]]), np.array([-0.9]), {"prior_kind": f"HN(-1,{sig})"}
    elif kind == "mv_gauss":
        # Multivariate zero-mean Gaussian prior with covariance C_prior (or precision P_prior)
        sigs = np.asarray(kw["sigs"], dtype=np.float64)
        mean = np.zeros(d_de, dtype=np.float64)
        def lp(th):
            de = th[:, 3:]
            return _base_logprior(th) - 0.5 * np.sum((de / sigs[None, :]) ** 2, axis=1) - np.sum(np.log(sigs * np.sqrt(2.0 * np.pi)))
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            de = rng.normal(0.0, sigs[None, :], size=(n, d_de))
            return np.hstack([b, de])
        steps = np.concatenate([base_steps, np.minimum(0.25, 0.35 * sigs)])
        return lp, ps, steps, mean, {"prior_kind": kw.get("label", "mv_gauss"), "sigs": sigs.tolist()}
    elif kind == "rw_spline":
        # Random walk prior on K knot deviations delta_0..delta_{K-1}:
        # delta_0 ~ N(0, sig0^2), delta_j - delta_{j-1} ~ N(0, sig_d^2)
        sig0, sig_d = kw["sig0"], kw["sig_d"]
        lconst = -np.log(sig0 * np.sqrt(2.0 * np.pi)) - (d_de - 1) * np.log(sig_d * np.sqrt(2.0 * np.pi))
        def lp(th):
            de = th[:, 3:]
            q = (de[:, 0] / sig0) ** 2 + np.sum((np.diff(de, axis=1) / sig_d) ** 2, axis=1)
            return _base_logprior(th) - 0.5 * q + lconst
        def ps(n, rng):
            b = rng.uniform(BASE_LO, BASE_HI, size=(n, 3))
            d0 = rng.normal(0.0, sig0, size=(n, 1))
            incs = rng.normal(0.0, sig_d, size=(n, d_de - 1))
            de = np.cumsum(np.hstack([d0, incs]), axis=1)
            return np.hstack([b, de])
        steps = np.concatenate([base_steps, np.full(d_de, min(0.2, 0.4 * sig_d))])
        return lp, ps, steps, np.zeros(d_de), {"prior_kind": f"RW(s0={sig0},sd={sig_d})"}
    else:
        raise ValueError(f"Unknown prior kind: {kind}")


def _make_diag_fn(model_spec, z_diag=Z_DIAG):
    """Build function (p_de, z_diag) -> (w_grid, lnf_grid)."""
    a_diag = 1.0 / (1.0 + z_diag)
    spec = dict(model_spec)
    if spec["type"] == "2param" and spec["name"] in ("EXP", "LOGb", "SIN"):
        nm = spec["name"]
        g_diag = co.two_param_shape(nm, a_diag)
        _, I_g = co.precompute_linear_basis_integrals(
            lambda aa: co.two_param_shape(nm, aa)[None, :], z_diag, n_gl_int=96, z_split=3.5
        )
        ln_a = np.log(a_diag)
        def fn(p_de, zd):
            w0, wa = p_de[:, 0:1], p_de[:, 1:2]
            return w0 + wa * g_diag[None, :], -3.0 * (1.0 + w0) * ln_a[None, :] + wa * I_g[0][None, :]
        return fn
    elif spec["type"] == "LinearBasis":
        z_sp = spec.get("z_split", 3.5)
        Phi_d, I_d = co.precompute_linear_basis_integrals(spec["basis_func"], z_diag, n_gl_int=96, z_split=z_sp)
        def fn(p_de, zd):
            return -1.0 + p_de @ Phi_d, p_de @ I_d
        return fn
    else:
        def fn(p_de, zd):
            return co.de_w_and_lnf(spec, a_diag, p_de)
        return fn


def _shape_norm_factors():
    """Exact |g(z=1)| and L2([0,2]) RMS factors for every 2-param shape."""
    z_q = np.linspace(0.0, 2.0, 2001)
    a_q = 1.0 / (1.0 + z_q)
    out = {}
    for nm in co.TWO_PARAM_MODELS:
        g1 = abs(float(co.two_param_shape(nm, 0.5)))
        gl2 = float(np.sqrt(np.trapezoid(co.two_param_shape(nm, a_q) ** 2, z_q) / 2.0))
        out[nm] = {"g_z1": g1, "g_L2_02": gl2}
    # Linearized Pade01 around w0=-1: w(a) = -1/(1+wa*(1-a)) ~ -1 + wa*(1-a) => identical to CPL!
    out["Pade01"] = {"g_z1": 0.5, "g_L2_02": out["CPL"]["g_L2_02"]}
    return out


SHAPE_NORMS = _shape_norm_factors()


def _wrap_noncrossing(logprior_fn, prior_sample_fn, diag_fn, model_spec, rng_pi, n_mc_pi=200000):
    """Wrap prior to enforce w(z) >= -1 everywhere on Z_DIAG, computing exact prior probability pi_NC."""
    ps_raw = prior_sample_fn(n_mc_pi, rng_pi)
    w_pr, _ = diag_fn(ps_raw[:, 3:], Z_DIAG)
    ok_pr = np.all(w_pr >= -1.0, axis=1)
    pi_nc = float(np.mean(ok_pr))
    if pi_nc <= 0.0:
        raise RuntimeError("Zero non-crossing prior probability")
    log_pi_nc = np.log(pi_nc)

    def lp_nc(th):
        lp = logprior_fn(th)
        ok = np.isfinite(lp)
        out = np.full(len(th), -np.inf, dtype=np.float64)
        if np.any(ok):
            w_g, _ = diag_fn(th[ok, 3:], Z_DIAG)
            nc = np.all(w_g >= -1.0, axis=1)
            tmp = np.full(int(np.sum(ok)), -np.inf, dtype=np.float64)
            tmp[nc] = lp[ok][nc] - log_pi_nc
            out[ok] = tmp
        return out

    # Pick a guaranteed valid initial point inside non-crossing region (closest to LCDM with w0=-0.95)
    valid_pts = ps_raw[ok_pr]
    # Choose one near w ~ -0.95 (low deviation from LCDM)
    w_v = w_pr[ok_pr]
    dist = np.sum((w_v + 0.95) ** 2, axis=1)
    x0_nc = valid_pts[int(np.argmin(dist))]
    return lp_nc, pi_nc, x0_nc


def _run_model(lik, model_spec, prior_kind, d_de, rng, n_eval=50000, n_adapt=15000, n_rounds=3,
               n_comp=3, diag_fn=None, compute_diag=True, **pkw):
    lik.set_model(model_spec)
    lp_fn, ps_fn, steps, x0_de, pinfo = _make_prior(prior_kind, d_de, **pkw)
    x0 = np.concatenate([[0.02223, 0.14208, 0.675], x0_de])
    ll_fn = lambda th: -0.5 * lik.chi2_batch(th)
    res = inf.ais_evidence(ll_fn, lp_fn, x0, steps, rng,
                           n_adapt=n_adapt, n_eval=n_eval, n_rounds=n_rounds, n_comp=n_comp)
    k_tot = 3 + d_de
    n_obs = 13 + 3 + lik.n_sn
    aic = res["chi2_map"] + 2.0 * k_tot
    bic = res["chi2_map"] + k_tot * np.log(n_obs)
    rec = {
        "lnZ": res["lnZ"], "lnZ_err": res["lnZ_err"], "ess": res["ess"],
        "max_w_frac": res["max_w_frac"], "n_eval": n_eval, "n_fin": res["n_fin"],
        "mean_lnL": res["mean_lnL"], "occam_kl": res["occam_kl"],
        "chi2_map": res["chi2_map"], "p_D": res["p_D"], "dic": res["dic"],
        "aic": float(aic), "bic": float(bic), "k_tot": k_tot, "d_de": d_de,
        "theta_mean": res["theta_mean"].tolist(), "theta_std": res["theta_std"].tolist(),
        "x_map": res["x_map"].tolist(),
        "Om_mean": float(np.average((res["samples"][:, 1] + lik.wnu) / res["samples"][:, 2] ** 2, weights=res["w_norm"])),
        "prior": pinfo,
    }
    if compute_diag:
        if diag_fn is None:
            diag_fn = _make_diag_fn(model_spec)
        rec["diag"] = inf.compute_de_diagnostics(diag_fn, res["samples"], res["w_norm"], Z_DIAG, rng=rng)
    return rec, res, (lp_fn, ps_fn, diag_fn)


def run_block1_validation():
    """Block 1: Calibration, quadrature/compression/sampler convergence, and AIS vs SMC cross-check."""
    t0 = time.time()
    rng = np.random.default_rng(202601)
    out = {"shape_norms": SHAPE_NORMS}

    # 1a. Planck 2018 Table 2 calibration check
    cal = []
    for name, wb, wc, h, zs_ref, rs_ref, zd_ref, rd_ref, th_ref in [
        ("TT+lowE", 0.02212, 0.1206, 0.6688, 1090.30, 144.46, 1059.62, 147.21, 1.04077),
        ("TTTEEE+lowE+lens", 0.02237, 0.1200, 0.6736, 1089.92, 144.43, 1059.94, 147.09, 1.04110),
        ("TTTEEE+lowE", 0.02236, 0.1202, 0.6727, 1089.95, 144.39, 1059.93, 147.05, 1.04109),
    ]:
        wbc = wb + wc; wm = wbc + 0.06 / 93.14
        zs = float(co.z_star_tau1(wb, wm))
        zd = float(co.z_drag_aizpuru(wb, wm))
        rs_s = float(co.sound_horizon_integral(wb, wbc, zs, 0.06, 128)[0])
        rs_d = float(co.sound_horizon_integral(wb, wbc, zd, 0.06, 128)[0])
        x, wt = np.polynomial.legendre.leggauss(128)
        z = 0.5 * zs * (x + 1.0); a = 1.0 / (1.0 + z)
        wde = h ** 2 - wbc - co.OMEGA_R_UR_006 - co.WNU_006
        E100 = np.sqrt(wbc / a ** 3 + co.OMEGA_R_UR_006 / a ** 4 + co.OMEGA_NU_REL_006 * (1.0 + (co.AY_006 * a) ** 1.83) ** (1.0 / 1.83) / a ** 4 + wde)
        DM = (co.C_KM_S / 100.0) * 0.5 * zs * np.sum(wt / E100)
        cal.append(dict(
            case=name, z_star=zs, z_star_ref=zs_ref, z_d=zd, z_d_ref=zd_ref,
            r_star=rs_s, r_star_ref=rs_ref, r_d=rs_d, r_d_ref=rd_ref,
            theta100=100.0 * rs_s / DM, theta100_ref=th_ref,
        ))
    out["planck_calibration"] = cal

    # 1b. Quadrature convergence (n_gl_low, n_gl_high)
    quad_conv = []
    pts = np.tile([0.02223, 0.14208, 0.67, -0.75, -0.85], (500, 1))
    pts += rng.normal(0.0, [1e-4, 1e-3, 0.01, 0.08, 0.2], pts.shape)
    lik_ref = lk.JointLikelihood(DATA_DIR, sn_name="desy5", cmb_mode="desi25", n_gl_low=96, n_gl_high=128)
    lik_ref.set_model({"type": "2param", "name": "CPL"})
    c_ref = lik_ref.chi2_batch(pts)
    for nl, nh in [(24, 32), (36, 48), (72, 96)]:
        lik_q = lk.JointLikelihood(DATA_DIR, sn_name="desy5", cmb_mode="desi25", n_gl_low=nl, n_gl_high=nh)
        lik_q.set_model({"type": "2param", "name": "CPL"})
        cq = lik_q.chi2_batch(pts)
        quad_conv.append(dict(n_gl_low=nl, n_gl_high=nh, max_dchi2=float(np.max(np.abs(cq - c_ref)))))
    out["quad_convergence"] = quad_conv

    # 1c. Sampler convergence (AIS n_eval = 20k, 60k, 200k vs SMC n_particles = 2k, 4k, 8k)
    samp_conv = []
    lik_d5 = lk.JointLikelihood(DATA_DIR, sn_name="desy5", cmb_mode="desi25")
    lik_no = lk.JointLikelihood(DATA_DIR, sn_name="none", cmb_mode="desi25")
    lik_pp = lk.JointLikelihood(DATA_DIR, sn_name="pantheonplus", cmb_mode="desi25")
    lik_u3 = lk.JointLikelihood(DATA_DIR, sn_name="union3", cmb_mode="desi25")
    lik_dv = lk.JointLikelihood(DATA_DIR, sn_name="dovekie", cmb_mode="desi25")
    sn_liks = {"none": lik_no, "pantheonplus": lik_pp, "union3": lik_u3, "desy5": lik_d5, "dovekie": lik_dv}

    # Build representative test cases including curved no-SN CPL, 3-param Pade_gen, Cheb N=3, Spline K=5, GP RBF l=0.4
    def _cheb_spec(N, z_max=3.5):
        def bf(a):
            z = np.clip(1.0 / a - 1.0, 0.0, z_max)
            x = 2.0 * z / z_max - 1.0
            return co._cheb_T_all(x, N)
        return {"type": "LinearBasis", "basis_func": bf, "z_split": z_max}

    def _spline_spec(K, z_max=3.5):
        knots = np.linspace(1.0 / (1.0 + z_max), 1.0, K)
        return {"type": "LinearBasis", "basis_func": lambda a: co._natural_cubic_spline_basis(a, knots), "z_split": z_max}

    def _gp_spec(ell, kernel="rbf", space="a", z_max=3.5, var_tol=1e-4, max_rank=None):
        gb = co.GPBasis(ell, kernel=kernel, space=space, z_max=z_max, n_grid=100, var_tol=var_tol, max_rank=max_rank)
        return {"type": "LinearBasis", "basis_func": lambda a: gb.eval_basis(a, highz_mode="clamp"),
                "z_split": z_max, "gp_rank": gb.rank, "var_captured": gb.var_captured}

    # AIS n_eval sweep on DESY5 CPL + none CPL + DESY5 Cheb N=3 + DESY5 GP RBF l=0.4
    ais_cases = [
        ("desy5_CPL", lik_d5, {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
        ("none_CPL", lik_no, {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
        ("desy5_Cheb3", lik_d5, _cheb_spec(3), "mv_gauss", 4, dict(sigs=[1.0] * 4)),
        ("desy5_GP_RBF_0.4", lik_d5, _gp_spec(0.4, "rbf"), "mv_gauss", 5, dict(sigs=[1.0] * 5)),
    ]
    ais_sweep = []
    for label, lik, spec, pk, d_de, pkw in ais_cases:
        for ne in [20000, 60000, 200000]:
            rec, _, _ = _run_model(lik, spec, pk, d_de, np.random.default_rng(101 + ne),
                                   n_eval=ne, n_adapt=min(20000, ne // 3), compute_diag=False, **pkw)
            ais_sweep.append(dict(case=label, n_eval=ne, lnZ=rec["lnZ"], lnZ_err=rec["lnZ_err"], ess=rec["ess"], max_w_frac=rec["max_w_frac"]))
            print(f"[B1 AIS] {label:18s} N={ne:6d}: lnZ={rec['lnZ']:10.4f} ± {rec['lnZ_err']:.4f}  ESS={rec['ess']:.0f}")
    out["ais_convergence"] = ais_sweep

    # SMC convergence + AIS vs SMC cross-check across 12 diverse models/datasets
    smc_xcheck = []
    xc_cases = [
        ("none", "LCDM", {"type": "LCDM"}, "LCDM", 0, {}),
        ("none", "CPL_m1", {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
        ("pantheonplus", "CPL_m1", {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
        ("union3", "BA_m1", {"type": "2param", "name": "BA"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0)),
        ("desy5", "LCDM", {"type": "LCDM"}, "LCDM", 0, {}),
        ("desy5", "CPL_m1", {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
        ("desy5", "JBP_desi", {"type": "2param", "name": "JBP"}, "desi_box", 2, {}),
        ("desy5", "Pade_gen", {"type": "Pade_gen"}, "pade_gen", 3, dict(sig0=1.0, sig_wa=2.0, b_lo=-0.8, b_hi=5.0)),
        ("desy5", "Cheb3", _cheb_spec(3), "mv_gauss", 4, dict(sigs=[1.0] * 4)),
        ("desy5", "Spline5", _spline_spec(5), "mv_gauss", 5, dict(sigs=[1.0] * 5)),
        ("desy5", "GP_RBF_0.4", _gp_spec(0.4, "rbf"), "mv_gauss", 5, dict(sigs=[1.0] * 5)),
        ("dovekie", "CPL_m1", {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
    ]
    for sn, mname, spec, pk, d_de, pkw in xc_cases:
        lik = sn_liks[sn]
        rec_a, _, (lp_fn, ps_fn, _) = _run_model(lik, spec, pk, d_de, np.random.default_rng(500),
                                                 n_eval=50000, n_adapt=15000, compute_diag=False, **pkw)
        ll_fn = lambda th: -0.5 * lik.chi2_batch(th)
        res_s = inf.smc_evidence(ll_fn, ps_fn, lp_fn, np.random.default_rng(700), n_particles=4000, ess_frac=0.65, n_mcmc=14)
        diff = rec_a["lnZ"] - res_s["lnZ"]
        smc_xcheck.append(dict(sn=sn, model=mname, lnZ_ais=rec_a["lnZ"], lnZ_ais_err=rec_a["lnZ_err"],
                               lnZ_smc=res_s["lnZ"], diff=diff, smc_steps=res_s["n_steps"], ess_ais=rec_a["ess"]))
        print(f"[B1 SMC] {sn:12s} {mname:12s}: AIS={rec_a['lnZ']:10.4f}±{rec_a['lnZ_err']:.4f}  SMC={res_s['lnZ']:10.4f}  diff={diff:+.4f}  steps={res_s['n_steps']}")
    out["ais_vs_smc"] = smc_xcheck

    # SMC particle count sweep on desy5_CPL & desy5_Pade_gen & desy5_Cheb3
    smc_sweep = []
    for label, spec, pk, d_de, pkw in [
        ("desy5_CPL", {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0)),
        ("desy5_Cheb3", _cheb_spec(3), "mv_gauss", 4, dict(sigs=[1.0] * 4)),
    ]:
        lik_d5.set_model(spec)
        lp_fn, ps_fn, _, _, _ = _make_prior(pk, d_de, **pkw)
        ll_fn = lambda th: -0.5 * lik_d5.chi2_batch(th)
        for np_c in [2000, 4000, 8000]:
            rs = inf.smc_evidence(ll_fn, ps_fn, lp_fn, np.random.default_rng(900 + np_c), n_particles=np_c, ess_frac=0.65, n_mcmc=14)
            smc_sweep.append(dict(case=label, n_particles=np_c, lnZ_smc=rs["lnZ"], steps=rs["n_steps"]))
            print(f"[B1 SMC-N] {label:12s} Np={np_c}: lnZ={rs['lnZ']:10.4f} steps={rs['n_steps']}")
    out["smc_convergence"] = smc_sweep

    # GP KL truncation convergence (n_grid, var_tol) on DESY5 for RBF, Matern52, Matern32 at l=0.25
    gp_conv = []
    for kern in ["rbf", "matern52", "matern32"]:
        for vtol, ng in [(1e-2, 60), (1e-3, 80), (1e-4, 100)]:
            gb = co.GPBasis(0.25, kernel=kern, space="a", z_max=3.5, n_grid=ng, var_tol=vtol, max_rank=16)
            spec = {"type": "LinearBasis", "basis_func": lambda a, gb=gb: gb.eval_basis(a, "clamp"), "z_split": 3.5}
            rec, _, _ = _run_model(lik_d5, spec, "mv_gauss", gb.rank, np.random.default_rng(333),
                                   n_eval=60000, n_adapt=15000, compute_diag=False, sigs=[1.0] * gb.rank)
            gp_conv.append(dict(kernel=kern, ell=0.25, var_tol=vtol, n_grid=ng, rank=gb.rank,
                                var_captured=gb.var_captured, lnZ=rec["lnZ"], lnZ_err=rec["lnZ_err"], ess=rec["ess"]))
            print(f"[B1 GP-conv] {kern:8s} vtol={vtol:.0e} ng={ng} r={gb.rank:2d} (vc={gb.var_captured:.5f}): lnZ={rec['lnZ']:10.4f}±{rec['lnZ_err']:.4f}")
    out["gp_kl_convergence"] = gp_conv

    # 1d. Re-check desy5 Pade_gen using exact 1D quadrature over b against SMC (for fixed sig_wa=2.0)
    b_grid_xc = np.array([-0.8, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 1.75, 2.75, 3.875, 5.0])
    wb_xc = np.zeros_like(b_grid_xc)
    wb_xc[0] = 0.5 * (b_grid_xc[1] - b_grid_xc[0])
    wb_xc[-1] = 0.5 * (b_grid_xc[-1] - b_grid_xc[-2])
    wb_xc[1:-1] = 0.5 * (b_grid_xc[2:] - b_grid_xc[:-2])
    wb_xc /= np.sum(wb_xc)
    lik_d5.set_model({"type": "Pade_gen"})
    lnZ_bx = []
    for bv in b_grid_xc:
        def ll_bx(th, bv=float(bv)):
            return -0.5 * lik_d5.chi2_batch(np.column_stack([th, np.full(len(th), bv)]))
        lp_bx, _, st_bx, x0_bx, _ = _make_prior("matched_gauss", 2, sig0=1.0, sig_wa=2.0)
        rx = inf.ais_evidence(ll_bx, lp_bx, np.concatenate([[0.02223, 0.14208, 0.675], x0_bx]), st_bx,
                              np.random.default_rng(888), n_adapt=15000, n_eval=50000, n_rounds=3, n_comp=3)
        lnZ_bx.append(rx["lnZ"])
    lnZ_pg_quad = float(logsumexp(np.array(lnZ_bx) + np.log(wb_xc)))
    print(f"[B1 PadeGen 1D-quad] lnZ={lnZ_pg_quad:.4f} (vs SMC -843.0534, diff={lnZ_pg_quad - (-843.0534):+.4f})")
    out["padegen_1dquad_vs_smc"] = {"lnZ_quad": lnZ_pg_quad, "lnZ_smc": -843.0534, "diff": lnZ_pg_quad + 843.0534}

    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "block1_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[B1 done in {out['elapsed_s']}s]")


def run_block2_parametric():
    """Block 2: Unified comparison of LCDM, wCDM, 8 two-param forms, Pade_gen, and thawing across priors & 5 datasets."""
    t0 = time.time()
    rng = np.random.default_rng(202602)
    out = {}

    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        sn_res = {}

        # Baseline LCDM
        rec_l, _, _ = _run_model(lik, {"type": "LCDM"}, "LCDM", 0, rng, n_eval=60000, n_adapt=15000, compute_diag=False)
        lnZ_l = rec_l["lnZ"]
        chi2_l = rec_l["chi2_map"]
        sn_res["LCDM"] = rec_l
        print(f"[B2] {sn:12s} LCDM: lnZ={lnZ_l:.4f}±{rec_l['lnZ_err']:.4f}  chi2={chi2_l:.3f}")

        # wCDM (box and Gaussian widths)
        for lbl, pk, kw in [
            ("wCDM_DESIbox", "wCDM_box", dict(lo=-3.0, hi=1.0)),
            ("wCDM_s0.25", "wCDM_gauss", dict(sig=0.25)),
            ("wCDM_s0.5", "wCDM_gauss", dict(sig=0.5)),
            ("wCDM_s1.0", "wCDM_gauss", dict(sig=1.0)),
            ("wCDM_s2.0", "wCDM_gauss", dict(sig=2.0)),
        ]:
            rec, _, _ = _run_model(lik, {"type": "wCDM"}, pk, 1, rng, n_eval=60000, n_adapt=15000, **kw)
            rec["lnB"] = rec["lnZ"] - lnZ_l
            rec["dchi2"] = rec["chi2_map"] - chi2_l
            rec["dAIC"] = rec["aic"] - rec_l["aic"]
            rec["dBIC"] = rec["bic"] - rec_l["bic"]
            sn_res[lbl] = rec

        # Thawing (strictly w >= -1): DESI DR2 Eq. (15) algebraic thawing (b=0.5) & simplified power-law (b=0)
        for nm, spec, pk, d_de, kw in [
            ("Thawing_p1_s0.5", {"type": "Thawing", "p_fixed": 1.0, "b": 0.0}, "thawing_fixed_p", 1, dict(sig=0.5)),
            ("Thawing_p2_s0.5", {"type": "Thawing", "p_fixed": 2.0, "b": 0.0}, "thawing_fixed_p", 1, dict(sig=0.5)),
            ("Thawing_alg", {"type": "Thawing", "b": 0.5}, "thawing_alg", 2, {}),
            ("Thawing_pow", {"type": "Thawing", "b": 0.0}, "thawing_alg", 2, {}),
        ]:
            rec, _, _ = _run_model(lik, spec, pk, d_de, rng, n_eval=50000, n_adapt=15000, **kw)
            rec["lnB"] = rec["lnZ"] - lnZ_l
            rec["dchi2"] = rec["chi2_map"] - chi2_l
            rec["dAIC"] = rec["aic"] - rec_l["aic"]
            rec["dBIC"] = rec["bic"] - rec_l["bic"]
            sn_res[nm] = rec

        # 9 two-parameter forms across DESI_box, Li26_box, and matched_z1 (sig=0.25, 0.5, 1.0, 2.0) + matched_L2 (sig=0.5, 1.0)
        models_2p = [(nm, {"type": "2param", "name": nm}) for nm in co.TWO_PARAM_MODELS] + [("Pade01", {"type": "Pade01"})]
        for mname, spec in models_2p:
            gn = SHAPE_NORMS[mname]
            is_p01 = mname == "Pade01"
            # Raw box priors (skip DESI/Li26 box for Pade01 because pole at wa=-1)
            box_list = []
            if not is_p01:
                box_list = [("DESI_box", "desi_box", {}), ("Li26_box", "li26_box", {})]
            else:
                box_list = [("Li26_pos", "matched_gauss", dict(sig0=1.0, sig_wa=2.0, wa_min=-0.99, label="P01_s1"))]

            for plbl, pk, pkw in box_list:
                rec, _, _ = _run_model(lik, spec, pk, 2, rng, n_eval=50000, n_adapt=15000, **pkw)
                rec["lnB"] = rec["lnZ"] - lnZ_l
                rec["dchi2"] = rec["chi2_map"] - chi2_l
                rec["dAIC"] = rec["aic"] - rec_l["aic"]
                rec["dBIC"] = rec["bic"] - rec_l["bic"]
                sn_res[f"{mname}__{plbl}"] = rec

            # Matched z=1 evolution variance priors: sigma(w0)=sig, sigma(w(1)-w(0))=sig
            for sig in [0.25, 0.5, 1.0, 2.0]:
                sig_wa = sig / gn["g_z1"]
                wa_min = -0.99 if is_p01 else -np.inf
                rec, _, _ = _run_model(lik, spec, "matched_gauss", 2, rng, n_eval=50000, n_adapt=15000,
                                       sig0=sig, sig_wa=sig_wa, wa_min=wa_min, label=f"Mz1_s{sig}")
                rec["lnB"] = rec["lnZ"] - lnZ_l
                rec["dchi2"] = rec["chi2_map"] - chi2_l
                rec["dAIC"] = rec["aic"] - rec_l["aic"]
                rec["dBIC"] = rec["bic"] - rec_l["bic"]
                sn_res[f"{mname}__Mz1_s{sig}"] = rec

            # Matched L2([0,2]) RMS evolution priors
            for sig in [0.5, 1.0]:
                sig_wa = sig / gn["g_L2_02"]
                wa_min = -0.99 if is_p01 else -np.inf
                rec, _, _ = _run_model(lik, spec, "matched_gauss", 2, rng, n_eval=50000, n_adapt=15000,
                                       sig0=sig, sig_wa=sig_wa, wa_min=wa_min, label=f"ML2_s{sig}")
                rec["lnB"] = rec["lnZ"] - lnZ_l
                rec["dchi2"] = rec["chi2_map"] - chi2_l
                rec["dAIC"] = rec["aic"] - rec_l["aic"]
                rec["dBIC"] = rec["bic"] - rec_l["bic"]
                sn_res[f"{mname}__ML2_s{sig}"] = rec

            r1 = sn_res[f"{mname}__Mz1_s1.0"]
            print(f"[B2] {sn:12s} {mname:7s} Mz1(1.0): lnB={r1['lnB']:+6.3f}±{r1['lnZ_err']:.3f}  dchi2={r1['dchi2']:+6.2f}  "
                  f"P(w0>-1)={r1['diag']['p_w0_gt_m1']:.3f}  P(cross)={r1['diag']['p_cross_desi_z1']:.3f}  "
                  f"zc={r1['diag']['zc']['median']}")

        # Generalized 3-param Pade (nests CPL at b=0 and Pade1 at b=1)
        # Use exact 1D trapezoidal quadrature over fixed b with matched-z1 2-param AIS at each b
        # (eliminates curved-ridge miss seen in raw 3D AIS during B1 cross-check!).
        for lbl, b_grid in [
            ("PadeGen_b0to5", np.array([0.0, 0.25, 0.5, 1.0, 1.75, 2.75, 3.875, 5.0])),
            ("PadeGen_bm08to5", np.array([-0.8, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 1.75, 2.75, 3.875, 5.0])),
        ]:
            wb_arr = np.zeros_like(b_grid)
            wb_arr[0] = 0.5 * (b_grid[1] - b_grid[0])
            wb_arr[-1] = 0.5 * (b_grid[-1] - b_grid[-2])
            wb_arr[1:-1] = 0.5 * (b_grid[2:] - b_grid[:-2])
            wb_arr /= np.sum(wb_arr)
            lnZ_b = np.zeros_like(b_grid)
            err_b = np.zeros_like(b_grid)
            chi2_b = np.zeros_like(b_grid)
            pw0_b = np.zeros_like(b_grid)
            pcr_b = np.zeros_like(b_grid)
            zc_b = np.full_like(b_grid, np.nan)
            b_recs = []
            for ib, bv in enumerate(b_grid):
                # Fix b=bv using Pade_gen wrapper via 2-param spec
                def _mk_pb_spec(b_val=float(bv)):
                    return {"type": "2param_pade_b", "b": b_val}
                # Wait: reuse Pade_gen directly via likelihood wrapper? Simpler: match z=1 slope g(0.5) = 0.5/(1+0.5*b)
                g1_b = 0.5 / (1.0 + 0.5 * float(bv))
                def _eval_w_lnf_b(p_de, zd, bv=float(bv)):
                    a_d = 1.0 / (1.0 + zd)
                    p3 = np.column_stack([p_de, np.full(len(p_de), bv)])
                    return co.de_w_and_lnf({"type": "Pade_gen"}, a_d, p3)
                # Build likelihood wrapper for fixed b
                lik.set_model({"type": "Pade_gen"})
                def ll_b(th, bv=float(bv)):
                    th3 = np.column_stack([th, np.full(len(th), bv)])
                    return -0.5 * lik.chi2_batch(th3)
                lp_b, ps_b, st_b, x0_b, _ = _make_prior("matched_gauss", 2, sig0=1.0, sig_wa=1.0 / g1_b, label=f"Pade_b{bv}")
                x0_full = np.concatenate([[0.02223, 0.14208, 0.675], x0_b])
                rb = inf.ais_evidence(ll_b, lp_b, x0_full, st_b, rng, n_adapt=15000, n_eval=50000, n_rounds=3, n_comp=3)
                db = inf.compute_de_diagnostics(_eval_w_lnf_b, rb["samples"], rb["w_norm"], Z_DIAG, rng=rng)
                lnZ_b[ib] = rb["lnZ"]; err_b[ib] = rb["lnZ_err"]; chi2_b[ib] = rb["chi2_map"]
                pw0_b[ib] = db["p_w0_gt_m1"]; pcr_b[ib] = db["p_cross_desi_z1"]
                if db["zc"]["median"] is not None: zc_b[ib] = db["zc"]["median"]
                b_recs.append({"b": float(bv), "lnB": float(rb["lnZ"] - lnZ_l), "lnZ_err": float(rb["lnZ_err"]),
                               "dchi2": float(rb["chi2_map"] - chi2_l), "p_w0_gt_m1": db["p_w0_gt_m1"],
                               "p_cross_desi_z1": db["p_cross_desi_z1"], "zc_med": db["zc"]["median"], "ess": rb["ess"]})
            lnZ_marg = float(logsumexp(lnZ_b + np.log(wb_arr)))
            post_b = np.exp(lnZ_b + np.log(wb_arr) - lnZ_marg)
            err_marg = float(np.sqrt(np.sum((post_b * err_b) ** 2)))
            ok_zc = np.isfinite(zc_b)
            sn_res[lbl] = {
                "lnZ": lnZ_marg, "lnZ_err": err_marg, "lnB": lnZ_marg - lnZ_l,
                "dchi2": float(np.min(chi2_b) - chi2_l),
                "b_post_mean": float(np.sum(post_b * b_grid)),
                "b_post_std": float(np.sqrt(np.sum(post_b * (b_grid - np.sum(post_b * b_grid)) ** 2))),
                "p_w0_gt_m1": float(np.sum(post_b * pw0_b)),
                "p_cross_desi_z1": float(np.sum(post_b * pcr_b)),
                "zc_cond_mean": float(np.sum(post_b[ok_zc] * zc_b[ok_zc]) / np.sum(post_b[ok_zc])) if np.sum(post_b[ok_zc]) > 0 else None,
                "b_profile": b_recs,
                "method": "1D_quadrature_matched_z1_AIS",
            }
            print(f"[B2] {sn:12s} {lbl:16s}: lnB={sn_res[lbl]['lnB']:+6.3f}±{err_marg:.3f}  dchi2={sn_res[lbl]['dchi2']:+6.2f}  "
                  f"b={sn_res[lbl]['b_post_mean']:.2f}±{sn_res[lbl]['b_post_std']:.2f}  P(w0>-1)={sn_res[lbl]['p_w0_gt_m1']:.3f}  P(cr)={sn_res[lbl]['p_cross_desi_z1']:.3f}")

        out[sn] = sn_res

    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "block2_parametric.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[B2 done in {out['elapsed_s']}s]")


def run_block3_noncrossing():
    """Block 3: Direct Bayes factors ln B(free / non-crossing w >= -1) and ln B(NC / LCDM)."""
    t0 = time.time()
    rng = np.random.default_rng(202603)
    out = {}

    def _cheb_spec(N, z_max=3.5):
        return {"type": "LinearBasis", "basis_func": lambda a: co._cheb_T_all(2.0 * np.clip(1.0 / a - 1.0, 0.0, z_max) / z_max - 1.0, N), "z_split": z_max}

    gb05 = co.GPBasis(0.5, kernel="rbf", space="a", z_max=3.5, n_grid=100, var_tol=1e-4)
    gp05_spec = {"type": "LinearBasis", "basis_func": lambda a: gb05.eval_basis(a, "clamp"), "z_split": 3.5}

    model_defs = [
        ("CPL", {"type": "2param", "name": "CPL"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS["CPL"]["g_z1"])),
        ("BA", {"type": "2param", "name": "BA"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS["BA"]["g_z1"])),
        ("JBP", {"type": "2param", "name": "JBP"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS["JBP"]["g_z1"])),
        ("EXP", {"type": "2param", "name": "EXP"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS["EXP"]["g_z1"])),
        ("LOGb", {"type": "2param", "name": "LOGb"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS["LOGb"]["g_z1"])),
        ("Pade1", {"type": "2param", "name": "Pade1"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS["Pade1"]["g_z1"])),
        ("Cheb2", _cheb_spec(2), "mv_gauss", 3, dict(sigs=[1.0] * 3)),
        ("Cheb3", _cheb_spec(3), "mv_gauss", 4, dict(sigs=[1.0] * 4)),
        ("GP_RBF_0.5", gp05_spec, "mv_gauss", gb05.rank, dict(sigs=[1.0] * gb05.rank)),
    ]
    # Precompute exact prior probabilities pi_NC for each model once (500,000 exact prior draws!)
    pi_nc_cache = {}
    x0_nc_cache = {}
    for mname, spec, pk, d_de, pkw in model_defs:
        lp_fn, ps_fn, _, _, _ = _make_prior(pk, d_de, **pkw)
        diag_fn = _make_diag_fn(spec)
        _, pi_nc, x0_nc = _wrap_noncrossing(lp_fn, ps_fn, diag_fn, spec, np.random.default_rng(4242), n_mc_pi=300000)
        pi_nc_cache[mname] = pi_nc
        x0_nc_cache[mname] = x0_nc
        print(f"[B3 prior] {mname:12s}: pi_NC = {pi_nc:.6f}")

    # Load LCDM evidences from block2 if available else compute
    b2_path = os.path.join(OUT_DIR, "block2_parametric.json")
    b2 = json.load(open(b2_path)) if os.path.exists(b2_path) else None

    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        if b2 is not None and sn in b2:
            lnZ_l = b2[sn]["LCDM"]["lnZ"]
            chi2_l = b2[sn]["LCDM"]["chi2_map"]
        else:
            rec_l, _, _ = _run_model(lik, {"type": "LCDM"}, "LCDM", 0, rng, n_eval=60000, n_adapt=15000, compute_diag=False)
            lnZ_l, chi2_l = rec_l["lnZ"], rec_l["chi2_map"]

        sn_res = {}
        for mname, spec, pk, d_de, pkw in model_defs:
            # Free model run
            rec_f, res_f, (lp_fn, ps_fn, diag_fn) = _run_model(
                lik, spec, pk, d_de, rng, n_eval=50000, n_adapt=15000, **pkw
            )
            p_nc_post = rec_f["diag"]["p_noncross_ge_m1_all"]
            pi_nc = pi_nc_cache[mname]
            # Direct constrained AIS for NC model (exact even when p_nc_post ~ 1e-5!)
            # Reuse _wrap_noncrossing with cached pi_nc & x0_nc
            log_pi_nc = np.log(pi_nc)
            def lp_nc(th, lp_fn=lp_fn, diag_fn=diag_fn, log_pi_nc=log_pi_nc):
                lp = lp_fn(th)
                ok = np.isfinite(lp)
                out_lp = np.full(len(th), -np.inf, dtype=np.float64)
                if np.any(ok):
                    w_g, _ = diag_fn(th[ok, 3:], Z_DIAG)
                    nc = np.all(w_g >= -1.0, axis=1)
                    tmp = np.full(int(np.sum(ok)), -np.inf, dtype=np.float64)
                    tmp[nc] = lp[ok][nc] - log_pi_nc
                    out_lp[ok] = tmp
                return out_lp

            ll_fn = lambda th: -0.5 * lik.chi2_batch(th)
            steps_nc = np.concatenate([np.array([1.5e-4, 1.2e-3, 6e-3]), np.full(d_de, 0.08)])
            res_nc = inf.ais_evidence(ll_fn, lp_nc, x0_nc_cache[mname], steps_nc, rng,
                                      n_adapt=25000, n_eval=80000, n_rounds=3, n_comp=3, df_eval=4.0, wide_frac=0.2, wide_scale=3.0)
            # Cross-check with Savage-Dickey when p_nc_post > 0.01
            lnB_sd = float(np.log(pi_nc / p_nc_post)) if p_nc_post > 0.01 else None
            lnB_free_nc = float(rec_f["lnZ"] - res_nc["lnZ"])
            sn_res[mname] = {
                "lnZ_free": rec_f["lnZ"], "lnZ_free_err": rec_f["lnZ_err"],
                "lnZ_nc": res_nc["lnZ"], "lnZ_nc_err": res_nc["lnZ_err"], "ess_nc": res_nc["ess"],
                "lnB_free_vs_lcdm": rec_f["lnZ"] - lnZ_l,
                "lnB_nc_vs_lcdm": res_nc["lnZ"] - lnZ_l,
                "lnB_free_vs_nc": lnB_free_nc,
                "lnB_free_vs_nc_SD": lnB_sd,
                "pi_nc": pi_nc,
                "p_nc_post": p_nc_post,
                "dchi2_free": rec_f["chi2_map"] - chi2_l,
                "dchi2_nc": res_nc["chi2_map"] - chi2_l,
                "dchi2_cross_gain": res_nc["chi2_map"] - rec_f["chi2_map"],
                "lnB_w0_gt_m1": float(np.log(max(rec_f["diag"]["p_w0_gt_m1"], 1e-6) / max(1.0 - rec_f["diag"]["p_w0_gt_m1"], 1e-6))),
                "p_w0_gt_m1": rec_f["diag"]["p_w0_gt_m1"],
                "p_cross_desi_z1": rec_f["diag"]["p_cross_desi_z1"],
            }
            print(f"[B3] {sn:12s} {mname:10s}: lnB(f/NC)={lnB_free_nc:+6.3f} (SD={str(round(lnB_sd,3)) if lnB_sd is not None else 'n/a'})  "
                  f"lnB(NC/L)={res_nc['lnZ']-lnZ_l:+6.3f}  dchi2_gain={res_nc['chi2_map']-rec_f['chi2_map']:+5.2f}  ESS_nc={res_nc['ess']:.0f}")
        out[sn] = sn_res

    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "block3_noncrossing.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[B3 done in {out['elapsed_s']}s]")


def run_block4_flexible():
    """Block 4: Chebyshev (N=1..5, width & Sobolev alpha, z_max, taper), Splines (K=3..6, iid & RW), and exact KL GP."""
    t0 = time.time()
    rng = np.random.default_rng(202604)
    out = {"chebyshev": {}, "splines": {}, "gp": {}, "gp_hierarchical": {}}

    b2 = json.load(open(os.path.join(OUT_DIR, "block2_parametric.json")))

    # --- 4A. Chebyshev polynomials N=1..5 across SN datasets, sigma_w, Sobolev alpha ---
    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        res_sn = {}
        # Full N=1..5 sweep at sigma_w=0.5, 1.0 (alpha=0) and width/alpha sweep at N=3, 4
        configs = []
        for N in [1, 2, 3, 4, 5]:
            configs.append((f"N{N}_s1.0_a0", N, 1.0, 0.0, 3.5, "clamp"))
            configs.append((f"N{N}_s0.5_a0", N, 0.5, 0.0, 3.5, "clamp"))
        for sig in [0.25, 2.0]:
            configs.append((f"N3_s{sig}_a0", 3, sig, 0.0, 3.5, "clamp"))
        for alp in [1.0, 2.0]:
            configs.append((f"N3_s1.0_a{alp}", 3, 1.0, alp, 3.5, "clamp"))
            configs.append((f"N5_s1.0_a{alp}", 5, 1.0, alp, 3.5, "clamp"))
        # Boundary & z_max robustness checks at N=3 (skip on non-core SN to save time? No, super fast!)
        configs.append(("N3_s1.0_a0_z2.5", 3, 1.0, 0.0, 2.5, "clamp"))
        configs.append(("N3_s1.0_a0_taper", 3, 1.0, 0.0, 3.5, "taper"))

        for lbl, N, sig, alp, zmax, hz in configs:
            lik_c = lik if zmax == 3.5 else lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=zmax)
            def _mk_bf(N=N, zmax=zmax, hz=hz):
                def bf(a):
                    z = 1.0 / a - 1.0
                    zc = np.clip(z, 0.0, zmax)
                    x = 2.0 * zc / zmax - 1.0
                    T = co._cheb_T_all(x, N)
                    if hz == "taper":
                        out_m = z > zmax
                        if np.any(out_m):
                            T = T * np.where(out_m, np.exp(-((z - zmax) / 1.0) ** 2), 1.0)[None, :]
                    return T
                return bf
            spec = {"type": "LinearBasis", "basis_func": _mk_bf(), "z_split": zmax}
            sigs = [sig * (1.0 + k * k) ** (-0.5 * alp) for k in range(N + 1)]
            rec, _, _ = _run_model(lik_c, spec, "mv_gauss", N + 1, rng, n_eval=50000, n_adapt=15000, sigs=sigs, label=lbl)
            rec["lnB"] = rec["lnZ"] - lnZ_l
            rec["dchi2"] = rec["chi2_map"] - chi2_l
            rec["dAIC"] = rec["aic"] - b2[sn]["LCDM"]["aic"]
            rec["dBIC"] = rec["bic"] - b2[sn]["LCDM"]["bic"]
            res_sn[lbl] = rec
        out["chebyshev"][sn] = res_sn
        print(f"[B4 Cheb] {sn:12s}: " + "  ".join(f"N{n}={res_sn[f'N{n}_s1.0_a0']['lnB']:+.2f}({res_sn[f'N{n}_s1.0_a0']['dchi2']:+.1f})" for n in [1,2,3,4,5]))

    # --- 4B. Natural cubic splines K=3..6 (i.i.d. and random-walk priors) ---
    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        res_sn = {}
        for K in [3, 4, 5, 6]:
            knots = np.linspace(1.0 / (1.0 + 3.5), 1.0, K)
            spec = {"type": "LinearBasis", "basis_func": lambda a, knots=knots: co._natural_cubic_spline_basis(a, knots), "z_split": 3.5}
            for sig in [0.5, 1.0]:
                lbl = f"K{K}_iid_s{sig}"
                rec, _, _ = _run_model(lik, spec, "mv_gauss", K, rng, n_eval=50000, n_adapt=15000, sigs=[sig] * K, label=lbl)
                rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
                res_sn[lbl] = rec
            for sd in [0.4, 0.8]:
                lbl = f"K{K}_rw_sd{sd}"
                rec, _, _ = _run_model(lik, spec, "rw_spline", K, rng, n_eval=50000, n_adapt=15000, sig0=1.0, sig_d=sd)
                rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
                res_sn[lbl] = rec
        # Extra width check at K=4
        knots4 = np.linspace(1.0 / (1.0 + 3.5), 1.0, 4)
        spec4 = {"type": "LinearBasis", "basis_func": lambda a, knots=knots4: co._natural_cubic_spline_basis(a, knots), "z_split": 3.5}
        for sig in [0.25, 2.0]:
            lbl = f"K4_iid_s{sig}"
            rec, _, _ = _run_model(lik, spec4, "mv_gauss", 4, rng, n_eval=50000, n_adapt=15000, sigs=[sig] * 4, label=lbl)
            rec["lnB"] = rec["lnZ"] - lnZ_l; rec["dchi2"] = rec["chi2_map"] - chi2_l
            res_sn[lbl] = rec
        out["splines"][sn] = res_sn
        print(f"[B4 Spline] {sn:12s}: " + "  ".join(f"K{k}={res_sn[f'K{k}_iid_s1.0']['lnB']:+.2f}({res_sn[f'K{k}_iid_s1.0']['dchi2']:+.1f})" for k in [3,4,5,6]))

    # --- 4C. Exact Karhunen-Loeve GP on w(a): 3 kernels x sigma_f grid x ell_a grid + hierarchical marginalization ---
    # Also cross-check GP in z-space for RBF!
    sf_grid = np.array([0.25, 0.5, 1.0, 1.5, 2.0])
    ell_grid = np.array([0.15, 0.25, 0.40, 0.65, 1.0, 2.0])
    # Precompute bases once (identical across SN datasets!)
    gp_bases = {}
    for kern in ["rbf", "matern52", "matern32"]:
        for ell in ell_grid:
            vtol = 1e-4 if kern != "matern32" else 1e-3
            gb = co.GPBasis(ell, kernel=kern, space="a", z_max=3.5, n_grid=100, var_tol=vtol, max_rank=16)
            gp_bases[(kern, float(ell))] = gb
    # Also z-space RBF cross-check (ell_z in [0.5, 1.0, 2.0, 4.0])
    ell_z_grid = np.array([0.5, 1.0, 2.0, 4.0])
    gp_z_bases = {float(ez): co.GPBasis(ez, kernel="rbf", space="z", z_max=3.5, n_grid=100, var_tol=1e-4, max_rank=14) for ez in ell_z_grid}

    # Log-weights for 4 explicit hierarchical hyperpriors on (sf_grid, ell_grid)
    def _gig_logp(x, p=3.0, b=2.0):
        # DESI DR2 Eq. (30): f(x | p, b) = b^(p/2) / (2 K_p(sqrt(b))) * x^(p-1) * exp(-(x + b/x)/2)
        return 0.5 * p * np.log(b) - np.log(2.0 * kv(p, np.sqrt(b))) + (p - 1.0) * np.log(x) - 0.5 * (x + b / x)

    # Trapezoidal quadrature weights over grid coordinates
    def _trap_w(g):
        w = np.zeros_like(g)
        w[0] = 0.5 * (g[1] - g[0])
        w[-1] = 0.5 * (g[-1] - g[-2])
        w[1:-1] = 0.5 * (g[2:] - g[:-2])
        return w

    w_sf = _trap_w(sf_grid)
    w_ell = _trap_w(ell_grid)
    w_logell = _trap_w(np.log(ell_grid))

    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
        lnZ_l = b2[sn]["LCDM"]["lnZ"]
        out["gp"][sn] = {}
        out["gp_hierarchical"][sn] = {}
        for kern in ["rbf", "matern52", "matern32"]:
            grid_lnB = np.zeros((len(sf_grid), len(ell_grid)))
            grid_pw0 = np.zeros_like(grid_lnB)
            grid_pcross = np.zeros_like(grid_lnB)
            grid_pany = np.zeros_like(grid_lnB)
            grid_zc = np.full_like(grid_lnB, np.nan)
            grid_res = {}
            for ie, ell in enumerate(ell_grid):
                gb = gp_bases[(kern, float(ell))]
                spec = {"type": "LinearBasis", "basis_func": lambda a, gb=gb: gb.eval_basis(a, "clamp"), "z_split": 3.5}
                # Precompute integrals once per (kern, ell) across all sf!
                Phi_a, I_a = co.precompute_linear_basis_integrals(spec["basis_func"], lik.all_z, n_gl_int=96, z_split=3.5)
                spec["Phi_a"] = Phi_a
                spec["I_a"] = I_a
                diag_fn = _make_diag_fn(spec)
                for isf, sf in enumerate(sf_grid):
                    # High-dim GP (r>=10) gets slightly more evals for clean ESS
                    ne = 60000 if gb.rank <= 8 else 90000
                    na = 15000 if gb.rank <= 8 else 22000
                    rec, _, _ = _run_model(lik, spec, "mv_gauss", gb.rank, rng, n_eval=ne, n_adapt=na,
                                           diag_fn=diag_fn, sigs=[float(sf)] * gb.rank, label=f"{kern}_sf{sf}_l{ell}")
                    lnB = rec["lnZ"] - lnZ_l
                    grid_lnB[isf, ie] = lnB
                    grid_pw0[isf, ie] = rec["diag"]["p_w0_gt_m1"]
                    grid_pcross[isf, ie] = rec["diag"]["p_cross_desi_z1"]
                    grid_pany[isf, ie] = rec["diag"]["p_cross_z1_any"]
                    if rec["diag"]["zc"]["median"] is not None:
                        grid_zc[isf, ie] = rec["diag"]["zc"]["median"]
                    grid_res[f"sf{sf}_l{ell}"] = {
                        "sf": float(sf), "ell": float(ell), "rank": gb.rank,
                        "lnB": lnB, "lnZ_err": rec["lnZ_err"], "ess": rec["ess"],
                        "dchi2": rec["chi2_map"] - b2[sn]["LCDM"]["chi2_map"],
                        "p_w0_gt_m1": rec["diag"]["p_w0_gt_m1"],
                        "p_cross_desi_z1": rec["diag"]["p_cross_desi_z1"],
                        "zc_med": rec["diag"]["zc"]["median"],
                        "w_stats": rec["diag"]["w_stats"],
                    }
            out["gp"][sn][kern] = grid_res

            # Compute exact marginalized hierarchical Bayesian evidence under 4 hyperpriors!
            hier = {}
            hp_defs = {}
            # HP1: U(sf) x LogU(ell)
            lw1 = np.log(w_sf)[:, None] + np.log(w_logell)[None, :]
            lw1 -= logsumexp(lw1)
            hp_defs["U_sf__LogU_ell"] = lw1
            # HP2: U(sf) x U(ell)
            lw2 = np.log(w_sf)[:, None] + np.log(w_ell)[None, :]
            lw2 -= logsumexp(lw2)
            hp_defs["U_sf__U_ell"] = lw2
            # HP3: sf=1.0 fixed x LogU(ell)
            lw3 = np.full_like(grid_lnB, -np.inf)
            lw3[2, :] = np.log(w_logell) - logsumexp(np.log(w_logell))
            hp_defs["sf1__LogU_ell"] = lw3
            # HP4: sf=1.0 fixed x DESI GIG(p=3,b=2) on ell_z = 4.5*ell_a
            lw4 = np.full_like(grid_lnB, -np.inf)
            l_gig = np.array([_gig_logp(4.5 * el, 3.0, 2.0) + np.log(w_ell[i]) for i, el in enumerate(ell_grid)])
            lw4[2, :] = l_gig - logsumexp(l_gig)
            hp_defs["sf1__GIG_DESI"] = lw4

            for hname, lprior_hp in hp_defs.items():
                log_num = grid_lnB + lprior_hp
                lnB_marg = float(logsumexp(log_num))
                post_hp = np.exp(log_num - lnB_marg)
                p_w0 = float(np.sum(post_hp * grid_pw0))
                p_cr = float(np.sum(post_hp * grid_pcross))
                p_any = float(np.sum(post_hp * grid_pany))
                ell_mean = float(np.sum(post_hp * ell_grid[None, :]))
                sf_mean = float(np.sum(post_hp * sf_grid[:, None]))
                ok_zc = np.isfinite(grid_zc)
                zc_mean = float(np.sum(post_hp[ok_zc] * grid_zc[ok_zc]) / np.sum(post_hp[ok_zc])) if np.sum(post_hp[ok_zc]) > 0 else None
                hier[hname] = {
                    "lnB_marg": lnB_marg, "p_w0_gt_m1": p_w0, "p_cross_desi_z1": p_cr,
                    "p_cross_z1_any": p_any, "ell_post_mean": ell_mean, "sf_post_mean": sf_mean,
                    "zc_cond_mean": zc_mean,
                }
            out["gp_hierarchical"][sn][kern] = hier
            print(f"[B4 GP] {sn:12s} {kern:8s}: U/LogU lnB={hier['U_sf__LogU_ell']['lnB_marg']:+.3f} "
                  f"P(w0>-1)={hier['U_sf__LogU_ell']['p_w0_gt_m1']:.3f} P(cr)={hier['U_sf__LogU_ell']['p_cross_desi_z1']:.3f} "
                  f"<l>={hier['U_sf__LogU_ell']['ell_post_mean']:.2f} <sf>={hier['U_sf__LogU_ell']['sf_post_mean']:.2f}")

        # GP in z-space cross-check (RBF, sf=1.0)
        gz_res = {}
        for ez in ell_z_grid:
            gbz = gp_z_bases[float(ez)]
            spec = {"type": "LinearBasis", "basis_func": lambda a, gbz=gbz: gbz.eval_basis(a, "taper_lcdm"), "z_split": 3.5}
            rec, _, _ = _run_model(lik, spec, "mv_gauss", gbz.rank, rng, n_eval=60000, n_adapt=15000,
                                   sigs=[1.0] * gbz.rank, label=f"gpz_l{ez}")
            gz_res[f"sf1.0_lz{ez}"] = {
                "rank": gbz.rank, "lnB": rec["lnZ"] - lnZ_l, "lnZ_err": rec["lnZ_err"],
                "dchi2": rec["chi2_map"] - b2[sn]["LCDM"]["chi2_map"],
                "p_w0_gt_m1": rec["diag"]["p_w0_gt_m1"],
                "p_cross_desi_z1": rec["diag"]["p_cross_desi_z1"],
                "zc_med": rec["diag"]["zc"]["median"],
            }
        out["gp"][sn]["rbf_zspace"] = gz_res

    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "block4_flexible.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[B4 done in {out['elapsed_s']}s]")


def run_block5_robustness():
    """Block 5: Independent CMB compression (Chen+19 R,l_A,wb), sum_mnu=0 vs 0.06, and SN G-convergence."""
    t0 = time.time()
    rng = np.random.default_rng(202605)
    out = {"chen19": {}, "mnu0": {}, "sn_G_conv": {}}

    # 5a. Chen+19 (R, l_A, omega_b) across all 5 SN datasets & key models
    def _cheb3_spec():
        return {"type": "LinearBasis", "basis_func": lambda a: co._cheb_T_all(2.0 * np.clip(1.0 / a - 1.0, 0.0, 3.5) / 3.5 - 1.0, 3), "z_split": 3.5}
    gb05 = co.GPBasis(0.5, kernel="rbf", space="a", z_max=3.5, n_grid=100, var_tol=1e-4)
    gp05_spec = {"type": "LinearBasis", "basis_func": lambda a: gb05.eval_basis(a, "clamp"), "z_split": 3.5}

    m_list = [
        ("LCDM", {"type": "LCDM"}, "LCDM", 0, {}),
        ("wCDM", {"type": "wCDM"}, "wCDM_gauss", 1, dict(sig=1.0)),
    ] + [
        (nm, {"type": "2param", "name": nm}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=1.0 / SHAPE_NORMS[nm]["g_z1"]))
        for nm in ["CPL", "BA", "JBP", "EXP", "LOGb", "Pade1", "SIN"]
    ] + [
        ("Pade01", {"type": "Pade01"}, "matched_gauss", 2, dict(sig0=1.0, sig_wa=2.0, wa_min=-0.99)),
        ("Cheb3", _cheb3_spec(), "mv_gauss", 4, dict(sigs=[1.0] * 4)),
        ("GP_RBF_0.5", gp05_spec, "mv_gauss", gb05.rank, dict(sigs=[1.0] * gb05.rank)),
    ]
    for sn in SN_LIST:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="chen19")
        rec_l, _, _ = _run_model(lik, {"type": "LCDM"}, "LCDM", 0, rng, n_eval=60000, n_adapt=15000, compute_diag=False)
        lnZ_l, chi2_l = rec_l["lnZ"], rec_l["chi2_map"]
        sn_res = {"LCDM": rec_l}
        for nm, spec, pk, d_de, pkw in m_list[1:]:
            rec, _, _ = _run_model(lik, spec, pk, d_de, rng, n_eval=60000, n_adapt=15000, **pkw)
            rec["lnB"] = rec["lnZ"] - lnZ_l
            rec["dchi2"] = rec["chi2_map"] - chi2_l
            sn_res[nm] = rec
        out["chen19"][sn] = sn_res
        print(f"[B5 Chen19] {sn:12s} CPL lnB={sn_res['CPL']['lnB']:+.3f} (dchi2={sn_res['CPL']['dchi2']:+.2f})  "
              f"BA={sn_res['BA']['lnB']:+.3f}  JBP={sn_res['JBP']['lnB']:+.3f}  GP={sn_res['GP_RBF_0.5']['lnB']:+.3f}")

    # 5b. Neutrino mass sensitivity: sum_mnu = 0.00 eV vs 0.06 eV
    for sn in ["none", "pantheonplus", "union3", "desy5", "dovekie"]:
        lik0 = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25", sum_mnu=0.0)
        rec_l, _, _ = _run_model(lik0, {"type": "LCDM"}, "LCDM", 0, rng, n_eval=50000, n_adapt=12000, compute_diag=False)
        sn_res = {}
        for nm in ["CPL", "BA", "JBP"]:
            rec, _, _ = _run_model(lik0, {"type": "2param", "name": nm}, "matched_gauss", 2, rng,
                                   n_eval=60000, n_adapt=15000, sig0=1.0, sig_wa=1.0 / SHAPE_NORMS[nm]["g_z1"])
            sn_res[nm] = {"lnB": rec["lnZ"] - rec_l["lnZ"], "dchi2": rec["chi2_map"] - rec_l["chi2_map"],
                          "p_w0_gt_m1": rec["diag"]["p_w0_gt_m1"], "p_cross_desi_z1": rec["diag"]["p_cross_desi_z1"]}
        out["mnu0"][sn] = sn_res
        print(f"[B5 mnu=0] {sn:12s} CPL lnB={sn_res['CPL']['lnB']:+.3f} (dchi2={sn_res['CPL']['dchi2']:+.2f})")

    # 5c. SN Chebyshev compression G=25, 40, 60 check on DESY5 CPL (from .tmp if present)
    tmp_data = os.path.join(os.path.dirname(os.path.dirname(SCRIPT_DIR)), ".tmp", "PC-015119", "data")
    for sn in ["pantheonplus", "desy5", "dovekie"]:
        for G in [25, 40, 60]:
            dd = DATA_DIR if G == 40 else tmp_data
            if not os.path.exists(os.path.join(dd, f"sn_{sn}_G{G}.npz")):
                continue
            d = np.load(os.path.join(dd, f"sn_{sn}_G{G}.npz"))
            lik_g = lk.JointLikelihood(dd, sn_name=sn, cmb_mode="desi25", sn_G=G)
            lik_g.set_model({"type": "2param", "name": "CPL"})
            c = float(lik_g.chi2_batch(np.array([[0.02223, 0.14208, 0.668, -0.76, -0.78]]))[0])
            out["sn_G_conv"][f"{sn}_G{G}"] = {"chi2_test": c, "max_err_full_vs_red": float(d["max_err"])}
    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT_DIR, "block5_robustness.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[B5 done in {out['elapsed_s']}s]")


if __name__ == "__main__":
    blocks = sys.argv[1:] if len(sys.argv) > 1 else ["all"]
    run_all = "all" in blocks
    if run_all or "b1" in blocks:
        run_block1_validation()
    if run_all or "b2" in blocks:
        run_block2_parametric()
    if run_all or "b3" in blocks:
        run_block3_noncrossing()
    if run_all or "b4" in blocks:
        run_block4_flexible()
    if run_all or "b5" in blocks:
        run_block5_robustness()
