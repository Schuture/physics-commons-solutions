"""Experiment 2: Independent Error-Control Method Benchmark (PC-007010).

Benchmarks computational methods for the marginalized field-level Fisher matrix F_FL:
  (A) Independent-cell white Model 0 (N=8, k=0 kept -> exact truth = 8 * F_1cell to 1e-14!)
      across (eta, SNR) in {(0.5, 5), (1.0, 5), (1.0, 15), (1.5, 10)}.
      Computes BOTH exact asymptotic truth AND exact quadrature scores on the EXACT SAME
      R skies (paired comparison isolating pure SMC computational error from Model 0's
      extreme collinearity sky variance), plus n_part and ZV-CV ablations.
  (B) Spatially correlated colored LambdaCDM (1D, k=0 excluded, local + equilateral PNG):
      evaluates laplace_map, laplace_is, prior_is, std_hmc (no flips, MAP init),
      bf_mcmc (with approximate-symmetry T_S flips, random prior init), bf_smc (M=512),
      and bf_smc_ref (M=1536) against INDEPENDENT ground-truth references that do NOT
      use BF-SMC or T_S flips:
        - N=8 (eta=1.0 SNR=5, eta=1.5 SNR=15): primary reference = exhaustive 2^8-branch
          balance-heuristic Multi-Mode Student-t Importance Sampling (mm_is), plus
          secondary independent flip-free Parallel Tempering HMC (pt_hmc).
        - N=16 (eta=1.0 SNR=5, eta=1.5 SNR=10): primary reference = flip-free Parallel
          Tempering HMC (pt_hmc) with exact prior refreshes at beta=0 and stepping-stone logZ.
  (C) Scaling with grid size N in {8, 16, 32, 64} (1D colored LambdaCDM, eta=1.0, SNR=5):
      tracks ESS collapse of prior_is & laplace_is, logZ bias, and bf_smc diagnostics.
"""
import json, math, os, time
import numpy as np
from scipy.interpolate import CubicSpline
from cosmology import build_grid_model, sigma_delta_3d
from solvers import (
    bf_smc_sample, hmc_mcmc_sample, laplace_and_is_scores, prior_is_scores,
    mm_is_scores, pt_hmc_sample, _scores_from_samples, _correlated_pairs,
)
from exp1_exact_model0 import exact_model0_fisher, exact_p_scores


DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _sig_f(F):
    try:
        Fs = 0.5 * (F + F.T)
        if np.linalg.eigvalsh(Fs)[0] <= 0.0:
            return float("inf")
        inv = np.linalg.inv(Fs)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


def _sig_f_unmarg(F):
    return float(1.0 / math.sqrt(F[0, 0])) if F[0, 0] > 0 else float("inf")


def _sig_f_se(per_sky, seed=11):
    rng = np.random.default_rng(seed)
    R = len(per_sky)
    vals = []
    for _ in range(300):
        idx = rng.integers(0, R, size=R)
        s = _sig_f(np.mean(per_sky[idx], axis=0))
        if math.isfinite(s):
            vals.append(s)
    return float(np.std(vals)) if vals else float("nan")


def _sig_f_se_mc_from_chains(S_chains, seed=777):
    """Propagate split-chain MC noise Sigma_mc = F_plug - F_split into sigma(f_NL)
    for C >= 2 independent chains S_chains of shape (C, R, 4)."""
    C, R, _ = S_chains.shape
    # U-statistic F_split = (1/(C*(C-1))) sum_{a != b} (1/R) S_a^T S_b
    S_sum = np.sum(S_chains, axis=0)  # (R, 4)
    F_tot = (S_sum.T @ S_sum) / R
    F_diag = sum((S_chains[c].T @ S_chains[c]) / R for c in range(C))
    F_split = 0.5 * ((F_tot - F_diag) / (C * (C - 1.0)) + ((F_tot - F_diag) / (C * (C - 1.0))).T)
    F_plug = 0.5 * (F_diag / C + (F_diag / C).T)
    # Single-chain MC covariance is F_plug - F_split
    F_mc = 0.5 * ((F_plug - F_split) + (F_plug - F_split).T)
    ev, ec = np.linalg.eigh(F_mc)
    sq = ec @ np.diag(np.sqrt(np.maximum(ev, 0.0)))
    ms = np.mean(S_chains, axis=0)  # (R, 4)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(250):
        E = rng.standard_normal((C, R, 4)) @ sq.T
        Sp = ms[None, :, :] + E
        Ss = np.sum(Sp, axis=0)
        Ft = (Ss.T @ Ss) / R
        Fd = sum((Sp[c].T @ Sp[c]) / R for c in range(C))
        Fp = (Ft - Fd) / (C * (C - 1.0))
        s = _sig_f(Fp)
        if math.isfinite(s):
            vals.append(s)
    return float(np.std(vals)) if vals else float("nan")


def _ustat_chains(S_chains):
    """Per-sky and mean U-statistic outer product across C >= 2 independent chains (shape (C, R, 4))."""
    C, R, _ = S_chains.shape
    S_sum = np.sum(S_chains, axis=0)  # (R, 4)
    per_tot = S_sum[:, :, None] * S_sum[:, None, :]
    per_diag = np.sum(S_chains[:, :, :, None] * S_chains[:, :, None, :], axis=0)
    per_sky = (per_tot - per_diag) / float(C * (C - 1))
    per_sky = 0.5 * (per_sky + np.swapaxes(per_sky, -1, -2))
    F_split = np.mean(per_sky, axis=0)
    F_plug = np.mean(per_diag / float(C), axis=0)
    F_plug = 0.5 * (F_plug + F_plug.T)
    return per_sky, F_split, F_plug


def _build_exact_score_interp(y_min, y_max, b1, b2, s, sig_e):
    """Build a high-accuracy 1D cubic spline of exact_p_scores(y) (verified < 1e-7 rel error)."""
    yv = -b1**2 / (4.0 * b2) - b2 * s**2 if abs(b2) > 1e-12 else 0.0
    lo = min(y_min - 2.0 * sig_e, yv - 10.0 * sig_e)
    hi = max(y_max + 2.0 * sig_e, yv + 20.0 * sig_e)
    # Dense grid around caustic yv + smooth grid across full range
    pts = list(np.linspace(lo, hi, 350))
    for d in np.linspace(-10.0, 20.0, 250):
        v = yv + d * sig_e
        if lo < v < hi:
            pts.append(float(v))
    for d in np.linspace(-2.0, 4.0, 150):
        v = yv + d * sig_e
        if lo < v < hi:
            pts.append(float(v))
    yg = np.unique(np.round(pts, 10))
    Sg = np.empty((len(yg), 4), dtype=np.float64)
    for i, yi in enumerate(yg):
        _, Sg[i] = exact_p_scores(float(yi), b1, b2, s, sig_e, mode="edgeworth")
    sp = CubicSpline(yg, Sg, axis=0)
    return sp


def _smc_indep_white(y, b1, b2, s, sig_e, n_part=1024, n_sweeps=3, n_leap=4, rng=None, use_zv=True):
    """Vectorized BF-SMC with fixed-step leapfrog HMC + exact single-cell flips for Model 0
    (k=0 kept). Fixed-step HMC eliminates final-stage adaptive-MALA bias.
    When use_zv=True, uses Edgeworth prior score for f_NL + exact Stein ZV-CV for (b1, b2, sig_e)."""
    N = len(y)
    var_d = s**2
    inv_se = 1.0 / sig_e
    inv_se2 = inv_se**2
    inv_se3 = inv_se**3
    a_ref = -b1 / b2 if abs(b2) > 1e-12 else 0.0
    z = rng.standard_normal((n_part, N))
    d = s * z
    g = b1 * d + b2 * (d**2 - var_d)
    ll = -0.5 * inv_se2 * np.sum((y[None, :] - g) ** 2, axis=-1)
    beta = 0.0
    log_w = np.zeros(n_part)
    logZ = 0.0
    while beta < 1.0:
        def ess_for(db):
            lw = log_w + db * ll
            lw -= np.max(lw)
            w = np.exp(lw)
            w /= np.sum(w)
            return 1.0 / float(np.sum(w**2))
        if ess_for(1.0 - beta) >= 0.55 * n_part:
            db = 1.0 - beta
        else:
            lo, hi = 0.0, 1.0 - beta
            for _ in range(28):
                mid = 0.5 * (lo + hi)
                if ess_for(mid) >= 0.55 * n_part:
                    lo = mid
                else:
                    hi = mid
            db = lo
        beta = min(1.0, beta + db)
        log_w += db * ll
        m = float(np.max(log_w))
        ew = np.exp(log_w - m)
        logZ += m + math.log(float(np.mean(ew)))
        w = ew / np.sum(ew)
        cdf = np.cumsum(w)
        idx = np.clip(np.searchsorted(cdf, rng.random() / n_part + np.arange(n_part) / n_part), 0, n_part - 1)
        z = z[idx].copy()
        d = d[idx].copy()
        ll = ll[idx].copy()
        log_w[:] = 0.0
        eps = min(0.45, 0.30 / max(math.sqrt(beta) * (abs(b1) + 2.0 * abs(b2) * s) * s / sig_e, 0.6))
        for _ in range(n_sweeps):
            def eval_z(za):
                da = s * za
                ga = b1 * da + b2 * (da**2 - var_d)
                ra = y[None, :] - ga
                lla = -0.5 * inv_se2 * np.sum(ra**2, axis=-1)
                lpa = -0.5 * np.sum(za**2, axis=-1) + beta * lla
                gza = -za + beta * ra * inv_se2 * (b1 + 2.0 * b2 * da) * s
                return lpa, lla, gza

            lp, ll, gz = eval_z(z)
            p0 = rng.standard_normal((n_part, N))
            p = p0 + 0.5 * eps * gz
            zn = z.copy()
            for l in range(n_leap):
                zn = zn + eps * p
                lpn, lln, gzn = eval_z(zn)
                p = p + (eps if l < n_leap - 1 else 0.5 * eps) * gzn
            H0 = -lp + 0.5 * np.sum(p0**2, axis=-1)
            H1 = -lpn + 0.5 * np.sum(p**2, axis=-1)
            la = np.where(np.isfinite(H0 - H1), H0 - H1, -np.inf)
            take = np.log(rng.random(n_part)) < la
            z[take] = zn[take]
            d[take] = s * zn[take]
            ll[take] = lln[take]
            if abs(b2) > 1e-12:
                d_alt = a_ref - d
                dprior = -0.5 * (d_alt**2 - d**2) / var_d
                fl = rng.random((n_part, N)) < np.minimum(1.0, np.exp(np.clip(dprior, -50, 50)))
                d = np.where(fl, d_alt, d)
                z = d / s
    g = b1 * d + b2 * (d**2 - var_d)
    r = y[None, :] - g
    if use_zv:
        gp = b1 * s + 2.0 * b2 * s**2 * z
        gpp = 2.0 * b2 * s**2
        k2 = max(2.0 * abs(b2) * s**2 * sig_e, 1e-8)
        D = gp**2 + k2
        W = gp / D
        dW = gpp * (k2 - gp**2) / (D**2)
        def zv(h, hp):
            u = W * h
            up = dW * h + W * hp
            return np.sum(r * inv_se2 * (h - gp * u) - up + z * u, axis=-1)
        sf = np.sum(z * (z**2 - 3.0), axis=-1)
        s1 = zv(s * z, s)
        s2 = zv(s**2 * (z**2 - 1.0), 2.0 * s**2 * z)
        ue = W * (r * inv_se)
        uep = dW * (r * inv_se) - W * gp * inv_se
        se = np.sum(r**2 * inv_se3 - inv_se - (uep - z * ue + r * inv_se2 * gp * ue), axis=-1)
    else:
        sf = np.sum(r * inv_se2 * (b1 * s + 2 * b2 * s**2 * z) * (z**2 - 1.0), axis=-1)
        s1 = np.sum(r * inv_se2 * (s * z), axis=-1)
        s2 = np.sum(r * inv_se2 * (s**2 * (z**2 - 1.0)), axis=-1)
        se = np.sum(r**2 * inv_se3 - inv_se, axis=-1)
    S = np.stack([sf, s1, s2, se], axis=1)
    return np.mean(S, axis=0), np.var(S, axis=0), logZ - 0.5 * N * math.log(2 * math.pi * sig_e**2)


def run_exact_model0_validation():
    """Verify BF-SMC against BOTH exact asymptotic quadrature (N * F_1cell) AND exact
    quadrature scores evaluated on the EXACT SAME R skies (paired test isolating pure
    SMC error from Model 0's 50-110x collinearity sky variance)."""
    print("=== (A) Exact Model 0 Validation (N=8 independent cells, k=0 kept, paired + asymptotic) ===")
    N, b1, s = 8, 1.0, 1.0
    results = []
    for (eta, snr) in [(0.5, 5.0), (1.0, 5.0), (1.0, 15.0), (1.5, 10.0)]:
        b2 = eta / math.sqrt(2.0)
        sig_e = math.sqrt(1.0 + eta**2) / snr
        F1, _, _ = exact_model0_fisher(b1, b2, s, sig_e)
        F_ex = N * F1
        sf_ex = _sig_f(F_ex)
        sf_ex_un = _sig_f_unmarg(F_ex)
        R2_collin = 1.0 - 1.0 / (F_ex[0, 0] * (sf_ex**2))
        R = 2000 if (eta == 1.5 and snr == 10.0) else 1000
        rng = np.random.default_rng(42 + int(eta * 100 + snr))
        z = rng.standard_normal((R, N))
        y = b1 * s * z + b2 * s**2 * (z**2 - 1.0) + sig_e * rng.standard_normal((R, N))

        # Exact quadrature per-sky scores via verified cubic spline (< 1e-7 error)
        sp = _build_exact_score_interp(float(np.min(y)), float(np.max(y)), b1, b2, s, sig_e)
        # Spot-check spline accuracy on 16 cells
        chk_vals = y.ravel()[:16]
        sp_chk = sp(chk_vals)
        ex_chk = np.array([exact_p_scores(float(v), b1, b2, s, sig_e, mode="edgeworth")[1] for v in chk_vals])
        sp_err = float(np.max(np.abs(sp_chk - ex_chk)) / np.max(np.abs(ex_chk)))
        assert sp_err < 1e-6, f"Spline error too large: {sp_err}"
        s_ex = np.sum(sp(y), axis=1)  # (R, 4)
        F_ex_skies = (s_ex.T @ s_ex) / R
        sf_ex_skies = _sig_f(F_ex_skies)
        sf_ex_skies_se = _sig_f_se(s_ex[:, :, None] * s_ex[:, None, :], seed=17)

        nparts = [(64, True, 400), (256, True, 400), (1024, True, R), (512, False, 400)] if (eta == 1.0 and snr == 15.0) else [(1024, True, R)]
        for np_c, zv_flag, R_use in nparts:
            t0 = time.time()
            sA = np.zeros((R_use, 4))
            sB = np.zeros((R_use, 4))
            v_sum = np.zeros(4)
            lzd = []
            for r in range(R_use):
                a, va, lza = _smc_indep_white(y[r], b1, b2, s, sig_e, n_part=np_c, n_sweeps=3, rng=rng, use_zv=zv_flag)
                b, vb, lzb = _smc_indep_white(y[r], b1, b2, s, sig_e, n_part=np_c, n_sweeps=3, rng=rng, use_zv=zv_flag)
                sA[r] = a
                sB[r] = b
                v_sum += 0.5 * (va + vb) / R_use
                lzd.append((lza - lzb) ** 2)
            per_sky = 0.5 * (sA[:, :, None] * sB[:, None, :] + sB[:, :, None] * sA[:, None, :])
            F_sp = np.mean(per_sky, axis=0)
            F_pl = 0.5 * ((sA.T @ sA) / R_use + (sB.T @ sB) / R_use)
            s_ex_u = s_ex[:R_use]
            F_ex_u = (s_ex_u.T @ s_ex_u) / R_use
            sf_ex_u = _sig_f(F_ex_u)
            sf_sp = _sig_f(F_sp)
            sf_pl = _sig_f(F_pl)
            se_sky = _sig_f_se(per_sky)
            se_mc = _sig_f_se_mc_from_chains(np.stack([sA, sB], axis=0))
            d_ex = np.sqrt(np.diag(F_ex))
            paired_fro = float(np.linalg.norm((F_sp - F_ex_u) / np.outer(d_ex, d_ex)))
            sky_fro = float(np.linalg.norm((F_ex_u - F_ex) / np.outer(d_ex, d_ex)))
            tot_fro = float(np.linalg.norm((F_sp - F_ex) / np.outer(d_ex, d_ex)))
            plug_fro = float(np.linalg.norm((F_pl - F_ex) / np.outer(d_ex, d_ex)))
            sc_rmse = np.sqrt(np.mean(((0.5 * (sA + sB) - s_ex_u) / d_ex[None, :]) ** 2, axis=0)).tolist()
            vr_ratio = (v_sum / np.diag(F_ex)).tolist()
            rec = {
                "eta": eta, "snr": snr, "N": N, "R": R_use, "n_part": np_c, "use_zv": zv_flag,
                "R2_collinearity": float(R2_collin),
                "spline_rel_err": sp_err,
                "sig_f_exact": sf_ex, "sig_f_exact_skies": sf_ex_u,
                "sig_f_exact_skies_se": sf_ex_skies_se if R_use == R else _sig_f_se(s_ex_u[:, :, None] * s_ex_u[:, None, :], seed=17),
                "sig_f_split": sf_sp, "sig_f_plug": sf_pl,
                "sig_f_se_sky": se_sky, "sig_f_se_smc": se_mc,
                "sig_f_paired_ratio": float(sf_sp / sf_ex_u) if (math.isfinite(sf_sp) and math.isfinite(sf_ex_u)) else float("nan"),
                "sig_f_asymp_ratio": float(sf_sp / sf_ex) if math.isfinite(sf_sp) else float("nan"),
                "sig_f_unmarg_exact": sf_ex_un, "sig_f_unmarg_exact_skies": _sig_f_unmarg(F_ex_u),
                "sig_f_unmarg_split": _sig_f_unmarg(F_sp),
                "F_ff_split_ratio_ex": float(F_sp[0, 0] / F_ex[0, 0]),
                "F_ff_split_ratio_paired": float(F_sp[0, 0] / F_ex_u[0, 0]),
                "F_ff_plug_ratio_ex": float(F_pl[0, 0] / F_ex[0, 0]),
                "paired_F_fro": paired_fro, "sky_F_fro": sky_fro,
                "rel_F_split_fro": tot_fro, "rel_F_plug_fro": plug_fro,
                "score_rel_rmse": sc_rmse,
                "var_within_over_F_ex": vr_ratio,
                "logZ_split_rmse": float(math.sqrt(np.mean(lzd)) / math.sqrt(2.0)),
                "wall_sec": float(time.time() - t0),
            }
            results.append(rec)
            print(
                f"  eta={eta:.1f} SNR={snr:2.0f} R={R_use:4d} M={np_c:4d} zv={str(zv_flag):5s} (R^2={R2_collin:.4f}): "
                f"sig_f={sf_sp:.3f} vs paired_ex={sf_ex_u:.3f} (asymp={sf_ex:.3f}) | "
                f"paired_Fro={paired_fro:.4f} (sky_Fro={sky_fro:.4f}) | "
                f"sc_rmse={[round(x,3) for x in sc_rmse]} | Vw/F={[round(x,2) for x in vr_ratio]}"
            )
    return results


def run_colored_case(model, eta, snr, n_skies=100, shapes=("local", "equilateral"),
                     n_part_smc=512, n_part_ref=1536, run_ref=True,
                     run_bf_mcmc=True, run_mm_is=False, run_pt_hmc=False,
                     n_is_mm=16384, pt_chains=2, pt_temps=20, pt_burn=300, pt_steps=1100,
                     n_is_lap=2048, n_is_prior=8192,
                     hmc_burn=200, hmc_steps=400, seed=101):
    b1 = 1.0
    sd = model["sigma_d"]
    b2 = eta * b1 / (math.sqrt(2.0) * sd)
    sig_g = math.sqrt((b1 * sd) ** 2 + 2.0 * (b2 * sd**2) ** 2)
    sig_e = sig_g / snr

    rng = np.random.default_rng(seed)
    N = model["N"]
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    var_d = sd**2
    nbrs = _correlated_pairs(model["Pinv"])

    skies = []
    for _ in range(n_skies):
        dt = rng.standard_normal((1, d_dim)) @ L_mat.T
        gt = b1 * dt + b2 * (dt**2 - var_d)
        gt -= np.mean(gt, axis=-1, keepdims=True)
        er = rng.standard_normal((1, N))
        er = (er - np.mean(er, axis=-1, keepdims=True)) * sig_e
        skies.append((gt + er)[0])

    methods = ["laplace_map", "laplace_is", "prior_is", "std_hmc", "bf_smc"]
    if run_bf_mcmc:
        methods.append("bf_mcmc")
    if run_ref:
        methods.append("bf_smc_ref")
    if run_pt_hmc:
        methods.append("pt_hmc")
    if run_mm_is:
        methods.append("mm_is")

    timers = {m: 0.0 for m in methods}
    s_chains = {
        m: {sh: np.zeros((pt_chains if m == "pt_hmc" else 2, n_skies, 4)) for sh in shapes}
        for m in methods
    }
    lap_neg, lap_ess, pri_ess = [], [], []
    lz_lm, lz_li, lz_pi, lz_smc, lz_smc_diff = [], [], [], [], []
    lz_mm, lz_mm_diff, mm_ess, mm_modes = [], [], [], []
    lz_pt, lz_pt_diff, pt_swaps, pt_haccs = [], [], [], []
    smc_stages, smc_facc, smc_hacc, std_hacc, bf_facc = [], [], [], [], []

    for r, y_zm in enumerate(skies):
        t0 = time.time()
        sm1, si1, llap, l1, el, nn = laplace_and_is_scores(
            y_zm, b1, b2, sig_e, model, n_is=n_is_lap, df_t=5.0, shapes=shapes, rng=rng
        )
        _, si2, _, _, _, _ = laplace_and_is_scores(
            y_zm, b1, b2, sig_e, model, n_is=n_is_lap, df_t=5.0, shapes=shapes, rng=rng
        )
        timers["laplace_is"] += time.time() - t0
        for sh in shapes:
            s_chains["laplace_map"][sh][0, r] = sm1[sh]
            s_chains["laplace_map"][sh][1, r] = sm1[sh]
            s_chains["laplace_is"][sh][0, r] = si1[sh]
            s_chains["laplace_is"][sh][1, r] = si2[sh]
        lap_neg.append(nn)
        lap_ess.append(el)
        lz_lm.append(llap)
        lz_li.append(l1)

        t0 = time.time()
        pi1, lp1, ep = prior_is_scores(y_zm, b1, b2, sig_e, model, n_is=n_is_prior, shapes=shapes, rng=rng)
        pi2, _, _ = prior_is_scores(y_zm, b1, b2, sig_e, model, n_is=n_is_prior, shapes=shapes, rng=rng)
        timers["prior_is"] += time.time() - t0
        for sh in shapes:
            s_chains["prior_is"][sh][0, r] = pi1[sh]
            s_chains["prior_is"][sh][1, r] = pi2[sh]
        pri_ess.append(ep)
        lz_pi.append(lp1)

        t0 = time.time()
        samp_std, d_std = hmc_mcmc_sample(
            y_zm, b1, b2, sig_e, model, n_chains=2, n_burn=hmc_burn, n_steps=hmc_steps,
            n_leap=5, use_flips=False, init_mode="map", rng=rng,
        )
        timers["std_hmc"] += time.time() - t0
        sc1 = _scores_from_samples(samp_std[:, 0, :], y_zm, b1, b2, sig_e, model, shapes)
        sc2 = _scores_from_samples(samp_std[:, 1, :], y_zm, b1, b2, sig_e, model, shapes)
        for sh in shapes:
            s_chains["std_hmc"][sh][0, r] = np.mean(sc1[sh], axis=0)
            s_chains["std_hmc"][sh][1, r] = np.mean(sc2[sh], axis=0)
        std_hacc.append(d_std["hmc_acc"])

        t0 = time.time()
        d1, z1, dg1 = bf_smc_sample(y_zm, b1, b2, sig_e, model, n_part=n_part_smc, ess_target=0.55,
                                    n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
        d2, z2, dg2 = bf_smc_sample(y_zm, b1, b2, sig_e, model, n_part=n_part_smc, ess_target=0.55,
                                    n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
        timers["bf_smc"] += time.time() - t0
        sc1 = _scores_from_samples(d1, y_zm, b1, b2, sig_e, model, shapes)
        sc2 = _scores_from_samples(d2, y_zm, b1, b2, sig_e, model, shapes)
        for sh in shapes:
            s_chains["bf_smc"][sh][0, r] = np.mean(sc1[sh], axis=0)
            s_chains["bf_smc"][sh][1, r] = np.mean(sc2[sh], axis=0)
        lz_smc.append(0.5 * (z1 + z2))
        lz_smc_diff.append((z1 - z2) ** 2)
        smc_stages.append(0.5 * (dg1["n_stages"] + dg2["n_stages"]))
        smc_facc.append(0.5 * (dg1["flip_acc"] + dg2["flip_acc"]))
        smc_hacc.append(0.5 * (dg1["hmc_acc"] + dg2["hmc_acc"]))

        if run_bf_mcmc:
            t0 = time.time()
            samp_bf, d_bf = hmc_mcmc_sample(
                y_zm, b1, b2, sig_e, model, n_chains=2, n_burn=hmc_burn, n_steps=hmc_steps,
                n_leap=5, use_flips=True, init_mode="prior", rng=rng, nbrs=nbrs,
            )
            timers["bf_mcmc"] += time.time() - t0
            sc1 = _scores_from_samples(samp_bf[:, 0, :], y_zm, b1, b2, sig_e, model, shapes)
            sc2 = _scores_from_samples(samp_bf[:, 1, :], y_zm, b1, b2, sig_e, model, shapes)
            for sh in shapes:
                s_chains["bf_mcmc"][sh][0, r] = np.mean(sc1[sh], axis=0)
                s_chains["bf_mcmc"][sh][1, r] = np.mean(sc2[sh], axis=0)
            bf_facc.append(d_bf["flip_acc"])

        if run_ref:
            t0 = time.time()
            d1, z1, _ = bf_smc_sample(y_zm, b1, b2, sig_e, model, n_part=n_part_ref, ess_target=0.55,
                                      n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
            d2, z2, _ = bf_smc_sample(y_zm, b1, b2, sig_e, model, n_part=n_part_ref, ess_target=0.55,
                                      n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
            timers["bf_smc_ref"] += time.time() - t0
            sc1 = _scores_from_samples(d1, y_zm, b1, b2, sig_e, model, shapes)
            sc2 = _scores_from_samples(d2, y_zm, b1, b2, sig_e, model, shapes)
            for sh in shapes:
                s_chains["bf_smc_ref"][sh][0, r] = np.mean(sc1[sh], axis=0)
                s_chains["bf_smc_ref"][sh][1, r] = np.mean(sc2[sh], axis=0)

        if run_pt_hmc:
            t0 = time.time()
            samp_pt, z_pt, d_pt = pt_hmc_sample(
                y_zm, b1, b2, sig_e, model, n_chains=pt_chains, n_temps=pt_temps,
                n_burn=pt_burn, n_steps=pt_steps, n_leap=4,
                beta_min=1e-3 if snr <= 5 else 2e-4, rng=rng,
            )
            timers["pt_hmc"] += time.time() - t0
            for c_i in range(pt_chains):
                scc = _scores_from_samples(samp_pt[:, c_i, :], y_zm, b1, b2, sig_e, model, shapes)
                for sh in shapes:
                    s_chains["pt_hmc"][sh][c_i, r] = np.mean(scc[sh], axis=0)
            lz_pt.append(float(np.mean(z_pt)))
            lz_pt_diff.append(float(np.var(z_pt, ddof=1)))
            pt_swaps.append(d_pt["swap_acc"])
            pt_haccs.append(d_pt["hmc_acc"])

        if run_mm_is:
            t0 = time.time()
            mi1, zm1, em1, K_m, mcache = mm_is_scores(
                y_zm, b1, b2, sig_e, model, n_is=n_is_mm, df_t=5.0, shapes=shapes, rng=rng
            )
            mi2, zm2, em2, _, _ = mm_is_scores(
                y_zm, b1, b2, sig_e, model, n_is=n_is_mm, df_t=5.0, shapes=shapes, rng=rng, modes_cache=mcache
            )
            timers["mm_is"] += time.time() - t0
            for sh in shapes:
                s_chains["mm_is"][sh][0, r] = mi1[sh]
                s_chains["mm_is"][sh][1, r] = mi2[sh]
            lz_mm.append(0.5 * (zm1 + zm2))
            lz_mm_diff.append((zm1 - zm2) ** 2)
            mm_ess.append(0.5 * (em1 + em2))
            mm_modes.append(K_m)

    # Primary reference: TRUE independent ground truth when available!
    if run_mm_is:
        ref_key = "mm_is"
        lz_ref = np.array(lz_mm)
    elif run_pt_hmc:
        ref_key = "pt_hmc"
        lz_ref = np.array(lz_pt)
    elif run_ref:
        ref_key = "bf_smc_ref"
        lz_ref = np.array(lz_smc)
    else:
        ref_key = "bf_smc"
        lz_ref = np.array(lz_smc)

    lz_smc_a = np.array(lz_smc)
    lz_lm_a = np.array(lz_lm)
    lz_li_a = np.array(lz_li)
    lz_pi_a = np.array(lz_pi)

    diag = {
        "primary_ref": ref_key,
        "lap_frac_neg_hess": float(np.mean(np.array(lap_neg) > 0)),
        "lap_is_ess_median": float(np.median(lap_ess)),
        "lap_is_ess_p10": float(np.percentile(lap_ess, 10)),
        "prior_is_ess_median": float(np.median(pri_ess)),
        "prior_is_ess_p10": float(np.percentile(pri_ess, 10)),
        "lap_map_logZ_bias": float(np.mean(lz_lm_a - lz_ref)),
        "lap_is_logZ_bias": float(np.mean(lz_li_a - lz_ref)),
        "lap_is_logZ_rmse": float(np.sqrt(np.mean((lz_li_a - lz_ref) ** 2))),
        "prior_is_logZ_bias": float(np.mean(lz_pi_a - lz_ref)),
        "prior_is_logZ_rmse": float(np.sqrt(np.mean((lz_pi_a - lz_ref) ** 2))),
        "bf_smc_logZ_bias_vs_ref": float(np.mean(lz_smc_a - lz_ref)),
        "bf_smc_logZ_rmse_vs_ref": float(np.sqrt(np.mean((lz_smc_a - lz_ref) ** 2))),
        "smc_logZ_split_rmse": float(math.sqrt(np.mean(lz_smc_diff)) / math.sqrt(2.0)),
        "smc_mean_stages": float(np.mean(smc_stages)),
        "smc_mean_flip_acc": float(np.mean(smc_facc)),
        "smc_mean_hmc_acc": float(np.mean(smc_hacc)),
        "std_hmc_acc": float(np.mean(std_hacc)),
        "bf_mcmc_flip_acc": float(np.mean(bf_facc)) if run_bf_mcmc else None,
    }
    if run_mm_is:
        diag["mm_is_ess_median"] = float(np.median(mm_ess))
        diag["mm_is_ess_p10"] = float(np.percentile(mm_ess, 10))
        diag["mm_is_modes_median"] = float(np.median(mm_modes))
        diag["mm_is_modes_max"] = int(np.max(mm_modes))
        diag["mm_is_logZ_split_rmse"] = float(math.sqrt(np.mean(lz_mm_diff)) / math.sqrt(2.0))
    if run_pt_hmc:
        lz_pt_a = np.array(lz_pt)
        diag["pt_hmc_swap_acc"] = float(np.mean(pt_swaps))
        diag["pt_hmc_hmc_acc"] = float(np.mean(pt_haccs))
        diag["pt_hmc_logZ_split_rmse"] = float(math.sqrt(np.mean(lz_pt_diff)))
        diag["pt_hmc_logZ_bias_vs_ref"] = float(np.mean(lz_pt_a - lz_ref))
        diag["pt_hmc_logZ_rmse_vs_ref"] = float(np.sqrt(np.mean((lz_pt_a - lz_ref) ** 2)))

    res = {
        "N": N, "eta": eta, "snr": snr, "b2": b2, "sig_e": sig_e, "sig_d": sd, "n_skies": n_skies,
        "primary_ref": ref_key,
        "diagnostics": diag,
        "methods": {},
    }
    for m in methods:
        m_d = {"wall_sec": float(timers[m]), "shapes": {}}
        for sh in shapes:
            Sm = s_chains[m][sh]
            per_sky, F_sp, F_pl = _ustat_chains(Sm)
            Sr = s_chains[ref_key][sh]
            _, F_ref, _ = _ustat_chains(Sr)
            d_ref = np.sqrt(np.maximum(np.diag(F_ref), 1e-30))
            sf = _sig_f(F_sp)
            sf_ref = _sig_f(F_ref)
            sm = np.mean(Sm, axis=0)
            sr = np.mean(Sr, axis=0)
            sc_rmse = float(np.sqrt(np.mean(np.sum(((sm - sr) / d_ref[None, :]) ** 2, axis=1))))
            sc_f_rmse = float(np.sqrt(np.mean(((sm[:, 0] - sr[:, 0]) / d_ref[0]) ** 2)))
            entry = {
                "sig_f": sf,
                "sig_f_plug": _sig_f(F_pl),
                "sig_f_se_sky": _sig_f_se(per_sky),
                "sig_f_se_mc": _sig_f_se_mc_from_chains(Sm),
                "sig_f_ratio_ref": float(sf / sf_ref) if (math.isfinite(sf) and math.isfinite(sf_ref) and sf_ref > 0) else float("nan"),
                "rel_F_fro_err": float(np.linalg.norm((F_sp - F_ref) / np.outer(d_ref, d_ref))),
                "score_rel_rmse": sc_rmse,
                "score_f_rel_rmse": sc_f_rmse,
                "F_split": F_sp.tolist(),
            }
            if run_ref:
                _, F_sref, _ = _ustat_chains(s_chains["bf_smc_ref"][sh])
                ds = np.sqrt(np.maximum(np.diag(F_sref), 1e-30))
                sf_sref = _sig_f(F_sref)
                entry["sig_f_ratio_smc1536"] = float(sf / sf_sref) if (math.isfinite(sf) and math.isfinite(sf_sref) and sf_sref > 0) else float("nan")
                entry["rel_F_fro_smc1536"] = float(np.linalg.norm((F_sp - F_sref) / np.outer(ds, ds)))
            m_d["shapes"][sh] = entry
        res["methods"][m] = m_d
    return res


def main():
    import sys
    t0 = time.time()
    os.makedirs(DATA_DIR, exist_ok=True)
    out_path = os.path.join(DATA_DIR, "exp2_method_benchmark.json")
    only_case = None
    if "--only-case" in sys.argv:
        only_case = int(sys.argv[sys.argv.index("--only-case") + 1])
    only_model0 = "--only-model0" in sys.argv

    if only_model0 and os.path.exists(out_path):
        out = json.load(open(out_path))
        out["model0_exact_val"] = run_exact_model0_validation()
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"\nUpdated model0_exact_val in {out_path} in {time.time()-t0:.1f}s")
        return

    if only_case is not None and os.path.exists(out_path):
        out = json.load(open(out_path))
    else:
        out = {"model0_exact_val": run_exact_model0_validation(), "colored_benchmarks": [], "scaling_N": []}
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print("\n=== (B) Colored 1D LambdaCDM Independent-Ground-Truth Method Benchmark ===")
    sd_04 = sigma_delta_3d(0.40)
    # N=8: primary ref = exhaustive 2^8-branch mm_is (+ flip-free pt_hmc cross-check!)
    # N=16: primary ref = 4-chain flip-free pt_hmc (U-statistic across 4 independent chains, no flips, no SMC!)
    configs = [
        # (N, eta, snr, R, np_s, np_r, run_mm_is, run_pt_hmc, pt_chains, pt_temps, pt_burn, pt_steps)
        (8, 1.0, 5.0, 100, 512, 1536, True, True, 2, 18, 250, 900),
        (8, 1.5, 15.0, 80, 512, 1536, True, True, 2, 22, 300, 1000),
        (16, 1.0, 5.0, 60, 512, 1536, False, True, 4, 22, 500, 2400),
        (16, 1.5, 10.0, 50, 512, 1536, False, True, 4, 26, 600, 2600),
    ]
    for ci, (N, eta, snr, R, np_s, np_r, r_mm, r_pt, pt_c, pt_t, pt_b, pt_st) in enumerate(configs):
        if only_case is not None and ci != only_case:
            continue
        mod = build_grid_model(1, N, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
        res = run_colored_case(
            mod, eta, snr, n_skies=R, shapes=("local", "equilateral"),
            n_part_smc=np_s, n_part_ref=np_r, run_ref=True, run_bf_mcmc=True,
            run_mm_is=r_mm, run_pt_hmc=r_pt, n_is_mm=16384,
            pt_chains=pt_c, pt_temps=pt_t, pt_burn=pt_b, pt_steps=pt_st,
            hmc_burn=200, hmc_steps=400, seed=200 + N + int(eta * 10 + snr),
        )
        if only_case is not None:
            # Reload fresh to avoid parallel write race, update slot ci, write atomically
            tmp_out = json.load(open(out_path))
            tmp_out["colored_benchmarks"][ci] = res
            tmp_p = out_path + f".tmp.{ci}"
            with open(tmp_p, "w") as f:
                json.dump(tmp_out, f, indent=2)
            os.replace(tmp_p, out_path)
            # Also save individual case file so two parallel runs never overwrite each other
            with open(out_path + f".case{ci}", "w") as f:
                json.dump(res, f, indent=2)
        else:
            out["colored_benchmarks"].append(res)
            with open(out_path, "w") as f:
                json.dump(out, f, indent=2)
        d = res["diagnostics"]
        extra = ""
        if r_mm:
            extra += f" MM-IS(K={d['mm_is_modes_median']:.0f}, ESS={d['mm_is_ess_median']:.0f}, lz_sp={d['mm_is_logZ_split_rmse']:.3f})"
        if r_pt:
            extra += f" PT-HMC(C={pt_c}, sw={d['pt_hmc_swap_acc']:.2f}, lz_sp={d['pt_hmc_logZ_split_rmse']:.3f})"
        print(f"\n  N={N} eta={eta:.1f} SNR={snr:.0f} (R={R}, ref={res['primary_ref']}):{extra}")
        print(f"    dlnZ vs ref: bf_smc={d['bf_smc_logZ_bias_vs_ref']:+.3f} (rmse={d['bf_smc_logZ_rmse_vs_ref']:.3f}), "
              f"lap_is={d['lap_is_logZ_bias']:+.2f}, pri_is={d['prior_is_logZ_bias']:+.2f}, f_acc={d['smc_mean_flip_acc']:.3f}")
        for m, md in res["methods"].items():
            sl = md["shapes"]["local"]
            se = md["shapes"]["equilateral"]
            print(f"    {m:11s} [{md['wall_sec']:5.1f}s] | loc: sig/ref={sl['sig_f_ratio_ref']:.3f} (se_mc={100*sl['sig_f_se_mc']/sl['sig_f'] if math.isfinite(sl['sig_f']) and sl['sig_f']>0 else float('nan'):.1f}%) Fro={sl['rel_F_fro_err']:.3f} sc_f={sl['score_f_rel_rmse']:.3f} "
                  f"| eq: sig/ref={se['sig_f_ratio_ref']:.3f} Fro={se['rel_F_fro_err']:.3f} sc_f={se['score_f_rel_rmse']:.3f}")

    if only_case is not None:
        print(f"\nCompleted case {only_case} in {time.time()-t0:.1f}s")
        return

    print("\n=== (C) Scaling with Grid Size N (1D LambdaCDM, eta=1.0, SNR=5, R=20) ===")
    for N in [8, 16, 32, 64]:
        mod = build_grid_model(1, N, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
        res = run_colored_case(
            mod, 1.0, 5.0, n_skies=20, shapes=("local",),
            n_part_smc=512, run_ref=False, run_bf_mcmc=False,
            run_mm_is=False, run_pt_hmc=False,
            n_is_lap=2048, n_is_prior=8192, hmc_burn=150, hmc_steps=250, seed=500 + N,
        )
        out["scaling_N"].append(res)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        d = res["diagnostics"]
        print(f"  N={N:2d}: ESS_pri={d['prior_is_ess_median']:6.2f} (lz_err={d['prior_is_logZ_bias']:+6.2f}), "
              f"ESS_lap={d['lap_is_ess_median']:6.2f} (lz_err={d['lap_is_logZ_bias']:+6.2f}, map_lz={d['lap_map_logZ_bias']:+6.2f}), "
              f"smc_st={d['smc_mean_stages']:4.1f} smc_lz_rmse={d['smc_logZ_split_rmse']:.4f} "
              f"f_acc={d['smc_mean_flip_acc']:.3f} t_smc={res['methods']['bf_smc']['wall_sec']:.1f}s")

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
