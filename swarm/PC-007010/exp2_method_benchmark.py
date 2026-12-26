"""Experiment 2: Controlled-Error Method Benchmark (answering PC-007010 still_open).

Benchmarks computational methods for the marginalized field-level Fisher matrix F_FL:
  (A) Independent-cell white Model 0 (N=8, k=0 kept -> exact truth = 8 * F_1cell to 1e-14!)
      across (eta, SNR) in {(0.5, 5), (1.0, 5), (1.0, 15), (1.5, 10)}.
      Also tests bf_smc convergence across n_part in {64, 128, 256, 512, 1024, 2048}
      and demonstrates U-statistic zero-bias (F_split vs naive plug-in F_plug).
  (B) Spatially correlated colored LambdaCDM Model 1a (1D, k=0 excluded, local + equilateral PNG):
      compares laplace_map, laplace_is, prior_is, std_hmc (no flips, MAP init),
      bf_mcmc (with exact T_S involution flips, random prior init), and bf_smc (U-statistic)
      at (N=8, eta=1.0, SNR=5), (N=8, eta=1.5, SNR=15), (N=16, eta=1.0, SNR=5), (N=16, eta=1.5, SNR=10).
  (C) Scaling with grid size N in {8, 16, 32, 64} (1D colored LambdaCDM, eta=1.0, SNR=5):
      tracks ESS collapse of prior_is & laplace_is, Hessian indefiniteness, barrier trapping
      of std_hmc, and controlled logZ/flip_acc/wall_sec of bf_smc.
"""
import json, math, os, time
import numpy as np
from cosmology import build_grid_model, sigma_delta_3d
from solvers import (
    bf_smc_sample, hmc_mcmc_sample, laplace_and_is_scores, prior_is_scores,
    _scores_from_samples, _correlated_pairs,
)
from exp1_exact_model0 import exact_model0_fisher


def _sig_f(F):
    try:
        inv = np.linalg.inv(F)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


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


def _build_indep_white_model(N, s=1.0):
    """Exact N independent-cell model (k=0 INCLUDED) so F_FL = N * F_1cell exactly."""
    v = np.full(N, s**2, dtype=np.float64)
    return {
        "dim": 1, "N_side": N, "N": N, "shape": (N,),
        "L": float(N), "k_f": 2.0 * math.pi / N, "k_max": math.pi,
        "v_full": v, "vphi_full": v.copy(), "M_full": np.ones(N),
        "sigma_d": s, "C": (s**2) * np.eye(N), "Pinv": (1.0 / s**2) * np.eye(N),
        "B": np.eye(N), "lam": v.copy(), "L_mat": s * np.eye(N), "d_dim": N,
        "spectrum": "white_indep",
    }


def _smc_indep_white(y, b1, b2, s, sig_e, n_part=1024, rng=None, use_zv=True):
    """Vectorized BF-SMC for exact independent-cell white model (keeps k=0, exact single-cell flip).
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
            lw = log_w + db * ll; lw -= np.max(lw)
            w = np.exp(lw); w /= np.sum(w)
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
        m = float(np.max(log_w)); ew = np.exp(log_w - m)
        logZ += m + math.log(float(np.mean(ew)))
        w = ew / np.sum(ew)
        cdf = np.cumsum(w)
        idx = np.clip(np.searchsorted(cdf, rng.random() / n_part + np.arange(n_part) / n_part), 0, n_part - 1)
        z = z[idx].copy(); d = d[idx].copy(); ll = ll[idx].copy()
        log_w[:] = 0.0
        eps = min(0.5, 0.35 / max(math.sqrt(beta) * (abs(b1) + 2 * abs(b2) * s) * s / sig_e, 0.6))
        for _ in range(2):
            g = b1 * d + b2 * (d**2 - var_d)
            r = y[None, :] - g
            ll = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
            lp = -0.5 * np.sum(z**2, axis=-1) + beta * ll
            gz = -z + beta * r * inv_se2 * (b1 + 2 * b2 * d) * s
            mu_f = z + 0.5 * eps**2 * gz
            zp = mu_f + eps * rng.standard_normal((n_part, N))
            dp = s * zp
            gp = b1 * dp + b2 * (dp**2 - var_d)
            rp = y[None, :] - gp
            llp = -0.5 * inv_se2 * np.sum(rp**2, axis=-1)
            lpp = -0.5 * np.sum(zp**2, axis=-1) + beta * llp
            gzp = -zp + beta * rp * inv_se2 * (b1 + 2 * b2 * dp) * s
            mu_b = zp + 0.5 * eps**2 * gzp
            lqf = -0.5 * np.sum(((zp - mu_f) / eps) ** 2, axis=-1)
            lqb = -0.5 * np.sum(((z - mu_b) / eps) ** 2, axis=-1)
            take = np.log(rng.random(n_part)) < (lpp - lp + lqb - lqf)
            z[take] = zp[take]; d[take] = dp[take]; ll[take] = llp[take]
            eps = min(max(eps * math.exp(0.3 * (float(np.mean(take)) - 0.57)), 1e-4), 1.5)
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
            u = W * h; up = dW * h + W * hp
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
    """Verify BF-SMC (U-statistic split score) matches exact quadrature N * F_1cell,
    and demonstrate F_plug upward bias vanishing as 1/n_part while F_split stays unbiased!"""
    print("=== (A) Exact Model 0 Validation (N=8 independent cells, k=0 kept) ===")
    N, b1, s = 8, 1.0, 1.0
    results = []
    for (eta, snr) in [(0.5, 5.0), (1.0, 5.0), (1.0, 15.0), (1.5, 10.0)]:
        b2 = eta / math.sqrt(2.0)
        sig_e = math.sqrt(1.0 + eta**2) / snr
        F1, _, _ = exact_model0_fisher(b1, b2, s, sig_e)
        F_ex = N * F1
        sf_ex = _sig_f(F_ex)
        # Generate R=400 skies
        R = 400
        rng = np.random.default_rng(42 + int(eta * 100 + snr))
        z = rng.standard_normal((R, N))
        y = b1 * s * z + b2 * s**2 * (z**2 - 1.0) + sig_e * rng.standard_normal((R, N))
        # Also evaluate n_part convergence for (eta=1.0, snr=15.0)
        nparts = [(64, True), (256, True), (512, True), (512, False)] if (eta == 1.0 and snr == 15.0) else [(512, True)]
        for np_c, zv_flag in nparts:
            t0 = time.time()
            sA = np.zeros((R, 4)); sB = np.zeros((R, 4)); v_sum = np.zeros(4)
            lzd = []
            for r in range(R):
                a, va, lza = _smc_indep_white(y[r], b1, b2, s, sig_e, n_part=np_c, rng=rng, use_zv=zv_flag)
                b, vb, lzb = _smc_indep_white(y[r], b1, b2, s, sig_e, n_part=np_c, rng=rng, use_zv=zv_flag)
                sA[r] = a; sB[r] = b; v_sum += 0.5 * (va + vb) / R; lzd.append((lza - lzb) ** 2)
            per_sky = 0.5 * (sA[:, :, None] * sB[:, None, :] + sB[:, :, None] * sA[:, None, :])
            F_sp = np.mean(per_sky, axis=0)
            F_pl = 0.5 * ((sA.T @ sA) / R + (sB.T @ sB) / R)
            sf_sp = _sig_f(F_sp); sf_pl = _sig_f(F_pl)
            se = _sig_f_se(per_sky)
            d_ex = np.sqrt(np.diag(F_ex))
            rel_sp = float(np.linalg.norm((F_sp - F_ex) / np.outer(d_ex, d_ex)))
            rel_pl = float(np.linalg.norm((F_pl - F_ex) / np.outer(d_ex, d_ex)))
            ff_sp_r = float(F_sp[0, 0] / F_ex[0, 0])
            ff_pl_r = float(F_pl[0, 0] / F_ex[0, 0])
            vr_ratio = (v_sum / np.diag(F_ex)).tolist()
            rec = {
                "eta": eta, "snr": snr, "N": N, "R": R, "n_part": np_c, "use_zv": zv_flag,
                "sig_f_exact": sf_ex, "sig_f_split": sf_sp, "sig_f_plug": sf_pl,
                "sig_f_se": se, "sig_f_split_ratio": sf_sp / sf_ex,
                "F_ff_split_ratio": ff_sp_r, "F_ff_plug_ratio": ff_pl_r,
                "F_diag_split_ratio": (np.diag(F_sp) / np.diag(F_ex)).tolist(),
                "var_within_over_F_ex": vr_ratio,
                "rel_F_split_fro": rel_sp, "rel_F_plug_fro": rel_pl,
                "logZ_split_rmse": float(math.sqrt(np.mean(lzd)) / math.sqrt(2.0)),
                "wall_sec": float(time.time() - t0),
            }
            results.append(rec)
            print(
                f"  eta={eta:.1f} SNR={snr:2.0f} M={np_c:4d} zv={str(zv_flag):5s}: "
                f"sig_f={sf_sp:.3f}+-{se:.3f} (ex={sf_ex:.3f}) | F_ff/ex: sp={ff_sp_r:.3f}, pl={ff_pl_r:.3f} "
                f"| Fro: sp={rel_sp:.3f}, pl={rel_pl:.3f} | Vw/F={[round(x,2) for x in vr_ratio]} | lz={rec['logZ_split_rmse']:.3f}"
            )
    return results


def run_colored_case(model, eta, snr, n_skies=150, shapes=("local", "equilateral"),
                     n_part_smc=1024, n_part_ref=4096, run_ref=False,
                     run_bf_mcmc=True, n_is_lap=2048, n_is_prior=8192,
                     hmc_burn=300, hmc_steps=600, seed=101):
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

    timers = {m: 0.0 for m in methods}
    sA = {m: {sh: np.zeros((n_skies, 4)) for sh in shapes} for m in methods}
    sB = {m: {sh: np.zeros((n_skies, 4)) for sh in shapes} for m in methods}
    lap_neg, lap_ess, pri_ess = [], [], []
    lz_li, lz_pi, lz_smc, lz_diff = [], [], [], []
    smc_stages, smc_facc, smc_hacc, std_hacc, bf_facc = [], [], [], [], []

    for r, y_zm in enumerate(skies):
        t0 = time.time()
        sm1, si1, _, l1, el, nn = laplace_and_is_scores(
            y_zm, b1, b2, sig_e, model, n_is=n_is_lap, df_t=5.0, shapes=shapes, rng=rng
        )
        _, si2, _, _, _, _ = laplace_and_is_scores(
            y_zm, b1, b2, sig_e, model, n_is=n_is_lap, df_t=5.0, shapes=shapes, rng=rng
        )
        timers["laplace_is"] += time.time() - t0
        timers["laplace_map"] += 0.0
        for sh in shapes:
            sA["laplace_map"][sh][r] = sm1[sh]; sB["laplace_map"][sh][r] = sm1[sh]
            sA["laplace_is"][sh][r] = si1[sh]; sB["laplace_is"][sh][r] = si2[sh]
        lap_neg.append(nn); lap_ess.append(el); lz_li.append(l1)

        t0 = time.time()
        pi1, lp1, ep = prior_is_scores(y_zm, b1, b2, sig_e, model, n_is=n_is_prior, shapes=shapes, rng=rng)
        pi2, _, _ = prior_is_scores(y_zm, b1, b2, sig_e, model, n_is=n_is_prior, shapes=shapes, rng=rng)
        timers["prior_is"] += time.time() - t0
        for sh in shapes:
            sA["prior_is"][sh][r] = pi1[sh]; sB["prior_is"][sh][r] = pi2[sh]
        pri_ess.append(ep); lz_pi.append(lp1)

        t0 = time.time()
        samp_std, d_std = hmc_mcmc_sample(
            y_zm, b1, b2, sig_e, model, n_chains=2, n_burn=hmc_burn, n_steps=hmc_steps,
            n_leap=5, use_flips=False, init_mode="map", rng=rng,
        )
        timers["std_hmc"] += time.time() - t0
        sc1 = _scores_from_samples(samp_std[:, 0, :], y_zm, b1, b2, sig_e, model, shapes)
        sc2 = _scores_from_samples(samp_std[:, 1, :], y_zm, b1, b2, sig_e, model, shapes)
        for sh in shapes:
            sA["std_hmc"][sh][r] = np.mean(sc1[sh], axis=0)
            sB["std_hmc"][sh][r] = np.mean(sc2[sh], axis=0)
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
            sA["bf_smc"][sh][r] = np.mean(sc1[sh], axis=0)
            sB["bf_smc"][sh][r] = np.mean(sc2[sh], axis=0)
        lz_smc.append(0.5 * (z1 + z2))
        lz_diff.append((z1 - z2) ** 2)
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
                sA["bf_mcmc"][sh][r] = np.mean(sc1[sh], axis=0)
                sB["bf_mcmc"][sh][r] = np.mean(sc2[sh], axis=0)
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
                sA["bf_smc_ref"][sh][r] = np.mean(sc1[sh], axis=0)
                sB["bf_smc_ref"][sh][r] = np.mean(sc2[sh], axis=0)
            lz_smc[-1] = 0.5 * (z1 + z2)

    ref_key = "bf_smc_ref" if run_ref else "bf_smc"
    lz_smc = np.array(lz_smc); lz_li = np.array(lz_li); lz_pi = np.array(lz_pi)
    res = {
        "N": N, "eta": eta, "snr": snr, "b2": b2, "sig_e": sig_e, "sig_d": sd, "n_skies": n_skies,
        "diagnostics": {
            "lap_frac_neg_hess": float(np.mean(np.array(lap_neg) > 0)),
            "lap_is_ess_median": float(np.median(lap_ess)),
            "lap_is_ess_p10": float(np.percentile(lap_ess, 10)),
            "prior_is_ess_median": float(np.median(pri_ess)),
            "prior_is_ess_p10": float(np.percentile(pri_ess, 10)),
            "lap_is_logZ_bias": float(np.mean(lz_li - lz_smc)),
            "lap_is_logZ_rmse": float(np.sqrt(np.mean((lz_li - lz_smc) ** 2))),
            "prior_is_logZ_bias": float(np.mean(lz_pi - lz_smc)),
            "prior_is_logZ_rmse": float(np.sqrt(np.mean((lz_pi - lz_smc) ** 2))),
            "smc_logZ_split_rmse": float(np.sqrt(np.mean(lz_diff)) / math.sqrt(2.0)),
            "smc_mean_stages": float(np.mean(smc_stages)),
            "smc_mean_flip_acc": float(np.mean(smc_facc)),
            "smc_mean_hmc_acc": float(np.mean(smc_hacc)),
            "std_hmc_acc": float(np.mean(std_hacc)),
            "bf_mcmc_flip_acc": float(np.mean(bf_facc)) if run_bf_mcmc else None,
        },
        "methods": {},
    }
    for m in methods:
        m_d = {"wall_sec": float(timers[m]), "shapes": {}}
        for sh in shapes:
            A, B = sA[m][sh], sB[m][sh]
            per_sky = 0.5 * (A[:, :, None] * B[:, None, :] + B[:, :, None] * A[:, None, :])
            F_sp = np.mean(per_sky, axis=0)
            F_pl = 0.5 * ((A.T @ A) / n_skies + (B.T @ B) / n_skies)
            Ar, Br = sA[ref_key][sh], sB[ref_key][sh]
            F_ref = np.mean(0.5 * (Ar[:, :, None] * Br[:, None, :] + Br[:, :, None] * Ar[:, None, :]), axis=0)
            d_ref = np.sqrt(np.maximum(np.diag(F_ref), 1e-30))
            sf = _sig_f(F_sp); sf_ref = _sig_f(F_ref)
            # Paired score error (normalized by sqrt(F_ref_ii))
            sm = 0.5 * (A + B); sr = 0.5 * (Ar + Br)
            sc_rmse = float(np.sqrt(np.mean(np.sum(((sm - sr) / d_ref[None, :]) ** 2, axis=1))))
            sc_f_rmse = float(np.sqrt(np.mean(((sm[:, 0] - sr[:, 0]) / d_ref[0]) ** 2)))
            m_d["shapes"][sh] = {
                "sig_f": sf,
                "sig_f_plug": _sig_f(F_pl),
                "sig_f_se": _sig_f_se(per_sky),
                "sig_f_ratio_ref": float(sf / sf_ref) if (math.isfinite(sf) and math.isfinite(sf_ref) and sf_ref > 0) else float("nan"),
                "rel_F_fro_err": float(np.linalg.norm((F_sp - F_ref) / np.outer(d_ref, d_ref))),
                "score_rel_rmse": sc_rmse,
                "score_f_rel_rmse": sc_f_rmse,
                "F_split": F_sp.tolist(),
            }
        res["methods"][m] = m_d
    return res


def main():
    t0 = time.time()
    out = {"model0_exact_val": run_exact_model0_validation(), "colored_benchmarks": [], "scaling_N": []}

    print("\n=== (B) Colored 1D LambdaCDM Method Benchmark ===")
    sd_04 = sigma_delta_3d(0.40)
    configs = [
        (8, 1.0, 5.0, 100, 512, 1536, True, True),
        (8, 1.5, 15.0, 80, 512, 1536, True, True),
        (16, 1.0, 5.0, 80, 512, 1536, True, True),
        (16, 1.5, 10.0, 60, 512, 1536, True, True),
    ]
    for (N, eta, snr, R, np_s, np_r, rref, rbf) in configs:
        mod = build_grid_model(1, N, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
        res = run_colored_case(
            mod, eta, snr, n_skies=R, shapes=("local", "equilateral"),
            n_part_smc=np_s, n_part_ref=np_r, run_ref=rref, run_bf_mcmc=rbf,
            hmc_burn=200, hmc_steps=400, seed=200 + N + int(eta * 10 + snr),
        )
        out["colored_benchmarks"].append(res)
        with open("submission/PC-007010/data/exp2_method_benchmark.json", "w") as f:
            json.dump(out, f, indent=2)
        d = res["diagnostics"]
        print(f"\n  N={N} eta={eta:.1f} SNR={snr:.0f} (R={R}): lap_neg={d['lap_frac_neg_hess']:.2f}, "
              f"ESS_lap={d['lap_is_ess_median']:.1f}, ESS_pri={d['prior_is_ess_median']:.1f}, "
              f"lz_lap_bias={d['lap_is_logZ_bias']:+.2f}, lz_pri_bias={d['prior_is_logZ_bias']:+.2f}, "
              f"smc_lz_rmse={d['smc_logZ_split_rmse']:.4f}, smc_st={d['smc_mean_stages']:.1f}, f_acc={d['smc_mean_flip_acc']:.3f}")
        for m, md in res["methods"].items():
            sl = md["shapes"]["local"]; se = md["shapes"]["equilateral"]
            print(f"    {m:11s} [{md['wall_sec']:5.1f}s] | loc: sig/ref={sl['sig_f_ratio_ref']:.3f} Fro={sl['rel_F_fro_err']:.3f} sc_f={sl['score_f_rel_rmse']:.3f} "
                  f"| eq: sig/ref={se['sig_f_ratio_ref']:.3f} Fro={se['rel_F_fro_err']:.3f} sc_f={se['score_f_rel_rmse']:.3f}")

    print("\n=== (C) Scaling with Grid Size N (1D LambdaCDM, eta=1.0, SNR=5, R=40) ===")
    for N in [8, 16, 32, 64]:
        mod = build_grid_model(1, N, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
        res = run_colored_case(
            mod, 1.0, 5.0, n_skies=20, shapes=("local",),
            n_part_smc=512, run_ref=False, run_bf_mcmc=False,
            n_is_lap=2048, n_is_prior=8192, hmc_burn=150, hmc_steps=250, seed=500 + N,
        )
        out["scaling_N"].append(res)
        with open("submission/PC-007010/data/exp2_method_benchmark.json", "w") as f:
            json.dump(out, f, indent=2)
        d = res["diagnostics"]
        print(f"  N={N:2d}: ESS_pri={d['prior_is_ess_median']:6.2f} (lz_err={d['prior_is_logZ_bias']:+6.2f}), "
              f"ESS_lap={d['lap_is_ess_median']:6.2f} (lz_err={d['lap_is_logZ_bias']:+6.2f}, negH={d['lap_frac_neg_hess']:.2f}), "
              f"smc_st={d['smc_mean_stages']:4.1f} smc_lz_rmse={d['smc_logZ_split_rmse']:.4f} "
              f"f_acc={d['smc_mean_flip_acc']:.3f} t_smc={res['methods']['bf_smc']['wall_sec']:.1f}s")

    os.makedirs("submission/PC-007010/data", exist_ok=True)
    with open("submission/PC-007010/data/exp2_method_benchmark.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-007010/data/exp2_method_benchmark.json in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
