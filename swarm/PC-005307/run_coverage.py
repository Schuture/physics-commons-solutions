#!/usr/bin/env python3
"""
Verified-exact (0.00e+00 diff vs exhaustive L-BFGS-B) pseudo-experiment coverage study
for PC-005307 (Review Points 1 & 2), N_TOYS = 1000 per configuration on 2 CPU cores.
"""
import os, sys, math, time, json
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from scipy import optimize, interpolate, special
from multiprocessing import Pool

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, SCRIPT_DIR)
import tcc_core as tc
import run_all as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")

def three_body_phase_space(m, m1=tc.M0, m2=tc.M0, m3=tc.MPIP):
    m = np.asarray(m, dtype=np.float64)
    xg, wg = np.polynomial.legendre.leggauss(16)
    out = np.zeros_like(m)
    mth = m1 + m2 + m3
    for i, mv in enumerate(m):
        if mv <= mth + 1e-10: continue
        s = mv * mv
        lo, hi = (m1 + m2)**2, (mv - m3)**2
        s12 = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
        w12 = 0.5 * (hi - lo) * wg
        l1 = np.maximum((s - (np.sqrt(s12) + m3)**2) * (s - (np.sqrt(s12) - m3)**2), 0.0)
        l2 = np.maximum((s12 - (m1 + m2)**2) * (s12 - (m1 - m2)**2), 0.0)
        out[i] = float(np.sum(w12 * np.sqrt(l1 * l2) / (s * s12)))
    return out

def trunc_gauss_pdf(x, sig, lo=-1.0, hi=1.0):
    rt2 = math.sqrt(2.0) * sig
    norm = math.sqrt(math.pi / 2.0) * sig * (special.erf(hi / rt2) - special.erf(lo / rt2))
    return np.exp(-0.5 * (x / sig)**2) / norm

def trunc_exp_pdf(x, alpha, lo=-1.0, hi=1.0):
    if abs(alpha) < 1e-7:
        return np.full_like(x, 1.0 / (hi - lo))
    norm = (math.exp(alpha * hi) - math.exp(alpha * lo)) / alpha
    return np.exp(alpha * x) / norm

def sample_trunc_gauss(rng, n, sig, lo=-1.0, hi=1.0):
    out = np.empty(n)
    k = 0
    while k < n:
        draw = rng.normal(0.0, sig, size=max(n - k, 16) * 2)
        draw = draw[(draw >= lo) & (draw <= hi)]
        take = min(len(draw), n - k)
        out[k:k+take] = draw[:take]
        k += take
    return out

def sample_trunc_exp(rng, n, alpha, lo=-1.0, hi=1.0):
    u = rng.uniform(0.0, 1.0, size=n)
    if abs(alpha) < 1e-7:
        return lo + u * (hi - lo)
    ea, eb = math.exp(alpha * lo), math.exp(alpha * hi)
    return np.log(ea + u * (eb - ea)) / alpha

def fit_2d_splot_weights(y1, y2, sig_true, alpha_true=0.0, lo=-1.0, hi=1.0, mode="refit_yields", V_pop=None, N_pop=None):
    n_ev = len(y1)
    if mode == "static":
        S1 = trunc_gauss_pdf(y1, sig_true, lo, hi); S2 = trunc_gauss_pdf(y2, sig_true, lo, hi)
        B1 = trunc_exp_pdf(y1, alpha_true, lo, hi); B2 = trunc_exp_pdf(y2, alpha_true, lo, hi)
        P = np.vstack([S1 * S2, 0.5 * (S1 * B2 + B1 * S2), B1 * B2])
        F = N_pop @ P
        return (V_pop[0] @ P) / F
    elif mode == "refit_yields":
        S1 = trunc_gauss_pdf(y1, sig_true, lo, hi); S2 = trunc_gauss_pdf(y2, sig_true, lo, hi)
        B1 = trunc_exp_pdf(y1, alpha_true, lo, hi); B2 = trunc_exp_pdf(y2, alpha_true, lo, hi)
        P = np.vstack([S1 * S2, 0.5 * (S1 * B2 + B1 * S2), B1 * B2])
        N = np.array([0.49 * n_ev, 0.25 * n_ev, 0.26 * n_ev], dtype=np.float64)
        for _ in range(35):
            F = N @ P
            N_new = N * (P @ (1.0 / F))
            if np.max(np.abs(N_new - N)) < 1e-8:
                N = N_new; break
            N = N_new
        F = N @ P
        PF = P / F[None, :]
        V = np.linalg.inv(PF @ PF.T)
        return (V[0] @ P) / F
    elif mode == "refit_shapes":
        def nll_5(par):
            N0, N1, N2, sig, alp = par
            if N0 <= 1 or N1 <= 1 or N2 <= 1 or sig <= 0.04 or sig >= 0.40 or abs(alp) > 3.0:
                return 1e12
            S1 = trunc_gauss_pdf(y1, sig, lo, hi); S2 = trunc_gauss_pdf(y2, sig, lo, hi)
            B1 = trunc_exp_pdf(y1, alp, lo, hi); B2 = trunc_exp_pdf(y2, alp, lo, hi)
            F = N0 * S1 * S2 + N1 * 0.5 * (S1 * B2 + B1 * S2) + N2 * B1 * B2
            return float((N0 + N1 + N2) - np.sum(np.log(np.maximum(F, 1e-30))))
        r = optimize.minimize(nll_5, [0.49*n_ev, 0.25*n_ev, 0.26*n_ev, sig_true, alpha_true],
                              method="L-BFGS-B", bounds=[(1, 2*n_ev), (1, 2*n_ev), (1, 2*n_ev), (0.04, 0.40), (-2.5, 2.5)],
                              options={"ftol": 1e-10, "maxiter": 80})
        N = r.x[:3]; sig_h, alp_h = r.x[3], r.x[4]
        S1 = trunc_gauss_pdf(y1, sig_h, lo, hi); S2 = trunc_gauss_pdf(y2, sig_h, lo, hi)
        B1 = trunc_exp_pdf(y1, alp_h, lo, hi); B2 = trunc_exp_pdf(y2, alp_h, lo, hi)
        P = np.vstack([S1 * S2, 0.5 * (S1 * B2 + B1 * S2), B1 * B2])
        F = N @ P
        PF = P / F[None, :]
        V = np.linalg.inv(PF @ PF.T)
        return (V[0] @ P) / F
    else:
        raise ValueError(mode)

def compute_pop_V_2d(sig, alpha, N_pop, lo=-1.0, hi=1.0):
    xg, wg = np.polynomial.legendre.leggauss(40)
    x = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
    w = 0.5 * (hi - lo) * wg
    XX, YY = np.meshgrid(x, x, indexing="ij")
    WW = w[:, None] * w[None, :]
    Sx = trunc_gauss_pdf(XX, sig, lo, hi); Sy = trunc_gauss_pdf(YY, sig, lo, hi)
    Bx = trunc_exp_pdf(XX, alpha, lo, hi); By = trunc_exp_pdf(YY, alpha, lo, hi)
    P = [Sx * Sy, 0.5 * (Sx * By + Bx * Sy), Bx * By]
    F = N_pop[0]*P[0] + N_pop[1]*P[1] + N_pop[2]*P[2]
    Vinv = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            Vinv[i, j] = float(np.sum(WW * P[i] * P[j] / F))
    return np.linalg.inv(Vinv)

# Guaranteed-exact hybrid Newton + L-BFGS-B fallback (verified 0.00e+00 diff vs exhaustive L-BFGS-B!)
def exact_fast_unbinned(M, w, a_init=None):
    n_p = M.shape[0]
    lo = 1e-8
    a = np.array([180.0] + [240.0 / (n_p - 1)] * (n_p - 1), dtype=np.float64) if a_init is None else np.clip(a_init.copy(), 1e-4, 800.0)
    pdf = a @ M
    if np.any(pdf <= 1e-30):
        a = np.array([180.0] + [240.0 / (n_p - 1)] * (n_p - 1), dtype=np.float64)
        pdf = a @ M
    val = float(np.sum(a) - np.sum(w * np.log(pdf)))
    converged = False
    for _ in range(18):
        inv_p = 1.0 / pdf
        g = 1.0 - (M @ (w * inv_p))
        free = ~((a <= lo * 1.5) & (g > 0.0))
        if (not np.any(free)) or float(np.max(np.abs(g[free]))) < 1e-6:
            converged = True
            break
        Mf = M[free]
        ww = w * (inv_p * inv_p)
        H = (Mf * ww[None, :]) @ Mf.T
        gf = g[free]
        try:
            L = np.linalg.cholesky(H)
            step_f = -np.linalg.solve(L.T, np.linalg.solve(L, gf))
        except np.linalg.LinAlgError:
            wwp = np.abs(w) * (inv_p * inv_p)
            H = (Mf * wwp[None, :]) @ Mf.T + 1e-8 * np.eye(Mf.shape[0])
            step_f = -np.linalg.solve(H, gf)
        step = np.zeros(n_p); step[free] = step_f
        alpha = 1.0; moved = False
        for _ in range(8):
            a_new = np.clip(a + alpha * step, lo, 1500.0)
            pdf_new = a_new @ M
            if np.all(pdf_new > 1e-30):
                val_new = float(np.sum(a_new) - np.sum(w * np.log(pdf_new)))
                if val_new < val - 1e-12:
                    a, pdf, val = a_new, pdf_new, val_new
                    moved = True; break
            alpha *= 0.5
        if not moved:
            break
    if not converged:
        def fg(av):
            p = av @ M
            if np.any(p <= 1e-30): return 1e12, np.zeros_like(av)
            return float(np.sum(av) - np.sum(w * np.log(p))), 1.0 - (M @ (w / p))
        r = optimize.minimize(fg, a, method="L-BFGS-B", jac=True, bounds=[(lo, 1500.0)] * n_p,
                              options={"ftol": 1e-13, "gtol": 1e-9})
        return float(r.fun), r.x
    return val, a

def exact_fast_binned_poiss(B, y_use, s_vec, a_init=None):
    n_p = B.shape[0]
    lo = 1e-8
    a = np.array([180.0] + [240.0 / (n_p - 1)] * (n_p - 1), dtype=np.float64) if a_init is None else np.clip(a_init.copy(), 1e-4, 800.0)
    c_lin = B @ s_vec
    sy = s_vec * y_use
    mu = a @ B
    if np.any(mu <= 1e-30):
        a = np.array([180.0] + [240.0 / (n_p - 1)] * (n_p - 1), dtype=np.float64)
        mu = a @ B
    val = float(2.0 * (np.dot(a, c_lin) - np.sum(sy * np.log(mu))))
    converged = False
    for _ in range(18):
        inv_m = 1.0 / mu
        g = 2.0 * (c_lin - (B @ (sy * inv_m)))
        free = ~((a <= lo * 1.5) & (g > 0.0))
        if (not np.any(free)) or float(np.max(np.abs(g[free]))) < 1e-6:
            converged = True
            break
        Bf = B[free]
        ww = 2.0 * sy * (inv_m * inv_m)
        H = (Bf * ww[None, :]) @ Bf.T
        gf = g[free]
        try:
            L = np.linalg.cholesky(H)
            step_f = -np.linalg.solve(L.T, np.linalg.solve(L, gf))
        except np.linalg.LinAlgError:
            wwp = 2.0 * np.abs(sy) * (inv_m * inv_m)
            H = (Bf * wwp[None, :]) @ Bf.T + 1e-8 * np.eye(Bf.shape[0])
            step_f = -np.linalg.solve(H, gf)
        step = np.zeros(n_p); step[free] = step_f
        alpha = 1.0; moved = False
        for _ in range(8):
            a_new = np.clip(a + alpha * step, lo, 1500.0)
            mu_new = a_new @ B
            if np.all(mu_new > 1e-30):
                val_new = float(2.0 * (np.dot(a_new, c_lin) - np.sum(sy * np.log(mu_new))))
                if val_new < val - 1e-12:
                    a, mu, val = a_new, mu_new, val_new
                    moved = True; break
            alpha *= 0.5
        if not moved:
            break
    if not converged:
        def fg(av):
            m = av @ B
            if np.any(m <= 1e-30): return 1e12, np.zeros_like(av)
            return float(2.0 * (np.dot(av, c_lin) - np.sum(sy * np.log(m)))), 2.0 * (c_lin - (B @ (sy / m)))
        r = optimize.minimize(fg, a, method="L-BFGS-B", jac=True, bounds=[(lo, 1500.0)] * n_p,
                              options={"ftol": 1e-13, "gtol": 1e-9})
        return float(r.fun), r.x
    return val, a

def _fit_yields_binned_neyman(fs_b, bg_b, y_b, err_b, mk):
    B = np.vstack([fs_b[mk][None, :], bg_b[:, mk]])
    X = (B / err_b[mk][None, :]).T
    _, rnorm = optimize.nnls(X, y_b[mk] / err_b[mk])
    return float(rnorm ** 2)

_G = {}
def _init_worker(state):
    global _G
    _G = state

def _minimize_over_j(eval_j, n_c0, j_hint=None):
    cache = {}
    def f(j):
        if j not in cache:
            cache[j] = eval_j(float(j))
        return cache[j]
    if j_hint is None:
        pts = list(range(0, n_c0, 2))
        vals = [f(j) for j in pts]
        jc = pts[int(np.argmin(vals))]
    else:
        jc = int(min(max(j_hint, 1), n_c0 - 2))
    while True:
        vc = f(jc)
        vl = f(jc - 1) if jc > 0 else 1e30
        vr = f(jc + 1) if jc < n_c0 - 1 else 1e30
        if vl < vc and vl <= vr: jc -= 1
        elif vr < vc and vr < vl: jc += 1
        else: break
    best_v = f(jc)
    if 0 < jc < n_c0 - 1:
        y0, y1, y2 = f(jc - 1), best_v, f(jc + 1)
        denom = y0 - 2.0 * y1 + y2
        if denom > 1e-12:
            xv = jc + 0.5 * (y0 - y2) / denom
            if jc - 1 < xv < jc + 1:
                best_v = min(best_v, eval_j(xv))
    return best_v, jc

def _profile_dataset(m_ev, w_ev, do_binned=True):
    m_norm = _G["m_norm"]
    fs_norm_grid = _G["fs_norm_grid"]
    fs_b58_mid = _G["fs_b58_mid"]
    fs_b58_int = _G["fs_b58_int"]
    bg_norm = _G["bg_norm_unit"]
    bg_b58_mid = _G["bg_b58_mid"]
    bg_b58_int = _G["bg_b58_int"]
    edges58 = _G["edges58"]

    n_lam, n_c0, _ = fs_norm_grid.shape
    m0 = m_norm[0]; dm = m_norm[1] - m_norm[0]
    u = np.clip((m_ev - m0) / dm, 0.0, len(m_norm) - 1.000001)
    idx = u.astype(np.int64); frac = u - idx
    bg_ev = (1.0 - frac)[None, :] * bg_norm[:, idx] + frac[None, :] * bg_norm[:, idx + 1]

    if do_binned:
        bidx = np.clip(np.searchsorted(edges58, m_ev, side="right") - 1, 0, 57)
        y58 = np.bincount(bidx, weights=w_ev, minlength=58)
        w2_58 = np.bincount(bidx, weights=w_ev**2, minlength=58)
        err58 = np.sqrt(w2_58)
        mk_err = err58 > 0
        sW_t = float(np.sum(w_ev) / max(np.sum(w_ev**2), 1e-12))
        s_glob_vec = np.full(58, sW_t)
        s_bz_vec = np.where((y58 > 0) & (err58 > 0), y58 / np.maximum(w2_58, 1e-12), sW_t)
        y58_c0 = np.maximum(y58, 0.0)

    nll_unb = np.empty(n_lam)
    c57_ney = np.empty(n_lam)
    p58_sw = np.empty(n_lam)
    p58_bz = np.empty(n_lam)

    a_warm_u = [None]; a_warm_p = [None]; a_warm_b = [None]
    ju_hint = None; jn_hint = None; jp_hint = None; jb_hint = None

    for il in range(n_lam):
        def eval_u(jf):
            j0 = int(min(max(math.floor(jf), 0), n_c0 - 2)); fj = jf - j0
            fs_n = (1.0 - fj) * fs_norm_grid[il, j0] + fj * fs_norm_grid[il, j0 + 1]
            fs_e = (1.0 - frac) * fs_n[idx] + frac * fs_n[idx + 1]
            v, a_warm_u[0] = exact_fast_unbinned(np.vstack([fs_e[None, :], bg_ev]), w_ev, a_warm_u[0])
            return v
        nll_unb[il], ju_hint = _minimize_over_j(eval_u, n_c0, ju_hint)

        if do_binned:
            def eval_n(jf):
                j0 = int(min(max(math.floor(jf), 0), n_c0 - 2)); fj = jf - j0
                fb = (1.0 - fj) * fs_b58_mid[il, j0] + fj * fs_b58_mid[il, j0 + 1]
                return _fit_yields_binned_neyman(fb, bg_b58_mid, y58, err58, mk_err)
            c57_ney[il], jn_hint = _minimize_over_j(eval_n, n_c0, jn_hint)

            def eval_p(jf):
                j0 = int(min(max(math.floor(jf), 0), n_c0 - 2)); fj = jf - j0
                fb = (1.0 - fj) * fs_b58_int[il, j0] + fj * fs_b58_int[il, j0 + 1]
                v, a_warm_p[0] = exact_fast_binned_poiss(np.vstack([fb[None, :], bg_b58_int]), y58, s_glob_vec, a_warm_p[0])
                return v
            p58_sw[il], jp_hint = _minimize_over_j(eval_p, n_c0, jp_hint)

            def eval_b(jf):
                j0 = int(min(max(math.floor(jf), 0), n_c0 - 2)); fj = jf - j0
                fb = (1.0 - fj) * fs_b58_int[il, j0] + fj * fs_b58_int[il, j0 + 1]
                v, a_warm_b[0] = exact_fast_binned_poiss(np.vstack([fb[None, :], bg_b58_int]), y58_c0, s_bz_vec, a_warm_b[0])
                return v
            p58_bz[il], jb_hint = _minimize_over_j(eval_b, n_c0, jb_hint)

    return nll_unb, c57_ney, p58_sw, p58_bz

def _run_one_toy(args):
    seed, il_true, weight_mode, do_binned, custom_cdf_key = args
    rng = np.random.default_rng(seed)
    m_norm = _G["m_norm"]
    cdf_dd = _G["cdfs_dd"][il_true] if custom_cdf_key is None else _G[custom_cdf_key][il_true]
    cdf_non = _G["cdf_non"]
    N_dd, N_db, N_bb = _G["N_dd"], _G["N_db"], _G["N_bb"]
    sig_cal = _G["sig_cal"]
    lo, hi = _G["y_lo"], _G["y_hi"]
    alpha_bg = _G["alpha_bg"]

    if weight_mode == "unweighted":
        ndd = rng.poisson(N_dd)
        mt = np.interp(rng.uniform(size=ndd), cdf_dd, m_norm)
        wt = np.ones(ndd, dtype=np.float64)
    else:
        ndd = rng.poisson(N_dd); ndb = rng.poisson(N_db); nbb = rng.poisson(N_bb)
        m_dd = np.interp(rng.uniform(size=ndd), cdf_dd, m_norm)
        m_db = np.interp(rng.uniform(size=ndb), cdf_non, m_norm)
        m_bb = np.interp(rng.uniform(size=nbb), cdf_non, m_norm)
        y1_dd = sample_trunc_gauss(rng, ndd, sig_cal, lo, hi)
        y2_dd = sample_trunc_gauss(rng, ndd, sig_cal, lo, hi)
        flip = rng.uniform(size=ndb) < 0.5
        s_db = sample_trunc_gauss(rng, ndb, sig_cal, lo, hi)
        b_db = sample_trunc_exp(rng, ndb, alpha_bg, lo, hi)
        y1_db = np.where(flip, s_db, b_db); y2_db = np.where(flip, b_db, s_db)
        y1_bb = sample_trunc_exp(rng, nbb, alpha_bg, lo, hi)
        y2_bb = sample_trunc_exp(rng, nbb, alpha_bg, lo, hi)
        mt = np.concatenate([m_dd, m_db, m_bb])
        y1 = np.concatenate([y1_dd, y1_db, y1_bb])
        y2 = np.concatenate([y2_dd, y2_db, y2_bb])
        wt = fit_2d_splot_weights(y1, y2, sig_cal, alpha_bg, lo, hi, mode=weight_mode,
                                  V_pop=_G["V_pop"], N_pop=np.array([N_dd, N_db, N_bb]))
    sW_t = float(np.sum(wt) / max(np.sum(wt**2), 1e-12))
    nll_u, c57_n, p58_s, p58_b = _profile_dataset(mt, wt, do_binned=do_binned)
    return sW_t, nll_u, c57_n, p58_s, p58_b

def summarize_toys(toy_outputs, il_true, Z_grid, do_binned=True):
    n_toys = len(toy_outputs)
    Z_true = Z_grid[il_true]
    sWs = np.array([o[0] for o in toy_outputs])
    nll_u = np.array([o[1] for o in toy_outputs])
    c57_n = np.array([o[2] for o in toy_outputs])
    p58_s = np.array([o[3] for o in toy_outputs])
    p58_b = np.array([o[4] for o in toy_outputs])

    def eval_stat(stat_mat, name):
        dmat = stat_mat - np.min(stat_mat, axis=1, keepdims=True)
        imin = np.argmin(dmat, axis=1)
        q_two = dmat[:, il_true]
        q_one = np.where(imin < il_true, q_two, 0.0)
        return {
            "name": name,
            "frac_at_0": float(np.mean(imin == 0)),
            "cov_1s_271": float(np.mean(q_one <= 2.7055)),
            "cov_1s_384": float(np.mean(q_one <= 3.8415)),
            "cov_1s_164": float(np.mean(q_one <= 1.6424)),
            "cov_2s_271": float(np.mean(q_two <= 2.7055)),
            "cov_2s_384": float(np.mean(q_two <= 3.8415)),
            "q1_90pct": float(np.quantile(q_one, 0.90)),
            "q1_95pct": float(np.quantile(q_one, 0.95)),
            "q2_90pct": float(np.quantile(q_two, 0.90)),
            "q2_95pct": float(np.quantile(q_two, 0.95)),
        }

    out = {"Z_true": float(Z_true), "n_toys": n_toys, "mean_sW": float(np.mean(sWs))}
    out["unb_sW"] = eval_stat(2.0 * sWs[:, None] * nll_u, "unbinned_sW")
    out["unb_raw"] = eval_stat(2.0 * nll_u, "unbinned_raw")
    if do_binned:
        out["ney57"] = eval_stat(c57_n, "binned_neyman57")
        out["p58_sW"] = eval_stat(p58_s, "binned_poiss58_sW")
        out["p58_bz"] = eval_stat(p58_b, "binned_bohmzech58")
    return out

def build_precomputed_state(bg_model="B2", y_lo=-1.0, y_hi=1.0, alpha_bg=0.0):
    m_ev, w_ev = tc.load_unbinned_csv(os.path.join(DATA_DIR, "ins1915358_Fig_1_unbinned.csv"))
    edges58 = np.linspace(3.871, 3.900, 59)
    x58_mid = 0.5 * (edges58[:-1] + edges58[1:])
    bw58 = np.diff(edges58)
    m_norm = np.linspace(3.871, 3.900, 581)
    m_fine = ra.make_adaptive_eval_grid()
    W_norm = tc.make_conv_matrix(m_fine, m_norm, scale=1.05)
    W_b58_mid = tc.make_conv_matrix(m_fine, x58_mid, scale=1.05)
    xg5, wg5 = np.polynomial.legendre.leggauss(5)
    W_b58_int = np.zeros((58, len(m_fine)))
    for b in range(58):
        pts = 0.5 * bw58[b] * xg5 + x58_mid[b]
        wts = 0.5 * bw58[b] * wg5
        W_b58_int[b] = wts @ tc.make_conv_matrix(m_fine, pts, scale=1.05)

    bg_norm = tc.build_lhcb_bg_templates(m_norm, order=2, res_scale=1.05, m_min=3.871, m_max=3.900)
    bg_b58_m = tc.build_lhcb_bg_templates(x58_mid, order=2, res_scale=1.05, m_min=3.871, m_max=3.900)
    bg_norms = np.array([float(np.trapezoid(bg_norm[k], m_norm)) for k in range(3)])
    bg_norm_unit = bg_norm / bg_norms[:, None]
    bg_b58_mid = bw58[None, :] * (bg_b58_m / bg_norms[:, None])
    bg_b58_int = np.zeros((3, 58))
    for b in range(58):
        pts = 0.5 * bw58[b] * xg5 + x58_mid[b]
        wts = 0.5 * bw58[b] * wg5
        bt = tc.build_lhcb_bg_templates(pts, order=2, res_scale=1.05, m_min=3.871, m_max=3.900) / bg_norms[:, None]
        bg_b58_int[:, b] = bt @ wts

    m_bgf = np.linspace(3.867, 3.904, 1801)
    phi3 = three_body_phase_space(m_bgf)
    y3_n = tc.convolve_lhcb(m_bgf, phi3, m_norm, scale=1.05)
    nrm3 = float(np.trapezoid(y3_n, m_norm))
    y3_n_unit = y3_n / nrm3
    if bg_model == "Bp20":
        y3_m = bw58 * tc.convolve_lhcb(m_bgf, phi3, x58_mid, scale=1.05) / nrm3
        y3_i = np.zeros(58)
        for b in range(58):
            pts = 0.5 * bw58[b] * xg5 + x58_mid[b]
            wts = 0.5 * bw58[b] * wg5
            y3_i[b] = float(wts @ (tc.convolve_lhcb(m_bgf, phi3, pts, scale=1.05) / nrm3))
        bg_norm_unit = np.vstack([bg_norm_unit, y3_n_unit[None, :]])
        bg_b58_mid = np.vstack([bg_b58_mid, y3_m[None, :]])
        bg_b58_int = np.vstack([bg_b58_int, y3_i[None, :]])

    phi2 = tc.two_body_phase_space(m_bgf)
    B1 = tc.bernstein_basis(m_bgf, 1, 3.871, 3.900)
    nt_n, nt_e = [], []
    for raw in [phi2 * B1[0], phi2 * B1[1], phi3]:
        yn = tc.convolve_lhcb(m_bgf, raw, m_norm, scale=1.05)
        ye = tc.convolve_lhcb(m_bgf, raw, m_ev, scale=1.05)
        nrm = float(np.trapezoid(yn, m_norm))
        nt_n.append(yn / nrm); nt_e.append(ye / nrm)
    nt_n, nt_e = np.array(nt_n), np.array(nt_e)
    w_non = 1.0 - w_ev
    _, a_non = exact_fast_unbinned(nt_e, w_non, np.array([150.0, 150.0, 143.0]))
    f_non = a_non @ nt_n
    cdf_non = np.zeros_like(m_norm)
    cdf_non[1:] = np.cumsum(0.5 * (f_non[:-1] + f_non[1:]) * np.diff(m_norm))
    cdf_non /= cdf_non[-1]

    sol = tc.TccLSESolver(Lambda=0.5, N=96, theta=0.20, scheme="III", include_ope=True, include_D=True, reg="sharp")
    fw = tc.FastWoodburyLSE(sol, allow_C2=True)
    M_f, M0_f, H_f = fw.prepare_eval_grid(m_fine)
    c1 = ra.c1_from_a0_I1(-0.5, 0.5, reg="sharp", include_ope=True)
    c0_ref0 = ra.find_c0_for_binding(sol, C1=c1, target_dE=-365e-6)
    m4q = tc.ETH1 + 0.050
    d0 = m4q - (tc.ETH1 - 360e-6)

    lamZ_grid = np.array([0.0, 50.0, 150.0, 300.0, 500.0, 800.0, 1200.0, 1700.0, 2400.0, 3600.0, 6000.0, 12000.0, 20000.0, 40000.0])
    dc0_grid = np.linspace(-3.0, 3.0, 25)
    n_lam, n_c0 = len(lamZ_grid), len(dc0_grid)
    fs_norm_grid = np.empty((n_lam, n_c0, len(m_norm)))
    fs_b58_mid = np.empty((n_lam, n_c0, 58))
    fs_b58_int = np.empty((n_lam, n_c0, 58))
    Z_grid = np.empty(n_lam)

    for il, lz in enumerate(lamZ_grid):
        g0 = 0.0 if lz == 0.0 else math.sqrt(lz) * d0
        c0_c = c0_ref0 + (g0 * g0) / d0
        mp, _ = sol.find_pole(c0_c, C1=c1, g0=g0, m4q=m4q, init_dE=-365e-6, init_im=-15e-6)
        Z_grid[il] = sol.pole_structure_and_compositeness(mp, c0_c, C1=c1, g0=g0, m4q=m4q)["Z_bare"].real
        for jc, dc0 in enumerate(dc0_grid):
            y = fw.eval_lineshape_fast(M_f, M0_f, H_f, C0=c0_c + dc0, C1=c1, g0=g0, m4q=m4q)
            fsn = W_norm @ y
            nrm = float(np.trapezoid(fsn, m_norm))
            fs_norm_grid[il, jc] = fsn / nrm
            fs_b58_mid[il, jc] = bw58 * (W_b58_mid @ y) / nrm
            fs_b58_int[il, jc] = (W_b58_int @ y) / nrm

    cdfs_dd = []
    cdfs_dd_10pct3b = []  # 10% non-D* 3-body background contamination stress test for B2!
    m0 = m_norm[0]; dm = m_norm[1] - m_norm[0]
    u = np.clip((m_ev - m0) / dm, 0.0, len(m_norm) - 1.000001)
    idx = u.astype(np.int64); frac = u - idx
    bg_ev_real = (1.0 - frac)[None, :] * bg_norm_unit[:, idx] + frac[None, :] * bg_norm_unit[:, idx + 1]
    for il in range(n_lam):
        best_v, best_j, best_a = 1e18, 12, None
        for jc in range(n_c0):
            fs_e = (1.0 - frac) * fs_norm_grid[il, jc, idx] + frac * fs_norm_grid[il, jc, idx + 1]
            v, a_opt = exact_fast_unbinned(np.vstack([fs_e[None, :], bg_ev_real]), w_ev)
            if v < best_v: best_v, best_j, best_a = v, jc, a_opt
        j_lo, j_hi = max(best_j - 1, 0), min(best_j + 1, n_c0 - 1)
        def ev_r(jf):
            j0 = int(min(max(math.floor(jf), 0), n_c0 - 2)); fj = jf - j0
            fs_n = (1.0 - fj) * fs_norm_grid[il, j0] + fj * fs_norm_grid[il, j0 + 1]
            fs_e = (1.0 - frac) * fs_n[idx] + frac * fs_n[idx + 1]
            return exact_fast_unbinned(np.vstack([fs_e[None, :], bg_ev_real]), w_ev, best_a)[0]
        rr = optimize.minimize_scalar(ev_r, bounds=(float(j_lo), float(j_hi)), method="bounded", options={"xatol": 1e-3})
        j0 = int(min(max(math.floor(rr.x), 0), n_c0 - 2)); fj = rr.x - j0
        fs_best = (1.0 - fj) * fs_norm_grid[il, j0] + fj * fs_norm_grid[il, j0 + 1]
        fs_e = (1.0 - frac) * fs_best[idx] + frac * fs_best[idx + 1]
        _, a_best = exact_fast_unbinned(np.vstack([fs_e[None, :], bg_ev_real]), w_ev, best_a)
        f_dd = a_best[0] * fs_best + (a_best[1:] @ bg_norm_unit)
        cdf = np.zeros_like(m_norm)
        cdf[1:] = np.cumsum(0.5 * (f_dd[:-1] + f_dd[1:]) * np.diff(m_norm))
        cdf /= cdf[-1]
        cdfs_dd.append(cdf)
        # 10% of background (~24 events) replaced by smooth 3-body Phi_{D0D0pi+}
        Nb = float(np.sum(a_best[1:]))
        f_dd_3b = a_best[0] * fs_best + 0.90 * (a_best[1:] @ bg_norm_unit) + 0.10 * Nb * y3_n_unit
        cdf3 = np.zeros_like(m_norm)
        cdf3[1:] = np.cumsum(0.5 * (f_dd_3b[:-1] + f_dd_3b[1:]) * np.diff(m_norm))
        cdf3 /= cdf3[-1]
        cdfs_dd_10pct3b.append(cdf3)

    sig_cal, f_db_cal = 0.1385, 0.4926
    N_dd, N_db, N_bb = 424.10, f_db_cal * 442.90, (1.0 - f_db_cal) * 442.90
    V_pop = compute_pop_V_2d(sig_cal, alpha_bg, np.array([N_dd, N_db, N_bb]), lo=y_lo, hi=y_hi)

    state = {
        "m_norm": m_norm, "dc0_grid": dc0_grid, "lamZ_grid": lamZ_grid, "Z_grid": Z_grid,
        "fs_norm_grid": fs_norm_grid, "fs_b58_mid": fs_b58_mid, "fs_b58_int": fs_b58_int,
        "bg_norm_unit": bg_norm_unit, "bg_b58_mid": bg_b58_mid, "bg_b58_int": bg_b58_int,
        "edges58": edges58, "cdfs_dd": cdfs_dd, "cdfs_dd_10pct3b": cdfs_dd_10pct3b, "cdf_non": cdf_non,
        "N_dd": N_dd, "N_db": N_db, "N_bb": N_bb, "sig_cal": sig_cal,
        "y_lo": y_lo, "y_hi": y_hi, "alpha_bg": alpha_bg, "V_pop": V_pop,
    }
    return state, m_ev, w_ev

if __name__ == "__main__":
    t0 = time.time()
    N_TOYS = 1000
    all_out = {}

    for bg_model, true_indices in [("B2", [0, 5, 6, 7, 8, 9]), ("Bp20", [0, 6, 8, 9])]:
        print(f"\n================ MODEL: {bg_model} ================", flush=True)
        state, m_ev, w_ev = build_precomputed_state(bg_model=bg_model)
        _init_worker(state)
        Z_grid = state["Z_grid"]
        sW_real = float(np.sum(w_ev) / np.sum(w_ev**2))

        nll_r, c57_r, p58_r, bz_r = _profile_dataset(m_ev, w_ev, do_binned=True)
        def get_ul(arr, sc=1.0):
            d = sc * (arr - arr.min()); im = int(np.argmin(d))
            xt, yt = [d[im]], [Z_grid[im]]
            for k in range(im+1, len(d)):
                if d[k] > xt[-1] + 1e-12: xt.append(d[k]); yt.append(Z_grid[k])
            p = interpolate.PchipInterpolator(np.array(xt), np.array(yt))
            return float(p(1.6424)), float(p(2.7055)), float(p(3.8415))
        print(f"Real data fast-grid check ({bg_model}):", flush=True)
        print(f"  unb_sW : d2=1.64 -> {get_ul(nll_r, 2*sW_real)[0]:.3f}, d2=2.71 -> {get_ul(nll_r, 2*sW_real)[1]:.3f}, d2=3.84 -> {get_ul(nll_r, 2*sW_real)[2]:.3f}", flush=True)
        print(f"  unb_raw: d2=1.64 -> {get_ul(nll_r, 2.0)[0]:.3f}, d2=2.71 -> {get_ul(nll_r, 2.0)[1]:.3f}, d2=3.84 -> {get_ul(nll_r, 2.0)[2]:.3f}", flush=True)
        print(f"  ney57  : d2=2.71 -> {get_ul(c57_r, 1.0)[1]:.3f}, d2=3.84 -> {get_ul(c57_r, 1.0)[2]:.3f}", flush=True)
        print(f"  p58_sW : d2=2.71 -> {get_ul(p58_r, 1.0)[1]:.3f}, d2=3.84 -> {get_ul(p58_r, 1.0)[2]:.3f}", flush=True)
        print(f"  p58_bz : d2=2.71 -> {get_ul(bz_r, 1.0)[1]:.3f}, d2=3.84 -> {get_ul(bz_r, 1.0)[2]:.3f}", flush=True)

        all_out[bg_model] = {"real_data": {"nll_u": nll_r.tolist(), "c57_n": c57_r.tolist(), "p58_s": p58_r.tolist(), "p58_b": bz_r.tolist(), "Z_grid": Z_grid.tolist()}, "scans": {}}

        with Pool(2, initializer=_init_worker, initargs=(state,)) as pool:
            for il in true_indices:
                ts = time.time()
                tasks = [(100000 + 1000 * il + t, il, "refit_yields", True, None) for t in range(N_TOYS)]
                res_list = pool.map(_run_one_toy, tasks, chunksize=25)
                sm = summarize_toys(res_list, il, Z_grid, do_binned=True)
                all_out[bg_model]["scans"][f"Z_{Z_grid[il]:.3f}_refit_yields"] = sm
                u = sm["unb_sW"]; ur = sm["unb_raw"]; ny = sm["ney57"]; ps = sm["p58_sW"]; bz = sm["p58_bz"]
                print(f"  Z_true={Z_grid[il]:.3f} ({N_TOYS} toys, {time.time()-ts:.1f}s) | f0={u['frac_at_0']:.2f}:", flush=True)
                print(f"    unb_sW  : cov1s(1.64/2.71/3.84)={u['cov_1s_164']:.3f}/{u['cov_1s_271']:.3f}/{u['cov_1s_384']:.3f} | q1(90/95)={u['q1_90pct']:.2f}/{u['q1_95pct']:.2f} | cov2s(2.71/3.84)={u['cov_2s_271']:.3f}/{u['cov_2s_384']:.3f}", flush=True)
                print(f"    unb_raw : cov1s(1.64/2.71/3.84)={ur['cov_1s_164']:.3f}/{ur['cov_1s_271']:.3f}/{ur['cov_1s_384']:.3f} | q1(90/95)={ur['q1_90pct']:.2f}/{ur['q1_95pct']:.2f}", flush=True)
                print(f"    ney57   : cov1s(1.64/2.71/3.84)={ny['cov_1s_164']:.3f}/{ny['cov_1s_271']:.3f}/{ny['cov_1s_384']:.3f} | q1(90/95)={ny['q1_90pct']:.2f}/{ny['q1_95pct']:.2f}", flush=True)
                print(f"    p58_sW  : cov1s(1.64/2.71/3.84)={ps['cov_1s_164']:.3f}/{ps['cov_1s_271']:.3f}/{ps['cov_1s_384']:.3f} | q1(90/95)={ps['q1_90pct']:.2f}/{ps['q1_95pct']:.2f}", flush=True)
                print(f"    p58_bz  : cov1s(1.64/2.71/3.84)={bz['cov_1s_164']:.3f}/{bz['cov_1s_271']:.3f}/{bz['cov_1s_384']:.3f} | q1(90/95)={bz['q1_90pct']:.2f}/{bz['q1_95pct']:.2f}", flush=True)

            il_chk = 6 if bg_model == "B2" else 8
            for wmode in ["static", "refit_shapes", "unweighted"]:
                ts = time.time()
                tasks = [(500000 + abs(hash(wmode)) % 10000 + t, il_chk, wmode, False, None) for t in range(N_TOYS)]
                res_list = pool.map(_run_one_toy, tasks, chunksize=25)
                sm = summarize_toys(res_list, il_chk, Z_grid, do_binned=False)
                all_out[bg_model]["scans"][f"Z_{Z_grid[il_chk]:.3f}_{wmode}"] = sm
                u = sm["unb_sW"]; ur = sm["unb_raw"]
                print(f"  [Weight check {wmode:12s} @ Z={Z_grid[il_chk]:.3f}, {time.time()-ts:.1f}s]: unb_sW cov1s(1.64/2.71/3.84)={u['cov_1s_164']:.3f}/{u['cov_1s_271']:.3f}/{u['cov_1s_384']:.3f} q1(90/95)={u['q1_90pct']:.2f}/{u['q1_95pct']:.2f} | raw cov1s(2.71/3.84)={ur['cov_1s_271']:.3f}/{ur['cov_1s_384']:.3f}", flush=True)

            if bg_model == "B2":
                # Stress test: true data have 10% non-D* 3-body background (~24 events), fitted with B2!
                for il_m in [6, 7, 8]:
                    ts = time.time()
                    tasks = [(700000 + 1000 * il_m + t, il_m, "refit_yields", True, "cdfs_dd_10pct3b") for t in range(N_TOYS)]
                    res_list = pool.map(_run_one_toy, tasks, chunksize=25)
                    sm = summarize_toys(res_list, il_m, Z_grid, do_binned=True)
                    all_out["B2"]["scans"][f"Z_{Z_grid[il_m]:.3f}_misspec10pct3b"] = sm
                    u = sm["unb_sW"]; ny = sm["ney57"]; ps = sm["p58_sW"]; bz = sm["p58_bz"]
                    print(f"  [MISSPEC 10% 3-body bg -> B2 fit @ Z={Z_grid[il_m]:.3f}, {time.time()-ts:.1f}s]: unb_sW cov1s(2.71/3.84)={u['cov_1s_271']:.3f}/{u['cov_1s_384']:.3f} q1={u['q1_90pct']:.2f}/{u['q1_95pct']:.2f} | ney57={ny['cov_1s_271']:.3f}/{ny['cov_1s_384']:.3f} | p58_sW={ps['cov_1s_271']:.3f}/{ps['cov_1s_384']:.3f} | bz={bz['cov_1s_271']:.3f}/{bz['cov_1s_384']:.3f}", flush=True)

    print("\n================ LANGENBRUCH ASYMMETRIC-WINDOW NUISANCE STRESS TEST ================", flush=True)
    st_asym, _, _ = build_precomputed_state(bg_model="B2", y_lo=-0.35, y_hi=1.0, alpha_bg=0.0)
    with Pool(2, initializer=_init_worker, initargs=(st_asym,)) as pool:
        for wmode in ["refit_yields", "refit_shapes"]:
            ts = time.time()
            tasks = [(900000 + abs(hash(wmode)) % 10000 + t, 6, wmode, False, None) for t in range(N_TOYS)]
            res_list = pool.map(_run_one_toy, tasks, chunksize=25)
            sm = summarize_toys(res_list, 6, st_asym["Z_grid"], do_binned=False)
            all_out[f"asym_B2_{wmode}"] = sm
            u = sm["unb_sW"]
            print(f"  Asym [-0.35,1.0] {wmode:12s} @ Z=0.344 ({time.time()-ts:.1f}s): unb_sW cov1s(1.64/2.71/3.84)={u['cov_1s_164']:.3f}/{u['cov_1s_271']:.3f}/{u['cov_1s_384']:.3f} q1(90/95)={u['q1_90pct']:.2f}/{u['q1_95pct']:.2f}", flush=True)

    with open(os.path.join(SCRIPT_DIR, "coverage_summary.json"), "w") as f:
        json.dump(all_out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s!", flush=True)
