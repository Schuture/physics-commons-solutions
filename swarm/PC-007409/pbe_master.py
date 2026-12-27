"""Fast sparse master PBE analysis (Poisson MLE for B(A), K_coal(A1,A2), D(A); exact SI vs observed v(A);
Gillespie MC finite-L cross-check; scaling law diagnostics).
"""
import sys, os, glob, json
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.special import digamma
from scipy.stats import wasserstein_distance, gamma as gamma_dist
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from pbe_solver import build_frag_matrix, _fixed_pivot_weights, gillespie_mc
from sharp_interface import circle_peclet, circle_rc, GAMMA


class FastSmoluchowskiPBE:
    """Fast O(M^2) sparse-pivot Smoluchowski coagulation-fragmentation + dissolution-compensated drift."""
    def __init__(self, A_grid, K_coal, B_rate, F_mat, f_target, D_dis=None, G_rel=None):
        self.A = np.asarray(A_grid, dtype=np.float64)
        self.M = len(self.A)
        self.K = np.asarray(K_coal, dtype=np.float64)
        self.B = np.asarray(B_rate, dtype=np.float64)
        self.F = np.asarray(F_mat, dtype=np.float64)
        self.f_target = float(f_target)
        self.D_dis = np.zeros(self.M) if D_dis is None else np.asarray(D_dis, dtype=np.float64)
        self.G_rel = None if G_rel is None else np.asarray(G_rel, dtype=np.float64)
        self.dA_step = np.diff(self.A)

        # Precompute flat arrays for vectorized coalescence gain using np.bincount!
        iu, ju = np.triu_indices(self.M)
        wt = np.where(iu == ju, 0.5, 1.0) * self.K[iu, ju]
        x = self.A[iu] + self.A[ju]
        # Pivot index k0 where A[k0] <= x <= A[k0+1]
        k0 = np.clip(np.searchsorted(self.A, x) - 1, 0, self.M - 2)
        hi_mask = x >= self.A[-1]
        lo_mask = x <= self.A[0]
        w1 = (x - self.A[k0]) / (self.A[k0 + 1] - self.A[k0])
        w0 = 1.0 - w1
        # Boundary handling (exact mass conservation)
        w0 = np.where(lo_mask, x / self.A[0], np.where(hi_mask, 0.0, w0))
        w1 = np.where(lo_mask, 0.0, np.where(hi_mask, x / self.A[-1], w1))
        k0 = np.where(lo_mask, 0, k0)
        k1 = np.where(hi_mask, self.M - 1, k0 + 1)
        self.iu, self.ju = iu, ju
        self.wt = wt
        self.k0, self.k1 = k0, k1
        self.w0, self.w1 = w0, w1

    def rhs(self, n):
        pair = self.wt * n[self.iu] * n[self.ju]
        gain_c = (np.bincount(self.k0, weights=pair * self.w0, minlength=self.M)
                  + np.bincount(self.k1, weights=pair * self.w1, minlength=self.M))
        loss_c = n * (self.K @ n)
        bn = self.B * n
        gain_b = self.F @ bn
        dn = gain_c - loss_c + gain_b - bn
        if np.any(self.D_dis > 0):
            loss_d = self.D_dis * n
            dn -= loss_d
            J_evap = float(self.A @ loss_d)
            if J_evap > 0.0 and self.G_rel is not None:
                gw = self.G_rel * n
                denom = float(self.dA_step @ gw[:-1])
                if denom > 1e-30:
                    c_sat = J_evap / denom
                    flux = c_sat * gw[:-1]
                    dn[:-1] -= flux
                    dn[1:] += flux
        return dn

    def solve_steady(self, dt=2.0, max_steps=80000, tol=1e-11, n0=None):
        if n0 is None:
            n = np.exp(-self.A / self.A[self.M // 3])
        else:
            n = np.asarray(n0, dtype=np.float64).copy()
        n *= self.f_target / max(1e-30, float(self.A @ n))
        for step in range(1, max_steps + 1):
            k1 = self.rhs(n)
            neg = (k1 < 0) & (n > 1e-30)
            h = min(dt, 0.35 * float(np.min(n[neg] / (-k1[neg])))) if np.any(neg) else dt
            nm = np.maximum(0.0, n + 0.5 * h * k1)
            k2 = self.rhs(nm)
            nn = np.maximum(0.0, n + h * k2)
            rc = float(np.linalg.norm(nn - n) / max(1e-30, np.linalg.norm(n)))
            n = nn
            if step % 50 == 0 and rc < tol * max(1.0, h / dt):
                break
        f_end = float(self.A @ n)
        return n, {"steps": step, "rel_chg": rc, "mass_err": abs(f_end - self.f_target) / self.f_target}


def poisson_fit_B(all_A, split_par_A, dt_f):
    """Exact unbinned Poisson log-likelihood MLE for B(A) = b0 * A^p and threshold b0 * max(0, A-Ac)^p."""
    # Power law: log L = sum_splits (log b0 + p log A_s) - dt_f * b0 * sum_all A_i^p
    # Given p, exact MLE b0(p) = n_splits / (dt_f * sum_all A_i^p)!
    n_s = len(split_par_A)
    log_s = np.log(np.maximum(split_par_A, 1.0))
    log_a = np.log(np.maximum(all_A, 1.0))
    def nll_pow(p):
        p = float(p[0])
        if p <= 0.05 or p >= 6.0:
            return 1e30
        denom = dt_f * float(np.sum(np.exp(p * log_a)))
        b0 = n_s / denom
        return -(n_s * np.log(max(b0, 1e-300)) + p * float(np.sum(log_s)) - n_s)
    res_p = minimize(nll_pow, [2.0], method="Nelder-Mead")
    p_hat = float(res_p.x[0])
    b0_hat = float(n_s / (dt_f * np.sum(all_A ** p_hat)))
    ll_pow = -float(res_p.fun)

    # Smooth threshold B(A) = b0 * (max(0, A - Ac))^p (profile over Ac, p)
    def nll_thr(params):
        Ac, p = float(params[0]), float(params[1])
        if Ac < 0 or Ac >= float(np.min(split_par_A)) or p < 0.2 or p > 5.0:
            return 1e30
        ds = split_par_A - Ac
        da = np.maximum(0.0, all_A - Ac)
        denom = dt_f * float(np.sum(da ** p))
        if denom <= 0:
            return 1e30
        b0 = n_s / denom
        return -(n_s * np.log(max(b0, 1e-300)) + p * float(np.sum(np.log(ds))) - n_s)
    best_t = (ll_pow, b0_hat, 0.0, p_hat)
    for Ac0 in [50.0, 100.0, 200.0, 400.0, 600.0]:
        if Ac0 >= float(np.min(split_par_A)):
            continue
        rt = minimize(nll_thr, [Ac0, 1.5], method="Nelder-Mead")
        if -rt.fun > best_t[0]:
            Ac_h, p_h = float(rt.x[0]), float(rt.x[1])
            b0_h = float(n_s / (dt_f * np.sum(np.maximum(0.0, all_A - Ac_h) ** p_h)))
            best_t = (-float(rt.fun), b0_h, Ac_h, p_h)
    return {"pow": (b0_hat, p_hat, ll_pow), "thr": (best_t[1], best_t[2], best_t[3], best_t[0])}


def poisson_fit_D(all_A, dis_A, dt_f):
    """Exact unbinned Poisson MLE for D(A) = d0 * exp(-A / Ad)."""
    n_d = len(dis_A)
    if n_d < 5:
        return (0.0, 20.0)
    def nll(x):
        Ad = float(np.exp(x[0]))
        if Ad < 2.0 or Ad > 500.0:
            return 1e30
        denom = dt_f * float(np.sum(np.exp(-all_A / Ad)))
        d0 = n_d / denom
        return -(n_d * np.log(max(d0, 1e-300)) - float(np.sum(dis_A / Ad)) - n_d)
    r = minimize(nll, [np.log(20.0)], method="Nelder-Mead")
    Ad = float(np.exp(r.x[0]))
    d0 = float(n_d / (dt_f * np.sum(np.exp(-all_A / Ad))))
    return (d0, Ad)


def fit_v_obs(kept_A, kept_sp):
    """Fit power law v(d) = c_v * d^{-alpha_v} (comparing to SI alpha_v = 1.0)."""
    d = np.sqrt(kept_A)
    m = (kept_sp > 1e-4) & (d >= 8.0)
    slope, intercept = np.polyfit(np.log(d[m]), np.log(kept_sp[m]), 1)
    return float(np.exp(intercept)), float(-slope)


def ks_disc(samples, x_grid, w):
    cdf_g = np.cumsum(w)
    xs = np.sort(samples)
    cdf_s = np.arange(1, len(xs) + 1) / len(xs)
    return float(np.max(np.abs(cdf_s - np.interp(xs, x_grid, cdf_g, left=0.0, right=1.0))))


def analyze_file(npz_path, do_mc=False):
    d = np.load(npz_path)
    meta = json.load(open(npz_path.replace(".npz", ".json")))
    L, D22, Dt, f_area, dt_f = meta["L"], meta["D22"], meta["D_tilde"], meta["f_area"], meta["dt_frame"]
    th = -(Dt / D22) ** 2
    pe = circle_peclet(th)
    all_A, all_d = d["all_A"], d["all_d"]
    kept_A, kept_sp = d["kept_A"], d["kept_sp"]
    split_par_A, split_z = d["split_par_A"], d["split_z"]
    dis_A = d["dis_A"]
    d_edges = d["d_edges"]
    pair_frame_sum, merge_bin_cnt = d["pair_frame_sum"], d["merge_bin_cnt"]

    # Unbinned Poisson MLEs
    B_fits = poisson_fit_B(all_A, split_par_A, dt_f)
    b0_p, p_p, ll_p = B_fits["pow"]
    b0_t, Ac_t, p_t, ll_t = B_fits["thr"]
    d0_dis, Ad_dis = poisson_fit_D(all_A, dis_A, dt_f)
    cv_obs, av_obs = fit_v_obs(kept_A, kept_sp)
    cv_si = D22 * np.sqrt(np.pi) * pe

    # Symmetric Beta(a, a) MLE for daughter fraction
    zz = np.clip(split_z, 1e-4, 1.0 - 1e-4)
    zm = float(np.mean(np.log(zz * (1.0 - zz))))
    beta_a = float(brentq(lambda a: 2.0 * (digamma(a) - digamma(2.0 * a)) - zm, 0.2, 20.0)) if len(zz) >= 10 else 1.0

    # Pairwise kernel normalization (Poisson MLE on observed merges)
    dc = 0.5 * (d_edges[:-1] + d_edges[1:])
    dc[-1] = min(dc[-1], float(all_d.max()))
    sp_est = float(np.sqrt(max(0.05, 1.0 - meta["P_pol"] ** 2)))
    def mk_G(cv, av):
        v = cv / (np.maximum(dc, 5.0) ** av)
        vr = np.sqrt((v[:, None] - v[None, :]) ** 2 + (sp_est ** 2) * (v[:, None] ** 2 + v[None, :] ** 2))
        return (2.0 / np.sqrt(np.pi)) * (dc[:, None] + dc[None, :]) * vr
    G_const = np.ones((len(dc), len(dc)))
    G_si = mk_G(cv_si, 1.0)
    G_obs = mk_G(cv_obs, av_obs)
    def mle_c(Gm):
        num = float(np.sum(np.triu(merge_bin_cnt)))
        den = float(np.sum(np.triu(pair_frame_sum * dt_f * Gm / (L * L))))
        return num / den if den > 0 else 0.0
    c_const = mle_c(G_const)
    eta_si = mle_c(G_si)
    eta_obs = mle_c(G_obs)

    # Also test exact Poisson log-likelihood of merge counts across the 8x8 bins!
    def coal_ll(c_val, Gm):
        lam = np.triu(pair_frame_sum * dt_f * c_val * Gm / (L * L))
        cnt = np.triu(merge_bin_cnt)
        m = lam > 0
        return float(np.sum(cnt[m] * np.log(lam[m]) - lam[m]))
    ll_kc = coal_ll(c_const, G_const)
    ll_ksi = coal_ll(eta_si, G_si)
    ll_kobs = coal_ll(eta_obs, G_obs)

    # Build grid and solve PBE models
    d_max_g = max(120.0, 1.8 * float(all_d.max()))
    A_grid = np.geomspace(4.0, d_max_g ** 2, 120)
    d_g = np.sqrt(A_grid)
    F_unif = build_frag_matrix(A_grid, shape="uniform", min_A_split=8.0)
    F_beta = build_frag_matrix(A_grid, shape="beta", beta_a=beta_a, beta_b=beta_a, min_A_split=8.0)
    def mk_K_grid(eta, cv, av):
        v = cv / (d_g ** av)
        vr = np.sqrt((v[:, None] - v[None, :]) ** 2 + (sp_est ** 2) * (v[:, None] ** 2 + v[None, :] ** 2))
        return eta * (2.0 / np.sqrt(np.pi)) * (d_g[:, None] + d_g[None, :]) * vr

    K_const_g = c_const * np.ones((len(A_grid), len(A_grid)))
    K_si_g = mk_K_grid(eta_si, cv_si, 1.0)
    K_obs_g = mk_K_grid(eta_obs, cv_obs, av_obs)
    B_pow_g = b0_p * (A_grid ** p_p)
    B_thr_g = b0_t * (np.maximum(0.0, A_grid - Ac_t) ** p_t)
    D_g = d0_dis * np.exp(-A_grid / Ad_dis)
    b1_lin = float(len(split_par_A) / (dt_f * np.sum(all_A)))

    models = {
        "analytic_Rayleigh": FastSmoluchowskiPBE(A_grid, K_const_g, b1_lin * A_grid, F_unif, f_area),
        "constK_powB_betaF": FastSmoluchowskiPBE(A_grid, K_const_g, B_pow_g, F_beta, f_area),
        "constK_powB_disG":  FastSmoluchowskiPBE(A_grid, K_const_g, B_pow_g, F_beta, f_area, D_g, d_g),
        "ballSI_powB_betaF": FastSmoluchowskiPBE(A_grid, K_si_g, B_pow_g, F_beta, f_area),
        "ballSI_powB_disG":  FastSmoluchowskiPBE(A_grid, K_si_g, B_pow_g, F_beta, f_area, D_g, d_g),
        "ballObs_thrB_disG": FastSmoluchowskiPBE(A_grid, K_obs_g, B_thr_g, F_beta, f_area, D_g, d_g),
    }

    ga_a, _, ga_b = gamma_dist.fit(all_d, floc=0.0)
    print(f"\n=== {meta['label']} (D22={D22}, Dt={Dt}, th={th:.2f}, pbar={meta['phi_bar']}, L={L:.0f}, Ppol={meta['P_pol']:.3f}) ===")
    print(f"  v(d): obs={cv_obs:.3f}*d^-{av_obs:.2f} | SI={cv_si:.3f}*d^-1.00")
    print(f"  Coal MLE (ll): const={c_const:.3f} ({ll_kc:.1f}) | ballSI eta={eta_si:.3f} ({ll_ksi:.1f}) | ballObs eta={eta_obs:.3f} ({ll_kobs:.1f})")
    print(f"  Frag: Beta(a={beta_a:.2f}) | B_pow={b0_p:.2e}*A^{p_p:.2f} (ll={ll_p:.1f}) | B_thr={b0_t:.2e}*(A-{Ac_t:.0f})^{p_t:.2f} (ll={ll_t:.1f}) | D={d0_dis:.3f}*e^(-A/{Ad_dis:.1f})")
    print(f"  PDE: N={meta['N_mean']:5.1f}  <d>={meta['d_mean']:5.2f}±{meta['d_std']:5.2f}  a={meta['gamma_alpha']:4.2f}  Gamma_MLE=({ga_a:.2f},{ga_b:.2f})")

    out = {"label": meta["label"], "meta": meta, "cv_si": cv_si, "cv_obs": cv_obs, "av_obs": av_obs,
           "sp_est": sp_est, "c_const": c_const, "eta_si": eta_si, "eta_obs": eta_obs,
           "coal_ll": {"const": ll_kc, "ballSI": ll_ksi, "ballObs": ll_kobs},
           "B_pow": [b0_p, p_p, ll_p], "B_thr": [b0_t, Ac_t, p_t, ll_t],
           "D_dis": [d0_dis, Ad_dis], "beta_a": beta_a, "gamma_mle": [float(ga_a), float(ga_b)],
           "d_grid": d_g.tolist(), "models": {}}
    for name, pbe in models.items():
        n_ss, info = pbe.solve_steady(dt=2.0, max_steps=80000, tol=1e-11)
        Nt = float(np.sum(n_ss))
        w = n_ss / max(1e-30, Nt)
        mu = float(np.sum(d_g * w))
        sd = float(np.sqrt(np.sum(((d_g - mu) ** 2) * w)))
        a_m = (mu / sd) ** 2 if sd > 0 else 0.0
        w1 = float(wasserstein_distance(all_d, d_g, v_weights=w))
        ks = ks_disc(all_d, d_g, w)
        print(f"  {name:18s}: N={Nt*L*L:5.1f}  <d>={mu:5.2f}±{sd:5.2f}  a={a_m:4.2f}  W1={w1:4.2f}  KS={ks:.3f}  merr={info['mass_err']:.1e}")
        out["models"][name] = {"N": Nt*L*L, "d_mean": mu, "d_std": sd, "alpha": a_m,
                               "W1": w1, "KS": ks, "mass_err": info["mass_err"], "w": w.tolist()}

    if do_mc:
        # Cross-check ballSI_powB_betaF with independent Gillespie finite-L MC
        def kf(a1, a2):
            d1, d2 = np.sqrt(a1), np.sqrt(a2)
            v1, v2 = cv_si / d1, cv_si / d2
            vr = np.sqrt((v1 - v2) ** 2 + (sp_est ** 2) * (v1 * v1 + v2 * v2))
            return eta_si * (2.0 / np.sqrt(np.pi)) * (d1 + d2) * vr
        mc_A = gillespie_mc(L * L, f_area, kf, lambda a: b0_p * (a ** p_p),
                            lambda rng, a: rng.beta(beta_a, beta_a),
                            T_burn=15000.0, T_meas=30000.0, sample_every=100.0, seed=0)
        mc_d = np.sqrt(mc_A)
        print(f"  MC[ballSI_powB_bF]: <d>={mc_d.mean():5.2f}±{mc_d.std():5.2f}  a={(mc_d.mean()/mc_d.std())**2:4.2f}  KS_vs_PDE={float(np.max(np.abs(np.interp(np.sort(all_d), np.sort(mc_d), np.linspace(0,1,len(mc_d))) - np.linspace(0,1,len(all_d))))):.3f}")
        out["mc_check"] = {"d_mean": float(mc_d.mean()), "d_std": float(mc_d.std()),
                           "alpha": float((mc_d.mean() / mc_d.std()) ** 2)}
    return out


if __name__ == "__main__":
    pat = sys.argv[1] if len(sys.argv) > 1 else "runs/ss_*.npz"
    do_mc = "--mc" in sys.argv
    res = {}
    for p in sorted(glob.glob(pat)):
        r = analyze_file(p, do_mc=do_mc)
        res[r["label"]] = r
    out_fn = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else "pbe_master.json"
    json.dump(res, open(out_fn, "w"), indent=2)
