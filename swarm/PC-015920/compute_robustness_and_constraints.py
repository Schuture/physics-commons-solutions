"""1. Extend MWC-squared exact EQ table to n=1..14 (showing Hill coeff n_H hitting hb ~4-5!).
2. Perturbation robustness (Zoller et al. Fig. 4 style: +/-10-fold log-normal noise + FIM spectrum)
   comparing 4-state EQ chain, 6-state EQ, 30-state (n=7) EQ vs Zoller 4-state NEQ cycle.
3. Numerical optimization of bounded-rate general reversible models (N=4, 6, 8, 10)
   with E=1000, 0<P_min<P_max<1, uniform kappa, b_i >= b_min (e.g. 6 min^-1), Delta_AC <= 0.1,
   to map the exact trade-off between (N, b_min, T_C flatness, Delta_AC).
"""
import numpy as np
from scipy.optimize import minimize
from test_eq_exact import analyze_model, build_4state_cycle, build_6state_eq
from test_chain_and_mp import build_4state_chain
from test_mwc_and_bounds import poly_binom_pow, build_exact_factorized_eq


def hill_coeff(x_vec, p_vec):
    idx = np.argmin(np.abs(p_vec - 0.5))
    if 0 < idx < len(p_vec) - 1:
        return float(4.0 * (p_vec[idx + 1] - p_vec[idx - 1]) / (np.log(x_vec[idx + 1]) - np.log(x_vec[idx - 1])))
    return np.nan


def mwc_sq_extended_table():
    print("=== 1. MWC-SQUARED EXACT EQ MODELS (const_kappa: uniform binding rate, varying b_site; E=1000, tau=1.37) ===")
    print(f"{'n':>2} {'N':>3} {'M=2n':>4} {'alpha':>7} {'b_min':>6} {'1/b_min(s)':>10} {'dG_site(kT)':>11} {'nH':>6} {'Delta_AC':>9} {'dwell_ON':>9}")
    E = 1e3
    tau = 1.37
    for n in [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14]:
        alpha = E ** (2.0 / n)
        zt_off = poly_binom_pow(n, 1.0)
        zt_on = (1.0 / E) * poly_binom_pow(n, alpha)
        _, info_raw = build_exact_factorized_eq(zt_off, zt_on, tau=tau, b_target=60.0, rate_mode="const_kappa")
        b_scale = 60.0 / info_raw["b_site_max"]
        builder, info = build_exact_factorized_eq(zt_off, zt_on, tau=tau, b_target=60.0 * b_scale, rate_mode="const_kappa")
        # Evaluate on grid covering P_ON in [1.1e-3, 0.9989]
        grid = info["ct_mid"] * np.logspace(-4.5, 4.5, 90)
        # Skip spectral eval for huge N>26? No, 30x30 to 58x58 eigh takes ms!
        rows = [analyze_model(*builder(x)) for x in grid]
        Pon = np.array([r["P_on"] for r in rows])
        Tc = np.array([r["T_C"] for r in rows])
        dAC = max(r["delta_AC"] for r in rows)
        dOn = max(r["dwell_on_dev"] for r in rows)
        nH = hill_coeff(grid, Pon)
        # Verify T_C exactness
        assert abs(Tc.max() / Tc.min() - 1.0) < 1e-6, f"n={n}: Tc ratio={Tc.max()/Tc.min()}"
        print(f"{n:2d} {info['N']:3d} {2*n:4d} {alpha:7.2f} {info['b_site_min']:6.2f} {60.0/info['b_site_min']:10.2f} "
              f"{np.log(info['r_site_ratio']):11.2f} {nH:6.3f} {dAC:9.2e} {dOn:9.2e}")

    print("\n--- Also check: MWC-sq with DIFFERENT steepness (P_max = E/(E+1), larger alpha? No, fixed E=1000 => n_H -> log(E)/something? Wait: check MWC limit n->inf!) ---")
    # Exact analytical limit of n_H as n -> inf for MWC with P_min=1/(E+1), P_max=E/(E+1):
    # (1+alpha*c)^n / (1+c)^n with alpha = E^(2/n): set c = y/n? Wait at P_ON=0.5, (1+alpha*c)/(1+c) = E^(1/n)
    # Since c_mid = (E^(1/n)-1)/(alpha - E^(1/n)) -> 1/(2*log E / n) -> let c = 1/sqrt(alpha) = E^(-1/n)!
    # At c = E^(-1/n): d/d(log c) log[(1+alpha c)^n / (1+c)^n] = n * [alpha c/(1+alpha c) - c/(1+c)]
    # = n * (E^(1/n) - E^(-1/n)) / (2 + E^(1/n) + E^(-1/n)) -> n * (2 ln E / n) / 4 = (1/2) ln E = 3.454!
    print(f"  Analytic MWC limit as n->inf (E=1000): n_H -> 0.5 * ln(E) = {0.5*np.log(E):.4f}!")
    print("  To get n_H > 3.454 at E=1000, use e.g. zt_off = 1 + c^k, zt_on = E^-1 + E*c^k (Hill-type, or cooperative MWC with L != 1/E)!")
    # Check Hill-type zt_off = (1 + (c/K)^m)^1 with E=1000 -> n_H = m!
    for m in [4, 5, 6]:
        # zt_off = 1 + c^m (with intermediate tiny? No, use exact positive MWC with basal leak eps:
        # P_ON = (E^-1 + (1-E^-1) * c^m / (1 + c^m)) -> zt_off = 1 + c^m, zt_on = E^-1 + c^m (here P_max=1)
        # Or zt_off = 1 + c^m, zt_on = E^-1 + E*c^m => exact n_H = m!
        zt_off = np.zeros(m + 1); zt_off[0] = 1.0; zt_off[m] = 1.0
        zt_on = np.zeros(m + 1); zt_on[0] = 1.0 / E; zt_on[m] = E
        # With small intermediate binomial floor eps=0.05 to keep connected sequential states with finite cooperativity!
        for eps in [0.05]:
            from math import comb
            zo = zt_off.copy(); zn = zt_on.copy()
            for k in range(1, m):
                zo[k] = eps * comb(m, k)
                zn[k] = eps * comb(m, k) * (E ** (2.0 * k / m - 1.0))
            _, info_r = build_exact_factorized_eq(zo, zn, tau=tau, b_target=60.0, rate_mode="const_b")
            builder, info = build_exact_factorized_eq(zo, zn, tau=tau, b_target=60.0, rate_mode="const_b")
            grid = info["ct_mid"] * np.logspace(-2.5, 2.5, 70)
            rows = [analyze_model(*builder(x)) for x in grid]
            Pon = np.array([r["P_on"] for r in rows])
            Tc = np.array([r["T_C"] for r in rows])
            nH = hill_coeff(grid, Pon)
            print(f"  Hill-like exact EQ (m={m}, eps={eps}, N={info['N']}): nH={nH:.3f}, P=[{Pon.min():.2e},{Pon.max():.5f}], "
                  f"T_C ratio={Tc.max()/Tc.min():.6f}, r_max/min={info['r_site_ratio']:.1f}, Delta_AC={max(r['delta_AC'] for r in rows):.2e}")


def robustness_comparison():
    print("\n=== 2. PERTURBATION ROBUSTNESS (+/-10x LOG-NORMAL, sigma_ln = ln(10), Zoller Fig. 4 style) ===")
    rng = np.random.default_rng(42)
    n_samp = 200
    sig = np.log(10.0) / 2.0  # check both sig = ln(10)/2 (~95% within 10x) and report exact sig!

    def eval_pert(name, param_names, base_params, make_builder, x_grid):
        # Reference curve (T_C and f at matched P_ON grid)
        ref_b = make_builder(base_params)
        ref_rows = [analyze_model(*ref_b(x)) for x in x_grid]
        ref_P = np.array([r["P_on"] for r in ref_rows])
        ref_Tc = np.array([r["T_C"] for r in ref_rows])
        # Interpolate onto uniform P_ON in [0.05, 0.95] (avoid boundary saturation artifacts)
        p_eval = np.linspace(0.05, 0.95, 25)
        log_tc_ref = np.interp(p_eval, ref_P, np.log(ref_Tc))
        log_x_ref = np.interp(p_eval, ref_P, np.log(x_grid))

        print(f"\n  Model: {name} (sigma_ln = {sig:.3f}, {n_samp} samples/param)")
        for idx, pn in enumerate(param_names):
            tc_rms = []
            ind_rms = []
            for _ in range(n_samp):
                pp = base_params.copy()
                pp[idx] *= np.exp(rng.normal(0.0, sig))
                try:
                    b_p = make_builder(pp)
                    rs = [analyze_model(*b_p(x)) for x in x_grid]
                    P = np.array([r["P_on"] for r in rs])
                    Tc = np.array([r["T_C"] for r in rs])
                    # restrict to overlapping P_ON range
                    lo = max(0.05, P.min()); hi = min(0.95, P.max())
                    if hi - lo < 0.2:
                        continue
                    mask = (p_eval >= lo) & (p_eval <= hi)
                    if mask.sum() < 3:
                        continue
                    ltc = np.interp(p_eval[mask], P, np.log(Tc))
                    lx = np.interp(p_eval[mask], P, np.log(x_grid))
                    tc_rms.append(np.sqrt(np.mean((ltc - log_tc_ref[mask]) ** 2)))
                    ind_rms.append(np.sqrt(np.mean((lx - log_x_ref[mask]) ** 2)))
                except Exception:
                    continue
            print(f"    perturb {pn:10s}: <rms d ln T_C> = {np.mean(tc_rms):.4f}, <rms d ln f> = {np.mean(ind_rms):.4f}")

    # (a) Zoller 4-state NEQ best-fit
    def make_zoller(p):
        b, q, r, a1, b1, a2, b2 = p
        def builder(f):
            Q = np.zeros((4, 4))
            Q[0, 1] = f; Q[1, 0] = b
            Q[2, 3] = a2 * f; Q[3, 2] = b / b2
            Q[0, 2] = q; Q[2, 0] = r
            Q[1, 3] = a1 * q; Q[3, 1] = r / b1
            np.fill_diagonal(Q, -Q.sum(axis=1))
            return Q, np.array([False, False, True, True])
        return builder

    E, r0, eta0, g0, n0 = 1e3, 1.04, 0.48, -6.32, -1.69
    q0 = r0 / E
    a10 = E ** (2 * eta0); b10 = E ** (2 * (1 - eta0))
    a20 = a10 * np.exp(g0 + n0); b20 = b10 * np.exp(g0 - n0)
    eval_pert("Zoller 4-state NEQ cycle",
              ["b", "q", "r", "alpha1", "beta1", "alpha2", "beta2"],
              np.array([60.0, q0, r0, a10, b10, a20, b20]),
              make_zoller, np.logspace(-4, 5, 50))

    # (b) 4-state EQ linear chain (OFF_0 <-> OFF_1 <-> ON_1 <-> ON_2)
    def make_chain(p):
        b1, b2, kf, kb, k2 = p  # k2 scales binding rate on ON_1->ON_2 relative to OFF_0->OFF_1
        def builder(f):
            Q = np.zeros((4, 4))
            Q[0, 1] = f; Q[1, 0] = b1
            Q[1, 2] = kf; Q[2, 1] = kb
            Q[2, 3] = k2 * f; Q[3, 2] = b2
            np.fill_diagonal(Q, -Q.sum(axis=1))
            return Q, np.array([False, False, True, True])
        return builder

    kp = 1.0 / 1.37
    eval_pert("4-state EQ linear chain (indiv rates)",
              ["b1", "b2", "k_f", "k_b", "kappa2"],
              np.array([60.0, 60.0, kp, kp, 1.0]),
              make_chain, 60.0 * np.logspace(-3, 3, 50))

    # Also perturb global b (b1=b2=b)
    eval_pert("4-state EQ linear chain (global b)",
              ["b_global", "k_f", "k_b"],
              np.array([60.0, kp, kp]),
              lambda p: make_chain([p[0], p[0], p[1], p[2], 1.0]),
              60.0 * np.logspace(-3, 3, 50))

    # (c) 4-state EQ linear chain with 2x2 independent parameters? Already covered!
    # Also compute FIM largest eigenvalue for Zoller NEQ, Zoller EQ, and 4-state EQ chain
    print("\n  --- Fisher Information Matrix (log-space sensitivity of log T_C across P_ON in [0.02, 0.98]) ---")
    p_eval = np.linspace(0.02, 0.98, 25)
    def fim_spec(name, base_p, make_b, x_grid):
        eps = 1e-4
        def log_tc_vec(pp):
            bp = make_b(pp)
            rs = [analyze_model(*bp(x)) for x in x_grid]
            P = np.array([r["P_on"] for r in rs])
            Tc = np.array([r["T_C"] for r in rs])
            return np.interp(p_eval, P, np.log(Tc))
        J = np.zeros((len(p_eval), len(base_p)))
        for j in range(len(base_p)):
            pp = base_p.copy(); pp[j] *= np.exp(eps)
            pm = base_p.copy(); pm[j] *= np.exp(-eps)
            J[:, j] = (log_tc_vec(pp) - log_tc_vec(pm)) / (2.0 * eps)
        F = (J.T @ J) / len(p_eval)
        ev = np.sort(np.linalg.eigvalsh(F))[::-1]
        print(f"    {name:30s}: lambda_max={ev[0]:.4f}, eigvals={np.round(ev, 4)}")

    fim_spec("Zoller 4-state NEQ best-fit", np.array([60.0, q0, r0, a10, b10, a20, b20]), make_zoller, np.logspace(-4, 5, 60))
    # Zoller EQ (gamma=0, eta=0.5, nu=0)
    fim_spec("Zoller 4-state EQ (gamma=0)", np.array([60.0, q0, r0, 1e3, 1e3, 1e3, 1e3]), make_zoller, np.logspace(-4, 5, 60))
    fim_spec("4-state EQ chain (b1,b2,kf,kb,k2)", np.array([60.0, 60.0, kp, kp, 1.0]), make_chain, 60.0 * np.logspace(-3, 3, 60))


def bounded_rate_eq_optimization():
    """Test how flat T_C can get for a general 2(M+1)-state reversible ladder model
    with M binding sites, UNIFORM per-site binding rate kappa, b_i in [b_min, 60],
    0 < P_min < P_max < 1, E = P_max/P_min = 1000, and Delta_AC <= 0.1!
    Parametrize by OFF weights w_off[m], ON weights w_on[m], promoter conductances g[m] > 0.
    Constraint: per-site affinity ratio r_m = (w[m+1]/w[m]) / ((M-m)/(m+1)) satisfies
                b_min / 60 <= r_m / r_ref <= 1  (i.e. r_max / r_min <= 60 / b_min = Omega_max!).
    """
    print("\n=== 3. BOUNDED-RATE OPTIMIZATION: GENERAL 2(M+1)-STATE REVERSIBLE LADDER (E=1000, uniform kappa, b in [b_min, 60]) ===")
    E = 1e3
    tau = 1.37
    # Fast-TF T_C(c) flatness = min(T_C) / max(T_C), and exact finite-b Delta_AC check at optimum!
    c_grid = np.logspace(-4, 4, 80)

    def optimize_M(M, omega_max, n_restarts=10, seed=0):
        rng = np.random.default_rng(seed)
        # Variables:
        #   du_off[0..M-1] in [0, ln(omega_max)] (increments of log r_off, shifted by global log c_0)
        #   du_on[0..M-1]  in [0, ln(omega_max)]
        #   lg[0..M]       free in [-15, 15] (log conductances g_m)
        # Enforce P_min = 1/(E+1) => w_on[0]/w_off[0] = 1/E; fix w_off[0] = 1, w_on[0] = 1/E.
        # Enforce P_max = E/(E+1) => w_on[M]/w_off[M] = E => sum(du_on) - sum(du_off) = 2 ln(E)!
        from math import comb
        bino = np.array([comb(M, m) for m in range(M + 1)], dtype=float)
        log_om = np.log(omega_max)
        if M * log_om < 2.0 * np.log(E) - 1e-12:
            return None  # mathematically impossible by Theorem (Omega^M >= E^2)!

        def decode(theta):
            uo = theta[:M]
            un = theta[M:2*M]
            lg = theta[2*M:]
            # log w_off[m] = log comb(M,m) + sum_{k<m} uo[k]
            lwo = np.log(bino) + np.concatenate([[0.0], np.cumsum(uo)])
            lwn = -np.log(E) + np.log(bino) + np.concatenate([[0.0], np.cumsum(un)])
            return lwo, lwn, lg

        def eval_flat(theta, return_full=False):
            lwo, lwn, lg = decode(theta)
            # Soft penalty on P_max constraint: (lwn[-1] - lwo[-1] - ln E)^2
            pen = 50.0 * (lwn[-1] - lwo[-1] - np.log(E)) ** 2
            # Compute log Z_off(c), log Z_on(c), log G(c) on dense log-c grid spanning all transitions
            lc_grid = np.linspace(-log_om - 3.0, 3.0, 100)
            m_idx = np.arange(M + 1, dtype=float)
            # shape (nc, M+1)
            A_off = lwo[None, :] + lc_grid[:, None] * m_idx[None, :]
            A_on = lwn[None, :] + lc_grid[:, None] * m_idx[None, :]
            A_g = lg[None, :] + lc_grid[:, None] * m_idx[None, :]
            def lse(A):
                mx = np.max(A, axis=1, keepdims=True)
                return (mx[:, 0] + np.log(np.sum(np.exp(A - mx), axis=1)))
            lZo = lse(A_off); lZn = lse(A_on); lG = lse(A_g)
            # log(1/T_C) = lG + log(Zo + Zn) - lZo - lZn
            lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
            lTc = lZo + lZn - lG - lZ
            spread = float(np.max(lTc) - np.min(lTc))
            # Center mean log Tc at log(tau)
            if return_full:
                return np.exp(lTc), np.exp(lZn - lZ), lwo, lwn, lg
            return spread + pen

        bounds = [(0.0, log_om)] * (2 * M) + [(-20.0, 20.0)] * (M + 1)
        best_val = np.inf
        best_th = None
        for r in range(n_restarts):
            uo0 = rng.uniform(0.0, 0.2 * log_om, M)
            # make sum(un0) - sum(uo0) ~ 2 ln E
            target = (2.0 * np.log(E) + uo0.sum()) / M
            un0 = np.clip(target + rng.normal(0, 0.1, M), 0.0, log_om)
            lg0 = np.linspace(-np.log(E), np.log(E), M + 1) + rng.normal(0, 0.5, M + 1)
            th0 = np.concatenate([uo0, un0, lg0])
            res = minimize(eval_flat, th0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 400})
            if res.fun < best_val:
                best_val = res.fun
                best_th = res.x

        Tc_v, Pon_v, lwo, lwn, lg = eval_flat(best_th, return_full=True)
        # Shift lg so median Tc = tau
        shift = np.log(np.median(Tc_v) / tau)
        lg_s = lg + shift
        # Check exact finite-b model with const_kappa (b_max = 60, b_min = 60/omega_max)!
        N = 2 * (M + 1)
        on_mask = np.zeros(N, dtype=bool); on_mask[M + 1:] = True
        wo = np.exp(lwo); wn = np.exp(lwn); g = np.exp(lg_s)
        # r_m = exp(u_m) in [1, omega_max]; set b_site = 60 / r_m in [60/omega_max, 60], kappa_site = 60!
        uo = best_th[:M]; un = best_th[M:2*M]
        dAC_max = 0.0
        Tc_exact = []
        # Find c_mid
        lc_test = np.linspace(-log_om - 2.0, 2.0, 50)
        for lc in lc_test:
            c = np.exp(lc)
            Q = np.zeros((N, N))
            for m in range(M + 1):
                Q[m, M + 1 + m] = g[m] / wo[m]
                Q[M + 1 + m, m] = g[m] / wn[m]
            for m in range(M):
                Q[m, m + 1] = (M - m) * 60.0 * c
                Q[m + 1, m] = (m + 1) * 60.0 * np.exp(-uo[m])
                Q[M + 1 + m, M + 2 + m] = (M - m) * 60.0 * c
                Q[M + 2 + m, M + 1 + m] = (m + 1) * 60.0 * np.exp(-un[m])
            np.fill_diagonal(Q, -Q.sum(axis=1))
            # skip if extreme underflow
            try:
                res_m = analyze_model(Q, on_mask)
                dAC_max = max(dAC_max, res_m["delta_AC"])
                Tc_exact.append(res_m["T_C"])
            except Exception:
                pass
        flat = float(np.min(Tc_v) / np.max(Tc_v))
        E_actual = float(np.exp(lwn[-1] - lwo[-1]))
        return dict(M=M, N=N, omega_max=omega_max, b_min=60.0/omega_max,
                    flat_fast=flat, max_over_min=1.0/flat,
                    Delta_AC=dAC_max, E_ratio=E_actual,
                    prom_max=float(max(np.max(g / wo), np.max(g / wn))))

    for omega_max in [10.0, 20.0, 100.0]:
        print(f"\n  --- Omega_max = {omega_max:.1f} (b_min = {60/omega_max:.2f} min^-1, max residence = {omega_max:.1f} s) ---")
        for M in [2, 3, 4, 5, 6, 7, 8, 10]:
            res = optimize_M(M, omega_max, n_restarts=8, seed=100 + M)
            if res is None:
                print(f"    M={M:2d} (N={2*M+2:2d}): IMPOSSIBLE (Omega^M = {omega_max**M:.1f} < E^2 = 1e6)")
            else:
                print(f"    M={M:2d} (N={res['N']:2d}): flatness={res['flat_fast']:.4f} (max/min={res['max_over_min']:.2f}), "
                      f"Delta_AC={res['Delta_AC']:.3e}, E_end={res['E_ratio']:.1f}, prom_max={res['prom_max']:.2f}")


if __name__ == "__main__":
    mwc_sq_extended_table()
    robustness_comparison()
    bounded_rate_eq_optimization()
