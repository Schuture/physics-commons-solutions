#!/usr/bin/env python3
"""
Exact causal passive lossless 1-channel S-matrix delay-bandwidth bounds,
N-resonance scaling laws, staggered/bandpass gains under |t|^2 >= T_min,
and transmission-phase availability at fixed delay.

Convention: time dependence exp(-i*omega*t), t(omega) = |t| exp(i*phi),
group delay tau(omega) = dphi/domega.
Passivity + causality => poles p_j = w_j - i*g_j in lower half-plane (g_j > 0).
"""
import json
import numpy as np
from scipy.optimize import minimize

T_MIN = 0.80
RHO = 0.10
DELTA_0 = 2.0 * np.arcsin(np.sqrt(1.0 - T_MIN))  # max |psi+ - psi- - 2*pi*m|


def uniform_slab_benchmark(n, h_over_lam0_list=(0.5, 0.8, 0.95)):
    """Exact uniform dielectric slab single Fabry-Perot peak DBP."""
    c1 = 0.5 * (n**2 + 1.0)
    c2 = ((n**2 + 1.0) / (2.0 * n))**2
    ds = np.linspace(0.0, np.pi / 2.0, 500000)
    T = 1.0 / (np.cos(ds)**2 + c2 * np.sin(ds)**2)
    tau = c1 * T  # total delay in units of h/c
    # exact integral average of tau on [0, d]:
    # int_0^d c1/(cos^2 x + c2 sin^2 x) dx = c1/sqrt(c2) * atan(sqrt(c2) * tan(d)) = n * atan((n^2+1)/(2n) * tan(d))
    # (note: phase_slab = atan((n^2+1)/(2n)*tan(d)), so tau_av = phase_slab * n / d!)
    with np.errstate(divide='ignore', invalid='ignore'):
        phi_s = np.arctan(((n**2 + 1.0) / (2.0 * n)) * np.tan(ds))
        tav = np.where(ds > 0, n * phi_s / ds, c1)
    ok = (T >= T_MIN) & (tau[0] <= (1.0 + RHO) * tav) & (tau >= (1.0 - RHO) * tav)
    idx = np.where(ok)[0][-1]
    dmax = float(ds[idx])
    tav0 = float(tav[idx])
    dbp_ex = (tav0 - 1.0) * (2.0 * dmax / n)
    # Also check shifted band center (does not help since tau is unimodal symmetric)
    # Also check broadband low-frequency limit (no resonance, delta in [0, dmax]): half of dbp_ex
    # Also check optimal excess-only ripple (if h/c ignored)
    out = {
        "n": n,
        "T_min_at_edge": float(T[idx]),
        "T_slab_min_global": float((2.0 * n / (n**2 + 1.0))**2),
        "tau_max_over_tav": float(tau[0] / tav0),
        "tau_min_over_tav": float(tau[idx] / tav0),
        "delta_half_rad": dmax,
        "tau_av_over_h_over_c": tav0,
        "dbp_excess_rad": float(dbp_ex),
        "dbp_excess_lf_rad": float(0.5 * dbp_ex),
        "refs": {}
    }
    for hl in h_over_lam0_list:
        out["refs"][str(hl)] = {
            "tucker": float(2.0 * np.pi * hl * (n - 1.0)),
            "miller": float((np.pi / np.sqrt(3.0)) * hl * (n**2 - 1.0)),
            "dw_over_w0_at_FP": float(2.0 * dmax / (2.0 * np.pi * n * hl)),
        }
    return out


def solve_allpass_epigraph(N, rho=RHO, restarts=12, ngrid=601, seed=0, symmetric=True):
    """
    Maximize DBP = sum_j 2*(atan((1-w_j)/g_j) + atan((1+w_j)/g_j)) on u in [-1, 1]
    subject to (1-rho)*tav <= tau(u) <= (1+rho)*tav for all u in [-1, 1],
    using exact analytical gradients and SLSQP epigraph formulation:
      variable z = [w, log_g, s] where s is a slack variable? Better: enforce
      tau(u) - (1+rho)*tav <= 0 and (1-rho)*tav - tau(u) <= 0 on a dense grid,
      with refinement on 4001 points.
    """
    rng = np.random.default_rng(seed)
    u = np.linspace(-1.0, 1.0, ngrid) if not symmetric else np.linspace(0.0, 1.0, ngrid)
    ufine = np.linspace(-1.0, 1.0, 8001)

    m = N // 2
    odd = (N % 2 == 1)

    def unpack(x):
        if symmetric:
            if odd:
                g0 = np.exp(x[0])
                ws = x[1:1 + m]
                gs = np.exp(x[1 + m:1 + 2 * m])
                w = np.concatenate([-ws[::-1], [0.0], ws])
                g = np.concatenate([gs[::-1], [g0], gs])
            else:
                ws = x[:m]
                gs = np.exp(x[m:2 * m])
                w = np.concatenate([-ws[::-1], ws])
                g = np.concatenate([gs[::-1], gs])
        else:
            w = x[:N]
            g = np.exp(x[N:2 * N])
        return w, g

    def dbp_and_grad(x):
        w, g = unpack(x)
        a = 1.0 - w
        b = 1.0 + w
        dbp = np.sum(2.0 * (np.arctan(a / g) + np.arctan(b / g)))
        # d(dbp)/dw_j = 2*(-g/(a^2+g^2) + g/(b^2+g^2))
        dd_dw = 2.0 * (g / (b**2 + g**2) - g / (a**2 + g**2))
        # d(dbp)/d(log g_j) = g * 2*(-a/(a^2+g^2) - b/(b^2+g^2))
        dd_dlg = -2.0 * g * (a / (a**2 + g**2) + b / (b**2 + g**2))
        if symmetric:
            if odd:
                grad = np.empty(1 + 2 * m)
                grad[0] = dd_dlg[m]
                grad[1:1 + m] = dd_dw[m + 1:] - dd_dw[:m][::-1]
                grad[1 + m:] = dd_dlg[m + 1:] + dd_dlg[:m][::-1]
            else:
                grad = np.empty(2 * m)
                grad[:m] = dd_dw[m:] - dd_dw[:m][::-1]
                grad[m:] = dd_dlg[m:] + dd_dlg[:m][::-1]
        else:
            grad = np.concatenate([dd_dw, dd_dlg])
        return dbp, grad

    def tau_and_jac(x, pts):
        w, g = unpack(x)
        diff = pts[:, None] - w[None, :]
        denom = diff**2 + g[None, :]**2
        tau = np.sum(2.0 * g[None, :] / denom, axis=1)
        # d(tau)/dw_j = 4*g*diff / denom^2
        dt_dw = 4.0 * g[None, :] * diff / (denom**2)
        # d(tau)/d(log g_j) = g * 2*(diff^2 - g^2) / denom^2
        dt_dlg = 2.0 * g[None, :] * (diff**2 - g[None, :]**2) / (denom**2)
        if symmetric:
            if odd:
                J = np.empty((len(pts), 1 + 2 * m))
                J[:, 0] = dt_dlg[:, m]
                J[:, 1:1 + m] = dt_dw[:, m + 1:] - dt_dw[:, :m][:, ::-1]
                J[:, 1 + m:] = dt_dlg[:, m + 1:] + dt_dlg[:, :m][:, ::-1]
            else:
                J = np.empty((len(pts), 2 * m))
                J[:, :m] = dt_dw[:, m:] - dt_dw[:, :m][:, ::-1]
                J[:, m:] = dt_dlg[:, m:] + dt_dlg[:, :m][:, ::-1]
        else:
            J = np.hstack([dt_dw, dt_dlg])
        return tau, J

    # Exact smooth Chebyshev-like initial guesses (spacing denser near edges)
    def make_init(r):
        if symmetric:
            if r == 0:
                # uniform
                ws0 = (np.arange(1, m + 1) - (0.5 if not odd else 0.0)) * (2.0 / N)
                gs0 = np.full(m, 1.5 / N)
                g0_i = 1.5 / N
            elif r == 1:
                # Chebyshev-clustered toward edges (good for flat group delay!)
                k = np.arange(1, N + 1)
                all_w = np.sort(np.cos((2 * k - 1) * np.pi / (2 * N)) * 1.05)
                ws0 = all_w[m + (1 if odd else 0):]
                gs0 = (2.0 / N) * (0.4 + 0.8 * (1.0 - np.minimum(ws0, 1.0)**2))
                g0_i = 2.0 / N
            elif r == 2:
                # uniform + slightly narrower edge pole
                ws0 = np.linspace(1.0 / N if not odd else 2.0 / N, 0.99, m)
                gs0 = 1.8 / N * (1.0 - 0.35 * ws0**2)
                g0_i = 1.8 / N
            elif r == 3:
                ws0 = np.linspace(1.0 / N if not odd else 2.0 / N, 1.03, m)
                gs0 = 1.2 / N * np.ones(m)
                g0_i = 1.2 / N
            else:
                ws0 = np.sort(rng.uniform(0.05, 1.15, m)) if m > 0 else np.array([])
                gs0 = np.exp(rng.uniform(np.log(0.25 / N), np.log(4.5 / N), m))
                g0_i = float(np.exp(rng.uniform(np.log(0.4 / N), np.log(4.5 / N))))
            if odd:
                x0 = np.concatenate([[np.log(g0_i)], ws0, np.log(gs0)])
                lb = np.concatenate([[np.log(1e-3)], np.zeros(m), np.full(m, np.log(1e-3))])
                ub = np.concatenate([[np.log(10.0)], np.full(m, 3.0), np.full(m, np.log(10.0))])
            else:
                x0 = np.concatenate([ws0, np.log(gs0)])
                lb = np.concatenate([np.zeros(m), np.full(m, np.log(1e-3))])
                ub = np.concatenate([np.full(m, 3.0), np.full(m, np.log(10.0))])
        else:
            ws0 = np.linspace(-0.95, 0.95, N) + rng.uniform(-0.1, 0.1, N)
            gs0 = np.exp(rng.uniform(np.log(0.4 / N), np.log(3.0 / N), N))
            x0 = np.concatenate([ws0, np.log(gs0)])
            lb = np.concatenate([np.full(N, -3.0), np.full(N, np.log(1e-3))])
            ub = np.concatenate([np.full(N, 3.0), np.full(N, np.log(10.0))])
        return x0, list(zip(lb, ub))

    # Solve with sequential log-sum-exp smoothing -> exact minimax SLSQP
    best = {"dbp": -1.0}
    for r in range(restarts):
        x, bounds = make_init(r)
        # Stage 1: smooth penalty with analytic grad (L-BFGS-B)
        for beta, lam in [(15.0, 20.0), (50.0, 200.0), (150.0, 2000.0)]:
            def obj_grad(z):
                dbp, gd = dbp_and_grad(z)
                tav = 0.5 * dbp
                gtav = 0.5 * gd
                tau, J = tau_and_jac(z, u)
                # normalized deviations: (tau - tav)/tav
                rel_hi = (tau / tav) - (1.0 + rho)
                rel_lo = (1.0 - rho) - (tau / tav)
                rel = np.concatenate([rel_hi, rel_lo])
                rm = np.max(rel)
                # smooth positive part via log(1 + exp(beta*rel))/beta
                # stable evaluation
                w_exp = np.where(beta * rel > 40.0, beta * rel, np.log1p(np.exp(np.minimum(beta * rel, 40.0))))
                # only softplus sum-max: use smooth max + positive part
                smax_arg = beta * (rel - rm)
                es = np.exp(np.maximum(smax_arg, -60.0))
                smax = rm + np.log(np.sum(es)) / beta
                sig_p = 1.0 / (1.0 + np.exp(-np.clip(beta * smax, -40.0, 40.0)))
                sp = np.log1p(np.exp(beta * smax)) / beta if beta * smax < 40.0 else smax
                loss = -dbp + lam * (sp**2) + 5.0 * sp
                # gradient of smax w.r.t. rel
                wt = es / np.sum(es)
                dloss_dsp = 2.0 * lam * sp + 5.0
                dloss_drel = dloss_dsp * sig_p * wt
                dhi = dloss_drel[:len(u)]
                dlo = dloss_drel[len(u):]
                # d(rel_hi)/dz = (J*tav - tau*gtav)/tav^2 = (J - (tau/tav)*gtav)/tav
                net = dhi - dlo
                g_rel = (net @ J - np.dot(net, tau / tav) * gtav) / tav
                return float(loss), -gd + g_rel

            res = minimize(obj_grad, x, jac=True, method='L-BFGS-B', bounds=bounds,
                           options={'maxiter': 500, 'ftol': 1e-13})
            x = res.x

        # Stage 2: exact SLSQP with inequality constraints on active/dense grid
        def f_slsqp(z):
            dbp, gd = dbp_and_grad(z)
            return -dbp, -gd

        def ineq_fun(z):
            dbp, _ = dbp_and_grad(z)
            tav = 0.5 * dbp
            tau, _ = tau_and_jac(z, u)
            return np.concatenate([(1.0 + rho) * tav - tau, tau - (1.0 - rho) * tav])

        def ineq_jac(z):
            dbp, gd = dbp_and_grad(z)
            tav = 0.5 * dbp
            gtav = 0.5 * gd
            tau, J = tau_and_jac(z, u)
            return np.vstack([(1.0 + rho) * gtav[None, :] - J, J - (1.0 - rho) * gtav[None, :]])

        res = minimize(f_slsqp, x, jac=True, method='SLSQP', bounds=bounds,
                       constraints=[{'type': 'ineq', 'fun': ineq_fun, 'jac': ineq_jac}],
                       options={'maxiter': 400, 'ftol': 1e-11})
        x = res.x
        # Verify on fine grid (8001 pts)
        dbp, _ = dbp_and_grad(x)
        tav = 0.5 * dbp
        tau_f, _ = tau_and_jac(x, ufine)
        rip = float(np.max(np.abs(tau_f - tav)) / tav)
        # If tiny violation, shrink bandwidth slightly? No, evaluate exact max feasible DBP by checking rip
        if rip <= rho + 5e-4 and dbp > best["dbp"]:
            w, g = unpack(x)
            best = {
                "N": N,
                "dbp": float(dbp),
                "frac_of_2piN": float(dbp / (2.0 * np.pi * N)),
                "deficit": float(2.0 * np.pi * N - dbp),
                "ripple_fine": rip,
                "tau_max_over_tav": float(np.max(tau_f) / tav),
                "tau_min_over_tav": float(np.min(tau_f) / tav),
                "w": w.tolist(),
                "g": g.tolist(),
            }
    return best


def solve_staggered_symmetric(N_pairs, mode="transmission", rho=RHO, T_min=T_MIN, restarts=10, ngrid=601, seed=0):
    """
    Exact z-symmetric lossless 1-channel layer with N_pairs even poles and N_pairs odd poles.
    mode='transmission': t(inf)=1, s+ = exp(i psi+), s- = -exp(i psi-), |t|^2 = cos^2((psi+ - psi-)/2) >= T_min
    mode='reflection':   r(inf)=1, s+ = exp(i psi+), s- = +exp(i psi-), |t|^2 = sin^2((psi+ - psi-)/2) >= T_min
      In reflection mode, on [-1,1] we need |psi+ - psi- - pi| <= delta_0 (so at inf psi+ - psi- = 0 => t=0).
    Delay is EXACTLY tau(u) = 0.5*(tau+(u) + tau-(u)), and DBP = 0.5*(Delta psi+ + Delta psi-).
    Note: for reflection mode, the two Blaschke products can have psi+ - psi- in [pi - d0, pi + d0],
    equivalently let psi_+[0] - psi_-[0] = pi by adding 0? Wait: psi_j(u) = sum 2*atan((u-w)/g), so at u -> -inf
    psi+ -> -N*pi, psi- -> -N*pi, psi+ - psi- -> 0! For reflection mode, shift one mode by assigning
    N_+ = N_pairs, N_- = N_pairs - 1? No, check the 2-cavity CROW:
      s+ = (w - k - ig)/(w - k + ig), s- = (w + k - ig)/(w + k + ig), so at u -> inf, s+ = s- = 1 (t=0).
      At u = 0, psi+ = 2*atan(-k/g) + pi, psi- = 2*atan(k/g) + pi => psi+ - psi- = -4*atan(k/g)!
      For k = g, psi+ - psi- = -pi => |sin(-pi/2)|^2 = 1!
      OH! So NO shift needed — just target psi+ - psi- near pi (or -pi) on [-1, 1]!
    """
    rng = np.random.default_rng(seed)
    d0 = 2.0 * np.arcsin(np.sqrt(1.0 - T_min))
    target_diff = 0.0 if mode == "transmission" else np.pi
    u = np.linspace(-1.0, 1.0, ngrid)
    ufine = np.linspace(-1.0, 1.0, 4001)
    # Parameterize N_pairs even poles (w+, g+) and N_pairs odd poles (w-, g-)
    # By symmetry u -> -u, take (w-, g-) = (-w+, g+)! Wait: check if that preserves both modes:
    # psi+(u) = sum 2*atan((u-w+)/g+), psi-(-u) = -psi+(u) => d(u) = psi+(u) - psi-(u) is EVEN in u!
    # Check reflection mode with N=1: w+ = +k, w- = -k => psi+ - psi- = 2*atan((u-k)/g) - 2*atan((u+k)/g) (EVEN, -pi at u=0 for k=g)!
    # Check transmission mode with N=1: w+ = +k, w- = -k => psi+ - psi- = -4*atan(k/g) at u=0 (EVEN, stays in [-d0, d0])!
    # Check N=2 transmission mode: w+ = [w1, w2], w- = [-w2, -w1], g- = [g2, g1] => ALSO even!
    # Let's allow FULLY general (w+, g+, w-, g-) AND compare with symmetric (w- = -w+, g- = g+)!
    K = N_pairs
    bounds = ([( -3.0, 3.0)] * K + [(np.log(1e-3), np.log(10.0))] * K +
              [( -3.0, 3.0)] * K + [(np.log(1e-3), np.log(10.0))] * K)

    def unpack(x):
        wp = x[:K]; gp = np.exp(x[K:2 * K])
        wm = x[2 * K:3 * K]; gm = np.exp(x[3 * K:4 * K])
        return wp, gp, wm, gm

    def psi_tau(w, g, pts):
        diff = pts[:, None] - w[None, :]
        psi = np.sum(2.0 * np.arctan2(diff, g[None, :]), axis=1)
        tau = np.sum(2.0 * g[None, :] / (diff**2 + g[None, :]**2), axis=1)
        return psi, tau

    def eval_all(x, pts):
        wp, gp, wm, gm = unpack(x)
        pp, tp = psi_tau(wp, gp, pts)
        pm, tm = psi_tau(wm, gm, pts)
        tau = 0.5 * (tp + tm)
        # signed phase difference around target_diff (or -target_diff for reflection; fix sign = -1)
        pdiff = pp - pm
        if mode == "reflection":
            # allow either +pi or -pi by shifting pdiff -> pdiff + pi (since we orient wp > wm)
            pdiff_err = pdiff + np.pi
            T = np.sin(0.5 * pdiff)**2
        else:
            pdiff_err = pdiff
            T = np.cos(0.5 * pdiff)**2
        dbp = 0.5 * ((np.sum(2.0 * (np.arctan((1 - wp) / gp) + np.arctan((1 + wp) / gp)))) +
                     (np.sum(2.0 * (np.arctan((1 - wm) / gm) + np.arctan((1 + wm) / gm)))))
        tav = 0.5 * dbp
        rip = float(np.max(np.abs(tau - tav)) / tav)
        return dbp, tav, rip, float(np.min(T)), float(np.max(np.abs(pdiff_err))), tau, pdiff_err, T

    # analytic objective gradient? Use smooth L-BFGS-B + finite-diff or exact grad!
    def compute_grads(x, pts):
        wp, gp, wm, gm = unpack(x)
        # dbp and grad
        def one_dbp(w, g):
            a = 1.0 - w; b = 1.0 + w
            d = np.sum(2.0 * (np.arctan(a / g) + np.arctan(b / g)))
            dw = 2.0 * (g / (b**2 + g**2) - g / (a**2 + g**2))
            dlg = -2.0 * g * (a / (a**2 + g**2) + b / (b**2 + g**2))
            return d, dw, dlg
        dp, dwp, dlgp = one_dbp(wp, gp)
        dm, dwm, dlgm = one_dbp(wm, gm)
        dbp = 0.5 * (dp + dm)
        gdbp = 0.5 * np.concatenate([dwp, dlgp, dwm, dlgm])

        def one_pt(w, g):
            diff = pts[:, None] - w[None, :]
            den = diff**2 + g[None, :]**2
            psi = np.sum(2.0 * np.arctan2(diff, g[None, :]), axis=1)
            tau = np.sum(2.0 * g[None, :] / den, axis=1)
            # dpsi/dw = -2g/den, dpsi/dlg = -2*diff*g/den
            dp_dw = -2.0 * g[None, :] / den
            dp_dlg = -2.0 * diff * g[None, :] / den
            # dtau/dw = 4g*diff/den^2, dtau/dlg = 2g*(diff^2-g^2)/den^2
            dt_dw = 4.0 * g[None, :] * diff / (den**2)
            dt_dlg = 2.0 * g[None, :] * (diff**2 - g[None, :]**2) / (den**2)
            return psi, tau, dp_dw, dp_dlg, dt_dw, dt_dlg

        pp, tp, dpp_dw, dpp_dlg, dtp_dw, dtp_dlg = one_pt(wp, gp)
        pm, tm, dpm_dw, dpm_dlg, dtm_dw, dtm_dlg = one_pt(wm, gm)
        tau = 0.5 * (tp + tm)
        Jtau = 0.5 * np.hstack([dtp_dw, dtp_dlg, dtm_dw, dtm_dlg])
        pdiff = (pp - pm) + (np.pi if mode == "reflection" else 0.0)
        Jpsi = np.hstack([dpp_dw, dpp_dlg, -dpm_dw, -dpm_dlg])
        return dbp, gdbp, tau, Jtau, pdiff, Jpsi

    best = {"dbp": -1.0}
    for r in range(restarts):
        if mode == "reflection":
            if r == 0:
                wp0 = np.linspace(-0.8, 0.8, K) + 0.5 / K
                wm0 = np.linspace(-0.8, 0.8, K) - 0.5 / K
                gp0 = np.full(K, 1.0 / K)
                gm0 = np.full(K, 1.0 / K)
            else:
                base = np.sort(rng.uniform(-1.1, 1.1, K))
                shift = rng.uniform(0.15 / K, 0.9 / K)
                wp0 = base + shift
                wm0 = -wp0[::-1]
                gp0 = np.exp(rng.uniform(np.log(0.25 / K), np.log(2.5 / K), K))
                gm0 = gp0[::-1].copy()
        else:
            if r == 0:
                wp0 = np.linspace(-0.8, 0.8, K) + 0.1 / K
                wm0 = -wp0[::-1]
                gp0 = np.full(K, 1.4 / K)
                gm0 = gp0[::-1].copy()
            else:
                wp0 = np.sort(rng.uniform(-1.05, 1.05, K))
                wm0 = wp0 + rng.uniform(-0.3 / K, 0.3 / K, K)
                gp0 = np.exp(rng.uniform(np.log(0.25 / K), np.log(3.0 / K), K))
                gm0 = gp0 * np.exp(rng.uniform(-0.3, 0.3, K))
        x = np.concatenate([wp0, np.log(gp0), wm0, np.log(gm0)])
        for beta, lam in [(15.0, 20.0), (50.0, 200.0), (150.0, 2000.0)]:
            def obj(z):
                dbp, gd, tau, Jt, pdiff, Jp = compute_grads(z, u)
                tav = 0.5 * dbp
                gtav = 0.5 * gd
                r1 = (tau / tav) - (1.0 + rho)
                r2 = (1.0 - rho) - (tau / tav)
                r3 = (pdiff - d0) / d0
                r4 = (-pdiff - d0) / d0
                rel = np.concatenate([r1, r2, r3, r4])
                rm = np.max(rel)
                es = np.exp(np.maximum(beta * (rel - rm), -60.0))
                smax = rm + np.log(np.sum(es)) / beta
                sig = 1.0 / (1.0 + np.exp(-np.clip(beta * smax, -40.0, 40.0)))
                sp = np.log1p(np.exp(beta * smax)) / beta if beta * smax < 40.0 else smax
                loss = -dbp + lam * sp**2 + 5.0 * sp
                wt = es / np.sum(es)
                dl = (2.0 * lam * sp + 5.0) * sig * wt
                n = len(u)
                net_t = dl[:n] - dl[n:2 * n]
                net_p = (dl[2 * n:3 * n] - dl[3 * n:]) / d0
                gt = (net_t @ Jt - np.dot(net_t, tau / tav) * gtav) / tav
                gp_ = net_p @ Jp
                return float(loss), -gd + gt + gp_
            res = minimize(obj, x, jac=True, method='L-BFGS-B', bounds=bounds, options={'maxiter': 500, 'ftol': 1e-13})
            x = res.x

        # Exact SLSQP refinement
        def f_s(z):
            dbp, gd, *_ = compute_grads(z, u)
            return -dbp, -gd
        def c_fun(z):
            dbp, gd, tau, Jt, pdiff, Jp = compute_grads(z, u)
            tav = 0.5 * dbp
            return np.concatenate([(1.0 + rho) * tav - tau, tau - (1.0 - rho) * tav,
                                   d0 - pdiff, d0 + pdiff])
        def c_jac(z):
            dbp, gd, tau, Jt, pdiff, Jp = compute_grads(z, u)
            gtav = 0.5 * gd
            return np.vstack([(1.0 + rho) * gtav[None, :] - Jt, Jt - (1.0 - rho) * gtav[None, :],
                              -Jp, Jp])
        res = minimize(f_s, x, jac=True, method='SLSQP', bounds=bounds,
                       constraints=[{'type': 'ineq', 'fun': c_fun, 'jac': c_jac}],
                       options={'maxiter': 400, 'ftol': 1e-10})
        x = res.x
        dbp, tav, rip, Tmin_f, perr, *_ = eval_all(x, ufine)
        if rip <= rho + 1e-3 and Tmin_f >= T_min - 1e-3 and dbp > best["dbp"]:
            wp, gp, wm, gm = unpack(x)
            best = {
                "N_pairs": K,
                "mode": mode,
                "dbp": float(dbp),
                "frac_of_2piN": float(dbp / (2.0 * np.pi * K)),
                "ripple_fine": rip,
                "T_min_fine": Tmin_f,
                "max_pdiff_err": perr,
                "wp": wp.tolist(), "gp": gp.tolist(),
                "wm": wm.tolist(), "gm": gm.tolist(),
            }
    return best


def phase_delay_region_N1(rho=RHO, n_phi=121):
    """
    Exact transmission phase phi(w_0) mod 2pi vs max feasible DBP = (tau_av)*dw
    for N=1 ideal Huygens pair t(u) = (u - w - ig)/(u - w + ig) on u in [-1, 1] (ignoring h/c).
    At u=0: phi(0) = pi + 2*atan(-w/g) = pi - 2*atan(w/g) (mod 2pi).
    Fix w/g = -tan((phi0 - pi)/2) = cot(phi0/2)! Wait: check:
      phi0 = 0 => w/g = inf (far wing, delay -> 0)
      phi0 = pi => w/g = 0 (resonance center, max DBP = 1.5733)
    For fixed r = w/g, scale g to maximize DBP = 2*(atan((1-rg)/g) + atan((1+rg)/g))
    subject to ripple <= rho on [-1, 1]!
    """
    u = np.linspace(-1.0, 1.0, 4001)
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    results = []
    for phi0 in phis:
        dphi = ((phi0 - np.pi + np.pi) % (2.0 * np.pi)) - np.pi  # in [-pi, pi)
        if abs(dphi) >= np.pi - 1e-6:
            results.append({"phi0_rad": float(phi0), "max_dbp": 0.0, "g": None, "w": None})
            continue
        r = -np.tan(0.5 * dphi)
        # tau(u) = 2g / ((u - r*g)^2 + g^2) = (2/g) / ((u/g - r)^2 + 1)
        # Let s = 1/g > 0: we want largest s such that 1/((v-r)^2+1) stays within +-rho of its avg on [-s, s]!
        ss = np.geomspace(1e-3, 1.5, 4000)
        # exact dbp(s) = 2*(atan(s - r) + atan(s + r))
        # binary search largest s that satisfies ripple <= rho
        def feasible(s):
            v = np.linspace(-s, s, 2001)
            f = 1.0 / ((v - r)**2 + 1.0)
            tav = 0.5 * (np.arctan(s - r) + np.arctan(s + r)) / s
            return (np.max(f) <= (1.0 + rho) * tav) and (np.min(f) >= (1.0 - rho) * tav)
        if not feasible(1e-5):
            results.append({"phi0_rad": float(phi0), "max_dbp": 0.0, "g": None, "w": None})
            continue
        lo, hi = 1e-5, 2.0
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            if feasible(mid):
                lo = mid
            else:
                hi = mid
        dbp = float(2.0 * (np.arctan(lo - r) + np.arctan(lo + r)))
        results.append({"phi0_rad": float(phi0), "max_dbp": dbp, "g": float(1.0 / lo), "w": float(r / lo)})
    return results


def phase_delay_region_N2(rho=RHO, n_phi=37):
    """
    For N=2 ideal all-pass pairs t(u) = prod_{j=1}^2 (u - w_j - ig_j)/(u - w_j + ig_j),
    find max feasible DBP at each target center phase phi(0) mod 2pi in [0, 2pi).
    Note: phi(0) = 2*pi + sum 2*atan(-w_j/g_j) (mod 2pi).
    """
    u = np.linspace(-1.0, 1.0, 401)
    ufine = np.linspace(-1.0, 1.0, 2001)
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    rng = np.random.default_rng(123)
    results = []
    for idx, phi_t in enumerate(phis):
        best_dbp = 0.0
        for r in range(8):
            w0 = np.array([-0.6, 0.6]) + rng.uniform(-0.3, 0.3, 2)
            g0 = np.exp(rng.uniform(np.log(0.25), np.log(2.0), 2))
            x = np.concatenate([w0, np.log(g0)])
            bounds = [(-3.0, 3.0), (-3.0, 3.0), (np.log(1e-3), np.log(20.0)), (np.log(1e-3), np.log(20.0))]

            def unpack(z):
                return z[:2], np.exp(z[2:])

            def f_s(z):
                w, g = unpack(z)
                a = 1.0 - w; b = 1.0 + w
                dbp = np.sum(2.0 * (np.arctan(a / g) + np.arctan(b / g)))
                return -float(dbp)

            def phase_err(z):
                w, g = unpack(z)
                ph = np.sum(2.0 * np.arctan2(-w, g))
                # wrap difference to [-pi, pi]
                return float(np.sin(ph - phi_t)), float(np.cos(ph - phi_t))

            def c_ineq(z):
                w, g = unpack(z)
                a = 1.0 - w; b = 1.0 + w
                tav = np.sum(np.arctan(a / g) + np.arctan(b / g))
                tau = np.sum(2.0 * g[None, :] / ((u[:, None] - w[None, :])**2 + g[None, :]**2), axis=1)
                return np.concatenate([(1.0 + rho) * tav - tau, tau - (1.0 - rho) * tav])

            def c_eq(z):
                w, g = unpack(z)
                ph = np.sum(2.0 * np.arctan2(-w, g))
                # want sin(ph - phi_t) = 0 and cos(ph - phi_t) > 0
                return float(np.sin(0.5 * (ph - phi_t)))

            def c_cos(z):
                w, g = unpack(z)
                ph = np.sum(2.0 * np.arctan2(-w, g))
                return float(np.cos(0.5 * (ph - phi_t)) - 0.5)

            res = minimize(f_s, x, method='SLSQP', bounds=bounds,
                           constraints=[{'type': 'ineq', 'fun': c_ineq},
                                        {'type': 'eq', 'fun': c_eq},
                                        {'type': 'ineq', 'fun': c_cos}],
                           options={'maxiter': 250, 'ftol': 1e-8})
            w, g = unpack(res.x)
            ph = float(np.sum(2.0 * np.arctan2(-w, g)))
            perr = abs(((ph - phi_t + np.pi) % (2 * np.pi)) - np.pi)
            tav = float(np.sum(np.arctan((1 - w) / g) + np.arctan((1 + w) / g)))
            tau_f = np.sum(2.0 * g[None, :] / ((ufine[:, None] - w[None, :])**2 + g[None, :]**2), axis=1)
            rip = float(np.max(np.abs(tau_f - tav)) / tav)
            dbp = 2.0 * tav
            if perr < 1e-3 and rip <= rho + 1e-3 and dbp > best_dbp:
                best_dbp = dbp
        results.append({"phi0_rad": float(phi_t), "max_dbp": float(best_dbp)})
    return results


def main():
    out = {}
    print("=== 1. Uniform Slab Benchmarks ===")
    out["uniform_slab"] = {}
    for n in [2.4, 3.5]:
        r = uniform_slab_benchmark(n)
        out["uniform_slab"][str(n)] = r
        print(f"n={n}: DBP_ex={r['dbp_excess_rad']:.4f} rad, T_edge={r['T_min_at_edge']:.4f}, "
              f"tau_av/(h/c)={r['tau_av_over_h_over_c']:.4f}, T_global_min={r['T_slab_min_global']:.4f}")
        for hl, v in r["refs"].items():
            print(f"   h/lam0={hl}: Tucker={v['tucker']:.3f}, Miller={v['miller']:.3f}, dw/w0_FP={v['dw_over_w0_at_FP']:.4f}")

    print("\n=== 2. Optimal N-pair Ideal All-Pass (|t|=1, rho=0.10) ===")
    out["allpass_N"] = []
    for N in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20]:
        restarts = 14 if N <= 6 else (10 if N <= 12 else 6)
        r = solve_allpass_epigraph(N, rho=RHO, restarts=restarts, ngrid=401 if N <= 8 else 601, seed=100 + N)
        out["allpass_N"].append(r)
        if r["dbp"] > 0:
            print(f"  N={N:2d}: DBP={r['dbp']:7.4f} rad, 2piN={2*np.pi*N:7.4f}, frac={r['frac_of_2piN']:.4f}, "
                  f"deficit={r['deficit']:.4f}, rip={r['ripple_fine']:.5f}")
        else:
            print(f"  N={N:2d}: FAILED")

    # Universal D-pole bound B_D(rho) = 0.5 * C_D(rho) for D = 2*N
    print("\n=== 3. Universal D-pole bound (any lossless 1-ch 2-port, NO |t| restriction) ===")
    out["universal_D_pole"] = []
    for rec in out["allpass_N"]:
        D = rec["N"]
        if rec["dbp"] > 0:
            b = 0.5 * rec["dbp"]
            out["universal_D_pole"].append({"D_poles": D, "bound_rad": float(b), "frac_of_piD": float(b / (np.pi * D))})
            if D in [1, 2, 3, 4, 6, 8, 10, 12, 16, 20]:
                print(f"  D={D:2d} QNMs: B_D = {b:7.4f} rad ({b/(np.pi*D):.4f} of pi*D)")

    print("\n=== 4. Staggered z-symmetric N_pairs (|t|^2 >= 0.80, rho=0.10) ===")
    out["staggered"] = {"transmission": [], "reflection": []}
    for mode in ["transmission", "reflection"]:
        for K in [1, 2, 3, 4]:
            r = solve_staggered_symmetric(K, mode=mode, rho=RHO, T_min=T_MIN, restarts=12, ngrid=351, seed=200 + K)
            out["staggered"][mode].append(r)
            if r["dbp"] > 0:
                print(f"  {mode:12s} K={K} (D={2*K:2d} QNMs): DBP={r['dbp']:7.4f} rad ({r['frac_of_2piN']:.4f} of 2piK), "
                      f"T_min={r['T_min_fine']:.4f}, rip={r['ripple_fine']:.5f}")
            else:
                print(f"  {mode:12s} K={K}: FAILED")

    print("\n=== 5. Phase-Delay Feasible Region (N=1 and N=2 ideal all-pass, rho=0.10) ===")
    pd1 = phase_delay_region_N1(rho=RHO, n_phi=121)
    pd2 = phase_delay_region_N2(rho=RHO, n_phi=37)
    out["phase_delay_N1"] = pd1
    out["phase_delay_N2"] = pd2
    for name, pd in [("N=1", pd1), ("N=2", pd2)]:
        vals = [p["max_dbp"] for p in pd]
        print(f"  {name}: min max_dbp = {min(vals):.4f} rad, max max_dbp = {max(vals):.4f} rad")
        # print at 0, pi/2, pi, 3pi/2
        for target in [0.0, np.pi / 2, np.pi, 1.5 * np.pi]:
            p = min(pd, key=lambda q: abs(q["phi0_rad"] - target))
            print(f"    phi={p['phi0_rad']/np.pi:.2f}pi: max_dbp={p['max_dbp']:.4f} rad")

    with open("submission/PC-012845/causal_bounds.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-012845/causal_bounds.json")


if __name__ == "__main__":
    main()
