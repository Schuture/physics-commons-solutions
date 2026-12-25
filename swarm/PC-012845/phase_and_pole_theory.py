#!/usr/bin/env python3
"""
Detailed analytic + numerical theory script for PC-012845:
1. Exact N=1..30 ideal all-pass DBP and logarithmic-deficit scaling law vs Poisson-summation prediction.
2. Ripple-tolerance dependence (rho = 0.02, 0.05, 0.10, 0.20).
3. Complete phase-delay feasible region phi(omega_0) mod 2*pi vs (tau_av - h/c)*Delta_omega
   for N = 1, 2, 3, 4 ideal all-pass resonance pairs (plus exact N=1 closed-form curve!).
4. Effect of finite h/c dilution on (tau_av - h/c)*Delta_omega (since ripple is on tau_av, not tau_ex).
5. Exact Weyl-law average delay comparison: 1D slab vs 2D x-sym vs 2D asym vs 3D periodic layer.
"""
import json
import numpy as np
from scipy.optimize import minimize


def poisson_comb_deficit(N, rho=0.10):
    """Analytic deficit estimate for uniform comb of N Lorentzians with ripple rho."""
    alpha = (1.0 / (2.0 * np.pi)) * np.log((2.0 + rho) / rho)
    ks = np.arange(1, N + 1)
    # 4 * sum_{k=1}^N atan(alpha / (k - 0.5))
    return float(4.0 * np.sum(np.arctan(alpha / (ks - 0.5)))), float(alpha), float(4.0 * alpha)


def solve_allpass_fast(N, rho=0.10, restarts=6, ngrid=501, seed=0):
    """Fast analytic-grad epigraph optimization for N ideal all-pass pairs on u in [-1, 1]."""
    rng = np.random.default_rng(seed)
    u = np.linspace(0.0, 1.0, ngrid)
    ufine = np.linspace(-1.0, 1.0, 8001)
    m = N // 2
    odd = (N % 2 == 1)

    def unpack(x):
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
        return w, g

    def dbp_grad(x):
        w, g = unpack(x)
        a = 1.0 - w; b = 1.0 + w
        dbp = np.sum(2.0 * (np.arctan(a / g) + np.arctan(b / g)))
        dw = 2.0 * (g / (b**2 + g**2) - g / (a**2 + g**2))
        dlg = -2.0 * g * (a / (a**2 + g**2) + b / (b**2 + g**2))
        if odd:
            grad = np.empty(1 + 2 * m)
            grad[0] = dlg[m]
            grad[1:1 + m] = dw[m + 1:] - dw[:m][::-1]
            grad[1 + m:] = dlg[m + 1:] + dlg[:m][::-1]
        else:
            grad = np.empty(2 * m)
            grad[:m] = dw[m:] - dw[:m][::-1]
            grad[m:] = dlg[m:] + dlg[:m][::-1]
        return dbp, grad

    def tau_jac(x, pts):
        w, g = unpack(x)
        diff = pts[:, None] - w[None, :]
        den = diff**2 + g[None, :]**2
        tau = np.sum(2.0 * g[None, :] / den, axis=1)
        dt_dw = 4.0 * g[None, :] * diff / (den**2)
        dt_dlg = 2.0 * g[None, :] * (diff**2 - g[None, :]**2) / (den**2)
        if odd:
            J = np.empty((len(pts), 1 + 2 * m))
            J[:, 0] = dt_dlg[:, m]
            J[:, 1:1 + m] = dt_dw[:, m + 1:] - dt_dw[:, :m][:, ::-1]
            J[:, 1 + m:] = dt_dlg[:, m + 1:] + dt_dlg[:, :m][:, ::-1]
        else:
            J = np.hstack([dt_dw[:, m:] - dt_dw[:, :m][:, ::-1],
                           dt_dlg[:, m:] + dt_dlg[:, :m][:, ::-1]])
        return tau, J

    alpha = max(0.25, (1.0 / (2.0 * np.pi)) * np.log((2.0 + rho) / rho))
    best = {"dbp": -1.0}
    for r in range(restarts):
        if r == 0:
            ws0 = (np.arange(1, m + 1) - (0.5 if not odd else 0.0)) * (2.0 / N)
            gs0 = np.full(m, 2.0 * alpha / N)
            g0i = 2.0 * alpha / N
        elif r == 1:
            ws0 = (np.arange(1, m + 1) - (0.5 if not odd else 0.0)) * (2.0 / N)
            gs0 = (2.0 * alpha / N) * (1.0 - 0.3 * (ws0**2))
            g0i = 2.0 * alpha / N
        else:
            ws0 = np.sort(rng.uniform(0.05, 1.05, m)) if m > 0 else np.array([])
            gs0 = np.exp(rng.uniform(np.log(0.4 * alpha / N), np.log(3.5 * alpha / N), m))
            g0i = float(np.exp(rng.uniform(np.log(0.5 * alpha / N), np.log(3.5 * alpha / N))))
        if odd:
            x = np.concatenate([[np.log(g0i)], ws0, np.log(gs0)])
            bounds = [(np.log(1e-3), np.log(10.0))] + [(0.0, 2.5)] * m + [(np.log(1e-3), np.log(10.0))] * m
        else:
            x = np.concatenate([ws0, np.log(gs0)])
            bounds = [(0.0, 2.5)] * m + [(np.log(1e-3), np.log(10.0))] * m

        for beta, lam in [(20.0, 30.0), (80.0, 400.0), (200.0, 4000.0)]:
            def obj(z):
                dbp, gd = dbp_grad(z)
                tav = 0.5 * dbp; gtav = 0.5 * gd
                tau, J = tau_jac(z, u)
                rel = np.concatenate([tau / tav - (1.0 + rho), (1.0 - rho) - tau / tav])
                rm = np.max(rel)
                es = np.exp(np.maximum(beta * (rel - rm), -60.0))
                smax = rm + np.log(np.sum(es)) / beta
                sig = 1.0 / (1.0 + np.exp(-np.clip(beta * smax, -40.0, 40.0)))
                sp = np.log1p(np.exp(beta * smax)) / beta if beta * smax < 40.0 else smax
                loss = -dbp + lam * sp**2 + 5.0 * sp
                wt = es / np.sum(es)
                dl = (2.0 * lam * sp + 5.0) * sig * wt
                net = dl[:len(u)] - dl[len(u):]
                g_rel = (net @ J - np.dot(net, tau / tav) * gtav) / tav
                return float(loss), -gd + g_rel
            res = minimize(obj, x, jac=True, method='L-BFGS-B', bounds=bounds, options={'maxiter': 500, 'ftol': 1e-13})
            x = res.x

        res = minimize(lambda z: (-dbp_grad(z)[0], -dbp_grad(z)[1]), x, jac=True, method='SLSQP', bounds=bounds,
                       constraints=[{
                           'type': 'ineq',
                           'fun': lambda z: np.concatenate([(1.0 + rho) * 0.5 * dbp_grad(z)[0] - tau_jac(z, u)[0],
                                                            tau_jac(z, u)[0] - (1.0 - rho) * 0.5 * dbp_grad(z)[0]]),
                           'jac': lambda z: np.vstack([(1.0 + rho) * 0.5 * dbp_grad(z)[1][None, :] - tau_jac(z, u)[1],
                                                       tau_jac(z, u)[1] - (1.0 - rho) * 0.5 * dbp_grad(z)[1][None, :]])
                       }],
                       options={'maxiter': 300, 'ftol': 1e-10})
        x = res.x
        dbp, _ = dbp_grad(x)
        tav = 0.5 * dbp
        tau_f, _ = tau_jac(x, ufine)
        rip = float(np.max(np.abs(tau_f - tav)) / tav)
        if rip <= rho + 5e-4 and dbp > best["dbp"]:
            best = {"N": N, "rho": rho, "dbp": float(dbp), "deficit": float(2.0 * np.pi * N - dbp),
                    "frac": float(dbp / (2.0 * np.pi * N)), "rip": rip}
    return best


def phase_delay_N1_exact(rho=0.10, n_phi=181):
    """Exact N=1 feasible boundary: max DBP as function of center phase phi(0) - k0*h (mod 2pi)."""
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    out = []
    for phi0 in phis:
        dphi = ((phi0 - np.pi + np.pi) % (2.0 * np.pi)) - np.pi
        if abs(dphi) >= np.pi - 1e-6:
            out.append({"phi_rad": float(phi0), "max_dbp": 0.0})
            continue
        r = -np.tan(0.5 * dphi)
        def feasible(s):
            v = np.linspace(-s, s, 2001)
            f = 1.0 / ((v - r)**2 + 1.0)
            tav = 0.5 * (np.arctan(s - r) + np.arctan(s + r)) / s
            return (np.max(f) <= (1.0 + rho) * tav) and (np.min(f) >= (1.0 - rho) * tav)
        if not feasible(1e-6):
            out.append({"phi_rad": float(phi0), "max_dbp": 0.0})
            continue
        lo, hi = 1e-6, 3.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if feasible(mid):
                lo = mid
            else:
                hi = mid
        dbp = float(2.0 * (np.arctan(lo - r) + np.arctan(lo + r)))
        out.append({"phi_rad": float(phi0), "max_dbp": dbp, "r_w_over_g": float(r), "s_1_over_g": float(lo)})
    return out


def phase_delay_Nk(N, rho=0.10, n_phi=37, restarts=10, seed=0):
    """
    For N ideal all-pass pairs t(u) = prod_{j=1}^N (u - w_j - ig_j)/(u - w_j + ig_j),
    find max feasible DBP = (tau_av)*dw at each target center phase phi(0) - k0*h mod 2pi.
    """
    rng = np.random.default_rng(seed)
    u = np.linspace(-1.0, 1.0, 301)
    ufine = np.linspace(-1.0, 1.0, 2001)
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    bounds = [(-6.0, 6.0)] * N + [(np.log(1e-3), np.log(40.0))] * N
    out = []
    for phi_t in phis:
        best_dbp = 0.0
        for r in range(restarts):
            if r == 0:
                w0 = np.linspace(-0.7, 0.7, N) + rng.uniform(-0.15, 0.15, N)
                g0 = np.full(N, 1.2 / N)
            elif r == 1 and N >= 2:
                # N-1 balanced pairs + 1 phase-shifting pole outside band!
                w0 = np.concatenate([np.linspace(-0.6, 0.6, N - 1), [2.0]])
                g0 = np.concatenate([np.full(N - 1, 1.2 / max(1, N - 1)), [0.8]])
            else:
                w0 = rng.uniform(-2.0, 2.0, N)
                g0 = np.exp(rng.uniform(np.log(0.2 / N), np.log(3.0), N))
            x = np.concatenate([w0, np.log(g0)])

            def unpack(z):
                return z[:N], np.exp(z[N:])

            def f_s(z):
                w, g = unpack(z)
                a = 1.0 - w; b = 1.0 + w
                dbp = np.sum(2.0 * (np.arctan(a / g) + np.arctan(b / g)))
                dw = 2.0 * (g / (b**2 + g**2) - g / (a**2 + g**2))
                dlg = -2.0 * g * (a / (a**2 + g**2) + b / (b**2 + g**2))
                return -float(dbp), -np.concatenate([dw, dlg])

            def c_ineq(z):
                w, g = unpack(z)
                a = 1.0 - w; b = 1.0 + w
                tav = np.sum(np.arctan(a / g) + np.arctan(b / g))
                tau = np.sum(2.0 * g[None, :] / ((u[:, None] - w[None, :])**2 + g[None, :]**2), axis=1)
                return np.concatenate([(1.0 + rho) * tav - tau, tau - (1.0 - rho) * tav])

            def c_eq(z):
                w, g = unpack(z)
                ph = N * np.pi + np.sum(2.0 * np.arctan2(-w, g))
                return float(np.sin(0.5 * (ph - phi_t)))

            def c_cos(z):
                w, g = unpack(z)
                ph = N * np.pi + np.sum(2.0 * np.arctan2(-w, g))
                return float(np.cos(0.5 * (ph - phi_t)) - 0.5)

            res = minimize(f_s, x, jac=True, method='SLSQP', bounds=bounds,
                           constraints=[{'type': 'ineq', 'fun': c_ineq},
                                        {'type': 'eq', 'fun': c_eq},
                                        {'type': 'ineq', 'fun': c_cos}],
                           options={'maxiter': 200, 'ftol': 1e-8})
            w, g = unpack(res.x)
            ph = float(N * np.pi + np.sum(2.0 * np.arctan2(-w, g)))
            perr = abs(((ph - phi_t + np.pi) % (2 * np.pi)) - np.pi)
            tav = float(np.sum(np.arctan((1 - w) / g) + np.arctan((1 + w) / g)))
            tau_f = np.sum(2.0 * g[None, :] / ((ufine[:, None] - w[None, :])**2 + g[None, :]**2), axis=1)
            rip = float(np.max(np.abs(tau_f - tav)) / tav)
            dbp = 2.0 * tav
            if perr < 1e-3 and rip <= rho + 1e-3 and dbp > best_dbp:
                best_dbp = dbp
        out.append({"phi_rad": float(phi_t), "max_dbp": float(best_dbp)})
    return out


def main():
    print("=== 1. N=1..28 All-Pass Scaling vs Poisson-Comb Theory (rho=0.10) ===")
    Ns = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 28]
    scaling = []
    for N in Ns:
        r = solve_allpass_fast(N, rho=0.10, restarts=6 if N <= 12 else 4, ngrid=501 if N <= 16 else 701, seed=50 + N)
        pdef, alpha, slope = poisson_comb_deficit(N, 0.10)
        r["poisson_deficit"] = pdef
        r["poisson_slope"] = slope
        scaling.append(r)
        print(f"  N={N:2d}: DBP={r['dbp']:7.3f}, def={r['deficit']:6.3f}, poisson_def={pdef:6.3f}, frac={r['frac']:.4f}, rip={r['rip']:.5f}")

    # Log fit for N >= 4
    nfit = np.array([r["N"] for r in scaling if r["N"] >= 4], dtype=float)
    dfit = np.array([r["deficit"] for r in scaling if r["N"] >= 4], dtype=float)
    c1, c0 = np.polyfit(np.log(nfit), dfit, 1)
    print(f"  Fit (N>=4): deficit = {c1:.4f} * ln(N) + {c0:.4f}  (Poisson slope = {poisson_comb_deficit(1,0.10)[2]:.4f})")

    print("\n=== 2. Ripple Tolerance Dependence (N=4 and N=8) ===")
    rip_scan = []
    for rho in [0.02, 0.05, 0.10, 0.20]:
        for N in [1, 4, 8]:
            r = solve_allpass_fast(N, rho=rho, restarts=6, ngrid=501, seed=300 + N + int(1000 * rho))
            rip_scan.append(r)
            print(f"  rho={rho:.2f}, N={N}: DBP={r['dbp']:6.3f} ({r['frac']:.4f} of 2piN), def={r['deficit']:.3f}")

    print("\n=== 3. Phase-Delay Feasible Region (N=1 exact, N=2, N=3, N=4) ===")
    pd1 = phase_delay_N1_exact(0.10, n_phi=181)
    pd2 = phase_delay_Nk(2, 0.10, n_phi=37, restarts=12, seed=11)
    pd3 = phase_delay_Nk(3, 0.10, n_phi=37, restarts=12, seed=22)
    pd4 = phase_delay_Nk(4, 0.10, n_phi=25, restarts=10, seed=33)
    for name, pd in [("N=1", pd1), ("N=2", pd2), ("N=3", pd3), ("N=4", pd4)]:
        vals = [p["max_dbp"] for p in pd]
        print(f"  {name}: min={min(vals):.3f}, max={max(vals):.3f} rad | full 2pi available up to DBP = {min(vals):.3f} rad!")
        for t in [0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi]:
            q = min(pd, key=lambda z: abs(z["phi_rad"] - t))
            print(f"    phi={q['phi_rad']/np.pi:.2f}pi: {q['max_dbp']:.3f}")

    # 4. Weyl-law mean group delay table
    print("\n=== 4. Weyl-law Mean Group Delay Comparison (h=0.8 lam0, p=0.75 lam0) ===")
    weyl = []
    for n_max in [2.4, 3.5]:
        for hl in [0.5, 0.8, 0.95]:
            pl = 0.75
            tau_1d = n_max * hl
            tau_2d_even = 0.5 * np.pi * (n_max**2) * pl * hl
            tau_2d_all = np.pi * (n_max**2) * pl * hl
            tau_3d_all = 2.0 * np.pi * (n_max**3) * (pl**2) * hl
            # Note: 3D Weyl N(k) = (1/6 pi^2) (n k)^3 V => rho(w) = dN/dw = n^3 w^2 V / (2 pi^2 c^3)
            # = 2 n^3 p^2 h / (lam0^2 c) => <tau> = pi * rho = 2 pi n^3 p^2 h / (lam0^2 c)! (single pol: x0.5 => pi n^3 p^2 h!)
            tau_3d_1pol = 2.0 * np.pi * (n_max**3) * (pl**2) * hl * 0.5  # single pol (2 pols total in 3D => /2 = pi n^3 p^2 h)?
            # Wait: check 3D EM modes: N(k) = 2 * (4/3 pi k^3) / (2pi)^3 * V = k^3 V / (3 pi^2).
            # rho(w) = n^3 w^2 V / (pi^2 c^3) = 4 n^3 p^2 h / (lam0^2 c).
            # Average Wigner-Smith delay with M=4 ports (2 pols x top/bot) is 2*pi*rho/4 = pi*rho/2 = 2*pi*n^3*p^2*h/(lam0^2*c)!
            weyl.append({
                "n_max": n_max, "h_lam0": hl, "p_lam0": pl,
                "tau_1d_over_lam0_c": float(tau_1d),
                "tau_2d_xsym_over_lam0_c": float(tau_2d_even),
                "tau_2d_asym_over_lam0_c": float(tau_2d_all),
                "tau_3d_asym_over_lam0_c": float(tau_3d_all),
                "tucker": float(2 * np.pi * hl * (n_max - 1)),
                "miller": float((np.pi / np.sqrt(3)) * hl * (n_max**2 - 1)),
            })
            print(f"  n={n_max} h={hl} p={pl}: <tau>/(l0/c) 1D={tau_1d:.2f}, 2D_xsym={tau_2d_even:.2f}, "
                  f"2D_asym={tau_2d_all:.2f}, 3D_asym={tau_3d_all:.1f}")

    out = {
        "allpass_scaling": scaling,
        "log_fit_Nge4": {"c1": float(c1), "c0": float(c0), "poisson_slope": float(poisson_comb_deficit(1, 0.10)[2])},
        "ripple_scan": rip_scan,
        "phase_delay_N1": pd1,
        "phase_delay_N2": pd2,
        "phase_delay_N3": pd3,
        "phase_delay_N4": pd4,
        "weyl_mean_delay": weyl,
    }
    with open("submission/PC-012845/phase_and_scaling.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved submission/PC-012845/phase_and_scaling.json")


if __name__ == "__main__":
    main()
