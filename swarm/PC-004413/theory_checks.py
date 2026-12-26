#!/usr/bin/env python3
"""
Numerical checks of reduced equations for PC-004413.
  1. Sturm-Liouville eigenvalues under the b = 3 similarity hypothesis.
  2. Discretized double-well equations with an imposed alpha_s = 3 - b.
     Check I_cal and J_cal on three grids at alpha_s = 2/5. Values at
     alpha_s >= 1/2 in the sweep only exercise the reduced equations.
Neither computation establishes the matching to the coupled solution.
"""
import argparse, json, os
import numpy as np
from scipy.linalg import solve_banded, eigh_tridiagonal
from parisi_exact import make_grid, bernoulli


def pankov_lambda0(xi, n_t=350, tmax=10.0):
    t = np.linspace(-tmax, tmax, 2 * n_t + 1)
    dt = t[1] - t[0]
    m = np.tanh(t)
    mid = n_t
    for _ in range(80):
        integrand = t + 2.0 * xi * m
        F = np.zeros_like(t)
        F[mid + 1:] = np.cumsum(0.5 * (integrand[mid:-1] + integrand[mid + 1:]) * dt)
        F[:mid] = -np.cumsum(0.5 * (integrand[1:mid + 1] + integrand[:mid])[::-1] * dt)[::-1]
        F -= F.min()
        mp = np.exp(-np.clip(F, 0.0, 500.0))
        I = np.insert(np.cumsum(0.5 * (mp[:-1] + mp[1:]) * dt), 0, 0.0)
        m_new = 2.0 * I / I[-1] - 1.0
        if np.max(np.abs(m_new - m)) < 1e-13:
            m = m_new
            break
        m = 0.5 * m + 0.5 * m_new
    g_fn = t + 2.0 * xi * m
    F = np.zeros_like(t)
    F[mid + 1:] = np.cumsum(0.5 * (g_fn[mid:-1] + g_fn[mid + 1:]) * dt)
    F[:mid] = -np.cumsum(0.5 * (g_fn[1:mid + 1] + g_fn[:mid])[::-1] * dt)[::-1]
    F -= F.min()
    mp = np.exp(-np.clip(F, 0.0, 500.0))
    integrate = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    mp = 2.0 * mp / integrate(mp, t)
    V = 0.25 * g_fn**2 - 0.5 + xi * mp
    diag = 2.0 / dt**2 + V[1:-1]
    off = -np.ones(len(diag) - 1) / dt**2
    evals = eigh_tridiagonal(diag, off, eigvals_only=True, select='i', select_range=(0, 1))
    return float(evals[0]), float(evals[1])


def solve_univ_pde(alpha_s=0.4, s_min=1e-4, s_max=20.0, n_s=480, n_z=481, zmax=160.0):
    taus = np.linspace(np.log(s_min), np.log(s_max), n_s + 1)
    ss = np.exp(taus)
    dtau = taus[1] - taus[0]
    g = make_grid(umax=zmax, n_u=n_z, u_scale=0.12)
    z, h_w, d = g["u"], g["h"], g["d"]
    inv_d, ap, am = g["inv_d"], g["ap"], g["am"]
    a1, b1, c1 = g["a1"], g["b1"], g["c1"]
    n = len(z)
    Ms = [None] * (n_s + 1)
    Ms[n_s] = np.tanh(z)
    for r in range(n_s - 1, -1, -1):
        sr = ss[r]
        coef = dtau / alpha_s
        Mn = Ms[r + 1].copy()
        for _ in range(15):
            vel = z + 2.0 * sr * Mn
            dM = np.diff(Mn) * inv_d
            Mz_p = np.empty(n); Mz_p[:-1] = dM; Mz_p[-1] = 0.0
            Mz_m = np.empty(n); Mz_m[1:] = dM; Mz_m[0] = 0.0
            vp = np.maximum(vel, 0.0); vm = np.minimum(vel, 0.0)
            adv = vp * Mz_p + vm * Mz_m
            Mzz = np.zeros(n)
            Mzz[1:-1] = ap[1:-1] * (Mn[2:] - Mn[1:-1]) - am[1:-1] * (Mn[1:-1] - Mn[:-2])
            R = Mn - Ms[r + 1] - coef * (sr * Mzz + adv)
            R[0] = Mn[0] + 1.0; R[-1] = Mn[-1] - 1.0
            if np.max(np.abs(R)) < 1e-11:
                break
            inv_dr = np.append(inv_d, 0.0); inv_dl = np.insert(inv_d, 0, 0.0)
            sup = -coef * (sr * ap + vp * inv_dr)
            sub = -coef * (sr * am - vm * inv_dl)
            diag = 1.0 + coef * (sr * (ap + am) + vp * inv_dr - vm * inv_dl
                                 - 2.0 * sr * np.where(vel >= 0, Mz_p, Mz_m))
            diag[0] = 1.0; sup[0] = 0.0; diag[-1] = 1.0; sub[-1] = 0.0
            ab = np.zeros((3, n))
            ab[0, 1:] = sup[:-1]; ab[1, :] = diag; ab[2, :-1] = sub[1:]
            Mn += solve_banded((1, 1), ab, -R)
        Ms[r] = Mn
    Q = np.ones(n)
    cum_I = 0.0; prev_I = 0.0
    cum_J = 0.0; prev_J = 0.0
    peak_val = 0.0; peak_s = 0.0
    for r in range(n_s):
        sr = ss[r + 1]
        coef = dtau / alpha_s
        Mr = Ms[r + 1]
        zm = 0.5 * (z[:-1] + z[1:])
        Mm = 0.5 * (Mr[:-1] + Mr[1:])
        pe = (zm + 2.0 * sr * Mm) * d / sr
        Bp = bernoulli(pe) * sr / d
        Bm = bernoulli(-pe) * sr / d
        diag = np.ones(n) - coef
        diag[:-1] += coef * Bm / h_w[:-1]
        diag[1:]  += coef * Bp / h_w[1:]
        sup = np.zeros(n); sub = np.zeros(n)
        sup[:-1] = -coef * Bp / h_w[:-1]
        sub[1:]  = -coef * Bm / h_w[1:]
        rhs = Q.copy()
        diag[0] = 1.0; sup[0] = 0.0; rhs[0] = 1.0
        diag[-1] = 1.0; sub[-1] = 0.0; rhs[-1] = 1.0
        ab = np.zeros((3, n))
        ab[0, 1:] = sup[:-1]; ab[1, :] = diag; ab[2, :-1] = sub[1:]
        Q = solve_banded((1, 1), ab, rhs)
        Mz = np.empty(n)
        Mz[1:-1] = a1[1:-1] * Mr[2:] + b1[1:-1] * Mr[1:-1] + c1[1:-1] * Mr[:-2]
        Mz[0] = (Mr[1] - Mr[0]) / d[0]; Mz[-1] = (Mr[-1] - Mr[-2]) / d[-1]
        Mzz = np.zeros(n)
        Mzz[1:-1] = ap[1:-1] * (Mr[2:] - Mr[1:-1]) - am[1:-1] * (Mr[1:-1] - Mr[:-2])
        Is = float(np.sum(h_w * Q * Mz**2))
        Js = float(np.sum(h_w * Q * (Mzz**2 - 2.0 * Mz**3)))
        vI = sr**2.5 * Is
        vJ = sr**3.5 * Js
        if vI > peak_val:
            peak_val = vI; peak_s = sr
        cum_I += 0.5 * (prev_I + vI) * dtau; prev_I = vI
        cum_J += 0.5 * (prev_J + vJ) * dtau; prev_J = vJ
    return dict(alpha_s=alpha_s, I_cal=cum_I, J_cal=cum_J, peak_s=peak_s, peak_val=peak_val,
                n_s=n_s, n_z=n_z, zmax=zmax)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--out", default="data/exact_theory_checks.json")
    args = ap.parse_args()
    xis = [0.0, 0.2, 0.641] if args.smoke else [0.0, 0.05, 0.1, 0.2, 0.4, 0.6, 0.641, 0.642, 0.643, 0.8, 1.0]
    sl_rows = []
    for xi in xis:
        l0, l1 = pankov_lambda0(xi, n_t=250 if args.smoke else 350, tmax=10.0)
        lin = 2.0 * xi / np.sqrt(np.pi)
        print(f"SL xi={xi:.3f}: lambda_0={l0:.6f} (2xi/sqrt(pi)={lin:.6f}) lambda_1={l1:.6f}")
        sl_rows.append(dict(xi=xi, lambda0=l0, lambda1=l1, small_xi_approx=lin))
    if args.smoke:
        conv_cfgs = [(120, 181, 80.0)]
        sweep_als = [0.4]
    else:
        conv_cfgs = [(240, 321, 100.0), (480, 481, 160.0), (800, 641, 220.0)]
        sweep_als = [0.2, 0.3, 0.4, 0.5, 0.6]
    univ_conv = []
    for ns, nz, zm in conv_cfgs:
        r = solve_univ_pde(0.4, 1e-4, 20.0, ns, nz, zm)
        print(f"Reduced n_s={ns}, n_z={nz}, zmax={zm}: I_cal={r['I_cal']:.6f}, J_cal={r['J_cal']:+.6f}, peak_s={r['peak_s']:.4f}")
        univ_conv.append(r)
    univ_sweep = []
    for als in sweep_als:
        r = solve_univ_pde(als, 1e-4, 20.0, 160 if args.smoke else 400, 201 if args.smoke else 441, 100.0 if args.smoke else 150.0)
        label = " (outside matching range)" if als >= 0.5 else ""
        print(f"Reduced sweep alpha_s={als:.2f}{label}: I_cal={r['I_cal']:.6f}, J_cal={r['J_cal']:+.6f}, peak_s={r['peak_s']:.4f}")
        univ_sweep.append(r)
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(dict(sturm_liouville=sl_rows, univ_conv=univ_conv, univ_sweep=univ_sweep), f, indent=2)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
