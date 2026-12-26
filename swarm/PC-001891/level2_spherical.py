#!/usr/bin/env python3
"""
Level 2: 3D frustrated spherical model, large N, Model A (Gamma=1).
Continuum scaling functions, finite lattice sums and two-time Gaussian
fluctuations with and without endpoint norm conditioning. Includes an
Ornstein-Uhlenbeck sample check and the scalar Brazovskii near-shell
Hartree coexistence reduction used in Section 3 of solution.md.
"""
import json
import os
import numpy as np
from scipy import integrate, optimize


def F_exact(Dtilde):
    return -(Dtilde - 1.0) / (4.0 * np.pi * np.sqrt(Dtilde))


def dF_exact(Dtilde):
    return -(Dtilde + 1.0) / (8.0 * np.pi * Dtilde**1.5)


def solve_continuum_trapz(T, Q, Lambda=np.pi, nu_pts=20001):
    k0 = (4.0 * np.pi * Q)**0.25
    umax = np.log(Lambda / k0)
    umin = -18.0

    def make_grid(dt):
        w = max(np.sqrt(dt) * 0.5, 1e-8)
        th_min = np.arctan(umin / w)
        th_max = np.arctan(umax / w)
        th = np.linspace(th_min, th_max, nu_pts)
        u = w * np.tan(th)
        jac = w / np.cos(th)**2
        return u, jac, (th_max - th_min) / (nu_pts - 1)

    def I1_fn(D):
        dt = D / (k0 * k0)
        u, jac, dth = make_grid(dt)
        return float((k0 / (2.0 * np.pi**2)) * integrate.trapezoid(np.exp(3.0 * u) / (dt + 4.0 * np.sinh(u)**2) * jac, dx=dth))

    def I2_fn(D):
        dt = D / (k0 * k0)
        u, jac, dth = make_grid(dt)
        return float((1.0 / (2.0 * np.pi**2 * k0)) * integrate.trapezoid(np.exp(3.0 * u) / (dt + 4.0 * np.sinh(u)**2)**2 * jac, dx=dth))

    target = 1.0 / T
    lo, hi = -30.0, 20.0
    while I1_fn(np.exp(lo)) < target:
        lo -= 10.0
    while I1_fn(np.exp(hi)) > target:
        hi += 10.0
    D = float(np.exp(optimize.brentq(lambda ld: I1_fn(np.exp(ld)) - target, lo, hi, xtol=1e-13)))
    I2 = I2_fn(D)
    cv = 0.5 * (1.0 - 1.0 / (T * T * I2))
    return D, I2, cv, T * T * I2, 1.0 / D


def solve_continuum_cutoff(T, Q, Lambda=np.pi):
    """Cross-check the continuum grid by subtracting the high-k tail.

    For J=1 the infinite-cutoff subtracted integral is k0*F(d).
    Only the finite tail in u=k0/k remains to integrate. This uses the
    analytic F and its derivative, unlike the direct momentum quadrature.
    """
    k0 = (4.0 * np.pi * Q)**0.25
    h = k0 / Lambda
    if not 0.0 < h < 1.0:
        raise ValueError("The cutoff must enclose the shell at positive k0")

    def tail(d, n):
        def integrand(u):
            den = 1.0 + (d - 2.0 + u*u) * u*u
            return (d - 2.0 + u*u) / den if n == 1 else 1.0 / den**2
        return integrate.quad(integrand, 0.0, h, epsabs=1.e-13, epsrel=1.e-13)[0] / (2*np.pi**2)

    def residual(log_d):
        d = np.exp(log_d)
        return Lambda / (2*np.pi**2) + k0 * (F_exact(d) + tail(d, 1)) - 1.0 / T

    # I1 <= Lambda^3 / (6*pi^2*D) gives an upper bracket for the gap.
    hi = np.log(T * Lambda**3 / (6*np.pi**2*k0**2))
    d = np.exp(optimize.brentq(residual, -60.0, hi, xtol=1.e-13))
    I2 = (-dF_exact(d) - tail(d, 2)) / k0
    D = d*k0**2
    cv = 0.5 * (1.0 - 1.0 / (T*T*I2))
    return D, I2, cv, T*T*I2, 1.0 / D


def solve_lattice(L, T, Q, J=1.0, s_grid=None):
    k = 2.0 * np.pi * np.fft.fftfreq(L)
    kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
    k2 = 2.0 * (1.0 - np.cos(kx)) + 2.0 * (1.0 - np.cos(ky)) + 2.0 * (1.0 - np.cos(kz))
    m = k2 > 0
    k2m = k2[m]
    eps = J * k2m + (4.0 * np.pi * Q / k2m if Q > 0 else 0.0)
    emin = float(eps.min())
    de = eps - emin
    V = L**3
    target = 1.0 / T
    lo, hi = -35.0, 20.0
    while np.sum(1.0 / (np.exp(lo) + de)) / V < target:
        lo -= 10.0
    while np.sum(1.0 / (np.exp(hi) + de)) / V > target:
        hi += 10.0
    D = float(np.exp(optimize.brentq(lambda ld: np.sum(1.0 / (np.exp(ld) + de)) / V - target, lo, hi, xtol=1e-13)))
    mu = D - emin
    G = 1.0 / (D + de)
    I2 = float(np.sum(G**2) / V)
    cv = 0.5 * ((V - 1.0) / V - 1.0 / (T * T * I2))
    e = 0.5 * (((V - 1.0) / V) * T - mu) - 3.0 * J
    tau = 1.0 / D
    Smax = float(T / D)
    chi4_inf = T * T * I2
    res = dict(L=L, T=T, Q=Q, D=D, mu=mu, e=e, cv=cv, tau=tau, Smax=Smax, chi4_inf=chi4_inf)
    if s_grid is not None:
        s_arr = np.asarray(s_grid, float)
        C, c4_c, chiT_s, bb = [], [], [], []
        for s in s_arr:
            # s = t/tau, tau = 1/D. The slowest mode must have ex = exp(-s).
            ex = np.exp(-s / (D * G))
            if not np.isclose(ex.max(), np.exp(-s), rtol=1.e-12, atol=1.e-15):
                raise ArithmeticError("Incorrect reduced time")
            Cv = float(T * np.sum(G * ex) / V)
            I1d = float(np.sum(G**2 * ex) / V)
            I2d = float(np.sum(G**2 * ex * ex) / V)
            c4v = T * T * (I2 + I2d - 4.0 * I1d**2 / (I2 + I2d))
            # Condition the static energy covariance on the same *two*
            # endpoint norms as the overlap variance. cv uses just n0=1
            # and hence bounds the conditional energy variance from above.
            C2v = float(T * np.sum(G * ex * ex) / V)
            cTs = (Cv - (1.0 + C2v) * I1d / (I2 + I2d)) / T
            bbv = T * T * cTs**2 / cv if cv > 1e-12 else 0.0
            C.append(Cv); c4_c.append(c4v); chiT_s.append(cTs); bb.append(bbv)
        res["s"] = s_arr.tolist()
        res["C"] = C; res["chi4_c"] = c4_c; res["chiT_s"] = chiT_s; res["BB"] = bb
        res["max_BB"] = float(np.max(bb))
        res["min_margin"] = float(np.min(np.array(c4_c) - np.array(bb)))
        # A positive mixture of exponentials has tau_alpha <= tau.
        def alpha_residual(s):
            return T * np.sum(G * np.exp(-s / (D * G))) / V - np.exp(-1.0)
        res["tau_a"] = tau * optimize.brentq(alpha_residual, 0.0, 2.0)
        if not 0.0 < res["tau_a"] <= tau * (1 + 1.e-12):
            raise ArithmeticError("Alpha time exceeds slowest relaxation time")
    return res


def verify_canonical_chi4_by_sampling(L=4, Q=0.05, T=3.0, n_samp=80000, seed=7):
    """Finite-N check of leading large-N overlap fluctuations.
    Use Gaussian modes, radial rescaling, and regression on both norms.
    A finite-width slice is included as a noisier conditioning diagnostic.
    """
    rng = np.random.default_rng(seed)
    k = 2.0 * np.pi * np.fft.fftfreq(L)
    kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
    k2 = 2.0 * (1.0 - np.cos(kx)) + 2.0 * (1.0 - np.cos(ky)) + 2.0 * (1.0 - np.cos(kz))
    eps = k2[k2 > 0] + 4.0 * np.pi * Q / k2[k2 > 0]
    de = eps - eps.min()
    V = L**3
    M = len(de)
    Ncomp = 16
    s_test = [0.0, 0.3, 1.0, 3.0]
    th = solve_lattice(L, T, Q, s_grid=s_test)
    D = th["D"]
    G = 1.0 / (D + de)
    sd = np.sqrt(T * G)
    I2 = float(np.sum(G**2) / V)
    res = []
    for idx_s, s in enumerate(s_test):
        lag = s * th["tau"]
        ex = np.exp(-lag * (D + de))
        sq = np.sqrt(np.maximum(0.0, 1.0 - ex * ex))
        I1d = float(np.sum(G**2 * ex) / V)
        I2d = float(np.sum(G**2 * ex * ex) / V)
        C_th = float(th["C"][idx_s])
        c4_unc_th = float(T * T * (I2 + I2d))
        c4_rad_th = float(T * T * (I2 + I2d - 4.0 * C_th * I1d + C_th * C_th * (I2 + I2d)))
        c4_cond_th = float(th["chi4_c"][idx_s])
        # Keep the seed and stream order while reducing temporary storage.
        z0 = rng.standard_normal((n_samp, M, Ncomp))
        n0, nt, q, e0 = np.empty((4, n_samp))
        for start in range(0, n_samp, 1024):
            ix = slice(start, min(n_samp, start + 1024))
            z = z0[ix]
            zt = ex[None, :, None] * z + sq[None, :, None] * rng.standard_normal(z.shape)
            S0 = z * sd[None, :, None]
            St = zt * sd[None, :, None]
            n0[ix] = np.sum(S0 * S0, axis=(1, 2)) / (Ncomp * V)
            nt[ix] = np.sum(St * St, axis=(1, 2)) / (Ncomp * V)
            q[ix] = np.sum(S0 * St, axis=(1, 2)) / (Ncomp * V)
            # Shifted energy density, up to a term proportional to n0.
            e0[ix] = 0.5 * T * np.sum(z * z, axis=(1, 2)) / (Ncomp * V)
        del z, z0
        q_rad = q / np.sqrt(n0 * nt)
        if s == 0.0:
            c4_cond_mc = 0.0
            chiT_ols = 0.0
        else:
            X = np.vstack([n0 - n0.mean(), nt - nt.mean()]).T
            beta = np.linalg.lstsq(X, q - q.mean(), rcond=None)[0]
            residual = q - q.mean() - X @ beta
            c4_cond_mc = float(Ncomp * V * np.var(residual))
            energy_fit = np.linalg.lstsq(X, e0 - e0.mean(), rcond=None)[0]
            chiT_ols = float(Ncomp * V * np.mean(residual * (e0 - e0.mean() - X @ energy_fit)) / T**2)
        mask = (np.abs(n0 - 1.0) < 0.008) & (np.abs(nt - 1.0) < 0.008)
        n_sl = int(np.sum(mask))
        c4_slice_mc = float(Ncomp * V * np.var(q[mask])) if n_sl > 20 else None
        res.append({"s": s, "C_mc": float(np.mean(q_rad)), "C_th": C_th,
                    "c4_unc_mc": float(Ncomp * V * np.var(q)), "c4_unc_th": c4_unc_th,
                    "c4_rad_mc": float(Ncomp * V * np.var(q_rad)), "c4_rad_th": c4_rad_th,
                    "c4_cond_mc": c4_cond_mc, "c4_slice_mc": c4_slice_mc, "n_slice": n_sl,
                    "c4_cond_th": c4_cond_th, "chiT_s_ols": chiT_ols,
                    "chiT_s_th": th["chiT_s"][idx_s]})
    return res


def brazovskii_exact():
    """Exact Brazovskii (1975) Hartree coexistence constants via u = x_d^{3/2}."""
    # Exact quartic: 2 u^4 + 4 u^3 + 12 u^2 + 10 u - 1 = 0
    roots = np.roots([2.0, 4.0, 12.0, 10.0, -1.0])
    u_pos = [float(r.real) for r in roots if abs(r.imag) < 1e-12 and r.real > 0]
    assert len(u_pos) == 1
    u_d = u_pos[0]
    x_d = u_d**(2.0 / 3.0)
    x_1 = (u_d + 1.0)**(2.0 / 3.0)
    x0_c = x_d - x_d**(-0.5)
    x0_check = -x_1 - x_1**(-0.5)
    f_d = 2.0 * np.sqrt(x_d) - 0.5 / x_d
    f_1 = -x_1**2 - 0.5 / x_1
    minus_fdd = 1.0 / (1.0 + 2.0 * x_d**1.5)
    minus_f1dd = (4.0 * x_1**1.5 - 1.0) / (2.0 * x_1**1.5 - 1.0)
    return dict(
        u_d=u_d, x_d=x_d, x_1=x_1, x0_c=x0_c, x0_resid=abs(x0_c - x0_check),
        f_d=f_d, f_1=f_1, f_resid=abs(f_1 - f_d),
        x1_32_minus_xd_32=x_1**1.5 - x_d**1.5,
        minus_fdd=minus_fdd, minus_f1dd=minus_f1dd,
        jump_dcv=minus_f1dd - minus_fdd,
        # H = 1/2 int [r0 phi^2 + (grad phi)^2 + Q/(4pi) phi(-grad^2)^-1 phi] + u/4 int phi^4:
        # chi4_G(T_DO+) = (T_DO / u) * [1 / (6 x_d^{3/2})]
        # cv_d(T_DO+) = (T_DO / (6 u)) * (r0')^2 * minus_fdd
        chi4_G_coeff=1.0 / (6.0 * x_d**1.5),
        cv_d_coeff=minus_fdd / 6.0,
        ratio_chi4_over_cv=(1.0 + 2.0 * x_d**1.5) / x_d**1.5,
        bare_ising_chi4_G=0.5 / x_d**1.5,      # u = T/3
        bare_ising_cv_d=0.5 * minus_fdd,       # u = T/3, r0' = 1
    )


def main():
    Tc0_cont = 2.0 * np.pi
    out = {"F_check": [], "collapse": [], "quad_conv": [], "lattice_L32": {},
           "exponents": {}, "mc_traj_check": [], "brazovskii": {}}

    print("=== 1. Closed-form F(Dtilde) vs numerical quadrature ===")
    for Dt in [0.01, 0.1, 0.5, 2.0, 5.0, 20.0]:
        val, _ = integrate.quad(lambda x: x**4 / (x**4 + (Dt - 2.0) * x**2 + 1.0) - 1.0, 0.0, 2000.0, limit=200)
        qval = (val - (Dt - 2.0) / 2000.0) / (2.0 * np.pi**2)
        ex = F_exact(Dt)
        out["F_check"].append({"Dtilde": Dt, "exact": ex, "quad": qval, "rel_err": abs(ex - qval) / abs(ex)})
        print(f"  Dtilde={Dt:5.2f}: exact={ex:+.8f}, quad={qval:+.8f}, rel_err={abs(ex-qval)/abs(ex):.2e}")

    print("\n=== 2. Continuum scaling test (Lambda=pi, nu_pts=20001) ===")
    for x_tgt in [-2.0, -1.0, 0.0, 1.0, 2.0, 4.0]:
        Dt = (0.5 * (np.sqrt(x_tgt**2 + 4.0) - x_tgt))**2
        th_cv = 4.0 * np.pi * (4.0 * np.pi)**0.25 / Tc0_cont**2 * Dt**1.5 / (Dt + 1.0)
        th_c4 = Tc0_cont**2 / (8.0 * np.pi * (4.0 * np.pi)**0.25) * (Dt + 1.0) / Dt**1.5
        th_tau = 1.0 / (np.sqrt(4.0 * np.pi) * Dt)
        for Q in [1e-2, 1e-4, 1e-6, 1e-8]:
            k0 = (4.0 * np.pi * Q)**0.25
            T = 1.0 / (1.0 / Tc0_cont + x_tgt * k0 / (4.0 * np.pi))
            D, I2, cv, c4, tau = solve_continuum_trapz(T, Q)
            row = {"x": x_tgt, "Q": Q, "T": T, "cv_sc": (0.5 - cv) / Q**0.25, "c4_sc": c4 * Q**0.25,
                   "tau_sc": tau * Q**0.5, "th_cv": th_cv, "th_c4": th_c4, "th_tau": th_tau}
            _, _, cv_ref, c4_ref, tau_ref = solve_continuum_cutoff(T, Q)
            row.update(cutoff_cv=(0.5 - cv_ref) / Q**0.25, cutoff_c4=c4_ref * Q**0.25,
                       cutoff_tau=tau_ref * Q**0.5)
            out["collapse"].append(row)
        print(f"  x={x_tgt:+.1f}: theory=({th_cv:.5f}, {th_c4:.5f}, {th_tau:.5f}) | "
              f"Q=1e-8=({row['cv_sc']:.5f}, {row['c4_sc']:.5f}, {row['tau_sc']:.5f})")

    # Compare the direct grid and limiting theory to the same finite-cutoff
    # solution for the three scaled observables at the tabulated abscissae.
    subset = [r for r in out["collapse"] if r["Q"] == 1e-8 and abs(r["x"]) <= 2]
    grid_err = max(abs(r[k + "_sc"]/r["cutoff_" + k] - 1.)
                   for r in subset for k in ("cv", "c4", "tau"))
    scaling_err = max(abs(r["cutoff_" + k]/r["th_" + k] - 1.)
                      for r in subset for k in ("cv", "c4", "tau"))
    print(f"  Q=1e-8, |x|<=2: grid vs finite cutoff {grid_err:.5%}, "
          f"finite cutoff vs limiting theory {scaling_err:.5%}")

    print("\n=== 3. Quadrature convergence (x=+2.0, Q=1e-6) ===")
    k0 = (4.0 * np.pi * 1e-6)**0.25
    T_conv = 1.0 / (1.0 / Tc0_cont + 2.0 * k0 / (4.0 * np.pi))
    for npts in [2001, 5001, 10001, 20001, 40001]:
        D, I2, cv, c4, tau = solve_continuum_trapz(T_conv, 1e-6, nu_pts=npts)
        out["quad_conv"].append({"nu_pts": npts, "D": D, "cv": cv, "chi4_inf": c4})
        print(f"  nu_pts={npts:5d}: D={D:.10e}, cv={cv:.10f}, chi4_inf={c4:.10f}")
    D, _, cv, c4, _ = solve_continuum_cutoff(T_conv, 1e-6)
    out["quad_cutoff"] = {"D": D, "cv": cv, "chi4_inf": c4}
    print(f"  Subtracted tail: D={D:.10e}, cv={cv:.10f}, chi4_inf={c4:.10f}")

    print("\n=== 4. Asymptotic exponents d ln(I2) / d ln(tau) ===")
    r1 = solve_continuum_trapz(Tc0_cont + 0.05, 1e-16)
    r2 = solve_continuum_trapz(Tc0_cont + 0.02, 1e-16)
    sl_q0 = float(np.log(r2[1] / r1[1]) / np.log(r2[4] / r1[4]))
    r3 = solve_continuum_trapz(4.50, 1e-8)
    r4 = solve_continuum_trapz(4.49, 1e-8)
    sl_qg = float(np.log(r4[1] / r3[1]) / np.log(r4[4] / r3[4]))
    r5 = solve_continuum_trapz(4.0, 1e-7)
    r6 = solve_continuum_trapz(4.0, 1e-8)
    sl_qfixT = float(np.log((r6[3] / 1e-8**0.5) / (r5[3] / 1e-7**0.5)) / np.log(r6[4] / r5[4]))
    out["exponents"] = {"Q0_above_Tc0": sl_q0, "Q0_exact": 0.5,
                        "Qpos_shell_fixedQ": sl_qg, "Qpos_shell_fixedT": sl_qfixT, "Qpos_exact": 1.5}
    print(f"  Q=0+ (T->Tc0+):          {sl_q0:.4f} (exact 0.5000)")
    print(f"  Q=1e-8 (T=4.50..4.49):   {sl_qg:.4f} (exact 1.5000)")
    print(f"  T=4.0 (Q=1e-7..1e-8):    {sl_qfixT:.4f} (exact 1.5000)")

    print("\n=== 5. Two-time Gaussian check of conditional chi_4(t) (L=4, N=16, 80k samples) ===")
    traj = verify_canonical_chi4_by_sampling()
    out["mc_traj_check"] = traj
    for r in traj:
        print(f"  s={r['s']:.1f}: unc={r['c4_unc_mc']:.4f}({r['c4_unc_th']:.4f}) "
              f"rad={r['c4_rad_mc']:.4f}({r['c4_rad_th']:.4f}) "
              f"ols={r['c4_cond_mc']:.4f} slice={r['c4_slice_mc']:.4f}[n={r['n_slice']}] (cond_th={r['c4_cond_th']:.4f}) "
              f"chiT_s={r['chiT_s_ols']:.5f}({r['chiT_s_th']:.5f})")

    print("\n=== 6. L=32 lattice BB bound & ratio R(T,Q) ===")
    s_grid = np.concatenate(([0.0], np.geomspace(1e-3, 100.0, 100)))
    for Q, Ts in [(0.0, [5.0, 4.5, 4.2, 4.1]), (0.02, [4.5, 3.8, 3.2, 2.8, 2.4]),
                  (0.05, [4.5, 3.5, 2.8, 2.2]), (0.10, [4.5, 3.2, 2.4, 1.8])]:
        rows = []
        for T in Ts:
            r = solve_lattice(32, T, Q, s_grid=s_grid)
            rows.append({k: r[k] for k in ["L", "T", "Q", "D", "cv", "tau", "tau_a", "Smax", "chi4_inf", "max_BB", "min_margin"]})
            rows[-1]["R_at_BBpk"] = r["max_BB"] / r["chi4_inf"]
            print(f"  Q={Q:.2f} T={T:.2f}: cv={r['cv']:.4f} Smax={r['Smax']:.2f} chi4_inf={r['chi4_inf']:.3f} "
                  f"BB_max={r['max_BB']:.4f} R={rows[-1]['R_at_BBpk']:.4f} min(c4-BB)={r['min_margin']:+.2e}")
        out["lattice_L32"][f"Q={Q}"] = rows

    print("\n=== 7. Exact Brazovskii (1975) coexistence constants ===")
    br = brazovskii_exact()
    out["brazovskii"] = br
    print(f"  x0_c={br['x0_c']:.10f} (resid {br['x0_resid']:.2e}), x_d={br['x_d']:.10f}, x_1={br['x_1']:.10f}")
    print(f"  x_1^(3/2)-x_d^(3/2)={br['x1_32_minus_xd_32']:.12f}, f_resid={br['f_resid']:.2e}, dcv_jump={br['jump_dcv']:.12f}")
    print(f"  Bare Ising (u=T/3, r0'=1): chi4_G(T_DO+)={br['bare_ising_chi4_G']:.4f}, cv_d(T_DO+)={br['bare_ising_cv_d']:.4f}, ratio={br['ratio_chi4_over_cv']:.4f}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "level2_data.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
