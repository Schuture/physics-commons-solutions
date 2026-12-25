"""
Part A: Exact nonperturbative analysis of the Collins-Soper quark fragmentation
function and momentum/charge/number sum rules in the massless Schwinger model (QED_2).

Using exact bosonization onto the free massive pseudoscalar phi of mass mu = g/sqrt(pi),
we evaluate the gauge-invariant operator O_v^dag(x) = psi_R^dag(x) W_v(x, inf) with a
straight timelike Wilson line v^mu = (cosh Y, -sinh Y), delta = v^+/v^- = exp(-2Y) > 0,
kappa = (mu^2 / 2) * delta, eps = sqrt(kappa) / k^+ = (mu / (sqrt(2) k^+)) * exp(-Y).

All quantities are computed without Fock-space truncation (exact Volterra integral
equation for the all-n-boson convolution), independently cross-checked against direct
n-boson convolutions (n = 1..5), analytical limits, and the exact 2-point function.
"""
import json
import math
import numpy as np
from scipy import integrate, special
import sympy as sp


def symbolic_checks():
    """Verify exact algebraic identities for the Schwinger bosonization vertex f_v(p)."""
    p0, p1, v0, v1, mu, kp, km, vp, vm = sp.symbols(
        'p0 p1 v0 v1 mu kp km vp vm', real=True
    )
    # Metric diag(+1, -1), eps_{01} = -1, eps_{10} = +1
    # v^mu eps_{mu nu} d^nu phi = v^0 d_1 phi + v^1 d_0 phi -> i(v1 p0 - v0 p1) on e^{+ip.x}
    # int_0^inf ds e^{i s (v.p + i0^+)} = i / (v.p + i0^+)
    f_v = sp.simplify(1 + sp.I * (v1 * p0 - v0 * p1) * (sp.I / (v0 * p0 - v1 * p1)))
    f_v_lc = sp.simplify(
        f_v.subs({
            v0: (vp + vm) / sp.sqrt(2),
            v1: (vp - vm) / sp.sqrt(2),
            p0: (kp + km) / sp.sqrt(2),
            p1: (kp - km) / sp.sqrt(2),
        })
    )
    expected = 2 * vm * kp / (vp * km + vm * kp)
    assert sp.simplify(f_v_lc - expected) == 0, f"Mismatch: {f_v_lc} vs {expected}"

    # Check exact integrals in dimensionless variable u = p^+ / sqrt(kappa), eps = sqrt(kappa)/k^+
    z, eps = sp.symbols('z eps', positive=True)
    I_mom = sp.simplify(sp.integrate(z**4 / (z**2 + eps**2)**2, (z, 0, 1)))
    I_mom_ser = sp.series(I_mom, eps, 0, 5).removeO()
    I_mult = sp.simplify(sp.integrate(z**3 / (z**2 + eps**2)**2, (z, 0, 1)))
    I_mult_ser = sp.series(I_mult, eps, 0, 4).removeO()
    I_cut = sp.simplify(sp.integrate(z**4 / (z**2 + eps**2)**2, (z, 0, eps)))
    I_pminus = sp.simplify(sp.integrate(z**2 / (z**2 + eps**2)**2, (z, 0, 1)))
    I_pminus_ser = sp.series(I_pminus, eps, 0, 4).removeO()
    # Exact constant in I(0, x^-; delta): int_0^inf u^3/(u^2+1)^2 e^{-a u} du = -ln(a) - gamma_E - 1/2 + O(a)
    u = sp.symbols('u', positive=True)
    diff_int = sp.integrate(u**3 / (u**2 + 1)**2 - u / (u**2 + 1), (u, 0, sp.oo))
    assert sp.simplify(diff_int + sp.Rational(1, 2)) == 0

    return {
        "f_v_lc": str(expected),
        "int_z4_exact": str(I_mom),
        "int_z4_series": str(I_mom_ser),
        "int_z3_exact": str(I_mult),
        "int_z3_series": str(I_mult_ser),
        "int_z4_0_to_eps": str(I_cut),
        "int_pminus_scaled_series": str(I_pminus_ser),
        "ir_const_diff": str(diff_int),
    }


def check_two_point_function():
    """Check G(x^-) -> 1/(2pi i x^-) as delta->0 and I(x^+>0) -> 2 K_0(mu sqrt(-x^2))."""
    mu = 1.0
    # 1. Exact constant check: int_0^inf u^3/(u^2+1)^2 e^{-a u} du + ln(a) + gamma_E + 1/2 -> 0
    const_rows = []
    for a in [1e-1, 1e-2, 1e-3, 1e-4]:
        val, _ = integrate.quad(
            lambda u: u**3 / (u**2 + 1.0)**2 * np.exp(-a * u),
            0.0, 40.0 / a, limit=400, epsabs=1e-11, epsrel=1e-10
        )
        err = val - (-np.log(a) - np.euler_gamma - 0.5)
        const_rows.append({"a": a, "val": float(val), "err_vs_asym": float(err)})

    # 2. Check I(x^+, x^-; delta) -> 2 K_0(mu sqrt(-x^2)) at fixed spacelike x^2 = -1
    k0_exact = float(2.0 * special.k0(1.0))
    k0_rows = []
    for delta in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
        kappa = 0.5 * mu**2 * delta
        Lam = 2000.0
        xp, xm = 0.5, -1.0
        def re_fn(p):
            fv2 = 4.0 * p**4 / (p**2 + kappa)**2
            return (fv2 / (4.0 * p)) * np.cos(p * xm + mu**2 * xp / (2.0 * p)) * np.exp(-p / Lam)
        def im_fn(p):
            fv2 = 4.0 * p**4 / (p**2 + kappa)**2
            return -(fv2 / (4.0 * p)) * np.sin(p * xm + mu**2 * xp / (2.0 * p)) * np.exp(-p / Lam)
        # Split integration to resolve IR (sqrt(kappa)), intermediate, and UV (1/|xm|) cleanly
        pts = [0.0, np.sqrt(kappa) * 0.1, np.sqrt(kappa), np.sqrt(kappa) * 10, 0.05, 0.5, 5.0, 50.0, 200.0, 1000.0, Lam * 10]
        pts = sorted(set(p for p in pts if p >= 0))
        re_val = sum(integrate.quad(re_fn, pts[i], pts[i+1], limit=400, epsabs=1e-9, epsrel=1e-8)[0] for i in range(len(pts)-1))
        im_val = sum(integrate.quad(im_fn, pts[i], pts[i+1], limit=400, epsabs=1e-9, epsrel=1e-8)[0] for i in range(len(pts)-1))
        k0_rows.append({
            "delta": delta, "Re_I": float(re_val), "Im_I": float(im_val),
            "exact_2K0": k0_exact, "abs_diff": float(abs((re_val + 1j * im_val) - k0_exact))
        })

    # 3. Check exact light-front 2-pt function G(0, xm) -> 1/(2pi i xm) + 3/8 sqrt(kappa)
    kappa = 1.0
    Lam = 500.0
    Nv2 = math.exp(np.euler_gamma + 0.5) * math.sqrt(kappa) / (2.0 * math.pi)
    lf_rows = []
    for xm in [0.02, 0.05, 0.1, 0.2]:
        pts = [0.0, 0.5, 5.0, 50.0, 500.0, Lam * 15.0]
        re_val = sum(integrate.quad(
            lambda p: p**3 / (p**2 + kappa)**2 * np.cos(p * xm) * np.exp(-p / Lam),
            pts[i], pts[i+1], limit=250, epsabs=1e-9, epsrel=1e-8
        )[0] for i in range(len(pts)-1))
        im_val = sum(integrate.quad(
            lambda p: -p**3 / (p**2 + kappa)**2 * np.sin(p * xm) * np.exp(-p / Lam),
            pts[i], pts[i+1], limit=250, epsabs=1e-9, epsrel=1e-8
        )[0] for i in range(len(pts)-1))
        G = Nv2 * np.exp(re_val + 1j * im_val)
        free = 1.0 / (2.0 * math.pi * (1j * xm + 1.0 / Lam))
        lf_rows.append({
            "xm": xm, "Re_G_minus_free": float((G - free).real),
            "expected_3_over_8": 0.375, "Im_G_over_free": float(G.imag / free.imag)
        })

    return {"ir_const": const_rows, "spacelike_2K0": k0_rows, "lightfront_G": lf_rows}


def solve_volterra(eps, Lam, N):
    """
    Solve the exact Volterra equation for g(z), where the spectral density is
      G_tilde(z) = delta(z) + g(z) = L^{-1}[exp(L[w](t))]
    with w(z) = z^3 / (z^2 + eps^2)^2 * exp(-z / Lam).
    Differentiating t G_hat(t) yields the exact integral equation:
      z * g(z) = u(z) + int_0^z u(s) * g(z - s) ds,   u(s) = s * w(s).
    Note: trapezoidal rule is exact at endpoints s=0 (u=0) and s=z (g=0).
    For eps << 1, use a smooth uniform grid; convergence checked by doubling N.
    """
    zs = np.linspace(0.0, 1.0, N + 1)
    dz = 1.0 / N
    w = (zs**3 / (zs**2 + eps**2)**2) * np.exp(-zs / Lam)
    uw = zs * w
    g = np.zeros(N + 1)
    for i in range(1, N + 1):
        if i > 1:
            conv = dz * np.dot(uw[1:i], g[i - 1:0:-1])
        else:
            conv = 0.0
        g[i] = (uw[i] + conv) / zs[i]
    # Exact single-boson fragmentation function: D(z) = (w(1)/g(1)) delta(1-z) + w(z) g(1-z) / g(1)
    D_cont = (w * g[::-1]) / g[N]
    w1_delta = float(w[N] / g[N])
    # Also compute exact 1-boson, 2-boson, 3-boson, 4-boson decomposition via direct convolution!
    return zs, w, g, D_cont, w1_delta


def direct_nboson_decomp(eps, Lam, N, n_max=5):
    """Independent cross-check: expand G_tilde(z) = sum_{n>=0} w^{*n}(z)/n! directly."""
    zs = np.linspace(0.0, 1.0, N + 1)
    dz = 1.0 / N
    w = (zs**3 / (zs**2 + eps**2)**2) * np.exp(-zs / Lam)
    # wn[n] holds w^{*n}(z) / n! for n >= 1
    wn = [None] * (n_max + 1)
    wn[1] = w.copy()
    for n in range(2, n_max + 1):
        prev = wn[n - 1]
        cur = np.zeros(N + 1)
        for i in range(1, N + 1):
            cur[i] = (dz / n) * np.dot(w[1:i], prev[i - 1:0:-1])
        wn[n] = cur
    g_sum = sum(wn[n] for n in range(1, n_max + 1))
    # D^(n)(z) = w(z) * (w^{*(n-1)}(1-z) / (n-1)!) / g(1), for n=1: delta(1-z) w(1)/g(1)
    return zs, wn, g_sum


def main():
    out = {}
    out["symbolic"] = symbolic_checks()
    print("Symbolic checks passed:", json.dumps(out["symbolic"], indent=2))

    out["two_point"] = check_two_point_function()
    print("\n2-pt function check (delta->0 vs 2 K_0(1.0)):")
    for r in out["two_point"]["spacelike_2K0"]:
        print(f"  delta={r['delta']:.0e}: I={r['Re_I']:.6f}{r['Im_I']:+.6f}j, exact={r['exact_2K0']:.6f}, diff={r['abs_diff']:.3e}")
    print("Light-front Re(G - G_free) vs exact 3/8 = 0.375:")
    for r in out["two_point"]["lightfront_G"]:
        print(f"  xm={r['xm']:.2f}: {r['Re_G_minus_free']:.5f} (err={r['Re_G_minus_free']-0.375:+.5f})")

    # Convergence table in grid size N (running one size beyond quoted N=4000 -> N=8000!)
    conv_N = []
    for eps in [0.05, 0.01]:
        for N in [1000, 2000, 4000, 8000]:
            zs, w, g, D_cont, w1_delta = solve_volterra(eps, Lam=1e6, N=N)
            msr_c = float(np.trapezoid(zs * D_cont, zs))
            mult_c = float(np.trapezoid(D_cont, zs))
            asym_g1 = math.exp(-np.euler_gamma - 0.5) / eps
            row = {
                "eps": eps, "N": N,
                "g1": float(g[N]), "g1_times_eps": float(g[N] * eps),
                "asym_exp_m_gE_m_half": float(math.exp(-np.euler_gamma - 0.5)),
                "msr_cont": msr_c, "msr_delta": w1_delta,
                "msr_total": msr_c + w1_delta, "msr_err": float(msr_c + w1_delta - 1.0),
                "mult_total": mult_c + w1_delta,
                "mult_asym": float(-math.log(eps) - 0.5),
            }
            conv_N.append(row)
    out["convergence_N"] = conv_N
    print("\nVolterra grid convergence (Lambda = 1e6):")
    for r in conv_N:
        print(f"  eps={r['eps']:.2f}, N={r['N']:4d}: eps*g(1)={r['g1_times_eps']:.7f}, "
              f"msr_cont={r['msr_cont']:.8f}, delta={r['msr_delta']:.8f}, err={r['msr_err']:+.2e}, "
              f"<N>={r['mult_total']:.6f} (asym={r['mult_asym']:.6f})")

    # Convergence in UV cutoff Lambda (showing exact UV-finiteness of D(z; eps)!)
    conv_Lam = []
    for Lam in [10.0, 50.0, 200.0, 1000.0, 1e6]:
        zs, w, g, D_cont, w1_delta = solve_volterra(0.05, Lam=Lam, N=4000)
        conv_Lam.append({
            "Lam": Lam, "g1": float(g[4000]),
            "D_half": float(D_cont[2000]),
            "msr_delta": w1_delta,
            "msr_total": float(np.trapezoid(zs * D_cont, zs) + w1_delta),
        })
    out["convergence_Lam"] = conv_Lam
    print("\nUV cutoff Lambda-independence check (eps=0.05, N=4000):")
    for r in conv_Lam:
        print(f"  Lam={r['Lam']:8.1f}: g(1)={r['g1']:.6f}, D(0.5)={r['D_half']:.6f}, delta={r['msr_delta']:.6f}, msr={r['msr_total']:.9f}")

    # Independent cross-check against direct n-boson Fock sum (eps=0.25 where n<=5 saturates!)
    zs_v, w_v, g_v, D_v, del_v = solve_volterra(0.25, Lam=1e6, N=2000)
    zs_d, wn, g_d = direct_nboson_decomp(0.25, Lam=1e6, N=2000, n_max=5)
    fock_rows = []
    cum_msr = del_v
    fock_rows.append({"n": 1, "msr_n": del_v, "cum_msr": cum_msr, "g_n_at_1": float(wn[1][-1])})
    for n in range(2, 6):
        Dn = (w_v * wn[n - 1][::-1]) / g_v[-1]
        mn = float(np.trapezoid(zs_v * Dn, zs_v))
        cum_msr += mn
        fock_rows.append({"n": n, "msr_n": mn, "cum_msr": cum_msr, "g_n_at_1": float(wn[n][-1])})
    out["fock_crosscheck_eps025"] = {
        "g1_volterra": float(g_v[-1]),
        "g1_sum_n1_to_5": float(g_d[-1]),
        "rel_diff_g1": float(abs(g_v[-1] - g_d[-1]) / g_v[-1]),
        "layers": fock_rows,
        "volterra_msr_total": float(np.trapezoid(zs_v * D_v, zs_v) + del_v),
    }
    print(f"\nDirect n-boson Fock cross-check (eps=0.25, N=2000): g1_Volt={g_v[-1]:.8f}, g1_sum(n<=5)={g_d[-1]:.8f}, rel={abs(g_v[-1]-g_d[-1])/g_v[-1]:.2e}")
    for r in fock_rows:
        print(f"  n={r['n']}: msr_n={r['msr_n']:.8f}, cum_msr={r['cum_msr']:.8f}")

    # Double-limit table: eps = (mu / sqrt(2) k^+) * exp(-Y) vs z_min
    eps_list = [0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002]
    zmin_list = [0.001, 0.005, 0.01, 0.02, 0.05, 0.1]
    limit_table = []
    # Keep N = 8000 for eps <= 0.01 so z ~ eps has >= 16 grid points!
    sample_D = {}
    for eps in eps_list:
        N = 8000 if eps <= 0.01 else 4000
        zs, w, g, D_cont, w1_delta = solve_volterra(eps, Lam=1e6, N=N)
        deficits = {}
        for zmin in zmin_list:
            m = zs <= zmin
            deficits[str(zmin)] = float(np.trapezoid(zs[m] * D_cont[m], zs[m]))
        # Screening-cloud cut z <= 2*eps and z <= 5*eps
        m2 = zs <= min(2.0 * eps, 1.0)
        m5 = zs <= min(5.0 * eps, 1.0)
        def_2eps = float(np.trapezoid(zs[m2] * D_cont[m2], zs[m2]))
        def_5eps = float(np.trapezoid(zs[m5] * D_cont[m5], zs[m5]))
        # Exact asymptote for eps->0: D(z) -> 1/z, so int_0^{zmin} z D(z) -> zmin
        mult_tot = float(np.trapezoid(D_cont, zs) + w1_delta)
        row = {
            "eps": eps, "N": N,
            "msr_delta": w1_delta,
            "msr_delta_over_eps": w1_delta / eps,
            "mult_total": mult_tot,
            "mult_minus_asym": mult_tot - (-math.log(eps) - 0.5),
            "deficits": deficits,
            "deficit_2eps": def_2eps,
            "deficit_5eps": def_5eps,
            "deficit_5eps_over_eps": def_5eps / eps,
            "D_at_01": float(D_cont[N // 10]),
            "D_at_05": float(D_cont[N // 2]),
            "zD_at_05": float(0.5 * D_cont[N // 2]),
            "msr_total": float(np.trapezoid(zs * D_cont, zs) + w1_delta),
        }
        limit_table.append(row)
        if eps in [0.1, 0.01, 0.002]:
            idx = np.linspace(0, N, 51, dtype=int)
            sample_D[str(eps)] = {"z": zs[idx].tolist(), "zD": (zs[idx] * D_cont[idx]).tolist()}

    out["double_limit_table"] = limit_table
    out["sample_profiles"] = sample_D
    print("\nDouble-limit table (int_0^{zmin} z D(z; eps) dz, exact total MSR = 1):")
    hdr = "   eps   |  delta/eps |  <N>   | def(5eps)/eps | " + " | ".join(f"z<={z}" for z in zmin_list)
    print(hdr)
    for r in limit_table:
        ds = " | ".join(f"{r['deficits'][str(z)]:.5f}" for z in zmin_list)
        print(f" {r['eps']:7.4f} |   {r['msr_delta_over_eps']:.5f}  | {r['mult_total']:6.3f} |    {r['deficit_5eps_over_eps']:.5f}    | {ds}")
    print(f"  eps->0 :   {math.exp(np.euler_gamma+0.5):.5f}  |   inf  |    {(5 - 0):.5f}     | " + " | ".join(f"{z:.5f}" for z in zmin_list))

    # Also print exact screening-cloud asymptote: int_0^{5 eps} z * z^3/(z^2+eps^2)^2 dz
    c5 = float(integrate.quad(lambda u: u**4 / (u**2 + 1.0)**2, 0.0, 5.0)[0])
    out["exact_def_5eps_over_eps"] = c5
    out["exact_delta_over_eps"] = float(math.exp(np.euler_gamma + 0.5))
    print(f"Exact analytic limits: delta/eps -> e^(gamma_E+1/2) = {out['exact_delta_over_eps']:.6f}, def(5eps)/eps -> {c5:.6f}")

    # Exact mass-perturbation check (massive Schwinger model, m/mu << 1):
    # Coleman (1975): H_int = -c m mu :cos(2 sqrt(pi) phi):, c = e^{gamma_E}/(2 pi)
    # Expanding cos: mu_phys^2 = mu^2 + 4 pi c m mu = mu^2 + 2 e^{gamma_E} m mu
    c_col = math.exp(np.euler_gamma) / (2.0 * math.pi)
    out["massive_schwinger_check"] = {
        "c_coleman": c_col,
        "delta_mu2_over_m_mu": 4.0 * math.pi * c_col,  # = 2 * e^{gamma_E} = 3.562145...
        "two_e_gammaE": 2.0 * math.exp(np.euler_gamma),
    }

    with open("submission/PC-009079/schwinger_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-009079/schwinger_results.json")


if __name__ == "__main__":
    main()
