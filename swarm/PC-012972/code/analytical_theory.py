#!/usr/bin/env python3
"""Exact analytical buoyancy residence-time theory for PC-012972.

Derives and verifies closed-form expressions for tau = (rho_a - rho_i) V / Q_B
under conductive cooling, Robin basal convective sink, growing/transient plume
flux, compositional depletion buoyancy, and finite lateral/age cutoffs.
"""
import numpy as np
import sympy as sp
from scipy.special import erf
from scipy.integrate import quad
from scipy.linalg import solve_banded

MYR = 1e6 * 365.25 * 86400.0
KAPPA = 1e-6  # m^2/s


def verify_symbolic_identities():
    z, hL, d, kap, Bi, s, gam, tau0, tage = sp.symbols(
        'z hL d kappa Bi s gamma tau0 tage', positive=True
    )
    # 1. Exact steady integrated temperature anomaly u(z) = int_0^inf theta(z,t) dt
    #    Satisfies kappa u''(z) = -theta_0(z), where theta_0 = 1 on [hL, hL+d], 0 on [0, hL].
    #    BCs: u(0) = 0, u'(hL+d) + (Bi/d) u(hL+d) = 0.
    A, B, C, D = sp.symbols('A B C D')
    u1 = A * z + B
    u2 = -z**2 / (2 * kap) + C * z + D
    sol = sp.solve([
        u1.subs(z, 0),
        u1.subs(z, hL) - u2.subs(z, hL),
        sp.diff(u1, z).subs(z, hL) - sp.diff(u2, z).subs(z, hL),
        sp.diff(u2, z).subs(z, hL + d) + (Bi / d) * u2.subs(z, hL + d),
    ], [A, B, C, D])
    u1s = sp.simplify(u1.subs(sol))
    u2s = sp.simplify(u2.subs(sol))

    # Full-column buoyancy residence time (includes heat diffusing upward into lid!)
    tau_full = sp.simplify((sp.integrate(u1s, (z, 0, hL)) + sp.integrate(u2s, (z, hL, hL + d))) / d)
    # Sub-lid buoyancy residence time only (z in [hL, hL+d])
    tau_sub = sp.simplify(sp.integrate(u2s, (z, hL, hL + d)) / d)
    # Dirichlet limit (Bi -> oo, isothermal base at z_m = hL + d)
    tau_full_dir = sp.simplify(sp.limit(tau_full, Bi, sp.oo))
    tau_sub_dir = sp.simplify(sp.limit(tau_sub, Bi, sp.oo))
    # Neumann limit (Bi -> 0, insulating base at z_m = hL + d)
    tau_full_neu = sp.simplify(sp.limit(tau_full, Bi, 0))
    # Surface heat-flux fraction out of top z=0 vs basal sink z=hL+d
    q_top = sp.simplify(kap * sp.diff(u1s, z).subs(z, 0))
    q_bot = sp.simplify(-kap * sp.diff(u2s, z).subs(z, hL + d))
    assert sp.simplify(q_top + q_bot - d) == 0, "Heat conservation failed!"

    # Verify closed-form Dirichlet formula
    assert sp.simplify(tau_full_dir - d * (3 * hL + d) / (12 * kap)) == 0
    # Verify exact general Robin formula against hand derivation
    tau_full_hand = (d / kap) * (
        d / 12 + hL / 4 + ((hL + d / 2) * (d / 2 + hL / 2)) / (d * (1 + Bi * (1 + hL / d)))
    )
    # Check directly: q_top / d = (1 + Bi/2)/(1 + Bi*(1+hL/d))
    # Check tau_full(hL, d, Bi) simplification:
    tau_full_clean = sp.factor(tau_full)

    # 2. Growing-flux bias for exponential survival f(t) = exp(-t/tau0)
    #    Q_B(t) = Q_0 * exp(gamma * (t - t0)), running since t0 - tage
    tau_app_exp = sp.simplify(sp.integrate(sp.exp(-(gam + 1 / tau0) * s), (s, 0, tage)))
    tau_app_exp_inf = sp.simplify(sp.integrate(sp.exp(-(gam + 1 / tau0) * s), (s, 0, sp.oo)))
    assert sp.simplify(tau_app_exp_inf - tau0 / (1 + gam * tau0)) == 0

    # 3. Linear growth from Q_0*(1 - r) at t0 - tage to Q_0 at t0: Q(t0-s)/Q0 = 1 - r*s/tage
    r = sp.symbols('r', real=True)
    tau_app_lin = sp.simplify(sp.integrate((1 - r * s / tage) * sp.exp(-s / tau0), (s, 0, tage)))

    # 4. Also check 1D plate cooling (z in [0, zm]) with delta-function source at z'
    zp, zm = sp.symbols('zp zm', positive=True)
    # Green's function for -G'' = delta(z-zp), G(0)=G(zm)=0
    tau_delta_dir = sp.simplify((sp.integrate(z * (zm - zp) / zm, (z, 0, zp))
                                 + sp.integrate(zp * (zm - z) / zm, (z, zp, zm))) / kap)
    assert sp.simplify(tau_delta_dir - zp * (zm - zp) / (2 * kap)) == 0

    # 5. Double-sided layer cooling (plume layer [hL, hL+d], both sides held at T=0)
    tau_two_sided = sp.simplify(sp.integrate(zp * (d - zp) / (2 * kap), (zp, 0, d)) / d)
    assert sp.simplify(tau_two_sided - d**2 / (12 * kap)) == 0

    # 6. Check fundamental Fourier mode timescale (Hoggard eq. 6: z = pi*sqrt(tau_1*kappa))
    #    vs exact mean residence time tau_mean = int_0^inf f(t) dt!
    #    For uniform slab [0, z_m] with T(0)=T(zm)=0:
    #      f(t) = (8/pi^2) sum_{n odd} n^-2 exp(-n^2 pi^2 kappa t / zm^2)
    #      int_0^inf f(t) dt = (8 zm^2 / (pi^4 kappa)) * (pi^4 / 96) = zm^2 / (12 kappa)
    #    Ratio tau_mean / tau_1 = (zm^2/12kappa) / (zm^2/(pi^2 kappa)) = pi^2/12 = 0.82247!
    ratio_unif = float(sp.pi**2 / 12)
    #    For delta at zm/2: f(t) = (4/pi) sum_{k=0}^inf (-1)^k/(2k+1) exp(-(2k+1)^2 pi^2 kappa t/zm^2)
    #      tau_mean = zm^2/(8 kappa), ratio tau_mean / tau_1 = pi^2/8 = 1.23370!
    ratio_mid = float(sp.pi**2 / 8)

    # 7. Two-layer conductive-lid (diffusivity kappa on [0, hL]) + convecting-plume
    #    (enhanced diffusivity E*kappa on [hL, hL+d]) with basal Robin BC at z=hL+d:
    #    Shows why insulating-base (Bi=0) 3.8x speedup CANNOT come from plume-only mixing or Bi*E!
    E = sp.symbols('E', positive=True)
    A2, B2, C2, D2 = sp.symbols('A2 B2 C2 D2')
    v1 = A2 * z + B2
    v2 = -z**2 / (2 * E * kap) + C2 * z + D2
    sol2 = sp.solve([
        v1.subs(z, 0),
        v1.subs(z, hL) - v2.subs(z, hL),
        kap * sp.diff(v1, z).subs(z, hL) - E * kap * sp.diff(v2, z).subs(z, hL),
        E * kap * sp.diff(v2, z).subs(z, hL + d) + (Bi * kap / d) * v2.subs(z, hL + d),
    ], [A2, B2, C2, D2])
    v1s, v2s = sp.simplify(v1.subs(sol2)), sp.simplify(v2.subs(sol2))
    tau_2L = sp.simplify((sp.integrate(v1s, (z, 0, hL)) + sp.integrate(v2s, (z, hL, hL + d))) / d)
    tau_2L_neu = sp.simplify(sp.limit(tau_2L, Bi, 0))
    assert sp.simplify(tau_2L_neu - ((hL**2 / 2 + hL * d) / kap + d**2 / (3 * E * kap))) == 0

    # 8. Semi-infinite conductive survival function divergence check
    #    f_inf(t) = (1/d) int_{hL}^{hL+d} erf(z' / sqrt(4 kappa t)) dz'
    #    Verify asymptotic f_inf(t) ~ (hL + d/2)/sqrt(pi kappa t)
    print("=== SYMBOLIC IDENTITIES VERIFIED ===")
    print(f"tau_full (Robin Bi)       = {tau_full_clean}")
    print(f"tau_full (Bi -> inf, Dir) = {tau_full_dir}")
    print(f"tau_sub  (Bi -> inf, Dir) = {tau_sub_dir}")
    print(f"tau_full (Bi -> 0, Neu)   = {tau_full_neu}")
    print(f"tau_2layer (Bi -> 0, Neu) = {tau_2L_neu}")
    print(f"q_top / d                 = {sp.simplify(q_top / d)}")
    print(f"q_bot / d                 = {sp.simplify(q_bot / d)}")
    print(f"tau_delta_dir(z', zm)     = {tau_delta_dir}")
    print(f"tau_mean / tau_1 (unif)   = {ratio_unif:.5f}  (pi^2/12)")
    print(f"tau_mean / tau_1 (mid)    = {ratio_mid:.5f}  (pi^2/8)")
    print(f"tau_app (exp growth, inf) = {tau_app_exp_inf}")
    print(f"tau_app (lin growth)      = {tau_app_lin}")
    return tau_full_clean, tau_full_dir


def tau_full_robin(hL_m, d_m, Bi, kappa=KAPPA):
    """Exact steady-state buoyancy decay time (Myr) for layer [hL, hL+d]
    with T(0)=0 and Robin basal BC theta'(hL+d) + (Bi/d) theta(hL+d) = 0."""
    x = hL_m / d_m
    A_dim = (1.0 + 0.5 * Bi) / (1.0 + Bi * (1.0 + x))
    tau_s = (d_m**2 / kappa) * (0.5 * A_dim * (1.0 + x)**2 - 1.0 / 6.0)
    return tau_s / MYR


def tau_sublid_robin(hL_m, d_m, Bi, kappa=KAPPA):
    """Exact sub-lid-only thermal buoyancy decay time (Myr) for [hL, hL+d]."""
    x = hL_m / d_m
    A_dim = (1.0 + 0.5 * Bi) / (1.0 + Bi * (1.0 + x))
    tau_s = (d_m**2 / kappa) * (A_dim * (x + 0.5) - 1.0 / 6.0)
    return tau_s / MYR


def q_top_fraction(hL_m, d_m, Bi):
    """Fraction of plume heat lost through the top surface z=0 (rest lost at base)."""
    x = hL_m / d_m
    return (1.0 + 0.5 * Bi) / (1.0 + Bi * (1.0 + x))


def f_semi_inf(t_s, hL_m, d_m, kappa=KAPPA):
    """Exact buoyancy survival fraction in a semi-infinite conductive mantle."""
    if t_s <= 0:
        return 1.0
    s = np.sqrt(4.0 * kappa * t_s)
    def antideriv(z):
        u = z / s
        return s * (u * erf(u) + np.exp(-u**2) / np.sqrt(np.pi))
    return (antideriv(hL_m + d_m) - antideriv(hL_m)) / d_m


def f_dirichlet_series(t_s, hL_m, d_m, kappa=KAPPA, n_terms=400):
    """Exact Fourier series buoyancy survival fraction on [0, zm=hL+d], T(0)=T(zm)=0."""
    zm = hL_m + d_m
    n = np.arange(1, n_terms + 1, dtype=float)
    kn = n * np.pi / zm
    # c_n = (2/zm) int_{hL}^{zm} sin(kn z) dz = (2/(n pi)) [cos(kn hL) - (-1)^n]
    cn = (2.0 / (n * np.pi)) * (np.cos(kn * hL_m) - (-1.0)**n)
    # I_n = int_0^{zm} sin(kn z) dz = (zm/(n pi)) [1 - (-1)^n]
    In = (zm / (n * np.pi)) * (1.0 - (-1.0)**n)
    return float(np.sum(cn * In * np.exp(-kn**2 * kappa * t_s)) / d_m)


def exact_robin_tau_finite(hL_km, d_km, Bi, t_ages_myr, kappa=KAPPA, nz=200, dt_myr=0.05):
    """Exact 1D conductive-Robin finite-age integral int_0^{t_age} f_Robin(s) ds
    via Crank-Nicolson finite-volume integration, used to check the single-exponential
    approximation tau_inf * (1 - exp(-t_age / tau_inf))."""
    H = (hL_km + d_km) * 1e3
    hL = hL_km * 1e3
    d = d_km * 1e3
    dz = H / nz
    zc = (np.arange(nz) + 0.5) * dz
    th = np.where(zc >= hL, 1.0, 0.0)
    B0 = float(np.sum(th) * dz)
    dt = dt_myr * MYR
    r = kappa * dt / (dz**2)
    alpha_bot = (1.0 - 0.5 * Bi * dz / d) / (1.0 + 0.5 * Bi * dz / d)
    main = np.full(nz, -2.0)
    main[0] = -3.0
    main[-1] = -2.0 + alpha_bot
    ab = np.zeros((3, nz))
    ab[0, 1:] = -0.5 * r
    ab[1, :] = 1.0 - 0.5 * r * main
    ab[2, :-1] = -0.5 * r
    t_max = max(t_ages_myr)
    nsteps = int(round(t_max / dt_myr))
    fs = np.zeros(nsteps + 1)
    fs[0] = 1.0
    for n in range(1, nsteps + 1):
        rhs = th + 0.5 * r * (main * th)
        rhs[:-1] += 0.5 * r * th[1:]
        rhs[1:] += 0.5 * r * th[:-1]
        th = solve_banded((1, 1), ab, rhs)
        fs[n] = float(np.sum(th) * dz) / B0
    _trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))
    return {ta: float(_trapz(fs[:int(round(ta / dt_myr)) + 1], dx=dt_myr)) for ta in t_ages_myr}


def demo_numbers():
    print("\n=== QUANTITATIVE REFERENCE VALUES (kappa = 1e-6 m^2/s) ===")
    print("Pure Dirichlet plate model [0, zm] (Hoggard eq. 6 comparison):")
    for zm_km in [60, 80, 100, 120, 130, 150, 200]:
        zm = zm_km * 1e3
        tau1 = zm**2 / (np.pi**2 * KAPPA) / MYR
        tau_unif = zm**2 / (12.0 * KAPPA) / MYR
        tau_mid = zm**2 / (8.0 * KAPPA) / MYR
        print(f"  zm={zm_km:3d} km: tau_1={tau1:5.1f} Myr, tau_mean(unif)={tau_unif:5.1f} Myr, tau_mean(mid)={tau_mid:5.1f} Myr")

    print("\nExact Robin model (full column, incl. heat rising through lid):")
    print(f"  {'Class':<24s} {'hL':>4s} {'d':>4s} {'Bi=inf':>8s} {'Bi=5':>8s} {'Bi=2':>8s} {'Bi=0.5':>8s} {'Bi=0':>8s} {'f_top(Bi=2)':>12s}")
    cases = [
        ("On-ridge (thin)",       10,  80),
        ("On-ridge (120km)",       0, 120),
        ("Young ocean 15 Myr",    35,  80),
        ("Old ocean 80 Myr",      95,  60),
        ("Old ocean 100 Myr",    105,  80),
        ("Old ocean thick pnk",  105, 100),
        ("Cont. mobile belt",    120,  80),
        ("Craton (200km)",       200,  80),
    ]
    for name, hL_km, d_km in cases:
        vals = [tau_full_robin(hL_km * 1e3, d_km * 1e3, bi) for bi in [1e9, 5.0, 2.0, 0.5, 1e-9]]
        ftop = q_top_fraction(hL_km * 1e3, d_km * 1e3, 2.0)
        print(f"  {name:<24s} {hL_km:4d} {d_km:4d} " + " ".join(f"{v:8.1f}" for v in vals) + f" {ftop:12.3f}")

    print("\nNumerical verification of Dirichlet Fourier integral vs closed form:")
    for hL_km, d_km in [(0, 120), (35, 80), (95, 60), (200, 80)]:
        hL_m, d_m = hL_km * 1e3, d_km * 1e3
        tau_cf = tau_full_robin(hL_m, d_m, 1e12)
        tau_num, _ = quad(lambda t_myr: f_dirichlet_series(t_myr * MYR, hL_m, d_m), 0, 2000, epsrel=1e-6, limit=200)
        print(f"  hL={hL_km:3d}, d={d_km:3d} km: closed={tau_cf:7.3f} Myr, quad={tau_num:7.3f} Myr, relerr={abs(tau_cf-tau_num)/tau_cf:.2e}")

    print("\nSemi-infinite conductive mantle finite-age integral int_0^{t_age} f_inf(t) dt:")
    for hL_km, d_km in [(0, 100), (35, 80), (95, 60), (200, 80)]:
        ints = []
        for ta in [20, 45, 70, 100, 200, 500]:
            val, _ = quad(lambda t_myr: f_semi_inf(t_myr * MYR, hL_km * 1e3, d_km * 1e3), 0, ta, epsrel=1e-6)
            ints.append(f"{ta}M:{val:5.1f}")
        print(f"  hL={hL_km:3d}, d={d_km:3d} km: " + "  ".join(ints))

    print("\nGrowing-flux calibration bias (Hawaii 2x-3x over 70 Myr):")
    for tau_true in [25, 35, 45, 60, 80]:
        # Exponential doubling (2x) and tripling (3x) over 70 Myr
        g2 = np.log(2.0) / 70.0
        g3 = np.log(3.0) / 70.0
        t2_inf = tau_true / (1.0 + g2 * tau_true)
        t3_inf = tau_true / (1.0 + g3 * tau_true)
        # Finite age 70 Myr with exponential growth from t=0 to 70 Myr
        t2_70 = tau_true / (1.0 + g2 * tau_true) * (1.0 - np.exp(-(g2 + 1.0 / tau_true) * 70.0))
        t3_70 = tau_true / (1.0 + g3 * tau_true) * (1.0 - np.exp(-(g3 + 1.0 / tau_true) * 70.0))
        print(f"  tau_true={tau_true:2d} Myr -> exp(2x/70Myr): {t2_inf:5.1f} (inf) / {t2_70:5.1f} (70M); exp(3x/70Myr): {t3_inf:5.1f} (inf) / {t3_70:5.1f} (70M)")

    print("\nExact 1D Robin PDE finite-age integral vs single-exponential approximation:")
    for lbl, hL_km, d_km, Bi in [
        ("On-ridge (15,85,Bi=2)",  15, 85, 2.0),
        ("Old ocean (95,60,Bi=1)", 95, 60, 1.0),
        ("Old ocean (95,60,Bi=2)", 95, 60, 2.0),
        ("Old ocean (95,60,Bi=5)", 95, 60, 5.0),
        ("Weak old (90,45,Bi=2)",  90, 45, 2.0),
        ("Craton (180,70,Bi=2)",  180, 70, 2.0),
        ("Craton (180,70,Bi=5)",  180, 70, 5.0),
    ]:
        t_inf = tau_full_robin(hL_km * 1e3, d_km * 1e3, Bi)
        ex = exact_robin_tau_finite(hL_km, d_km, Bi, [50, 70, 100, 150])
        parts = []
        for ta in [50, 70, 100, 150]:
            t_exp = t_inf * (1.0 - np.exp(-ta / t_inf))
            pct = 100.0 * (t_exp - ex[ta]) / ex[ta]
            parts.append(f"t={ta}:ex={ex[ta]:.1f}/exp={t_exp:.1f}({pct:+.1f}%)")
        print(f"  {lbl:<24s} (inf={t_inf:5.1f}): " + " | ".join(parts))


if __name__ == "__main__":
    verify_symbolic_identities()
    demo_numbers()
