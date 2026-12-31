#!/usr/bin/env python3
"""
Analytical theory & scaling checks for deep mantle pond discharge across the 660 km discontinuity.
Compares exact analytical formulas against benchmark outputs from axisym_pond.
"""
import numpy as np

G = 9.81
CP = 1250.0
SEC_YR = 31557600.0
SEC_MYR = SEC_YR * 1e6

def alpha_of_d(d_km, alpha0=3e-5, scale_km=1800.0):
    return alpha0 * np.exp(-d_km / scale_km) if scale_km > 0 else alpha0

def rho_ref(d_km):
    s410 = 0.5 * (1.0 + np.tanh((d_km - 410.0) / 25.0))
    s660 = 0.5 * (1.0 + np.tanh((d_km - 660.0) / 25.0))
    return (3350.0 + 0.47*d_km)*(1-s410) + (3723.0 + 1.076*(d_km-410.0))*s410*(1-s660) + (4381.0 + 0.56*(d_km-660.0))*s660

def phase_barrier_metrics(dT=350.0, hp_km=300.0, drho660=260.0, gamma660=-2.5e6,
                          drho410=180.0, gamma410=3.0e6, B=0.0, alpha0=3e-5, alpha_scale=1800.0):
    r660 = rho_ref(660.0)
    a660 = alpha_of_d(660.0, alpha0, alpha_scale)
    dz660 = abs(gamma660) * dT / (r660 * G) # m
    bar660 = drho660 * dz660                 # kg/m^2
    th_col = r660 * a660 * dT * (1.0 - B) * hp_km * 1e3 # kg/m^2
    P660 = bar660 / th_col if th_col > 0 else np.inf
    h_crit_km = (drho660 * abs(gamma660)) / (r660**2 * G * a660 * (1.0 - B)) * 1e-3 if B < 1 else np.inf
    r410 = 3633.0
    dz410 = abs(gamma410) * dT / (r410 * G)
    boost410 = drho410 * dz410
    dT_lat660 = abs(gamma660) * drho660 * 1950.0 / (4186.5**2 * CP)
    dT_lat410 = -abs(gamma410) * drho410 * 1800.0 / (3633.0**2 * CP)
    return dict(r660=r660, a660=a660, dz660_km=dz660*1e-3, bar660=bar660, th_col=th_col,
                P660=P660, h_crit_km=h_crit_km, dz410_km=dz410*1e-3, boost410=boost410,
                dT_lat660=dT_lat660, dT_lat410=dT_lat410)

if __name__ == "__main__":
    print("=== 660 km Phase Barrier Table (hp=300 km, dT=350 K) ===")
    print(f"{'Case':28s} {'P660':>6s} {'h_crit(km)':>10s} {'dz660(km)':>9s} {'dT_L660':>8s} {'dT_L410':>8s}")
    for label, kw in [
        ("Standard (g=-2.5,dr=260,B=0)", dict()),
        ("Ghosh (g=-2.0,dr=200,B=0)",    dict(gamma660=-2.0e6, drho660=200.0)),
        ("PREM (g=-2.5,dr=389,B=0)",     dict(drho660=389.0)),
        ("Strong (g=-3.0,dr=389,B=0)",   dict(gamma660=-3.0e6, drho660=389.0)),
        ("Weak (g=-1.0,dr=260,B=0)",     dict(gamma660=-1.0e6)),
        ("Std, B=0.2",                   dict(B=0.2)),
        ("Std, B=0.4",                   dict(B=0.4)),
        ("Std, B=0.6",                   dict(B=0.6)),
        ("Std, B=0.8",                   dict(B=0.8)),
        ("Ghosh alpha=1e-5, dr=200",     dict(gamma660=-2.0e6, drho660=200.0, alpha0=1e-5, alpha_scale=0.0)),
        ("PREM alpha=1e-5, g=-3.0",      dict(gamma660=-3.0e6, drho660=389.0, alpha0=1e-5, alpha_scale=0.0)),
    ]:
        m = phase_barrier_metrics(**kw)
        print(f"{label:28s} {m['P660']:6.3f} {m['h_crit_km']:10.1f} {m['dz660_km']:9.1f} {m['dT_lat660']:8.1f} {m['dT_lat410']:8.1f}")

    print("\n=== Hadamard-Rybczynski Diapir Speed & Discharge Flux for V=15e6 km^3 (R=153 km) ===")
    V_pulse = 15e6 * 1e9 # m^3
    R = (3 * V_pulse / (4 * np.pi))**(1/3)
    print(f"Equivalent spherical radius R = {R*1e-3:.1f} km")
    for dT in [200, 300, 400, 500]:
        drho = 3600.0 * alpha_of_d(400.0) * dT
        for eta_um in [3e19, 1e20, 3e20, 1e21]:
            v_hr = (1/3) * drho * G * R**2 / eta_um
            v_myr = v_hr * SEC_YR
            t_asc = 500e3 / v_hr / SEC_MYR
            t_pass = 2 * R / v_hr / SEC_MYR
            Q_km3yr = (V_pulse * 1e-9) / (t_pass * 1e6)
            print(f"  dT={dT}K dr={drho:4.1f} eta={eta_um:.0e}: v_HR={v_myr:5.2f} m/yr  t_asc={t_asc:5.2f} Myr  t_pass={t_pass:5.2f} Myr  Q={Q_km3yr:5.1f} km3/yr")

    print("\n=== Conductive cooling / TBL growth check ===")
    for h_km in [25, 100, 180, 300]:
        t_myr = (h_km * 1e3)**2 / (np.pi * 1e-6) / SEC_MYR
        print(f"  h={h_km:3d} km -> t_cond = h^2/(pi*kappa) = {t_myr:.1f} Myr")

    print("\n=== Exact RT growth-rate formula check (compare with axisym_pond bench_mode=2) ===")
    def exact_rt_sigma(k, h1, h2, eta1, eta2, drho, g=9.81):
        x1, x2 = k*h1, k*h2
        s1, c1, s2, c2 = np.sinh(x1), np.cosh(x1), np.sinh(x2), np.cosh(x2)
        def vals(s, c, x, sgn):
            return ([s, sgn*k*c, k**2*s, sgn*k**3*c],
                    [x*c, sgn*k*(c+x*s), k**2*(2*s+x*c), sgn*k**3*(3*c+x*s)])
        fa1, fb1 = vals(s1, c1, x1, +1.0)
        fa2, fb2 = vals(s2, c2, x2, -1.0)
        M = np.array([
            [fa1[0], fb1[0], 0, 0],
            [0, 0, fa2[0], fb2[0]],
            [fa1[1], fb1[1], -fa2[1], -fb2[1]],
            [eta1*(fa1[2]+k**2*fa1[0]), eta1*(fb1[2]+k**2*fb1[0]), -eta2*(fa2[2]+k**2*fa2[0]), -eta2*(fb2[2]+k**2*fb2[0])]
        ])
        a1, b1, a2, b2 = np.linalg.solve(M, np.array([1.0, 1.0, 0.0, 0.0]))
        szz1 = (eta1/k**2)*(a1*(-fa1[3]+3*k**2*fa1[1]) + b1*(-fb1[3]+3*k**2*fb1[1]))
        szz2 = (eta2/k**2)*(a2*(-fa2[3]+3*k**2*fa2[1]) + b2*(-fb2[3]+3*k**2*fb2[1]))
        return abs(drho)*g/(szz1 - szz2)

    k1 = 3.8317059702075123 / 1e6
    for label, e1, num in [
        ("eta1=eta2=1e20 (N=128)", 1e20, 1.532929e-13),
        ("eta1=1e19,eta2=1e20 (N=128)", 1e19, 2.839047e-13),
        ("eta1=1e18,eta2=1e20 (N=96)", 1e18, 3.117787e-13),
    ]:
        ex = exact_rt_sigma(k1, 5e5, 5e5, e1, 1e20, 30.0)
        print(f"  {label:30s}: exact={ex:.6e}  num={num:.6e}  rel_err={abs(num-ex)/ex:.3e}")

    print("\n=== Two-transition pyrolite column-buoyancy check (PREM 389 = 260 post-spinel + 129 garnet, hp=300 km, dT=400 K) ===")
    m260 = phase_barrier_metrics(dT=400.0, hp_km=300.0, drho660=260.0, gamma660=-2.5e6)
    m389 = phase_barrier_metrics(dT=400.0, hp_km=300.0, drho660=389.0, gamma660=-2.5e6)
    print(f"  Thermal buoyancy column:           {m260['th_col']:.4e} kg/m^2")
    print(f"  Single post-spinel (260, -2.5):   +{m260['bar660']:.4e} kg/m^2  (P660={m260['P660']:.3f})")
    print(f"  Full PREM endothermic (389, -2.5):+{m389['bar660']:.4e} kg/m^2  (P660={m389['P660']:.3f})")
    for g_gt in (1.3e6, 1.5e6, 1.8e6):
        boost_gt = -129.0 * g_gt * 400.0 / (4381.0 * G)
        net_bar = m260["bar660"] + boost_gt
        print(f"  260 (-2.5) + 129 (+{g_gt*1e-6:.1f} MPa/K): {boost_gt:+.4e} -> net={net_bar:.4e} kg/m^2 (P_net={net_bar/m260['th_col']:.3f})")

    print("\n=== Katz (2003) anhydrous lherzolite solidus vs. lithosphere thickness (Tp0=1600 K) ===")
    P_pa, Ta_k = 0.0, 1600.0
    dd_m = 500.0
    print(f"  {'d(km)':>5s} {'P(GPa)':>7s} {'Ta(K)':>7s} {'Tsol(K)':>8s} {'Tsol-Ta(K)':>10s}")
    for i in range(0, 401):
        d_km = i * 0.5
        if i > 0:
            dm = (i - 0.5) * 0.5
            P_pa += rho_ref(dm) * G * dd_m
            Ta_k *= np.exp(alpha_of_d(dm) * G * dd_m / CP)
        if d_km in (80.0, 120.0, 160.0, 180.0, 200.0):
            Pg = P_pa * 1e-9
            Tsol_k = (1085.7 + 132.9 * Pg - 5.1 * Pg * Pg) + 273.15
            print(f"  {d_km:5.0f} {Pg:7.2f} {Ta_k:7.1f} {Tsol_k:8.1f} {Tsol_k - Ta_k:10.1f}")
