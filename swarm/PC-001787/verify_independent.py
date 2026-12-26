#!/usr/bin/env python3
"""Independent verification script for PC-001787:
Cross-checks our Numba solver against scipy DOP853 (rtol=1e-13, atol=1e-18)
and mpmath 50-digit arithmetic (plus non-algebraic rho_R*a^4 conservation check)."""
import json, math
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
import lqc_core as lc

def check_dop853_vs_numba():
    cal = lc.calibrate_model(2, 1.0, 55.564)
    V0, pe, m_S = cal['V0'], cal['phi_end'], cal['m_eff']
    # Test 1: Isotropic bounce IC with om_RB = 0.06 (near Starobinsky W_inst!)
    omR = 0.06
    def V(p): return 0.25 * V0 * (1.0 - math.exp(-math.sqrt(2.0/3.0) * p))**2
    def dV(p): e = math.exp(-math.sqrt(2.0/3.0) * p); return 0.5 * V0 * math.sqrt(2.0/3.0) * (1.0 - e) * e
    def rhs_iso(t, y):
        N, phi, dphi, rR = y
        rho = 0.5 * dphi * dphi + V(phi) + rR
        H = math.sqrt(max(0.0, (rho / 3.0) * (1.0 - rho / lc.RHO_C)))
        return [H, dphi, -3.0 * H * dphi - dV(phi), -4.0 * H * rR]
    # Note: integrate in b right around bounce first!
    def rhs_b(t, y):
        N, phi, dphi, rR, b = y
        H = math.sin(2.0 * lc.LAM * b) / (2.0 * lc.GL)
        return [H, dphi, -3.0 * H * dphi - dV(phi), -4.0 * H * rR, -0.5 * lc.GAMMA_BI * (dphi*dphi + (4.0/3.0)*rR)]
    sol_b = solve_ivp(rhs_b, [0.0, 1.0], [0.0, 0.0, math.sqrt(2*(1-omR)*lc.RHO_C), omR*lc.RHO_C, lc.B_BOUNCE],
                      method='DOP853', rtol=1e-13, atol=1e-18)
    # Check rho_R * e^(4N) conservation AND constraint conservation
    rRa4_drift = abs(sol_b.y[3, -1] * math.exp(4.0 * sol_b.y[0, -1]) - omR * lc.RHO_C) / (omR * lc.RHO_C)
    b_f = sol_b.y[4, -1]
    rg = 3.0 * math.sin(lc.LAM * b_f)**2 / lc.GL**2
    rm = 0.5 * sol_b.y[2, -1]**2 + V(sol_b.y[1, -1]) + sol_b.y[3, -1]
    c_rel = abs(rg - rm) / rm
    # Continue to end of inflation via algebraic H
    def ev_eps1(t, y):
        N, phi, dphi, rR = y
        rho = 0.5*dphi*dphi + V(phi) + rR
        H2 = (rho/3.0)*(1.0 - rho/lc.RHO_C)
        dH = -0.5*(dphi*dphi + (4.0/3.0)*rR)*(1.0 - 2.0*rho/lc.RHO_C)
        return -dH/H2 - 1.0
    ev_eps1.direction = 0.0
    sol_2 = solve_ivp(rhs_iso, [1.0, 5e7], sol_b.y[:4, -1], events=[ev_eps1],
                      method='DOP853', rtol=1e-13, atol=1e-18)
    N_pre_sp = float(sol_2.y_events[0][0, 0])
    phi_i_sp = float(sol_2.y_events[0][0, 1])
    N_tot_sp = float(sol_2.y_events[0][1, 0])  # [0]=start of inflation, [1]=end of inflation (later events are reheating oscillations!)
    r_nb = lc.integrate_iso(0.0, math.sqrt(2*(1-omR)*lc.RHO_C), omR*lc.RHO_C, 0.0, True, 2, 1.0, V0, pe, 0.0, 1e-13)
    # Test 2: Exact Bianchi-I bounce IC (x_frac = 0.90, S = 0.5)
    xB, yB, _, _ = lc.bounce_xy_from_ratio(0.90, 0.0)
    d12, d13 = lc.d_from_sigQ2(xB / lc.GL**2, 0.5)
    h1, h2, h3 = lc.solve_hbar_bounce(d12, d13)
    def rhs_bi(t, y):
        N, phi, dphi, h1, h2, h3 = y
        s1, s2, s3 = math.sin(h1), math.sin(h2), math.sin(h3)
        c1, c2, c3 = math.cos(h1), math.cos(h2), math.cos(h3)
        H = (math.sin(h1+h2) + math.sin(h2+h3) + math.sin(h3+h1)) / (6.0 * lc.GL)
        dd12, dd13, dd23 = h2-h1, h3-h1, h3-h2
        mat = -0.5 * lc.GL * dphi * dphi
        inv = 0.5 / lc.GL
        return [H, dphi, -3.0*H*dphi - dV(phi),
                inv*(dd12*(s1+s3)*c2 + dd13*(s1+s2)*c3) + mat,
                inv*(dd23*(s2+s1)*c3 - dd12*(s2+s3)*c1) + mat,
                inv*(-dd13*(s3+s2)*c1 - dd23*(s3+s1)*c2) + mat]
    sol_bi = solve_ivp(rhs_bi, [0.0, 1.5], [0.0, 0.0, math.sqrt(2*yB*lc.RHO_C), h1, h2, h3],
                       method='DOP853', rtol=1e-13, atol=1e-18)
    cas_drift = abs((sol_bi.y[5,-1]-sol_bi.y[3,-1])*math.exp(3*sol_bi.y[0,-1]) - d13) / d13
    s1, s2, s3 = [math.sin(sol_bi.y[k,-1]) for k in (3,4,5)]
    rg_bi = (s1*s2 + s2*s3 + s3*s1) / lc.GL**2
    rm_bi = 0.5*sol_bi.y[2,-1]**2 + V(sol_bi.y[1,-1])
    c_bi = abs(rg_bi - rm_bi) / max(rg_bi, rm_bi, 3*float(lc.sigQ2_from_d(sol_bi.y[4,-1]-sol_bi.y[3,-1], sol_bi.y[5,-1]-sol_bi.y[3,-1])))
    # Test 3: mpmath 50-digit check of the bounce step t in [0, 0.5] (kinetic+rad, omR=0.06)
    mp.mp.dps = 50
    lam_m = mp.sqrt(mp.sqrt(3) * mp.mpf('0.2375') / 2)
    gam_m = mp.mpf('0.2375')
    gl_m = gam_m * lam_m
    rc_m = 3 / gl_m**2
    V0_m = mp.mpf(repr(V0))
    def f_mp(t, y):
        N, phi, dphi, rR, b = y
        H = mp.sin(2*lam_m*b)/(2*gl_m)
        e = mp.exp(-mp.sqrt(mp.mpf(2)/3)*phi)
        dVp = mp.mpf('0.5')*V0_m*mp.sqrt(mp.mpf(2)/3)*(1-e)*e
        return [H, dphi, -3*H*dphi - dVp, -4*H*rR, -mp.mpf('0.5')*gam_m*(dphi**2 + mp.mpf(4)/3*rR)]
    # Classic RK4 with tiny step dt=0.0005 -> O(dt^4) ~ 1e-14
    ym = [mp.mpf(0), mp.mpf(0), mp.sqrt(2*(1-mp.mpf(repr(omR)))*rc_m), mp.mpf(repr(omR))*rc_m, mp.pi/(2*lam_m)]
    dt = mp.mpf('0.001')
    for _ in range(1000):
        k1 = f_mp(0, ym)
        k2 = f_mp(0, [ym[i]+dt/2*k1[i] for i in range(5)])
        k3 = f_mp(0, [ym[i]+dt/2*k2[i] for i in range(5)])
        k4 = f_mp(0, [ym[i]+dt*k3[i] for i in range(5)])
        ym = [ym[i] + dt/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]) for i in range(5)]
    mp_C = abs(3*mp.sin(lam_m*ym[4])**2/gl_m**2 - (ym[2]**2/2 + mp.mpf('0.25')*V0_m*(1-mp.exp(-mp.sqrt(mp.mpf(2)/3)*ym[1]))**2 + ym[3])) / (ym[2]**2/2 + ym[3])
    mp_rRa4 = abs(ym[3]*mp.exp(4*ym[0]) - mp.mpf(repr(omR))*rc_m) / (mp.mpf(repr(omR))*rc_m)
    mp_diff_phi = abs(float(ym[1]) - sol_b.y[1, -1])

    out = dict(
        iso_rad_Npre_DOP853=N_pre_sp, iso_rad_Npre_Numba=float(r_nb[1]),
        iso_rad_phi_i_DOP853=phi_i_sp, iso_rad_phi_i_Numba=float(r_nb[9]),
        iso_rad_Ntot_DOP853=N_tot_sp, iso_rad_Ntot_Numba=float(r_nb[3]),
        iso_rad_Ntot_diff=abs(N_tot_sp - float(r_nb[3])),
        iso_rad_rRa4_drift=rRa4_drift, iso_rad_C_rel_t1=c_rel,
        BI_S05_cas_drift_t15=cas_drift, BI_S05_C_rel_t15=c_bi,
        mpmath_C_rel_t1=float(mp_C), mpmath_rRa4_drift_t1=float(mp_rRa4),
        mpmath_vs_DOP853_phi_t1=mp_diff_phi)
    print(json.dumps(out, indent=2))
    with open('submission/PC-001787/independent_checks.json', 'w') as f:
        json.dump(out, f, indent=2)

if __name__ == '__main__':
    check_dop853_vs_numba()
