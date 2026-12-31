#!/usr/bin/env python3
"""First-principles 1D physical verification models for PC-015571 (clean version).

1. Solar luminosity-gravity scaling n_sun = d ln L_sun / d ln G:
   - Exact analytic homology across Thomson (a=0,b=0), Kramers (a=1,b=3.5),
     Teller (a=1,b=3), and mixed solar interior opacities.
   - Exact numerical Lane-Emden n=3 ODE (solved with solve_ivp + convergence check)
     matching L_nuc = L_rad with Thomson + Kramers opacity to confirm n_sun
     lies well above 4.0 once bound-free/free-free opacity is included.
2. 2-shell compressible self-gravitating Earth (3rd-order Birch-Murnaghan EOS):
   - Nominal, soft/hot mantle, and stiff mantle variants + grid convergence
     + ideal-gas n=3/2 polytrope limiting case (confirming eta_R=-1, eta_I=-2, eta_N=0).
3. 1D diffusive Budyko-Sellers / North (1975) energy-balance climate model:
   - Grid convergence N=80->160->320->640, B-sensitivity, deglaciation threshold,
     corrected reference-epoch (S_post=S_0, S_pre=S_0*(1+dG)^(n+2)) benchmark checks,
     1D nonlinear-OLR validity checks (Stefan-Boltzmann eps*sigma*T^4 lower bound &
     Simpson-Nakajima water-vapor-saturating OLR runaway bifurcation), and explicit
     time-dependent PDE relaxation confirming zero transient Snowball overshoot for dG>0.

Saves results/physics_checks.json.
"""
from __future__ import annotations
import csv, json, math
from pathlib import Path
import numpy as np
import scipy.integrate as integ
import scipy.linalg as la
import scipy.optimize as opt

OUT = Path(__file__).resolve().parent / "results"

G_SI = 6.67430e-11
M_SUN = 1.98847e30
R_SUN = 6.957e8
L_SUN = 3.828e26
K_B = 1.380649e-23
M_U = 1.6605390666e-27
A_RAD = 7.56573325e-16
C_SI = 2.99792458e8
M_EARTH = 5.972168e24
R_EARTH = 6.371e6


def solar_homology_and_lane_emden():
    # 1. Exact homology table
    hom = []
    for name, a, b, nu in [
        ("Pure Thomson (a=0, b=0, pp nu=4)", 0.0, 0.0, 4.0),
        ("Mixed solar eff (a=0.45, b=1.45, nu=3.9)", 0.45, 1.45, 3.9),
        ("Mixed solar eff (a=0.50, b=1.75, nu=3.9)", 0.50, 1.75, 3.9),
        ("Mixed solar eff (a=0.55, b=2.00, nu=4.0)", 0.55, 2.00, 4.0),
        ("Teller 1948 (a=1, b=3.0, pp nu=4)", 1.0, 3.0, 4.0),
        ("Pure Kramers (a=1, b=3.5, pp nu=4)", 1.0, 3.5, 4.0),
        ("CNO + Thomson (a=0, b=0, nu=16)", 0.0, 0.0, 16.0),
    ]:
        n_R = (nu - 4.0 - b) / (nu + 3.0 + 3.0 * a - b)
        n_L = nu - (nu + 3.0) * n_R
        n_L_chk = (4.0 + b) + (3.0 * a - b) * n_R
        assert abs(n_L - n_L_chk) < 1e-12
        hom.append({"case": name, "a": a, "b": b, "nu": nu, "n_R": n_R, "n_L": n_L})

    # 2. Lane-Emden n=3 ODE convergence check + luminosity-gravity exponent
    def solve_le3(max_step: float):
        def rhs(xi, y):
            return [y[1], -(max(0.0, y[0]) ** 3) - (2.0 / xi) * y[1]]
        ev = lambda xi, y: y[0]
        ev.terminal = True
        ev.direction = -1
        sol = integ.solve_ivp(rhs, (1e-5, 10.0), [1.0 - 1e-10 / 6.0, -1e-5 / 3.0],
                              events=ev, max_step=max_step, rtol=1e-11, atol=1e-13)
        return sol.t, np.maximum(0.0, sol.y[0]), sol.y[1]

    le_conv = []
    for ms in [0.1, 0.05, 0.02, 0.01]:
        xi, th, dth = solve_le3(ms)
        xi1 = float(xi[-1]); dth1 = float(dth[-1]); om3 = float(-(xi1**2) * dth1)
        le_conv.append({"max_step": ms, "n_pts": int(len(xi)), "xi_1": xi1, "omega_3": om3})

    xi, th, dth = solve_le3(0.01)
    xi1, dth1 = float(xi[-1]), float(dth[-1])
    W3 = 1.0 / (4.0 * np.pi * 4.0 * dth1**2)
    X, Z = 0.70, 0.018
    mu = 1.0 / (2.0 * X + 0.75 * (1.0 - X - Z) + 0.5 * Z)

    def n3_lum(G_rat: float, alpha: float, f_kr: float):
        R = alpha * R_SUN
        G = G_SI * G_rat
        rho_c = (xi1 / (3.0 * (-dth1))) * (M_SUN / (4.0 / 3.0 * np.pi * R**3))
        P_c = W3 * G * M_SUN**2 / R**4
        T_c = P_c * mu * M_U / (K_B * rho_c)
        rho = rho_c * th**3
        T = T_c * th
        r = R * (xi / xi1)
        T6 = np.maximum(0.1, T / 1e6)
        T9 = np.maximum(1e-4, T / 1e9)
        g11 = 1.0 + 0.0123 * T6**(1/3) + 0.0109 * T6**(2/3) + 0.00095 * T6
        eps_pp = 2.57e4 * (rho * 1e-3) * X * X * g11 * T9**(-2/3) * np.exp(-3.381 / T9**(1/3)) * 1e-4
        L_nuc = float(np.trapezoid(4.0 * np.pi * r**2 * rho * eps_pp, r))
        k_es = 0.02 * (1.0 + X)
        k_kr = f_kr * (4.34e20 * Z * (1.0 + X) + 3.68e18 * (1.0 - Z) * (1.0 + X)) * rho * np.maximum(1e3, T)**(-3.5)
        kap = k_es + k_kr
        dT_dr = T_c * dth * (xi1 / R)
        L_rad_prof = -16.0 * np.pi * A_RAD * C_SI * r**2 * (np.maximum(1e3, T)**3) / (3.0 * kap * np.maximum(1e-10, rho)) * dT_dr
        m_enc = -4.0 * np.pi * (R / xi1)**3 * rho_c * xi**2 * dth
        idx = int(np.argmin(np.abs(m_enc / M_SUN - 0.55)))
        return L_nuc, float(L_rad_prof[idx]), T_c, rho_c, float(k_kr[idx] / (k_es + k_kr[idx]))

    le_cases = []
    for f_kr in [0.0, 0.1, 0.3, 1.0, 100.0]:
        a1 = opt.brentq(lambda a: math.log(n3_lum(1.0, a, f_kr)[0] / n3_lum(1.0, a, f_kr)[1]), 0.4, 2.5)
        a2 = opt.brentq(lambda a: math.log(n3_lum(1.04, a, f_kr)[0] / n3_lum(1.04, a, f_kr)[1]), 0.4, 2.5)
        L1, _, Tc1, rc1, fk = n3_lum(1.0, a1, f_kr)
        L2, _, _, _, _ = n3_lum(1.04, a2, f_kr)
        le_cases.append({
            "f_kr": f_kr, "f_Kramers_at_0.55M": fk, "R_Rsun": float(a1),
            "Tc_1e7K": float(Tc1 / 1e7), "rhoc_g_cm3": float(rc1 * 1e-3),
            "n_R": float(math.log(a2 / a1) / math.log(1.04)),
            "n_L": float(math.log(L2 / L1) / math.log(1.04)),
        })

    # Verify helioseismic fuel-consumption formula across n_sun = 4.0, 5.6, 7.0
    t_table = []
    for dG in [0.03, 0.04, 0.05, 0.11]:
        for t_t in [0.073, 0.130]:
            row = {"dG": dG, "t_Myr": t_t * 1000.0}
            for n_sun in [4.0, 5.6, 7.0]:
                t_h = (4.567 - t_t) * ((1.0 + dG) ** n_sun) + t_t
                row[f"t_helio_n{n_sun}"] = float(t_h)
            t_table.append(row)

    return {"homology": hom, "lane_emden_convergence": le_conv, "lane_emden_cases": le_cases, "helio_ages": t_table}


def _bm3_P(x, K0, Kp):
    x23 = x ** (2.0 / 3.0)
    return 1.5 * K0 * (x ** (7.0 / 3.0) - x ** (5.0 / 3.0)) * (1.0 + 0.75 * (Kp - 4.0) * (x23 - 1.0))


def _bm3_rho(P, rho0, K0, Kp):
    if P <= 0.0:
        return rho0
    hi = 2.0
    while _bm3_P(hi, K0, Kp) < P:
        hi *= 1.5
    return rho0 * opt.brentq(lambda z: _bm3_P(z, K0, Kp) - P, 1.0, hi, xtol=1e-12)


def solve_earth(G_ratio=1.0, rho0_c=7050.0, K0_c=175e9, Kp_c=4.0,
                rho0_m=4010.0, K0_m=165e9, Kp_m=4.0, f_core=0.325,
                n_shells=400, ideal_gas=False):
    G = G_SI * G_ratio
    nc = int(round(n_shells * f_core))
    nm = n_shells - nc
    me = np.concatenate([np.linspace(0.0, f_core * M_EARTH, nc + 1),
                         np.linspace(f_core * M_EARTH, M_EARTH, nm + 1)[1:]])
    dm = np.diff(me)
    mm = 0.5 * (me[:-1] + me[1:])
    is_c = np.arange(n_shells) < nc
    K_poly = G_SI * R_EARTH * M_EARTH**(1.0 / 3.0) * 0.424
    rho = np.where(is_c, 11000.0, 4500.0)
    for _ in range(120):
        Ve = np.concatenate([[0.0], np.cumsum(dm / rho)])
        re = (3.0 * Ve / (4.0 * np.pi)) ** (1.0 / 3.0)
        rm = (0.5 * (re[:-1]**3 + re[1:]**3)) ** (1.0 / 3.0)
        dP = G * mm * dm / (4.0 * np.pi * rm**4)
        Pe = np.zeros(n_shells + 1)
        Pe[:-1] = np.cumsum(dP[::-1])[::-1]
        Pm = 0.5 * (Pe[:-1] + Pe[1:])
        if ideal_gas:
            rho_n = np.maximum(1.0, (Pm / K_poly) ** 0.6)
        else:
            rho_n = np.array([_bm3_rho(Pm[i], rho0_c, K0_c, Kp_c) if is_c[i] else _bm3_rho(Pm[i], rho0_m, K0_m, Kp_m) for i in range(n_shells)])
        rel = float(np.max(np.abs(rho_n - rho) / rho))
        rho = 0.5 * rho + 0.5 * rho_n
        if rel < 1e-11:
            break
    R = float(re[-1])
    I = float(np.sum(0.4 * dm * (re[1:]**5 - re[:-1]**5) / np.maximum(1e-30, re[1:]**3 - re[:-1]**3)))
    return {"R": R, "r_c_frac": float(re[nc] / R), "I": I, "MoI": I / (M_EARTH * R**2), "P_c_GPa": float(Pe[0] / 1e9), "rho_mean": float(M_EARTH / (4.0 / 3.0 * np.pi * R**3))}


def earth_check():
    variants = []
    for name, rc, Kc, rm, Km, Kp in [
        ("nominal_BM3", 7050.0, 175e9, 4010.0, 165e9, 4.0),
        ("soft_hot_mantle", 6800.0, 150e9, 3850.0, 125e9, 3.8),
        ("stiff_mantle", 7200.0, 220e9, 4150.0, 210e9, 4.2),
    ]:
        e0 = solve_earth(1.0, rc, Kc, Kp, rm, Km, Kp, n_shells=400)
        e4 = solve_earth(1.04, rc, Kc, Kp, rm, Km, Kp, n_shells=400)
        e11 = solve_earth(1.11, rc, Kc, Kp, rm, Km, Kp, n_shells=400)
        eta_R = math.log(e4["R"] / e0["R"]) / math.log(1.04)
        eta_I = math.log(e4["I"] / e0["I"]) / math.log(1.04)
        eta_N = -(2.0 + eta_I)
        variants.append({
            "name": name, "R_km": e0["R"] / 1e3, "r_c_frac": e0["r_c_frac"],
            "MoI": e0["MoI"], "P_c_GPa": e0["P_c_GPa"], "rho_mean": e0["rho_mean"],
            "eta_R": eta_R, "eta_I": eta_I, "eta_N": eta_N,
            "dN_pct_4pct": (1.04**eta_N - 1.0) * 100.0,
            "dN_pct_11pct": ((e11["I"] / e0["I"])**(-1.0) * 1.11**(-2.0) - 1.0) * 100.0,
        })
    conv = []
    for ns in [100, 200, 400, 800, 1600]:
        e0 = solve_earth(1.0, n_shells=ns)
        e4 = solve_earth(1.04, n_shells=ns)
        eI = math.log(e4["I"] / e0["I"]) / math.log(1.04)
        conv.append({"n_shells": ns, "R_km": e0["R"] / 1e3, "MoI": e0["MoI"],
                     "eta_R": math.log(e4["R"] / e0["R"]) / math.log(1.04),
                     "eta_I": eI, "eta_N": -(2.0 + eI)})
    ig0 = solve_earth(1.0, n_shells=400, ideal_gas=True)
    ig4 = solve_earth(1.04, n_shells=400, ideal_gas=True)
    ig_eR = math.log(ig4["R"] / ig0["R"]) / math.log(1.04)
    ig_eI = math.log(ig4["I"] / ig0["I"]) / math.log(1.04)
    return {"variants": variants, "convergence": conv,
            "ideal_gas_limit": {"eta_R": ig_eR, "eta_I": ig_eI, "eta_N": -(2.0 + ig_eI)}}


def solve_ebm(S_ratio=1.0, co2=280.0, N=160, A=208.9, B=2.09, D=0.649, aw=0.30, ai=0.62, Ts=-10.0, dTs=2.0, T0=14.0, S0=1361.0):
    dx = 1.0 / N; x = (np.arange(N) + 0.5) * dx; xe = np.linspace(0.0, 1.0, N + 1)
    s = 1.0 - 0.241 * (3.0 * x**2 - 1.0); s /= np.mean(s)
    Q = 0.25 * S0; dF = 5.35 * math.log(co2 / 280.0)
    k = D * (1.0 - xe**2) / dx; k[0] = 0.0
    dt = 0.2
    ab = np.zeros((3, N))
    ab[0, 1:] = -k[1:-1] / dx
    ab[1, :] = (1.0 / dt + B) + (k[:-1] + k[1:]) / dx
    ab[2, :-1] = -k[1:-1] / dx
    T = np.full(N, T0, dtype=float)
    for it in range(5000):
        al = 0.5 * (aw + ai) + 0.5 * (aw - ai) * np.tanh(np.clip((T - Ts) / dTs, -40.0, 40.0))
        rhs = T / dt + Q * S_ratio * s * (1.0 - al) - A + dF
        Tn = la.solve_banded((1, 1), ab, rhs)
        if np.max(np.abs(Tn - T)) < 1e-10:
            T = Tn
            break
        T = 0.5 * T + 0.5 * Tn
    al = 0.5 * (aw + ai) + 0.5 * (aw - ai) * np.tanh(np.clip((T - Ts) / dTs, -40.0, 40.0))
    flux = -k[1:-1] * (T[1:] - T[:-1])
    LT = np.zeros(N); LT[0] = -flux[0] / dx; LT[-1] = flux[-1] / dx; LT[1:-1] = (flux[:-1] - flux[1:]) / dx
    res = float(np.max(np.abs(Q * S_ratio * s * (1.0 - al) - (A + B * T - dF) + LT)))
    ice_f = float(np.mean(T < Ts))
    return {"T_mean": float(np.mean(T)), "T_eq": float(T[0]), "T_pole": float(T[-1]), "ice_frac": ice_f, "snowball": bool(ice_f > 0.99), "max_res": res}


def ebm_check():
    A_cal = opt.brentq(lambda a: solve_ebm(1.0, 280.0, N=160, A=a, T0=14.0)["T_mean"] - 14.0, 190.0, 230.0, xtol=1e-6)

    def scrit(co2, T_init, N=160, B=2.09, A=A_cal):
        w = solve_ebm(1.0, co2, N=N, A=A, B=B, T0=T_init)
        lo, hi = 0.70, 1.00
        for _ in range(28):
            m = 0.5 * (lo + hi)
            if solve_ebm(m, co2, N=N, A=A, B=B, T0=w["T_mean"])["snowball"]:
                lo = m
            else:
                hi = m
        return float(0.5 * (lo + hi)), w["T_mean"]

    def sdeglac(co2, N=160, B=2.09, A=A_cal):
        lo, hi = 1.00, 1.80
        for _ in range(26):
            m = 0.5 * (lo + hi)
            if solve_ebm(m, co2, N=N, A=A, B=B, T0=-60.0)["snowball"]:
                lo = m
            else:
                hi = m
        return float(0.5 * (lo + hi))

    conv = []
    sr_egsm_56 = 1.04 ** 7.6
    for N in [80, 160, 320, 640]:
        sm, tm = scrit(280.0, 14.0, N=N)
        sc, tc = scrit(950.0, 25.0, N=N)
        t_hi = solve_ebm(sr_egsm_56, 971.0, N=N, A=A_cal, T0=25.0)["T_mean"]
        conv.append({
            "N": N, "T_mod": tm, "S_crit_mod": sm, "T_cret_950": tc,
            "S_crit_cret_950": sc, "T_pre_EGSM_n5.6": t_hi,
        })

    deglac = {
        "S_deglac_mod_280": sdeglac(280.0, N=160),
        "S_deglac_745": sdeglac(745.4, N=160),
        "S_deglac_cret_950": sdeglac(950.0, N=160),
    }

    sens_B = []
    for Bv in [1.7, 2.09, 2.5]:
        ab = opt.brentq(lambda a: solve_ebm(1.0, 280.0, N=160, A=a, B=Bv, T0=14.0)["T_mean"] - 14.0, 180.0, 230.0, xtol=1e-5)
        sc, tc = scrit(950.0, 25.0, N=160, B=Bv, A=ab)
        t_post_971 = solve_ebm(1.0, 971.0, N=160, A=ab, B=Bv, T0=25.0)["T_mean"]
        t_pre_e4 = solve_ebm(1.04**6.0, 971.0, N=160, A=ab, B=Bv, T0=25.0)["T_mean"]
        t_pre_e56 = solve_ebm(1.04**7.6, 971.0, N=160, A=ab, B=Bv, T0=25.0)["T_mean"]
        sens_B.append({
            "B": Bv, "A_cal": float(ab), "T_cret_950": tc, "S_crit_cret_950": sc,
            # Corrected reference epoch S_pre = (1 + dG)^(n+2): pre-step Snowball occurs for dG < 0
            "dG_SB_pre_n4": float(sc**(1.0 / 6.0) - 1.0),
            "dG_SB_pre_n5.6": float(sc**(1.0 / 7.6) - 1.0),
            "T_post_971": t_post_971,
            "T_pre_EGSM_n4": t_pre_e4, "dT_EGSM_n4": t_post_971 - t_pre_e4,
            "T_pre_EGSM_n5.6": t_pre_e56, "dT_EGSM_n5.6": t_post_971 - t_pre_e56,
        })

    # Physical climate regime thresholds in S_pre / S_0 = (1 + dG)^(n_sun + 2)
    sc_nom = sens_B[1]["S_crit_cret_950"]
    thresholds = []
    for label, s_thr in [
        ("Pre-step Snowball (1D EBM, Cret 950 ppm)", sc_nom),
        ("1D Rad-Conv Runaway (Kopparapu+13)", 1.06),
        ("3D GCM Runaway (Leconte+13, 375 W/m2)", 1.10),
        ("3D GCM Moist Greenhouse (Wolf&Toon 15)", 1.125),
        ("3D GCM Runaway (Wolf&Toon 15)", 1.21),
    ]:
        thresholds.append({
            "regime": label, "S_pre_over_S0": float(s_thr),
            "dG_n4.0": float(s_thr**(1.0 / 6.0) - 1.0),
            "dG_n5.6": float(s_thr**(1.0 / 7.6) - 1.0),
            "dG_n7.0": float(s_thr**(1.0 / 9.0) - 1.0),
        })

    # Corrected reference epoch:
    #   Post-step (t_LB < t_t, including today): G = G_0 -> S_post = S_0 (S_ratio = 1.0)
    #   Pre-step  (t_LB >= t_t): G = G_0*(1+dG) -> S_pre = S_0 * (1 + dG)^(n_sun + 2)
    bench = []
    for tag, dG, t_myr, co2, gmst_post_obs in [
        ("EGSM_4pct_73Myr", 0.04, 73.0, 971.0, 25.3),
        ("OGSM_11pct_130Myr", 0.11, 130.0, 810.0, 30.5),
        ("GSM_5pct_130Myr", 0.05, 130.0, 810.0, 30.5),
        ("PP_step_10pct_182Myr", 0.10, 182.5, 805.0, 25.8),
        ("MP21_m10pct_145Myr", -0.10, 145.0, 745.4, 27.1),
    ]:
        fys = 1.0 / (1.0 + 0.4 * (t_myr / 4567.0))
        post_warm = solve_ebm(1.0, co2, N=160, A=A_cal, T0=25.0)
        for n_sun in [4.0, 5.6, 7.0]:
            s_pre = (1.0 + dG) ** (n_sun + 2.0)
            pre = solve_ebm(s_pre, co2, N=160, A=A_cal, T0=25.0)
            # Dynamic step from T_pre to modern S_post=1.0 (and faint-young-Sun S_post=fys)
            post_dyn = solve_ebm(1.0, co2, N=160, A=A_cal, T0=pre["T_mean"])
            post_fys = solve_ebm(fys, co2, N=160, A=A_cal, T0=pre["T_mean"])
            # Gray-body / Stefan-Boltzmann floor (zero positive water-vapor feedback)
            T_post_K = gmst_post_obs + 273.15
            dT_bb = T_post_K * (1.0 - (s_pre ** 0.25))
            bench.append({
                "tag": tag, "dG": dG, "t_Myr": t_myr, "co2_ppm": co2, "n_sun": n_sun,
                "S_pre_over_S0": float(s_pre),
                "dS_pre_pct": (s_pre - 1.0) * 100.0,
                "dF_pre_Wm2": (s_pre - 1.0) * 0.25 * 1361.0 * 0.70,
                "T_pre": pre["T_mean"],
                "T_post_warm": post_warm["T_mean"],
                "T_post_dyn": post_dyn["T_mean"],
                "dT_step_EBM_K": post_warm["T_mean"] - pre["T_mean"],
                "dT_step_blackbody_K": float(dT_bb),
                "snowball_pre": pre["snowball"],
                "ice_frac_pre": pre["ice_frac"],
                "snowball_post_dyn": post_dyn["snowball"],
                "snowball_post_fys": post_fys["snowball"],
                "exceeds_L13_1.10": bool(s_pre > 1.10),
                "exceeds_WT15_1.21": bool(s_pre > 1.21),
            })
    # High-insolation nonlinear-OLR validity checks (Stefan-Boltzmann & Simpson-Nakajima)
    SIGMA_SB = 5.670374419e-8
    Q0 = 0.25 * 1361.0

    def solve_ebm_nl(S_ratio=1.0, co2=280.0, N=160, mode="linear",
                     A=A_cal, B=2.09, eps_sb=0.6155, olr_max=300.0,
                     D=0.649, aw=0.30, ai=0.62, Ts=-10.0, dTs=2.0, T0=14.0):
        dx = 1.0 / N
        x = (np.arange(N) + 0.5) * dx
        xe = np.linspace(0.0, 1.0, N + 1)
        s = 1.0 - 0.241 * (3.0 * x**2 - 1.0)
        s /= np.mean(s)
        dF = 5.35 * math.log(co2 / 280.0)
        k = D * (1.0 - xe**2) / dx
        k[0] = 0.0
        O14 = A + B * 14.0
        dO = olr_max - O14
        if mode == "simpson_nakajima" and Q0 * S_ratio * (1.0 - aw) >= (olr_max - dF) * 0.9999:
            return {"T_mean": float("inf"), "runaway": True, "snowball": False, "converged": False}
        T = np.full(N, T0, dtype=float)
        for _ in range(80):
            u = np.clip((T - Ts) / dTs, -40.0, 40.0)
            th = np.tanh(u)
            al = 0.5 * (aw + ai) + 0.5 * (aw - ai) * th
            dal_dT = 0.5 * (aw - ai) * (1.0 - th * th) / dTs
            if mode == "linear":
                O = A + B * T - dF
                dO_dT = np.full(N, B)
            elif mode == "stefan_boltzmann":
                TK = np.maximum(50.0, T + 273.15)
                O = eps_sb * SIGMA_SB * (TK ** 4) - dF
                dO_dT = 4.0 * eps_sb * SIGMA_SB * (TK ** 3)
            elif mode == "simpson_nakajima":
                hi = T >= 14.0
                z = np.clip(B * (T - 14.0) / dO, -20.0, 50.0)
                O = np.where(hi, olr_max - dO * np.exp(-z), A + B * T) - dF
                dO_dT = np.where(hi, B * np.exp(-z), B)
            else:
                raise ValueError(mode)
            flux = -k[1:-1] * (T[1:] - T[:-1])
            LT = np.zeros(N); LT[0] = -flux[0] / dx; LT[-1] = flux[-1] / dx; LT[1:-1] = (flux[:-1] - flux[1:]) / dx
            F = Q0 * S_ratio * s * (1.0 - al) - O + LT
            res = float(np.max(np.abs(F)))
            if res < 1e-9:
                return {"T_mean": float(np.mean(T)), "T_eq": float(T[0]), "T_pole": float(T[-1]),
                        "runaway": False, "snowball": bool(np.mean(T < Ts) > 0.99), "max_res": res, "converged": True}
            ab = np.zeros((3, N))
            ab[0, 1:] = -k[1:-1] / dx
            ab[1, :] = np.maximum(1e-6, dO_dT + Q0 * S_ratio * s * dal_dT) + (k[:-1] + k[1:]) / dx
            ab[2, :-1] = -k[1:-1] / dx
            dT = la.solve_banded((1, 1), ab, F)
            step_max = float(np.max(np.abs(dT)))
            scale = min(1.0, 25.0 / step_max) if step_max > 25.0 else 1.0
            T = T + scale * dT
            if np.max(T) > 1500.0 or np.min(T) < -220.0:
                return {"T_mean": float("inf"), "runaway": True, "snowball": False, "converged": False}
        return {"T_mean": float("inf"), "runaway": True, "snowball": False, "converged": False}

    eps_sb_cal = float(opt.brentq(lambda e: solve_ebm_nl(1.0, 280.0, mode="stefan_boltzmann", eps_sb=e)["T_mean"] - 14.0, 0.4, 0.9, xtol=1e-7))
    sn_runaway = []
    for olr_m in [285.0, 300.0, 310.0]:
        for co2 in [280.0, 971.0]:
            lo, hi = 1.00, 1.45
            for _ in range(26):
                mid = 0.5 * (lo + hi)
                r = solve_ebm_nl(mid, co2, mode="simpson_nakajima", olr_max=olr_m, T0=30.0)
                if r["runaway"] or not r["converged"]:
                    hi = mid
                else:
                    lo = mid
            s_rg = float(0.5 * (lo + hi))
            dF_c = 5.35 * math.log(co2 / 280.0)
            sn_runaway.append({
                "OLR_max_Wm2": olr_m, "co2_ppm": co2,
                "S_RG_1D_EBM": s_rg,
                "S_RG_global_limit": float((olr_m - dF_c) / (Q0 * 0.70)),
                "dG_n4.0": float(s_rg**(1.0 / 6.0) - 1.0),
                "dG_n5.6": float(s_rg**(1.0 / 7.6) - 1.0),
            })

    nl_comparison = []
    t1_lin = solve_ebm_nl(1.0, 971.0, mode="linear")["T_mean"]
    t1_sb = solve_ebm_nl(1.0, 971.0, mode="stefan_boltzmann", eps_sb=eps_sb_cal)["T_mean"]
    t1_sn300 = solve_ebm_nl(1.0, 971.0, mode="simpson_nakajima", olr_max=300.0)["T_mean"]
    t1_sn310 = solve_ebm_nl(1.0, 971.0, mode="simpson_nakajima", olr_max=310.0)["T_mean"]
    for sr, lbl in [
        (1.05, "+5% S_0"), (1.10, "Leconte+13 (1.10)"), (1.15, "1.15 S_0"),
        (1.21, "Wolf&Toon 15 (1.21)"), (1.04**6.0, "EGSM n=4.0"),
        (1.04**7.6, "EGSM n=5.6"), (1.11**6.0, "OGSM n=4.0"),
    ]:
        rl = solve_ebm_nl(sr, 971.0, mode="linear")
        rsb = solve_ebm_nl(sr, 971.0, mode="stefan_boltzmann", eps_sb=eps_sb_cal)
        r300 = solve_ebm_nl(sr, 971.0, mode="simpson_nakajima", olr_max=300.0)
        r310 = solve_ebm_nl(sr, 971.0, mode="simpson_nakajima", olr_max=310.0)
        nl_comparison.append({
            "label": lbl, "S_pre_over_S0": float(sr),
            "T_pre_linear": rl["T_mean"], "dT_linear": t1_lin - rl["T_mean"],
            "T_pre_SB1D": rsb["T_mean"], "dT_SB1D": t1_sb - rsb["T_mean"],
            "T_pre_SN300": None if r300["runaway"] else r300["T_mean"],
            "dT_SN300": None if r300["runaway"] else (t1_sn300 - r300["T_mean"]),
            "runaway_SN300": bool(r300["runaway"]),
            "T_pre_SN310": None if r310["runaway"] else r310["T_mean"],
            "dT_SN310": None if r310["runaway"] else (t1_sn310 - r310["T_mean"]),
            "runaway_SN310": bool(r310["runaway"]),
        })

    # Explicit time-dependent PDE relaxation test (EGSM n=5.6 pre-step -> faint-young-Sun S_post at 73 Myr)
    N_td = 160; dx_td = 1.0 / N_td
    x_td = (np.arange(N_td) + 0.5) * dx_td; xe_td = np.linspace(0.0, 1.0, N_td + 1)
    s_td = 1.0 - 0.241 * (3.0 * x_td**2 - 1.0); s_td /= np.mean(s_td)
    dF_td = 5.35 * math.log(971.0 / 280.0)
    k_td = 0.649 * (1.0 - xe_td**2) / dx_td; k_td[0] = 0.0
    dt_td = 0.05
    ab_td = np.zeros((3, N_td))
    ab_td[0, 1:] = -k_td[1:-1] / dx_td
    ab_td[1, :] = (1.0 / dt_td + 2.09) + (k_td[:-1] + k_td[1:]) / dx_td
    ab_td[2, :-1] = -k_td[1:-1] / dx_td
    T_td = np.full(N_td, 56.76)
    for _ in range(1500):
        al_td = 0.46 - 0.16 * np.tanh(np.clip((T_td + 10.0) / 2.0, -40.0, 40.0))
        T_td = la.solve_banded((1, 1), ab_td, T_td / dt_td + Q0 * (1.04**7.6) * s_td * (1.0 - al_td) - A_cal + dF_td)
    T_pre_pole = float(T_td[-1]); T_pre_mean = float(np.mean(T_td))
    fys_73 = 1.0 / (1.0 + 0.4 * (73.0 / 4567.0))
    min_T_pole = float(np.min(T_td)); max_ice = 0.0
    for _ in range(400):
        al_td = 0.46 - 0.16 * np.tanh(np.clip((T_td + 10.0) / 2.0, -40.0, 40.0))
        T_td = la.solve_banded((1, 1), ab_td, T_td / dt_td + Q0 * fys_73 * s_td * (1.0 - al_td) - A_cal + dF_td)
        min_T_pole = min(min_T_pole, float(np.min(T_td)))
        max_ice = max(max_ice, float(np.mean(T_td < -10.0)))
    transient_check = {
        "scenario": "EGSM (+4%, 73 Myr, n=5.6, 971 ppm) -> S_post_FYS=0.9936",
        "T_pre_mean": T_pre_mean, "T_pre_pole": T_pre_pole,
        "T_final_mean": float(np.mean(T_td)), "T_final_pole": float(T_td[-1]),
        "min_T_pole_ever": min_T_pole, "max_ice_frac_ever": max_ice,
        "transient_snowball_overshoot": bool(max_ice > 0.0),
    }

    # Carbonate-silicate CO2 drawdown loophole & low-CO2 post-step Snowball threshold
    lo_c, hi_c = 1.0, 280.0
    for _ in range(28):
        mid_c = 0.5 * (lo_c + hi_c)
        if solve_ebm(1.0, mid_c, N=160, A=A_cal, T0=25.0)["snowball"]:
            lo_c = mid_c
        else:
            hi_c = mid_c
    co2_crit_post = float(0.5 * (lo_c + hi_c))
    co2_drawdown = []
    for lbl, dg_c, n_c in [
        ("+1.0% n=4.0", 0.01, 4.0), ("+1.5% n=4.0", 0.015, 4.0),
        ("+2.0% n=4.0", 0.02, 4.0), ("+3.0% n=4.0", 0.03, 4.0),
        ("EGSM +4.0% n=4.0", 0.04, 4.0), ("EGSM +4.0% n=5.6", 0.04, 5.6),
    ]:
        sr_c = (1.0 + dg_c) ** (n_c + 2.0)
        dF_sol = Q0 * 0.70 * (sr_c - 1.0)
        co2_req = 971.0 * math.exp(-dF_sol / 5.35)
        co2_drawdown.append({
            "case": lbl, "dG": dg_c, "n_sun": n_c, "S_pre_over_S0": float(sr_c),
            "dF_solar_Wm2": float(dF_sol), "co2_req_ppm": float(co2_req),
            "triggers_low_co2_post_step_snowball": bool(co2_req < co2_crit_post),
        })

    # Ice-free albedo sensitivity (aw in {0.25, 0.30, 0.35}, recalibrated to T_mod=14 C)
    albedo_sens = []
    for aw_v in [0.25, 0.30, 0.35]:
        a_aw = float(opt.brentq(lambda a: solve_ebm(1.0, 280.0, N=160, A=a, aw=aw_v, T0=14.0)["T_mean"] - 14.0, 170.0, 250.0, xtol=1e-5))
        t0_aw = solve_ebm(1.0, 971.0, N=160, A=a_aw, aw=aw_v, T0=25.0)["T_mean"]
        t4_aw = solve_ebm(1.04**6.0, 971.0, N=160, A=a_aw, aw=aw_v, T0=25.0)["T_mean"]
        t56_aw = solve_ebm(1.04**7.6, 971.0, N=160, A=a_aw, aw=aw_v, T0=25.0)["T_mean"]
        albedo_sens.append({
            "aw": aw_v, "A_cal": a_aw,
            "T_post_971": t0_aw, "dT_EGSM_n4": t0_aw - t4_aw, "dT_EGSM_n5.6": t0_aw - t56_aw,
        })

    # Stabilizing cloud-albedo bound (Wolf & Toon 2015 style)
    cloud_albedo_bound = []
    for lbl_ca, dg_ca, n_ca in [("EGSM n=4.0", 0.04, 4.0), ("EGSM n=5.6", 0.04, 5.6), ("OGSM n=4.0", 0.11, 4.0)]:
        sr_ca = (1.0 + dg_ca) ** (n_ca + 2.0)
        a_zero = 1.0 - 0.70 / sr_ca
        cloud_albedo_bound.append({
            "case": lbl_ca, "S_pre_over_S0": float(sr_ca),
            "alpha_for_zero_dF": float(a_zero),
            "dF_at_alpha_0.35_Wm2": float(Q0 * (sr_ca * 0.65 - 0.70)),
            "dF_at_alpha_0.38_Wm2": float(Q0 * (sr_ca * 0.62 - 0.70)),
        })

    # 2D Seasonal-Cycle Latitudinal EBM (North & Coakley 1979: obliquity 23.44 deg, 50m ocean mixed layer)
    N_lat_s, N_day_s = 80, 72
    dx_s = 2.0 / N_lat_s
    x_s = -1.0 + (np.arange(N_lat_s) + 0.5) * dx_s
    xe_s = np.linspace(-1.0, 1.0, N_lat_s + 1)
    phi_s = np.arcsin(np.clip(x_s, -1.0, 1.0))
    theta_s = 2.0 * np.pi * (np.arange(N_day_s) + 0.5) / N_day_s
    decl_s = np.arcsin(math.sin(math.radians(23.44)) * np.sin(theta_s))
    H0_s = np.arccos(np.clip(-np.tan(phi_s)[:, None] * np.tan(decl_s)[None, :], -1.0, 1.0))
    s2d = (4.0 / np.pi) * (H0_s * np.sin(phi_s)[:, None] * np.sin(decl_s)[None, :]
                           + np.cos(phi_s)[:, None] * np.cos(decl_s)[None, :] * np.sin(H0_s))
    s2d /= np.mean(s2d)
    C_oc = 2.1e8; dt_s = (365.25 * 86400.0) / N_day_s
    k_s = 0.649 * (1.0 - xe_s**2) / dx_s; k_s[0] = 0.0; k_s[-1] = 0.0
    ab_s = np.zeros((3, N_lat_s))
    ab_s[0, 1:] = -k_s[1:-1] / dx_s
    ab_s[1, :] = (C_oc / dt_s + 2.09) + (k_s[:-1] + k_s[1:]) / dx_s
    ab_s[2, :-1] = -k_s[1:-1] / dx_s

    def run_seasonal(S_ratio, co2_ppm, A_val, T_init=14.0, n_years=35, tol=1e-4):
        dF_s = 5.35 * math.log(co2_ppm / 280.0)
        Ts_arr = np.full(N_lat_s, T_init, dtype=float) if np.ndim(T_init) == 0 else T_init.copy()
        T_yr = np.zeros((N_day_s, N_lat_s))
        for yr_i in range(n_years):
            T_prev = Ts_arr.copy()
            for d_i in range(N_day_s):
                al_s = 0.46 - 0.16 * np.tanh(np.clip((Ts_arr + 10.0) / 2.0, -40.0, 40.0))
                Ts_arr = la.solve_banded((1, 1), ab_s, (C_oc / dt_s) * Ts_arr + Q0 * S_ratio * s2d[:, d_i] * (1.0 - al_s) - A_val + dF_s)
                T_yr[d_i] = Ts_arr
            if yr_i >= 8 and (float(np.max(np.abs(Ts_arr - T_prev))) < tol or float(np.mean(T_yr < -10.0)) > 0.999):
                break
        return float(np.mean(T_yr)), float(np.mean(T_yr < -10.0)), float(np.min(T_yr)), Ts_arr

    A_seas = float(opt.brentq(lambda a: run_seasonal(1.0, 280.0, a, 14.0, n_years=60, tol=1e-5)[0] - 14.0, 195.0, 225.0, xtol=1e-4))
    t_post_s, _, _, _ = run_seasonal(1.0, 971.0, A_seas, 25.0, n_years=80, tol=1e-5)
    t_eg4_s, _, _, _ = run_seasonal(1.04**6.0, 971.0, A_seas, 25.0, n_years=80, tol=1e-5)
    t_eg56_s, _, _, T_eg56_end = run_seasonal(1.04**7.6, 971.0, A_seas, 25.0, n_years=80, tol=1e-5)
    T_tr_s = T_eg56_end.copy(); min_T_w_tr = 999.0; max_ice_s_tr = 0.0
    dF_971_s = 5.35 * math.log(971.0 / 280.0)
    for _ in range(50):
        for d_i in range(N_day_s):
            al_s = 0.46 - 0.16 * np.tanh(np.clip((T_tr_s + 10.0) / 2.0, -40.0, 40.0))
            T_tr_s = la.solve_banded((1, 1), ab_s, (C_oc / dt_s) * T_tr_s + Q0 * fys_73 * s2d[:, d_i] * (1.0 - al_s) - A_seas + dF_971_s)
            min_T_w_tr = min(min_T_w_tr, float(np.min(T_tr_s)))
            max_ice_s_tr = max(max_ice_s_tr, float(np.mean(T_tr_s < -10.0)))
    lo_s, hi_s = 0.85, 0.96
    for _ in range(14):
        mid_s = 0.5 * (lo_s + hi_s)
        if run_seasonal(mid_s, 950.0, A_seas, 20.0, n_years=400, tol=1e-4)[1] > 0.99:
            lo_s = mid_s
        else:
            hi_s = mid_s
    seasonal_2d_check = {
        "A_cal_seasonal": A_seas,
        "S_crit_cret_950_seasonal": float(0.5 * (lo_s + hi_s)),
        "T_pre_EGSM_n4_seasonal": t_eg4_s, "dT_EGSM_n4_seasonal": t_post_s - t_eg4_s,
        "T_pre_EGSM_n5.6_seasonal": t_eg56_s, "dT_EGSM_n5.6_seasonal": t_post_s - t_eg56_s,
        "transient_EGSM_n5.6_to_FYS_min_T_winter": min_T_w_tr,
        "transient_EGSM_n5.6_to_FYS_max_seasonal_ice": max_ice_s_tr,
    }

    # 1D Moist Static Energy (MSE) EBM with Stefan-Boltzmann OLR (D_mse=0.28, RH=80%, dilute regime T<50 C)
    LV_CP = 2.5e6 / 1004.0; RH_m = 0.80; D_mse = 0.28

    def solve_mse_sb(S_ratio, co2_ppm, eps_v, T_init=22.0, N_m=120):
        dx_m = 1.0 / N_m; x_m = (np.arange(N_m) + 0.5) * dx_m; xe_m = np.linspace(0.0, 1.0, N_m + 1)
        s_m = 1.0 - 0.241 * (3.0 * x_m**2 - 1.0); s_m /= np.mean(s_m)
        dF_m = 5.35 * math.log(co2_ppm / 280.0)
        k_m = D_mse * (1.0 - xe_m**2) / dx_m; k_m[0] = 0.0
        T_m = np.full(N_m, T_init, dtype=float)
        for _ in range(100):
            u_m = np.clip((T_m + 10.0) / 2.0, -40.0, 40.0); th_m = np.tanh(u_m)
            al_m = 0.46 - 0.16 * th_m; dal_m = -0.16 * (1.0 - th_m * th_m) / 2.0
            Tc = np.clip(T_m, -80.0, 90.0)
            es = 6.112 * np.exp(17.67 * Tc / (Tc + 243.5))
            des = es * (17.67 * 243.5) / ((Tc + 243.5) ** 2)
            den = np.maximum(200.0, 1013.25 - 0.378 * es)
            qs = 0.622 * es / den; dqs = 0.622 * des * 1013.25 / (den ** 2)
            h = T_m + LV_CP * RH_m * qs; dh = 1.0 + LV_CP * RH_m * dqs
            flx = -k_m[1:-1] * (h[1:] - h[:-1])
            Lh = np.zeros(N_m); Lh[0] = -flx[0] / dx_m; Lh[-1] = flx[-1] / dx_m; Lh[1:-1] = (flx[:-1] - flx[1:]) / dx_m
            TK = np.maximum(50.0, T_m + 273.15)
            O = eps_v * SIGMA_SB * (TK ** 4) - dF_m; dO = 4.0 * eps_v * SIGMA_SB * (TK ** 3)
            Fm = Q0 * S_ratio * s_m * (1.0 - al_m) - O + Lh
            if float(np.max(np.abs(Fm))) < 1e-8:
                return float(np.mean(T_m)), float(T_m[0] - T_m[-1])
            ab_m = np.zeros((3, N_m))
            ab_m[0, 1:] = -(k_m[1:-1] / dx_m) * dh[1:]
            ab_m[1, :] = np.maximum(1e-6, dO + Q0 * S_ratio * s_m * dal_m) + ((k_m[:-1] + k_m[1:]) / dx_m) * dh
            ab_m[2, :-1] = -(k_m[1:-1] / dx_m) * dh[:-1]
            dTm = la.solve_banded((1, 1), ab_m, Fm)
            sm_m = float(np.max(np.abs(dTm)))
            T_m = T_m + (min(1.0, 15.0 / sm_m) if sm_m > 15.0 else 1.0) * dTm
        return float(np.mean(T_m)), float(T_m[0] - T_m[-1])

    eps_mse_sb = float(opt.brentq(lambda e: solve_mse_sb(1.0, 280.0, e, 14.0)[0] - 14.0, 0.4, 0.9, xtol=1e-6))
    tm_mod, g_mod = solve_mse_sb(1.0, 280.0, eps_mse_sb, 14.0)
    tm_971, g_971 = solve_mse_sb(1.0, 971.0, eps_mse_sb, 22.0)
    tm_eg4, g_eg4 = solve_mse_sb(1.04**6.0, 971.0, eps_mse_sb, 35.0)
    tm_eg56, g_eg56 = solve_mse_sb(1.04**7.6, 971.0, eps_mse_sb, 40.0)
    moist_static_energy_sb_check = {
        "D_mse": D_mse, "RH": RH_m, "eps_SB_MSE": eps_mse_sb,
        "modern_T_mean": tm_mod, "modern_eq_pole_K": g_mod,
        "EGSM_n4_T_pre": tm_eg4, "EGSM_n4_eq_pole_K": g_eg4, "EGSM_n4_dT": tm_971 - tm_eg4,
        "EGSM_n5.6_T_pre": tm_eg56, "EGSM_n5.6_eq_pole_K": g_eg56, "EGSM_n5.6_dT": tm_971 - tm_eg56,
    }

    # 1D Simpson-Nakajima nonlinear-OLR check at the high-beta_SN (4..8, 6.36) Full-fit survivors
    phanda_path = Path(__file__).resolve().parent / "data" / "PhanDA_GMSTandCO2_percentiles.csv"
    ph_rows = []
    with phanda_path.open("r", newline="") as fh:
        for row in csv.DictReader(fh):
            ph_rows.append((float(row["AverageAge"]), float(row["GMST_50"]),
                            0.5 * (float(row["GMST_84"]) - float(row["GMST_16"])),
                            float(row["CO2_50"])))
    ph_rows.sort(key=lambda r: r[0])
    ph_age = np.array([r[0] for r in ph_rows])
    ph_gmst = np.array([r[1] for r in ph_rows])
    ph_sig = np.array([r[2] for r in ph_rows])
    ph_co2 = np.array([r[3] for r in ph_rows])

    high_beta_sn_simpson_nakajima = []
    for lbl_hb, dg_hb, t_hb, n_hb in [
        ("R22_bSN4.0_n4.0",   0.034, 277.5, 4.0),
        ("R22_bSN5.0_n4.0",   0.028, 277.5, 4.0),
        ("R22_bSN6.0_n4.0",   0.024, 277.5, 4.0),
        ("R22_bSN6.36_n4.0",  0.022, 277.5, 4.0),
        ("R22_bSN6.36_n5.6",  0.022, 277.5, 5.6),
        ("R22_bSN8.0_n4.0",   0.018, 277.5, 4.0),
        ("R22_bSN8.0_n5.6",   0.018, 277.5, 5.6),
        ("PP_bSN6.36_n4.0",   0.024, 172.5, 4.0),
        ("PP_bSN6.36_n5.6",   0.024, 172.5, 5.6),
    ]:
        co2_hb = float(np.interp(t_hb, ph_age, ph_co2))
        gm_post_hb = float(np.interp(t_hb - 6.0, ph_age, ph_gmst))
        gm_pre_hb = float(np.interp(t_hb + 6.0, ph_age, ph_gmst))
        sg_post_hb = float(np.interp(t_hb - 6.0, ph_age, ph_sig))
        sg_pre_hb = float(np.interp(t_hb + 6.0, ph_age, ph_sig))
        dT_obs_hb = gm_post_hb - gm_pre_hb
        s_tot_hb = math.sqrt(sg_post_hb**2 + sg_pre_hb**2 + 25.0)
        fys_hb = 1.0 / (1.0 + 0.4 * (t_hb / 4567.0))
        sr_hb = (1.0 + dg_hb) ** (n_hb + 2.0)
        sr_fys_hb = sr_hb * fys_hb
        t0_lin_hb = solve_ebm_nl(1.0, co2_hb, mode="linear")["T_mean"]
        t1_lin_hb = solve_ebm_nl(sr_hb, co2_hb, mode="linear")["T_mean"]
        dT_lin_hb = t0_lin_hb - t1_lin_hb
        dcl_lin_hb = ((dT_lin_hb - dT_obs_hb) / s_tot_hb)**2 - ((0.0 - dT_obs_hb) / s_tot_hb)**2
        sn_entry = {
            "case": lbl_hb, "dG": dg_hb, "t_Myr": t_hb, "n_sun": n_hb,
            "co2_ppm": co2_hb, "dT_obs_K": dT_obs_hb, "sigma_tot_5K": s_tot_hb,
            "fys_factor": fys_hb, "S_pre_over_S0": float(sr_hb), "S_pre_FYS_over_S0": float(sr_fys_hb),
            "dT_linear_K": float(dT_lin_hb), "dchi2_Clim_linear": float(dcl_lin_hb),
            "simpson_nakajima": {},
        }
        for om_hb in [285.0, 300.0, 310.0]:
            r0_n = solve_ebm_nl(1.0, co2_hb, mode="simpson_nakajima", olr_max=om_hb, T0=25.0)
            r1_n = solve_ebm_nl(sr_hb, co2_hb, mode="simpson_nakajima", olr_max=om_hb, T0=25.0)
            r0_f = solve_ebm_nl(fys_hb, co2_hb, mode="simpson_nakajima", olr_max=om_hb, T0=25.0)
            r1_f = solve_ebm_nl(sr_fys_hb, co2_hb, mode="simpson_nakajima", olr_max=om_hb, T0=25.0)
            dT_n = None if (r1_n["runaway"] or not r1_n["converged"]) else float(r0_n["T_mean"] - r1_n["T_mean"])
            dcl_n = None if dT_n is None else float(((dT_n - dT_obs_hb) / s_tot_hb)**2 - ((0.0 - dT_obs_hb) / s_tot_hb)**2)
            dT_f = None if (r1_f["runaway"] or not r1_f["converged"]) else float(r0_f["T_mean"] - r1_f["T_mean"])
            dcl_f = None if dT_f is None else float(((dT_f - dT_obs_hb) / s_tot_hb)**2 - ((0.0 - dT_obs_hb) / s_tot_hb)**2)
            sn_entry["simpson_nakajima"][f"OLR_{int(om_hb)}"] = {
                "runaway_nom": bool(r1_n["runaway"] or not r1_n["converged"]),
                "dT_nom_K": dT_n, "dchi2_Clim_nom": dcl_n,
                "runaway_fys": bool(r1_f["runaway"] or not r1_f["converged"]),
                "dT_fys_K": dT_f, "dchi2_Clim_fys": dcl_f,
            }
        high_beta_sn_simpson_nakajima.append(sn_entry)

    # Coupled 1D MSE + Simpson-Nakajima OLR, cloud-albedo & CO2-drawdown bounds at beta_SN = 6.36 survivors
    D_mse_sn = 0.35

    def solve_mse_sn(S_ratio, co2_ppm, olr_max, A_mse, T_init=22.0, N_m=120):
        dx_m = 1.0 / N_m; x_m = (np.arange(N_m) + 0.5) * dx_m; xe_m = np.linspace(0.0, 1.0, N_m + 1)
        s_m = 1.0 - 0.241 * (3.0 * x_m**2 - 1.0); s_m /= np.mean(s_m)
        dF_m = 5.35 * math.log(co2_ppm / 280.0)
        k_m = D_mse_sn * (1.0 - xe_m**2) / dx_m; k_m[0] = 0.0
        O14 = A_mse + 2.09 * 14.0; dO = olr_max - O14
        if dO <= 1.0 or Q0 * S_ratio * 0.70 >= (olr_max - dF_m) * 0.9995:
            return None, None, True
        T_m = np.full(N_m, T_init, dtype=float)
        for _ in range(250):
            u_m = np.clip((T_m + 10.0) / 2.0, -40.0, 40.0); th_m = np.tanh(u_m)
            al_m = 0.46 - 0.16 * th_m; dal_m = -0.16 * (1.0 - th_m * th_m) / 2.0
            Tc = np.clip(T_m, -80.0, 85.0)
            es = 6.112 * np.exp(17.67 * Tc / (Tc + 243.5))
            des = es * (17.67 * 243.5) / ((Tc + 243.5) ** 2)
            den = np.maximum(200.0, 1013.25 - 0.378 * es)
            qs = 0.622 * es / den; dqs = 0.622 * des * 1013.25 / (den ** 2)
            h = T_m + LV_CP * RH_m * qs; dh = 1.0 + LV_CP * RH_m * dqs
            flx = -k_m[1:-1] * (h[1:] - h[:-1])
            Lh = np.zeros(N_m); Lh[0] = -flx[0] / dx_m; Lh[-1] = flx[-1] / dx_m; Lh[1:-1] = (flx[:-1] - flx[1:]) / dx_m
            hi = T_m >= 14.0; z = np.clip(2.09 * (T_m - 14.0) / dO, -20.0, 50.0)
            O = np.where(hi, olr_max - dO * np.exp(-z), A_mse + 2.09 * T_m) - dF_m
            dO_dT = np.where(hi, 2.09 * np.exp(-z), 2.09)
            Fm = Q0 * S_ratio * s_m * (1.0 - al_m) - O + Lh
            if float(np.max(np.abs(Fm))) < 1e-8:
                return float(np.mean(T_m)), float(T_m[0] - T_m[-1]), False
            ab_m = np.zeros((3, N_m))
            ab_m[0, 1:] = -(k_m[1:-1] / dx_m) * dh[1:]
            ab_m[1, :] = np.maximum(1e-6, dO_dT + Q0 * S_ratio * s_m * dal_m) + ((k_m[:-1] + k_m[1:]) / dx_m) * dh
            ab_m[2, :-1] = -(k_m[1:-1] / dx_m) * dh[:-1]
            dTm = la.solve_banded((1, 1), ab_m, Fm)
            sm_m = float(np.max(np.abs(dTm)))
            T_m = T_m + (min(1.0, 12.0 / sm_m) if sm_m > 12.0 else 1.0) * dTm
            if np.max(T_m) > 1500.0 or np.min(T_m) < -220.0:
                return None, None, True
        return None, None, True

    A_mse_sn_cal = {
        int(om_v): float(opt.brentq(lambda a: solve_mse_sn(1.0, 280.0, om_v, a, 14.0)[0] - 14.0, 205.0, 211.0, xtol=1e-5))
        for om_v in (285.0, 300.0, 310.0)
    }
    high_beta_sn_mse_sn_and_bounds = {"D_mse": D_mse_sn, "RH": RH_m, "A_mse_cal": A_mse_sn_cal, "cases": []}
    for lbl_m, dg_m, t_m in [("R22_bSN6.36", 0.022, 277.5), ("PP_bSN6.36", 0.024, 172.5)]:
        co2_m = float(np.interp(t_m, ph_age, ph_co2))
        dT_obs_m = float(np.interp(t_m - 6.0, ph_age, ph_gmst) - np.interp(t_m + 6.0, ph_age, ph_gmst))
        s_tot_m = math.sqrt(float(np.interp(t_m - 6.0, ph_age, ph_sig))**2 + float(np.interp(t_m + 6.0, ph_age, ph_sig))**2 + 25.0)
        fys_m = 1.0 / (1.0 + 0.4 * (t_m / 4567.0))
        for n_m in (4.0, 5.6):
            sr_m = (1.0 + dg_m) ** (n_m + 2.0)
            sr_f_m = sr_m * fys_m
            dF_nom = Q0 * 0.70 * (sr_m - 1.0); dF_fys = Q0 * 0.70 * (sr_f_m - 1.0)
            rec_m = {
                "case": f"{lbl_m}_n{n_m}", "dG": dg_m, "t_Myr": t_m, "n_sun": n_m, "co2_ppm": co2_m,
                "S_pre_nom": float(sr_m), "S_pre_fys": float(sr_f_m),
                "dF_nom_Wm2": float(dF_nom), "dF_fys_Wm2": float(dF_fys),
                "alpha_zero_nom": float(1.0 - 0.70 / sr_m), "alpha_zero_fys": float(1.0 - 0.70 / sr_f_m),
                "dF_at_alpha_0.38_nom_Wm2": float(Q0 * (sr_m * 0.62 - 0.70)),
                "dF_at_alpha_0.38_fys_Wm2": float(Q0 * (sr_f_m * 0.62 - 0.70)),
                "co2_req_nom_ppm": float(co2_m * math.exp(-dF_nom / 5.35)),
                "co2_req_fys_ppm": float(co2_m * math.exp(-dF_fys / 5.35)),
                "mse_simpson_nakajima": {},
            }
            for om_v in (285.0, 300.0, 310.0):
                Am = A_mse_sn_cal[int(om_v)]
                t0n, _, _ = solve_mse_sn(1.0, co2_m, om_v, Am, 22.0)
                t0f, _, _ = solve_mse_sn(fys_m, co2_m, om_v, Am, 22.0)
                t1n, _, rgn = solve_mse_sn(sr_m, co2_m, om_v, Am, 35.0)
                t1f, _, rgf = solve_mse_sn(sr_f_m, co2_m, om_v, Am, 30.0)
                dtn = None if (rgn or t1n is None) else float(t0n - t1n)
                dtf = None if (rgf or t1f is None) else float(t0f - t1f)
                rec_m["mse_simpson_nakajima"][f"OLR_{int(om_v)}"] = {
                    "runaway_nom": bool(rgn or t1n is None),
                    "dT_nom_K": dtn,
                    "dchi2_Clim_nom": None if dtn is None else float(((dtn - dT_obs_m) / s_tot_m)**2 - ((0.0 - dT_obs_m) / s_tot_m)**2),
                    "runaway_fys": bool(rgf or t1f is None),
                    "dT_fys_K": dtf,
                    "dchi2_Clim_fys": None if dtf is None else float(((dtf - dT_obs_m) / s_tot_m)**2 - ((0.0 - dT_obs_m) / s_tot_m)**2),
                }
            high_beta_sn_mse_sn_and_bounds["cases"].append(rec_m)

    # 2D Seasonal-Cycle Latitudinal EBM (23.44 deg obliquity, 50m ocean mixed layer) + Simpson-Nakajima OLR at beta_SN = 6.36
    N_lsn, N_dsn = 60, 72
    dx_sn = 2.0 / N_lsn
    x_sn = -1.0 + (np.arange(N_lsn) + 0.5) * dx_sn
    xe_sn = np.linspace(-1.0, 1.0, N_lsn + 1)
    phi_sn = np.arcsin(np.clip(x_sn, -1.0, 1.0))
    th_sn = 2.0 * np.pi * (np.arange(N_dsn) + 0.5) / N_dsn
    dec_sn = np.arcsin(math.sin(math.radians(23.44)) * np.sin(th_sn))
    H0_sn = np.arccos(np.clip(-np.tan(phi_sn)[:, None] * np.tan(dec_sn)[None, :], -1.0, 1.0))
    s2d_sn = (4.0 / np.pi) * (H0_sn * np.sin(phi_sn)[:, None] * np.sin(dec_sn)[None, :]
                              + np.cos(phi_sn)[:, None] * np.cos(dec_sn)[None, :] * np.sin(H0_sn))
    s2d_sn /= np.mean(s2d_sn)
    dt_sn = (365.25 * 86400.0) / N_dsn
    k_sn2 = 0.649 * (1.0 - xe_sn**2) / dx_sn; k_sn2[0] = 0.0; k_sn2[-1] = 0.0

    def run_seasonal_sn(S_ratio, co2_ppm, olr_max, A_val, T_init=20.0, n_years=140, tol=1e-4):
        dF_v = 5.35 * math.log(co2_ppm / 280.0)
        O14_v = A_val + 2.09 * 14.0; dO_v = olr_max - O14_v
        if Q0 * S_ratio * 0.70 >= (olr_max - dF_v) * 0.9995:
            return None, None, True
        T_v = np.full(N_lsn, T_init, dtype=float)
        T_yr_v = np.zeros((N_dsn, N_lsn))
        for yr_v in range(n_years):
            T_prev_v = T_v.copy()
            for d_i in range(N_dsn):
                al_v = 0.46 - 0.16 * np.tanh(np.clip((T_v + 10.0) / 2.0, -40.0, 40.0))
                hi_v = T_v >= 14.0
                z_v = np.clip(2.09 * (T_v - 14.0) / dO_v, -20.0, 50.0)
                O_v = np.where(hi_v, olr_max - dO_v * np.exp(-z_v), A_val + 2.09 * T_v) - dF_v
                dOdT_v = np.where(hi_v, 2.09 * np.exp(-z_v), 2.09)
                ab_v = np.zeros((3, N_lsn))
                ab_v[0, 1:] = -k_sn2[1:-1] / dx_sn
                ab_v[1, :] = (C_oc / dt_sn + dOdT_v) + (k_sn2[:-1] + k_sn2[1:]) / dx_sn
                ab_v[2, :-1] = -k_sn2[1:-1] / dx_sn
                rhs_v = (C_oc / dt_sn) * T_v + Q0 * S_ratio * s2d_sn[:, d_i] * (1.0 - al_v) - (O_v - dOdT_v * T_v)
                T_v = la.solve_banded((1, 1), ab_v, rhs_v)
                T_yr_v[d_i] = T_v
                if float(np.max(T_v)) > 400.0 or not np.all(np.isfinite(T_v)):
                    return None, None, True
            if yr_v >= 12 and float(np.max(np.abs(T_v - T_prev_v))) < tol:
                return float(np.mean(T_yr_v)), float(np.max(T_yr_v)), False
        return (None, None, True) if float(np.max(T_v)) > 200.0 else (float(np.mean(T_yr_v)), float(np.max(T_yr_v)), False)

    A_seas_sn_cal = {
        int(om_v): float(opt.brentq(lambda a: run_seasonal_sn(1.0, 280.0, om_v, a, 14.0, n_years=45, tol=1e-4)[0] - 14.0, 200.0, 215.0, xtol=1e-4))
        for om_v in (285.0, 300.0, 310.0)
    }
    high_beta_sn_seasonal_2d_sn = {"N_lat": N_lsn, "N_day": N_dsn, "A_seas_sn_cal": A_seas_sn_cal, "cases": []}
    for lbl_m, dg_m, t_m in [("R22_bSN6.36", 0.022, 277.5), ("PP_bSN6.36", 0.024, 172.5)]:
        co2_m = float(np.interp(t_m, ph_age, ph_co2))
        dT_obs_m = float(np.interp(t_m - 6.0, ph_age, ph_gmst) - np.interp(t_m + 6.0, ph_age, ph_gmst))
        s_tot_m = math.sqrt(float(np.interp(t_m - 6.0, ph_age, ph_sig))**2 + float(np.interp(t_m + 6.0, ph_age, ph_sig))**2 + 25.0)
        fys_m = 1.0 / (1.0 + 0.4 * (t_m / 4567.0))
        for n_m in (4.0, 5.6):
            sr_m = (1.0 + dg_m) ** (n_m + 2.0); sr_f_m = sr_m * fys_m
            rec_s = {"case": f"{lbl_m}_n{n_m}", "dG": dg_m, "t_Myr": t_m, "n_sun": n_m, "seasonal_2d_sn": {}}
            for om_v in (285.0, 300.0, 310.0):
                As = A_seas_sn_cal[int(om_v)]
                t0n, _, _ = run_seasonal_sn(1.0, co2_m, om_v, As, 22.0, n_years=80, tol=1e-4)
                t0f, _, _ = run_seasonal_sn(fys_m, co2_m, om_v, As, 22.0, n_years=80, tol=1e-4)
                t1n, mxn, rgn = run_seasonal_sn(sr_m, co2_m, om_v, As, 35.0, n_years=160, tol=1e-4)
                t1f, mxf, rgf = run_seasonal_sn(sr_f_m, co2_m, om_v, As, 30.0, n_years=140, tol=1e-4)
                dtn = None if (rgn or t1n is None) else float(t0n - t1n)
                dtf = None if (rgf or t1f is None) else float(t0f - t1f)
                rec_s["seasonal_2d_sn"][f"OLR_{int(om_v)}"] = {
                    "runaway_nom": bool(rgn or t1n is None), "dT_nom_K": dtn, "Tmax_summer_nom_C": mxn,
                    "dchi2_Clim_nom": None if dtn is None else float(((dtn - dT_obs_m) / s_tot_m)**2 - ((0.0 - dT_obs_m) / s_tot_m)**2),
                    "runaway_fys": bool(rgf or t1f is None), "dT_fys_K": dtf, "Tmax_summer_fys_C": mxf,
                    "dchi2_Clim_fys": None if dtf is None else float(((dtf - dT_obs_m) / s_tot_m)**2 - ((0.0 - dT_obs_m) / s_tot_m)**2),
                }
            high_beta_sn_seasonal_2d_sn["cases"].append(rec_s)

    return {
        "A_cal": float(A_cal),
        "modern": solve_ebm(1.0, 280.0, N=160, A=A_cal, T0=14.0),
        "convergence": conv,
        "deglaciation": deglac,
        "B_sensitivity": sens_B,
        "albedo_sensitivity": albedo_sens,
        "cloud_albedo_bound": cloud_albedo_bound,
        "regime_thresholds": thresholds,
        "benchmarks": bench,
        "nonlinear_validity": {
            "eps_SB_cal": eps_sb_cal,
            "dOLR_dT_SB_at_14C_Wm2K": float(4.0 * eps_sb_cal * SIGMA_SB * (287.15 ** 3)),
            "simpson_nakajima_runaway_thresholds": sn_runaway,
            "co2_971_comparison": nl_comparison,
            "high_beta_sn_simpson_nakajima": high_beta_sn_simpson_nakajima,
            "high_beta_sn_mse_sn_and_bounds": high_beta_sn_mse_sn_and_bounds,
            "high_beta_sn_seasonal_2d_sn": high_beta_sn_seasonal_2d_sn,
            "transient_pde_relaxation": transient_check,
            "seasonal_2d_check": seasonal_2d_check,
            "moist_static_energy_sb_check": moist_static_energy_sb_check,
            "co2_crit_post_step_snowball_ppm": co2_crit_post,
            "co2_crit_dF_vs_280_Wm2": float(5.35 * math.log(co2_crit_post / 280.0)),
            "co2_drawdown_loophole": co2_drawdown,
        },
    }


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    res = {
        "solar": solar_homology_and_lane_emden(),
        "earth": earth_check(),
        "ebm": ebm_check(),
    }
    (OUT / "physics_checks.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print("Saved results/physics_checks.json")
    print("Solar LE n=3 cases:", [(c["f_kr"], round(c["n_L"], 3)) for c in res["solar"]["lane_emden_cases"]])
    print("Earth BM3 nominal eta_R/I/N:", round(res["earth"]["variants"][0]["eta_R"], 4), round(res["earth"]["variants"][0]["eta_I"], 4), round(res["earth"]["variants"][0]["eta_N"], 4))
    print("Earth ideal-gas limit:", {k: round(v, 6) for k, v in res["earth"]["ideal_gas_limit"].items()})
    print("EBM B-sensitivity:", res["ebm"]["B_sensitivity"])
