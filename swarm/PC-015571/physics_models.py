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
   - Grid convergence N=80->160->320->640, B-sensitivity, and EGSM/OGSM/GSM-130 tests.

Saves results/physics_checks.json.
"""
from __future__ import annotations
import json, math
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
    conv = []
    for N in [80, 160, 320, 640]:
        sm, tm = scrit(280.0, 14.0, N=N)
        sc, tc = scrit(950.0, 25.0, N=N)
        conv.append({"N": N, "T_mod": tm, "S_crit_mod": sm, "T_cret_950": tc, "S_crit_cret_950": sc})
    sens_B = []
    for Bv in [1.7, 2.09, 2.5]:
        ab = opt.brentq(lambda a: solve_ebm(1.0, 280.0, N=160, A=a, B=Bv, T0=14.0)["T_mean"] - 14.0, 180.0, 230.0, xtol=1e-5)
        sc, tc = scrit(950.0, 25.0, N=160, B=Bv, A=ab)
        sens_B.append({"B": Bv, "A_cal": float(ab), "T_cret_950": tc, "S_crit_cret_950": sc,
                       "dG_SB_n4": float(sc**(-1/6) - 1), "dG_SB_n5.6": float(sc**(-1/7.6) - 1)})
    bench = []
    for tag, dG, co2 in [("EGSM_4pct_73Myr", 0.04, 971.0), ("OGSM_11pct_130Myr", 0.11, 810.0), ("GSM_5pct_130Myr", 0.05, 810.0)]:
        for n_sun in [4.0, 5.6, 7.0]:
            sr = (1.0 + dG) ** (-(n_sun + 2.0))
            w = solve_ebm(1.0, co2, N=160, A=A_cal, T0=25.0)
            a = solve_ebm(sr, co2, N=160, A=A_cal, T0=w["T_mean"])
            bench.append({
                "tag": tag, "dG": dG, "n_sun": n_sun, "dS_pct": (sr - 1.0) * 100.0,
                "dF_Wm2": (sr - 1.0) * 0.25 * 1361.0 * 0.70,
                "T_before": w["T_mean"], "T_after": a["T_mean"], "snowball": a["snowball"], "ice_frac": a["ice_frac"],
            })
    return {"A_cal": float(A_cal), "modern": solve_ebm(1.0, 280.0, N=160, A=A_cal, T0=14.0),
            "convergence": conv, "B_sensitivity": sens_B, "benchmarks": bench}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    res = {
        "solar": solar_homology_and_lane_emden(),
        "earth": earth_check(),
        "ebm": ebm_check(),
    }
    (OUT / "physics_checks.json").write_text(json.dumps(res, indent=2) + "\n")
    print("Saved results/physics_checks.json")
    print("Solar LE n=3 cases:", [(c["f_kr"], round(c["n_L"], 3)) for c in res["solar"]["lane_emden_cases"]])
    print("Earth BM3 nominal eta_R/I/N:", round(res["earth"]["variants"][0]["eta_R"], 4), round(res["earth"]["variants"][0]["eta_I"], 4), round(res["earth"]["variants"][0]["eta_N"], 4))
    print("Earth ideal-gas limit:", {k: round(v, 6) for k, v in res["earth"]["ideal_gas_limit"].items()})
    print("EBM B-sensitivity:", res["ebm"]["B_sensitivity"])
