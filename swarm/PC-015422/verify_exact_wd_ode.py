"""Independent exact-Weber-Davis-coupled ODE cross-check for PC-015422.

Bypasses the fast algebraic lever-arm approximation in disk_wind_evolution.py by solving
the full trans-magnetosonic Weber-Davis equations (weber_davis.py) directly at every ODE
evaluation, confirming that the algebraic integrator reproduces exact-WD B_{p,crit} at
gamma=1.05, T_BL=10 kK, alpha=0.05 (monopole, strict enthalpy cap) to within 1.6-2.8%.

Run: python3 verify_exact_wd_ode.py
Expected runtime: ~4 min on 1 CPU core.
"""
from __future__ import annotations

import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import disk_wind_evolution as dwe
import ionization_nimhd as ion
import weber_davis as wd


def exact_wd_rA(gam: float, f_rot: float, th0: float, rhs_over_vK: float, cache: dict, s_exp: float = 2.0) -> float:
    """Solve sigma0 / u0(sigma0) = rhs_over_vK via exact Weber-Davis fixed-point refinement."""
    rig = wd.solve_rigid_field_wind(gam, s_exp, f_rot, th0)
    if not rig.get("success"):
        return 1.0
    u0_rig = rig["u0_vK0"]
    sig = u0_rig * rhs_over_vK
    if u0_rig / np.sqrt(max(sig, 1e-30)) >= 0.99:
        return 1.0
    init = cache.get("init")
    for _ in range(3):
        sol = wd.solve_weber_davis(gam, s_exp, f_rot, th0, sig, init=init)
        if not sol["success"]:
            sol = wd.solve_weber_davis(gam, s_exp, f_rot, th0, sig, init=None)
        if not sol["success"]:
            return np.nan
        init = (sol["x0"], sol["M0"])
        sig_new = sol["u0_vK0"] * rhs_over_vK
        if abs(sig_new - sig) / max(sig, 1e-30) < 1e-4:
            cache["init"] = init
            return float(sol["rA_r0"])
        sig = sig_new
    cache["init"] = init
    return float(sol["rA_r0"])


def integrate_exact_wd(sc_name: str | dict, B_G: float, gam: float = 1.05, T_BL: float = 10000.0,
                       en_cut: bool = True, s_exp: float = 2.0,
                       I_E_over_I_pres: float | None = None) -> tuple[float, int, int]:
    """Integrate (M_D, J_D, J_E) using RK2 midpoint and exact Weber-Davis r_A at every step."""
    init = dwe.scenario_initial_state(sc_name, I_E_over_I_pres=I_E_over_I_pres)
    sc = init["sc"]
    R = init["R_BL"]
    IE = init["I_E"]
    MD = init["M_D0"]
    JD = init["J_D0"]
    JE = init["J_E0"]
    OmK = init["Om_K_BL"]
    vK = np.sqrt(dwe.G_N * dwe.M_E / R)
    l_in = np.sqrt(dwe.G_N * dwe.M_E * R)
    rD_dec = 0.25 * dwe.G_N * dwe.M_E * 28.0 * ion.M_P / (3.0 * ion.K_B * 4000.0)
    a02 = gam * ion.K_B * T_BL / (28.0 * ion.M_P)
    th0 = a02 / vK**2
    h0 = th0 / (gam - 1.0)
    cache: dict = {}
    n_ok, n_fb = 0, 0

    def deriv(MD_l: float, JD_l: float, JE_l: float) -> tuple[float, float, float]:
        nonlocal n_ok, n_fb
        rD = (JD_l / MD_l) ** 2 / (dwe.G_N * dwe.M_E)
        OmD = np.sqrt(dwe.G_N * dwe.M_E / rD**3)
        Mdot = 0.05 * 0.25 * OmD * MD_l
        OmE = max(JE_l / IE, 0.0)
        f = min(OmE / OmK, 0.999)
        dp = wd.bead_on_wire_barrier(f)
        if h0 <= dp or OmE <= 0.0:
            return -Mdot, -Mdot * l_in, Mdot * l_in
        L_BL = 0.5 * Mdot * R**2 * max(OmK - OmE, 0.0) ** 2
        Mw = min(0.5 * Mdot, L_BL / (h0 * vK**2))
        rhs_vK = (B_G**2 * R**2) / (Mw * vK)
        rA = exact_wd_rA(gam, f, th0, rhs_vK, cache, s_exp=s_exp)
        if np.isfinite(rA):
            n_ok += 1
        else:
            n_fb += 1
            rA = 1.0
        rA = min(rA, dwe.R_HILL_RE / sc["R_BL_RE"])
        if en_cut and rA > 1.0:
            rA = min(rA, max(1.0, (T_BL / 1600.0) ** (1.0 / (s_exp * (gam - 1.0)))))
        tau = Mw * OmE * (rA * R) ** 2
        return -Mdot, -Mdot * l_in, Mdot * l_in - tau

    t, dt = 0.0, 2.0 * 3600.0
    while t < 2000.0 * 3600.0:
        rD = (JD / MD) ** 2 / (dwe.G_N * dwe.M_E)
        if rD > rD_dec or MD <= dwe.M_L:
            break
        k1 = deriv(MD, JD, JE)
        h_s = min(dt, 0.02 * MD / abs(k1[0]), 0.02 * JD / abs(k1[1]))
        if abs(k1[2]) > 0.0 and JE > 0.0:
            h_s = min(h_s, 0.02 * JE / abs(k1[2]))
        k2 = deriv(MD + 0.5 * h_s * k1[0], JD + 0.5 * h_s * k1[1], max(JE + 0.5 * h_s * k1[2], 0.0))
        MD += h_s * k2[0]
        JD += h_s * k2[1]
        JE = max(JE + h_s * k2[2], 0.0)
        t += h_s
    return float((JD + JE) / dwe.L_EM), n_ok, n_fb


def main() -> None:
    t0 = time.time()
    print("=== Exact-Weber-Davis-coupled ODE cross-check (gamma=1.05, 10 kK, alpha=0.05, monopole, enthalpy cap) ===")
    for sc, B_alg_kG in [("cuk_stewart", 159.0), ("half_earths", 153.0), ("synestia", 136.0)]:
        B1 = B_alg_kG * 1e3
        B2 = B_alg_kG * 0.96 * 1e3
        L1, ok1, fb1 = integrate_exact_wd(sc, B1, 1.05, 10000.0, True)
        L2, ok2, fb2 = integrate_exact_wd(sc, B2, 1.05, 10000.0, True)
        B_est = B1 + (1.0 - L1) * (B2 - B1) / (L2 - L1)
        L_ver, ok3, fb3 = integrate_exact_wd(sc, B_est, 1.05, 10000.0, True)
        print(
            f"  {sc:12s}: alg B_crit={B_alg_kG:5.1f} kG (exact-WD L_end={L1:.4f}) | "
            f"exact-WD B_crit={B_est/1e3:5.1f} kG ({(B_est/1e3 - B_alg_kG)/B_alg_kG*100:+.2f}%, "
            f"L_end={L_ver:.4f}, wd_ok={ok1+ok2+ok3}, fb={fb1+fb2+fb3})"
        )
    L_s3, ok_s3, fb_s3 = integrate_exact_wd("cuk_stewart", 654.0e3, 1.05, 10000.0, True, s_exp=3.0)
    print(f"  cuk_stewart s=3 (g=1.05) at alg B_crit=654.0 kG: exact-WD L_end={L_s3:.4f} (wd_ok={ok_s3}, fb={fb_s3})")
    for rbl, B_alg in [(1.50, 73.7), (1.75, 61.7)]:
        sc_i = dict(dwe.IMPACT_SCENARIOS["cuk_stewart"])
        sc_i["R_BL_RE"] = rbl
        L_i, ok_i, fb_i = integrate_exact_wd(sc_i, B_alg * 1e3, 1.15, 10000.0, True, s_exp=2.0)
        print(f"  cuk_stewart R_BL={rbl:.2f} (g=1.15, s=2) at alg B_crit={B_alg:.1f} kG: exact-WD L_end={L_i:.4f} (wd_ok={ok_i}, fb={fb_i})")
    print("=== Present-Earth inertia (I_E = 1.0 I_pres) exact-WD cross-check (alpha=0.05, monopole, enthalpy cap) ===")
    for sc, gam, en_c, B_alg in [
        ("cuk_stewart", 1.15, False, 134.8),
        ("half_earths", 1.15, False, 129.9),
        ("cuk_stewart", 1.05, True,  172.7),
    ]:
        L_p, ok_p, fb_p = integrate_exact_wd(sc, B_alg * 1e3, gam, 10000.0, en_c, s_exp=2.0, I_E_over_I_pres=1.0)
        print(f"  {sc:12s} I=1.0*Ip (g={gam:.2f}) at alg B_crit={B_alg:5.1f} kG: exact-WD L_end={L_p:.4f} (wd_ok={ok_p}, fb={fb_p})")
    print("=== Lock & Stewart two-zone inertia I_LS(R_BL) exact-WD cross-check (gamma=1.15, 10 kK, monopole) ===")
    for sc, rbl, B_alg in [("cuk_stewart", 1.15, 128.4), ("half_earths", 1.50, 90.7), ("synestia", 1.75, 78.0)]:
        sc_t = dict(dwe.IMPACT_SCENARIOS[sc]); sc_t["R_BL_RE"] = rbl
        I_ls = dwe.ls_twozone_inertia_ratio(rbl)
        L_ls, ok_ls, fb_ls = integrate_exact_wd(sc_t, B_alg * 1e3, 1.15, 10000.0, False, s_exp=2.0, I_E_over_I_pres=I_ls)
        print(f"  {sc:12s} R_BL={rbl:.2f} I_LS={I_ls:.3f} at alg B_crit={B_alg:5.1f} kG: exact-WD L_end={L_ls:.4f} (wd_ok={ok_ls}, fb={fb_ls})")
    print(f"Done in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
