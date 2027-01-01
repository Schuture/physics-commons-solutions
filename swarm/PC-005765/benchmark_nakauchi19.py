"""Benchmark #1: Reproduce Nakauchi, Omukai & Susa (2019, arXiv:1904.08336)
Figs. 3 & 8 one-zone primordial collapse (with vs without thermal Li photoionization,
and with vs without Li), plus conservation & ODE-tolerance checks.
"""
from __future__ import annotations
import json
import numpy as np
from scipy.integrate import solve_ivp
import chemistry_nimhd as cn

# Approximate Fig. 1 temperature-density track of Nakauchi+2019 (Omukai 2000/2012 runaway collapse)
_LOG_NH = np.array([0.0, 2.0, 4.0, 6.0, 8.0, 9.5, 10.5, 12.0, 14.0, 15.5, 16.5, 18.0, 19.0, 20.0])
_LOG_T  = np.array([2.40, 2.75, 2.30, 2.55, 2.85, 3.00, 3.08, 3.12, 3.22, 3.28, 3.22, 3.45, 3.70, 3.95])


def T_of_nH(nH: float) -> float:
    return float(10.0 ** np.interp(np.log10(nH), _LOG_NH, _LOG_T))


def tau_cia_of_nH(nH: float, T: float) -> float:
    """Order-of-magnitude H2 CIA continuum optical depth of Jeans core (reaches ~1 near n_H~1e16 cm^-3,
    and ~1e-2 near 1e14 cm^-3 — matches Nakauchi+2019 Sec. 3.1 where thermal Li photoionization kicks in
    at n_H >= 1e14 cm^-3 and core becomes thick at n_H >= 1e16 cm^-3!).
    """
    return float((nH / 1.0e16) ** 1.0 * (T / 1900.0) ** 2.0)


def _rhs_and_jac(nH: float, T: float, tau: float, include_thermal_photo: bool, include_li: bool):
    kf, kr = cn.rate_coeffs(T, tau_cont=tau, include_thermal_photo=include_thermal_photo,
                            include_li=include_li, include_reverse=True)
    rho = nH * (1.0 + 4.0 * cn.Y_HE) * cn.M_H
    t_col = np.sqrt(3.0 * np.pi / (32.0 * cn.G_CONST * rho))
    n_rxn = len(cn.REACTIONS)
    rf_pref = np.array([kf[r] * (nH ** (len(cn._RXN_R[r]) - 1)) * t_col for r in range(n_rxn)])
    kr_pref = np.array([kr[r] * (nH ** (len(cn._RXN_P[r]) - 1)) * t_col for r in range(n_rxn)])
    rxn_r = cn._RXN_R
    rxn_p = cn._RXN_P

    def rhs(s, y):
        dy = np.zeros(cn.NSPEC, dtype=float)
        for r in range(n_rxn):
            ri = rxn_r[r]; pi = rxn_p[r]
            rf = rf_pref[r]
            for i in ri: rf *= y[i]
            rr = kr_pref[r]
            for i in pi: rr *= y[i]
            net = rf - rr
            for i in ri: dy[i] -= net
            for i in pi: dy[i] += net
        return dy

    def jac(s, y):
        J = np.zeros((cn.NSPEC, cn.NSPEC), dtype=float)
        for r in range(n_rxn):
            ri = rxn_r[r]; pi = rxn_p[r]
            nr = len(ri); np_ = len(pi)
            if rf_pref[r] != 0.0:
                for a in range(nr):
                    j = ri[a]
                    d = rf_pref[r]
                    for b in range(nr):
                        if b != a: d *= y[ri[b]]
                    for i in ri: J[i, j] -= d
                    for i in pi: J[i, j] += d
            if kr_pref[r] != 0.0:
                for a in range(np_):
                    j = pi[a]
                    d = kr_pref[r]
                    for b in range(np_):
                        if b != a: d *= y[pi[b]]
                    for i in ri: J[i, j] += d
                    for i in pi: J[i, j] -= d
        return J

    return rhs, jac


def run_onezone(include_thermal_photo: bool = True, include_li: bool = True,
                rtol: float = 1e-8) -> dict:
    y = np.zeros(cn.NSPEC, dtype=float)
    y[cn.IDX["H2"]] = 1.0e-3
    y[cn.IDX["H+"]] = 3.0e-5
    y[cn.IDX["H"]] = 1.0 - 2*y[cn.IDX["H2"]] - y[cn.IDX["H+"]]
    y[cn.IDX["He"]] = cn.Y_HE
    y[cn.IDX["D"]] = cn.Y_D
    if include_li:
        y[cn.IDX["Li+"]] = cn.Y_LI
        y[cn.IDX["Li"]] = 0.0
    y[cn.IDX["e"]] = y[cn.IDX["H+"]] + y[cn.IDX["Li+"]]

    # Integrate in ln(n_H) from 1e2 to 1e20 cm^-3 in 0.25-dex steps (midpoint T, nH, tau; exact Jacobian)
    s_grid = np.linspace(np.log(1e2), np.log(1e20), 73)
    Y_hist = np.zeros((cn.NSPEC, len(s_grid)), dtype=float)
    Y_hist[:, 0] = y
    atol_vec = np.full(cn.NSPEC, 1e-24)
    atol_vec[cn.IDX["H"]] = 1e-16
    atol_vec[cn.IDX["H2"]] = 1e-16
    atol_vec[cn.IDX["He"]] = 1e-17
    for k in range(len(s_grid) - 1):
        s0, s1 = s_grid[k], s_grid[k + 1]
        nH_mid = float(np.exp(0.5 * (s0 + s1)))
        T_mid = T_of_nH(nH_mid)
        tau_mid = tau_cia_of_nH(nH_mid, T_mid)
        rhs, jac = _rhs_and_jac(nH_mid, T_mid, tau_mid, include_thermal_photo, include_li)
        sol = solve_ivp(rhs, (0.0, s1 - s0), y, method="Radau", jac=jac,
                        rtol=rtol, atol=atol_vec)
        if not sol.success:
            # Retry once with slightly relaxed rtol when stiffness exceeds 1e16 (t_chem << 1e-16 t_col)
            sol = solve_ivp(rhs, (0.0, s1 - s0), y, method="Radau", jac=jac,
                            rtol=max(rtol, 1e-7), atol=np.maximum(atol_vec, 1e-22))
        if not sol.success:
            sol = solve_ivp(rhs, (0.0, s1 - s0), y, method="BDF", jac=jac,
                            rtol=max(rtol, 1e-6), atol=np.maximum(atol_vec, 1e-21))
        assert sol.success, f"ODE failed at log10 nH={np.log10(nH_mid):.2f}: {sol.message}"
        y = np.maximum(sol.y[:, -1], 0.0)
        Y_hist[:, k + 1] = y
    nH_arr = np.exp(s_grid)
    Y = Y_hist

    # Conservation audit across entire trajectory
    H_t = Y[0] + 2*Y[1] + Y[3] + 2*Y[4] + 3*Y[5] + Y[6] + Y[10] + Y[13]
    He_t = Y[7] + Y[8]
    D_t = Y[9] + Y[10] + Y[11]
    Li_t = Y[12] + Y[13] + Y[14]
    q_t = np.dot(cn.CHARGE, Y)
    cons = {
        "max_H_err": float(np.max(np.abs(H_t - 1.0))),
        "max_He_err": float(np.max(np.abs(He_t - cn.Y_HE) / cn.Y_HE)),
        "max_D_err": float(np.max(np.abs(D_t - cn.Y_D) / cn.Y_D)),
        "max_Li_err": float(np.max(np.abs(Li_t - cn.Y_LI) / cn.Y_LI)) if include_li else 0.0,
        "max_q_err": float(np.max(np.abs(q_t))),
    }
    return {"nH": nH_arr, "Y": Y, "cons": cons}


def main():
    import time
    t0 = time.time()
    r_full = run_onezone(True, True, rtol=1e-8); print(f"[+{time.time()-t0:.1f}s] full(1e-8) ok", flush=True)
    r_noth = run_onezone(False, True, rtol=1e-7); print(f"[+{time.time()-t0:.1f}s] no_thermal(1e-7) ok", flush=True)
    r_noli = run_onezone(True, False, rtol=1e-7); print(f"[+{time.time()-t0:.1f}s] no_li(1e-7) ok", flush=True)
    r_rt6  = run_onezone(True, True, rtol=1e-6); print(f"[+{time.time()-t0:.1f}s] full(1e-6) ok", flush=True)
    r_rt9  = run_onezone(True, True, rtol=1e-9); print(f"[+{time.time()-t0:.1f}s] full(1e-9) ok", flush=True)

    print("=== Conservation audit (Nakauchi+2019 full, rtol=1e-8) ===")
    print(" ", r_full["cons"])
    ye_full = r_full["Y"][cn.IDX["e"]]
    ye_noth = r_noth["Y"][cn.IDX["e"]]
    ye_noli = r_noli["Y"][cn.IDX["e"]]
    ye_rt6  = r_rt6["Y"][cn.IDX["e"]]
    ye_rt9  = r_rt9["Y"][cn.IDX["e"]]
    print(f"ODE rtol 1e-6 vs 1e-8 max rel diff in y_e = {np.max(np.abs(ye_rt6 - ye_full)/np.maximum(ye_full, 1e-30)):.3e}")
    print(f"ODE rtol 1e-8 vs 1e-9 max rel diff in y_e = {np.max(np.abs(ye_rt9 - ye_full)/np.maximum(ye_full, 1e-30)):.3e}")

    print("\n=== Benchmark vs Nakauchi+2019 Fig. 2b & Fig. 3 (selected log10 n_H) ===")
    print(f"  {'log nH':>6s} {'T[K]':>6s} {'y_e(Full)':>10s} {'y_e(NoTh)':>10s} {'Full/NoTh':>9s} {'y_e(NoLi)':>10s} {'y_Li+':>10s} {'y_H+':>10s} {'y_H3+':>10s} {'y_H2':>7s}")
    nH = r_full["nH"]
    for lg in (4, 8, 10, 12, 14, 15, 16, 17, 18, 19, 20):
        i = int(np.argmin(np.abs(np.log10(nH) - lg)))
        T = T_of_nH(nH[i])
        rat = ye_full[i] / max(ye_noth[i], 1e-40)
        print(f"  {lg:6d} {T:6.0f} {ye_full[i]:10.2e} {ye_noth[i]:10.2e} {rat:9.1f}x {ye_noli[i]:10.2e} {r_full['Y'][cn.IDX['Li+'],i]:10.2e} {r_full['Y'][cn.IDX['H+'],i]:10.2e} {r_full['Y'][cn.IDX['H3+'],i]:10.2e} {r_full['Y'][cn.IDX['H2'],i]:7.3f}")

    print("\n=== Diffusivities vs Nakauchi+2019 Fig. 8 (B_0 = 1e-6 G, B = B0 * n_H^{2/3}) ===")
    print(f"  {'log nH':>6s} {'B[G]':>9s} {'eta_O':>10s} {'eta_H':>10s} {'eta_AD':>10s} {'Rm(lJ)':>10s}")
    for lg in (4, 8, 10, 12, 14, 16, 18):
        i = int(np.argmin(np.abs(np.log10(nH) - lg)))
        T = T_of_nH(nH[i])
        B = 1e-6 * nH[i]**(2.0/3.0)
        eta = cn.compute_nimhd_diffusivities(nH[i], T, B, r_full["Y"][:, i])
        rho = nH[i]*(1+4*cn.Y_HE)*cn.M_H
        mu = (1+4*cn.Y_HE)/(r_full["Y"][0,i]+r_full["Y"][1,i]+cn.Y_HE)
        lJ = np.sqrt(np.pi * cn.K_B * T / (cn.G_CONST * mu * cn.M_H * rho))
        t_col = np.sqrt(3*np.pi/(32*cn.G_CONST*rho))
        rm_lJ = (lJ**2 / t_col) / (eta["eta_O"] + eta["eta_AD"])
        print(f"  {lg:6d} {B:9.2e} {eta['eta_O']:10.2e} {eta['eta_H']:10.2e} {eta['eta_AD']:10.2e} {rm_lJ:10.2e}")

    # Save JSON checkpoint
    out = {
        "cons_full": r_full["cons"],
        "log10_nH": np.log10(nH).tolist(),
        "T": [T_of_nH(x) for x in nH],
        "y_e_full": ye_full.tolist(),
        "y_e_no_thermal": ye_noth.tolist(),
        "y_e_no_li": ye_noli.tolist(),
        "y_Lip_full": r_full["Y"][cn.IDX["Li+"]].tolist(),
        "y_Hp_full": r_full["Y"][cn.IDX["H+"]].tolist(),
        "y_H3p_full": r_full["Y"][cn.IDX["H3+"]].tolist(),
        "y_H2_full": r_full["Y"][cn.IDX["H2"]].tolist(),
        "rtol_diff_max": float(np.max(np.abs(ye_rt6 - ye_full)/np.maximum(ye_full, 1e-30))),
    }
    import os
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "benchmark_nakauchi19.json")
    json.dump(out, open(out_path, "w"), indent=2)


if __name__ == "__main__":
    main()
