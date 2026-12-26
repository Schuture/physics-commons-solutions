"""Finite-range diagnostics for Sec. 4. Raw harmonics retain the linear pulse contribution."""

from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hhg_solver as hs


def main() -> None:
    t0 = time.time()
    out: dict = {}

    # 1. Clean damped Kohn analytic cross-check with T_ss = 600 (residual transient ~ e^{-30} < 1e-13)
    omega = 0.5
    gamma = 0.05
    Mmat = np.array([[gamma - 1j * omega, 1.0], [-1.0, gamma - 1j * omega]])
    Jv = (2.0 / (2.0 * np.pi)) * np.linalg.solve(Mmat, np.array([1.0, 0.0]))
    T_ss = 600.0
    N_ss = 60000
    t_ss = np.linspace(0.0, T_ss, N_ss, endpoint=False)
    dt_ss = t_ss[1] - t_ss[0]
    y = np.zeros(2)
    def rhs_d(t, yv):
        return np.array([(2.0 / (2.0 * np.pi)) * np.cos(omega * t) - yv[1] - gamma * yv[0],
                         yv[0] - gamma * yv[1]])
    Jx_a = np.zeros(N_ss); Jy_a = np.zeros(N_ss)
    for m in range(N_ss):
        Jx_a[m], Jy_a[m] = y[0], y[1]
        t = t_ss[m]
        k1 = rhs_d(t, y)
        k2 = rhs_d(t + 0.5 * dt_ss, y + 0.5 * dt_ss * k1)
        k3 = rhs_d(t + 0.5 * dt_ss, y + 0.5 * dt_ss * k2)
        k4 = rhs_d(t + dt_ss, y + dt_ss * k3)
        y = y + (dt_ss / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    sl = slice(N_ss - 4000, N_ss)
    err_ss = float(max(
        np.max(np.abs(Jx_a[sl] - np.real(Jv[0] * np.exp(-1j * omega * t_ss[sl])))),
        np.max(np.abs(Jy_a[sl] - np.real(Jv[1] * np.exp(-1j * omega * t_ss[sl])))),
    ))
    out["kohn_damped_ss_err_T600"] = err_ss
    print(f"1. Kohn damped steady-state err (T=600): {err_ss:.3e}")

    # 2. Hofstadter time error vs the corresponding Kohn current and raw bins: E0 = 0.5, omega = 0.5 (A0 = 1.0), eps = 0.5, 10 cycles
    #    (Here e E0 ell_B / (hbar omega_c) = 0.5, a_q A0 <= 0.89 rad for all q >= 8!)
    E0 = 0.5; eps = 0.5; n_cyc = 10
    A_fn, E_fn, T = hs.make_smooth_pulse(E0, omega, eps, n_cyc)
    Nt = 600
    ts = np.linspace(0.0, T, Nt, endpoint=False)
    Jxk, Jyk = hs.solve_kohn_ode(E_fn, ts, nu=2, sgn_B=1)
    ords, sxk = hs.harmonic_spectrum(ts, Jxk, omega, window="hann")
    _, syk = hs.harmonic_spectrum(ts, Jyk, omega, window="hann")
    kohn_h = {
        str(n): float(np.hypot(abs(hs.sample_harmonics(ords, sxk, [n])[n]),
                               abs(hs.sample_harmonics(ords, syk, [n])[n])))
        for n in [1, 2, 3, 5]
    }
    rows = []
    for q in [8, 12, 16, 24, 32, 48]:
        aq, tq, _ = hs.hofstadter_params(q, 1)
        Jx, Jy, maxE, gap = hs.propagate_hofstadter_current(q, 2, A_fn, ts, Nk=4, sgn_B=1)
        terr = float(np.max(np.hypot(Jx - Jxk, Jy - Jyk)))
        _, sx = hs.harmonic_spectrum(ts, Jx, omega, window="hann")
        _, sy = hs.harmonic_spectrum(ts, Jy, omega, window="hann")
        hs_dict = {
            str(n): float(np.hypot(abs(hs.sample_harmonics(ords, sx, [n])[n]),
                                   abs(hs.sample_harmonics(ords, sy, [n])[n])))
            for n in [1, 2, 3, 5]
        }
        rows.append({"q": q, "aq_A0": float(aq * E0 / omega), "gap": gap, "time_err": terr, "harmonics": hs_dict})
        print(f"2. q={q:2d}, aq*A0={aq*E0/omega:.3f}, gap={gap:.4f}, err_t={terr:.3e}, "
              f"H1={hs_dict['1']:.5f}, H3={hs_dict['3']:.3e}, H5={hs_dict['5']:.3e}")
    lq = np.log([r["q"] for r in rows if r["q"] >= 12])
    lt = np.log([r["time_err"] for r in rows if r["q"] >= 12])
    l3 = np.log([r["harmonics"]["3"] for r in rows if r["q"] >= 12])
    l5 = np.log([r["harmonics"]["5"] for r in rows if r["q"] >= 12])
    out["asymptotic_hofstadter_nu2"] = {
        "drive": {"E0": E0, "omega": omega, "eps": eps, "n_cyc": n_cyc},
        "kohn_harmonics": kohn_h,
        "Nk": 4, "Nt": Nt, "window": "symmetric Hann divided by weight sum",
        "rows": rows,
        "slopes_q_ge_12": {
            "time_err": float(np.polyfit(lq, lt, 1)[0]),
            "H3": float(np.polyfit(lq, l3, 1)[0]),
            "H5": float(np.polyfit(lq, l5, 1)[0]),
        },
    }
    print("   Kohn H1,H2,H3,H5:", {k: f"{v:.3e}" for k, v in kohn_h.items()})
    print("   Slopes (q>=12):", out["asymptotic_hofstadter_nu2"]["slopes_q_ge_12"])

    # 3. Change ||J(lam) - J(0)|| at fixed filling at q = 20, nu = 2
    q_pot = 20
    E0p = 1.0; omegap = 0.37; epsp = 0.5
    Ap, _, Tp = hs.make_smooth_pulse(E0p, omegap, epsp, 10)
    tsp = np.linspace(0.0, Tp, 600, endpoint=False)
    Jx0, Jy0, _, g0 = hs.propagate_hofstadter_current(q_pot, 2, Ap, tsp, Nk=6, sgn_B=1, pot_lambda=0.0)
    ordsp, _ = hs.harmonic_spectrum(tsp, Jx0, omegap, window="hann")
    aqp, _, _ = hs.hofstadter_params(q_pot, 1)
    kxs = np.linspace(0.0, 2.0 * np.pi / (q_pot * aqp), 8, endpoint=False)
    kys = np.linspace(0.0, 2.0 * np.pi / aqp, 8, endpoint=False)
    KXp, KYp = np.meshgrid(kxs, kys, indexing="ij")
    gxp = np.exp(1.0j * 2.0 * np.pi * np.arange(q_pot) / q_pot)
    drows = []
    for lam in [0.005, 0.01, 0.02, 0.05, 0.1, 0.2]:
        Hp, _, _ = hs.hofstadter_bloch(q_pot, KXp, KYp, sgn_B=1, pot_lambda=lam, pot_asym=0.5)
        Cp, gp, _ = hs.fhs_chern_number(Hp, 2, gluing_x=gxp)
        Jxl, Jyl, _, _ = hs.propagate_hofstadter_current(q_pot, 2, Ap, tsp, Nk=6, sgn_B=1, pot_lambda=lam, pot_asym=0.5)
        _, sxl = hs.harmonic_spectrum(tsp, Jxl - Jx0, omegap, window="hann")
        _, syl = hs.harmonic_spectrum(tsp, Jyl - Jy0, omegap, window="hann")
        dH = {
            str(n): float(np.hypot(abs(hs.sample_harmonics(ordsp, sxl, [n])[n]),
                                   abs(hs.sample_harmonics(ordsp, syl, [n])[n])))
            for n in [2, 3, 4, 5]
        }
        drows.append({"lambda": lam, "C": Cp, "gap": gp, "dJ_max": float(np.max(np.hypot(Jxl - Jx0, Jyl - Jy0))), "dH": dH})
        print(f"3. lam={lam:.3f}: C={Cp:+.2f}, gap={gp:.3f}, dH2={dH['2']:.3e} (dH2/lam={dH['2']/lam:.3e}), dH3={dH['3']:.3e}")
    ll = np.log([r["lambda"] for r in drows if r["lambda"] <= 0.05])
    l2 = np.log([r["dH"]["2"] for r in drows if r["lambda"] <= 0.05])
    l3 = np.log([r["dH"]["3"] for r in drows if r["lambda"] <= 0.05])
    out["potential_diff_scaling"] = {
        "q": q_pot, "nu": 2, "pot_asym": 0.5, "base_gap": g0,
        "rows": drows,
        "slope_dH2_small_lam": float(np.polyfit(ll, l2, 1)[0]),
        "slope_dH3_small_lam": float(np.polyfit(ll, l3, 1)[0]),
    }
    print("   Slopes (lam<=0.05):", out["potential_diff_scaling"]["slope_dH2_small_lam"],
          out["potential_diff_scaling"]["slope_dH3_small_lam"])

    with open(os.path.join(HERE, "theorem1_2_supp.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"Saved theorem1_2_supp.json in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
