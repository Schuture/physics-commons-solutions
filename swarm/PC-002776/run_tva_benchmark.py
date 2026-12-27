"""Dedicated constant-drag 3D FSR TVA benchmark checking non-helical (h=0) and
maximally helical (h=1) drag-regime decay laws against known analytical/numerical results:
  - h = 1 (Helicity I_M = const): Banerjee & Jedamzik (2004, arXiv:astro-ph/0410032,
    Sec. III.2, Eqs. 18-19; Figs. 10-11): v_A ~ (t0 + t)^(-1/6), xi_M ~ (t0 + t)^(1/3), E_B ~ (t0 + t)^(-1/3).
  - h = 0 (Hosking I_H = const): Schiff & Brandenburg (2026, arXiv:2612.39678,
    Eq. 23 & App. A.2): v_A ~ (t0 + t)^(-5/18), xi_M ~ (t0 + t)^(2/9), E_B ~ (t0 + t)^(-5/9).
  Both share self-similar turnover ratio: v_A / xi_M ~ (t0 + t)^(-1/2) => tau_alpha ~ (t0 + t).
"""
import argparse
import json
import math
import os
import time
import numpy as np
from mhd_solver import MhdSolver, make_helical_field, peaked_narrow_spectrum


def run_tva(N=128, nthreads=5, kp=20.0, b_rms0=1.0, gamma=100.0, nu=1e-4, eta=1e-4,
            t_end=50.0, h=0.0, seed=42, out_prefix=None):
    dx = 2.0 * math.pi / N
    spec = peaked_narrow_spectrum(kp=kp, alpha=4.0)
    bx, by, bz = make_helical_field(N, spec, b_rms=b_rms0, helicity_frac=h, seed=seed)
    ux = np.zeros_like(bx); uy = np.zeros_like(bx); uz = np.zeros_like(bx)
    solver = MhdSolver(N, nthreads=nthreads, measure=True)

    sc_prev, sp0 = solver.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=True)
    EB0, HM0 = sc_prev[1], sc_prev[4]
    IH0, _, _ = solver.hosking_lowk(bx, by, bz, kmax_avg=max(2, int(kp // 4)))
    kI0 = sc_prev[1] / sc_prev[6]
    # Initial TVA decay timescale tau_alpha0 = gamma / (kI0 * b_rms0)^2
    tau_a0 = gamma / (kI0 * b_rms0)**2
    t = 0.0
    step = 0
    t_wall0 = time.perf_counter()
    Q_drag = Q_nu = Q_eta = Q_hm = 0.0
    hist = {"t": [], "EK": [], "EB": [], "HM": [], "IH": [], "kI_B": [], "tau_alpha": [], "Re_alpha": [],
            "eps_drag": [], "eps_nu": [], "eps_eta": []}

    def rec(tv, sc, IHv):
        kI = sc[1] / sc[6] if sc[6] > 0 else 0.0
        vA = math.sqrt(2.0 * sc[1])
        ur = math.sqrt(2.0 * sc[0])
        xi = 2.0 * math.pi / kI if kI > 0 else 0.0
        ta = gamma / max((kI * vA)**2, 1e-30)
        rea = (ur * kI) / gamma
        hist["t"].append(tv); hist["EK"].append(sc[0]); hist["EB"].append(sc[1])
        hist["HM"].append(sc[4]); hist["IH"].append(IHv); hist["kI_B"].append(kI)
        hist["tau_alpha"].append(ta); hist["Re_alpha"].append(rea)
        hist["eps_drag"].append(2.0 * gamma * sc[0])
        hist["eps_nu"].append(nu * sc[2]); hist["eps_eta"].append(eta * sc[3])

    rec(0.0, sc_prev, IH0)
    bmax_cur = b_rms0 * 3.0
    umax_cur = 0.0
    while t < t_end - 1e-12:
        kI = sc_prev[1] / sc_prev[6] if sc_prev[6] > 0 else kp
        dt_tva = 0.4 * gamma / max((1.5 * kI * bmax_cur)**2, 1e-12)
        dt_cfl = 0.5 * dx / max(umax_cur + bmax_cur, 1e-6)
        dt = min(dt_tva, dt_cfl * 5.0, max(0.02, 0.04 * max(t, tau_a0)), t_end - t)
        _, umax_cur, bmax_cur = solver.step(ux, uy, uz, bx, by, bz, dt, gamma, nu, eta)
        t += dt; step += 1
        sc_cur, _ = solver.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
        Q_drag += 0.5 * dt * (2.0 * gamma * sc_prev[0] + 2.0 * gamma * sc_cur[0])
        Q_nu += 0.5 * dt * (nu * sc_prev[2] + nu * sc_cur[2])
        Q_eta += 0.5 * dt * (eta * sc_prev[3] + eta * sc_cur[3])
        Q_hm += 0.5 * dt * (2.0 * eta * sc_prev[5] + 2.0 * eta * sc_cur[5])
        sc_prev = sc_cur
        if step % 15 == 0 or t >= t_end - 1e-12:
            IHv, _, _ = solver.hosking_lowk(bx, by, bz, kmax_avg=max(2, int(kp // 4)))
            rec(t, sc_cur, IHv)

    _, sp_fin = solver.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=True)
    wall = time.perf_counter() - t_wall0
    solver.close()

    # Fit power-law exponents over late window [0.25*t_end, t_end] with optimal offset t0!
    ta = np.array(hist["t"]); EB = np.array(hist["EB"]); kI = np.array(hist["kI_B"])
    vA = np.sqrt(2.0 * EB); xi = 2.0 * math.pi / kI
    # Linear fit of tau_alpha(t) = (t0 + t) / C? Better: simple log-log slope over [0.3*t_end, t_end]
    # AND offset-corrected nonlinear fit: log(y) = a - p * log(t0 + t)
    m = ta >= 0.3 * t_end
    from scipy.optimize import minimize_scalar
    def fit_offset_exp(y):
        def loss(t0):
            x = np.log(ta[m] + t0)
            ly = np.log(y[m])
            slope, icpt = np.polyfit(x, ly, 1)
            return float(np.mean((ly - (slope * x + icpt))**2))
        r = minimize_scalar(loss, bounds=(0.01 * tau_a0, 50.0 * tau_a0), method="bounded")
        x = np.log(ta[m] + r.x); ly = np.log(y[m])
        slope, _ = np.polyfit(x, ly, 1)
        return float(-slope), float(r.x), float(math.sqrt(r.fun))

    pE_raw = float(-np.polyfit(np.log(ta[m]), np.log(EB[m]), 1)[0])
    q_raw = float(np.polyfit(np.log(ta[m]), np.log(xi[m]), 1)[0])
    pE_off, t0_E, rms_E = fit_offset_exp(EB)
    q_off, t0_xi, rms_xi = fit_offset_exp(xi)
    # Fixed common offset from tau_alpha linear fit: tau_alpha(t) = a + b*t => t0 = a/b!
    b_ta, a_ta = np.polyfit(ta[m], np.array(hist["tau_alpha"])[m], 1)
    t0_ta = float(a_ta / b_ta) if b_ta > 0 else 0.0
    if t0_ta > -0.1 * ta[m][0]:
        t0_use = max(t0_ta, 0.0)
        pE_ta = float(-np.polyfit(np.log(ta[m] + t0_use), np.log(EB[m]), 1)[0])
        q_ta = float(np.polyfit(np.log(ta[m] + t0_use), np.log(xi[m]), 1)[0])
    else:
        pE_ta = q_ta = float("nan")

    res_E = abs((sc_prev[0] + sc_prev[1] - EB0) + Q_drag + Q_nu + Q_eta) / EB0
    res_H = abs((sc_prev[4] - HM0) + Q_hm) / max(abs(HM0), EB0 / kp)
    summary = {
        "N": N, "kp": kp, "b_rms0": b_rms0, "gamma": gamma, "nu": nu, "eta": eta,
        "h": h, "seed": seed, "t_end": t_end, "tau_a0": tau_a0,
        "t_over_tau_alpha_end": float(t_end / hist["tau_alpha"][-1]),
        "Re_alpha_max": float(np.max(hist["Re_alpha"])),
        "steps": step, "wall_s": wall,
        "EB_ratio": float(sc_prev[1] / EB0),
        "HM_ret": float(sc_prev[4] / HM0) if abs(HM0) > 1e-12 * EB0 / kp else 0.0,
        "IH_ret": float(hist["IH"][-1] / IH0) if IH0 > 0 else 0.0,
        "kI0": float(kI0), "kI_fin": float(kI[-1]),
        "f_drag": float(Q_drag / EB0), "f_heat": float((Q_nu + Q_eta) / EB0),
        "res_E": float(res_E), "res_H": float(res_H),
        "pE_raw": pE_raw, "q_raw": q_raw,
        "pE_off": pE_off, "t0_E": t0_E, "q_off": -q_off, "t0_xi": t0_xi,
        "t0_from_tau_alpha": t0_ta, "pE_tau_alpha_off": pE_ta, "q_tau_alpha_off": q_ta,
        "pred_pE": 1.0/3.0 if abs(h) > 0.99 else 5.0/9.0,
        "pred_q": 1.0/3.0 if abs(h) > 0.99 else 2.0/9.0,
    }
    print(
        f"[TVA N={N} h={h:.1f} g={gamma:.0f} nu={nu:.1e}] {step} steps {wall:.1f}s | t/tau_a={summary['t_over_tau_alpha_end']:.1f} "
        f"| EB={summary['EB_ratio']:.3f} kI:{kI0:.1f}->{kI[-1]:.2f} HM_ret={summary['HM_ret']:.3f} IH_ret={summary['IH_ret']:.3f} "
        f"| pE(off/raw/ta)={pE_off:.3f}/{pE_raw:.3f}/{pE_ta:.3f} (pred {summary['pred_pE']:.3f}) "
        f"| q(off/raw/ta)={-q_off:.3f}/{q_raw:.3f}/{q_ta:.3f} (pred {summary['pred_q']:.3f}) | drag={summary['f_drag']:.3f}"
    )
    if out_prefix:
        os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)
        with open(out_prefix + "_summary.json", "w") as f:
            json.dump({"summary": summary, "spec0": {"EB": sp0[1].tolist(), "HM": sp0[2].tolist()},
                       "spec_fin": {"EB": sp_fin[1].tolist(), "HM": sp_fin[2].tolist()}}, f, indent=2)
        np.savez_compressed(out_prefix + "_hist.npz", **{k: np.array(v) for k, v in hist.items()})
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=128)
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--kp", type=float, default=20.0)
    ap.add_argument("--gamma", type=float, default=100.0)
    ap.add_argument("--nu", type=float, default=1e-4)
    ap.add_argument("--t_end", type=float, default=40.0)
    ap.add_argument("--h", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    run_tva(N=args.N, nthreads=args.threads, kp=args.kp, gamma=args.gamma,
            nu=args.nu, eta=args.nu, t_end=args.t_end, h=args.h, seed=args.seed, out_prefix=args.out)
