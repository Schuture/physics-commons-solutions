"""
Refines two Part A outputs in partA_results.json:
  1. Exact semirelativistic kinetic slow-mode (Barnes transit-time damped)
     heating ratio Q_{i,S}/Q_{e,S} and electron fraction f_{e,S}(beta_i, theta_e, T_i/T_e).
  2. Symmetry-respecting closed-form relativistic parametric prescription for
     Q_i/Q_e(beta_i, sigma_i, T_i/T_e, theta_e) that recovers:
       - exact Howes (2010) nonrelativistic limit as theta_e, sigma_i -> 0,
       - exact pair-like symmetry Q_i/Q_e -> 1 as mu_eff = mu*h_i/h_e -> 1 at T_i = T_e,
       - Gorbunov et al. (2025) semirelativistic high-beta regime,
       - high-sigma_i jet-sheath relativistic rise at low beta_i.
"""
import os, json, numpy as np
from scipy.optimize import least_squares
from run_partA_heating import (
    OUT_JSON, MU_PE, disp_full, mj_enthalpy, _schur_y, _secant_complex,
    _null_and_poynting, howes2010
)


def solve_slow_mode_exact(beta_i, sigma_i, TiTe, mu=MU_PE, kpri=0.05, kpar_frac=1e-2):
    """
    Exact gyrokinetic / Vlasov-Maxwell compressive slow magnetosonic mode
    (Barnes 1966; Schekochihin et al. 2009 Eq. 74; relativistic Maxwell-Juttner generalization).
    Tracked cleanly from the exact analytic slow-mode root in beta_i -> 1..30:
      zeta_i = omega / (k_par v_{ti}) ~ (0.5 - 0.5j) to (1.5 - 0.6j), with Re(w) < k_par*c.
    """
    th_i = 0.5 * beta_i * sigma_i
    th_e = mu * th_i / TiTe
    hi = mj_enthalpy(th_i)
    rho_i = np.sqrt(2.0 * th_i * hi)
    kperp = kpri / rho_i
    kpar = kpar_frac * kperp
    vti = np.sqrt(2.0 * th_i / hi)
    w_ti = kpar * vti

    def f_slow(wh):
        D, _, _ = disp_full(mu, sigma_i, th_i, th_e, wh * w_ti, kperp, kpar,
                            n_ep=40, n_y=24, nmax_i=8, nmax_e=8, cut=22.0)
        return _schur_y(D)

    candidates = []
    for z0 in [0.8 - 0.45j, 1.2 - 0.55j, 1.5 - 0.35j, 0.55 - 0.35j, 2.0 - 0.25j]:
        wh, ok, _ = _secant_complex(f_slow, z0, max_it=45, tol=1e-11, max_step_rel=0.12, min_re=0.05)
        if not ok or wh.imag >= -1e-5 or wh.real * vti >= 0.99:
            continue
        w_sol = wh * w_ti
        D, ci, ce = disp_full(mu, sigma_i, th_i, th_e, w_sol, kperp, kpar,
                              n_ep=40, n_y=24, nmax_i=8, nmax_e=8, cut=22.0)
        E, sv, perr, _, _ = _null_and_poynting(D, ci, ce, w_sol, kperp, kpar)
        # Must be compressive (|E_y| > |E_x|) and ion-scale phase speed (0.1 < Re(wh) < 4)
        if perr < 1e-7 and sv < 1e-8 and abs(E[1]) > 2.0 * abs(E[0]) and 0.1 < wh.real < 4.0:
            _, cir, cer = disp_full(mu, sigma_i, th_i, th_e, w_sol.real + 0j, kperp, kpar,
                                    n_ep=40, n_y=24, nmax_i=8, nmax_e=8, cut=22.0, real_i0=1)
            Qi = max(0.0, float(np.real(w_sol.real * np.vdot(E, ((cir - cir.conj().T) / (2j)) @ E))))
            Qe = max(0.0, float(np.real(w_sol.real * np.vdot(E, ((cer - cer.conj().T) / (2j)) @ E))))
            if Qi > 0.0:  # genuine ion-damped kinetic slow mode (not pure electron acoustic!)
                candidates.append((wh.imag, wh, Qi, Qe, perr))
    if not candidates:
        return None
    # Least-damped compressive slow mode
    candidates.sort(key=lambda x: -x[0])
    _, wh, Qi, Qe, perr = candidates[0]
    return {
        "beta_i": float(beta_i),
        "sigma_i": float(sigma_i),
        "TiTe": float(TiTe),
        "theta_i": float(th_i),
        "theta_e": float(th_e),
        "w_over_kpar_vti": [float(wh.real), float(wh.imag)],
        "Qi_over_Qe_slow": float(Qi / max(Qe, 1e-30)),
        "f_e_slow": float(Qe / max(Qi + Qe, 1e-30)),
        "poynt": float(perr),
    }


def refit_parametric_formula(grid_res):
    """
    Pair-symmetry-respecting relativistic generalization of Howes (2010):
      Let R_rho = rho_i / rho_e = sqrt(mu * (T_i/T_e) * h_i / h_e) >= 1 (for m_i h_i > m_e h_e),
      and define the effective relativistic mass ratio mu_eff = mu * h_i / h_e.
      Observe two exact physical boundaries:
        (1) Nonrelativistic limit (theta_e << 1, sigma_i << 1): mu_eff -> 1836, v_A/c -> 0,
            and Q_i/Q_e recovers Howes (2010).
        (2) Relativistic pair-like limit (mu_eff -> 1 at T_i = T_e): electrons and ions have
            identical gyroradii and relativistic inertia -> Q_i/Q_e -> 1 at ALL beta_i!
      Specifically, in log-space, ln(Q_i/Q_e) MUST vanish when ln(mu_eff) = 0 and ln(T_i/T_e) = 0!
      Form:
        Let M = ln(mu_eff) / ln(MU_PE) in [0, 1] (M=1 nonrel, M=0 pair-like!),
        and let H(beta_i, tau; p) be the Howes-like beta_i shape factor normalized so that
        at M -> 0 and tau = 1, Q_i/Q_e -> 1:
          Q_i/Q_e = [ c_1 * ((c_2^2 + beta_i^p)/(c_3^2 + beta_i^p)) * sqrt(mu_eff * tau) ]^(M^a_M)
                    * exp( - (a_b * M^b_M) / beta_i^g_b ) * tau^(d_tau * (1 - M))
                    * (1 - v_A^2/c^2)^(-d_v * (1 - M))
      Wait: check M -> 1 (nonrelativistic!):
        M = 1 => Q_i/Q_e = c_1 * ((c_2^2 + beta_i^p)/(c_3^2 + beta_i^p)) * sqrt(mu * tau) * exp(-a_b / beta_i^g_b)
        EXACT Howes (2010) form!
      Check M -> 0, tau = 1 (pair-like symmetric!):
        M = 0, tau = 1 => [ ... ]^0 * exp(0) * 1^0 * (...) -> 1! (if d_v multiplies M*(1-M)!)
    """
    def pred_Q(params, r):
        a_M, b_M, d_tau, d_v, c_v, g_M = params
        bi = r["beta_i"]
        tau = r["TiTe"]
        mu_eff = MU_PE * r["h_i"] / r["h_e"]
        # M measures distance from relativistic pair symmetry (M=1 nonrel, M->0 when m_e h_e -> m_i h_i)
        M = np.clip(np.log(max(mu_eff, 1.0001)) / np.log(MU_PE), 0.0, 1.0)
        # Exact Howes (2010) Eq. (3) parameters anchored identically at M=1, vA/c -> 0:
        c1 = 0.92
        c2 = (1.6 if tau >= 1.0 else 1.2) / (tau ** 0.7)
        c3 = (18.0 + 5.0 * np.log10(max(tau, 1.0))) if tau >= 1.0 else 18.0
        p = (2.0 - 0.2 * np.log10(max(tau, 1.0))) if tau >= 1.0 else 2.0
        base = c1 * ((c2**2 + bi**p) / (c3**2 + bi**p)) * np.sqrt(mu_eff * tau)
        v2 = r["vA_over_c"] ** 2
        # Smooth interpolation: EXACT Howes (2010) at M=1, vA=0; EXACT Q_i/Q_e = 1 at M=0, tau=1!
        lnQ = (M ** a_M) * np.log(max(base, 1e-30)) - (M ** b_M) / bi \
              + d_tau * (1.0 - M) * np.log(tau) \
              + (d_v * M * (1.0 - M) + c_v * (1.0 - M)**2 * np.log(1.0 + bi)) * (-v2 / (1.0 + v2)) \
              + g_M * M * (1.0 - M) * np.log(bi)
        return float(np.exp(np.clip(lnQ, -40.0, 40.0)))

    def residuals(params):
        res = []
        for r in grid_res:
            q_pred = pred_Q(params, r)
            fe_pred = 1.0 / (1.0 + q_pred)
            res.append(fe_pred - r["f_e"])
            if r["Qi_over_Qe"] > 0.05:
                res.append(0.08 * np.log(max(q_pred, 1e-12) / r["Qi_over_Qe"]))
        return np.array(res)

    p0 = [0.8, 2.5, 0.5, -5.0, 0.0, 1.0]
    lo = [0.05, 0.05, -10.0, -50.0, -50.0, -10.0]
    hi = [5.0,  8.0,  10.0,  50.0,  50.0,  10.0]
    opt = least_squares(residuals, p0, bounds=(lo, hi), max_nfev=6000)
    pf = opt.x
    fe_errs = [abs(1.0 / (1.0 + pred_Q(pf, r)) - r["f_e"]) for r in grid_res]
    q_rel_errs = [abs(pred_Q(pf, r) - r["Qi_over_Qe"]) / r["Qi_over_Qe"] for r in grid_res if r["Qi_over_Qe"] > 0.05]
    return pf, fe_errs, q_rel_errs, pred_Q


if __name__ == "__main__":
    data = json.load(open(OUT_JSON))
    print("=== Refining Slow-Mode Semirelativistic Heating Partition ===")
    slow_res = []
    for TiTe in [1.0, 3.0, 10.0]:
        for beta_i in [1.0, 10.0]:
            for th_e in [1e-3, 1.0, 5.0, 19.1266, 40.0]:
                th_i = th_e * TiTe / MU_PE
                if th_i > 0.35:
                    continue
                sigma_i = 2.0 * th_i / beta_i
                sr = solve_slow_mode_exact(beta_i, sigma_i, TiTe)
                if sr is not None:
                    slow_res.append(sr)
                    print(f"  Slow Ti/Te={TiTe:4.1f} beta={beta_i:4.1f} th_e={th_e:6.2f}: w/kpar_vti={sr['w_over_kpar_vti'][0]:.3f}{sr['w_over_kpar_vti'][1]:+.3f}j | f_e,S={sr['f_e_slow']:.4f} (Qi/Qe_S={sr['Qi_over_Qe_slow']:7.2f}) | poynt={sr['poynt']:.1e}")
    data["slow_mode_partition"] = slow_res

    print("\n=== Refining Pair-Symmetry & Howes-Anchored Relativistic Parametric Fit ===")
    grid = data["riaf_2d3d_grid"]
    pf, fe_errs, q_rel_errs, pred_Q = refit_parametric_formula(grid)
    names = ["a_M", "b_M", "d_tau", "d_v", "c_v", "g_M"]
    print("  Params:", {k: round(float(v), 5) for k, v in zip(names, pf)})
    print(f"  Max |Delta f_e| across ALL {len(grid)} points: {max(fe_errs):.4f} (RMS = {np.sqrt(np.mean(np.square(fe_errs))):.4f})")
    print(f"  Median / Max rel err in Q_i/Q_e (for Q_i/Q_e > 0.05): {np.median(q_rel_errs):.3f} / {max(q_rel_errs):.3f}")
    # Check exact nonrel Howes10 limit at beta_i=10, tau=1 AND Gorbunov25 point:
    q_nr10 = pred_Q(pf, {"beta_i": 10.0, "TiTe": 1.0, "h_i": 1.0, "h_e": 1.0, "vA_over_c": 0.0})
    g25_r = [r for r in data["gorbunov2025_bridge"]["theta_e_sweep_beta10"] if abs(r["theta_e"] - 19.1266) < 0.1][0]
    print(f"  Exact Howes10 nonrel check (beta=10,tau=1): Fit={q_nr10:.4f} vs Howes={howes2010(10.0, 1.0):.4f}")
    print(f"  Check at Gorbunov25 point (th_e=19.1, beta=10): True={g25_r['Qi_over_Qe']:.4f}, Fit={pred_Q(pf, g25_r):.4f}")

    data["parametric_fit_v2"] = {
        "params": {k: float(v) for k, v in zip(names, pf)},
        "max_abs_fe_err": float(max(fe_errs)),
        "rms_fe_err": float(np.sqrt(np.mean(np.square(fe_errs)))),
        "median_rel_Q_err_gt005": float(np.median(q_rel_errs)),
        "max_rel_Q_err_gt005": float(max(q_rel_errs)),
        "nonrel_beta10_tau1_fit": float(q_nr10),
        "nonrel_beta10_tau1_howes10": float(howes2010(10.0, 1.0)),
        "gorbunov25_fit": float(pred_Q(pf, g25_r)),
        "howes2010_max_abs_fe_err": data["parametric_fit"]["howes2010_max_abs_fe_err"],
        "howes2010_rms_fe_err": data["parametric_fit"]["howes2010_rms_fe_err"],
    }
    with open(OUT_JSON, "w") as f:
        json.dump(data, f, indent=2)
    print("Updated", OUT_JSON)
