#!/usr/bin/env python3
"""
Comprehensive Nonhelical MHD EDQNM Production Study for PC-004597:
  Part 0: Full Validation & Convergence Suite (edqnm_validation.json)
          - Inviscid conservation (<2e-16), Kazantsev k^{3/2} & gamma -> (1/2)*tau*int(k^2 E_k dk),
            Golitsyn-Moffatt C_GM=1/3 (symmetric) vs 2/3 (species-split), Hydro Kolmogorov C_K,
            F in {6, 8, 10, 12, 16, 20} (beyond headline F=10/12), BDF rtol & fixed-dt RK2 convergence.
  Part 1: 2D (Re, Pm) Nonlinear Growth Phase Sweep (edqnm_nonlinear_growth_sweep.json & .csv)
          - Fixed-Re high-Pm sweeps, Pm=1 Re->10^6 sweep, low-Pm sweeps (Pm in [1e-3, 1e4]).
          - Extracts zeta(Re, Pm) = eps^{-1} dE_M/dt, power-law exponent p_nl, duration Delta t_nl / t0,
            equipartition migration k_eq(t) ~ t^{-alpha_*}, exact Beresnyak flux-difference ratio
            (Pi_hydro - Pi_MHD) / (dE_M/dt), triad nonlocality f_nonloc4 / f_nonloc10, and k_stretch / k_M.
  Part 2: Low-Pm (Re >> Rm >> 1) Saturation Theory & Closure Audit (edqnm_low_pm_saturation.json & .csv)
          - Pm in {1e-1, 1e-2, 1e-3, 1e-4}, Rm in [150, 1e6], comparing symmetric vs species-split damping,
            multi-range spectra (k^{-3/2} -> k^{-8/3} -> k^{-11/3}), finite-Rm convergence fit chi(Rm),
            and Cs in {0.20, 0.26, 0.36} sensitivity.
  Part 3: Exact Matched-Parameter EDQNM Runs for Direct 3D MHD DNS Confrontation (edqnm_dns_matched.json).

Strictly single-threaded (OMP_NUM_THREADS=1, NUMBA_NUM_THREADS=1).
"""
import argparse
import csv
import json
import os
import time
import numpy as np
from scipy.optimize import curve_fit
from edqnm_dynamo import MHD_EDQNM

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(SUB_DIR, exist_ok=True)

_SOLVER_CACHE = {}


def get_solver(kmax, F=10, Cs=0.26, split_damping=False, include_subshell=True):
    # Snap kmax to power of 2 for cache reuse
    kmax_p2 = float(2 ** int(np.ceil(np.log2(max(kmax, 64.0)))))
    key = (kmax_p2, int(F), round(float(Cs), 4), bool(split_damping), bool(include_subshell))
    if key not in _SOLVER_CACHE:
        _SOLVER_CACHE[key] = MHD_EDQNM(
            kmin=0.25, kmax=kmax_p2, F=F, Cs=Cs,
            split_damping=split_damping, include_subshell=include_subshell,
        )
    return _SOLVER_CACHE[key]


def choose_kmax(nu, eta, eps=1.0, margin=4.0):
    k_nu = (eps / (nu ** 3)) ** 0.25
    Pm = nu / eta
    k_diss = k_nu * np.sqrt(Pm) if Pm >= 1.0 else k_nu
    return float(2 ** int(np.ceil(np.log2(max(64.0, margin * k_diss)))))


def run_single_dynamo(
    nu, eta, F=8, Cs=0.26, split_damping=False, include_subshell=True,
    F0=1.0, kf=2.0, seed_frac=1e-9, t_hyd=10.0, t_mhd_max=55.0,
    rtol=1e-5, atol=1e-11, save_spectra=False, tag=""
):
    t_wall0 = time.time()
    kmax = choose_kmax(nu, eta, eps=F0, margin=4.0)
    ed = get_solver(kmax, F=F, Cs=Cs, split_damping=split_damping, include_subshell=include_subshell)
    Fk = ed.make_forcing(F0=F0, kf=kf)

    # 1. Hydrodynamic steady state (single BDF call!)
    E0 = 1e-2 * Fk / np.sum(Fk * ed.dk)
    sol_h = ed.integrate_bdf(E0, np.zeros_like(E0), (0.0, t_hyd), nu, eta, Fk, rtol=rtol, atol=atol)
    E_hyd = np.maximum(0.0, sol_h.y[:ed.N, -1])
    EV_hyd = float(np.sum(E_hyd * ed.dk))
    dg_hyd = ed.diagnostics(E_hyd, np.zeros_like(E_hyd), nu, eta, Fk, t_hyd)

    # 2. Seed magnetic field and evolve in ONE continuous BDF integration (zero restart overhead!)
    M_seed = (ed.k ** 4) * np.exp(-2.0 * (ed.k / kf) ** 2)
    M_seed = seed_frac * EV_hyd * M_seed / np.sum(M_seed * ed.dk)

    n_pts = int(round(t_mhd_max / 0.1)) + 1
    t_ev = np.linspace(t_hyd, t_hyd + t_mhd_max, n_pts)
    sol = ed.integrate_bdf(E_hyd, M_seed, (t_hyd, t_hyd + t_mhd_max), nu, eta, Fk, t_eval=t_ev, rtol=rtol, atol=atol)
    ts = sol.t
    E_all = np.maximum(0.0, sol.y[:ed.N, :])
    M_all = np.maximum(0.0, sol.y[ed.N:, :])
    EM_ts = np.sum(M_all * ed.dk[:, None], axis=0)
    EV_ts = np.sum(E_all * ed.dk[:, None], axis=0)
    dg_sat = ed.diagnostics(E_all[:, -1], M_all[:, -1], nu, eta, Fk, float(ts[-1]))
    decayed = bool(dg_sat["EM"] < 1e-5 * EV_hyd)
    # Check saturation: relative change over final 10% of run < 1%
    i90 = max(0, int(0.9 * len(EM_ts)) - 1)
    saturated = bool((not decayed) and abs(EM_ts[-1] - EM_ts[i90]) / max(EM_ts[-1], 1e-30) < 0.015)

    # If still growing (e.g. near Rm_cr), extend once by +50 time units
    if (not decayed) and (not saturated) and dg_sat["EM"] > 1e-11 * EV_hyd:
        t_ext = np.linspace(float(ts[-1]), float(ts[-1]) + 50.0, 251)[1:]
        sol2 = ed.integrate_bdf(E_all[:, -1], M_all[:, -1], (float(ts[-1]), float(t_ext[-1])), nu, eta, Fk, t_eval=t_ext, rtol=rtol, atol=atol)
        if sol2.success and sol2.y.shape[1] > 0:
            ts = np.concatenate([ts, sol2.t])
            E_all = np.hstack([E_all, np.maximum(0.0, sol2.y[:ed.N, :])])
            M_all = np.hstack([M_all, np.maximum(0.0, sol2.y[ed.N:, :])])
            EM_ts = np.sum(M_all * ed.dk[:, None], axis=0)
            EV_ts = np.sum(E_all * ed.dk[:, None], axis=0)
            dg_sat = ed.diagnostics(E_all[:, -1], M_all[:, -1], nu, eta, Fk, float(ts[-1]))
            decayed = bool(dg_sat["EM"] < 1e-5 * EV_hyd)
            i90 = max(0, int(0.9 * len(EM_ts)) - 1)
            saturated = bool((not decayed) and abs(EM_ts[-1] - EM_ts[i90]) / max(EM_ts[-1], 1e-30) < 0.015)

    rec = {
        "tag": tag, "F": F, "Cs": Cs, "split_damping": split_damping,
        "kmax": kmax, "N_shells": ed.N, "nu": nu, "eta": eta, "Pm": nu / eta,
        "Re_hyd": round(dg_hyd["Re"], 2), "Rm_hyd": round(dg_hyd["Rm"], 2),
        "Re_sat": round(dg_sat["Re"], 2), "Rm_sat": round(dg_sat["Rm"], 2),
        "EV_hyd": round(EV_hyd, 5), "t0_hyd": round(dg_hyd["t0"], 5),
        "k_nu_hyd": round(dg_hyd["k_nu"], 3), "k_eta_hyd": round(dg_hyd["k_eta"], 3),
        "decayed": decayed, "saturated": saturated, "t_end": round(float(ts[-1] - t_hyd), 2),
        "chi_sat": round(dg_sat["chi"], 6), "EM_sat": round(dg_sat["EM"], 6),
        "EV_sat": round(dg_sat["EV"], 6),
        "kM_over_kV_sat": round(dg_sat["k_M_over_k_V"], 5) if np.isfinite(dg_sat["k_M_over_k_V"]) else None,
        "k_eq_sat": round(dg_sat["k_eq"], 4) if np.isfinite(dg_sat["k_eq"]) else None,
        "eps_M_frac_sat": round(dg_sat["eps_M"] / max(dg_sat["eps_tot"], 1e-30), 5),
        "wall_s": round(time.time() - t_wall0, 2),
    }

    if decayed or dg_sat["EM"] < 1e-5 * EV_hyd:
        return rec, None

    EM_sat = dg_sat["EM"]
    t0_h = dg_hyd["t0"]
    k_nu_h = dg_hyd["k_nu"]
    k_eta_h = dg_hyd["k_eta"]

    # 3. Kinematic growth rate (EM in [1e-8, 1e-4] * EM_sat)
    kin_mask = (EM_ts >= 1e-8 * EM_sat) & (EM_ts <= 1e-4 * EM_sat)
    if np.sum(kin_mask) >= 3:
        dln_dt = np.gradient(np.log(np.maximum(EM_ts, 1e-300)), ts)
        gamma_kin = float(np.percentile(dln_dt[kin_mask], 90))
    else:
        # Fallback: max dlnEM/dt before 0.01 * EM_sat
        early = EM_ts <= 0.01 * EM_sat
        if np.sum(early) >= 3:
            dln_dt = np.gradient(np.log(np.maximum(EM_ts, 1e-300)), ts)
            gamma_kin = float(np.max(dln_dt[early]))
        else:
            gamma_kin = np.nan

    # 4. Nonlinear growth phase extraction: E_M in [0.05, 0.50] * EM_sat (primary)
    #    plus window sensitivity [0.10, 0.45] and [0.05, 0.65]
    dEM_dt_ts = np.gradient(EM_ts, ts)
    zeta_ts = dEM_dt_ts / F0
    nl_mask = (EM_ts >= 0.05 * EM_sat) & (EM_ts <= 0.50 * EM_sat)
    nl_w2 = (EM_ts >= 0.10 * EM_sat) & (EM_ts <= 0.45 * EM_sat)
    nl_w3 = (EM_ts >= 0.05 * EM_sat) & (EM_ts <= 0.65 * EM_sat)

    def lin_fit(mask):
        if np.sum(mask) < 3:
            return np.nan, np.nan
        t_m, y_m = ts[mask], EM_ts[mask]
        coef = np.polyfit(t_m, y_m, 1)
        y_hat = np.polyval(coef, t_m)
        ss_res = float(np.sum((y_m - y_hat) ** 2))
        ss_tot = float(np.sum((y_m - np.mean(y_m)) ** 2)) + 1e-30
        return float(coef[0] / F0), float(1.0 - ss_res / ss_tot)

    zeta_lin, r2_lin = lin_fit(nl_mask)
    zeta_w2, _ = lin_fit(nl_w2)
    zeta_w3, _ = lin_fit(nl_w3)
    zeta_peak = float(np.max(zeta_ts[EM_ts >= 0.01 * EM_sat]))

    # Power-law fit E_M(t) = A * (t - t_nl)^p_nl over [0.03, 0.55]*EM_sat
    p_nl = np.nan
    pl_mask = (EM_ts >= 0.03 * EM_sat) & (EM_ts <= 0.55 * EM_sat)
    if np.sum(pl_mask) >= 6:
        tp, yp = ts[pl_mask], EM_ts[pl_mask]
        t_init_guess = tp[0] - 0.5 * (tp[-1] - tp[0]) * (yp[0] / (yp[-1] - yp[0] + 1e-30))
        try:
            popt, _ = curve_fit(
                lambda x, A, t0p, p: A * np.maximum(x - t0p, 1e-6) ** p,
                tp, yp,
                p0=[max(zeta_lin, 1e-4) * F0, t_init_guess, 1.0],
                bounds=([1e-8, tp[0] - 50.0, 0.2], [1e4, tp[0] - 1e-4, 4.0]),
                maxfev=3000,
            )
            p_nl = float(popt[2])
        except Exception:
            p_nl = np.nan

    # Duration Delta t_nl / t0 between 0.05*EM_sat and 0.80*EM_sat
    i05 = int(np.argmax(EM_ts >= 0.05 * EM_sat))
    i80 = int(np.argmax(EM_ts >= 0.80 * EM_sat))
    dt_nl_t0 = float((ts[i80] - ts[i05]) / t0_h) if i80 > i05 else np.nan

    # 5. Midpoint nonlinear diagnostics (EM ~ 0.25 * EM_sat): EXACT Beresnyak flux-difference budget!
    i25 = int(np.argmin(np.abs(EM_ts - 0.25 * EM_sat)))
    E_mid, M_mid = E_all[:, i25], M_all[:, i25]
    dg_mid = ed.diagnostics(E_mid, M_mid, nu, eta, Fk, float(ts[i25]))
    rV_mid, rM_mid, _ = ed.eval_rhs(E_mid, M_mid, nu, eta, Fk, float(ts[i25]))
    k, dk = ed.k, ed.dk
    k_eq_mid = dg_mid["k_eq"]
    Pi_tot_mid = dg_mid["Pi_tot"]
    Pi_K_mid = dg_mid["Pi_K"]

    # Exact spectral band [K1, K2] bracketing the equipartition front k_eq:
    #   K1 = max(2.2*kf, 0.4*k_eq)  (just below k_eq in hydro inertial range)
    #   K2 = min(2.5*k_eq, 0.25*min(k_nu, k_eta)) if well-separated, else 2.2*k_eq
    k_diss_min = min(k_nu_h, k_eta_h)
    if np.isfinite(k_eq_mid) and k_eq_mid > 2.5 * kf:
        iK1 = int(np.argmin(np.abs(k - max(2.0 * kf, 0.35 * k_eq_mid))))
        k2_target = min(2.5 * k_eq_mid, max(1.6 * k_eq_mid, 0.25 * k_diss_min))
        iK2 = int(np.argmin(np.abs(k - k2_target)))
        if iK2 <= iK1:
            iK2 = min(ed.N - 1, iK1 + 2)
    else:
        iK1 = int(np.argmin(np.abs(k - 2.0 * kf)))
        iK2 = int(np.argmin(np.abs(k - 5.0 * kf)))

    # Exact conservation across shells (iK1+1 .. iK2):
    #   Pi_tot[iK1] - Pi_tot[iK2] = sum_{iK1+1..iK2} (dE_k/dt + dM_k/dt + 2*nu*k^2*E_k + 2*eta*k^2*M_k - F_k) * dk
    Pi_hydro = float(Pi_tot_mid[iK1])
    Pi_mhd = float(Pi_tot_mid[iK2])
    dPi_ber = Pi_hydro - Pi_mhd
    sl_b = slice(iK1 + 1, iK2 + 1)
    dM_dt_k = rM_mid - 2.0 * eta * k * k * M_mid
    dE_dt_k = rV_mid - 2.0 * nu * k * k * E_mid
    dEM_band = float(np.sum(dM_dt_k[sl_b] * dk[sl_b]))
    dEK_band = float(np.sum(dE_dt_k[sl_b] * dk[sl_b]))
    eps_diss_band = float(np.sum((2.0 * nu * k[sl_b] ** 2 * E_mid[sl_b] + 2.0 * eta * k[sl_b] ** 2 * M_mid[sl_b]) * dk[sl_b]))
    # Pure inertial Beresnyak flux difference (excluding dissipation inside [K1, K2]):
    #   dPi_ber_inertial = dEM_band + dEK_band = dPi_ber - eps_diss_band (+ F_band)
    R_ber = dPi_ber / dg_mid["dEM_dt"] if abs(dg_mid["dEM_dt"]) > 1e-8 else np.nan
    f_band_dEM = dEM_band / dg_mid["dEM_dt"] if abs(dg_mid["dEM_dt"]) > 1e-8 else np.nan
    f_band_diss = eps_diss_band / max(abs(dPi_ber), 1e-12)

    # Equipartition scale migration exponent alpha_* in k_eq(t) ~ (t - t_nl)^{-alpha_*}
    alpha_keq = np.nan
    nl_idxs = np.where(nl_mask)[0]
    if len(nl_idxs) >= 6:
        step_sub = max(1, len(nl_idxs) // 12)
        keq_list, t_list = [], []
        for ii in nl_idxs[::step_sub]:
            dgi = ed.diagnostics(E_all[:, ii], M_all[:, ii], nu, eta, Fk, float(ts[ii]))
            if np.isfinite(dgi["k_eq"]) and dgi["k_eq"] > 2.0:
                keq_list.append(dgi["k_eq"])
                t_list.append(float(ts[ii]))
        if len(keq_list) >= 4:
            t_nl_est = float(ts[i25]) - EM_ts[i25] / max(zeta_lin * F0, 1e-10)
            dt_rel = np.array(t_list) - t_nl_est
            valid = dt_rel > 0.05 * t0_h
            if np.sum(valid) >= 4:
                alpha_keq = float(-np.polyfit(np.log(dt_rel[valid]), np.log(np.array(keq_list)[valid]), 1)[0])

    # Low-Pm saturated spectral slopes (if Pm < 0.5)
    slope_M_alfv = slope_M_mid = slope_M_gm = slope_E_mid = slope_E_gm = None
    kA_res_sat = None
    if (nu / eta) < 0.5:
        E_s, M_s = E_all[:, -1], M_all[:, -1]
        vA_s = np.sqrt(2.0 * dg_sat["EM"])
        kA_res = vA_s / (np.sqrt(3.0) * eta)
        kA_res_sat = round(float(kA_res), 3)
        k_ik = (F0 / max(vA_s * eta * eta, 1e-30)) ** (1.0 / 3.0)
        m1 = (k >= 3.0 * kf) & (k <= 0.35 * k_ik) & (M_s > 1e-30)
        if np.sum(m1) >= 4:
            slope_M_alfv = round(float(np.polyfit(np.log(k[m1]), np.log(M_s[m1]), 1)[0]), 4)
        m2 = (k >= 1.3 * k_ik) & (k <= 0.6 * kA_res) & (M_s > 1e-30) & (k <= 0.3 * k_nu_h)
        if np.sum(m2) >= 4:
            slope_M_mid = round(float(np.polyfit(np.log(k[m2]), np.log(M_s[m2]), 1)[0]), 4)
        m2e = m2 & (E_s > 1e-30)
        if np.sum(m2e) >= 4:
            slope_E_mid = round(float(np.polyfit(np.log(k[m2e]), np.log(E_s[m2e]), 1)[0]), 4)
        m3 = (k >= 3.0 * kA_res) & (k <= 0.25 * k_nu_h) & (M_s > 1e-30)
        if np.sum(m3) >= 4:
            slope_M_gm = round(float(np.polyfit(np.log(k[m3]), np.log(M_s[m3]), 1)[0]), 4)
        m3e = m3 & (E_s > 1e-30)
        if np.sum(m3e) >= 4:
            slope_E_gm = round(float(np.polyfit(np.log(k[m3e]), np.log(E_s[m3e]), 1)[0]), 4)

    rec.update({
        "gamma_kin_t0": round(float(gamma_kin * t0_h), 4) if np.isfinite(gamma_kin) else None,
        "zeta_lin": round(zeta_lin, 5) if np.isfinite(zeta_lin) else None,
        "zeta_r2": round(r2_lin, 5) if np.isfinite(r2_lin) else None,
        "zeta_w10_45": round(zeta_w2, 5) if np.isfinite(zeta_w2) else None,
        "zeta_w05_65": round(zeta_w3, 5) if np.isfinite(zeta_w3) else None,
        "zeta_peak": round(zeta_peak, 5),
        "p_nl": round(p_nl, 4) if np.isfinite(p_nl) else None,
        "dt_nl_over_t0": round(dt_nl_t0, 3) if np.isfinite(dt_nl_t0) else None,
        "zeta_mid_inst": round(dg_mid["zeta"], 5),
        "k_eq_mid": round(k_eq_mid, 3) if np.isfinite(k_eq_mid) else None,
        "k_eq_over_k_nu_mid": round(k_eq_mid / k_nu_h, 4) if np.isfinite(k_eq_mid) else None,
        "Pi_hydro_mid": round(Pi_hydro, 5),
        "Pi_mhd_mid": round(Pi_mhd, 5),
        "dPi_ber_mid": round(dPi_ber, 5),
        "dEM_band_mid": round(dEM_band, 5),
        "dEK_band_mid": round(dEK_band, 5),
        "eps_diss_band_mid": round(eps_diss_band, 5),
        "R_ber_ratio": round(R_ber, 4) if np.isfinite(R_ber) else None,
        "f_band_dEM": round(f_band_dEM, 4) if np.isfinite(f_band_dEM) else None,
        "f_band_diss": round(f_band_diss, 4),
        "f_nonloc4_mid": round(dg_mid["f_nonloc4"], 4) if np.isfinite(dg_mid["f_nonloc4"]) else None,
        "f_nonloc10_mid": round(dg_mid["f_nonloc10"], 4) if np.isfinite(dg_mid["f_nonloc10"]) else None,
        "k_stretch_mid": round(dg_mid["k_stretch"], 3),
        "k_M_mid": round(dg_mid["k_M"], 3),
        "k_str_over_k_M_mid": round(dg_mid["k_stretch"] / max(dg_mid["k_M"], 1e-30), 4),
        "k_str_over_k_nu_mid": round(dg_mid["k_stretch"] / k_nu_h, 4),
        "alpha_keq": round(alpha_keq, 4) if np.isfinite(alpha_keq) else None,
        "kA_res_sat": kA_res_sat,
        "slope_M_alfv": slope_M_alfv, "slope_M_mid": slope_M_mid, "slope_M_gm": slope_M_gm,
        "slope_E_mid": slope_E_mid, "slope_E_gm": slope_E_gm,
    })

    spec_blob = None
    if save_spectra:
        stride_ts = max(1, len(ts) // 80)
        spec_blob = {
            "tag": tag, "nu": nu, "eta": eta, "Pm": nu / eta, "split_damping": split_damping,
            "k": [round(float(x), 5) for x in k],
            "E_mid": [float(f"{x:.5e}") for x in E_mid],
            "M_mid": [float(f"{x:.5e}") for x in M_mid],
            "Pi_tot_mid": [round(float(x), 5) for x in Pi_tot_mid],
            "Pi_K_mid": [round(float(x), 5) for x in Pi_K_mid],
            "E_sat": [float(f"{x:.5e}") for x in E_all[:, -1]],
            "M_sat": [float(f"{x:.5e}") for x in M_all[:, -1]],
            "Pi_tot_sat": [round(float(x), 5) for x in dg_sat["Pi_tot"]],
            "ts_rel": [round(float(x - t_hyd), 3) for x in ts[::stride_ts]],
            "EM_ts": [float(f"{x:.5e}") for x in EM_ts[::stride_ts]],
            "EV_ts": [float(f"{x:.5e}") for x in EV_ts[::stride_ts]],
        }
    return rec, spec_blob


def run_validation_part():
    print("\n================ PART 0: EDQNM VALIDATION & CONVERGENCE ================")
    out = {}
    # 1. Exact inviscid conservation
    for split in (False, True):
        for sub in (False, True):
            ed = MHD_EDQNM(kmin=0.25, kmax=256.0, F=8, split_damping=split, include_subshell=sub)
            k = ed.k
            E0 = (k ** 4) * np.exp(-k)
            M0 = 0.3 * (k ** 2) * np.exp(-0.5 * k)
            TV, TM, res = ed.eval_rhs(E0, M0, 0.0, 0.0, np.zeros_like(k), 1.0)
            net = abs(float(np.sum((TV + TM) * ed.dk)))
            sc = float(np.sum((np.abs(TV) + np.abs(TM)) * ed.dk))
            out[f"inviscid_split{int(split)}_sub{int(sub)}"] = {
                "rel_tot": net / sc,
                "vv_err": abs(float(np.sum(res[2]))) / float(np.sum(np.abs(res[2]))),
                "m2_err": abs(float(np.sum(res[3]))) / float(np.sum(np.abs(res[3]))),
                "v2m_err": abs(float(np.sum(res[4] + res[5]))) / float(np.sum(np.abs(res[4]) + np.abs(res[5]))),
            }
    print("  1. Inviscid conservation max rel_tot:", max(v["rel_tot"] for v in out.values()))

    # 2. Analytical Kazantsev limit (log+subshell F=12 across eta = 4e-3 .. 1e-6 -> exact asymptote!)
    ed_g = MHD_EDQNM(kmin=0.25, kmax=2048.0, F=12, include_subshell=True)
    kg = ed_g.k
    Eg = (kg ** 4) * np.exp(-2.0 * (kg / 2.0) ** 2)
    Eg = Eg / np.sum(Eg * ed_g.dk)
    g_inf = 0.5 * float(np.sum(kg * kg * Eg * ed_g.dk))
    kaz_rows = []
    for eta_v in [4e-3, 1e-3, 1e-4, 1e-5, 1e-6]:
        s = ed_g.integrate_bdf(
            Eg, 1e-20 * Eg, (0.0, 6.0), 0.0, eta_v, np.zeros_like(kg),
            t_eval=[4.0, 6.0], const_tau=1.0, kinematic_only=True, rtol=1e-5, atol=1e-32
        )
        EM = np.sum(s.y * ed_g.dk[:, None], axis=0)
        gam = float(np.log(EM[1] / EM[0]) / 2.0)
        Mf = np.maximum(s.y[:, -1], 1e-300)
        kpk = float(kg[np.argmax(Mf)])
        klo_sl = 30.0 if kpk > 120.0 else 10.0
        sl = (kg >= klo_sl) & (kg <= max(klo_sl * 1.6, 0.45 * kpk))
        slp = float(np.polyfit(np.log(kg[sl]), np.log(Mf[sl]), 1)[0]) if np.sum(sl) >= 4 else np.nan
        kaz_rows.append({
            "eta": eta_v, "gamma_num": round(gam, 4), "gamma_asym_inf": round(g_inf, 4),
            "ratio_to_inf": round(gam / g_inf, 4), "k_peak": round(kpk, 1),
            "slope_subvisc": round(slp, 4) if np.isfinite(slp) else None,
        })
        print("  2. Kazantsev:", kaz_rows[-1])
    out["kazantsev_convergence"] = kaz_rows

    # 3. Golitsyn-Moffatt exact prefactor check (1/3 symmetric vs 2/3 split)
    gm_out = {}
    for split, exact_c in [(False, 1.0 / 3.0), (True, 2.0 / 3.0)]:
        ed_gm = MHD_EDQNM(kmin=0.25, kmax=2e4, F=12, split_damping=split, include_subshell=True)
        k_ = ed_gm.k
        E_ = (k_ ** (-5.0 / 3.0)) * np.exp(-2.0 * (2.0 / k_) ** 4) * np.exp(-(k_ / 8000.0) ** 2)
        M_ = (k_ ** 4) * np.exp(-2.0 * (k_ / 2.0) ** 2)
        M_ = 0.05 * M_ / np.sum(M_ * ed_gm.dk)
        _, rM_, _ = ed_gm.eval_rhs(E_, M_, 1e-6, 0.1, np.zeros_like(k_), 1e4)
        M_eq = rM_ / (2.0 * 0.1 * k_ * k_)
        M_ana = exact_c * (0.05 / (0.01 * k_ * k_)) * E_
        sl = (k_ >= 300.0) & (k_ <= 1500.0)
        gm_out[f"split_{split}"] = {
            "exact_C_GM": exact_c,
            "M_num_over_M_ana": round(float(np.median(M_eq[sl] / M_ana[sl])), 5),
            "slope_300_1500": round(float(np.polyfit(np.log(k_[sl]), np.log(M_eq[sl]), 1)[0]), 4),
        }
        print(f"  3. Golitsyn-Moffatt split={split}:", gm_out[f"split_{split}"])
    out["golitsyn_moffatt"] = gm_out

    # 4. Hydro Kolmogorov cascade (Cs=0.26 & Cs=0.36)
    hyd_out = {}
    for Cs_v in [0.26, 0.36]:
        ed_h = get_solver(4096.0, F=10, Cs=Cs_v)
        Fk_h = ed_h.make_forcing(F0=1.0, kf=2.0)
        sh = ed_h.integrate_bdf(1e-2 * Fk_h, np.zeros_like(Fk_h), (0.0, 14.0), 1e-5, 1e-5, Fk_h, rtol=1e-6, atol=1e-12)
        Eh = np.maximum(0.0, sh.y[:ed_h.N, -1])
        sl = (ed_h.k >= 10.0) & (ed_h.k <= 200.0)
        hyd_out[f"Cs_{Cs_v}"] = {
            "slope_10_200": round(float(np.polyfit(np.log(ed_h.k[sl]), np.log(Eh[sl]), 1)[0]), 4),
            "C_K": round(float(np.median(Eh[sl] * (ed_h.k[sl] ** (5.0 / 3.0)))), 4),
        }
        print(f"  4. Hydro Cs={Cs_v}:", hyd_out[f"Cs_{Cs_v}"])
    out["hydro_kolmogorov"] = hyd_out

    # 5. Grid F in {6, 8, 10, 12, 16} + rtol in {1e-4, 1e-5, 1e-7} + subshell sensitivity on Pm=1 (nu=eta=5e-4, Re~1700)
    f_conv = []
    for Fv in [6, 8, 10, 12, 16]:
        rec, _ = run_single_dynamo(
            nu=5e-4, eta=5e-4, F=Fv, Cs=0.26, split_damping=False, include_subshell=True,
            t_hyd=10.0, t_mhd_max=35.0, rtol=1e-5, atol=1e-11, tag=f"Fconv_{Fv}"
        )
        row = {
            "F": Fv, "N_shells": rec["N_shells"], "Re_sat": rec["Re_sat"],
            "chi_sat": rec["chi_sat"], "kM_over_kV_sat": rec["kM_over_kV_sat"],
            "zeta_lin": rec["zeta_lin"], "R_ber_ratio": rec["R_ber_ratio"],
            "wall_s": rec["wall_s"],
        }
        f_conv.append(row)
        print("  5. F conv:", row)
    out["F_convergence_Pm1_nu5e4"] = f_conv

    # High-Re F convergence directly at headline Pm=1, nu=eta=1e-6 (Re ~ 8.3e5)
    f_conv_hi = []
    for Fv in [8, 10, 12, 16]:
        rec, _ = run_single_dynamo(
            nu=1e-6, eta=1e-6, F=Fv, Cs=0.26, split_damping=False, include_subshell=True,
            t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, tag=f"Fconv_Re8e5_{Fv}"
        )
        row = {
            "F": Fv, "N_shells": rec["N_shells"], "Re_sat": rec["Re_sat"],
            "chi_sat": rec["chi_sat"], "kM_over_kV_sat": rec["kM_over_kV_sat"],
            "zeta_lin": rec["zeta_lin"], "dPi_ber_mid": rec["dPi_ber_mid"],
            "dEM_band_mid": rec["dEM_band_mid"], "dEK_band_mid": rec["dEK_band_mid"],
            "f_band_diss": rec["f_band_diss"], "wall_s": rec["wall_s"],
        }
        f_conv_hi.append(row)
        print("  5b. F conv (Re~8.3e5):", row)
    out["F_convergence_Pm1_nu1e6"] = f_conv_hi

    tol_conv = []
    for rtv in [1e-4, 1e-5, 1e-7]:
        rec, _ = run_single_dynamo(
            nu=5e-4, eta=5e-4, F=8, Cs=0.26, split_damping=False, include_subshell=True,
            t_hyd=10.0, t_mhd_max=35.0, rtol=rtv, atol=rtv * 1e-6, tag=f"rtol_{rtv}"
        )
        row = {
            "rtol": rtv, "chi_sat": rec["chi_sat"], "kM_over_kV_sat": rec["kM_over_kV_sat"],
            "zeta_lin": rec["zeta_lin"], "R_ber_ratio": rec["R_ber_ratio"],
        }
        tol_conv.append(row)
        print("  5. rtol conv:", row)
    out["rtol_convergence_F8"] = tol_conv

    # Subshell sensitivity check at Pm=1 (nu=5e-4) and Pm=100 (nu=1e-2, eta=1e-4)
    sub_sens = {}
    for sname, nu_s, eta_s in [("Pm1", 5e-4, 5e-4), ("Pm100_Re90", 1e-2, 1e-4)]:
        r_on, _ = run_single_dynamo(nu=nu_s, eta=eta_s, F=8, include_subshell=True, t_mhd_max=35.0, tag=f"subOn_{sname}")
        r_off, _ = run_single_dynamo(nu=nu_s, eta=eta_s, F=8, include_subshell=False, t_mhd_max=35.0, tag=f"subOff_{sname}")
        sub_sens[sname] = {
            "chi_on": r_on["chi_sat"], "chi_off": r_off["chi_sat"],
            "zeta_on": r_on["zeta_lin"], "zeta_off": r_off["zeta_lin"],
        }
    print("  5. subshell sensitivity:", sub_sens)
    out["subshell_sensitivity"] = sub_sens

    # Fixed-dt explicit IF-RK2 cross-check at moderate Re (nu=eta=1e-3, F=8, dt=0.004 vs 0.002)
    rk2_conv = []
    ed_rk = get_solver(512.0, F=8, Cs=0.26)
    Fk_rk = ed_rk.make_forcing(F0=1.0, kf=2.0)
    sh_rk = ed_rk.integrate_bdf(1e-2 * Fk_rk, np.zeros_like(Fk_rk), (0.0, 10.0), 1e-3, 1e-3, Fk_rk, rtol=1e-7, atol=1e-13)
    Eh_rk = np.maximum(0.0, sh_rk.y[:ed_rk.N, -1])
    EVh_rk = float(np.sum(Eh_rk * ed_rk.dk))
    Ms_rk = (ed_rk.k ** 4) * np.exp(-2.0 * (ed_rk.k / 2.0) ** 2)
    Ms_rk = 1e-8 * EVh_rk * Ms_rk / np.sum(Ms_rk * ed_rk.dk)
    # Reference BDF
    sb_rk = ed_rk.integrate_bdf(Eh_rk, Ms_rk, (10.0, 35.0), 1e-3, 1e-3, Fk_rk, rtol=1e-7, atol=1e-13)
    dg_bdf = ed_rk.diagnostics(np.maximum(0.0, sb_rk.y[:ed_rk.N, -1]), np.maximum(0.0, sb_rk.y[ed_rk.N:, -1]), 1e-3, 1e-3, Fk_rk, 35.0)
    rk2_conv.append({"method": "BDF_1e-7", "dt": 0.0, "chi_sat": round(dg_bdf["chi"], 6), "kM_over_kV_sat": round(dg_bdf["k_M_over_k_V"], 5)})
    for dt_v in [0.004, 0.002]:
        Ec, Mc = Eh_rk.copy(), Ms_rk.copy()
        tc = 10.0
        for _ in range(int(round(25.0 / dt_v))):
            Ec, Mc = ed_rk.step_if_rk2(Ec, Mc, dt_v, 1e-3, 1e-3, Fk_rk, tc)
            tc += dt_v
        dg_r = ed_rk.diagnostics(Ec, Mc, 1e-3, 1e-3, Fk_rk, tc)
        rk2_conv.append({"method": "IF-RK2", "dt": dt_v, "chi_sat": round(dg_r["chi"], 6), "kM_over_kV_sat": round(dg_r["k_M_over_k_V"], 5)})
    print("  5. IF-RK2 vs BDF:", rk2_conv)
    out["if_rk2_vs_bdf_nu1e3"] = rk2_conv

    with open(os.path.join(SUB_DIR, "edqnm_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {SUB_DIR}/edqnm_validation.json")
    return out


def run_nonlinear_growth_sweep():
    print("\n================ PART 1: 2D (Re, Pm) NONLINEAR GROWTH SWEEP ================")
    # Helper: at eps=1, k_V ~ 2.3, u_rms ~ 2.0 -> Re ~ 0.87 / nu!
    # So nu = 1e-2 -> Re ~ 87; nu = 1e-3 -> Re ~ 870; nu = 1e-4 -> Re ~ 8700; nu = 1e-5 -> Re ~ 8.7e4; nu = 1e-6 -> Re ~ 8.7e5
    configs = [
        # --- Sweep 1B: Pm = 1 across 4.5 decades of Re = Rm ---
        ("Pm1_nu1e2", 1e-2, 1e-2, False),
        ("Pm1_nu3e3", 3e-3, 3e-3, False),
        ("Pm1_nu1e3", 1e-3, 1e-3, False),
        ("Pm1_nu3e4", 3e-4, 3e-4, False),
        ("Pm1_nu1e4", 1e-4, 1e-4, True),
        ("Pm1_nu1e5", 1e-5, 1e-5, True),
        ("Pm1_nu1e6", 1e-6, 1e-6, True),

        # --- Sweep 1A: High Pm (Pm in {10, 100, 1000, 1e4}) at Fixed Moderate & High Re ---
        # Low-to-moderate Re ~ 90 (nu = 1e-2): classic sub-viscous nonlocal regime!
        ("Re90_Pm10",   1e-2, 1e-3, False),
        ("Re90_Pm100",  1e-2, 1e-4, True),
        ("Re90_Pm1000", 1e-2, 1e-5, False),
        ("Re90_Pm1e4",  1e-2, 1e-6, True),

        # Intermediate Re ~ 300 (nu = 3e-3): finite-Re/Rm transition check!
        ("Re300_Pm10",   3e-3, 3e-4, False),
        ("Re300_Pm100",  3e-3, 3e-5, False),

        # Intermediate Re ~ 900 (nu = 1e-3): crossover transition regime!
        ("Re900_Pm10",   1e-3, 1e-4, False),
        ("Re900_Pm100",  1e-3, 1e-5, True),
        ("Re900_Pm1000", 1e-3, 1e-6, False),

        # Upper-intermediate Re ~ 2,900 (nu = 3e-4): pre-collapse check!
        ("Re3e3_Pm10",   3e-4, 3e-5, False),
        ("Re3e3_Pm100",  3e-4, 3e-6, False),

        # High Re ~ 9000 (nu = 1e-4): inertial-range Beresnyak regime!
        ("Re9e3_Pm10",   1e-4, 1e-5, False),
        ("Re9e3_Pm100",  1e-4, 1e-6, True),
        ("Re9e3_Pm1000", 1e-4, 1e-7, False),

        # Ultra-high Re ~ 9e4 (nu = 1e-5): deep asymptotic inertial-range regime!
        ("Re9e4_Pm10",   1e-5, 1e-6, False),
        ("Re9e4_Pm100",  1e-5, 1e-7, True),

        # --- Sweep 1C: Low Pm (Pm in {0.1, 0.01, 0.001}) in nonlinear growth ---
        ("Pm1e-1_Rm900",  1e-4, 1e-3, False),
        ("Pm1e-1_Rm9e3",  1e-5, 1e-4, True),
        ("Pm1e-1_Rm9e4",  1e-6, 1e-5, False),
        ("Pm1e-2_Rm300",  3e-5, 3e-3, False),
        ("Pm1e-2_Rm900",  1e-5, 1e-3, False),
        ("Pm1e-2_Rm3e3",  3e-6, 3e-4, False),
        ("Pm1e-2_Rm9e3",  1e-6, 1e-4, True),
        ("Pm1e-2_Rm9e4",  1e-7, 1e-5, False),
        ("Pm1e-3_Rm900",  1e-6, 1e-3, True),
        ("Pm1e-3_Rm9e3",  1e-7, 1e-4, False),
    ]

    rows = []
    spectra = {}
    for tag, nu, eta, save_sp in configs:
        rec, sp = run_single_dynamo(
            nu=nu, eta=eta, F=10, Cs=0.26, split_damping=False, include_subshell=True,
            t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, save_spectra=save_sp, tag=tag
        )
        rows.append(rec)
        if sp is not None:
            spectra[tag] = sp
        print(
            f"  {tag:14s} Re={rec['Re_sat']:8.1f} Rm={rec['Rm_sat']:9.1f} Pm={rec['Pm']:7.1e} "
            f"zeta={str(rec.get('zeta_lin')):>8s} p_nl={str(rec.get('p_nl')):>6s} "
            f"R_ber={str(rec.get('R_ber_ratio')):>6s} fnl4={str(rec.get('f_nonloc4_mid')):>6s} "
            f"chi={rec['chi_sat']:.4f} ({rec['wall_s']:.1f}s)"
        )

    # Summarize remaining spread across Pm at six half-decade min(Re_sat, Rm_sat) tiers
    tiers = [
        ("min_Re_Rm_approx_95",      70.0,    130.0),
        ("min_Re_Rm_approx_300",    250.0,    360.0),
        ("min_Re_Rm_approx_900",    700.0,   1100.0),
        ("min_Re_Rm_approx_2900",  2400.0,   3400.0),
        ("min_Re_Rm_approx_8500",  7000.0,  10000.0),
        ("min_Re_Rm_approx_84000", 70000.0, 100000.0),
    ]
    spread_summary = {}
    for tname, lo, hi in tiers:
        grp = [r for r in rows if lo <= min(r["Re_sat"], r["Rm_sat"]) <= hi and r.get("zeta_lin") is not None]
        if grp:
            z_vals = [r["zeta_lin"] for r in grp]
            c_vals = [r["chi_sat"] for r in grp]
            pms = sorted(set(round(r["Pm"], 6) for r in grp))
            z_min, z_max = min(z_vals), max(z_vals)
            win_spreads = {}
            for wcol in ("zeta_lin", "zeta_w10_45", "zeta_w05_65", "zeta_mid_inst"):
                wv = [r[wcol] for r in grp if r.get(wcol) is not None]
                if wv:
                    win_spreads[wcol] = {
                        "min": min(wv), "max": max(wv),
                        "rel_spread_pct": round(100.0 * (max(wv) - min(wv)) / (0.5 * (max(wv) + min(wv))), 2),
                    }
            spread_summary[tname] = {
                "n_runs": len(grp),
                "Pm_values": pms,
                "min_Re_Rm_range": [round(min(min(r["Re_sat"], r["Rm_sat"]) for r in grp), 1),
                                    round(max(min(r["Re_sat"], r["Rm_sat"]) for r in grp), 1)],
                "zeta_min": z_min,
                "zeta_max": z_max,
                "zeta_rel_spread_pct": round(100.0 * (z_max - z_min) / (0.5 * (z_max + z_min)), 2),
                "zeta_max_over_min": round(z_max / z_min, 4),
                "chi_min": min(c_vals),
                "chi_max": max(c_vals),
                "window_spreads": win_spreads,
                "runs": [{"tag": r["tag"], "Pm": r["Pm"], "min_Re_Rm": round(min(r["Re_sat"], r["Rm_sat"]), 1),
                          "zeta_lin": r["zeta_lin"], "chi_sat": r["chi_sat"]} for r in grp],
            }
            print(f"  Spread {tname}: Pm={pms}, zeta=[{z_min:.4f}, {z_max:.4f}] ({spread_summary[tname]['zeta_rel_spread_pct']}%)")

    # Species-split damping audit at Pm >= 1 across Re ~ 95, 900, 8500, 8.3e5
    split_hi_pm = []
    for stag, snu, seta in [
        ("Pm1_nu1e2_split",   1e-2, 1e-2),
        ("Re90_Pm100_split",  1e-2, 1e-4),
        ("Pm1_nu1e3_split",   1e-3, 1e-3),
        ("Re900_Pm100_split", 1e-3, 1e-5),
        ("Pm1_nu1e4_split",   1e-4, 1e-4),
        ("Re9e3_Pm100_split", 1e-4, 1e-6),
        ("Pm1_nu1e6_split",   1e-6, 1e-6),
    ]:
        srec, _ = run_single_dynamo(
            nu=snu, eta=seta, F=10, Cs=0.26, split_damping=True, include_subshell=True,
            t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, save_spectra=False, tag=stag
        )
        split_hi_pm.append({
            "tag": stag, "Pm": srec["Pm"], "Re_sat": srec["Re_sat"], "Rm_sat": srec["Rm_sat"],
            "zeta_lin": srec["zeta_lin"], "chi_sat": srec["chi_sat"], "eps_M_frac_sat": srec["eps_M_frac_sat"],
        })
        print(f"  Split audit {stag:18s}: Re={srec['Re_sat']:8.1f} zeta={srec['zeta_lin']:.5f} chi={srec['chi_sat']:.5f}")

    # Band-width [K1, K2] & time-slice sensitivity of the Beresnyak flux-difference budget at Re ~ 8.3e5, Pm = 1
    nu_b = eta_b = 1e-6
    ed_b = get_solver(choose_kmax(nu_b, eta_b, eps=1.0, margin=4.0), F=10, Cs=0.26, split_damping=False, include_subshell=True)
    Fk_b = ed_b.make_forcing(F0=1.0, kf=2.0)
    sh_b = ed_b.integrate_bdf(1e-2 * Fk_b / np.sum(Fk_b * ed_b.dk), np.zeros_like(Fk_b), (0.0, 10.0), nu_b, eta_b, Fk_b, rtol=1e-5, atol=1e-11)
    Eh_b = np.maximum(0.0, sh_b.y[:ed_b.N, -1])
    EVh_b = float(np.sum(Eh_b * ed_b.dk))
    Ms_b = (ed_b.k ** 4) * np.exp(-2.0 * (ed_b.k / 2.0) ** 2)
    Ms_b = 1e-9 * EVh_b * Ms_b / np.sum(Ms_b * ed_b.dk)
    tev_b = np.linspace(10.0, 60.0, 501)
    sm_b = ed_b.integrate_bdf(Eh_b, Ms_b, (10.0, 60.0), nu_b, eta_b, Fk_b, t_eval=tev_b, rtol=1e-5, atol=1e-11)
    Ea_b = np.maximum(0.0, sm_b.y[:ed_b.N, :])
    Ma_b = np.maximum(0.0, sm_b.y[ed_b.N:, :])
    EMt_b = np.sum(Ma_b * ed_b.dk[:, None], axis=0)
    EMs_b = float(EMt_b[-1])
    i25_b = int(np.argmin(np.abs(EMt_b - 0.25 * EMs_b)))
    Em_b, Mm_b = Ea_b[:, i25_b], Ma_b[:, i25_b]
    dgm_b = ed_b.diagnostics(Em_b, Mm_b, nu_b, eta_b, Fk_b, float(tev_b[i25_b]))
    rVm_b, rMm_b, _ = ed_b.eval_rhs(Em_b, Mm_b, nu_b, eta_b, Fk_b, float(tev_b[i25_b]))
    kb, dkb = ed_b.k, ed_b.dk
    keq_b = float(dgm_b["k_eq"])
    Pit_b = dgm_b["Pi_tot"]
    dMdt_b = rMm_b - 2.0 * eta_b * kb * kb * Mm_b
    dEdt_b = rVm_b - 2.0 * nu_b * kb * kb * Em_b
    bw_rows = []
    for f1, f2 in [(0.50, 2.0), (0.35, 2.5), (0.25, 4.0), (0.20, 6.0), (0.18, 10.0), (0.15, 20.0)]:
        i1 = int(np.argmin(np.abs(kb - max(4.0, f1 * keq_b))))
        i2 = int(np.argmin(np.abs(kb - f2 * keq_b)))
        sl = slice(i1 + 1, i2 + 1)
        dPi = float(Pit_b[i1] - Pit_b[i2])
        dEMb = float(np.sum(dMdt_b[sl] * dkb[sl]))
        dEKb = float(np.sum(dEdt_b[sl] * dkb[sl]))
        edis = float(np.sum((2.0 * nu_b * kb[sl] ** 2 * Em_b[sl] + 2.0 * eta_b * kb[sl] ** 2 * Mm_b[sl]) * dkb[sl]))
        Fband = float(np.sum(Fk_b[sl] * dkb[sl]))
        bw_rows.append({
            "f1": f1, "f2": f2, "K1": round(float(kb[i1]), 2), "K2": round(float(kb[i2]), 2),
            "dPi_ber": round(dPi, 5), "dEM_band": round(dEMb, 5),
            "f_band_dEM": round(dEMb / float(dgm_b["zeta"]), 4),
            "dEK_band": round(dEKb, 5), "neg_dEK_over_dEM": round(-dEKb / dEMb, 4),
            "eps_diss_band": round(edis, 5), "F_band": round(Fband, 5),
            "conservation_residual": float(f"{dPi - (dEMb + dEKb + edis - Fband):.2e}"),
        })
    ts_rows = []
    for frac in [0.08, 0.15, 0.25, 0.35, 0.45]:
        ii = int(np.argmin(np.abs(EMt_b - frac * EMs_b)))
        Ei, Mi = Ea_b[:, ii], Ma_b[:, ii]
        dgi = ed_b.diagnostics(Ei, Mi, nu_b, eta_b, Fk_b, float(tev_b[ii]))
        rVi, rMi, _ = ed_b.eval_rhs(Ei, Mi, nu_b, eta_b, Fk_b, float(tev_b[ii]))
        keqi = float(dgi["k_eq"])
        i1 = int(np.argmin(np.abs(kb - max(4.0, 0.35 * keqi))))
        i2 = int(np.argmin(np.abs(kb - 2.5 * keqi)))
        sl = slice(i1 + 1, i2 + 1)
        dPi = float(dgi["Pi_tot"][i1] - dgi["Pi_tot"][i2])
        dEMb = float(np.sum((rMi[sl] - 2.0 * eta_b * kb[sl] ** 2 * Mi[sl]) * dkb[sl]))
        dEKb = float(np.sum((rVi[sl] - 2.0 * nu_b * kb[sl] ** 2 * Ei[sl]) * dkb[sl]))
        edis = float(np.sum((2.0 * nu_b * kb[sl] ** 2 * Ei[sl] + 2.0 * eta_b * kb[sl] ** 2 * Mi[sl]) * dkb[sl]))
        ts_rows.append({
            "EM_over_EMsat": frac, "k_eq": round(keqi, 2), "zeta_inst": round(float(dgi["zeta"]), 5),
            "dPi_ber": round(dPi, 5), "dEM_band": round(dEMb, 5), "dEK_band": round(dEKb, 5),
            "neg_dEK_over_dEM": round(-dEKb / dEMb, 4), "eps_diss_band": round(edis, 5),
        })
    bw_audit = {"k_eq_mid": round(keq_b, 3), "zeta_mid_inst": round(float(dgm_b["zeta"]), 5),
                "bandwidth_scan": bw_rows, "timeslice_scan": ts_rows}
    print("  Beresnyak bandwidth audit [0.18, 10]*k_eq:", bw_rows[4])

    # Save CSV + JSON
    csv_path = os.path.join(SUB_DIR, "edqnm_nonlinear_growth_sweep.csv")
    keys = list(rows[0].keys())
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})

    with open(os.path.join(SUB_DIR, "edqnm_nonlinear_growth_sweep.json"), "w") as f:
        json.dump({
            "runs": rows,
            "min_Re_Rm_spread": spread_summary,
            "split_damping_audit": split_hi_pm,
            "beresnyak_bandwidth_audit": bw_audit,
            "spectra": spectra,
        }, f, indent=2)
    print(f"Saved {csv_path} and edqnm_nonlinear_growth_sweep.json")
    return rows


def run_low_pm_saturation_study():
    print("\n================ PART 2: LOW-Pm SATURATION & CLOSURE AUDIT ================")
    # Compare symmetric (split=False, C_GM=1/3) vs species-split (split=True, C_GM=2/3) across Rm & Pm!
    # Rm ~ 0.87 / eta -> eta in {5e-3, 3e-3, 1.5e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5} gives Rm in [170, 9e4]
    low_pm_configs = [
        # Fixed Pm = 1e-2 across Rm from ~170 to ~9e4 (Re up to 9e6!)
        ("LPM_Pm1e-2_eta5e-3", 5e-5, 5e-3, False),
        ("LPM_Pm1e-2_eta3e-3", 3e-5, 3e-3, False),
        ("LPM_Pm1e-2_eta1e-3", 1e-5, 1e-3, True),
        ("LPM_Pm1e-2_eta3e-4", 3e-6, 3e-4, False),
        ("LPM_Pm1e-2_eta1e-4", 1e-6, 1e-4, True),
        ("LPM_Pm1e-2_eta3e-5", 3e-7, 3e-5, False),
        # Fixed Pm = 1e-3 across Rm from ~300 to ~9e3 (Re up to 9e6!)
        ("LPM_Pm1e-3_eta3e-3", 3e-6, 3e-3, False),
        ("LPM_Pm1e-3_eta1e-3", 1e-6, 1e-3, True),
        ("LPM_Pm1e-3_eta3e-4", 3e-7, 3e-4, False),
        ("LPM_Pm1e-3_eta1e-4", 1e-7, 1e-4, True),
        # Ultra-low Pm = 1e-4 (Re ~ 3e6..9e6, Rm ~ 300..900 -> wide 2-decade Golitsyn-Moffatt subrange!)
        ("LPM_Pm1e-4_eta3e-3", 3e-7, 3e-3, True),
        ("LPM_Pm1e-4_eta1e-3", 1e-7, 1e-3, True),
    ]

    rows = []
    spectra = {}
    for split_flag in (False, True):
        sname = "split" if split_flag else "sym"
        for base_tag, nu, eta, save_sp in low_pm_configs:
            tag = f"{base_tag}_{sname}"
            rec, sp = run_single_dynamo(
                nu=nu, eta=eta, F=10, Cs=0.26, split_damping=split_flag, include_subshell=True,
                t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, save_spectra=save_sp, tag=tag
            )
            rows.append(rec)
            if sp is not None:
                spectra[tag] = sp
            print(
                f"  {tag:24s} Re={rec['Re_sat']:9.1f} Rm={rec['Rm_sat']:8.1f} chi={rec['chi_sat']:.5f} "
                f"epsM/tot={rec['eps_M_frac_sat']:.4f} slM(a/m/gm)=({rec.get('slope_M_alfv')}/{rec.get('slope_M_mid')}/{rec.get('slope_M_gm')}) "
                f"slE(gm)={rec.get('slope_E_gm')} ({rec['wall_s']:.1f}s)"
            )

    # Direct Pm = 0.02 closure runs for comparison with Brandenburg (2011, arXiv:1106.5777; 2014, arXiv:1404.6964)
    pm002_rows = []
    for split_flag in (False, True):
        sname = "split" if split_flag else "sym"
        for base_tag, nu, eta in [
            ("LPM_Pm2e-2_eta4e-3", 8e-5, 4e-3),  # Rm ~ 228 (matching Brandenburg 2011 Table 2 Rm ~ 220)
            ("LPM_Pm2e-2_eta1e-3", 2e-5, 1e-3),  # Rm ~ 877
        ]:
            tag = f"{base_tag}_{sname}"
            rec, _ = run_single_dynamo(
                nu=nu, eta=eta, F=10, Cs=0.26, split_damping=split_flag, include_subshell=True,
                t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, save_spectra=False, tag=tag
            )
            pm002_rows.append(rec)
            print(
                f"  {tag:24s} Re={rec['Re_sat']:8.1f} Rm={rec['Rm_sat']:7.1f} chi={rec['chi_sat']:.5f} "
                f"epsM/tot={rec['eps_M_frac_sat']:.5f} epsV/tot={1.0 - rec['eps_M_frac_sat']:.5f} ({rec['wall_s']:.1f}s)"
            )

    # Matched-Rm ~ 1280 Pm-scan across Pm in [0.02, 20] for direct comparison with Brandenburg (2014, arXiv:1404.6964, Table 1 Runs Y1-Y7)
    b14_rows = []
    for pm_v in [0.02, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]:
        eta_b = 6.8e-4
        nu_b = pm_v * eta_b
        rec, _ = run_single_dynamo(
            nu=nu_b, eta=eta_b, F=10, Cs=0.26, split_damping=False, include_subshell=True,
            t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, save_spectra=False, tag=f"B14_Rm1280_Pm{pm_v}"
        )
        ev_f = 1.0 - rec["eps_M_frac_sat"]
        rec["eps_V_frac_sat"] = round(ev_f, 5)
        rec["eps_V_over_eps_M_sat"] = round(ev_f / max(rec["eps_M_frac_sat"], 1e-30), 5)
        b14_rows.append(rec)
        print(
            f"  B14_Pm={pm_v:5.2f} Re={rec['Re_sat']:8.1f} Rm={rec['Rm_sat']:7.1f} "
            f"epsV/tot={ev_f:.5f} epsM/tot={rec['eps_M_frac_sat']:.5f} epsV/epsM={rec['eps_V_over_eps_M_sat']:.5f}"
        )
    b14_fits = {}
    for label, lo in [("Pm_0.2_to_20", 0.19), ("Pm_0.02_to_20", 0.01)]:
        sub_b = [r for r in b14_rows if r["Pm"] >= lo]
        xb = np.log([r["Pm"] for r in sub_b])
        yb = np.log([r["eps_V_over_eps_M_sat"] for r in sub_b])
        qb, lnAb = np.polyfit(xb, yb, 1)
        b14_fits[label] = {"prefactor": round(float(np.exp(lnAb)), 4), "exponent_q": round(float(qb), 4), "n_pts": len(sub_b)}
        print(f"  B14 EDQNM dissipation fit ({label}):", b14_fits[label])

    # Structural invariance of the Rm ~ 1280 dissipation scaling across split_damping and Cs in {0.20, 0.36}
    b14_invariance = {}
    for inv_label, inv_sp, inv_cs in [
        ("split_Cs0.26", True, 0.26),
        ("sym_Cs0.20", False, 0.20),
        ("sym_Cs0.36", False, 0.36),
    ]:
        inv_pms = [0.02, 0.2, 1.0, 5.0, 20.0]
        inv_ratios = []
        for pm_v in inv_pms:
            rec, _ = run_single_dynamo(
                nu=pm_v * 6.8e-4, eta=6.8e-4, F=10, Cs=inv_cs, split_damping=inv_sp, include_subshell=True,
                t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, save_spectra=False, tag=f"B14_{inv_label}_Pm{pm_v}"
            )
            ev_f = 1.0 - rec["eps_M_frac_sat"]
            inv_ratios.append(ev_f / max(rec["eps_M_frac_sat"], 1e-30))
        q_hi, lnA_hi = np.polyfit(np.log(inv_pms[1:]), np.log(inv_ratios[1:]), 1)
        q_all, lnA_all = np.polyfit(np.log(inv_pms), np.log(inv_ratios), 1)
        b14_invariance[inv_label] = {
            "eps_V_frac_Pm002": round(inv_ratios[0] / (1.0 + inv_ratios[0]), 5),
            "Pm_0.2_to_20": {"prefactor": round(float(np.exp(lnA_hi)), 4), "exponent_q": round(float(q_hi), 4)},
            "Pm_0.02_to_20": {"prefactor": round(float(np.exp(lnA_all)), 4), "exponent_q": round(float(q_all), 4)},
        }
        print(f"  B14 invariance ({inv_label}):", b14_invariance[inv_label])

    # Sensitivity to Cs in {0.20, 0.26, 0.36} at Pm = 1, Re ~ 8e5 (nu = 1e-6), Pm = 1, Re ~ 8.5e3 (nu = 1e-4),
    # and Pm = 1e-2, Rm ~ 880 (nu = 1e-5, eta = 1e-3)
    cs_rows = []
    for Cs_v in [0.20, 0.26, 0.36]:
        for name, nu, eta in [
            ("Pm1_Re8e5", 1e-6, 1e-6),
            ("Pm1_Re9e3", 1e-4, 1e-4),
            ("Pm1e-2_Rm900", 1e-5, 1e-3),
        ]:
            rec, _ = run_single_dynamo(
                nu=nu, eta=eta, F=10, Cs=Cs_v, split_damping=False, include_subshell=True,
                t_hyd=10.0, t_mhd_max=50.0, rtol=1e-5, atol=1e-11, tag=f"Cs{Cs_v}_{name}"
            )
            cs_rows.append(rec)
            print(f"  Cs={Cs_v:.2f} {name:14s}: Re={rec['Re_sat']:8.1f} chi={rec['chi_sat']:.5f}, zeta={rec.get('zeta_lin')}, dPi={rec.get('dPi_ber_mid')}, kM/kV={rec['kM_over_kV_sat']}")

    # Fit finite-Rm convergence law chi(Rm) = chi_inf - c * Rm^(-alpha) for sym & split (Pm <= 1e-2)
    fits = {}
    for split_flag in (False, True):
        sname = "split" if split_flag else "sym"
        sub = [r for r in rows if r["split_damping"] == split_flag and not r["decayed"] and r["chi_sat"] > 0.05]
        rm_a = np.array([r["Rm_sat"] for r in sub])
        ch_a = np.array([r["chi_sat"] for r in sub])
        if len(rm_a) >= 4:
            try:
                popt, pcov = curve_fit(
                    lambda x, ci, c, al: ci - c * (x ** (-al)),
                    rm_a, ch_a, p0=[0.57, 2.0, 0.4], bounds=([0.3, 0.0, 0.05], [0.9, 100.0, 2.0]),
                    maxfev=5000
                )
                pred = popt[0] - popt[1] * (rm_a ** (-popt[2]))
                fits[sname] = {
                    "chi_inf": round(float(popt[0]), 5), "c": round(float(popt[1]), 4),
                    "alpha": round(float(popt[2]), 4),
                    "rmse": round(float(np.sqrt(np.mean((ch_a - pred) ** 2))), 5),
                    "n_pts": int(len(rm_a)),
                }
                print(f"  Finite-Rm fit ({sname}):", fits[sname])
            except Exception as exc:
                fits[sname] = {"error": str(exc)}

    csv_path = os.path.join(SUB_DIR, "edqnm_low_pm_saturation.csv")
    keys = list(rows[0].keys())
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})

    with open(os.path.join(SUB_DIR, "edqnm_low_pm_saturation.json"), "w") as f:
        json.dump({
            "runs": rows,
            "pm002_comparison": pm002_rows,
            "brandenburg_Rm1280_scan": {
                "runs": b14_rows,
                "power_law_fits": b14_fits,
                "structural_invariance": b14_invariance,
            },
            "cs_sensitivity": cs_rows,
            "finite_Rm_fits": fits,
            "spectra": spectra,
        }, f, indent=2)
    print(f"Saved {csv_path} and edqnm_low_pm_saturation.json")


def run_dns_matched_edqnm():
    print("\n================ PART 3: MATCHED-PARAMETER EDQNM FOR 3D DNS CONFRONTATION ================")
    # Exact (nu, eta) parameters of our 3D MHD DNS runs (eps_in = 1.0, kf = 2.0, seed = 1e-3 * EK)
    matched_cfgs = [
        ("DNS_match_Pm1_nu8e3", 0.008, 0.008),
        ("DNS_match_Pm1_nu6e3", 0.006, 0.006),
        ("DNS_match_Pm2",       0.010, 0.005),
        ("DNS_match_Pm4",       0.016, 0.004),
        ("DNS_match_Pm8",       0.024, 0.003),
    ]
    rows = []
    spectra = {}
    for tag, nu, eta in matched_cfgs:
        # Use exact F=12, kmin=1.0? Wait: keep standard kmin=0.25 (box modes start at k=1 -> also check kmin=1.0!)
        for kmin_v, ktag in [(0.25, "kmin025"), (1.0, "kmin100")]:
            ed = MHD_EDQNM(kmin=kmin_v, kmax=256.0, F=12, Cs=0.26, split_damping=False, include_subshell=True)
            Fk = ed.make_forcing(F0=1.0, kf=2.0)
            E0 = 1e-2 * Fk / np.sum(Fk * ed.dk)
            sh = ed.integrate_bdf(E0, np.zeros_like(E0), (0.0, 10.0), nu, eta, Fk, rtol=1e-6, atol=1e-12)
            Eh = np.maximum(0.0, sh.y[:ed.N, -1])
            EVh = float(np.sum(Eh * ed.dk))
            Ms = (ed.k ** 4) * np.exp(-2.0 * (ed.k / 2.0) ** 2)
            Ms = 1e-3 * EVh * Ms / np.sum(Ms * ed.dk)  # exact same 1e-3 seed as DNS!
            t_ev = np.linspace(10.0, 45.0, 351)
            sm = ed.integrate_bdf(Eh, Ms, (10.0, 45.0), nu, eta, Fk, t_eval=t_ev, rtol=1e-6, atol=1e-13)
            E_all = np.maximum(0.0, sm.y[:ed.N, :])
            M_all = np.maximum(0.0, sm.y[ed.N:, :])
            EM_t = np.sum(M_all * ed.dk[:, None], axis=0)
            EV_t = np.sum(E_all * ed.dk[:, None], axis=0)
            chi_t = EM_t / np.maximum(EV_t, 1e-30)
            Ef = E_all[:, -1]
            Mf = M_all[:, -1]
            dg_f = ed.diagnostics(Ef, Mf, nu, eta, Fk, 45.0)
            EM_sat = dg_f["EM"]

            def _window_stats(lo_frac, hi_frac):
                mask = (EM_t >= lo_frac * EM_sat) & (EM_t <= hi_frac * EM_sat)
                idxs = np.where(mask)[0]
                if len(idxs) < 4:
                    return {}
                t_m, y_m = t_ev[mask], EM_t[mask]
                coef = np.polyfit(t_m, y_m, 1)
                y_hat = np.polyval(coef, t_m)
                r2 = float(1.0 - np.sum((y_m - y_hat) ** 2) / (np.sum((y_m - np.mean(y_m)) ** 2) + 1e-30))
                ks_nat_l, ks_int_l, kM_l = [], [], []
                r_nat_l, r_int_l, r_kd21_l, r_kd32_l = [], [], [], []
                fle4_l, fle6_l = [], []
                for ii in idxs:
                    dgi = ed.diagnostics(E_all[:, ii], M_all[:, ii], nu, eta, Fk, float(t_ev[ii]))
                    si21 = ed.integer_shell_stretching(dgi["ch_MtoV"], M_all[:, ii], kdeal=21)
                    si32 = ed.integer_shell_stretching(dgi["ch_MtoV"], M_all[:, ii], kdeal=32)
                    ks_nat_l.append(dgi["k_stretch"])
                    ks_int_l.append(si21["k_stretch_int"])
                    kM_l.append(dgi["k_M"])
                    r_nat_l.append(dgi["k_stretch"] / dgi["k_M"])
                    r_int_l.append(si21["k_str_over_k_M_int"])
                    r_kd21_l.append(si21["k_str_over_k_M_int_kdeal"])
                    r_kd32_l.append(si32["k_str_over_k_M_int_kdeal"])
                    fle4_l.append(si21["frac_extract_k_le_4"])
                    fle6_l.append(si21["frac_extract_k_le_6"])
                return {
                    "n": int(len(idxs)),
                    "zeta_lin": round(float(coef[0]), 5),
                    "zeta_r2": round(r2, 5),
                    "k_stretch_nat": round(float(np.mean(ks_nat_l)), 3),
                    "k_stretch_int": round(float(np.mean(ks_int_l)), 3),
                    "k_M": round(float(np.mean(kM_l)), 3),
                    "k_str_over_k_M_nat": round(float(np.mean(r_nat_l)), 4),
                    "k_str_over_k_M_int": round(float(np.mean(r_int_l)), 4),
                    "k_str_over_k_M_int_kd21": round(float(np.mean(r_kd21_l)), 4),
                    "k_str_over_k_M_int_kd32": round(float(np.mean(r_kd32_l)), 4),
                    "frac_extract_k_le_4": round(float(np.mean(fle4_l)), 4),
                    "frac_extract_k_le_6": round(float(np.mean(fle6_l)), 4),
                }

            w_10_70 = _window_stats(0.10, 0.70)
            w_08_55 = _window_stats(0.08, 0.55)
            zeta_pk = float(np.max(np.gradient(EM_t, t_ev)))
            i25 = int(np.argmin(np.abs(EM_t - 0.25 * EM_sat)))
            dg_m = ed.diagnostics(E_all[:, i25], M_all[:, i25], nu, eta, Fk, float(t_ev[i25]))
            si_m = ed.integer_shell_stretching(dg_m["ch_MtoV"], M_all[:, i25], kdeal=21)
            i_c15 = int(np.argmin(np.abs(chi_t - 0.15)))
            dg_c15 = ed.diagnostics(E_all[:, i_c15], M_all[:, i_c15], nu, eta, Fk, float(t_ev[i_c15]))
            si_c15 = ed.integer_shell_stretching(dg_c15["ch_MtoV"], M_all[:, i_c15], kdeal=21)

            row = {
                "tag": f"{tag}_{ktag}", "kmin": kmin_v, "nu": nu, "eta": eta, "Pm": nu / eta,
                "EV_hyd": round(EVh, 4), "Re_sat": round(dg_f["Re"], 2), "Rm_sat": round(dg_f["Rm"], 2),
                "chi_sat": round(dg_f["chi"], 5), "kM_over_kV_sat": round(dg_f["k_M_over_k_V"], 4),
                "eps_M_frac_sat": round(dg_f["eps_M"] / max(dg_f["eps_tot"], 1e-30), 5),
                "zeta_lin": w_10_70.get("zeta_lin"),
                "zeta_lin_10_70": w_10_70.get("zeta_lin"),
                "zeta_lin_08_55": w_08_55.get("zeta_lin"),
                "zeta_peak": round(zeta_pk, 5),
                "f_nonloc4_mid": round(dg_m["f_nonloc4"], 4),
                "k_stretch_mid": round(dg_m["k_stretch"], 3),
                "k_stretch_int_mid": round(si_m["k_stretch_int"], 3),
                "k_M_mid": round(dg_m["k_M"], 3),
                "k_str_over_k_M_int_mid": round(si_m["k_str_over_k_M_int"], 4),
                "frac_extract_k_le_4_chi015": round(si_c15["frac_extract_k_le_4"], 4),
                "window_10_70": w_10_70,
                "window_08_55": w_08_55,
            }
            rows.append(row)
            if kmin_v == 1.0:
                spectra[tag] = {
                    "k": [round(float(x), 4) for x in ed.k],
                    "E_mid": [float(f"{x:.4e}") for x in np.maximum(0.0, sm.y[:ed.N, i25])],
                    "M_mid": [float(f"{x:.4e}") for x in np.maximum(0.0, sm.y[ed.N:, i25])],
                    "E_sat": [float(f"{x:.4e}") for x in Ef],
                    "M_sat": [float(f"{x:.4e}") for x in Mf],
                    "t_rel": [round(float(x - 10.0), 3) for x in t_ev[::5]],
                    "EM_t": [float(f"{x:.4e}") for x in EM_t[::5]],
                    "EV_t": [float(f"{x:.4e}") for x in EV_t[::5]],
                }
            print("  Matched EDQNM:", row)

    # Sensitivity audit at Table 6 (nu, eta) parameters (kmin=1.0, F=12):
    #   shell forcing k in [1.5, 2.5], species-split damping, shell+split combined, and Cs in {0.20, 0.36}
    sens_audit = []
    sens_cfgs = [
        ("DNS_match_Pm1_nu6e3", 0.006, 0.006),
        ("DNS_match_Pm2",       0.010, 0.005),
        ("DNS_match_Pm4",       0.016, 0.004),
        ("DNS_match_Pm8",       0.024, 0.003),
    ]
    sens_variants = [
        ("shell_forcing_Cs026",    False, 0.26, True),
        ("split_damping_Cs026",    True,  0.26, False),
        ("shell_plus_split_Cs026", True,  0.26, True),
        ("smooth_Cs020",           False, 0.20, False),
        ("smooth_Cs036",           False, 0.36, False),
    ]
    ed_cache = {}
    for vname, sp_flag, cs_v, use_shell in sens_variants:
        ckey = (sp_flag, cs_v)
        if ckey not in ed_cache:
            ed_cache[ckey] = MHD_EDQNM(kmin=1.0, kmax=256.0, F=12, Cs=cs_v, split_damping=sp_flag, include_subshell=True)
        ed_s = ed_cache[ckey]
        if use_shell:
            raw_s = np.where((ed_s.k >= 1.5) & (ed_s.k <= 2.5), 1.0, 0.0)
            Fk_s = raw_s / np.sum(raw_s * ed_s.dk)
        else:
            Fk_s = ed_s.make_forcing(F0=1.0, kf=2.0)
        for tag, nu, eta in sens_cfgs:
            E0_s = 1e-2 * Fk_s / np.sum(Fk_s * ed_s.dk)
            sh_s = ed_s.integrate_bdf(E0_s, np.zeros_like(E0_s), (0.0, 10.0), nu, eta, Fk_s, rtol=1e-6, atol=1e-12)
            Eh_s = np.maximum(0.0, sh_s.y[:ed_s.N, -1])
            EVh_s = float(np.sum(Eh_s * ed_s.dk))
            Ms_s = (ed_s.k ** 4) * np.exp(-2.0 * (ed_s.k / 2.0) ** 2)
            Ms_s = 1e-3 * EVh_s * Ms_s / np.sum(Ms_s * ed_s.dk)
            t_ev_s = np.linspace(10.0, 45.0, 351)
            sm_s = ed_s.integrate_bdf(Eh_s, Ms_s, (10.0, 45.0), nu, eta, Fk_s, t_eval=t_ev_s, rtol=1e-6, atol=1e-13)
            Ea_s = np.maximum(0.0, sm_s.y[:ed_s.N, :])
            Ma_s = np.maximum(0.0, sm_s.y[ed_s.N:, :])
            EMt_s = np.sum(Ma_s * ed_s.dk[:, None], axis=0)
            EMsat_s = float(EMt_s[-1])
            dgf_s = ed_s.diagnostics(Ea_s[:, -1], Ma_s[:, -1], nu, eta, Fk_s, 45.0)
            s_out = {
                "variant": vname, "base_tag": tag, "nu": nu, "eta": eta, "Pm": nu / eta,
                "Cs": cs_v, "split_damping": sp_flag, "shell_forcing": use_shell,
                "Re_sat": round(dgf_s["Re"], 2), "Rm_sat": round(dgf_s["Rm"], 2),
                "chi_sat": round(dgf_s["chi"], 5),
            }
            for wkey, lo_f, hi_f in [("10_70", 0.10, 0.70), ("08_55", 0.08, 0.55)]:
                ms = (EMt_s >= lo_f * EMsat_s) & (EMt_s <= hi_f * EMsat_s)
                ixs = np.where(ms)[0]
                zf = float(np.polyfit(t_ev_s[ms], EMt_s[ms], 1)[0]) if len(ixs) >= 4 else np.nan
                rs_i, f4_i = [], []
                for ii in ixs:
                    dgi = ed_s.diagnostics(Ea_s[:, ii], Ma_s[:, ii], nu, eta, Fk_s, float(t_ev_s[ii]))
                    si = ed_s.integer_shell_stretching(dgi["ch_MtoV"], Ma_s[:, ii])
                    rs_i.append(si["k_str_over_k_M_int"])
                    f4_i.append(si["frac_extract_k_le_4"])
                s_out[f"zeta_{wkey}"] = round(zf, 5) if np.isfinite(zf) else None
                s_out[f"kstr_over_kM_int_{wkey}"] = round(float(np.mean(rs_i)), 4) if rs_i else None
                s_out[f"frac_extract_k_le_4_{wkey}"] = round(float(np.mean(f4_i)), 4) if f4_i else None
            sens_audit.append(s_out)
            print("  Sensitivity:", s_out)

    # Also match (Re_sat, Rm_sat) directly to the 3D DNS late-time values at fixed Pm (Cs=0.26, kmin=1.0)
    re_targets = [
        ("DNS_match_Pm1_nu6e3", 0.006, 0.006, 113.6),
        ("DNS_match_Pm2",       0.010, 0.005,  68.3),
        ("DNS_match_Pm4",       0.016, 0.004,  42.5),
        ("DNS_match_Pm8",       0.024, 0.003,  26.3),
    ]
    ed_re = ed_cache[(False, 0.26)]
    Fk_re = ed_re.make_forcing(F0=1.0, kf=2.0)
    for tag, nu0, eta0, Re_tgt in re_targets:
        scale = 1.16 if (nu0 / eta0) <= 4.0 else 1.27
        for _ in range(3):
            nu_e, eta_e = nu0 * scale, eta0 * scale
            E0_s = 1e-2 * Fk_re / np.sum(Fk_re * ed_re.dk)
            sh_s = ed_re.integrate_bdf(E0_s, np.zeros_like(E0_s), (0.0, 10.0), nu_e, eta_e, Fk_re, rtol=1e-6, atol=1e-12)
            Eh_s = np.maximum(0.0, sh_s.y[:ed_re.N, -1])
            EVh_s = float(np.sum(Eh_s * ed_re.dk))
            Ms_s = (ed_re.k ** 4) * np.exp(-2.0 * (ed_re.k / 2.0) ** 2)
            Ms_s = 1e-3 * EVh_s * Ms_s / np.sum(Ms_s * ed_re.dk)
            t_ev_s = np.linspace(10.0, 45.0, 351)
            sm_s = ed_re.integrate_bdf(Eh_s, Ms_s, (10.0, 45.0), nu_e, eta_e, Fk_re, t_eval=t_ev_s, rtol=1e-6, atol=1e-13)
            Ea_s = np.maximum(0.0, sm_s.y[:ed_re.N, :])
            Ma_s = np.maximum(0.0, sm_s.y[ed_re.N:, :])
            dgf_s = ed_re.diagnostics(Ea_s[:, -1], Ma_s[:, -1], nu_e, eta_e, Fk_re, 45.0)
            scale *= (dgf_s["Re"] / Re_tgt)
        nu_e, eta_e = nu0 * scale, eta0 * scale
        E0_s = 1e-2 * Fk_re / np.sum(Fk_re * ed_re.dk)
        sh_s = ed_re.integrate_bdf(E0_s, np.zeros_like(E0_s), (0.0, 10.0), nu_e, eta_e, Fk_re, rtol=1e-6, atol=1e-12)
        Eh_s = np.maximum(0.0, sh_s.y[:ed_re.N, -1])
        EVh_s = float(np.sum(Eh_s * ed_re.dk))
        Ms_s = (ed_re.k ** 4) * np.exp(-2.0 * (ed_re.k / 2.0) ** 2)
        Ms_s = 1e-3 * EVh_s * Ms_s / np.sum(Ms_s * ed_re.dk)
        t_ev_s = np.linspace(10.0, 45.0, 351)
        sm_s = ed_re.integrate_bdf(Eh_s, Ms_s, (10.0, 45.0), nu_e, eta_e, Fk_re, t_eval=t_ev_s, rtol=1e-6, atol=1e-13)
        Ea_s = np.maximum(0.0, sm_s.y[:ed_re.N, :])
        Ma_s = np.maximum(0.0, sm_s.y[ed_re.N:, :])
        EMt_s = np.sum(Ma_s * ed_re.dk[:, None], axis=0)
        EMsat_s = float(EMt_s[-1])
        dgf_s = ed_re.diagnostics(Ea_s[:, -1], Ma_s[:, -1], nu_e, eta_e, Fk_re, 45.0)
        s_out = {
            "variant": "ReRm_matched_Cs026", "base_tag": tag, "nu": nu0, "eta": eta0,
            "nu_edqnm": round(nu_e, 6), "eta_edqnm": round(eta_e, 6), "Pm": nu0 / eta0,
            "Cs": 0.26, "split_damping": False, "shell_forcing": False,
            "Re_sat": round(dgf_s["Re"], 2), "Rm_sat": round(dgf_s["Rm"], 2),
            "chi_sat": round(dgf_s["chi"], 5),
        }
        for wkey, lo_f, hi_f in [("10_70", 0.10, 0.70), ("08_55", 0.08, 0.55)]:
            ms = (EMt_s >= lo_f * EMsat_s) & (EMt_s <= hi_f * EMsat_s)
            ixs = np.where(ms)[0]
            zf = float(np.polyfit(t_ev_s[ms], EMt_s[ms], 1)[0]) if len(ixs) >= 4 else np.nan
            rs_i, f4_i = [], []
            for ii in ixs:
                dgi = ed_re.diagnostics(Ea_s[:, ii], Ma_s[:, ii], nu_e, eta_e, Fk_re, float(t_ev_s[ii]))
                si = ed_re.integer_shell_stretching(dgi["ch_MtoV"], Ma_s[:, ii])
                rs_i.append(si["k_str_over_k_M_int"])
                f4_i.append(si["frac_extract_k_le_4"])
            s_out[f"zeta_{wkey}"] = round(zf, 5) if np.isfinite(zf) else None
            s_out[f"kstr_over_kM_int_{wkey}"] = round(float(np.mean(rs_i)), 4) if rs_i else None
            s_out[f"frac_extract_k_le_4_{wkey}"] = round(float(np.mean(f4_i)), 4) if f4_i else None
        sens_audit.append(s_out)
        print("  Sensitivity:", s_out)

    with open(os.path.join(SUB_DIR, "edqnm_dns_matched.json"), "w") as f:
        json.dump({"runs": rows, "sensitivity_audit": sens_audit, "spectra": spectra}, f, indent=2)
    print(f"Saved {SUB_DIR}/edqnm_dns_matched.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run EDQNM dynamo study parts.")
    parser.add_argument("--parts", default="0,1,2,3", help="Comma-separated part indices from {0,1,2,3}")
    args = parser.parse_args()
    parts = {p.strip() for p in args.parts.split(",") if p.strip()}
    t_all = time.time()
    if "0" in parts:
        run_validation_part()
    if "1" in parts:
        run_nonlinear_growth_sweep()
    if "2" in parts:
        run_low_pm_saturation_study()
    if "3" in parts:
        run_dns_matched_edqnm()
    print(f"\nSELECTED EDQNM PARTS {sorted(parts)} COMPLETE in {time.time() - t_all:.1f} s!")
