"""Main production solver for PC-008508:
Real-time evolution of critical baryon correlations through freeze-out.

Reports separated total, non-critical, and coupled critical observables:
  1. Full coupled baryon correlator W_nn^full(tau_f, Q), non-critical baseline
     W_nn^nc(tau_f, Q) (same background with c_p^sing=0, xi=xi_0, zeta_crit=0),
     coupled critical contribution W_nn^crit = W_nn^full - W_nn^nc, and the
     constant-D0 no-slowing-down control (critical_slowing_down=False: replaces
     the Kawasaki critical diffusivity factor in lambda_crit by D0 while keeping
     the full static singular susceptibility c_p^{sing,+}/(1+(Q xi)^2)), compared
     against W_nn^{eq,full}, W_nn^{eq,nc}, and W_nn^{eq,crit} = W_nn^{eq,full} - W_nn^{eq,nc}:
       R_full/eq = I_full / I_eq_full,  R_nc/eq_nc = I_nc / I_eq_nc,
       I_crit / I_nc,  I_crit / I_eq_nc,  I_crit / I_eq_crit,  I_eq_crit / I_eq_nc,
       and the isolated critical-slowing-down ratio I_crit^H / I_crit^{ctrl}.
  2. Slow entropy-per-baryon correlator W_mm^full, W_mm^nc, W_mm^crit vs equilibrium.
  3. Secondary diagnostic: isolated strictly-positive critical-mode approximation
     (c_p^{sing,+} = max(c_p^{sing}, 0), decoupled fixed-p projection delta_n = n_m delta_m_sing),
     reported separately from the primary coupled 4x4 critical difference.
  4. Exact unequal-time connected correlator W_nn(tau, tau'; Q) = sqrt(tau*tau') C_nn(tau, tau'; Q)
     and unscaled C_nn(tau, tau'; Q) for both full and coupled critical (full - nc) correlators,
     plus exact retarded propagator G^R_{nn}(tau, tau'; Q).
  5. Real-space equal-time & unequal-time coupled critical correlators Delta x^2 W_tilde_nn^crit
     on a wide Q_max=16 fm^-1 cosine-tapered grid and r <= 16 fm window.
  6. Initial-condition sensitivity scan (T_i, tau_i, and init_equilibrium=True vs False)
     plus consistent chemical freeze-out curve scans (fixed T_i=160 MeV on CEP-C;
     fixed initial offset T_i - T_co(mu_i) = 20 MeV and 15 MeV on CEP-B).
  7. Transport/orientation scan, mapping sensitivity, and 1+1D radial-flow background
     (all decomposed into full, non-critical, and coupled critical parts).
  8. Convergence tables (dtau, Q grid/cutoff, radial Nr) including coupled critical observables.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import brentq

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

import qcd_ising_hydro_eos as qe
import hydro_modelh as hm

HBARC = qe.HBARC


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def find_crossing_tau(traj: Dict, eos: qe.QCDIsingEoS, delta_Tf: float = 6.0) -> Tuple[float, float, float]:
    taus, Ts, mus = traj["tau"], traj["T"], traj["mu"]
    diffs = np.array([T - eos.freezeout_T(float(mu), delta_Tf=delta_Tf) for T, mu in zip(Ts, mus)])
    for i in range(len(diffs) - 1):
        if diffs[i] >= 0.0 and diffs[i + 1] <= 0.0:
            f = diffs[i] / max(diffs[i] - diffs[i + 1], 1e-15)
            return (
                float(taus[i] + f * (taus[i + 1] - taus[i])),
                float(Ts[i] + f * (Ts[i + 1] - Ts[i])),
                float(mus[i] + f * (mus[i + 1] - mus[i])),
            )
    return float(taus[-1]), float(Ts[-1]), float(mus[-1])


def andronic_freezeout_T(mu_MeV: float) -> float:
    mu_g = mu_MeV / 1000.0
    return 1000.0 * (0.166 - 0.139 * mu_g ** 2 - 0.053 * mu_g ** 4)


def solve_Ti_fixed_offset_above_co(
    eos: qe.QCDIsingEoS,
    m_target: float,
    dT_above_co: float,
    mu_guess: float = 635.0,
    T_scan_lo: float = 108.0,
    T_scan_hi: float = 165.0,
) -> Tuple[float, float]:
    """Solve consistently for (T_i, mu_i) on isentrope s/n = m_target such that
    T_i - T_co(mu_i) = dT_above_co exactly (no ad-hoc fallback)."""
    def g(T: float) -> float:
        mu = eos.solve_mu_for_m(T, m_target, mu_guess=mu_guess, mu_min=100.0, mu_max=1000.0)
        return (T - eos.crossover_T(mu)) - dT_above_co

    Ts = np.linspace(T_scan_lo, T_scan_hi, 115)
    prev_T: Optional[float] = None
    prev_g: Optional[float] = None
    for T in Ts:
        try:
            gv = g(float(T))
        except Exception:
            continue
        if prev_g is not None and prev_g * gv <= 0.0:
            T_sol = float(brentq(g, prev_T, float(T), xtol=1e-7, rtol=1e-9))
            mu_sol = float(eos.solve_mu_for_m(T_sol, m_target, mu_guess=mu_guess, mu_min=100.0, mu_max=1000.0))
            return T_sol, mu_sol
        prev_T, prev_g = float(T), gv
    raise ValueError(f"Could not bracket T_i - T_co(mu_i) = {dT_above_co} MeV for m={m_target}")


def proton_acceptance_kernel(
    Qs: np.ndarray,
    tau_f: float,
    T_f_MeV: float,
    m_p_MeV: float = 938.272,
    y_max: float = 1.0,
) -> np.ndarray:
    """Cooper-Frye acceptance kernel K(Q; y_max, tau_f, T_f) from 2204.00639 Eq. (62)."""
    T_f = T_f_MeV / HBARC
    m_p = m_p_MeV / HBARC
    etas = np.linspace(-4.0, 4.0, 161)
    ch = np.cosh(etas)
    w_eta = (ch ** (-2.5)) * np.exp(-2.0 * m_p * ch / T_f)
    K_Q = np.zeros_like(Qs)
    for i, Q in enumerate(Qs):
        sinc2 = y_max * y_max if Q < 1e-12 else (math.sin(tau_f * Q * y_max) / (tau_f * Q)) ** 2
        gauss = np.exp(-(Q * Q * tau_f * tau_f * T_f) / (m_p * ch))
        K_Q[i] = sinc2 * float(np.trapezoid(w_eta * gauss, etas))
    return K_Q


def proton_acceptance_integrals(
    Qs: np.ndarray,
    W_full: np.ndarray,
    W_nc: np.ndarray,
    W_eq_full: np.ndarray,
    W_eq_nc: np.ndarray,
    tau_f: float,
    T_f_MeV: float,
    W_crit_pos: Optional[np.ndarray] = None,
    W_crit_pos_eq: Optional[np.ndarray] = None,
    m_p_MeV: float = 938.272,
    y_max: float = 1.0,
) -> Dict:
    """Acceptance-integrated baryon fluctuation ratios separating full, non-critical, and coupled critical parts."""
    K_Q = proton_acceptance_kernel(Qs, tau_f, T_f_MeV, m_p_MeV=m_p_MeV, y_max=y_max)
    I_full = float(np.trapezoid(K_Q * W_full, Qs))
    I_nc = float(np.trapezoid(K_Q * W_nc, Qs))
    I_crit = I_full - I_nc
    I_eq_full = float(np.trapezoid(K_Q * W_eq_full, Qs))
    I_eq_nc = float(np.trapezoid(K_Q * W_eq_nc, Qs))
    I_eq_crit = I_eq_full - I_eq_nc

    out = {
        "R_full_eq": I_full / I_eq_full if abs(I_eq_full) > 1e-30 else float("nan"),
        "R_nc_eq_nc": I_nc / I_eq_nc if abs(I_eq_nc) > 1e-30 else float("nan"),
        "R_full_nc": I_full / I_nc if abs(I_nc) > 1e-30 else float("nan"),
        "R_eq_full_nc": I_eq_full / I_eq_nc if abs(I_eq_nc) > 1e-30 else float("nan"),
        "R_eq_crit_nc": I_eq_crit / I_eq_nc if abs(I_eq_nc) > 1e-30 else float("nan"),
        "R_crit_eq_crit": I_crit / I_eq_crit if abs(I_eq_crit) > 1e-30 else float("nan"),
        "R_crit_nc": I_crit / I_nc if abs(I_nc) > 1e-30 else float("nan"),
        "R_crit_eq_nc": I_crit / I_eq_nc if abs(I_eq_nc) > 1e-30 else float("nan"),
        "I_full": I_full,
        "I_nc": I_nc,
        "I_crit": I_crit,
        "I_eq_full": I_eq_full,
        "I_eq_nc": I_eq_nc,
        "I_eq_crit": I_eq_crit,
    }
    if W_crit_pos is not None and W_crit_pos_eq is not None:
        I_cp = float(np.trapezoid(K_Q * W_crit_pos, Qs))
        I_cp_eq = float(np.trapezoid(K_Q * W_crit_pos_eq, Qs))
        out["I_crit_pos"] = I_cp
        out["I_crit_pos_eq"] = I_cp_eq
        out["R_crit_pos_eq"] = I_cp / I_cp_eq if I_cp_eq > 1e-30 else float("nan")
    return out


def evolve_isolated_crit_mode(
    traj: Dict,
    Qs_f: np.ndarray,
    tp: hm.TransportParams,
    tau_end: float,
    orientation: str = "eta",
    n_steps: int = 800,
    tau_sources: Optional[List[float]] = None,
    init_eq: bool = True,
) -> Dict:
    """Secondary diagnostic: decoupled fixed-p clipped critical-mode approximation
    (c_p^{sing,+} = max(c_p^{sing}, 0), projected via delta_n_crit = n_m(tau) * delta_m_sing).

    NOTE: Because this single-mode construction freezes delta_p = 0 and multiplies by the
    time-dependent thermodynamic Jacobian n_m(tau), its unequal-time ratio includes
    sqrt(tau_f/tau') * [n_m(tau_f)/n_m(tau')] and does NOT obey exact Q=0 baryon conservation.
    Primary equal- and unequal-time results use the coupled 4x4 difference W_nn^crit = W_nn^full - W_nn^nc.
    """
    tau_i = float(traj["tau"][0])
    taus = np.linspace(tau_i, tau_end, n_steps + 1)
    nQ = len(Qs_f)
    if orientation == "eta":
        Qp = np.zeros(nQ); ke = Qs_f * tau_end
    elif orientation == "perp":
        Qp = Qs_f.copy(); ke = np.zeros(nQ)
    else:
        Qp = Qs_f * math.sqrt(2.0 / 3.0); ke = Qs_f * (tau_end / math.sqrt(3.0))

    xi0 = tp.xi0_fm

    def _mode_eq_and_rate(t: float):
        st = hm._interp_state_fm(traj, t)
        Q2 = Qp * Qp + (ke / t) ** 2
        Q = np.sqrt(Q2)
        xi = max(st["xi"], 1e-6)
        x = Q * xi
        x2 = x * x
        cp_reg = max(st["cp_reg"], 1e-12)
        cp_s = max(st["cp_sing"], 0.0)
        cp_Q = cp_reg + cp_s / (1.0 + x2)
        ratio = max(xi / xi0, 1.0)
        C_eq_s = (cp_s / (st["n"] ** 2 * (1.0 + x2))) / t
        if tp.mode == "H":
            gam = 2.0 * (
                tp.D0_fm * Q2 * (cp_reg / cp_Q)
                + (tp.D0_fm * xi0 / xi ** 3) * (ratio ** (3.0 - tp.z_H)) * hm.kawasaki_K(x) * (cp_s / (1.0 + x2)) / cp_Q
            )
        else:
            gam = tp.Gamma0_fm_inv * (ratio ** (-tp.z_A)) * (1.0 + x2)
        return C_eq_s, gam, st

    C0_eq, _, st0 = _mode_eq_and_rate(tau_i)
    C = C0_eq.copy() if init_eq else np.zeros(nQ)

    W_peak_eq = st0["n_m"] ** 2 * (tau_i * C0_eq)
    tau_peak_eq = tau_i

    src_indices = {}
    if tau_sources is not None:
        for ts in tau_sources:
            if tau_i <= ts <= tau_end:
                idx = int(np.argmin(np.abs(taus - ts)))
                src_indices[float(taus[idx])] = idx
    active_GR = {}
    C_at_src = {}
    nm_at_src = {}
    GR_hist = {ts: np.zeros((nQ, n_steps + 1)) for ts in src_indices}
    W_un = {ts: np.zeros((nQ, n_steps + 1)) for ts in src_indices}

    for ts, sidx in src_indices.items():
        if sidx == 0:
            active_GR[ts] = np.ones(nQ)
            C_at_src[ts] = C.copy()
            nm_at_src[ts] = st0["n_m"]
            GR_hist[ts][:, 0] = 1.0
            W_un[ts][:, 0] = (st0["n_m"] ** 2) * tau_i * C

    for k in range(n_steps):
        t0, t1 = float(taus[k]), float(taus[k + 1])
        dt = t1 - t0
        tm = 0.5 * (t0 + t1)
        C_eq_m, gam_m, _ = _mode_eq_and_rate(tm)
        em = np.exp(-gam_m * dt)
        C = em * C + (1.0 - em) * C_eq_m

        C1_eq, _, st1 = _mode_eq_and_rate(t1)
        W1_eq_nn = (st1["n_m"] ** 2) * (t1 * C1_eq)
        if W1_eq_nn[0] > W_peak_eq[0]:
            W_peak_eq = W1_eq_nn.copy()
            tau_peak_eq = t1

        for ts in list(active_GR.keys()):
            active_GR[ts] = em * active_GR[ts]
            GR_hist[ts][:, k + 1] = active_GR[ts]

        for ts, sidx in src_indices.items():
            if sidx == k + 1:
                active_GR[ts] = np.ones(nQ)
                C_at_src[ts] = C.copy()
                nm_at_src[ts] = st1["n_m"]
                GR_hist[ts][:, k + 1] = 1.0
                W_un[ts][:, k + 1] = (st1["n_m"] ** 2) * t1 * C

    stf = hm._interp_state_fm(traj, tau_end)
    Cf_eq, _, stf = _mode_eq_and_rate(tau_end)
    Wf_nn = (stf["n_m"] ** 2) * (tau_end * C)
    Wf_eq_nn = (stf["n_m"] ** 2) * (tau_end * Cf_eq)
    # Field propagator G^R_m(t, t') = exp(-int (gam/2) dt) = sqrt(exp(-int gam dt))
    for ts in GR_hist:
        GR_hist[ts] = np.sqrt(np.maximum(GR_hist[ts], 0.0))
        idx_s = int(np.argmin(np.abs(taus - ts)))
        for k in range(idx_s, n_steps + 1):
            t1 = float(taus[k])
            st1 = hm._interp_state_fm(traj, t1)
            W_un[ts][:, k] = math.sqrt(t1 * ts) * st1["n_m"] * nm_at_src[ts] * GR_hist[ts][:, k] * C_at_src[ts]

    return {
        "W_nn_crit_pos": Wf_nn,
        "W_nn_crit_pos_eq": Wf_eq_nn,
        "W_nn_crit_pos_peak_eq": W_peak_eq,
        "tau_peak_eq": tau_peak_eq,
        "GR_m": GR_hist if tau_sources is not None else None,
        "W_un_crit_pos": W_un if tau_sources is not None else None,
        "taus": taus,
    }


def sample_ratios(Qs: np.ndarray, num: np.ndarray, den: np.ndarray, q_pts=(0.0, 0.1, 0.25, 0.5, 1.0, 2.0)) -> Dict:
    out = {}
    for q in q_pts:
        nv = float(np.interp(q, Qs, num))
        dv = float(np.interp(q, Qs, den))
        out[f"Q_{q}"] = nv / dv if abs(dv) > 1e-30 else float("nan")
    return out


def sample_values(Qs: np.ndarray, arr: np.ndarray, q_pts=(0.0, 0.1, 0.25, 0.5, 1.0, 2.0)) -> Dict:
    return {f"Q_{q}": float(np.interp(q, Qs, arr)) for q in q_pts}


def smooth_hann_ift_3d(Qs: np.ndarray, W_Q: np.ndarray, rs_fm: np.ndarray) -> np.ndarray:
    """3D isotropic inverse Fourier transform of (W_Q - W_inf) using a cosine-taper window
    above 0.75*Q_max to strip the constant large-Q contact term and suppress Gibbs ringing."""
    W_sub = W_Q - W_Q[-1]
    Qmax = float(Qs[-1])
    win = np.ones_like(Qs)
    tap = Qs > 0.75 * Qmax
    win[tap] = 0.5 * (1.0 + np.cos(math.pi * (Qs[tap] - 0.75 * Qmax) / (0.25 * Qmax)))
    return hm.inverse_fourier_3d_iso(Qs, W_sub * win, rs_fm)


def main():
    t0_wall = time.time()
    print("=== PC-008508 Revised Production Run (OMP_NUM_THREADS=1) ===")
    lat = qe.LatticeRegularEoS()

    Qs = np.linspace(0.0, 8.0, 321)      # Rely on (321, 8.0); convergence checks (641, 12.0)
    Qs_ft = np.linspace(0.0, 16.0, 641)  # Wide Q grid for artifact-free spatial Fourier transform
    n_steps_main = 800                   # Rely on 800; convergence checks 1600
    rs_fm = np.linspace(0.1, 16.0, 160)  # Extended to 16 fm so CEP-A/C negative dips lie strictly inside

    results = {
        "meta": {
            "hbarc_MeV_fm": HBARC,
            "n_steps_main": n_steps_main,
            "N_Q_main": len(Qs),
            "Q_max_main": float(Qs[-1]),
            "r_max_spatial_fm": float(rs_fm[-1]),
        }
    }

    # -----------------------------------------------------------------------
    # 1. Canonical Bjorken Trajectories across 3 CEPs
    # -----------------------------------------------------------------------
    print("\n--- [1] Canonical Bjorken Trajectories ---")
    cep_specs = {
        "CEP_A_90_600":  {"eos_name": "A_w5_r1", "T_i": 110.0, "m": 6.95,  "mu_g": 620.0, "T_min": 76.0,  "f_xi": 0.5},
        "CEP_B_107_635": {"eos_name": "B_w5_r1", "T_i": 120.0, "m": 7.70,  "mu_g": 675.0, "T_min": 94.0,  "f_xi": 0.5},
        "CEP_C_116_500": {"eos_name": "C_w5_r1", "T_i": 160.0, "m": 11.15, "mu_g": 660.0, "T_min": 102.0, "f_xi": 0.5},
    }
    eos_map, trajs, fo_info = {}, {}, {}
    for key, sp in cep_specs.items():
        eos = qe.build_benchmark_eos(sp["eos_name"], f_xi=sp["f_xi"], lat_eos=lat)
        eos_map[key] = eos
        tr = hm.build_bjorken_trajectory(eos, T_i=sp["T_i"], tau_i=1.0, m_target=sp["m"],
                                         mu_guess_i=sp["mu_g"], tau_max=35.0, stop_at_T=sp["T_min"])
        trajs[key] = tr
        fo_info[key] = {
            f"dT{d}": find_crossing_tau(tr, eos, delta_Tf=float(d)) for d in (0, 2, 4, 6, 9)
        }
        i_pk = int(np.argmax([s["xi_fm"] for s in tr["states_MeV"]]))
        fo6 = fo_info[key]["dT6"]
        fo0 = fo_info[key]["dT0"]
        print(
            f"  {key}: Tc={eos.Tc:.2f}, muc={eos.cfg.mp.mu_c:.0f}, a1={math.degrees(eos.alpha1_rad):.2f} deg | "
            f"m={tr['m']:.2f}, Ti={tr['T'][0]:.1f}(mui={tr['mu'][0]:.1f})->Tco={fo0[1]:.1f}(tau={fo0[0]:.2f})->"
            f"Tf6={fo6[1]:.1f}(muf={fo6[2]:.1f},tau={fo6[0]:.2f}) | "
            f"peak tau={tr['tau'][i_pk]:.2f} ({tr['T'][i_pk]:.1f},{tr['mu'][i_pk]:.1f}) xi_max={tr['xi_max_fm']:.2f} fm | stable={tr['all_stable']}"
        )

    # -----------------------------------------------------------------------
    # 2. Core Equal-Time & Unequal-Time Analysis (Full, Non-Critical, Coupled Critical)
    # -----------------------------------------------------------------------
    print("\n--- [2] Core Equal-Time & Unequal-Time Coupled Model H vs Model A ---")
    results["canonical"] = {}
    for key in ["CEP_A_90_600", "CEP_B_107_635", "CEP_C_116_500"]:
        eos = eos_map[key]
        tr = trajs[key]
        tau_f, T_f, mu_f = fo_info[key]["dT6"]
        tau_i = float(tr["tau"][0])
        i_pk = int(np.argmax([s["xi_fm"] for s in tr["states_MeV"]]))
        tau_pk = float(tr["tau"][i_pk])
        tau_sources = sorted(set([
            tau_i,
            round(0.5 * (tau_i + tau_pk), 3),
            round(tau_pk, 3),
            round(0.5 * (tau_pk + tau_f), 3),
        ]))

        tp_H = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, eta_over_s=0.08, zeta_over_s_reg=0.05, include_zeta_crit=True)
        tp_H_ctrl = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, eta_over_s=0.08, zeta_over_s_reg=0.05, include_zeta_crit=True, critical_slowing_down=False)
        tp_A = hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, xi0_fm=0.5, eta_over_s=0.08, zeta_over_s_reg=0.05, include_zeta_crit=False)
        tp_A8 = hm.TransportParams(mode="A", Gamma0_fm_inv=8.0, xi0_fm=0.5, eta_over_s=0.08, zeta_over_s_reg=0.05, include_zeta_crit=False)

        # Primary: Full 4x4 coupled (eps, n, g_perp, g_eta) with critical, constant-D0 no-CSD control, & non-critical baselines
        rH = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_H, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        rH_ctrl = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_H_ctrl, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        rA = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        rA8 = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A8, tau_f, orientation="eta", n_steps=n_steps_main)

        # Secondary diagnostic: decoupled fixed-p clipped positive critical mode
        cH = evolve_isolated_crit_mode(tr, Qs, tp_H, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        cA = evolve_isolated_crit_mode(tr, Qs, tp_A, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        cA8 = evolve_isolated_crit_mode(tr, Qs, tp_A8, tau_f, orientation="eta", n_steps=n_steps_main)

        # Wide Q grid spatial transform (Q_max=16 fm^-1, r <= 16 fm) for PRIMARY coupled W_nn_crit and secondary isolated mode
        rH_ft = hm.evolve_bjorken_spectrum_fast(tr, Qs_ft, tp_H, tau_f, orientation="eta", n_steps=400)
        rA_ft = hm.evolve_bjorken_spectrum_fast(tr, Qs_ft, tp_A, tau_f, orientation="eta", n_steps=400)
        Wt_H_coupled = smooth_hann_ift_3d(Qs_ft, rH_ft["W_nn_crit"], rs_fm)
        Wt_Heq_coupled = smooth_hann_ift_3d(Qs_ft, rH_ft["W_nn_eq_crit"], rs_fm)
        Wt_A_coupled = smooth_hann_ift_3d(Qs_ft, rA_ft["W_nn_crit"], rs_fm)

        cH_ft = evolve_isolated_crit_mode(tr, Qs_ft, tp_H, tau_f, orientation="eta", n_steps=400)
        cA_ft = evolve_isolated_crit_mode(tr, Qs_ft, tp_A, tau_f, orientation="eta", n_steps=400)
        Wt_H_pos = smooth_hann_ift_3d(Qs_ft, cH_ft["W_nn_crit_pos"], rs_fm)
        Wt_Heq_pos = smooth_hann_ift_3d(Qs_ft, cH_ft["W_nn_crit_pos_eq"], rs_fm)
        Wt_A_pos = smooth_hann_ift_3d(Qs_ft, cA_ft["W_nn_crit_pos"], rs_fm)

        # Acceptance-integrated baryon fluctuation ratios (full, nc, coupled crit, and constant-D0 control)
        acc_H = proton_acceptance_integrals(
            Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tau_f, T_f,
            W_crit_pos=cH["W_nn_crit_pos"], W_crit_pos_eq=cH["W_nn_crit_pos_eq"], y_max=1.0,
        )
        acc_H_ctrl = proton_acceptance_integrals(
            Qs, rH_ctrl["W_nn_full"], rH_ctrl["W_nn_nc"], rH_ctrl["W_nn_eq_full"], rH_ctrl["W_nn_eq_nc"], tau_f, T_f,
            y_max=1.0,
        )
        acc_H_05 = proton_acceptance_integrals(
            Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tau_f, T_f,
            W_crit_pos=cH["W_nn_crit_pos"], W_crit_pos_eq=cH["W_nn_crit_pos_eq"], y_max=0.5,
        )
        acc_H_ctrl_05 = proton_acceptance_integrals(
            Qs, rH_ctrl["W_nn_full"], rH_ctrl["W_nn_nc"], rH_ctrl["W_nn_eq_full"], rH_ctrl["W_nn_eq_nc"], tau_f, T_f,
            y_max=0.5,
        )
        acc_A = proton_acceptance_integrals(
            Qs, rA["W_nn_full"], rA["W_nn_nc"], rA["W_nn_eq_full"], rA["W_nn_eq_nc"], tau_f, T_f,
            W_crit_pos=cA["W_nn_crit_pos"], W_crit_pos_eq=cA["W_nn_crit_pos_eq"], y_max=1.0,
        )
        acc_A8 = proton_acceptance_integrals(
            Qs, rA8["W_nn_full"], rA8["W_nn_nc"], rA8["W_nn_eq_full"], rA8["W_nn_eq_nc"], tau_f, T_f,
            W_crit_pos=cA8["W_nn_crit_pos"], W_crit_pos_eq=cA8["W_nn_crit_pos_eq"], y_max=1.0,
        )

        # Delta T_f scan (0, 2, 4, 6, 9 MeV) with full/nc/crit separation for H, H_ctrl (D_crit=D0), A1, A8
        dTf_scan = {}
        for lbl, (tf_d, Tf_d, muf_d) in fo_info[key].items():
            st_d = hm._interp_state_fm(tr, tf_d)
            rHd = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_H, tf_d, orientation="eta", n_steps=400)
            rHcd = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_H_ctrl, tf_d, orientation="eta", n_steps=400)
            rAd = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A, tf_d, orientation="eta", n_steps=400)
            rA8d = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A8, tf_d, orientation="eta", n_steps=400)
            cHd = evolve_isolated_crit_mode(tr, Qs, tp_H, tf_d, orientation="eta", n_steps=400)
            cAd = evolve_isolated_crit_mode(tr, Qs, tp_A, tf_d, orientation="eta", n_steps=400)
            aH = proton_acceptance_integrals(
                Qs, rHd["W_nn_full"], rHd["W_nn_nc"], rHd["W_nn_eq_full"], rHd["W_nn_eq_nc"], tf_d, Tf_d,
                W_crit_pos=cHd["W_nn_crit_pos"], W_crit_pos_eq=cHd["W_nn_crit_pos_eq"], y_max=1.0,
            )
            aHc = proton_acceptance_integrals(
                Qs, rHcd["W_nn_full"], rHcd["W_nn_nc"], rHcd["W_nn_eq_full"], rHcd["W_nn_eq_nc"], tf_d, Tf_d,
                y_max=1.0,
            )
            aA = proton_acceptance_integrals(
                Qs, rAd["W_nn_full"], rAd["W_nn_nc"], rAd["W_nn_eq_full"], rAd["W_nn_eq_nc"], tf_d, Tf_d,
                W_crit_pos=cAd["W_nn_crit_pos"], W_crit_pos_eq=cAd["W_nn_crit_pos_eq"], y_max=1.0,
            )
            aA8 = proton_acceptance_integrals(
                Qs, rA8d["W_nn_full"], rA8d["W_nn_nc"], rA8d["W_nn_eq_full"], rA8d["W_nn_eq_nc"], tf_d, Tf_d, y_max=1.0,
            )
            dTf_scan[lbl] = {
                "tau_f": tf_d, "T_f": Tf_d, "mu_f": muf_d,
                "xi_f_fm": float(st_d["xi"]),
                "cp_sing_over_reg": float(st_d["cp_sing"] / max(st_d["cp_reg"], 1e-12)),
                "R_eq_full_nc": aH["R_eq_full_nc"],
                "R_eq_crit_nc": aH["R_eq_crit_nc"],
                "H_R_full_eq": aH["R_full_eq"],
                "H_R_nc_eq_nc": aH["R_nc_eq_nc"],
                "H_R_crit_eq_crit": aH["R_crit_eq_crit"],
                "H_R_crit_nc": aH["R_crit_nc"],
                "H_R_crit_eq_nc": aH["R_crit_eq_nc"],
                "H_R_crit_pos_eq": aH["R_crit_pos_eq"],
                "H_ctrl_R_full_eq": aHc["R_full_eq"],
                "H_ctrl_R_crit_eq_crit": aHc["R_crit_eq_crit"],
                "H_ctrl_R_crit_nc": aHc["R_crit_nc"],
                "H_ctrl_R_crit_eq_nc": aHc["R_crit_eq_nc"],
                "H_over_ctrl_I_crit": aH["I_crit"] / aHc["I_crit"] if abs(aHc["I_crit"]) > 1e-30 else float("nan"),
                "H_over_ctrl_W_crit_Q": sample_ratios(Qs, rHd["W_nn_crit"], rHcd["W_nn_crit"]),
                "A1_R_full_eq": aA["R_full_eq"],
                "A1_R_nc_eq_nc": aA["R_nc_eq_nc"],
                "A1_R_crit_eq_crit": aA["R_crit_eq_crit"],
                "A1_R_crit_nc": aA["R_crit_nc"],
                "A1_R_crit_eq_nc": aA["R_crit_eq_nc"],
                "A1_R_crit_pos_eq": aA["R_crit_pos_eq"],
                "A8_R_full_eq": aA8["R_full_eq"],
                "A8_R_nc_eq_nc": aA8["R_nc_eq_nc"],
                "A8_R_crit_eq_crit": aA8["R_crit_eq_crit"],
                "A8_R_crit_nc": aA8["R_crit_nc"],
                "H_R_full_Q0": float(rHd["W_nn_full"][0] / rHd["W_nn_eq_full"][0]),
                "H_R_nc_Q0": float(rHd["W_nn_nc"][0] / rHd["W_nn_eq_nc"][0]),
                "A1_R_full_Q0": float(rAd["W_nn_full"][0] / rAd["W_nn_eq_full"][0]),
            }

        # Unequal-time correlators: PRIMARY coupled W_nn^crit = W_nn^full - W_nn^nc (W-scaled & C-unscaled)
        # plus secondary isolated single-mode for transparent comparison
        taus_u = rH["taus"]
        st_f_fm = hm._interp_state_fm(tr, tau_f)
        un_data = {}
        q_list = [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]
        for ts_key in sorted(rH["unequal_W_nn_crit"].keys()):
            idx_ts = int(np.argmin(np.abs(taus_u - ts_key)))
            st_ts_fm = hm._interp_state_fm(tr, ts_key)
            sqrt_tf_over_ts = math.sqrt(tau_f / ts_key)

            Wun_cc_tf = rH["unequal_W_nn_crit"][ts_key][:, -1]
            Wun_cc_ts = rH["unequal_W_nn_crit"][ts_key][:, idx_ts]
            Wun_cc_ctrl_tf = rH_ctrl["unequal_W_nn_crit"][ts_key][:, -1]
            Wun_cc_ctrl_ts = rH_ctrl["unequal_W_nn_crit"][ts_key][:, idx_ts]
            Wun_f_tf = rH["unequal_W_nn_full"][ts_key][:, -1]
            Wun_f_ts = rH["unequal_W_nn_full"][ts_key][:, idx_ts]
            Wun_cp_tf = cH["W_un_crit_pos"][ts_key][:, -1]
            Wun_cp_ts = cH["W_un_crit_pos"][ts_key][:, idx_ts]
            gr_f = rH["GR_nn"][ts_key][:, -1]
            gr_c = cH["GR_m"][ts_key][:, -1]

            def _ratio(arr_num, arr_den, q):
                nv = float(np.interp(q, Qs, arr_num))
                dv = float(np.interp(q, Qs, arr_den))
                return nv / dv if abs(dv) > 1e-30 else float("nan")

            w_cc_ratios = {f"Q_{q}": _ratio(Wun_cc_tf, Wun_cc_ts, q) for q in q_list}
            c_cc_ratios = {f"Q_{q}": w_cc_ratios[f"Q_{q}"] / sqrt_tf_over_ts for q in q_list}
            w_cc_ctrl_ratios = {f"Q_{q}": _ratio(Wun_cc_ctrl_tf, Wun_cc_ctrl_ts, q) for q in q_list}
            c_cc_ctrl_ratios = {f"Q_{q}": w_cc_ctrl_ratios[f"Q_{q}"] / sqrt_tf_over_ts for q in q_list}
            w_full_ratios = {f"Q_{q}": _ratio(Wun_f_tf, Wun_f_ts, q) for q in q_list}
            c_full_ratios = {f"Q_{q}": w_full_ratios[f"Q_{q}"] / sqrt_tf_over_ts for q in q_list}
            w_iso_ratios = {f"Q_{q}": _ratio(Wun_cp_tf, Wun_cp_ts, q) for q in q_list}

            un_data[f"{ts_key:.3f}"] = {
                "tau_src": float(ts_key),
                "dtau": float(tau_f - ts_key),
                "sqrt_tauf_over_tausrc": sqrt_tf_over_ts,
                "sqrt_tausrc_over_tauf": 1.0 / sqrt_tf_over_ts,
                "nm_ratio_tf_over_ts": float(st_f_fm["n_m"] / st_ts_fm["n_m"]),
                "Q_vals": q_list,
                "W_coupled_crit_tf_ts": [float(np.interp(q, Qs, Wun_cc_tf)) for q in q_list],
                "W_coupled_crit_ts_ts": [float(np.interp(q, Qs, Wun_cc_ts)) for q in q_list],
                "W_full_tf_ts": [float(np.interp(q, Qs, Wun_f_tf)) for q in q_list],
                "W_full_ts_ts": [float(np.interp(q, Qs, Wun_f_ts)) for q in q_list],
                "W_iso_crit_pos_tf_ts": [float(np.interp(q, Qs, Wun_cp_tf)) for q in q_list],
                "W_iso_crit_pos_ts_ts": [float(np.interp(q, Qs, Wun_cp_ts)) for q in q_list],
                "GR_nn_full_tf_ts": [float(np.interp(q, Qs, gr_f)) for q in q_list],
                "GR_m_iso_tf_ts": [float(np.interp(q, Qs, gr_c)) for q in q_list],
                "mem_coupled_crit_W": w_cc_ratios,
                "mem_coupled_crit_C": c_cc_ratios,
                "mem_coupled_crit_ctrl_W": w_cc_ctrl_ratios,
                "mem_coupled_crit_ctrl_C": c_cc_ctrl_ratios,
                "mem_full_W": w_full_ratios,
                "mem_full_C": c_full_ratios,
                "mem_iso_crit_pos_W": w_iso_ratios,
            }

        # Profile of unequal-time coupled W_nn^crit(tau, tau_pk; Q) and W_nn^full(tau, tau_pk; Q) vs tau
        ts_pk_act = min(rH["unequal_W_nn_crit"].keys(), key=lambda t: abs(t - tau_pk))
        sub_idx = np.linspace(0, len(taus_u) - 1, 81, dtype=int)
        un_prof = {
            "tau_src": float(ts_pk_act),
            "tau": taus_u[sub_idx].tolist(),
            "coupled_crit_Q0.0_H":  [float(rH["unequal_W_nn_crit"][ts_pk_act][0, j]) for j in sub_idx],
            "coupled_crit_Q0.25_H": [float(np.interp(0.25, Qs, rH["unequal_W_nn_crit"][ts_pk_act][:, j])) for j in sub_idx],
            "coupled_crit_Q0.25_H_ctrl": [float(np.interp(0.25, Qs, rH_ctrl["unequal_W_nn_crit"][ts_pk_act][:, j])) for j in sub_idx],
            "coupled_crit_Q0.5_H":  [float(np.interp(0.5,  Qs, rH["unequal_W_nn_crit"][ts_pk_act][:, j])) for j in sub_idx],
            "coupled_crit_Q1.0_H":  [float(np.interp(1.0,  Qs, rH["unequal_W_nn_crit"][ts_pk_act][:, j])) for j in sub_idx],
            "full_Q0.0_H":  [float(rH["unequal_W_nn_full"][ts_pk_act][0, j]) for j in sub_idx],
            "full_Q0.25_H": [float(np.interp(0.25, Qs, rH["unequal_W_nn_full"][ts_pk_act][:, j])) for j in sub_idx],
            "full_Q0.0_A":  [float(rA["unequal_W_nn_full"][ts_pk_act][0, j]) for j in sub_idx],
            "full_Q0.25_A": [float(np.interp(0.25, Qs, rA["unequal_W_nn_full"][ts_pk_act][:, j])) for j in sub_idx],
            "iso_crit_Q0.25_H": [float(np.interp(0.25, Qs, cH["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "iso_crit_Q0.5_H":  [float(np.interp(0.5,  Qs, cH["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "iso_crit_Q0.25_A": [float(np.interp(0.25, Qs, cA["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
        }

        ipk_ccH = int(np.argmax(rH_ft["W_nn_crit"]))
        ipk_cH = int(np.argmax(cH["W_nn_crit_pos"]))
        ipk_cA = int(np.argmax(cA["W_nn_crit_pos"]))
        pk_un_key = f"{ts_pk_act:.3f}"
        print(f"  [{key}] Tf6={T_f:.1f}, muf={mu_f:.1f}, tauf={tau_f:.2f} fm, xi_max={tr['xi_max_fm']:.2f} fm:")
        print(f"    Model H (y=1): full/eq={acc_H['R_full_eq']:.3f}, nc/eq_nc={acc_H['R_nc_eq_nc']:.3f}, eq_c/eq_nc={acc_H['R_eq_crit_nc']:+.4f}, crit/nc={acc_H['R_crit_nc']:+.4f}, crit/eq_nc={acc_H['R_crit_eq_nc']:+.4f}, crit/eq_c={acc_H['R_crit_eq_crit']:+.3f}")
        print(f"    H ctrl (D=D0): full/eq={acc_H_ctrl['R_full_eq']:.3f}, crit/nc={acc_H_ctrl['R_crit_nc']:+.4f}, crit/eq_c={acc_H_ctrl['R_crit_eq_crit']:+.3f}, H/ctrl={acc_H['I_crit']/acc_H_ctrl['I_crit']:.3f} | dT0 H={dTf_scan['dT0']['H_R_crit_eq_crit']:.4f} vs ctrl={dTf_scan['dT0']['H_ctrl_R_crit_eq_crit']:.4f}")
        print(f"    Model A1(y=1): full/eq={acc_A['R_full_eq']:.3f}, nc/eq_nc={acc_A['R_nc_eq_nc']:.3f}, crit/nc={acc_A['R_crit_nc']:+.4f}")
        print(f"    Model A8(y=1): full/eq={acc_A8['R_full_eq']:.3f}, nc/eq_nc={acc_A8['R_nc_eq_nc']:.3f}, crit/nc={acc_A8['R_crit_nc']:+.4f}")
        print(f"    Coupled unequal (tpk->tf, Q=0.25): W_ratio={un_data[pk_un_key]['mem_coupled_crit_W']['Q_0.25']:.3f}, C_ratio={un_data[pk_un_key]['mem_coupled_crit_C']['Q_0.25']:.3f} | iso_pos W_ratio={un_data[pk_un_key]['mem_iso_crit_pos_W']['Q_0.25']:.3f}")
        print(f"    Coupled spatial r^2 Wt_H: max={np.max(rs_fm**2*Wt_H_coupled):+.3e} at {rs_fm[int(np.argmax(rs_fm**2*Wt_H_coupled))]:.2f} fm, min={np.min(rs_fm**2*Wt_H_coupled):+.3e} at {rs_fm[int(np.argmin(rs_fm**2*Wt_H_coupled))]:.2f} fm")

        # Real-space unequal-time snapshots of PRIMARY coupled W_nn^crit from tau_peak for CEP-C & CEP-B
        W_un_r_snap = {}
        if key in ("CEP_C_116_500", "CEP_B_107_635"):
            rH_ft_u = hm.evolve_bjorken_spectrum_fast(tr, Qs_ft, tp_H, tau_f, orientation="eta", n_steps=400, tau_sources=[ts_pk_act])
            ts_u_act = next(iter(rH_ft_u["unequal_W_nn_crit"].keys()))
            idx_pk_u = int(np.argmin(np.abs(rH_ft_u["taus"] - ts_u_act)))
            for frac, lbl in [(0.0, "dt_0"), (0.5, "dt_mid"), (1.0, "dt_fo")]:
                jj = int(round(idx_pk_u + frac * (len(rH_ft_u["taus"]) - 1 - idx_pk_u)))
                wt_u = smooth_hann_ift_3d(Qs_ft, rH_ft_u["unequal_W_nn_crit"][ts_u_act][:, jj], rs_fm)
                r2w = rs_fm ** 2 * wt_u
                W_un_r_snap[lbl] = {
                    "dtau": float(rH_ft_u["taus"][jj] - ts_u_act),
                    "r_fm": rs_fm[::2].tolist(),
                    "r2_Wt": r2w[::2].tolist(),
                    "max_r2_Wt": float(np.max(r2w)),
                    "r_max": float(rs_fm[int(np.argmax(r2w))]),
                    "min_r2_Wt": float(np.min(r2w)),
                    "r_min": float(rs_fm[int(np.argmin(r2w))]),
                }

        qmask = (Qs <= 6.0) & (np.arange(len(Qs)) % 2 == 0)
        results["canonical"][key] = {
            "Tc_MeV": float(eos.Tc), "muc_MeV": float(eos.cfg.mp.mu_c),
            "alpha1_deg": float(math.degrees(eos.alpha1_rad)),
            "m_s_over_n": float(tr["m"]),
            "tau_i": tau_i, "T_i": float(tr["T"][0]), "mu_i": float(tr["mu"][0]),
            "tau_peak": tau_pk, "tau_peak_crit_eq": float(cH["tau_peak_eq"]),
            "T_peak": float(tr["T"][i_pk]), "mu_peak": float(tr["mu"][i_pk]),
            "xi_max_fm": float(tr["xi_max_fm"]),
            "tau_f": tau_f, "T_f": T_f, "mu_f": mu_f,
            "xi_f_fm": float(st_f_fm["xi"]),
            "cp_reg_f_fm3": float(st_f_fm["cp_reg"]),
            "cp_sing_f_fm3": float(st_f_fm["cp_sing"]),
            "all_stable": tr["all_stable"],
            "cs2_range": [tr["min_cs2"], tr["max_cs2"]],
            "H_acc_y1": acc_H, "H_ctrl_acc_y1": acc_H_ctrl, "H_acc_y05": acc_H_05, "H_ctrl_acc_y05": acc_H_ctrl_05, "A1_acc_y1": acc_A, "A8_acc_y1": acc_A8,
            "H_coupled_crit_Q_peak": float(Qs_ft[ipk_ccH]),
            "H_iso_crit_Q_peak": float(Qs[ipk_cH]),
            "A1_iso_crit_Q_peak": float(Qs[ipk_cA]),
            "H_R_full_Q": sample_ratios(Qs, rH["W_nn_full"], rH["W_nn_eq_full"]),
            "H_R_nc_Q": sample_ratios(Qs, rH["W_nn_nc"], rH["W_nn_eq_nc"]),
            "H_W_crit_Q": sample_values(Qs, rH["W_nn_crit"]),
            "H_ctrl_W_crit_Q": sample_values(Qs, rH_ctrl["W_nn_crit"]),
            "W_eq_crit_Q": sample_values(Qs, rH["W_nn_eq_crit"]),
            "A1_R_full_Q": sample_ratios(Qs, rA["W_nn_full"], rA["W_nn_eq_full"]),
            "A1_R_nc_Q": sample_ratios(Qs, rA["W_nn_nc"], rA["W_nn_eq_nc"]),
            "A8_R_full_Q": sample_ratios(Qs, rA8["W_nn_full"], rA8["W_nn_eq_full"]),
            "A8_R_nc_Q": sample_ratios(Qs, rA8["W_nn_nc"], rA8["W_nn_eq_nc"]),
            "H_R_mm_Q": sample_ratios(Qs, rH["W_mm_full"], rH["W_mm_eq_full"]),
            "A1_R_mm_Q": sample_ratios(Qs, rA["W_mm_full"], rA["W_mm_eq_full"]),
            "spatial_coupled": {
                "r_fm": rs_fm[::2].tolist(),
                "r2_Wt_H": (rs_fm ** 2 * Wt_H_coupled)[::2].tolist(),
                "r2_Wt_Heq": (rs_fm ** 2 * Wt_Heq_coupled)[::2].tolist(),
                "r2_Wt_A1": (rs_fm ** 2 * Wt_A_coupled)[::2].tolist(),
                "max_r2_Wt_H": float(np.max(rs_fm ** 2 * Wt_H_coupled)),
                "r_max_H_fm": float(rs_fm[int(np.argmax(rs_fm ** 2 * Wt_H_coupled))]),
                "min_r2_Wt_H": float(np.min(rs_fm ** 2 * Wt_H_coupled)),
                "r_min_H_fm": float(rs_fm[int(np.argmin(rs_fm ** 2 * Wt_H_coupled))]),
                "min_r2_Wt_A1": float(np.min(rs_fm ** 2 * Wt_A_coupled)),
                "r_min_A1_fm": float(rs_fm[int(np.argmin(rs_fm ** 2 * Wt_A_coupled))]),
            },
            "spatial_iso_crit_pos": {
                "r_fm": rs_fm[::2].tolist(),
                "r2_Wt_H": (rs_fm ** 2 * Wt_H_pos)[::2].tolist(),
                "r2_Wt_Heq": (rs_fm ** 2 * Wt_Heq_pos)[::2].tolist(),
                "r2_Wt_A1": (rs_fm ** 2 * Wt_A_pos)[::2].tolist(),
                "min_r2_Wt_H": float(np.min(rs_fm ** 2 * Wt_H_pos)),
                "r_min_H_fm": float(rs_fm[int(np.argmin(rs_fm ** 2 * Wt_H_pos))]),
                "min_r2_Wt_A1": float(np.min(rs_fm ** 2 * Wt_A_pos)),
            },
            "spatial_unequal_coupled_from_peak": W_un_r_snap,
            "spectra": {
                "Q": Qs[qmask].tolist(),
                "W_nn_full_H": rH["W_nn_full"][qmask].tolist(),
                "W_nn_nc_H": rH["W_nn_nc"][qmask].tolist(),
                "W_nn_crit_H": rH["W_nn_crit"][qmask].tolist(),
                "W_nn_crit_H_ctrl": rH_ctrl["W_nn_crit"][qmask].tolist(),
                "W_nn_full_A1": rA["W_nn_full"][qmask].tolist(),
                "W_nn_nc_A1": rA["W_nn_nc"][qmask].tolist(),
                "W_nn_crit_A1": rA["W_nn_crit"][qmask].tolist(),
                "W_nn_full_A8": rA8["W_nn_full"][qmask].tolist(),
                "W_nn_nc_A8": rA8["W_nn_nc"][qmask].tolist(),
                "W_nn_eq_full": rH["W_nn_eq_full"][qmask].tolist(),
                "W_nn_eq_nc": rH["W_nn_eq_nc"][qmask].tolist(),
                "W_nn_eq_crit": rH["W_nn_eq_crit"][qmask].tolist(),
                "W_nn_iso_crit_pos_H": cH["W_nn_crit_pos"][qmask].tolist(),
                "W_nn_iso_crit_pos_A1": cA["W_nn_crit_pos"][qmask].tolist(),
                "W_nn_iso_crit_pos_eq": cH["W_nn_crit_pos_eq"][qmask].tolist(),
            },
            "unequal_time": un_data,
            "unequal_profile_from_peak": un_prof,
            "delta_Tf_scan": dTf_scan,
        }

    # -----------------------------------------------------------------------
    # 3. Initial-Condition Sensitivity Scan (T_i, tau_i, init_equilibrium)
    # -----------------------------------------------------------------------
    print("\n--- [3] Initial-Condition Sensitivity Scan (T_i, tau_i, init_equilibrium) ---")
    ic_specs = {
        "CEP_A_90_600":  [100.0, 105.0, 110.0],
        "CEP_B_107_635": [114.0, 117.0, 120.0],
        "CEP_C_116_500": [130.0, 145.0, 160.0],
    }
    tp_H_d = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
    tp_H_ctrl_d = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, critical_slowing_down=False)
    tp_A1_d = hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, xi0_fm=0.5)
    tp_A8_d = hm.TransportParams(mode="A", Gamma0_fm_inv=8.0, xi0_fm=0.5)
    results["initial_condition_scan"] = {}
    for key, Tis in ic_specs.items():
        eos = eos_map[key]
        sp = cep_specs[key]
        rows_Ti = []
        for Ti_v in Tis:
            tr_ic = hm.build_bjorken_trajectory(eos, T_i=Ti_v, tau_i=1.0, m_target=sp["m"],
                                                mu_guess_i=sp["mu_g"], tau_max=35.0, stop_at_T=sp["T_min"])
            tf_ic, Tf_ic, muf_ic = find_crossing_tau(tr_ic, eos, delta_Tf=6.0)
            rH = hm.evolve_bjorken_spectrum_fast(tr_ic, Qs, tp_H_d, tf_ic, orientation="eta", n_steps=400)
            rA1 = hm.evolve_bjorken_spectrum_fast(tr_ic, Qs, tp_A1_d, tf_ic, orientation="eta", n_steps=400)
            rA8 = hm.evolve_bjorken_spectrum_fast(tr_ic, Qs, tp_A8_d, tf_ic, orientation="eta", n_steps=400)
            aH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tf_ic, Tf_ic, y_max=1.0)
            aA1 = proton_acceptance_integrals(Qs, rA1["W_nn_full"], rA1["W_nn_nc"], rA1["W_nn_eq_full"], rA1["W_nn_eq_nc"], tf_ic, Tf_ic, y_max=1.0)
            aA8 = proton_acceptance_integrals(Qs, rA8["W_nn_full"], rA8["W_nn_nc"], rA8["W_nn_eq_full"], rA8["W_nn_eq_nc"], tf_ic, Tf_ic, y_max=1.0)
            row = {
                "T_i": float(Ti_v), "mu_i": float(tr_ic["mu"][0]), "tau_i": 1.0, "init_equilibrium": True,
                "tau_f": tf_ic, "T_f": Tf_ic, "mu_f": muf_ic, "xi_max_fm": float(tr_ic["xi_max_fm"]),
                "H_R_full_eq": aH["R_full_eq"], "H_R_nc_eq_nc": aH["R_nc_eq_nc"],
                "H_R_crit_nc": aH["R_crit_nc"], "H_R_crit_eq_nc": aH["R_crit_eq_nc"],
                "H_R_crit_eq_crit": aH["R_crit_eq_crit"], "R_eq_crit_nc": aH["R_eq_crit_nc"],
                "A1_R_full_eq": aA1["R_full_eq"], "A1_R_nc_eq_nc": aA1["R_nc_eq_nc"], "A1_R_crit_nc": aA1["R_crit_nc"],
                "A8_R_full_eq": aA8["R_full_eq"], "A8_R_nc_eq_nc": aA8["R_nc_eq_nc"], "A8_R_crit_nc": aA8["R_crit_nc"],
            }
            rows_Ti.append(row)
            print(f"  {key} Ti={Ti_v:5.1f} (mui={row['mu_i']:5.1f}, tauf={tf_ic:5.2f}): "
                  f"H full={row['H_R_full_eq']:.3f} nc={row['H_R_nc_eq_nc']:.3f} c/nc={row['H_R_crit_nc']:+.4f} c/eq_c={row['H_R_crit_eq_crit']:+.3f} | "
                  f"A1 full={row['A1_R_full_eq']:.3f} nc={row['A1_R_nc_eq_nc']:.3f}")

        # Also check tau_i in {0.5, 2.0} fm and init_equilibrium=False at canonical T_i
        rows_extra = []
        for tau_i_v, init_eq_v in [(1.0, False), (0.5, True), (2.0, True)]:
            tr_ic = hm.build_bjorken_trajectory(eos, T_i=sp["T_i"], tau_i=tau_i_v, m_target=sp["m"],
                                                mu_guess_i=sp["mu_g"], tau_max=60.0, stop_at_T=sp["T_min"])
            tf_ic, Tf_ic, muf_ic = find_crossing_tau(tr_ic, eos, delta_Tf=6.0)
            rH = hm.evolve_bjorken_spectrum_fast(tr_ic, Qs, tp_H_d, tf_ic, orientation="eta", n_steps=400, init_equilibrium=init_eq_v)
            aH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tf_ic, Tf_ic, y_max=1.0)
            erow = {
                "T_i": float(sp["T_i"]), "tau_i": float(tau_i_v), "init_equilibrium": bool(init_eq_v),
                "tau_f": tf_ic,
                "H_R_full_eq": aH["R_full_eq"], "H_R_nc_eq_nc": aH["R_nc_eq_nc"],
                "H_R_crit_nc": aH["R_crit_nc"], "H_R_crit_eq_nc": aH["R_crit_eq_nc"],
                "H_R_crit_eq_crit": aH["R_crit_eq_crit"],
                "W_crit_Q0": float(rH["W_nn_crit"][0]),
                "W_crit_Q0.25": float(np.interp(0.25, Qs, rH["W_nn_crit"])),
            }
            rows_extra.append(erow)
            print(f"  {key} tau_i={tau_i_v:.1f} init_eq={str(init_eq_v):5s} (tauf={tf_ic:5.2f}): "
                  f"H full={erow['H_R_full_eq']:.4f} nc={erow['H_R_nc_eq_nc']:.4f} c/nc={erow['H_R_crit_nc']:+.4f}")

        results["initial_condition_scan"][key] = {"T_i_scan": rows_Ti, "tau_i_and_init_crit": rows_extra}

    # (3b) Coupled unequal-time sensitivity scan at Q=0.25 fm^-1 (T_i, init_eq=False, D0, orientation)
    print("\n--- [3b] Coupled Unequal-Time Sensitivity Scan (Q=0.25 fm^-1) ---")
    Qs_un_scan = np.array([0.0, 0.1, 0.25, 0.5, 1.0])
    low_Ti_map = {"CEP_A_90_600": 100.0, "CEP_B_107_635": 114.0, "CEP_C_116_500": 130.0}
    results["unequal_time_sensitivity"] = {}
    for key in ["CEP_A_90_600", "CEP_B_107_635", "CEP_C_116_500"]:
        eos = eos_map[key]
        sp = cep_specs[key]
        urows = []
        for lbl, Ti_v, D0_v, ori_v, ieq_v in [
            ("canonical", sp["T_i"], 0.5, "eta", True),
            ("low_T_i", low_Ti_map[key], 0.5, "eta", True),
            ("init_eq_False", sp["T_i"], 0.5, "eta", False),
            ("D0_0.25", sp["T_i"], 0.25, "eta", True),
            ("D0_1.00", sp["T_i"], 1.00, "eta", True),
            ("orient_perp", sp["T_i"], 0.5, "perp", True),
        ]:
            tr_u = trajs[key] if Ti_v == sp["T_i"] else hm.build_bjorken_trajectory(
                eos, T_i=Ti_v, tau_i=1.0, m_target=sp["m"], mu_guess_i=sp["mu_g"], tau_max=35.0, stop_at_T=sp["T_min"]
            )
            tf_u, _, _ = find_crossing_tau(tr_u, eos, delta_Tf=6.0)
            i_pk_u = int(np.argmax([s["xi_fm"] for s in tr_u["states_MeV"]]))
            tpk_u = round(float(tr_u["tau"][i_pk_u]), 3)
            tp_u = hm.TransportParams(mode="H", D0_fm=D0_v, xi0_fm=0.5)
            ru = hm.evolve_bjorken_spectrum_fast(tr_u, Qs_un_scan, tp_u, tf_u, orientation=ori_v, n_steps=600,
                                                 tau_sources=[tpk_u], init_equilibrium=ieq_v)
            ts_u = next(iter(ru["unequal_W_nn_crit"].keys()))
            idx_u = int(np.argmin(np.abs(ru["taus"] - ts_u)))
            w_rat = float(ru["unequal_W_nn_crit"][ts_u][2, -1] / ru["unequal_W_nn_crit"][ts_u][2, idx_u])
            c_rat = w_rat * math.sqrt(ts_u / tf_u)
            urow = {
                "label": lbl, "T_i": float(Ti_v), "D0_fm": float(D0_v), "orientation": ori_v,
                "init_equilibrium": bool(ieq_v), "tau_pk": float(ts_u), "tau_f": float(tf_u),
                "sqrt_tpk_over_tf": math.sqrt(ts_u / tf_u),
                "mem_coupled_crit_W_Q0.25": w_rat, "mem_coupled_crit_C_Q0.25": c_rat,
            }
            urows.append(urow)
            print(f"  {key} {lbl:14s}: tpk={ts_u:.2f}->tf={tf_u:.2f} | W_rat(0.25)={w_rat:.4f}, C_rat(0.25)={c_rat:.4f}")
        results["unequal_time_sensitivity"][key] = urows

    # -----------------------------------------------------------------------
    # 4. Transport & Orientation Sensitivity (CEP-C and CEP-B)
    # -----------------------------------------------------------------------
    print("\n--- [4] Transport & Orientation Sensitivity ---")
    results["transport_scan"] = {}
    for key in ["CEP_B_107_635", "CEP_C_116_500"]:
        tr = trajs[key]
        tau_f, T_f, _ = fo_info[key]["dT6"]
        scan = []
        configs = [
            ("D0=0.15", hm.TransportParams(mode="H", D0_fm=0.15), "eta"),
            ("D0=0.25", hm.TransportParams(mode="H", D0_fm=0.25), "eta"),
            ("D0=0.50", hm.TransportParams(mode="H", D0_fm=0.50), "eta"),
            ("D0=1.00", hm.TransportParams(mode="H", D0_fm=1.00), "eta"),
            ("D0=2.00", hm.TransportParams(mode="H", D0_fm=2.00), "eta"),
            ("no_CSD_Dcrit=D0", hm.TransportParams(mode="H", D0_fm=0.50, critical_slowing_down=False), "eta"),
            ("no_CSD_no_zeta", hm.TransportParams(mode="H", D0_fm=0.50, critical_slowing_down=False, include_zeta_crit=False), "eta"),
            ("zH=3.048_RG", hm.TransportParams(mode="H", D0_fm=0.50, z_H=3.048, x_eta=0.068), "eta"),
            ("zeta_crit=0", hm.TransportParams(mode="H", D0_fm=0.50, include_zeta_crit=False), "eta"),
            ("zeta_crit=2", hm.TransportParams(mode="H", D0_fm=0.50, zeta_crit_coeff=2.0), "eta"),
            ("eta/s=0.16", hm.TransportParams(mode="H", D0_fm=0.50, eta_over_s=0.16), "eta"),
            ("orient=perp", hm.TransportParams(mode="H", D0_fm=0.50), "perp"),
            ("orient=diag", hm.TransportParams(mode="H", D0_fm=0.50), "diag"),
            ("ModelA_G0=0.5", hm.TransportParams(mode="A", Gamma0_fm_inv=0.5), "eta"),
            ("ModelA_G0=1.0", hm.TransportParams(mode="A", Gamma0_fm_inv=1.0), "eta"),
            ("ModelA_G0=2.0", hm.TransportParams(mode="A", Gamma0_fm_inv=2.0), "eta"),
            ("ModelA_G0=8.0", hm.TransportParams(mode="A", Gamma0_fm_inv=8.0), "eta"),
            ("ModelA_zA=2.024", hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, z_A=2.024), "eta"),
        ]
        for lbl, tp, ori in configs:
            rr = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp, tau_f, orientation=ori, n_steps=400)
            ac = proton_acceptance_integrals(Qs, rr["W_nn_full"], rr["W_nn_nc"], rr["W_nn_eq_full"], rr["W_nn_eq_nc"], tau_f, T_f, y_max=1.0)
            entry = {
                "label": lbl, "mode": tp.mode, "orientation": ori,
                "R_full_eq_y1": ac["R_full_eq"],
                "R_nc_eq_nc_y1": ac["R_nc_eq_nc"],
                "R_crit_nc_y1": ac["R_crit_nc"],
                "R_crit_eq_nc_y1": ac["R_crit_eq_nc"],
                "R_crit_eq_crit_y1": ac["R_crit_eq_crit"],
                "R_full_Q0": float(rr["W_nn_full"][0] / rr["W_nn_eq_full"][0]),
                "R_nc_Q0": float(rr["W_nn_nc"][0] / rr["W_nn_eq_nc"][0]),
                "R_full_Q0.25": float(np.interp(0.25, Qs, rr["W_nn_full"]) / np.interp(0.25, Qs, rr["W_nn_eq_full"])),
                "R_full_Q0.5": float(np.interp(0.5, Qs, rr["W_nn_full"]) / np.interp(0.5, Qs, rr["W_nn_eq_full"])),
                "R_full_Q1.0": float(np.interp(1.0, Qs, rr["W_nn_full"]) / np.interp(1.0, Qs, rr["W_nn_eq_full"])),
                "coupled_crit_Q_peak": float(Qs[int(np.argmax(rr["W_nn_crit"]))]),
                "W_crit_Q0.25": float(np.interp(0.25, Qs, rr["W_nn_crit"])),
            }
            scan.append(entry)
            print(f"  {key} {lbl:16s}: full={ac['R_full_eq']:.3f} nc={ac['R_nc_eq_nc']:.3f} c/nc={ac['R_crit_nc']:+.4f} (Q.5={entry['R_full_Q0.5']:.3f}) | pkQ={entry['coupled_crit_Q_peak']:.2f}")
        results["transport_scan"][key] = scan

    # -----------------------------------------------------------------------
    # 5. Consistent Chemical Freeze-Out Curve Scans (CEP-C & CEP-B)
    # -----------------------------------------------------------------------
    print("\n--- [5] Consistent Chemical Freeze-Out Curve Scans ---")
    results["freezeout_scan"] = {}

    # (5a) CEP-C: constant T_i = 160.0 MeV at tau_i = 1.0 fm for every m
    eosC = eos_map["CEP_C_116_500"]
    rows_C = []
    for m_val in [10.15, 10.6, 11.15, 11.8, 12.65, 14.0, 17.0]:
        mu_g = 500.0 if m_val < 12 else 450.0
        tr_m = hm.build_bjorken_trajectory(eosC, T_i=160.0, tau_i=1.0, m_target=m_val, mu_guess_i=mu_g, tau_max=30.0, stop_at_T=eosC.Tc - 12.0)
        tf_c, Tf_c, muf_c = find_crossing_tau(tr_m, eosC, delta_Tf=6.0)
        rH = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H_d, tf_c, orientation="eta", n_steps=400)
        rHc = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H_ctrl_d, tf_c, orientation="eta", n_steps=400)
        rA1 = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_A1_d, tf_c, orientation="eta", n_steps=400)
        rA8 = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_A8_d, tf_c, orientation="eta", n_steps=400)
        acH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        acHc = proton_acceptance_integrals(Qs, rHc["W_nn_full"], rHc["W_nn_nc"], rHc["W_nn_eq_full"], rHc["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        acA1 = proton_acceptance_integrals(Qs, rA1["W_nn_full"], rA1["W_nn_nc"], rA1["W_nn_eq_full"], rA1["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        acA8 = proton_acceptance_integrals(Qs, rA8["W_nn_full"], rA8["W_nn_nc"], rA8["W_nn_eq_full"], rA8["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        xi_f = float(hm._interp_state_fm(tr_m, tf_c)["xi"])
        row = {
            "m": float(m_val), "T_i": 160.0, "mu_i": float(tr_m["mu"][0]),
            "tau_f": tf_c, "T_f": Tf_c, "mu_f": muf_c,
            "T_andronic_at_muf": andronic_freezeout_T(muf_c),
            "xi_max_fm": float(tr_m["xi_max_fm"]), "xi_f_fm": xi_f, "tau_A1_at_fo_fm": (xi_f / 0.5) ** 2,
            "R_eq_full_nc": acH["R_eq_full_nc"], "R_eq_crit_nc": acH["R_eq_crit_nc"],
            "H_R_full_eq": acH["R_full_eq"], "H_R_nc_eq_nc": acH["R_nc_eq_nc"],
            "H_R_crit_nc": acH["R_crit_nc"], "H_R_crit_eq_nc": acH["R_crit_eq_nc"], "H_R_crit_eq_crit": acH["R_crit_eq_crit"],
            "H_ctrl_R_full_eq": acHc["R_full_eq"], "H_ctrl_R_crit_nc": acHc["R_crit_nc"],
            "H_ctrl_R_crit_eq_nc": acHc["R_crit_eq_nc"], "H_ctrl_R_crit_eq_crit": acHc["R_crit_eq_crit"],
            "H_over_ctrl_I_crit": acH["I_crit"] / acHc["I_crit"] if abs(acHc["I_crit"]) > 1e-30 else float("nan"),
            "A1_R_full_eq": acA1["R_full_eq"], "A1_R_nc_eq_nc": acA1["R_nc_eq_nc"], "A1_R_crit_nc": acA1["R_crit_nc"],
            "A8_R_full_eq": acA8["R_full_eq"], "A8_R_nc_eq_nc": acA8["R_nc_eq_nc"], "A8_R_crit_nc": acA8["R_crit_nc"],
            "H_R_full_Q0": float(rH["W_nn_full"][0] / rH["W_nn_eq_full"][0]),
            "H_R_nc_Q0": float(rH["W_nn_nc"][0] / rH["W_nn_eq_nc"][0]),
            "A1_R_full_Q0": float(rA1["W_nn_full"][0] / rA1["W_nn_eq_full"][0]),
        }
        rows_C.append(row)
        print(f"  CEP_C (Ti=160) m={m_val:5.2f} muf={muf_c:5.1f} tauf={tf_c:5.2f} ximax={row['xi_max_fm']:5.2f} | "
              f"H full={row['H_R_full_eq']:.3f} nc={row['H_R_nc_eq_nc']:.3f} c/nc={row['H_R_crit_nc']:+.4f} ctrl={row['H_ctrl_R_crit_nc']:+.4f} (H/c={row['H_over_ctrl_I_crit']:.3f}) | "
              f"A1 full={row['A1_R_full_eq']:.3f} nc={row['A1_R_nc_eq_nc']:.3f}")
    results["freezeout_scan"]["CEP_C_116_500"] = {"prescription": "fixed T_i = 160.0 MeV at tau_i = 1.0 fm", "rows": rows_C}

    # (5b) CEP-B: consistent fixed thermal offset T_i - T_co(mu_i) = 20.0 MeV (primary) and 15.0 MeV (sensitivity)
    eosB = eos_map["CEP_B_107_635"]
    for scan_key, dT_off in [("CEP_B_107_635", 20.0), ("CEP_B_107_635_dTi15", 15.0)]:
        rows_B = []
        for m_val in [7.3, 7.5, 7.7, 7.9, 8.2, 8.6, 9.5, 10.5]:
            Ti_s, mui_s = solve_Ti_fixed_offset_above_co(eosB, m_val, dT_above_co=dT_off, mu_guess=635.0)
            tr_m = hm.build_bjorken_trajectory(eosB, T_i=Ti_s, tau_i=1.0, m_target=m_val, mu_guess_i=mui_s, tau_max=30.0, stop_at_T=eosB.Tc - 12.0)
            tf_c, Tf_c, muf_c = find_crossing_tau(tr_m, eosB, delta_Tf=6.0)
            rH = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H_d, tf_c, orientation="eta", n_steps=400)
            rHc = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H_ctrl_d, tf_c, orientation="eta", n_steps=400)
            rA1 = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_A1_d, tf_c, orientation="eta", n_steps=400)
            rA8 = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_A8_d, tf_c, orientation="eta", n_steps=400)
            acH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
            acHc = proton_acceptance_integrals(Qs, rHc["W_nn_full"], rHc["W_nn_nc"], rHc["W_nn_eq_full"], rHc["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
            acA1 = proton_acceptance_integrals(Qs, rA1["W_nn_full"], rA1["W_nn_nc"], rA1["W_nn_eq_full"], rA1["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
            acA8 = proton_acceptance_integrals(Qs, rA8["W_nn_full"], rA8["W_nn_nc"], rA8["W_nn_eq_full"], rA8["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
            xi_f = float(hm._interp_state_fm(tr_m, tf_c)["xi"])
            row = {
                "m": float(m_val), "T_i": float(Ti_s), "mu_i": float(mui_s),
                "dT_i_above_co": float(Ti_s - eosB.crossover_T(mui_s)),
                "tau_f": tf_c, "T_f": Tf_c, "mu_f": muf_c,
                "T_andronic_at_muf": andronic_freezeout_T(muf_c),
                "xi_max_fm": float(tr_m["xi_max_fm"]), "xi_f_fm": xi_f, "tau_A1_at_fo_fm": (xi_f / 0.5) ** 2,
                "R_eq_full_nc": acH["R_eq_full_nc"], "R_eq_crit_nc": acH["R_eq_crit_nc"],
                "H_R_full_eq": acH["R_full_eq"], "H_R_nc_eq_nc": acH["R_nc_eq_nc"],
                "H_R_crit_nc": acH["R_crit_nc"], "H_R_crit_eq_nc": acH["R_crit_eq_nc"], "H_R_crit_eq_crit": acH["R_crit_eq_crit"],
                "H_ctrl_R_full_eq": acHc["R_full_eq"], "H_ctrl_R_crit_nc": acHc["R_crit_nc"],
                "H_ctrl_R_crit_eq_nc": acHc["R_crit_eq_nc"], "H_ctrl_R_crit_eq_crit": acHc["R_crit_eq_crit"],
                "H_over_ctrl_I_crit": acH["I_crit"] / acHc["I_crit"] if abs(acHc["I_crit"]) > 1e-30 else float("nan"),
                "A1_R_full_eq": acA1["R_full_eq"], "A1_R_nc_eq_nc": acA1["R_nc_eq_nc"], "A1_R_crit_nc": acA1["R_crit_nc"],
                "A8_R_full_eq": acA8["R_full_eq"], "A8_R_nc_eq_nc": acA8["R_nc_eq_nc"], "A8_R_crit_nc": acA8["R_crit_nc"],
                "H_R_full_Q0": float(rH["W_nn_full"][0] / rH["W_nn_eq_full"][0]),
                "H_R_nc_Q0": float(rH["W_nn_nc"][0] / rH["W_nn_eq_nc"][0]),
                "A1_R_full_Q0": float(rA1["W_nn_full"][0] / rA1["W_nn_eq_full"][0]),
            }
            rows_B.append(row)
            print(f"  {scan_key} (dTi={dT_off:.0f}) m={m_val:4.1f} Ti={Ti_s:5.1f} muf={muf_c:5.1f} tauf={tf_c:4.2f} ximax={row['xi_max_fm']:4.2f} | "
                  f"H c/eq_c={row['H_R_crit_eq_crit']:.3f} ctrl={row['H_ctrl_R_crit_eq_crit']:.3f} (H/c={row['H_over_ctrl_I_crit']:.3f}) | "
                  f"H full={row['H_R_full_eq']:.3f} nc={row['H_R_nc_eq_nc']:.3f}")
        results["freezeout_scan"][scan_key] = {
            "prescription": f"fixed T_i - T_co(mu_i) = {dT_off:.1f} MeV at tau_i = 1.0 fm",
            "rows": rows_B,
        }

    # (5c) CEP-B third consistent prescription: strictly constant Bjorken expansion factor tau_f / tau_i = 2.00
    rows_B_tau2 = []
    for m_val in [7.3, 7.5, 7.7, 7.9, 8.2, 8.6, 9.5, 10.5]:
        Ti0, mui0 = solve_Ti_fixed_offset_above_co(eosB, m_val, dT_above_co=15.0, mu_guess=635.0)
        tr0 = hm.build_bjorken_trajectory(eosB, T_i=Ti0, tau_i=1.0, m_target=m_val, mu_guess_i=mui0, tau_max=20.0, stop_at_T=eosB.Tc - 12.0)
        _, Tf_ref, muf_ref = find_crossing_tau(tr0, eosB, delta_Tf=6.0)
        s_i_target = 2.00 * eosB.state(Tf_ref, muf_ref)["s"]
        def _g_s(T: float) -> float:
            mu_l = eosB.solve_mu_for_m(T, m_val, mu_guess=mui0, mu_min=100.0, mu_max=1000.0)
            return eosB.state(T, mu_l)["s"] - s_i_target
        Ti_s = float(brentq(_g_s, Tf_ref + 2.0, Ti0 + 1.0, xtol=1e-5))
        mui_s = float(eosB.solve_mu_for_m(Ti_s, m_val, mu_guess=mui0, mu_min=100.0, mu_max=1000.0))
        tr_m = hm.build_bjorken_trajectory(eosB, T_i=Ti_s, tau_i=1.0, m_target=m_val, mu_guess_i=mui_s, tau_max=20.0, stop_at_T=eosB.Tc - 12.0)
        tf_c, Tf_c, muf_c = find_crossing_tau(tr_m, eosB, delta_Tf=6.0)
        rH = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H_d, tf_c, orientation="eta", n_steps=400)
        rHc = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H_ctrl_d, tf_c, orientation="eta", n_steps=400)
        acH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        acHc = proton_acceptance_integrals(Qs, rHc["W_nn_full"], rHc["W_nn_nc"], rHc["W_nn_eq_full"], rHc["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        row2 = {
            "m": float(m_val), "T_i": Ti_s, "mu_i": mui_s,
            "tau_f": tf_c, "T_f": Tf_c, "mu_f": muf_c, "xi_max_fm": float(tr_m["xi_max_fm"]),
            "R_eq_crit_nc": acH["R_eq_crit_nc"],
            "H_R_full_eq": acH["R_full_eq"], "H_R_nc_eq_nc": acH["R_nc_eq_nc"],
            "H_R_crit_nc": acH["R_crit_nc"], "H_R_crit_eq_crit": acH["R_crit_eq_crit"],
            "H_ctrl_R_full_eq": acHc["R_full_eq"], "H_ctrl_R_crit_nc": acHc["R_crit_nc"],
            "H_ctrl_R_crit_eq_crit": acHc["R_crit_eq_crit"],
            "H_over_ctrl_I_crit": acH["I_crit"] / acHc["I_crit"] if abs(acHc["I_crit"]) > 1e-30 else float("nan"),
        }
        rows_B_tau2.append(row2)
        print(f"  CEP_B_tauf2.0 m={m_val:4.1f} Ti={Ti_s:5.1f} muf={muf_c:5.1f} tauf={tf_c:4.2f} ximax={row2['xi_max_fm']:4.2f} | "
              f"H c/eq_c={row2['H_R_crit_eq_crit']:.3f} ctrl={row2['H_ctrl_R_crit_eq_crit']:.3f} (H/c={row2['H_over_ctrl_I_crit']:.3f})")
    results["freezeout_scan"]["CEP_B_107_635_tauf2"] = {
        "prescription": "fixed Bjorken expansion factor tau_f / tau_i = 2.00 at tau_i = 1.0 fm",
        "rows": rows_B_tau2,
    }

    # -----------------------------------------------------------------------
    # 6. Mapping Sensitivity Scan on CEP-C (w, rho, alpha2, f_xi, xi_cap)
    # -----------------------------------------------------------------------
    print("\n--- [6] Mapping Sensitivity (w, rho, alpha2, f_xi, xi_cap) on CEP-C ---")
    map_rows = []
    for (ename, f_xi, xi_cap) in [
        ("C_w5_r1", 0.5, 100.0), ("C_w10_r1", 0.5, 100.0), ("C_w20_r1", 0.5, 100.0),
        ("C_w5_r0.5", 0.5, 100.0), ("C_w5_r2", 0.5, 100.0), ("C_w5_r1_a2_90", 0.5, 100.0),
        ("C_w5_r1", 0.35, 100.0), ("C_w5_r1", 0.75, 100.0),
        ("C_w5_r1", 0.5, 3.0), ("C_w5_r1", 0.5, 5.0), ("C_w5_r1", 0.5, 10.0),
    ]:
        eos_s = qe.build_benchmark_eos(ename, f_xi=f_xi, lat_eos=lat)
        if xi_cap < 100.0:
            eos_s = qe.QCDIsingEoS(qe.EoSConfig(**{**eos_s.cfg.__dict__, "xi_cap_fm": xi_cap}), lat_eos=lat)
        tr_s = hm.build_bjorken_trajectory(eos_s, T_i=160.0, tau_i=1.0, m_target=11.15, mu_guess_i=660.0, tau_max=30.0, stop_at_T=102.0)
        tf, Tf, mf = find_crossing_tau(tr_s, eos_s, delta_Tf=6.0)
        rH = hm.evolve_bjorken_spectrum_fast(tr_s, Qs, tp_H_d, tf, orientation="eta", n_steps=400)
        rHc = hm.evolve_bjorken_spectrum_fast(tr_s, Qs, tp_H_ctrl_d, tf, orientation="eta", n_steps=400)
        rA = hm.evolve_bjorken_spectrum_fast(tr_s, Qs, tp_A1_d, tf, orientation="eta", n_steps=400)
        acH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tf, Tf, y_max=1.0)
        acHc = proton_acceptance_integrals(Qs, rHc["W_nn_full"], rHc["W_nn_nc"], rHc["W_nn_eq_full"], rHc["W_nn_eq_nc"], tf, Tf, y_max=1.0)
        acA = proton_acceptance_integrals(Qs, rA["W_nn_full"], rA["W_nn_nc"], rA["W_nn_eq_full"], rA["W_nn_eq_nc"], tf, Tf, y_max=1.0)
        mrow = {
            "name": ename, "f_xi": f_xi, "xi_cap": xi_cap, "stable": tr_s["all_stable"],
            "tau_f": tf, "T_f": Tf, "mu_f": mf, "xi_max_fm": float(tr_s["xi_max_fm"]),
            "R_eq_crit_nc": acH["R_eq_crit_nc"],
            "H_R_full_eq": acH["R_full_eq"], "H_R_nc_eq_nc": acH["R_nc_eq_nc"],
            "H_R_crit_nc": acH["R_crit_nc"], "H_R_crit_eq_nc": acH["R_crit_eq_nc"],
            "H_ctrl_R_crit_nc": acHc["R_crit_nc"], "H_ctrl_R_crit_eq_nc": acHc["R_crit_eq_nc"],
            "H_over_ctrl_I_crit": acH["I_crit"] / acHc["I_crit"] if abs(acHc["I_crit"]) > 1e-30 else float("nan"),
            "A1_R_full_eq": acA["R_full_eq"], "A1_R_nc_eq_nc": acA["R_nc_eq_nc"],
            "H_R_full_Q0": float(rH["W_nn_full"][0] / rH["W_nn_eq_full"][0]),
            "H_coupled_crit_Q_peak": float(Qs[int(np.argmax(rH["W_nn_crit"]))]),
        }
        map_rows.append(mrow)
        print(f"  {ename:14s} fxi={f_xi:.2f} cap={xi_cap:5.1f}: ximax={mrow['xi_max_fm']:5.2f} H full={mrow['H_R_full_eq']:.3f} nc={mrow['H_R_nc_eq_nc']:.3f} c/nc={mrow['H_R_crit_nc']:+.4f} ctrl={mrow['H_ctrl_R_crit_nc']:+.4f} (H/c={mrow['H_over_ctrl_I_crit']:.3f})")
    results["mapping_scan_CEP_C"] = map_rows

    # -----------------------------------------------------------------------
    # 7. 1+1D Radial-Flow Background (CEP-C central Au+Au Woods-Saxon)
    # -----------------------------------------------------------------------
    print("\n--- [7] 1+1D Radial-Flow Background (CEP-C) ---")
    eos_rad = eos_map["CEP_C_116_500"]
    rh = hm.RadialHydro1p1D(eos_rad, r_max=16.0, Nr=200)
    hydro = rh.solve(tau_i=1.0, tau_f_max=16.0, T_center_i=160.0, m_target=11.15, mu_guess_i=510.0,
                     R_WS=6.38, a_WS=0.535, T_bg=82.0, T_min=80.0, dtau=0.02, save_every=5)
    print(f"  1+1D radial hydro global baryon check: floor_hits={hydro['floor_hits']}, N_B_rel_drift={hydro['N_B_rel_drift']:.4e}")
    Qs_rad = np.linspace(0.0, 6.0, 121)

    results["radial_flow_global"] = {
        "floor_hits": hydro["floor_hits"], "N_B_rel_drift": hydro["N_B_rel_drift"],
        "N_B_tau_i": float(hydro["N_B"][0]), "N_B_tau_f": float(hydro["N_B"][-1]),
        "tail_T_join": float(hydro["tab"]["tail_T_join"]),
    }
    rad_results = {}
    for r_i in [0.0, 2.0, 4.0, 5.5]:
        stream = hm.extract_radial_streamline(hydro, r_i=r_i, eos=eos_rad, T_stop=85.0)
        tr_tmp = {"tau": stream["tau"], "T": stream["T"], "mu": stream["mu"]}
        tf_s, Tf_s, muf_s = find_crossing_tau(tr_tmp, eos_rad, delta_Tf=6.0)
        rfH = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_H_d, tau_end=tf_s, n_steps=300)
        rfHc = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_H_ctrl_d, tau_end=tf_s, n_steps=300)
        rfA = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_A1_d, tau_end=tf_s, n_steps=300)
        Weq_f = rfH["W_nn_eq_crit"] + rfH["W_nn_eq_nc"]
        acH = proton_acceptance_integrals(Qs_rad, rfH["W_nn_full"], rfH["W_nn_nc"], Weq_f, rfH["W_nn_eq_nc"], tf_s, Tf_s, y_max=1.0)
        acHc = proton_acceptance_integrals(Qs_rad, rfHc["W_nn_full"], rfHc["W_nn_nc"], Weq_f, rfHc["W_nn_eq_nc"], tf_s, Tf_s, y_max=1.0)
        acA = proton_acceptance_integrals(Qs_rad, rfA["W_nn_full"], rfA["W_nn_nc"], Weq_f, rfA["W_nn_eq_nc"], tf_s, Tf_s, y_max=1.0)
        max_vr = float(np.max(stream["vr"][stream["tau"] <= tf_s]))
        r_f_fo = float(np.interp(tf_s, stream["tau"], stream["r"]))
        print(f"  r_i={r_i:.1f} (Ti={stream['T'][0]:.1f}) -> r_f={r_f_fo:.2f} fm, tauf={tf_s:.2f} fm, max_vr={max_vr:.3f} | "
              f"H full={acH['R_full_eq']:.4f} nc={acH['R_nc_eq_nc']:.4f} c/nc={acH['R_crit_nc']:+.4f} ctrl={acHc['R_crit_nc']:+.4f} | A1 full={acA['R_full_eq']:.4f}")
        # Also check Delta T_f = 0 (crossover) and 2 MeV along each 1+1D radial streamline (Model H & constant-D0 control)
        rad_dTf = {}
        for dTf_r in (0.0, 2.0):
            tf_d, Tf_d, _ = find_crossing_tau(tr_tmp, eos_rad, delta_Tf=dTf_r)
            rfHd = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_H_d, tau_end=tf_d, n_steps=300)
            rfHcd = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_H_ctrl_d, tau_end=tf_d, n_steps=300)
            Weq_fd = rfHd["W_nn_eq_crit"] + rfHd["W_nn_eq_nc"]
            acHd = proton_acceptance_integrals(Qs_rad, rfHd["W_nn_full"], rfHd["W_nn_nc"], Weq_fd, rfHd["W_nn_eq_nc"], tf_d, Tf_d, y_max=1.0)
            acHcd = proton_acceptance_integrals(Qs_rad, rfHcd["W_nn_full"], rfHcd["W_nn_nc"], Weq_fd, rfHcd["W_nn_eq_nc"], tf_d, Tf_d, y_max=1.0)
            rad_dTf[f"dT{int(dTf_r)}"] = {
                "tau_f": tf_d, "T_f": Tf_d,
                "max_vr": float(np.max(stream["vr"][stream["tau"] <= tf_d])),
                "H_R_full_eq": acHd["R_full_eq"], "H_R_nc_eq_nc": acHd["R_nc_eq_nc"],
                "H_R_crit_eq_crit": acHd["R_crit_eq_crit"], "H_R_crit_nc": acHd["R_crit_nc"],
                "H_ctrl_R_crit_eq_crit": acHcd["R_crit_eq_crit"], "H_ctrl_R_crit_nc": acHcd["R_crit_nc"],
                "H_over_ctrl_I_crit": acHd["I_crit"] / acHcd["I_crit"] if abs(acHcd["I_crit"]) > 1e-30 else float("nan"),
            }
        rad_results[f"ri_{r_i:.1f}"] = {
            "r_i": r_i, "r_f": r_f_fo, "T_i": float(stream["T"][0]),
            "tau_f": tf_s, "T_f": Tf_s, "mu_f": muf_s,
            "max_vr": max_vr, "xi_max_fm": stream["xi_max_fm"],
            "H_acc_y1": acH, "H_ctrl_acc_y1": acHc, "A1_acc_y1": acA,
            "H_R_full_Q": sample_ratios(Qs_rad, rfH["W_nn_full"], Weq_f, (0.0, 0.25, 0.5, 1.0, 2.0)),
            "H_R_nc_Q": sample_ratios(Qs_rad, rfH["W_nn_nc"], rfH["W_nn_eq_nc"], (0.0, 0.25, 0.5, 1.0, 2.0)),
            "A1_R_full_Q": sample_ratios(Qs_rad, rfA["W_nn_full"], Weq_f, (0.0, 0.25, 0.5, 1.0, 2.0)),
            "delta_Tf_H": rad_dTf,
        }
    results["radial_flow_CEP_C"] = rad_results

    # -----------------------------------------------------------------------
    # 8. Convergence Tables (one size beyond relied-upon grid, incl. coupled crit!)
    # -----------------------------------------------------------------------
    print("\n--- [8] Convergence Tables ---")
    tr_c = trajs["CEP_C_116_500"]
    tf_c, Tf_c, _ = fo_info["CEP_C_116_500"]["dT6"]
    i_pk_c = int(np.argmax([s["xi_fm"] for s in tr_c["states_MeV"]]))
    tau_pk_c = round(float(tr_c["tau"][i_pk_c]), 3)

    conv_t = []
    for ns in [200, 400, 800, 1600]:
        rr = hm.evolve_bjorken_spectrum_fast(tr_c, Qs, tp_H_d, tf_c, orientation="eta", n_steps=ns, tau_sources=[tau_pk_c])
        ac = proton_acceptance_integrals(Qs, rr["W_nn_full"], rr["W_nn_nc"], rr["W_nn_eq_full"], rr["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        tsk = next(iter(rr["unequal_W_nn_crit"].keys()))
        idx_s = int(np.argmin(np.abs(rr["taus"] - tsk)))
        mem_c = float(np.interp(0.25, Qs, rr["unequal_W_nn_crit"][tsk][:, -1]) / np.interp(0.25, Qs, rr["unequal_W_nn_crit"][tsk][:, idx_s]))
        conv_t.append({
            "n_steps": ns, "dtau_fm": float((tf_c - tr_c["tau"][0]) / ns),
            "R_full_eq_y1": ac["R_full_eq"], "R_nc_eq_nc_y1": ac["R_nc_eq_nc"], "R_crit_nc_y1": ac["R_crit_nc"],
            "W_full_Q0.5": float(np.interp(0.5, Qs, rr["W_nn_full"])),
            "W_coupled_crit_Q0.25": float(np.interp(0.25, Qs, rr["W_nn_crit"])),
            "mem_coupled_crit_W_Q0.25": mem_c,
        })
        print(f"  Time conv n={ns:4d}: R_full={ac['R_full_eq']:.7f}, R_crit_nc={ac['R_crit_nc']:.7f}, W_c(0.25)={conv_t[-1]['W_coupled_crit_Q0.25']:.7e}, mem_c(0.25)={mem_c:.6f}")

    conv_q = []
    for (nQ, Qmax) in [(81, 4.0), (161, 6.0), (321, 8.0), (641, 12.0), (641, 16.0), (961, 24.0)]:
        Qg = np.linspace(0.0, Qmax, nQ)
        rr = hm.evolve_bjorken_spectrum_fast(tr_c, Qg, tp_H_d, tf_c, orientation="eta", n_steps=400 if Qmax > 12.0 else 800)
        ac = proton_acceptance_integrals(Qg, rr["W_nn_full"], rr["W_nn_nc"], rr["W_nn_eq_full"], rr["W_nn_eq_nc"], tf_c, Tf_c, y_max=1.0)
        Wt = smooth_hann_ift_3d(Qg, rr["W_nn_crit"], np.array([1.0, 3.0, 6.0]))
        wt_full = smooth_hann_ift_3d(Qg, rr["W_nn_crit"], rs_fm)
        min_dip = float(np.min(rs_fm ** 2 * wt_full))
        conv_q.append({
            "N_Q": nQ, "Q_max": Qmax, "dQ": float(Qmax / (nQ - 1)),
            "R_full_eq_y1": ac["R_full_eq"], "R_nc_eq_nc_y1": ac["R_nc_eq_nc"], "R_crit_nc_y1": ac["R_crit_nc"],
            "Wt_crit_r1": float(Wt[0]), "Wt_crit_r3": float(Wt[1]), "Wt_crit_r6": float(Wt[2]),
            "min_r2_Wt_crit": min_dip,
        })
        print(f"  Q conv N_Q={nQ:3d} Qmax={Qmax:4.1f}: R_full={ac['R_full_eq']:.7f}, R_crit_nc={ac['R_crit_nc']:.7f}, Wt_crit(3fm)={Wt[1]:.6e}, min_dip={min_dip:+.4e}")

    conv_r = []
    for (Nr, dt_r) in [(100, 0.04), (200, 0.02), (400, 0.01)]:
        rh_c = hm.RadialHydro1p1D(eos_rad, r_max=16.0, Nr=Nr)
        hyd_c = rh_c.solve(tau_i=1.0, tau_f_max=16.0, T_center_i=160.0, m_target=11.15, mu_guess_i=510.0,
                           R_WS=6.38, a_WS=0.535, T_bg=82.0, T_min=80.0, dtau=dt_r, save_every=max(1, int(round(0.1 / dt_r))))
        st_c = hm.extract_radial_streamline(hyd_c, r_i=2.0, eos=eos_rad, T_stop=85.0)
        tfs, Tfs, _ = find_crossing_tau({"tau": st_c["tau"], "T": st_c["T"], "mu": st_c["mu"]}, eos_rad, delta_Tf=6.0)
        rm = hm.evolve_streamline_spectrum_fast(st_c, np.array([0.0, 0.25, 0.5, 1.0]), tp_H_d, tau_end=tfs, n_steps=300)
        conv_r.append({
            "Nr": Nr, "dtau": dt_r, "tau_f_ri2": tfs, "r_f_ri2": float(np.interp(tfs, st_c["tau"], st_c["r"])),
            "max_vr": float(np.max(st_c["vr"][st_c["tau"] <= tfs])),
            "W_nn_Q0.5": float(rm["W_nn_full"][2]),
            "W_crit_Q0.25": float(rm["W_nn_crit"][1]),
        })
        print(f"  Radial conv Nr={Nr:3d} dt={dt_r:.2f}: tauf={tfs:.4f}, rf={conv_r[-1]['r_f_ri2']:.4f}, W(0.5)={conv_r[-1]['W_nn_Q0.5']:.6e}, Wc(0.25)={conv_r[-1]['W_crit_Q0.25']:.6e}")

    # Also check time-step convergence of crossover (Delta T_f = 0) H vs constant-D0 control on CEP-C
    tf_c0, Tf_c0, _ = fo_info["CEP_C_116_500"]["dT0"]
    conv_t_co = []
    for ns in [200, 400, 800, 1600]:
        rH0 = hm.evolve_bjorken_spectrum_fast(tr_c, Qs, tp_H_d, tf_c0, orientation="eta", n_steps=ns)
        rHc0 = hm.evolve_bjorken_spectrum_fast(tr_c, Qs, tp_H_ctrl_d, tf_c0, orientation="eta", n_steps=ns)
        aH0 = proton_acceptance_integrals(Qs, rH0["W_nn_full"], rH0["W_nn_nc"], rH0["W_nn_eq_full"], rH0["W_nn_eq_nc"], tf_c0, Tf_c0, y_max=1.0)
        aHc0 = proton_acceptance_integrals(Qs, rHc0["W_nn_full"], rHc0["W_nn_nc"], rHc0["W_nn_eq_full"], rHc0["W_nn_eq_nc"], tf_c0, Tf_c0, y_max=1.0)
        conv_t_co.append({
            "n_steps": ns, "dtau_fm": float((tf_c0 - tr_c["tau"][0]) / ns),
            "H_R_crit_eq_crit": aH0["R_crit_eq_crit"],
            "H_ctrl_R_crit_eq_crit": aHc0["R_crit_eq_crit"],
            "H_over_ctrl_I_crit": aH0["I_crit"] / aHc0["I_crit"],
        })
        print(f"  Crossover conv n={ns:4d}: H={aH0['R_crit_eq_crit']:.7f}, ctrl={aHc0['R_crit_eq_crit']:.7f}, H/ctrl={aH0['I_crit']/aHc0['I_crit']:.6f}")

    # Also check convergence on the sharpest CEP-B point (m=7.3, dTi=20 MeV) and CEP-A crossover (dTf=0)
    Ti_b73, mui_b73 = solve_Ti_fixed_offset_above_co(eosB, 7.3, dT_above_co=20.0, mu_guess=635.0)
    tr_b73 = hm.build_bjorken_trajectory(eosB, T_i=Ti_b73, tau_i=1.0, m_target=7.3, mu_guess_i=mui_b73, tau_max=30.0, stop_at_T=eosB.Tc - 12.0)
    tf_b73, Tf_b73, _ = find_crossing_tau(tr_b73, eosB, delta_Tf=6.0)
    conv_b73 = []
    for (nQ, ns) in [(321, 400), (321, 800), (641, 400), (641, 800)]:
        Qg = np.linspace(0.0, 8.0, nQ)
        rHb = hm.evolve_bjorken_spectrum_fast(tr_b73, Qg, tp_H_d, tf_b73, orientation="eta", n_steps=ns)
        rHcb = hm.evolve_bjorken_spectrum_fast(tr_b73, Qg, tp_H_ctrl_d, tf_b73, orientation="eta", n_steps=ns)
        aHb = proton_acceptance_integrals(Qg, rHb["W_nn_full"], rHb["W_nn_nc"], rHb["W_nn_eq_full"], rHb["W_nn_eq_nc"], tf_b73, Tf_b73, y_max=1.0)
        aHcb = proton_acceptance_integrals(Qg, rHcb["W_nn_full"], rHcb["W_nn_nc"], rHcb["W_nn_eq_full"], rHcb["W_nn_eq_nc"], tf_b73, Tf_b73, y_max=1.0)
        conv_b73.append({
            "N_Q": nQ, "n_steps": ns,
            "H_R_crit_eq_crit": aHb["R_crit_eq_crit"], "H_ctrl_R_crit_eq_crit": aHcb["R_crit_eq_crit"],
            "H_over_ctrl_I_crit": aHb["I_crit"] / aHcb["I_crit"],
        })
        print(f"  CEP-B m=7.3 conv NQ={nQ} n={ns}: H={aHb['R_crit_eq_crit']:.7f}, ctrl={aHcb['R_crit_eq_crit']:.7f}, H/c={aHb['I_crit']/aHcb['I_crit']:.7f}")

    tr_a = trajs["CEP_A_90_600"]
    tf_a0, Tf_a0, _ = fo_info["CEP_A_90_600"]["dT0"]
    conv_a0 = []
    for (nQ, ns) in [(321, 400), (321, 800), (641, 400)]:
        Qg = np.linspace(0.0, 8.0, nQ)
        rHa = hm.evolve_bjorken_spectrum_fast(tr_a, Qg, tp_H_d, tf_a0, orientation="eta", n_steps=ns)
        rHca = hm.evolve_bjorken_spectrum_fast(tr_a, Qg, tp_H_ctrl_d, tf_a0, orientation="eta", n_steps=ns)
        aHa = proton_acceptance_integrals(Qg, rHa["W_nn_full"], rHa["W_nn_nc"], rHa["W_nn_eq_full"], rHa["W_nn_eq_nc"], tf_a0, Tf_a0, y_max=1.0)
        aHca = proton_acceptance_integrals(Qg, rHca["W_nn_full"], rHca["W_nn_nc"], rHca["W_nn_eq_full"], rHca["W_nn_eq_nc"], tf_a0, Tf_a0, y_max=1.0)
        conv_a0.append({
            "N_Q": nQ, "n_steps": ns,
            "H_R_crit_eq_crit": aHa["R_crit_eq_crit"], "H_ctrl_R_crit_eq_crit": aHca["R_crit_eq_crit"],
            "H_over_ctrl_I_crit": aHa["I_crit"] / aHca["I_crit"],
        })
        print(f"  CEP-A dT0 conv NQ={nQ} n={ns}: H={aHa['R_crit_eq_crit']:.7f}, ctrl={aHca['R_crit_eq_crit']:.7f}, H/c={aHa['I_crit']/aHca['I_crit']:.7f}")

    # -----------------------------------------------------------------------
    # 9. Constant-D0 Control Diagnostics (Timescales, Optical Depth, D0 Robustness)
    # -----------------------------------------------------------------------
    print("\n--- [9] Constant-D0 Control Diagnostics (Timescales, Optical Depth, D0 Scan) ---")
    K1 = float(hm.kawasaki_K(1.0))
    co_timescales = {}
    for key in ["CEP_A_90_600", "CEP_B_107_635", "CEP_C_116_500"]:
        tr_k = trajs[key]
        tau_co, T_co, _ = fo_info[key]["dT0"]
        tau_f6, _, _ = fo_info[key]["dT6"]
        t_fine = np.linspace(float(tr_k["tau"][0]), tau_f6, 2001)
        cp_s = np.array([max(hm._interp_state_fm(tr_k, float(t))["cp_sing"], 0.0) for t in t_fine])
        xis = np.array([hm._interp_state_fm(tr_k, float(t))["xi"] for t in t_fine])
        above = t_fine[cp_s >= 0.5 * np.max(cp_s)]
        fwhm = float(above[-1] - above[0]) if len(above) > 1 else 0.0
        xi_max = float(np.max(xis))
        Q_acc = 1.0 / tau_co
        Q_oz = 1.0 / xi_max
        D0_ref, xi0_ref = 0.5, 0.5
        tau_diff_oz = 1.0 / (2.0 * D0_ref * Q_oz ** 2)
        tau_kaw_oz = 1.0 / (2.0 * D0_ref * xi0_ref / (xi_max ** 3) * K1)
        tau_diff_acc = 1.0 / (2.0 * D0_ref * Q_acc ** 2)
        tau_kaw_acc = 1.0 / (2.0 * D0_ref * xi0_ref / (xi_max ** 3) * float(hm.kawasaki_K(Q_acc * xi_max)))
        mask_pk = (t_fine >= above[0]) & (t_fine <= min(above[-1], tau_co))
        if np.sum(mask_pk) < 2:
            mask_pk = t_fine <= tau_co
        t_pk = t_fine[mask_pk]
        Q_t = Q_acc * tau_co / t_pk
        xi_t = xis[mask_pk]
        opt_ctrl = float(np.trapezoid(2.0 * D0_ref * Q_t ** 2, t_pk))
        opt_kaw = float(np.trapezoid(2.0 * D0_ref * xi0_ref / (xi_t ** 3) * hm.kawasaki_K(Q_t * xi_t), t_pk))
        K_Q = proton_acceptance_kernel(Qs, tau_co, T_co, y_max=1.0)
        Q_mean_K = float(np.trapezoid(Qs * K_Q, Qs) / np.trapezoid(K_Q, Qs))
        co_timescales[key] = {
            "tau_co_fm": tau_co, "xi_max_fm": xi_max, "inv_xi_max_fm_inv": Q_oz,
            "Q_acc_fm_inv": Q_acc, "Q_mean_K_fm_inv": Q_mean_K, "fwhm_cp_sing_fm": fwhm,
            "tau_diff_oz_fm": tau_diff_oz, "tau_kaw_oz_fm": tau_kaw_oz,
            "tau_diff_acc_fm": tau_diff_acc, "tau_kaw_acc_fm": tau_kaw_acc,
            "peak_optical_depth_ctrl_Qacc": opt_ctrl, "peak_optical_depth_kaw_Qacc": opt_kaw,
        }
        print(f"  {key}: FWHM={fwhm:.3f} fm, tau_diff(1/xi)={tau_diff_oz:.1f} fm, tau_diff(Q_acc)={tau_diff_acc:.1f} fm, opt_ctrl={opt_ctrl:.4f}, opt_kaw={opt_kaw:.4f}")

    co_D0_scan = {}
    for D0_v in (0.25, 0.50, 1.00, 2.00):
        tpH_v = hm.TransportParams(mode="H", D0_fm=D0_v, xi0_fm=0.5, critical_slowing_down=True)
        tpC_v = hm.TransportParams(mode="H", D0_fm=D0_v, xi0_fm=0.5, critical_slowing_down=False)
        row_d = {}
        for key in ["CEP_A_90_600", "CEP_B_107_635", "CEP_C_116_500"]:
            tau_co, T_co, _ = fo_info[key]["dT0"]
            rHv = hm.evolve_bjorken_spectrum_fast(trajs[key], Qs, tpH_v, tau_co, orientation="eta", n_steps=400)
            rCv = hm.evolve_bjorken_spectrum_fast(trajs[key], Qs, tpC_v, tau_co, orientation="eta", n_steps=400)
            aHv = proton_acceptance_integrals(Qs, rHv["W_nn_full"], rHv["W_nn_nc"], rHv["W_nn_eq_full"], rHv["W_nn_eq_nc"], tau_co, T_co, y_max=1.0)
            aCv = proton_acceptance_integrals(Qs, rCv["W_nn_full"], rCv["W_nn_nc"], rCv["W_nn_eq_full"], rCv["W_nn_eq_nc"], tau_co, T_co, y_max=1.0)
            row_d[key] = {
                "H_R_crit_eq_crit": aHv["R_crit_eq_crit"],
                "H_ctrl_R_crit_eq_crit": aCv["R_crit_eq_crit"],
                "H_over_ctrl_I_crit": aHv["I_crit"] / aCv["I_crit"],
            }
        co_D0_scan[f"D0_{D0_v:.2f}"] = row_d
        print(f"  Crossover D0={D0_v:.2f}: A={row_d['CEP_A_90_600']['H_R_crit_eq_crit']:.4f}/{row_d['CEP_A_90_600']['H_ctrl_R_crit_eq_crit']:.4f} | "
              f"B={row_d['CEP_B_107_635']['H_R_crit_eq_crit']:.4f}/{row_d['CEP_B_107_635']['H_ctrl_R_crit_eq_crit']:.4f} | "
              f"C={row_d['CEP_C_116_500']['H_R_crit_eq_crit']:.4f}/{row_d['CEP_C_116_500']['H_ctrl_R_crit_eq_crit']:.4f}")

    # CEP-B (dTi=20 MeV) D0 robustness & FWHM diagnostic across m=10.5..7.3
    cepB_D0_scan = {}
    cepB_fwhm = {}
    ms_B_diag = [10.5, 9.5, 8.6, 8.2, 7.7, 7.3]
    tr_B_diag = {}
    for m_val in ms_B_diag:
        Ti_m, mui_m = solve_Ti_fixed_offset_above_co(eosB, m_val, dT_above_co=20.0, mu_guess=635.0)
        tr_m = hm.build_bjorken_trajectory(eosB, T_i=Ti_m, tau_i=1.0, m_target=m_val, mu_guess_i=mui_m, tau_max=30.0, stop_at_T=eosB.Tc - 12.0)
        tf_m, Tf_m, muf_m = find_crossing_tau(tr_m, eosB, delta_Tf=6.0)
        t_f = np.linspace(1.0, tf_m, 1001)
        cps = np.array([max(hm._interp_state_fm(tr_m, float(t))["cp_sing"], 0.0) for t in t_f])
        ab = t_f[cps >= 0.5 * np.max(cps)]
        cepB_fwhm[f"m_{m_val:.1f}"] = {"xi_max_fm": float(tr_m["xi_max_fm"]), "fwhm_cp_sing_fm": float(ab[-1] - ab[0]) if len(ab) > 1 else 0.0}
        tr_B_diag[m_val] = (tr_m, tf_m, Tf_m, muf_m)
    for D0_v in (0.25, 0.50, 1.00):
        tpH_v = hm.TransportParams(mode="H", D0_fm=D0_v, xi0_fm=0.5, critical_slowing_down=True)
        tpC_v = hm.TransportParams(mode="H", D0_fm=D0_v, xi0_fm=0.5, critical_slowing_down=False)
        drows = []
        for m_val in ms_B_diag:
            tr_m, tf_m, Tf_m, muf_m = tr_B_diag[m_val]
            rHv = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tpH_v, tf_m, orientation="eta", n_steps=400)
            rCv = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tpC_v, tf_m, orientation="eta", n_steps=400)
            aHv = proton_acceptance_integrals(Qs, rHv["W_nn_full"], rHv["W_nn_nc"], rHv["W_nn_eq_full"], rHv["W_nn_eq_nc"], tf_m, Tf_m, y_max=1.0)
            aCv = proton_acceptance_integrals(Qs, rCv["W_nn_full"], rCv["W_nn_nc"], rCv["W_nn_eq_full"], rCv["W_nn_eq_nc"], tf_m, Tf_m, y_max=1.0)
            drows.append({
                "m": m_val, "mu_f": muf_m, "xi_max_fm": float(tr_m["xi_max_fm"]),
                "H_R_crit_eq_crit": aHv["R_crit_eq_crit"], "H_ctrl_R_crit_eq_crit": aCv["R_crit_eq_crit"],
                "H_over_ctrl_I_crit": aHv["I_crit"] / aCv["I_crit"],
            })
        cepB_D0_scan[f"D0_{D0_v:.2f}"] = drows
        print(f"  CEP-B dTi=20 D0={D0_v:.2f}: m=10.5 H/c={drows[0]['H_over_ctrl_I_crit']:.3f} -> m=7.3 H/c={drows[-1]['H_over_ctrl_I_crit']:.3f} "
              f"(H: {drows[1]['H_R_crit_eq_crit']:.3f}->{drows[-1]['H_R_crit_eq_crit']:.3f}, ctrl: {drows[1]['H_ctrl_R_crit_eq_crit']:.3f}->{drows[-1]['H_ctrl_R_crit_eq_crit']:.3f})")

    results["control_diagnostics"] = {
        "crossover_timescales": co_timescales,
        "crossover_D0_scan": co_D0_scan,
        "cepB_dTi20_fwhm": cepB_fwhm,
        "cepB_dTi20_D0_scan": cepB_D0_scan,
    }
    results["convergence"] = {
        "time": conv_t, "time_crossover_dT0": conv_t_co,
        "cepB_m73": conv_b73, "cepA_crossover_dT0": conv_a0,
        "Q_grid": conv_q, "radial": conv_r,
    }
    results["meta"]["wall_time_s"] = round(time.time() - t0_wall, 2)

    out_path = os.path.join(_HERE, "results_pc008508.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {results['meta']['wall_time_s']} s -> {out_path}")


if __name__ == "__main__":
    main()
