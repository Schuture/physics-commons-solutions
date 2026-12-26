"""Main production solver for PC-008508:
Real-time evolution of critical baryon correlations through freeze-out.

Reports clean, non-cancelling, physically exact observables:
  1. Full coupled baryon correlator W_nn^full(tau_f, Q) vs equilibrium W_nn^{full,eq}(T_f, mu_f, Q):
       R_full(Q) = W_nn^full / W_nn^{full,eq},   R_full_acc(y_max)
  2. Slow entropy-per-baryon (critical-mode) correlator W_mm^full vs W_mm^{full,eq}:
       R_mm(Q) = W_mm^full / W_mm^{full,eq}
  3. Isolated singular critical contribution (strictly positive c_p^{sing,+}):
       W_nn^{crit,eq}(tau, Q) = (n_m/n)^2 * c_p^{sing,+}(tau) / (1 + (Q xi)^2),
     evolved directly via the exact 4x4 retarded/Lyapunov difference AND compared against
     both freeze-out equilibrium (for Delta T_f = 0, 2, 4, 6 MeV) and peak equilibrium!
  4. Exact unequal-time connected correlator W_nn(tau, tau'; Q) & retarded propagator G^R_{nn}(tau, tau'; Q).
  5. Real-space equal-time & unequal-time correlators r^2 W_tilde(r) (clean Q_max=16 check for zero Gibbs ringing).
  6. Direct head-to-head Model H (conserved eps, n, g + Kawasaki) vs Model A (non-conserved, 2512.03614).
  7. 1+1D boost-invariant azimuthally symmetric radial-flow background (Woods-Saxon Au+Au).
  8. Convergence tables (dtau, Q grid/cutoff, radial Nr) running one size beyond what is relied upon.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np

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


def proton_acceptance_integrals(
    Qs: np.ndarray,
    W_full: np.ndarray,
    W_eq_full: np.ndarray,
    W_nc_eq: np.ndarray,
    W_crit_pos: np.ndarray,
    W_crit_pos_eq: np.ndarray,
    tau_f: float,
    T_f_MeV: float,
    m_p_MeV: float = 938.272,
    y_max: float = 1.0,
) -> Dict:
    """Acceptance-integrated proton fluctuation ratios (2204.00639 Eq. 62 kernel)."""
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
    I_full = float(np.trapezoid(K_Q * W_full, Qs))
    I_eq = float(np.trapezoid(K_Q * W_eq_full, Qs))
    I_nc = float(np.trapezoid(K_Q * W_nc_eq, Qs))
    I_cp = float(np.trapezoid(K_Q * W_crit_pos, Qs))
    I_cp_eq = float(np.trapezoid(K_Q * W_crit_pos_eq, Qs))
    return {
        "R_full_eq": I_full / I_eq if abs(I_eq) > 1e-30 else float("nan"),
        "R_full_nc": I_full / I_nc if abs(I_nc) > 1e-30 else float("nan"),
        "R_eq_nc": I_eq / I_nc if abs(I_nc) > 1e-30 else float("nan"),
        "R_crit_pos_eq": I_cp / I_cp_eq if I_cp_eq > 1e-12 else float("nan"),
        "I_full": I_full, "I_eq": I_eq, "I_nc": I_nc,
        "I_crit_pos": I_cp, "I_crit_pos_eq": I_cp_eq,
    }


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
    """Evolve the strictly positive critical excess mode delta_m_sing -> delta_n_crit = n_m * delta_m_sing
    with exact Bjorken 1/tau dilution, wavevector redshifting, and Kawasaki Model H (or Model A) rate!

    Also returns exact two-time unequal-time correlator W_nn^{crit}(tau, tau'; Q) and retarded propagator
    G^R(tau, tau'; Q) for the critical mode, plus peak equilibrium W_nn^{crit,eq}(tau_peak, Q).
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

    # Track peak equilibrium W_nn^{crit,eq}(Q) over [tau_i, tau_end]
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
        C_eq_m, gam_m, stm = _mode_eq_and_rate(tm)
        em = np.exp(-gam_m * dt)
        C = em * C + (1.0 - em) * C_eq_m

        st1 = hm._interp_state_fm(traj, t1)
        C1_eq, _, st1 = _mode_eq_and_rate(t1)
        W1_eq_nn = (st1["n_m"] ** 2) * (t1 * C1_eq)
        if W1_eq_nn[0] > W_peak_eq[0]:
            W_peak_eq = W1_eq_nn.copy()
            tau_peak_eq = t1

        for ts in list(active_GR.keys()):
            active_GR[ts] = em * active_GR[ts]
            # Retarded propagator for delta_n: (n_m(t1)/n_m(ts)) * (t1/ts)? Actually G^R_{mm}(t1, ts) = exp(-int gam/2 dt)!
            GR_m = active_GR[ts]
            GR_hist[ts][:, k + 1] = GR_m
            # Equal-time cov at ts is C_at_src[ts]; unequal-time W_nn(t1, ts) = sqrt(t1*ts) * n_m(t1) n_m(ts) * G^R_m * C_m(ts)
            W_un[ts][:, k + 1] = math.sqrt(t1 * ts) * st1["n_m"] * nm_at_src[ts] * GR_m * C_at_src[ts]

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
    # Note: for active_GR, we propagated exp(-gam*dt) = exp(-2*gamma_lam*Q^2*dt), which is [G^R_m]^2!
    # Fix exact field propagator: G^R_m(t, t') = exp(-int (gam/2) dt)!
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


def smooth_hann_ift_3d(Qs: np.ndarray, W_Q: np.ndarray, rs_fm: np.ndarray) -> np.ndarray:
    """3D isotropic inverse Fourier transform of (W_Q - W_inf) using a cosine-taper window
    above 0.75*Q_max to suppress artificial Gibbs ringing from the finite Q_max cutoff."""
    W_sub = W_Q - W_Q[-1]
    Qmax = float(Qs[-1])
    win = np.ones_like(Qs)
    tap = Qs > 0.75 * Qmax
    win[tap] = 0.5 * (1.0 + np.cos(math.pi * (Qs[tap] - 0.75 * Qmax) / (0.25 * Qmax)))
    return hm.inverse_fourier_3d_iso(Qs, W_sub * win, rs_fm)


def main():
    t0_wall = time.time()
    print("=== PC-008508 Production Run (OMP_NUM_THREADS=1) ===")
    lat = qe.LatticeRegularEoS()

    Qs = np.linspace(0.0, 8.0, 321)      # Rely on (321, 8.0); convergence checks (641, 12.0)
    Qs_ft = np.linspace(0.0, 16.0, 641)  # Extra-wide Q grid for artifact-free spatial Fourier transform!
    n_steps_main = 800                   # Rely on 800; convergence checks 1600
    rs_fm = np.linspace(0.1, 12.0, 120)

    results = {"meta": {"hbarc_MeV_fm": HBARC, "n_steps_main": n_steps_main, "N_Q_main": len(Qs), "Q_max_main": float(Qs[-1])}}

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
            f"m={tr['m']:.2f}, Ti={tr['T'][0]:.1f}->Tco={fo0[1]:.1f}(tau={fo0[0]:.2f})->Tf6={fo6[1]:.1f}(muf={fo6[2]:.1f},tau={fo6[0]:.2f}) | "
            f"peak tau={tr['tau'][i_pk]:.2f} ({tr['T'][i_pk]:.1f},{tr['mu'][i_pk]:.1f}) xi_max={tr['xi_max_fm']:.2f} fm | stable={tr['all_stable']}"
        )

    # -----------------------------------------------------------------------
    # 2. Core Equal-Time & Unequal-Time Analysis (all 3 CEPs!)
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
        tp_A = hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, xi0_fm=0.5, eta_over_s=0.08, zeta_over_s_reg=0.05, include_zeta_crit=False)
        tp_A8 = hm.TransportParams(mode="A", Gamma0_fm_inv=8.0, xi0_fm=0.5, eta_over_s=0.08, zeta_over_s_reg=0.05, include_zeta_crit=False)

        # Full 4x4 coupled (eps, n, g_perp, g_eta)
        rH = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_H, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        rA = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        rA8 = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A8, tau_f, orientation="eta", n_steps=n_steps_main)

        # Isolated positive critical mode (delta_n_crit = n_m * delta_m_sing)
        cH = evolve_isolated_crit_mode(tr, Qs, tp_H, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        cA = evolve_isolated_crit_mode(tr, Qs, tp_A, tau_f, orientation="eta", n_steps=n_steps_main, tau_sources=tau_sources)
        cA8 = evolve_isolated_crit_mode(tr, Qs, tp_A8, tau_f, orientation="eta", n_steps=n_steps_main)

        # Also check spatial transform on wide Q grid Q_max=16 fm^-1 (zero Gibbs ringing!)
        cH_ft = evolve_isolated_crit_mode(tr, Qs_ft, tp_H, tau_f, orientation="eta", n_steps=400)
        cA_ft = evolve_isolated_crit_mode(tr, Qs_ft, tp_A, tau_f, orientation="eta", n_steps=400)
        Wt_H = smooth_hann_ift_3d(Qs_ft, cH_ft["W_nn_crit_pos"], rs_fm)
        Wt_Heq = smooth_hann_ift_3d(Qs_ft, cH_ft["W_nn_crit_pos_eq"], rs_fm)
        Wt_A = smooth_hann_ift_3d(Qs_ft, cA_ft["W_nn_crit_pos"], rs_fm)
        # Check exact Model H zero-integral conservation sum rule (Q=0 starts at tiny initial crit -> small)
        int_H = float(4.0 * math.pi * np.trapezoid(rs_fm ** 2 * Wt_H, rs_fm))
        int_A = float(4.0 * math.pi * np.trapezoid(rs_fm ** 2 * Wt_A, rs_fm))

        # Acceptance-integrated proton fluctuation ratios (y_max = 1.0 and 0.5)
        acc_H = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], cH["W_nn_crit_pos"], cH["W_nn_crit_pos_eq"], tau_f, T_f, y_max=1.0)
        acc_H_05 = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], cH["W_nn_crit_pos"], cH["W_nn_crit_pos_eq"], tau_f, T_f, y_max=0.5)
        acc_A = proton_acceptance_integrals(Qs, rA["W_nn_full"], rA["W_nn_eq_full"], rA["W_nn_eq_nc"], cA["W_nn_crit_pos"], cA["W_nn_crit_pos_eq"], tau_f, T_f, y_max=1.0)
        acc_A8 = proton_acceptance_integrals(Qs, rA8["W_nn_full"], rA8["W_nn_eq_full"], rA8["W_nn_eq_nc"], cA8["W_nn_crit_pos"], cA8["W_nn_crit_pos_eq"], tau_f, T_f, y_max=1.0)

        # Delta T_f scan (0, 2, 4, 6, 9 MeV) — shows freeze-out memory flattening!
        dTf_scan = {}
        for lbl, (tf_d, Tf_d, muf_d) in fo_info[key].items():
            rHd = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_H, tf_d, orientation="eta", n_steps=400)
            rAd = hm.evolve_bjorken_spectrum_fast(tr, Qs, tp_A, tf_d, orientation="eta", n_steps=400)
            cHd = evolve_isolated_crit_mode(tr, Qs, tp_H, tf_d, orientation="eta", n_steps=400)
            cAd = evolve_isolated_crit_mode(tr, Qs, tp_A, tf_d, orientation="eta", n_steps=400)
            aH = proton_acceptance_integrals(Qs, rHd["W_nn_full"], rHd["W_nn_eq_full"], rHd["W_nn_eq_nc"], cHd["W_nn_crit_pos"], cHd["W_nn_crit_pos_eq"], tf_d, Tf_d, y_max=1.0)
            aA = proton_acceptance_integrals(Qs, rAd["W_nn_full"], rAd["W_nn_eq_full"], rAd["W_nn_eq_nc"], cAd["W_nn_crit_pos"], cAd["W_nn_crit_pos_eq"], tf_d, Tf_d, y_max=1.0)
            dTf_scan[lbl] = {
                "tau_f": tf_d, "T_f": Tf_d, "mu_f": muf_d,
                "H_R_full_eq": aH["R_full_eq"], "H_R_crit_pos_eq": aH["R_crit_pos_eq"],
                "H_crit_pos_int": aH["I_crit_pos"], "eq_crit_pos_int": aH["I_crit_pos_eq"],
                "A1_R_full_eq": aA["R_full_eq"], "A1_R_crit_pos_eq": aA["R_crit_pos_eq"],
                "A1_crit_pos_int": aA["I_crit_pos"],
                "H_R_full_Q0": float(rHd["W_nn_full"][0] / rHd["W_nn_eq_full"][0]),
                "A1_R_full_Q0": float(rAd["W_nn_full"][0] / rAd["W_nn_eq_full"][0]),
                "H_R_crit_peak_Q0.25": float(np.interp(0.25, Qs, cHd["W_nn_crit_pos"]) / max(np.interp(0.25, Qs, cHd["W_nn_crit_pos_peak_eq"]), 1e-30)),
            }

        # Unequal-time correlators (both full coupled 4x4 AND isolated critical mode!)
        taus_u = rH["taus"]
        un_data = {}
        for ts_key in sorted(cH["W_un_crit_pos"].keys()):
            idx_ts = int(np.argmin(np.abs(taus_u - ts_key)))
            Wun_c_tf = cH["W_un_crit_pos"][ts_key][:, -1]
            Wun_c_ts = cH["W_un_crit_pos"][ts_key][:, idx_ts]
            Wun_f_tf = rH["unequal_W_nn_full"][ts_key][:, -1]
            Wun_f_ts = rH["unequal_W_nn_full"][ts_key][:, idx_ts]
            gr_f = rH["GR_nn"][ts_key][:, -1]
            gr_c = cH["GR_m"][ts_key][:, -1]
            un_data[f"{ts_key:.3f}"] = {
                "tau_src": float(ts_key), "dtau": float(tau_f - ts_key),
                "Q_vals": [0.0, 0.1, 0.25, 0.5, 1.0, 2.0],
                "W_crit_pos_tf_ts": [float(np.interp(q, Qs, Wun_c_tf)) for q in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]],
                "W_crit_pos_ts_ts": [float(np.interp(q, Qs, Wun_c_ts)) for q in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]],
                "W_full_tf_ts": [float(np.interp(q, Qs, Wun_f_tf)) for q in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]],
                "W_full_ts_ts": [float(np.interp(q, Qs, Wun_f_ts)) for q in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]],
                "GR_nn_full_tf_ts": [float(np.interp(q, Qs, gr_f)) for q in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]],
                "GR_m_crit_tf_ts": [float(np.interp(q, Qs, gr_c)) for q in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]],
                "mem_crit_Q0.25": float(np.interp(0.25, Qs, Wun_c_tf) / max(np.interp(0.25, Qs, Wun_c_ts), 1e-30)),
                "mem_crit_Q0.5": float(np.interp(0.5, Qs, Wun_c_tf) / max(np.interp(0.5, Qs, Wun_c_ts), 1e-30)),
                "mem_crit_Q1.0": float(np.interp(1.0, Qs, Wun_c_tf) / max(np.interp(1.0, Qs, Wun_c_ts), 1e-30)),
                "mem_full_Q0.0": float(Wun_f_tf[0] / max(Wun_f_ts[0], 1e-30)),
                "mem_full_Q0.25": float(np.interp(0.25, Qs, Wun_f_tf) / max(np.interp(0.25, Qs, Wun_f_ts), 1e-30)),
                "mem_full_Q0.5": float(np.interp(0.5, Qs, Wun_f_tf) / max(np.interp(0.5, Qs, Wun_f_ts), 1e-30)),
            }

        # Profile of unequal-time W_nn^crit(tau, tau_pk; Q) and W_nn^full(tau, tau_pk; Q) vs tau
        ts_pk_act = min(cH["W_un_crit_pos"].keys(), key=lambda t: abs(t - tau_pk))
        sub_idx = np.linspace(0, len(taus_u) - 1, 81, dtype=int)
        un_prof = {
            "tau_src": float(ts_pk_act),
            "tau": taus_u[sub_idx].tolist(),
            "crit_Q0.25_H": [float(np.interp(0.25, Qs, cH["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "crit_Q0.5_H":  [float(np.interp(0.5,  Qs, cH["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "crit_Q1.0_H":  [float(np.interp(1.0,  Qs, cH["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "crit_Q0.25_A": [float(np.interp(0.25, Qs, cA["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "crit_Q0.5_A":  [float(np.interp(0.5,  Qs, cA["W_un_crit_pos"][ts_pk_act][:, j])) for j in sub_idx],
            "full_Q0.0_H":  [float(rH["unequal_W_nn_full"][ts_pk_act][0, j]) for j in sub_idx],
            "full_Q0.25_H": [float(np.interp(0.25, Qs, rH["unequal_W_nn_full"][ts_pk_act][:, j])) for j in sub_idx],
            "full_Q0.0_A":  [float(rA["unequal_W_nn_full"][ts_pk_act][0, j]) for j in sub_idx],
            "full_Q0.25_A": [float(np.interp(0.25, Qs, rA["unequal_W_nn_full"][ts_pk_act][:, j])) for j in sub_idx],
        }

        ipk_cH = int(np.argmax(cH["W_nn_crit_pos"]))
        ipk_cA = int(np.argmax(cA["W_nn_crit_pos"]))
        print(f"  [{key}] Tf6={T_f:.1f}, muf={mu_f:.1f}, tauf={tau_f:.2f} fm, xi_max={tr['xi_max_fm']:.2f} fm (peak tau={cH['tau_peak_eq']:.2f}):")
        print(f"    Full baryon R_full_eq(y=1): H={acc_H['R_full_eq']:.3f}, A1={acc_A['R_full_eq']:.3f}, A8={acc_A8['R_full_eq']:.3f} | R_full_Q0: H={rH['W_nn_full'][0]/rH['W_nn_eq_full'][0]:.3f}, A1={rA['W_nn_full'][0]/rA['W_nn_eq_full'][0]:.3f}, A8={rA8['W_nn_full'][0]/rA8['W_nn_eq_full'][0]:.3f}")
        print(f"    Crit mode Q_pk: H={Qs[ipk_cH]:.3f}, A1={Qs[ipk_cA]:.3f} | Crit/peak_eq(Q=0.25): H={np.interp(0.25,Qs,cH['W_nn_crit_pos'])/cH['W_nn_crit_pos_peak_eq'][0]:.3f}, A1={np.interp(0.25,Qs,cA['W_nn_crit_pos'])/cA['W_nn_crit_pos_peak_eq'][0]:.3f}")
        print(f"    Spatial r^2 Wt_crit_pos min: H={np.min(rs_fm**2*Wt_H):.3e} at {rs_fm[int(np.argmin(rs_fm**2*Wt_H))]:.2f} fm (int={int_H:.3e}); A1={np.min(rs_fm**2*Wt_A):.3e} (int={int_A:.3e}); Eq={np.min(rs_fm**2*Wt_Heq):.3e}")
        print(f"    At dT=0 (crossover): H R_full={dTf_scan['dT0']['H_R_full_eq']:.3f}, A1 R_full={dTf_scan['dT0']['A1_R_full_eq']:.3f} | H R_crit={dTf_scan['dT0']['H_R_crit_pos_eq']:.3f}, A1 R_crit={dTf_scan['dT0']['A1_R_crit_pos_eq']:.3f}")

        # Real-space unequal-time snapshots from tau_peak for CEP-C/B
        W_un_r_snap = {}
        if key in ("CEP_C_116_500", "CEP_B_107_635"):
            cH_ft_u = evolve_isolated_crit_mode(tr, Qs_ft, tp_H, tau_f, orientation="eta", n_steps=400, tau_sources=[ts_pk_act])
            ts_u_act = next(iter(cH_ft_u["W_un_crit_pos"].keys()))
            idx_pk_u = int(np.argmin(np.abs(cH_ft_u["taus"] - ts_u_act)))
            for frac, lbl in [(0.0, "dt_0"), (0.5, "dt_mid"), (1.0, "dt_fo")]:
                jj = int(round(idx_pk_u + frac * (len(cH_ft_u["taus"]) - 1 - idx_pk_u)))
                wt_u = smooth_hann_ift_3d(Qs_ft, cH_ft_u["W_un_crit_pos"][ts_u_act][:, jj], rs_fm)
                W_un_r_snap[lbl] = {
                    "dtau": float(cH_ft_u["taus"][jj] - ts_u_act),
                    "r_fm": rs_fm[::2].tolist(),
                    "r2_Wt": (rs_fm ** 2 * wt_u)[::2].tolist(),
                    "min_r2_Wt": float(np.min(rs_fm ** 2 * wt_u)),
                    "r_min": float(rs_fm[int(np.argmin(rs_fm ** 2 * wt_u))]),
                    "Wt_at_0.5fm": float(np.interp(0.5, rs_fm, wt_u)),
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
            "xi_f_fm": float(hm._interp_state_fm(tr, tau_f)["xi"]),
            "all_stable": tr["all_stable"],
            "cs2_range": [tr["min_cs2"], tr["max_cs2"]],
            "H_acc_y1": acc_H, "H_acc_y05": acc_H_05, "A1_acc_y1": acc_A, "A8_acc_y1": acc_A8,
            "H_crit_Q_peak": float(Qs[ipk_cH]), "A1_crit_Q_peak": float(Qs[ipk_cA]),
            "H_R_full_Q": sample_ratios(Qs, rH["W_nn_full"], rH["W_nn_eq_full"]),
            "A1_R_full_Q": sample_ratios(Qs, rA["W_nn_full"], rA["W_nn_eq_full"]),
            "A8_R_full_Q": sample_ratios(Qs, rA8["W_nn_full"], rA8["W_nn_eq_full"]),
            "H_R_mm_Q": sample_ratios(Qs, rH["W_mm_full"], rH["W_mm_eq_full"]),
            "A1_R_mm_Q": sample_ratios(Qs, rA["W_mm_full"], rA["W_mm_eq_full"]),
            "H_R_crit_peak_Q": sample_ratios(Qs, cH["W_nn_crit_pos"], cH["W_nn_crit_pos_peak_eq"]),
            "A1_R_crit_peak_Q": sample_ratios(Qs, cA["W_nn_crit_pos"], cA["W_nn_crit_pos_peak_eq"]),
            "spatial": {
                "r_fm": rs_fm[::2].tolist(),
                "r2_Wt_H": (rs_fm ** 2 * Wt_H)[::2].tolist(),
                "r2_Wt_Heq": (rs_fm ** 2 * Wt_Heq)[::2].tolist(),
                "r2_Wt_A1": (rs_fm ** 2 * Wt_A)[::2].tolist(),
                "min_r2_Wt_H": float(np.min(rs_fm ** 2 * Wt_H)),
                "r_min_H_fm": float(rs_fm[int(np.argmin(rs_fm ** 2 * Wt_H))]),
                "min_r2_Wt_A1": float(np.min(rs_fm ** 2 * Wt_A)),
                "min_r2_Wt_Heq": float(np.min(rs_fm ** 2 * Wt_Heq)),
                "int_d3x_Wt_H": int_H, "int_d3x_Wt_A1": int_A,
                "W_crit_pos_Q0_H": float(cH_ft["W_nn_crit_pos"][0]),
                "W_crit_pos_Q0_A1": float(cA_ft["W_nn_crit_pos"][0]),
            },
            "spatial_unequal_from_peak": W_un_r_snap,
            "spectra": {
                "Q": Qs[qmask].tolist(),
                "W_nn_full_H": rH["W_nn_full"][qmask].tolist(),
                "W_nn_full_A1": rA["W_nn_full"][qmask].tolist(),
                "W_nn_full_A8": rA8["W_nn_full"][qmask].tolist(),
                "W_nn_eq_full": rH["W_nn_eq_full"][qmask].tolist(),
                "W_nn_eq_nc": rH["W_nn_eq_nc"][qmask].tolist(),
                "W_nn_crit_pos_H": cH["W_nn_crit_pos"][qmask].tolist(),
                "W_nn_crit_pos_A1": cA["W_nn_crit_pos"][qmask].tolist(),
                "W_nn_crit_pos_A8": cA8["W_nn_crit_pos"][qmask].tolist(),
                "W_nn_crit_pos_eq": cH["W_nn_crit_pos_eq"][qmask].tolist(),
                "W_nn_crit_pos_peak_eq": cH["W_nn_crit_pos_peak_eq"][qmask].tolist(),
            },
            "unequal_time": un_data,
            "unequal_profile_from_peak": un_prof,
            "delta_Tf_scan": dTf_scan,
        }

    # -----------------------------------------------------------------------
    # 3. Transport & Orientation Sensitivity (CEP-C and CEP-B)
    # -----------------------------------------------------------------------
    print("\n--- [3] Transport & Orientation Sensitivity ---")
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
            cc = evolve_isolated_crit_mode(tr, Qs, tp, tau_f, orientation=ori, n_steps=400)
            ac = proton_acceptance_integrals(Qs, rr["W_nn_full"], rr["W_nn_eq_full"], rr["W_nn_eq_nc"], cc["W_nn_crit_pos"], cc["W_nn_crit_pos_eq"], tau_f, T_f, y_max=1.0)
            entry = {
                "label": lbl, "mode": tp.mode, "orientation": ori,
                "R_full_eq_y1": ac["R_full_eq"], "R_full_Q0": float(rr["W_nn_full"][0] / rr["W_nn_eq_full"][0]),
                "R_full_Q0.25": float(np.interp(0.25, Qs, rr["W_nn_full"]) / np.interp(0.25, Qs, rr["W_nn_eq_full"])),
                "R_full_Q0.5": float(np.interp(0.5, Qs, rr["W_nn_full"]) / np.interp(0.5, Qs, rr["W_nn_eq_full"])),
                "R_full_Q1.0": float(np.interp(1.0, Qs, rr["W_nn_full"]) / np.interp(1.0, Qs, rr["W_nn_eq_full"])),
                "crit_Q_peak": float(Qs[int(np.argmax(cc["W_nn_crit_pos"]))]),
                "crit_peak_ratio_Q0.25": float(np.interp(0.25, Qs, cc["W_nn_crit_pos"]) / max(np.interp(0.25, Qs, cc["W_nn_crit_pos_peak_eq"]), 1e-30)),
            }
            scan.append(entry)
            print(f"  {key} {lbl:16s}: R_full_eq={ac['R_full_eq']:.3f} (Q0={entry['R_full_Q0']:.3f}, Q.25={entry['R_full_Q0.25']:.3f}, Q.5={entry['R_full_Q0.5']:.3f}) | crit_pkQ={entry['crit_Q_peak']:.2f}")
        results["transport_scan"][key] = scan

    # -----------------------------------------------------------------------
    # 4. Chemical Freeze-Out Curve Scan (Model H vs Model A across mu_B!)
    # -----------------------------------------------------------------------
    print("\n--- [4] Chemical Freeze-Out Curve Scan (CEP-C & CEP-B) ---")
    results["freezeout_scan"] = {}
    for label, eos_name, ms, T_i_map, f_xi in [
        ("CEP_C_116_500", "C_w5_r1", [10.15, 10.6, 11.15, 11.8, 12.65, 14.0, 17.0], 160.0, 0.5),
        ("CEP_B_107_635", "B_w5_r1", [7.3, 7.5, 7.7, 7.9, 8.2, 8.6, 9.5, 10.5], 145.0, 0.5),
    ]:
        eos = qe.build_benchmark_eos(eos_name, f_xi=f_xi, lat_eos=lat)
        rows = []
        for m_val in ms:
            mu_g = eos.cfg.mp.mu_c if m_val < 12 else 450.0
            tr_m = None
            for Ti_c in [T_i_map, T_i_map - 10, T_i_map - 20, eos.Tc + 25, eos.Tc + 18, eos.Tc + 13, eos.Tc + 8]:
                try:
                    _ = eos.solve_mu_for_m(Ti_c, m_val, mu_guess=mu_g, mu_min=100.0, mu_max=1050.0)
                    tr_m = hm.build_bjorken_trajectory(eos, T_i=Ti_c, tau_i=1.0, m_target=m_val, mu_guess_i=mu_g, tau_max=30.0, stop_at_T=eos.Tc - 12.0)
                    break
                except Exception:
                    continue
            if tr_m is None:
                continue
            tf_c, Tf_c, muf_c = find_crossing_tau(tr_m, eos, delta_Tf=6.0)
            tf_0, Tf_0, muf_0 = find_crossing_tau(tr_m, eos, delta_Tf=0.0)
            tp_H = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
            tp_A = hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, xi0_fm=0.5)
            tp_A8 = hm.TransportParams(mode="A", Gamma0_fm_inv=8.0, xi0_fm=0.5)
            rH = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_H, tf_c, orientation="eta", n_steps=400)
            rA = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_A, tf_c, orientation="eta", n_steps=400)
            rA8 = hm.evolve_bjorken_spectrum_fast(tr_m, Qs, tp_A8, tf_c, orientation="eta", n_steps=400)
            cH = evolve_isolated_crit_mode(tr_m, Qs, tp_H, tf_c, orientation="eta", n_steps=400)
            cA = evolve_isolated_crit_mode(tr_m, Qs, tp_A, tf_c, orientation="eta", n_steps=400)
            acH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], cH["W_nn_crit_pos"], cH["W_nn_crit_pos_eq"], tf_c, Tf_c, y_max=1.0)
            acA = proton_acceptance_integrals(Qs, rA["W_nn_full"], rA["W_nn_eq_full"], rA["W_nn_eq_nc"], cA["W_nn_crit_pos"], cA["W_nn_crit_pos_eq"], tf_c, Tf_c, y_max=1.0)
            acA8 = proton_acceptance_integrals(Qs, rA8["W_nn_full"], rA8["W_nn_eq_full"], rA8["W_nn_eq_nc"], cA["W_nn_crit_pos"], cA["W_nn_crit_pos_eq"], tf_c, Tf_c, y_max=1.0)
            xi_f = float(hm._interp_state_fm(tr_m, tf_c)["xi"])
            tau_A1_f = (xi_f / 0.5) ** 2
            row = {
                "m": float(m_val), "tau_f": tf_c, "T_f": Tf_c, "mu_f": muf_c,
                "T_andronic_at_muf": andronic_freezeout_T(muf_c),
                "xi_max_fm": float(tr_m["xi_max_fm"]), "xi_f_fm": xi_f, "tau_A1_at_fo_fm": tau_A1_f,
                "H_R_full_eq": acH["R_full_eq"], "A1_R_full_eq": acA["R_full_eq"], "A8_R_full_eq": acA8["R_full_eq"],
                "H_R_full_Q0": float(rH["W_nn_full"][0] / rH["W_nn_eq_full"][0]),
                "A1_R_full_Q0": float(rA["W_nn_full"][0] / rA["W_nn_eq_full"][0]),
                "A8_R_full_Q0": float(rA8["W_nn_full"][0] / rA8["W_nn_eq_full"][0]),
                "H_crit_peak_Q0.25": float(np.interp(0.25, Qs, cH["W_nn_crit_pos"]) / max(np.interp(0.25, Qs, cH["W_nn_crit_pos_peak_eq"]), 1e-30)),
                "A1_crit_peak_Q0.25": float(np.interp(0.25, Qs, cA["W_nn_crit_pos"]) / max(np.interp(0.25, Qs, cA["W_nn_crit_pos_peak_eq"]), 1e-30)),
                "R_eq_nc": acH["R_eq_nc"],
            }
            rows.append(row)
            print(f"  {label} m={m_val:5.2f} -> muf={muf_c:5.1f} Tf={Tf_c:5.1f} ximax={row['xi_max_fm']:5.2f} tauA1={tau_A1_f:4.2f} | R_full_eq H={row['H_R_full_eq']:.3f} A1={row['A1_R_full_eq']:.3f} A8={row['A8_R_full_eq']:.3f} | Q0 H={row['H_R_full_Q0']:.3f} A1={row['A1_R_full_Q0']:.3f}")
        results["freezeout_scan"][label] = rows

    # -----------------------------------------------------------------------
    # 5. Mapping Sensitivity Scan on CEP-C (w, rho, alpha2, f_xi, xi_cap)
    # -----------------------------------------------------------------------
    print("\n--- [5] Mapping Sensitivity (w, rho, alpha2, f_xi, xi_cap) on CEP-C ---")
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
        tp_H = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
        tp_A = hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, xi0_fm=0.5)
        rH = hm.evolve_bjorken_spectrum_fast(tr_s, Qs, tp_H, tf, orientation="eta", n_steps=400)
        rA = hm.evolve_bjorken_spectrum_fast(tr_s, Qs, tp_A, tf, orientation="eta", n_steps=400)
        cH = evolve_isolated_crit_mode(tr_s, Qs, tp_H, tf, orientation="eta", n_steps=400)
        acH = proton_acceptance_integrals(Qs, rH["W_nn_full"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], cH["W_nn_crit_pos"], cH["W_nn_crit_pos_eq"], tf, Tf, y_max=1.0)
        acA = proton_acceptance_integrals(Qs, rA["W_nn_full"], rA["W_nn_eq_full"], rA["W_nn_eq_nc"], cH["W_nn_crit_pos"], cH["W_nn_crit_pos_eq"], tf, Tf, y_max=1.0)
        mrow = {
            "name": ename, "f_xi": f_xi, "xi_cap": xi_cap, "stable": tr_s["all_stable"],
            "tau_f": tf, "T_f": Tf, "mu_f": mf, "xi_max_fm": float(tr_s["xi_max_fm"]),
            "H_R_full_eq": acH["R_full_eq"], "A1_R_full_eq": acA["R_full_eq"],
            "H_R_full_Q0": float(rH["W_nn_full"][0] / rH["W_nn_eq_full"][0]),
            "H_crit_Q_peak": float(Qs[int(np.argmax(cH["W_nn_crit_pos"]))]),
            "H_crit_peak_Q0.25": float(np.interp(0.25, Qs, cH["W_nn_crit_pos"]) / max(np.interp(0.25, Qs, cH["W_nn_crit_pos_peak_eq"]), 1e-30)),
        }
        map_rows.append(mrow)
        print(f"  {ename:14s} fxi={f_xi:.2f} cap={xi_cap:5.1f}: ximax={mrow['xi_max_fm']:5.2f} H_Rfull={mrow['H_R_full_eq']:.3f} A1_Rfull={mrow['A1_R_full_eq']:.3f} H_Q0={mrow['H_R_full_Q0']:.3f} pkQ={mrow['H_crit_Q_peak']:.2f}")
    results["mapping_scan_CEP_C"] = map_rows

    # -----------------------------------------------------------------------
    # 6. 1+1D Radial-Flow Background (CEP-C central Au+Au Woods-Saxon)
    # -----------------------------------------------------------------------
    print("\n--- [6] 1+1D Radial-Flow Background (CEP-C) ---")
    eos_rad = eos_map["CEP_C_116_500"]
    rh = hm.RadialHydro1p1D(eos_rad, r_max=16.0, Nr=200)
    hydro = rh.solve(tau_i=1.0, tau_f_max=16.0, T_center_i=160.0, m_target=11.15, mu_guess_i=510.0,
                     R_WS=6.38, a_WS=0.535, T_bg=82.0, T_min=80.0, dtau=0.02, save_every=5)
    print(f"  1+1D radial hydro global baryon check: floor_hits={hydro['floor_hits']}, N_B_rel_drift={hydro['N_B_rel_drift']:.4e}")
    tp_H = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
    tp_A = hm.TransportParams(mode="A", Gamma0_fm_inv=1.0, xi0_fm=0.5)
    Qs_rad = np.linspace(0.0, 6.0, 121)

    results["radial_flow_global"] = {"floor_hits": hydro["floor_hits"], "N_B_rel_drift": hydro["N_B_rel_drift"],
                                     "N_B_tau_i": float(hydro["N_B"][0]), "N_B_tau_f": float(hydro["N_B"][-1]),
                                     "tail_T_join": float(hydro["tab"]["tail_T_join"])}
    rad_results = {}
    for r_i in [0.0, 2.0, 4.0, 5.5]:
        stream = hm.extract_radial_streamline(hydro, r_i=r_i, eos=eos_rad, T_stop=85.0)
        tr_tmp = {"tau": stream["tau"], "T": stream["T"], "mu": stream["mu"]}
        tf_s, Tf_s, muf_s = find_crossing_tau(tr_tmp, eos_rad, delta_Tf=6.0)
        rfH = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_H, tau_end=tf_s, n_steps=300)
        rfA = hm.evolve_streamline_spectrum_fast(stream, Qs_rad, tp_A, tau_end=tf_s, n_steps=300)
        # W_eq_full = W_nn_eq_crit + W_nn_eq_nc
        Weq_f = rfH["W_nn_eq_crit"] + rfH["W_nn_eq_nc"]
        acH = proton_acceptance_integrals(Qs_rad, rfH["W_nn_full"], Weq_f, rfH["W_nn_eq_nc"], np.maximum(rfH["W_nn_crit"], 0.0), np.maximum(rfH["W_nn_eq_crit"], 0.0), tf_s, Tf_s, y_max=1.0)
        acA = proton_acceptance_integrals(Qs_rad, rfA["W_nn_full"], Weq_f, rfA["W_nn_eq_nc"], np.maximum(rfA["W_nn_crit"], 0.0), np.maximum(rfA["W_nn_eq_crit"], 0.0), tf_s, Tf_s, y_max=1.0)
        max_vr = float(np.max(stream["vr"][stream["tau"] <= tf_s]))
        r_f_fo = float(np.interp(tf_s, stream["tau"], stream["r"]))
        print(f"  r_i={r_i:.1f} -> r_f={r_f_fo:.2f} fm, tauf={tf_s:.2f} fm, Tf={Tf_s:.1f}, max_vr={max_vr:.3f}, ximax={stream['xi_max_fm']:.2f} | R_full_eq H={acH['R_full_eq']:.3f} A1={acA['R_full_eq']:.3f} | Q0 H={rfH['W_nn_full'][0]/Weq_f[0]:.3f} A1={rfA['W_nn_full'][0]/Weq_f[0]:.3f}")
        rad_results[f"ri_{r_i:.1f}"] = {
            "r_i": r_i, "r_f": r_f_fo, "tau_f": tf_s, "T_f": Tf_s, "mu_f": muf_s,
            "max_vr": max_vr, "xi_max_fm": stream["xi_max_fm"],
            "H_acc_y1": acH, "A1_acc_y1": acA,
            "H_R_full_Q": sample_ratios(Qs_rad, rfH["W_nn_full"], Weq_f, (0.0, 0.25, 0.5, 1.0, 2.0)),
            "A1_R_full_Q": sample_ratios(Qs_rad, rfA["W_nn_full"], Weq_f, (0.0, 0.25, 0.5, 1.0, 2.0)),
        }
    results["radial_flow_CEP_C"] = rad_results

    # -----------------------------------------------------------------------
    # 7. Convergence Tables (one size beyond what we rely on!)
    # -----------------------------------------------------------------------
    print("\n--- [7] Convergence Tables ---")
    tr_c = trajs["CEP_C_116_500"]
    tf_c, Tf_c, _ = fo_info["CEP_C_116_500"]["dT6"]
    tp_H = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)

    conv_t = []
    for ns in [200, 400, 800, 1600]:
        rr = hm.evolve_bjorken_spectrum_fast(tr_c, Qs, tp_H, tf_c, orientation="eta", n_steps=ns)
        cc = evolve_isolated_crit_mode(tr_c, Qs, tp_H, tf_c, orientation="eta", n_steps=ns)
        ac = proton_acceptance_integrals(Qs, rr["W_nn_full"], rr["W_nn_eq_full"], rr["W_nn_eq_nc"], cc["W_nn_crit_pos"], cc["W_nn_crit_pos_eq"], tf_c, Tf_c, y_max=1.0)
        conv_t.append({"n_steps": ns, "dtau_fm": float((tf_c - tr_c["tau"][0]) / ns),
                       "R_full_eq_y1": ac["R_full_eq"], "W_full_Q0.5": float(np.interp(0.5, Qs, rr["W_nn_full"])),
                       "W_crit_pos_Q0.25": float(np.interp(0.25, Qs, cc["W_nn_crit_pos"]))})
        print(f"  Time conv n={ns:4d} (dtau={conv_t[-1]['dtau_fm']:.4f}): R_full_eq={ac['R_full_eq']:.7f}, W_full(0.5)={conv_t[-1]['W_full_Q0.5']:.7e}, W_c(0.25)={conv_t[-1]['W_crit_pos_Q0.25']:.7e}")

    conv_q = []
    for (nQ, Qmax) in [(81, 4.0), (161, 6.0), (321, 8.0), (641, 12.0)]:
        Qg = np.linspace(0.0, Qmax, nQ)
        rr = hm.evolve_bjorken_spectrum_fast(tr_c, Qg, tp_H, tf_c, orientation="eta", n_steps=800)
        cc = evolve_isolated_crit_mode(tr_c, Qg, tp_H, tf_c, orientation="eta", n_steps=800)
        ac = proton_acceptance_integrals(Qg, rr["W_nn_full"], rr["W_nn_eq_full"], rr["W_nn_eq_nc"], cc["W_nn_crit_pos"], cc["W_nn_crit_pos_eq"], tf_c, Tf_c, y_max=1.0)
        Wt = smooth_hann_ift_3d(Qg, cc["W_nn_crit_pos"], np.array([1.0, 3.0, 6.0]))
        conv_q.append({"N_Q": nQ, "Q_max": Qmax, "dQ": float(Qmax / (nQ - 1)),
                       "R_full_eq_y1": ac["R_full_eq"], "Wt_r1": float(Wt[0]), "Wt_r3": float(Wt[1]), "Wt_r6": float(Wt[2])})
        print(f"  Q conv N_Q={nQ:3d} Qmax={Qmax:4.1f}: R_full_eq={ac['R_full_eq']:.7f}, Wt(3fm)={Wt[1]:.6e}")

    conv_r = []
    for (Nr, dt_r) in [(100, 0.04), (200, 0.02), (400, 0.01)]:
        rh_c = hm.RadialHydro1p1D(eos_rad, r_max=16.0, Nr=Nr)
        hyd_c = rh_c.solve(tau_i=1.0, tau_f_max=16.0, T_center_i=160.0, m_target=11.15, mu_guess_i=510.0,
                           R_WS=6.38, a_WS=0.535, T_bg=82.0, T_min=80.0, dtau=dt_r, save_every=max(1, int(round(0.1 / dt_r))))
        st_c = hm.extract_radial_streamline(hyd_c, r_i=2.0, eos=eos_rad, T_stop=85.0)
        # Also print radial convergence with exact freeze-out crossing
        tfs, Tfs, _ = find_crossing_tau({"tau": st_c["tau"], "T": st_c["T"], "mu": st_c["mu"]}, eos_rad, delta_Tf=6.0)
        rm = hm.evolve_streamline_spectrum_fast(st_c, np.array([0.0, 0.5, 1.0]), tp_H, tau_end=tfs, n_steps=300)
        conv_r.append({"Nr": Nr, "dtau": dt_r, "tau_f_ri2": tfs, "r_f_ri2": float(np.interp(tfs, st_c["tau"], st_c["r"])),
                       "max_vr": float(np.max(st_c["vr"][st_c["tau"] <= tfs])), "W_nn_Q0.5": float(rm["W_nn_full"][1])})
        print(f"  Radial conv Nr={Nr:3d} dt={dt_r:.2f}: tauf={tfs:.4f}, rf={conv_r[-1]['r_f_ri2']:.4f}, W(0.5)={conv_r[-1]['W_nn_Q0.5']:.6e}")

    results["convergence"] = {"time": conv_t, "Q_grid": conv_q, "radial": conv_r}
    results["meta"]["wall_time_s"] = round(time.time() - t0_wall, 2)

    out_path = os.path.join(_HERE, "results_pc008508.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {results['meta']['wall_time_s']} s -> {out_path}")


if __name__ == "__main__":
    main()
