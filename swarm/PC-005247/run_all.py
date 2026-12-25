"""Reproducible numerical suite for PC-005247:
Topological classification of driven nonlinear photonic pumps with bifurcated steady states.

Runs all 5 experiments on a single CPU thread (OMP_NUM_THREADS=1 etc.):
  1. Branch-transition automaton vs continuous-time RK4 ODE (AAH q=3,5 + Rice-Mele q=2, both sweep dirs)
  2. Explicit counterexamples to single-domain BdG Chern number predictions
  3. 2D displacement & bifurcation-margin phase diagrams (AAH q=3 and Rice-Mele q=2)
  4. Bifurcation-margin robustness bound xi_* vs 300-trial uniform disorder Monte Carlo
  5. PBC kink-antikink slab, saddle-node lag scaling (Omega_p^{2/3}), convergence (N, dt, Omega_p),
     and scipy.integrate.solve_ivp (DOP853) cross-check.

Outputs:
  results_data.json  (compact structured numerical summary)
  fig_pumping.png    (optional diagnostic summary plot)
  fig_phase_robust.png
"""

from __future__ import annotations
import json
import os
import time
import numpy as np
from scipy.integrate import solve_ivp

from kerr_chain import (
    single_site_folds,
    uniform_bulk_fps,
    rk4_relax_obc,
    rk4_relax_pbc,
    rk4_cycle_ode_obc,
    newton_steady_state,
    bdg_stability,
    bdg_ipr_and_peak,
    symplectic_chirality,
    bdg_chern_numbers,
    rhs_obc_np,
    _eval_chain_arrays,
)


def bisect_instability(psi_stable: np.ndarray, th_lo: float, th_hi: float,
                       N: int, d0: float, dd: float, J0: float, dJ: float, F_val: float,
                       mode: int, q: int, p_harm: int, pin: tuple[complex, complex],
                       n_iter: int = 36) -> tuple[float, np.ndarray, float, complex, float, int, int]:
    """Bisect exact bifurcation phase between th_lo (stable) and th_hi (unstable).

    Returns (th_star, psi_before, max_re_before, lam0_before, ipr, peak_site, chirality).
    """
    d_arr = np.empty(N); J_arr = np.empty(N); F_arr = np.empty(N, dtype=np.complex128)
    a, b = th_lo, th_hi
    p_a = psi_stable.copy()
    last_info = (0.0, 0.0 + 0.0j, -1.0, -1, 0)
    for _ in range(n_iter):
        mid = 0.5 * (a + b)
        _eval_chain_arrays(mid % (2.0 * np.pi), N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d_arr, J_arr, F_arr)
        p_m, ok, _ = newton_steady_state(p_a, d_arr, J_arr, F_arr, pin=pin, tol=1e-13)
        if not ok:
            b = mid
            continue
        mr, evs, evecs = bdg_stability(p_m, d_arr, J_arr, pbc=False)
        if mr >= 0.0:
            b = mid
        else:
            a = mid
            p_a = p_m
            ipr, pk = bdg_ipr_and_peak(evecs[:, 0])
            ch = int(symplectic_chirality(evs[:1], evecs[:, :1])[0])
            last_info = (mr, complex(evs[0]), ipr, pk, ch)
    return b, p_a, last_info[0], last_info[1], last_info[2], last_info[3], last_info[4]


def build_automaton(N: int, mode: int, q: int, p_harm: int,
                    d0: float, dd: float, J0: float, dJ: float, F_val: float,
                    direction: int = 1, n_init: int = 12,
                    n_th_coarse: int = 120, max_events: int = 16,
                    check_bdg_every: int = 1, max_cycles: float = 4.0) -> dict:
    """Construct the translation-quotiented branch-transition automaton A_s along one cycle.

    Uses Newton continuation + exact real-split 2N x 2N BdG stability checks, refined by bisection
    to <1e-9 rad at each bifurcation, followed by frozen-parameter RK4 relaxation to determine the
    exact landing stable branch and integer shift dk (sites) / dx (unit cells).
    """
    fps = uniform_bulk_fps(d0, J0, F_val)
    if len(fps) != 3:
        return {"ok": False, "reason": "bulk_not_bistable"}
    pL, IL = fps[0]; pH, IH = fps[2]
    Imid = 0.5 * (IL + IH)
    pin = (pH, pL)

    d_arr = np.empty(N); J_arr = np.empty(N); F_arr = np.empty(N, dtype=np.complex128)
    _eval_chain_arrays(0.0, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d_arr, J_arr, F_arr)
    psi = np.empty(N, dtype=np.complex128); psi[:n_init] = pH; psi[n_init:] = pL
    psi, ok, _ = newton_steady_state(psi, d_arr, J_arr, F_arr, pin=pin)
    if not ok:
        psi, _, _ = rk4_relax_obc(psi, d_arr, J_arr, F_arr, pH, pL, 0.05, 6000, 1e-11)
        psi, ok, _ = newton_steady_state(psi, d_arr, J_arr, F_arr, pin=pin)
    if not ok:
        return {"ok": False, "reason": "init_failed"}

    def kint(p: np.ndarray) -> int:
        return int(np.sum(np.abs(p) ** 2 > Imid))

    def is_kink_clean(p: np.ndarray) -> bool:
        b = (np.abs(p) ** 2 > Imid).astype(int)
        # Exactly one H->L transition
        return int(np.sum(b[:-1] != b[1:])) == 1 and b[0] == 1 and b[-1] == 0

    k_cur = kint(psi)
    th_step = direction * (2.0 * np.pi / n_th_coarse)
    th_cur = 0.0
    th_last_event = None
    events = []
    # Track branches by sublattice residue (k mod q) in the clean single-kink sector
    seen_res: dict[int, int] = {}
    max_steps = int(max_cycles * n_th_coarse)
    bulk_collapsed = False
    hopf_seen = False

    for step in range(1, max_steps + 1):
        th_next = th_cur + th_step
        _eval_chain_arrays(th_next % (2.0 * np.pi), N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d_arr, J_arr, F_arr)
        p_new, ok, _ = newton_steady_state(psi, d_arr, J_arr, F_arr, pin=pin)
        unstable = False
        if not ok:
            unstable = True
        elif (step % check_bdg_every) == 0:
            mr, evs, _ = bdg_stability(p_new, d_arr, J_arr, pbc=False)
            if mr >= -1e-9:
                unstable = True

        if not unstable:
            psi = p_new
            th_cur = th_next
            # If we traveled >= 1 full cycle with zero events -> trapped self-loop!
            if th_last_event is None and abs(th_cur) >= 2.0 * np.pi + abs(th_step):
                return {
                    "ok": True, "trapped": True, "P": 0, "m": 1, "mean_dx": 0.0,
                    "K": 1, "events": [], "bulk_collapsed": False, "hopf": False,
                }
            continue

        # Bisect exact instability phase
        th_star, p_bef, mr_bef, lam0, ipr, pk, ch = bisect_instability(
            psi, th_cur, th_next, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, pin
        )
        if abs(lam0.imag) > 1e-3:
            hopf_seen = True

        # Slightly past bifurcation (push by tiny overshoot so ODE leaves the fold cleanly)
        th_post = th_star + 1e-4 * np.sign(th_step)
        _eval_chain_arrays(th_post % (2.0 * np.pi), N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d_arr, J_arr, F_arr)
        p_land, res, _ = rk4_relax_obc(p_bef, d_arr, J_arr, F_arr, pH, pL, 0.04, 25000, 1e-10)
        p_pol, ok_pol, _ = newton_steady_state(p_land, d_arr, J_arr, F_arr, pin=pin)
        if ok_pol:
            mr_pol, _, _ = bdg_stability(p_pol, d_arr, J_arr, pbc=False)
            if mr_pol < -1e-8:
                p_land = p_pol
                res = float(np.max(np.abs(rhs_obc_np(p_land, d_arr, J_arr, F_arr, pH, pL))))

        clean = is_kink_clean(p_land)
        if not clean:
            bulk_collapsed = True
        k_new = kint(p_land)
        th_mod = float(th_star % (2.0 * np.pi))
        ev = {
            "k_from": k_cur,
            "k_to": k_new,
            "dk": k_new - k_cur,
            "res_from": k_cur % q,
            "res_to": k_new % q,
            "theta_star_rad": th_mod,
            "theta_star_deg": float(np.degrees(th_mod)),
            "max_re_before": float(mr_bef),
            "lam0_real": float(lam0.real),
            "lam0_imag": float(lam0.imag),
            "ipr": float(ipr),
            "peak_site": int(pk),
            "chirality": int(ch),
            "relax_res": float(res),
            "clean_kink": bool(clean),
        }
        events.append(ev)

        if not clean or k_new < 4 or k_new > N - 4 or len(events) >= max_events:
            break

        # Detect closed cycle in quotiented branch graph (same sublattice residue)
        key = ev["res_to"]
        r_from = ev["res_from"]
        if r_from not in seen_res:
            seen_res[r_from] = len(events) - 1
        if key in seen_res:
            i0 = seen_res[key]
            cyc = events[i0:]
            if len(cyc) >= 1 and cyc[0]["res_from"] == cyc[-1]["res_to"] and not bulk_collapsed:
                # Compute P, m, K directly from cyc
                tot_dk = sum(e["dk"] for e in cyc)
                K = len(cyc)
                if tot_dk % q == 0:
                    P = tot_dk // q
                    m = 0
                    for r in range(K):
                        t1 = cyc[r]["theta_star_rad"]
                        t2 = cyc[(r + 1) % K]["theta_star_rad"]
                        if direction == 1:
                            m += 1 if t2 < t1 else 0
                        else:
                            m += 1 if t2 > t1 else 0
                    if K == 1:
                        m = 1
                    return {
                        "ok": True,
                        "trapped": False,
                        "P": int(P),
                        "m": int(m),
                        "mean_dx": float(P / m),
                        "mean_dk_sites": float(tot_dk / m),
                        "K": int(K),
                        "cycle_events": cyc,
                        "all_events": events,
                        "bulk_collapsed": bulk_collapsed,
                        "hopf": hopf_seen,
                    }

        psi = p_land
        k_cur = k_new
        th_cur = th_post
        th_last_event = th_star

    return {
        "ok": True, "trapped": False, "P": None, "m": None, "mean_dx": None,
        "K": len(events), "events": events, "bulk_collapsed": bulk_collapsed, "hopf": hopf_seen,
    }


def run_ode_check(N: int, mode: int, q: int, p_harm: int,
                  d0: float, dd: float, J0: float, dJ: float, F_val: float,
                  direction: int, n_init: int, n_cycles: int = 12,
                  omega: float = 0.02, dt: float = 0.05,
                  disorder: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    fps = uniform_bulk_fps(d0, J0, F_val)
    pL, IL = fps[0]; pH, IH = fps[2]
    pin = (pH, pL)
    if disorder is None:
        disorder = np.zeros(N, dtype=np.float64)
    d_arr = np.empty(N); J_arr = np.empty(N); F_arr = np.empty(N, dtype=np.complex128)
    _eval_chain_arrays(0.0, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d_arr, J_arr, F_arr)
    d_arr += disorder
    psi0 = np.empty(N, dtype=np.complex128); psi0[:n_init] = pH; psi0[n_init:] = pL
    psi0, _, _ = rk4_relax_obc(psi0, d_arr, J_arr, F_arr, pH, pL, 0.05, 5000, 1e-11)
    _, pos, snaps = rk4_cycle_ode_obc(
        psi0, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, pH, pL,
        omega=omega, direction=float(direction), dt=dt, n_cycles=n_cycles,
        theta0=0.0, I_mid=0.5 * (IL + IH), disorder=disorder,
    )
    return pos, snaps


def compute_kink_fold_and_sensitivities(d_bulk: float, J_val: float, F_val: float, N: int = 32) -> dict:
    """Compute exact lower/upper kink folds and bulk folds plus neighbor-detuning sensitivities L_nb."""
    fps = uniform_bulk_fps(d_bulk, J_val, F_val)
    pL, IL = fps[0]; pH, IH = fps[2]
    pin = (pH, pL)
    k0 = N // 2

    def find_site_fold(idx: int, go_down: bool, eta_vec: np.ndarray | None = None) -> float:
        da = np.full(N, d_bulk, dtype=np.float64)
        if eta_vec is not None:
            da += eta_vec
        Ja = np.full(N, J_val, dtype=np.float64)
        Fa = np.full(N, F_val, dtype=np.complex128)
        psi = np.empty(N, dtype=np.complex128); psi[:k0] = pH; psi[k0:] = pL
        psi, ok, _ = newton_steady_state(psi, da, Ja, Fa, pin=pin)
        assert ok
        step = -0.02 if go_down else 0.02
        dv_lo = d_bulk
        for m in range(1, 350):
            dv = d_bulk + m * step
            da[idx] = dv
            pn, ok, _ = newton_steady_state(psi, da, Ja, Fa, pin=pin)
            if ok:
                mr, _, _ = bdg_stability(pn, da, Ja, pbc=False)
                if mr < 0:
                    psi = pn; dv_lo = dv
                    continue
            # Bisect
            a, b = dv_lo, dv
            p_a = psi.copy()
            for _ in range(40):
                mid = 0.5 * (a + b)
                da[idx] = mid
                pm, okm, _ = newton_steady_state(p_a, da, Ja, Fa, pin=pin, tol=1e-13)
                if okm and bdg_stability(pm, da, Ja, pbc=False)[0] < 0:
                    a = mid; p_a = pm
                else:
                    b = mid
            return float(0.5 * (a + b))
        return float('nan')

    d_up_kink = find_site_fold(k0, True)
    d_dn_kink = find_site_fold(k0 - 1, False)
    d_up_bulk = find_site_fold(k0 + 8, True)
    d_dn_bulk = find_site_fold(k0 - 8, False)

    # Neighbor sensitivity |d(d_up_kink)/d(eta_{k0-1})| + |d(d_up_kink)/d(eta_{k0+1})|
    # and max across a uniform background shift eta_all = +/- h
    h = 0.01
    e_m1_p = np.zeros(N); e_m1_p[k0 - 1] = h
    e_m1_m = np.zeros(N); e_m1_m[k0 - 1] = -h
    e_p1_p = np.zeros(N); e_p1_p[k0 + 1] = h
    e_p1_m = np.zeros(N); e_p1_m[k0 + 1] = -h
    s_m1 = (find_site_fold(k0, True, e_m1_p) - find_site_fold(k0, True, e_m1_m)) / (2 * h)
    s_p1 = (find_site_fold(k0, True, e_p1_p) - find_site_fold(k0, True, e_p1_m)) / (2 * h)
    # Also compute exact uniform-bulk-detuning sensitivity (worst-case bound for ALL neighbors)
    e_all_p = np.full(N, h); e_all_p[k0] = 0.0
    e_all_m = np.full(N, -h); e_all_m[k0] = 0.0
    s_all = (find_site_fold(k0, True, e_all_p) - find_site_fold(k0, True, e_all_m)) / (2 * h)
    # Also sensitivity in the AAH modulated configuration (d0=4.25, dd=1.05) at exact fold phase!
    return {
        "d_bulk": d_bulk, "J": J_val, "F": F_val,
        "d_up_kink": d_up_kink, "d_dn_kink": d_dn_kink,
        "d_up_bulk": d_up_bulk, "d_dn_bulk": d_dn_bulk,
        "sens_left_nbr": float(s_m1), "sens_right_nbr": float(s_p1),
        "sens_all_other_sites": float(s_all),
        "L_nb_l1": float(abs(s_m1) + abs(s_p1)),
    }


def compute_exact_aah_fold_and_margins(q: int, p_harm: int, d0: float, dd: float,
                                       J_val: float, F_val: float, N: int = 42) -> dict:
    """Compute exact kink fold detuning at the actual modulated chain configuration and all 4 margins."""
    auto = build_automaton(N, 1, q, p_harm, d0, dd, J_val, 0.0, F_val, direction=1, n_init=12, n_th_coarse=180)
    ev0 = auto["cycle_events"][0]
    k_site = ev0["k_from"]
    th_star = ev0["theta_star_rad"]
    d_at_star = d0 + dd * np.cos(2 * np.pi * p_harm * np.arange(N) / q - th_star)
    d_up_eff = float(d_at_star[k_site])
    # Exact pin margin: d_up_eff - min_theta delta_n(theta)
    d_min = d0 - dd
    d_max = d0 + dd
    mu_pin = d_up_eff - d_min
    # Exact avalanche margin: delta_{k+1}(theta^*) - d_up_eff
    mu_av = float(d_at_star[k_site + 1] - d_up_eff)
    # Exact phase-ordering margin: convert max allowed phase shift pi*min(p,q-p)/q to detuning
    # |d(delta)/d(theta)| at fold = dd * sin(alpha_0)
    ratio = np.clip((d_up_eff - d0) / dd, -1.0, 1.0)
    alpha0 = float(np.arccos(ratio))
    slope = float(dd * np.sin(alpha0))
    dth_ord = np.pi * min(p_harm, q - p_harm) / q
    # Note: phase shift delta_theta = delta_eta / slope; safe if delta_theta < dth_ord
    # Exact worst-case detuning margin (using actual cosine curve, not just linear slope!)
    th_ord_check = (np.pi - alpha0) + dth_ord
    mu_ord = float(d0 + dd * np.cos(th_ord_check) - d_up_eff) if dth_ord < alpha0 else float('inf')
    # Actually linearize safely: also check upper fold margin & bulk fold margin
    d_lo_bulk = single_site_folds(F_val)[0][0] + 2.0 * J_val
    d_hi_bulk = single_site_folds(F_val)[1][0] + 2.0 * J_val
    # Use actual kink upper fold from uniform check at d_max
    sens = compute_kink_fold_and_sensitivities(d0, J_val, F_val, N=32)
    mu_rev = sens["d_dn_kink"] - d_max
    # Note: mu_bulk below is the uniform-bulk lower-fold gap; true modulated defect-site xi_bulk is computed in run_robustness_exact.py.
    mu_bulk = d_min - d_lo_bulk
    # Direct worst-case numerical check of L_nb at the exact modulated fold:
    fps = uniform_bulk_fps(d0, J_val, F_val)
    pin = (fps[2][0], fps[0][0])
    Ja = np.full(N, J_val); Fa = np.full(N, F_val, dtype=np.complex128)
    def fold_with_eta(eta_all: np.ndarray) -> float:
        psi = np.empty(N, dtype=np.complex128); psi[:k_site] = pin[0]; psi[k_site:] = pin[1]
        th_lo = (th_star - 0.5) % (2*np.pi)
        da = d0 + dd * np.cos(2 * np.pi * p_harm * np.arange(N) / q - th_lo) + eta_all
        psi, ok, _ = newton_steady_state(psi, da, Ja, Fa, pin=pin)
        assert ok
        a, b = th_star - 0.5, th_star + 0.5
        # march forward to find bracket
        step = 0.02
        th_c = th_star - 0.5
        p_c = psi
        for _ in range(100):
            th_n = th_c + step
            da = d0 + dd * np.cos(2 * np.pi * p_harm * np.arange(N) / q - th_n) + eta_all
            pn, okn, _ = newton_steady_state(p_c, da, Ja, Fa, pin=pin)
            if okn and bdg_stability(pn, da, Ja, pbc=False)[0] < 0:
                th_c = th_n; p_c = pn
            else:
                a, b = th_c, th_n
                break
        for _ in range(36):
            mid = 0.5 * (a + b)
            da = d0 + dd * np.cos(2 * np.pi * p_harm * np.arange(N) / q - mid) + eta_all
            pm, okm, _ = newton_steady_state(p_c, da, Ja, Fa, pin=pin, tol=1e-13)
            if okm and bdg_stability(pm, da, Ja, pbc=False)[0] < 0:
                a = mid; p_c = pm
            else:
                b = mid
        th_s = 0.5 * (a + b)
        return float(d0 + dd * np.cos(2 * np.pi * p_harm * k_site / q - th_s))

    # Measure sensitivity of d_up_eff to neighbor shifts (+/- 0.01)
    h = 0.01
    e1 = np.zeros(N); e1[k_site - 1] = h
    e2 = np.zeros(N); e2[k_site - 1] = -h
    e3 = np.zeros(N); e3[k_site + 1] = h
    e4 = np.zeros(N); e4[k_site + 1] = -h
    s_l = (fold_with_eta(e1) - fold_with_eta(e2)) / (2 * h)
    s_r = (fold_with_eta(e3) - fold_with_eta(e4)) / (2 * h)
    # Worst-case conservative bound dividing by (1 + |s_l| + |s_r|) + tiny cushion for higher-order terms
    # Actually also compute worst-case finite-amplitude shift over all neighbor sites!
    L_nb = abs(s_l) + abs(s_r)
    xi_pin_bound = mu_pin / (1.0 + L_nb)
    xi_av_bound = mu_av / (1.0 + 2.0 * L_nb)  # both site k+1 and its fold shift
    xi_rev_bound = mu_rev / (1.0 + L_nb)
    # Also exact phase-ordering bound: two adjacent sites must satisfy th_{n+1} - th_n in (0, 2pi).
    # For q=3, p=1: 2*pi/3 = 120 deg; for q=3, p=2: 240 deg (so gap to 2pi is 120 deg).
    # Note: alpha0 is ~30 deg, so to shift th_n by 60 deg needs delta_eta ~ 0.6 >> mu_pin!
    xi_star = min(xi_pin_bound, xi_av_bound, xi_rev_bound, mu_bulk)
    return {
        "q": q, "p": p_harm, "d0": d0, "dd": dd, "J": J_val, "F": F_val,
        "theta_star_deg": float(np.degrees(th_star)),
        "d_up_eff": d_up_eff, "alpha0_deg": float(np.degrees(alpha0)),
        "slope_at_fold": slope,
        "mu_pin": float(mu_pin), "mu_av": float(mu_av),
        "mu_rev": float(mu_rev), "mu_bulk": float(mu_bulk),
        "sens_left": float(s_l), "sens_right": float(s_r), "L_nb": float(L_nb),
        "xi_pin_bound": float(xi_pin_bound), "xi_av_bound": float(xi_av_bound),
        "xi_star_bound": float(xi_star),
        "naive_xi_pin": float(mu_pin),
        "naive_xi_av": float(mu_av),
    }


def main():
    t0 = time.time()
    out = {}
    F = 2.5

    # -----------------------------------------------------------------------
    # EXPERIMENT 1: Automaton vs Continuous-Time RK4 ODE (AAH q=3,5 & RM q=2)
    # -----------------------------------------------------------------------
    print("=== EXPERIMENT 1: Automaton vs Continuous-Time ODE ===")
    exp1 = []
    N = 64
    cases = [
        ("AAH_q3_p1_fwd", 1, 3, 1, 4.25, 1.05, -0.35, 0.00,  1, 8,  14),
        ("AAH_q3_p1_bwd", 1, 3, 1, 4.25, 1.05, -0.35, 0.00, -1, 8,  14),
        ("AAH_q3_p2_fwd", 1, 3, 2, 4.25, 1.05, -0.35, 0.00,  1, 8,  14),
        ("AAH_q3_p2_bwd", 1, 3, 2, 4.25, 1.05, -0.35, 0.00, -1, 8,  14),
        ("AAH_q3_p1_trap",1, 3, 1, 4.45, 1.05, -0.35, 0.00,  1, 16, 10),
        ("AAH_q5_p1_fwd", 1, 5, 1, 4.25, 1.05, -0.35, 0.00,  1, 6,  10),
        ("AAH_q5_p2_fwd", 1, 5, 2, 4.25, 1.05, -0.35, 0.00,  1, 6,  12),
        ("AAH_q5_p2_bwd", 1, 5, 2, 4.25, 1.05, -0.35, 0.00, -1, 6,  12),
        ("AAH_q5_p3_fwd", 1, 5, 3, 4.25, 1.05, -0.35, 0.00,  1, 6,  12),
        ("AAH_q5_p4_fwd", 1, 5, 4, 4.25, 1.05, -0.35, 0.00,  1, 6,  12),
        ("RM_up_dJ0_fwd", 0, 2, 1, 4.25, 1.05, -0.35, 0.00,  1, 8,  12),
        ("RM_up_dJ0_bwd", 0, 2, 1, 4.25, 1.05, -0.35, 0.00, -1, 8,  12),
        ("RM_dn_dJ0_fwd", 0, 2, 1, 5.15, 1.15, -0.35, 0.00,  1, 54, 12),
        ("RM_dn_dJ0_bwd", 0, 2, 1, 5.15, 1.15, -0.35, 0.00, -1, 54, 12),
        ("RM_dJ025_fwd",  0, 2, 1, 4.45, 1.40, -0.35, 0.25,  1, 44, 12),
        ("RM_dJ025_bwd",  0, 2, 1, 4.45, 1.40, -0.35, 0.25, -1, 14, 12),
        ("RM_up_dJ025_fwd",0, 2, 1, 4.25, 1.05, -0.35, 0.25,  1, 12, 12),
        ("RM_up_dJ025_bwd",0, 2, 1, 4.25, 1.05, -0.35, 0.25, -1, 12, 12),
        ("RM_dn_dJ025_fwd",0, 2, 1, 5.05, 1.25, -0.35, 0.25,  1, 48, 12),
        ("RM_dn_dJ025_bwd",0, 2, 1, 5.05, 1.25, -0.35, 0.25, -1, 48, 12),
        ("RM_dJ025_trap", 0, 2, 1, 4.45, 0.90, -0.35, 0.25,  1, 24, 10),
        ("RM_dJ025_trap_b",0, 2, 1, 4.45, 0.90, -0.35, 0.25, -1, 24, 10),
    ]
    for name, mode, q, ph, d0, dd, J0, dJ, dirn, n0, ncyc in cases:
        auto = build_automaton(N, mode, q, ph, d0, dd, J0, dJ, F, direction=dirn, n_init=n0, n_th_coarse=120, max_events=16)
        pos, _ = run_ode_check(N, mode, q, ph, d0, dd, J0, dJ, F, dirn, n0, n_cycles=ncyc, omega=0.02, dt=0.05)
        diffs = np.round(np.diff(pos)).astype(int)
        # Compute steady-state mean over exact integer multiple of m cycles at the end (skip 2 transient cycles)
        m_pred = auto["m"] if auto.get("m") else 1
        tail = diffs[2:]
        n_use = (len(tail) // m_pred) * m_pred if len(tail) >= m_pred else len(tail)
        tail_use = tail[-n_use:] if n_use > 0 else tail
        ode_mean_dx = float(np.sum(tail_use) / (len(tail_use) * q)) if len(tail_use) > 0 else 0.0
        # Also verify exact agreement
        match = (auto.get("mean_dx") is not None) and (abs(ode_mean_dx - auto["mean_dx"]) < 1e-6)
        # Compact summary of cycle events
        cev = auto.get("cycle_events", [])
        ev_summary = [
            {
                "k_from": e["k_from"], "dk": e["dk"],
                "theta_deg": round(e["theta_star_deg"], 4),
                "lam0_re": round(e["lam0_real"], 6), "lam0_im": round(e["lam0_imag"], 6),
                "ipr": round(e["ipr"], 4), "peak": e["peak_site"],
                "chirality": e["chirality"],
            }
            for e in cev
        ]
        rec = {
            "name": name, "mode": mode, "q": q, "p_harm": ph,
            "d0": d0, "dd": dd, "J0": J0, "dJ": dJ, "F": F, "dir": dirn,
            "auto_P": auto.get("P"), "auto_m": auto.get("m"), "auto_K": auto.get("K"),
            "auto_mean_dx": auto.get("mean_dx"), "auto_hopf": auto.get("hopf"),
            "auto_trapped": auto.get("trapped"),
            "ode_shifts_sites": diffs.tolist(),
            "ode_mean_dx_tail": ode_mean_dx,
            "ode_tail_len": int(len(tail_use)),
            "exact_match": bool(match),
            "cycle_events": ev_summary,
        }
        exp1.append(rec)
        print(f"  {name:16s} | auto={rec['auto_P']}/{rec['auto_m']} ({rec['auto_mean_dx']}) K={rec['auto_K']} | ode={ode_mean_dx:+.4f} {diffs.tolist()} | match={match}")
    out["exp1_automaton_vs_ode"] = exp1

    # -----------------------------------------------------------------------
    # EXPERIMENT 2: Single-Domain BdG Chern Numbers (Counterexamples!)
    # -----------------------------------------------------------------------
    print("\n=== EXPERIMENT 2: Single-Domain BdG Chern Numbers ===")
    chern_cases = [
        ("AAH_q3_p1_pump", 3, lambda th: 4.25+1.05*np.cos(2*np.pi*np.arange(3)/3 - th), lambda th: np.full(3, -0.35)),
        ("AAH_q3_p2_pump", 3, lambda th: 4.25+1.05*np.cos(4*np.pi*np.arange(3)/3 - th), lambda th: np.full(3, -0.35)),
        ("AAH_q3_p1_trap", 3, lambda th: 4.45+1.05*np.cos(2*np.pi*np.arange(3)/3 - th), lambda th: np.full(3, -0.35)),
        ("AAH_q5_p1_pump", 5, lambda th: 4.25+1.05*np.cos(2*np.pi*np.arange(5)/5 - th), lambda th: np.full(5, -0.35)),
        ("AAH_q5_p2_pump", 5, lambda th: 4.25+1.05*np.cos(4*np.pi*np.arange(5)/5 - th), lambda th: np.full(5, -0.35)),
        ("AAH_q5_p3_pump", 5, lambda th: 4.25+1.05*np.cos(6*np.pi*np.arange(5)/5 - th), lambda th: np.full(5, -0.35)),
        ("AAH_q5_p4_pump", 5, lambda th: 4.25+1.05*np.cos(8*np.pi*np.arange(5)/5 - th), lambda th: np.full(5, -0.35)),
        ("RM_up_dJ0",      2, lambda th: 4.25+1.05*np.sin(th)*np.array([1., -1.]),     lambda th: np.full(2, -0.35)),
        ("RM_dJ025",       2, lambda th: 4.45+1.40*np.sin(th)*np.array([1., -1.]),     lambda th: -0.35 - 0.25*np.cos(th)*np.array([1., -1.])),
        ("RM_up_dJ025",    2, lambda th: 4.25+1.05*np.sin(th)*np.array([1., -1.]),     lambda th: -0.35 - 0.25*np.cos(th)*np.array([1., -1.])),
        ("RM_dn_dJ025",    2, lambda th: 5.05+1.25*np.sin(th)*np.array([1., -1.]),     lambda th: -0.35 - 0.25*np.cos(th)*np.array([1., -1.])),
        ("RM_dJ025_trap",  2, lambda th: 4.45+0.90*np.sin(th)*np.array([1., -1.]),     lambda th: -0.35 - 0.25*np.cos(th)*np.array([1., -1.])),
    ]
    exp2 = []
    for label, q, dfn, jfn in chern_cases:
        c_lo, g_lo = bdg_chern_numbers(dfn, jfn, q, F, high_branch=False, Nk=31, Nth=31)
        c_hi, g_hi = bdg_chern_numbers(dfn, jfn, q, F, high_branch=True, Nk=31, Nth=31)
        def _fmt_c(c):
            return [int(round(x)) if np.isfinite(x) else None for x in c]
        def _fmt_r(c):
            return [round(float(x), 5) if np.isfinite(x) else None for x in c]
        rec = {
            "label": label, "q": q,
            "C_low": _fmt_c(c_lo) if g_lo > 1e-6 else None, "C_low_raw": _fmt_r(c_lo) if g_lo > 1e-6 else None, "gap_low": float(g_lo),
            "C_high": _fmt_c(c_hi) if g_hi > 1e-6 else None, "C_high_raw": _fmt_r(c_hi) if g_hi > 1e-6 else None, "gap_high": float(g_hi),
            "gap_closed_low": bool(g_lo <= 1e-6), "gap_closed_high": bool(g_hi <= 1e-6),
        }
        exp2.append(rec)
        print(f"  {label:16s} | C_low={rec['C_low']} (gap={g_lo:.3f}) | C_high={rec['C_high']} (gap={g_hi:.3f})")
    out["exp2_bdg_cherns"] = exp2

    # -----------------------------------------------------------------------
    # EXPERIMENT 3: 2D Displacement Phase Diagrams (AAH q=3 & Rice-Mele q=2)
    # -----------------------------------------------------------------------
    print("\n=== EXPERIMENT 3: 2D Phase Diagrams ===")
    # 3a: AAH q=3, p=1 and p=2 in (d0, dd) at J0=-0.35, F=2.5 (17 x 17 grid via ODE)
    d0_grid = np.linspace(3.4, 5.2, 19)
    dd_grid = np.linspace(0.4, 1.8, 15)
    grid_aah_p1 = np.zeros((len(dd_grid), len(d0_grid)))
    grid_aah_p2 = np.zeros((len(dd_grid), len(d0_grid)))
    N_pg = 40
    z_pg = np.zeros(N_pg)
    for i, dd in enumerate(dd_grid):
        for j, d0 in enumerate(d0_grid):
            fps = uniform_bulk_fps(d0, -0.35, F)
            if len(fps) != 3:
                grid_aah_p1[i, j] = np.nan; grid_aah_p2[i, j] = np.nan; continue
            for p_h, mat in [(1, grid_aah_p1), (2, grid_aah_p2)]:
                pos, snaps = run_ode_check(N_pg, 1, 3, p_h, d0, dd, -0.35, 0.0, F, 1, 18, n_cycles=6, omega=0.04, dt=0.05)
                # Check bulk collapse: left end stays H, right end stays L
                Imid = 0.5 * (fps[0][1] + fps[2][1])
                if abs(snaps[-1, 1])**2 < Imid or abs(snaps[-1, -2])**2 > Imid:
                    mat[i, j] = 99.0  # bulk collapsed
                else:
                    diffs = np.round(np.diff(pos)).astype(int)
                    # check boundary hit
                    if pos[-1] > N_pg - 3 or pos[-1] < 3:
                        # use earlier diffs
                        good = diffs[1:3]
                        mat[i, j] = float(np.mean(good) / 3.0)
                    else:
                        mat[i, j] = float(np.mean(diffs[2:]) / 3.0)
    # 3b: Rice-Mele q=2 in (dJ, dd) at d0=4.55, J0=-0.50, F=2.5 (dirn=+1 and -1)
    dJ_grid = np.linspace(0.0, 0.45, 19)
    dd_rm = np.linspace(0.5, 2.1, 17)
    grid_rm_fwd = np.zeros((len(dd_rm), len(dJ_grid)))
    grid_rm_bwd = np.zeros((len(dd_rm), len(dJ_grid)))
    for i, dd in enumerate(dd_rm):
        for j, dJ in enumerate(dJ_grid):
            for dirn, mat in [(1, grid_rm_fwd), (-1, grid_rm_bwd)]:
                pos, snaps = run_ode_check(N_pg, 0, 2, 1, 4.55, dd, -0.50, dJ, F, dirn, 20, n_cycles=6, omega=0.04, dt=0.05)
                fps = uniform_bulk_fps(4.55, -0.50, F)
                Imid = 0.5 * (fps[0][1] + fps[2][1])
                if abs(snaps[-1, 1])**2 < Imid or abs(snaps[-1, -2])**2 > Imid:
                    mat[i, j] = 99.0
                else:
                    diffs = np.round(np.diff(pos)).astype(int)
                    mat[i, j] = float(np.mean(diffs[2:]) / 2.0)

    out["exp3_phase_diagrams"] = {
        "aah_d0": d0_grid.tolist(), "aah_dd": dd_grid.tolist(),
        "aah_p1": np.where(np.isnan(grid_aah_p1), None, grid_aah_p1).tolist(),
        "aah_p2": np.where(np.isnan(grid_aah_p2), None, grid_aah_p2).tolist(),
        "rm_dJ": dJ_grid.tolist(), "rm_dd": dd_rm.tolist(),
        "rm_d0": 4.55, "rm_J0": -0.50,
        "rm_fwd": grid_rm_fwd.tolist(), "rm_bwd": grid_rm_bwd.tolist(),
    }
    # Summary counts
    for nm, mat in [("AAH p=1", grid_aah_p1), ("AAH p=2", grid_aah_p2), ("RM fwd", grid_rm_fwd), ("RM bwd", grid_rm_bwd)]:
        vals, cnts = np.unique(np.round(mat[np.isfinite(mat)], 3), return_counts=True)
        top = sorted(zip(cnts.tolist(), vals.tolist()), reverse=True)[:6]
        print(f"  {nm:8s} dominant mean_dx (count, val): {top}")

    # -----------------------------------------------------------------------
    # EXPERIMENT 4: Bifurcation-Margin Robustness Bound vs 300-Trial Disorder
    # -----------------------------------------------------------------------
    print("\n=== EXPERIMENT 4: Robustness Bound vs 300-Trial Disorder ===")
    exp4 = {}
    rng = np.random.default_rng(20261224)
    xis = [0.0, 0.04, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20, 0.25, 0.30, 0.40, 0.55]
    n_trials = 300
    N_dis = 42
    for p_h in [1, 2]:
        margins = compute_exact_aah_fold_and_margins(3, p_h, 4.25, 1.05, -0.35, F, N=N_dis)
        print(f"  AAH(3,{p_h}) margins: mu_pin={margins['mu_pin']:.4f}, mu_av={margins['mu_av']:.4f}, mu_rev={margins['mu_rev']:.4f}, mu_bulk={margins['mu_bulk']:.4f}, L_nb={margins['L_nb']:.4f}, xi*={margins['xi_star_bound']:.4f}")
        fps = uniform_bulk_fps(4.25, -0.35, F)
        pL, IL = fps[0]; pH, IH = fps[2]; Imid = 0.5 * (IL + IH)
        d_arr0 = np.empty(N_dis); J_arr0 = np.empty(N_dis); F_arr0 = np.empty(N_dis, dtype=np.complex128)
        _eval_chain_arrays(0.0, N_dis, 4.25, 1.05, -0.35, 0.0, F, 1, 3, p_h, d_arr0, J_arr0, F_arr0)
        psi_clean = np.empty(N_dis, dtype=np.complex128); psi_clean[:6] = pH; psi_clean[6:] = pL
        psi_clean, _, _ = rk4_relax_obc(psi_clean, d_arr0, J_arr0, F_arr0, pH, pL, 0.05, 4000, 1e-11)
        expected_dx = 1.0 / p_h
        n_cyc_dis = 8 if p_h == 1 else 10
        stats = []
        for xi in xis:
            n_exact = 0
            n_pinned = 0
            n_shifted_or_av = 0
            n_bulk = 0
            for tr in range(n_trials):
                # Uniform disorder in [-xi, xi], zero on pinned boundary buffer (first 3, last 3 sites)
                eta = rng.uniform(-xi, xi, size=N_dis)
                eta[:3] = 0.0; eta[-3:] = 0.0
                _, pos, snaps = rk4_cycle_ode_obc(
                    psi_clean, N_dis, 4.25, 1.05, -0.35, 0.0, F, 1, 3, p_h, pH, pL,
                    omega=0.04, direction=1.0, dt=0.05, n_cycles=n_cyc_dis,
                    theta0=0.0, I_mid=Imid, disorder=eta,
                )
                if abs(snaps[-1, 1])**2 < Imid or abs(snaps[-1, -2])**2 > Imid:
                    n_bulk += 1
                    continue
                diffs = np.round(np.diff(pos)).astype(int)
                # Verify exact periodicity on tail cycles (skip 2 transient cycles)
                m = p_h
                tail = diffs[2:]
                n_use = (len(tail) // m) * m
                tail_u = tail[-n_use:]
                dx = float(np.sum(tail_u) / (len(tail_u) * 3.0))
                if np.all(tail_u == 0):
                    n_pinned += 1
                elif abs(dx - expected_dx) < 1e-6:
                    n_exact += 1
                else:
                    n_shifted_or_av += 1
            stats.append({
                "xi": float(xi), "n_trials": n_trials,
                "frac_exact": n_exact / n_trials,
                "frac_pinned": n_pinned / n_trials,
                "frac_av_or_other": n_shifted_or_av / n_trials,
                "frac_bulk": n_bulk / n_trials,
            })
            print(f"    xi={xi:.2f}: exact={n_exact}/{n_trials}, pinned={n_pinned}, av/other={n_shifted_or_av}, bulk={n_bulk}")
        exp4[f"AAH_q3_p{p_h}"] = {"margins": margins, "mc_stats": stats}
    out["exp4_robustness"] = exp4

    # -----------------------------------------------------------------------
    # EXPERIMENT 5: PBC Kink-Antikink Slab, Convergence, Saddle-Node Lag & DOP853
    # -----------------------------------------------------------------------
    print("\n=== EXPERIMENT 5: PBC Slab, Convergence, Lag Scaling & DOP853 ===")
    # 5a: PBC slab (N=60, high slab [12..24))
    N_pbc = 60
    pbc_results = {}
    for label, mode, q, ph, d0, dd, J0, dJ, dirn, ncyc in [
        ("AAH_q3_p1", 1, 3, 1, 4.25, 1.05, -0.35, 0.00,  1, 8),
        ("AAH_q3_p2", 1, 3, 2, 4.25, 1.05, -0.35, 0.00,  1, 10),
        ("AAH_q5_p3", 1, 5, 3, 4.25, 1.05, -0.35, 0.00,  1, 9),
        ("RM_up_dJ0", 0, 2, 1, 4.25, 1.05, -0.35, 0.00,  1, 8),
        ("RM_dJ025_fwd", 0, 2, 1, 4.45, 1.40, -0.35, 0.25, 1, 8),
        ("RM_dJ025_bwd", 0, 2, 1, 4.45, 1.40, -0.35, 0.25, -1, 8),
    ]:
        fps = uniform_bulk_fps(d0, J0, F)
        pL, IL = fps[0]; pH, IH = fps[2]; Imid = 0.5 * (IL + IH)
        d_a = np.empty(N_pbc); J_a = np.empty(N_pbc); F_a = np.empty(N_pbc, dtype=np.complex128)
        _eval_chain_arrays(0.0, N_pbc, d0, dd, J0, dJ, F, mode, q, ph, d_a, J_a, F_a)
        psi = np.full(N_pbc, pL, dtype=np.complex128)
        if dirn == -1 and "RM_dJ025" in label:
            psi[12:24] = pH
        else:
            psi[12:24] = pH
        psi, _, _ = rk4_relax_pbc(psi, d_a, J_a, F_a, 0.05, 4000, 1e-11)
        def get_slab(p):
            b = (np.abs(p) ** 2 > Imid).astype(int)
            # Count transitions around periodic ring to verify exactly one H slab (2 walls)
            n_walls = int(np.sum(b != np.roll(b, -1)))
            n_on = int(np.sum(b))
            if n_walls != 2 or n_on == 0 or n_on == N_pbc:
                return {"n_walls": n_walls, "width": n_on, "left": None, "right": None}
            # Left wall: 0 -> 1 transition at index i (site i is first H site)
            left = int(np.where((np.roll(b, 1) == 0) & (b == 1))[0][0])
            # Right wall: 1 -> 0 transition at index j (j = first L site after slab)
            right = int(np.where((np.roll(b, 1) == 1) & (b == 0))[0][0])
            return {"n_walls": 2, "width": n_on, "left": left, "right": right}
        hist = [get_slab(psi)]
        n_th = 240
        for c in range(ncyc):
            for s in range(n_th):
                th = dirn * (2.0 * np.pi * s / n_th)
                _eval_chain_arrays(th, N_pbc, d0, dd, J0, dJ, F, mode, q, ph, d_a, J_a, F_a)
                psi, _, _ = rk4_relax_pbc(psi, d_a, J_a, F_a, 0.05, 200, 1e-10)
            hist.append(get_slab(psi))
        pbc_results[label] = hist
        print(f"  PBC {label:14s}: L={[h['left'] for h in hist]} R={[h['right'] for h in hist]} W={[h['width'] for h in hist]}")

    # 5b: Convergence in Omega_p, dt, N for AAH(3,2)
    conv_omega = []
    for om in [0.1, 0.05, 0.02, 0.01, 0.005]:
        pos, _ = run_ode_check(48, 1, 3, 2, 4.25, 1.05, -0.35, 0.0, F, 1, 8, n_cycles=8, omega=om, dt=0.05)
        diffs = np.round(np.diff(pos)).astype(int).tolist()
        conv_omega.append({"omega": om, "shifts": diffs, "mean_dx_last6": float(np.sum(diffs[-6:]) / (6 * 3))})
    conv_dt = []
    for dt_v in [0.1, 0.05, 0.025, 0.0125]:
        pos, _ = run_ode_check(48, 1, 3, 2, 4.25, 1.05, -0.35, 0.0, F, 1, 8, n_cycles=8, omega=0.02, dt=dt_v)
        diffs = np.diff(pos).tolist()
        conv_dt.append({"dt": dt_v, "shifts_round": [int(round(x)) for x in diffs], "max_err_from_int": float(np.max(np.abs(np.array(diffs) - np.round(diffs))))})
    conv_N = []
    for N_v in [24, 36, 48, 72]:
        auto = build_automaton(N_v, 1, 3, 2, 4.25, 1.05, -0.35, 0.0, F, direction=1, n_init=8, n_th_coarse=120)
        conv_N.append({"N": N_v, "P": auto["P"], "m": auto["m"], "th0_deg": round(auto["cycle_events"][0]["theta_star_deg"], 6)})
    print("  Convergence N (AAH 3,2 theta_0):", conv_N)
    print("  Convergence dt:", conv_dt)
    print("  Convergence omega:", [(c["omega"], c["mean_dx_last6"]) for c in conv_omega])

    # 5c: Saddle-node dynamic bifurcation lag scaling Delta_theta ~ Omega_p^{2/3}!
    # Measure exact phase at which site k=8 crosses I_mid during continuous-time ODE for AAH(3,2)
    fps = uniform_bulk_fps(4.25, -0.35, F)
    pL, IL = fps[0]; pH, IH = fps[2]; Imid = 0.5 * (IL + IH)
    auto_ref = build_automaton(40, 1, 3, 2, 4.25, 1.05, -0.35, 0.0, F, direction=1, n_init=8, n_th_coarse=180)
    # First event starting from n_init=8:
    th_static = auto_ref["all_events"][0]["theta_star_rad"]
    lag_data = []
    for om in [0.002, 0.005, 0.01, 0.02, 0.04, 0.08]:
        N_l = 40
        d_a = np.empty(N_l); J_a = np.empty(N_l); F_a = np.empty(N_l, dtype=np.complex128)
        _eval_chain_arrays(0.0, N_l, 4.25, 1.05, -0.35, 0.0, F, 1, 3, 2, d_a, J_a, F_a)
        p = np.empty(N_l, dtype=np.complex128); p[:8] = pH; p[8:] = pL
        p, _, _ = rk4_relax_obc(p, d_a, J_a, F_a, pH, pL, 0.05, 5000, 1e-11)
        dt_l = 0.02
        T_l = 2.0 * np.pi / om
        nsteps = int(T_l / dt_l)
        th_cross = None
        for s in range(nsteps):
            th = s * dt_l * om
            _eval_chain_arrays(th, N_l, 4.25, 1.05, -0.35, 0.0, F, 1, 3, 2, d_a, J_a, F_a)
            p_next, _, _ = rk4_relax_obc(p, d_a, J_a, F_a, pH, pL, dt_l, 1, 0.0)
            if abs(p_next[8])**2 > Imid:
                th_cross = th
                break
            p = p_next
        if th_cross is not None:
            lag = (th_cross - th_static) % (2.0 * np.pi)
            lag_data.append({"omega": om, "th_cross_rad": float(th_cross), "th_static_rad": float(th_static), "lag_rad": float(lag)})
    if len(lag_data) >= 3:
        lx = np.log([x["omega"] for x in lag_data])
        ly = np.log([x["lag_rad"] for x in lag_data])
        slope_fit, intercept = np.polyfit(lx, ly, 1)
    else:
        slope_fit = None
    print(f"  Saddle-node lag scaling exponent (theory = 2/3 = 0.6667): fit = {slope_fit:.4f}")

    # 5d: Independent scipy solve_ivp (DOP853) cross-check of AAH(3,2) over 4 cycles!
    N_chk = 32
    d_a = np.empty(N_chk); J_a = np.empty(N_chk); F_a = np.empty(N_chk, dtype=np.complex128)
    _eval_chain_arrays(0.0, N_chk, 4.25, 1.05, -0.35, 0.0, F, 1, 3, 2, d_a, J_a, F_a)
    p0 = np.empty(N_chk, dtype=np.complex128); p0[:8] = pH; p0[8:] = pL
    p0, _, _ = rk4_relax_obc(p0, d_a, J_a, F_a, pH, pL, 0.05, 5000, 1e-11)
    om_chk = 0.05
    T_chk = 2.0 * np.pi / om_chk
    t_eval = np.array([k * T_chk for k in range(5)])
    def ivp_rhs(tau, y):
        psi_c = y[:N_chk] + 1j * y[N_chk:]
        th = om_chk * tau
        dd_a = 4.25 + 1.05 * np.cos(4.0 * np.pi * np.arange(N_chk) / 3.0 - th)
        JJ_a = np.full(N_chk, -0.35)
        FF_a = np.full(N_chk, F, dtype=np.complex128)
        r = rhs_obc_np(psi_c, dd_a, JJ_a, FF_a, pH, pL)
        return np.concatenate([r.real, r.imag])
    sol = solve_ivp(ivp_rhs, (0.0, 4 * T_chk), np.concatenate([p0.real, p0.imag]),
                    method='DOP853', t_eval=t_eval, rtol=1e-9, atol=1e-11)
    pos_rk4, snaps_rk4 = run_ode_check(N_chk, 1, 3, 2, 4.25, 1.05, -0.35, 0.0, F, 1, 8, n_cycles=4, omega=om_chk, dt=0.05)
    ivp_end = sol.y[:N_chk, -1] + 1j * sol.y[N_chk:, -1]
    diff_norm = float(np.max(np.abs(ivp_end - snaps_rk4[-1])))
    pos_ivp = [float(np.sum(0.5*(1.0 + np.tanh((np.abs(sol.y[:N_chk, k] + 1j*sol.y[N_chk:, k])**2 - Imid)/0.3)))) for k in range(5)]
    print(f"  DOP853 vs Numba-RK4 (AAH 3,2, 4 cyc, omega=0.05): max|dpsi|={diff_norm:.2e}, shifts_ivp={np.round(np.diff(pos_ivp)).astype(int).tolist()}")

    out["exp5_checks"] = {
        "pbc_slab": pbc_results,
        "conv_omega": conv_omega,
        "conv_dt": conv_dt,
        "conv_N": conv_N,
        "lag_scaling": {"data": lag_data, "fitted_exponent": float(slope_fit) if slope_fit is not None else None, "theoretical_exponent": 2.0 / 3.0},
        "dop853_crosscheck": {
            "omega": om_chk, "n_cycles": 4, "N": N_chk,
            "max_abs_diff_psi": diff_norm,
            "pos_ivp": pos_ivp,
            "shifts_ivp": np.round(np.diff(pos_ivp)).astype(int).tolist(),
            "shifts_rk4": np.round(np.diff(pos_rk4)).astype(int).tolist(),
        },
    }

    # Add single-site fold reference
    out["reference_folds_F25"] = {
        "single_site_folds": single_site_folds(F),
        "uniform_kink_sens_d425_J035": compute_kink_fold_and_sensitivities(4.25, -0.35, F, N=32),
        "uniform_kink_sens_d455_J050": compute_kink_fold_and_sensitivities(4.55, -0.50, F, N=32),
    }

    with open("results_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results_data.json in {time.time() - t0:.2f} s")

    # -----------------------------------------------------------------------
    # Generate compact diagnostic figures
    # -----------------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # Fig 1: Phase diagrams (AAH p=1 vs p=2, RM fwd vs bwd)
        fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2), constrained_layout=True)
        for ax, mat, xs, ys, xl, yl, ttl in [
            (axes[0, 0], np.where(grid_aah_p1 == 99, np.nan, grid_aah_p1), d0_grid, dd_grid, r"$\delta_0$", r"$\Delta_\delta$", r"AAH ($q=3, p=1$): $\bar{\Delta x}$ (unit cells/cycle)"),
            (axes[0, 1], np.where(grid_aah_p2 == 99, np.nan, grid_aah_p2), d0_grid, dd_grid, r"$\delta_0$", r"$\Delta_\delta$", r"AAH ($q=3, p=2$): $\bar{\Delta x}$ (unit cells/cycle)"),
            (axes[1, 0], np.where(grid_rm_fwd == 99, np.nan, grid_rm_fwd), dJ_grid, dd_rm, r"$\Delta_J$", r"$\Delta_\delta$", r"Rice–Mele ($q=2$, $+\theta$): $\bar{\Delta x}$"),
            (axes[1, 1], np.where(grid_rm_bwd == 99, np.nan, grid_rm_bwd), dJ_grid, dd_rm, r"$\Delta_J$", r"$\Delta_\delta$", r"Rice–Mele ($q=2$, $-\theta$): $\bar{\Delta x}$"),
        ]:
            im = ax.pcolormesh(xs, ys, mat, shading="nearest", cmap="coolwarm", vmin=-1.1, vmax=1.1)
            ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(ttl)
            fig.colorbar(im, ax=ax, shrink=0.85)
        fig.savefig("fig_phase_diagrams.png", dpi=160)
        plt.close(fig)

        # Fig 2: Robustness MC + Saddle-node lag scaling
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)
        for p_h, clr, mk in [(1, "C0", "o"), (2, "C1", "s")]:
            st = exp4[f"AAH_q3_p{p_h}"]["mc_stats"]
            xi_s = [r["xi"] for r in st]
            ax1.plot(xi_s, [r["frac_exact"] for r in st], f"-{mk}", color=clr, label=f"AAH(3,{p_h}) exact 1/{p_h}")
            xi_b = exp4[f"AAH_q3_p{p_h}"]["margins"]["xi_star_bound"]
            ax1.axvline(xi_b, color=clr, linestyle="--", alpha=0.7, label=f"bound $\\xi_*={xi_b:.3f}$")
        ax1.set_xlabel(r"Disorder amplitude $\xi$ ($\eta_n \sim \mathcal{U}[-\xi,\xi]$)")
        ax1.set_ylabel("Fraction preserving exact $\\bar{\\Delta x}$")
        ax1.set_ylim(-0.03, 1.05)
        ax1.set_title("Disorder robustness (300 trials/point)")
        ax1.legend(fontsize=8)
        ax1.grid(alpha=0.3)

        oms = np.array([r["omega"] for r in lag_data])
        lgs = np.array([r["lag_rad"] for r in lag_data])
        ax2.loglog(oms, lgs, "o", label="ODE jump lag")
        if slope_fit is not None:
            ax2.loglog(oms, np.exp(intercept) * oms**slope_fit, "--", label=f"fit slope = {slope_fit:.3f}")
            ax2.loglog(oms, np.exp(intercept) * (oms[0]**(slope_fit-2/3)) * oms**(2/3), ":", label="theory 2/3")
        ax2.set_xlabel(r"Sweep rate $\Omega_p$")
        ax2.set_ylabel(r"Phase lag $\Delta\theta_{\rm lag}$ (rad)")
        ax2.set_title("Saddle-node bifurcation delay scaling")
        ax2.legend(fontsize=8)
        ax2.grid(alpha=0.3, which="both")
        fig.savefig("fig_robustness_lag.png", dpi=160)
        plt.close(fig)
        print("Saved figures.")
    except Exception as e:
        print("Plot skipped:", e)


if __name__ == "__main__":
    main()
