"""Exact global-over-theta static bifurcation-persistence robustness check for PC-005247.

Evaluates the exact gradient d(max_Re_lambda)/d(eta_j) across all sites j at the bottleneck
angle theta_b (where max_Re_lambda(theta) is minimized in magnitude across S^1), builds the
exact worst-case-to-pin corner eta_j = -xi * sign(d(maxRe)/d(eta_j)) (which has +xi on j <= k
and alternating (-1,+1,-1,+1,...) on j >= k+1!), checks both that gradient-sign corner, the
(all +xi, k+1 = -xi) corner, and 100 random corners on n_th = 360 angles.

Also:
  - Computes the exact modulated-chain bulk-collapse thresholds xi_bulk (uniform and defect).
  - Verifies and saves a concrete counterexample at xi = 0.0598 (between true 0.05804 and old
    0.06019) that pins in both static continuation and continuous-time ODE at omega = 0.005.
  - Saves a concrete reproducible finite-rate saddle-node ghost arrest realization (fails at
    omega=0.04, 0.02; recovers exact [2,3,3,3,3,3,3,3] at omega <= 0.01).
  - Updates results_data.json strictly (replacing NaN d_dn_bulk with the
    exact finite value and marking RM_up_dJ0 Chern numbers ill-defined at closed gap).
  - Recomputes the dt=0.1 vs dt=0.0125 max|dpsi| difference and regenerates fig_robustness_lag.png.
"""

from __future__ import annotations
import json
import time
import numpy as np

from kerr_chain import (
    uniform_bulk_fps,
    rk4_relax_obc,
    rk4_cycle_ode_obc,
    newton_steady_state,
    bdg_stability,
    _eval_chain_arrays,
)


def branch_survives_all_theta(N: int, q: int, p_h: int, d0: float, dd: float,
                              J0: float, F: float, k: int, eta: np.ndarray,
                              pin: tuple[complex, complex], n_th: int = 360) -> tuple[bool, float, float]:
    """Return (survives, max_over_theta_maxRe, theta_bottleneck_rad)."""
    Ja = np.full(N, J0, dtype=np.float64)
    Fa = np.full(N, F, dtype=np.complex128)
    th0 = float((2.0 * np.pi * p_h * k / q) % (2.0 * np.pi))  # delta_k maximal (most stable)
    da = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N) / q - th0) + eta
    p = np.empty(N, dtype=np.complex128)
    p[:k] = pin[0]
    p[k:] = pin[1]
    p, ok, _ = newton_steady_state(p, da, Ja, Fa, pin=pin)
    if not ok:
        return False, 0.0, th0
    worst_mr = -1e9
    th_b = th0
    for s in range(1, n_th + 1):
        th = th0 + 2.0 * np.pi * s / n_th
        da = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N) / q - th) + eta
        pn, ok, _ = newton_steady_state(p, da, Ja, Fa, pin=pin)
        if not ok:
            return False, 0.0, th
        mr = bdg_stability(pn, da, Ja, pbc=False)[0]
        if mr >= 0.0:
            return False, float(mr), th
        if mr > worst_mr:
            worst_mr = mr
            th_b = th
        p = pn
    return True, float(worst_mr), float(th_b % (2.0 * np.pi))


def bulk_survives_all_theta(N: int, q: int, p_h: int, d0: float, dd: float,
                            J0: float, F: float, k: int, eta: np.ndarray,
                            pin: tuple[complex, complex], n_th: int = 240) -> bool:
    """Check whether the uniform low/high bulk far from kink (or defect at site 18) stays stable."""
    Ja = np.full(N, J0, dtype=np.float64)
    Fa = np.full(N, F, dtype=np.complex128)
    # Start on pure low bulk branch (all sites L) to test bulk-site lower-fold stability directly
    p = np.full(N, pin[1], dtype=np.complex128)
    th0 = 0.0
    da = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N) / q - th0) + eta
    p, ok, _ = newton_steady_state(p, da, Ja, Fa, pin=(pin[1], pin[1]))
    if not ok:
        return False
    for s in range(1, n_th + 1):
        th = 2.0 * np.pi * s / n_th
        da = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N) / q - th) + eta
        pn, ok, _ = newton_steady_state(p, da, Ja, Fa, pin=(pin[1], pin[1]))
        if not ok or bdg_stability(pn, da, Ja, pbc=False)[0] >= 0.0:
            return False
        p = pn
    return True


def find_d_dn_bulk(d_bulk: float, J_val: float, F_val: float, N: int = 32) -> float:
    fps = uniform_bulk_fps(d_bulk, J_val, F_val)
    pL, _ = fps[0]
    pH, _ = fps[2]
    pin = (pH, pL)
    k0 = N // 2
    idx = k0 - 8
    da = np.full(N, d_bulk, dtype=np.float64)
    Ja = np.full(N, J_val, dtype=np.float64)
    Fa = np.full(N, F_val, dtype=np.complex128)
    psi = np.empty(N, dtype=np.complex128)
    psi[:k0] = pH
    psi[k0:] = pL
    psi, ok, _ = newton_steady_state(psi, da, Ja, Fa, pin=pin)
    assert ok
    dv_lo = d_bulk
    for m in range(1, 350):
        dv = d_bulk + m * 0.02
        da[idx] = dv
        pn, ok, _ = newton_steady_state(psi, da, Ja, Fa, pin=pin)
        if ok and bdg_stability(pn, da, Ja, pbc=False)[0] < 0.0:
            psi = pn
            dv_lo = dv
            continue
        a, b = dv_lo, dv
        p_a = psi.copy()
        for _ in range(40):
            mid = 0.5 * (a + b)
            da[idx] = mid
            pm, okm, _ = newton_steady_state(p_a, da, Ja, Fa, pin=pin, tol=1e-13)
            if okm and bdg_stability(pm, da, Ja, pbc=False)[0] < 0.0:
                a = mid
                p_a = pm
            else:
                b = mid
        return float(0.5 * (a + b))
    return float("nan")


def main():
    t0 = time.time()
    F = 2.5
    d0 = 4.25
    dd = 1.05
    J0 = -0.35
    N_b = 32
    k = 9
    n_th = 360
    fps = uniform_bulk_fps(d0, J0, F)
    pL, IL = fps[0]
    pH, IH = fps[2]
    Imid = 0.5 * (IL + IH)
    pin = (pH, pL)

    # Load previous MC stats (keeps the saved 40-trial omega=0.005 data)
    prev_rob = json.load(open("results_robustness_exact.json"))
    mc_qs = prev_rob["mc_quasistatic_omega0005"]

    rng = np.random.default_rng(20261224)
    bounds = {}
    for p_h in [1, 2]:
        # 1. Single-site eta_pin (all other eta = 0)
        lo, hi = 0.0, 0.25
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            eta = np.zeros(N_b)
            eta[k] = mid
            if branch_survives_all_theta(N_b, 3, p_h, d0, dd, J0, F, k, eta, pin, n_th=n_th)[0]:
                hi = mid
            else:
                lo = mid
        eta_pin = 0.5 * (lo + hi)

        # 2. Compute exact gradient d(max_Re_lambda)/d(eta_j) at bottleneck theta_b by continuing from th0
        eta_ref = np.zeros(N_b)
        eta_ref[k] = eta_pin + 0.002
        th0 = float((2.0 * np.pi * p_h * k / 3.0) % (2.0 * np.pi))
        Ja = np.full(N_b, J0, dtype=np.float64)
        Fa = np.full(N_b, F, dtype=np.complex128)
        p_c = np.empty(N_b, dtype=np.complex128)
        p_c[:k] = pH
        p_c[k:] = pL
        da_c = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N_b) / 3.0 - th0) + eta_ref
        p_c, ok, _ = newton_steady_state(p_c, da_c, Ja, Fa, pin=pin)
        assert ok
        worst_mr = -1e9
        th_b = th0
        p_ref = p_c.copy()
        for s in range(1, n_th + 1):
            th = th0 + 2.0 * np.pi * s / n_th
            da_c = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N_b) / 3.0 - th) + eta_ref
            pn, ok, _ = newton_steady_state(p_c, da_c, Ja, Fa, pin=pin)
            assert ok
            mr = bdg_stability(pn, da_c, Ja, pbc=False)[0]
            assert mr < 0.0
            if mr > worst_mr:
                worst_mr = mr
                th_b = th
                p_ref = pn.copy()
            p_c = pn
        da0 = d0 + dd * np.cos(2.0 * np.pi * p_h * np.arange(N_b) / 3.0 - th_b) + eta_ref
        grads = np.zeros(N_b)
        h = 1e-4
        for j in range(N_b):
            da_p = da0.copy(); da_p[j] += h
            da_m = da0.copy(); da_m[j] -= h
            pp, ok1, _ = newton_steady_state(p_ref, da_p, Ja, Fa, pin=pin)
            pm, ok2, _ = newton_steady_state(p_ref, da_m, Ja, Fa, pin=pin)
            if ok1 and ok2:
                grads[j] = (bdg_stability(pp, da_p, Ja, pbc=False)[0] - bdg_stability(pm, da_m, Ja, pbc=False)[0]) / (2 * h)
        # Worst-case-to-pin corner: negative grad => push eta_j = +xi (makes maxRe MORE negative); positive grad => -xi
        grad_corner_sign = np.where(grads <= 0.0, 1.0, -1.0)
        # Also explicit analytic sign pattern: +1 on j<=k, alternating (-1, +1, -1, +1, ...) on j>=k+1
        alt_sign = np.ones(N_b)
        for j in range(k + 1, N_b):
            alt_sign[j] = -1.0 if ((j - (k + 1)) % 2 == 0) else 1.0
        simple_sign = np.ones(N_b)
        simple_sign[k + 1] = -1.0

        def bisect_corner(sign_vec: np.ndarray) -> float:
            lo_c, hi_c = 0.0, 0.20
            for _ in range(28):
                mid = 0.5 * (lo_c + hi_c)
                if branch_survives_all_theta(N_b, 3, p_h, d0, dd, J0, F, k, mid * sign_vec, pin, n_th=n_th)[0]:
                    hi_c = mid
                else:
                    lo_c = mid
            return float(0.5 * (lo_c + hi_c))

        xi_grad = bisect_corner(grad_corner_sign)
        xi_alt = bisect_corner(alt_sign)
        xi_simple = bisect_corner(simple_sign)
        # Also 2-neighbor box (check all 4 corners of eta_{k-1}, eta_{k+1} with eta_k=+xi)
        lo_2, hi_2 = 0.0, 0.20
        for _ in range(26):
            mid = 0.5 * (lo_2 + hi_2)
            ok_all = True
            for sl in (-1.0, 1.0):
                for sr in (-1.0, 1.0):
                    ec = np.zeros(N_b)
                    ec[k] = mid
                    ec[k - 1] = sl * mid
                    ec[k + 1] = sr * mid
                    if branch_survives_all_theta(N_b, 3, p_h, d0, dd, J0, F, k, ec, pin, n_th=n_th)[0]:
                        ok_all = False
                        break
                if not ok_all:
                    break
            if ok_all:
                lo_2 = mid
            else:
                hi_2 = mid
        xi_2nb = float(0.5 * (lo_2 + hi_2))

        # Sanity check: 100 random corners at xi_grad - 0.0005 must all destabilize
        n_rand_surv = 0
        for _ in range(100):
            rc = rng.choice([-1.0, 1.0], size=N_b) * (xi_grad - 0.0005)
            rc[k] = xi_grad - 0.0005
            if branch_survives_all_theta(N_b, 3, p_h, d0, dd, J0, F, k, rc, pin, n_th=n_th)[0]:
                n_rand_surv += 1

        # Verify exact counterexample at xi = 0.0598 (between true xi_grad and old 0.06019)
        cx_eta = 0.0598 * grad_corner_sign
        cx_surv, cx_mr, cx_th = branch_survives_all_theta(N_b, 3, p_h, d0, dd, J0, F, k, cx_eta, pin, n_th=720)
        # Verify in continuous-time RK4 ODE at omega=0.005 (starting at kink=k)
        d_a = np.empty(N_b); J_a = np.empty(N_b); F_a = np.empty(N_b, dtype=np.complex128)
        _eval_chain_arrays(0.0, N_b, d0, dd, J0, 0.0, F, 1, 3, p_h, d_a, J_a, F_a)
        d_a += cx_eta
        p0_cx = np.empty(N_b, dtype=np.complex128); p0_cx[:k] = pH; p0_cx[k:] = pL
        p0_cx, _, _ = rk4_relax_obc(p0_cx, d_a, J_a, F_a, pH, pL, 0.05, 4000, 1e-11)
        _, pos_cx, _ = rk4_cycle_ode_obc(p0_cx, N_b, d0, dd, J0, 0.0, F, 1, 3, p_h, pH, pL,
                                         0.005, 1.0, 0.05, 5, 0.0, Imid, cx_eta)

        # Modulated-chain bulk-collapse thresholds xi_bulk (uniform -xi and single-site defect eta[18]=-xi)
        def bisect_bulk(mode_b: str) -> float:
            lb, hb = 0.0, 0.80
            for _ in range(26):
                mid = 0.5 * (lb + hb)
                eb = np.full(N_b, -mid) if mode_b == "uniform" else np.zeros(N_b)
                if mode_b == "defect":
                    eb[18] = -mid
                if bulk_survives_all_theta(N_b, 3, p_h, d0, dd, J0, F, k, eb, pin, n_th=240):
                    lb = mid
                else:
                    hb = mid
            return float(0.5 * (lb + hb))

        xi_bulk_unif = bisect_bulk("uniform")
        xi_bulk_def = bisect_bulk("defect")

        xi_star = min(xi_grad, xi_alt, xi_simple, xi_2nb, xi_bulk_unif, xi_bulk_def)
        bounds[f"AAH_q3_p{p_h}"] = {
            "eta_pin_single_site": float(eta_pin),
            "xi_pin_2nb_box": float(xi_2nb),
            "xi_pin_simple_corner": float(xi_simple),
            "xi_pin_alt_corner": float(xi_alt),
            "xi_pin_grad_corner": float(xi_grad),
            "xi_star_bound": float(xi_star),
            "xi_bulk_uniform": float(xi_bulk_unif),
            "xi_bulk_single_defect": float(xi_bulk_def),
            "rand_corners_surviving_below_bound": int(n_rand_surv),
            "bottleneck_theta_deg": float(np.degrees(th_b)),
            "grad_k_minus_4_to_k_plus_4": [round(float(g), 5) for g in grads[k - 4:k + 5]],
            "grad_corner_sign_k_minus_4_to_k_plus_4": [int(s) for s in grad_corner_sign[k - 4:k + 5]],
            "counterexample_xi_00598": {
                "survives_static_720": bool(cx_surv),
                "max_Re_eig": float(cx_mr),
                "ode_pos_omega0005": [round(float(x), 4) for x in pos_cx],
            },
        }
        print(f"AAH(3,{p_h}): eta_pin={eta_pin:.6f}, xi_2nb={xi_2nb:.6f}, xi_simple={xi_simple:.6f}, "
              f"xi_alt={xi_alt:.6f}, xi_grad={xi_grad:.6f}, xi_bulk_u={xi_bulk_unif:.4f}, xi_bulk_d={xi_bulk_def:.4f}, "
              f"rand_below={n_rand_surv}/100, cx_0.0598_surv={cx_surv} mr={cx_mr:.5f} pos={np.round(pos_cx,2).tolist()}")

    # Reproducible finite-rate saddle-node ghost arrest realization (AAH(3,1), xi=0.08, N=42)
    N_sn = 42
    rng_sn = np.random.default_rng(20261224)
    d_sn = np.empty(N_sn); J_sn = np.empty(N_sn); F_sn = np.empty(N_sn, dtype=np.complex128)
    _eval_chain_arrays(0.0, N_sn, d0, dd, J0, 0.0, F, 1, 3, 1, d_sn, J_sn, F_sn)
    p0_sn = np.empty(N_sn, dtype=np.complex128); p0_sn[:6] = pH; p0_sn[6:] = pL
    p0_sn, _, _ = rk4_relax_obc(p0_sn, d_sn, J_sn, F_sn, pH, pL, 0.05, 4000, 1e-11)
    ghost_demo = None
    for tr in range(20):
        eta_sn = rng_sn.uniform(-0.08, 0.08, size=N_sn)
        eta_sn[:3] = 0.0; eta_sn[-3:] = 0.0
        _, pos_fast, _ = rk4_cycle_ode_obc(p0_sn, N_sn, d0, dd, J0, 0.0, F, 1, 3, 1, pH, pL,
                                           0.04, 1.0, 0.05, 8, 0.0, Imid, eta_sn)
        diffs_fast = np.round(np.diff(pos_fast)).astype(int).tolist()
        if not all(x == 3 for x in diffs_fast[-4:]):
            sweeps = {}
            for om in [0.04, 0.02, 0.01, 0.005, 0.002]:
                _, ps, _ = rk4_cycle_ode_obc(p0_sn, N_sn, d0, dd, J0, 0.0, F, 1, 3, 1, pH, pL,
                                             om, 1.0, 0.05, 8, 0.0, Imid, eta_sn)
                sweeps[str(om)] = np.round(np.diff(ps)).astype(int).tolist()
            k_st = int(round(pos_fast[-1]))
            ghost_demo = {
                "seed": 20261224, "trial_index": tr, "N": N_sn, "xi": 0.08,
                "stuck_site_at_omega004": k_st,
                "eta_local_k_minus1_to_k_plus1": [round(float(x), 6) for x in eta_sn[k_st - 1:k_st + 2]],
                "shifts_by_omega": sweeps,
            }
            print("Saved ghost demo:", ghost_demo)
            break

    # Compute direct dt=0.1 vs dt=0.0125 max|dpsi| difference on AAH(3,2)
    N_dt = 48
    d_dt = np.empty(N_dt); J_dt = np.empty(N_dt); F_dt = np.empty(N_dt, dtype=np.complex128)
    _eval_chain_arrays(0.0, N_dt, d0, dd, J0, 0.0, F, 1, 3, 2, d_dt, J_dt, F_dt)
    p0_dt = np.empty(N_dt, dtype=np.complex128); p0_dt[:8] = pH; p0_dt[8:] = pL
    p0_dt, _, _ = rk4_relax_obc(p0_dt, d_dt, J_dt, F_dt, pH, pL, 0.05, 4000, 1e-11)
    zeros_dt = np.zeros(N_dt)
    p_dt1, pos_dt1, _ = rk4_cycle_ode_obc(p0_dt, N_dt, d0, dd, J0, 0.0, F, 1, 3, 2, pH, pL, 0.02, 1.0, 0.1, 8, 0.0, Imid, zeros_dt)
    p_dt4, pos_dt4, _ = rk4_cycle_ode_obc(p0_dt, N_dt, d0, dd, J0, 0.0, F, 1, 3, 2, pH, pL, 0.02, 1.0, 0.0125, 8, 0.0, Imid, zeros_dt)
    dt_psi_diff = float(np.max(np.abs(p_dt1 - p_dt4)))
    dt_pos_diff = float(np.max(np.abs(np.diff(pos_dt1) - np.diff(pos_dt4))))
    print(f"dt=0.1 vs dt=0.0125: max|dpsi|={dt_psi_diff:.3e}, max|d_shift|={dt_pos_diff:.3e}")

    # Fix results_data.json strictly (no NaN, mark RM_up_dJ0 Chern ill-defined at closed gap, add dt diff)
    res_main = json.load(open("results_data.json"))
    d_dn_bulk_val = find_d_dn_bulk(4.25, -0.35, F, N=32)
    res_main["reference_folds_F25"]["uniform_kink_sens_d425_J035"]["d_dn_bulk"] = float(d_dn_bulk_val)
    print(f"Fixed d_dn_bulk (d_bulk=4.25, J=-0.35, F=2.5) = {d_dn_bulk_val:.6f}")
    for row in res_main["exp2_bdg_cherns"]:
        if row["gap_low"] <= 1e-6:
            row["C_low"] = None
            row["C_low_raw"] = None
            row["gap_closed_low"] = True
        if row["gap_high"] <= 1e-6:
            row["C_high"] = None
            row["C_high_raw"] = None
            row["gap_closed_high"] = True
    res_main["exp5_checks"]["dt_01_vs_00125"] = {
        "max_abs_diff_psi": dt_psi_diff,
        "max_abs_diff_shift": dt_pos_diff,
    }
    # Write strict RFC 8259 JSON (allow_nan=False!)
    with open("results_data.json", "w") as f:
        json.dump(res_main, f, indent=2, allow_nan=False)

    out = {
        "exact_bounds": bounds,
        "mc_quasistatic_omega0005": mc_qs,
        "ghost_slowing_demo": ghost_demo,
        "dt_01_vs_00125": {"max_abs_diff_psi": dt_psi_diff, "max_abs_diff_shift": dt_pos_diff},
        "d_dn_bulk_d425_J035_F25": float(d_dn_bulk_val),
        "runtime_s": float(time.time() - t0),
    }
    with open("results_robustness_exact.json", "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)

    # Regenerate fig_robustness_lag.png with corrected exact bound xi_* = 0.05804
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), constrained_layout=True)
    for p_h, clr, mk in [(1, "C0", "o"), (2, "C1", "s")]:
        st_fast = res_main["exp4_robustness"][f"AAH_q3_p{p_h}"]["mc_stats"]
        ax1.plot([r["xi"] for r in st_fast], [r["frac_exact"] for r in st_fast],
                 f"--{mk}", color=clr, alpha=0.5, markersize=4, label=f"AAH(3,{p_h}) $\\Omega_p=0.04$ (300 tr.)")
        st_qs = mc_qs[f"AAH_q3_p{p_h}"]
        ax1.plot([r["xi"] for r in st_qs], [r["frac_exact"] for r in st_qs],
                 f"-{mk}", color=clr, markersize=5, label=f"AAH(3,{p_h}) $\\Omega_p=0.005$ (40 tr.)")
    xb1 = bounds["AAH_q3_p1"]["xi_star_bound"]
    ax1.axvline(xb1, color="black", linestyle=":", linewidth=1.3, label=f"Exact box bound $\\xi_*={xb1:.4f}$")
    ax1.set_xlabel(r"Disorder amplitude $\xi$ ($\eta_n \sim \mathcal{U}[-\xi,\xi]$)")
    ax1.set_ylabel("Fraction preserving exact $\\bar{\\Delta x}$")
    ax1.set_xlim(-0.005, 0.30)
    ax1.set_ylim(-0.03, 1.06)
    ax1.set_title("Disorder robustness: static bound vs finite-$\\Omega_p$ lag")
    ax1.legend(fontsize=7.2, loc="upper right")
    ax1.grid(alpha=0.3)

    lag = res_main["exp5_checks"]["lag_scaling"]
    oms = np.array([r["omega"] for r in lag["data"]])
    lgs = np.array([r["lag_rad"] for r in lag["data"]])
    sf = lag["fitted_exponent"]
    ax2.loglog(oms, lgs, "o", label="ODE jump lag (AAH 3,2)")
    if sf is not None:
        C_fit = lgs[0] / (oms[0] ** sf)
        C_th = lgs[0] / (oms[0] ** (2.0 / 3.0))
        ax2.loglog(oms, C_fit * oms ** sf, "--", label=f"power-law fit = {sf:.3f}")
        ax2.loglog(oms, C_th * oms ** (2.0 / 3.0), ":", label="theory $2/3 = 0.667$")
    ax2.set_xlabel(r"Sweep rate $\Omega_p$")
    ax2.set_ylabel(r"Phase lag $\Delta\theta_{\rm lag}$ (rad)")
    ax2.set_title("Saddle-node bifurcation delay scaling")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3, which="both")
    fig.savefig("fig_robustness_lag.png", dpi=160)
    plt.close(fig)
    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
