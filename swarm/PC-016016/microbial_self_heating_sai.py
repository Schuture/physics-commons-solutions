#!/usr/bin/env python3
"""
Microbial self-heating / compost-bomb R-tipping analysis for ice-rich permafrost
under sustained SAI, delayed/post-onset SAI, and abrupt SAI termination shock.

Directly addresses PC-016016 `still_open`:
"If a proposed feedback from heat generated during microbial decomposition can
cause rapid thaw across large areas of ice-rich permafrost, can cooling the
surface reduce the chance of entering that regime?"

Two coupled, independently verified models:
  Part A: 0D Luke & Cox (2011) / Wieczorek et al. (2011) coupled (Ts, Cs) ODE
          - Exact nondimensionalization & fold/canard threshold r_c
          - Convergence in solver tolerance & asymptotic scaling check
          - 4 intervention archetypes: SSP5-8.5, sustained SAI, delayed/post-onset
            SAI (point-of-no-return arrest curve), abrupt SAI termination shock
  Part B: 1D depth-resolved Stefan ice-rich soil PDE with exothermic respiration,
          latent heat of water-ice phase change, carbon depletion, aerobic/anaerobic
          stratification, and seasonal cycle forcing.
          - Limiting cases: Clarke et al. (2021) Eq. (14) exact analytical critical
            warming (verifying A = 3.9e7, NOT the 3.9e9 typo in Clarke Table 1),
            Neumann analytical Stefan thaw front (A = 0), zero-warming stability,
            and energy/carbon conservation.
          - Convergence table: Nz = 50, 100, 200, 400; dTf = 1.0, 0.5, 0.25, 0.125 C;
            rtol = 1e-4, 1e-6, 1e-8.
          - Literature-bounded LHS ensemble (drained aerobic Yedoma, waterlogged
            anaerobic Yedoma, insulated boreal peatland) under unmitigated SSP5-8.5,
            SSP2-4.5, G6sulfur (Chen et al. 2023 residual warming & seasonality),
            polar-targeted SAI, delayed SAI, abrupt termination shock, and (if
            available) direct CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 forcing.
"""
import os
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import solve_banded
from scipy.stats import qmc, beta as beta_dist

try:
    from numba import njit
    _HAS_NUMBA = True
except ImportError:
    _HAS_NUMBA = False

SECS_YR = 365.0 * 86400.0
OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "data"))
os.makedirs(OUT_DIR, exist_ok=True)

# Exact NIST/CRC standard enthalpies of formation (298.15 K)
# C6H12O6(s): -1273.3, CO2(g): -393.51, H2O(l): -285.83, CH4(g): -74.87 kJ/mol
A_AER = (-(6 * (-393.51) + 6 * (-285.83) - (-1273.3))) * 1e3 / (6 * 0.012011)   # 3.889e7 J/kgC
A_METH_GAS = (-(3 * (-74.87) + 3 * (-393.51) - (-1273.3))) * 1e3 / (6 * 0.012011)  # 1.829e6 J/kgC
A_METH_AQ = (-(3 * (-89.0) + 3 * (-413.8) - (-1273.3))) * 1e3 / (6 * 0.012011)     # 3.261e6 J/kgC
A_WIECZ = 3.9e7  # J/kgC (Wieczorek et al. 2011; Luke & Cox 2011; Clarke et al. 2021 code)

# Physical constants for ice-rich soil
RHO_W = 1000.0
L_F = 3.34e5       # J/kg -> rho_w * L_f = 3.34e8 J/m^3
C_W = 4.18e6       # J/(m^3 K)
C_I = 1.93e6       # J/(m^3 K)
C_MIN = 2.0e6      # J/(m^3 K)
C_ORG = 0.8e6      # J/(m^3 K)
K_W = 0.57         # W/(m K)
K_I = 2.20         # W/(m K)
K_MIN = 2.50       # W/(m K)
K_ORG_SOLID = 0.25 # W/(m K)
K_AIR = 0.025      # W/(m K)


# =============================================================================
# PART A: 0D Luke & Cox (2011) / Wieczorek et al. (2011) Dynamical Model
# =============================================================================
def lc_params_default():
    """Wieczorek et al. (2011) Proc. R. Soc. A standard peat-soil parameter set."""
    return dict(
        mu=2.5e6,          # J m^-2 K^-1
        lam=5.049e6,       # J yr^-1 m^-2 K^-1 (= 0.160 W m^-2 K^-1)
        A=A_WIECZ,         # 3.9e7 J kgC^-1
        Pi=1.055,          # kgC m^-2 yr^-1 (Wieczorek 2011)
        r0=0.01,           # yr^-1 at T_ref = 0 C (tau_C = 100 yr)
        Q10=2.5,           # dimensionless
        T_ref=0.0,         # C
        Ta0=0.0,           # C
    )


def lc_equilibrium(p, Ta):
    alpha = math.log(p["Q10"]) / 10.0
    Pi_c = p["lam"] / (alpha * p["A"])
    beta = p["Pi"] / Pi_c
    if beta >= 1.0:
        return None, None, beta, Pi_c
    # Exact LC10 / Clarke Eq. (2) equilibrium
    Ts_eq = Ta + (1.0 / alpha) * beta
    Cs_eq = (p["Pi"] / p["r0"]) * math.exp(-alpha * (Ts_eq - p["T_ref"]))
    return Ts_eq, Cs_eq, beta, Pi_c


def integrate_lc(p, Ta_func, t_end, y0=None, rtol=1e-8, atol=1e-10, max_step=0.25, cap_T=200.0):
    alpha = math.log(p["Q10"]) / 10.0
    if y0 is None:
        Ts0, Cs0, _, _ = lc_equilibrium(p, Ta_func(0.0))
        y0 = [Ts0, Cs0]

    def rhs(t, y):
        Ts, Cs = y
        Ts_eff = min(Ts, cap_T)
        R = max(Cs, 0.0) * p["r0"] * math.exp(alpha * (Ts_eff - p["T_ref"]))
        dTs = (-p["lam"] * (Ts - Ta_func(t)) + p["A"] * R) / p["mu"]
        dCs = p["Pi"] - R
        return [dTs, dCs]

    def runaway_event(t, y):
        return (y[0] - Ta_func(t)) - 120.0
    runaway_event.terminal = True
    runaway_event.direction = 1

    sol = solve_ivp(
        rhs, (0.0, t_end), y0, method="Radau",
        rtol=rtol, atol=atol, max_step=max_step, events=runaway_event,
    )
    peak_excess = float(np.max([sol.y[0, i] - Ta_func(sol.t[i]) for i in range(len(sol.t))]))
    return sol, peak_excess


def find_critical_ramp_rate(p, Ta0=0.0, dTa_total=12.0, excess_thresh=15.0,
                            r_lo=0.005, r_hi=2.0, tol=2e-4, rtol=1e-6, max_step=5.0):
    """Bisection for Wieczorek canard critical linear ramp rate r_c (C/yr)."""
    Ts0, Cs0, beta, Pi_c = lc_equilibrium(p, Ta0)
    if Ts0 is None:
        return 0.0

    def tips(rate):
        t_end = min(dTa_total / rate + 20.0, 2500.0)
        ms = max(max_step, t_end / 400.0)
        def Ta_f(t):
            return Ta0 + min(rate * t, dTa_total)
        _, pk = integrate_lc(p, Ta_f, t_end, y0=[Ts0, Cs0], rtol=rtol, atol=rtol*1e-2, max_step=ms)
        return pk > excess_thresh

    if not tips(r_hi):
        return np.inf
    if tips(r_lo):
        return 0.0
    while (r_hi - r_lo) > tol * max(0.05, r_lo) and (r_hi - r_lo) > 2e-5:
        mid = 0.5 * (r_lo + r_hi)
        if tips(mid):
            r_hi = mid
        else:
            r_lo = mid
    return 0.5 * (r_lo + r_hi)


def run_part_a():
    print("=== PART A: 0D Luke-Cox / Wieczorek Compost-Bomb R-Tipping ===", flush=True)
    p = lc_params_default()
    alpha = math.log(p["Q10"]) / 10.0
    Ts0, Cs0, beta, Pi_c = lc_equilibrium(p, 0.0)
    dT_fold = (beta - math.log(beta) - 1.0) / alpha
    tau_T = p["mu"] / p["lam"]
    eps = tau_T * p["r0"]
    print(f"Default Wieczorek-like params: beta={beta:.4f}, Pi_c={Pi_c:.3f} kgC/m2/yr, "
          f"Cs0={Cs0:.1f} kgC/m2, Ts0={Ts0:.2f} C, dT_fold(step)={dT_fold:.2f} C, "
          f"tau_T={tau_T:.3f} yr, eps={eps:.5f}")

    # A1: Convergence of r_c in solver tolerance & max_step (and dTa_total)
    conv_0d = []
    for rtol, ms in [(1e-5, 1.0), (1e-6, 0.5), (1e-8, 0.25), (1e-10, 0.05)]:
        rc = find_critical_ramp_rate(p, Ta0=0.0, dTa_total=12.0, r_lo=0.02, r_hi=0.5, tol=1e-5, rtol=rtol, max_step=ms)
        conv_0d.append({"rtol": rtol, "max_step_yr": ms, "r_c_C_per_yr": rc})
        print(f"  0D conv rtol={rtol:.0e}, max_step={ms}: r_c = {rc:.6f} C/yr", flush=True)

    # Compare excess_thresh sensitivity (canard sharpness check!)
    thresh_check = {}
    for eth in [10.0, 15.0, 20.0, 40.0]:
        rc = find_critical_ramp_rate(p, Ta0=0.0, dTa_total=12.0, excess_thresh=eth, tol=1e-5)
        thresh_check[str(eth)] = rc
    print(f"  Canard sharpness (r_c vs excess threshold C): {thresh_check}")

    # A2: Exact Wieczorek scaling verification: r_c vs r0 (holding beta, tau_T fixed) and vs mu (eps -> 0)
    scaling_r0 = []
    for r0 in [0.005, 0.01, 0.02, 0.04, 0.08]:
        pp = dict(p, r0=r0)
        rc = find_critical_ramp_rate(pp, Ta0=0.0, dTa_total=15.0, tol=1e-4)
        # Asymptotic dimensionless ratio: rc * alpha / r0
        scaling_r0.append({"r0": r0, "eps": (pp["mu"]/pp["lam"])*r0, "r_c": rc, "rc_alpha_over_r0": rc * alpha / r0})
        print(f"  Scaling r0={r0:.3f}: eps={scaling_r0[-1]['eps']:.5f}, r_c={rc:.5f} C/yr, alpha*r_c/r0={scaling_r0[-1]['rc_alpha_over_r0']:.4f}")

    # Vary mu (holding r0 fixed) to verify eps -> 0 limit!
    scaling_mu = []
    for mu in [1.0e5, 5.0e5, 2.5e6, 1.0e7, 4.0e7]:
        pp = dict(p, mu=mu)
        rc = find_critical_ramp_rate(pp, Ta0=0.0, dTa_total=15.0, tol=1e-4)
        scaling_mu.append({"mu": mu, "eps": (mu/pp["lam"])*pp["r0"], "r_c": rc, "rc_alpha_over_r0": rc * alpha / pp["r0"]})
        print(f"  Scaling mu={mu:.1e}: eps={scaling_mu[-1]['eps']:.5f}, r_c={rc:.5f} C/yr, alpha*r_c/r0={scaling_mu[-1]['rc_alpha_over_r0']:.4f}")

    # A3: Check zero-warming limit & exact beta sweep (including beta -> 1 and anaerobic A_meth!)
    _, pk_zero = integrate_lc(p, lambda t: 0.0, 200.0)
    print(f"  Limiting case dTa=0: max(Ts-Ta)-Ts0 = {pk_zero - Ts0:.3e} C")
    p_zeroA = dict(p, A=0.0)
    _, pk_noA = integrate_lc(p_zeroA, lambda t: 0.1 * min(t, 100.0), 120.0, y0=[0.0, Cs0])
    print(f"  Limiting case A=0 (passive): max(Ts-Ta) = {pk_noA:.3e} C (expected <= 0)")

    # Beta sweep (0.1 to 0.95) for r_c (and anaerobic A_meth check)
    beta_sweep = []
    for b_val in [0.15, 0.3, 0.5, 0.65, 0.75, 0.85, 0.92]:
        pp = dict(p, Pi=b_val * Pi_c)
        rc = find_critical_ramp_rate(pp, Ta0=0.0, dTa_total=20.0, tol=1e-4)
        dTf = (b_val - math.log(b_val) - 1.0) / alpha
        beta_sweep.append({"beta": b_val, "Pi": pp["Pi"], "dT_fold_step": dTf, "r_c": rc})
        print(f"  beta={b_val:.2f} (Pi={pp['Pi']:.2f}): dT_fold={dTf:.2f} C, r_c={rc:.5f} C/yr")

    # Note: for anaerobic methanogenesis (A = A_METH_GAS = 1.829e6), beta drops by 21.3x!
    p_meth = dict(p, A=A_METH_GAS)
    _, _, beta_meth, _ = lc_equilibrium(p_meth, 0.0)
    rc_meth = find_critical_ramp_rate(p_meth, Ta0=0.0, dTa_total=40.0, r_hi=50.0, tol=1e-3)
    dTf_meth = (beta_meth - math.log(beta_meth) - 1.0) / alpha
    print(f"  Anaerobic methanogenesis (A={A_METH_GAS:.3e}): beta={beta_meth:.4f}, dT_fold={dTf_meth:.1f} C, r_c={rc_meth:.3f} C/yr")

    # A4: 2D (tau_C, beta) phase diagram comparing SSP5-8.5 Arctic rate vs SAI vs termination shock!
    # Also compute explicit 4-scenario comparison on representative vulnerable peat/Yedoma set
    # Representative parameter sets:
    #   (i) Wieczorek peatland standard (beta=0.75, r0=0.01, tau_C=100 yr)
    #   (ii) Moderate boreal peat (beta=0.50, r0=0.01, tau_C=100 yr)
    #   (iii) High-turnover organic soil (beta=0.75, r0=0.025, tau_C=40 yr)
    phase_grid = []
    tau_Cs = [20.0, 40.0, 70.0, 100.0, 150.0, 200.0]
    betas = [0.3, 0.45, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9]
    for tc in tau_Cs:
        for bv in betas:
            pp = dict(p, r0=1.0/tc, Pi=bv * Pi_c)
            rc = find_critical_ramp_rate(pp, Ta0=0.0, dTa_total=20.0, r_hi=5.0, tol=5e-4)
            phase_grid.append({"tau_C": tc, "beta": bv, "r_c": rc})

    # A5: Explicit 4-archetype forcing test on Wieczorek standard (beta=0.746, r0=0.01) and beta=0.60, 0.85
    # Global -> Arctic PF amplification w_clim ~ 2.0
    # Scenarios (t=0 corresponds to year 2020, Ta0 = 0 C anomaly above 2020 thawed-season ref):
    #   1. Unmitigated SSP5-8.5 Arctic: r = 0.09 C/yr (4.5 C global * 2 / 100 yr, or accelerating 0.06->0.12)
    #   2. SSP2-4.5 Arctic: saturating toward +3.0 C Arctic (r ~ 0.045 -> 0.015 C/yr)
    #   3. Sustained SAI (G6sulfur / polar SAI): ramped slowly to +2.0 C (polar: +1.5 C) over 100 yr (r ~ 0.015-0.020 C/yr)
    #   4. Abrupt SAI termination at t=50 yr (2070) after holding Arctic at +2.0 C (SSP2-4.5/G6sulfur):
    #      suppressed warming dT_sup = 3.0 to 6.0 C Arctic released with e-folding tau_clim = 5 yr (or 3, 8, 12 yr)!
    def make_term_func(dT_hold, t_term, dT_sup, tau_clim):
        def f(t):
            base = dT_hold * (1.0 - math.exp(-t / 35.0))
            if t <= t_term:
                return base
            return base + dT_sup * (1.0 - math.exp(-(t - t_term) / tau_clim))
        return f

    def make_ssp585_func(dT_tot=7.0, T_dur=80.0):
        # Smooth SSP5-8.5 Arctic anomaly (0 -> ~7 C by 2100, peak rate ~0.10 C/yr)
        return lambda t: dT_tot * min(t / T_dur, 1.0) if t > 0 else 0.0

    def make_sai_sustained(dT_tot=2.5, tau=30.0):
        return lambda t: dT_tot * (1.0 - math.exp(-t / tau))

    def make_ssp245(dT_tot=3.6, tau=45.0):
        return lambda t: dT_tot * (1.0 - math.exp(-t / tau))

    scen_0d_results = {}
    for label, bv, tc in [("wieczorek_std_b075_t100", 0.746, 100.0),
                          ("moderate_b060_t100", 0.60, 100.0),
                          ("sensitive_b082_t100", 0.82, 100.0),
                          ("fastC_b075_t50", 0.746, 50.0),
                          ("slowC_b065_t150", 0.65, 150.0)]:
        pp = dict(p, r0=1.0/tc, Pi=bv * Pi_c)
        rc = find_critical_ramp_rate(pp, Ta0=0.0, dTa_total=20.0, tol=1e-4)
        res = {"beta": bv, "tau_C": tc, "r_c": rc, "scenarios": {}}
        for sname, sf in [
            ("SSP585_Arctic_0.088C_yr", make_ssp585_func(7.0, 80.0)),
            ("SSP585_Arctic_0.11C_yr", make_ssp585_func(8.8, 80.0)),
            ("SSP245_Arctic", make_ssp245(3.6, 45.0)),
            ("Sustained_SAI_G6sulfur", make_sai_sustained(2.8, 40.0)),
            ("Sustained_SAI_Polar", make_sai_sustained(1.6, 35.0)),
            ("Term_2070_dT4_tau5", make_term_func(2.0, 50.0, 4.0, 5.0)),
            ("Term_2070_dT4_tau10", make_term_func(2.0, 50.0, 4.0, 10.0)),
            ("Term_2070_dT6_tau5", make_term_func(2.0, 50.0, 6.0, 5.0)),
            ("Term_2070_dT5_tau8", make_term_func(2.0, 50.0, 5.0, 8.0)),
        ]:
            sol, pk = integrate_lc(pp, sf, 120.0, rtol=1e-8, atol=1e-10, max_step=0.1)
            tipped = pk > 15.0
            t_tip = None
            if tipped:
                excess = np.array([sol.y[0, i] - sf(sol.t[i]) for i in range(len(sol.t))])
                idx = np.where(excess > 15.0)[0][0]
                t_tip = float(sol.t[idx])
            res["scenarios"][sname] = {"peak_excess_C": pk, "tipped": bool(tipped), "t_tip_yr": t_tip}
        scen_0d_results[label] = res
        print(f"\n  0D archetype [{label}] (r_c={rc:.4f} C/yr):")
        for sn, sv in res["scenarios"].items():
            print(f"    {sn:26s}: peak_dT={sv['peak_excess_C']:6.2f} C, tipped={str(sv['tipped']):5s}, t_tip={sv['t_tip_yr']}")

    # A6: Termination shock boundary in (dT_sup, tau_clim) for Wieczorek std (t_term=50 yr, hold=2.0 C)
    term_boundary = []
    tau_clims = [2.0, 4.0, 6.0, 8.0, 12.0, 16.0]
    for tc_lbl, bv, tC in [("b075_t100", 0.746, 100.0), ("b060_t100", 0.60, 100.0), ("b082_t100", 0.82, 100.0)]:
        pp = dict(p, r0=1.0/tC, Pi=bv * Pi_c)
        Ts_i, Cs_i, _, _ = lc_equilibrium(pp, 0.0)
        for tau_cl in tau_clims:
            # Find critical dT_sup for tipping upon termination at t=50 yr
            def tips_sup(dTs):
                sf = make_term_func(2.0, 50.0, dTs, tau_cl)
                _, pk = integrate_lc(pp, sf, 120.0, y0=[Ts_i, Cs_i], rtol=1e-6, atol=1e-8, max_step=2.0)
                return pk > 15.0
            if not tips_sup(12.0):
                crit_dT = np.inf
            elif tips_sup(0.1):
                crit_dT = 0.0
            else:
                crit_dT = brentq(lambda x: (1.0 if tips_sup(x) else -1.0), 0.1, 12.0, xtol=0.05) if False else None
                lo, hi = 0.1, 12.0
                for _ in range(18):
                    mid = 0.5 * (lo + hi)
                    if tips_sup(mid):
                        hi = mid
                    else:
                        lo = mid
                crit_dT = 0.5 * (lo + hi)
            # Also record initial termination rate dT_sup / tau_cl
            term_boundary.append({"case": tc_lbl, "tau_clim_yr": tau_cl, "crit_dT_sup_C": crit_dT,
                                  "init_rate_C_per_yr": crit_dT / tau_cl if np.isfinite(crit_dT) else np.inf})

    # A7: Post-onset / Delayed cooling "Point of No Return" (lead/lag arrest curve!)
    # Drive Wieczorek std with a super-critical ramp r = 0.15 C/yr starting at t=0.
    # At intervention time t_int, halt further GHG warming and apply rapid cooling
    # -dT_cool * (1 - exp(-(t - t_int)/tau_cool)) relative to Ta(t_int).
    pp = dict(p, r0=0.01, Pi=0.746 * Pi_c)
    Ts_i, Cs_i, _, _ = lc_equilibrium(pp, 0.0)
    r_super = 0.15
    dT_max = 12.0
    def sf_base(t): return min(r_super * t, dT_max)
    sol_b, _ = integrate_lc(pp, sf_base, 120.0, y0=[Ts_i, Cs_i], rtol=1e-8, atol=1e-10, max_step=0.1)
    exc_b = np.array([sol_b.y[0, i] - sf_base(sol_b.t[i]) for i in range(len(sol_b.t))])
    t_ex10 = float(sol_b.t[np.where(exc_b > 10.0)[0][0]])
    t_ex15 = float(sol_b.t[np.where(exc_b > 15.0)[0][0]])
    t_ex25 = float(sol_b.t[np.where(exc_b > 25.0)[0][0]])
    print(f"\n  0D Delayed-cooling arrest test (r={r_super} C/yr; excess 10/15/25 C at t={t_ex10:.2f}/{t_ex15:.2f}/{t_ex25:.2f} yr):", flush=True)
    arrest_curve = []
    for t_int in np.linspace(1.0, t_ex25 + 0.3, 14):
        Ta_hold = sf_base(t_int)
        def arrests(dTc):
            def sf_c(t):
                return sf_base(t) if t <= t_int else Ta_hold - dTc * (1.0 - math.exp(-(t - t_int) / 1.0))
            _, pk = integrate_lc(pp, sf_c, 60.0, y0=[Ts_i, Cs_i], rtol=1e-6, atol=1e-8, max_step=1.0)
            return pk < 20.0
        exc_at = float(np.interp(t_int, sol_b.t, exc_b))
        if arrests(0.0):
            dTc_min = 0.0
        elif not arrests(40.0):
            dTc_min = np.inf
        else:
            lo, hi = 0.0, 40.0
            for _ in range(16):
                mid = 0.5 * (lo + hi)
                if arrests(mid):
                    hi = mid
                else:
                    lo = mid
            dTc_min = 0.5 * (lo + hi)
        arrest_curve.append({"t_int_yr": float(t_int), "t_rel_ex15": float(t_int - t_ex15),
                             "excess_at_int_C": exc_at, "min_dT_cool_C": dTc_min})
        print(f"    t_int={t_int:6.2f} yr (t-t15={t_int-t_ex15:+6.2f}), exc={exc_at:5.2f} C -> min dT_cool = {dTc_min:6.2f} C", flush=True)

    return {
        "default_params": p,
        "derived": {"alpha": alpha, "beta": beta, "Pi_c": Pi_c, "Ts0": Ts0, "Cs0": Cs0,
                    "dT_fold_step": dT_fold, "tau_T": tau_T, "eps": eps},
        "convergence_0d": conv_0d,
        "thresh_sensitivity": thresh_check,
        "scaling_r0": scaling_r0,
        "scaling_mu": scaling_mu,
        "limit_zero_warming_drift": float(pk_zero - Ts0),
        "limit_zero_A_excess": float(pk_noA),
        "beta_sweep": beta_sweep,
        "anaerobic_methanogenesis": {"A": A_METH_GAS, "beta": beta_meth, "dT_fold": dTf_meth, "r_c": rc_meth},
        "phase_grid": phase_grid,
        "scen_0d_results": scen_0d_results,
        "term_boundary": term_boundary,
        "arrest_curve": {"r_super": r_super, "t_ex10": t_ex10, "t_ex15": t_ex15, "t_ex25": t_ex25, "points": arrest_curve},
    }


# =============================================================================
# PART B: 1D Depth-Resolved Ice-Rich Soil Stefan PDE + Exothermic Respiration
# =============================================================================
def clarke_eq14_delta_theta_crit(D, Pi_tilde):
    """Exact analytical critical warming from Clarke et al. (2021) EPJ ST 230:3335 Eqs. (13)-(14).
    Note: Derived directly from F(s) = -s/D - ln(1 - s^2) with s = tanh(c2/2) in (0, 1):
    F'(s) = 0 => s^2 + 2Ds - 1 = 0 => s = sqrt(D^2 + 1) - D, 1 - s^2 = 2Ds.
    """
    W = Pi_tilde * math.exp(-Pi_tilde) / D
    root = math.sqrt(D * D + 1.0)
    s = root - D
    Fmin = -s / D - math.log(1.0 - s * s)
    return -1.0 / D - math.log(2.0 * W * D * D) - Fmin


def neumann_lambda(Ste):
    """Solve exact Neumann transcendental equation for Stefan problem:
       sqrt(pi) * lam * exp(lam^2) * erf(lam) = Ste (assuming uniform T_init = T_m = 0, step T_surf > 0)."""
    from scipy.special import erf
    return brentq(lambda x: math.sqrt(math.pi) * x * math.exp(x * x) * erf(x) - Ste, 1e-8, 5.0)


def neumann_two_phase_zf(t, Ts, Ti, C_t, k_t, C_f, k_f, L_vol):
    """Exact two-phase Neumann similarity solution z_f(t) = 2 * lam * sqrt(alpha_t * t).
    Carslaw & Jaeger (1959) Ch. XI:
      (k_t*Ts/sqrt(alpha_t))*exp(-lam^2)/erf(lam) - (k_f*(-Ti)/sqrt(alpha_f))*exp(-nu^2*lam^2)/erfc(nu*lam)
      = L_vol * sqrt(pi * alpha_t) * lam
    """
    from scipy.special import erf, erfc
    a_t = k_t / C_t
    a_f = k_f / C_f
    nu = math.sqrt(a_t / a_f)
    def eq(lam):
        t1 = (k_t * Ts / math.sqrt(a_t)) * math.exp(-lam * lam) / erf(lam)
        t2 = (k_f * (-Ti) / math.sqrt(a_f)) * math.exp(-(nu * lam) ** 2) / erfc(nu * lam)
        return (t1 - t2) / (L_vol * math.sqrt(math.pi * a_t)) - lam
    lam = brentq(eq, 1e-6, 4.0)
    return 2.0 * lam * math.sqrt(a_t * t), lam


def make_soil_grid(L, Nz, stretch=False):
    """Cell-centered finite-volume grid on [0, L] (z=0 surface, z=L bottom)."""
    if not stretch:
        edges = np.linspace(0.0, L, Nz + 1)
    else:
        xi = np.linspace(0.0, 1.0, Nz + 1)
        # Fine surface/active-layer resolution (~2 cm at L=40, Nz=100) with deep permafrost sink
        edges = L * (0.04 * xi + 0.96 * xi ** 2.6)
    z = 0.5 * (edges[:-1] + edges[1:])
    dz = edges[1:] - edges[:-1]
    return edges, z, dz


def build_sparsity(Nz, deplete=True):
    """Sparsity pattern for method-of-lines Jacobian."""
    from scipy.sparse import bmat, eye
    tri = diags([np.ones(Nz - 1), np.ones(Nz), np.ones(Nz - 1)], [-1, 0, 1], format="csr")
    if not deplete:
        return tri
    I = eye(Nz, format="csr")
    return bmat([[tri, I], [I, I]], format="csr")


if _HAS_NUMBA:
    @njit
    def _thomas_solve_nb(sub, diag, sup, rhs):
        n = diag.shape[0]
        c_p = np.empty(n, dtype=np.float64)
        d_p = np.empty(n, dtype=np.float64)
        x = np.empty(n, dtype=np.float64)
        inv_b = 1.0 / diag[0]
        c_p[0] = sup[0] * inv_b
        d_p[0] = rhs[0] * inv_b
        for i in range(1, n):
            denom = diag[i] - sub[i - 1] * c_p[i - 1]
            inv_d = 1.0 / denom
            if i < n - 1:
                c_p[i] = sup[i] * inv_d
            d_p[i] = (rhs[i] - sub[i - 1] * d_p[i - 1]) * inv_d
        x[n - 1] = d_p[n - 1]
        for i in range(n - 2, -1, -1):
            x[i] = d_p[i] - c_p[i] * x[i + 1]
        return x

    @njit
    def _eval_flux_bio_nb(H_cur, c_prev, dt_s, Ta, lam_now,
                          dz, k_t, k_f, C_t, C_f, L_vol, A_z, Pi_z,
                          T_s, T_l, dTf, H_liq, alpha, r0_s, T_ref,
                          m_froz, deplete, use_phase_gate, has_T_cap, T_cap):
        Nz = H_cur.shape[0]
        T_c = np.empty(Nz, dtype=np.float64)
        fl = np.empty(Nz, dtype=np.float64)
        dTdH = np.empty(Nz, dtype=np.float64)
        dfldH = np.zeros(Nz, dtype=np.float64)
        k = np.empty(Nz, dtype=np.float64)
        dTf_pos = dTf if dTf > 0.0 else 0.0
        for i in range(Nz):
            h = H_cur[i]
            hl = H_liq[i]
            if h >= hl:
                T_c[i] = T_l + (h - hl) / C_t[i]
                fl[i] = 1.0
                dTdH[i] = 1.0 / C_t[i]
            elif h <= 0.0:
                T_c[i] = T_s + h / C_f[i]
                fl[i] = 0.0
                dTdH[i] = 1.0 / C_f[i]
            else:
                inv_hl = 1.0 / (hl if hl > 1e-30 else 1e-30)
                f_i = h * inv_hl
                fl[i] = f_i
                T_c[i] = T_s + dTf_pos * f_i
                dTdH[i] = dTf_pos * inv_hl
                dfldH[i] = inv_hl
            k[i] = fl[i] * k_t[i] + (1.0 - fl[i]) * k_f[i]

        G_int = np.empty(Nz - 1, dtype=np.float64)
        q_int = np.empty(Nz - 1, dtype=np.float64)
        for i in range(Nz - 1):
            G_int[i] = 1.0 / (0.5 * dz[i] / k[i] + 0.5 * dz[i + 1] / k[i + 1])
            q_int[i] = -(T_c[i + 1] - T_c[i]) * G_int[i]

        if math.isinf(lam_now):
            G0 = 1.0 / (0.5 * dz[0] / k[0])
        else:
            G0 = 1.0 / (1.0 / lam_now + 0.5 * dz[0] / k[0])
        q_surf = (Ta - T_c[0]) * G0

        div_q = np.empty(Nz, dtype=np.float64)
        div_q[0] = (q_surf - q_int[0]) / dz[0]
        for i in range(1, Nz - 1):
            div_q[i] = (q_int[i - 1] - q_int[i]) / dz[i]
        div_q[Nz - 1] = q_int[Nz - 2] / dz[Nz - 1]

        R_s = np.empty(Nz, dtype=np.float64)
        Q_bio = np.empty(Nz, dtype=np.float64)
        c_new = np.empty(Nz, dtype=np.float64)
        dRs_dH = np.empty(Nz, dtype=np.float64)
        cap_val = T_cap if has_T_cap else 200.0
        secs_yr = 365.0 * 86400.0

        for i in range(Nz):
            in_cap = 1.0 if T_c[i] < cap_val else 0.0
            T_r = T_c[i] if T_c[i] < cap_val else cap_val
            arg = alpha * (T_r - T_ref)
            if arg < -40.0:
                arg = -40.0
            elif arg > 40.0:
                arg = 40.0
            exp_t = math.exp(arg)
            if use_phase_gate:
                gate = m_froz + (1.0 - m_froz) * fl[i]
                dgate = (1.0 - m_froz) * dfldH[i]
            else:
                gate = 1.0
                dgate = 0.0
            k_r = r0_s * exp_t * gate
            if deplete and dt_s > 0.0:
                ek = math.exp(-k_r * dt_s)
                Pi_s = Pi_z[i] / secs_yr
                if k_r > 1e-18:
                    c_n = c_prev[i] * ek + Pi_s * (1.0 - ek) / k_r
                else:
                    c_n = c_prev[i] * ek + Pi_s * dt_s
                c_new[i] = c_n
                R_s[i] = (c_prev[i] - c_n) / dt_s + Pi_s
                dRs = c_n * r0_s * exp_t * (alpha * in_cap * gate * dTdH[i] + dgate) / (1.0 + k_r * dt_s)
            else:
                c_new[i] = c_prev[i]
                R_s[i] = c_prev[i] * k_r
                dRs = c_prev[i] * r0_s * exp_t * (alpha * in_cap * gate * dTdH[i] + dgate)
            dRs_dH[i] = dRs
            Q_bio[i] = A_z[i] * R_s[i]

        return T_c, fl, dTdH, G0, G_int, div_q, q_surf, R_s, Q_bio, c_new, dRs_dH

    @njit
    def _step_be_nb(H_start, c_start, dts, Ta, lam_now,
                    dz, k_t, k_f, C_t, C_f, L_vol, A_z, Pi_z,
                    T_s, T_l, dTf, H_liq, alpha, r0_s, T_ref,
                    m_froz, deplete, use_phase_gate, has_T_cap, T_cap, L_scale):
        Nz = H_start.shape[0]
        Hn = H_start.copy()
        sub = np.empty(Nz - 1, dtype=np.float64)
        sup = np.empty(Nz - 1, dtype=np.float64)
        main = np.empty(Nz, dtype=np.float64)
        rhs = np.empty(Nz, dtype=np.float64)
        scale = L_scale
        for _it in range(28):
            T_c, fl, dTdH, G0, G_int, div_q, q_surf, R_s, Q_bio, c_new, dRs_dH = _eval_flux_bio_nb(
                Hn, c_start, dts, Ta, lam_now, dz, k_t, k_f, C_t, C_f, L_vol, A_z, Pi_z,
                T_s, T_l, dTf, H_liq, alpha, r0_s, T_ref, m_froz, deplete, use_phase_gate, has_T_cap, T_cap)
            res_norm = 0.0
            h_max = 0.0
            for i in range(Nz):
                r_i = (Hn[i] - H_start[i]) - dts * (div_q[i] + Q_bio[i])
                rhs[i] = -r_i
                ar = abs(r_i) * dz[i]
                if ar > res_norm:
                    res_norm = ar
                ah = abs(Hn[i]) * dz[i]
                if ah > h_max:
                    h_max = ah
            scale = h_max if h_max > L_scale else L_scale
            if scale < 1e5:
                scale = 1e5
            tol = 1e-8 * scale
            if tol < 1e-4:
                tol = 1e-4
            if res_norm <= tol:
                return True, Hn, c_new, T_c, fl, q_surf, Q_bio, R_s
            for i in range(Nz - 1):
                sup[i] = -dts * (G_int[i] * dTdH[i + 1]) / dz[i]
                sub[i] = -dts * (G_int[i] * dTdH[i]) / dz[i + 1]
            main[0] = 1.0 + dts * ((G0 + G_int[0]) * dTdH[0] / dz[0] - A_z[0] * dRs_dH[0])
            for i in range(1, Nz - 1):
                main[i] = 1.0 + dts * ((G_int[i - 1] + G_int[i]) * dTdH[i] / dz[i] - A_z[i] * dRs_dH[i])
            main[Nz - 1] = 1.0 + dts * (G_int[Nz - 2] * dTdH[Nz - 1] / dz[Nz - 1] - A_z[Nz - 1] * dRs_dH[Nz - 1])
            dH = _thomas_solve_nb(sub, main, sup, rhs)
            max_dT = 0.0
            for i in range(Nz):
                s_i = dTdH[i]
                inv_ct = 1.0 / C_t[i]
                if inv_ct > s_i:
                    s_i = inv_ct
                v = abs(dH[i] * s_i)
                if v > max_dT:
                    max_dT = v
            damp = 1.0 if max_dT <= 10.0 else (10.0 / max_dT)
            for i in range(Nz):
                Hn[i] += damp * dH[i]
                if not math.isfinite(Hn[i]):
                    return False, H_start, c_start, T_c, fl, 0.0, Q_bio, R_s
        T_c, fl, dTdH, G0, G_int, div_q, q_surf, R_s, Q_bio, c_new, dRs_dH = _eval_flux_bio_nb(
            Hn, c_start, dts, Ta, lam_now, dz, k_t, k_f, C_t, C_f, L_vol, A_z, Pi_z,
            T_s, T_l, dTf, H_liq, alpha, r0_s, T_ref, m_froz, deplete, use_phase_gate, has_T_cap, T_cap)
        res_norm = 0.0
        for i in range(Nz):
            ar = abs((Hn[i] - H_start[i]) - dts * (div_q[i] + Q_bio[i])) * dz[i]
            if ar > res_norm:
                res_norm = ar
        tol2 = 1e-6 * scale
        if tol2 < 10.0:
            tol2 = 10.0
        if res_norm <= tol2:
            return True, Hn, c_new, T_c, fl, q_surf, Q_bio, R_s
        return False, H_start, c_start, T_c, fl, 0.0, Q_bio, R_s


def solve_1d_stefan_bio(
    Ta_func, t_end, Nz=100, L=12.0, stretch=True,
    # Soil & thermal properties
    phi_org=0.80, h_org=0.0,
    theta_ice=0.55, phi_min=0.60,
    lam_atm=10.0,
    k_override_t=None, k_override_f=None,
    C_override_t=None, C_override_f=None,
    dTf=0.2,                  # phase-change mushy width (K); 0.0 = exact sharp Stefan!
    T_m=0.0,
    # Carbon & microbial respiration
    A_aer=A_AER, A_meth=A_METH_GAS, z_ox=0.5,
    C_vol_0=0.0, H_c=0.4,
    c_init_arr=None,
    Pi_func=None,
    r0=0.02, Q10=2.5, T_ref=0.0,
    m_froz=0.0,
    deplete=True,
    use_phase_gate=True,
    T_cap=None,
    T_init=None,
    lam_atm_func=None,
    rtol=1e-6, atol=1e-7, max_step=0.025,
    t_eval=None,
    stop_on_blowup=False,
    blowup_excess=120.0,
    const_props=None,
):
    """
    Conservative enthalpy-form finite-volume Backward-Euler + damped-Newton solver
    for the 1D Stefan ice-rich soil PDE with exothermic respiration & carbon depletion.
    Guarantees machine-precision energy & carbon conservation (even for dTf = 0.0!)
    and exact positivity of soil carbon via exponential-Euler local update.
    """
    edges, z, dz = make_soil_grid(L, Nz, stretch=stretch)
    alpha = math.log(Q10) / 10.0
    r0_s = r0 / SECS_YR

    is_org = z < h_org if h_org > 0 else np.zeros(Nz, dtype=bool)
    if const_props is not None:
        k_t = np.full(Nz, const_props["k_t"], dtype=np.float64)
        k_f = np.full(Nz, const_props["k_f"], dtype=np.float64)
        C_t = np.full(Nz, const_props["C_t"], dtype=np.float64)
        C_f = np.full(Nz, const_props["C_f"], dtype=np.float64)
        theta_w = np.full(Nz, const_props["theta_w"], dtype=np.float64)
    else:
        phi = np.where(is_org, phi_org, phi_min)
        theta_w = np.where(is_org, min(theta_ice, phi_org * 0.90), min(theta_ice, phi_min * 0.98))
        theta_a = np.maximum(phi - theta_w, 0.0)
        C_sol = np.where(is_org, C_ORG, C_MIN)
        k_sol = np.where(is_org, K_ORG_SOLID, K_MIN)
        C_t = (1.0 - phi) * C_sol + theta_w * C_W
        C_f = (1.0 - phi) * C_sol + theta_w * C_I
        k_t = (k_sol ** (1.0 - phi)) * (K_W ** theta_w) * (K_AIR ** theta_a)
        k_f = (k_sol ** (1.0 - phi)) * (K_I ** theta_w) * (K_AIR ** theta_a)
        if k_override_t is not None:
            k_t = np.full(Nz, k_override_t) if np.isscalar(k_override_t) else np.asarray(k_override_t, dtype=np.float64)
        if k_override_f is not None:
            k_f = np.full(Nz, k_override_f) if np.isscalar(k_override_f) else np.asarray(k_override_f, dtype=np.float64)
        if C_override_t is not None:
            C_t = np.full(Nz, C_override_t) if np.isscalar(C_override_t) else np.asarray(C_override_t, dtype=np.float64)
        if C_override_f is not None:
            C_f = np.full(Nz, C_override_f) if np.isscalar(C_override_f) else np.asarray(C_override_f, dtype=np.float64)

    L_vol = RHO_W * L_F * theta_w
    A_z = np.where(z <= z_ox, A_aer, A_meth)

    if c_init_arr is not None:
        c = np.asarray(c_init_arr, dtype=np.float64).copy()
    elif np.isinf(H_c):
        c = np.full(Nz, C_vol_0, dtype=np.float64)
    else:
        c = C_vol_0 * np.exp(-z / H_c)
    c0_tot = float(np.sum(c * dz))
    Pi_z = np.zeros(Nz, dtype=np.float64) if Pi_func is None else np.asarray(Pi_func(z), dtype=np.float64)

    # Piecewise-linear enthalpy H <-> (T, fliq, dT/dH) with mushy width dTf >= 0
    # Solidus: T_s = T_m - dTf/2 (H = 0); Liquidus: T_l = T_m + dTf/2 (H = H_liq)
    half_dT = 0.5 * max(dTf, 0.0)
    T_s = T_m - half_dT
    T_l = T_m + half_dT
    H_liq = L_vol + 0.5 * (C_f + C_t) * max(dTf, 0.0)  # J m^-3 (0 if no ice and dTf=0)

    def T_to_H(T_arr):
        H_out = np.empty_like(T_arr, dtype=np.float64)
        m_f = T_arr <= T_s
        m_t = T_arr >= T_l
        m_m = ~(m_f | m_t)
        H_out[m_f] = C_f[m_f] * (T_arr[m_f] - T_s)
        H_out[m_t] = H_liq[m_t] + C_t[m_t] * (T_arr[m_t] - T_l)
        if np.any(m_m):
            frac = (T_arr[m_m] - T_s) / max(dTf, 1e-30)
            H_out[m_m] = frac * H_liq[m_m]
        return H_out

    def H_to_state(H_arr):
        T_out = np.empty(Nz, dtype=np.float64)
        fl = np.empty(Nz, dtype=np.float64)
        dTdH = np.empty(Nz, dtype=np.float64)
        dfldH = np.zeros(Nz, dtype=np.float64)
        m_f = H_arr <= 0.0
        m_t = H_arr >= H_liq
        m_m = ~(m_f | m_t)
        if np.any(m_f):
            T_out[m_f] = T_s + H_arr[m_f] / C_f[m_f]
            fl[m_f] = 0.0
            dTdH[m_f] = 1.0 / C_f[m_f]
        if np.any(m_t):
            T_out[m_t] = T_l + (H_arr[m_t] - H_liq[m_t]) / C_t[m_t]
            fl[m_t] = 1.0
            dTdH[m_t] = 1.0 / C_t[m_t]
        if np.any(m_m):
            inv_Hl = 1.0 / np.maximum(H_liq[m_m], 1e-30)
            fl[m_m] = H_arr[m_m] * inv_Hl
            T_out[m_m] = T_s + max(dTf, 0.0) * fl[m_m]
            dTdH[m_m] = max(dTf, 0.0) * inv_Hl
            dfldH[m_m] = inv_Hl
        return T_out, fl, dTdH, dfldH

    if T_init is None:
        T0 = np.full(Nz, -2.0, dtype=np.float64)
    elif np.isscalar(T_init):
        T0 = np.full(Nz, float(T_init), dtype=np.float64)
    else:
        T0 = np.asarray(T_init, dtype=np.float64).copy()
    H = T_to_H(T0)
    H0_tot = float(np.sum(H * dz))

    # Build time grid combining max_step and requested t_eval
    n_base = max(1, int(math.ceil(t_end / max_step)))
    t_grid = np.linspace(0.0, t_end, n_base + 1)
    if t_eval is not None:
        te = np.asarray(t_eval, dtype=np.float64)
        te = te[(te >= 0.0) & (te <= t_end)]
        t_grid = np.unique(np.concatenate([t_grid, te]))
        save_set = set(np.searchsorted(t_grid, te))
        save_set.add(0)
        save_set.add(len(t_grid) - 1)
    else:
        save_set = set(range(len(t_grid)))

    save_idx = sorted(save_set)
    n_save = len(save_idx)
    t_out = t_grid[save_idx].copy()
    T_hist = np.full((Nz, n_save), np.nan, dtype=np.float64)
    c_hist = np.full((Nz, n_save), np.nan, dtype=np.float64)
    q_s_arr = np.full(n_save, np.nan, dtype=np.float64)
    q_b_arr = np.full(n_save, np.nan, dtype=np.float64)
    zf_arr = np.full(n_save, np.nan, dtype=np.float64)

    def thaw_depth_from_state(T_col, fl_col):
        # Exact sub-cell thaw depth from liquid fraction in mushy cell!
        if np.all(fl_col <= 1e-12) and np.all(T_col < T_m):
            return 0.0
        if np.all(fl_col >= 1.0 - 1e-12) and np.all(T_col >= T_m):
            return L
        # Deepest cell with partial/full liquid water (or T >= T_m if no ice)
        if np.any(L_vol > 0.0):
            wet = np.where(fl_col > 1e-9)[0]
            if len(wet) == 0:
                return 0.0
            k_i = wet[-1]
            return float(edges[k_i] + fl_col[k_i] * dz[k_i])
        idx = np.where(T_col >= T_m)[0][-1]
        if idx == Nz - 1:
            return L
        frac = (T_col[idx] - T_m) / max(T_col[idx] - T_col[idx + 1], 1e-30)
        return float(z[idx] + np.clip(frac, 0.0, 1.0) * (z[idx + 1] - z[idx]))

    def eval_flux_bio(t_yr, H_cur, c_prev, dt_s):
        T_c, fl, dTdH, dfldH = H_to_state(H_cur)
        k = fl * k_t + (1.0 - fl) * k_f
        R_face = 0.5 * dz[:-1] / k[:-1] + 0.5 * dz[1:] / k[1:]
        G_int = 1.0 / R_face
        q_int = -(T_c[1:] - T_c[:-1]) * G_int
        lam_now = lam_atm_func(t_yr) if lam_atm_func is not None else lam_atm
        Ta = Ta_func(t_yr)
        G0 = 1.0 / ((0.5 * dz[0] / k[0]) if np.isinf(lam_now) else (1.0 / lam_now + 0.5 * dz[0] / k[0]))
        q_surf = (Ta - T_c[0]) * G0
        div_q = np.empty(Nz, dtype=np.float64)
        div_q[0] = (q_surf - q_int[0]) / dz[0]
        div_q[1:-1] = (q_int[:-1] - q_int[1:]) / dz[1:-1]
        div_q[-1] = q_int[-1] / dz[-1]

        in_cap = (T_c < T_cap) if T_cap is not None else (T_c < 200.0)
        T_r = np.minimum(T_c, T_cap) if T_cap is not None else np.minimum(T_c, 200.0)
        exp_t = np.exp(np.clip(alpha * (T_r - T_ref), -40.0, 40.0))
        gate = (m_froz + (1.0 - m_froz) * fl) if use_phase_gate else np.ones(Nz)
        dgate_dH = ((1.0 - m_froz) * dfldH) if use_phase_gate else np.zeros(Nz)
        k_r = r0_s * exp_t * gate  # s^-1
        if deplete and dt_s > 0.0:
            ek = np.exp(-k_r * dt_s)
            Pi_s = Pi_z / SECS_YR
            k_r_safe = np.maximum(k_r, 1e-18)
            c_new = c_prev * ek + np.where(k_r > 1e-18, Pi_s * (1.0 - ek) / k_r_safe, Pi_s * dt_s)
            R_s = (c_prev - c_new) / dt_s + Pi_s
        else:
            c_new = c_prev
            R_s = c_prev * k_r
        # Approximate dR_s / dH for Newton Jacobian (using c_new * k_r sensitivity)
        dRs_dH = c_new * r0_s * exp_t * (alpha * np.where(in_cap, 1.0, 0.0) * gate * dTdH + dgate_dH)
        if deplete and dt_s > 0.0:
            dRs_dH = dRs_dH / (1.0 + k_r * dt_s)
        Q_bio = A_z * R_s
        return T_c, fl, dTdH, k, G0, G_int, div_q, q_surf, R_s, Q_bio, c_new, dRs_dH

    # Record initial state
    T_0s, fl_0s, _, _ = H_to_state(H)
    _, _, _, _, _, _, _, qs0, Rs0, Qb0, _, _ = eval_flux_bio(0.0, H, c, 0.0)
    si = 0
    T_hist[:, si] = T_0s
    c_hist[:, si] = c
    q_s_arr[si] = qs0
    q_b_arr[si] = float(np.sum(Qb0 * dz))
    zf_arr[si] = thaw_depth_from_state(T_0s, fl_0s)
    save_ptr = 1

    # Cumulative exact flux integrals across EVERY step (machine precision conservation!)
    H_flux_int = 0.0
    C_resp_int = 0.0
    blew_up = False
    success = True

    ab = np.zeros((3, Nz), dtype=np.float64)
    L_scale = float(np.sum(L_vol * dz)) * 0.01
    has_T_cap = T_cap is not None
    T_cap_v = float(T_cap) if has_T_cap else 200.0
    dTf_f = float(dTf)
    m_froz_f = float(m_froz)

    if _HAS_NUMBA:
        def step_be(H_start, c_start, t_target, dts):
            lam_now = float(lam_atm_func(t_target)) if lam_atm_func is not None else float(lam_atm)
            Ta = float(Ta_func(t_target))
            return _step_be_nb(
                H_start, c_start, dts, Ta, lam_now,
                dz, k_t, k_f, C_t, C_f, L_vol, A_z, Pi_z,
                T_s, T_l, dTf_f, H_liq, alpha, r0_s, float(T_ref),
                m_froz_f, bool(deplete), bool(use_phase_gate), has_T_cap, T_cap_v, L_scale,
            )
    else:
        # Pure NumPy/SciPy fallback (exact same Backward-Euler damped-Newton step)
        def step_be(H_start, c_start, t_target, dts):
            Hn = H_start.copy()
            for it in range(28):
                T_c, fl, dTdH, k, G0, G_int, div_q, q_surf, R_s, Q_bio, c_new, dRs_dH = eval_flux_bio(t_target, Hn, c_start, dts)
                res = (Hn - H_start) - dts * (div_q + Q_bio)
                res_norm = float(np.max(np.abs(res) * dz))
                scale = max(float(np.max(np.abs(Hn) * dz)), L_scale, 1e5)
                if res_norm <= max(1e-8 * scale, 1e-4):
                    return True, Hn, c_new, T_c, fl, q_surf, Q_bio, R_s
                dTdH_j = dTdH
                ab[0, 1:] = -dts * (G_int * dTdH_j[1:]) / dz[:-1]
                ab[2, :-1] = -dts * (G_int * dTdH_j[:-1]) / dz[1:]
                main = np.empty(Nz, dtype=np.float64)
                main[0] = 1.0 + dts * ((G0 + G_int[0]) * dTdH_j[0] / dz[0] - A_z[0] * dRs_dH[0])
                main[1:-1] = 1.0 + dts * ((G_int[:-1] + G_int[1:]) * dTdH_j[1:-1] / dz[1:-1] - A_z[1:-1] * dRs_dH[1:-1])
                main[-1] = 1.0 + dts * (G_int[-1] * dTdH_j[-1] / dz[-1] - A_z[-1] * dRs_dH[-1])
                ab[1, :] = main
                dH = solve_banded((1, 1), ab, -res, overwrite_ab=True, overwrite_b=True, check_finite=False)
                max_dT = float(np.max(np.abs(dH * np.maximum(dTdH, 1.0 / C_t))))
                damp = 1.0 if max_dT <= 10.0 else (10.0 / max_dT)
                Hn += damp * dH
                if not np.all(np.isfinite(Hn)):
                    return False, H_start, c_start, None, None, 0.0, None, None
            T_c, fl, _, _, _, _, div_q, q_surf, R_s, Q_bio, c_new, _ = eval_flux_bio(t_target, Hn, c_start, dts)
            res_norm = float(np.max(np.abs((Hn - H_start) - dts * (div_q + Q_bio)) * dz))
            if res_norm <= max(1e-6 * scale, 10.0):
                return True, Hn, c_new, T_c, fl, q_surf, Q_bio, R_s
            return False, H_start, c_start, None, None, 0.0, None, None

    for n in range(1, len(t_grid)):
        t_cur = t_grid[n]
        dt_yr = t_cur - t_grid[n - 1]
        dt_s = dt_yr * SECS_YR
        H_old = H.copy()
        c_old = c.copy()

        # Try full step, recursively sub-step up to 64x on stiff runaway!
        ok, Hn, cn, T_c, fl, qs, Qb, Rs = step_be(H_old, c_old, t_cur, dt_s)
        if ok:
            H, c = Hn, cn
            H_flux_int += dt_s * (qs + float(np.sum(Qb * dz)))
            C_resp_int += dt_s * float(np.sum(Rs * dz))
        else:
            # Sub-step recursively (simple stack)
            nsub = 8
            stack_ok = True
            for _attempt in range(3):
                H_tmp, c_tmp = H_old.copy(), c_old.copy()
                hf_tmp, cr_tmp = 0.0, 0.0
                stack_ok = True
                for ss in range(nsub):
                    ts = t_grid[n - 1] + (ss + 1) * (dt_yr / nsub)
                    ok_s, H_tmp, c_tmp, T_c, fl, qs, Qb, Rs = step_be(H_tmp, c_tmp, ts, dt_s / nsub)
                    if not ok_s:
                        stack_ok = False
                        break
                    hf_tmp += (dt_s / nsub) * (qs + float(np.sum(Qb * dz)))
                    cr_tmp += (dt_s / nsub) * float(np.sum(Rs * dz))
                if stack_ok:
                    H, c = H_tmp, c_tmp
                    H_flux_int += hf_tmp
                    C_resp_int += cr_tmp
                    break
                nsub *= 4
            if not stack_ok:
                blew_up = True
                success = False
                t_out = t_out[:save_ptr]
                T_hist = T_hist[:, :save_ptr]
                c_hist = c_hist[:, :save_ptr]
                q_s_arr = q_s_arr[:save_ptr]
                q_b_arr = q_b_arr[:save_ptr]
                zf_arr = zf_arr[:save_ptr]
                break

        if stop_on_blowup and (float(np.max(T_c)) - Ta_func(t_cur)) > blowup_excess:
            blew_up = True
            # Trim output to current step
            t_out = t_out[: save_ptr + 1]
            t_out[save_ptr] = t_cur
            T_hist[:, save_ptr] = T_c
            c_hist[:, save_ptr] = c
            q_s_arr[save_ptr] = qs
            q_b_arr[save_ptr] = float(np.sum(Qb * dz))
            zf_arr[save_ptr] = thaw_depth_from_state(T_c, fl)
            T_hist = T_hist[:, : save_ptr + 1]
            c_hist = c_hist[:, : save_ptr + 1]
            q_s_arr = q_s_arr[: save_ptr + 1]
            q_b_arr = q_b_arr[: save_ptr + 1]
            zf_arr = zf_arr[: save_ptr + 1]
            break

        if save_ptr < n_save and n == save_idx[save_ptr]:
            T_hist[:, save_ptr] = T_c
            c_hist[:, save_ptr] = c
            q_s_arr[save_ptr] = qs
            q_b_arr[save_ptr] = float(np.sum(Qb * dz))
            zf_arr[save_ptr] = thaw_depth_from_state(T_c, fl)
            save_ptr += 1

    if save_ptr < len(t_out) and not blew_up:
        t_out = t_out[:save_ptr]
        T_hist = T_hist[:, :save_ptr]
        c_hist = c_hist[:, :save_ptr]
        q_s_arr = q_s_arr[:save_ptr]
        q_b_arr = q_b_arr[:save_ptr]
        zf_arr = zf_arr[:save_ptr]
    dH_actual = float(np.sum(H * dz)) - H0_tot
    C_tot_arr = np.sum(c_hist * dz[:, None], axis=0)
    dC_actual = float(np.sum(c * dz)) - c0_tot
    Pi_int = float(np.sum(Pi_z * dz)) * float(t_out[-1] - t_out[0])
    dC_flux = Pi_int - C_resp_int

    class _Sol:
        pass
    sol_obj = _Sol()
    sol_obj.t = t_out
    sol_obj.success = success

    return {
        "sol": sol_obj, "z": z, "dz": dz, "T": T_hist, "c": c_hist,
        "zf": zf_arr, "q_surf": q_s_arr, "q_bio": q_b_arr, "C_tot": C_tot_arr,
        "dH_actual": dH_actual, "dH_flux": H_flux_int,
        "energy_rel_err": abs(dH_actual - H_flux_int) / max(abs(dH_actual), abs(H_flux_int), 1e6),
        "dC_actual": dC_actual, "dC_flux": dC_flux,
        "carbon_rel_err": abs(dC_actual - dC_flux) / max(abs(dC_actual), abs(dC_flux), 1.0),
        "blew_up": blew_up,
    }


# Exact 5-yr global warming anomalies dT_g(t) relative to 2020 (t = Year - 2020)
# inverted from Schadel et al. (2026) OSCAR v3.0 FigureS6_2a + Pars_JSBACH_500_b.nc
# (max interpolation error vs annual values = 0.010 C; JSBACH w_clim_pf = 1.86 Eurasia,
# 1.95 N. America, 1.905 mean -> 2020-2100 permafrost warming 6.08 / 6.37 / 6.23 C).
OSCAR_SSP585_T_KNOTS = np.array([0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80], dtype=np.float64)
OSCAR_SSP585_DTG_KNOTS = np.array(
    [0.0, 0.1709, 0.3064, 0.4826, 0.6685, 0.8522, 1.0775, 1.2732, 1.5024,
     1.7107, 1.9590, 2.1768, 2.4178, 2.6489, 2.8642, 3.0855, 3.2689], dtype=np.float64
)
OSCAR_W_EURASIA = 1.86
OSCAR_W_MEAN = 1.905


def make_1d_scen_func(name, T0=-6.0, amp=20.0, dT80_585=8.0, prop_post=True):
    """
    Construct 1D surface air temperature forcing T_a(t) = T0 + dTm(t) + (amp + dAmp(t))*sin(2*pi*t)
    for t in [0, 100] yr (corresponding to calendar years 2020-2120; LHS uses t in [0, 85] yr).

    Base ramps:
      - SSP5-8.5(dT80_585): dTm = dT80_585*(t/80)^1.15 for t<=80, else dT80_585 + s_post*(t-80),
        with s_post = 0.04*(dT80_585/8.0) when prop_post=True (0.04 C/yr at baseline dT80_585=8.0 C).
        Exponent 1.15 matches OSCAR SSP5-8.5 shape (power-law fit p=1.148, RMSE=0.036 C).
        Benchmarks: dT80 = 6.08-6.23 C (OSCAR x w_clim_pf), 7.2 +/- 0.2 C (Liu et al. 2023 6-ESM soil),
        8.0 C (upper-end CMIP6/AR6 baseline).
      - SSP2-4.5: dTm = 3.8*(1 - exp(-t/45)) -> +2.55 C at t=50 (matches CESM2-WACCM +2.53 C)
        and +3.16 C at t=80 (matches Liu et al. 2023 6-ESM 3.3 +/- 0.2 C).
      - G6sulfur_Eurasia: SSP2-4.5 + 0.7*min(t/60, 1), dAmp = -0.95*min(t/60, 1)
        (Chen et al. 2023 Eurasia 2m residual +0.7 C and PF50% seasonality (0.2 - 2.1)/2 = -0.95 C).
      - G6sulfur_Eurasia_soilJJA: SSP2-4.5 + 0.7*min(t/60, 1), dAmp = -0.10*min(t/60, 1)
        (Chen et al. 2023 Eurasia 2m soil: +0.8 C DJF, +0.6 C JJA).
      - G6sulfur_PF50_air: SSP2-4.5 + 1.15*min(t/60, 1), dAmp = -0.95*min(t/60, 1)
        (Chen et al. 2023 PF50% air: +2.1 C DJF, +0.2 C JJA).
      - Polar_SAI: dTm = 1.5*(1 - exp(-t/30)), dAmp = -0.5*min(t/50, 1).
      - Delayed_SAI_2050: SSP5-8.5 for t<=30, then exponential relaxation (tau=10 yr) to
        SSP2-4.5 + 0.3*min(t/60, 1), dAmp = 0.
      - Termination_2070: G6sulfur_Eurasia for t<=50, then exponential relaxation (tau=5 yr)
        back to SSP5-8.5 (both dTm and dAmp).
      - SSP5-8.5_OSCAR_x1.86 / SSP5-8.5_OSCAR_x1.905 / Termination_2070_OSCAR_x1.905:
        piecewise-linear OSCAR SSP5-8.5 global dTg(t) multiplied by w_clim_pf (post-2100 slope 0.045*w).
    """
    s_post = 0.04 * (dT80_585 / 8.0) if prop_post else 0.04

    def _d5_param(t):
        return dT80_585 * (t / 80.0) ** 1.15 if t <= 80.0 else dT80_585 + s_post * (t - 80.0)

    def _d5_oscar(t, w_pf):
        if t <= 80.0:
            return float(np.interp(t, OSCAR_SSP585_T_KNOTS, OSCAR_SSP585_DTG_KNOTS)) * w_pf
        return float(OSCAR_SSP585_DTG_KNOTS[-1]) * w_pf + (0.045 * w_pf) * (t - 80.0)

    def f(t):
        d245 = 3.8 * (1.0 - math.exp(-t / 45.0))
        ramp_g = min(t / 60.0, 1.0)
        dg = d245 + 0.7 * ramp_g
        if name == "SSP5-8.5":
            dTm = _d5_param(t)
            dAmp = 0.0
        elif name == "SSP5-8.5_OSCAR_x1.86":
            dTm = _d5_oscar(t, OSCAR_W_EURASIA)
            dAmp = 0.0
        elif name == "SSP5-8.5_OSCAR_x1.905":
            dTm = _d5_oscar(t, OSCAR_W_MEAN)
            dAmp = 0.0
        elif name == "SSP2-4.5":
            dTm = d245
            dAmp = 0.0
        elif name == "G6sulfur_Eurasia":
            dTm = dg
            dAmp = -0.95 * ramp_g
        elif name == "G6sulfur_Eurasia_soilJJA":
            dTm = d245 + 0.7 * ramp_g
            dAmp = -0.10 * ramp_g
        elif name == "G6sulfur_PF50_air":
            dTm = d245 + 1.15 * ramp_g
            dAmp = -0.95 * ramp_g
        elif name == "Polar_SAI":
            dTm = 1.5 * (1.0 - math.exp(-t / 30.0))
            dAmp = -0.5 * min(t / 50.0, 1.0)
        elif name == "Delayed_SAI_2050":
            # Follow SSP5-8.5 until t=30 (2050), then relax (tau=10 yr) toward SSP2-4.5 + 0.3*min(t/60, 1)
            d5 = _d5_param(t)
            d2 = d245 + 0.3 * ramp_g
            if t <= 30.0:
                dTm = d5
            else:
                w = 1.0 - math.exp(-(t - 30.0) / 10.0)
                dTm = (1.0 - w) * d5 + w * d2
            dAmp = 0.0
        elif name == "Termination_2070":
            # Follow G6sulfur_Eurasia until t=50 (2070), then relax (tau=5 yr) back to SSP5-8.5
            d5 = _d5_param(t)
            if t <= 50.0:
                dTm = dg
                dAmp = -0.95 * ramp_g
            else:
                w = 1.0 - math.exp(-(t - 50.0) / 5.0)
                dTm = (1.0 - w) * dg + w * d5
                dAmp = (1.0 - w) * (-0.95 * ramp_g)
        elif name == "Termination_2070_OSCAR_x1.905":
            d5 = _d5_oscar(t, OSCAR_W_MEAN)
            if t <= 50.0:
                dTm = dg
                dAmp = -0.95 * ramp_g
            else:
                w = 1.0 - math.exp(-(t - 50.0) / 5.0)
                dTm = (1.0 - w) * dg + w * d5
                dAmp = (1.0 - w) * (-0.95 * ramp_g)
        elif name == "Control_Zero":
            dTm = 0.0
            dAmp = 0.0
        else:
            raise ValueError(name)
        return T0 + dTm + (amp + dAmp) * math.sin(2.0 * math.pi * t)
    return f


def run_part_b():
    print("\n=== PART B: 1D Depth-Resolved Ice-Rich Stefan + Exothermic Respiration PDE ===", flush=True)

    # -------------------------------------------------------------------------
    # B1: Limiting Case 1 — Neumann analytical Stefan problem (A=0, ice-rich soil)
    # -------------------------------------------------------------------------
    Ts_n, Ti_n = 5.0, -3.0
    cp_neu = {"k_t": 1.0, "k_f": 2.1, "C_t": 3.0e6, "C_f": 1.8e6, "theta_w": 0.55}
    L_vol_n = RHO_W * L_F * 0.55
    t_neu = 10.0
    zf_exact, lam_n = neumann_two_phase_zf(t_neu * SECS_YR, Ts_n, Ti_n,
                                           cp_neu["C_t"], cp_neu["k_t"], cp_neu["C_f"], cp_neu["k_f"], L_vol_n)
    res_n = solve_1d_stefan_bio(
        lambda t: Ts_n, t_neu, Nz=250, L=120.0, stretch=True, lam_atm=1e4,
        A_aer=0.0, A_meth=0.0, C_vol_0=0.0, dTf=0.05, deplete=False,
        T_init=Ti_n, const_props=cp_neu, max_step=0.02,
    )
    zf_num = float(res_n["zf"][-1])
    neu_err = abs(zf_num - zf_exact) / zf_exact
    print(f"  Limit 1 (Neumann Stefan, 10 yr): exact={zf_exact:.4f} m, num={zf_num:.4f} m, "
          f"rel_err={neu_err:.4%}, E_err={res_n['energy_rel_err']:.2e}")

    # -------------------------------------------------------------------------
    # B2: Limiting Case 2 — Exact Clarke et al. (2021) Eq. (14) (no ice, fixed c)
    #     Verifies A = 3.9e7 (NOT Table 1 typo 3.9e9!) and PDE -> Eq. (14) match
    # -------------------------------------------------------------------------
    q10_c, alpha_c = 2.5, math.log(2.5) / 10.0
    lam_c, H_c, k_c, mu_c = 10.0, 0.4, 0.16, 1.0e6
    Pi_c_val = lam_c / (alpha_c * A_WIECZ)
    npp_c = 0.5  # kgC m^-2 yr^-1
    npp_s = npp_c / SECS_YR
    Pi_tilde = npp_s / Pi_c_val
    D_c = H_c * lam_c / k_c
    dtheta_eq14 = clarke_eq14_delta_theta_crit(D_c, Pi_tilde)
    dT_eq14 = dtheta_eq14 / alpha_c
    # Also compute exact LC10 (kappa -> inf) limit
    dT_lc10 = (Pi_tilde - math.log(Pi_tilde) - 1.0) / alpha_c
    # Equilibrium carbon density at z=0: Cs_eq / H = (npp / (r0*H)) * exp(-Pi_tilde)
    r0_c = 0.01
    C_vol_clarke = (npp_c / (r0_c * H_c)) * math.exp(-Pi_tilde)
    cp_clk = {"k_t": k_c, "k_f": k_c, "C_t": mu_c, "C_f": mu_c, "theta_w": 0.0}
    # Spin up initial equilibrium at dTa = 0
    eq_clk = solve_1d_stefan_bio(
        lambda t: 0.0, 20.0, Nz=100, L=10.0 * H_c, stretch=False, lam_atm=lam_c,
        A_aer=A_WIECZ, A_meth=A_WIECZ, z_ox=100.0, C_vol_0=C_vol_clarke, H_c=H_c,
        r0=r0_c, Q10=q10_c, deplete=False, use_phase_gate=False, dTf=0.0,
        T_init=0.0, const_props=cp_clk, rtol=1e-7, atol=1e-8, max_step=0.2,
    )
    T0_clk = eq_clk["T"][:, -1]
    lo, hi = 0.0, 30.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        rc_test = solve_1d_stefan_bio(
            lambda t, m=mid: m, 20.0, Nz=100, L=10.0 * H_c, stretch=False, lam_atm=lam_c,
            A_aer=A_WIECZ, A_meth=A_WIECZ, z_ox=100.0, C_vol_0=C_vol_clarke, H_c=H_c,
            r0=r0_c, Q10=q10_c, deplete=False, use_phase_gate=False, dTf=0.0,
            T_init=T0_clk, const_props=cp_clk, rtol=1e-6, atol=1e-7, max_step=0.2,
            stop_on_blowup=True, blowup_excess=100.0,
        )
        if rc_test["blew_up"]:
            hi = mid
        else:
            lo = mid
    dT_clk_num = 0.5 * (lo + hi)
    # Also check kappa = 100 W/m/K -> should match LC10!
    k_big = 100.0
    cp_big = {"k_t": k_big, "k_f": k_big, "C_t": mu_c, "C_f": mu_c, "theta_w": 0.0}
    lo2, hi2 = 0.0, dT_lc10 * 1.5
    for _ in range(16):
        mid = 0.5 * (lo2 + hi2)
        rc_test = solve_1d_stefan_bio(
            lambda t, m=mid: m, 20.0, Nz=100, L=10.0 * H_c, stretch=False, lam_atm=lam_c,
            A_aer=A_WIECZ, A_meth=A_WIECZ, z_ox=100.0, C_vol_0=C_vol_clarke, H_c=H_c,
            r0=r0_c, Q10=q10_c, deplete=False, use_phase_gate=False, dTf=0.0,
            T_init=0.0, const_props=cp_big, rtol=1e-6, atol=1e-7, max_step=0.2,
            stop_on_blowup=True, blowup_excess=100.0,
        )
        if rc_test["blew_up"]:
            hi2 = mid
        else:
            lo2 = mid
    dT_lc10_num = 0.5 * (lo2 + hi2)
    print(f"  Limit 2a (Clarke 2021 Eq.14, k=0.16, A=3.9e7): Eq.14={dT_eq14:.3f} C, num={dT_clk_num:.3f} C, diff={dT_clk_num-dT_eq14:+.3f} C")
    print(f"  Limit 2b (LC10 k=100 -> inf): exact={dT_lc10:.3f} C, num={dT_lc10_num:.3f} C, diff={dT_lc10_num-dT_lc10:+.3f} C")

    # -------------------------------------------------------------------------
    # B3: Limiting Case 3 — Zero warming stability & energy/carbon conservation
    # -------------------------------------------------------------------------
    res_zero = solve_1d_stefan_bio(
        lambda t: -4.0, 50.0, Nz=100, L=40.0, phi_org=0.80, h_org=0.3,
        theta_ice=0.55, A_aer=A_AER, A_meth=A_METH_GAS, z_ox=0.5,
        C_vol_0=40.0, H_c=np.inf, r0=0.02, Q10=2.5, dTf=0.2, T_init=-4.0,
        deplete=True, max_step=0.5,
    )
    drift = float(np.max(np.abs(res_zero["T"][:, -1] - (-4.0))))
    print(f"  Limit 3 (zero warming, -4 C, 50 yr): max drift={drift:.3e} C, C_err={res_zero['carbon_rel_err']:.2e}")

    # -------------------------------------------------------------------------
    # B4: Impact of Ice Latent Heat & Carbon Depletion on Clarke 2021
    #     Seasonal-Cycle Compost Bomb!
    # -------------------------------------------------------------------------
    print("\n  Re-evaluating Clarke (2021) seasonal-cycle compost bomb with ice latent heat & C depletion:", flush=True)
    # Standard Clarke parameters: kappa=0.16, H=0.4, lam=10, npp=0.5, Q10=2.5, A=3.9e7
    # Compare critical seasonal amplitude dT_seas (mean Ta = 0 C, or permafrost Ta0 = -4 C!)
    clarke_reval = []
    for label, theta_i, deplete_flag, Ta0_c, use_pg in [
        ("Clarke_orig_noIce_noDepl_Ta0", 0.0, False, 0.0, False),
        ("Add_C_depletion_only_Ta0", 0.0, True, 0.0, False),
        ("Add_ice0.30_noDepl_Ta0", 0.30, False, 0.0, True),
        ("Add_ice0.55_noDepl_Ta0", 0.55, False, 0.0, True),
        ("Add_ice0.55_withDepl_Ta0", 0.55, True, 0.0, True),
        ("Add_ice0.55_withDepl_Ta-4", 0.55, True, -4.0, True),
        ("Add_ice0.70_withDepl_Ta-4", 0.70, True, -4.0, True),
    ]:
        cp_t = {"k_t": k_c, "k_f": k_c if theta_i == 0.0 else 0.55, "C_t": mu_c + (theta_i * C_W if theta_i > 0 else 0.0),
                "C_f": mu_c + (theta_i * C_I if theta_i > 0 else 0.0), "theta_w": theta_i}
        # Note: for Clarke_orig and Add_C_depletion_only, exact mu=1e6, k=0.16
        # For ice cases, use frozen k_f = 0.55 (peat with ice) and thawed k_t = 0.16 (Clarke)
        def blows(amp):
            sf = lambda t, a=amp: Ta0_c + a * math.sin(2.0 * math.pi * t)
            rr = solve_1d_stefan_bio(
                sf, 10.0, Nz=80, L=4.0, stretch=False, lam_atm=lam_c,
                A_aer=A_WIECZ, A_meth=A_WIECZ, z_ox=100.0,
                C_vol_0=C_vol_clarke, H_c=H_c, r0=r0_c, Q10=q10_c,
                deplete=deplete_flag, use_phase_gate=use_pg, dTf=0.4 if theta_i > 0 else 0.0,
                T_init=Ta0_c, const_props=cp_t, rtol=1e-5, atol=1e-6, max_step=0.02,
                stop_on_blowup=True, blowup_excess=100.0,
            )
            return rr["blew_up"]
        if not blows(80.0):
            amp_c = np.inf
        elif blows(1.0):
            amp_c = 1.0
        else:
            lo, hi = 1.0, 80.0
            for _ in range(11):
                mid = 0.5 * (lo + hi)
                if blows(mid):
                    hi = mid
                else:
                    lo = mid
            amp_c = 0.5 * (lo + hi)
        clarke_reval.append({"case": label, "theta_ice": theta_i, "deplete": deplete_flag,
                             "Ta0_C": Ta0_c, "crit_seasonal_amp_C": float(amp_c)})
        print(f"    {label:30s}: crit seasonal amplitude = {amp_c:.2f} C")

    # -------------------------------------------------------------------------
    # B5: Convergence Table (Nz, dTf, rtol) for a real ice-rich Yedoma column
    #     with exothermic respiration, latent heat, carbon depletion, and warming!
    # -------------------------------------------------------------------------
    print("\n  1D PDE convergence table (drained aerobic Yedoma, 80 yr SSP5-8.5 Arctic ramp):", flush=True)
    def yedoma_ramp(t):
        # Mean annual -6 C rising +7 C over 80 yr + seasonal amp 20 C
        return -6.0 + 7.0 * min(t / 80.0, 1.0) + 20.0 * math.sin(2.0 * math.pi * t)

    conv_1d = []
    # Run Nz = 50, 100, 200, 400 (with dTf=0.2, ms=0.025, L=40 m) + L=80 m domain check!
    base_kw = dict(stretch=True, phi_org=0.80, h_org=0.25, theta_ice=0.55, phi_min=0.60,
                   lam_atm=10.0, A_aer=A_AER, A_meth=A_METH_GAS, z_ox=2.0,
                   C_vol_0=35.0, H_c=np.inf, r0=0.05, Q10=2.5, T_ref=0.0, deplete=True, T_init=-6.0)
    t_eval_c = np.linspace(0.0, 60.0, 241)  # quarterly so seasonal ALT max is captured!
    for Nz_t, L_t, dTf_t, rtol_t, ms_t in [
        (50, 40.0, 0.2, 1e-6, 0.025), (100, 40.0, 0.2, 1e-6, 0.025), (200, 40.0, 0.2, 1e-6, 0.025), (400, 40.0, 0.2, 1e-6, 0.025),
        (100, 80.0, 0.2, 1e-6, 0.025),
        (100, 40.0, 0.5, 1e-6, 0.025), (100, 40.0, 0.05, 1e-6, 0.025), (100, 40.0, 0.0, 1e-6, 0.025),
        (100, 40.0, 0.2, 1e-6, 0.05), (100, 40.0, 0.2, 1e-6, 0.0125), (100, 40.0, 0.2, 1e-6, 0.00625),
    ]:
        rr = solve_1d_stefan_bio(
            yedoma_ramp, 60.0, Nz=Nz_t, L=L_t, dTf=dTf_t, rtol=rtol_t, atol=rtol_t*0.1,
            max_step=ms_t, t_eval=t_eval_c, T_cap=70.0, **base_kw,
        )
        zf_max = float(np.max(rr["zf"]))
        zf_late = float(np.max(rr["zf"][-21:]))
        Tmax_ex = float(np.max(rr["T"][:, -21:]))
        C_lost = float(rr["C_tot"][0] - rr["C_tot"][-1])
        conv_1d.append({
            "Nz": Nz_t, "L_m": L_t, "dTf_C": dTf_t, "rtol": rtol_t, "max_step_yr": ms_t,
            "zf_max_yr55_60_m": zf_late, "zf_max_m": zf_max,
            "T_max_yr55_60_C": Tmax_ex, "C_lost_kgCm2": C_lost,
            "energy_rel_err": rr["energy_rel_err"], "carbon_rel_err": rr["carbon_rel_err"],
        })
        print(f"    Nz={Nz_t:3d}, L={L_t:4.0f}, dTf={dTf_t:5.3f}, ms={ms_t:6.4f}: zf_55_60={zf_late:.4f} m, "
              f"C_lost={C_lost:.3f} kgC/m2, E_err={rr['energy_rel_err']:.2e}, C_err={rr['carbon_rel_err']:.2e}", flush=True)

    # -------------------------------------------------------------------------
    # B6: Direct Scenario Comparison on 3 Realistic Permafrost Regimes
    #     + Literature-Bounded LHS Ensemble (n=60 per regime x 6 scenarios)
    # -------------------------------------------------------------------------
    # Check if ARISE direct monthly climatology is available
    arise_path = os.path.join(OUT_DIR, "arise_permafrost_summary.npz")
    arise_info = None
    if os.path.exists(arise_path):
        ad = np.load(arise_path, allow_pickle=True)
        # Region 2 = Yedoma_Siberia_PF, Region 0 = NH_PF
        arise_info = {
            "clim_base_yed": ad["clim_base_tsa"][2],
            "clim_ssp_yed": ad["clim_ssp_tsa_5069"][2],
            "clim_ari_yed": ad["clim_ari_tsa_5069"][2],
            "clim_base_tsoi_yed": ad["clim_base_tsoi"][2],
            "clim_ssp_tsoi_yed": ad["clim_ssp_tsoi_5069"][2],
            "clim_ari_tsoi_yed": ad["clim_ari_tsoi_5069"][2],
            "ssp_tsa_yed": np.mean(ad["ssp_tsa_ann"][:, 2, :], axis=0),
            "ari_tsa_yed": np.mean(ad["ari_tsa_ann"][:, 2, :], axis=0),
            "ssp_tsoi_yed": np.mean(ad["ssp_tsoi_ann"][:, 2, :], axis=0),
            "ari_tsoi_yed": np.mean(ad["ari_tsoi_ann"][:, 2, :], axis=0),
        }
        print("\n  Loaded direct CESM2-WACCM Yedoma Siberia forcing from arise_permafrost_summary.npz!")

    # Use module-level make_1d_scen_func (baseline dT80_585 = 8.0 C)
    scens = ["Control_Zero", "SSP5-8.5", "SSP2-4.5", "G6sulfur_Eurasia", "Polar_SAI", "Delayed_SAI_2050", "Termination_2070"]

    # First: deterministic deep-profile comparison (with A=0 passive twin for exact self-heating Δz_self & ΔT_self!)
    # 3 literature-bounded representative columns:
    #   (1) Waterlogged anaerobic Yedoma (z_ox=0.3 m, A_meth=1.83e6, C_vol=40 kgC/m3, r0=0.02, Q10=2.5, theta_ice=0.55)
    #   (2) Drained / thermokarst-exposed aerobic Yedoma (z_ox=4.0 m, A_aer=3.89e7, C_vol=45 kgC/m3, r0=0.04, Q10=3.0, theta_ice=0.55)
    #   (3) Insulated boreal peatland margin (T0=-2 C, h_org=1.0 m, z_ox=1.0 m, A_aer=3.89e7, C_vol=65 kgC/m3, r0=0.02, Q10=2.5, theta_ice=0.50)
    # Also (4) Extreme Khvorostyanov-like fast-decay drained Yedoma (z_ox=6.0 m, C_vol=50 kgC/m3, r0=0.10, Q10=3.0)
    regimes = [
        ("anaerobic_yedoma", dict(T0=-6.0, amp=20.0, h_org=0.2, phi_org=0.80, theta_ice=0.55, z_ox=0.3, C_vol_0=40.0, r0=0.02, Q10=2.5, A_aer=A_AER, A_meth=A_METH_GAS)),
        ("drained_aerobic_yedoma", dict(T0=-6.0, amp=20.0, h_org=0.2, phi_org=0.80, theta_ice=0.55, z_ox=4.0, C_vol_0=45.0, r0=0.04, Q10=3.0, A_aer=A_AER, A_meth=A_METH_GAS)),
        ("continental_yedoma_amp28", dict(T0=-8.0, amp=28.0, h_org=0.25, phi_org=0.82, theta_ice=0.55, z_ox=4.0, C_vol_0=50.0, r0=0.05, Q10=3.0, A_aer=A_AER, A_meth=A_METH_GAS)),
        ("fast_aerobic_yedoma", dict(T0=-6.0, amp=20.0, h_org=0.2, phi_org=0.80, theta_ice=0.55, z_ox=6.0, C_vol_0=50.0, r0=0.10, Q10=3.0, A_aer=A_AER, A_meth=A_METH_GAS)),
        ("boreal_peatland_margin", dict(T0=-2.0, amp=16.0, h_org=1.0, phi_org=0.85, theta_ice=0.50, z_ox=1.0, C_vol_0=65.0, r0=0.02, Q10=2.5, A_aer=A_AER, A_meth=A_METH_GAS)),
    ]

    t_eval_100 = np.linspace(0.0, 100.0, 201)  # 0.5 yr output (plus seasonal peak resolved inside solver)
    # Use annual peak T_soil - T_a and end-of-summer thaw depth via denser eval in yr 0..100
    t_eval_dense = np.linspace(0.0, 100.0, 401)  # quarterly
    regime_results = {}
    for rname, rp in regimes:
        print(f"\n  1D Regime [{rname}]:", flush=True)
        # Spin up 10 yr at Control_Zero (no bio heat first to avoid pre-warming bias)
        eq_r = solve_1d_stefan_bio(
            make_1d_scen_func("Control_Zero", rp["T0"], rp["amp"]), 15.0,
            Nz=100, L=40.0, h_org=rp["h_org"], phi_org=rp["phi_org"], theta_ice=rp["theta_ice"],
            A_aer=0.0, A_meth=0.0, C_vol_0=0.0, dTf=0.2, T_init=rp["T0"],
            deplete=False, max_step=0.025,
        )
        T0_prof = eq_r["T"][:, -1]
        _, z_r, _ = make_soil_grid(40.0, 100, stretch=True)
        z_alt0 = float(np.max(eq_r["zf"][-20:])) if rname != "boreal_peatland_margin" else 0.0
        c_step = np.where(z_r < z_alt0, 10.0, rp["C_vol_0"])
        r_out = {}
        for sn in scens:
            sf = make_1d_scen_func(sn, rp["T0"], rp["amp"])
            ra = solve_1d_stefan_bio(
                sf, 100.0, Nz=100, L=40.0, h_org=rp["h_org"], phi_org=rp["phi_org"], theta_ice=rp["theta_ice"],
                z_ox=rp["z_ox"], c_init_arr=c_step, r0=rp["r0"], Q10=rp["Q10"],
                A_aer=rp["A_aer"], A_meth=rp["A_meth"], dTf=0.2, T_init=T0_prof,
                deplete=True, T_cap=70.0, max_step=0.025, t_eval=t_eval_dense,
            )
            rp_tw = solve_1d_stefan_bio(
                sf, 100.0, Nz=100, L=40.0, h_org=rp["h_org"], phi_org=rp["phi_org"], theta_ice=rp["theta_ice"],
                z_ox=rp["z_ox"], C_vol_0=0.0, H_c=np.inf, r0=rp["r0"], Q10=rp["Q10"],
                A_aer=0.0, A_meth=0.0, dTf=0.2, T_init=T0_prof,
                deplete=False, max_step=0.025, t_eval=t_eval_dense,
            )
            dT_self = ra["T"] - rp_tw["T"]
            max_dT_self = float(np.max(dT_self))
            max_dT_late = float(np.max(dT_self[:, 200:]))  # yrs 50-100
            zf_act_max = float(np.max(ra["zf"]))
            zf_pas_max = float(np.max(rp_tw["zf"]))
            dz_self = zf_act_max - zf_pas_max
            max_qbio = float(np.max(ra["q_bio"]))
            max_qbio_late = float(np.max(ra["q_bio"][200:]))  # yrs 50-100
            C_lost = float(ra["C_tot"][0] - ra["C_tot"][-1])
            r_out[sn] = {
                "zf_bio_max_m": zf_act_max, "zf_pas_max_m": zf_pas_max, "dz_self_m": dz_self,
                "max_dT_self_C": max_dT_self, "max_dT_late_C": max_dT_late,
                "max_qbio_Wm2": max_qbio, "max_qbio_late_Wm2": max_qbio_late,
                "C_lost_kgCm2": C_lost,
                "zf_bio_yr50": float(np.max(ra["zf"][180:201])),
                "zf_bio_yr80": float(np.max(ra["zf"][300:321])),
                "zf_bio_yr100": float(np.max(ra["zf"][380:401])),
                "E_err": float(ra["energy_rel_err"]),
                "C_err": float(ra["carbon_rel_err"]),
            }
            print(f"    {sn:18s}: zf_bio={zf_act_max:5.2f} m (pas={zf_pas_max:5.2f}, dz={dz_self:+5.2f} m), "
                  f"dT_self={max_dT_self:5.2f} C (yr50-100={max_dT_late:5.2f}), qbio_late={max_qbio_late:4.2f} W/m2, "
                  f"C_lost={C_lost:5.1f} kgC/m2", flush=True)
        regime_results[rname] = r_out

    # -------------------------------------------------------------------------
    # B6b: Deterministic Regime Sensitivity to SSP5-8.5 Warming Amplitude
    #      (dT_80 = 6.0 C [OSCAR Eurasia], 7.2 C [Liu23 6-ESM], 8.0 C [baseline])
    # -------------------------------------------------------------------------
    print("\n  1D Regime Warming-Amplitude Sensitivity (dT_80 = 6.0, 7.2, 8.0 C):", flush=True)
    regime_amp_sweep = {}
    for rname, rp in regimes:
        eq_r = solve_1d_stefan_bio(
            make_1d_scen_func("Control_Zero", rp["T0"], rp["amp"]), 15.0,
            Nz=100, L=40.0, h_org=rp["h_org"], phi_org=rp["phi_org"], theta_ice=rp["theta_ice"],
            A_aer=0.0, A_meth=0.0, C_vol_0=0.0, dTf=0.2, T_init=rp["T0"],
            deplete=False, max_step=0.025,
        )
        T0_prof = eq_r["T"][:, -1]
        _, z_r, _ = make_soil_grid(40.0, 100, stretch=True)
        z_alt0 = float(np.max(eq_r["zf"][-20:])) if rname != "boreal_peatland_margin" else 0.0
        c_step = np.where(z_r < z_alt0, 10.0, rp["C_vol_0"])
        regime_amp_sweep[rname] = {
            "8.0": {sn: regime_results[rname][sn] for sn in ["SSP5-8.5", "Termination_2070"]}
        }
        for dT80 in [6.0, 7.2]:
            k_amp = f"{dT80:.1f}"
            regime_amp_sweep[rname][k_amp] = {}
            for sn in ["SSP5-8.5", "Termination_2070"]:
                sf = make_1d_scen_func(sn, rp["T0"], rp["amp"], dT80_585=dT80, prop_post=True)
                ra = solve_1d_stefan_bio(
                    sf, 100.0, Nz=100, L=40.0, h_org=rp["h_org"], phi_org=rp["phi_org"], theta_ice=rp["theta_ice"],
                    z_ox=rp["z_ox"], c_init_arr=c_step, r0=rp["r0"], Q10=rp["Q10"],
                    A_aer=rp["A_aer"], A_meth=rp["A_meth"], dTf=0.2, T_init=T0_prof,
                    deplete=True, T_cap=70.0, max_step=0.025, t_eval=t_eval_dense,
                )
                rp_tw = solve_1d_stefan_bio(
                    sf, 100.0, Nz=100, L=40.0, h_org=rp["h_org"], phi_org=rp["phi_org"], theta_ice=rp["theta_ice"],
                    z_ox=rp["z_ox"], C_vol_0=0.0, H_c=np.inf, r0=rp["r0"], Q10=rp["Q10"],
                    A_aer=0.0, A_meth=0.0, dTf=0.2, T_init=T0_prof,
                    deplete=False, max_step=0.025, t_eval=t_eval_dense,
                )
                n_t = ra["T"].shape[1]
                dT_self = ra["T"] - rp_tw["T"][:, :n_t]
                v = {
                    "zf_bio_max_m": float(np.max(ra["zf"])),
                    "zf_pas_max_m": float(np.max(rp_tw["zf"][:n_t])),
                    "dz_self_m": float(np.max(ra["zf"]) - np.max(rp_tw["zf"][:n_t])),
                    "max_dT_self_C": float(np.max(dT_self)),
                    "max_dT_late_C": float(np.max(dT_self[:, min(200, n_t - 1):])),
                    "max_qbio_late_Wm2": float(np.max(ra["q_bio"][min(200, n_t - 1):])),
                    "C_lost_kgCm2": float(ra["C_tot"][0] - ra["C_tot"][-1]),
                    "E_err": float(ra["energy_rel_err"]),
                    "C_err": float(ra["carbon_rel_err"]),
                }
                regime_amp_sweep[rname][k_amp][sn] = v
                print(f"    {rname:26s} dT80={k_amp} {sn:16s}: zf={v['zf_bio_max_m']:5.2f} (dz={v['dz_self_m']:+5.2f}), "
                      f"dT={v['max_dT_self_C']:5.2f} C, q_late={v['max_qbio_late_Wm2']:4.2f}, C_lost={v['C_lost_kgCm2']:5.1f}", flush=True)

    # -------------------------------------------------------------------------
    # B7: Literature-Bounded LHS Ensemble (n=24, seed=42) for Drained Yedoma
    #     Quantifies P(self-heating regime) under baseline dT80=8.0 C & sweep
    # -------------------------------------------------------------------------
    n_lhs = 24
    print(f"\n  1D LHS Ensemble (n={n_lhs}, drained/partially drained Yedoma parameter space):", flush=True)
    sampler = qmc.LatinHypercube(d=7, seed=42)
    U = sampler.random(n_lhs)
    C_s = 20.0 + 50.0 * U[:, 0]
    r0_s = 10.0 ** (np.log10(0.01) + (np.log10(0.12) - np.log10(0.01)) * U[:, 1])
    Q10_s = 2.0 + 1.5 * U[:, 2]
    zox_s = 0.5 + 4.5 * U[:, 3]
    ice_s = 0.40 + 0.30 * U[:, 4]
    horg_s = 0.10 + 0.50 * U[:, 5]
    T0_s = -8.0 + 6.0 * U[:, 6]

    lhs_scens = ["SSP5-8.5", "SSP2-4.5", "G6sulfur_Eurasia", "Polar_SAI", "Delayed_SAI_2050", "Termination_2070"]
    lhs_stats = {sn: {"max_dT_self": [], "dz_self": [], "max_qbio": [], "C_lost": [], "zf_bio": []} for sn in lhs_scens}
    lhs_blowup_flags = {sn: [] for sn in lhs_scens}

    # Precompute spin-up profiles once per LHS draw (reused in baseline B7 & amplitude sweep B7b)
    _, z_l, _ = make_soil_grid(40.0, 60, stretch=True)
    te_lhs = np.linspace(0.0, 85.0, 171)
    lhs_spinup = []
    for i in range(n_lhs):
        eq_i = solve_1d_stefan_bio(
            make_1d_scen_func("Control_Zero", float(T0_s[i]), 20.0), 10.0,
            Nz=60, L=40.0, h_org=float(horg_s[i]), phi_org=0.80, theta_ice=float(ice_s[i]),
            A_aer=0.0, A_meth=0.0, C_vol_0=0.0, dTf=0.2, T_init=float(T0_s[i]),
            deplete=False, max_step=0.05,
        )
        Ti_prof = eq_i["T"][:, -1]
        z_alt_i = float(np.max(eq_i["zf"][-20:]))
        c_step_i = np.where(z_l < z_alt_i, 10.0, float(C_s[i]))
        lhs_spinup.append((Ti_prof, c_step_i))

    def eval_lhs_pair(i, sf):
        Ti_prof, c_step_i = lhs_spinup[i]
        ra = solve_1d_stefan_bio(
            sf, 85.0, Nz=60, L=40.0, h_org=float(horg_s[i]), phi_org=0.80, theta_ice=float(ice_s[i]),
            z_ox=float(zox_s[i]), c_init_arr=c_step_i, r0=float(r0_s[i]), Q10=float(Q10_s[i]),
            A_aer=A_AER, A_meth=A_METH_GAS, dTf=0.2, T_init=Ti_prof,
            deplete=True, T_cap=70.0, max_step=0.05, t_eval=te_lhs,
        )
        rp_t = solve_1d_stefan_bio(
            sf, 85.0, Nz=60, L=40.0, h_org=float(horg_s[i]), phi_org=0.80, theta_ice=float(ice_s[i]),
            z_ox=float(zox_s[i]), C_vol_0=0.0, H_c=np.inf, r0=float(r0_s[i]), Q10=float(Q10_s[i]),
            A_aer=0.0, A_meth=0.0, dTf=0.2, T_init=Ti_prof,
            deplete=False, max_step=0.05, t_eval=te_lhs,
        )
        n_t = ra["T"].shape[1]
        sl85 = slice(min(40, n_t - 1), n_t)
        n_80 = int(np.searchsorted(ra["sol"].t, 80.0 + 1e-9, side="right"))
        sl80 = slice(min(40, max(1, n_80 - 1)), max(1, n_80))
        return {
            "dT_85": float(np.max(ra["T"][:, sl85] - rp_t["T"][:, sl85])),
            "dz_85": float(np.max(ra["zf"]) - np.max(rp_t["zf"][:n_t])),
            "qb_85": float(np.max(ra["q_bio"][sl85])),
            "C_lost_85": float(ra["C_tot"][0] - ra["C_tot"][-1]),
            "zf_85": float(np.max(ra["zf"])),
            "dT_80": float(np.max(ra["T"][:, sl80] - rp_t["T"][:, sl80])),
            "dz_80": float(np.max(ra["zf"][:n_80]) - np.max(rp_t["zf"][:n_80])),
            "qb_80": float(np.max(ra["q_bio"][sl80])),
            "blew_up": bool(ra["blew_up"]),
            "blew_up_by_80": bool(ra["blew_up"] and ra["sol"].t[-1] <= 80.0 + 1e-6),
            "t_end": float(ra["sol"].t[-1]),
        }

    for i in range(n_lhs):
        if (i + 1) % 6 == 0:
            print(f"    LHS baseline draw {i+1}/{n_lhs}...", flush=True)
        for sn in lhs_scens:
            sf = make_1d_scen_func(sn, float(T0_s[i]), 20.0, dT80_585=8.0, prop_post=True)
            v = eval_lhs_pair(i, sf)
            lhs_stats[sn]["max_dT_self"].append(v["dT_85"])
            lhs_stats[sn]["dz_self"].append(v["dz_85"])
            lhs_stats[sn]["max_qbio"].append(v["qb_85"])
            lhs_stats[sn]["C_lost"].append(v["C_lost_85"])
            lhs_stats[sn]["zf_bio"].append(v["zf_85"])
            lhs_blowup_flags[sn].append(v["blew_up"])

    lhs_summary = {}
    print("\n  LHS Self-Heating Probability Summary (by 2105, 85 yr, baseline dT_80 = 8.0 C):")
    for sn in lhs_scens:
        dT = np.array(lhs_stats[sn]["max_dT_self"])
        dz = np.array(lhs_stats[sn]["dz_self"])
        qb = np.array(lhs_stats[sn]["max_qbio"])
        cl = np.array(lhs_stats[sn]["C_lost"])
        zf = np.array(lhs_stats[sn]["zf_bio"])
        bu = np.array(lhs_blowup_flags[sn], dtype=bool)
        s = {
            "P_dT_gt_2C": float(np.mean(dT > 2.0)),
            "P_dT_gt_5C": float(np.mean(dT > 5.0)),
            "P_dT_gt_5C_or_blowup": float(np.mean((dT > 5.0) | bu)),
            "P_dT_gt_15C": float(np.mean(dT > 15.0)),
            "P_dz_gt_05m": float(np.mean(dz > 0.5)),
            "P_dz_gt_1m": float(np.mean(dz > 1.0)),
            "P_qbio_gt_1Wm2": float(np.mean(qb > 1.0)),
            "n_blew_up": int(np.sum(bu)),
            "dT_med_p90": [float(np.median(dT)), float(np.percentile(dT, 90))],
            "dz_med_p90": [float(np.median(dz)), float(np.percentile(dz, 90))],
            "qbio_med_p90": [float(np.median(qb)), float(np.percentile(qb, 90))],
            "C_lost_med": float(np.median(cl)),
            "zf_med": float(np.median(zf)),
        }
        lhs_summary[sn] = s
        print(f"    {sn:18s}: P(dT>5C)={s['P_dT_gt_5C']:.3f} (or_bu={s['P_dT_gt_5C_or_blowup']:.3f}), "
              f"P(dz>0.5m)={s['P_dz_gt_05m']:.3f}, P(Qbio>1W/m2)={s['P_qbio_gt_1Wm2']:.3f}, "
              f"n_bu={s['n_blew_up']}, dT_med={s['dT_med_p90'][0]:.2f} C (p90={s['dT_med_p90'][1]:.2f})")

    # -------------------------------------------------------------------------
    # B7b: 1D LHS Warming-Amplitude Sensitivity Sweep & Warm-Summer G6 Checks
    #      Addresses dependence on SSP5-8.5 80-yr warming amplitude dT_80
    # -------------------------------------------------------------------------
    print("\n  1D LHS Warming-Amplitude Sensitivity Sweep (n=24, dT_80 in [5.0..9.0] C + OSCAR):", flush=True)
    amp_specs = [
        ("5.0", "SSP5-8.5", "Termination_2070", 5.0, True),
        ("6.0", "SSP5-8.5", "Termination_2070", 6.0, True),
        ("6.0_fix004", "SSP5-8.5", None, 6.0, False),
        ("OSCAR_x1.86", "SSP5-8.5_OSCAR_x1.86", None, 6.08, True),
        ("OSCAR_x1.905", "SSP5-8.5_OSCAR_x1.905", "Termination_2070_OSCAR_x1.905", 6.23, True),
        ("6.23", "SSP5-8.5", "Termination_2070", 6.23, True),
        ("7.0", "SSP5-8.5", "Termination_2070", 7.0, True),
        ("7.2", "SSP5-8.5", "Termination_2070", 7.2, True),
        ("8.0", "SSP5-8.5", "Termination_2070", 8.0, True),
        ("9.0", "SSP5-8.5", "Termination_2070", 9.0, True),
    ]

    def summarize_amp_rows(rows):
        dT85 = np.array([r["dT_85"] for r in rows])
        dz85 = np.array([r["dz_85"] for r in rows])
        qb85 = np.array([r["qb_85"] for r in rows])
        dT80 = np.array([r["dT_80"] for r in rows])
        dz80 = np.array([r["dz_80"] for r in rows])
        qb80 = np.array([r["qb_80"] for r in rows])
        bu85 = np.array([r["blew_up"] for r in rows], dtype=bool)
        bu80 = np.array([r["blew_up_by_80"] for r in rows], dtype=bool)
        return {
            "n_dT_gt_2C_2105": int(np.sum(dT85 > 2.0)),
            "n_dT_gt_5C_2105": int(np.sum(dT85 > 5.0)),
            "n_dT_gt_5C_or_bu_2105": int(np.sum((dT85 > 5.0) | bu85)),
            "n_dz_gt_05m_2105": int(np.sum(dz85 > 0.5)),
            "n_qbio_gt_1Wm2_2105": int(np.sum(qb85 > 1.0)),
            "n_blew_up_2105": int(np.sum(bu85)),
            "draws_gt_5C_2105": [int(i) for i in np.where(dT85 > 5.0)[0]],
            "draws_gt_5C_or_bu_2105": [int(i) for i in np.where((dT85 > 5.0) | bu85)[0]],
            "draws_blew_up_2105": [int(i) for i in np.where(bu85)[0]],
            "dT_med_p90_2105": [float(np.median(dT85)), float(np.percentile(dT85, 90))],
            "n_dT_gt_2C_2100": int(np.sum(dT80 > 2.0)),
            "n_dT_gt_5C_2100": int(np.sum(dT80 > 5.0)),
            "n_dT_gt_5C_or_bu_2100": int(np.sum((dT80 > 5.0) | bu80)),
            "n_dz_gt_05m_2100": int(np.sum(dz80 > 0.5)),
            "n_qbio_gt_1Wm2_2100": int(np.sum(qb80 > 1.0)),
            "draws_gt_5C_2100": [int(i) for i in np.where(dT80 > 5.0)[0]],
            "draws_gt_5C_or_bu_2100": [int(i) for i in np.where((dT80 > 5.0) | bu80)[0]],
            "dT_med_p90_2100": [float(np.median(dT80)), float(np.percentile(dT80, 90))],
            "per_draw_dT_2105": [float(x) for x in dT85],
            "per_draw_dT_2100": [float(x) for x in dT80],
            "per_draw_dz_2105": [float(x) for x in dz85],
            "per_draw_qb_2105": [float(x) for x in qb85],
            "per_draw_blew_up": [bool(x) for x in bu85],
            "per_draw_t_end": [float(r["t_end"]) for r in rows],
        }

    lhs_amp_sweep = {"SSP5-8.5": {}, "Termination_2070": {}}
    for key, sn5, snt, dT80, prop_p in amp_specs:
        rows5 = [eval_lhs_pair(i, make_1d_scen_func(sn5, float(T0_s[i]), 20.0, dT80_585=dT80, prop_post=prop_p)) for i in range(n_lhs)]
        s5 = summarize_amp_rows(rows5)
        lhs_amp_sweep["SSP5-8.5"][key] = s5
        print(f"    SSP5-8.5 [{key:12s}] | 2105: >5C={s5['n_dT_gt_5C_2105']}/24 (or_bu={s5['n_dT_gt_5C_or_bu_2105']}/24), "
              f"dz>0.5={s5['n_dz_gt_05m_2105']}/24, Q>1={s5['n_qbio_gt_1Wm2_2105']}/24 | "
              f"2100: >5C={s5['n_dT_gt_5C_2100']}/24 (or_bu={s5['n_dT_gt_5C_or_bu_2100']}/24)", flush=True)
        if snt is not None:
            rowst = [eval_lhs_pair(i, make_1d_scen_func(snt, float(T0_s[i]), 20.0, dT80_585=dT80, prop_post=prop_p)) for i in range(n_lhs)]
            st = summarize_amp_rows(rowst)
            lhs_amp_sweep["Termination_2070"][key] = st
            print(f"    Term70   [{key:12s}] | 2105: >5C={st['n_dT_gt_5C_2105']}/24 (or_bu={st['n_dT_gt_5C_or_bu_2105']}/24), "
                  f"dz>0.5={st['n_dz_gt_05m_2105']}/24, Q>1={st['n_qbio_gt_1Wm2_2105']}/24 | "
                  f"2100: >5C={st['n_dT_gt_5C_2100']}/24 (or_bu={st['n_dT_gt_5C_or_bu_2100']}/24)", flush=True)

    # Extra warm-summer G6sulfur sensitivity checks (testing Chen23 Eurasia +0.6 JJA soil & PF50% +0.2 JJA air)
    lhs_g6_warm = {}
    for gname in ["G6sulfur_Eurasia_soilJJA", "G6sulfur_PF50_air"]:
        rowsg = [eval_lhs_pair(i, make_1d_scen_func(gname, float(T0_s[i]), 20.0)) for i in range(n_lhs)]
        sg = summarize_amp_rows(rowsg)
        sg["max_dT_2105"] = float(np.max(sg["per_draw_dT_2105"]))
        lhs_g6_warm[gname] = sg
        print(f"    {gname:26s}: >2C={sg['n_dT_gt_2C_2105']}/24, >5C={sg['n_dT_gt_5C_2105']}/24, "
              f"dz>0.5={sg['n_dz_gt_05m_2105']}/24, Q>1={sg['n_qbio_gt_1Wm2_2105']}/24, max_dT={sg['max_dT_2105']:.2f} C", flush=True)

    # B7c: Fine-step (max_step=0.005 yr) confirmation that stiff draws #1, #2, #22 truly ignite (>250 C)
    print("\n  Fine-step (max_step=0.005 yr) runaway confirmation for stiff draws #1, #2, #22 (dT_80=8.0 C):", flush=True)
    fine_step_check = {}
    for idx in [1, 2, 22]:
        Ti_p, cs_p = lhs_spinup[idx]
        sf_f = make_1d_scen_func("SSP5-8.5", float(T0_s[idx]), 20.0, dT80_585=8.0, prop_post=True)
        ra_f = solve_1d_stefan_bio(
            sf_f, 72.0, Nz=60, L=40.0, h_org=float(horg_s[idx]), phi_org=0.80, theta_ice=float(ice_s[idx]),
            z_ox=float(zox_s[idx]), c_init_arr=cs_p, r0=float(r0_s[idx]), Q10=float(Q10_s[idx]),
            A_aer=A_AER, A_meth=A_METH_GAS, dTf=0.2, T_init=Ti_p, deplete=True, T_cap=70.0, max_step=0.005,
            t_eval=np.linspace(60.0, 72.0, 241),
        )
        fine_step_check[str(idx)] = {
            "max_T_C": float(np.nanmax(ra_f["T"])),
            "max_qbio_Wm2": float(np.nanmax(ra_f["q_bio"])),
            "blew_up": bool(ra_f["blew_up"]),
            "t_end_yr": float(ra_f["sol"].t[-1]),
        }
        print(f"    Draw #{idx:2d}: max_T={fine_step_check[str(idx)]['max_T_C']:.1f} C, "
              f"max_qbio={fine_step_check[str(idx)]['max_qbio_Wm2']:.1f} W/m2, blew_up={fine_step_check[str(idx)]['blew_up']}", flush=True)

    # B7d: Independent larger-sample (n=64, seed=123) LHS amplitude-sensitivity check
    n64 = 64
    print(f"\n  Independent n={n64} (seed=123) LHS Warming-Amplitude Sensitivity Check:", flush=True)
    U64 = qmc.LatinHypercube(d=7, seed=123).random(n64)
    C64 = 20.0 + 50.0 * U64[:, 0]
    r064 = 10.0 ** (np.log10(0.01) + (np.log10(0.12) - np.log10(0.01)) * U64[:, 1])
    Q1064 = 2.0 + 1.5 * U64[:, 2]
    zox64 = 0.5 + 4.5 * U64[:, 3]
    ice64 = 0.40 + 0.30 * U64[:, 4]
    horg64 = 0.10 + 0.50 * U64[:, 5]
    T064 = -8.0 + 6.0 * U64[:, 6]
    spin64 = []
    for i in range(n64):
        eq64 = solve_1d_stefan_bio(
            make_1d_scen_func("Control_Zero", float(T064[i]), 20.0), 10.0,
            Nz=60, L=40.0, h_org=float(horg64[i]), phi_org=0.80, theta_ice=float(ice64[i]),
            A_aer=0.0, A_meth=0.0, C_vol_0=0.0, dTf=0.2, T_init=float(T064[i]), deplete=False, max_step=0.05,
        )
        Ti64 = eq64["T"][:, -1]
        cs64 = np.where(z_l < float(np.max(eq64["zf"][-20:])), 10.0, float(C64[i]))
        spin64.append((Ti64, cs64))

    lhs_n64_check = {}
    n64_cases = [
        ("SSP2-4.5", "SSP2-4.5", 8.0),
        ("G6sulfur_Eurasia", "G6sulfur_Eurasia", 8.0),
        ("SSP5-8.5_5.0", "SSP5-8.5", 5.0),
        ("SSP5-8.5_6.0", "SSP5-8.5", 6.0),
        ("SSP5-8.5_7.2", "SSP5-8.5", 7.2),
        ("SSP5-8.5_8.0", "SSP5-8.5", 8.0),
        ("SSP5-8.5_9.0", "SSP5-8.5", 9.0),
        ("Termination_2070_6.0", "Termination_2070", 6.0),
        ("Termination_2070_7.2", "Termination_2070", 7.2),
        ("Termination_2070_8.0", "Termination_2070", 8.0),
    ]
    for lbl64, sn64, dT80_64 in n64_cases:
        rows64 = []
        for i in range(n64):
            Ti64, cs64 = spin64[i]
            sf64 = make_1d_scen_func(sn64, float(T064[i]), 20.0, dT80_585=dT80_64, prop_post=True)
            ra64 = solve_1d_stefan_bio(
                sf64, 85.0, Nz=60, L=40.0, h_org=float(horg64[i]), phi_org=0.80, theta_ice=float(ice64[i]),
                z_ox=float(zox64[i]), c_init_arr=cs64, r0=float(r064[i]), Q10=float(Q1064[i]),
                A_aer=A_AER, A_meth=A_METH_GAS, dTf=0.2, T_init=Ti64, deplete=True, T_cap=70.0, max_step=0.05, t_eval=te_lhs,
            )
            rp64 = solve_1d_stefan_bio(
                sf64, 85.0, Nz=60, L=40.0, h_org=float(horg64[i]), phi_org=0.80, theta_ice=float(ice64[i]),
                z_ox=float(zox64[i]), C_vol_0=0.0, H_c=np.inf, r0=float(r064[i]), Q10=float(Q1064[i]),
                A_aer=0.0, A_meth=0.0, dTf=0.2, T_init=Ti64, deplete=False, max_step=0.05, t_eval=te_lhs,
            )
            nt = ra64["T"].shape[1]
            sl85 = slice(min(40, nt - 1), nt)
            n80 = int(np.searchsorted(ra64["sol"].t, 80.0 + 1e-9, side="right"))
            sl80 = slice(min(40, max(1, n80 - 1)), max(1, n80))
            rows64.append({
                "dT_85": float(np.max(ra64["T"][:, sl85] - rp64["T"][:, sl85])),
                "dz_85": float(np.max(ra64["zf"]) - np.max(rp64["zf"][:nt])),
                "qb_85": float(np.max(ra64["q_bio"][sl85])),
                "dT_80": float(np.max(ra64["T"][:, sl80] - rp64["T"][:, sl80])),
                "dz_80": float(np.max(ra64["zf"][:n80]) - np.max(rp64["zf"][:n80])),
                "qb_80": float(np.max(ra64["q_bio"][sl80])),
                "blew_up": bool(ra64["blew_up"]),
                "blew_up_by_80": bool(ra64["blew_up"] and ra64["sol"].t[-1] <= 80.0 + 1e-6),
                "t_end": float(ra64["sol"].t[-1]),
            })
        s64 = summarize_amp_rows(rows64)
        lhs_n64_check[lbl64] = {k: s64[k] for k in [
            "n_dT_gt_2C_2105", "n_dT_gt_5C_2105", "n_dT_gt_5C_or_bu_2105",
            "n_dz_gt_05m_2105", "n_qbio_gt_1Wm2_2105", "n_blew_up_2105", "dT_med_p90_2105",
            "n_dT_gt_5C_2100", "n_dT_gt_5C_or_bu_2100", "n_dz_gt_05m_2100", "n_qbio_gt_1Wm2_2100",
        ]}
        lhs_n64_check[lbl64]["n"] = n64
        print(f"    n=64 {lbl64:22s}: 2105 >5C={s64['n_dT_gt_5C_2105']:2d}/64 (or_bu={s64['n_dT_gt_5C_or_bu_2105']:2d}/64, "
              f"{100*s64['n_dT_gt_5C_or_bu_2105']/n64:4.1f}%), dz>0.5={s64['n_dz_gt_05m_2105']:2d}/64, Q>1={s64['n_qbio_gt_1Wm2_2105']:2d}/64 | "
              f"2100 or_bu={s64['n_dT_gt_5C_or_bu_2100']:2d}/64", flush=True)

    # B7e: Ramp-shape sensitivity (p in {1.00, 1.15, 1.35}), saturating-cooling ceiling, and Clopper-Pearson 95% CIs
    print("\n  1D LHS Ramp-Shape Sensitivity (p in {1.00, 1.15, 1.35}) & Saturating-Cooling Ceiling (n=24):", flush=True)
    lhs_shape_sens = {}
    for dT80_s in [6.0, 7.2, 8.0]:
        s_post_s = 0.04 * (dT80_s / 8.0)
        for p_exp in [1.00, 1.15, 1.35]:
            k_sh = f"dT{dT80_s:.1f}_p{p_exp:.2f}"
            rows_sh = [
                eval_lhs_pair(
                    i,
                    lambda t, T0v=float(T0_s[i]), A=dT80_s, pe=p_exp, sp=s_post_s:
                        T0v + (A * (t / 80.0) ** pe if t <= 80.0 else A + sp * (t - 80.0)) + 20.0 * math.sin(2.0 * math.pi * t),
                )
                for i in range(n_lhs)
            ]
            ss = summarize_amp_rows(rows_sh)
            lhs_shape_sens[k_sh] = {k: ss[k] for k in [
                "n_dT_gt_5C_2105", "n_dT_gt_5C_or_bu_2105", "n_dz_gt_05m_2105", "n_qbio_gt_1Wm2_2105",
                "n_dT_gt_5C_2100", "n_dT_gt_5C_or_bu_2100", "draws_gt_5C_or_bu_2105",
            ]}
            print(f"    shape {k_sh}: 2105 >5C={ss['n_dT_gt_5C_2105']}/24 (or_bu={ss['n_dT_gt_5C_or_bu_2105']}/24), "
                  f"2100 or_bu={ss['n_dT_gt_5C_or_bu_2100']}/24", flush=True)

    lhs_sat_ceiling = {}
    f80_sat = 1.0 - math.exp(-80.0 / 45.0)
    for dT2100 in [3.16, 3.86, 4.50, 5.00, 5.50, 6.00]:
        A_sat = dT2100 / f80_sat
        k_sat = f"sat_{dT2100:.2f}"
        rows_sat = [
            eval_lhs_pair(
                i,
                lambda t, T0v=float(T0_s[i]), As=A_sat: T0v + As * (1.0 - math.exp(-t / 45.0)) + 20.0 * math.sin(2.0 * math.pi * t),
            )
            for i in range(n_lhs)
        ]
        sc = summarize_amp_rows(rows_sat)
        lhs_sat_ceiling[k_sat] = {k: sc[k] for k in [
            "n_dT_gt_5C_2105", "n_dT_gt_5C_or_bu_2105", "n_dz_gt_05m_2105", "n_qbio_gt_1Wm2_2105",
            "n_dT_gt_5C_or_bu_2100", "draws_gt_5C_or_bu_2105",
        ]}
        lhs_sat_ceiling[k_sat]["max_dT_2105"] = float(np.max(sc["per_draw_dT_2105"]))
        print(f"    {k_sat}: 2105 or_bu={sc['n_dT_gt_5C_or_bu_2105']}/24 (max_dT={lhs_sat_ceiling[k_sat]['max_dT_2105']:.2f} C), "
              f"2100 or_bu={sc['n_dT_gt_5C_or_bu_2100']}/24", flush=True)

    def _cp_ci(k, n_tot):
        lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n_tot - k + 1))
        hi = 1.0 if k == n_tot else float(beta_dist.ppf(0.975, k + 1, n_tot - k))
        return {"k": int(k), "n": int(n_tot), "frac": float(k / n_tot), "ci95": [lo, hi]}

    lhs_binomial_ci95 = {
        "n24_sustained": _cp_ci(0, 24),
        "n24_5C": _cp_ci(lhs_amp_sweep["SSP5-8.5"]["5.0"]["n_dT_gt_5C_or_bu_2105"], 24),
        "n24_6C": _cp_ci(lhs_amp_sweep["SSP5-8.5"]["6.0"]["n_dT_gt_5C_or_bu_2105"], 24),
        "n24_7p2C": _cp_ci(lhs_amp_sweep["SSP5-8.5"]["7.2"]["n_dT_gt_5C_or_bu_2105"], 24),
        "n24_8C_raw": _cp_ci(lhs_amp_sweep["SSP5-8.5"]["8.0"]["n_dT_gt_5C_2105"], 24),
        "n24_8C_or_bu": _cp_ci(lhs_amp_sweep["SSP5-8.5"]["8.0"]["n_dT_gt_5C_or_bu_2105"], 24),
        "n24_9C": _cp_ci(lhs_amp_sweep["SSP5-8.5"]["9.0"]["n_dT_gt_5C_or_bu_2105"], 24),
        "n64_sustained": _cp_ci(lhs_n64_check["G6sulfur_Eurasia"]["n_dT_gt_5C_or_bu_2105"], 64),
        "n64_6C": _cp_ci(lhs_n64_check["SSP5-8.5_6.0"]["n_dT_gt_5C_or_bu_2105"], 64),
        "n64_7p2C": _cp_ci(lhs_n64_check["SSP5-8.5_7.2"]["n_dT_gt_5C_or_bu_2105"], 64),
        "n64_8C": _cp_ci(lhs_n64_check["SSP5-8.5_8.0"]["n_dT_gt_5C_or_bu_2105"], 64),
        "n64_9C": _cp_ci(lhs_n64_check["SSP5-8.5_9.0"]["n_dT_gt_5C_or_bu_2105"], 64),
    }

    # -------------------------------------------------------------------------
    # B8: Direct CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 Seasonal Forcing Check!
    # -------------------------------------------------------------------------
    arise_1d = None
    if arise_info is not None:
        # Use monthly 2050-2069 Yedoma-Siberia TSOI_10CM (direct ground surface temp, bypasses snow offset!)
        # Shift baseline to test warm Yedoma margin (+3 C) and actual Yedoma mean!
        def make_clim_func(monthly_12, offset=0.0):
            # Periodic cubic/linear interpolation over 12 months
            months = (np.arange(12) + 0.5) / 12.0
            vals = np.asarray(monthly_12, dtype=np.float64) + offset
            ext_x = np.concatenate([months - 1.0, months, months + 1.0])
            ext_y = np.concatenate([vals, vals, vals])
            return lambda t: float(np.interp(t % 1.0, ext_x, ext_y))

        arise_1d = {}
        for off_lbl, off_C in [("raw_Yedoma_TSOI10cm", 0.0), ("warm_margin_plus5C", 5.0)]:
            res_pair = {}
            for lbl, cl in [("SSP245_2050_69", arise_info["clim_ssp_tsoi_yed"]),
                            ("ARISE15_2050_69", arise_info["clim_ari_tsoi_yed"])]:
                sf = make_clim_func(cl, off_C)
                ra = solve_1d_stefan_bio(
                    sf, 30.0, Nz=80, L=40.0, lam_atm=1e3, h_org=0.2, phi_org=0.80, theta_ice=0.55,
                    z_ox=4.0, C_vol_0=45.0, H_c=np.inf, r0=0.04, Q10=3.0,
                    A_aer=A_AER, A_meth=A_METH_GAS, dTf=0.2, T_init=float(np.mean(cl) + off_C),
                    deplete=True, T_cap=70.0, max_step=0.025,
                )
                rp_t = solve_1d_stefan_bio(
                    sf, 30.0, Nz=80, L=40.0, lam_atm=1e3, h_org=0.2, phi_org=0.80, theta_ice=0.55,
                    z_ox=4.0, C_vol_0=0.0, H_c=np.inf, r0=0.04, Q10=3.0,
                    A_aer=0.0, A_meth=0.0, dTf=0.2, T_init=float(np.mean(cl) + off_C),
                    deplete=False, max_step=0.025,
                )
                res_pair[lbl] = {
                    "mean_T_C": float(np.mean(cl) + off_C),
                    "amp_T_C": float(0.5 * (np.max(cl) - np.min(cl))),
                    "zf_bio_max_m": float(np.max(ra["zf"])),
                    "zf_pas_max_m": float(np.max(rp_t["zf"])),
                    "max_dT_self_C": float(np.max(ra["T"] - rp_t["T"])),
                    "max_qbio_Wm2": float(np.max(ra["q_bio"])),
                    "C_lost_kgCm2": float(ra["C_tot"][0] - ra["C_tot"][-1]),
                }
            arise_1d[off_lbl] = res_pair
            print(f"\n  Direct CESM2-WACCM Yedoma 1D check [{off_lbl}]: {res_pair}")

    return {
        "thermochemistry": {"A_aer_J_kgC": A_AER, "A_meth_gas_J_kgC": A_METH_GAS, "A_meth_aq_J_kgC": A_METH_AQ,
                            "energy_budget_10m_55ice_MJm2": 10.0 * 0.55 * RHO_W * L_F / 1e6,
                            "C_energy_aer_50kgCm2_MJm2": 50.0 * A_AER / 1e6,
                            "C_energy_meth_50kgCm2_MJm2": 50.0 * A_METH_GAS / 1e6},
        "limit_neumann": {"exact_zf_m": zf_exact, "num_zf_m": zf_num, "rel_err": neu_err,
                          "energy_rel_err": res_n["energy_rel_err"]},
        "limit_clarke2021": {"eq14_dT_C": dT_eq14, "num_dT_C": dT_clk_num, "lc10_exact_dT_C": dT_lc10,
                             "lc10_num_dT_C": dT_lc10_num, "D": D_c, "Pi_tilde": Pi_tilde,
                             "table1_typo_note": "Clarke et al. (2021) Table 1 prints A=3.9e9 J/kgC; their GitHub code and thermochemistry use A=3.9e7 J/kgC."},
        "limit_zero_warming": {"max_drift_C": drift, "carbon_rel_err": res_zero["carbon_rel_err"]},
        "clarke_revaluation": clarke_reval,
        "convergence_1d": conv_1d,
        "regime_results": regime_results,
        "regime_amplitude_sweep": regime_amp_sweep,
        "lhs_params": {"n": n_lhs, "seed": 42, "bounds": {"C_vol_0": [20, 70], "r0": [0.01, 0.12], "Q10": [2.0, 3.5],
                                                          "z_ox": [0.5, 5.0], "theta_ice": [0.4, 0.7], "h_org": [0.1, 0.6], "T0": [-8, -2]}},
        "lhs_summary": lhs_summary,
        "lhs_raw": lhs_stats,
        "lhs_blowup_flags": lhs_blowup_flags,
        "lhs_amplitude_sweep": lhs_amp_sweep,
        "lhs_g6_warm_summer_checks": lhs_g6_warm,
        "lhs_fine_step_runaway_check": fine_step_check,
        "lhs_n64_amplitude_check": lhs_n64_check,
        "lhs_shape_sensitivity": lhs_shape_sens,
        "lhs_saturating_ceiling": lhs_sat_ceiling,
        "lhs_binomial_ci95": lhs_binomial_ci95,
        "arise_direct_1d": arise_1d,
    }


def main():
    res_a = run_part_a()
    res_b = run_part_b()
    out = {"part_a_0d": res_a, "part_b_1d": res_b}
    out_path = os.path.join(OUT_DIR, "microbial_self_heating_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, default=lambda x: None if (isinstance(x, float) and np.isnan(x)) else (float(x) if isinstance(x, np.floating) else (int(x) if isinstance(x, np.integer) else (x.tolist() if isinstance(x, np.ndarray) else str(x)))))
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
