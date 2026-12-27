#!/usr/bin/env python3
"""
Clean, overflow-free Stage 1b solver for PC-006548:
  (A) Exact rescaled PDE solution of Eq. (eqn:qlFlowPerturbed) of arXiv:2605.05445v2:
        d_G q - d_ell q + (e^{-ell/eps}/eps) q = 2 Q(eps) (P_s * q),
        Q(eps|G) = int_{-inf}^{inf} (e^{-ell/eps}/eps) q(ell|G) d_ell,
      via exact exponential rescaling r(ell, G) = exp(-a*(ell+G)) * q(ell, G) / c
      (a = 1 - theta0), eliminating FFT roundoff leakage across 10^50+ dynamic range!
      Includes:
        - ell_max, dl, dG convergence checks
        - eps -> 0 limit check (comparing true theta_c(eps) vs Appendix A's c * A_eps!)
        - qualitative comparison against Eq. (eq:solution_functional)
        - fine critical-scaling sweep with AIC/BIC comparison of power_wc,
          heuristic_sqrtlog, std_BKT, and power_Gamma.
  (B) Exact test of Eq. (eqn:gsol) / Eq. (eq:theta_funct1) and Appendix A:
        - Toy shift PDE d_G q - d_ell q + delta(ell) q(0) = 2 q(0) [q(ell-alpha) - q(ell)]
          comparing alpha -> 0 (steady state c/(1+2*c*alpha)) vs Eq. (eqn:gsol) (alpha=+inf).
        - Non-commuting limit check of f(eps|G) = 2(E[c^{1/eps}] + E[|s|^{1/eps}] - 1):
          eps -> 0 at fixed w gives -2, while w -> 0 at fixed eps gives
          -2*sqrt(2*pi/eps)*(w/W) + O(eps*(w/W)*2^{-1/(2*eps)}).
        - Exact Eq. (eqn:qlFlow) (eps = 0, P_c = delta, exact finite-w P_s) with q(ell,0)=c*exp(a*ell)*1_{ell>=0},
          comparing directly against Eq. (eqn:gsol) and testing whether Eq. (eqn:qlFlow) itself
          exhibits a finite-Gamma runaway for theta0 <= 0 and theta0 > 0!
        - Also checks Eq. (eqn:qlFlow) with exact finite-w P_c (width ell_c ~ w^2/W^2) vs P_c=delta
          analytically and at small ell_c.
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import least_squares

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from analyze_flows import fit_critical_models


def exact_A_eps(eps, w0=1.0, W=1.0):
    """Exact Appendix A prefactor A_eps = lim_{w->0} (2/w) E[|s|^{1/eps}] * w0."""
    # For triangular p_{|omega|}(om) = (2/W)(1 - om/W),
    # near s = 1/sqrt(2): |omega| ~ 4*sqrt(2)*w*(1/sqrt(2) - s) => P_s(1/sqrt(2)) = (8*sqrt(2)/W)*w.
    # Exact integral over small-w density P_s(s)/w = (2/W) * (1 + 2s^2 - ...) -> exact Jacobian:
    # om(s) = w * (1 - 2s^2) / (s * sqrt(1 - s^2)), |d(om)/ds| = w * (1 - 2s^2 + 2s^4) / (s^2*(1-s^2)^(3/2)).
    # At s=1/sqrt(2): (1 - 1 + 0.5) / (0.5 * 0.5^1.5) = 0.5 / (0.5 / 2^1.5) = 4*sqrt(2). Matches!
    s_grid = np.linspace(1e-6, 1.0 / math.sqrt(2.0), 8000)
    jac = (1.0 - 2.0 * s_grid**2 + 2.0 * s_grid**4) / (s_grid**2 * (1.0 - s_grid**2) ** 1.5)
    # p_{|omega|}(0) = 2 / W, so P_s(s)/w = (2/W)*jac; f(eps) = 2 * E[|s|^{1/eps}] = A_eps * exp(-G)
    A_int = 2.0 * (2.0 * w0 / W) * float(np.trapezoid((s_grid ** (1.0 / eps)) * jac, s_grid))
    # Leading Laplace approximation from Appendix A line 1152:
    # 2 * [2 * eps * (2^{-1/(2*eps)}) * P_s(1/sqrt(2))] = 2 * 2 * eps * 2^{-1/(2eps)} * (8*sqrt(2)*w0/W)
    A_lap = 2.0 * eps * (2.0 ** (-0.5 / eps)) * (8.0 * math.sqrt(2.0) * w0 / W)
    # Wait: check factor of 2 in Laplace of int_0^{1/sqrt(2)} s^{1/eps} ds:
    #   s^{1/eps} = 2^{-1/(2eps)} * exp(- (sqrt(2)/eps) * (1/sqrt(2) - s))
    #   integral = 2^{-1/(2eps)} * eps / sqrt(2)!
    #   times P_s(1/sqrt(2)) = (8*sqrt(2)*w0/W) -> 8 * eps * (w0/W) * 2^{-1/(2eps)}
    #   times 2 (from f(eps) = 2 E[|s|^{1/eps}]) -> 16 * eps * (w0/W) * 2^{-1/(2eps)}!
    A_lap_exact = 2.0 * (8.0 * math.sqrt(2.0) * w0 / W) * (eps / math.sqrt(2.0)) * (2.0 ** (-0.5 / eps))
    return A_int, A_lap_exact


def ps_mass_vector(N_p, dl, w, W, a):
    """Exact bin masses int_{j*dl}^{(j+1)*dl} e^{-a*u} P_s(u | w, W) du using bin midpoint factor."""
    ell_s_min = 0.5 * math.log(2.0)
    edges = np.arange(N_p + 1, dtype=float) * dl
    s_e = np.exp(-edges)
    denom = np.maximum(s_e * np.sqrt(np.maximum(1.0 - s_e**2, 1e-30)), 1e-30)
    om_e = np.where(edges > ell_s_min, w * (1.0 - 2.0 * s_e**2) / denom, 0.0)
    om_clip = np.clip(om_e / W, 0.0, 1.0)
    cdf_e = 2.0 * om_clip - om_clip**2
    ps_mass = np.maximum(cdf_e[1:] - cdf_e[:-1], 0.0)
    if a != 0.0:
        # Factor exp(-a*u) at exact geometric/arithmetic bin midpoint
        u_mid = (np.arange(N_p, dtype=float) + 0.5) * dl
        # For bin straddling ell_s_min, use midpoint of [ell_s_min, (j+1)*dl]
        lo = np.maximum(edges[:-1], ell_s_min)
        hi = np.maximum(edges[1:], ell_s_min)
        u_mid = 0.5 * (lo + hi)
        ps_mass = ps_mass * np.exp(-a * u_mid)
    return ps_mass


def solve_perturbed_rescaled(theta0, c=0.05, eps=0.25, w0=0.2, W=1.0,
                             ell_max=100.0, dl=0.05, Gamma_max=100.0,
                             cfl=0.35, div_thr=1e4, exact_pc=False, record_every=0.5,
                             return_series=False):
    """Overflow-free rescaled solver for Eq. (eqn:qlFlowPerturbed).
    Variables: a = 1 - theta0, r(ell, G) = exp(-a*(ell+G)) * q_tilde(ell, G) / c.
    Requires eps * a < 1 so Q(eps) integral converges!
    IC: q_tilde(ell, 0) = c * exp(a*ell) * 1_{ell >= 0} => r(ell, 0) = 1_{ell >= 0}.
    Note: ell is extended to negative values? With q(ell,0)=0 for ell<0 and P_s supported on
    ell_s >= 0.3466, does q(ell<0, G) remain identically 0?
    Check: for ell < 0, d_G q = d_ell q - dec*q + 2*Q*(P_s*q). At G=0, q(ell<0)=0 and
    (P_s*q)(ell<0)=0; characteristics move LEFT (d ell / d G = -1), so positive mass from ell>=0
    DOES advect into ell < 0 when dec_w is finite (eps > 0)!
    WAIT: verify this! Yes! In Eq. (eqn:qlFlowPerturbed), n_dec is smooth, NOT delta(ell), so
    q_tilde(ell < 0, G) becomes strictly positive (decayed by exp(-exp(-ell/eps))), contributing
    to Q(eps|G) = int_{-inf}^{inf} (e^{-ell/eps}/eps) q_tilde(ell|G) d_ell!
    We include ell in [ell_min, ell_max] with ell_min chosen so exp(ell_min/eps) is negligible
    (e.g. ell_min = -4.0 * eps, capped at >= -3.0, and check convergence!).
    """
    a = 1.0 - theta0
    assert a * eps < 0.99, f"Need a*eps < 1, got {a*eps}"
    ell_min = max(-3.0, -6.0 * eps)
    # Snap ell=0 onto grid edge
    n_neg = max(4, int(math.ceil(-ell_min / dl)))
    ell_min = -n_neg * dl
    n_pos = int(math.ceil(ell_max / dl))
    ell = (np.arange(n_neg + n_pos, dtype=float) - n_neg) * dl
    N_tot = len(ell)
    r = np.where(ell >= 0.0, 1.0, 0.0).astype(float)

    # Exact integral weight for Q(eps|G) = c * exp(a*G) * int (1/eps)*exp((a - 1/eps)*ell) * r(ell) d_ell
    # Use exact bin-averaged integral over [ell[i], ell[i+1]] (wait: r=1 on ell>=0 => exact integral is 1/(1 - a*eps)!)
    b = 1.0 / eps - a  # > 0
    # Trapezoid/midpoint weights on each cell [ell[i], ell[i]+dl]:
    # int_{e}^{e+dl} (1/eps) e^{-b u} du = (1 / (eps*b)) * e^{-b e} * (1 - e^{-b dl})
    w_q = (1.0 / (eps * b)) * np.exp(np.clip(-b * ell, -700.0, 200.0)) * (1.0 - math.exp(-b * dl))
    # Cap huge negative-ell weights cleanly (r starts 0 there and dec_w kills mass advecting left)
    dec_w = np.exp(np.clip(-ell / eps, -700.0, 200.0)) / eps
    # Exact check at G=0: sum(w_q[n_neg:]) should equal 1/(1 - a*eps)
    # Note: for Appendix A's small-eps Q(eps) ~ q(0), c/(1 - a*eps) is the exact value at G=0!

    # Note on exact_pc: if True, include (P_c - delta)*r (using P_c on same dl grid)
    dG = cfl * dl
    L_fft = 1 << (2 * N_tot - 1).bit_length()

    def build_kernel_rfft(w):
        ps_m = ps_mass_vector(N_tot, dl, w, W, a)
        if not exact_pc:
            return np.fft.rfft(ps_m, L_fft), None
        # P_c mass on [j*dl, (j+1)*dl]: c = cos(eta/2) in [1/sqrt(2), 1) => ell_c in (0, 0.5*log 2]
        # om(c) = w * (2c^2 - 1) / (c * sqrt(1 - c^2))
        edges = np.arange(N_tot + 1, dtype=float) * dl
        ell_s_min = 0.5 * math.log(2.0)
        c_e = np.exp(-edges)
        den = np.maximum(c_e * np.sqrt(np.maximum(1.0 - c_e**2, 1e-30)), 1e-30)
        # As ell_c increases from 0 to ell_s_min, c decreases from 1 to 1/sqrt(2), |omega| DECREASES from inf to 0!
        om_e = np.where((edges > 0.0) & (edges < ell_s_min), w * (2.0 * c_e**2 - 1.0) / den,
                        np.where(edges <= 0.0, 1e30, 0.0))
        om_clip = np.clip(om_e / W, 0.0, 1.0)
        cdf_e = 2.0 * om_clip - om_clip**2
        pc_m = np.maximum(cdf_e[:-1] - cdf_e[1:], 0.0)
        u_mid = np.minimum((np.arange(N_tot, dtype=float) + 0.5) * dl, ell_s_min)
        pc_m = pc_m * np.exp(-a * u_mid)
        return np.fft.rfft(ps_m, L_fft), np.fft.rfft(pc_m, L_fft)

    G = 0.0
    next_rec = 0.0
    Gs = []
    Qs = []
    r0s = []
    diverged = False
    G_div = None
    G_th_m2 = None
    # Note: Q_fac = c * exp(a * G) overflows if a*G > 700, so track log_Q = log(c) + a*G + log(q_int)!
    # Wait: the PDE for r uses Q(eps|G) = c * exp(a*G) * q_int, which IS finite as long as q_int * exp(a*G)
    # is balanced by ps_m ~ w = w0 * exp(-G)!
    # WHOA! CHECK THAT!
    #   Q(eps|G) * ps_m ~ [c * exp(a*G) * q_int] * [w0 * exp(-G)] = c * w0 * exp(-theta0 * G) * q_int!
    #   SO FACTOR exp(a*G) INTO Q AND exp(-G) INTO ps_m!!
    #   That way, EVEN FOR theta0 = 0.01 AND Gamma_max = 1000 (where exp(a*G) = exp(990) overflows!),
    #   exp(-theta0 * G) * ps_scaled NEVER OVERFLOWS!!
    # Compute ps_m / w = w-independent shape for omega <= W/w -> exact overflow-free product!
    ps_factor = 2.0 * c * w0

    # Precompute static grid arrays for fast FFT kernel construction
    ell_s_min = 0.5 * math.log(2.0)
    edges = np.arange(N_tot + 1, dtype=float) * dl
    s_e = np.exp(-edges)
    denom_s = np.maximum(s_e * np.sqrt(np.maximum(1.0 - s_e**2, 1e-300)), 1e-300)
    x_e_s = np.where(edges > ell_s_min, (w0 / W) * (1.0 - 2.0 * s_e**2) / denom_s, 0.0)
    lo_s = np.maximum(edges[:-1], ell_s_min)
    hi_s = np.maximum(edges[1:], ell_s_min)
    exp_a_s = np.exp(-a * 0.5 * (lo_s + hi_s)) if a != 0.0 else np.ones(N_tot, dtype=float)
    if exact_pc:
        c_e = np.exp(-edges)
        den_c = np.maximum(c_e * np.sqrt(np.maximum(1.0 - c_e**2, 1e-30)), 1e-30)
        x_e_c = np.where((edges > 0.0) & (edges < ell_s_min), (w0 / W) * (2.0 * c_e**2 - 1.0) / den_c,
                         np.where(edges <= 0.0, 1e30, 0.0))
        exp_a_c = np.exp(-a * np.minimum((np.arange(N_tot, dtype=float) + 0.5) * dl, ell_s_min)) if a != 0.0 else np.ones(N_tot, dtype=float)

    def step_rhs(r_cur, G_cur):
        q_int = float(np.dot(w_q, r_cur))
        eG = math.exp(-G_cur)
        u_e = np.minimum(x_e_s * eG, 1.0)
        cdf_e = 2.0 * u_e - u_e * u_e
        ps_m = np.maximum(cdf_e[1:] - cdf_e[:-1], 0.0) * exp_a_s
        if a * G_cur < 200.0:
            kern = ps_m * (2.0 * c * math.exp(a * G_cur) * q_int)
        else:
            kern = (ps_m * math.exp(G_cur)) * (2.0 * c * math.exp(-theta0 * G_cur) * q_int)
        conv = np.fft.irfft(np.fft.rfft(r_cur, L_fft) * np.fft.rfft(kern, L_fft), L_fft)[:N_tot]
        if exact_pc:
            oc_clip = np.minimum(x_e_c * eG, 1.0)
            cdf_c = 2.0 * oc_clip - oc_clip * oc_clip
            pc_m = np.maximum(cdf_c[:-1] - cdf_c[1:], 0.0) * exp_a_c
            pc_conv = np.fft.irfft(np.fft.rfft(r_cur, L_fft) * np.fft.rfft(pc_m, L_fft), L_fft)[:N_tot]
            Q_eff = 2.0 * c * math.exp(min(a * G_cur, 650.0)) * q_int
            conv = conv + Q_eff * (pc_conv - r_cur)
        return conv, q_int

    # Semi-implicit upwind step (first-order in G, strictly positive and unconditionally stable for stiff dec_w)
    # Wait: verify accuracy with cfl halved (0.35 vs 0.175) and dl halved!
    # For ell < 0 where dec_w is HUGE, semi-implicit (1 + dG*dec_w) avoids blowup cleanly.
    inv_denom = 1.0 / (1.0 + dG * dec_w)
    n_steps = int(math.ceil(Gamma_max / dG))
    th_prev = theta0
    q_int_init = float(np.dot(w_q, r))
    logQ_prev = math.log(c * q_int_init)
    G_prev = 0.0
    th_end = theta0
    G_th_neg = None

    for step in range(n_steps + 1):
        q_int = float(np.dot(w_q, r))
        # Guard against blowup
        if not np.isfinite(q_int) or q_int > div_thr * q_int_init:
            diverged = True
            G_div = G
            break
        if G >= next_rec or step == 0:
            logQ = math.log(c * max(q_int, 1e-300)) + a * G
            if step > 0:
                th_cur = 1.0 - (logQ - logQ_prev) / max(G - G_prev, 1e-30)
                th_end = th_cur
                if G_th_neg is None and th_cur < 0.0 and G > 1.0:
                    G_th_neg = G
                if G_th_m2 is None and th_cur < -2.0 and G > 1.0:
                    G_th_m2 = G
            if return_series:
                Gs.append(G)
                Qs.append(logQ)
                r0s.append(float(r[n_neg]))
            logQ_prev = logQ
            G_prev = G
            next_rec = G + record_every
        if step == n_steps:
            break
        conv, _ = step_rhs(r, G)
        # Upwind +d_ell r: (r[i+1] - r[i]) / dl, with exact far-field BC r[right] = 1.0!
        dr_dl = np.empty_like(r)
        dr_dl[:-1] = (r[1:] - r[:-1]) / dl
        dr_dl[-1] = (1.0 - r[-1]) / dl
        r_new = (r + dG * (dr_dl + conv)) * inv_denom
        # Check for extreme runaway even before next_rec
        r = np.maximum(r_new, 0.0)
        G += dG

    res = {
        "theta0": theta0, "c": c, "eps": eps, "w0": w0, "W": W,
        "dl": dl, "ell_max": ell_max, "ell_min": ell_min, "Gamma_max": Gamma_max,
        "diverged": diverged, "G_div": G_div, "G_th_neg": G_th_neg, "G_th_m2": G_th_m2,
        "theta_end": float(th_end), "r_int_ratio_end": float(np.dot(w_q, r) / q_int_init),
        "exact_pc": exact_pc,
    }
    if return_series:
        res["Gammas"] = Gs
        res["logQs"] = Qs
        res["r0s"] = r0s
    return res


def solve_toy_shift_pde(alpha=0.2, c=0.5, G_max=2.0, dl=0.002):
    """Exact upwind solution of d_G q - d_ell q + delta(ell) q(0) = 2 q(0) [q(ell-alpha) - q(ell)]
    with q(ell, 0) = c * 1_{ell >= 0}.
    Exact steady-state as G -> inf (for small alpha): q(0) -> c * exp(-2*q(0)*alpha),
    whereas Eq. (eqn:gsol) predicts c / (1 + 2*c*G) (exact only for alpha = +inf!).
    """
    n_ell = int(math.ceil((G_max + 2.0) / dl))
    q = np.full(n_ell, c, dtype=float)
    shift = max(1, int(round(alpha / dl)))
    dG = 0.4 * dl
    G = 0.0
    while G < G_max - 1e-12:
        dt = min(dG, G_max - G)
        q0 = q[0]
        q_sh = np.zeros_like(q)
        if shift < n_ell:
            q_sh[shift:] = q[:-shift]
        dq_dl = np.empty_like(q)
        dq_dl[:-1] = (q[1:] - q[:-1]) / dl
        dq_dl[-1] = 0.0
        q = q + dt * (dq_dl + 2.0 * q0 * (q_sh - q))
        G += dt
    # Solve exact fixed-point q_ss = c * exp(-2 * q_ss * alpha)
    q_ss = c
    for _ in range(100):
        q_ss = c * math.exp(-2.0 * q_ss * alpha)
    return {
        "alpha": alpha, "c": c, "G_max": G_max, "dl": dl,
        "q0_pde": float(q[0]),
        "q0_steady_exact": q_ss,
        "q0_approx_c_over_1p2ca": c / (1.0 + 2.0 * c * alpha),
        "q0_eq_gsol": c / (1.0 + 2.0 * c * G_max),
    }


def solve_exact_qlFlow_eps0(theta0, c=0.05, w0=0.2, W=1.0, G_max=40.0, dl=0.025,
                            ell_max=50.0, include_pc_delta=True):
    """Exact eps=0 solver for Eq. (eqn:qlFlow) with P_c = delta(ell) (zero boundary layer loss,
    exact small-angle limit of Eq. eqn:qlFlow) and exact finite-w P_s(ell_s | w, W).
    Wait: compare directly against Eq. (eqn:gsol) = c*exp(a*G) / (1 + 2*c*(exp(a*G)-1)/a).
    """
    a = 1.0 - theta0
    N_p = int(math.ceil(ell_max / dl))
    r = np.ones(N_p, dtype=float) # q(ell,G) = c*exp(a*(ell+G))*r(ell,G), supported on ell>=0
    dG = 0.35 * dl
    L_fft = 1 << (2 * N_p - 1).bit_length()
    G = 0.0
    G_div = None
    diverged = False
    G_samp = [0.0, 2.0, 5.0, 10.0, 20.0, 30.0]
    samples = {}
    while G < G_max - 1e-12:
        r0 = float(r[0])
        if not np.isfinite(r0) or r0 > 1e4:
            diverged = True
            G_div = G
            break
        for gs in G_samp:
            if gs not in samples and G >= gs:
                gsol_r = 1.0 / (1.0 + 2.0 * c * (math.exp(a * G) - 1.0) / a) if abs(a) > 1e-9 else 1.0 / (1.0 + 2.0 * c * G)
                samples[gs] = {"G": G, "r0_pde": r0, "r0_eq_gsol": gsol_r}
        dt = min(dG, G_max - G)
        ps_m = ps_mass_vector(N_p, dl, w0 * math.exp(-G), W, a)
        if include_pc_delta:
            # P_c = delta => (P_c - delta)*q = 0, leaving +2*q(0)*(P_s*q)!
            loss = 0.0
        else:
            # Drop P_c completely (i.e. f(0) = -2 + 2*P_s!)
            loss = 2.0 * c * math.exp(a * G) * r0
        conv = np.fft.irfft(np.fft.rfft(r, L_fft) * np.fft.rfft(ps_m, L_fft), L_fft)[:N_p]
        q0_fac = 2.0 * c * math.exp(a * G) * r0
        dr_dl = np.empty_like(r)
        dr_dl[:-1] = (r[1:] - r[:-1]) / dl
        dr_dl[-1] = (1.0 - r[-1]) / dl
        r = np.maximum(r + dt * (dr_dl + q0_fac * conv - loss * r), 0.0)
        G += dt
    return {
        "theta0": theta0, "c": c, "w0": w0, "W": W, "dl": dl,
        "include_pc_delta": include_pc_delta,
        "diverged": diverged, "G_div": G_div, "r0_final": float(r[0]),
        "G_final": G, "samples": samples,
    }


def check_noncommuting_laplace():
    """Verify exact asymptotic of E[c^{1/eps}] - 1 and E[|s|^{1/eps}] as w -> 0 at fixed eps."""
    rows = []
    for eps in [0.2, 0.1]:
        for w in [0.1, 0.01, 1e-3, 1e-4]:
            # Exact numerical integral over omega in [0, 1] with p(om) = 2*(1 - om)
            # Split at om = 100 * w to resolve sharp boundary near om = 0!
            o1 = np.linspace(0.0, min(1.0, 200.0 * w), 20000)
            o2 = np.geomspace(min(1.0, 200.0 * w), 1.0, 10000) if 200.0 * w < 1.0 else np.array([])
            om = np.concatenate([o1, o2[1:]]) if len(o2) > 1 else o1
            pdf = 2.0 * (1.0 - om)
            eta = np.arctan2(2.0 * w, om)
            c_v = np.cos(0.5 * eta)
            s_v = np.sin(0.5 * eta)
            one_minus_Ec = float(np.trapezoid(pdf * (1.0 - c_v ** (1.0 / eps)), om))
            Es = float(np.trapezoid(pdf * (s_v ** (1.0 / eps)), om))
            pred_c = math.sqrt(2.0 * math.pi / eps) * w
            _, A_lap = exact_A_eps(eps, w0=1.0, W=1.0)
            pred_s = 0.5 * A_lap * w
            rows.append({
                "eps": eps, "w": w,
                "one_minus_Ec": one_minus_Ec, "pred_sqrt2pi_w": pred_c,
                "ratio_c": one_minus_Ec / pred_c,
                "Es": Es, "pred_lap_s": pred_s, "ratio_s": Es / pred_s,
                "f_eps_exact": 2.0 * (Es - one_minus_Ec),
            })
    return rows


def main():
    t0 = time.time()
    out = {}

    print("=== 1. Toy shift PDE refuting Eq. (eqn:gsol) ===", flush=True)
    toy_rows = []
    for alpha in [0.5, 0.2, 0.05, 0.01]:
        r = solve_toy_shift_pde(alpha=alpha, c=0.5, G_max=2.0, dl=min(0.002, alpha / 10.0))
        toy_rows.append(r)
        print(f"  alpha={alpha:5.2f}: q0_pde={r['q0_pde']:.6f}  exact_ss={r['q0_steady_exact']:.6f}  "
              f"c/(1+2ca)={r['q0_approx_c_over_1p2ca']:.6f}  eq_gsol={r['q0_eq_gsol']:.6f}", flush=True)
    out["toy_shift_pde"] = toy_rows

    print("\n=== 2. Non-commuting limit of f(eps|G) ===", flush=True)
    nc = check_noncommuting_laplace()
    for r in nc:
        print(f"  eps={r['eps']:.1f} w={r['w']:.0e}: 1-E[c^(1/e)]={r['one_minus_Ec']:.4e} "
              f"(ratio={r['ratio_c']:.3f})  E[s^(1/e)]={r['Es']:.4e} (ratio={r['ratio_s']:.3f})  "
              f"f={r['f_eps_exact']:+.4e}", flush=True)
    out["noncommuting_laplace"] = nc

    print("\n=== 3. Exact eps=0 Eq. (eqn:qlFlow) with P_c=delta vs P_c=0 (Eq. gsol) ===", flush=True)
    ql0_rows = []
    for pc_delta in [True, False]:
        for th0 in [-0.2, 0.0, 0.2]:
            r = solve_exact_qlFlow_eps0(th0, c=0.05, w0=0.2, W=1.0, G_max=35.0, dl=0.025,
                                        ell_max=45.0, include_pc_delta=pc_delta)
            ql0_rows.append(r)
            print(f"  pc_delta={str(pc_delta):5s} th0={th0:+.2f}: div={str(r['diverged']):5s} "
                  f"G_div={r['G_div']} r0_end={r['r0_final']:.4e}", flush=True)
    out["exact_qlFlow_eps0"] = ql0_rows

    print("\n=== 4. Exact Eq. (eqn:qlFlowPerturbed) convergence (ell_max, dl, cfl) ===", flush=True)
    conv_rows = []
    for em, dl, cfl in [(40.0, 0.08, 0.35), (60.0, 0.08, 0.35), (80.0, 0.08, 0.35),
                        (60.0, 0.04, 0.35), (60.0, 0.02, 0.35), (60.0, 0.04, 0.175)]:
        r = solve_perturbed_rescaled(0.18, c=0.05, eps=0.25, w0=0.2, W=1.0,
                                     ell_max=em, dl=dl, Gamma_max=50.0, cfl=cfl)
        conv_rows.append(r)
        print(f"  ell_max={em:4.0f} dl={dl:.3f} cfl={cfl:.3f}: div={r['diverged']} "
              f"G_div={round(r['G_div'],4) if r['G_div'] else None} "
              f"G_th_m2={round(r['G_th_m2'],4) if r['G_th_m2'] else None}", flush=True)
    out["perturbed_convergence"] = conv_rows

    print("\n=== 5. eps -> 0 limit check (true tc(eps) vs Appendix A c*A_eps!) ===", flush=True)
    eps_rows = []
    for eps in [0.4, 0.25, 0.15, 0.10, 0.06]:
        A_int, A_lap = exact_A_eps(eps, w0=0.2, W=1.0)
        tc_app = 0.05 * A_int
        r_05 = solve_perturbed_rescaled(0.05, c=0.05, eps=eps, w0=0.2, W=1.0,
                                        ell_max=70.0, dl=0.05, Gamma_max=60.0)
        r_15 = solve_perturbed_rescaled(0.15, c=0.05, eps=eps, w0=0.2, W=1.0,
                                        ell_max=70.0, dl=0.05, Gamma_max=60.0)
        # Bracket true tc(eps) at Gamma_max = 100 (dl = 0.08)
        lo_e, hi_e = 0.05, 0.65
        for _ in range(10):
            m_e = 0.5 * (lo_e + hi_e)
            rm = solve_perturbed_rescaled(m_e, c=0.05, eps=eps, w0=0.2, W=1.0,
                                          ell_max=115.0, dl=0.08, Gamma_max=100.0)
            if rm["diverged"]:
                lo_e = m_e
            else:
                hi_e = m_e
        eps_rows.append({
            "eps": eps, "c_A_eps_int": tc_app, "c_A_eps_lap": 0.05 * A_lap,
            "tc_Gmax100_bracket": [lo_e, hi_e],
            "th0_0.05": {"div": r_05["diverged"], "G_div": r_05["G_div"], "theta_end": r_05["theta_end"]},
            "th0_0.15": {"div": r_15["diverged"], "G_div": r_15["G_div"], "theta_end": r_15["theta_end"]},
        })
        print(f"  eps={eps:.2f}: c*A_eps={tc_app:.3e} (lap={0.05*A_lap:.3e}) tc(G<=100)=[{lo_e:.4f},{hi_e:.4f}] | "
              f"th=0.05: G_div={round(r_05['G_div'],2) if r_05['G_div'] else None} | "
              f"th=0.15: G_div={round(r_15['G_div'],2) if r_15['G_div'] else None}", flush=True)
    out["eps_to_zero_check"] = eps_rows

    print("\n=== 6. Qualitative check vs Eq. (eq:solution_functional) (c=0.013, eps=0.25, w0=0.2) ===", flush=True)
    qual_rows = []
    for th0 in [0.02, 0.05, 0.10, 0.20, 0.30]:
        r = solve_perturbed_rescaled(th0, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                     ell_max=90.0, dl=0.05, Gamma_max=80.0, return_series=False)
        qual_rows.append(r)
        print(f"  th0={th0:.2f}: div={str(r['diverged']):5s} G_div={r['G_div']} "
              f"G_th_neg={r['G_th_neg']} th_end={r['theta_end']:+.4f}", flush=True)
    out["qualitative_vs_eq_sol"] = qual_rows

    print("\n=== 7. Fine critical-scaling sweep (c=0.05, eps=0.25, w0=0.2, Gamma_max=260) ===", flush=True)
    # First bracket tc on [0.20, 0.80] with dl=0.08, Gamma_max=260
    lo, hi = 0.20, 0.80
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        rm = solve_perturbed_rescaled(mid, c=0.05, eps=0.25, w0=0.2, W=1.0,
                                      ell_max=275.0, dl=0.08, Gamma_max=260.0)
        if rm["diverged"]:
            lo = mid
        else:
            hi = mid
    tc_est = 0.5 * (lo + hi)
    print(f"  Bracket at G_max=260 (dl=0.08): tc in [{lo:.6f}, {hi:.6f}]", flush=True)
    out["tc_bracket_dl0p08_G260"] = [lo, hi]

    # Build logarithmic approach to tc_est with finer dl=0.04 (stop cleanly if not diverging by G=260)
    deltas = [0.25, 0.18, 0.13, 0.09, 0.065, 0.045, 0.032, 0.022, 0.015, 0.010, 0.006, 0.003, 0.001, -0.02, -0.05]
    th_list = sorted(set(round(tc_est - d, 5) for d in deltas if 0.02 < tc_est - d < 0.85))
    sweep = []
    for th0 in th_list:
        r = solve_perturbed_rescaled(th0, c=0.05, eps=0.25, w0=0.2, W=1.0,
                                     ell_max=275.0, dl=0.04, Gamma_max=260.0,
                                     div_thr=200.0, record_every=0.25)
        sweep.append(r)
        print(f"  th0={th0:.5f}: div={str(r['diverged']):5s} "
              f"G_div={round(r['G_div'],4) if r['G_div'] else None} "
              f"G_th_m2={round(r['G_th_m2'],4) if r['G_th_m2'] else None} "
              f"th_end={r['theta_end']:+.4f}", flush=True)
    out["critical_sweep_dl0p04"] = sweep

    # Also cross-check 4 key points at dl=0.02 (one grid finer than relied upon!)
    check_ths = [r["theta0"] for r in sweep if r["diverged"]][::max(1, sum(1 for r in sweep if r["diverged"]) // 4)][:4]
    dl02_check = []
    for th0 in check_ths:
        r = solve_perturbed_rescaled(th0, c=0.05, eps=0.25, w0=0.2, W=1.0,
                                     ell_max=275.0, dl=0.02, Gamma_max=260.0,
                                     div_thr=200.0, record_every=0.25)
        dl02_check.append(r)
        print(f"  [dl=0.02 CHECK] th0={th0:.5f}: div={r['diverged']} G_div={round(r['G_div'],4) if r['G_div'] else None}", flush=True)
    out["critical_check_dl0p02"] = dl02_check

    # Fit diverging points closest to tc (drop far points with G_div < 18)
    div_pts = [r for r in sweep if r["diverged"] and r["G_div"] >= 18.0]
    if len(div_pts) >= 5:
        ths = np.array([r["theta0"] for r in div_pts])
        wcs = np.array([math.exp(-r["G_div"]) for r in div_pts])
        fits = fit_critical_models(ths, wcs)
        out["critical_fits_Gdiv_ge_18"] = fits
        print("\n  Model fits on G_div (G_div >= 18, n=%d):" % len(div_pts), flush=True)
        for k, v in sorted(fits.items(), key=lambda kv: kv[1]["aic"]):
            print(f"    {k:18s}: AIC={v['aic']:+8.2f} BIC={v['bic']:+8.2f} RMSE={v['rmse']:.5f} params={[round(x,5) for x in v['params']]}", flush=True)

    # Also fit G_div >= 30 (closest to threshold!)
    div_close = [r for r in sweep if r["diverged"] and r["G_div"] >= 30.0]
    if len(div_close) >= 5:
        ths = np.array([r["theta0"] for r in div_close])
        wcs = np.array([math.exp(-r["G_div"]) for r in div_close])
        fits_cl = fit_critical_models(ths, wcs)
        out["critical_fits_Gdiv_ge_30"] = fits_cl
        print("\n  Model fits on G_div (G_div >= 30, n=%d):" % len(div_close), flush=True)
        for k, v in sorted(fits_cl.items(), key=lambda kv: kv[1]["aic"]):
            print(f"    {k:18s}: AIC={v['aic']:+8.2f} BIC={v['bic']:+8.2f} RMSE={v['rmse']:.5f} params={[round(x,5) for x in v['params']]}", flush=True)

    div_all = [r for r in sweep if r["diverged"]]
    if len(div_all) >= 5:
        ths = np.array([r["theta0"] for r in div_all])
        wcs = np.array([math.exp(-r["G_div"]) for r in div_all])
        fits_all = fit_critical_models(ths, wcs)
        out["critical_fits_Gdiv_all"] = fits_all
        print("\n  Model fits on G_div (all div, n=%d):" % len(div_all), flush=True)
        for k, v in sorted(fits_all.items(), key=lambda kv: kv[1]["aic"]):
            print(f"    {k:18s}: AIC={v['aic']:+8.2f} BIC={v['bic']:+8.2f} RMSE={v['rmse']:.5f} params={[round(x,5) for x in v['params']]}", flush=True)

    out["runtime_s"] = time.time() - t0
    with open(os.path.join(BASE, "stage1b_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved stage1b_results.json in {out['runtime_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
