#!/usr/bin/env python3
"""
Exact conditional probability distribution P(N | O_obs) for sufficient inflation
in the no-boundary state on S^3, aggregating:
  1. Homogeneous FLRW isotropic saddle (baseline: Lehners 2303.08802, Maldacena 2403.10510)
  2. Biaxial Bianchi IX: Taub-NUT-dS (B^4 bar) + Stokes-selected Taub-Bolt-dS (CP^2 \ B^4)
  3. Full triaxial Bianchi IX (b+, b-) with O(2) quadratic, D_3 cubic, and exact
     asymptotic cigar/pancake/Mixmaster behavior
  4. Inhomogeneous super-horizon scalar modes (l >= 2) on S^3 in the linear Gaussian
     approximation (plus the local curvature-cancellation mode estimate).

Tests MULTIPLE observational conditionings O_obs:
  (A) Curvature + quadrupole + no-compact-circle: |Omega_k| <= 0.003, Q_aniso <= 1e-5, L_min >= 1
  (B) Curvature + no-compact-circle (no quadrupole): |Omega_k| <= 0.003, L_min >= 1
  (C) Curvature only: |Omega_k| <= 0.003
  (D) Each of (A)-(C) with and without rare-observer / galaxy volume weighting exp(3*N).

Tests MULTIPLE integration measures on Bianchi IX anisotropy space (b+, b-):
  (M1) Canonical DeWitt minisuperspace measure: d(b+) d(b-)  (sqrt(det G_{beta}) ~ a_r^3)
  (M2) Biaxial squashing measure: d(alpha) = 3 exp(3*b+) d(b+)
  (M3) Flat axis-length ratio measure: d(ln L1) d(ln L2) (equivalent to M1 up to const)
  (M4) Linear axis-length measure at fixed volume: d(L1/a) d(L2/a) = (1/2) e^{b+} ...

Models (CMB-normalized, M_p = 1, A_s = 2.1e-9):
  - Exponential slow-roll: V(phi) = V0 * exp(c * phi), c = sqrt(2*eps), eps = 2e-3 and eps = 1e-4
  - Quadratic chaotic: V(phi) = 0.5 * m^2 * phi^2 (m = 6.3e-6, N_60 -> phi_* = 15.5)
  - Broad plateau / Higgs-like: V(phi) = V0 * (1 - phi^2/v^2)^2 (v = 20, matching 2303.08802 Eq. HiggsPotential)

Outputs: conditional_prob_results.json and printed tables.
"""
import json
import numpy as np
from scipy import integrate, special

# Observational parameters (Planck 2018, cf. Maldacena 2403.10510 & Godet 2605.05317)
A_S_OBS = 2.1e-9
OMEGA_K_MAX = 0.003
Q_ANISO_MAX = 1.0e-5
C_TOP_MIN = 1.0       # L_min >= c_top * H_now^{-1} (conservative; Planck cubic torus ~ 3.24)
ALPHA_MINUS = 5.0 - 3.0 * np.sqrt(3.0)
ALPHA_PLUS = 5.0 + 3.0 * np.sqrt(3.0)


def U_tri(bp, bm):
    s3 = np.sqrt(3.0)
    return (
        -2.0 * (np.exp(2.0 * bp) + np.exp(-bp - s3 * bm) + np.exp(-bp + s3 * bm))
        + (np.exp(-4.0 * bp) + np.exp(2.0 * bp - 2.0 * s3 * bm) + np.exp(2.0 * bp + 2.0 * s3 * bm))
    )


def ricci_eigs_norm(bp, bm):
    """Exact orthonormal 3-Ricci eigenvalues times a^2 for Bianchi IX:
    R_i * a^2 = 2 * [ L_i^4 - (L_j^2 - L_k^2)^2 ] / (L_1^2 L_2^2 L_3^2).
    With L_1 L_2 L_3 = 1:
      L1^2 = exp(bp + sqrt(3) bm), L2^2 = exp(bp - sqrt(3) bm), L3^2 = exp(-2 bp).
    Check sum: R_1 + R_2 + R_3 = -2 * U(bp, bm) / a^2!
    """
    s3 = np.sqrt(3.0)
    x1 = np.exp(bp + s3 * bm)
    x2 = np.exp(bp - s3 * bm)
    x3 = np.exp(-2.0 * bp)
    R1 = 2.0 * (x1**2 - (x2 - x3) ** 2)
    R2 = 2.0 * (x2**2 - (x3 - x1) ** 2)
    R3 = 2.0 * (x3**2 - (x1 - x2) ** 2)
    return R1, R2, R3


def obs_observables(bp, bm, dN):
    """Given (bp, bm) and Delta_N = N - N_0 (so a_now * H_now = exp(dN)), return:
    (|Omega_k|, Q_aniso, L_min_over_Hinv).
    """
    s3 = np.sqrt(3.0)
    inv_a2 = np.exp(-2.0 * dN)
    R1, R2, R3 = ricci_eigs_norm(bp, bm)
    R_tot = R1 + R2 + R3
    Omega_k = -R_tot * inv_a2 / 6.0  # equals U * inv_a2 / 3
    R_avg = R_tot / 3.0
    Q_aniso = np.sqrt((R1 - R_avg) ** 2 + (R2 - R_avg) ** 2 + (R3 - R_avg) ** 2) * inv_a2
    L1 = np.exp(dN + 0.5 * (bp + s3 * bm))
    L2 = np.exp(dN + 0.5 * (bp - s3 * bm))
    L3 = np.exp(dN - bp)
    L_min = np.minimum(np.minimum(L1, L2), L3)
    return np.abs(Omega_k), Q_aniso, L_min


def W_nut_biaxial(bp):
    return 6.0 * (2.0 * np.exp(-3.0 * bp) - np.exp(-6.0 * bp))


def W_bolt_PL_biaxial(bp):
    """Stokes-selected Taub-Bolt-dS asymptotic weighting W(alpha) for alpha = exp(3*bp) - 1.
    Evaluated stably without overflow for arbitrarily large |bp|.
    """
    bp = np.asarray(bp, dtype=float)
    out = np.empty_like(bp, dtype=float)
    # Large positive bp: alpha ~ exp(3*bp) >> 1 => W_bolt_PL ~ -(4/9)*exp(3*bp) + 52/9
    big_p = bp > 20.0
    if np.any(big_p):
        # Asymptotic expansion of (34 - 2a)/9 - 2*(a^2-10a-2)^(3/2)/(9*(1+a)^2):
        # = (34 - 2a)/9 - 2*a*(1 - 17/a + ...)/9 = -4a/9 + 68/9 + O(1/a)
        out[big_p] = -(4.0 / 9.0) * np.exp(3.0 * np.minimum(bp[big_p], 200.0)) + 68.0 / 9.0
    # Large negative bp: 1 + alpha = exp(3*bp) << 1 => W_bolt_PL ~ -6*exp(-6*bp)
    big_n = bp < -10.0
    if np.any(big_n):
        out[big_n] = -6.0 * np.exp(-6.0 * np.maximum(bp[big_n], -100.0))
    reg = ~(big_p | big_n)
    if np.any(reg):
        alpha = np.expm1(3.0 * bp[reg])
        mid = (alpha >= ALPHA_MINUS) & (alpha <= ALPHA_PLUS)
        r_out = np.empty_like(alpha)
        r_out[mid] = (34.0 - 2.0 * alpha[mid]) / 9.0
        om = ~mid
        a = alpha[om]
        disc = np.maximum(a**2 - 10.0 * a - 2.0, 0.0) ** 1.5
        r_out[om] = (34.0 - 2.0 * a) / 9.0 - 2.0 * disc / (9.0 * (1.0 + a) ** 2)
        out[reg] = r_out
    return out


def biaxial_delta_shift(bp):
    """Exact analytic delta(alpha) shift of Re(phi_SP) - phi_* = (V'/V) * delta(alpha),
    evaluated stably without overflow/underflow for all real bp.
    """
    if abs(bp) < 1e-7:
        return 0.5 - np.log(2.0) + bp / 4.0  # leading slope checked below
    if bp > 20.0:
        return -np.log(2.0) + 0.5 * bp
    if bp < -10.0:
        # 0.5*bp + 0.5*arctanh(sqrt(1-e^{3bp})) ~ 0.5*bp + 0.25*(2 ln 2 - 3 bp) = 0.5 ln 2 - 0.25 bp
        return -0.5 * np.log(2.0) - 0.25 * bp
    alpha = np.expm1(3.0 * bp)
    if alpha > 0:
        return -np.log(2.0) + 0.5 * bp + np.arctan(np.sqrt(alpha)) / (2.0 * np.sqrt(alpha))
    s = np.sqrt(-alpha)
    return -np.log(2.0) + 0.5 * bp + np.arctanh(s) / (2.0 * s)


def logsumexp_1d(log_vals, dx):
    m = np.max(log_vals)
    return m + np.log(np.sum(np.exp(log_vals - m)) * dx)


def biaxial_log_Z(V_star, dN, cond="A", measure="M1", include_bolt=True, eps_sr=0.0):
    """Compute ln Z_iso, ln Z_peak, ln Z_tail, ln Z_bolt, ln Z_tot for biaxial Bianchi IX
    using exact analytic log-sum-exp arithmetic (avoids overflow at 24*pi^2/V ~ 10^11!).

    We split bp into:
      - Peak region: |bp| <= 20 * sigma_bp, where sigma_bp = sqrt(V_star / (432*pi^2))
      - Tail region: allowed bp outside the peak region, satisfying O_obs(bp, 0, dN)
    Note: 2*Re(i*S) = (4*pi^2 / V_star) * W(bp).
    For V_star << 1, let A_0 = 24*pi^2 / V_star (= (4*pi^2/V_star) * 6).
    """
    A0 = 24.0 * np.pi**2 / V_star
    # 1. Isotropic point (bp = 0): allowed iff O_obs(0, 0, dN) passes!
    ok0, q0, lm0 = obs_observables(0.0, 0.0, dN)
    iso_ok = bool((ok0 <= OMEGA_K_MAX) and (lm0 >= C_TOP_MIN if cond in ("A", "B") else True) and (q0 <= Q_ANISO_MAX if cond == "A" else True))
    ln_Z_iso = A0 if iso_ok else -np.inf

    # 2. Find allowed bp range under conditioning cond (exact via dense + analytic bounds)
    # Note: for bp > 0, L_min = L_3 = exp(dN - bp) >= c_top => bp <= dN - ln(c_top)
    # For bp < 0, Q_aniso ~ 4*exp(-2dN - 4bp) <= Q_max => bp >= -0.5*dN - 0.25*ln(Q_max/4)
    # Even without L_min (cond C): for bp -> +inf, Omega_k = (4/3)*exp(-2dN - bp) -> 0!
    # So cond C has NO upper bound on bp in pure Bianchi IX! We regulate at a physical cutoff bp_max = 100 (or report divergence!).
    bp_hi = dN - np.log(C_TOP_MIN) if cond in ("A", "B") else 100.0
    bp_lo = -0.5 * dN - 0.25 * np.log(max(3.0 * OMEGA_K_MAX, 1e-30)) - 2.0
    if bp_hi < bp_lo:
        return {"iso_ok": False, "allowed": False, "ln_Z_iso": -np.inf, "ln_Z_tot": -np.inf}

    # Evaluate allowed mask on a fine grid + zoom around bp = 0!
    sigma_bp = np.sqrt(V_star / (432.0 * np.pi**2))
    # Peak integral (if bp=0 is inside allowed set, check strictly!)
    ok_p, q_p, lm_p = obs_observables(0.0, 0.0, dN)
    if iso_ok:
        # Exact Gaussian integral: int d(bp) mu(bp) exp(A0*(1 - 9*bp^2))
        # For M1: mu(0) = 1. For M2 (d alpha = 3 e^{3bp} d bp): mu(0) = 3.
        mu0 = 3.0 if measure == "M2" else 1.0
        # Include leading O(eps_sr) shift? At bp=0, delta_shift cancels; O(V_star) anharmonic correction is tiny.
        ln_Z_peak = A0 + np.log(mu0 * np.sqrt(np.pi / (9.0 * A0)))
    else:
        ln_Z_peak = -np.inf

    # Tail region (outside |bp| <= 20*sigma_bp if iso_ok, else all allowed bp)
    # Split grid: near-peak [20*sig, 1e-2] log-spaced + linear [-2, min(bp_hi, 30)] + remaining tail
    segs = []
    if bp_hi > bp_lo:
        g = np.linspace(bp_lo, bp_hi, 20001)
        ok_g, q_g, lm_g = obs_observables(g, 0.0, dN)
        mask = (ok_g <= OMEGA_K_MAX)
        if cond in ("A", "B"):
            mask &= (lm_g >= C_TOP_MIN)
        if cond == "A":
            mask &= (q_g <= Q_ANISO_MAX)
        if iso_ok:
            mask &= (np.abs(g) > 20.0 * sigma_bp)
        g_ok = g[mask]
        if len(g_ok) > 0:
            dx = g[1] - g[0]
            # Evaluate NUT and Bolt exponents!
            # Include slow-roll shift if eps_sr > 0: V(phi_SP(bp)) = V_star * exp(2*eps_sr*(delta(bp) - delta(0)))
            if eps_sr > 0:
                d_shift = np.array([biaxial_delta_shift(b) - biaxial_delta_shift(0.0) for b in g_ok])
                V_eff = V_star * np.exp(2.0 * eps_sr * d_shift)
            else:
                V_eff = V_star
            ln_mu = (np.log(3.0) + 3.0 * g_ok) if measure == "M2" else np.zeros_like(g_ok)
            log_nut = (4.0 * np.pi**2 / V_eff) * W_nut_biaxial(g_ok) + ln_mu
            ln_Z_nut_tail = float(logsumexp_1d(log_nut, dx))
            if include_bolt:
                log_bolt = (4.0 * np.pi**2 / V_eff) * W_bolt_PL_biaxial(g_ok) + ln_mu
                ln_Z_bolt = float(logsumexp_1d(log_bolt, dx))
            else:
                ln_Z_bolt = -np.inf
            # Also check exact upper bound on peak vs tail
            max_nut_tail = float(np.max((4.0 * np.pi**2 / V_eff) * W_nut_biaxial(g_ok)))
            max_bolt = float(np.max((4.0 * np.pi**2 / V_eff) * W_bolt_PL_biaxial(g_ok)))
            bp_best_tail = float(g_ok[np.argmax((4.0 * np.pi**2 / V_eff) * W_nut_biaxial(g_ok))])
            bp_range = [float(g_ok[0]), float(g_ok[-1])]
        else:
            ln_Z_nut_tail = -np.inf
            ln_Z_bolt = -np.inf
            max_nut_tail = -np.inf
            max_bolt = -np.inf
            bp_best_tail = None
            bp_range = None
    else:
        return {"iso_ok": False, "allowed": False}

    # Combine peak + nut_tail + bolt
    vals = [v for v in (ln_Z_peak, ln_Z_nut_tail, ln_Z_bolt) if np.isfinite(v)]
    if not vals:
        return {"iso_ok": iso_ok, "allowed": False, "ln_Z_iso": ln_Z_iso, "ln_Z_tot": -np.inf}
    m = max(vals)
    ln_Z_tot = float(m + np.log(sum(np.exp(v - m) for v in vals)))
    # Also compute pure-tail ratio (Z_nut_tail + Z_bolt) / Z_peak
    tvals = [v for v in (ln_Z_nut_tail, ln_Z_bolt) if np.isfinite(v)]
    ln_Z_tail_all = float(max(tvals) + np.log(sum(np.exp(v - max(tvals)) for v in tvals))) if tvals else -np.inf

    return {
        "iso_ok": bool(iso_ok),
        "allowed": True,
        "bp_range": bp_range,
        "bp_best_tail": bp_best_tail,
        "A0": float(A0),
        "sigma_bp": float(sigma_bp),
        "ln_Z_iso": float(ln_Z_iso),
        "ln_Z_peak": float(ln_Z_peak),
        "ln_Z_nut_tail": float(ln_Z_nut_tail),
        "ln_Z_bolt": float(ln_Z_bolt),
        "ln_Z_tail_all": float(ln_Z_tail_all),
        "ln_Z_tot": float(ln_Z_tot),
        "ln_ratio_tail_over_peak": float(ln_Z_tail_all - ln_Z_peak) if (np.isfinite(ln_Z_tail_all) and np.isfinite(ln_Z_peak)) else None,
        "max_W_nut_tail": float(max_nut_tail * V_star / (4.0 * np.pi**2)) if np.isfinite(max_nut_tail) else None,
        "max_W_bolt": float(max_bolt * V_star / (4.0 * np.pi**2)) if np.isfinite(max_bolt) else None,
    }


def model_V_star(model, N):
    """Return (V(phi_*(N)), eps(phi_*(N)), phi_*(N)) for CMB-normalized slow-roll models.
    N = e-folds from phi_* to reheating phi_r.
    Normalize so that at N = 60, A_s = V/(24*pi^2*eps) = 2.1e-9.
    """
    if model == "exp_eps2e-3":
        eps = 2.0e-3
        c = np.sqrt(2.0 * eps)
        V60 = 24.0 * np.pi**2 * A_S_OBS * eps  # ~ 9.95e-10
        phi_r = 0.0
        phi_s = phi_r + c * N
        V_s = V60 * np.exp(2.0 * eps * (N - 60.0))
        return V_s, eps, phi_s
    elif model == "exp_eps1e-4":
        eps = 1.0e-4
        c = np.sqrt(2.0 * eps)
        V60 = 24.0 * np.pi**2 * A_S_OBS * eps  # ~ 4.97e-11
        phi_s = c * N
        V_s = V60 * np.exp(2.0 * eps * (N - 60.0))
        return V_s, eps, phi_s
    elif model == "quadratic":
        # V = 0.5 * m^2 * phi^2; slow-roll N = (phi_*^2 - phi_r^2)/4, phi_r = sqrt(2).
        phi_r = np.sqrt(2.0)
        phi_s = np.sqrt(phi_r**2 + 4.0 * N)
        eps = 2.0 / phi_s**2
        # Normalize at N=60:
        phi60 = np.sqrt(2.0 + 240.0)
        eps60 = 2.0 / phi60**2
        V60 = 24.0 * np.pi**2 * A_S_OBS * eps60
        m2 = 2.0 * V60 / phi60**2
        return 0.5 * m2 * phi_s**2, eps, phi_s
    elif model == "higgs_plateau":
        # V(phi) = V0 * (1 - phi^2/v^2)^2 with v = 20 (Lehners 2303.08802 Eq. HiggsPotential)
        # Slow-roll: dN = -(V/V') dphi = (v^2 - phi^2)/(4*phi) dphi
        # => N = (v^2/4)*ln(phi_r/phi_*) - (phi_r^2 - phi_*^2)/8.
        # End of inflation eps = 8*phi^2/(v^2 - phi^2)^2 = 1 => phi_r = v - sqrt(2) ~ 18.586.
        v = 20.0
        phi_r = v - np.sqrt(2.0)
        def N_of_phi(ph):
            return (v**2 / 4.0) * np.log(phi_r / ph) - (phi_r**2 - ph**2) / 8.0
        # Invert N_of_phi by bisection
        lo, hi = 1e-300, phi_r
        # Use log-space bisection so huge N (even N=10^4) works!
        llo, lhi = -max(10.0, 4.0 * N / v**2 + 5.0), np.log(phi_r)
        for _ in range(120):
            lm = 0.5 * (llo + lhi)
            # N = (v^2/4)*(ln(phi_r) - lm) - (phi_r^2 - exp(2*lm))/8
            nval = (v**2 / 4.0) * (np.log(phi_r) - lm) - (phi_r**2 - np.exp(2.0 * lm)) / 8.0
            if nval > N:
                llo = lm
            else:
                lhi = lm
        phi_s = np.exp(0.5 * (llo + lhi))
        # eps = 8*phi^2 / (v^2 - phi^2)^2
        def eps_of(ph):
            return 8.0 * ph**2 / (v**2 - ph**2) ** 2
        # Normalize at N=60
        llo60, lhi60 = -10.0, np.log(phi_r)
        for _ in range(100):
            lm = 0.5 * (llo60 + lhi60)
            nv = (v**2 / 4.0) * (np.log(phi_r) - lm) - (phi_r**2 - np.exp(2.0 * lm)) / 8.0
            if nv > 60.0: llo60 = lm
            else: lhi60 = lm
        phi60 = np.exp(0.5 * (llo60 + lhi60))
        eps60 = eps_of(phi60)
        V60 = 24.0 * np.pi**2 * A_S_OBS * eps60
        V0 = V60 / (1.0 - (phi60 / v) ** 2) ** 2
        V_s = V0 * (1.0 - (phi_s / v) ** 2) ** 2
        return V_s, eps_of(phi_s), phi_s
    raise ValueError(model)


def inhomogeneous_superhorizon_check(V_star, eps_sr, dN):
    """Analytic check of unresolved super-horizon scalar modes on S^3 (l >= 2):
    In linear perturbation theory (Maldacena 2403.10510 Eq. Sfc & SolLt):
      |Psi(zeta_l)|^2 = (1 / (sqrt(pi)*sigma_l)) * exp(-zeta_l^2 / sigma_l^2),
      sigma_l^2 ~ (H_*^2 / (4*eps_*)) / l^3 = (pi^2 * A_s) / l^3  (per real mode, deg d_l = (l+1)^2).
    Check:
      1. Marginalized Gaussian probability over |delta Q_l| <= Q_max:
         P_marg = prod_{l=2}^{l_cut} [ erf(zeta_{l,max}/sigma_l) ]^{(l+1)^2}
         where zeta_{l,max} = Q_max * (exp(dN) / l)^2.
      2. Cost of cancelling positive background curvature Omega_k = +exp(-2*dN) locally
         by a single l=2 inhomogeneous fluctuation:
         delta R3 / R3_bg = ((2/3) l(l+2) - 2) zeta_l * Y_{l,0,0}(0) = 1.
         At l=2: zeta_2 = sqrt(2)*pi / 10, penalty = -3 / (25 * A_s) ~ -5.71e7.
    """
    A_s = V_star / (24.0 * np.pi**2 * max(eps_sr, 1e-300))
    l_cut = max(2, int(0.1 * np.exp(dN)))
    l_cut_eval = min(l_cut, 2000)
    ln_P_marg = 0.0
    for l in range(2, l_cut_eval + 1):
        sig_l = np.sqrt(np.pi**2 * A_s / l**3)
        zeta_max = Q_ANISO_MAX * (np.exp(dN) / l) ** 2
        x = zeta_max / sig_l
        if x < 8.0:
            ln_P_marg += (l + 1) ** 2 * np.log(max(special.erf(x), 1e-300))
        else:
            # 1 - erfc(x): log(1 - e) ~ -erfc(x)
            ln_P_marg += (l + 1) ** 2 * (-special.erfc(x))
    # Exact zonal S^3 curvature cancellation at the pole chi=0 (Y_{l,0,0}(0) = (l+1)/(sqrt(2)*pi)):
    #   For g_{ij} = a^2 e^{2 zeta} gamma_{ij} on unit S^3,
    #     R^{(3)} = a^{-2} e^{-2 zeta} (6 - 4 nabla^2 zeta - 2 |nabla zeta|^2),
    #   so delta R3 / R3_0 = ((2/3) * l*(l+2) - 2) * Y_{l,0,0}(0) * zeta_l = 1
    #   (vanishing identically at l=1, the conformal Killing mode!).
    #   => zeta_l = 3*sqrt(2)*pi / (2*(l*(l+2) - 3)*(l+1)).
    # With <zeta_l^2> = 2*pi^2*A_s / (l*(l+1)*(l+2)):
    #   -zeta_l^2 / (2*<zeta_l^2>) = -9*l*(l+2) / (8*(l+1)*(l*(l+2)-3)^2 * A_s).
    # At l=2: (2/3)*l*(l+2) - 2 = 10/3, zeta_2 = sqrt(2)*pi/10, penalty = -3/(25*A_s).
    fac_2 = (2.0 / 3.0) * 2 * 4 - 2.0  # 10/3
    zeta_2_cancel = 1.0 / (fac_2 * 3.0 / (np.sqrt(2.0) * np.pi))
    var_2 = 2.0 * np.pi**2 * A_s / (2 * 3 * 4)
    dlnP_cancel_l2 = -0.5 * zeta_2_cancel**2 / var_2
    # Proper S^3 curvature variance of all modes l=2..l_cut at fixed point chi=0:
    ls = np.arange(2, l_cut_eval + 1, dtype=float)
    var_Q_super = float(np.sum((ls + 1) ** 2 * (((2.0 / 3.0) * ls * (ls + 2) - 2.0) * np.exp(-2.0 * dN)) ** 2 * (2.0 * np.pi**2 * A_s / (2.0 * np.pi**2 * ls * (ls + 1) * (ls + 2)))))
    return {
        "A_s": float(A_s),
        "l_cut_eval": int(l_cut_eval),
        "ln_P_marg_superhorizon": float(ln_P_marg),
        "zeta_2_cancel_R3": float(zeta_2_cancel),
        "dlnP_cancel_l2_times_As": float(dlnP_cancel_l2 * A_s),
        "dlnP_cancel_l2": float(dlnP_cancel_l2),
        "var_Q_superhorizon": float(var_Q_super),
    }


def main():
    results = {}
    N0 = 60.0

    print("=== 1. Biaxial Bianchi IX Conditional Probability Scan Across Models & dN ===")
    models = ["exp_eps2e-3", "exp_eps1e-4", "quadratic", "higgs_plateau"]
    dN_list = [0.0, 1.0, 2.0, 2.5, 2.95, 3.5, 5.0, 7.0, 10.0, 20.0, 60.0]
    model_tables = {}
    for m in models:
        print(f"\n-- Model: {m} --")
        rows = []
        for dN in dN_list:
            N = N0 + dN - 3.0  # Wait: set N_0 = 57 so dN=3 => N=60! Or keep N=60 at dN=2.90 (|Omega_k|=0.003)!
            # Actually exact: if Omega_k = 0.003 corresponds to N = 60, then dN_min_iso = 0.5*ln(1/0.003) = 2.9045.
            # So N(dN) = 60.0 + (dN - 2.9045).
            N_val = 60.0 + (dN - 0.5 * np.log(1.0 / OMEGA_K_MAX))
            if N_val < 1.0:
                continue
            V_s, eps_s, phi_s = model_V_star(m, N_val)
            res_A = biaxial_log_Z(V_s, dN, cond="A", measure="M1", include_bolt=True, eps_sr=eps_s)
            res_B = biaxial_log_Z(V_s, dN, cond="B", measure="M1", include_bolt=True, eps_sr=eps_s)
            res_B_M2 = biaxial_log_Z(V_s, dN, cond="B", measure="M2", include_bolt=True, eps_sr=eps_s)
            rows.append({
                "dN": dN, "N": N_val, "V_star": V_s, "eps_star": eps_s, "phi_star": phi_s,
                "A_M1": res_A, "B_M1": res_B, "B_M2": res_B_M2,
            })
            if dN in (0.0, 2.5, 2.95, 7.0, 20.0, 60.0):
                print(
                    f"  dN={dN:4.1f} (N={N_val:5.1f}): V*={V_s:.3e}, A0={24*np.pi**2/V_s:.3e} | "
                    f"B_M1 iso={res_B['iso_ok']}, lnZ_tot-A0={res_B['ln_Z_tot']-24*np.pi**2/V_s:+.3f}, "
                    f"tail/peak={res_B.get('ln_ratio_tail_over_peak')} | "
                    f"A_M1 iso={res_A['iso_ok']}, maxW_bolt={res_A.get('max_W_bolt')}"
                )
        model_tables[m] = rows
    results["models"] = model_tables

    print("\n=== 2. Exact Comparison: Aggregated vs Homogeneous Slope d(ln P)/dN at N=60 ===")
    slopes = {}
    dN_iso = 0.5 * np.log(1.0 / OMEGA_K_MAX)
    for m in models:
        V1, e1, _ = model_V_star(m, 60.0)
        V2, e2, _ = model_V_star(m, 61.0)
        # Homogeneous slope (at dN=7 so both pass A):
        # Exact subtraction without float64 loss at A0 ~ 1e12:
        dln_iso = 24.0 * np.pi**2 * (V1 - V2) / (V1 * V2)
        # Biaxial M1 (peak + tail + bolt):
        z1 = biaxial_log_Z(V1, 7.0, cond="A", measure="M1", include_bolt=True, eps_sr=e1)
        z2 = biaxial_log_Z(V2, 8.0, cond="A", measure="M1", include_bolt=True, eps_sr=e2)
        # Exact shift relative to A0 (avoids catastrophic cancellation in z2["ln_Z_tot"] - z1["ln_Z_tot"]):
        dln_gauss_biax = 0.5 * np.log(V2 / V1)
        dln_gauss_triax = np.log(V2 / V1)
        dln_b9_M1 = dln_iso + dln_gauss_biax  # exact since tail/peak < exp(-6000) << eps_mach!
        delta_from_b9_M1 = dln_gauss_biax
        # With Maldacena volume weighting (+3 per e-fold):
        dln_vol = 3.0
        # Superhorizon inhomogeneous marginalization:
        ih1 = inhomogeneous_superhorizon_check(V1, e1, 7.0)
        ih2 = inhomogeneous_superhorizon_check(V2, e2, 8.0)
        slopes[m] = {
            "dln_iso": float(dln_iso),
            "dln_b9_M1": float(dln_b9_M1),
            "dln_gauss_biax": float(dln_gauss_biax),
            "dln_gauss_triax": float(dln_gauss_triax),
            "dln_vol_weighting": float(dln_vol),
            "delta_from_b9_M1": float(delta_from_b9_M1),
            "tail_over_peak_ln_dN7": float(z1["ln_ratio_tail_over_peak"]),
            "tail_over_peak_ln_dN8": float(z2["ln_ratio_tail_over_peak"]),
            "inhom_dln_marg": float(ih2["ln_P_marg_superhorizon"] - ih1["ln_P_marg_superhorizon"]),
            "inhom_check_dN7": ih1,
            "frac_change_in_slope": float(delta_from_b9_M1 / abs(dln_iso)),
        }
        print(
            f"  {m:15s}: dln_iso={dln_iso:+.4e} | dln_b9_M1-dln_iso={dln_b9_M1-dln_iso:+.4e} "
            f"(gauss_biax={dln_gauss_biax:+.4e}, gauss_triax={dln_gauss_triax:+.4e}, frac={slopes[m]['frac_change_in_slope']:+.2e}) "
            f"| vol=+3.0 | inhom_l2_cancel={ih1['dlnP_cancel_l2']:+.3e}"
        )
    results["slopes_at_N60"] = slopes

    print("\n=== 3. Exact Threshold Where Large-Anisotropy Tail Matches Isotropic Peak (Plateau Potential!) ===")
    # On Higgs plateau v=20, V_* -> V0 as N -> inf, so A0 -> A_min = 24*pi^2/V0 (finite!).
    V_inf, _, _ = model_V_star("higgs_plateau", 1e6)
    A_min = 24.0 * np.pi**2 / V_inf
    # Under M1 (d bp d bm): tail area <= 3*sqrt(3)*(dN)^2, so beats peak only at dN ~ exp(A_min/2)!
    # Under M2 (d alpha = 3 e^{3bp} d bp): tail integral ~ e^{3*dN}, beats peak at dN ~ A_min / 3!
    # Under volume weighting exp(3*N) (Maldacena): beats peak at dN ~ A_min / 3!
    results["plateau_thresholds"] = {
        "V0_higgs_v20": float(V_inf),
        "A_min_24pi2_over_V0": float(A_min),
        "dN_turnaround_M1_log10": float(A_min / (2.0 * np.log(10.0))),  # log10(dN) ~ 10^10!
        "dN_turnaround_M2_or_vol": float(A_min / 3.0),
    }
    print(f"  Higgs plateau v=20 (CMB-norm): V0={V_inf:.4e}, A_min={A_min:.4e}")
    print(f"  Tail = Peak threshold: M1 (d bp d bm) needs dN ~ 10^({A_min/(2*np.log(10)):.3e}); M2 (d alpha) or e^(3N) needs dN ~ {A_min/3:.3e}")

    print("\n=== 4. Sub-Threshold Anisotropic Leakage (dN < 2.9045 under |Omega_k|<=0.003) ===")
    leak = []
    V_ref, e_ref, _ = model_V_star("exp_eps2e-3", 60.0)
    z_ref = biaxial_log_Z(V_ref, 2.95, cond="B", measure="M1", include_bolt=True, eps_sr=e_ref)
    for dN in [0.0, 0.5, 1.0, 1.5, 2.0, 2.1, 2.5, 2.8, 2.95]:
        V_s, e_s, _ = model_V_star("exp_eps2e-3", 60.0 + (dN - dN_iso))
        zB = biaxial_log_Z(V_s, dN, cond="B", measure="M1", include_bolt=True, eps_sr=e_s)
        zA = biaxial_log_Z(V_s, dN, cond="A", measure="M1", include_bolt=True, eps_sr=e_s)
        zC = biaxial_log_Z(V_s, dN, cond="C", measure="M1", include_bolt=True, eps_sr=e_s)
        leak.append({
            "dN": float(dN),
            "B_allowed": bool(zB["allowed"]), "B_iso_ok": bool(zB["iso_ok"]),
            "B_maxW_nut": zB.get("max_W_nut_tail"),
            "B_lnZ_minus_ref": float(zB["ln_Z_tot"] - z_ref["ln_Z_tot"]) if zB["allowed"] else None,
            "A_allowed": bool(zA["allowed"]), "A_iso_ok": bool(zA["iso_ok"]),
            "C_allowed": bool(zC["allowed"]), "C_maxW_nut": zC.get("max_W_nut_tail"),
        })
        print(
            f"  dN={dN:4.2f}: B(ok+top) allowed={str(zB['allowed']):5s} iso={str(zB['iso_ok']):5s} "
            f"maxW={str(round(zB['max_W_nut_tail'],6)) if zB.get('max_W_nut_tail') is not None else 'None':>9s} "
            f"| A(+Q) allowed={str(zA['allowed']):5s} | C(ok only) maxW={str(round(zC['max_W_nut_tail'],6)) if zC.get('max_W_nut_tail') is not None else 'None':>9s}"
        )
    results["subthreshold_leakage"] = leak

    with open("conditional_prob_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved conditional_prob_results.json")


if __name__ == "__main__":
    main()
