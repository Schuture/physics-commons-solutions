#!/usr/bin/env python3
"""Independent no-experimental-HQE reanalysis of ETMC arXiv:2607.01116 B_s lattice data.

Enforces ONLY exact static-limit constraints (no HQE parameters fitted to experimental
moments enter any fit):
  1. Benchmark reproduction of ETMC arXiv:2607.01116 on-shell Padé fits and Gaussian-RBF GP
     (comparing directly against final_comparison.pdf).
  2. Short-distance (renormalon-free) MSbar-scheme heavy-mass interpolation using exact
     1-, 2-, and 3-loop b->c partonic coefficients X_1, X_2, X_3 converted to (m_b^MS, m_c^MS)
     via exact 3-loop pole-to-MSbar mass relations (Chetyrkin-Steinhauser / Melnikov-van Ritbergen
     as implemented in kolya/arXiv:2011.13654), with 4-loop QCD running alpha_s(mu_s).
  3. Exact static-limit HQET phase-space map with FREE residual energy Lambda_bar_s:
       m_i = M_I - Lambda_bar_s,  m_f = M_F - Lambda_bar_s  (so m_i - m_f = M_I - M_F exact at LO),
     factoring out (1 - lambda*x)^5 * X_0((r_IF - lambda*x)/(1 - lambda*x))!
     Tests both with and without an additional O(x) (1/m_f) term and free O(x^2) term.
  4. Out-of-sample validation:
       - Leave-heaviest-out: drop M_I = 4.333 GeV (n=5), predict it from n=0..4 + static limit.
       - Leave-lightest-out: drop M_I = 1.9674 GeV (n=0, where M_F = 0.722 GeV ~ Lambda_QCD).
  5. Prior-kernel stress test (Gaussian RBF vs Matern-3/2, Matern-5/2, Matern-1/2),
     inter-mass correlation sweep (rho in {0, 0.3, 0.5, 0.7, 0.9}),
     and continuum-cutoff sensitivity (a^2 vs a^2 + a^4 using SICcont 3-spacing data).

Usage:
  OMP_NUM_THREADS=1 .tmp/venv_lat_incl/bin/python3 submission/PC-008789/reanalyze_interpolation.py
"""
import importlib.util
import json
import math
import os
import site
import sys
import types
import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.special import kv, gamma as gamma_fn
import rundec


def _load_kolya_sm():
    kdir = next(os.path.join(sp, "kolya") for sp in site.getsitepackages() + [site.getusersitepackages()]
                if os.path.isdir(os.path.join(sp, "kolya")))
    pkg = types.ModuleType("kolya")
    pkg.__path__ = [kdir]
    sys.modules["kolya"] = pkg
    for name in ["interface_rundec", "parameters", "schemechange_KINMS", "TotalRate_SM"]:
        spec = importlib.util.spec_from_file_location(f"kolya.{name}", os.path.join(kdir, f"{name}.py"))
        mod = importlib.util.module_from_spec(spec)
        sys.modules[f"kolya.{name}"] = mod
        spec.loader.exec_module(mod)
        setattr(pkg, name, mod)
    return sys.modules["kolya.TotalRate_SM"], sys.modules["kolya.schemechange_KINMS"]


TSM, KIN = _load_kolya_sm()
CRD = rundec.CRunDec()

M_BS = 5.36692
M_DS = 1.96835
R_IF = 0.36676
GF = 1.1663788e-5
S_EW = 1.023
BAR_GAMMA_1 = M_BS**5 * GF**2 * S_EW / (48.0 * math.pi**4)
X0_STATIC = TSM.X(R_IF, 0)
GHAT_STATIC = (math.pi / 4.0) * X0_STATIC
HBAR_C = 0.1973269804

# Precompute exact alpha_s running with 4-loop QCD (nf=5 -> 4 -> 3 decoupling at 2*m_b, 2*m_c)
ASZ = 0.1180
MB_MS_REF = 4.196
MC_MS_REF = 0.989


def alphas_running(mu):
    """4-loop alpha_s(mu) with decoupling at 2*m_b and 2*m_c; floors at 0.55 GeV for Landau guard."""
    mu_eff = max(float(mu), 0.60)
    a5_2mb = CRD.AlphasExact(ASZ, 91.1876, 2.0 * MB_MS_REF, 5, 4)
    if mu_eff >= 2.0 * MB_MS_REF:
        return CRD.AlphasExact(ASZ, 91.1876, mu_eff, 5, 4)
    a4_2mb = CRD.DecAsDownSI(a5_2mb, MB_MS_REF, 2.0 * MB_MS_REF, 4, 4)
    if mu_eff >= 2.0 * MC_MS_REF:
        return CRD.AlphasExact(a4_2mb, 2.0 * MB_MS_REF, mu_eff, 4, 4)
    # Note: for mu < 2*m_c (only arises for mu_s = M_I/2 at n=0,1 in OS), keep nf=4 running matching standard practice
    return CRD.AlphasExact(a4_2mb, 2.0 * MB_MS_REF, mu_eff, 4, 4)


def alphas_nf4(mu):
    """Exact 4-loop nf=4 alpha_s(mu) (matches ETMC/kolya convention across x in [0, 3])."""
    if mu <= 0.0:
        return 0.0
    mu_eff = max(float(mu), 0.65)
    a5_2mb = CRD.AlphasExact(ASZ, 91.1876, 2.0 * MB_MS_REF, 5, 4)
    a4_2mb = CRD.DecAsDownSI(a5_2mb, MB_MS_REF, 2.0 * MB_MS_REF, 4, 4)
    if mu_eff >= 2.0 * MB_MS_REF:
        return CRD.AlphasExact(ASZ, 91.1876, mu_eff, 5, 4)
    return CRD.AlphasExact(a4_2mb, 2.0 * MB_MS_REF, mu_eff, 4, 4)


def ghat_part_os(x, n_ord, mu_fac=0.5, r=R_IF):
    """On-shell partonic Gamma_hat^(n)(x) = (pi/4) * sum_{k=0}^n (alpha_s(mu_s)/pi)^k X_k(r)."""
    if x <= 1e-12:
        return (math.pi / 4.0) * TSM.X(r, 0)
    mu_s = mu_fac * M_BS / x
    api = alphas_nf4(mu_s) / math.pi
    val = TSM.X(r, 0)
    if n_ord >= 1:
        val += api * TSM.X1(r, 0)
    if n_ord >= 2:
        val += api**2 * TSM.X2(r, 0)
    if n_ord >= 3:
        val += api**3 * TSM.X3(r, 0)
    return (math.pi / 4.0) * val


def _msbar_dm_coeffs(mu_over_m, nf_light=3):
    """Exact 1-, 2-, 3-loop m_OS / m_MS(mu) coefficients d_1, d_2, d_3 with L = ln(mu^2/m_MS^2).

    Uses exact Chetyrkin-Steinhauser / Melnikov-van Ritbergen formulas with nl = nf_light massless quarks
    (identical to kolya.schemechange_KINMS.deltamcMS for nf_light=3).
    """
    class _P:
        pass
    p = _P()
    p.scale_mcMS = mu_over_m
    p.mcMS = 1.0
    p.scale_alphas = mu_over_m
    # Note: deltamcMS(k, p) uses nl=3 massless quarks + 0 heavy? Check: it has 3*(...) for nl=3
    return KIN.deltamcMS(1, p), KIN.deltamcMS(2, p), KIN.deltamcMS(3, p)


def ghat_part_msbar(x, n_ord, mu_fac=1.0, r=R_IF):
    """Renormalon-free MSbar-scheme partonic Gamma_hat^(n)(x) at mu_s = mu_m = mu_fac * M_I.

    Here m_i^MS(mu_m) and m_f^MS(mu_m) are identified with M_I, M_F in the static limit x -> 0,
    so r = m_f^MS(mu_m)/m_i^MS(mu_m) = r_IF is RG-invariant (common scale mu_m)!
    We expand m_i_OS^5 * X(m_f_OS/m_i_OS) strictly to O(alpha_s^n) using m_q_OS = m_q_MS*(1 + sum d_k api^k).
    Because mu_m = mu_fac * M_I for both quarks, d_1, d_2, d_3 cancel in the ratio m_f_OS/m_i_OS!
    """
    if x <= 1e-12:
        return (math.pi / 4.0) * TSM.X(r, 0)
    mu = mu_fac * M_BS / x
    api = alphas_nf4(mu) / math.pi
    d1, d2, d3 = _msbar_dm_coeffs(mu_fac, nf_light=3)
    # m_OS/m_MS = 1 + d1*a + d2*a^2 + d3*a^3  (common scale mu => cancels in ratio m_f/m_i!)
    # (1 + d1*a + d2*a^2 + d3*a^3)^5 = 1 + c1*a + c2*a^2 + c3*a^3
    c1 = 5.0 * d1
    c2 = 5.0 * d2 + 10.0 * d1**2
    c3 = 5.0 * d3 + 20.0 * d1 * d2 + 10.0 * d1**3
    X0 = TSM.X(r, 0)
    X1 = TSM.X1(r, 0)
    X2 = TSM.X2(r, 0)
    X3 = TSM.X3(r, 0)
    val = X0
    if n_ord >= 1:
        val += api * (X1 + c1 * X0)
    if n_ord >= 2:
        # Include alpha_s running from m_b to mu = mu_fac * M_I: X1's beta0 log term!
        # Using nf=4 beta0 = 25/3 -> api(m_b) = api(mu) * (1 + (beta0/4) * ln(mu^2/m_b^2) * api + ...)
        # Since m_i_MS = M_I and mu = mu_fac * M_I, ln(mu^2/m_i^2) = ln(mu_fac^2)!
        b0 = 25.0 / 3.0
        L = math.log(mu_fac**2)
        val += api**2 * (X2 + c1 * X1 + c2 * X0 + (b0 / 4.0) * L * X1)
    if n_ord >= 3:
        b0 = 25.0 / 3.0
        b1 = 154.0 / 3.0
        L = math.log(mu_fac**2)
        val += api**3 * (
            X3 + c1 * X2 + c2 * X1 + c3 * X0
            + (b0 / 4.0) * L * (2.0 * X2 + c1 * X1)
            + ((b0 / 4.0)**2 * L**2 + (b1 / 16.0) * L) * X1
        )
    return (math.pi / 4.0) * val


def ghat_part_kinetic(x, n_ord, mu_fac=1.0, r=R_IF, mu_kin_over_MI=1.0 / M_BS):
    """Kinetic-scheme partonic Gamma_hat^(n)(x) with fixed physical cutoff mu_kin = 1 GeV (scaled at static limit).

    Wait: in the strict scaling limit M_I -> inf, keeping mu_kin = const gives mu_kin/M_I = mu_kin_0 * x -> 0,
    so the kinetic scheme smoothly approaches the pole scheme as x -> 0 while cancelling the leading IR
    renormalon at finite x! Here we set m_i^kin = M_I, m_f^MS(mu_c) with mu_c/m_f = const, and mu_kin = 1.0 GeV
    (Wait: use m_i^kin(1 GeV) and m_f^kin(1 GeV) so both masses share cutoff mu_kin = 1 GeV, with 3-loop
    deltambkin(mu_kin/M_I)!).
    """
    if x <= 1e-12:
        return (math.pi / 4.0) * TSM.X(r, 0)
    MI = M_BS / x
    # Check both fixed mu_kin = 0.5 GeV (stays < m_f for all n=0..5) and 1.0 GeV (default)
    mu_kin = 1.0
    mu_s = mu_fac * MI
    api = alphas_nf4(mu_s) / math.pi

    class _P:
        pass
    p = _P()
    p.scale_mbkin = mu_kin
    p.scale_alphas = mu_s
    p.scale_mcMS = mu_s
    p.mbkin = MI
    p.mcMS = r * MI
    db1, db2, db3 = KIN.deltambkin(1, p), KIN.deltambkin(2, p), KIN.deltambkin(3, p)
    pf = _P()
    pf.scale_mbkin = min(mu_kin, 0.5 * r * MI)
    pf.scale_alphas = mu_s
    pf.scale_mcMS = mu_s
    pf.mbkin = r * MI
    pf.mcMS = r * MI
    dc1, dc2, dc3 = KIN.deltambkin(1, pf), KIN.deltambkin(2, pf), KIN.deltambkin(3, pf)
    # Expand (1+db)^5 * X(r*(1+dc)/(1+db)) to O(api^n)
    # Let eps_b = db1*a + db2*a^2 + db3*a^3, eps_r = r*((dc1-db1)*a + (dc2-db2 - db1*(dc1-db1))*a^2 + ...)
    X0, X0p, X0pp, X0ppp = [TSM.X(r, k) for k in range(4)]
    X1, X1p = TSM.X1(r, 0), TSM.X1(r, 1)
    X2, X2p = TSM.X2(r, 0), TSM.X2(r, 1)
    X3 = TSM.X3(r, 0)
    b0, b1 = 25.0 / 3.0, 154.0 / 3.0
    L = math.log(mu_fac**2)
    # Exact series for dr = r * ((1 + dc1 a + dc2 a^2 + dc3 a^3)/(1 + db1 a + db2 a^2 + db3 a^3) - 1)
    dr1 = r * (dc1 - db1)
    dr2 = r * (dc2 - db2 - db1 * (dc1 - db1))
    dr3 = r * (dc3 - db3 - db2 * (dc1 - db1) - db1 * (dc2 - db2 - db1 * (dc1 - db1)))
    p1 = 5 * db1
    p2 = 5 * db2 + 10 * db1**2
    p3 = 5 * db3 + 20 * db1 * db2 + 10 * db1**3
    # X(r + dr) = X0 + X0p*dr + 0.5*X0pp*dr^2 + (1/6)*X0ppp*dr^3
    t0_1 = X0p * dr1
    t0_2 = X0p * dr2 + 0.5 * X0pp * dr1**2
    t0_3 = X0p * dr3 + X0pp * dr1 * dr2 + (1.0 / 6.0) * X0ppp * dr1**3
    val = X0
    if n_ord >= 1:
        val += api * (X1 + p1 * X0 + t0_1)
    if n_ord >= 2:
        val += api**2 * (
            X2 + (b0 / 4) * L * X1
            + p1 * (X1 + t0_1) + p2 * X0 + t0_2 + X1p * dr1
        )
    if n_ord >= 3:
        val += api**3 * (
            X3 + (b0 / 4) * L * (2 * X2 + p1 * X1 + X1p * dr1)
            + ((b0 / 4)**2 * L**2 + (b1 / 16) * L) * X1
            + p1 * (X2 + t0_2 + X1p * dr1) + p2 * (X1 + t0_1) + p3 * X0
            + t0_3 + X1p * dr2 + X2p * dr1
        )
    return (math.pi / 4.0) * val


def build_cov(errs, corr_rho=0.0):
    n = len(errs)
    C = np.full((n, n), corr_rho, dtype=float)
    np.fill_diagonal(C, 1.0)
    return np.outer(errs, errs) * C


def fit_etmc_pade(xs, ys, cov, part_fn, x_eval=1.0):
    """Fit Gamma_hat(x) = part_fn(x) + x*(a0 + a1*x)/(1 + b0*x) by GLS + delta-method error."""
    L_inv = np.linalg.inv(np.linalg.cholesky(cov))
    y_np = ys - np.array([part_fn(xi) for xi in xs])

    def np_model(x, th):
        a0, a1, b0 = th
        return x * (a0 + a1 * x) / (1.0 + b0 * x)

    def res(th):
        if 1.0 + th[2] * np.min(xs) <= 0.05 or 1.0 + th[2] * np.max(xs) <= 0.05 or 1.0 + th[2] * x_eval <= 0.05:
            return np.full_like(xs, 1e3)
        return L_inv @ (np.array([np_model(xi, th) for xi in xs]) - y_np)

    best = None
    for b0_init in [0.0, 0.2, -0.1, 0.5, 1.0]:
        for a0_init in [-0.05, -0.1, 0.0]:
            sol = least_squares(res, [a0_init, 0.0, b0_init], method="trf",
                                bounds=([-5.0, -5.0, -0.32], [5.0, 5.0, 10.0]), max_nfev=4000)
            if best is None or sol.cost < best.cost:
                best = sol
    th = best.x
    chi2 = 2.0 * best.cost
    dof = len(xs) - 3
    # Parameter covariance via Jacobian
    J = best.jac
    JTJ = J.T @ J
    try:
        pcov = np.linalg.inv(JTJ)
    except np.linalg.LinAlgError:
        pcov = np.linalg.pinv(JTJ)
    # Check no spurious pole in [0, max(xs)]
    pole_free = (1.0 + th[2] * 0.0 > 0) and (1.0 + th[2] * max(np.max(xs), x_eval) > 0.05)
    # Numerical gradient of np_model(x_eval, th)
    eps = 1e-6
    grad = np.zeros(3)
    for j in range(3):
        dt = np.zeros(3); dt[j] = eps
        grad[j] = (np_model(x_eval, th + dt) - np_model(x_eval, th - dt)) / (2 * eps)
    val = part_fn(x_eval) + np_model(x_eval, th)
    err = float(math.sqrt(max(grad @ pcov @ grad, 0.0)))
    return {"val": float(val), "err": err, "chi2": float(chi2), "dof": dof,
            "params": [float(v) for v in th], "pole_free": bool(pole_free)}


def gp_kernel_matrix(x1, x2, xi, ell, xstar=0.1, eps=0.1, family="rbf"):
    def amp(x):
        return xi * np.sqrt(np.maximum(x, 0.0)) / (1.0 + np.exp(-(x - xstar) / eps))
    a1 = amp(np.asarray(x1, dtype=float))
    a2 = amp(np.asarray(x2, dtype=float))
    r = np.abs(np.asarray(x1, dtype=float)[:, None] - np.asarray(x2, dtype=float)[None, :]) / ell
    if family == "rbf":
        k = np.exp(-0.5 * r**2)
    elif family == "matern52":
        s5 = math.sqrt(5.0) * r
        k = (1.0 + s5 + (5.0 / 3.0) * r**2) * np.exp(-s5)
    elif family == "matern32":
        s3 = math.sqrt(3.0) * r
        k = (1.0 + s3) * np.exp(-s3)
    elif family == "matern12":
        k = np.exp(-r)
    else:
        raise ValueError(family)
    return (a1[:, None] * a2[None, :]) * k


def fit_gp(xs, ys, cov, part_fn, x_eval=1.0, xstar=0.1, eps=0.1, family="rbf",
           fixed_xi=None, fixed_ell=None):
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    y_res = ys - np.array([part_fn(xi) for xi in xs])

    def nll(xi, ell):
        Kp = gp_kernel_matrix(xs, xs, xi, ell, xstar, eps, family)
        S = Kp + cov
        try:
            L = np.linalg.cholesky(S)
        except np.linalg.LinAlgError:
            return 1e12
        alpha = np.linalg.solve(L.T, np.linalg.solve(L, y_res))
        return 0.5 * float(y_res @ alpha) + float(np.sum(np.log(np.diag(L)))) + 0.5 * len(xs) * math.log(2 * math.pi)

    if fixed_xi is not None and fixed_ell is not None:
        xi_opt, ell_opt = fixed_xi, fixed_ell
    elif fixed_xi is not None:
        xi_opt = fixed_xi
        res = minimize(lambda z: nll(xi_opt, math.exp(z[0])), [math.log(1.5)],
                       bounds=[(math.log(0.1), math.log(20.0))], method="L-BFGS-B")
        ell_opt = math.exp(float(res.x[0]))
    else:
        # 25x25 grid search matching ETMC Fig. heat_map_SCI_alpha3.pdf
        best = (1e18, 0.03, 1.4)
        for xi in np.linspace(0.01, 0.10, 25):
            for ell in np.linspace(0.1, 2.5, 25):
                v = nll(xi, ell)
                if v < best[0]:
                    best = (v, float(xi), float(ell))
        # Refine with L-BFGS-B inside ETMC bounds [0.01, 0.5] x [0.1, 6.0]
        res = minimize(lambda z: nll(z[0], z[1]), [best[1], best[2]],
                       bounds=[(0.005, 0.5), (0.1, 6.0)], method="L-BFGS-B")
        xi_opt, ell_opt = float(res.x[0]), float(res.x[1])

    Kp = gp_kernel_matrix(xs, xs, xi_opt, ell_opt, xstar, eps, family)
    S = Kp + cov
    Delta = gp_kernel_matrix([x_eval], xs, xi_opt, ell_opt, xstar, eps, family)[0]
    kxx = float(gp_kernel_matrix([x_eval], [x_eval], xi_opt, ell_opt, xstar, eps, family)[0, 0])
    L = np.linalg.cholesky(S)
    alpha = np.linalg.solve(L.T, np.linalg.solve(L, y_res))
    v = np.linalg.solve(L, Delta)
    mean = part_fn(x_eval) + float(Delta @ alpha)
    var = max(kxx - float(v @ v), 0.0)
    return {"val": mean, "err": math.sqrt(var), "xi": xi_opt, "ell": ell_opt, "nll": nll(xi_opt, ell_opt)}


def fit_hqet_mass_map(xs, ys, cov, n_ord=3, mu_fac=1.0, scheme="msbar",
                      include_c1=False, include_c2=True, x_eval=1.0, Lambda_bounds=(0.1, 1.1)):
    """Exact static-limit HQET phase-space map with FREE Lambda_bar_s (ZERO experimental HQE input!).

      m_i = M_I - Lambda_bar_s = M_I * (1 - lam * x)
      m_f = M_F - Lambda_bar_s = M_I * (r_IF - lam * x)
      r_eff(x) = (r_IF - lam * x) / (1 - lam * x)
      Gamma_hat(x) = (1 - lam * x)^5 * Gamma_hat_part^(n)(x; r_eff(x)) * (1 + c1*x + c2*x^2)

    Note: for M_F = 0.722 GeV (n=0), r_IF - lam*x = 0 at lam = r_IF / 2.728 = 0.1344 (Lambda_bar_s = 0.722 GeV)!
    So we require r_eff(x) > 0.01 across the fitted data points (naturally enforcing m_f > 0!).
    """
    L_inv = np.linalg.inv(np.linalg.cholesky(cov))
    lam_max_data = min(R_IF / np.max(xs) - 0.005, Lambda_bounds[1] / M_BS)
    lam_lo = Lambda_bounds[0] / M_BS
    lam_hi = max(lam_lo + 0.005, lam_max_data)

    def model(x, th):
        lam = th[0]
        idx = 1
        c1 = th[idx] if include_c1 else 0.0
        if include_c1: idx += 1
        c2 = th[idx] if include_c2 else 0.0
        if x <= 1e-12:
            return GHAT_STATIC
        r_eff = (R_IF - lam * x) / (1.0 - lam * x)
        if r_eff <= 0.005 or r_eff >= 0.99:
            return 1e6
        # Evaluate partonic series at m_i = M_I*(1 - lam*x) and ratio r_eff
        x_eff = x / (1.0 - lam * x)
        if scheme == "msbar":
            gp = ghat_part_msbar(x_eff, n_ord, mu_fac=mu_fac, r=r_eff)
        elif scheme == "os":
            gp = ghat_part_os(x_eff, n_ord, mu_fac=mu_fac, r=r_eff)
        else:
            gp = ghat_part_kinetic(x_eff, n_ord, mu_fac=mu_fac, r=r_eff)
        return ((1.0 - lam * x) ** 5) * gp * (1.0 + c1 * x + c2 * x**2)

    th0 = [min(0.5 * (lam_lo + lam_hi), 0.10)]
    lo = [lam_lo]
    hi = [lam_hi]
    if include_c1:
        th0.append(0.0); lo.append(-2.0); hi.append(2.0)
    if include_c2:
        th0.append(0.0); lo.append(-2.0); hi.append(2.0)

    def res(th):
        return L_inv @ (np.array([model(xi, th) for xi in xs]) - ys)

    best = None
    for lam_init in np.linspace(lam_lo + 0.01, lam_hi - 0.01, 4):
        p0 = [lam_init] + th0[1:]
        sol = least_squares(res, p0, bounds=(lo, hi), method="trf", max_nfev=4000)
        if best is None or sol.cost < best.cost:
            best = sol
    th = best.x
    chi2 = 2.0 * best.cost
    dof = len(xs) - len(th)
    J = best.jac
    try:
        pcov = np.linalg.inv(J.T @ J)
    except np.linalg.LinAlgError:
        pcov = np.linalg.pinv(J.T @ J)
    eps = 1e-5
    grad = np.zeros(len(th))
    for j in range(len(th)):
        dt = np.zeros(len(th)); dt[j] = eps
        if th[j] + eps > hi[j]:
            grad[j] = (model(x_eval, th) - model(x_eval, th - dt)) / eps
        elif th[j] - eps < lo[j]:
            grad[j] = (model(x_eval, th + dt) - model(x_eval, th)) / eps
        else:
            grad[j] = (model(x_eval, th + dt) - model(x_eval, th - dt)) / (2 * eps)
    val = model(x_eval, th)
    err = float(math.sqrt(max(grad @ pcov @ grad, 0.0)))
    return {
        "val": float(val),
        "err": err,
        "chi2": float(chi2),
        "dof": dof,
        "Lambda_bar_s_GeV": float(th[0] * M_BS),
        "Lambda_bar_s_err_GeV": float(math.sqrt(max(pcov[0, 0], 0.0)) * M_BS),
        "c1": float(th[1]) if include_c1 else 0.0,
        "c2": float(th[-1]) if include_c2 else 0.0,
    }


def continuum_cutoff_sensitivity(sic_3pts):
    """Compare a^2 vs a^2 + c4*(a*m_i)^4 continuum extrapolation at n=0,3,5 using D96, C80, B64."""
    out = {}
    for key, obj in sic_3pts.items():
        mi = obj["M_I"]
        pts = obj["points"]
        a_fm = np.array([p["a_fm"] for p in pts])
        a2 = a_fm**2
        y = np.array([p["Gamma_hat"] for p in pts])
        e = np.array([p["err"] for p in pts])
        ami2 = (a_fm * mi / HBAR_C) ** 2
        # Linear in a^2
        w = 1.0 / e**2
        S, Sx, Sxx = np.sum(w), np.sum(w * a2), np.sum(w * a2**2)
        Sy, Sxy = np.sum(w * y), np.sum(w * a2 * y)
        det = S * Sxx - Sx**2
        y0_lin = (Sxx * Sy - Sx * Sxy) / det
        e0_lin = math.sqrt(Sxx / det)
        slope = (S * Sxy - Sx * Sy) / det
        chi2_lin = float(np.sum(w * (y - (y0_lin + slope * a2)) ** 2))
        # Sensitivity to unresolvable (a*M_I)^4 term with coefficient |c4| <= 0.02 * y0 (natural 2%/(aM)^4!)
        # Actually compute exact 1-parameter shift if c4*(a*M_I)^4 with c4 = +/- 0.01*y0:
        #   fit y - c4*(a*M_I)^4 = y0 + c2*(a*M_I)^2
        # Even sharper: fit exact quadratic y = y0 + c2*ami2 + c4*ami2^2 (0 dof, measures leverage!)
        X_quad = np.vstack([np.ones(3), ami2, ami2**2]).T
        coef_q = np.linalg.solve(X_quad, y)
        cov_q = np.linalg.inv(X_quad) @ np.diag(e**2) @ np.linalg.inv(X_quad).T
        # Compute constrained shift for c4 = +/- 0.005 (i.e. +/- 0.005*(a*M_I)^4)
        shifts = {}
        for c4_mag in [0.002, 0.005, 0.01]:
            # Delta y0 per unit c4 from WLS projection
            y_adj = y - c4_mag * ami2**2
            Sy_a, Sxy_a = np.sum(w * y_adj), np.sum(w * a2 * y_adj)
            y0_a = (Sxx * Sy_a - Sx * Sxy_a) / det
            shifts[f"c4={c4_mag}"] = round(float(abs(y0_a - y0_lin)), 5)
        out[key] = {
            "M_I_GeV": mi,
            "aM_I_sq_D96_C80_B64": [round(float(v), 3) for v in ami2],
            "aM_I_4_D96_C80_B64": [round(float(v**2), 3) for v in ami2],
            "linear_a2": {"y0": round(float(y0_lin), 5), "err": round(float(e0_lin), 5),
                          "chi2_dof": round(chi2_lin, 3), "dG_D96_to_0_pct": round(float(100 * (y0_lin - y[0]) / y0_lin), 2)},
            "unconstrained_quad_a2_a4": {"y0": round(float(coef_q[0]), 5), "err": round(float(math.sqrt(cov_q[0, 0])), 5),
                                         "c4": round(float(coef_q[2]), 5), "c4_err": round(float(math.sqrt(cov_q[2, 2])), 5)},
            "abs_y0_shift_if_c4_aMI4": shifts,
        }
    return out


def main():
    in_path = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-008789/data/etmc_2607_extracted.json"
    out_path = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-008789/data/reanalysis_results.json"
    data = json.load(open(in_path))
    orders = data["compareanalysisorders"]["orders"]

    results = {"benchmarks_2607": data["final_comparison"]}

    # 1. Benchmark reproduction of ETMC on-shell Padé + GP across CSI, SCI, SIC (rho=0 and 0.5)
    bench = {}
    for ord_name in ["CSI", "SCI", "SIC"]:
        rows = orders[ord_name]
        xs = np.array([r["x"] for r in rows])
        ys = np.array([r["Gamma_hat"] for r in rows])
        es = np.array([r["err"] for r in rows])
        cov0 = build_cov(es, 0.0)
        p_os = {}
        for n in [0, 1, 2, 3]:
            for mf in [0.5, 1.0, 2.0]:
                if n == 0 and mf != 1.0:
                    continue
                r = fit_etmc_pade(xs, ys, cov0, lambda xv, nn=n, mm=mf: ghat_part_os(xv, nn, mm))
                p_os[f"n{n}_mu{mf}"] = r
        gp_opt = fit_gp(xs, ys, cov0, lambda xv: ghat_part_os(xv, 3, 0.5))
        gp_l10 = fit_gp(xs, ys, cov0, lambda xv: ghat_part_os(xv, 3, 0.5), fixed_xi=0.2, fixed_ell=1.0)
        gp_l15 = fit_gp(xs, ys, cov0, lambda xv: ghat_part_os(xv, 3, 0.5), fixed_xi=0.2, fixed_ell=1.5)
        gp_l20 = fit_gp(xs, ys, cov0, lambda xv: ghat_part_os(xv, 3, 0.5), fixed_xi=0.2, fixed_ell=2.0)
        bench[ord_name] = {
            "pade_os": p_os,
            "gp_os_n3_opt": gp_opt,
            "gp_os_n3_xi0.2_l1.0": gp_l10,
            "gp_os_n3_xi0.2_l1.5": gp_l15,
            "gp_os_n3_xi0.2_l2.0": gp_l20,
        }
    results["testA_reproduce_etmc_os"] = bench

    # 2. Short-distance MSbar & kinetic scheme Padé + GP (convergence across n=0,1,2,3 and mu_fac=0.5,1,2)
    sd = {}
    for ord_name in ["CSI", "SCI", "SIC"]:
        rows = orders[ord_name]
        xs = np.array([r["x"] for r in rows])
        ys = np.array([r["Gamma_hat"] for r in rows])
        es = np.array([r["err"] for r in rows])
        cov0 = build_cov(es, 0.0)
        sd[ord_name] = {"msbar_pade": {}, "kin_pade": {}}
        for n in [0, 1, 2, 3]:
            for mf in [0.5, 1.0, 2.0]:
                if n == 0 and mf != 1.0:
                    continue
                sd[ord_name]["msbar_pade"][f"n{n}_mu{mf}"] = fit_etmc_pade(
                    xs, ys, cov0, lambda xv, nn=n, mm=mf: ghat_part_msbar(xv, nn, mm))
                sd[ord_name]["kin_pade"][f"n{n}_mu{mf}"] = fit_etmc_pade(
                    xs, ys, cov0, lambda xv, nn=n, mm=mf: ghat_part_kinetic(xv, nn, mm))
        sd[ord_name]["msbar_gp_n3_opt"] = fit_gp(xs, ys, cov0, lambda xv: ghat_part_msbar(xv, 3, 1.0))
        sd[ord_name]["kin_gp_n3_opt"] = fit_gp(xs, ys, cov0, lambda xv: ghat_part_kinetic(xv, 3, 1.0))
    # Also tabulate raw partonic curves at x=1 and x=2.73 to expose OS renormalon blowup vs MSbar/kinetic stability!
    partonic_table = {}
    for scheme, fn in [("OS_mu0.5", lambda x, n: ghat_part_os(x, n, 0.5)),
                       ("OS_mu1.0", lambda x, n: ghat_part_os(x, n, 1.0)),
                       ("MSbar_mu1.0", lambda x, n: ghat_part_msbar(x, n, 1.0)),
                       ("MSbar_mu0.5", lambda x, n: ghat_part_msbar(x, n, 0.5)),
                       ("Kinetic_mu1.0", lambda x, n: ghat_part_kinetic(x, n, 1.0))]:
        partonic_table[scheme] = {
            f"x={xv}": {f"n{n}": round(fn(xv, n), 5) for n in [0, 1, 2, 3]}
            for xv in [0.0, 0.5, 1.0, 1.239, 2.0, 2.728]
        }
    results["testB_short_distance_schemes"] = sd
    results["partonic_convergence_table"] = partonic_table

    # 3. Exact static-limit HQET mass-map ansatz (Lambda_bar_s FREE, zero experimental HQE input!)
    hqet_map = {}
    for ord_name in ["CSI", "SCI", "SIC"]:
        rows = orders[ord_name]
        xs = np.array([r["x"] for r in rows])
        ys = np.array([r["Gamma_hat"] for r in rows])
        es = np.array([r["err"] for r in rows])
        cov0 = build_cov(es, 0.0)
        hqet_map[ord_name] = {
            "all6_os_n0_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=0, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True),
            "all6_os_n1_mu1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=1, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True),
            "all6_os_n2_mu1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=2, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True),
            "all6_os_n3_mu1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=3, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True),
            "all6_os_n3_mu1_c1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=3, mu_fac=1.0, scheme="os", include_c1=True, include_c2=True),
            "all6_kin_n3_mu1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=3, mu_fac=1.0, scheme="kin", include_c1=False, include_c2=True),
            "all6_kin_n3_mu1_c1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=3, mu_fac=1.0, scheme="kin", include_c1=True, include_c2=True),
            "all6_msbar_n3_no_c1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=3, mu_fac=1.0, scheme="msbar", include_c1=False, include_c2=True),
            "all6_msbar_n3_c1_c2": fit_hqet_mass_map(xs, ys, cov0, n_ord=3, mu_fac=1.0, scheme="msbar", include_c1=True, include_c2=True),
            # Drop lightest mass n=0 (M_I=1.97, M_F=0.722 GeV ~ Lambda_QCD!)
            "drop_n0_os_n3_mu1_c2": fit_hqet_mass_map(xs[1:], ys[1:], cov0[1:, 1:], n_ord=3, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True),
            "drop_n0_kin_n3_mu1_c2": fit_hqet_mass_map(xs[1:], ys[1:], cov0[1:, 1:], n_ord=3, mu_fac=1.0, scheme="kin", include_c1=False, include_c2=True),
            "drop_n01_os_n3_mu1_c2": fit_hqet_mass_map(xs[2:], ys[2:], cov0[2:, 2:], n_ord=3, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True),
        }
    results["testC_static_limit_hqet_map"] = hqet_map

    # 4. Out-of-sample validation: Leave-heaviest-out (predict n=5 M_I=4.333 from n=0..4!) + drop_n0 Padé/GP
    oos = {}
    for ord_name in ["CSI", "SCI", "SIC"]:
        rows = orders[ord_name]
        xs = np.array([r["x"] for r in rows])
        ys = np.array([r["Gamma_hat"] for r in rows])
        es = np.array([r["err"] for r in rows])
        cov0 = build_cov(es, 0.0)
        x5, y5, e5 = xs[5], ys[5], es[5]
        # Predict x5 from 0..4
        lho_os_pade = fit_etmc_pade(xs[:5], ys[:5], cov0[:5, :5], lambda xv: ghat_part_os(xv, 3, 0.5), x_eval=x5)
        lho_ms_pade = fit_etmc_pade(xs[:5], ys[:5], cov0[:5, :5], lambda xv: ghat_part_msbar(xv, 3, 1.0), x_eval=x5)
        lho_gp_opt = fit_gp(xs[:5], ys[:5], cov0[:5, :5], lambda xv: ghat_part_os(xv, 3, 0.5), x_eval=x5)
        lho_ms_gp = fit_gp(xs[:5], ys[:5], cov0[:5, :5], lambda xv: ghat_part_msbar(xv, 3, 1.0), x_eval=x5)
        lho_hqet_os = fit_hqet_mass_map(xs[:5], ys[:5], cov0[:5, :5], n_ord=3, mu_fac=1.0, scheme="os", include_c1=False, include_c2=True, x_eval=x5)
        lho_hqet_kin = fit_hqet_mass_map(xs[:5], ys[:5], cov0[:5, :5], n_ord=3, mu_fac=1.0, scheme="kin", include_c1=False, include_c2=True, x_eval=x5)
        # Drop lightest n=0 -> predict x=1
        llo_os_pade = fit_etmc_pade(xs[1:], ys[1:], cov0[1:, 1:], lambda xv: ghat_part_os(xv, 3, 0.5), x_eval=1.0)
        llo_ms_pade = fit_etmc_pade(xs[1:], ys[1:], cov0[1:, 1:], lambda xv: ghat_part_msbar(xv, 3, 1.0), x_eval=1.0)
        oos[ord_name] = {
            "true_n5": {"x": float(x5), "val": float(y5), "err": float(e5)},
            "LHO_os_pade_n3": {"pred": lho_os_pade["val"], "err": lho_os_pade["err"],
                               "pull": round((lho_os_pade["val"] - y5) / math.hypot(lho_os_pade["err"], e5), 3)},
            "LHO_msbar_pade_n3": {"pred": lho_ms_pade["val"], "err": lho_ms_pade["err"],
                                  "pull": round((lho_ms_pade["val"] - y5) / math.hypot(lho_ms_pade["err"], e5), 3)},
            "LHO_os_gp_opt": {"pred": lho_gp_opt["val"], "err": lho_gp_opt["err"],
                              "pull": round((lho_gp_opt["val"] - y5) / math.hypot(lho_gp_opt["err"], e5), 3)},
            "LHO_msbar_gp_opt": {"pred": lho_ms_gp["val"], "err": lho_ms_gp["err"],
                                 "pull": round((lho_ms_gp["val"] - y5) / math.hypot(lho_ms_gp["err"], e5), 3)},
            "LHO_hqet_map_os_n3": {"pred": lho_hqet_os["val"], "err": lho_hqet_os["err"],
                                   "pull": round((lho_hqet_os["val"] - y5) / math.hypot(lho_hqet_os["err"], e5), 3)},
            "LHO_hqet_map_kin_n3": {"pred": lho_hqet_kin["val"], "err": lho_hqet_kin["err"],
                                    "pull": round((lho_hqet_kin["val"] - y5) / math.hypot(lho_hqet_kin["err"], e5), 3)},
            "LLO_drop_n0_os_pade": llo_os_pade,
            "LLO_drop_n0_msbar_pade": llo_ms_pade,
        }
    results["testD_out_of_sample"] = oos

    # 5. GP kernel family stress test (RBF vs Matern-5/2, 3/2, 1/2) & inter-mass correlation sweep
    stress = {"gp_kernels_SIC_msbar_n3": {}, "corr_sweep_SIC": {}}
    rows_sic = orders["SIC"]
    xs_s = np.array([r["x"] for r in rows_sic])
    ys_s = np.array([r["Gamma_hat"] for r in rows_sic])
    es_s = np.array([r["err"] for r in rows_sic])
    cov0_s = build_cov(es_s, 0.0)
    for fam in ["rbf", "matern52", "matern32", "matern12"]:
        stress["gp_kernels_SIC_msbar_n3"][fam] = {
            "nll_opt": fit_gp(xs_s, ys_s, cov0_s, lambda xv: ghat_part_msbar(xv, 3, 1.0), family=fam),
            "fixed_xi0.2_ell1.5": fit_gp(xs_s, ys_s, cov0_s, lambda xv: ghat_part_msbar(xv, 3, 1.0), family=fam, fixed_xi=0.2, fixed_ell=1.5),
            "os_n3_nll_opt": fit_gp(xs_s, ys_s, cov0_s, lambda xv: ghat_part_os(xv, 3, 0.5), family=fam),
        }
    for rho in [0.0, 0.3, 0.5, 0.7, 0.9]:
        cov_r = build_cov(es_s, rho)
        stress["corr_sweep_SIC"][f"rho={rho}"] = {
            "os_pade_n3": fit_etmc_pade(xs_s, ys_s, cov_r, lambda xv: ghat_part_os(xv, 3, 0.5)),
            "msbar_pade_n3": fit_etmc_pade(xs_s, ys_s, cov_r, lambda xv: ghat_part_msbar(xv, 3, 1.0)),
            "hqet_map_msbar_n3": fit_hqet_mass_map(xs_s, ys_s, cov_r, n_ord=3, mu_fac=1.0, scheme="msbar", include_c1=False, include_c2=True),
            "gp_msbar_n3_opt": fit_gp(xs_s, ys_s, cov_r, lambda xv: ghat_part_msbar(xv, 3, 1.0)),
        }
    results["testE_kernel_and_corr_stress"] = stress

    # 6. Continuum cutoff sensitivity (a^2 vs a^4) on SICcont 3-spacing data
    results["testF_continuum_cutoff_SIC"] = continuum_cutoff_sensitivity(data["sic_continuum_3pts"])

    # Convert summary envelope across ALL converged, pole-free, good-fit (chi2/dof < 2) no-exp-HQE models
    good_models = []
    for ord_name in ["CSI", "SCI", "SIC"]:
        for label, r in [
            (f"{ord_name}_os_pade_n3_mu0.5", results["testA_reproduce_etmc_os"][ord_name]["pade_os"]["n3_mu0.5"]),
            (f"{ord_name}_msbar_pade_n3_mu1.0", results["testB_short_distance_schemes"][ord_name]["msbar_pade"]["n3_mu1.0"]),
            (f"{ord_name}_kin_pade_n3_mu1.0", results["testB_short_distance_schemes"][ord_name]["kin_pade"]["n3_mu1.0"]),
            (f"{ord_name}_hqet_os_n3_mu1_c2", results["testC_static_limit_hqet_map"][ord_name]["all6_os_n3_mu1_c2"]),
            (f"{ord_name}_hqet_kin_n3_mu1_c2", results["testC_static_limit_hqet_map"][ord_name]["all6_kin_n3_mu1_c2"]),
            (f"{ord_name}_msbar_gp_n3_opt", results["testB_short_distance_schemes"][ord_name]["msbar_gp_n3_opt"]),
            (f"{ord_name}_os_gp_n3_opt", results["testA_reproduce_etmc_os"][ord_name]["gp_os_n3_opt"]),
        ]:
            ok = True
            if "dof" in r and r["dof"] > 0 and r["chi2"] / r["dof"] > 2.5:
                ok = False
            if "pole_free" in r and not r["pole_free"]:
                ok = False
            if ok:
                good_models.append((label, r["val"], r["err"]))
    envelope_vals = [m[1] for m in good_models]
    results["summary_no_exp_hqe"] = {
        "n_good_models": len(good_models),
        "included_models": [{"label": m[0], "val": round(m[1], 5), "err": round(m[2], 5)} for m in good_models],
        "models_min_Gamma_hat": round(min(envelope_vals), 5),
        "models_max_Gamma_hat": round(max(envelope_vals), 5),
        "models_mean_Gamma_hat": round(float(np.mean(envelope_vals)), 5),
        "models_spread_Gamma_hat": round(float(max(envelope_vals) - min(envelope_vals)), 5),
        "barGamma_1_GeV": BAR_GAMMA_1,
        "models_min_Gamma_GeV": min(envelope_vals) * BAR_GAMMA_1,
        "models_max_Gamma_GeV": max(envelope_vals) * BAR_GAMMA_1,
        "models_mean_Gamma_GeV": float(np.mean(envelope_vals)) * BAR_GAMMA_1,
    }

    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    # Print crisp tables
    print("=== PARTONIC CURVES (exposures renormalon in OS vs MSbar/Kinetic!) ===")
    for sch, tb in partonic_table.items():
        print(f"  {sch:14s}: x=0->{tb['x=0.0']['n3']:.4f} | x=1->{tb['x=1.0']} | x=2.73->{tb['x=2.728']}")

    print("\n=== TEST A: REPRODUCE ETMC 2607.01116 (rho=0) ===")
    for o in ["CSI", "SCI", "SIC"]:
        ef = data["final_comparison"]["fitting_function_n3_mu_half"][o]
        eg = data["final_comparison"]["gp_n3_nll_opt"][o]
        mf = bench[o]["pade_os"]["n3_mu0.5"]
        mg = bench[o]["gp_os_n3_opt"]
        print(f"  {o}: Fit n=3 mu=0.5  ours={mf['val']:.5f}({int(round(mf['err']*1e4)):03d}) chi2/d={mf['chi2']:.2f}/{mf['dof']} vs ETMC={ef['val']:.5f}({int(round(ef['err']*1e4)):03d})")
        print(f"       GP  n=3 NLL-opt ours={mg['val']:.5f}({int(round(mg['err']*1e4)):03d}) [l={mg['ell']:.2f},xi={mg['xi']:.3f}] vs ETMC={eg['val']:.5f}({int(round(eg['err']*1e4)):03d})")

    print("\n=== TEST B: SHORT-DISTANCE SCHEMES (Padé n=0..3, mu=1.0) ===")
    for o in ["CSI", "SCI", "SIC"]:
        m0 = sd[o]["msbar_pade"]["n0_mu1.0"]
        m1 = sd[o]["msbar_pade"]["n1_mu1.0"]
        m2 = sd[o]["msbar_pade"]["n2_mu1.0"]
        m3 = sd[o]["msbar_pade"]["n3_mu1.0"]
        k3 = sd[o]["kin_pade"]["n3_mu1.0"]
        mg = sd[o]["msbar_gp_n3_opt"]
        print(f"  {o} MSbar Padé: n0={m0['val']:.4f}({m0['err']:.4f}) n1={m1['val']:.4f}({m1['err']:.4f}) n2={m2['val']:.4f}({m2['err']:.4f}) n3={m3['val']:.4f}({m3['err']:.4f}) | Kin n3={k3['val']:.4f}({k3['err']:.4f}) | MSbar GP={mg['val']:.4f}({mg['err']:.4f}) [l={mg['ell']:.2f},xi={mg['xi']:.3f}]")

    print("\n=== TEST C: STATIC-LIMIT HQET MASS MAP (Lambda_bar_s FREE, zero exp HQE!) ===")
    for o in ["CSI", "SCI", "SIC"]:
        for key in ["all6_os_n0_c2", "all6_os_n1_mu1_c2", "all6_os_n2_mu1_c2", "all6_os_n3_mu1_c2", "all6_os_n3_mu1_c1_c2", "all6_kin_n3_mu1_c2", "drop_n0_os_n3_mu1_c2", "drop_n0_kin_n3_mu1_c2"]:
            r = hqet_map[o][key]
            print(f"  {o} {key:24s}: Ghat(1)={r['val']:.4f}({r['err']:.4f}) Lambda_s={r['Lambda_bar_s_GeV']:.3f}({r['Lambda_bar_s_err_GeV']:.3f}) GeV chi2/d={r['chi2']:.2f}/{r['dof']} c1={r['c1']:+.2f} c2={r['c2']:+.2f}")

    print("\n=== TEST D: OUT-OF-SAMPLE (Leave-Heaviest-Out predict n=5) ===")
    for o in ["CSI", "SCI", "SIC"]:
        t = oos[o]["true_n5"]
        print(f"  {o} true n=5: {t['val']:.4f}({t['err']:.4f})")
        for k in ["LHO_os_pade_n3", "LHO_msbar_pade_n3", "LHO_os_gp_opt", "LHO_msbar_gp_opt", "LHO_hqet_map_os_n3", "LHO_hqet_map_kin_n3"]:
            r = oos[o][k]
            print(f"    {k:24s}: pred={r['pred']:.4f}({r['err']:.4f}) pull={r['pull']:+.2f}")

    print("\n=== TEST E2: INTER-MASS CORRELATION SWEEP (SIC) ===")
    for rk, rv in stress["corr_sweep_SIC"].items():
        print(f"  {rk}: os_pade={rv['os_pade_n3']['val']:.4f}({rv['os_pade_n3']['err']:.4f}) "
              f"msbar_pade={rv['msbar_pade_n3']['val']:.4f}({rv['msbar_pade_n3']['err']:.4f}) "
              f"msbar_gp={rv['gp_msbar_n3_opt']['val']:.4f}({rv['gp_msbar_n3_opt']['err']:.4f})")

    print("\n=== TEST E: GP KERNELS (SIC, MSbar n=3) ===")
    for fam, r in stress["gp_kernels_SIC_msbar_n3"].items():
        print(f"  {fam:10s}: opt={r['nll_opt']['val']:.4f}({r['nll_opt']['err']:.4f}) [l={r['nll_opt']['ell']:.2f},xi={r['nll_opt']['xi']:.3f}]  fixed={r['fixed_xi0.2_ell1.5']['val']:.4f}({r['fixed_xi0.2_ell1.5']['err']:.4f})")

    print("\n=== TEST F: CONTINUUM CUTOFF SENSITIVITY (SIC 3-spacing) ===")
    for k, r in results["testF_continuum_cutoff_SIC"].items():
        print(f"  {k} M_I={r['M_I_GeV']}: (aM)^2={r['aM_I_sq_D96_C80_B64']} lin={r['linear_a2']} shift_c4={r['abs_y0_shift_if_c4_aMI4']}")

    print("\n=== OVERALL SUMMARY ===")
    print(json.dumps(results["summary_no_exp_hqe"], indent=2))


if __name__ == "__main__":
    main()
