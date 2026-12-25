#!/usr/bin/env python3
"""Exact analytical checks:
1. Brunel (2000) mean-field stationary rate, CV, and Hopf bifurcation curve via Richardson (2007)
   threshold integration (with overflow-safe scaling).
2. Exact slow-rate inhomogeneous Poisson avalanche distributions P(T), P(S), <S|T>
   under mean-ISI binning (Delta t = 1 / E[Lambda]).
"""
import numpy as np
from scipy.special import erfcx, erfc
from scipy.optimize import brentq
from scipy.integrate import quad


def brunel_phi(mu, sigma, tau=0.020, tau_rp=0.002, theta=20.0, vr=10.0):
    a = (vr - mu) / sigma
    b = (theta - mu) / sigma
    if b > 25.0:
        return 0.0
    def integrand(x):
        if x >= 0:
            return np.sqrt(np.pi) * np.exp(x * x) * (2.0 - erfc(x))
        return np.sqrt(np.pi) * erfcx(-x)
    val, _ = quad(integrand, a, b, epsabs=1e-10, epsrel=1e-9, limit=200)
    return 1.0 / (tau_rp + tau * val)


def solve_stationary(g, eta, C_E=1000, gamma_conn=0.25, J=0.1, tau=0.020, tau_rp=0.002, theta=20.0, vr=10.0):
    nu_thr = theta / (C_E * J * tau)
    nu_ext = eta * nu_thr
    def residual(nu):
        mu = C_E * J * tau * (nu_ext + (1.0 - gamma_conn * g) * nu)
        sigma = np.sqrt(max(1e-12, C_E * J * J * tau * (nu_ext + (1.0 + gamma_conn * g * g) * nu)))
        return brunel_phi(mu, sigma, tau, tau_rp, theta, vr) - nu
    hi = 0.99 / tau_rp
    r_lo, r_hi = residual(0.0), residual(hi)
    if r_lo == 0.0:
        return 0.0
    if r_lo * r_hi < 0:
        return brentq(residual, 0.0, hi, xtol=1e-7)
    nus = np.geomspace(1e-4, hi, 200)
    rs = [residual(n) for n in nus]
    for i in range(len(nus) - 1):
        if rs[i] * rs[i + 1] <= 0:
            return brentq(residual, nus[i], nus[i + 1], xtol=1e-7)
    return np.nan


def brunel_linear_stability(g, eta, C_E=1000, gamma_conn=0.25, J=0.1, D=0.0015,
                            tau=0.020, tau_rp=0.002, theta=20.0, vr=10.0):
    """Exact Richardson (2007) threshold integration (vectorized over omega!) for Brunel (2000) FP stability."""
    nu0 = solve_stationary(g, eta, C_E, gamma_conn, J, tau, tau_rp, theta, vr)
    if not np.isfinite(nu0) or nu0 < 1e-4:
        return {"nu0": nu0, "max_re": np.nan, "f_crit": np.nan, "unstable": None}
    nu_thr = theta / (C_E * J * tau)
    nu_ext = eta * nu_thr
    mu0 = C_E * J * tau * (nu_ext + (1.0 - gamma_conn * g) * nu0)
    sig2 = C_E * J * J * tau * (nu_ext + (1.0 + gamma_conn * g * g) * nu0)
    sig0 = np.sqrt(sig2)
    eps_mu = C_E * J * tau * (1.0 - gamma_conn * g)
    eps_s2 = C_E * J * J * tau * (1.0 + gamma_conn * g * g)

    # Note: Brunel (2000) FP equation with variance sigma^2 (D_diff = sigma^2 / 2):
    # tau dp/dt = -d/dv[(mu - v)p] + (sig2/2) d^2p/dv^2 = -dj/dv
    # j = (mu - v)p - (sig2/2) dp/dv  =>  dp/dv = 2*(mu - v)/sig2 * p - 2*j/sig2
    # Wait! Sign check! G(v) = 2*(mu - v)/sig2? Let's check v -> -inf:
    # As v -> -inf, mu - v > 0, so p(v) ~ exp(-(v-mu)^2 / sig2).
    # d/dv[exp(-(v-mu)^2/sig2)] = -2*(v-mu)/sig2 * p = +2*(mu-v)/sig2 * p! CORRECT!
    # Therefore in backward variable s = theta - v (d/ds = -d/dv):
    # dp/ds = -2*(mu0 - v)/sig2 * p + 2*j/sig2 = +2*(v - mu0)/sig2 * p + 2*j/sig2.
    # Let H(v) = 2*(v - mu0)/sig2. For v << mu0, H(v) < 0, so p decays! Wait:
    # Wait: for homogeneous eq, p_0(v) = 0 at theta, j_0(theta) = 1. As s increases (v decreases),
    # dp/ds = H*p + 2*j/sig2. Since j > 0 and p = 0 initially, p rises; then for v < mu0, H < 0 damps p!
    # And the exact Green's function decays as v -> -inf!

    v_min = min(mu0 - 5.0 * sig0, vr - 4.0 * sig0)
    dv = min(0.05, sig0 / 30.0)
    n_steps = int(np.ceil((theta - v_min) / dv))
    v = np.linspace(theta, v_min, n_steps + 1)
    dv = v[0] - v[1]
    k_vr = int(round((theta - vr) / dv))

    # Stationary integration using exponential Euler (exact for constant G)
    # dp/ds = -G_s * p + q, where G_s = 2*(mu0 - v)/sig2.
    p0 = np.zeros(n_steps + 1)
    j0 = np.zeros(n_steps + 1)
    j0[0] = 1.0
    for i in range(n_steps):
        ji = j0[i] - (1.0 if i == k_vr else 0.0)
        j0[i + 1] = ji
        Gs = 2.0 * (mu0 - 0.5 * (v[i] + v[i + 1])) / sig2
        if abs(Gs * dv) < 1e-6:
            p0[i + 1] = p0[i] * (1.0 - Gs * dv) + dv * (2.0 * ji / sig2)
        else:
            A = np.exp(-Gs * dv)
            p0[i + 1] = p0[i] * A + (2.0 * ji / (sig2 * Gs)) * (1.0 - A)
    p0 *= nu0 * tau
    j0 *= nu0 * tau
    dp0 = 2.0 * (mu0 - v) / sig2 * p0 - 2.0 * j0 / sig2
    norm_chk = float(np.trapezoid(p0, -v) + nu0 * tau_rp)

    # Check DC finite difference for validation
    dmu = 1e-4
    r_p = brunel_phi(mu0 + dmu, sig0, tau, tau_rp, theta, vr)
    r_m = brunel_phi(mu0 - dmu, sig0, tau, tau_rp, theta, vr)
    dnu_dmu_fd = (r_p - r_m) / (2 * dmu)
    ds2 = 1e-4
    r_sp = brunel_phi(mu0, np.sqrt(sig2 + ds2), tau, tau_rp, theta, vr)
    r_sm = brunel_phi(mu0, np.sqrt(sig2 - ds2), tau, tau_rp, theta, vr)
    dnu_ds2_fd = (r_sp - r_sm) / (2 * ds2)
    L0_fd = dnu_dmu_fd * eps_mu + dnu_ds2_fd * eps_s2

    # Vectorized integration over frequencies f in [0.1, 400] Hz (skip exact 0 to avoid jh=0)
    freqs = np.concatenate([[0.05], np.linspace(1.0, 400.0, 400)])
    omegas = 2.0 * np.pi * freqs
    iw = 1j * omegas * tau
    exp_rp = np.exp(-1j * omegas * tau_rp)

    # Integrate (p_h, j_h), (p_m, j_m), (p_s, j_s) simultaneously
    # Sign of linearized eq:
    # dj/dv = -iw*p - delta(v-vr)*jump  =>  dj/ds = +iw*p + delta(s-s_vr)*jump (wait: j jumps DOWN by jump as s passes s_vr!)
    # Check: int_{vr-}^{vr+} dj/dv = -jump => j(vr+) - j(vr-) = -jump => j(vr-) = j(vr+) + jump?
    # Wait: stationary j(v) = flux from left to right. At vr, reset adds +r0 to flux GOING RIGHT: j(vr+) - j(vr-) = +r0 => j(vr-) = j(vr+) - r0! Correct!
    # dp/ds = -Gs * p + 2*j/sig2 + force_s, where:
    # (sig2/2) dp1/dv + (v - mu0) p1 + j1 = -mu1 p0 - (s2_1/2) dp0/dv  ->
    # dp1/dv = 2*(mu0-v)/sig2 p1 - 2*j1/sig2 - 2*mu1*p0/sig2 - s2_1*dp0/sig2
    # => dp1/ds = -Gs*p1 + 2*j1/sig2 + 2*mu1*p0/sig2 + s2_1*dp0/sig2!
    ph = np.zeros_like(iw); jh = np.ones_like(iw)
    pm = np.zeros_like(iw); jm = np.zeros_like(iw)
    ps = np.zeros_like(iw); js = np.zeros_like(iw)

    Gs_arr = 2.0 * (mu0 - 0.5 * (v[:-1] + v[1:])) / sig2
    A_arr = np.where(np.abs(Gs_arr * dv) < 1e-6, 1.0 - Gs_arr * dv, np.exp(-Gs_arr * dv))
    B_arr = np.where(np.abs(Gs_arr * dv) < 1e-6, dv, (1.0 - A_arr) / np.where(np.abs(Gs_arr * dv) < 1e-6, 1.0, Gs_arr))
    fm_arr = -2.0 * 0.5 * (p0[:-1] + p0[1:]) / sig2
    fs_arr = +0.5 * (dp0[:-1] + dp0[1:]) / sig2
    inv_sig2_2 = 2.0 / sig2

    for i in range(n_steps):
        if i == k_vr:
            jh = jh - exp_rp
        A = A_arr[i]
        B = B_arr[i]
        # homogeneous
        p_next = ph * A + B * (inv_sig2_2 * jh)
        j_mid = jh + 0.5 * dv * iw * p_next
        p_next = ph * A + B * (inv_sig2_2 * j_mid)
        jh = jh + 0.5 * dv * iw * (ph + p_next)
        ph = p_next
        # mu forcing
        fm = fm_arr[i]
        p_next = pm * A + B * (inv_sig2_2 * jm + fm)
        j_mid = jm + 0.5 * dv * iw * p_next
        p_next = pm * A + B * (inv_sig2_2 * j_mid + fm)
        jm = jm + 0.5 * dv * iw * (pm + p_next)
        pm = p_next
        # sigma^2 forcing
        fs = fs_arr[i]
        p_next = ps * A + B * (inv_sig2_2 * js + fs)
        j_mid = js + 0.5 * dv * iw * p_next
        p_next = ps * A + B * (inv_sig2_2 * j_mid + fs)
        js = js + 0.5 * dv * iw * (ps + p_next)
        ps = p_next
        # Keep magnitudes bounded (scale-invariant ratio -jm/jh!)
        # Wait: can't rescale differently across omegas, do per-omega!
        # Wait: only jh matters; overflow happens only for large |Gs|*dv which only happens if v_min too negative.
        if np.any(np.abs(jh) > 1e100):
            sc = np.where(np.abs(jh) > 1e100, 1e-100, 1.0)
            ph *= sc; jh *= sc; pm *= sc; jm *= sc; ps *= sc; js *= sc

    R_mu = -jm / (jh * tau)
    R_s2 = -js / (jh * tau)
    R_tot = R_mu * eps_mu + R_s2 * eps_s2
    L = R_tot * np.exp(-1j * omegas * D)
    L0_fp = float(np.real(L[0]))

    # Find crossings of Im(L) = 0 with Re(L) > 0 (frequencies > 0)
    max_re = -1e9
    f_crit = np.nan
    for i in range(1, len(freqs) - 1):
        if np.imag(L[i]) * np.imag(L[i + 1]) <= 0:
            t = -np.imag(L[i]) / (np.imag(L[i + 1]) - np.imag(L[i]) + 1e-30)
            re_c = np.real(L[i]) + t * (np.real(L[i + 1]) - np.real(L[i]))
            if re_c > max_re:
                max_re = re_c
                f_crit = freqs[i] + t * (freqs[i + 1] - freqs[i])
    return {
        "nu0": nu0, "norm_chk": norm_chk, "L0_fd": L0_fd, "L0_fp": L0_fp,
        "max_re": float(max_re), "f_crit": float(f_crit),
        "unstable": bool(max_re > 1.0) if np.isfinite(max_re) else None,
        "mu0": mu0, "sig0": sig0,
    }


def slow_rate_poisson_test():
    """Verify exact slow-rate inhomogeneous Poisson P(T), P(S), <S|T> under mean-ISI binning (E[lam]=1)."""
    print("\n=== Slow-rate inhomogeneous Poisson analytical check (E[lam]=1) ===")
    # Test 3 rate distributions rho(lambda): Exponential(1), Gamma(0.2, 5), Uniform(0, 2)
    T_vals = np.array([1, 2, 3, 5, 10, 20, 40, 80, 150, 300], dtype=float)
    def eval_dist(name, sample_fn):
        rng = np.random.default_rng(0)
        lam = sample_fn(rng, 200000)
        lam = lam / np.mean(lam)  # enforce E[lam] = 1 (mean-ISI binning!)
        # Exact P(T) proportional to E[e^{-2*lam} * (1 - e^{-lam})^{T-1}]
        em = np.exp(-lam)
        e2m = em * em
        one_m = 1.0 - em
        PT = np.array([np.mean(e2m * (one_m ** (T - 1.0))) for T in T_vals])
        PT /= np.sum(PT)
        # Exact <S|T> = T * E[lam/(1-e^{-lam}) * w(lam, T)] / E[w(lam, T)]
        ztp_m = np.where(lam > 1e-6, lam / np.maximum(1e-12, one_m), 1.0)
        ST = np.array([T * np.mean(ztp_m * e2m * (one_m ** (T - 1.0))) / np.mean(e2m * (one_m ** (T - 1.0))) for T in T_vals])
        # Local slopes
        sT = -np.diff(np.log(np.maximum(PT, 1e-300))) / np.diff(np.log(T_vals))
        gT = np.diff(np.log(ST)) / np.diff(np.log(T_vals))
        print(f"  {name:18s}: alpha_eff(T=20->40,40->80,80->150,150->300) = {np.round(sT[-4:], 3)}")
        print(f"  {'':18s}  gamma_eff(T=20->40,40->80,80->150,150->300) = {np.round(gT[-4:], 3)}")
    eval_dist("Exp(1)", lambda r, n: r.exponential(1.0, n))
    eval_dist("Gamma(k=0.2)", lambda r, n: r.gamma(0.2, 5.0, n))
    eval_dist("Uniform(0,2)", lambda r, n: r.uniform(0.0, 2.0, n))
    eval_dist("HalfNorm(0,1)", lambda r, n: np.abs(r.normal(0.0, 1.0, n)))
    eval_dist("LogNorm(sig=1.5)", lambda r, n: r.lognormal(0.0, 1.5, n))
    eval_dist("Bursty(90% 0.1,10% 9.1)", lambda r, n: np.where(r.random(n) < 0.9, 0.1, 9.1))


if __name__ == "__main__":
    print("=== Brunel (2000) Hopf Stability Check (C_E=1000, J=0.1, D=1.5) ===")
    for g, eta in [(3.0, 2.0), (4.5, 0.9), (5.0, 0.9), (5.0, 2.0), (6.0, 4.0), (8.0, 0.9), (8.0, 2.0)]:
        r = brunel_linear_stability(g, eta, C_E=1000, J=0.1, D=0.0015)
        print(f"g={g:4.2f} eta={eta:4.2f}: nu0={r['nu0']:6.2f} norm={r['norm_chk']:.3f} L0(fd/fp)={r['L0_fd']:6.3f}/{r['L0_fp']:6.3f} maxRe={r['max_re']:6.3f} f={r['f_crit']:5.1f}Hz unst={r['unstable']}")

    print("\n=== Touboul & Destexhe (2017) Hopf Stability Check (C_E=80, J=0.2, D=1.8) ===")
    for g, eta in [(4.0, 1.1), (4.5, 0.9), (5.0, 0.9), (5.0, 1.2), (5.0, 2.0), (6.0, 0.9), (8.0, 0.9)]:
        r = brunel_linear_stability(g, eta, C_E=80, J=0.2, D=0.0018)
        print(f"g={g:4.2f} eta={eta:4.2f}: nu0={r['nu0']:6.2f} norm={r['norm_chk']:.3f} L0(fd/fp)={r['L0_fd']:6.3f}/{r['L0_fp']:6.3f} maxRe={r['max_re']:6.3f} f={r['f_crit']:5.1f}Hz unst={r['unstable']}")

    slow_rate_poisson_test()
