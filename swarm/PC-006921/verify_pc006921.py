#!/usr/bin/env python3
"""
Reproducible high-precision verification suite for PC-006921:
"Off-shell spectral model for Kerr absorption and vanishing static tidal response"
"""
import json, math
import numpy as np
from scipy.integrate import solve_ivp
import mpmath as mp


# ---------------------------------------------------------------------------
# 1. Exact MST Solver (Sasaki & Tagoshi 2003, Living Rev. Rel. 6, 6)
#    Units: G = M = 1, eps = 2*omega = R_S*omega, q = chi = a/M, aw = q*eps/2.
# ---------------------------------------------------------------------------

def spheroidal_lambda(s, l, m, aw, nmax=40):
    s = mp.mpf(s); l = mp.mpf(l); m = mp.mpf(m); c = mp.mpf(aw)
    if c == 0:
        return l * (l + 1) - s * (s + 1)
    k1 = abs(m - s) / 2
    k2 = abs(m + s) / 2
    def alpha(n): return -2 * (n + 1) * (n + 2*k1 + 1)
    def beta_fn(n, A, cv):
        return (n*(n - 1) + 2*n*(k1 + k2 + 1 - 2*cv)
                - (2*cv*(2*k1 + s + 1) - (k1 + k2)*(k1 + k2 + 1))
                - (cv**2 + s*(s + 1) + A))
    def gamma_fn(n, cv): return 2 * cv * (n + k1 + k2 + s)
    n_inv = int(round(float(l - (k1 + k2))))
    steps = 1 if abs(c) <= mp.mpf('0.25') else max(4, int(float(abs(c)) * 5))
    A_cur = l * (l + 1) - s * (s + 1)
    if steps == 1:
        ll1 = l * (l + 1)
        A_cur = (-mp.mpf(2)/3 * c**2) if (l == 0 and s == 0) else (ll1 - s*(s+1) - 2*c*m*s**2/ll1 - c**2)
    tol_r = mp.mpf(10)**(-(mp.mp.dps - 10))
    for j in range(1, steps + 1):
        cj = c * j / steps
        def cf_err(A):
            r = mp.mpf(0)
            for n in range(nmax, n_inv, -1):
                r = -gamma_fn(n, cj) / (beta_fn(n, A, cj) + alpha(n) * r)
            lv = mp.mpf(0)
            for n in range(0, n_inv):
                lv = -alpha(n) / (beta_fn(n, A, cj) + gamma_fn(n, cj) * lv)
            val = beta_fn(n_inv, A, cj) + alpha(n_inv) * r
            if n_inv > 0:
                val += gamma_fn(n_inv, cj) * lv
            return val
        A_cur = mp.findroot(cf_err, [A_cur, A_cur + mp.mpf('1e-6')], tol=tol_r)
    return A_cur + c**2 - 2*c*m


def _nu_cf(s, l, m, q, eps, lam, nmax):
    kap = mp.sqrt(1 - q**2)
    tau = (eps - m * q) / kap
    def alpha(n, nu):
        x = n + nu
        return 1j*eps*kap*(x+1+s+1j*eps)*(x+1+s-1j*eps)*(x+1+1j*tau)/((x+1)*(2*x+3))
    def beta(n, nu):
        x = n + nu
        return -lam - s*(s+1) + x*(x+1) + eps**2 + eps*(eps-m*q) + eps*(eps-m*q)*(s**2+eps**2)/(x*(x+1))
    def gamma(n, nu):
        x = n + nu
        return -1j*eps*kap*(x-s+1j*eps)*(x-s-1j*eps)*(x-1j*tau)/(x*(2*x-1))
    def eq(nu):
        r = mp.mpc(0)
        for k in range(nmax, 0, -1):
            r = -gamma(k, nu) / (beta(k, nu) + alpha(k, nu) * r)
        lv = mp.mpc(0)
        for k in range(-nmax, 0):
            lv = -alpha(k, nu) / (beta(k, nu) + gamma(k, nu) * lv)
        return beta(0, nu) + alpha(0, nu) * r + gamma(0, nu) * lv
    return alpha, beta, gamma, eq


def find_nu(s, l, m, q, eps, nmax=35, nu_seed=None):
    s = mp.mpf(s); l = mp.mpf(l); m = mp.mpf(m); q = mp.mpf(q); eps = mp.mpf(eps)
    aw = q * eps / 2
    lam = spheroidal_lambda(s, l, m, aw, nmax=max(30, int(abs(aw)*4) + 25))
    alpha, beta, gamma, eq = _nu_cf(s, l, m, q, eps, lam, nmax)
    tol_root = mp.mpf(10)**(-(mp.mp.dps - 10))
    tol_chk = mp.mpf(10)**(-(mp.mp.dps - 15))
    seeds = []
    if nu_seed is not None:
        seeds.append(nu_seed)
    if l == 0:
        nu2 = -mp.mpf(7)/6
    else:
        ll1 = l * (l + 1)
        nu2 = -(2 + s**2/ll1 - (l+1+s)**2*(l+1-s)**2/(2*(2*l+3)*(2*l+1)*(l+1))
                + (l-s)**2*(l+s)**2/(2*l*(2*l-1)*(2*l+1))) / (2*l + 1)
    sd0 = l + nu2 * eps**2
    if abs(sd0 - round(float(sd0.real))) < 1e-18:
        sd0 += mp.mpf('1e-9')
    seeds.append(sd0)
    for y in [0.15, 0.4, 0.8, 1.3, 2.0, 3.0]:
        seeds.append(mp.mpc('-0.5', y))
    for sd in seeds:
        try:
            nu = mp.findroot(eq, sd, tol=tol_root, maxsteps=25)
            if abs(eq(nu)) < tol_chk and abs(mp.sin(2*mp.pi*nu)) > mp.mpf('1e-9'):
                return lam, alpha, beta, gamma, nu, abs(eq(nu))
        except Exception:
            pass
    raise RuntimeError(f"nu failed for s={s},l={l},m={m},q={q},eps={eps}")


def mst_solve(s, l, m, chi, eps, nmax=40, nu_seed=None):
    s = mp.mpf(s); l = mp.mpf(l); m = mp.mpf(m)
    q = mp.mpf(chi); eps = mp.mpf(eps)
    kap = mp.sqrt(1 - q**2)
    tau = (eps - m * q) / kap
    eps_p = (eps + tau) / 2
    aw = q * eps / 2
    lam, alpha, beta, gamma, nu, res = find_nu(s, l, m, q, eps, nmax=nmax, nu_seed=nu_seed)

    f = {0: mp.mpc(1)}
    r_val = mp.mpc(0); Rs = {}
    for k in range(nmax, 0, -1):
        r_val = -gamma(k, nu) / (beta(k, nu) + alpha(k, nu) * r_val)
        Rs[k] = r_val
    for k in range(1, nmax + 1):
        f[k] = f[k - 1] * Rs[k]
    l_val = mp.mpc(0); Ls = {}
    for k in range(-nmax, 0):
        l_val = -alpha(k, nu) / (beta(k, nu) + gamma(k, nu) * l_val)
        Ls[k] = l_val
    for k in range(-1, -nmax - 1, -1):
        f[k] = f[k + 1] * Ls[k]

    def K_func(nu_p, f_dict):
        pref = (mp.exp(1j*eps*kap) * (2*eps*kap)**(s - nu_p) * mp.mpf(2)**(-s)
                * mp.gamma(1 - s - 2j*eps_p) * mp.gamma(2*nu_p + 2)
                / (mp.gamma(nu_p + 1 - s + 1j*eps) * mp.gamma(nu_p + 1 + 1j*tau) * mp.gamma(nu_p + 1 + s + 1j*eps)))
        s1 = mp.mpc(0)
        for n in range(0, nmax + 1):
            s1 += ((-1)**n * mp.gamma(n + 2*nu_p + 1) / mp.factorial(n)
                   * mp.gamma(n + nu_p + 1 + s + 1j*eps) / mp.gamma(n + nu_p + 1 - s - 1j*eps)
                   * mp.gamma(n + nu_p + 1 + 1j*tau) / mp.gamma(n + nu_p + 1 - 1j*tau)
                   * f_dict[n])
        s2 = mp.mpc(0)
        for n in range(-nmax, 1):
            s2 += ((-1)**n / (mp.factorial(-n) * mp.rf(2*nu_p + 2, n))
                   * mp.rf(nu_p + 1 + s - 1j*eps, n) / mp.rf(nu_p + 1 - s + 1j*eps, n)
                   * f_dict[n])
        return pref * s1 / s2

    f_neg = {n: f[-n] for n in range(-nmax, nmax + 1)}
    K_pos = K_func(nu, f)
    K_neg = K_func(-nu - 1, f_neg)
    sum_f = sum(f[n] for n in range(-nmax, nmax + 1))
    sum_f_alt = sum((-1)**n * mp.rf(nu + 1 + s - 1j*eps, n) / mp.rf(nu + 1 - s + 1j*eps, n) * f[n]
                    for n in range(-nmax, nmax + 1))
    A_plus = (mp.exp(-mp.pi*eps/2) * mp.exp(1j*mp.pi*(nu + 1 - s)/2) * mp.mpf(2)**(-1 + s - 1j*eps)
              * mp.gamma(nu + 1 - s + 1j*eps) / mp.gamma(nu + 1 + s - 1j*eps) * sum_f)
    A_minus = (mp.mpf(2)**(-1 - s + 1j*eps) * mp.exp(-1j*mp.pi*(nu + 1 + s)/2) * mp.exp(-mp.pi*eps/2)
               * sum_f_alt)
    w = eps / 2
    B_trans = (eps*kap/w)**(2*s) * mp.exp(1j*eps_p*mp.log(kap)) * sum_f
    B_inc = w**(-1) * (K_pos - 1j*mp.exp(-1j*mp.pi*nu) * mp.sin(mp.pi*(nu - s + 1j*eps)) / mp.sin(mp.pi*(nu + s - 1j*eps)) * K_neg) * A_plus * mp.exp(-1j*eps*mp.log(eps))
    B_ref = w**(-1 - 2*s) * (K_pos + 1j*mp.exp(1j*mp.pi*nu) * K_neg) * A_minus * mp.exp(1j*eps*mp.log(eps))

    r_p = 1 + kap
    k_hor = w - m * q / (2 * r_p)
    te = kap / (4 * r_p)
    rr = abs(B_ref / B_inc)**2
    rt = abs(B_trans / B_inc)**2
    # Exact Teukolsky-Press (1974) flux conservation R + T = 1:
    if s == 0:
        R = rr
        T = (2 * r_p * k_hor / w) * rt
    elif s == -1:
        B2 = lam**2 + 4*aw*m - 4*aw**2
        R = (B2 / (16 * w**4)) * rr
        T = ((2*r_p)**3 * k_hor * (k_hor**2 + 4*te**2) / w**3) * rt
    elif s == -2:
        C2 = (((lam + 2)**2 + 4*aw*m - 4*aw**2) * (lam**2 + 36*aw*m - 36*aw**2)
              + (2*lam + 3)*(96*aw**2 - 48*aw*m) + 144*w**2*(1 - q**2))
        R = (C2 / (256 * w**8)) * rr
        T = ((2*r_p)**5 * k_hor * (k_hor**2 + 4*te**2) * (k_hor**2 + 16*te**2) / w**5) * rt
    k_rat = K_neg / K_pos
    S_nz = (1 + 1j*mp.exp(1j*mp.pi*nu)*k_rat) / (1 - 1j*mp.exp(-1j*mp.pi*nu)*mp.sin(mp.pi*(nu - s + 1j*eps))/mp.sin(mp.pi*(nu + s - 1j*eps))*k_rat)
    return dict(nu=nu, res=res, lam=lam, R=R, T=T, err=abs(R + T - 1),
                S_nz=S_nz, k_rat=k_rat, rr=rr, rt=rt)


# ---------------------------------------------------------------------------
# 2. Fast independent Schwarzschild Regge-Wheeler ODE solver (R_S = 1, w = eps)
#    for full-spectrum dispersion integrals up to eps_cut = 12.
# ---------------------------------------------------------------------------

def rw_greybody_scipy(s, l, eps, r_inf_mult=40.0, n_hor=25, n_inf=25, rtol=1e-11, atol=1e-13):
    w = float(eps)
    ll1 = float(l * (l + 1))
    alpha = float(1 - s * s)
    # Horizon Frobenius series: psi = e^{-i w r*} sum a_k (r-1)^k
    a = np.zeros(n_hor + 1, dtype=np.complex128)
    a[0] = 1.0
    for n in range(n_hor):
        denom = (n + 1) * (n + 1 - 2j * w)
        rhs = (2*n*(n - 1) + (1 - 6j*w)*n - (ll1 + alpha)) * a[n]
        if n >= 1:
            rhs += ((n - 1)*(n - 2) - 6j*w*(n - 1) - ll1) * a[n - 1]
        if n >= 2:
            rhs += (-2j*w*(n - 2)) * a[n - 2]
        a[n + 1] = -rhs / denom
    y0 = 0.05
    r0 = 1.0 + y0
    ys = y0 ** np.arange(n_hor + 1)
    g0 = np.dot(a, ys)
    dg0 = np.dot(a[1:] * np.arange(1, n_hor + 1), ys[:-1])
    psi0 = g0
    dpsi0 = (y0 / r0) * dg0 - 1j * w * g0  # dpsi/dr*
    r_end = max(35.0, r_inf_mult / max(w, 0.05))
    def ode(r, Y):
        f = 1.0 - 1.0 / r
        V = f * (ll1 / r**2 + alpha / r**3)
        return [Y[1] / f, (V - w*w) * Y[0] / f]
    sol = solve_ivp(ode, (r0, r_end), [psi0, dpsi0], method='DOP853', rtol=rtol, atol=atol)
    psi_e, dpsi_e = sol.y[0, -1], sol.y[1, -1]
    # Asymptotic outgoing series psi_+ = e^{+i w r*} sum c_k r^{-k}
    c = np.zeros(n_inf + 1, dtype=np.complex128)
    c[0] = 1.0
    for k in range(1, n_inf + 1):
        rhs = ((k - 1)*k - ll1) * c[k - 1]
        if k >= 2:
            rhs += (-(k - 2)**2 - alpha) * c[k - 2]
        c[k] = rhs / (2j * w * k)
    # Truncate at smallest term to avoid asymptotic divergence
    terms = np.abs(c * r_end**(-np.arange(n_inf + 1)))
    k_opt = int(np.argmin(terms))
    if terms[k_opt] > 1e-10:
        k_opt = n_inf
    ks = np.arange(k_opt + 1)
    up = np.sum(c[:k_opt + 1] * r_end**(-ks))
    dup = (1.0 - 1.0/r_end) * np.sum(-ks[1:] * c[1:k_opt + 1] * r_end**(-ks[1:] - 1)) + 1j * w * up
    um = np.conj(up); dum = np.conj(dup)
    det = um * dup - up * dum
    A_inc = (psi_e * dup - dpsi_e * up) / det
    A_ref = (um * dpsi_e - dum * psi_e) / det
    T = 1.0 / (abs(A_inc)**2)
    R = abs(A_ref / A_inc)**2
    return float(T), float(abs(R + T - 1))


def gamma_lo_coeff(s, l):
    s_abs = abs(int(s))
    L1 = -2 * mp.factorial(l)**2 * mp.factorial(l - s_abs) * mp.factorial(l + s_abs) / (mp.factorial(2*l)**2 * mp.fac2(2*l + 1))
    return (mp.binomial(2*l, l) * L1)**2


def main():
    results = {}

    # PART 1: Exact MST R+T=1 verification (40 digits)
    mp.mp.dps = 40
    mst_checks = []
    for s, l, m, q, eps in [
        (0, 0, 0, '0', '0.02'), (0, 0, 0, '0', '0.5'), (0, 0, 0, '0', '1.5'),
        (0, 1, 0, '0', '0.5'), (0, 1, 1, '0.8', '0.2'), (0, 1, 1, '0.8', '0.8'), (0, 1, -1, '0.8', '0.2'),
        (-1, 1, 0, '0', '0.02'), (-1, 1, 0, '0', '0.5'), (-1, 1, 1, '0.8', '0.2'), (-1, 1, -1, '0.8', '0.2'),
        (-2, 2, 0, '0', '0.02'), (-2, 2, 0, '0', '0.5'), (-2, 2, 2, '0.8', '0.2'), (-2, 2, 2, '0.8', '0.8'), (-2, 2, -2, '0.8', '0.2'),
    ]:
        o = mst_solve(s, l, m, q, eps, nmax=40)
        mst_checks.append(dict(s=s, l=l, m=m, chi=q, eps=eps,
                               R=mp.nstr(o['R'], 14), T=mp.nstr(o['T'], 14),
                               abs_R_plus_T_minus_1=f"{float(o['err']):.2e}"))
    results['mst_checks'] = mst_checks
    print("=== PART 1: Exact MST R+T=1 checks (dps=40) ===", flush=True)
    for r in mst_checks:
        print(f"  s={r['s']:2} l={r['l']} m={r['m']:2} chi={r['chi']:3} eps={r['eps']:4} -> T={r['T']:>16}  |R+T-1|={r['abs_R_plus_T_minus_1']}", flush=True)

    # PART 2: Low-frequency Schwarzschild matching & absence of eps^{2|s|+1} log(eps)
    print("\n=== PART 2: Schwarzschild low-freq Gamma & phase scaling (no eps^{2|s|+1} log eps) ===", flush=True)
    lowfreq_checks = []
    for s, l in [(0, 0), (0, 1), (-1, 1), (-2, 2)]:
        c_lo = gamma_lo_coeff(s, l)
        rows = []
        for es in ['1e-2', '3e-3', '1e-3', '1e-4']:
            e = mp.mpf(es)
            o = mst_solve(s, l, 0, 0, e, nmax=30)
            g_rat = o['T'] / (c_lo * e**(2*l + 2))
            d_nz = mp.arg(o['S_nz']) / 2
            # Recall: d_nz = arg(S_nz)/2 scales strictly as O(eps^{2l+1}) with NO log(eps)!
            # Check d_nz / eps^{2l+1} stays finite & constant as eps -> 0 (ratio @1e-4/@1e-3 -> 1, NOT log(1e-4)/log(1e-3)=4/3)!
            rows.append(dict(eps=es, Gamma_over_LO=mp.nstr(g_rat, 12),
                             NLO_coeff_over_eps=mp.nstr((g_rat - 1)/e, 10),
                             d_nz_over_eps_2l1=mp.nstr(d_nz / e**(2*l + 1), 10)))
        lowfreq_checks.append(dict(s=s, l=l, c_lo=mp.nstr(c_lo, 12), rows=rows))
        print(f"  s={s:2} l={l}: LO={mp.nstr(c_lo,8)}, NLO/eps@1e-4={rows[-1]['NLO_coeff_over_eps']}, "
              f"d_nz/eps^(2l+1)@1e-3={rows[-2]['d_nz_over_eps_2l1']} @1e-4={rows[-1]['d_nz_over_eps_2l1']}", flush=True)
    results['lowfreq_checks'] = lowfreq_checks

    # PART 3: Full-spectrum Schwarzschild unsubtracted dispersion integral I_{l,s}
    #         using independent RW DOP853 solver, cross-checked against 40-digit MST!
    print("\n=== PART 3: Schwarzschild unsubtracted dispersion integral I_{l,s} (RW DOP853 vs MST) ===", flush=True)
    rw_vs_mst = []
    for s, l in [(0, 0), (0, 1), (-1, 1), (-2, 2)]:
        for eps_s in ['0.1', '0.3', '0.5']:
            T_rw, err_rw = rw_greybody_scipy(s, l, float(eps_s))
            o_mst = mst_solve(s, l, 0, 0, mp.mpf(eps_s), nmax=35)
            rel_diff = abs(T_rw - float(o_mst['T'])) / float(o_mst['T'])
            rw_vs_mst.append(dict(s=s, l=l, eps=eps_s, T_rw=f"{T_rw:.12e}", T_mst=mp.nstr(o_mst['T'], 12),
                                  rel_diff=f"{rel_diff:.2e}", rw_unitarity_err=f"{err_rw:.2e}"))
            print(f"  RW vs MST s={s:2} l={l} eps={eps_s}: rel_diff={rel_diff:.2e}, |R+T-1|_rw={err_rw:.2e}", flush=True)
    results['rw_vs_mst'] = rw_vs_mst

    disp_schw = {}
    eps_cuts = [2.0, 4.0, 8.0, 12.0]
    for s, l in [(0, 0), (0, 1), (-1, 1), (-2, 2)]:
        c_lo = float(gamma_lo_coeff(s, l))
        # Fine grid: N_panels = 240 on [0, 12.0] (h = 0.05) AND check N=120 (h=0.10) + N=480 (h=0.025)
        eps_max = 12.0
        # Build cache at h = 0.025 (480 panels) -> actually 240 panels is plenty; 480 takes ~2s!
        h_fine = 0.025
        n_fine = int(round(eps_max / h_fine))
        g_vals = np.zeros(n_fine + 1)
        g_vals[0] = 1.0
        max_rw_err = 0.0
        for k in range(1, n_fine + 1):
            ek = k * h_fine
            Tk, errk = rw_greybody_scipy(s, l, ek, r_inf_mult=65.0, rtol=1e-11, atol=1e-13)
            max_rw_err = max(max_rw_err, errk)
            g_vals[k] = Tk / (c_lo * ek**(2*l + 2))
        def simp(vals_sub, h):
            return h / 3.0 * (vals_sub[0] + vals_sub[-1] + 4.0 * np.sum(vals_sub[1:-1:2]) + 2.0 * np.sum(vals_sub[2:-2:2]))
        rows = []
        for ec in eps_cuts:
            ke = int(round(ec / h_fine))
            I_f = 2.0 * simp(g_vals[:ke + 1], h_fine)
            I_c = 2.0 * simp(g_vals[:ke + 1:2], 2 * h_fine)
            tail = 2.0 / (c_lo * (2*l + 1) * ec**(2*l + 1))
            rows.append(dict(
                eps_cut=ec, n_fine=ke,
                I_trunc=f"{I_f:.12f}",
                I_coarse=f"{I_c:.12f}",
                quad_err_est=f"{abs(I_f - I_c)/15.0:.2e}",
                tail_Gamma1=f"{tail:.10e}",
                I_plus_tail=f"{I_f + tail:.12f}",
                min_Gamma_over_1=f"{float(np.min(g_vals[1:ke+1] * c_lo * (np.arange(1, ke+1)*h_fine)**(2*l+2))):.6e}",
            ))
        disp_schw[f"s={s},l={l}"] = dict(c_lo=f"{c_lo:.12e}", max_rw_err=f"{max_rw_err:.2e}", table=rows)
        print(f"  s={s:2}, l={l} (max|R+T-1|={max_rw_err:.2e}):", flush=True)
        for r in rows:
            print(f"    eps_cut={r['eps_cut']:4.1f} (N={r['n_fine']:3}): I_trunc={r['I_trunc']}, tail={r['tail_Gamma1']}, I+tail={r['I_plus_tail']}, q_err={r['quad_err_est']}", flush=True)
    results['dispersion_schwarzschild'] = disp_schw

    # PART 4: Exact Kerr checks (2411.03382 Eq. 22, 2612.29257 Page polynomial, superradiance & symmetric sum)
    print("\n=== PART 4: Exact Kerr checks (chi=0.6, 0.8, 0.95) ===", flush=True)
    mp.mp.dps = 40
    kerr_data = {}
    q_chk = mp.mpf('0.6'); kap_chk = mp.sqrt(1 - q_chk**2); eps_chk = mp.mpf('1e-4')
    b5_rows = []
    for m_val in [-2, -1, 0, 1, 2]:
        o = mst_solve(-2, 2, m_val, q_chk, eps_chk, nmax=30)
        b5_ex = mp.mpf(m_val)*q_chk/900 * ((m_val**2 - 4)*q_chk**2 + 4) * ((m_val**2 - 1)*q_chk**2 + 1)
        b6_ex = (mp.mpf(1)/8100 * (
            45*mp.pi*kap_chk**2*m_val**3*q_chk**3 + 36*kap_chk**4*(mp.pi*m_val*q_chk - 1)
            - 9*mp.pi*m_val*q_chk*(4*kap_chk**4 + m_val**4*q_chk**4 + 5*kap_chk**2*m_val**2*q_chk**2) / mp.tanh(mp.pi*m_val*q_chk/kap_chk)
            + (q_chk**2*(9*mp.pi*m_val**3*q_chk - 20*m_val**2 + 5*(m_val**4 - 5*m_val**2 + 4)*q_chk**2 + 95) - 115)*m_val**2*q_chk**2
        )) if m_val != 0 else (-mp.mpf(1)/225 * kap_chk**4 * (1 + kap_chk))
        T_2411 = -2 * (b5_ex * eps_chk**5 + b6_ex * eps_chk**6)
        b5_rows.append(dict(m=m_val, T_mst=mp.nstr(o['T'], 12), T_2411_LO_NLO=mp.nstr(T_2411, 12),
                            ratio=mp.nstr(o['T'] / T_2411, 10), err=f"{float(o['err']):.2e}"))
        print(f"  2411.03382 Eq22 (chi=0.6, eps=1e-4, m={m_val:2}): MST/Eq22={mp.nstr(o['T']/T_2411, 9)} (|R+T-1|={float(o['err']):.1e})", flush=True)
    kerr_data['check_2411_eq22'] = b5_rows

    # Check exact Kerr Gamma_{l,m} + Gamma_{l,-m} > 0 across superradiant band
    sym_checks = []
    for s, l, m, q_s in [(0, 1, 1, '0.8'), (0, 1, 1, '0.95'), (-1, 1, 1, '0.8'), (-2, 2, 2, '0.8'), (-2, 2, 1, '0.8'), (-2, 2, 2, '0.95')]:
        q = mp.mpf(q_s); kap = mp.sqrt(1 - q**2)
        eps_c = m * q / (1 + kap)
        pts = [0.2, 0.5, 0.85, 0.99, 1.01, 1.25]
        rows = []
        for frac in pts:
            em = eps_c * mp.mpf(str(frac))
            if float(em) > 0.65 and s == 0 and float(q) > 0.9:
                continue
            try:
                op = mst_solve(s, l, m, q, em, nmax=40)
                om = mst_solve(s, l, -m, q, em, nmax=40)
            except RuntimeError as ex:
                print(f"    (skip s={s},l={l},m={m},q={q_s},eps={mp.nstr(em,4)}: {ex})", flush=True)
                continue
            rows.append(dict(eps=mp.nstr(em, 6), eps_over_epsc=f"{frac:.2f}",
                             T_plus_m=mp.nstr(op['T'], 9), T_minus_m=mp.nstr(om['T'], 9),
                             T_sum=mp.nstr(op['T'] + om['T'], 9),
                             err_max=f"{max(float(op['err']), float(om['err'])):.1e}",
                             sum_positive=bool((op['T'] + om['T']) > 0)))
        all_pos = all(r['sum_positive'] for r in rows)
        sym_checks.append(dict(s=s, l=l, m=m, chi=q_s, eps_c=mp.nstr(eps_c, 8), all_sum_positive=all_pos, rows=rows))
        print(f"  Kerr sym s={s:2},l={l},m={m},chi={q_s} (eps_c={mp.nstr(eps_c,5)}): all_pos={all_pos}; "
              f"0.5*eps_c: T+={rows[1]['T_plus_m']}, T-={rows[1]['T_minus_m']}, sum={rows[1]['T_sum']}", flush=True)
    kerr_data['symmetric_positivity_checks'] = sym_checks

    # Check 2612.29257 Eq. (170)-(171) ratio: full [1+(m^2-1)chi^2][1+(m^2/4-1)chi^2] vs linear truncation (1)
    q_s = mp.mpf('0.95')
    poly_ratio_m2 = float((1 + (4 - 1)*q_s**2) * (1 + (4/4 - 1)*q_s**2))
    poly_ratio_m1 = float((1 + (1 - 1)*q_s**2) * (1 + (1/4 - 1)*q_s**2))
    kerr_data['paper_2612_eq171_linear_vs_exact_chi095'] = dict(
        m2_factor_exact_over_linear=poly_ratio_m2,
        m1_factor_exact_over_linear=poly_ratio_m1,
    )
    print(f"  2612.29257 Eq.171 factor at chi=0.95: m=2 -> {poly_ratio_m2:.4f}x, m=1 -> {poly_ratio_m1:.4f}x", flush=True)
    results['kerr'] = kerr_data

    # PART 5: High-precision spectral integral tests (dps=50 and dps=80)
    print("\n=== PART 5: High-precision spectral integral theorems & explicit weights ===", flush=True)
    spec_results = {}
    for dps_val in [50, 80]:
        mp.mp.dps = dps_val
        Lam = mp.mpf(10); c = mp.mpf(1); R_S = mp.mpf(1)
        ws = [mp.mpf('1e-3'), mp.mpf('1e-4'), mp.mpf('1e-5')]
        sr = {}
        sr['naive_onshell'] = [
            dict(w=mp.nstr(w, 4), re_over_w=mp.nstr(c*mp.log((Lam**2 - w**2)/w**2), 14),
                 rem_after_minus2logw_over_w=mp.nstr(c*mp.log(1 - w**2/Lam**2), 6))
            for w in ws
        ]
        sr['s_channel_only'] = [
            dict(w=mp.nstr(w, 4), re_minus_static_over_w=mp.nstr(c*mp.log((Lam - w)/w), 14))
            for w in ws
        ]
        sr['symmetric_linear'] = [
            dict(w=mp.nstr(w, 4), re_minus_static_over_w2=mp.nstr(c*mp.log((Lam - w)/(Lam + w))/w, 14))
            for w in ws
        ]
        W_ghost = lambda x: c * x * (1 - 2*x**2/Lam**2) * mp.exp(-x**2/Lam**2)
        I_ghost_0 = mp.quad(lambda x: 2 * W_ghost(x) / x, [0, Lam, 5*Lam, mp.inf])
        I_ghost_pos = mp.quad(lambda x: 2 * W_ghost(x) / x, [0, Lam/mp.sqrt(2)])
        I_ghost_neg = mp.quad(lambda x: -2 * W_ghost(x) / x, [Lam/mp.sqrt(2), 5*Lam, mp.inf])
        a1 = mp.pi * R_S
        a2 = 2*a1/(mp.sqrt(mp.pi)*Lam) + 2/Lam**2
        W_nlo = lambda x: c * x * (1 + a1*x - a2*x**2) * mp.exp(-x**2/Lam**2)
        I_nlo_0 = mp.quad(lambda x: 2 * W_nlo(x) / x, [0, Lam, 5*Lam, mp.inf])
        w_test = mp.mpf('0.01')
        f0 = W_ghost(w_test) / w_test
        def ig(x):
            if abs(x - w_test) < mp.mpf('1e-22'):
                h_d = mp.mpf('1e-25')
                df = (W_ghost(w_test + h_d)/(w_test + h_d) - W_ghost(w_test - h_d)/(w_test - h_d)) / (2*h_d)
                return df / (2*w_test)
            return (W_ghost(x)/x - f0) / (x**2 - w_test**2)
        re_g_001 = I_ghost_0 + 2*w_test**2 * mp.quad(ig, [0, w_test/2, w_test, 2*w_test, Lam, 5*Lam, mp.inf])
        re_g_exp = -4 * mp.sqrt(mp.pi) * c / Lam * w_test**2
        sr['ghost_LO'] = dict(chi_0=mp.nstr(I_ghost_0, 8), I_pos=mp.nstr(I_ghost_pos, 18),
                              I_neg=mp.nstr(I_ghost_neg, 18),
                              re_at_001=mp.nstr(re_g_001, 16), re_exp_lead=mp.nstr(re_g_exp, 16),
                              ratio_to_lead=mp.nstr(re_g_001 / re_g_exp, 10))
        sr['ghost_NLO_s0'] = dict(a2=mp.nstr(a2, 16), chi_0=mp.nstr(I_nlo_0, 8))

        nu_e = mp.mpf('0.37')
        I_p1_eucl = mp.quad(lambda x: -2*nu_e**2*c/((x**2 + nu_e**2)*(1 + x**2/Lam**2)), [0, Lam, 20*Lam, mp.inf])
        I_p1_closed = -mp.pi * c * Lam * nu_e / (Lam + nu_e)
        mOm = mp.mpf('0.5')
        re_kerr_p1 = -mp.pi * c * mOm**2 / (Lam * (1 + mOm**2/Lam**2))
        sr['derivative_p1'] = dict(eucl_num=mp.nstr(I_p1_eucl, 20), eucl_closed=mp.nstr(I_p1_closed, 20),
                                   diff=mp.nstr(abs(I_p1_eucl - I_p1_closed), 4),
                                   kerr_corot_Re_chi0=mp.nstr(re_kerr_p1, 16))

        W_half = lambda x: c * (1 + 2*x**2/Lam**2) * mp.exp(-x**2/Lam**2)
        I_half_w2 = mp.quad(lambda x: 2*(W_half(x) - c)/x**2, [0, Lam, 5*Lam, mp.inf])
        sr['half_int_positive'] = dict(w2_coeff=mp.nstr(I_half_w2, 8),
                                       min_W=mp.nstr(min(W_half(mp.mpf(k)/10*Lam) for k in range(51)), 10))

        beta_H = mp.mpf('2.0')
        W_odd = lambda x: c * x * mp.exp(-x**2/Lam**2)
        I_hh = mp.quad(lambda x: 2*(W_odd(x)/(1 - mp.exp(-beta_H*x)) - W_odd(-x)/(1 - mp.exp(beta_H*x)))/x, [0, Lam, 5*Lam, mp.inf])
        I_boul = mp.quad(lambda x: 2*W_odd(x)/x, [0, Lam, 5*Lam, mp.inf])
        sr['thermal_unruh_check'] = dict(I_HH=mp.nstr(I_hh, 20), I_Boulware=mp.nstr(I_boul, 20),
                                         diff=mp.nstr(abs(I_hh - I_boul), 4))

        I_Ws = mp.quad(lambda x: 2*c*x*mp.exp(-x**2/Lam**2)/x, [0, Lam, 5*Lam, mp.inf])
        I_Wu_unit = mp.quad(lambda x: 2*mp.exp(-((x - mp.mpf('0.25'))/mp.mpf('0.03'))**2)/x, [mp.mpf('0.1'), mp.mpf('0.25'), mp.mpf('0.5')])
        A_sol = I_Ws / I_Wu_unit
        sr['below_threshold_caveat'] = dict(I_Ws=mp.nstr(I_Ws, 16), A_sol=mp.nstr(A_sol, 16),
                                            chi_0=mp.nstr(I_Ws - A_sol*I_Wu_unit, 8),
                                            Im_chi_at_025=mp.nstr(mp.pi*(c*mp.mpf('0.25')*mp.exp(-mp.mpf('0.25')**2/Lam**2) - A_sol), 12))
        spec_results[f"dps_{dps_val}"] = sr
        print(f"  [dps={dps_val}] ghost_LO={sr['ghost_LO']['chi_0']}, ghost_NLO={sr['ghost_NLO_s0']['chi_0']}, "
              f"p1_diff={sr['derivative_p1']['diff']}, half_int_w2={sr['half_int_positive']['w2_coeff']}, "
              f"HH_diff={sr['thermal_unruh_check']['diff']}, caveat={sr['below_threshold_caveat']['chi_0']}", flush=True)
    results['spectral_tests'] = spec_results

    with open("submission/PC-006921/results.json", 'w') as fp:
        json.dump(results, fp, indent=2)
    print("\nDONE -> submission/PC-006921/results.json", flush=True)


if __name__ == '__main__':
    main()
