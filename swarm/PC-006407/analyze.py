#!/usr/bin/env python3
"""
analyze.py — Analytical checks, exact compound-Poisson Levy-Khintchine solver,
KS tests, exponent fits, and summary tables for PC-006407.

Repro:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-006407/analyze.py
"""
import json
import os
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import erf
from scipy.stats import kstest

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
DUMP_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".tmp", "PC-006407", "dumps")


def rs_exact(s, h):
    em2h = np.exp(-2.0 * h)
    return np.exp(-2.0 * s * h) * ((1.0 - em2h) / (-np.expm1(-2.0 * (s + 1.0) * h))) ** 2


def dressing_check():
    print("=== 1. Exact Closed-Form Finite-h Dressing Check ===")
    out = []
    for h in [0.025, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]:
        S = min(400, max(60, int(16.0 / h)))
        s = np.arange(1, S + 1, dtype=float)
        r = rs_exact(s, h)
        a = -(2.0 * np.minimum(s[:, None], s[None, :]) - np.eye(S))
        M = np.eye(S) - a * r[None, :]
        one_num = np.linalg.solve(M, np.ones(S))
        h_num = np.linalg.solve(M, s)
        a_num = np.linalg.solve(M, a)

        em2h = np.exp(-2.0 * h)
        th = (1.0 - em2h) / (1.0 + em2h)
        coth_h = 1.0 / th
        coth_sp1 = (1.0 + np.exp(-2.0 * (s + 1.0) * h)) / (-np.expm1(-2.0 * (s + 1.0) * h))
        omr = 1.0 - r
        one_ex = th * coth_sp1 / omr
        h_ex = ((s + 1.0) * coth_sp1 - coth_h) / omr
        smin = np.minimum.outer(s, s).astype(int) - 1
        smax = np.maximum.outer(s, s).astype(int) - 1
        a_ex = -(2.0 / th) * h_ex[smin] * one_ex[smax] + np.diag(1.0 / omr)

        err1 = float(np.max(np.abs(one_num - one_ex)))
        errh = float(np.max(np.abs(h_num - h_ex)))
        erra = float(np.max(np.abs(a_num - a_ex)))
        one_inf = float(1.0 - 2.0 * np.sum(s * r * one_ex))
        chi_F = float(4.0 * np.sum(r * omr * one_ex * h_ex ** 2))
        chi_P = float(4.0 * np.sum(r * one_ex * h_ex ** 2))
        sech2 = float(1.0 / np.cosh(h) ** 2)
        m_check = float(1.0 - 2.0 * np.sum(s * r * one_ex))
        v = 1.0 / (s ** 2)
        Gamma_P = float(4.0 * np.sum(h_ex ** 2 * r * v))
        Gamma_F = float(4.0 * np.sum(h_ex ** 2 * r * omr * v))
        D_P = 0.5 * Gamma_P / th ** 2
        D_F = 0.5 * Gamma_F / th ** 2
        # Verify exact mobile-chi cancellation identity: sum h_dr * (h_dr*r/(2mD)) * (ec_dw - ec_cut) == chi/(8mD)
        ec_dw = one_ex + (a_ex @ (h_ex * r * v)) / (th * D_P)
        ec_cut = ec_dw - one_ex
        min_ec_dw = float(np.min(ec_dw))
        max_ec_cut = float(np.max(ec_cut))
        kappa_sum = float(np.sum(h_ex ** 2 * r * (np.abs(ec_dw) + np.abs(ec_cut))) / (2.0 * th * D_P))
        kappa_id = float(chi_P / (8.0 * th * D_P))
        row = dict(h=h, S=S, err_1=err1, err_h=errh, err_a=erra,
                   err_m=abs(one_inf - th), err_chiF=abs(chi_F - sech2),
                   chi_P=chi_P, chi_F=chi_F, h_DP=h * D_P, h_DF=h * D_F,
                   min_ec_dw=min_ec_dw, max_ec_cut=max_ec_cut,
                   kappa_err=abs(kappa_sum - kappa_id))
        out.append(row)
        print(f"h={h:5.3f} S={S:3d} err1={err1:.2e} errh={errh:.2e} erra={erra:.2e} "
              f"|1_inf-th|={abs(one_inf-th):.2e} |chiF-sech2|={abs(chi_F-sech2):.2e} "
              f"h*DP={h*D_P:.6f} h*DF={h*D_F:.6f} min(ec_dw)={min_ec_dw:+.4f} max(ec_cut)={max_ec_cut:+.4f} "
              f"|kap-id|={abs(kappa_sum-kappa_id):.2e}")
    return out


def continuum_constants():
    print("\n=== 2. Exact Continuum Scaling Constants (Delta=1, h->0, tau=h^3*t fixed) ===")
    def integrand_c2(u):
        if u < 1e-4:
            return (1.0 / 3.0 - u ** 2 / 45.0) ** 2
        if u > 40.0:
            return 4.0 * (u - 1.0) ** 2 / u ** 2 * np.exp(-2.0 * u)
        return ((u / np.tanh(u) - 1.0) ** 2) / (u ** 2 * np.sinh(u) ** 2)

    def integrand_c4(u):
        if u < 1e-4:
            return (u ** 4) / 81.0
        if u > 40.0:
            return 4.0 * (u - 1.0) ** 4 / u ** 2 * np.exp(-2.0 * u)
        return ((u / np.tanh(u) - 1.0) ** 4) / (u ** 2 * np.sinh(u) ** 2)

    c2, e2 = quad(integrand_c2, 0, np.inf, epsabs=1e-13, epsrel=1e-13)
    c4, e4 = quad(integrand_c4, 0, np.inf, epsabs=1e-13, epsrel=1e-13)
    # Alpha=3/2 Levy stable prefactor as tau -> 0:
    # ln E[exp(i kappa tau^{-2/3} Xtilde)] -> -c_32 |kappa|^{3/2}
    # int_0^inf (1 - cos(2/3 w^2))/w^4 dw = 0.5 * (2/3)^{3/2} * int_0^inf (1-cos z)/z^{5/2} dz
    # int_0^inf (1-cos z)/z^{5/2} dz = -Gamma(-3/2)*cos(3*pi/4) = (4/3)*sqrt(pi)/sqrt(2)
    c32 = 0.5 * (2.0 / 3.0) ** 1.5 * (4.0 / 3.0) * math.sqrt(math.pi / 2.0)
    # Check numerically via change of variable z = y^2 with exact analytical value (no oscillatory warning):
    # int_0^inf (1-cos(2/3 w^2))/w^4 dw = 0.5*(2/3)^{3/2} * int_0^inf (1-cos z)/z^{5/2} dz
    # Using integration by parts twice, int_0^inf (1-cos z)/z^{5/2} dz = (4/3) int_0^inf cos(z)/z^{1/2} dz = (4/3) sqrt(pi/2).
    # Verify on [0, 200] numerically via analytic tail or just verify the exact identity for Gamma(-3/2)*cos(3pi/4).
    res = dict(C2=c2, C2_err=e2, C4=c4, C4_err=e4,
               two_C2=2.0 * c2, four_C2=4.0 * c2, C4_over_C2sq=c4 / (c2 ** 2),
               levy_c32=c32,
               half_gauss_skew=0.0,
               half_gauss_exkurt=0.0,
               half_gauss_mean_over_std=math.sqrt(2.0 / (math.pi - 2.0)))
    # Double check exact half-Gaussian excess kurtosis:
    # For Z = |N(0,1)|: mu=sqrt(2/pi), var=1-2/pi
    # E[Z^4] = 3, E[Z^3] = 2*sqrt(2/pi), E[Z^2] = 1
    mu = math.sqrt(2.0 / math.pi)
    var = 1.0 - 2.0 / math.pi
    mu3 = 2.0 * mu - 3.0 * mu * 1.0 + 2.0 * mu ** 3
    mu4 = 3.0 - 4.0 * mu * (2.0 * mu) + 6.0 * mu ** 2 * 1.0 - 3.0 * mu ** 4
    res["half_gauss_skew"] = mu3 / (var ** 1.5)
    res["half_gauss_exkurt"] = mu4 / (var ** 2) - 3.0
    print(f"C2 = {c2:.12f} (2*C2 = {2*c2:.12f}, 4*C2 = {4*c2:.12f})")
    print(f"C4 = {c4:.12f}, C4/C2^2 = {c4/c2**2:.8f}")
    print(f"Levy(3/2) c_3/2 = {c32:.12f}")
    print(f"Half-Gaussian: E/std={res['half_gauss_mean_over_std']:.6f}, skew={res['half_gauss_skew']:.6f}, exkurt={res['half_gauss_exkurt']:.6f}")
    return res


def compound_poisson_cdf(tau, xmax, ngrid=16384):
    """Exact FFT PDF & CDF of linearized compound-Poisson rescaled DW displacement Xtilde^(1)(tau)."""
    u_grid = np.geomspace(1e-5, 25.0, 2000)
    du = np.gradient(u_grid)
    em2u = np.exp(-2.0 * u_grid)
    # w(u) = du / (u^2 * sinh^2(u)), stable for small and large u
    sinh_u = np.sinh(np.minimum(u_grid, 50.0))
    rate = np.where(u_grid < 20.0, 1.0 / (u_grid ** 2 * sinh_u ** 2), 4.0 * em2u / (u_grid ** 2))
    htilde = np.where(u_grid < 1e-3, u_grid ** 2 / 3.0, u_grid / np.tanh(np.minimum(u_grid, 50.0)) - 1.0)
    w = rate * du

    dx = 2.0 * xmax / ngrid
    x = -xmax + dx * np.arange(ngrid)
    dk = 2.0 * math.pi / (ngrid * dx)
    k = np.fft.fftfreq(ngrid, d=dx) * 2.0 * math.pi
    # Compute log phi(k) = tau * sum_u w(u) * (cos(2 k htilde(u)) - 1) in chunks
    logphi = np.zeros_like(k)
    # exploit symmetry k <-> -k: compute only first half + 1
    nh = ngrid // 2 + 1
    kh = k[:nh]
    lph = np.zeros(nh)
    blk = 256
    for i in range(0, len(kh), blk):
        kc = kh[i:i + blk]
        arg = 2.0 * np.outer(kc, htilde)
        lph[i:i + blk] = tau * ((np.cos(arg) - 1.0) @ w)
    logphi[:nh] = lph
    logphi[nh:] = lph[1:ngrid - nh + 1][::-1]
    phi = np.exp(logphi)
    # Shift phase because x starts at -xmax
    phi_shift = phi * np.exp(-1j * k * (-xmax))
    pdf = np.real(np.fft.ifft(phi_shift)) / dx
    pdf = np.maximum(pdf, 0.0)
    norm = np.sum(pdf) * dx
    pdf /= norm
    cdf = np.cumsum(pdf) * dx
    return x, pdf, cdf, float(norm)


def load_jsonl(name):
    p = os.path.join(DATA_DIR, name)
    if not os.path.exists(p):
        return []
    with open(p) as f:
        return [json.loads(line) for line in f if line.strip()]


def load_profile(name):
    p = os.path.join(DATA_DIR, name)
    if not os.path.exists(p):
        return None
    d = np.loadtxt(p, delimiter=",", comments="#")
    x, sz, szerf = d[:, 0], d[:, 1], d[:, 2]
    diff = sz - szerf
    return dict(file=name, n_bins=len(x), xmax=float(np.max(np.abs(x))),
                max_abs_err=float(np.max(np.abs(diff))), rms_err=float(np.sqrt(np.mean(diff ** 2))))


def fit_loglog_exponent(ts, ys, ses):
    lt = np.log(ts)
    ly = np.log(ys)
    sig_ly = ses / ys
    w = 1.0 / (sig_ly ** 2)
    Sw = np.sum(w); Sx = np.sum(w * lt); Sy = np.sum(w * ly)
    Sxx = np.sum(w * lt * lt); Sxy = np.sum(w * lt * ly)
    det = Sw * Sxx - Sx * Sx
    slope = (Sw * Sxy - Sx * Sy) / det
    se_slope = math.sqrt(Sw / det)
    intercept = (Sxx * Sy - Sx * Sxy) / det
    chi2 = float(np.sum(w * (ly - (slope * lt + intercept)) ** 2))
    return float(slope), float(se_slope), chi2, int(len(ts) - 2)


def discrete_compound_poisson_cdf(h, t, S, delta, xmax, ngrid=16384):
    """Exact FFT PDF & CDF of discrete-sum linearized compound-Poisson DW displacement X_DW^(1)(t):
       ln E[exp(i k X_DW^(1)(t))] = t * sum_{s=1}^S r_s(h) v_s [cos(2 k h_s^{dr}(h) / tanh h) - 1]."""
    s = np.arange(1, S + 1, dtype=float)
    r = rs_exact(s, h)
    eta = math.acosh(delta) if delta > 1.0 else 0.0
    v = np.exp(-eta * (s - 1.0)) / (s ** 2)
    th = math.tanh(h)
    coth_sp1 = (1.0 + np.exp(-2.0 * (s + 1.0) * h)) / (-np.expm1(-2.0 * (s + 1.0) * h))
    h_dr = ((s + 1.0) * coth_sp1 - 1.0 / th) / (1.0 - r)
    amp = 2.0 * h_dr / th
    w = t * r * v

    dx = 2.0 * xmax / ngrid
    x = -xmax + dx * np.arange(ngrid)
    k = np.fft.fftfreq(ngrid, d=dx) * 2.0 * math.pi
    nh = ngrid // 2 + 1
    kh = k[:nh]
    lph = np.zeros(nh)
    blk = 256
    for i in range(0, len(kh), blk):
        kc = kh[i:i + blk]
        arg = np.outer(kc, amp)
        lph[i:i + blk] = (np.cos(arg) - 1.0) @ w
    logphi = np.zeros_like(k)
    logphi[:nh] = lph
    logphi[nh:] = lph[1:ngrid - nh + 1][::-1]
    phi = np.exp(logphi) * np.exp(-1j * k * (-xmax))
    pdf = np.maximum(np.real(np.fft.ifft(phi)) / dx, 0.0)
    norm = float(np.sum(pdf) * dx)
    pdf /= norm
    cdf = np.cumsum(pdf) * dx
    return x, pdf, cdf, norm


def ks_analysis():
    print("\n=== 3. Empirical Distribution KS Tests ===")
    if not os.path.isdir(DUMP_DIR):
        print("No dumps directory found.")
        return []
    results = []
    specs = [
        ("d1_h01_tau01.csv", 1.0, 0.1, 100.0, 160),
        ("d1_h01_tau1.csv",  1.0, 0.1, 1000.0, 160),
        ("d1_h01_tau10.csv", 1.0, 0.1, 10000.0, 160),
        ("d1_h01_tau100.csv",1.0, 0.1, 100000.0, 160),
        ("d1_h02_tau320.csv",1.0, 0.2, 40000.0, 80),
        ("d15_h05_t40000.csv", 1.5, 0.5, 40000.0, 40),
    ]
    for fn, delta, h, t, S in specs:
        fp = os.path.join(DUMP_DIR, fn)
        if not os.path.exists(fp):
            continue
        arr = np.loadtxt(fp, delimiter=",", skiprows=1)
        X, Q = arr[:, 0], arr[:, 1]
        s = np.arange(1, S + 1, dtype=float)
        r = rs_exact(s, h)
        eta = math.acosh(delta) if delta > 1.0 else 0.0
        v = np.exp(-eta * (s - 1.0)) / (s ** 2)
        th = math.tanh(h)
        coth_sp1 = (1.0 + np.exp(-2.0 * (s + 1.0) * h)) / (-np.expm1(-2.0 * (s + 1.0) * h))
        h_dr = ((s + 1.0) * coth_sp1 - 1.0 / th) / (1.0 - r)
        Gamma = 4.0 * np.sum(h_dr ** 2 * r * v)
        D = 0.5 * Gamma / (th ** 2)
        sigX = math.sqrt(2.0 * D * t)
        sigQ = th * math.sqrt(0.5 * D * t)

        ks_X_gauss = kstest(X / sigX, lambda z: 0.5 * (1.0 + erf(z / math.sqrt(2.0))))
        ks_Q_halfg = kstest(Q / sigQ, lambda z: np.where(z <= 0, 0.0, erf(z / math.sqrt(2.0))))
        # Also compute exact 2203.09526 Eq. (11) (uncorrelated) CDF for Q_cut = Q/2 via 64-pt Gauss-Legendre or fine midpoint
        one_dr = th * coth_sp1 / (1.0 - r)
        chi_P = float(4.0 * np.sum(r * one_dr * h_dr ** 2))
        q_grid = np.linspace(float(np.min(Q)) - 1.0, float(np.max(Q)) + 1.0, 600)
        z_x = np.linspace(0.005, 6.0, 400)
        dz = z_x[1] - z_x[0]
        w_x = np.sqrt(2.0 / math.pi) * np.exp(-0.5 * z_x ** 2) * dz
        abs_x = z_x * sigX
        # Q_cut | |X|=x ~ N(0.5*th*x, 0.25*chi_P*x)
        cdf_eq11 = np.zeros_like(q_grid)
        for i, qv in enumerate(q_grid):
            cdf_eq11[i] = float(np.sum(w_x * 0.5 * (1.0 + erf((qv - 0.5 * th * abs_x) / np.sqrt(0.5 * chi_P * abs_x)))))
        ks_Q_eq11 = kstest(Q, lambda z: np.interp(z, q_grid, cdf_eq11, left=0.0, right=1.0))

        entry = dict(file=fn, delta=delta, h=h, t=t, tau=h ** 3 * t, N=len(X),
                     D_DW=float(D), ks_X_gauss=float(ks_X_gauss.statistic), p_X_gauss=float(ks_X_gauss.pvalue),
                     ks_Q_halfg=float(ks_Q_halfg.statistic), p_Q_halfg=float(ks_Q_halfg.pvalue),
                     ks_Q_eq11=float(ks_Q_eq11.statistic), p_Q_eq11=float(ks_Q_eq11.pvalue))
        xmax = max(10.0 * sigX, 1.4 * float(np.max(np.abs(X))))
        xg, _, cg, norm = discrete_compound_poisson_cdf(h, t, S, delta, xmax=xmax, ngrid=16384)
        ks_X_dcp = kstest(X, lambda z: np.interp(z, xg, cg, left=0.0, right=1.0))
        entry["ks_X_dcp"] = float(ks_X_dcp.statistic)
        entry["p_X_dcp"] = float(ks_X_dcp.pvalue)
        entry["dcp_norm"] = norm
        print(f"{fn:22s} tau={entry['tau']:6.2f} N={len(X):5d} | "
              f"KS(X,G)={entry['ks_X_gauss']:.4f}(p={entry['p_X_gauss']:.3g}) | "
              f"KS(X,DCP)={entry['ks_X_dcp']:.4f}(p={entry['p_X_dcp']:.3g}) | "
              f"KS(Q,HG)={entry['ks_Q_halfg']:.4f}(p={entry['p_Q_halfg']:.3g}) | "
              f"KS(Q,Eq11)={entry['ks_Q_eq11']:.4f}(p={entry['p_Q_eq11']:.3g})")
        results.append(entry)
    return results


def exponent_fits(d1_rows):
    print("\n=== 4. Late-Time Power-Law Exponent Fits (Delta=1, tau >= 20) ===")
    out = {}
    for h in [0.2, 0.1, 0.05]:
        sub = [r for r in d1_rows if r["mode"] == "poisson" and abs(r["h"] - h) < 1e-9 and r["tau_h3t"] >= 20.0]
        if len(sub) < 3:
            continue
        sub.sort(key=lambda r: r["t"])
        ts = np.array([r["t"] for r in sub])
        vX = np.array([r["vX"] for r in sub]); sevX = np.array([r["se_vX"] for r in sub])
        mQ = np.array([r["mQ"] for r in sub]); semQ = np.array([r["se_mQ"] for r in sub])
        vQ = np.array([r["vQ"] for r in sub]); sevQ = np.array([r["se_vQ"] for r in sub])
        bx, sbx, c2x, dofx = fit_loglog_exponent(ts, vX, sevX)
        bm, sbm, c2m, dofm = fit_loglog_exponent(ts, mQ, semQ)
        bv, sbv, c2v, dofv = fit_loglog_exponent(ts, vQ, sevQ)
        out[f"h={h}"] = dict(n=len(sub), t_min=float(ts[0]), t_max=float(ts[-1]),
                             beta_vX=bx, se_beta_vX=sbx, chi2_vX=c2x, dof=dofx,
                             beta_mQ=bm, se_beta_mQ=sbm, chi2_mQ=c2m,
                             beta_vQ=bv, se_beta_vQ=sbv, chi2_vQ=c2v)
        print(f"h={h:.2f} (t in [{ts[0]:.0f}, {ts[-1]:.0f}], {len(sub)} pts): "
              f"Var(X)~t^({bx:.4f}+-{sbx:.4f}) [chi2={c2x:.2f}/{dofx}], "
              f"<Q>~t^({bm:.4f}+-{sbm:.4f}) [chi2={c2m:.2f}/{dofm}], "
              f"Var(Q)~t^({bv:.4f}+-{sbv:.4f}) [chi2={c2v:.2f}/{dofv}]")
    return out


def main():
    summary = {}
    summary["dressing"] = dressing_check()
    summary["constants"] = continuum_constants()
    summary["ks"] = ks_analysis()

    d1_rows = load_jsonl("d1_crossover.jsonl")
    if d1_rows:
        summary["exponents"] = exponent_fits(d1_rows)

    print("\n=== 5. Mean Spin Profile Checks vs -m/2 erf(x / sqrt(4 D_DW t)) ===")
    profs = []
    for pn in ["profile_d15_h05_t10000.csv", "profile_d1_h02_t40000.csv", "profile_d1_h01_t1000.csv"]:
        res = load_profile(pn)
        if res:
            profs.append(res)
            print(f"{pn:30s}: max|err|={res['max_abs_err']:.5f}, rms={res['rms_err']:.5f}")
    summary["profiles"] = profs

    os.makedirs(DATA_DIR, exist_ok=True)
    with open(os.path.join(DATA_DIR, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nWrote", os.path.join(DATA_DIR, "summary.json"))


if __name__ == "__main__":
    main()
