#!/usr/bin/env python3
"""Weak-glass inputs and numerical evaluations of scalar closures for PC-005690.

The legacy filename and JSON keys are retained. Maxima and transition
temperatures from scans are numerical estimates. step_certificate.py
independently encloses the supremum for the sharp-step constraints only.
T_lin = 2*lam*chi_W for p=2 is a weak-side bound only for the formally
continued Eqs. (1)-(4); marginal stability gives chi_W <= 1/sqrt(2*lam)
and hence T_lin <= sqrt(2*lam) <= T_K <= T_d, so T_lin gives no bound on
T_cu for the equilibrium Gibbs protocol. T_fol uses an empirical extra
relation and is not the dynamical T_cu.

Conventions match arXiv:2504.06849v2 Eqs. (7)-(8), arXiv:2504.12367, and arXiv:2608.20623:
  f(q) = lam * q^p + (1 - lam) * q^s,  integers 1 < p < s,  0 < lam < 1,
  H_N centered Gaussian on ||sigma||^2 = N with Cov(H_N(s), H_N(s')) = N f(s.s'/N).
"""
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar


def f(q, p, s, lam):
    return lam * q**p + (1.0 - lam) * q**s


def fp(q, p, s, lam):
    return lam * p * q**(p - 1) + (1.0 - lam) * s * q**(s - 1)


def fpp(q, p, s, lam):
    a = lam * p * (p - 1) * q**(p - 2) if p >= 2 else 0.0
    b = (1.0 - lam) * s * (s - 1) * q**(s - 2) if s >= 2 else 0.0
    return a + b


def fppp(q, p, s, lam):
    a = lam * p * (p - 1) * (p - 2) * q**(p - 3) if p >= 3 else 0.0
    b = (1.0 - lam) * s * (s - 1) * (s - 2) * q**(s - 3) if s >= 3 else 0.0
    return a + b


def analyze_model(p, s, lam):
    fp1 = fp(1.0, p, s, lam)
    fpp1 = fpp(1.0, p, s, lam)
    fpp0 = fpp(0.0, p, s, lam)
    q_cl = math.sqrt(1.0 - fp1 / fpp1)
    X_mg = math.sqrt(fpp1) / fp1 - 1.0 / math.sqrt(fpp1)
    E_1 = -(fp1 / math.sqrt(fpp1) + X_mg)
    E_alg = -quad(lambda c: math.sqrt(fpp(c, p, s, lam)), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)[0]

    # T=inf aging phase from arXiv:2608.20623
    a1_star = None
    X1 = None
    if p == 2:
        l_1_1F = s / (3.0 * (s - 2.0))
        l_1F_F = (s**2 * (s - 1.0)) / ((s - 2.0) * (s**2 + s + 6.0))
        if lam <= l_1_1F:
            phase = "1RSB"
            chi_W = math.sqrt(fpp1) / fp1
            mu_W = 2.0 * math.sqrt(fpp1)
            E_W = E_1
            X1 = X_mg
            a1_star = 0.0
        elif lam < l_1F_F:
            phase = "1FRSB"
            a1_star = brentq(
                lambda a: (fp1 - fp(a, p, s, lam)) / (1.0 - a) - math.sqrt(fpp1 * fpp(a, p, s, lam)),
                1e-6,
                1.0 - 1e-4,
            )
            X1 = (math.sqrt(fpp1) - math.sqrt(fpp(a1_star, p, s, lam))) / (fp1 - fp(a1_star, p, s, lam))
            E_W = -(
                fp1 / math.sqrt(fpp1)
                + X1 * (1.0 - f(a1_star, p, s, lam))
                + quad(
                    lambda c: fp(c, p, s, lam) * fppp(c, p, s, lam) / (2.0 * fpp(c, p, s, lam) ** 1.5),
                    0.0,
                    a1_star,
                    epsabs=1e-13,
                    epsrel=1e-13,
                )[0]
            )
            chi_W = 1.0 / math.sqrt(fpp0)
            mu_W = 2.0 * math.sqrt(fpp1)
        else:
            phase = "FRSB"
            a1_star = 1.0
            X1 = fppp(1.0, p, s, lam) / (2.0 * fpp1**1.5)
            E_W = E_alg
            chi_W = 1.0 / math.sqrt(fpp0)
            mu_W = 2.0 * math.sqrt(fpp1)
        T_lin = fpp0 * chi_W
    else:
        # For p=3, s<10: always 1RSB (arXiv:2608.20623)
        l_1_1F = None
        l_1F_F = None
        phase = "1RSB" if (p == 3 and s < 10) else "check"
        chi_W = math.sqrt(fpp1) / fp1
        mu_W = 2.0 * math.sqrt(fpp1)
        E_W = E_1
        X1 = X_mg
        a1_star = 0.0
        T_lin = 0.0

    # Equilibrium 1RSB dynamical transition T_d (Crisanti-Sommers, m=1):
    #   beta^2 fp(q) = q / (1 - q),  T_d = max_q sqrt(fp(q)(1-q)/q)
    qs = np.linspace(1e-6, 1.0 - 1e-6, 200000)
    td_vals = np.sqrt(fp(qs, p, s, lam) * (1.0 - qs) / qs)
    i_d = int(np.argmax(td_vals))
    q_d = float(qs[i_d])
    T_d = float(td_vals[i_d])
    if p == 2 and math.sqrt(fpp0) >= T_d:
        T_d = math.sqrt(fpp0)
        q_d = 0.0

    # Equilibrium 1RSB Kauzmann transition T_K: sigma(q) = b^2 f(q) + ln(1-q) + q = 0 for q in (q_d, 1)
    def sigma_q(q):
        b2 = q / (fp(q, p, s, lam) * (1.0 - q))
        return b2 * f(q, p, s, lam) + math.log(1.0 - q) + q

    if q_d == 0.0:
        q_K, T_K = 0.0, T_d
    else:
        q_grid = 1.0 - np.geomspace(1.0 - q_d, 1e-10, 4000)
        vals = [sigma_q(float(qq)) for qq in q_grid]
        q_K, T_K = 0.0, T_d
        for k in range(len(vals) - 1):
            if vals[k] <= 0.0 and vals[k + 1] >= 0.0:
                q_K = float(brentq(sigma_q, float(q_grid[k]), float(q_grid[k + 1])))
                T_K = 1.0 / math.sqrt(q_K / (fp(q_K, p, s, lam) * (1.0 - q_K)))
                break

    # Scalar one-step state-following equations (FFRT, arXiv:1903.01421v3 App. D).
    #   chi(C1) = sqrt(fpp1)*(1-C1)/(fp1 - fp(C1))
    #   q0(C1)^2 = C1 - chi(C1)^2 * fp(C1)
    #   T(C1) = chi(C1) * fp(q0) / q0
    c_grid = np.linspace(1e-6, 1.0 - 1e-6, 200000)
    chi_g = math.sqrt(fpp1) * (1.0 - c_grid) / (fp1 - fp(c_grid, p, s, lam))
    arg = c_grid - chi_g**2 * fp(c_grid, p, s, lam)
    ok = arg > 0.0
    if ok.any():
        q0_g = np.sqrt(arg[ok])
        T_sp = chi_g[ok] * fp(q0_g, p, s, lam) / q0_g
        T_0 = float(T_sp.max())
        # Lower edge T_SF (= T_cl) at C1 -> 1: chi(1) = 1/sqrt(fpp1), q0(1) = q_cl
        T_SF = float((1.0 / math.sqrt(fpp1)) * fp(q_cl, p, s, lam) / q_cl)
    else:
        T_0 = None
        T_SF = None

    # FFRT Sec. VII Eq. (10), Appendix E Eq. (22), and empirical Eq. (24) (HTML).
    # The latter yields the formal estimate T_fol. It is not used in the bound.
    # The two alternative scans below assume a gap with no fixed-time response.
    def fp_over_q(q):
        return lam*p*q**(p-2) + (1-lam)*s*q**(s-2)

    C1_step = None
    if phase == "1RSB":
        T_fol = (q_cl**p) / X_mg
        # Max over q0 in (0, q_cl] of (chi_W - X_mg * q0/q_cl) * fp(q0)/q0
        q_scan = np.linspace(0.0, q_cl, 200001)
        t_nogo = (chi_W - X_mg * q_scan / q_cl) * fp_over_q(q_scan)
        T_nogo_C1_qcl = float(t_nogo.max())
        q_nogo_max = float(q_scan[int(np.argmax(t_nogo))])
        # Also max over q0 in (0, 1] of (chi_W - X_mg * q0) * fp(q0)/q0 (even weaker C1 >= q0!)
        q_scan2 = np.linspace(0.0, 1.0, 200001)
        t_nogo2 = (chi_W - X_mg * q_scan2) * fp_over_q(q_scan2)
        T_nogo_C1_ge_q0 = float(t_nogo2.max())
        # Step-only consistency test using both (8) and FFRT's first relation.
        # Parameterizing by C1 gives q^2 directly, and retains the q -> 0
        # endpoint which a finite lower cutoff in a q scan would miss.
        def step_temperature(c):
            chi = chi_W - X_mg*c
            q2 = X_mg*chi*c*fp(c, p, s, lam)
            return np.where(q2 <= c*c, chi*fp_over_q(np.sqrt(q2)), -np.inf)

        candidates = np.linspace(0.0, 1.0, 10001)
        temps = step_temperature(candidates)
        best = int(np.argmax(temps))
        C1_step = float(candidates[best])
        T_nogo_M1 = float(temps[best])
        if 0 < best < len(candidates)-1:
            opt = minimize_scalar(lambda c: -float(step_temperature(c)),
                                  bounds=(candidates[best-1], candidates[best+1]),
                                  method="bounded", options={"xatol": 1e-13})
            if opt.success and -opt.fun > T_nogo_M1:
                T_nogo_M1, C1_step = float(-opt.fun), float(opt.x)
    else:
        T_fol = None
        T_nogo_C1_qcl = None
        q_nogo_max = None
        T_nogo_C1_ge_q0 = None
        T_nogo_M1 = None

    return {
        "p": p,
        "s": s,
        "lam": lam,
        "phase_Tinf": phase,
        "q_cl": q_cl,
        "X_mg": X_mg,
        "a1_star": a1_star,
        "X1": X1,
        "chi_W": chi_W,
        "mu_W": mu_W,
        "E_W": E_W,
        "E_1RSB_cont": E_1,
        "E_alg": E_alg,
        "q_d": q_d,
        "T_d": T_d,
        "q_K": q_K,
        "T_K": T_K,
        "T_SF": T_SF,
        "T_0_speRSB": T_0,
        "T_lin": T_lin,
        "T_fol": T_fol,
        "T_nogo_C1_qcl": T_nogo_C1_qcl,
        "q_nogo_max": q_nogo_max,
        "T_nogo_C1_ge_q0": T_nogo_C1_ge_q0,
        "T_nogo_M1": T_nogo_M1,
        "C1_step_estimate": C1_step,
        "lam_1_1F": l_1_1F,
        "lam_1F_F": l_1F_F,
    }


def main():
    models = [
        (2, 3, 0.30),
        (2, 3, 0.50),
        (2, 3, 0.70),
        (2, 5, 0.20),
        (2, 5, 0.50),
        (2, 5, 0.70),
        (2, 5, 0.95),
        (3, 4, 0.50),
        (3, 4, 0.75),
        (3, 5, 0.50),
        (3, 6, 0.50),
        (3, 9, 0.50),
    ]
    rows = [analyze_model(*m) for m in models]
    hdr = (
        f"{'model':11s} {'ph':5s} {'T_d':>8s} {'T_K':>8s} {'T_SF':>8s} {'T_0':>8s} "
        f"{'T_lin':>8s} {'step_sup':>8s} {'T_fol':>8s} {'E_W':>10s} {'chi_W':>7s} {'X_mg':>7s}"
    )
    print("Scalar reference values only. step_sup and T_fol do not select T_cu.")
    print(hdr)
    for r in rows:
        def fmt(v, w=8, d=5):
            return f"{v:{w}.{d}f}" if v is not None else " " * (w - 3) + "n/a"
        print(
            f"({r['p']}+{r['s']},{r['lam']:.2f}) {r['phase_Tinf']:5s} "
            f"{fmt(r['T_d'])} {fmt(r['T_K'])} {fmt(r['T_SF'])} {fmt(r['T_0_speRSB'])} "
            f"{fmt(r['T_lin'])} {fmt(r['T_nogo_M1'])} {fmt(r['T_fol'])} "
            f"{fmt(r['E_W'],10,6)} {fmt(r['chi_W'],7,4)} {fmt(r['X_mg'],7,4)}"
        )

    out_path = "theory_table.json"
    import sys
    if len(sys.argv) > 1:
        out_path = sys.argv[1]
    with open(out_path, "w") as fh:
        json.dump(rows, fh, indent=2, allow_nan=False)
        fh.write("\n")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
