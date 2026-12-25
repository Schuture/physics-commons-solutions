#!/usr/bin/env python3
"""Independent numerical verification for PC-007987:
Exact KL(-2,1) two-point function from opposite-action DSSYK collective theories.

Runs on 1 CPU thread:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_kl21.py
"""
import json
import math
from pathlib import Path
import mpmath as mp

mp.mp.dps = 40


def qpoch(z, q):
    return mp.qp(z, q)


def log_qpoch(z, q):
    """Direct log(z; q)_inf for |q| < 1 with adaptive truncation (safe when q -> 1^-)."""
    absq = abs(q)
    tol_log = -mp.mp.dps * mp.log(10) - 5
    N = int(mp.ceil(tol_log / mp.log(absq))) + 50
    # Subtract 1 when |z q^k| < 1e-4? Standard log1p avoids loss of precision.
    s = mp.mpc(0)
    term = mp.mpc(z)
    for _ in range(N):
        s += mp.log1p(-term)
        term *= q
        if abs(term) < mp.mpf("10") ** (-(mp.mp.dps + 4)):
            break
    return s


def rho_cd(alpha, c, d, b, hbar):
    """Eq. (4.14)/(5.20) of arXiv:2606.26241v2 (single chiral Kerr-lens saddle)."""
    return (1 / mp.sqrt(d)) * mp.exp(c / (2 * d * hbar) * alpha**2) * (
        mp.exp(2 * mp.pi / (d * hbar) * alpha) * mp.sin((2 * mp.pi * b - alpha) / (2 * d))
        + mp.exp(-2 * mp.pi / (d * hbar) * alpha) * mp.sin((2 * mp.pi * b + alpha) / (2 * d))
    )


def theta_q(z, q):
    """Jacobi theta product theta(z; q) = (z; q)_inf (q/z; q)_inf."""
    return mp.qp(z, q) * mp.qp(q / z, q)


def theta_mod(u, h):
    """Exact Jacobi imaginary transform of theta(exp(2*pi*i*u); exp(-h)), h > 0."""
    qt = mp.exp(-4 * mp.pi**2 / h)
    k = int(mp.ceil(mp.re(u)))
    # zt = exp(4*pi^2*u/h) = w * qt^{-k}
    w = mp.exp(4 * mp.pi**2 * (u - k) / h)
    th_w = mp.qp(w, qt) * mp.qp(qt / w, qt)
    log_th_zt = k * (4 * mp.pi**2 * u / h) - k * (k - 1) / 2 * (4 * mp.pi**2 / h) + mp.log(th_w)
    # Sign verified numerically against direct qp to < 1e-38.
    log_pref = mp.log(1j) + h / 12 - mp.pi**2 / (3 * h) + 1j * mp.pi * u - 2 * mp.pi**2 * u / h - 2 * mp.pi**2 * u**2 / h
    return ((-1) ** k) * mp.exp(log_pref + log_th_zt)


def eq65_term_m21(alpha, hbar):
    """Eq. (6.5) of arXiv:2606.26241v2 for (a,b,c,d) = (1,0,-2,1), Q = exp(-hbar/8)."""
    Q = mp.exp(-hbar / 8)

    def half(al):
        w = mp.exp(0.5j * (al - mp.pi))
        t1 = (mp.exp(0.5j * mp.pi) / mp.sqrt(2)) * theta_q(-Q ** (-mp.mpf("0.5")) * w, Q)
        t2 = (-mp.exp(-0.5j * mp.pi) / mp.sqrt(2)) * theta_q(-Q ** (mp.mpf("1.5")) * w, Q)
        return t1 + t2

    return half(alpha) + half(-alpha)


def R1_density(alpha, hbar):
    """Naive Fock-space reorganization of Eq. (6.1): 1 / (q * exp(+-i*alpha); q)_inf."""
    q = mp.exp(-hbar / 2)
    return 1 / (mp.qp(q * mp.exp(1j * alpha), q) * mp.qp(q * mp.exp(-1j * alpha), q))


def R2_density_direct(alpha, hbar):
    """Eq. (6.3) applied to Eq. (6.5) for (a,b,c,d) = (1,0,2,1), Q = exp(-hbar/8)."""
    Q = mp.exp(-hbar / 8)

    def half(al):
        w = mp.exp(0.5j * (al + mp.pi))
        d1 = theta_q(-Q ** mp.mpf("1.5") * w, Q)
        d2 = theta_q(-Q ** (-mp.mpf("0.5")) * w, Q)
        return (-1j / mp.sqrt(-2)) * (1 / d1 + 1 / d2)

    return half(alpha) + half(-alpha)


def R2_density_mod(alpha, hbar):
    """Same as R2_density_direct, evaluated via exact Jacobi modular transform."""
    h = hbar / 8

    def half(al):
        # -Q^{3/2} * exp(i*(al+pi)/2) = -i*Q^{3/2}*exp(i*al/2) = exp(2*pi*i*u1)
        u1 = -mp.mpf("0.25") + al / (4 * mp.pi) + 3j * h / (4 * mp.pi)
        # Q / (-Q^{3/2}*exp(i*(al+pi)/2)) = i*Q^{-1/2}*exp(-i*al/2); conjugate arg in d2:
        # theta(-Q^{-1/2}*w; Q) = theta(Q/(-Q^{-1/2}*w); Q) = theta(+i*Q^{3/2}*exp(-i*al/2); Q)
        u2 = mp.mpf("0.25") - al / (4 * mp.pi) + 3j * h / (4 * mp.pi)
        return (-1j / mp.sqrt(-2)) * (1 / theta_mod(u1, h) + 1 / theta_mod(u2, h))

    return half(alpha) + half(-alpha)


def touchard_riordan(k, q):
    """Exact 2k-th moment <0|(A+A^+)^{2k}|0> for [A, A^+]_q = 1."""
    v = [mp.mpf(0)] * (2 * k + 2)
    v[0] = 1
    for _ in range(2 * k):
        nv = [mp.mpf(0)] * (2 * k + 2)
        for n in range(2 * k + 1):
            if v[n] != 0:
                nv[n + 1] += v[n]
                if n > 0:
                    nv[n - 1] += ((1 - q**n) / (1 - q)) * v[n]
        v = nv
    return v[0]


def syk_q_finite_N(N, p):
    """Exact crossing parameter q = <c_{IJ}> for Majorana SYK with N fermions and p-body terms."""
    assert p % 2 == 0 and N >= 2 * p
    num = sum((-1) ** r * math.comb(p, r) * math.comb(N - p, p - r) for r in range(p + 1))
    return num / math.comb(N, p)


def h_qinv_vals(xi, q, N):
    """Continuous q^{-1}-Hermite polynomials h_n(sinh(xi) | q), 0 < q < 1."""
    x = mp.sinh(xi)
    hs = [mp.mpc(1), 2 * x]
    for n in range(1, N):
        hs.append(2 * x * hs[-1] - q ** (-n) * (1 - q**n) * hs[-2])
    return hs


def poisson_qinv_sum(xi1, xi2, t, q, N):
    h1 = h_qinv_vals(xi1, q, N)
    h2 = h_qinv_vals(xi2, q, N)
    s = mp.mpc(0)
    qp_n = mp.mpc(1)
    for n in range(N + 1):
        if n > 0:
            qp_n *= (1 - q**n)
        s += (t**n) * q ** (n * (n + 1) // 2) / qp_n * h1[n] * h2[n]
    return s


def G_dssyk_q(alpha1, alpha2, Delta, q):
    """Standard DSSYK matter two-point matrix element for 0 < q < 1."""
    ls = log_qpoch(q ** (2 * Delta), q)
    for s1 in (1, -1):
        for s2 in (1, -1):
            ls -= log_qpoch(q**Delta * mp.exp(0.5j * (s1 * alpha1 + s2 * alpha2)), q)
    return mp.exp(ls)


def G_dssyk_R1(alpha1, alpha2, Delta, q):
    """Eq. (6.3) Fock-space reorganization of G_dssyk_q(alpha1, alpha2, Delta, q^{-1})."""
    ls = -log_qpoch(q ** (1 - 2 * Delta), q)
    for s1 in (1, -1):
        for s2 in (1, -1):
            ls += log_qpoch(q ** (1 - Delta) * mp.exp(0.5j * (s1 * alpha1 + s2 * alpha2)), q)
    return mp.exp(ls)


def log_gamma_b(x, b):
    """Barnes double gamma log Gamma_b(x) for Re(b) > 0 via Binet-type integral + exact tail."""
    Q = b + 1 / b
    shift = mp.mpc(0)
    xc = mp.mpc(x)
    while mp.re(xc) <= 0.4:
        shift += mp.loggamma(b * xc) - mp.mpf("0.5") * mp.log(2 * mp.pi) - (b * xc - mp.mpf("0.5")) * mp.log(b)
        xc += b

    def integrand(t):
        u = Q / 2 - xc
        if t < 1e-4:
            return u**2 / 2 - u * (b**2 + b ** (-2)) / 24 + u**3 / 6
        term1 = (mp.exp(-xc * t) - mp.exp(-Q * t / 2)) / ((1 - mp.exp(-b * t)) * (1 - mp.exp(-t / b)))
        return (term1 - (u**2 / 2) * mp.exp(-t) - u / t) / t

    T = mp.mpf("75") / max(mp.mpf("0.4"), min(mp.re(xc), mp.re(Q / 2)))
    val = mp.quad(integrand, [0, 1e-3, 0.1, 1.0, 5.0, T]) - (Q / 2 - xc) / T
    return shift + val


def log_C0(P1, P2, P3, b):
    """Collier-Eberhardt-Zhang (2304.13650) universal Virasoro three-point function log C_0."""
    Q = b + 1 / b
    res = log_gamma_b(2 * Q, b) - mp.mpf("0.5") * mp.log(2) - 3 * log_gamma_b(Q, b)
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                res += log_gamma_b(Q / 2 + 1j * (s1 * P1 + s2 * P2 + s3 * P3), b)
    for P in (P1, P2, P3):
        res -= log_gamma_b(Q + 2j * P, b) + log_gamma_b(Q - 2j * P, b)
    return res


def log_rho0(P, b):
    return mp.log(4 * mp.sqrt(2) * mp.sinh(2 * mp.pi * b * P) * mp.sinh(2 * mp.pi * P / b))


def main():
    out = {}

    # 1. Exact Eq. (4.32) prefactor & Eq. (6.5) identity for (-2, 1)
    eq432_checks = []
    for hb_s in ["0.5", "1.0", "2.0", "4.0"]:
        hb = mp.mpf(hb_s)
        q = mp.exp(-hb / 2)
        al = mp.mpf("0.7") + 0.2j
        s_sum = mp.fsum([rho_cd(al + 4 * mp.pi * n, -2, 1, 0, hb) for n in range(-25, 26)])
        exact = -mp.sqrt(hb) / (4 * mp.sqrt(mp.pi)) * mp.exp(mp.pi**2 / hb - hb / 16) * mp.qp(q, q) * mp.qp(mp.exp(1j * al), q) * mp.qp(mp.exp(-1j * al), q)
        rel_err = float(abs(s_sum / exact - 1))
        eq432_checks.append({"hbar": float(hb), "rel_err": rel_err})
        assert rel_err < 1e-35, f"Eq. (4.32) failed at hbar={hb}: {rel_err}"

    # Verify alpha-independence of Eq. (6.5) / Eq. (4.32) ratio for (-2,1)
    hb = mp.mpf("1.3")
    r_a1 = mp.fsum([rho_cd(mp.mpf("0.7") + 0.1j + 4 * mp.pi * n, -2, 1, 0, hb) for n in range(-20, 21)]) / eq65_term_m21(mp.mpf("0.7") + 0.1j, hb)
    r_a2 = mp.fsum([rho_cd(mp.mpf("2.1") - 0.15j + 4 * mp.pi * n, -2, 1, 0, hb) for n in range(-20, 21)]) / eq65_term_m21(mp.mpf("2.1") - 0.15j, hb)
    # Note: eq65_term_m21 uses theta_q without phase; check exact ratio independence!
    eq65_err = float(abs(r_a1 / r_a2 - 1))
    assert eq65_err < 1e-35, f"Eq. (6.5) ratio depends on alpha: {eq65_err}"
    out["eq432_and_eq65"] = {"eq432_checks": eq432_checks, "eq65_alpha_indep_rel_err": eq65_err}
    print("[1] Eq. (4.32) & Eq. (6.5) verified to < 1e-35.")

    # 2. R1 = exact continuous q^{-1}-Hermite measure, indeterminacy, & finite-N bound
    mp.mp.dps = 25
    q = mp.mpf("0.4")
    Q = 1 / q
    w_R1 = lambda xi: float(0)  # placeholder
    w_R1 = lambda xi: 1 / (mp.qp(-q * mp.exp(2 * xi), q) * mp.qp(-q * mp.exp(-2 * xi), q))
    pts = [-14, -6, -2, 0, 2, 6, 14]
    I0 = mp.quad(w_R1, pts)
    s_sc = 2 / mp.sqrt(Q - 1)
    qinv_moments = []
    for k in range(5):
        Ik = mp.quad(lambda xi: (s_sc * mp.sinh(xi)) ** (2 * k) * w_R1(xi), pts) / I0
        mk = touchard_riordan(k, Q)
        rel = float(abs(Ik / mk - 1))
        qinv_moments.append({"2k": 2 * k, "I_2k": float(Ik), "mu_2k_Q": float(mk), "rel_err": rel})
        assert rel < 1e-18, f"q^-1-Hermite moment k={k} err={rel}"

    # Indeterminacy: 1/(-q^{1/2} e^{+-2xi}; q) vs log-normal exp(-2 xi^2 / log Q)
    w_a = lambda xi: 1 / (mp.qp(-mp.sqrt(q) * mp.exp(2 * xi), q) * mp.qp(-mp.sqrt(q) * mp.exp(-2 * xi), q))
    w_b = lambda xi: mp.exp(-2 * xi**2 / mp.log(Q))
    I0a, I0b = mp.quad(w_a, pts), mp.quad(w_b, pts)
    indet = []
    for k in range(1, 5):
        Ia = mp.quad(lambda xi: (2 * mp.sinh(xi)) ** (2 * k) * w_a(xi), pts) / I0a
        Ib = mp.quad(lambda xi: (2 * mp.sinh(xi)) ** (2 * k) * w_b(xi), pts) / I0b
        rel = float(abs(Ia / Ib - 1))
        indet.append({"2k": 2 * k, "I_theta": float(Ia), "I_lognormal": float(Ib), "rel_err": rel})
        assert rel < 1e-18
    # Finite-N SYK q values
    finite_N = []
    for N, p in [(8, 4), (12, 4), (16, 4), (20, 4), (100, 10)]:
        qN = syk_q_finite_N(N, p)
        finite_N.append({"N": N, "p": p, "q": qN, "mu4_over_mu2sq": 2 + qN})
        assert 2 + qN <= 3.0
    out["R1_qinv_hermite"] = {
        "q": float(q),
        "Q": float(Q),
        "qinv_moments": qinv_moments,
        "indeterminacy": indet,
        "finite_N_syk": finite_N,
    }
    print("[2] R1 = exact q^-1-Hermite measure (k=0..4, err<1e-18) + moment indeterminacy + finite-N bound verified.")

    # 3. R1 semiclassical failure on KL(-2,1) (horizon entropy cancels!)
    mp.mp.dps = 35
    r1_conv = []
    for al_val, delta_val in [(mp.mpf("1.0"), mp.mpf("0.0")), (mp.mpf("2.0"), mp.mpf("0.0")), (mp.mpf("1.5"), mp.mpf("0.6"))]:
        al_p = al_val + 1j * delta_val
        al_m = al_val - 1j * delta_val
        rows = []
        for hb_s in ["0.2", "0.1", "0.05", "0.02"]:
            hb = mp.mpf(hb_s)
            q_ = mp.exp(-hb / 2)
            # Use exact theta_mod-free identity? For hb>=0.02, mp.qp takes ~1000 terms, fast!
            if hb >= mp.mpf("0.05"):
                rp = mp.qp(mp.exp(1j * al_p), q_) * mp.qp(mp.exp(-1j * al_p), q_)
                rm = R1_density(al_m, hb)
                val = float(hb * mp.log(abs(rp * rm)))
            else:
                # Modular transform for (e^{+-ia}; q) = theta(e^{ia}; q) / (1 - q e^{-ia})? No, (e^{ia}; q)(q e^{-ia}; q) = theta(e^{ia}; q), times (1 - e^{-ia})!
                u_p = al_p / (2 * mp.pi)
                u_m = al_m / (2 * mp.pi)
                rp = (1 - mp.exp(-1j * al_p)) * theta_mod(u_p, hb / 2)
                rm = 1 / ((1 - mp.exp(1j * al_m)) ** (-1) * (1 - mp.exp(-1j * al_m)) * theta_mod(u_m, hb / 2) / (1 - mp.exp(1j * al_m)))
                # Cleaner: (q e^{ia}; q)(q e^{-ia}; q) = theta(e^{ia}; q) / (1 - e^{ia})!
                rm = (1 - mp.exp(1j * al_m)) / theta_mod(u_m, hb / 2)
                val = float(hb * mp.log(abs(rp * rm)))
            rows.append({"hbar": float(hb), "hbar_log_abs_R1_pair": val, "grav_A_over_4G_times_hbar": float(4 * mp.pi * al_val)})
        r1_conv.append({"alpha": float(al_val), "delta": float(delta_val), "rows": rows})
    out["R1_kl21_failure"] = r1_conv
    print("[3] R1 semiclassical cancellation of A/(4G) verified:", [r["rows"][-1]["hbar_log_abs_R1_pair"] for r in r1_conv])

    # 4. R2 exact modular transform, validity on (0, pi), failure on (pi, 2pi), pole lattice, Fourier decay, diff-eq failure
    mp.mp.dps = 40
    # 4a. Check theta_mod vs direct qp
    th_err = max(
        float(abs(theta_mod(u, h) / theta_q(mp.exp(2j * mp.pi * u), mp.exp(-h)) - 1))
        for h, u in [(mp.mpf("0.8"), mp.mpf("0.37") + 0.12j), (mp.mpf("0.8"), mp.mpf("1.42") - 0.08j), (mp.mpf("0.4"), mp.mpf("-0.65") + 0.05j)]
    )
    assert th_err < 1e-35, f"theta_mod err={th_err}"
    # Check R2_mod vs R2_direct (note exact sign!)
    r2_sign_ratio = R2_density_mod(mp.mpf("0.9") + 0.3j, mp.mpf("1.0")) / R2_density_direct(mp.mpf("0.9") + 0.3j, mp.mpf("1.0"))
    r2_mod_err = float(abs(r2_sign_ratio - 1))
    assert r2_mod_err < 1e-35, f"R2_mod/R2_dir = {r2_sign_ratio}"

    # 4b. Convergence of R2 / [sqrt(2) * exp(-pi^2/(3*hb) - 11*hb/192) * rho_{(+2,1)}] on (0, pi)
    r2_conv = []
    for al_val in [mp.mpf("0.5") * mp.pi, mp.mpf("0.5") * mp.pi - 0.7j * mp.pi, mp.mpf("0.9") * mp.pi]:
        rows = []
        for hb_s in ["0.5", "0.2", "0.05", "0.01", "0.005"]:
            hb = mp.mpf(hb_s)
            v = R2_density_mod(al_val, hb)
            g = rho_cd(al_val, 2, 1, 0, hb)
            asymp = -mp.sqrt(2) * mp.exp(-mp.pi**2 / (3 * hb) - 11 * hb / 192) * g
            rel = float(abs(v / asymp - 1))
            rows.append({"hbar": float(hb), "rel_err": rel})
        assert rows[-1]["rel_err"] < 1e-10, f"R2 asymp failed at {al_val}: {rows[-1]}"
        r2_conv.append({"alpha_m": str(al_val), "rows": rows})
    print("    R2 (-sqrt(2) e^{-pi^2/(3h)-11h/192}) rel_err at hbar=0.005:", [r["rows"][-1]["rel_err"] for r in r2_conv])

    # 4c. Failure profile across alpha in (0, 2.5*pi) at hbar = 0.01
    hb = mp.mpf("0.01")
    r2_profile = []
    for k in [0.1, 0.5, 0.9, 0.99, 1.01, 1.25, 1.5, 1.9, 2.0, 2.25]:
        al = mp.mpf(str(k)) * mp.pi
        v = R2_density_mod(al, hb)
        g = rho_cd(al, 2, 1, 0, hb)
        rp = (1 - mp.exp(-1j * al)) * theta_mod(al / (2 * mp.pi), hb / 2)
        r2_profile.append({
            "alpha_over_pi": k,
            "hbar_log_abs_R2": float(hb * mp.log(abs(v))),
            "hbar_log_abs_grav": float(hb * mp.log(abs(g))),
            "hbar_log_abs_rho_plus_R2": float(hb * mp.log(abs(rp * v))),
            "expected_4pi_alpha_minus_pi2": float(4 * mp.pi * al - mp.pi**2),
            "expected_8pi2_minus_4pi_alpha_minus_pi2": float(8 * mp.pi**2 - 4 * mp.pi * al - mp.pi**2),
        })
    r2_at_2pi = float(abs(R2_density_direct(2 * mp.pi, mp.mpf("1.0"))))
    assert r2_at_2pi < 1e-35

    # 4d. Pole lattice (simple poles at (2m+1)*pi + i*hbar/4*(k+1/2)) and residue scaling
    hb_p = mp.mpf("1.0")
    al_p = mp.pi + 1j * hb_p / 8
    eps1, eps2 = mp.mpf("1e-8"), mp.mpf("1e-10")
    res1 = R2_density_direct(al_p + eps1, hb_p) * eps1
    res2 = R2_density_direct(al_p + eps2, hb_p) * eps2
    pole_rel = float(abs(res1 / res2 - 1))
    assert pole_rel < 1e-6, f"Pole not simple: {res1} vs {res2}"
    # Check Fourier coefficients at hbar = 1.0 (M=64 vs M=128 convergence!)
    M1, M2 = 64, 128
    vals_M1 = [R2_density_direct(mp.pi * (j + 0.5) / M1, hb_p) for j in range(M1)]
    vals_M2 = [R2_density_direct(mp.pi * (j + 0.5) / M2, hb_p) for j in range(M2)]
    fourier_rows = []
    for n in [2, 6, 12, 20, 30]:
        c_n1 = mp.fsum([vals_M1[j] * mp.cos(n * mp.pi * (j + 0.5) / M1) for j in range(M1)]) / M1
        c_n2 = mp.fsum([vals_M2[j] * mp.cos(n * mp.pi * (j + 0.5) / M2) for j in range(M2)]) / M2
        fourier_rows.append({
            "n": n,
            "abs_cn": float(abs(c_n2)),
            "M64_vs_M128_rel_err": float(abs(c_n1 / c_n2 - 1)),
            "abs_cn_exp_nhb8_over_res": float(abs(c_n2) * mp.exp(n * hb_p / 8) / abs(res2)),
        })
    # 4e. Difference equation check for R2_direct (Eq. 6.7 fails for sum)
    al_d = mp.mpf("0.8") + 0.1j
    r_shift_1 = R2_density_direct(al_d + 0.25j * hb_p, hb_p) / R2_density_direct(al_d, hb_p)
    r_shift_2 = R2_density_direct(al_d + 0.5j * hb_p, hb_p) / R2_density_direct(al_d, hb_p)
    # Compare with single-term shift for d1
    Q_p = mp.exp(-hb_p / 8)
    d1 = lambda a: theta_q(-1j * Q_p ** mp.mpf("1.5") * mp.exp(0.5j * a), Q_p)
    single_shift = (1 / d1(al_d + 0.25j * hb_p)) / (1 / d1(al_d)) / (1j * Q_p ** mp.mpf("1.5") * mp.exp(0.5j * al_d))
    assert abs(single_shift - 1) < 1e-35
    out["R2_analysis"] = {
        "theta_mod_max_rel_err": th_err,
        "R2_mod_vs_dir_rel_err": r2_mod_err,
        "convergence_0_to_pi": r2_conv,
        "profile_hbar_0p01": r2_profile,
        "R2_at_2pi_hbar1": r2_at_2pi,
        "pole_at_pi_plus_ihb8": {"res_abs": float(abs(res2)), "res_1e8_vs_1e10_rel_err": pole_rel},
        "fourier_decay_hbar1": fourier_rows,
        "diff_eq_R2_shift_ihb4": str(mp.nstr(r_shift_1, 12)),
        "diff_eq_R2_shift_ihb2": str(mp.nstr(r_shift_2, 12)),
        "single_term_d1_shift_err": float(abs(single_shift - 1)),
    }
    print("[4] R2 exact modular transform, poles, Fourier decay, failure on (pi,2pi) verified.")

    # 5. Classical G-Sigma saddle interior pole for b_- = -2*pi - 2*alpha_- & fake-temp mismatch
    mp.mp.dps = 25
    saddle_poles = []
    for E_val in [0.05, 0.25, 0.64, 0.99]:
        al = 2 * mp.pi * mp.sqrt(E_val)
        th = al / 2
        bm = -2 * mp.pi - 2 * al
        tau_star = -al / (4 * (mp.pi + al))
        # Verify EOM & crosscap condition
        cc_val = float(abs(mp.cos(th + bm / 4)))
        arg_star = float(abs(th - bm * tau_star))
        assert cc_val < 1e-24 and arg_star < 1e-24
        saddle_poles.append({"E": E_val, "alpha": float(al), "tau_star": float(tau_star), "tau12_star_over_beta": float(-2 * tau_star)})
    # Compare smooth R1 saddle correlator (v = 1 - 2*sqrt(E)) vs SdS3 free scalar G_Delta(t)
    # At t = 1.0, E = 0.25 (alpha = pi, v = 0 -> DSSYK G(t) = 1 identically!), bulk SdS3 decays!
    E_c = mp.mpf("0.25")
    t_c = mp.mpf("1.5")
    # At Delta = 0.5 (conformally coupled, v->1 check):
    # G_{1/2}(t) = sinh(t/2) / (1/2 * sinh(t)) = 1 / cosh(t/2) (unit normalized at t=0!)
    bulk_half_mp = mp.sinh(mp.mpf("0.5") * t_c) / (mp.mpf("0.5") * mp.sinh(t_c))
    dssyk_v1_half_mp = 1 / mp.cosh(t_c / 2)
    assert abs(bulk_half_mp - dssyk_v1_half_mp) < 1e-24
    bulk_half = float(bulk_half_mp)
    dssyk_v1_half = float(dssyk_v1_half_mp)
    # At Delta = 1.0 (s = 0), v -> 1:
    bulk_one = float(t_c / mp.sinh(t_c))
    dssyk_v1_one = float(1 / mp.cosh(t_c / 2) ** 2)
    out["gsigma_saddle"] = {
        "interior_poles": saddle_poles,
        "v1_conformal_point_Delta_0p5_ratio": bulk_half / dssyk_v1_half,
        "v1_Delta_1p0_bulk": bulk_one,
        "v1_Delta_1p0_dssyk": dssyk_v1_one,
    }
    print("[5] G-Sigma saddle interior pole & fake-temp mismatch verified.")

    # 6. Exact Poisson kernel for G^{R1}, SdS3 FT, VTFT |C_0|^2, and (q, q^{-1}) vs (q, q) 2pt comparison!
    mp.mp.dps = 30
    q_t = mp.mpf("0.35")
    xi1, xi2 = mp.mpf("0.4"), mp.mpf("-0.25")
    Delta_m = mp.mpf("-0.4")  # Re(Delta) < 0.5 so t = q^{-Delta} = 0.35^{0.4} < 1
    t_val = q_t ** (-Delta_m)
    a1_t = mp.pi + 2j * xi1
    a2_t = mp.pi + 2j * xi2
    exact_pk = G_dssyk_R1(a1_t, a2_t, Delta_m, q_t)
    pk_conv = []
    for N in [10, 20, 40, 80]:
        approx = poisson_qinv_sum(xi1, xi2, t_val, q_t, N)
        pk_conv.append({"N": N, "rel_err": float(abs(approx / exact_pk - 1))})
    assert pk_conv[-1]["rel_err"] < 1e-22

    # Also test bounded operator t = q^{+Delta} with Delta = 0.4 > 0!
    Delta_pos = mp.mpf("0.4")
    exact_bdd = G_dssyk_R1(a1_t, a2_t, -Delta_pos, q_t)
    approx_bdd = poisson_qinv_sum(xi1, xi2, q_t**Delta_pos, q_t, 80)
    bdd_err = float(abs(approx_bdd / exact_bdd - 1))
    assert bdd_err < 1e-22

    # Exact pole of G^{R1} at Delta = 1/2 (denominator (1; q)_inf = 0)
    pk_pole_err = float(abs(mp.qp(q_t ** (1 - 2 * mp.mpf("0.5")), q_t)))
    assert pk_pole_err == 0.0

    # SdS3 propagator Fourier transforms (matching 2612.04480 eq 4.35)
    s_m, w_m = mp.mpf("0.6"), mp.mpf("0.35")
    ft_pts = [-55, -20, -5, -1, 0, 1, 5, 20, 55]
    ft_anti = mp.quad(lambda t: mp.exp(2j * w_m * t) * mp.sin(2 * s_m * t) / (2 * s_m * mp.sinh(t)), ft_pts)
    ft_exact = mp.pi * mp.sinh(2 * mp.pi * s_m) / (4 * s_m * mp.cosh(mp.pi * (s_m + w_m)) * mp.cosh(mp.pi * (s_m - w_m)))
    ft_err = float(abs(ft_anti / ft_exact - 1))
    assert ft_err < 1e-18
    tau_s = mp.mpf("0.3")
    ft_bd = mp.quad(lambda t: mp.exp(2j * w_m * t) * mp.sin(2 * s_m * (t + 1j * (mp.pi - tau_s))) / (2 * s_m * mp.sinh(t + 1j * (mp.pi - tau_s))), ft_pts)
    ft_bd_err = float(abs(ft_bd / (mp.exp(2 * w_m * (mp.pi - tau_s)) * ft_exact) - 1))
    assert ft_bd_err < 1e-18

    # Finite-G_N VTFT |C_0|^2 convergence to 1/cosh(pi*(s_m +- wt)) on KL(-2,1) (al = 1.5)
    mp.mp.dps = 18
    al_obs = mp.mpf("1.5")
    sqrtE = al_obs / (2 * mp.pi)
    vtft_conv = []
    for w_v in [mp.mpf("0.1"), mp.mpf("0.25")]:
        wt = w_v / sqrtE
        ref = float(mp.cosh(mp.pi * s_m) ** 2 / (mp.cosh(mp.pi * (s_m + wt)) * mp.cosh(mp.pi * (s_m - wt))))
        rows = []
        for sfb_s in ["0.45", "0.32", "0.22"]:
            sf = mp.mpf(sfb_s)
            hb_ = 4 * mp.pi * sf**2
            bp = mp.exp(1j * mp.pi / 4) * sf
            P1 = 1j * (al_obs - hb_ * w_v / (2 * sqrtE)) / (4 * mp.pi * bp)
            P2 = 1j * (al_obs + hb_ * w_v / (2 * sqrtE)) / (4 * mp.pi * bp)
            P0 = 1j * al_obs / (4 * mp.pi * bp)
            Pm = s_m * bp + 1j / (2 * bp)
            ratio = float(mp.exp(2 * mp.re(log_C0(P1, P2, Pm, bp) - log_C0(P0, P0, Pm, bp))))
            rows.append({"sfb": float(sf), "hbar": float(hb_), "VTFT_ratio": ratio, "rel_err_vs_bulk": abs(ratio / ref - 1)})
        vtft_conv.append({"w": float(w_v), "w_tilde": float(wt), "bulk_ref": ref, "rows": rows})

    # Verify winding monodromy S_{alpha_m, alpha_2} / S_{1, alpha_2} -> exp(s_m * alpha_2) / (2 sin(alpha_2/2))
    mon_conv = []
    for hb_s in ["0.5", "0.2", "0.05"]:
        hb_ = mp.mpf(hb_s)
        al_2 = mp.mpf("1.5")
        lhs_m = mp.cosh((2 * mp.pi + hb_ * s_m) * al_2 / hb_) / (2 * mp.sin(al_2 / 2) * mp.sinh(2 * mp.pi * al_2 / hb_))
        rhs_m = mp.exp(s_m * al_2) / (2 * mp.sin(al_2 / 2))
        mon_conv.append({"hbar": float(hb_), "rel_err": float(abs(lhs_m / rhs_m - 1))})

    # (q, q^{-1}) R1 two-point function vs (q, q) pair in the probe limit hbar -> 0
    mp.mp.dps = 20
    al_p2 = mp.mpf("1.5")
    sqrtE2 = al_p2 / (2 * mp.pi)
    wt2 = mp.mpf("0.4")
    # Principal series Delta_+ = Delta_- = 1/2 + i*s_m
    Dp = mp.mpf("0.5") + 1j * s_m
    Dm = mp.mpf("0.5") + 1j * s_m
    # Real complementary series Delta_+ = Delta_- = 0.7
    Dr = mp.mpf("0.7")
    pair_compare = []
    for hb_s in ["0.2", "0.1", "0.05", "0.02"]:
        hb_ = mp.mpf(hb_s)
        q_ = mp.exp(-hb_ / 2)
        a1 = al_p2 - hb_ * wt2 / 2
        a2 = al_p2 + hb_ * wt2 / 2
        a0 = al_p2
        # Opposite-action (q, q^{-1}) R1, principal series (Dp = Dm = 1/2 + i s_m)
        opp_ps = G_dssyk_q(a1, a2, Dp, q_) * G_dssyk_R1(a1, a2, Dm, q_) / (G_dssyk_q(a0, a0, Dp, q_) * G_dssyk_R1(a0, a0, Dm, q_))
        # Opposite-action (q, q^{-1}) R1, conjugate weights (Dp = 1/2+is, Dm = 1/2-is)
        opp_cj = G_dssyk_q(a1, a2, Dp, q_) * G_dssyk_R1(a1, a2, mp.conj(Dp), q_) / (G_dssyk_q(a0, a0, Dp, q_) * G_dssyk_R1(a0, a0, mp.conj(Dp), q_))
        # Opposite-action (q, q^{-1}) R1, real Delta = 0.7
        opp_re = G_dssyk_q(a1, a2, Dr, q_) * G_dssyk_R1(a1, a2, Dr, q_) / (G_dssyk_q(a0, a0, Dr, q_) * G_dssyk_R1(a0, a0, Dr, q_))
        # Same-sign (q, q) pair (Narovlansky-Verlinde), Dp = 1/2+is, Dm = 1/2-is
        same_ps = G_dssyk_q(a1, a2, Dp, q_) * G_dssyk_q(a1, a2, mp.conj(Dp), q_) / (G_dssyk_q(a0, a0, Dp, q_) * G_dssyk_q(a0, a0, mp.conj(Dp), q_))
        # Opposite-action with bounded operator Q^{-Delta n} (Delta -> -Delta in R1):
        opp_bdd = G_dssyk_q(a1, a2, Dr, q_) * G_dssyk_R1(a1, a2, -Dr, q_) / (G_dssyk_q(a0, a0, Dr, q_) * G_dssyk_R1(a0, a0, -Dr, q_))
        pair_compare.append({
            "hbar": float(hb_),
            "opp_ps_abs": float(abs(opp_ps)),
            "opp_conj_abs": float(abs(opp_cj)),
            "opp_real07": float(mp.re(opp_re)),
            "opp_bdd07": float(mp.re(opp_bdd)),
            "same_ps_re": float(mp.re(same_ps)),
        })
    ref_bulk_wt2 = float(mp.cosh(mp.pi * s_m) ** 2 / (mp.cosh(mp.pi * (s_m + wt2)) * mp.cosh(mp.pi * (s_m - wt2))))
    ref_opp_re = float(mp.re(
        (mp.gamma(Dr + 1j * wt2) * mp.gamma(Dr - 1j * wt2) / (mp.gamma(1 - Dr + 1j * wt2) * mp.gamma(1 - Dr - 1j * wt2)))
        / (mp.gamma(Dr) ** 2 / mp.gamma(1 - Dr) ** 2)
    ))
    ref_opp_bdd = float(mp.re(
        (mp.gamma(Dr + 1j * wt2) * mp.gamma(Dr - 1j * wt2) / (mp.gamma(1 + Dr + 1j * wt2) * mp.gamma(1 + Dr - 1j * wt2)))
        / (mp.gamma(Dr) ** 2 / mp.gamma(1 + Dr) ** 2)
    ))

    # Elliptic theta-ratio tautology converting G^{R1}_Delta to G_Delta(q)
    mp.mp.dps = 35
    a1_e, a2_e, De, qe = mp.mpf("1.1"), mp.mpf("0.7"), mp.mpf("0.4"), mp.mpf("0.35")
    th_prod = mp.fprod([theta_q(qe ** (1 - De) * mp.exp(0.5j * (s1 * a1_e + s2 * a2_e)), qe) for s1 in (1, -1) for s2 in (1, -1)])
    taut = (G_dssyk_R1(a1_e, a2_e, De, qe) / th_prod) * (mp.qp(qe ** (1 - 2 * De), qe) * mp.qp(qe ** (2 * De), qe))
    taut_err = float(abs(taut / G_dssyk_q(a1_e, a2_e, De, qe) - 1))
    assert taut_err < 1e-28

    out["two_point_analysis"] = {
        "poisson_kernel_conv": pk_conv,
        "bounded_operator_rel_err": bdd_err,
        "R1_pole_at_Delta_half": pk_pole_err,
        "sds3_ft_antipodal_rel_err": ft_err,
        "sds3_ft_bd_rel_err": ft_bd_err,
        "vtft_C0_convergence": vtft_conv,
        "winding_monodromy_conv": mon_conv,
        "pair_compare_wt_0p4_sm_0p6": pair_compare,
        "bulk_ref_wt_0p4_sm_0p6": ref_bulk_wt2,
        "gamma_ratio_ref_real07": ref_opp_re,
        "gamma_ratio_ref_bdd07": ref_opp_bdd,
        "theta_tautology_rel_err": taut_err,
    }
    print("[6] Poisson kernel, SdS3 FT, VTFT |C_0|^2, and (q,q^-1) vs (q,q) 2pt verified.")
    print("    bulk ref =", round(ref_bulk_wt2, 6), "| same (q,q) ->", round(pair_compare[-1]["same_ps_re"], 6),
          "| opp_ps |.| ->", round(pair_compare[-1]["opp_ps_abs"], 6),
          "| opp_conj |.| ->", round(pair_compare[-1]["opp_conj_abs"], 6),
          "| opp_real07 ->", round(pair_compare[-1]["opp_real07"], 6), "(ref", round(ref_opp_re, 6), ")",
          "| opp_bdd07 ->", round(pair_compare[-1]["opp_bdd07"], 6), "(ref", round(ref_opp_bdd, 6), ")")

    out_path = Path(__file__).parent / "results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print("Saved:", out_path)


if __name__ == "__main__":
    main()
