#!/usr/bin/env python3
"""Numerical checks for the partial R1/R2 comparison in PC-007987.
Use --review for the moment, continuation, image parity and two-mode checks.

Runs on 1 CPU thread:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_kl21.py
"""

import argparse
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
import mpmath as mp


# Product definitions and chiral periodization


def rho_cd(alpha, c, d, b, hbar):
    """Eqs. (4.2) and (5.29) of arXiv:2606.26241v2 (single chiral Kerr-lens saddle)."""
    return (
        (1 / mp.sqrt(d))
        * mp.exp(c / (2 * d * hbar) * alpha**2)
        * (
            mp.exp(2 * mp.pi / (d * hbar) * alpha) * mp.sin((2 * mp.pi * b - alpha) / (2 * d))
            + mp.exp(-2 * mp.pi / (d * hbar) * alpha) * mp.sin((2 * mp.pi * b + alpha) / (2 * d))
        )
    )


def qpoch(z, q):
    """Fast (z;q)_infty for 0 < q < 1, including q close to one.

    Keep the finite prefix until |z*q^n| <= 1/4. For w=z*q^n, truncate
    log(w;q)_infty = -sum_{m>=1} w^m/(m*(1-q^m)). After m=M the
    omitted tail is bounded by |w|^(M+1)/((M+1)*(1-q)*(1-|w|)).
    """
    assert 0 < q < 1
    tol = mp.eps / 100
    with mp.extradps(10):
        prefix = mp.mpf(1)
        while abs(z) > mp.mpf("0.25"):
            prefix *= 1 - z
            z *= q
        total = 0
        zm, qm, m = z, q, 1
        threshold = tol * (1 - q) * (1 - abs(z))
        while abs(zm) > threshold * m:
            total += zm / (m * (1 - qm))
            zm *= z
            qm *= q
            m += 1
        value = prefix * mp.exp(-total)
    return +value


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
    # Check this sign against a direct product in check_R2_density().
    log_pref = (
        mp.log(1j)
        + h / 12
        - mp.pi**2 / (3 * h)
        + 1j * mp.pi * u
        - 2 * mp.pi**2 * u / h
        - 2 * mp.pi**2 * u**2 / h
    )
    return ((-1) ** k) * mp.exp(log_pref + log_th_zt)


def chiral_jacobi(alpha, hbar):
    """Eq. (6.6) of arXiv:2606.26241v2 for (a,b,c,d) = (1,0,-2,1), r = exp(-hbar/8)."""
    r = mp.exp(-hbar / 8)

    def half(al):
        w = mp.exp(0.5j * (al - mp.pi))
        t1 = (mp.exp(0.5j * mp.pi) / mp.sqrt(2)) * theta_q(-(r ** (-mp.mpf("0.5"))) * w, r)
        t2 = (-mp.exp(-0.5j * mp.pi) / mp.sqrt(2)) * theta_q(-(r ** (mp.mpf("1.5"))) * w, r)
        return t1 + t2

    return half(alpha) + half(-alpha)


@mp.workdps(40)
def check_chiral_periodization():
    """Section 1, with equation numbers from the BTV v2 PDF."""
    period_checks = []
    for hb_s in ("0.5", "1.0", "2.0", "4.0"):
        hb = mp.mpf(hb_s)
        q = mp.exp(-hb / 2)
        al = mp.mpc("0.7", "0.2")
        image_sum = mp.fsum(rho_cd(al + 4 * mp.pi * n, -2, 1, 0, hb) for n in range(-25, 26))
        prefactor = -mp.sqrt(hb) / (4 * mp.sqrt(mp.pi)) * mp.exp(mp.pi**2 / hb - hb / 16)
        product = mp.qp(q, q) * mp.qp(mp.exp(1j * al), q) * mp.qp(mp.exp(-1j * al), q)
        rel_err = abs(image_sum / (prefactor * product) - 1)
        assert rel_err < mp.mpf("1e-35"), (hb, rel_err)
        period_checks.append({"hbar": float(hb), "rel_err": float(rel_err)})

    # Compare the ratio of (4.32) to (6.6) at two complex arguments.
    hb = mp.mpf("1.3")

    def ratio(z):
        images = mp.fsum(rho_cd(z + 4 * mp.pi * n, -2, 1, 0, hb) for n in range(-20, 21))
        return images / chiral_jacobi(z, hb)

    eq66_err = abs(ratio(mp.mpc("0.7", "0.1")) / ratio(mp.mpc("2.1", "-0.15")) - 1)
    assert eq66_err < mp.mpf("1e-35")
    return {"periodization_checks": period_checks, "eq66_alpha_indep_rel_err": float(eq66_err)}


# Microscopic checks and oscillator measures


def syk_q_finite_N(N, p):
    """Exact crossing parameter q = <c_{IJ}> for Majorana SYK with N fermions and p-body terms."""
    assert p % 2 == 0 and N >= 2 * p
    num = sum((-1) ** r * math.comb(p, r) * math.comb(N - p, p - r) for r in range(p + 1))
    return num / math.comb(N, p)


def check_hopping_example():
    """Full two-mode Fock space, ordered |00>, |01>, |10>, |11>.

    J is a circular Gaussian with E|J|^2 = 1, so u = |J|^2 has density exp(-u).
    The phase drops from H^2. Integrate the radial moments by E[u^k] = k!.
    """
    with mp.workdps(35):
        hop = mp.zeros(4)
        hop[2, 1] = 1  # c_1^dagger c_2
        P = hop * hop.H + hop.H * hop
        assert hop * hop == mp.zeros(4) and hop.H * hop != mp.eye(4)
        assert P == mp.diag([0, 1, 1, 0]) and P * P == P
        J = mp.mpc(3, 4)
        H = J * hop + mp.conj(J) * hop.H
        assert H * H == abs(J) ** 2 * P

        def tau(matrix):
            return sum(matrix[i, i] for i in range(4)) / 4

        mu2 = tau(P) * math.factorial(1)
        mu4 = tau(P * P) * math.factorial(2)
        ratio = mu4 / mu2**2
        assert mu2 == mp.mpf("0.5") and mu4 == 1 and ratio == 4
        return {
            "dim": 4,
            "O_squared_zero": True,
            "O_unitary": False,
            "E_abs_J_squared": 1,
            "E_abs_J_fourth": 2,
            "mu2": float(mu2),
            "mu4": float(mu4),
            "mu4_over_mu2sq": float(ratio),
        }


def oscillator_moment(k, Q):
    """Vacuum moment of T = A + A^dagger, by exact rational path weights.

    In the unnormalized basis, T|n> = |n+1> + [n]_Q |n-1>.
    """
    assert isinstance(Q, Fraction) and Q > 1
    v = [Fraction(1)]
    for _ in range(2 * k):
        nv = [Fraction(0)] * (len(v) + 1)
        for n, weight in enumerate(v):
            nv[n + 1] += weight
            if n:
                nv[n - 1] += (Q**n - 1) / (Q - 1) * weight
        v = nv
    return v[0]


def as_mp(x):
    return mp.mpf(x.numerator) / x.denominator


def weight_R1(xi, q):
    return 1 / (mp.qp(-q * mp.exp(2 * xi), q) * mp.qp(-q * mp.exp(-2 * xi), q))


def weight_G(xi, L):
    """Unnormalized cosh-Gaussian density with respect to dxi. L = log(Q)."""
    return mp.cosh(xi) * mp.exp(-2 * xi**2 / L)


def quadrature_moments(q, order, cutoff, kmax=4, controls=False):
    """Direct Gauss-Legendre integration on unit panels, exploiting evenness.

    Compute every moment in X = 2*sinh(xi) with one evaluation per weight/node.
    The two superseded measures appear only as negative controls.
    """
    L = -mp.log(q)
    nodes, weights = mp.gauss_quadrature(order, "legendre")
    names = ["R1", "cosh_gaussian"]
    if controls:
        names += ["old_a", "old_b"]
    sums = {name: [mp.mpf(0)] * (1 + (kmax if i < 2 else 1)) for i, name in enumerate(names)}
    for panel in range(cutoff):
        for node, weight in zip(nodes, weights):
            xi = panel + (node + 1) / 2
            # Factor 2 from evenness cancels the change of interval dx = du/2.
            x2 = (2 * mp.sinh(xi)) ** 2
            values = [weight_R1(xi, q), weight_G(xi, L)]
            if controls:
                values.extend([1 / theta_q(-mp.sqrt(q) * mp.exp(2 * xi), q), mp.exp(-2 * xi**2 / L)])
            for name, value in zip(names, values):
                term = weight * value
                for k in range(len(sums[name])):
                    sums[name][k] += term
                    term *= x2
    masses = {name: arr[0] for name, arr in sums.items()}
    normalized = {name: [mk / arr[0] for mk in arr] for name, arr in sums.items()}
    return masses, normalized


def check_moments():
    """The two oscillator measures must each agree with the vacuum recurrence."""
    with mp.workdps(50):
        Q_exact = Fraction(5, 2)
        Q = as_mp(Q_exact)
        q = 1 / Q
        L = mp.log(Q)
        # Change the number of nodes and the integration range separately.
        _, coarse = quadrature_moments(q, 24, 8)
        _, fine = quadrature_moments(q, 48, 8)
        masses, main = quadrature_moments(q, 48, 12, controls=True)
        names = ["R1", "cosh_gaussian"]
        indeterminacy, qinv_moments = [], []
        for k in range(5):
            mT = oscillator_moment(k, Q_exact)
            mX = (Q_exact - 1) ** k * mT
            # Independent finite expansion of the exponential moments in Sec. 3.1.
            closed = sum(
                (-1) ** (k - j) * math.comb(2 * k, k - j) * Q_exact ** (j * (j + 1) // 2)
                for j in range(-k, k + 1)
            )
            assert closed == mX
            raw = {name: main[name][k] for name in names}
            scaled = {name: raw[name] / (Q - 1) ** k for name in names}
            err_X = {name: abs(raw[name] / as_mp(mX) - 1) for name in names}
            err_T = {name: abs(scaled[name] / as_mp(mT) - 1) for name in names}
            assert max(*err_X.values(), *err_T.values()) < mp.mpf("1e-30")
            indeterminacy.append(
                {
                    "2k": 2 * k,
                    "X_2k_R1": float(raw["R1"]),
                    "X_2k_cosh_gaussian": float(raw["cosh_gaussian"]),
                    "X_2k_oscillator": float(mX),
                    "X_2k_exact_fraction": str(mX),
                    "rel_err_R1": float(err_X["R1"]),
                    "rel_err_cosh_gaussian": float(err_X["cosh_gaussian"]),
                }
            )
            qinv_moments.append(
                {
                    "2k": 2 * k,
                    "I_2k": float(scaled["R1"]),
                    "I_2k_cosh_gaussian": float(scaled["cosh_gaussian"]),
                    "mu_2k_Q": float(mT),
                    "mu_2k_exact_fraction": str(mT),
                    "rel_err": float(err_T["R1"]),
                    "rel_err_cosh_gaussian": float(err_T["cosh_gaussian"]),
                }
            )

        def change(first, second):
            return max(abs(first[name][k] / second[name][k] - 1) for name in names for k in range(1, 5))

        mesh_change = change(coarse, fine)
        range_change = change(fine, main)
        assert mesh_change < mp.mpf("1e-22") and range_change < mp.mpf("1e-22")
        ZR = L * mp.qp(q, q)
        ZG = mp.sqrt(mp.pi * L / 2) * mp.exp(L / 8)
        err_ZR = abs(masses["R1"] / ZR - 1)
        err_ZG = abs(masses["cosh_gaussian"] / ZG - 1)
        assert max(err_ZR, err_ZG) < mp.mpf("1e-40")
        # Concrete witness of non-proportionality, independent of normalization.
        x = L / 4
        ratio_gap = abs(weight_R1(x, q) * weight_G(0, L) / (weight_R1(0, q) * weight_G(x, L)) - 1)
        assert ratio_gap > mp.mpf("1e-15")
        old_ref = 2 * (mp.sqrt(Q) - 1)
        for name in ["old_a", "old_b"]:
            assert abs(main[name][1] - old_ref) < mp.mpf("1e-30")
            assert abs(main[name][1] - (Q - 1)) > mp.mpf("0.3")
        return {
            "q": float(q),
            "Q": float(Q),
            "X": "2*sinh(xi)",
            "T": "X/sqrt(Q-1)",
            "indeterminacy": indeterminacy,
            "qinv_moments": qinv_moments,
            "quadrature": {
                "dps": mp.mp.dps,
                "panel_width": 1,
                "order": 48,
                "cutoff": 12,
                "max_rel_change_order_24_to_48_cutoff_8": float(mesh_change),
                "max_rel_change_cutoff_8_to_12_order_48": float(range_change),
                "Z_R1": float(masses["R1"]),
                "Z_cosh_gaussian": float(masses["cosh_gaussian"]),
                "rel_err_Z_R1": float(err_ZR),
                "rel_err_Z_cosh_gaussian": float(err_ZG),
                "shape_ratio_gap_at_logQ_over_4_vs_zero": float(ratio_gap),
            },
            "negative_controls_wrong_moment_problem": {
                "X_2_old_a": float(main["old_a"][1]),
                "X_2_old_b": float(main["old_b"][1]),
                "X_2_old_expected": float(old_ref),
                "X_2_oscillator": float(Q - 1),
            },
        }


def audit_moments():
    """Cross-check with analytic normalization and a different integration rule."""
    with mp.workdps(70):
        Q_exact = Fraction(5, 2)
        Q = as_mp(Q_exact)
        q, L = 1 / Q, mp.log(Q)
        ZR = L * mp.qp(q, q)
        ZG = mp.sqrt(mp.pi * L / 2) * mp.exp(L / 8)
        panels = [0, 1, 3, 6, 10, 14]

        @lru_cache(maxsize=None)
        def normalized(xi, name):
            # Evenness lets us integrate over the positive half-line.
            if name == "R1":
                return 2 * weight_R1(xi, q) / ZR
            return 2 * weight_G(xi, L) / ZG

        rows = []
        for name in ("R1", "cosh_gaussian"):
            for k in range(5):
                ref = as_mp(oscillator_moment(k, Q_exact) * (Q_exact - 1) ** k)

                def integrand(xi):
                    return normalized(xi, name) * (2 * mp.sinh(xi)) ** (2 * k)

                raw = mp.quadts(integrand, panels)
                err = abs(raw / ref - 1)
                assert err < mp.mpf("1e-60"), (name, k, err)
                rows.append({"weight": name, "2k": 2 * k, "X_2k": float(raw), "rel_err": float(err)})
            normalized.cache_clear()
        return {
            "dps": mp.mp.dps,
            "panels_positive_half": panels,
            "method": "tanh-sinh, analytic masses",
            "rows": rows,
            "max_rel_err": max(r["rel_err"] for r in rows),
        }


def check_continuation():
    """Evaluate both images of the *unnormalized* weight vs the KL (+2,1) saddle."""
    with mp.workdps(50):
        rows = []
        for hb in [2 * mp.log(mp.mpf("2.5")), mp.mpf("0.5"), mp.mpf("4")]:
            for alpha in [
                mp.mpf("0.125"),
                mp.mpf("1.5"),
                mp.pi,
                mp.mpf("1.5") * mp.pi,
                mp.mpc("1.5", "-0.6"),
            ]:
                xi_a = (alpha - mp.pi) / (2j)
                xi_b = (alpha + mp.pi) / (2j)
                value = mp.exp(-(mp.pi**2) / hb) * (weight_G(xi_a, hb / 2) + weight_G(xi_b, hb / 2))
                reference = rho_cd(alpha, 2, 1, 0, hb)
                rel = abs(value / reference - 1)
                assert rel < mp.mpf("1e-44")
                rows.append(
                    {
                        "hbar": float(hb),
                        "alpha_re": float(mp.re(alpha)),
                        "alpha_im": float(mp.im(alpha)),
                        "rel_err": float(rel),
                    }
                )
        return {"dps": mp.mp.dps, "rows": rows, "max_rel_err": max(r["rel_err"] for r in rows)}


# Density prescriptions and homogeneous saddle


def R1_density(alpha, hbar):
    """Naive Fock-space reorganization of Eq. (6.2): 1 / (q * exp(+-i*alpha); q)_inf."""
    q = mp.exp(-hbar / 2)
    return 1 / (qpoch(q * mp.exp(1j * alpha), q) * qpoch(q * mp.exp(-1j * alpha), q))


@mp.workdps(35)
def check_R1_area():
    """Section 3.2, direct R1 products versus their exact modulus."""
    r1_conv = []
    for al_val, delta_val in [
        (mp.mpf("1.0"), mp.mpf("0.0")),
        (mp.mpf("2.0"), mp.mpf("0.0")),
        (mp.mpf("1.5"), mp.mpf("0.6")),
    ]:
        al_p = al_val + 1j * delta_val
        al_m = al_val - 1j * delta_val
        rows = []
        for hb_s in ["0.2", "0.1", "0.05", "0.02"]:
            hb = mp.mpf(hb_s)
            q_ = mp.exp(-hb / 2)
            rp = qpoch(mp.exp(1j * al_p), q_) * qpoch(mp.exp(-1j * al_p), q_)
            rm = R1_density(al_m, hb)
            target = 4 * abs(mp.sin(al_p / 2)) ** 2
            assert abs(abs(rp * rm) / target - 1) < mp.mpf("1e-28")
            val = float(hb * mp.log(abs(rp * rm)))
            rows.append(
                {
                    "hbar": float(hb),
                    "hbar_log_abs_R1_pair": val,
                    "grav_A_over_4G_times_hbar": float(4 * mp.pi * al_val),
                }
            )
        r1_conv.append({"alpha": float(al_val), "delta": float(delta_val), "rows": rows})
    return r1_conv


def R2_density_direct(alpha, hbar):
    """Eq. (6.4) applied to Eq. (6.6) for (a,b,c,d) = (1,0,2,1), r = exp(-hbar/8)."""
    r = mp.exp(-hbar / 8)

    def half(al):
        w = mp.exp(0.5j * (al + mp.pi))
        d1 = theta_q(-(r ** mp.mpf("1.5")) * w, r)
        d2 = theta_q(-(r ** (-mp.mpf("0.5"))) * w, r)
        return (-1j / mp.sqrt(-2)) * (1 / d1 + 1 / d2)

    return half(alpha) + half(-alpha)


def R2_density_mod(alpha, hbar):
    """Same as R2_density_direct, evaluated via exact Jacobi modular transform."""
    h = hbar / 8

    def half(al):
        # -r^{3/2} * exp(i*(al+pi)/2) = -i*r^{3/2}*exp(i*al/2) = exp(2*pi*i*u1)
        u1 = -mp.mpf("0.25") + al / (4 * mp.pi) + 3j * h / (4 * mp.pi)
        # r / (-r^{3/2}*exp(i*(al+pi)/2)) = i*r^{-1/2}*exp(-i*al/2); conjugate arg in d2:
        # theta(-r^{-1/2}*w; r) = theta(r/(-r^{-1/2}*w); r) = theta(+i*r^{3/2}*exp(-i*al/2); r)
        u2 = mp.mpf("0.25") - al / (4 * mp.pi) + 3j * h / (4 * mp.pi)
        return (-1j / mp.sqrt(-2)) * (1 / theta_mod(u1, h) + 1 / theta_mod(u2, h))

    return half(alpha) + half(-alpha)


def R2_density_images(alpha, hbar, K=3):
    """Section 4.1, positive and negative Gaussian image sums after Poisson summation.

    On the compact test grid, compare cutoffs K=3 and 5 and check the exact
    product independently. The modular eta product converges rapidly here.
    """
    h = hbar / 8
    rtilde = mp.exp(-4 * mp.pi**2 / h)
    factor = mp.sqrt(2) * mp.exp(-(mp.pi**2) / (6 * h) - 11 * h / 24) * mp.qp(rtilde, rtilde)

    def images(sign):
        return mp.fsum(mp.exp(-((alpha + (sign - 4 * m) * mp.pi) ** 2) / hbar) for m in range(-K, K + 1))

    return factor * mp.sin(alpha / 2) * (1 / images(1) - 1 / images(-1))


@mp.workdps(40)
def check_R2_density():
    """Section 4, direct, modular and Gaussian representations of R2."""
    # 4a. Check theta_mod vs direct qp
    th_err = max(
        float(abs(theta_mod(u, h) / theta_q(mp.exp(2j * mp.pi * u), mp.exp(-h)) - 1))
        for h, u in [
            (mp.mpf("0.8"), mp.mpc("0.37", "0.12")),
            (mp.mpf("0.8"), mp.mpc("1.42", "-0.08")),
            (mp.mpf("0.4"), mp.mpc("-0.65", "0.05")),
        ]
    )
    assert th_err < 1e-35, f"theta_mod err={th_err}"
    # Check the overall sign against the original product.
    r2_sign_ratio = R2_density_mod(mp.mpc("0.9", "0.3"), mp.mpf("1.0")) / R2_density_direct(
        mp.mpc("0.9", "0.3"), mp.mpf("1.0")
    )
    r2_mod_err = float(abs(r2_sign_ratio - 1))
    assert r2_mod_err < 1e-35, f"R2_mod/R2_dir = {r2_sign_ratio}"

    # 4b. Convergence of R2 / [-sqrt(2) * exp(-pi^2/(3*hb) - 11*hb/192) * rho_{(+2,1)}] on (0, pi)
    r2_conv = []
    image_errs = []
    cutoff_changes = []
    for al_val in [mp.mpf("0.5") * mp.pi, mp.mpc("0.5", "-0.7") * mp.pi, mp.mpf("0.9") * mp.pi]:
        rows = []
        for hb_s in ["0.5", "0.2", "0.05", "0.01", "0.005"]:
            hb = mp.mpf(hb_s)
            v = R2_density_mod(al_val, hb)
            via_images = R2_density_images(al_val, hb, 3)
            image_errs.append(abs(v / via_images - 1))
            cutoff_changes.append(abs(via_images / R2_density_images(al_val, hb, 5) - 1))
            g = rho_cd(al_val, 2, 1, 0, hb)
            asymp = -mp.sqrt(2) * mp.exp(-(mp.pi**2) / (3 * hb) - 11 * hb / 192) * g
            rel = float(abs(v / asymp - 1))
            rows.append({"hbar": float(hb), "rel_err": rel})
        assert rows[-1]["rel_err"] < 1e-10, f"R2 asymp failed at {al_val}: {rows[-1]}"
        r2_conv.append({"alpha_m": str(al_val), "rows": rows})

    # 4c. Area dependence in the open conical-defect interval at hbar = 0.01
    hb = mp.mpf("0.01")
    r2_profile = []
    for k in [0.1, 0.5, 0.9, 0.99, 1.01, 1.25, 1.5, 1.9]:
        al = mp.mpf(str(k)) * mp.pi
        v = R2_density_mod(al, hb)
        image_errs.append(abs(v / R2_density_images(al, hb) - 1))
        g = rho_cd(al, 2, 1, 0, hb)
        rp = (1 - mp.exp(-1j * al)) * theta_mod(al / (2 * mp.pi), hb / 2)
        r2_profile.append(
            {
                "alpha_over_pi": k,
                "hbar_log_abs_R2": float(hb * mp.log(abs(v))),
                "hbar_log_abs_grav": float(hb * mp.log(abs(g))),
                "hbar_log_abs_rho_plus_R2": float(hb * mp.log(abs(rp * v))),
                "expected_4pi_alpha_minus_pi2": float(4 * mp.pi * al - mp.pi**2),
                "expected_8pi2_minus_4pi_alpha_minus_pi2": float(8 * mp.pi**2 - 4 * mp.pi * al - mp.pi**2),
            }
        )
    assert max(image_errs) < mp.mpf("1e-32") and max(cutoff_changes) < mp.mpf("1e-32")
    for row in r2_profile:
        branch = (
            "expected_4pi_alpha_minus_pi2"
            if row["alpha_over_pi"] < 1
            else "expected_8pi2_minus_4pi_alpha_minus_pi2"
        )
        assert abs(row["hbar_log_abs_rho_plus_R2"] - row[branch]) < 0.03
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
    r = mp.exp(-hb_p / 8)
    res_exact = mp.sqrt(2) * (1 + r) / mp.qp(r, r) ** 2
    res_error = abs(abs(res2) / res_exact - 1)
    assert res_error < mp.mpf("1e-12")
    # Midpoint Fourier integration, now using the Gaussian sums of Section 4.1.
    M1, M2 = 64, 128
    vals_M1 = [R2_density_images(mp.pi * (j + 0.5) / M1, hb_p) for j in range(M1)]
    vals_M2 = [R2_density_images(mp.pi * (j + 0.5) / M2, hb_p) for j in range(M2)]
    fourier_rows = []
    for n in [2, 6, 12, 20, 30]:
        c_n1 = mp.fsum([vals_M1[j] * mp.cos(n * mp.pi * (j + 0.5) / M1) for j in range(M1)]) / M1
        c_n2 = mp.fsum([vals_M2[j] * mp.cos(n * mp.pi * (j + 0.5) / M2) for j in range(M2)]) / M2
        fourier_rows.append(
            {
                "n": n,
                "abs_cn": float(abs(c_n2)),
                "M64_vs_M128_rel_err": float(abs(c_n1 / c_n2 - 1)),
                "abs_cn_exp_nhb8_over_res": float(abs(c_n2) * mp.exp(n * hb_p / 8) / res_exact),
            }
        )
    assert abs(fourier_rows[-1]["abs_cn_exp_nhb8_over_res"] - 1) < 0.001
    return {
        "theta_mod_max_rel_err": th_err,
        "R2_mod_vs_dir_rel_err": r2_mod_err,
        "max_rel_err_mod_vs_gaussian_images": float(max(image_errs)),
        "max_rel_change_images_cutoff_3_to_5": float(max(cutoff_changes)),
        "convergence_0_to_pi": r2_conv,
        "profile_hbar_0p01": r2_profile,
        "endpoint_abs_residual_hbar1": r2_at_2pi,
        "pole_at_pi_plus_ihb8": {
            "res_abs": float(abs(res2)),
            "res_1e8_vs_1e10_rel_err": pole_rel,
            "analytic_abs": float(res_exact),
            "rel_err_abs": float(res_error),
        },
        "fourier_decay_hbar1": fourier_rows,
    }


@mp.workdps(30)
def check_saddle():
    """Section 5. Tests only the indicated homogeneous branches."""
    saddle_poles = []
    for E_val in [0.05, 0.25, 0.64, 0.99]:
        al = 2 * mp.pi * mp.sqrt(mp.mpf(str(E_val)))
        th = al / 2
        bm = -2 * mp.pi - 2 * al
        tau_star = -al / (4 * (mp.pi + al))
        # Verify the zero and the crosscap condition.
        cc_val = float(abs(mp.cos(th + bm / 4)))
        arg_star = float(abs(th - bm * tau_star))
        assert cc_val < 1e-24 and arg_star < 1e-24
        assert -mp.mpf("0.25") < tau_star < 0 and bm / mp.sin(th) < 0
        saddle_poles.append(
            {
                "E": E_val,
                "alpha": float(al),
                "tau_star": float(tau_star),
                "tau12_star_over_beta": float(-2 * tau_star),
            }
        )
    # Conditional symmetric saddle comparison at fixed u = sqrt(E)*t, v -> 1.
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
    return {
        "interior_poles": saddle_poles,
        "v1_conformal_point_Delta_0p5_ratio": bulk_half / dssyk_v1_half,
        "v1_Delta_1p0_bulk": bulk_one,
        "v1_Delta_1p0_dssyk": dssyk_v1_one,
    }


# Free scalar and supplementary Virasoro vertex


def bulk_shape(s, x):
    return mp.cosh(mp.pi * s) ** 2 / (mp.cosh(mp.pi * (s + x)) * mp.cosh(mp.pi * (s - x)))


@mp.workdps(35)
def check_bulk_fourier():
    """Section 6.1. Direct Fourier transforms at a regular frequency."""
    s, x, tau = mp.mpf("0.6"), mp.mpf("0.35"), mp.mpf("0.3")
    exact = mp.pi * mp.sinh(2 * mp.pi * s) / (4 * s * mp.cosh(mp.pi * (s + x)) * mp.cosh(mp.pi * (s - x)))

    def relative_error(shift, cutoff):
        def integrand(u):
            z = u + 1j * shift
            if z == 0:
                return mp.mpf(1)
            return mp.exp(2j * x * u) * mp.sin(2 * s * z) / (2 * s * mp.sinh(z))

        panels = [-cutoff, -20, -5, -1, 0, 1, 5, 20, cutoff]
        integral = mp.quad(integrand, panels)
        return abs(integral / (mp.exp(2 * x * shift) * exact) - 1)

    anti = relative_error(0, 55)
    bd = relative_error(mp.pi - tau, 55)
    extended = [relative_error(shift, 80) for shift in (0, mp.pi - tau)]
    assert max(anti, bd) < mp.mpf("3e-24") and max(extended) < mp.mpf("1e-32")
    return {
        "sds3_ft_antipodal_rel_err": float(anti),
        "sds3_ft_bd_rel_err": float(bd),
        "sds3_ft_max_rel_err_cutoff_80": float(max(extended)),
    }


def normalized_vertex(b, P0, Pm, x, shift):
    """Evaluate |C0(P0-b*x/2,P0+b*x/2,Pm) / C0(P0,P0,Pm)|^2.

    Use (2.17)-(2.19) of Collier, Eberhardt & Zhang, arXiv:2304.13650.
    Centered second differences cancel the equal-sign terms, normalization
    constants, and quadratic and linear integral counterterms analytically.
    Move every remaining argument by 'shift' copies of b before integrating.
    """
    B = b + 1 / b
    eps = 1j * b * x
    terms = [(B / 2 + 1j * s * Pm, 1) for s in (-1, 1)]
    terms += [(B + 2j * s * P0, -1) for s in (-1, 1)]
    moved = [(z + shift * b, sign) for z, sign in terms]
    decay = min(mp.re(z) - abs(mp.re(eps)) for z, _ in moved)
    assert decay > 0 and mp.re(b) > 0
    # Formula (2.18) gives +log Gamma(b*z) when shifting z to z+b.
    # The log(b) terms are affine in z and have zero second difference.
    correction = 0
    for z, sign in terms:
        for j in range(shift):
            a = z + j * b
            correction += sign * (
                mp.loggamma(b * (a + eps)) + mp.loggamma(b * (a - eps)) - 2 * mp.loggamma(b * a)
            )

    def integrand(t):
        if t == 0:
            return eps**2 * B
        if t < mp.mpf("0.1"):
            numerator = sum(sign * mp.expm1(-z * t) for z, sign in moved)
        else:
            numerator = sum(sign * mp.exp(-z * t) for z, sign in moved)
        return 4 * mp.sinh(eps * t / 2) ** 2 * numerator / (t * mp.expm1(-b * t) * mp.expm1(-t / b))

    # Retain at least (dps+8) decimal digits of exponential decay in the tail.
    cutoff = max(20, (mp.mp.dps + 8) * mp.log(10) / decay)
    integral = mp.quad(integrand, [0, mp.mpf("0.25"), 1, 4, 12, cutoff])
    return mp.exp(2 * mp.re(correction + integral))


def vertex_sample(w, scale, dps, shift):
    with mp.workdps(dps):
        al, sm = mp.mpf("1.5"), mp.mpf("0.6")
        sf = mp.mpf(scale)
        b = mp.exp(1j * mp.pi / 4) * sf
        P0 = 1j * al / (4 * mp.pi * b)
        Pm = sm * b + 1j / (2 * b)
        x = mp.mpf(w) * 2 * mp.pi / al
        return normalized_vertex(b, P0, Pm, x, shift)


def vertex_checks():
    rows = []
    with mp.workdps(35):
        sm = mp.mpf("0.6")
        for w in ["0.1", "0.25"]:
            x = mp.mpf(w) * 2 * mp.pi / mp.mpf("1.5")
            ref = bulk_shape(sm, x)
            data = []
            for scale in ["0.45", "0.32", "0.22"]:
                check = vertex_sample(w, scale, dps=22, shift=3)
                value = vertex_sample(w, scale, dps=32, shift=5)
                spread = abs(value / check - 1)
                assert spread < mp.mpf("1e-15"), (w, scale, spread)
                data.append(
                    {
                        "sfb": float(scale),
                        "hbar": float(4 * mp.pi * mp.mpf(scale) ** 2),
                        "VTFT_ratio": float(value),
                        "rel_err_vs_bulk": float(abs(value / ref - 1)),
                        "rel_change_dps22_shift3_to_dps32_shift5": float(spread),
                    }
                )
            assert all(a["rel_err_vs_bulk"] > b["rel_err_vs_bulk"] for a, b in zip(data, data[1:]))
            assert data[-1]["rel_err_vs_bulk"] < 0.01
            rows.append({"w": float(w), "w_tilde": float(x), "bulk_ref": float(ref), "rows": data})
    return rows


# Matter kernels and conditional probe comparison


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
            qp_n *= 1 - q**n
        s += (t**n) * q ** (n * (n + 1) // 2) / qp_n * h1[n] * h2[n]
    return s


def G_dssyk_q(alpha1, alpha2, Delta, q):
    """Standard DSSYK matter two-point matrix element for 0 < q < 1."""
    value = qpoch(q ** (2 * Delta), q)
    for s1 in (1, -1):
        for s2 in (1, -1):
            value /= qpoch(q**Delta * mp.exp(0.5j * (s1 * alpha1 + s2 * alpha2)), q)
    return value


def G_dssyk_R1(alpha1, alpha2, Delta, q):
    """Eq. (6.4) Fock-space reorganization of G_dssyk_q(alpha1, alpha2, Delta, q^{-1})."""
    value = 1 / qpoch(q ** (1 - 2 * Delta), q)
    for s1 in (1, -1):
        for s2 in (1, -1):
            value *= qpoch(q ** (1 - Delta) * mp.exp(0.5j * (s1 * alpha1 + s2 * alpha2)), q)
    return value


@mp.workdps(55)
def check_poisson_kernel():
    """Section 6.2. Compare the real-line polynomial sum to the R1 product."""
    q = mp.mpf("0.35")
    xi1, xi2 = mp.mpf("0.4"), mp.mpf("-0.25")
    delta = mp.mpf("-0.4")
    t = q ** (-delta)
    a1, a2 = mp.pi + 2j * xi1, mp.pi + 2j * xi2
    reference = G_dssyk_R1(a1, a2, delta, q)
    convergence = []
    for N in (10, 20, 40, 80):
        value = poisson_qinv_sum(xi1, xi2, t, q, N)
        convergence.append({"N": N, "rel_err": float(abs(value / reference - 1))})
    assert convergence[-1]["rel_err"] < 1e-29
    # Delta=-0.4 is also the bounded insertion Q^(-0.4 n).
    # A zero of the denominator is distinct from evaluating a singular quotient.
    denominator = mp.qp(q ** (1 - 2 * mp.mpf("0.5")), q)
    assert denominator == 0
    return {
        "poisson_kernel_conv": convergence,
        "bounded_operator_rel_err": convergence[-1]["rel_err"],
        "R1_denominator_at_Delta_half": float(abs(denominator)),
    }


def check_image_kernel():
    """Check that continuing one polynomial endpoint reverses odd powers of t.

    This illustrates a distinction between possible kernels, without defining
    a sum over images for the gravitational two-point function.
    """
    with mp.workdps(45):
        q = mp.mpf("0.35")
        delta = mp.mpf("-0.4")
        t = q ** (-delta)
        a1, a2 = mp.mpf("1.1"), mp.mpf("0.7")
        A1, A2 = (a1 - mp.pi) / (2j), (a2 - mp.pi) / (2j)
        B1, B2 = (a1 + mp.pi) / (2j), (a2 + mp.pi) / (2j)
        N = 100
        aa = poisson_qinv_sum(A1, A2, t, q, N)
        ab = poisson_qinv_sum(A1, B2, t, q, N)
        ba = poisson_qinv_sum(B1, A2, t, q, N)
        bb = poisson_qinv_sum(B1, B2, t, q, N)
        rev = poisson_qinv_sum(A1, A2, -t, q, N)
        sheet_err = max(abs(bb / aa - 1), abs(ab / rev - 1), abs(ba / rev - 1))
        product_err = max(
            abs(aa / G_dssyk_R1(a1, a2, delta, q) - 1), abs(ab / G_dssyk_R1(a1, a2 + 2 * mp.pi, delta, q) - 1)
        )
        assert max(sheet_err, product_err) < mp.mpf("1e-32")
        assert abs(aa - ab) > mp.mpf("1e-4")
        assert max(abs(mp.im(aa)), abs(mp.im(ab))) < mp.mpf("1e-40")
        return {
            "q": float(q),
            "Delta_minus": float(delta),
            "N": N,
            "alpha1": float(a1),
            "alpha2": float(a2),
            "K_AA": float(mp.re(aa)),
            "K_AB": float(mp.re(ab)),
            "max_rel_err_parity": float(sheet_err),
            "max_rel_err_vs_product": float(product_err),
        }


@mp.workdps(40)
def check_qgamma_identity():
    """Independent complex check of the finite-q cancellation in Section 6.3."""
    q = mp.mpf("0.4")
    hb = -2 * mp.log(q)
    x = mp.mpf("0.35")
    plus, minus = mp.mpc("0.65", "0.2"), mp.mpc("0.3", "-0.25")

    def shape(d):
        return mp.qgamma(d + 1j * x, q) * mp.qgamma(d - 1j * x, q) / mp.qgamma(d, q) ** 2

    def pair(a, b):
        return G_dssyk_q(a, b, plus, q) * G_dssyk_R1(a, b, minus, q)

    errors = []
    for alpha in [mp.mpf("1.5"), mp.mpf("4.5")]:
        explicit = pair(alpha - hb * x / 2, alpha + hb * x / 2) / pair(alpha, alpha)
        errors.append(abs(explicit / (shape(plus) / shape(1 - minus)) - 1))
    assert max(errors) < mp.mpf("1e-32")
    return float(max(errors))


@mp.workdps(35)
def check_probe_ratios():
    """Section 6.3. Evaluate the full matter kernels before normalizing.

    In each sector the common density is already removed. The individual
    kernels still retain their angle-independent Pochhammer factors.
    """
    alpha, x, s = mp.mpf("1.5"), mp.mpf("0.4"), mp.mpf("0.6")
    principal = mp.mpf("0.5") + 1j * s
    real = mp.mpf("0.7")
    comparisons = []
    for hb_s in ("0.2", "0.1", "0.05", "0.02"):
        hb = mp.mpf(hb_s)
        q = mp.exp(-hb / 2)
        a1, a2 = alpha - hb * x / 2, alpha + hb * x / 2

        def ratio(kernel, d):
            return kernel(a1, a2, d, q) / kernel(alpha, alpha, d, q)

        plus_ps = ratio(G_dssyk_q, principal)
        plus_real = ratio(G_dssyk_q, real)
        opp_ps = plus_ps * ratio(G_dssyk_R1, principal)
        opp_cj = plus_ps * ratio(G_dssyk_R1, mp.conj(principal))
        opp_re = plus_real * ratio(G_dssyk_R1, real)
        opp_bdd = plus_real * ratio(G_dssyk_R1, -real)
        same_ps = plus_ps * ratio(G_dssyk_q, mp.conj(principal))
        assert max(abs(abs(opp_ps) - 1), abs(opp_cj - 1)) < mp.mpf("1e-28")
        assert max(abs(mp.im(z)) for z in (opp_re, opp_bdd, same_ps)) < mp.mpf("1e-28")
        comparisons.append(
            {
                "hbar": float(hb),
                "opp_ps_abs": float(abs(opp_ps)),
                "opp_conj_abs": float(abs(opp_cj)),
                "opp_real07": float(mp.re(opp_re)),
                "opp_bdd07": float(mp.re(opp_bdd)),
                "same_ps_re": float(mp.re(same_ps)),
            }
        )

    def gamma_shape(d):
        return mp.gamma(d + 1j * x) * mp.gamma(d - 1j * x) / mp.gamma(d) ** 2

    bulk = bulk_shape(s, x)
    assert abs(gamma_shape(principal) * gamma_shape(mp.conj(principal)) / bulk - 1) < mp.mpf("1e-30")
    ref_real = mp.re(gamma_shape(real) / gamma_shape(1 - real))
    ref_bounded = mp.re(gamma_shape(real) / gamma_shape(1 + real))
    for key, ref, tol in [
        ("same_ps_re", bulk, 0.002),
        ("opp_real07", ref_real, 2e-6),
        ("opp_bdd07", ref_bounded, 2e-6),
    ]:
        differences = [abs(row[key] - ref) for row in comparisons]
        assert differences[-1] < tol
        assert all(a > b for a, b in zip(differences, differences[1:]))
    return {
        "pair_compare_wt_0p4_sm_0p6": comparisons,
        "bulk_ref_wt_0p4_sm_0p6": float(bulk),
        "gamma_ratio_ref_real07": float(ref_real),
        "gamma_ratio_ref_bdd07": float(ref_bounded),
    }


@mp.workdps(35)
def check_theta_cancellation():
    """Specific theta factors that convert the R1 vertex to the ordinary one."""
    a1, a2, d, q = mp.mpf("1.1"), mp.mpf("0.7"), mp.mpf("0.4"), mp.mpf("0.35")
    theta_product = mp.fprod(
        theta_q(q ** (1 - d) * mp.exp(0.5j * (s1 * a1 + s2 * a2)), q) for s1 in (1, -1) for s2 in (1, -1)
    )
    transformed = (
        G_dssyk_R1(a1, a2, d, q) / theta_product * mp.qp(q ** (1 - 2 * d), q) * mp.qp(q ** (2 * d), q)
    )
    error = abs(transformed / G_dssyk_q(a1, a2, d, q) - 1)
    assert error < mp.mpf("1e-28")
    return float(error)


# Entry points


def review_checks():
    out = {
        "R1_qinv_hermite": check_moments(),
        "cosh_gaussian_continuation": check_continuation(),
        "complex_fermion_hopping": check_hopping_example(),
        "image_kernel_parity": check_image_kernel(),
    }
    finite_N = []
    for N, p in [(8, 4), (12, 4), (16, 4), (20, 4), (100, 10)]:
        qN = syk_q_finite_N(N, p)
        finite_N.append({"N": N, "p": p, "q": qN, "mu4_over_mu2sq": 2 + qN})
        assert 2 + qN <= 3.0
    out["R1_qinv_hermite"]["finite_N_syk"] = finite_N
    return out


def main():
    out = {"chiral_periodization": check_chiral_periodization()}
    print("[1] Chiral periodization and Jacobi representation checked.")
    out.update(review_checks())
    print("[2] Oscillator, two-image density, kernel parity and hopping checks passed.")
    out["moment_crosscheck"] = audit_moments()
    print("    Independent 70-digit quadrature passed.")
    out["R1_kl21_failure"] = check_R1_area()
    print("[3] Exact R1 modulus checked at conjugate angles.")
    out["R2_analysis"] = check_R2_density()
    print("[4] R2 images, pole residue, Fourier coefficients and profiles checked.")
    out["gsigma_saddle"] = check_saddle()
    print("[5] Conditional saddle locations and examples checked.")
    out["two_point_analysis"] = {
        **check_poisson_kernel(),
        **check_bulk_fourier(),
        "vtft_C0_convergence": vertex_checks(),
        **check_probe_ratios(),
        "qgamma_identity_max_rel_err": check_qgamma_identity(),
        "theta_tautology_rel_err": check_theta_cancellation(),
    }
    print("[6] Poisson kernel, scalar Fourier transforms, vertex and probe comparisons checked.")
    out_path = Path(__file__).with_name("results.json")
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Saved results.json")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--review", action="store_true", help="print the review checks without changing results.json"
    )
    if parser.parse_args().review:
        print(json.dumps(review_checks(), indent=2, allow_nan=False))
    else:
        main()
