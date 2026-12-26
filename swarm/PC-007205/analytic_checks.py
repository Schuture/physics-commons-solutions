#!/usr/bin/env python3
"""
PC-007205: Exact analytic benchmarks, sharp-core lim_{sigma->0} sigma^2 p(0) coefficients,
monopole log-core sign reversal, r^2 and r^4 pressure moment identities, and
Abel-transform verification between 2D LF stress and 3D Breit-frame NR stress.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 submission/PC-007205/analytic_checks.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import integrate, special

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compute_stress as cs

OUT_FILE = Path(__file__).resolve().parent / "data" / "analytic_checks.json"


def sharp_core_coeff_gauss(mod: cs.HadronModel) -> dict:
    """Exact lim_{sigma->0} sigma^2 p_phi(0) for a Gaussian packet and n>=2 multipole.
    Accounts for the exact non-commuting finite-m kinematic threshold
      -t_min(k, u) = m^2 u^2 / (k^2 - u^2/4)  for k > u/2.
    For spin-1/2 (spin-averaged), the Dirac factor f_{1/2} -> k / sqrt(k^2 - u^2/4).
    """
    m, L, n, D0 = mod.m, mod.Lam, mod.n, mod.D0
    intD = mod.int_D_dt()
    c = 8.0 * math.sqrt(2.0 / math.pi)

    def calc(mv: float, spin: str) -> float:
        def inner(u: float) -> float:
            def f(k: float) -> float:
                k2m = k * k - 0.25 * u * u
                t_min = (mv * mv * u * u) / k2m
                if mod.kind == "multipole":
                    int_tail = mod.D0 * (L * L / (n - 1)) * (1.0 + t_min / (L * L)) ** (-(n - 1))
                else:
                    a2, b2 = mod.Lam * mod.Lam, mod.m2 * mod.m2
                    int_tail = mod.D0 * (a2 * b2 / (b2 - a2)) * math.log((t_min + b2) / (t_min + a2))
                fac = k if spin == "1/2" else math.sqrt(k2m)
                return c * math.exp(-2.0 * k * k) * fac * int_tail

            return integrate.quad(f, 0.5 * u, 6.5, epsabs=1e-12, epsrel=1e-11, limit=250)[0]

        val = integrate.quad(
            lambda u: u * u * math.exp(-0.5 * u * u) * inner(u),
            0.0,
            8.5,
            epsabs=1e-12,
            epsrel=1e-11,
            limit=200,
        )[0]
        return val / (48.0 * math.pi**2)

    exact_fm = calc(m, mod.spin)
    exact_m0 = calc(0.0, mod.spin)
    # Closed-form m=0 check:
    if mod.spin == "0":
        cf_m0 = (intD / (8.0 * math.pi**2)) * 0.125 * (special.beta(0.75, 0.5) - special.beta(1.25, 0.5))
    else:
        cf_m0 = intD * math.sqrt(2.0) / (96.0 * math.pi**2)

    # Direct numerical check at sigma = 0.0005 GeV^-1
    sig = 0.0005
    xu, wu = np.polynomial.legendre.leggauss(28)
    us = 3.2 * (xu + 1.0)
    wus = 3.2 * wu
    Kps, _, _ = cs.compute_K_at_q(us / sig, sig, mod, shape="gauss", nP=72, nu=72)
    p0_num = float(np.sum(wus * (us / sig) ** 2 * Kps) / (sig * 2.0 * math.pi**2))
    s2p0_num = sig * sig * p0_num
    return {
        "exact_finite_m": exact_fm,
        "exact_m0": exact_m0,
        "closed_form_m0": cf_m0,
        "m0_check_rel": abs(exact_m0 - cf_m0) / abs(cf_m0),
        "finite_m_suppression": exact_fm / exact_m0,
        "num_sig_0p0005_GeVinv": s2p0_num,
        "num_vs_exact_rel": abs(s2p0_num - exact_fm) / abs(exact_fm),
    }


def sharp_core_monopole_scan() -> list[dict]:
    """Verify sign reversal and -ln(1/(Lam*sig))/sig^2 core divergence of pion monopole."""
    mod = cs.MODELS["pion_monopole_s0"]
    xu, wu = np.polynomial.legendre.leggauss(28)
    us = 3.2 * (xu + 1.0)
    wus = 3.2 * wu
    rows = []
    for slC in [0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0002, 0.0001]:
        sig = slC * mod.lambda_C_bar
        Kps, _, _ = cs.compute_K_at_q(us / sig, sig, mod, shape="gauss", nP=64, nu=72)
        p0 = float(np.sum(wus * (us / sig) ** 2 * Kps) / (sig * 2.0 * math.pi**2))
        s2p0 = sig * sig * p0
        rows.append({
            "sigma_over_lC_bar": slC,
            "sigma_Lam": sig * mod.Lam,
            "sig2_p0": s2p0,
            "sig2_p0_over_ln": s2p0 / math.log(1.0 / (sig * mod.Lam)),
        })
    return rows


def check_abel_relation() -> dict:
    """Verify exact forward Abel transform of 3D Breit NR pressure & shear reproduces 2D LF stress.
    For Panteleeva & Polyakov (PRD 104, 014008, 2021):
      p_LF(b) = int_b^inf (r dr / sqrt(r^2 - b^2)) [p_BF(r) + (2/3) s_BF(r) - (b^2/r^2) s_BF(r)] ?
    Exact identity: T_LF^{ab}(b) = int_{-inf}^inf dz T_BF^{ab}(b, z) (since q_z = 0!).
    Take trace (1/2)(T^{xx} + T^{yy}) and difference (T^{xx} - T^{yy}) at (b, 0, z) with r = sqrt(b^2 + z^2):
      p_LF(b) = 2 int_b^inf (r dr / sqrt(r^2 - b^2)) [ p_BF(r) + (1/2)(b^2/r^2 - 2/3) s_BF(r) ]
      s_LF(b) = 2 int_b^inf (r dr / sqrt(r^2 - b^2)) [ (b^2 / r^2) s_BF(r) ].
    """
    out = {}
    for mname in ("proton_tripole_s0", "proton_dipole_s0", "pion_dipole_s0"):
        mod = cs.MODELS[mname]
        bs = np.array([0.2, 0.5, 1.0, 2.0, 3.0]) / mod.Lam
        p_lf, s_lf = cs.lf_2d_ps(bs, mod)
        max_ep, max_es = 0.0, 0.0
        for b, pl, sl in zip(bs, p_lf, s_lf):
            # Substitute z = sqrt(r^2 - b^2) so integral is smooth over [0, inf)!
            def fp(z):
                r = math.sqrt(b * b + z * z)
                p, s = cs.breit_nr_ps(np.array([r]), mod)
                return 2.0 * (float(p[0]) + (0.5 * b * b / (r * r) - 1.0 / 3.0) * float(s[0]))

            def fs(z):
                r = math.sqrt(b * b + z * z)
                _, s = cs.breit_nr_ps(np.array([r]), mod)
                return 2.0 * (b * b / (r * r)) * float(s[0])

            pl_ab = integrate.quad(fp, 0.0, 30.0 / mod.Lam, epsabs=1e-13, epsrel=1e-10, limit=200)[0]
            sl_ab = integrate.quad(fs, 0.0, 30.0 / mod.Lam, epsabs=1e-13, epsrel=1e-10, limit=200)[0]
            max_ep = max(max_ep, abs(pl_ab - float(pl)) / max(abs(float(pl)), 1e-30))
            max_es = max(max_es, abs(sl_ab - float(sl)) / max(abs(float(sl)), 1e-30))
        out[mname] = {"max_rel_p_LF_vs_Abel_BF": max_ep, "max_rel_s_LF_vs_Abel_BF": max_es}
    return out


def check_r4_moment_theorem() -> list[dict]:
    """Verify exact spin-0 r^4 pressure moment formula against 4th derivative of K_p(q) at q=0:
      K_p(q) = -(q^2/6) M2 + (q^4/120) M4 - ...
      M2 = D0 <(2 - v^2)/(2 E)>
      M4 = D'(0) <2(30 - 25 v^2 + 9 v^4)/(3 E)> + D0 <(30 - 65 v^2 + 36 v^4)/(12 E^3)> + 10 sig^2 M2  (Gaussian).
    """
    mod = cs.MODELS["proton_tripole_s0"]
    rows = []
    for slC in [5.0, 1.0, 0.2, 0.05]:
        sig = slC * mod.lambda_C_bar
        # High-precision finite difference of K_p(q)/q^2 in q^2 using h = (1e-3 * Lam)^2
        h = 1e-3 * mod.Lam
        qs = np.array([h, math.sqrt(2.0) * h, math.sqrt(3.0) * h])
        # Compute K_p / q^2 at q^2 = h^2, 2 h^2, 3 h^2 via Richardson extrapolation
        Kps, _, _ = cs.compute_K_at_q(qs, sig, mod, shape="gauss", nP=96, nu=48)
        f = Kps / (qs * qs)
        # Slope d(K_p/q^2)/d(q^2) at 0 = (f2 - f1)/h^2 (2nd order: use 3 points f(h^2), f(2h^2), f(3h^2))
        slope = (-1.5 * f[0] + 2.0 * f[1] - 0.5 * f[2]) / (h * h)  # exact for quadratic in q^2!
        # Wait: f(x) = a + b x + c x^2 => (-3/2 f(1) + 2 f(2) - 1/2 f(3)) = a(-3/2+2-1/2) + b(-3/2+4-3/2) + c(-3/2+8-9/2) = b + 2c!
        # Exact forward diff for f(0) derivative from f(1), f(2), f(3):
        # f(1) = a+b+c, f(2)=a+2b+4c, f(3)=a+3b+9c => f(2)-f(1) = b+3c; f(3)-f(2)=b+5c
        # => b = (f(2)-f(1)) - 1.5*(f(3)-2*f(2)+f(1)) = -2.5 f(1) + 4 f(2) - 1.5 f(3)!
        slope = (-2.5 * f[0] + 4.0 * f[1] - 1.5 * f[2]) / (h * h)
        M4_num = 120.0 * slope
        # Analytic Gaussian average
        xk, wk = np.polynomial.legendre.leggauss(120)
        u = 3.5 * (xk + 1.0)
        wu = 3.5 * wk
        wP = 4.0 * math.pi * u * u * (cs.packet_phi(u, 1.0, "gauss")) ** 2 * wu
        P = u / sig
        E = np.sqrt(mod.m**2 + P**2)
        v2 = (P * P) / (E * E)
        v4 = v2 * v2
        M2 = mod.D0 * float(np.sum(wP * (2.0 - v2) / (2.0 * E)))
        M4_Dp = mod.D_prime_0 * float(np.sum(wP * 2.0 * (30.0 - 25.0 * v2 + 9.0 * v4) / (3.0 * E)))
        M4_D0 = mod.D0 * float(np.sum(wP * (30.0 - 65.0 * v2 + 36.0 * v4) / (12.0 * E**3)))
        M4_sm = 10.0 * sig * sig * M2
        M4_ana = M4_Dp + M4_D0 + M4_sm
        rows.append({
            "sigma_over_lC_bar": slC,
            "M4_num": float(M4_num),
            "M4_ana": float(M4_ana),
            "M4_rel_err": float(abs(M4_num - M4_ana) / abs(M4_ana)),
            "M4_Dp_over_M2_no_smear": float((M4_Dp + M4_D0) / M2),
        })
    return rows


def check_boost_z_moments() -> list[dict]:
    """Verify exact boosted 3D r^2 moment anisotropy: <z^2 p>/<x^2 p> -> 3/(2 gamma^2) - 1/2."""
    D = json.load(open(Path(__file__).resolve().parent / "data" / "results.json"))
    rows = []
    for b in D["boost_scan"]:
        if b["model"] == "proton_tripole_s0" and b["boost_type"] == "lorentz" and abs(b["sigma0"] * 0.938272 - 2.0) < 0.05:
            gam = b["gamma"]
            ana = 1.5 / (gam * gam) - 0.5
            rows.append({
                "gamma": gam,
                "pz2_over_px2_num": b["p_z2_over_x2"],
                "pz2_over_px2_point_boost": ana,
                "diff": b["p_z2_over_x2"] - ana,
            })
    return rows


def check_shape_factors() -> dict:
    """Exact <1/P>_phi / <1/P>_gauss and uncertainty products dx*dp for all 6 finite-<R^2> shapes."""
    g_inv = cs.packet_inv_P(1.0, "gauss")
    out = {}
    for sh in ("gauss", "exp_r", "exp_p", "supergauss_p", "compact_r", "yukawa_r"):
        inv = cs.packet_inv_P(1.0, sh)
        if sh == "gauss":
            dx_dp = 0.5
        elif sh == "exp_r":
            dx_dp = 1.0 / math.sqrt(3.0)
        elif sh == "exp_p":
            dx_dp = 1.0 / math.sqrt(3.0)
        elif sh == "yukawa_r":
            dx_dp = None
        elif sh == "supergauss_p":
            I2 = integrate.quad(lambda u: u**2 * np.exp(-2 * u**4), 0, np.inf)[0]
            I4 = integrate.quad(lambda u: u**4 * np.exp(-2 * u**4), 0, np.inf)[0]
            dx_dp = math.sqrt((I4 / I2) / (cs._SGP_A_OVER_SIG**2 * 3.0))
        elif sh == "compact_r":
            J0 = cs._COMP_J0
            Jp2 = integrate.quad(lambda r: r**2 * (4.0 * r * (1.0 - r * r)) ** 2, 0, 1)[0]
            dx_dp = math.sqrt(Jp2 / (J0 * cs._COMP_A_OVER_SIG**2 * 3.0))
        out[sh] = {"invP_over_sigma": inv, "invP_over_gauss": inv / g_inv, "dx_dp": dx_dp}
    return out


def check_breit_rel_accuracy() -> dict:
    """Verify breit_rel_ps for spin-0 monopole, dipole, tripole against independent direct quad."""
    out = {}
    for mname in ("pion_monopole_s0", "pion_dipole_s0", "proton_tripole_s0"):
        mod = cs.MODELS[mname]
        rs = np.array([0.2, 0.5, 1.0, 2.0]) * mod.R_D
        p_br, s_br = cs.breit_rel_ps(rs, mod)
        # Independent scipy quad for p_br using weight='sin' on [0, inf)!
        max_ep = 0.0
        for rr, pv in zip(rs, p_br):
            # p_br(r) = (1/(2 pi^2 r)) int_0^inf q * (-q^2 / (6 sqrt(m^2+q^2/4))) D(q^2) sin(qr) dq
            # For monopole subtract c_p/sqrt(q^2+L^2)
            c_p = -mod.D0 * mod.Lam**2 / 3.0 if (mod.kind == "multipole" and mod.n == 1) else 0.0
            def f(q):
                E = math.sqrt(mod.m**2 + 0.25 * q * q)
                K = (-q * q / (6.0 * E)) * float(mod.eval_D(np.array([q * q]))[0])
                if c_p != 0.0:
                    K -= c_p / math.sqrt(q * q + mod.Lam**2)
                return q * K / (2.0 * math.pi**2 * rr)
            val = integrate.quad(f, 0.0, 1500.0 * mod.Lam, weight="sin", wvar=rr, epsabs=1e-12, epsrel=1e-8, limit=400)[0]
            if c_p != 0.0:
                val += c_p * (mod.Lam / (2.0 * math.pi**2 * rr)) * special.kn(1, mod.Lam * rr)
            max_ep = max(max_ep, abs(val - float(pv)) / max(abs(float(pv)), 1e-30))
        out[mname] = {"max_rel_p_BF_rel_vs_quad": max_ep}
    return out


def main():
    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    data = {
        "sharp_core_coeffs_gauss": {
            "proton_tripole_s0": sharp_core_coeff_gauss(cs.MODELS["proton_tripole_s0"]),
            "proton_tripole_s12": sharp_core_coeff_gauss(cs.MODELS["proton_tripole_s12"]),
            "proton_dipole_s0": sharp_core_coeff_gauss(cs.MODELS["proton_dipole_s0"]),
            "pion_dipole_s0": sharp_core_coeff_gauss(cs.MODELS["pion_dipole_s0"]),
            "pion_dp_s0": sharp_core_coeff_gauss(cs.MODELS["pion_dp_s0"]),
        },
        "pion_monopole_core_scan": sharp_core_monopole_scan(),
        "abel_lf_vs_breit_nr": check_abel_relation(),
        "r4_moment_theorem_proton_s0": check_r4_moment_theorem(),
        "boost_z_moments_proton_s0": check_boost_z_moments(),
        "shape_factors": check_shape_factors(),
        "breit_rel_vs_quad": check_breit_rel_accuracy(),
    }
    with open(OUT_FILE, "w") as f:
        json.dump(data, f, indent=1)
    print(json.dumps(data, indent=1))


if __name__ == "__main__":
    main()
