#!/usr/bin/env python3
"""
PC-007205: Exact analytic benchmarks, sharp-core lim_{sigma->0} sigma^2 p(0) coefficients,
monopole log-core sign reversal, r^2 and r^4 pressure moment identities, and
Abel-transform verification between 2D LF stress and 3D Breit-frame NR stress.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 analytic_checks.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import integrate, optimize, special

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
    vals = [out[sh]["invP_over_gauss"] for sh in out]
    vmin, vmax = min(vals), max(vals)
    out["_asymptotic_R0_spread"] = {
        "sym_max_norm_L2": 1.0 - vmin / vmax,
        "sym_rms_norm_L2": (vmax - vmin) / math.sqrt(0.5 * (vmax * vmax + vmin * vmin)),
        "max_ordered_L2": vmax / vmin - 1.0,
        "max_vs_gauss_L2": max(abs(v - 1.0) for v in vals),
    }
    return out


def check_breit_rel_accuracy() -> dict:
    """Verify breit_rel_ps (both p and s) for spin-0 monopole, dipole, tripole against independent direct quad."""
    out = {}
    for mname in ("pion_monopole_s0", "pion_dipole_s0", "proton_dipole_s0", "proton_tripole_s0"):
        mod = cs.MODELS[mname]
        rs = np.array([0.2, 0.5, 1.0, 2.0]) * mod.R_D
        p_br, s_br = cs.breit_rel_ps(rs, mod)
        # Independent scipy quad for p_br and s_br using weight='sin'/'cos'
        c_p = -mod.D0 * mod.Lam**2 / 3.0 if (mod.kind == "multipole" and mod.n == 1) else 0.0
        c_s = mod.D0 * mod.Lam**2 / 2.0 if (mod.kind == "multipole" and mod.n == 1) else 0.0
        max_ep, max_es = 0.0, 0.0
        for rr, pv, sv in zip(rs, p_br, s_br):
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

            def Ks_fn(q):
                E = math.sqrt(mod.m**2 + 0.25 * q * q)
                return (0.25 * q * q / E) * float(mod.eval_D(np.array([q * q]))[0])
            t1 = integrate.quad(
                lambda q: q * (Ks_fn(q) - (c_s / math.sqrt(q * q + mod.Lam**2) if c_s else 0.0)),
                0.0, 1500.0 * mod.Lam, weight="sin", wvar=rr, epsabs=1e-12, epsrel=1e-8, limit=400
            )[0] / (2.0 * math.pi**2 * rr)
            if c_s != 0.0:
                t1 += c_s * mod.Lam * special.kn(1, mod.Lam * rr) / (2.0 * math.pi**2 * rr)
            t2 = 3.0 * integrate.quad(
                lambda q: Ks_fn(q) - (c_s / math.sqrt(q * q + mod.Lam**2) if c_s else 0.0),
                0.0, 1500.0 * mod.Lam, weight="cos", wvar=rr, epsabs=1e-12, epsrel=1e-8, limit=400
            )[0] / (2.0 * math.pi**2 * rr * rr)
            if c_s != 0.0:
                t2 += 3.0 * c_s * special.kn(0, mod.Lam * rr) / (2.0 * math.pi**2 * rr * rr)
            t3 = -3.0 * integrate.quad(
                lambda q: (Ks_fn(q) / q) if q > 0 else 0.0,
                0.0, 1500.0 * mod.Lam, weight="sin", wvar=rr, epsabs=1e-12, epsrel=1e-8, limit=400
            )[0] / (2.0 * math.pi**2 * rr**3)
            s_val = t1 + t2 + t3
            max_es = max(max_es, abs(s_val - float(sv)) / max(abs(float(sv)), 1e-30))
        out[mname] = {"max_rel_p_BF_rel_vs_quad": max_ep, "max_rel_s_BF_rel_vs_quad": max_es}
    return out


def check_width_interval_convergence() -> dict:
    """Verify prod vs fine (72, 72, 180) quadrature convergence at the width-interval
    endpoints (0.1 R_D, 0.5 R_D) and at sigma = 0.001 lambda_C_bar."""
    out = {}
    for mname in ("proton_tripole_s0", "proton_tripole_s12", "pion_dipole_s0"):
        mod = cs.MODELS[mname]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        rs = r_Lam / mod.Lam
        mask_had = rs >= 0.2 * mod.R_D
        sub = {}
        for label, sig in [
            ("0p001_lC_bar", 0.001 * mod.lambda_C_bar),
            ("0p1_RD", 0.1 * mod.R_D),
            ("0p5_RD", 0.5 * mod.R_D),
        ]:
            _, _, _, _, pp, sp = cs.compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            _, _, _, _, pf, sf = cs.compute_profiles_sph(rs, sig, mod, shape="gauss", nP=72, nu=72, nq_base=180)
            sub[label] = {
                "p_had_max_rel_err": float(abs(np.max(np.abs(pp[mask_had])) - np.max(np.abs(pf[mask_had]))) / np.max(np.abs(pf[mask_had]))),
                "s_had_max_rel_err": float(abs(np.max(np.abs(sp[mask_had])) - np.max(np.abs(sf[mask_had]))) / np.max(np.abs(sf[mask_had]))),
            }
        out[mname] = sub
    return out


def check_headline_shape_spread_and_window() -> dict:
    """Verify: (1) prod vs fine (1.5x nodes) convergence of headline symmetric shape spreads,
    (2) exact permutation invariance of pairwise_spread_summary, (3) yukawa_r q_max cutoff
    independence (600/sigma vs 1200/sigma), and (4) window-cutoff sensitivity r_min in [0.1, 0.5] R_D."""
    finite6 = ["gauss", "exp_r", "exp_p", "supergauss_p", "compact_r", "yukawa_r"]
    rev_shapes = list(reversed(finite6))
    fine_conv = {}
    window_sens = {}
    for mname, slC in [("proton_tripole_s0", 3.0), ("pion_dipole_s0", 0.05), ("pion_dipole_s0", 0.3)]:
        mod = cs.MODELS[mname]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.005, 0.3, 22),
            np.linspace(0.3, 3.5, 55),
            np.linspace(3.5, 8.0, 28),
        ]))
        rs = r_Lam / mod.Lam
        r_lo, r_hi = 0.2 * mod.R_D, min(2.0 * mod.R_D, rs[-1])
        sig = slC * mod.lambda_C_bar
        p_prod, s_prod, p_fine, s_fine = {}, {}, {}, {}
        for sh in finite6:
            nP_p = 96 if sh == "compact_r" else (72 if sh in ("yukawa_r", "exp_r") else 56)
            nu_p = 56 if sh in ("yukawa_r", "exp_r") else 48
            _, _, _, _, p_prod[sh], s_prod[sh] = cs.compute_profiles_sph(rs, sig, mod, shape=sh, nP=nP_p, nu=nu_p, nq_base=140)
            _, _, _, _, p_fine[sh], s_fine[sh] = cs.compute_profiles_sph(
                rs, sig, mod, shape=sh, nP=int(nP_p * 1.5), nu=int(nu_p * 1.5), nq_base=210
            )
        sp_p = cs.pairwise_spread_summary(rs, p_prod, finite6, r_lo, r_hi)
        sp_p_rev = cs.pairwise_spread_summary(rs, p_prod, rev_shapes, r_lo, r_hi)
        assert sp_p["sym_max_norm_L2"] == sp_p_rev["sym_max_norm_L2"]
        assert sp_p["max_ordered_L2"] == sp_p_rev["max_ordered_L2"]
        sp_pf = cs.pairwise_spread_summary(rs, p_fine, finite6, r_lo, r_hi)
        sp_s = cs.pairwise_spread_summary(rs, s_prod, finite6, r_lo, r_hi)
        sp_sf = cs.pairwise_spread_summary(rs, s_fine, finite6, r_lo, r_hi)
        key = f"{mname}_slC_{slC}"
        fine_conv[key] = {
            "p_dmax_abs_diff": float(abs(sp_p["sym_max_norm_L2"] - sp_pf["sym_max_norm_L2"])),
            "p_dmin_abs_diff": float(abs(sp_p["max_ordered_L2"] - sp_pf["max_ordered_L2"])),
            "p_vs_gauss_abs_diff": float(abs(sp_p["max_vs_gauss_L2"] - sp_pf["max_vs_gauss_L2"])),
            "s_dmax_abs_diff": float(abs(sp_s["sym_max_norm_L2"] - sp_sf["sym_max_norm_L2"])),
            "s_dmin_abs_diff": float(abs(sp_s["max_ordered_L2"] - sp_sf["max_ordered_L2"])),
            "permutation_invariant": True,
        }
        window_sens[key] = {
            f"rmin_{rm:.1f}RD": {
                "p_dmax": float(cs.pairwise_spread_summary(rs, p_prod, finite6, rm * mod.R_D, r_hi)["sym_max_norm_L2"]),
                "s_dmax": float(cs.pairwise_spread_summary(rs, s_prod, finite6, rm * mod.R_D, r_hi)["sym_max_norm_L2"]),
            }
            for rm in (0.1, 0.2, 0.3, 0.5)
        }

    # Yukawa q_max cutoff independence (600/sigma vs 1200/sigma) on hadronic window
    yukawa_cutoff = {}
    for mname, slC in [("proton_tripole_s0", 3.0), ("pion_dipole_s0", 0.3)]:
        mod = cs.MODELS[mname]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.005, 0.3, 22),
            np.linspace(0.3, 3.5, 55),
            np.linspace(3.5, 8.0, 28),
        ]))
        rs = r_Lam / mod.Lam
        mask = (rs >= 0.2 * mod.R_D) & (rs <= min(2.0 * mod.R_D, rs[-1]))
        sig = slC * mod.lambda_C_bar
        _, _, _, _, p1, s1 = cs.compute_profiles_sph(rs, sig, mod, shape="yukawa_r", nP=72, nu=56, nq_base=140)
        qmax2 = max(80.0 * mod.Lam, 1200.0 / sig)
        q_lo = min(0.05 * mod.Lam, 0.05 / sig)
        qs2 = np.concatenate([np.linspace(0.0, q_lo, 14, endpoint=False), np.geomspace(q_lo, qmax2, 160)])
        Kp2, Ks2, _ = cs.compute_K_at_q(qs2, sig, mod, shape="yukawa_r", nP=72, nu=56)
        p2 = cs.filon_j0_j2_from_spline(qs2, Kp2, rs, ell=0)
        s2 = -cs.filon_j0_j2_from_spline(qs2, Ks2, rs, ell=2)
        pos = rs > 0.0
        rp = rs[pos]
        cQ = np.cos(qs2[-1] * rp) / (2.0 * math.pi**2 * rp * rp)
        p2[pos] += qs2[-1] * float(Kp2[-1]) * cQ
        s2[pos] += qs2[-1] * float(Ks2[-1]) * cQ
        yukawa_cutoff[f"{mname}_slC_{slC}"] = {
            "p_window_max_rel_diff": float(np.max(np.abs(p1[mask] - p2[mask])) / np.max(np.abs(p2[mask]))),
            "s_window_max_rel_diff": float(np.max(np.abs(s1[mask] - s2[mask])) / np.max(np.abs(s2[mask]))),
        }

    return {
        "fine_convergence": fine_conv,
        "window_cutoff_sensitivity": window_sens,
        "yukawa_qmax_600_vs_1200_over_sigma": yukawa_cutoff,
    }


def check_continuous_breit_minima_convergence() -> dict:
    """Verify momentum-quadrature (prod vs fine) and radial-grid continuum (exact window endpoints,
    601-point uniform grid) convergence at the continuous Breit-distance minimizers, plus exact
    R -> 0 shape-distance limits and non-Gaussian shape spot checks near the optimal Gaussian widths."""
    D = json.load(open(Path(__file__).resolve().parent / "data" / "results.json"))
    cmin = D["continuous_breit_minima"]
    targets = [
        ("proton_dipole_s0", "p_vs_BF_rel_L2"),
        ("proton_tripole_s0", "p_vs_BF_rel_L2"),
        ("proton_tripole_s0", "p_vs_BF_NR_L2"),
        ("proton_tripole_s0", "s_vs_BF_NR_L2"),
        ("proton_tripole_s0", "s_vs_BF_rel_L2"),
        ("proton_tripole_s12", "p_vs_BF_NR_L2"),
        ("proton_tripole_s12", "s_vs_BF_NR_L2"),
        ("pion_dp_s0", "p_vs_BF_rel_L2"),
        ("pion_dipole_s0", "p_vs_BF_rel_L2"),
        ("pion_tripole_s0", "p_vs_BF_rel_L2"),
        ("heavy_m10_tripole", "p_vs_BF_NR_L2"),
        ("heavy_m30_tripole", "p_vs_BF_NR_L2"),
    ]
    conv_checks = {}
    for mname, mkey in targets:
        mod = cs.MODELS[mname]
        entry = cmin[mname][mkey]
        sig = entry["sigma_GeVinv"]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        rs1 = r_Lam / mod.Lam
        r_lo, r_hi = 0.2 * mod.R_D, min(2.0 * mod.R_D, rs1[-1])
        rs_cont = np.unique(np.concatenate([np.array([0.0]), np.linspace(r_lo, r_hi, 601)]))
        _, _, _, _, p1, s1 = cs.compute_profiles_sph(rs1, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
        _, _, _, _, pf, sf = cs.compute_profiles_sph(rs1, sig, mod, shape="gauss", nP=72, nu=72, nq_base=180)
        _, _, _, _, pc, sc = cs.compute_profiles_sph(rs_cont, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
        is_p = mkey.startswith("p_")
        is_rel = "_rel_" in mkey
        f1, ff, fc = (p1, pf, pc) if is_p else (s1, sf, sc)
        if is_rel:
            g1 = cs.breit_rel_ps(rs1, mod)[0 if is_p else 1]
            gc = cs.breit_rel_ps(rs_cont, mod)[0 if is_p else 1]
        else:
            g1 = cs.breit_nr_ps(np.maximum(rs1, 1e-12), mod)[0 if is_p else 1]
            gc = cs.breit_nr_ps(np.maximum(rs_cont, 1e-12), mod)[0 if is_p else 1]
        v_prod = cs.profile_metrics(rs1, f1, g1, r_lo, r_hi)["rel_L2"]
        v_fine = cs.profile_metrics(rs1, ff, g1, r_lo, r_hi)["rel_L2"]
        v_cont = cs.profile_metrics(rs_cont, fc, gc, r_lo, r_hi)["rel_L2"]
        conv_checks[f"{mname}__{mkey}"] = {
            "sigma_over_lC_bar": entry["sigma_over_lC_bar"],
            "prod": float(v_prod),
            "fine_quad": float(v_fine),
            "abs_diff_quad": float(abs(v_prod - v_fine)),
            "continuum_r_grid": float(v_cont),
            "abs_diff_r_grid": float(abs(v_prod - v_cont)),
        }

    # Exact R -> 0 shape-distance limits confirming all interior shape minima strictly undercut sigma -> 0+
    r0_shape_limits = {}
    for mname, mod in cs.MODELS.items():
        if mod.n < 2:
            continue
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        rs = r_Lam / mod.Lam
        r_lo, r_hi = 0.2 * mod.R_D, min(2.0 * mod.R_D, rs[-1])
        p_nr, s_nr = cs.breit_nr_ps(np.maximum(rs, 1e-12), mod)
        p_rel, s_rel = cs.breit_rel_ps(rs, mod)
        p_r0, s_r0 = cs.r0_zamf_reg_ps(np.maximum(rs, 1e-12), mod, 1.0)
        r0_shape_limits[mname] = {
            "p_vs_BF_NR_shape_R0": float(cs.profile_metrics(rs, p_r0, p_nr, r_lo, r_hi)["shape_L2_opt"]),
            "p_vs_BF_rel_shape_R0": float(cs.profile_metrics(rs, p_r0, p_rel, r_lo, r_hi)["shape_L2_opt"]),
            "s_vs_BF_NR_shape_R0": float(cs.profile_metrics(rs, s_r0, s_nr, r_lo, r_hi)["shape_L2_opt"]),
            "s_vs_BF_rel_shape_R0": float(cs.profile_metrics(rs, s_r0, s_rel, r_lo, r_hi)["shape_L2_opt"]),
        }

    return {
        "quad_and_rgrid_convergence": conv_checks,
        "R0_shape_distance_limits": r0_shape_limits,
    }


def check_nongauss_continuous_breit_minima() -> dict:
    """Continuously minimize Breit-frame L2 distances over sigma in (0, R_D) for all 5 non-Gaussian
    finite-<R^2> packet shapes on proton_dipole_s0, proton_tripole_s0, and pion_dipole_s0."""
    shapes = ["exp_r", "exp_p", "supergauss_p", "compact_r", "yukawa_r"]
    out = {}
    for mname, slC_bounds in [
        ("proton_dipole_s0", (0.12, 1.5)),
        ("proton_tripole_s0", (0.15, 1.5)),
        ("pion_dipole_s0", (0.02, 0.568)),
    ]:
        mod = cs.MODELS[mname]
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        rs = r_Lam / mod.Lam
        r_lo, r_hi = 0.2 * mod.R_D, min(2.0 * mod.R_D, rs[-1])
        p_nr, s_nr = cs.breit_nr_ps(np.maximum(rs, 1e-12), mod)
        p_rel, s_rel = cs.breit_rel_ps(rs, mod)
        lo_l, hi_l = math.log(slC_bounds[0]), math.log(slC_bounds[1])
        sub = {}
        for sh in shapes:
            nP = 96 if sh == "compact_r" else (72 if sh in ("yukawa_r", "exp_r") else 48)
            nu = 56 if sh in ("yukawa_r", "exp_r") else 48
            cache: dict[float, dict] = {}

            def get_m(log_slC: float) -> dict:
                k = round(float(log_slC), 8)
                if k not in cache:
                    sig = math.exp(log_slC) * mod.lambda_C_bar
                    _, _, _, _, p, s = cs.compute_profiles_sph(rs, sig, mod, shape=sh, nP=nP, nu=nu, nq_base=120)
                    cache[k] = {
                        "p_vs_BF_NR_L2": float(cs.profile_metrics(rs, p, p_nr, r_lo, r_hi)["rel_L2"]),
                        "p_vs_BF_rel_L2": float(cs.profile_metrics(rs, p, p_rel, r_lo, r_hi)["rel_L2"]),
                        "s_vs_BF_NR_L2": float(cs.profile_metrics(rs, s, s_nr, r_lo, r_hi)["rel_L2"]),
                        "s_vs_BF_rel_L2": float(cs.profile_metrics(rs, s, s_rel, r_lo, r_hi)["rel_L2"]),
                    }
                return cache[k]

            sh_out = {}
            for mk in ("p_vs_BF_NR_L2", "p_vs_BF_rel_L2", "s_vs_BF_NR_L2", "s_vs_BF_rel_L2"):
                res = optimize.minimize_scalar(
                    lambda x: get_m(x)[mk],
                    bounds=(lo_l, hi_l),
                    method="bounded",
                    options={"xatol": 1e-3, "maxiter": 20},
                )
                sh_out[mk] = {
                    "min_value": float(res.fun),
                    "sigma_over_lC_bar": float(math.exp(res.x)),
                }
            sub[sh] = sh_out
        out[mname] = sub
    return out


def check_breit_window_sensitivity_and_plateaus() -> dict:
    """Verify: (1) window-cutoff sensitivity (r_min in [0.1, 0.5] R_D) of continuous Gaussian Breit
    lower bounds, (2) exact <5% and <10% Breit-plateau width brackets for heavy controls, and
    (3) continuous outer-node minima on (0, 0.5 R_D] for proton models."""
    D = json.load(open(Path(__file__).resolve().parent / "data" / "results.json"))
    cmin = D["continuous_breit_minima"]

    def build_rs(mod):
        r_Lam = np.unique(np.concatenate([
            np.array([0.0]),
            np.geomspace(0.002, 0.3, 30),
            np.linspace(0.3, 3.5, 65),
            np.linspace(3.5, 8.0, 37),
        ]))
        return r_Lam / mod.Lam

    win_sens = {}
    for mname, target in [
        ("proton_dipole_s0", "p_rel"),
        ("proton_tripole_s0", "p_rel"),
        ("proton_tripole_s0", "p_nr"),
        ("proton_tripole_s0", "s_rel"),
        ("proton_tripole_s12", "p_nr"),
        ("pion_dipole_s0", "p_rel"),
    ]:
        mod = cs.MODELS[mname]
        rs = build_rs(mod)
        p_nr, s_nr = cs.breit_nr_ps(np.maximum(rs, 1e-12), mod)
        p_rel, s_rel = cs.breit_rel_ps(rs, mod)
        r_hi = min(2.0 * mod.R_D, rs[-1])
        lo_b = math.log(0.05 if "pion" in mname else 0.15)
        hi_b = math.log(mod.R_D / mod.lambda_C_bar)
        sub = {}
        for rm in (0.1, 0.2, 0.3, 0.5):
            r_lo = rm * mod.R_D

            def obj(log_slC: float) -> float:
                sig = math.exp(log_slC) * mod.lambda_C_bar
                _, _, _, _, p, s = cs.compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
                if target == "p_rel":
                    return cs.profile_metrics(rs, p, p_rel, r_lo, r_hi)["rel_L2"]
                if target == "p_nr":
                    return cs.profile_metrics(rs, p, p_nr, r_lo, r_hi)["rel_L2"]
                return cs.profile_metrics(rs, s, s_rel, r_lo, r_hi)["rel_L2"]

            res = optimize.minimize_scalar(obj, bounds=(lo_b, hi_b), method="bounded", options={"xatol": 5e-4, "maxiter": 25})
            sub[f"rmin_{rm:.1f}RD"] = {"min_L2": float(res.fun), "sigma_over_lC_bar": float(math.exp(res.x))}
        win_sens[f"{mname}__{target}"] = sub

    plateaus = {}
    for mname in ("heavy_m10_tripole", "heavy_m30_tripole"):
        mod = cs.MODELS[mname]
        rs = build_rs(mod)
        p_nr, _ = cs.breit_nr_ps(np.maximum(rs, 1e-12), mod)
        r_lo, r_hi = 0.2 * mod.R_D, min(2.0 * mod.R_D, rs[-1])
        s_opt = cmin[mname]["p_vs_BF_NR_L2"]["sigma_over_lC_bar"]

        def err_p(slC: float) -> float:
            _, _, _, _, p, _ = cs.compute_profiles_sph(rs, slC * mod.lambda_C_bar, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            return cs.profile_metrics(rs, p, p_nr, r_lo, r_hi)["rel_L2"]

        p_sub = {}
        for thr, label in ((0.05, "lt_5pct"), (0.10, "lt_10pct")):
            if cmin[mname]["p_vs_BF_NR_L2"]["min_value"] < thr:
                lo = float(optimize.brentq(lambda x: err_p(x) - thr, 0.5, s_opt, xtol=1e-2))
                hi = float(optimize.brentq(lambda x: err_p(x) - thr, s_opt, mod.R_D / mod.lambda_C_bar * 0.5, xtol=1e-2))
                p_sub[label] = {
                    "sigma_over_lC_bar": [lo, hi],
                    "sigma_over_R_D": [lo * mod.lambda_C_bar / mod.R_D, hi * mod.lambda_C_bar / mod.R_D],
                }
        plateaus[mname] = p_sub

    outer_nodes = {}
    for mname in ("proton_tripole_s12", "proton_dipole_s0"):
        mod = cs.MODELS[mname]
        rs = build_rs(mod)

        def outer_nd(log_slC: float) -> float:
            sig = math.exp(log_slC) * mod.lambda_C_bar
            _, _, _, _, p, _ = cs.compute_profiles_sph(rs, sig, mod, shape="gauss", nP=48, nu=48, nq_base=120)
            return cs.find_node(rs, p, r_min=0.0)[-1] / mod.R_D

        res = optimize.minimize_scalar(outer_nd, bounds=(math.log(0.05), math.log(0.5)), method="bounded", options={"xatol": 5e-4})
        outer_nodes[mname] = {"min_outer_node_over_RD": float(res.fun), "sigma_over_lC_bar": float(math.exp(res.x))}

    return {
        "breit_window_cutoff_sensitivity": win_sens,
        "heavy_plateau_brackets_p_BF_NR": plateaus,
        "proton_continuous_outer_node_minima": outer_nodes,
    }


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
        "width_interval_convergence": check_width_interval_convergence(),
        "headline_shape_spread_checks": check_headline_shape_spread_and_window(),
        "continuous_breit_minima_checks": check_continuous_breit_minima_convergence(),
        "nongauss_continuous_breit_minima": check_nongauss_continuous_breit_minima(),
        "breit_window_and_plateau_checks": check_breit_window_sensitivity_and_plateaus(),
    }
    with open(OUT_FILE, "w") as f:
        json.dump(data, f, indent=1)
    print(json.dumps(data, indent=1))


if __name__ == "__main__":
    main()
