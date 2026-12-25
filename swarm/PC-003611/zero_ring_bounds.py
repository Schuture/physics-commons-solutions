#!/usr/bin/env python3
"""
Exact convex-optimization / Schur-complement bounds for focal intensity and
constrained zero-field-ring superoscillation (P ~ (k R_0)^{-4}), connected
rigorously to the full vector Maxwell concentration spectrum.

Computes and verifies:
  1. Exact symbolic rational prefactors S_max / (k R_0)^4 as explicit functions
     of u0 = sqrt(1 - NA^2) (power norm and amplitude norm) via SymPy Gram
     determinants, including exact NA = 1 values and exact small-NA asymptotics
     (NA^4 vs the NA^8 penalty for full vector E(r0, phi) = 0).
  2. High-precision (60-digit mpmath) finite-r0 global QP verification for
     r0 = 0.002 .. 2.0 across NA = 0.05, 0.25, 0.5, 0.8, 0.95, 1.0 and full 4pi
     (plus precision convergence in dps = 40, 60, 80).
  3. Exact physical power-cost prefactors P_min / (eps_0 |E(0)|^2) * k^2 / (2pi c).
  4. Comparison of full E(r0, phi) = 0 (exact m = +/-1 or m = 0 global optimum)
     against weaker E_x(r0, phi) = 0 (showing m = +/-3, +/-5, ... strictly lower
     power when E_y, E_z are unconstrained).
  5. Exact Mercer/RKHS spectral sum rule for focal intensity I_max^(0) and
     Slepian-mode projection of optimal zero-field-ring excitations beta_opt(r0)
     across disk radii a = 6 .. 50 (showing polynomial cost originates in
     interfering high-lambda_n Slepian modes, with residual power outside
     lambda_n > 0.5 decaying as O(1/a)).

Usage (single-threaded):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-003611/zero_ring_bounds.py
"""
import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import json
import time
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp
from numpy.polynomial.legendre import leggauss
from scipy.special import jv

OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def symbolic_prefactors():
    u, u0, NA_s = sp.symbols("u u0 NA", positive=True)
    s = sp.sqrt(1 - u ** 2)
    defs = [
        ("scalar", sp.Integer(1), [1 - u ** 2]),
        ("x_ringavg", (-1, u), [(-(1 - u ** 2), u * (1 - u ** 2))]),
        ("x_inplane", (-1, u), [(-(1 - u ** 2), u * (1 - u ** 2)),
                                (-(1 - u ** 2), -u * (1 - u ** 2))]),
        ("x_full", (-1, u), [(-(1 - u ** 2), u * (1 - u ** 2)),
                             (-(1 - u ** 2), -u * (1 - u ** 2)),
                             (0, 1 - u ** 2)]),
        ("z_only", s, [s * (1 - u ** 2)]),
        ("z_full", s, [s * (1 - u ** 2), u * s]),
    ]
    out = {}
    for norm_name, w in [("pow", sp.Integer(1)), ("amp", u)]:
        def ip(f, g):
            expr = sum(a * b for a, b in zip(f, g)) * w if isinstance(f, tuple) else f * g * w
            return sp.simplify(sp.integrate(expr, (u, u0, 1)))

        out[norm_name] = {}
        for name, f0, gs in defs:
            all_b = [f0] + gs
            sub_b = [f0] + gs[1:]
            G_all = sp.Matrix([[ip(a, b) for b in all_b] for a in all_b])
            G_sub = sp.Matrix([[ip(a, b) for b in sub_b] for a in sub_b])
            I0 = ip(f0, f0)
            sc = sp.factor(G_all.det() / (16 * I0 * G_sub.det()))
            na1_exact = sp.simplify(sc.subs(u0, 0))
            ser = sp.series(sc.subs(u0, sp.sqrt(1 - NA_s ** 2)), NA_s, 0, 10).removeO()
            ser_e = sp.expand(ser)
            c4 = sp.simplify(ser_e.coeff(NA_s, 4))
            c8 = sp.simplify(ser_e.coeff(NA_s, 8))
            # Physical unconstrained intensity factor I0_phys: eps0*|E(0)|^2 / P_in = (k^2/(2pi c)) * I0_phys
            if name.startswith("x_"):
                i0_phys = sp.factor(I0)  # already int (1+u^2) w du (matches 4/3 - u0 - u0^3/3)
            elif name.startswith("z_"):
                i0_phys = sp.factor(2 * I0)  # int 2(1-u^2) w du (matches 4/3 - 2u0 + 2u0^3/3)
            else:
                i0_phys = sp.factor(2 * I0)
            # Physical cost coeff C_P such that eps0 |E(0)|^2 / P_min ~ (k^2 / (2pi c)) * C_I * (kR0)^4
            c_i_na1 = sp.simplify(i0_phys.subs(u0, 0) * na1_exact)
            out[norm_name][name] = {
                "S_over_r0_4_exact_u0": str(sc),
                "S_over_r0_4_NA1_exact": str(na1_exact),
                "S_over_r0_4_NA1_float": float(na1_exact),
                "I0_phys_NA1_exact": str(sp.simplify(i0_phys.subs(u0, 0))),
                "I_phys_coeff_NA1_exact": str(c_i_na1),
                "I_phys_coeff_NA1_float": float(c_i_na1),
                "paraxial_NA4_coeff": str(c4),
                "paraxial_NA8_coeff": str(c8),
                "paraxial_NA8_float": float(c8),
            }
    return out


def solve_qp_mp(r0, NA, mode, norm="pow", is_4pi=False, dps=60):
    """Exact global optimum of min ||beta||^2 s.t. E_p(0)=1 and zero-ring constraints at rho=r0."""
    with mp.workdps(dps):
        u0 = mp.sqrt(1 - mp.mpf(NA) ** 2) if NA < 1.0 else mp.mpf(0)
        r0 = mp.mpf(r0)

        def ip(f, g):
            def integrand(u):
                s = mp.sqrt(1 - u ** 2)
                w = mp.mpf(1) if norm == "pow" else abs(u)
                fv, gv = f(u, s), g(u, s)
                if isinstance(fv, tuple):
                    return w * sum(a * b for a, b in zip(fv, gv))
                return w * fv * gv
            if is_4pi:
                return (mp.quad(integrand, [-1, -u0]) + mp.quad(integrand, [u0, 1])
                        if u0 > 0 else mp.quad(integrand, [-1, 1]))
            return mp.quad(integrand, [u0, 1])

        if mode == "scalar":
            funcs = [lambda u, s: mp.mpf(1), lambda u, s: mp.besselj(0, r0 * s)]
        elif mode == "x_ringavg":
            funcs = [lambda u, s: (-1, u),
                     lambda u, s: (-mp.besselj(0, r0 * s), u * mp.besselj(0, r0 * s))]
        elif mode == "x_inplane":
            funcs = [lambda u, s: (-1, u),
                     lambda u, s: (-mp.besselj(0, r0 * s), u * mp.besselj(0, r0 * s)),
                     lambda u, s: (-mp.besselj(2, r0 * s), -u * mp.besselj(2, r0 * s))]
        elif mode == "x_full":
            funcs = [lambda u, s: (-1, u),
                     lambda u, s: (-mp.besselj(0, r0 * s), u * mp.besselj(0, r0 * s)),
                     lambda u, s: (-mp.besselj(2, r0 * s), -u * mp.besselj(2, r0 * s)),
                     lambda u, s: (0, s * mp.besselj(1, r0 * s))]
        elif mode == "z_only":
            funcs = [lambda u, s: s, lambda u, s: s * mp.besselj(0, r0 * s)]
        elif mode == "z_full":
            funcs = [lambda u, s: s,
                     lambda u, s: s * mp.besselj(0, r0 * s),
                     lambda u, s: u * mp.besselj(1, r0 * s)]
        else:
            raise ValueError(mode)

        n = len(funcs)
        G = mp.matrix(n, n)
        for i in range(n):
            for j in range(i, n):
                val = ip(funcs[i], funcs[j])
                G[i, j] = val
                G[j, i] = val
        I0 = G[0, 0]
        S = mp.det(G) / (I0 * mp.det(G[1:, 1:]))
        return float(S), float(I0)


def ex_only_multimode(r0, NA=1.0, norm="pow", nmax_list=(0, 1, 2, 4, 7), Nq=160):
    """Test E_x(r0, phi) = 0 ONLY (E_y, E_z unconstrained) allowing odd azimuthal modes m = 1..2*nmax+1."""
    u0 = np.sqrt(1.0 - NA ** 2) if NA < 1.0 else 0.0
    xt, wt = leggauss(Nq)
    u = 0.5 * (1.0 - u0) * xt + 0.5 * (1.0 + u0)
    wu = 0.5 * (1.0 - u0) * wt
    s = np.sqrt(np.maximum(0.0, 1.0 - u ** 2))
    sa = np.sqrt(wu if norm == "pow" else wu * u)
    rows = []
    for nmax in nmax_list:
        nvars = (nmax + 1) * 2 * Nq
        ncons = nmax + 3
        F = np.zeros((ncons, nvars))
        F[0, :Nq] = -sa
        F[0, Nq:2 * Nq] = u * sa
        F[1, :Nq] = -jv(0, r0 * s) * sa
        F[1, Nq:2 * Nq] = u * jv(0, r0 * s) * sa
        for k in range(1, nmax + 2):
            c0 = (k - 1) * 2 * Nq
            F[1 + k, c0:c0 + Nq] = -jv(2 * k, r0 * s) * sa
            F[1 + k, c0 + Nq:c0 + 2 * Nq] = -u * jv(2 * k, r0 * s) * sa
            if k <= nmax:
                c1 = k * 2 * Nq
                F[1 + k, c1:c1 + Nq] = -jv(2 * k, r0 * s) * sa
                F[1 + k, c1 + Nq:c1 + 2 * Nq] = u * jv(2 * k, r0 * s) * sa
        # Orthonormalize rows via QR / SVD for stability at small r0
        # Use pseudoinverse via thin SVD of F^T: min ||w|| s.t. F w = e1
        G = F @ F.T
        I_max = 1.0 / float(np.linalg.solve(G, np.eye(ncons)[0])[0])
        I0 = float(np.sum(F[0] ** 2))
        rows.append({"max_m": 2 * nmax + 1, "S": I_max / I0, "S_over_r0_4": (I_max / I0) / r0 ** 4})
    return rows


def slepian_projection_study():
    """Project exact optimal x_full zero-ring beam onto disk Slepian modes u_n^(m=1)."""
    NA = 0.8
    th0 = np.arcsin(NA)
    rows_vs_a = []
    r0 = 0.1
    for a in [6.0, 12.0, 20.0, 35.0, 50.0]:
        Nq = int(1.6 * a) + 50
        xt, wt = leggauss(Nq)
        th = 0.5 * th0 * (xt + 1.0)
        wt = 0.5 * th0 * wt
        st, ct = np.sin(th), np.cos(th)
        sa = np.sqrt(wt * st)
        xr, wr = leggauss(Nq)
        rho = 0.5 * a * (xr + 1.0)
        wr = 0.5 * a * wr
        sr = np.sqrt(rho * wr)
        arg = np.outer(rho, st)
        inv_s2 = 1.0 / np.sqrt(2.0)
        B = np.empty((3 * Nq, 2 * Nq))
        B[:Nq, :Nq] = -inv_s2 * (sr[:, None] * jv(0, arg)) * sa[None, :]
        B[Nq:2 * Nq, :Nq] = -inv_s2 * (sr[:, None] * jv(2, arg)) * sa[None, :]
        B[2 * Nq:, :Nq] = 0.0
        B[:Nq, Nq:] = inv_s2 * (sr[:, None] * jv(0, arg)) * (ct * sa)[None, :]
        B[Nq:2 * Nq, Nq:] = -inv_s2 * (sr[:, None] * jv(2, arg)) * (ct * sa)[None, :]
        B[2 * Nq:, Nq:] = (sr[:, None] * jv(1, arg)) * (st * sa)[None, :]
        U, sv, Vt = np.linalg.svd(B, full_matrices=False)
        lams = sv ** 2

        F = np.zeros((4, 2 * Nq))
        F[0, :Nq] = -sa; F[0, Nq:] = ct * sa
        F[1, :Nq] = -jv(0, r0 * st) * sa; F[1, Nq:] = ct * jv(0, r0 * st) * sa
        F[2, :Nq] = -jv(2, r0 * st) * sa; F[2, Nq:] = -ct * jv(2, r0 * st) * sa
        F[3, Nq:] = st * jv(1, r0 * st) * sa
        w_opt = F.T @ np.linalg.solve(F @ F.T, np.array([1.0, 0.0, 0.0, 0.0]))
        w_opt /= np.linalg.norm(w_opt)
        pw = (Vt @ w_opt) ** 2

        f0_pow = float(np.sum((Vt @ (F[0] / np.linalg.norm(F[0]))) ** 2))
        f0_in_099 = float(np.sum(((Vt @ (F[0] / np.linalg.norm(F[0]))) ** 2)[lams > 0.99]))
        rows_vs_a.append({
            "a": a, "r0": r0,
            "N_gt_099": int(np.sum(lams > 0.99)),
            "N_gt_05": int(np.sum(lams > 0.5)),
            "pow_gt_099": float(np.sum(pw[lams > 0.99])),
            "pow_gt_05": float(np.sum(pw[lams > 0.5])),
            "pow_gt_1e-6": float(np.sum(pw[lams > 1e-6])),
            "res_below_05_times_a": float(np.sum(pw[lams < 0.5]) * a),
            "mean_lambda": float(np.sum(pw * lams)),
            "unconstrained_f0_pow_gt_099": f0_in_099,
            "f0_completeness": f0_pow,
        })

    # Also scan r0 at fixed a = 20, NA = 0.8
    a = 20.0
    Nq = 90
    xt, wt = leggauss(Nq)
    th = 0.5 * th0 * (xt + 1.0); wt = 0.5 * th0 * wt
    st, ct = np.sin(th), np.cos(th); sa = np.sqrt(wt * st)
    xr, wr = leggauss(Nq)
    rho = 0.5 * a * (xr + 1.0); wr = 0.5 * a * wr; sr = np.sqrt(rho * wr)
    arg = np.outer(rho, st); inv_s2 = 1.0 / np.sqrt(2.0)
    B = np.empty((3 * Nq, 2 * Nq))
    B[:Nq, :Nq] = -inv_s2 * (sr[:, None] * jv(0, arg)) * sa[None, :]
    B[Nq:2 * Nq, :Nq] = -inv_s2 * (sr[:, None] * jv(2, arg)) * sa[None, :]
    B[2 * Nq:, :Nq] = 0.0
    B[:Nq, Nq:] = inv_s2 * (sr[:, None] * jv(0, arg)) * (ct * sa)[None, :]
    B[Nq:2 * Nq, Nq:] = -inv_s2 * (sr[:, None] * jv(2, arg)) * (ct * sa)[None, :]
    B[2 * Nq:, Nq:] = (sr[:, None] * jv(1, arg)) * (st * sa)[None, :]
    _, sv, Vt = np.linalg.svd(B, full_matrices=False)
    lams = sv ** 2
    rows_vs_r0 = []
    for r0 in [0.05, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0]:
        F = np.zeros((4, 2 * Nq))
        F[0, :Nq] = -sa; F[0, Nq:] = ct * sa
        F[1, :Nq] = -jv(0, r0 * st) * sa; F[1, Nq:] = ct * jv(0, r0 * st) * sa
        F[2, :Nq] = -jv(2, r0 * st) * sa; F[2, Nq:] = -ct * jv(2, r0 * st) * sa
        F[3, Nq:] = st * jv(1, r0 * st) * sa
        w_opt = F.T @ np.linalg.solve(F @ F.T, np.array([1.0, 0.0, 0.0, 0.0]))
        w_opt /= np.linalg.norm(w_opt)
        coeffs = Vt @ w_opt
        pw = coeffs ** 2
        amp_full = float(F[0] @ w_opt)
        amp_half = float(F[0] @ (Vt[lams > 0.5].T @ coeffs[lams > 0.5]))
        rows_vs_r0.append({
            "r0": r0, "r0_over_lambda": float(r0 / (2.0 * np.pi)),
            "pow_gt_099": float(np.sum(pw[lams > 0.99])),
            "pow_gt_05": float(np.sum(pw[lams > 0.5])),
            "pow_gt_1e-6": float(np.sum(pw[lams > 1e-6])),
            "mean_lambda": float(np.sum(pw * lams)),
            "E0_trunc_over_E0": float(amp_half / amp_full),
        })
    return {"vs_a_at_r0_0.1": rows_vs_a, "vs_r0_at_a_20": rows_vs_r0}


def main():
    t0 = time.time()
    res = {}

    print("1. Symbolic exact rational prefactors...")
    sym = symbolic_prefactors()
    res["symbolic_prefactors"] = sym

    print("2. High-precision (mpmath) finite-r0 & NA verification...")
    na1_verify = []
    for norm in ("pow", "amp"):
        for mode in ("scalar", "x_ringavg", "x_inplane", "x_full", "z_only", "z_full"):
            ex = sym[norm][mode]["S_over_r0_4_NA1_float"]
            S01, I0 = solve_qp_mp(0.01, 1.0, mode, norm, False, dps=60)
            S002, _ = solve_qp_mp(0.002, 1.0, mode, norm, False, dps=80)
            na1_verify.append({
                "norm": norm, "mode": mode, "exact": ex,
                "exact_str": sym[norm][mode]["S_over_r0_4_NA1_exact"],
                "S_r0_001_scaled": S01 / 0.01 ** 4,
                "rel_err_001": abs(S01 / 0.01 ** 4 - ex) / ex,
                "S_r0_0002_scaled": S002 / 0.002 ** 4,
                "rel_err_0002": abs(S002 / 0.002 ** 4 - ex) / ex,
            })
    res["mpmath_na1_verification"] = na1_verify

    # Precision convergence check (dps = 40, 60, 80) for hardest case x_full, r0 = 0.002, NA = 1.0
    dps_conv = []
    for dps in (40, 60, 80):
        S, _ = solve_qp_mp(0.002, 1.0, "x_full", "pow", False, dps=dps)
        dps_conv.append({"dps": dps, "S_over_r0_4": S / 0.002 ** 4})
    res["mpmath_dps_convergence"] = dps_conv

    # NA sweep (including NA^8 verification at NA=0.05!)
    na_sweep = []
    for mode in ("scalar", "x_ringavg", "x_inplane", "x_full", "z_only", "z_full"):
        row = {"mode": mode, "entries": []}
        for NA in (1.0, 0.95, 0.8, 0.5, 0.25, 0.05):
            r0 = 0.005 if NA >= 0.25 else 0.002
            dps = 60 if NA >= 0.25 else 80
            S, _ = solve_qp_mp(r0, NA, mode, "pow", False, dps=dps)
            row["entries"].append({
                "NA": NA, "r0": r0,
                "S_over_r0_4": S / r0 ** 4,
                "S_over_r0_4_NA4": S / (r0 ** 4 * NA ** 4),
                "S_over_r0_4_NA8": S / (r0 ** 4 * NA ** 8),
            })
        na_sweep.append(row)
    res["na_sweep_pow"] = na_sweep

    # Finite-r0 Strehl curves (NA=1.0, pow, r0 = 0.1 .. 3.0)
    r0_curves = []
    for r0 in (0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        entry = {"r0": r0, "r0_over_lambda": r0 / (2.0 * np.pi)}
        for mode in ("scalar", "x_ringavg", "x_inplane", "x_full", "z_only", "z_full"):
            S, _ = solve_qp_mp(r0, 1.0, mode, "pow", False, dps=50)
            entry[mode] = S
        r0_curves.append(entry)
    res["finite_r0_curves_na1_pow"] = r0_curves

    # Full 4pi verification (parity decoupling!)
    fourpi = []
    for mode in ("scalar", "x_ringavg", "x_inplane", "x_full", "z_only", "z_full"):
        S, _ = solve_qp_mp(0.01, 1.0, mode, "pow", True, dps=60)
        fourpi.append({"mode": mode, "S_over_r0_4_r0_001": S / 0.01 ** 4})
    res["fourpi_verification_pow"] = fourpi

    print("3. E_x(r0, phi) = 0 only: multi-azimuthal mode check (m = 1..15)...")
    res["ex_only_multimode"] = {
        "r0_0.5_NA1_pow": ex_only_multimode(0.5, 1.0, "pow", (0, 1, 2, 4, 7), Nq=160),
        "r0_1.0_NA1_pow": ex_only_multimode(1.0, 1.0, "pow", (0, 1, 2, 4, 7), Nq=160),
    }

    print("4. Slepian-mode projection of optimal zero-field-ring excitation...")
    res["slepian_projection"] = slepian_projection_study()

    res["runtime_sec"] = time.time() - t0
    out_path = OUT_DIR / "zero_ring_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Done in {res['runtime_sec']:.2f}s -> {out_path}")

    print("\n--- KEY CHECKS ---")
    for r in na1_verify:
        if r["norm"] == "pow" or r["mode"] in ("x_ringavg", "x_full", "z_full"):
            print(f"  {r['norm']} {r['mode']:10s}: exact={r['exact_str']:12s} ({r['exact']:.8f}), rel_err(r0=0.002)={r['rel_err_0002']:.2e}")
    print("  NA=0.05 x_full / NA^8:", na_sweep[3]["entries"][-1]["S_over_r0_4_NA8"], "vs", sym["pow"]["x_full"]["paraxial_NA8_float"])
    print("  NA=0.05 z_full / NA^8:", na_sweep[5]["entries"][-1]["S_over_r0_4_NA8"], "vs", sym["pow"]["z_full"]["paraxial_NA8_float"])
    print("  4pi x_full vs x_inplane:", fourpi[3]["S_over_r0_4_r0_001"], "vs", fourpi[2]["S_over_r0_4_r0_001"])
    print("  E_x only r0=0.5 (max_m=1..15):", [(r["max_m"], round(r["S_over_r0_4"], 6)) for r in res["ex_only_multimode"]["r0_0.5_NA1_pow"]])
    print("  Slepian proj pow(>0.5) a=6..50:", [(r["a"], round(r["pow_gt_05"], 4)) for r in res["slepian_projection"]["vs_a_at_r0_0.1"]])


if __name__ == "__main__":
    main()
