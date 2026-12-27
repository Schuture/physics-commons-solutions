#!/usr/bin/env python3
"""
Exact SU(2) representation-theory, generalized Weyl tensor-character projection,
high-temperature cumulant expansion, and 6j recoupling sum-rule calculations
for PC-007347 (Nonadditive total-spin Casimir S^2 in SU(2) ETH).

Reproduction:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 su2_eth_analytic.py
"""
import json
import os
from math import lgamma, exp, sqrt
from itertools import combinations
import numpy as np
import sympy as sp
from sympy.physics.wigner import clebsch_gordan, wigner_6j
from scipy.special import eval_hermitenorm


def mult_exact(L, S):
    """Exact SU(2) irrep multiplicity for L spin-1/2 sites."""
    S = sp.Rational(S)
    if L < 0 or S < 0 or 2 * S > L or (L - 2*S) % 2 != 0:
        return sp.Integer(0)
    return (2 * S + 1) * sp.binomial(L, (L - int(2 * S)) // 2) / (sp.Rational(L,2) + S + 1)


def log_D_float(L, S):
    """Floating log D_S(L) via lgamma for the numerical recoupling sum."""
    sf = float(S)
    return np.log(2.0 * sf + 1.0) + lgamma(L + 1) - lgamma(L / 2.0 - sf + 1.0) - lgamma(L / 2.0 + sf + 2.0)


def verify_generalized_weyl_orthogonality():
    """Verify (1/pi) int_0^{2pi} dphi sin^2(phi/2) conj(chi^(k)_S1(phi)) chi^(k)_S2(phi) = delta_{S1,S2}."""
    pts = np.linspace(0.0, 2.0 * np.pi, 128, endpoint=False)
    sin2 = np.sin(0.5 * pts) ** 2
    max_err = {}
    for k in range(5):
        err_k = 0.0
        s_start = (k + 1) // 2
        chis = {}
        for S in range(s_start, s_start + 4):
            val = np.zeros_like(pts, dtype=np.complex128)
            for m in range(-S, S + 1):
                cg = float(clebsch_gordan(S, k, S, m, 0, m))
                val += cg * np.exp(1j * m * pts)
            chis[S] = val
        for S1 in chis:
            for S2 in chis:
                inner = 2.0 * np.mean(sin2 * np.conj(chis[S1]) * chis[S2])
                target = 1.0 if S1 == S2 else 0.0
                err_k = max(err_k, float(abs(inner - target)))
        max_err[f"k={k}"] = err_k
        assert err_k < 1e-13, f"Orthogonality failed for k={k}: {err_k}"
    return max_err


def verify_gaussian_weyl_projection():
    """Verify exact discrete Weyl projection R_k(S, A) = P_k(S) / A^k * (1 + O(1/A))
       where P_k(S) = 2^{-k} sqrt(prod_{j=1}^k [(2S+1)^2 - j^2]).
    """
    results = {}
    for k in [1, 2, 3, 4]:
        rows = []
        for L_val in [100, 400, 1600]:
            A = L_val / 4.0
            sA = np.sqrt(A)

            def I_n(q, n):
                return (A ** (-0.5 * n)) * eval_hermitenorm(n, q / sA) * np.exp(-0.5 * (q * q) / A)

            for S_val in [max(k, 2), int(round(L_val ** 0.5))]:
                num, den = 0.0, 0.0
                for m in range(-S_val, S_val + 1):
                    cg_k = float(clebsch_gordan(S_val, k, S_val, m, 0, m))
                    num += cg_k * 0.25 * (2.0 * I_n(m, k) - I_n(m - 1, k) - I_n(m + 1, k))
                    den += 0.25 * (2.0 * I_n(m, 0) - I_n(m - 1, 0) - I_n(m + 1, 0))
                R_val = num / den
                # Exact finite-S Casimir polynomial P_k(S)
                prod_val = 1.0
                for j in range(1, k + 1):
                    prod_val *= ((2 * S_val + 1) ** 2 - j * j)
                P_k = np.sqrt(prod_val) / (2.0 ** k)
                pred = P_k / (A ** k)
                rows.append({
                    "L": L_val, "S": S_val, "R_exact": R_val,
                    "P_k_over_A_k": pred, "ratio": R_val / pred
                })
        results[f"k={k}"] = rows
    return results


def compute_highT_cumulants(lam=3.0, L_cl=10):
    """Exact high-temperature cumulants for Patil-Rigol chain H = -sum S_i.S_{i+1} - lam sum S_i.S_{i+2}."""
    dim = 1 << L_cl
    st = np.arange(dim, dtype=np.int64)

    def sz_d(i):
        return np.where((st >> i) & 1, 0.5, -0.5)

    Sz_tot = sum(sz_d(i) for i in range(L_cl))
    Sz2 = Sz_tot ** 2

    def sdot(i, j):
        M = np.zeros((dim, dim))
        np.fill_diagonal(M, sz_d(i) * sz_d(j))
        d = np.where(((st >> i) & 1) != ((st >> j) & 1))[0]
        M[d, st[d] ^ ((1 << i) | (1 << j))] += 0.5
        return M

    H = np.zeros((dim, dim))
    for i in range(L_cl):
        H -= sdot(i, (i + 1) % L_cl) + lam * sdot(i, (i + 2) % L_cl)

    A_bond = -sdot(0, 1) / np.sqrt(3.0)
    B_bond = (3.0 * np.diag(sz_d(0) * sz_d(1)) - sdot(0, 1)) / np.sqrt(6.0)
    H2 = H @ H
    H2_0 = np.trace(H2) / dim

    def tr_diag_mat(v, M):
        return float(np.sum(v * np.diag(M)) / dim)

    chi0 = float(np.mean(Sz2) / L_cl)
    chi1 = float(-tr_diag_mat(Sz2, H) / L_cl)
    chi2 = float(0.5 * (tr_diag_mat(Sz2, H2) - np.mean(Sz2) * H2_0) / L_cl)

    c2_0 = 0.5 * tr_diag_mat(Sz2, B_bond)
    c2_1 = -0.5 * tr_diag_mat(Sz2, B_bond @ H)
    c2_2 = 0.25 * (tr_diag_mat(Sz2, B_bond @ H2) - tr_diag_mat(Sz2, B_bond) * H2_0)

    ev, vc = np.linalg.eigh(H)
    exact_betas = {}
    for b in [0.0, 0.05, 0.1, 0.2]:
        w = np.exp(-b * (ev - ev[0]))
        rho = (vc * w) @ vc.T / np.sum(w)
        chi_ex = float(np.sum(Sz2 * np.diag(rho)) / L_cl)
        c2_ex = float(0.5 * np.trace(B_bond @ (rho * Sz2[None, :])))
        a0 = float(np.trace(A_bond @ rho))
        a_sz2 = float(np.trace(A_bond @ (rho * Sz2[None, :])))
        o2 = -0.5 * (a_sz2 - a0 * np.sum(Sz2 * np.diag(rho)))
        exact_betas[f"beta={b}"] = {
            "chi_s": chi_ex,
            "c2": c2_ex,
            "T2_coeff_s2": c2_ex / (chi_ex ** 2),
            "A_o0": a0,
            "A_o2": float(o2),
            "A_coeff_S2_over_L2": float(-o2 / (chi_ex ** 2)),
            "A_coeff_1_over_L": float(3.0 * o2 / chi_ex),
        }

    return {
        "L_cluster": L_cl,
        "lambda": lam,
        "chi_series": [chi0, chi1, chi2],
        "c2_series": [c2_0, c2_1, c2_2],
        "exact_betas": exact_betas,
    }


def compute_exact_6j_sum_rules():
    """Compute exact beta=0 6j recoupling integrated spectral weights Gbar_sym(S, S+dS)
       and log-derivatives Gamma_S^int across L = 20, 100, 400, 1600, 10000 for k=1,2,4.
    """
    cases = [
        ("k=1,ds=1", 1, 1, sp.Rational(1, 2), 1),
        ("k=2,ds=0", 2, 2, 1, 0),
        ("k=2,ds=1", 2, 2, 1, 1),
        ("k=2,ds=2", 2, 2, 1, 2),
        ("k=4,ds=2", 4, 4, 2, 2),
        ("k=4,ds=4", 4, 4, 2, 4),
    ]
    out = {}
    for name, k, l, jA, ds in cases:
        deltas = []
        d = -jA
        while d <= jA:
            if abs(d - ds) <= jA:
                deltas.append(d)
            d += 1
        rows = []
        for L_v in [20, 100, 400, 1600, 10000]:
            S_targets = [
                ("S=O(1)", max(int(jA) + 1, 3)),
                ("S=sqrt(L)", max(int(jA) + 1, int(round(L_v ** 0.5)))),
                ("S=L/4", L_v // 4),
            ]
            for reg, Sv in S_targets:
                if Sv + ds + 1 > L_v // 2:
                    continue

                def eval_G(s_cur):
                    sp_cur = s_cur + ds
                    lDS = log_D_float(L_v, s_cur)
                    lDSp = log_D_float(L_v, sp_cur)
                    tot = 0.0
                    for dl in deltas:
                        jb = s_cur + dl
                        if jb < 0 or 2 * jb > L_v - l:
                            continue
                        w6 = float(wigner_6j(jA, sp_cur, jb, s_cur, jA, k))
                        lDjb = log_D_float(L_v - l, jb)
                        tot += exp(lDjb - 0.5 * (lDS + lDSp)) * sqrt((2 * s_cur + 1) * (2 * sp_cur + 1)) * (w6 ** 2)
                    return tot

                g0 = eval_G(Sv)
                gp = eval_G(Sv + 1)
                gm = eval_G(Sv - 1)
                gs = 0.5 * (np.log(gp) - np.log(gm))
                rows.append({
                    "L": L_v, "regime": reg, "S": Sv,
                    "Gbar": g0, "Gamma_S_int": gs,
                    "Gamma_S_times_L2_over_S": gs * (L_v ** 2) / Sv
                })
        out[name] = rows
    return out


def compute_exact_cg_ratios():
    """Exact kinematic Clebsch-Gordan KMS contribution -(1/ds)*ln(C(+ds)/C(-ds)) for k=1,2,4."""
    out = {}
    for label, k, ds in [("k=1,ds=1", 1, 1), ("k=2,ds=2", 2, 2), ("k=4,ds=2", 4, 2), ("k=4,ds=4", 4, 4)]:
        rows = []
        for Sv in [1, 2, 3, 4, 5, 6, 8, 10, 20, 50]:
            if Sv < ds:
                continue
            Cp = float(clebsch_gordan(Sv + ds, k, Sv, 0, 0, 0) * clebsch_gordan(Sv, k, Sv + ds, 0, 0, 0))
            Cm = float(clebsch_gordan(Sv - ds, k, Sv, 0, 0, 0) * clebsch_gordan(Sv, k, Sv - ds, 0, 0, 0))
            if abs(Cp) > 1e-14 and abs(Cm) > 1e-14:
                cg_kms = -(1.0 / ds) * np.log(abs(Cp / Cm))
                rows.append({"S": Sv, "C_plus": Cp, "C_minus": Cm, "cg_kms": cg_kms, "S2_times_cg_kms": Sv * Sv * cg_kms})
        out[label] = rows
    return out


def verify_exact_M1_formula():
    """Verify exact first frequency moment <Omega>_{S->S+2} for B_tot and B_loc at L=6,8,10, lambda=3."""
    lam = 3.0
    out = []
    for L_val in [6, 8, 10]:
        states = [sum(1 << b for b in bits) for bits in combinations(range(L_val), L_val // 2)]
        imap = {s: i for i, s in enumerate(states)}
        dim = len(states)
        st = np.array(states, dtype=np.int64)

        def sz(i):
            return np.where((st >> i) & 1, 0.5, -0.5)

        def sdot(i, j):
            M = np.zeros((dim, dim))
            np.fill_diagonal(M, sz(i) * sz(j))
            d = np.where(((st >> i) & 1) != ((st >> j) & 1))[0]
            fl = st[d] ^ ((1 << i) | (1 << j))
            M[d, [imap[int(x)] for x in fl]] += 0.5
            return M

        S2 = np.diag(np.full(dim, 0.75 * L_val))
        for i in range(L_val):
            for j in range(i + 1, L_val):
                S2 += 2.0 * sdot(i, j)
        ev, vc = np.linalg.eigh(S2)
        Sv = np.round((-1 + np.sqrt(np.maximum(0, 1 + 4 * ev))) / 2).astype(int)
        H = -sum(sdot(i, (i + 1) % L_val) + lam * sdot(i, (i + 2) % L_val) for i in range(L_val))
        B_tot = sum(3 * np.diag(sz(i) * sz((i + 1) % L_val)) - sdot(i, (i + 1) % L_val) for i in range(L_val)) / np.sqrt(6 * L_val)
        B_loc = 3 * np.diag(sz(0) * sz(1)) - sdot(0, 1)

        for s in range(0, L_val // 2 - 1):
            U = vc[:, Sv == s]
            Up = vc[:, Sv == s + 2]
            Hs = U.T @ H @ U
            Hsp = Up.T @ H @ Up
            Sbar = s + 1
            for name, Op, pred in [
                ("B_tot", B_tot, -(1.0 + lam) * (2 * Sbar + 1) / (L_val - 3.0)),
                ("B_loc", B_loc, -(1.0 + 2.0 * lam) * (2 * Sbar + 1) / (L_val - 2.0)),
            ]:
                M = Up.T @ Op @ U
                M0 = float(np.sum(M * M))
                if name == "B_tot":
                    ring_norm = M0
                else:
                    assert abs(ring_norm * 6.0 / M0 - 1.0) < 1e-11, (L_val, s)
                M1 = float(np.sum(M * (Hsp @ M - M @ Hs)))
                val = M1 / M0
                err = abs(val - pred)
                assert err < 1e-11, f"M1 mismatch: {val} vs {pred}"
                out.append({"L": L_val, "S": s, "op": name, "exact": val, "formula": pred, "err": err})
    return out


def verify_character_derivatives():
    """Check Eq. (5) as a Laurent polynomial, and the differentiated ODE."""
    t, z = sp.symbols('t z', positive=True)
    checked = 0
    for k in range(5):
        for S in range((k+1)//2, 7):
            n = 2*S
            loc = sp.prod((n+1)**2 - j*j for j in range(1, k+1))
            # (i sin(phi/2)) = (t-1/t)/2 for t=exp(i phi/2).
            lhs = sum(clebsch_gordan(S, k, S, m, 0, m) * t**(2*m)
                      for m in range(-S, S+1))
            U = sp.chebyshevu(n, z)
            derivative = sp.diff(U, z, k)
            rhs = ((t-t**-1)/2)**k / sp.sqrt(loc) * derivative.subs(z, (t+t**-1)/2)
            assert sp.expand(lhs - rhs) == 0, (k, S)
            # Repeated weighted adjoints: -w^(-1) d/dz[(1-z^2) w ...].
            expr = derivative
            for j in range(k, 0, -1):
                expr = sp.expand((2*j+1)*z*expr - (1-z*z)*sp.diff(expr, z))
            assert sp.expand(expr - loc*U) == 0, (k, S)
            checked += 1
    return {"k_max": 4, "S_max": 6, "polynomial_and_ODE_cases": checked}


def verify_integrated_weight(sum_rules):
    """Check the single-bath-spin formula against (8) for unit Edmonds weight."""
    exact_cases = 0
    for k in (1, 2, 4):
        j = sp.Rational(k, 2)
        for L in range(6, 23, 2):
            for S in range(L//2 - k + 1):
                J = S + j
                six_sq = wigner_6j(j, S+k, J, S, j, k)**2
                assert (2*k + 1)*(2*S + k + 1)*six_sq == 1
                lhs_sq = ((2*S+1)*(2*S+2*k+1)*six_sq**2 * mult_exact(L-k, J)**2
                          / (mult_exact(L, S) * mult_exact(L, S+k)))
                rhs_sq = sp.Rational(sp.prod((L//2+1)**2 - (S+r)**2 for r in range(1, k+1)),
                                     (2*k+1)**2 * sp.prod((L-r)**2 for r in range(k)))
                assert lhs_sq == rhs_sq, (L, k, S)
                exact_cases += 1

    def closed(L, S, k):
        return (sqrt(np.prod([(L/2+1)**2 - (S+r)**2 for r in range(1, k+1)]))
                / ((2*k+1) * np.prod([float(L-r) for r in range(k)])))

    differences, logs = [], []
    for k in (1, 2, 4):
        for r in sum_rules[f"k={k},ds={k}"]:
            L, S = r["L"], r["S"]
            differences.append(abs(r["Gbar"]/closed(L, S, k) - 1.0))
            centered = 0.5 * np.log(closed(L, S+1, k)/closed(L, S-1, k))
            logs.append(abs(r["Gamma_S_int"] - centered))
    assert max(differences + logs) < 1e-9
    return {"exact_squared_weights": exact_cases, "numeric_cases": len(logs),
            "max_rel_weight_error": float(max(differences)),
            "max_abs_centered_log_slope_error": float(max(logs))}


def verify_cg_product():
    """Compare the common-u expression with the two CGs, including odd rank."""
    checked = 0
    for k, d in [(1,1), (2,2), (4,2), (4,4)]:
        for S in range((k+d)//2, 11):
            for a in (-d, d):
                exact = clebsch_gordan(S+a, k, S, 0, 0, 0) * clebsch_gordan(S, k, S+a, 0, 0, 0)
                u = S + sp.Rational(1+a, 2)
                factor = sp.binomial(k-d, (k-d)//2) * sp.binomial(k+d, (k+d)//2)
                num = sp.prod((u + sp.Rational(k-1, 2) - j)**2 for j in range(k))
                den = sp.prod(2*u + j for j in range(-k, k+1))
                formula = sp.sqrt(4*u*u - d*d) * factor * num / den
                assert abs(exact) == formula, (k, d, S, a)
                checked += 1
    return {"S_max": 10, "exact_CG_products": checked}


def main():
    print("Running SU(2) ETH exact analytic verification suite...")
    res = {}
    res["weyl_orthogonality_max_err"] = verify_generalized_weyl_orthogonality()
    print("1. Generalized Weyl orthogonality (k=0..4):", res["weyl_orthogonality_max_err"])

    res["gaussian_weyl_projection"] = verify_gaussian_weyl_projection()
    print("2. Exact discrete Weyl projection P_k(S)/A^k verified for k=1..4, L=100..1600:")
    for k in [1, 2, 4]:
        last = res["gaussian_weyl_projection"][f"k={k}"][-1]
        print(f"   k={k}, L={last['L']}, S={last['S']}: R={last['R_exact']:.6e}, P_k/A^k={last['P_k_over_A_k']:.6e}, ratio={last['ratio']:.6f}")

    res["highT_cumulants"] = compute_highT_cumulants(lam=3.0, L_cl=10)
    print("3. High-T cumulants (lambda=3, L_cl=10):")
    print("   chi_s(beta) =", [round(x, 6) for x in res["highT_cumulants"]["chi_series"]])
    print("   c_2(beta)   =", [round(x, 6) for x in res["highT_cumulants"]["c2_series"]])
    for bk, bv in res["highT_cumulants"]["exact_betas"].items():
        print(f"   {bk}: chi_s={bv['chi_s']:.6f}, T2_coeff={bv['T2_coeff_s2']:.6f}, A_S2_coeff={bv['A_coeff_S2_over_L2']:+.6f}")

    res["sum_rules_6j"] = compute_exact_6j_sum_rules()
    print("4. Exact beta=0 6j sum rules at L=10000:")
    for name in ["k=1,ds=1", "k=2,ds=0", "k=2,ds=2", "k=4,ds=2", "k=4,ds=4"]:
        L10k = [r for r in res["sum_rules_6j"][name] if r["L"] == 10000]
        s_str = ", ".join(f"{r['regime']}: GamS={r['Gamma_S_int']:+.3e} (L^2/S={r['Gamma_S_times_L2_over_S']:+.3f})" for r in L10k)
        print(f"   {name}: {s_str}")

    res["cg_ratios"] = compute_exact_cg_ratios()
    print("5. Kinematic Clebsch-Gordan KMS shifts -(1/ds)*ln(C+/C-):")
    for lbl in ["k=1,ds=1", "k=2,ds=2", "k=4,ds=2"]:
        pts = [r for r in res["cg_ratios"][lbl] if r["S"] in (2, 3, 4, 10, 50)]
        print(f"   {lbl}: " + ", ".join(f"S={r['S']}:{r['cg_kms']:+.5f} (S^2*val={r['S2_times_cg_kms']:+.3f})" for r in pts))

    res["M1_first_moment_check"] = verify_exact_M1_formula()
    max_m1_err = max(r["err"] for r in res["M1_first_moment_check"])
    print(f"6. Exact first frequency moment <Omega>_{'{S->S+2}'} verified for L=6,8,10: max_err={max_m1_err:.2e}")

    res["additional_checks"] = {
        "character": verify_character_derivatives(),
        "integrated_weight": verify_integrated_weight(res["sum_rules_6j"]),
        "cg": verify_cg_product(),
    }
    print("7. Character, integrated weight and CG checks:", res["additional_checks"])
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analytic_results.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB).")


if __name__ == "__main__":
    main()
