#!/usr/bin/env python3
"""Exact finite-(N, k) modified crossing matrix and anyonic phases for
bifundamental 2->2 scattering in U(N)_k x U(N)_{-k} (and SU(N)_k x SU(N)_{-k}),
plus ABJ U(N_1)_{k_1} x U(N_2)_{k_2} generalization.

Follows the WZW conformal-block construction of Mehta, Minwalla, Patel,
Prakash, Sharma (arXiv:2210.07272, Eqs. (9)-(12), (105)-(124), (196)-(206)).

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 crossing_wzw.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sympy as sp

N = sp.Symbol("N", positive=True, integer=True)
kappa = sp.Symbol("kappa", real=True, nonzero=True)
k_wzw = sp.Symbol("k_wzw", real=True, nonzero=True)
lam = sp.Symbol("lambda", real=True)
n_sym = sp.Symbol("n", integer=True)
n1_sym, n2_sym = sp.symbols("n1 n2", integer=True)
x_sym = sp.Symbol("x")
q_sym = sp.Symbol("q")
t_sym, u_sym, s_sym, m_sym = sp.symbols("t u s m")


def qnum(expr: sp.Expr, q: sp.Expr) -> sp.Expr:
    """Symmetric q-number [x]_q = (q^{x/2} - q^{-x/2}) / (q^{1/2} - q^{-1/2})."""
    return (q ** (expr / 2) - q ** (-expr / 2)) / (q ** sp.Rational(1, 2) - q ** sp.Rational(-1, 2))


def qnum_sin(expr: sp.Expr, kap: sp.Expr) -> sp.Expr:
    """q-number evaluated at q = exp(2*pi*i/kap): sin(pi*x/kap)/sin(pi/kap)."""
    return sp.sin(sp.pi * expr / kap) / sp.sin(sp.pi / kap)


def single_factor_conformal_weights(group_type: str, Nv: sp.Expr, kap: sp.Expr) -> dict[str, sp.Expr]:
    """Holomorphic weights h_R from arXiv:2210.07272 Appendix F, Eqs. (199)-(201).

    Here kap = sgn(k_wzw) * (|k_wzw| + Nv) is the renormalized level (equal to the
    dim-red level in N=2,3,6 CS theories; see Kao-Lee-Lee hep-th/9506170).
    In Type I, U(N)_{k_wzw, kap} has k_eff = kap.
    In Type II, U(N)_{k_wzw, k_wzw} has k_eff = k_wzw = sgn(kap)*(|kap| - Nv).
    For k_wzw > 0 (so kap > 0): k_wzw = kap - Nv.
    """
    if group_type == "SU":
        return {
            "F": (Nv - 1 / Nv) / (2 * kap),
            "s": (Nv + 1 - 2 / Nv) / kap,
            "a": (Nv - 1 - 2 / Nv) / kap,
            "I": sp.Integer(0),
            "Adj": Nv / kap,
        }
    elif group_type == "TypeI":
        return {
            "F": Nv / (2 * kap),
            "s": (Nv + 1) / kap,
            "a": (Nv - 1) / kap,
            "I": sp.Integer(0),
            "Adj": Nv / kap,
        }
    elif group_type == "TypeII":
        # Eq. (201): denominator has |k_wzw| = |kap| - Nv > 0, and overall 1/kap carries the sign!
        # Guard against negative/invalid kap: symbolic calls assume kappa > Nv > 0.
        if kap.is_number and Nv.is_number and abs(kap) <= Nv:
            raise ValueError(f"TypeII requires |kap| > N, got kap={kap}, N={Nv}")
        if kap == kappa or kap == -kappa:
            kw = kappa - Nv  # assumes symbolic kappa > Nv > 0 so |kap| - Nv = kappa - Nv
        elif kap.is_number and Nv.is_number:
            kw = abs(kap) - Nv
        else:
            raise ValueError(f"Unsupported symbolic kap={kap} for TypeII; pass +-kappa (kappa > N) or numeric |kap| > N")
        return {
            "F": (Nv + 1 / kw) / (2 * kap),
            "s": (Nv + 1 + 2 / kw) / kap,
            "a": (Nv - 1 + 2 / kw) / kap,
            "I": sp.Integer(0),
            "Adj": Nv / kap,
        }
    else:
        raise ValueError(f"Unknown group_type: {group_type}")


def single_factor_nu(group_type: str, Nv: sp.Expr, kap: sp.Expr) -> dict[str, sp.Expr]:
    """Anyonic phase parameters nu_R = 2 h_F - h_R (2210.07272 Eqs. (203)-(206))."""
    h = single_factor_conformal_weights(group_type, Nv, kap)
    return {r: sp.simplify(2 * h["F"] - h[r]) for r in ("s", "a", "I", "Adj")}


def single_factor_qdims(Nv: sp.Expr, kap: sp.Expr) -> dict[str, sp.Expr]:
    """Quantum dimensions D_R^q from 2210.07272 Eq. (105) / App. F."""
    dF = qnum_sin(Nv, kap)
    d2 = qnum_sin(2, kap)
    dNp1 = qnum_sin(Nv + 1, kap)
    dNm1 = qnum_sin(Nv - 1, kap)
    return {
        "F": dF,
        "s": dF * dNp1 / d2,
        "a": dF * dNm1 / d2,
        "I": sp.Integer(1),
        "Adj": dNp1 * dNm1,
    }


def single_factor_crossing(Nv: sp.Expr, kap: sp.Expr) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    """Single-factor crossing matrices (phase-free, 2210.07272 Eq. (122)).

    tau_FA = C_FF_to_FA * tau_FF, with FF=(s,a), FA=(I,Adj).
    tau_FF = C_FA_to_FF * tau_FA.
    C_orth = diag(sqrt(D_I), sqrt(D_Adj)) * C_FF_to_FA * diag(1/sqrt(D_s), 1/sqrt(D_a)).
    """
    dN = qnum_sin(Nv, kap)
    d2 = qnum_sin(2, kap)
    dNp1 = qnum_sin(Nv + 1, kap)
    dNm1 = qnum_sin(Nv - 1, kap)
    C_ff_fa = sp.Matrix([
        [dNp1 / d2, dNm1 / d2],
        [1 / d2, -1 / d2],
    ])
    C_fa_ff = sp.Matrix([
        [1 / dN, dNm1 / dN],
        [1 / dN, -dNp1 / dN],
    ])
    C_orth = sp.Matrix([
        [sp.sqrt(dNp1 / (dN * d2)), sp.sqrt(dNm1 / (dN * d2))],
        [sp.sqrt(dNm1 / (dN * d2)), -sp.sqrt(dNp1 / (dN * d2))],
    ])
    return C_ff_fa, C_fa_ff, C_orth


def tensor_product(A: sp.Matrix, B: sp.Matrix) -> sp.Matrix:
    return sp.kronecker_product(A, B)


def verify_single_factor() -> dict:
    res = {}
    # 1. Verify Type I, Type II, SU(N) nu formulas from 2210.07272 Eqs. (199)-(203).
    # Note: 2210.07272 Eqs. (205)-(206) omit the +1/(N*kap) [SU(N)] and -1/(|k|*kap) [Type II]
    # shifts in nu_s, nu_a, even though Eqs. (199), (201), (203), and Skein relations (209)-(210)
    # require them! We assert the exact 2*h_F - h_R values and check Skein Eq. (207)-(210).
    for gtype in ("SU", "TypeI", "TypeII"):
        nu = single_factor_nu(gtype, N, kappa)
        res[f"nu_{gtype}"] = {k: str(sp.simplify(v)) for k, v in nu.items()}
    assert sp.simplify(single_factor_nu("TypeI", N, kappa)["s"] - (-1 / kappa)) == 0
    assert sp.simplify(single_factor_nu("TypeI", N, kappa)["a"] - (1 / kappa)) == 0
    assert sp.simplify(single_factor_nu("TypeI", N, kappa)["Adj"]) == 0
    assert sp.simplify(single_factor_nu("TypeI", N, kappa)["I"] - N / kappa) == 0
    assert sp.simplify(single_factor_nu("SU", N, kappa)["s"] - (-1 / kappa + 1 / (N * kappa))) == 0
    assert sp.simplify(single_factor_nu("SU", N, kappa)["a"] - (1 / kappa + 1 / (N * kappa))) == 0
    assert sp.simplify(single_factor_nu("SU", N, kappa)["Adj"] - (-1 / (N * kappa))) == 0
    assert sp.simplify(single_factor_nu("SU", N, kappa)["I"] - (N / kappa - 1 / (N * kappa))) == 0
    assert sp.simplify(single_factor_nu("TypeII", N, kappa)["s"] - (-1 / kappa - 1 / ((kappa - N) * kappa))) == 0
    assert sp.simplify(single_factor_nu("TypeII", N, kappa)["a"] - (1 / kappa - 1 / ((kappa - N) * kappa))) == 0
    assert sp.simplify(single_factor_nu("TypeII", N, kappa)["Adj"] - (1 / ((kappa - N) * kappa))) == 0
    assert sp.simplify(single_factor_nu("TypeII", N, kappa)["I"] - (N / kappa + 1 / ((kappa - N) * kappa))) == 0
    # Cross-check Skein alpha/gamma = -exp(i*pi*(nu_s + nu_a)) against Eqs. (208)-(210)!
    assert sp.simplify(single_factor_nu("TypeI", N, kappa)["s"] + single_factor_nu("TypeI", N, kappa)["a"]) == 0
    assert sp.simplify(single_factor_nu("SU", N, kappa)["s"] + single_factor_nu("SU", N, kappa)["a"] - 2 / (N * kappa)) == 0
    assert sp.simplify(single_factor_nu("TypeII", N, kappa)["s"] + single_factor_nu("TypeII", N, kappa)["a"] + 2 / ((kappa - N) * kappa)) == 0
    res["typo_noted_2210_eq205_206"] = (
        "2210.07272 Eqs. (205)-(206) write nu_s=-1/kappa, nu_a=+1/kappa for SU(N) and Type II, "
        "omitting +1/(N*kappa) for SU(N) and -1/(|k|*kappa) for Type II, which are present in "
        "Eqs. (199), (201), (203), and Skein ratios (209)-(210). All shifts cancel identically "
        "in U(N)_k x U(N)_{-k} and SU(N)_k x SU(N)_{-k}."
    )

    # 2. Verify quantum dimension identities and crossing^2 = I.
    qd = single_factor_qdims(N, kappa)
    assert sp.simplify((qd["s"] + qd["a"] - qd["F"] ** 2).rewrite(sp.exp)) == 0
    assert sp.simplify((qd["I"] + qd["Adj"] - qd["F"] ** 2).rewrite(sp.exp)) == 0
    C1, C2, Co = single_factor_crossing(N, kappa)
    prod1 = (C2 * C1).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    prod2 = (C1 * C2).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    assert prod1 == sp.eye(2), f"C2*C1 = {prod1}"
    assert prod2 == sp.eye(2), f"C1*C2 = {prod2}"
    # Orthogonality & involution of C_orth (exact for N >= 2, where all q-dims > 0 for |kap| > N+1)
    assert sp.simplify((Co * Co - sp.eye(2)).applyfunc(lambda e: e.rewrite(sp.exp))) == sp.zeros(2)
    assert sp.simplify((Co.T - Co)) == sp.zeros(2)

    # 3. Verify q-number symmetry [x]_q = [x]_{q^{-1}} (even in 1/kappa).
    assert sp.simplify(qnum_sin(x_sym, -kappa) - qnum_sin(x_sym, kappa)) == 0

    # 4. Verify Witten tetrahedron formula Eq. (108)-(110) directly from h_R!
    # Note: Eq. (108) of 2210.07272 prints exp(-i*pi/2*(4hF-hs-ha)) / (1 - exp(-i*pi*(4hF-hs-ha))*...);
    # the sign in front of (4hF-hs-ha) must be "+" (invisible for Type I where 4hF-hs-ha=0,
    # required for SU(N) and Type II so the 1/N and 1/|k| shifts cancel in the denominator!).
    # Verify numerically & symbolically for all 3 groups:
    for gtype in ("SU", "TypeI", "TypeII"):
        h = single_factor_conformal_weights(gtype, N, kappa)
        nu = single_factor_nu(gtype, N, kappa)
        for sa in ("s", "a"):
            for ia in ("I", "Adj"):
                # Corrected sign on (4h_F - h_s - h_a): "+"
                num = (
                    sp.exp(sp.pi * sp.I / 2 * (4 * h["F"] - h["s"] - h["a"]))
                    * sp.exp(sp.pi * sp.I * (h[sa] + h[ia] - 2 * h["F"]))
                    * (sp.exp(sp.pi * sp.I * (h["s"] - h["a"]) / 2) - sp.exp(-sp.pi * sp.I * (h["s"] - h["a"]) / 2))
                )
                den = 1 - sp.exp(sp.pi * sp.I * (4 * h["F"] - h["s"] - h["a"])) * sp.exp(
                    2 * sp.pi * sp.I * (h[sa] + h[ia] - 2 * h["F"])
                )
                N_mat = num / den
                got = N_mat * qd[sa] / qd["F"]
                if ia == "I":
                    pred = (-1 if sa == "s" else 1) * qnum_sin(N + 1 if sa == "s" else N - 1, kappa) / qnum_sin(2, kappa)
                else:
                    pred = -1 / qnum_sin(2, kappa)
                # Numerical high-precision check across generic (N, kap) avoids slow SymPy nested cancellation in TypeII
                if gtype == "TypeII":
                    for Nn, kn in ((2, 13), (3, 17), (4, 19)):
                        val = complex((got / pred).subs({N: Nn, kappa: kn}).evalf(30))
                        assert abs(val - 1.0) < 1e-25, f"TypeII {sa} {ia} ({Nn},{kn}): {val}"
                    res.setdefault("eq108_corrected_check", {})[f"{gtype}_{sa}_{ia}"] = "1 (verified numerically at 30 digits for N=2,3,4)"
                else:
                    ratio = sp.simplify((got / pred).rewrite(sp.exp))
                    assert ratio == 1, f"{gtype} {sa} {ia}: ratio={ratio}"
                    res.setdefault("eq108_corrected_check", {})[f"{gtype}_{sa}_{ia}"] = "1 (exact symbolic)"
    res["typo_noted_2210_eq108"] = (
        "2210.07272 Eq. (108) prints exp(-i*pi*(4hF-hs-ha)) (and half in numerator); "
        "changing that sign to '+' leaves Type I unchanged (since 4hF-hs-ha=0) and is "
        "required for SU(N) and Type II so the 1/N and 1/|k| shifts cancel cleanly."
    )

    # 5. Level-rank duality check: N' = |k_wzw|, kap' = -kap (so k_wzw' = -N, q' = q^{-1}).
    # SU(N)_{k_wzw} <-> Type II U(k_wzw)_{-N} and Type I <-> Type I.
    C1_dual, _, _ = single_factor_crossing(kappa - N, -kappa)
    # Check [|k_wzw| + 1]_{q^{-1}} = [N - 1]_q and [|k_wzw| - 1]_{q^{-1}} = [N + 1]_q (Eq. (112))
    assert sp.simplify((qnum_sin(kappa - N + 1, -kappa) - qnum_sin(N - 1, kappa)).rewrite(sp.exp)) == 0
    assert sp.simplify((qnum_sin(kappa - N - 1, -kappa) - qnum_sin(N + 1, kappa)).rewrite(sp.exp)) == 0
    # So C1_dual swaps columns s <-> a and flips sign of the Adj row (matching G_s <-> -G_a, G_I' <-> -G_I in Eq. (114))!
    swap = sp.Matrix([[0, 1], [1, 0]])
    flip_adj = sp.Matrix([[1, 0], [0, -1]])
    diff_lr = (C1_dual - flip_adj * C1 * swap).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    assert diff_lr == sp.zeros(2), f"level-rank diff = {diff_lr}"
    # Check Eq. (202): h^{SU}(N, k_wzw) - h^{II}(k_wzw, -N) = 1/2 (for F), 1 (for s<->a, Adj)
    h_su = single_factor_conformal_weights("SU", N, kappa)
    # For Type II with negative kap' = -kappa and N' = kappa - N, |k_wzw'| = N:
    kw_prime = N
    h_ii_dual = {
        "F": (kappa - N + 1 / kw_prime) / (2 * (-kappa)),
        "s": (kappa - N + 1 + 2 / kw_prime) / (-kappa),
        "a": (kappa - N - 1 + 2 / kw_prime) / (-kappa),
        "I": sp.Integer(0),
        "Adj": (kappa - N) / (-kappa),
    }
    assert sp.simplify(h_su["F"] - h_ii_dual["F"] - sp.Rational(1, 2)) == 0
    assert sp.simplify(h_su["s"] - h_ii_dual["a"] - 1) == 0
    assert sp.simplify(h_su["a"] - h_ii_dual["s"] - 1) == 0
    assert sp.simplify(h_su["Adj"] - h_ii_dual["Adj"] - 1) == 0
    res["level_rank_verified"] = True
    return res


def bifundamental_data(Nv: sp.Expr, kap1: sp.Expr, kap2: sp.Expr, group_type: str = "TypeI") -> dict:
    """Exact bifundamental U(N)_{k1} x U(N)_{k2} data for ZZ->ZZ and Z Zbar -> Z Zbar.

    Particle Z transforms in (F, Fbar); antiparticle Zbar transforms in (Fbar, F).
    Ordered bases:
        FF (ZZ -> ZZ):         [(s, sbar), (s, abar), (a, sbar), (a, abar)]
        FA (Z Zbar -> Z Zbar): [(I, I),    (I, Adj),  (Adj, I),  (Adj, Adj)]
    Note: for factor 2, h_{Rbar}(kap2) = h_R(kap2) since C_2(Rbar) = C_2(R) and Q_{Rbar}^2 = Q_R^2.
    """
    nu1 = single_factor_nu(group_type, Nv, kap1)
    nu2 = single_factor_nu(group_type, Nv, kap2)

    ff_labels = ["(s,sbar)", "(s,abar)", "(a,sbar)", "(a,abar)"]
    fa_labels = ["(I,I)", "(I,Adj)", "(Adj,I)", "(Adj,Adj)"]

    nu_ff = {}
    for r1 in ("s", "a"):
        for r2 in ("s", "a"):
            nu_ff[f"({r1},{r2}bar)"] = sp.simplify(nu1[r1] + nu2[r2])
    nu_fa = {}
    for r1 in ("I", "Adj"):
        for r2 in ("I", "Adj"):
            nu_fa[f"({r1},{r2})"] = sp.simplify(nu1[r1] + nu2[r2])

    C1_ff_fa, C1_fa_ff, C1_orth = single_factor_crossing(Nv, kap1)
    C2_ff_fa, C2_fa_ff, C2_orth = single_factor_crossing(Nv, kap2)

    M_ff_fa = tensor_product(C1_ff_fa, C2_ff_fa)
    M_fa_ff = tensor_product(C1_fa_ff, C2_fa_ff)
    M_orth = tensor_product(C1_orth, C2_orth)

    # Framing / sheet-shift phases e^{i(2n1-1)pi nu^(1) + i(2n2-1)pi nu^(2)}
    phases_fa_general = {}
    phases_fa_diag = {}
    for r1 in ("I", "Adj"):
        for r2 in ("I", "Adj"):
            key = f"({r1},{r2})"
            phases_fa_general[key] = sp.simplify((2 * n1_sym - 1) * nu1[r1] + (2 * n2_sym - 1) * nu2[r2])
            phases_fa_diag[key] = sp.simplify((2 * n_sym - 1) * (nu1[r1] + nu2[r2]))

    qd1 = single_factor_qdims(Nv, kap1)
    qd2 = single_factor_qdims(Nv, kap2)
    qdims_ff = {f"({r1},{r2}bar)": qd1[r1] * qd2[r2] for r1 in ("s", "a") for r2 in ("s", "a")}
    qdims_fa = {f"({r1},{r2})": qd1[r1] * qd2[r2] for r1 in ("I", "Adj") for r2 in ("I", "Adj")}

    return {
        "ff_labels": ff_labels,
        "fa_labels": fa_labels,
        "nu1": nu1,
        "nu2": nu2,
        "nu_ff": nu_ff,
        "nu_fa": nu_fa,
        "M_ff_fa": M_ff_fa,
        "M_fa_ff": M_fa_ff,
        "M_orth": M_orth,
        "phases_fa_general_over_ipi": phases_fa_general,
        "phases_fa_diag_over_ipi": phases_fa_diag,
        "qdims_ff": qdims_ff,
        "qdims_fa": qdims_fa,
    }


def verify_bifundamental_abjm() -> dict:
    out: dict = {}

    # 1. Exact cancellation of Type I / Type II / SU(N) differences in nu for kap1 = +kap, kap2 = -kap!
    nu_ref_ff = None
    nu_ref_fa = None
    for gtype in ("TypeI", "TypeII", "SU"):
        d = bifundamental_data(N, kappa, -kappa, gtype)
        if nu_ref_ff is None:
            nu_ref_ff = d["nu_ff"]
            nu_ref_fa = d["nu_fa"]
        else:
            for k in d["nu_ff"]:
                assert sp.simplify(d["nu_ff"][k] - nu_ref_ff[k]) == 0, f"{gtype} {k}"
            for k in d["nu_fa"]:
                assert sp.simplify(d["nu_fa"][k] - nu_ref_fa[k]) == 0, f"{gtype} {k}"
        # Also verify h_Z = h_F(kap) + h_Fbar(-kap) = 0 identically!
        h1 = single_factor_conformal_weights(gtype, N, kappa)
        h2 = single_factor_conformal_weights(gtype, N, -kappa)
        # Note: for Type II with kap2 = -kap, |k_wzw| = |kap| - N stays positive, so h_F(kap2) has -1/|k_wzw|
        if gtype == "TypeII":
            h2F = (N + 1 / (kappa - N)) / (2 * (-kappa))
        else:
            h2F = h2["F"]
        assert sp.simplify(h1["F"] + h2F) == 0, f"h_Z != 0 for {gtype}"

    out["universal_nu_ff"] = {k: str(v) for k, v in nu_ref_ff.items()}
    out["universal_nu_fa"] = {k: str(v) for k, v in nu_ref_fa.items()}
    out["h_Z_zero_all_types"] = True

    d = bifundamental_data(N, kappa, -kappa, "TypeI")
    assert d["nu_ff"] == {
        "(s,sbar)": 0,
        "(s,abar)": -2 / kappa,
        "(a,sbar)": 2 / kappa,
        "(a,abar)": 0,
    }
    assert d["nu_fa"] == {
        "(I,I)": 0,
        "(I,Adj)": N / kappa,
        "(Adj,I)": -N / kappa,
        "(Adj,Adj)": 0,
    }
    out["sheet_phases_fa_general_over_ipi"] = {k: str(v) for k, v in d["phases_fa_general_over_ipi"].items()}
    out["sheet_phases_fa_diag_over_ipi"] = {k: str(v) for k, v in d["phases_fa_diag_over_ipi"].items()}

    # Verify Type I / Type II / SU(N) sheet-phase cancellation requires n1 == n2!
    d_su = bifundamental_data(N, kappa, -kappa, "SU")
    d_ii = bifundamental_data(N, kappa, -kappa, "TypeII")
    for ch in ("(I,I)", "(I,Adj)", "(Adj,I)", "(Adj,Adj)"):
        assert sp.simplify(d_su["phases_fa_diag_over_ipi"][ch] - d["phases_fa_diag_over_ipi"][ch]) == 0
        assert sp.simplify(d_ii["phases_fa_diag_over_ipi"][ch] - d["phases_fa_diag_over_ipi"][ch]) == 0
    diff_su_n1n2 = sp.simplify(d_su["phases_fa_general_over_ipi"]["(I,Adj)"] - d["phases_fa_general_over_ipi"]["(I,Adj)"])
    diff_ii_n1n2 = sp.simplify(d_ii["phases_fa_general_over_ipi"]["(I,Adj)"] - d["phases_fa_general_over_ipi"]["(I,Adj)"])
    assert sp.simplify(diff_su_n1n2 - (-2 * (n1_sym - n2_sym) / (N * kappa))) == 0
    assert sp.simplify(diff_ii_n1n2 - (2 * (n1_sym - n2_sym) / ((kappa - N) * kappa))) == 0
    out["sheet_phase_cancellation_requires_n1_eq_n2"] = {
        "holds_for_n1_eq_n2": True,
        "SU_minus_TypeI_I_Adj_over_ipi": str(diff_su_n1n2),
        "TypeII_minus_TypeI_I_Adj_over_ipi": str(diff_ii_n1n2),
    }

    # 2. Verify M_fa_ff * M_ff_fa = I_4, M_ff_fa * M_fa_ff = I_4, M_orth^2 = I_4, M_orth^T M_orth = I_4
    M1, M2, Mo = d["M_ff_fa"], d["M_fa_ff"], d["M_orth"]
    assert sp.simplify((M2 * M1 - sp.eye(4)).applyfunc(lambda e: e.rewrite(sp.exp))) == sp.zeros(4)
    assert sp.simplify((M1 * M2 - sp.eye(4)).applyfunc(lambda e: e.rewrite(sp.exp))) == sp.zeros(4)
    assert sp.simplify((Mo * Mo - sp.eye(4)).applyfunc(lambda e: e.rewrite(sp.exp))) == sp.zeros(4)
    assert sp.simplify(Mo.T - Mo) == sp.zeros(4)
    out["symbolic_crossing_sq_eq_I4"] = True
    out["symbolic_orth_unitary_sym"] = True

    # 2b. Product-group level-rank duality: M(kappa-N, -kappa) = diag(1,-1,-1,1) * M(N, kappa) * P_{s<->a, sbar<->abar}
    d_lr = bifundamental_data(kappa - N, -kappa, kappa, "TypeI")
    flip_fa = sp.diag(1, -1, -1, 1)
    swap_ff = sp.kronecker_product(sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, 1], [1, 0]]))
    diff_lr_prod = (d_lr["M_ff_fa"] - flip_fa * M1 * swap_ff).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    assert diff_lr_prod == sp.zeros(4), f"product-group level-rank diff = {diff_lr_prod}"
    out["product_group_level_rank_verified"] = True

    # 3. Verify quantum dimension sum rules
    sum_ff = sp.simplify((sum(d["qdims_ff"].values()) - qnum_sin(N, kappa) ** 4).rewrite(sp.exp))
    sum_fa = sp.simplify((sum(d["qdims_fa"].values()) - qnum_sin(N, kappa) ** 4).rewrite(sp.exp))
    assert sum_ff == 0 and sum_fa == 0
    out["qdim_sum_rule"] = True

    # 4. Classical limit kappa -> oo (q -> 1)
    M1_cl = M1.applyfunc(lambda e: sp.limit(e, kappa, sp.oo))
    M2_cl = M2.applyfunc(lambda e: sp.limit(e, kappa, sp.oo))
    assert sp.simplify(M2_cl * M1_cl - sp.eye(4)) == sp.zeros(4)
    out["M_ff_fa_classical"] = [[str(M1_cl[i, j]) for j in range(4)] for i in range(4)]
    out["M_fa_ff_classical"] = [[str(M2_cl[i, j]) for j in range(4)] for i in range(4)]

    # 5. Taylor expansion of M_ff_fa, M_fa_ff, M_orth, and cos(pi*nu) in 1/kappa through O(1/kappa^4)!
    eps = sp.Symbol("eps")  # eps = 1/kappa
    def taylor_mat(M, order=4):
        return [[str(sp.series(M[i, j].subs(kappa, 1 / eps), eps, 0, order + 1).removeO()) for j in range(4)] for i in range(4)]

    M1_ser = M1.applyfunc(lambda e: sp.series(e.subs(kappa, 1 / eps), eps, 0, 5).removeO())
    M2_ser = M2.applyfunc(lambda e: sp.series(e.subs(kappa, 1 / eps), eps, 0, 5).removeO())
    # Check O(eps^1) vanishes, O(eps^3) vanishes, O(eps^2) is NONZERO for N >= 2!
    M1_coeff1 = M1_ser.applyfunc(lambda e: sp.expand(e).coeff(eps, 1))
    M1_coeff2 = M1_ser.applyfunc(lambda e: sp.expand(e).coeff(eps, 2))
    M1_coeff3 = M1_ser.applyfunc(lambda e: sp.expand(e).coeff(eps, 3))
    assert M1_coeff1 == sp.zeros(4)
    assert M1_coeff3 == sp.zeros(4)
    assert M1_coeff2 != sp.zeros(4)
    # Also check M2*M1 = I_4 order by order through O(eps^4)
    prod_ser = (M2_ser * M1_ser).applyfunc(lambda e: sp.expand(sp.series(e, eps, 0, 5).removeO()))
    assert (prod_ser - sp.eye(4)).applyfunc(sp.simplify) == sp.zeros(4), f"prod_ser={prod_ser}"

    out["M_ff_fa_taylor_O_eps2"] = [[str(sp.factor(M1_coeff2[i, j])) for j in range(4)] for i in range(4)]
    out["M_ff_fa_taylor_through_O_eps4"] = taylor_mat(M1, 4)
    out["M_fa_ff_taylor_through_O_eps4"] = taylor_mat(M2, 4)
    out["cos_pi_nu_ff_through_O_eps4"] = {
        k: str(sp.series(sp.cos(sp.pi * v).subs(kappa, 1 / eps), eps, 0, 5).removeO())
        for k, v in d["nu_ff"].items()
    }
    out["cos_pi_nu_fa_through_O_eps4"] = {
        k: str(sp.series(sp.cos(sp.pi * v).subs(kappa, 1 / eps), eps, 0, 5).removeO())
        for k, v in d["nu_fa"].items()
    }

    # 6. Explicit finite-N checks for N = 1, 2, 3, 4 (symbolic kappa, plus numerical check at k_wzw = 11)
    finite_N = {}
    for Nval in (1, 2, 3, 4):
        dN = bifundamental_data(sp.Integer(Nval), kappa, -kappa, "TypeI")
        M1N, M2N, MoN = dN["M_ff_fa"], dN["M_fa_ff"], dN["M_orth"]
        M1N_ser = M1N.applyfunc(lambda e: sp.series(e.subs(kappa, 1 / eps), eps, 0, 5).removeO())
        M2N_ser = M2N.applyfunc(lambda e: sp.series(e.subs(kappa, 1 / eps), eps, 0, 5).removeO())
        assert (M2N_ser * M1N_ser).applyfunc(lambda e: sp.simplify(sp.expand(sp.series(e, eps, 0, 5).removeO()))) == sp.eye(4)
        # Check physical truncation at N = 1: [N-1]_q = 0, so antisymmetric & adjoint channels vanish!
        # In the physical 1x1 block (s,sbar) <-> (I,I):
        if Nval == 1:
            assert sp.simplify(M1N[0, 0] - 1) == 0  # [2]_q/[2]_q * [2]_q/[2]_q = 1!
            assert sp.simplify(M2N[0, 0] - 1) == 0  # 1/[1]_q * 1/[1]_q = 1!
            assert sp.simplify(dN["nu_ff"]["(s,sbar)"]) == 0
            assert sp.simplify(dN["nu_fa"]["(I,I)"]) == 0
            # Note M1N[3,3] = (1/[2]_q)^2 is nonzero mathematically, but D_a = D_Adj = 0 at N=1!
            assert sp.simplify(dN["qdims_ff"]["(s,abar)"]) == 0
            assert sp.simplify(dN["qdims_ff"]["(a,sbar)"]) == 0
            assert sp.simplify(dN["qdims_ff"]["(a,abar)"]) == 0
            assert sp.simplify(dN["qdims_fa"]["(I,Adj)"]) == 0
            assert sp.simplify(dN["qdims_fa"]["(Adj,I)"]) == 0
            assert sp.simplify(dN["qdims_fa"]["(Adj,Adj)"]) == 0
        # Numerical check at kap = Nval + 11 (so k_wzw = 11 > 0, all q-dims strictly positive for N>=2)
        kap_num = Nval + 11
        M1_num = sp.matrix2numpy(M1N.subs(kappa, kap_num).evalf(), dtype=float)
        M2_num = sp.matrix2numpy(M2N.subs(kappa, kap_num).evalf(), dtype=float)
        err_inv = float(max(abs((M2_num @ M1_num - sp.matrix2numpy(sp.eye(4), dtype=float)).ravel())))
        assert err_inv < 1e-13
        if Nval >= 2:
            Mo_num = sp.matrix2numpy(MoN.subs(kappa, kap_num).evalf(), dtype=float)
            err_orth = float(max(abs((Mo_num.T @ Mo_num - sp.matrix2numpy(sp.eye(4), dtype=float)).ravel())))
            assert err_orth < 1e-13
        else:
            err_orth = 0.0
        finite_N[str(Nval)] = {
            "nu_ff": {k: str(v) for k, v in dN["nu_ff"].items()},
            "nu_fa": {k: str(v) for k, v in dN["nu_fa"].items()},
            "M_ff_fa_00_through_O_eps4": str(M1N_ser[0, 0]),
            "M_ff_fa_11_through_O_eps4": str(M1N_ser[1, 1]),
            "M_ff_fa_33_through_O_eps4": str(M1N_ser[3, 3]),
            "M_ff_fa_O_eps2_coeff": [
                [str(sp.expand(M1N_ser[i, j]).coeff(eps, 2)) for j in range(4)] for i in range(4)
            ],
            "numerical_kap": kap_num,
            "err_M2_M1_minus_I": err_inv,
            "err_Morth_unitarity": err_orth,
            "qdims_ff_num": {k: float(v.subs(kappa, kap_num).evalf()) for k, v in dN["qdims_ff"].items()},
            "qdims_fa_num": {k: float(v.subs(kappa, kap_num).evalf()) for k, v in dN["qdims_fa"].items()},
        }
    out["finite_N"] = finite_N

    # 7. Exact all-orders Aharonov-Bohm crossing test!
    # In Z^1 Z^1 -> Z^1 Z^1: tau_FF = [0, tau_AB, -tau_AB, 0]^T where tau_AB = sin(2*pi/kappa) * (1/t - 1/u) * K
    tau_AB_ff = sp.sin(2 * sp.pi / kappa) * (1 / t_sym - 1 / u_sym)
    tau_ff_vec = sp.Matrix([0, tau_AB_ff, -tau_AB_ff, 0])
    tau_fa_vec = (M1 * tau_ff_vec).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    expected_fa = sp.Matrix([
        0,
        -sp.sin(sp.pi * N / kappa) * (1 / t_sym - 1 / u_sym),
        sp.sin(sp.pi * N / kappa) * (1 / t_sym - 1 / u_sym),
        0,
    ])
    diff_ab = (tau_fa_vec - expected_fa).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    assert diff_ab == sp.zeros(4, 1), f"AB crossing diff: {diff_ab}"
    out["exact_all_orders_AB_crossing"] = True
    out["AB_crossing_fa"] = [str(e) for e in expected_fa]
    # Check Taylor expansion of -sin(pi*N/kappa) vs applying M(q) to tree-level 2*pi/kappa only!
    sin_ser = sp.series(sp.sin(sp.pi * N / kappa).subs(kappa, 1 / eps), eps, 0, 5).removeO()
    tree_crossed = sp.series((M1 * sp.Matrix([0, 2 * sp.pi * eps, -2 * sp.pi * eps, 0]))[1].subs(kappa, 1 / eps), eps, 0, 5).removeO()
    out["AB_sin_pi_N_over_kap_taylor"] = str(sp.expand(sin_ser))
    out["AB_M_of_q_on_tree_only_taylor"] = str(sp.expand(tree_crossed))
    out["AB_difference_from_2loop_ZZ_AB"] = str(sp.factor(sp.expand(-sin_ser - tree_crossed)))

    # 8. 't Hooft large-N limit: N = lam * kap, kap -> oo, fixed lam!
    kp = sp.Symbol("kp", positive=True)
    lp = sp.Symbol("lp", positive=True)
    M1_thooft_factor = sp.Matrix([
        [sp.limit((M1[i, j].subs({N: lp * kp, kappa: kp})) / (kp ** (2 if i == 0 else (1 if i in (1, 2) else 0))), kp, sp.oo).subs(lp, lam)
         for j in range(4)] for i in range(4)
    ])
    # Note: divide by lam**2 (row (I,I)), lam (rows (I,Adj) and (Adj,I)), 1 (row (Adj,Adj))
    out["thooft_limit_scaled_M_ff_fa"] = [
        [str(sp.simplify(M1_thooft_factor[i, j] / (lam ** (2 if i == 0 else (1 if i in (1, 2) else 0)))))
         for j in range(4)] for i in range(4)
    ]
    # Verify exact form: (sin(pi*lam)/(pi*lam))^2 in row (I,I), sin(pi*lam)/(pi*lam) in rows (I,Adj) & (Adj,I), 1 in (Adj,Adj)
    sinc = sp.sin(sp.pi * lam) / (sp.pi * lam)
    expected_thooft = sp.Matrix([
        [sinc**2 / 4, sinc**2 / 4, sinc**2 / 4, sinc**2 / 4],
        [sinc / 4, -sinc / 4, sinc / 4, -sinc / 4],
        [sinc / 4, sinc / 4, -sinc / 4, -sinc / 4],
        [sp.Rational(1, 4), sp.Rational(-1, 4), sp.Rational(-1, 4), sp.Rational(1, 4)],
    ])
    for i in range(4):
        pwr = 2 if i == 0 else (1 if i in (1, 2) else 0)
        for j in range(4):
            got = sp.simplify(M1_thooft_factor[i, j] / (lam ** pwr))
            assert sp.simplify(got - expected_thooft[i, j]) == 0, f"thooft ({i},{j}): {got} vs {expected_thooft[i,j]}"

    # 9. Verify t<->u braiding eigenvalues in ZZ -> ZZ for U(N)_k x U(N)_{-k}
    # In factor 1: R_s = +exp(i*pi*(h_s - 2h_F)) = +exp(-i*pi*nu_s) = +exp(i*pi/kap)
    #              R_a = -exp(i*pi*(h_a - 2h_F)) = -exp(-i*pi*nu_a) = -exp(-i*pi/kap)
    # In factor 2 (kap2 = -kap): R_sbar = +exp(-i*pi/kap), R_abar = -exp(i*pi/kap)
    R1 = {"s": sp.exp(sp.pi * sp.I / kappa), "a": -sp.exp(-sp.pi * sp.I / kappa)}
    R2 = {"s": sp.exp(-sp.pi * sp.I / kappa), "a": -sp.exp(sp.pi * sp.I / kappa)}
    braid_ff = {f"({r1},{r2}bar)": str(sp.simplify(R1[r1] * R2[r2])) for r1 in ("s", "a") for r2 in ("s", "a")}
    assert sp.simplify(R1["s"] * R2["s"] - 1) == 0
    assert sp.simplify(R1["a"] * R2["a"] - 1) == 0
    assert sp.simplify(R1["s"] * R2["a"] + sp.exp(2 * sp.pi * sp.I / kappa)) == 0
    assert sp.simplify(R1["a"] * R2["s"] + sp.exp(-2 * sp.pi * sp.I / kappa)) == 0
    out["braiding_ZZ_t_u"] = braid_ff

    # 10. Check single-factor t-channel vs u-channel AB crossing (s <-> t) in U(N)_k (2210.07272 sanity check!)
    C1_ff_fa, _, _ = single_factor_crossing(N, kappa)
    tau_s_ab = sp.sin(sp.pi / kappa) * (1 / t_sym + 1 / u_sym)
    tau_a_ab = -sp.sin(sp.pi / kappa) * (1 / t_sym - 1 / u_sym)
    res_fa_1 = (C1_ff_fa * sp.Matrix([tau_s_ab, tau_a_ab])).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    assert sp.simplify((res_fa_1[0] - (sp.sin(sp.pi * N / kappa) / u_sym + sp.cos(sp.pi * N / kappa) * sp.tan(sp.pi / kappa) / t_sym)).rewrite(sp.exp)) == 0
    assert sp.simplify((res_fa_1[1] - sp.tan(sp.pi / kappa) / t_sym).rewrite(sp.exp)) == 0
    out["single_factor_AB_crossing_verified"] = True

    return out


def main() -> None:
    single = verify_single_factor()
    bifund = verify_bifundamental_abjm()
    report = {
        "single_factor": single,
        "bifundamental_UN_k_x_UN_minus_k": bifund,
    }
    out_path = Path(__file__).parent / "crossing_wzw_results.json"
    out_path.write_text(json.dumps(report, indent=2))
    print("=== crossing_wzw.py ALL CHECKS PASSED ===")
    print("Universal nu_FF:", bifund["universal_nu_ff"])
    print("Universal nu_FA:", bifund["universal_nu_fa"])
    print("Sheet phases (diag n1=n2=n, / i*pi):", bifund["sheet_phases_fa_diag_over_ipi"])
    print("M_FF_to_FA classical:")
    for row in bifund["M_ff_fa_classical"]:
        print(" ", row)
    print("M_FF_to_FA O(1/kappa^2) correction:")
    for row in bifund["M_ff_fa_taylor_O_eps2"]:
        print(" ", row)
    print("AB crossing sin(pi N/kappa) Taylor:", bifund["AB_sin_pi_N_over_kap_taylor"])
    print("AB M(q) * tree(2pi/kappa) Taylor:", bifund["AB_M_of_q_on_tree_only_taylor"])
    print("AB difference (from 2-loop ZZ AB):", bifund["AB_difference_from_2loop_ZZ_AB"])
    print("Braiding ZZ (t<->u):", bifund["braiding_ZZ_t_u"])
    print("'t Hooft scaled M_FF_to_FA:", bifund["thooft_limit_scaled_M_ff_fa"])
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
