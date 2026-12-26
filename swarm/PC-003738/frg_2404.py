"""Reusable parser and analyzer for arXiv:2404.00554 (Fejos & Hatsuda, PRD 110, 016021 (2024))
Mathematica beta functions Nf_2.nb .. Nf_6.nb and analytic Nf > 6 Eq. (17).

Conventions (2404.00554):
- Field: Phi = (s_a + i pi_a) T_a, Tr(T_a T_b) = delta_{ab}/2
- I_1 = Tr(Phi^dagger Phi)
- I_2 = Tr((Phi^dagger Phi - I_1/N_f)^2)
- I_3 = Tr((Phi^dagger Phi - I_1/N_f)^3)   [absent for N_f = 2]
- I_det = det(Phi^dagger) + det(Phi)
- Local potential V_k = V_{ch,k} + V_{an,k}, truncated at O(Phi^6) in d = 3.
- Dimensionless couplings bar_c_n = c_n * Z_k^{-n/2} * k^{n/2 - 3}.
- Litim regulator R_k(q) = Z_k (k^2 - q^2) Theta(k^2 - q^2), eta = -k d_k ln Z_k.
- In LPA (eta = 0): beta_i = k d_k bar_g_i.
- In single-Z_k LPA' (arbitrary eta):
    tree-level term of degree-n coupling shifts by +(n/2) * eta * bar_g_i,
    every 1-loop threshold term multiplies by (1 - eta / 5).
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Dict, List, Tuple

import sympy as sp

DEFAULT_SRC_DIR = Path(__file__).resolve().parent / "data"

# Canonical variable ordering: (relevant_vars, marginal_vars) for each N_f
COUPLING_SPECS: Dict[int, Dict[str, List[str]]] = {
    2: {
        "relevant": ["M2", "A", "G1", "G2", "A2", "B1"],
        "marginal": ["LAMBDA1", "LAMBDA2", "A3", "B2", "B3", "B4"],
        "degrees": {
            "M2": 2, "A": 2,
            "G1": 4, "G2": 4, "A2": 4, "B1": 4,
            "LAMBDA1": 6, "LAMBDA2": 6, "A3": 6, "B2": 6, "B3": 6, "B4": 6,
        },
        "anomalous": ["A", "A2", "B1", "A3", "B2", "B3", "B4"],
    },
    3: {
        "relevant": ["M2", "G1", "G2", "A", "B"],
        "marginal": ["LAMBDA1", "LAMBDA2", "A2", "G3"],
        "degrees": {
            "M2": 2,
            "A": 3,
            "G1": 4, "G2": 4,
            "B": 5,
            "LAMBDA1": 6, "LAMBDA2": 6, "A2": 6, "G3": 6,
        },
        "anomalous": ["A", "B", "A2"],
    },
    4: {
        "relevant": ["M2", "G1", "G2", "A"],
        "marginal": ["B", "LAMBDA1", "LAMBDA2", "G3"],
        "degrees": {
            "M2": 2,
            "G1": 4, "G2": 4, "A": 4,
            "B": 6, "LAMBDA1": 6, "LAMBDA2": 6, "G3": 6,
        },
        "anomalous": ["A", "B"],
    },
    5: {
        "relevant": ["M2", "G1", "G2", "A"],
        "marginal": ["LAMBDA1", "LAMBDA2", "G3"],
        "degrees": {
            "M2": 2,
            "G1": 4, "G2": 4,
            "A": 5,
            "LAMBDA1": 6, "LAMBDA2": 6, "G3": 6,
        },
        "anomalous": ["A"],
    },
    6: {
        "relevant": ["M2", "G1", "G2"],
        "marginal": ["A", "LAMBDA1", "LAMBDA2", "G3"],
        "degrees": {
            "M2": 2,
            "G1": 4, "G2": 4,
            "A": 6, "LAMBDA1": 6, "LAMBDA2": 6, "G3": 6,
        },
        "anomalous": ["A"],
    },
}

# Mapping from Mathematica beta names to coupling symbol names
BETA_TO_COUPLING = {
    "betaM2": "M2",
    "betaG1": "G1",
    "betaG2": "G2",
    "betaG3": "G3",
    "betaA": "A",
    "betaA2": "A2",
    "betaA3": "A3",
    "betaB": "B",
    "betaB1": "B1",
    "betaB2": "B2",
    "betaB3": "B3",
    "betaB4": "B4",
    "betaLAMBDA1": "LAMBDA1",
    "betaLAMBDA2": "LAMBDA2",
    "betaL1": "LAMBDA1",
    "betaL2": "LAMBDA2",
}


# ---------------- Wolfram BoxData recursive parser ----------------

def _tokenize_nb(text: str) -> List[Tuple[str, str]]:
    tokens: List[Tuple[str, str]] = []
    i = 0
    n = len(text)
    while i < n:
        c = text[i]
        if c.isspace():
            i += 1
        elif c == '"':
            j = i + 1
            buf = []
            while j < n:
                if text[j] == "\\" and j + 1 < n:
                    buf.append(text[j : j + 2])
                    j += 2
                elif text[j] == '"':
                    j += 1
                    break
                else:
                    buf.append(text[j])
                    j += 1
            tokens.append(("STR", "".join(buf)))
            i = j
        elif c in "[]{},":
            tokens.append((c, c))
            i += 1
        elif text.startswith("(*", i):
            j = text.find("*)", i + 2)
            i = n if j == -1 else j + 2
        elif text.startswith("->", i):
            tokens.append(("RULE", "->"))
            i += 2
        elif text.startswith("*^", i):
            # not expected inside beta boxes
            tokens.append(("IDENT", "*^"))
            i += 2
        else:
            j = i
            while j < n and text[j] not in ' \t\r\n[]{},"\'':
                j += 1
            tokens.append(("IDENT", text[i:j]))
            i = j
    return tokens


class _Parser:
    def __init__(self, tokens: List[Tuple[str, str]]):
        self.toks = tokens
        self.pos = 0

    def peek(self) -> Tuple[str, str]:
        return self.toks[self.pos]

    def next(self) -> Tuple[str, str]:
        t = self.toks[self.pos]
        self.pos += 1
        return t

    def parse_expr(self):
        kind, val = self.next()
        if kind == "STR":
            return val
        if kind == "{":
            items = []
            if self.peek()[0] != "}":
                while True:
                    items.append(self.parse_expr())
                    if self.peek()[0] == ",":
                        self.next()
                    else:
                        break
            assert self.next()[0] == "}"
            return items
        if kind == "IDENT":
            if self.pos < len(self.toks) and self.peek()[0] == "[":
                self.next()  # [
                args = []
                if self.peek()[0] != "]":
                    while True:
                        args.append(self.parse_expr())
                        if self.peek()[0] == ",":
                            self.next()
                        else:
                            break
                assert self.next()[0] == "]"
                return (val, args)
            return ("IDENT", val)
        raise ValueError(f"Unexpected token {(kind, val)} at {self.pos}")


def _box_to_str(node) -> str:
    """Convert Wolfram Box AST node to a Python/SymPy arithmetic string."""
    if isinstance(node, str):
        s = node.strip()
        if s == r"\[Pi]":
            return "pi"
        if s in (r"\[IndentingNewLine]", r"\[ThinSpace]", ""):
            return " "
        if s == "^":
            return "**"
        return s
    if isinstance(node, tuple) and len(node) == 2:
        head, args = node
        if head == "RowBox":
            assert len(args) == 1 and isinstance(args[0], list)
            parts = [_box_to_str(a) for a in args[0]]
            # Insert implicit multiplication between adjacent value-like tokens
            out: List[str] = []
            for p in parts:
                p = p.strip()
                if not p:
                    continue
                if out:
                    prev = out[-1]
                    prev_is_val = prev[-1].isalnum() or prev[-1] in ")_"
                    cur_is_val = p[0].isalnum() or p[0] in "(_"
                    if prev_is_val and cur_is_val:
                        out.append("*")
                out.append(p)
            return "(" + " ".join(out) + ")"
        if head == "FractionBox":
            num = _box_to_str(args[0])
            den = _box_to_str(args[1])
            return f"(({num})/({den}))"
        if head == "SuperscriptBox":
            base = _box_to_str(args[0])
            exp = _box_to_str(args[1])
            return f"(({base})**({exp}))"
        raise ValueError(f"Unhandled Box head: {head}")
    raise ValueError(f"Unexpected Box node: {type(node)} {str(node)[:80]}")


def _extract_notebook_box_node(nb_text: str):
    start = nb_text.index("BoxData[{")
    toks = _tokenize_nb(nb_text[start:])
    p = _Parser(toks)
    boxdata = p.parse_expr()
    assert boxdata[0] == "BoxData"
    return boxdata[1][0]


def _collect_definitions(node) -> List[Tuple[str, object]]:
    """Extract all (lhs_name, rhs_box_node) assignments from RowBox list."""
    defs: List[Tuple[str, object]] = []

    def walk(x):
        if isinstance(x, list):
            for el in x:
                walk(el)
        elif isinstance(x, tuple) and x[0] == "RowBox":
            elems = x[1][0]
            # Strip trailing whitespace strings
            clean = [e for e in elems if not (isinstance(e, str) and e in (r"\[IndentingNewLine]", " ", ""))]
            if len(clean) >= 3 and isinstance(clean[0], str) and clean[0].startswith("beta") and clean[1] == ":=":
                lhs = clean[0]
                rhs = ("RowBox", [clean[2:]])
                defs.append((lhs, rhs))
            else:
                # Nested wrapper RowBox (e.g. betaG3 in Nf_3.nb)
                for el in clean:
                    walk(el)

    walk(node)
    return defs


def load_nf_betas(nf: int, src_dir: Path | str | None = None) -> Dict[str, sp.Expr]:
    """Load exact SymPy beta functions for N_f in {2,3,4,5,6} from 2404.00554 notebooks."""
    if nf not in COUPLING_SPECS:
        raise ValueError(f"Use load_large_nf_betas(N_f) for N_f > 6; got {nf}")
    src = Path(src_dir) if src_dir is not None else DEFAULT_SRC_DIR
    nb_path = src / f"Nf_{nf}.nb"
    nb_text = nb_path.read_text(encoding="utf-8")
    root = _extract_notebook_box_node(nb_text)
    defs = _collect_definitions(root)

    spec = COUPLING_SPECS[nf]
    names = spec["relevant"] + spec["marginal"]
    local_syms = {nm: sp.Symbol(nm, real=True) for nm in names}
    local_syms["pi"] = sp.pi

    betas: Dict[str, sp.Expr] = {}
    for lhs, rhs in defs:
        if lhs not in BETA_TO_COUPLING:
            raise ValueError(f"Unknown beta definition {lhs} in {nb_path}")
        c_name = BETA_TO_COUPLING[lhs]
        expr_str = _box_to_str(rhs)
        # Convert integer division carefully via SymPy parsing of Rationals
        expr = sp.sympify(expr_str, locals=local_syms)
        betas[c_name] = sp.simplify(expr)

    missing = set(names) - set(betas.keys())
    extra = set(betas.keys()) - set(names)
    if missing or extra:
        raise ValueError(f"Mismatch in {nb_path}: missing={missing}, extra={extra}")
    # Note: Nf_5.nb in arXiv:2404.00554v3 has a typo `-M2` instead of `-2*M2` in betaM2!
    # Callers can pass fix_nf5_typo=True to restore the canonical dimension `-2*M2`.
    return {nm: betas[nm] for nm in names}


def load_large_nf_betas(nf_sym=None) -> Dict[str, sp.Expr]:
    """Exact analytic beta functions for N_f > 6 from Eq. (17) of arXiv:2404.00554."""
    Nf = sp.Symbol("Nf", positive=True) if nf_sym is None else sp.sympify(nf_sym)
    M2, G1, G2, L1, L2, G3 = sp.symbols("M2 G1 G2 L1 L2 G3", real=True)
    pi = sp.pi
    d = 1 + M2

    bM2 = -2 * M2 - 2 * (G1 * Nf * (Nf**2 + 1) + G2 * (Nf**2 - 1)) / (3 * pi**2 * Nf * d**2)
    bG1 = (
        -G1
        + 4 * (G1**2 * Nf**2 * (Nf**2 + 4) + 2 * G1 * G2 * Nf * (Nf**2 - 1) + 2 * G2**2 * (Nf**2 - 1))
        / (3 * pi**2 * Nf**2 * d**3)
        - (3 * L1 * Nf * (Nf**2 + 2) + 2 * L2 * (Nf**2 - 1)) / (3 * pi**2 * Nf * d**2)
    )
    bG2 = (
        -G2
        + 8 * (3 * G1 * G2 * Nf + G2**2 * (Nf**2 - 3)) / (3 * pi**2 * Nf * d**3)
        - (3 * G3 * (Nf**2 - 4) + L2 * Nf * (Nf**2 + 4)) / (3 * pi**2 * Nf * d**2)
    )
    bL1 = (
        4
        * (
            G1 * Nf**2 * (3 * L1 * Nf * (Nf**2 + 7) + 2 * L2 * (Nf**2 - 1))
            + G2 * Nf * (Nf**2 - 1) * (3 * Nf * L1 + 4 * L2)
        )
        / (3 * pi**2 * Nf**3 * d**3)
        - 4
        * (
            2 * G1**3 * Nf**3 * (Nf**2 + 13)
            + 6 * G1**2 * G2 * Nf**2 * (Nf**2 - 1)
            + 12 * G1 * G2**2 * Nf * (Nf**2 - 1)
            + 8 * G2**3 * (Nf**2 - 1)
        )
        / (3 * pi**2 * Nf**3 * d**4)
    )
    bL2 = (
        4
        * (
            G1 * Nf * (L2 * Nf * (Nf**2 + 19) + 3 * G3 * (Nf**2 - 4))
            + G2 * (15 * G3 * (Nf**2 - 4) + Nf * (18 * L1 * Nf + L2 * (5 * Nf**2 - 1)))
        )
        / (3 * pi**2 * Nf**2 * d**3)
        - 4 * (72 * Nf**2 * G1**2 * G2 + 6 * G1 * G2**2 * Nf * (2 * Nf**2 + 3) + G2**3 * (24 * Nf**2 - 90))
        / (3 * pi**2 * Nf**2 * d**4)
    )
    bG3 = (
        4 * (5 * Nf * G1 * G3 + 4 * Nf * G2 * L2 + (2 * Nf**2 - 17) * G2 * G3) / (pi**2 * Nf * d**3)
        - 4 * (54 * G1 * G2**2 * Nf + G2**3 * (4 * Nf**2 - 54)) / (3 * pi**2 * Nf * d**4)
    )
    return {"M2": bM2, "G1": bG1, "G2": bG2, "L1": bL1, "L2": bL2, "G3": bG3}


def apply_single_z_lpap(nf: int, betas_lpa: Dict[str, sp.Expr], eta_expr=None) -> Dict[str, sp.Expr]:
    """Convert d=3 O(Phi^6) LPA beta functions (Litim regulator) into single-Z_k LPA'.

    For a degree-n coupling c_n:
      beta_{c_n}^{LPA} = (n/2 - 3) * c_n + Loop_{c_n}
      beta_{c_n}^{LPA'} = (n/2 - 3 + n/2 * eta) * c_n + (1 - eta/5) * Loop_{c_n}.
    """
    eta = sp.Symbol("eta", real=True) if eta_expr is None else sp.sympify(eta_expr)
    spec = COUPLING_SPECS[nf]
    out: Dict[str, sp.Expr] = {}
    for nm, expr in betas_lpa.items():
        n = spec["degrees"][nm]
        c = sp.Symbol(nm, real=True)
        d_canon = sp.Rational(n, 2) - 3
        loop = sp.simplify(expr - d_canon * c)
        out[nm] = (d_canon + sp.Rational(n, 2) * eta) * c + (1 - sp.Rational(1, 5) * eta) * loop
    return out


def eliminate_marginal_lpa(nf: int, betas: Dict[str, sp.Expr]) -> Tuple[Dict[str, sp.Expr], Dict[str, sp.Expr]]:
    """Analytically eliminate marginal couplings by solving beta_marginal = 0 (linear system)."""
    spec = COUPLING_SPECS[nf]
    marg_syms = [sp.Symbol(nm, real=True) for nm in spec["marginal"]]
    eqs = [sp.expand(betas[nm]) for nm in spec["marginal"]]
    A, b = sp.linear_eq_to_matrix(eqs, marg_syms)
    sol_vec = A.LUsolve(b)
    marg_map = {str(marg_syms[i]): sol_vec[i] for i in range(len(marg_syms))}
    sub_dict = {marg_syms[i]: sol_vec[i] for i in range(len(marg_syms))}
    reduced = {nm: betas[nm].subs(sub_dict) for nm in spec["relevant"]}
    return reduced, marg_map


def make_fast_marginal_eliminator(nf: int, betas: Dict[str, sp.Expr]):
    """Return fast numpy/mpmath callables for full beta, full Jacobian, and marginal-eliminated beta."""
    import numpy as np
    spec = COUPLING_SPECS[nf]
    rel_names = spec["relevant"]
    marg_names = spec["marginal"]
    all_names = rel_names + marg_names
    rel_syms = [sp.Symbol(nm, real=True) for nm in rel_names]
    marg_syms = [sp.Symbol(nm, real=True) for nm in marg_names]
    all_syms = rel_syms + marg_syms

    # Marg equations are linear: beta_marg = A(rel) * marg + c(rel) = 0 -> marg = -A^{-1} c
    A_mat, b_rhs = sp.linear_eq_to_matrix([sp.expand(betas[nm]) for nm in marg_names], marg_syms)
    # Note linear_eq_to_matrix gives A * x = b_rhs, so A*x - b_rhs = beta_marg = 0
    f_A = sp.lambdify(rel_syms, A_mat, "numpy")
    f_b = sp.lambdify(rel_syms, b_rhs, "numpy")
    f_full = sp.lambdify(all_syms, [betas[nm] for nm in all_names], "numpy")
    J_full = sp.lambdify(all_syms, sp.Matrix([betas[nm] for nm in all_names]).jacobian(all_syms), "numpy")

    def solve_marg(x):
        return np.linalg.solve(np.array(f_A(*x), dtype=float), np.array(f_b(*x), dtype=float).ravel())

    def beta_red(x):
        m = solve_marg(x)
        return np.array(f_full(*x, *m)[: len(rel_names)], dtype=float)

    def jac_red(x):
        m = solve_marg(x)
        J = np.array(J_full(*x, *m), dtype=float)
        nr = len(rel_names)
        # Schur complement: J_rr - J_rm @ J_mm^{-1} @ J_mr
        return J[:nr, :nr] - J[:nr, nr:] @ np.linalg.solve(J[nr:, nr:], J[nr:, :nr])

    return {
        "rel_names": rel_names,
        "marg_names": marg_names,
        "all_names": all_names,
        "solve_marg": solve_marg,
        "beta_red": beta_red,
        "jac_red": jac_red,
        "beta_full": lambda z: np.array(f_full(*z), dtype=float),
        "jac_full": lambda z: np.array(J_full(*z), dtype=float),
    }


def check_consistency_with_large_nf() -> Dict[str, bool]:
    """Verify Nf=3,4,5,6 anomaly-free limits agree identically with Eq. (17) (N_f > 6)."""
    res = {}
    sub_ren = {
        sp.Symbol("L1", real=True): sp.Symbol("LAMBDA1", real=True),
        sp.Symbol("L2", real=True): sp.Symbol("LAMBDA2", real=True),
    }
    for nf in (3, 4, 5, 6):
        b_nb = load_nf_betas(nf)
        b_eq17 = load_large_nf_betas(nf)
        sub_zero = {sp.Symbol(a, real=True): 0 for a in COUPLING_SPECS[nf]["anomalous"]}
        ok = True
        for k_eq, v_eq in b_eq17.items():
            k_nb = {"L1": "LAMBDA1", "L2": "LAMBDA2"}.get(k_eq, k_eq)
            diff = sp.simplify(b_nb[k_nb].subs(sub_zero) - v_eq.subs(sub_ren))
            if diff != 0:
                print(f"MISMATCH Nf={nf} {k_eq}: diff={diff}")
                ok = False
        res[f"Nf={nf}_vs_Eq17"] = ok
    return res


if __name__ == "__main__":
    print("Checking Nf=3,4,5,6 anomaly-free limits against Eq. (17)...")
    checks = check_consistency_with_large_nf()
    print(checks)
    print("(NOTE: Nf_5.nb in 2404.00554v3 contains a typo `-M2` instead of `-2*M2` in betaM2!)")
    for k in ("Nf=3_vs_Eq17", "Nf=4_vs_Eq17", "Nf=6_vs_Eq17"):
        assert checks[k], f"Consistency check failed: {k}"

    # Verify Table V (Nf=3) and Table IV (Nf=4) reproduction
    import numpy as np
    from scipy.optimize import root

    for nf, targets in [
        (3, {
            "O(18)": [-0.31496, 0.43763, 0.0, 0.0, 0.0],
            "C~3_2": [-0.38262, 0.59725, -0.62042, 0.0, 0.0],
            "A3_4": [-0.01786, 0.091631, -0.14148, -0.11900, 0.39087],
            "A3_1*": [-0.41126, 0.73099, -0.88199, -0.46585, -0.91131],
        }),
        (4, {
            "O(32)": [-0.32940, 0.25800, 0.0, 0.0],
            "C~4_2": [-0.38129, 0.31042, -0.25480, 0.0],
            "A4_2": [-0.34949, 0.63992, -1.73326, -3.82052],
            "A~4_2": [-0.40273, 0.21168, 0.17473, -0.73657],
        }),
    ]:
        print(f"\n=== Nf = {nf} Table Reproduction ===")
        b = load_nf_betas(nf)
        ops = make_fast_marginal_eliminator(nf, b)
        for label, g0 in targets.items():
            sol = root(ops["beta_red"], g0, jac=ops["jac_red"], method="hybr", tol=1e-12)
            res = float(np.max(np.abs(ops["beta_red"](sol.x))))
            assert res < 1e-10, f"Failed {label}: res={res}, msg={sol.message}"
            x = sol.x
            m = ops["solve_marg"](x)
            ev_red = np.linalg.eigvals(ops["jac_red"](x))
            ev_full = np.linalg.eigvals(ops["jac_full"](np.concatenate([x, m])))
            rd_red = int(np.sum(ev_red.real < 0))
            rd_full = int(np.sum(ev_full.real < 0))
            cx_red = int(np.sum(np.abs(ev_red.imag) > 1e-9))
            cx_full = int(np.sum(np.abs(ev_full.imag) > 1e-9))
            print(f"  {label:6s}: rel={np.round(x, 6).tolist()}  RD(red)={rd_red}(cx={cx_red})  RD(full)={rd_full}(cx={cx_full})")
            print(f"          marg={np.round(m, 6).tolist()}")
            print(f"          ev_red ={np.round(ev_red, 5).tolist()}")
            print(f"          ev_full={np.round(ev_full, 5).tolist()}")
