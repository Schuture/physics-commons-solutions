"""Exact symbolic engine for the superform algebra Omega^bullet(R^{D|1}).

Represents multilinear differential operators acting on k superfield inputs
F_1(x_1, c, C^mu, M), ..., F_k(x_k, c, C^mu, M) evaluated at the same point x,
in arbitrary spacetime dimension D (no Gram relations assumed).

Each basis term is represented as a monomial:
  coeff * c^p * M^m * C^{idx_1} ... C^{idx_r} * [scalar contractions]
where:
  - c is odd (p in {0, 1}), ghost G=1, form-degree N=0
  - M is even (m >= 0), ghost G=2, form-degree N=1
  - C^mu is odd (sorted tuple of vector indices, antisymmetric), G=1, N=1
  - Each input F_a is a homogeneous monomial in (c, C, M) multiplied by a
    smooth function f_a(x) represented via momentum k_a^mu (i.e. d_mu f_a <-> k_a^mu f_a).
    To handle general vector/tensor components (e.g. A_a^mu, E_a^mu, or arbitrary
    degree-n forms omega_{a, mu_1...mu_n} C^{mu_1}...C^{mu_n}), we represent
    each input's component tensor as a product of formal symbolic polarization
    vectors eps_{a,j}^mu (or totally antisymmetric form legs via dummy contracted
    indices!).

Even better: we encode ANY homogeneous component of Omega^bullet(R^{D|1}) with
superform degree N_a = r_a + m_a (r_a copies of C, m_a copies of M) and c-power
p_a in {0, 1} by writing:
  F_a = c^{p_a} * M^{m_a} * (u_{a,1}.C) * (u_{a,2}.C) * ... * (u_{a,r_a}.C) * e^{k_a.x}
where u_{a,1}, ..., u_{a,r_a} are generic commuting vector symbols (their
exterior product represents a generic completely antisymmetric r_a-tensor —
actually a sum of factorized decomposable r_a-forms spans ALL r_a-forms linearly
in arbitrary D, because every alternating tensor is a sum of wedge products!).

And because our maps are polynomial in (D, dot products u.v, u.k, k.k) and
linear in each u_{a,j}, checking vanishing on generic u_{a,j} (in D > sum r_a)
proves vanishing on ALL arbitrary r_a-forms in EVERY dimension D!
(Wait: D itself appears explicitly when contracting eta^{mu nu} eta_{mu nu} = D;
keeping D symbolic proves validity for ALL D simultaneously!)

Ghost number G = p + r + 2*m.
Superform degree N = r + m.
Wait: in 2601.02478 Fig. 1, (p_fig, q_fig) = (N, G-N) = (r+m, p+m).
Note c^2 = 0, so p in {0, 1}.
"""

from __future__ import annotations
from dataclasses import dataclass
from typing import Dict, Tuple, List, Iterable
import sympy as sp

# Atom representing a single vector factor in a wedge product or contraction.
# Either:
#   ('u', slot, leg)  -> generic vector u_{slot, leg}^mu (for input `slot`, leg index)
#   ('k', slot)       -> momentum / derivative k_{slot}^mu (acting on input `slot`)
# Note: in our polynomial superform convention, d/dx^mu replaces k_sum^mu.
Vec = Tuple

# Basis key for a superform monomial:
#   c_pow: int in {0, 1}
#   m_pow: int >= 0
#   c_factors: tuple of Vecs (representing (v_1.C) ^ (v_2.C) ^ ... ^ (v_r.C))
#   Note: (v.C) is Grassmann-ODD even though v is commuting!
#   So swapping two Vecs in c_factors flips the sign, and duplicates vanish.
#   We also allow dummy contracted vector pairs? We can represent a vector
#   coefficient directly inside c_factors, OR represent contractions in `dots`:
#   dots: sorted tuple of canonical pairs (v1, v2) representing (v1 . v2),
#         or ('D',) is just SymPy symbol D in the coefficient!
#   Wait: what if an operator leaves an uncontracted index like d/dC^mu on one side
#   and d/dC_mu on the other? That IMMEDIATELY contracts the two Vecs into a dot!
#   Because every F_a is a Lorentz scalar superform (all indices contracted with C^mu),
#   every valid Lorentz-covariant operator produces ONLY scalar contractions (v1.v2)
#   and (v.C) wedge factors, plus explicit powers of D = eta^mu_mu (if d/dC^mu hits C_mu)!

D_sym = sp.Symbol('D')


def canon_pair(v1: Vec, v2: Vec) -> Tuple[Vec, Vec]:
    return (v1, v2) if v1 <= v2 else (v2, v1)


def _sort_wedge(factors: Tuple[Vec, ...]) -> Tuple[int, Tuple[Vec, ...]]:
    """Sort odd (v.C) factors, returning (sign, sorted_tuple). Returns (0, ()) on duplicate."""
    arr = list(factors)
    sign = 1
    n = len(arr)
    for i in range(n):
        for j in range(i + 1, n):
            if arr[i] == arr[j]:
                return 0, ()
            if arr[i] > arr[j]:
                arr[i], arr[j] = arr[j], arr[i]
                sign = -sign
    return sign, tuple(arr)


def dot_expr(v1: Vec, v2: Vec) -> sp.Expr:
    a, b = canon_pair(v1, v2)
    return sp.Symbol(f"({vec_str(a)}.{vec_str(b)})")


def vec_str(v: Vec) -> str:
    if v[0] == 'k':
        return f"k{v[1]}"
    if v[0] == 'u':
        return f"u{v[1]}_{v[2]}"
    return str(v)


# Representation of a SuperForm expression:
# dict mapping (c_pow: int, m_pow: int, c_factors: Tuple[Vec, ...]) -> sp.Expr (polynomial in dots and D)
# WAIT: we also need to track WHICH total momentum vector sits on the output so
# that differential operators (d, d^dagger, square, partial^mu) can act on the
# output!
# Since every term in a k-input operator acting on (F_1, ..., F_k) has TOTAL
# momentum K = k_1 + k_2 + ... + k_k (Wait: operators only differentiate inputs,
# so total derivative on output is always K = sum of momenta of the inputs that
# entered!), we track `slots: Tuple[int, ...]` (the set of input slots present).
# In fact, storing `k_slots` as a frozenset of ints isn't even needed if every
# k-input map outputs a form with total momentum k_1 + ... + k_k!
# Wait: for partial compositions f(g(F_1, F_2), F_3), we just treat the output of
# g(F_1, F_2) as having derivative k_1 + k_2! Since we expand derivatives linearly:
#   d/dx^mu (e^{(k_1+k_2).x}) = (k_1^mu + k_2^mu) e^{(k_1+k_2).x},
# we can simply pass `k_vecs = (k_1, k_2)` as a list of momentum Vecs whose sum is K!

@dataclass(frozen=True)
class Form:
    """Linear combination of superform monomials at fixed total momentum K = sum k_vecs."""
    terms: Dict[Tuple[int, int, Tuple[Vec, ...]], sp.Expr]
    k_vecs: Tuple[Vec, ...]

    @staticmethod
    def zero(k_vecs: Tuple[Vec, ...]) -> 'Form':
        return Form({}, k_vecs)

    @staticmethod
    def from_terms(raw: Dict[Tuple[int, int, Tuple[Vec, ...]], sp.Expr], k_vecs: Tuple[Vec, ...]) -> 'Form':
        cleaned = {}
        for (cp, mp, cf), coef in raw.items():
            if cp >= 2 or cp < 0 or mp < 0:
                continue
            s, scf = _sort_wedge(cf)
            if s == 0:
                continue
            c = sp.expand(coef) * s
            if c == 0:
                continue
            key = (cp, mp, scf)
            if key in cleaned:
                nc = sp.expand(cleaned[key] + c)
                if nc == 0:
                    del cleaned[key]
                else:
                    cleaned[key] = nc
            else:
                cleaned[key] = c
        return Form(cleaned, k_vecs)

    def is_zero(self) -> bool:
        return len(self.terms) == 0

    def __add__(self, other: 'Form') -> 'Form':
        assert set(self.k_vecs) == set(other.k_vecs) or self.is_zero() or other.is_zero(), \
            f"k_vecs mismatch: {self.k_vecs} vs {other.k_vecs}"
        kv = self.k_vecs if not self.is_zero() else other.k_vecs
        out = dict(self.terms)
        for key, coef in other.terms.items():
            if key in out:
                nc = sp.expand(out[key] + coef)
                if nc == 0:
                    del out[key]
                else:
                    out[key] = nc
            else:
                out[key] = coef
        return Form(out, kv)

    def __sub__(self, other: 'Form') -> 'Form':
        return self + other.scale(-1)

    def __neg__(self) -> 'Form':
        return self.scale(-1)

    def scale(self, factor) -> 'Form':
        f = sp.sympify(factor)
        if f == 0 or self.is_zero():
            return Form.zero(self.k_vecs)
        out = {}
        for key, coef in self.terms.items():
            nc = sp.expand(coef * f)
            if nc != 0:
                out[key] = nc
        return Form(out, self.k_vecs)

    def degrees(self) -> set:
        """Set of (G, N) pairs present."""
        return {(cp + len(cf) + 2 * mp, len(cf) + mp) for (cp, mp, cf) in self.terms}

    def ghost_deg(self) -> int:
        ds = {g for g, _ in self.degrees()}
        assert len(ds) <= 1, f"Inhomogeneous ghost degree: {ds}"
        return next(iter(ds)) if ds else 0

    def is_in_ideal(self) -> bool:
        """True iff every nonzero term has superform degree N = #C + #M >= 2."""
        return all(len(cf) + mp >= 2 for (_, mp, cf) in self.terms)

    def mod_ideal(self) -> 'Form':
        """Project onto Omega^0 + Omega^1 (drop N >= 2)."""
        return Form({k: v for k, v in self.terms.items() if len(k[2]) + k[1] < 2}, self.k_vecs)

    def ideal_part(self) -> 'Form':
        """Return only N >= 2 terms."""
        return Form({k: v for k, v in self.terms.items() if len(k[2]) + k[1] >= 2}, self.k_vecs)

    def pretty(self) -> str:
        if self.is_zero():
            return "0"
        parts = []
        for (cp, mp, cf), coef in sorted(self.terms.items()):
            mon = ""
            if cp: mon += "c "
            if mp == 1: mon += "M "
            elif mp > 1: mon += f"M^{mp} "
            for v in cf:
                mon += f"({vec_str(v)}.C) "
            parts.append(f"[{coef}] {mon.strip()}")
        return " + ".join(parts)


def make_input(slot: int, c_pow: int, r: int, m_pow: int) -> Form:
    """Create a generic superform monomial in slot `slot`:
    c^{c_pow} * M^{m_pow} * (u_{slot,0}.C) ^ ... ^ (u_{slot,r-1}.C) * e^{k_{slot}.x}
    """
    cf = tuple(('u', slot, j) for j in range(r))
    return Form.from_terms({(c_pow, m_pow, cf): sp.Integer(1)}, (('k', slot),))


# --- Primitive graded operations on Form ---

def wedge(f1: Form, f2: Form) -> Form:
    """Pointwise graded-commutative product of superforms.
    c and (v.C) are odd; M is even.
    Move f1's factors to the left of f2's:
      c_1^p1 M_1^m1 (C_1^{r1}) * c_2^p2 M_2^m2 (C_2^{r2})
      = (-1)^{r1 * p2} c^{p1+p2} M^{m1+m2} (C_1^{r1} C_2^{r2})
    """
    kv = f1.k_vecs + f2.k_vecs
    out: Dict[Tuple[int, int, Tuple[Vec, ...]], sp.Expr] = {}
    for (p1, m1, c1), a1 in f1.terms.items():
        for (p2, m2, c2), a2 in f2.terms.items():
            if p1 + p2 >= 2:
                continue
            sgn = -1 if (len(c1) * p2) % 2 else 1
            key = (p1 + p2, m1 + m2, c1 + c2)
            out[key] = out.get(key, sp.Integer(0)) + sgn * a1 * a2
    return Form.from_terms(out, kv)


def mul_c_left(f: Form) -> Form:
    out = {}
    for (p, m, cf), a in f.terms.items():
        if p == 0:
            out[(1, m, cf)] = a
    return Form(out, f.k_vecs)


def mul_M_left(f: Form) -> Form:
    return Form({(p, m + 1, cf): a for (p, m, cf), a in f.terms.items()}, f.k_vecs)


def mul_vC_left(v: Vec, f: Form) -> Form:
    """Left multiplication by (v.C). Moves past c^p with sign (-1)^p."""
    raw = {}
    for (p, m, cf), a in f.terms.items():
        sgn = -1 if p == 1 else 1
        raw[(p, m, (v,) + cf)] = raw.get((p, m, (v,) + cf), sp.Integer(0)) + sgn * a
    return Form.from_terms(raw, f.k_vecs)


def d_dc_left(f: Form) -> Form:
    """Left derivative b = d/dc. Since c is leftmost in canonical form, just drops c!"""
    out = {}
    for (p, m, cf), a in f.terms.items():
        if p == 1:
            out[(0, m, cf)] = a
    return Form(out, f.k_vecs)


def d_dC_dot_vec_left(v: Vec, f: Form) -> Form:
    """Left operator v^mu * d/dC^mu.
    Passes c^p with sign (-1)^p; hits the j-th factor (w.C) with sign (-1)^j
    and yields scalar factor (v.w).
    """
    raw = {}
    for (p, m, cf), a in f.terms.items():
        base_sgn = -1 if p == 1 else 1
        for j, w in enumerate(cf):
            sgn = base_sgn * (-1 if j % 2 else 1)
            new_cf = cf[:j] + cf[j + 1:]
            key = (p, m, new_cf)
            raw[key] = raw.get(key, sp.Integer(0)) + sgn * a * dot_expr(v, w)
    return Form.from_terms(raw, f.k_vecs)


def d_dC_contract_bilin(f1: Form, f2: Form) -> Form:
    """Computes (d/dC^mu F_1) . (d/dC_mu F_2) where d/dC^mu acts from the RIGHT on F_1?
    Wait — be 100% explicit about LEFT derivative convention:
      contract_left(F_1, F_2) := (d_L/dC^mu F_1) * (d_L/dC_mu F_2)
    where * is the graded wedge product!
    Each pair (w_1 in cf_1, w_2 in cf_2) contracts to (w_1 . w_2).
    """
    kv = f1.k_vecs + f2.k_vecs
    raw = {}
    for (p1, m1, c1), a1 in f1.terms.items():
        s1_base = -1 if p1 == 1 else 1
        for (p2, m2, c2), a2 in f2.terms.items():
            if p1 + p2 >= 2:
                continue
            s2_base = -1 if p2 == 1 else 1
            for j1, w1 in enumerate(c1):
                nc1 = c1[:j1] + c1[j1 + 1:]
                s1 = s1_base * (-1 if j1 % 2 else 1)
                # moving c2^p2 past nc1 (length len(c1)-1)
                s_merge = -1 if (len(nc1) * p2) % 2 else 1
                for j2, w2 in enumerate(c2):
                    nc2 = c2[:j2] + c2[j2 + 1:]
                    s2 = s2_base * (-1 if j2 % 2 else 1)
                    key = (p1 + p2, m1 + m2, nc1 + nc2)
                    raw[key] = raw.get(key, sp.Integer(0)) + (s1 * s2 * s_merge) * a1 * a2 * dot_expr(w1, w2)
    return Form.from_terms(raw, kv)


def d_dC2_contract_bilin(f1: Form, f2: Form) -> Form:
    """Computes (d_L/dC^mu d_L/dC^nu F_1) * (d_L/dC_mu d_L/dC_nu F_2).
    Wait: d_L/dC^mu (d_L/dC^nu F) hits nu first (pos j2), then mu (pos j1 in remaining);
    in F_2 we hit nu' (pos l2), then mu' (pos l1 in remaining), and contract
    (w_{j1}.w_{l1}) * (w_{j2}.w_{l2})!
    Notice for a 2-form (u1.C)(u2.C):
      d/dC^mu d/dC^nu [(u1.C)(u2.C)] = d/dC^mu [u1^nu (u2.C) - (u1.C) u2^nu]
                                      = u1^nu u2^mu - u2^nu u1^mu.
    So contracting with [(v1.C)(v2.C)] gives:
      (u1^nu u2^mu - u2^nu u1^mu)(v1_nu v2_mu - v2_nu v1_mu)
      = 2 [(u1.v1)(u2.v2) - (u1.v2)(u2.v1)].
    Let's verify that directly from the ordered double left-derivative!
    """
    kv = f1.k_vecs + f2.k_vecs
    raw = {}
    for (p1, m1, c1), a1 in f1.terms.items():
        if len(c1) < 2:
            continue
        for (p2, m2, c2), a2 in f2.terms.items():
            if len(c2) < 2 or p1 + p2 >= 2:
                continue
            # Double left derivative (d_mu d_nu) passes c^p twice: sign (-1)^{2p} = +1!
            for j2, w1_nu in enumerate(c1):
                s1_nu = -1 if j2 % 2 else 1
                rem1 = c1[:j2] + c1[j2 + 1:]
                for j1, w1_mu in enumerate(rem1):
                    s1_mu = -1 if j1 % 2 else 1
                    nc1 = rem1[:j1] + rem1[j1 + 1:]
                    s_merge = -1 if (len(nc1) * p2) % 2 else 1
                    for l2, w2_nu in enumerate(c2):
                        s2_nu = -1 if l2 % 2 else 1
                        rem2 = c2[:l2] + c2[l2 + 1:]
                        for l1, w2_mu in enumerate(rem2):
                            s2_mu = -1 if l1 % 2 else 1
                            nc2 = rem2[:l1] + rem2[l1 + 1:]
                            key = (p1 + p2, m1 + m2, nc1 + nc2)
                            coef = (s1_nu * s1_mu * s2_nu * s2_mu * s_merge) * a1 * a2 * dot_expr(w1_mu, w2_mu) * dot_expr(w1_nu, w2_nu)
                            raw[key] = raw.get(key, sp.Integer(0)) + coef
    return Form.from_terms(raw, kv)


def box_op(f: Form) -> Form:
    """Wave operator box = partial^mu partial_mu = (sum k_vecs)^2."""
    s = sp.Integer(0)
    kv = f.k_vecs
    for i, ki in enumerate(kv):
        for j, kj in enumerate(kv):
            s += dot_expr(ki, kj)
    return f.scale(s)


def d_op(f: Form) -> Form:
    """d = C^mu partial_mu + M d/dc."""
    res = mul_M_left(d_dc_left(f))
    for k in f.k_vecs:
        res = res + mul_vC_left(k, f)
    return res


def d_dag_op(f: Form) -> Form:
    """d^dagger = partial^mu d/dC^mu."""
    res = Form.zero(f.k_vecs)
    for k in f.k_vecs:
        res = res + d_dC_dot_vec_left(k, f)
    return res


def Delta_op(f: Form) -> Form:
    """Delta = c box - M d^dagger."""
    return mul_c_left(box_op(f)) - mul_M_left(d_dag_op(f))


def Q_op(f: Form) -> Form:
    """Q = d + Delta."""
    return d_op(f) + Delta_op(f)


def b_op(f: Form) -> Form:
    """b = d/dc."""
    return d_dc_left(f)


def h_op(f: Form) -> Form:
    """h = c d^dagger."""
    return mul_c_left(d_dag_op(f))


def mu_op(f1: Form, f2: Form) -> Form:
    """Transported product mu = e^h o wedge o (e^{-h} x e^{-h}).
    Compute directly from the definition so Koszul signs are 100% guaranteed!
    Since h^2 = 0, e^h = 1 + h and e^{-h} = 1 - h.
    """
    term1 = wedge(f1, f2)
    term2 = h_op(wedge(f1, f2))
    term3 = -wedge(h_op(f1), f2)
    term4 = -wedge(f1, h_op(f2))
    return term1 + term2 + term3 + term4


def beta2_op(f1: Form, f2: Form) -> Form:
    """Strict BV^box bracket beta_2 = [b, mu].
    For degree -1 operator b and degree 0 map mu:
      [b, mu](f1, f2) = b(mu(f1, f2)) - mu(b(f1), f2) - (-1)^{|f1|} mu(f1, b(f2))
    Wait: since |b| = -1, |mu| = 0, graded commutator in Hom is:
      d_b(mu) = b o mu - (-1)^{0} mu o b_tensor = b o mu - mu o (b x 1 + 1 x b).
    Notice with Koszul rule (1 x b)(f1 x f2) = (-1)^{|f1|} f1 x b(f2).
    Check graded symmetry: since b, mu obey |mu|=0, |b|=-1,
      beta_2(f1, f2) = (-1)^{|f1||f2|} beta_2(f2, f1) or shifted symmetric!
      Wait: in 2212.04513 Eq. (B.1)-(B.2):
        (-1)^{|f1|} [b, m_2](f1, f2) = (-1)^{|f1|} b m_2(f1, f2) - (-1)^{|f1|} m_2(b f1, f2) - m_2(f1, b f2)
      is graded symmetric! Let's verify both conventions in tests!
    """
    g1 = f1.ghost_deg()
    s = -1 if g1 % 2 else 1
    return b_op(mu_op(f1, f2)) - mu_op(b_op(f1), f2) - mu_op(f1, b_op(f2)).scale(s)


def comm_b(map2, f1: Form, f2: Form) -> Form:
    """[b, map2](f1, f2) for even-degree bilinear map2 (|map2| even)."""
    g1 = f1.ghost_deg()
    s = -1 if g1 % 2 else 1
    return b_op(map2(f1, f2)) - map2(b_op(f1), f2) - map2(f1, b_op(f2)).scale(s)


def comm_b_odd(map2, f1: Form, f2: Form) -> Form:
    """[b, map2](f1, f2) for odd-degree bilinear map2 (|map2| odd): b o m + m o (b x 1 + 1 x b)."""
    g1 = f1.ghost_deg()
    s = -1 if g1 % 2 else 1
    return b_op(map2(f1, f2)) + map2(b_op(f1), f2) + map2(f1, b_op(f2)).scale(s)


def partial_bilin(map2, deg: int, f1: Form, f2: Form) -> Form:
    """partial(map2) = [Q, map2] = Q o map2 - (-1)^deg map2 o (Q x 1 + 1 x Q)."""
    g1 = f1.ghost_deg()
    s1 = -1 if g1 % 2 else 1
    sgn = -1 if deg % 2 else 1
    return Q_op(map2(f1, f2)) - (map2(Q_op(f1), f2) + map2(f1, Q_op(f2)).scale(s1)).scale(sgn)


def partial_trilin(map3, deg: int, f1: Form, f2: Form, f3: Form) -> Form:
    """partial(map3) = [Q, map3] = Q o map3 - (-1)^deg map3 o (Q x 1 x 1 + 1 x Q x 1 + 1 x 1 x Q)."""
    g1 = f1.ghost_deg()
    g2 = f2.ghost_deg()
    s1 = -1 if g1 % 2 else 1
    s12 = -1 if (g1 + g2) % 2 else 1
    sgn = -1 if deg % 2 else 1
    inner = map3(Q_op(f1), f2, f3) + map3(f1, Q_op(f2), f3).scale(s1) + map3(f1, f2, Q_op(f3)).scale(s12)
    return Q_op(map3(f1, f2, f3)) - inner.scale(sgn)


def comm_b_trilin(map3, deg: int, f1: Form, f2: Form, f3: Form) -> Form:
    """[b, map3] = b o map3 - (-1)^deg map3 o (b x 1 x 1 + 1 x b x 1 + 1 x 1 x b)."""
    g1 = f1.ghost_deg()
    g2 = f2.ghost_deg()
    s1 = -1 if g1 % 2 else 1
    s12 = -1 if (g1 + g2) % 2 else 1
    sgn = -1 if deg % 2 else 1
    inner = map3(b_op(f1), f2, f3) + map3(f1, b_op(f2), f3).scale(s1) + map3(f1, f2, b_op(f3)).scale(s12)
    return b_op(map3(f1, f2, f3)) - inner.scale(sgn)


def box_comm_bilin(map2, f1: Form, f2: Form) -> Form:
    return box_op(map2(f1, f2)) - map2(box_op(f1), f2) - map2(f1, box_op(f2))


def box_comm_trilin(map3, f1: Form, f2: Form, f3: Form) -> Form:
    return box_op(map3(f1, f2, f3)) - map3(box_op(f1), f2, f3) - map3(f1, box_op(f2), f3) - map3(f1, f2, box_op(f3))


def theta2_2601(f1: Form, f2: Form) -> Form:
    """theta_2 from arXiv:2601.02478 Eq. (21).
    theta_2(F, chi) = (-1)^{|F|} (dF/dC^mu)(dchi/dC_mu)  for F in K, chi in I
    theta_2(chi1, chi2) = -(1/2) M (d^2 chi1 / dC^mu dC^nu)(d^2 chi2 / dC_mu dC_nu)
    and 0 on K x K.
    We also symmetrize properly on (chi, F):
      theta_2(chi, F) = (-1)^{|F||chi|} theta_2(F, chi)
    because theta_2 has degree -2 (even!).
    """
    k1, k2 = f1.mod_ideal(), f2.mod_ideal()
    i1, i2 = f1.ideal_part(), f2.ideal_part()
    res = Form.zero(f1.k_vecs + f2.k_vecs)
    # (K, I)
    if not k1.is_zero() and not i2.is_zero():
        for key1, a1 in k1.terms.items():
            ff1 = Form({key1: a1}, f1.k_vecs)
            g1 = ff1.ghost_deg()
            s = -1 if g1 % 2 else 1
            res = res + d_dC_contract_bilin(ff1, i2).scale(s)
    # (I, K) -> (-1)^{|chi||F|} theta_2(F, chi)
    if not i1.is_zero() and not k2.is_zero():
        for key2, a2 in k2.terms.items():
            ff2 = Form({key2: a2}, f2.k_vecs)
            g2 = ff2.ghost_deg()
            for key1, a1 in i1.terms.items():
                ii1 = Form({key1: a1}, f1.k_vecs)
                g1 = ii1.ghost_deg()
                sym = -1 if (g1 * g2) % 2 else 1
                s = -1 if g2 % 2 else 1
                # Swap order to (ff2, ii1) and restore k_vecs order (same set)
                term = d_dC_contract_bilin(ff2, ii1).scale(sym * s)
                term = Form(term.terms, f1.k_vecs + f2.k_vecs)
                res = res + term
    # (I, I)
    if not i1.is_zero() and not i2.is_zero():
        res = res + mul_M_left(d_dC2_contract_bilin(i1, i2)).scale(-sp.Rational(1, 2))
    return res


def f2_2601(f1: Form, f2: Form) -> Form:
    """f_2 = c * theta_2 (degree -1, graded symmetric!)."""
    return mul_c_left(theta2_2601(f1, f2))


def m2_2601(f1: Form, f2: Form) -> Form:
    """m_2 = mu + partial(f_2) = mu + Q o f_2 + f_2 o (Q x 1 + 1 x Q)."""
    return mu_op(f1, f2) + partial_bilin(f2_2601, -1, f1, f2)


def b2_2601(f1: Form, f2: Form) -> Form:
    """b_2 = [b, m_2] (degree -1)."""
    return comm_b(m2_2601, f1, f2)


def m3_2601(f1: Form, f2: Form, f3: Form) -> Form:
    """m_3 from arXiv:2601.02478 Eq. (24):
      m_3 = mu o (f_2 x 1 - 1 x f_2) + f_2 o (mu x 1 - 1 x mu) + (partial f_2) o (f_2 x 1 - 1 x f_2)
    Careful with Koszul signs for (1 x f_2)(f1, f2, f3) = (-1)^{|f1|} (f1, f_2(f2, f3))
    since |f_2| = -1!
    """
    g1 = f1.ghost_deg()
    s1 = -1 if g1 % 2 else 1
    df2 = lambda a, b: partial_bilin(f2_2601, -1, a, b)
    t1 = mu_op(f2_2601(f1, f2), f3) - mu_op(f1, f2_2601(f2, f3)).scale(s1)
    t2 = f2_2601(mu_op(f1, f2), f3) - f2_2601(f1, mu_op(f2, f3))
    t3 = df2(f2_2601(f1, f2), f3) - df2(f1, f2_2601(f2, f3)).scale(s1)
    return t1 + t2 + t3


def m3h_from_m3(m3, f1: Form, f2: Form, f3: Form) -> Form:
    """Hook part of m_3: 2601.02478 Eq. (30) says
      m_3(1,2,3) = m_{3h}(1,2|3) - m_{3h}(2,3|1)
    with m_{3h}(1,2|3) graded antisymmetric in (1,2) (Wait: for A_i of degree 1!).
    Recall the general formula:
      m_{3h}(1,2|3) = (1/3) (m_3(1,2,3) - (-1)^{|1||2|} m_3(2,1,3))  [check signs!]
    Let's test this against Eq. (24) directly!
    """
    g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
    s12 = -1 if (g1 * g2) % 2 else 1
    a = m3(f1, f2, f3)
    b = Form(m3(f2, f1, f3).terms, a.k_vecs).scale(s12)
    return (a - b).scale(sp.Rational(1, 3))
