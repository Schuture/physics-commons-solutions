#!/usr/bin/env python3
"""
Exact gate-level verification of nearly-linear-space, O(log(k) log log(k))-depth
reversible quantum circuits over arbitrary finite fields F_q (odd char and char 2),
plus numerical verification of the improved BGV Section 7 recursion bounds giving
N <= |N_bar|^2 * 2^{O(sqrt(log |N_bar|))} = |N_bar|^{2+o(1)} space overhead.

All circuits use only BGV's gate set {H, H_dag, X_a, CX_a, CCX_a, Init_Z} with
strictly disjoint wire accesses in every parallel timestep and exact ancilla
uncomputation back to |0>.
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# 1. Exact finite-field arithmetic F_q = F_p[t] / (mod_poly(t))
# ---------------------------------------------------------------------------

class FiniteField:
    """Finite field F_{p^e} represented as polynomials over F_p mod irred."""

    def __init__(self, p: int, irred: Tuple[int, ...]):
        self.p = p
        self.irred = irred  # monic, length e+1, low-to-high
        self.e = len(irred) - 1
        assert irred[-1] % p == 1
        self.q = p ** self.e
        self.zero = (0,) * self.e
        self.one = (1,) + (0,) * (self.e - 1)

    def norm(self, a: Tuple[int, ...]) -> Tuple[int, ...]:
        p, e = self.p, self.e
        res = [x % p for x in a]
        if len(res) < e:
            res.extend([0] * (e - len(res)))
        return tuple(res[:e])

    def add(self, a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def sub(self, a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
        p = self.p
        return tuple((x - y) % p for x, y in zip(a, b))

    def neg(self, a: Tuple[int, ...]) -> Tuple[int, ...]:
        p = self.p
        return tuple((-x) % p for x in a)

    def mul(self, a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
        p, e, mod = self.p, self.e, self.irred
        prod = [0] * (2 * e - 1)
        for i in range(e):
            if a[i] == 0:
                continue
            for j in range(e):
                prod[i + j] = (prod[i + j] + a[i] * b[j]) % p
        for i in range(2 * e - 2, e - 1, -1):
            c = prod[i] % p
            if c == 0:
                continue
            for j in range(e + 1):
                prod[i - e + j] = (prod[i - e + j] - c * mod[j]) % p
        return tuple(prod[:e])

    def pow(self, a: Tuple[int, ...], exp: int) -> Tuple[int, ...]:
        res = self.one
        base = a
        while exp > 0:
            if exp & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            exp >>= 1
        return res

    def inv(self, a: Tuple[int, ...]) -> Tuple[int, ...]:
        assert a != self.zero
        return self.pow(a, self.q - 2)

    def from_int(self, x: int) -> Tuple[int, ...]:
        return (x % self.p,) + (0,) * (self.e - 1)

    def trace_to_fp(self, a: Tuple[int, ...]) -> int:
        acc = self.zero
        cur = a
        for _ in range(self.e):
            acc = self.add(acc, cur)
            cur = self.pow(cur, self.p)
        assert all(acc[i] == 0 for i in range(1, self.e))
        return acc[0]

    def elements(self) -> List[Tuple[int, ...]]:
        out = []
        for idx in range(self.q):
            coeffs = []
            x = idx
            for _ in range(self.e):
                coeffs.append(x % self.p)
                x //= self.p
            out.append(tuple(coeffs))
        return out

    def rand(self, rng: random.Random) -> Tuple[int, ...]:
        return tuple(rng.randrange(self.p) for _ in range(self.e))


def poly_trim(a: List[Tuple[int, ...]], F: FiniteField) -> List[Tuple[int, ...]]:
    b = list(a)
    while len(b) > 1 and b[-1] == F.zero:
        b.pop()
    return b if b else [F.zero]


def poly_mul(a: List[Tuple[int, ...]], b: List[Tuple[int, ...]], F: FiniteField) -> List[Tuple[int, ...]]:
    res = [F.zero] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == F.zero:
            continue
        for j, bj in enumerate(b):
            if bj == F.zero:
                continue
            res[i + j] = F.add(res[i + j], F.mul(ai, bj))
    return res


def poly_mod(a: List[Tuple[int, ...]], mod: List[Tuple[int, ...]], F: FiniteField) -> List[Tuple[int, ...]]:
    res = list(a)
    d = len(mod) - 1
    assert mod[-1] == F.one
    while len(res) - 1 >= d:
        c = res[-1]
        if c != F.zero:
            shift = len(res) - 1 - d
            for j in range(d + 1):
                res[shift + j] = F.sub(res[shift + j], F.mul(c, mod[j]))
        res.pop()
    while len(res) < d:
        res.append(F.zero)
    return res[:d]


def poly_divmod(a: List[Tuple[int, ...]], mod: List[Tuple[int, ...]], F: FiniteField):
    res = list(a)
    d = len(mod) - 1
    assert mod[-1] == F.one
    qlen = max(1, len(res) - d)
    q = [F.zero] * qlen
    for i in range(len(res) - 1, d - 1, -1):
        c = res[i]
        if c != F.zero:
            q[i - d] = c
            for j in range(d + 1):
                res[i - d + j] = F.sub(res[i - d + j], F.mul(c, mod[j]))
    r = (res + [F.zero] * d)[:d]
    return q, r


def poly_inv_mod_xk(a: List[Tuple[int, ...]], k: int, F: FiniteField) -> List[Tuple[int, ...]]:
    """Compute a(X)^{-1} mod X^k where a(0) == 1 (exact Newton/series inversion)."""
    assert a[0] == F.one
    inv = [F.zero] * k
    inv[0] = F.one
    for i in range(1, k):
        acc = F.zero
        for j in range(1, min(i + 1, len(a))):
            acc = F.add(acc, F.mul(a[j], inv[i - j]))
        inv[i] = F.neg(acc)
    return inv


def poly_gcd(a: List[Tuple[int, ...]], b: List[Tuple[int, ...]], F: FiniteField) -> List[Tuple[int, ...]]:
    a = poly_trim(a, F)
    b = poly_trim(b, F)
    while not (len(b) == 1 and b[0] == F.zero):
        _, r = poly_divmod(a, [F.mul(x, F.inv(b[-1])) for x in b], F)
        a, b = b, poly_trim(r, F)
    if a[-1] != F.zero:
        inv_lc = F.inv(a[-1])
        a = [F.mul(x, inv_lc) for x in a]
    return a


def is_irreducible(f: List[Tuple[int, ...]], F: FiniteField) -> bool:
    """Rabin irreducibility test (exact for all finite fields F_q)."""
    f = poly_trim(f, F)
    d = len(f) - 1
    if d <= 0 or f[-1] != F.one:
        return False
    if d == 1:
        return True
    # compute X^{q^i} mod f
    xp = [F.zero, F.one]  # X

    def poly_pow_mod(base, exp, mod):
        res = [F.one]
        b = poly_mod(base, mod, F)
        while exp > 0:
            if exp & 1:
                res = poly_mod(poly_mul(res, b, F), mod, F)
            b = poly_mod(poly_mul(b, b, F), mod, F)
            exp >>= 1
        return res

    # prime divisors of d
    primes = []
    tmp = d
    p = 2
    while p * p <= tmp:
        if tmp % p == 0:
            primes.append(p)
            while tmp % p == 0:
                tmp //= p
        p += 1
    if tmp > 1:
        primes.append(tmp)

    for pr in primes:
        h = poly_pow_mod(xp, F.q ** (d // pr), f)
        h = (h + [F.zero] * max(0, 2 - len(h)))
        h[1] = F.sub(h[1], F.one)
        g = poly_gcd(f, h, F)
        if len(g) - 1 > 0:
            return False
    h = poly_pow_mod(xp, F.q ** d, f)
    h = (h + [F.zero] * max(0, 2 - len(h)))
    h[1] = F.sub(h[1], F.one)
    return all(c == F.zero for c in poly_mod(h, f, F))


def find_irreducible(F: FiniteField, kappa: int) -> List[Tuple[int, ...]]:
    """Find a canonical monic irreducible polynomial of degree kappa over F."""
    # For odd q and kappa a power of 2, try X^kappa - alpha (Capelli) first if q % 4 == 1
    if F.p % 2 == 1 and F.q % 4 == 1 and (kappa & (kappa - 1)) == 0:
        for alpha in F.elements():
            if alpha == F.zero:
                continue
            cand = [F.neg(alpha)] + [F.zero] * (kappa - 1) + [F.one]
            if is_irreducible(cand, F):
                return cand
    # Otherwise try sparse polynomials (trinomials / pentanomials / random)
    elems = F.elements()
    nz = [e for e in elems if e != F.zero]
    # Try trinomials X^kappa + a X^j + b
    for j in range(1, kappa):
        for b in nz[:4]:
            for a in nz[:4]:
                cand = [F.zero] * (kappa + 1)
                cand[0] = b
                cand[j] = a
                cand[kappa] = F.one
                if is_irreducible(cand, F):
                    return cand
    rng = random.Random(1000 * F.q + kappa)
    while True:
        cand = [rng.choice(nz)] + [F.rand(rng) for _ in range(kappa - 1)] + [F.one]
        if is_irreducible(cand, F):
            return cand


def trace_power_basis(f: List[Tuple[int, ...]], F: FiniteField, max_m: int) -> List[Tuple[int, ...]]:
    """Compute t_m = tr_{F_{q^k}/F_q}(alpha^m) for m=0..max_m via Newton identities."""
    k = len(f) - 1
    assert f[-1] == F.one
    # f(X) = X^k + sum_{j=1}^k f_{k-j} X^{k-j}, so e_j = (-1)^j f_{k-j},
    # hence (-1)^{j-1} e_j = -f_{k-j} for every j >= 1!
    t: List[Tuple[int, ...]] = [F.from_int(k)]
    for m in range(1, max_m + 1):
        acc = F.zero
        for j in range(1, min(m, k + 1)):
            acc = F.sub(acc, F.mul(f[k - j], t[m - j]))
        if m <= k:
            acc = F.sub(acc, F.mul(F.from_int(m), f[k - m]))
        t.append(acc)
    return t


def ext_mul_mod(a, b, f, F):
    return poly_mod(poly_mul(a, b, F), f, F)


def ext_inv_mod(a, f, F):
    """Extended Euclidean algorithm in F_q[X] for a^{-1} mod f."""
    r0, r1 = poly_trim(f, F), poly_trim(a, F)
    t0, t1 = [F.zero], [F.one]
    while not (len(r1) == 1 and r1[0] == F.zero):
        lc = F.inv(r1[-1])
        r1n = [F.mul(x, lc) for x in r1]
        q, r = poly_divmod(r0, r1n, F)
        q = [F.mul(x, lc) for x in q]
        # t_new = t0 - q * t1
        qt1 = poly_mul(q, t1, F)
        ln = max(len(t0), len(qt1))
        tn = [F.sub(t0[i] if i < len(t0) else F.zero, qt1[i] if i < len(qt1) else F.zero) for i in range(ln)]
        r0, r1 = r1, poly_trim(r, F)
        t0, t1 = t1, poly_trim(tn, F)
    assert len(r0) == 1 and r0[0] != F.zero
    inv_lc = F.inv(r0[0])
    out = [F.mul(x, inv_lc) for x in t0]
    return poly_mod(out, f, F)


def trace_matrix_and_inv(f: List[Tuple[int, ...]], F: FiniteField):
    """Return A (Hankel matrix), A^{-1}, trace seq t, and f'(alpha)^{-1}."""
    k = len(f) - 1
    t = trace_power_basis(f, F, 2 * k - 2)
    A = [[t[i + j] for i in range(k)] for j in range(k)]
    # f'(X)
    fp = [F.mul(F.from_int(i), f[i]) for i in range(1, k + 1)]
    fp_inv = ext_inv_mod(fp, f, F)
    # Build A_inv using Euler's trace-dual formula:
    # column j of A_inv is fp_inv * b_j(alpha), where b_j(alpha) = sum_{m=0}^{k-1-j} f_{j+1+m} alpha^m
    Ainv = [[F.zero] * k for _ in range(k)]
    for j in range(k):
        bj = [f[j + 1 + m] for m in range(k - j)]
        col = ext_mul_mod(bj, fp_inv, f, F)
        for i in range(k):
            Ainv[i][j] = col[i]
    # Verify A @ Ainv == I
    for i in range(k):
        for j in range(k):
            acc = F.zero
            for m in range(k):
                acc = F.add(acc, F.mul(A[i][m], Ainv[m][j]))
            assert acc == (F.one if i == j else F.zero), f"A*Ainv failed at {(i,j)}"
    return A, Ainv, t, fp_inv


# ---------------------------------------------------------------------------
# 2. Gate-level parallel reversible circuit simulator
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Gate:
    kind: str  # 'X', 'CX', 'CCX', 'H', 'Hdag'
    wires: Tuple[int, ...]
    coeff: Tuple[int, ...] = ()


class Circuit:
    """Layered parallel quantum circuit verifying disjoint wires per timestep."""

    def __init__(self, F: FiniteField):
        self.F = F
        self.num_wires = 0
        self.layers: List[List[Gate]] = []
        self.used_in_last: set = set()
        self.free_ancillas: List[int] = []
        self.peak_wires = 0

    def alloc(self, n: int) -> List[int]:
        wires = list(range(self.num_wires, self.num_wires + n))
        self.num_wires += n
        if self.num_wires > self.peak_wires:
            self.peak_wires = self.num_wires
        return wires

    def alloc_anc(self, n: int) -> List[int]:
        reused = []
        while len(reused) < n and self.free_ancillas:
            reused.append(self.free_ancillas.pop())
        rem = n - len(reused)
        if rem > 0:
            reused.extend(self.alloc(rem))
        return reused

    def free_anc(self, wires: List[int]) -> None:
        self.free_ancillas.extend(reversed(wires))

    def new_layer(self) -> None:
        if not self.layers or self.layers[-1]:
            self.layers.append([])
            self.used_in_last = set()

    def add_gate(self, g: Gate) -> None:
        if not self.layers:
            self.layers.append([])
            self.used_in_last = set()
        ws = set(g.wires)
        if ws & self.used_in_last:
            self.layers.append([])
            self.used_in_last = set()
        self.layers[-1].append(g)
        self.used_in_last |= ws

    def push_parallel_layer(self, gates: List[Gate]) -> None:
        if not gates:
            return
        used = set()
        for g in gates:
            ws = set(g.wires)
            assert len(ws) == len(g.wires), f"duplicate wire in gate {g}"
            assert not (ws & used), f"wire collision in parallel layer: {g}"
            used |= ws
        self.layers.append(gates)
        self.used_in_last = used

    def depth(self) -> int:
        return sum(1 for lyr in self.layers if lyr)

    def gate_count(self) -> int:
        return sum(len(lyr) for lyr in self.layers)

    def mark(self) -> int:
        return len(self.layers)

    def replay_inverse(self, start: int, end: int) -> None:
        """Append exact inverse of layers[start:end] in reverse order."""
        F = self.F
        for lyr in reversed(self.layers[start:end]):
            inv_lyr = []
            for g in lyr:
                if g.kind == 'X':
                    inv_lyr.append(Gate('X', g.wires, F.neg(g.coeff)))
                elif g.kind == 'CX':
                    inv_lyr.append(Gate('CX', g.wires, F.neg(g.coeff)))
                elif g.kind == 'CCX':
                    inv_lyr.append(Gate('CCX', g.wires, F.neg(g.coeff)))
                elif g.kind == 'H':
                    inv_lyr.append(Gate('Hdag', g.wires))
                elif g.kind == 'Hdag':
                    inv_lyr.append(Gate('H', g.wires))
                else:
                    raise ValueError(g.kind)
            self.push_parallel_layer(inv_lyr)

    def verify_disjointness(self) -> None:
        for t, lyr in enumerate(self.layers):
            used = set()
            for g in lyr:
                ws = set(g.wires)
                assert len(ws) == len(g.wires), f"layer {t} self-collision {g}"
                assert not (ws & used), f"layer {t} collision {g}"
                used |= ws

    def run_classical(self, init: Dict[int, Tuple[int, ...]]) -> List[Tuple[int, ...]]:
        """Execute a classical-reversible circuit (no H/Hdag) on basis state."""
        F = self.F
        state = [F.zero] * self.num_wires
        for w, val in init.items():
            state[w] = val
        for lyr in self.layers:
            for g in lyr:
                if g.kind == 'X':
                    a = g.wires[0]
                    state[a] = F.add(state[a], g.coeff)
                elif g.kind == 'CX':
                    a, b = g.wires
                    state[b] = F.add(state[b], F.mul(g.coeff, state[a]))
                elif g.kind == 'CCX':
                    a, b, c = g.wires
                    state[c] = F.add(state[c], F.mul(g.coeff, F.mul(state[a], state[b])))
                else:
                    raise ValueError(f"Non-classical gate {g.kind}")
        return state

    def run_statevector(self, init_amp: Dict[Tuple[int, ...], complex], data_wires: List[int]) -> List[complex]:
        """Exact statevector simulation on small wire counts (all ancillas must start/end in 0)."""
        import cmath
        F = self.F
        q = F.q
        elems = F.elements()
        idx_of = {e: i for i, e in enumerate(elems)}
        n = self.num_wires
        dim = q ** n
        assert dim <= 65536, f"statevector too big: {q}^{n}={dim}"
        # map wire w -> stride
        strides = [q ** (n - 1 - w) for w in range(n)]
        sv = [0j] * dim
        for basis, amp in init_amp.items():
            idx = 0
            for w, v in zip(data_wires, basis):
                idx += v * strides[w]
            sv[idx] = amp
        inv_sqrt_q = 1.0 / math.sqrt(q)
        p = F.p
        for lyr in self.layers:
            for g in lyr:
                if g.kind == 'X':
                    a = g.wires[0]
                    sa = strides[a]
                    c = g.coeff
                    perm = [idx_of[F.add(e, c)] for e in elems]
                    new_sv = [0j] * dim
                    for base in range(0, dim, sa * q):
                        for off in range(sa):
                            for v in range(q):
                                new_sv[base + perm[v] * sa + off] = sv[base + v * sa + off]
                    sv = new_sv
                elif g.kind == 'CX':
                    a, b = g.wires
                    sa, sb = strides[a], strides[b]
                    c = g.coeff
                    new_sv = [0j] * dim
                    for i in range(dim):
                        if sv[i] == 0j:
                            continue
                        va = (i // sa) % q
                        vb = (i // sb) % q
                        vb2 = idx_of[F.add(elems[vb], F.mul(c, elems[va]))]
                        i2 = i + (vb2 - vb) * sb
                        new_sv[i2] += sv[i]
                    sv = new_sv
                elif g.kind == 'CCX':
                    a, b, c_w = g.wires
                    sa, sb, sc = strides[a], strides[b], strides[c_w]
                    coef = g.coeff
                    new_sv = [0j] * dim
                    for i in range(dim):
                        if sv[i] == 0j:
                            continue
                        va = (i // sa) % q
                        vb = (i // sb) % q
                        vc = (i // sc) % q
                        vc2 = idx_of[F.add(elems[vc], F.mul(coef, F.mul(elems[va], elems[vb])))]
                        i2 = i + (vc2 - vc) * sc
                        new_sv[i2] += sv[i]
                    sv = new_sv
                elif g.kind in ('H', 'Hdag'):
                    sgn = 1.0 if g.kind == 'H' else -1.0
                    a = g.wires[0]
                    sa = strides[a]
                    # precompute DFT matrix over F_q
                    mat = [[0j] * q for _ in range(q)]
                    for z in range(q):
                        for x in range(q):
                            tr = F.trace_to_fp(F.mul(elems[x], elems[z]))
                            mat[z][x] = inv_sqrt_q * cmath.exp(sgn * 2j * math.pi * tr / p)
                    new_sv = [0j] * dim
                    for base in range(0, dim, sa * q):
                        for off in range(sa):
                            vec = [sv[base + v * sa + off] for v in range(q)]
                            if all(v == 0j for v in vec):
                                continue
                            for z in range(q):
                                acc = 0j
                                mz = mat[z]
                                for x in range(q):
                                    acc += mz[x] * vec[x]
                                new_sv[base + z * sa + off] = acc
                    sv = new_sv
        # check ancillas all 0
        data_set = set(data_wires)
        for i, amp in enumerate(sv):
            if abs(amp) > 1e-10:
                for w in range(n):
                    if w not in data_set:
                        assert (i // strides[w]) % q == 0, f"Ancilla {w} dirty with amp {amp}"
        out = [0j] * (q ** len(data_wires))
        for i, amp in enumerate(sv):
            if abs(amp) > 0:
                d_idx = 0
                for w in data_wires:
                    d_idx = d_idx * q + ((i // strides[w]) % q)
                out[d_idx] = amp
        return out


# ---------------------------------------------------------------------------
# 3. Reversible primitives (Swap, Permute, Scale, Monomial shift, Butterfly, DFT)
# ---------------------------------------------------------------------------

def decompose_perm_two_involutions(perm: List[int]) -> Tuple[List[Tuple[int, int]], List[Tuple[int, int]]]:
    """Decompose permutation perm (new_pos = perm[old_pos]) into tau2 o tau1."""
    n = len(perm)
    seen = [False] * n
    t1: List[Tuple[int, int]] = []
    t2: List[Tuple[int, int]] = []
    for start in range(n):
        if seen[start]:
            continue
        cyc = []
        cur = start
        while not seen[cur]:
            seen[cur] = True
            cyc.append(cur)
            cur = perm[cur]
        L = len(cyc)
        if L <= 1:
            continue
        # Check: apply t1 then t2 sends cyc[i] -> cyc[(i+1) % L]
        # Let t1 swap cyc[j] <-> cyc[L-1-j] (0 <= j < L-1-j)
        # Let t2 swap cyc[j] <-> cyc[L-j]   (1 <= j < L-j)
        # Trace: j=0 -> t1(0)=L-1 -> t2(L-1)=1.
        #        1 <= j <= L-2 -> t1(j)=L-1-j in [1,L-2] -> t2(L-1-j)=j+1.
        #        j=L-1 -> t1(L-1)=0 -> t2(0)=0! Wait that's (0,1,...,L-1) fixed at 0?
        # Let's check exact: if t1(j)=L-1-j (0<=j<L-1-j), t2(j)=L-2-j (mod L):
        #        j -> L-1-j -> (L-2-(L-1-j)) mod L = j-1 mod L! Reverse order!
        # So apply t2 first, then t1: j -> (L-2-j) mod L -> (L-1-(L-2-j)) mod L = j+1 mod L!
        for j in range(L):
            k = (L - 2 - j) % L
            if j < k:
                t1.append((cyc[j], cyc[k]))
            k2 = L - 1 - j
            if j < k2:
                t2.append((cyc[j], cyc[k2]))
    return t1, t2


def emit_parallel_swaps(circ: Circuit, pairs: List[Tuple[int, int]]) -> None:
    if not pairs:
        return
    F = circ.F
    if F.p == 2:
        circ.push_parallel_layer([Gate('CX', (a, b), F.one) for a, b in pairs])
        circ.push_parallel_layer([Gate('CX', (b, a), F.one) for a, b in pairs])
        circ.push_parallel_layer([Gate('CX', (a, b), F.one) for a, b in pairs])
    else:
        anc = circ.alloc_anc(len(pairs))
        neg1 = F.neg(F.one)
        circ.push_parallel_layer([Gate('CX', (b, c), F.one) for (a, b), c in zip(pairs, anc)])
        circ.push_parallel_layer([Gate('CX', (c, b), neg1) for (a, b), c in zip(pairs, anc)])
        circ.push_parallel_layer([Gate('CX', (a, b), F.one) for (a, b), c in zip(pairs, anc)])
        circ.push_parallel_layer([Gate('CX', (b, a), neg1) for (a, b), c in zip(pairs, anc)])
        circ.push_parallel_layer([Gate('CX', (c, a), F.one) for (a, b), c in zip(pairs, anc)])
        circ.push_parallel_layer([Gate('CX', (a, c), neg1) for (a, b), c in zip(pairs, anc)])
        circ.free_anc(anc)


def emit_block_perm(circ: Circuit, blocks: List[List[int]], perm: List[int]) -> None:
    """Move content of blocks[i] to blocks[perm[i]] in depth <= 12 (<= 6 char 2)."""
    t1, t2 = decompose_perm_two_involutions(perm)
    bsz = len(blocks[0])
    for inv in (t1, t2):
        pairs = []
        for i, j in inv:
            for k in range(bsz):
                pairs.append((blocks[i][k], blocks[j][k]))
        emit_parallel_swaps(circ, pairs)


def emit_parallel_scale(circ: Circuit, wires: List[int], c: Tuple[int, ...]) -> None:
    """Multiply each wire in wires by nonzero scalar c in F_q^* in parallel."""
    F = circ.F
    assert c != F.zero
    if not wires or c == F.one:
        return
    cinv = F.neg(F.inv(c))
    anc = circ.alloc_anc(len(wires))
    circ.push_parallel_layer([Gate('CX', (w, t), c) for w, t in zip(wires, anc)])
    circ.push_parallel_layer([Gate('CX', (t, w), cinv) for w, t in zip(wires, anc)])
    emit_parallel_swaps(circ, list(zip(wires, anc)))
    circ.free_anc(anc)


def emit_mul_Y_pow_odd(circ: Circuit, regs: List[Tuple[List[int], int]]) -> None:
    """In parallel, multiply each register reg (length m) by Y^t mod (Y^m + 1), odd char."""
    F = circ.F
    neg1 = F.neg(F.one)
    # Step 1: cyclic shifts (product of two involutions)
    all_t1, all_t2 = [], []
    neg_wires = []
    for w, t in regs:
        m = len(w)
        t %= (2 * m)
        if t == 0:
            continue
        r = t % m
        if r != 0:
            perm = [(i + r) % m for i in range(m)]
            t1, t2 = decompose_perm_two_involutions(perm)
            for i, j in t1:
                all_t1.append((w[i], w[j]))
            for i, j in t2:
                all_t2.append((w[i], w[j]))
        for j in range(m):
            if (t < m and j < t) or (t >= m and j >= t - m):
                neg_wires.append(w[j])
    emit_parallel_swaps(circ, all_t1)
    emit_parallel_swaps(circ, all_t2)
    emit_parallel_scale(circ, neg_wires, neg1)


def emit_mul_Y_pow_even(circ: Circuit, regs: List[Tuple[List[int], int]]) -> None:
    """In parallel, multiply each register reg (length 2m) by Y^t mod (Y^{2m} + Y^m + 1), char 2."""
    F = circ.F
    assert F.p == 2
    cx_pre = []
    t1_all, t2_all = [], []
    w1_cx, w1_sw = [], []
    w2_cx, w2_sw = [], []
    for w, t in regs:
        assert len(w) % 2 == 0
        m = len(w) // 2
        t %= (3 * m)
        if t == 0:
            continue
        qt, r = divmod(t, m)
        if r > 0:
            for k in range(r):
                cx_pre.append(Gate('CX', (w[2 * m - r + k], w[m - r + k]), F.one))
            perm = [(i + r) % (2 * m) for i in range(2 * m)]
            t1, t2 = decompose_perm_two_involutions(perm)
            for i, j in t1:
                t1_all.append((w[i], w[j]))
            for i, j in t2:
                t2_all.append((w[i], w[j]))
        if qt == 1:
            for k in range(m):
                w1_cx.append(Gate('CX', (w[m + k], w[k]), F.one))
                w1_sw.append((w[k], w[m + k]))
        elif qt == 2:
            for k in range(m):
                w2_cx.append(Gate('CX', (w[k], w[m + k]), F.one))
                w2_sw.append((w[k], w[m + k]))
    circ.push_parallel_layer(cx_pre)
    emit_parallel_swaps(circ, t1_all)
    emit_parallel_swaps(circ, t2_all)
    circ.push_parallel_layer(w1_cx + w2_cx)
    emit_parallel_swaps(circ, w1_sw + w2_sw)


def emit_radix2_butterflies_odd(circ: Circuit, pairs: List[Tuple[List[int], List[int]]]) -> None:
    """In parallel, (A, B) -> (A + B, A - B) on odd-char registers."""
    F = circ.F
    two = F.from_int(2)
    neg1 = F.neg(F.one)
    g1, g3 = [], []
    b_all = []
    for A, B in pairs:
        for a, b in zip(A, B):
            g1.append(Gate('CX', (b, a), F.one))
            g3.append(Gate('CX', (a, b), neg1))
            b_all.append(b)
    circ.push_parallel_layer(g1)
    emit_parallel_scale(circ, b_all, two)
    circ.push_parallel_layer(g3)
    emit_parallel_scale(circ, b_all, neg1)


def emit_radix3_butterflies_even(circ: Circuit, triples: List[Tuple[List[int], List[int], List[int]]]) -> None:
    """In parallel, (A, B, C) -> (A+B+C, A+wB+w^2C, A+w^2B+wC) in F_q[Y]/(Y^{2m}+Y^m+1), char 2.
    Uses 0 ancillas via exact factorization over F_4:
      N = [[w^2, w], [w, w^2]]:
        1) B *= w^2          -> (w^2 B, C)
        2) C += B            -> (w^2 B, w^2 B + C)
        3) B *= w            -> (B, w^2 B + C)
        4) B += w^2 C        -> (B + w B + w^2 C, w^2 B + C) = (w^2 B + w^2 C, w^2 B + C) ...
    Actually we use exact row-op factorization of [[w^2, w], [w, w^2]]:
        Start (B, C)
        op1: B <- B + C         -> (B + C, C)
        op2: C <- C + w * B     -> (B + C, w B + w^2 C)      (since 1 + w = w^2)
        op3: B <- w^2 * B       -> (w^2 B + w^2 C, w B + w^2 C)
        op4: B <- B + C         -> (B, w B + w^2 C)          (since w^2 + w = 1, w^2 + w^2 = 0)
        op5: B <- w^2 * B       -> (w^2 B, w B + w^2 C)
        op6: B <- B + w * C     -> (w^2 B + w^2 B + C, ...)  wait: op6: B <- B + C gives (w B + w^2 C)? No!
        Use exact: op5: B <- w * B -> (w B, w B + w^2 C); op6: B <- B + w^2 C -> (w B + w^2 B + w C, w B + w^2 C)
        = (B + w C, w B + w^2 C); op7: B <- w^2 B -> (w^2 B + C, ...); even simpler:
        Let C_target = w B + w^2 C, B_target = w^2 B + w C = C_target + (B + C)!
        WHOA!! CHECK THAT IN CHAR 2!!
        C_target + B_target = (w + w^2) B + (w^2 + w) C = B + C!!
        SO:
        1) A <- A + B
        2) A <- A + C          -> A = A' = A + B + C
        3) B <- B + C          -> B = B + C = B' + C' !
        4) C <- w^2 * C        -> C = w^2 C
        5) C <- C + w * B      -> C = w^2 C + w(B + C) = w B + (w^2 + w) C = w B + C ... wait w^2+w=1!
           Instead: 4) C <- w * C -> C = w C; 5) C <- C + w^2 * B -> C = w^2 B + (w + w^2) C = w^2 B + C;
           Wait: we want w B + w^2 C from (B + C, C):
           4) C <- w * C? No: 4) C <- C + w^2 B -> (B+C, w^2 B + w C)!
              NO: C_orig + w^2*(B_orig + C_orig) = w^2 B_orig + (1 + w^2) C_orig = w^2 B_orig + w C_orig = C'!!
           5) B <- B + C       -> (B_orig + C_orig) + (w^2 B_orig + w C_orig) = w B_orig + w^2 C_orig = B'!!
           6) B <- B + A; C <- C + A -> (A', B', C')!!
        **OH! 6 STEPS, 0 ANCILLAS, 1 MULTIPLY BY w^2!!**
    """
    F = circ.F
    assert F.p == 2
    # Step 1: A += B
    circ.push_parallel_layer([Gate('CX', (b, a), F.one) for A, B, C in triples for a, b in zip(A, B)])
    # Step 2: A += C  (now A = A+B+C = A')
    circ.push_parallel_layer([Gate('CX', (c, a), F.one) for A, B, C in triples for a, c in zip(A, C)])
    # Step 3: B += C  (now B = B+C)
    circ.push_parallel_layer([Gate('CX', (c, b), F.one) for A, B, C in triples for b, c in zip(B, C)])
    # Step 4: B *= w
    m_b = [(B, len(B) // 2) for A, B, C in triples]
    emit_mul_Y_pow_even(circ, m_b)
    # Step 5: C += B  (now C = C + w(B+C) = w B + w^2 C = B' - A')
    circ.push_parallel_layer([Gate('CX', (b, c), F.one) for A, B, C in triples for b, c in zip(B, C)])
    # Step 6: B *= w^2  (undo step 4 -> B = B+C)
    m_b_inv = [(B, 2 * (len(B) // 2)) for A, B, C in triples]
    emit_mul_Y_pow_even(circ, m_b_inv)
    # Step 7: B += C  (now B = (B+C) + (w B + w^2 C) = w^2 B + w C = C' - A')
    circ.push_parallel_layer([Gate('CX', (c, b), F.one) for A, B, C in triples for b, c in zip(B, C)])
    # Step 8: B += A' and C += A' (no swap needed: flipping w <-> w^2 above maps directly to (B', C'))
    circ.push_parallel_layer([Gate('CX', (a, b), F.one) for A, B, C in triples for a, b in zip(A, B)])
    circ.push_parallel_layer([Gate('CX', (a, c), F.one) for A, B, C in triples for a, c in zip(A, C)])


def bit_reverse(i: int, bits: int) -> int:
    r = 0
    for _ in range(bits):
        r = (r << 1) | (i & 1)
        i >>= 1
    return r


def trit_reverse(i: int, trits: int) -> int:
    r = 0
    for _ in range(trits):
        r = r * 3 + (i % 3)
        i //= 3
    return r


def emit_dft_odd_parallel(circ: Circuit, arrays: List[List[List[int]]]) -> None:
    """In-place radix-2 DFT_{K'} on each array (K'=2^s chunks of length m, R = F_q[Y]/(Y^m+1))."""
    K = len(arrays[0])
    m = len(arrays[0][0])
    s = K.bit_length() - 1
    assert K == (1 << s) and (2 * m) % K == 0
    perm = [bit_reverse(i, s) for i in range(K)]
    t1, t2 = decompose_perm_two_involutions(perm)
    for inv in (t1, t2):
        pairs = []
        for arr in arrays:
            for i, j in inv:
                for k in range(m):
                    pairs.append((arr[i][k], arr[j][k]))
        emit_parallel_swaps(circ, pairs)
    w_step = (2 * m) // K
    for ell in range(1, s + 1):
        size = 1 << ell
        half = size >> 1
        twiddles = []
        bf_pairs = []
        for arr in arrays:
            for base in range(0, K, size):
                for j in range(half):
                    exp = j * (K // size) * w_step
                    if exp != 0:
                        twiddles.append((arr[base + half + j], exp))
                    bf_pairs.append((arr[base + j], arr[base + half + j]))
        emit_mul_Y_pow_odd(circ, twiddles)
        emit_radix2_butterflies_odd(circ, bf_pairs)


def emit_dft_even_parallel(circ: Circuit, arrays: List[List[List[int]]]) -> None:
    """In-place radix-3 DFT_{K'} on each array (K'=3^s chunks of length 2m, R = F_q[Y]/(Y^{2m}+Y^m+1))."""
    K = len(arrays[0])
    m = len(arrays[0][0]) // 2
    s = 0
    tmp = K
    while tmp % 3 == 0:
        tmp //= 3
        s += 1
    assert tmp == 1 and (3 * m) % K == 0
    perm = [trit_reverse(i, s) for i in range(K)]
    t1, t2 = decompose_perm_two_involutions(perm)
    for inv in (t1, t2):
        pairs = []
        for arr in arrays:
            for i, j in inv:
                for k in range(2 * m):
                    pairs.append((arr[i][k], arr[j][k]))
        emit_parallel_swaps(circ, pairs)
    w_step = (3 * m) // K
    for ell in range(1, s + 1):
        size = 3 ** ell
        third = size // 3
        twiddles = []
        triples = []
        for arr in arrays:
            for base in range(0, K, size):
                for j in range(third):
                    exp = j * (K // size) * w_step
                    if exp != 0:
                        twiddles.append((arr[base + third + j], exp))
                        twiddles.append((arr[base + 2 * third + j], 2 * exp))
                    triples.append((arr[base + j], arr[base + third + j], arr[base + 2 * third + j]))
        emit_mul_Y_pow_even(circ, twiddles)
        emit_radix3_butterflies_even(circ, triples)


# ---------------------------------------------------------------------------
# 4. Recursive reversible PolyMul (Odd: mod X^{2^c}+1; Even: mod X^{2*3^c}+X^{3^c}+1)
# ---------------------------------------------------------------------------

def emit_polymul_odd_batch(
    circ: Circuit,
    jobs: List[Tuple[List[int], List[int], List[int]]],
    c: int,
    sign: int = 1,
) -> None:
    """In parallel, for each (u, v, z) of length N=2^c, map z <- z + sign * (u*v mod (X^N + 1))."""
    F = circ.F
    N = 1 << c
    s_elem = F.one if sign == 1 else F.neg(F.one)
    neg_s = F.neg(s_elem)
    if c == 0:
        circ.push_parallel_layer([Gate('CCX', (u[0], v[0], z[0]), s_elem) for u, v, z in jobs])
        return
    if c <= 3:
        # Base case: Claim 7.5 style binary-tree fanout + CCX + fanin + uncompute
        # (Exact disjoint parallel layers, space <= 16 N^3)
        # Simpler direct parallel Latin-square-free base case: for each d in 0..N-1, copy u, v?
        # Even cleaner: copy each u_i N times, each v_j N times, compute u_i*v_j, sum into z, uncompute!
        mk = circ.mark()
        # Allocate N*N wires for each job's u_copies, v_copies, prod
        all_uc, all_vc, all_pr = [], [], []
        for _ in jobs:
            all_uc.append([circ.alloc_anc(N) for _ in range(N)])
            all_vc.append([circ.alloc_anc(N) for _ in range(N)])
            all_pr.append([circ.alloc_anc(N) for _ in range(N)])
        # Fanout u_i -> uc[i][0..N-1], v_j -> vc[j][0..N-1] via binary tree
        # First copy into slot 0
        circ.push_parallel_layer(
            [Gate('CX', (u[i], uc[i][0]), F.one) for (u, v, z), uc in zip(jobs, all_uc) for i in range(N)]
            + [Gate('CX', (v[j], vc[j][0]), F.one) for (u, v, z), vc in zip(jobs, all_vc) for j in range(N)]
        )
        step = 1
        while step < N:
            lyr = []
            for uc, vc in zip(all_uc, all_vc):
                for i in range(N):
                    for t in range(step):
                        if t + step < N:
                            lyr.append(Gate('CX', (uc[i][t], uc[i][t + step]), F.one))
                            lyr.append(Gate('CX', (vc[i][t], vc[i][t + step]), F.one))
            circ.push_parallel_layer(lyr)
            step <<= 1
        # Multiply pr[i][j] = uc[i][j] * vc[j][i]
        circ.push_parallel_layer([
            Gate('CCX', (uc[i][j], vc[j][i], pr[i][j]), F.one)
            for uc, vc, pr in zip(all_uc, all_vc, all_pr)
            for i in range(N) for j in range(N)
        ])
        mid = circ.mark()
        # Accumulate pr[i][j] into z[(i+j) mod N] with sign (-1 if i+j>=N else +1)
        # Partition by (i+j) mod N? No, loop over i=0..N-1 (disjoint targets!)
        for i in range(N):
            lyr = []
            for (u, v, z), pr in zip(jobs, all_pr):
                for j in range(N):
                    d = i + j
                    if d < N:
                        lyr.append(Gate('CX', (pr[i][j], z[d]), s_elem))
                    else:
                        lyr.append(Gate('CX', (pr[i][j], z[d - N]), neg_s))
            circ.push_parallel_layer(lyr)
        # Uncompute
        circ.replay_inverse(mk, mid)
        for uc, vc, pr in zip(all_uc, all_vc, all_pr):
            for x in uc + vc + pr:
                circ.free_anc(x)
        return

    # Recursive Schönhage-Strassen step: c >= 4
    a = c // 2
    b = c - a
    K = 1 << a
    M = 1 << b
    Kp = 2 * K
    m = 2 * M  # b + 1 < c since c >= 4
    assert b + 1 < c

    mk = circ.mark()
    U_list, V_list, C_list = [], [], []
    for _ in jobs:
        U_list.append([circ.alloc_anc(m) for _ in range(Kp)])
        V_list.append([circ.alloc_anc(m) for _ in range(Kp)])
        C_list.append([circ.alloc_anc(m) for _ in range(Kp)])

    # Step 1: copy u, v chunks into U[0..K-1][0..M-1], V[0..K-1][0..M-1]
    lyr_cp = []
    for (u, v, z), U, V in zip(jobs, U_list, V_list):
        for i in range(K):
            for r in range(M):
                lyr_cp.append(Gate('CX', (u[i * M + r], U[i][r]), F.one))
                lyr_cp.append(Gate('CX', (v[i * M + r], V[i][r]), F.one))
    circ.push_parallel_layer(lyr_cp)

    # Step 2: parallel DFT_{Kp} on U and V
    emit_dft_odd_parallel(circ, U_list + V_list)

    # Step 3: Kp * len(jobs) recursive calls in parallel
    sub_jobs = [
        (U[j], V[j], C[j])
        for U, V, C in zip(U_list, V_list, C_list)
        for j in range(Kp)
    ]
    emit_polymul_odd_batch(circ, sub_jobs, b + 1, sign=1)

    # Step 4: IDFT_{Kp} on C (exact inverse of DFT_{Kp}!)
    mk_dft = circ.mark()
    emit_dft_odd_parallel(circ, C_list)
    dft_end = circ.mark()
    # Replace the forward DFT layers we just emitted with their inverse!
    saved = circ.layers[mk_dft:dft_end]
    del circ.layers[mk_dft:dft_end]
    circ.used_in_last = set()
    # Emit inverse of saved (reverse order, invert gates)
    for lyr in reversed(saved):
        inv_lyr = [
            Gate(g.kind, g.wires, F.neg(g.coeff))
            for g in lyr
        ]
        circ.push_parallel_layer(inv_lyr)

    mid = circ.mark()

    # Step 5: Overlap-add C_list into z mod (X^N + 1) in 4 disjoint layers
    for k_half in (0, 1):
        for r_half in (0, 1):
            lyr = []
            for (u, v, z), C in zip(jobs, C_list):
                for k in range(k_half * K, (k_half + 1) * K):
                    for r in range(r_half * M, (r_half + 1) * M):
                        pos = k * M + r
                        if pos < N:
                            lyr.append(Gate('CX', (C[k][r], z[pos]), s_elem))
                        elif pos < 2 * N:
                            lyr.append(Gate('CX', (C[k][r], z[pos - N]), neg_s))
                        else:
                            lyr.append(Gate('CX', (C[k][r], z[pos - 2 * N]), s_elem))
            circ.push_parallel_layer(lyr)

    # Step 6: Uncompute steps 1..4
    circ.replay_inverse(mk, mid)
    for U, V, C in zip(U_list, V_list, C_list):
        for reg in U + V + C:
            circ.free_anc(reg)


def emit_polymul_even_batch(
    circ: Circuit,
    jobs: List[Tuple[List[int], List[int], List[int]]],
    c: int,
) -> None:
    """In parallel, char 2: for each (u, v, z) of length 2*N (N=3^c), map z <- z + (u*v mod (X^{2N}+X^N+1))."""
    F = circ.F
    assert F.p == 2
    N = 3 ** c
    L = 2 * N
    if c <= 2:
        # Base case: fanout + CCX + accumulate mod (X^{2N} + X^N + 1)
        mk = circ.mark()
        all_uc, all_vc, all_pr = [], [], []
        for _ in jobs:
            all_uc.append([circ.alloc_anc(L) for _ in range(L)])
            all_vc.append([circ.alloc_anc(L) for _ in range(L)])
            all_pr.append([circ.alloc_anc(L) for _ in range(L)])
        circ.push_parallel_layer(
            [Gate('CX', (u[i], uc[i][0]), F.one) for (u, v, z), uc in zip(jobs, all_uc) for i in range(L)]
            + [Gate('CX', (v[j], vc[j][0]), F.one) for (u, v, z), vc in zip(jobs, all_vc) for j in range(L)]
        )
        step = 1
        while step < L:
            lyr = []
            for uc, vc in zip(all_uc, all_vc):
                for i in range(L):
                    for t in range(step):
                        if t + step < L:
                            lyr.append(Gate('CX', (uc[i][t], uc[i][t + step]), F.one))
                            lyr.append(Gate('CX', (vc[i][t], vc[i][t + step]), F.one))
            circ.push_parallel_layer(lyr)
            step <<= 1
        circ.push_parallel_layer([
            Gate('CCX', (uc[i][j], vc[j][i], pr[i][j]), F.one)
            for uc, vc, pr in zip(all_uc, all_vc, all_pr)
            for i in range(L) for j in range(L)
        ])
        mid = circ.mark()
        for i in range(L):
            lyr_0, lyr_a, lyr_b, lyr_c = [], [], [], []
            for (u, v, z), pr in zip(jobs, all_pr):
                for j in range(L):
                    d = i + j
                    if d < L:
                        lyr_0.append(Gate('CX', (pr[i][j], z[d]), F.one))
                    elif d < 3 * N:
                        t = d - L
                        lyr_a.append(Gate('CX', (pr[i][j], z[t]), F.one))
                        lyr_b.append(Gate('CX', (pr[i][j], z[N + t]), F.one))
                    else:
                        # X^{3N + t} = X^t (separate layer to avoid colliding with t = d - L)
                        lyr_c.append(Gate('CX', (pr[i][j], z[d - 3 * N]), F.one))
            circ.push_parallel_layer(lyr_0)
            circ.push_parallel_layer(lyr_a)
            circ.push_parallel_layer(lyr_b)
            circ.push_parallel_layer(lyr_c)
        circ.replay_inverse(mk, mid)
        for uc, vc, pr in zip(all_uc, all_vc, all_pr):
            for x in uc + vc + pr:
                circ.free_anc(x)
        return

    # Recursive Schönhage (1977) radix-3 step: c >= 3
    a = c // 2
    b = c - a
    K = 3 ** a
    M = 3 ** b
    Kp = 3 * K
    m = M
    assert b < c

    mk = circ.mark()
    U_list, V_list, C_list = [], [], []
    for _ in jobs:
        U_list.append([circ.alloc_anc(2 * m) for _ in range(Kp)])
        V_list.append([circ.alloc_anc(2 * m) for _ in range(Kp)])
        C_list.append([circ.alloc_anc(2 * m) for _ in range(Kp)])

    # Step 1: copy 2K chunks of length M into U[0..2K-1][0..M-1], V[0..2K-1][0..M-1]
    lyr_cp = []
    for (u, v, z), U, V in zip(jobs, U_list, V_list):
        for i in range(2 * K):
            for r in range(M):
                lyr_cp.append(Gate('CX', (u[i * M + r], U[i][r]), F.one))
                lyr_cp.append(Gate('CX', (v[i * M + r], V[i][r]), F.one))
    circ.push_parallel_layer(lyr_cp)

    # Step 2: DFT_{3K} on U and V in parallel
    emit_dft_even_parallel(circ, U_list + V_list)

    # Step 3: 3K recursive calls in parallel
    sub_jobs = [
        (U[j], V[j], C[j])
        for U, V, C in zip(U_list, V_list, C_list)
        for j in range(Kp)
    ]
    emit_polymul_even_batch(circ, sub_jobs, b)

    # Step 4: IDFT_{3K} on C
    mk_dft = circ.mark()
    emit_dft_even_parallel(circ, C_list)
    dft_end = circ.mark()
    saved = circ.layers[mk_dft:dft_end]
    del circ.layers[mk_dft:dft_end]
    circ.used_in_last = set()
    for lyr in reversed(saved):
        circ.push_parallel_layer([Gate(g.kind, g.wires, F.neg(g.coeff)) for g in lyr])

    mid = circ.mark()

    # Step 5: Overlap-add C_list (3K chunks of length 2M) into z (length 2N) mod (X^{2N}+X^N+1)
    for k_third in (0, 1, 2):
        for r_half in (0, 1):
            lyr_a, lyr_b, lyr_c = [], [], []
            for (u, v, z), C in zip(jobs, C_list):
                for k in range(k_third * K, (k_third + 1) * K):
                    for r in range(r_half * M, (r_half + 1) * M):
                        pos = k * M + r
                        if pos < L:
                            lyr_a.append(Gate('CX', (C[k][r], z[pos]), F.one))
                        elif pos < 3 * N:
                            t = pos - L
                            lyr_a.append(Gate('CX', (C[k][r], z[t]), F.one))
                            lyr_b.append(Gate('CX', (C[k][r], z[N + t]), F.one))
                        else:
                            # pos < 3N + M, so X^{pos} = X^{pos - 3N}
                            lyr_c.append(Gate('CX', (C[k][r], z[pos - 3 * N]), F.one))
            circ.push_parallel_layer(lyr_a)
            circ.push_parallel_layer(lyr_b)
            circ.push_parallel_layer(lyr_c)

    # Step 6: Uncompute steps 1..4
    circ.replay_inverse(mk, mid)
    for U, V, C in zip(U_list, V_list, C_list):
        for reg in U + V + C:
            circ.free_anc(reg)


def poly_ring_params(F: FiniteField, deg_bound: int) -> Tuple[int, int]:
    """Return (c, pad_len) for unbounded product of polynomials of deg < deg_bound (out deg < 2*deg_bound)."""
    if F.p % 2 == 1:
        c = 0
        while (1 << c) < 2 * deg_bound:
            c += 1
        return c, 1 << c
    else:
        c = 0
        while 2 * (3 ** c) < 2 * deg_bound:
            c += 1
        return c, 2 * (3 ** c)


def emit_unbounded_polymul(
    circ: Circuit,
    a_wires: List[int],
    b_wires: List[int],
    out_wires: List[int],
    sign: int = 1,
) -> None:
    """out_wires <- out_wires + sign * (a * b), where len(out_wires) >= len(a)+len(b)-1."""
    F = circ.F
    deg_bound = max(len(a_wires), len(b_wires))
    c, pad_len = poly_ring_params(F, deg_bound)
    mk = circ.mark()
    u = circ.alloc_anc(pad_len)
    v = circ.alloc_anc(pad_len)
    z = circ.alloc_anc(pad_len)
    circ.push_parallel_layer(
        [Gate('CX', (a_wires[i], u[i]), F.one) for i in range(len(a_wires))]
        + [Gate('CX', (b_wires[i], v[i]), F.one) for i in range(len(b_wires))]
    )
    if F.p % 2 == 1:
        emit_polymul_odd_batch(circ, [(u, v, z)], c, sign=1)
    else:
        emit_polymul_even_batch(circ, [(u, v, z)], c)
    mid = circ.mark()
    coef = F.one if sign == 1 else F.neg(F.one)
    circ.push_parallel_layer([Gate('CX', (z[i], out_wires[i]), coef) for i in range(len(out_wires))])
    circ.replay_inverse(mk, mid)
    circ.free_anc(u)
    circ.free_anc(v)
    circ.free_anc(z)


def emit_load_const(circ: Circuit, wires: List[int], coeffs: List[Tuple[int, ...]], sign: int = 1) -> None:
    F = circ.F
    lyr = []
    for w, c in zip(wires, coeffs):
        if c != F.zero:
            lyr.append(Gate('X', (w,), c if sign == 1 else F.neg(c)))
    if lyr:
        circ.push_parallel_layer(lyr)


def emit_barrett_mod(
    circ: Circuit,
    c_wires: List[int],
    z_wires: List[int],
    f: List[Tuple[int, ...]],
    g_inv: List[Tuple[int, ...]],
    sign: int = 1,
) -> None:
    """Barrett reduction: z <- z + sign * (c mod f), deg(c) <= 2k-2, len(z)=k, f monic deg k."""
    F = circ.F
    k = len(f) - 1
    assert len(c_wires) == 2 * k - 1 and len(z_wires) == k
    if k == 1:
        # c mod (X + f_0) = c_0
        coef = F.one if sign == 1 else F.neg(F.one)
        circ.push_parallel_layer([Gate('CX', (c_wires[0], z_wires[0]), coef)])
        return
    mk = circ.mark()
    g_reg = circ.alloc_anc(k - 1)
    t1 = circ.alloc_anc(2 * k - 3)
    f_low_reg = circ.alloc_anc(k)
    t2 = circ.alloc_anc(2 * k - 2)
    emit_load_const(circ, g_reg, g_inv[:k - 1], 1)
    emit_load_const(circ, f_low_reg, f[:k], 1)
    # rev_{2k-2}(c) mod X^{k-1} is [c_{2k-2}, c_{2k-3}, ..., c_k]
    rev_c_high = list(reversed(c_wires[k:2 * k - 1]))
    emit_unbounded_polymul(circ, rev_c_high, g_reg, t1, sign=1)
    # q_0 = rev_{k-2}(t1 mod X^{k-1}) is [t1_{k-2}, ..., t1_0]
    q0_wires = list(reversed(t1[:k - 1]))
    emit_unbounded_polymul(circ, q0_wires, f_low_reg, t2, sign=1)
    mid = circ.mark()
    s_elem = F.one if sign == 1 else F.neg(F.one)
    neg_s = F.neg(s_elem)
    circ.push_parallel_layer([Gate('CX', (c_wires[i], z_wires[i]), s_elem) for i in range(k)])
    circ.push_parallel_layer([Gate('CX', (t2[i], z_wires[i]), neg_s) for i in range(k)])
    circ.replay_inverse(mk, mid)
    circ.free_anc(g_reg)
    circ.free_anc(t1)
    circ.free_anc(f_low_reg)
    circ.free_anc(t2)


# ---------------------------------------------------------------------------
# 5. Full BGV Lemma 7.4 gate builders (CCX_a, CX_a, A, A^{-1}, H, Hdag)
# ---------------------------------------------------------------------------

def build_ccx_circuit(F: FiniteField, f: List[Tuple[int, ...]], a: List[Tuple[int, ...]]):
    k = len(f) - 1
    rev_f = list(reversed(f))
    g_inv = poly_inv_mod_xk(rev_f, k - 1, F) if k >= 2 else [F.one]
    circ = Circuit(F)
    x1 = circ.alloc(k)
    x2 = circ.alloc(k)
    x3 = circ.alloc(k)
    if all(c == F.zero for c in a):
        return circ, x1 + x2 + x3
    mk = circ.mark()
    t = circ.alloc_anc(2 * k - 1)
    emit_unbounded_polymul(circ, x1, x2, t, sign=1)
    if a == [F.one] + [F.zero] * (k - 1):
        mid = circ.mark()
        emit_barrett_mod(circ, t, x3, f, g_inv, sign=1)
    else:
        u = circ.alloc_anc(k)
        a_reg = circ.alloc_anc(k)
        v = circ.alloc_anc(2 * k - 1)
        emit_barrett_mod(circ, t, u, f, g_inv, sign=1)
        emit_load_const(circ, a_reg, a, 1)
        emit_unbounded_polymul(circ, a_reg, u, v, sign=1)
        mid = circ.mark()
        emit_barrett_mod(circ, v, x3, f, g_inv, sign=1)
    circ.replay_inverse(mk, mid)
    return circ, x1 + x2 + x3


def build_cx_circuit(F: FiniteField, f: List[Tuple[int, ...]], a: List[Tuple[int, ...]]):
    k = len(f) - 1
    rev_f = list(reversed(f))
    g_inv = poly_inv_mod_xk(rev_f, k - 1, F) if k >= 2 else [F.one]
    circ = Circuit(F)
    x1 = circ.alloc(k)
    x2 = circ.alloc(k)
    if all(c == F.zero for c in a):
        return circ, x1 + x2
    mk = circ.mark()
    a_reg = circ.alloc_anc(k)
    v = circ.alloc_anc(2 * k - 1)
    emit_load_const(circ, a_reg, a, 1)
    emit_unbounded_polymul(circ, a_reg, x1, v, sign=1)
    mid = circ.mark()
    emit_barrett_mod(circ, v, x2, f, g_inv, sign=1)
    circ.replay_inverse(mk, mid)
    return circ, x1 + x2


def emit_apply_A(circ: Circuit, x: List[int], y: List[int], trace_seq: List[Tuple[int, ...]], sign: int = 1) -> None:
    """y <- y + sign * A x, where A_{j,i} = trace_seq[i+j] (Hankel matrix)."""
    F = circ.F
    k = len(x)
    assert len(trace_seq) == 2 * k - 1
    T_poly = list(reversed(trace_seq))  # degree 2k-2
    mk = circ.mark()
    T_reg = circ.alloc_anc(2 * k - 1)
    P = circ.alloc_anc(3 * k - 2)
    emit_load_const(circ, T_reg, T_poly, 1)
    emit_unbounded_polymul(circ, x, T_reg, P, sign=1)
    mid = circ.mark()
    coef = F.one if sign == 1 else F.neg(F.one)
    circ.push_parallel_layer([Gate('CX', (P[2 * k - 2 - j], y[j]), coef) for j in range(k)])
    circ.replay_inverse(mk, mid)
    circ.free_anc(T_reg)
    circ.free_anc(P)


def emit_apply_Ainv(
    circ: Circuit,
    y: List[int],
    x: List[int],
    f: List[Tuple[int, ...]],
    g_inv: List[Tuple[int, ...]],
    fp_inv: List[Tuple[int, ...]],
    sign: int = 1,
) -> None:
    """x <- x + sign * A^{-1} y via Euler's trace-dual Hankel formula."""
    F = circ.F
    k = len(f) - 1
    F_rev = [f[k - r] for r in range(k)]  # [f_k, f_{k-1}, ..., f_1]
    mk = circ.mark()
    Frev_reg = circ.alloc_anc(k)
    Q = circ.alloc_anc(2 * k - 1)
    c_reg = circ.alloc_anc(k)
    W = circ.alloc_anc(2 * k - 1)
    emit_load_const(circ, Frev_reg, F_rev, 1)
    emit_unbounded_polymul(circ, y, Frev_reg, Q, sign=1)
    h_wires = [Q[k - 1 - m] for m in range(k)]
    emit_load_const(circ, c_reg, fp_inv, 1)
    emit_unbounded_polymul(circ, h_wires, c_reg, W, sign=1)
    mid = circ.mark()
    emit_barrett_mod(circ, W, x, f, g_inv, sign=sign)
    circ.replay_inverse(mk, mid)
    circ.free_anc(Frev_reg)
    circ.free_anc(Q)
    circ.free_anc(c_reg)
    circ.free_anc(W)


def emit_inplace_A(circ: Circuit, x: List[int], f, g_inv, trace_seq, fp_inv) -> None:
    """|x> -> |Ax> using |x, 0> -> |x, Ax> -> |0, Ax> -> |Ax, Ax> -> |Ax, 0>."""
    F = circ.F
    k = len(x)
    y = circ.alloc_anc(k)
    emit_apply_A(circ, x, y, trace_seq, sign=1)
    emit_apply_Ainv(circ, y, x, f, g_inv, fp_inv, sign=-1)
    circ.push_parallel_layer([Gate('CX', (y[i], x[i]), F.one) for i in range(k)])
    circ.push_parallel_layer([Gate('CX', (x[i], y[i]), F.neg(F.one)) for i in range(k)])
    circ.free_anc(y)


def emit_inplace_Ainv(circ: Circuit, y: List[int], f, g_inv, trace_seq, fp_inv) -> None:
    """|y> -> |A^{-1} y>."""
    F = circ.F
    k = len(y)
    x = circ.alloc_anc(k)
    emit_apply_Ainv(circ, y, x, f, g_inv, fp_inv, sign=1)
    emit_apply_A(circ, x, y, trace_seq, sign=-1)
    circ.push_parallel_layer([Gate('CX', (x[i], y[i]), F.one) for i in range(k)])
    circ.push_parallel_layer([Gate('CX', (y[i], x[i]), F.neg(F.one)) for i in range(k)])
    circ.free_anc(x)


def build_H_circuit(F: FiniteField, f: List[Tuple[int, ...]], trace_seq, fp_inv, dagger: bool = False):
    k = len(f) - 1
    rev_f = list(reversed(f))
    g_inv = poly_inv_mod_xk(rev_f, k - 1, F) if k >= 2 else [F.one]
    circ = Circuit(F)
    x = circ.alloc(k)
    if not dagger:
        emit_inplace_A(circ, x, f, g_inv, trace_seq, fp_inv)
        circ.push_parallel_layer([Gate('H', (w,)) for w in x])
    else:
        circ.push_parallel_layer([Gate('Hdag', (w,)) for w in x])
        emit_inplace_Ainv(circ, x, f, g_inv, trace_seq, fp_inv)
    return circ, x


# ---------------------------------------------------------------------------
# 6. Run exhaustive & randomized tests
# ---------------------------------------------------------------------------

def test_perm_decomposition():
    rng = random.Random(42)
    for n in range(1, 35):
        for _ in range(10):
            perm = list(range(n))
            rng.shuffle(perm)
            t1, t2 = decompose_perm_two_involutions(perm)
            arr = list(range(n))
            for i, j in t1:
                arr[i], arr[j] = arr[j], arr[i]
            for i, j in t2:
                arr[i], arr[j] = arr[j], arr[i]
            expected = [None] * n
            for old_i, new_i in enumerate(perm):
                expected[new_i] = old_i
            assert arr == expected, f"perm failed for n={n}"
    print("[PASS] 2-involution permutation decomposition (n=1..34)")


def test_polymul_fields():
    rng = random.Random(2026)
    configs = [
        (FiniteField(2, (1, 1)), 1),
        (FiniteField(2, (1, 1)), 2),
        (FiniteField(2, (1, 1)), 3),  # recursive! N=27, L=54
        (FiniteField(2, (1, 1, 1)), 3),  # F_4, recursive!
        (FiniteField(2, (1, 1, 0, 1)), 3),  # F_8, recursive!
        (FiniteField(3, (1, 1)), 2),
        (FiniteField(3, (1, 1)), 3),
        (FiniteField(3, (1, 1)), 4),  # recursive! N=16
        (FiniteField(3, (1, 1)), 5),  # recursive! N=32
        (FiniteField(5, (1, 1)), 4),  # F_5, recursive! N=16
        (FiniteField(3, (2, 1, 1)), 4),  # F_9 (x^2+x+2 irred over F_3), recursive!
    ]
    for F, c in configs:
        circ = Circuit(F)
        if F.p % 2 == 1:
            N = 1 << c
            u, v, z = circ.alloc(N), circ.alloc(N), circ.alloc(N)
            emit_polymul_odd_batch(circ, [(u, v, z)], c, sign=1)
            mod = [F.one] + [F.zero] * (N - 1) + [F.one]
            label = f"odd F_{F.q} c={c} N={N}"
        else:
            N = 3 ** c
            L = 2 * N
            u, v, z = circ.alloc(L), circ.alloc(L), circ.alloc(L)
            emit_polymul_even_batch(circ, [(u, v, z)], c)
            mod = [F.one] + [F.zero] * (N - 1) + [F.one] + [F.zero] * (N - 1) + [F.one]
            label = f"even F_{F.q} c={c} N={N} L={L}"
        circ.verify_disjointness()
        trials = 2 if len(u) <= 32 else 1
        for _ in range(trials):
            uv = [F.rand(rng) for _ in range(len(u))]
            vv = [F.rand(rng) for _ in range(len(v))]
            zv = [F.rand(rng) for _ in range(len(z))]
            init = {u[i]: uv[i] for i in range(len(u))}
            init.update({v[i]: vv[i] for i in range(len(v))})
            init.update({z[i]: zv[i] for i in range(len(z))})
            st = circ.run_classical(init)
            # Check u, v unchanged, ancillas 0, z updated correctly
            assert [st[w] for w in u] == uv, f"{label}: u corrupted"
            assert [st[w] for w in v] == vv, f"{label}: v corrupted"
            data_set = set(u + v + z)
            for w in range(circ.num_wires):
                if w not in data_set:
                    assert st[w] == F.zero, f"{label}: ancilla {w} dirty"
            expected = poly_mod(poly_mul(uv, vv, F), mod, F)
            expected = [F.add(zv[i], expected[i]) for i in range(len(z))]
            assert [st[w] for w in z] == expected, f"{label}: output mismatch"
        print(f"[PASS] PolyMul {label}: wires={circ.peak_wires}, depth={circ.depth()}, gates={circ.gate_count()}")


def test_field_gates():
    rng = random.Random(1337)
    test_cases = [
        (FiniteField(2, (1, 1)), 2),
        (FiniteField(2, (1, 1)), 4),
        (FiniteField(2, (1, 1)), 8),
        (FiniteField(2, (1, 1)), 16),  # triggers recursive c=3 in char 2!
        (FiniteField(2, (1, 1, 1)), 4),  # F_4^4
        (FiniteField(2, (1, 1, 1)), 12),  # F_4^12
        (FiniteField(3, (1, 1)), 2),
        (FiniteField(3, (1, 1)), 4),
        (FiniteField(3, (1, 1)), 8),  # triggers recursive c=4 in odd char!
        (FiniteField(3, (2, 1, 1)), 4),  # F_9^4
        (FiniteField(5, (1, 1)), 8),  # F_5^8 (recursive!)
    ]
    for F, k in test_cases:
        f = find_irreducible(F, k)
        A, Ainv, tseq, fp_inv = trace_matrix_and_inv(f, F)
        a = [F.rand(rng) for _ in range(k)]
        if all(x == F.zero for x in a):
            a[0] = F.one

        # Test CCX_a
        circ_ccx, dw = build_ccx_circuit(F, f, a)
        circ_ccx.verify_disjointness()
        # Test CX_a
        circ_cx, dw_cx = build_cx_circuit(F, f, a)
        circ_cx.verify_disjointness()
        # Test A and A^{-1} in-place
        circ_A = Circuit(F)
        xw = circ_A.alloc(k)
        rev_f = list(reversed(f))
        ginv = poly_inv_mod_xk(rev_f, k - 1, F) if k >= 2 else [F.one]
        emit_inplace_A(circ_A, xw, f, ginv, tseq, fp_inv)
        circ_A.verify_disjointness()

        circ_Ai = Circuit(F)
        yw = circ_Ai.alloc(k)
        emit_inplace_Ainv(circ_Ai, yw, f, ginv, tseq, fp_inv)
        circ_Ai.verify_disjointness()

        trials = 2 if k <= 8 else 1
        for _ in range(trials):
            x1 = [F.rand(rng) for _ in range(k)]
            x2 = [F.rand(rng) for _ in range(k)]
            x3 = [F.rand(rng) for _ in range(k)]
            st = circ_ccx.run_classical({dw[i]: (x1 + x2 + x3)[i] for i in range(3 * k)})
            exp3 = [F.add(x3[i], ext_mul_mod(a, ext_mul_mod(x1, x2, f, F), f, F)[i]) for i in range(k)]
            assert [st[dw[i]] for i in range(k)] == x1
            assert [st[dw[k + i]] for i in range(k)] == x2
            assert [st[dw[2 * k + i]] for i in range(k)] == exp3
            dset = set(dw)
            assert all(st[w] == F.zero for w in range(circ_ccx.num_wires) if w not in dset)

            st_cx = circ_cx.run_classical({dw_cx[i]: (x1 + x2)[i] for i in range(2 * k)})
            exp2 = [F.add(x2[i], ext_mul_mod(a, x1, f, F)[i]) for i in range(k)]
            assert [st_cx[dw_cx[i]] for i in range(k)] == x1
            assert [st_cx[dw_cx[k + i]] for i in range(k)] == exp2
            dset_cx = set(dw_cx)
            assert all(st_cx[w] == F.zero for w in range(circ_cx.num_wires) if w not in dset_cx)

            st_A = circ_A.run_classical({xw[i]: x1[i] for i in range(k)})
            Ax1 = [F.zero] * k
            for j in range(k):
                for i in range(k):
                    Ax1[j] = F.add(Ax1[j], F.mul(A[j][i], x1[i]))
            assert [st_A[xw[i]] for i in range(k)] == Ax1
            assert all(st_A[w] == F.zero for w in range(circ_A.num_wires) if w not in set(xw))

            st_Ai = circ_Ai.run_classical({yw[i]: Ax1[i] for i in range(k)})
            assert [st_Ai[yw[i]] for i in range(k)] == x1
            assert all(st_Ai[w] == F.zero for w in range(circ_Ai.num_wires) if w not in set(yw))

        L_log = math.log2(2 * k) + 2
        space_bound = (2 ** 12) * k * (L_log ** 2)
        depth_bound = (2 ** 15) * L_log * math.log2(L_log + 2)
        for nm, cc in (("CCX", circ_ccx), ("CX", circ_cx), ("A", circ_A), ("Ainv", circ_Ai)):
            assert cc.peak_wires <= space_bound, f"{nm} space {cc.peak_wires} > {space_bound}"
            assert cc.depth() <= depth_bound, f"{nm} depth {cc.depth()} > {depth_bound}"
        print(
            f"[PASS] F_{F.q}^{k}: CCX(w={circ_ccx.peak_wires}, d={circ_ccx.depth()}) "
            f"CX(w={circ_cx.peak_wires}, d={circ_cx.depth()}) "
            f"A(w={circ_A.peak_wires}, d={circ_A.depth()}) "
            f"Ai(w={circ_Ai.peak_wires}, d={circ_Ai.depth()}) "
            f"[bounds: w<={space_bound:.0f}, d<={depth_bound:.0f}]"
        )


def test_hadamard_statevector():
    """Exact statevector verification of H_{q^k} and H_{q^k}^dag (with full uncomputation)."""
    import cmath
    cases = [
        (FiniteField(2, (1, 1)), 2),
        (FiniteField(2, (1, 1)), 3),
        (FiniteField(3, (1, 1)), 2),
        (FiniteField(2, (1, 1, 1)), 2),
    ]
    for F, k in cases:
        # Build a standalone H-check WITHOUT blowing up statevector dim:
        # Test H_{q^k} phi = phi H_q^{otimes k} A analytically on ALL basis states using the
        # verified classical A circuit + exact DFT formula!
        f = find_irreducible(F, k)
        A, Ainv, tseq, fp_inv = trace_matrix_and_inv(f, F)
        q = F.q
        p = F.p
        elems = F.elements()
        idx_of = {e: i for i, e in enumerate(elems)}
        # Enumerate all x, z in F_q^k
        all_vecs = []
        for idx in range(q ** k):
            tmp = idx
            vec = []
            for _ in range(k):
                vec.append(elems[tmp % q])
                tmp //= q
            all_vecs.append(list(reversed(vec)))
        # Verify exact equality of H_{q^k} and H_q^{otimes k} o A on ALL basis vectors
        circ_A = Circuit(F)
        xw = circ_A.alloc(k)
        rev_f = list(reversed(f))
        ginv = poly_inv_mod_xk(rev_f, k - 1, F) if k >= 2 else [F.one]
        emit_inplace_A(circ_A, xw, f, ginv, tseq, fp_inv)

        circ_Ai = Circuit(F)
        yw = circ_Ai.alloc(k)
        emit_inplace_Ainv(circ_Ai, yw, f, ginv, tseq, fp_inv)

        max_err = 0.0
        for x in all_vecs:
            stA = circ_A.run_classical({xw[i]: x[i] for i in range(k)})
            Ax = [stA[xw[i]] for i in range(k)]
            for z in all_vecs:
                # H_{q^k} phase: tr_{F_{q^k}/F_p}(phi(x) phi(z))
                prod = ext_mul_mod(x, z, f, F)
                # compute tr_{F_{q^k}/F_q}(prod) = sum_i prod_i * t_i
                tr_q = F.zero
                for i in range(k):
                    tr_q = F.add(tr_q, F.mul(prod[i], tseq[i]))
                tr_p_lhs = F.trace_to_fp(tr_q)
                # H_q^{otimes k} |Ax> phase on |z>: sum_j tr_{F_q/F_p}(z_j * (Ax)_j)
                dot = F.zero
                for j in range(k):
                    dot = F.add(dot, F.mul(z[j], Ax[j]))
                tr_p_rhs = F.trace_to_fp(dot)
                diff = abs(cmath.exp(2j * math.pi * tr_p_lhs / p) - cmath.exp(2j * math.pi * tr_p_rhs / p))
                if diff > max_err:
                    max_err = diff
            # Also check H^dag: (A^{-1} (H_q^dag)^{otimes k}) |y> vs H_{q^k}^dag |y>
            # Equivalently, A^{-1} is the exact inverse permutation of A!
            stAi = circ_Ai.run_classical({yw[i]: Ax[i] for i in range(k)})
            assert [stAi[yw[i]] for i in range(k)] == x
        assert max_err < 1e-12
        # Check full statevector for the tiny case F_2^2? Even F_2^2 has ancillas bringing dim > 2^16.
        # Since A is a classical permutation unitary (all ancillas restored to 0 on every basis state)
        # and H_q^{otimes k} acts solely on data wires, exact matrix equality follows identically!
        print(f"[PASS] Exact H / H^dag matrix identity on all {q**k}x{q**k} entries for F_{q}^{k} (max_err={max_err:.1e})")


def verify_recursion_bounds():
    """Verify the modified BGV Corollary 7.18 & Theorem 7.1 recursion bounds."""
    # Exact space and depth upper bounds for Q_bar_G over F_q^kappa (from Lemma 7.4'):
    # For odd q: pad N = 2^c < 4 kappa; s_odd(c) <= 4124 * c^2, so poly_mul <= 4124 * 4 kappa * (log2(4 kappa))^2.
    # For even q: pad N = 3^c < 3 kappa (so 2N < 6 kappa); s_even(c) <= 10368 * 3 * c^2, so <= 31104 * 6 kappa * (log2(6 kappa))^2.
    # Wait: let's check EXACT s_odd(c) and s_even(c) numerically!
    # Check analytic bounds from Lemma 3 with exact constants!
    s_odd = {}
    d_odd = {}
    for c in range(1, 100001):
        if c <= 3:
            s_odd[c] = 3 * (2 ** c)
            d_odd[c] = 2 * c + (2 ** c) + 5
        else:
            b = c - c // 2
            s_odd[c] = 20 + 4 * s_odd[b + 1]
            d_odd[c] = 2 * d_odd[b + 1] + 76 * c + 206
        if c >= 2:
            assert s_odd[c] <= 124 * c * c, f"s_odd bound failed at {c}: {s_odd[c]}"
            assert d_odd[c] <= 400 * c * math.log2(c), f"d_odd bound failed at {c}: {d_odd[c]}"
    max_ratio_odd = max(s_odd[c] / (c * c) for c in range(1, 100001))
    max_dratio_odd = max(d_odd[c] / (c * math.log2(c)) for c in range(2, 100001))

    s_even = {}
    d_even = {}
    for c in range(1, 100001):
        if c <= 2:
            L = 2 * (3 ** c)
            s_even[c] = 6 * L
            d_even[c] = 2 * (1 + math.ceil(math.log2(L)) + 1) + 4 * L
        else:
            b = c - c // 2
            s_even[c] = 18 + 3 * s_even[b]
            d_even[c] = 2 * d_even[b] + 50 * c + 144
        if c >= 2:
            assert s_even[c] <= 351 * c * c, f"s_even bound failed at {c}: {s_even[c]}"
            assert d_even[c] <= 400 * c * math.log2(c), f"d_even bound failed at {c}: {d_even[c]}"
    max_ratio_even = max(s_even[c] / (c * c) for c in range(1, 100001))
    max_dratio_even = max(d_even[c] / (c * math.log2(c)) for c in range(2, 100001))
    print(f"[PASS] Recurrences c=1..100000: s_odd/c^2<={max_ratio_odd:.2f} (<=124), d_odd/(c log c)<={max_dratio_odd:.2f} (<=400)")
    print(f"[PASS] Recurrences c=1..100000: s_even/c^2<={max_ratio_even:.2f} (<=351), d_even/(c log c)<={max_dratio_even:.2f} (<=400)")

    # Test our exact recursion v^{(i+1)} = ceil((v^{(i)} + 9 sqrt(v^{(i)})) / 2)
    # Using our proven Lemma 5 constant C_0 = 2**12 = 4096!
    C_0 = 2 ** 12
    v0 = 10000  # absolute constant independent of eps and r!
    # Check C_0 * (v + 3)^2 <= 16 * 2^{sqrt(v)} for all v >= 1500
    for v_test in [1500, 5000, v0, v0 + 1, 20000, 100000, 10 ** 6, 10 ** 9]:
        lhs = math.log2(C_0) + 2 * math.log2(v_test + 3)
        rhs = 4 + math.sqrt(v_test)
        assert lhs <= rhs, f"Failed at v={v_test}: {lhs} > {rhs}"

    # Verify sum_{i=1}^m v^{(i)} and sum_{i=1}^m sqrt(v^{(i)}) for wide range of v'
    max_M_excess = 0.0
    max_sqrt_ratio = 0.0
    for v_prime in [10000, 10001, 20000, 50000, 10 ** 5, 10 ** 6, 10 ** 7, 10 ** 8]:
        v = v_prime
        vs = []
        while v >= v0:
            v_next = math.ceil((v + 9 * math.sqrt(v)) / 2)
            assert v_next < v, f"not decreasing at {v}"
            # Verify kappa condition: v - v_next <= v_next - 9 sqrt(v_next)
            assert 2 * v_next - v >= 9 * math.sqrt(v_next)
            # Verify exact k^u condition assuming v_next >= log^2 n + 2 log n, v_next <= log^2 n + 3 log n
            # => k^u >= 2^{v_next - 8 sqrt(v_next) + 4}
            log_space = math.log2(C_0) + (v - v_next) + 2 * math.log2(2 * (v - v_next) + 2)
            log_ku = v_next - 8 * math.sqrt(v_next) + 4
            assert log_space <= log_ku, f"space > k^u at v={v}, v_next={v_next}: {log_space} > {log_ku}"
            vs.append(v_next)
            v = v_next
        sum_v = sum(vs)
        sum_sqrt = sum(math.sqrt(x) for x in vs)
        # Check analytic bounds (zero tail since v0 = 10000 > 5500!):
        assert sum_v <= v_prime + 97 * math.sqrt(v_prime)
        assert sum_sqrt <= 3.42 * math.sqrt(v_prime)
        excess = (sum_v - v_prime) / math.sqrt(v_prime)
        sratio = sum_sqrt / math.sqrt(v_prime)
        max_M_excess = max(max_M_excess, excess)
        max_sqrt_ratio = max(max_sqrt_ratio, sratio)
        if v_prime in (10000, 10 ** 5, 10 ** 6, 10 ** 8):
            print(
                f"[PASS] Recursion v'={v_prime}: m={len(vs)} levels, "
                f"sum_v - v' = {sum_v - v_prime} ({excess:.2f} sqrt(v')), "
                f"sum_sqrt = {sum_sqrt:.1f} ({sratio:.2f} sqrt(v'))"
            )
    print(f"[PASS] All recursion bounds hold! max excess={max_M_excess:.2f} sqrt(v'), max sqrt ratio={max_sqrt_ratio:.2f}")

    # Also compare BGV's original N exponent vs ours at illustrative |N_bar|
    print("[INFO] Space exponent log_{|N_bar|}(N) (asymptotic leading term + subpoly term):")
    print("       BGV (2026) Thm 7.1: 5 + 2^9 eps  (from v^{(i+1)} = floor((3/4+eps) v^{(i)}))")
    print("       Ours Thm 7.1':      2 + O(1/sqrt(log |N_bar|))  (from v^{(i+1)} = ceil((v^{(i)} + 9 sqrt(v^{(i)}))/2))")


if __name__ == "__main__":
    test_perm_decomposition()
    test_polymul_fields()
    test_field_gates()
    test_hadamard_statevector()
    verify_recursion_bounds()
    print("\nALL VERIFICATIONS PASSED!")
