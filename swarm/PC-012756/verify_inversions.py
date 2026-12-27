"""Independent checks for both inversion CSVs. Python standard library only.

No imports from the solver or table generator. The numerical check integrates
in position using Simpson's rule and bisects the normalized flux equation.
The separate no-root check uses interval arithmetic and a right-endpoint
lower sum. See CERTIFICATE.md for the inequalities.
"""
from __future__ import annotations

import csv
import math
from collections import Counter
from decimal import Decimal, localcontext
from functools import lru_cache
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
R_STR = "8.31446261815324"
R = float(R_STR)
PAIRS = ((210, 270), (270, 330), (330, 390), (340, 400), (400, 460))
NAMES = ("houben_2019", "reiter_1996", "forcey_1988", "xiukui_1989")
PRESSURES = (100, 10000, 100000)
REFS = ("Tc", "Tmean", "Th")
NO_ROOT = "no_root_in_range"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


class Interval:
    """Closed intervals using Decimal, rounded outward after every operation.

    All inputs are exact finite decimals or integers. An adjacent representable
    number on either side encloses a correctly rounded arithmetic, sqrt or exp
    result. Only strictly positive denominators are used here.
    """
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Decimal(lo)
        self.hi = self.lo if hi is None else Decimal(hi)

    def __add__(self, y):
        return Interval((self.lo + y.lo).next_minus(), (self.hi + y.hi).next_plus())

    def __sub__(self, y):
        return Interval((self.lo - y.hi).next_minus(), (self.hi - y.lo).next_plus())

    def __mul__(self, y):
        corners = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Interval(min(corners).next_minus(), max(corners).next_plus())

    def __truediv__(self, y):
        require(y.lo > 0, "denominator must be positive")
        return self * Interval((1/y.hi).next_minus(), (1/y.lo).next_plus())

    def exp(self):
        return Interval(self.lo.exp().next_minus(), self.hi.exp().next_plus())

    def sqrt(self):
        require(self.lo >= 0, "negative square root")
        return Interval(self.lo.sqrt().next_minus(), self.hi.sqrt().next_plus())


def scales(name, tag, T, p, cast=float):
    """Reconstruct L and B from unscaled data, using floats or intervals."""
    sqrt = math.sqrt if cast is float else Interval.sqrt
    exp = math.exp if cast is float else Interval.exp
    # D0, ED, S0, ES as reported or derived, before conversion H -> D.
    values = {
        "houben_2019": ("6e-7", 51000, cast("0.1"), 7000),
        "reiter_1996": ("3.70e-7", 51900, cast("46.4") / cast("56.52"), 13100),
        "forcey_1988": ("3.82e-7", 45500, cast("1.5"), 18510),
        "xiukui_1989": ("4.79e-7", 51590, cast("3.90") / cast("4.79"), 12470),
    }
    d0, ed, s0, es = values[name]
    d0 = cast(d0)
    if name != "houben_2019":
        d0 = d0 * sqrt(cast("1.007825") / cast("2.014102"))
    rt = cast(R_STR) * T
    S = s0 * exp(cast(-es) / rt)
    L = d0 * exp(cast(-ed) / rt) * S * sqrt(p) / cast("0.001")
    if tag == "DLR":
        return L, None, ed, es
    kr0, ekr = ("6.8e-3", 20400) if tag == "Clean" else ("5.5e-6", 41200)
    kr = cast(kr0) * exp(cast(-ekr) / rt)
    if tag != "Ox_unsc":
        kr = kr * sqrt(cast("3.016049") / cast("2.014102"))
    if tag == "Ox_2x":
        kr = kr * cast(2)
    return L, kr * S * S * p, ed, es


@lru_cache(None)
def spatial_nodes(a, b, n):
    # k(T(x))^2 is linear in x for a linear conductivity and constant heat flux.
    ka2 = (9.248 + 0.01571*a)**2
    kb2 = (9.248 + 0.01571*b)**2
    def reciprocal_shift(i):
        T = (math.sqrt(ka2 + (kb2-ka2)*(i/n)) - 9.248) / 0.01571
        return 1/T - 1/a
    return tuple(reciprocal_shift(i) for i in range(n+1))


@lru_cache(None)
def simpson(a, b, ed, q, n=4096):
    u = spatial_nodes(a, b, n)
    f = (ed-q)/R
    odd = math.fsum(math.exp(f*u[i]) for i in range(1, n, 2))
    even = math.fsum(math.exp(f*u[i]) for i in range(2, n, 2))
    return (1 + 4*odd + 2*even + math.exp(f*(1/b-1/a))) / (3*n)


@lru_cache(None)
def flux(name, tag, p, a, b, q):
    """Solve F(J) = A J + B sqrt(J) - sqrt(1 - C J) = 0 by bisection."""
    L, inlet, ed, es = scales(name, tag, a, p)
    _, exit_rate, _, _ = scales(name, tag, b, p)
    integral = 1.0 if a == b else simpson(a, b, ed, q)
    A = 0.0 if tag == "SLR" else integral/L
    if inlet is None:
        return 1/A
    B = math.exp(-(es+q)*(1/b-1/a)/R)/math.sqrt(exit_rate)
    C = 1/inlet
    lo, hi = 0.0, min(inlet, 1/(B*B), 1/A if A else math.inf)
    for _ in range(80):
        j = (lo+hi)/2
        if A*j+B*math.sqrt(j) < math.sqrt(max(0.0, 1-C*j)):
            lo = j
        else:
            hi = j
    return (lo+hi)/2


I = Interval


@lru_cache(None)
def lower_sum(t0_c, td_c, ed, q, n):
    """Enclose a lower sum for the integral in §3.4 at the maximizing endpoint."""
    require((td_c - t0_c)*(ed - q) > 0, "need a decreasing integrand")
    t0, td = I(t0_c)+I("273.15"), I(td_c)+I("273.15")
    k0, k1 = I("9.248"), I("0.01571")
    kbar = k0 + k1*(t0+td)/I(2)
    step = I(td_c - t0_c)/I(n)
    factor = I(ed - q)/I(R_STR)
    total = I(0)
    for i in range(1, n+1):
        t = t0 + step*I(i)
        k_mid = k0 + k1*(t-step/I(2))
        total = total + k_mid * (factor*(I(1)/t - I(1)/t0)).exp()
    return total / (I(n)*kbar)


def exclude(row, key):
    """Return which inequality certifies this missing root, or fail."""
    tc, th, name, tag, p, loading, ref = key
    tr = {"Tc": tc, "Tmean": (tc+th)//2, "Th": th}[ref]
    hc = loading == "HC"
    ta, tb = (th, tc) if hc else (tc, th)
    a, b, r = (I(t)+I("273.15") for t in (ta, tb, tr))
    Li, Bi, _, _ = scales(name, tag, r, I(p), I)
    # The printed isothermal flux is only a proposed witness. Verify a lower
    # bound on it from the isothermal equation before using it.
    ji = I(row["J_iso_mol_m2_s"]) * I("0.99999999")
    require(ji.lo > 0, key)
    v = I(0) if Bi is None else ji/Bi
    term = I(0) if tag == "SLR" else ji/Li
    require((term + v.sqrt() - (I(1)-v).sqrt()).hi < 0, ("isothermal lower bound", key))
    trial = ji*I("2.5")
    L, Ba, ed, es = scales(name, tag, a, I(p), I)
    _, Bb, _, _ = scales(name, tag, b, I(p), I)
    if Ba is not None and trial.lo > Ba.hi:
        return "entry rate"
    q = 400000 if hc else -300000
    reaction = I(-1)
    if Ba is not None:
        w = (I(-es-q)*(I(1)/b-I(1)/a)/I(R_STR)).exp()
        reaction = w*(trial/Bb).sqrt() - (I(1)-trial/Ba).sqrt()
    if reaction.lo > 0:
        return "surface terms"
    require(tag != "SLR", ("unexpected SLR candidate", key))
    for n in (64, 256, 1024, 4096, 16384):
        f_bound = trial/L * lower_sum(ta, tb, ed, q, n) + reaction
        if f_bound.lo > 0:
            return f"integral, N={n}"
    raise ValueError(("could not exclude", key))


def load_csv(name):
    with (HERE/"results"/name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def case_key(row):
    p = float(row["p1_Pa"])
    require(float(row["p2_Pa"]) == 0 and p.is_integer(), "unexpected pressures")
    return (int(row["Tc_C"]), int(row["Th_C"]), row["bulk"], row["regime_tag"], int(p))


def verify():
    cases = [(b, "DLR", 10000) for b in NAMES]
    cases += [(b, "Ox", p) for b, p in product(NAMES, PRESSURES)]
    cases += [(NAMES[0], t, p) for t, p in
              (("Clean", 100), ("Ox_unsc", 10000), ("Ox_2x", 10000), ("SLR", 1))]
    expected = {pair + case for pair, case in product(PAIRS, cases)}
    wide = load_csv("qstar_2p5x_inversion.csv")
    table = {case_key(r): r for r in wide}
    require(len(table) == len(wide) and set(table) == expected, "comparison grid")
    audit = load_csv("inversion_checks.csv")
    todo = {k+(o, ref) for k, o, ref in product(expected, ("HC", "CH"), REFS)}
    reasons, errors, edge_errors, excluded_gaps = Counter(), [], [], []
    for r in audit:
        case = case_key(r)
        loading, ref = r["loading"], r["ref"]
        key = case + (loading, ref)
        todo.remove(key)  # also rejects duplicates and unexpected cases
        tc, th, name, tag, p = case
        require(r["model"] == table[case]["model"], key)
        cold, hot = tc + 273.15, th + 273.15
        a, b = (hot, cold) if loading == "HC" else (cold, hot)
        tr = {"Tc": cold, "Tmean": (cold+hot)/2, "Th": hot}[ref]
        ji = flux(name, tag, p, tr, tr, 0)
        j0 = flux(name, tag, p, a, b, 0)
        require(abs(float(r["J_iso_mol_m2_s"])/ji-1) < 1e-10, ("Jiso", key))
        require(abs(float(r["J_Q0_mol_m2_s"])/j0-1) < 1e-10, ("J0", key))
        require(r["ratio_Q0"] == table[case][f"{loading}_Q0_vs_{ref}"], key)
        require(abs(float(r["ratio_Q0"])-j0/ji) < 6e-10, ("ratio at zero", key))
        _, inlet, _, _ = scales(name, tag, a, p)
        cap = r["entry_rate_over_J_iso"]
        require(cap == "n/a" if inlet is None else abs(float(cap)*ji/inlet-1) < 1e-10, key)

        def ratio(q_kj):
            return flux(name, tag, p, a, b, 1000*q_kj)/ji

        require(float(r["Q_lo_kJmol"]) == -300 and float(r["Q_hi_kJmol"]) == 400, key)
        low, high = ratio(-300), ratio(400)
        edge_error = max(abs(float(r["ratio_lo"])/low-1), abs(float(r["ratio_hi"])/high-1))
        require(edge_error < 1e-9, ("endpoint error", edge_error, key))
        edge_errors.append(edge_error)
        require((low < j0/ji < high) if loading == "HC" else (high < j0/ji < low), key)
        value = r["Q25_kJmol"]
        require(value == table[case][f"Q25_{loading}_{ref}_kJ"], key)
        if value == NO_ROOT:
            require(max(low, high) < 2.5 and r["abs_ratio_error"] == "n/a", key)
            excluded_gaps.append(2.5 - max(low, high))
            reasons[exclude(r, key)] += 1
        else:
            q = float(value)
            require(-300 <= q <= 400 and min(low, high) <= 2.5 <= max(low, high), key)
            err = abs(ratio(q)-2.5)
            require(err < 1e-8 and abs(err-float(r["abs_ratio_error"])) < 2e-11, ("root", key, err))
            require((ratio(q-1e-6)-2.5)*(ratio(q+1e-6)-2.5) < 0, ("local bracket", key))
            errors.append(err)
    require(not todo, ("missing audit rows", todo))
    print(f"Verified {len(audit)} inversions across {len(wide)} cases")
    print(f"Roots: {len(errors)}, max absolute ratio residual {max(errors):.3g}")
    print(f"Max relative error in endpoint ratios: {max(edge_errors):.3g}")
    print(f"Interval exclusions: {len(excluded_gaps)}, smallest numerical gap {min(excluded_gaps):.9g}")
    for k, count in sorted(reasons.items()):
        print(f"  {k}: {count}")
    print("PASS")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 36
        verify()
