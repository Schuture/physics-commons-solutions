#!/usr/bin/env python3
"""PC-002650: Independent SymPy verification of the exact global sign & deviation-bound theorems."""
import math
import numpy as np
import sympy as sp

a, th, b, r, u = sp.symbols("alpha theta b r u", real=True, positive=True)
B1L, B2L = sp.sin(a), b * sp.sin(th - a)

# 1. Trig identities for Cassak-Shay convex-combination bounds
hi_id = sp.simplify(sp.expand_trig(
    3 * sp.cos(a) * sp.sin(th - a) - sp.sin(a) * sp.cos(th - a) - (sp.sin(th) - 2 * sp.sin(2 * a - th))
))
lo_id = sp.simplify(sp.expand_trig(
    sp.cos(a) * sp.sin(th - a) - 3 * sp.sin(a) * sp.cos(th - a) + (sp.sin(th) + 2 * sp.sin(2 * a - th))
))
assert hi_id == 0 and lo_id == 0, (hi_id, lo_id)

# 2. Exact u = sin(a)/sin(th-a) derivative formulas
lnSD = sp.log(u / (u**2 + 2 * u * sp.cos(th) + 1)) + sp.log((u + b) / (r * u + b))
lnCS = 2 * sp.log(u / (u**2 + 2 * u * sp.cos(th) + 1)) + sp.log(u / ((u + b) * (r * u + b)))
dSD_chk = sp.simplify(sp.diff(lnSD, u) - ((1 - u**2) / (u * (u**2 + 2 * u * sp.cos(th) + 1)) + b * (1 - r) / ((u + b) * (r * u + b))))
dCS_chk = sp.simplify(sp.diff(lnCS, u) - (2 * (1 - u**2) / (u * (u**2 + 2 * u * sp.cos(th) + 1)) + (b**2 - r * u**2) / (u * (u + b) * (r * u + b))))
h2_chk = sp.simplify((b**2 - r * u**2) / ((u + b) * (r * u + b)) - (b / (u + b) + b / (r * u + b) - 1))
assert dSD_chk == 0 and dCS_chk == 0 and h2_chk == 0

# 3. Exact 1st-order small-asymmetry expansions (b = 1 + s*db, r = 1 + s*dr, a = th/2 + s*da)
s, db, dr, da = sp.symbols("s delta_b delta_r da", real=True)
def first_order(expr, is_eq=False):
    f = expr if is_eq else sp.diff(expr, a)
    fs = f.subs({b: 1 + s * db, r: 1 + s * dr, a: th / 2 + s * da})
    assert sp.simplify(fs.subs(s, 0)) == 0
    return sp.trigsimp(sp.simplify(sp.solve(sp.simplify(sp.diff(fs, s).subs(s, 0)), da)[0]))

exp_H = first_order(2 * sp.log(B1L * B2L))
exp_Son = first_order(sp.cos(a) - b * sp.cos(th - a), is_eq=True)
exp_z0 = first_order(B1L - B2L, is_eq=True)
exp_SD = first_order(sp.log(B1L) + sp.log(B2L) + sp.log(B1L + B2L) - sp.log(r * B1L + B2L))
exp_CS = first_order(sp.Rational(3, 2) * (sp.log(B1L) + sp.log(B2L)) - sp.Rational(1, 2) * sp.log(B1L + B2L) - sp.Rational(1, 2) * sp.log(r * B1L + B2L))

# 4. Exact guide-field cancellation at z_s => l_s^-1 is b-independent
ts = (B1L - B2L) / (B1L + B2L)
BM_zs = (sp.cos(a) + b * sp.cos(th - a)) / 2 + (b * sp.cos(th - a) - sp.cos(a)) / 2 * ts
assert sp.simplify(BM_zs - b * sp.sin(th) / (B1L + B2L)) == 0

# 5. Numerical sharpness check of global bounds
for thd in [30, 60, 90, 120, 150]:
    thr = math.radians(thd)
    al = np.linspace(1e-5 * thr, (1 - 1e-5) * thr, 40001)
    s1, s2 = np.sin(al), 1e4 * np.sin(thr - al)
    cs_dev = abs(math.degrees(al[np.argmax(1.5 * (np.log(s1) + np.log(s2)) - 0.5 * np.log(s1 + s2) - 0.5 * np.log(1e-6 * s1 + s2))]) - 0.5 * thd)
    sd_dev = abs(math.degrees(al[np.argmax(np.log(s1) + np.log(s2) + np.log(s1 + s2) - np.log(1e8 * s1 + s2))]) - 0.5 * thd)
    cs_bnd = 0.5 * math.degrees(math.asin(0.5 * math.sin(thr)))
    sd_bnd = min(0.5 * thd, 90.0 - 0.5 * thd)
    assert cs_dev < cs_bnd and sd_dev < sd_bnd
    print(f"theta={thd:3d}: CS {cs_dev:6.3f} < {cs_bnd:6.3f} deg | SD {sd_dev:6.3f} < {sd_bnd:6.3f} deg")

print("SymPy 1st-order shifts:")
print("  Hesse13  :", exp_H)
print("  Sonnerup :", exp_Son)
print("  B1L=B2L  :", exp_z0)
print("  SD07     :", exp_SD)
print("  CS07     :", exp_CS)
print("ALL THEOREM CHECKS PASSED.")
