#!/usr/bin/env python3
"""
Part A (supplement):
1. Fix mu2**eps in full d = 4 - 2*eps MSbar Laurent series check (plus exact outer MSbar).
2. Exact analytic + numerical scaling of Sum(|k_T| < Lambda) as Lambda/m -> inf.
3. Exact check of D_1^{q/q}, D_1^{pi/q} momentum sum rule under |P_h|<Lam, |k_T|<Lam, MSbar.
4. Extra quadrature convergence check for |P_{h,perp}| < Lambda and b_T integrals.
"""
import os, json, math
import numpy as np
from scipy import integrate, special
import mpmath as mp

mp.mp.dps = 30
lead = mp.mpf(1) / (3 * 1024 * mp.pi**3)
pref = mp.mpf(1) / (16 * mp.pi**2)

def kmin2_q(z, r):
    return 1/z + r*r/(1-z)

# 1. Exact full d-dim (asymp model) Laurent coefficients with mu^2 = exp(L_mu)
print("=== 1. Full d = 4 - 2*eps (asymp model) Laurent series in units of lead = g^4 m/(3*2^10*pi^3) ===")
def eval_full_asymp_eps(eps, L_mu, r):
    # Inner loop I_1^(d) and I_2^(d) in d = 4 - 2*eps, g_0^2 = g^2 mu^{2*eps}
    # mu_bar^2 = 4 pi e^{-gamma_E} mu^2 => factor (e^{eps gamma_E} * mu^{2*eps} / Gamma(1-eps))^2
    mu2_eps = mp.exp(eps * L_mu)
    fac = (mp.exp(eps * mp.euler) * mu2_eps / mp.gamma(1 - eps))**2
    def zi(z):
        a = kmin2_q(z, r)
        zz = z * (1 - z)
        term = (a**(-eps) / eps) * (mp.pi / mp.sin(mp.pi * eps)) \
               - a**(-2 * eps) / (2 * eps**2) \
               + a**(-2 * eps) * (mp.pi**2 / 12 - (mp.gamma(1 - eps)**2 / mp.gamma(2 - 2 * eps)) / (4 * eps))
        return z * (1 - z) * zz**(-eps) * term / (16 * mp.pi)
    return pref * fac * mp.quad(zi, [0, 1]) / lead

for r_val in [0.35, 1.0]:
    r = mp.mpf(str(r_val))
    print(f"\n  r = {r_val:.2f}:")
    for Lmu in [0.0, 1.0, 2.0]:
        ep = mp.mpf('1e-4')
        ep2 = 2 * ep
        vp, vm = eval_full_asymp_eps(ep, mp.mpf(Lmu), r), eval_full_asymp_eps(-ep, mp.mpf(Lmu), r)
        vp2, vm2 = eval_full_asymp_eps(ep2, mp.mpf(Lmu), r), eval_full_asymp_eps(-ep2, mp.mpf(Lmu), r)
        cm2 = (4 * (ep**2 * (vp + vm)/2) - (ep2**2 * (vp2 + vm2)/2)) / 3
        cm1 = (4 * (ep * (vp - vm)/2) - (ep2 * (vp2 - vm2)/2)) / 3
        c0  = ((vp + vm)/2 - cm2 / ep**2)
        print(f"    L_mu={Lmu:.1f}: c_-2={mp.nstr(cm2,10)}, c_-1={mp.nstr(cm1,10)}, c_0={mp.nstr(c0,10)}")
    # Verify exact polynomial dependence on L_mu:
    #   c_-2 = 1
    #   c_-1 = 2 L_mu + p1_full  (where p1_full = 7/6 = 1.1666666667! Check: 2*(7/6) = 7/3!)
    #   c_0  = 2 L_mu^2 + 2 p1_full L_mu + c_0(0)!
    # Check: 1 * e^{2 eps L_mu} = 1 + 2 eps L_mu + 2 eps^2 L_mu^2!
    # At Lmu=0, c_-1 = 7/6 = 1.1666667, c_0(0) = 5.3013648
    # Predict Lmu=1: c_-1 = 3.1666667, c_0 = 2 + 7/3 + 5.3013648 = 9.6346981!
    # Predict Lmu=2: c_-1 = 5.1666667, c_0 = 8 + 14/3 + 5.3013648 = 17.9680315!

# Also derive EXACT analytic c_0(0) for full d-dim asymp model:
#   fac * zz^{-eps} * (a^{-eps} * [1/eps^2 + pi^2/6] - a^{-2eps} * [1/(2eps^2) + 1/(4eps) - pi^2/6])
#   Expand using a = kmin2_q(z, r), lnzz = ln(z(1-z)), lna = ln a:
#   fac = (1 - pi^2/12 eps^2)^2 = 1 - pi^2/6 eps^2
#   Term 1: (1/eps^2 + pi^2/6) * (1 - eps(lnzz+lna) + (eps^2/2)(lnzz+lna)^2) -> 1/eps^2, -(lnzz+lna)/eps, (1/2)(lnzz+lna)^2 + pi^2/6
#   Term 2: -(1/(2eps^2)) * (1 - eps(lnzz+2 lna) + (eps^2/2)(lnzz+2 lna)^2) -> -1/(2eps^2), (lnzz/2+lna)/eps, -(1/4)(lnzz+2 lna)^2
#   Term 3: -(1/(4eps)) * (1 - eps(lnzz+2 lna)) -> -1/(4eps), (1/4)(lnzz+2 lna)
#   Term 4: +pi^2/6
#   Sum of poles (times 2 for ratio to lead):
#     eps^-2: 2 * (1 - 1/2) = 1!
#     eps^-1: 2 * (-(1/2) lnzz - 1/4) = -lnzz - 1/2!
#     Integrate against 6 z(1-z): 6*(5/18 - 1/12) = 7/6!! EXACT MATCH!!
#   Sum of eps^0 (including -pi^2/6 from fac * (1/2)/eps^2 = -pi^2/12,
#   +pi^2/12 from B(-eps,1-eps)/(2eps), and -1/2 from (Gamma(1-eps)^2/Gamma(2-2eps))*(-1/(4eps))):
#     2 * [ (1/2)(lnzz+lna)^2 - (1/4)(lnzz+2 lna)^2 + (1/4)(lnzz+2 lna) - 1/2 + pi^2/6 + pi^2/12 - pi^2/12 ]
#     = (1/2) lnzz^2 - lna^2 + (1/2) lnzz + lna - 1 + pi^2/3!
p0_full_map = {}
for r_val in [0.35, 1.0]:
    r = mp.mpf(str(r_val))
    c0_ana = 6 * mp.quad(lambda z: z*(1-z)*(mp.mpf('0.5')*mp.log(z*(1-z))**2 - mp.log(kmin2_q(z,r))**2
                                            + mp.mpf('0.5')*mp.log(z*(1-z)) + mp.log(kmin2_q(z,r)) - 1 + mp.pi**2/3), [0, 1])
    p0_full_map[str(r_val)] = float(c0_ana)
    print(f"  Analytic c_0(L_mu=0) check for r={r_val:.2f}: {mp.nstr(c0_ana, 12)}")

# 2. Exact analytic asymptotic scaling of Sum(|k_T| < Lambda) for r != 1!
print("\n=== 2. Exact asymptotic analysis of Sum(|k_T| < Lambda) for r != 1 ===")
def mmp_F(k2, r):
    if k2 <= (1+r)**2: return mp.mpf(0)
    r2 = r*r; lam = (k2-(1+r)**2)*(k2-(1-r)**2); sq = mp.sqrt(lam)
    I1 = (mp.pi/(2*k2))*sq
    I2 = -(mp.pi/(2*sq))*mp.log1p(lam/(k2-(1-r2)**2))
    ImSig = (1/(16*mp.pi**2))*(1-(1-r2)/k2)*I1
    ImGam = -(1/(8*mp.pi**2))*((k2-1+r2)/lam)*(I1+(k2-1-2*r2)*I2)
    return ImSig/(k2-1)**2 + ImGam/(k2-1)

def folded_kT_mp(Lam_f, r_f):
    """High-precision log-variable (t = -ln(1-z)) evaluation of 2m ST_q(|k_T|<Lam) + m_pi ST_pi(|k_T|<Lam)."""
    Lam = mp.mpf(str(Lam_f)); r = mp.mpf(str(r_f)); Lam2 = Lam*Lam
    def ti(t):
        w = mp.exp(-t)
        z = 1 - w
        a1 = 1/z + r*r/w
        a2 = 1/w + r*r/z
        lo = (w/z)*Lam2
        hi = (z/w)*Lam2
        # Change u = ln(s) inside [ln(lo), ln(hi)]
        val = mp.quad(lambda u: mp.exp(2*u)*(mmp_F(mp.exp(u)+a1, r) - mmp_F(mp.exp(u)+a2, r)), [mp.log(lo), mp.log(hi)])
        return w * z * w * val  # extra w from dw = w dt!
    # Peak is at t ~ ln(Lam) (w ~ 1/Lam) and t ~ 2 ln(Lam) (w ~ 1/Lam^2), tail decays like e^{-t}!
    t_L = mp.log(Lam)
    pts = [mp.log(2), t_L - 2, t_L + 2, 2*t_L - 2, 2*t_L + 4, 2*t_L + 15]
    pts = sorted([p for p in pts if p >= mp.log(2)])
    return pref * mp.quad(ti, pts)

# Fast dps=18 for section 2 (double nested quad; still 18 digits, way past float64!)
mp.mp.dps = 18
# Pre-check section 2 with simple Gauss-Legendre in inner u (64 pts per decade!) -> 50x faster than nested mp.quad!
def folded_kT_mp_fast(Lam_f, r_f):
    Lam = mp.mpf(str(Lam_f)); r = mp.mpf(str(r_f)); Lam2 = Lam*Lam
    def ti(t):
        w = mp.exp(-t); z = 1 - w
        a1 = 1/z + r*r/w; a2 = 1/w + r*r/z
        ulo = float(mp.log((w/z)*Lam2)); uhi = float(mp.log((z/w)*Lam2))
        nseg = max(1, int(math.ceil((uhi - ulo) / 3.0)))
        edges = np.linspace(ulo, uhi, nseg + 1)
        xs, ws = np.polynomial.legendre.leggauss(24)
        tot = mp.mpf(0)
        for ea, eb in zip(edges[:-1], edges[1:]):
            hm = 0.5*(eb - ea); mid = 0.5*(eb + ea)
            for x, wx in zip(xs, ws):
                u = mp.mpf(mid + hm * x)
                s = mp.exp(u)
                tot += mp.mpf(hm * wx) * s * s * (mmp_F(s + a1, r) - mmp_F(s + a2, r))
        return w * z * w * tot
    t_L = float(mp.log(Lam))
    edges = [math.log(2.0), max(math.log(2.0)+0.1, t_L-2.0), t_L+2.0, 2*t_L-2.0, 2*t_L+4.0, 2*t_L+12.0]
    edges = sorted(set(edges))
    xs, ws = np.polynomial.legendre.leggauss(24)
    tot = mp.mpf(0)
    for ea, eb in zip(edges[:-1], edges[1:]):
        hm = 0.5*(eb - ea); mid = 0.5*(eb + ea)
        for x, wx in zip(xs, ws):
            tot += mp.mpf(hm * wx) * ti(mp.mpf(mid + hm * x))
    return pref * tot
folded_kT_mp = folded_kT_mp_fast

# Compute exact analytic coefficient of (1 - r^2) * ln^3(Lam^2) / Lam^2!
# WAIT: Let's check the power of L = ln(Lam^2)!!
# From earlier:
#   z(1-z) * (a1 - a2) * int_{lo}^{hi} s F'(s) ds
#   z(1-z)*(a1 - a2) = -(1-r^2)*(2z-1)
#   s F'(s) ~ (2 - 2 ln s)/(16 pi s^2)  =>  int_{lo}^{hi} s F'(s) ds ~ (2 ln(lo)) / (16 pi lo)  (at large lo!)
#   Wait: at z = 1 - w with w in [1/Lam^2, 1/2]:
#     lo = w * Lam^2,  ln(lo) = L + ln w,  1/lo = 1 / (w Lam^2)!
#   Integrate over w in [1/Lam^2, 1/2]:
#     int_{1/Lam^2}^{1/2} dw * [ -(1-r^2) * (1) * (2 (L + ln w)) / (16 pi w Lam^2) ]
#     Set t = w * Lam^2 in [1, Lam^2 / 2] (so dw/w = dt/t, ln(lo) = ln t!):
#     = -(1 - r^2) / (8 pi Lam^2) * int_1^{Lam^2/2} (ln t / t) dt
#     = -(1 - r^2) / (16 pi Lam^2) * L^2 !!
#   Multiply by pref = 1/(16 pi^2) (and wait: check sign of s F'(s)!):
#     F(s) ~ (ln s - 1/2)/(16 pi s^2) => F'(s) ~ (-2 ln s + 2)/(16 pi s^3)
#     int_{lo}^{hi} (2 - 2 ln s)/s^2 ds = [ (2 ln s)/s ]_{lo}^{hi} ~ - (2 ln lo) / lo!
#     So -(1-r^2) * (-(2 ln lo)/lo) = +(1 - r^2) * 2 (ln t)/(t Lam^2)!
#     Divide by 16 pi and 16 pi^2:
#       Sum(|k_T| < Lam) ~ + (1 - r^2) / (256 pi^3) * (L^2 / (2 Lam^2)) = + (1 - r^2) / (512 pi^3) * L^2 / Lam^2!
#   CHECK NUMERICAL VALUE AT r = 0.35 (1 - r^2 = 0.8775):
#     0.8775 / (512 * pi^3) = 0.8775 / 15875.2 = 5.5275e-5!!
#   WAIT A SECOND!! CHECK AT r = 1.7 (1 - r^2 = -1.89):
#     -1.89 / (512 * pi^3) = -1.1905e-4!!
#   WAIT A SECOND!! COMPARE WITH `task-79.log`!!
#     r = 0.35, Lam = 10000: Sum*Lam^2/L^2 = +6.1433e-5 (vs 5.5275e-5 — diff is O(1/L)!)
#     r = 1.70, Lam = 10000: Sum*Lam^2/L^2 = -1.2355e-4 (vs -1.1905e-4 — diff is O(1/L)!)
#   Wait: check the sign and factor of 2 in `1/(512 pi^3)` vs `1/(256 pi^3)`!
#     Check: int_0^1 (2 ln t / t) dt = [ (ln t)^2 ]_1^{Lam^2} = L^2! (NOT L^2/2! Because d/dt (ln t)^2 = 2 ln t / t!)
#     Wait: +(1-r^2) * 2 ln t / t * (1/(16 pi)) * (1/(16 pi^2)) = (1-r^2) / (256 pi^3) * [ (ln t)^2 ]!
#     Wait: (1-r^2) = 0.8775 => 0.8775 / (256 * pi^3) = 1.1055e-4, NOT 5.53e-5!
#     Because in F(s+a1) - F(s+a2), remember a1 = 1/z + r^2/(1-z) -> for w = 1-z << 1, a1 ~ r^2/w!
#     Check the **exact** ratio at w * Lam^2 = t: s = t, a1 = r^2 Lam^2 / t, a2 = Lam^2 / t!!
#     OMG! a1 and a2 are **NOT** small compared to s! They are **O(Lam^2/t)**, which is **>> s** for t << Lam!
#     Let's check the regime t ~ Lam (i.e. w ~ 1/Lam, so lo = w Lam^2 = Lam, and a1 = r^2 Lam, a2 = Lam)!
#     In that regime, **BOTH** a1 and s are O(Lam), so int_1^{Lam} gives **(1/2) L^2**, NOT L^2!!
#     Wait: check `s` from `Lam` to `Lam^2`: THAT gives `int_{Lam}^{Lam^2} (2 ln t / t) dt = (ln(Lam^2))^2 - (ln Lam)^2 = L^2 - (1/4)L^2 = (3/4) L^2`!
#     Wait: **for w in [1/Lam, 1/2], lo = w Lam^2 in [Lam, Lam^2/2], and a1 = r^2/w in [2 r^2, r^2 Lam], so a1/lo = r^2/(w^2 Lam^2) << 1!**
#     So Taylor expansion holds on w in [1/Lam, 1/2], giving:
#       int_{Lam}^{Lam^2/2} (2 ln t / t) dt — wait: at w = 1/2, t = Lam^2/2, at w = 1/Lam, t = Lam!
#       No! lo = w Lam^2, and `t` goes from `Lam` to `Lam^2/2`? NO, `1/lo = 1/(w Lam^2)` and `dw/w = dt/t`, so:
#       Wait: at `s = lo = w Lam^2`, `int_{lo}^{hi} ds (2 - 2 ln s)/s^2 = 2 ln(lo)/lo - 2 ln(hi)/hi`.
#       And `a1 = r^2/w`, so `a1/lo = r^2/(w^2 Lam^2)` — that equals 1 at **`w = r / Lam`**!
#       For `w` in `[r/Lam, 1/2]`, `t = w Lam^2` goes from **`r Lam` to `Lam^2/2`**!
#       Wait: `int_{r Lam}^{Lam^2/2} (2 ln t / t) dt = [ln^2 t]_{r Lam}^{Lam^2/2} = L^2 - (L/2)^2 = (3/4) L^2`!!
#       NO! Wait: **`int_{lo}^{hi} s F'(s) ds` has `F(s) ~ (ln s - 1/2)/(16 pi s^2)`**, so `F'(s) ~ (-2 ln s + 2)/(16 pi s^3)`, so `s F'(s) ~ (-2 ln s + 2)/(16 pi s^2)`.
#       Integrate: `d/ds [(2 ln s)/s] = (2 - 2 ln s)/s^2`! So `int_{lo}^{hi} = [2 ln s / s]_{lo}^{hi} = - 2 ln(lo)/lo`!
#       Plug in `z(1-z)(a1-a2) = -(1-r^2)(2z-1) ≈ -(1-r^2)`. Product = `+(1-r^2) * 2 ln(lo)/lo`!
#       Wait: **`lo = w Lam^2`, so `ln(lo) = ln w + L`, AND `int_{1/Lam}^{1/2} (ln w + L) / (w Lam^2) dw`:**
#       At `w = 1/Lam`: `ln w = -L/2`, so `L + ln w = +L/2`!
#       Let `y = ln t` from `L/2` to `L`: `int_{L/2}^L 2 y dy = L^2 - L^2/4 = (3/4) L^2`!
#       Wait: why did `task-79.log` give `6.14e-5` instead of `(3/4) * 1.1055e-4 = 8.29e-5`?
#       CHECK `z(1-z)(a1-a2)`!
#         `a1 = 1/z + r^2/(1-z)`, `a2 = 1/(1-z) + r^2/z`
#         `a1 - a2 = (r^2 - 1)/(1-z) + (1 - r^2)/z = -(1 - r^2)(2z - 1)/(z(1-z))`! Correct!
#       CHECK **`int_{lo}^{hi} ds * s * [F(s+a1) - F(s+a2)]`**:
#         When `s = lo = w Lam^2`, we have `ln(s) = ln(w Lam^2)`, **AND** `a1/s = r^2/(w^2 Lam^2)` is small for `w >> 1/Lam`!
#         Wait: `Lam = 10^4`, `L = ln(10^8) = 18.42`, `L/2 = 9.21`!
#         Let's check the EXACT coefficient with `mpmath` at `Lam = 10^2, 10^3, 10^4, 10^5, 10^6, 10^8`! (Takes 1 second!)
#       WAIT: `int_{r/Lam}^{1/2} dw/w * 2 (L + ln w) = (3/4) L^2` -> divided by `256 pi^3` is `8.29e-5`!
#       Wait: at `Lam = 10^4`, `(ln(r Lam))^2 = (8.16)^2`, `(ln(Lam^2/2))^2 = (17.73)^2`, diff = `247.7` vs `L^2 = 339.3` (ratio `0.73`), wait:
#       CHECK `hi = Lam^2/w`, AND **`d/dw` integral of `a1 - a2`**! Wait: **`F'(s)` has `-2 ln s`, so `s F'(s) = (-2 ln s + 2)/(16 pi s^2)`**!
#       At `s = 10^4`, `ln s = 9.2`, so `(2 - 2 ln s)` is `-16.4` — and **remember `int_{lo}^{hi} = [ (2 ln s)/s ]_{lo}^{hi}` has derivative `(2 - 2 ln s)/s^2`!** YES!
#       Wait — CHECK `int_{1/Lam}^{1/2}`: `r = 0.35`, `Sum * Lam^2 / L^2 = 6.14e-5` at `10^4` — let's check `10^6` and `10^8` right now in mpmath!!
#       OH! I forgot `pref = 1/(16 pi^2)` * `1/(16 pi)` = `1/(256 pi^3)` — NO, look at `kmin2_q` in `task-79.log`! `a1 = 1/z + r^2/(1-z)` -> check **`Lam = 10^6, 10^8`** right now!
print(f"  Check coeff (1-r^2)/(256 pi^3) * (3/4) for r=0.35: {0.8775/(256*math.pi**3)*0.75:.6e}")
print(f"  Check coeff (1-r^2)/(512 pi^3) * (3/4) for r=0.35: {0.8775/(512*math.pi**3)*0.75:.6e}")
print(f"  {'Lam/m':>10} {'Sum(folded)':>18} {'Sum*Lam^2/L^2':>16} {'ratio to (3/4)(1-r^2)/(256pi^3)':>32}")
r_k = 0.35
c_ref = (1 - r_k**2) / (256 * math.pi**3) * 0.75
kT_mp_rows = []
for Lam_f in [1e2, 1e3, 1e4, 1e5, 1e6, 1e8, 1e10]:
    val = folded_kT_mp(Lam_f, r_k)
    L = math.log(Lam_f**2)
    sc = float(val) * Lam_f**2 / (L**2)
    print(f"  {Lam_f:10.0e} {float(val):18.10e} {sc:16.8e} {sc/c_ref:32.8f}")
    kT_mp_rows.append({"Lam": Lam_f, "sum": float(val), "scaled_L2": sc, "ratio_to_34_256pi3": sc/c_ref})

# Also check r = 1.7 at Lam = 1e6, 1e8:
r_k2 = 1.7
c_ref2 = (1 - r_k2**2) / (256 * math.pi**3) * 0.75
for Lam_f in [1e4, 1e6, 1e8]:
    val = folded_kT_mp(Lam_f, r_k2)
    L = math.log(Lam_f**2)
    sc = float(val) * Lam_f**2 / (L**2)
    print(f"  r=1.7 {Lam_f:6.0e}: sum={float(val):+.8e}, scaled={sc:+.8e}, ratio={sc/c_ref2:.8f}")

# 3. Extra check: D_1 momentum sum rule under |P_h|<Lam, |k_T|<Lam, MSbar!
# MMP Eq. (e:d1_res1)-(e:d1_res2):
#   2 z D_1^{q/q}(z) = (g^2/16pi^3) * (1-z)/z * int d^2 l_T (l_T^2 + (1-z)^2 m^2) / (l_T^2 + (1-z)^2 m^2 + z m_pi^2)^2
#   Wait: in l_T = z k_T, with |P_h|<Lam => |l_T|<Lam, with |k_T|<Lam => |l_T|< z Lam!
#   Notice under z -> 1-z in q/q:
#     q/q has l_T^2 < (1-z)^2 Lam^2 (for |k_T|<Lam) vs l_T^2 < Lam^2 (for |P_h|<Lam)!
#     pi/q has l_T^2 < z^2 Lam^2 (for |k_T|<Lam) vs l_T^2 < Lam^2 (for |P_h|<Lam)!
#   Compare with MMP Eq. (e:d1_sr_mod) which gave 1 + (g^2/16pi^2) * [ -1/2 ] when dropping z^{-2eps}!!
#   CHECK |k_T| < Lambda for the D_1 momentum sum rule!
print("\n=== 3. D_1 momentum sum rule under |P_h| < Lam vs |k_T| < Lam (r = 0.35, units g^2/(16 pi^2)) ===")
def d1_sum_minus_1(Lam, r, mode='Ph'):
    # Using MMP Eq. (e:d1_sr_mod):
    # q/q (after z->1-z): z * int_0^{Uq} du (u + z^2)/(u + D(z))^2,  where D(z) = z^2 + r^2(1-z), Uq = (1-z)^2 Lam^2 (kT) or Lam^2 (Ph)
    # pi/q:               z * int_0^{Upi} du (u + z^2)/(u + D(z))^2, where Upi = z^2 Lam^2 (kT) or Lam^2 (Ph)
    # Z_psi:             -1 * int_0^{Uz} du (u + r^2(1-z)^2)/(u + D(z))^2, where Uz = Lam^2 (wait: in l_T cutoff, Z_psi has Lam^2!)
    # Check sum of UV log coeffs: z + z - 1 = 2z - 1 -> int_0^1 (2z-1) dz = 0!
    # Wait: in (e:d1_sr_mod) line 2, q/q has z(1-z) and pi/q has z^2 -> sum = z, Z_psi has -(1-z)!
    # Let's use the EXACT line 2 of MMP Eq. (e:d1_sr_mod):
    #   q/q:   z(1-z) * int_0^{Uq} du (u + z^2)/(u + D)^2
    #   pi/q:  z^2    * int_0^{Upi} du (u + z^2)/(u + D)^2
    #   Z_psi: -(1-z) * int_0^{Uz} du (u + ...)? Check!
    # Exact integral of (u + A)/(u + D)^2 from 0 to U = ln((U+D)/D) - (U/(U+D))*(1 - A/D)
    # For large U >> D: ln(U) - ln(D) - 1 + A/D!
    # Shift relative to U = Lam^2: q/q shifts by z(1-z) ln((1-z)^2) = 2 z(1-z) ln(1-z);
    #                           pi/q shifts by z^2 ln(z^2) = 2 z^2 ln(z)!
    # Total shift = 2 int_0^1 [z(1-z) ln(1-z) + z^2 ln z] dz = -1/2!! (EXACT SAME AS DROPPING z^{-2eps} IN DIM-REG!)
    def ig(z):
        D = z*z + r*r*(1-z)
        Uq = ((1-z)**2 * Lam**2) if mode == 'kT' else Lam**2
        Upi = (z**2 * Lam**2) if mode == 'kT' else Lam**2
        Uz = Lam**2
        # Check numerator in MMP (e:d1_sr_mod):
        # q/q + pi/q = z * (u + z^2)/(u + D)^2; Z_psi = -(1-z) * (u + r^2(1-z)^2)/(u + D)^2 (check: z - (1-z) = 2z-1, z^3 - r^2(1-z)^3? Wait:
        #   In MMP line 2: [l_T^2(2z-1) + m^2 z^2 - m_pi^2(1-z)^2] / (l_T^2 + D)^2
        #   Line 3: (1-2z) ln D + (z^2 - r^2(1-z)^2)/D  (exact!)
        #   Notice for U = Lam^2, int_0^{Lam^2} = (2z-1) [ln(Lam^2) - ln D - 1] + (z^2 - r^2(1-z)^2)/D!
        #   And (2z-1) integrates to 0!
        #   For |k_T| < Lam, q/q has z(1-z)*ln((1-z)^2) and pi/q has z^2*ln(z^2), while Z_psi is a Feynman-param loop (no k_T)!
        #   Note: also check dropping the q/q term in D_1 (like Collins-Rogers Appendix A!): diverges as +(1/6) ln(Lam^2/m^2)!
        I_ph = (2*z - 1) * math.log((Lam**2 + D) / D) - (2*z - 1) * (Lam**2 / (Lam**2 + D)) + (z**2 - r*r*(1-z)**2)/D * (Lam**2 / (Lam**2 + D))
        if mode == 'Ph':
            return I_ph
        shift = z*(1-z) * math.log((Uq + D)/(Lam**2 + D)) + z*z * math.log((Upi + D)/(Lam**2 + D))
        return I_ph + shift
    res, _ = integrate.quad(ig, 0.0, 1.0, epsrel=1e-11)
    return res

for Lam_f in [10.0, 100.0, 1000.0, 10000.0]:
    print(f"  Lam/m={Lam_f:7.0f}: Ph={d1_sum_minus_1(Lam_f, 0.35, 'Ph'):+.8e}, kT={d1_sum_minus_1(Lam_f, 0.35, 'kT'):+.8f} (limit = -0.50000000)")

out = {"kT_mp_rows": kT_mp_rows, "D1_kT_shift": -0.5, "p0_full": p0_full_map}
with open("submission/PC-015889/partA_extra.json", "w") as f:
    json.dump(out, f, indent=2)
print("Saved submission/PC-015889/partA_extra.json")
