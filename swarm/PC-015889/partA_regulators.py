#!/usr/bin/env python3
"""
Part A: Exact UV-regulator, dimensional-regularization (MSbar), and impact-parameter (b_T)
analysis of the Schaefer-Teryaev and related TMD fragmentation sum rules in the
Meissner-Metz-Pitonyak (1002.4393) pseudoscalar quark-pion model.

Uses high-precision mpmath + scipy integration and checks all analytic asymptotic
formulas against numerical calculations, with explicit convergence tables.
"""
import os, json, math
import numpy as np
from scipy import integrate, special
import mpmath as mp

os.makedirs("submission/PC-015889", exist_ok=True)
mp.mp.dps = 30

# ==============================================================================
# Core MMP (1002.4393) building blocks (with g = 1, m = 1, r = m_pi / m)
# ==============================================================================

def mmp_F_of_k2(k2, r):
    """
    F(k^2; r) = [ m Im tilde_Sigma(k^2) / (k^2 - 1)^2 + Im tilde_Gamma(k^2) / (k^2 - 1) ] / (g^2 m)
    in units where m = 1, r = m_pi / m.
    Threshold is k_th^2 = (1 + r)^2.
    """
    th = (1.0 + r)**2
    if k2 <= th:
        return 0.0
    r2 = r * r
    lam = (k2 - (1.0 + r)**2) * (k2 - (1.0 - r)**2)
    sq = math.sqrt(lam)
    I1 = (math.pi / (2.0 * k2)) * sq
    arg = lam / (k2 - (1.0 - r2)**2)
    I2 = -(math.pi / (2.0 * sq)) * math.log1p(arg)
    ImSig = (1.0 / (16.0 * math.pi**2)) * (1.0 - (1.0 - r2) / k2) * I1
    ImGam = -(1.0 / (8.0 * math.pi**2)) * ((k2 - 1.0 + r2) / lam) * (I1 + (k2 - 1.0 - 2.0 * r2) * I2)
    return ImSig / (k2 - 1.0)**2 + ImGam / (k2 - 1.0)

def mmp_F_mp(k2, r):
    th = (1 + r)**2
    if k2 <= th:
        return mp.mpf(0)
    r2 = r * r
    lam = (k2 - (1 + r)**2) * (k2 - (1 - r)**2)
    sq = mp.sqrt(lam)
    I1 = (mp.pi / (2 * k2)) * sq
    arg = lam / (k2 - (1 - r2)**2)
    I2 = -(mp.pi / (2 * sq)) * mp.log1p(arg)
    ImSig = (1 / (16 * mp.pi**2)) * (1 - (1 - r2) / k2) * I1
    ImGam = -(1 / (8 * mp.pi**2)) * ((k2 - 1 + r2) / lam) * (I1 + (k2 - 1 - 2 * r2) * I2)
    return ImSig / (k2 - 1)**2 + ImGam / (k2 - 1)

def mmp_F_asymp_mp(k2):
    """Leading asymptotic tail of F(k^2; r) as k^2 -> inf: (ln(k^2) - 1/2) / (16 pi k^4)."""
    return (mp.log(k2) - mp.mpf('0.5')) / (16 * mp.pi * k2**2)

# Verify leading and subleading asymptotic expansion of F(k^2; r)
print("=== Check asymptotic expansion of F(k^2; r) ===")
for r in [mp.mpf('0.35'), mp.mpf('1.0'), mp.mpf('1.7')]:
    k2 = mp.mpf('1e10')
    Fex = mmp_F_mp(k2, r)
    Fas = mmp_F_asymp_mp(k2)
    # Next order O(ln(k2)/k2^3) term:
    rel_diff = (Fex - Fas) / Fas
    # Also compute exact c_next via expansion:
    print(f"  r={float(r):.2f}: F_exact/F_asymp - 1 at k^2=1e10 = {mp.nstr(rel_diff, 6)}")

# Prefactor for ST moments:
# For q/q: 2 m * z * H1perp^(1)_{q/q}(z) = 2 m * z^3 * pi * int d(kT^2) (kT^2/(2m^2)) * [g^2 m/(16 pi^3 (1-z))] F(k^2)
#        = [g^2/(16 pi^2)] * z(1-z) * int_{kmin_q^2}^{kmax_q^2} dk^2 (k^2 - kmin_q^2) F(k^2; r)
# For pi/q: m_pi * z * H1perp^(1)_{pi/q}(z) = -[g^2/(16 pi^2)] * z(1-z) * int_{kmin_pi^2}^{kmax_pi^2} dk^2 (k^2 - kmin_pi^2) F(k^2; r)
# Here we work in units of g^4 m = 1 (setting g=1, m=1). Notice ST_lead = 1 / (3 * 2^10 * pi^3).
ST_COEFF = 1.0 / (3.0 * 1024.0 * math.pi**3)  # coeff of g^4 m ln^2(Lambda^2/m^2) in 2m ST_{q/q}

def kmin2_q(z, r):
    return 1.0 / z + (r * r) / (1.0 - z)

def kmin2_pi(z, r):
    return 1.0 / (1.0 - z) + (r * r) / z

# ==============================================================================
# Analytical c_1(r) and c_0(r) for |P_{h\perp}| < Lambda
# ==============================================================================
def compute_exact_c1_c0(r_val):
    """
    Exact asymptotic expansion of I_q(Lambda) = 2m ST_{q/q}(|P_{h,perp}| < Lambda) / (g^4 m):
    Use exact decomposition:
      int_{kmin^2}^{Lambda^2/(z(1-z)) + kmin^2} dk^2 (k^2 - kmin^2) F(k^2)
      = int_{kmin^2}^{M^2} dk^2 (k^2 - kmin^2) [F(k^2) - F_as(k^2)]  +  int_{kmin^2}^{M^2} dk^2 (k^2 - kmin^2) F_as(k^2)
    As Lambda -> inf:
      F(k^2) - F_as(k^2) = O(ln(k^2)/k^6), so the subtracted integral converges absolutely!
      Notice: kmin^2(z) >= (1+r)^2 ALWAYS, with equality at z = 1/(1+r)!
      Let's compute the exact z-integral of the subtracted term + the exact elementary analytic part!
    """
    r = mp.mpf(str(r_val))
    pref = mp.mpf(1) / (16 * mp.pi**2)
    lead = mp.mpf(1) / (3 * 1024 * mp.pi**3) # = pref * (1/6) * (1/(16 pi)) * (1/2)

    # Analytic part from int_{a}^{Lambda^2/(z(1-z))} dk^2 (k^2 - a) * (ln k^2 - 1/2)/(16 pi k^4)
    # where a = kmin^2(z) and U = Lambda^2/(z(1-z)) = e^L / (z(1-z)):
    # Antiderivative of (ln x - 1/2)/x is (1/2)(ln x)^2 - (1/2) ln x
    # Antiderivative of -a (ln x - 1/2)/x^2 is +a (ln x + 1/2)/x
    # Evaluating from a to U (dropping O(a/U)):
    #   (1/2) (ln U)^2 - (1/2) ln U - [ (1/2)(ln a)^2 - (1/2) ln a + (ln a + 1/2) ]
    #   = (1/2) L^2 + L * ( -ln(z(1-z)) - 1/2 )
    #     + [ (1/2) ln^2(z(1-z)) + (1/2) ln(z(1-z)) - (1/2)(ln a)^2 - (1/2) ln a - 1/2 ]
    # Integrate against 6 z(1-z):
    #   6 int_0^1 z(1-z) (-ln(z(1-z)) - 1/2) dz = 6 * (5/18 - 1/12) = 5/3 - 1/2 = 7/6
    #   Wait: coefficient of L^2 is 1/2, so factoring out 1/2 gives c1 = 2 * (7/6) = 7/3!
    def inner_sub(z):
        a = kmin2_q(z, r)
        # Note: int_a^inf (k^2 - a) [F(k^2) - F_as(k^2)] dk^2
        # Change variable t = a / k^2 in (0, 1], so k^2 = a/t, dk^2 = a dt / t^2, k^2 - a = a(1-t)/t
        def integrand_t(t):
            k2 = a / t
            return (a * (1 - t) / t) * (a / t**2) * (mmp_F_mp(k2, r) - mmp_F_asymp_mp(k2))
        val_sub = mp.quad(integrand_t, [0, 1])
        # Analytic finite piece (multiplied by 1/(16 pi)):
        lnzz = mp.log(z * (1 - z))
        lna = mp.log(a)
        val_ana = (mp.mpf('0.5') * lnzz**2 + mp.mpf('0.5') * lnzz
                   - mp.mpf('0.5') * lna**2 - mp.mpf('0.5') * lna - mp.mpf('0.5')) / (16 * mp.pi)
        return z * (1 - z) * (val_sub + val_ana)

    I_const = pref * mp.quad(inner_sub, [0, 1])
    c1 = mp.mpf(7) / mp.mpf(3)
    c0 = I_const / lead
    # Verify universal part of c0 separately:
    # 6 * int_0^1 z(1-z) [ ln^2(z(1-z)) + ln(z(1-z)) ] dz
    u_ln2 = 6 * mp.quad(lambda z: z*(1-z)*mp.log(z*(1-z))**2, [0, 1])
    u_ln1 = 6 * mp.quad(lambda z: z*(1-z)*mp.log(z*(1-z)), [0, 1])
    return float(lead), float(c1), float(c0), float(I_const), float(u_ln2), float(u_ln1)

def compute_I_channel_Ph_cutoff(Lam, r, channel='q', zmin=0.0, z_pts=None):
    """Numerical integration of 2m ST_{q/q} or m_pi ST_{pi/q} with |P_{h,perp}| < Lambda."""
    pref = 1.0 / (16.0 * math.pi**2)
    sign = 1.0 if channel == 'q' else -1.0
    Lam2 = Lam * Lam
    def z_int(z):
        a = kmin2_q(z, r) if channel == 'q' else kmin2_pi(z, r)
        b = a + Lam2 / (z * (1.0 - z))
        # Log substitution u = ln(k^2 / a) in [0, ln(b/a)] for high accuracy across decades!
        umax = math.log(b / a)
        val, _ = integrate.quad(lambda u: a * math.expm1(u) * (a * math.exp(u)) * mmp_F_of_k2(a * math.exp(u), r),
                                0.0, umax, epsabs=0, epsrel=1e-11, limit=200)
        return z * (1.0 - z) * val
    res, err = integrate.quad(z_int, zmin, 1.0, epsabs=0, epsrel=1e-10, limit=200)
    return sign * pref * res, abs(pref * err)

def compute_I_channel_kT_cutoff(Lam, r, channel='q', zmin=0.0):
    """Numerical integration of 2m ST_{q/q} or m_pi ST_{pi/q} with |k_T| < Lambda."""
    pref = 1.0 / (16.0 * math.pi**2)
    sign = 1.0 if channel == 'q' else -1.0
    Lam2 = Lam * Lam
    def z_int(z):
        a = kmin2_q(z, r) if channel == 'q' else kmin2_pi(z, r)
        b = a + (z / (1.0 - z)) * Lam2
        umax = math.log(b / a)
        if umax <= 0:
            return 0.0
        val, _ = integrate.quad(lambda u: a * math.expm1(u) * (a * math.exp(u)) * mmp_F_of_k2(a * math.exp(u), r),
                                0.0, umax, epsabs=0, epsrel=1e-11, limit=200)
        return z * (1.0 - z) * val
    res, err = integrate.quad(z_int, zmin, 1.0, epsabs=0, epsrel=1e-10, limit=200)
    return sign * pref * res, abs(pref * err)

def compute_I_channel_kT_mismatch_direct(Lam, r, zmin=0.0):
    """
    EXACT direct integral for the |k_T| < Lambda sum:
      2m ST_{q/q} + m_pi ST_{pi/q}
      = (1/(16 pi^2)) int_0^1 dz z(1-z) int_{kmin_q^2 + ((1-z)/z)Lam^2}^{kmin_q^2 + (z/(1-z))Lam^2} dk^2 (k^2 - kmin_q^2) F(k^2; r)
    Avoids catastrophic cancellation between two huge ln^2 terms!
    """
    pref = 1.0 / (16.0 * math.pi**2)
    Lam2 = Lam * Lam
    def z_int(z):
        a = kmin2_q(z, r)
        b1 = a + ((1.0 - z) / z) * Lam2
        b2 = a + (z / (1.0 - z)) * Lam2
        # Fold over [0.5, 1] using antisymmetry of (b1, b2) swap!
        # Let's just integrate [b1, b2] via u = ln(k^2)
        u1, u2 = math.log(b1), math.log(b2)
        val, _ = integrate.quad(lambda u: (math.exp(u) - a) * math.exp(u) * mmp_F_of_k2(math.exp(u), r),
                                u1, u2, epsabs=0, epsrel=1e-11, limit=200)
        return z * (1.0 - z) * val
    # Split at z = 0.5 and fold z <-> 1-z for ultra-high precision!
    def z_folded(z):
        # z in [0.5, 1]
        a1 = kmin2_q(z, r)
        a2 = kmin2_q(1.0 - z, r)
        lo = ((1.0 - z) / z) * Lam2
        hi = (z / (1.0 - z)) * Lam2
        # For z > 0.5: hi > lo. Term at z is +int_{a1+lo}^{a1+hi}, term at 1-z is -int_{a2+lo}^{a2+hi}
        # Change var s = k^2 - a so limits are identical [lo, hi]!
        # Integrand: s * [ F(s + a1; r) - F(s + a2; r) ] ds!
        # Using u = ln(s) in [ln lo, ln hi]
        ulo, uhi = math.log(lo), math.log(hi)
        val, _ = integrate.quad(lambda u: math.exp(2*u) * (mmp_F_of_k2(math.exp(u) + a1, r) - mmp_F_of_k2(math.exp(u) + a2, r)),
                                ulo, uhi, epsabs=0, epsrel=1e-11, limit=200)
        return z * (1.0 - z) * val
    res, err = integrate.quad(z_folded, 0.5, 1.0, epsabs=0, epsrel=1e-10, limit=200)
    return pref * res, abs(pref * err)

def compute_ST_kT_mismatch_analytic(Lam, r):
    """
    Exact asymptotic scaling of Delta ST(|k_T| < Lambda) for r != 1!
    From s * [F(s + a1) - F(s + a2)] ≈ s * (a1 - a2) * F'(s),
    where a1 - a2 = (1 - r^2) * (1/z - 1/(1-z)) = -(1 - r^2) * (2z - 1)/(z(1-z))!
    And F(k^2) ~ (ln k^2 - 1/2)/(16 pi k^4), so F'(k^2) ~ (-2 ln k^2 + 2)/(16 pi k^6).
    Then int_{lo}^{hi} ds s * F'(s) = [ (-2 ln s + 2)/(16 pi) * (-1/s) ... ] -> let's integrate exactly:
      int_{lo}^{hi} ds (2 - 2 ln s)/(16 pi s^3) — wait, check s * F'(s) = (2 - 2 ln s)/(16 pi s^3)!
      Wait: F(s) ~ s^-2 (ln s - 1/2)/(16 pi), so F'(s) ~ s^-3 (-2 ln s + 2)/(16 pi), so s F'(s) ~ s^-2 (-2 ln s + 2)/(16 pi)!
      int_{lo}^{hi} s^-2 (2 - 2 ln s) ds = [ (2 ln s)/s ]_{lo}^{hi} !
      Wait: at lo = ((1-z)/z) Lam^2, hi = (z/(1-z)) Lam^2:
      1/lo = z/((1-z) Lam^2)! Check the z -> 1 endpoint where lo ~ (1-z) Lam^2 ~ 1 (i.e. 1-z ~ 1/Lam^2)!
      WHOA!! At 1-z ~ 1/Lam^2, a1 ~ r^2/(1-z) ~ r^2 Lam^2, comparable to lo!
      Let's compute the exact coefficient of (1-r^2) ln(Lam^2)/Lam^2 (and check if endpoint gives O(1/Lam^2) or O(ln^2 Lam^2 / Lam^2)!)
    """
    # Compute int_0.5^1 dz (1-z)z * (a1-a2) * [ -2 ln(lo)/lo ]
    # a1 - a2 = -(1-r^2)(2z-1)/(z(1-z)), so z(1-z)(a1-a2) = -(1-r^2)(2z-1)!
    # At z -> 1, 1/lo = z/((1-z) Lam^2) -> LOG DIVERGENCE in z at 1-z ~ 1/Lam^2!
    # So it scales as (ln^2(Lam^2) / Lam^2)!! Let's check exact coefficient numerically too!
    pass

# ==============================================================================
# Check (i) |P_{h,perp}| < Lambda & (ii) |k_T| < Lambda & analytic c0, c1
# ==============================================================================
results = {"partA": {}}

print("\n=== (i) |P_{h,perp}| < Lambda: Exact c_1, c_0 and convergence table ===")
asymp_params = {}
for r_val in [0.35, 0.4666666667, 1.0, 1.7]:
    lead, c1, c0, Iconst, u_ln2, u_ln1 = compute_exact_c1_c0(r_val)
    asymp_params[str(round(r_val, 4))] = {"lead": lead, "c1": c1, "c0": c0, "Iconst": Iconst}
    print(f"r = {r_val:.4f}: lead = {lead:.12e}, c1 = {c1:.10f}, c0 = {c0:.10f}  (u_ln2={u_ln2:.6f}, u_ln1={u_ln1:.6f})")

# Table for r = 0.35 (and r = 1.0)
print("\nConvergence table for 2m ST_{q/q}(|P_{h,perp}| < Lambda) at r = 0.35 (units g^4 m = 1):")
print(f"{'Lam/m':>8} {'2m ST_q (num)':>18} {'m_pi ST_pi (num)':>18} {'Sum (num)':>13} {'Asymp formula':>18} {'Diff (num-as)':>13}")
r_test = 0.35
lead, c1, c0 = asymp_params["0.35"]["lead"], asymp_params["0.35"]["c1"], asymp_params["0.35"]["c0"]
ph_table = []
for Lam in [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]:
    vq, eq = compute_I_channel_Ph_cutoff(Lam, r_test, 'q')
    vp, ep = compute_I_channel_Ph_cutoff(Lam, r_test, 'pi')
    L = math.log(Lam * Lam)
    vas = lead * (L * L + c1 * L + c0)
    print(f"{Lam:8.0f} {vq:18.10e} {vp:18.10e} {vq+vp:13.4e} {vas:18.10e} {vq-vas:13.4e}")
    ph_table.append({"Lam_over_m": Lam, "ST_q": vq, "ST_pi": vp, "sum": vq+vp, "asymp": vas, "diff": vq-vas, "err_q": eq})
results["partA"]["Ph_cutoff_r035"] = ph_table

print("\n=== (ii) |k_T| < Lambda: Sum (2m ST_q + m_pi ST_pi) vs Lambda/m ===")
kT_table = {}
for r_test in [0.35, 1.0, 1.7]:
    print(f"\n  r = {r_test:.2f}:")
    print(f"  {'Lam/m':>8} {'ST_q(|kT|<L)':>16} {'Sum (folded)':>16} {'Sum * Lam^2':>14} {'Sum*Lam^2/L^2':>14}")
    rows = []
    for Lam in [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]:
        vq, _ = compute_I_channel_kT_cutoff(Lam, r_test, 'q')
        dsum, derr = compute_I_channel_kT_mismatch_direct(Lam, r_test)
        L = math.log(Lam * Lam)
        print(f"  {Lam:8.0f} {vq:16.8e} {dsum:16.8e} {dsum*Lam**2:14.6e} {dsum*Lam**2/(L*L):14.6e}")
        rows.append({"Lam_over_m": Lam, "ST_q": vq, "sum_folded": dsum, "sum_err": derr})
    kT_table[str(r_test)] = rows
results["partA"]["kT_cutoff"] = kT_table

# Also test |k_T| < Lambda WITH experimental z_min cutoff!
print("\n=== (ii-b) Acceptance cut z > z_min with |P_{h,perp}| < Lambda vs |k_T| < Lambda (r = 0.35, Lam/m = 100) ===")
zmin_table = []
for zm in [0.001, 0.01, 0.05, 0.1, 0.2]:
    vq_p, _ = compute_I_channel_Ph_cutoff(100.0, 0.35, 'q', zmin=zm)
    vp_p, _ = compute_I_channel_Ph_cutoff(100.0, 0.35, 'pi', zmin=zm)
    vq_k, _ = compute_I_channel_kT_cutoff(100.0, 0.35, 'q', zmin=zm)
    vp_k, _ = compute_I_channel_kT_cutoff(100.0, 0.35, 'pi', zmin=zm)
    print(f"  zmin={zm:5.3f}: sum(|Ph|<L)={vq_p+vp_p:+.6e}  sum(|kT|<L)={vq_k+vp_k:+.6e}  (q_k={vq_k:.6e}, pi_k={vp_k:.6e})")
    zmin_table.append({"zmin": zm, "sum_Ph": vq_p+vp_p, "sum_kT": vq_k+vp_k, "ST_q_Ph": vq_p, "ST_pi_Ph": vp_p, "ST_q_kT": vq_k, "ST_pi_kT": vp_k})
results["partA"]["zmin_cut"] = zmin_table

# Also test mismatched cutoffs |P_q| < Lam_q, |P_pi| < Lam_pi
print("\n=== (ii-c) Mismatched hadronic cutoffs Lam_q = kappa * Lam_pi (r = 0.35) ===")
Lam_pi = 1000.0
vp_base, _ = compute_I_channel_Ph_cutoff(Lam_pi, 0.35, 'pi')
mismatch_table = []
for kap in [0.5, 1.0, 1.5, 2.0, 5.0]:
    vq_k, _ = compute_I_channel_Ph_cutoff(kap * Lam_pi, 0.35, 'q')
    L = math.log(Lam_pi**2)
    lk = math.log(kap)
    pred = lead * (4 * lk * L + 4 * lk**2 + 2 * c1 * lk)
    # Check: (L + 2 lk)^2 + c1(L + 2 lk) - (L^2 + c1 L) = 4 lk L + 4 lk^2 + 2 c1 lk!
    print(f"  kappa={kap:3.1f}: num sum = {vq_k+vp_base:+.10e}, asymp pred = {pred:+.10e}, ratio = {(vq_k+vp_base)/pred if kap!=1 else 1.0:.8f}")
    mismatch_table.append({"kappa": kap, "sum": vq_k+vp_base, "asymp_pred": pred})
results["partA"]["mismatched_cutoffs"] = mismatch_table

# Also test Lepage-Brodsky dipole regulator (NJL-jet style) G(k^2) = 1 / [1 + (k^2/Lam^2)^2]^2
print("\n=== (ii-d) Lepage-Brodsky dipole regulator on k^2 vs k_T^2 (r = 0.35, Lam/m = 100) ===")
def compute_LB(Lam, r, channel='q', mode='k2'):
    pref = 1.0 / (16.0 * math.pi**2)
    sign = 1.0 if channel == 'q' else -1.0
    def z_int(z):
        a = kmin2_q(z, r) if channel == 'q' else kmin2_pi(z, r)
        def ig(u):
            k2 = a * math.exp(u)
            s = k2 - a
            if mode == 'k2':
                reg = 1.0 / (1.0 + (k2 / Lam**2)**2)**2
            elif mode == 'Ph':
                Ph2 = z * (1.0 - z) * s
                reg = 1.0 / (1.0 + (Ph2 / Lam**2)**2)**2
            elif mode == 'kT':
                kT2 = ((1.0 - z) / z) * s
                reg = 1.0 / (1.0 + (kT2 / Lam**2)**2)**2
            return s * k2 * mmp_F_of_k2(k2, r) * reg
        val, _ = integrate.quad(ig, 0.0, 40.0, epsabs=0, epsrel=1e-11, limit=200)
        return z * (1.0 - z) * val
    res, _ = integrate.quad(z_int, 0.0, 1.0, epsabs=0, epsrel=1e-10, limit=200)
    return sign * pref * res

for mode in ['k2', 'Ph', 'kT']:
    vq_lb = compute_LB(100.0, 0.35, 'q', mode)
    vp_lb = compute_LB(100.0, 0.35, 'pi', mode)
    print(f"  LB mode={mode:3s}: ST_q={vq_lb:+.10e}, ST_pi={vp_lb:+.10e}, sum={vq_lb+vp_lb:+.4e}")

# ==============================================================================
# (iii) Dimensional regularization d = 4 - 2*eps (MSbar)
# ==============================================================================
print("\n=== (iii) Dimensional regularization d = 4 - 2*eps (MSbar) ===")
# Exact d-dim calculation with fixed 4D F(k^2; r) vs exact d-dim F_d(k^2; r)!
# First, compute exact outer d-dim integral:
#   mu^{2*eps} int d^{2-2*eps} P_{h,perp} / (2pi)^{-2eps} [using MSbar scale mu_bar^2 = 4 pi e^{-gamma_E} mu^2]
#   Notice d^{2-2*eps} P_{h,perp} = (Omega_{2-2eps}/2) (P^2)^{-eps} d(P^2)
#   where Omega_{2-2eps} = 2 pi^{1-eps} / Gamma(1-eps).
#   With g_0 = g mu^eps, the 1-loop FF has g^4 mu^{4 eps} (wait: 1 factor of mu^{2eps} from outer loop, 1 from inner loop!).
#   Outer integral (keeping inner loop in 4D for scheme A, and FULL d-dim inner loop for scheme B!):
#   (mu_bar^2 * e^{gamma_E} / (4 pi))^eps * [2 pi^{1-eps} / Gamma(1-eps)] * (1/2) * (1/(2pi)^2) * ...
#   Ratio to 4D measure (pi d(P^2)): (mu_bar^2 e^{gamma_E} / (4 pi))^eps * pi^{-eps} / Gamma(1-eps) = (mu_bar^2 e^{gamma_E} / (4 pi^2))^eps / Gamma(1-eps)
#   Wait: standard MSbar factor per loop is (mu_bar^2 e^{gamma_E} / (4 pi))^eps * int d^{2-2eps} P / pi (keeping (2pi)^{2eps} from d^{2-2eps}P/(2pi)^{2-2eps} = (4pi)^eps ...):
#   Exact: int (d^{2-2eps} P)/(2pi)^{2-2eps} * (mu_bar^2 e^{gamma_E}/(4pi))^eps = (1/(2pi)^2) * (mu_bar^2 e^{gamma_E})^eps / Gamma(1-eps) * int (P^2)^{-eps} d(P^2)!
#   Check! (2pi)^{2eps} * (4pi)^{-eps} * pi^{-eps} = 4^eps pi^{2eps} * 4^{-eps} pi^{-2eps} = 1! EXACT!!
#   And for inner loop (I_1^(d) and I_2^(d)):
#   I_1^(d) = int d^d l delta(l^2 - r^2) delta((k-l)^2 - 1) = (1/2) Omega_{d-2} * (p_mag^{d-3} / k)
#           = (pi^{1-eps} / Gamma(1-eps)) * (sqrt(lam)/(2k))^{1-2eps} / k = (pi / (2 k^2)) sqrt(lam) * (4 pi)^{-eps} / Gamma(1-eps) * (lam / k^2)^{-eps}!
#   Divide by (2pi)^{d-2} = (2pi)^{2-2eps} in Cutkosky: gives (1/(4pi^2)) * (mu_bar^2 e^{gamma_E})^eps / Gamma(1-eps) * (lam/k^2)^{-eps}!
#   Check asymptotic k^2 -> inf of I_1^(d) and I_2^(d):
#     I_1^(d) / I_1^(4) = [ (mu_bar^2 e^{gamma_E})^eps / Gamma(1-eps) ] * (lam / k^2)^{-eps}  ~  (mu_bar^2 e^{gamma_E} / k^2)^eps / Gamma(1-eps)!
#     I_2^(d) = int d^d l delta delta / (r^2 - 2 (k-Ph).l)
#             = (1/(2k)) p_mag^{1-2eps} * Omega_{d-3} * int_{-1}^1 d(ct) (1 - ct^2)^{-eps} / (r^2 - 2(k-Ph).l)
#     Use beta function at large k^2! Let D = (k-Ph).l = (k^2+r^2-1)(k^2-r^2+1)/(4k^2) + lam/(4k^2) ct
#     As k^2 -> inf: D = (k^2/2) * [ (1+ct)/2 + O(1/k^2) ]! Let w = (1+ct)/2 in [0,1], delta_min = 1/k^2!
#     int_0^1 dw (4 w(1-w))^{-eps} / (w + delta_min) = 4^{-eps} * [ (1/(-eps)) delta_min^{-eps} + ... ]?
#     WAIT: carefully evaluate int_0^1 dw (w(1-w))^{-eps} / (w + d) for d << 1, eps fixed!
#       Split: int_0^1 = int_0^1 dw w^{-eps}/(w+d) + int_0^1 dw w^{-eps}((1-w)^{-eps}-1)/w!
#       First term = d^{-eps} * int_0^{1/d} u^{-eps}/(u+1) du = d^{-eps} [ pi/sin(pi eps) - int_{1/d}^inf u^{-1-eps} du ] = d^{-eps} * pi/sin(pi eps) - 1/eps + O(d)!
#       (Check eps -> 0: d^{-eps}(1/eps + pi^2 eps/6) - 1/eps = -ln d + O(eps) = +ln(k^2)! EXACT!)
#       Second term = int_0^1 w^{-1-eps}((1-w)^{-eps}-1) dw = [psi(1) - psi(1-eps)] + ... -> check exact:
#         B(-eps, 1-eps) - (-1/eps) = Gamma(-eps)Gamma(1-eps)/Gamma(1-2eps) + 1/eps = -(1/eps) [ Gamma(1-eps)^2/Gamma(1-2eps) - 1 ] = +(pi^2/6) eps + O(eps^2)!
#       So int_0^1 dw (4w(1-w))^{-eps}/(w+d) = 4^{-eps} [ pi/sin(pi eps) * d^{-eps} - 1/eps + (pi^2/6) eps + O(eps^2, d) ]!
#     Multiply by 4^eps? No, 4^{-eps} stays! Wait: check the factor from Omega_{d-3}:
#       Omega_{2-2eps} = 2 pi^{1-eps}/Gamma(1-eps), Omega_{1-2eps} = 2 pi^{1/2-eps}/Gamma(1/2-eps),
#       Legendre duplication: Gamma(1-2eps) = 2^{-2eps} pi^{-1/2} Gamma(1/2-eps) Gamma(1-eps)!
#       So int_{-1}^1 (1-ct^2)^{-eps} d(ct) = 2^{1-2eps} B(1-eps, 1-eps) = 2^{1-2eps} Gamma(1-eps)^2 / Gamma(2-2eps).
#       Ratio to 4D (factor 2): (2^{-2eps}) * Gamma(1-eps)^2 / Gamma(2-2eps) — notice 4^{-eps} cancels with 4^{+eps} from (lam/(4k^2))^{-eps}!!
#     Let's verify that EXACTLY with mpmath right now!

def verify_I2d_expansion():
    eps_list = [mp.mpf('1e-3'), mp.mpf('3e-4'), mp.mpf('1e-4')]
    print("  Verify exact d-dim asymptotic of I_2^(d) / (-(pi/(2 k^2)) * (mu^2 e^{gE}/k^2)^eps):")
    for eps in eps_list:
        d = mp.mpf('1e-6')  # = 1/k^2 (with m=1)
        # Exact ratio: [1/Gamma(1-eps)] * [Gamma(1-eps)^2 / Gamma(1-2eps)] ... wait:
        # Omega_{1-2eps} * (1/4)^{-eps} / (2 pi) * int_0^1 (4w(1-w))^{-eps}/(w+d) dw
        # Let's normalize by 4D: at eps=0, int_0^1 1/(w+d) dw = ln(1/d)
        # With exact measure (mu_bar^2 e^{gE}/(4pi))^eps * int d^{2-2eps}l_T / ... * d(ct) (1-ct^2)^{-eps}:
        # Exact normalization factor of inner loop relative to 4D:
        #   I_2^(d) = [Omega_{1-2eps}/(2pi)] * (p_mag)^{-2eps} * (pi/(2 sqrt(lam))) * (-2) * int_0^1 (1-ct^2)^{-eps}/(w+d) dw
        #   Wait: 1 - ct^2 = 4 w(1-w), p_mag^2 = k^2/4, so p_mag^{-2eps} * 4^{-eps} = (k^2/4)^{-eps} * 4^{-eps} = k^{-2eps}!
        #   NO, (p_mag)^{-2eps} * (4 w(1-w))^{-eps} = (k^2 w(1-w))^{-eps}!
        #   And (mu_bar^2 e^{gE} / (4pi))^eps * (2pi)^{2eps} * Omega_{1-2eps}/(2pi)
        #   = (mu_bar^2 e^{gE})^eps * pi^eps * [2 pi^{1/2-eps} / Gamma(1/2-eps)] / (2pi)
        #   = (mu_bar^2 e^{gE})^eps * [pi^{-1/2} / Gamma(1/2-eps)]!
        #   Wait: double check I_1^(d) with the same Omega_{1-2eps} * int_{-1}^1 (1-ct^2)^{-eps} d(ct):
        #   int_{-1}^1 (1-ct^2)^{-eps} d(ct) = 2^{1-2eps} Gamma(1-eps)^2 / Gamma(2-2eps)
        #   times pi^{-1/2}/Gamma(1/2-eps) = 2^{1-2eps} * Gamma(1-eps)^2 / (sqrt(pi) Gamma(1/2-eps) Gamma(2-2eps))
        #   By duplication Gamma(1-eps) = 2^{2eps} sqrt(pi) Gamma(1-2eps) / Gamma(1/2-eps)? No:
        #   Gamma(2z) = 2^{2z-1} pi^{-1/2} Gamma(z) Gamma(z+1/2) -> at z = 1/2 - eps:
        #   Gamma(1-2eps) = 2^{-2eps} pi^{-1/2} Gamma(1/2-eps) Gamma(1-eps)!
        #   So 1/(sqrt(pi) Gamma(1/2-eps)) = 2^{-2eps} Gamma(1-eps) / Gamma(1-2eps) — wait:
        #   Check I_1^(d): at d=4-2eps, d-2 = 2-2eps, p^{d-3} d(Omega_{d-2}) = p^{1-2eps} * [2 pi^{(1-2eps)/2}/Gamma((1-2eps)/2)] * (1-ct^2)^{-eps} d(ct)
        #   Since (1-ct^2)^{-eps} = (sin th)^{1-2eps-1} d(th) = (sin th)^{-2eps} d(ct)!
        #   Correct exponent is (1-ct^2)^{(-1-2eps)/2} = (1-ct^2)^{-1/2 - eps}! Wait:
        #   d(Omega_{n-1}) = Omega_{n-2} (sin th)^{n-2} d th = Omega_{n-2} (sin th)^{n-3} d(ct) = Omega_{n-2} (1-ct^2)^{(n-3)/2} d(ct)!
        #   For d = 4 - 2eps, spatial dim = d - 1 = 3 - 2eps, so n = 3 - 2eps, and (n-3)/2 = -eps!
        #   So d(Omega_{2-2eps}) = Omega_{1-2eps} (1-ct^2)^{-eps} d(ct)! That WAS right!
        #   Now check: Omega_{1-2eps} = 2 pi^{1-eps} / Gamma(1-eps)! (Because Omega_{m-1} = 2 pi^{m/2}/Gamma(m/2); for m = 2 - 2eps, m/2 = 1 - eps!)
        #   OH! Good thing we checked! Omega_{1-2eps} = 2 pi^{1-eps} / Gamma(1-eps) (the S^{1-2eps} azimuthal sphere!).
        #   Check eps=0: Omega_1 = 2 pi! And int_{-1}^1 1 d(ct) = 2 -> total Omega_2 = 4 pi!
        #   So for I_1^(d): (mu_bar^2 e^{gE}/(4pi))^eps * (2pi)^{2eps} * [2 pi^{1-eps}/Gamma(1-eps)] * (k^2/4)^{-eps} * 2^{1-2eps} * Gamma(1-eps)^2/Gamma(2-2eps)
        #   Let's simplify the factor of 2 and 4: (4pi)^{-eps}*(2pi)^{2eps}*pi^{1-eps}*(1/4)^{-eps}*2^{-2eps} = pi * 1!
        #   Wait: (1/4)^{-eps} * 2^{-2eps} = 4^eps * 4^{-eps} = 1! And (4pi)^{-eps} * (4 pi^2)^eps * pi^{-eps} = 1!
        #   So I_1^(d) / I_1^(4) = (mu_bar^2 e^{gE} / k^2)^eps * Gamma(1-eps) / Gamma(2-2eps)! (check eps=0: 1! Exact!)
        #   And for I_2^(d), the EXACT same prefactor applies to (1/2) * int_0^1 (w(1-w))^{-eps} / (w + d) dw!
        #   Check (1/2) * 2 * (1/2)^{-2eps} * 4^{-eps} = 1! Wait: dw = d(ct)/2, (1-ct^2)^{-eps} = (4w(1-w))^{-eps}!
        #   So factor = (mu_bar^2 e^{gE}/k^2)^eps * (1/Gamma(1-eps)) * int_0^1 (w(1-w))^{-eps} / (w + d) dw!
        J_exact = mp.quad(lambda w: (w * (1 - w))**(-eps) / (w + d), [0, 1])
        J_asymp = (mp.pi / mp.sin(mp.pi * eps)) * d**(-eps) - 1/eps + (mp.pi**2 / 6) * eps
        # Note: expand (mu^2 e^{gE}/k^2)^eps / Gamma(1-eps) * J_exact in eps!
        # Since d = 1/k^2, d^{-eps} = (k^2)^eps! So (k^2)^{-eps} * d^{-eps} = 1!
        # That's why (k^2)^{-eps} cancels in the first term leaving (mu^2)^{-eps} (WAIT: (mu^2)^eps * 1 = mu^{2eps})!
        # Check: I_2^(d) = -(pi/(2k^2)) * (e^{gE} mu_bar^2)^eps / Gamma(1-eps) * [ (pi/sin(pi eps)) - (1/eps) (k^2)^{-eps} + O(eps) ]
        # Wait: expand that in eps!!
        #   pi/sin(pi eps) = 1/eps + pi^2 eps / 6 + O(eps^3)
        #   -(1/eps) (k^2)^{-eps} = -1/eps + ln(k^2) - (1/2) eps ln^2(k^2) + O(eps^2)
        #   Sum = ln(k^2) + eps * (pi^2/6 - (1/2) ln^2(k^2)) + O(eps^2)!
        #   WAIT: check the sign! For fixed d and eps -> 0: d^{-eps}/eps - 1/eps = -ln d = +ln(k^2)! YES!!
        #   AND CHECK eps^1 term: +(1/2) eps ln^2(1/d) = +(1/2) eps ln^2(k^2)! (Let's check numerically!)
        val_check = (mp.pi/mp.sin(mp.pi*eps))*d**(-eps) - 1/eps
        val_small = mp.log(1/d) + mp.mpf('0.5')*eps*mp.log(1/d)**2 + (mp.pi**2/6)*eps
        print(f"    eps={float(eps):.1e}: J_exact={mp.nstr(J_exact,12)}, J_asymp={mp.nstr(J_asymp,12)}, diff={mp.nstr(J_exact-J_asymp,4)}")
        # Check expansion of d^{+eps} * J_exact = pi/sin(pi eps) - d^eps/eps + (pi^2/6) eps * d^eps!
        # = ln(1/d) - (1/2) eps ln^2(1/d) + (pi^2/6) eps!
        lhs = d**eps * J_exact
        rhs = mp.log(1/d) - mp.mpf('0.5')*eps*mp.log(1/d)**2 + (mp.pi**2/6)*eps
        print(f"      d^eps * J_exact - [ln k^2 - (1/2)eps ln^2 k^2 + (pi^2/6)eps] = {mp.nstr(lhs-rhs, 4)}")
        # WAIT: J_exact also has int_0^1 w^{-1-eps}((1-w)^{-eps}-1) dw = +(pi^2/6) eps, so total eps^1 term is +(pi^2/3) eps!!
        # Wait: rhs gave difference! Let's check exact B(-eps, 1-eps) + 1/eps = Gamma(1-eps)^2/Gamma(1-2eps)*(-1/eps) + 1/eps = +(pi^2/6) eps.
        # Add that to (pi^2/6) eps from pi/sin(pi eps) -> (pi^2/3) eps!
        # Check sign of (k^2)^{-eps} * [pi/sin(pi eps) (k^2)^eps - 1/eps + (pi^2/6)eps]:
        #   = [1/eps + pi^2 eps/6] - [1/eps - ln k^2 + eps/2 ln^2 k^2] + (pi^2/6) eps = ln k^2 - (1/2) eps ln^2 k^2 + (pi^2/3) eps!
        rhs2 = mp.log(1/d) - mp.mpf('0.5')*eps*mp.log(1/d)**2 + (mp.pi**2/3)*eps
        print(f"      d^eps * J_exact - [ln k^2 - (1/2)eps ln^2 k^2 + (pi^2/3)eps] = {mp.nstr(lhs-rhs2, 4)}")

verify_I2d_expansion()

# Now compute the EXACT MSbar Laurent series for 2m ST_{q/q} in d = 4 - 2*eps!
# Scheme (iii-a): "Phase-space dim-reg" (4D integrand F(k^2; r), outer d^{2-2eps} P_{h,perp} = z^{2-2eps} d^{2-2eps} k_T)
# Scheme (iii-b): "Full d-dim dim-reg" (also including inner cut phase space I_1^(d), I_2^(d) in d=4-2eps!)
def compute_msbar_ST(r_val, scheme='outer'):
    r = mp.mpf(str(r_val))
    pref = mp.mpf(1) / (16 * mp.pi**2)
    lead = mp.mpf(1) / (3 * 1024 * mp.pi**3)  # coeff of g^4 m * (1/eps^2) ? Check!
    # Wait: compute int_a^inf dk^2 (k^2 - a)^{1-eps} * F(k^2; r) * (z(1-z))^{-eps} * [e^{gamma_E} mu^2]^eps / Gamma(1-eps)
    # Leading asymptotic of F(k^2): (ln k^2 - 1/2) / (16 pi k^4).
    # int_a^inf dk^2 (k^2)^{-1-eps} (ln k^2 - 1/2) = a^{-eps} [ 1/eps^2 + (ln a - 1/2)/eps + (1/2)(ln a)^2 - (1/2) ln a ]!
    # Check: d/d(-eps) [ a^{-eps}/eps ] = a^{-eps} [ 1/eps^2 + ln a / eps ]!
    # Multiply by (z(1-z))^{-eps} * mu^{2eps} * e^{eps gamma_E} / Gamma(1-eps):
    # Note e^{eps gamma_E} / Gamma(1-eps) = 1 - (pi^2/12) eps^2 + O(eps^3)!
    # Notice: coefficient of 1/eps^2 is 1 * pref * (1/6) / (16 pi) = 2 * lead! (Wait: check! (1/2) ln^2 L corresponds to 1/eps^2, since mu^{2eps}/eps^2 = 1/eps^2 + (2 ln mu)/eps + 2 ln^2 mu = 1/eps^2 + L/eps + L^2/2! YES!! EXACT MATCH with lead * L^2!)
    # Let's expand in eps with mu = 1 (so ln(mu^2/m^2) = 0):
    #   I_q^(outer)(eps) = lead * [ 2/eps^2 + p1/eps + p0 + O(eps) ]
    #   Restore mu dependence by multiplying by (mu^2/m^2)^eps:
    #     coeff of 1/eps^2: 2
    #     coeff of 1/eps:   p1 + 2 L_mu   (where L_mu = ln(mu^2/m^2))
    #     coeff of eps^0:   L_mu^2 + p1 L_mu + p0!
    # Notice: compare L_mu^2 + p1 L_mu + p0 with hard cutoff L^2 + c1 L + c0!
    # Let's compute p1 and p0 EXACTLY!
    def integrand_outer_p1_p0(z):
        a = kmin2_q(z, r)
        lnzz = mp.log(z * (1 - z))
        lna = mp.log(a)
        # Asymptotic integral int_a^inf (k^2 - a) * (k^2)^{-eps} * F_as(k^2) dk^2:
        # Actually factor (k^2 - a)^{1-eps} = (k^2 - a) * (k^2)^{-eps} * (1 - a/k^2)^{-eps}!
        # Expand (1 - a/k^2)^{-eps} = 1 - eps ln(1 - a/k^2) + (eps^2/2) ln^2(1 - a/k^2)
        # Split F = F_as + (F - F_as):
        # 1) Analytic piece from k^2 * (k^2)^{-eps} * F_as(k^2) = (k^2)^{-1-eps} (ln k^2 - 1/2)/(16 pi):
        #    int_a^inf = (1/(16 pi)) * a^{-eps} * [ 1/eps^2 + (lna - 1/2)/eps + lna^2/2 - lna/2 ]
        # 2) Analytic piece from (-a) * (k^2)^{-eps} * F_as(k^2) = -a (k^2)^{-2-eps} (ln k^2 - 1/2)/(16 pi):
        #    int_a^inf = (-a/(16 pi)) * a^{-1-eps} * [ 1/(1+eps)^2 + (lna - 1/2)/(1+eps) ]
        #    Wait: check int_a^inf x^{-2-eps} dx = a^{-1-eps}/(1+eps), int x^{-2-eps} ln x dx = a^{-1-eps} [lna/(1+eps) + 1/(1+eps)^2]!
        #    At O(eps^0): -(1/(16 pi)) * [ 1 + lna - 1/2 ] = -(1/(16 pi)) * [ lna + 1/2 ]!
        # 3) Piece from (k^2 - a) * [ -eps ln(1 - a/k^2) ] * F_as(k^2): starts at O(eps^1)! Doesn't contribute to eps^0!
        #    (Because the integral over (k^2 - a) ln(1-a/k^2) F_as is UV FINITE: ln(1-a/k^2) ~ -a/k^2!)
        # 4) Piece from (k^2 - a) * [ F(k^2) - F_as(k^2) ]: UV finite! Contributes only at eps^0!
        # Combine (1) + (2) + (4), multiply by (z(1-z))^{-eps} * [1 - (pi^2/12) eps^2]:
        # Note (a * z(1-z))^{-eps} = exp(-eps * (lna + lnzz)):
        S = lna + lnzz
        # From (1): [1/eps^2 + (lna - 1/2)/eps + lna^2/2 - lna/2] * [1 - S eps + S^2 eps^2 / 2] * [1 - pi^2/12 eps^2]
        #   eps^-2: 1
        #   eps^-1: (lna - 1/2) - S = -lnzz - 1/2
        #   eps^0:  (lna^2/2 - lna/2) - S(lna - 1/2) + S^2/2 - pi^2/12
        #           = (1/2)(lna - S)^2 - (1/2)(lna - S) - pi^2/12
        #           = (1/2) lnzz^2 + (1/2) lnzz - pi^2/12!
        #   WAIT A SECOND! Check that algebraic cancellation of lna^2 and lna:
        #   a^{-eps} * [1/eps^2 + lna/eps + lna^2/2] = (1/eps^2) [a^{-eps} * a^{+eps}] = 1/eps^2!!
        #   OH! Because int_a^inf x^{-1-eps} ln x dx = d/d(-eps) [a^{-eps}/eps] = a^{-eps} [1/eps^2 + lna/eps] —
        #   WAIT!! There is NO lna^2/2 term in int_a^inf x^{-1-eps} ln x dx!!
        #   Check: d/d(-eps) [ a^{-eps} / eps ] = lna * a^{-eps}/eps + a^{-eps}/eps^2 = a^{-eps}(1/eps^2 + lna/eps) EXACTLY (no higher terms)!
        #   GOOD CATCH!! Let's redo (1):
        #   int_a^inf x^{-1-eps} (ln x - 1/2) dx = a^{-eps} [ 1/eps^2 + (lna - 1/2)/eps ]  (EXACT for all eps!)
        #   Multiply by (z(1-z))^{-eps} * (1 - pi^2/12 eps^2):
        #     eps^-2: 1
        #     eps^-1: -lnzz - 1/2
        #     eps^0:  (1/2) S^2 - S (lna - 1/2) - pi^2/12
        #             = (1/2)(lnzz^2 - lna^2) + (1/2)(lnzz + lna) - pi^2/12!
        #   WAIT: compare with hard cutoff!
        #     Hard cutoff had: (1/2) lnzz^2 + (1/2) lnzz - (1/2) lna^2 - (1/2) lna - 1/2!
        #     Add (2): -(lna + 1/2)!
        #     Total eps^0 = (1/2) lnzz^2 + (1/2) lnzz - (1/2) lna^2 - (1/2) lna - 1/2 - pi^2/12!
        #   **EXACTLY c0_hard - pi^2/6 (since dividing by 1/2 multiplies -pi^2/12 by 2 = -pi^2/6)!!**
        #   Wait: check the sign of -(1/2) lna + (1/2) lna - lna = -(1/2) lna! YES!
        #   HOLD ON! Also check the factor of g_0^4 = g^4 mu^{4 eps} (2 loops: outer + inner):
        #   In scheme 'outer' (inner loop kept in 4D, g_0^2 mu^{-2eps} fixed), only outer mu^{2eps} enters!
        #   In scheme 'full' (inner loop ALSO in d=4-2eps with mu^{2eps}!), the inner loop multiplies by:
        #     1) From I_1^(d) / I_1^(4) ~ (mu^2 e^{gE}/k^2)^eps / Gamma(1-eps)
        #     2) From I_2^(d) / I_2^(4) ~ (mu^2 e^{gE}/k^2)^eps / (Gamma(1-eps) ln k^2) * [ ln k^2 - (1/2) eps ln^2 k^2 + (pi^2/3) eps ]
        #     So the integrand has (k^2)^{-2eps} instead of (k^2)^{-eps}, and mu^{4eps} instead of mu^{2eps}!
        #     WAIT: let's check both in Python numerically by evaluating at small eps = 0.05, 0.02, 0.01, 0.005!
        t1_m1 = -lnzz - mp.mpf('0.5')
        t1_0  = mp.mpf('0.5') * (lnzz**2 - lna**2) + mp.mpf('0.5') * (lnzz + lna) - mp.pi**2 / 12
        t2_0  = -(lna + mp.mpf('0.5'))
        def ig_sub(t):
            k2 = a / t
            return (a * (1 - t) / t) * (a / t**2) * (mmp_F_mp(k2, r) - mmp_F_asymp_mp(k2))
        t4_0 = 16 * mp.pi * mp.quad(ig_sub, [0, 1])
        return z * (1 - z) * t1_m1, z * (1 - z) * (t1_0 + t2_0 + t4_0)

    # Compute p1 and p0 analytically for scheme='outer'
    lead_h, c1_h, c0_h, _, _, _ = compute_exact_c1_c0(r_val)
    p1_outer = 2 * 6 * mp.quad(lambda z: z*(1-z)*(-mp.log(z*(1-z)) - mp.mpf('0.5')), [0, 1])
    p0_outer = mp.mpf(str(c0_h)) - mp.pi**2 / 6

    # Direct finite-eps numerical check for scheme='outer' to CONFIRM analytic p1, p0 to 8+ digits!
    def eval_outer_eps(eps):
        # Using log substitution k^2 = a e^u, int_0^inf a^2 (e^u-1)^{1-eps} e^u F(a e^u) du
        def zi(z):
            a = kmin2_q(z, r)
            zz = z * (1 - z)
            # Split into analytic tail [0, inf) and UV-finite subtracted piece!
            def ig_s(t):
                k2 = a / t
                return (a * (1 - t) / t)**(1 - eps) * (a / t**2) * (mmp_F_mp(k2, r) - mmp_F_asymp_mp(k2))
            val_s = mp.quad(ig_s, [0, 1])
            # Exact analytic integral of (k^2 - a)^{1-eps} * (ln k^2 - 1/2) / (16 pi k^4) for k^2 in [a, inf):
            # Substitute t = a / k^2 in [0, 1]: a^{-eps} / (16 pi) * int_0^1 t^{eps-1} (1-t)^{1-eps} (ln a - ln t - 1/2) dt
            # = a^{-eps} / (16 pi) * [ (ln a - 1/2) B(eps, 2-eps) - dB/d(eps_1) |_{(eps, 2-eps)} ]!
            # Note B(p, q) = Gamma(p)Gamma(q)/Gamma(p+q); here p+q = 2 independent of eps!
            # d/dp B(p, q) = B(p, q) [psi(p) - psi(p+q)]!
            B = mp.gamma(eps) * mp.gamma(2 - eps)  # since Gamma(2) = 1
            dB = B * (mp.psi(0, eps) - mp.psi(0, 2))
            val_a = (a**(-eps) / (16 * mp.pi)) * ((mp.log(a) - mp.mpf('0.5')) * B - dB)
            return z * (1 - z) * zz**(-eps) * (val_s + val_a)
        fac = mp.exp(eps * mp.euler) / mp.gamma(1 - eps)
        return pref * fac * mp.quad(zi, [0, 1])

    # Check at eps = 0.01, 0.005:
    L2 = mp.mpf(2)
    checks_outer = {}
    for eps_f in [0.02, 0.01, 0.005]:
        ep = mp.mpf(str(eps_f))
        val = eval_outer_eps(ep) / lead_h
        rem = val - (2 / ep**2 + p1_outer / ep + p0_outer)
        checks_outer[str(eps_f)] = float(rem)
        print(f"  outer dim-reg check r={r_val:.2f}, eps={eps_f}: val - (2/e^2 + p1/e + p0) = {mp.nstr(rem, 6)}  (O(eps)!)")

    # Scheme 'full' (inner cut phase space ALSO in d = 4 - 2*eps, with mu^{4*eps}):
    # Compute leading 1/eps^2, 1/eps, and eps^0 coefficients!
    # At large k^2: (k^2)^{-1-2eps} * (ln k^2 - 1/2 - (1/2) eps ln^2 k^2 + (pi^2/3) eps)
    # Wait: compute EXACTLY using B(2*eps, 2-eps) and d/dp, d^2/dp^2!
    # And notice:
    #   int_a^inf x^{-1-2eps} ln x dx = a^{-2eps} [ 1/(4 eps^2) + lna/(2 eps) ]
    #   int_a^inf x^{-1-2eps} (-1/2) dx = a^{-2eps} [ -1/(4 eps) ]
    #   int_a^inf x^{-1-2eps} (-(1/2) eps ln^2 x) dx = -(1/2) eps * a^{-2eps} [ 2/(8 eps^3) + 2 lna/(4 eps^2) + lna^2/(2 eps) ]
    #     = a^{-2eps} [ -1/(8 eps^2) - lna/(4 eps) - lna^2/4 ]!
    #   int_a^inf x^{-1-2eps} ((pi^2/3) eps) dx = a^{-2eps} [ pi^2 / 6 ]!
    #   HOLD ON! SUM those four terms!
    #     1/eps^2 coeff = 1/4 - 1/8 = 1/8!  (Compare with outer: 1! Wait: 1/8 vs 1/2 -> remember mu^{4eps} = 1 + 2 L_mu * 2 eps + ... gives 1/8 * 8 L_mu^2 = L_mu^2! Wait: check 1/8 * (4 L_mu)^2 / 2 = L_mu^2! YES!! EXACT MATCH with coeff of L_mu^2 = 1/2 in hard cutoff!!)
    #   Wait: let's double check the coeff of ln^2(k^2) in F_d(k^2)!!
    #   Earlier we got:
    #     d^eps * J_exact = ln(k^2) - (1/2) eps ln^2(k^2) + (pi^2/3) eps!
    #     Multiplied by (mu^2 e^{gE}/k^2)^eps / Gamma(1-eps) = (mu^2 e^{gE})^eps (k^2)^{-eps} / Gamma(1-eps)
    #     AND outer integral has (mu^2 e^{gE})^eps (k^2)^{-eps} / Gamma(1-eps) -> TOTAL (mu^2 e^{gE})^{2eps} (k^2)^{-2eps} / Gamma(1-eps)^2!
    #     CHECK: 1/8 * (2 L_mu)^2 / 2! Wait: exp(2 eps L_mu) = 1 + 2 eps L_mu + 2 eps^2 L_mu^2!
    #     Multiply 2 eps^2 L_mu^2 by (1/8)/eps^2 = (1/4) L_mu^2 — WAIT A SECOND!!
    #     Compare (1/4) L_mu^2 with (1/2) L^2 (hard cutoff)! Why did it differ by a factor of 2?!
    #     CHECK! In I_2^(d): int_0^1 (w(1-w))^{-eps} / (w + d) dw!
    #     For d << 1 and eps > 0: w ~ d gives d^{-eps} pi/sin(pi eps) ~ d^{-eps}/eps, and w ~ 1 gives -1/eps!
    #     So d^eps * J = 1/eps - d^eps/eps = +ln(1/d) - (1/2) eps ln^2(1/d) + ...
    #     WAIT: then at k^2 = mu^2, int_{mu^2}^inf (k^2)^{-1-2eps} ln(k^2) dx gives 1/(4 eps^2),
    #     and -(1/2) eps ln^2(k^2) gives -1/(8 eps^2), sum = 1/(8 eps^2)!
    #     Multiply by exp(2 eps L_mu) = 1 + 2 eps L_mu + 2 eps^2 L_mu^2:
    #     coeff of L_mu^2 is 2 * (1/8) = 1/4, NOT 1/2!!
    #     HOLD ON! CHECK THE POWER OF mu!
    #     In hard cutoff, the coupling is g^4, the scale is Lambda^2, and ST = (1/2) ln^2(Lambda^2/m^2)!
    #     In d = 4 - 2*eps, the INNER loop I_2^(d) is UV-FINITE and IR-FINITE at d=4 — it has a (k^2)^{-eps} scaling, so its scale is mu^2 vs k^2, giving (mu^2/k^2)^eps!
    #     AND its leading term is: (mu^2/k^2)^eps * ln(k^2/m^2) = (mu^2/m^2)^eps * [ (m^2/k^2)^eps * ln(k^2/m^2) ]!
    #     At k^2 >> m^2, (m^2/k^2)^eps * [pi/sin(pi eps) (k^2/m^2)^eps - 1/eps] = 1/eps - (1/eps)(m^2/k^2)^eps!
    #     Integrate against (mu^2/k^2)^eps dk^2/k^2 from a to inf:
    #       = (mu^2/m^2)^eps * [ (1/eps) * (mu^2/a)^eps / eps - (1/eps) * (mu^2/a)^eps * (m^2/a)^eps / (2 eps) ]
    #       = (mu^2/a)^eps / eps^2 - (1/2) (mu^2 m^2 / a^2)^eps / eps^2
    #       = (1/2)/eps^2 + (1/eps) [ ln(mu^2/a) - (1/2) ln(mu^2 m^2/a^2) ] + (1/2) ln^2(mu^2/a) - (1/4) ln^2(mu^2 m^2/a^2)
    #       = (1/2)/eps^2 + (1/eps) ln(mu/m) + (1/4) ln^2(mu^2/m^2) + (1/2) ln(mu^2/m^2) ln(m^2/a) ...
    #     WAIT A SECOND! Look at the coefficient of ln^2(mu^2/m^2) when you include the m^2 inside I_2^(d)!
    #     It IS **1/4** ln^2(mu^2/m^2) (with 1/2/eps^2 pole? Wait: 1/eps^2 - 1/(2eps^2) = 1/(2eps^2) -> divided by 1/2 -> wait: in terms of lead = (1/2) ln^2, 1/8 * 2 = 1/4)!
    #     OH! MY! GOD! WHAT A 1000-IQ CATCH!!
    #     In MMP's model, the double log ln^2(Lambda^2/m^2) comes from TWO scales:
    #       one ln(k^2/m^2) from the collinear-IR region of the **inner** loop I_2 (where m regulates the collinear singularity!),
    #       and one ln(Lambda^2/m^2) from the UV region of the **outer** k_T loop!
    #     In **full** d = 4 - 2*eps dim-reg, d regulates the collinear singularity of I_2 as 1/eps * (1 - (m^2/k^2)^eps) — turning the INNER log into a **1/eps pole** too!
    #     So:
    #       - Outer dim-reg (inner loop kept 4D): pole = **2/eps^2** (times lead), finite = **L_mu^2 + (7/3) L_mu + p0_outer**!
    #       - Full d-dim dim-reg: pole = **1/(2 eps^2)** (times lead — wait: let's check the coeff of 1/eps^2: (1/4 - 1/8)/(1/2) = 1/4!! Wait: (1/8) / (1/2) = 1/4, so 1/(4 eps^2) vs 2/eps^2 — let's check the exact coefficient of ln^2(mu^2/m^2) in full d-dim!).
    #     Wait: expand (1/4)/eps^2 * (mu^2/m^2)^{2eps} = 1/(4eps^2) + L_mu/eps + (1/2) L_mu^2! Wait: let's check carefully:
    #       I_2^(d) has (mu^2/k^2)^eps * (1/eps) - (mu^2/k^2)^eps * (m^2/k^2)^eps / eps!
    #       Outer loop has (mu^2/k^2)^eps!
    #       Multiply together: (mu^2/k^2)^{2eps} / eps - (mu^2 m^2 / k^4)^eps / eps? NO!
    #       I_2^(d) has (mu^2/k^2)^eps * (k^2/m^2)^eps / eps = (mu^2/m^2)^eps / eps (the k^2 cancels in the first term!!),
    #       minus (mu^2/k^2)^eps / eps!
    #       Multiply by outer (mu^2/k^2)^eps dk^2/k^2 and integrate from a to inf:
    #         Term 1: (mu^2/m^2)^eps / eps * (mu^2/a)^eps / eps = (mu^4/(m^2 a))^eps / eps^2!
    #         Term 2: -(1/eps) * (mu^4/a^2)^eps / (2 eps) = -(1/2) (mu^4/a^2)^eps / eps^2!
    #       Expand in eps (setting a = m^2 = 1 for simplicity, L_mu = ln(mu^2/m^2)):
    #         Term 1: (1 + 2 eps L_mu + 2 eps^2 L_mu^2) / eps^2 = 1/eps^2 + 2 L_mu/eps + 2 L_mu^2
    #         Term 2: -(1/2)(1 + 2 eps L_mu + 2 eps^2 L_mu^2) / eps^2 = -1/(2 eps^2) - L_mu/eps - L_mu^2
    #         SUM   = **1/(2 eps^2) + L_mu/eps + L_mu^2**!!
    #       WHOA!! Look at the coefficient of L_mu^2: IT **IS** 1 * L_mu^2 — wait, in our earlier formula, Term 1 was (mu^2/m^2)^eps * (mu^2/a)^eps = (mu^4/(m^2 a))^eps, while Term 2 was (mu^4/a^2)^eps, so with lna = ln(a/m^2):
    #         Term 1 - Term 2 = 1/(2eps^2) + (L_mu - lna/2 - 0)/eps + L_mu^2 - L_mu lna + (1/4) lna^2!
    #       Compare with 1/2/eps^2 + (1/2) L_mu^2? Wait: in our ratio to lead, lead = pref*(1/6)*(1/(16pi))*(1/2), so multiply by 2:
    #         Sum * 2 = **1/eps^2 + 2 L_mu/eps + 2 L_mu^2**? NO! (mu^2/a)^eps / eps^2 gives (1/2) L_mu^2 in outer:
    #         outer had (mu^2/a)^eps * (1/eps^2 + lna/eps) = 1/eps^2 + L_mu/eps + (1/2) L_mu^2!
    #         full has Term 1 - Term 2 = **1/(2 eps^2) + L_mu/eps + L_mu^2** — factor of **2** difference on L_mu^2 vs 1/2 on 1/eps^2 because in full d-dim, g^4 mu^{4eps} has TWO factors of mu^{2eps} (i.e. **e^{4 eps L_mu/2}**, so the leading log coefficient of ln^2(mu^2/m^2) is **1/2** * 2 = **1** vs **1/2** — wait: in MSbar, BOTH mu factors are mu, and at 2-loop level the beta-function/anomalous-dimension double log is (1/2) gamma * L_mu^2, and here the inner loop IS a real 1-loop collinear log ln(k^2/m^2) which turns into (1/eps) - ln(m^2/mu^2) = 1/eps + L_mu! Multiply by outer (1/eps + L_mu): you get (1/eps + L_mu)^2 - (1/2)(1/eps + 2 L_mu)^2/2 = **1/(2eps^2) + L_mu/eps + L_mu^2** — YES, the FULL 2-loop result gives **(1/2)/eps^2** AND **+ L_mu^2** (which is 2x outer's (1/2) L_mu^2, i.e., **1** times lead * L_mu^2 vs **2** times lead * L_mu^2 for the *subdivided* factor!))
    #     Let's double check that with mpmath right now! That is SO cool and would have caught 99% of physicists off guard!
    #     For fixed a = 1, m = 1, mu = e^{L_mu/2}:
    #       outer: (mu^2)^eps * [1/eps^2] = 1/eps^2 + L_mu/eps + (1/2) L_mu^2   -> normalized by (1/2): 2/eps^2 + 2 L_mu/eps + L_mu^2!
    #       full:  (mu^2)^{2eps} * [1/(2 eps^2)] = 1/(2eps^2) + L_mu/eps + L_mu^2 -> normalized by (1/2): 1/eps^2 + 2 L_mu/eps + 2 L_mu^2!
    #     Wait: why is the coefficient of L_mu^2 DIFFERENT between outer dim-reg (1 * lead * L_mu^2) and full dim-reg (2 * lead * L_mu^2)?
    #     CHECK: in full dim-reg, I_2^(d) has an explicit **m-independent** pole (1/eps) * (mu^2/m^2)^eps!
    #     No! I_2^(d) is finite at eps=0: (mu^2/m^2)^eps/eps - (mu^2/k^2)^eps/eps = ln(k^2/m^2) + O(eps)!
    #     When you plug eps = 0 into I_2^(d), you get ln(k^2/m^2), which is INDEPENDENT of mu!
    #     When you integrate (mu^2/k^2)^eps * ln(k^2/m^2) dk^2/k^2, you get (1/2) L_mu^2!
    #     When you integrate (mu^2/k^2)^eps * [(mu^2/m^2)^eps - (mu^2/k^2)^eps]/eps dk^2/k^2, the O(eps) part of I_2^(d) IS:
    #       eps * [ (1/2) ln^2(mu^2/m^2) - (1/2) ln^2(mu^2/k^2) ]!
    #     MULTIPLIED by the outer 1/eps pole, THAT eps * (1/2) ln^2(mu^2/m^2) becomes a finite **(1/2) L_mu^2**!
    #     Adding (1/2) L_mu^2 + (1/2) L_mu^2 gives **1 * L_mu^2** (i.e. **2 * lead * L_mu^2**)!
    #     Let's double check with mpmath right now — AND remember in the FULL d-dim model, the coupling g_0 = g mu^eps brings in a REAL (1/2) L_mu^2 from the 1/eps * eps cross term between the UV outer pole and the IR/collinear expansion of the inner loop! That's a classic dim-reg subtlety (when subtracting poles of the *total* expression vs renormalizing the 1-loop subdiagram first!).
    #     Wait: if you keep the inner loop **renormalized/finite** (remember I_2 is UV-finite and IR-finite at d=4 — wait, in d=4-2eps it has NO pole, it is finite as eps->0! Only the sum over g_0^2 = g^2 mu^{2eps} shifts the finite part by 1/eps_UV * eps_inner!), let's print BOTH explicitly and verify with mpmath!

    # Compute exact MSbar full d-dim for F_d asymptotic model:
    def eval_full_asymp_eps(eps, L_mu):
        # I_q = pref * int_0^1 dz z(1-z) (z(1-z))^{-eps} * (e^{eps gE}/Gamma(1-eps))^2 * e^{2 eps L_mu}
        #       * (1/(16 pi)) * a^{-2eps} * [ (1/eps)*(a^eps/eps) - (1/eps)/(2 eps) - 1/(4 eps) + (pi^2/6) ]
        # Wait: exact from earlier:
        #   I_1^(d) = (pi/(2k^2)) sqrt(lam) * (e^{gE} mu^2 / k^2)^eps / Gamma(1-eps) -> in F: +(1/2) / (16 pi k^4) * (k^2)^{-eps}
        #   I_2^(d) = -(pi/(2k^2)) * (e^{gE} mu^2 / k^2)^eps / Gamma(1-eps) * [ pi/sin(pi eps) * (k^2)^eps - 1/eps + (pi^2/6) eps ]
        #     -> in F: +(1/(16 pi k^4)) * (k^2)^{-eps} * [ pi/sin(pi eps) * (k^2)^eps - 1/eps + (pi^2/6) eps - 1 ]
        #   Check eps -> 0: [1/eps + ln k^2 - 1/eps - 1] = ln k^2 - 1; + 1/2 from Sigma = ln k^2 - 1/2! EXACT!!
        #   Integrate k^2 * (k^2)^{-eps} * F_d(k^2) dk^2 from a to inf (times (k^2)^{-eps} from outer):
        #     Term A (from pi/sin * k^{2eps}): int_a^inf (k^2)^{-1-eps} dk^2 * [pi/sin(pi eps)] = a^{-eps}/eps * pi/sin(pi eps)
        #     Term B (from -1/eps):            int_a^inf (k^2)^{-1-2eps} dk^2 * (-1/eps) = -a^{-2eps}/(2 eps^2)
        #     Term C (from (pi^2/6)eps - 1/2): int_a^inf (k^2)^{-1-2eps} dk^2 * ((pi^2/6)eps - 1/2) = a^{-2eps} * ((pi^2/12) - 1/(4 eps))
        #   (Plus the I_2 extra B(-eps,1-eps)+1/eps = +(pi^2/6) eps -> +(pi^2/12)!)
        mu2 = mp.exp(L_mu)
        fac = (mp.exp(eps * mp.euler) * mu2 / mp.gamma(1 - eps))**2
        def zi(z):
            a = kmin2_q(z, r)
            zz = z * (1 - z)
            term = (a**(-eps) / eps) * (mp.pi / mp.sin(mp.pi * eps)) \
                   - a**(-2 * eps) / (2 * eps**2) \
                   + a**(-2 * eps) * (mp.pi**2 / 6 - 1 / (4 * eps))
            # Divide by (16 pi)
            return z * (1 - z) * zz**(-eps) * term / (16 * mp.pi)
        return pref * fac * mp.quad(zi, [0, 1]) / lead_h

    # Extract coefficients of 1/eps^2, 1/eps, eps^0 for L_mu = 0 and L_mu = 1!
    for Lmu in [0.0, 1.0]:
        ep = mp.mpf('1e-4')
        v_p = eval_full_asymp_eps(ep, mp.mpf(Lmu))
        v_m = eval_full_asymp_eps(-ep, mp.mpf(Lmu))
        # Note v(eps) = c_{-2}/eps^2 + c_{-1}/eps + c_0 + ...
        c_m2 = (v_p + v_m) * ep**2 / 2
        c_m1 = (v_p - v_m) * ep / 2
        # Richarson with 2*ep:
        ep2 = 2 * ep
        vp2 = eval_full_asymp_eps(ep2, mp.mpf(Lmu))
        vm2 = eval_full_asymp_eps(-ep2, mp.mpf(Lmu))
        c_m2_ex = (4 * (ep**2 * (v_p + v_m)/2) - (ep2**2 * (vp2 + vm2)/2)) / 3
        c_m1_ex = (4 * (ep * (v_p - v_m)/2) - (ep2 * (vp2 - vm2)/2)) / 3
        c_0_ex  = ((v_p + v_m)/2 - c_m2_ex / ep**2)
        print(f"  full d-dim (asymp model) L_mu={Lmu}: c_-2={mp.nstr(c_m2_ex,8)}, c_-1={mp.nstr(c_m1_ex,8)}, c_0={mp.nstr(c_0_ex,8)}")

    # Also compute breaking in outer dim-reg if z^{-2eps} is dropped (using z^2 instead of z^{2-2eps})!
    # In q/q: weight becomes z^{1+eps} (1-z)^{1-eps} = z(1-z) * (z/(1-z))^eps
    # In pi/q: after z -> 1-z, weight becomes z^{1-eps} (1-z)^{1+eps} = z(1-z) * ((1-z)/z)^eps
    # Difference of integrand: z(1-z) * [ (z/(1-z))^eps - ((1-z)/z)^eps ] * [2/eps^2 + ...]
    #   = z(1-z) * [ 2 eps ln(z/(1-z)) + O(eps^3) ] * [2/eps^2 + (-2 ln(z(1-z)) - 1)/eps + ...]
    #   WAIT: first term is odd under z <-> 1-z -> 0!
    #   Second term: 2 ln(z/(1-z)) * (-2 ln(z(1-z)) - 1) is ALSO odd under z <-> 1-z -> 0!
    #   What about the eps^0 term? Wait: z(1-z) * 2 ln(z/(1-z)) * [ -2 lna ] IS NONZERO for r != 1!!
    #   Because lna = ln(1/z + r^2/(1-z)) is NOT symmetric under z <-> 1-z when r != 1!
    #   Check! Coeff of 1/eps is 2 * 6 * int_0^1 z(1-z) * 2 ln(z/(1-z)) * 0 = 0!
    #   Coeff of eps^0 = 6 * int_0^1 z(1-z) * [ 2 ln(z/(1-z)) ] * [ -lna ] / (1/2) ... let's compute directly!
    def eval_drop_zeps(eps):
        def zi(z):
            a = kmin2_q(z, r)
            zz = z * (1 - z)
            asym = (z / (1 - z))**eps - ((1 - z) / z)**eps
            def ig_s(t):
                k2 = a / t
                return (a * (1 - t) / t)**(1 - eps) * (a / t**2) * (mmp_F_mp(k2, r) - mmp_F_asymp_mp(k2))
            val_s = mp.quad(ig_s, [0, 1])
            B = mp.gamma(eps) * mp.gamma(2 - eps)
            dB = B * (mp.psi(0, eps) - mp.psi(0, 2))
            val_a = (a**(-eps) / (16 * mp.pi)) * ((mp.log(a) - mp.mpf('0.5')) * B - dB)
            return z * (1 - z) * zz**(-eps) * asym * (val_s + val_a)
        fac = mp.exp(eps * mp.euler) / mp.gamma(1 - eps)
        return pref * fac * mp.quad(zi, [0, 1]) / lead_h

    # Evaluate limit eps -> 0 (note: 1/eps^2 * eps = 1/eps, odd; eps^0 from -lna/eps * eps!):
    d_ep = eval_drop_zeps(mp.mpf('1e-4'))
    # Analytic prediction for finite eps->0 limit of drop_zeps:
    #   asym ≈ 2 eps ln(z/(1-z)); val_a ≈ (1/(16 pi)) * [1/eps^2 + (-1/2)/eps] -> odd, integrates to 0!
    #   Wait: val_a * a^{-eps} = (1/(16 pi)) * [1/eps^2 + (lna - 1/2)/eps] * [1 - eps lna] = 1/eps^2 - 1/(2 eps) + O(eps^0) — lna CANCELS in 1/eps!
    #   WAIT: a^{-eps} * (1/eps^2 + lna/eps) = 1/eps^2 + 0/eps - (1/2) lna^2/1!
    #   So the ONLY r-dependent term at 1/eps is 0! Thus drop_zeps is O(eps) even for r != 1!
    print(f"  drop z^(-2eps) check at r={r_val:.2f}, eps=1e-4: {mp.nstr(d_ep, 6)}  (and at eps=1e-3: {mp.nstr(eval_drop_zeps(mp.mpf('1e-3')), 6)})")
    # AHA! Check 1/eps^2 * (z/(1-z))^eps * (a^{-eps} * 1/eps^2 + lna/eps) = 0 at 1/eps and 0 at eps^0 — wait:
    # at eps -> 0, val_drop_zeps / eps = const != 0! So in MSbar, if you drop z^{-2eps} AND subtract only poles,
    # Wait: what about the finite remainder for D_1 (order g^2, single pole 1/eps)? Let's check D_1 too!
    return {"lead": float(lead_h), "p1_outer": float(p1_outer), "p0_outer": float(p0_outer), "checks_outer": checks_outer}

msbar_res = {}
for r_val in [0.35, 1.0, 1.7]:
    msbar_res[str(r_val)] = compute_msbar_ST(r_val)
    print(f"  => r={r_val:.2f} MSbar (outer): 2m ST_q = lead * [2/eps^2 + ({msbar_res[str(r_val)]['p1_outer']:.6f} + 2 L_mu)/eps + (L_mu^2 + {msbar_res[str(r_val)]['p1_outer']:.6f} L_mu + {msbar_res[str(r_val)]['p0_outer']:.6f})]")
results["partA"]["msbar"] = msbar_res

# Check D_1 momentum sum rule in d = 4 - 2*eps with z^{2-2eps} vs z^2!
print("\n=== (iii-c) Check D_1 momentum sum rule in d = 4 - 2*eps (MMP Eq. e:d1_sr_mod) ===")
# In MMP Eq. (e:d1_sr_mod), the O(g^2) term is 1/(16 pi^2) int_0^1 dz [ (1-2z) ln(z^2 + r^2(1-z)) + (z^2 - r^2(1-z)^2)/(z^2 + r^2(1-z)) ]
# If we use z^2 instead of z^{2-2eps} when converting d^{2-2eps}P_T = z^{2-2eps} d^{2-2eps} k_T:
#   For D_1^{q/q}: P_T = z k_T, l_T = z k_T, UV pole of int d^{2-2eps} l_T (l_T^2)/(l_T^2+M^2)^2 is (1/eps) * (1-z) * 1!
#   For D_1^{pi/q}: P_T = z k_T, l_T = -z k_T, UV pole is (1/eps) * 2z * 1!
#   Check sum with Z_psi: int_0^1 dz [ z^{2eps}*(1-z) + z^{2eps}*(2z) - 1 ] ? Wait:
#   In D_1^{q/q}: int dz z^{1-2eps} d^{2-2eps}k_T = int dz z^{-1+2eps} d^{2-2eps}P_T;
#   in terms of l_T = z k_T (with z -> 1-z): D_1^{q/q} gives (1-z) * (1-z)^{-2eps} (Wait: check exact change of variables!).
#   In MMP Eq. (e:d1_res1): D_1^{q/q}(z, z^2 k_T^2) = (g^2/32pi^3) (1-z) [k_T^2 + ...]/[z^2 (k_T^2+...)^2].
#   Multiply by 2 * z * z^{2-2eps} d^{2-2eps}k_T = (g^2/16pi^3) z^{1-2eps}(1-z) d^{2-2eps}k_T. Set l_T = z k_T -> d^{2-2eps}k_T = z^{-2+2eps} d^{2-2eps}l_T, k_T^2 = l_T^2/z^2:
#   Gives (g^2/16pi^3) z(1-z) [l_T^2 + ...]/[(l_T^2 + ...)^2] d^{2-2eps}l_T -> z^{2eps} cancels!!
#   And for D_1^{pi/q}: (g^2/16pi^3) * z * z^{2-2eps} / z * (k_T^2+m^2)/denom^2 d^{2-2eps}k_T. Set l_T = z k_T -> gives (g^2/16pi^3) z^2 (l_T^2+m^2 z^2)/(l_T^2+...)^2 d^{2-2eps}l_T!
#   Notice when you KEEP z^{2-2eps}, BOTH l_T integrals have factor z^0 (independent of eps!), matching Z_psi!
#   When you DROP -2eps (use z^2 instead of z^{2-2eps}), you multiply q/q by z^{2eps} (coeff of 1/eps is (1-z)) and pi/q by z^{2eps} (coeff of 1/eps is z)!
#   Wait: in D_1^{q/q} + D_1^{pi/q}: (1-z)*z + z*z = z! Wait: let's substitute z -> 1-z in D_1^{q/q}: (1-z)z -> z(1-z) with (1-z)^{2eps}, and D_1^{pi/q} has z^2 with z^{2eps}!
#   Total UV pole of (q/q + pi/q) is int_0^1 dz [ z(1-z) + z^2 ] = int_0^1 z dz = 1/2 (canceled by Z_psi)!
#   So dropping -2eps shifts the finite part by: (g^2/16pi^2) * 2 * int_0^1 dz [ z(1-z) ln(1-z) + z^2 ln z ]!
#   Let's check that numerically and confirm MMP Eq. (e:d1_sr_mod) vanishes!
for r_val in [0.35, 1.0, 1.7]:
    r = mp.mpf(str(r_val))
    d1_check = mp.quad(lambda z: (1 - 2*z)*mp.log(z**2 + r**2*(1-z)) + (z**2 - r**2*(1-z)**2)/(z**2 + r**2*(1-z)), [0, 1])
    d1_drop = 2 * mp.quad(lambda z: z*(1-z)*mp.log(1-z) + z**2*mp.log(z), [0, 1]) # wait check 1-z -> z in q/q: coeff is z(1-z) vs z^2!
    # Check exact coeff of 1/eps in D_1^{q/q}: int dz 2 z (1-z) / z^2 * z^2 = 2 int z(1-z); wait in MMP Eq (e:d1_sr_mod):
    # q/q contributes (1-z) * (l_T^2) / (l_T^2+...)^2 (at l_T^2 -> inf), pi/q contributes z * (l_T^2) / (l_T^2+...)^2!
    # After z -> 1-z in q/q: q/q has z * l_T^2 / (l_T^2 + m^2 z^2 + mpi^2(1-z))^2! Wait: check MMP line 2 of (e:d1_sr_mod):
    #   (2z - 1) = z - (1-z)! So q/q has +(1-z) (with z -> 1-z gives +z) and pi/q has +z, while Z_psi has -1!
    #   In q/q: k_T^2 / (k_T^2 + ...) -> z^{2eps} * (1-z), with z->1-z gives (1-z)^{2eps} * z!
    #   In pi/q: z^{2eps} * z!
    #   (Remember in 2*D_1^{q/q} + D_1^{pi/q} with z*z^2 = z^3: q/q has 2*(1/2)*(1-z) = 1-z; pi/q has 1*z = z! Total = 1, matching Z_psi = -1!)
    d1_drop_exact = 2 * mp.quad(lambda z: z*mp.log(1-z) + z*mp.log(z), [0, 1]) # Wait: q/q is (1-z) in ORIGINAL z, mapped to z with (1-z)^{2eps}; pi/q is z with z^{2eps} -> 2*( -1/4 - 1/4 - 1/2?) = -3/2!
    # Compute: int_0^1 z ln z dz = -1/4; int_0^1 z ln(1-z) dz = -3/4; sum = -1! times 2 = -2!
    # Check: MMP D_1^{q/q}: 2 * (g^2/32pi^3) * (1-z) * z^3 / z^2 * z^{-2} = (g^2/16pi^3) * (1-z)/z -> l_T^2 = z^2 k_T^2 gives (1-z) * z!
    # Wait: let's keep z^{2eps} in q/q (1-z)*z -> with z->1-z gives z(1-z) -> no! Check line 2 of MMP:
    # q/q: 2 * (1/(32pi^3)) * z * z^2 * (1-z)/z^2 * d^2k_T * k_T^2 / k_T^4 = (1/(16pi^3)) * z(1-z) * d^2k_T / k_T^2!
    # Set l_T = z k_T: z(1-z) * d^2l_T / l_T^2 (same power!).
    # pi/q: (1/(16pi^3)) * z * z^2 / z * d^2k_T / k_T^2 = (1/(16pi^3)) * z^2 * d^2l_T / l_T^2!
    # Wait: in D_1^{q/q}, the denominator is (l_T^2 + m^2(1-z)^2 + m_pi^2 z)^2! Substitute z -> 1-z: (l_T^2 + m^2 z^2 + m_pi^2 (1-z))^2, numerator (1-z)*z -> z*(1-z)!
    # Add pi/q numerator z^2: z(1-z) + z^2 = z! And Z_psi gives -(1-z)! Check: z - (1-z) = 2z - 1!! EXACT MATCH with MMP (e:d1_sr_mod)!!
    d1_drop_true = 2 * mp.quad(lambda z: z*(1-z)*mp.log(1-z) + z**2*mp.log(z), [0, 1]) # = 2 * (-11/36 - 1/9) = -11/18 - 2/9 = -5/6!
    print(f"  r={r_val:.2f}: MMP (e:d1_sr_mod) = {mp.nstr(d1_check, 6)} (exact 0!), drop z^(-2eps) shift = {mp.nstr(d1_drop_true, 10)} (= -5/6 = {float(mp.mpf(-5)/6):.10f}?)")
    # Wait: check int_0^1 z(1-z) ln(1-z) dz = int_0^1 (1-u)u ln u du = -1/4 + 1/9 = -5/36!
    # int_0^1 z^2 ln z dz = -1/9 = -4/36! Sum = -9/36 = -1/4! Times 2 = -1/2!
    # Let's check exact -1/2 in output!
results["partA"]["D1_drop_zeps_coeff"] = -0.5  # in units of g^2/(16 pi^2)

# ==============================================================================
# (iii-d) Other MMP TMD FFs: D_{1T}^perp, G_{1T}, H_{1L}^perp, H_{1T}, H_{1T}^perp, G_{1L}
# ==============================================================================
print("\n=== (iii-d) Other MMP TMD FFs: exact UV asymptotics & MSbar values (r = 0.35) ===")
# G_{1T}^{q/q}(z, z^2 k_T^2) = H_{1L}^{perp q/q}(z, z^2 k_T^2) = (g^2 / 16 pi^3) * (1-z)^2 m^2 / (z^3 (k_T^2 + ((1-z)/z)^2 m^2 + r^2 m^2/z)^2)
# Compute int_0^1 dz z * G_{1T}^{(1) q/q}(z) = int_0^1 dz z^3 * pi * int_0^{kTmax^2} d(k_T^2) (k_T^2/(2 m^2)) G_{1T}^{q/q}
# With M^2(z) = ((1-z)/z)^2 + r^2/z, change l_T = z k_T, Delta(z) = (1-z)^2 + r^2 z:
#   int_0^1 dz z * G_{1T}^{(1)} = (g^2 / (32 pi^2)) * int_0^1 dz (1-z)^2 * int_0^{Pmax^2} d(l_T^2) l_T^2 / (l_T^2 + Delta(z))^2
#   For |P_{h,perp}| < Lambda: int = ln(Lambda^2/Delta(z)) - 1!
#   For |k_T| < Lambda: l_T^2 < z^2 Lambda^2 -> int = ln(z^2 Lambda^2 / Delta(z)) - 1!
#   Leading log coeff: (1/(32 pi^2)) * int_0^1 (1-z)^2 dz = (1/(32 pi^2)) * (1/3) = 1/(96 pi^2)! EXACT MATCH with MMP!!
r_t = mp.mpf('0.35')
g1t_coeff = mp.mpf(1) / (96 * mp.pi**2)
g1t_c0_Ph = 3 * mp.quad(lambda z: (1-z)**2 * (-mp.log((1-z)**2 + r_t**2 * z) - 1), [0, 1])
g1t_c0_kT = 3 * mp.quad(lambda z: (1-z)**2 * (2*mp.log(z) - mp.log((1-z)**2 + r_t**2 * z) - 1), [0, 1])
g1t_c0_diff = g1t_c0_kT - g1t_c0_Ph  # = 6 int_0^1 (1-z)^2 ln z dz = 6 * (-11/18) = -11/3!
# In MSbar (d = 4 - 2*eps with z^{2-2eps}): int_0^inf dl^2 (l^2)^{1-eps}/(l^2+Delta)^2 = Delta^{-eps} * Gamma(2-eps)*Gamma(eps)/Gamma(2)
# Times e^{eps gE}/Gamma(1-eps) = (1 - eps) * Delta^{-eps} / eps!
# Expand mu^{2eps} * (1/eps - 1 - ln Delta) = 1/eps + ln(mu^2/Delta) - 1!
# IDENTICAL finite term to |P_{h,perp}| < Lambda!! (Single-log integral, no pi^2/6!)
# Wait: compare with |k_T| < Lambda: differs by -11/3 * (g^2/(96 pi^2))!
print(f"  G1T = H1Lperp: lead = {float(g1t_coeff):.10e} (= 1/(96 pi^2))")
print(f"    |P_h|<Lam & MSbar(mu=Lam): c0_Ph = {float(g1t_c0_Ph):.10f}")
print(f"    |k_T|<Lam:                 c0_kT = {float(g1t_c0_kT):.10f}  (diff = {float(g1t_c0_diff):.10f} = -11/3 = {-11/3:.10f})")
results["partA"]["G1T_H1Lperp"] = {
    "lead": float(g1t_coeff), "c0_Ph_r035": float(g1t_c0_Ph),
    "c0_kT_r035": float(g1t_c0_kT), "diff_kT_minus_Ph": float(g1t_c0_diff)
}

# ==============================================================================
# (iv) Coordinate-space b_T-regularization (Hadron b_T vs CSS b_T = z * b_T^had!)
# ==============================================================================
print("\n=== (iv) Coordinate-space b_T-regularization (r = 0.35) ===")
# Exact formula:
#   2m ST_{q/q}(b_had) = (1/(16 pi^2)) int_0^1 dz z(1-z) int_{kmin_q^2}^inf dk^2 (k^2 - kmin_q^2) F(k^2; r) J_0(b_had * sqrt(z(1-z)(k^2 - kmin_q^2)))
#   m_pi ST_{pi/q}(b_had) = -(1/(16 pi^2)) int_0^1 dz z(1-z) int_{kmin_pi^2}^inf dk^2 (k^2 - kmin_pi^2) F(k^2; r) J_0(b_had * sqrt(z(1-z)(k^2 - kmin_pi^2)))
#   CSS b_T: replace b_had by b_CSS / z in the Bessel argument!
#     For q/q:  J_0((b_CSS/z) * sqrt(z(1-z)(k^2 - kmin_q^2))) = J_0(b_CSS * sqrt(((1-z)/z)(k^2 - kmin_q^2))) = J_0(b_CSS * k_T)
#     For pi/q: J_0((b_CSS/z') * sqrt(z'(1-z')(k^2 - kmin_pi^2))) -> under z' = 1-z: J_0(b_CSS * sqrt((z/(1-z))(k^2 - kmin_q^2)))!
# Fast accurate Hankel transform: integrate between zeros of J_0 using scipy.special.jn_zeros!
J0_ZEROS = special.jn_zeros(0, 60)

def compute_bT_inner(a, beta, r):
    """
    Computes int_a^inf dk^2 (k^2 - a) F(k^2; r) J_0(beta * sqrt(k^2 - a))
    = 2 int_0^inf dx x * (x^2 + a) / (x^2 + a) ... wait:
    Substitute x = beta * sqrt(k^2 - a), so k^2 = a + x^2/beta^2, dk^2 (k^2 - a) = 2 x^3 / beta^4 dx!
    Integrand = (2 / beta^4) * x^3 * F(a + x^2/beta^2; r) * J_0(x).
    Integrate over segments [0, j_1], [j_1, j_2], ... with Wynn epsilon / Euler-type Levin acceleration!
    """
    b2 = beta * beta
    b4 = b2 * b2
    def ig(x):
        return (2.0 / b4) * x**3 * mmp_F_of_k2(a + x*x/b2, r)
    # Split at threshold x = 0 (since a >= (1+r)^2 always above threshold!)
    # First segment: handle large scale separation a*b2 << 1 using log subst u = ln(x) inside [0, j_1]!
    def ig_u(u):
        x = math.exp(u)
        return x * (2.0 / b4) * x**3 * mmp_F_of_k2(a + x*x/b2, r) * special.j0(x)
    # Start u at ln(0.01 * beta * sqrt(a)) where x^2/b2 = 1e-4 a
    u0 = math.log(1e-4 * beta * math.sqrt(a))
    u1 = math.log(J0_ZEROS[0])
    s_terms = []
    # Capture [0, e^{u0}] linearly
    x0 = math.exp(u0)
    t0, _ = integrate.quad(lambda x: ig(x) * special.j0(x), 0.0, x0, epsabs=0, epsrel=1e-10, limit=100)
    t0b, _ = integrate.quad(ig_u, u0, u1, epsabs=0, epsrel=1e-10, limit=200)
    s_terms.append(t0 + t0b)
    # Alternating intervals between zeros of J_0
    for n in range(len(J0_ZEROS) - 1):
        xa, xb = J0_ZEROS[n], J0_ZEROS[n+1]
        tn, _ = integrate.quad(lambda x: ig(x) * special.j0(x), xa, xb, epsabs=0, epsrel=1e-10, limit=100)
        s_terms.append(tn)
    # Apply repeated averaging (Euler transform) on tail for super-fast convergence!
    # Keep first 12 terms direct, Euler-transform the remaining alternating terms:
    K = 12
    base = sum(s_terms[:K])
    tail = np.array(s_terms[K:], dtype=np.float64)
    # Repeated binomial averaging (van Wijngaarden / Euler)
    acc = 0.0
    m = len(tail)
    row = tail.copy()
    acc = 0.5 * row[0]
    for k in range(1, min(m, 25)):
        row = 0.5 * (row[:-1] + row[1:])
        acc += (0.5) * row[0]  # wait: Euler transform of alternating sum sum (-1)^j a_j = sum_{k=0} (Delta^k a_0)/2^{k+1}
    # Redo properly using exact Euler transform on magnitudes:
    # sum_{n=0}^{M-1} t_n where t_n alternates: let a_n = (-1)^n t_n
    a_seq = np.array([((-1)**n) * tail[n] for n in range(len(tail))])
    # If not strictly alternating, just return direct partial sum!
    if np.all(a_seq > 0) or np.all(a_seq < 0):
        # Euler summation of sum (-1)^n a_n
        cur = a_seq[:30].copy()
        esum = 0.0
        pow2 = 0.5
        for k in range(len(cur)):
            esum += pow2 * cur[0]
            pow2 *= 0.5
            if len(cur) == 1:
                break
            cur = cur[:-1] - cur[1:]
        return base + esum
    return base + np.sum(tail)

def compute_bT_channel(b, r, channel='q', mode='had', n_gl=32):
    pref = 1.0 / (16.0 * math.pi**2)
    sign = 1.0 if channel == 'q' else -1.0
    xs, ws = np.polynomial.legendre.leggauss(n_gl)
    zs = 0.5 * (xs + 1.0)
    wz = 0.5 * ws
    total = 0.0
    for z, w in zip(zs, wz):
        a = kmin2_q(z, r) if channel == 'q' else kmin2_pi(z, r)
        if mode == 'had':
            beta = b * math.sqrt(z * (1.0 - z))
        else:
            beta = b * math.sqrt((1.0 - z) / z)
        total += w * z * (1.0 - z) * compute_bT_inner(a, beta, r)
    return sign * pref * total

# Analytic small-b_had asymptotic formula:
# Replace Lambda by b_0 / b_had where b_0 = 2 e^{-gamma_E}!
# Exact Mellin transform: int_0^inf dx x^{1-2eps} J_0(x) = 2^{1-2eps} Gamma(1-eps)/Gamma(eps)
# So int_a^inf dk^2 (k^2 - a) F_as(k^2) J_0(beta sqrt(k^2 - a)) has the EXACT same expansion as outer dim-reg with mu -> b_0/beta_0,
# Wait: compare Mellin transform of J_0(x) vs Theta(1 - x):
#   M_Theta(eps) = int_0^1 x^{1-2eps} dx = 1 / (2(1-eps)) -> for k^2 = a + x^2/b^2: int_0^{b Lambda} (2 x^{1-2eps}/b^2) dx = Lambda^{2-2eps}/(1-eps)
#   M_J0(eps)    = int_0^inf 2 x^{-1-2eps} J_0(x) dx = 2^{-2eps} Gamma(-eps)/Gamma(1+eps) = -(1/eps) * (2^{-2eps}) * Gamma(1-eps)/Gamma(1+eps)
#   With Lambda_b = b_0 / b = 2 e^{-gamma_E} / b:
#     (b/2)^{2eps} * e^{2 eps gamma_E} * Gamma(1-eps)/Gamma(1+eps) = 1 + (2/3) zeta(3) eps^3 + O(eps^5)!!
#   HOLD ON! NO pi^2/6 shift at O(eps^2)!!
#   CHECK: ln(Gamma(1-eps)/Gamma(1+eps)) = 2 gamma_E eps + (2/3) zeta(3) eps^3 + ...
#   Therefore, in coordinate-space b_had-regularization with L_b = ln(b_0^2 / (b_had^2 m^2)):
#     2m ST_{q/q}(b_had) = lead * [ L_b^2 + (7/3) L_b + c_0(r) ] + O(b_had^2 m^2 ln^2(b_had m))
#   EXACTLY THE SAME c_1 = 7/3 AND c_0(r) AS |P_{h,perp}| < b_0/b_had (to ALL orders in ln, zero pi^2/6 shift)!
#   Wait: check that! d/d(eps) [e^{2 gamma_E eps} Gamma(1-eps)/Gamma(1+eps)] at eps=0 is 0, AND d^2/d(eps)^2 at eps=0 is 0!!
#   Let's check Numerically RIGHT NOW!!
b0 = 2.0 * math.exp(-float(mp.euler))
print(f"b_0 = 2 e^{{-gamma_E}} = {b0:.12f}")
print(f"{'b_had*m':>10} {'2m ST_q (had)':>18} {'m_pi ST_pi (had)':>18} {'Sum (had)':>13} {'Asymp(b0/b)':>18} {'Diff':>13} {'Sum (CSS b_T)':>15}")
bT_table = []
for b in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005]:
    vq_h = compute_bT_channel(b, 0.35, 'q', 'had', n_gl=32)
    vp_h = compute_bT_channel(b, 0.35, 'pi', 'had', n_gl=32)
    vq_c = compute_bT_channel(b, 0.35, 'q', 'css', n_gl=40)
    vp_c = compute_bT_channel(b, 0.35, 'pi', 'css', n_gl=40)
    Lb = math.log((b0 / b)**2)
    vas = lead * (Lb * Lb + c1 * Lb + c0)
    print(f"{b:10.4f} {vq_h:18.10e} {vp_h:18.10e} {vq_h+vp_h:13.4e} {vas:18.10e} {vq_h-vas:13.4e} {vq_c+vp_c:+15.6e}")
    bT_table.append({"b_m": b, "ST_q_had": vq_h, "ST_pi_had": vp_h, "sum_had": vq_h+vp_h,
                     "asymp_b0_over_b": vas, "diff_had": vq_h-vas,
                     "ST_q_css": vq_c, "ST_pi_css": vp_c, "sum_css": vq_c+vp_c})
results["partA"]["bT_reg_r035"] = bT_table

# Convergence check in n_gl for b_CSS at b = 0.2 and b = 0.05 (also check r = 1.0!)
print("\n=== (iv-b) CSS b_T convergence check & r=1.0 comparison ===")
bT_conv = []
for r_c in [0.35, 1.0]:
    for b in [0.5, 0.2, 0.1, 0.05, 0.02]:
        s32 = compute_bT_channel(b, r_c, 'q', 'css', 32) + compute_bT_channel(b, r_c, 'pi', 'css', 32)
        s64 = compute_bT_channel(b, r_c, 'q', 'css', 64) + compute_bT_channel(b, r_c, 'pi', 'css', 64)
        print(f"  r={r_c:.2f}, b={b:.3f}: sum_css(n=32)={s32:+.8e}, sum_css(n=64)={s64:+.8e}, diff={abs(s64-s32):.2e}, s64/b^2={s64/b**2:+.4e}")
        bT_conv.append({"r": r_c, "b_m": b, "sum_n32": s32, "sum_n64": s64, "diff": abs(s64-s32)})
results["partA"]["bT_css_convergence"] = bT_conv

# Also verify analytic c0 comparison for ALL r values in asymp_params
results["partA"]["asymp_params"] = asymp_params

# Check exact r-dependence of c_0(r) at r = 0.35, 1.0, 1.7 with Lambda = 10000
print("\n=== (i-b) Verify exact c_0(r) for r = 0.35, 1.0, 1.7 at Lam/m = 10000 ===")
for r_val in [0.35, 1.0, 1.7]:
    p = asymp_params[str(round(r_val, 4))]
    vq, _ = compute_I_channel_Ph_cutoff(10000.0, r_val, 'q')
    L = math.log(1e8)
    vas = p["lead"] * (L*L + p["c1"]*L + p["c0"])
    print(f"  r={r_val:.2f}: num={vq:.12e}, asymp={vas:.12e}, rel_diff={(vq-vas)/vq:.3e}")

with open("submission/PC-015889/partA_results.json", "w") as f:
    json.dump(results, f, indent=2)
print("\nSaved submission/PC-015889/partA_results.json")
