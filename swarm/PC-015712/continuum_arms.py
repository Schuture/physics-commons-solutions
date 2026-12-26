#!/usr/bin/env python3
"""Exact continuum elasticity energy of m-arm grain boundary scars on S^2.

Uses exact orthonormal associated Legendre polynomials P_bar_l^k(x) computed by
stable upward recurrence (no overflow up to L_max = 1000+), plus exact BNT
(2000) Green's function chi(beta) for discrete dislocations on S^2.
"""
import math
import numpy as np
from scipy.integrate import quad

theta_c = math.acos(5.0 / 6.0)
Nd_per_Ra = (math.pi / 3.0) * (math.sqrt(11.0) - 5.0 * theta_c)
print(f"theta_c = {theta_c:.8f} rad = {math.degrees(theta_c):.5f} deg")
print(f"Exact N_d / (R/a) = (pi/3)*(sqrt(11) - 5*acos(5/6)) = {Nd_per_Ra:.8f}")
val, err = quad(lambda t: 2.0 * math.pi * (math.cos(t) - 5.0 / 6.0), 0.0, theta_c)
print(f"Quad check = {val:.8f} (err {err:.2e})")


def p_bar_all_l_for_k(k, L_max, x):
    """Compute orthonormal P_bar_l^k(x) for l = k..L_max at vector x in [-1, 1],
    satisfying int_{-1}^1 [P_bar_l^k(x)]^2 dx = 1."""
    # Start at l=k: P_bar_k^k(x) = sqrt((2k+1)/2 * (2k)! / (4^k (k!)^2)) * (1-x^2)^(k/2)
    # Using recurrence: c_0 = sqrt(1/2), c_j = c_{j-1} * sqrt((2j+1)/(2j))
    log_c = -0.5 * math.log(2.0)
    for j in range(1, k + 1):
        log_c += 0.5 * (math.log(2 * j + 1) - math.log(2 * j))
    # Avoid underflow of (1-x^2)^(k/2) via log? At k=200, x=0.833 => 1-x^2=0.305, 0.305^100 ~ 1e-52 (safe!)
    s = np.sqrt(np.maximum(0.0, 1.0 - x * x))
    p_kk = np.exp(log_c + k * np.log(np.maximum(s, 1e-300)))
    # Upward recurrence:
    # a_l = sqrt((4 l^2 - 1) / (l^2 - k^2))
    # b_l = sqrt(((2l+1)(l-1-k)(l-1+k)) / ((2l-3)(l-k)(l+k)))
    # P_bar_l^k = a_l * x * P_bar_{l-1}^k - b_l * P_bar_{l-2}^k
    p_prev2 = np.zeros_like(x)
    p_prev1 = p_kk
    yield k, p_prev1
    if L_max >= k + 1:
        p_curr = math.sqrt(2 * k + 3) * x * p_prev1
        yield k + 1, p_curr
        p_prev2, p_prev1 = p_prev1, p_curr
    for l in range(k + 2, L_max + 1):
        al = math.sqrt((4.0 * l * l - 1.0) / (l * l - k * k))
        bl = math.sqrt(((2.0 * l + 1.0) * (l - 1 - k) * (l - 1 + k)) /
                       ((2.0 * l - 3.0) * (l - k) * (l + k)))
        p_curr = al * x * p_prev1 - bl * p_prev2
        yield l, p_curr
        p_prev2, p_prev1 = p_prev1, p_curr


def compute_multipole_energy(m, theta_cut=theta_c, L_max=200, ng=None):
    """Exact E_mp(m) / (Y R^2 / 2) for single cell of radius theta_cut with m radial arms,
    relative to the axisymmetric disk (m -> inf).
    Recall: Y_l^k(theta, phi) = (1/sqrt(2*pi)) * P_bar_l^k(cos theta) * exp(i k phi).
    For rho_arms * R^2 = (2*pi/m) * 1_{theta < theta_cut} * sum_{j=0}^{m-1} delta(phi - phi_j):
      Q_{l, pm} = sqrt(2*pi) * int_{cos(theta_cut)}^1 P_bar_l^{pm}(x) dx.
    Summing +/- p gives factor 2:
      E_mp / (Y R^2 / 2) = 4*pi * sum_{p>=1} sum_{l>=pm}^{L_max} [I_{l,pm}]^2 / (l(l+1))^2.
    """
    x0 = math.cos(theta_cut)
    if ng is None:
        ng = max(300, 2 * L_max + 50)
    xi, wi = np.polynomial.legendre.leggauss(ng)
    x = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
    w = 0.5 * (1.0 - x0) * wi

    total = 0.0
    by_p = {}
    p_max = L_max // m
    for p in range(1, p_max + 1):
        k = p * m
        ep = 0.0
        for l, Plk in p_bar_all_l_for_k(k, L_max, x):
            Ilk = float(np.dot(w, Plk))
            ep += 4.0 * math.pi * (Ilk * Ilk) / ((l * (l + 1)) ** 2)
        by_p[p] = ep
        total += ep
    return total, by_p


def compute_disk_k0_energy(theta_cut=theta_c, L_max=200):
    """Exact energy E(m=inf) / (Y R^2 / 2) of a single uniform disk of charge +1/R^2
    on theta < theta_cut (total charge +pi/3), minus background -1/R^2 on S^2 (total -4pi).
    Wait: for single cell, compare against 12 disks on icosahedron!"""
    x0 = math.cos(theta_cut)
    ng = max(300, 2 * L_max + 50)
    xi, wi = np.polynomial.legendre.leggauss(ng)
    x = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
    w = 0.5 * (1.0 - x0) * wi
    total = 0.0
    for l, Pl0 in p_bar_all_l_for_k(0, L_max, x):
        if l == 0:
            continue
        Il0 = float(np.dot(w, Pl0))
        total += 2.0 * math.pi * (Il0 * Il0) / ((l * (l + 1)) ** 2)
    return total


print("\n=== Single-cell inter-arm multipole energy E_mp(m) / (Y R^2 / 2) (theta_c = acos(5/6)) ===")
disk_k0 = compute_disk_k0_energy(theta_c, L_max=250)
print(f"  Single uniform disk k=0 energy (vs uniform -1/12 sphere): {disk_k0:.6e}")
vals = []
for m in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16]:
    e150, bp = compute_multipole_energy(m, theta_c, L_max=150)
    e300, _ = compute_multipole_energy(m, theta_c, L_max=300)
    vals.append((m, e300))
    print(f"  m={m:2d}: E_mp(L=150)={e150:.8e}, E_mp(L=300)={e300:.8e}, m^2*E={m**2*e300:.6e}, m^3*E={m**3*e300:.6e}, m^4*E={m**4*e300:.6e}")

ms = np.array([v[0] for v in vals if v[0] >= 3], dtype=float)
es = np.array([v[1] for v in vals if v[0] >= 3], dtype=float)
slope, intercept = np.polyfit(np.log(ms), np.log(es), 1)
print(f"  Log-log slope E_mp(m) ~ m^{slope:.5f} (for m=3..16), prefactor C_mp = {math.exp(intercept):.6e}")

# Verify UV convergence!
print("\n=== UV convergence check: E_mp(m) vs L_max ===")
for m in [1, 2, 3, 5, 10]:
    es_L = [compute_multipole_energy(m, theta_c, L_max=L)[0] for L in [40, 80, 160, 320]]
    print(f"  m={m:2d}: L=[40,80,160,320] -> {[f'{e:.8e}' for e in es_L]}")

# Verify Read-Shockley finite-spacing self-energy coefficient for m arms!
# Read-Shockley finite-spacing self-energy per dislocation (verified exact vs Hirth & Lothe Eq. 19-49
# in discrete_bnt_arms.py):
#   E_per_disl = (Y a^2 / (8*pi)) * [ln(l / (2*pi*r_0)) + 1]
# Integrating over m arms with l(r) = (m*a) / (2*pi*(cos(r/R) - 5/6)):
#   E_RS(m) = (Y a^2 / (8*pi)) * (R/a) * [ Nd_per_Ra * ln(m) + I_const + Nd_per_Ra ] + E_core_tot
# Divide by (Y R^2 / 2) to compare directly with single-cell E_mp(m):
#   E_RS(m) / (Y R^2 / 2) = (a/R) * (1 / (4*pi)) * (Nd_per_Ra * ln(m) + I_const + Nd_per_Ra)
# (NOTE: earlier draft used 1/(2*pi) before verifying against Hirth & Lothe Eq. 19-49; fixed to 1/(4*pi)!)
I_const, _ = quad(lambda t: 2.0 * math.pi * (math.cos(t) - 5.0 / 6.0) *
                  math.log(1.0 / (2.0 * math.pi * (math.cos(t) - 5.0 / 6.0))), 0.0, theta_c)
c_RS_ln = Nd_per_Ra / (4.0 * math.pi)
print(f"\n=== Exact Read-Shockley finite-spacing term (in units of Y R^2 / 2) ===")
print(f"  E_RS(m) / (Y R^2 / 2) = (a/R) * [{c_RS_ln:.8f} * ln(m) + {(I_const + Nd_per_Ra)/(4*math.pi):.8f} + 2*Nd_per_Ra*E_d'] ")
print(f"  (with Nd_per_Ra = {Nd_per_Ra:.6f}, I_const/(2*pi) = {I_const/(2*math.pi):.6f})")
print(f"  Note: total scar energy = 12 * (Y R^2 / 2) * [E_mp(m) + (a/R)*c_RS_ln*ln(m) + const]")

# Predict crossover R_c(m -> m+1) / a and N_c(m -> m+1) from SINGLE-CELL continuum balance!
print("\n=== Single-cell analytic crossover R_c/a and N_c (m -> m') where E_mp(m)+c_RS_ln*(a/R)*ln(m) crosses ===")
E_mp_dict = {m: compute_multipole_energy(m, theta_c, L_max=300)[0] for m in range(1, 11)}
for m1, m2 in [(1, 2), (2, 3), (3, 4), (3, 5), (4, 5), (5, 6), (5, 8)]:
    dE = E_mp_dict[m1] - E_mp_dict[m2]
    dln = c_RS_ln * math.log(m2 / m1)
    Ra_c = dln / dE
    N_c = (8.0 * math.pi / math.sqrt(3.0)) * Ra_c**2
    print(f"  m={m1} -> m={m2}: dE_mp={dE:.6e}, dRS={dln:.6e}*(a/R) => R_c/a = {Ra_c:.2f}, N_c = {N_c:.0f}")

# Check continuous optimal m*(R/a) for R/a = 5..100
print("\n=== Single-cell optimal discrete m*(N) across N=500..100000 ===")
for N in [500, 1000, 2000, 4352, 5792, 9912, 20000, 50000, 100000]:
    Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
    best_m = min(range(1, 11), key=lambda m: E_mp_dict[m] + (c_RS_ln / Ra) * math.log(m))
    vals_str = " ".join(f"{m}:{(E_mp_dict[m] + (c_RS_ln/Ra)*math.log(m)):.2e}" for m in [1,2,3,4,5,6])
    print(f"  N={N:6d} (R/a={Ra:5.2f}): m*={best_m} | {vals_str}")

# Check BNT (2000) vs Garcia-Aguilar (2020) normalization factor!
def chi_bnt(beta):
    u = 0.5 * (1.0 - math.cos(beta))
    if u <= 0.0:
        return 1.0
    if u >= 1.0:
        return 1.0 - math.pi**2 / 6.0
    def li2_small(z):
        s, zk = 0.0, z
        for n in range(1, 300):
            t = zk / (n * n)
            s += t
            if t < 1e-16:
                break
            zk *= z
        return s
    if u <= 0.5:
        return 1.0 - math.log(u) * math.log(1.0 - u) - li2_small(u)
    return 1.0 - math.pi**2 / 6.0 + li2_small(1.0 - u)

thY = math.acos(1.0 / math.sqrt(5.0))
s_ico = 12.0 * (chi_bnt(0.0) + 5.0 * chi_bnt(thY) + 5.0 * chi_bnt(math.pi - thY) + chi_bnt(math.pi))
print(f"\n=== Normalization check: 12 icosahedral disclinations ===")
print(f"  Exact BNT Eq.(29): E/(Y R^2) = (pi/72)*s_ico = {(math.pi/72.0)*s_ico:.8f}")
print(f"  So E/(Y R^2 / 2) = (pi/36)*s_ico = {(math.pi/36.0)*s_ico:.8f} (note 2002.02446 Table I prints c0 = 0.1031 ~ 2x)")
print(f"  Check BNT a1(gamma=1) for 12 disclinations: eta(1)=0.245065, theta(1)=-3.9210")
d_a1 = 8.0 * 0.245065 / ((4.0 * math.pi)**1.5) * ((math.pi / 72.0) * s_ico)
print(f"  1.1061026 - delta_a1(1) = {1.1061026 - d_a1:.6f} (cf. BCNT 2002 Table I a1(1) = 1.10494! delta_a1 = {d_a1:.6f})")
