#!/usr/bin/env python3
"""Sharp-wall calculations for the symmetric dual-gated 2DEG.

Numerical checks of the threshold, curvature coefficient, stripe
asymptote, circular disk trial energies, wall-slope and susceptibility
models. Pattern comparisons are restricted to the families tested.
"""
from functools import lru_cache
import json
import math
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special

from radial_kernel import v_sc_real

mp.mp.dps = 30

I0_EXACT = float(7 * mp.zeta(3) / (mp.pi ** 2))
I2_EXACT = float(93 * mp.zeta(5) / (8 * mp.pi ** 4))


def stripe_e_el(Lp_d, x, Nmax=100000):
    """
    Approximate electrostatic energy density e_el / [d*(dn)^2] of sharp-wall stripes
    of period L_p (given as Lp_d = L_p/d) and area fraction x, using Parseval
    subtraction:
      e_el / [d*(dn)^2] = pi*x*(1-x) - (2/pi) sum_{n>=1} (1 - tanh(a*n)/(a*n)) sin^2(pi*n*x)/n^2
    where a = 2*pi/Lp_d.
    """
    alpha = 2.0 * math.pi / Lp_d
    n = np.arange(1, Nmax + 1, dtype=np.float64)
    an = alpha * n
    th = np.where(an < 35.0, np.tanh(an), 1.0)
    s2 = np.sin(np.pi * n * x) ** 2
    corr = (2.0 / np.pi) * np.sum((1.0 - th / an) * s2 / (n ** 2))
    # Analytic tail estimate for n > Nmax: <sin^2> = 1/2, tanh ~ 1
    # sum_{n>Nmax} (1/2) * (1/n^2 - 1/(alpha*n^3))
    tail = (2.0 / np.pi) * 0.5 * (1.0 / (Nmax + 0.5) - 1.0 / (2.0 * alpha * (Nmax + 0.5) ** 2))
    return math.pi * x * (1.0 - x) - corr - tail


def stripe_poisson_pred(Lp_d, x, Kmax=20, Rmax=80):
    """Exact Poisson-summation prediction for effective negative wall tension sigma_eff/(d^2 dn^2)."""
    r = np.arange(0, Rmax, dtype=np.float64)
    c = (r + 0.5) * math.pi

    def g(y):
        return math.pi * float(np.sum(np.exp(-np.minimum(c * y, 700.0)) / (c ** 3)))

    s1 = sum(g(abs(m + x) * Lp_d) for m in range(-Kmax, Kmax + 1))
    s2 = 2.0 * sum(g(k * Lp_d) for k in range(1, Kmax + 1))
    return I0_EXACT - (s1 - s2)


@lru_cache(None)
def make_reciprocal_shells(lattice, Mmax):
    """
    Return unique reciprocal-lattice norms G (in units of 1/a, where a is lattice constant
    for square and triangular lattices) and their multiplicities, for |m1|, |m2| <= Mmax.
    For square: unit cell area A = a^2, b1 = 2pi(1,0)/a, b2 = 2pi(0,1)/a.
    For triangular: A = (sqrt(3)/2) a^2, b1 = (2pi/a)(1, -1/sqrt(3)), b2 = (2pi/a)(0, 2/sqrt(3)).
    """
    m = np.arange(-Mmax, Mmax + 1)
    m1, m2 = np.meshgrid(m, m, indexing="ij")
    m1 = m1.ravel()
    m2 = m2.ravel()
    nz = (m1 != 0) | (m2 != 0)
    m1 = m1[nz]
    m2 = m2[nz]
    if lattice not in ("triangular", "square"):
        raise ValueError(lattice)
    # Round to integer indices to group exact shells cleanly
    if lattice == "square":
        key = m1 ** 2 + m2 ** 2
        uniq, counts = np.unique(key, return_counts=True)
        norms = 2.0 * math.pi * np.sqrt(uniq.astype(np.float64))
    else:
        key = 3 * m1 ** 2 + (2 * m2 - m1) ** 2
        uniq, counts = np.unique(key, return_counts=True)
        norms = (2.0 * math.pi / math.sqrt(3.0)) * np.sqrt(uniq.astype(np.float64))
    return norms, counts.astype(np.float64)


# Precompute generous shells (sorted up to G*a cutoff)
_TRI_G, _TRI_MULT = make_reciprocal_shells("triangular", 120)
_SQ_G, _SQ_MULT = make_reciprocal_shells("square", 120)
# Trim to circular cutoff equal to inscribed circle (guaranteed complete shells!)
_tri_cut = 120 * 2.0 * math.pi
_tri_mask = _TRI_G <= _tri_cut
_TRI_G, _TRI_MULT = _TRI_G[_tri_mask], _TRI_MULT[_tri_mask]

_sq_cut = 120 * 2.0 * math.pi
_sq_mask = _SQ_G <= _sq_cut
_SQ_G, _SQ_MULT = _SQ_G[_sq_mask], _SQ_MULT[_sq_mask]


def bubble_geometry(lattice, a_d, x):
    """Return (R/d, perimeter_per_area * d) for circular bubbles of area fraction x."""
    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    # pi * R^2 = x * A_cell = x * area_coeff * a^2
    R_d = a_d * math.sqrt(x * area_coeff / math.pi)
    perim_d = (2.0 * math.pi * R_d) / (area_coeff * a_d ** 2)
    return R_d, perim_d


def bubble_e_el(lattice, a_d, x, G_cut_factor=1.0):
    """
    Approximate electrostatic energy density e_el / [d*(dn)^2] of circular bubbles
    of area fraction x on a triangular or square Bravais lattice of spacing a/d = a_d.
    Uses exact Parseval subtraction plus analytic asymptotic tail for G > G_cut.
    """
    G_arr, mult_arr = (_TRI_G, _TRI_MULT) if lattice == "triangular" else (_SQ_G, _SQ_MULT)
    G_max_a = (120 * 2.0 * math.pi) * G_cut_factor
    mask = G_arr <= G_max_a
    ga = G_arr[mask]
    mult = mult_arr[mask]

    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    # Use minority geometry for numerical stability? Actually identity holds for any x in (0,1).
    R_a = math.sqrt(x * area_coeff / math.pi)
    gd = ga / a_d
    gr = ga * R_a
    th = np.where(gd < 35.0, np.tanh(gd), 1.0)
    f_screen = 1.0 - th / gd
    j1_over_gr = special.j1(gr) / gr
    s = np.sum(mult * f_screen * (j1_over_gr ** 2))

    # Original Parseval reference. For a circular cutoff use the reciprocal
    # point density A/(2*pi)^2 and the averaged asymptote J1(z)^2 ~ 1/(pi*z).
    tail = (area_coeff / (2.0 * (math.pi ** 2) * (R_a ** 3))) * (
        1.0 / G_max_a - a_d / (2.0 * G_max_a ** 2)
    )
    return math.pi * x * (1.0 - x) - 4.0 * math.pi * x ** 2 * (s + tail)


def bubble_e_el_direct(lattice, a_d, x, Mmax):
    """Unaccelerated direct sum (for convergence table comparison)."""
    G_arr, mult_arr = make_reciprocal_shells(lattice, Mmax)
    cut = Mmax * 2.0 * math.pi
    mask = G_arr <= cut
    ga, mult = G_arr[mask], mult_arr[mask]
    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    R_a = math.sqrt(x * area_coeff / math.pi)
    gd = ga / a_d
    gr = ga * R_a
    th = np.where(gd < 35.0, np.tanh(gd), 1.0)
    j1_over_gr = special.j1(gr) / gr
    return 4.0 * math.pi * x ** 2 * float(np.sum(mult * (th / gd) * (j1_over_gr ** 2)))


def bubble_e_el_parseval_notail(lattice, a_d, x, Mmax):
    """Parseval-subtracted sum without tail (for convergence table)."""
    G_arr, mult_arr = make_reciprocal_shells(lattice, Mmax)
    cut = Mmax * 2.0 * math.pi
    mask = G_arr <= cut
    ga, mult = G_arr[mask], mult_arr[mask]
    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    R_a = math.sqrt(x * area_coeff / math.pi)
    gd = ga / a_d
    gr = ga * R_a
    th = np.where(gd < 35.0, np.tanh(gd), 1.0)
    j1_over_gr = special.j1(gr) / gr
    return math.pi * x * (1.0 - x) - 4.0 * math.pi * x ** 2 * float(
        np.sum(mult * (1.0 - th / gd) * (j1_over_gr ** 2))
    )


@lru_cache(None)
def coulomb_series(x):
    """S3=sum_{n>=1} sin^2(pi*n*x)/n^3."""
    return float((mp.zeta(3)-mp.re(mp.polylog(3,mp.exp(2j*mp.pi*x))))/2)


def stripe_difference(L, x, sigma):
    """Excess in units d*(dn)^2. L is measured in d."""
    if L < 5.:
        # Separate the Coulomb tail. 1-tanh(2*pi*n/L) decays rapidly.
        a = 2.*math.pi/L
        n = np.arange(1, math.ceil(22/a)+1)
        correction = np.sum((1-np.tanh(a*n))*np.sin(np.pi*n*x)**2/n**3)
        return (L/math.pi**2)*(coulomb_series(x)-correction) + 2*sigma/L - math.pi*x*(1-x)
    # Eq. (5), with the image index summed geometrically. Avoid subtracting
    # two near-equal bulk energies in the limit of large periods.
    num = math.ceil(42/(math.pi*L*min(x,1-x))) + 1
    c = math.pi*(np.arange(num)+.5)
    z = c*L
    rep = np.exp(-x*z) + np.exp(-(1-x)*z) - 2*np.exp(-z)
    H = math.pi*np.sum(rep / (c**3 * (-np.expm1(-z))))
    return 2*(sigma-I0_EXACT+H)/L


def optimize_stripe(sigma_t, x):
    """Minimize over the period, including the macroscopic reference."""
    if sigma_t >= I0_EXACT:
        return 0., math.inf
    def obj(log_Lp):
        return stripe_difference(math.exp(log_Lp), x, sigma_t)
    grid = np.linspace(math.log(.01), math.log(max(200., 50./min(x,1-x))), 180)
    imin = int(np.argmin([obj(g) for g in grid]))
    lo = grid[max(0, imin-2)]
    hi = grid[min(len(grid)-1, imin+2)]
    res = optimize.minimize_scalar(obj, bounds=(lo,hi), method="bounded", options={"xatol":1e-10})
    if not res.success or res.fun >= 0.:
        raise RuntimeError("stripe search did not resolve a negative minimum")
    return float(res.fun), math.exp(res.x)


@lru_cache(None)
def bubble_weights(lattice, x, M):
    """Direct Eq. (6) plus averaged large-G tail, for use in minimization.

    In a units, gr=ga*R_a. The omitted sum is represented by the integral
    with reciprocal density area_coeff/(2*pi)^2 and J1(gr)^2 ~ 1/(pi*gr).
    This version only models an O(M^-2) tail, unlike Parseval subtraction.
    """
    ga, mult = make_reciprocal_shells(lattice, M)
    cut = M*2*math.pi
    keep = ga <= cut
    ga, mult = ga[keep], mult[keep]
    ac = math.sqrt(3.)/2 if lattice == 'triangular' else 1.
    ra = math.sqrt(x*ac/math.pi)
    gr = ga*ra
    coeff = 4*math.pi*x*x*mult*(special.j1(gr)/gr)**2/ga
    tail = x*x*ac/(math.pi*ra**3 * cut**2)
    return ga, coeff, float(coeff.sum()+tail)


def bubble_direct_tail(lattice, a_d, x, M):
    ga, coeff, unscreened = bubble_weights(lattice, x, M)
    # Only small reciprocal radii need a finite-d correction.
    count = np.searchsorted(ga, 22*a_d)
    corr = float(coeff[:count] @ (1-np.tanh(ga[:count]/a_d)))
    return a_d * (unscreened-corr)


def optimize_bubble(lattice, sigma_t, x, M=240):
    """Compare finite circular-disk cells to the macroscopic reference."""
    if sigma_t >= I0_EXACT:
        return 0., math.inf, math.inf
    def obj(log_a):
        a_d = math.exp(log_a)
        _, perim_d = bubble_geometry(lattice, a_d, x)
        return (bubble_direct_tail(lattice,a_d,x,M) - math.pi*x*(1.-x)) + perim_d*sigma_t
    # Values at unresolved very large spacings are sensitive to truncation.
    grid = np.linspace(math.log(.03), math.log(200.), 150)
    imin = int(np.argmin([obj(g) for g in grid]))
    lo = grid[max(0, imin-2)]
    hi = grid[min(len(grid)-1, imin+2)]
    res = optimize.minimize_scalar(obj, bounds=(lo,hi), method="bounded", options={"xatol":1e-9})
    if res.fun >= 0.:
        return 0., math.inf, math.inf
    a_opt = math.exp(res.x)
    R_opt, _ = bubble_geometry(lattice, a_opt, x)
    return float(res.fun), a_opt, R_opt


def sigma_c_wall_width(w_d, profile="tanh"):
    """
    Exact electrostatic line tension sigma_el(w/d) / [d^2 (dn)^2] for a single
    monotonic domain wall with normalized derivative phi_w(X) = dn'(X)/dn.
      - tanh profile: dn(X)/dn_0 = (1 + tanh(X/w))/2 => phi_hat(q) = (pi*q*w/2) / sinh(pi*q*w/2)
      - erf  profile: dn(X)/dn_0 = (1 + erf(X/w))/2  => phi_hat(q) = exp(-q^2*w^2/4)
    """
    def integrand(u):
        if u < 1e-4:
            base = 1.0 / 3.0 - 2.0 * u ** 2 / 15.0
        else:
            th = math.tanh(u) if u < 40.0 else 1.0
            base = (u - th) / (u ** 3)
        if w_d == 0.0:
            fw = 1.0
        elif profile == "tanh":
            z = 0.5 * math.pi * u * w_d
            if z < 1e-5:
                fw = 1.0 - z ** 2 / 6.0
            elif z > 350.0:
                fw = 0.0
            else:
                fw = z / math.sinh(z)
        elif profile == "erf":
            fw = math.exp(-0.25 * (u * w_d) ** 2)
        else:
            raise ValueError(profile)
        return base * (fw ** 2)

    val, _ = integrate.quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=300)
    return float(val)


def sigma_c_rpa_symmetric(lam):
    """
    Exact critical surface tension for symmetric compressibility chi_1 = chi_2 = chi >= 0,
    with lambda = q_TF * d = 2*pi*chi*d:
      sigma_c^RPA / [d^2 (dn_0)^2] = (1/(1+lam)) * int_0^inf (u - tanh u) / (u^2 (u + lam tanh u)) du.
    """
    def integrand(u):
        if u < 1e-4:
            th = u - u ** 3 / 3.0 + 2.0 * u ** 5 / 15.0
            num = u ** 3 / 3.0 - 2.0 * u ** 5 / 15.0
            return num / (u ** 2 * (u + lam * th))
        th = math.tanh(u) if u < 40.0 else 1.0
        return (u - th) / (u ** 2 * (u + lam * th))

    val, _ = integrate.quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=400)
    return float(val / (1.0 + lam))


def sigma_c_rpa_realspace_check(lam):
    """Cross-check sigma_c^RPA directly via real-space moment int_0^inf h^2 V_eff(h; lam) dh."""
    def V_eff(r):
        # V_eff(r) = int_0^inf q J0(qr) tanh(q)/(q + lam tanh(q)) dq
        # Subtract 1/(q+lam) whose Hankel transform is known analytically.
        def h(q):
            th = math.tanh(q) if q < 40.0 else 1.0
            return q * special.j0(q * r) * (th / (q + lam * th) - 1.0 / (q + lam))
        # Rapid decay for q > 10 (difference is O(e^{-2q}))
        v1, _ = integrate.quad(h, 0.0, 25.0, epsabs=1e-11, epsrel=1e-11, limit=400)
        if lam == 0.0:
            base = 1.0 / r
        else:
            lr = lam * r
            base = 1.0 / r - lam * (math.pi / 2.0) * (special.struve(0, lr) - special.y0(lr))
        return v1 + base

    val, _ = integrate.quad(lambda r: r ** 2 * V_eff(r), 0.0, 30.0, epsabs=1e-10, epsrel=1e-10, limit=200)
    return float(val)


def stripe_asymmetric_compressibility(Lp_d, x, lam1, lam2, M=800):
    """Finite-mode stripe calculation with unequal susceptibilities.

    In the orthonormal cosine basis, c encodes the unrelaxed contrast.
    Eliminate the constant mode of lambda(X) by its Schur complement S
    to enforce zero mean change of density. Solve (T^{-1}+S) phi=c for
    T_nn = tanh(q_n*d)/(q_n*d). Then the energy is pi*c^T*phi.
    This also allows a phase with vanishing compressibility.
    """
    n_idx = np.arange(1, M + 1, dtype=np.float64)
    alpha = 2.0 * math.pi / Lp_d
    an = alpha * n_idx
    t = np.where(an < 35.0, np.tanh(an), 1.0) / an
    # Fourier coeffs of delta(X) = 1_2(X) - x in psi_n = sqrt(2) cos(q_n X) basis:
    c_tilde = math.sqrt(2.0) * np.sin(math.pi * n_idx * x) / (math.pi * n_idx)

    # Compute f_k = (1/L_p) int_{-x Lp/2}^{x Lp/2} cos(2*pi*k*X/Lp) dX = sin(pi k x)/(pi k) (and x for k=0)
    k_max = 2 * M
    k = np.arange(0, k_max + 1, dtype=np.float64)
    fk = np.empty_like(k)
    fk[0] = x
    fk[1:] = np.sin(math.pi * k[1:] * x) / (math.pi * k[1:])

    dlam = lam2 - lam1
    # M_{00} = lam1 + dlam * x
    M00 = lam1 + dlam * x
    # M_{n0} = <sqrt(2) cos(q_n X) * lam(X)> = sqrt(2) * dlam * fk[n]
    Mn0 = math.sqrt(2.0) * dlam * fk[1:M + 1]
    # M_{nm} = lam1 delta_{nm} + dlam * <2 cos(q_n X) cos(q_m X) 1_2(X)>
    #        = lam1 delta_{nm} + dlam * (fk[|n-m|] + fk[n+m])
    ii = np.arange(1, M + 1)[:, None]
    jj = np.arange(1, M + 1)[None, :]
    Mmat = dlam * (fk[np.abs(ii - jj)] + fk[ii + jj])
    Mmat[np.arange(M), np.arange(M)] += lam1

    if M00 > 0.0:
        S = Mmat - np.outer(Mn0, Mn0) / M00
    else:
        S = np.zeros((M, M), dtype=np.float64)

    # Solve (I + diag(t) @ S) phi = t * c_tilde
    # Better symmetrize: let A = diag(t^{-1}) + S, A phi = c_tilde, F_min = pi * c_tilde^T phi!
    A = S.copy()
    A[np.arange(M), np.arange(M)] += 1.0 / t
    phi = np.linalg.solve(A, c_tilde)
    e_min = math.pi * float(np.dot(c_tilde, phi))
    # The bulk relaxation cost for contrast change u, divided by
    # pi*x*(1-x), is (1+u)^2 + (x/lam1+(1-x)/lam2)*u^2.
    if lam1 == 0.0 or lam2 == 0.0:
        e_mps = math.pi * x * (1.0 - x)
    else:
        e_mps = math.pi * x * (1.0 - x) * (x * lam2 + (1.0 - x) * lam1) / (lam1 * lam2 + x * lam2 + (1.0 - x) * lam1)
    return e_min, e_mps, (e_mps - e_min) * Lp_d / 2.0


def main():
    out = {}

    print("=== 1. Exact constants verification ===")
    I0_mom, _ = integrate.quad(
        lambda u: (u - math.tanh(u)) / u ** 3 if u > 1e-4 else 1.0 / 3.0 - 2.0 * u ** 2 / 15.0,
        0.0, np.inf, epsabs=2e-13, epsrel=2e-13, limit=300
    )
    I0_real, _ = integrate.quad(lambda h: h ** 2 * v_sc_real(h, 1.0), 0.0, 40.0, epsabs=2e-13, epsrel=2e-13, limit=300)
    I2_real, _ = integrate.quad(lambda h: h ** 4 * v_sc_real(h, 1.0) / 24.0, 0.0, 40.0, epsabs=2e-13, epsrel=2e-13, limit=300)
    print(f"I0 exact = {I0_EXACT:.15f}, mom = {I0_mom:.15f} (err {I0_mom-I0_EXACT:+.2e}), real = {I0_real:.15f} (err {I0_real-I0_EXACT:+.2e})")
    print(f"I2 exact = {I2_EXACT:.15f}, real = {I2_real:.15f} (err {I2_real-I2_EXACT:+.2e})")
    out["constants"] = {
        "I0_exact_formula": "7*zeta(3)/pi^2",
        "I0_exact": I0_EXACT,
        "I0_momentum_quad": I0_mom,
        "I0_realspace_quad": I0_real,
        "I2_exact_formula": "93*zeta(5)/(8*pi^4)",
        "I2_exact": I2_EXACT,
        "I2_realspace_quad": I2_real,
    }

    # Isolated bubble curvature convergence table
    bub_curv = []
    for R in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
        def integrand_b(h):
            t = h / (2.0 * R)
            tv = 4.0 * R ** 2 * (math.asin(t) + t * math.sqrt(1.0 - t ** 2)) if t < 1.0 else 2.0 * math.pi * R ** 2
            return h * v_sc_real(h, 1.0) * tv / (4.0 * R)
        pts = [2.0 * R] if 2.0 * R < 40.0 else []
        sr, _ = integrate.quad(integrand_b, 0.0, 40.0, points=pts, epsabs=1e-13, epsrel=1e-13, limit=300)
        sa = I0_EXACT - I2_EXACT / R ** 2
        bub_curv.append({"R_d": R, "sigma_eff": sr, "asympt_I0_minus_I2_R2": sa, "diff": sr - sa, "eff_c2": (I0_EXACT - sr) * R ** 2})
        print(f"  bubble R/d={R:4.1f}: sigma_eff={sr:.12f}, asympt={sa:.12f}, (I0-sr)*R^2={((I0_EXACT-sr)*R**2):.8f}")
    out["isolated_bubble_curvature"] = bub_curv

    print("\n=== 2. Convergence tables (stripes & bubbles) ===")
    stripe_conv = []
    for Lp_d, x in [(2.0, 0.5), (4.0, 0.25), (10.0, 0.5)]:
        ref = stripe_e_el(Lp_d, x, Nmax=500000)
        pred_eff = stripe_poisson_pred(Lp_d, x)
        e_poisson = math.pi * x * (1.0 - x) - 2.0 * pred_eff / Lp_d
        row = {"Lp_d": Lp_d, "x": x, "ref_N5e5": ref, "poisson_exact": e_poisson, "poisson_diff": ref - e_poisson, "cutoffs": []}
        for N in [10, 100, 1000, 10000, 100000]:
            en = stripe_e_el(Lp_d, x, Nmax=N)
            row["cutoffs"].append({"Nmax": N, "e_el": en, "err": en - e_poisson})
        stripe_conv.append(row)
        print(f"  stripe Lp/d={Lp_d}, x={x}: ref={ref:.13f}, poisson={e_poisson:.13f}, diff={ref-e_poisson:+.2e}, err(N=1e4)={row['cutoffs'][3]['err']:+.2e}")
    out["stripe_convergence"] = stripe_conv

    bubble_conv = []
    for lat in ["triangular", "square"]:
        for a_d, x in [(2.0, 0.2), (4.0, 0.3), (10.0, 0.25)]:
            ref = bubble_e_el(lat, a_d, x, G_cut_factor=1.0)
            row = {"lattice": lat, "a_d": a_d, "x": x, "ref_M120_tail": ref, "cutoffs": []}
            for M in [10, 20, 40, 80, 120]:
                ed = bubble_e_el_direct(lat, a_d, x, M)
                ep = bubble_e_el_parseval_notail(lat, a_d, x, M)
                row["cutoffs"].append({"Mmax": M, "direct": ed, "direct_err": ed - ref, "parseval_notail": ep, "parseval_err": ep - ref})
            bubble_conv.append(row)
            print(f"  {lat:10s} a/d={a_d}, x={x}: ref={ref:.12f}, M=40 direct_err={row['cutoffs'][2]['direct_err']:+.2e}, pars_err={row['cutoffs'][2]['parseval_err']:+.2e}, M=120 pars_err={row['cutoffs'][4]['parseval_err']:+.2e}")
    out["bubble_convergence"] = bubble_conv

    print("\n=== 3. Phase diagram in (sigma_tilde, x) ===")
    x_grid = [0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.22, 0.25, 0.28, 0.30, 0.32, 0.35, 0.40, 0.45, 0.50]
    pd_rows = []
    sb_boundary = []
    for x in x_grid:
        def diff_sb(sig, M=240):
            es, _ = optimize_stripe(sig, x)
            eb, _, _ = optimize_bubble("triangular", sig, x, M)
            return es - eb

        d_lo, d_hi = diff_sb(.005), diff_sb(.84)
        row = dict(x=x, low_difference=d_lo, high_difference=d_hi)
        if d_lo > 0 and d_hi < 0:
            sig_sb = float(optimize.brentq(diff_sb, .005, .84, xtol=1e-9))
            coarse = float(optimize.brentq(lambda v:diff_sb(v,120), .005, .84, xtol=1e-9))
            es_sb, Lp_sb = optimize_stripe(sig_sb, x)
            eb_sb, a_sb, R_sb = optimize_bubble("triangular", sig_sb, x)
            row.update(sigma_sb=sig_sb, sigma_sb_M120=coarse, de_mps=es_sb,
                       Lp_stripe=Lp_sb, a_tri=a_sb, R_tri=R_sb, difference=es_sb-eb_sb)
            print(f"  x={x:.2f}: sigma_sb={sig_sb:.7f}, M120={coarse:.7f}, L={Lp_sb:.3f}, a={a_sb:.3f}, R={R_sb:.3f}")
        else:
            row.update(sigma_sb=None, note="No bracket from these endpoints")
            print(f"  x={x:.2f}: endpoint differences {d_lo:+.4g}, {d_hi:+.4g}")
        sb_boundary.append(row)

    # Also test a few representative points across the full grid
    for x in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50]:
        for sig in [0.01, 0.05, 0.10, 0.20, 0.40, 0.60, 0.75, 0.82, 0.85, 0.86]:
            es, Lp_s = optimize_stripe(sig, x)
            et, at, Rt = optimize_bubble("triangular", sig, x)
            esq, asq, Rsq = optimize_bubble("square", sig, x)
            best = min([("MPS", 0.0), ("stripe", es), ("tri_bubble", et), ("sq_bubble", esq)], key=lambda p: p[1])[0]
            pd_rows.append({
                "x": x, "sigma_tilde": sig, "winner": best,
                "de_stripe": es, "Lp_stripe": Lp_s,
                "de_tri": et, "a_tri": at, "R_tri": Rt,
                "de_sq": esq, "a_sq": asq, "R_sq": Rsq,
            })
    out["stripe_bubble_boundary"] = sb_boundary
    out["phase_diagram_samples"] = pd_rows

    # Check exact near-sigma_c asymptotic scaling for stripes at x=0.5 and x=0.25
    near_sc = []
    for x in [0.5, 0.25]:
        for dsig in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4]:
            sig = I0_EXACT - dsig
            es, Lp_s = optimize_stripe(sig, x)
            # Leading analytic prediction from Poisson wall repulsion:
            # e_tot - e_MPS ~ (2/Lp) [ -dsig + (8/pi^2) (1 + delta_{x,1/2}) exp(-pi*min(x,1-x)*Lp/2) ]
            # Minimizing (1/Lp)(-dsig + A exp(-b Lp)) => (1 + b Lp) exp(-b Lp) = dsig / A
            w_min = min(x, 1.0 - x)
            b = 0.5 * math.pi * w_min
            A = (8.0 / (math.pi ** 2)) * (2.0 if abs(x - 0.5) < 1e-12 else 1.0)
            # Solve (1 + b*Lp)*exp(-b*Lp) = dsig/A
            if dsig < A:
                u = optimize.brentq(lambda y: (1.0 + y) * math.exp(-y) - dsig / A, 0.0, 40.0)
                Lp_asym = u / b
            else:
                Lp_asym = float("nan")
            near_sc.append({"x": x, "delta_sigma": dsig, "Lp_num": Lp_s, "Lp_asym": Lp_asym, "de_num": es})
            print(f"  near sigma_c x={x:.2f}, dsig={dsig:.0e}: Lp*={Lp_s:.5f}d, asym={Lp_asym:.5f}d, de={es:.4e}")
    out["near_sigma_c_scaling"] = near_sc

    # Check d -> infinity unscreened limit for fixed dn (rigid) and fixed dmu (charge-relaxed)
    print("\n=== 4. Unscreened d -> infinity limit recovery ===")
    unscr = []
    x = 0.5
    S3 = float(np.sum(np.sin(np.pi * np.arange(1, 200001) * x) ** 2 / np.arange(1, 200001) ** 3))
    # With fixed sigma_0 = 1.0, dn = 1.0, vary d -> sigma_tilde = 1/d^2 -> 0
    for d in [1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
        sig_t = 1.0 / (d ** 2)
        es_t, Lp_d = optimize_stripe(sig_t, x)
        Lp_opt = Lp_d * d
        Lp_unscr = math.pi * math.sqrt(2.0 * 1.0 / S3)
        e_unscr = 2.0 * math.sqrt(2.0 * S3 * 1.0) / math.pi
        e_tot = es_t * (d * 1.0) + math.pi * d * x * (1.0 - x)
        unscr.append({"d": d, "Lp_opt": Lp_opt, "Lp_unscr": Lp_unscr, "rel_Lp_err": (Lp_opt - Lp_unscr) / Lp_unscr, "e_tot": e_tot, "e_unscr": e_unscr, "rel_e_err": (e_tot - e_unscr) / e_unscr})
        print(f"  d={d:4.1f}: Lp*={Lp_opt:.8f} (unscr={Lp_unscr:.8f}, rel={((Lp_opt-Lp_unscr)/Lp_unscr):+.2e}), e_tot={e_tot:.8f} (unscr={e_unscr:.8f})")
    out["unscreened_limit_rigid"] = unscr

    print("\n=== 5. Finite domain-wall width reduction ===")
    ww = []
    for w_d in [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0]:
        st = sigma_c_wall_width(w_d, "tanh")
        se = sigma_c_wall_width(w_d, "erf")
        ww.append({"w_d": w_d, "sigma_tanh": st, "ratio_tanh": st / I0_EXACT, "sigma_erf": se, "ratio_erf": se / I0_EXACT})
        print(f"  w/d={w_d:4.2f}: tanh ratio={st/I0_EXACT:.6f}, erf ratio={se/I0_EXACT:.6f}")
    out["wall_width_reduction"] = ww

    print("\n=== 6. Finite compressibility (RPA exact symmetric & asymmetric) ===")
    rpa_sym = []
    for lam in [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 500.0, 1000.0, 1e4, 1e5]:
        sc_dn0 = sigma_c_rpa_symmetric(lam)
        sc_dnM = sc_dn0 * (1.0 + lam) ** 2
        sc_dmu = sc_dn0 * (lam ** 2) / (4.0 * math.pi ** 2) if lam > 0 else float("nan")
        r_check = sigma_c_rpa_realspace_check(lam) if lam in [0.0, 0.5, 1.0, 5.0, 10.0] else float("nan")
        c_log = (sc_dmu * (4.0 * math.pi ** 2) - math.log(lam)) if lam > 0 else float("nan")
        rpa_sym.append({
            "lambda": lam,
            "sigma_c_over_d2_dn0_2": sc_dn0,
            "sigma_c_over_d2_dnM_2": sc_dnM,
            "sigma_c_over_dmu_2": sc_dmu,
            "realspace_check": r_check if not math.isnan(r_check) else None,
            "log_offset": c_log if not math.isnan(c_log) else None,
        })
        chk = f", rs_diff={r_check - sc_dn0:+.2e}" if not math.isnan(r_check) else ""
        off = f", 4pi^2*sc/dmu^2 - ln(lam)={c_log:+.6f}" if not math.isnan(c_log) else ""
        print(f"  lam={lam:8.2f}: sc/(d^2 dn0^2)={sc_dn0:.8f}, sc/(d^2 dnM^2)={sc_dnM:.8f}{chk}{off}")
    out["rpa_symmetric"] = rpa_sym

    # Eq. (9). Subtract 1/u for u>1 to isolate the logarithm.
    def c_rpa_integrand(u):
        if u < 1e-4:
            return (1.0 / 3.0) - (u ** 2) / 45.0
        th = math.tanh(u) if u < 40.0 else 1.0
        if u < 1.0:
            return (u - th) / (u ** 2 * th)
        return (u - th - u * th) / (u ** 2 * th)
    c_rpa_val, _ = integrate.quad(c_rpa_integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=300)
    print(f"  Exact c_RPA integral = {c_rpa_val:.12f} (compare lam=1e5 offset = {rpa_sym[-1]['log_offset']:.12f})")
    out["c_RPA_exact"] = float(c_rpa_val)

    # Asymmetric compressibility check (chi_1 != chi_2)
    rpa_asym = []
    out["symmetric_stripe_check"] = []
    for lam in [0.0, 1.0, 5.0]:
        _, _, eff_m = stripe_asymmetric_compressibility(12.0, 0.5, lam, lam, M=600)
        ex = sigma_c_rpa_symmetric(lam)
        out["symmetric_stripe_check"].append(dict(lam=lam, gain=eff_m, exact=ex, error=eff_m-ex))
        print(f"  asym validation lam={lam}: eff_M600={eff_m:.10f}, exact_sym={ex:.10f}, diff={eff_m-ex:+.2e}")
    # Now test unequal compressibilities (e.g., FL more compressible than WC: lam1 > lam2)
    for (lam1, lam2) in [(0.0, 1.0), (0.0, 5.0), (0.5, 2.0), (1.0, 4.0), (1.0, 10.0), (2.0, 20.0), (5.0, 50.0)]:
        # Check convergence with Lp/d and M (use larger Lp/d for larger lam!)
        Lp_use = 20.0
        _, _, s400 = stripe_asymmetric_compressibility(Lp_use, 0.5, lam1, lam2, M=400)
        _, _, s800 = stripe_asymmetric_compressibility(Lp_use, 0.5, lam1, lam2, M=800)
        s_avg = sigma_c_rpa_symmetric(0.5 * (lam1 + lam2))
        s_harm = sigma_c_rpa_symmetric(2.0 * lam1 * lam2 / (lam1 + lam2)) if (lam1 + lam2) > 0 else float("nan")
        rpa_asym.append({
            "lam1": lam1, "lam2": lam2, "Lp_d": Lp_use,
            "sigma_c_M400": s400, "sigma_c_M800": s800,
            "sym_arith_mean": s_avg, "sym_harm_mean": s_harm,
        })
        print(f"  asym ({lam1:4.1f}, {lam2:4.1f}): M400={s400:.7f}, M800={s800:.7f}, sym(arith)={s_avg:.7f}, sym(harm)={s_harm:.7f}")
    out["rpa_asymmetric"] = rpa_asym

    # Trial energy per minority area in the isolated-disk limit.
    maxwell = []
    for sig in [0.1, 0.3, 0.5, 0.7, 0.8, 0.85, 0.8525568, 0.9]:
        es, Lp_s = optimize_stripe(sig, 0.5)
        et, at, Rt = optimize_bubble("triangular", sig, 0.5)
        de_best = min(es, et)
        if sig < I0_EXACT:
            def bub_iso(logR):
                R = math.exp(logR)
                def ib(h):
                    t = h / (2.0 * R)
                    tv = 4.0 * R ** 2 * (math.asin(t) + t * math.sqrt(1.0 - t ** 2)) if t < 1.0 else 2.0 * math.pi * R ** 2
                    return h * v_sc_real(h, 1.0) * tv / (4.0 * R)
                pts = [2.0 * R] if 2.0 * R < 40.0 else []
                seff, _ = integrate.quad(ib, 0.0, 40.0, points=pts, epsabs=1e-11, epsrel=1e-11, limit=200)
                return (2.0 / R) * (sig - seff)
            rb = optimize.minimize_scalar(bub_iso, bounds=(math.log(0.2), math.log(80.0)), method="bounded")
            mu_shift_iso = float(rb.fun)
            R_iso = float(math.exp(rb.x))
        else:
            mu_shift_iso = 0.0
            R_iso = float("inf")
        maxwell.append({
            "sigma_tilde": sig,
            "de_best_x05": de_best,
            "iso_bubble_slope_de_dx_at_0": mu_shift_iso,
            "R_iso_bubble_d": R_iso,
        })
        print(f"  Maxwell sig={sig:.7f}: de(x=0.5)={de_best:.5e}, iso-bubble d(de)/dx|_0={mu_shift_iso:.5e}, R_iso={R_iso:.3f}d")
    out["maxwell_isolated_bubble"] = maxwell

    target = Path(__file__).resolve().parent / "data" / "microemulsion_exact.json"
    target.parent.mkdir(exist_ok=True)
    with target.open("w") as f:
        def finite_json(x):
            if isinstance(x, dict):
                return {k: finite_json(v) for k, v in x.items()}
            if isinstance(x, list):
                return [finite_json(v) for v in x]
            return None if isinstance(x, float) and not math.isfinite(x) else x
        json.dump(finite_json(out), f, indent=2, allow_nan=False)
    print(f"\nSaved {target}")


if __name__ == "__main__":
    main()
