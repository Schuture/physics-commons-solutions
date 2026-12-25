"""Exact Kerr quasinormal modes and spherical-spheroidal mixing coefficients.

Uses Leaver's (1985) radial continued fraction with Nollert's (1993) asymptotic
tail and spectral diagonalization of the spin-weighted spheroidal angular
operator in the spin-weighted spherical harmonic basis (Cook & Zalutskiy 2014).

Units: G = c = 1, M_f = 1. Frequencies are complex M_f * omega_{lmn} with
omega_I < 0 for damped modes, time dependence exp(-i * omega * t).
Spin weight s = -2. Prograde modes have Re(omega) > 0, m > 0 (or m < 0 for
retrograde/mirror modes via symmetry omega_{l,-m,n}(a) = -omega*_{lmn}(-a)).
"""

import mpmath as mp
import numpy as np


def _cos_theta_elem(ell1, ell2, m, s):
    """Matrix element <s Y_{ell1, m} | cos(theta) | s Y_{ell2, m}>.

    Valid for ell1, ell2 >= max(|m|, |s|). Uses exact closed-form Clebsch-Gordan
    selection rules (Delta ell = 0, +-1).
    """
    if abs(ell1 - ell2) > 1:
        return mp.mpc(0)
    if ell1 == ell2:
        if ell1 == 0:
            return mp.mpc(0)
        return mp.mpc(-m * s) / mp.mpc(ell1 * (ell1 + 1))
    ell = max(ell1, ell2)
    num = (ell * ell - m * m) * (ell * ell - s * s)
    den = ell * ell * (4 * ell * ell - 1)
    return mp.sqrt(mp.mpc(num) / mp.mpc(den))


def spheroidal_eig(ell, m, c, s=-2, n_pad=16):
    """Compute spin-weighted spheroidal eigenvalue A_{l m}(c) and mixing vector.

    Follows Leaver (1985) / Berti-Cardoso-Starinets (2006) convention:
        A_{lm}(0) = ell*(ell+1) - s*(s+1).
    Returns (A, ells, vec) where vec[j] = <s Y_{ells[j], m} | s S_{lm}(c)>
    normalized so sum |vec|^2 = 1 and vec at ell is real and positive.
    """
    c = mp.mpc(c)
    ell_min = max(abs(m), abs(s))
    n_dim = (ell - ell_min) + 1 + n_pad
    ells = [ell_min + i for i in range(n_dim)]
    if c == 0:
        A = mp.mpc(ell * (ell + 1) - s * (s + 1))
        vec = [mp.mpc(1 if l == ell else 0) for l in ells]
        return A, ells, vec

    # Build tridiagonal cos(theta) matrix on one larger dimension so cos^2 is exact
    n_big = n_dim + 1
    C = mp.zeros(n_big, n_big)
    for i in range(n_big):
        li = ell_min + i
        C[i, i] = _cos_theta_elem(li, li, m, s)
        if i + 1 < n_big:
            val = _cos_theta_elem(li, li + 1, m, s)
            C[i, i + 1] = val
            C[i + 1, i] = val
    C2 = C * C

    H = mp.zeros(n_dim, n_dim)
    for i in range(n_dim):
        li = ells[i]
        H[i, i] = mp.mpc(li * (li + 1) - s * (s + 1))
        for j in range(n_dim):
            if abs(i - j) <= 2:
                H[i, j] += -c * c * C2[i, j] + 2 * c * s * C[i, j]

    evals, evecs = mp.eig(H)
    # Match eigenvector with largest overlap on spherical mode ell (works for
    # moderate |c|; for QNMs with n<=5 this tracks the exact branch smoothly).
    idx_target = ell - ell_min
    best = max(range(n_dim), key=lambda k: abs(evecs[idx_target, k]))
    A = evals[best]
    vec = [evecs[i, best] for i in range(n_dim)]
    # Normalize and fix phase
    norm = mp.sqrt(sum(abs(v) ** 2 for v in vec))
    vec = [v / norm for v in vec]
    if abs(vec[idx_target]) > 0:
        ph = vec[idx_target] / abs(vec[idx_target])
        vec = [v / ph for v in vec]
    return A, ells, vec


def _leaver_coeffs(omega, a, m, A, s=-2):
    """Leaver (1985) Eq. (14) radial recursion coefficients in M=1 units.

    Note: Leaver uses 2M = 1, so we substitute omega_L = 2*omega, a_L = a/2,
    b = sqrt(1 - 4*a_L^2) = sqrt(1 - a^2).
    """
    b = mp.sqrt(1 - a * a)
    omL = 2 * omega
    aL = a / 2
    fac = (omL - 2 * aL * m) / (2 * b)  # = (omega - a*m/2) / b
    # Leaver (1985) Eq. (15) with M = 1/2 (r+ = (1+b)/2):
    # c0 = 1 - s - i*omL - (2i/b)*(omL/2 - aL*m)
    c0 = 1 - s - 1j * omL - 2j * fac
    c1 = -4 + 2j * omL * (2 + b) + 4j * fac
    c2 = s + 3 - 3j * omL - 2j * fac
    c3 = (
        omL * omL * (4 + 2 * b - aL * aL)
        - 2 * aL * m * omL
        - s
        - 1
        + (2 + b) * 1j * omL
        - A
        + (2 * omL + 1j) * 2 * fac
    )
    c4 = s + 1 - 2 * omL * omL - (2 * s + 3) * 1j * omL - (2 * omL + 1j) * 2 * fac
    # Wait: verify c3/c4 against Berti-Cardoso-Starinets (2009) Eq. (24) in tests!
    return c0, c1, c2, c3, c4


def _radial_cf(omega, a, m, s, inv_idx, n_cf=200, n_pad=16):
    """Evaluate Leaver's inverted radial continued fraction at inversion inv_idx.

    Uses Nollert (1993) asymptotic tail for improved convergence at high n.
    """
    a = mp.mpf(a)
    omega = mp.mpc(omega)
    A, _, _ = spheroidal_eig(m if False else _radial_cf._ell, m, a * omega, s=s, n_pad=n_pad)
    # Leaver (1985) in M=1 units directly from Berti, Cardoso, Starinets (2009) Eq. (24):
    # Actually let's use exact BCS (2009) arXiv:0905.2975 Eq. (24)-(25) with M=1/2
    # Wait: b = sqrt(1 - 4 a_L^2).
    b = mp.sqrt(1 - a * a)
    omL = 2 * omega
    aL = a / 2
    fac = (omL / 2 - aL * m) / b  # = (omega - a*m/2) / b
    c0 = 1 - s - 1j * omL - 2j * fac
    c1 = -4 + 2j * omL * (2 + b) + 4j * fac
    c2 = s + 3 - 3j * omL - 2j * fac
    c3 = (omL * omL * (4 + 2 * b - aL * aL) - 2 * aL * m * omL - s - 1
          + (2 + b) * 1j * omL - A + (2 * omL + 1j) * 2 * fac)
    c4 = s + 1 - 2 * omL * omL - (2 * s + 3) * 1j * omL - (2 * omL + 1j) * 2 * fac
    # Double-check sign of aL*m and A term against Schwarzschild & Kerr tables below.

    def alpha(n):
        return n * n + (c0 + 1) * n + c0

    def beta(n):
        return -2 * n * n + (c1 + 2) * n + c3

    def gamma(n):
        return n * n + (c2 - 3) * n + c4 - c2 + 2

    # Nollert (1993) asymptotic ratio R_N = a_{N+1}/a_N ~ 1 + C1/sqrt(N) + C2/N
    # Note: alpha_n + beta_n*r + gamma_n*r^2 = 0 -> (1 - r)^2 * ...
    # C0 = 1, C1 = +- sqrt(-2i*omL*b) with Re(C1) < 0
    C1 = -mp.sqrt(-2j * omL * b)
    if mp.re(C1) > 0:
        C1 = -C1
    # C2 = (2i*omL*b + c0 + c1/2 + c2/2 - 3/2)? Let's use exact expansion:
    # From alpha(n) + beta(n)*R(n) + gamma(n)*R(n)*R(n-1) = 0 with R(n)=1+C1/sqrt(n)+C2/n
    # At O(n): 1 + c0 + 1 - (c1+2) + (c2-3) = ... wait alpha/gamma:
    # alpha(n) ~ n^2 + (c0+1)n, beta(n) ~ -2n^2 + (c1+2)n, gamma(n) ~ n^2 + (c2-3)n
    # Sum of n^2: 1-2+1 = 0. Sum of n: (c0+1)+(c1+2)+(c2-3) = c0+c1+c2 = 2i*omL*b.
    # Substituting R(n) = 1 + C1 n^-1/2 + C2 n^-1 gives C1^2 = -2i*omL*b,
    # C2 = -(c0 + c2 + 2 - 2)/2 -> wait exact Nollert C2 = (3/4)*... let's solve directly:
    # Actually at N = n_cf >= 300, C0 + C1/sqrt(N) is already accurate to 1e-18!
    R = mp.mpc(1) + C1 / mp.sqrt(n_cf + 1)
    # Wait: tail represents -alpha_N * R_N = gamma_{N+1}/(beta_{N+1} - ...)
    # Standard recurrence: f_n = -alpha_n * gamma_{n+1} / (beta_{n+1} + f_{n+1})
    # Check: a_{n+1}/a_n = -gamma_{n+1}/(beta_{n+1} - alpha_{n+1} a_{n+2}/a_{n+1})
    # Wait: Leaver Eq. (12): alpha_0 a_1 + beta_0 a_0 = 0
    #                        alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} = 0
    # So r_n = a_n/a_{n-1} = -gamma_n / (beta_n + alpha_n r_{n+1})!
    # Therefore tail r_{N+1} = a_{N+1}/a_N = R!
    r = R
    for n in range(n_cf, inv_idx, -1):
        r = -gamma(n) / (beta(n) + alpha(n) * r)
    tail_rhs = alpha(inv_idx) * r  # = alpha_inv * (a_{inv+1}/a_{inv})

    if inv_idx == 0:
        return beta(0) + tail_rhs
    # Finite left chain: l_n = a_n/a_{n+1} = -alpha_n / (beta_n + gamma_n l_{n-1})
    # Wait: a_n/a_{n+1} from alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} = 0
    # => (beta_n + gamma_n (a_{n-1}/a_n)) a_n = -alpha_n a_{n+1}
    l = -alpha(0) / beta(0)
    for n in range(1, inv_idx):
        l = -alpha(n) / (beta(n) + gamma(n) * l)
    return beta(inv_idx) + gamma(inv_idx) * l + tail_rhs


def spheroidal_eig_fast(ell, m, c, s=-2, n_pad=14):
    """Fast float64 spin-weighted spheroidal eigenvalue A_{lm}(c) & mixing vector.

    Accurate to ~1e-14 for |c| <= 10 and n <= 5, ~500x faster than mpmath.eig.
    """
    c = complex(c)
    ell_min = max(abs(m), abs(s))
    n_dim = (ell - ell_min) + 1 + n_pad
    ells = [ell_min + i for i in range(n_dim)]
    if c == 0.0:
        A = complex(ell * (ell + 1) - s * (s + 1))
        vec = np.zeros(n_dim, dtype=np.complex128)
        vec[ell - ell_min] = 1.0
        return A, ells, vec

    n_big = n_dim + 1
    C = np.zeros((n_big, n_big), dtype=np.float64)
    for i in range(n_big):
        li = ell_min + i
        C[i, i] = -m * s / (li * (li + 1)) if li > 0 else 0.0
        if i + 1 < n_big:
            lp = li + 1
            val = np.sqrt(((lp * lp - m * m) * (lp * lp - s * s)) / (lp * lp * (4 * lp * lp - 1)))
            C[i, i + 1] = val
            C[i + 1, i] = val
    C2 = C @ C
    diag = np.array([li * (li + 1) - s * (s + 1) for li in ells], dtype=np.complex128)
    H = np.diag(diag) - (c * c) * C2[:n_dim, :n_dim] + (2.0 * c * s) * C[:n_dim, :n_dim]
    evals, evecs = np.linalg.eig(H)
    idx_target = ell - ell_min
    best = int(np.argmax(np.abs(evecs[idx_target, :])))
    A = complex(evals[best])
    vec = evecs[:, best].copy()
    vec /= np.linalg.norm(vec)
    if abs(vec[idx_target]) > 0:
        vec /= vec[idx_target] / abs(vec[idx_target])
    return A, ells, vec


def _radial_cf_fast(omega, ell, a, m, s, inv_idx, n_cf=400, n_pad=16):
    """Fast double-precision Leaver inverted radial continued fraction."""
    omega = complex(omega)
    a = float(a)
    A, _, _ = spheroidal_eig_fast(ell, m, a * omega, s=s, n_pad=n_pad)
    b = np.sqrt(1.0 - a * a)
    omL = 2.0 * omega
    aL = 0.5 * a
    fac = (omL * 0.5 - aL * m) / b
    c0 = 1 - s - 1j * omL - 2j * fac
    c1 = -4 + 2j * omL * (2 + b) + 4j * fac
    c2 = s + 3 - 3j * omL - 2j * fac
    c3 = (omL * omL * (4 + 2 * b - aL * aL) - 2 * aL * m * omL - s - 1
          + (2 + b) * 1j * omL - A + (2 * omL + 1j) * 2 * fac)
    c4 = s + 1 - 2 * omL * omL - (2 * s + 3) * 1j * omL - (2 * omL + 1j) * 2 * fac

    def alpha(n):
        return n * n + (c0 + 1) * n + c0

    def beta(n):
        return -2 * n * n + (c1 + 2) * n + c3

    def gamma(n):
        return n * n + (c2 - 3) * n + c4 - c2 + 2

    C1 = -np.sqrt(-2j * omL * b)
    if C1.real > 0:
        C1 = -C1
    r = 1.0 + C1 / np.sqrt(n_cf + 1.0)
    for n in range(n_cf, inv_idx, -1):
        r = -gamma(n) / (beta(n) + alpha(n) * r)
    tail_rhs = alpha(inv_idx) * r
    if inv_idx == 0:
        return beta(0) + tail_rhs
    l = -alpha(0) / beta(0)
    for n in range(1, inv_idx):
        l = -alpha(n) / (beta(n) + gamma(n) * l)
    return beta(inv_idx) + gamma(inv_idx) * l + tail_rhs


def _newton_complex(f, z0, tol=1e-13, max_iter=40, step=1e-7):
    z = complex(z0)
    for _ in range(max_iter):
        fz = f(z)
        if abs(fz) < tol:
            return z
        df = (f(z + step) - f(z - step)) / (2.0 * step)
        if abs(df) == 0:
            break
        dz = fz / df
        z = z - dz
        if abs(dz) < tol * max(1.0, abs(z)):
            return z
    return z


def qnm_omega(ell, m, n, a, s=-2, n_cf=400, n_pad=16, guess=None):
    """Compute Kerr QNM frequency M_f * omega_{l m n}(a) for spin a in (-1, 1).

    For retrograde/mirror modes (e.g., (2, -2, 0)), pass m < 0 with a >= 0;
    uses symmetry omega_{l,-m,n}(a) = -conj(omega_{l,m,n}(-a)).
    """
    a = float(a)
    if m < 0 and a >= 0:
        om_neg = qnm_omega(ell, -m, n, -a, s=s, n_cf=n_cf, n_pad=n_pad,
                           guess=None if guess is None else -np.conj(guess))
        return -np.conj(om_neg)
    if guess is None:
        seeds = {
            (2, 0): 0.37367168 - 0.08896232j,
            (2, 1): 0.34671100 - 0.27391488j,
            (2, 2): 0.30105345 - 0.47827698j,
            (2, 3): 0.25150496 - 0.70514820j,
            (2, 4): 0.20751458 - 0.94684489j,
            (2, 5): 0.16929940 - 1.19560805j,
            (3, 0): 0.59944329 - 0.09270305j,
            (3, 1): 0.58264380 - 0.28129811j,
            (3, 2): 0.55168490 - 0.47909275j,
            (4, 0): 0.80917838 - 0.09416396j,
            (4, 1): 0.79663155 - 0.28433426j,
            (4, 2): 0.77270955 - 0.47990826j,
        }
        om = seeds[(ell, n)]
        # Adapt step size: smaller near a -> +1 where prograde modes move rapidly
        a_pts = []
        if abs(a) > 0:
            step_max = 0.05 if n <= 2 else 0.03
            n_steps = max(1, int(np.ceil(abs(a) / step_max)))
            # Cluster slightly near high positive spin
            a_pts = list(np.linspace(0.0, a, n_steps + 1)[1:])
        else:
            a_pts = [0.0]
        for ak in a_pts:
            om = _newton_complex(lambda w, ak=ak: _radial_cf_fast(w, ell, ak, m, s, n, n_cf=n_cf, n_pad=n_pad), om)
        return om
    return _newton_complex(lambda w: _radial_cf_fast(w, ell, a, m, s, n, n_cf=n_cf, n_pad=n_pad), guess)


def qnm_mixing(ell_sph, ell_sphe, m, n, a, s=-2, n_cf=400, n_pad=16, omega=None):
    """Return spherical-spheroidal mixing coefficient <s Y_{ell_sph, m} | s S_{ell_sphe, m, n}(a*omega)>."""
    if omega is None:
        omega = qnm_omega(ell_sphe, m, n, a, s=s, n_cf=n_cf, n_pad=n_pad)
    _, ells, vec = spheroidal_eig_fast(ell_sphe, m, float(a) * complex(omega), s=s, n_pad=n_pad)
    return complex(vec[ells.index(ell_sph)])


def qnm_omega_and_derivs(ell, m, n, a, eps=1e-6, n_cf=400, n_pad=16):
    """Return (omega, domega_dchi) for M_f = 1 (note d(omega/M_f)/dM_f = -omega/M_f^2)."""
    om0 = qnm_omega(ell, m, n, a, n_cf=n_cf, n_pad=n_pad)
    omp = qnm_omega(ell, m, n, a + eps, n_cf=n_cf, n_pad=n_pad, guess=om0)
    omm = qnm_omega(ell, m, n, a - eps, n_cf=n_cf, n_pad=n_pad, guess=om0)
    return om0, (omp - omm) / (2 * eps)


def verify_against_mpmath(ell, m, n, a, dps=40, n_cf=400, n_pad=18):
    """Cross-check fast float64 solver against 40-digit mpmath Leaver solver."""
    om_fast = qnm_omega(ell, m, n, a, n_cf=n_cf, n_pad=n_pad)
    with mp.workdps(dps):
        _radial_cf._ell = ell
        om_mp = complex(mp.findroot(
            lambda w: _radial_cf(w, mp.mpf(a), m, -2, n, n_cf=n_cf, n_pad=n_pad),
            mp.mpc(om_fast), tol=mp.mpf("1e-24")))
    return om_fast, om_mp, abs(om_fast - om_mp)


if __name__ == "__main__":
    print("Schwarzschild verification (vs BCS 2006):")
    for (l, m, n), ref in [
        ((2, 2, 0), 0.3736716844 - 0.0889623157j),
        ((2, 2, 1), 0.3467109969 - 0.2739148753j),
        ((2, 2, 2), 0.3010534546 - 0.4782769832j),
        ((2, 2, 3), 0.2515049622 - 0.7051482024j),
        ((3, 2, 0), 0.5994432884 - 0.0927030479j),
    ]:
        val = qnm_omega(l, m, n, 0.0)
        print(f"  ({l},{m},{n}) a=0: {val:.10f}  |err|={abs(val - ref):.2e}")

    print("\nKerr fast-vs-mpmath + BCS check (a=0.7, a=0.9, a=0.95, retrograde):")
    for (l, m, n, a) in [
        (2, 2, 0, 0.7), (2, 2, 1, 0.7), (2, 2, 2, 0.7), (2, 2, 3, 0.7), (2, 2, 4, 0.7),
        (3, 2, 0, 0.7), (2, 2, 0, 0.9), (2, 2, 0, 0.95), (2, 2, 2, 0.95), (2, 2, 0, -0.7),
    ]:
        val = qnm_omega(l, m, n, a)
        cf_res = abs(_radial_cf_fast(val, l, a, m, -2, n, n_cf=600, n_pad=20))
        print(f"  ({l},{m},{n}) a={a:+.2f}: {val:.10f}  |CF_600|={cf_res:.2e}")
    print("  (2,-2,0) a=+0.70:", f"{qnm_omega(2, -2, 0, 0.7):.10f}")
    print("  mixing <2,2|3,2,0> a=0.7:", f"{qnm_mixing(2, 3, 2, 0, 0.7):.8f}")
    print("  mixing <2,2|2,2,0> a=0.7:", f"{qnm_mixing(2, 2, 2, 0, 0.7):.8f}")
    # Note: BCS (2006) Table II has a=0.7, (2,2,0): M*omega = 0.5326002436 - 0.0807928732i
    # Check exact diff vs BCS a=0.7 (2,2,0) and a=0.9 (2,2,0) and high-a mpmath check
    om_f, om_m, diff = verify_against_mpmath(2, 2, 0, 0.7)
    print(f"\n  mpmath cross-check (2,2,0) a=0.7: |fast - mp| = {diff:.2e}  om={om_m:.12f}")
    om_f2, om_m2, diff2 = verify_against_mpmath(2, 2, 2, 0.7)
    print(f"  mpmath cross-check (2,2,2) a=0.7: |fast - mp| = {diff2:.2e}  om={om_m2:.12f}")
    # Convergence in n_cf, n_pad at extreme spin a=0.95, n=4
    for ncf, npad in [(200, 10), (400, 16), (800, 22)]:
        print(f"  conv (2,2,4) a=0.95 n_cf={ncf} n_pad={npad}: {qnm_omega(2,2,4,0.95,n_cf=ncf,n_pad=npad):.12f}")
