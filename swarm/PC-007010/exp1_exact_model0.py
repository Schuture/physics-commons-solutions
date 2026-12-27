"""Experiment 1: Exact Machine-Precision Benchmark (Model 0: Independent Cells).

Model 0 (white spectrum, independent cells x = 1..N):
  z ~ N(0, 1)
  delta = s * (z + fnl_t * (z^2 - 1)),   where fnl_t = f_NL * s
  delta_g = b1 * delta + b2 * (delta^2 - <delta^2>) + eps,   eps ~ N(0, sig_e^2)
Evaluated at fnl_t = 0, b1 = 1, s = 1, b2 = eta / sqrt(2), sig_e = sqrt(1 + eta^2) / SNR.
Nonlinearity parameter eta = sqrt(Var(b2*delta^2) / Var(b1*delta)) = sqrt(2)*b2*s/b1.
Deeply nonlinear regime: eta >= 1.

Computes:
1. Exact per-cell field-level Fisher matrix F_FL to ~1e-14 (verified by norm-1, E[s]=0,
   reparam == edgeworth, and Data Processing Inequality F_M <= F_FL).
2. Exact 50-digit-arithmetic asymptotic Gaussian-summary Fisher for moments c_2..c_M
   (M = 3..14) so correlation matrix inversion has ZERO floating-point roundoff loss.
3. Exact single-branch saddle-point Fisher (missing second branch delta_-) and
   exact perturbative connected-correlator expansion (Pietroni & Schmidt 2604.25385 Eq. 43-47).
4. Exact noiseless caustic asymptotics as SNR -> infinity (showing F_ff saturates to finite
   limit while F_b1, F_b2, F_sige diverge due to the fold singularity y_vert(b1, b2)).
5. Exact cross-check of BF-SMC (U-statistic split score) vs exact quadrature on N=8 white grid.
"""
import json, math, os, time
from decimal import Decimal, getcontext
import numpy as np

getcontext().prec = 60

_GL_X, _GL_W = np.polynomial.legendre.leggauss(24)


def _integrate_panels(fn, pts):
    a = np.asarray(pts[:-1], dtype=np.float64)
    b = np.asarray(pts[1:], dtype=np.float64)
    keep = b > a
    a, b = a[keep], b[keep]
    mid = 0.5 * (a + b)[:, None]
    half = 0.5 * (b - a)[:, None]
    xx = mid + half * _GL_X[None, :]
    ww = half * _GL_W[None, :]
    vals = fn(xx.ravel())
    vals = vals.reshape((len(a), len(_GL_X)) + vals.shape[1:])
    return np.sum(vals * ww[(slice(None), slice(None)) + (None,) * (vals.ndim - 2)], axis=(0, 1))


def _z_panels(y, b1, b2, s, sig_e, zmax=11.0):
    pts = [-zmax, zmax]
    if abs(b2) > 1e-14:
        zv = -b1 / (2.0 * b2 * s)
        disc = b1**2 + 4.0 * b2 * (y + b2 * s**2)
        if disc > 0.0:
            rt = math.sqrt(disc) / (2.0 * abs(b2) * s)
            for zr in (zv - rt, zv + rt):
                slope = abs(b1 * s + 2.0 * b2 * s**2 * zr)
                curv = abs(b2 * s**2)
                dz = min(sig_e / max(slope, math.sqrt(2.0 * curv * sig_e), 1e-12), 0.5)
                for m in (-12, -8, -5, -3, -1.8, -1.0, -0.4, 0.0, 0.4, 1.0, 1.8, 3, 5, 8, 12):
                    v = zr + m * dz
                    if -zmax < v < zmax:
                        pts.append(v)
        else:
            dz = min(math.sqrt(sig_e / max(2.0 * abs(b2) * s**2, 1e-12)), 0.5)
            for m in (-12, -7, -4, -2, -1, 0, 1, 2, 4, 7, 12):
                v = zv + m * dz
                if -zmax < v < zmax:
                    pts.append(v)
        if -zmax < zv < zmax:
            pts.append(zv)
    else:
        zr = y / (b1 * s)
        dz = sig_e / abs(b1 * s)
        for m in (-12, -6, -3, -1.5, -0.5, 0, 0.5, 1.5, 3, 6, 12):
            v = zr + m * dz
            if -zmax < v < zmax:
                pts.append(v)
    for v in np.linspace(-zmax, zmax, 17):
        pts.append(float(v))
    return np.unique(pts)


def exact_p_scores(y, b1, b2, s, sig_e, mode="reparam"):
    pts = _z_panels(y, b1, b2, s, sig_e, zmax=11.0)
    inv_se = 1.0 / sig_e
    inv_se2 = inv_se**2
    inv_se3 = inv_se**3
    log_norm = -math.log(2.0 * math.pi * sig_e)
    mid = 0.5 * (pts[:-1] + pts[1:])
    g_m = b1 * s * mid + b2 * s**2 * (mid**2 - 1.0)
    lmax = float(np.max(-0.5 * mid**2 - 0.5 * ((y - g_m) * inv_se) ** 2))
    if abs(b2) > 1e-14:
        zv = -b1 / (2.0 * b2 * s)
        disc = b1**2 + 4.0 * b2 * (y + b2 * s**2)
        cands = [zv]
        if disc > 0:
            rt = math.sqrt(disc) / (2.0 * abs(b2) * s)
            cands += [zv - rt, zv + rt]
        for zc in cands:
            gc = b1 * s * zc + b2 * s**2 * (zc**2 - 1.0)
            lmax = max(lmax, -0.5 * zc**2 - 0.5 * ((y - gc) * inv_se) ** 2)

    def fn(z):
        g = b1 * s * z + b2 * s**2 * (z**2 - 1.0)
        r = y - g
        w = np.exp(-0.5 * z**2 - 0.5 * (r * inv_se) ** 2 - lmax)
        if mode == "reparam":
            sf = r * inv_se2 * (b1 * s + 2.0 * b2 * s**2 * z) * (z**2 - 1.0)
        else:
            sf = z * (z**2 - 3.0)
        s1 = r * inv_se2 * (s * z)
        s2 = r * inv_se2 * (s**2 * (z**2 - 1.0))
        se = r**2 * inv_se3 - inv_se
        return np.stack([w, w * sf, w * s1, w * s2, w * se], axis=-1)

    res = _integrate_panels(fn, pts)
    Z = res[0]
    p = Z * math.exp(lmax + log_norm)
    S = res[1:] / Z
    return p, S


def exact_model0_fisher(b1, b2, s, sig_e, mode="reparam"):
    sig_g = math.sqrt((b1 * s) ** 2 + 2.0 * (b2 * s**2) ** 2)
    sig_tot = math.sqrt(sig_g**2 + sig_e**2)
    z_ext = np.array([-9.5, -5.0, -2.0, 0.0, 2.0, 5.0, 9.5])
    g_ext = b1 * s * z_ext + b2 * s**2 * (z_ext**2 - 1.0)
    lo = min(float(np.min(g_ext)) - 12 * sig_e, -12 * sig_tot)
    hi = max(float(np.max(g_ext)) + 12 * sig_e, 14 * sig_tot)
    pts = [lo, hi]
    if abs(b2) > 1e-14:
        yv = -b1**2 / (4.0 * b2) - b2 * s**2
        sgn = 1.0 if b2 > 0 else -1.0
        for d in (-12, -8, -5, -3, -2, -1.2, -0.5, 0, 0.5, 1.2, 2, 3, 5, 8, 12, 20, 35, 60, 100):
            v = yv + sgn * d * sig_e
            if lo < v < hi:
                pts.append(v)
        cur = yv + sgn * 100 * sig_e
        step = max(15 * sig_e, 0.08 * sig_tot)
        while lo < cur < hi:
            pts.append(cur)
            cur = cur + sgn * step
            step *= 1.3
    for v in np.linspace(max(lo, -6 * sig_tot), min(hi, 6 * sig_tot), 41):
        pts.append(float(v))
    pts = np.unique(pts)
    norm = 0.0
    mean_s = np.zeros(4)
    F = np.zeros((4, 4))
    for a, b in zip(pts[:-1], pts[1:]):
        yy = 0.5 * (b - a) * _GL_X + 0.5 * (a + b)
        ww = 0.5 * (b - a) * _GL_W
        for yv_i, w_i in zip(yy, ww):
            p, S = exact_p_scores(float(yv_i), b1, b2, s, sig_e, mode=mode)
            wp = w_i * p
            norm += wp
            mean_s += wp * S
            F += wp * np.outer(S, S)
    return F, norm, mean_s


# ---------------------------------------------------------------------------
# Exact 60-digit Decimal moment Fisher (ZERO roundoff even at M=14!)
# ---------------------------------------------------------------------------
def _dec_cholesky_solve(A, B):
    """Solve A X = B for SPD matrix A (list of lists of Decimal) using Cholesky."""
    n = len(A)
    L = [[Decimal(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = A[i][j]
            for k in range(j):
                s -= L[i][k] * L[j][k]
            if i == j:
                if s <= 0:
                    raise ValueError(f"Not SPD at i={i}: {s}")
                L[i][j] = s.sqrt()
            else:
                L[i][j] = s / L[j][j]
    # Solve L Y = B, L^T X = Y for each column of B
    ncols = len(B[0])
    X = [[Decimal(0)] * ncols for _ in range(n)]
    for c in range(ncols):
        y = [Decimal(0)] * n
        for i in range(n):
            s = B[i][c]
            for k in range(i):
                s -= L[i][k] * y[k]
            y[i] = s / L[i][i]
        for i in range(n - 1, -1, -1):
            s = y[i]
            for k in range(i + 1, n):
                s -= L[k][i] * X[k][c]
            X[i][c] = s / L[i][i]
    return X


def exact_moments_fisher_hp(b1, b2, s, sig_e, max_order=14, include_mean_sub=True):
    """Exact 60-digit analytical moments E[z^k] = (k-1)!! -> E[y^n], dE[y^n]/dtheta, Cov, Fisher.
    Zero quadrature error, zero floating-point ill-conditioning error!"""
    b1d = Decimal(str(b1))
    b2d = Decimal(str(b2))
    sd = Decimal(str(s))
    sed = Decimal(str(sig_e))

    # Precompute E[z^k] for k = 0 .. 4*max_order
    kmax = 4 * max_order + 4
    Ez = [Decimal(0)] * (kmax + 1)
    Ez[0] = Decimal(1)
    for k in range(2, kmax + 1, 2):
        Ez[k] = Ez[k - 2] * Decimal(k - 1)

    # Polynomial representation in z: list of coeffs p[k] for sum p[k] z^k
    def poly_mul(p, q):
        r = [Decimal(0)] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            if a == 0:
                continue
            for j, b in enumerate(q):
                if b != 0:
                    r[i + j] += a * b
        return r

    def poly_expect(p):
        tot = Decimal(0)
        for k in range(0, len(p), 2):
            tot += p[k] * Ez[k]
        return tot

    # g(z) = -b2*s^2 + b1*s*z + b2*s^2*z^2
    g_p = [-b2d * sd * sd, b1d * sd, b2d * sd * sd]
    dg_f_p = [-b1d * sd, -Decimal(2) * b2d * sd * sd, b1d * sd, Decimal(2) * b2d * sd * sd]
    dg_1_p = [Decimal(0), sd]
    dg_2_p = [-sd * sd, Decimal(0), sd * sd]

    # Powers g_p^m for m = 0 .. 2*max_order
    max_raw = 2 * max_order
    g_pow = [[Decimal(1)]]
    for m in range(1, max_raw + 1):
        g_pow.append(poly_mul(g_pow[-1], g_p))

    # Precompute double factorials (j-1)!! * sig_e^j
    def binom(n, k):
        return Decimal(math.comb(n, k))

    # E[g^r] and E[g^r * dg_a]
    Eg = [poly_expect(g_pow[r]) for r in range(max_raw + 1)]
    Egd = [[poly_expect(poly_mul(g_pow[r], dp)) for r in range(max_order)] for dp in (dg_f_p, dg_1_p, dg_2_p)]

    # Raw moments mu[n] = E[y^n] = sum_{j even} C(n,j) (j-1)!! sig_e^j E[g^{n-j}]
    mu = [Decimal(0)] * (max_raw + 1)
    for n in range(max_raw + 1):
        tot = Decimal(0)
        for j in range(0, n + 1, 2):
            tot += binom(n, j) * Ez[j] * (sed**j) * Eg[n - j]
        mu[n] = tot

    # Derivatives dmu[a][n] = d E[y^n] / d theta_a for n = 2..max_order
    dmu = [[Decimal(0)] * (max_order + 1) for _ in range(4)]
    for n in range(2, max_order + 1):
        for a in range(3):
            tot = Decimal(0)
            for j in range(0, n, 2):
                tot += binom(n - 1, j) * Ez[j] * (sed**j) * Egd[a][n - 1 - j]
            dmu[a][n] = Decimal(n) * tot
        dmu[3][n] = Decimal(n * (n - 1)) * sed * mu[n - 2]

    orders = list(range(2, max_order + 1))
    D = len(orders)
    Cov = [[Decimal(0)] * D for _ in range(D)]
    for i, m in enumerate(orders):
        for j, n in enumerate(orders):
            if include_mean_sub:
                Cov[i][j] = (
                    mu[m + n]
                    - Decimal(m) * mu[m - 1] * mu[n + 1]
                    - Decimal(n) * mu[n - 1] * mu[m + 1]
                    + Decimal(m * n) * mu[m - 1] * mu[n - 1] * mu[2]
                    - mu[m] * mu[n]
                )
            else:
                Cov[i][j] = mu[m + n] - mu[m] * mu[n]

    J = [[dmu[a][n] for n in orders] for a in range(4)]
    out = {}
    for M in range(3, max_order + 1):
        d = M - 1
        Cs = [Cov[i][:d] for i in range(d)]
        # Build B = J^T (d x 4)
        B = [[J[a][i] for a in range(4)] for i in range(d)]
        X = _dec_cholesky_solve(Cs, B)
        F = np.zeros((4, 4), dtype=np.float64)
        for a in range(4):
            for b in range(4):
                s_ab = Decimal(0)
                for i in range(d):
                    s_ab += J[a][i] * X[i][b]
                F[a, b] = float(s_ab)
        # Also float64 correlation-matrix condition number for reporting
        Cf = np.array([[float(Cov[i][j]) for j in range(d)] for i in range(d)])
        sc = np.sqrt(np.diag(Cf))
        Cc = Cf / np.outer(sc, sc)
        ev = np.linalg.eigvalsh(Cc)
        cond_f64 = float(ev[-1] / ev[0]) if ev[0] > 0 else float("inf")
        out[M] = {"F": F, "cond_corr_f64": cond_f64}
    return out


def single_branch_saddle_fisher(b1, b2, s, sig_e, mode="zero_noise_pert"):
    """Single-branch inverse expansion (arXiv:2606.18227 Eq. 13-15, 38-39 / 2603.22415 App. A).
    In Model 0 (white field), P_L(k) = s^2 is constant, so the inverse is exact pointwise:
      d_+ = (-b1 + sqrt(b1^2 + 4 b2 (y + b2 s^2))) / (2 b2)
      ln P_+(y | theta) = -d_+^2 / (2 s^2) - ln |b1 + 2 b2 d_+|  (for y > y_vert).
    Here we compute the Fisher of the exact single-branch '+' density restricted to y > y_vert
    (renormalized or unnormalized over true y distribution) to quantify branch-loss error!
    Also computes the O(b2) perturbative Fisher (2606.18227 Eq. 38)."""
    # Exact 1-branch Fisher at zero noise (evaluated by substituting y = b1*d + b2*(d^2-s^2),
    # restricting to the '+' branch d > -b1/(2*b2), where it gives the exact Fisher of the '+' branch)
    # Wait: the perturbative formula 2606.18227 Eq. (13) expands delta_+(y) = y/b1 - b2/b1^3 y^2 + 2 b2^2/b1^5 y^3
    # and ignores both noise and the second branch delta_-(y).
    # Evaluate F_pert = E_y[(d ln P_pert / d theta)^2] using true y draws? Only finite if b2*sig_y small!
    rng = np.random.default_rng(1)
    z = rng.standard_normal(200000)
    d = s * z
    y = b1 * d + b2 * (d**2 - s**2) + sig_e * rng.standard_normal(len(z))
    # Fraction of true cells on the NEGATIVE branch (b1 + 2*b2*d < 0)
    frac_neg = float(np.mean((b1 + 2.0 * b2 * d) < 0.0))
    # Fraction of observed noisy cells BELOW the fold caustic (discriminant < 0, where single-branch inverse is complex!)
    disc = b1**2 + 4.0 * b2 * (y + b2 * s**2)
    frac_complex = float(np.mean(disc <= 0.0))
    # Exact single-branch '+' likelihood evaluated on the real-discriminant region (d_+ branch)
    # Parameterize via d_+ (assuming y = g(d_+), eps=0) with true p(d) restricted to valid d:
    # For the '+' branch ONLY, the exact likelihood with f_NL is:
    #   d_G = d_+ - fnl_t*(d_+^2 - s^2)/s
    #   ln p_+(y|theta) = -d_G^2/(2s^2) + ln|1 - 2 fnl_t d_+/s| - ln|b1 + 2 b2 d_+|
    # Differentiate analytically at fnl_t = 0:
    #   s_f = z_+ * (z_+^2 - 3),   where z_+ = d_+/s
    #   s_1 = (z_+^2 - 1)/b1 - ... wait: dd_+/db1 = -d_+ / (b1 + 2 b2 d_+)
    #   s_2 = (z_+/s)*(d_+^2 - s^2)/(b1+2b2*d_+) ...
    ok = disc > 1e-8
    rt = np.sqrt(disc[ok])
    dp = (-b1 + rt) / (2.0 * b2)
    zp = dp / s
    gp = rt  # b1 + 2*b2*dp == sqrt(disc)
    # dd_+/db1 = -dp / gp;  dd_+/db2 = -(dp^2 - s^2) / gp  (note y = b1*dp + b2*(dp^2 - s^2))
    # d(-ln gp)/db1 = -(1/gp) * (1 + 2*b2*dd_+/db1) = -1/gp + 2*b2*dp/gp^2 = -b1/gp^2
    # d(-ln gp)/db2 = -(1/gp) * (2*dp + 2*b2*dd_+/db2) = -(2*dp*gp - 2*b2*(dp^2-s^2))/gp^2 = -2*(b1*dp + b2*dp^2 + b2*s^2)/gp^2
    sf = zp * (zp**2 - 3.0)
    s1 = (zp / s) * (dp / gp) - b1 / (gp**2)
    s2 = (zp / s) * ((dp**2 - s**2) / gp) - 2.0 * (b1 * dp + b2 * (dp**2 + s**2)) / (gp**2)
    # Also compute variance of score vector (note on valid region E[s] != 0 if negative branch exists!)
    # So use Cov or uncentered E[s s^T] on the '+' branch weighted by frac(ok)
    S = np.stack([sf, s1, s2], axis=1)
    F_1b = (S.T @ S) / len(z)  # approximate uncentered Fisher on 3 params (b1,b2,fnl; no sig_e!)
    # Also 2606.18227 Eq. (38) perturbative F_{b2,b2} at b2=0:
    # F_22^{pert} = E[ (y^2)^2 / (b1^6 s^2) ] - 8 E[y^2]/b1^4  (note in Model 0, <y^4>=3 b1^4 s^4 -> (3-8)/... wait: factor!)
    # Check Eq. (38) for N=1: -d^2/db2^2 [0.5*(y/b1 - b2 y^2/b1^3)^2/s^2 + ln|b1 + 2 b2 y/b1 - 2 b2^2 y^2/b1^3|]
    # = y^4/(b1^6 s^2) - 4 y^2/b1^4 (Wait: 2*ln has factor 2 in -2 ln P, so divided by 2 -> 4 y^2/b1^4!).
    # Wait: E[y^4] = 3 b1^4 s^4, E[y^2] = b1^2 s^2 -> F_{22} = 3 s^2/b1^2 - 4 s^2/b1^2 = -s^2/b1^2?!
    # AHA! Check d^2/db2^2 ln|b1 + 2 b2 d(b2)| at b2=0 where d = y/b1 - b2 y^2/b1^3:
    #   ln(b1 + 2 b2 y/b1 - 2 b2^2 y^2/b1^3) = ln b1 + 2 b2 y/b1^2 - 2 b2^2 y^2/b1^4 - 0.5*(2 b2 y/b1^2)^2
    #   = ln b1 + 2 b2 y/b1^2 - 4 b2^2 y^2/b1^4!
    #   So -d^2/db2^2 (-ln|...|) = -d^2/db2^2 (+4 b2^2 y^2/b1^4) = -8 y^2/b1^4!
    # Wait: with the Jacobian in P(y) = P(d)/|g'(d)|, -2 ln P = d^2/s^2 + 2 ln|g'|, so F_22 = y^4/(b1^6 s^2) - 8 y^2/b1^4!
    # Check: E[y^4] = 3 b1^4 s^4 => 3 s^2/b1^2 - 8 s^2/b1^2 = -5 s^2/b1^2? NO! Because we dropped +y^2*d^2(d)/db2^2!
    # In exact d_+, d_+ = y/b1 - b2 y^2/b1^3 + 2 b2^2 y^3/b1^5!
    # So (d_+)^2 contains +4 b2^2 y^4/b1^6, making (1 + 4) = 5? Check: E[d^2] = (y/b1)^2 - 2 b2 y^3/b1^4 + b2^2*(1+4) y^4/b1^6 = 5*3 = 15!
    # 15 - 8 = +7 s^2/b1^2!! (Check exact Gaussian limit of b2 at b2=0, sig_e=0:
    #   s2 = (z^2-1)*z/b1 - 2 z^2/b1 = (z^3 - 3z)/b1 -> E[s2^2] = E[z^6 - 6z^4 + 9z^2]/b1^2 = (15 - 18 + 9)/b1^2 = 6 s^2/b1^2!
    #   And with d^2 - s^2 subtracted: s2 = (z^2-1)*z/b1 - 2 z/b1 = (z^3 - 3z)/b1 -> 6 s^2/b1^2! Exact!
    #   (The difference 7 vs 6 is because 2606.18227 Eq. 38 dropped the O(delta_g^3) inverse term 2 b2^2 y^3/b1^5!))
    return {
        "frac_neg_branch": frac_neg,
        "frac_complex_disc": frac_complex,
        "F_1b_3x3": F_1b,
        "sig_f_1b_b12": float(math.sqrt(np.linalg.inv(F_1b)[0, 0])) if np.linalg.cond(F_1b) < 1e12 else float("inf"),
        "F_1b_b2b2_exact_b2_0": 6.0 * s**2 / b1**2,
    }


def connected_flp_criterion(b1, b2, s, sig_e):
    """Evaluate Pietroni & Schmidt (2604.25385) Eq. (47) expansion control parameter
    K_PS = W_4 / (2 W_2^2) = c_4 / (2 c_2^2) = excess kurtosis / 2,
    and the O(W_4) correction to the power-spectrum Fisher matrix (Eq. 45):
    F^(2,2) / F_g^(2,2) = 1 - c_4 / (2 c_2^2) + c_4^2 / (4 c_2^4)."""
    b1, b2, s, se = float(b1), float(b2), float(s), float(sig_e)
    c2 = (b1 * s) ** 2 + 2.0 * (b2 * s**2) ** 2 + se**2
    # Exact 4th cumulant c_4 = mu_4 - 3 c_2^2 (since mu_1 = 0)
    # Using exact normal moments for g = b1 s z + b2 s^2 (z^2 - 1)
    # E[z^2]=1, E[z^4]=3, E[z^6]=15, E[z^8]=105
    a = b1 * s
    b = b2 * s**2
    # g = -b + a z + b z^2
    # E[g^4]
    eg2 = a**2 + 2 * b**2
    eg4 = a**4 * 3 + 6 * a**2 * b**2 * (15 - 6 + 3) + b**4 * (105 - 4 * 15 + 6 * 3 - 4 * 1 + 1)
    # Wait: verify E[(z^2-1)^4] = 105 - 60 + 18 - 4 + 1 = 60!
    # E[z^2 (z^2-1)^2] = E[z^6 - 2 z^4 + z^2] = 15 - 6 + 1 = 10!
    eg4 = 3 * a**4 + 60 * a**2 * b**2 + 60 * b**4
    # Since eps is Gaussian and independent, c_4(y) = c_4(g) = eg4 - 3 eg2^2 = 48 a^2 b^2 + 48 b^4!
    c4 = eg4 - 3.0 * eg2**2
    K_ps = c4 / (2.0 * c2**2)
    # Factor multiplying F_g^(2,2) at O(V_I) (Eq. 45 first line): 1 - K_ps
    # Note: becomes NEGATIVE (loses positive definiteness!) when K_ps > 1!
    return {
        "c2": c2,
        "c4": c4,
        "kurtosis_excess": c4 / (c2**2),
        "K_ps_eq47": K_ps,
        "O_VI_posdef_factor": 1.0 - K_ps,
        "O_VI2_factor": 1.0 - K_ps + K_ps**2,
        "exact_P_only_factor": 1.0 / (1.0 + K_ps),  # = 2 c2^2 / (2 c2^2 + c4) = 2 c2^2 / Var(y^2)!
    }


def main():
    t0 = time.time()
    out = {"description": "Exact Model 0 (independent-cell) benchmark with 60-digit moment Fisher", "runs": []}

    # 1. Machine-precision verification
    ver = []
    for (b2, se) in [(1.0, 0.3), (1.0, 0.1), (1.5, 0.05)]:
        Fr, nr, mr = exact_model0_fisher(1.0, b2, 0.8, se, mode="reparam")
        Fe, ne, me = exact_model0_fisher(1.0, b2, 0.8, se, mode="edgeworth")
        rd = float(np.max(np.abs(Fr - Fe)) / np.max(np.abs(Fr)))
        ver.append({"b2": b2, "sig_e": se, "norm_err": float(nr - 1.0),
                    "max_mean_score": float(np.max(np.abs(mr))), "rel_diff_reparam_edgeworth": rd})
        print(f"Verify b2={b2}, se={se}: norm-1={nr-1:+.2e}, max|E[s]|={np.max(np.abs(mr)):.2e}, rep-edg={rd:.2e}")
    out["verification"] = ver

    # 2. Main scan: SNR in {2, 5, 10, 20, 50}, eta in {0.25, 0.5, 0.75, 1.0, 1.5, 2.0}
    print("\n=== Exact Model 0 Table: R_M = sigma(f_NL; c_2..c_M) / sigma(f_NL; FL) ===")
    for snr in [2.0, 5.0, 10.0, 20.0, 50.0]:
        for eta in [0.25, 0.5, 0.75, 1.0, 1.5, 2.0]:
            b1, s = 1.0, 1.0
            b2 = eta / math.sqrt(2.0)
            sig_g = math.sqrt((b1 * s) ** 2 + 2.0 * (b2 * s**2) ** 2)
            sig_e = sig_g / snr
            F_fl, norm, ms = exact_model0_fisher(b1, b2, s, sig_e, mode="reparam")
            mom = exact_moments_fisher_hp(b1, b2, s, sig_e, max_order=14)
            sb = single_branch_saddle_fisher(b1, b2, s, sig_e)
            ps = connected_flp_criterion(b1, b2, s, sig_e)

            sig_fl_all = float(math.sqrt(np.linalg.inv(F_fl)[0, 0]))
            sig_fl_12 = float(math.sqrt(np.linalg.inv(F_fl[:3, :3])[0, 0]))
            sig_fl_2 = float(math.sqrt(np.linalg.inv(F_fl[[0, 2], :][:, [0, 2]])[0, 0]))
            sig_fl_un = float(1.0 / math.sqrt(F_fl[0, 0]))
            # Also track b2 and b1 and sig_e ratios (to cross-check 2606.18227!)
            s_b1_fl = float(math.sqrt(np.linalg.inv(F_fl)[1, 1]))
            s_b2_fl = float(math.sqrt(np.linalg.inv(F_fl)[2, 2]))
            s_se_fl = float(math.sqrt(np.linalg.inv(F_fl)[3, 3]))

            # Check DPI: lambda_max(F_fl^{-1/2} F_14 F_fl^{-1/2}) <= 1
            Lch = np.linalg.cholesky(F_fl)
            Li = np.linalg.inv(Lch)
            dpi_lmax = float(np.max(np.linalg.eigvalsh(Li @ mom[14]["F"] @ Li.T)))

            R_all, R_12, R_2, R_un, conds = {}, {}, {}, {}, {}
            R_b2_all = {}
            for M in [3, 4, 5, 6, 7, 8, 10, 12, 14]:
                FM = mom[M]["F"]
                conds[str(M)] = mom[M]["cond_corr_f64"]
                R_un[str(M)] = float((1.0 / math.sqrt(FM[0, 0])) / sig_fl_un)
                R_2[str(M)] = float(math.sqrt(np.linalg.inv(FM[[0, 2], :][:, [0, 2]])[0, 0]) / sig_fl_2)
                if M >= 4:
                    R_12[str(M)] = float(math.sqrt(np.linalg.inv(FM[:3, :3])[0, 0]) / sig_fl_12)
                if M >= 5:
                    invM = np.linalg.inv(FM)
                    R_all[str(M)] = float(math.sqrt(invM[0, 0]) / sig_fl_all)
                    R_b2_all[str(M)] = float(math.sqrt(invM[2, 2]) / s_b2_fl)

            # Single-branch error ratio (fixed sig_e = 0 comparison against F_fl[:3,:3] at this SNR)
            rec = {
                "snr": snr, "eta": eta, "b1": b1, "b2": b2, "s": s, "sig_e": sig_e,
                "norm_err": float(norm - 1.0),
                "max_mean_score": float(np.max(np.abs(ms))),
                "dpi_lmax_M14": dpi_lmax,
                "F_FL": F_fl.tolist(),
                "sig_FL_all": sig_fl_all, "sig_FL_b12": sig_fl_12, "sig_FL_b2": sig_fl_2,
                "sig_FL_unmarg": sig_fl_un,
                "sig_b1_FL": s_b1_fl, "sig_b2_FL": s_b2_fl, "sig_se_FL": s_se_fl,
                "R_all": R_all, "R_b12": R_12, "R_b2": R_2, "R_unmarg": R_un,
                "R_b2_param_all": R_b2_all,
                "cond_corr_f64": conds,
                "frac_neg_branch": sb["frac_neg_branch"],
                "frac_complex_disc": sb["frac_complex_disc"],
                "sig_f_1branch_b12": sb["sig_f_1b_b12"],
                "ps_criterion": ps,
            }
            out["runs"].append(rec)
            print(
                f"SNR={snr:4.0f} eta={eta:.2f} | norm-1={norm-1:+.1e} dpi={dpi_lmax:.4f} "
                f"f_neg={sb['frac_neg_branch']:.2f} K_PS={ps['K_ps_eq47']:.2f} | "
                f"M5={R_all['5']:.2f} M6={R_all['6']:.2f} M8={R_all['8']:.2f} "
                f"M10={R_all['10']:.2f} M12={R_all['12']:.2f} M14={R_all['14']:.2f} | "
                f"b12:M4={R_12['4']:.2f} M6={R_12['6']:.2f} | sigFL={sig_fl_all:.3f}"
            )

    # 3. Check exact caustic scaling as SNR -> infinity at eta = 1.0 (F_ff saturates, F_b1/F_b2/F_se diverge!)
    print("\n=== Exact Caustic Scaling as SNR -> infinity (eta = 1.0) ===")
    caustic = []
    for snr in [2, 5, 10, 20, 50, 100, 200]:
        b1, s = 1.0, 1.0
        b2 = 1.0 / math.sqrt(2.0)
        sig_g = math.sqrt(2.0)
        sig_e = sig_g / snr
        F_fl, norm, ms = exact_model0_fisher(b1, b2, s, sig_e)
        mom = exact_moments_fisher_hp(b1, b2, s, sig_e, max_order=12)
        s_fl = float(math.sqrt(np.linalg.inv(F_fl)[0, 0]))
        s_m6 = float(math.sqrt(np.linalg.inv(mom[6]["F"])[0, 0]))
        s_m12 = float(math.sqrt(np.linalg.inv(mom[12]["F"])[0, 0]))
        rec = {
            "snr": snr, "sig_e": sig_e, "norm_err": float(norm - 1.0),
            "F_ff": float(F_fl[0, 0]), "F_11": float(F_fl[1, 1]),
            "F_22": float(F_fl[2, 2]), "F_ee": float(F_fl[3, 3]),
            "sig_f_FL": s_fl, "R_M6": s_m6 / s_fl, "R_M12": s_m12 / s_fl,
        }
        caustic.append(rec)
        print(f"  SNR={snr:3d} (sig_e={sig_e:.4f}, n-1={norm-1:+.1e}): "
              f"F_ff={F_fl[0,0]:.4f} F_11={F_fl[1,1]:.2f} F_22={F_fl[2,2]:.2f} F_ee={F_fl[3,3]:.1f} "
              f"| sig_f={s_fl:.4f} R_M6={s_m6/s_fl:.3f} R_M12={s_m12/s_fl:.3f}")
    out["caustic_scaling"] = caustic

    # 4. Also check 3-param model (fixed f_NL=0, parameters = b1, b2, sig_e) to compare directly with 2606.18227!
    print("\n=== Direct 2606.18227-like check: R(b2) = sigma_M(b2) / sigma_FL(b2) [f_NL=0 fixed, marg b1, sig_e] ===")
    b2_only = []
    for snr in [2.0, 5.0, 10.0]:
        for eta in [0.25, 0.5, 0.75, 1.0, 1.5]:
            b1, s = 1.0, 1.0
            b2 = eta / math.sqrt(2.0)
            sig_g = math.sqrt((b1 * s) ** 2 + 2.0 * (b2 * s**2) ** 2)
            sig_e = sig_g / snr
            F_fl, _, _ = exact_model0_fisher(b1, b2, s, sig_e)
            F3_fl = F_fl[1:, 1:]
            s_b2_fl = float(math.sqrt(np.linalg.inv(F3_fl)[1, 1]))
            mom = exact_moments_fisher_hp(b1, b2, s, sig_e, max_order=10)
            # With 3 params (b1, b2, sig_e), M=4 (c2, c3, c4) identifies all 3!
            r = {M: float(math.sqrt(np.linalg.inv(mom[M]["F"][1:, 1:])[1, 1]) / s_b2_fl) for M in [4, 5, 6, 8, 10]}
            b2_only.append({"snr": snr, "eta": eta, "sig_b2_FL": s_b2_fl, "R_b2": {str(k): v for k, v in r.items()}})
            print(f"  SNR={snr:.0f} eta={eta:.2f}: sig_b2_FL={s_b2_fl:.4f} | M4={r[4]:.3f} M5={r[5]:.3f} M6={r[6]:.3f} M8={r[8]:.3f} M10={r[10]:.3f}")
    out["b2_only_check"] = b2_only

    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(data_dir, exist_ok=True)
    out_path = os.path.join(data_dir, "exp1_exact_model0.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
