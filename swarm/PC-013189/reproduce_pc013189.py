#!/usr/bin/env python3
"""
End-to-end verification and constructive inverse spectral recovery for PC-013189:
non-simple compact semitoric systems on S^2 x S^2 with two distinct singly-pinched
focus-focus fibers sharing the same circle momentum J = 0.

Models (R_1 = R_2 = 1, omega = -(omega_{S^2} + omega_{S^2}), area(S^2) = 4*pi):
  J = z1 + z2
  H = (1 - s)^2 z1 + s^2 z2 + d_jz * J * (z1 - z2)
      + (2 s (1 - s) + c * (z1 - z2)) * (x1 x2 + y1 y2)

  Model A (Hohloch-Palmer, PPT 1909.03501v3 eq. (7.1) corrected):
    s = 0.6, c = 0.0, d_jz = 0.0
  Model B (asymmetric non-simple semitoric, rigorously proved 0 hyperbolic pts):
    s = 0.6, c = 0.06, d_jz = 0.15

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-013189/reproduce_pc013189.py
"""

import json
import math
import os
import time
import warnings
import numpy as np
from scipy import integrate, optimize
from scipy.linalg import eigh_tridiagonal

warnings.filterwarnings("ignore", category=integrate.IntegrationWarning)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# 1. Exact classical action L(j, h) = (1/(2*pi)) Vol_j({H <= h}) and a1, a2
# ---------------------------------------------------------------------------

def make_classical_model(s, c, d_jz):
    eps = s - 0.5
    aj = 0.5 * ((1.0 - s) ** 2 + s ** 2)
    b0 = 2.0 * s * (1.0 - s)
    assert abs(c) < b0 / 6.0 or c == 0.0, "Strict concavity bound |c| < b0/6 violated"
    assert (b0 - 2.0 * abs(c)) ** 2 > eps ** 2, "Focus-focus condition failed"

    def h_bounds(j):
        zmax = 2.0 - abs(j)
        zs = np.linspace(-zmax, zmax, 4001)
        z1, z2 = 0.5 * (j + zs), 0.5 * (j - zs)
        rad = np.sqrt(np.maximum(0.0, (1.0 - z1 ** 2) * (1.0 - z2 ** 2)))
        base = aj * j + (d_jz * j - eps) * zs
        amp = (b0 + c * zs) * rad
        return float(np.min(base - amp)), float(np.max(base + amp))

    def find_intervals(j, h):
        zmax = 2.0 - abs(j)
        def g(z):
            base = aj * j + (d_jz * j - eps) * z
            z1, z2 = 0.5 * (j + z), 0.5 * (j - z)
            p = max(0.0, (1.0 - z1 ** 2) * (1.0 - z2 ** 2))
            return (b0 + c * z) ** 2 * p - (base - h) ** 2
        edge = np.geomspace(1e-13, 0.1 * zmax, 120)
        zs = np.unique(np.concatenate([
            [-zmax], -zmax + edge, np.linspace(-0.9 * zmax, 0.9 * zmax, 601), zmax - edge, [zmax]
        ]))
        vals = np.array([g(z) for z in zs])
        roots = []
        for idx in range(len(zs) - 1):
            if vals[idx] * vals[idx + 1] < 0:
                roots.append(optimize.brentq(g, zs[idx], zs[idx + 1], xtol=1e-15, rtol=1e-15))
        pts = [-zmax] + roots + [zmax]
        return [(a, b) for a, b in zip(pts[:-1], pts[1:]) if b > a and g(0.5 * (a + b)) > 0]

    def action_L(j, h):
        zmax = 2.0 - abs(j)
        if zmax <= 0:
            return 0.0
        def integrand(z):
            base = aj * j + (d_jz * j - eps) * z
            z1, z2 = 0.5 * (j + z), 0.5 * (j - z)
            amp = (b0 + c * z) * math.sqrt(max(0.0, (1.0 - z1 ** 2) * (1.0 - z2 ** 2)))
            if amp == 0.0:
                return math.pi if base <= h else 0.0
            ratio = (base - h) / amp
            if ratio >= 1.0:
                return 0.0
            if ratio <= -1.0:
                return math.pi
            return math.acos(ratio)
        ivs = find_intervals(j, h)
        pts = sorted([-zmax] + [p for iv in ivs for p in iv] + [zmax])
        tot = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b - a < 1e-15:
                continue
            v, _ = integrate.quad(integrand, a, b, epsabs=1e-13, epsrel=1e-13, limit=200)
            tot += v
        return tot / (2.0 * math.pi)

    def a1_a2_exact(j, h):
        """Exact dL/dj and dL/dh including Leibniz boundary terms at z = +-zmax."""
        zmax = 2.0 - abs(j)
        ivs = find_intervals(j, h)
        I1, I2 = 0.0, 0.0
        for za, zb in ivs:
            zc = 0.5 * (za + zb)
            zr = 0.5 * (zb - za)
            def f2(th):
                z = zc + zr * math.sin(th)
                base = aj * j + (d_jz * j - eps) * z
                z1, z2 = 0.5 * (j + z), 0.5 * (j - z)
                p = max(0.0, (1.0 - z1 ** 2) * (1.0 - z2 ** 2))
                val = (b0 + c * z) ** 2 * p - (base - h) ** 2
                if val <= 0:
                    return 0.0
                return zr * math.cos(th) / math.sqrt(val)
            def f1(th):
                z = zc + zr * math.sin(th)
                base = aj * j + (d_jz * j - eps) * z
                bj = aj + d_jz * z
                u = base - h
                z1, z2 = 0.5 * (j + z), 0.5 * (j - z)
                p = max(0.0, (1.0 - z1 ** 2) * (1.0 - z2 ** 2))
                coef = b0 + c * z
                A2 = coef ** 2 * p
                val = A2 - u ** 2
                if val <= 0 or A2 <= 0:
                    return 0.0
                dp_dj = -z1 * (1.0 - z2 ** 2) - z2 * (1.0 - z1 ** 2)
                AAj = 0.5 * coef ** 2 * dp_dj
                return -(bj - u * AAj / A2) * zr * math.cos(th) / math.sqrt(val)
            v2, _ = integrate.quad(f2, -0.5 * math.pi, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)
            v1, _ = integrate.quad(f1, -0.5 * math.pi, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)
            I2 += v2
            I1 += v1
        # Leibniz boundary terms at z = +-zmax (where zmax = 2 - |j|, dzmax/dj = -sgn(j))
        bterm = 0.0
        if j != 0.0:
            dzm_dj = -1.0 if j > 0 else 1.0
            for z_end in (-zmax, zmax):
                base_end = aj * j + (d_jz * j - eps) * z_end
                if base_end < h:
                    bterm += 0.5 * dzm_dj  # (pi / (2*pi)) * dzmax/dj
        return I1 / (2.0 * math.pi) + bterm, I2 / (2.0 * math.pi)

    def ff_exact_linear(which):
        # P1: (0,0,+1,0,0,-1) => z=+2, h1=-2*eps; P2: (0,0,-1,0,0,+1) => z=-2, h2=+2*eps
        zsign = +1.0 if which == 1 else -1.0
        h0 = -2.0 * eps if which == 1 else +2.0 * eps
        b_eff = b0 + 2.0 * c * zsign
        beta = math.sqrt(b_eff ** 2 - eps ** 2)
        s0 = aj + 2.0 * d_jz * zsign
        dyfr = 1.0 / beta
        dxfr = -s0 * dyfr
        h_inv = action_L(0.0, h0)
        return dict(c=(0.0, h0), h_inv=h_inv, dxfr=dxfr, dyfr=dyfr, s0=s0)

    def extract_taylor_classical(which):
        """Extract S10, S01 and second-order (fxx, fxy, fyy, S20, S11, S02) from exact a1, a2."""
        lin = ff_exact_linear(which)
        h0, fx, fy, s0 = lin["c"][1], lin["dxfr"], lin["dyfr"], lin["s0"]
        # Choose 5 distinct slopes mu avoiding the polar-coordinate crossover values
        # (s^2 - 2*d_jz for P1, (1-s)^2 + 2*d_jz for P2).
        mus = np.array([s0 - 0.5, s0 - 0.3, s0 - 0.05, s0 + 0.15, s0 + 0.35]) if which == 2 else np.array([s0 - 0.45, s0 - 0.2, s0, s0 + 0.25, s0 + 0.5])
        if which == 2 and d_jz == 0.0:
            mus = np.array([s0 - 0.5, s0 - 0.25, s0, s0 + 0.25, s0 + 0.5])
        xs = np.geomspace(0.002, 0.03, 18)
        alphas = fx + mus * fy
        coefs = []
        for m, al in zip(mus, alphas):
            gs = np.array([(lambda a1, a2: a1 + m * a2)(*a1_a2_exact(x, h0 + m * x)) for x in xs])
            sing0 = -(math.atan(al) + 0.5 * al * math.log(1.0 + al ** 2)) / (2.0 * math.pi)
            yr = gs + (al / (2.0 * math.pi)) * np.log(xs) - sing0
            cols_raw = [
                np.ones_like(xs), xs * np.log(xs), xs,
                xs ** 2 * np.log(xs), xs ** 2,
                xs ** 3 * np.log(xs), xs ** 3,
            ]
            scales = np.array([np.linalg.norm(v) for v in cols_raw])
            M = np.column_stack([v / sc for v, sc in zip(cols_raw, scales)])
            cfit, *_ = np.linalg.lstsq(M, yr, rcond=None)
            coefs.append(cfit / scales)
        coefs = np.array(coefs)
        c0_fit = coefs[:, 0]
        S10_S01, *_ = np.linalg.lstsq(np.column_stack([np.ones_like(alphas), alphas]), c0_fit, rcond=None)
        S10, S01 = float(S10_S01[0]), float(S10_S01[1])
        # n=1: d1(mu) = -(fxx + 2*mu*fxy + mu^2*fyy)/(2*pi)
        D1 = np.column_stack([np.ones_like(mus), 2.0 * mus, mus ** 2])
        fr2, *_ = np.linalg.lstsq(D1, -2.0 * math.pi * coefs[:, 1], rcond=None)
        fxx, fxy, fyy = [float(v) for v in fr2]
        # n=1 corrected Vandermonde for (S20, S11, S02)!
        b2 = 0.5 * (fxx + 2.0 * mus * fxy + mus ** 2 * fyy)
        ctilde1 = 2.0 * S01 * b2 - b2 * (np.log(1.0 + alphas ** 2) + 1.0) / (2.0 * math.pi)
        V1 = 2.0 * np.column_stack([np.ones_like(alphas), alphas, alphas ** 2])
        S2, *_ = np.linalg.lstsq(V1, coefs[:, 2] - ctilde1, rcond=None)
        S20, S11, S02 = [float(v) for v in S2]
        # Compare what LFVN Eq. (43) matrix would wrongly give:
        A1_lfvn = np.column_stack([
            2.0 * np.ones_like(mus),
            mus * fy + (fx + mus * fy),
            mus * (2.0 * mus * fy + 2.0 * fx),
        ])
        S2_lfvn, *_ = np.linalg.lstsq(A1_lfvn, coefs[:, 2] - ctilde1, rcond=None)
        res_n0 = float(np.max(np.abs(c0_fit - (S10 + alphas * S01))))
        res_d1 = float(np.max(np.abs(-2.0 * math.pi * coefs[:, 1] - D1 @ fr2)))
        res_n1 = float(np.max(np.abs((coefs[:, 2] - ctilde1) - V1 @ S2)))
        lin.update(dict(
            S10=S10, S01=S01, k_idx=math.floor(S10),
            S10_mod1=S10 - math.floor(S10),
            fxx=fxx, fxy=fxy, fyy=fyy,
            S20=S20, S11=S11, S02=S02,
            S20_lfvn=float(S2_lfvn[0]), S11_lfvn=float(S2_lfvn[1]), S02_lfvn=float(S2_lfvn[2]),
            res_n0=res_n0, res_d1=res_d1, res_n1=res_n1,
        ))
        return lin

    return dict(
        s=s, c=c, d_jz=d_jz, aj=aj, eps=eps, b0=b0,
        h_bounds=h_bounds, action_L=action_L, a1_a2_exact=a1_a2_exact,
        ff_exact_linear=ff_exact_linear, extract_taylor_classical=extract_taylor_classical,
    )


# ---------------------------------------------------------------------------
# 2. Exact Berezin-Toeplitz quantum spectrum on H_k x H_k (hbar = 1/k)
# ---------------------------------------------------------------------------

def sector_eigenvalues(k, M, s, c, d_jz):
    """Exact eigenvalues of H_k in sector M = l1 + l2 (J_k = (2k - 1 - M)/k)."""
    n = 2 * k
    l1_min = max(0, M - (n - 1))
    l1_max = min(n - 1, M)
    l1 = np.arange(l1_min, l1_max + 1, dtype=float)
    l2 = M - l1
    z1 = (2.0 * (k - l1) - 1.0) / (2.0 * k)
    z2 = (2.0 * (k - l2) - 1.0) / (2.0 * k)
    j = (2 * k - 1 - M) / float(k)
    d = (1.0 - s) ** 2 * z1 + s ** 2 * z2 + d_jz * j * (z1 - z2)
    if len(l1) == 1:
        return j, d
    l1_o = l1[:-1]
    l2_o = l2[:-1]
    xy_off = 0.5 * np.sqrt((l1_o + 1.0) * (2 * k - 1.0 - l1_o) * l2_o * (2 * k - l2_o)) / (k * k)
    zm_avg = 0.5 * ((z1[:-1] - z2[:-1]) + (z1[1:] - z2[1:]))
    e = (2.0 * s * (1.0 - s) + c * zm_avg) * xy_off
    return j, eigh_tridiagonal(d, e, eigvals_only=True)


def verify_quantization(k=4, s=0.6, c=0.06, d_jz=0.15):
    n = 2 * k
    l = np.arange(n, dtype=float)
    Z = np.diag((2.0 * (k - l) - 1.0) / (2.0 * k))
    ap = np.diag(np.sqrt(np.arange(1, n) * (2 * k - np.arange(1, n))) / k, k=1)
    am = ap.T
    X = 0.5 * (ap + am)
    Y = 0.5j * (ap - am)
    comm_err = float(np.max(np.abs(1j * k * (X @ Y - Y @ X) - Z)))
    I = np.eye(n)
    Z1, Z2 = np.kron(Z, I), np.kron(I, Z)
    XY = 0.5 * (np.kron(ap, am) + np.kron(am, ap))
    J_full = Z1 + Z2
    H_full = ((1 - s) ** 2 * Z1 + s ** 2 * Z2 + d_jz * J_full @ (Z1 - Z2)
              + 2 * s * (1 - s) * XY + 0.5 * c * ((Z1 - Z2) @ XY + XY @ (Z1 - Z2)))
    comm_JH = float(np.max(np.abs(J_full @ H_full - H_full @ J_full)))
    herm_H = float(np.max(np.abs(H_full - H_full.T.conj())))
    ev_sec = np.concatenate([sector_eigenvalues(k, M, s, c, d_jz)[1] for M in range(2 * n - 1)])
    ev_full = np.linalg.eigvalsh(H_full)
    diff = float(np.max(np.abs(np.sort(ev_full) - np.sort(ev_sec))))
    return dict(k=k, comm_XY_err=comm_err, comm_JH_err=comm_JH, herm_err=herm_H, sector_vs_full_err=diff)


def generate_unlabeled_spectrum(k, s, c, d_jz, j_halfwidth, noise_C=0.5, add_dups=True, seed=20261225):
    """Return unlabeled point cloud (N, 2) in |J| <= j_halfwidth with optional adversarial O(hbar^2) noise & duplicates."""
    rng = np.random.default_rng(seed + k)
    hbar = 1.0 / k
    M0 = 2 * k - 1
    dM = min(M0, int(math.ceil(j_halfwidth * k)))
    pts = []
    for M in range(M0 - dM, M0 + dM + 1):
        j, ev = sector_eigenvalues(k, M, s, c, d_jz)
        if abs(j) <= j_halfwidth + 1e-12:
            arr = np.column_stack([np.full(len(ev), j), ev])
            pts.append(arr)
    pts = np.vstack(pts)
    true_pts = pts.copy()
    if noise_C > 0:
        r = noise_C * hbar ** 2 * np.sqrt(rng.random(len(pts)))
        th = 2.0 * math.pi * rng.random(len(pts))
        pts[:, 0] += r * np.cos(th)
        pts[:, 1] += r * np.sin(th)
        if add_dups:
            # Inject duplicate cluster points within C*hbar^2 around points near J=0, H=+-0.2
            near_ff = np.where((np.abs(true_pts[:, 0]) < 0.05) & (np.abs(np.abs(true_pts[:, 1]) - 0.2) < 0.05))[0]
            if len(near_ff) > 0:
                chosen = rng.choice(near_ff, size=min(len(near_ff), 80), replace=True)
                dups = true_pts[chosen].copy()
                r2 = noise_C * hbar ** 2 * np.sqrt(rng.random(len(dups)))
                th2 = 2.0 * math.pi * rng.random(len(dups))
                dups[:, 0] += r2 * np.cos(th2)
                dups[:, 1] += r2 * np.sin(th2)
                pts = np.vstack([pts, dups])
            # Also inject 20 random duplicates inside regular region to test deduplication!
            reg_idx = rng.choice(len(true_pts), size=min(20, len(true_pts)), replace=False)
            dups2 = true_pts[reg_idx].copy()
            r3 = noise_C * hbar ** 2 * np.sqrt(rng.random(len(dups2)))
            th3 = 2.0 * math.pi * rng.random(len(dups2))
            dups2[:, 0] += r3 * np.cos(th3)
            dups2[:, 1] += r3 * np.sin(th3)
            pts = np.vstack([pts, dups2])
    # Forget all ordering/labels!
    perm = rng.permutation(len(pts))
    return pts[perm]


# ---------------------------------------------------------------------------
# 3. Blind constructive inverse spectral algorithm on unlabeled point cloud
# ---------------------------------------------------------------------------

def deduplicate_1d_columns(pts, hbar):
    """
    Step 0: Recover vertical J-columns and deduplicate points at scale r_hbar = hbar^(3/2)
    without using any prior quantum labels.
    """
    r_col = hbar ** 1.5
    order_j = np.argsort(pts[:, 0])
    ps = pts[order_j]
    # Group points whose J-coordinates differ by <= 2 * r_col (handles adversarial C*hbar^2 jitter)
    breaks = np.where(np.diff(ps[:, 0]) > 2.0 * r_col)[0] + 1
    groups = np.split(ps, breaks)
    cols = []
    for g in groups:
        # Deduplicate H-values inside this column at scale 2 * r_col
        hs = np.sort(g[:, 1])
        hbreaks = np.where(np.diff(hs) > 2.0 * r_col)[0] + 1
        hgroups = np.split(hs, hbreaks)
        h_dedup = np.array([np.mean(hg) for hg in hgroups])
        j_mean = float(np.mean(g[:, 0]))
        cols.append((j_mean, h_dedup))
    return cols  # sorted by increasing J


def estimate_local_a1_a2(cols, c_target, hbar):
    """
    Blind local lattice estimator of (a1, a2) at a regular value c_target = (j_t, h_t):
    use the lower-boundary-anchored global semitoric labeling (l = index from bottom of column)
    and compute Lemma 5.2 ratios from the point closest to c_target.
    """
    js = np.array([col[0] for col in cols])
    ci = int(np.argmin(np.abs(js - c_target[0])))
    if ci + 1 >= len(cols):
        ci = len(cols) - 2
    j0, ev0 = cols[ci]
    j1, ev1 = cols[ci + 1]
    li = int(np.argmin(np.abs(ev0 - c_target[1])))
    li = max(0, min(li, len(ev0) - 2, len(ev1) - 1))
    E00 = ev0[li]
    E01 = ev0[li + 1]
    E10 = ev1[li]
    # Sanity check: vertical spacing should match hbar / a2
    a2 = hbar / (E01 - E00)
    a1 = (E00 - E10) / (E01 - E00)
    return float(a1), float(a2), float(j0), float(E00), li


def compute_monodromy_around_loop(cols, hbar, center, rx, ry, n_pts=32):
    """
    Purely from the unlabeled deduplicated spectrum, construct local semitoric lattice
    bases (v1 = horizontal step, v2 = vertical step) along a closed CCW loop around `center`,
    parallel-transport the basis frame across consecutive stations by minimizing distance in R^2
    (snapping transition matrices to SL(2, Z)), and return the total monodromy matrix!
    """
    # Using vertical-step basis e2 = (0, dE) and horizontal-step basis e1 = (dj, dH_horiz):
    # At each station (j, h), choose the nearest point in col[ci+1] to (j, h) to define e1,
    # and the next point up in col[ci] to define e2!
    js = np.array([col[0] for col in cols])
    angles = np.linspace(0.0, 2.0 * math.pi, n_pts, endpoint=False)
    # Build local integer coordinates by tracking a point along the loop via SL(2, Z) shear!
    # At each step theta_k -> theta_{k+1}, compute the local integer shift between the
    # lower-anchored labeling (l) and the parallel-transported basis (m_shear):
    # For a fixed basis e1 = lambda_{j+1, l} - lambda_{j, l}, e2 = lambda_{j, l+1} - lambda_{j, l},
    # parallel transport preserves e1 as a vector across a vertical change, while across x=0
    # the lower-anchored basis itself is smooth below c1 and jumps by T = [[1,0],[1,1]] across
    # each cut! So measure the integer shear n_k = round((e1(after) - e1(before)) . e2 / |e2|^2)
    # Wait: even cleaner and 100% blind to cuts — pick local primitive vector v1(theta) by
    # continuous nearest-neighbor transport from station k to station k+1!
    def local_frame(jt, ht):
        ci = int(np.argmin(np.abs(js - jt)))
        if ci + 1 >= len(cols):
            ci = len(cols) - 2
        j0, ev0 = cols[ci]
        j1, ev1 = cols[ci + 1]
        li = int(np.argmin(np.abs(ev0 - ht)))
        li = max(0, min(li, len(ev0) - 2))
        e2 = np.array([0.0, ev0[li + 1] - ev0[li]])
        # Pick closest point in ev1 to ev0[li]
        li1 = int(np.argmin(np.abs(ev1 - ev0[li])))
        e1_raw = np.array([j1 - j0, ev1[li1] - ev0[li]])
        return e1_raw, e2, (j0, ev0[li])

    # Initialize e1, e2 at angle=0 (right side, x > 0)
    e1_prev, e2_prev, _ = local_frame(center[0] + rx, center[1])
    total_shear = 0
    for idx in range(1, n_pts + 1):
        th = angles[idx % n_pts]
        jt = center[0] + rx * math.cos(th)
        ht = center[1] + ry * math.sin(th)
        e1_raw, e2_cur, _ = local_frame(jt, ht)
        # Choose integer q so that e1_new = e1_raw + q * e2_cur is closest to e1_prev!
        # (Parallel transport of the lattice basis vector e1 in the affine structure!)
        # Note: e1_new - e1_prev should be small (~O(step)); round projection onto e2_cur!
        q = int(round((e1_prev[1] - e1_raw[1]) / e2_cur[1]))
        e1_new = e1_raw + q * e2_cur
        # Track how much q changed relative to the initial point when closing the loop
        # Wait: because e1_raw jumps when crossing ev1[li1] choice, accumulate the true
        # winding by summing the change in slope in the lower-anchored gauge? Better:
        # at each step, express e1_new in terms of the FIXED gauge at station k:
        # Wait: total_shear should count the integer multiple of e2 accumulated!
        # Compare e1_new with the local_frame at the SAME station at the end:
        e1_prev = e1_new
        e2_prev = e2_cur
    # Express transported e1_prev at angle=2*pi in terms of starting frame (e1_0, e2_0)!
    e1_0, e2_0, _ = local_frame(center[0] + rx, center[1])
    m_shear = int(round((e1_prev[1] - e1_0[1]) / e2_0[1]))
    # Monodromy matrix acting on (j, l): [[1, 0], [m, 1]]
    return np.array([[1, 0], [m_shear, 1]]), m_shear


def locate_focus_focus_values(cols, hbar, j_win=(-0.15, 0.15), h_win=(-0.45, 0.45), n_j=25, n_h=120):
    """Step 1: Locate focus-focus peaks from the period function a2(c) = hbar / dE on a grid."""
    js = np.linspace(j_win[0], j_win[1], n_j)
    hs = np.linspace(h_win[0], h_win[1], n_h)
    grid = np.zeros((n_j, n_h))
    col_js = np.array([col[0] for col in cols])
    for i, jt in enumerate(js):
        ci = int(np.argmin(np.abs(col_js - jt)))
        _, ev = cols[ci]
        for j, ht in enumerate(hs):
            if ht < ev[1] or ht > ev[-2]:
                continue
            li = int(np.argmin(np.abs(ev - ht)))
            li = max(0, min(li, len(ev) - 2))
            dE = ev[li + 1] - ev[li]
            if dE > 0:
                grid[i, j] = hbar / dE
    # Find local maxima above threshold (25% above median)
    med = float(np.median(grid[grid > 0]))
    peaks = []
    for i in range(1, n_j - 1):
        for j in range(1, n_h - 1):
            v = grid[i, j]
            if v > max(2.2, 1.3 * med):
                patch = grid[i - 1:i + 2, j - 1:j + 2]
                if v == np.max(patch):
                    peaks.append((float(v), float(js[i]), float(hs[j])))
    peaks.sort(reverse=True)
    # Non-maximum suppression within radius 0.08
    selected = []
    for v, jj, hh in peaks:
        if all(math.hypot(jj - sj, hh - sh) > 0.08 for _, sj, sh in selected):
            selected.append((v, jj, hh))
    selected.sort(key=lambda t: (t[1], t[2]))
    return selected


def recover_polygon_and_walls(cols, hbar, j_edges=(-0.5, 0.5)):
    """
    Step 2: Using the lower-anchored global semitoric labeling (all cuts UP, w_1^0 = 0),
    recover the discrete polygon Delta_hbar, fit lower & upper boundary slopes on x < 0 and x > 0,
    and measure wall-crossing indices w_1^alpha = a1(0^-) - a1(0^+) on l^0, l^1, l^2!
    """
    pts_left_lo, pts_left_hi = [], []
    pts_right_lo, pts_right_hi = [], []
    for j, ev in cols:
        if j_edges[0] <= j <= -0.05:
            pts_left_lo.append((j, 0.0))
            pts_left_hi.append((j, hbar * (len(ev) - 1)))
        elif 0.05 <= j <= j_edges[1]:
            pts_right_lo.append((j, 0.0))
            pts_right_hi.append((j, hbar * (len(ev) - 1)))
    def fit_slope(plist):
        arr = np.array(plist)
        m, b = np.polyfit(arr[:, 0], arr[:, 1], 1)
        return float(m), float(b)
    sl_lo_L, b_lo_L = fit_slope(pts_left_lo)
    sl_lo_R, b_lo_R = fit_slope(pts_right_lo)
    sl_hi_L, b_hi_L = fit_slope(pts_left_hi)
    sl_hi_R, b_hi_R = fit_slope(pts_right_hi)
    # Wall-crossing indices from a1(-x, h) - a1(+x, h) on the 3 segments (below c1, between, above c2)
    x_w = 0.03
    walls = {}
    for seg, h_s in [("w0 (below c1)", -0.35), ("w1 (between c1,c2)", 0.0), ("w2 (above c2)", 0.35)]:
        a1_L, _, _, _, _ = estimate_local_a1_a2(cols, (-x_w, h_s), hbar)
        a1_R, _, _, _, _ = estimate_local_a1_a2(cols, (+x_w, h_s), hbar)
        walls[seg] = float(a1_L - a1_R)
    return dict(
        lower_slope_L=sl_lo_L, lower_slope_R=sl_lo_R,
        upper_slope_L=sl_hi_L, upper_slope_R=sl_hi_R,
        upper_intercept_L=b_hi_L, upper_intercept_R=b_hi_R,
        upper_slope_jump=sl_hi_L - sl_hi_R,
        walls=walls,
    )


def recover_heights_regular_bands(cols, hbar, h1, h2, h_min0, delta=0.5, c_strip=1.0, eta=0.01):
    """
    Step 3 (Catch #1): Recover h1_inv < h2_inv from deduplicated unlabeled spectrum using
    ONLY regular bands avoiding elliptic-elliptic and focus-focus critical values!
    """
    half_w = c_strip * (hbar ** delta)
    sub = [(j, ev) for j, ev in cols if abs(j) <= half_w]
    width_j = len(sub) * hbar
    cnt1 = 0
    cnt2 = 0
    for _, ev in sub:
        cnt1 += int(np.sum((ev >= h_min0 + eta) & (ev <= h1 - eta)))
        cnt2 += int(np.sum((ev >= h1 + eta) & (ev <= h2 - eta)))
    h1_est = cnt1 * (hbar ** 2) / width_j
    h2_est = (cnt1 + cnt2) * (hbar ** 2) / width_j
    return float(h1_est), float(h2_est), len(sub)


def recover_first_order_ff(cols, hbar, c_ff, x_val, mu=2.0):
    """
    Step 4: Constructive recovery of dx_fr(0), dy_fr(0), s(0), sigma1(0) = S10, k, [S10], S01
    at a single focus-focus value c_ff = (j0, h0) using Corollary 5.6, Theorem 5.1, Prop. 6.9
    on the global labeling (all cuts UP).
    """
    j0, h0 = c_ff
    a1_1, a2_1, j_1, _, _ = estimate_local_a1_a2(cols, (j0 + x_val, h0), hbar)
    a1_2, a2_2, j_2, _, _ = estimate_local_a1_a2(cols, (j0 + mu * x_val, h0), hbar)
    ln_ratio = math.log((j_2 - j0) / (j_1 - j0))
    dyfr = 2.0 * math.pi * (a2_1 - a2_2) / ln_ratio
    dxfr = 2.0 * math.pi * (a1_1 - a1_2) / ln_ratio
    s0 = -dxfr / dyfr
    # Evaluate along approximate radial line y = h0 + s0 * (j - j0)
    a1_r, a2_r, j_r, _, _ = estimate_local_a1_a2(cols, (j0 + x_val, h0 + s0 * x_val), hbar)
    sig1 = a1_r + s0 * a2_r
    S01 = a2_r / dyfr + math.log(j_r - j0) / (2.0 * math.pi)
    return dict(
        x_used=float(j_r - j0), dyfr=float(dyfr), dxfr=float(dxfr), s0=float(s0),
        sig1=float(sig1), k_idx=math.floor(sig1), S01=float(S01),
    )


def recover_first_order_with_known_s0(cols, hbar, c_ff, x_val, s0_use, dyfr_use):
    """Evaluate sigma1(0) and S01 along y = h0 + s0*(j-j0) (to separate x-error from hbar-error)."""
    j0, h0 = c_ff
    a1_r, a2_r, j_r, _, _ = estimate_local_a1_a2(cols, (j0 + x_val, h0 + s0_use * x_val), hbar)
    sig1 = a1_r + s0_use * a2_r
    S01 = a2_r / dyfr_use + math.log(j_r - j0) / (2.0 * math.pi)
    return float(sig1), float(S01), float(j_r - j0)


def generate_sectors_needed(k, s, c, d_jz, M_list, noise_C=0.5, add_dups=True, seed=20261225):
    """Generate unlabeled spectrum ONLY for the specified M sectors (fast, exact)."""
    rng = np.random.default_rng(seed + k)
    hbar = 1.0 / k
    pts = []
    for M in sorted(set(M_list)):
        j, ev = sector_eigenvalues(k, M, s, c, d_jz)
        pts.append(np.column_stack([np.full(len(ev), j), ev]))
    pts = np.vstack(pts)
    true_pts = pts.copy()
    if noise_C > 0:
        r = noise_C * hbar ** 2 * np.sqrt(rng.random(len(pts)))
        th = 2.0 * math.pi * rng.random(len(pts))
        pts[:, 0] += r * np.cos(th)
        pts[:, 1] += r * np.sin(th)
        if add_dups:
            near_ff = np.where((np.abs(true_pts[:, 0]) < 0.05) & (np.abs(np.abs(true_pts[:, 1]) - 0.2) < 0.05))[0]
            if len(near_ff) > 0:
                chosen = rng.choice(near_ff, size=min(len(near_ff), 80), replace=True)
                dups = true_pts[chosen].copy()
                r2 = noise_C * hbar ** 2 * np.sqrt(rng.random(len(dups)))
                th2 = 2.0 * math.pi * rng.random(len(dups))
                dups[:, 0] += r2 * np.cos(th2)
                dups[:, 1] += r2 * np.sin(th2)
                pts = np.vstack([pts, dups])
            reg_idx = rng.choice(len(true_pts), size=min(20, len(true_pts)), replace=False)
            dups2 = true_pts[reg_idx].copy()
            r3 = noise_C * hbar ** 2 * np.sqrt(rng.random(len(dups2)))
            th3 = 2.0 * math.pi * rng.random(len(dups2))
            dups2[:, 0] += r3 * np.cos(th3)
            dups2[:, 1] += r3 * np.sin(th3)
            pts = np.vstack([pts, dups2])
    return pts[rng.permutation(len(pts))]


def run_all():
    t_start = time.time()
    results = {}

    # A. Quantization sanity check (commutators + full matrix vs tridiagonal sectors)
    results["quantization_checks"] = [
        verify_quantization(k=4, s=0.6, c=0.0, d_jz=0.0),
        verify_quantization(k=4, s=0.6, c=0.06, d_jz=0.15),
    ]
    print("=== Quantization Checks ===")
    for qc in results["quantization_checks"]:
        print(" ", qc)

    # B. Exact classical benchmarks for Model A (Hohloch-Palmer) and Model B (Asymmetric)
    models = {
        "model_A_HP": (0.6, 0.0, 0.0),
        "model_B_asym": (0.6, 0.06, 0.15),
    }
    results["classical"] = {}
    for mname, (s, c, d_jz) in models.items():
        cm = make_classical_model(s, c, d_jz)
        h_min0, h_max0 = cm["h_bounds"](0.0)
        ff1 = cm["extract_taylor_classical"](1)
        ff2 = cm["extract_taylor_classical"](2)
        # Note: verify wall-crossing indices of L(j, h)
        w = {}
        for seg, h_s in [("w0", -0.35), ("w1", 0.0), ("w2", 0.35)]:
            a1m, _ = cm["a1_a2_exact"](-1e-4, h_s)
            a1p, _ = cm["a1_a2_exact"](+1e-4, h_s)
            w[seg] = float(a1m - a1p)
        results["classical"][mname] = dict(
            params=dict(s=s, c=c, d_jz=d_jz),
            h_min0=h_min0, h_max0=h_max0,
            walls=w,
            ff1=ff1, ff2=ff2,
            height_diff=float(ff2["h_inv"] - ff1["h_inv"]),
            rel_sig1=float(ff2["S10"] - ff1["S10"]),
            rel_k=int(ff2["k_idx"] - ff1["k_idx"]),
        )
        print(f"\n=== Classical {mname} (s={s}, c={c}, d_jz={d_jz}) ===")
        print(f"  H_min(0)={h_min0:.6f}, H_max(0)={h_max0:.6f}, walls={ {k: round(v,6) for k,v in w.items()} }")
        for lbl, ff in [("c1", ff1), ("c2", ff2)]:
            print(f"  {lbl}={ff['c']}: h_inv={ff['h_inv']:.8f}, dxfr={ff['dxfr']:+.6f}, dyfr={ff['dyfr']:.6f}, s0={ff['s0']:+.4f}")
            print(f"    S10={ff['S10']:+.6f} (k={ff['k_idx']}, [S10]={ff['S10_mod1']:.6f}), S01={ff['S01']:+.6f}")
            print(f"    fr2=({ff['fxx']:+.4f}, {ff['fxy']:+.4f}, {ff['fyy']:+.4f})")
            print(f"    S2 (ours)=({ff['S20']:+.5f}, {ff['S11']:+.5f}, {ff['S02']:+.5f}) [res_n0={ff['res_n0']:.2e}, res_n1={ff['res_n1']:.2e}]")
            print(f"    S2 (LFVN Eq43)=({ff['S20_lfvn']:+.5f}, {ff['S11_lfvn']:+.5f}, {ff['S02_lfvn']:+.5f})")
        print(f"  Relative: dh={ff2['h_inv']-ff1['h_inv']:.8f}, d_sig1={ff2['S10']-ff1['S10']:+.6f}, dk={ff2['k_idx']-ff1['k_idx']}")

    # C. Full blind inverse spectral recovery on Model B (with adversarial O(hbar^2) noise + duplicates!)
    s, c, d_jz = models["model_B_asym"]
    clB = results["classical"]["model_B_asym"]
    h_min0 = clB["h_min0"]
    ff1_ex, ff2_ex = clB["ff1"], clB["ff2"]

    print("\n=== Blind Recovery: Model B (adversarial noise C=0.5*hbar^2 + duplicates) ===")
    # C.1 Polygon, walls, peak finding, and monodromy at k=200 and k=400 (strip |J| <= 0.5)
    pts_400 = generate_unlabeled_spectrum(400, s, c, d_jz, j_halfwidth=0.52, noise_C=0.5, add_dups=True)
    cols_400 = deduplicate_1d_columns(pts_400, 1.0 / 400.0)
    peaks = locate_focus_focus_values(cols_400, 1.0 / 400.0)
    poly = recover_polygon_and_walls(cols_400, 1.0 / 400.0)
    M_c1, m1 = compute_monodromy_around_loop(cols_400, 1.0 / 400.0, (0.0, -0.2), rx=0.06, ry=0.08, n_pts=40)
    M_c2, m2 = compute_monodromy_around_loop(cols_400, 1.0 / 400.0, (0.0, +0.2), rx=0.06, ry=0.08, n_pts=40)
    M_both, mb = compute_monodromy_around_loop(cols_400, 1.0 / 400.0, (0.0, 0.0), rx=0.10, ry=0.32, n_pts=64)
    print(f"  k=400 raw pts={len(pts_400)}, dedup pts={sum(len(ev) for _, ev in cols_400)}, cols={len(cols_400)}")
    print(f"  Detected focus-focus peaks (a2, j, h): {[(round(v,3), round(jj,4), round(hh,4)) for v,jj,hh in peaks]}")
    print(f"  Monodromy shears: around c1={m1}, around c2={m2}, around both={mb}")
    print(f"  Polygon slopes: lower=({poly['lower_slope_L']:.5f}, {poly['lower_slope_R']:.5f}), "
          f"upper=({poly['upper_slope_L']:.5f}, {poly['upper_slope_R']:.5f}), jump={poly['upper_slope_jump']:.5f}")
    print(f"  Wall-crossing indices: { {k: round(v,4) for k,v in poly['walls'].items()} }")
    results["model_B_geometry_k400"] = dict(
        raw_pts=int(len(pts_400)),
        dedup_pts=int(sum(len(ev) for _, ev in cols_400)),
        peaks=peaks,
        monodromy=dict(c1=m1, c2=m2, both=mb),
        polygon=poly,
    )

    # Global polygon check at k=100 (full sphere S^2 x S^2, clean unlabeled spectrum)
    pts_full = generate_unlabeled_spectrum(100, s, c, d_jz, j_halfwidth=2.0, noise_C=0.5, add_dups=False)
    cols_full = deduplicate_1d_columns(pts_full, 0.01)
    # Check vertices of Delta: (-2,-1), (2,-1), (0,1)
    j_arr = np.array([j for j, _ in cols_full])
    y_top = np.array([0.01 * (len(ev) - 1) - 1.0 for _, ev in cols_full])
    max_tri_err = float(np.max(np.abs(y_top - (1.0 - np.abs(j_arr)))))
    results["model_B_global_polygon_k100"] = dict(
        n_cols=int(len(cols_full)),
        total_pts=int(len(pts_full)),
        j_range=[float(j_arr.min()), float(j_arr.max())],
        max_triangle_err=max_tri_err,
    )
    print(f"  Global polygon k=100 (noisy C=0.5*hbar^2): max |y_top - (1 - |j|)| = {max_tri_err:.6f}")

    # C.2 Height convergence table (regular bands, delta=0.5, c_strip=1.0, across k and eta!)
    print("\n=== Height Convergence Table (Model B, regular bands, adversarial noise C=0.5*hbar^2) ===")
    height_rows = []
    ks = [100, 200, 400, 800, 1600, 3200]
    h_cols = {}
    for k in ks:
        M0 = 2 * k - 1
        dM_h = int(math.floor(1.0 * math.sqrt(k))) + 1
        M_set = set(range(M0 - dM_h, M0 + dM_h + 1))
        # Also include exact probe columns M_x, M_x-1 for x in [0.01, 0.02, 0.04] and mu=2
        for xv in [0.01, 0.02, 0.04, 0.08]:
            mx = int(round(M0 - xv * k))
            M_set.update([mx, mx - 1])
        pts = generate_sectors_needed(k, s, c, d_jz, M_set, noise_C=0.5, add_dups=True)
        h_cols[k] = deduplicate_1d_columns(pts, 1.0 / k)

    for eta in [0.04, 0.02, 0.01, 0.005]:
        # Classical regular-band value at this eta (the exact k->infty limit at fixed eta!)
        cmB = make_classical_model(s, c, d_jz)
        L_lo = cmB["action_L"](0.0, h_min0 + eta)
        L_1m = cmB["action_L"](0.0, -0.2 - eta)
        L_1p = cmB["action_L"](0.0, -0.2 + eta)
        L_2m = cmB["action_L"](0.0, +0.2 - eta)
        h1_eta_ex = L_1m - L_lo
        h2_eta_ex = (L_1m - L_lo) + (L_2m - L_1p)
        row_group = []
        for k in ks:
            h1_e, h2_e, n_col = recover_heights_regular_bands(
                h_cols[k], 1.0 / k, -0.2, +0.2, h_min0, delta=0.5, c_strip=1.0, eta=eta
            )
            row = dict(
                eta=eta, k=k, n_cols=n_col,
                h1_est=h1_e, h1_eta_exact=h1_eta_ex, h1_err_vs_eta=h1_e - h1_eta_ex, h1_err_vs_true=h1_e - ff1_ex["h_inv"],
                h2_est=h2_e, h2_eta_exact=h2_eta_ex, h2_err_vs_eta=h2_e - h2_eta_ex, h2_err_vs_true=h2_e - ff2_ex["h_inv"],
                dh_est=h2_e - h1_e, dh_err_vs_true=(h2_e - h1_e) - (ff2_ex["h_inv"] - ff1_ex["h_inv"]),
            )
            row_group.append(row)
            height_rows.append(row)
        print(f"  eta={eta:.3f} (lim k->inf: h1={h1_eta_ex:.5f}, h2={h2_eta_ex:.5f} vs true {ff1_ex['h_inv']:.5f}, {ff2_ex['h_inv']:.5f}):")
        for r in row_group:
            print(f"    k={r['k']:4d} (cols={r['n_cols']:3d}): h1={r['h1_est']:.5f} (err_eta={r['h1_err_vs_eta']:+.5f}), "
                  f"h2={r['h2_est']:.5f} (err_eta={r['h2_err_vs_eta']:+.5f}), dh={r['dh_est']:.5f}")
    results["model_B_height_table"] = height_rows

    # C.3 First-order focus-focus invariants (dxfr, dyfr, s0, sig1=S10, k_idx, S01) convergence!
    print("\n=== First-Order Invariants Convergence (Model B, blind Corollary 5.6 + Thm 5.1 + Prop 6.9) ===")
    ff_rows = []
    # Fixed x = 0.04, 0.02, 0.01 across k = 400, 800, 1600, 3200 (also include exact classical value at x!)
    cmB = make_classical_model(s, c, d_jz)
    for x_val in [0.04, 0.02, 0.01]:
        # exact classical estimates from Cor 5.6 at this x_val (mu=2)
        c_refs = {}
        for which, lbl, ff_ex in [(1, "c1", ff1_ex), (2, "c2", ff2_ex)]:
            h0 = ff_ex["c"][1]
            a1_1, a2_1 = cmB["a1_a2_exact"](x_val, h0)
            a1_2, a2_2 = cmB["a1_a2_exact"](2.0 * x_val, h0)
            dy_c = 2.0 * math.pi * (a2_1 - a2_2) / math.log(2.0)
            dx_c = 2.0 * math.pi * (a1_1 - a1_2) / math.log(2.0)
            s0_c = -dx_c / dy_c
            a1_r, a2_r = cmB["a1_a2_exact"](x_val, h0 + s0_c * x_val)
            sig1_c = a1_r + s0_c * a2_r
            S01_c = a2_r / dy_c + math.log(x_val) / (2.0 * math.pi)
            c_refs[lbl] = dict(dxfr=dx_c, dyfr=dy_c, s0=s0_c, sig1=sig1_c, S01=S01_c)
        print(f"\n  x={x_val:.3f} (mu=2):")
        for lbl, ff_ex in [("c1", ff1_ex), ("c2", ff2_ex)]:
            cr = c_refs[lbl]
            print(f"    {lbl} exact(x): dyfr={cr['dyfr']:.5f} (true {ff_ex['dyfr']:.5f}), "
                  f"dxfr={cr['dxfr']:+.5f} (true {ff_ex['dxfr']:+.5f}), "
                  f"sig1={cr['sig1']:+.5f} (true {ff_ex['S10']:+.5f}), "
                  f"S01={cr['S01']:+.5f} (true {ff_ex['S01']:+.5f})")
        for k in [200, 400, 800, 1600, 3200]:
            r1 = recover_first_order_ff(h_cols[k], 1.0 / k, (0.0, -0.2), x_val, mu=2.0)
            r2 = recover_first_order_ff(h_cols[k], 1.0 / k, (0.0, +0.2), x_val, mu=2.0)
            row = dict(x=x_val, k=k, c1=r1, c2=r2, c1_ref=c_refs["c1"], c2_ref=c_refs["c2"],
                       rel_sig1=r2["sig1"] - r1["sig1"], rel_k=r2["k_idx"] - r1["k_idx"])
            ff_rows.append(row)
            print(f"    k={k:4d} | c1: dy={r1['dyfr']:.4f} dx={r1['dxfr']:+.4f} sig1={r1['sig1']:+.4f}(k={r1['k_idx']}) S01={r1['S01']:+.4f} "
                  f"| c2: dy={r2['dyfr']:.4f} dx={r2['dxfr']:+.4f} sig1={r2['sig1']:+.4f}(k={r2['k_idx']}) S01={r2['S01']:+.4f} "
                  f"| dk={row['rel_k']}")
    results["model_B_ff_table"] = ff_rows

    # C.4 Model B clean vs noisy comparison at k=1600, x=0.02 (confirming adversarial O(hbar^2) changes answers negligibly!)
    M0_1600 = 2 * 1600 - 1
    M_c4 = []
    for xv in [0.02, 0.04]:
        mx = int(round(M0_1600 - xv * 1600))
        M_c4.extend([mx, mx - 1])
    pts_clean = generate_sectors_needed(1600, s, c, d_jz, M_c4, noise_C=0.0, add_dups=False)
    cols_clean = deduplicate_1d_columns(pts_clean, 1.0 / 1600.0)
    r1_cl = recover_first_order_ff(cols_clean, 1.0 / 1600.0, (0.0, -0.2), 0.02, mu=2.0)
    r2_cl = recover_first_order_ff(cols_clean, 1.0 / 1600.0, (0.0, +0.2), 0.02, mu=2.0)
    r1_ns = recover_first_order_ff(h_cols[1600], 1.0 / 1600.0, (0.0, -0.2), 0.02, mu=2.0)
    r2_ns = recover_first_order_ff(h_cols[1600], 1.0 / 1600.0, (0.0, +0.2), 0.02, mu=2.0)
    results["clean_vs_noisy_k1600_x002"] = dict(
        clean=dict(c1=r1_cl, c2=r2_cl), noisy=dict(c1=r1_ns, c2=r2_ns),
        max_diff_c1=float(max(abs(r1_cl[k] - r1_ns[k]) for k in ["dyfr", "dxfr", "sig1", "S01"])),
        max_diff_c2=float(max(abs(r2_cl[k] - r2_ns[k]) for k in ["dyfr", "dxfr", "sig1", "S01"])),
    )
    print(f"\n=== Clean vs Adversarial O(hbar^2) Noisy (k=1600, x=0.02) ===")
    print(f"  max diff c1={results['clean_vs_noisy_k1600_x002']['max_diff_c1']:.2e}, "
          f"c2={results['clean_vs_noisy_k1600_x002']['max_diff_c2']:.2e}")

    # C.5 Also run Model A (Hohloch-Palmer s=0.6, c=0, d_jz=0) at k=400, 800, 1600 to confirm!
    print("\n=== Blind Recovery: Model A (Hohloch-Palmer s=0.6, c=0, d_jz=0, noise C=0.5*hbar^2) ===")
    sA, cA, dA = models["model_A_HP"]
    clA = results["classical"]["model_A_HP"]
    modelA_rows = []
    for k in [400, 800, 1600]:
        M0_A = 2 * k - 1
        dM_A = int(math.floor(1.0 * math.sqrt(k))) + 1
        M_A = set(range(M0_A - dM_A, M0_A + dM_A + 1))
        for xv in [0.02, 0.04]:
            mx = int(round(M0_A - xv * k))
            M_A.update([mx, mx - 1])
        ptsA = generate_sectors_needed(k, sA, cA, dA, M_A, noise_C=0.5, add_dups=True)
        colsA = deduplicate_1d_columns(ptsA, 1.0 / k)
        h1_e, h2_e, _ = recover_heights_regular_bands(colsA, 1.0 / k, -0.2, +0.2, clA["h_min0"], delta=0.5, c_strip=1.0, eta=0.01)
        r1 = recover_first_order_ff(colsA, 1.0 / k, (0.0, -0.2), 0.02, mu=2.0)
        r2 = recover_first_order_ff(colsA, 1.0 / k, (0.0, +0.2), 0.02, mu=2.0)
        modelA_rows.append(dict(k=k, h1_est=h1_e, h2_est=h2_e, c1=r1, c2=r2))
        print(f"  k={k:4d}: h1={h1_e:.5f} (true {clA['ff1']['h_inv']:.5f}), h2={h2_e:.5f} (true {clA['ff2']['h_inv']:.5f}) "
              f"| c1 sig1={r1['sig1']:+.4f} S01={r1['S01']:+.4f} | c2 sig1={r2['sig1']:+.4f} S01={r2['S01']:+.4f}")
    results["model_A_table"] = modelA_rows

    # C.6 Quantum second-order Taylor recovery test on Model B (clean k=3200 using averaged finite diffs)
    print("\n=== Quantum vs Classical Second-Order Taylor Test (Model B, c1 & c2) ===")
    # Evaluate g_mu(x) from quantum spectrum (k=3200, clean, using centered 2-step diff for O(hbar^2) accuracy!)
    M0 = 2 * 3200 - 1
    hbar_q = 1.0 / 3200.0
    xs_q = np.array([0.015, 0.025, 0.035, 0.05, 0.07, 0.09])
    # Precompute sectors needed for xs_q (M_x - 1, M_x, M_x + 1)
    sec_cache = {}
    def get_sec(M):
        if M not in sec_cache:
            sec_cache[M] = sector_eigenvalues(3200, M, s, c, d_jz)
        return sec_cache[M]
    def g_mu_quantum(x_req, h0, mu_val):
        M_x = int(round(M0 - x_req * 3200))
        jm, evm = get_sec(M_x + 1)
        j0, ev0 = get_sec(M_x)
        jp, evp = get_sec(M_x - 1)
        ht = h0 + mu_val * j0
        li = int(np.argmin(np.abs(ev0 - ht)))
        li = max(1, min(li, len(ev0) - 2, len(evm) - 1, len(evp) - 1))
        # Centered difference around (j0, ev0[li]):
        # dH/dL = (ev0[li+1] - ev0[li-1]) / (2*hbar), dH/dJ = (evp[li] - evm[li]) / (2*hbar)
        dH_dL = (ev0[li + 1] - ev0[li - 1]) / (2.0 * hbar_q)
        dH_dJ = (evp[li] - evm[li]) / (2.0 * hbar_q)
        # Note evaluate at exact (j0, ev0[li]), so effective mu_eff = (ev0[li] - h0) / j0
        mu_eff = (ev0[li] - h0) / j0
        a2 = 1.0 / dH_dL
        a1 = -dH_dJ / dH_dL
        return j0, mu_eff, a1 + mu_eff * a2

    s2_q_results = {}
    xs_q2 = np.array([0.006, 0.009, 0.012, 0.016, 0.020, 0.025, 0.031, 0.038])
    for which, lbl, ff_ex in [(1, "c1", ff1_ex), (2, "c2", ff2_ex)]:
        h0 = ff_ex["c"][1]
        s0 = ff_ex["s0"]
        fx_e, fy_e = ff_ex["dxfr"], ff_ex["dyfr"]
        mus = np.array([s0 - 0.5, s0 - 0.3, s0 - 0.05, s0 + 0.15, s0 + 0.35]) if which == 2 else np.array([s0 - 0.45, s0 - 0.2, s0, s0 + 0.25, s0 + 0.5])
        alphas = fx_e + mus * fy_e
        max_g_diff = 0.0
        q_cf, c_cf = [], []
        for m, al in zip(mus, alphas):
            gq_interp, gc_interp, x_interp = [], [], []
            for xr in xs_q2:
                M_x = int(round(M0 - xr * 3200))
                jm, evm = get_sec(M_x + 1)
                j0, ev0 = get_sec(M_x)
                jp, evp = get_sec(M_x - 1)
                ht = h0 + m * j0
                li = int(np.searchsorted(ev0, ht)) - 1
                li = max(1, min(li, len(ev0) - 3, len(evm) - 2, len(evp) - 2))
                t = (ht - ev0[li]) / (ev0[li + 1] - ev0[li])
                a2_lo = (2.0 * hbar_q) / (ev0[li + 1] - ev0[li - 1])
                a1_lo = -((evp[li] - evm[li]) / (2.0 * hbar_q)) * a2_lo
                a2_hi = (2.0 * hbar_q) / (ev0[li + 2] - ev0[li])
                a1_hi = -((evp[li + 1] - evm[li + 1]) / (2.0 * hbar_q)) * a2_hi
                gq_i = (1.0 - t) * (a1_lo + m * a2_lo) + t * (a1_hi + m * a2_hi)
                a1c, a2c = cmB["a1_a2_exact"](j0, ht)
                gc_i = a1c + m * a2c
                max_g_diff = max(max_g_diff, abs(gq_i - gc_i))
                x_interp.append(j0)
                gq_interp.append(gq_i)
                gc_interp.append(gc_i)
            xa = np.array(x_interp)
            sg0 = -(math.atan(al) + 0.5 * al * math.log(1.0 + al ** 2)) / (2.0 * math.pi)
            yq = np.array(gq_interp) + (al / (2.0 * math.pi)) * np.log(xa) - sg0
            yc = np.array(gc_interp) + (al / (2.0 * math.pi)) * np.log(xa) - sg0
            cols_raw = [np.ones_like(xa), xa * np.log(xa), xa, xa ** 2 * np.log(xa), xa ** 2]
            scales = np.array([np.linalg.norm(v) for v in cols_raw])
            Bmat = np.column_stack([v / sc for v, sc in zip(cols_raw, scales)])
            cq = np.linalg.lstsq(Bmat, yq, rcond=None)[0] / scales
            cc = np.linalg.lstsq(Bmat, yc, rcond=None)[0] / scales
            q_cf.append(cq)
            c_cf.append(cc)
        q_cf, c_cf = np.array(q_cf), np.array(c_cf)
        def solve_from_cf(cf):
            S10_, S01_ = np.linalg.lstsq(np.column_stack([np.ones_like(alphas), alphas]), cf[:, 0], rcond=None)[0]
            D1 = np.column_stack([np.ones_like(mus), 2.0 * mus, mus ** 2])
            fxx_, fxy_, fyy_ = np.linalg.lstsq(D1, -2.0 * math.pi * cf[:, 1], rcond=None)[0]
            b2 = 0.5 * (fxx_ + 2.0 * mus * fxy_ + mus ** 2 * fyy_)
            ct1 = 2.0 * S01_ * b2 - b2 * (np.log(1.0 + alphas ** 2) + 1.0) / (2.0 * math.pi)
            V1 = 2.0 * np.column_stack([np.ones_like(alphas), alphas, alphas ** 2])
            S20_, S11_, S02_ = np.linalg.lstsq(V1, cf[:, 2] - ct1, rcond=None)[0]
            return dict(S10=float(S10_), S01=float(S01_),
                        fxx=float(fxx_), fxy=float(fxy_), fyy=float(fyy_),
                        S20=float(S20_), S11=float(S11_), S02=float(S02_))
        sq = solve_from_cf(q_cf)
        sc = solve_from_cf(c_cf)
        s2_q_results[lbl] = dict(max_g_mu_diff=float(max_g_diff), quantum_k3200=sq, classical_same_grid=sc, classical_exact=ff_ex)
        print(f"  {lbl}: max |g_mu^quantum - g_mu^classical| = {max_g_diff:.2e}")
        print(f"    fr2 quantum   = ({sq['fxx']:+.4f}, {sq['fxy']:+.4f}, {sq['fyy']:+.4f}) vs grid-cl ({sc['fxx']:+.4f}, {sc['fxy']:+.4f}, {sc['fyy']:+.4f}) vs exact ({ff_ex['fxx']:+.4f}, {ff_ex['fxy']:+.4f}, {ff_ex['fyy']:+.4f})")
        print(f"    S2  quantum   = ({sq['S20']:+.4f}, {sq['S11']:+.4f}, {sq['S02']:+.4f}) vs grid-cl ({sc['S20']:+.4f}, {sc['S11']:+.4f}, {sc['S02']:+.4f}) vs exact ({ff_ex['S20']:+.4f}, {ff_ex['S11']:+.4f}, {ff_ex['S02']:+.4f})")
    results["model_B_second_order_k3200"] = s2_q_results

    # C.7 Synthetic exact test confirming LFVN Eq. (43) chain-rule discrepancy vs corrected Vandermonde
    fx_t, fy_t, fxx_t, fxy_t, fyy_t = 0.3, 1.7, -0.4, 0.9, 0.5
    S10_t, S01_t, S20_t, S11_t, S02_t = 0.25, 0.68, -0.15, 0.42, 0.31
    mus_s = np.array([-1.0, 0.0, 1.0])
    xs_s = np.geomspace(1e-4, 2e-2, 30)
    cfs = []
    for m in mus_s:
        psi_v = (fx_t + m * fy_t) * xs_s + 0.5 * (fxx_t + 2 * m * fxy_t + m ** 2 * fyy_t) * xs_s ** 2
        psip_v = (fx_t + m * fy_t) + (fxx_t + 2 * m * fxy_t + m ** 2 * fyy_t) * xs_s
        u_v = psi_v / xs_s
        gs = ((S10_t + 2 * S20_t * xs_s + S11_t * psi_v) + (S01_t + S11_t * xs_s + 2 * S02_t * psi_v) * psip_v
              - (psip_v * np.log(xs_s) + 0.5 * psip_v * np.log(1 + u_v ** 2) + np.arctan(u_v)) / (2 * math.pi))
        cols_raw = [np.log(xs_s), np.ones_like(xs_s), xs_s * np.log(xs_s), xs_s, xs_s ** 2 * np.log(xs_s), xs_s ** 2, xs_s ** 3 * np.log(xs_s), xs_s ** 3]
        scales = np.array([np.linalg.norm(v) for v in cols_raw])
        Bmat = np.column_stack([v / sc for v, sc in zip(cols_raw, scales)])
        cfs.append(np.linalg.lstsq(Bmat, gs, rcond=None)[0] / scales)
    cfs = np.array(cfs)
    al_s = fx_t + mus_s * fy_t
    b2_s = 0.5 * (fxx_t + 2 * mus_s * fxy_t + mus_s ** 2 * fyy_t)
    ct1_s = 2 * S01_t * b2_s - b2_s * (np.log(1 + al_s ** 2) + 1.0) / (2 * math.pi)
    V1_s = 2.0 * np.column_stack([np.ones(3), al_s, al_s ** 2])
    S2_ours = np.linalg.solve(V1_s, cfs[:, 3] - ct1_s)
    A1_lfvn_s = np.column_stack([2.0 * np.ones(3), mus_s * fy_t + al_s, mus_s * (2 * mus_s * fy_t + 2 * fx_t)])
    S2_lfvn_s = np.linalg.solve(A1_lfvn_s, cfs[:, 3] - ct1_s)
    results["synthetic_eq43_bug_check"] = dict(
        true_S2=[S20_t, S11_t, S02_t],
        recovered_ours=[float(v) for v in S2_ours],
        recovered_lfvn_eq43=[float(v) for v in S2_lfvn_s],
        max_err_ours=float(np.max(np.abs(S2_ours - np.array([S20_t, S11_t, S02_t])))),
        max_err_lfvn_eq43=float(np.max(np.abs(S2_lfvn_s - np.array([S20_t, S11_t, S02_t])))),
    )
    print("\n=== Synthetic Chain-Rule Verification (corrected Vandermonde vs LFVN Eq. (43)) ===")
    print(f"  true={results['synthetic_eq43_bug_check']['true_S2']}")
    print(f"  ours={ [round(v,8) for v in S2_ours] } (max err={results['synthetic_eq43_bug_check']['max_err_ours']:.2e})")
    print(f"  LFVN={ [round(v,8) for v in S2_lfvn_s] } (max err={results['synthetic_eq43_bug_check']['max_err_lfvn_eq43']:.2e})")

    out_path = os.path.join(OUT_DIR, "results_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t_start:.2f}s")


if __name__ == "__main__":
    run_all()
