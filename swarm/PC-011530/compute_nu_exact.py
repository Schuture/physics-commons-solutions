#!/usr/bin/env python3
"""
compute_nu_exact.py - Exact SO(3)-invariant largest empty angular cone cosine nu_cone(i)
via polar-polytope facet duality (scipy.spatial.ConvexHull).

Theorem (exact for purely repulsive equilibrium packings):
    For any non-rattler particle i with unit neighbor vectors U = {n_ij} (f_ij > 0)
    satisfying force balance sum_j f_ij n_ij = 0, the origin lies strictly in int(conv(U)).
    Therefore the minimax empty-cone cosine
        nu_cone(i) = min_{q in S^2} max_j (q . n_ij)
    satisfies nu_cone(i) = min_f d_f > 0, where d_f = -b_f > 0 are the perpendicular
    distances from 0 to the facets of conv(U) (with outward unit normals q_f),
    and the minimizing direction is the outward normal q_1* of the closest facet.
    Proof: for any unit q, max_j (q . n_ij) = h_{conv(U)}(q) (the support function).
    Since 0 in int(conv(U)), the minimum of h_P(q) over |q|=1 equals the inradius
    of P centered at 0, which equals the minimum distance from 0 to a supporting
    hyperplane (facet) of P, attained at that facet's outward unit normal.

Also provides clamped 3x3 Einstein Hessian H_ii (for |c1_axis| alignment checks) and
Fibonacci-sphere comparison utilities.
"""
import os, sys, struct
import numpy as np
from scipy.spatial import ConvexHull

XC = 1.25
EPS_NA = 0.2
XC2 = XC * XC
XC12 = XC ** 12
C0 = -28.0 / XC12
C2 = 48.0 / (XC12 * XC2)
C4 = -21.0 / (XC12 * XC2 * XC2)


def load_is_bin(path):
    with open(path, "rb") as f:
        N = struct.unpack("<i", f.read(4))[0]
        L, E = struct.unpack("<dd", f.read(16))
        sig = np.fromfile(f, dtype=np.float64, count=N)
        r = np.fromfile(f, dtype=np.float64, count=3 * N).reshape(N, 3)
    return N, L, E, sig, r


def contact_unit_vectors(r, sig, L, i):
    """Return unit vectors n_ij pointing FROM particle i TO contacting neighbors j."""
    d = r - r[i][None, :]
    d -= L * np.rint(d / L)
    r2 = np.sum(d * d, axis=1)
    sij = 0.5 * (sig[i] + sig) * (1.0 - EPS_NA * np.abs(sig[i] - sig))
    rc2 = (XC * sij) ** 2
    mask = (r2 < rc2) & (r2 > 1e-24)
    dist = np.sqrt(r2[mask])
    return d[mask] / dist[:, None], dist, sij[mask]


def clamped_hessian_3x3(r, sig, L, i):
    """Exact 3x3 clamped Einstein Hessian block H_ii = d^2 V / dr_i^2."""
    u, dist, sij = contact_unit_vectors(r, sig, L, i)
    x = dist / sij
    x2 = x * x
    ix = 1.0 / x
    ix2 = ix * ix
    ix12 = ix2 ** 6
    dv_dx = -12.0 * ix12 * ix + 2.0 * C2 * x + 4.0 * C4 * x * x2
    d2v_dx2 = 156.0 * ix12 * ix2 + 2.0 * C2 + 12.0 * C4 * x2
    k_rad = d2v_dx2 / (sij * sij)
    k_trn = dv_dx / (sij * dist)
    H = np.zeros((3, 3), dtype=np.float64)
    for m in range(len(dist)):
        um = u[m]
        H += (k_rad[m] - k_trn[m]) * np.outer(um, um) + k_trn[m] * np.eye(3)
    return H


def exact_nu_and_facets(U, top_k=2):
    """
    Given U (m x 3 unit vectors from i to neighbors), return:
      nu_exact: min_{q in S^2} max_j (q . u_j)
      in_hull: True if 0 is strictly inside conv(U)
      q_top: list of up to top_k distinct outward facet normals sorted by ascending d_f
      d_top: corresponding facet distances d_f = max_j (q_f . u_j)
    """
    if len(U) < 4:
        return -1.0, False, [np.array([1.0, 0.0, 0.0])], [-1.0]
    try:
        hull = ConvexHull(U)
    except Exception:
        return -1.0, False, [np.array([1.0, 0.0, 0.0])], [-1.0]
    eq = hull.equations  # n . x + b <= 0 for all x in conv(U), |n|=1
    # 0 strictly inside conv(U) <=> all b < 0
    b = eq[:, 3]
    in_hull = bool(np.all(b < -1e-12))
    dists = -b  # exact max_j (n_f . u_j) for facet f
    # Deduplicate coplanar facets (scipy triangulates polygonal facets)
    order = np.argsort(dists)
    q_top, d_top = [], []
    for idx in order:
        nf = eq[idx, :3]
        df = float(dists[idx])
        if any(float(np.dot(nf, q)) > 1.0 - 1e-9 for q in q_top):
            continue
        q_top.append(nf.copy())
        d_top.append(df)
        if len(q_top) >= top_k:
            break
    # Exact minimax over S^2 equals min facet distance when 0 in int(conv(U)).
    nu_exact = float(d_top[0])
    # Double-check fallback if degenerate boundary case ever occurred
    if not in_hull:
        # Take exact max_j (q_f . u_j) across facet normals (plus antipodes)
        cand = np.vstack([eq[:, :3], -eq[:, :3]])
        vals = np.max(cand @ U.T, axis=1)
        j0 = int(np.argmin(vals))
        nu_exact = float(vals[j0])
        q_top = [cand[j0].copy()]
        d_top = [nu_exact]
    return nu_exact, in_hull, q_top, d_top


def compute_nu_exact_for_is(r, sig, L, active=None):
    """Compute exact nu_cone(i) for all particles in one IS (0.0 for inactive rattlers)."""
    N = len(sig)
    out = np.zeros(N, dtype=np.float64)
    in_hull_ok = 0
    n_act = 0
    for i in range(N):
        if active is not None and not active[i]:
            continue
        n_act += 1
        U, _, _ = contact_unit_vectors(r, sig, L, i)
        nu, ok, _, _ = exact_nu_and_facets(U, top_k=1)
        out[i] = nu
        if ok:
            in_hull_ok += 1
    return out, in_hull_ok, n_act


def fibonacci_sphere(M):
    idx = np.arange(M, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / M)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("is_bin", help="Single .bin inherent structure file to inspect")
    ap.add_argument("--particle", type=int, default=-1)
    args = ap.parse_args()
    N, L, E, sig, r = load_is_bin(args.is_bin)
    if args.particle >= 0:
        U, _, _ = contact_unit_vectors(r, sig, L, args.particle)
        nu, ok, qt, dt = exact_nu_and_facets(U, top_k=3)
        print(f"particle={args.particle} z={len(U)} in_hull={ok} nu_exact={nu:.10f} d_top={dt}")
    else:
        nu, ok, na = compute_nu_exact_for_is(r, sig, L)
        print(f"N={N} L={L:.4f} E/N={E/N:.6f} in_hull={ok}/{na} med_nu={np.median(nu):.6f} min_nu={np.min(nu):.6f}")
