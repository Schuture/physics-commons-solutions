#!/usr/bin/env python3
"""Independent topological & divergence-free verification checks for PC-004825:

1. Exact discrete cube-surface solid-angle Poincare-Hopf degree scan (independent
   of Newton root finding) across EVERY valid ref=3 cell (plus 2x2x2 trilinear
   subdivision of low-|B| cells) in Event A's upper box (1052-1064 s), providing
   an exhaustive topological certificate that zero nulls exist before t = 1056 s.
2. Independent exact minimum-L2 Helmholtz-Hodge centered-divergence projection
   (solving (D D^T) lambda = D B via conjugate gradient to machine precision,
   driving centered |div(B)| -> ~1e-12 on every interior ref=3 cell) across
   Event A (1055-1072 s), cross-checking our SOR ladder for first cleaned nulls
   and the transient t = 1064 s macro-separator.
3. Full 3D null separatrix (fan surface + both spine lines) intersection audit
   against the flux-limiting southern X-line X_S in Events A and B, testing
   whether X_S lies on ANY null's separatrix curtain (not just null-to-null
   separators).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from numba import njit
from scipy import sparse
from scipy.sparse.linalg import cg

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import isolated_rope_flux, mp_profile_2d, sep_voltage_and_curve

RE = topo3d.RE


# ---------------------------------------------------------------------------
# Module 1: Exact Solid-Angle Poincare-Hopf Degree Scan (No Newton Solver)
# ---------------------------------------------------------------------------
@njit
def _tri_solid_angle(a0, a1, a2, b0, b1, b2, c0, c1, c2):
    na = np.sqrt(a0 * a0 + a1 * a1 + a2 * a2)
    nb = np.sqrt(b0 * b0 + b1 * b1 + b2 * b2)
    nc = np.sqrt(c0 * c0 + c1 * c1 + c2 * c2)
    if na < 1e-30 or nb < 1e-30 or nc < 1e-30:
        return 0.0
    a0 /= na; a1 /= na; a2 /= na
    b0 /= nb; b1 /= nb; b2 /= nb
    c0 /= nc; c1 /= nc; c2 /= nc
    # a . (b x c)
    cx = b1 * c2 - b2 * c1
    cy = b2 * c0 - b0 * c2
    cz = b0 * c1 - b1 * c0
    num = a0 * cx + a1 * cy + a2 * cz
    den = 1.0 + (a0 * b0 + a1 * b1 + a2 * b2) + (b0 * c0 + b1 * c1 + b2 * c2) + (c0 * a0 + c1 * a1 + c2 * a2)
    return 2.0 * np.arctan2(num, den)


@njit
def _cube_deg_pair(v):
    """Return (deg_A, deg_B) for an 8x3 array of corner vectors:
    0:(000), 1:(100), 2:(010), 3:(110), 4:(001), 5:(101), 6:(011), 7:(111).
    Outward-oriented faces:
      x=0: (0,4,6,2), x=1: (1,3,7,5)
      y=0: (0,1,5,4), y=1: (2,6,7,3)
      z=0: (0,2,3,1), z=1: (4,5,7,6)
    """
    faces = np.array([
        [0, 4, 6, 2],
        [1, 3, 7, 5],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 2, 3, 1],
        [4, 5, 7, 6],
    ], dtype=np.int64)
    omA = 0.0
    omB = 0.0
    for f in range(6):
        q0, q1, q2, q3 = faces[f, 0], faces[f, 1], faces[f, 2], faces[f, 3]
        omA += _tri_solid_angle(v[q0, 0], v[q0, 1], v[q0, 2],
                                v[q1, 0], v[q1, 1], v[q1, 2],
                                v[q2, 0], v[q2, 1], v[q2, 2])
        omA += _tri_solid_angle(v[q0, 0], v[q0, 1], v[q0, 2],
                                v[q2, 0], v[q2, 1], v[q2, 2],
                                v[q3, 0], v[q3, 1], v[q3, 2])
        omB += _tri_solid_angle(v[q1, 0], v[q1, 1], v[q1, 2],
                                v[q2, 0], v[q2, 1], v[q2, 2],
                                v[q3, 0], v[q3, 1], v[q3, 2])
        omB += _tri_solid_angle(v[q1, 0], v[q1, 1], v[q1, 2],
                                v[q3, 0], v[q3, 1], v[q3, 2],
                                v[q0, 0], v[q0, 1], v[q0, 2])
    inv4pi = 1.0 / (4.0 * np.pi)
    return omA * inv4pi, omB * inv4pi


@njit
def _trilin_corner(v8, u, vv, w):
    out = np.empty(3)
    for p in range(3):
        c00 = v8[0, p] * (1.0 - u) + v8[1, p] * u
        c10 = v8[2, p] * (1.0 - u) + v8[3, p] * u
        c01 = v8[4, p] * (1.0 - u) + v8[5, p] * u
        c11 = v8[6, p] * (1.0 - u) + v8[7, p] * u
        c0 = c00 * (1.0 - vv) + c10 * vv
        c1 = c01 * (1.0 - vv) + c11 * vv
        out[p] = c0 * (1.0 - w) + c1 * w
    return out


@njit
def scan_solid_angle_box(B, x0, y0, z0, h, ymin_m, ymax_m, zmin_m, zmax_m, sub_b_thresh=4.0):
    """Exhaustive solid-angle degree scan of ALL valid cells in box + 2x2x2 sub-cell scan
    on any cell with min corner |B| < sub_b_thresh or component sign change.
    """
    nx, ny, nz, _ = B.shape
    n_scanned = 0
    n_degA = 0
    n_degB = 0
    n_sub_scanned = 0
    n_sub_degA = 0
    n_sub_degB = 0
    min_b_corner = 1e30
    v = np.empty((8, 3))
    vs = np.empty((8, 3))

    for i in range(nx - 1):
        for j in range(ny - 1):
            yc = y0 + (j + 0.5) * h
            if yc < ymin_m or yc > ymax_m:
                continue
            for k in range(nz - 1):
                zc = z0 + (k + 0.5) * h
                if zc < zmin_m or zc > zmax_m:
                    continue
                ok = True
                bmin = 1e30
                for idx in range(8):
                    di = idx & 1
                    dj = (idx >> 1) & 1
                    dk = (idx >> 2) & 1
                    bx = B[i + di, j + dj, k + dk, 0]
                    by = B[i + di, j + dj, k + dk, 1]
                    bz = B[i + di, j + dj, k + dk, 2]
                    if not (np.isfinite(bx) and np.isfinite(by) and np.isfinite(bz)):
                        ok = False
                        break
                    v[idx, 0] = bx; v[idx, 1] = by; v[idx, 2] = bz
                    bm = np.sqrt(bx * bx + by * by + bz * bz)
                    if bm < bmin:
                        bmin = bm
                if not ok:
                    continue
                n_scanned += 1
                if bmin < min_b_corner:
                    min_b_corner = bmin
                dA, dB = _cube_deg_pair(v)
                if abs(dA) > 0.5:
                    n_degA += 1
                if abs(dB) > 0.5:
                    n_degB += 1

                # Also check 2x2x2 trilinear subdivision if low |B| or sign change
                sc = True
                for p in range(3):
                    lo = v[0, p]; hi = v[0, p]
                    for idx in range(1, 8):
                        if v[idx, p] < lo:
                            lo = v[idx, p]
                        if v[idx, p] > hi:
                            hi = v[idx, p]
                    if lo > 0.0 or hi < 0.0:
                        sc = False
                        break
                if sc or bmin < sub_b_thresh:
                    n_sub_scanned += 1
                    for si in range(2):
                        for sj in range(2):
                            for sk in range(2):
                                for idx in range(8):
                                    u = 0.5 * (si + (idx & 1))
                                    vv = 0.5 * (sj + ((idx >> 1) & 1))
                                    w = 0.5 * (sk + ((idx >> 2) & 1))
                                    vs[idx] = _trilin_corner(v, u, vv, w)
                                sdA, sdB = _cube_deg_pair(vs)
                                if abs(sdA) > 0.5:
                                    n_sub_degA += 1
                                if abs(sdB) > 0.5:
                                    n_sub_degB += 1
    return n_scanned, n_degA, n_degB, n_sub_scanned, n_sub_degA, n_sub_degB, min_b_corner


def run_solid_angle_certificate(snaps_dir):
    print("\n=== Module 1: Exact Solid-Angle Poincare-Hopf Degree Certificate ===", flush=True)
    times = [1052, 1054, 1055, 1056, 1057, 1058, 1062, 1063, 1064]
    out = []
    for t_int in times:
        d = np.load(snaps_dir / f"fha_{t_int:04d}.npz")
        t = float(d["time"])
        g = topo3d.build_ref3_grid(d)
        m = g["meta"]
        zc = 1.4 + 0.045 * (t - 1056.0)
        z_lo, z_hi = max(0.5, zc - 1.5), zc + 1.5

        n_sc, dA, dB, n_sub, sdA, sdB, bmin = scan_solid_angle_box(
            g["B"], m["x0"], m["y0"], m["z0"], m["h"],
            -3.5 * RE, 3.5 * RE, z_lo * RE, z_hi * RE, 4.0,
        )
        # Strict [1.0, 4.0] box excluding pre-existing northern separator above z=3.4 for clean local check
        n_sc_u, dA_u, dB_u, _, sdA_u, sdB_u, bmin_u = scan_solid_angle_box(
            g["B"], m["x0"], m["y0"], m["z0"], m["h"],
            -3.5 * RE, 3.5 * RE, 1.0 * RE, 3.3 * RE, 4.0,
        )
        nulls_newton = [
            n for n in topo3d.find_nulls(g, sigma=0.0)
            if -3.5 <= n["pos_RE"][1] <= 3.5 and z_lo <= n["pos_RE"][2] <= z_hi
        ]
        row = {
            "t": round(t, 3),
            "comov_z": [round(z_lo, 2), round(z_hi, 2)],
            "n_cells_scanned": int(n_sc),
            "degA_nonzero_cells": int(dA),
            "degB_nonzero_cells": int(dB),
            "sub2x2x2_checked_cells": int(n_sub),
            "sub2x2x2_degA_nonzero": int(sdA),
            "sub2x2x2_degB_nonzero": int(sdB),
            "min_corner_B_nT": round(float(bmin), 3),
            "newton_nulls_comov": len(nulls_newton),
            "upper_1_3p3_degA": int(dA_u),
            "upper_1_3p3_degB": int(dB_u),
            "upper_1_3p3_sub_degA": int(sdA_u),
            "upper_1_3p3_sub_degB": int(sdB_u),
        }
        out.append(row)
        print(f"  t={t:6.1f} scanned={n_sc:5d} deg(A,B)=({dA},{dB}) sub2=({sdA},{sdB}) "
              f"newton={len(nulls_newton)} min|B|={bmin:.2f} nT | [1,3.3]: deg=({dA_u},{dB_u}) sub=({sdA_u},{sdB_u})",
              flush=True)
    return out


# ---------------------------------------------------------------------------
# Module 2: Exact Minimum-L2 Helmholtz-Hodge Centered-Divergence Projection
# ---------------------------------------------------------------------------
def exact_min_l2_divB_project(B, h, rtol=1e-12, maxiter=2000):
    """Project B onto the EXACT kernel of the 2nd-order centered divergence operator D
    on all interior valid cells of B, minimizing ||B_new - B||_2:
        B_new = B - D^T (D D^T)^{-1} (D B).
    Drives centered |div_c(B_new)| -> ~1e-12 on every interior cell simultaneously.
    """
    valid = np.all(np.isfinite(B), axis=-1)
    nx, ny, nz = valid.shape
    interior = np.zeros_like(valid)
    interior[1:-1, 1:-1, 1:-1] = (
        valid[1:-1, 1:-1, 1:-1]
        & valid[2:, 1:-1, 1:-1] & valid[:-2, 1:-1, 1:-1]
        & valid[1:-1, 2:, 1:-1] & valid[1:-1, :-2, 1:-1]
        & valid[1:-1, 1:-1, 2:] & valid[1:-1, 1:-1, :-2]
    )
    # Assign compact integer IDs to valid cells (for columns 3*N_val) and interior cells (rows M)
    val_id = np.full((nx, ny, nz), -1, dtype=np.int32)
    val_coords = np.argwhere(valid)
    n_val = len(val_coords)
    val_id[valid] = np.arange(n_val, dtype=np.int32)

    ii, jj, kk = np.nonzero(interior)
    m_rows = len(ii)
    row_idx = np.arange(m_rows, dtype=np.int32)

    # Build sparse centered divergence matrix D (shape m_rows x 3*n_val)
    # Scale by 2*h so entries are +-1 (exact same projection, better conditioning!)
    rows = np.concatenate([row_idx] * 6)
    cols = np.concatenate([
        3 * val_id[ii + 1, jj, kk] + 0,
        3 * val_id[ii - 1, jj, kk] + 0,
        3 * val_id[ii, jj + 1, kk] + 1,
        3 * val_id[ii, jj - 1, kk] + 1,
        3 * val_id[ii, jj, kk + 1] + 2,
        3 * val_id[ii, jj, kk - 1] + 2,
    ])
    vals = np.concatenate([
        np.ones(m_rows), -np.ones(m_rows),
        np.ones(m_rows), -np.ones(m_rows),
        np.ones(m_rows), -np.ones(m_rows),
    ])
    D = sparse.csr_matrix((vals, (rows, cols)), shape=(m_rows, 3 * n_val))

    b_vec = B[valid].reshape(-1)
    rhs = D @ b_vec
    A = (D @ D.T).tocsr()
    # Jacobi preconditioner (diagonal of D D^T is identically 6 on every row)
    M_inv = sparse.diags(1.0 / A.diagonal())
    lam, info = cg(A, rhs, rtol=rtol, maxiter=maxiter, M=M_inv)
    db_vec = D.T @ lam
    b_new = b_vec - db_vec
    B_out = B.copy()
    B_out[valid] = b_new.reshape(n_val, 3)

    # Measure normalized divergence residual before & after
    def div_med(Bf):
        dx = (Bf[2:, 1:-1, 1:-1, 0] - Bf[:-2, 1:-1, 1:-1, 0]) / (2 * h)
        dy = (Bf[1:-1, 2:, 1:-1, 1] - Bf[1:-1, :-2, 1:-1, 1]) / (2 * h)
        dz = (Bf[1:-1, 1:-1, 2:, 2] - Bf[1:-1, 1:-1, :-2, 2]) / (2 * h)
        div = np.abs(dx + dy + dz)
        norm = np.abs(dx) + np.abs(dy) + np.abs(dz)
        sel = interior[1:-1, 1:-1, 1:-1] & (norm > 1e-6)
        return float(np.median(div[sel] / norm[sel])), float(np.max(div[sel] / norm[sel]))

    d_bef, dmax_bef = div_med(B)
    d_aft, dmax_aft = div_med(B_out)
    dB_mag = np.linalg.norm((B_out - B)[valid], axis=-1)
    stats = {
        "cg_info": int(info),
        "n_interior": int(m_rows),
        "div_med_before": round(d_bef, 5),
        "div_med_after": float(f"{d_aft:.3e}"),
        "div_max_after": float(f"{dmax_aft:.3e}"),
        "dB_med_nT": round(float(np.median(dB_mag)), 4),
        "dB_p95_nT": round(float(np.percentile(dB_mag, 95)), 4),
    }
    return B_out, stats


def run_helmholtz_hodge_audit(snaps_dir):
    print("\n=== Module 2: Exact Minimum-L2 Helmholtz-Hodge div(B)->0 Audit ===", flush=True)
    times = [1055, 1056, 1057, 1058, 1062, 1063, 1064, 1070, 1072]
    out = []
    for t_int in times:
        d = np.load(snaps_dir / f"fha_{t_int:04d}.npz")
        t = float(d["time"])
        g = topo3d.build_ref3_grid(d)
        m = g["meta"]
        zc = 1.4 + 0.045 * (t - 1056.0)
        z_lo, z_hi = max(0.5, zc - 1.5), zc + 1.5

        B_hh, stats = exact_min_l2_divB_project(g["B"], m["h"])
        g_hh = dict(g)
        g_hh["B"] = B_hh

        # Strict [1, 4] flux + isolated comoving flux
        mp14 = mp_profile_2d(g_hh, (-3.5, 3.5), (0.0, 5.2))
        rf14 = isolated_rope_flux(mp14, m["h"], 2.3, z_half_search=1.2, z_o_bounds=(1.0, 4.0))
        mp_c = mp_profile_2d(g_hh, (-3.5, 3.5), (z_lo - 2.0, z_hi + 2.0))
        rf_c = isolated_rope_flux(mp_c, m["h"], zc, z_half_search=1.5, z_o_bounds=(max(1.0, z_lo), z_hi))

        nulls = topo3d.find_nulls(g_hh, sigma=0.0)
        nb = [n for n in nulls if -3.5 <= n["pos_RE"][1] <= 3.5 and z_lo <= n["pos_RE"][2] <= z_hi]
        n_flip = sum(1 for n in nb if n["flip_AB"])
        max_div_null = max((n["divB_rel"] for n in nb), default=0.0)

        seps_by_hit = {}
        for hf in (0.60, 0.75):
            seps_all = topo3d.trace_separators(g_hh, nulls, n_ring=360, r0_fac=0.15,
                                               hit_fac=hf, ds_fac=0.15, max_steps=1200, sigma=0.0)
            uniq = {}
            for s in seps_all:
                k = (s["B"], s["A"])
                if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
                    uniq[k] = s
            box_set = {id(n) for n in nb}
            vsig = 0.0
            n_mac = 0
            for s in uniq.values():
                na, nbn = nulls[s["A"]], nulls[s["B"]]
                if (id(na) in box_set) or (id(nbn) in box_set):
                    if np.linalg.norm(na["pos"] - nbn["pos"]) / m["h"] >= 1.5:
                        n_mac += 1
                        vs, va, _, _ = sep_voltage_and_curve(g_hh, s, nulls, sigma=0.0)
                        if np.isfinite(vs):
                            vsig += abs(vs)
            seps_by_hit[f"hit_{hf:.2f}"] = {"n_sep": n_mac, "Vsig_kV": round(vsig, 2)}

        row = {
            "t": round(t, 3),
            "hh_stats": stats,
            "phi_1_4_MWb": round(rf14["phi_pol_MWb"], 4),
            "phi_iso_MWb": round(rf_c["phi_pol_MWb"], 4),
            "n_null_comov": len(nb),
            "n_X": sum(1 for n in nb if n["geom"].startswith("X")),
            "n_O": sum(1 for n in nb if n["geom"].startswith("O")),
            "n_flip_AB": n_flip,
            "max_null_divB_rel": round(float(max_div_null), 5),
            "seps": seps_by_hit,
        }
        out.append(row)
        print(f"  t={t:6.1f} divB:{stats['div_med_before']:.4f}->{stats['div_med_after']:.1e} "
              f"dB_med={stats['dB_med_nT']:.3f} nT phi14={rf14['phi_pol_MWb']:.4f} "
              f"N={len(nb)}(X={row['n_X']},O={row['n_O']},flp={n_flip}) "
              f"S(0.60/0.75)={seps_by_hit['hit_0.60']['n_sep']}/{seps_by_hit['hit_0.75']['n_sep']} "
              f"Vsig={seps_by_hit['hit_0.60']['Vsig_kV']:.1f}/{seps_by_hit['hit_0.75']['Vsig_kV']:.1f}",
              flush=True)
    return out


# ---------------------------------------------------------------------------
# Module 3: Full 3D Null Separatrix (Fan Surface & Spine) Intersection with X_S
# ---------------------------------------------------------------------------
@njit
def _trace_points(Bgrid, x0, y0, z0, h, px, py, pz, sgn, ds, max_steps):
    pts = np.empty((max_steps + 1, 3))
    x, y, z = px, py, pz
    pts[0, 0] = x; pts[0, 1] = y; pts[0, 2] = z
    n_out = 1
    for step in range(max_steps):
        bx, by, bz = topo3d.interp_B(Bgrid, x0, y0, z0, h, x, y, z)
        if not np.isfinite(bx):
            break
        bm = np.sqrt(bx * bx + by * by + bz * bz)
        if bm < 1e-9:
            break
        k1x, k1y, k1z = sgn * bx / bm, sgn * by / bm, sgn * bz / bm
        b2x, b2y, b2z = topo3d.interp_B(Bgrid, x0, y0, z0, h,
                                        x + 0.5 * ds * k1x, y + 0.5 * ds * k1y, z + 0.5 * ds * k1z)
        if not np.isfinite(b2x):
            break
        b2m = np.sqrt(b2x * b2x + b2y * b2y + b2z * b2z)
        if b2m < 1e-9:
            break
        k2x, k2y, k2z = sgn * b2x / b2m, sgn * b2y / b2m, sgn * b2z / b2m
        b3x, b3y, b3z = topo3d.interp_B(Bgrid, x0, y0, z0, h,
                                        x + 0.5 * ds * k2x, y + 0.5 * ds * k2y, z + 0.5 * ds * k2z)
        if not np.isfinite(b3x):
            break
        b3m = np.sqrt(b3x * b3x + b3y * b3y + b3z * b3z)
        if b3m < 1e-9:
            break
        k3x, k3y, k3z = sgn * b3x / b3m, sgn * b3y / b3m, sgn * b3z / b3m
        b4x, b4y, b4z = topo3d.interp_B(Bgrid, x0, y0, z0, h,
                                        x + ds * k3x, y + ds * k3y, z + ds * k3z)
        if not np.isfinite(b4x):
            break
        b4m = np.sqrt(b4x * b4x + b4y * b4y + b4z * b4z)
        if b4m < 1e-9:
            break
        k4x, k4y, k4z = sgn * b4x / b4m, sgn * b4y / b4m, sgn * b4z / b4m
        x += (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        y += (ds / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        z += (ds / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
        pts[n_out, 0] = x; pts[n_out, 1] = y; pts[n_out, 2] = z
        n_out += 1
    return pts[:n_out]


def extract_XS_curve(g, ymin, ymax, zc, z_half, z_o_bounds=None):
    """Return Nx3 array of 3D coordinates (meters) along the active southern crest X_S."""
    mp = mp_profile_2d(g, (ymin, ymax), (zc - z_half - 2.0, zc + z_half + 2.0))
    zs = mp["zs"]
    ys = mp["ys"]
    m = g["meta"]
    h = m["h"]
    pts = []
    for iy in range(len(ys)):
        bx = mp["bx"][iy]
        xmp = mp["xmp"][iy]
        if np.sum(np.isfinite(bx)) < 8:
            continue
        bx_f = np.where(np.isfinite(bx), bx, 0.0)
        psi = np.cumsum(bx_f) * (h * 1e-9)
        if z_o_bounds is not None:
            om = (zs >= z_o_bounds[0]) & (zs <= z_o_bounds[1]) & np.isfinite(bx)
        else:
            om = (np.abs(zs - zc) <= z_half) & np.isfinite(bx)
        if not np.any(om):
            continue
        oi = np.flatnonzero(om)[int(np.argmin(psi[om]))]
        zo = zs[oi]
        nm = (zs > zo) & (zs <= zo + 3.0) & np.isfinite(bx)
        sm = (zs < zo) & (zs >= zo - 3.0) & np.isfinite(bx)
        if not (np.any(nm) and np.any(sm)):
            continue
        ni = np.flatnonzero(nm)[int(np.argmax(psi[nm]))]
        si = np.flatnonzero(sm)[int(np.argmax(psi[sm]))]
        dpsi = min(psi[ni] - psi[oi], psi[si] - psi[oi])
        if dpsi <= 0.0:
            continue
        pts.append([xmp[si] * RE, ys[iy] * RE, zs[si] * RE])
    return np.array(pts, dtype=np.float64) if pts else np.zeros((0, 3))


def run_null_separatrix_audit(snaps_dir):
    print("\n=== Module 3: Full 3D Null Fan-Surface & Spine Audit vs Island-Bounding X_S ===", flush=True)
    specs = [
        ("EventA", [1058, 1062, 1064, 1070, 1072], -3.5, 3.5,
         lambda t: (1.4 + 0.045 * (t - 1056.0), 1.5, (max(1.0, 1.4 + 0.045 * (t - 1056.0) - 1.5), 1.4 + 0.045 * (t - 1056.0) + 1.5))),
        ("EventB", [1126, 1132], -3.5, 4.0,
         lambda t: (0.7 - 0.052 * (t - 1092.0), 1.6, None)),
    ]
    out = {}
    for ev, times, ymin, ymax, zfn in specs:
        ev_rows = []
        for t_int in times:
            d = np.load(snaps_dir / f"fha_{t_int:04d}.npz")
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            m = g["meta"]
            h = m["h"]
            zc, zh, zob = zfn(t)
            xs_pts = extract_XS_curve(g, ymin, ymax, zc, zh, z_o_bounds=zob)
            if len(xs_pts) == 0:
                continue
            xs_z_med = float(np.median(xs_pts[:, 2]) / RE)

            nulls = topo3d.find_nulls(g, sigma=0.0)
            # Keep nulls within dayside neighborhood (|y|<=6 R_E, z within 5 R_E of X_S)
            near_nulls = [n for n in nulls
                          if abs(n["pos_RE"][1]) <= 6.0 and abs(n["pos_RE"][2] - xs_z_med) <= 5.5]

            # Partition into: (i) distant northern-separator nulls (z > xs_z_med + 1.5 R_E)
            # and (ii) local nulls near/below X_S (z <= xs_z_med + 1.5 R_E)
            north_pts = []
            local_fan_pts = []
            local_spine_pts = []
            r0 = 0.15 * h
            ds = 0.15 * h
            angles = np.linspace(0.0, 2.0 * np.pi, 72, endpoint=False)
            n_north = 0
            n_local = 0
            for n in near_nulls:
                is_north = (n["pos_RE"][2] > xs_z_med + 1.5)
                if is_north:
                    n_north += 1
                else:
                    n_local += 1
                fan_sgn = +1.0 if n["type"] == "B" else -1.0
                sp_sgn = -fan_sgn
                # Spines
                for dir_s in (-1.0, +1.0):
                    p0 = n["pos"] + dir_s * r0 * n["spine"]
                    tr = _trace_points(g["B"], m["x0"], m["y0"], m["z0"], h,
                                       p0[0], p0[1], p0[2], sp_sgn, ds, 600)
                    if is_north:
                        north_pts.append(tr)
                    else:
                        local_spine_pts.append(tr)
                # Fan rays
                for ang in angles:
                    dvec = np.cos(ang) * n["fan_u1"] + np.sin(ang) * n["fan_u2"]
                    p0 = n["pos"] + r0 * dvec
                    tr = _trace_points(g["B"], m["x0"], m["y0"], m["z0"], h,
                                       p0[0], p0[1], p0[2], fan_sgn, ds, 500)
                    if is_north:
                        north_pts.append(tr)
                    else:
                        local_fan_pts.append(tr)

            def min_dists_dx(curve_list):
                if not curve_list:
                    return np.full(len(xs_pts), np.inf)
                all_p = np.vstack(curve_list)
                # Compute min distance from each X_S point to all_p (subsampled every 2nd step = 0.3 dx)
                all_p = all_p[::2]
                dmin = np.full(len(xs_pts), np.inf)
                for q in range(len(xs_pts)):
                    diff = all_p - xs_pts[q]
                    d2 = np.sum(diff * diff, axis=1)
                    dmin[q] = np.sqrt(np.min(d2)) / h
                return dmin

            dn = min_dists_dx(north_pts)
            dlf = min_dists_dx(local_fan_pts)
            dls = min_dists_dx(local_spine_pts)
            d_all = np.minimum(dn, np.minimum(dlf, dls))

            row = {
                "t": round(t, 3),
                "n_XS_slices": int(len(xs_pts)),
                "XS_z_med_RE": round(xs_z_med, 2),
                "n_north_nulls": n_north,
                "n_local_nulls": n_local,
                "north_sep_curtain_min_dx": round(float(np.min(dn)), 2) if np.isfinite(np.min(dn)) else None,
                "north_sep_curtain_med_dx": round(float(np.median(dn)), 2) if np.isfinite(np.median(dn)) else None,
                "north_sep_curtain_frac_le2dx": round(float(np.mean(dn <= 2.0)), 3),
                "local_fan_frac_le2dx": round(float(np.mean(dlf <= 2.0)), 3),
                "local_spine_frac_le2dx": round(float(np.mean(dls <= 2.0)), 3),
                "any_separatrix_frac_le1dx": round(float(np.mean(d_all <= 1.0)), 3),
                "any_separatrix_frac_le2dx": round(float(np.mean(d_all <= 2.0)), 3),
                "any_separatrix_med_dx": round(float(np.median(d_all)), 2) if np.isfinite(np.median(d_all)) else None,
            }
            ev_rows.append(row)
            print(f"  {ev} t={t:6.1f} nXS={len(xs_pts):2d} (N_north={n_north}, N_loc={n_local}) | "
                  f"north_curtain: med={row['north_sep_curtain_med_dx']}dx (<=2dx: {row['north_sep_curtain_frac_le2dx']:.2f}) | "
                  f"local fan<=2dx: {row['local_fan_frac_le2dx']:.2f}, spine<=2dx: {row['local_spine_frac_le2dx']:.2f}, "
                  f"any<=1dx: {row['any_separatrix_frac_le1dx']:.2f}",
                  flush=True)
        out[ev] = ev_rows
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "independent_topo_checks.json")
    args = ap.parse_args()

    res = {
        "solid_angle_certificate_eventA": run_solid_angle_certificate(args.snaps),
        "helmholtz_hodge_eventA": run_helmholtz_hodge_audit(args.snaps),
        "null_separatrix_curtain_XS_audit": run_null_separatrix_audit(args.snaps),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2))
    print(f"\nWrote {args.out}")


if __name__ == "__main__":
    main()
