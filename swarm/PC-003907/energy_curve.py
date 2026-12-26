#!/usr/bin/env python3
"""Evaluate exact potential energy difference dU(s) = U(x + s*z) - U(x) along an NQE
and compare against quadratic, cubic, and quartic Taylor expansions, plus exact
contact-opening count N_opened(s) vs s_c and s_break."""
import numpy as np
import nqe_solver as ns

def eval_energy_curve(ops, z, s_vals):
    """Exact U(x + s*z) - U(x), including BOTH opening of initial contacts
    AND formation of any new contacts!"""
    from scipy.spatial import cKDTree
    ct = ops.ct
    Z = z.reshape(ops.N, ops.dim)
    pos0 = ops.pos
    rad = ops.rad
    L = ops.L
    hk, alpha = ops.hk, ops.alpha
    # Candidate pairs covering max |s| displacement
    s_max = float(np.max(np.abs(s_vals)))
    zmax = float(np.max(np.linalg.norm(Z, axis=1)))
    if 2.0 * s_max * zmax > 1.0:
        # Fallback to initial-contact exact energy when s_c is O(1)+ (never happens near unjamming for cubic modes)
        dU = np.empty(len(s_vals))
        n_open = np.empty(len(s_vals), dtype=np.int64)
        n_new = np.full(len(s_vals), -1, dtype=np.int64)
        dz0 = Z[ct["j"]] - Z[ct["i"]]
        dx0 = ct["dx"]; l0 = ct["l0"]; U0 = float(np.sum(ct["phi"]))
        for idx, s in enumerate(s_vals):
            r2 = np.sum((dx0 + s * dz0) ** 2, axis=1)
            m = r2 < l0 * l0
            n_open[idx] = int(np.sum(~m))
            d = l0[m] - np.sqrt(r2[m])
            U_s = (0.5 * float(np.sum(d * d))) if (hk and alpha == 2.0) else ((1.0 / alpha) * float(np.sum((d / l0[m]) ** alpha)))
            dU[idx] = U_s - U0
        return dU, n_open, n_new
    rmax = 2.0 * float(rad.max()) + 2.0 * s_max * zmax + 1e-6
    if L >= 3.0 * rmax:
        tree = cKDTree(np.mod(pos0, L), boxsize=L)
        pairs = tree.query_pairs(r=rmax, output_type="ndarray")
    else:
        ii, jj = np.triu_indices(ops.N, k=1)
        pairs = np.column_stack([ii, jj])
    ii, jj = pairs[:, 0], pairs[:, 1]
    dx0 = pos0[jj] - pos0[ii]
    dx0 -= L * np.rint(dx0 / L)
    dz = Z[jj] - Z[ii]
    l0 = rad[ii] + rad[jj]
    init_mask = np.sum(dx0 * dx0, axis=1) < l0 * l0
    U0 = float(np.sum(ct["phi"]))
    dU = np.empty(len(s_vals))
    n_open = np.empty(len(s_vals), dtype=np.int64)
    n_new = np.empty(len(s_vals), dtype=np.int64)
    for idx, s in enumerate(s_vals):
        dxs = dx0 + s * dz
        r2 = np.sum(dxs * dxs, axis=1)
        m = r2 < l0 * l0
        n_open[idx] = int(np.sum(init_mask & (~m)))
        n_new[idx] = int(np.sum((~init_mask) & m))
        r = np.sqrt(r2[m])
        d = l0[m] - r
        if hk and alpha == 2.0:
            U_s = 0.5 * float(np.sum(d * d))
        else:
            x = d / l0[m]
            U_s = (1.0 / alpha) * float(np.sum(x ** alpha))
        dU[idx] = U_s - U0
    return dU, n_open, n_new

def summarize_curve_validity(ops, z, st):
    """Compare exact dU(s) to cubic Taylor U3(s) = 0.5 k s^2 + (1/6) tau s^3
    and quartic Taylor U4(s) = U3(s) + (1/24) chi s^4 across s in [0, s_c] (with tau < 0)."""
    k, t, c = st["kappa"], st["tau"], st["chi"]
    s_c = st["s_c"]
    s_bp = st["s_break_pos"]
    if not np.isfinite(s_c) or s_c <= 0 or t >= 0:
        return dict(s_valid_10pct=np.nan, n_open_at_sc=-1, dU_rel_err_at_sc=np.nan,
                    dU_rel_err_at_half_sc=np.nan, s_valid_over_sbp=np.nan,
                    dU_at_sbp_over_V3=np.nan, U_min_exact=np.nan)
    s_grid = np.geomspace(min(s_bp * 0.1, s_c * 1e-4), s_c * 1.2, 80)
    s_grid = np.unique(np.sort(np.append(s_grid, [s_bp, 0.5 * s_c, s_c])))
    dU, n_open, n_new = eval_energy_curve(ops, z, s_grid)
    U2 = 0.5 * k * s_grid**2
    U3 = U2 + (1.0 / 6.0) * t * s_grid**3
    U4 = U3 + (1.0 / 24.0) * c * s_grid**4
    # Relative error of cubic anharmonic correction |(dU - U2) - (U3 - U2)| / |U3 - U2|
    # and relative error of total dU vs U3:
    rel_err_3 = np.abs(dU - U3) / np.maximum(np.abs(U3), 1e-30)
    bad = np.where(rel_err_3 > 0.10)[0]
    s_valid = float(s_grid[bad[0]]) if len(bad) > 0 else float(s_grid[-1])
    i_sc = int(np.argmin(np.abs(s_grid - s_c)))
    i_hsc = int(np.argmin(np.abs(s_grid - 0.5 * s_c)))
    i_sbp = int(np.argmin(np.abs(s_grid - s_bp)))
    # Cubic barrier height V3 = (2/3) * kappa^3 / tau^2
    V3 = (2.0 / 3.0) * (k**3) / (t**2)
    return dict(
        s_valid_10pct=s_valid,
        s_valid_over_sc=s_valid / s_c,
        s_valid_over_sbp=s_valid / s_bp if np.isfinite(s_bp) and s_bp > 0 else np.nan,
        n_open_at_sc=int(n_open[i_sc]),
        n_new_at_sc=int(n_new[i_sc]),
        n_open_at_half_sc=int(n_open[i_hsc]),
        dU_rel_err_at_sc=float(rel_err_3[i_sc]),
        dU_rel_err_at_half_sc=float(rel_err_3[i_hsc]),
        dU_at_sbp_over_V3=float(dU[i_sbp] / V3),
        dU_at_sc_over_V3=float(dU[i_sc] / V3),
        dU_rel_err_4_at_sc=float(abs(dU[i_sc] - U4[i_sc]) / max(abs(U4[i_sc]), 1e-30)),
        V3=float(V3),
    )
