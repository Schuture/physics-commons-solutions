#!/usr/bin/env python3
"""Two-sided X-minus-O flux budget, uniform multi-threshold onset analysis,
and 3D topological separator identity test for PC-004825 (Events A, B, C).

Directly addresses both review requests:
1. Evaluates uniform fractional flux-onset thresholds (1%, 2%, 5%, 10%, 25% of rise,
   sustained >= 2 frames) and pre-onset background statistics identically across Events A, B, C,
   both for the original comoving routine and cleanly isolated Event A (z_O >= 1.0 R_E).
2. Computes exact two-sided X-minus-O reconnection voltages (V_XN - V_O, V_XS - V_O,
   limiting-crest V_Xlim - V_O, and non-ideal E'_y = (E + v x B)_y cross-check) alongside
   Phi_pol, Phi_N, Phi_S, and southern-limiting fraction across all three events (raw & SOR-cleaned).
3. Tests directly whether the supplying X-line (X_S and X_N) lies on the pre-existing global
   4-domain topological separator, a newly formed null-to-null separator branch, or away from
   any separator, via:
   - Global 4-domain boundary tracking (vg_connection {0,1,2,3}, verified by direct 3D RK4 tracing);
   - Exact 3D distance from X_S and X_N to ref=3 3D nulls and ref=3 null-to-null macro-separators;
   - Global ref=2 cusp-to-cusp / flank null-to-null separator tracing on representative frames.
"""
import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import mp_profile_2d

RE = topo3d.RE


def mp_profile_extended(g, y_range, z_range):
    """Extract B_x, B_y, x_MP, E_y, E'_y=(E+vxB)_y, v_z, fr on outermost B_z=0 crossing."""
    m = g["meta"]
    nx, ny, nz = g["fr"].shape
    xs = (m["x0"] + np.arange(nx) * m["h"]) / RE
    ys = (m["y0"] + np.arange(ny) * m["h"]) / RE
    zs = (m["z0"] + np.arange(nz) * m["h"]) / RE
    j_idx = np.flatnonzero((ys >= y_range[0]) & (ys <= y_range[1]))
    k_idx = np.flatnonzero((zs >= z_range[0]) & (zs <= z_range[1]))
    shape = (len(j_idx), len(k_idx))
    xmp = np.full(shape, np.nan)
    bx = np.full(shape, np.nan)
    by = np.full(shape, np.nan)
    fr = np.zeros(shape)
    ey = np.full(shape, np.nan)
    ey_ni = np.full(shape, np.nan)
    vz = np.full(shape, np.nan)
    has_plasma = "E" in g and "V" in g
    for r, j in enumerate(j_idx):
        for c, k in enumerate(k_idx):
            bz_col = g["B"][:, j, k, 2]
            best_i = -1
            best_x = -1.0
            best_f = 0.0
            for i in range(nx - 1):
                if np.isfinite(bz_col[i]) and np.isfinite(bz_col[i + 1]) and bz_col[i] > 0.0 and bz_col[i + 1] <= 0.0:
                    f = bz_col[i] / (bz_col[i] - bz_col[i + 1])
                    xc = xs[i] + f * (xs[i + 1] - xs[i])
                    if xc > best_x:
                        best_x, best_i, best_f = xc, i, f
            if best_i >= 0:
                i, f = best_i, best_f
                xmp[r, c] = best_x
                bxv = g["B"][i, j, k, 0] * (1 - f) + g["B"][i + 1, j, k, 0] * f
                byv = g["B"][i, j, k, 1] * (1 - f) + g["B"][i + 1, j, k, 1] * f
                bx[r, c] = bxv
                by[r, c] = byv
                fr[r, c] = max(g["fr"][i, j, k], g["fr"][i + 1, j, k]) if np.isfinite(g["fr"][i, j, k]) else 0.0
                if has_plasma:
                    eyv = g["E"][i, j, k, 1] * (1 - f) + g["E"][i + 1, j, k, 1] * f
                    vzv = g["V"][i, j, k, 2] * (1 - f) + g["V"][i + 1, j, k, 2] * f
                    ey[r, c] = eyv
                    vz[r, c] = vzv
                    # At Bz=0: (v x B)_y = vz*Bx - vx*Bz = vz*Bx.
                    # Units: vz [km/s] * Bx [nT] * 1e-3 = mV/m!
                    ey_ni[r, c] = eyv + vzv * bxv * 1e-3
    return {"ys": ys[j_idx], "zs": zs[k_idx], "xmp": xmp, "bx": bx, "by": by,
            "fr": fr, "ey": ey, "ey_ni": ey_ni, "vz": vz}


def two_sided_rope_flux(mp, h_m, z_center_target, z_half_search=1.5,
                        z_o_bounds=None, crest_search_RE=3.0):
    """Compute closed-island flux Phi_pol, northern/southern prominences Phi_N and Phi_S,
    limiting-crest fraction, and exact two-sided voltages V_O, V_XN, V_XS, V_XN-V_O,
    V_XS-V_O, V_Xlim-V_O (both total E_y and non-ideal E'_y = E_y + v_z B_x).
    """
    ys, zs, bx, ey, ey_ni, xmp = mp["ys"], mp["zs"], mp["bx"], mp["ey"], mp["ey_ni"], mp["xmp"]
    n_y = len(ys)
    dpsi_n = np.zeros(n_y)
    dpsi_s = np.zeros(n_y)
    dpsis = np.zeros(n_y)
    z_os = np.full(n_y, np.nan)
    z_xns = np.full(n_y, np.nan)
    z_xss = np.full(n_y, np.nan)
    x_os = np.full(n_y, np.nan)
    x_xns = np.full(n_y, np.nan)
    x_xss = np.full(n_y, np.nan)
    ey_os = np.full(n_y, np.nan)
    ey_xns = np.full(n_y, np.nan)
    ey_xss = np.full(n_y, np.nan)
    ey_xlims = np.full(n_y, np.nan)
    eyni_os = np.full(n_y, np.nan)
    eyni_xns = np.full(n_y, np.nan)
    eyni_xss = np.full(n_y, np.nan)
    eyni_xlims = np.full(n_y, np.nan)
    s_lim = np.zeros(n_y, dtype=bool)
    clipped_n = 0
    clipped_s = 0
    dz_m = np.diff(zs) * RE
    c_rad = int(round(crest_search_RE * RE / h_m))

    for r in range(n_y):
        b = bx[r]
        ok = np.isfinite(b)
        if np.sum(ok) < 6:
            continue
        bf = np.where(ok, b, 0.0)
        psi = np.zeros(len(zs))
        psi[1:] = np.cumsum(0.5 * (bf[:-1] + bf[1:]) * 1e-9 * dz_m)
        best_prom = 0.0
        best_io = best_ln = best_rn = -1
        for c in range(1, len(zs) - 1):
            if abs(zs[c] - z_center_target) > z_half_search:
                continue
            if z_o_bounds is not None and not (z_o_bounds[0] <= zs[c] <= z_o_bounds[1]):
                continue
            if not (ok[c - 1] and ok[c] and ok[c + 1]):
                continue
            if psi[c] <= psi[c - 1] and psi[c] <= psi[c + 1]:
                s_lo = max(0, c - c_rad)
                n_hi = min(len(zs) - 1, c + c_rad)
                is_max = s_lo + int(np.argmax(psi[s_lo:c + 1]))
                in_max = c + int(np.argmax(psi[c:n_hi + 1]))
                prom = min(psi[is_max] - psi[c], psi[in_max] - psi[c])
                if prom > best_prom:
                    best_prom = prom
                    best_io, best_ln, best_rn = c, in_max, is_max
        if best_io >= 0 and best_prom > 0:
            pn = psi[best_ln] - psi[best_io]
            ps = psi[best_rn] - psi[best_io]
            dpsi_n[r] = pn
            dpsi_s[r] = ps
            dpsis[r] = best_prom
            z_os[r] = zs[best_io]
            z_xns[r] = zs[best_ln]
            z_xss[r] = zs[best_rn]
            x_os[r] = xmp[r, best_io]
            x_xns[r] = xmp[r, best_ln]
            x_xss[r] = xmp[r, best_rn]
            ey_os[r] = ey[r, best_io]
            ey_xns[r] = ey[r, best_ln]
            ey_xss[r] = ey[r, best_rn]
            eyni_os[r] = ey_ni[r, best_io]
            eyni_xns[r] = ey_ni[r, best_ln]
            eyni_xss[r] = ey_ni[r, best_rn]
            s_lim[r] = (ps <= pn)
            ey_xlims[r] = ey[r, best_rn] if s_lim[r] else ey[r, best_ln]
            eyni_xlims[r] = ey_ni[r, best_rn] if s_lim[r] else ey_ni[r, best_ln]
            if best_ln == min(len(zs) - 1, best_io + c_rad):
                clipped_n += 1
            if best_rn == max(0, best_io - c_rad):
                clipped_s += 1

    act = dpsis > 0
    n_act = int(np.sum(act))
    fac = h_m * 1e-6  # mV/m * m * 1e-6 = kV; Wb/m * m * 1e-6 = MWb
    w = dpsis / np.sum(dpsis) if np.sum(dpsis) > 0 else np.zeros_like(dpsis)

    def wmean(arr):
        ok = act & np.isfinite(arr)
        return float(np.sum(w[ok] * arr[ok]) / np.sum(w[ok])) if np.any(ok) else float("nan")

    return {
        "n_act_y": n_act,
        "phi_pol_MWb": float(np.sum(dpsis) * fac),
        "phi_N_MWb": float(np.sum(dpsi_n) * fac),
        "phi_S_MWb": float(np.sum(dpsi_s) * fac),
        "frac_S_lim_wt": float(np.sum(w[act & s_lim])) if n_act else float("nan"),
        "frac_S_lim_cnt": float(np.mean(s_lim[act])) if n_act else float("nan"),
        "clipped_n_frac": float(clipped_n / n_act) if n_act else 0.0,
        "clipped_s_frac": float(clipped_s / n_act) if n_act else 0.0,
        "z_O_wt": wmean(z_os),
        "z_XN_wt": wmean(z_xns),
        "z_XS_wt": wmean(z_xss),
        "V_O_kV": float(np.nansum(ey_os[act]) * fac) if n_act else 0.0,
        "V_XN_kV": float(np.nansum(ey_xns[act]) * fac) if n_act else 0.0,
        "V_XS_kV": float(np.nansum(ey_xss[act]) * fac) if n_act else 0.0,
        "V_XN_minus_O_kV": float(np.nansum((ey_xns - ey_os)[act]) * fac) if n_act else 0.0,
        "V_XS_minus_O_kV": float(np.nansum((ey_xss - ey_os)[act]) * fac) if n_act else 0.0,
        "V_Xlim_minus_O_kV": float(np.nansum((ey_xlims - ey_os)[act]) * fac) if n_act else 0.0,
        "Vni_O_kV": float(np.nansum(eyni_os[act]) * fac) if n_act else 0.0,
        "Vni_XN_minus_O_kV": float(np.nansum((eyni_xns - eyni_os)[act]) * fac) if n_act else 0.0,
        "Vni_XS_minus_O_kV": float(np.nansum((eyni_xss - eyni_os)[act]) * fac) if n_act else 0.0,
        "Vni_Xlim_minus_O_kV": float(np.nansum((eyni_xlims - eyni_os)[act]) * fac) if n_act else 0.0,
        "_arrays": {
            "ys": ys, "dpsis": dpsis, "s_lim": s_lim,
            "z_os": z_os, "z_xns": z_xns, "z_xss": z_xss,
            "x_os": x_os, "x_xns": x_xns, "x_xss": x_xss,
        },
    }


def locate_global_4domain_separator(g, mp_full):
    """Locate the primary 4-domain topological separator z_sep4(y) on the B_z=0 magnetopause
    (midpoint between open-South cn=2 and open-North cn=1 layers, across y in mp_full).
    Returns array of z_sep4 (R_E) per y-slice (NaN if not found in z_range).
    """
    m = g["meta"]
    h = m["h"]
    nx, ny, nz = g["fr"].shape
    xs = (m["x0"] + np.arange(nx) * h) / RE
    ys = (m["y0"] + np.arange(ny) * h) / RE
    zs = (m["z0"] + np.arange(nz) * h) / RE
    z_sep4 = np.full(len(mp_full["ys"]), np.nan)
    for ir, yv in enumerate(mp_full["ys"]):
        j = int(np.argmin(np.abs(ys - yv)))
        # Collect open-N (1) and open-S (2) z-values along the magnetopause (xmp +- 2 dx)
        z_has1 = []
        z_has2 = []
        for ic, zv in enumerate(mp_full["zs"]):
            xv = mp_full["xmp"][ir, ic]
            if not np.isfinite(xv):
                continue
            i = int(np.argmin(np.abs(xs - xv)))
            k = int(np.argmin(np.abs(zs - zv)))
            sl = g["cn"][max(0, i - 2):min(nx, i + 3), j, k]
            if np.any(sl == 1):
                z_has1.append(zv)
            if np.any(sl == 2):
                z_has2.append(zv)
        if z_has1 and z_has2:
            # Find the lowest z with cn=1 above the bulk cn=2 (or nearest pair of 1 & 2)
            # In southward IMF, cn=1 is north of cn=2; find closest (z1 > z2) pair or min |z1 - z2|
            a1 = np.array(z_has1)
            a2 = np.array(z_has2)
            # Primary boundary: transition where max(z2) meets min(z1)
            best_d = 1e9
            best_z = np.nan
            for z1 in a1:
                for z2 in a2:
                    d = abs(z1 - z2)
                    if d < best_d:
                        best_d = d
                        best_z = 0.5 * (z1 + z2)
            if best_d <= 1.5:  # within ~10 dx across 0|3 contact
                z_sep4[ir] = best_z
    return z_sep4


def connectivity_around_line(g, ys_arr, x_arr, z_arr, dpsis, z_sep4_map, ys_full):
    """Evaluate vg_connection domains within +-2 dx (in x and z) of a curve (x(y), y, z(y)),
    plus distance |z(y) - z_sep4(y)| along active y-slices.
    """
    m = g["meta"]
    h = m["h"]
    nx, ny, nz = g["fr"].shape
    xs = (m["x0"] + np.arange(nx) * h) / RE
    ys = (m["y0"] + np.arange(ny) * h) / RE
    zs = (m["z0"] + np.arange(nz) * h) / RE
    n_act = 0
    n_4dom = 0
    n_has1 = 0
    n_has2 = 0
    n_only023 = 0
    n_only013 = 0
    dz_list = []
    for ir in range(len(ys_arr)):
        if not (dpsis[ir] > 0 and np.isfinite(z_arr[ir]) and np.isfinite(x_arr[ir])):
            continue
        n_act += 1
        yv, xv, zv = ys_arr[ir], x_arr[ir], z_arr[ir]
        i = int(np.argmin(np.abs(xs - xv)))
        j = int(np.argmin(np.abs(ys - yv)))
        k = int(np.argmin(np.abs(zs - zv)))
        sub = g["cn"][max(0, i - 2):min(nx, i + 3), j, max(0, k - 2):min(nz, k + 3)]
        s = set(int(v) for v in np.unique(sub) if v in (0, 1, 2, 3))
        # Also check +-3 in z for 1-cell 0|3 contact between 1 and 2
        sub3 = g["cn"][max(0, i - 2):min(nx, i + 3), j, max(0, k - 3):min(nz, k + 4)]
        s3 = set(int(v) for v in np.unique(sub3) if v in (0, 1, 2, 3))
        if (1 in s3) and (2 in s3):
            n_4dom += 1
        if 1 in s:
            n_has1 += 1
        if 2 in s:
            n_has2 += 1
        if s.issubset({0, 2, 3}) and (2 in s):
            n_only023 += 1
        if s.issubset({0, 1, 3}) and (1 in s):
            n_only013 += 1
        jf = int(np.argmin(np.abs(ys_full - yv)))
        if np.isfinite(z_sep4_map[jf]):
            dz_list.append(abs(zv - z_sep4_map[jf]))
    return {
        "n_act": n_act,
        "frac_4dom": round(n_4dom / n_act, 3) if n_act else None,
        "frac_has1": round(n_has1 / n_act, 3) if n_act else None,
        "frac_has2": round(n_has2 / n_act, 3) if n_act else None,
        "frac_only023": round(n_only023 / n_act, 3) if n_act else None,
        "frac_only013": round(n_only013 / n_act, 3) if n_act else None,
        "med_dz_to_sep4_RE": round(float(np.median(dz_list)), 2) if dz_list else None,
        "min_dz_to_sep4_RE": round(float(np.min(dz_list)), 2) if dz_list else None,
    }


def distance_line_to_curves_and_nulls(pts_line_RE, null_pos_RE, sep_curves_RE, h_RE):
    """Compute minimum 3D distance from each active point on a line (X_S or X_N) to:
    - nearest 3D null, and
    - nearest null-to-null macro-separator curve point.
    Returns summary dict (min, median, fraction within 1.5 dx and 2.5 dx).
    """
    if len(pts_line_RE) == 0:
        return {"min_null_dx": None, "med_null_dx": None, "frac_near_null_2dx": None,
                "min_sep_dx": None, "med_sep_dx": None, "frac_near_sep_2dx": None}
    if len(null_pos_RE) > 0:
        d_null = np.min(np.linalg.norm(pts_line_RE[:, None, :] - null_pos_RE[None, :, :], axis=-1), axis=1) / h_RE
        min_n, med_n, f_n = float(np.min(d_null)), float(np.median(d_null)), float(np.mean(d_null <= 2.0))
    else:
        min_n = med_n = None
        f_n = 0.0
    if len(sep_curves_RE) > 0:
        all_c = np.vstack(sep_curves_RE)
        d_sep = np.min(np.linalg.norm(pts_line_RE[:, None, :] - all_c[None, :, :], axis=-1), axis=1) / h_RE
        min_s, med_s, f_s = float(np.min(d_sep)), float(np.median(d_sep)), float(np.mean(d_sep <= 2.0))
    else:
        min_s = med_s = None
        f_s = 0.0
    return {
        "min_null_dx": round(min_n, 2) if min_n is not None else None,
        "med_null_dx": round(med_n, 2) if med_n is not None else None,
        "frac_near_null_2dx": round(f_n, 3),
        "min_sep_dx": round(min_s, 2) if min_s is not None else None,
        "med_sep_dx": round(med_s, 2) if med_s is not None else None,
        "frac_near_sep_2dx": round(f_s, 3),
    }


def trace_all_macro_sep_curves_ref3(g, sigma=0.0, hit_fac=0.6, n_ring=180, ds_fac=0.2, max_steps=1000):
    """Find all ref=3 nulls and trace all unique macro-separator curves (d_AB >= 1.5 dx) across full ref=3."""
    m = g["meta"]
    h = m["h"]
    nulls = topo3d.find_nulls(g, sigma=sigma)
    seps = topo3d.trace_separators(g, nulls, n_ring=n_ring, r0_fac=0.15,
                                   hit_fac=hit_fac, ds_fac=ds_fac, max_steps=max_steps, sigma=sigma)
    uniq = {}
    for s in seps:
        k = (s["B"], s["A"])
        if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
            uniq[k] = s
    curves = []
    for s in uniq.values():
        na, nb = nulls[s["A"]], nulls[s["B"]]
        if np.linalg.norm(na["pos"] - nb["pos"]) / h < 1.5:
            continue
        sgn = +1.0 if s["dir"] == "B" else -1.0
        c = topo3d.trace_curve(g, s["seed"], sgn=sgn, ds_fac=ds_fac, max_steps=max_steps,
                               stop_r_earth=4.8 * RE, sigma=sigma)
        dst = na["pos"] if s["dir"] == "B" else nb["pos"]
        if len(c) >= 8:
            dists = np.linalg.norm(c - dst[None, :], axis=1)
            k_end = 6 + int(np.argmin(dists[6:]))
            if dists[k_end] / h <= max(1.0, 1.5 * float(s["min_d_dx"])):
                curves.append(c[:k_end + 1] / RE)
    null_pos = np.array([n["pos_RE"] for n in nulls], dtype=np.float64) if nulls else np.zeros((0, 3))
    return null_pos, curves


def trace_connectivity_rk4(grid2, p0, max_steps=1500, ds_fac=0.2, r_earth=4.8 * RE):
    def end_type(sgn):
        pts = topo3d.trace_curve(grid2, p0, sgn=sgn, ds_fac=ds_fac, max_steps=max_steps, stop_r_earth=r_earth)
        end = pts[-1]
        if np.linalg.norm(end) <= r_earth * 1.05:
            return "N" if end[2] >= 0 else "S"
        if len(pts) >= max_steps:
            return "T"
        return "SW"
    ep, em = end_type(+1.0), end_type(-1.0)
    pair = {ep, em}
    if "T" in pair:
        return -1
    if pair <= {"N", "S"}:
        return 0
    if "N" in pair and "SW" in pair:
        return 1
    if "S" in pair and "SW" in pair:
        return 2
    if pair == {"SW"}:
        return 3
    return -1


def ref2_global_audit(snaps_dir, indices_by_event):
    """Run global ref=2 null-to-null separator audit AND direct RK4 connectivity check
    on representative pre-onset, growth, and mature snapshots of Events A, B, and C.
    """
    out = {}
    for ev, cfg in indices_by_event.items():
        ev_rows = []
        ymin, ymax, z_func, z_half, z_o_min = cfg["ymin"], cfg["ymax"], cfg["z_func"], cfg["z_half"], cfg["z_o_min"]
        for idx in cfg["indices"]:
            fp = snaps_dir / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g3 = topo3d.build_ref3_grid(d)
            g2 = topo3d.build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))
            zc, z_lo, z_hi = z_func(t, z_half)
            mp = mp_profile_extended(g3, (ymin, ymax), (z_lo - 2.0, z_hi + 2.0))
            zob = (max(z_o_min, z_lo), z_hi) if z_o_min is not None else None
            rf = two_sided_rope_flux(mp, g3["meta"]["h"], zc, z_half_search=z_half, z_o_bounds=zob)
            arr = rf["_arrays"]
            act = arr["dpsis"] > 0
            pts_XS = np.column_stack([arr["x_xss"][act], arr["ys"][act], arr["z_xss"][act]]) if np.any(act) else np.zeros((0, 3))
            pts_XS = pts_XS[np.all(np.isfinite(pts_XS), axis=1)]
            pts_XN = np.column_stack([arr["x_xns"][act], arr["ys"][act], arr["z_xns"][act]]) if np.any(act) else np.zeros((0, 3))
            pts_XN = pts_XN[np.all(np.isfinite(pts_XN), axis=1)]

            # Direct RK4 verification at y ~ 0 along z in [z_XS - 0.5, z_XN + 0.5]
            iy0 = int(np.argmin(np.abs(mp["ys"])))
            y0 = mp["ys"][iy0]
            m3 = g3["meta"]
            xs3 = (m3["x0"] + np.arange(g3["fr"].shape[0]) * m3["h"]) / RE
            ys3 = (m3["y0"] + np.arange(g3["fr"].shape[1]) * m3["h"]) / RE
            zs3 = (m3["z0"] + np.arange(g3["fr"].shape[2]) * m3["h"]) / RE
            j3 = int(np.argmin(np.abs(ys3 - y0)))
            rk4_match = rk4_tot = rk4_trapped = 0
            rk4_xs_codes = []
            rk4_o_codes = []
            rk4_xn_codes = []
            for c in range(0, len(mp["zs"]), 2):
                zv, xv = mp["zs"][c], mp["xmp"][iy0, c]
                if not np.isfinite(xv):
                    continue
                i3 = int(np.argmin(np.abs(xs3 - xv)))
                k3 = int(np.argmin(np.abs(zs3 - zv)))
                cc = trace_connectivity_rk4(g2, np.array([xv * RE, y0 * RE, zv * RE]))
                vgc = int(g3["cn"][i3, j3, k3])
                if cc == -1:
                    rk4_trapped += 1
                else:
                    rk4_tot += 1
                    if cc == vgc:
                        rk4_match += 1
                if np.isfinite(rf["z_XS_wt"]) and abs(zv - rf["z_XS_wt"]) < 0.45:
                    rk4_xs_codes.append(cc)
                if np.isfinite(rf["z_O_wt"]) and abs(zv - rf["z_O_wt"]) < 0.45:
                    rk4_o_codes.append(cc)
                if np.isfinite(rf["z_XN_wt"]) and abs(zv - rf["z_XN_wt"]) < 0.45:
                    rk4_xn_codes.append(cc)

            # Global ref=2 nulls (r > 5 R_E) & separators
            nulls2_all = topo3d.find_nulls(g2, sigma=0.0)
            nulls2 = [n for n in nulls2_all if np.linalg.norm(n["pos_RE"]) > 5.0]
            seps2 = topo3d.trace_separators(g2, nulls2, n_ring=180, r0_fac=0.15, hit_fac=0.75,
                                            ds_fac=0.2, max_steps=1500, sigma=0.0)
            uniq2 = {}
            for s in seps2:
                k = (s["B"], s["A"])
                if k not in uniq2 or s["min_d_dx"] < uniq2[k]["min_d_dx"]:
                    uniq2[k] = s
            curves2 = []
            h2_RE = g2["meta"]["h"] / RE
            for s in uniq2.values():
                nb, na = nulls2[s["B"]], nulls2[s["A"]]
                if np.linalg.norm(na["pos"] - nb["pos"]) / g2["meta"]["h"] < 1.5:
                    continue
                sgn = +1.0 if s["dir"] == "B" else -1.0
                c = topo3d.trace_curve(g2, s["seed"], sgn=sgn, ds_fac=0.2, max_steps=1500, stop_r_earth=4.8 * RE)
                dst = na["pos"] if s["dir"] == "B" else nb["pos"]
                if len(c) >= 8:
                    dists = np.linalg.norm(c - dst[None, :], axis=1)
                    k_end = 6 + int(np.argmin(dists[6:]))
                    if dists[k_end] / g2["meta"]["h"] <= max(1.0, 1.5 * float(s["min_d_dx"])):
                        curves2.append(c[:k_end + 1] / RE)
            null2_pos = np.array([n["pos_RE"] for n in nulls2], dtype=np.float64) if nulls2 else np.zeros((0, 3))
            d_XS_2 = distance_line_to_curves_and_nulls(pts_XS, null2_pos, curves2, h2_RE)
            d_XN_2 = distance_line_to_curves_and_nulls(pts_XN, null2_pos, curves2, h2_RE)
            ev_rows.append({
                "t": round(t, 2),
                "n_nulls_ref2": len(nulls2),
                "n_seps_ref2": len(curves2),
                "rk4_match": rk4_match, "rk4_non_trapped": rk4_tot, "rk4_trapped": rk4_trapped,
                "rk4_XS_codes": rk4_xs_codes, "rk4_O_codes": rk4_o_codes, "rk4_XN_codes": rk4_xn_codes,
                "XS_to_ref2_min_sep_RE": round(d_XS_2["min_sep_dx"] * h2_RE, 2) if d_XS_2["min_sep_dx"] is not None else None,
                "XS_to_ref2_med_sep_RE": round(d_XS_2["med_sep_dx"] * h2_RE, 2) if d_XS_2["med_sep_dx"] is not None else None,
                "XN_to_ref2_min_sep_RE": round(d_XN_2["min_sep_dx"] * h2_RE, 2) if d_XN_2["min_sep_dx"] is not None else None,
                "XN_to_ref2_med_sep_RE": round(d_XN_2["med_sep_dx"] * h2_RE, 2) if d_XN_2["med_sep_dx"] is not None else None,
            })
            print(f"[ref2 {ev} t={idx}] nulls2={len(nulls2)} seps2={len(curves2)} RK4={rk4_match}/{rk4_tot} (trap={rk4_trapped}) "
                  f"XS->sep2 min={ev_rows[-1]['XS_to_ref2_min_sep_RE']} med={ev_rows[-1]['XS_to_ref2_med_sep_RE']} R_E | "
                  f"XN->sep2 min={ev_rows[-1]['XN_to_ref2_min_sep_RE']} med={ev_rows[-1]['XN_to_ref2_med_sep_RE']} R_E", flush=True)
        out[ev] = ev_rows
    return out


def analyze_event(snaps_dir, name, tmin, tmax, ymin, ymax, z_func, z_half,
                  z_o_min=None, clean_divb=False, crest_search_RE=3.0, trace_ref3_seps=True):
    files = sorted(glob.glob(str(snaps_dir / "fha_*.npz")))
    sel = []
    for fp in files:
        with np.load(fp) as d:
            t = float(d["time"])
        if tmin - 0.5 <= t <= tmax + 0.5:
            sel.append((t, fp))
    sel.sort()
    recs = []
    print(f"\n=== {name} (cln={clean_divb}, z_o_min={z_o_min}, crest={crest_search_RE} R_E, {len(sel)} frames) ===", flush=True)
    for t, fp in sel:
        zc, z_lo, z_hi = z_func(t, z_half)
        d = np.load(fp)
        g = topo3d.build_ref3_grid(d)
        m = g["meta"]
        h_RE = m["h"] / RE
        if clean_divb:
            Bc, _ = topo3d.clean_divB_sor(g["B"], m["h"], n_iter=800, omega=1.80)
            g["B"] = Bc
        pad = 2.0 if crest_search_RE <= 3.0 else max(2.0, crest_search_RE - z_half + 1.0)
        mp = mp_profile_extended(g, (ymin, ymax), (z_lo - pad, z_hi + pad))
        zob = (max(z_o_min, z_lo), z_hi) if z_o_min is not None else None
        rf = two_sided_rope_flux(mp, m["h"], zc, z_half_search=z_half, z_o_bounds=zob,
                                 crest_search_RE=crest_search_RE)
        arr = rf.pop("_arrays")

        # Global dayside 4-domain separator across z in [-6.5, +6.5]
        mp_full = mp_profile_2d(g, (ymin, ymax), (-6.5, 6.5))
        z_sep4_map = locate_global_4domain_separator(g, mp_full)
        ok_s4 = np.isfinite(z_sep4_map)
        z_sep4_med = round(float(np.median(z_sep4_map[ok_s4])), 2) if np.any(ok_s4) else None

        cn_XS = connectivity_around_line(g, arr["ys"], arr["x_xss"], arr["z_xss"], arr["dpsis"], z_sep4_map, mp_full["ys"])
        cn_O = connectivity_around_line(g, arr["ys"], arr["x_os"], arr["z_os"], arr["dpsis"], z_sep4_map, mp_full["ys"])
        cn_XN = connectivity_around_line(g, arr["ys"], arr["x_xns"], arr["z_xns"], arr["dpsis"], z_sep4_map, mp_full["ys"])

        # Ref=3 null & macro-separator proximity
        prox_XS = prox_XN = None
        if trace_ref3_seps:
            act = arr["dpsis"] > 0
            pts_XS = np.column_stack([arr["x_xss"][act], arr["ys"][act], arr["z_xss"][act]]) if np.any(act) else np.zeros((0, 3))
            pts_XS = pts_XS[np.all(np.isfinite(pts_XS), axis=1)]
            pts_XN = np.column_stack([arr["x_xns"][act], arr["ys"][act], arr["z_xns"][act]]) if np.any(act) else np.zeros((0, 3))
            pts_XN = pts_XN[np.all(np.isfinite(pts_XN), axis=1)]
            hit = 0.75 if clean_divb else 0.6
            null_pos, sep_curves = trace_all_macro_sep_curves_ref3(g, sigma=0.0, hit_fac=hit)
            prox_XS = distance_line_to_curves_and_nulls(pts_XS, null_pos, sep_curves, h_RE)
            prox_XN = distance_line_to_curves_and_nulls(pts_XN, null_pos, sep_curves, h_RE)

        rec = {
            "t": round(t, 3), "zc": round(zc, 2), "z_lo": round(z_lo, 2), "z_hi": round(z_hi, 2),
            **{k: (round(v, 4) if "phi" in k else (round(v, 3) if isinstance(v, float) and np.isfinite(v) else (None if isinstance(v, float) else v)))
               for k, v in rf.items()},
            "z_sep4_med_RE": z_sep4_med,
            "cn_XS": cn_XS, "cn_O": cn_O, "cn_XN": cn_XN,
            "prox_XS": prox_XS, "prox_XN": prox_XN,
        }
        recs.append(rec)
        print(f"t={t:6.1f} Phi={rf['phi_pol_MWb']:.4f} fSlim={rf['frac_S_lim_wt'] if np.isfinite(rf['frac_S_lim_wt']) else -1:4.2f} "
              f"z[XS,O,XN,s4]=[{rf['z_XS_wt'] if np.isfinite(rf['z_XS_wt']) else 0:+4.2f},{rf['z_O_wt'] if np.isfinite(rf['z_O_wt']) else 0:+4.2f},"
              f"{rf['z_XN_wt'] if np.isfinite(rf['z_XN_wt']) else 0:+4.2f},{z_sep4_med if z_sep4_med is not None else 0:+4.2f}] "
              f"VO={rf['V_O_kV']:4.1f} XN-O={rf['V_XN_minus_O_kV']:+5.1f} XS-O={rf['V_XS_minus_O_kV']:+5.1f} Xlm-O={rf['V_Xlim_minus_O_kV']:+5.1f} "
              f"| 4d[XS={cn_XS['frac_4dom']},XN={cn_XN['frac_4dom']}] "
              f"sep3_dXS={prox_XS['med_sep_dx'] if prox_XS else None}", flush=True)
    return recs


def summarize_growth_budget(recs, t_base_end, t_growth_start, t_label):
    """Compute uniform multi-threshold onset times and 10%->90% growth-phase flux budget."""
    rg = [r for r in recs if r["t"] >= t_growth_start]
    ts = np.array([r["t"] for r in rg], dtype=float)
    phis = np.array([r["phi_pol_MWb"] for r in rg], dtype=float)
    phi_ns = np.array([r["phi_N_MWb"] for r in rg], dtype=float)
    phi_ss = np.array([r["phi_S_MWb"] for r in rg], dtype=float)
    base_m = ts <= t_base_end
    bmin = float(np.min(phis[base_m]))
    bmed = float(np.median(phis[base_m]))
    bstd = float(np.std(phis[base_m]))
    bmax = float(np.max(phis[base_m]))
    peak = float(np.max(phis))

    def onset_at(frac):
        thr = bmin + frac * (peak - bmin)
        for i in range(len(rg) - 1):
            if ts[i] >= t_base_end - 12 and phis[i] >= thr and phis[i + 1] >= thr:
                if i + 2 >= len(rg) or phis[min(len(rg) - 1, i + 3)] > phis[i]:
                    return round(float(ts[i]), 2)
        return None

    onsets = {f"{int(round(f*100))}pct": onset_at(f) for f in (0.01, 0.02, 0.05, 0.10, 0.25)}
    gm = (phis >= bmin + 0.10 * (peak - bmin)) & (phis <= bmin + 0.90 * (peak - bmin))
    # Restrict gm to the monotone rising segment starting at t_10pct
    t10 = onsets["10pct"]
    if t10 is not None:
        gm = gm & (ts >= t10 - 0.05)
    idx_g = np.flatnonzero(gm)
    if len(idx_g) >= 2:
        dphi_dt = float(np.polyfit(ts[idx_g], phis[idx_g], 1)[0] * 1e3)
        dphiN_dt = float(np.polyfit(ts[idx_g], phi_ns[idx_g], 1)[0] * 1e3)
        dphiS_dt = float(np.polyfit(ts[idx_g], phi_ss[idx_g], 1)[0] * 1e3)
        g_recs = [rg[i] for i in idx_g]
        def gmean(key):
            vals = [r[key] for r in g_recs if r[key] is not None]
            return round(float(np.mean(vals)), 2) if vals else None
        def gmean_sub(parent, key):
            vals = [r[parent][key] for r in g_recs if r[parent] is not None and r[parent][key] is not None]
            return round(float(np.mean(vals)), 3) if vals else None
        budget = {
            "t_window": [round(float(ts[idx_g[0]]), 1), round(float(ts[idx_g[-1]]), 1)],
            "n_growth_frames": int(len(idx_g)),
            "dPhi_dt_kV": round(dphi_dt, 2),
            "dPhiN_dt_kV": round(dphiN_dt, 2),
            "dPhiS_dt_kV": round(dphiS_dt, 2),
            "frac_S_lim_mean": gmean("frac_S_lim_wt"),
            "V_O_mean_kV": gmean("V_O_kV"),
            "V_XN_mean_kV": gmean("V_XN_kV"),
            "V_XS_mean_kV": gmean("V_XS_kV"),
            "V_XN_minus_O_mean_kV": gmean("V_XN_minus_O_kV"),
            "V_XS_minus_O_mean_kV": gmean("V_XS_minus_O_kV"),
            "V_Xlim_minus_O_mean_kV": gmean("V_Xlim_minus_O_kV"),
            "Vni_XN_minus_O_mean_kV": gmean("Vni_XN_minus_O_kV"),
            "Vni_XS_minus_O_mean_kV": gmean("Vni_XS_minus_O_kV"),
            "Vni_Xlim_minus_O_mean_kV": gmean("Vni_Xlim_minus_O_kV"),
            "XS_4dom_frac_mean": gmean_sub("cn_XS", "frac_4dom"),
            "XS_has1_frac_mean": gmean_sub("cn_XS", "frac_has1"),
            "XS_only023_frac_mean": gmean_sub("cn_XS", "frac_only023"),
            "XS_dz_to_sep4_RE_mean": gmean_sub("cn_XS", "med_dz_to_sep4_RE"),
            "XN_4dom_frac_mean": gmean_sub("cn_XN", "frac_4dom"),
            "XN_has1_frac_mean": gmean_sub("cn_XN", "frac_has1"),
            "XN_dz_to_sep4_RE_mean": gmean_sub("cn_XN", "med_dz_to_sep4_RE"),
            "O_has1_frac_mean": gmean_sub("cn_O", "frac_has1"),
            "O_only023_frac_mean": gmean_sub("cn_O", "frac_only023"),
            "XS_near_sep3_2dx_mean": gmean_sub("prox_XS", "frac_near_sep_2dx"),
            "XN_near_sep3_2dx_mean": gmean_sub("prox_XN", "frac_near_sep_2dx"),
            "XS_near_null3_2dx_mean": gmean_sub("prox_XS", "frac_near_null_2dx"),
            "XN_near_null3_2dx_mean": gmean_sub("prox_XN", "frac_near_null_2dx"),
        }
    else:
        budget = {}
    return {
        "label": t_label,
        "phi_min": round(bmin, 4), "phi_base_med": round(bmed, 4),
        "phi_base_std": round(bstd, 4), "phi_base_max": round(bmax, 4),
        "phi_max": round(peak, 4),
        "onsets": onsets,
        "growth_budget": budget,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "flux_budget_and_topology.json")
    args = ap.parse_args()

    def zA(t, zh):
        zc = 1.4 + 0.045 * (t - 1056.0)
        return zc, max(0.5, zc - zh), zc + zh

    def zB(t, zh):
        zc = 0.7 - 0.052 * (t - 1092.0)
        return zc, zc - zh, zc + zh

    def zC(t, zh):
        zc = 0.3 - 0.015 * (t - 1180.0)
        return zc, zc - zh, zc + zh

    results = {"events": {}, "summaries": [], "ref2_audit": {}}

    # 1. Event A: cleanly isolated (z_o_min=1.0, starting at t=1040 for quiet baseline) AND original (z_o_min=None)
    evA_iso_raw = analyze_event(args.snaps, "EventA_isolated_raw", 1040, 1078, -3.5, 3.5, zA, 1.5, z_o_min=1.0, clean_divb=False)
    evA_iso_cln = analyze_event(args.snaps, "EventA_isolated_cln", 1046, 1078, -3.5, 3.5, zA, 1.5, z_o_min=1.0, clean_divb=True)
    evA_orig_raw = analyze_event(args.snaps, "EventA_orig_raw", 1046, 1078, -3.5, 3.5, zA, 1.5, z_o_min=None, clean_divb=False, trace_ref3_seps=False)
    evA_orig_cln = analyze_event(args.snaps, "EventA_orig_cln", 1046, 1078, -3.5, 3.5, zA, 1.5, z_o_min=None, clean_divb=True, trace_ref3_seps=False)
    # 2. Event B: raw & SOR-cleaned (+ 5 R_E crest search check)
    evB_raw = analyze_event(args.snaps, "EventB_raw", 1092, 1142, -3.5, 4.0, zB, 1.6, z_o_min=None, clean_divb=False)
    evB_cln = analyze_event(args.snaps, "EventB_cln", 1092, 1142, -3.5, 4.0, zB, 1.6, z_o_min=None, clean_divb=True)
    evB_wide = analyze_event(args.snaps, "EventB_raw_crest5RE", 1114, 1142, -3.5, 4.0, zB, 1.6, z_o_min=None, clean_divb=False, crest_search_RE=5.0, trace_ref3_seps=False)
    # 3. Event C: raw & SOR-cleaned (+ 5 R_E crest search check)
    evC_raw = analyze_event(args.snaps, "EventC_raw", 1180, 1212, -2.5, 4.0, zC, 1.6, z_o_min=None, clean_divb=False)
    evC_cln = analyze_event(args.snaps, "EventC_cln", 1180, 1212, -2.5, 4.0, zC, 1.6, z_o_min=None, clean_divb=True)
    evC_wide = analyze_event(args.snaps, "EventC_raw_crest5RE", 1180, 1212, -2.5, 4.0, zC, 1.6, z_o_min=None, clean_divb=False, crest_search_RE=5.0, trace_ref3_seps=False)

    results["events"] = {
        "EventA_isolated_raw": evA_iso_raw,
        "EventA_isolated_cln": evA_iso_cln,
        "EventA_orig_raw": evA_orig_raw,
        "EventA_orig_cln": evA_orig_cln,
        "EventB_raw": evB_raw,
        "EventB_cln": evB_cln,
        "EventB_raw_crest5RE": evB_wide,
        "EventC_raw": evC_raw,
        "EventC_cln": evC_cln,
        "EventC_raw_crest5RE": evC_wide,
    }

    results["summaries"] = [
        summarize_growth_budget(evA_iso_raw, 1050.5, 1040.0, "EventA_isolated_raw"),
        summarize_growth_budget(evA_iso_cln, 1050.5, 1046.0, "EventA_isolated_cln"),
        summarize_growth_budget(evA_orig_raw, 1058.5, 1057.0, "EventA_orig_raw"),
        summarize_growth_budget(evA_orig_cln, 1058.5, 1057.0, "EventA_orig_cln"),
        summarize_growth_budget(evB_raw, 1118.5, 1114.0, "EventB_raw"),
        summarize_growth_budget(evB_cln, 1118.5, 1114.0, "EventB_cln"),
        summarize_growth_budget(evB_wide, 1118.5, 1114.0, "EventB_raw_crest5RE"),
        summarize_growth_budget(evC_raw, 1192.5, 1180.0, "EventC_raw"),
        summarize_growth_budget(evC_cln, 1192.5, 1180.0, "EventC_cln"),
        summarize_growth_budget(evC_wide, 1192.5, 1180.0, "EventC_raw_crest5RE"),
    ]

    # Global ref=2 separator & RK4 verification on key frames of all three events
    results["ref2_audit"] = ref2_global_audit(args.snaps, {
        "EventA": {"ymin": -3.5, "ymax": 3.5, "z_func": zA, "z_half": 1.5, "z_o_min": 1.0,
                   "indices": [1054, 1058, 1062, 1066, 1072, 1076]},
        "EventB": {"ymin": -3.5, "ymax": 4.0, "z_func": zB, "z_half": 1.6, "z_o_min": None,
                   "indices": [1114, 1122, 1126, 1132, 1138]},
        "EventC": {"ymin": -2.5, "ymax": 4.0, "z_func": zC, "z_half": 1.6, "z_o_min": None,
                   "indices": [1186, 1194, 1198, 1204, 1210]},
    })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(results, indent=2))
    print(f"\nWrote {args.out}")
    print("\n=== SUMMARY TABLE ===")
    for s in results["summaries"]:
        b = s["growth_budget"]
        print(f"{s['label']:<22} Phi={s['phi_min']:.4f}->{s['phi_max']:.4f} (base_std={s['phi_base_std']:.4f}) "
              f"onsets={s['onsets']} | dP/dt={b.get('dPhi_dt_kV')} fS={b.get('frac_S_lim_mean')} "
              f"VO={b.get('V_O_mean_kV')} XN-O={b.get('V_XN_minus_O_mean_kV')} XS-O={b.get('V_XS_minus_O_mean_kV')} "
              f"Xlm-O={b.get('V_Xlim_minus_O_mean_kV')} (ni:{b.get('Vni_Xlim_minus_O_mean_kV')}) "
              f"| 4d[XS={b.get('XS_4dom_frac_mean')},XN={b.get('XN_4dom_frac_mean')}] "
              f"dz4[XS={b.get('XS_dz_to_sep4_RE_mean')},XN={b.get('XN_dz_to_sep4_RE_mean')}] "
              f"near_sep3[XS={b.get('XS_near_sep3_2dx_mean')},XN={b.get('XN_near_sep3_2dx_mean')}]")


if __name__ == "__main__":
    main()
