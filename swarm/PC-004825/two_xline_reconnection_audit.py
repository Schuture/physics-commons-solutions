#!/usr/bin/env python3
"""Comprehensive two-X-line flux-supply, crest-window, early-3D-Stokes, and
sheath-connectivity audit for PC-004825 (Events A, B, and C).

Directly quantifies how BOTH bounding X-lines (X_N and X_S) contribute to the
first reconnection and closed-island buildup:
1. Full northern & southern flux-difference (Phi_N, Phi_S, open-South sheath
   Phi_N - Phi_S) and two-sided X-minus-O voltage time series, plus fixed-core
   (|y| <= 1.5 R_E) Faraday-law closure isolating local reconnection from
   lateral y-span expansion.
2. Event B crest-window sensitivity (3 R_E clipped, 5 R_E, unclipped 8 R_E
   global northern crest, and nearest significant local northern crest) across
   the full 1092-1142 s timeline, plus Event A unclipped 5 R_E and Event C 8 R_E.
3. Exact 3D curved-magnetopause Stokes audit covering BOTH birth/early growth
   (1054-1064 s in A; 1114-1126 s in B) and main growth, for both North and
   South flux patches (and unclipped 8 R_E in B).
4. Direct domain-connectivity census of the X_N neighborhood, the intervening
   sheath (psi_S < psi < psi_N), the closed island, and the X_S neighborhood,
   alongside local QSL/reconnection diagnostics (J_y, dv_z/dz, J.E', E'_y, Q)
   for unclipped X_N vs X_S.
"""
import argparse
import glob
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_flux_and_separators import (
    connectivity_around_line,
    locate_global_4domain_separator,
    mp_profile_extended,
    two_sided_rope_flux,
)
from deep_3d_and_sor_checks import mp_profile_3d_stokes

RE = topo3d.RE
MU0 = 4.0 * np.pi * 1e-7


def zA(t, zh=1.5):
    zc = 1.4 + 0.045 * (t - 1056.0)
    return zc, max(0.5, zc - zh), zc + zh


def zB(t, zh=1.6):
    zc = 0.7 - 0.052 * (t - 1092.0)
    return zc, zc - zh, zc + zh


def zC(t, zh=1.6):
    zc = 0.3 - 0.015 * (t - 1180.0)
    return zc, zc - zh, zc + zh


def rope_flux_local_north_crest(mp, h_m, z_center_target, z_half_search=1.6,
                                z_o_bounds=None, crest_search_RE=8.0,
                                local_prom_min_mWb_m=0.20):
    """Variant of two_sided_rope_flux that tracks the FIRST significant local
    maximum of psi(z) north of O (where psi subsequently drops by at least
    local_prom_min_mWb_m before rising again, or else the global maximum within
    crest_search_RE). Captures intermediate local northern X-lines between Event B
    and the global northern 4-domain separator.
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
    s_lim = np.zeros(n_y, dtype=bool)
    dz_m = np.diff(zs) * RE
    c_rad = int(round(crest_search_RE * RE / h_m))
    prom_thr = local_prom_min_mWb_m * 1e-3  # Wb/m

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
                in_glob = c + int(np.argmax(psi[c:n_hi + 1]))
                prom = min(psi[is_max] - psi[c], psi[in_glob] - psi[c])
                if prom > best_prom:
                    best_prom = prom
                    best_io, best_ln, best_rn = c, in_glob, is_max
        if best_io >= 0 and best_prom > 0:
            # Find first significant local maximum north of best_io (with drop >= prom_thr)
            n_hi = min(len(zs) - 1, best_io + c_rad)
            in_loc = best_ln
            for q in range(best_io + 1, n_hi):
                if psi[q] >= psi[q - 1] and psi[q] >= psi[q + 1] and psi[q] > psi[best_io]:
                    # Check subsequent minimum before n_hi (or before psi exceeds psi[q])
                    drop = 0.0
                    for q2 in range(q + 1, n_hi + 1):
                        if psi[q] - psi[q2] > drop:
                            drop = psi[q] - psi[q2]
                        if psi[q2] > psi[q]:
                            break
                    if drop >= prom_thr:
                        in_loc = q
                        break
            pn = psi[in_loc] - psi[best_io]
            ps = psi[best_rn] - psi[best_io]
            dpsi_n[r] = pn
            dpsi_s[r] = ps
            dpsis[r] = min(pn, ps)
            z_os[r] = zs[best_io]
            z_xns[r] = zs[in_loc]
            z_xss[r] = zs[best_rn]
            x_os[r] = xmp[r, best_io]
            x_xns[r] = xmp[r, in_loc]
            x_xss[r] = xmp[r, best_rn]
            ey_os[r] = ey[r, best_io]
            ey_xns[r] = ey[r, in_loc]
            ey_xss[r] = ey[r, best_rn]
            s_lim[r] = (ps <= pn)

    act = dpsis > 0
    n_act = int(np.sum(act))
    fac = h_m * 1e-6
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
        "clipped_n_frac": 0.0,
        "clipped_s_frac": 0.0,
        "z_O_wt": wmean(z_os),
        "z_XN_wt": wmean(z_xns),
        "z_XS_wt": wmean(z_xss),
        "V_O_kV": float(np.nansum(ey_os[act]) * fac) if n_act else 0.0,
        "V_XN_kV": float(np.nansum(ey_xns[act]) * fac) if n_act else 0.0,
        "V_XS_kV": float(np.nansum(ey_xss[act]) * fac) if n_act else 0.0,
        "V_XN_minus_O_kV": float(np.nansum((ey_xns - ey_os)[act]) * fac) if n_act else 0.0,
        "V_XS_minus_O_kV": float(np.nansum((ey_xss - ey_os)[act]) * fac) if n_act else 0.0,
        "V_Xlim_minus_O_kV": float(np.nansum((np.where(s_lim, ey_xss, ey_xns) - ey_os)[act]) * fac) if n_act else 0.0,
        "Vni_XN_minus_O_kV": None,
        "Vni_XS_minus_O_kV": None,
        "Vni_Xlim_minus_O_kV": None,
        "_arrays": {
            "ys": ys, "dpsis": dpsis, "s_lim": s_lim,
            "z_os": z_os, "z_xns": z_xns, "z_xss": z_xss,
            "x_os": x_os, "x_xns": x_xns, "x_xss": x_xss,
        },
    }


def _pack_row(t, rf, z_sep4_med, cn_XS, cn_XN):
    def r4(v): return round(float(v), 4) if (v is not None and np.isfinite(v)) else None
    def r2(v): return round(float(v), 2) if (v is not None and np.isfinite(v)) else None
    return {
        "t": round(t, 2),
        "n_act_y": int(rf["n_act_y"]),
        "phi_pol_MWb": r4(rf["phi_pol_MWb"]),
        "phi_S_MWb": r4(rf["phi_S_MWb"]),
        "phi_N_MWb": r4(rf["phi_N_MWb"]),
        "phi_sheath_MWb": r4(rf["phi_N_MWb"] - rf["phi_S_MWb"]),
        "frac_S_lim_wt": round(float(rf["frac_S_lim_wt"]), 3) if np.isfinite(rf["frac_S_lim_wt"]) else None,
        "clipped_n_frac": round(float(rf["clipped_n_frac"]), 3),
        "clipped_s_frac": round(float(rf["clipped_s_frac"]), 3),
        "z_XS_wt": r2(rf["z_XS_wt"]),
        "z_O_wt": r2(rf["z_O_wt"]),
        "z_XN_wt": r2(rf["z_XN_wt"]),
        "z_sep4_med_RE": r2(z_sep4_med) if z_sep4_med is not None else None,
        "V_O_kV": r2(rf["V_O_kV"]),
        "V_XS_minus_O_kV": r2(rf["V_XS_minus_O_kV"]),
        "V_XN_minus_O_kV": r2(rf["V_XN_minus_O_kV"]),
        "V_Xlim_minus_O_kV": r2(rf["V_Xlim_minus_O_kV"]),
        "Vni_XS_minus_O_kV": r2(rf.get("Vni_XS_minus_O_kV")),
        "Vni_XN_minus_O_kV": r2(rf.get("Vni_XN_minus_O_kV")),
        "Vni_Xlim_minus_O_kV": r2(rf.get("Vni_Xlim_minus_O_kV")),
        "XS_4dom": cn_XS["frac_4dom"],
        "XN_4dom": cn_XN["frac_4dom"],
        "XS_dz4_RE": cn_XS["med_dz_to_sep4_RE"],
        "XN_dz4_RE": cn_XN["med_dz_to_sep4_RE"],
    }


def run_series(snaps_dir, tmin, tmax, y_range, z_func, z_half, z_o_min=None,
               crest_modes=(3.0,), clean_divb=False):
    files = sorted(glob.glob(str(snaps_dir / "fha_*.npz")))
    sel = []
    for fp in files:
        with np.load(fp) as d:
            t = float(d["time"])
        if tmin - 0.5 <= t <= tmax + 0.5:
            sel.append((t, fp))
    sel.sort()
    out = {str(m): [] for m in crest_modes}
    for t, fp in sel:
        d = np.load(fp)
        g = topo3d.build_ref3_grid(d)
        h = g["meta"]["h"]
        if clean_divb:
            Bc, _ = topo3d.clean_divB_sor(g["B"], h, n_iter=800, omega=1.80)
            g["B"] = Bc
        zc, z_lo, z_hi = z_func(t, z_half)
        zob = (max(z_o_min, z_lo), z_hi) if z_o_min is not None else None
        mp_full = mp_profile_extended(g, y_range, (-6.5, 6.5))
        z_sep4_map = locate_global_4domain_separator(g, mp_full)
        ok_s4 = np.isfinite(z_sep4_map)
        z_sep4_med = float(np.median(z_sep4_map[ok_s4])) if np.any(ok_s4) else None

        for mode in crest_modes:
            if mode == "local":
                rf = rope_flux_local_north_crest(mp_full, h, zc, z_half_search=z_half,
                                                 z_o_bounds=zob, crest_search_RE=8.0,
                                                 local_prom_min_mWb_m=0.20)
            else:
                rf = two_sided_rope_flux(mp_full, h, zc, z_half_search=z_half,
                                         z_o_bounds=zob, crest_search_RE=float(mode))
            arr = rf["_arrays"]
            cn_XS = connectivity_around_line(g, arr["ys"], arr["x_xss"], arr["z_xss"], arr["dpsis"], z_sep4_map, mp_full["ys"])
            cn_XN = connectivity_around_line(g, arr["ys"], arr["x_xns"], arr["z_xns"], arr["dpsis"], z_sep4_map, mp_full["ys"])
            out[str(mode)].append(_pack_row(t, rf, z_sep4_med, cn_XS, cn_XN))
    return out


def summarize_crossover(rows, t_growth_lo, t_growth_hi):
    """Summarize X_N vs X_S crossover, mean voltages, Faraday slopes, and separator proximity."""
    act = [r for r in rows if r["n_act_y"] > 0]
    xn_lead = [r["t"] for r in act if r["V_XN_minus_O_kV"] > r["V_XS_minus_O_kV"]]
    xs_lead = [r["t"] for r in act if r["V_XS_minus_O_kV"] > r["V_XN_minus_O_kV"]]
    grow = [r for r in rows if t_growth_lo - 0.5 <= r["t"] <= t_growth_hi + 0.5 and r["n_act_y"] > 0]
    ts = np.array([r["t"] for r in grow], dtype=float)
    def slope(key):
        if len(grow) < 2:
            return None
        return round(float(np.polyfit(ts, [r[key] for r in grow], 1)[0] * 1e3), 2)
    def mmean(key):
        vals = [r[key] for r in grow if r[key] is not None]
        return round(float(np.mean(vals)), 3) if vals else None
    return {
        "n_frames": len(rows),
        "t_window_growth": [t_growth_lo, t_growth_hi],
        "t_XN_gt_XS_range": [xn_lead[0], xn_lead[-1]] if xn_lead else None,
        "n_XN_gt_XS": len(xn_lead),
        "t_XS_gt_XN_range": [xs_lead[0], xs_lead[-1]] if xs_lead else None,
        "n_XS_gt_XN": len(xs_lead),
        "phi_N_max_MWb": round(max((r["phi_N_MWb"] for r in rows), default=0.0), 4),
        "phi_S_max_MWb": round(max((r["phi_S_MWb"] for r in rows), default=0.0), 4),
        "phi_sheath_max_MWb": round(max((r["phi_sheath_MWb"] for r in rows), default=0.0), 4),
        "dPhiS_dt_kV": slope("phi_S_MWb"),
        "dPhiN_dt_kV": slope("phi_N_MWb"),
        "dPhiSheath_dt_kV": slope("phi_sheath_MWb"),
        "V_O_mean_kV": mmean("V_O_kV"),
        "V_XS_m_O_mean_kV": mmean("V_XS_minus_O_kV"),
        "V_XN_m_O_mean_kV": mmean("V_XN_minus_O_kV"),
        "V_Xlim_m_O_mean_kV": mmean("V_Xlim_minus_O_kV"),
        "Vni_XS_m_O_mean_kV": mmean("Vni_XS_minus_O_kV"),
        "Vni_XN_m_O_mean_kV": mmean("Vni_XN_minus_O_kV"),
        "Vni_Xlim_m_O_mean_kV": mmean("Vni_Xlim_minus_O_kV"),
        "clN_mean": mmean("clipped_n_frac"),
        "XN_4dom_mean": mmean("XN_4dom"),
        "XS_4dom_mean": mmean("XS_4dom"),
        "XN_dz4_RE_mean": mmean("XN_dz4_RE"),
        "XS_dz4_RE_mean": mmean("XS_dz4_RE"),
    }


def stokes_3d_one(g, y_range, zc, z_half, z_o_min, crest_RE):
    """Exact 3D curved-magnetopause Stokes audit on a single snapshot for both South and North patches."""
    h = g["meta"]["h"]
    z_lo, z_hi = (max(0.5, zc - z_half), zc + z_half) if z_o_min is not None else (zc - z_half, zc + z_half)
    mp = mp_profile_3d_stokes(g, y_range, (-6.5, 6.5))
    ys, zs, xmp, bx, by, ex, ey, ez = (mp[k] for k in ("ys", "zs", "xmp", "bx", "by", "ex", "ey", "ez"))
    n_y, n_z = len(ys), len(zs)
    dy_m = h
    dz_m = np.diff(zs) * RE
    c_rad = int(round(crest_RE * RE / h))

    dx_dy = np.full_like(xmp, np.nan)
    dx_dy[1:-1, :] = (xmp[2:, :] - xmp[:-2, :]) / (2.0 * (h / RE))
    dx_dy[0, :] = (xmp[1, :] - xmp[0, :]) / (h / RE)
    dx_dy[-1, :] = (xmp[-1, :] - xmp[-2, :]) / (h / RE)
    dx_dz = np.full_like(xmp, np.nan)
    dx_dz[:, 1:-1] = (xmp[:, 2:] - xmp[:, :-2]) / (2.0 * (h / RE))
    dx_dz[:, 0] = (xmp[:, 1] - xmp[:, 0]) / (h / RE)
    dx_dz[:, -1] = (xmp[:, -1] - xmp[:, -2]) / (h / RE)

    io = np.full(n_y, -1, dtype=int)
    in_ = np.full(n_y, -1, dtype=int)
    is_ = np.full(n_y, -1, dtype=int)
    d2s = np.zeros(n_y); d3s = np.zeros(n_y)
    d2n = np.zeros(n_y); d3n = np.zeros(n_y)
    for r in range(n_y):
        b = bx[r]
        ok = np.isfinite(b)
        if np.sum(ok) < 6:
            continue
        bf = np.where(ok, b, 0.0)
        psi = np.zeros(n_z)
        psi[1:] = np.cumsum(0.5 * (bf[:-1] + bf[1:]) * 1e-9 * dz_m)
        best_prom = 0.0
        bio = bln = brn = -1
        for c in range(1, n_z - 1):
            if abs(zs[c] - zc) > z_half:
                continue
            if z_o_min is not None and not (max(z_o_min, z_lo) <= zs[c] <= z_hi):
                continue
            if not (ok[c - 1] and ok[c] and ok[c + 1]):
                continue
            if psi[c] <= psi[c - 1] and psi[c] <= psi[c + 1]:
                s_lo = max(0, c - c_rad)
                n_hi = min(n_z - 1, c + c_rad)
                im_s = s_lo + int(np.argmax(psi[s_lo:c + 1]))
                im_n = c + int(np.argmax(psi[c:n_hi + 1]))
                prom = min(psi[im_s] - psi[c], psi[im_n] - psi[c])
                if prom > best_prom:
                    best_prom = prom
                    bio, bln, brn = c, im_n, im_s
        if bio >= 0 and best_prom > 0:
            io[r], in_[r], is_[r] = bio, bln, brn
            bn = np.where(np.isfinite(bx[r]) & np.isfinite(by[r]) & np.isfinite(dx_dy[r]),
                          bx[r] - by[r] * dx_dy[r], bf)
            d2s[r] = float(-np.sum(0.5 * (bf[brn:bio] + bf[brn + 1:bio + 1]) * 1e-9 * dz_m[brn:bio]))
            d3s[r] = float(-np.sum(0.5 * (bn[brn:bio] + bn[brn + 1:bio + 1]) * 1e-9 * dz_m[brn:bio]))
            d2n[r] = float(np.sum(0.5 * (bf[bio:bln] + bf[bio + 1:bln + 1]) * 1e-9 * dz_m[bio:bln]))
            d3n[r] = float(np.sum(0.5 * (bn[bio:bln] + bn[bio + 1:bln + 1]) * 1e-9 * dz_m[bio:bln]))

    act = io >= 0
    fac = dy_m * 1e-6

    def stokes_terms(idx_x, side):
        act_idx = np.flatnonzero(act)
        if len(act_idx) < 2:
            return {"V_2D_kV": 0.0, "dV_tilt_kV": 0.0, "dV_slope_kV": 0.0, "dV_cap_kV": 0.0, "V_3D_total_kV": 0.0}
        v_ey = v_tilt = v_slope = v_cap = 0.0
        for q, r in enumerate(act_idx):
            co, cx = io[r], idx_x[r]
            v_ey += (ey[r, cx] - ey[r, co]) * fac
            r_lo = act_idx[q - 1] if (q > 0 and act_idx[q - 1] == r - 1) else r
            r_hi = act_idx[q + 1] if (q + 1 < len(act_idx) and act_idx[q + 1] == r + 1) else r
            if r_hi > r_lo:
                dy_seg = (r_hi - r_lo) * (h / RE)
                dx_x = (xmp[r_hi, idx_x[r_hi]] - xmp[r_lo, idx_x[r_lo]]) / dy_seg
                dx_o = (xmp[r_hi, io[r_hi]] - xmp[r_lo, io[r_lo]]) / dy_seg
                dz_x = (zs[idx_x[r_hi]] - zs[idx_x[r_lo]]) / dy_seg
                dz_o = (zs[io[r_hi]] - zs[io[r_lo]]) / dy_seg
                if np.isfinite(dx_x) and np.isfinite(dx_o):
                    v_tilt += (ex[r, cx] * dx_x - ex[r, co] * dx_o) * fac
                if np.isfinite(dz_x) and np.isfinite(dz_o):
                    v_slope += (ez[r, cx] * dz_x - ez[r, co] * dz_o) * fac
        for q, r in enumerate(act_idx):
            is_l = (q == 0 or act_idx[q - 1] != r - 1)
            is_r = (q == len(act_idx) - 1 or act_idx[q + 1] != r + 1)
            if is_l or is_r:
                c0, c1 = (idx_x[r], io[r]) if side == "S" else (io[r], idx_x[r])
                if c1 > c0:
                    integ = ez[r, c0:c1 + 1] + ex[r, c0:c1 + 1] * np.nan_to_num(dx_dz[r, c0:c1 + 1])
                    cv = float(np.sum(0.5 * (integ[:-1] + integ[1:]) * dz_m[c0:c1]) * 1e-6)
                    sgn = (+1.0 if side == "S" else -1.0) * (+1.0 if is_r else -1.0)
                    v_cap += sgn * cv
        return {
            "V_2D_kV": round(v_ey, 2),
            "dV_tilt_kV": round(v_tilt, 2),
            "dV_slope_kV": round(v_slope, 2),
            "dV_cap_kV": round(v_cap, 2),
            "V_3D_total_kV": round(v_ey + v_tilt + v_slope + v_cap, 2),
        }

    return {
        "n_act_y": int(np.sum(act)),
        "PhiS_2D_MWb": round(float(np.sum(d2s) * fac), 4),
        "PhiS_3D_MWb": round(float(np.sum(d3s) * fac), 4),
        "PhiN_2D_MWb": round(float(np.sum(d2n) * fac), 4),
        "PhiN_3D_MWb": round(float(np.sum(d3n) * fac), 4),
        "South": stokes_terms(is_, "S"),
        "North": stokes_terms(in_, "N"),
    }


def sheath_connectivity_and_qsl_one(g, y_range, zc, z_half, z_o_min, crest_RE):
    """Measure vg_connection domain composition in the intervening open-South sheath
    (psi_S < psi < psi_N), inside the island (psi < psi_S), and around X_N and X_S,
    plus local reconnection/QSL diagnostics (J_y, dv_z/dz, J.E', E'_y, Q) along X_S, O, X_N.
    """
    m = g["meta"]
    h = m["h"]
    nx, ny, nz = g["fr"].shape
    xs = (m["x0"] + np.arange(nx) * h) / RE
    ys_g = (m["y0"] + np.arange(ny) * h) / RE
    zs_g = (m["z0"] + np.arange(nz) * h) / RE

    z_lo, z_hi = (max(0.5, zc - z_half), zc + z_half) if z_o_min is not None else (zc - z_half, zc + z_half)
    zob = (max(z_o_min, z_lo), z_hi) if z_o_min is not None else None
    mp = mp_profile_extended(g, y_range, (-6.5, 6.5))
    rf = two_sided_rope_flux(mp, h, zc, z_half_search=z_half, z_o_bounds=zob, crest_search_RE=crest_RE)
    arr = rf["_arrays"]
    ys, zs, bx, xmp = mp["ys"], mp["zs"], mp["bx"], mp["xmp"]
    dz_m = np.diff(zs) * RE

    # Sheath connectivity: cells on the B_z=0 MP surface (i_mp +- 1 in x) between z_edge_N (psi=psi_S) and z_XN
    sheath_cn = {0: 0, 1: 0, 2: 0, 3: 0}
    island_cn = {0: 0, 1: 0, 2: 0, 3: 0}
    act = arr["dpsis"] > 0
    for r in np.flatnonzero(act):
        b = bx[r]
        ok = np.isfinite(b)
        bf = np.where(ok, b, 0.0)
        psi = np.zeros(len(zs))
        psi[1:] = np.cumsum(0.5 * (bf[:-1] + bf[1:]) * 1e-9 * dz_m)
        co = int(np.argmin(np.abs(zs - arr["z_os"][r])))
        cn_idx = int(np.argmin(np.abs(zs - arr["z_xns"][r])))
        cs_idx = int(np.argmin(np.abs(zs - arr["z_xss"][r])))
        psi_lim = min(psi[cn_idx], psi[cs_idx])
        jg = int(np.argmin(np.abs(ys_g - ys[r])))
        for c in range(cs_idx, cn_idx + 1):
            xv = xmp[r, c]
            if not np.isfinite(xv):
                continue
            ig = int(np.argmin(np.abs(xs - xv)))
            kg = int(np.argmin(np.abs(zs_g - zs[c])))
            code = int(g["cn"][ig, jg, kg])
            if code not in (0, 1, 2, 3):
                continue
            if psi[c] <= psi_lim:
                island_cn[code] += 1
            else:
                sheath_cn[code] += 1

    def to_pct(dct):
        tot = sum(dct.values())
        return {str(k): round(100.0 * v / max(1, tot), 1) for k, v in dct.items()} | {"n_cells": tot}

    # Local reconnection & QSL diagnostics along X_S, O, X_N
    B = g["B"] * 1e-9
    E = g["E"] * 1e-3
    V = g["V"] * 1e3
    Jx = ((B[1:-1, 2:, 1:-1, 2] - B[1:-1, :-2, 1:-1, 2]) - (B[1:-1, 1:-1, 2:, 1] - B[1:-1, 1:-1, :-2, 1])) / (2 * h * MU0)
    Jy = ((B[1:-1, 1:-1, 2:, 0] - B[1:-1, 1:-1, :-2, 0]) - (B[2:, 1:-1, 1:-1, 2] - B[:-2, 1:-1, 1:-1, 2])) / (2 * h * MU0)
    Jz = ((B[2:, 1:-1, 1:-1, 1] - B[:-2, 1:-1, 1:-1, 1]) - (B[1:-1, 2:, 1:-1, 0] - B[1:-1, :-2, 1:-1, 0])) / (2 * h * MU0)
    Ep = E + np.cross(V, B)
    JEp = np.full((nx, ny, nz), np.nan)
    JEp[1:-1, 1:-1, 1:-1] = (Jx * Ep[1:-1, 1:-1, 1:-1, 0] + Jy * Ep[1:-1, 1:-1, 1:-1, 1] + Jz * Ep[1:-1, 1:-1, 1:-1, 2]) * 1e12
    Jy_nA = np.full((nx, ny, nz), np.nan)
    Jy_nA[1:-1, 1:-1, 1:-1] = Jy * 1e9
    dvz_dz = np.full((nx, ny, nz), np.nan)
    dvz_dz[:, :, 1:-1] = (g["V"][:, :, 2:, 2] - g["V"][:, :, :-2, 2]) * 1e3 / (2 * h) * 1e3

    w = arr["dpsis"] / (np.sum(arr["dpsis"]) + 1e-30)

    def local_Q(x_re, y_re, z_re):
        eps = 0.25 * h
        p0 = np.array([x_re * RE, y_re * RE, z_re * RE])
        def q_dir(sgn):
            def ep(p):
                return topo3d.trace_curve(g, p, sgn=sgn, ds_fac=0.25, max_steps=50, stop_r_earth=4.8 * RE)[-1]
            ux = (ep(p0 + np.array([eps, 0, 0])) - ep(p0 - np.array([eps, 0, 0]))) / (2 * eps)
            uz = (ep(p0 + np.array([0, 0, eps])) - ep(p0 - np.array([0, 0, eps]))) / (2 * eps)
            frob2 = float(np.dot(ux, ux) + np.dot(uz, uz))
            area = float(np.linalg.norm(np.cross(ux, uz)))
            return frob2 / max(area, 1e-6)
        return 0.5 * (q_dir(+1.0) + q_dir(-1.0))

    qsl = {}
    for lbl, x_a, z_a in [("XS", arr["x_xss"], arr["z_xss"]), ("O", arr["x_os"], arr["z_os"]), ("XN", arr["x_xns"], arr["z_xns"])]:
        jys, dvzs, jeps, eys, qs, ws = [], [], [], [], [], []
        for ir in np.flatnonzero(act):
            xv, yv, zv = x_a[ir], ys[ir], z_a[ir]
            if not (np.isfinite(xv) and np.isfinite(zv)):
                continue
            i = int(np.argmin(np.abs(xs - xv)))
            j = int(np.argmin(np.abs(ys_g - yv)))
            k = int(np.argmin(np.abs(zs_g - zv)))
            if np.isfinite(Jy_nA[i, j, k]) and np.isfinite(dvz_dz[i, j, k]) and np.isfinite(JEp[i, j, k]):
                jys.append(Jy_nA[i, j, k]); dvzs.append(dvz_dz[i, j, k])
                jeps.append(JEp[i, j, k]); eys.append(Ep[i, j, k, 1] * 1e3)
                ws.append(w[ir])
                if ir % 4 == 0:
                    qs.append(local_Q(xv, yv, zv))
        ws = np.array(ws)
        ws = ws / (np.sum(ws) + 1e-30)
        qsl[lbl] = {
            "Jy_nA_m2": round(float(np.sum(ws * jys)), 1) if len(ws) else None,
            "dvz_dz_mHz": round(float(np.sum(ws * dvzs)), 1) if len(ws) else None,
            "JEp_pW_m3": round(float(np.sum(ws * jeps)), 1) if len(ws) else None,
            "Epy_mV_m": round(float(np.sum(ws * eys)), 2) if len(ws) else None,
            "med_Q": round(float(np.median(qs)), 1) if len(qs) else None,
        }

    return {"sheath_cn_pct": to_pct(sheath_cn), "island_cn_pct": to_pct(island_cn), "qsl": qsl}


def make_two_xline_topology_figure(snaps_dir, out_png):
    """1x4 meridional (x, z) cross-section figure at y ~ 0 showing vg_connection domains,
    in-plane (B_x, B_z) field lines, B_z = 0 magnetopause, X_N / O / X_S locations, and
    projected 3D RK4 open-South field lines draping from X_N over O into X_S.
    """
    from analyze_flux_and_separators import trace_connectivity_rk4

    panels = [
        ("Event A birth (t = 1060 s)\n$X_N$ leads (+15.8 vs +11.1 kV)", 1060, (-3.5, 3.5), zA, 1.5, 1.0, 5.0, (0.0, 5.2)),
        ("Event A growth (t = 1068 s)\n$X_S$ overtakes (+25.7 vs +21.5 kV)", 1068, (-3.5, 3.5), zA, 1.5, 1.0, 5.0, (0.0, 5.2)),
        ("Event A breakthrough (t = 1076 s)\n$X_S$ hits closed|IMF (open-N forms)", 1076, (-3.5, 3.5), zA, 1.5, 1.0, 5.0, (0.0, 5.2)),
        ("Event B growth (t = 1126 s)\nUnclipped $X_N$ (+61.9 vs +24.1 kV)", 1126, (-3.5, 4.0), zB, 1.6, None, 8.0, (-3.0, 5.2)),
    ]
    cmap = ListedColormap(["#c7e9c0", "#fc9272", "#6baed6", "#fee391"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)

    fig, axes = plt.subplots(1, 4, figsize=(15.0, 5.1))
    for p_idx, (title, idx, yr, zf, zh, zomin, cr, zlim) in enumerate(panels):
        ax = axes[p_idx]
        d = np.load(snaps_dir / f"fha_{idx:04d}.npz")
        t = float(d["time"])
        g3 = topo3d.build_ref3_grid(d)
        g2 = topo3d.build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))
        m = g3["meta"]
        h = m["h"]
        nx, ny, nz = g3["fr"].shape
        xs = (m["x0"] + np.arange(nx) * h) / RE
        ys = (m["y0"] + np.arange(ny) * h) / RE
        zs = (m["z0"] + np.arange(nz) * h) / RE
        j0 = int(np.argmin(np.abs(ys - 0.0)))
        y0 = float(ys[j0])

        xm = (xs >= 8.7) & (xs <= 11.4)
        zm = (zs >= zlim[0] - 0.2) & (zs <= zlim[1] + 0.2)
        xs_s, zs_s = xs[xm], zs[zm]
        cn_sl = g3["cn"][np.ix_(xm, [j0], zm)][:, 0, :].astype(float)
        cn_sl[cn_sl < 0] = np.nan
        bx_sl = g3["B"][np.ix_(xm, [j0], zm, [0])][:, 0, :, 0]
        bz_sl = g3["B"][np.ix_(xm, [j0], zm, [2])][:, 0, :, 0]

        X, Z = np.meshgrid(xs_s, zs_s, indexing="ij")
        ax.pcolormesh(X, Z, cn_sl, cmap=cmap, norm=norm, shading="nearest", zorder=1)
        ax.contour(X, Z, bz_sl, levels=[0.0], colors="k", linestyles="--", linewidths=1.1, zorder=3)
        # In-plane field lines (streamplot needs uniform 1D x, z with shape (len(z), len(x)))
        ax.streamplot(xs_s, zs_s, np.nan_to_num(bx_sl.T), np.nan_to_num(bz_sl.T),
                      color="#222222", linewidth=0.65, density=1.25, arrowsize=0.65, zorder=2)

        # Locate X_S, O, X_N on this meridian
        zc, z_lo, z_hi = zf(t, zh)
        zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
        mp = mp_profile_extended(g3, yr, (-6.5, 6.5))
        rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
        iy0 = int(np.argmin(np.abs(mp["ys"] - y0)))
        arr = rf["_arrays"]
        xxs, zxs = float(arr["x_xss"][iy0]), float(arr["z_xss"][iy0])
        xo, zo = float(arr["x_os"][iy0]), float(arr["z_os"][iy0])
        xxn, zxn = float(arr["x_xns"][iy0]), float(arr["z_xns"][iy0])

        # Highlight a 3D RK4 open-South field line entering near X_S and draping north over O
        if p_idx in (0, 1, 3) and np.isfinite(xxs) and np.isfinite(zxs):
            dxf_candidates = (-0.5, 0.5) if p_idx < 3 else (-1.0, 2.0)
            for dxf in dxf_candidates:
                p0 = np.array([(xxs + dxf * (h / RE)) * RE, y0 * RE, zxs * RE])
                if trace_connectivity_rk4(g2, p0, max_steps=2000, ds_fac=0.2, r_earth=4.8 * RE) == 2:
                    pf = topo3d.trace_curve(g2, p0, sgn=+1.0, ds_fac=0.2, max_steps=900, stop_r_earth=4.8 * RE) / RE
                    pb = topo3d.trace_curve(g2, p0, sgn=-1.0, ds_fac=0.2, max_steps=900, stop_r_earth=4.8 * RE) / RE
                    tr = np.vstack([pb[::-1], pf[1:]])
                    in_view = (tr[:, 0] >= 8.7) & (tr[:, 0] <= 11.4) & (tr[:, 2] >= zlim[0]) & (tr[:, 2] <= zlim[1])
                    if np.sum(in_view) > 5 and np.max(tr[:, 2]) > zo + 0.5:
                        ax.plot(tr[:, 0], tr[:, 2], color="#c51b8a", lw=2.0, zorder=4)
                        break

        # Plot X_N, O, X_S markers (+ clipped 3 R_E X_N in Event B)
        if np.isfinite(xxn) and np.isfinite(zxn):
            ax.scatter(xxn, zxn, marker="^", s=95, c="#006d2c", edgecolors="k", linewidths=0.9, zorder=6)
        if np.isfinite(xo) and np.isfinite(zo):
            ax.scatter(xo, zo, marker="o", s=70, c="white", edgecolors="k", linewidths=1.1, zorder=6)
        if np.isfinite(xxs) and np.isfinite(zxs):
            ax.scatter(xxs, zxs, marker="v", s=95, c="#08519c", edgecolors="k", linewidths=0.9, zorder=6)
        if p_idx == 3:
            rf3 = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=3.0)
            a3 = rf3["_arrays"]
            ax.scatter(a3["x_xns"][iy0], a3["z_xns"][iy0], marker="s", s=65, facecolors="none",
                       edgecolors="#006d2c", linewidths=1.6, zorder=6)

        ax.set_xlim(8.8, 11.35)
        ax.set_ylim(zlim[0], zlim[1])
        ax.set_title(title, fontsize=9.3, fontweight="bold")
        ax.set_xlabel(r"$x_{\mathrm{GSE}}$ [$R_E$]")
        if p_idx == 0:
            ax.set_ylabel(r"$z_{\mathrm{GSE}}$ [$R_E$]")
        ax.grid(alpha=0.2)

    handles = [
        Patch(facecolor="#c7e9c0", edgecolor="k", lw=0.5, label="Closed (cn=0)"),
        Patch(facecolor="#fc9272", edgecolor="k", lw=0.5, label="Open-North (cn=1)"),
        Patch(facecolor="#6baed6", edgecolor="k", lw=0.5, label="Open-South (cn=2)"),
        Patch(facecolor="#fee391", edgecolor="k", lw=0.5, label="IMF (cn=3)"),
        Line2D([0], [0], color="k", ls="--", lw=1.1, label=r"$B_z=0$ MP"),
        Line2D([0], [0], color="#c51b8a", lw=2.0, label=r"3D RK4 open-S draping line"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#006d2c", markeredgecolor="k", ms=8, label=r"$X_N$ (4-dom sep)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="w", markeredgecolor="k", ms=7, label=r"O-line $O$"),
        Line2D([0], [0], marker="v", color="w", markerfacecolor="#08519c", markeredgecolor="k", ms=8, label=r"$X_S$ (bounding)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="none", markeredgecolor="#006d2c", ms=7, mew=1.5, label=r"Clipped $3\,R_E$ $X_N$ (B)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8.0, frameon=True, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(
        r"Meridional ($y = -0.08\,R_E$) two-X-line connectivity & 3D RK4 open-South draping across Events A and B",
        fontsize=11.0, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0, 0.09, 1, 0.95])
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_png}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "two_xline_audit.json")
    ap.add_argument("--fig", type=Path, default=Path(__file__).parent / "fig_two_xline_topology.png")
    args = ap.parse_args()

    res = {"series": {}, "summaries": {}, "stokes_3d_early_and_growth": {}, "sheath_and_qsl": {}}

    print("=== 1. Event A: unclipped 5 R_E + fixed core |y|<=1.5 R_E (raw & cln) ===", flush=True)
    evA_raw = run_series(args.snaps, 1040, 1078, (-3.5, 3.5), zA, 1.5, z_o_min=1.0, crest_modes=(3.0, 5.0), clean_divb=False)
    evA_cln = run_series(args.snaps, 1046, 1078, (-3.5, 3.5), zA, 1.5, z_o_min=1.0, crest_modes=(3.0, 5.0), clean_divb=True)
    evA_core = run_series(args.snaps, 1052, 1078, (-1.5, 1.5), zA, 1.5, z_o_min=1.0, crest_modes=(5.0,), clean_divb=False)
    res["series"]["EventA_iso_raw_cr3"] = evA_raw["3.0"]
    res["series"]["EventA_iso_raw_cr5"] = evA_raw["5.0"]
    res["series"]["EventA_iso_cln_cr3"] = evA_cln["3.0"]
    res["series"]["EventA_iso_cln_cr5"] = evA_cln["5.0"]
    res["series"]["EventA_core_y1p5_raw_cr5"] = evA_core["5.0"]

    print("=== 2. Event B: crest-window audit (3, 5, 8 R_E & nearest local crest) + fixed core ===", flush=True)
    evB_raw = run_series(args.snaps, 1092, 1142, (-3.5, 4.0), zB, 1.6, z_o_min=None, crest_modes=(3.0, 5.0, 8.0, "local"), clean_divb=False)
    evB_cln = run_series(args.snaps, 1092, 1142, (-3.5, 4.0), zB, 1.6, z_o_min=None, crest_modes=(8.0,), clean_divb=True)
    evB_core = run_series(args.snaps, 1112, 1142, (-1.5, 1.5), zB, 1.6, z_o_min=None, crest_modes=(3.0, 8.0), clean_divb=False)
    res["series"]["EventB_raw_cr3_fullmp"] = evB_raw["3.0"]
    res["series"]["EventB_raw_cr5_full"] = evB_raw["5.0"]
    res["series"]["EventB_raw_cr8_unclipped"] = evB_raw["8.0"]
    res["series"]["EventB_raw_local_north"] = evB_raw["local"]
    res["series"]["EventB_cln_cr8_unclipped"] = evB_cln["8.0"]
    res["series"]["EventB_core_y1p5_cr3"] = evB_core["3.0"]
    res["series"]["EventB_core_y1p5_cr8"] = evB_core["8.0"]

    print("=== 3. Event C: 3 R_E vs unclipped 8 R_E ===", flush=True)
    evC_raw = run_series(args.snaps, 1180, 1212, (-2.5, 4.0), zC, 1.6, z_o_min=None, crest_modes=(3.0, 8.0), clean_divb=False)
    res["series"]["EventC_raw_cr3_fullmp"] = evC_raw["3.0"]
    res["series"]["EventC_raw_cr8_unclipped"] = evC_raw["8.0"]

    for k, (lo, hi) in [
        ("EventA_iso_raw_cr3", (1061, 1074)),
        ("EventA_iso_raw_cr5", (1061, 1074)),
        ("EventA_iso_cln_cr3", (1063, 1076)),
        ("EventA_iso_cln_cr5", (1063, 1076)),
        ("EventA_core_y1p5_raw_cr5", (1058, 1074)),
        ("EventB_raw_cr3_fullmp", (1125, 1140)),
        ("EventB_raw_cr5_full", (1125, 1140)),
        ("EventB_raw_cr8_unclipped", (1125, 1140)),
        ("EventB_raw_local_north", (1125, 1140)),
        ("EventB_cln_cr8_unclipped", (1124, 1140)),
        ("EventB_core_y1p5_cr3", (1125, 1140)),
        ("EventB_core_y1p5_cr8", (1125, 1140)),
        ("EventC_raw_cr3_fullmp", (1192, 1204)),
        ("EventC_raw_cr8_unclipped", (1192, 1204)),
    ]:
        res["summaries"][k] = summarize_crossover(res["series"][k], lo, hi)
        s = res["summaries"][k]
        print(f"  {k:<26} XN>XS:{str(s['t_XN_gt_XS_range']):<16} XS>XN:{str(s['t_XS_gt_XN_range']):<16} "
              f"PhiNmax={s['phi_N_max_MWb']:.3f} clN={s['clN_mean']} 4dXN={s['XN_4dom_mean']} dz4XN={s['XN_dz4_RE_mean']} "
              f"XN-O={s['V_XN_m_O_mean_kV']} XS-O={s['V_XS_m_O_mean_kV']} dPhiN={s['dPhiN_dt_kV']} dPhiS={s['dPhiS_dt_kV']}", flush=True)

    # Also early-phase Faraday closure on Event A core (1058-1064) and Event B core (1114-1129)
    res["summaries"]["EventA_core_early_1058_1064"] = summarize_crossover(evA_core["5.0"], 1058, 1064)
    res["summaries"]["EventA_core_late_1065_1074"] = summarize_crossover(evA_core["5.0"], 1065, 1074)
    res["summaries"]["EventB_core_early_1114_1129_cr8"] = summarize_crossover(evB_core["8.0"], 1114, 1129)

    print("\n=== 4. Early + Growth Exact 3D Stokes Audit ===", flush=True)
    stokes_specs = [
        ("EventA_iso_cr5", [1054, 1056, 1058, 1060, 1061, 1062, 1064, 1066, 1070, 1072, 1076], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr3", [1114, 1118, 1120, 1124, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 3.0),
        ("EventB_cr8", [1114, 1118, 1120, 1124, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventC_cr3", [1188, 1192, 1194, 1198, 1200, 1204], (-2.5, 4.0), zC, 1.6, None, 3.0),
    ]
    for lbl, idxs, yr, zf, zh, zomin, cr in stokes_specs:
        rows = []
        for idx in idxs:
            fp = args.snaps / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            zc, _, _ = zf(t, zh)
            st = stokes_3d_one(g, yr, zc, zh, zomin, cr)
            st["t"] = round(t, 2)
            rows.append(st)
            print(f"  [{lbl} t={idx}] PhiS 3D={st['PhiS_3D_MWb']:.4f} PhiN 3D={st['PhiN_3D_MWb']:.4f} | "
                  f"S: 2D={st['South']['V_2D_kV']:+5.1f} -> 3D={st['South']['V_3D_total_kV']:+5.1f} | "
                  f"N: 2D={st['North']['V_2D_kV']:+5.1f} (cap={st['North']['dV_cap_kV']:+5.1f}) -> 3D={st['North']['V_3D_total_kV']:+5.1f}", flush=True)
        res["stokes_3d_early_and_growth"][lbl] = rows

    print("\n=== 5. Open-South Sheath Connectivity & Unclipped QSL Diagnostics ===", flush=True)
    sq_specs = [
        ("EventA_cr5", [1054, 1058, 1060, 1062, 1066, 1072, 1076], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr8", [1114, 1120, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventC_cr3", [1190, 1194, 1198, 1200, 1204], (-2.5, 4.0), zC, 1.6, None, 3.0),
    ]
    for lbl, idxs, yr, zf, zh, zomin, cr in sq_specs:
        rows = []
        for idx in idxs:
            fp = args.snaps / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            zc, _, _ = zf(t, zh)
            sq = sheath_connectivity_and_qsl_one(g, yr, zc, zh, zomin, cr)
            sq["t"] = round(t, 2)
            rows.append(sq)
            print(f"  [{lbl} t={idx}] sheath_cn={sq['sheath_cn_pct']} | XN_qsl={sq['qsl']['XN']} | XS_qsl={sq['qsl']['XS']}", flush=True)
        res["sheath_and_qsl"][lbl] = rows

    print("\n=== 6. Direct 3D RK4 Field-Line Draping Audit Across X_S, O, and X_N (y ~ 0) ===", flush=True)
    from analyze_flux_and_separators import trace_connectivity_rk4
    drape_specs = [
        ("EventA_cr5", [1054, 1060, 1062, 1068, 1076], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr8", [1114, 1120, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
    ]
    res["rk4_xline_draping"] = {}
    for lbl, idxs, yr, zf, zh, zomin, cr in drape_specs:
        drows = []
        for idx in idxs:
            fp = args.snaps / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g3 = topo3d.build_ref3_grid(d)
            g2 = topo3d.build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))
            h = g3["meta"]["h"]
            zc, z_lo, z_hi = zf(t, zh)
            zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
            mp = mp_profile_extended(g3, yr, (-6.5, 6.5))
            rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            iy0 = int(np.argmin(np.abs(mp["ys"])))
            y0 = float(mp["ys"][iy0])
            arr = rf["_arrays"]
            entry = {"t": round(t, 2), "y_RE": round(y0, 2)}
            for nm, xa, za in [("XS", arr["x_xss"], arr["z_xss"]), ("O", arr["x_os"], arr["z_os"]), ("XN", arr["x_xns"], arr["z_xns"])]:
                xp, zp = float(xa[iy0]), float(za[iy0])
                codes = []
                zmax_openS = []
                if np.isfinite(xp) and np.isfinite(zp):
                    for dxf in (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
                        p0 = np.array([(xp + dxf * (h / RE)) * RE, y0 * RE, zp * RE])
                        cc = trace_connectivity_rk4(g2, p0, max_steps=2500, ds_fac=0.2, r_earth=4.8 * RE)
                        codes.append("T" if cc == -1 else str(cc))
                        if nm == "XS" and cc == 2:
                            pf = topo3d.trace_curve(g2, p0, sgn=+1.0, ds_fac=0.2, max_steps=1000, stop_r_earth=4.8 * RE)
                            pb = topo3d.trace_curve(g2, p0, sgn=-1.0, ds_fac=0.2, max_steps=1000, stop_r_earth=4.8 * RE)
                            zmax_openS.append(round(max(float(np.max(pf[:, 2])), float(np.max(pb[:, 2]))) / RE, 2))
                entry[nm] = {"x_RE": round(xp, 2), "z_RE": round(zp, 2), "rk4_x_cut": "".join(codes),
                             **({"openS_zmax_RE": zmax_openS} if nm == "XS" else {})}
            drows.append(entry)
            print(f"  [{lbl} t={idx}] XS={entry['XS']['rk4_x_cut']} (zmax={entry['XS'].get('openS_zmax_RE')}) | XN={entry['XN']['rk4_x_cut']}", flush=True)
        res["rk4_xline_draping"][lbl] = drows

    print("\n=== 7. Direct 3D RK4 Intervening-Sheath (psi_S < psi < psi_N) Census ===", flush=True)
    res["rk4_sheath_census"] = {}
    for lbl, idxs, yr, zf, zh, zomin, cr in drape_specs:
        srows = []
        for idx in idxs:
            fp = args.snaps / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g3 = topo3d.build_ref3_grid(d)
            g2 = topo3d.build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))
            h = g3["meta"]["h"]
            zc, z_lo, z_hi = zf(t, zh)
            zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
            mp = mp_profile_extended(g3, yr, (-6.5, 6.5))
            rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            arr = rf["_arrays"]
            ys, zs, bx, xmp = mp["ys"], mp["zs"], mp["bx"], mp["xmp"]
            dz_m = np.diff(zs) * RE
            cnt = {0: 0, 1: 0, 2: 0, 3: 0, -1: 0}
            for r in np.flatnonzero(arr["dpsis"] > 0)[::2]:
                bf = np.where(np.isfinite(bx[r]), bx[r], 0.0)
                psi = np.zeros(len(zs))
                psi[1:] = np.cumsum(0.5 * (bf[:-1] + bf[1:]) * 1e-9 * dz_m)
                cn_i = int(np.argmin(np.abs(zs - arr["z_xns"][r])))
                cs_i = int(np.argmin(np.abs(zs - arr["z_xss"][r])))
                co_i = int(np.argmin(np.abs(zs - arr["z_os"][r])))
                psi_lim = min(psi[cn_i], psi[cs_i])
                for c in range(co_i + 1, cn_i):
                    if psi[c] > psi_lim and np.isfinite(xmp[r, c]):
                        p0 = np.array([xmp[r, c] * RE, ys[r] * RE, zs[c] * RE])
                        cc = trace_connectivity_rk4(g2, p0, max_steps=2000, ds_fac=0.2, r_earth=4.8 * RE)
                        cnt[cc] += 1
            tot = max(1, sum(cnt.values()))
            srow = {
                "t": round(t, 2), "n_pts": int(sum(cnt.values())),
                "closed_pct": round(100.0 * cnt[0] / tot, 1),
                "openN_pct": round(100.0 * cnt[1] / tot, 1),
                "openS_pct": round(100.0 * cnt[2] / tot, 1),
                "IMF_pct": round(100.0 * cnt[3] / tot, 1),
                "trapped_pct": round(100.0 * cnt[-1] / tot, 1),
            }
            srows.append(srow)
            print(f"  [{lbl} t={idx}] n={srow['n_pts']:3d} openS={srow['openS_pct']:4.1f}% openN={srow['openN_pct']:4.1f}% cl={srow['closed_pct']:4.1f}% IMF={srow['IMF_pct']:4.1f}% trap={srow['trapped_pct']:4.1f}%", flush=True)
        res["rk4_sheath_census"][lbl] = srows

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2))
    print(f"\nWrote {args.out}")
    make_two_xline_topology_figure(args.snaps, args.fig)


if __name__ == "__main__":
    main()
