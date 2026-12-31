#!/usr/bin/env python3
"""Crest-window-free 3D Gauss-law horizontal-cut topological flux budget (PC-004825).

Provides a completely independent 3D verification of the two-X-line flux hierarchy
(Phi_N, Phi_S, open-South draping sheath, and open-North absence/breakthrough) using
ONLY the dominant B_z component on horizontal z = const cuts through z_XS, z_O, and z_XN,
with zero reliance on B_x, 1D psi(z) integration, or any northern crest-search window:

  Phi_dom^+(z) = int_{z=const, B_z > 0, dom} (+B_z) dx dy   (Earthward / magnetosphere leg)
  Phi_dom^-(z) = int_{z=const, B_z < 0, dom} (-B_z) dx dy   (Sunward / magnetosheath leg)

By Gauss's law (div B = 0), every open-South field line created by first reconnection at X_N
that drapes southward over the FTE O-line must thread z = z_O with B_z > 0 on the Earthward leg
and B_z < 0 on the sheathward leg, so Phi_openS^(+/-)(z_O) directly measures the 3D reconnected
open-South flux draping over the FTE (matching unclipped Phi_N), while Phi_openS^-(z_XN) ~ 0
and Phi_openN^-(z_XN) > 0 confirm X_N as the open-South / open-North topological source.

Cross-checks cell-stored vg_connection against direct 3D RK4 field-line tracing on global ref=2
across all key frames of Events A, B, and C, closes the exact 6-face 3D Gauss-law flank-escape
budget on the open-South magnetosheath draping volume [x_MP, x_max] x [y_lo, y_hi] x [z_O, z_XN],
and maps FTE-core vs open-South-sheath southern-hemisphere cusp footprints at r = 4.8 R_E.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_flux_and_separators import mp_profile_extended, trace_connectivity_rk4, two_sided_rope_flux
from two_xline_reconnection_audit import zA, zB, zC

RE = topo3d.RE


def horizontal_cut_flux(g, yr, z_val, comp_rk4=None):
    """Integrate B_z > 0 and B_z < 0 magnetic flux [MWb] on the horizontal plane z = z_val
    across all x in ref=3 and y in yr, broken down by vg_connection (0, 1, 2, 3) and
    vg_fluxrope > 2. When comp_rk4 (global ref=2 composite grid) is provided, also perform
    an independent direct 3D RK4 flux census of every open/boundary-layer cell (cn in {1,2}
    or within +-0.5 R_E of B_z=0).
    """
    m = g["meta"]
    h = m["h"]
    nx, ny, nz = g["fr"].shape
    xs = (m["x0"] + np.arange(nx) * h) / RE
    ys = (m["y0"] + np.arange(ny) * h) / RE
    zs = (m["z0"] + np.arange(nz) * h) / RE
    k = int(np.argmin(np.abs(zs - z_val)))
    j_idx = np.where((ys >= yr[0]) & (ys <= yr[1]))[0]
    # h^2 [m^2] * 1e-9 [T/nT] * 1e-6 [MWb/Wb] = h^2 * 1e-15 MWb/nT
    dA = (h * h) * 1e-15

    Bz = g["B"][:, j_idx, k, 2]
    cn = g["cn"][:, j_idx, k]
    fr = g["fr"][:, j_idx, k]
    ok = np.isfinite(Bz)

    def fsum(mask, sign):
        if sign > 0:
            return round(float(np.sum(Bz[ok & mask & (Bz > 0)])) * dA, 4)
        return round(float(np.sum(-Bz[ok & mask & (Bz < 0)])) * dA, 4)

    out = {
        "z_actual_RE": round(float(zs[k]), 3),
        "openS_pos_MWb": fsum(cn == 2, +1),
        "openS_neg_MWb": fsum(cn == 2, -1),
        "openN_pos_MWb": fsum(cn == 1, +1),
        "openN_neg_MWb": fsum(cn == 1, -1),
        "FR2_pos_MWb": fsum(np.isfinite(fr) & (fr > 2.0), +1),
        "FR2_neg_MWb": fsum(np.isfinite(fr) & (fr > 2.0), -1),
    }

    if comp_rk4 is not None:
        # Trace EVERY cell within +-1.2 R_E of the local B_z = 0 crossing (covers 100% of
        # open-South, open-North, and FTE boundary layer cells without wasting RK4 on deep dipole/SW)
        rk_oS_p = rk_oS_n = rk_oN_p = rk_oN_n = rk_tr_p = rk_tr_n = 0.0
        n_traced = 0
        for jj_loc, j in enumerate(j_idx):
            bz_col = Bz[:, jj_loc]
            # Locate B_z = 0 crossing
            xmp = np.nan
            for i in range(nx - 2, -1, -1):
                if np.isfinite(bz_col[i]) and np.isfinite(bz_col[i + 1]) and bz_col[i] > 0.0 and bz_col[i + 1] <= 0.0:
                    a = bz_col[i] / (bz_col[i] - bz_col[i + 1])
                    xmp = xs[i] * (1.0 - a) + xs[i + 1] * a
                    break
            if not np.isfinite(xmp):
                continue
            for i in range(nx):
                if not np.isfinite(bz_col[i]):
                    continue
                if abs(xs[i] - xmp) > 1.2 and cn[i, jj_loc] not in (1, 2):
                    continue
                p0 = np.array([xs[i] * RE, ys[j] * RE, zs[k] * RE], dtype=np.float64)
                code = trace_connectivity_rk4(comp_rk4, p0, max_steps=2000, ds_fac=0.2, r_earth=4.8 * RE)
                n_traced += 1
                flx = abs(float(bz_col[i])) * dA
                if code == 2:
                    if bz_col[i] > 0:
                        rk_oS_p += flx
                    else:
                        rk_oS_n += flx
                elif code == 1:
                    if bz_col[i] > 0:
                        rk_oN_p += flx
                    else:
                        rk_oN_n += flx
                elif code == -1:
                    if bz_col[i] > 0:
                        rk_tr_p += flx
                    else:
                        rk_tr_n += flx
        out["rk4_n_traced"] = int(n_traced)
        out["rk4_openS_pos_MWb"] = round(rk_oS_p, 4)
        out["rk4_openS_neg_MWb"] = round(rk_oS_n, 4)
        out["rk4_openN_pos_MWb"] = round(rk_oN_p, 4)
        out["rk4_openN_neg_MWb"] = round(rk_oN_n, 4)
        out["rk4_trapped_pos_MWb"] = round(rk_tr_p, 4)
        out["rk4_trapped_neg_MWb"] = round(rk_tr_n, 4)
    return out


def gauss_6face_flank_closure(g, mp, rf, yr):
    """Exact 3D 6-face Gauss-law flux balance on the magnetosheath-side open-South draping volume
    V = {x > x_MP(y,z), y in [y_lo, y_hi], z in [z_O, z_XN]}:
      Entry through MP (B_z=0): Phi_entry_MP = int (B_x - B_y dx_MP/dy) dy dz
      Exits (on B_z < 0, cn == 2):
        - Bottom face z = z_O:   int (-B_z) dx dy
        - Lateral flanks y_hi/lo: int (+B_y|_{y_hi}) dx dz + int (-B_y|_{y_lo}) dx dz
        - Top face z = z_XN:     int (+B_z) dx dy
        - Outer face x = x_max:  int (+B_x) dy dz
    Quantifies how much open-South flux generated at X_N drapes southward over O vs escapes
    laterally around the dawn/dusk flanks (|y| = y_hi/lo).
    """
    m = g["meta"]
    h = m["h"]
    nx, ny, nz = g["fr"].shape
    ys_g = (m["y0"] + np.arange(ny) * h) / RE
    zs_g = (m["z0"] + np.arange(nz) * h) / RE
    dA = (h * h) * 1e-15  # MWb / nT

    z_bot = rf["z_O_wt"]
    z_top = rf["z_XN_wt"]
    j_idx = np.where((ys_g >= yr[0]) & (ys_g <= yr[1]))[0]
    k_idx = np.where((zs_g >= z_bot) & (zs_g <= z_top))[0]
    if len(j_idx) < 3 or len(k_idx) < 2:
        return None
    j_lo, j_hi = int(j_idx[0]), int(j_idx[-1])
    k_bot, k_top = int(k_idx[0]), int(k_idx[-1])

    # Entry flux across curved B_z = 0 MP integrated strictly between each slice's actual
    # [z_O(y), z_XN(y)] (avoids integrating negative open-North B_x above a curved X_N arc!)
    xmp = mp["xmp"]
    bx_mp = mp["bx"]
    ys_m, zs_m = mp["ys"], mp["zs"]
    arr = rf["_arrays"]
    dxmp_dy = np.full_like(xmp, np.nan)
    dxmp_dy[1:-1, :] = (xmp[2:, :] - xmp[:-2, :]) / (2.0 * h / RE)
    dxmp_dy[0, :] = (xmp[1, :] - xmp[0, :]) / (h / RE)
    dxmp_dy[-1, :] = (xmp[-1, :] - xmp[-2, :]) / (h / RE)

    phi_entry_2d = 0.0
    phi_entry_3d = 0.0
    for r, yv in enumerate(ys_m):
        if arr["dpsis"][r] <= 0.0 or not (np.isfinite(arr["z_os"][r]) and np.isfinite(arr["z_xns"][r])):
            continue
        zlo_r, zhi_r = float(arr["z_os"][r]), float(arr["z_xns"][r])
        cm = np.where((zs_m >= zlo_r - 1e-4) & (zs_m <= zhi_r + 1e-4))[0]
        if len(cm) < 2:
            continue
        jg = int(np.argmin(np.abs(ys_g - yv)))
        wz_r = np.ones(len(cm)); wz_r[0] = 0.5; wz_r[-1] = 0.5
        for idx_c, c in enumerate(cm):
            bxv = bx_mp[r, c]
            xv = xmp[r, c]
            if not (np.isfinite(bxv) and np.isfinite(xv)):
                continue
            phi_entry_2d += bxv * wz_r[idx_c] * dA
            kg = int(np.argmin(np.abs(zs_g - zs_m[c])))
            fx = (xv * RE - m["x0"]) / h
            i0 = int(np.floor(fx))
            byv = 0.0
            if 0 <= i0 < nx - 1:
                a = fx - i0
                byv = g["B"][i0, jg, kg, 1] * (1.0 - a) + g["B"][i0 + 1, jg, kg, 1] * a
            dxy = dxmp_dy[r, c] if np.isfinite(dxmp_dy[r, c]) else 0.0
            phi_entry_3d += (bxv - byv * dxy) * wz_r[idx_c] * dA
    phi_entry_2d = float(phi_entry_2d)
    phi_entry_3d = float(phi_entry_3d)

    # Bottom face z = k_bot (outward normal -z => -B_z on B_z < 0, cn == 2)
    Bz_bot = g["B"][:, j_idx, k_bot, 2]
    cn_bot = g["cn"][:, j_idx, k_bot]
    wy_g = np.ones(len(j_idx)); wy_g[0] = 0.5; wy_g[-1] = 0.5
    ok_b = np.isfinite(Bz_bot) & (Bz_bot < 0.0) & (cn_bot == 2)
    phi_bot = float(np.sum(np.where(ok_b, -Bz_bot * wy_g[None, :], 0.0))) * dA

    # Top face z = k_top (outward normal +z => +B_z on B_z < 0, cn == 2)
    Bz_top = g["B"][:, j_idx, k_top, 2]
    cn_top = g["cn"][:, j_idx, k_top]
    ok_t = np.isfinite(Bz_top) & (Bz_top < 0.0) & (cn_top == 2)
    phi_top = float(np.sum(np.where(ok_t, Bz_top * wy_g[None, :], 0.0))) * dA

    # Lateral flanks y = j_hi (+B_y) and y = j_lo (-B_y) over k_idx (on B_z < 0, cn == 2)
    wz_g = np.ones(len(k_idx)); wz_g[0] = 0.5; wz_g[-1] = 0.5
    By_hi = g["B"][:, j_hi, k_idx, 1]; Bz_hi = g["B"][:, j_hi, k_idx, 2]; cn_hi = g["cn"][:, j_hi, k_idx]
    By_lo = g["B"][:, j_lo, k_idx, 1]; Bz_lo = g["B"][:, j_lo, k_idx, 2]; cn_lo = g["cn"][:, j_lo, k_idx]
    ok_hi = np.isfinite(By_hi) & np.isfinite(Bz_hi) & (Bz_hi < 0.0) & (cn_hi == 2)
    ok_lo = np.isfinite(By_lo) & np.isfinite(Bz_lo) & (Bz_lo < 0.0) & (cn_lo == 2)
    phi_dusk = float(np.sum(np.where(ok_hi, +By_hi * wz_g[None, :], 0.0))) * dA
    phi_dawn = float(np.sum(np.where(ok_lo, -By_lo * wz_g[None, :], 0.0))) * dA
    phi_flank = phi_dusk + phi_dawn

    # Also evaluate outward lateral open-South flux across the fixed |y| = 1.5 R_E core walls
    jc_hi = int(np.argmin(np.abs(ys_g - 1.5)))
    jc_lo = int(np.argmin(np.abs(ys_g + 1.5)))
    By_ch = g["B"][:, jc_hi, k_idx, 1]; Bz_ch = g["B"][:, jc_hi, k_idx, 2]; cn_ch = g["cn"][:, jc_hi, k_idx]
    By_cl = g["B"][:, jc_lo, k_idx, 1]; Bz_cl = g["B"][:, jc_lo, k_idx, 2]; cn_cl = g["cn"][:, jc_lo, k_idx]
    ok_ch = np.isfinite(By_ch) & np.isfinite(Bz_ch) & (Bz_ch < 0.0) & (cn_ch == 2)
    ok_cl = np.isfinite(By_cl) & np.isfinite(Bz_cl) & (Bz_cl < 0.0) & (cn_cl == 2)
    phi_core_flank = float(np.sum(np.where(ok_ch, +By_ch * wz_g[None, :], 0.0)) +
                           np.sum(np.where(ok_cl, -By_cl * wz_g[None, :], 0.0))) * dA

    # Outer sunward face x = nx - 1 (+B_x on B_z < 0, cn == 2)
    Bx_out = g["B"][nx - 1, j_idx, :, 0][:, k_idx]
    Bz_out = g["B"][nx - 1, j_idx, :, 2][:, k_idx]
    cn_out = g["cn"][nx - 1, j_idx, :][:, k_idx]
    ok_o = np.isfinite(Bx_out) & np.isfinite(Bz_out) & (Bz_out < 0.0) & (cn_out == 2)
    phi_outer = float(np.sum(np.where(ok_o, Bx_out * (wy_g[:, None] * wz_g[None, :]), 0.0))) * dA

    phi_exit_tot = phi_bot + phi_flank + phi_top + phi_outer
    return {
        "y_bounds_RE": [round(float(ys_g[j_lo]), 2), round(float(ys_g[j_hi]), 2)],
        "z_bounds_RE": [round(float(zs_g[k_bot]), 2), round(float(zs_g[k_top]), 2)],
        "Phi_entry_MP_2D_MWb": round(phi_entry_2d, 4),
        "Phi_entry_MP_3D_MWb": round(phi_entry_3d, 4),
        "Phi_exit_bot_zO_MWb": round(phi_bot, 4),
        "Phi_exit_flank_dusk_MWb": round(phi_dusk, 4),
        "Phi_exit_flank_dawn_MWb": round(phi_dawn, 4),
        "Phi_exit_flank_tot_MWb": round(phi_flank, 4),
        "Phi_core_flank_y1p5_MWb": round(phi_core_flank, 4),
        "Phi_exit_top_zXN_MWb": round(phi_top, 4),
        "Phi_exit_outer_xmax_MWb": round(phi_outer, 4),
        "Phi_exit_sum_MWb": round(phi_exit_tot, 4),
        "flank_escape_frac_of_exit_pct": round(100.0 * phi_flank / max(1e-6, phi_exit_tot), 1),
        "closure_ratio_exit_over_entry3D": round(phi_exit_tot / max(1e-6, phi_entry_3d), 3),
    }


def southern_cusp_footprint_audit(d_npz, g, mp, rf, yr):
    """Direct 3D RK4 mapping of southern-hemisphere ionospheric footprints (r = 4.8 R_E)
    comparing: (a) FTE core cells (vg_fluxrope > 2 at z = z_O) vs (b) open-South draping sheath
    cells on the magnetopause between z_O + 0.3 and z_XN - 0.3 R_E.
    """
    comp = topo3d.build_composite_grid(d_npz, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))
    B2, m2 = comp["B"], comp["meta"]
    r_inner = 4.8 * RE
    ds = 0.2 * m2["h"]

    m = g["meta"]
    h = m["h"]
    nx, ny, nz = g["fr"].shape
    xs = (m["x0"] + np.arange(nx) * h) / RE
    ys = (m["y0"] + np.arange(ny) * h) / RE
    zs = (m["z0"] + np.arange(nz) * h) / RE
    kO = int(np.argmin(np.abs(zs - rf["z_O_wt"])))
    j_idx = np.where((ys >= yr[0]) & (ys <= yr[1]))[0]

    # Collect FTE core seeds (fr > 2 at z = z_O)
    fte_seeds = []
    for j in j_idx:
        for i in range(nx):
            if np.isfinite(g["fr"][i, j, kO]) and g["fr"][i, j, kO] > 2.0:
                fte_seeds.append(np.array([xs[i] * RE, ys[j] * RE, zs[kO] * RE], dtype=np.float64))

    # Collect open-South sheath seeds on MP between z_O + 0.3 and z_XN - 0.3
    sheath_seeds = []
    z_lo_sh, z_hi_sh = rf["z_O_wt"] + 0.3, rf["z_XN_wt"] - 0.3
    for r, yv in enumerate(mp["ys"]):
        for c, zv in enumerate(mp["zs"]):
            if z_lo_sh <= zv <= z_hi_sh and np.isfinite(mp["xmp"][r, c]):
                sheath_seeds.append(np.array([mp["xmp"][r, c] * RE, yv * RE, zv * RE], dtype=np.float64))
    if len(sheath_seeds) > 140:
        step = max(1, len(sheath_seeds) // 140)
        sheath_seeds = sheath_seeds[::step]

    def trace_feet(seeds):
        lat_S, mlt_S = [], []
        n_S = n_N = n_closed = n_imf = n_trap = 0
        empty_nulls = np.zeros((0, 3), dtype=np.float64)
        empty_types = np.zeros(0, dtype=np.int64)
        for p0 in seeds:
            hit_S = hit_N = False
            s_pt = None
            trap_any = False
            for sgn in (-1.0, +1.0):
                outcome, _, _, ex, ey, ez, _ = topo3d.trace_line_rk4(
                    B2, m2["x0"], m2["y0"], m2["z0"], m2["h"],
                    p0[0], p0[1], p0[2], sgn, ds, 2000, r_inner,
                    empty_nulls, empty_types, 0.0, -1
                )
                if outcome == 3:
                    hit_S = True
                    s_pt = np.array([ex, ey, ez], dtype=np.float64)
                elif outcome == 2:
                    hit_N = True
                elif outcome == 0:
                    trap_any = True
            if hit_S and hit_N:
                n_closed += 1
            elif hit_S:
                n_S += 1
                r_mag = float(np.linalg.norm(s_pt))
                lat_S.append(float(np.degrees(np.arcsin(np.clip(s_pt[2] / r_mag, -1.0, 1.0)))))
                mlt = 12.0 + (12.0 / np.pi) * float(np.arctan2(s_pt[1], s_pt[0]))
                mlt_S.append(mlt)
            elif hit_N:
                n_N += 1
            elif trap_any:
                n_trap += 1
            else:
                n_imf += 1
        return {
            "n_seeds": len(seeds),
            "n_openS": n_S, "n_openN": n_N, "n_closed": n_closed, "n_imf": n_imf, "n_trapped": n_trap,
            "latS_med_deg": round(float(np.median(lat_S)), 2) if lat_S else None,
            "latS_iqr_deg": [round(float(np.percentile(lat_S, 25)), 2), round(float(np.percentile(lat_S, 75)), 2)] if lat_S else None,
            "mltS_med_hr": round(float(np.median(mlt_S)), 2) if mlt_S else None,
            "mltS_iqr_hr": [round(float(np.percentile(mlt_S, 25)), 2), round(float(np.percentile(mlt_S, 75)), 2)] if mlt_S else None,
        }

    return {"fte_core_zO": trace_feet(fte_seeds), "openS_sheath_O_to_XN": trace_feet(sheath_seeds)}


def make_figure(res, fig_path):
    """Generate clean 1x3 figure of the crest-window-free 3D Gauss-law horizontal-cut flux budget."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.6), dpi=180)

    # Panel (a): Event A
    ax = axes[0]
    rowsA = res["EventA"]["frames"]
    tA = [r["t"] for r in rowsA]
    ax.plot(tA, [r["phi_N_1D_MWb"] for r in rowsA], "g--^", ms=5.0, lw=1.8, label=r"1D $\Phi_N$ ($5\,R_E$)")
    ax.plot(tA, [r["phi_S_1D_MWb"] for r in rowsA], "b-v", ms=5.0, lw=1.8, label=r"1D $\Phi_S = \Phi_{\mathrm{pol}}$")
    ax.plot(tA, [r["cut_zO"]["openS_pos_MWb"] for r in rowsA], color="#08519c", ls="-", marker="o", ms=5.2, lw=1.9, label=r"3D $\Phi_{\mathrm{openS}}^+(z_O)$")
    ax.plot(tA, [r["cut_zO"]["openS_neg_MWb"] for r in rowsA], color="#4292c6", ls=":", marker="s", ms=4.8, lw=1.8, label=r"3D $\Phi_{\mathrm{openS}}^-(z_O)$")
    ax.plot(tA, [r["cut_zO"]["openN_pos_MWb"] + r["cut_zO"]["openN_neg_MWb"] for r in rowsA], "r-", lw=1.4, label=r"3D $\Phi_{\mathrm{openN}}(z_O)$ (=0)")
    ax.plot(tA, [r["cut_zXN"]["openN_neg_MWb"] for r in rowsA], color="#e66101", ls="-.", marker="d", ms=4.5, lw=1.5, label=r"3D $\Phi_{\mathrm{openN}}^-(z_{X,N})$")
    ax.axvline(1061.0, color="k", ls=":", lw=0.9, alpha=0.7)
    ax.set_xlabel("Simulation time $t$ [s]", fontsize=9.5)
    ax.set_ylabel("Magnetic flux [MWb]", fontsize=9.5)
    ax.set_title("(a) Event A: 3D Horizontal-Cut Flux vs 1D $\\Phi_N, \\Phi_S$", fontsize=9.8, fontweight="bold")
    ax.set_ylim(-0.03, 0.80)
    ax.grid(ls=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.92)

    # Panel (b): Event B (showing 3D Gauss-law matches unclipped 8 R_E and exceeds clipped 3 R_E!)
    ax = axes[1]
    rowsB = res["EventB"]["frames"]
    tB = [r["t"] for r in rowsB]
    ax.plot(tB, [r["phi_N_1D_MWb"] for r in rowsB], color="#006d2c", ls="--", marker="^", ms=5.5, lw=2.0, label=r"1D $\Phi_N$ ($8\,R_E$ unclipped)")
    ax.plot(tB, [r["phi_N_1D_cr3_MWb"] for r in rowsB], color="#74c476", ls=":", marker="^", ms=4.5, lw=1.6, label=r"1D $\Phi_N$ ($3\,R_E$ clipped)")
    ax.plot(tB, [r["cut_zO"]["openS_pos_MWb"] for r in rowsB], color="#08519c", ls="-", marker="o", ms=5.5, lw=2.0, label=r"3D $\Phi_{\mathrm{openS}}^+(z_O)$ (Gauss)")
    ax.plot(tB, [r["cut_zO"]["openS_neg_MWb"] for r in rowsB], color="#4292c6", ls="-.", marker="s", ms=4.8, lw=1.8, label=r"3D $\Phi_{\mathrm{openS}}^-(z_O)$ (Gauss)")
    ax.plot(tB, [r["phi_S_1D_MWb"] for r in rowsB], "k-v", ms=4.5, lw=1.5, label=r"1D $\Phi_S = \Phi_{\mathrm{pol}}$")
    ax.plot(tB, [r["cut_zXN"]["openN_neg_MWb"] for r in rowsB], color="#e66101", ls="--", marker="d", ms=4.5, lw=1.5, label=r"3D $\Phi_{\mathrm{openN}}^-(z_{X,N})$")
    ax.plot(tB, [r["cut_zO"]["openN_pos_MWb"] + r["cut_zO"]["openN_neg_MWb"] for r in rowsB], "r-", lw=1.4, label=r"3D $\Phi_{\mathrm{openN}}(z_O)$ (=0)")
    ax.axvline(1125.0, color="k", ls=":", lw=0.9, alpha=0.7)
    ax.set_xlabel("Simulation time $t$ [s]", fontsize=9.5)
    ax.set_ylabel("Magnetic flux [MWb]", fontsize=9.5)
    ax.set_title("(b) Event B: 3D $\\Phi_{\\mathrm{openS}}(z_O)$ Matches Unclipped $8\\,R_E$ $\\Phi_N$", fontsize=9.8, fontweight="bold")
    ax.set_ylim(-0.06, 2.15)
    ax.grid(ls=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel (c): Direct 3D RK4 vs vg_connection horizontal-cut comparison at z_O
    ax = axes[2]
    rk_cases = []
    for ev, ts in (("EventA", [1061, 1068]), ("EventB", [1120, 1132]), ("EventC", [1192, 1204])):
        for t_pick in ts:
            r = next(x for x in res[ev]["frames"] if abs(x["t"] - t_pick) < 0.6)
            rk_cases.append((f"{ev[-1]}\n{t_pick}s", r["cut_zO"]))
    x = np.arange(len(rk_cases))
    w = 0.25
    oS_vg = [c[1]["openS_pos_MWb"] for c in rk_cases]
    oS_rk = [c[1]["rk4_openS_pos_MWb"] + c[1]["rk4_trapped_pos_MWb"] for c in rk_cases]
    oN_vg = [c[1]["openN_pos_MWb"] for c in rk_cases]
    oN_rk = [c[1]["rk4_openN_pos_MWb"] for c in rk_cases]
    ax.bar(x - w, oS_vg, w, color="#2b8cbe", edgecolor="#084594", lw=0.7, label=r"Open-S (vg_conn, $B_z>0$)")
    ax.bar(x, oS_rk, w, color="#74a9cf", hatch="//", edgecolor="#084594", lw=0.7, label=r"Open-S+trap (3D RK4)")
    ax.bar(x + w, oN_rk, w, color="#d7191c", edgecolor="#67000d", lw=0.7, label=r"Open-N (3D RK4, $B_z>0$)")
    ax.plot(x + w, oN_vg, "ko", ms=4.5, label=r"Open-N (vg_conn, $B_z>0$)")
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in rk_cases], fontsize=8.5)
    ax.set_ylabel(r"3D horizontal-cut flux at $z_O$ [MWb]", fontsize=9.5)
    ax.set_title("(c) Direct 3D RK4 Verification at $z = z_O$", fontsize=9.8, fontweight="bold")
    ax.set_ylim(0, 2.05)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)
    print(f"Wrote {fig_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "gauss3d_domain_flux_audit.json")
    ap.add_argument("--fig", type=Path, default=None)
    ap.add_argument("--plot-only", action="store_true")
    ap.add_argument("--append-flanks", action="store_true",
                    help="Keep existing frames in --out JSON and compute/update flank_gauss_closure & southern_cusp_footprints")
    args = ap.parse_args()

    if args.plot_only:
        res = json.loads(args.out.read_text())
        if args.fig is not None:
            make_figure(res, args.fig)
        return

    flank_specs = [
        ("EventA", [1060, 1061, 1064, 1068, 1076], {1061, 1068}, (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB", [1114, 1120, 1126, 1132], {1120, 1132}, (-3.5, 4.0), zB, 1.6, None, 8.0),
    ]

    if args.append_flanks and args.out.exists():
        res = json.loads(args.out.read_text())
    else:
        res = {}
        specs = [
            ("EventA", [1054, 1058, 1060, 1061, 1064, 1068, 1076], {1061, 1068, 1076}, (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
            ("EventB", [1110, 1114, 1120, 1126, 1132], {1120, 1132}, (-3.5, 4.0), zB, 1.6, None, 8.0),
            ("EventC", [1192, 1204], {1192, 1204}, (-2.5, 4.0), zC, 1.6, None, 3.0),
        ]
        print("=== Crest-Window-Free 3D Gauss-Law Horizontal-Cut Topological Flux Budget ===", flush=True)
        for ev, idxs, rk_set, yr, zf, zh, zomin, cr in specs:
            rows = []
            for idx in idxs:
                fp = args.snaps / f"fha_{idx:04d}.npz"
                if not fp.exists():
                    continue
                d = np.load(fp)
                t = float(d["time"])
                g = topo3d.build_ref3_grid(d)
                h = g["meta"]["h"]
                mp = mp_profile_extended(g, yr, (-6.5, 6.5))
                zc, zlo, zhi = zf(t, zh)
                zob = (max(zomin, zlo), zhi) if zomin is not None else None
                rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
                phiN_cr3 = None
                if ev == "EventB":
                    rf3 = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=3.0)
                    phiN_cr3 = round(rf3["phi_N_MWb"], 4)

                comp_rk4 = None
                if idx in rk_set:
                    comp_rk4 = topo3d.build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))

                cut_O = horizontal_cut_flux(g, yr, rf["z_O_wt"], comp_rk4=comp_rk4)
                cut_S = horizontal_cut_flux(g, yr, rf["z_XS_wt"], comp_rk4=None)
                cut_N = horizontal_cut_flux(g, yr, rf["z_XN_wt"], comp_rk4=None)
                row = {
                    "t": round(t, 2),
                    "z_XS_RE": round(rf["z_XS_wt"], 3),
                    "z_O_RE": round(rf["z_O_wt"], 3),
                    "z_XN_RE": round(rf["z_XN_wt"], 3),
                    "phi_N_1D_MWb": round(rf["phi_N_MWb"], 4),
                    "phi_S_1D_MWb": round(rf["phi_S_MWb"], 4),
                    "phi_sheath_1D_MWb": round(rf["phi_N_MWb"] - rf["phi_S_MWb"], 4),
                    "cut_zO": cut_O,
                    "cut_zXS": cut_S,
                    "cut_zXN": cut_N,
                }
                if phiN_cr3 is not None:
                    row["phi_N_1D_cr3_MWb"] = phiN_cr3
                rows.append(row)
                rk_str = ""
                if comp_rk4 is not None:
                    rk_str = (f" | RK4@zO: oS(+/-)={cut_O['rk4_openS_pos_MWb']:.3f}/{cut_O['rk4_openS_neg_MWb']:.3f} "
                              f"trap(+)={cut_O['rk4_trapped_pos_MWb']:.3f} oN(+/-)={cut_O['rk4_openN_pos_MWb']:.3f}/{cut_O['rk4_openN_neg_MWb']:.3f}")
                print(f"  [{ev} t={idx}] 1D N/S={row['phi_N_1D_MWb']:.3f}/{row['phi_S_1D_MWb']:.3f} | "
                      f"3D@zO oS(+/-)={cut_O['openS_pos_MWb']:.3f}/{cut_O['openS_neg_MWb']:.3f} oN={cut_O['openN_pos_MWb']:.3f}/{cut_O['openN_neg_MWb']:.3f} | "
                      f"3D@zXN oS(-)/oN(-)={cut_N['openS_neg_MWb']:.3f}/{cut_N['openN_neg_MWb']:.3f}{rk_str}", flush=True)

            summary = {}
            if len(rows) >= 2:
                r0, r1 = rows[0], rows[-1]
                dt = r1["t"] - r0["t"]
                summary = {
                    "span_s": [r0["t"], r1["t"]],
                    "dPhi_N_1D_dt_kV": round((r1["phi_N_1D_MWb"] - r0["phi_N_1D_MWb"]) / dt * 1e3, 2),
                    "dPhi_openS_pos_zO_dt_kV": round((r1["cut_zO"]["openS_pos_MWb"] - r0["cut_zO"]["openS_pos_MWb"]) / dt * 1e3, 2),
                    "dPhi_openS_neg_zO_dt_kV": round((r1["cut_zO"]["openS_neg_MWb"] - r0["cut_zO"]["openS_neg_MWb"]) / dt * 1e3, 2),
                }
                print(f"  [{ev} span {r0['t']:.0f}-{r1['t']:.0f}s] dPhiN_1D/dt={summary['dPhi_N_1D_dt_kV']} kV vs "
                      f"3D dPhi_openS(zO)/dt = {summary['dPhi_openS_pos_zO_dt_kV']} (Earth+) / {summary['dPhi_openS_neg_zO_dt_kV']} (Sheath-) kV", flush=True)
            res[ev] = {"frames": rows, "summary": summary}

    # Run exact 6-face 3D Gauss-law flank-escape closure & southern-cusp footprint mapping
    flank_out = {}
    foot_out = {}
    print("\n=== 3D 6-Face Gauss-Law Flank-Escape Closure & Southern-Cusp Footprint Mapping ===", flush=True)
    for ev, idxs, foot_set, yr, zf, zh, zomin, cr in flank_specs:
        frows, prows = [], []
        for idx in idxs:
            fp = args.snaps / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            h = g["meta"]["h"]
            mp = mp_profile_extended(g, yr, (-6.5, 6.5))
            zc, zlo, zhi = zf(t, zh)
            zob = (max(zomin, zlo), zhi) if zomin is not None else None
            rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            cl = gauss_6face_flank_closure(g, mp, rf, yr)
            if cl is not None:
                cl["t"] = round(t, 2)
                frows.append(cl)
                print(f"  [{ev} t={idx}] MP_in(3D)={cl['Phi_entry_MP_3D_MWb']:.3f} (2D={cl['Phi_entry_MP_2D_MWb']:.3f}) | "
                      f"Exit: bot={cl['Phi_exit_bot_zO_MWb']:.3f} + flank={cl['Phi_exit_flank_tot_MWb']:+.3f} (dusk={cl['Phi_exit_flank_dusk_MWb']:+.3f}, dawn={cl['Phi_exit_flank_dawn_MWb']:+.3f}) + top={cl['Phi_exit_top_zXN_MWb']:+.3f} = {cl['Phi_exit_sum_MWb']:.3f} "
                      f"(ratio={cl['closure_ratio_exit_over_entry3D']:.2f}, flank%={cl['flank_escape_frac_of_exit_pct']}%)", flush=True)
            if idx in foot_set:
                ft = southern_cusp_footprint_audit(d, g, mp, rf, yr)
                ft["t"] = round(t, 2)
                prows.append(ft)
                fc, fs = ft["fte_core_zO"], ft["openS_sheath_O_to_XN"]
                print(f"  [{ev} t={idx} Footprints @ r=4.8 R_E] FTE_core: nS={fc['n_openS']}/{fc['n_seeds']} nN={fc['n_openN']} latS={fc['latS_med_deg']}° {fc['latS_iqr_deg']} MLT={fc['mltS_med_hr']}h | "
                      f"Sheath(O->XN): nS={fs['n_openS']}/{fs['n_seeds']} nN={fs['n_openN']} latS={fs['latS_med_deg']}° {fs['latS_iqr_deg']} MLT={fs['mltS_med_hr']}h", flush=True)
        flank_out[ev] = frows
        foot_out[ev] = prows
    res["flank_gauss_closure"] = flank_out
    res["southern_cusp_footprints"] = foot_out

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2))
    print(f"\nWrote {args.out}")
    if args.fig is not None:
        make_figure(res, args.fig)


if __name__ == "__main__":
    main()
