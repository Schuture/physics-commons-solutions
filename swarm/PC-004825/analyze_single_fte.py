#!/usr/bin/env python3
"""Comoving single-FTE topology & flux-onset tracker with full robustness checks:
- Tracks a specific FTE's local O-line / flux-rope center (y_c(t), z_c(t)) across time
  so departing older FTEs do not contaminate Phi_pol or null counts.
- Separately counts X_real (hyperbolic) and O_spiral (elliptic) 3D nulls inside the
  comoving FTE envelope (x_MP +- 1 R_E, y in [y0,y1], z in [zc-dz, zc+dz]).
- Traces unique macro-separators (d_AB >= 1.5 dx) connecting opposite-polarity nulls,
  computes V_par = int E_parallel ds (kV), and compares against dPhi/dt and int E_y dy
  across the FTE's y-span along the bounding X-line.
- Supports sigma (0, 0.5, 1.0 dx), hit_fac (0.45, 0.75), and cadence (step=1,2,4).
"""
import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d

RE = topo3d.RE


def mp_profile_2d(g, y_range, z_range):
    """Extract B_x, B_y, x_MP, E_y, v_z, fr on the outermost B_z=0 magnetopause crossing."""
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
                bx[r, c] = g["B"][i, j, k, 0] * (1 - f) + g["B"][i + 1, j, k, 0] * f
                by[r, c] = g["B"][i, j, k, 1] * (1 - f) + g["B"][i + 1, j, k, 1] * f
                fr[r, c] = max(g["fr"][i, j, k], g["fr"][i + 1, j, k]) if np.isfinite(g["fr"][i, j, k]) else 0.0
                if has_plasma:
                    ey[r, c] = g["E"][i, j, k, 1] * (1 - f) + g["E"][i + 1, j, k, 1] * f
                    vz[r, c] = g["V"][i, j, k, 2] * (1 - f) + g["V"][i + 1, j, k, 2] * f
    return {"ys": ys[j_idx], "zs": zs[k_idx], "xmp": xmp, "bx": bx, "by": by, "fr": fr, "ey": ey, "vz": vz}


def isolated_rope_flux(mp, h_m, z_center_target, z_half_search=1.5, z_o_bounds=None):
    """For each y slice, compute psi(z) = int Bx dz along Bz=0 and find the single local
    minimum (O-line, where Bx goes - -> + going +z) closest to z_center_target.
    Returns Phi_pol (MWb), Phi_N, Phi_S, southern-limiting fraction, peak dpsi (mWb/m),
    weighted z_O, z_XN, z_XS, and two-sided voltages V_O, V_xn, V_xs, V_xn-V_O, V_xs-V_O,
    and V_xlim-V_O (kV).
    """
    ys, zs, bx, ey, fr = mp["ys"], mp["zs"], mp["bx"], mp["ey"], mp["fr"]
    dpsis = np.zeros(len(ys))
    dpsi_n = np.zeros(len(ys))
    dpsi_s = np.zeros(len(ys))
    z_os = np.full(len(ys), np.nan)
    z_xns = np.full(len(ys), np.nan)
    z_xss = np.full(len(ys), np.nan)
    ey_os = np.full(len(ys), np.nan)
    ey_xns = np.full(len(ys), np.nan)
    ey_xss = np.full(len(ys), np.nan)
    ey_xlims = np.full(len(ys), np.nan)
    s_lim = np.zeros(len(ys), dtype=bool)
    bx_neg = np.zeros(len(ys))
    bx_pos = np.zeros(len(ys))
    dz_m = np.diff(zs) * RE

    for r in range(len(ys)):
        b = bx[r]
        ok = np.isfinite(b)
        if np.sum(ok) < 6:
            continue
        bf = np.where(ok, b, 0.0)
        psi = np.zeros(len(zs))
        psi[1:] = np.cumsum(0.5 * (bf[:-1] + bf[1:]) * 1e-9 * dz_m)
        # Find local minima of psi within z_center_target +- z_half_search
        best_prom = 0.0
        best_io = -1
        best_ln = -1
        best_rn = -1
        for c in range(1, len(zs) - 1):
            if abs(zs[c] - z_center_target) > z_half_search:
                continue
            if z_o_bounds is not None and not (z_o_bounds[0] <= zs[c] <= z_o_bounds[1]):
                continue
            if not (ok[c - 1] and ok[c] and ok[c + 1]):
                continue
            if psi[c] <= psi[c - 1] and psi[c] <= psi[c + 1]:
                # Walk up to full bounding crest within 3 R_E of O-point
                s_lo = max(0, c - int(round(3.0 * RE / h_m)))
                n_hi = min(len(zs) - 1, c + int(round(3.0 * RE / h_m)))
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
            s_lim[r] = (ps <= pn)
            if np.isfinite(ey[r, best_io]):
                ey_os[r] = ey[r, best_io]
            if np.isfinite(ey[r, best_ln]):
                ey_xns[r] = ey[r, best_ln]
            if np.isfinite(ey[r, best_rn]):
                ey_xss[r] = ey[r, best_rn]
            ey_xlims[r] = ey_xss[r] if s_lim[r] else ey_xns[r]
            seg = bf[best_rn:best_ln + 1]
            bx_neg[r] = float(np.min(seg))
            bx_pos[r] = float(np.max(seg))

    act = dpsis > 0
    phi_pol_MWb = float(np.sum(dpsis) * h_m * 1e-6)
    phi_N_MWb = float(np.sum(dpsi_n) * h_m * 1e-6)
    phi_S_MWb = float(np.sum(dpsi_s) * h_m * 1e-6)
    max_dpsi_mWb_m = float(np.max(dpsis) * 1e3) if len(dpsis) else 0.0
    if np.sum(dpsis) > 0:
        w = dpsis / np.sum(dpsis)
        def _wmean(arr, default):
            ok_a = act & np.isfinite(arr)
            return float(np.sum(w[ok_a] * arr[ok_a]) / np.sum(w[ok_a])) if np.any(ok_a) else default
        z_o_wt = _wmean(z_os, float(z_center_target))
        z_xn_wt = _wmean(z_xns, float("nan"))
        z_xs_wt = _wmean(z_xss, float("nan"))
        frac_s_lim = float(np.sum(w[act & s_lim]))
        y_span_RE = float(np.sum(dpsis > 0.1 * np.max(dpsis)) * h_m / RE)
    else:
        z_o_wt = float(z_center_target)
        z_xn_wt = z_xs_wt = frac_s_lim = float("nan")
        y_span_RE = 0.0
    # E_y [mV/m] * h_m [m] * 1e-6 -> kV
    V_o_kV = float(np.nansum(ey_os[act]) * h_m * 1e-6) if np.any(act) else 0.0
    V_xn_kV = float(np.nansum(ey_xns[act]) * h_m * 1e-6) if np.any(act) else 0.0
    V_xs_kV = float(np.nansum(ey_xss[act]) * h_m * 1e-6) if np.any(act) else 0.0
    V_xn_m_o = float(np.nansum((ey_xns - ey_os)[act]) * h_m * 1e-6) if np.any(act) else 0.0
    V_xs_m_o = float(np.nansum((ey_xss - ey_os)[act]) * h_m * 1e-6) if np.any(act) else 0.0
    V_xlim_m_o = float(np.nansum((ey_xlims - ey_os)[act]) * h_m * 1e-6) if np.any(act) else 0.0
    return {
        "phi_pol_MWb": phi_pol_MWb,
        "phi_N_MWb": phi_N_MWb,
        "phi_S_MWb": phi_S_MWb,
        "frac_S_lim_wt": frac_s_lim,
        "max_dpsi_mWb_m": max_dpsi_mWb_m,
        "z_O_wt": z_o_wt,
        "z_XN_wt": z_xn_wt,
        "z_XS_wt": z_xs_wt,
        "y_span_RE": y_span_RE,
        "bx_min_nT": float(np.min(bx_neg)) if len(bx_neg) else 0.0,
        "bx_max_nT": float(np.max(bx_pos)) if len(bx_pos) else 0.0,
        "V_O_kV": V_o_kV,
        "V_xn_kV": V_xn_kV,
        "V_xs_kV": V_xs_kV,
        "V_XN_minus_O_kV": V_xn_m_o,
        "V_XS_minus_O_kV": V_xs_m_o,
        "V_Xlim_minus_O_kV": V_xlim_m_o,
    }


def sep_voltage_and_curve(grid, sep, null_list, sigma=0.0):
    """Integrate E_parallel along the exact same RK4 trajectory traced by trace_separators.
    Returns (Vpar_signed_kV, Vpar_upper_bound_abs_kV, fr_frac, d_end_dx):
      Vpar_signed_kV = int E_par ds   (signed line integral; |Vpar_signed_kV| = |int E_par ds|)
      Vpar_upper_bound_abs_kV = int |E_par| ds  (upper bound)
    Returns NaNs if the re-traced curve does not reach the target null.
    """
    sgn = +1.0 if sep["dir"] == "B" else -1.0
    ds_fac = float(sep.get("ds_fac", 0.2))
    max_steps = int(sep.get("max_steps", 1200))
    stop_r_earth = float(sep.get("r_earth", 4.8 * RE))
    hit_fac = float(sep.get("hit_fac", 0.6))
    curve = topo3d.trace_curve(grid, sep["seed"], sgn=sgn, ds_fac=ds_fac, max_steps=max_steps,
                               stop_r_earth=stop_r_earth, sigma=sigma)
    m = grid["meta"]
    h = m["h"]
    dst_idx = sep["A"] if sep["dir"] == "B" else sep["B"]
    dst = null_list[dst_idx]["pos"]
    if len(curve) < 8:
        return float("nan"), float("nan"), float("nan"), float("nan")
    dists = np.linalg.norm(curve - dst[None, :], axis=1)
    # Match trace_line_rk4 stop logic: direct hits stop at first step > 5 inside hit_r
    k_end = -1
    if sep.get("method") == "direct":
        hits = np.flatnonzero(dists[6:] <= hit_fac * h)
        if len(hits) > 0:
            k_end = 6 + int(hits[0])
    if k_end < 0:
        k_end = 6 + int(np.argmin(dists[6:]))
    d_end_dx = float(dists[k_end] / h)
    if k_end < 2 or d_end_dx > max(1.0, 1.5 * float(sep.get("min_d_dx", 0.6))):
        return float("nan"), float("nan"), float("nan"), d_end_dx
    curve = curve[:k_end + 1]
    B = topo3d.smooth_B_nan(grid["B"], sigma) if sigma > 0 else grid["B"]
    has_E = "E" in grid
    v_sum = 0.0
    v_abs = 0.0
    length = 0.0
    fr_hits = 0
    for q in range(len(curve) - 1):
        p = 0.5 * (curve[q] + curve[q + 1])
        ds = float(np.linalg.norm(curve[q + 1] - curve[q]))
        length += ds
        if has_E:
            bx, by, bz = topo3d.interp_B(B, m["x0"], m["y0"], m["z0"], h, p[0], p[1], p[2])
            ex, ey, ez = topo3d.interp_B(grid["E"], m["x0"], m["y0"], m["z0"], h, p[0], p[1], p[2])
            if np.isfinite(bx) and np.isfinite(ex):
                bm = np.sqrt(bx * bx + by * by + bz * bz)
                if bm > 1e-6:
                    epar = (ex * bx + ey * by + ez * bz) / bm  # mV/m
                    dv = epar * ds * 1e-6  # kV
                    v_sum += dv
                    v_abs += abs(dv)
        fi = int(round((p[0] - m["x0"]) / h))
        fj = int(round((p[1] - m["y0"]) / h))
        fk = int(round((p[2] - m["z0"]) / h))
        if 0 <= fi < grid["fr"].shape[0] and 0 <= fj < grid["fr"].shape[1] and 0 <= fk < grid["fr"].shape[2]:
            if np.isfinite(grid["fr"][fi, fj, fk]) and grid["fr"][fi, fj, fk] > 0:
                fr_hits += 1
    return float(v_sum), float(v_abs), float(fr_hits / max(1, len(curve) - 1)), d_end_dx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, required=True)
    ap.add_argument("--name", type=str, required=True)
    ap.add_argument("--tmin", type=float, required=True)
    ap.add_argument("--tmax", type=float, required=True)
    ap.add_argument("--ymin", type=float, required=True)
    ap.add_argument("--ymax", type=float, required=True)
    ap.add_argument("--z0", type=float, required=True, help="Initial z center of FTE (R_E)")
    ap.add_argument("--vz_RE_s", type=float, default=0.0, help="Linear drift dz/dt (R_E/s)")
    ap.add_argument("--z_half", type=float, default=1.5, help="Comoving half-height (R_E)")
    ap.add_argument("--sigma", type=float, default=0.5)
    ap.add_argument("--hit_fac", type=float, default=0.6)
    ap.add_argument("--step", type=int, default=1)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    files = sorted(glob.glob(str(args.snaps / "fha_*.npz")))
    sel = []
    for fp in files:
        with np.load(fp) as d:
            t = float(d["time"])
        if args.tmin - 0.5 <= t <= args.tmax + 0.5:
            sel.append((t, fp))
    sel.sort()
    sel = sel[::args.step]
    print(f"=== {args.name} (sigma={args.sigma}, hit={args.hit_fac}, step={args.step}, {len(sel)} frames) ===")
    recs = []
    for t, fp in sel:
        zc = args.z0 + args.vz_RE_s * (t - args.tmin)
        z_box = (zc - args.z_half, zc + args.z_half)
        d = np.load(fp)
        g = topo3d.build_ref3_grid(d)
        m = g["meta"]
        mp = mp_profile_2d(g, (args.ymin, args.ymax), (zc - 3.5, zc + 3.5))
        rf = isolated_rope_flux(mp, m["h"], zc, z_half_search=args.z_half)
        # V_FR inside comoving box (x unrestricted in ref=3)
        ys = (m["y0"] + np.arange(g["fr"].shape[1]) * m["h"]) / RE
        zs = (m["z0"] + np.arange(g["fr"].shape[2]) * m["h"]) / RE
        sub = ((ys >= args.ymin) & (ys <= args.ymax))[None, :, None] & ((zs >= z_box[0]) & (zs <= z_box[1]))[None, None, :]
        fr_sub = np.where(np.isfinite(g["fr"]) & sub, g["fr"], 0.0)
        cell_vol = (m["h"] / RE) ** 3
        vfr2 = float(np.sum(fr_sub > 2.0) * cell_vol)
        vfr5 = float(np.sum(fr_sub > 5.0) * cell_vol)

        # Min |B| on MP inside comoving box
        zc_mask = (mp["zs"] >= z_box[0]) & (mp["zs"] <= z_box[1])
        bmag_mp = np.hypot(mp["bx"][:, zc_mask], mp["by"][:, zc_mask])
        minB_mp = float(np.nanmin(bmag_mp)) if np.any(np.isfinite(bmag_mp)) else np.nan

        # 3D nulls on full ref=3 grid, filtered to comoving box
        nulls_all = topo3d.find_nulls(g, sigma=args.sigma)
        nb = [n for n in nulls_all
              if args.ymin <= n["pos_RE"][1] <= args.ymax and z_box[0] <= n["pos_RE"][2] <= z_box[1]]
        nX = sum(1 for n in nb if n["geom"].startswith("X"))
        nO = sum(1 for n in nb if n["geom"].startswith("O"))
        # Trace separators on full ref=3 grid
        seps_all = topo3d.trace_separators(g, nulls_all, n_ring=180, r0_fac=0.15, hit_fac=args.hit_fac,
                                           ds_fac=0.2, max_steps=800, sigma=args.sigma)
        uniq = {}
        for s in seps_all:
            k = (s["B"], s["A"])
            if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
                uniq[k] = s
        box_set = {id(n) for n in nb}
        seps_out = []
        vpar_tot = 0.0
        for s in uniq.values():
            na, nbn = nulls_all[s["A"]], nulls_all[s["B"]]
            if (id(na) in box_set) or (id(nbn) in box_set):
                d_dx = float(np.linalg.norm(na["pos"] - nbn["pos"]) / m["h"])
                if d_dx < 1.5:
                    continue
                vs, va, frf, _dend = sep_voltage_and_curve(g, s, nulls_all, sigma=args.sigma)
                if np.isfinite(va):
                    vpar_tot += va
                seps_out.append({
                    "d_dx": d_dx, "d_RE": d_dx * m["h"] / RE,
                    "both_in": (id(na) in box_set) and (id(nbn) in box_set),
                    "B_geom": nbn["geom"], "A_geom": na["geom"],
                    "B_pos": nbn["pos_RE"].tolist(), "A_pos": na["pos_RE"].tolist(),
                    "min_d_dx": s["min_d_dx"],
                    "Vpar_kV": None if not np.isfinite(vs) else vs,
                    "Vpar_abs_kV": None if not np.isfinite(va) else va,
                    "fr_frac": None if not np.isfinite(frf) else frf,
                })
        rec = {
            "t": t, "zc": zc, **rf, "vfr2": vfr2, "vfr5": vfr5, "minB_mp_nT": minB_mp,
            "n_nulls": len(nb), "n_X": nX, "n_O": nO,
            "n_seps_mac": len(seps_out),
            "n_seps_both": sum(1 for s in seps_out if s["both_in"]),
            "n_seps_fr": sum(1 for s in seps_out if s["fr_frac"] > 0.25),
            "sum_Vpar_abs_kV": vpar_tot,
            "nulls": [{"pos": n["pos_RE"].tolist(), "type": n["type"], "geom": n["geom"], "fr": n["fr_local"], "gradB": n["gradB_nT_per_Mm"]} for n in nb],
            "seps": seps_out,
        }
        recs.append(rec)
        print(f"t={t:6.1f} zc={zc:+4.1f}  Phi={rf['phi_pol_MWb']:5.2f}MWb dpsi={rf['max_dpsi_mWb_m']:4.1f} zO={rf['z_O_wt']:+4.1f} "
              f"Bx=[{rf['bx_min_nT']:+4.1f},{rf['bx_max_nT']:+4.1f}] Vfr2={vfr2:4.2f} minB={minB_mp:4.2f} "
              f"N={len(nb):2d}(X={nX},O={nO}) Smac={len(seps_out)}(b={rec['n_seps_both']},fr={rec['n_seps_fr']}) "
              f"Vpar={vpar_tot:4.1f}kV Vxn={rf['V_xn_kV']:4.1f}kV", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({"args": {k: str(v) for k, v in vars(args).items()}, "records": recs}, indent=2))


if __name__ == "__main__":
    main()
