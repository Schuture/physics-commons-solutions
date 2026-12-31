#!/usr/bin/env python3
"""Deep 3D & divergence-cleaning verification suite for PC-004825:
1. Systematic masked-SOR div(B) convergence ladder (n_iter = 0, 400, 800, 1600, 3200;
   hit_fac = 0.60 and 0.75) on Event A's critical birth & margin timestamps
   (1055, 1056, 1057, 1058, 1063, 1064, 1070, 1072 s).
2. Exact 3D Stokes' theorem / curved-magnetopause flux-budget audit quantifying
   the 3D curvature (-B_y dx_MP/dy), tilt (E_x dx_MP/dy), slope (E_z dz_*/dy),
   and flank end-cap (E_z + E_x dz_MP) terms relative to the 2D V_X - V_O budget
   across Events A, B, and C.
3. Direct 3D RK4 field-line connectivity & flux census across the full 2D (x, z)
   FTE cross-section (y = -1.5, 0.0, +1.5 R_E) for Events A, B, and C.
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import sep_voltage_and_curve
from analyze_flux_and_separators import mp_profile_extended, two_sided_rope_flux, trace_connectivity_rk4

RE = topo3d.RE
MU0 = 4.0 * np.pi * 1e-7


def run_sor_convergence(snaps_dir):
    """Module 1: SOR div(B) convergence ladder on Event A critical frames."""
    idxs = [1055, 1056, 1057, 1058, 1063, 1064, 1070, 1072]
    iters_list = [0, 400, 800, 1600, 3200]
    rows = []
    print("\n=== MODULE 1: Event A SOR div(B) Convergence Ladder ===", flush=True)
    for idx in idxs:
        fp = snaps_dir / f"fha_{idx:04d}.npz"
        if not fp.exists():
            continue
        d = np.load(fp)
        t = float(d["time"])
        g_raw = topo3d.build_ref3_grid(d)
        m = g_raw["meta"]
        h = m["h"]
        zc = 1.4 + 0.045 * (t - 1056.0)
        z_lo, z_hi = max(0.5, zc - 1.5), zc + 1.5

        for n_it in iters_list:
            g = dict(g_raw)
            if n_it > 0:
                Bc, dbs = topo3d.clean_divB_sor(g_raw["B"], h, n_iter=n_it, omega=1.80)
                g["B"] = Bc
            else:
                _, dbs0 = topo3d.clean_divB_sor(g_raw["B"], h, n_iter=1, omega=1.0)
                dbs = {"divB_before_med": dbs0["divB_before_med"], "divB_after_med": dbs0["divB_before_med"],
                       "dB_med_nT": 0.0, "dB_p95_nT": 0.0}

            mp = mp_profile_extended(g, (-3.5, 3.5), (z_lo - 2.0, z_hi + 2.0))
            rf = two_sided_rope_flux(mp, h, zc, z_half_search=1.5, z_o_bounds=(max(1.0, z_lo), z_hi))

            nulls_all = topo3d.find_nulls(g, sigma=0.0)
            nb_comov = [n for n in nulls_all if -3.5 <= n["pos_RE"][1] <= 3.5 and z_lo <= n["pos_RE"][2] <= z_hi]
            nb_strict = [n for n in nulls_all if -3.5 <= n["pos_RE"][1] <= 3.5 and 1.0 <= n["pos_RE"][2] <= 4.0]

            sep_counts = {}
            for hf in (0.60, 0.75):
                seps = topo3d.trace_separators(g, nulls_all, n_ring=360, r0_fac=0.15,
                                               hit_fac=hf, ds_fac=0.15, max_steps=1200, sigma=0.0)
                uniq = {}
                for s in seps:
                    k = (s["B"], s["A"])
                    if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
                        uniq[k] = s
                bset = {id(n) for n in nb_comov}
                mac = []
                for s in uniq.values():
                    na, nb = nulls_all[s["A"]], nulls_all[s["B"]]
                    if (id(na) in bset) or (id(nb) in bset):
                        if np.linalg.norm(na["pos"] - nb["pos"]) / h >= 1.5:
                            vs, va, _, _ = sep_voltage_and_curve(g, s, nulls_all, sigma=0.0)
                            mac.append((vs, va))
                vsig = sum(abs(v[0]) for v in mac if np.isfinite(v[0]))
                vub = sum(v[1] for v in mac if np.isfinite(v[1]))
                tag = f"h{int(round(hf*100))}"
                sep_counts[f"S_{tag}"] = len(mac)
                sep_counts[f"Vsig_{tag}"] = round(vsig, 2)
                sep_counts[f"Vub_{tag}"] = round(vub, 2)

            row = {
                "t": round(t, 2), "n_iter": n_it,
                "divB_med": round(dbs["divB_after_med"], 4),
                "dB_med_nT": round(dbs["dB_med_nT"], 3),
                "dB_p95_nT": round(dbs["dB_p95_nT"], 3),
                "phi_iso_MWb": round(rf["phi_pol_MWb"], 4),
                "N_comov": len(nb_comov),
                "N_comov_X": sum(1 for n in nb_comov if n["geom"].startswith("X")),
                "N_comov_O": sum(1 for n in nb_comov if n["geom"].startswith("O")),
                "N_strict": len(nb_strict),
                **sep_counts,
            }
            rows.append(row)
            print(f"t={idx} it={n_it:4d} divB={row['divB_med']:.4f} dB={row['dB_med_nT']:.3f}/{row['dB_p95_nT']:.2f}nT "
                  f"Phi={row['phi_iso_MWb']:.4f} N_comov={row['N_comov']}({row['N_comov_X']},{row['N_comov_O']}) "
                  f"N_str={row['N_strict']} S(0.60)={row['S_h60']}({row['Vsig_h60']}kV) S(0.75)={row['S_h75']}({row['Vsig_h75']}kV)", flush=True)
    return rows


def mp_profile_3d_stokes(g, y_range, z_range):
    """Extract B_x, B_y, x_MP, E_x, E_y, E_z on outermost B_z=0 magnetopause crossing."""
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
    ex = np.full(shape, np.nan)
    ey = np.full(shape, np.nan)
    ez = np.full(shape, np.nan)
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
                ex[r, c] = g["E"][i, j, k, 0] * (1 - f) + g["E"][i + 1, j, k, 0] * f
                ey[r, c] = g["E"][i, j, k, 1] * (1 - f) + g["E"][i + 1, j, k, 1] * f
                ez[r, c] = g["E"][i, j, k, 2] * (1 - f) + g["E"][i + 1, j, k, 2] * f
    return {"ys": ys[j_idx], "zs": zs[k_idx], "xmp": xmp, "bx": bx, "by": by, "ex": ex, "ey": ey, "ez": ez}


def run_stokes_3d_audit(snaps_dir):
    """Module 2: Exact 3D Stokes' theorem / curved-magnetopause correction audit."""
    def zA(t, zh):
        zc = 1.4 + 0.045 * (t - 1056.0)
        return zc, max(0.5, zc - zh), zc + zh
    def zB(t, zh):
        zc = 0.7 - 0.052 * (t - 1092.0)
        return zc, zc - zh, zc + zh
    def zC(t, zh):
        zc = 0.3 - 0.015 * (t - 1180.0)
        return zc, zc - zh, zc + zh

    specs = [
        ("EventA_orig", [1062, 1064, 1066, 1070, 1072], (-3.5, 3.5), zA, 1.5, None),
        ("EventB", [1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None),
        ("EventC", [1194, 1198, 1204], (-2.5, 4.0), zC, 1.6, None),
    ]
    out = {}
    print("\n=== MODULE 2: Exact 3D Stokes' Theorem Curved-Magnetopause Audit ===", flush=True)
    for ev, idxs, yr, zf, zh, zomin in specs:
        ev_rows = []
        for idx in idxs:
            fp = snaps_dir / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            h = g["meta"]["h"]
            zc, z_lo, z_hi = zf(t, zh)
            mp = mp_profile_3d_stokes(g, yr, (z_lo - 2.0, z_hi + 2.0))
            ys, zs, xmp, bx, by, ex, ey, ez = (mp[k] for k in ("ys", "zs", "xmp", "bx", "by", "ex", "ey", "ez"))
            n_y, n_z = len(ys), len(zs)
            dy_m = h
            dz_m = np.diff(zs) * RE
            c_rad = int(round(3.0 * RE / h))

            # Surface slopes dx_MP/dy and dx_MP/dz (dimensionless)
            dx_dy = np.full_like(xmp, np.nan)
            dx_dy[1:-1, :] = (xmp[2:, :] - xmp[:-2, :]) / (2.0 * (h / RE))
            dx_dy[0, :] = (xmp[1, :] - xmp[0, :]) / (h / RE)
            dx_dy[-1, :] = (xmp[-1, :] - xmp[-2, :]) / (h / RE)
            dx_dz = np.full_like(xmp, np.nan)
            dx_dz[:, 1:-1] = (xmp[:, 2:] - xmp[:, :-2]) / (2.0 * (h / RE))
            dx_dz[:, 0] = (xmp[:, 1] - xmp[:, 0]) / (h / RE)
            dx_dz[:, -1] = (xmp[:, -1] - xmp[:, -2]) / (h / RE)

            # Locate O, X_N, X_S per y-slice
            io = np.full(n_y, -1, dtype=int)
            in_ = np.full(n_y, -1, dtype=int)
            is_ = np.full(n_y, -1, dtype=int)
            dpsi_2d_s = np.zeros(n_y)
            dpsi_3d_s = np.zeros(n_y)
            dpsi_2d_n = np.zeros(n_y)
            dpsi_3d_n = np.zeros(n_y)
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
                    if abs(zs[c] - zc) > zh:
                        continue
                    if zomin is not None and not (zomin <= zs[c] <= z_hi):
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
                    # Flux integral over [z_XS, z_O] (note B_x < 0 inside S_S so -int_{XS}^O B_x dz = psi(XS) - psi(O) > 0)
                    # Exact curved-surface flux: B . dA = (Bx - By * dx_MP/dy) dy dz
                    bn_eff = np.where(np.isfinite(bx[r]) & np.isfinite(by[r]) & np.isfinite(dx_dy[r]),
                                      bx[r] - by[r] * dx_dy[r], bf)
                    # South segment [brn .. bio]: -(int_{brn}^{bio} B_n dz)
                    dpsi_2d_s[r] = float(-np.sum(0.5 * (bf[brn:bio] + bf[brn + 1:bio + 1]) * 1e-9 * dz_m[brn:bio]))
                    dpsi_3d_s[r] = float(-np.sum(0.5 * (bn_eff[brn:bio] + bn_eff[brn + 1:bio + 1]) * 1e-9 * dz_m[brn:bio]))
                    # North segment [bio .. bln]: +(int_{bio}^{bln} B_n dz)
                    dpsi_2d_n[r] = float(np.sum(0.5 * (bf[bio:bln] + bf[bio + 1:bln + 1]) * 1e-9 * dz_m[bio:bln]))
                    dpsi_3d_n[r] = float(np.sum(0.5 * (bn_eff[bio:bln] + bn_eff[bio + 1:bln + 1]) * 1e-9 * dz_m[bio:bln]))

            act = io >= 0
            fac = dy_m * 1e-6  # mV/m * m * 1e-6 = kV; Wb/m * m * 1e-6 = MWb

            # Evaluate exact 3D Stokes line integrals for BOTH South patch [z_XS, z_O] and North patch [z_O, z_XN]
            # For a positive flux patch S with outward normal +x:
            #   North patch (z_O -> z_XN, B_x > 0): dPhi_N/dt = +int (E_y(XN) - E_y(O)) dy
            #       + int [E_x dx_MP/dy + E_z dz/dy]_{O}^{XN} dy - [int_{z_O}^{z_XN} (E_z + E_x dx_MP/dz) dz]_{y_min}^{y_max}
            #   South patch (z_XS -> z_O, -B_x > 0, outward normal -x so flip sign!):
            #       dPhi_S/dt = +int (E_y(XS) - E_y(O)) dy
            #       + int [E_x dx_MP/dy + E_z dz/dy]_{O}^{XS} dy + [int_{z_XS}^{z_O} (E_z + E_x dx_MP/dz) dz]_{y_min}^{y_max}
            def stokes_terms(idx_x, side):
                # Continuous active segments
                act_idx = np.flatnonzero(act)
                if len(act_idx) < 3:
                    return {}
                v_ey = 0.0
                v_tilt = 0.0
                v_slope = 0.0
                v_cap = 0.0
                # Sum interior contour contributions over active slices
                for q, r in enumerate(act_idx):
                    co = io[r]
                    cx = idx_x[r]
                    v_ey += (ey[r, cx] - ey[r, co]) * fac
                    # Tangent along curve r-1 -> r+1 if active neighbors exist
                    r_lo = act_idx[q - 1] if (q > 0 and act_idx[q - 1] == r - 1) else r
                    r_hi = act_idx[q + 1] if (q + 1 < len(act_idx) and act_idx[q + 1] == r + 1) else r
                    if r_hi > r_lo:
                        dy_seg = (r_hi - r_lo) * (h / RE)
                        dx_x_dy = (xmp[r_hi, idx_x[r_hi]] - xmp[r_lo, idx_x[r_lo]]) / dy_seg
                        dx_o_dy = (xmp[r_hi, io[r_hi]] - xmp[r_lo, io[r_lo]]) / dy_seg
                        dz_x_dy = (zs[idx_x[r_hi]] - zs[idx_x[r_lo]]) / dy_seg
                        dz_o_dy = (zs[io[r_hi]] - zs[io[r_lo]]) / dy_seg
                        if np.isfinite(dx_x_dy) and np.isfinite(dx_o_dy):
                            v_tilt += (ex[r, cx] * dx_x_dy - ex[r, co] * dx_o_dy) * fac
                        if np.isfinite(dz_x_dy) and np.isfinite(dz_o_dy):
                            v_slope += (ez[r, cx] * dz_x_dy - ez[r, co] * dz_o_dy) * fac
                # End-cap integrals at first and last active y-slices (and any interior gap boundaries)
                for q, r in enumerate(act_idx):
                    is_left = (q == 0 or act_idx[q - 1] != r - 1)
                    is_right = (q == len(act_idx) - 1 or act_idx[q + 1] != r + 1)
                    if is_left or is_right:
                        c0, c1 = (idx_x[r], io[r]) if side == "S" else (io[r], idx_x[r])
                        if c1 > c0:
                            integrand = ez[r, c0:c1 + 1] + ex[r, c0:c1 + 1] * np.nan_to_num(dx_dz[r, c0:c1 + 1])
                            cap_val = float(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * dz_m[c0:c1]) * 1e-6)
                            sgn_cap = (+1.0 if side == "S" else -1.0) * (+1.0 if is_right else -1.0)
                            v_cap += sgn_cap * cap_val
                return {
                    "V_2D_kV": round(v_ey, 2),
                    "dV_tilt_kV": round(v_tilt, 2),
                    "dV_slope_kV": round(v_slope, 2),
                    "dV_cap_kV": round(v_cap, 2),
                    "V_3D_total_kV": round(v_ey + v_tilt + v_slope + v_cap, 2),
                    "corr_total_kV": round(v_tilt + v_slope + v_cap, 2),
                }

            st_S = stokes_terms(is_, "S")
            st_N = stokes_terms(in_, "N")
            phi2_s = float(np.sum(dpsi_2d_s) * fac)
            phi3_s = float(np.sum(dpsi_3d_s) * fac)
            phi2_n = float(np.sum(dpsi_2d_n) * fac)
            phi3_n = float(np.sum(dpsi_3d_n) * fac)
            row = {
                "t": round(t, 2),
                "PhiS_2D_MWb": round(phi2_s, 4), "PhiS_3D_MWb": round(phi3_s, 4),
                "PhiS_3D_rel_diff": round((phi3_s - phi2_s) / (phi2_s + 1e-12), 4),
                "PhiN_2D_MWb": round(phi2_n, 4), "PhiN_3D_MWb": round(phi3_n, 4),
                "PhiN_3D_rel_diff": round((phi3_n - phi2_n) / (phi2_n + 1e-12), 4),
                "South": st_S, "North": st_N,
            }
            ev_rows.append(row)
            print(f"[{ev} t={idx}] PhiS: 2D={phi2_s:.4f} 3D={phi3_s:.4f} ({100*row['PhiS_3D_rel_diff']:+.1f}%) | "
                  f"S: V2D={st_S['V_2D_kV']:+5.1f} tilt={st_S['dV_tilt_kV']:+4.1f} slope={st_S['dV_slope_kV']:+4.1f} cap={st_S['dV_cap_kV']:+4.1f} -> V3D={st_S['V_3D_total_kV']:+5.1f} | "
                  f"N: V2D={st_N['V_2D_kV']:+5.1f} corr={st_N['corr_total_kV']:+4.1f} -> V3D={st_N['V_3D_total_kV']:+5.1f}", flush=True)
        out[ev] = ev_rows
    return out


def run_3d_fte_flux_census(snaps_dir):
    """Module 3: Direct 3D RK4 field-line connectivity & flux census across full 2D (x, z)
    FTE cross-sections (vg_fluxrope > 2 inside comoving z-box, at y in {-1.5, 0.0, +1.5} R_E).
    """
    def zA(t, zh):
        zc = 1.4 + 0.045 * (t - 1056.0)
        return zc, max(0.5, zc - zh), zc + zh
    def zB(t, zh):
        zc = 0.7 - 0.052 * (t - 1092.0)
        return zc, zc - zh, zc + zh
    def zC(t, zh):
        zc = 0.3 - 0.015 * (t - 1180.0)
        return zc, zc - zh, zc + zh

    specs = [
        ("EventA", [1054, 1058, 1062, 1066, 1070, 1072, 1076], zA, 1.5, (-1.5, 0.0, 1.5)),
        ("EventB", [1114, 1126, 1132, 1138], zB, 1.6, (-1.5, 0.0, 1.5)),
        ("EventC", [1186, 1194, 1198, 1204], zC, 1.6, (-1.5, 0.0, 1.5)),
    ]
    out = {}
    print("\n=== MODULE 3: Full 3D RK4 Cross-Sectional FTE Flux Census ===", flush=True)
    for ev, idxs, zf, zh, y_planes in specs:
        ev_rows = []
        for idx in idxs:
            fp = snaps_dir / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g3 = topo3d.build_ref3_grid(d)
            g2 = topo3d.build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0))
            m3 = g3["meta"]
            h = m3["h"]
            nx, ny, nz = g3["fr"].shape
            xs = (m3["x0"] + np.arange(nx) * h) / RE
            ys = (m3["y0"] + np.arange(ny) * h) / RE
            zs = (m3["z0"] + np.arange(nz) * h) / RE
            zc, z_lo, z_hi = zf(t, zh)

            # Collect all ref=3 cells with fr > 2.0 in the 3 y-slices inside [z_lo, z_hi]
            # (for Event A at early t=1054 where fr>2 is tiny, also record whole MP core)
            rk4_cnt = {0: 0, 1: 0, 2: 0, 3: 0, -1: 0}
            rk4_bflux = {0: 0.0, 1: 0.0, 2: 0.0, 3: 0.0, -1: 0.0}  # |B| * h^2 weight (MWb proxy)
            vg_cnt = {0: 0, 1: 0, 2: 0, 3: 0}
            n_tot = 0
            for y_tgt in y_planes:
                j = int(np.argmin(np.abs(ys - y_tgt)))
                for k in range(nz):
                    if not (z_lo <= zs[k] <= z_hi):
                        continue
                    for i in range(nx):
                        frv = g3["fr"][i, j, k]
                        if not (np.isfinite(frv) and frv > 2.0):
                            continue
                        n_tot += 1
                        p0 = np.array([xs[i] * RE, ys[j] * RE, zs[k] * RE], dtype=np.float64)
                        cc = trace_connectivity_rk4(g2, p0, max_steps=2500, ds_fac=0.2, r_earth=4.8 * RE)
                        bmag = float(np.linalg.norm(g3["B"][i, j, k]))  # nT
                        # Flux per cell cross-section: |B| [nT] * h^2 [m^2] = 1e-9 * 1e12 * 1e-6 MWb = 1e-3 MWb
                        w_flx = bmag * 1e-3
                        rk4_cnt[cc] += 1
                        rk4_bflux[cc] += w_flx
                        vgc = int(g3["cn"][i, j, k])
                        if vgc in vg_cnt:
                            vg_cnt[vgc] += 1
            tot_flx = sum(rk4_bflux.values()) + 1e-30
            def pct(dct, k): return round(100.0 * dct[k] / max(1, n_tot), 1)
            def fpct(k): return round(100.0 * rk4_bflux[k] / tot_flx, 1)
            row = {
                "t": round(t, 2), "n_cells_fr2": n_tot,
                "rk4_cnt_pct": {"closed": pct(rk4_cnt, 0), "openN": pct(rk4_cnt, 1),
                                "openS": pct(rk4_cnt, 2), "IMF": pct(rk4_cnt, 3), "trapped": pct(rk4_cnt, -1)},
                "rk4_Bflux_pct": {"closed": fpct(0), "openN": fpct(1), "openS": fpct(2),
                                  "IMF": fpct(3), "trapped": fpct(-1)},
                "vg_cn_pct": {"closed": pct(vg_cnt, 0), "openN": pct(vg_cnt, 1),
                              "openS": pct(vg_cnt, 2), "IMF": pct(vg_cnt, 3)},
            }
            ev_rows.append(row)
            r = row["rk4_cnt_pct"]; v = row["vg_cn_pct"]
            print(f"[{ev} t={idx}] n={n_tot:3d} | RK4%[cl={r['closed']:4.1f} opN={r['openN']:4.1f} opS={r['openS']:4.1f} IMF={r['IMF']:4.1f} trap={r['trapped']:4.1f}] "
                  f"| vg_cn%[cl={v['closed']:4.1f} opN={v['openN']:4.1f} opS={v['openS']:4.1f} IMF={v['IMF']:4.1f}]", flush=True)
        out[ev] = ev_rows
    return out


def run_multipass_sor(snaps_dir):
    """Module 1b: 1-, 2-, and 3-pass sequential SOR div(B) cleaning (divB: 0.013 -> 0.0046 -> 0.0030 -> 0.0023)."""
    idxs = [1055, 1056, 1057, 1058, 1063, 1064, 1070, 1072]
    rows = []
    print("\n=== MODULE 1b: Sequential 1/2/3-Pass SOR div(B) Ladder ===", flush=True)
    for idx in idxs:
        fp = snaps_dir / f"fha_{idx:04d}.npz"
        if not fp.exists():
            continue
        d = np.load(fp)
        t = float(d["time"])
        g_raw = topo3d.build_ref3_grid(d)
        h = g_raw["meta"]["h"]
        zc = 1.4 + 0.045 * (t - 1056.0)
        z_lo, z_hi = max(0.5, zc - 1.5), zc + 1.5
        B_cur = g_raw["B"].copy()
        for npass in (1, 2, 3):
            B_cur, dbs = topo3d.clean_divB_sor(B_cur, h, n_iter=600, omega=1.80)
            g = dict(g_raw)
            g["B"] = B_cur
            m_ok = np.isfinite(g_raw["B"][..., 0]) & np.isfinite(B_cur[..., 0])
            dB_tot = np.linalg.norm(B_cur[m_ok] - g_raw["B"][m_ok], axis=-1)
            mp = mp_profile_extended(g, (-3.5, 3.5), (z_lo - 2.0, z_hi + 2.0))
            rf = two_sided_rope_flux(mp, h, zc, 1.5, z_o_bounds=(max(1.0, z_lo), z_hi))
            na = topo3d.find_nulls(g, sigma=0.0)
            nb = [n for n in na if -3.5 <= n["pos_RE"][1] <= 3.5 and z_lo <= n["pos_RE"][2] <= z_hi]
            seps = topo3d.trace_separators(g, na, n_ring=360, r0_fac=0.15, hit_fac=0.75,
                                           ds_fac=0.15, max_steps=1200, sigma=0.0)
            uniq = {}
            for s in seps:
                k = (s["B"], s["A"])
                if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
                    uniq[k] = s
            bset = {id(n) for n in nb}
            n_mac = sum(1 for s in uniq.values()
                        if ((id(na[s["A"]]) in bset) or (id(na[s["B"]]) in bset))
                        and np.linalg.norm(na[s["A"]]["pos"] - na[s["B"]]["pos"]) / h >= 1.5)
            row = {
                "t": round(t, 2), "n_pass": npass,
                "divB_med": round(dbs["divB_after_med"], 4),
                "dB_med_nT": round(float(np.median(dB_tot)), 3),
                "dB_p95_nT": round(float(np.percentile(dB_tot, 95)), 3),
                "phi_iso_MWb": round(rf["phi_pol_MWb"], 4),
                "N_comov": len(nb),
                "S_h75": n_mac,
            }
            rows.append(row)
            print(f"t={idx} pass={npass} divB={row['divB_med']:.4f} dB={row['dB_med_nT']:.3f}/{row['dB_p95_nT']:.2f}nT "
                  f"Phi={row['phi_iso_MWb']:.4f} N_comov={row['N_comov']} S(0.75)={row['S_h75']}", flush=True)
    return rows


def run_reconnection_qsl_diagnostics(snaps_dir):
    """Module 4: Active reconnection & QSL diagnostics (J_y, dv_z/dz, J.E', E'_y, finite-arclength
    squashing factor Q) along X_S, O, and X_N across Events A, B, and C.
    """
    def zA(t, zh):
        zc = 1.4 + 0.045 * (t - 1056.0)
        return zc, max(0.5, zc - zh), zc + zh
    def zB(t, zh):
        zc = 0.7 - 0.052 * (t - 1092.0)
        return zc, zc - zh, zc + zh
    def zC(t, zh):
        zc = 0.3 - 0.015 * (t - 1180.0)
        return zc, zc - zh, zc + zh

    specs = [
        ("EventA", [1054, 1058, 1062, 1066, 1070, 1072], (-3.5, 3.5), zA, 1.5, 1.0),
        ("EventB", [1114, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None),
        ("EventC", [1194, 1198, 1204], (-2.5, 4.0), zC, 1.6, None),
    ]
    out = {}
    print("\n=== MODULE 4: Active Reconnection & QSL Diagnostics (J_y, dvz/dz, J.E', Q) ===", flush=True)
    for ev, idxs, yr, zf, zh, zomin in specs:
        ev_rows = []
        for idx in idxs:
            fp = snaps_dir / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            m = g["meta"]
            h = m["h"]
            nx, ny, nz = g["fr"].shape
            xs = (m["x0"] + np.arange(nx) * h) / RE
            ys = (m["y0"] + np.arange(ny) * h) / RE
            zs = (m["z0"] + np.arange(nz) * h) / RE
            zc, z_lo, z_hi = zf(t, zh)
            mp = mp_profile_extended(g, yr, (z_lo - 2.0, z_hi + 2.0))
            zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
            rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob)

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
            dvz_dz[:, :, 1:-1] = (g["V"][:, :, 2:, 2] - g["V"][:, :, :-2, 2]) * 1e3 / (2 * h) * 1e3  # mHz

            arr = rf["_arrays"]
            act = arr["dpsis"] > 0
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

            row = {"t": round(t, 2)}
            for lbl, x_a, z_a in [("XS", arr["x_xss"], arr["z_xss"]), ("O", arr["x_os"], arr["z_os"]), ("XN", arr["x_xns"], arr["z_xns"])]:
                jys, dvzs, jeps, eys, qs, ws = [], [], [], [], [], []
                for ir in np.flatnonzero(act):
                    xv, yv, zv = x_a[ir], arr["ys"][ir], z_a[ir]
                    if not (np.isfinite(xv) and np.isfinite(zv)):
                        continue
                    i = int(np.argmin(np.abs(xs - xv)))
                    j = int(np.argmin(np.abs(ys - yv)))
                    k = int(np.argmin(np.abs(zs - zv)))
                    if np.isfinite(Jy_nA[i, j, k]) and np.isfinite(dvz_dz[i, j, k]) and np.isfinite(JEp[i, j, k]):
                        jys.append(Jy_nA[i, j, k])
                        dvzs.append(dvz_dz[i, j, k])
                        jeps.append(JEp[i, j, k])
                        eys.append(Ep[i, j, k, 1] * 1e3)
                        ws.append(w[ir])
                        if ir % 4 == 0:
                            qs.append(local_Q(xv, yv, zv))
                ws = np.array(ws)
                ws = ws / (np.sum(ws) + 1e-30)
                row[lbl] = {
                    "Jy_nA_m2": round(float(np.sum(ws * jys)), 1) if len(ws) else None,
                    "dvz_dz_mHz": round(float(np.sum(ws * dvzs)), 1) if len(ws) else None,
                    "JEp_pW_m3": round(float(np.sum(ws * jeps)), 1) if len(ws) else None,
                    "Epy_mV_m": round(float(np.sum(ws * eys)), 2) if len(ws) else None,
                    "med_Q": round(float(np.median(qs)), 1) if len(qs) else None,
                }
            ev_rows.append(row)
            print(f"[{ev} t={idx}] XS={row['XS']} | O={row['O']} | XN={row['XN']}", flush=True)
        out[ev] = ev_rows
    return out


def make_deep_checks_figure(res, out_png):
    """3-panel publication summary of Table 6:
    (a) Exact 3D Stokes' theorem flux-rate closure across Events A, B, C;
    (b) Full 3D RK4 cross-sectional FTE connectivity census;
    (c) Local non-ideal dissipation J.E' and squashing factor Q along X_S, O, and X_N.
    """
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4))

    # Panel A: 3D Stokes closure
    ax = axes[0]
    ev_keys = [("EventA_orig", "Event A\n(1062–1072 s)"), ("EventB", "Event B\n(1126–1138 s)"), ("EventC", "Event C\n(1194–1204 s)")]
    dphi3d, v2s, v3s, v3n = [], [], [], []
    for k, _ in ev_keys:
        rows = res["stokes_3d_audit"][k]
        dt = rows[-1]["t"] - rows[0]["t"]
        dphi3d.append((rows[-1]["PhiS_3D_MWb"] - rows[0]["PhiS_3D_MWb"]) / dt * 1e3)
        v2s.append(np.mean([r["South"]["V_2D_kV"] for r in rows]))
        v3s.append(np.mean([r["South"]["V_3D_total_kV"] for r in rows]))
        v3n.append(np.mean([r["North"]["V_3D_total_kV"] for r in rows]))
    x = np.arange(len(ev_keys))
    w = 0.20
    ax.bar(x - 1.5 * w, dphi3d, w, color="#222222", label=r"$d\Phi_{S,3\mathrm{D}}/dt$")
    ax.bar(x - 0.5 * w, v2s, w, color="#6baed6", label=r"$V_{2\mathrm{D},S}$ ($V_{X,S}-V_O$)")
    ax.bar(x + 0.5 * w, v3s, w, color="#08519c", label=r"$V_{3\mathrm{D},S}$ (exact Stokes)")
    ax.bar(x + 1.5 * w, v3n, w, color="#74c476", label=r"$V_{3\mathrm{D},N}$ (North Stokes)")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in ev_keys], fontsize=8.5)
    ax.set_ylabel("Rate / Voltage [kV]")
    ax.set_title("(a) Exact 3D Stokes Flux Closure", fontsize=10, fontweight="bold")
    ax.set_ylim(0, 44)
    ax.legend(loc="upper right", fontsize=7.3, framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: 3D RK4 cross-sectional connectivity
    ax = axes[1]
    sel = [
        ("EventA", 1062, "A\n1062"), ("EventA", 1072, "A\n1072"), ("EventA", 1076, "A\n1076"),
        ("EventB", 1126, "B\n1126"), ("EventB", 1138, "B\n1138"),
        ("EventC", 1194, "C\n1194"), ("EventC", 1198, "C\n1198"), ("EventC", 1204, "C\n1204"),
    ]
    cats = [("openS", "#1f77b4", "Open-South"), ("trapped", "#9467bd", "Helical trapped"),
            ("closed", "#2ca02c", "Closed"), ("IMF", "#ff7f0e", "IMF/detached"), ("openN", "#d62728", "Open-North")]
    xb = np.arange(len(sel))
    bot = np.zeros(len(sel))
    for ck, col, clbl in cats:
        vals = []
        for ek, tt, _ in sel:
            r = [q for q in res["fte_3d_flux_census"][ek] if int(round(q["t"])) == tt][0]
            vals.append(r["rk4_cnt_pct"][ck])
        vals = np.array(vals)
        ax.bar(xb, vals, 0.68, bottom=bot, color=col, label=clbl)
        bot += vals
    ax.set_xticks(xb)
    ax.set_xticklabels([s[2] for s in sel], fontsize=8)
    ax.set_ylabel("FTE Cross-Section Cells [%]")
    ax.set_ylim(0, 118)
    ax.set_title("(b) 3D RK4 FTE Cross-Section Topology", fontsize=10, fontweight="bold")
    ax.legend(loc="upper center", ncol=3, fontsize=6.8, framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Active reconnection J.E' & QSL squashing factor Q
    ax = axes[2]
    q_specs = [("EventA", [1062, 1066, 1070, 1072], "Event A"),
               ("EventB", [1126, 1132, 1138], "Event B"),
               ("EventC", [1194, 1198, 1204], "Event C")]
    xq = np.arange(len(q_specs))
    wq = 0.25
    colors = {"XS": "#1f77b4", "O": "#7f7f7f", "XN": "#2ca02c"}
    labels = {"XS": r"$X_S$ (island-bounding in A,B)", "O": r"O-line $O$", "XN": r"$X_N$ (4-dom sep in A; $3\,R_E$ in B)"}
    for idx_l, lbl in enumerate(["XS", "O", "XN"]):
        q_vals = []
        jep_vals = []
        for ek, ts, _ in q_specs:
            rows = [r for r in res["reconnection_qsl_diagnostics"][ek] if int(round(r["t"])) in ts]
            q_vals.append(np.mean([r[lbl]["med_Q"] for r in rows]))
            jep_vals.append(np.mean([r[lbl]["JEp_pW_m3"] for r in rows]))
        bars = ax.bar(xq + (idx_l - 1) * wq, q_vals, wq, color=colors[lbl], label=labels[lbl])
        for b, jv in zip(bars, jep_vals):
            ax.text(b.get_x() + b.get_width() / 2.0, b.get_height() + 5, f"{jv:.0f}",
                    ha="center", va="bottom", fontsize=7.0, color="#222222", fontweight="bold")
    ax.set_xticks(xq)
    ax.set_xticklabels([s[2] for s in q_specs], fontsize=8.5)
    ax.set_ylabel("Median local squashing factor $Q$")
    ax.set_ylim(0, 295)
    ax.set_title(r"(c) QSL $Q$ (bars) & $\mathbf{J}\cdot\mathbf{E}'$ [pW/m$^3$] (labels)", fontsize=9.8, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.3, framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_png}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "deep_3d_and_sor_checks.json")
    ap.add_argument("--fig", type=Path, default=Path(__file__).parent / "fig_3d_stokes_and_qsl.png")
    args = ap.parse_args()

    res = {
        "sor_convergence_eventA": run_sor_convergence(args.snaps),
        "sor_multipass_eventA": run_multipass_sor(args.snaps),
        "stokes_3d_audit": run_stokes_3d_audit(args.snaps),
        "fte_3d_flux_census": run_3d_fte_flux_census(args.snaps),
        "reconnection_qsl_diagnostics": run_reconnection_qsl_diagnostics(args.snaps),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2))
    print(f"\nWrote {args.out}")
    make_deep_checks_figure(res, args.fig)


if __name__ == "__main__":
    main()
