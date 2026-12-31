#!/usr/bin/env python3
"""Deep physical diagnostics for two-X-line FTE reconnection (PC-004825):
1. Generalized Ohm's-law decomposition along X_N, O, and X_S:
   E_y = -(v_i x B)_y + (J x B)_y / (n_i e) + E_res,y
   quantifying ideal motional, Hall, and non-Hall (electron-pressure / resistive /
   numerical) contributions to V_O, V_XN, V_XS, and X-minus-O voltages.
2. Time-dependent 3D Lagrangian proton-parcel back-tracing (dx/dt = v_i(x, t)
   backward at 1 s cadence with 0.25 s RK2 substeps) from the growing FTE cores
   (vg_fluxrope > 2) of Event A (1062, 1068 s -> 1052 s) and Event B
   (1126, 1132 s -> 1114 s), quantifying plasma origin domains (magnetosheath IMF,
   open-South, closed) and northern-vs-southern side of entry relative to O, X_N, X_S.
3. Slice-by-slice y-resolved spatial census of Delta_psi_N(y) > Delta_psi_S(y)
   and [E_y(X_N)-E_y(O)] > [E_y(X_S)-E_y(O)] across core (|y| <= 1.5 R_E) vs flanks,
   verifying whether early X_N dominance is global across the FTE span.
4. Curved boundary-normal (B_L = 0, LMN) magnetopause cross-check on a fitted dayside
   paraboloid x = x0 - a_y y^2 - a_z z^2, testing whether the GSM B_z = 0 flux hierarchy,
   early X_N voltage dominance, crossover timing, and 4-domain separator lock survive
   curved-surface B_n ds_z and E_M ds_y coordinates at high latitude and on the flanks.
5. Cassak-Shay (2007) normalized asymmetric reconnection rate R_CS = E'_y / (B_eff v_A,asym)
   at X_N vs X_S and exact minimum-L2 Helmholtz-Hodge (divB -> ~2e-14) two-X-line budget
   cross-check.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_flux_and_separators import (
    connectivity_around_line,
    locate_global_4domain_separator,
    mp_profile_extended,
    two_sided_rope_flux,
)
from two_xline_reconnection_audit import zA, zB, zC
from independent_topo_checks import exact_min_l2_divB_project

RE = topo3d.RE
MU0 = 4.0 * np.pi * 1e-7
QE = 1.602176634e-19
MP = 1.67262192369e-27


def run_ohms_law_audit(snaps_dir):
    """Module 1: Generalized Ohm's-law decomposition along X_N, O, and X_S."""
    specs = [
        ("EventA_cr5", [1054, 1058, 1060, 1062, 1064, 1068, 1072, 1076], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr8", [1102, 1110, 1114, 1120, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventC_cr3", [1184, 1190, 1192, 1196, 1200, 1204], (-2.5, 4.0), zC, 1.6, None, 3.0),
    ]
    out = {}
    print("=== MODULE 1: Generalized Ohm's-Law Decomposition (E_y, E'_y, Hall, Residual) ===", flush=True)
    for lbl, idxs, yr, zf, zh, zomin, cr in specs:
        rows = []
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
            ys_g = (m["y0"] + np.arange(ny) * h) / RE
            zs_g = (m["z0"] + np.arange(nz) * h) / RE

            # Compute SI fields on ref=3 grid
            B = g["B"] * 1e-9       # T
            E = g["E"] * 1e-3       # V/m
            V = g["V"] * 1e3        # m/s
            n = g["rho"] * 1e6      # m^-3
            Jx = np.full((nx, ny, nz), np.nan)
            Jz = np.full((nx, ny, nz), np.nan)
            Jx[1:-1, 1:-1, 1:-1] = ((B[1:-1, 2:, 1:-1, 2] - B[1:-1, :-2, 1:-1, 2])
                                    - (B[1:-1, 1:-1, 2:, 1] - B[1:-1, 1:-1, :-2, 1])) / (2.0 * h * MU0)
            Jz[1:-1, 1:-1, 1:-1] = ((B[2:, 1:-1, 1:-1, 1] - B[:-2, 1:-1, 1:-1, 1])
                                    - (B[1:-1, 2:, 1:-1, 0] - B[1:-1, :-2, 1:-1, 0])) / (2.0 * h * MU0)
            # All in mV/m:
            Ey_mVm = g["E"][..., 1]
            Eideal_y = -(V[..., 2] * B[..., 0] - V[..., 0] * B[..., 2]) * 1e3
            Ep_y = Ey_mVm - Eideal_y
            # (J x B)_y = Jz*Bx - Jx*Bz
            Ehall_y = (Jz * B[..., 0] - Jx * B[..., 2]) / np.where(n > 1e3, n * QE, np.nan) * 1e3
            Eres_y = Ep_y - Ehall_y

            zc, z_lo, z_hi = zf(t, zh)
            zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
            mp = mp_profile_extended(g, yr, (-6.5, 6.5))
            rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            arr = rf["_arrays"]
            act = arr["dpsis"] > 0
            fac = h * 1e-6  # mV/m * m * 1e-6 = kV

            def sample_curve(x_a, z_a):
                ey_l, eid_l, ep_l, eh_l, er_l = [], [], [], [], []
                eid_sh_l, eid_ms_l = [], []
                vz_l, dvz_l = [], []
                dz_jet_k = max(1, int(round(0.5 * RE / h)))
                for ir in np.flatnonzero(act):
                    xv, yv, zv = x_a[ir], arr["ys"][ir], z_a[ir]
                    if not (np.isfinite(xv) and np.isfinite(zv)):
                        continue
                    # Linear interpolation in x across the exact B_z=0 crossing at (j, k)
                    j = int(np.argmin(np.abs(ys_g - yv)))
                    k = int(np.argmin(np.abs(zs_g - zv)))
                    fx = (xv * RE - m["x0"]) / h
                    i0 = int(np.floor(fx))
                    if not (2 <= i0 < nx - 3):
                        continue
                    a = fx - i0
                    def lin(field, ii=i0, kk=k):
                        v0, v1 = field[ii, j, kk], field[ii + 1, j, kk]
                        if np.isfinite(v0) and np.isfinite(v1):
                            return v0 * (1.0 - a) + v1 * a
                        return np.nan
                    ey_l.append(lin(Ey_mVm))
                    eid_l.append(lin(Eideal_y))
                    ep_l.append(lin(Ep_y))
                    eh_l.append(lin(Ehall_y))
                    er_l.append(lin(Eres_y))
                    eid_sh_l.append(lin(Eideal_y, ii=i0 + 1))
                    eid_ms_l.append(lin(Eideal_y, ii=i0 - 1))
                    vz_c = lin(g["V"][..., 2])
                    vz_l.append(vz_c)
                    if dz_jet_k <= k < nz - dz_jet_k:
                        vz_n = lin(g["V"][..., 2], kk=k + dz_jet_k)
                        vz_s = lin(g["V"][..., 2], kk=k - dz_jet_k)
                        if np.isfinite(vz_n) and np.isfinite(vz_s):
                            dvz_l.append(vz_n - vz_s)
                def pack(vals):
                    a = np.array(vals, dtype=float)
                    ok = np.isfinite(a)
                    return {
                        "mean_mVm": round(float(np.mean(a[ok])), 3) if np.any(ok) else None,
                        "V_kV": round(float(np.sum(a[ok]) * fac), 2) if np.any(ok) else 0.0,
                    }
                def pack_v(vals):
                    a = np.array(vals, dtype=float)
                    ok = np.isfinite(a)
                    return round(float(np.mean(a[ok])), 1) if np.any(ok) else None
                return {
                    "Ey": pack(ey_l), "E_ideal": pack(eid_l), "E_nonideal": pack(ep_l),
                    "E_hall": pack(eh_l), "E_res_nonHall": pack(er_l),
                    "E_ideal_sheath_p1cell": pack(eid_sh_l),
                    "E_ideal_msph_m1cell": pack(eid_ms_l),
                    "mean_vz_kms": pack_v(vz_l),
                    "mean_dvz_jet_pm0p5RE_kms": pack_v(dvz_l),
                }

            rec = {
                "t": round(t, 2), "n_act_y": int(np.sum(act)),
                "XS": sample_curve(arr["x_xss"], arr["z_xss"]),
                "O": sample_curve(arr["x_os"], arr["z_os"]),
                "XN": sample_curve(arr["x_xns"], arr["z_xns"]),
            }
            # Differences XN - O and XS - O by term (kV)
            for side in ("XN", "XS"):
                rec[f"{side}_minus_O_kV"] = {
                    k: round(rec[side][k]["V_kV"] - rec["O"][k]["V_kV"], 2)
                    for k in ("Ey", "E_ideal", "E_nonideal", "E_hall", "E_res_nonHall")
                }
            rows.append(rec)
            print(f"  [{lbl} t={idx}] O: Ey={rec['O']['Ey']['V_kV']:4.1f} (id={rec['O']['E_ideal']['V_kV']:+4.1f}, Hall={rec['O']['E_hall']['V_kV']:+5.1f}, res={rec['O']['E_res_nonHall']['V_kV']:+5.1f}, sh+1={rec['O']['E_ideal_sheath_p1cell']['V_kV']:+5.1f}, dvz={rec['O']['mean_dvz_jet_pm0p5RE_kms']}) | "
                  f"XN-O: Ey={rec['XN_minus_O_kV']['Ey']:+5.1f} (Hall={rec['XN_minus_O_kV']['E_hall']:+5.1f}, res={rec['XN_minus_O_kV']['E_res_nonHall']:+5.1f}, dvz={rec['XN']['mean_dvz_jet_pm0p5RE_kms']}) | "
                  f"XS-O: Ey={rec['XS_minus_O_kV']['Ey']:+5.1f} (Hall={rec['XS_minus_O_kV']['E_hall']:+5.1f}, res={rec['XS_minus_O_kV']['E_res_nonHall']:+5.1f}, dvz={rec['XS']['mean_dvz_jet_pm0p5RE_kms']})", flush=True)
        out[lbl] = rows
    return out


def interp_vec3_batch(arr, x0, y0, z0, h, pos_m):
    """Vectorized trilinear interpolation of 3D vector field (nx, ny, nz, 3) at (N, 3) points."""
    fx = (pos_m[:, 0] - x0) / h
    fy = (pos_m[:, 1] - y0) / h
    fz = (pos_m[:, 2] - z0) / h
    nx, ny, nz, _ = arr.shape
    i = np.floor(fx).astype(np.int64)
    j = np.floor(fy).astype(np.int64)
    k = np.floor(fz).astype(np.int64)
    ok = (i >= 0) & (i < nx - 1) & (j >= 0) & (j < ny - 1) & (k >= 0) & (k < nz - 1)
    out = np.full((len(pos_m), 3), np.nan, dtype=np.float64)
    if not np.any(ok):
        return out
    ii, jj, kk = i[ok], j[ok], k[ok]
    u = (fx[ok] - ii)[:, None]
    v = (fy[ok] - jj)[:, None]
    w = (fz[ok] - kk)[:, None]
    c00 = arr[ii, jj, kk] * (1.0 - u) + arr[ii + 1, jj, kk] * u
    c10 = arr[ii, jj + 1, kk] * (1.0 - u) + arr[ii + 1, jj + 1, kk] * u
    c01 = arr[ii, jj, kk + 1] * (1.0 - u) + arr[ii + 1, jj, kk + 1] * u
    c11 = arr[ii, jj + 1, kk + 1] * (1.0 - u) + arr[ii + 1, jj + 1, kk + 1] * u
    c0 = c00 * (1.0 - v) + c10 * v
    c1 = c01 * (1.0 - v) + c11 * v
    out[ok] = c0 * (1.0 - w) + c1 * w
    return out


def run_lagrangian_backtracing(snaps_dir):
    """Module 2: Time-dependent 3D Lagrangian proton-parcel back-tracing at 1 s cadence."""
    configs = [
        ("EventA_seed1062_to_1052", list(range(1052, 1063)), (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventA_seed1068_to_1052", list(range(1052, 1069)), (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_seed1126_to_1114", list(range(1114, 1127)), (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventB_seed1132_to_1114", list(range(1114, 1133)), (-3.5, 4.0), zB, 1.6, None, 8.0),
    ]
    # Cache loaded ref=3 grids (V in m/s, cn, fr, meta, x_MP, z_O, z_XN, z_XS)
    needed = sorted({i for _, idxs, *_ in configs for i in idxs})
    cache = {}
    print(f"\n=== MODULE 2: 3D Time-Dependent Lagrangian Proton Back-Tracing ({len(needed)} snaps) ===", flush=True)
    for idx in needed:
        d = np.load(snaps_dir / f"fha_{idx:04d}.npz")
        g = topo3d.build_ref3_grid(d)
        h = g["meta"]["h"]
        B_T = g["B"] * 1e-9
        n_m3 = g["rho"] * 1e6
        J = np.zeros_like(B_T)
        J[1:-1, 1:-1, 1:-1, 0] = ((B_T[1:-1, 2:, 1:-1, 2] - B_T[1:-1, :-2, 1:-1, 2])
                                  - (B_T[1:-1, 1:-1, 2:, 1] - B_T[1:-1, 1:-1, :-2, 1])) / (2.0 * h * MU0)
        J[1:-1, 1:-1, 1:-1, 1] = ((B_T[1:-1, 1:-1, 2:, 0] - B_T[1:-1, 1:-1, :-2, 0])
                                  - (B_T[2:, 1:-1, 1:-1, 2] - B_T[:-2, 1:-1, 1:-1, 2])) / (2.0 * h * MU0)
        J[1:-1, 1:-1, 1:-1, 2] = ((B_T[2:, 1:-1, 1:-1, 1] - B_T[:-2, 1:-1, 1:-1, 1])
                                  - (B_T[1:-1, 2:, 1:-1, 0] - B_T[1:-1, :-2, 1:-1, 0])) / (2.0 * h * MU0)
        # Electron bulk velocity v_e = v_i - J / (n e); safeguard vacuum cells (n < 0.05 cm^-3 = 5e4 m^-3)
        hall_dv = np.where(n_m3[..., None] > 5e4, J / (np.maximum(n_m3[..., None], 5e4) * QE), 0.0)
        Ve_ms = g["V"] * 1e3 - np.clip(hall_dv, -1.5e6, 1.5e6)
        cache[idx] = {
            "t": float(d["time"]),
            "V_ms": (g["V"] * 1e3).astype(np.float32),
            "Ve_ms": Ve_ms.astype(np.float32),
            "cn": g["cn"],
            "fr": g["fr"].astype(np.float32),
            "B": g["B"].astype(np.float32),
            "meta": g["meta"],
        }

    out = {}
    for name, idxs, yr, zf, zh, zomin, cr in configs:
        t_start_idx, t_seed_idx = idxs[0], idxs[-1]
        # Precompute z_O, z_XN, z_XS at each frame along the interval
        z_tracks = {}
        for idx in idxs:
            c = cache[idx]
            g_tmp = {"B": c["B"], "fr": c["fr"], "cn": c["cn"], "meta": c["meta"]}
            zc, z_lo, z_hi = zf(c["t"], zh)
            zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
            mp = mp_profile_extended(g_tmp, yr, (-6.5, 6.5))
            rf = two_sided_rope_flux(mp, c["meta"]["h"], zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            z_tracks[idx] = {
                "zO": rf["z_O_wt"], "zXN": rf["z_XN_wt"], "zXS": rf["z_XS_wt"],
                "mp_ys": mp["ys"], "mp_zs": mp["zs"], "mp_xmp": mp["xmp"],
            }

        # Seed parcels at ALL ref=3 cells with fr > 2.0 inside the FTE comoving box at t_seed_idx
        cs = cache[t_seed_idx]
        m = cs["meta"]
        h = m["h"]
        nx, ny, nz = cs["fr"].shape
        xs = (m["x0"] + np.arange(nx) * h) / RE
        ys = (m["y0"] + np.arange(ny) * h) / RE
        zs = (m["z0"] + np.arange(nz) * h) / RE
        zc_s, z_lo_s, z_hi_s = zf(cs["t"], zh)
        if zomin is not None:
            z_lo_s = max(zomin, z_lo_s)

        seeds = []
        seed_fr = []
        for i in range(nx):
            for j in range(ny):
                if not (yr[0] <= ys[j] <= yr[1]):
                    continue
                for k in range(nz):
                    if not (z_lo_s <= zs[k] <= z_hi_s):
                        continue
                    if np.isfinite(cs["fr"][i, j, k]) and cs["fr"][i, j, k] > 2.0:
                        seeds.append([xs[i] * RE, ys[j] * RE, zs[k] * RE])
                        seed_fr.append(float(cs["fr"][i, j, k]))
        seeds_arr = np.array(seeds, dtype=np.float64)
        seed_fr = np.array(seed_fr, dtype=np.float64)

        # Vectorized RK2 back-advection (4 substeps/sec, dt=0.25 s) for BOTH v_i and v_e.
        n_sub = 4
        n_tot = len(seeds_arr)

        def trace_species(vel_key):
            p = seeds_arr.copy()
            alive = np.ones(n_tot, dtype=bool)
            min_dz_XN = np.full(n_tot, 1e9, dtype=np.float64)
            min_dz_XS = np.full(n_tot, 1e9, dtype=np.float64)
            for step_i in range(len(idxs) - 1, 0, -1):
                i_hi, i_lo = idxs[step_i], idxs[step_i - 1]
                c_hi, c_lo = cache[i_hi], cache[i_lo]
                dt_full = c_hi["t"] - c_lo["t"]
                dt = dt_full / n_sub
                m_hi, m_lo = c_hi["meta"], c_lo["meta"]
                for s in range(n_sub):
                    idx_a = np.flatnonzero(alive)
                    if len(idx_a) == 0:
                        break
                    a0 = s / n_sub
                    a_mid = (s + 0.5) / n_sub
                    pa = p[idx_a]
                    v_hi0 = interp_vec3_batch(c_hi[vel_key], m_hi["x0"], m_hi["y0"], m_hi["z0"], m_hi["h"], pa)
                    v_lo0 = interp_vec3_batch(c_lo[vel_key], m_lo["x0"], m_lo["y0"], m_lo["z0"], m_lo["h"], pa)
                    v0 = (1.0 - a0) * v_hi0 + a0 * v_lo0
                    ok0 = np.all(np.isfinite(v0), axis=1)
                    p_mid = pa - 0.5 * dt * np.where(ok0[:, None], v0, 0.0)
                    v_hi1 = interp_vec3_batch(c_hi[vel_key], m_hi["x0"], m_hi["y0"], m_hi["z0"], m_hi["h"], p_mid)
                    v_lo1 = interp_vec3_batch(c_lo[vel_key], m_lo["x0"], m_lo["y0"], m_lo["z0"], m_lo["h"], p_mid)
                    vm = (1.0 - a_mid) * v_hi1 + a_mid * v_lo1
                    ok1 = ok0 & np.all(np.isfinite(vm), axis=1)
                    alive[idx_a[~ok1]] = False
                    good = idx_a[ok1]
                    p[good] = pa[ok1] - dt * vm[ok1]
                zt = z_tracks[i_lo]
                pz_re = p[alive, 2] / RE
                if np.isfinite(zt["zXN"]):
                    min_dz_XN[alive] = np.minimum(min_dz_XN[alive], np.abs(pz_re - zt["zXN"]))
                if np.isfinite(zt["zXS"]):
                    min_dz_XS[alive] = np.minimum(min_dz_XS[alive], np.abs(pz_re - zt["zXS"]))

            def summarize_mask(mask):
                idx_v = np.flatnonzero(alive & mask)
                n_valid = int(len(idx_v))
                orig_cn = {0: 0, 1: 0, 2: 0, 3: 0, -1: 0}
                orig_z_rel_O = {"north_of_O": 0, "south_of_O": 0, "north_of_XN": 0, "between_O_XN": 0, "between_XS_O": 0, "south_of_XS": 0}
                orig_x_side = {"magnetosheath_gt0p3RE": 0, "mp_layer_pm0p3RE": 0, "magnetosphere_ltm0p3RE": 0}
                pass_near_XN = int(np.sum(min_dz_XN[idx_v] <= 0.5))
                pass_near_XS = int(np.sum(min_dz_XS[idx_v] <= 0.5))
                closer_XN = int(np.sum(min_dz_XN[idx_v] < min_dz_XS[idx_v]))
                c0 = cache[t_start_idx]
                m0 = c0["meta"]
                zt0 = z_tracks[t_start_idx]
                for q in idx_v:
                    pq = p[q]
                    ii = int(round((pq[0] - m0["x0"]) / m0["h"]))
                    jj = int(round((pq[1] - m0["y0"]) / m0["h"]))
                    kk = int(round((pq[2] - m0["z0"]) / m0["h"]))
                    if 0 <= ii < c0["cn"].shape[0] and 0 <= jj < c0["cn"].shape[1] and 0 <= kk < c0["cn"].shape[2]:
                        code = int(c0["cn"][ii, jj, kk])
                        orig_cn[code if code in (0, 1, 2, 3) else -1] += 1
                    else:
                        orig_cn[-1] += 1
                    z0_re, x0_re, y0_re = pq[2] / RE, pq[0] / RE, pq[1] / RE
                    if z0_re >= zt0["zO"]:
                        orig_z_rel_O["north_of_O"] += 1
                    else:
                        orig_z_rel_O["south_of_O"] += 1
                    if np.isfinite(zt0["zXN"]) and z0_re >= zt0["zXN"]:
                        orig_z_rel_O["north_of_XN"] += 1
                    elif z0_re >= zt0["zO"]:
                        orig_z_rel_O["between_O_XN"] += 1
                    elif np.isfinite(zt0["zXS"]) and z0_re >= zt0["zXS"]:
                        orig_z_rel_O["between_XS_O"] += 1
                    else:
                        orig_z_rel_O["south_of_XS"] += 1
                    iy_m = int(np.argmin(np.abs(zt0["mp_ys"] - y0_re)))
                    iz_m = int(np.argmin(np.abs(zt0["mp_zs"] - z0_re)))
                    xmp0 = zt0["mp_xmp"][iy_m, iz_m]
                    if np.isfinite(xmp0):
                        if x0_re > xmp0 + 0.3:
                            orig_x_side["magnetosheath_gt0p3RE"] += 1
                        elif x0_re < xmp0 - 0.3:
                            orig_x_side["magnetosphere_ltm0p3RE"] += 1
                        else:
                            orig_x_side["mp_layer_pm0p3RE"] += 1

                def pct_dict(dct, denom):
                    return {str(k): round(100.0 * v / max(1, denom), 1) for k, v in dct.items()}

                dz_net = (seeds_arr[idx_v, 2] - p[idx_v, 2]) / RE if n_valid else np.array([])
                dx_net = (seeds_arr[idx_v, 0] - p[idx_v, 0]) / RE if n_valid else np.array([])
                return {
                    "t_seed": round(cache[t_seed_idx]["t"], 2),
                    "t_origin": round(cache[t_start_idx]["t"], 2),
                    "zO_origin_RE": round(float(z_tracks[t_start_idx]["zO"]), 2),
                    "zO_seed_RE": round(float(z_tracks[t_seed_idx]["zO"]), 2),
                    "dzO_island_RE": round(float(z_tracks[t_seed_idx]["zO"] - z_tracks[t_start_idx]["zO"]), 2),
                    "n_seeded": int(np.sum(mask)),
                    "n_tracked_in_ref3": n_valid,
                    "origin_cn_pct": pct_dict(orig_cn, n_valid),
                    "origin_z_pct": pct_dict(orig_z_rel_O, n_valid),
                    "origin_x_side_pct": pct_dict(orig_x_side, sum(orig_x_side.values())),
                    "frac_passed_within_0p5RE_of_XN_pct": round(100.0 * pass_near_XN / max(1, n_valid), 1),
                    "frac_passed_within_0p5RE_of_XS_pct": round(100.0 * pass_near_XS / max(1, n_valid), 1),
                    "frac_closer_to_XN_than_XS_pct": round(100.0 * closer_XN / max(1, n_valid), 1),
                    "med_dz_RE": round(float(np.median(dz_net)), 2) if n_valid else None,
                    "med_dx_RE": round(float(np.median(dx_net)), 2) if n_valid else None,
                }

            res_all = summarize_mask(np.ones(n_tot, dtype=bool))
            res_core = summarize_mask(seed_fr > 4.0)
            res_all["core_fr_gt4"] = res_core
            return res_all

        s_ion = trace_species("V_ms")
        s_ele = trace_species("Ve_ms")
        out[name] = {"proton_vi": s_ion, "electron_ve": s_ele}
        for sp_lbl, sm in (("v_i", s_ion), ("v_e", s_ele)):
            print(f"  {name} [{sp_lbl}]: tracked={sm['n_tracked_in_ref3']}/{n_tot} | orig_cn%={sm['origin_cn_pct']} | "
                  f"N/S_of_O={sm['origin_z_pct']['north_of_O']}/{sm['origin_z_pct']['south_of_O']}% | "
                  f"x_side%={sm['origin_x_side_pct']} | nearXN={sm['frac_passed_within_0p5RE_of_XN_pct']}% nearXS={sm['frac_passed_within_0p5RE_of_XS_pct']}% "
                  f"closerXN={sm['frac_closer_to_XN_than_XS_pct']}% med_dz={sm['med_dz_RE']:+.2f} R_E", flush=True)
    return out


def run_y_resolved_census(snaps_dir):
    """Module 3: Slice-by-slice y-resolved spatial distribution of Delta_psi_N > Delta_psi_S
    and [E_y(X_N)-E_y(O)] > [E_y(X_S)-E_y(O)] across core (|y| <= 1.5 R_E) vs flanks.
    """
    specs = [
        ("EventA_cr5", [1054, 1058, 1060, 1061, 1064, 1065, 1068, 1072], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr3", [1114, 1120, 1125, 1129, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 3.0),
        ("EventB_cr8", [1114, 1120, 1125, 1129, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventC_cr3", [1184, 1190, 1192, 1196, 1200, 1204], (-2.5, 4.0), zC, 1.6, None, 3.0),
    ]
    out = {}
    print("\n=== MODULE 3: Slice-by-Slice y-Resolved X_N vs X_S Dominance Census ===", flush=True)
    for lbl, idxs, yr, zf, zh, zomin, cr in specs:
        rows = []
        for idx in idxs:
            fp = snaps_dir / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            h = g["meta"]["h"]
            zc, z_lo, z_hi = zf(t, zh)
            zob = (max(zomin, z_lo), z_hi) if zomin is not None else None
            mp = mp_profile_extended(g, yr, (-6.5, 6.5))
            ys, zs, bx, ey = mp["ys"], mp["zs"], mp["bx"], mp["ey"]
            dz_m = np.diff(zs) * RE
            c_rad = int(round(cr * RE / h))

            dE_N, dE_S, dpsi_N, dpsi_S, y_act = [], [], [], [], []
            for r in range(len(ys)):
                b = bx[r]
                ok = np.isfinite(b)
                if np.sum(ok) < 6:
                    continue
                bf = np.where(ok, b, 0.0)
                psi = np.zeros(len(zs))
                psi[1:] = np.cumsum(0.5 * (bf[:-1] + bf[1:]) * 1e-9 * dz_m)
                best_prom = 0.0
                bio = bln = brn = -1
                for c in range(1, len(zs) - 1):
                    if abs(zs[c] - zc) > zh:
                        continue
                    if zob is not None and not (zob[0] <= zs[c] <= zob[1]):
                        continue
                    if not (ok[c - 1] and ok[c] and ok[c + 1]):
                        continue
                    if psi[c] <= psi[c - 1] and psi[c] <= psi[c + 1]:
                        s_lo = max(0, c - c_rad)
                        n_hi = min(len(zs) - 1, c + c_rad)
                        im_s = s_lo + int(np.argmax(psi[s_lo:c + 1]))
                        im_n = c + int(np.argmax(psi[c:n_hi + 1]))
                        prom = min(psi[im_s] - psi[c], psi[im_n] - psi[c])
                        if prom > best_prom:
                            best_prom = prom
                            bio, bln, brn = c, im_n, im_s
                if bio >= 0 and best_prom > 0 and np.isfinite(ey[r, bio]) and np.isfinite(ey[r, bln]) and np.isfinite(ey[r, brn]):
                    dpsi_N.append(psi[bln] - psi[bio])
                    dpsi_S.append(psi[brn] - psi[bio])
                    dE_N.append(ey[r, bln] - ey[r, bio])
                    dE_S.append(ey[r, brn] - ey[r, bio])
                    y_act.append(ys[r])

            dpsi_N = np.array(dpsi_N); dpsi_S = np.array(dpsi_S)
            dE_N = np.array(dE_N); dE_S = np.array(dE_S); y_act = np.array(y_act)
            core = np.abs(y_act) <= 1.5
            flank = ~core
            def fgt(a, b, m):
                return round(float(np.mean(a[m] > b[m])), 3) if np.any(m) else None
            def med_m(a, m):
                return round(float(np.median(a[m])), 3) if np.any(m) else None
            row = {
                "t": round(t, 2), "n_act": int(len(y_act)),
                "frac_psiN_gt_psiS_all": fgt(dpsi_N, dpsi_S, np.ones(len(y_act), dtype=bool)),
                "med_ratio_psiN_over_psiS": round(float(np.median(dpsi_N / np.maximum(dpsi_S, 1e-12))), 2) if len(y_act) else None,
                "frac_dEN_gt_dES_all": fgt(dE_N, dE_S, np.ones(len(y_act), dtype=bool)),
                "frac_dEN_gt_dES_core": fgt(dE_N, dE_S, core),
                "frac_dEN_gt_dES_flank": fgt(dE_N, dE_S, flank),
                "med_dEN_core_mVm": med_m(dE_N, core),
                "med_dES_core_mVm": med_m(dE_S, core),
                "med_dEN_flank_mVm": med_m(dE_N, flank),
                "med_dES_flank_mVm": med_m(dE_S, flank),
            }
            rows.append(row)
            print(f"  [{lbl} t={idx}] n={row['n_act']:2d} | psiN>psiS={row['frac_psiN_gt_psiS_all']:.2f} (med ratio={row['med_ratio_psiN_over_psiS']:4.1f}x) | "
                  f"dEN>dES: all={row['frac_dEN_gt_dES_all']:.2f}, core={row['frac_dEN_gt_dES_core']}, flank={row['frac_dEN_gt_dES_flank']}", flush=True)
        out[lbl] = rows
    return out


def run_lmn_crosscheck(snaps_dir):
    """Module 4: Curved boundary-normal (B_L = 0, LMN) magnetopause cross-check vs GSM B_z = 0.
    Fits a smooth dayside paraboloid x = x0 - a_y y^2 - a_z z^2 to the dayside magnetopause,
    constructs the right-handed boundary-normal (L, M, n) triad, locates the curved B_L = 0
    surface, and evaluates curved arc-length flux psi_LMN = int B_n ds_z and E_M ds_y voltages.
    """
    specs = [
        ("EventA_cr5", [1054, 1058, 1060, 1061, 1064, 1065, 1068, 1072], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr8", [1110, 1114, 1120, 1125, 1129, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventC_cr3", [1184, 1192, 1196, 1200, 1204], (-2.5, 4.0), zC, 1.6, None, 3.0),
    ]
    out = {}
    print("\n=== MODULE 4: Curved Boundary-Normal (B_L=0, LMN) vs GSM (B_z=0) Cross-Check ===", flush=True)
    for lbl, idxs, yr, zf, zh, zomin, cr in specs:
        rows = []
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
            ys_g = (m["y0"] + np.arange(ny) * h) / RE
            zs_g = (m["z0"] + np.arange(nz) * h) / RE

            mp0 = mp_profile_extended(g, (-4.0, 4.0), (-6.0, 6.0))
            YY, ZZ = np.meshgrid(mp0["ys"], mp0["zs"], indexing="ij")
            ok = np.isfinite(mp0["xmp"])
            A = np.column_stack([np.ones(int(ok.sum())), -(YY[ok] ** 2), -(ZZ[ok] ** 2)])
            x0_fit, ay, az = np.linalg.lstsq(A, mp0["xmp"][ok], rcond=None)[0]
            ay = max(0.0, float(ay))
            az = max(0.0, float(az))

            j_idx = np.where((ys_g >= yr[0]) & (ys_g <= yr[1]))[0]
            k_idx = np.where((zs_g >= -6.5) & (zs_g <= 6.5))[0]
            ys = ys_g[j_idx]
            zs = zs_g[k_idx]
            ny_s, nz_s = len(ys), len(zs)
            Y2, Z2 = np.meshgrid(ys, zs, indexing="ij")
            Nx = np.ones_like(Y2)
            Ny = 2.0 * ay * Y2
            Nz = 2.0 * az * Z2
            Nn = np.sqrt(Nx ** 2 + Ny ** 2 + Nz ** 2)
            nx_u, ny_u, nz_u = Nx / Nn, Ny / Nn, Nz / Nn
            Mn = np.sqrt(nx_u ** 2 + ny_u ** 2)
            mx_u, my_u = -ny_u / Mn, nx_u / Mn
            lx_u, ly_u, lz_u = -nz_u * my_u, nz_u * mx_u, nx_u * my_u - ny_u * mx_u

            xmp_L = np.full((ny_s, nz_s), np.nan)
            bn_L = np.full((ny_s, nz_s), np.nan)
            em_L = np.full((ny_s, nz_s), np.nan)
            ds_z_fac = np.sqrt(1.0 + (2.0 * az * Z2) ** 2)
            ds_y_fac = np.sqrt(1.0 + (2.0 * ay * Y2) ** 2)

            Bsub = g["B"][:, j_idx, :, :][:, :, k_idx, :]
            Esub = g["E"][:, j_idx, :, :][:, :, k_idx, :]
            BL = Bsub[..., 0] * lx_u[None, :, :] + Bsub[..., 1] * ly_u[None, :, :] + Bsub[..., 2] * lz_u[None, :, :]
            Bn = Bsub[..., 0] * nx_u[None, :, :] + Bsub[..., 1] * ny_u[None, :, :] + Bsub[..., 2] * nz_u[None, :, :]
            EM = Esub[..., 0] * mx_u[None, :, :] + Esub[..., 1] * my_u[None, :, :]

            for r in range(ny_s):
                for c in range(nz_s):
                    bl = BL[:, r, c]
                    for i in range(nx - 2, -1, -1):
                        if np.isfinite(bl[i]) and np.isfinite(bl[i + 1]) and bl[i] > 0.0 and bl[i + 1] <= 0.0:
                            a = bl[i] / (bl[i] - bl[i + 1])
                            xmp_L[r, c] = xs[i] * (1.0 - a) + xs[i + 1] * a
                            bn_L[r, c] = (Bn[i, r, c] * (1.0 - a) + Bn[i + 1, r, c] * a) * ds_z_fac[r, c]
                            em_L[r, c] = (EM[i, r, c] * (1.0 - a) + EM[i + 1, r, c] * a) * ds_y_fac[r, c]
                            break

            mp_lmn = {"ys": ys, "zs": zs, "xmp": xmp_L, "bx": bn_L, "ey": em_L, "ey_ni": em_L}
            mp_gsm = mp_profile_extended(g, yr, (-6.5, 6.5))
            zc, zlo, zhi = zf(t, zh)
            zob = (max(zomin, zlo), zhi) if zomin is not None else None
            rf_lmn = two_sided_rope_flux(mp_lmn, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            rf_gsm = two_sided_rope_flux(mp_gsm, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            z_sep4_map = locate_global_4domain_separator(g, mp_gsm)
            aL, aG = rf_lmn["_arrays"], rf_gsm["_arrays"]
            cnL_N = connectivity_around_line(g, aL["ys"], aL["x_xns"], aL["z_xns"], aL["dpsis"], z_sep4_map, mp_gsm["ys"])
            cnG_N = connectivity_around_line(g, aG["ys"], aG["x_xns"], aG["z_xns"], aG["dpsis"], z_sep4_map, mp_gsm["ys"])
            cnL_S = connectivity_around_line(g, aL["ys"], aL["x_xss"], aL["z_xss"], aL["dpsis"], z_sep4_map, mp_gsm["ys"])
            row = {
                "t": round(t, 2),
                "paraboloid_ay": round(ay, 4),
                "paraboloid_az": round(az, 4),
                "gsm_phi_N_MWb": round(rf_gsm["phi_N_MWb"], 4),
                "gsm_phi_S_MWb": round(rf_gsm["phi_S_MWb"], 4),
                "gsm_V_XN_minus_O_kV": round(rf_gsm["V_XN_minus_O_kV"], 2),
                "gsm_V_XS_minus_O_kV": round(rf_gsm["V_XS_minus_O_kV"], 2),
                "gsm_XN_4dom": round(float(cnG_N["frac_4dom"]), 3),
                "gsm_XN_dz4_RE": round(float(cnG_N["med_dz_to_sep4_RE"]), 3) if np.isfinite(cnG_N["med_dz_to_sep4_RE"]) else None,
                "lmn_phi_N_MWb": round(rf_lmn["phi_N_MWb"], 4),
                "lmn_phi_S_MWb": round(rf_lmn["phi_S_MWb"], 4),
                "lmn_V_XN_minus_O_kV": round(rf_lmn["V_XN_minus_O_kV"], 2),
                "lmn_V_XS_minus_O_kV": round(rf_lmn["V_XS_minus_O_kV"], 2),
                "lmn_XN_4dom": round(float(cnL_N["frac_4dom"]), 3),
                "lmn_XN_dz4_RE": round(float(cnL_N["med_dz_to_sep4_RE"]), 3) if np.isfinite(cnL_N["med_dz_to_sep4_RE"]) else None,
                "lmn_XS_4dom": round(float(cnL_S["frac_4dom"]), 3),
            }
            rows.append(row)
            print(f"  [{lbl} t={idx}] GSM: N={row['gsm_phi_N_MWb']:.3f} S={row['gsm_phi_S_MWb']:.3f} VXN-O={row['gsm_V_XN_minus_O_kV']:+5.1f} VXS-O={row['gsm_V_XS_minus_O_kV']:+5.1f} 4dN={row['gsm_XN_4dom']:.2f} | "
                  f"LMN: N={row['lmn_phi_N_MWb']:.3f} S={row['lmn_phi_S_MWb']:.3f} VXN-O={row['lmn_V_XN_minus_O_kV']:+5.1f} VXS-O={row['lmn_V_XS_minus_O_kV']:+5.1f} 4dN={row['lmn_XN_4dom']:.2f}({row['lmn_XN_dz4_RE']}) 4dS={row['lmn_XS_4dom']:.2f}", flush=True)
        out[lbl] = rows
    return out


def run_cassak_shay_and_hh_audit(snaps_dir):
    """Module 5: Cassak-Shay (2007) normalized asymmetric reconnection rate at X_N vs X_S,
    plus exact minimum-L2 Helmholtz-Hodge (divB -> ~2e-14) two-X-line budget cross-check.
    """
    cs_specs = [
        ("EventA_cr5", [1054, 1058, 1060, 1061, 1064, 1068, 1072], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr8", [1110, 1114, 1120, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
        ("EventC_cr3", [1184, 1192, 1196, 1200, 1204], (-2.5, 4.0), zC, 1.6, None, 3.0),
    ]
    cs_out = {}
    print("\n=== MODULE 5A: Cassak-Shay (2007) Normalized Reconnection Rate ===", flush=True)
    for lbl, idxs, yr, zf, zh, zomin, cr in cs_specs:
        rows = []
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
            ys_g = (m["y0"] + np.arange(ny) * h) / RE
            zs_g = (m["z0"] + np.arange(nz) * h) / RE
            mp = mp_profile_extended(g, yr, (-6.5, 6.5))
            zc, zlo, zhi = zf(t, zh)
            zob = (max(zomin, zlo), zhi) if zomin is not None else None
            rf = two_sided_rope_flux(mp, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            arr = rf["_arrays"]
            act = arr["dpsis"] > 0
            Epy = g["E"][..., 1] + (g["V"][..., 2] * g["B"][..., 0] - g["V"][..., 0] * g["B"][..., 2]) * 1e-3

            def cs_side(x_a, z_a):
                rcs_tot, rcs_exc, va_l, en_l = [], [], [], []
                for ir in np.flatnonzero(act):
                    xv, yv, zv = x_a[ir], arr["ys"][ir], z_a[ir]
                    xo, zo = arr["x_os"][ir], arr["z_os"][ir]
                    if not (np.isfinite(xv) and np.isfinite(zv) and np.isfinite(xo) and np.isfinite(zo)):
                        continue
                    j = int(np.argmin(np.abs(ys_g - yv)))
                    k = int(np.argmin(np.abs(zs_g - zv)))
                    ko = int(np.argmin(np.abs(zs_g - zo)))
                    i0 = int(round((xv * RE - m["x0"]) / h))
                    io = int(round((xo * RE - m["x0"]) / h))
                    if not (3 <= i0 < nx - 3 and 1 <= io < nx - 1):
                        continue
                    B1 = abs(g["B"][i0 + 3, j, k, 2]) * 1e-9
                    B2 = abs(g["B"][i0 - 3, j, k, 2]) * 1e-9
                    r1 = max(float(g["rho"][i0 + 3, j, k]), 0.05) * 1e6 * MP
                    r2 = max(float(g["rho"][i0 - 3, j, k]), 0.05) * 1e6 * MP
                    if not (np.isfinite(B1) and np.isfinite(B2) and B1 > 1e-9 and B2 > 1e-9):
                        continue
                    Beff = 2.0 * B1 * B2 / (B1 + B2)
                    vA = np.sqrt(B1 * B2 * (B1 + B2) / (MU0 * (r1 * B2 + r2 * B1)))
                    Enorm_mVm = Beff * vA * 1e3
                    epx, epo = Epy[i0, j, k], Epy[io, j, ko]
                    if np.isfinite(epx) and np.isfinite(epo) and Enorm_mVm > 0.5:
                        rcs_tot.append(epx / Enorm_mVm)
                        rcs_exc.append((epx - epo) / Enorm_mVm)
                        va_l.append(vA * 1e-3)
                        en_l.append(Enorm_mVm)
                if not rcs_tot:
                    return {"R_CS_med": None, "dR_CS_med": None, "vA_asym_kms": None, "Enorm_mVm": None}
                return {
                    "R_CS_med": round(float(np.median(rcs_tot)), 3),
                    "dR_CS_med": round(float(np.median(rcs_exc)), 3),
                    "vA_asym_kms": round(float(np.median(va_l)), 1),
                    "Enorm_mVm": round(float(np.median(en_l)), 2),
                }

            row = {"t": round(t, 2), "XN": cs_side(arr["x_xns"], arr["z_xns"]), "XS": cs_side(arr["x_xss"], arr["z_xss"])}
            rows.append(row)
            print(f"  [{lbl} t={idx}] XN: R_CS={row['XN']['R_CS_med']} (dR={row['XN']['dR_CS_med']}, En={row['XN']['Enorm_mVm']}) | "
                  f"XS: R_CS={row['XS']['R_CS_med']} (dR={row['XS']['dR_CS_med']}, En={row['XS']['Enorm_mVm']})", flush=True)
        cs_out[lbl] = rows

    hh_specs = [
        ("EventA_cr5", [1054, 1058, 1060, 1061, 1064, 1065, 1068, 1072], (-3.5, 3.5), zA, 1.5, 1.0, 5.0),
        ("EventB_cr8", [1114, 1120, 1126, 1132, 1138], (-3.5, 4.0), zB, 1.6, None, 8.0),
    ]
    hh_out = {}
    print("\n=== MODULE 5B: Exact Helmholtz-Hodge (divB -> ~2e-14) Two-X-Line Budget ===", flush=True)
    for lbl, idxs, yr, zf, zh, zomin, cr in hh_specs:
        rows = []
        for idx in idxs:
            fp = snaps_dir / f"fha_{idx:04d}.npz"
            if not fp.exists():
                continue
            d = np.load(fp)
            t = float(d["time"])
            g = topo3d.build_ref3_grid(d)
            h = g["meta"]["h"]
            B_hh, stats = exact_min_l2_divB_project(g["B"], h, rtol=1e-12, maxiter=2000)
            g_hh = dict(g)
            g_hh["B"] = B_hh
            mp_h = mp_profile_extended(g_hh, yr, (-6.5, 6.5))
            zc, zlo, zhi = zf(t, zh)
            zob = (max(zomin, zlo), zhi) if zomin is not None else None
            rf_h = two_sided_rope_flux(mp_h, h, zc, zh, z_o_bounds=zob, crest_search_RE=cr)
            z_sep4 = locate_global_4domain_separator(g_hh, mp_h)
            aH = rf_h["_arrays"]
            cnH_N = connectivity_around_line(g_hh, aH["ys"], aH["x_xns"], aH["z_xns"], aH["dpsis"], z_sep4, mp_h["ys"])
            cnH_S = connectivity_around_line(g_hh, aH["ys"], aH["x_xss"], aH["z_xss"], aH["dpsis"], z_sep4, mp_h["ys"])
            row = {
                "t": round(t, 2),
                "hh_stats": {k: (round(float(v), 4) if isinstance(v, (float, np.floating)) and abs(v) > 1e-6 else (float(v) if isinstance(v, (float, np.floating)) else v)) for k, v in stats.items()},
                "hh_phi_N_MWb": round(rf_h["phi_N_MWb"], 4),
                "hh_phi_S_MWb": round(rf_h["phi_S_MWb"], 4),
                "hh_V_XN_minus_O_kV": round(rf_h["V_XN_minus_O_kV"], 2),
                "hh_V_XS_minus_O_kV": round(rf_h["V_XS_minus_O_kV"], 2),
                "hh_XN_4dom": round(float(cnH_N["frac_4dom"]), 3) if cnH_N["frac_4dom"] is not None else None,
                "hh_XN_dz4_RE": round(float(cnH_N["med_dz_to_sep4_RE"]), 3) if cnH_N["med_dz_to_sep4_RE"] is not None and np.isfinite(cnH_N["med_dz_to_sep4_RE"]) else None,
                "hh_XS_4dom": round(float(cnH_S["frac_4dom"]), 3) if cnH_S["frac_4dom"] is not None else None,
            }
            rows.append(row)
            print(f"  [{lbl} t={idx}] HH: N={row['hh_phi_N_MWb']:.3f} S={row['hh_phi_S_MWb']:.3f} VXN-O={row['hh_V_XN_minus_O_kV']:+5.1f} VXS-O={row['hh_V_XS_minus_O_kV']:+5.1f} 4dN={row['hh_XN_4dom']}({row['hh_XN_dz4_RE']}) 4dS={row['hh_XS_4dom']}", flush=True)
        hh_out[lbl] = rows

    return {"cassak_shay_rates": cs_out, "helmholtz_hodge_two_xline": hh_out}


def make_summary_figure(res, fig_path):
    """Generate clean 1x3 summary figure:
    (a) Generalized Ohm's-law decomposition of V_O, V_XN-V_O, and V_XS-V_O;
    (b) y-resolved core vs full-width fraction with E_y(X_N)-E_y(O) > E_y(X_S)-E_y(O);
    (c) 3D Lagrangian (v_i & v_e) FTE-core origin domain census.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=180)

    # Panel (a): Generalized Ohm's-law decomposition at key timestamps
    ax = axes[0]
    ohm = res["ohms_law_decomposition"]
    def pick(lbl, t_val):
        return next(r for r in ohm[lbl] if abs(r["t"] - t_val) < 0.6)

    cases = [
        ("A 1060s\n(early)", pick("EventA_cr5", 1060)),
        ("A 1072s\n(late)", pick("EventA_cr5", 1072)),
        ("B 1110s\n(trough)", pick("EventB_cr8", 1110)),
        ("B 1120s\n(early)", pick("EventB_cr8", 1120)),
        ("B 1132s\n(growth)", pick("EventB_cr8", 1132)),
    ]
    if "EventC_cr3" in ohm:
        cases.append(("C 1196s\n(mixed)", pick("EventC_cr3", 1196)))
    x = np.arange(len(cases))
    w = 0.24
    vO_ey = [c[1]["O"]["Ey"]["V_kV"] for c in cases]
    vO_sh = [c[1]["O"]["E_ideal_sheath_p1cell"]["V_kV"] for c in cases]
    vN_ey = [c[1]["XN_minus_O_kV"]["Ey"] for c in cases]
    vN_re = [c[1]["XN_minus_O_kV"]["E_res_nonHall"] for c in cases]
    vS_ey = [c[1]["XS_minus_O_kV"]["Ey"] for c in cases]
    vS_re = [c[1]["XS_minus_O_kV"]["E_res_nonHall"] for c in cases]

    ax.bar(x - w, vO_ey, w, color="#9e9e9e", edgecolor="#333333", lw=0.7, label=r"$V_O$ (total $E_y$)")
    ax.plot(x - w, vO_sh, "ko", ms=4.5, label=r"$V_{\mathrm{id}}(x_{\mathrm{MP}}+\Delta x)$ at $O$")
    ax.bar(x, vN_ey, w, color="#1f77b4", alpha=0.88, edgecolor="#0d3b66", lw=0.7, label=r"$V_{X,N}-V_O$ (total $E_y$)")
    ax.plot(x, vN_re, "d", color="#003049", ms=4.5, mfc="white", mew=1.2, label=r"$V_{\mathrm{res}}(X-O)$ (Hall $\approx 0$)")
    ax.bar(x + w, vS_ey, w, color="#d62728", alpha=0.88, edgecolor="#7a0e0e", lw=0.7, label=r"$V_{X,S}-V_O$ (total $E_y$)")
    ax.plot(x + w, vS_re, "d", color="#7a0e0e", ms=4.5, mfc="white", mew=1.2)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cases], fontsize=8.5)
    ax.set_ylabel("Voltage [kV]", fontsize=9.5)
    ax.set_title("(a) Generalized Ohm's Law at $O$, $X_N$, $X_S$", fontsize=10, fontweight="bold")
    ax.set_ylim(-10, 78)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.9)

    # Panel (b): y-resolved fraction with E_y(X_N)-E_y(O) > E_y(X_S)-E_y(O)
    ax = axes[1]
    yc = res["y_resolved_dominance_census"]
    def plot_rel(lbl, t0, color, ls, marker, label_txt, use_core=True):
        rows = yc[lbl]
        ts = [r["t"] - t0 for r in rows]
        vals = [100.0 * (r["frac_dEN_gt_dES_core"] if use_core else r["frac_dEN_gt_dES_all"]) for r in rows]
        ax.plot(ts, vals, color=color, ls=ls, marker=marker, ms=4.8, lw=1.8, label=label_txt)

    plot_rel("EventA_cr5", 1061.0, "#1f77b4", "-", "o", "Event A core ($5\\,R_E$)", True)
    plot_rel("EventA_cr5", 1061.0, "#1f77b4", "--", "s", "Event A all ($5\\,R_E$)", False)
    plot_rel("EventB_cr8", 1125.0, "#2ca02c", "-", "^", "Event B core ($8\\,R_E$ unclipped)", True)
    plot_rel("EventB_cr3", 1125.0, "#ff7f0e", ":", "v", "Event B core ($3\\,R_E$ clipped)", True)
    if "EventC_cr3" in yc:
        plot_rel("EventC_cr3", 1192.0, "#9467bd", "-.", "D", "Event C core ($3\\,R_E$)", True)
    ax.axvline(0.0, color="k", ls="--", lw=0.9, alpha=0.7)
    ax.axhline(50.0, color="gray", ls=":", lw=0.9, alpha=0.8)
    ax.text(0.4, 5.0, "$t_{\\Phi 10}$", fontsize=8.5, color="k")
    ax.set_xlabel(r"$t - t_{\Phi 10}$ [s]", fontsize=9.5)
    ax.set_ylabel(r"Slices with $E_y(X_N) > E_y(X_S)$ [%]", fontsize=9.5)
    ax.set_title(r"(b) $y$-Resolved Dominance (Core $|y| \leq 1.5\,R_E$)", fontsize=10, fontweight="bold")
    ax.set_ylim(-3, 108)
    ax.grid(ls=":", alpha=0.45)
    ax.legend(loc="lower left", fontsize=7.2, frameon=True, framealpha=0.9)

    # Panel (c): 3D Lagrangian back-tracing origin domains (v_i vs v_e)
    ax = axes[2]
    lag = res["lagrangian_proton_backtracing"]
    lcases = [
        ("A 1062→52\n($v_i$)", lag["EventA_seed1062_to_1052"]["proton_vi"]),
        ("A 1068→52\n($v_i$)", lag["EventA_seed1068_to_1052"]["proton_vi"]),
        ("B 1126→14\n($v_i$)", lag["EventB_seed1126_to_1114"]["proton_vi"]),
        ("B 1132→14\n($v_i$)", lag["EventB_seed1132_to_1114"]["proton_vi"]),
    ]
    xl = np.arange(len(lcases))
    c2 = np.array([c[1]["origin_cn_pct"]["2"] for c in lcases])
    c3 = np.array([c[1]["origin_cn_pct"]["3"] for c in lcases])
    c0 = np.array([c[1]["origin_cn_pct"]["0"] for c in lcases])
    c1 = np.array([c[1]["origin_cn_pct"]["1"] for c in lcases])
    ax.bar(xl, c2, 0.56, color="#2b8cbe", label="Open-South (cn=2)")
    ax.bar(xl, c3, 0.56, bottom=c2, color="#fdae61", label="IMF (cn=3)")
    ax.bar(xl, c0, 0.56, bottom=c2 + c3, color="#66c2a5", label="Closed (cn=0)")
    ax.bar(xl, c1, 0.56, bottom=c2 + c3 + c0, color="#d7191c", label="Open-North (cn=1, 0.0%)")
    for idx_i, (_, sm) in enumerate(lcases):
        ax.text(idx_i, 102.0, f"$\\Delta z_p$={sm['med_dz_RE']:+.2f}\n$\\Delta z_O$={sm['dzO_island_RE']:+.2f}",
                ha="center", va="bottom", fontsize=7.0, color="#222222")
    ax.set_xticks(xl)
    ax.set_xticklabels([c[0] for c in lcases], fontsize=8.5)
    ax.set_ylabel("FTE-core origin domain [%]", fontsize=9.5)
    ax.set_title(r"(c) 3D Lagrangian Origin ($v_e$ within $\leq 1\%$ of $v_i$)", fontsize=10, fontweight="bold")
    ax.set_ylim(0, 122)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(loc="lower right", fontsize=7.3, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)
    print(f"Wrote {fig_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "lagrangian_and_ohms_audit.json")
    ap.add_argument("--fig", type=Path, default=None)
    ap.add_argument("--plot-only", action="store_true", help="Regenerate figure from existing --out JSON")
    args = ap.parse_args()

    if args.plot_only:
        res = json.loads(args.out.read_text())
    else:
        m5 = run_cassak_shay_and_hh_audit(args.snaps)
        res = {
            "ohms_law_decomposition": run_ohms_law_audit(args.snaps),
            "lagrangian_proton_backtracing": run_lagrangian_backtracing(args.snaps),
            "y_resolved_dominance_census": run_y_resolved_census(args.snaps),
            "lmn_curved_mp_crosscheck": run_lmn_crosscheck(args.snaps),
            "cassak_shay_rates": m5["cassak_shay_rates"],
            "helmholtz_hodge_two_xline": m5["helmholtz_hodge_two_xline"],
        }
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(res, indent=2))
        print(f"\nWrote {args.out}")
    if args.fig is not None:
        make_summary_figure(res, args.fig)


if __name__ == "__main__":
    main()
