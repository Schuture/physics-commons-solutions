#!/usr/bin/env python3
"""Reproducible generator for Event A strict upper-box birth table (Table 2 of PC-004825):
y in [-3.5, 3.5] R_E, z in [1.0, 4.0] R_E at full 1 s cadence during birth/growth (1048-1070 s)
plus pre-onset quiet baseline (1040-1046 s) and mature frames (1072-1078 s).
Computes Phi_pol[1.0, 4.0], Phi_pol[1.0, 3.4], two-sided voltages (V_O, V_XN-V_O, V_XS-V_O,
southern-limiting fraction), core |y|<=1.5 vs flank Bx_min, raw and SOR div(B)-cleaned
nulls & macro-separators, and direct 3D (x,z) field-line winding check.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import mp_profile_2d, sep_voltage_and_curve
from analyze_flux_and_separators import mp_profile_extended, two_sided_rope_flux

RE = topo3d.RE


def max_xz_turns(grid, mp, y_lim=(-1.5, 1.5), z_lim=(1.0, 4.0)):
    """Count maximum half/full field-line turns in the (x,z) plane seeded near the Bz=0 MP surface."""
    ys, zs, bx = mp["ys"], mp["zs"], mp["bx"]
    best = 0.0
    ym = np.flatnonzero((ys >= y_lim[0]) & (ys <= y_lim[1]))
    zm = np.flatnonzero((zs >= z_lim[0]) & (zs <= z_lim[1]))
    for r in ym[::2]:
        for c in zm[::2]:
            x0 = mp["xmp"][r, c]
            if not np.isfinite(x0) or not np.isfinite(bx[r, c]):
                continue
            p0 = np.array([x0 * RE, ys[r] * RE, zs[c] * RE], dtype=np.float64)
            pts_f = topo3d.trace_curve(grid, p0, sgn=+1.0, ds_fac=0.2, max_steps=300, stop_r_earth=4.8 * RE)
            pts_b = topo3d.trace_curve(grid, p0, sgn=-1.0, ds_fac=0.2, max_steps=300, stop_r_earth=4.8 * RE)
            pts = np.vstack([pts_b[::-1], pts_f[1:]]) / RE
            if len(pts) < 10:
                continue
            cx = float(np.mean(pts[:, 0]))
            cz = float(np.mean(pts[:, 2]))
            ang = np.unwrap(np.arctan2(pts[:, 2] - cz, pts[:, 0] - cx))
            turns = float((np.max(ang) - np.min(ang)) / (2.0 * np.pi))
            if turns > best:
                best = turns
    return best


def run_table(snaps=Path("snaps")):
    idxs = [1040, 1042, 1044, 1046] + list(range(1048, 1071)) + [1072, 1074, 1076, 1078]
    rows = []
    for idx in idxs:
        fp = snaps / f"fha_{idx:04d}.npz"
        if not fp.exists():
            continue
        d = np.load(fp)
        g = topo3d.build_ref3_grid(d)
        m = g["meta"]
        t = float(d["time"])
        # Strict [1.0, 4.0] box
        mp = mp_profile_extended(g, (-3.5, 3.5), (1.0, 4.0))
        rf = two_sided_rope_flux(mp, m["h"], 2.5, z_half_search=1.5)
        mp_34 = mp_profile_extended(g, (-3.5, 3.5), (1.0, 3.4))
        rf34 = two_sided_rope_flux(mp_34, m["h"], 2.2, z_half_search=1.2)

        ys = (m["y0"] + np.arange(g["fr"].shape[1]) * m["h"]) / RE
        zs = (m["z0"] + np.arange(g["fr"].shape[2]) * m["h"]) / RE
        sub = ((ys >= -3.5) & (ys <= 3.5))[None, :, None] & ((zs >= 1.0) & (zs <= 4.0))[None, None, :]
        fr_sub = np.where(np.isfinite(g["fr"]) & sub, g["fr"], 0.0)
        cell_vol = (m["h"] / RE) ** 3
        vfr2 = float(np.sum(fr_sub > 2.0) * cell_vol)
        fr_max_core = float(np.max(np.where(np.isfinite(g["fr"]) & (np.abs(ys) <= 1.5)[None, :, None] & ((zs >= 1.0) & (zs <= 4.0))[None, None, :], g["fr"], 0.0)))

        core_y = np.abs(mp["ys"]) <= 1.5
        flank_y = ~core_y
        bx_min_core = float(np.nanmin(mp["bx"][core_y])) if np.any(np.isfinite(mp["bx"][core_y])) else float("nan")
        bx_min_flank = float(np.nanmin(mp["bx"][flank_y])) if np.any(np.isfinite(mp["bx"][flank_y])) else float("nan")
        iy0 = int(np.argmin(np.abs(mp["ys"] - (-0.08))))
        iz0 = int(np.argmin(np.abs(mp["zs"] - 2.28)))
        bx_center = float(mp["bx"][iy0, iz0]) if np.isfinite(mp["bx"][iy0, iz0]) else float("nan")

        def _topo(grid, hit_fac):
            na = topo3d.find_nulls(grid, sigma=0.0)
            nb = [n for n in na if -3.5 <= n["pos_RE"][1] <= 3.5 and 1.0 <= n["pos_RE"][2] <= 4.0]
            nX = sum(1 for n in nb if n["geom"].startswith("X"))
            nO = sum(1 for n in nb if n["geom"].startswith("O"))
            seps = topo3d.trace_separators(grid, na, n_ring=360, r0_fac=0.15, hit_fac=hit_fac, ds_fac=0.15, max_steps=1200, sigma=0.0)
            uniq = {}
            for s in seps:
                k = (s["B"], s["A"])
                if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
                    uniq[k] = s
            bset = {id(n) for n in nb}
            mac = []
            for s in uniq.values():
                na_, nb_ = na[s["A"]], na[s["B"]]
                if (id(na_) in bset) or (id(nb_) in bset):
                    d_dx = float(np.linalg.norm(na_["pos"] - nb_["pos"]) / m["h"])
                    if d_dx >= 1.5:
                        vs, va, _frf, _de = sep_voltage_and_curve(grid, s, na, sigma=0.0)
                        mac.append((vs, va))
            v_sig = sum(abs(v[0]) for v in mac if np.isfinite(v[0]))
            v_ub = sum(v[1] for v in mac if np.isfinite(v[1]))
            return len(nb), nX, nO, len(mac), v_sig, v_ub

        nr, nXr, nOr, sr, vsr, vur = _topo(g, 0.6)
        Bc, dbs = topo3d.clean_divB_sor(g["B"], m["h"], n_iter=800, omega=1.80)
        gc = dict(g)
        gc["B"] = Bc
        nc, nXc, nOc, sc, vsc, vuc = _topo(gc, 0.75)
        turns = max_xz_turns(g, mp) if idx in (1052, 1054, 1055, 1056, 1057, 1058, 1059, 1060, 1061, 1062, 1076) else None

        row = {
            "t": round(t, 2),
            "phi_1_4": round(rf["phi_pol_MWb"], 4),
            "phi_1_3p4": round(rf34["phi_pol_MWb"], 4),
            "frac_S_lim": round(rf["frac_S_lim_wt"], 3) if np.isfinite(rf["frac_S_lim_wt"]) else None,
            "vfr2": round(vfr2, 3),
            "fr_max_core": round(fr_max_core, 2),
            "V_O_1_4_kV": round(rf["V_O_kV"], 2),
            "V_xn_1_4_kV": round(rf["V_XN_kV"], 2),
            "V_xs_1_4_kV": round(rf["V_XS_kV"], 2),
            "V_xn_m_O_kV": round(rf["V_XN_minus_O_kV"], 2),
            "V_xs_m_O_kV": round(rf["V_XS_minus_O_kV"], 2),
            "bx_center_nT": round(bx_center, 2),
            "bx_min_core_nT": round(bx_min_core, 2),
            "bx_min_flank_nT": round(bx_min_flank, 2),
            "raw_N": nr, "raw_X": nXr, "raw_O": nOr, "raw_S": sr, "raw_Vsig": round(vsr, 2), "raw_Vub": round(vur, 2),
            "cln_N": nc, "cln_X": nXc, "cln_O": nOc, "cln_S": sc, "cln_Vsig": round(vsc, 2), "cln_Vub": round(vuc, 2),
            "cln_divB_before": round(dbs["divB_before_med"], 4), "cln_divB_after": round(dbs["divB_after_med"], 4),
            "max_xz_turns": round(turns, 2) if turns is not None else None,
        }
        rows.append(row)
        print(f"t={idx} Phi[1,4]={row['phi_1_4']:.4f} Vfr2={row['vfr2']:.2f} "
              f"VO={row['V_O_1_4_kV']:4.1f} XS-O={row['V_xs_m_O_kV']:+5.1f} XN-O={row['V_xn_m_O_kV']:+5.1f} "
              f"BxC={row['bx_center_nT']:+.2f} raw={nr}({nXr},{nOr})/S={sr} cln={nc}({nXc},{nOc})/S={sc} turns={row['max_xz_turns']}", flush=True)
    out = Path(__file__).parent / "eventA_birth_table.json"
    out.write_text(json.dumps(rows, indent=2))
    print(f"Wrote {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    args = ap.parse_args()
    run_table(args.snaps)
