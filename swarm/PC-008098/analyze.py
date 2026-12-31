"""Analysis & conditional cosmological propagation for PC-008098.

Reads all Tier 1 JSON/CSV outputs and Tier 2 reconnect4d CSV + slice outputs in
./data/ (relative to this script), performs:
  1. Static Tier 1 summary (B_1, B_2, barrier, c_match vs exact Dirac constant, crossover error).
  2. Dynamical 3+1D fission3d threshold & t_fiss / (ell sqrt(m_W ell)) comparison to 2606.16445 Eq. (98).
  3. 4+1D reconnect4d topology classification strictly from each run's own CSV & saved xy slice
     (no name-based outcome overrides), Gauss-law & energy conservation summary, single-string validation.
  4. Control-subtracted collision radiation energy budget:
       Delta K_c^coll(t) = K_c^pair(t) - 2 * K_c^single(t)
     and wave-zone partition (W_ka0, W_kkka, W_kg0, W_kkkg, W_kc) on S^1 and S^1/Z_2.
  5. Critical 5D impact parameter b_5^crit(v, theta; m_W L) lower bounds & P_eff = 2 b_5^crit / L,
     automatically combining t=12 and late-time (t=20 / t=26) runs by selecting the latest saved t_end
     per (L, theta, v, b5_frac).
  6. Conditional propagation into 2606.16445 Eqs. (100), (102)-(109), explicitly flagging
     every extrapolation assumption (VOS S(P_eff), m_W ell = 4-8 -> 50-180, wave-zone tail).
Writes ./data/summary.json and prints compact Markdown tables.
"""
import csv
import glob
import json
import math
import os
from collections import deque
import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def load_csv(path):
    with open(path) as f:
        hdr = f.readline().strip()
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    meta = {}
    for tok in hdr.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            meta[k] = v
    return meta, rows


def classify_slice(path, L_phys=None, is_orb=False):
    """Topological classification using (x, y, z, w)-aware BFS connected components
    plus central-gap check.
    In our theta=90/135 geometry, string 1 starts along BL->TR at w1, and string 2
    starts along BR->TL at w2:
      - RECONNECT: BL connects to TL (not TR) via separated U-strings with an open central gap.
      - PASSTHROUGH / PASSTHROUGH_DEFLECTED: strict (z, w)-continuous path connects BL -> TR
        without connecting BL -> TL.
      - INTERMEDIATE: all four arms remain fused in a central pinch/neck (both TL and TR
        reachable under strict (z, w) connectivity, no open separating gap yet).
    """
    if not os.path.exists(path):
        return None
    pts = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            pts.append([float(x) for x in line.split()])
    arr = np.array(pts)
    xs = np.unique(arr[:, 0])
    ys = np.unique(arr[:, 1])
    nx, ny = len(xs), len(ys)
    mp = arr[:, 2].reshape(nx, ny)
    zz = arr[:, 3].reshape(nx, ny)
    ww = arr[:, 4].reshape(nx, ny)
    L_tot = (2.0 * L_phys) if (is_orb and L_phys) else (L_phys if L_phys else 100.0)

    def cdist(a, b):
        d = abs(a - b) % L_tot
        return min(d, L_tot - d)

    x_mid_mask = (np.abs(xs) < 2.2)
    y_mid_mask = (np.abs(ys) < 1.2)
    col_mins = [float(np.min(mp[i, y_mid_mask])) for i in range(nx) if x_mid_mask[i]]
    max_col_gap = max(col_mins) if col_mins else 0.0
    left_min = float(np.min(mp[xs < -2.0][:, y_mid_mask])) if np.any(xs < -2.0) else 1.0
    right_min = float(np.min(mp[xs > 2.0][:, y_mid_mask])) if np.any(xs > 2.0) else 1.0
    l_gaps = [float(np.min(mp[i, y_mid_mask])) for i in range(nx) if -3.5 < xs[i] < -0.5]
    r_gaps = [float(np.min(mp[i, y_mid_mask])) for i in range(nx) if 0.5 < xs[i] < 3.5]
    double_gap = (max(l_gaps, default=0.0) > 0.55 and max(r_gaps, default=0.0) > 0.55)

    bl_pts = [(i, j) for i in range(nx) for j in range(ny)
              if xs[i] < -3.5 and ys[j] < -3.5 and mp[i, j] < 0.45]

    def reaches(seeds, strict_zw):
        seen = set(seeds)
        q = deque(seeds)
        while q:
            i, j = q.popleft()
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if di == 0 and dj == 0:
                        continue
                    ni, nj = i + di, j + dj
                    if 0 <= ni < nx and 0 <= nj < ny and (ni, nj) not in seen and mp[ni, nj] < 0.45:
                        if strict_zw and cdist(ww[i, j], ww[ni, nj]) > 1.1:
                            continue
                        if strict_zw and abs(zz[i, j] - zz[ni, nj]) > 1.5:
                            continue
                        seen.add((ni, nj))
                        q.append((ni, nj))
        tl = any(xs[i] < -3.5 and ys[j] > 3.5 for i, j in seen)
        tr = any(xs[i] > 3.5 and ys[j] > 3.5 for i, j in seen)
        br = any(xs[i] > 3.5 and ys[j] < -3.5 for i, j in seen)
        return tl, tr, br

    tl_l, tr_l, br_l = reaches(bl_pts, False) if bl_pts else (False, False, False)
    tl_s, tr_s, br_s = reaches(bl_pts, True) if bl_pts else (False, False, False)
    cb = mp[np.ix_(np.abs(xs) < 1.5, np.abs(ys) < 1.5)]
    center_min = float(np.min(cb)) if cb.size else 1.0

    def qw(xlo, xhi, ylo, yhi):
        m = ((mp < 0.45) & (xs[:, None] >= xlo) & (xs[:, None] <= xhi)
             & (ys[None, :] >= ylo) & (ys[None, :] <= yhi))
        return float(np.median(ww[m])) if np.any(m) else None

    w_bl = qw(-10, -2.5, -10, -2.5)
    w_tl = qw(-10, -2.5, 2.5, 10)
    w_br = qw(2.5, 10, -10, -2.5)
    w_tr = qw(2.5, 10, 2.5, 10)
    x_axis_min = float(np.min(mp[np.ix_(np.abs(xs) > 2.5, np.abs(ys) < 1.5)]))
    y_axis_min = float(np.min(mp[np.ix_(np.abs(xs) < 1.5, np.abs(ys) > 2.5)]))

    # Strict topological hierarchy (checked purely from slice connectivity & gap):
    # 1. Definite passthrough: strict (z, w)-continuous BL -> TR path without BL -> TL
    #    (must precede double_gap, because an un-reconnected X-crossing also has vacuum at
    #     |x| ~ 2.5, |y| < 1.2 on both sides of the origin!).
    # 2. Definite reconnect: separated left/right U-strings (BL -> TL, not BL -> TR) with
    #    either an open central vacuum strip or left/right core arms.
    # 3. Fused central pinch (all 4 arms connected in strict (z, w), or loose-connected without
    #    a separating gap): INTERMEDIATE (not yet resolved at this snapshot time).
    topo_slice = "UNKNOWN"
    if tr_s and not tl_s:
        topo_slice = "PASSTHROUGH_DEFLECTED" if x_axis_min < 0.40 else "PASSTHROUGH"
    elif (max_col_gap > 0.50 or double_gap) and (tl_l and not tr_l):
        topo_slice = "RECONNECT"
    elif (max_col_gap > 0.50 or double_gap) and (not tr_s) and left_min < 0.45 and right_min < 0.45:
        topo_slice = "RECONNECT"
    elif tl_l and not tr_l and left_min < 0.45 and right_min < 0.45:
        topo_slice = "RECONNECT"
    elif tl_s and tr_s:
        topo_slice = "INTERMEDIATE"
    elif center_min < 0.40:
        topo_slice = "INTERMEDIATE"
    elif max_col_gap > 0.50 and left_min < 0.45 and right_min < 0.45:
        topo_slice = "RECONNECT"

    core_w = ww[mp < 0.4]
    return {
        "topo_slice": topo_slice,
        "x_axis_min": x_axis_min,
        "y_axis_min": y_axis_min,
        "center_min": center_min,
        "max_col_gap": max_col_gap,
        "double_gap": double_gap,
        "bfs_loose": {"TL": tl_l, "TR": tr_l, "BR": br_l},
        "bfs_strict_zw": {"TL": tl_s, "TR": tr_s, "BR": br_s},
        "w_quads": {"BL": w_bl, "TL": w_tl, "BR": w_br, "TR": w_tr},
        "n_core_sites": int(len(core_w)),
        "w_core_std": float(np.std(core_w)) if len(core_w) > 3 else 0.0,
    }


def classify_run(meta, rows, slice_info=None):
    fin = rows[-1]
    min_zmid_all = min(r["min_zmid"] for r in rows)
    xp_f, xm_f = fin["xp_min"], fin["xm_min"]
    yp_f, ym_f = fin["yp_min"], fin["ym_min"]
    th = float(meta.get("theta", 90.0))
    geom = meta.get("geom", "s1")
    if "single" in geom:
        return "SINGLE"
    if abs(th - 0.0) < 1.0:
        return "PARALLEL_REPULSE"
    if abs(th - 180.0) < 1.0:
        return "ANTIPAR_ANNIH" if min(xp_f, xm_f, yp_f, ym_f) > 0.7 and min_zmid_all < 0.3 else "ANTIPAR_OTHER"
    if abs(th - 45.0) < 1.0 and min_zmid_all > 0.20:
        return "OBLIQUE_REPULSE"
    if slice_info is not None and slice_info.get("topo_slice") in (
        "RECONNECT", "PASSTHROUGH", "PASSTHROUGH_DEFLECTED", "INTERMEDIATE"
    ):
        return slice_info["topo_slice"]
    if max(xp_f, xm_f) < 0.40 and min(yp_f, ym_f) > 0.65:
        return "RECONNECT"
    if max(yp_f, ym_f) < 0.40 and min(xp_f, xm_f) > 0.65:
        return "RECONNECT_Y"
    if min(xp_f, xm_f, yp_f, ym_f) > 0.65:
        return "PASSTHROUGH"
    return "INTERMEDIATE"


def main():
    summary = {}

    # 1. Tier 1 static results
    with open(os.path.join(DATA, "b_curves.json")) as f:
        bc = json.load(f)
    with open(os.path.join(DATA, "soliton2d_results.json")) as f:
        sd = json.load(f)
    with open(os.path.join(DATA, "crossover_L20_b1.json")) as f:
        cross = json.load(f)
    cross_large_err = [
        abs(r["B_rho_wmid"] - r["B_dirac_wmid"]) / r["B_dirac_wmid"]
        for r in cross if r["rho"] >= 6.0 and r["B_dirac_wmid"] > 0
    ]
    cross_ax_err = [
        abs(r["B_rho_wmid"] - r["B_axion"]) / r["B_axion"]
        for r in cross if r["rho"] >= 30.0
    ]
    bf_path = os.path.join(DATA, "barrier_finite_ell.json")
    bf_data = json.load(open(bf_path)) if os.path.exists(bf_path) else None
    summary["tier1_static"] = {
        "c_match_dirac": sd["c_match_dirac"],
        "c_fp_dirac_f_orb_units": sd["c_fp_dirac_f_orb_units"],
        "b1_beta1": next(r["B1"] for r in bc["b1"] if r["beta"] == 1.0),
        "b2_summary": bc.get("b2", []),
        "orbifold_w2_barrier_finite_ell": bf_data,
        "crossover_L20_b1_midplane_med_rel_err_rho_ge_6": float(np.median(cross_large_err)) if cross_large_err else None,
        "crossover_L20_b1_midplane_max_rel_err_rho_ge_6": float(np.max(cross_large_err)) if cross_large_err else None,
        "crossover_L20_b1_axion_tail_rel_err_rho_ge_30": float(np.max(cross_ax_err)) if cross_ax_err else None,
    }

    # 2. Tier 1b fission3d
    fiss = []
    for p in sorted(glob.glob(os.path.join(DATA, "fiss2_*.csv"))):
        meta, rows = load_csv(p)
        ell = float(meta["ell"])
        t98 = ell * math.sqrt(ell)
        t25 = [r["t"] for r in rows if r["fp0_sep"] >= 2.5]
        fiss.append({
            "name": os.path.basename(p).replace(".csv", ""),
            "beta": float(meta["beta"]),
            "ell": ell,
            "w0_frac": float(meta["w0_frac"]),
            "v_kick": float(meta["v_kick"]),
            "a": float(meta["a"]),
            "dt": float(meta["dt"]),
            "E0": rows[0]["E_tot"],
            "dE_rel_max": max(abs(r["dE_rel"]) for r in rows),
            "gauss_max": max(r["gauss_max"] for r in rows),
            "fp0_min": min(r["fp0_min"] for r in rows),
            "sep_max": max(r["fp0_sep"] for r in rows),
            "split": len(t25) > 0,
            "t_fiss": t25[0] if t25 else None,
            "t_eq98": t98,
            "t_ratio": (t25[0] / t98) if t25 else None,
        })
    summary["fission3d"] = fiss

    # 2b. Tier 1b relaxed-midpoint fission3d_rel
    fiss_rel = []
    for p in sorted(glob.glob(os.path.join(DATA, "fiss_rel_*.csv"))):
        meta, rows = load_csv(p)
        ell = float(meta["ell"])
        t98 = ell * math.sqrt(ell)
        t25 = [r["t"] for r in rows if r["fp0_sep"] >= 2.5]
        t50 = [r["t"] for r in rows if r["fp0_sep"] >= 5.0]
        fiss_rel.append({
            "name": os.path.basename(p).replace(".csv", ""),
            "beta": float(meta["beta"]),
            "ell": ell,
            "v_kick": float(meta["v_kick"]),
            "a": float(meta["a"]),
            "dt": float(meta["dt"]),
            "E_mid": float(meta["E_mid"]),
            "E0": rows[0]["E_tot"],
            "K0": float(meta["K0"]),
            "dE_rel_max": max(abs(r["dE_rel"]) for r in rows),
            "gauss_max": max(r["gauss_max"] for r in rows),
            "fp0_min": min(r["fp0_min"] for r in rows),
            "fpL_min": min(r["fpL_min"] for r in rows),
            "sep_max": max(r["fp0_sep"] for r in rows),
            "sepL_max": max(r["fpL_sep"] for r in rows),
            "split": len(t25) > 0,
            "t_25": t25[0] if t25 else None,
            "t_50": t50[0] if t50 else None,
            "t_eq98": t98,
            "t_ratio": (t25[0] / t98) if t25 else None,
        })
    summary["fission3d_rel"] = fiss_rel

    # 3. Tier 2 reconnect4d — classified strictly from each run's own CSV & slice file
    slice_map = {
        "conv_s1_l4_dt01": "slice_conv_dt01.dat",
        "conv_s1_l4_box52": "slice_conv_box52.dat",
        "conv_s1_l4_a033": "slice_conv_a033.dat",
        "conv_s1_l4_a025": "slice_conv_a025.dat",
        "conv_s1_l6_b025_a033": "slice_conv_l6_b025_a033.dat",
        "conv_s1_l6_b0167_a033": "slice_conv_l6_b0167_a033.dat",
        "conv_s1_l6_b0167_a033_t22": "slice_conv_l6_b0167_a033_t22.dat",
        "conv_s1_l6_b025_a033_t22": "slice_conv_l6_b025_a033_t22.dat",
        "conv_s1_l6_b0167_box16_a05_t20": "slice_conv_l6_b0167_box16_a05_t20.dat",
        "conv_s1_l6_b025_box16_a05_t20": "slice_conv_l6_b025_box16_a05_t20.dat",
        "conv_s1_l6_b0167_box20_a033_t18": "slice_conv_l6_b0167_box20_a033_t18.dat",
        "conv_s1_l6_b025_box20_a033_t20": "slice_conv_l6_b025_box20_a033_t20.dat",
        "conv_s1_l4_b0375_box20_a033_t14": "slice_conv_l4_b0375_box20_a033_t14.dat",
        "conv_orb_same_l4_a033": "slice_conv_orb_same_a033.dat",
        "conv_orb_opp_l4_a033": "slice_conv_orb_opp_a033.dat",
    }
    recs = {}
    for p in sorted(glob.glob(os.path.join(DATA, "rec_*.csv"))):
        name = os.path.basename(p)[4:-4]
        meta, rows = load_csv(p)
        if not rows:
            continue
        sl_candidates = []
        if name in slice_map:
            sl_candidates.append(os.path.join(DATA, slice_map[name]))
        sl_candidates += [
            os.path.join(DATA, f"slice_{name}.dat"),
            os.path.join(DATA, f"slice_{name.replace('_th90_v06_', '_')}.dat"),
            os.path.join(DATA, f"slice_{name.replace('_th90_v06', '')}.dat"),
        ]
        sinfo = None
        slice_file = None
        for sc in sl_candidates:
            if os.path.exists(sc):
                sinfo = classify_slice(sc, float(meta.get("L_phys", 4.0)), meta.get("geom", "").startswith("orb"))
                slice_file = os.path.basename(sc)
                break
        outcome = classify_run(meta, rows, sinfo)
        fin = rows[-1]
        ini = rows[0]
        recs[name] = {
            "meta": meta,
            "outcome": outcome,
            "slice_file": slice_file,
            "E0": ini["E_tot"],
            "E_end": fin["E_tot"],
            "dE_rel_max": max(abs(r["dE_rel"]) for r in rows),
            "gauss_max": max(r["gauss_max"] for r in rows),
            "E_gam0_max": max(r["E_gam0"] for r in rows),
            "min_zmid": min(r["min_zmid"] for r in rows),
            "xp_end": fin["xp_min"], "xm_end": fin["xm_min"],
            "yp_end": fin["yp_min"], "ym_end": fin["ym_min"],
            "z_q1_0": ini["z_q1"], "z_q1_end": fin["z_q1"],
            "z_q2_0": ini["z_q2"], "z_q2_end": fin["z_q2"],
            "z_q3_0": ini["z_q3"], "z_q3_end": fin["z_q3"],
            "z_q4_0": ini["z_q4"], "z_q4_end": fin["z_q4"],
            "t_end": fin["t"],
            "K_0": {k: ini[k] for k in ["K_a0", "K_kk_ax", "K_gam0", "K_kk_gam", "K_core"]},
            "K_end": {k: fin[k] for k in ["K_a0", "K_kk_ax", "K_gam0", "K_kk_gam", "K_core"]},
            "W_0": {k: ini[k] for k in ["W_ka0", "W_kkka", "W_kg0", "W_kkkg", "W_kc"]},
            "W_end": {k: fin[k] for k in ["W_ka0", "W_kkka", "W_kg0", "W_kkkg", "W_kc"]},
            "slice": sinfo,
        }
    summary["reconnect4d"] = recs

    # 4. Control-subtracted collision radiation budgets
    rad = {}
    pairs = [
        ("s1_l4_th90_v06_b0", "s1_single_b1_l4_v06"),
        ("orb_same_l4_th90_v06", "orb_single_b1_l4_v06"),
        ("orb_opp_l4_th90_v06", "orb_single_b1_l4_v06"),
    ]
    for pname, sname in pairs:
        if pname in recs and sname in recs:
            p, s = recs[pname], recs[sname]
            dK = {k: p["K_end"][k] - 2.0 * s["K_end"][k] for k in p["K_end"]}
            dW = {k: p["W_end"][k] - 2.0 * s["W_end"][k] for k in p["W_end"]}
            tot_pos_W = sum(max(0.0, v) for v in dW.values())
            tot_pos_K = sum(max(0.0, v) for v in dK.values())
            rad[pname] = {
                "control": sname,
                "E_pair_minus_2single_t0": p["E0"] - 2.0 * s["E0"],
                "dK_end": dK,
                "dW_end": dW,
                "frac_K_pos": {k: (max(0.0, v) / tot_pos_K if tot_pos_K > 0 else 0.0) for k, v in dK.items()},
                "frac_W_pos": {k: (max(0.0, v) / tot_pos_W if tot_pos_W > 0 else 0.0) for k, v in dW.items()},
            }
    summary["radiation_subtracted"] = rad

    # 5. b5_crit lower bounds on S^1 — automatically selecting the latest t_end run per (L, theta, v, b5_frac)
    def bracket_series(L_target, theta_target, v_target):
        by_b5 = {}
        for name, r in recs.items():
            if name.startswith("conv_"):
                continue
            m = r["meta"]
            if m.get("geom") != "s1":
                continue
            if abs(float(m["beta"]) - 1.0) > 1e-3:
                continue
            if abs(float(m["L_phys"]) - L_target) > 1e-3:
                continue
            if abs(float(m["theta"]) - theta_target) > 0.5:
                continue
            if abs(float(m["v"]) - v_target) > 1e-3:
                continue
            b5_key = round(float(m["b5_frac"]), 4)
            # Pick the run with the largest t_end (e.g., t=26 > t=20 > t=12)
            prev = by_b5.get(b5_key)
            if prev is None or r["t_end"] > prev["t_end"] + 1e-6:
                by_b5[b5_key] = {"name": name, "t_end": r["t_end"], "outcome": r["outcome"]}

        pts = []
        for b5_key in sorted(by_b5):
            entry = by_b5[b5_key]
            out = entry["outcome"]
            # Mark t=12-only non-reconnecting runs explicitly as T12-truncated (cannot establish an upper bound
            # because bowstring-decelerated delayed reconnections complete at t=14-24).
            if entry["t_end"] <= 12.5 and out in ("PASSTHROUGH_DEFLECTED", "PASSTHROUGH", "INTERMEDIATE"):
                out_eff = f"{out}_T12"
            else:
                out_eff = out
            pts.append([b5_key, out_eff, entry["name"], entry["t_end"]])

        rec_b = [b for b, o, _, _ in pts if o in ("RECONNECT", "RECONNECT_Y")]
        # Only count a passthrough run evolved past t >= 20 as a confirmed upper bracket
        non_b = [b for b, o, _, te in pts if o in ("PASSTHROUGH", "PASSTHROUGH_DEFLECTED") and te >= 19.5]
        lo = max(rec_b) if rec_b else None
        hi = min([b for b in non_b if lo is None or b > lo], default=None)
        if lo is not None and hi is not None:
            bcrit_f = 0.5 * (lo + hi)
            err_f = 0.5 * (hi - lo)
        elif lo is not None:
            bcrit_f, err_f = lo, None
        else:
            bcrit_f, err_f = None, None
        return {
            "L": L_target,
            "theta": theta_target,
            "v": v_target,
            "points": pts,
            "b5_frac_lo": lo,
            "b5_frac_hi": hi,
            "b5_frac_crit": bcrit_f,
            "b5_frac_err": err_f,
            "b5_phys_crit": (bcrit_f * L_target if bcrit_f is not None else None),
            "b5_phys_err": (err_f * L_target if err_f is not None else None),
            "P_eff_geom": (2.0 * bcrit_f if bcrit_f is not None else None),
        }

    summary["b5_crit"] = {
        "s1_L4_th90_v06": bracket_series(4.0, 90.0, 0.6),
        "s1_L6_th90_v06": bracket_series(6.0, 90.0, 0.6),
        "s1_L8_th90_v06": bracket_series(8.0, 90.0, 0.6),
        "s1_L4_th90_v03": bracket_series(4.0, 90.0, 0.3),
        "s1_L6_th135_v03": bracket_series(6.0, 135.0, 0.3),
        "s1_L6_th45_v06": bracket_series(6.0, 45.0, 0.6),
    }

    # 6. Conditional cosmological propagation into 2606.16445 Eqs. (100), (102)-(109)
    b1_map = {r["beta"]: r["B1"] for r in bc["b1"]}
    c_fp_ln = 0.5772156649015329
    c_fp_shift = c_fp_ln - 2.0 * math.log(2.0)  # -0.8090787
    ln_H_ell = 60.0
    cosmo = []
    f_ax_ref = 0.5
    if "orb_same_l4_th90_v06" in rad:
        f_ax_ref = rad["orb_same_l4_th90_v06"]["frac_W_pos"]["W_ka0"]
    for beta in [0.0, 1.0, 2.0, 4.0]:
        B1 = b1_map[beta]
        for mw_ell in [10, 50, 100, 180, 1000]:
            k_naive = 2.0 * mw_ell * B1 + ln_H_ell
            k_exact = k_naive + c_fp_shift
            for label_p, P_eff in [("P_eff=0.5 (orb half-plane)", 0.5), ("P_eff=1.0 (std)", 1.0)]:
                for k_vos in [0.5, 1.0]:
                    S_ratio = (1.0 / P_eff) ** k_vos
                    rel_yield = math.sqrt(S_ratio) * (k_exact / 70.0)
                    f_a_req = 1.4e11 * (rel_yield ** (-1.0 / 1.17))
                    m_a_meV = 5.7e-3 / (f_a_req / 1e12)
                    cosmo.append({
                        "beta": beta, "B1": B1, "m_W_ell": mw_ell,
                        "kappa_naive": k_naive, "kappa_exact": k_exact,
                        "P_scenario": label_p, "k_vos": k_vos,
                        "S_over_S_std": S_ratio,
                        "m_a0_no_fax_meV": m_a_meV,
                        "m_a0_with_f_ax_meV": m_a_meV * (f_ax_ref ** (1.0 / 1.17)),
                    })
    summary["cosmo_conditional"] = {
        "c_fp_ln_shift": c_fp_shift,
        "ln_H_ell_fid": ln_H_ell,
        "f_ax_orb_same_W_ka0_raw": f_ax_ref,
        "rows": cosmo,
    }

    with open(os.path.join(DATA, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print("=== Tier 1 Summary ===")
    print(f"c_match^Dirac = {sd['c_match_dirac']:.6f}, c_fp^Dirac (f_orb^2) = {sd['c_fp_dirac_f_orb_units']:.6f}")
    print(f"Crossover L=20, beta=1.0: med_rel_err(rho>=6)={summary['tier1_static']['crossover_L20_b1_midplane_med_rel_err_rho_ge_6']:.4f}, axion_tail(rho>=30)={summary['tier1_static']['crossover_L20_b1_axion_tail_rel_err_rho_ge_30']:.4f}")
    print("\n=== b5_crit Lower Bounds on S^1 (latest t_end per b5_frac) ===")
    for k, v in summary["b5_crit"].items():
        print(f"  {k:18s}: b5_frac={v['b5_frac_crit']} ± {v['b5_frac_err']}  b5_phys={v['b5_phys_crit']}  P_eff={v['P_eff_geom']}")
        for pt in v["points"]:
            print(f"      b5/L={pt[0]:<6.4f} -> {pt[1]:26s} (from {pt[2]}, t={pt[3]:.1f})")
    print("\n=== Control-Subtracted Radiation (W_k wave zone) ===")
    for k, v in rad.items():
        fw = v["frac_W_pos"]
        print(f"  {k:22s}: dE0={v['E_pair_minus_2single_t0']:+.2f}  W_frac: a0={fw['W_ka0']:.3f} kk_ax={fw['W_kkka']:.3f} gam0={fw['W_kg0']:.3f} kk_gam={fw['W_kkkg']:.3f} core={fw['W_kc']:.3f}")
    print("\n=== Reconnect4D Outcomes (each run classified from its own CSV & slice) ===")
    for name, r in sorted(recs.items()):
        print(f"  {name:26s}: {r['outcome']:22s} t={r['t_end']:4.1f} E0={r['E0']:6.1f} dE={r['dE_rel_max']:.1e} g={r['gauss_max']:.1e} Eg0={r['E_gam0_max']:.3f} xp/yp=({r['xp_end']:.2f},{r['yp_end']:.2f})")


if __name__ == "__main__":
    main()
