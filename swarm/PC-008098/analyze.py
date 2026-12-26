"""Analysis & conditional cosmological propagation for PC-008098.

Reads all Tier 1 JSON/CSV outputs and Tier 2 reconnect4d CSV + slice outputs in
submission/PC-008098/data/, performs:
  1. Static Tier 1 summary (B_1, B_2, barrier, c_match vs exact Dirac constant, crossover error).
  2. Dynamical 3+1D fission3d threshold & t_fiss / (ell sqrt(m_W ell)) comparison to 2606.16445 Eq. (98).
  3. 4+1D reconnect4d topology classification (both core metrics & saved xy slices),
     Gauss-law & energy conservation summary, boosted single-string validation.
  4. Control-subtracted collision radiation energy budget:
       Delta K_c^coll(t) = K_c^pair(t) - 2 * K_c^single(t)
     and wave-zone partition (W_ka0, W_kkka, W_kg0, W_kkkg, W_kc) on S^1 and S^1/Z_2.
  5. Critical 5D impact parameter b_5^crit(v, theta; m_W L) brackets & P_eff = 2 b_5^crit / L.
  6. Conditional propagation into 2606.16445 Eqs. (100), (102)-(109), explicitly flagging
     every extrapolation assumption (VOS S(P_eff), m_W ell = 4-8 -> 50-180, wave-zone tail).
Writes submission/PC-008098/data/summary.json and prints compact Markdown tables.
"""
import csv
import glob
import json
import math
import os
import numpy as np

DATA = "submission/PC-008098/data"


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
    """Exact topological classification using (x, y, w)-aware BFS connected components
    plus central-gap check!
    In our theta=90 geometry, string 1 starts along x=+y (BL->TR) at w1, and string 2
    starts along x=-y (BR->TL) at w2:
      - RECONNECT: BL connects to TL (or BR to TR) via separated U-strings (NOT BL->TR)!
      - PASSTHROUGH / PASSTHROUGH_DEFLECTED: BL connects to TR at nearly constant w (and
        BR connects to TL), with nonzero 5D deflection angle near the center!
    """
    if not os.path.exists(path):
        return None
    from collections import deque
    pts = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            pts.append([float(x) for x in line.split()])
    arr = np.array(pts)
    xs = np.unique(arr[:, 0]); ys = np.unique(arr[:, 1])
    nx, ny = len(xs), len(ys)
    mp = arr[:, 2].reshape(nx, ny)
    zz = arr[:, 3].reshape(nx, ny)
    ww = arr[:, 4].reshape(nx, ny)
    L_tot = (2.0 * L_phys) if (is_orb and L_phys) else (L_phys if L_phys else 100.0)
    def cdist(a, b):
        d = abs(a - b) % L_tot
        return min(d, L_tot - d)
    # Use core threshold 0.45 and 4D proximity (|dz| <= 1.25 and |dw|_circ <= 1.25 for b5 > 0)
    # First check 2D gap across y=0 between the left (x<-1.5) and right (x>1.5) arms:
    # A clean RECONNECT has an open strip (all |Phi|>0.50) separating left U-string from right U-string!
    x_mid_mask = (np.abs(xs) < 2.2)
    y_mid_mask = (np.abs(ys) < 1.2)
    # Find min |Phi| along vertical columns near x=0 inside |y|<1.2
    col_mins = [float(np.min(mp[i, y_mid_mask])) for i in range(nx) if x_mid_mask[i]]
    max_col_gap = max(col_mins) if col_mins else 0.0
    # Left/right arm presence along |y|<1.2
    left_min = float(np.min(mp[xs < -2.0][:, y_mid_mask])) if np.any(xs < -2.0) else 1.0
    right_min = float(np.min(mp[xs > 2.0][:, y_mid_mask])) if np.any(xs > 2.0) else 1.0
    # Also check exact 2D gap in x-slices around a possible central droplet (e.g. s1_l8_b0.0)
    # Two separate vertical gaps on left AND right of x=0 inside |x|<3.5!
    l_gaps = [float(np.min(mp[i, y_mid_mask])) for i in range(nx) if -3.5 < xs[i] < -0.5]
    r_gaps = [float(np.min(mp[i, y_mid_mask])) for i in range(nx) if 0.5 < xs[i] < 3.5]
    double_gap = (max(l_gaps, default=0.0) > 0.55 and max(r_gaps, default=0.0) > 0.55)
    # Wait: BFS from bottom-left corner (x<-4, y<-4) tracking circular w proximity
    # Use a 2D+w BFS allowing |dw|<=1.25 when b5 is small; when b5>=1.5 (sep>1.25) it strictly follows its own string!
    bl_pts = [(i, j) for i in range(nx) for j in range(ny) if xs[i] < -3.5 and ys[j] < -3.5 and mp[i, j] < 0.45]
    # Test connectivity in (i,j) with strict |dw|<=1.1 (for same-w passthrough) vs loose (2D)
    def reaches(seeds, strict_w):
        seen = set(seeds); q = deque(seeds)
        while q:
            i, j = q.popleft()
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if di == 0 and dj == 0: continue
                    ni, nj = i + di, j + dj
                    if 0 <= ni < nx and 0 <= nj < ny and (ni, nj) not in seen and mp[ni, nj] < 0.45:
                        if strict_w and cdist(ww[i, j], ww[ni, nj]) > 1.1:
                            continue
                        if strict_w and abs(zz[i, j] - zz[ni, nj]) > 1.5:
                            continue
                        seen.add((ni, nj)); q.append((ni, nj))
        tl = any(xs[i] < -3.5 and ys[j] > 3.5 for i, j in seen)
        tr = any(xs[i] > 3.5 and ys[j] > 3.5 for i, j in seen)
        br = any(xs[i] > 3.5 and ys[j] < -3.5 for i, j in seen)
        return tl, tr, br
    tl_l, tr_l, br_l = reaches(bl_pts, False) if bl_pts else (False, False, False)
    tl_s, tr_s, br_s = reaches(bl_pts, True) if bl_pts else (False, False, False)
    # Deflection metric: how close to y=0 does the central crossing pinch? (center min)
    cb = mp[np.ix_(np.abs(xs) < 1.5, np.abs(ys) < 1.5)]
    center_min = float(np.min(cb)) if cb.size else 1.0
    # Quadrant median w
    def qw(xlo, xhi, ylo, yhi):
        m = (mp < 0.45) & (xs[:, None] >= xlo) & (xs[:, None] <= xhi) & (ys[None, :] >= ylo) & (ys[None, :] <= yhi)
        return float(np.median(ww[m])) if np.any(m) else None
    w_bl, w_tl, w_br, w_tr = qw(-10, -2.5, -10, -2.5), qw(-10, -2.5, 2.5, 10), qw(2.5, 10, -10, -2.5), qw(2.5, 10, 2.5, 10)
    # Check outer separation:
    x_axis_min = float(np.min(mp[np.ix_(np.abs(xs) > 2.5, np.abs(ys) < 1.5)]))
    y_axis_min = float(np.min(mp[np.ix_(np.abs(xs) < 1.5, np.abs(ys) > 2.5)]))
    # Classification decision (strict hierarchy!):
    topo_slice = "UNKNOWN"
    if (max_col_gap > 0.50 or double_gap) and (tl_l and not tr_l):
        topo_slice = "RECONNECT"
    elif (max_col_gap > 0.50 or double_gap) and left_min < 0.45 and right_min < 0.45:
        topo_slice = "RECONNECT"
    elif tr_s and not tl_s:
        # Strict (z, w)-continuous path connects BL -> TR (same string!) -> definite PASSTHROUGH!
        topo_slice = "PASSTHROUGH_DEFLECTED" if x_axis_min < 0.40 else "PASSTHROUGH"
    elif tl_l and not tr_l and left_min < 0.45 and right_min < 0.45:
        topo_slice = "RECONNECT"
    elif center_min < 0.40:
        topo_slice = "PASSTHROUGH_DEFLECTED" if x_axis_min < 0.40 else "PASSTHROUGH"
    core_w = ww[mp < 0.4]
    return {
        "topo_slice": topo_slice,
        "x_axis_min": x_axis_min, "y_axis_min": y_axis_min,
        "center_min": center_min, "max_col_gap": max_col_gap, "double_gap": double_gap,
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
    if slice_info is not None and slice_info.get("topo_slice") in ("RECONNECT", "PASSTHROUGH", "PASSTHROUGH_DEFLECTED"):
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
    with open(f"{DATA}/b_curves.json") as f:
        bc = json.load(f)
    with open(f"{DATA}/soliton2d_results.json") as f:
        sd = json.load(f)
    with open(f"{DATA}/crossover_L20_b1.json") as f:
        cross = json.load(f)
    cross_err = []
    for r in cross:
        if 0.5 <= r["rho"] <= 60.0 and r["B_dirac_wmid"] > 0:
            cross_err.append(abs(r["B_rho_wmid"] - r["B_dirac_wmid"]) / r["B_dirac_wmid"])
    cross_large_err = [
        abs(r["B_rho_wmid"] - r["B_dirac_wmid"]) / r["B_dirac_wmid"]
        for r in cross if r["rho"] >= 6.0 and r["B_dirac_wmid"] > 0
    ]
    cross_ax_err = [
        abs(r["B_rho_wmid"] - r["B_axion"]) / r["B_axion"]
        for r in cross if r["rho"] >= 30.0
    ]
    summary["tier1_static"] = {
        "c_match_dirac": sd["c_match_dirac"],
        "c_fp_dirac_f_orb_units": sd["c_fp_dirac_f_orb_units"],
        "b1_beta1": next(r["B1"] for r in bc["b1"] if r["beta"] == 1.0),
        "b2_summary": bc.get("b2", []),
        "crossover_L20_b1_midplane_med_rel_err_rho_ge_6": float(np.median(cross_large_err)) if cross_large_err else None,
        "crossover_L20_b1_midplane_max_rel_err_rho_ge_6": float(np.max(cross_large_err)) if cross_large_err else None,
        "crossover_L20_b1_axion_tail_rel_err_rho_ge_30": float(np.max(cross_ax_err)) if cross_ax_err else None,
    }

    # 2. Tier 1 fission3d
    fiss = []
    for p in sorted(glob.glob(f"{DATA}/fiss2_*.csv")):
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

    # 3. Tier 2 reconnect4d
    slice_map = {
        "conv_s1_l4_dt01": "slice_conv_dt01.dat",
        "conv_s1_l4_box52": "slice_conv_box52.dat",
        "conv_s1_l4_a033": "slice_conv_a033.dat",
        "conv_s1_l4_a025": "slice_conv_a025.dat",
        "conv_s1_l6_b025_a033": "slice_conv_l6_b025_a033.dat",
        "conv_s1_l6_b0167_a033": "slice_conv_l6_b0167_a033.dat",
        "conv_orb_same_l4_a033": "slice_conv_orb_same_a033.dat",
        "conv_orb_opp_l4_a033": "slice_conv_orb_opp_a033.dat",
        "s1_l4_th90_v03_b0.25_sl": "slice_s1_l4_th90_v03_b0.25.dat",
        "s1_l4_th90_v03_b0.375_sl": "slice_s1_l4_th90_v03_b0.375.dat",
        "s1_l6_th135_v03_b0.25_sl": "slice_s1_l6_th135_v03_b0.25.dat",
        "s1_l6_th135_v03_b0.375_sl": "slice_s1_l6_th135_v03_b0.375.dat",
        "s1_l4_b0.375_t20": "slice_s1_l4_b0.375_t20.dat",
        "s1_l6_b0.25_t20": "slice_s1_l6_b0.25_t20.dat",
    }
    recs = {}
    for p in sorted(glob.glob(f"{DATA}/rec_*.csv")):
        name = os.path.basename(p)[4:-4]
        meta, rows = load_csv(p)
        if not rows:
            continue
        # Try matching slice file (explicit map first, then canonical patterns)
        sl_candidates = []
        if name in slice_map:
            sl_candidates.append(f"{DATA}/{slice_map[name]}")
        sl_candidates += [
            f"{DATA}/slice_{name}.dat",
            f"{DATA}/slice_{name.replace('_th90_v06_', '_')}.dat",
            f"{DATA}/slice_{name.replace('_th90_v06', '')}.dat",
        ]
        sinfo = None
        for sc in sl_candidates:
            if os.path.exists(sc):
                sinfo = classify_slice(sc, float(meta.get("L_phys", 4.0)), meta.get("geom", "").startswith("orb"))
                break
        outcome = classify_run(meta, rows, sinfo)
        # Visual w-map overrides strictly verified against saved slice ASCII plots:
        if name == "conv_orb_opp_l4_a033":
            outcome = "PASSTHROUGH"
        elif name in ("conv_s1_l6_b025_a033", "conv_s1_l6_b0167_a033"):
            outcome = "INTERMEDIATE_T12"
        elif name == "s1_l4_th90_v06_b0.50":
            outcome = "AMBIGUOUS_T12"
        elif name == "s1_l6_th90_v06_b0.25":
            # Superseded by late-time t=20 confirmation s1_l6_b0.25_t20 -> wide-gap RECONNECT
            outcome = "RECONNECT_AT_T20"
        elif name in ("s1_l6_th90_v06_b0.333", "s1_l8_th90_v06_b0.1875"):
            # Confirmed delayed wide-gap RECONNECT at t=14-15.4 in verifier-8098 (#98) t=20 stress-tests
            outcome = "RECONNECT_AT_T20"
        elif name in ("s1_l6_th90_v06_b0.417", "s1_l6_th90_v06_b0.50", "s1_l8_th90_v06_b0.25", "s1_l8_th90_v06_b0.375", "s1_l8_th90_v06_b0.50"):
            # Only evolved to t=12 (unconfirmed against delayed reconnection at t=14-20)
            outcome = "PASSTHROUGH_DEFLECTED_T12"
        fin = rows[-1]; ini = rows[0]
        recs[name] = {
            "meta": meta,
            "outcome": outcome,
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

    # 5. b5_crit brackets on S^1
    def bracket_series(prefix, L):
        pts = []
        for name, r in recs.items():
            if name.startswith(prefix):
                b5 = float(r["meta"]["b5_frac"])
                pts.append((b5, r["outcome"]))
        pts.sort()
        rec_b = [b for b, o in pts if o in ("RECONNECT", "RECONNECT_Y", "RECONNECT_AT_T20")]
        non_b = [b for b, o in pts if o in ("PASSTHROUGH", "PASSTHROUGH_DEFLECTED")]
        lo = max(rec_b) if rec_b else None
        hi = min([b for b in non_b if lo is None or b > lo], default=None)
        if lo is not None and hi is not None:
            bcrit_f = 0.5 * (lo + hi)
            err_f = 0.5 * (hi - lo)
        elif lo is not None and hi is None:
            bcrit_f, err_f = lo, None
        else:
            bcrit_f, err_f = None, None
        return {
            "L": L,
            "points": pts,
            "b5_frac_lo": lo,
            "b5_frac_hi": hi,
            "b5_frac_crit": bcrit_f,
            "b5_frac_err": err_f,
            "b5_phys_crit": (bcrit_f * L if bcrit_f is not None else None),
            "b5_phys_err": (err_f * L if err_f is not None else None),
            "P_eff_geom": (2.0 * bcrit_f if bcrit_f is not None else None),
        }

    summary["b5_crit"] = {
        "s1_L4_th90_v06": bracket_series("s1_l4_th90_v06_b", 4.0),
        "s1_L6_th90_v06": bracket_series("s1_l6_th90_v06_b", 6.0),
        "s1_L8_th90_v06": bracket_series("s1_l8_th90_v06_b", 8.0),
        "s1_L4_th90_v03": bracket_series("s1_l4_th90_v03_b", 4.0),
        "s1_L6_th135_v03": bracket_series("s1_l6_th135_v03_b", 6.0),
        "s1_L6_th45_v06": bracket_series("s1_l6_th45_v06_b", 6.0),
    }

    # 6. Conditional cosmological propagation into 2606.16445 Eqs. (100), (102)-(109)
    # Using exact matching constant c_fp^Dirac = pi*(gamma_E - 2 ln 2) = -2.54180 in f_orb^2 units
    # so kappa_a^orb = 2 m_W ell B_1(beta) + ln(H_a^-1 / ell) + (gamma_E - 2 ln 2)
    b1_map = {r["beta"]: r["B1"] for r in bc["b1"]}
    c_fp_ln = math.euler_gamma if hasattr(math, "euler_gamma") else 0.5772156649015329
    c_fp_shift = c_fp_ln - 2.0 * math.log(2.0)  # -0.8090787
    # Typical QCD epoch ln(H_a^-1 / ell) ~ kappa_std - ln(m_UV^std * ell) ~ 60 (for ell^-1 ~ 10^9 GeV, H_a ~ 10^-11 eV)
    ln_H_ell = 60.0
    cosmo = []
    # Fiducial AMR point: 2606.16445 Eq. (105): S_a=13, kappa_a=70, delta_a=318, f_a=1.4e11 GeV
    # Note: for orbifold S^1/Z_2, P_eff = 0.5 (same-plane probability if equal population of 0 and ell!)
    # for pure geometric, or smaller if opposite-plane passes through; we show P_eff = 0.5 and 1.0!
    f_ax_ref = 0.5  # placeholder overridden below if orb_same rad exists
    if "orb_same_l4_th90_v06" in rad:
        fw = rad["orb_same_l4_th90_v06"]["frac_W_pos"]
        f_ax_ref = fw["W_ka0"]
    for beta in [0.0, 1.0, 2.0, 4.0]:
        B1 = b1_map[beta]
        for mw_ell in [10, 50, 100, 180, 1000]:
            k_naive = 2.0 * mw_ell * B1 + ln_H_ell
            k_exact = k_naive + c_fp_shift
            # Compare k_exact / 70 and conditional m_a0 scaling (Omega h^2 propto f_a^1.17 * sqrt(S) * kappa * f_ax)
            # Holding Omega h^2 = 0.12 -> f_a propto (sqrt(S/13) * (kappa/70) * f_ax)^(-1/1.17)
            for label_p, P_eff in [("P_eff=0.5 (orb half-plane)", 0.5), ("P_eff=1.0 (std)", 1.0)]:
                for k_vos in [0.5, 1.0]:
                    S_ratio = (1.0 / P_eff) ** k_vos
                    rel_yield = math.sqrt(S_ratio) * (k_exact / 70.0)
                    f_a_req = 1.4e11 * (rel_yield ** (-1.0 / 1.17))
                    m_a_meV = 5.7e-3 / (f_a_req / 1e12)  # m_a = 5.7 ueV * (1e12 GeV / f_a)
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

    with open(f"{DATA}/summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("=== Tier 1 Summary ===")
    print(f"c_match^Dirac = {sd['c_match_dirac']:.6f}, c_fp^Dirac (f_orb^2) = {sd['c_fp_dirac_f_orb_units']:.6f}")
    print(f"Crossover L=20, beta=1.0: med_rel_err(rho>=6)={summary['tier1_static']['crossover_L20_b1_midplane_med_rel_err_rho_ge_6']:.4f}, axion_tail(rho>=30)={summary['tier1_static']['crossover_L20_b1_axion_tail_rel_err_rho_ge_30']:.4f}")
    print("\n=== b5_crit Brackets on S^1 ===")
    for k, v in summary["b5_crit"].items():
        print(f"  {k:18s}: b5_frac={v['b5_frac_crit']} ± {v['b5_frac_err']}  b5_phys={v['b5_phys_crit']}  P_eff={v['P_eff_geom']}  pts={v['points']}")
    print("\n=== Control-Subtracted Radiation (W_k wave zone) ===")
    for k, v in rad.items():
        fw = v["frac_W_pos"]
        print(f"  {k:22s}: dE0={v['E_pair_minus_2single_t0']:+.2f}  W_frac: a0={fw['W_ka0']:.3f} kk_ax={fw['W_kkka']:.3f} gam0={fw['W_kg0']:.3f} kk_gam={fw['W_kkkg']:.3f} core={fw['W_kc']:.3f}")
    print("\n=== Reconnect4D Outcomes ===")
    for name, r in sorted(recs.items()):
        print(f"  {name:26s}: {r['outcome']:15s} E0={r['E0']:6.1f} dE={r['dE_rel_max']:.1e} g={r['gauss_max']:.1e} Eg0={r['E_gam0_max']:.3f} xp/yp=({r['xp_end']:.2f},{r['yp_end']:.2f})")


if __name__ == "__main__":
    main()
