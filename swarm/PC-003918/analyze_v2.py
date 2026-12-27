"""Physics-informed, strictly causal, leak-free feature extraction & evaluation
for 2D diamond Random Fuse Network (RFN) and mean-field DFBM creep rupture.

Includes:
- Exact union-find crack cluster tracking with periodic x-wrapping
- Fracture-mechanics spatial proxies: sum_c (a_c/L)^2, 1D harmonic-series G_1d,
  ligament width, aspect ratio, layer IPR/entropy, box max, coalescence, active trigger
- Pure scale-free localization ratios (SPACE_NORM) decoupled from damage count
- Avalanche stats incl. Gini/Kolkata indices (Kanuri-Roy-Biswas 2024)
- Timing/rank-persistence/Omori acceleration stats (Verano-Espitia et al. 2025)
- Sample-level GroupKFold CV with strongly regularized HGB, RF, and spline-Ridge
- Calendar-time causal checkpoints t_q (surviving samples t_f > t_q)
- Paired sample-level bootstrap SEs, horizon AUROC, and linear-space Hiemer s_ML
"""
import json
import os
import sys
import numpy as np
import pandas as pd
from numba import njit
from scipy import stats
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge, LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer, StandardScaler

EV_DTYPE = np.dtype([
    ("t", "<f8"), ("dt", "<f8"), ("G", "<f8"),
    ("s", "<i4"), ("nbrok", "<i4"), ("trig_bond", "<i4"), ("trig_isl", "<i4"),
])
BR_DTYPE = np.dtype([("bond_id", "<i4"), ("ev_id", "<i4")])


def load_dataset(prefix, has_bonds=True):
    meta = pd.read_csv(prefix + "_meta.csv")
    evs = np.fromfile(prefix + "_events.bin", dtype=EV_DTYPE)
    brs = np.fromfile(prefix + "_broken.bin", dtype=BR_DTYPE)
    bonds = None
    L = 0
    Nb = 0
    if has_bonds and os.path.exists(prefix + "_bonds.bin"):
        with open(prefix + "_bonds.bin", "rb") as f:
            hdr = np.frombuffer(f.read(8), dtype="<i4")
            L, Nb = int(hdr[0]), int(hdr[1])
            dt_b = np.dtype([("x", "<f8"), ("y", "<f8"), ("layer", "<i4"),
                             ("dir", "<i4"), ("u", "<i4"), ("v", "<i4")])
            bonds = np.frombuffer(f.read(), dtype=dt_b).copy()
    return meta, evs, brs, bonds, L, Nb


@njit
def dsu_find(parent, dx_rel, x):
    acc = 0.0
    cur = x
    while parent[cur] != cur:
        acc += dx_rel[cur]
        cur = parent[cur]
    root = cur
    cur = x
    rem = acc
    while parent[cur] != root:
        nxt = parent[cur]
        old_dx = dx_rel[cur]
        parent[cur] = root
        dx_rel[cur] = rem
        rem -= old_dx
        cur = nxt
    return root, acc


@njit
def gini_and_kolkata(arr_sorted):
    n = arr_sorted.shape[0]
    if n == 0:
        return 0.0, 0.5
    tot = 0.0
    wsum = 0.0
    for i in range(n):
        tot += arr_sorted[i]
        wsum += (2.0 * (i + 1) - n - 1.0) * arr_sorted[i]
    if tot <= 0.0:
        return 0.0, 0.5
    g = wsum / (n * tot)
    prev_p = 0.0
    prev_f = -1.0
    cum = 0.0
    k = 0.5
    for i in range(n):
        cum += arr_sorted[i]
        p = (i + 1.0) / n
        f = cum / tot + p - 1.0
        if f >= 0.0:
            denom = f - prev_f
            if denom > 0.0:
                k = prev_p + (-prev_f) / denom * (p - prev_p)
            else:
                k = p
            break
        prev_p = p
        prev_f = f
    return g, k


@njit
def _extract_sample(
    ev_t, ev_dt, ev_G, ev_s, ev_nbrok, ev_trig,
    br_bond, br_ev,
    bx, by, blayer, bu, bv,
    L, Nb, I_load, G0,
    has_space, perm
):
    """Return (M, 64) causal feature matrix right after each thermal event j=0..M-1."""
    M = ev_t.shape[0]
    N_FEAT = 64
    out = np.zeros((M, N_FEAT), dtype=np.float64)
    if M == 0:
        return out

    N_nodes = L * (L + 1)
    parent = np.arange(N_nodes, dtype=np.int64)
    dx_rel = np.zeros(N_nodes, dtype=np.float64)
    c_minx = np.zeros(N_nodes, dtype=np.float64)
    c_maxx = np.zeros(N_nodes, dtype=np.float64)
    c_miny = np.zeros(N_nodes, dtype=np.float64)
    c_maxy = np.zeros(N_nodes, dtype=np.float64)
    c_size = np.zeros(N_nodes, dtype=np.int64)
    c_wrap = np.zeros(N_nodes, dtype=np.int64)
    node_deg = np.zeros(N_nodes, dtype=np.int64)
    for n in range(N_nodes):
        yn = n // L
        c_miny[n] = yn
        c_maxy[n] = yn

    layer_cnt = np.zeros(L, dtype=np.int64)
    col_cnt = np.zeros(L, dtype=np.int64)
    grid_cnt = np.zeros((L, L), dtype=np.int64)

    n_brok = 0
    n_clusters = 0
    max_cl_size = 0
    max_cl_root = -1
    max_cl_dx = 0.0
    max_cl_dy = 0.0
    second_cl_size = 0
    sum_cl_s2 = 0.0
    sum_cl_dx2 = 0.0   # sum over clusters of (horizontal crack span)^2!

    max_br = br_bond.shape[0]
    br_xs = np.zeros(max_br, dtype=np.float64)
    br_ys = np.zeros(max_br, dtype=np.float64)
    br_u_arr = np.zeros(max_br, dtype=np.int64)
    br_v_arr = np.zeros(max_br, dtype=np.int64)
    br_ptr = 0
    half_L = 0.5 * L
    b_q = L // 4 if L >= 8 else 2

    n_s_gt1 = 0
    n_s_ge3 = 0
    n_s_ge10 = 0
    s_max = 0
    s_sum = 0.0
    s_sum2 = 0.0
    s_hist = np.zeros(M, dtype=np.float64)
    s_tmp = np.zeros(M, dtype=np.float64)
    dt_sum = 0.0
    dt_sum2 = 0.0
    ldt_sum = 0.0
    ldt_sum2 = 0.0
    dt_min = 1e300
    dt_max = 0.0
    log_j_sum = 0.0
    log_j2_sum = 0.0
    log_j_ldt_sum = 0.0
    t_prev = 0.0
    t1 = ev_t[0]
    log_t1 = np.log(max(t1, 1e-300))

    prev_G = G0
    V0 = I_load / G0

    for ev_target in range(-1, M):
        while br_ptr < max_br and br_ev[br_ptr] == ev_target:
            raw_b = br_bond[br_ptr]
            b = perm[raw_b] if has_space else raw_b
            if has_space:
                u = bu[b]
                v = bv[b]
                x = bx[b]
                y = by[b]
                ly = blayer[b]
                br_xs[n_brok] = x
                br_ys[n_brok] = y
                br_u_arr[n_brok] = u
                br_v_arr[n_brok] = v

                layer_cnt[ly] += 1
                ix = int(x) % L
                col_cnt[ix] += 1
                grid_cnt[ly, ix] += 1
                node_deg[u] += 1
                node_deg[v] += 1

                yu = u // L
                yv = v // L
                xu = (u % L) + (0.5 if (yu % 2) == 1 else 0.0)
                xv = (v % L) + (0.5 if (yv % 2) == 1 else 0.0)
                step = xv - xu
                if step > half_L:
                    step -= L
                elif step <= -half_L:
                    step += L

                ru, oxu = dsu_find(parent, dx_rel, u)
                rv, oxv = dsu_find(parent, dx_rel, v)

                if ru == rv:
                    old_dx = float(L) if c_wrap[ru] == 1 else min(float(L), c_maxx[ru] - c_minx[ru])
                    sum_cl_s2 -= c_size[ru] * c_size[ru]
                    sum_cl_dx2 -= old_dx * old_dx
                    c_size[ru] += 1
                    sum_cl_s2 += c_size[ru] * c_size[ru]
                    if abs((oxu + step) - oxv) > 0.1:
                        c_wrap[ru] = 1
                    new_dx = float(L) if c_wrap[ru] == 1 else min(float(L), c_maxx[ru] - c_minx[ru])
                    sum_cl_dx2 += new_dx * new_dx
                    rr = ru
                else:
                    su = c_size[ru]
                    sv = c_size[rv]
                    old_dxu = (float(L) if c_wrap[ru] == 1 else min(float(L), c_maxx[ru] - c_minx[ru])) if su > 0 else 0.0
                    old_dxv = (float(L) if c_wrap[rv] == 1 else min(float(L), c_maxx[rv] - c_minx[rv])) if sv > 0 else 0.0
                    if su == 0 and sv == 0:
                        n_clusters += 1
                    elif su > 0 and sv > 0:
                        n_clusters -= 1
                    sum_cl_s2 -= su * su + sv * sv
                    sum_cl_dx2 -= old_dxu * old_dxu + old_dxv * old_dxv
                    shift = oxu + step - oxv
                    parent[rv] = ru
                    dx_rel[rv] = shift
                    if sv == 0:
                        c_minx[ru] = min(c_minx[ru], shift)
                        c_maxx[ru] = max(c_maxx[ru], shift)
                        c_miny[ru] = min(c_miny[ru], c_miny[rv])
                        c_maxy[ru] = max(c_maxy[ru], c_maxy[rv])
                    elif su == 0:
                        c_minx[ru] = min(0.0, c_minx[rv] + shift)
                        c_maxx[ru] = max(0.0, c_maxx[rv] + shift)
                        c_miny[ru] = min(c_miny[ru], c_miny[rv])
                        c_maxy[ru] = max(c_maxy[ru], c_maxy[rv])
                    else:
                        c_minx[ru] = min(c_minx[ru], c_minx[rv] + shift)
                        c_maxx[ru] = max(c_maxx[ru], c_maxx[rv] + shift)
                        c_miny[ru] = min(c_miny[ru], c_miny[rv])
                        c_maxy[ru] = max(c_maxy[ru], c_maxy[rv])
                    c_wrap[ru] = 1 if (c_wrap[ru] == 1 or c_wrap[rv] == 1) else 0
                    c_size[ru] = su + sv + 1
                    c_size[rv] = 0
                    sum_cl_s2 += c_size[ru] * c_size[ru]
                    new_dx = float(L) if c_wrap[ru] == 1 else min(float(L), c_maxx[ru] - c_minx[ru])
                    sum_cl_dx2 += new_dx * new_dx
                    rr = ru

                if c_size[rr] >= max_cl_size:
                    if rr != max_cl_root and max_cl_size > second_cl_size:
                        second_cl_size = max_cl_size
                    max_cl_size = c_size[rr]
                    max_cl_root = rr
                    max_cl_dx = float(L) if c_wrap[rr] == 1 else min(float(L), c_maxx[rr] - c_minx[rr])
                    max_cl_dy = c_maxy[rr] - c_miny[rr]
                elif c_size[rr] > second_cl_size:
                    second_cl_size = c_size[rr]
            n_brok += 1
            br_ptr += 1

        if ev_target < 0:
            continue

        j = ev_target
        t = ev_t[j]
        dt = ev_dt[j]
        G = ev_G[j]
        s = ev_s[j]
        log_t = np.log(max(t, 1e-300))
        log_dt = np.log(max(dt, 1e-300))

        # --- BASE_LT (0..2) ---
        out[j, 0] = I_load
        out[j, 1] = t
        out[j, 2] = log_t

        # --- MACRO_V_STATIC (3..9) ---
        V = I_load / max(G, 1e-12)
        dG = G0 - G
        frac_dG = dG / G0
        V_ratio = V / V0
        out[j, 3] = G
        out[j, 4] = V
        out[j, 5] = dG
        out[j, 6] = frac_dG
        out[j, 7] = V_ratio
        out[j, 8] = np.log(max(V_ratio, 1e-12))
        out[j, 9] = np.log(max(dG, 1e-12))

        # --- MACRO_V_RATE (10..12) ---
        dV_dt_last = (V - I_load / max(prev_G, 1e-12)) / max(dt, 1e-300)
        prev_G = G
        j5 = j - 5 if j >= 5 else 0
        G_j5 = ev_G[j5] if j >= 5 else G0
        t_j5 = ev_t[j5] if j >= 5 else 0.0
        dV_dt_5 = (V - I_load / max(G_j5, 1e-12)) / max(t - t_j5, 1e-300)
        j10 = j - 10 if j >= 10 else 0
        G_j10 = ev_G[j10] if j >= 10 else G0
        t_j10 = ev_t[j10] if j >= 10 else 0.0
        dV_dt_10 = (V - I_load / max(G_j10, 1e-12)) / max(t - t_j10, 1e-300)
        out[j, 10] = np.log1p(max(dV_dt_last, 0.0))
        out[j, 11] = np.log1p(max(dV_dt_5, 0.0))
        out[j, 12] = np.log1p(max(dV_dt_10, 0.0))

        # --- COUNT (13..15) ---
        out[j, 13] = float(j + 1)
        out[j, 14] = float(ev_nbrok[j])
        out[j, 15] = float(ev_nbrok[j]) / float(Nb) if Nb > 0 else 0.0

        # --- TIMING (16..31) ---
        dt_sum += dt
        dt_sum2 += dt * dt
        ldt_sum += log_dt
        ldt_sum2 += log_dt * log_dt
        if dt < dt_min:
            dt_min = dt
        if dt > dt_max:
            dt_max = dt
        cnt = float(j + 1)
        lj = np.log(cnt)
        log_j_sum += lj
        log_j2_sum += lj * lj
        log_j_ldt_sum += lj * log_dt
        dt_mean = dt_sum / cnt
        dt_std = np.sqrt(max(0.0, dt_sum2 / cnt - dt_mean * dt_mean))
        ldt_mean = ldt_sum / cnt
        ldt_std = np.sqrt(max(0.0, ldt_sum2 / cnt - ldt_mean * ldt_mean))
        r_j = dt / max(t_prev, 1e-300) if j > 0 else 1.0
        t_prev = t
        w5_start = j - 4 if j >= 4 else 0
        t_w5 = ev_t[w5_start - 1] if w5_start > 0 else 0.0
        rate5 = (j - w5_start + 1.0) / max(t - t_w5, 1e-300)
        w10_start = j - 9 if j >= 9 else 0
        t_w10 = ev_t[w10_start - 1] if w10_start > 0 else 0.0
        rate10 = (j - w10_start + 1.0) / max(t - t_w10, 1e-300)
        rate_all = cnt / max(t, 1e-300)
        denom_sl = log_j2_sum - log_j_sum * log_j_sum / cnt
        dt_slope = (log_j_ldt_sum - log_j_sum * ldt_sum / cnt) / denom_sl if (j >= 2 and denom_sl > 1e-12) else 0.0

        out[j, 16] = log_t1
        out[j, 17] = log_t - log_t1
        out[j, 18] = log_dt
        out[j, 19] = np.log(max(dt_mean, 1e-300))
        out[j, 20] = ldt_mean
        out[j, 21] = ldt_std
        out[j, 22] = dt_std / max(dt_mean, 1e-300)
        out[j, 23] = np.log(max(dt_min, 1e-300))
        out[j, 24] = np.log(max(dt_max, 1e-300))
        out[j, 25] = np.log(max(r_j, 1e-300))
        out[j, 26] = np.log(max(r_j * cnt, 1e-300))
        out[j, 27] = np.log(max(rate5, 1e-300))
        out[j, 28] = np.log(max(rate10, 1e-300))
        out[j, 29] = np.log(max(rate5 / max(rate_all, 1e-300), 1e-300))
        out[j, 30] = dt_slope
        out[j, 31] = np.log(max(dt / max(dt_mean, 1e-300), 1e-300))

        # --- AVAL (32..43) ---
        s_hist[j] = float(s)
        s_sum += s
        s_sum2 += float(s) * float(s)
        if s > s_max:
            s_max = s
        if s > 1:
            n_s_gt1 += 1
        if s >= 3:
            n_s_ge3 += 1
        if s >= 10:
            n_s_ge10 += 1
        s_mean = s_sum / cnt
        s_std = np.sqrt(max(0.0, s_sum2 / cnt - s_mean * s_mean))
        r5_sum = 0.0
        r5_max = 0.0
        for m in range(w5_start, j + 1):
            r5_sum += s_hist[m]
            if s_hist[m] > r5_max:
                r5_max = s_hist[m]
        r5_mean = r5_sum / (j - w5_start + 1.0)
        r10_sum = 0.0
        for m in range(w10_start, j + 1):
            r10_sum += s_hist[m]
        r10_mean = r10_sum / (j - w10_start + 1.0)
        for m in range(j + 1):
            s_tmp[m] = s_hist[m]
        s_slice = s_tmp[:j + 1]
        s_slice.sort()
        g_s, k_s = gini_and_kolkata(s_slice)

        out[j, 32] = np.log(float(s))
        out[j, 33] = np.log(float(s_max))
        out[j, 34] = s_mean
        out[j, 35] = s_std
        out[j, 36] = n_s_gt1 / cnt
        out[j, 37] = n_s_ge3 / cnt
        out[j, 38] = n_s_ge10 / cnt
        out[j, 39] = r5_mean
        out[j, 40] = r10_mean
        out[j, 41] = np.log(max(r5_max, 1.0))
        out[j, 42] = g_s
        out[j, 43] = k_s - g_s  # distance to Gini-Kolkata crossing (Kanuri-Roy-Biswas 2024)

        # --- SPACE (44..54) + SPACE_NORM (55..63) ---
        if has_space and n_brok > 0:
            max_ly = 0
            max_ly2 = 0
            max_ly4 = 0
            ly_ipr = 0.0
            ly_ent = 0.0
            r_sum = 0.0
            for y_i in range(L):
                cy = layer_cnt[y_i]
                if cy > max_ly:
                    max_ly = cy
                p_y = cy / float(n_brok)
                if p_y > 0.0:
                    ly_ipr += p_y * p_y
                    ly_ent -= p_y * np.log(p_y)
                s2 = cy + (layer_cnt[y_i + 1] if y_i + 1 < L else 0)
                if s2 > max_ly2:
                    max_ly2 = s2
                s4 = 0
                for dy in range(4):
                    if y_i + dy < L:
                        s4 += layer_cnt[y_i + dy]
                if s4 > max_ly4:
                    max_ly4 = s4
                intact = max(2.0 * L - float(cy), 0.5)
                r_sum += (2.0 * L) / intact
            G_1d = 2.0 * float(L) / r_sum
            max_col = 0
            for x_i in range(L):
                if col_cnt[x_i] > max_col:
                    max_col = col_cnt[x_i]
            max_box = 0
            for y0 in range(L - b_q + 1):
                for x0 in range(L):
                    bs = 0
                    for dy in range(b_q):
                        for dx in range(b_q):
                            bs += grid_cnt[y0 + dy, (x0 + dx) % L]
                    if bs > max_box:
                        max_box = bs
            n_adj = 0
            for bi in range(n_brok):
                if node_deg[br_u_arr[bi]] >= 2 or node_deg[br_v_arr[bi]] >= 2:
                    n_adj += 1
            nn_frac = n_adj / float(n_brok)
            tb = perm[ev_trig[j]]
            trig_layer_frac = layer_cnt[blayer[tb]] / float(n_brok)
            ru_t, _ = dsu_find(parent, dx_rel, bu[tb])
            trig_in_maxcl = 1.0 if ru_t == max_cl_root else 0.0
            r5_b0 = n_brok - 5 if n_brok >= 5 else 0
            d_acc = 0.0
            d_cnt = 0
            for a_i in range(r5_b0, n_brok):
                for b_i in range(a_i + 1, n_brok):
                    dx_ = abs(br_xs[a_i] - br_xs[b_i])
                    if dx_ > half_L:
                        dx_ = L - dx_
                    dy_ = br_ys[a_i] - br_ys[b_i]
                    d_acc += np.sqrt(dx_ * dx_ + dy_ * dy_)
                    d_cnt += 1
            r5_dist = (d_acc / d_cnt) / float(L) if d_cnt > 0 else 0.0

            # Magnitude-carrying spatial/fracture features (44..54)
            out[j, 44] = float(max_cl_size)
            out[j, 45] = max_cl_dx / float(L)
            out[j, 46] = max_cl_dx / max(float(L) - max_cl_dx, 0.5)
            out[j, 47] = max_cl_dy / float(L)
            out[j, 48] = float(second_cl_size)
            out[j, 49] = float(n_clusters)
            out[j, 50] = sum_cl_s2 / float(n_brok)
            out[j, 51] = sum_cl_dx2 / (float(L) * float(L))   # dilute-crack compliance proxy!
            out[j, 52] = np.log(max(2.0 / G_1d, 1e-12))       # 1D series-layer conductance loss!
            out[j, 53] = float(max_ly) / (2.0 * L)
            out[j, 54] = float(max_ly2) / (4.0 * L)
            # Scale-free localization / concentration ratios (55..63)
            out[j, 55] = float(max_cl_size) / float(n_brok)
            out[j, 56] = max_cl_dx / (max_cl_dy + 0.5)
            out[j, 57] = ly_ipr * L
            out[j, 58] = ly_ent / np.log(float(L))
            out[j, 59] = float(max_col) / float(2 * L)
            out[j, 60] = float(max_box) / float(n_brok)
            out[j, 61] = nn_frac
            out[j, 62] = r5_dist
            out[j, 63] = trig_in_maxcl
    return out


FEAT_NAMES = [
    "I_load", "t", "log_t",
    "G", "V", "dG", "frac_dG", "V_ratio", "log_V_ratio", "log_dG",
    "log1p_dVdt_last", "log1p_dVdt_5", "log1p_dVdt_10",
    "n_ev", "n_broken", "damage_frac",
    "log_t1", "log_t_over_t1", "log_dt_last", "log_dt_mean", "ldt_mean", "ldt_std", "dt_cv",
    "log_dt_min", "log_dt_max", "log_rj", "log_rj_j", "log_rate5", "log_rate10",
    "log_rate_ratio5", "dt_slope_logj", "log_dt_over_mean",
    "log_s_last", "log_s_max", "s_mean", "s_std", "s_gt1_frac", "s_ge3_frac", "s_ge10_frac",
    "s_r5_mean", "s_r10_mean", "log_s_r5_max", "s_gini", "s_kg_gap",
    "max_cl_size", "max_cl_dx_frac", "max_cl_dx_lig", "max_cl_dy_frac", "second_cl_size",
    "n_clusters", "cl_suscept", "sum_cl_dx2_L2", "G1d_log_loss", "max_layer_frac", "max_layer2_frac",
    "max_cl_loc_ratio", "max_cl_aspect", "layer_ipr_norm", "layer_ent_norm", "max_col_frac",
    "max_box_frac", "nn_frac", "r5_dist_L", "trig_in_maxcl",
]

FEATURE_SETS = {
    "BASE_LT": list(range(0, 3)),
    "COUNT": list(range(0, 3)) + list(range(13, 16)),
    "TIMING": list(range(0, 3)) + list(range(16, 32)),
    "AVAL_ONLY": list(range(0, 3)) + list(range(32, 44)),
    "AVAL": list(range(0, 3)) + list(range(13, 16)) + list(range(32, 44)),
    "SPACE_ONLY": list(range(0, 3)) + list(range(44, 64)),
    "SPACE_NORM": list(range(0, 3)) + list(range(55, 64)),
    "COUNT+SPACE_NORM": list(range(0, 3)) + list(range(13, 16)) + list(range(55, 64)),
    "SPACE_FRAC": list(range(0, 3)) + [14, 45, 46, 51, 52, 53],
    "HIST_NO_V": list(range(0, 3)) + list(range(13, 64)),
    "MACRO_V_STAT": list(range(0, 10)),
    "MACRO_V": list(range(0, 13)),
    "MACRO_VS+COUNT": list(range(0, 10)) + list(range(13, 16)),
    "MACRO_VS+TIMING": list(range(0, 10)) + list(range(16, 32)),
    "MACRO_VS+AVAL": list(range(0, 10)) + list(range(32, 44)),
    "MACRO_VS+SPACE": list(range(0, 10)) + list(range(44, 64)),
    "MACRO_VS+HIST": list(range(0, 10)) + list(range(13, 64)),
    "MACRO_V+TIMING": list(range(0, 13)) + list(range(16, 32)),
    "MACRO_V+AVAL": list(range(0, 13)) + list(range(32, 44)),
    "MACRO_V+SPACE": list(range(0, 13)) + list(range(44, 64)),
    "MACRO_V+SPACE_NORM": list(range(0, 13)) + list(range(55, 64)),
    "FULL": list(range(0, 64)),
}


def build_event_table(prefix, shuffle_space=False, shuffle_seed=999, has_space=True):
    meta, evs, brs, bonds, L, Nb = load_dataset(prefix, has_bonds=has_space)
    if not has_space or bonds is None:
        has_space = False
        L = 1
        Nb = int(meta["n_total"].max())
        bx = by = np.zeros(1, dtype=np.float64)
        blayer = bu = bv = np.zeros(1, dtype=np.int64)
    else:
        bx = bonds["x"].astype(np.float64)
        by = bonds["y"].astype(np.float64)
        blayer = bonds["layer"].astype(np.int64)
        bu = bonds["u"].astype(np.int64)
        bv = bonds["v"].astype(np.int64)

    rng = np.random.default_rng(shuffle_seed)
    X_list, y_rem_list, y_log_list, sid_list, frac_list, ev_idx_list, tf_list = [], [], [], [], [], [], []
    for row in meta.itertuples(index=False):
        if row.imm_fail == 1 or row.ev_count <= 1:
            continue
        ec = int(row.ev_count)
        eo = int(row.ev_offset)
        bc = int(row.brok_count)
        bo = int(row.brok_offset)
        e_sl = evs[eo:eo + ec]
        b_sl = brs[bo:bo + bc]
        perm = rng.permutation(Nb).astype(np.int64) if (has_space and shuffle_space) else np.arange(Nb, dtype=np.int64)
        X_s = _extract_sample(
            e_sl["t"], e_sl["dt"], e_sl["G"], e_sl["s"], e_sl["nbrok"], e_sl["trig_bond"],
            b_sl["bond_id"], b_sl["ev_id"],
            bx, by, blayer, bu, bv, L, Nb, float(row.I_load), 2.0, has_space, perm,
        )
        X_s = X_s[:-1]
        t_arr = e_sl["t"][:-1]
        rem = row.t_fail - t_arr
        keep = rem > 0.0
        if not np.any(keep):
            continue
        X_list.append(X_s[keep])
        y_rem_list.append(rem[keep])
        y_log_list.append(np.log(rem[keep]))
        sid_list.append(np.full(int(np.sum(keep)), int(row.sample_id), dtype=np.int64))
        frac_list.append(t_arr[keep] / row.t_fail)
        ev_idx_list.append(np.arange(ec - 1, dtype=np.int64)[keep] + 1)
        tf_list.append(np.full(int(np.sum(keep)), float(row.t_fail), dtype=np.float64))

    return dict(
        X=np.vstack(X_list), y_rem=np.concatenate(y_rem_list), y_log=np.concatenate(y_log_list),
        sid=np.concatenate(sid_list), frac=np.concatenate(frac_list), ev_idx=np.concatenate(ev_idx_list),
        tf=np.concatenate(tf_list), meta=meta,
    )


def build_time_checkpoints(data, quantiles=(0.1, 0.25, 0.5, 0.75, 0.9)):
    meta = data["meta"]
    ok = meta[(meta["imm_fail"] == 0) & (meta["ev_count"] > 1)]
    t_qs = np.quantile(ok["t_fail"].values, quantiles)
    X, sid = data["X"], data["sid"]
    t_col = X[:, 1]
    order = np.argsort(sid, kind="stable")
    sid_s = sid[order]
    splits = np.searchsorted(sid_s, ok["sample_id"].values, side="left")
    ends = np.searchsorted(sid_s, ok["sample_id"].values, side="right")
    ckpts = {}
    for q, tq in zip(quantiles, t_qs):
        rows_X, rows_ylog, rows_yrem, rows_sid, rows_tf = [], [], [], [], []
        for idx, row in enumerate(ok.itertuples(index=False)):
            if row.t_fail <= tq:
                continue
            sl = order[splits[idx]:ends[idx]]
            pos = int(np.searchsorted(t_col[sl], tq, side="right")) - 1
            if pos >= 0:
                xv = X[sl[pos]].copy()
            else:
                xv = np.zeros(X.shape[1], dtype=np.float64)
                xv[0] = float(row.I_load)
                xv[3] = 2.0
                xv[4] = float(row.I_load) / 2.0
                xv[7] = 1.0
                xv[16] = np.log(max(tq, 1e-300))
                xv[58] = 1.0
            xv[1] = tq
            xv[2] = np.log(max(tq, 1e-300))
            rem = row.t_fail - tq
            rows_X.append(xv); rows_ylog.append(np.log(rem)); rows_yrem.append(rem)
            rows_sid.append(int(row.sample_id)); rows_tf.append(float(row.t_fail))
        ckpts[float(q)] = dict(t_q=float(tq), X=np.array(rows_X), y_log=np.array(rows_ylog),
                               y_rem=np.array(rows_yrem), sid=np.array(rows_sid), tf=np.array(rows_tf))
    return ckpts


def eval_cv(X, y_log, sid, feature_sets, model_type="hgb", n_splits=5, seed=42, sample_equal=True, is_ckpt=False):
    gkf = GroupKFold(n_splits=n_splits)
    folds = list(gkf.split(X, y_log, groups=sid))
    n = len(y_log)
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    if sample_equal:
        sw = 1.0 / cnts[inv]
        sw *= len(uniq) / np.sum(sw)
    else:
        sw = np.ones(n, dtype=np.float64)

    def make_model(ncols):
        if model_type == "hgb":
            if is_ckpt:
                leaf = max(12, n // 25)
                return HistGradientBoostingRegressor(
                    max_iter=80, max_depth=3, learning_rate=0.04,
                    min_samples_leaf=leaf, l2_regularization=20.0, random_state=seed,
                )
            leaf = max(200, int(len(uniq) * 0.8))  # ~1+ effective sample per leaf!
            return HistGradientBoostingRegressor(
                max_iter=100, max_depth=3, learning_rate=0.05,
                min_samples_leaf=leaf, l2_regularization=40.0,
                max_features=min(1.0, max(0.5, 10.0 / max(ncols, 1))), random_state=seed,
            )
        elif model_type == "rf":
            return RandomForestRegressor(
                n_estimators=100, min_samples_leaf=max(50, len(y_log) // 200),
                max_features="sqrt", n_jobs=1, random_state=seed,
            )
        elif model_type == "ridge":
            return make_pipeline(StandardScaler(), Ridge(alpha=100.0 if not is_ckpt else 30.0))
        raise ValueError(model_type)

    results, oofs = {}, {}
    rng = np.random.default_rng(seed)
    for name, cols in feature_sets.items():
        oof = np.zeros(n, dtype=np.float64)
        for tr, te in folds:
            m = make_model(len(cols))
            if model_type == "ridge":
                m.fit(X[tr][:, cols], y_log[tr])
            else:
                m.fit(X[tr][:, cols], y_log[tr], sample_weight=sw[tr])
            oof[te] = m.predict(X[te][:, cols])
        oofs[name] = oof
        ybar = np.sum(sw * y_log) / np.sum(sw)
        ss_tot = np.sum(sw * (y_log - ybar) ** 2)
        ss_res = np.sum(sw * (y_log - oof) ** 2)
        results[name] = dict(
            r2_log=float(1.0 - ss_res / ss_tot),
            mae_log=float(np.sum(sw * np.abs(y_log - oof)) / np.sum(sw)),
            rmse_log=float(np.sqrt(ss_res / np.sum(sw))),
        )

    # Paired sample-level bootstrap SEs
    def sample_agg(pred):
        se = np.zeros(len(uniq)); ae = np.zeros(len(uniq)); st = np.zeros(len(uniq))
        ybar = np.sum(sw * y_log) / np.sum(sw)
        np.add.at(se, inv, sw * (y_log - pred) ** 2)
        np.add.at(ae, inv, sw * np.abs(y_log - pred))
        np.add.at(st, inv, sw * (y_log - ybar) ** 2)
        return se, ae, st

    se_b, ae_b, st_a = sample_agg(oofs["BASE_LT"])
    has_c = "COUNT" in oofs
    se_c, ae_c, _ = sample_agg(oofs["COUNT"]) if has_c else (se_b, ae_b, st_a)
    has_v = "MACRO_V" in oofs
    se_v, ae_v, _ = sample_agg(oofs["MACRO_V"]) if has_v else (se_b, ae_b, st_a)
    ns = len(uniq)
    bidx = rng.integers(0, ns, size=(1000, ns))
    st_b = st_a[bidx].sum(axis=1)
    r2_bb = 1.0 - se_b[bidx].sum(axis=1) / st_b
    mae_bb = ae_b[bidx].sum(axis=1) / ns
    r2_cb = 1.0 - se_c[bidx].sum(axis=1) / st_b
    mae_cb = ae_c[bidx].sum(axis=1) / ns
    r2_vb = 1.0 - se_v[bidx].sum(axis=1) / st_b
    mae_vb = ae_v[bidx].sum(axis=1) / ns
    for name in feature_sets:
        se_m, ae_m, _ = sample_agg(oofs[name])
        r2_mb = 1.0 - se_m[bidx].sum(axis=1) / st_b
        mae_mb = ae_m[bidx].sum(axis=1) / ns
        results[name]["dR2_B"] = float(results[name]["r2_log"] - results["BASE_LT"]["r2_log"])
        results[name]["dR2_B_se"] = float(np.std(r2_mb - r2_bb))
        results[name]["sMAE_B"] = float(1.0 - results[name]["mae_log"] / results["BASE_LT"]["mae_log"])
        results[name]["sMAE_B_se"] = float(np.std(1.0 - mae_mb / mae_bb))
        if has_c:
            results[name]["dR2_C"] = float(results[name]["r2_log"] - results["COUNT"]["r2_log"])
            results[name]["dR2_C_se"] = float(np.std(r2_mb - r2_cb))
            results[name]["sMAE_C"] = float(1.0 - results[name]["mae_log"] / results["COUNT"]["mae_log"])
            results[name]["sMAE_C_se"] = float(np.std(1.0 - mae_mb / mae_cb))
        if has_v:
            results[name]["dR2_V"] = float(results[name]["r2_log"] - results["MACRO_V"]["r2_log"])
            results[name]["dR2_V_se"] = float(np.std(r2_mb - r2_vb))
            results[name]["sMAE_V"] = float(1.0 - results[name]["mae_log"] / results["MACRO_V"]["mae_log"])
            results[name]["sMAE_V_se"] = float(np.std(1.0 - mae_mb / mae_vb))
    return results, oofs


def rank_persistence(data, js=(1, 2, 5, 10, 20, 50)):
    X, ev_idx, tf = data["X"], data["ev_idx"], data["tf"]
    t_col = X[:, 1]
    out = {}
    for j in js:
        m = ev_idx == j
        if np.sum(m) < 30:
            continue
        ltj = np.log(np.maximum(t_col[m], 1e-300))
        ltf = np.log(np.maximum(tf[m], 1e-300))
        rho, p = stats.spearmanr(ltj, ltf)
        sl, _, _, _, se_sl = stats.linregress(ltj, ltf)
        lrem = np.log(np.maximum(tf[m] - t_col[m], 1e-300))
        rr, pr = stats.spearmanr(ltj, lrem)
        out[str(j)] = dict(
            n=int(np.sum(m)), spearman_tf=float(rho), p_tf=float(p),
            theta_fit=float(sl), theta_se=float(se_sl),
            theta_pred=float(np.std(ltf) / np.std(ltj)) if np.std(ltj) > 0 else np.nan,
            spearman_rem=float(rr), p_rem=float(pr),
        )
    return out


def paired_r2_diff_se(y_log, sid, pred_a, pred_b, seed=42, n_boot=1000, sample_equal=True):
    """Paired sample-level bootstrap SE for R2(pred_a) - R2(pred_b) on identical samples."""
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    if sample_equal:
        sw = 1.0 / cnts[inv]
        sw *= len(uniq) / np.sum(sw)
    else:
        sw = np.ones(len(y_log), dtype=np.float64)
    ybar = np.sum(sw * y_log) / np.sum(sw)
    ns = len(uniq)
    se_a = np.zeros(ns); se_b = np.zeros(ns); st_a = np.zeros(ns)
    np.add.at(se_a, inv, sw * (y_log - pred_a) ** 2)
    np.add.at(se_b, inv, sw * (y_log - pred_b) ** 2)
    np.add.at(st_a, inv, sw * (y_log - ybar) ** 2)
    rng = np.random.default_rng(seed)
    bidx = rng.integers(0, ns, size=(n_boot, ns))
    st_b = st_a[bidx].sum(axis=1)
    r2_a = 1.0 - se_a[bidx].sum(axis=1) / st_b
    r2_b = 1.0 - se_b[bidx].sum(axis=1) / st_b
    diff = float((1.0 - se_a.sum() / st_a.sum()) - (1.0 - se_b.sum() / st_a.sum()))
    return diff, float(np.std(r2_a - r2_b))


def analyze_prefix(prefix, out_json, model_type="hgb", has_space=True, do_shuffle=True, do_ckpt=True):
    d = build_event_table(prefix, shuffle_space=False, has_space=has_space)
    meta = d["meta"]
    ok = meta[meta["imm_fail"] == 0]
    fsets = FEATURE_SETS if has_space else {
        k: v for k, v in FEATURE_SETS.items()
        if not any(t in k for t in ("SPACE", "FRAC", "HIST", "FULL"))
    }
    if not has_space:
        fsets["HIST_NO_V"] = list(range(0, 3)) + list(range(13, 44))
        fsets["FULL"] = list(range(0, 44))

    res, oofs = eval_cv(d["X"], d["y_log"], d["sid"], fsets, model_type=model_type)
    print(f"\n=== [{os.path.basename(prefix)}] ok={len(ok)}/{len(meta)} rows={len(d['y_log'])} model={model_type} ===")
    print(f"{'FeatureSet':18s} {'R2_log':>7s} {'dR2_B':>7s} {'SE_B':>6s} {'dR2_C':>7s} {'SE_C':>6s} {'dR2_V':>7s} {'SE_V':>6s}")
    for nm in fsets:
        r = res[nm]
        print(f"{nm:18s} {r['r2_log']:7.4f} {r['dR2_B']:+7.4f} {r['dR2_B_se']:6.4f} "
              f"{r.get('dR2_C',0):+7.4f} {r.get('dR2_C_se',0):6.4f} "
              f"{r.get('dR2_V',0):+7.4f} {r.get('dR2_V_se',0):6.4f}")

    shuf_res = None
    if has_space and do_shuffle:
        ds = build_event_table(prefix, shuffle_space=True, has_space=True)
        sh_keys = ["BASE_LT", "COUNT", "SPACE_ONLY", "SPACE_NORM", "COUNT+SPACE_NORM", "SPACE_FRAC", "HIST_NO_V", "MACRO_V", "MACRO_VS+SPACE", "MACRO_V+SPACE_NORM"]
        sh_sets = {k: fsets[k] for k in sh_keys if k in fsets}
        shuf_res, shuf_oofs = eval_cv(ds["X"], ds["y_log"], ds["sid"], sh_sets, model_type=model_type)
        for nm in sh_sets:
            diff_u, se_u = paired_r2_diff_se(d["y_log"], d["sid"], oofs[nm], shuf_oofs[nm], seed=42, n_boot=1000)
            shuf_res[nm]["unshuf_minus_shuf"] = diff_u
            shuf_res[nm]["unshuf_minus_shuf_se"] = se_u
        print("  -- Shuffle-space control --")
        for nm in ["SPACE_ONLY", "SPACE_NORM", "COUNT+SPACE_NORM", "SPACE_FRAC", "HIST_NO_V", "MACRO_V+SPACE_NORM"]:
            if nm in shuf_res:
                print(f"  SHUF {nm:16s} R2={shuf_res[nm]['r2_log']:.4f} (unshuf={res[nm]['r2_log']:.4f}, "
                      f"diff={shuf_res[nm]['unshuf_minus_shuf']:+.4f}±{shuf_res[nm]['unshuf_minus_shuf_se']:.4f})")

    ck_out = {}
    if do_ckpt:
        ckpts = build_time_checkpoints(d, quantiles=(0.1, 0.25, 0.5, 0.75))
        ck_keys = [k for k in ["BASE_LT", "COUNT", "TIMING", "AVAL_ONLY", "SPACE_ONLY", "SPACE_FRAC", "HIST_NO_V", "MACRO_V_STAT", "MACRO_V", "MACRO_V+TIMING", "MACRO_V+AVAL", "MACRO_V+SPACE_NORM", "FULL"] if k in fsets]
        ck_sets = {k: fsets[k] for k in ck_keys}
        for q, ck in ckpts.items():
            if len(ck["y_log"]) < 60:
                continue
            rc, _ = eval_cv(ck["X"], ck["y_log"], ck["sid"], ck_sets, model_type=model_type, is_ckpt=True)
            ck_out[str(q)] = dict(t_q=ck["t_q"], n_surv=int(len(ck["y_log"])), metrics=rc)
            print(f"  ckpt q={q} t={ck['t_q']:.3g} n={len(ck['y_log'])}: " +
                  " ".join(f"{k}={rc[k]['r2_log']:+.3f}" for k in ["BASE_LT", "COUNT", "TIMING", "AVAL_ONLY", "SPACE_FRAC", "HIST_NO_V", "MACRO_V", "FULL"] if k in rc))

    rp = rank_persistence(d)
    # Also linear partial correlations at q=0.5
    pcorr_q50 = {}
    if do_ckpt:
        ck50 = build_time_checkpoints(d, quantiles=(0.5,))[0.5]
        if len(ck50["y_log"]) >= 50:
            Xc, yc = ck50["X"], ck50["y_log"]
            Vcols = [3, 6, 8, 11]  # G, frac_dG, log_V_ratio, log1p_dVdt_5
            Z = np.column_stack([np.ones(len(Xc)), Xc[:, Vcols]])
            yc_res = yc - Z @ np.linalg.lstsq(Z, yc, rcond=None)[0]
            Zs = np.column_stack([np.ones(len(Xc)), Xc[:, [3, 6, 8]]])  # static G/V only
            yc_res_s = yc - Zs @ np.linalg.lstsq(Zs, yc, rcond=None)[0]
            rows = []
            for i, fn in enumerate(FEAT_NAMES):
                if np.std(Xc[:, i]) < 1e-12:
                    continue
                r0, p0 = stats.spearmanr(Xc[:, i], yc)
                rs, ps = stats.spearmanr(Xc[:, i], yc_res_s)
                r1, p1 = stats.spearmanr(Xc[:, i], yc_res)
                rows.append((abs(r1), fn, float(r0), float(p0), float(rs), float(ps), float(r1), float(p1)))
            rows.sort(reverse=True)
            pcorr_q50 = {fn: dict(rho_raw=r0, p_raw=p0, rho_resVstat=rs, p_resVstat=ps, rho_resV=r1, p_resV=p1)
                         for _, fn, r0, p0, rs, ps, r1, p1 in rows}

    # Summary stats of lifetime distribution & Ip correlation
    ok_full = ok[ok["ev_count"] > 1]
    ltf = np.log(np.maximum(ok_full["t_fail"].values, 1e-300))
    ip_rho = float(stats.spearmanr(ok_full["Ip"].values, ltf)[0]) if (ok_full["Ip"].values.min() > 0 and np.std(ok_full["Ip"].values) > 1e-12) else np.nan
    out = dict(
        prefix=prefix, model_type=model_type, has_space=has_space,
        n_total=int(len(meta)), n_ok=int(len(ok)), n_rows=int(len(d["y_log"])),
        logtf_mean=float(np.mean(ltf)), logtf_std=float(np.std(ltf)),
        nth_mean=float(ok_full["n_thermal"].mean()), nbrok_mean=float(ok_full["n_total"].mean()),
        spearman_Ip_tf=ip_rho,
        all_events=res, shuffle=shuf_res, checkpoints=ck_out,
        rank_persistence=rp, pcorr_q50=pcorr_q50,
    )
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    prefix = sys.argv[1]
    out_json = sys.argv[2]
    model_type = sys.argv[3] if len(sys.argv) > 3 else "hgb"
    has_space = (sys.argv[4] != "nospace") if len(sys.argv) > 4 else True
    do_shuffle = (sys.argv[5] != "noshuf") if len(sys.argv) > 5 else True
    analyze_prefix(prefix, out_json, model_type=model_type, has_space=has_space, do_shuffle=do_shuffle)
