#!/usr/bin/env python3
"""Build revised summary CSV tables, statistical comparisons, and figures for PC-009763.

Reads raw simulation outputs from $REV_TMP (default: ./.tmp/rev) and writes:
  data/summary_harmonic_runs.csv
  data/harmonic_T60_c22_mean_profile.csv
  data/harmonic_T60_c22_front_timeseries.csv
  data/harmonic_T60_c22_mis_r1_timeseries.csv
  data/summary_nbc_runs.csv
  data/percolation_table.csv
  figures/fig1_harmonic_melting_vs_arrest.png
  figures/fig2_T60_sensitivity_and_3real.png
  figures/fig3_nbc_swap_vs_local.png
"""
import csv
import math
import os
from collections import deque
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TMP_DIR = os.path.abspath(os.environ.get("REV_TMP", os.path.join(os.getcwd(), ".tmp", "rev")))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def parse_header(line):
    meta = {}
    for tok in line.lstrip("#").strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                meta[k] = float(v)
            except ValueError:
                meta[k] = v
    return meta


def load_harm_seed(path):
    meta = {}
    G = []
    profs = {}
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                if "mode=" in s:
                    meta = parse_header(s)
                continue
            p = s.split()
            if p[0] == "G":
                G.append([float(x) for x in p[1:]])
            elif p[0] == "P":
                t = float(p[1])
                profs.setdefault(t, []).append([float(x) for x in p[2:]])
    for t in profs:
        profs[t] = np.array(profs[t])
    return meta, np.array(G), profs


def load_harm_spont(path):
    meta = {}
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                if "mode=" in s:
                    meta = parse_header(s)
                continue
            rows.append([float(x) for x in s.split()])
    return meta, np.array(rows)


def load_nbc(path):
    meta = {}
    G = []
    profs = {}
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                if "model=" in s:
                    meta = parse_header(s)
                continue
            p = s.split()
            if p[0] == "G":
                G.append([float(x) for x in p[1:]])
            elif p[0] == "P":
                t = float(p[1])
                profs.setdefault(t, []).append([float(x) for x in p[2:]])
    for t in profs:
        profs[t] = np.array(profs[t])
    return meta, np.array(G), profs


def interp_half_radius(r, q, q_thr=0.35):
    for i in range(len(r) - 1):
        if q[i] >= q_thr and q[i + 1] < q_thr:
            return r[i] + (q[i] - q_thr) / (q[i] - q[i + 1] + 1e-15) * (r[i + 1] - r[i])
    return float("nan")


def profile_grid(profs, ts, rgrid, col=4):
    vals = []
    for t in ts:
        d = {round(row[0], 2): row[col] for row in profs[t]}
        vals.append([d.get(round(r, 2), np.nan) for r in rgrid])
    return np.array(vals)


def linear_slope_se(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 3:
        return float("nan"), float("nan")
    xm, ym = np.mean(x), np.mean(y)
    sxx = np.sum((x - xm) ** 2)
    if sxx <= 0:
        return float("nan"), float("nan")
    b = np.sum((x - xm) * (y - ym)) / sxx
    a = ym - b * xm
    res = y - (a + b * x)
    s2 = np.sum(res ** 2) / max(1, len(x) - 2)
    se = math.sqrt(s2 / sxx)
    return float(b), float(se)


def theil_sen_slope(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 2:
        return float("nan")
    slopes = []
    for i in range(len(x)):
        for j in range(i + 1, len(x)):
            if x[j] != x[i]:
                slopes.append((y[j] - y[i]) / (x[j] - x[i]))
    return float(np.median(slopes)) if slopes else float("nan")


def summarize_harm_run(label, path, kind="seed"):
    if not os.path.exists(path):
        return None
    if kind == "spont":
        meta, A = load_harm_spont(path)
        t_end = A[-1, 0]
        n = len(A)
        i1 = slice(1, max(2, n // 5 + 1))
        i2 = slice(max(1, n - max(2, n // 5)), n)
        b_q, se_q = linear_slope_se(A[1:, 0], A[1:, 2])
        return dict(
            label=label, kind="spont", N=int(meta["N"]), L=meta["L"],
            T_rep=meta["T_rep"], c=meta["c"], pin_mode=meta["pin_mode"],
            pin_nn_mean=meta.get("pin_nn_mean", float("nan")),
            geom="bulk", Rs=0.0, dt=meta["dt"], gamma=meta["gamma"],
            thermo="baoab", mismatch="", n_intruder=0,
            t_end=t_end, pe_eq=meta["pe_eq"],
            q_all_0=A[0, 2], q_all_early=float(np.mean(A[i1, 2])), q_all_late=float(np.mean(A[i2, 2])),
            dq_all_tot=float(np.mean(A[i2, 2]) - A[0, 2]),
            q_kb_early=float(np.mean(A[i1, 5])), q_kb_late=float(np.mean(A[i2, 5])),
            q_core_early=float("nan"), q_core_late=float("nan"),
            dq_core=float("nan"), dq_core_tot=float("nan"),
            q_near_early=float("nan"), q_near_late=float("nan"),
            q_far_early=float(np.mean(A[i1, 2])), q_far_late=float(np.mean(A[i2, 2])),
            dq_near=float("nan"), dq_far=float(np.mean(A[i2, 2]) - np.mean(A[i1, 2])),
            dq_all_dt=b_q, dq_all_dt_se=se_q,
            msd_s_end=float("nan"), msd_e_end=A[-1, 1],
            pe_early=float(np.mean(A[i1, 6])), pe_late=float(np.mean(A[i2, 6])),
            perc_axes=int(meta["perc_axes"]), largest_frac=meta["largest_frac"], free_frac=meta["free_frac"],
            R_half_0=float("nan"), R_half_early=float("nan"), R_half_late=float("nan"),
            v_half=float("nan"), v_half_se=float("nan"),
            v_int=float("nan"), v_int_se=float("nan"),
        )
    meta, G, profs = load_harm_seed(path)
    ts = sorted(profs.keys())
    L = meta["L"]
    Rs = meta["Rs"]
    geom = meta["geom"]
    dr = meta.get("dr", 0.5)
    rgrid = np.arange(0.25, min(0.5 * L, 7.5) + 0.01, 0.5)
    Q = profile_grid(profs, ts, rgrid, col=4)
    n = len(ts)
    i1 = slice(1, max(2, n // 5 + 1))
    i2 = slice(max(1, n - max(2, n // 5)), n)
    core_m = rgrid <= max(1.0, Rs - 0.5)
    near_m = (rgrid > Rs) & (rgrid <= Rs + 1.5)
    far_m = (rgrid > Rs + 2.0) & (rgrid <= 0.5 * L - 0.25)
    qc_0 = float(np.nanmean(Q[0, core_m])) if np.any(core_m) else float("nan")
    qc_e = float(np.nanmean(Q[i1][:, core_m])) if np.any(core_m) else float("nan")
    qc_l = float(np.nanmean(Q[i2][:, core_m])) if np.any(core_m) else float("nan")
    qn_e = float(np.nanmean(Q[i1][:, near_m])) if np.any(near_m) else float("nan")
    qn_l = float(np.nanmean(Q[i2][:, near_m])) if np.any(near_m) else float("nan")
    qf_e = float(np.nanmean(Q[i1][:, far_m])) if np.any(far_m) else float("nan")
    qf_l = float(np.nanmean(Q[i2][:, far_m])) if np.any(far_m) else float("nan")
    mismatch = meta.get("mismatch", "")
    if mismatch:
        R_half_0 = R_half_early = R_half_late = float("nan")
        v_h = v_se = v_int = v_int_se = float("nan")
    else:
        q_mid = 0.5 * (qc_e + qf_e) if (math.isfinite(qc_e) and math.isfinite(qf_e)) else 0.45
        R_ts = np.array([interp_half_radius(rgrid[np.isfinite(Q[k])], Q[k][np.isfinite(Q[k])], q_mid) for k in range(n)])
        R_half_0 = float(R_ts[0])
        R_half_early = float(np.nanmean(R_ts[i1]))
        R_half_late = float(np.nanmean(R_ts[i2]))
        v_h, v_se = linear_slope_se(np.array(ts[1:]), R_ts[1:])
        # Integrated excess width W(t) = int_0^(L/2) [q(z,t) - q_far(t)] dz / (q_core_e - q_far_e)
        denom = max(0.1, qc_e - qf_e) if (math.isfinite(qc_e) and math.isfinite(qf_e)) else 0.5
        in_b = rgrid <= 0.5 * L - 0.25
        W_ts = np.array([
            float(np.nansum((Q[k, in_b] - np.nanmean(Q[k, far_m])) * dr)) / denom
            for k in range(n)
        ])
        v_int, v_int_se = linear_slope_se(np.array(ts[1:]), W_ts[1:])
    b_q, se_q = linear_slope_se(G[1:, 0], G[1:, 1])
    return dict(
        label=label, kind="seed", N=int(meta["N"]), L=L,
        T_rep=meta["T_rep"], c=meta["c"], pin_mode=meta["pin_mode"],
        pin_nn_mean=meta.get("pin_nn_mean", float("nan")),
        geom=geom, Rs=Rs, dt=meta["dt"], gamma=meta["gamma"],
        thermo=meta.get("thermo", "baoab"), mismatch=mismatch,
        n_intruder=int(meta.get("n_intruder", -1)),
        t_end=ts[-1], pe_eq=meta["pe_eq"],
        q_all_0=G[0, 1], q_all_early=float(np.mean(G[i1, 1])), q_all_late=float(np.mean(G[i2, 1])),
        dq_all_tot=float(np.mean(G[i2, 1]) - G[0, 1]),
        q_kb_early=float(np.mean(G[i1, 2])), q_kb_late=float(np.mean(G[i2, 2])),
        q_core_early=qc_e, q_core_late=qc_l,
        dq_core=qc_l - qc_e, dq_core_tot=qc_l - qc_0,
        q_near_early=qn_e, q_near_late=qn_l,
        q_far_early=qf_e, q_far_late=qf_l,
        dq_near=qn_l - qn_e, dq_far=qf_l - qf_e,
        dq_all_dt=b_q, dq_all_dt_se=se_q,
        msd_s_end=G[-1, 3], msd_e_end=G[-1, 4],
        pe_early=float(np.mean(G[i1, 5])), pe_late=float(np.mean(G[i2, 5])),
        perc_axes=int(meta["perc_axes"]), largest_frac=meta["largest_frac"], free_frac=meta["free_frac"],
        R_half_0=R_half_0, R_half_early=R_half_early, R_half_late=R_half_late,
        v_half=v_h, v_half_se=v_se,
        v_int=v_int, v_int_se=v_int_se,
    )


def check_perc(path, excl_factor=0.8, grid=0.35, model="harm", s_mob_mode="min"):
    with open(path) as f:
        hdr = f.readline().split()
        N, rho, L = int(hdr[0]), float(hdr[1]), float(hdr[2])
        rows = [list(map(float, line.split())) for line in f if line.strip()]
    arr = np.array(rows)
    if model == "harm":
        sig = np.where(arr[:, 0] == 0, 1.0, 1.4)
        s_mob = 1.0 if s_mob_mode == "min" else 1.4
    else:
        sig = arr[:, 0]
        s_mob = float(np.min(sig)) if s_mob_mode == "min" else float(np.mean(sig))
    pin = arr[:, 1] > 0.5
    pos = arr[pin, 2:5]
    psig = sig[pin]
    ng = max(12, int(round(L / grid)))
    gs = L / ng
    occ = np.zeros((ng, ng, ng), dtype=bool)
    coords = (np.arange(ng) + 0.5) * gs
    for p, sp in zip(pos, psig):
        rex = 0.5 * (sp + s_mob) * excl_factor
        rad = int(np.ceil(rex / gs)) + 1
        cx, cy, cz = (p / gs).astype(int) % ng
        ix = (cx + np.arange(-rad, rad + 1)) % ng
        iy = (cy + np.arange(-rad, rad + 1)) % ng
        iz = (cz + np.arange(-rad, rad + 1)) % ng
        dx = coords[ix] - p[0]; dx -= L * np.round(dx / L)
        dy = coords[iy] - p[1]; dy -= L * np.round(dy / L)
        dz = coords[iz] - p[2]; dz -= L * np.round(dz / L)
        occ[np.ix_(ix, iy, iz)] |= (dx[:, None, None] ** 2 + dy[None, :, None] ** 2 + dz[None, None, :] ** 2 < rex ** 2)
    free_frac = float(1.0 - occ.mean())
    vis = np.zeros_like(occ, dtype=np.int8)
    ux = np.zeros((ng, ng, ng), dtype=np.int16)
    uy = np.zeros((ng, ng, ng), dtype=np.int16)
    uz = np.zeros((ng, ng, ng), dtype=np.int16)
    free_idx = np.argwhere(~occ)
    largest = 0
    best_wrap = 0
    for sx, sy, sz in free_idx:
        if vis[sx, sy, sz]:
            continue
        vis[sx, sy, sz] = 1
        q = deque([(int(sx), int(sy), int(sz))])
        cnt = 0; wx = wy = wz = 0
        while q:
            x, y, z = q.popleft(); cnt += 1
            vx0, vy0, vz0 = int(ux[x, y, z]), int(uy[x, y, z]), int(uz[x, y, z])
            for ox, oy, oz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                nx, ny, nz = x+ox, y+oy, z+oz
                vx1, vy1, vz1 = vx0, vy0, vz0
                if nx < 0: nx += ng; vx1 -= 1
                elif nx >= ng: nx -= ng; vx1 += 1
                if ny < 0: ny += ng; vy1 -= 1
                elif ny >= ng: ny -= ng; vy1 += 1
                if nz < 0: nz += ng; vz1 -= 1
                elif nz >= ng: nz -= ng; vz1 += 1
                if occ[nx, ny, nz]:
                    continue
                if not vis[nx, ny, nz]:
                    vis[nx, ny, nz] = 1; ux[nx,ny,nz]=vx1; uy[nx,ny,nz]=vy1; uz[nx,ny,nz]=vz1
                    q.append((nx, ny, nz))
                else:
                    if ux[nx,ny,nz] != vx1: wx = 1
                    if uy[nx,ny,nz] != vy1: wy = 1
                    if uz[nx,ny,nz] != vz1: wz = 1
        if cnt > largest:
            largest = cnt; best_wrap = wx + wy + wz
    lfrac = largest / max(1, len(free_idx))
    return dict(free_frac=free_frac, largest_frac=lfrac, wrap_axes=best_wrap, n_pin=int(pin.sum()), N=N, grid=gs)


def write_csv(path, rows):
    rows = [r for r in rows if r is not None]
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    harm_specs = [
        ("T60_c03_slab_r1", os.path.join(TMP_DIR, "slab_T60_c03_r1.dat"), "seed"),
        ("T60_c06_slab_r1", os.path.join(TMP_DIR, "slab_T60_c06_r1.dat"), "seed"),
        ("T60_c06_slab_r2", os.path.join(TMP_DIR, "slab_T60_c06_r2.dat"), "seed"),
        ("T60_c10_slab_r1", os.path.join(TMP_DIR, "slab_T60_c10_r1.dat"), "seed"),
        ("T60_c10_slab_r2", os.path.join(TMP_DIR, "slab_T60_c10_r2.dat"), "seed"),
        ("T60_c13_slab_r1", os.path.join(TMP_DIR, "slab_T60_c13_r1.dat"), "seed"),
        ("T60_c22_slab_r1", os.path.join(TMP_DIR, "slab_T60_c22_r1.dat"), "seed"),
        ("T60_c22_slab_r2", os.path.join(TMP_DIR, "slab_T60_c22_r2.dat"), "seed"),
        ("T60_c22_slab_r3", os.path.join(TMP_DIR, "slab_T60_c22_r3.dat"), "seed"),
        ("T60_c22_spont_r1", os.path.join(TMP_DIR, "spont_T60_c22_r1.dat"), "spont"),
        ("T60_c22_spont_r2", os.path.join(TMP_DIR, "spont_T60_c22_r2.dat"), "spont"),
        ("T60_c22_spont_r3", os.path.join(TMP_DIR, "spont_T60_c22_r3.dat"), "spont"),
        ("T60_c22_mis_r1", os.path.join(TMP_DIR, "mis_T60_c22_r1.dat"), "seed"),
        ("T60_c10_slab_dilute_r1", os.path.join(TMP_DIR, "slab_T60_c10_dilute_r1.dat"), "seed"),
        ("T70_c10_slab_N512", os.path.join(TMP_DIR, "slab_T70_c10_N512.dat"), "seed"),
        ("T70_c15_slab_N512", os.path.join(TMP_DIR, "slab_T70_c15_N512.dat"), "seed"),
        ("T70_c22_slab_N512", os.path.join(TMP_DIR, "slab_T70_c22_N512.dat"), "seed"),
    ]
    hrows = [summarize_harm_run(*sp) for sp in harm_specs]
    hrows = [r for r in hrows if r is not None]
    write_csv(os.path.join(DATA_DIR, "summary_harmonic_runs.csv"), hrows)

    # NBC-2017 rescaled-template runs
    nbc_specs = [
        ("T14_c20_slab_sw_tmpl", os.path.join(TMP_DIR, "nbc", "slab_T14_c20_sw_tmpl.dat")),
        ("T14_c30_slab_sw_tmpl", os.path.join(TMP_DIR, "nbc", "slab_T14_c30_sw_tmpl.dat")),
        ("T14_c30_spont_sw_tmpl", os.path.join(TMP_DIR, "nbc", "spont_T14_c30_sw_tmpl.dat")),
        ("T14_c30_slab_loc_tmpl", os.path.join(TMP_DIR, "nbc", "slab_T14_c30_loc_tmpl.dat")),
    ]
    nrows = []
    for label, p in nbc_specs:
        if not os.path.exists(p):
            continue
        meta, G, profs = load_nbc(p)
        Rs = meta["Rs"] if meta["mode"] == "seed" else 0.0
        dq_far = float("nan")
        dq_core = float("nan")
        if profs:
            ts = sorted(profs.keys())
            a0, a1 = profs[ts[0]], profs[ts[-1]]
            far = a0[:, 0] >= Rs + 1.5
            core = a0[:, 0] <= max(1.0, Rs - 0.5)
            if np.any(far) and len(a0) == len(a1):
                dq_far = float(np.mean(a1[far, 2] - a0[far, 2]))
            if np.any(core) and len(a0) == len(a1):
                dq_core = float(np.mean(a1[core, 2] - a0[core, 2]))
        nrows.append(dict(
            label=label, mode=meta["mode"], geom=meta["geom"], N=int(meta["N"]), L=meta["L"],
            T=meta["T"], c=meta["c"], pin_mode=meta.get("pin_mode", "template"),
            Rs=Rs, swap_run=int(meta["swap_run"]),
            n_intruder=int(meta["n_intruder"]) if meta["mode"] == "seed" else 0,
            t_end=G[-1, 0], pe_eq=meta["pe_eq"],
            q_match_0=G[0, 1], q_match_end=G[-1, 1],
            q_blind_0=G[0, 2], q_blind_end=G[-1, 2],
            q_self_end=G[-1, 3], msd_s_end=G[-1, 4], msd_e_end=G[-1, 5],
            pe_0=G[0, 6], pe_end=G[-1, 6], dq_core_match=dq_core, dq_far_match=dq_far,
        ))
    write_csv(os.path.join(DATA_DIR, "summary_nbc_runs.csv"), nrows)

    # Percolation table for KB rescaled-template configurations
    pc_specs = [
        ("harm_T60_c03_tmpl_r1", os.path.join(TMP_DIR, "c0_T60_c03_r1.dat"), "harm"),
        ("harm_T60_c06_tmpl_r1", os.path.join(TMP_DIR, "c0_T60_c06_r1.dat"), "harm"),
        ("harm_T60_c06_tmpl_r2", os.path.join(TMP_DIR, "c0_T60_c06_r2.dat"), "harm"),
        ("harm_T60_c10_tmpl_r1", os.path.join(TMP_DIR, "c0_T60_c10_r1.dat"), "harm"),
        ("harm_T60_c10_tmpl_r2", os.path.join(TMP_DIR, "c0_T60_c10_r2.dat"), "harm"),
        ("harm_T60_c13_tmpl_r1", os.path.join(TMP_DIR, "c0_T60_c13_r1.dat"), "harm"),
        ("harm_T60_c22_tmpl_r1", os.path.join(TMP_DIR, "c0_T60_c22_r1.dat"), "harm"),
        ("harm_T60_c22_tmpl_r2", os.path.join(TMP_DIR, "c0_T60_c22_r2.dat"), "harm"),
        ("harm_T60_c22_tmpl_r3", os.path.join(TMP_DIR, "c0_T60_c22_r3.dat"), "harm"),
        ("NBC_T14_c20_tmpl", os.path.join(TMP_DIR, "nbc", "c0_T14_c20_tmpl.dat"), "nbc"),
        ("NBC_T14_c30_tmpl", os.path.join(TMP_DIR, "nbc", "c0_T14_c30_tmpl.dat"), "nbc"),
    ]
    prows = []
    for label, p, m in pc_specs:
        if not os.path.exists(p):
            continue
        r07 = check_perc(p, 0.70, 0.35, m, "min")
        r10 = check_perc(p, 1.00, 0.35, m, "min")
        r10_lg = check_perc(p, 1.00, 0.35, m, "mean_or_large")
        prows.append(dict(
            label=label, model=m, N=r10["N"], n_pin=r10["n_pin"], c=round(r10["n_pin"] / r10["N"], 4),
            free_070_min=round(r07["free_frac"], 4), lfrac_070_min=round(r07["largest_frac"], 4), wrap_070_min=r07["wrap_axes"],
            free_100_min=round(r10["free_frac"], 4), lfrac_100_min=round(r10["largest_frac"], 4), wrap_100_min=r10["wrap_axes"],
            free_100_lg=round(r10_lg["free_frac"], 4), lfrac_100_lg=round(r10_lg["largest_frac"], 4), wrap_100_lg=r10_lg["wrap_axes"],
        ))
    write_csv(os.path.join(DATA_DIR, "percolation_table.csv"), prows)

    # 3-realization mean profile for T=6.0, c=0.22 KB-template slab
    r_files = [
        os.path.join(TMP_DIR, "slab_T60_c22_r1.dat"),
        os.path.join(TMP_DIR, "slab_T60_c22_r2.dat"),
        os.path.join(TMP_DIR, "slab_T60_c22_r3.dat"),
    ]
    if all(os.path.exists(p) for p in r_files):
        rgrid = np.arange(0.25, 5.76, 0.5)
        e_list, m_list, l_list, z_list = [], [], [], []
        for p in r_files:
            _, _, pr = load_harm_seed(p)
            ts = sorted(pr.keys())
            Q = profile_grid(pr, ts, rgrid, col=4)
            z_list.append(Q[0])
            e_list.append(np.nanmean(Q[1:5], axis=0))
            m_list.append(np.nanmean(Q[10:16], axis=0))
            l_list.append(np.nanmean(Q[16:], axis=0))
        prof_rows = []
        for i, z in enumerate(rgrid):
            prof_rows.append(dict(
                z=z,
                q_t0_mean=float(np.mean([a[i] for a in z_list])),
                q_early_mean=float(np.mean([a[i] for a in e_list])),
                q_early_se=float(np.std([a[i] for a in e_list], ddof=1) / math.sqrt(3)),
                q_mid_mean=float(np.mean([a[i] for a in m_list])),
                q_late_mean=float(np.mean([a[i] for a in l_list])),
                q_late_se=float(np.std([a[i] for a in l_list], ddof=1) / math.sqrt(3)),
                dq_mean=float(np.mean([l_list[k][i] - e_list[k][i] for k in range(3)])),
                dq_se=float(np.std([l_list[k][i] - e_list[k][i] for k in range(3)], ddof=1) / math.sqrt(3)),
            ))
        write_csv(os.path.join(DATA_DIR, "harmonic_T60_c22_mean_profile.csv"), prof_rows)

        # Time-resolved front position R_half(t) and integrated width W(t) for the 3 realizations
        core_m = rgrid <= 2.0
        far_m = (rgrid > 4.5) & (rgrid <= 5.45)
        in_b = rgrid <= 5.45
        ts_ref = None
        R_list, W_list = [], []
        for p in r_files:
            _, _, pr = load_harm_seed(p)
            ts = sorted(pr.keys())
            ts_ref = ts
            Q = profile_grid(pr, ts, rgrid, col=4)
            qc_e = float(np.nanmean(Q[1:5][:, core_m]))
            qf_e = float(np.nanmean(Q[1:5][:, far_m]))
            q_mid = 0.5 * (qc_e + qf_e)
            denom = max(0.1, qc_e - qf_e)
            R_list.append([
                float(interp_half_radius(rgrid[np.isfinite(Q[k])], Q[k][np.isfinite(Q[k])], q_mid))
                for k in range(len(ts))
            ])
            W_list.append([
                float(np.nansum((Q[k, in_b] - np.nanmean(Q[k, far_m])) * 0.5)) / denom
                for k in range(len(ts))
            ])
        front_rows = []
        for k, t in enumerate(ts_ref):
            rs = [R_list[j][k] for j in range(3)]
            ws = [W_list[j][k] for j in range(3)]
            front_rows.append(dict(
                t=t,
                R_half_r1=rs[0], R_half_r2=rs[1], R_half_r3=rs[2],
                R_half_mean=float(np.mean(rs)),
                R_half_se=float(np.std(rs, ddof=1) / math.sqrt(3)),
                W_r1=ws[0], W_r2=ws[1], W_r3=ws[2],
                W_mean=float(np.mean(ws)),
                W_se=float(np.std(ws, ddof=1) / math.sqrt(3)),
            ))
        write_csv(os.path.join(DATA_DIR, "harmonic_T60_c22_front_timeseries.csv"), front_rows)

    # Time-resolved diagnostics for T=6.0, c=0.22 mismatched slab control (T60_c22_mis_r1)
    pmis_raw = os.path.join(TMP_DIR, "mis_T60_c22_r1.dat")
    if os.path.exists(pmis_raw):
        meta_m, Gm, prm = load_harm_seed(pmis_raw)
        ts_m = sorted(prm.keys())
        L_m = meta_m["L"]
        Rs_m = meta_m["Rs"]
        rgrid_m = np.arange(0.25, min(0.5 * L_m, 7.5) + 0.01, 0.5)
        core_m = rgrid_m <= max(1.0, Rs_m - 0.5)
        far_m = (rgrid_m > Rs_m + 2.0) & (rgrid_m <= 0.5 * L_m - 0.25)
        Q_same = profile_grid(prm, ts_m, rgrid_m, col=4)
        Q_blind = profile_grid(prm, ts_m, rgrid_m, col=5)
        Q_self = profile_grid(prm, ts_m, rgrid_m, col=6)
        Q_kb = profile_grid(prm, ts_m, rgrid_m, col=7)
        PE_m = profile_grid(prm, ts_m, rgrid_m, col=8)
        mis_rows = []
        for k, t in enumerate(ts_m):
            mis_rows.append(dict(
                t=t,
                q_all_same=float(Gm[k, 1]),
                q_all_kb=float(Gm[k, 2]),
                q_core_same=float(np.nanmean(Q_same[k, core_m])),
                q_core_blind=float(np.nanmean(Q_blind[k, core_m])),
                q_core_self=float(np.nanmean(Q_self[k, core_m])),
                q_core_kb=float(np.nanmean(Q_kb[k, core_m])),
                q_far_same=float(np.nanmean(Q_same[k, far_m])),
                pe_core=float(np.nanmean(PE_m[k, core_m])),
                pe_all=float(Gm[k, 5]),
                msd_s=float(Gm[k, 3]),
                msd_e=float(Gm[k, 4]),
            ))
        write_csv(os.path.join(DATA_DIR, "harmonic_T60_c22_mis_r1_timeseries.csv"), mis_rows)

    # Print key paired stats for T=6.0 c=0.22 (3 realizations)
    by_lbl = {r["label"]: r for r in hrows}
    if all(f"T60_c22_slab_r{k}" in by_lbl for k in (1, 2, 3)):
        vs = [by_lbl[f"T60_c22_slab_r{k}"]["v_half"] for k in (1, 2, 3)]
        vints = [by_lbl[f"T60_c22_slab_r{k}"]["v_int"] for k in (1, 2, 3)]
        dqn = [by_lbl[f"T60_c22_slab_r{k}"]["dq_near"] for k in (1, 2, 3)]
        dqf = [by_lbl[f"T60_c22_slab_r{k}"]["dq_far"] for k in (1, 2, 3)]
        dqc = [by_lbl[f"T60_c22_slab_r{k}"]["dq_core"] for k in (1, 2, 3)]
        t95_2, t95_1 = 4.302652729911275, 2.919985580355516  # Student-t quantiles for df = 2
        vh_m, vh_se = float(np.mean(vs)) * 1e6, float(np.std(vs, ddof=1) / math.sqrt(3)) * 1e6
        vi_m, vi_se = float(np.mean(vints)) * 1e6, float(np.std(vints, ddof=1) / math.sqrt(3)) * 1e6
        print("=== T=6.0 c=0.22 KB-template 3-realization stats ===")
        print(f"  v_half (1e-6): {[round(v*1e6, 3) for v in vs]} -> mean={vh_m:+.3f} +/- {vh_se:.3f} "
              f"[95% Student-t CI (df=2): ({vh_m - t95_2*vh_se:+.2f}, {vh_m + t95_2*vh_se:+.2f}); "
              f"one-sided 95% upper: {vh_m + t95_1*vh_se:+.2f}]")
        print(f"  v_int  (1e-6): {[round(v*1e6, 3) for v in vints]} -> mean={vi_m:+.3f} +/- {vi_se:.3f} "
              f"[95% Student-t CI (df=2): ({vi_m - t95_2*vi_se:+.2f}, {vi_m + t95_2*vi_se:+.2f}); "
              f"one-sided 95% upper: {vi_m + t95_1*vi_se:+.2f}]")
        if all(os.path.exists(p) for p in r_files):
            ts_arr = np.array(ts_ref, dtype=float)
            v_ts = [theil_sen_slope(ts_arr[1:], np.array(R_list[j][1:])) for j in range(3)]
            m20 = ts_arr >= 20000.0
            v_20 = [linear_slope_se(ts_arr[m20], np.array(R_list[j])[m20])[0] for j in range(3)]
            rho1s = []
            for j in range(3):
                yj = np.array(R_list[j][1:])
                xj = ts_arr[1:]
                bj, _ = linear_slope_se(xj, yj)
                resj = yj - (np.mean(yj) - bj * np.mean(xj) + bj * xj)
                rho1s.append(float(np.corrcoef(resj[:-1], resj[1:])[0, 1]))
            vts_m, vts_se = float(np.mean(v_ts)) * 1e6, float(np.std(v_ts, ddof=1) / math.sqrt(3)) * 1e6
            v20_m, v20_se = float(np.mean(v_20)) * 1e6, float(np.std(v_20, ddof=1) / math.sqrt(3)) * 1e6
            print(f"  v_half Theil-Sen (1e-6): {[round(v*1e6, 3) for v in v_ts]} -> mean={vts_m:+.3f} +/- {vts_se:.3f} "
                  f"[95% CI: ({vts_m - t95_2*vts_se:+.2f}, {vts_m + t95_2*vts_se:+.2f})]")
            print(f"  v_half t>=20k    (1e-6): {[round(v*1e6, 3) for v in v_20]} -> mean={v20_m:+.3f} +/- {v20_se:.3f} "
                  f"[95% CI: ({v20_m - t95_2*v20_se:+.2f}, {v20_m + t95_2*v20_se:+.2f})]")
            print(f"  v_half residual lag-1 r: {[round(r, 2) for r in rho1s]}")
        print(f"  dq_core      : {[round(x, 4) for x in dqc]} -> mean={np.mean(dqc):+.4f} +/- {np.std(dqc, ddof=1)/math.sqrt(3):.4f}")
        print(f"  dq_near      : {[round(x, 4) for x in dqn]} -> mean={np.mean(dqn):+.4f} +/- {np.std(dqn, ddof=1)/math.sqrt(3):.4f}")
        print(f"  dq_far       : {[round(x, 4) for x in dqf]} -> mean={np.mean(dqf):+.4f} +/- {np.std(dqf, ddof=1)/math.sqrt(3):.4f}")
        if all(f"T60_c22_spont_r{k}" in by_lbl for k in (1, 2, 3)):
            dqsp = [by_lbl[f"T60_c22_spont_r{k}"]["dq_far"] for k in (1, 2, 3)]
            diff = [dqn[k] - dqsp[k] for k in range(3)]
            print(f"  dq_spont     : {[round(x, 4) for x in dqsp]} -> mean={np.mean(dqsp):+.4f} +/- {np.std(dqsp, ddof=1)/math.sqrt(3):.4f}")
            print(f"  near - spont : {[round(x, 4) for x in diff]} -> mean={np.mean(diff):+.4f} +/- {np.std(diff, ddof=1)/math.sqrt(3):.4f}")

    # Generate figures
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # Fig 1: T=6.0 KB-template c-scan profiles (c=0.06 melt vs c=0.10 liquid stall vs c=0.13 liquid stall vs c=0.22 glass 3-real)
        fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), sharex=True, sharey=True)
        panels = [
            (axes[0, 0], r"$T=6.0,\; c=0.06$ (deep liquid, $\tau\sim 10^7$, 2-real)", [os.path.join(TMP_DIR, "slab_T60_c06_r1.dat"), os.path.join(TMP_DIR, "slab_T60_c06_r2.dat")]),
            (axes[0, 1], r"$T=6.0,\; c=0.10$ (liquid side $<c_K$, 2-real)", [os.path.join(TMP_DIR, "slab_T60_c10_r1.dat"), os.path.join(TMP_DIR, "slab_T60_c10_r2.dat")]),
            (axes[1, 0], r"$T=6.0,\; c=0.13$ (liquid side $<c_K$, $r_1$)", [os.path.join(TMP_DIR, "slab_T60_c13_r1.dat")]),
            (axes[1, 1], r"$T=6.0,\; c=0.22$ (glass side $>c_K$, 3-real mean)", r_files),
        ]
        rgrid = np.arange(0.25, 5.76, 0.5)
        for ax, title, paths in panels:
            avail = [p for p in paths if os.path.exists(p)]
            if not avail:
                continue
            Q0s, Q1s, Q2s = [], [], []
            t_end = 0
            for p in avail:
                _, _, pr = load_harm_seed(p)
                ts = sorted(pr.keys()); t_end = ts[-1]
                Q = profile_grid(pr, ts, rgrid, col=4)
                Q0s.append(Q[0]); Q1s.append(np.nanmean(Q[1:5], axis=0)); Q2s.append(np.nanmean(Q[16:], axis=0))
            ax.plot(rgrid, np.nanmean(Q0s, axis=0), "k--", lw=1.2, label="t=0")
            m1, m2 = np.nanmean(Q1s, axis=0), np.nanmean(Q2s, axis=0)
            if len(avail) > 1:
                se1 = np.nanstd(Q1s, axis=0, ddof=1) / math.sqrt(len(avail))
                se2 = np.nanstd(Q2s, axis=0, ddof=1) / math.sqrt(len(avail))
                ax.errorbar(rgrid, m1, yerr=se1, fmt="o-", color="#1f77b4", ms=4, capsize=2, label="early (5–20k)")
                ax.errorbar(rgrid, m2, yerr=se2, fmt="s-", color="#d62728", ms=4, capsize=2, label=f"late (80–{int(t_end/1000)}k)")
            else:
                ax.plot(rgrid, m1, "o-", color="#1f77b4", ms=4, label="early (5–20k)")
                ax.plot(rgrid, m2, "s-", color="#d62728", ms=4, label=f"late (80–{int(t_end/1000)}k)")
            ax.axvline(2.5, color="gray", ls=":", lw=1.0)
            ax.set_title(title, fontsize=10)
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.25)
            ax.legend(fontsize=8, loc="upper right")
        for ax in axes[1]:
            ax.set_xlabel(r"$|z - z_c| / \sigma_{00}$")
        for ax in axes[:, 0]:
            ax.set_ylabel(r"Collective overlap $q_{\rm coll}(z,t)$")
        fig.suptitle(r"3D Binary Harmonic Spheres ($T=6.0$, Kob–Berthier Rescaled Template): Liquid Melting vs Pre-$c_K$ Kinetic Stall", fontsize=11)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig1_harmonic_melting_vs_arrest.png"), dpi=150)
        plt.close(fig)

        # Fig 2: 3-panel sensitivity control & 3-realization c=0.22 time series
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.2))
        c_groups = {}
        for r in hrows:
            if r["kind"] == "seed" and r["mismatch"] == "" and r["T_rep"] == 6.0 and r["pin_mode"] == "template":
                c_groups.setdefault(r["c"], []).append(r)
        cs = sorted(c_groups.keys())
        qc_means = [np.mean([x["q_core_late"] for x in c_groups[c]]) for c in cs]
        qc_ses = [np.std([x["q_core_late"] for x in c_groups[c]], ddof=1)/math.sqrt(len(c_groups[c])) if len(c_groups[c])>1 else 0.0 for c in cs]
        vh_means = [np.mean([x["v_half"] for x in c_groups[c]])*1e6 for c in cs]
        vh_ses = [np.std([x["v_half"] for x in c_groups[c]], ddof=1)/math.sqrt(len(c_groups[c]))*1e6 if len(c_groups[c])>1 else c_groups[c][0]["v_half_se"]*1e6 for c in cs]

        ax1.errorbar(cs, qc_means, yerr=qc_ses, fmt="o-", color="#1f77b4", ms=6, capsize=3, label=r"Late $q_{\rm core}$")
        ax1.axvline(0.165, color="#d62728", ls="--", lw=1.3, label=r"KB $c_K(6.0)\approx 0.165$")
        ax1.axvline(0.062, color="#2ca02c", ls=":", lw=1.3, label=r"KB $\tau=10^7$ ($c\approx 0.062$)")
        ax1.set_xlabel(r"Pinning fraction $c$")
        ax1.set_ylabel(r"Late slab core overlap $q_{\rm core}$")
        ax1.set_ylim(0, 1.05); ax1.set_xlim(0.01, 0.25)
        ax1.set_title(r"(a) Core retention across $c_K(6.0)$", fontsize=10)
        ax1.grid(alpha=0.25); ax1.legend(fontsize=7.5, loc="lower right")

        ax2.errorbar(cs, vh_means, yerr=vh_ses, fmt="s-", color="#ff7f0e", ms=6, capsize=3, label=r"$v_{\rm half}$ ($t>0$)")
        ax2.axhline(0.0, color="k", lw=0.8)
        ax2.axvline(0.165, color="#d62728", ls="--", lw=1.3, label=r"KB $c_K\approx 0.165$")
        ax2.axvline(0.062, color="#2ca02c", ls=":", lw=1.3, label=r"KB $\tau=10^7$")
        ax2.set_xlabel(r"Pinning fraction $c$")
        ax2.set_ylabel(r"Front velocity $v_{\rm half}$ ($10^{-6}\,\sigma_{00}/\tau$)")
        ax2.set_xlim(0.01, 0.25)
        ax2.set_title(r"(b) Front velocity vs $c$ ($T=6.0$)", fontsize=10)
        ax2.grid(alpha=0.25); ax2.legend(fontsize=7.5, loc="lower right")

        for k, col in ((1, "#1f77b4"), (2, "#2ca02c"), (3, "#9467bd")):
            ps = os.path.join(TMP_DIR, f"slab_T60_c22_r{k}.dat")
            psp = os.path.join(TMP_DIR, f"spont_T60_c22_r{k}.dat")
            if os.path.exists(ps):
                _, G, _ = load_harm_seed(ps)
                ax3.plot(G[:, 0]/1000.0, G[:, 1], "o-", ms=3, color=col, label=f"slab r{k}")
            if os.path.exists(psp):
                _, A = load_harm_spont(psp)
                ax3.plot(A[:, 0]/1000.0, A[:, 2], "s--", ms=3, color=col, alpha=0.75, label=f"spont r{k}")
        pmis = os.path.join(TMP_DIR, "mis_T60_c22_r1.dat")
        if os.path.exists(pmis):
            _, Gm, _ = load_harm_seed(pmis)
            ax3.plot(Gm[:, 0]/1000.0, Gm[:, 1], "^:", ms=4, color="#d62728", label="mismatch r1")
        ax3.set_xlabel(r"$t / 10^3$"); ax3.set_ylabel(r"Global overlap $q_{\rm all}(t)$")
        ax3.set_title(r"(c) $T=6.0, c=0.22$: 3 realizations", fontsize=10)
        ax3.set_ylim(0.10, 0.70); ax3.grid(alpha=0.25); ax3.legend(fontsize=7.0, ncol=2)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig2_T60_sensitivity_and_3real.png"), dpi=150)
        plt.close(fig)

        # Fig 3: NBC-2017 rescaled-template swap diagnostic vs pure local
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.2))
        for p, lbl, col, ls in [
            (os.path.join(TMP_DIR, "nbc", "slab_T14_c20_sw_tmpl.dat"), "T=0.14 c=0.20 swap (t=250)", "#1f77b4", "-"),
            (os.path.join(TMP_DIR, "nbc", "slab_T14_c30_sw_tmpl.dat"), "T=0.14 c=0.30 swap (t=400)", "#d62728", "-"),
            (os.path.join(TMP_DIR, "nbc", "slab_T14_c30_loc_tmpl.dat"), "T=0.14 c=0.30 local (t=600)", "#2ca02c", "--"),
        ]:
            if not os.path.exists(p):
                continue
            _, _, pr = load_nbc(p)
            ts = sorted(pr.keys())
            a0, a1 = pr[ts[0]], pr[ts[-1]]
            ax1.plot(a0[:, 0], a1[:, 2] - a0[:, 2], "o", ls=ls, color=col, ms=4, label=lbl)
        ax1.axhline(0, color="k", lw=0.8)
        ax1.axvline(2.5, color="gray", ls=":")
        ax1.set_title(r"NBC-2017 (rescaled template): $\Delta q_{\rm match}(z)$", fontsize=10)
        ax1.set_xlabel(r"$|z - z_c| / \langle\sigma\rangle$")
        ax1.set_ylabel(r"$\Delta q_{\rm match}(z) = q(t_{\rm end}) - q(0)$")
        ax1.grid(alpha=0.25); ax1.legend(fontsize=8)

        p_sp = os.path.join(TMP_DIR, "nbc", "spont_T14_c30_sw_tmpl.dat")
        if os.path.exists(p_sp):
            _, Gsp, _ = load_nbc(p_sp)
            ax2.plot(Gsp[:, 0], Gsp[:, 1], "o-", color="#d62728", ms=4, label=r"spont $q_{\rm match}$ (c=0.30, swap)")
            ax2.plot(Gsp[:, 0], Gsp[:, 2], "s--", color="#ff7f0e", ms=4, label=r"spont $q_{\rm blind}$")
            ax2.plot(Gsp[:, 0], Gsp[:, 3], "^:", color="gray", ms=4, label=r"spont $q_{\rm self}$")
        ax2.set_title("NBC-2017 unseeded recovery (rescaled template, swap+local)", fontsize=10)
        ax2.set_xlabel(r"$t$"); ax2.set_ylabel("Overlap")
        ax2.set_ylim(0, 0.75); ax2.grid(alpha=0.25); ax2.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig3_nbc_swap_vs_local.png"), dpi=150)
        plt.close(fig)
    except Exception as e:
        print("Plotting warning:", e)

    print(f"Wrote {len(hrows)} harmonic rows, {len(nrows)} NBC rows, {len(prows)} percolation rows.")


if __name__ == "__main__":
    main()
