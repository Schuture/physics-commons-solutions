#!/usr/bin/env python3
"""Build compact summary CSV tables, statistical comparisons, and figures for PC-009763.

Reads raw simulation outputs from .tmp/PC-009763/ and writes:
  submission/PC-009763/data/summary_harmonic_runs.csv
  submission/PC-009763/data/harmonic_T8_c25_mean_profile.csv
  submission/PC-009763/data/summary_nbc_runs.csv
  submission/PC-009763/data/percolation_table.csv
  submission/PC-009763/figures/fig1_harmonic_melting_vs_arrest.png
  submission/PC-009763/figures/fig2_t8_c25_interfacial_vs_spont.png
  submission/PC-009763/figures/fig3_nbc_swap_vs_local.png
"""
import csv
import math
import os
from collections import deque
import numpy as np

os.makedirs("submission/PC-009763/data", exist_ok=True)
os.makedirs("submission/PC-009763/figures", exist_ok=True)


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


def summarize_harm_run(label, path, kind="seed"):
    if not os.path.exists(path):
        return None
    if kind == "spont":
        meta, A = load_harm_spont(path)
        t_end = A[-1, 0]
        # early (first 20% excl t=0) vs late (last 20%)
        n = len(A)
        i1 = slice(1, max(2, n // 5 + 1))
        i2 = slice(max(1, n - max(2, n // 5)), n)
        b_q, se_q = linear_slope_se(A[1:, 0], A[1:, 2])
        return dict(
            label=label, kind="spont", N=int(meta["N"]), L=meta["L"],
            T_rep=meta["T_rep"], c=meta["c"], pin_mode=meta["pin_mode"],
            geom="bulk", Rs=0.0, dt=meta["dt"], gamma=meta["gamma"],
            thermo="baoab", mismatch="", n_intruder=0,
            t_end=t_end, pe_eq=meta["pe_eq"],
            q_all_0=A[0, 2], q_all_early=float(np.mean(A[i1, 2])), q_all_late=float(np.mean(A[i2, 2])),
            q_kb_early=float(np.mean(A[i1, 5])), q_kb_late=float(np.mean(A[i2, 5])),
            q_core_early=float("nan"), q_core_late=float("nan"),
            q_near_early=float("nan"), q_near_late=float("nan"),
            q_far_early=float(np.mean(A[i1, 2])), q_far_late=float(np.mean(A[i2, 2])),
            dq_near=float("nan"), dq_far=float(np.mean(A[i2, 2]) - np.mean(A[i1, 2])),
            dq_all_dt=b_q, dq_all_dt_se=se_q,
            msd_s_end=float("nan"), msd_e_end=A[-1, 1],
            pe_early=float(np.mean(A[i1, 6])), pe_late=float(np.mean(A[i2, 6])),
            perc_axes=int(meta["perc_axes"]), largest_frac=meta["largest_frac"], free_frac=meta["free_frac"],
            R_half_early=float("nan"), R_half_late=float("nan"), v_half=float("nan"), v_half_se=float("nan"),
        )
    meta, G, profs = load_harm_seed(path)
    ts = sorted(profs.keys())
    L = meta["L"]
    Rs = meta["Rs"]
    geom = meta["geom"]
    rgrid = np.arange(0.25, min(0.5 * L, 7.5) + 0.01, 0.5)
    Q = profile_grid(profs, ts, rgrid, col=4)
    n = len(ts)
    i1 = slice(1, max(2, n // 5 + 1))
    i2 = slice(max(1, n - max(2, n // 5)), n)
    core_m = rgrid <= max(1.0, Rs - 0.5)
    near_m = (rgrid > Rs) & (rgrid <= Rs + 1.5)
    far_m = (rgrid > Rs + 2.0) & (rgrid <= 0.5 * L)
    qc_e = float(np.nanmean(Q[i1][:, core_m])) if np.any(core_m) else float("nan")
    qc_l = float(np.nanmean(Q[i2][:, core_m])) if np.any(core_m) else float("nan")
    qn_e = float(np.nanmean(Q[i1][:, near_m])) if np.any(near_m) else float("nan")
    qn_l = float(np.nanmean(Q[i2][:, near_m])) if np.any(near_m) else float("nan")
    qf_e = float(np.nanmean(Q[i1][:, far_m])) if np.any(far_m) else float("nan")
    qf_l = float(np.nanmean(Q[i2][:, far_m])) if np.any(far_m) else float("nan")
    # Threshold radius at 0.5*(q_core_early + q_far_early)
    q_mid = 0.5 * (qc_e + qf_e) if (math.isfinite(qc_e) and math.isfinite(qf_e)) else 0.45
    R_ts = np.array([interp_half_radius(rgrid[np.isfinite(Q[k])], Q[k][np.isfinite(Q[k])], q_mid) for k in range(n)])
    v_h, v_se = linear_slope_se(np.array(ts[1:]), R_ts[1:])
    b_q, se_q = linear_slope_se(G[1:, 0], G[1:, 1])
    return dict(
        label=label, kind="seed", N=int(meta["N"]), L=L,
        T_rep=meta["T_rep"], c=meta["c"], pin_mode=meta["pin_mode"],
        geom=geom, Rs=Rs, dt=meta["dt"], gamma=meta["gamma"],
        thermo=meta.get("thermo", "baoab"), mismatch=meta.get("mismatch", ""),
        n_intruder=int(meta.get("n_intruder", -1)),
        t_end=ts[-1], pe_eq=meta["pe_eq"],
        q_all_0=G[0, 1], q_all_early=float(np.mean(G[i1, 1])), q_all_late=float(np.mean(G[i2, 1])),
        q_kb_early=float(np.mean(G[i1, 2])), q_kb_late=float(np.mean(G[i2, 2])),
        q_core_early=qc_e, q_core_late=qc_l,
        q_near_early=qn_e, q_near_late=qn_l,
        q_far_early=qf_e, q_far_late=qf_l,
        dq_near=qn_l - qn_e, dq_far=qf_l - qf_e,
        dq_all_dt=b_q, dq_all_dt_se=se_q,
        msd_s_end=G[-1, 3], msd_e_end=G[-1, 4],
        pe_early=float(np.mean(G[i1, 5])), pe_late=float(np.mean(G[i2, 5])),
        perc_axes=int(meta["perc_axes"]), largest_frac=meta["largest_frac"], free_frac=meta["free_frac"],
        R_half_early=float(np.nanmean(R_ts[i1])), R_half_late=float(np.nanmean(R_ts[i2])),
        v_half=v_h, v_half_se=v_se,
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
        ("T8_c10_slab", ".tmp/PC-009763/long2/slab_T8_c10_long.dat", "seed"),
        ("T8_c10_sph3.5", ".tmp/PC-009763/final_ctrl/sph_T8_c10_Rs3.5.dat", "seed"),
        ("T8_c18_slab", ".tmp/PC-009763/long3/slab_T8_c18.dat", "seed"),
        ("T8_c25_slab_r1", ".tmp/PC-009763/long1/slab_T8_c25.dat", "seed"),
        ("T8_c25_slab_r2", ".tmp/PC-009763/long2/slab_T8_c25_r2.dat", "seed"),
        ("T8_c25_slab_r3", ".tmp/PC-009763/long2/slab_T8_c25_r3.dat", "seed"),
        ("T8_c25_slab_t300k", ".tmp/PC-009763/long3/slab_T8_c25_t300k.dat", "seed"),
        ("T8_c25_slab_rand", ".tmp/PC-009763/long3/slab_T8_c25_rand.dat", "seed"),
        ("T8_c25_slab_dt02", ".tmp/PC-009763/conv/slab_T8_c25_dt02.dat", "seed"),
        ("T8_c25_slab_andersen", ".tmp/PC-009763/conv/slab_T8_c25_andersen.dat", "seed"),
        ("T8_c25_mis_r2", ".tmp/PC-009763/long2/mis_T8_c25_r2.dat", "seed"),
        ("T8_c25_spont_r1", ".tmp/PC-009763/long1/spont_T8_c25.dat", "spont"),
        ("T8_c25_spont_r2", ".tmp/PC-009763/long2/spont_T8_c25_r2.dat", "spont"),
        ("T8_c25_spont_r3", ".tmp/PC-009763/long2/spont_T8_c25_r3.dat", "spont"),
        ("T8_c30_slab", ".tmp/PC-009763/long3/slab_T8_c30.dat", "seed"),
        ("T8_c30_spont", ".tmp/PC-009763/long3/spont_T8_c30.dat", "spont"),
        ("T8_c25_N2k_slab", ".tmp/PC-009763/n2k_sph/slab_N2k_T8_c25.dat", "seed"),
        ("T8_c25_N2k_sph2.0", ".tmp/PC-009763/n2k_sph/sph_N2k_T8_c25_Rs2.0.dat", "seed"),
        ("T8_c25_N2k_sph3.5", ".tmp/PC-009763/n2k_sph/sph_N2k_T8_c25_Rs3.5.dat", "seed"),
        ("T8_c25_N2k_sph4.5", ".tmp/PC-009763/n2k_sph/sph_N2k_T8_c25_Rs4.5.dat", "seed"),
        ("T6_c10_slab", ".tmp/PC-009763/conv/slab_T6_c10.dat", "seed"),
        ("T6_c22_slab", ".tmp/PC-009763/below_tc/slab_T6_c22_t150k.dat", "seed"),
        ("T6_c22_spont", ".tmp/PC-009763/below_tc/spont_T6_c22_t150k.dat", "spont"),
        ("T6_c22_mis", ".tmp/PC-009763/conv/mis_T6_c22.dat", "seed"),
        ("T55_c10_slab", ".tmp/PC-009763/final_ctrl/slab_T55_c10.dat", "seed"),
        ("T55_c20_slab", ".tmp/PC-009763/below_tc/slab_T55_c20_t150k.dat", "seed"),
        ("T55_c20_spont", ".tmp/PC-009763/below_tc/spont_T55_c20_t150k.dat", "spont"),
        ("T55_c20_mis", ".tmp/PC-009763/final_ctrl/mis_T55_c20.dat", "seed"),
    ]
    hrows = [summarize_harm_run(*sp) for sp in harm_specs]
    hrows = [r for r in hrows if r is not None]
    write_csv("submission/PC-009763/data/summary_harmonic_runs.csv", hrows)

    # NBC summary
    nbc_specs = [
        ("T18_c20_slab_loc", ".tmp/PC-009763/nbc_pilot/slab_T18_c20_local.dat"),
        ("T18_c20_slab_sw", ".tmp/PC-009763/nbc_pilot/slab_T18_c20_swapdiag.dat"),
        ("T18_c25_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.18_c0.25.dat"),
        ("T18_c30_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.18_c0.30.dat"),
        ("T18_c35_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.18_c0.35.dat"),
        ("T18_c40_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.18_c0.40.dat"),
        ("T18_c35_slab_sw", ".tmp/PC-009763/nbc_seed/slab_T18_c35_sw.dat"),
        ("T18_c35_slab_loc1000", ".tmp/PC-009763/nbc_seed/slab_T18_c35_loc.dat"),
        ("T18_c35_slab_loc2500", ".tmp/PC-009763/nbc_prod/slab_T18_c35_loc2500.dat"),
        ("T14_c15_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.14_c0.15.dat"),
        ("T14_c20_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.14_c0.20.dat"),
        ("T14_c20_slab_sw", ".tmp/PC-009763/nbc_seed/slab_T14_c20_sw.dat"),
        ("T14_c25_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.14_c0.25.dat"),
        ("T14_c30_bulk_sw", ".tmp/PC-009763/nbc_seed/spont_T14_c30_sw.dat"),
        ("T14_c30_slab_sw", ".tmp/PC-009763/nbc_seed/slab_T14_c30_sw.dat"),
        ("T14_c30_slab_loc1000", ".tmp/PC-009763/nbc_seed/slab_T14_c30_loc.dat"),
        ("T14_c30_N2k_slab_sw", ".tmp/PC-009763/nbc_prod/slab_N2k_T14_c30_sw.dat"),
        ("T14_c30_N2k_spont_sw", ".tmp/PC-009763/nbc_prod/spont_N2k_T14_c30_sw.dat"),
        ("T14_c30_sph1.5_sw", ".tmp/PC-009763/nbc_prod/sph_T14_c30_Rs1.5_sw.dat"),
        ("T14_c30_sph2.5_sw", ".tmp/PC-009763/nbc_prod/sph_T14_c30_Rs2.5_sw.dat"),
        ("T14_c30_sph3.5_sw", ".tmp/PC-009763/nbc_prod/sph_T14_c30_Rs3.5_sw.dat"),
        ("T10_c10_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.10_c0.10.dat"),
        ("T10_c15_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.10_c0.15.dat"),
        ("T10_c20_bulk_sw", ".tmp/PC-009763/nbc_scan/sw_T0.10_c0.20.dat"),
        ("T10_c25_bulk_sw", ".tmp/PC-009763/nbc_seed/spont_T10_c25_sw.dat"),
        ("T10_c30_bulk_sw", ".tmp/PC-009763/nbc_seed/spont_T10_c30_sw.dat"),
    ]
    nrows = []
    for label, p in nbc_specs:
        if not os.path.exists(p):
            continue
        meta, G, profs = load_nbc(p)
        Rs = meta["Rs"] if meta["mode"] == "seed" else 0.0
        dq_far = float("nan")
        if profs:
            ts = sorted(profs.keys())
            a0, a1 = profs[ts[0]], profs[ts[-1]]
            far = a0[:, 0] >= Rs + 1.5
            if np.any(far) and len(a0) == len(a1):
                dq_far = float(np.mean(a1[far, 2] - a0[far, 2]))
        nrows.append(dict(
            label=label, mode=meta["mode"], geom=meta["geom"], N=int(meta["N"]), L=meta["L"],
            T=meta["T"], c=meta["c"], Rs=Rs, swap_run=int(meta["swap_run"]),
            n_intruder=int(meta["n_intruder"]) if meta["mode"] == "seed" else 0,
            t_end=G[-1, 0], pe_eq=meta["pe_eq"],
            q_match_0=G[0, 1], q_match_end=G[-1, 1],
            q_blind_0=G[0, 2], q_blind_end=G[-1, 2],
            q_self_end=G[-1, 3], msd_s_end=G[-1, 4], msd_e_end=G[-1, 5],
            pe_0=G[0, 6], pe_end=G[-1, 6], dq_far_match=dq_far,
        ))
    write_csv("submission/PC-009763/data/summary_nbc_runs.csv", nrows)

    # Percolation table (both small-particle and mean/large-particle steric cutoffs)
    pc_specs = [
        ("harm_T8_c10_tmpl", ".tmp/PC-009763/pilot/c0_T8_c10.dat", "harm"),
        ("harm_T8_c18_tmpl", ".tmp/PC-009763/long3/c0_T8_c18.dat", "harm"),
        ("harm_T8_c25_tmpl_r1", ".tmp/PC-009763/pilot/c0_T8_c25.dat", "harm"),
        ("harm_T8_c25_tmpl_r2", ".tmp/PC-009763/long2/c0_T8_c25_r2.dat", "harm"),
        ("harm_T8_c25_tmpl_r3", ".tmp/PC-009763/long2/c0_T8_c25_r3.dat", "harm"),
        ("harm_T8_c25_rand", ".tmp/PC-009763/diag/c0_T8_c25_rand.dat", "harm"),
        ("harm_T8_c25_N2k", ".tmp/PC-009763/n2k_sph/c0_N2k_T8_c25.dat", "harm"),
        ("harm_T8_c30_tmpl", ".tmp/PC-009763/long3/c0_T8_c30.dat", "harm"),
        ("harm_T6_c22_tmpl", ".tmp/PC-009763/pilot/c0_T6_c22.dat", "harm"),
        ("harm_T55_c20_tmpl", ".tmp/PC-009763/below_tc/c0_T55_c20.dat", "harm"),
        ("NBC_T14_c20_tmpl", ".tmp/PC-009763/nbc_scan/c0_T0.14_c0.20.dat", "nbc"),
        ("NBC_T14_c30_tmpl", ".tmp/PC-009763/nbc_scan/c0_T0.14_c0.30.dat", "nbc"),
        ("NBC_T14_c30_N2k", ".tmp/PC-009763/nbc_prod/c0_N2k_T14_c30.dat", "nbc"),
        ("NBC_T18_c35_tmpl", ".tmp/PC-009763/nbc_scan/c0_T0.18_c0.35.dat", "nbc"),
        ("NBC_T18_c40_tmpl", ".tmp/PC-009763/nbc_scan/c0_T0.18_c0.40.dat", "nbc"),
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
    write_csv("submission/PC-009763/data/percolation_table.csv", prows)

    # Save 3-realization mean profile for T=8 c=0.25 slab
    r_files = [".tmp/PC-009763/long1/slab_T8_c25.dat", ".tmp/PC-009763/long2/slab_T8_c25_r2.dat", ".tmp/PC-009763/long2/slab_T8_c25_r3.dat"]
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
        write_csv("submission/PC-009763/data/harmonic_T8_c25_mean_profile.csv", prof_rows)

    # Save figures if matplotlib available
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # Fig 1: Harmonic sphere slab profiles (c=0.10 melt vs c=0.25 3-real mean vs T=6 c=0.22 vs T=5.5 c=0.20)
        fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), sharex=True, sharey=True)
        panels = [
            (axes[0, 0], "T=8, c=0.10 (liquid side, N=1000)", [".tmp/PC-009763/long2/slab_T8_c10_long.dat"], (1,5), (16,21)),
            (axes[0, 1], "T=8, c=0.25 (glass side, 3-real mean)", r_files, (1,5), (16,21)),
            (axes[1, 0], "T=6.0, c=0.22 (near/below $T_c$, N=1000)", [".tmp/PC-009763/below_tc/slab_T6_c22_t150k.dat"], (1,6), (20,26)),
            (axes[1, 1], "T=5.5, c=0.20 (below $T_c$, N=1000)", [".tmp/PC-009763/below_tc/slab_T55_c20_t150k.dat"], (1,6), (20,26)),
        ]
        rgrid = np.arange(0.25, 5.76, 0.5)
        for ax, title, paths, s1, s2 in panels:
            if not all(os.path.exists(p) for p in paths):
                continue
            Q0s, Q1s, Q2s = [], [], []
            t_end = 0
            for p in paths:
                _, _, pr = load_harm_seed(p)
                ts = sorted(pr.keys()); t_end = ts[-1]
                Q = profile_grid(pr, ts, rgrid, col=4)
                Q0s.append(Q[0]); Q1s.append(np.nanmean(Q[s1[0]:s1[1]], axis=0)); Q2s.append(np.nanmean(Q[s2[0]:s2[1]], axis=0))
            ax.plot(rgrid, np.nanmean(Q0s, axis=0), "k--", lw=1.2, label="t=0")
            m1, m2 = np.nanmean(Q1s, axis=0), np.nanmean(Q2s, axis=0)
            if len(paths) > 1:
                se1 = np.nanstd(Q1s, axis=0, ddof=1) / math.sqrt(len(paths))
                se2 = np.nanstd(Q2s, axis=0, ddof=1) / math.sqrt(len(paths))
                ax.errorbar(rgrid, m1, yerr=se1, fmt="o-", color="#1f77b4", ms=4, capsize=2, label="early")
                ax.errorbar(rgrid, m2, yerr=se2, fmt="s-", color="#d62728", ms=4, capsize=2, label=f"late (≤{int(t_end/1000)}k)")
            else:
                ax.plot(rgrid, m1, "o-", color="#1f77b4", ms=4, label="early")
                ax.plot(rgrid, m2, "s-", color="#d62728", ms=4, label=f"late (≤{int(t_end/1000)}k)")
            ax.axvline(2.5, color="gray", ls=":", lw=1.0)
            ax.set_title(title, fontsize=10)
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.25)
            ax.legend(fontsize=8, loc="upper right")
        for ax in axes[1]:
            ax.set_xlabel(r"$|z - z_c| / \sigma_{00}$")
        for ax in axes[:, 0]:
            ax.set_ylabel(r"Collective overlap $q_{\rm coll}(z,t)$")
        fig.suptitle("3D Binary Harmonic Spheres (Local Langevin MD): Seeded Slab Overlap Profiles", fontsize=12)
        fig.tight_layout()
        fig.savefig("submission/PC-009763/figures/fig1_harmonic_melting_vs_arrest.png", dpi=150)
        plt.close(fig)

        # Fig 2: t=300k T=8 c=0.25 slab vs N=2000 slab vs 3 spont curves
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.2))
        if os.path.exists(".tmp/PC-009763/long3/slab_T8_c25_t300k.dat"):
            _, G, pr = load_harm_seed(".tmp/PC-009763/long3/slab_T8_c25_t300k.dat")
            ts = sorted(pr.keys()); rg = np.arange(0.25, 5.76, 0.5)
            Q = profile_grid(pr, ts, rg, col=4)
            ax1.plot(rg, Q[0], "k--", lw=1.1, label="t=0")
            ax1.plot(rg, np.nanmean(Q[1:6], axis=0), "o-", ms=4, color="#1f77b4", label="10–50k")
            ax1.plot(rg, np.nanmean(Q[6:13], axis=0), "^-", ms=4, color="#2ca02c", label="60–120k")
            ax1.plot(rg, np.nanmean(Q[13:21], axis=0), "v-", ms=4, color="#ff7f0e", label="130–200k")
            ax1.plot(rg, np.nanmean(Q[21:], axis=0), "s-", ms=4, color="#d62728", label="210–300k")
            ax1.axvline(2.5, color="gray", ls=":")
            ax1.set_title("T=8, c=0.25 slab (N=1000, t=300k)", fontsize=10)
            ax1.set_xlabel(r"$|z - z_c|/\sigma_{00}$"); ax1.set_ylabel(r"$q_{\rm coll}(z,t)$")
            ax1.set_ylim(0, 1.05); ax1.grid(alpha=0.25); ax1.legend(fontsize=8)
        for p, lbl, col in [
            (".tmp/PC-009763/long1/spont_T8_c25.dat", "spont T=8 c=0.25 r1", "#1f77b4"),
            (".tmp/PC-009763/long2/spont_T8_c25_r2.dat", "spont T=8 c=0.25 r2", "#2ca02c"),
            (".tmp/PC-009763/long2/spont_T8_c25_r3.dat", "spont T=8 c=0.25 r3", "#9467bd"),
            (".tmp/PC-009763/below_tc/spont_T6_c22_t150k.dat", "spont T=6 c=0.22", "#ff7f0e"),
            (".tmp/PC-009763/below_tc/spont_T55_c20_t150k.dat", "spont T=5.5 c=0.20", "#d62728"),
        ]:
            if os.path.exists(p):
                _, A = load_harm_spont(p)
                ax2.plot(A[:, 0] / 1000.0, A[:, 2], "o-", ms=3, color=col, label=lbl)
        ax2.set_title("Unseeded (spontaneous) low-overlap trajectories", fontsize=10)
        ax2.set_xlabel(r"$t / 10^3$"); ax2.set_ylabel(r"Global $q_{\rm coll}(t)$")
        ax2.set_ylim(0.15, 0.50); ax2.grid(alpha=0.25); ax2.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig("submission/PC-009763/figures/fig2_t8_c25_interfacial_vs_spont.png", dpi=150)
        plt.close(fig)

        # Fig 3: NBC-2017 swap-assisted vs pure local
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.2))
        for p, lbl, col, ls in [
            (".tmp/PC-009763/nbc_prod/slab_N2k_T14_c30_sw.dat", "N=2000 T=0.14 c=0.30 swap (t=800)", "#d62728", "-"),
            (".tmp/PC-009763/nbc_seed/slab_T14_c20_sw.dat", "N=1000 T=0.14 c=0.20 swap (t=250)", "#1f77b4", "-"),
            (".tmp/PC-009763/nbc_prod/slab_T18_c35_loc2500.dat", "N=1000 T=0.18 c=0.35 local (t=2500)", "#2ca02c", "--"),
        ]:
            if not os.path.exists(p):
                continue
            _, _, pr = load_nbc(p)
            ts = sorted(pr.keys())
            a0, a1 = pr[ts[0]], pr[ts[-1]]
            ax1.plot(a0[:, 0], a1[:, 2] - a0[:, 2], "o", ls=ls, color=col, ms=4, label=lbl)
        ax1.axhline(0, color="k", lw=0.8)
        ax1.axvline(2.5, color="gray", ls=":")
        ax1.set_title(r"NBC-2017: $\Delta q_{\rm match}(z) = q(t_{\rm end}) - q(0)$", fontsize=10)
        ax1.set_xlabel(r"$|z - z_c| / \langle\sigma\rangle$")
        ax1.set_ylabel(r"$\Delta q_{\rm match}(z)$")
        ax1.grid(alpha=0.25); ax1.legend(fontsize=7.5)

        if os.path.exists(".tmp/PC-009763/nbc_prod/spont_N2k_T14_c30_sw.dat"):
            _, Gsp, _ = load_nbc(".tmp/PC-009763/nbc_prod/spont_N2k_T14_c30_sw.dat")
            ax2.plot(Gsp[:, 0], Gsp[:, 1], "o-", color="#d62728", ms=4, label=r"spont $q_{\rm match}$ (N=2k, T=0.14, c=0.30, swap)")
            ax2.plot(Gsp[:, 0], Gsp[:, 2], "s--", color="#ff7f0e", ms=4, label=r"spont $q_{\rm blind}$")
            ax2.plot(Gsp[:, 0], Gsp[:, 3], "^:", color="gray", ms=4, label=r"spont $q_{\rm self}$")
        ax2.set_title("NBC-2017 unseeded recovery under swap+local", fontsize=10)
        ax2.set_xlabel(r"$t$"); ax2.set_ylabel("Overlap")
        ax2.set_ylim(0, 0.70); ax2.grid(alpha=0.25); ax2.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig("submission/PC-009763/figures/fig3_nbc_swap_vs_local.png", dpi=150)
        plt.close(fig)
    except Exception as e:
        print("Plotting warning:", e)

    print(f"Wrote {len(hrows)} harmonic rows, {len(nrows)} NBC rows, {len(prows)} percolation rows.")


if __name__ == "__main__":
    main()
