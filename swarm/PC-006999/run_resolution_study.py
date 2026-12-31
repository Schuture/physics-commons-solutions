"""Multi-resolution PM convergence & T2 / T6 / T7 / T8 comparison study for PC-006999.

Directly addresses Review Round 2:
  1. Tests T2, T6 (spherical Eulerian), T7 (ellipsoidal Lagrangian), and T8
     (ellipsoidal Eulerian) against 128^3, 192^3 (all 4 production seeds:
     42, 101, 202, 303), and 256^3 (L=500 h^-1 Mpc) dark-matter PM simulations
     at fixed physical smoothing R_g = 500/256 = 1.953125 h^-1 Mpc across all
     9 z=0 Eulerian BD16 bins, the z=0 Lagrangian EST bins, and the redshift
     sweep, plus diagnostics separating PM force resolution from CIC mesh
     smoothing and testing smooth_mass_shells=False vs True.
  2. Computes T6 (spherical Eulerian) across all 9 z=0 BD16 bins (and redshift
     sweep) at matched and high n_mc, quantifying T6 vs T8 vs T2 at 128^3,
     192^3, and 256^3.
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from cosmology import FlatLCDM, top_hat_w
from spherical_model import delta_E_to_delta_L_exact
from cgmse_theory import predict_eulerian_selected_profile, predict_t2_spherical_baseline
from ellipsoidal_cgmse import predict_ellipsoidal_eulerian, predict_ellipsoidal_lagrangian
from pm3d_sim import (
    _filter_against_prev,
    _k_vectors,
    _prune_same_radius,
    advect_centers,
    find_su_voids,
    run_pm_simulation,
    stack_mesh_profiles,
)

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_PATH = os.path.join(DATA_DIR, "resolution_convergence.json")

SEEDS_4 = [42, 101, 202, 303]
BOX = 500.0
RG_PHYS = 500.0 / 256.0  # 1.953125 h^-1 Mpc
U_EDGES = np.linspace(0.0, 3.0, 16)
U_MID = 0.5 * (U_EDGES[:-1] + U_EDGES[1:])

# Exact 9 z=0 Eulerian BD16 bins matching run_benchmarks.py
BIN_SPECS_Z0 = [
    ("dv=-0.4", "threshold", -0.4, (11.0, 26.0, 61), 15.0, 19.0),
    ("dv=-0.5", "threshold", -0.5, (14.0, 26.0, 49), 15.0, 19.0),
    ("dv=-0.6", "threshold", -0.6, (11.0, 26.0, 61), 15.0, 19.0),
    ("dv=-0.7", "threshold", -0.7, (14.0, 26.0, 49), 15.0, 19.0),
    ("dv=-0.8", "threshold", -0.8, (11.0, 26.0, 61), 12.0, 17.0),
    ("R=12-15", "radius", -0.5, (11.0, 36.0, 101), 12.0, 15.0),
    ("R=15-19", "radius", -0.5, (11.0, 36.0, 101), 15.0, 19.0),
    ("R=19-24", "radius", -0.5, (11.0, 36.0, 101), 19.0, 24.0),
    ("R=24-32", "radius", -0.5, (11.0, 36.0, 101), 24.0, 32.0),
]


def rmse(a, b) -> float:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2))) if np.any(m) else float("nan")


def _rlist(x):
    return [round(float(v), 6) if np.isfinite(v) else None for v in x]


def _smooth_gaussian_3d(delta: np.ndarray, box: float, Rg: float) -> np.ndarray:
    ng = delta.shape[0]
    k1, kr = _k_vectors(ng, box)
    k2 = k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2
    dk = np.fft.rfftn(delta, axes=(0, 1, 2))
    dk *= np.exp(-0.5 * k2 * (Rg * Rg)).astype(np.float32)
    return np.fft.irfftn(dk, s=(ng, ng, ng), axes=(0, 1, 2)).astype(np.float32)


def _stack_particles_around_voids(pos: np.ndarray, centers: np.ndarray, radii: np.ndarray, box: float, u_edges: np.ndarray) -> np.ndarray:
    """Direct particle-count radial density profile delta_m(u) with zero CIC stacking smoothing."""
    nb = len(u_edges) - 1
    n_p = pos.shape[0]
    nbar = n_p / (box ** 3)
    nc = 24
    csize = box / nc
    ix = np.floor(pos[:, 0] / csize).astype(np.int32) % nc
    iy = np.floor(pos[:, 1] / csize).astype(np.int32) % nc
    iz = np.floor(pos[:, 2] / csize).astype(np.int32) % nc
    cid = (ix * nc + iy) * nc + iz
    order = np.argsort(cid)
    starts = np.searchsorted(cid[order], np.arange(nc ** 3))
    ends = np.searchsorted(cid[order], np.arange(nc ** 3), side="right")
    pos_s = pos[order]

    nv = centers.shape[0]
    profs = np.zeros((nv, nb), dtype=np.float64)
    vol_u = (4.0 * np.pi / 3.0) * np.diff(u_edges ** 3)
    for v in range(nv):
        cx, cy, cz = centers[v]
        rv = radii[v]
        rmax = u_edges[-1] * rv
        nrad = int(np.ceil(rmax / csize))
        icx = int(np.floor(cx / csize)) % nc
        icy = int(np.floor(cy / csize)) % nc
        icz = int(np.floor(cz / csize)) % nc
        cnt = np.zeros(nb, dtype=np.float64)
        for di in range(-nrad, nrad + 1):
            ii = (icx + di) % nc
            for dj in range(-nrad, nrad + 1):
                jj = (icy + dj) % nc
                for dk in range(-nrad, nrad + 1):
                    kk = (icz + dk) % nc
                    c = (ii * nc + jj) * nc + kk
                    s0, s1 = starts[c], ends[c]
                    if s0 == s1:
                        continue
                    dxp = pos_s[s0:s1, 0] - cx
                    dyp = pos_s[s0:s1, 1] - cy
                    dzp = pos_s[s0:s1, 2] - cz
                    dxp -= box * np.round(dxp / box)
                    dyp -= box * np.round(dyp / box)
                    dzp -= box * np.round(dzp / box)
                    u = np.sqrt(dxp * dxp + dyp * dyp + dzp * dzp) / rv
                    m = u < u_edges[-1]
                    if not np.any(m):
                        continue
                    bi = np.searchsorted(u_edges, u[m], side="right") - 1
                    bi = np.clip(bi, 0, nb - 1)
                    np.add.at(cnt, bi, 1.0)
        exp_cnt = nbar * (rv ** 3) * vol_u
        profs[v] = cnt / exp_cnt - 1.0
    return np.mean(profs, axis=0)


def _find_su_voids_multi_bd16(
    delta: np.ndarray,
    box: float,
    catalog_specs: list[tuple[tuple, float, np.ndarray]],
    R_g: float,
    overlap_fac: float = 1.0,
) -> dict[tuple, tuple[np.ndarray, np.ndarray]]:
    """Exact bit-for-bit equivalent of calling `find_su_voids(..., mode='banerjee_dalal')`
    separately for each (key, delta_v, radii) spec, sharing the expensive 3D irfftn
    computation across all catalogs that evaluate the same radius R.
    """
    ng = delta.shape[0]
    dx = box / ng
    k1, kr = _k_vectors(ng, box)
    kmod = np.sqrt(k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2)
    dk = np.fft.rfftn(delta, axes=(0, 1, 2))
    reg = np.exp(-0.5 * (kmod * R_g) ** 2) if R_g > 0.0 else 1.0

    # Union of all unique radii (rounded to 1e-9 for exact matching), sorted descending
    all_R = sorted({round(float(r), 9) for _, _, r_arr in catalog_specs for r in r_arr}, reverse=True)
    spec_rsets = {key: {round(float(r), 9) for r in r_arr} for key, _, r_arr in catalog_specs}
    acc_c = {key: [] for key, _, _ in catalog_specs}
    acc_r = {key: [] for key, _, _ in catalog_specs}

    for R in all_R:
        W = top_hat_w(kmod * R) * reg
        sm = np.fft.irfftn(dk * W.astype(np.float32), s=(ng, ng, ng), axes=(0, 1, 2))
        for key, dv, _ in catalog_specs:
            if R not in spec_rsets[key]:
                continue
            ix, iy, iz = np.nonzero(sm <= dv)
            if ix.size == 0:
                continue
            vals = sm[ix, iy, iz]
            ord_v = np.argsort(vals)
            ix, iy, iz = ix[ord_v], iy[ord_v], iz[ord_v]
            cand_c = np.column_stack([(ix + 0.5) * dx, (iy + 0.5) * dx, (iz + 0.5) * dx])
            if acc_c[key]:
                prev_c = np.vstack(acc_c[key])
                prev_r = np.concatenate(acc_r[key])
                keep_cand = _filter_against_prev(cand_c, R, prev_c, prev_r, box, overlap_fac)
                cand_c = cand_c[keep_cand]
                if cand_c.shape[0] == 0:
                    continue
            keep_self = _prune_same_radius(cand_c, R, box, overlap_fac)
            kept = cand_c[keep_self]
            if kept.shape[0] > 0:
                acc_c[key].append(kept)
                acc_r[key].append(np.full(kept.shape[0], R))

    out = {}
    for key, _, _ in catalog_specs:
        if not acc_c[key]:
            out[key] = (np.empty((0, 3)), np.empty(0))
        else:
            out[key] = (np.vstack(acc_c[key]), np.concatenate(acc_r[key]))
    return out


def _run_one_pm_seed(task: tuple) -> dict:
    ng, seed, Rg, do_z_sweep, do_stack_decomp = task
    cosmo = FlatLCDM.from_name("planck18")
    t0 = time.time()
    z_outs = (2.0, 1.0, 0.5, 0.0) if do_z_sweep else (0.0,)
    sim = run_pm_simulation(
        cosmo, ng=ng, box=BOX, z_init=49.0, z_outputs=z_outs, n_steps=50, seed=seed,
        use_2lpt=True, return_particles_at_z0=do_stack_decomp, cic_deconv=True,
    )
    dt_sim = time.time() - t0

    d0 = sim["snapshots"][0.0]["delta"]
    d0_sm = _smooth_gaussian_3d(d0, BOX, Rg) if do_stack_decomp else None
    pos0 = sim["snapshots"][0.0].pop("pos", None) if do_stack_decomp else None
    sim["snapshots"][0.0].pop("vel_u", None)

    t1 = time.time()
    # Shared-FFT exact BD16 void finding across all 6 unique (dv, rspec) catalogs
    unique_specs = []
    seen = set()
    for _bname, _grp, dv, rspec, _rlo, _rhi in BIN_SPECS_Z0:
        ckey = (dv, rspec)
        if ckey not in seen:
            seen.add(ckey)
            unique_specs.append((ckey, dv, np.linspace(rspec[0], rspec[1], rspec[2])))
    cat_cache = _find_su_voids_multi_bd16(d0, BOX, unique_specs, R_g=Rg)
    bd16_z0 = {}
    decomp_z0 = {}
    for bname, _grp, dv, rspec, rlo, rhi in BIN_SPECS_Z0:
        c_E, r_E = cat_cache[(dv, rspec)]
        sel = (r_E >= rlo) & (r_E <= rhi)
        nv = int(sel.sum())
        if nv >= 3:
            dm, sem, _, _ = stack_mesh_profiles(d0, c_E[sel], r_E[sel], BOX, U_EDGES)
            rv_m = float(r_E[sel].mean())
            bd16_z0[bname] = dict(n_voids=nv, mean_Rv=round(rv_m, 4), dm=_rlist(dm), sem=_rlist(sem))
            if do_stack_decomp and bname in ("dv=-0.5", "dv=-0.7", "R=12-15", "R=24-32"):
                dm_sm, _, _, _ = stack_mesh_profiles(d0_sm, c_E[sel], r_E[sel], BOX, U_EDGES)
                dm_pt = _stack_particles_around_voids(pos0, c_E[sel], r_E[sel], BOX, U_EDGES)
                decomp_z0[bname] = dict(dm_cic=_rlist(dm), dm_rg_smoothed=_rlist(dm_sm), dm_particles=_rlist(dm_pt))
        else:
            bd16_z0[bname] = dict(n_voids=nv, mean_Rv=None, dm=None, sem=None)

    # Lagrangian EST z=0 voids (dv=-0.5, -0.7)
    lag_z0 = {}
    Da0 = cosmo.growth_D(1.0)
    r_lag_grid = np.linspace(10.0, 20.0, 41)
    for dv in [-0.5, -0.7]:
        dL_z0, Rrat = delta_E_to_delta_L_exact(cosmo, dv, a_end=1.0)
        c_L, r_L = find_su_voids(sim["delta_L_z0"], BOX, dL_z0, r_lag_grid, R_g=Rg, non_overlapping=True, mode="minima_crossing")
        sel = (r_L >= 12.0) & (r_L <= 15.0)
        nv = int(sel.sum())
        if nv >= 3:
            c_s, r_s = c_L[sel], r_L[sel]
            c_a = advect_centers(c_s, sim["psi1"], Da0, BOX, float(r_s.mean()))
            dm_f, _, _, _ = stack_mesh_profiles(d0, c_s, r_s * Rrat, BOX, U_EDGES)
            dm_a, _, _, _ = stack_mesh_profiles(d0, c_a, r_s * Rrat, BOX, U_EDGES)
            lag_z0[f"dv={dv:+.1f}"] = dict(
                n_voids=nv, mean_Rv=round(float(r_s.mean() * Rrat), 4),
                pm_fix=_rlist(dm_f), pm_adv=_rlist(dm_a),
            )

    # Redshift sweep (Eulerian BD16 & Lagrangian advected)
    z_sweep = {}
    if do_z_sweep:
        for zv in [0.0, 0.5, 1.0, 2.0]:
            dv = -0.5 if zv <= 1.0 else -0.4
            r_lo, r_hi = (14.0, 18.0) if zv <= 1.0 else (12.0, 16.0)
            dz = sim["snapshots"][zv]["delta"]
            c_E, r_E = find_su_voids(dz, BOX, dv, np.linspace(11.0, 24.0, 53), R_g=Rg, non_overlapping=True, mode="banerjee_dalal")
            sel = (r_E >= r_lo) & (r_E <= r_hi)
            eul_rec = None
            if sel.sum() >= 3:
                dm_e, _, _, _ = stack_mesh_profiles(dz, c_E[sel], r_E[sel], BOX, U_EDGES)
                eul_rec = dict(n_voids=int(sel.sum()), mean_Rv=round(float(r_E[sel].mean()), 4), dm=_rlist(dm_e))
            a_end = 1.0 / (1.0 + zv)
            Da = cosmo.growth_D(a_end)
            dL_z0, Rrat = delta_E_to_delta_L_exact(cosmo, dv, a_end=a_end)
            c_L, r_L = find_su_voids(sim["delta_L_z0"], BOX, dL_z0, r_lag_grid, R_g=Rg, non_overlapping=True, mode="minima_crossing")
            sel_l = (r_L >= 11.5) & (r_L <= 14.5)
            lag_rec = None
            if sel_l.sum() >= 3:
                c_s, r_s = c_L[sel_l], r_L[sel_l]
                c_a = advect_centers(c_s, sim["psi1"], Da, BOX, float(r_s.mean()))
                dm_a, _, _, _ = stack_mesh_profiles(dz, c_a, r_s * Rrat, BOX, U_EDGES)
                lag_rec = dict(n_voids=int(sel_l.sum()), mean_Rv=round(float(r_s.mean() * Rrat), 4), pm_adv=_rlist(dm_a))
            z_sweep[f"z={zv:.1f}"] = dict(z=zv, dv=dv, eul=eul_rec, lag=lag_rec)

    dt_vf = time.time() - t1
    del sim, d0, d0_sm, pos0
    gc.collect()
    print(f"  PM N={ng}^3 seed={seed} Rg={Rg:.3f}: sim={dt_sim:.1f}s, vf={dt_vf:.1f}s", flush=True)
    return dict(
        ng=ng, box=BOX, dx=round(BOX / ng, 4), seed=seed, R_g=round(Rg, 6),
        runtime_sim_s=round(dt_sim, 1), runtime_vf_s=round(dt_vf, 1),
        bd16_z0=bd16_z0, lag_z0=lag_z0, z_sweep=z_sweep, stack_decomp_z0=decomp_z0,
    )


def _aggregate_seeds(seed_runs: list[dict], seed_subset: list[int] | None = None) -> dict:
    runs = [r for r in seed_runs if seed_subset is None or r["seed"] in seed_subset]
    out = dict(
        ng=runs[0]["ng"], box=runs[0]["box"], dx=runs[0]["dx"], R_g=runs[0]["R_g"],
        seeds=[r["seed"] for r in runs], bd16_z0={}, lag_z0={}, z_sweep={},
    )
    for bname, *_ in BIN_SPECS_Z0:
        dms, ns, rvs = [], [], []
        for r in runs:
            b = r["bd16_z0"].get(bname)
            if b and b["dm"] is not None:
                dms.append(b["dm"])
                ns.append(b["n_voids"])
                rvs.append(b["mean_Rv"])
        if dms:
            w = np.array(ns, dtype=np.float64)
            arr = np.array(dms, dtype=np.float64)
            mean_d = np.average(arr, axis=0, weights=w)
            sem_d = np.std(arr, axis=0, ddof=1) / np.sqrt(len(arr)) if len(arr) > 1 else np.zeros_like(mean_d)
            out["bd16_z0"][bname] = dict(
                n_voids_total=int(np.sum(w)), n_seeds=len(arr),
                mean_Rv=round(float(np.average(rvs, weights=w)), 3),
                dm=_rlist(mean_d), sem=_rlist(sem_d),
            )
    for lk in ["dv=-0.5", "dv=-0.7"]:
        fs, advs, ns, rvs = [], [], [], []
        for r in runs:
            b = r["lag_z0"].get(lk)
            if b:
                fs.append(b["pm_fix"])
                advs.append(b["pm_adv"])
                ns.append(b["n_voids"])
                rvs.append(b["mean_Rv"])
        if fs:
            w = np.array(ns, dtype=np.float64)
            f_arr, a_arr = np.array(fs), np.array(advs)
            out["lag_z0"][lk] = dict(
                n_voids_total=int(np.sum(w)), n_seeds=len(fs),
                mean_Rv=round(float(np.average(rvs, weights=w)), 3),
                pm_fix=_rlist(np.average(f_arr, axis=0, weights=w)),
                pm_fix_sem=_rlist(np.std(f_arr, axis=0, ddof=1) / np.sqrt(len(fs)) if len(fs) > 1 else np.zeros(15)),
                pm_adv=_rlist(np.average(a_arr, axis=0, weights=w)),
                pm_adv_sem=_rlist(np.std(a_arr, axis=0, ddof=1) / np.sqrt(len(fs)) if len(fs) > 1 else np.zeros(15)),
            )
    for zk in ["z=0.0", "z=0.5", "z=1.0", "z=2.0"]:
        es, ens, ervs = [], [], []
        ls, lns, lrvs = [], [], []
        for r in runs:
            b = r["z_sweep"].get(zk)
            if not b:
                continue
            if b.get("eul"):
                es.append(b["eul"]["dm"]); ens.append(b["eul"]["n_voids"]); ervs.append(b["eul"]["mean_Rv"])
            if b.get("lag"):
                ls.append(b["lag"]["pm_adv"]); lns.append(b["lag"]["n_voids"]); lrvs.append(b["lag"]["mean_Rv"])
        if es or ls:
            rec = {}
            if es:
                w = np.array(ens, float); arr = np.array(es)
                rec["eul"] = dict(
                    n_voids_total=int(np.sum(w)), mean_Rv=round(float(np.average(ervs, weights=w)), 3),
                    dm=_rlist(np.average(arr, axis=0, weights=w)),
                    sem=_rlist(np.std(arr, axis=0, ddof=1) / np.sqrt(len(arr)) if len(arr) > 1 else np.zeros(15)),
                )
            if ls:
                w = np.array(lns, float); arr = np.array(ls)
                rec["lag"] = dict(
                    n_voids_total=int(np.sum(w)), mean_Rv=round(float(np.average(lrvs, weights=w)), 3),
                    pm_adv=_rlist(np.average(arr, axis=0, weights=w)),
                    pm_adv_sem=_rlist(np.std(arr, axis=0, ddof=1) / np.sqrt(len(arr)) if len(arr) > 1 else np.zeros(15)),
                )
            out["z_sweep"][zk] = rec
    return out


def _eval_theory_bin(task: tuple) -> tuple[str, dict]:
    tag, z, Rv, dv, Rg, smooth_mass, n_mc_t6, n_mc_t8, run_t7 = task
    cosmo = FlatLCDM.from_name("planck18")
    t0 = time.time()
    t2 = predict_t2_spherical_baseline(
        cosmo, z, Rv, dv, R_g=Rg, n_shells=128,
        r_edges_override=U_EDGES * Rv, smooth_mass_shells=smooth_mass, seed=7,
    )
    t6 = predict_eulerian_selected_profile(
        cosmo, z, Rv, dv, R_g=Rg, n_shells=128, n_mc=n_mc_t6, n_steps=50,
        n_rbins=15, smooth_mass_shells=smooth_mass, seed=7,
    )
    out = dict(
        z=z, dv=dv, R_v=round(Rv, 4), R_g=round(Rg, 6), smooth_mass_shells=smooth_mass,
        T2=_rlist(t2["delta_t2"]),
        T2_exactbin=_rlist(t2["delta_t2_exactbin"]),
        T6=_rlist(t6["delta_t6"]),
        T6_ess=round(float(t6["ess_selected"]), 1),
        T6_sel=int(t6["n_selected"]),
    )
    if run_t7:
        t7 = predict_ellipsoidal_lagrangian(
            cosmo, z, Rv, dv, R_g=Rg, n_shells=128, n_mc=2000, n_steps=60, n_dirs=32,
            r_edges_override=U_EDGES * Rv, smooth_mass_shells=smooth_mass, seed=7,
        )
        out["T7"] = _rlist(t7["delta_t7"])
    if n_mc_t8 > 0:
        t8 = predict_ellipsoidal_eulerian(
            cosmo, z, Rv, dv, R_g=Rg, n_shells=128, n_mc=n_mc_t8, n_steps=50, n_dirs=32,
            n_rbins=15, smooth_mass_shells=smooth_mass, seed=7,
        )
        out["T8"] = _rlist(t8["delta_t8"])
        out["T8_mc_err"] = _rlist(t8["mc_err_t8"])
        out["T8_ess"] = round(float(t8["ess_selected"]), 1)
        out["T8_sel"] = int(t8["n_selected"])
        out["T8_unclosed"] = int(t8["n_unclosed_outer"])
        out["T8_mc_max"] = round(float(np.max(t8["mc_err_t8"])), 5)
    out["runtime_s"] = round(time.time() - t0, 1)
    print(f"  theory {tag} (Rv={Rv:.3f}, sm={smooth_mass}, T6={n_mc_t6}, T8={n_mc_t8}) done in {out['runtime_s']}s", flush=True)
    return tag, out


def load_existing(path: str = OUT_PATH) -> dict:
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return dict(box=BOX, R_g_fixed=RG_PHYS, u_mid=_rlist(U_MID), u_edges=_rlist(U_EDGES))


def save_data(d: dict, path: str = OUT_PATH) -> None:
    with open(path, "w") as f:
        json.dump(d, f, indent=2)
    print(f"Saved {path}", flush=True)


def compute_summary_tables(data: dict) -> dict:
    """Compute all RMSE comparisons (stored predictions & freshly evaluated predictions)
    across 128^3, 192^3, and 256^3, plus win counts and 9-bin means.
    """
    prod = json.load(open(os.path.join(DATA_DIR, "production_benchmarks.json")))
    diag = json.load(open(os.path.join(DATA_DIR, "diagnostics.json")))

    # Stored 128^3 predictions for the 9 z=0 BD16 bins
    stored = {}
    for bname, grp, dv, *_ in BIN_SPECS_Z0:
        rec = prod["threshold_sweep_z0"][bname] if grp == "threshold" else prod["radius_sweep_z0_dv05"][bname]
        t6_entry = data.get("theory_t6_128", {}).get(bname, {})
        t8_hi = (
            diag["t8_high_nmc_48k_diagnostic"].get(bname, {}).get("T8_48k")
            or data.get("theory_t8_48k_128", {}).get(bname, {}).get("T8")
            or (rec["T8"] if bname in ("dv=-0.7", "dv=-0.8") else None)
        )
        stored[bname] = dict(
            dv=dv, mean_Rv_128=rec["mean_Rv"],
            bd16_128_4seed=rec["bd16"],
            T2=rec["T2"], T2_exactbin=rec["T2_exactbin"],
            T6=t6_entry.get("T6"),
            T6_48k=data.get("theory_t6_48k_128", {}).get(bname, {}).get("T6"),
            T7=rec["T7"], T8=rec["T8"],
            T8_hi=t8_hi,
        )

    def _eval_vs_sim(sim_bd16: dict, pred_map: dict, label: str) -> dict:
        per_bin = {}
        models = ["T2", "T2_exactbin", "T6", "T6_48k", "T7", "T8", "T8_hi"]
        accum = {m: [] for m in models}
        for bname, *_ in BIN_SPECS_Z0:
            if bname not in sim_bd16 or sim_bd16[bname].get("dm") is None:
                continue
            obs = sim_bd16[bname]["dm"]
            pm = pred_map[bname]
            row = dict(n_voids=sim_bd16[bname].get("n_voids_total", sim_bd16[bname].get("n_voids")), mean_Rv=sim_bd16[bname]["mean_Rv"])
            for m in models:
                if pm.get(m) is not None:
                    val = round(rmse(pm[m], obs), 4)
                    row[f"rmse_{m}"] = val
                    accum[m].append(val)
            per_bin[bname] = row

        # Win counts & means across the 9 bins
        def _wins(a_key, b_key):
            wa = wb = ties = 0
            for bname in per_bin:
                va = per_bin[bname].get(f"rmse_{a_key}")
                vb = per_bin[bname].get(f"rmse_{b_key}")
                if va is None or vb is None:
                    continue
                if va < vb:
                    wa += 1
                elif vb < va:
                    wb += 1
                else:
                    ties += 1
            return dict(a_wins=wa, b_wins=wb, ties=ties)

        means = {m: round(float(np.mean(v)), 4) for m, v in accum.items() if len(v) == 9}
        return dict(
            label=label,
            per_bin=per_bin,
            mean_9bins=means,
            wins_T8_vs_T2=_wins("T8", "T2"),
            wins_T6_vs_T8=_wins("T6", "T8"),
            wins_T6_vs_T2=_wins("T6", "T2"),
            wins_T8_hi_vs_T2=_wins("T8_hi", "T2") if len(accum["T8_hi"]) == 9 else None,
            wins_T6_48k_vs_T8_hi=_wins("T6_48k", "T8_hi") if (len(accum["T8_hi"]) == 9 and len(accum["T6_48k"]) == 9) else None,
        )

    summary = {}
    # 128^3 4-seed production
    sim_128_4 = {
        bname: dict(
            n_voids_total=(prod["threshold_sweep_z0"][bname] if grp == "threshold" else prod["radius_sweep_z0_dv05"][bname])["n_voids"],
            mean_Rv=(prod["threshold_sweep_z0"][bname] if grp == "threshold" else prod["radius_sweep_z0_dv05"][bname])["mean_Rv"],
            dm=(prod["threshold_sweep_z0"][bname] if grp == "threshold" else prod["radius_sweep_z0_dv05"][bname])["bd16"],
        )
        for bname, grp, *_ in BIN_SPECS_Z0
    }
    summary["N128_4seed_vs_stored"] = _eval_vs_sim(sim_128_4, stored, "128^3 (4 seeds) vs stored 128^3 predictions")

    if "pm128_seed42" in data:
        summary["N128_seed42_vs_stored"] = _eval_vs_sim(data["pm128_seed42"]["bd16_z0"], stored, "128^3 (seed 42) vs stored 128^3 predictions")
    if "pm192_agg_seed42" in data:
        summary["N192_seed42_vs_stored"] = _eval_vs_sim(data["pm192_agg_seed42"]["bd16_z0"], stored, "192^3 (seed 42) vs stored 128^3 predictions")
    if "pm192_agg_2seed" in data:
        summary["N192_2seed_vs_stored"] = _eval_vs_sim(data["pm192_agg_2seed"]["bd16_z0"], stored, "192^3 (seeds 42,101) vs stored 128^3 predictions")
    if "pm192_agg_4seed" in data:
        summary["N192_4seed_vs_stored"] = _eval_vs_sim(data["pm192_agg_4seed"]["bd16_z0"], stored, "192^3 (4 seeds) vs stored 128^3 predictions")
        if "theory_192_matched_Rv" in data:
            summary["N192_4seed_vs_matched_Rv"] = _eval_vs_sim(data["pm192_agg_4seed"]["bd16_z0"], data["theory_192_matched_Rv"], "192^3 (4 seeds) vs freshly evaluated predictions at 192^3 <R_v>")
        if "theory_192_pure_tophat" in data:
            summary["N192_4seed_vs_pure_tophat"] = _eval_vs_sim(data["pm192_agg_4seed"]["bd16_z0"], data["theory_192_pure_tophat"], "192^3 (4 seeds) vs pure-tophat (smooth_mass_shells=False) predictions")
    if "pm256_agg" in data:
        summary["N256_vs_stored"] = _eval_vs_sim(data["pm256_agg"]["bd16_z0"], stored, f"256^3 (seeds {data['pm256_agg']['seeds']}) vs stored 128^3 predictions")
        if "theory_256_matched_Rv" in data:
            summary["N256_vs_matched_Rv"] = _eval_vs_sim(data["pm256_agg"]["bd16_z0"], data["theory_256_matched_Rv"], f"256^3 (seeds {data['pm256_agg']['seeds']}) vs freshly evaluated predictions at 256^3 <R_v>")
        if "theory_192_pure_tophat" in data:
            summary["N256_vs_pure_tophat"] = _eval_vs_sim(data["pm256_agg"]["bd16_z0"], data["theory_192_pure_tophat"], f"256^3 (seeds {data['pm256_agg']['seeds']}) vs pure-tophat (smooth_mass_shells=False) predictions")
    if "pm192_rg130_agg" in data and "theory_192_rg130" in data:
        summary["N192_Rg130_vs_matched"] = _eval_vs_sim(data["pm192_rg130_agg"]["bd16_z0"], data["theory_192_rg130"], "192^3 (R_g=0.5*dx=1.302) vs matched-R_g predictions")

    # Mesh-to-mesh PM profile convergence across all 9 bins
    mesh_conv = {}
    if "pm192_agg_4seed" in data:
        mesh_conv["128_vs_192_4seed"] = {
            b: round(rmse(sim_128_4[b]["dm"], data["pm192_agg_4seed"]["bd16_z0"][b]["dm"]), 4)
            for b, *_ in BIN_SPECS_Z0
        }
    if "pm256_agg" in data and "pm192_agg_4seed" in data:
        s256 = data["pm256_agg"]["seeds"]
        # Compare 192^3 on the EXACT same seeds as 256^3 to avoid cosmic-variance noise!
        pm192_same = _aggregate_seeds(data["pm192_seeds"], s256)
        mesh_conv["192_vs_256_same_seeds"] = {
            b: round(rmse(pm192_same["bd16_z0"][b]["dm"], data["pm256_agg"]["bd16_z0"][b]["dm"]), 4)
            for b, *_ in BIN_SPECS_Z0
        }
        mesh_conv["128_vs_256_4vsSame"] = {
            b: round(rmse(sim_128_4[b]["dm"], data["pm256_agg"]["bd16_z0"][b]["dm"]), 4)
            for b, *_ in BIN_SPECS_Z0
        }
        if "pm128_seed42" in data:
            p192_42 = _aggregate_seeds(data["pm192_seeds"], [42])
            p256_42 = _aggregate_seeds(data["pm256_seeds"], [42])
            mesh_conv["seed42_128_vs_192"] = {
                b: round(rmse(data["pm128_seed42"]["bd16_z0"][b]["dm"], p192_42["bd16_z0"][b]["dm"]), 4)
                for b, *_ in BIN_SPECS_Z0
            }
            mesh_conv["seed42_192_vs_256"] = {
                b: round(rmse(p192_42["bd16_z0"][b]["dm"], p256_42["bd16_z0"][b]["dm"]), 4)
                for b, *_ in BIN_SPECS_Z0
            }
    summary["pm_mesh_convergence_rmse"] = mesh_conv
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["all", "pm128_192", "pm256", "pm192_rg130", "theory", "t8_high_nmc", "summary"], default="all")
    ap.add_argument("--seeds256", type=str, default="42", help="Comma-separated seeds for 256^3 runs")
    ap.add_argument("--workers", type=int, default=2, help="Number of parallel workers for theory/192 runs")
    ap.add_argument("--out", type=str, default=OUT_PATH, help="Output JSON path")
    ap.add_argument("--merge", type=str, default="", help="Optional JSON file to merge into --out before summary")
    args = ap.parse_args()

    t_all = time.time()
    out_path = args.out
    data = load_existing(out_path)
    if args.merge and os.path.exists(args.merge):
        extra = json.load(open(args.merge))
        for k, v in extra.items():
            if k not in ("box", "R_g_fixed", "u_mid", "u_edges", "summary"):
                data[k] = v

    if args.stage in ("all", "pm128_192"):
        print("\n=== [Stage pm128_192] 128^3 (seed 42) + 192^3 (4 seeds: 42,101,202,303) at fixed R_g=1.953 ===", flush=True)
        # 128^3 seed 42 (with stacking decomposition too)
        data["pm128_seed42"] = _run_one_pm_seed((128, 42, RG_PHYS, False, True))
        # 192^3 all 4 seeds (seed 42 gets stacking decomposition: CIC vs R_g-smoothed vs direct particles)
        tasks_192 = [
            (192, sd, RG_PHYS, True, sd == 42)
            for sd in SEEDS_4
        ]
        runs_192 = []
        if args.workers > 1:
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                for r in ex.map(_run_one_pm_seed, tasks_192):
                    runs_192.append(r)
        else:
            runs_192 = [_run_one_pm_seed(t) for t in tasks_192]
        data["pm192_seeds"] = runs_192
        data["pm192_agg_seed42"] = _aggregate_seeds(runs_192, [42])
        data["pm192_agg_2seed"] = _aggregate_seeds(runs_192, [42, 101])
        data["pm192_agg_4seed"] = _aggregate_seeds(runs_192, SEEDS_4)
        save_data(data, out_path)

    if args.stage in ("all", "pm256"):
        seeds_256 = [int(s.strip()) for s in args.seeds256.split(",") if s.strip()]
        print(f"\n=== [Stage pm256] 256^3 (seeds={seeds_256}) at fixed R_g=1.953 (sequential for RAM safety) ===", flush=True)
        existing_256 = {r["seed"]: r for r in data.get("pm256_seeds", [])}
        for sd in seeds_256:
            existing_256[sd] = _run_one_pm_seed((256, sd, RG_PHYS, False, False))
            # Save incrementally after each seed!
            ordered = [existing_256[s] for s in sorted(existing_256)]
            data["pm256_seeds"] = ordered
            data["pm256_agg"] = _aggregate_seeds(ordered)
            save_data(data, out_path)

    if args.stage in ("all", "pm192_rg130"):
        print("\n=== [Stage pm192_rg130] 192^3 (seeds 42,101) at grid-scaled R_g = 0.5*dx = 1.302 ===", flush=True)
        rg130 = 0.5 * (BOX / 192.0)
        tasks_rg = [(192, sd, rg130, False, False) for sd in [42, 101]]
        if args.workers > 1:
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                runs_rg = list(ex.map(_run_one_pm_seed, tasks_rg))
        else:
            runs_rg = [_run_one_pm_seed(t) for t in tasks_rg]
        data["pm192_rg130_seeds"] = runs_rg
        data["pm192_rg130_agg"] = _aggregate_seeds(runs_rg)
        save_data(data, out_path)

    def _run_tasks(tasks):
        if args.workers > 1:
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                return dict(ex.map(_eval_theory_bin, tasks))
        return dict(_eval_theory_bin(t) for t in tasks)

    if args.stage in ("all", "theory"):
        print(f"\n=== [Stage theory] T2, T6, T7, T8 across 128^3, 192^3, 256^3 & pure-tophat (workers={args.workers}) ===", flush=True)
        prod = json.load(open(os.path.join(DATA_DIR, "production_benchmarks.json")))

        # (1) T6 (16k and 48k) at exact 128^3 mean_Rv for all 9 z=0 bins + redshift sweep
        t6_tasks_128 = []
        t6_48k_tasks_128 = []
        for bname, grp, dv, *_ in BIN_SPECS_Z0:
            rec = prod["threshold_sweep_z0"][bname] if grp == "threshold" else prod["radius_sweep_z0_dv05"][bname]
            t6_tasks_128.append((bname, 0.0, rec["mean_Rv"], dv, RG_PHYS, True, 16000, 0, False))
            t6_48k_tasks_128.append((bname, 0.0, rec["mean_Rv"], dv, RG_PHYS, True, 48000, 0, False))
        data["theory_t6_128"] = _run_tasks(t6_tasks_128)
        data["theory_t6_48k_128"] = _run_tasks(t6_48k_tasks_128)

        # T6 on redshift sweep (128^3 exact eul_Rv)
        t6_z_tasks = [
            (zk, rec["z"], rec["eul_Rv"], rec["dv"], RG_PHYS, True, 16000, 0, False)
            for zk, rec in prod["redshift_sweep"].items()
        ]
        data["theory_t6_redshift_128"] = _run_tasks(t6_z_tasks)
        save_data(data, out_path)

        # (2) Freshly evaluated T2, T6, T7, T8 at 192^3 4-seed mean_Rv (smooth_mass_shells=True & False)
        if "pm192_agg_4seed" in data:
            tasks_192_th = []
            tasks_192_pure = []
            for bname, _grp, dv, *_ in BIN_SPECS_Z0:
                rv192 = data["pm192_agg_4seed"]["bd16_z0"][bname]["mean_Rv"]
                tasks_192_th.append((bname, 0.0, rv192, dv, RG_PHYS, True, 16000, 16000, True))
                tasks_192_pure.append((bname, 0.0, rv192, dv, RG_PHYS, False, 16000, 16000, True))
            data["theory_192_matched_Rv"] = _run_tasks(tasks_192_th)
            save_data(data, out_path)
            data["theory_192_pure_tophat"] = _run_tasks(tasks_192_pure)
            save_data(data, out_path)

        # (3) Freshly evaluated T2, T6, T7, T8 at 256^3 mean_Rv
        if "pm256_agg" in data:
            tasks_256_th = []
            for bname, _grp, dv, *_ in BIN_SPECS_Z0:
                rv256 = data["pm256_agg"]["bd16_z0"][bname]["mean_Rv"]
                tasks_256_th.append((bname, 0.0, rv256, dv, RG_PHYS, True, 16000, 16000, True))
            data["theory_256_matched_Rv"] = _run_tasks(tasks_256_th)
            save_data(data, out_path)

        # (4) Matched-R_g=1.302 theory if pm192_rg130 was run
        if "pm192_rg130_agg" in data:
            rg130 = 0.5 * (BOX / 192.0)
            tasks_rg_th = []
            for bname, _grp, dv, *_ in BIN_SPECS_Z0:
                rv_rg = data["pm192_rg130_agg"]["bd16_z0"][bname]["mean_Rv"]
                tasks_rg_th.append((bname, 0.0, rv_rg, dv, rg130, True, 16000, 16000, True))
            data["theory_192_rg130"] = _run_tasks(tasks_rg_th)
            save_data(data, out_path)

    if args.stage in ("all", "t8_high_nmc"):
        print(f"\n=== [Stage t8_high_nmc] High-N_MC (48000) T8 on dv=-0.4, -0.5, R=12-15, R=19-24 (workers={args.workers}) ===", flush=True)
        prod = json.load(open(os.path.join(DATA_DIR, "production_benchmarks.json")))
        hi_tasks = []
        for bname, grp, dv, *_ in BIN_SPECS_Z0:
            if bname not in ("dv=-0.4", "dv=-0.5", "R=12-15", "R=19-24"):
                continue
            rec = prod["threshold_sweep_z0"][bname] if grp == "threshold" else prod["radius_sweep_z0_dv05"][bname]
            hi_tasks.append((bname, 0.0, rec["mean_Rv"], dv, RG_PHYS, True, 48000, 48000, False))
        data["theory_t8_48k_128"] = _run_tasks(hi_tasks)
        save_data(data, out_path)

    if args.stage in ("all", "summary", "pm128_192", "pm256", "pm192_rg130", "theory", "t8_high_nmc"):
        data["summary"] = compute_summary_tables(data)
        save_data(data, out_path)
        print("\n=== SUMMARY SNAPSHOT ===", flush=True)
        for k, v in data["summary"].items():
            if k == "pm_mesh_convergence_rmse":
                print(f"  {k}: {v}")
            else:
                print(f"  {k:28s}: means={v['mean_9bins']} | T8vsT2={v['wins_T8_vs_T2']} | T6vsT8={v['wins_T6_vs_T8']} | T6vsT2={v['wins_T6_vs_T2']}")

    print(f"\nStage '{args.stage}' complete in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
