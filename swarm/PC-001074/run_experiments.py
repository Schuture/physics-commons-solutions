"""Production & convergence experiment driver for PC-001074.

Runs paired common-random-number (CRN) ensembles comparing:
  - M=1 (linear dispersive focusing)
  - Exact 2nd-order bound waves (Sharma & Dean 1981 / Longuet-Higgins 1963 / Forristall 2000)
  - HOS M=2 (diagnostic only: contains spurious O(eps^3) iterated-quadratic frequency shift!)
  - HOS M=3 (West et al. 1987 cubic 4-wave resonant/quasi-resonant dynamical focusing + bound waves)
  - HOS M=4 (optional convergence check beyond M=3)
  - Free-wave 3D dispersion-shell filtered M=3 (Maestrini et al. 2026 principle)

Every independent random-phase realization is the cluster unit for bootstrap CIs.
"""
from __future__ import annotations
import argparse
import json
import math
import os
import pathlib
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

# Enforce single-thread BLAS/FFT/Numba per worker process
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

from spectra import build_nd_wavenumber_spectrum
from hos2d import HOS2D, init_modes_list, modes_to_eta_phi_h
from second_order import (
    precompute_second_order_table,
    eval_second_order_fast,
    eval_second_order_batch,
    rayleigh_exceedance,
    tayfun_crest_exceedance,
    boccotti_height_exceedance,
)
from wave_stats import (
    extract_spatial_waves,
    extract_buoy_waves,
    field_moments,
    cluster_bootstrap_rate,
    cluster_bootstrap_diff,
    cluster_bootstrap_mean,
    wilson_ci,
    free_wave_dispersion_filter_3d,
)

OBS_JSON = pathlib.Path(__file__).parent / "obs_spectra_46001_2024.json"
H_THRESHOLDS = [1.4, 1.6, 1.8, 2.0, 2.2]
C_THRESHOLDS = [1.0, 1.1, 1.2, 1.25, 1.35]
TP = 2.0 * math.pi


def _prepare_pruned_2nd_order(sp: dict, keep_frac: float = 0.98):
    """Select active modes carrying `keep_frac` of total energy for exact Sharma-Dean 2nd-order."""
    S = sp["S"]
    Nx, Ny = sp["Nx"], sp["Ny"]
    kx_full = np.fft.fftfreq(Nx, d=sp["Lx"] / Nx) * 2.0 * np.pi
    ky_full = np.fft.fftfreq(Ny, d=sp["Ly"] / Ny) * 2.0 * np.pi if Ny > 1 else np.array([0.0])
    KX, KY = np.meshgrid(kx_full, ky_full)
    flat_s = S.ravel()
    nz = np.nonzero(flat_s > 0.0)[0]
    order = nz[np.argsort(flat_s[nz])[::-1]]
    cs = np.cumsum(flat_s[order]) / np.sum(flat_s[order])
    if keep_frac >= 0.999999 or len(order) <= 400:
        sel = order
    else:
        n_keep = int(np.searchsorted(cs, keep_frac)) + 1
        sel = order[:n_keep]
    # Map (iy, ix) -> rank in sel (or -1) for CRN extraction of A0
    iy_sel, ix_sel = np.unravel_index(sel, S.shape)
    # Exclude Nyquist and DC to match hos.base_mask
    keep_mask = np.ones(len(sel), dtype=bool)
    for j in range(len(sel)):
        ix, iy = int(ix_sel[j]), int(iy_sel[j])
        if Nx % 2 == 0 and ix == Nx // 2:
            keep_mask[j] = False
        if Ny > 1 and Ny % 2 == 0 and iy == Ny // 2:
            keep_mask[j] = False
        if ix == 0 and iy == 0:
            keep_mask[j] = False
    iy_sel = iy_sel[keep_mask]
    ix_sel = ix_sel[keep_mask]
    kx_sel = KX[iy_sel, ix_sel]
    ky_sel = KY[iy_sel, ix_sel]
    tab = precompute_second_order_table(ix_sel, iy_sel, kx_sel, ky_sel, Nx, Ny, g=1.0)
    # Dict mapping (iy, ix) -> position in A0 list
    mode_map = {(int(iy_sel[j]), int(ix_sel[j])): j for j in range(len(iy_sel))}
    actual_frac = float(np.sum(S[iy_sel, ix_sel]) / np.sum(S))
    return mode_map, tab, ix_sel, iy_sel, kx_sel, ky_sel, actual_frac


def _eval_one_realization(args):
    """Run one independent random-phase realization across all requested models (CRN paired)."""
    (
        cfg,
        real_idx,
        seed,
        S_mode,
        Lx,
        Ly,
    ) = args
    Nx, Ny = cfg["Nx"], cfg["Ny"]
    dt = TP / cfg["dt_div"]
    Ta = cfg["Ta_tp"] * TP
    T_end = cfg["T_end_tp"] * TP
    T_stat_start = cfg["T_stat_start_tp"] * TP
    n_steps = int(round(T_end / dt))
    snap_stride = max(1, int(round(cfg["snap_dt_tp"] * TP / dt)))
    buoy_stride = max(1, int(round(TP / 16.0 / dt)))
    trans_stride = max(1, int(round(cfg["trans_dt_tp"] * TP / dt)))
    models = cfg["models"]  # subset of ["M1", "O2", "M2", "M3", "M4", "M5"]
    row_step = cfg.get("row_step", 2 if Ny >= 64 else 1)
    k_filter_cut = cfg.get("k_filter_cut", None)
    rayleigh_amp = cfg.get("rayleigh_amp", True)
    do_free_filter = cfg.get("do_free_filter", False)

    # Use one reference HOS2D(M=1) for mode initialization and M=1 linear propagation
    k_pad_factor = cfg.get("k_pad_factor", None)
    hos_map = {m: HOS2D(Lx, Ly, Nx, Ny, M=int(m[1]), k_pad_factor=k_pad_factor, k_filter_cut=k_filter_cut, workers=1) for m in models if m.startswith("M")}
    hos_ref = next(iter(hos_map.values()))
    rng = np.random.default_rng(seed)
    ixs, iys, kx_m, ky_m, A0 = init_modes_list(hos_ref, S_mode, rng, rayleigh_amp=rayleigh_amp)
    eh0, ph0 = modes_to_eta_phi_h(hos_ref, ixs, iys, kx_m, ky_m, A0)
    # Exact deep-water linear dispersion omega = sqrt(g * |k|) with g = 1
    om_all = np.sqrt(np.hypot(kx_m, ky_m))

    # Precompute pruned 2nd-order mode subset mapped identically to A0
    has_o2 = "O2" in models
    o2_batch = cfg.get("o2_batch", True)
    o2_trans_full = cfg.get("o2_trans_full", False)
    if has_o2:
        keep_frac = cfg.get("o2_keep_frac", 0.98 if Ny > 1 else 1.0)
        mode_map, tab2, ix2, iy2, kx2, ky2, actual_o2_frac = _prepare_pruned_2nd_order(
            {"S": S_mode, "Nx": Nx, "Ny": Ny, "Lx": Lx, "Ly": Ly}, keep_frac=keep_frac
        )
        # Extract matching indices inside (iys, ixs)
        o2_src_idx = []
        for j in range(len(iys)):
            key = (int(iys[j]), int(ixs[j]))
            if key in mode_map:
                o2_src_idx.append((mode_map[key], j))
        o2_src_idx.sort(key=lambda p: p[0])
        src_j = np.array([p[1] for p in o2_src_idx], dtype=np.int64)
        om2 = om_all[src_j]
        # Precompute exact O2 snapshots in a single batched pair pass if o2_batch=True
        if o2_batch:
            o2_snap_steps = [st for st in range(1, n_steps + 1) if (st * dt + 1e-12 >= T_stat_start) and (st % snap_stride == 0)]
            o2_trans_steps = [0] + [st for st in range(1, n_steps + 1) if st % trans_stride == 0] if o2_trans_full else [0] + o2_snap_steps
            all_o2_steps = sorted(set(o2_snap_steps) | set(o2_trans_steps))
            o2_times = np.array([st * dt for st in all_o2_steps], dtype=np.float64)
            eta2_batch = eval_second_order_batch(A0[src_j], o2_times, tab2, kx2, ky2, Nx, Ny, g=1.0)
            o2_step_to_idx = {st: idx for idx, st in enumerate(all_o2_steps)}
    else:
        actual_o2_frac = 0.0

    # Virtual buoys: up to 64 spatially well-separated gauges (or 32 in 1D)
    if Ny == 1:
        bx = np.linspace(0, Nx - 1, min(32, Nx), dtype=np.int64)
        by = np.zeros_like(bx)
    else:
        nx_b = min(8, Nx)
        ny_b = min(8, Ny)
        gx = np.linspace(0, Nx, nx_b, endpoint=False, dtype=np.int64)
        gy = np.linspace(0, Ny, ny_b, endpoint=False, dtype=np.int64)
        BX, BY = np.meshgrid(gx, gy)
        bx, by = BX.ravel(), BY.ravel()
    n_buoys = len(bx)

    # Storage per model
    def _empty_acc():
        return {
            "sig": [],
            "lam3": [],
            "lam40": [],
            "max_slope": 0.0,
            "H_tot": 0,
            "H_exc": [0] * len(H_THRESHOLDS),
            "H_exc_up": [0] * len(H_THRESHOLDS),
            "C_exc": [0] * len(C_THRESHOLDS),
            "buoy_ts": [],
            "trans_t": [],
            "trans_l3": [],
            "trans_l40": [],
            "dH_rel": 0.0,
            "dPx_rel": 0.0,
            "blown_up": False,
        }

    acc = {m: _empty_acc() for m in models}
    states = {m: (eh0.copy(), ph0.copy()) for m in hos_map}
    # Measure initial energy/momentum (note: at Ta=0, H_M is conserved; if Ta>0, compare post-Ta energy!)
    E_init = {}
    P_init = {}
    E_post_Ta = {}
    P_post_Ta = {}
    for m, hos in hos_map.items():
        H0, Px0, _ = hos.energy_momentum(states[m][0], states[m][1])
        E_init[m] = H0
        P_init[m] = Px0

    # Optional 3D free-wave dispersion-shell capture on M3 over [T_stat_start, T_end]
    filt_snaps = []
    filt_dt = cfg.get("filt_dt_tp", 0.125) * TP
    filt_stride = max(1, int(round(filt_dt / dt)))
    do_ff = do_free_filter and ("M3" in models)

    # Reference linear state for exact O2 (evolves analytically: A_t = A0 * exp(-i om t))
    t = 0.0
    # Snapshot at t=0 for transient curve
    for m in models:
        if m == "O2":
            eta_l = hos_ref.to_physical(eh0)
            eta2 = eta2_batch[o2_step_to_idx[0]] if o2_batch else eval_second_order_fast(A0[src_j], tab2, kx2, ky2, Nx, Ny, g=1.0)
            _, l3, l4 = field_moments(eta_l + eta2)
        else:
            _, l3, l4 = field_moments(hos_map[m].to_physical(states[m][0]))
        acc[m]["trans_t"].append(0.0)
        acc[m]["trans_l3"].append(l3)
        acc[m]["trans_l40"].append(l4)

    for step in range(1, n_steps + 1):
        for m, hos in hos_map.items():
            if acc[m]["blown_up"]:
                continue
            eh, ph = hos.step_ifrk4(states[m][0], states[m][1], t, dt, Ta=Ta, n_relax=4)
            if not (np.all(np.isfinite(eh)) and np.all(np.isfinite(ph))):
                acc[m]["blown_up"] = True
                continue
            states[m] = (eh, ph)
        t = step * dt

        # Capture post-relaxation Hamiltonian reference at t >= max(3*Ta, 0) once
        if Ta > 0 and t >= 3.0 * Ta:
            for m, hos in hos_map.items():
                if m not in E_post_Ta and not acc[m]["blown_up"]:
                    Hm, Pxm, _ = hos.energy_momentum(states[m][0], states[m][1])
                    E_post_Ta[m] = Hm
                    P_post_Ta[m] = Pxm

        # Transient moment time series
        if step % trans_stride == 0:
            if has_o2 and ((not o2_batch) or (step in o2_step_to_idx)):
                if "M1" in hos_map and not acc["M1"]["blown_up"]:
                    eta_l = hos_map["M1"].to_physical(states["M1"][0])
                else:
                    A_t = A0 * np.exp(-1j * om_all * t)
                    eh_l, _ = modes_to_eta_phi_h(hos_ref, ixs, iys, kx_m, ky_m, A_t)
                    eta_l = hos_ref.to_physical(eh_l)
                eta2 = eta2_batch[o2_step_to_idx[step]] if o2_batch else eval_second_order_fast(A0[src_j] * np.exp(-1j * om2 * t), tab2, kx2, ky2, Nx, Ny, g=1.0)
                _, l3_2, l4_2 = field_moments(eta_l + eta2)
                acc["O2"]["trans_t"].append(t / TP)
                acc["O2"]["trans_l3"].append(l3_2)
                acc["O2"]["trans_l40"].append(l4_2)
            for m, hos in hos_map.items():
                if acc[m]["blown_up"]:
                    continue
                eta = hos.to_physical(states[m][0])
                _, l3, l4 = field_moments(eta)
                acc[m]["trans_t"].append(t / TP)
                acc[m]["trans_l3"].append(l3)
                acc[m]["trans_l40"].append(l4)

        # Statistical window outputs
        if t + 1e-12 >= T_stat_start:
            need_buoy = (step % buoy_stride == 0)
            need_snap = (step % snap_stride == 0)
            need_ff = do_ff and (step % filt_stride == 0) and (not acc["M3"]["blown_up"])

            eta_cache = {}
            for m, hos in hos_map.items():
                if acc[m]["blown_up"]:
                    continue
                if need_buoy or need_snap or (need_ff and m == "M3"):
                    eta_cache[m] = hos.to_physical(states[m][0])
                if need_buoy:
                    acc[m]["buoy_ts"].append(eta_cache[m][by, bx].copy())
                if need_snap:
                    eta = eta_cache[m]
                    sig, l3, l4 = field_moments(eta)
                    acc[m]["sig"].append(sig)
                    acc[m]["lam3"].append(l3)
                    acc[m]["lam40"].append(l4)
                    # Max surface slope |grad eta|
                    ex = hos.to_physical(1j * hos.KX * states[m][0])
                    if not hos.is_1d:
                        ey = hos.to_physical(1j * hos.KY * states[m][0])
                        ms = float(np.max(np.sqrt(ex * ex + ey * ey)))
                    else:
                        ms = float(np.max(np.abs(ex)))
                    if ms > acc[m]["max_slope"]:
                        acc[m]["max_slope"] = ms
                    Hs_snap = 4.0 * sig
                    H_d, C_d = extract_spatial_waves(eta, row_step=row_step, mode=0)
                    H_u, _ = extract_spatial_waves(eta, row_step=row_step, mode=1)
                    if len(H_d) > 0:
                        acc[m]["H_tot"] += len(H_d)
                        for idx_t, thr in enumerate(H_THRESHOLDS):
                            acc[m]["H_exc"][idx_t] += int(np.sum(H_d > thr * Hs_snap))
                        for idx_t, thr in enumerate(C_THRESHOLDS):
                            acc[m]["C_exc"][idx_t] += int(np.sum(C_d > thr * Hs_snap))
                    if len(H_u) > 0:
                        for idx_t, thr in enumerate(H_THRESHOLDS):
                            acc[m]["H_exc_up"][idx_t] += int(np.sum(H_u > thr * Hs_snap))
                if need_ff and m == "M3":
                    filt_snaps.append(eta_cache["M3"].copy())

            if has_o2 and need_snap:
                if "M1" in eta_cache:
                    eta_l = eta_cache["M1"]
                else:
                    A_t = A0 * np.exp(-1j * om_all * t)
                    eh_l, _ = modes_to_eta_phi_h(hos_ref, ixs, iys, kx_m, ky_m, A_t)
                    eta_l = hos_ref.to_physical(eh_l)
                eta2 = eta2_batch[o2_step_to_idx[step]] if o2_batch else eval_second_order_fast(A0[src_j] * np.exp(-1j * om2 * t), tab2, kx2, ky2, Nx, Ny, g=1.0)
                eta_o2 = eta_l + eta2
                sig, l3, l4 = field_moments(eta_o2)
                acc["O2"]["sig"].append(sig)
                acc["O2"]["lam3"].append(l3)
                acc["O2"]["lam40"].append(l4)
                Hs_snap = 4.0 * sig
                H_d, C_d = extract_spatial_waves(eta_o2, row_step=row_step, mode=0)
                H_u, _ = extract_spatial_waves(eta_o2, row_step=row_step, mode=1)
                if len(H_d) > 0:
                    acc["O2"]["H_tot"] += len(H_d)
                    for idx_t, thr in enumerate(H_THRESHOLDS):
                        acc["O2"]["H_exc"][idx_t] += int(np.sum(H_d > thr * Hs_snap))
                    for idx_t, thr in enumerate(C_THRESHOLDS):
                        acc["O2"]["C_exc"][idx_t] += int(np.sum(C_d > thr * Hs_snap))
                if len(H_u) > 0:
                    for idx_t, thr in enumerate(H_THRESHOLDS):
                        acc["O2"]["H_exc_up"][idx_t] += int(np.sum(H_u > thr * Hs_snap))

    # Final energy & momentum conservation check
    for m, hos in hos_map.items():
        if acc[m]["blown_up"]:
            continue
        Hf, Pxf, _ = hos.energy_momentum(states[m][0], states[m][1])
        H_ref = E_post_Ta.get(m, E_init[m])
        P_ref = P_post_Ta.get(m, P_init[m])
        acc[m]["dH_rel"] = abs(Hf - H_ref) / max(1e-15, abs(H_ref))
        acc[m]["dPx_rel"] = abs(Pxf - P_ref) / max(1e-15, abs(P_ref))

    # Extract temporal virtual-buoy waves
    out_models = {}
    for m in models:
        a = acc[m]
        bt = np.array(a["buoy_ts"])  # (nt, n_buoys)
        b_tot = 0
        b_h_exc = [0] * len(H_THRESHOLDS)
        b_c_exc = [0] * len(C_THRESHOLDS)
        if bt.size > 0 and (not a["blown_up"]):
            # Use realization mean sigma for Hs_buoy (exact stationary Hs!)
            Hs_b = 4.0 * float(np.mean(a["sig"])) if a["sig"] else 4.0 * float(np.std(bt))
            H_b, C_b = extract_buoy_waves(bt.T, mode=0)
            b_tot = int(len(H_b))
            for idx_t, thr in enumerate(H_THRESHOLDS):
                b_h_exc[idx_t] = int(np.sum(H_b > thr * Hs_b))
            for idx_t, thr in enumerate(C_THRESHOLDS):
                b_c_exc[idx_t] = int(np.sum(C_b > thr * Hs_b))
        out_models[m] = {
            "blown_up": a["blown_up"],
            "sig": float(np.mean(a["sig"])) if a["sig"] else 0.0,
            "lam3": float(np.mean(a["lam3"])) if a["lam3"] else 0.0,
            "lam40": float(np.mean(a["lam40"])) if a["lam40"] else 0.0,
            "max_slope": float(a["max_slope"]),
            "dH_rel": float(a["dH_rel"]),
            "dPx_rel": float(a["dPx_rel"]),
            "H_tot": int(a["H_tot"]),
            "H_exc": a["H_exc"],
            "H_exc_up": a["H_exc_up"],
            "C_exc": a["C_exc"],
            "B_tot": b_tot,
            "B_H_exc": b_h_exc,
            "B_C_exc": b_c_exc,
            "trans_t": a["trans_t"],
            "trans_l3": a["trans_l3"],
            "trans_l40": a["trans_l40"],
        }

    # Optional 3D dispersion-shell free-wave filter stats on M3
    free_filt = None
    if do_ff and len(filt_snaps) >= 16:
        arr = np.stack(filt_snaps, axis=0)  # (nt, Ny, Nx)
        kx_f = np.fft.fftfreq(Nx, d=Lx / Nx) * 2.0 * np.pi
        ky_f = np.fft.fftfreq(Ny, d=Ly / Ny) * 2.0 * np.pi if Ny > 1 else np.array([0.0])
        KXf, KYf = np.meshgrid(kx_f, ky_f)
        Kf = np.sqrt(KXf ** 2 + KYf ** 2)
        arr_free = free_wave_dispersion_filter_3d(arr, filt_stride * dt, Kf, domega_rel=0.25, domega_abs=0.18, g=1.0)
        # Drop 15% edges in time to avoid Tukey taper artifacts
        i0 = max(1, int(0.15 * len(arr_free)))
        i1 = len(arr_free) - i0
        sub_tot = arr[i0:i1]
        sub_free = arr_free[i0:i1]
        s_f, l3_f, l4_f = field_moments(sub_free)
        s_t, l3_t, l4_t = field_moments(sub_tot)
        # Also spatial waves on filtered interior frames (every 4th frame)
        fh_tot, fh_exc = 0, [0] * len(H_THRESHOLDS)
        fc_exc = [0] * len(C_THRESHOLDS)
        Hs_f = 4.0 * s_f
        for fr in sub_free[::4]:
            hd, cd = extract_spatial_waves(fr, row_step=row_step, mode=0)
            fh_tot += len(hd)
            for idx_t, thr in enumerate(H_THRESHOLDS):
                fh_exc[idx_t] += int(np.sum(hd > thr * Hs_f))
            for idx_t, thr in enumerate(C_THRESHOLDS):
                fc_exc[idx_t] += int(np.sum(cd > thr * Hs_f))
        free_filt = {
            "sig_tot": s_t, "lam3_tot": l3_t, "lam40_tot": l4_t,
            "sig_free": s_f, "lam3_free": l3_f, "lam40_free": l4_f,
            "H_tot": fh_tot, "H_exc": fh_exc, "C_exc": fc_exc,
        }

    return {"real_idx": real_idx, "o2_energy_frac": actual_o2_frac, "models": out_models, "free_filt": free_filt}


def summarize_case(cfg: dict, sp_meta: dict, results: list[dict], wall_s: float) -> dict:
    models = cfg["models"]
    summary = {
        "name": cfg["name"],
        "config": cfg,
        "spectrum_meta": sp_meta,
        "n_real_total": len(results),
        "o2_energy_frac": results[0]["o2_energy_frac"] if results else 0.0,
        "wall_seconds": round(wall_s, 2),
        "models": {},
        "diffs": {},
    }
    # Keep only realizations where ALL models stayed finite
    ok_res = [r for r in results if all(not r["models"][m]["blown_up"] for m in models)]
    summary["n_real_stable"] = len(ok_res)
    summary["n_real_blown_up"] = len(results) - len(ok_res)
    if not ok_res:
        return summary

    # Per-model stats
    per_m_arrays = {}
    for m in models:
        sigs = np.array([r["models"][m]["sig"] for r in ok_res])
        l3s = np.array([r["models"][m]["lam3"] for r in ok_res])
        l4s = np.array([r["models"][m]["lam40"] for r in ok_res])
        dH = np.array([r["models"][m]["dH_rel"] for r in ok_res])
        dP = np.array([r["models"][m]["dPx_rel"] for r in ok_res])
        msl = np.array([r["models"][m]["max_slope"] for r in ok_res])
        H_tot = np.array([r["models"][m]["H_tot"] for r in ok_res])
        H_exc = np.array([r["models"][m]["H_exc"] for r in ok_res])  # (n_real, n_thr)
        H_exc_up = np.array([r["models"][m]["H_exc_up"] for r in ok_res])
        C_exc = np.array([r["models"][m]["C_exc"] for r in ok_res])
        B_tot = np.array([r["models"][m]["B_tot"] for r in ok_res])
        B_H = np.array([r["models"][m]["B_H_exc"] for r in ok_res])
        B_C = np.array([r["models"][m]["B_C_exc"] for r in ok_res])

        trans_t = ok_res[0]["models"][m]["trans_t"]
        trans_l3 = np.mean([r["models"][m]["trans_l3"] for r in ok_res], axis=0).tolist()
        trans_l40_mat = np.array([r["models"][m]["trans_l40"] for r in ok_res])
        trans_l40 = np.mean(trans_l40_mat, axis=0).tolist()
        trans_l40_se = (np.std(trans_l40_mat, axis=0) / math.sqrt(len(ok_res))).tolist()

        spatial_H = {}
        spatial_H_up = {}
        for j, thr in enumerate(H_THRESHOLDS):
            p, lo, hi = cluster_bootstrap_rate(H_exc[:, j], H_tot, seed=100 + j)
            wlo, whi = wilson_ci(int(np.sum(H_exc[:, j])), int(np.sum(H_tot)))
            spatial_H[f"{thr:.2f}"] = {
                "count": int(np.sum(H_exc[:, j])),
                "total": int(np.sum(H_tot)),
                "P": p, "ci95_boot": [lo, hi], "ci95_wilson": [wlo, whi],
            }
            pu, lou, hiu = cluster_bootstrap_rate(H_exc_up[:, j], H_tot, seed=200 + j)
            spatial_H_up[f"{thr:.2f}"] = {"count": int(np.sum(H_exc_up[:, j])), "total": int(np.sum(H_tot)), "P": pu, "ci95_boot": [lou, hiu]}

        spatial_C = {}
        for j, thr in enumerate(C_THRESHOLDS):
            p, lo, hi = cluster_bootstrap_rate(C_exc[:, j], H_tot, seed=300 + j)
            spatial_C[f"{thr:.2f}"] = {
                "count": int(np.sum(C_exc[:, j])),
                "total": int(np.sum(H_tot)),
                "P": p, "ci95_boot": [lo, hi],
            }

        buoy_H = {}
        buoy_C = {}
        if np.sum(B_tot) > 0:
            for j, thr in enumerate(H_THRESHOLDS):
                p, lo, hi = cluster_bootstrap_rate(B_H[:, j], B_tot, seed=400 + j)
                buoy_H[f"{thr:.2f}"] = {"count": int(np.sum(B_H[:, j])), "total": int(np.sum(B_tot)), "P": p, "ci95_boot": [lo, hi]}
            for j, thr in enumerate(C_THRESHOLDS):
                p, lo, hi = cluster_bootstrap_rate(B_C[:, j], B_tot, seed=500 + j)
                buoy_C[f"{thr:.2f}"] = {"count": int(np.sum(B_C[:, j])), "total": int(np.sum(B_tot)), "P": p, "ci95_boot": [lo, hi]}

        per_m_arrays[m] = (l3s, l4s, H_tot, H_exc, C_exc, B_tot, B_H, B_C)
        summary["models"][m] = {
            "sig_mean": float(np.mean(sigs)),
            "lam3": list(cluster_bootstrap_mean(l3s, seed=11)),
            "lam40": list(cluster_bootstrap_mean(l4s, seed=12)),
            "max_slope_med": float(np.median(msl)),
            "max_slope_max": float(np.max(msl)),
            "dH_rel_med": float(np.median(dH)),
            "dH_rel_max": float(np.max(dH)),
            "dPx_rel_max": float(np.max(dP)),
            "spatial_H_exc": spatial_H,
            "spatial_H_up_exc": spatial_H_up,
            "spatial_C_exc": spatial_C,
            "buoy_H_exc": buoy_H,
            "buoy_C_exc": buoy_C,
            "trans_t_tp": trans_t,
            "trans_l3": trans_l3,
            "trans_l40": trans_l40,
            "trans_l40_se": trans_l40_se,
        }

    # Paired CRN differences (key scientific isolation of dynamical focusing!)
    for a_m, b_m in [("M3", "M1"), ("M3", "O2"), ("O2", "M1"), ("M3", "M2"), ("M4", "M3"), ("M2", "O2")]:
        if a_m in per_m_arrays and b_m in per_m_arrays:
            l3a, l4a, Hta, Hea, Cea, Bta, BHa, BCa = per_m_arrays[a_m]
            l3b, l4b, Htb, Heb, Ceb, Btb, BHb, BCb = per_m_arrays[b_m]
            dk = list(cluster_bootstrap_mean(l4a - l4b, seed=601))
            dl3 = list(cluster_bootstrap_mean(l3a - l3b, seed=602))
            idx_2 = H_THRESHOLDS.index(2.0)
            idx_125 = C_THRESHOLDS.index(1.25)
            dP2 = list(cluster_bootstrap_diff(Hea[:, idx_2], Hta, Heb[:, idx_2], Htb, seed=603))
            pa_hat = float(np.sum(Hea[:, idx_2]) / np.sum(Hta))
            pb_hat = float(np.sum(Heb[:, idx_2]) / np.sum(Htb))
            ratio_P2 = (pa_hat / pb_hat) if pb_hat > 0 else None
            dC125 = list(cluster_bootstrap_diff(Cea[:, idx_125], Hta, Ceb[:, idx_125], Htb, seed=604))
            ca_hat = float(np.sum(Cea[:, idx_125]) / np.sum(Hta))
            cb_hat = float(np.sum(Ceb[:, idx_125]) / np.sum(Htb))
            ratio_C125 = (ca_hat / cb_hat) if cb_hat > 0 else None
            # Also store paired ratios and bootstrap CIs across all height thresholds (1.4..2.2)
            ratios_H = {}
            diffs_H = {}
            for j_t, thr in enumerate(H_THRESHOLDS):
                pa_j = float(np.sum(Hea[:, j_t]) / np.sum(Hta))
                pb_j = float(np.sum(Heb[:, j_t]) / np.sum(Htb))
                ratios_H[f"{thr:.2f}"] = (pa_j / pb_j) if pb_j > 0 else None
                diffs_H[f"{thr:.2f}"] = list(cluster_bootstrap_diff(Hea[:, j_t], Hta, Heb[:, j_t], Htb, seed=620 + j_t))
            entry = {
                "d_lam3": dl3,
                "d_lam40": dk,
                "d_spatial_P_Hgt2": dP2,
                "ratio_spatial_P_Hgt2": ratio_P2,
                "ratios_spatial_H": ratios_H,
                "diffs_spatial_H": diffs_H,
                "d_spatial_P_Cgt1p25": dC125,
                "ratio_spatial_P_Cgt1p25": ratio_C125,
            }
            if np.sum(Bta) > 0 and np.sum(Btb) > 0:
                entry["d_buoy_P_Hgt2"] = list(cluster_bootstrap_diff(BHa[:, idx_2], Bta, BHb[:, idx_2], Btb, seed=605))
                entry["d_buoy_P_Cgt1p25"] = list(cluster_bootstrap_diff(BCa[:, idx_125], Bta, BCb[:, idx_125], Btb, seed=606))
            summary["diffs"][f"{a_m}_minus_{b_m}"] = entry

    # Free-wave filter summary
    ff_list = [r["free_filt"] for r in ok_res if r["free_filt"] is not None]
    if ff_list:
        l3t = np.array([x["lam3_tot"] for x in ff_list])
        l4t = np.array([x["lam40_tot"] for x in ff_list])
        l3f = np.array([x["lam3_free"] for x in ff_list])
        l4f = np.array([x["lam40_free"] for x in ff_list])
        ft = np.array([x["H_tot"] for x in ff_list])
        fe = np.array([x["H_exc"] for x in ff_list])
        fc = np.array([x["C_exc"] for x in ff_list])
        summary["free_wave_filter_M3"] = {
            "lam3_tot": list(cluster_bootstrap_mean(l3t, seed=701)),
            "lam40_tot": list(cluster_bootstrap_mean(l4t, seed=702)),
            "lam3_free": list(cluster_bootstrap_mean(l3f, seed=703)),
            "lam40_free": list(cluster_bootstrap_mean(l4f, seed=704)),
            "lam40_bound_est": list(cluster_bootstrap_mean(l4t - l4f, seed=705)),
            "P_free_Hgt2": list(cluster_bootstrap_rate(fe[:, H_THRESHOLDS.index(2.0)], ft, seed=706)),
            "P_free_Cgt1p25": list(cluster_bootstrap_rate(fc[:, C_THRESHOLDS.index(1.25)], ft, seed=707)),
        }

    # Analytical references
    r_b = sp_meta["r_boccotti"]
    mu_m = sp_meta["mu_km_sigma"]
    summary["theory"] = {
        "rayleigh_Hgt2": float(rayleigh_exceedance(2.0)),
        "boccotti_Hgt2": float(boccotti_height_exceedance(2.0, r_b)),
        "tayfun_Cgt1p25": float(tayfun_crest_exceedance(1.25, mu_m)),
        "gauss_Cgt1p25": float(tayfun_crest_exceedance(1.25, 0.0)),
    }
    return summary


def run_case(cfg: dict, workers: int) -> dict:
    t0 = time.perf_counter()
    if cfg["kind"] == "obs":
        sp = build_nd_wavenumber_spectrum(
            "obs", cfg["Lx_lp"], cfg["Ly_lp"], cfg["Nx"], cfg["Ny"],
            k_init_cut=cfg["k_init_cut"], obs_json=OBS_JSON, obs_name=cfg["obs_name"],
            use_avg2p5h=cfg.get("use_avg2p5h", False),
            collapse_1d=cfg.get("collapse_1d", False),
            spread_scale=cfg.get("spread_scale", 1.0),
            target_eps_override=cfg.get("target_eps_override", None),
        )
    else:
        sp = build_nd_wavenumber_spectrum(
            "jonswap", cfg["Lx_lp"], cfg["Ly_lp"], cfg["Nx"], cfg["Ny"],
            k_init_cut=cfg["k_init_cut"], gamma=cfg.get("gamma", 3.3),
            eps_target=cfg.get("eps_target", 0.12),
            cos_power=cfg.get("cos_power", 24.0),
            collapse_1d=cfg.get("collapse_1d", False),
        )

    base_seed = cfg.get("base_seed", 20260000)
    tasks = [
        (cfg, i, base_seed + i, sp["S"], sp["Lx"], sp["Ly"])
        for i in range(cfg["n_real"])
    ]
    if workers <= 1:
        results = [_eval_one_realization(tk) for tk in tasks]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_eval_one_realization, tasks))

    wall_s = time.perf_counter() - t0
    out = summarize_case(cfg, sp["meta"], results, wall_s)
    print_case_line(out)
    return out


def print_case_line(s: dict):
    m = s["spectrum_meta"]
    print(f"\n=== {s['name']} | n={s['n_real_stable']}/{s['n_real_total']} ({s['wall_seconds']}s) | "
          f"eps={m['eps_kpHs2']:.3f} Qp={m['Qp']:.2f} nu={m['nu_LH']:.3f} sth={math.degrees(m['sigma_theta_p_rad']):.1f}d "
          f"R={m['R_fedele']:.2f} BFI1d={m['BFI_janssen_1d']:.2f} BFI2d={m['BFI_2d_MOJ']:.3f} ===")
    for mod in s["config"]["models"]:
        if mod not in s["models"]:
            continue
        md = s["models"][mod]
        ph2 = md["spatial_H_exc"]["2.00"]
        pc125 = md["spatial_C_exc"]["1.25"]
        print(f"  {mod:3s}: l3={md['lam3'][0]:+.4f} l40={md['lam40'][0]:+.4f}[{md['lam40'][1]:+.4f},{md['lam40'][2]:+.4f}] "
              f"P(H>2Hs)={ph2['P']:.3e}({ph2['count']}/{ph2['total']}) P(C>1.25Hs)={pc125['P']:.3e} "
              f"dH={md['dH_rel_max']:.1e} slp={md['max_slope_max']:.2f}")
    for dk, dv in s["diffs"].items():
        if dk in ("M3_minus_O2", "M3_minus_M1", "O2_minus_M1", "M4_minus_M3"):
            r2_s = f"{dv['ratio_spatial_P_Hgt2']:.3f}" if dv['ratio_spatial_P_Hgt2'] is not None else "n/a"
            rc_s = f"{dv['ratio_spatial_P_Cgt1p25']:.3f}" if dv['ratio_spatial_P_Cgt1p25'] is not None else "n/a"
            print(f"  DIFF {dk:11s}: dl40={dv['d_lam40'][0]:+.4f}[{dv['d_lam40'][1]:+.4f},{dv['d_lam40'][2]:+.4f}] "
                  f"dP(H>2)={dv['d_spatial_P_Hgt2'][0]:+.2e}[{dv['d_spatial_P_Hgt2'][1]:+.2e},{dv['d_spatial_P_Hgt2'][2]:+.2e}] "
                  f"ratio={r2_s} | ratio_C125={rc_s}")
    if "free_wave_filter_M3" in s:
        ff = s["free_wave_filter_M3"]
        print(f"  FREE_FILT(M3): l40_tot={ff['lam40_tot'][0]:+.4f} l40_free={ff['lam40_free'][0]:+.4f} "
              f"l40_bound={ff['lam40_bound_est'][0]:+.4f} P_free(H>2)={ff['P_free_Hgt2'][0]:.3e}")


def build_suite(suite_name: str, n_real_override: int | None = None) -> list[dict]:
    def nr(n):
        return n if n_real_override is None else n_real_override

    base_2d = dict(
        Lx_lp=24, Ly_lp=24, Nx=128, Ny=64, k_init_cut=2.5,
        dt_div=20, Ta_tp=4.0, T_end_tp=45.0, T_stat_start_tp=15.0,
        snap_dt_tp=2.5, trans_dt_tp=1.0, row_step=1,
        models=["M1", "O2", "M3"], o2_keep_frac=0.98,
    )
    base_1d = dict(
        Lx_lp=48, Ly_lp=1, Nx=512, Ny=1, k_init_cut=3.5,
        dt_div=32, Ta_tp=4.0, T_end_tp=45.0, T_stat_start_tp=15.0,
        snap_dt_tp=1.5, trans_dt_tp=1.0, row_step=1,
        models=["M1", "O2", "M2", "M3"], o2_keep_frac=1.0,
    )

    if suite_name == "smoke":
        return [
            {**base_2d, "name": "Smoke_ObsS1_2D", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "O2", "M2", "M3"], "n_real": nr(4), "do_free_filter": True, "T_end_tp": 30.0, "T_stat_start_tp": 12.0, "base_seed": 1000},
            {**base_1d, "name": "Smoke_JON33_1D", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "collapse_1d": True, "n_real": nr(8), "do_free_filter": True, "base_seed": 2000},
        ]

    if suite_name == "obs":
        return [
            {**base_2d, "name": "Obs-S1_2D", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "O2", "M2", "M3"], "n_real": nr(72), "do_free_filter": True, "base_seed": 101000},
            {**base_2d, "name": "Obs-S2_2D", "kind": "obs", "obs_name": "Obs-S2", "n_real": nr(72), "do_free_filter": True, "base_seed": 102000},
            {**base_2d, "name": "Obs-S3_2D", "kind": "obs", "obs_name": "Obs-S3", "n_real": nr(60), "base_seed": 103000},
            {**base_2d, "name": "Obs-S4_2D", "kind": "obs", "obs_name": "Obs-S4", "n_real": nr(60), "base_seed": 104000},
            {**base_2d, "name": "Obs-S5_2D_crossing", "kind": "obs", "obs_name": "Obs-S5", "n_real": nr(60), "k_filter_cut": 3.0, "base_seed": 105000},
            {**base_2d, "name": "Obs-S6_2D", "kind": "obs", "obs_name": "Obs-S6", "n_real": nr(60), "base_seed": 106000},
            {**base_2d, "name": "Obs-S1_2p5h_avg", "kind": "obs", "obs_name": "Obs-S1", "use_avg2p5h": True, "n_real": nr(48), "base_seed": 107000},
            # Spread counterfactuals on exact measured Obs-S1 E(f)
            {**base_2d, "name": "Obs-S1_spread0p5", "kind": "obs", "obs_name": "Obs-S1", "spread_scale": 0.5, "n_real": nr(48), "base_seed": 108000},
            {**base_2d, "name": "Obs-S1_spread0p25", "kind": "obs", "obs_name": "Obs-S1", "spread_scale": 0.25, "Ly_lp": 36, "Ny": 64, "n_real": nr(48), "base_seed": 109000},
            {**base_1d, "name": "Obs-S1_collapsed_1D", "kind": "obs", "obs_name": "Obs-S1", "collapse_1d": True, "n_real": nr(120), "do_free_filter": True, "k_filter_cut": 4.8, "base_seed": 110000},
        ]

    if suite_name == "jonswap":
        return [
            {**base_1d, "name": "JON3p3_1D", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "collapse_1d": True, "n_real": nr(120), "do_free_filter": True, "base_seed": 201000},
            {**base_2d, "name": "JON3p3_cos400", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 400.0, "Ly_lp": 48, "Ny": 64, "n_real": nr(48), "do_free_filter": True, "base_seed": 202000},
            {**base_2d, "name": "JON3p3_cos90", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 90.0, "Ly_lp": 36, "Ny": 64, "n_real": nr(48), "do_free_filter": True, "base_seed": 203000},
            {**base_2d, "name": "JON3p3_cos24", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 24.0, "n_real": nr(48), "base_seed": 204000},
            {**base_2d, "name": "JON3p3_cos4", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 4.0, "n_real": nr(48), "do_free_filter": True, "base_seed": 205000},
            # Also sharper gamma=6.0 (high BFI=1.15 in 1D vs moderate 2D)
            {**base_1d, "name": "JON6p0_1D", "kind": "jonswap", "gamma": 6.0, "eps_target": 0.12, "collapse_1d": True, "n_real": nr(100), "base_seed": 206000},
            {**base_2d, "name": "JON6p0_cos24", "kind": "jonswap", "gamma": 6.0, "eps_target": 0.12, "cos_power": 24.0, "n_real": nr(48), "base_seed": 207000},
            # Fedele (2015) transient sign-flip test with Ta=0 (exact initially Gaussian field!)
            {**base_2d, "name": "JON3p3_cos90_Ta0", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 90.0, "Ly_lp": 36, "Ny": 64, "Ta_tp": 0.0, "T_end_tp": 30.0, "T_stat_start_tp": 5.0, "trans_dt_tp": 0.5, "models": ["M1", "O2", "M3"], "n_real": nr(48), "base_seed": 208000},
            {**base_2d, "name": "JON3p3_cos4_Ta0", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 4.0, "Ta_tp": 0.0, "T_end_tp": 30.0, "T_stat_start_tp": 5.0, "trans_dt_tp": 0.5, "models": ["M1", "O2", "M3"], "n_real": nr(48), "base_seed": 209000},
        ]

    if suite_name == "conv":
        c = dict(base_2d, kind="obs", obs_name="Obs-S1", models=["M1", "O2", "M3"], o2_keep_frac=0.98)
        return [
            {**base_2d, "name": "Conv_Order_M1234_ObsS1", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "O2", "M2", "M3", "M4"], "n_real": nr(30), "base_seed": 301000},
            {**base_2d, "name": "Conv_Order_M1345_ObsS1", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "M3", "M4", "M5"], "n_real": nr(12), "T_end_tp": 35.0, "T_stat_start_tp": 15.0, "base_seed": 301500},
            {**base_2d, "name": "Conv_Order_M1234_ObsS2", "kind": "obs", "obs_name": "Obs-S2", "models": ["M1", "O2", "M3", "M4"], "n_real": nr(30), "base_seed": 302000},
            {**c, "name": "Conv_Grid_160x80_kc3p0", "Nx": 160, "Ny": 80, "k_init_cut": 3.0, "models": ["M1", "M3"], "n_real": nr(30), "base_seed": 303000},
            {**c, "name": "Conv_Grid_192x96_kc3p5", "Nx": 192, "Ny": 96, "k_init_cut": 3.5, "models": ["M1", "M3"], "n_real": nr(18), "base_seed": 304000},
            {**c, "name": "Conv_Domain_16x16", "Lx_lp": 16, "Ly_lp": 16, "Nx": 96, "Ny": 48, "models": ["M1", "M3"], "n_real": nr(30), "base_seed": 305000},
            {**c, "name": "Conv_Domain_32x32", "Lx_lp": 32, "Ly_lp": 32, "Nx": 160, "Ny": 80, "models": ["M1", "M3"], "n_real": nr(24), "base_seed": 306000},
            {**c, "name": "Conv_dt_Tp12", "dt_div": 12, "models": ["M1", "M3"], "n_real": nr(30), "base_seed": 307000},
            {**c, "name": "Conv_dt_Tp40", "dt_div": 40, "models": ["M1", "M3"], "n_real": nr(18), "base_seed": 308000},
            {**c, "name": "Conv_Ta_0", "Ta_tp": 0.0, "models": ["M1", "M3"], "n_real": nr(30), "trans_dt_tp": 0.5, "base_seed": 309000},
            {**c, "name": "Conv_Ta_2", "Ta_tp": 2.0, "models": ["M1", "M3"], "n_real": nr(30), "base_seed": 310000},
            {**c, "name": "Conv_Ta_8", "Ta_tp": 8.0, "models": ["M1", "M3"], "n_real": nr(30), "T_end_tp": 50.0, "T_stat_start_tp": 24.0, "base_seed": 311000},
            {**c, "name": "Conv_Tend_80Tp", "T_end_tp": 80.0, "T_stat_start_tp": 15.0, "models": ["M1", "M3"], "n_real": nr(24), "base_seed": 312000},
            {**c, "name": "Conv_DetAmp_ObsS1", "rayleigh_amp": False, "n_real": nr(30), "base_seed": 313000},
            {**c, "name": "Conv_O2_keep0p995", "models": ["M1", "O2"], "o2_keep_frac": 0.995, "n_real": nr(12), "base_seed": 314000},
        ]

    raise ValueError(f"Unknown suite: {suite_name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", required=True, choices=["smoke", "obs", "jonswap", "conv"])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--n-real", type=int, default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    out_path = pathlib.Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cases = build_suite(args.suite, n_real_override=args.n_real)
    all_out = {"suite": args.suite, "workers": args.workers, "cases": []}
    for cfg in cases:
        res = run_case(cfg, args.workers)
        all_out["cases"].append(res)
        # Incremental checkpoint after every case!
        out_path.write_text(json.dumps(all_out, indent=1))
    print(f"\nSaved {len(all_out['cases'])} cases to {out_path}")


if __name__ == "__main__":
    main()
