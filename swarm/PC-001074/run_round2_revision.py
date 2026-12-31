"""Round-2 revision experiments for PC-001074:
1. Exact matched-initial-condition (matched-IC) cross-grid convergence on Obs-S1
   across 192x96, 256x128, and 320x160 (kc=3.0) plus paired cutoff check kc=3.5 on 256x128.
2. Long-horizon evolution (0 -> 100 Tp) on 192x96 and 256x128 (kc=3.0) with window-resolved
   statistics ([15,45], [45,75], [70,100] Tp) and spectral evolution diagnostics.
3. 3D spatio-temporal dispersion-shell filtering (Maestrini et al. 2026 principle) applied
   identically to M1, O2 (control verification), and M3 to separate off-shell bound-harmonic
   kurtosis/crests (2nd + 3rd order) from on-shell kurtosis/crests.

All runs enforce single-thread BLAS/FFT/Numba per worker and save incrementally per case.
"""
from __future__ import annotations
import argparse
import json
import math
import os
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

DIR = pathlib.Path(__file__).parent
sys.path.insert(0, str(DIR))

from spectra import build_nd_wavenumber_spectrum
from hos2d import HOS2D, modes_to_eta_phi_h
from second_order import precompute_second_order_table, eval_second_order_batch
from wave_stats import (
    extract_spatial_waves,
    extract_buoy_waves,
    field_moments,
    cluster_bootstrap_rate,
    cluster_bootstrap_diff,
    cluster_bootstrap_mean,
    free_wave_dispersion_filter_3d,
)
from run_experiments import OBS_JSON, H_THRESHOLDS, C_THRESHOLDS, TP


def build_canonical_obs_s1_ic(
    real_idx: int,
    base_seed: int,
    Lx_lp: float = 24.0,
    Ly_lp: float = 24.0,
    k_init_cut: float = 3.0,
    ky_cap_grid: tuple[int, int] = (256, 128),
    obs_name: str = "Obs-S1",
):
    """Generate a grid-independent canonical initial mode set (ix_signed, iy_signed, kx, ky, A0).

    For k_init_cut == 3.0 and ky_cap_grid == (256, 128): draws modes on the exact 256x128 lattice
    (|k| <= 3.0, |ky| < 2.667, retaining 99.96% of Obs-S1 kc=3.0 energy). The exact same signed
    mode indices and complex amplitudes can then be zero-padded onto 320x160 (bit-for-bit identical IC)
    or restricted to |ky| < 2.0 on 192x96 (99.50% energy, identical phases/amplitudes on all shared modes).

    For k_init_cut > 3.0 (e.g. 3.5): draws the |k| <= 3.0 modes identically using the same RNG stream,
    then draws the extra shell 3.0 < |k| <= k_init_cut from an independent deterministic stream so
    all modes in |k| <= 3.0 match the kc=3.0 run identically!
    """
    Nx_ref, Ny_ref = ky_cap_grid
    sp_base = build_nd_wavenumber_spectrum(
        "obs", Lx_lp, Ly_lp, Nx_ref, Ny_ref, k_init_cut=3.0,
        obs_json=OBS_JSON, obs_name=obs_name,
    )
    S3 = sp_base["S"]
    kx_full = np.fft.fftfreq(Nx_ref, d=sp_base["Lx"] / Nx_ref) * 2.0 * np.pi
    ky_full = np.fft.fftfreq(Ny_ref, d=sp_base["Ly"] / Ny_ref) * 2.0 * np.pi
    iys, ixs = np.nonzero(S3 > 0.0)
    keep = (ixs != Nx_ref // 2) & (iys != Ny_ref // 2) & ~((ixs == 0) & (iys == 0))
    iys, ixs = iys[keep], ixs[keep]
    S_nz = S3[iys, ixs]
    rng_core = np.random.default_rng(base_seed + real_idx)
    amp = np.sqrt(2.0 * S_nz * rng_core.exponential(1.0, size=len(S_nz)))
    ph = rng_core.uniform(0.0, 2.0 * np.pi, size=len(S_nz))
    A_core = amp * np.exp(1j * ph)
    ix_s = np.where(ixs <= Nx_ref // 2, ixs, ixs - Nx_ref).astype(np.int64)
    iy_s = np.where(iys <= Ny_ref // 2, iys, iys - Ny_ref).astype(np.int64)
    kx_m = kx_full[ixs]
    ky_m = ky_full[iys]
    S_m = S_nz.copy()
    meta = sp_base["meta"]

    if k_init_cut > 3.0 + 1e-9:
        sp_hi = build_nd_wavenumber_spectrum(
            "obs", Lx_lp, Ly_lp, Nx_ref, Ny_ref, k_init_cut=k_init_cut,
            obs_json=OBS_JSON, obs_name=obs_name,
        )
        Shi = sp_hi["S"]
        K_hi = sp_hi["K"]
        # Keep core modes with exact physical S_hi scaling (ratio is ~1.000) and draw shell 3.0 < k <= k_init_cut
        # Note: in spectra.py, S is scaled to m0_in_band, so core S values match to ~1e-3; rescale core A slightly
        # by sqrt(S_hi / S3) so total variance matches sp_hi["S"] exactly while keeping exact same random draws!
        ratio_core = np.sqrt(Shi[iys, ixs] / np.maximum(S3[iys, ixs], 1e-30))
        A_core = A_core * ratio_core
        S_m = Shi[iys, ixs].copy()
        shell_mask = (Shi > 0.0) & (K_hi > 3.0 + 1e-12)
        iy_sh, ix_sh = np.nonzero(shell_mask)
        keep_sh = (ix_sh != Nx_ref // 2) & (iy_sh != Ny_ref // 2)
        iy_sh, ix_sh = iy_sh[keep_sh], ix_sh[keep_sh]
        S_sh = Shi[iy_sh, ix_sh]
        rng_sh = np.random.default_rng(base_seed + 90000 + real_idx)
        amp_sh = np.sqrt(2.0 * S_sh * rng_sh.exponential(1.0, size=len(S_sh)))
        ph_sh = rng_sh.uniform(0.0, 2.0 * np.pi, size=len(S_sh))
        A_sh = amp_sh * np.exp(1j * ph_sh)
        ix_sh_s = np.where(ix_sh <= Nx_ref // 2, ix_sh, ix_sh - Nx_ref).astype(np.int64)
        iy_sh_s = np.where(iy_sh <= Ny_ref // 2, iy_sh, iy_sh - Ny_ref).astype(np.int64)
        ix_s = np.concatenate([ix_s, ix_sh_s])
        iy_s = np.concatenate([iy_s, iy_sh_s])
        kx_m = np.concatenate([kx_m, kx_full[ix_sh]])
        ky_m = np.concatenate([ky_m, ky_full[iy_sh]])
        A_core = np.concatenate([A_core, A_sh])
        S_m = np.concatenate([S_m, S_sh])
        meta = sp_hi["meta"]

    return {
        "ix_signed": ix_s,
        "iy_signed": iy_s,
        "kx": kx_m,
        "ky": ky_m,
        "A0": A_core,
        "S_m": S_m,
        "Lx": sp_base["Lx"],
        "Ly": sp_base["Ly"],
        "meta": meta,
    }


def _select_o2_subset(S_m: np.ndarray, keep_frac: float = 0.98) -> np.ndarray:
    order = np.argsort(S_m)[::-1]
    if keep_frac >= 0.999999 or len(order) <= 400:
        return order
    cs = np.cumsum(S_m[order]) / np.sum(S_m)
    n_keep = int(np.searchsorted(cs, keep_frac)) + 1
    return order[:n_keep]


def _extract_window_stats(snaps: list[np.ndarray], row_step: int = 1):
    sigs, l3s, l4s = [], [], []
    H_tot = 0
    H_exc = [0] * len(H_THRESHOLDS)
    C_exc = [0] * len(C_THRESHOLDS)
    for eta in snaps:
        sig, l3, l4 = field_moments(eta)
        sigs.append(sig); l3s.append(l3); l4s.append(l4)
        Hs = 4.0 * sig
        hd, cd = extract_spatial_waves(eta, row_step=row_step, mode=0)
        if len(hd) > 0:
            H_tot += len(hd)
            for j, thr in enumerate(H_THRESHOLDS):
                H_exc[j] += int(np.sum(hd > thr * Hs))
            for j, thr in enumerate(C_THRESHOLDS):
                C_exc[j] += int(np.sum(cd > thr * Hs))
    return {
        "sig": float(np.mean(sigs)) if sigs else 0.0,
        "lam3": float(np.mean(l3s)) if l3s else 0.0,
        "lam40": float(np.mean(l4s)) if l4s else 0.0,
        "H_tot": int(H_tot),
        "H_exc": H_exc,
        "C_exc": C_exc,
    }


def _eval_dispersion_window(
    arr1: np.ndarray,
    arr3: np.ndarray,
    dt_f: float,
    Kf: np.ndarray,
    row_step: int = 1,
    arr2: np.ndarray | None = None,
    domega_rel: float = 0.25,
    domega_abs: float = 0.18,
) -> dict:
    """Apply identical 3D spatio-temporal dispersion-shell filter to M1, M3 (and optional O2 control)."""
    f1 = free_wave_dispersion_filter_3d(arr1, dt_f, Kf, domega_rel=domega_rel, domega_abs=domega_abs, g=1.0)
    f3 = free_wave_dispersion_filter_3d(arr3, dt_f, Kf, domega_rel=domega_rel, domega_abs=domega_abs, g=1.0)
    # Interior 70% avoids Tukey cosine-taper edges completely (taper is only outer 10% on each side)
    i0 = max(1, int(0.15 * len(arr1)))
    i1 = len(arr1) - i0
    out = {}
    for key, raw, flt in [("M1", arr1[i0:i1], f1[i0:i1]), ("M3", arr3[i0:i1], f3[i0:i1])]:
        s_r, l3_r, l4_r = field_moments(raw)
        s_f, l3_f, l4_f = field_moments(flt)
        # Extract spatial waves every 10th interior frame (~1.0 Tp spacing, ~21 frames)
        ht_r, he_r, ce_r = 0, [0] * len(H_THRESHOLDS), [0] * len(C_THRESHOLDS)
        ht_f, he_f, ce_f = 0, [0] * len(H_THRESHOLDS), [0] * len(C_THRESHOLDS)
        Hs_r, Hs_f = 4.0 * s_r, 4.0 * s_f
        for fr_r, fr_f in zip(raw[::10], flt[::10]):
            hd, cd = extract_spatial_waves(fr_r, row_step=row_step, mode=0)
            ht_r += len(hd)
            for j, thr in enumerate(H_THRESHOLDS):
                he_r[j] += int(np.sum(hd > thr * Hs_r))
            for j, thr in enumerate(C_THRESHOLDS):
                ce_r[j] += int(np.sum(cd > thr * Hs_r))
            hdf, cdf = extract_spatial_waves(fr_f, row_step=row_step, mode=0)
            ht_f += len(hdf)
            for j, thr in enumerate(H_THRESHOLDS):
                he_f[j] += int(np.sum(hdf > thr * Hs_f))
            for j, thr in enumerate(C_THRESHOLDS):
                ce_f[j] += int(np.sum(cdf > thr * Hs_f))
        out[key] = {
            "sig_raw": s_r, "lam3_raw": l3_r, "lam40_raw": l4_r,
            "sig_filt": s_f, "lam3_filt": l3_f, "lam40_filt": l4_f,
            "lam40_offshell": l4_r - l4_f,
            "H_tot_raw": ht_r, "H_exc_raw": he_r, "C_exc_raw": ce_r,
            "H_tot_filt": ht_f, "H_exc_filt": he_f, "C_exc_filt": ce_f,
        }
    if arr2 is not None:
        f2 = free_wave_dispersion_filter_3d(arr2, dt_f, Kf, domega_rel=domega_rel, domega_abs=domega_abs, g=1.0)
        s_r, l3_r, l4_r = field_moments(arr2[i0:i1])
        s_f, l3_f, l4_f = field_moments(f2[i0:i1])
        out["O2"] = {
            "sig_raw": s_r, "lam3_raw": l3_r, "lam40_raw": l4_r,
            "sig_filt": s_f, "lam3_filt": l3_f, "lam40_filt": l4_f,
            "lam40_offshell": l4_r - l4_f,
        }
    return out


def _eval_one_matched_realization(task):
    cfg, real_idx = task
    Nx, Ny = cfg["Nx"], cfg["Ny"]
    Lx_lp, Ly_lp = cfg["Lx_lp"], cfg["Ly_lp"]
    kc = cfg["k_init_cut"]
    dt = TP / cfg["dt_div"]
    Ta = cfg["Ta_tp"] * TP
    T_end = cfg["T_end_tp"] * TP
    n_steps = int(round(T_end / dt))
    snap_stride = max(1, int(round(cfg["snap_dt_tp"] * TP / dt)))
    trans_stride = max(1, int(round(cfg["trans_dt_tp"] * TP / dt)))
    filt_stride = max(1, int(round(cfg.get("filt_dt_tp", 0.10) * TP / dt)))
    row_step = cfg.get("row_step", 1)
    windows = cfg["windows"]  # list of [t0_tp, t1_tp, label]
    filt_windows = cfg.get("filt_windows", [])  # list of [t0_tp, t1_tp, label]
    verify_o2_filt = cfg.get("verify_o2_filt_n", 0) > real_idx

    ic = build_canonical_obs_s1_ic(
        real_idx=real_idx,
        base_seed=cfg["base_seed"],
        Lx_lp=Lx_lp,
        Ly_lp=Ly_lp,
        k_init_cut=kc,
        ky_cap_grid=tuple(cfg.get("ky_cap_grid", (256, 128))),
        obs_name=cfg.get("obs_name", "Obs-S1"),
    )
    Lx, Ly = ic["Lx"], ic["Ly"]
    kx_lim = (Nx - 1) // 2
    ky_lim = (Ny - 1) // 2
    in_grid = (np.abs(ic["ix_signed"]) <= kx_lim) & (np.abs(ic["iy_signed"]) <= ky_lim)
    ix_s = ic["ix_signed"][in_grid]
    iy_s = ic["iy_signed"][in_grid]
    kx_m = ic["kx"][in_grid]
    ky_m = ic["ky"][in_grid]
    A0 = ic["A0"][in_grid]
    S_m = ic["S_m"][in_grid]
    ix_u = (ix_s % Nx).astype(np.int64)
    iy_u = (iy_s % Ny).astype(np.int64)

    hos1 = HOS2D(Lx, Ly, Nx, Ny, M=1, workers=1)
    hos3 = HOS2D(Lx, Ly, Nx, Ny, M=3, workers=1)
    eh0, ph0 = modes_to_eta_phi_h(hos3, ix_u, iy_u, kx_m, ky_m, A0)
    eh1, ph1 = eh0.copy(), ph0.copy()
    eh3, ph3 = eh0.copy(), ph0.copy()

    # Exact O2 setup on matching subset
    sel2 = _select_o2_subset(S_m, keep_frac=cfg.get("o2_keep_frac", 0.98))
    tab2 = precompute_second_order_table(ix_u[sel2], iy_u[sel2], kx_m[sel2], ky_m[sel2], Nx, Ny, g=1.0)
    A0_2 = A0[sel2]
    kx2, ky2 = kx_m[sel2], ky_m[sel2]
    o2_frac = float(np.sum(S_m[sel2]) / np.sum(S_m))

    # Precompute all O2 snap times in a single batched pass
    snap_steps = [0] + [st for st in range(1, n_steps + 1) if st % snap_stride == 0]
    snap_times = np.array([st * dt for st in snap_steps], dtype=np.float64)
    eta2_snaps = eval_second_order_batch(A0_2, snap_times, tab2, kx2, ky2, Nx, Ny, g=1.0)
    snap_step_to_idx = {st: i for i, st in enumerate(snap_steps)}

    # Energy reference post-Ta
    H0_3, Px0_3, _ = hos3.energy_momentum(eh3, ph3)
    H_post_Ta, Px_post_Ta = None, None
    max_slope = 0.0
    blown_up = False

    # Per-window storage
    win_snaps = {lbl: {"M1": [], "O2": [], "M3": []} for _, _, lbl in windows}
    win_max_slope = {lbl: 0.0 for _, _, lbl in windows}
    filt_buf = {lbl: {"M1": [], "M3": [], "t": []} for _, _, lbl in filt_windows}

    # Transient time series at every trans_stride (M1, M3) and at every snap_stride (O2)
    trans_t, trans_m1_l4, trans_m3_l4, trans_m3_l3 = [], [], [], []
    snap_t_tp, snap_m1_l4, snap_o2_l4, snap_m3_l4 = [], [], [], []
    snap_o2_l3, snap_m3_l3 = [], []
    spec_diag = []  # spectral evolution diagnostics at every 10 Tp

    # Helper for spectral diagnostics
    rfft_w = np.full(eh3.shape, 2.0)
    rfft_w[:, 0] = 1.0
    if Nx % 2 == 0:
        rfft_w[:, -1] = 1.0
    th_rfft = np.arctan2(hos3.KY, hos3.KX)

    def record_spec(t_tp_val: float, eh_cur: np.ndarray):
        P = rfft_w * (np.abs(eh_cur) ** 2)
        P[~hos3.base_mask] = 0.0
        etot = float(np.sum(P))
        if etot <= 0:
            return
        e_hi30 = float(np.sum(P[hos3.K > 3.0])) / etot
        e_hi40 = float(np.sum(P[hos3.K > 4.0])) / etot
        km_mean = float(np.sum(hos3.K * P) / etot)
        fm_mean = float(np.sum(np.sqrt(hos3.K) * P) / etot)
        c1 = float(np.abs(np.sum(P * np.exp(1j * th_rfft)) / etot))
        sth = math.sqrt(max(0.0, 2.0 * (1.0 - min(1.0, c1))))
        spec_diag.append({
            "t_tp": round(t_tp_val, 2),
            "E_k_gt_3": e_hi30,
            "E_k_gt_4": e_hi40,
            "k_mean": km_mean,
            "f_mean": fm_mean,
            "sigma_theta_rad": sth,
        })

    # Record t=0
    e1_0 = hos1.to_physical(eh1)
    e3_0 = hos3.to_physical(eh3)
    e2_0 = e1_0 + eta2_snaps[0]
    _, _, k1_0 = field_moments(e1_0)
    _, s2_0, k2_0 = field_moments(e2_0)
    _, s3_0, k3_0 = field_moments(e3_0)
    trans_t.append(0.0); trans_m1_l4.append(k1_0); trans_m3_l4.append(k3_0); trans_m3_l3.append(s3_0)
    snap_t_tp.append(0.0); snap_m1_l4.append(k1_0); snap_o2_l4.append(k2_0); snap_m3_l4.append(k3_0)
    snap_o2_l3.append(s2_0); snap_m3_l3.append(s3_0)
    record_spec(0.0, eh3)

    t = 0.0
    for st in range(1, n_steps + 1):
        eh1, ph1 = hos1.step_ifrk4(eh1, ph1, t, dt, Ta=Ta, n_relax=4)
        eh3, ph3 = hos3.step_ifrk4(eh3, ph3, t, dt, Ta=Ta, n_relax=4)
        t = st * dt
        if not (np.all(np.isfinite(eh3)) and np.all(np.isfinite(ph3))):
            blown_up = True
            break

        t_tp = t / TP
        if H_post_Ta is None and Ta > 0 and t >= 3.0 * Ta:
            H_post_Ta, Px_post_Ta, _ = hos3.energy_momentum(eh3, ph3)

        need_trans = (st % trans_stride == 0)
        need_snap = (st in snap_step_to_idx)
        active_fw = [lbl for t0, t1, lbl in filt_windows if (t0 - 1e-9 <= t_tp <= t1 + 1e-9) and (st % filt_stride == 0)]

        e1 = e3 = None
        if need_trans or need_snap or active_fw:
            e1 = hos1.to_physical(eh1)
            e3 = hos3.to_physical(eh3)

        if need_trans:
            _, _, k1 = field_moments(e1)
            _, s3, k3 = field_moments(e3)
            trans_t.append(round(t_tp, 4))
            trans_m1_l4.append(k1)
            trans_m3_l4.append(k3)
            trans_m3_l3.append(s3)

        if need_snap:
            idx_s = snap_step_to_idx[st]
            e2 = e1 + eta2_snaps[idx_s]
            _, _, k1 = field_moments(e1)
            _, s2, k2 = field_moments(e2)
            _, s3, k3 = field_moments(e3)
            snap_t_tp.append(round(t_tp, 4))
            snap_m1_l4.append(k1)
            snap_o2_l4.append(k2)
            snap_m3_l4.append(k3)
            snap_o2_l3.append(s2)
            snap_m3_l3.append(s3)
            # Slope diagnostic
            ex = hos3.to_physical(1j * hos3.KX * eh3)
            ey = hos3.to_physical(1j * hos3.KY * eh3)
            ms = float(np.max(np.sqrt(ex * ex + ey * ey)))
            if ms > max_slope:
                max_slope = ms
            for t0, t1, lbl in windows:
                if t0 - 1e-9 <= t_tp <= t1 + 1e-9:
                    win_snaps[lbl]["M1"].append(e1)
                    win_snaps[lbl]["O2"].append(e2)
                    win_snaps[lbl]["M3"].append(e3)
                    if ms > win_max_slope[lbl]:
                        win_max_slope[lbl] = ms

        if st % int(round(10.0 * cfg["dt_div"])) == 0:
            record_spec(t_tp, eh3)

        for lbl in active_fw:
            filt_buf[lbl]["M1"].append(e1)
            filt_buf[lbl]["M3"].append(e3)
            filt_buf[lbl]["t"].append(t)

    # Final conservation
    dH_rel, dPx_rel = 0.0, 0.0
    if not blown_up:
        Hf, Pxf, _ = hos3.energy_momentum(eh3, ph3)
        Href = H_post_Ta if H_post_Ta is not None else H0_3
        Pref = Px_post_Ta if Px_post_Ta is not None else Px0_3
        dH_rel = abs(Hf - Href) / max(1e-15, abs(Href))
        dPx_rel = abs(Pxf - Pref) / max(1e-15, abs(Pref))

    # Extract window stats
    window_stats = {}
    for _, _, lbl in windows:
        if blown_up or not win_snaps[lbl]["M3"]:
            window_stats[lbl] = None
            continue
        window_stats[lbl] = {
            m: _extract_window_stats(win_snaps[lbl][m], row_step=row_step)
            for m in ("M1", "O2", "M3")
        }
        window_stats[lbl]["max_slope"] = float(win_max_slope[lbl])

    # Run 3D dispersion-shell filtering per requested filter window
    disp_filter = {}
    if not blown_up and filt_windows:
        kx_f = np.fft.fftfreq(Nx, d=Lx / Nx) * 2.0 * np.pi
        ky_f = np.fft.fftfreq(Ny, d=Ly / Ny) * 2.0 * np.pi
        KXf, KYf = np.meshgrid(kx_f, ky_f)
        Kf = np.sqrt(KXf ** 2 + KYf ** 2)
        for _, _, lbl in filt_windows:
            if len(filt_buf[lbl]["M3"]) < 32:
                continue
            arr1 = np.stack(filt_buf[lbl]["M1"], axis=0)
            arr3 = np.stack(filt_buf[lbl]["M3"], axis=0)
            arr2 = None
            if verify_o2_filt and lbl == "15-45":
                ts_f = np.array(filt_buf[lbl]["t"], dtype=np.float64)
                arr2 = arr1 + eval_second_order_batch(A0_2, ts_f, tab2, kx2, ky2, Nx, Ny, g=1.0)
            disp_filter[lbl] = _eval_dispersion_window(
                arr1, arr3, filt_stride * dt, Kf, row_step=row_step, arr2=arr2,
                domega_rel=0.25, domega_abs=0.18,
            )
            # Release buffer memory promptly
            filt_buf[lbl]["M1"].clear()
            filt_buf[lbl]["M3"].clear()

    return {
        "real_idx": real_idx,
        "blown_up": blown_up,
        "n_modes_active": int(len(A0)),
        "o2_energy_frac": o2_frac,
        "dH_rel": float(dH_rel),
        "dPx_rel": float(dPx_rel),
        "max_slope": float(max_slope),
        "trans_t_tp": trans_t,
        "trans_m1_l40": trans_m1_l4,
        "trans_m3_l40": trans_m3_l4,
        "trans_m3_l3": trans_m3_l3,
        "snap_t_tp": snap_t_tp,
        "snap_m1_l40": snap_m1_l4,
        "snap_o2_l40": snap_o2_l4,
        "snap_m3_l40": snap_m3_l4,
        "snap_o2_l3": snap_o2_l3,
        "snap_m3_l3": snap_m3_l3,
        "spec_diag": spec_diag,
        "windows": window_stats,
        "disp_filter": disp_filter,
    }


def _bootstrap_ratio(ca, ta, cb, tb, n_boot=4000, seed=777):
    ca, ta, cb, tb = map(lambda x: np.asarray(x, dtype=np.float64), (ca, ta, cb, tb))
    pa = float(np.sum(ca) / np.sum(ta))
    pb = float(np.sum(cb) / np.sum(tb))
    r_hat = (pa / pb) if pb > 0 else None
    if len(ca) < 2 or r_hat is None:
        return [r_hat, r_hat, r_hat]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(ca), size=(n_boot, len(ca)))
    pab = np.sum(ca[idx], axis=1) / np.sum(ta[idx], axis=1)
    pbb = np.sum(cb[idx], axis=1) / np.sum(tb[idx], axis=1)
    valid = pbb > 0
    if not np.any(valid):
        return [r_hat, None, None]
    rb = pab[valid] / pbb[valid]
    lo, hi = np.percentile(rb, [2.5, 97.5])
    return [r_hat, float(lo), float(hi)]


def summarize_matched_case(cfg: dict, results: list[dict], wall_s: float) -> dict:
    ok = [r for r in results if not r["blown_up"]]
    out = {
        "name": cfg["name"],
        "config": cfg,
        "n_real_total": len(results),
        "n_real_stable": len(ok),
        "wall_seconds": round(wall_s, 2),
        "n_modes_active": ok[0]["n_modes_active"] if ok else 0,
        "o2_energy_frac": ok[0]["o2_energy_frac"] if ok else 0.0,
        "dH_rel_max": float(max(r["dH_rel"] for r in ok)) if ok else None,
        "dPx_rel_max": float(max(r["dPx_rel"] for r in ok)) if ok else None,
        "max_slope_max": float(max(r["max_slope"] for r in ok)) if ok else None,
        "max_slope_med": float(np.median([r["max_slope"] for r in ok])) if ok else None,
        "per_real_windows": {},
        "windows": {},
        "disp_filter": {},
    }
    if not ok:
        return out

    # Mean snap & transient curves
    out["snap_t_tp"] = ok[0]["snap_t_tp"]
    for key in ("snap_m1_l40", "snap_o2_l40", "snap_m3_l40", "snap_o2_l3", "snap_m3_l3"):
        mat = np.array([r[key] for r in ok])
        out[key + "_mean"] = np.mean(mat, axis=0).tolist()
        out[key + "_se"] = (np.std(mat, axis=0) / math.sqrt(len(ok))).tolist()
    d32_mat = np.array([r["snap_m3_l40"] for r in ok]) - np.array([r["snap_o2_l40"] for r in ok])
    out["snap_m3_minus_o2_l40_mean"] = np.mean(d32_mat, axis=0).tolist()
    out["snap_m3_minus_o2_l40_se"] = (np.std(d32_mat, axis=0) / math.sqrt(len(ok))).tolist()

    # Mean spectral diagnostics
    if ok[0]["spec_diag"]:
        out["spec_diag_mean"] = []
        for k in range(len(ok[0]["spec_diag"])):
            entry = {"t_tp": ok[0]["spec_diag"][k]["t_tp"]}
            for sk in ("E_k_gt_3", "E_k_gt_4", "k_mean", "f_mean", "sigma_theta_rad"):
                entry[sk] = float(np.mean([r["spec_diag"][k][sk] for r in ok]))
            out["spec_diag_mean"].append(entry)

    # Summarize each statistical window
    for _, _, lbl in cfg["windows"]:
        w_ok = [r["windows"][lbl] for r in ok if r["windows"].get(lbl) is not None]
        if not w_ok:
            continue
        wsum = {"models": {}, "diffs": {}, "max_slope_max": float(max(w["max_slope"] for w in w_ok))}
        per_m = {}
        for m in ("M1", "O2", "M3"):
            l3 = np.array([w[m]["lam3"] for w in w_ok])
            l4 = np.array([w[m]["lam40"] for w in w_ok])
            ht = np.array([w[m]["H_tot"] for w in w_ok])
            he = np.array([w[m]["H_exc"] for w in w_ok])
            ce = np.array([w[m]["C_exc"] for w in w_ok])
            per_m[m] = (l3, l4, ht, he, ce)
            sh, sc = {}, {}
            for j, thr in enumerate(H_THRESHOLDS):
                p, lo, hi = cluster_bootstrap_rate(he[:, j], ht, n_boot=4000, seed=100 + j)
                sh[f"{thr:.2f}"] = {"count": int(np.sum(he[:, j])), "total": int(np.sum(ht)), "P": p, "ci95_boot": [lo, hi]}
            for j, thr in enumerate(C_THRESHOLDS):
                p, lo, hi = cluster_bootstrap_rate(ce[:, j], ht, n_boot=4000, seed=200 + j)
                sc[f"{thr:.2f}"] = {"count": int(np.sum(ce[:, j])), "total": int(np.sum(ht)), "P": p, "ci95_boot": [lo, hi]}
            wsum["models"][m] = {
                "lam3": list(cluster_bootstrap_mean(l3, n_boot=4000, seed=11)),
                "lam40": list(cluster_bootstrap_mean(l4, n_boot=4000, seed=12)),
                "spatial_H_exc": sh,
                "spatial_C_exc": sc,
            }
        for am, bm in [("M3", "M1"), ("M3", "O2"), ("O2", "M1")]:
            l3a, l4a, hta, hea, cea = per_m[am]
            l3b, l4b, htb, heb, ceb = per_m[bm]
            rH = {}
            for j, thr in enumerate(H_THRESHOLDS):
                rH[f"{thr:.2f}"] = _bootstrap_ratio(hea[:, j], hta, heb[:, j], htb, seed=300 + j)
            rC = {}
            for j, thr in enumerate(C_THRESHOLDS):
                rC[f"{thr:.2f}"] = _bootstrap_ratio(cea[:, j], hta, ceb[:, j], htb, seed=400 + j)
            wsum["diffs"][f"{am}_minus_{bm}"] = {
                "d_lam3": list(cluster_bootstrap_mean(l3a - l3b, n_boot=4000, seed=501)),
                "d_lam40": list(cluster_bootstrap_mean(l4a - l4b, n_boot=4000, seed=502)),
                "ratios_H_ci": rH,
                "ratios_C_ci": rC,
            }
        out["windows"][lbl] = wsum
        # Save compact per-realization summary for exact paired cross-grid diffs!
        out["per_real_windows"][lbl] = [
            {
                "real_idx": r["real_idx"],
                "l4_M1": r["windows"][lbl]["M1"]["lam40"],
                "l4_O2": r["windows"][lbl]["O2"]["lam40"],
                "l4_M3": r["windows"][lbl]["M3"]["lam40"],
                "l3_O2": r["windows"][lbl]["O2"]["lam3"],
                "l3_M3": r["windows"][lbl]["M3"]["lam3"],
                "H_tot_M3": r["windows"][lbl]["M3"]["H_tot"],
                "H_exc_M1": r["windows"][lbl]["M1"]["H_exc"],
                "H_exc_O2": r["windows"][lbl]["O2"]["H_exc"],
                "H_exc_M3": r["windows"][lbl]["M3"]["H_exc"],
                "C_exc_M1": r["windows"][lbl]["M1"]["C_exc"],
                "C_exc_O2": r["windows"][lbl]["O2"]["C_exc"],
                "C_exc_M3": r["windows"][lbl]["M3"]["C_exc"],
            }
            for r in ok if r["windows"].get(lbl) is not None
        ]

    # Summarize 3D dispersion-shell filter windows
    for _, _, lbl in cfg.get("filt_windows", []):
        df_ok = [r["disp_filter"][lbl] for r in ok if lbl in r["disp_filter"]]
        if not df_ok:
            continue
        fsum = {"n_real": len(df_ok)}
        for m in ("M1", "M3"):
            l3r = np.array([d[m]["lam3_raw"] for d in df_ok])
            l4r = np.array([d[m]["lam40_raw"] for d in df_ok])
            l3f = np.array([d[m]["lam3_filt"] for d in df_ok])
            l4f = np.array([d[m]["lam40_filt"] for d in df_ok])
            off = l4r - l4f
            ht_r = np.array([d[m]["H_tot_raw"] for d in df_ok])
            he_r = np.array([d[m]["H_exc_raw"] for d in df_ok])
            ce_r = np.array([d[m]["C_exc_raw"] for d in df_ok])
            ht_f = np.array([d[m]["H_tot_filt"] for d in df_ok])
            he_f = np.array([d[m]["H_exc_filt"] for d in df_ok])
            ce_f = np.array([d[m]["C_exc_filt"] for d in df_ok])
            fsum[m] = {
                "lam3_raw": list(cluster_bootstrap_mean(l3r, n_boot=4000, seed=601)),
                "lam3_filt": list(cluster_bootstrap_mean(l3f, n_boot=4000, seed=602)),
                "lam40_raw": list(cluster_bootstrap_mean(l4r, n_boot=4000, seed=603)),
                "lam40_filt": list(cluster_bootstrap_mean(l4f, n_boot=4000, seed=604)),
                "lam40_offshell": list(cluster_bootstrap_mean(off, n_boot=4000, seed=605)),
                "C125_raw": {"count": int(np.sum(ce_r[:, 3])), "total": int(np.sum(ht_r)), "P": float(np.sum(ce_r[:, 3]) / np.sum(ht_r))},
                "C125_filt": {"count": int(np.sum(ce_f[:, 3])), "total": int(np.sum(ht_f)), "P": float(np.sum(ce_f[:, 3]) / np.sum(ht_f))},
                "H14_filt": {"count": int(np.sum(he_f[:, 0])), "total": int(np.sum(ht_f)), "P": float(np.sum(he_f[:, 0]) / np.sum(ht_f))},
                "H16_filt": {"count": int(np.sum(he_f[:, 1])), "total": int(np.sum(ht_f)), "P": float(np.sum(he_f[:, 1]) / np.sum(ht_f))},
                "H20_filt": {"count": int(np.sum(he_f[:, 3])), "total": int(np.sum(ht_f)), "P": float(np.sum(he_f[:, 3]) / np.sum(ht_f))},
            }
        # Paired on-shell M3_filt - M1_filt and raw M3 - M1
        l4_1f = np.array([d["M1"]["lam40_filt"] for d in df_ok])
        l4_3f = np.array([d["M3"]["lam40_filt"] for d in df_ok])
        l4_1r = np.array([d["M1"]["lam40_raw"] for d in df_ok])
        l4_3r = np.array([d["M3"]["lam40_raw"] for d in df_ok])
        fsum["on_shell_M3_minus_M1"] = list(cluster_bootstrap_mean(l4_3f - l4_1f, n_boot=4000, seed=610))
        fsum["raw_M3_minus_M1"] = list(cluster_bootstrap_mean(l4_3r - l4_1r, n_boot=4000, seed=611))
        fsum["off_shell_M3_minus_M1"] = list(cluster_bootstrap_mean((l4_3r - l4_3f) - (l4_1r - l4_1f), n_boot=4000, seed=612))
        # O2 control subset (if present)
        o2_ok = [d for d in df_ok if "O2" in d]
        if o2_ok:
            fsum["O2_control"] = {
                "n_real": len(o2_ok),
                "lam3_raw_mean": float(np.mean([d["O2"]["lam3_raw"] for d in o2_ok])),
                "lam3_filt_mean": float(np.mean([d["O2"]["lam3_filt"] for d in o2_ok])),
                "lam40_offshell_mean": float(np.mean([d["O2"]["lam40_offshell"] for d in o2_ok])),
                "on_shell_O2_minus_M1_mean": float(np.mean([d["O2"]["lam40_filt"] - d["M1"]["lam40_filt"] for d in o2_ok])),
                "M3_offshell_minus_O2_offshell_mean": float(np.mean([d["M3"]["lam40_offshell"] - d["O2"]["lam40_offshell"] for d in o2_ok])),
            }
        # Also compare M3 off-shell against the matching window O2-M1 (available on ALL realizations!)
        if lbl in out["per_real_windows"]:
            o2m1_win = np.array([r["l4_O2"] - r["l4_M1"] for r in out["per_real_windows"][lbl]])
            if len(o2m1_win) == len(df_ok):
                off3 = (l4_3r - l4_3f) - (l4_1r - l4_1f)
                fsum["off_shell_M3_minus_win_O2_M1"] = list(cluster_bootstrap_mean(off3 - o2m1_win, n_boot=4000, seed=613))
        out["disp_filter"][lbl] = fsum

    return out


def print_summary(s: dict):
    cfg = s["config"]
    print(f"\n==================== {s['name']} | {cfg['Nx']}x{cfg['Ny']} kc={cfg['k_init_cut']} T={cfg['T_end_tp']}Tp | n={s['n_real_stable']}/{s['n_real_total']} ({s['wall_seconds']}s) ====================")
    print(f"  n_modes={s['n_modes_active']} dH_max={s['dH_rel_max']:.2e} slp_med={s['max_slope_med']:.2f} slp_max={s['max_slope_max']:.2f}")
    for lbl, ws in s["windows"].items():
        d21 = ws["diffs"]["O2_minus_M1"]["d_lam40"]
        d31 = ws["diffs"]["M3_minus_M1"]["d_lam40"]
        d32 = ws["diffs"]["M3_minus_O2"]["d_lam40"]
        r14 = ws["diffs"]["M3_minus_O2"]["ratios_H_ci"]["1.40"]
        r16 = ws["diffs"]["M3_minus_O2"]["ratios_H_ci"]["1.60"]
        r20 = ws["diffs"]["M3_minus_O2"]["ratios_H_ci"]["2.00"]
        rc125 = ws["diffs"]["M3_minus_O2"]["ratios_C_ci"]["1.25"]
        c3 = ws["models"]["M3"]["spatial_C_exc"]["1.25"]["count"]
        c2 = ws["models"]["O2"]["spatial_C_exc"]["1.25"]["count"]
        h3 = ws["models"]["M3"]["spatial_H_exc"]["2.00"]["count"]
        h2 = ws["models"]["O2"]["spatial_H_exc"]["2.00"]["count"]
        print(
            f"  WIN {lbl:8s}: O2-M1={d21[0]:+.4f}[{d21[1]:+.4f},{d21[2]:+.4f}] | M3-M1={d31[0]:+.4f} | "
            f"M3-O2={d32[0]:+.4f}[{d32[1]:+.4f},{d32[2]:+.4f}] | "
            f"H>1.4/1.6/2.0=({r14[0]:.3f}/{r16[0]:.3f}/{r20[0] if r20[0] else -1:.3f}, {h3}/{h2}) | "
            f"C>1.25={rc125[0] if rc125[0] else -1:.2f}({c3}/{c2})"
        )
    for lbl, fs in s["disp_filter"].items():
        on = fs["on_shell_M3_minus_M1"]
        off = fs["off_shell_M3_minus_M1"]
        ex_off = fs.get("off_shell_M3_minus_win_O2_M1", [float("nan")] * 3)
        print(
            f"  DISP {lbl:7s}: raw(M3-M1)={fs['raw_M3_minus_M1'][0]:+.4f} = "
            f"off-shell={off[0]:+.4f}[{off[1]:+.4f},{off[2]:+.4f}] + "
            f"on-shell={on[0]:+.4f}[{on[1]:+.4f},{on[2]:+.4f}] | "
            f"off-shell beyond O2={ex_off[0]:+.4f}[{ex_off[1]:+.4f},{ex_off[2]:+.4f}] | "
            f"C1.25 raw/filt(M3)={fs['M3']['C125_raw']['count']}/{fs['M3']['C125_filt']['count']} (M1 filt={fs['M1']['C125_filt']['count']})"
        )
        if "O2_control" in fs:
            oc = fs["O2_control"]
            print(
                f"    O2_ctrl (n={oc['n_real']}): l3 {oc['lam3_raw_mean']:+.4f}->{oc['lam3_filt_mean']:+.4f}, "
                f"O2_offshell={oc['lam40_offshell_mean']:+.4f}, O2f-M1f={oc['on_shell_O2_minus_M1_mean']:+.4f}, "
                f"M3_off-O2_off={oc['M3_offshell_minus_O2_offshell_mean']:+.4f}"
            )


def run_resumable(cfg: dict, workers: int, cache_dir: pathlib.Path) -> dict:
    t0 = time.perf_counter()
    cache_dir.mkdir(parents=True, exist_ok=True)
    cfile = cache_dir / f"{cfg['name']}.jsonl"
    cached: dict[int, dict] = {}
    if cfile.exists():
        for line in cfile.read_text().splitlines():
            if line.strip():
                rec = json.loads(line)
                cached[int(rec["real_idx"])] = rec
    missing = [i for i in range(cfg["n_real"]) if i not in cached]
    if missing:
        tasks = [(cfg, i) for i in missing]
        if workers <= 1:
            for tk in tasks:
                r = _eval_one_matched_realization(tk)
                with cfile.open("a") as fh:
                    fh.write(json.dumps(r) + "\n")
                cached[int(r["real_idx"])] = r
        else:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                futs = [ex.submit(_eval_one_matched_realization, tk) for tk in tasks]
                for fut in as_completed(futs):
                    r = fut.result()
                    with cfile.open("a") as fh:
                        fh.write(json.dumps(r) + "\n")
                    cached[int(r["real_idx"])] = r
                    print(f"  [done] {cfg['name']} real_idx={r['real_idx']} ({len(cached)}/{cfg['n_real']}) elapsed={time.perf_counter()-t0:.1f}s", flush=True)
    results = [cached[i] for i in range(cfg["n_real"])]
    out = summarize_matched_case(cfg, results, time.perf_counter() - t0)
    print_summary(out)
    return out


def get_cases(preset: str) -> list[dict]:
    w_short = [[15.0, 45.0, "15-45"], [15.0, 25.0, "15-25"], [25.0, 35.0, "25-35"], [35.0, 45.0, "35-45"]]
    w_long = w_short + [
        [45.0, 75.0, "45-75"], [70.0, 100.0, "70-100"], [45.0, 100.0, "45-100"],
        [45.0, 55.0, "45-55"], [55.0, 65.0, "55-65"], [65.0, 75.0, "65-75"],
        [75.0, 85.0, "75-85"], [85.0, 100.0, "85-100"],
    ]
    fw_short = [[15.0, 45.0, "15-45"]]
    fw_long = [[15.0, 45.0, "15-45"], [45.0, 75.0, "45-75"], [70.0, 100.0, "70-100"]]

    base = dict(
        obs_name="Obs-S1", Lx_lp=24, Ly_lp=24, dt_div=20, Ta_tp=4.0,
        snap_dt_tp=2.5, trans_dt_tp=1.0, filt_dt_tp=0.10, row_step=1,
        o2_keep_frac=0.98, base_seed=700000, ky_cap_grid=[256, 128],
    )

    if preset == "step1_192_long":
        return [{
            **base, "name": "Matched_ObsS1_192x96_kc3p0_T100",
            "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "T_end_tp": 100.0,
            "n_real": 8, "windows": w_long, "filt_windows": fw_long, "verify_o2_filt_n": 1,
        }]
    if preset == "step2_256_long":
        return [{
            **base, "name": "Matched_ObsS1_256x128_kc3p0_T100",
            "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "T_end_tp": 100.0,
            "n_real": 6, "windows": w_long, "filt_windows": fw_long, "verify_o2_filt_n": 0,
        }]
    if preset == "step3_320_matched":
        return [{
            **base, "name": "Matched_ObsS1_320x160_kc3p0_T45",
            "Nx": 320, "Ny": 160, "k_init_cut": 3.0, "T_end_tp": 45.0,
            "n_real": 6, "windows": w_short, "filt_windows": fw_short, "verify_o2_filt_n": 0,
        }]
    if preset == "step4_256_kc3p5":
        return [{
            **base, "name": "Matched_ObsS1_256x128_kc3p5_T45",
            "Nx": 256, "Ny": 128, "k_init_cut": 3.5, "T_end_tp": 45.0,
            "n_real": 6, "windows": w_short, "filt_windows": fw_short, "verify_o2_filt_n": 0,
        }]
    if preset == "all":
        return (
            get_cases("step1_192_long")
            + get_cases("step2_256_long")
            + get_cases("step3_320_matched")
            + get_cases("step4_256_kc3p5")
        )
    raise ValueError(f"Unknown preset: {preset}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-real", type=int, default=None)
    ap.add_argument("--cache-dir", default=".tmp/r2_cache")
    ap.add_argument("--out", default="submission/results_round2_revision.json")
    args = ap.parse_args()

    out_path = pathlib.Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.exists():
        all_out = json.loads(out_path.read_text())
    else:
        all_out = {"suite": "round2_matched_ic_long_and_bound_separation", "workers": args.workers, "cases": []}
    by_name = {c["name"]: c for c in all_out["cases"]}

    for cfg in get_cases(args.preset):
        if args.n_real is not None:
            cfg["n_real"] = args.n_real
        res = run_resumable(cfg, args.workers, pathlib.Path(args.cache_dir))
        by_name[cfg["name"]] = res
        all_out["cases"] = list(by_name.values())
        out_path.write_text(json.dumps(all_out, indent=1))
    print(f"\nSaved {len(all_out['cases'])} cases to {out_path}")


if __name__ == "__main__":
    main()
