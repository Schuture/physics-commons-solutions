"""Frequency-band & 3D dispersion-shell bound-wave separation on Obs-S2 (n=4) and Obs-S1 (n=2) at 256x128.

Splits the 3D (omega, kx, ky) field into:
  - On-shell free waves: |omega - omega_lin(k)| <= hw(k)
  - Sub-harmonic bound band: omega < omega_lin(k) - hw(k)  (bound difference / set-down waves)
  - Super-harmonic 2k band: omega_lin(k) + hw(k) < omega <= 2.3 * omega_lin(k)
  - Super-harmonic 3k+ band: omega > 2.3 * omega_lin(k)
Measures incremental kurtosis when adding each off-shell band to the on-shell field, and
evaluates filtered vs unfiltered heights (H/Hs > 2) and crests (C/Hs > 1.25) on Obs-S2.
"""
from __future__ import annotations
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
from hos2d import HOS2D, init_modes_list, modes_to_eta_phi_h
from second_order import precompute_second_order_table, eval_second_order_batch
from wave_stats import field_moments, extract_spatial_waves, cluster_bootstrap_mean
from run_experiments import OBS_JSON, _prepare_pruned_2nd_order, TP


def harmonic_band_decompose_3d(eta_tyx: np.ndarray, dt: float, K_grid: np.ndarray, domega_rel: float = 0.25, domega_abs: float = 0.18, g: float = 1.0):
    """Return interior-window (70%) on-shell, +sub, +super2k, +super3k reconstructions."""
    nt, ny, nx = eta_tyx.shape
    win = np.ones(nt)
    m = max(1, int(0.1 * nt))
    taper = 0.5 * (1.0 - np.cos(np.pi * np.arange(m) / m))
    win[:m] = taper
    win[-m:] = taper[::-1]
    F = np.fft.fftn(eta_tyx * win[:, None, None])
    om_t = np.abs(np.fft.fftfreq(nt, d=dt) * 2.0 * np.pi)[:, None, None]
    om_lin = np.sqrt(g * K_grid)[None, :, :]
    hw = np.maximum(domega_abs, domega_rel * om_lin)
    dist = np.abs(om_t - om_lin)
    m_on = np.exp(-((dist / hw) ** 4))
    m_on[:, 0, 0] = 0.0
    m_off = 1.0 - m_on
    m_off[:, 0, 0] = 0.0
    m_sub = m_off * (om_t < om_lin)
    m_sup_2k = m_off * (om_t >= om_lin) * (om_t <= 2.3 * om_lin)
    m_sup_3k = m_off * (om_t > 2.3 * om_lin)

    i0 = max(1, int(0.15 * nt))
    i1 = nt - i0
    e_on = np.fft.ifftn(F * m_on).real[i0:i1]
    e_sub = np.fft.ifftn(F * m_sub).real[i0:i1]
    e_2k = np.fft.ifftn(F * m_sup_2k).real[i0:i1]
    e_3k = np.fft.ifftn(F * m_sup_3k).real[i0:i1]
    e_raw = eta_tyx[i0:i1]
    return e_raw, e_on, e_sub, e_2k, e_3k


def _run_one(task):
    obs_name, real_idx, base_seed = task
    Nx, Ny, Lx_lp, Ly_lp, kc = 256, 128, 24, 24, 3.0
    sp = build_nd_wavenumber_spectrum("obs", Lx_lp, Ly_lp, Nx, Ny, k_init_cut=kc, obs_json=OBS_JSON, obs_name=obs_name)
    hos1 = HOS2D(sp["Lx"], sp["Ly"], Nx, Ny, M=1, workers=1)
    hos3 = HOS2D(sp["Lx"], sp["Ly"], Nx, Ny, M=3, workers=1)
    rng = np.random.default_rng(base_seed + real_idx)
    ixs, iys, kxm, kym, A0 = init_modes_list(hos3, sp["S"], rng, rayleigh_amp=True)
    eh0, ph0 = modes_to_eta_phi_h(hos3, ixs, iys, kxm, kym, A0)
    eh1, ph1 = eh0.copy(), ph0.copy()
    eh3, ph3 = eh0.copy(), ph0.copy()

    # O2 at snap_dt_tp = 2.5 over [15, 45] Tp (13 snapshots)
    mm, tab2, ix2, iy2, kx2, ky2, _ = _prepare_pruned_2nd_order(sp, 0.98)
    src_j = np.array([j for _, j in sorted([(mm[(int(iys[j]), int(ixs[j]))], j) for j in range(len(iys)) if (int(iys[j]), int(ixs[j])) in mm])], dtype=np.int64)
    dt = TP / 20.0
    Ta = 4.0 * TP
    n_steps = 45 * 20
    snap_stride = int(round(2.5 * 20))
    filt_stride = 2  # 0.10 Tp -> Nyquist 5.0 omega_p
    snap_steps = [st for st in range(15 * 20, n_steps + 1) if st % snap_stride == 0]
    eta2_snaps = eval_second_order_batch(A0[src_j], np.array([st * dt for st in snap_steps]), tab2, kx2, ky2, Nx, Ny, g=1.0)
    snap_map = {st: i for i, st in enumerate(snap_steps)}

    buf1, buf3 = [], []
    win_l4_1, win_l4_2, win_l4_3 = [], [], []
    max_slope = 0.0
    t = 0.0
    for st in range(1, n_steps + 1):
        eh1, ph1 = hos1.step_ifrk4(eh1, ph1, t, dt, Ta=Ta, n_relax=4)
        eh3, ph3 = hos3.step_ifrk4(eh3, ph3, t, dt, Ta=Ta, n_relax=4)
        t = st * dt
        if st >= 15 * 20 and (st % filt_stride == 0 or st in snap_map):
            e1 = hos1.to_physical(eh1)
            e3 = hos3.to_physical(eh3)
            if st % filt_stride == 0:
                buf1.append(e1); buf3.append(e3)
            if st in snap_map:
                e2 = e1 + eta2_snaps[snap_map[st]]
                win_l4_1.append(field_moments(e1)[2])
                win_l4_2.append(field_moments(e2)[2])
                win_l4_3.append(field_moments(e3)[2])
                ex = hos3.to_physical(1j * hos3.KX * eh3)
                ey = hos3.to_physical(1j * hos3.KY * eh3)
                max_slope = max(max_slope, float(np.max(np.sqrt(ex * ex + ey * ey))))

    arr1 = np.stack(buf1, axis=0)
    arr3 = np.stack(buf3, axis=0)
    kx_f = np.fft.fftfreq(Nx, d=sp["Lx"] / Nx) * 2.0 * np.pi
    ky_f = np.fft.fftfreq(Ny, d=sp["Ly"] / Ny) * 2.0 * np.pi
    KXf, KYf = np.meshgrid(kx_f, ky_f)
    Kf = np.sqrt(KXf ** 2 + KYf ** 2)

    r1, on1, _, _, _ = harmonic_band_decompose_3d(arr1, filt_stride * dt, Kf)
    r3, on3, sub3, s2k3, s3k3 = harmonic_band_decompose_3d(arr3, filt_stride * dt, Kf)

    _, _, k1_raw = field_moments(r1)
    _, _, k1_on = field_moments(on1)
    s3_r, l3_raw, k3_raw = field_moments(r3)
    s3_on, l3_on, k3_on = field_moments(on3)
    _, _, k3_on_sub = field_moments(on3 + sub3)
    _, _, k3_on_sub_2k = field_moments(on3 + sub3 + s2k3)
    _, _, k3_on_3k_only = field_moments(on3 + s3k3)
    e_var = float(np.var(r3))

    # Extract spatial waves (every 10th interior frame) on raw vs on-shell M3 and M1
    h_tot_r = h20_r = c125_r = 0
    h_tot_f = h20_f = c125_f = 0
    h_tot_1f = h20_1f = c125_1f = 0
    Hs_r, Hs_f, Hs_1f = 4.0 * s3_r, 4.0 * s3_on, 4.0 * field_moments(on1)[0]
    for fr, ff, f1 in zip(r3[::10], on3[::10], on1[::10]):
        hd, cd = extract_spatial_waves(fr, row_step=1, mode=0)
        h_tot_r += len(hd); h20_r += int(np.sum(hd > 2.0 * Hs_r)); c125_r += int(np.sum(cd > 1.25 * Hs_r))
        hdf, cdf = extract_spatial_waves(ff, row_step=1, mode=0)
        h_tot_f += len(hdf); h20_f += int(np.sum(hdf > 2.0 * Hs_f)); c125_f += int(np.sum(cdf > 1.25 * Hs_f))
        hd1, cd1 = extract_spatial_waves(f1, row_step=1, mode=0)
        h_tot_1f += len(hd1); h20_1f += int(np.sum(hd1 > 2.0 * Hs_1f)); c125_1f += int(np.sum(cd1 > 1.25 * Hs_1f))

    return {
        "obs_name": obs_name,
        "real_idx": real_idx,
        "max_slope": max_slope,
        "win_O2_minus_M1": float(np.mean(win_l4_2) - np.mean(win_l4_1)),
        "win_M3_minus_M1": float(np.mean(win_l4_3) - np.mean(win_l4_1)),
        "win_M3_minus_O2": float(np.mean(win_l4_3) - np.mean(win_l4_2)),
        "raw_M3_minus_M1": k3_raw - k1_raw,
        "on_shell_M3_minus_M1": k3_on - k1_on,
        "off_shell_total": (k3_raw - k3_on) - (k1_raw - k1_on),
        "dl40_sub_band": k3_on_sub - k3_on,
        "dl40_2k_band": k3_on_sub_2k - k3_on_sub,
        "dl40_3k_band": k3_raw - k3_on_sub_2k,
        "dl40_3k_direct": k3_on_3k_only - k3_on,
        "var_frac_sub": float(np.var(sub3) / e_var),
        "var_frac_2k": float(np.var(s2k3) / e_var),
        "var_frac_3k": float(np.var(s3k3) / e_var),
        "lam3_raw": l3_raw,
        "lam3_on": l3_on,
        "H20_raw_M3": [h20_r, h_tot_r],
        "H20_filt_M3": [h20_f, h_tot_f],
        "H20_filt_M1": [h20_1f, h_tot_1f],
        "C125_raw_M3": [c125_r, h_tot_r],
        "C125_filt_M3": [c125_f, h_tot_f],
        "C125_filt_M1": [c125_1f, h_tot_1f],
    }


def summarize_group(name: str, recs: list[dict]) -> dict:
    def bm(k):
        return list(cluster_bootstrap_mean([r[k] for r in recs], n_boot=4000, seed=101))
    off_ex = list(cluster_bootstrap_mean([r["off_shell_total"] - r["win_O2_minus_M1"] for r in recs], n_boot=4000, seed=102))
    out = {
        "name": name,
        "n_real": len(recs),
        "max_slope_max": float(max(r["max_slope"] for r in recs)),
        "win_O2_minus_M1": bm("win_O2_minus_M1"),
        "win_M3_minus_M1": bm("win_M3_minus_M1"),
        "win_M3_minus_O2": bm("win_M3_minus_O2"),
        "on_shell_M3_minus_M1": bm("on_shell_M3_minus_M1"),
        "off_shell_total": bm("off_shell_total"),
        "off_shell_beyond_O2": off_ex,
        "dl40_sub_band": bm("dl40_sub_band"),
        "dl40_2k_band": bm("dl40_2k_band"),
        "dl40_3k_band": bm("dl40_3k_band"),
        "dl40_3k_direct": bm("dl40_3k_direct"),
        "var_frac_sub_mean": float(np.mean([r["var_frac_sub"] for r in recs])),
        "var_frac_2k_mean": float(np.mean([r["var_frac_2k"] for r in recs])),
        "var_frac_3k_mean": float(np.mean([r["var_frac_3k"] for r in recs])),
        "H20_raw_M3": [int(sum(r["H20_raw_M3"][0] for r in recs)), int(sum(r["H20_raw_M3"][1] for r in recs))],
        "H20_filt_M3": [int(sum(r["H20_filt_M3"][0] for r in recs)), int(sum(r["H20_filt_M3"][1] for r in recs))],
        "H20_filt_M1": [int(sum(r["H20_filt_M1"][0] for r in recs)), int(sum(r["H20_filt_M1"][1] for r in recs))],
        "C125_raw_M3": [int(sum(r["C125_raw_M3"][0] for r in recs)), int(sum(r["C125_raw_M3"][1] for r in recs))],
        "C125_filt_M3": [int(sum(r["C125_filt_M3"][0] for r in recs)), int(sum(r["C125_filt_M3"][1] for r in recs))],
        "C125_filt_M1": [int(sum(r["C125_filt_M1"][0] for r in recs)), int(sum(r["C125_filt_M1"][1] for r in recs))],
        "per_real": recs,
    }
    print(f"\n=== {name} (256x128 kc=3.0, 15-45 Tp, n={len(recs)}, max_slp={out['max_slope_max']:.2f}) ===")
    print(f"  win O2-M1={out['win_O2_minus_M1'][0]:+.4f} | win M3-O2={out['win_M3_minus_O2'][0]:+.4f}[{out['win_M3_minus_O2'][1]:+.4f},{out['win_M3_minus_O2'][2]:+.4f}]")
    print(f"  off-shell={out['off_shell_total'][0]:+.4f} (beyond O2={out['off_shell_beyond_O2'][0]:+.4f}[{out['off_shell_beyond_O2'][1]:+.4f},{out['off_shell_beyond_O2'][2]:+.4f}]) | on-shell={out['on_shell_M3_minus_M1'][0]:+.4f}[{out['on_shell_M3_minus_M1'][1]:+.4f},{out['on_shell_M3_minus_M1'][2]:+.4f}]")
    print(f"  band split: sub(w<w_lin)={out['dl40_sub_band'][0]:+.4f} | 2k(w_lin..2.3w_lin)={out['dl40_2k_band'][0]:+.4f} | 3k+(>2.3w_lin)={out['dl40_3k_band'][0]:+.4f} (direct={out['dl40_3k_direct'][0]:+.4f})")
    print(f"  H>2.0 M3 raw={out['H20_raw_M3'][0]} filt={out['H20_filt_M3'][0]} (M1 filt={out['H20_filt_M1'][0]}) | C>1.25 M3 raw={out['C125_raw_M3'][0]} filt={out['C125_filt_M3'][0]} (M1 filt={out['C125_filt_M1'][0]})")
    return out


def main():
    t0 = time.perf_counter()
    tasks = [
        ("Obs-S2", 0, 620000), ("Obs-S2", 1, 620000), ("Obs-S2", 2, 620000), ("Obs-S2", 3, 620000),
        ("Obs-S1", 0, 700000), ("Obs-S1", 1, 700000),
    ]
    res_by = {"Obs-S2": [], "Obs-S1": []}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_one, tk) for tk in tasks]
        for fut in as_completed(futs):
            r = fut.result()
            res_by[r["obs_name"]].append(r)
            print(f"  [done] {r['obs_name']} real_idx={r['real_idx']} elapsed={time.perf_counter()-t0:.1f}s", flush=True)
    for k in res_by:
        res_by[k].sort(key=lambda x: x["real_idx"])
    out = {
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "groups": [
            summarize_group("Obs-S2_256x128_kc3p0_harmonic_bands", res_by["Obs-S2"]),
            summarize_group("Obs-S1_256x128_kc3p0_harmonic_bands", res_by["Obs-S1"]),
        ],
    }
    out_path = DIR / "results_harmonic_bands.json"
    out_path.write_text(json.dumps(out, indent=1))
    print(f"\nSaved to {out_path} in {out['wall_seconds']}s")


if __name__ == "__main__":
    main()
