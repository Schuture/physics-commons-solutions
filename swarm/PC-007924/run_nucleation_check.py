"""
Reproducible full-pipe vs truncated-window outlet-nucleation verification suite for PC-007924.
Directly audits:
  1. Window-length artifact at km=30, <tau_w>/tau_c=1.30 (Lw/R = 16, 20, 24, 32, 38.835),
     quantifying the pre-nucleation window-average wall stress boost and confirming inlet-first
     nucleation at Lw=32 R and full pipe length Lw=38.835 R (including dt/2 and 232x14 checks).
  2. Full-pipe (Lw = L/R = 38.835) driving-stress threshold sweep (<tau_w>/tau_c = 1.30..2.00)
     at km=30 for both noPerc and PERC.
  3. Full-pipe convergence, lip-parameter sensitivity, and long-time propagation/uniqueness at
     the restated headline case km=30, <tau_w>/tau_c=2.00 (noPerc and PERC; dt/2, 232x14 mesh,
     weaker lip amp=0.4, Stokes-matched lip length 0.30 R, and t_end=20).
  4. Full-pipe permeability dependence (km=50, 100 at <tau_w>/tau_c=2.00, including 232x14
     at km=50; and km=20, 15, 10 at <tau_w>/tau_c=1.30 showing reduced exit Darcy drainage).
Writes nucleation_table.csv and nucleation_summary.json next to this script.
"""
import csv
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m

L_PIPE = 0.2
R_PIPE = 5.15e-3
L_FULL = L_PIPE / R_PIPE  # 38.83495145631068
NX_FULL = int(round(L_FULL * 4))  # 155 (dx = 0.2505 R)


def classify_site(nuc_x, Lw_R):
    if nuc_x is None:
        return "none"
    if nuc_x > -3.0:
        return "outlet"
    if nuc_x < -Lw_R + 3.0:
        return "inlet"
    return "bulk"


def run_case(group, label, tw_bar, km, Lw_R, Nx, Nr, dt_max, use_perc, amp,
             lip_len=0.5, lip_r=0.08, t_end=10.0, L_pipe=L_PIPE, record_traj=False):
    t0 = time.time()
    r = m.run_1p5d(
        tw_bar_ratio=tw_bar, L_pipe=L_pipe, R=R_PIPE, kap_mult=km,
        gf=0.5, g0=0.5, Nx=Nx, Nr=Nr, Lw_R=Lw_R, t_end=t_end, dt_max=dt_max,
        use_perc=use_perc, eps_mu=1e-2, seed_mode="none",
        exit_lip_amp=amp, exit_lip_len=lip_len, exit_lip_r=lip_r, verbose=False,
    )
    h = r["hist"]
    idx5 = np.where(h[:, 4] >= 5.0)[0]
    nuc_t = float(h[idx5[0], 0]) if len(idx5) else None
    nuc_x = float(h[idx5[0], 2]) if len(idx5) else None
    site = classify_site(nuc_x, Lw_R)

    # Pre-nucleation window-average wall stress over t in [0.4, 1.0] (or before nuc_t)
    t_hi_pre = min(1.0, nuc_t) if nuc_t is not None else 1.0
    mk_pre = (h[:, 0] >= 0.35) & (h[:, 0] <= max(0.45, t_hi_pre))
    tw_win_pre = float(np.max(h[mk_pre, 13] / Lw_R)) if np.any(mk_pre) else float(h[0, 13] / Lw_R)

    # Steady propagation speed c over t >= 5.0 when a localized soliton travels freely
    mk_c = (h[:, 0] >= 5.0) & (h[:, 4] >= 5.0) & (h[:, 1] > -Lw_R + 3.0) & (h[:, 1] < -1.5)
    c_late = float(-np.polyfit(h[mk_c, 0], h[mk_c, 1], 1)[0]) if mk_c.sum() >= 5 else None

    f_st = r["f_st"]
    row = dict(
        group=group,
        label=label,
        variant="PERC" if use_perc else "noPerc",
        tw_bar=round(tw_bar, 2),
        km=round(km, 1),
        Lw_R=round(Lw_R, 3),
        Nx=Nx,
        Nr=Nr,
        dt_max=dt_max,
        lip_amp=amp,
        lip_len=lip_len,
        t_target=t_end,
        tw_win_pre=round(tw_win_pre, 2),
        nuc_site=site,
        nuc_t=None if nuc_t is None else round(nuc_t, 2),
        nuc_x=None if nuc_x is None else round(nuc_x, 2),
        t_final=round(float(h[-1, 0]), 2),
        stopped_early=int(r["stopped_early"]),
        x_final=round(float(h[-1, 2]), 2),
        xc_final=round(float(h[-1, 1]), 2),
        u_final=round(float(h[-1, 3]), 3),
        c_late=None if c_late is None else round(c_late, 3),
        tw_max_peak=round(float(h[:, 4].max()), 1),
        tw_max_final=round(float(h[-1, 4]), 1),
        w50_final=round(float(h[-1, 5]), 2),
        f_exit_final=round(float(f_st[-1, -1]), 4),
        f_in_final=round(float(f_st[0, -1]), 4),
    )
    print(
        f"[{group:20s}] {label:32s} | {row['variant']:6s} tw={tw_bar:.2f} km={km:4.0f} "
        f"Lw={Lw_R:5.2f} ({Nx}x{Nr},dt={dt_max}) | win={tw_win_pre:.2f} | "
        f"{site:6s} t={str(row['nuc_t']):>5s} @ x={str(row['nuc_x']):>6s} | "
        f"end t={row['t_final']:5.2f} x={row['x_final']:6.2f} u={row['u_final']:.3f} "
        f"tw={row['tw_max_final']:5.1f} w50={row['w50_final']:.2f} "
        f"f_ex={row['f_exit_final']:.4f} f_in={row['f_in_final']:.4f} ({time.time()-t0:.1f}s)",
        flush=True,
    )
    traj = None
    if record_traj:
        traj = dict(
            t=[round(float(v), 3) for v in h[:, 0]],
            xc=[round(float(v), 3) for v in h[:, 1]],
            x_pk=[round(float(v), 3) for v in h[:, 2]],
            u=[round(float(v), 4) for v in h[:, 3]],
            tw_max=[round(float(v), 3) for v in h[:, 4]],
            w50=[round(float(v), 3) for v in h[:, 5]],
            x_grid=[round(float(v), 3) for v in r["x"]],
            tw_final=[round(float(v), 3) for v in r["tw"]],
        )
    return row, traj


def main():
    t0_all = time.time()
    rows = []
    trajs = {}

    def add(group, label, *args, record_traj=False, **kwargs):
        row, traj = run_case(group, label, *args, record_traj=record_traj, **kwargs)
        rows.append(row)
        if traj is not None:
            trajs[label] = traj

    # 1. Window-length artifact audit at km=30, <tau_w>/tau_c = 1.30
    for Lw in [16.0, 20.0, 24.0, 32.0, L_FULL]:
        Nx = int(round(Lw * 4))
        add("lw_artifact_tw130", f"np_tw130_Lw{Lw:.1f}_lip0.8", 1.30, 30.0, Lw, Nx, 10, 0.04, False, 0.8, t_end=10.0)
        add("lw_artifact_tw130", f"np_tw130_Lw{Lw:.1f}_ctrl0.0", 1.30, 30.0, Lw, Nx, 10, 0.04, False, 0.0, t_end=10.0)
    add("lw_artifact_tw130", "np_tw130_full_lip0.8_dt0.02", 1.30, 30.0, L_FULL, NX_FULL, 10, 0.02, False, 0.8, t_end=10.0)
    add("lw_artifact_tw130", "np_tw130_full_lip0.8_232x14", 1.30, 30.0, L_FULL, 232, 14, 0.04, False, 0.8, t_end=10.0)
    add("lw_artifact_tw130", "p_tw130_full_lip0.8", 1.30, 30.0, L_FULL, NX_FULL, 10, 0.04, True, 0.8, t_end=10.0)
    add("lw_artifact_tw130", "p_tw130_full_ctrl0.0", 1.30, 30.0, L_FULL, NX_FULL, 10, 0.04, True, 0.0, t_end=10.0)

    # 2. Full-pipe driving-stress threshold sweep at km=30 (noPerc & PERC)
    for use_perc, tag in [(False, "np"), (True, "p")]:
        for tw_bar in [1.40, 1.50, 1.60, 1.80]:
            add("fullpipe_threshold", f"{tag}_tw{tw_bar:.2f}_km30_lip0.8", tw_bar, 30.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.8, t_end=12.0)
        add("fullpipe_threshold", f"{tag}_tw1.60_km30_ctrl0.0", 1.60, 30.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.0, t_end=12.0)

    # 3. Full-pipe convergence, lip sensitivity & long-time propagation at km=30, <tau_w>/tau_c = 2.00
    for use_perc, tag in [(False, "np"), (True, "p")]:
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_base_t20", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.8, t_end=20.0, record_traj=True)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_ctrl0.0", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.0, t_end=12.0, record_traj=True)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_dt0.02_lip0.8", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.02, use_perc, 0.8, t_end=10.0)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_dt0.02_ctrl0.0", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.02, use_perc, 0.0, t_end=10.0)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_232x14_lip0.8", 2.00, 30.0, L_FULL, 232, 14, 0.04, use_perc, 0.8, t_end=10.0)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_232x14_ctrl0.0", 2.00, 30.0, L_FULL, 232, 14, 0.04, use_perc, 0.0, t_end=10.0)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_232x14_dt0.02", 2.00, 30.0, L_FULL, 232, 14, 0.02, use_perc, 0.8, t_end=10.0)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_amp0.4_len0.5", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.4, lip_len=0.5, t_end=10.0)
        add("fullpipe_conv_tw200", f"{tag}_tw200_km30_amp0.8_len0.30", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.8, lip_len=0.30, t_end=10.0)
    add("fullpipe_conv_tw200", "np_tw200_km30_amp0.5_len0.30", 2.00, 30.0, L_FULL, NX_FULL, 10, 0.04, False, 0.5, lip_len=0.30, t_end=10.0)

    # Full-pipe length invariance check at L = 0.3 m (Lw = L/R = 58.252)
    L_full_03 = 0.3 / R_PIPE
    Nx_03 = int(round(L_full_03 * 4))  # 233
    for use_perc, tag in [(False, "np"), (True, "p")]:
        add("fullpipe_L03", f"{tag}_tw200_km30_L0.3_lip0.8", 2.00, 30.0, L_full_03, Nx_03, 10, 0.04, use_perc, 0.8, t_end=10.0, L_pipe=0.3)
        add("fullpipe_L03", f"{tag}_tw200_km30_L0.3_ctrl0.0", 2.00, 30.0, L_full_03, Nx_03, 10, 0.04, use_perc, 0.0, t_end=10.0, L_pipe=0.3)

    # 4. Full-pipe permeability sweep (exit Darcy drainage dependence)
    for use_perc, tag in [(False, "np"), (True, "p")]:
        add("fullpipe_km_sweep", f"{tag}_tw200_km50_lip0.8", 2.00, 50.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.8, t_end=12.0)
        add("fullpipe_km_sweep", f"{tag}_tw200_km50_ctrl0.0", 2.00, 50.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.0, t_end=12.0)
        add("fullpipe_km_sweep", f"{tag}_tw200_km50_232x14_lip0.8", 2.00, 50.0, L_FULL, 232, 14, 0.04, use_perc, 0.8, t_end=12.0)
        add("fullpipe_km_sweep", f"{tag}_tw200_km100_lip0.8", 2.00, 100.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.8, t_end=10.0)
        add("fullpipe_km_sweep", f"{tag}_tw200_km100_ctrl0.0", 2.00, 100.0, L_FULL, NX_FULL, 10, 0.04, use_perc, 0.0, t_end=10.0)
    for km_lo in [20.0, 15.0, 10.0]:
        add("fullpipe_km_sweep", f"np_tw130_km{int(km_lo)}_lip0.8", 1.30, km_lo, L_FULL, NX_FULL, 10, 0.04, False, 0.8, t_end=10.0)

    csv_path = os.path.join(HERE, "nucleation_table.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    json_path = os.path.join(HERE, "nucleation_summary.json")
    with open(json_path, "w") as f:
        json.dump(dict(rows=rows, trajectories=trajs), f, indent=2)

    print(f"\nWrote {csv_path} ({len(rows)} rows) and {json_path} in {time.time() - t0_all:.1f}s")


if __name__ == "__main__":
    main()
