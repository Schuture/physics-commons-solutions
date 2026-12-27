"""
Pillar 2B Production Suite: Converged 2.5D (y, z) Cross-Sheet Nonlinear Visco-Resistive MHD.
Self-contained: writes outputs relative to the package data/ directory.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import time
import numpy as np
from rmhd_2d_yz import run_2d_yz

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


def summarize_run(res):
    h = res["history"]
    d0 = h[0]["delta_rms"]
    df = h[-1]["delta_rms"]
    d_max = max(x["delta_rms"] for x in h)
    ts = np.array([x["t"] for x in h])
    t_end = ts[-1]
    late = [x for x in h if x["t"] >= 0.5 * t_end]
    Eres_arr = np.array([x["Eres_core"] for x in h])
    Eemf_arr = np.array([x["Eemf_core"] for x in h])
    mask_late = ts >= 0.5 * t_end
    int_res = float(np.trapezoid(Eres_arr, ts))
    int_emf = float(np.trapezoid(Eemf_arr, ts))
    f_emf_core_int = int_emf / (int_res + int_emf) if abs(int_res + int_emf) > 1e-30 else 0.0
    int_res_l = float(np.trapezoid(Eres_arr[mask_late], ts[mask_late]))
    int_emf_l = float(np.trapezoid(Eemf_arr[mask_late], ts[mask_late]))
    f_emf_core_late_int = int_emf_l / (int_res_l + int_emf_l) if abs(int_res_l + int_emf_l) > 1e-30 else 0.0
    return dict(
        steps=res["steps"],
        elapsed_s=round(res["elapsed_s"], 2),
        delta_0=float(d0),
        delta_final=float(df),
        delta_max=float(d_max),
        broadening_ratio=float(df / d0),
        f_emf_core_int=float(f_emf_core_int),
        f_emf_core_late_int=float(f_emf_core_late_int),
        f_emf_peak=float(max(x["f_emf_energy"] for x in h)),
        f_emf_late=float(np.mean([x["f_emf_energy"] for x in late])),
        f_emf_core_peak=float(max(x["f_emf_core"] for x in h)),
        f_emf_core_late=float(np.mean([x["f_emf_core"] for x in late])),
        eta_eff_peak=float(max(x["eta_eff_ratio"] for x in h)),
        eta_eff_late=float(np.mean([x["eta_eff_ratio"] for x in late])),
        ek_pert_peak=float(max(x["ek_pert"] for x in h)),
        em_pert_peak=float(max(x["em_pert"] for x in h)),
        t_series=[float(x["t"]) for x in h],
        delta_series=[float(x["delta_rms"]) for x in h],
        f_emf_series=[float(x["f_emf_energy"]) for x in h],
        Eres_series=[float(x["Eres_core"]) for x in h],
        Eemf_series=[float(x["Eemf_core"]) for x in h],
    )


def main():
    t0 = time.time()
    out = {}
    snaps = {}

    S_a = 5000.0
    Pm = 1.0
    vz0 = 0.15
    dv_base = 5e-3
    Ly, Lz = 20.0, 16.0
    t_end = 180.0
    cfl = 0.65

    print("[1/4] Guide-field transition scan (Harris zeta=0, S_a=5000, vz0=0.15, 192x192)...", flush=True)
    bg_list = [0.0, 0.03, 0.06, 0.09, 0.11, 0.13, 0.15, 0.18, 0.25, 0.50, 0.75]
    bg_scan = []
    for bg in bg_list:
        N_use = 192 if bg <= 0.18 else 128
        res = run_2d_yz(
            Ny=N_use, Nz=N_use, Ly=Ly, Lz=Lz, S_a=S_a, Pm=Pm,
            b_g=bg, zeta=0.0, vz0=vz0, dv_amp=dv_base, t_end=t_end, cfl=cfl, diag_every=20
        )
        s = summarize_run(res)
        s.update(b_g=bg, N=N_use, zeta=0.0, vz0=vz0, S_a=S_a)
        bg_scan.append(s)
        print(f"  bg={bg:.3f} (N={N_use}, {s['elapsed_s']:.1f}s): delta={s['delta_final']:.3f} (x{s['broadening_ratio']:.2f}) | "
              f"f_EMF_pk={s['f_emf_peak']:.4f}, f_EMF_late={s['f_emf_late']:.4f} | eta_eff_pk={s['eta_eff_peak']:.2f}", flush=True)
        if bg in (0.0, 0.06, 0.15, 0.75):
            key = f"harris_bg{int(round(bg*100)):02d}"
            snaps[key + "_Bx"] = res["final_Bx"].astype(np.float32)
            snaps[key + "_om"] = res["final_om"].astype(np.float32)
            snaps[key + "_y"] = res["y"].astype(np.float32)
            snaps[key + "_z"] = res["z"].astype(np.float32)
    out["bg_transition_scan"] = bg_scan

    print("\n[2/4] Equilibrium comparison at b_g=0 (zeta=0.08, 0.18, 1.0)...", flush=True)
    zeta_scan = []
    for zeta in [0.08, 0.18, 1.0]:
        N_use = 128 if zeta >= 0.5 else 192
        res = run_2d_yz(
            Ny=N_use, Nz=N_use, Ly=Ly, Lz=Lz, S_a=S_a, Pm=Pm,
            b_g=0.0, zeta=zeta, vz0=vz0, dv_amp=dv_base, t_end=t_end, cfl=cfl, diag_every=20
        )
        s = summarize_run(res)
        s.update(b_g=0.0, zeta=zeta, N=N_use, vz0=vz0, S_a=S_a)
        zeta_scan.append(s)
        print(f"  zeta={zeta:.2f} (N={N_use}, {s['elapsed_s']:.1f}s): delta={s['delta_final']:.3f} (x{s['broadening_ratio']:.2f}) | "
              f"f_EMF_pk={s['f_emf_peak']:.4f} | eta_eff_pk={s['eta_eff_peak']:.2f}", flush=True)
        if zeta == 1.0:
            snaps["ff_bg00_Bx"] = res["final_Bx"].astype(np.float32)
            snaps["ff_bg00_om"] = res["final_om"].astype(np.float32)
            snaps["ff_bg00_y"] = res["y"].astype(np.float32)
            snaps["ff_bg00_z"] = res["z"].astype(np.float32)
    out["equilibrium_zeta_scan"] = zeta_scan

    print("\n[3/4] Initial-perturbation subcriticality scan at b_g=0.30 and b_g=0.50...", flush=True)
    subcrit_scan = []
    for bg in [0.30, 0.50]:
        for dv in [1e-3, 0.05, 0.12, 0.25, 0.45]:
            res = run_2d_yz(
                Ny=128, Nz=128, Ly=Ly, Lz=Lz, S_a=S_a, Pm=Pm,
                b_g=bg, zeta=0.0, vz0=vz0, dv_amp=dv, t_end=80.0, cfl=cfl, diag_every=15
            )
            s = summarize_run(res)
            s.update(b_g=bg, dv_amp=dv, N=128, S_a=S_a)
            subcrit_scan.append(s)
            print(f"  bg={bg:.2f}, dv={dv:.3f} ({s['elapsed_s']:.1f}s): delta={s['delta_final']:.3f} (x{s['broadening_ratio']:.2f}) | "
                  f"f_EMF_pk={s['f_emf_peak']:.4f} | eta_eff_pk={s['eta_eff_peak']:.2f}", flush=True)
    out["subcritical_dv_scan"] = subcrit_scan

    print("\n[4/4] 4-level grid convergence study (N = 96, 128, 192, 256) at b_g=0.00...", flush=True)
    conv_scan = []
    for N in [96, 128, 192, 256]:
        res = run_2d_yz(
            Ny=N, Nz=N, Ly=Ly, Lz=Lz, S_a=S_a, Pm=Pm,
            b_g=0.0, zeta=0.0, vz0=vz0, dv_amp=dv_base, t_end=t_end, cfl=cfl, diag_every=25
        )
        s = summarize_run(res)
        s.update(N=N, b_g=0.0, S_a=S_a)
        conv_scan.append(s)
        print(f"  Conv N={N:3d} ({s['elapsed_s']:.1f}s): delta_f={s['delta_final']:.5f} (x{s['broadening_ratio']:.4f}) | "
              f"f_EMF_pk={s['f_emf_peak']:.5f} | eta_eff_pk={s['eta_eff_peak']:.3f}", flush=True)
    out["grid_convergence"] = conv_scan
    out["elapsed_s"] = round(time.time() - t0, 2)

    os.makedirs(DATA_DIR, exist_ok=True)
    with open(os.path.join(DATA_DIR, "nonlinear_2d_yz.json"), "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(DATA_DIR, "yz_snapshots.npz"), **snaps)
    print(f"\nSaved nonlinear_2d_yz.json & yz_snapshots.npz in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
