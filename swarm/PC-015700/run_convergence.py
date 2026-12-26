#!/usr/bin/env python3
"""
Clean, NaN-free resolution and timestep convergence tables (Suite C2) for BOTH:
  (1) Turbulent spontaneous VSHF (A4_sin_NL: kf=6, N=31.62, eps=8.0, rm=0.1, nu=1e-3, t_end=25, avg=[15,25])
      - Spatial: Nx = 64, 96, 128, 192 at fixed dt = 0.0025 (plus max CFL recorded)
      - Temporal: dt = 0.01, 0.005, 0.0025, 0.00125 at fixed Nx = 96
  (2) Scale-separated critical-layer VSHF (B7_critlayer_NL: kf=8, m_U=1, N=40, eps=1.0, U_init=6.0, nu=5e-4, t_end=20, avg=[10,20])
      - Spatial: Nx = 64, 96, 128, 192 at fixed dt = 0.0025
      - Temporal: dt = 0.005, 0.0025, 0.00125 at fixed Nx = 128
  (3) Deterministic (zero-noise) decay/transfer test from a fixed IC to isolate pure discretization error
      from stochastic realization variance! (Nx = 64, 96, 128, 192; dt = 0.005, 0.0025, 0.00125)
"""
import json
import os
import time
import numpy as np
from dns_2d_boussinesq import Boussinesq2D, make_wave_forcing
from run_dns_experiments import run_case


def run_deterministic_conv():
    """Zero-noise deterministic nonlinear evolution from fixed smooth IC (shear + single-sign waves)."""
    rows = []
    def init_sim(Nx, dt):
        sim = Boussinesq2D(Nx=Nx, Nz=Nx, N=40.0, r=1.0, rm=0.05, nu=1e-3, mode="NL")
        ap = np.zeros_like(sim.zeta)
        am = np.zeros_like(sim.zeta)
        # Fixed smooth wave modes at |k| <= 9 (present on all grids Nx >= 32!)
        ap[3, 6] = 0.25 + 0.1j
        ap[-4, 5] = -0.2 + 0.15j
        ap[6, 3] = 0.18 - 0.12j
        ap[-2, 7] = 0.12 + 0.08j
        U_hat = np.zeros(Nx, dtype=complex)
        U_hat[1] = 2.0
        U_hat[-1] = 2.0
        sim.set_wave_amplitudes(ap, am, U_hat=U_hat)
        return sim

    t_end = 4.0
    for Nx, dt in [(64, 0.0025), (96, 0.0025), (128, 0.0025), (192, 0.0025),
                   (96, 0.01), (96, 0.005), (96, 0.00125)]:
        t0 = time.perf_counter()
        sim = init_sim(Nx, dt)
        nsteps = int(round(t_end / dt))
        for _ in range(nsteps):
            sim.step_ifrk4(dt, forcing=None)
        d = sim.diagnostics()
        b = sim.compute_budgets()
        el = time.perf_counter() - t0
        row = {
            "Nx": Nx, "dt": dt, "elapsed_s": float(el),
            "E_U": d["E_U"], "E_plus": d["E_plus"], "E_minus": d["E_minus"],
            "P_plus": d["P_plus"], "P_minus": d["P_minus"],
            "abs_Pm_over_Pp": float(abs(d["P_minus"]) / d["P_plus"]),
            "T_w2U_same": b["channels"]["WWS_same_U"]["dEU"],
            "T_w2U_opp": b["channels"]["WWS_opp_U"]["dEU"],
            "dPp_WWW_mixed": b["channels"]["WWW_mixed"]["dPp"],
            "dPp_WWS_opp_U": b["channels"]["WWS_opp_U"]["dPp"],
            "max_res": float(max(b["dPp_residual"], b["dPm_residual"], b["dEU_residual"])),
        }
        rows.append(row)
        print(f"[DET N={Nx:3d} dt={dt:.4f}] {el:5.1f}s | EU={row['E_U']:.8f} Ep={row['E_plus']:.8f} "
              f"|Pm|/Pp={row['abs_Pm_over_Pp']:.8e} | T_s={row['T_w2U_same']:+.8f} WWWm={row['dPp_WWW_mixed']:+.8e}")
    return rows


def main():
    out = {}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_convergence.json")

    def save_now():
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print("=== (C0) Deterministic Zero-Noise Nonlinear Convergence (t=4.0, nu=1e-3, N=40, U=4 cos z) ===")
    out["deterministic"] = run_deterministic_conv()
    save_now()

    print("\n=== (C1) Scale-Separated Critical-Layer VSHF (B7_critlayer_NL, t_end=20, avg=[10,20]) ===")
    rm_ov_b7 = {1: 0.02, 2: 0.5, 3: 1.0, 4: 1.0}
    c1 = []
    for Nx_c, dt_c in [(64, 0.0025), (96, 0.0025), (128, 0.0025), (192, 0.0025),
                       (128, 0.005), (128, 0.00125)]:
        r = run_case(f"C1_B7_N{Nx_c}_dt{dt_c}", Nx=Nx_c, N=40.0, kf=8.0, dk=1.0, eps=1.0,
                     forcing_type="single_sign", mode="NL", r=1.0, rm=0.5, nu=5e-4,
                     dt=dt_c, t_end=20.0, t_avg_start=10.0, seed=7,
                     U_init_amp=6.0, U_init_m=1, rm_mode_overrides=rm_ov_b7,
                     sample_every=int(round(0.2 / dt_c)))
        c1.append(r)
    out["B7_critlayer"] = c1
    save_now()

    print("\n=== (C2) Turbulent Spontaneous VSHF (A4_sin_NL, t_end=25, avg=[15,25]) ===")
    c2 = []
    for Nx_c, dt_c in [(64, 0.0025), (96, 0.0025), (128, 0.0025), (192, 0.0025),
                       (96, 0.01), (96, 0.005), (96, 0.00125)]:
        r = run_case(f"C2_A4_N{Nx_c}_dt{dt_c}", Nx=Nx_c, N=31.6227766, kf=6.0, dk=1.0, eps=8.0,
                     forcing_type="single_sign", mode="NL", r=1.0, rm=0.1, nu=1e-3,
                     dt=dt_c, t_end=25.0, t_avg_start=15.0, seed=42,
                     sample_every=int(round(0.2 / dt_c)))
        c2.append(r)
    out["A4_spontaneous"] = c2
    save_now()

    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
