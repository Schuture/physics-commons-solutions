#!/usr/bin/env python3
"""
Convergence & ablation suite for PC-007011:
1. FastPM grid/timestep convergence:
   Compare P(k), B_eq(k,k,k), B_sq(kL, k, k), and cross-correlation r(k)
   across (Np=Nm, n_steps) = (64, 10), (96, 10), (96, 20), (128, 10)
   on identical initial white-noise modes (k <= 0.195 h/Mpc).
2. Covariance sample-size & triangle-binning convergence for P+B:
   From saved pb_arrays_{shape}.npz and direct re-binning check.
3. Sensitivity ablations (documented from saved arrays & quick runs):
   - Prior on b_phi (universality fixed vs sigma(b_phi) = 0.5, 1.0, 2.0)
   - Number density nbar = 1e-4 (Quijote-PNG halo-like, 2603.20855) vs 3e-4 vs 1e-3
   - Fixed vs free P_eps
   - Full covariance (incl. Sigma_PB) vs block-diagonal (no Sigma_PB) vs Gaussian cov

Usage:
  OMP_NUM_THREADS=1 python3 run_convergence.py
"""
import json
import math
import os
import time
import numpy as np

from sim_fastpm import Cosmology, make_kgrid, run_fastpm, measure_pk, measure_bispectrum_shell
from field_model import ForwardModel2LPT
from run_pb_analysis import build_bispectrum_setup


def downsample_k(dk_big, N_small):
    h = N_small // 2
    out = np.zeros((N_small, N_small, h + 1), dtype=np.complex128)
    out[:h, :h, :h + 1] = dk_big[:h, :h, :h + 1]
    out[-h:, :h, :h + 1] = dk_big[-h:, :h, :h + 1]
    out[:h, -h:, :h + 1] = dk_big[:h, -h:, :h + 1]
    out[-h:, -h:, :h + 1] = dk_big[-h:, -h:, :h + 1]
    return out * (N_small / dk_big.shape[0])**3


def run_fastpm_convergence(out_path="fastpm_convergence.json"):
    cosmo = Cosmology()
    L = 1000.0; z = 0.5; k_ic = 0.195; N_g = 64
    D_z, _ = cosmo.D_and_f(z)
    k_edges = np.array([0.005, 0.04, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20])
    b_edges = np.array([0.005, 0.03, 0.06, 0.10, 0.14, 0.18])
    b_setup = build_bispectrum_setup(N_g, L, b_edges)
    # Track 3 representative triangles: squeezed (0,3,3), equil-mid (2,2,2), equil-high (4,4,4)
    track_tris = [(0, 3, 3), (2, 2, 2), (4, 4, 4)]
    track_idx = [b_setup["tris"].index(t) for t in track_tris]

    k1, kr, _, kmag_g = make_kgrid(N_g, L)
    dx = L / N_g
    wx = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wy = np.sinc(k1 * dx / (2.0 * np.pi))**3
    wz = np.sinc(kr * dx / (2.0 * np.pi))**3
    W = wx[:, None, None] * wy[None, :, None] * wz[None, None, :]
    deconv_g = np.where(W > 0.1, 1.0 / W, 0.0)

    configs = [
        ("PM64_s10", 64, 10),
        ("PM96_s10", 96, 10),
        ("PM96_s20", 96, 20),
        ("PM128_s10", 128, 10),
    ]
    n_seeds = 4
    pk_acc = {name: np.zeros(len(k_edges) - 1) for name, _, _ in configs}
    r_acc = {name: np.zeros(len(k_edges) - 1) for name, _, _ in configs}
    B_acc = {name: np.zeros(len(track_tris)) for name, _, _ in configs}
    dt_acc = {name: 0.0 for name, _, _ in configs}
    pk_ref_lin = np.zeros(len(k_edges) - 1)

    _, _, _, kmag_128 = make_kgrid(128, L)
    ic_128 = (kmag_128 > 0) & (kmag_128 <= k_ic)
    Pphi_128 = np.where(ic_128, cosmo.P_phi(kmag_128), 0.0)
    M0_128 = np.where(ic_128, cosmo.M_transfer(kmag_128, 0.0), 0.0)
    amp_128 = np.sqrt(Pphi_128 * (128**3 / L**3))

    from sim_fastpm import tsc_deposit_3d
    for s in range(n_seeds):
        w128 = np.fft.rfftn(np.random.default_rng(300 + s).standard_normal((128, 128, 128)))
        d1_128 = M0_128 * amp_128 * w128
        d1_64 = downsample_k(d1_128, 64)
        d1_96 = downsample_k(d1_128, 96)
        d1_map = {64: d1_64, 96: d1_96, 128: d1_128}

        km, pk_l, _ = measure_pk(d1_64 * D_z, N_g, L, k_edges)
        pk_ref_lin += pk_l

        # Compute PM fields and keep PM128 as cross-correlation reference
        d_out = {}
        for name, Np, ns in configs:
            t0 = time.time()
            px, py, pz, _, _, _ = run_fastpm(d1_map[Np], Np=Np, Nm=Np, L=L, cosmo=cosmo,
                                             z_in=29.0, z_out=z, n_steps=ns)
            dt_acc[name] += time.time() - t0
            rho = tsc_deposit_3d(px, py, pz, np.empty(0), N_g, L, False)
            d = rho / ((Np**3) / (N_g**3)) - 1.0
            dk = np.fft.rfftn(d) * deconv_g
            dk[0, 0, 0] = 0.0
            d_out[name] = dk
            _, pk_m, _ = measure_pk(dk, N_g, L, k_edges)
            pk_acc[name] += pk_m
            # Bispectrum on tracked triangles
            d_sh = [np.fft.irfftn(np.where(m, dk, 0.0), s=(N_g, N_g, N_g), axes=(0, 1, 2))
                    for m in b_setup["masks"]]
            for ti, idx in enumerate(track_idx):
                i, j, l = b_setup["tris"][idx]
                B_acc[name][ti] += (L**6 / N_g**9) * float(np.sum(d_sh[i] * d_sh[j] * d_sh[l])) / b_setup["ntri_scaled"][idx]

        # Cross-correlation r(k) against PM128_s10
        dref = d_out["PM128_s10"]
        for name, _, _ in configs:
            dk = d_out[name]
            for b in range(len(k_edges) - 1):
                m = (kmag_g >= k_edges[b]) & (kmag_g < k_edges[b + 1])
                c = float(np.sum(dk[m].real * dref[m].real + dk[m].imag * dref[m].imag))
                n1 = float(np.sum(dk[m].real**2 + dk[m].imag**2))
                n2 = float(np.sum(dref[m].real**2 + dref[m].imag**2))
                r_acc[name][b] += c / math.sqrt(max(n1 * n2, 1e-30))

    ref_pk = pk_acc["PM128_s10"] / n_seeds
    ref_B = B_acc["PM128_s10"] / n_seeds
    out = {
        "n_seeds": n_seeds, "L": L, "z": z, "k_ic": k_ic,
        "k_centers": [float(v) for v in km],
        "track_tris": [
            {"indices": list(t), "k_centers": [float(b_setup["k_centers"][i]) for i in t]}
            for t in track_tris
        ],
        "configs": {},
    }
    print("=== FastPM Grid & Timestep Convergence (vs PM128_s10 reference) ===")
    for name, Np, ns in configs:
        pk_m = pk_acc[name] / n_seeds
        B_m = B_acc[name] / n_seeds
        r_m = r_acc[name] / n_seeds
        rel_pk = (pk_m / ref_pk - 1.0)
        rel_B = (B_m / ref_B - 1.0)
        out["configs"][name] = {
            "Np": Np, "n_steps": ns, "avg_runtime_s": dt_acc[name] / n_seeds,
            "P_over_P128": [float(v) for v in (pk_m / ref_pk)],
            "r_vs_128": [float(v) for v in r_m],
            "B_over_B128": [float(v) for v in (B_m / ref_B)],
        }
        print(f"  {name:10s} ({dt_acc[name]/n_seeds:.2f}s/box): "
              f"P/P128={np.round(pk_m/ref_pk, 4)} | "
              f"r={np.round(r_m, 4)} | "
              f"B/B128={np.round(B_m/ref_B, 4)}")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_fastpm_convergence()
