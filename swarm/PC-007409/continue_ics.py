"""Batch 6:
1. Continue single_drop (+30k), slab (+30k), counter_bands (+25k), and lattice_aligned (+35k)
   from saved phi_final/psi_final states at t=30,000 to test asymptotic relaxation vs metastability.
2. Perturb the saved 36-droplet aligned lattice (ic_D25_lattice_aligned at t=30,000) with 10%
   uniform noise (ic_D25_lat6_kick10) to check whether a perturbed 36-droplet lattice also
   reorganizes into a drifting ~20-droplet ordered state.
   (Note: direct 10% noise kicks on the reorganized ~20-droplet state ic_D25_lattice_aligned_c2
   and extended +60k..+90k continuations are implemented in crystal_kick_test.py.)
3. Test 5x5=25, 7x7=49, and 8x8=64 aligned traveling lattices at D22=0.10, Dt=-0.25, L=288.
4. Also test phi_bar = -0.42 and -0.35 and D22=0.05, Dt=-0.125, L=576 sharp-interface scaling.
"""
import sys, json
import numpy as np
import os
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from measure_ss import run_steady_state


def load_state(label, run_dir="runs"):
    d = np.load(os.path.join(run_dir, f"{label}.npz"))
    return d["phi_final"].astype(np.float64), d["psi_final"].astype(np.float64)


def make_aligned_lattice(k, N, L, D22, Dt, phi_bar, noise=0.02, seed=42):
    rng = np.random.default_rng(seed)
    dx = L / N
    xs = (np.arange(N) + 0.5) * dx
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    amp = 0.95
    f_est = (phi_bar + amp) / (2.0 * amp)
    R = np.sqrt(f_est * L * L / (k * k * np.pi))
    m = np.zeros((N, N))
    psi_extra = np.zeros((N, N))
    for i in range(k):
        for j in range(k):
            x0 = (i + 0.5) * L / k
            y0 = (j + 0.5) * L / k
            ddx = ((X - x0 + 0.5 * L) % L) - 0.5 * L
            ddy = ((Y - y0 + 0.5 * L) % L) - 0.5 * L
            r = np.hypot(ddx, ddy)
            m = np.maximum(m, 0.5 * (1.0 + np.tanh((R - r) / 1.4)))
            psi_extra += -0.3 * ddx / max(R, 1.0) * np.exp(-0.5 * (r / (1.4 * R)) ** 2)
    phi = amp * (2.0 * m - 1.0) + noise * rng.uniform(-1.0, 1.0, (N, N))
    phi -= (phi.mean() - phi_bar)
    psi = (Dt / D22) * phi + psi_extra + noise * rng.uniform(-1.0, 1.0, (N, N))
    psi -= psi.mean()
    return phi, psi


if __name__ == "__main__":
    mode = sys.argv[1]
    L, N, D22, Dt, pbar = 288.0, 192, 0.10, -0.25, -0.50
    if mode == "cont":
        for lb, Tb, Tm in [
            ("ic_D25_single_drop", 15000.0, 15000.0),
            ("ic_D25_slab", 15000.0, 15000.0),
            ("ic_D25_counter_bands", 10000.0, 15000.0),
            ("ic_D25_lattice_aligned", 15000.0, 20000.0),
        ]:
            p0, q0 = load_state(lb)
            run_steady_state(f"{lb}_c2", L, N, D22, Dt, pbar, T_burn=Tb, T_meas=Tm,
                             dt=0.4, dt_frame=40.0, ic=f"{lb}_cont", phi0_custom=p0, psi0_custom=q0)
        # 10% uniform noise perturbation of the saved 36-droplet aligned lattice (t=30,000),
        # NOT of the reorganized ~20-droplet state ic_D25_lattice_aligned_c2 (see crystal_kick_test.py).
        p0, q0 = load_state("ic_D25_lattice_aligned")
        rng = np.random.default_rng(77)
        p0 = p0 + 0.10 * rng.uniform(-1.0, 1.0, p0.shape)
        q0 = q0 + 0.10 * rng.uniform(-1.0, 1.0, q0.shape)
        run_steady_state("ic_D25_lat6_kick10", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                         dt=0.4, dt_frame=40.0, ic="lat6_kick0.10", phi0_custom=p0, psi0_custom=q0)
    elif mode == "lat_band":
        # Check whether 5x5, 7x7, 8x8 aligned lattices also survive (continuous band of 2D crystal states!)
        for k in [5, 7, 8]:
            p0, q0 = make_aligned_lattice(k, N, L, D22, Dt, pbar, noise=0.01, seed=100 + k)
            run_steady_state(f"ic_D25_lat{k}_aligned", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                             dt=0.4, dt_frame=40.0, ic=f"lat{k}_aligned", phi0_custom=p0, psi0_custom=q0)
    elif mode == "pbar_and_si":
        # Area-fraction sweep at D22=0.10, Dt=-0.25 (plus phi_bar=-0.55 check!)
        for pb_v in [-0.42, -0.35]:
            run_steady_state(f"ss_D10_Dt25_p{int(abs(pb_v)*100)}", 288.0, 192, 0.10, -0.25, pb_v,
                             T_burn=15000.0, T_meas=20000.0, dt=0.4, dt_frame=30.0, seed=0)
        # Sharp-interface scaling check: D22=0.05, Dt=-0.125 (theta=-6.25, EXACT match to D22=0.10, Dt=-0.25!)
        # L=576 is exact 2x of L=288! N=288 -> dx=2.0 (check conv_dx200!)
        run_steady_state("si_D05_Dt125_p50_L576", 576.0, 288, 0.05, -0.125, -0.50,
                         T_burn=40000.0, T_meas=40000.0, dt=0.5, dt_frame=80.0, seed=0)
