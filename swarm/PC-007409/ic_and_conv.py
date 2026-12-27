"""Initial-condition independence and numerical convergence (dx, dt, L, dealias, thresh) suite."""
import sys, json
import numpy as np
import os
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from measure_ss import run_steady_state


def make_ic(kind, N, L, D22, Dt, phi_bar, seed=0):
    rng = np.random.default_rng(seed)
    dx = L / N
    xs = (np.arange(N) + 0.5) * dx
    ys = (np.arange(N) + 0.5) * dx
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    amp = 0.95
    f_est = (phi_bar + amp) / (2.0 * amp)

    def add_drop(m, x0, y0, R):
        ddx = ((X - x0 + 0.5 * L) % L) - 0.5 * L
        ddy = ((Y - y0 + 0.5 * L) % L) - 0.5 * L
        r = np.hypot(ddx, ddy)
        return np.maximum(m, 0.5 * (1.0 + np.tanh((R - r) / 1.4)))

    psi_extra = np.zeros((N, N))
    if kind == "spinodal":
        phi = phi_bar + 0.1 * rng.uniform(-1.0, 1.0, (N, N))
        psi = 0.1 * rng.uniform(-1.0, 1.0, (N, N))
        phi -= (phi.mean() - phi_bar)
        psi -= psi.mean()
        return phi, psi
    elif kind == "single_drop":
        R = np.sqrt(f_est * L * L / np.pi)
        m = add_drop(np.zeros((N, N)), 0.5 * L, 0.5 * L, R)
        psi_extra = 0.03 * rng.uniform(-1.0, 1.0, (N, N))
    elif kind == "slab":
        w = f_est * L
        ddx = np.abs(((X - 0.5 * L + 0.5 * L) % L) - 0.5 * L)
        m = 0.5 * (1.0 + np.tanh((0.5 * w - ddx) / 1.4))
        m += 0.02 * rng.uniform(-1.0, 1.0, (N, N))
        psi_extra = 0.15 * np.sin(2.0 * np.pi * X / L) + 0.03 * rng.uniform(-1.0, 1.0, (N, N))
    elif kind == "lattice_small":
        # 6x6 = 36 small circular droplets
        k = 6
        R = np.sqrt(f_est * L * L / (k * k * np.pi))
        m = np.zeros((N, N))
        for i in range(k):
            for j in range(k):
                jx, jy = rng.uniform(-1.5, 1.5, 2)
                m = add_drop(m, (i + 0.5) * L / k + jx, (j + 0.5) * L / k + jy, R)
        psi_extra = 0.05 * rng.uniform(-1.0, 1.0, (N, N))
    elif kind == "lattice_large":
        # 3x3 = 9 large droplets
        k = 3
        R = np.sqrt(f_est * L * L / (k * k * np.pi))
        m = np.zeros((N, N))
        for i in range(k):
            for j in range(k):
                jx, jy = rng.uniform(-2.0, 2.0, 2)
                m = add_drop(m, (i + 0.5) * L / k + jx, (j + 0.5) * L / k + jy, R)
        psi_extra = 0.05 * rng.uniform(-1.0, 1.0, (N, N))
    elif kind == "lattice_aligned":
        # 6x6 = 36 droplets ALL kicked along +x (test flocking crystal multistability!)
        k = 6
        R = np.sqrt(f_est * L * L / (k * k * np.pi))
        m = np.zeros((N, N))
        for i in range(k):
            for j in range(k):
                x0 = (i + 0.5) * L / k
                y0 = (j + 0.5) * L / k
                m = add_drop(m, x0, y0, R)
                ddx = ((X - x0 + 0.5 * L) % L) - 0.5 * L
                ddy = ((Y - y0 + 0.5 * L) % L) - 0.5 * L
                r = np.hypot(ddx, ddy)
                psi_extra += -0.3 * ddx / max(R, 1.0) * np.exp(-0.5 * (r / (1.4 * R)) ** 2)
        psi_extra += 0.01 * rng.uniform(-1.0, 1.0, (N, N))
    elif kind == "counter_bands":
        # Two vertical bands with opposite initial dipole kicks (+x vs -x) to test P_pol=0 vs flocking!
        w = 0.5 * f_est * L
        d1 = np.abs(((X - 0.25 * L + 0.5 * L) % L) - 0.5 * L)
        d2 = np.abs(((X - 0.75 * L + 0.5 * L) % L) - 0.5 * L)
        m = np.maximum(0.5 * (1.0 + np.tanh((0.5 * w - d1) / 1.4)),
                       0.5 * (1.0 + np.tanh((0.5 * w - d2) / 1.4)))
        m += 0.02 * rng.uniform(-1.0, 1.0, (N, N))
        # Opposite x-gradients + small y modulation to seed breakup
        psi_extra = 0.25 * np.sin(4.0 * np.pi * X / L) * np.sign(0.5 * L - X) + 0.05 * np.sin(2.0 * np.pi * Y / L)
        psi_extra += 0.03 * rng.uniform(-1.0, 1.0, (N, N))
    elif kind == "bimodal":
        # 4 big droplets + 16 small droplets (ratio of areas 4:1)
        A_tot = f_est * L * L
        # 4 big take 64% of area, 16 small take 36%
        Rb = np.sqrt(0.64 * A_tot / (4 * np.pi))
        Rs = np.sqrt(0.36 * A_tot / (16 * np.pi))
        m = np.zeros((N, N))
        for i in range(2):
            for j in range(2):
                m = add_drop(m, (i + 0.25) * L / 2.0, (j + 0.25) * L / 2.0, Rb)
        for i in range(4):
            for j in range(4):
                m = add_drop(m, (i + 0.72) * L / 4.0, (j + 0.72) * L / 4.0, Rs)
        psi_extra = 0.05 * rng.uniform(-1.0, 1.0, (N, N))
    else:
        raise ValueError(kind)

    phi = amp * (2.0 * m - 1.0)
    phi += 0.01 * rng.uniform(-1.0, 1.0, (N, N))
    phi -= (phi.mean() - phi_bar)
    psi = (Dt / D22) * phi + psi_extra
    psi -= psi.mean()
    return phi, psi


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "ic_chaotic":
        # Anchor chaotic state: D22=0.10, Dt=-0.25, phi_bar=-0.50, L=288, N=192
        L, N, D22, Dt, pbar = 288.0, 192, 0.10, -0.25, -0.50
        for kind in ["single_drop", "slab", "lattice_small", "lattice_large", "lattice_aligned", "counter_bands", "bimodal"]:
            p0, q0 = make_ic(kind, N, L, D22, Dt, pbar, seed=10)
            run_steady_state(f"ic_D25_{kind}", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                             dt=0.4, dt_frame=40.0, ic=kind, phi0_custom=p0, psi0_custom=q0)
    elif mode == "ic_lattice":
        # Contrast: weakly nonreciprocal lattice regime D22=0.10, Dt=-0.16, phi_bar=-0.50, L=192, N=128
        L, N, D22, Dt, pbar = 192.0, 128, 0.10, -0.16, -0.50
        for kind in ["spinodal", "single_drop", "slab", "lattice_aligned", "lattice_large"]:
            p0, q0 = make_ic(kind, N, L, D22, Dt, pbar, seed=20)
            run_steady_state(f"ic_D16_{kind}", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                             dt=0.4, dt_frame=100.0, ic=kind, phi0_custom=p0, psi0_custom=q0)
    elif mode == "conv":
        # Convergence in dx, dt, dealias, and L around anchor D22=0.10, Dt=-0.25, phi_bar=-0.50
        D22, Dt, pbar = 0.10, -0.25, -0.50
        # dx convergence at L=288
        run_steady_state("conv_dx200_L288", 288.0, 144, D22, Dt, pbar, 15000.0, 20000.0, 0.4, 40.0, seed=1)
        run_steady_state("conv_dx100_L288", 288.0, 288, D22, Dt, pbar, 15000.0, 15000.0, 0.2, 40.0, seed=1)
        # dt convergence at L=288, N=192 (dx=1.5)
        run_steady_state("conv_dt080_L288", 288.0, 192, D22, Dt, pbar, 15000.0, 15000.0, 0.8, 40.0, seed=1)
        run_steady_state("conv_dt020_L288", 288.0, 192, D22, Dt, pbar, 15000.0, 15000.0, 0.2, 40.0, seed=1)
        # dealias=1/2 exact cubic dealiasing check
        run_steady_state("conv_dealias12_L288", 288.0, 192, D22, Dt, pbar, 15000.0, 15000.0, 0.4, 40.0, seed=1, dealias="1/2")
    elif mode == "conv_L":
        # Finite-size convergence L = 144, 192, 288, 384, 480 at fixed dx=1.5, dt=0.4!
        D22, Dt, pbar = 0.10, -0.25, -0.50
        for L, N, Tm in [(144.0, 96, 20000.0), (192.0, 128, 20000.0), (384.0, 256, 20000.0), (480.0, 320, 20000.0)]:
            run_steady_state(f"conv_L{int(L)}", L, N, D22, Dt, pbar, 15000.0, Tm, 0.4, 40.0, seed=0)
