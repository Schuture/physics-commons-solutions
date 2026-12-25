#!/usr/bin/env python3
"""Exact quantum Tonks-Girardeau (c = inf) evolution via dual free fermions (FFT split-step)
compared directly with exact collisionless Liouville (Euler GHD) backward characteristics!

Hamiltonian (hbar=1, 2m=1): h = -d_x^2 + V0 cos(2 pi x / ell), periodic on [-ell/2, ell/2).
We construct the exact initial one-body density matrix rho_1(x, x', 0) = int (dlam / 2pi) n0(lam) exp(i lam (x - x'))
on a periodic box of length ell (quantized momenta k_j = 2 pi j / ell), weighted by n0(k_j).
Because h is single-particle, each Bloch/plane-wave orbital psi_j(x, 0) = ell^{-1/2} exp(i k_j x)
evolves independently via Strang FFT split-step!
The exact rapidity distribution (dual free-fermion momentum distribution) is:
  rho_hat_Q(k_m, t) = (1 / ell) sum_j n0(k_j) |<k_m | U(t) | k_j>|^2.
Note: at finite ell, quantum Moyal terms (hbar^2 V''' d_lam^3 W / 24 + ...) produce genuine
non-hydrodynamic deviations from exact collisionless Euler GHD!
"""
import numpy as np


def evolve_tg_quantum(ell, V0, lam_B=1.0, sig=0.1, A=0.7, tau_list=(0.0, 1.0, 2.0, 4.0),
                      dx_target=0.1, dt_tau=0.005):
    # Grid size N (power of 2 for fast FFT)
    N = int(2 ** np.ceil(np.log2(ell / dx_target)))
    dx = ell / N
    x = np.linspace(-0.5 * ell, 0.5 * ell, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)  # ordered FFT frequencies
    dk = 2.0 * np.pi / ell
    V = V0 * np.cos(2.0 * np.pi * x / ell)

    # Initial occupied orbitals (where n0(k) > 1e-10)
    n0 = A * (np.exp(-0.5 * ((k - lam_B) / sig) ** 2) + np.exp(-0.5 * ((k + lam_B) / sig) ** 2))
    idx_occ = np.where(n0 > 1e-10)[0]
    w_occ = n0[idx_occ]  # weights; total N_particles = sum(w_occ)
    N_part = float(np.sum(w_occ))
    # Initialize psi matrix of shape (len(idx_occ), N)
    psi = np.exp(1j * k[idx_occ, None] * x[None, :]) / np.sqrt(N)  # discrete norm sum|psi|^2 = 1

    t_Eul = ell / (2.0 * lam_B)
    dt = dt_tau * t_Eul
    expV_half = np.exp(-0.5j * V * dt)
    expK = np.exp(-1j * (k ** 2) * dt)

    results = {}
    tau_sorted = sorted(tau_list)
    cur_step = 0
    k_shift = np.fft.fftshift(k)

    def measure(tau_val):
        psik = np.fft.fft(psi, axis=1) / np.sqrt(N)  # normalized sum |psik|^2 = 1
        # rho_hat(k_m) = (1 / ell) * sum_j w_j |psik_{j,m}|^2, so int rho_hat dk = N_part / ell = bar_rho
        # Return normalized to unit integral for direct comparison with Liouville!
        prob_k = (w_occ[:, None] * (np.abs(psik) ** 2)).sum(axis=0)  # sum over m = N_part
        rho_hat_k = prob_k / (ell * dk)  # wait: sum_m rho_hat_k * dk = N_part / ell = bar_rho!
        # Normalize to unit integral:
        rhat_norm = prob_k / (N_part * dk)
        return np.fft.fftshift(rhat_norm)

    for tv in tau_sorted:
        target_step = int(round(tv / dt_tau))
        while cur_step < target_step:
            psi *= expV_half[None, :]
            psi = np.fft.fft(psi, axis=1)
            psi *= expK[None, :]
            psi = np.fft.ifft(psi, axis=1)
            psi *= expV_half[None, :]
            cur_step += 1
        results[tv] = measure(tv)

    return k_shift, results, N, len(idx_occ), N_part / ell


if __name__ == "__main__":
    import time
    for ell in [20.0, 80.0, 320.0]:
        t0 = time.time()
        k, res, N, M, rho_bar = evolve_tg_quantum(ell, V0=1.0, sig=0.1, dx_target=0.2,
                                                  tau_list=(0.0, 1.0, 2.0), dt_tau=0.005)
        dk = k[1] - k[0]
        print(f"ell={ell:5.1f} N={N:4d} M_orb={M:3d} rho_bar={rho_bar:.5f} dk={dk:.4f} ({time.time()-t0:.2f}s)")
        for tv, rhat in res.items():
            F = np.abs(np.fft.rfft(rhat)) * dk / (2 * np.pi)
            kf = 2 * np.pi * np.fft.rfftfreq(len(k), d=dk)
            vals = [f"{np.max(F[(kf>=kv*0.85)&(kf<=kv*1.15)]):.2e}" for kv in [10, 20, 40, 80] if ((kf>=kv*0.85)&(kf<=kv*1.15)).any()]
            print(f"  tau={tv:.1f} norm={np.sum(rhat)*dk:.5f} max|F|(10,20,40,80)={','.join(vals)}")
