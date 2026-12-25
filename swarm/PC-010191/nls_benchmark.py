#!/usr/bin/env python3
"""Microscopic classical field (NLS / Gross-Pitaevskii) benchmark for the weakly interacting
quantum Lieb-Liniger gas (gamma = c / n_bar << 1, hbar = 1, 2m = 1):
    i d_t psi = (-d_x^2 + 2 c |psi|^2 + V(x)) psi.
We prepare a smooth stochastic Bragg-split state with homogeneous density n_bar and
momentum distribution matching two Gaussians at +-lam_B with width sig_lam (note: at weak
coupling gamma << 1 and lam_B^2 >> c * n_bar, the momentum distribution |psi_k|^2 approximates
the rapidity distribution rho_hat(lam) up to O(gamma) corrections!).
WAIT: check carefully! A coherent single realization of random phases with |psi_k|^2 = g(k)
gives a Gaussian random field whose ensemble average has density n_bar and momentum density g(k).
Evolving an ensemble of M realizations via Strang FFT split-step and averaging |psi_k(t)|^2
gives a true microscopic 1D Bose-field simulation (exact TWA / classical-field limit with ALL
dispersion, interference, and beyond-hydrodynamic gradient terms!).
"""
import numpy as np


def run_nls_ensemble(ell=80.0, V0=1.0, c=0.05, n_bar=1.0, lam_B=1.0, sig=0.1,
                     N=1024, M=64, tau_list=(0.0, 0.5, 1.0, 2.0, 3.0), dt_tau=0.002,
                     seed=42, trap="cosine", V_harm=0.0):
    rng = np.random.default_rng(seed)
    dx = ell / N
    x = np.linspace(-0.5 * ell, 0.5 * ell, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    dk = 2.0 * np.pi / ell
    if trap == "cosine":
        V = V0 * np.cos(2.0 * np.pi * x / ell)
    else:
        V = V_harm * (x ** 2)

    # Target momentum spectrum g(k) normalized so sum_k g(k) = N * n_bar (total atoms)
    g = np.exp(-0.5 * ((k - lam_B) / sig) ** 2) + np.exp(-0.5 * ((k + lam_B) / sig) ** 2)
    g *= (n_bar * N) / np.sum(g)
    # Also ensure real-space initial density fluctuations match incoherent Bragg-split gas
    # Each realization: psi_k = sqrt(g(k)) * exp(i * phi_k), with Rayleigh amplitude option
    # (Rayleigh gives exact thermal/Wigner Gaussian statistics!).
    t_Eul = ell / (2.0 * lam_B)
    dt = dt_tau * t_Eul
    expK = np.exp(-1j * (k ** 2) * dt)

    k_shift = np.fft.fftshift(k)
    acc_nk = {tv: np.zeros(N) for tv in tau_list}
    acc_nx = {tv: np.zeros(N) for tv in tau_list}
    acc_E = {tv: 0.0 for tv in tau_list}
    tau_sorted = sorted(tau_list)
    step_map = {int(round(tv / dt_tau)): tv for tv in tau_sorted}
    max_step = max(step_map.keys())

    # Process in batches of 16 realizations
    bs = min(16, M)
    for b0 in range(0, M, bs):
        bm = min(bs, M - b0)
        # Complex Gaussian random field with E[|a_k|^2] = g(k)
        amp = np.sqrt(0.5 * g)[None, :] * (rng.standard_normal((bm, N)) + 1j * rng.standard_normal((bm, N)))
        # Fix exact total norm per realization to n_bar * ell (canonical)
        psi = np.fft.ifft(amp, axis=1) * np.sqrt(N)  # sum |psi|^2 dx = sum |amp|^2 / N * ell
        # Wait: check FFT convention: psi = (1/sqrt(N)) sum a_k exp(i k x) => sum|psi|^2 = sum|a_k|^2
        # numpy ifft divides by N, so ifft * sqrt(N) has sum |psi|^2 = sum |a_k|^2 = N * n_bar => mean |psi|^2 = n_bar!
        norm_cur = np.mean(np.abs(psi) ** 2, axis=1, keepdims=True)
        psi *= np.sqrt(n_bar / norm_cur)

        def measure(tv):
            psik = np.fft.fft(psi, axis=1) / np.sqrt(N)
            acc_nk[tv] += np.sum(np.abs(psik) ** 2, axis=0)
            acc_nx[tv] += np.sum(np.abs(psi) ** 2, axis=0)
            Ek = np.mean(np.sum((k ** 2)[None, :] * (np.abs(psik) ** 2), axis=1)) * dx
            Ep = np.mean(np.sum(V[None, :] * (np.abs(psi) ** 2) + c * (np.abs(psi) ** 4), axis=1)) * dx
            acc_E[tv] += (Ek + Ep) * bm

        if 0 in step_map:
            measure(step_map[0])
        for st in range(1, max_step + 1):
            psi *= np.exp(-0.5j * dt * (V[None, :] + 2.0 * c * (np.abs(psi) ** 2)))
            psi = np.fft.fft(psi, axis=1)
            psi *= expK[None, :]
            psi = np.fft.ifft(psi, axis=1)
            psi *= np.exp(-0.5j * dt * (V[None, :] + 2.0 * c * (np.abs(psi) ** 2)))
            if st in step_map:
                measure(step_map[st])

    out_nk = {}
    out_nx = {}
    out_E = {}
    for tv in tau_sorted:
        nk = acc_nk[tv] / M
        # normalize so int nk(k) dk = 1
        nk = nk / (np.sum(nk) * dk)
        out_nk[tv] = np.fft.fftshift(nk)
        out_nx[tv] = acc_nx[tv] / M
        out_E[tv] = acc_E[tv] / M
    return k_shift, x, out_nk, out_nx, out_E


if __name__ == "__main__":
    import time
    t0 = time.time()
    # Quick self-test at c=0 (exact free gas!) vs c=0.05 (gamma=0.05)
    for c in [0.0, 0.05]:
        k, x, nk, nx, E = run_nls_ensemble(ell=40.0, V0=1.0, c=c, n_bar=1.0, sig=0.1,
                                           N=512, M=32, tau_list=(0.0, 1.0, 2.0), dt_tau=0.002)
        dk = k[1] - k[0]
        print(f"NLS c={c} (gamma={c:.2f}) E={E} ({time.time()-t0:.1f}s)")
        for tv in [0.0, 1.0, 2.0]:
            F = np.abs(np.fft.rfft(nk[tv])) * dk / (2 * np.pi)
            kf = 2 * np.pi * np.fft.rfftfreq(len(k), d=dk)
            vals = [f"{np.max(F[(kf>=kv*0.85)&(kf<=kv*1.15)]):.2e}" for kv in [10, 20, 40, 80] if ((kf>=kv*0.85)&(kf<=kv*1.15)).any()]
            print(f"  tau={tv:.1f} max|F|(10,20,40,80)={','.join(vals)}")
