#!/usr/bin/env python3
"""
Self-contained analytical & numerical reproduction suite for PC-010384:
"Origin of the low-fluence signal-to-noise limit in iterative electron ptychography"

Physical setup (300 kV 4D-STEM):
  - Relativistic electron wavelength lambda = 0.019687489 A
  - Circular probe-forming aperture alpha = 20 mrad (q_probe = alpha / lambda = 1.01587 A^-1)
  - Aberration phase chi(k) = pi * lambda * Delta_f * |k|^2 for Delta_f in {0, 96, 144} A
  - Pixelated detector out to 40 mrad (q_det = 2 * q_probe) evaluated WITHOUT periodic wrap-around
    on padded anti-aliased grids (q_nyq = 3.0 and 3.5 * q_probe), alongside padded infinite-detector
    and periodic wrapped q_nyq = 2 * q_probe (full-square and circular-mask) comparisons.
  - Zero-mean white-noise weak-phase ensemble with variance sigma_phi^2 > 0 and total fluence N_e
    (fluence per object pixel d_e = N_e / N_pix, dimensionless control parameter gamma = d_e * sigma_phi^2).

Implements:
  1. Exact O(N^6) real-space classical Poisson Fisher Information Matrix F(phi) = F_BF(phi) + F_DF(phi),
     verified against brute-force J^T J to < 1e-14, and exact full-matrix inversion CRB across
     non-wrapped padded grids (q_nyq = 3.0, 3.5 * q_probe, N in {24, 28, 32, 40}, full-grid and
     observable-passband |q|<=2.95 q_probe / |q|<=2 q_probe inversions) as well as periodic wrapped
     grids (q_nyq = 2 * q_probe, N in {16, 24, 32, 40}), sigma_phi in {0, 1e-4..0.20}, strides {1, 2, 3}.
  2. Exact analytical Bright-Field WPOA DQE (OBF/MF vs unweighted SSB+TO vs SSB-DO) proving
     F_BF(0) = diag(4 d_e DQE_OBF) and OBF/MF >= SSB+TO strictly under defocus (Cauchy-Schwarz).
  3. Non-asymptotic finite-fluence bounds and mean-field approximation:
     (a) Exact 1-mode BF+DF closed-form Poisson HCR sign-flip bound and hybrid 2x2 local+global
         Barankin bound;
     (b) Full multi-mode phase-grating exp(i phi) global sign-flip chi^2 check proving O(sigma_phi^4)
         dark-field cancellation;
     (c) Exact multi-mode Mutual-Information Unattainability Bound (weak-phase Gaussian white-noise
         limit, non-wrapped detector) verifying circularity E[Psi_DF^2]=0, trace sum(f_DF)=N_DF,
         and single-pixel Exp-Poisson MI <= (1 - gamma_E) * mu_bar;
     (d) Exact Poisson-Rician (Laguerre) single-pixel marginal Fisher information and zero-free-parameter
         mean-field self-consistent Cavity Marginal FI approximation DQE_cav(q; gamma, Delta_f);
     (e) Exact Rayleigh-averaged sparse-count L2-amplitude dark-field bias alpha_DF(mu_DF).
  4. Converged Monte Carlo benchmark (mode-wise unbiased DQE with Jackknife SE + debiased Varnavides
     SSNR-DQE + aligned transfer gain) on both non-wrapped padded 40 mrad detectors and periodic
     wrapped grids, comparing unweighted SSB+TO, OBF/MF, exact Poisson-NLL MLE (L-BFGS, from flat 0
     and oracle phi_true), and amplitude-L2 iterative ptychography (L-BFGS, Adam, and full-batch PIE).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 pc010384_analysis.py --mode quick --out repro_quick.json
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 pc010384_analysis.py --mode full --out repro_full.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import json
import time
import numpy as np
from scipy.fft import fft2, ifft2
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import exp1, gammaln
from numpy.polynomial.laguerre import laggauss
from numba import njit


# ---------------------------------------------------------------------------
# 1. Electron-optical parameters & grid utilities
# ---------------------------------------------------------------------------

def electron_wavelength_A(V_kV=300.0):
    h = 6.62607015e-34
    m_e = 9.1093837015e-31
    e = 1.602176634e-19
    c = 2.99792458e8
    V = V_kV * 1e3
    return (h / np.sqrt(2.0 * m_e * e * V * (1.0 + e * V / (2.0 * m_e * c**2)))) * 1e10


LAM = electron_wavelength_A(300.0)
ALPHA_RAD = 20e-3
Q_PROBE = ALPHA_RAD / LAM
Q_DET_40 = 40e-3 / LAM
DEFAULT_BINS = np.array([0.0, 0.5, 1.0, 1.5, 1.95]) * Q_PROBE


def make_grid(N, q_nyq_factor=2.0):
    q_nyq = q_nyq_factor * Q_PROBE
    dx = 1.0 / (2.0 * q_nyq)
    freqs = np.fft.fftfreq(N, d=dx)
    qx, qy = np.meshgrid(freqs, freqs, indexing="ij")
    q_mag = np.sqrt(qx**2 + qy**2)
    return qx, qy, q_mag, dx


def make_probe(q_mag, defocus_A):
    bf_mask = q_mag <= Q_PROBE + 1e-12
    N_alpha = int(np.sum(bf_mask))
    chi = np.pi * LAM * defocus_A * (q_mag**2)
    psi = np.zeros_like(q_mag, dtype=np.complex128)
    psi[bf_mask] = np.exp(-1j * chi[bf_mask]) / np.sqrt(N_alpha)
    return psi, bf_mask, N_alpha


def make_white_noise_phi(N, sigma_phi, rng, constant_modulus=True):
    if constant_modulus:
        Phi = np.zeros((N, N), dtype=np.complex128)
        visited = {(0, 0)}
        for i in range(N):
            for j in range(N):
                if (i, j) in visited:
                    continue
                ni, nj = (-i) % N, (-j) % N
                if (ni, nj) == (i, j):
                    Phi[i, j] = sigma_phi * rng.choice([-1.0, 1.0])
                    visited.add((i, j))
                else:
                    val = sigma_phi * np.exp(1j * rng.uniform(0.0, 2.0 * np.pi))
                    Phi[i, j] = val
                    Phi[ni, nj] = np.conj(val)
                    visited.add((i, j))
                    visited.add((ni, nj))
        return ifft2(Phi, norm="ortho").real
    phi = rng.normal(0.0, sigma_phi, size=(N, N))
    phi -= np.mean(phi)
    return phi * (sigma_phi / np.std(phi))


def real_fourier_basis(N):
    N2 = N * N
    coords = np.arange(N)
    rx, ry = np.meshgrid(coords, coords, indexing="ij")
    rx, ry = rx.ravel(), ry.ravel()
    cols = [np.ones(N2) / np.sqrt(N2)]
    mode_map = {}
    visited = {(0, 0)}
    col_idx = 0
    for i in range(N):
        for j in range(N):
            if (i, j) in visited:
                continue
            ni, nj = (-i) % N, (-j) % N
            phase = 2.0 * np.pi * (i * rx + j * ry) / N
            if (ni, nj) == (i, j):
                cols.append(np.cos(phase) / np.sqrt(N2))
                mode_map[(i, j)] = [col_idx]
                visited.add((i, j))
                col_idx += 1
            else:
                cols.append(np.sqrt(2.0 / N2) * np.cos(phase))
                cols.append(-np.sqrt(2.0 / N2) * np.sin(phase))
                mode_map[(i, j)] = [col_idx, col_idx + 1]
                mode_map[(ni, nj)] = [col_idx, col_idx + 1]
                visited.add((i, j))
                visited.add((ni, nj))
                col_idx += 2
    return np.column_stack(cols), mode_map


def radial_bin(arr, q_mag, bins=DEFAULT_BINS):
    out = []
    for a, b in zip(bins[:-1], bins[1:]):
        m = (q_mag >= a) & (q_mag < b) & (q_mag > 0)
        out.append(float(np.mean(arr[m])) if np.any(m) else float("nan"))
    return np.array(out)


def analytical_dqe_curves(psi, bf_mask, det_mask):
    N = psi.shape[0]
    N_alpha = int(np.sum(bf_mask))
    bf_coords = np.argwhere(bf_mask)
    kx, ky = bf_coords[:, 0], bf_coords[:, 1]
    psi_bf = psi[kx, ky]

    dqe_obf = np.zeros((N, N), dtype=np.float64)
    dqe_ssb_to = np.zeros((N, N), dtype=np.float64)
    dqe_ssb_do = np.zeros((N, N), dtype=np.float64)

    for qx_i in range(N):
        kmq_x = (kx - qx_i) % N
        kpq_x = (kx + qx_i) % N
        for qy_i in range(N):
            if qx_i == 0 and qy_i == 0:
                continue
            kmq_y = (ky - qy_i) % N
            kpq_y = (ky + qy_i) % N
            Gam = np.conj(psi_bf) * psi[kmq_x, kmq_y] - psi_bf * np.conj(psi[kpq_x, kpq_y])
            absG = np.abs(Gam)
            dqe_obf[qx_i, qy_i] = 0.25 * N_alpha * float(np.sum(absG**2))
            nz = absG > 1e-12 / N_alpha
            cnt = int(np.sum(nz))
            if cnt > 0:
                dqe_ssb_to[qx_i, qy_i] = 0.25 * N_alpha * (float(np.sum(absG[nz]))**2) / cnt
            cnt_do = int(np.sum(bf_mask[kmq_x, kmq_y] ^ bf_mask[kpq_x, kpq_y]))
            dqe_ssb_do[qx_i, qy_i] = 0.25 * cnt_do / N_alpha

    df_mask = det_mask & (~bf_mask)
    S_df = ifft2(fft2(df_mask.astype(np.float64)) * np.conj(fft2(np.abs(psi)**2))).real
    dqe_dp_diag = dqe_obf + 0.5 * S_df
    dqe_dp_diag[0, 0] = 0.0
    return dqe_obf, dqe_ssb_to, dqe_ssb_do, dqe_dp_diag


# ---------------------------------------------------------------------------
# 2. Exact O(N^6) Classical Poisson FIM & Full-Matrix Inversion
# ---------------------------------------------------------------------------

@njit(cache=True)
def _accum_fim_upper(w_r, C1, C2, F, coeff):
    N = w_r.shape[0]
    for x1 in range(N):
        for y1 in range(N):
            i1 = x1 * N + y1
            w1 = w_r[x1, y1]
            for x2 in range(x1, N):
                dx = x1 - x2
                if dx < 0:
                    dx += N
                sx = x1 + x2
                if sx >= N:
                    sx -= N
                y2_start = y1 if x2 == x1 else 0
                for y2 in range(y2_start, N):
                    i2 = x2 * N + y2
                    dy = y1 - y2
                    if dy < 0:
                        dy += N
                    sy = y1 + y2
                    if sy >= N:
                        sy -= N
                    w2 = w_r[x2, y2]
                    t1 = w1 * np.conj(w2) * C1[dx, dy]
                    t2 = w1 * w2 * C2[sx, sy]
                    F[i1, i2] += coeff * (t1.real + t2.real)


@njit(cache=True)
def _symmetrize_upper(F):
    n = F.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            F[j, i] = F[i, j]


def exact_poisson_fim(phi, psi, det_mask, d_e=1.0, stride=1):
    N = phi.shape[0]
    N2 = N * N
    M_R = (N // stride) ** 2
    n_p = d_e * (N2 / M_R)
    coeff = 2.0 * n_p / N2

    P0 = ifft2(psi, norm="ortho")
    obj = np.exp(1j * phi)
    bf_mask = np.abs(psi) > 0
    df_mask = det_mask & (~bf_mask)

    F_bf = np.zeros((N2, N2), dtype=np.float64)
    F_df = np.zeros((N2, N2), dtype=np.float64)
    C1_bf_full = fft2(bf_mask.astype(np.complex128))
    C1_df_full = fft2(df_mask.astype(np.complex128))

    for Rx in range(0, N, stride):
        for Ry in range(0, N, stride):
            PR = np.roll(np.roll(P0, Rx, axis=0), Ry, axis=1)
            w_r = PR * obj
            Psi = fft2(w_r, norm="ortho")
            abs_Psi = np.abs(Psi)

            act_bf = bf_mask & (abs_Psi > 1e-15)
            if np.any(act_bf):
                z2 = np.zeros((N, N), dtype=np.complex128)
                z2[act_bf] = -(np.conj(Psi[act_bf]) / abs_Psi[act_bf]) ** 2
                C1 = C1_bf_full if np.all(act_bf == bf_mask) else fft2(act_bf.astype(np.complex128))
                _accum_fim_upper(w_r, C1, fft2(z2), F_bf, coeff)

            act_df = df_mask & (abs_Psi > 1e-15)
            if np.any(act_df):
                z2 = np.zeros((N, N), dtype=np.complex128)
                z2[act_df] = -(np.conj(Psi[act_df]) / abs_Psi[act_df]) ** 2
                C1 = C1_df_full if np.all(act_df == df_mask) else fft2(act_df.astype(np.complex128))
                _accum_fim_upper(w_r, C1, fft2(z2), F_df, coeff)

    _symmetrize_upper(F_bf)
    _symmetrize_upper(F_df)
    return F_bf, F_df


def invert_fim_dqe(F, U, mode_map, d_e=1.0):
    N = int(round(np.sqrt(F.shape[0])))
    U_ndc = U[:, 1:]
    F_f = 0.5 * (U_ndc.T @ F @ U_ndc + (U_ndc.T @ F @ U_ndc).T)
    evals = np.linalg.eigvalsh(F_f)
    emin, emax = float(evals[0]), float(evals[-1])
    cond = emax / max(emin, 1e-30)
    Finv = np.linalg.inv(F_f) if emin > 1e-11 * emax else np.linalg.pinv(F_f, rcond=1e-11)
    dF, dFinv = np.diag(F_f), np.diag(Finv)
    dqe_inv = np.zeros((N, N))
    dqe_diag = np.zeros((N, N))
    for (i, j), cols in mode_map.items():
        v = float(np.mean([dFinv[c] for c in cols]))
        d = float(np.mean([dF[c] for c in cols]))
        dqe_inv[i, j] = 1.0 / (4.0 * d_e * v) if v > 1e-15 else 0.0
        dqe_diag[i, j] = d / (4.0 * d_e)
    return dqe_inv, dqe_diag, emin, emax, cond


# ---------------------------------------------------------------------------
# 3. Non-asymptotic bounds: Poisson-Rician, Cavity Marginal FI, HCR/Barankin,
#    and Sparse-Count L2-Amplitude Bias
# ---------------------------------------------------------------------------

def poisson_rician_eta(f_coh, mu_tot):
    if f_coh <= 0.0:
        return 0.0
    if f_coh >= 1.0 - 1e-14:
        return 1.0
    a, b = f_coh * mu_tot, (1.0 - f_coh) * mu_tot
    std = np.sqrt(mu_tot + b * b + 2.0 * a * b)
    y_max = int(min(50000, max(40, np.ceil(mu_tot + 18.0 * std + 30))))
    r, rx = b / (1.0 + b), a / ((1.0 + b) ** 2)
    log_p0 = -np.log(1.0 + b) - a / (1.0 + b)
    if log_p0 < -500.0:
        return f_coh / (1.0 + b * (1.0 + f_coh))
    p = np.zeros(y_max + 1, dtype=np.float64)
    p[0] = np.exp(log_p0)
    p[1] = (r + rx) * p[0]
    for y in range(1, y_max):
        p[y + 1] = ((r * (2 * y + 1) + rx) * p[y] - (r * r * y) * p[y - 1]) / (y + 1)
    dp = np.zeros(y_max + 1, dtype=np.float64)
    dp[0] = -p[0] / (1.0 + b)
    for y in range(1, y_max + 1):
        dp[y] = (b * dp[y - 1] + p[y - 1] - p[y]) / (1.0 + b)
    m = p > 1e-300
    return float(a * np.sum((dp[m] ** 2) / p[m]))


def eta_rayleigh_exact(f_coh):
    f = np.asarray(f_coh, dtype=np.float64)
    out = np.zeros_like(f)
    m = (f > 1e-12) & (f < 1.0 - 1e-12)
    r = (1.0 - f[m]) / f[m]
    res = np.empty_like(r)
    big = r > 500.0
    if np.any(big):
        rb = r[big]
        res[big] = 1.0 / rb - 2.0 / rb**2 + 6.0 / rb**3 - 24.0 / rb**4
    if np.any(~big):
        rs = r[~big]
        res[~big] = 1.0 - rs * np.exp(rs) * exp1(rs)
    out[m] = res
    out[f >= 1.0 - 1e-12] = 1.0
    return out


def solve_cavity_dqe(psi, bf_mask, det_mask, gamma, max_iter=100, tol=1e-9):
    N = psi.shape[0]
    dqe_bf, dqe_ssb, _, dqe_dp_diag = analytical_dqe_curves(psi, bf_mask, det_mask)
    df_mask = det_mask & (~bf_mask)
    P2_hat = fft2((np.abs(psi) ** 2).astype(np.float64))
    non_dc = np.ones((N, N), dtype=np.float64)
    non_dc[0, 0] = 0.0
    S_k = ifft2(P2_hat * fft2(non_dc)).real

    def step(D_curr):
        w_q = (4.0 * gamma * D_curr) / (1.0 + 4.0 * gamma * D_curr)
        w_q[0, 0] = 0.0
        f_coh_k = np.clip(ifft2(P2_hat * fft2(w_q)).real / np.maximum(S_k, 1e-15), 0.0, 1.0)
        eta_k = eta_rayleigh_exact(f_coh_k)
        D_new = dqe_bf + 0.5 * ifft2(fft2(df_mask * eta_k) * np.conj(P2_hat)).real
        D_new[0, 0] = 0.0
        return D_new

    dqe_1step = step(dqe_bf)
    D = dqe_1step.copy()
    for _ in range(max_iter):
        D_next = step(D)
        if np.max(np.abs(D_next - D)) < tol:
            D = D_next
            break
        D = D_next
    return D, dqe_1step, dqe_bf, dqe_ssb, dqe_dp_diag


def one_mode_barankin_bound(D_bf=0.10, D_df=0.40, sigma=0.02, gammas=(0.001, 0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 15.0, 80.0, 400.0)):
    rows = []
    c = 2.0 * np.sqrt(D_bf)
    for gamma in gammas:
        d_e = gamma / (sigma**2)
        def mu_dmu(th):
            return (
                np.array([0.5 * d_e * (1.0 + c * th), 0.5 * d_e * (1.0 - c * th), d_e * D_df * th**2]),
                np.array([0.5 * d_e * c, -0.5 * d_e * c, 2.0 * d_e * D_df * th]),
            )
        mu0, dmu0 = mu_dmu(sigma)
        I_loc = float(np.sum((dmu0**2) / mu0))
        mu_f, _ = mu_dmu(-sigma)
        E_f = float(np.sum(((mu_f - mu0) ** 2) / mu0))
        dqe_flip = float((np.expm1(E_f) / (16.0 * d_e * sigma**2)) if E_f < 500 else np.inf)

        best_var = 1.0 / I_loc
        step_s = max(sigma, 1.0 / np.sqrt(I_loc))
        cands = np.unique(np.concatenate([
            np.linspace(-3.0 * sigma, 3.0 * sigma, 301),
            np.linspace(sigma - 4.0 * step_s, sigma + 4.0 * step_s, 301),
            np.array([-sigma, 0.0]),
        ]))
        cands = cands[(np.abs(c * cands) < 0.95) & (np.abs(cands - sigma) > 1e-9)]
        for th in cands:
            mu1, _ = mu_dmu(th)
            dm = mu1 - mu0
            E1 = float(np.sum((dm**2) / mu0))
            if E1 > 500.0:
                continue
            chi2 = float(np.expm1(E1))
            b = float(np.sum(dm * dmu0 / mu0))
            schur = chi2 - (b**2) / I_loc
            if schur > 1e-14 * max(chi2, 1.0):
                v = (1.0 / I_loc) + ((th - sigma - b / I_loc) ** 2) / schur
                if v > best_var:
                    best_var = v
        rows.append({
            "gamma": gamma, "dqe_bf": D_bf, "dqe_crb": I_loc / (4.0 * d_e),
            "dqe_hcr_flip": min(dqe_flip, 1e30), "dqe_barankin_2x2": float(1.0 / (4.0 * d_e * best_var)),
        })
    return rows


def sparse_amplitude_bias(mu_bars=(1e-4, 1e-3, 5e-3, 0.0117, 0.0208, 0.1, 0.3, 1.0, 10.0)):
    gx, gw = laggauss(32)
    rows = []
    for mb in mu_bars:
        num = 0.0
        for x, w in zip(gx, gw):
            mu = mb * x
            kmax = int(max(30, np.ceil(mu + 12.0 * np.sqrt(mu) + 20)))
            ks = np.arange(1, kmax + 1, dtype=np.float64)
            e_sqrt = float(np.sum(np.sqrt(ks) * np.exp(-mu + ks * np.log(max(mu, 1e-300)) - gammaln(ks + 1.0))))
            num += w * np.sqrt(mu) * e_sqrt
        rows.append({
            "mu_bar": mb, "alpha_df_exact": num / mb,
            "asymp_small_mu": min((3.0 * np.sqrt(np.pi) / 4.0) * np.sqrt(mb), 1.0),
        })
    return rows


def kappa_bf_low_fluence(mu0_list=(0.108, 0.6377551020408163, 1.0, 5.0, 10.776, 100.0)):
    """Exact low-fluence bright-field amplitude-L2 gain factor kappa_BF(mu0) = 2*mu0*f'(mu0)/f(mu0)."""
    rows = []
    for mu0 in mu0_list:
        kmax = int(max(120, np.ceil(mu0 + 16.0 * np.sqrt(mu0) + 40)))
        ns = np.arange(0, kmax + 1, dtype=np.float64)
        p = np.exp(-mu0 + ns * np.log(max(mu0, 1e-300)) - gammaln(ns + 1.0))
        sq = np.sqrt(ns)
        f_val = float(np.sum(p * sq))
        fp_val = float(np.sum(p * (np.sqrt(ns + 1.0) - sq)))
        kap = 2.0 * mu0 * fp_val / f_val
        eta_bf = (mu0 * (fp_val ** 2)) / max(mu0 - f_val ** 2, 1e-30)
        rows.append({
            "mu0": float(mu0), "kappa_bf": float(kap),
            "f_over_sqrt_mu0": float(f_val / np.sqrt(mu0)),
            "eta_bf_amp": float(eta_bf),
        })
    return rows


# ---------------------------------------------------------------------------
# 4. Fast Numba-accelerated Estimators & Mode-wise Unbiased DQE Evaluator
# ---------------------------------------------------------------------------

@njit(cache=True)
def _build_exit_waves(obj, P0, out, stride):
    N = obj.shape[0]
    nR = N // stride
    for ix in range(nR):
        Rx = ix * stride
        for iy in range(nR):
            Ry = iy * stride
            for ux in range(N):
                ox = ux + Rx
                if ox >= N:
                    ox -= N
                for uy in range(N):
                    oy = uy + Ry
                    if oy >= N:
                        oy -= N
                    out[ix, iy, ux, uy] = obj[ox, oy] * P0[ux, uy]


@njit(cache=True)
def _accum_grad(g_exit, exit_w, grad, stride):
    N = grad.shape[0]
    nR = N // stride
    for i in range(N):
        for j in range(N):
            grad[i, j] = 0.0
    for ix in range(nR):
        Rx = ix * stride
        for iy in range(nR):
            Ry = iy * stride
            for ux in range(N):
                ox = ux + Rx
                if ox >= N:
                    ox -= N
                for uy in range(N):
                    oy = uy + Ry
                    if oy >= N:
                        oy -= N
                    ge = g_exit[ix, iy, ux, uy]
                    ew = exit_w[ix, iy, ux, uy]
                    grad[ox, oy] += 2.0 * (ge.imag * ew.real - ge.real * ew.imag)


def make_objective(I_obs, P0, det_mask, n_p, stride=1, loss_type="poisson", reg_lam=0.0, eps_mu=1e-12):
    N = P0.shape[0]
    nR = N // stride
    exit_w = np.empty((nR, nR, N, N), dtype=np.complex128)
    grad = np.empty((N, N), dtype=np.float64)
    m = det_mask[None, None, :, :]
    amp_obs = np.sqrt(I_obs) if loss_type == "amplitude" else None

    def fn(phi_flat):
        phi = phi_flat.reshape(N, N)
        _build_exit_waves(np.exp(1j * phi), P0, exit_w, stride)
        Psi = fft2(exit_w, axes=(-2, -1), norm="ortho")
        if loss_type == "poisson":
            mu = n_p * (Psi.real**2 + Psi.imag**2)
            mu_safe = mu + eps_mu
            loss = float(np.sum((mu - I_obs * np.log(mu_safe)) * m))
            g_Psi = (n_p * (1.0 - I_obs / mu_safe) * m) * Psi
        else:
            abs_Psi = np.sqrt(Psi.real**2 + Psi.imag**2 + 1e-24)
            diff = (np.sqrt(n_p) * abs_Psi - amp_obs) * m
            loss = float(2.0 * np.sum(diff**2))
            g_Psi = (2.0 * np.sqrt(n_p) * diff / abs_Psi) * Psi
        if reg_lam > 0.0:
            loss += 0.5 * reg_lam * float(np.sum(phi**2))
        _accum_grad(ifft2(g_Psi, axes=(-2, -1), norm="ortho"), exit_w, grad, stride)
        if reg_lam > 0.0:
            grad[:] += reg_lam * phi
        grad[:] -= np.mean(grad)
        return loss, grad.ravel().copy()
    return fn


def run_adam(fn, x0, lr=0.005, steps=160):
    x = x0.copy()
    m = np.zeros_like(x)
    v = np.zeros_like(x)
    for t in range(1, steps + 1):
        _, g = fn(x)
        m = 0.9 * m + 0.1 * g
        v = 0.999 * v + 0.001 * (g * g)
        x -= lr * (m / (1.0 - 0.9**t)) / (np.sqrt(v / (1.0 - 0.999**t)) + 1e-8)
        x -= np.mean(x)
    return x


def run_batch_pie_phase(I_obs, P0, det_mask, n_p, x0, epochs=80, alpha=0.5):
    """Full-batch PIE / gradient descent on amplitude-L2 loss (all N^2 scan positions summed per step)."""
    N = P0.shape[0]
    phi = x0.reshape(N, N).copy()
    exit_w = np.empty((N, N, N, N), dtype=np.complex128)
    grad = np.empty((N, N), dtype=np.float64)
    amp_target = np.sqrt(I_obs / n_p)
    m = det_mask[None, None, :, :]
    for _ in range(epochs):
        _build_exit_waves(np.exp(1j * phi), P0, exit_w, 1)
        Psi = fft2(exit_w, axes=(-2, -1), norm="ortho")
        abs_Psi = np.sqrt(Psi.real**2 + Psi.imag**2 + 1e-24)
        g_Psi = ((abs_Psi - amp_target) / abs_Psi) * Psi * m
        _accum_grad(ifft2(g_Psi, axes=(-2, -1), norm="ortho"), exit_w, grad, 1)
        phi -= (0.5 * alpha) * grad
        phi -= np.mean(phi)
    return phi.ravel()


def verify_exact_identities():
    """Run machine-precision checks of O(N^6) FIM, BF diagonality, Poisson-Rician recurrence, and global flip."""
    # 1. Brute-force J^T J vs O(N^6) FIM at N=10
    N = 10
    _, _, q_mag, _ = make_grid(N, 2.0)
    det_mask = q_mag <= Q_DET_40 + 1e-12
    psi, bf_mask, _ = make_probe(q_mag, 96.0)
    phi = make_white_noise_phi(N, 0.07, np.random.default_rng(7))
    F_bf_fast, F_df_fast = exact_poisson_fim(phi, psi, det_mask, 1.0)
    # Brute-force J^T J
    P0 = ifft2(psi, norm="ortho")
    obj = np.exp(1j * phi).ravel()
    N2 = N * N
    coords = np.arange(N)
    rx, ry = np.meshgrid(coords, coords, indexing="ij")
    rx, ry = rx.ravel(), ry.ravel()
    E = np.exp(-2j * np.pi * (rx[:, None] * rx[None, :] + ry[:, None] * ry[None, :]) / N) / np.sqrt(N2)
    bf_idx = np.flatnonzero(bf_mask.ravel())
    df_idx = np.flatnonzero((det_mask & (~bf_mask)).ravel())
    F_bf_ref = np.zeros((N2, N2))
    F_df_ref = np.zeros((N2, N2))
    for Rx in range(N):
        for Ry in range(N):
            ew = np.roll(np.roll(P0, Rx, axis=0), Ry, axis=1).ravel() * obj
            for idx_k, F_acc in [(bf_idx, F_bf_ref), (df_idx, F_df_ref)]:
                Psi_k = E[idx_k] @ ew
                ak = np.abs(Psi_k)
                g = ak > 1e-15
                if np.any(g):
                    ph = np.conj(Psi_k[g]) / ak[g]
                    J = 2.0 * np.real((1j * ph[:, None]) * E[idx_k[g]] * ew[None, :])
                    F_acc += J.T @ J
    err_bf = float(np.max(np.abs(F_bf_fast - F_bf_ref)))
    err_df = float(np.max(np.abs(F_df_fast - F_df_ref)))

    # 2. BF diagonality & OBF match at phi=0
    U, mm = real_fourier_basis(N)
    F_bf0, F_df0 = exact_poisson_fim(np.zeros((N, N)), psi, det_mask, 1.0)
    F_bf0_f = U[:, 1:].T @ F_bf0 @ U[:, 1:]
    offdiag_bf0 = float(np.max(np.abs(F_bf0_f - np.diag(np.diag(F_bf0_f)))))
    dqe_obf, _, _, _ = analytical_dqe_curves(psi, bf_mask, det_mask)
    diag_bf0 = np.zeros((N, N))
    for (i, j), cols in mm.items():
        diag_bf0[i, j] = np.mean([F_bf0_f[c, c] for c in cols]) / 4.0
    err_obf = float(np.max(np.abs(diag_bf0 - dqe_obf)))

    # 3. Poisson-Rician recurrence vs finite difference at (f=0.5, mu=1.0)
    eta_ex = poisson_rician_eta(0.5, 1.0)
    a, b, eps = 0.5, 0.5, 1e-6
    def pr_pmf(av, bv, ym=200):
        r, rx = bv / (1.0 + bv), av / ((1.0 + bv) ** 2)
        p = np.zeros(ym + 1)
        p[0] = np.exp(-np.log(1.0 + bv) - av / (1.0 + bv))
        p[1] = (r + rx) * p[0]
        for y in range(1, ym):
            p[y + 1] = ((r * (2 * y + 1) + rx) * p[y] - (r * r * y) * p[y - 1]) / (y + 1)
        return p
    p0 = pr_pmf(a, b)
    dp_fd = (pr_pmf(a + eps, b) - pr_pmf(a - eps, b)) / (2.0 * eps)
    m = p0 > 1e-300
    eta_fd = float(a * np.sum((dp_fd[m] ** 2) / p0[m]))
    err_pr = abs(eta_ex - eta_fd) / eta_ex

    # 4. Multi-mode global sign flip O(sigma^4) dark-field cancellation check
    N16 = 16
    _, _, qm16, _ = make_grid(N16, 2.0)
    psi16, bf16, _ = make_probe(qm16, 96.0)
    P0_16 = ifft2(psi16, norm="ortho")
    phi_u = make_white_noise_phi(N16, 1.0, np.random.default_rng(42))
    idx = np.arange(N16)
    ox = (idx[:, None] + idx[None, :]) % N16
    flip_rows = []
    for sig in [0.005, 0.02, 0.05, 0.10]:
        def mu_u(p):
            ew = np.exp(1j * p)[ox[:, None, :, None], ox[None, :, None, :]] * P0_16[None, None, :, :]
            Ps = fft2(ew, axes=(-2, -1), norm="ortho")
            return Ps.real**2 + Ps.imag**2
        mp, mm_ = mu_u(sig * phi_u), mu_u(-sig * phi_u)
        e_bf = float(np.sum(((mm_[:, :, bf16] - mp[:, :, bf16])**2) / mp[:, :, bf16])) / (N16 * N16 * sig**2)
        e_df = float(np.sum(((mm_[:, :, ~bf16] - mp[:, :, ~bf16])**2) / mp[:, :, ~bf16])) / (N16 * N16 * sig**2)
        flip_rows.append({"sigma_phi": sig, "E_bf_per_Ngamma": e_bf, "E_df_per_Ngamma": e_df, "E_df_over_sig2": e_df / (sig**2)})

    # 5. Rayleigh vs exact adaptive-quad Poisson-Rician along N=16 cavity fixed point (df=96 A)
    P2_hat16 = fft2((np.abs(psi16) ** 2).astype(np.float64))
    non_dc16 = np.ones((N16, N16), dtype=np.float64); non_dc16[0, 0] = 0.0
    S_k16 = ifft2(P2_hat16 * fft2(non_dc16)).real
    det16_full = np.ones((N16, N16), dtype=bool)
    cav_ray_vs_pr = {}
    for g_chk in [0.01, 0.8, 3.0, 15.0, 80.0, 400.0]:
        D_cav, _, _, _, _ = solve_cavity_dqe(psi16, bf16, det16_full, g_chk)
        w_q = (4.0 * g_chk * D_cav) / (1.0 + 4.0 * g_chk * D_cav)
        w_q[0, 0] = 0.0
        f_coh = np.clip(ifft2(P2_hat16 * fft2(w_q)).real / np.maximum(S_k16, 1e-15), 0.0, 1.0)
        f_df = f_coh[~bf16]
        f_rep = float(np.mean(f_df))
        mu_tot = g_chk / (N16 * N16)
        b_inc = (1.0 - f_rep) * mu_tot
        a_bar = f_rep * mu_tot
        def _integrand(u):
            a_val = -a_bar * np.log(max(u, 1e-300))
            return poisson_rician_eta(a_val / max(a_val + b_inc, 1e-300), a_val + b_inc)
        eta_exact_avg = float(quad(_integrand, 0.0, 1.0, epsabs=1e-7, epsrel=1e-6, limit=100)[0])
        eta_ray = float(eta_rayleigh_exact(f_rep))
        cav_ray_vs_pr[str(g_chk)] = {
            "f_coh_mean": f_rep, "b_incoherent": b_inc,
            "eta_rayleigh": eta_ray, "eta_exact_pr_avg": eta_exact_avg,
            "abs_diff": abs(eta_ray - eta_exact_avg),
        }

    # 6. Theorem 2b multi-mode mutual-information identities on non-wrapped 40 mrad detector (q_nyq = 3.5 q_probe)
    N24 = 24
    _, _, qm24p, _ = make_grid(N24, 3.5)
    det24p = qm24p <= Q_DET_40 + 1e-12
    psi24p, bf24p, _ = make_probe(qm24p, 96.0)
    df24p = det24p & (~bf24p)
    qx_i24 = np.arange(N24)[:, None]
    qy_i24 = np.arange(N24)[None, :]
    max_pseudo_df = 0.0
    for kx, ky in np.argwhere(df24p):
        val = np.sum(psi24p[(kx - qx_i24) % N24, (ky - qy_i24) % N24] * psi24p[(kx + qx_i24) % N24, (ky + qy_i24) % N24])
        val -= psi24p[kx, ky] ** 2
        max_pseudo_df = max(max_pseudo_df, abs(val))
    obf24p, _, _, dp24p = analytical_dqe_curves(psi24p, bf24p, det24p)
    f_df24p = 2.0 * (dp24p - obf24p)
    f_df24p[0, 0] = 0.0
    trace_fdf_err = float(abs(np.sum(f_df24p) - np.sum(df24p)))
    # Check exact single-pixel Exp-Poisson MI <= (1 - gamma_E)*mu_bar
    gamma_E = 0.5772156649015329
    gx_mi, gw_mi = laggauss(48)
    mi_check = {}
    for mb in [1e-3, 1e-2, 0.1]:
        H_I = (1.0 + mb) * np.log(1.0 + mb) - mb * np.log(mb)
        EH_c = 0.0
        for x, w in zip(gx_mi, gw_mi):
            mu = mb * x
            kmax = int(max(40, np.ceil(mu + 15.0 * np.sqrt(mu) + 25)))
            ks = np.arange(0, kmax + 1, dtype=np.float64)
            logp = -mu + ks * np.log(max(mu, 1e-300)) - gammaln(ks + 1.0)
            p = np.exp(logp)
            EH_c += w * (-float(np.sum(p * logp)))
        mi_val = H_I - EH_c
        mi_check[str(mb)] = {
            "exact_mi_over_mb": float(mi_val / mb),
            "ub_1_minus_gammaE": float(1.0 - gamma_E),
            "gap_ub_minus_exact": float((1.0 - gamma_E) * mb - mi_val),
        }

    # 7. Theorem 2(d) exact Born Parseval diagonality Lambda(x) == sum_m f_df_m x_m^2 & sum_j |a_{j,m}|^2 == f_df_m
    N12 = 12
    _, _, qm12, _ = make_grid(N12, 3.5)
    det12 = qm12 <= Q_DET_40 + 1e-12
    psi12, bf12, _ = make_probe(qm12, 96.0)
    df12 = det12 & (~bf12)
    P0_12 = ifft2(psi12, norm="ortho")
    U12, mm12 = real_fourier_basis(N12)
    obf12, _, _, dp12 = analytical_dqe_curves(psi12, bf12, det12)
    f_df12 = 2.0 * (dp12 - obf12); f_df12[0, 0] = 0.0
    M12 = N12 * N12 - 1
    f_df12_m = np.zeros(M12)
    for (i, j), cols in mm12.items():
        for c in cols:
            f_df12_m[c] = f_df12[i, j]
    x12 = np.random.default_rng(42).normal(0.0, 0.05, size=M12)
    ew12 = np.empty((N12, N12, N12, N12), dtype=np.complex128)
    _build_exit_waves(1j * (U12[:, 1:] @ x12).reshape(N12, N12), P0_12, ew12, 1)
    Ps12 = fft2(ew12, axes=(-2, -1), norm="ortho")
    lam_parseval_err = float(abs(np.sum((Ps12.real**2 + Ps12.imag**2)[:, :, df12]) - np.sum(f_df12_m * (x12 ** 2))))
    max_ajm_err = 0.0
    for m_idx in [0, 5, 17, 42, M12 - 1]:
        _build_exit_waves(1j * U12[:, 1 + m_idx].reshape(N12, N12), P0_12, ew12, 1)
        Psm = fft2(ew12, axes=(-2, -1), norm="ortho")
        max_ajm_err = max(max_ajm_err, float(abs(np.sum((Psm.real**2 + Psm.imag**2)[:, :, df12]) - f_df12_m[m_idx])))

    return {
        "fim_bruteforce_err_bf": err_bf, "fim_bruteforce_err_df": err_df,
        "bf0_offdiag_max": offdiag_bf0, "bf0_vs_obf_err": err_obf,
        "fdf0_max": float(np.max(np.abs(F_df0))),
        "poisson_rician_rel_err": err_pr, "multimode_global_flip": flip_rows,
        "cavity_rayleigh_vs_exact_pr": cav_ray_vs_pr,
        "mi_nonwrapped_df_pseudo_cov_max": float(max_pseudo_df),
        "mi_trace_fdf_err": trace_fdf_err,
        "mi_single_pixel_exp_poisson": mi_check,
        "born_lambda_parseval_err": lam_parseval_err,
        "born_ajm_norm_err": max_ajm_err,
    }


def eval_fim_with_passbands(N, q_nyq_factor, df, det_name="circular_40mrad", sigma_phi=0.05, seed=100):
    """Exact full-matrix FIM inversion plus observable-passband (|q|<=2.95 q_p) and |q|<=2 q_p sub-block inversions."""
    _, _, q_mag, _ = make_grid(N, q_nyq_factor=q_nyq_factor)
    det_mask = (q_mag <= Q_DET_40 + 1e-12) if det_name == "circular_40mrad" else np.ones((N, N), dtype=bool)
    psi, bf_mask, N_alpha = make_probe(q_mag, df)
    U, mm = real_fourier_basis(N)
    dqe_obf, dqe_ssb, _, dqe_dp = analytical_dqe_curves(psi, bf_mask, det_mask)
    phi = make_white_noise_phi(N, sigma_phi, np.random.default_rng(seed), True)
    F_bf, F_df = exact_poisson_fim(phi, psi, det_mask, d_e=1.0)
    F = F_bf + F_df
    dqe_inv, dqe_diag, _, _, cond = invert_fim_dqe(F, U, mm, 1.0)
    U_ndc = U[:, 1:]
    F_f = 0.5 * (U_ndc.T @ F @ U_ndc + (U_ndc.T @ F @ U_ndc).T)
    subs = {}
    for label, qcut in [("sub_2p95qp", 2.95), ("sub_2p0qp", 2.0)]:
        keep = sorted(set(c for (i, j), cols in mm.items() if q_mag[i, j] <= qcut * Q_PROBE + 1e-12 for c in cols))
        F_sub = F_f[np.ix_(keep, keep)]
        ev = np.linalg.eigvalsh(F_sub)
        cond_s = float(ev[-1] / max(ev[0], 1e-30))
        Finv_s = np.linalg.inv(F_sub) if ev[0] > 1e-11 * ev[-1] else np.linalg.pinv(F_sub, rcond=1e-11)
        idx_map = {c: k for k, c in enumerate(keep)}
        dqe_s = np.zeros((N, N))
        for (i, j), cols in mm.items():
            if cols[0] in idx_map:
                v = float(np.mean([Finv_s[idx_map[c], idx_map[c]] for c in cols]))
                dqe_s[i, j] = 1.0 / (4.0 * v) if v > 1e-15 else 0.0
        subs[label] = {"n_modes": len(keep), "cond": cond_s, "crb_inv": radial_bin(dqe_s, q_mag).tolist()}
    return {
        "N": N, "q_nyq_factor": q_nyq_factor, "df_A": df, "det_name": det_name,
        "N_alpha": N_alpha, "cond": cond,
        "obf": radial_bin(dqe_obf, q_mag).tolist(),
        "ssb_to": radial_bin(dqe_ssb, q_mag).tolist(),
        "dp_diag": radial_bin(dqe_dp, q_mag).tolist(),
        "crb_inv": radial_bin(dqe_inv, q_mag).tolist(),
        "subs": subs,
    }


def continuum_mi_unattainability_bound(N=128, q_nyq_factor=3.5):
    """High-resolution continuum non-wrapped 40 mrad OBF/SSB/DP and Theorem 2b MI unattainability bound."""
    gamma_E = 0.5772156649015329
    _, _, q_mag, _ = make_grid(N, q_nyq_factor=q_nyq_factor)
    det_mask = q_mag <= Q_DET_40 + 1e-12
    m2 = (q_mag > 0) & (q_mag <= 2.0 * Q_PROBE + 1e-12)
    out = {}
    for df in [0.0, 96.0, 144.0]:
        psi, bf_mask, N_alpha = make_probe(q_mag, df)
        obf, ssb, _, dp = analytical_dqe_curves(psi, bf_mask, det_mask)
        f_df = 2.0 * (dp - obf)
        obf_bar = float(np.mean(obf[m2]))
        fdf_bar = float(np.mean(f_df[m2]))
        dp_bar = float(np.mean(dp[m2]))
        out[str(int(df))] = {
            "N": N, "q_nyq_factor": q_nyq_factor, "N_alpha": N_alpha,
            "obf": radial_bin(obf, q_mag).tolist(),
            "ssb_to": radial_bin(ssb, q_mag).tolist(),
            "dp_diag_40mrad": radial_bin(dp, q_mag).tolist(),
            "max_obf_minus_ssb": float(np.max(obf - ssb)),
            "passband_2qp_mi_bound": {
                "obf_mean": obf_bar, "f_df_mean": fdf_bar, "dp_mean": dp_bar,
                "mi_lim0_ub": float(obf_bar + 0.5 * (1.0 - gamma_E) * fdf_bar),
                "df_fraction_ruled_out": float(gamma_E),
            },
        }
    return out


def precompute_gamma_bf(psi, bf_mask):
    N = psi.shape[0]
    bf_coords = np.argwhere(bf_mask)
    kx, ky = bf_coords[:, 0], bf_coords[:, 1]
    psi_bf = psi[kx, ky]
    Gam_bf = np.zeros((N, N, len(kx)), dtype=np.complex128)
    for qx_i in range(N):
        kmq_x, kpq_x = (kx - qx_i) % N, (kx + qx_i) % N
        for qy_i in range(N):
            if qx_i == 0 and qy_i == 0:
                continue
            kmq_y, kpq_y = (ky - qy_i) % N, (ky + qy_i) % N
            Gam_bf[qx_i, qy_i, :] = np.conj(psi_bf) * psi[kmq_x, kmq_y] - psi_bf * np.conj(psi[kpq_x, kpq_y])
    return Gam_bf


def direct_reconstruct(I_obs, Gam_bf, bf_mask, d_e, mode="obf"):
    N = I_obs.shape[0]
    G_bf = fft2(I_obs, axes=(0, 1), norm="ortho")[:, :, bf_mask]
    if mode == "obf":
        W = np.conj(Gam_bf)
    else:
        absG = np.abs(Gam_bf)
        W = np.zeros_like(Gam_bf)
        nz = absG > 1e-12 * np.max(absG)
        W[nz] = np.conj(Gam_bf[nz]) / absG[nz]
    den = 1j * d_e * np.sum(W * Gam_bf, axis=-1)
    Phi_hat = np.zeros((N, N), dtype=np.complex128)
    ok = np.abs(den) > 1e-14 * d_e
    Phi_hat[ok] = np.sum(W * G_bf, axis=-1)[ok] / den[ok]
    Phi_hat[0, 0] = 0.0
    phi_hat = ifft2(Phi_hat, norm="ortho").real
    phi_hat -= np.mean(phi_hat)
    return phi_hat, fft2(phi_hat, norm="ortho")


def eval_modewise_unbiased_dqe(Phi_hats, Phi_true, q_mag, bins, d_e):
    M, N, _ = Phi_hats.shape
    is_real_mode = np.zeros((N, N), dtype=bool)
    for i in range(N):
        for j in range(N):
            if ((-i) % N == i) and ((-j) % N == j):
                is_real_mode[i, j] = True

    def _eval(P_sub):
        Ms = P_sub.shape[0]
        mean_P = np.mean(P_sub, axis=0)
        V_q = np.var(P_sub, axis=0, ddof=1)
        abs_t2 = np.abs(Phi_true) ** 2
        nz = (abs_t2 > 1e-24) & (V_q > 1e-28)
        g_q = np.zeros((N, N))
        g_q[nz] = np.real(mean_P[nz] * np.conj(Phi_true[nz])) / abs_t2[nz]

        dqe_q = np.zeros((N, N))
        varn_q = np.zeros((N, N))
        c_m = nz & (~is_real_mode)
        dqe_q[c_m] = ((Ms - 2.0) / (Ms - 1.0)) * (g_q[c_m] ** 2) / (4.0 * d_e * V_q[c_m]) - 1.0 / (8.0 * Ms * d_e * abs_t2[c_m])
        varn_q[c_m] = ((Ms - 2.0) / (Ms - 1.0)) * (np.abs(mean_P[c_m]) ** 2) / (4.0 * d_e * abs_t2[c_m] * V_q[c_m]) - 1.0 / (4.0 * Ms * d_e * abs_t2[c_m])
        r_m = nz & is_real_mode
        if np.any(r_m):
            dqe_q[r_m] = ((Ms - 3.0) / (Ms - 1.0)) * (g_q[r_m] ** 2) / (4.0 * d_e * V_q[r_m]) - 1.0 / (4.0 * Ms * d_e * abs_t2[r_m])
            varn_q[r_m] = dqe_q[r_m]

        b_dqe, b_varn, b_gain = [], [], []
        for a, b in zip(bins[:-1], bins[1:]):
            sm = (q_mag >= a) & (q_mag < b) & (q_mag > 0)
            if not np.any(sm):
                b_dqe.append(np.nan); b_varn.append(np.nan); b_gain.append(np.nan)
            else:
                b_dqe.append(float(np.mean(dqe_q[sm])))
                b_varn.append(float(np.mean(varn_q[sm])))
                b_gain.append(float(np.mean(g_q[sm])))
        return np.array(b_dqe), np.array(b_varn), np.array(b_gain)

    dqe_all, varn_all, gain_all = _eval(Phi_hats)
    B = min(10, M // 2)
    blk = M // B
    jk = np.array([_eval(Phi_hats[np.arange(M) // blk != bi])[0] for bi in range(B)])
    se = np.sqrt(((B - 1.0) / B) * np.sum((jk - np.mean(jk, axis=0)) ** 2, axis=0))
    return dqe_all, se, varn_all, gain_all


def run_mc_point(N, df, det_name, sigma_phi, gamma, M, methods=("obf", "ssb_to", "pois_mle", "amp_lbfgs"),
                 stride=1, seed=1000, q_nyq_factor=2.0, maxiter=120, q_cut=None):
    _, _, q_mag, _ = make_grid(N, q_nyq_factor=q_nyq_factor)
    det_mask = (q_mag <= Q_DET_40 + 1e-12) if det_name == "circular_40mrad" else np.ones((N, N), dtype=bool)
    bl_mask = ((q_mag > 0) & (q_mag <= q_cut * Q_PROBE + 1e-12)) if q_cut is not None else None
    psi, bf_mask, _ = make_probe(q_mag, df)
    P0 = ifft2(psi, norm="ortho")
    Gam_bf = precompute_gamma_bf(psi, bf_mask) if stride == 1 else None
    phi_true = make_white_noise_phi(N, sigma_phi, np.random.default_rng(12345 + N), constant_modulus=True)
    if bl_mask is not None:
        Phi_t = fft2(phi_true, norm="ortho")
        Phi_t[~bl_mask] = 0.0
        phi_true = ifft2(Phi_t, norm="ortho").real
        phi_true -= np.mean(phi_true)
    Phi_true = fft2(phi_true, norm="ortho")

    def _wrap_bl(base_fn):
        if bl_mask is None:
            return base_fn
        def _fn(x):
            loss, g = base_fn(x)
            G = fft2(g.reshape(N, N), norm="ortho")
            G[~bl_mask] = 0.0
            return loss, ifft2(G, norm="ortho").real.ravel()
        return _fn

    nR = N // stride
    ew = np.empty((nR, nR, N, N), dtype=np.complex128)
    _build_exit_waves(np.exp(1j * phi_true), P0, ew, stride)
    Psi_true = fft2(ew, axes=(-2, -1), norm="ortho")
    d_e = gamma / (sigma_phi ** 2)
    n_p = d_e * (stride ** 2)
    mu_true = n_p * (Psi_true.real**2 + Psi_true.imag**2)

    rng = np.random.default_rng(seed)
    res = {k: [] for k in methods}
    for _ in range(M):
        I_obs = rng.poisson(mu_true).astype(np.float64)
        if "obf" in methods:
            _, P_o = direct_reconstruct(I_obs, Gam_bf, bf_mask, d_e, "obf")
            res["obf"].append(P_o)
        if "ssb_to" in methods:
            _, P_s = direct_reconstruct(I_obs, Gam_bf, bf_mask, d_e, "ssb_to")
            res["ssb_to"].append(P_s)
        if "pois_mle" in methods:
            fn = _wrap_bl(make_objective(I_obs, P0, det_mask, n_p, stride, "poisson", 0.0))
            r = minimize(fn, np.zeros(N * N), jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-7})
            p = r.x.reshape(N, N); p -= np.mean(p)
            res["pois_mle"].append(fft2(p, norm="ortho"))
        if "pois_true" in methods:
            fn = _wrap_bl(make_objective(I_obs, P0, det_mask, n_p, stride, "poisson", 0.0))
            r = minimize(fn, phi_true.ravel().copy(), jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-7})
            p = r.x.reshape(N, N); p -= np.mean(p)
            res["pois_true"].append(fft2(p, norm="ortho"))
        if "amp_lbfgs" in methods:
            fn = _wrap_bl(make_objective(I_obs, P0, det_mask, n_p, stride, "amplitude", 0.0))
            r = minimize(fn, np.zeros(N * N), jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-7})
            p = r.x.reshape(N, N); p -= np.mean(p)
            res["amp_lbfgs"].append(fft2(p, norm="ortho"))
        if "amp_true" in methods:
            fn = _wrap_bl(make_objective(I_obs, P0, det_mask, n_p, stride, "amplitude", 0.0))
            r = minimize(fn, phi_true.ravel().copy(), jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-7})
            p = r.x.reshape(N, N); p -= np.mean(p)
            res["amp_true"].append(fft2(p, norm="ortho"))
        if "amp_adam" in methods:
            fn = _wrap_bl(make_objective(I_obs, P0, det_mask, n_p, stride, "amplitude", 0.0))
            lr_a = 0.005 * (sigma_phi / 0.04) * min(1.0, max(0.25, 1.0 / np.sqrt(max(gamma, 0.05))))
            p = run_adam(fn, np.zeros(N * N), lr=lr_a, steps=160).reshape(N, N); p -= np.mean(p)
            res["amp_adam"].append(fft2(p, norm="ortho"))
        if "batch_pie" in methods:
            p = run_batch_pie_phase(I_obs, P0, det_mask, n_p, np.zeros(N * N), epochs=80, alpha=0.5).reshape(N, N); p -= np.mean(p)
            res["batch_pie"].append(fft2(p, norm="ortho"))

    out = {"q_nyq_factor": q_nyq_factor, "q_cut": q_cut, "det_name": det_name, "gamma": gamma, "d_e": d_e,
           "mu_df_mean": float(np.mean(mu_true[:, :, det_mask & (~bf_mask)])), "methods": {}}
    for k in methods:
        dqe, se, varn, gain = eval_modewise_unbiased_dqe(np.array(res[k]), Phi_true, q_mag, DEFAULT_BINS, d_e)
        out["methods"][k] = {"dqe": dqe.tolist(), "se": se.tolist(), "dqe_varn": varn.tolist(), "gain": gain.tolist()}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["quick", "full"], default="quick")
    parser.add_argument("--out", default="repro_quick.json")
    args = parser.parse_args()
    t0 = time.time()

    summary = {"mode": args.mode, "lam_A": LAM, "q_probe_invA": Q_PROBE}
    summary["identity_checks"] = verify_exact_identities()
    summary["continuum_mi_bound"] = continuum_mi_unattainability_bound()
    print("[IDENTITIES]", {k: v for k, v in summary["identity_checks"].items()
                            if k not in ("multimode_global_flip", "cavity_rayleigh_vs_exact_pr")})

    # 1a. Non-wrapped padded circular 40 mrad FIM (headline physical detector; N=24, 32 in quick; 24, 28, 32, 40 in full)
    Ns_pad = [24, 32] if args.mode == "quick" else [24, 28, 32, 40]
    fim_pad = {}
    for qfac in [3.5, 3.0]:
        dfs_pad = [96.0] if (args.mode == "quick" and qfac == 3.0) else [0.0, 96.0, 144.0]
        for df in dfs_pad:
            key = f"qfac{qfac}_df{int(df)}"
            fim_pad[key] = {}
            for N in Ns_pad:
                r = eval_fim_with_passbands(N, qfac, df, "circular_40mrad", 0.05, 100)
                fim_pad[key][str(N)] = r
                print(f"[PAD-FIM] {key:14s} N={N:2d}: DP={np.round(r['dp_diag'],3)} ALL={np.round(r['crb_inv'],3)} "
                      f"S2.95={np.round(r['subs']['sub_2p95qp']['crb_inv'],3)} S2.0={np.round(r['subs']['sub_2p0qp']['crb_inv'],3)}")
    summary["fim_padded_nonwrapped_40mrad"] = fim_pad

    # 1b. Periodic wrapped q_nyq = 2 q_probe FIM comparison (N=16, 24, 32 in quick; also 40 in full)
    Ns_fim = [16, 24, 32] if args.mode == "quick" else [16, 24, 32, 40]
    fim_out = {}
    for det_name in ["circular_40mrad", "full_square"]:
        fim_out[det_name] = {}
        for df in [0.0, 96.0, 144.0]:
            fim_out[det_name][str(int(df))] = {}
            for N in Ns_fim:
                _, _, q_mag, _ = make_grid(N, 2.0)
                det_mask = (q_mag <= Q_DET_40 + 1e-12) if det_name == "circular_40mrad" else np.ones((N, N), dtype=bool)
                psi, bf_mask, N_alpha = make_probe(q_mag, df)
                U, mm = real_fourier_basis(N)
                dqe_obf, dqe_ssb, _, dqe_dp = analytical_dqe_curves(psi, bf_mask, det_mask)
                phi = make_white_noise_phi(N, 0.05, np.random.default_rng(100), True)
                F_bf, F_df = exact_poisson_fim(phi, psi, det_mask, d_e=1.0)
                dqe_inv, dqe_diag, emin, emax, cond = invert_fim_dqe(F_bf + F_df, U, mm, 1.0)
                fim_out[det_name][str(int(df))][str(N)] = {
                    "N_alpha": N_alpha, "cond": cond,
                    "obf": radial_bin(dqe_obf, q_mag).tolist(),
                    "ssb_to": radial_bin(dqe_ssb, q_mag).tolist(),
                    "dp_diag": radial_bin(dqe_dp, q_mag).tolist(),
                    "crb_inv": radial_bin(dqe_inv, q_mag).tolist(),
                }
                print(f"[FIM-WRAPPED] {det_name:15s} df={df:5.1f} N={N:2d}: OBF={np.round(radial_bin(dqe_obf,q_mag),3)} "
                      f"SSB={np.round(radial_bin(dqe_ssb,q_mag),3)} CRB_inv={np.round(radial_bin(dqe_inv,q_mag),3)}")
    summary["fim_wrapped_qnyq2"] = fim_out
    summary["fim"] = fim_out

    # 1c. Table 1 sigma_phi discontinuity sweep at N=24, df=96 A (wrapped q_nyq=2)
    _, _, q_mag24, _ = make_grid(24, 2.0)
    psi24, _, _ = make_probe(q_mag24, 96.0)
    U24, mm24 = real_fourier_basis(24)
    phi24_unit = make_white_noise_phi(24, 1.0, np.random.default_rng(777), True)
    sig_sweep_out = {}
    for det_name in ["full_square", "circular_40mrad"]:
        det_mask24 = (q_mag24 <= Q_DET_40 + 1e-12) if det_name == "circular_40mrad" else np.ones((24, 24), dtype=bool)
        sig_sweep_out[det_name] = {}
        for sig in [0.0, 1e-4, 0.01, 0.05, 0.10, 0.20]:
            F_bf, F_df = exact_poisson_fim(sig * phi24_unit, psi24, det_mask24, d_e=1.0)
            dqe_inv, dqe_diag, _, _, cond = invert_fim_dqe(F_bf + F_df, U24, mm24, 1.0)
            sig_sweep_out[det_name][str(sig)] = {
                "trace_Fbf": float(np.trace(F_bf)), "trace_Fdf": float(np.trace(F_df)),
                "cond": cond, "crb_inv": radial_bin(dqe_inv, q_mag24).tolist(),
                "crb_diag": radial_bin(dqe_diag, q_mag24).tolist(),
            }
    summary["sigma_sweep_N24_df96"] = sig_sweep_out

    # 2. Exact Bounds & Mean-Field Cavity Approximation
    summary["one_mode_barankin"] = one_mode_barankin_bound()
    summary["sparse_amp_bias"] = sparse_amplitude_bias()
    summary["kappa_bf_low_fluence"] = kappa_bf_low_fluence()
    _, _, q_mag32, _ = make_grid(32, 2.0)
    cav_out = {}
    for df in [0.0, 96.0, 144.0]:
        psi, bf_mask, _ = make_probe(q_mag32, df)
        det_mask = np.ones((32, 32), dtype=bool)
        cav_out[str(int(df))] = {}
        for gamma in [0.01, 0.05, 0.2, 0.8, 3.0, 15.0, 80.0, 400.0]:
            dc, d1, dbf, _, ddp = solve_cavity_dqe(psi, bf_mask, det_mask, gamma)
            cav_out[str(int(df))][str(gamma)] = {
                "bf": radial_bin(dbf, q_mag32).tolist(),
                "one_step": radial_bin(d1, q_mag32).tolist(),
                "cavity": radial_bin(dc, q_mag32).tolist(),
                "dp_diag": radial_bin(ddp, q_mag32).tolist(),
            }
    summary["cavity_N32_full"] = cav_out

    # 3. Monte Carlo Verification (wrapped full-square + non-wrapped padded 40 mrad checks)
    mc_out = {}
    M_q = 60 if args.mode == "quick" else 100
    gammas_mc = [0.05, 0.8, 3.0, 15.0, 80.0] if args.mode == "quick" else [0.01, 0.05, 0.2, 0.8, 3.0, 15.0, 80.0, 400.0]
    for df in [0.0, 96.0]:
        mc_out[f"N16_df{int(df)}"] = {}
        for gi, g in enumerate(gammas_mc):
            meths = ("obf", "ssb_to", "pois_mle", "amp_lbfgs")
            if df == 96.0 and g == 3.0:
                meths = ("obf", "ssb_to", "pois_mle", "pois_true", "amp_lbfgs", "amp_true", "amp_adam", "batch_pie")
            r = run_mc_point(16, df, "full_square", 0.04, g, M_q, methods=meths, seed=10000 + gi * 100 + int(df))
            mc_out[f"N16_df{int(df)}"][str(g)] = r
            print(f"[MC-WRAPPED] N=16 df={df:4.0f} gam={g:6.2f}: pois={np.round(r['methods']['pois_mle']['dqe'],3)} "
                  f"amp={np.round(r['methods']['amp_lbfgs']['dqe'],3)} obf={np.round(r['methods']['obf']['dqe'],3)}")
    r24 = run_mc_point(24, 96.0, "full_square", 0.04, 3.0, 30 if args.mode == "quick" else 50,
                       methods=("obf", "ssb_to", "pois_mle", "pois_true", "amp_lbfgs", "amp_true"), seed=50024)
    mc_out["N24_df96_gam3_wrapped"] = r24
    print(f"[MC-WRAPPED] N=24 df=  96 gam=  3.00: pois={np.round(r24['methods']['pois_mle']['dqe'],3)} "
          f"amp={np.round(r24['methods']['amp_lbfgs']['dqe'],3)} amp_true={np.round(r24['methods']['amp_true']['dqe'],3)}")
    # Non-wrapped padded 40 mrad circular detector MC check
    r24_pad = run_mc_point(24, 96.0, "circular_40mrad", 0.04, 3.0, 16 if args.mode == "quick" else 32,
                           methods=("obf", "pois_mle", "amp_lbfgs", "amp_true"), seed=60024, q_nyq_factor=3.0, maxiter=160)
    mc_out["N24_qfac3p0_df96_gam3_nonwrapped40"] = r24_pad
    print(f"[MC-NONWRAP40] N=24 q3.0 df=96 gam=3.00: pois={np.round(r24_pad['methods']['pois_mle']['dqe'],3)} "
          f"amp={np.round(r24_pad['methods']['amp_lbfgs']['dqe'],3)} amp_true={np.round(r24_pad['methods']['amp_true']['dqe'],3)}")
    summary["mc"] = mc_out
    summary["elapsed_s"] = time.time() - t0

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Done in {summary['elapsed_s']:.1f}s -> {args.out}")


if __name__ == "__main__":
    main()
